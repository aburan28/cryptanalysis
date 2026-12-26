//! Exact prime-field elliptic curve arithmetic E(F_p): y^2 = x^3 + a*x + b,
//! deterministic prime-order ordinary curve generation, scalar-blind m=2 & m=3
//! Pure-IC relation collection, and matched negation-map r-adding Pollard rho.

use std::collections::{HashMap, HashSet};

use crate::field::{
    add_mod, inv_mod, is_prime_u64, isqrt_u64, mul_mod, neg_mod, sqrt_mod_prime, sub_mod,
    SplitMix64,
};
use crate::wiedemann::{
    all_core_components_have_enough_rows, peel_twocore, solve_full_saturation_streaming,
    solve_twocore_streaming, RelRow,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: EcPoint,
}

#[derive(Default, Clone, Copy, Debug)]
pub struct EcOpCounter {
    pub ec_ops: u64,
    pub fpm_ops: u64,
}

impl EcCurve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, neg_mod(y, self.p)),
        }
    }

    /// Affine point addition charging exact EC ops and field multiplications/inversions.
    pub fn add_counted(&self, p1: EcPoint, p2: EcPoint, ctr: &mut EcOpCounter) -> EcPoint {
        ctr.ec_ops += 1;
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == 0 || add_mod(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    // Point doubling: lambda = (3*x1^2 + a) / (2*y1).
                    // Cost: 1 sq + 1 inv + 1 mul + 1 sq + 1 mul = 5 fpm-eq (counting inv as 10 fpm).
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(
                        add_mod(add_mod(x1_sq, x1_sq, self.p), x1_sq, self.p),
                        self.a,
                        self.p,
                    );
                    let den = add_mod(y1, y1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return EcPoint::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x1, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ctr.fpm_ops += 14;
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return EcPoint::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ctr.fpm_ops += 13;
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let mut dummy = EcOpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul(&self, pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_counted(&self, pt: EcPoint, mut k: u64, ctr: &mut EcOpCounter) -> EcPoint {
        let mut acc = EcPoint::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, ctr);
            }
            base = self.add_counted(base, base, ctr);
            k >>= 1;
        }
        acc
    }
}

/// Find the unique candidate prime order N in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
/// using Baby-Step Giant-Step on a non-torsion point, verified against two independent points.
fn find_prime_order_bsgs(p: u64, a: u64, b: u64) -> Option<(u64, EcPoint)> {
    // Check non-singular and ordinary j != 0, 1728 (a != 0, b != 0).
    if a == 0 || b == 0 {
        return None;
    }
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
    if disc == 0 {
        return None;
    }

    let tmp_curve = EcCurve {
        p,
        a,
        b,
        order: 0,
        gen: EcPoint::Inf,
    };

    // Find two distinct affine points P1, P2.
    let mut pts = Vec::new();
    for x in 1..p {
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_prime(rhs, p) {
            if y != 0 {
                let y_canon = y.min(p - y);
                pts.push(EcPoint::Affine(x, y_canon));
                if pts.len() == 2 {
                    break;
                }
            }
        }
    }
    if pts.len() < 2 {
        return None;
    }
    let p1 = pts[0];
    let p2 = pts[1];

    // BSGS on Hasse interval [lo, hi] around p + 1.
    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt).max(2);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let step = isqrt_u64(width) + 1;

    // Store baby[-[j]P1] = j so [lo + i*step]P1 == -[j]P1 <==> [lo + i*step + j]P1 == Inf.
    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity(step as usize + 1);
    let mut cur = EcPoint::Inf;
    for j in 0..step {
        baby.entry(tmp_curve.neg(cur)).or_insert(j);
        cur = tmp_curve.add(cur, p1);
    }
    let giant_step = cur; // +[step]P1
    let mut gamma = tmp_curve.scalar_mul(p1, lo);
    let mut candidates = Vec::new();
    for i in 0..=step {
        if let Some(&j) = baby.get(&gamma) {
            let cand = lo + i * step + j;
            if cand >= lo && cand <= hi && cand != p && is_prime_u64(cand) {
                candidates.push(cand);
            }
        }
        gamma = tmp_curve.add(gamma, giant_step);
    }
    if candidates.len() != 1 {
        return None;
    }
    let n = candidates[0];
    // Verify [n]P1 == Inf and [n]P2 == Inf and P1, P2 are non-identity.
    if tmp_curve.scalar_mul(p1, n) == EcPoint::Inf
        && tmp_curve.scalar_mul(p2, n) == EcPoint::Inf
    {
        Some((n, p1))
    } else {
        None
    }
}

/// Deterministically generate `count` ordinary prime-order curves at exact bit length `bits`.
pub fn generate_prime_order_curves(bits: u32, count: usize, seed: u64) -> Vec<EcCurve> {
    let mut rng = SplitMix64::new(seed ^ ((bits as u64) << 32));
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << (bits - 1)) - 1;
    let mut curves = Vec::with_capacity(count);
    let mut used_p = Vec::new();

    while curves.len() < count {
        let mut p = (lo | (rng.next_u64() & mask)) | 1;
        while !is_prime_u64(p) || used_p.contains(&p) {
            p += 2;
            if p >= (1u64 << bits) {
                p = lo | 1;
            }
        }
        for _ in 0..64 {
            let a = rng.next_nonzero_mod(p);
            let b = rng.next_nonzero_mod(p);
            if let Some((order, gen)) = find_prime_order_bsgs(p, a, b) {
                used_p.push(p);
                curves.push(EcCurve {
                    p,
                    a,
                    b,
                    order,
                    gen,
                });
                break;
            }
        }
    }
    curves
}

/// Build scalar-blind factor base: first `fb_size` smallest x-coordinates on `curve`
/// with canonical y = min(y, p - y).
pub fn build_ec_factor_base(curve: &EcCurve, fb_size: usize) -> Vec<EcPoint> {
    let mut fb = Vec::with_capacity(fb_size);
    for x in 1..curve.p {
        let rhs = add_mod(
            add_mod(
                mul_mod(mul_mod(x, x, curve.p), x, curve.p),
                mul_mod(curve.a, x, curve.p),
                curve.p,
            ),
            curve.b,
            curve.p,
        );
        if let Some(y) = sqrt_mod_prime(rhs, curve.p) {
            if y != 0 {
                fb.push(EcPoint::Affine(x, y.min(curve.p - y)));
                if fb.len() == fb_size {
                    break;
                }
            }
        }
    }
    fb
}

/// Entry stored in scalar-blind pair table for `si * B_i + sj * B_j = (x, y_stored)`.
#[derive(Clone, Copy, Debug)]
struct PairEntry {
    i: u16,
    j: u16,
    si: i8,
    sj: i8,
    y_stored: u64,
}

/// Scalar-blind pair table over `fb` storing `{B_i + B_j, B_i - B_j : i < j}`.
pub struct EcPairTable {
    pub fb: Vec<EcPoint>,
    table: HashMap<u64, Vec<PairEntry>>,
    pub setup_ops: EcOpCounter,
}

impl EcPairTable {
    pub fn build(curve: &EcCurve, fb: Vec<EcPoint>) -> Self {
        let b = fb.len();
        let mut ctr = EcOpCounter::default();
        let mut table: HashMap<u64, Vec<PairEntry>> = HashMap::with_capacity(b * b);
        for i in 0..b {
            for j in (i + 1)..b {
                // B_i + B_j
                if let EcPoint::Affine(x, y) = curve.add_counted(fb[i], fb[j], &mut ctr) {
                    table.entry(x).or_default().push(PairEntry {
                        i: i as u16,
                        j: j as u16,
                        si: 1,
                        sj: 1,
                        y_stored: y,
                    });
                }
                // B_i - B_j
                let neg_j = curve.neg(fb[j]);
                if let EcPoint::Affine(x, y) = curve.add_counted(fb[i], neg_j, &mut ctr) {
                    table.entry(x).or_default().push(PairEntry {
                        i: i as u16,
                        j: j as u16,
                        si: 1,
                        sj: -1,
                        y_stored: y,
                    });
                }
            }
        }
        Self {
            fb,
            table,
            setup_ops: ctr,
        }
    }

    /// Try to decompose `pt` as `e1*B_i + e2*B_j` with `i < j`, optionally excluding `forbid`.
    fn lookup_pair(&self, pt: EcPoint, forbid: Option<usize>) -> Option<(usize, i8, usize, i8)> {
        let (x, y) = match pt {
            EcPoint::Inf => return None,
            EcPoint::Affine(x, y) => (x, y),
        };
        let entries = self.table.get(&x)?;
        for e in entries {
            let ii = e.i as usize;
            let jj = e.j as usize;
            if let Some(f) = forbid {
                if ii == f || jj == f {
                    continue;
                }
            }
            if y == e.y_stored {
                return Some((ii, e.si, jj, e.sj));
            } else {
                // Opposite y-coordinate => negation of the pair!
                return Some((ii, -e.si, jj, -e.sj));
            }
        }
        None
    }
}

#[derive(Clone, Debug)]
pub struct EcIcArmResult {
    pub stop_relations: usize,
    pub active_fb_cols: usize,
    pub setup_ec_ops: u64,
    pub collect_ec_ops: u64,
    pub total_ec_ops: u64,
    pub total_fpm_ops: u64,
    pub la_matvecs: u64,
    pub la_fn_ops: u64,
    pub wall_us: u64,
    pub recovered_k: u64,
    pub verified_on_curve: bool,
}

#[derive(Clone, Debug)]
pub struct EcPairedIcResult {
    pub full_sat: EcIcArmResult,
    pub twocore: EcIcArmResult,
}

#[inline]
fn sign_to_mod(s: i8, n: u64) -> u64 {
    if s >= 0 {
        1
    } else {
        n - 1
    }
}

/// Run paired scalar-blind E(F_p) Pure-IC (full_saturation vs twocore_colg_wiedemann)
/// on the IDENTICAL candidate stream for arity `m in {2, 3}`.
pub fn run_ec_paired_ic(
    curve: &EcCurve,
    pair_table: &EcPairTable,
    q_pt: EcPoint,
    true_k: u64,
    arity: usize,
    seed: u64,
) -> Option<EcPairedIcResult> {
    let n = curve.order;
    let num_fb = pair_table.fb.len();
    let mut rng = SplitMix64::new(seed);
    let mut collect_ctr = EcOpCounter::default();

    // Precompute r=16 full-range step points S_t = [da_t]G - [db_t]Q from 2 full-range
    // random basis points + 14 additions (avoids O(r * log N) setup bias while keeping
    // uniform full-range mixing in (Z/nZ)^2).
    const WALK_STEPS: usize = 16;
    let mut step_da = [0u64; WALK_STEPS];
    let mut step_db = [0u64; WALK_STEPS];
    let mut step_pt = [EcPoint::Inf; WALK_STEPS];
    let neg_q = curve.neg(q_pt);
    for t in 0..4 {
        let da = rng.next_nonzero_mod(n);
        let db = rng.next_nonzero_mod(n);
        step_da[t] = da;
        step_db[t] = db;
        let p_a = curve.scalar_mul_counted(curve.gen, da, &mut collect_ctr);
        let p_b = curve.scalar_mul_counted(neg_q, db, &mut collect_ctr);
        step_pt[t] = curve.add_counted(p_a, p_b, &mut collect_ctr);
    }
    for t in 4..WALK_STEPS {
        let i1 = t - 1;
        let i2 = rng.next_usize(t);
        step_da[t] = add_mod(step_da[i1], step_da[i2], n);
        step_db[t] = add_mod(step_db[i1], step_db[i2], n);
        step_pt[t] = curve.add_counted(step_pt[i1], step_pt[i2], &mut collect_ctr);
    }

    let mut cur_a = step_da[WALK_STEPS - 1];
    let mut cur_b = step_db[WALK_STEPS - 1];
    let mut cur_pt = step_pt[WALK_STEPS - 1];

    // Collect scalar-blind relations until full saturation (all num_fb covered + sufficient surplus).
    let mut stream: Vec<RelRow> = Vec::new();
    let mut cum_ec_ops: Vec<u64> = Vec::new();
    let mut cum_fpm_ops: Vec<u64> = Vec::new();
    let mut seen_fb = vec![false; num_fb];
    let mut seen_ab: HashSet<(u64, u64)> = HashSet::new();
    let mut covered = 0usize;
    let mut extra_after_cover = 0usize;

    let max_probes = (curve.p as usize).saturating_mul(40).max(200_000);
    for probe_idx in 0..max_probes {
        // Advance scalar-blind random walk by 1 EC addition using independent PRNG step choice
        // (avoids Pollard-rho cycling while collecting independent relations).
        let h = rng.next_usize(WALK_STEPS);
        cur_pt = curve.add_counted(cur_pt, step_pt[h], &mut collect_ctr);
        cur_a = add_mod(cur_a, step_da[h], n);
        cur_b = add_mod(cur_b, step_db[h], n);
        if cur_b == 0 {
            continue;
        }
        let canon_ab = if cur_b <= n / 2 {
            (cur_a, cur_b)
        } else {
            (neg_mod(cur_a, n), neg_mod(cur_b, n))
        };
        if !seen_ab.insert(canon_ab) {
            continue;
        }

        let maybe_rel: Option<RelRow> = if arity == 2 {
            // Look up cur_pt = e1*B_i + e2*B_j -> a*G - b*Q + (-e1)*B_i + (-e2)*B_j = O
            pair_table.lookup_pair(cur_pt, None).map(|(i, e1, j, e2)| {
                RelRow::normalized(
                    vec![(i, sign_to_mod(-e1, n)), (j, sign_to_mod(-e2, n))],
                    cur_a,
                    cur_b,
                    n,
                )
            })
        } else {
            // m = 3: test shifts cur_pt - B_k and cur_pt + B_k against pair table (forbid k in {i,j}).
            let start_k = (probe_idx.wrapping_mul(7)) % num_fb;
            let mut found = None;
            for off in 0..num_fb {
                let k_idx = (start_k + off) % num_fb;
                let bk = pair_table.fb[k_idx];
                // Try cur_pt - B_k = e1*B_i + e2*B_j  =>  cur_pt = e1*B_i + e2*B_j + B_k
                let t_minus = curve.add_counted(cur_pt, curve.neg(bk), &mut collect_ctr);
                if let Some((i, e1, j, e2)) = pair_table.lookup_pair(t_minus, Some(k_idx)) {
                    found = Some(RelRow::normalized(
                        vec![
                            (i, sign_to_mod(-e1, n)),
                            (j, sign_to_mod(-e2, n)),
                            (k_idx, sign_to_mod(-1, n)),
                        ],
                        cur_a,
                        cur_b,
                        n,
                    ));
                    break;
                }
                // Try cur_pt + B_k = e1*B_i + e2*B_j  =>  cur_pt = e1*B_i + e2*B_j - B_k
                let t_plus = curve.add_counted(cur_pt, bk, &mut collect_ctr);
                if let Some((i, e1, j, e2)) = pair_table.lookup_pair(t_plus, Some(k_idx)) {
                    found = Some(RelRow::normalized(
                        vec![
                            (i, sign_to_mod(-e1, n)),
                            (j, sign_to_mod(-e2, n)),
                            (k_idx, sign_to_mod(1, n)),
                        ],
                        cur_a,
                        cur_b,
                        n,
                    ));
                    break;
                }
            }
            found
        };

        if let Some(rel) = maybe_rel {
            if rel.fb.len() == arity {
                for &(c, _) in &rel.fb {
                    if !seen_fb[c] {
                        seen_fb[c] = true;
                        covered += 1;
                    }
                }
                stream.push(rel);
                cum_ec_ops.push(collect_ctr.ec_ops);
                cum_fpm_ops.push(collect_ctr.fpm_ops);

                if covered == num_fb && stream.len() > num_fb {
                    extra_after_cover += 1;
                    if extra_after_cover == 1 || extra_after_cover.is_multiple_of(8) {
                        let pchk = peel_twocore(&stream, num_fb);
                        let m2_ok = if arity == 2 {
                            let mut uf = crate::wiedemann::StreamingUnionFind::new(num_fb);
                            for row in &stream {
                                if row.fb.len() == 2 {
                                    let same = row.fb[0].1 == row.fb[1].1;
                                    uf.add_signed_edge(row.fb[0].0, row.fb[1].0, same, row.cq != 0);
                                }
                            }
                            uf.all_components_frustrated(num_fb)
                        } else {
                            true
                        };
                        if m2_ok
                            && all_core_components_have_enough_rows(&stream, &pchk, num_fb)
                            && pchk.core_rows.len() > pchk.core_cols.len() + 16
                        {
                            break;
                        }
                    }
                }
            }
        }
    }

    let tw = solve_twocore_streaming(&stream, num_fb, arity, n, true_k, seed ^ 0x1111, true)?;
    let fs = solve_full_saturation_streaming(&stream, num_fb, n, true_k, seed ^ 0x2222)?;

    let tw_collect_ec = cum_ec_ops[tw.stop_relations - 1];
    let tw_collect_fpm = cum_fpm_ops[tw.stop_relations - 1];
    let fs_collect_ec = cum_ec_ops[fs.stop_relations - 1];
    let fs_collect_fpm = cum_fpm_ops[fs.stop_relations - 1];

    let tw_ver = curve.scalar_mul(curve.gen, tw.recovered_k) == q_pt;
    let fs_ver = curve.scalar_mul(curve.gen, fs.recovered_k) == q_pt;

    Some(EcPairedIcResult {
        full_sat: EcIcArmResult {
            stop_relations: fs.stop_relations,
            active_fb_cols: fs.active_fb_cols,
            setup_ec_ops: pair_table.setup_ops.ec_ops,
            collect_ec_ops: fs_collect_ec,
            total_ec_ops: pair_table.setup_ops.ec_ops + fs_collect_ec,
            total_fpm_ops: pair_table.setup_ops.fpm_ops + fs_collect_fpm,
            la_matvecs: fs.matvecs,
            la_fn_ops: fs.fn_ops,
            wall_us: fs.wall_us,
            recovered_k: fs.recovered_k,
            verified_on_curve: fs_ver,
        },
        twocore: EcIcArmResult {
            stop_relations: tw.stop_relations,
            active_fb_cols: tw.active_fb_cols,
            setup_ec_ops: pair_table.setup_ops.ec_ops,
            collect_ec_ops: tw_collect_ec,
            total_ec_ops: pair_table.setup_ops.ec_ops + tw_collect_ec,
            total_fpm_ops: pair_table.setup_ops.fpm_ops + tw_collect_fpm,
            la_matvecs: tw.matvecs,
            la_fn_ops: tw.fn_ops,
            wall_us: tw.wall_us,
            recovered_k: tw.recovered_k,
            verified_on_curve: tw_ver,
        },
    })
}

/// Matched Pollard rho on E(F_p) using a 2-cycle-free Teske r-adding walk (r = 16)
/// with Floyd cycle detection checking both `+P` and `-P` (negation-map x-coordinate
/// collision check, avoiding fruitless negation 2-cycles).
#[derive(Clone, Debug)]
pub struct EcRhoResult {
    pub ec_ops: u64,
    pub fpm_ops: u64,
    pub recovered_k: u64,
    pub verified_on_curve: bool,
    pub attempts: u32,
}

pub fn solve_ec_pollard_rho(
    curve: &EcCurve,
    q_pt: EcPoint,
    r_steps: usize,
    seed: u64,
) -> Option<EcRhoResult> {
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    let mut ctr = EcOpCounter::default();
    let max_steps_per_try = (isqrt_u64(n) * 24).max(1024);

    for attempt in 1..=32u32 {
        // Generate r_steps full-range Teske adding steps from 2 random basis points + 14 additions
        // (~50 EC ops setup instead of ~700, preserving full-range pseudorandomness across retries).
        let mut sa = Vec::with_capacity(r_steps);
        let mut sb = Vec::with_capacity(r_steps);
        let mut spt = Vec::with_capacity(r_steps);
        for _ in 0..2.min(r_steps) {
            let a = rng.next_nonzero_mod(n);
            let b = rng.next_nonzero_mod(n);
            let pa = curve.scalar_mul_counted(curve.gen, a, &mut ctr);
            let pb = curve.scalar_mul_counted(q_pt, b, &mut ctr);
            sa.push(a);
            sb.push(b);
            spt.push(curve.add_counted(pa, pb, &mut ctr));
        }
        for t in 2..r_steps {
            let i1 = t - 1;
            let i2 = if t == 2 { 0 } else { rng.next_usize(t) };
            sa.push(add_mod(sa[i1], sa[i2], n));
            sb.push(add_mod(sb[i1], sb[i2], n));
            spt.push(curve.add_counted(spt[i1], spt[i2], &mut ctr));
        }

        let step_fn = |pt: EcPoint, a: u64, b: u64, c: &mut EcOpCounter| -> (EcPoint, u64, u64) {
            let h = match pt {
                EcPoint::Inf => 0,
                EcPoint::Affine(x, y) => ((x ^ (y >> 1)) as usize) % r_steps,
            };
            let next = curve.add_counted(pt, spt[h], c);
            (next, add_mod(a, sa[h], n), add_mod(b, sb[h], n))
        };

        let i0 = rng.next_usize(r_steps);
        let i1 = rng.next_usize(r_steps);
        let a0 = add_mod(sa[i0], sa[i1], n);
        let b0 = add_mod(sb[i0], sb[i1], n);
        let p0 = curve.add_counted(spt[i0], spt[i1], &mut ctr);

        let (mut tx, mut ta, mut tb) = (p0, a0, b0);
        let (mut hx, mut ha, mut hb) = (p0, a0, b0);

        for _ in 0..max_steps_per_try {
            (tx, ta, tb) = step_fn(tx, ta, tb, &mut ctr);
            (hx, ha, hb) = step_fn(hx, ha, hb, &mut ctr);
            (hx, ha, hb) = step_fn(hx, ha, hb, &mut ctr);
            let same_x = match (tx, hx) {
                (EcPoint::Inf, EcPoint::Inf) => Some(true),
                (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) if x1 == x2 => Some(y1 == y2),
                _ => None,
            };
            if let Some(same_sign) = same_x {
                // If same_sign: a_t*G + b_t*Q == a_h*G + b_h*Q => (a_t - a_h) == (b_h - b_t)*k
                // If !same_sign: a_t*G + b_t*Q == -(a_h*G + b_h*Q) => (a_t + a_h) == -(b_t + b_h)*k
                let (da, db) = if same_sign {
                    (sub_mod(ta, ha, n), sub_mod(hb, tb, n))
                } else {
                    (add_mod(ta, ha, n), neg_mod(add_mod(tb, hb, n), n))
                };
                if db == 0 {
                    break;
                }
                if let Some(inv_db) = inv_mod(db, n) {
                    let k_rec = mul_mod(da, inv_db, n);
                    if curve.scalar_mul(curve.gen, k_rec) == q_pt {
                        return Some(EcRhoResult {
                            ec_ops: ctr.ec_ops,
                            fpm_ops: ctr.fpm_ops,
                            recovered_k: k_rec,
                            verified_on_curve: true,
                            attempts: attempt,
                        });
                    }
                }
                break;
            }
        }
    }
    None
}
