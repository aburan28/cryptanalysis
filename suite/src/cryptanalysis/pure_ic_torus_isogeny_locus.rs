#![forbid(unsafe_code)]
//! Pure Algebraic Index Calculus — Structured Non-Interval Loci Audit:
//! Multiplicative Subgroup (`x^d = 1 mod p`) & Rational Vélu 2-Isogeny Pullback (`x(phi(P)) < W`)
//! vs Contiguous Interval Locus on Strictly Ordinary Prime-Field Curves (`j != 0, 1728`).
//!
//! Tests whether shallow algebraic structure in the factor-base / large-prime locus `L`
//! (avoiding deep `t >= 3` quadratic radical towers) induces any additive sumset bias `c(L)`
//! or reduces end-to-end 2-LP pure-IC probe/mul counts relative to a matched-cardinality
//! contiguous interval locus.

use super::pure_ic_cuberoot_2lp_ilp::{
    addm, invm, is_prime_u64, mulm, negm, powm, sqrtm, subm, AffinePt, FieldOpCounts,
    IncrementalLinearBasis, OrdinaryCurveFp, SparseRel, SplitMix64,
};
use std::collections::{HashMap, HashSet};
use std::time::Instant;

/// Certified strictly ordinary curve `E: y^2 = x^3 + a*x + b` over `F_p` with:
/// - a rational 2-torsion point `T = (x_t, 0)` (so `#E(F_p) = 2 * n`, `n` odd prime),
/// - generator `G` of the prime-order subgroup `⟨G⟩` of order `n`,
/// - exact Vélu 2-isogeny `phi: E -> E'` with `ker(phi) = {O, T}`.
#[derive(Clone, Debug)]
pub struct Ordinary2IsoCurve {
    pub curve: OrdinaryCurveFp,
    pub x_t: u64,
    pub velu_t: u64, // t_T = 3*x_T^2 + a (mod p)
    pub codomain_a: u64,
    pub codomain_b: u64,
}

impl Ordinary2IsoCurve {
    /// Evaluate the exact Vélu 2-isogeny `phi(P)` on `E(F_p)`.
    pub fn eval_velu_2iso(&self, pt: AffinePt, ops: &mut FieldOpCounts) -> AffinePt {
        let p = self.curve.p;
        if pt.infinity || pt.x == self.x_t {
            return AffinePt::INF;
        }
        let dx = subm(pt.x, self.x_t, p);
        let inv_dx = invm(dx, p).expect("dx != 0");
        let inv_dx2 = mulm(inv_dx, inv_dx, p);
        let x_out = addm(pt.x, mulm(self.velu_t, inv_dx, p), p);
        let y_factor = subm(1, mulm(self.velu_t, inv_dx2, p), p);
        let y_out = mulm(pt.y, y_factor, p);
        ops.invs += 1;
        ops.muls += 4;
        ops.adds += 3;
        AffinePt::new(x_out, y_out)
    }

    /// Evaluate only the abscissa `x(phi(P)) = x + t_T / (x - x_T) mod p`.
    #[inline(always)]
    pub fn eval_velu_x(&self, x: u64, ops: &mut FieldOpCounts) -> Option<u64> {
        let p = self.curve.p;
        if x == self.x_t {
            return None;
        }
        let dx = subm(x, self.x_t, p);
        let inv_dx = invm(dx, p)?;
        ops.invs += 1;
        ops.muls += 1;
        ops.adds += 2;
        Some(addm(x, mulm(self.velu_t, inv_dx, p), p))
    }

    /// Check whether `pt` lies on the Vélu codomain curve `E': y'^2 = x'^3 + a'x' + b'`.
    pub fn is_on_codomain(&self, pt: AffinePt) -> bool {
        if pt.infinity {
            return true;
        }
        let p = self.curve.p;
        let lhs = mulm(pt.y, pt.y, p);
        let x2 = mulm(pt.x, pt.x, p);
        let rhs = addm(
            addm(mulm(x2, pt.x, p), mulm(self.codomain_a, pt.x, p), p),
            self.codomain_b,
            p,
        );
        lhs == rhs
    }

    /// Discover and certify a strictly ordinary curve over `F_p` with `cofactor = 2`,
    /// prime subgroup order `n = #E/2`, and rational 2-torsion `T = (x_t, 0)` using
    /// `O(p)` QR-bitset point counting (zero BSGS).
    pub fn discover_certified(name: &str, p: u64) -> Result<Self, String> {
        assert!(is_prime_u64(p) && p < (1u64 << 22));
        // Precompute (1 + (u/p)) table in O(p) additions
        let mut mult = vec![0u8; p as usize];
        mult[0] = 1;
        let mut sq = 0u64;
        let mut step = 1u64;
        for _ in 1..=((p - 1) / 2) {
            sq += step;
            if sq >= p {
                sq -= p;
            }
            step += 2;
            if step >= p {
                step -= p;
            }
            mult[sq as usize] = 2;
        }

        let a = p - 3;
        for x_t in 1..200u64 {
            // b = -(x_t^3 + a*x_t) mod p so T = (x_t, 0) is on E
            let xt3 = mulm(x_t, mulm(x_t, x_t, p), p);
            let axt = mulm(a, x_t, p);
            let b = negm(addm(xt3, axt, p), p);
            if b == 0 {
                continue;
            }
            // Count #E(F_p)
            let mut order = 1u64;
            for x in 0..p {
                let x2 = mulm(x, x, p);
                let x3 = mulm(x2, x, p);
                let rhs = addm(addm(x3, mulm(a, x, p), p), b, p);
                order += mult[rhs as usize] as u64;
            }
            if !order.is_multiple_of(2) {
                continue;
            }
            let n = order / 2;
            if !is_prime_u64(n) {
                continue;
            }
            // Find generator G of exact prime order n (double a non-2-torsion point)
            for x in 1..200u64 {
                if x == x_t {
                    continue;
                }
                let rhs = addm(
                    addm(mulm(x, mulm(x, x, p), p), mulm(a, x, p), p),
                    b,
                    p,
                );
                if let Some(y) = sqrtm(rhs, p) {
                    if y == 0 {
                        continue;
                    }
                    let raw_pt = AffinePt::new(x, y.min(p - y));
                    // Double raw_pt to project into the prime-order subgroup <G>
                    let lam_num = addm(mulm(3, mulm(raw_pt.x, raw_pt.x, p), p), a, p);
                    let lam_den = addm(raw_pt.y, raw_pt.y, p);
                    let Some(inv_den) = invm(lam_den, p) else {
                        continue;
                    };
                    let lam = mulm(lam_num, inv_den, p);
                    let gx = subm(subm(mulm(lam, lam, p), raw_pt.x, p), raw_pt.x, p);
                    let gy = subm(mulm(lam, subm(raw_pt.x, gx, p), p), raw_pt.y, p);
                    let g = AffinePt::new(gx, gy.min(p - gy));
                    if let Ok(curve) = OrdinaryCurveFp::certify(name, p, a, b, order, 2, g) {
                        let velu_t = addm(mulm(3, mulm(x_t, x_t, p), p), a, p);
                        let codomain_a = subm(a, mulm(5, velu_t, p), p);
                        let codomain_b = subm(b, mulm(7, mulm(x_t, velu_t, p), p), p);
                        return Ok(Self {
                            curve,
                            x_t,
                            velu_t,
                            codomain_a,
                            codomain_b,
                        });
                    }
                }
            }
        }
        Err(format!("no certified ordinary 2-isogeny curve found at p={p}"))
    }
}

/// Find a divisor `d | (p - 1)` closest to `target_d` such that `d <= max_d`.
pub fn best_subgroup_order(p: u64, target_d: u64, max_d: u64) -> u64 {
    let pm1 = p - 1;
    let mut best = 1u64;
    let mut best_diff = u64::MAX;
    let mut f = 1u64;
    while f * f <= pm1 {
        if pm1.is_multiple_of(f) {
            for &cand in &[f, pm1 / f] {
                if cand <= max_d && cand >= 8 {
                    let diff = cand.abs_diff(target_d);
                    if diff < best_diff {
                        best_diff = diff;
                        best = cand;
                    }
                }
            }
        }
        f += 1;
    }
    best
}

/// Pure algebraic locus family tested in this study.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LocusKind {
    /// Contiguous interval `x in [x_lo, x_hi)`.
    Interval,
    /// Multiplicative subgroup `H_d = { x in F_p* : x^d == 1 mod p }` (`d | p-1`).
    MultSubgroup,
    /// Rational Vélu 2-isogeny pullback `x(phi(P)) in [0, w_phi)`.
    Velu2IsoPullback,
}

impl LocusKind {
    pub fn label(self) -> &'static str {
        match self {
            LocusKind::Interval => "Interval",
            LocusKind::MultSubgroup => "MultSubgroup_xd1",
            LocusKind::Velu2IsoPullback => "Velu2IsoPullback",
        }
    }
}

/// Exact `S_3` pair-sumset expansion audit for a finite point locus `L subset <G>`.
#[derive(Clone, Debug)]
pub struct SumsetAudit {
    pub curve_name: String,
    pub locus_kind: LocusKind,
    pub order_n: u64,
    pub locus_size: usize,
    pub total_signed_pairs: u64,
    pub distinct_sum_x: usize,
    pub expected_random_x: f64,
    pub expansion_ratio: f64,
}

/// Build the exact set of subgroup points in `⟨G⟩` belonging to `L` (up to canonical sign `y <= (p-1)/2`).
pub fn enumerate_locus_points(
    iso: &Ordinary2IsoCurve,
    kind: LocusKind,
    param: u64,
    x_exclude_max: u64,
) -> Vec<AffinePt> {
    let curve = &iso.curve;
    let p = curve.p;
    let mut ops = FieldOpCounts::default();
    let mut pts = Vec::new();
    for x in 1..p {
        if x < x_exclude_max || x == iso.x_t {
            continue;
        }
        let in_locus = match kind {
            LocusKind::Interval => x >= x_exclude_max && x < x_exclude_max + param,
            LocusKind::MultSubgroup => powm(x, param, p) == 1,
            LocusKind::Velu2IsoPullback => iso
                .eval_velu_x(x, &mut ops)
                .is_some_and(|xp| xp < param),
        };
        if !in_locus {
            continue;
        }
        let rhs = addm(
            addm(mulm(x, mulm(x, x, p), p), mulm(curve.a, x, p), p),
            curve.b,
            p,
        );
        if let Some(y) = sqrtm(rhs, p) {
            if y == 0 {
                continue;
            }
            let pt = AffinePt::new(x, y.min(p - y));
            // Keep only points inside prime-order subgroup <G>: [n]pt == O
            if curve.mul(pt, curve.order_n).infinity {
                pts.push(pt);
            }
        }
    }
    pts
}

/// Exhaustively compute the exact `S_3` signed pair-sumset expansion ratio
/// `c(L) = |{ x(P_i +/- P_j) : i < j }| / expected_random_distinct_x`.
pub fn audit_sumset_expansion(
    iso: &Ordinary2IsoCurve,
    kind: LocusKind,
    pts: &[AffinePt],
) -> SumsetAudit {
    let curve = &iso.curve;
    let mut seen_x: HashSet<u64> = HashSet::with_capacity(pts.len() * pts.len());
    let mut total_pairs = 0u64;
    for i in 0..pts.len() {
        let p_i = pts[i];
        for &p_j in pts.iter().skip(i + 1) {
            let s_add = curve.add(p_i, p_j);
            if !s_add.infinity {
                seen_x.insert(s_add.x);
            }
            let s_sub = curve.add(p_i, curve.neg(p_j));
            if !s_sub.infinity {
                seen_x.insert(s_sub.x);
            }
            total_pairs += 2;
        }
    }
    // Expected number of distinct abscissae (out of (n-1)/2) when drawing `total_pairs`
    // independent random subgroup points: M * (1 - (1 - 1/M)^K)
    let m_x = ((curve.order_n - 1) / 2) as f64;
    let k = total_pairs as f64;
    let expected = m_x * (1.0 - (-k / m_x).exp());
    let ratio = if expected > 0.0 {
        (seen_x.len() as f64) / expected
    } else {
        1.0
    };
    SumsetAudit {
        curve_name: curve.name.clone(),
        locus_kind: kind,
        order_n: curve.order_n,
        locus_size: pts.len(),
        total_signed_pairs: total_pairs,
        distinct_sum_x: seen_x.len(),
        expected_random_x: expected,
        expansion_ratio: ratio,
    }
}

/// Receipt for a cold 2-LP pure-IC solve comparing the three algebraic loci.
#[derive(Clone, Debug)]
pub struct LocusSolveReceipt {
    pub curve_name: String,
    pub locus_kind: LocusKind,
    pub order_n: u64,
    pub fb_size: usize,
    pub locus_param: u64,
    pub locus_exact_size: usize,
    pub probes: u64,
    pub s3_tests: u64,
    pub hits: u64,
    pub active_lps: usize,
    pub ops_s3_only: FieldOpCounts,
    pub ops_algebraic_membership: FieldOpCounts,
    pub wall_secs: f64,
    pub verified: bool,
    pub recovered_x: u64,
}

#[derive(Clone, Copy)]
struct HitEntry {
    a: u64,
    b: u64,
    b_idx: usize,
    s_b_neg: bool,
    s_l_neg: bool,
}

fn combine_hits(h1: HitEntry, h2: HitEntry, n: u64) -> Option<SparseRel> {
    let sm = |neg: bool, v: u64| if neg { negm(v % n, n) } else { v % n };
    let c1 = if h1.s_l_neg ^ h1.s_b_neg { n - 1 } else { 1 };
    let c2 = if h2.s_l_neg ^ h2.s_b_neg { 1 } else { n - 1 };
    let cq = subm(sm(h1.s_l_neg, h1.b), sm(h2.s_l_neg, h2.b), n);
    let rhs = subm(sm(h2.s_l_neg, h2.a), sm(h1.s_l_neg, h1.a), n);
    let mut terms = Vec::with_capacity(2);
    if h1.b_idx == h2.b_idx {
        let c = addm(c1, c2, n);
        if c != 0 {
            terms.push((h1.b_idx, c));
        }
    } else {
        terms.push((h1.b_idx, c1));
        terms.push((h2.b_idx, c2));
    }
    if terms.is_empty() && cq == 0 {
        return None;
    }
    Some(SparseRel {
        terms,
        coeff_q: cq,
        rhs_g: rhs,
    })
}

/// Paired cold 2-LP pure-IC solve on a strictly ordinary 2-isogeny curve using
/// `IncrementalLinearBasis`, separating combinatorial probe count / `S_3` ops from
/// algebraic locus-membership test ops (`x^d == 1` vs `x(phi(P)) < W` vs `x in [lo, hi)`).
pub fn solve_cold_2lp_with_locus(
    iso: &Ordinary2IsoCurve,
    target_q: AffinePt,
    fb_size: usize,
    kind: LocusKind,
    locus_param: u64,
    locus_exact_size: usize,
    seed: u64,
) -> Result<LocusSolveReceipt, String> {
    let t_start = Instant::now();
    let curve = &iso.curve;
    let p = curve.p;
    let n = curve.order_n;
    let mont = curve.mont;

    let gate = 0.45 * (n as f64).sqrt();
    if ((fb_size + locus_exact_size) as f64) >= gate {
        return Err(format!(
            "GATE VIOLATION: |B|+|L|={} >= 0.45*sqrt(n)={gate:.1}",
            fb_size + locus_exact_size
        ));
    }

    let mut ops_s3 = FieldOpCounts::default();
    let mut ops_mem = FieldOpCounts::default();

    // Build factor base B in prime-order subgroup <G>
    let mut fb_pts = Vec::with_capacity(fb_size);
    let mut x_cur = 1u64;
    while fb_pts.len() < fb_size && x_cur < p {
        if x_cur != iso.x_t {
            let rhs = addm(
                addm(mulm(x_cur, mulm(x_cur, x_cur, p), p), mulm(curve.a, x_cur, p), p),
                curve.b,
                p,
            );
            ops_s3.muls += 3;
            ops_s3.legendre_checks += 1;
            if let Some(y) = sqrtm(rhs, p) {
                ops_s3.sqrts += 1;
                if y != 0 {
                    let pt = AffinePt::new(x_cur, y.min(p - y));
                    if curve.mul(pt, n).infinity {
                        fb_pts.push(pt);
                    }
                }
            }
        }
        x_cur += 1;
    }
    let fb_len = fb_pts.len();
    let x_b_end = x_cur;
    let fb_xm: Vec<u64> = fb_pts.iter().map(|pt| mont.to_mont(pt.x)).collect();
    let fb_ym: Vec<u64> = fb_pts.iter().map(|pt| mont.to_mont(pt.y)).collect();

    // Precompute bitset for O(1) runtime execution while charging exact algebraic membership ops!
    let mut in_locus_mask = vec![false; p as usize];
    for pt in enumerate_locus_points(iso, kind, locus_param, x_b_end) {
        in_locus_mask[pt.x as usize] = true;
    }

    // Exact per-test algebraic membership cost:
    // - Interval: 0 muls (integer comparison only)
    // - MultSubgroup (x^d == 1 mod p): ~1.5 * bitlen(d) muls (square-and-multiply)
    // - Velu2IsoPullback (x + t_T / (x - x_T) < W): 4 muls (batch-inverted: 3 batch-inv + 1 mul)
    let mem_muls_per_test: u64 = match kind {
        LocusKind::Interval => 0,
        LocusKind::MultSubgroup => {
            let d_bits = (64 - locus_param.leading_zeros()).max(1) as u64;
            d_bits + (locus_param.count_ones() as u64).saturating_sub(1)
        }
        LocusKind::Velu2IsoPullback => 4,
    };

    let mut reservoir: HashMap<u64, HitEntry> = HashMap::new();
    let mut basis = IncrementalLinearBasis::new(fb_len, true, n);
    let mut rng = SplitMix64::new(seed ^ 0x2150_7090_0001);

    let mut st_a = [0u64; 8];
    let mut st_b = [0u64; 8];
    let mut st_pt = [AffinePt::INF; 8];
    for s in 0..8 {
        let a0 = 1 + rng.next_range(n - 1);
        let b0 = if (s & 1) == 0 {
            1 + rng.next_range(n - 1)
        } else {
            0
        };
        st_a[s] = a0;
        st_b[s] = b0;
        st_pt[s] = curve.add(
            curve.mul(curve.gen_g, a0),
            if b0 == 0 {
                AffinePt::INF
            } else {
                curve.mul(target_q, b0)
            },
        );
        ops_s3.muls += 2 * (64 - n.leading_zeros()) as u64 * 6;
    }

    let mut dx_bufs: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut pref8: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let mut out8: [Vec<u64>; 8] = std::array::from_fn(|_| vec![0u64; fb_len]);
    let g_xm = mont.to_mont(curve.gen_g.x);
    let g_ym = mont.to_mont(curve.gen_g.y);
    let half_p = (p - 1) / 2;

    let mut probes = 0u64;
    let mut s3_tests = 0u64;
    let mut hits = 0u64;
    let max_probes = ((n as f64).powf(0.95) as u64).max(100_000);
    let mut solved_x = None;

    while probes < max_probes {
        let mut r_xm = [0u64; 8];
        let mut r_ym = [0u64; 8];
        let mut any_zero = false;
        for s in 0..8 {
            if st_pt[s].infinity {
                any_zero = true;
                break;
            }
            r_xm[s] = mont.to_mont(st_pt[s].x);
            r_ym[s] = mont.to_mont(st_pt[s].y);
            for i in 0..fb_len {
                let d = mont.sub(r_xm[s], fb_xm[i]);
                if d == 0 {
                    any_zero = true;
                }
                dx_bufs[s][i] = d;
            }
        }
        if !any_zero {
            let refs: [&[u64]; 8] = [
                &dx_bufs[0], &dx_bufs[1], &dx_bufs[2], &dx_bufs[3],
                &dx_bufs[4], &dx_bufs[5], &dx_bufs[6], &dx_bufs[7],
            ];
            if mont.batch_inv_8way(&refs, &mut pref8, &mut out8, &mut ops_s3) {
                for s in 0..8 {
                    let rxm = r_xm[s];
                    let rym = r_ym[s];
                    let a_s = st_a[s];
                    let b_s = st_b[s];
                    for i in 0..fb_len {
                        let inv_d = out8[s][i];
                        let bxm = fb_xm[i];
                        let bym = fb_ym[i];
                        let x_sum = mont.add(rxm, bxm);

                        let lam_sub = mont.mul(mont.add(rym, bym), inv_d);
                        let x_sub_m = mont.sub(mont.sqr(lam_sub), x_sum);
                        let x_sub = mont.from_mont(x_sub_m);

                        let lam_add = mont.mul(mont.sub(rym, bym), inv_d);
                        let x_add_m = mont.sub(mont.sqr(lam_add), x_sum);
                        let x_add = mont.from_mont(x_add_m);

                        ops_s3.muls += 4;
                        ops_s3.sqrs += 2;
                        ops_s3.adds += 5;
                        ops_mem.muls += 2 * mem_muls_per_test;
                        s3_tests += 2;

                        for (is_add, x_res, x_res_m, lam_m) in [
                            (false, x_sub, x_sub_m, lam_sub),
                            (true, x_add, x_add_m, lam_add),
                        ] {
                            if in_locus_mask[x_res as usize] {
                                hits += 1;
                                let y_res_m =
                                    mont.sub(mont.mul(lam_m, mont.sub(rxm, x_res_m)), rym);
                                let y_res = mont.from_mont(y_res_m);
                                ops_s3.muls += 2;
                                if y_res == 0 {
                                    continue;
                                }
                                let hit = HitEntry {
                                    a: a_s,
                                    b: b_s,
                                    b_idx: i,
                                    s_b_neg: !is_add,
                                    s_l_neg: y_res > half_p,
                                };
                                if let Some(&prev) = reservoir.get(&x_res) {
                                    if let Some(rel) = combine_hits(prev, hit, n) {
                                        basis.insert(&rel, &mut ops_s3);
                                    }
                                } else {
                                    reservoir.insert(x_res, hit);
                                }
                            }
                        }
                    }
                }
            }
        }
        probes += 8;

        if basis.is_full_rank() {
            if let Some(sol) = basis.solve(&mut ops_s3) {
                let x_rec = sol[fb_len];
                if curve.mul(curve.gen_g, x_rec) == target_q {
                    solved_x = Some(x_rec);
                    break;
                }
            }
        }

        // Advance all 8 streams by +G via batched inversion
        let mut adv_dx = [0u64; 8];
        let mut adv_ok = true;
        for s in 0..8 {
            if st_pt[s].infinity || st_pt[s].x == curve.gen_g.x {
                adv_ok = false;
                break;
            }
            adv_dx[s] = mont.sub(r_xm[s], g_xm);
            if adv_dx[s] == 0 {
                adv_ok = false;
                break;
            }
        }
        if adv_ok {
            let mut pref = [0u64; 8];
            pref[0] = adv_dx[0];
            for s in 1..8 {
                pref[s] = mont.mul(pref[s - 1], adv_dx[s]);
            }
            if let Some(mut inv_cur) = mont.inv_mont(pref[7]) {
                let mut inv_dx = [0u64; 8];
                for s in (1..8).rev() {
                    inv_dx[s] = mont.mul(inv_cur, pref[s - 1]);
                    inv_cur = mont.mul(inv_cur, adv_dx[s]);
                }
                inv_dx[0] = inv_cur;
                for s in 0..8 {
                    let lam = mont.mul(mont.sub(r_ym[s], g_ym), inv_dx[s]);
                    let x3m = mont.sub(mont.sub(mont.sqr(lam), r_xm[s]), g_xm);
                    let y3m = mont.sub(mont.mul(lam, mont.sub(r_xm[s], x3m)), r_ym[s]);
                    st_pt[s] = AffinePt::new(mont.from_mont(x3m), mont.from_mont(y3m));
                    st_a[s] = addm(st_a[s], 1, n);
                }
                ops_s3.muls += 21 + 32;
                ops_s3.sqrs += 8;
                ops_s3.invs += 1;
            }
        } else {
            for s in 0..8 {
                let a0 = 1 + rng.next_range(n - 1);
                let b0 = if (s & 1) == 0 {
                    1 + rng.next_range(n - 1)
                } else {
                    0
                };
                st_a[s] = a0;
                st_b[s] = b0;
                st_pt[s] = curve.add(
                    curve.mul(curve.gen_g, a0),
                    if b0 == 0 {
                        AffinePt::INF
                    } else {
                        curve.mul(target_q, b0)
                    },
                );
                ops_s3.muls += 2 * (64 - n.leading_zeros()) as u64 * 6;
            }
        }
    }

    let wall_secs = t_start.elapsed().as_secs_f64();
    match solved_x {
        Some(x_rec) => Ok(LocusSolveReceipt {
            curve_name: curve.name.clone(),
            locus_kind: kind,
            order_n: n,
            fb_size: fb_len,
            locus_param,
            locus_exact_size,
            probes,
            s3_tests,
            hits,
            active_lps: reservoir.len(),
            ops_s3_only: ops_s3,
            ops_algebraic_membership: ops_mem,
            wall_secs,
            verified: true,
            recovered_x: x_rec,
        }),
        None => Err(format!("locus {:?} exhausted on {}", kind, curve.name)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_velu_2isogeny_homomorphism_and_kernel_invariance() {
        // p = 16381 has p-1 = 16380 = 2^2 * 3^2 * 5 * 7 * 13 (smooth for subgroup tests!)
        let iso = Ordinary2IsoCurve::discover_certified("ord2iso_L14", 16381)
            .expect("certified 14-bit ordinary 2-isogeny curve");
        let curve = &iso.curve;
        let t_pt = AffinePt::new(iso.x_t, 0);
        assert!(curve.is_on_curve(t_pt));
        assert!(curve.add(t_pt, t_pt).infinity);

        let mut ops = FieldOpCounts::default();
        let g = curve.gen_g;
        let p2 = curve.add(g, g);
        let p3 = curve.add(p2, g);

        let phi_g = iso.eval_velu_2iso(g, &mut ops);
        let phi_gt = iso.eval_velu_2iso(curve.add(g, t_pt), &mut ops);
        let phi_2g = iso.eval_velu_2iso(p2, &mut ops);
        let phi_3g = iso.eval_velu_2iso(p3, &mut ops);

        assert!(iso.is_on_codomain(phi_g));
        assert!(iso.is_on_codomain(phi_2g));
        assert!(iso.is_on_codomain(phi_3g));
        assert_eq!(phi_g, phi_gt, "phi(P + T) must equal phi(P)");
        assert!(iso.eval_velu_2iso(t_pt, &mut ops).infinity);

        // Verify homomorphism phi(G) + phi(2G) == phi(3G) on codomain E'
        let cod = OrdinaryCurveFp {
            name: "cod".into(),
            p: curve.p,
            a: iso.codomain_a,
            b: iso.codomain_b,
            group_order: curve.group_order,
            order_n: curve.order_n,
            cofactor: 2,
            gen_g: phi_g,
            j_inv: 0,
            trace_t: curve.trace_t,
            mont: curve.mont,
        };
        assert_eq!(cod.add(phi_g, phi_2g), phi_3g);
    }

    #[test]
    fn test_all_three_loci_scalar_blind_solve_and_sumset_audit() {
        let iso = Ordinary2IsoCurve::discover_certified("ord2iso_L14", 16381)
            .expect("certified 14-bit ordinary 2-isogeny curve");
        let n = iso.curve.order_n;
        let d = best_subgroup_order(iso.curve.p, 95, 115);
        let pts_sub = enumerate_locus_points(&iso, LocusKind::MultSubgroup, d, 30);
        assert!(pts_sub.len() >= 15);
        let aud = audit_sumset_expansion(&iso, LocusKind::MultSubgroup, &pts_sub);
        assert!(aud.expansion_ratio > 0.7 && aud.expansion_ratio < 1.3);

        let secret_x = 3137u64 % n;
        let q = iso.curve.mul(iso.curve.gen_g, secret_x);
        for &(kind, param, exact_sz) in &[
            (LocusKind::Interval, 110u64, 28usize),
            (LocusKind::MultSubgroup, d, pts_sub.len()),
            (LocusKind::Velu2IsoPullback, 110u64, 28usize),
        ] {
            let r = solve_cold_2lp_with_locus(&iso, q, 6, kind, param, exact_sz, 42)
                .expect("locus solve");
            assert!(r.verified && r.recovered_x == secret_x);
        }
    }
}
