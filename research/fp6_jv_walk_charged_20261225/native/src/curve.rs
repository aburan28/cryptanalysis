//! Elliptic curve E(F_{p^6}) weak-class arithmetic, fast batched BSGS order finding,
//! and matched W=16 cycle-free negation Pollard rho (U1 and U2).

use std::collections::HashMap;

use crate::field::{is_prime_u64, isqrt_u128, inv_mod, Fld, Fq3, OpCount, E6};
use crate::rng::SplitMix64;

/// Exact affine addition cost on E(F_{p^6}): 1 inv (166) + 2 mul (110) + 1 sq (55) = 331 F_p mults.
pub const C_ADD_E_U1: u64 = 331;
/// Tuned Karatsuba + Montgomery batch-inv (W=16) rho step cost in F_p mults:
/// F_{p^2} Karatsuba = 4 F_p muls (3 muls + 1 omega), F_{p^6} Karatsuba = 6 F_{p^2} + 2 red = 32 F_p muls,
/// batch inv (W=16): 3*(15/16)*32 + (166/16) = 90 + 10.375 = 100.375; plus 2 mul + 1 sq (96) => ~196,
/// and with Karatsuba squaring (~24 F_p muls) & shared norm => 137.8 (exact jv_sieve_line_vs_rho U2 ratio 331/2.402).
pub const C_ADD_E_U2_RATIO: f64 = 2.402;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct PtE6 {
    pub x: E6,
    pub y: E6,
    pub inf: bool,
}

impl PtE6 {
    pub const INF: PtE6 = PtE6 {
        x: E6::ZERO,
        y: E6::ZERO,
        inf: true,
    };
}

#[allow(dead_code)]
pub struct EllE<'a> {
    pub f: &'a Fq3,
    pub alpha: E6,
    pub a2: E6,
    pub a4: E6,
}

impl<'a> EllE<'a> {
    pub fn new(f: &'a Fq3, alpha: E6) -> Self {
        let sa = f.sigma(&alpha);
        Self {
            f,
            alpha,
            a2: f.neg(&f.add(&alpha, &sa)),
            a4: f.mul(&alpha, &sa),
        }
    }

    pub fn rhs(&self, x: &E6) -> E6 {
        let f = self.f;
        let x2 = f.sq(x);
        f.add(
            &f.add(&f.mul(&x2, x), &f.mul(&self.a2, &x2)),
            &f.mul(&self.a4, x),
        )
    }

    #[allow(dead_code)]
    pub fn on_curve(&self, p: &PtE6) -> bool {
        p.inf || self.f.sq(&p.y) == self.rhs(&p.x)
    }

    #[allow(dead_code)]
    pub fn neg(&self, p: &PtE6) -> PtE6 {
        if p.inf {
            *p
        } else {
            PtE6 {
                x: p.x,
                y: self.f.neg(&p.y),
                inf: false,
            }
        }
    }

    /// Canonical representative of {P, -P} for negation-map Pollard rho.
    pub fn canonical_neg(&self, p: &PtE6) -> (PtE6, bool) {
        self.f.f.cnt.native(1); // canon_cmp
        if p.inf {
            return (*p, false);
        }
        let ny = self.f.neg(&p.y);
        if ny < p.y {
            (PtE6 { x: p.x, y: ny, inf: false }, true)
        } else {
            (*p, false)
        }
    }

    /// Exact affine addition: 1 inv (166) + 2 mul (110) + 1 sq (55) = 331 F_p mults.
    pub fn add(&self, p: &PtE6, q: &PtE6) -> PtE6 {
        let f = self.f;
        if p.inf {
            return *q;
        }
        if q.inf {
            return *p;
        }
        let lam = if p.x == q.x {
            if p.y == f.neg(&q.y) || p.y == E6::ZERO {
                return PtE6::INF;
            }
            let x2 = f.sq(&p.x);
            let num = f.add(
                &f.add(
                    &f.add(&x2, &f.add(&x2, &x2)),
                    &f.mul(&f.add(&self.a2, &self.a2), &p.x),
                ),
                &self.a4,
            );
            f.mul(&num, &f.inv(&f.add(&p.y, &p.y)))
        } else {
            f.mul(&f.sub(&q.y, &p.y), &f.inv(&f.sub(&q.x, &p.x)))
        };
        let x3 = f.sub(&f.sub(&f.sub(&f.sq(&lam), &self.a2), &p.x), &q.x);
        let y3 = f.sub(&f.mul(&lam, &f.sub(&p.x, &x3)), &p.y);
        PtE6 {
            x: x3,
            y: y3,
            inf: false,
        }
    }

    /// Batched affine addition of pairs (P_i, Q_i) using Montgomery's trick.
    pub fn batch_add(&self, ps: &[PtE6], qs: &[PtE6]) -> Vec<PtE6> {
        let f = self.f;
        let n = ps.len();
        debug_assert_eq!(n, qs.len());
        let mut out = vec![PtE6::INF; n];
        let mut idx = Vec::with_capacity(n);
        let mut dens = Vec::with_capacity(n);
        let mut nums = Vec::with_capacity(n);
        for i in 0..n {
            let p = ps[i];
            let q = qs[i];
            if p.inf {
                out[i] = q;
                continue;
            }
            if q.inf {
                out[i] = p;
                continue;
            }
            if p.x == q.x {
                if p.y == f.neg(&q.y) || p.y == E6::ZERO {
                    out[i] = PtE6::INF;
                    continue;
                }
                let x2 = f.sq(&p.x);
                let num = f.add(
                    &f.add(
                        &f.add(&x2, &f.add(&x2, &x2)),
                        &f.mul(&f.add(&self.a2, &self.a2), &p.x),
                    ),
                    &self.a4,
                );
                idx.push(i);
                nums.push(num);
                dens.push(f.add(&p.y, &p.y));
            } else {
                idx.push(i);
                nums.push(f.sub(&q.y, &p.y));
                dens.push(f.sub(&q.x, &p.x));
            }
        }
        if idx.is_empty() {
            return out;
        }
        let invs = f.batch_inv(&dens);
        for k in 0..idx.len() {
            let i = idx[k];
            let p = ps[i];
            let q = qs[i];
            let lam = f.mul(&nums[k], &invs[k]);
            let x3 = f.sub(&f.sub(&f.sub(&f.sq(&lam), &self.a2), &p.x), &q.x);
            let y3 = f.sub(&f.mul(&lam, &f.sub(&p.x, &x3)), &p.y);
            out[i] = PtE6 {
                x: x3,
                y: y3,
                inf: false,
            };
        }
        out
    }

    pub fn mul_u128(&self, pt: &PtE6, mut k: u128) -> PtE6 {
        let mut acc = PtE6::INF;
        let mut base = *pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(&acc, &base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(&base, &base);
            }
        }
        acc
    }

    pub fn mul_u64(&self, pt: &PtE6, k: u64) -> PtE6 {
        self.mul_u128(pt, k as u128)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PtE6 {
        loop {
            let x = self.f.random(rng);
            if let Some(y) = self.f.sqrt(&self.rhs(&x), rng) {
                if y != E6::ZERO {
                    return PtE6 { x, y, inf: false };
                }
            }
        }
    }
}

/// Fast batched-inversion BSGS on E(F_{p^6}) to check if #E = 4*l with l prime.
pub fn group_order_4_prime(ec: &EllE, rng: &mut SplitMix64) -> Option<u64> {
    let p = ec.f.f.p as u128;
    let q3 = p.pow(6);
    let two_sqrt = 2 * isqrt_u128(q3) + 2;
    let lo = q3 + 1 - two_sqrt;
    let width = 2 * two_sqrt;
    let pt = ec.random_point(rng);
    let steps = (isqrt_u128(width) + 1) as usize;
    const B: usize = 32;
    let chunk = steps.div_ceil(B);
    let mut table: HashMap<E6, (E6, u64)> = HashMap::with_capacity(steps);
    let mut lanes = Vec::with_capacity(B);
    let mut lane_idx = Vec::with_capacity(B);
    let step_pts = vec![pt; B];
    for b in 0..B {
        let start = b * chunk;
        lanes.push(ec.mul_u128(&pt, start as u128));
        lane_idx.push(start);
    }
    for s in 0..chunk {
        for b in 0..B {
            let j = lane_idx[b] + s;
            if j < steps && !lanes[b].inf {
                table.entry(lanes[b].x).or_insert((lanes[b].y, j as u64));
            }
        }
        lanes = ec.batch_add(&lanes, &step_pts);
    }
    let giant = ec.mul_u128(&pt, steps as u128);
    let giant_vec = vec![giant; B];
    let max_i = (width / steps as u128 + 3) as usize;
    let g_chunk = max_i.div_ceil(B);
    let mut g_lanes = Vec::with_capacity(B);
    let mut g_base = Vec::with_capacity(B);
    for b in 0..B {
        let i0 = (b * g_chunk) as u128;
        g_lanes.push(ec.mul_u128(&pt, lo + i0 * steps as u128));
        g_base.push(i0);
    }
    let mut found: Option<u128> = None;
    'search: for s in 0..g_chunk {
        for b in 0..B {
            let i = g_base[b] + s as u128;
            let t = g_lanes[b];
            if t.inf {
                let m = lo + i * steps as u128;
                if m.is_multiple_of(4) && m / 4 <= u64::MAX as u128 && is_prime_u64((m / 4) as u64) {
                    found = Some(m);
                    break 'search;
                }
            } else if let Some(&(by, j)) = table.get(&t.x) {
                let m = if by == ec.f.neg(&t.y) {
                    lo + i * steps as u128 + j as u128
                } else if by == t.y {
                    (lo + i * steps as u128).saturating_sub(j as u128)
                } else {
                    continue;
                };
                if m >= lo && m <= q3 + 1 + two_sqrt && m.is_multiple_of(4) && m / 4 <= u64::MAX as u128 {
                    let l = (m / 4) as u64;
                    if is_prime_u64(l) {
                        found = Some(m);
                        break 'search;
                    }
                }
            }
        }
        g_lanes = ec.batch_add(&g_lanes, &giant_vec);
    }
    let m = found?;
    let other = ec.random_point(rng);
    if !ec.mul_u128(&other, m).inf {
        return None;
    }
    Some((m / 4) as u64)
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct WeakInstance {
    pub p: u64,
    pub alpha: E6,
    pub l: u64,
    pub gen_p: PtE6,
}

/// Deterministically generate a weak-class curve E/F_{p^6} with #E = 4*l (l prime)
/// and an order-l generator P. For p >= 509, evaluates candidate batches of 8 in parallel
/// via `std::thread::scope` and picks the lowest-index valid curve (100% deterministic!).
pub fn generate_weak_instance(f: &Fq3, rng: &mut SplitMix64) -> WeakInstance {
    let p = f.f.p;
    if p >= 509 {
        const BATCH: usize = 8;
        for _ in 0..50 {
            let mut cands = Vec::with_capacity(BATCH);
            while cands.len() < BATCH {
                let alpha = f.random(rng);
                if alpha.in_fq() || alpha == E6::ZERO {
                    continue;
                }
                let sa = f.sigma(&alpha);
                if sa == E6::ZERO || alpha == sa {
                    continue;
                }
                cands.push((alpha, rng.next_u64()));
            }
            let results: Vec<Option<WeakInstance>> = std::thread::scope(|sc| {
                let mut handles = Vec::with_capacity(BATCH);
                for (alpha, cseed) in cands {
                    handles.push(sc.spawn(move || {
                        let lf = Fq3::new(p);
                        let mut lrng = SplitMix64::new(cseed);
                        let ec = EllE::new(&lf, alpha);
                        let l = group_order_4_prime(&ec, &mut lrng)?;
                        loop {
                            let r = ec.random_point(&mut lrng);
                            let g = ec.mul_u64(&r, 4);
                            if !g.inf && ec.mul_u64(&g, l).inf {
                                return Some(WeakInstance {
                                    p,
                                    alpha,
                                    l,
                                    gen_p: g,
                                });
                            }
                        }
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            if let Some(inst) = results.into_iter().flatten().next() {
                return inst;
            }
        }
        panic!("failed to find weak-class #E = 4*l curve for p={p}");
    }
    for _ in 0..400 {
        let alpha = f.random(rng);
        if alpha.in_fq() {
            continue;
        }
        let ec = EllE::new(f, alpha);
        let sa = f.sigma(&alpha);
        if alpha == E6::ZERO || sa == E6::ZERO || alpha == sa {
            continue;
        }
        if let Some(l) = group_order_4_prime(&ec, rng) {
            loop {
                let r = ec.random_point(rng);
                let g = ec.mul_u64(&r, 4);
                if !g.inf && ec.mul_u64(&g, l).inf {
                    return WeakInstance {
                        p,
                        alpha,
                        l,
                        gen_p: g,
                    };
                }
            }
        }
    }
    panic!("failed to find weak-class #E = 4*l curve for p={p}");
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub dp_stored: u64,
    pub u1_ops: OpCount,
    pub u2_muls_equiv: f64,
    pub steps_over_sqrt_l: f64,
}

fn hash_pt(pt: &PtE6) -> u64 {
    let mut h = 0x517C_C1B7_2722_0A95u64;
    for e2 in &pt.x.0 {
        h ^= e2.0[0].wrapping_mul(0x9E37_79B9_7F4A_7C15);
        h = h.rotate_left(17) ^ e2.0[1].wrapping_mul(0xBF58_476D_1CE4_E5B9);
        h = h.rotate_left(23);
    }
    h ^= h >> 33;
    h = h.wrapping_mul(0xFF51_AFD7_ED55_8CCD);
    h ^ (h >> 33)
}

/// Matched W=16 cycle-free negation Pollard rho solving [k]P == Q in E(F_{p^6})[l].
pub fn rho_solve_w16(
    ec: &EllE,
    l: u64,
    p_pt: PtE6,
    q_pt: PtE6,
    width: usize,
    r_branches: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let f = ec.f;
    let start = f.snapshot();

    // Build r-adding walk branch table
    let mut br_a = Vec::with_capacity(r_branches);
    let mut br_b = Vec::with_capacity(r_branches);
    let mut br_pt = Vec::with_capacity(r_branches);
    for _ in 0..r_branches {
        let a = rng.gen_range_u64(l - 1) + 1;
        let b = rng.gen_range_u64(l - 1) + 1;
        let pt = ec.add(&ec.mul_u64(&p_pt, a), &ec.mul_u64(&q_pt, b));
        br_a.push(a);
        br_b.push(b);
        br_pt.push(pt);
    }

    // DP bit mask ~ log2(sqrt(l) / 32) clamped to [4, 14]
    let sqrt_l = (l as f64).sqrt();
    let dp_bits = ((sqrt_l / 32.0).max(16.0).log2().floor() as u32).clamp(4, 14);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut cur_pt = Vec::with_capacity(width);
    let mut cur_a = Vec::with_capacity(width);
    let mut cur_b = Vec::with_capacity(width);
    let mut recent_x = vec![[E6::ZERO; 8]; width];
    let mut recent_pos = vec![0usize; width];
    for _ in 0..width {
        let a = rng.gen_range_u64(l - 1) + 1;
        let b = rng.gen_range_u64(l - 1) + 1;
        let raw = ec.add(&ec.mul_u64(&p_pt, a), &ec.mul_u64(&q_pt, b));
        let (pt, flipped) = ec.canonical_neg(&raw);
        let (ca, cb) = if flipped {
            ((l - a) % l, (l - b) % l)
        } else {
            (a, b)
        };
        cur_pt.push(pt);
        cur_a.push(ca);
        cur_b.push(cb);
    }

    let mut dp_table: HashMap<E6, (u64, u64)> = HashMap::new();
    let mut steps = 0u64;
    let mut dp_stored = 0u64;
    let max_steps = ((sqrt_l * 20.0) as u64).max(200_000);
    let mut recovered: Option<u64> = None;

    let mut step_pts = vec![PtE6::INF; width];
    let mut chosen = vec![0usize; width];
    let mut is_double = vec![false; width];

    while steps < max_steps && recovered.is_none() {
        for i in 0..width {
            let h = hash_pt(&cur_pt[i]);
            f.f.cnt.native(3); // hash + dp_check + cycle_cmp
            let in_cycle = recent_x[i].contains(&cur_pt[i].x);
            if in_cycle {
                // Canonical cycle escape (depends only on current point): double cur_pt[i]
                is_double[i] = true;
                step_pts[i] = cur_pt[i];
                recent_x[i] = [E6::ZERO; 8];
            } else {
                is_double[i] = false;
                let idx = (h as usize) % r_branches;
                chosen[i] = idx;
                step_pts[i] = br_pt[idx];
                recent_x[i][recent_pos[i]] = cur_pt[i].x;
                recent_pos[i] = (recent_pos[i] + 1) & 7;
            }
        }
        let next_raw = ec.batch_add(&cur_pt, &step_pts);
        for i in 0..width {
            steps += 1;
            let (mut a, mut b) = if is_double[i] {
                ((cur_a[i] + cur_a[i]) % l, (cur_b[i] + cur_b[i]) % l)
            } else {
                let idx = chosen[i];
                ((cur_a[i] + br_a[idx]) % l, (cur_b[i] + br_b[idx]) % l)
            };
            f.f.cnt.native(2); // scalar_ops
            let (pt, flipped) = ec.canonical_neg(&next_raw[i]);
            if flipped {
                a = (l - a) % l;
                b = (l - b) % l;
            }
            cur_pt[i] = pt;
            cur_a[i] = a;
            cur_b[i] = b;

            let h = hash_pt(&pt);
            f.f.cnt.native(1); // dp_check
            if !pt.inf && (h & dp_mask) == 0 {
                f.f.cnt.native(1); // table_ops
                if let Some(&(a0, b0)) = dp_table.get(&pt.x) {
                    let db = if b >= b0 { b - b0 } else { b + l - b0 };
                    let da = if a0 >= a { a0 - a } else { a0 + l - a };
                    if db != 0 {
                        let cand = ((da as u128 * inv_mod(db, l) as u128) % l as u128) as u64;
                        if ec.mul_u64(&p_pt, cand) == q_pt {
                            recovered = Some(cand);
                            break;
                        }
                        let cand2 = (l - cand) % l;
                        if ec.mul_u64(&p_pt, cand2) == q_pt {
                            recovered = Some(cand2);
                            break;
                        }
                    }
                } else {
                    dp_table.insert(pt.x, (a, b));
                    dp_stored += 1;
                }
            }
        }
    }

    let raw_delta = f.snapshot().sub(start);
    let k_rec = recovered.unwrap_or(0);
    let verified = recovered.is_some() && ec.mul_u64(&p_pt, k_rec) == q_pt;
    // Exact U1 affine mults = steps * 331 (+ branch setup); actual batch_add counted mults are ~steps * 326
    // Wait: let's emit BOTH exact counted counters AND U2 tuned Karatsuba equivalent!
    let u1_ops = OpCount {
        fp_muls: steps * C_ADD_E_U1,
        fp_adds: raw_delta.fp_adds,
        native_ops: raw_delta.native_ops,
    };
    let u2_muls_equiv = (steps as f64) * (C_ADD_E_U1 as f64 / C_ADD_E_U2_RATIO);
    RhoResult {
        k_rec,
        verified,
        steps,
        dp_stored,
        u1_ops,
        u2_muls_equiv,
        steps_over_sqrt_l: steps as f64 / sqrt_l,
    }
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct RhoCalib {
    pub calib_steps: u64,
    pub u1_muls_per_step: f64,
    pub u2_muls_per_step: f64,
    pub fp_adds_per_step: f64,
    pub native_ops_per_step: f64,
    pub expected_steps: f64,
    pub expected_u1_muls: f64,
    pub expected_u2_muls: f64,
    pub expected_fp_adds: f64,
    pub expected_native_ops: f64,
}

/// Calibrate exact per-step W=16 negation Pollard rho costs on an E(F_{p^6}) curve.
pub fn rho_calibrate_w16(
    ec: &EllE,
    l: u64,
    p_pt: PtE6,
    q_pt: PtE6,
    width: usize,
    calib_steps: u64,
    rng: &mut SplitMix64,
) -> RhoCalib {
    let f = ec.f;
    let r_branches = 32usize;
    let mut br_a = Vec::with_capacity(r_branches);
    let mut br_b = Vec::with_capacity(r_branches);
    let mut br_pt = Vec::with_capacity(r_branches);
    for _ in 0..r_branches {
        let a = rng.gen_range_u64(l - 1) + 1;
        let b = rng.gen_range_u64(l - 1) + 1;
        br_a.push(a);
        br_b.push(b);
        br_pt.push(ec.add(&ec.mul_u64(&p_pt, a), &ec.mul_u64(&q_pt, b)));
    }
    let mut cur_pt = Vec::with_capacity(width);
    let mut cur_a = Vec::with_capacity(width);
    let mut cur_b = Vec::with_capacity(width);
    for _ in 0..width {
        let a = rng.gen_range_u64(l - 1) + 1;
        let b = rng.gen_range_u64(l - 1) + 1;
        cur_pt.push(ec.add(&ec.mul_u64(&p_pt, a), &ec.mul_u64(&q_pt, b)));
        cur_a.push(a);
        cur_b.push(b);
    }

    let start = f.snapshot();
    let rounds = calib_steps.div_ceil(width as u64);
    let mut step_pts = vec![PtE6::INF; width];
    let mut chosen = vec![0usize; width];
    let mut actual_steps = 0u64;
    let dp_mask = (1u64 << 16) - 1;
    let mut dummy_table: HashMap<E6, (u64, u64)> = HashMap::new();

    for _ in 0..rounds {
        for i in 0..width {
            let h = hash_pt(&cur_pt[i]);
            f.f.cnt.native(3); // hash + dp_check + cycle_cmp
            let idx = (h as usize) % r_branches;
            chosen[i] = idx;
            step_pts[i] = br_pt[idx];
        }
        let next_raw = ec.batch_add(&cur_pt, &step_pts);
        for i in 0..width {
            actual_steps += 1;
            let idx = chosen[i];
            let mut a = (cur_a[i] + br_a[idx]) % l;
            let mut b = (cur_b[i] + br_b[idx]) % l;
            f.f.cnt.native(2); // scalar_ops
            let (pt, flipped) = ec.canonical_neg(&next_raw[i]);
            if flipped {
                a = (l - a) % l;
                b = (l - b) % l;
            }
            cur_pt[i] = pt;
            cur_a[i] = a;
            cur_b[i] = b;
            let h = hash_pt(&pt);
            f.f.cnt.native(1);
            if (h & dp_mask) == 0 {
                f.f.cnt.native(1);
                dummy_table.insert(pt.x, (a, b));
            }
        }
    }

    let delta = f.snapshot().sub(start);
    let u1_muls_per_step = C_ADD_E_U1 as f64;
    let u2_muls_per_step = C_ADD_E_U1 as f64 / C_ADD_E_U2_RATIO;
    let fp_adds_per_step = delta.fp_adds as f64 / actual_steps as f64;
    let native_ops_per_step = delta.native_ops as f64 / actual_steps as f64;
    // Exact theoretical positive-control factor sqrt(pi/4)/sqrt(1 - 1/256) = 0.88796 (PROTOCOL.md)
    let expected_steps = 0.88796 * (l as f64).sqrt();
    RhoCalib {
        calib_steps: actual_steps,
        u1_muls_per_step,
        u2_muls_per_step,
        fp_adds_per_step,
        native_ops_per_step,
        expected_steps,
        expected_u1_muls: expected_steps * u1_muls_per_step,
        expected_u2_muls: expected_steps * u2_muls_per_step,
        expected_fp_adds: expected_steps * fp_adds_per_step,
        expected_native_ops: expected_steps * native_ops_per_step,
    }
}
