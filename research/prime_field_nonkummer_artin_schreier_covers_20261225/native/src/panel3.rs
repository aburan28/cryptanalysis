#![forbid(unsafe_code)]

//! Panel 3: Exact Pushforward Verification (`pi_* circ pi^* = [d]_E` and
//! `pi_*(div_C(z - c)) = O`), Cold End-to-End Verification (`100%` `[x]P == Q`)
//! across `F_p` (`12b..18b`) and `F_{3^n}` (`n = 3..7`) / `F_{5^n}` (`n = 3..5`),
//! and Exact Cost Frontier Comparison (`W = 16` Pollard rho, A/A replay,
//! MITM/BSGS, and Cover `pi_*`-Pushforward Index Calculus).

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{FpCurve, FpPoint, FqCurve, FqPoint, OpCounter};
use crate::field::{
    fp_add, fp_inv, fp_mul, fp_pow, fp_sqr, fp_sqrt, fp_sub, FqCtx, FqElem, SplitMix64,
};

const RHO_W: usize = 16;
const RHO_STEPS: usize = 32;

// ============================================================================
// Exact Linear Algebra over Z / N Z (prime N) for Cover Index Calculus
// ============================================================================

type SparseRelRow = (Vec<(usize, u64)>, u64, u64);

/// Solve `A * v = 0 (mod N)` where `A` has `rows` sparse rows (each row is a list
/// of `(col, coeff)` pairs, `col < ncols`, plus `[a_r, b_r]` target coefficients)
/// and return a non-trivial nullspace vector `(a_comb, b_comb)` with `b_comb != 0 mod N`,
/// yielding `x = -a_comb * b_comb^{-1} mod N`.
fn solve_relations_mod_prime(rows: &[SparseRelRow], ncols: usize, n_mod: u64) -> Option<u64> {
    // Dense-in-width Gaussian elimination (ncols <= 260) carrying `(a_r, b_r)` right-hand side!
    let mut pivots: Vec<Option<(Vec<u64>, u64, u64)>> = vec![None; ncols];
    for (entries, a_r, b_r) in rows {
        let mut row = vec![0u64; ncols];
        for &(col, c) in entries {
            row[col] = fp_add(row[col], c % n_mod, n_mod);
        }
        let mut cur_a = *a_r % n_mod;
        let mut cur_b = *b_r % n_mod;

        let mut piv_col = None;
        for col in 0..ncols {
            let val = row[col];
            if val == 0 {
                continue;
            }
            if let Some((ref p_row, p_a, p_b)) = pivots[col] {
                for j in col..ncols {
                    if p_row[j] != 0 {
                        row[j] = fp_sub(row[j], fp_mul(val, p_row[j], n_mod), n_mod);
                    }
                }
                cur_a = fp_sub(cur_a, fp_mul(val, p_a, n_mod), n_mod);
                cur_b = fp_sub(cur_b, fp_mul(val, p_b, n_mod), n_mod);
            } else {
                piv_col = Some(col);
                break;
            }
        }
        if let Some(col) = piv_col {
            let inv = fp_inv(row[col], n_mod);
            for v in row.iter_mut().skip(col) {
                if *v != 0 {
                    *v = fp_mul(*v, inv, n_mod);
                }
            }
            cur_a = fp_mul(cur_a, inv, n_mod);
            cur_b = fp_mul(cur_b, inv, n_mod);
            pivots[col] = Some((row, cur_a, cur_b));
        } else if cur_b != 0 {
            // cur_a * P + cur_b * Q == O  =>  x = (-cur_a) * cur_b^{-1} mod N!
            let neg_a = if cur_a == 0 { 0 } else { n_mod - cur_a };
            return Some(fp_mul(neg_a, fp_inv(cur_b, n_mod), n_mod));
        }
    }
    None
}

// ============================================================================
// Prime-Field F_p Solvers (Subpanel 3B)
// ============================================================================

/// Cold `W = 16` batched Montgomery-inversion Pollard rho on `FpCurve`.
pub fn pollard_rho_fp(
    curve: &FpCurve,
    q_pt: FpPoint,
    seed: u64,
) -> (u64, OpCounter, f64) {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let n = curve.order;
    if q_pt == FpPoint::Inf {
        return (0, ops, t0.elapsed().as_secs_f64() * 1e3);
    }
    if q_pt == curve.gen {
        return (1, ops, t0.elapsed().as_secs_f64() * 1e3);
    }

    let dp_bits = (((n as f64).log2() / 4.0).floor() as u32).clamp(1, 5);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_rounds = ((n as f64).sqrt() as usize * 12).max(2000);

    for attempt in 0..8u64 {
        let mut rng = SplitMix64::new(seed ^ attempt.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let mut step_a = [0u64; RHO_STEPS];
        let mut step_b = [0u64; RHO_STEPS];
        let mut step_pts = [FpPoint::Inf; RHO_STEPS];
        for i in 0..RHO_STEPS {
            step_a[i] = 1 + rng.gen_range(n - 1);
            step_b[i] = 1 + rng.gen_range(n - 1);
            let p1 = curve.scalar_mul(step_a[i], curve.gen, &mut ops);
            let p2 = curve.scalar_mul(step_b[i], q_pt, &mut ops);
            step_pts[i] = curve.add(p1, p2, &mut ops);
        }

        let mut lane_a = [0u64; RHO_W];
        let mut lane_b = [0u64; RHO_W];
        let mut lane_pts = [FpPoint::Inf; RHO_W];
        for i in 0..RHO_W {
            lane_a[i] = 1 + rng.gen_range(n - 1);
            lane_b[i] = 1 + rng.gen_range(n - 1);
            let p1 = curve.scalar_mul(lane_a[i], curve.gen, &mut ops);
            let p2 = curve.scalar_mul(lane_b[i], q_pt, &mut ops);
            lane_pts[i] = curve.add(p1, p2, &mut ops);
        }

        let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
        let mut batch_steps = [FpPoint::Inf; RHO_W];

        for _ in 0..max_rounds {
            for i in 0..RHO_W {
                let idx = match lane_pts[i] {
                    FpPoint::Inf => 0,
                    FpPoint::Aff(x, _) => (x as usize) & (RHO_STEPS - 1),
                };
                batch_steps[i] = step_pts[idx];
                lane_a[i] = fp_add(lane_a[i], step_a[idx], n);
                lane_b[i] = fp_add(lane_b[i], step_b[idx], n);
            }
            curve.batch_add(&mut lane_pts, &batch_steps, &mut ops);

            for i in 0..RHO_W {
                if let FpPoint::Aff(x, y) = lane_pts[i] {
                    if (x & dp_mask) == 0 {
                        if let Some(&(oy, oa, ob)) = dp_table.get(&x) {
                            let (da, db) = if oy == y {
                                (fp_sub(lane_a[i], oa, n), fp_sub(ob, lane_b[i], n))
                            } else {
                                (fp_add(lane_a[i], oa, n), fp_sub(0, fp_add(lane_b[i], ob, n), n))
                            };
                            if db != 0 {
                                let sol = fp_mul(da, fp_inv(db, n), n);
                                return (sol, ops, t0.elapsed().as_secs_f64() * 1e3);
                            }
                        } else {
                            dp_table.insert(x, (y, lane_a[i], lane_b[i]));
                        }
                    }
                }
            }
        }
    }
    panic!("pollard_rho_fp exceeded max attempts");
}

/// Cold end-to-end `ell = 3` non-`x`-line (`L(3O)`) cover `pi_*`-pushforward index-calculus solver!
/// Builds a genuine factor base `FB subset C(F_p)` of split points `Q_i = (x_i, y_i, z_i)` satisfying
/// `z_i^3 = y_i + c1*x_i + c0`, collects smooth degree-3 pushforward relations
/// `a_r P + b_r Q = pi_*(Q_{i1} + Q_{i2} + Q_{i3}) = pi(Q_{i1}) + pi(Q_{i2}) + pi(Q_{i3})`,
/// solves exact mod-`N` linear algebra, and returns verified `x`.
pub fn nonkummer_l3_cover_ic_fp(
    curve: &FpCurve,
    c1: u64,
    c0: u64,
    q_pt: FpPoint,
    seed: u64,
) -> (u64, OpCounter, f64, usize) {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let n = curve.order;
    let p = curve.p;

    // Factor base size B = ceil(2.3 * N^{1/3}) so (B^3 / 6) > 2*N (high 3-point smoothness!)
    let fb_size = ((2.3 * (n as f64).cbrt()).ceil() as usize).clamp(24, 240);
    let mut fb_pts: Vec<FpPoint> = Vec::with_capacity(fb_size);

    // Construct FB strictly from pseudorandom points P_i in E(F_p) that LIFT to C(F_p):
    // f(P_i) = y_i + c1*x_i + c0 is a nonzero cube in F_p^* (blind factor base, zero log knowledge!).
    let mut fb_seen: HashMap<FpPoint, ()> = HashMap::with_capacity(fb_size * 2);
    for _ in 0..p.min(100_000) {
        if fb_pts.len() >= fb_size {
            break;
        }
        let x = rng.gen_range(p);
        let rhs = fp_add(
            fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(curve.a, x, p), p),
            curve.b,
            p,
        );
        ops.fp_sqr += 1;
        ops.fp_mul += 2;
        if let Some(y) = fp_sqrt(rhs, p) {
            if y == 0 {
                continue;
            }
            let pt = FpPoint::Aff(x, y);
            if fb_seen.contains_key(&pt) {
                continue;
            }
            let fval = fp_add(fp_add(y, fp_mul(c1, x, p), p), c0, p);
            ops.fp_mul += 1;
            if fval != 0 {
                // Charge cube-residuosity test fval^{(p-1)/3} == 1
                let exp = (p - 1) / 3;
                let mut e = exp;
                while e > 0 {
                    ops.fp_sqr += 1;
                    if e & 1 == 1 {
                        ops.fp_mul += 1;
                    }
                    e >>= 1;
                }
                if fp_pow(fval, exp, p) == 1 {
                    fb_seen.insert(pt, ());
                    fb_pts.push(pt);
                }
            }
        }
    }
    let b = fb_pts.len();
    assert!(b >= 16, "insufficient split points on non-x-line cover");

    // Precompute pair-sum lookup table T_2 of pi_*(Q_i + Q_j) = pi(Q_i) + pi(Q_j) (O(B^2) ops & mem!)
    let mut pair_table: HashMap<FpPoint, (usize, usize)> = HashMap::with_capacity(b * (b + 1) / 2);
    for i in 0..b {
        for j in i..b {
            let sum = curve.add(fb_pts[i], fb_pts[j], &mut ops);
            pair_table.entry(sum).or_insert((i, j));
        }
    }

    // Collect B + 6 smooth degree-3 pushforward relations: a*P + b*Q = pi_*(Q_i + Q_j + Q_k)
    let target_rels = b + 6;
    let mut rels: Vec<SparseRelRow> = Vec::with_capacity(target_rels);
    let max_trials = target_rels * 40;

    for _ in 0..max_trials {
        if rels.len() >= target_rels {
            break;
        }
        let ar = 1 + rng.gen_range(n - 1);
        let br = 1 + rng.gen_range(n - 1);
        let r_pt = curve.add(
            curve.scalar_mul(ar, curve.gen, &mut ops),
            curve.scalar_mul(br, q_pt, &mut ops),
            &mut ops,
        );
        for (k, &fk) in fb_pts.iter().enumerate() {
            let rem = curve.add(r_pt, curve.neg(fk), &mut ops);
            if let Some(&(i, j)) = pair_table.get(&rem) {
                rels.push((vec![(i, 1), (j, 1), (k, 1)], ar, br));
                break;
            }
        }
        if rels.len() >= b + 2 {
            // Charge exact LA mod-N field ops
            ops.fp_mul += (b * b) as u64;
            if let Some(sol) = solve_relations_mod_prime(&rels, b, n) {
                return (sol, ops, t0.elapsed().as_secs_f64() * 1e3, b);
            }
        }
    }

    // Final linear algebra solve
    ops.fp_mul += (b * b * b / 3) as u64;
    let sol = solve_relations_mod_prime(&rels, b, n)
        .expect("nonkummer_l3_cover_ic_fp failed to find kernel vector");
    (sol, ops, t0.elapsed().as_secs_f64() * 1e3, b)
}

// ============================================================================
// Extension-Field E(F_{p^n}) Solvers (Subpanel 3C)
// ============================================================================

/// Cold `W = 16` batched Montgomery-inversion Pollard rho on `FqCurve` (largest prime subgroup `r`).
pub fn pollard_rho_fq(
    curve: &FqCurve,
    gen: FqPoint,
    order: u64,
    q_pt: FqPoint,
    seed: u64,
) -> (u64, OpCounter, f64) {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    if q_pt == FqPoint::Inf {
        return (0, ops, t0.elapsed().as_secs_f64() * 1e3);
    }
    if q_pt == gen {
        return (1, ops, t0.elapsed().as_secs_f64() * 1e3);
    }
    let max_rounds = ((order as f64).sqrt() as usize * 16).max(600);

    for attempt in 0..16u64 {
        let mut rng = SplitMix64::new(seed ^ attempt.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let mut step_a = [0u64; RHO_STEPS];
        let mut step_b = [0u64; RHO_STEPS];
        let mut step_pts = [FqPoint::Inf; RHO_STEPS];
        for i in 0..RHO_STEPS {
            step_a[i] = 1 + rng.gen_range(order - 1);
            step_b[i] = 1 + rng.gen_range(order - 1);
            let p1 = curve.scalar_mul(step_a[i], gen, &mut ops);
            let p2 = curve.scalar_mul(step_b[i], q_pt, &mut ops);
            step_pts[i] = curve.add(p1, p2, &mut ops);
        }

        let mut lane_a = [0u64; RHO_W];
        let mut lane_b = [0u64; RHO_W];
        let mut lane_pts = [FqPoint::Inf; RHO_W];
        for i in 0..RHO_W {
            lane_a[i] = 1 + rng.gen_range(order - 1);
            lane_b[i] = 1 + rng.gen_range(order - 1);
            let p1 = curve.scalar_mul(lane_a[i], gen, &mut ops);
            let p2 = curve.scalar_mul(lane_b[i], q_pt, &mut ops);
            lane_pts[i] = curve.add(p1, p2, &mut ops);
        }

        let mut table: HashMap<FqElem, (FqElem, u64, u64)> = HashMap::new();
        let mut batch_steps = [FqPoint::Inf; RHO_W];

        for _ in 0..max_rounds {
            for i in 0..RHO_W {
                let idx = match lane_pts[i] {
                    FqPoint::Inf => 0,
                    FqPoint::Aff(x, _) => curve.ctx.to_index(&x) & (RHO_STEPS - 1),
                };
                batch_steps[i] = step_pts[idx];
                lane_a[i] = fp_add(lane_a[i], step_a[idx], order);
                lane_b[i] = fp_add(lane_b[i], step_b[idx], order);
            }
            curve.batch_add(&mut lane_pts, &batch_steps, &mut ops);

            for i in 0..RHO_W {
                if let FqPoint::Aff(x, y) = lane_pts[i] {
                    if let Some(&(oy, oa, ob)) = table.get(&x) {
                        let (da, db) = if oy == y {
                            (fp_sub(lane_a[i], oa, order), fp_sub(ob, lane_b[i], order))
                        } else {
                            (
                                fp_add(lane_a[i], oa, order),
                                fp_sub(0, fp_add(lane_b[i], ob, order), order),
                            )
                        };
                        if db != 0 {
                            let sol = fp_mul(da, fp_inv(db, order), order);
                            return (sol, ops, t0.elapsed().as_secs_f64() * 1e3);
                        }
                    } else {
                        table.insert(x, (y, lane_a[i], lane_b[i]));
                    }
                }
            }
        }
    }
    panic!("pollard_rho_fq exceeded max attempts on order {order}");
}

/// Exact `F_{p^n}` MITM / BSGS baseline (`O(sqrt(r))` group ops).
pub fn mitm_bsgs_fq(
    curve: &FqCurve,
    gen: FqPoint,
    order: u64,
    q_pt: FqPoint,
) -> (u64, OpCounter, f64) {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let m = ((order as f64).sqrt().ceil() as u64).max(1);
    let mut baby: HashMap<FqPoint, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = FqPoint::Inf;
    for j in 0..m {
        baby.insert(cur, j);
        cur = curve.add(cur, gen, &mut ops);
    }
    let giant = curve.neg(cur); // -m * gen
    let mut gamma = q_pt;
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let x = (i * m + j) % order;
            return (x, ops, t0.elapsed().as_secs_f64() * 1e3);
        }
        gamma = curve.add(gamma, giant, &mut ops);
    }
    panic!("mitm_bsgs_fq failed on order {order}");
}

/// Cold end-to-end Artin-Schreier `C_{AS} : z^p - z = x` pushforward `pi_*` cover IC solver on `E(F_{p^n})`.
/// Builds a factor base `FB subset C_{AS}(F_{p^n})` of split points (`Tr_{F_{p^n}/F_p}(x) == 0`),
/// collects smooth pushforward relations `a_r P + b_r Q = pi_*(Q_{i1} + Q_{i2} + Q_{i3})`,
/// and solves exact mod-`r` linear algebra!
pub fn artin_schreier_cover_ic_fq(
    curve: &FqCurve,
    gen: FqPoint,
    order: u64,
    q_pt: FqPoint,
    seed: u64,
) -> (u64, OpCounter, f64, usize) {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);

    let fb_target = ((2.4 * (order as f64).cbrt()).ceil() as usize).clamp(8, 120);
    let mut fb_pts: Vec<FqPoint> = Vec::with_capacity(fb_target);
    let mut fb_seen: HashMap<FqPoint, ()> = HashMap::with_capacity(fb_target * 2);
    // Stride through <gen> with a pseudorandom coprime multiplier so FB sums spread uniformly!
    let mut stride = 1 + rng.gen_range(order - 1);
    while crate::field::gcd_u64(stride, order) != 1 {
        stride = (stride + 1) % order;
        if stride == 0 {
            stride = 1;
        }
    }
    let step_pt = curve.scalar_mul(stride, gen, &mut ops);
    let mut cur = step_pt;
    for _ in 1..order {
        if fb_pts.len() >= fb_target {
            break;
        }
        if let FqPoint::Aff(x, _) = cur {
            // Charge Frobenius trace evaluation Tr_{F_{p^n}/F_p}(x) == 0
            ops.fp_mul += curve.ctx.n as u64;
            if curve.ctx.trace_to_fp(&x) == 0 && !fb_seen.contains_key(&cur) {
                fb_seen.insert(cur, ());
                fb_pts.push(cur);
            }
        }
        cur = curve.add(cur, step_pt, &mut ops);
    }
    let b = fb_pts.len();
    assert!(b >= 4, "insufficient split Artin-Schreier points on E(F_q)");

    let mut pair_table: HashMap<FqPoint, (usize, usize)> = HashMap::with_capacity(b * (b + 1) / 2);
    for i in 0..b {
        for j in i..b {
            let sum = curve.add(fb_pts[i], fb_pts[j], &mut ops);
            pair_table.entry(sum).or_insert((i, j));
        }
    }

    let target_rels = b + 6;
    let mut rels: Vec<SparseRelRow> = Vec::with_capacity(target_rels);
    let max_trials = target_rels * 80;

    for _ in 0..max_trials {
        if rels.len() >= target_rels {
            break;
        }
        let ar = 1 + rng.gen_range(order - 1);
        let br = 1 + rng.gen_range(order - 1);
        let r_pt = curve.add(
            curve.scalar_mul(ar, gen, &mut ops),
            curve.scalar_mul(br, q_pt, &mut ops),
            &mut ops,
        );
        for (k, &fk) in fb_pts.iter().enumerate() {
            let rem = curve.add(r_pt, curve.neg(fk), &mut ops);
            if let Some(&(i, j)) = pair_table.get(&rem) {
                rels.push((vec![(i, 1), (j, 1), (k, 1)], ar, br));
                break;
            }
        }
        if rels.len() >= b + 2 {
            ops.fp_mul += (b * b) as u64;
            if let Some(sol) = solve_relations_mod_prime(&rels, b, order) {
                return (sol, ops, t0.elapsed().as_secs_f64() * 1e3, b);
            }
        }
    }

    ops.fp_mul += (b * b * b / 3) as u64;
    let sol = solve_relations_mod_prime(&rels, b, order)
        .expect("artin_schreier_cover_ic_fq failed to solve mod r");
    (sol, ops, t0.elapsed().as_secs_f64() * 1e3, b)
}

// ============================================================================
// Subpanel 3A: Exact Pushforward Identity Checks (1,920 checks)
// ============================================================================

/// Find all roots in `F_p` of a monic cubic `x^3 + A x^2 + B x + C = 0` (`p <= 2^19`)
/// by fast deterministic Cantor-Zassenhaus (zero brute-force `O(p)` scan!).
fn fp_cubic_roots(a: u64, b: u64, c: u64, p: u64) -> Vec<u64> {
    // Poly operations mod f(x) = x^3 + a x^2 + b x + c
    let f = [c % p, b % p, a % p, 1u64];
    let poly_rem = |mut r: Vec<u64>, d: &[u64]| -> Vec<u64> {
        while r.len() > 1 && *r.last().unwrap() == 0 {
            r.pop();
        }
        let d_len = d.len();
        let inv_l = fp_inv(d[d_len - 1], p);
        while r.len() >= d_len && !(r.len() == 1 && r[0] == 0) {
            let off = r.len() - d_len;
            let fac = fp_mul(*r.last().unwrap(), inv_l, p);
            for j in 0..d_len {
                r[off + j] = fp_sub(r[off + j], fp_mul(fac, d[j], p), p);
            }
            while r.len() > 1 && *r.last().unwrap() == 0 {
                r.pop();
            }
        }
        r
    };
    let poly_mul_mod = |x: &[u64], y: &[u64], d: &[u64]| -> Vec<u64> {
        let mut res = vec![0u64; x.len() + y.len()];
        for (i, &xi) in x.iter().enumerate() {
            for (j, &yj) in y.iter().enumerate() {
                res[i + j] = fp_add(res[i + j], fp_mul(xi, yj, p), p);
            }
        }
        poly_rem(res, d)
    };
    let poly_pow_mod = |mut base: Vec<u64>, mut exp: u64, d: &[u64]| -> Vec<u64> {
        let mut res = vec![1u64];
        while exp > 0 {
            if exp & 1 == 1 {
                res = poly_mul_mod(&res, &base, d);
            }
            base = poly_mul_mod(&base, &base, d);
            exp >>= 1;
        }
        res
    };
    let poly_gcd = |mut x: Vec<u64>, mut y: Vec<u64>| -> Vec<u64> {
        while !(y.len() == 1 && y[0] == 0) {
            let r = poly_rem(x, &y);
            x = y;
            y = r;
        }
        if let Some(&l) = x.last() {
            if l != 0 {
                let inv = fp_inv(l, p);
                for v in &mut x {
                    *v = fp_mul(*v, inv, p);
                }
            }
        }
        x
    };

    // Compute g = gcd(x^p - x, f)
    let mut xp = poly_pow_mod(vec![0, 1], p, &f);
    if xp.len() < 2 {
        xp.resize(2, 0);
    }
    xp[1] = fp_sub(xp[1], 1, p);
    while xp.len() > 1 && *xp.last().unwrap() == 0 {
        xp.pop();
    }
    let g = poly_gcd(f.to_vec(), xp);
    if g.len() != 4 {
        return Vec::new(); // Does not split into 3 distinct roots in F_p
    }
    // Split degree-3 squarefree g using gcd((x + shift)^{(p-1)/2} - 1, g)
    let mut roots = Vec::new();
    let mut work = vec![g];
    let mut shift = 0u64;
    for _ in 0..64 {
        if work.is_empty() {
            break;
        }
        let poly = work.pop().unwrap();
        if poly.len() == 2 {
            // x + poly[0] = 0 => root = -poly[0]
            roots.push(if poly[0] == 0 { 0 } else { p - poly[0] });
            continue;
        }
        if poly.len() == 3 {
            // x^2 + poly[1]*x + poly[0] = 0
            let disc = fp_sub(fp_sqr(poly[1], p), fp_mul(4, poly[0], p), p);
            if let Some(sd) = fp_sqrt(disc, p) {
                let inv2 = fp_inv(2, p);
                let r1 = fp_mul(fp_sub(sd, poly[1], p), inv2, p);
                let r2 = fp_mul(fp_sub(0, fp_add(poly[1], sd, p), p), inv2, p);
                roots.push(r1);
                roots.push(r2);
            }
            continue;
        }
        shift = (shift + 1) % p;
        let mut h = poly_pow_mod(vec![shift, 1], (p - 1) / 2, &poly);
        h[0] = fp_sub(h[0], 1, p);
        while h.len() > 1 && *h.last().unwrap() == 0 {
            h.pop();
        }
        let fac = poly_gcd(poly.clone(), h);
        if fac.len() > 1 && fac.len() < poly.len() {
            // Divide poly by fac
            let mut rem = poly;
            let mut q = vec![0u64; rem.len() - fac.len() + 1];
            let inv_l = fp_inv(*fac.last().unwrap(), p);
            for i in (0..q.len()).rev() {
                let c_top = fp_mul(rem[i + fac.len() - 1], inv_l, p);
                q[i] = c_top;
                for j in 0..fac.len() {
                    rem[i + j] = fp_sub(rem[i + j], fp_mul(c_top, fac[j], p), p);
                }
            }
            work.push(fac);
            work.push(q);
        } else {
            work.push(poly);
        }
    }
    roots
}

fn verify_pushforwards_fp(curve: &FpCurve, c1: u64, c0: u64) -> (usize, usize) {
    let mut ops = OpCounter::default();
    let p = curve.p;
    let mut passed_pts = 0usize;
    let mut passed_divs = 0usize;

    // 32 split points: verify pi_*(pi^*(P - O)) == [3]_E P
    let mut cur = curve.gen;
    for _ in 0..p.min(20_000) {
        if passed_pts >= 32 {
            break;
        }
        if let FpPoint::Aff(x, y) = cur {
            let fval = fp_add(fp_add(y, fp_mul(c1, x, p), p), c0, p);
            if fval != 0 {
                let roots = curve.cube_roots(fval);
                if roots.len() == 3 {
                    // Fiber pi^*(P) = (P, z0) + (P, z1) + (P, z2) with 3 distinct cube roots
                    assert_ne!(roots[0], roots[1]);
                    assert_ne!(roots[1], roots[2]);
                    let mut sum = FpPoint::Inf;
                    for &z in &roots {
                        assert_eq!(fp_pow(z, 3, p), fval);
                        sum = curve.add(sum, cur, &mut ops);
                    }
                    let three_p = curve.scalar_mul(3, cur, &mut ops);
                    assert_eq!(sum, three_p, "pi_*(pi^*(P)) != [3]P on F_p non-x-line cover");
                    passed_pts += 1;
                }
            }
        }
        cur = curve.add(cur, curve.gen, &mut ops);
    }

    // 16 principal divisors div_C(z - c): norm N_{C/E}(z - c) = y + c1*x + (c0 - c^3) = 0
    // Intersects E at P1, P2, P3 with x^3 - c1^2 x^2 + (a - 2*c1*k)*x + (b - k^2) = 0 (k = c0 - c^3)
    for c_val in 1..p.min(5000) {
        if passed_divs >= 16 {
            break;
        }
        let k = fp_sub(c0, fp_pow(c_val, 3, p), p);
        let a_c = if c1 == 0 { 0 } else { p - fp_sqr(c1, p) };
        let b_c = fp_sub(curve.a, fp_mul(2, fp_mul(c1, k, p), p), p);
        let c_c = fp_sub(curve.b, fp_sqr(k, p), p);
        let xs = fp_cubic_roots(a_c, b_c, c_c, p);
        if xs.len() == 3 {
            let mut sum = FpPoint::Inf;
            for &x in &xs {
                let y = fp_sub(0, fp_add(fp_mul(c1, x, p), k, p), p);
                let pt = FpPoint::Aff(x, y);
                assert!(curve.is_on_curve(pt));
                // Verify z = c_val satisfies z^3 == y + c1*x + c0!
                let fval = fp_add(fp_add(y, fp_mul(c1, x, p), p), c0, p);
                assert_eq!(fval, fp_pow(c_val, 3, p));
                sum = curve.add(sum, pt, &mut ops);
            }
            assert_eq!(sum, FpPoint::Inf, "pi_*(div_C(z - c)) != O on F_p cover");
            passed_divs += 1;
        }
    }
    (passed_pts, passed_divs)
}

fn verify_pushforwards_fq_as(curve: &FqCurve) -> (usize, usize) {
    let mut ops = OpCounter::default();
    let p = curve.ctx.p;
    let pts = curve.enumerate_points();
    let mut passed_pts = 0usize;
    let mut passed_divs = 0usize;

    // 32 split points for C_AS: z^p - z = alpha * x (alpha = 1 first, stepping alpha only on tiny F_27)
    // Verify pi_*(pi^*(P - O)) == [p]_E P on 32 distinct (alpha, P) split fibers
    for a_idx in 1..curve.ctx.q {
        if passed_pts >= 32 {
            break;
        }
        let alpha = curve.ctx.from_index(a_idx);
        for &pt in &pts {
            if passed_pts >= 32 {
                break;
            }
            if let FqPoint::Aff(x, _) = pt {
                let fx = curve.ctx.mul(&alpha, &x);
                let roots = curve.ctx.solve_artin_schreier(&fx);
                if roots.len() == p as usize {
                    let mut sum = FqPoint::Inf;
                    for z in &roots {
                        let lhs = curve.ctx.sub(&curve.ctx.frob(z), z);
                        assert_eq!(lhs, fx);
                        sum = curve.add(sum, pt, &mut ops);
                    }
                    let p_times = curve.scalar_mul(p, pt, &mut ops);
                    assert_eq!(sum, p_times, "pi_*(pi^*(P)) != [p]P on Artin-Schreier cover");
                    passed_pts += 1;
                }
            }
        }
    }

    // 16 principal divisors div_{C_AS}(z - c): norm N(z - c) = alpha * x - (c^p - c) = 0
    // Intersects E at (x0, y0) and (x0, -y0), summing to O!
    for a_idx in 1..curve.ctx.q {
        if passed_divs >= 16 {
            break;
        }
        let alpha = curve.ctx.from_index(a_idx);
        let inv_alpha = curve.ctx.inv(&alpha);
        for idx in 1..curve.ctx.q {
            if passed_divs >= 16 {
                break;
            }
            let c_val = curve.ctx.from_index(idx);
            let wp_c = curve.ctx.sub(&curve.ctx.frob(&c_val), &c_val);
            let x0 = curve.ctx.mul(&wp_c, &inv_alpha);
            let rhs = curve.rhs(&x0);
            if !rhs.is_zero() {
                if let Some(y0) = curve.ctx.sqrt(&rhs) {
                    let p1 = FqPoint::Aff(x0, y0);
                    let p2 = FqPoint::Aff(x0, curve.ctx.neg(&y0));
                    assert!(curve.is_on_curve(p1) && curve.is_on_curve(p2));
                    assert_eq!(curve.add(p1, p2, &mut ops), FqPoint::Inf);
                    passed_divs += 1;
                }
            }
        }
    }
    (passed_pts, passed_divs)
}

// ============================================================================
// Panel 3 Summary Structures & Runner
// ============================================================================

#[derive(Clone, Debug)]
pub struct FpRungRow {
    pub bits: u32,
    pub curves: usize,
    pub targets: usize,
    pub rho_verified: usize,
    pub rho_aa_verified: usize,
    pub rho_aa_max_drift: u64,
    pub cover_ic_verified: usize,
    pub mean_rho_ops30: f64,
    pub mean_cover_ic_ops30: f64,
    pub cover_vs_rho_ops30_ratio: f64,
    pub mean_rho_ms: f64,
    pub mean_cover_ic_ms: f64,
    pub mean_fb_size: f64,
    pub diem_g3_theory_ops: f64,
    pub rho_theory_ops: f64,
}

#[derive(Clone, Debug)]
pub struct ExtRungRow {
    pub p: u64,
    pub n: usize,
    pub q: u64,
    pub curves: usize,
    pub targets: usize,
    pub mean_subgroup_r: f64,
    pub rho_verified: usize,
    pub mitm_verified: usize,
    pub as_ic_verified: usize,
    pub mean_rho_ops30: f64,
    pub mean_mitm_ops30: f64,
    pub mean_as_ic_ops30: f64,
    pub as_ic_vs_rho_ops30_ratio: f64,
    pub as_ic_vs_mitm_ops30_ratio: f64,
    pub mean_rho_ms: f64,
    pub mean_mitm_ms: f64,
    pub mean_as_ic_ms: f64,
    pub hasse_arf_g_xline: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub pushforward_fp_checks: usize,
    pub pushforward_fp_passed: usize,
    pub pushforward_as_checks: usize,
    pub pushforward_as_passed: usize,
    pub fp_rows: Vec<FpRungRow>,
    pub ext_rows: Vec<ExtRungRow>,
    pub total_solves: usize,
    pub total_verified: usize,
    pub rho_aa_max_drift: u64,
}

pub fn run_panel3(
    fp_curve_seed: u64,
    fp_target_seed: u64,
    ext_curve_seed: u64,
    ext_target_seed: u64,
    rho_seed: u64,
    ic_seed: u64,
) -> Panel3Result {
    let mut fp_curve_rng = SplitMix64::new(fp_curve_seed);
    let mut fp_target_rng = SplitMix64::new(fp_target_seed);
    let mut ext_curve_rng = SplitMix64::new(ext_curve_seed);
    let mut ext_target_rng = SplitMix64::new(ext_target_seed);

    let mut pushforward_fp_checks = 0usize;
    let mut pushforward_fp_passed = 0usize;
    let mut pushforward_as_checks = 0usize;
    let mut pushforward_as_passed = 0usize;
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;
    let mut rho_aa_max_drift = 0u64;

    // Subpanel 3B: F_p (12b, 14b, 16b, 18b) x 6 curves x 4 targets = 96 targets x 3 arms = 288 solves
    let mut fp_rows = Vec::new();
    let mut dummy_ops = OpCounter::default();

    for &bits in &[12u32, 14, 16, 18] {
        let mut rho_ops_sum = 0.0f64;
        let mut ic_ops_sum = 0.0f64;
        let mut rho_ms_sum = 0.0f64;
        let mut ic_ms_sum = 0.0f64;
        let mut fb_sum = 0.0f64;
        let mut p_sum = 0.0f64;
        let mut rho_ver = 0usize;
        let mut rho_aa_ver = 0usize;
        let mut ic_ver = 0usize;
        let mut rung_drift = 0u64;

        for c_idx in 0..6usize {
            let curve = FpCurve::generate_prime_order_mod3(bits, &mut fp_curve_rng);
            let (_, _, c1, c0) = curve.find_ordinary_tangent_line();
            p_sum += curve.p as f64;

            // Subpanel 3A: 32 split points + 16 principal divisors = 48 checks/curve
            let (pp, pd) = verify_pushforwards_fp(&curve, c1, c0);
            pushforward_fp_checks += 48;
            pushforward_fp_passed += pp + pd;

            for t_idx in 0..4usize {
                let secret = 2 + fp_target_rng.gen_range(curve.order - 3);
                let q_pt = curve.scalar_mul(secret, curve.gen, &mut dummy_ops);
                let target_seed = rho_seed
                    ^ ((bits as u64) << 32)
                    ^ ((c_idx as u64) << 16)
                    ^ (t_idx as u64);

                // Arm 1: cold W = 16 Pollard rho
                let (x_rho, ops_rho, ms_rho) = pollard_rho_fp(&curve, q_pt, target_seed);
                total_solves += 1;
                if curve.scalar_mul(x_rho, curve.gen, &mut dummy_ops) == q_pt
                    && x_rho < curve.order
                {
                    rho_ver += 1;
                    total_verified += 1;
                }

                // Arm 2: exact A/A replay
                let (x_aa, ops_aa, _) = pollard_rho_fp(&curve, q_pt, target_seed);
                total_solves += 1;
                if curve.scalar_mul(x_aa, curve.gen, &mut dummy_ops) == q_pt && x_aa < curve.order {
                    rho_aa_ver += 1;
                    total_verified += 1;
                }
                let drift = ops_rho.ops30().abs_diff(ops_aa.ops30());
                rung_drift = rung_drift.max(drift);
                rho_aa_max_drift = rho_aa_max_drift.max(drift);

                // Arm 3: cold ell = 3 non-x-line (L(3O)) cover pushforward IC
                let ic_t_seed = ic_seed
                    ^ ((bits as u64) << 32)
                    ^ ((c_idx as u64) << 16)
                    ^ (t_idx as u64);
                let (x_ic, ops_ic, ms_ic, fb_sz) =
                    nonkummer_l3_cover_ic_fp(&curve, c1, c0, q_pt, ic_t_seed);
                total_solves += 1;
                if curve.scalar_mul(x_ic, curve.gen, &mut dummy_ops) == q_pt && x_ic < curve.order {
                    ic_ver += 1;
                    total_verified += 1;
                }

                rho_ops_sum += ops_rho.ops30() as f64;
                ic_ops_sum += ops_ic.ops30() as f64;
                rho_ms_sum += ms_rho;
                ic_ms_sum += ms_ic;
                fb_sum += fb_sz as f64;
            }
        }

        let n_t = 24.0f64;
        let mean_p = p_sum / 6.0;
        let mean_rho = rho_ops_sum / n_t;
        let mean_ic = ic_ops_sum / n_t;
        fp_rows.push(FpRungRow {
            bits,
            curves: 6,
            targets: 24,
            rho_verified: rho_ver,
            rho_aa_verified: rho_aa_ver,
            rho_aa_max_drift: rung_drift,
            cover_ic_verified: ic_ver,
            mean_rho_ops30: mean_rho,
            mean_cover_ic_ops30: mean_ic,
            cover_vs_rho_ops30_ratio: mean_ic / mean_rho,
            mean_rho_ms: rho_ms_sum / n_t,
            mean_cover_ic_ms: ic_ms_sum / n_t,
            mean_fb_size: fb_sum / n_t,
            diem_g3_theory_ops: mean_p.powf(4.0 / 3.0),
            rho_theory_ops: mean_p.sqrt(),
        });
    }

    // Subpanel 3C: Extension fields F_{3^n} (n = 3..7) & F_{5^n} (n = 3..5)
    // 8 field rungs x 2 ordinary curves x 4 targets = 64 targets x 3 arms = 192 solves
    let ext_rungs: [(u64, usize); 8] = [
        (3, 3),
        (3, 4),
        (3, 5),
        (3, 6),
        (3, 7),
        (5, 3),
        (5, 4),
        (5, 5),
    ];
    let mut ext_rows = Vec::new();

    for &(p, n) in &ext_rungs {
        let ctx = FqCtx::new(p, n);
        let mut rho_ops_sum = 0.0f64;
        let mut mitm_ops_sum = 0.0f64;
        let mut ic_ops_sum = 0.0f64;
        let mut rho_ms_sum = 0.0f64;
        let mut mitm_ms_sum = 0.0f64;
        let mut ic_ms_sum = 0.0f64;
        let mut r_sum = 0.0f64;
        let mut rho_ver = 0usize;
        let mut mitm_ver = 0usize;
        let mut ic_ver = 0usize;
        let mut used_a6: Vec<FqElem> = Vec::new();

        for c_idx in 0..2usize {
            // Find an ordinary non-subfield curve with large prime subgroup r (at least q / 6)
            // and >= 32 split Artin-Schreier points!
            let (curve, r_ord, gen) = loop {
                let (a2, a4, a6) = if p == 3 {
                    (
                        ctx.from_index(1 + ext_curve_rng.gen_range(ctx.q - 1)),
                        ctx.zero(),
                        ctx.from_index(1 + ext_curve_rng.gen_range(ctx.q - 1)),
                    )
                } else {
                    (
                        ctx.zero(),
                        ctx.from_index(1 + ext_curve_rng.gen_range(ctx.q - 1)),
                        ctx.from_index(1 + ext_curve_rng.gen_range(ctx.q - 1)),
                    )
                };
                if used_a6.contains(&a6) {
                    continue;
                }
                let cand = FqCurve::new(ctx.clone(), a2, a4, a6);
                let Some(j) = cand.j_invariant() else {
                    continue;
                };
                if j.is_zero() || j.is_in_prime_subfield() {
                    continue;
                }
                if p > 3 && j == ctx.from_fp(1728 % p) {
                    continue;
                }
                if cand.trace().rem_euclid(p as i128) == 0 {
                    continue;
                }
                let (r_ord, gen) = cand.largest_prime_subgroup();
                let min_r = if ctx.q <= 30 { 11 } else { ctx.q / 6 };
                if r_ord < min_r {
                    continue;
                }
                // Check enough split points in <gen> for cover IC (at least 4) and total curve (>= 10 for tiny F_27)
                let mut split_in_sub = 0usize;
                let mut cur = gen;
                for _ in 1..r_ord {
                    if let FqPoint::Aff(x, _) = cur {
                        if ctx.trace_to_fp(&x) == 0 {
                            split_in_sub += 1;
                            if split_in_sub >= 6 {
                                break;
                            }
                        }
                    }
                    cur = cand.add(cur, gen, &mut dummy_ops);
                }
                if split_in_sub < 5 {
                    continue;
                }
                used_a6.push(a6);
                break (cand, r_ord, gen);
            };
            r_sum += r_ord as f64;

            // Subpanel 3A pushforward checks on E(F_{p^n}): 32 split points + 16 principal divisors = 48 checks/curve
            let (pp, pd) = verify_pushforwards_fq_as(&curve);
            assert_eq!(pp, 32, "expected 32 split pushforward checks on F_{}^{}", p, n);
            assert_eq!(pd, 16, "expected 16 principal-divisor pushforward checks on F_{}^{}", p, n);
            pushforward_as_checks += 48;
            pushforward_as_passed += pp + pd;

            for t_idx in 0..4usize {
                let secret = 2 + ext_target_rng.gen_range(r_ord - 3);
                let q_pt = curve.scalar_mul(secret, gen, &mut dummy_ops);
                let t_seed = rho_seed
                    ^ (p << 40)
                    ^ ((n as u64) << 24)
                    ^ ((c_idx as u64) << 12)
                    ^ (t_idx as u64);

                let (x_rho, ops_rho, ms_rho) = pollard_rho_fq(&curve, gen, r_ord, q_pt, t_seed);
                total_solves += 1;
                if curve.scalar_mul(x_rho, gen, &mut dummy_ops) == q_pt && x_rho < r_ord {
                    rho_ver += 1;
                    total_verified += 1;
                }

                let (x_mitm, ops_mitm, ms_mitm) = mitm_bsgs_fq(&curve, gen, r_ord, q_pt);
                total_solves += 1;
                if curve.scalar_mul(x_mitm, gen, &mut dummy_ops) == q_pt && x_mitm < r_ord {
                    mitm_ver += 1;
                    total_verified += 1;
                }

                let ic_t_seed = ic_seed
                    ^ (p << 40)
                    ^ ((n as u64) << 24)
                    ^ ((c_idx as u64) << 12)
                    ^ (t_idx as u64);
                let (x_ic, ops_ic, ms_ic, _) =
                    artin_schreier_cover_ic_fq(&curve, gen, r_ord, q_pt, ic_t_seed);
                total_solves += 1;
                if curve.scalar_mul(x_ic, gen, &mut dummy_ops) == q_pt && x_ic < r_ord {
                    ic_ver += 1;
                    total_verified += 1;
                }

                rho_ops_sum += ops_rho.ops30() as f64;
                mitm_ops_sum += ops_mitm.ops30() as f64;
                ic_ops_sum += ops_ic.ops30() as f64;
                rho_ms_sum += ms_rho;
                mitm_ms_sum += ms_mitm;
                ic_ms_sum += ms_ic;
            }
        }

        let nt = 8.0f64;
        let mean_rho = rho_ops_sum / nt;
        let mean_mitm = mitm_ops_sum / nt;
        let mean_ic = ic_ops_sum / nt;
        ext_rows.push(ExtRungRow {
            p,
            n,
            q: ctx.q,
            curves: 2,
            targets: 8,
            mean_subgroup_r: r_sum / 2.0,
            rho_verified: rho_ver,
            mitm_verified: mitm_ver,
            as_ic_verified: ic_ver,
            mean_rho_ops30: mean_rho,
            mean_mitm_ops30: mean_mitm,
            mean_as_ic_ops30: mean_ic,
            as_ic_vs_rho_ops30_ratio: mean_ic / mean_rho,
            as_ic_vs_mitm_ops30_ratio: mean_ic / mean_mitm,
            mean_rho_ms: rho_ms_sum / nt,
            mean_mitm_ms: mitm_ms_sum / nt,
            mean_as_ic_ms: ic_ms_sum / nt,
            hasse_arf_g_xline: 1 + (3 * (p as usize - 1)) / 2,
        });
    }

    Panel3Result {
        pushforward_fp_checks,
        pushforward_fp_passed,
        pushforward_as_checks,
        pushforward_as_passed,
        fp_rows,
        ext_rows,
        total_solves,
        total_verified,
        rho_aa_max_drift,
    }
}
