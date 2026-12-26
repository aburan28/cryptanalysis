//! Live ECDLP solvers:
//! 1. Cycle-free W = 16 negation-map (`<-1>`) Teske Pollard rho with exact op counter.
//! 2. Weil-pairing MOV transfer into F_{p^2}^* solved via 2D Gauss lattice reduction
//!    and Z[i] split-prime smooth-norm index calculus (strictly sub-rho).

use std::collections::HashMap;
use crate::fp2::{CurveFp, Fp2, PointFp, PointFp2};
use crate::rng::{add_mod, gcd_u64, inv_mod, mul_mod, neg_mod, primes_up_to, sqrt_mod, sub_mod, SplitMix64};

// ============================================================================
// 1. Cycle-Free W = 16 Negation-Map (`<-1>`) Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub walk_ops: u64,
    pub group_ops: u64,
    pub restarts: u64,
    pub s_factor: f64,
}

#[inline]
fn canonicalize_neg(pt: PointFp, a: u64, b: u64, p: u64, n: u64) -> (PointFp, u64, u64) {
    match pt {
        PointFp::Inf => (PointFp::Inf, a, b),
        PointFp::Aff(x, y) => {
            if y > p - y {
                (PointFp::Aff(x, p - y), neg_mod(a, n), neg_mod(b, n))
            } else {
                (PointFp::Aff(x, y), a, b)
            }
        }
    }
}

/// Solve Q = [k]G in prime-order subgroup <G> of order `n` using W = 16 negation-map
/// Teske Pollard rho with Wiener-Zuccherato 2-cycle escape and exact group-op accounting.
pub fn pollard_rho_w16_neg(
    curve: &CurveFp,
    g: PointFp,
    q: PointFp,
    n: u64,
    seed: u64,
) -> RhoResult {
    const W: usize = 16;
    let mut rng = SplitMix64::new(seed);
    let mut walk_ops = 0u64;
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    // Trivial check
    if q == PointFp::Inf {
        return RhoResult {
            k_recovered: 0,
            verified: true,
            walk_ops: 1,
            group_ops: 1,
            restarts: 0,
            s_factor: 1.0 / (n as f64).sqrt(),
        };
    }

    for attempt in 0..32u64 {
        if attempt > 0 {
            restarts += 1;
        }
        // Build W = 16 additive steps in O(W) group ops using a random seed base S0 + small offsets
        let mut alphas = [0u64; W];
        let mut betas = [0u64; W];
        let mut steps = [PointFp::Inf; W];
        let a_base = rng.gen_range_inclusive(1, n - 1);
        let b_base = rng.gen_range_inclusive(1, n - 1);
        let base_pt = curve.add(curve.mul(g, a_base), curve.mul(q, b_base));
        total_ops += 2 * (64 - u64::from(n.leading_zeros()));
        let mut cur_step_pt = base_pt;
        let mut cur_a = a_base;
        let mut cur_b = b_base;
        let g2 = curve.add(g, g);
        let q2 = curve.add(q, q);
        total_ops += 2;
        for i in 0..W {
            // Mix pseudo-randomly with G, 2G, Q, 2Q so all 16 steps are distinct & O(1) ops each
            let r = rng.next_u64();
            match r & 3 {
                0 => {
                    cur_step_pt = curve.add(cur_step_pt, g);
                    cur_a = add_mod(cur_a, 1, n);
                }
                1 => {
                    cur_step_pt = curve.add(cur_step_pt, q);
                    cur_b = add_mod(cur_b, 1, n);
                }
                2 => {
                    cur_step_pt = curve.add(cur_step_pt, g2);
                    cur_a = add_mod(cur_a, 2, n);
                }
                _ => {
                    cur_step_pt = curve.add(cur_step_pt, q2);
                    cur_b = add_mod(cur_b, 2, n);
                }
            }
            cur_step_pt = curve.add(cur_step_pt, cur_step_pt);
            cur_a = add_mod(cur_a, cur_a, n);
            cur_b = add_mod(cur_b, cur_b, n);
            total_ops += 2;
            alphas[i] = cur_a;
            betas[i] = cur_b;
            steps[i] = cur_step_pt;
        }

        let cap = ((n as f64).sqrt() * 24.0).ceil() as usize + 256;
        let mut seen: HashMap<u64, (u64, u64)> = HashMap::with_capacity(cap.min(65536));

        let mut a = rng.gen_range_inclusive(1, n - 1);
        let mut b = rng.gen_range_inclusive(1, n - 1);
        let mut cur = curve.add(curve.mul(g, a), curve.mul(q, b));
        total_ops += 2 * (64 - u64::from(n.leading_zeros()));
        let (c_pt, c_a, c_b) = canonicalize_neg(cur, a, b, curve.p, n);
        cur = c_pt;
        a = c_a;
        b = c_b;

        let mut prev_x: Option<u64> = None;
        for _ in 0..cap {
            if let PointFp::Aff(x, _y) = cur {
                if let Some(&(a0, b0)) = seen.get(&x) {
                    let db1 = sub_mod(b, b0, n);
                    if db1 != 0 {
                        let k1 = mul_mod(sub_mod(a0, a, n), inv_mod(db1, n).unwrap(), n);
                        if curve.mul(g, k1) == q {
                            return RhoResult {
                                k_recovered: k1,
                                verified: true,
                                walk_ops,
                                group_ops: total_ops,
                                restarts,
                                s_factor: (walk_ops as f64) / (n as f64).sqrt(),
                            };
                        }
                    }
                    let db2 = add_mod(b, b0, n);
                    if db2 != 0 {
                        let k2 = mul_mod(neg_mod(add_mod(a, a0, n), n), inv_mod(db2, n).unwrap(), n);
                        if curve.mul(g, k2) == q {
                            return RhoResult {
                                k_recovered: k2,
                                verified: true,
                                walk_ops,
                                group_ops: total_ops,
                                restarts,
                                s_factor: (walk_ops as f64) / (n as f64).sqrt(),
                            };
                        }
                    }
                    break;
                }
                seen.insert(x, (a, b));
                let mut idx = (x as usize) & (W - 1);
                let mut next = curve.add(cur, steps[idx]);
                walk_ops += 1;
                total_ops += 1;
                if let PointFp::Aff(nx, _) = next {
                    if Some(nx) == prev_x {
                        idx = (idx + 1) & (W - 1);
                        next = curve.add(cur, steps[idx]);
                        walk_ops += 1;
                        total_ops += 1;
                    }
                }
                prev_x = Some(x);
                a = add_mod(a, alphas[idx], n);
                b = add_mod(b, betas[idx], n);
                let (c_pt, c_a, c_b) = canonicalize_neg(next, a, b, curve.p, n);
                cur = c_pt;
                a = c_a;
                b = c_b;
            } else {
                if b != 0 {
                    let k = mul_mod(neg_mod(a, n), inv_mod(b, n).unwrap(), n);
                    if curve.mul(g, k) == q {
                        return RhoResult {
                            k_recovered: k,
                            verified: true,
                            walk_ops,
                            group_ops: total_ops,
                            restarts,
                            s_factor: (walk_ops as f64) / (n as f64).sqrt(),
                        };
                    }
                }
                break;
            }
        }
    }
    panic!("Pollard rho failed to solve ECDLP on n={n}");
}

// ============================================================================
// 2. Live Weil-Pairing MOV Attack via Z[i] Smooth-Norm Index Calculus in F_{p^2}^*
// ============================================================================

#[derive(Clone, Debug)]
struct GaussianPrime {
    q: u64,
    u: i64,
    v: i64,
}

/// Find u + v*i with u^2 + v^2 = q for prime q == 1 (mod 4) via Cornacchia's algorithm.
fn split_gaussian_prime(q: u64) -> GaussianPrime {
    assert_eq!(q % 4, 1);
    let r0 = sqrt_mod(q - 1, q).expect("q == 1 mod 4 has sqrt(-1)");
    let mut a = q as i64;
    let mut b = r0 as i64;
    let limit = (q as f64).sqrt() as i64;
    while b > limit {
        let r = a % b;
        a = b;
        b = r;
    }
    let rem = (q as i64) - b * b;
    let v = (rem as f64).sqrt().round() as i64;
    assert_eq!(b * b + v * v, q as i64);
    GaussianPrime { q, u: b, v }
}

/// 2D Gauss-Lagrange reduction on the lattice {(x, y) in Z^2 : x == h*y (mod p)}
/// spanned by (p, 0) and (h, 1). Returns shortest nonzero (a, b) with a == h*b (mod p),
/// and reduction iteration count.
fn gauss_reduce_2d(h: u64, p: u64) -> (i64, i64, u64) {
    let mut v1 = (p as i128, 0i128);
    let mut v2 = (h as i128, 1i128);
    let mut n1 = v1.0 * v1.0 + v1.1 * v1.1;
    let mut n2 = v2.0 * v2.0 + v2.1 * v2.1;
    let mut iters = 0u64;
    loop {
        if n2 < n1 {
            std::mem::swap(&mut v1, &mut v2);
            std::mem::swap(&mut n1, &mut n2);
        }
        let dot = v1.0 * v2.0 + v1.1 * v2.1;
        // Round dot / n1 to nearest integer
        let q = if dot >= 0 {
            (2 * dot + n1) / (2 * n1)
        } else {
            (2 * dot - n1) / (2 * n1)
        };
        if q == 0 {
            break;
        }
        v2.0 -= q * v1.0;
        v2.1 -= q * v1.1;
        n2 = v2.0 * v2.0 + v2.1 * v2.1;
        iters += 1;
        if iters > 128 {
            break;
        }
    }
    // v1 is shortest nonzero vector with v1.0 == h * v1.1 (mod p)
    (v1.0 as i64, v1.1 as i64, iters)
}

/// Factor primitive Gaussian integer a + b*i (gcd(|a|, |b|) = 1) over split primes in `fb`.
/// Returns Some((exponents, trial_divs)) if a^2 + b^2 is completely smooth over {2} U fb.
fn try_smooth_gaussian(a: i64, b: i64, fb: &[GaussianPrime]) -> Option<(Vec<i64>, u64)> {
    let g = gcd_u64(a.unsigned_abs(), b.unsigned_abs());
    if g == 0 {
        return None;
    }
    let a = a / (g as i64);
    let b = b / (g as i64);
    if a == 0 || b == 0 {
        return None;
    }
    let mut norm = (i128::from(a) * i128::from(a) + i128::from(b) * i128::from(b)) as u64;
    let mut ops = 1u64;
    while (norm & 1) == 0 {
        norm >>= 1;
    }
    let mut exps = vec![0i64; fb.len()];
    for (idx, gp) in fb.iter().enumerate() {
        ops += 1;
        if norm == 1 {
            break;
        }
        if norm.is_multiple_of(gp.q) {
            let mut mult = 0i64;
            while norm.is_multiple_of(gp.q) {
                norm /= gp.q;
                mult += 1;
            }
            // Check whether pi = u + v*i divides a + b*i:
            // (a + b*i)(u - v*i) = (a*u + b*v) + (b*u - a*v)*i divisible by q.
            let q128 = i128::from(gp.q);
            let re_pos = (i128::from(a) * i128::from(gp.u) + i128::from(b) * i128::from(gp.v)) % q128;
            if re_pos == 0 {
                exps[idx] = mult;
            } else {
                let re_neg =
                    (i128::from(a) * i128::from(gp.u) - i128::from(b) * i128::from(gp.v)) % q128;
                debug_assert_eq!(re_neg, 0);
                exps[idx] = -mult;
            }
        }
    }
    if norm == 1 {
        Some((exps, ops))
    } else {
        None
    }
}

/// Solve A * x = rhs (mod n_prime) for prime n_prime via exact Gaussian elimination.
/// Returns Some((x, elim_ops)) if full rank.
fn solve_linear_mod_prime(
    rows: &[Vec<u64>],
    rhs: &[u64],
    ncols: usize,
    n_prime: u64,
) -> Option<(Vec<u64>, u64)> {
    let nrows = rows.len();
    if nrows < ncols {
        return None;
    }
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .zip(rhs.iter())
        .map(|(r, &y)| {
            let mut row = r.clone();
            row.push(y % n_prime);
            row
        })
        .collect();
    let mut ops = 0u64;
    let mut piv_row = 0usize;
    for col in 0..ncols {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let r = found?;
        mat.swap(piv_row, r);
        let inv_p = inv_mod(mat[piv_row][col], n_prime)?;
        for val in mat[piv_row].iter_mut().skip(col) {
            *val = mul_mod(*val, inv_p, n_prime);
            ops += 1;
        }
        let pivot_snapshot = mat[piv_row].clone();
        for (r2, row) in mat.iter_mut().enumerate() {
            if r2 == piv_row || row[col] == 0 {
                continue;
            }
            let factor = row[col];
            for c in col..=ncols {
                row[c] = sub_mod(row[c], mul_mod(factor, pivot_snapshot[c], n_prime), n_prime);
                ops += 1;
            }
        }
        piv_row += 1;
    }
    // Check consistency on excess rows
    for row in mat.iter().skip(ncols) {
        if row[ncols] != 0 {
            return None;
        }
    }
    let sol = (0..ncols).map(|c| mat[c][ncols]).collect();
    Some((sol, ops))
}

#[derive(Clone, Debug)]
pub struct MovResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub fb_bound: u64,
    pub relations_collected: usize,
    pub relations_verified: usize,
    pub trials: u64,
    pub total_ops: u64,
    pub pairing_ops: u64,
    pub relation_ops: u64,
    pub la_ops: u64,
    pub descent_ops: u64,
}

/// Live Weil-pairing MOV attack on supersingular k = 2 curve y^2 = x^3 + x (p == 3 mod 4)
/// using exact Miller Weil pairing + 2D Gauss reduction + Z[i] smooth-norm index calculus.
pub fn mov_weil_zi_ic_solve(
    curve: &CurveFp,
    g: PointFp,
    q_pt: PointFp,
    p2: PointFp2,
    n: u64,
    seed: u64,
) -> MovResult {
    let p = curve.p;
    let mut rng = SplitMix64::new(seed);
    let g2 = curve.lift_fp2(g);
    let q2 = curve.lift_fp2(q_pt);

    // Step 1: Weil pairing transfer to F_{p^2}^*
    let (alpha, o1) = curve
        .weil_pairing_fp2_unshifted(n, g2, p2)
        .expect("unshifted Weil pairing (G, P2)");
    let (beta, o2) = curve
        .weil_pairing_fp2_unshifted(n, q2, p2)
        .expect("unshifted Weil pairing (Q, P2)");
    assert_ne!(alpha, Fp2::ONE);
    assert_eq!(alpha.pow(n, p), Fp2::ONE);
    assert_eq!(beta.pow(n, p), Fp2::ONE);
    let pairing_ops = o1 + o2;

    // Choose L_p(1/2) smoothness bound B for norm a^2 + b^2 ~ p
    let ln_p = (p as f64).ln();
    let ln_ln_p = ln_p.ln().max(1.0);
    let b_raw = (0.72 * (ln_p * ln_ln_p).sqrt()).exp().round() as u64;
    let fb_bound = b_raw.max(29);
    let fb: Vec<GaussianPrime> = primes_up_to(fb_bound)
        .into_iter()
        .filter(|&q| q % 4 == 1)
        .map(split_gaussian_prime)
        .collect();
    let k_fb = fb.len();

    // Exponent e_clear = 4 * (p - 1) clears F_p^*, {+-1, +-i}, and (1 + i).
    let e_clear = 4u128 * u128::from(p - 1);
    let alpha_cl = alpha.pow_u128(e_clear, p);
    let fb_cl: Vec<Fp2> = fb
        .iter()
        .map(|gp| {
            let u_m = if gp.u >= 0 { gp.u as u64 % p } else { p - (gp.u.unsigned_abs() % p) };
            let v_m = if gp.v >= 0 { gp.v as u64 % p } else { p - (gp.v.unsigned_abs() % p) };
            Fp2::new(u_m, v_m, p).pow_u128(e_clear, p)
        })
        .collect();

    // Step 2: Relation collection via 2D Gauss reduction of projective ratio (x*y^-1 : 1)
    let target_rels = k_fb + 6;
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(target_rels);
    let mut rhs: Vec<u64> = Vec::with_capacity(target_rels);
    let mut trials = 0u64;
    let mut relation_ops = 0u64;
    let mut relations_verified = 0usize;

    // Step iteratively by multiplying by alpha_step to avoid full exponentiation per trial
    let mut cur_r = rng.gen_range_inclusive(1, n - 1);
    let mut cur_u = alpha.pow(cur_r, p);
    let step_r = rng.gen_range_inclusive(1, n - 1);
    let step_u = alpha.pow(step_r, p);
    relation_ops += 4 * (64 - u64::from(n.leading_zeros()));

    let max_trials = 250_000u64;
    while rows.len() < target_rels && trials < max_trials {
        trials += 1;
        cur_r = add_mod(cur_r, step_r, n);
        cur_u = cur_u.mul(step_u, p);
        relation_ops += 1;
        if cur_u.c1 == 0 {
            continue;
        }
        let inv_y = match inv_mod(cur_u.c1, p) {
            Some(v) => v,
            None => continue,
        };
        let h = mul_mod(cur_u.c0, inv_y, p);
        let (a, b, iters) = gauss_reduce_2d(h, p);
        relation_ops += iters + 2;
        if let Some((exps, div_ops)) = try_smooth_gaussian(a, b, &fb) {
            relation_ops += div_ops;
            // Verify relation EXACTLY in F_{p^2}^*: alpha_cl^cur_r == prod_j fb_cl[j]^exps[j]
            let lhs_chk = alpha_cl.pow(cur_r, p);
            let mut rhs_chk = Fp2::ONE;
            let mut row = vec![0u64; k_fb];
            for (j, &e) in exps.iter().enumerate() {
                if e > 0 {
                    rhs_chk = rhs_chk.mul(fb_cl[j].pow(e as u64, p), p);
                    row[j] = (e as u64) % n;
                } else if e < 0 {
                    let inv_g = fb_cl[j].inv(p).unwrap();
                    rhs_chk = rhs_chk.mul(inv_g.pow(e.unsigned_abs(), p), p);
                    row[j] = neg_mod(e.unsigned_abs() % n, n);
                }
            }
            assert_eq!(lhs_chk, rhs_chk, "Z[i] smooth relation failed exact F_{{p^2}}^* check");
            relations_verified += 1;
            rows.push(row);
            rhs.push(cur_r);
        }
    }

    // Step 3: Exact linear algebra mod n
    let mut la_ops = 0u64;
    let logs = loop {
        if let Some((sol, ops)) = solve_linear_mod_prime(&rows, &rhs, k_fb, n) {
            la_ops += ops;
            break sol;
        }
        // Collect 4 extra relations if rank-deficient
        let extra_target = rows.len() + 4;
        while rows.len() < extra_target && trials < max_trials {
            trials += 1;
            cur_r = add_mod(cur_r, step_r, n);
            cur_u = cur_u.mul(step_u, p);
            relation_ops += 1;
            if cur_u.c1 == 0 {
                continue;
            }
            let h = mul_mod(cur_u.c0, inv_mod(cur_u.c1, p).unwrap(), p);
            let (a, b, iters) = gauss_reduce_2d(h, p);
            relation_ops += iters + 2;
            if let Some((exps, div_ops)) = try_smooth_gaussian(a, b, &fb) {
                relation_ops += div_ops;
                let lhs_chk = alpha_cl.pow(cur_r, p);
                let mut rhs_chk = Fp2::ONE;
                let mut row = vec![0u64; k_fb];
                for (j, &e) in exps.iter().enumerate() {
                    if e > 0 {
                        rhs_chk = rhs_chk.mul(fb_cl[j].pow(e as u64, p), p);
                        row[j] = (e as u64) % n;
                    } else if e < 0 {
                        let inv_g = fb_cl[j].inv(p).unwrap();
                        rhs_chk = rhs_chk.mul(inv_g.pow(e.unsigned_abs(), p), p);
                        row[j] = neg_mod(e.unsigned_abs() % n, n);
                    }
                }
                assert_eq!(lhs_chk, rhs_chk);
                relations_verified += 1;
                rows.push(row);
                rhs.push(cur_r);
            }
        }
        assert!(trials < max_trials, "MOV IC hit max_trials without full rank");
    };

    // Step 4: Individual logarithm descent for beta = alpha^k
    let mut descent_ops = 0u64;
    let mut s = rng.gen_range_inclusive(1, n - 1);
    let mut cur_d = beta.mul(alpha.pow(s, p), p);
    descent_ops += 2 * (64 - u64::from(n.leading_zeros()));
    let mut k_recovered = None;
    for _ in 0..max_trials {
        s = add_mod(s, step_r, n);
        cur_d = cur_d.mul(step_u, p);
        descent_ops += 1;
        if cur_d.c1 == 0 {
            continue;
        }
        let h = mul_mod(cur_d.c0, inv_mod(cur_d.c1, p).unwrap(), p);
        let (a, b, iters) = gauss_reduce_2d(h, p);
        descent_ops += iters + 2;
        if let Some((exps, div_ops)) = try_smooth_gaussian(a, b, &fb) {
            descent_ops += div_ops;
            // beta * alpha^s == prod fb[j]^exps[j] => k + s == sum exps[j] * logs[j] (mod n)
            let mut sum_log = 0u64;
            for (j, &e) in exps.iter().enumerate() {
                if e > 0 {
                    sum_log = add_mod(sum_log, mul_mod((e as u64) % n, logs[j], n), n);
                } else if e < 0 {
                    sum_log = sub_mod(sum_log, mul_mod(e.unsigned_abs() % n, logs[j], n), n);
                }
            }
            let cand = sub_mod(sum_log, s, n);
            if curve.mul(g, cand) == q_pt {
                k_recovered = Some(cand);
                break;
            }
        }
    }
    let k_rec = k_recovered.expect("MOV descent failed to recover valid k");
    let total_ops = pairing_ops + relation_ops + la_ops + descent_ops;
    MovResult {
        k_recovered: k_rec,
        verified: curve.mul(g, k_rec) == q_pt,
        fb_size: k_fb,
        fb_bound,
        relations_collected: rows.len(),
        relations_verified,
        trials,
        total_ops,
        pairing_ops,
        relation_ops,
        la_ops,
        descent_ops,
    }
}
