//! Five-panel empirical engine for EXP-PCYC-001 (Panels 1-4 live Rust execution).

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{
    ec_fp2_add, ec_fp2_frob, ec_fp2_is_on_curve, ec_fp2_mul, ec_fp2_neg, ec_fp3_add, ec_fp3_frob,
    ec_fp3_is_on_curve, ec_fp3_mul, ec_fp3_neg, ec_fp_add, ec_fp_is_on_curve, ec_fp_mul,
    weil_pairing_fp2, weil_pairing_fp3, PtFp, PtFp2, PtFp3,
};
use crate::fp::{
    add_mod, gcd_u128, gcd_u64, inv_mod, inv_mod_u128, irreducible_factor_of_phi_m, legendre,
    mul_mod, mult_order_mod_prime, neg_mod, pow_mod, prime_factors_u64, primitive_root_small_prime,
    sub_mod, Fp2, Fp3, Fp3Ctx, Fp6, Poly, Rng64,
};

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        0.0
    };
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let se_slope = if xs.len() > 2 && sxx > 0.0 {
        (sse / (n - 2.0) / sxx).sqrt()
    } else {
        0.0
    };
    let t95 = 2.048; // conservative t-critical for df ~ 18..28
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - t95 * se_slope,
        ci95_high: slope + t95 * se_slope,
    }
}

// ============================================================
// Panel 1A: Exact Cyclotomic Gaussian Periods (20 primes 10..18b)
// ============================================================

#[derive(Clone, Debug)]
pub struct Panel1AResult {
    pub num_primes: usize,
    pub quad_checks: usize,
    pub quad_trace_passed: usize,
    pub quad_minpoly_passed: usize,
    pub quad_rationality_passed: usize,
    pub cubic_checks: usize,
    pub cubic_trace_passed: usize,
    pub cubic_minpoly_passed: usize,
    pub cubic_rationality_passed: usize,
    pub elapsed_ms: u64,
}

pub fn run_panel1a(
    primes: &[(String, u32, u64)],
    quad_m: &[u64],
    cubic_m: &[u64],
    seed: u64,
) -> Panel1AResult {
    let t0 = Instant::now();
    let mut quad_checks = 0usize;
    let mut quad_trace_passed = 0usize;
    let mut quad_minpoly_passed = 0usize;
    let mut quad_rationality_passed = 0usize;
    let mut cubic_checks = 0usize;
    let mut cubic_trace_passed = 0usize;
    let mut cubic_minpoly_passed = 0usize;
    let mut cubic_rationality_passed = 0usize;

    let mut all_m: Vec<u64> = quad_m.to_vec();
    for &m in cubic_m {
        if !all_m.contains(&m) {
            all_m.push(m);
        }
    }

    for &(_, _, p) in primes {
        // Precompute irreducible factor of Phi_m(X) and powers of zeta_m = X mod f(X)
        for &m in &all_m {
            let (f_irred, d) = irreducible_factor_of_phi_m(m, p, seed);
            assert_eq!(f_irred.deg() as u64, d);
            let x = Poly::x_poly().rem(&f_irred, p);
            let mut zpow = Vec::with_capacity(m as usize);
            zpow.push(Poly::constant(1, p));
            for i in 1..(m as usize) {
                zpow.push(zpow[i - 1].mul_mod(&x, &f_irred, p));
            }
            // Verify zeta^m == 1
            let zm = zpow[(m - 1) as usize].mul_mod(&x, &f_irred, p);
            assert_eq!(zm, Poly::constant(1, p));

            let g = primitive_root_small_prime(m);
            let neg_one = Poly::constant(p - 1, p);

            if quad_m.contains(&m) {
                quad_checks += 1;
                let mut eta = [Poly::zero(), Poly::zero()];
                let mut cur = 1u64;
                for idx in 0..(m - 1) {
                    let coset = (idx % 2) as usize;
                    eta[coset] = eta[coset].add(&zpow[cur as usize], p);
                    cur = (cur * g) % m;
                }
                if eta[0].add(&eta[1], p) == neg_one {
                    quad_trace_passed += 1;
                }
                // Minimal polynomial: eta^2 + eta + c0 == 0
                let c0 = if m % 4 == 1 {
                    neg_mod(((m - 1) / 4) % p, p)
                } else {
                    ((m + 1) / 4) % p
                };
                let c0_poly = Poly::constant(c0, p);
                let ok_mp = eta.iter().all(|e| {
                    let val = e.mul_mod(e, &f_irred, p).add(e, p).add(&c0_poly, p);
                    val.is_zero()
                });
                if ok_mp {
                    quad_minpoly_passed += 1;
                }
                let is_qr = legendre(p % m, m) == 1;
                if eta[0].is_scalar() == is_qr && eta[1].is_scalar() == is_qr {
                    quad_rationality_passed += 1;
                }
            }

            if cubic_m.contains(&m) {
                cubic_checks += 1;
                let mut eta = [Poly::zero(), Poly::zero(), Poly::zero()];
                let mut cur = 1u64;
                for idx in 0..(m - 1) {
                    let coset = (idx % 3) as usize;
                    eta[coset] = eta[coset].add(&zpow[cur as usize], p);
                    cur = (cur * g) % m;
                }
                if eta[0].add(&eta[1], p).add(&eta[2], p) == neg_one {
                    cubic_trace_passed += 1;
                }
                let (c1, c0) = match m {
                    7 => (neg_mod(2 % p, p), neg_mod(1 % p, p)),
                    13 => (neg_mod(4 % p, p), 1 % p),
                    19 => (neg_mod(6 % p, p), neg_mod(7 % p, p)),
                    _ => panic!("unexpected cubic conductor {m}"),
                };
                let c1_p = Poly::constant(c1, p);
                let c0_p = Poly::constant(c0, p);
                let ok_mp = eta.iter().all(|e| {
                    let e2 = e.mul_mod(e, &f_irred, p);
                    let e3 = e2.mul_mod(e, &f_irred, p);
                    let val = e3
                        .add(&e2, p)
                        .add(&c1_p.mul_mod(e, &f_irred, p), p)
                        .add(&c0_p, p);
                    val.is_zero()
                });
                if ok_mp {
                    cubic_minpoly_passed += 1;
                }
                let is_cr = pow_mod(p % m, ((m - 1) / 3) as u128, m) == 1;
                if eta.iter().all(|e| e.is_scalar() == is_cr) {
                    cubic_rationality_passed += 1;
                }
            }
        }
    }

    Panel1AResult {
        num_primes: primes.len(),
        quad_checks,
        quad_trace_passed,
        quad_minpoly_passed,
        quad_rationality_passed,
        cubic_checks,
        cubic_trace_passed,
        cubic_minpoly_passed,
        cubic_rationality_passed,
        elapsed_ms: t0.elapsed().as_millis() as u64,
    }
}

// ============================================================
// Panel 1B: F_{p^6} Subfield Norm Descent + F_p* L_p[1/2] IC
// ============================================================

fn bsgs_fp6_subgroup(g: Fp6, h: Fp6, ord: u64, p: u64, xi: u64) -> Option<u64> {
    let m = (ord as f64).sqrt().ceil() as u64 + 1;
    let mut baby: HashMap<Fp6, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Fp6::one();
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = cur.mul(g, p, xi);
    }
    let g_inv_m = g.pow((ord - (m % ord)) as u128, p, xi);
    let mut gamma = h;
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let x = (i * m + j) % ord;
            if g.pow(x as u128, p, xi) == h {
                return Some(x);
            }
        }
        gamma = gamma.mul(g_inv_m, p, xi);
    }
    None
}

fn fp6_element_order(g: Fp6, max_ord: u64, p: u64, xi: u64) -> u64 {
    let mut ord = max_ord;
    for (q, _) in prime_factors_u64(max_ord) {
        while ord.is_multiple_of(q) && g.pow((ord / q) as u128, p, xi) == Fp6::one() {
            ord /= q;
        }
    }
    ord
}

#[derive(Clone, Debug)]
pub struct FpIcRow {
    pub id: String,
    pub bits: u32,
    pub p: u64,
    pub q: u64,
    pub fb_size: usize,
    pub rels_found: usize,
    pub ic_ops: u64,
    pub rho_ref_ops: f64,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel1BResult {
    pub fp6_fields: usize,
    pub fp6_pairs_total: usize,
    pub fp6_n2_landing_passed: usize,
    pub fp6_n3_landing_passed: usize,
    pub fp6_n2_hom_passed: usize,
    pub fp6_n3_hom_passed: usize,
    pub fp6_crt_solves_passed: usize,
    pub fp_ic_solves_passed: usize,
    pub fp_ic_total: usize,
    pub fp_ic_ols: OlsFit,
    pub fp_ic_rows: Vec<FpIcRow>,
    pub elapsed_ms: u64,
}

fn first_k_primes(k: usize) -> Vec<u64> {
    let mut primes = Vec::with_capacity(k);
    let mut n = 2u64;
    while primes.len() < k {
        let mut is_p = true;
        for &pr in &primes {
            if pr * pr > n {
                break;
            }
            if n.is_multiple_of(pr) {
                is_p = false;
                break;
            }
        }
        if is_p {
            primes.push(n);
        }
        n += if n == 2 { 1 } else { 2 };
    }
    primes
}

/// Try factoring `val` over sorted prime factor base `fb` with exact `pr*pr > val` prime short-circuit.
fn try_smooth(mut val: u64, fb: &[u64]) -> (Option<Vec<u64>>, u64) {
    if val == 0 {
        return (None, 1);
    }
    let max_p = *fb.last().unwrap();
    let mut exps = vec![0u64; fb.len()];
    let mut ops = 0u64;
    for (i, &pr) in fb.iter().enumerate() {
        if pr * pr > val {
            if val == 1 {
                return (Some(exps), ops);
            }
            if val <= max_p {
                if let Ok(idx) = fb.binary_search(&val) {
                    exps[idx] += 1;
                    ops += 1;
                    return (Some(exps), ops);
                }
            }
            return (None, ops);
        }
        ops += 1;
        while val.is_multiple_of(pr) {
            val /= pr;
            exps[i] += 1;
            ops += 1;
        }
        if val == 1 {
            return (Some(exps), ops);
        }
    }
    (None, ops)
}

/// Sparse Gaussian elimination over F_q for `A * x = b (mod q)`. Returns `(Some(x), ops)`.
fn solve_linear_mod_q(
    mut rows: Vec<(Vec<u64>, u64)>,
    n_vars: usize,
    q: u64,
) -> (Option<Vec<u64>>, u64) {
    let mut ops = 0u64;
    let mut piv_row = 0usize;
    let m = rows.len();
    for col in 0..n_vars {
        // Pick sparsest available pivot row with nonzero entry in `col`
        let mut found: Option<(usize, usize)> = None;
        for (r, row) in rows.iter().enumerate().skip(piv_row) {
            if row.0[col] != 0 {
                let nnz = row.0.iter().skip(col).filter(|&&v| v != 0).count();
                if found.is_none_or(|(_, best_nnz)| nnz < best_nnz) {
                    found = Some((r, nnz));
                }
            }
        }
        let Some((fr, _)) = found else {
            return (None, ops);
        };
        rows.swap(piv_row, fr);
        let inv = inv_mod(rows[piv_row].0[col], q).unwrap();
        ops += 1;
        let mut nz_cols = Vec::new();
        for (c, v) in rows[piv_row].0.iter_mut().enumerate().skip(col) {
            if *v != 0 {
                *v = mul_mod(*v, inv, q);
                ops += 1;
                nz_cols.push((c, *v));
            }
        }
        if rows[piv_row].1 != 0 {
            rows[piv_row].1 = mul_mod(rows[piv_row].1, inv, q);
            ops += 1;
        }
        let pivot_rhs = rows[piv_row].1;
        for (r, row) in rows.iter_mut().enumerate().take(m) {
            if r == piv_row {
                continue;
            }
            let factor = row.0[col];
            if factor == 0 {
                continue;
            }
            for &(c, pv) in &nz_cols {
                let prod = mul_mod(factor, pv, q);
                row.0[c] = sub_mod(row.0[c], prod, q);
                ops += 1;
            }
            if pivot_rhs != 0 {
                let prod_b = mul_mod(factor, pivot_rhs, q);
                row.1 = sub_mod(row.1, prod_b, q);
                ops += 1;
            }
        }
        piv_row += 1;
    }
    let mut sol = vec![0u64; n_vars];
    for (i, slot) in sol.iter_mut().enumerate() {
        *slot = rows[i].1;
    }
    (Some(sol), ops)
}

/// Half-GCD rational reconstruction: given `z mod p`, find `(a_abs, b_abs, neg_sign)`
/// with `0 < a_abs, b_abs <= isqrt(p) + 1` such that `±a_abs == b_abs * z (mod p)`.
/// Note squaring kills the sign: `a_abs^2 == b_abs^2 * z^2 (mod p)`!
fn half_gcd_reconstruct(z: u64, p: u64) -> (u64, u64, u64) {
    let bound = (p as f64).sqrt() as i128;
    let mut r0: i128 = p as i128;
    let mut r1: i128 = z as i128;
    let mut t0: i128 = 0;
    let mut t1: i128 = 1;
    let mut ops = 0u64;
    while r1 > bound {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
        ops += 1;
    }
    (r1.unsigned_abs() as u64, t1.unsigned_abs() as u64, ops)
}

pub fn run_panel1b(
    fp6_primes: &[(String, u32, u64, u64)],
    pairs_per_field: usize,
    ic_primes: &[(String, u32, u64, u64, u64, u64)],
    seed: u64,
) -> Panel1BResult {
    let t0 = Instant::now();
    let mut rng = Rng64::new(seed ^ 0x1B1B_2026);
    let mut fp6_pairs_total = 0usize;
    let mut fp6_n2_landing_passed = 0usize;
    let mut fp6_n3_landing_passed = 0usize;
    let mut fp6_n2_hom_passed = 0usize;
    let mut fp6_n3_hom_passed = 0usize;
    let mut fp6_crt_solves_passed = 0usize;

    for &(_, _, p, xi) in fp6_primes {
        // Verify 100 random (g, k) pairs for N_{6/2} and N_{6/3}
        for _ in 0..pairs_per_field {
            fp6_pairs_total += 1;
            let mut g = Fp6::zero();
            while g == Fp6::zero() {
                g = Fp6 {
                    c: [
                        rng.gen_range(p),
                        rng.gen_range(p),
                        rng.gen_range(p),
                        rng.gen_range(p),
                        rng.gen_range(p),
                        rng.gen_range(p),
                    ],
                };
            }
            let k = (rng.next_u64() % 50_000 + 2) as u128;
            let gk = g.pow(k, p, xi);
            let n2_g = g.norm_to_fp2(p, xi);
            let n3_g = g.norm_to_fp3(p, xi);
            let n2_gk = gk.norm_to_fp2(p, xi);
            let n3_gk = gk.norm_to_fp3(p, xi);
            if n2_g.is_in_fp2() && n2_gk.is_in_fp2() {
                fp6_n2_landing_passed += 1;
            }
            if n3_g.is_in_fp3() && n3_gk.is_in_fp3() {
                fp6_n3_landing_passed += 1;
            }
            if n2_gk == n2_g.pow(k, p, xi) {
                fp6_n2_hom_passed += 1;
            }
            if n3_gk == n3_g.pow(k, p, xi) {
                fp6_n3_hom_passed += 1;
            }
        }

        // Live Norm-Descent CRT Subgroup DLP in F_{p^6}^* -> F_{p^2}^* x F_{p^3}^*
        // m2 = (p+1)/2 (coprime to 3 and p^2+p+1), m3 = (p^2+p+1)/3 (odd, coprime to p+1)
        let m2 = p.div_ceil(2);
        let m3 = (p * p + p + 1) / 3;
        let cofac: u128 = 6u128 * (p as u128 - 1) * ((p as u128) * (p as u128) - (p as u128) + 1);
        let mut g_sub = Fp6::one();
        let mut ord2 = 1u64;
        let mut ord3 = 1u64;
        for attempt in 1..200u64 {
            let cand = Fp6 {
                c: [
                    (attempt * 3 + 1) % p,
                    (attempt * 5 + 2) % p,
                    (attempt + 1) % p,
                    1 % p,
                    0,
                    1 % p,
                ],
            };
            let g0 = cand.pow(cofac, p, xi);
            let n2 = g0.norm_to_fp2(p, xi);
            let n3 = g0.norm_to_fp3(p, xi);
            let o2 = fp6_element_order(n2, m2, p, xi);
            let o3 = fp6_element_order(n3, m3, p, xi);
            if o2 > 1 && o3 > 1 {
                g_sub = g0;
                ord2 = o2;
                ord3 = o3;
                break;
            }
        }
        assert!(ord2 > 1 && ord3 > 1 && gcd_u64(ord2, ord3) == 1);
        let full_ord = (ord2 as u128) * (ord3 as u128);
        let k_secret = ((rng.next_u64() as u128) % (full_ord - 2)) + 2;
        let h_sub = g_sub.pow(k_secret, p, xi);

        // Descend via N_{6/2} and N_{6/3}
        let g2 = g_sub.norm_to_fp2(p, xi);
        let h2 = h_sub.norm_to_fp2(p, xi);
        let g3 = g_sub.norm_to_fp3(p, xi);
        let h3 = h_sub.norm_to_fp3(p, xi);
        assert!(g2.is_in_fp2() && h2.is_in_fp2() && g3.is_in_fp3() && h3.is_in_fp3());

        let x2 = bsgs_fp6_subgroup(g2, h2, ord2, p, xi).expect("F_{p^2} norm DLP failed");
        let x3 = bsgs_fp6_subgroup(g3, h3, ord3, p, xi).expect("F_{p^3} norm DLP failed");

        // CRT reconstruct k_rec mod (ord2 * ord3)
        let inv_o2_mod_o3 = inv_mod_u128(ord2 as u128, ord3 as u128).unwrap();
        let diff = ((x3 as u128) + (ord3 as u128) - ((x2 as u128) % (ord3 as u128))) % (ord3 as u128);
        let t_crt = (diff * inv_o2_mod_o3) % (ord3 as u128);
        let k_rec = (x2 as u128) + (ord2 as u128) * t_crt;
        assert_eq!(gcd_u128(ord2 as u128, ord3 as u128), 1);
        if g_sub.pow(k_rec, p, xi) == h_sub && k_rec == k_secret {
            fp6_crt_solves_passed += 1;
        }
    }

    // Live F_p* L_p[1/2] Rational-Reconstruction B-smooth Index-Calculus Control (20 safe primes 14b..26b)
    let mut fp_ic_solves_passed = 0usize;
    let mut fp_ic_rows = Vec::with_capacity(ic_primes.len());
    let mut xs_ic = Vec::with_capacity(ic_primes.len());
    let mut ys_ic = Vec::with_capacity(ic_primes.len());

    for (id, bits, p, q, g, k_secret) in ic_primes {
        let p = *p;
        let q = *q;
        let g = *g;
        let k_secret = *k_secret;
        let h = pow_mod(g, k_secret as u128, p);
        // Subexponential factor base size tuned for O(sqrt(p)) half-GCD residues
        let fb_size: usize = match *bits {
            14 => 11,
            17 => 14,
            20 => 18,
            23 => 23,
            26 => 29,
            _ => 18,
        };
        let fb = first_k_primes(fb_size);
        let mut total_ops = 0u64;
        let mut rows: Vec<(Vec<u64>, u64)> = Vec::with_capacity(fb_size + 12);
        let mut seen = vec![false; fb_size];
        // Built-in relation: g = 4 = 2^2 -> x_0 = log_g(2^2) = 1 (mod q)
        let mut r0 = vec![0u64; fb_size];
        r0[0] = 1;
        seen[0] = true;
        rows.push((r0, 1));

        // Collect O(sqrt(p)) rational-reconstruction smooth relations:
        // y = g^e mod p, a == ±b*y (mod p) with a,b <= sqrt(p) => a^2 == b^2 * g^{2e} (mod p)
        // => sum_i (a_i - b_i) * x_i == 2*e (mod q)
        let mut e = 1u64;
        let mut y = g % p;
        let target_rels = fb_size + 5;
        while rows.len() < target_rels || seen.iter().any(|&s| !s) {
            let (a_abs, b_abs, hgcd_ops) = half_gcd_reconstruct(y, p);
            total_ops += hgcd_ops + 1;
            let (sm_a, ops_a) = try_smooth(a_abs, &fb);
            total_ops += ops_a;
            if let Some(ex_a) = sm_a {
                let (sm_b, ops_b) = try_smooth(b_abs, &fb);
                total_ops += ops_b;
                if let Some(ex_b) = sm_b {
                    let mut diff = vec![0u64; fb_size];
                    for i in 0..fb_size {
                        diff[i] = sub_mod(ex_a[i] % q, ex_b[i] % q, q);
                        if diff[i] != 0 {
                            seen[i] = true;
                        }
                    }
                    let rhs = add_mod(e % q, e % q, q); // 2*e mod q
                    rows.push((diff, rhs));
                }
            }
            e += 1;
            y = mul_mod(y, g, p);
        }

        // Solve sparse linear system mod q; if rank deficient, gather 3 more relations
        let sol = loop {
            let (maybe_sol, la_ops) = solve_linear_mod_q(rows.clone(), fb_size, q);
            total_ops += la_ops;
            if let Some(s) = maybe_sol {
                break s;
            }
            let mut added = 0;
            while added < 3 {
                let (a_abs, b_abs, hgcd_ops) = half_gcd_reconstruct(y, p);
                total_ops += hgcd_ops + 1;
                let (sm_a, ops_a) = try_smooth(a_abs, &fb);
                total_ops += ops_a;
                if let Some(ex_a) = sm_a {
                    let (sm_b, ops_b) = try_smooth(b_abs, &fb);
                    total_ops += ops_b;
                    if let Some(ex_b) = sm_b {
                        let mut diff = vec![0u64; fb_size];
                        for i in 0..fb_size {
                            diff[i] = sub_mod(ex_a[i] % q, ex_b[i] % q, q);
                        }
                        let rhs = add_mod(e % q, e % q, q);
                        rows.push((diff, rhs));
                        added += 1;
                    }
                }
                e += 1;
                y = mul_mod(y, g, p);
            }
        };

        // Verify every factor-base logarithm g^{sol[i]} == fb[i]^2 mod p
        for (i, &pr) in fb.iter().enumerate() {
            let pr2 = mul_mod(pr % p, pr % p, p);
            assert_eq!(pow_mod(g, sol[i] as u128, p), pr2);
        }

        // Individual logarithm descent via O(sqrt(p)) rational reconstruction
        let inv2_q = inv_mod(2, q).unwrap();
        let mut r_step = 1u64;
        let mut z = mul_mod(h, g, p);
        let k_rec = loop {
            let (a_abs, b_abs, hgcd_ops) = half_gcd_reconstruct(z, p);
            total_ops += hgcd_ops + 1;
            let (sm_a, ops_a) = try_smooth(a_abs, &fb);
            total_ops += ops_a;
            if let Some(ex_a) = sm_a {
                let (sm_b, ops_b) = try_smooth(b_abs, &fb);
                total_ops += ops_b;
                if let Some(ex_b) = sm_b {
                    let mut acc = 0u64;
                    for i in 0..fb_size {
                        let d = sub_mod(ex_a[i] % q, ex_b[i] % q, q);
                        if d != 0 {
                            acc = add_mod(acc, mul_mod(d, sol[i], q), q);
                        }
                    }
                    let half = mul_mod(acc, inv2_q, q);
                    break sub_mod(half, r_step % q, q);
                }
            }
            r_step += 1;
            z = mul_mod(z, g, p);
        };

        let verified = pow_mod(g, k_rec as u128, p) == h && k_rec == k_secret;
        if verified {
            fp_ic_solves_passed += 1;
        }
        xs_ic.push((q as f64).log2());
        ys_ic.push((total_ops as f64).log2());
        fp_ic_rows.push(FpIcRow {
            id: id.clone(),
            bits: *bits,
            p,
            q,
            fb_size,
            rels_found: rows.len(),
            ic_ops: total_ops,
            rho_ref_ops: (q as f64).sqrt() * 1.2533,
            verified,
        });
    }

    let fp_ic_ols = ols_log2(&xs_ic, &ys_ic);
    Panel1BResult {
        fp6_fields: fp6_primes.len(),
        fp6_pairs_total,
        fp6_n2_landing_passed,
        fp6_n3_landing_passed,
        fp6_n2_hom_passed,
        fp6_n3_hom_passed,
        fp6_crt_solves_passed,
        fp_ic_solves_passed,
        fp_ic_total: ic_primes.len(),
        fp_ic_ols,
        fp_ic_rows,
        elapsed_ms: t0.elapsed().as_millis() as u64,
    }
}

// ============================================================
// Panel 2: Live Balasubramanian-Koblitz Small-k Control (16 curves)
// ============================================================

#[derive(Clone, Debug)]
pub struct BkControlRow {
    pub id: String,
    pub k: u32,
    pub p: u64,
    pub n: u64,
    pub gcd_n_p_minus_1: u64,
    pub ord_n_p: u64,
    pub full_torsion_split: bool,
    pub frob_matrix_exact: bool,
    pub weil_nontrivial: bool,
    pub weil_order_n: bool,
    pub weil_bilinear: bool,
    pub mov_transfer_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub total_curves: usize,
    pub k2_passed: usize,
    pub k3_passed: usize,
    pub all_passed: usize,
    pub rows: Vec<BkControlRow>,
    pub elapsed_ms: u64,
}

pub struct K2CurveSeed {
    pub id: String,
    pub p: u64,
    pub n: u64,
    pub cofactor: u64,
    pub a: u64,
    pub b: u64,
    pub px: u64,
    pub py: u64,
}

pub struct K3CurveSeed {
    pub id: String,
    pub p: u64,
    pub n: u64,
    pub t: i64,
    pub a: u64,
    pub b: u64,
    pub px: u64,
    pub py: u64,
}

pub fn run_panel2(k2_curves: &[K2CurveSeed], k3_curves: &[K3CurveSeed]) -> Panel2Result {
    let t0 = Instant::now();
    let mut rows = Vec::with_capacity(k2_curves.len() + k3_curves.len());
    let mut k2_passed = 0usize;
    let mut k3_passed = 0usize;

    // 8 k=2 curves
    for c in k2_curves {
        let p = c.p;
        let n = c.n;
        let g = gcd_u64(n, p - 1);
        let ord = mult_order_mod_prime(p, n);
        let p_pt = PtFp2::Aff(Fp2::from_fp(c.px), Fp2::from_fp(c.py));
        assert!(ec_fp2_is_on_curve(p_pt, c.a, c.b, p));

        // #E(F_{p^2}) = (p+1)^2 = (cofactor * N)^2; cofactor in E(F_{p^2}) is cofactor^2 = 16
        let h2 = (c.cofactor as u128) * (c.cofactor as u128);
        let mut q_pt = PtFp2::Inf;
        'outer2: for c0 in 1..p {
            for c1 in 1..p {
                let x = Fp2 { c0, c1 };
                let rhs = x
                    .sq(p)
                    .mul(x, p)
                    .add(Fp2::from_fp(c.a).mul(x, p), p)
                    .add(Fp2::from_fp(c.b), p);
                if let Some(y) = rhs.sqrt(p) {
                    let r = PtFp2::Aff(x, y);
                    let t = ec_fp2_mul(h2, r, c.a, p);
                    // Project onto ker(pi - [p]) via pi(T) - T
                    let cand = ec_fp2_add(ec_fp2_frob(t, p), ec_fp2_neg(t, p), c.a, p);
                    if cand != PtFp2::Inf && ec_fp2_frob(cand, p) != cand {
                        q_pt = cand;
                        break 'outer2;
                    }
                }
            }
        }
        let n_p = ec_fp2_mul(n as u128, p_pt, c.a, p);
        let n_q = ec_fp2_mul(n as u128, q_pt, c.a, p);
        let pi_p = ec_fp2_frob(p_pt, p);
        let pi_q = ec_fp2_frob(q_pt, p);
        let pi2_q = ec_fp2_frob(pi_q, p);
        let p_times_q = ec_fp2_mul((p % n) as u128, q_pt, c.a, p);

        let full_torsion_split =
            p_pt != PtFp2::Inf && q_pt != PtFp2::Inf && n_p == PtFp2::Inf && n_q == PtFp2::Inf && pi2_q == q_pt;
        let frob_matrix_exact = pi_p == p_pt && pi_q == p_times_q && pi_q != q_pt && pow_mod(p, 2, n) == 1;

        let e = weil_pairing_fp2(n, p_pt, q_pt, c.a, c.b, p).expect("Weil pairing k=2 failed");
        let weil_nontrivial = e != Fp2::one();
        let weil_order_n = e.pow(n as u128, p) == Fp2::one();
        let e_bilin = weil_pairing_fp2(
            n,
            ec_fp2_mul(3, p_pt, c.a, p),
            ec_fp2_mul(5, q_pt, c.a, p),
            c.a,
            c.b,
            p,
        )
        .expect("Weil pairing bilinearity k=2 failed");
        let weil_bilinear = e_bilin == e.pow(15, p);

        // MOV/BK DLP transfer check
        let s_sec = (n / 3) + 7;
        let target_pt = ec_fp2_mul(s_sec as u128, p_pt, c.a, p);
        let e_target = weil_pairing_fp2(n, target_pt, q_pt, c.a, c.b, p).unwrap();
        let mov_transfer_verified = e_target == e.pow(s_sec as u128, p);

        let ok = g == 1
            && ord == 2
            && full_torsion_split
            && frob_matrix_exact
            && weil_nontrivial
            && weil_order_n
            && weil_bilinear
            && mov_transfer_verified;
        if ok {
            k2_passed += 1;
        }
        rows.push(BkControlRow {
            id: c.id.clone(),
            k: 2,
            p,
            n,
            gcd_n_p_minus_1: g,
            ord_n_p: ord,
            full_torsion_split,
            frob_matrix_exact,
            weil_nontrivial,
            weil_order_n,
            weil_bilinear,
            mov_transfer_verified,
        });
    }

    // 8 ordinary k=3 MNT curves
    for c in k3_curves {
        let p = c.p;
        let n = c.n;
        let g = gcd_u64(n, p - 1);
        let ord = mult_order_mod_prime(p, n);
        let ctx = Fp3Ctx::build(p);
        let p_pt = PtFp3::Aff(Fp3::from_fp(c.px), Fp3::from_fp(c.py));
        assert!(ec_fp3_is_on_curve(p_pt, c.a, c.b, &ctx));

        // #E(F_{p^3}) = p^3 + 1 - (t^3 - 3*p*t)
        let p128 = p as i128;
        let t128 = c.t as i128;
        let t3 = t128 * t128 * t128 - 3 * p128 * t128;
        let ord_fp3 = (p128 * p128 * p128 + 1 - t3) as u128;
        let n128 = n as u128;
        assert_eq!(ord_fp3 % (n128 * n128), 0);
        let mut h3 = ord_fp3 / (n128 * n128);
        while h3.is_multiple_of(n128) {
            h3 /= n128;
        }

        let mut q_pt = PtFp3::Inf;
        'outer3: for c0 in 1..p {
            for c1 in 1..p {
                let x = Fp3 { c: [c0, c1, 1 % p] };
                let rhs = x
                    .sq(&ctx)
                    .mul(x, &ctx)
                    .add(Fp3::from_fp(c.a).mul(x, &ctx), p)
                    .add(Fp3::from_fp(c.b), p);
                if let Some(y) = rhs.sqrt(&ctx) {
                    let r = PtFp3::Aff(x, y);
                    let t = ec_fp3_mul(h3, r, c.a, &ctx);
                    // Project onto ker(pi - [p]) via pi(T) - T
                    let cand = ec_fp3_add(ec_fp3_frob(t, &ctx), ec_fp3_neg(t, p), c.a, &ctx);
                    if cand != PtFp3::Inf
                        && ec_fp3_mul(n128, cand, c.a, &ctx) == PtFp3::Inf
                        && ec_fp3_frob(cand, &ctx) != cand
                    {
                        q_pt = cand;
                        break 'outer3;
                    }
                }
            }
        }
        let n_p = ec_fp3_mul(n128, p_pt, c.a, &ctx);
        let n_q = ec_fp3_mul(n128, q_pt, c.a, &ctx);
        let pi_p = ec_fp3_frob(p_pt, &ctx);
        let pi_q = ec_fp3_frob(q_pt, &ctx);
        let pi2_q = ec_fp3_frob(pi_q, &ctx);
        let pi3_q = ec_fp3_frob(pi2_q, &ctx);
        let p_times_q = ec_fp3_mul((p % n) as u128, q_pt, c.a, &ctx);

        let full_torsion_split =
            p_pt != PtFp3::Inf && q_pt != PtFp3::Inf && n_p == PtFp3::Inf && n_q == PtFp3::Inf && pi3_q == q_pt;
        let frob_matrix_exact = pi_p == p_pt && pi_q == p_times_q && pi_q != q_pt && pow_mod(p, 3, n) == 1;

        let e = weil_pairing_fp3(n, p_pt, q_pt, c.a, c.b, &ctx).expect("Weil pairing k=3 failed");
        let weil_nontrivial = e != Fp3::one();
        let weil_order_n = e.pow(n128, &ctx) == Fp3::one();
        let e_bilin = weil_pairing_fp3(
            n,
            ec_fp3_mul(3, p_pt, c.a, &ctx),
            ec_fp3_mul(5, q_pt, c.a, &ctx),
            c.a,
            c.b,
            &ctx,
        )
        .expect("Weil pairing bilinearity k=3 failed");
        let weil_bilinear = e_bilin == e.pow(15, &ctx);

        let s_sec = (n / 3) + 11;
        let target_pt = ec_fp3_mul(s_sec as u128, p_pt, c.a, &ctx);
        let e_target = weil_pairing_fp3(n, target_pt, q_pt, c.a, c.b, &ctx).unwrap();
        let mov_transfer_verified = e_target == e.pow(s_sec as u128, &ctx);

        let ok = g == 1
            && ord == 3
            && full_torsion_split
            && frob_matrix_exact
            && weil_nontrivial
            && weil_order_n
            && weil_bilinear
            && mov_transfer_verified;
        if ok {
            k3_passed += 1;
        }
        rows.push(BkControlRow {
            id: c.id.clone(),
            k: 3,
            p,
            n,
            gcd_n_p_minus_1: g,
            ord_n_p: ord,
            full_torsion_split,
            frob_matrix_exact,
            weil_nontrivial,
            weil_order_n,
            weil_bilinear,
            mov_transfer_verified,
        });
    }

    Panel2Result {
        total_curves: rows.len(),
        k2_passed,
        k3_passed,
        all_passed: k2_passed + k3_passed,
        rows,
        elapsed_ms: t0.elapsed().as_millis() as u64,
    }
}

// ============================================================
// Panel 3 & 4: 28 Cold Prime-Order Curves (12b..18b), 28,000 Targets,
//              112 Pollard Rho Solves, Element-Size Wall & Period Probe
// ============================================================

#[derive(Clone, Debug)]
pub struct ColdCurveSeed {
    pub id: String,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub a: u64,
    pub b: u64,
    pub px: u64,
    pub py: u64,
}

/// Exact Phi_d(p) mod n for d in 1..=12.
pub fn phi_d_mod(d: u32, p: u64, n: u64) -> u64 {
    let x = p % n;
    let x2 = mul_mod(x, x, n);
    let x3 = mul_mod(x2, x, n);
    let x4 = mul_mod(x2, x2, n);
    let x5 = mul_mod(x4, x, n);
    let x6 = mul_mod(x3, x3, n);
    let x7 = mul_mod(x6, x, n);
    let x8 = mul_mod(x4, x4, n);
    let x9 = mul_mod(x8, x, n);
    let x10 = mul_mod(x5, x5, n);
    match d {
        1 => sub_mod(x, 1 % n, n),
        2 => add_mod(x, 1 % n, n),
        3 => add_mod(add_mod(x2, x, n), 1 % n, n),
        4 => add_mod(x2, 1 % n, n),
        5 => add_mod(add_mod(add_mod(x4, x3, n), add_mod(x2, x, n), n), 1 % n, n),
        6 => add_mod(sub_mod(x2, x, n), 1 % n, n),
        7 => add_mod(
            add_mod(add_mod(x6, x5, n), add_mod(x4, x3, n), n),
            add_mod(add_mod(x2, x, n), 1 % n, n),
            n,
        ),
        8 => add_mod(x4, 1 % n, n),
        9 => add_mod(add_mod(x6, x3, n), 1 % n, n),
        10 => add_mod(sub_mod(add_mod(sub_mod(x4, x3, n), x2, n), x, n), 1 % n, n),
        11 => add_mod(
            add_mod(add_mod(add_mod(x10, x9, n), add_mod(x8, x7, n), n), add_mod(add_mod(x6, x5, n), add_mod(x4, x3, n), n), n),
            add_mod(add_mod(x2, x, n), 1 % n, n),
            n,
        ),
        12 => add_mod(sub_mod(x4, x2, n), 1 % n, n),
        _ => panic!("unsupported d={d}"),
    }
}

/// Compute ROC AUC for binary labels and discrete integer scores.
fn compute_auc(scores: &[u64], labels: &[u8]) -> f64 {
    let mut pos = 0u64;
    let mut neg = 0u64;
    let mut hist_pos = [0u64; 32];
    let mut hist_neg = [0u64; 32];
    for (&s, &l) in scores.iter().zip(labels.iter()) {
        let idx = (s as usize).min(31);
        if l == 1 {
            pos += 1;
            hist_pos[idx] += 1;
        } else {
            neg += 1;
            hist_neg[idx] += 1;
        }
    }
    if pos == 0 || neg == 0 {
        return 0.5;
    }
    let mut concordant = 0.0;
    let mut cum_neg = 0u64;
    for bin in 0..32 {
        concordant += (hist_pos[bin] as f64) * (cum_neg as f64 + 0.5 * (hist_neg[bin] as f64));
        cum_neg += hist_neg[bin];
    }
    concordant / ((pos as f64) * (neg as f64))
}

/// Miller-Madow bias-corrected mutual information in bits between X in [0..nx) and Y in [0..ny).
fn compute_mi_bc(xs: &[usize], ys: &[usize], nx: usize, ny: usize) -> f64 {
    let n = xs.len() as f64;
    let mut joint = vec![0usize; nx * ny];
    let mut mx = vec![0usize; nx];
    let mut my = vec![0usize; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        mx[x] += 1;
        my[y] += 1;
    }
    let mut mi = 0.0;
    let mut non_empty_xy = 0usize;
    let non_empty_x = mx.iter().filter(|&&c| c > 0).count();
    let non_empty_y = my.iter().filter(|&&c| c > 0).count();
    for x in 0..nx {
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c > 0 {
                non_empty_xy += 1;
                let pxy = c as f64 / n;
                let px = mx[x] as f64 / n;
                let py = my[y] as f64 / n;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    // Miller-Madow bias correction: (df_xy - df_x - df_y) / (2 * N * ln 2)
    let df = (non_empty_xy as isize - non_empty_x as isize - non_empty_y as isize + 1).max(0) as f64;
    let bias = df / (2.0 * n * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

#[derive(Clone, Debug)]
pub struct ColdCurveRow {
    pub id: String,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub gcd_n_p_minus_1: u64,
    pub ord_n_p: u64,
    pub k_over_n: f64,
    pub elem_bits: u64,
    pub sqrt_n: f64,
    pub elem_bits_over_sqrt_n: f64,
    pub cyclotomic_div_hits: usize,
    pub norm_trivial_passed: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ops30: f64,
    pub rho_solves_verified: usize,
    pub period_probe_solves: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3And4Result {
    pub num_curves: usize,
    pub gcd_eq_1_count: usize,
    pub k_le_32_count: usize,
    pub min_k: u64,
    pub median_k_over_n: f64,
    pub ols_k_vs_n: OlsFit,
    pub ols_elem_bits_vs_n: OlsFit,
    pub targets_total: usize,
    pub norm_trivial_targets_passed: usize,
    pub norm_trivial_evals_passed: usize,
    pub norm_trivial_evals_total: usize,
    pub auc_lsb: f64,
    pub auc_msb: f64,
    pub mi_bc_bits: f64,
    pub cyclotomic_pairs_total: usize,
    pub cyclotomic_div_hits_total: usize,
    pub rho_targets_total: usize,
    pub rho_solves_verified: usize,
    pub ols_rho_steps: OlsFit,
    pub ols_rho_ops30: OlsFit,
    pub bk_floor_loses_to_rho_count: usize,
    pub bk_floor_ratio_18b_elem_bits_vs_rho_steps: f64,
    pub gaussian_period_probe_solves: usize,
    pub rows: Vec<ColdCurveRow>,
    pub elapsed_ms: u64,
}

/// Cycle-free W=16 Teske r-adding Pollard rho with Brent cycle detection and negation-map
/// collision check (`x1 == x2` catches both `tx == hx` and `tx == -hx`), O(1) RAM.
/// Returns `(k_rec, steps, ops30)`.
fn pollard_rho_w16_neg(
    p_pt: PtFp,
    q_pt: PtFp,
    a: u64,
    p: u64,
    n: u64,
    seed: u64,
) -> (u64, u64, u64) {
    let mut rng = Rng64::new(seed);
    let mut total_steps = 0u64;

    for _restart in 0..32 {
        // Build 16 deterministic random walk steps R_j = [u_j]P + [v_j]Q
        let mut us = [0u64; 16];
        let mut vs = [0u64; 16];
        let mut rs = [PtFp::Inf; 16];
        for j in 0..16 {
            us[j] = rng.gen_range(n - 1) + 1;
            vs[j] = rng.gen_range(n - 1) + 1;
            rs[j] = ec_fp_add(
                ec_fp_mul(us[j], p_pt, a, p),
                ec_fp_mul(vs[j], q_pt, a, p),
                a,
                p,
            );
        }

        let step = |pt: PtFp, ca: u64, cb: u64| -> (PtFp, u64, u64) {
            let idx = match pt {
                PtFp::Inf => 0usize,
                PtFp::Aff(x, y) => {
                    let h = x.wrapping_mul(0x9E37_79B9) ^ (y & 1).wrapping_mul(0x517C_C1B7);
                    ((h >> 4) & 15) as usize
                }
            };
            let next_pt = ec_fp_add(pt, rs[idx], a, p);
            let next_a = add_mod(ca, us[idx], n);
            let next_b = add_mod(cb, vs[idx], n);
            (next_pt, next_a, next_b)
        };

        let a0 = rng.gen_range(n - 1) + 1;
        let b0 = rng.gen_range(n - 1) + 1;
        let start = ec_fp_add(ec_fp_mul(a0, p_pt, a, p), ec_fp_mul(b0, q_pt, a, p), a, p);

        // Brent's cycle detector (1 EC addition per step, O(1) RAM)
        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tx, mut ta, mut tb) = (start, a0, b0);
        let (mut hx, mut ha, mut hb) = step(start, a0, b0);
        total_steps += 1;
        let limit = ((n as f64).sqrt() * 12.0) as u64 + 128;

        for _ in 0..limit {
            if let (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) = (tx, hx) {
                if x1 == x2 {
                    let (da, db) = if y1 == y2 {
                        (sub_mod(ta, ha, n), sub_mod(hb, tb, n))
                    } else {
                        (neg_mod(add_mod(ta, ha, n), n), add_mod(tb, hb, n))
                    };
                    if db != 0 {
                        if let Some(inv_db) = inv_mod(db, n) {
                            let k = mul_mod(da, inv_db, n);
                            if ec_fp_mul(k, p_pt, a, p) == q_pt {
                                // Standard affine EC add cost = 1 inv (~30 muls) + 3 muls = 33 ops30
                                return (k, total_steps, total_steps * 33);
                            }
                        }
                    }
                    break;
                }
            }
            if power == lam {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let h_next = step(hx, ha, hb);
            hx = h_next.0;
            ha = h_next.1;
            hb = h_next.2;
            lam += 1;
            total_steps += 1;
        }
    }
    panic!("pollard rho failed to converge on cold curve");
}

pub fn run_panel3_and_4(
    curves: &[ColdCurveSeed],
    targets_per_curve: usize,
    max_d: u32,
    rho_targets_per_curve: usize,
    seed: u64,
) -> Panel3And4Result {
    let t0 = Instant::now();
    let mut rng = Rng64::new(seed ^ 0x3434_95A0);

    let mut gcd_eq_1_count = 0usize;
    let mut k_le_32_count = 0usize;
    let mut min_k = u64::MAX;
    let mut k_over_n_vals = Vec::with_capacity(curves.len());
    let mut xs_n = Vec::with_capacity(curves.len());
    let mut ys_k = Vec::with_capacity(curves.len());
    let mut ys_elem_bits = Vec::with_capacity(curves.len());
    let mut ys_rho_steps = Vec::with_capacity(curves.len());
    let mut ys_rho_ops30 = Vec::with_capacity(curves.len());

    let mut targets_total = 0usize;
    let mut norm_trivial_targets_passed = 0usize;
    let mut norm_trivial_evals_passed = 0usize;
    let mut norm_trivial_evals_total = 0usize;

    let mut all_scores = Vec::with_capacity(curves.len() * targets_per_curve);
    let mut all_lsb = Vec::with_capacity(curves.len() * targets_per_curve);
    let mut all_msb = Vec::with_capacity(curves.len() * targets_per_curve);
    let mut all_mi_x = Vec::with_capacity(curves.len() * targets_per_curve);
    let mut all_mi_y = Vec::with_capacity(curves.len() * targets_per_curve);

    let mut cyclotomic_pairs_total = 0usize;
    let mut cyclotomic_div_hits_total = 0usize;

    let mut rho_targets_total = 0usize;
    let mut rho_solves_verified = 0usize;
    let mut bk_floor_loses_to_rho_count = 0usize;
    let mut gaussian_period_probe_solves = 0usize;
    let mut ratios_18b = Vec::new();
    let mut rows = Vec::with_capacity(curves.len());

    for c in curves {
        let p = c.p;
        let n = c.n;
        let p_pt = PtFp::Aff(c.px, c.py);
        assert!(ec_fp_is_on_curve(p_pt, c.a, c.b, p));
        assert_eq!(ec_fp_mul(n, p_pt, c.a, p), PtFp::Inf);

        // Panel 3A: Exact gcd(N, p-1) and k = ord_N(p)
        let g = gcd_u64(n, p - 1);
        if g == 1 {
            gcd_eq_1_count += 1;
        }
        let ord_p = mult_order_mod_prime(p, n);
        if ord_p <= 32 {
            k_le_32_count += 1;
        }
        if ord_p < min_k {
            min_k = ord_p;
        }
        let k_over_n = (ord_p as f64) / (n as f64);
        k_over_n_vals.push(k_over_n);
        let log2_p_ceil = (64 - (p - 1).leading_zeros()) as u64;
        let elem_bits = ord_p * log2_p_ceil;
        let sqrt_n = (n as f64).sqrt();

        // Panel 3C: Exact Phi_d(p) mod N for d in 1..=max_d
        let mut div_hits = 0usize;
        for d in 1..=max_d {
            cyclotomic_pairs_total += 1;
            if phi_d_mod(d, p, n) == 0 {
                div_hits += 1;
                cyclotomic_div_hits_total += 1;
            }
        }

        // Panel 3B: 1,000 cold targets per curve (norm triviality + Gaussian period/coset leakage)
        let mut curve_norm_ok = 0usize;
        // Precompute norm exponents e_d = 1 + p + ... + p^{d-1} in u128 (safe: p < 2^18 -> p^5 < 2^90 < 2^128)
        let p128 = p as u128;
        let norm_exps: [(u32, u128); 4] = [
            (2, 1 + p128),
            (3, 1 + p128 + p128 * p128),
            (5, 1 + p128 + p128.pow(2) + p128.pow(3) + p128.pow(4)),
            (
                6,
                1 + p128 + p128.pow(2) + p128.pow(3) + p128.pow(4) + p128.pow(5),
            ),
        ];

        for _ in 0..targets_per_curve {
            targets_total += 1;
            let s = rng.gen_range(n - 2) + 2;
            let q_pt = ec_fp_mul(s, p_pt, c.a, p);
            let PtFp::Aff(qx, _) = q_pt else {
                panic!("nonzero multiple hit Inf");
            };
            let mut all_d_ok = true;
            for &(d, exp_d) in &norm_exps {
                norm_trivial_evals_total += 1;
                let norm_val = pow_mod(qx, exp_d, p);
                let xd = pow_mod(qx, d as u128, p);
                if norm_val == xd {
                    norm_trivial_evals_passed += 1;
                } else {
                    all_d_ok = false;
                }
            }
            if all_d_ok {
                curve_norm_ok += 1;
                norm_trivial_targets_passed += 1;
            }

            // Cyclotomic / Gaussian-period coset features of x(Q)
            let leg_p = if legendre(qx, p) == 1 { 1usize } else { 0usize };
            let qr5 = if matches!(qx % 5, 1 | 4) { 1usize } else { 0usize };
            let c7 = match qx % 7 {
                1 | 6 => 0usize,
                2 | 5 => 1usize,
                _ => 2usize,
            };
            let qr13 = if matches!(qx % 13, 1 | 3 | 4 | 9 | 10 | 12) {
                1usize
            } else {
                0usize
            };
            let feat_code = (leg_p << 3) | (qr5 << 2) | (qr13 << 1) | (c7 & 1); // 16 states
            let score = (leg_p as u64) * 8 + (qr5 as u64) * 4 + (qr13 as u64) * 2 + (c7 as u64);
            let lsb = (s & 1) as u8;
            let msb = if s >= n / 2 { 1u8 } else { 0u8 };
            let s_bin = ((s as u128 * 16) / (n as u128)).min(15) as usize;

            all_scores.push(score);
            all_lsb.push(lsb);
            all_msb.push(msb);
            all_mi_x.push(feat_code);
            all_mi_y.push(s_bin);
        }

        // Panel 4: Arm 3 (cold_ec_pollard_rho_w16_neg, 4 targets/curve = 112 solves)
        let mut sum_steps = 0u64;
        let mut sum_ops30 = 0u64;
        let mut curve_rho_ok = 0usize;
        for t_idx in 0..rho_targets_per_curve {
            rho_targets_total += 1;
            let s_bench = rng.gen_range(n - 2) + 2;
            let q_bench = ec_fp_mul(s_bench, p_pt, c.a, p);
            let (k_rec, steps, ops30) = pollard_rho_w16_neg(
                p_pt,
                q_bench,
                c.a,
                p,
                n,
                seed ^ ((c.p << 16) + t_idx as u64 + 1),
            );
            if k_rec == s_bench && ec_fp_mul(k_rec, p_pt, c.a, p) == q_bench {
                curve_rho_ok += 1;
                rho_solves_verified += 1;
            }
            sum_steps += steps;
            sum_ops30 += ops30;
        }
        let mean_steps = (sum_steps as f64) / (rho_targets_per_curve as f64);
        let mean_ops30 = (sum_ops30 as f64) / (rho_targets_per_curve as f64);

        // Panel 4: Arm 4 (cold_ec_bk_torsion_field_element_floor vs rho)
        if (elem_bits as f64) > mean_steps && (elem_bits as f64) > sqrt_n {
            bk_floor_loses_to_rho_count += 1;
        }
        if c.bits == 18 {
            ratios_18b.push((elem_bits as f64) / mean_steps);
        }

        // Panel 4: Arm 5 (cold_ec_gaussian_period_probe)
        // Attempt to solve a fresh cold target by probing cyclotomic-norm / Gaussian-period
        // derived candidate scalars x(Q)^d mod N, norm projections, and small-conductor period hashes
        let s_probe = rng.gen_range(n - 2) + 2;
        let q_probe = ec_fp_mul(s_probe, p_pt, c.a, p);
        let PtFp::Aff(qx_p, qy_p) = q_probe else {
            panic!("probe target inf");
        };
        let mut probe_solved = false;
        let mut candidates = Vec::with_capacity(64);
        for d in 1..=12u64 {
            candidates.push(pow_mod(qx_p, d as u128, p) % n);
            candidates.push(pow_mod(qy_p, d as u128, p) % n);
            candidates.push(phi_d_mod(d as u32, qx_p, n));
        }
        for m in [5u64, 7, 13, 17, 19] {
            let v1 = add_mod(mul_mod(qx_p, qx_p, p), qx_p, p) % n;
            candidates.push(add_mod(v1, m % n, n));
            candidates.push(sub_mod(v1, m % n, n));
        }
        for cand in candidates {
            if cand > 0 && ec_fp_mul(cand, p_pt, c.a, p) == q_probe {
                probe_solved = true;
                break;
            }
        }
        let period_probe_solves = usize::from(probe_solved);
        gaussian_period_probe_solves += period_probe_solves;

        xs_n.push((n as f64).log2());
        ys_k.push((ord_p as f64).log2());
        ys_elem_bits.push((elem_bits as f64).log2());
        ys_rho_steps.push(mean_steps.log2());
        ys_rho_ops30.push(mean_ops30.log2());

        rows.push(ColdCurveRow {
            id: c.id.clone(),
            bits: c.bits,
            p,
            n,
            gcd_n_p_minus_1: g,
            ord_n_p: ord_p,
            k_over_n,
            elem_bits,
            sqrt_n,
            elem_bits_over_sqrt_n: (elem_bits as f64) / sqrt_n,
            cyclotomic_div_hits: div_hits,
            norm_trivial_passed: curve_norm_ok,
            rho_mean_steps: mean_steps,
            rho_mean_ops30: mean_ops30,
            rho_solves_verified: curve_rho_ok,
            period_probe_solves,
        });
    }

    k_over_n_vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let median_k_over_n = 0.5
        * (k_over_n_vals[k_over_n_vals.len() / 2 - 1] + k_over_n_vals[k_over_n_vals.len() / 2]);

    let ols_k_vs_n = ols_log2(&xs_n, &ys_k);
    let ols_elem_bits_vs_n = ols_log2(&xs_n, &ys_elem_bits);
    let ols_rho_steps = ols_log2(&xs_n, &ys_rho_steps);
    let ols_rho_ops30 = ols_log2(&xs_n, &ys_rho_ops30);

    let auc_lsb = compute_auc(&all_scores, &all_lsb);
    let auc_msb = compute_auc(&all_scores, &all_msb);
    let mi_bc_bits = compute_mi_bc(&all_mi_x, &all_mi_y, 16, 16);

    ratios_18b.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let bk_floor_ratio_18b_elem_bits_vs_rho_steps = if ratios_18b.is_empty() {
        0.0
    } else {
        ratios_18b.iter().sum::<f64>() / (ratios_18b.len() as f64)
    };

    Panel3And4Result {
        num_curves: curves.len(),
        gcd_eq_1_count,
        k_le_32_count,
        min_k,
        median_k_over_n,
        ols_k_vs_n,
        ols_elem_bits_vs_n,
        targets_total,
        norm_trivial_targets_passed,
        norm_trivial_evals_passed,
        norm_trivial_evals_total,
        auc_lsb,
        auc_msb,
        mi_bc_bits,
        cyclotomic_pairs_total,
        cyclotomic_div_hits_total,
        rho_targets_total,
        rho_solves_verified,
        ols_rho_steps,
        ols_rho_ops30,
        bk_floor_loses_to_rho_count,
        bk_floor_ratio_18b_elem_bits_vs_rho_steps,
        gaussian_period_probe_solves,
        rows,
        elapsed_ms: t0.elapsed().as_millis() as u64,
    }
}
