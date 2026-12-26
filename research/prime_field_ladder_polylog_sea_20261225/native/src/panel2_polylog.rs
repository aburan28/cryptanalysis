#![forbid(unsafe_code)]

//! Panel 2 (IDEA-119): Elliptic Bloch-Wigner / Steinberg K_2(F_p(E)) tame-symbol
//! Weil-reciprocity conservation, finite-field polylogarithms (£_1, £_2), cross-ratio
//! trajectory audit, and F_p^* smooth-factor index-calculus positive control.

use crate::curves::{generate_prime_order_curves, Point, WeierstrassCurve};
use crate::field::{
    is_prime, legendre, mod_add, mod_inv, mod_mul, mod_neg, mod_pow, mod_sub, next_prime, Rng,
};
use crate::stats::{mi_with_permutation_null, MiPermResult};

/// 3-point collinear principal divisor f(x, y) = y - lam*x - mu,
/// div(f) = (P1) + (P2) + (P3) - 3(O), leading coeff +1 at O in uniformizer t = x/y.
#[derive(Clone, Debug)]
pub struct LineDivisor {
    pub lam: u64,
    pub mu: u64,
    pub pts: [Point; 3],
}

impl LineDivisor {
    pub fn from_two_points(curve: &WeierstrassCurve, p1: Point, p2: Point) -> Option<Self> {
        let p = curve.p;
        let (Point::Affine(x1, y1), Point::Affine(x2, y2)) = (p1, p2) else {
            return None;
        };
        if x1 == x2 {
            return None;
        }
        let lam = mod_mul(mod_sub(y2, y1, p), mod_inv(mod_sub(x2, x1, p), p)?, p);
        let mu = mod_sub(y1, mod_mul(lam, x1, p), p);
        let sum = curve.add(p1, p2);
        let p3 = curve.neg(sum);
        let Point::Affine(x3, y3) = p3 else {
            return None;
        };
        if x3 == x1 || x3 == x2 {
            return None;
        }
        debug_assert_eq!(mod_sub(y3, mod_add(mod_mul(lam, x3, p), mu, p), p), 0);
        Some(Self {
            lam,
            mu,
            pts: [p1, p2, p3],
        })
    }

    pub fn eval(&self, pt: Point, p: u64) -> u64 {
        let Point::Affine(x, y) = pt else {
            panic!("evaluate line only at affine point");
        };
        mod_sub(y, mod_add(mod_mul(self.lam, x, p), self.mu, p), p)
    }
}

/// 4-point parabolic conic principal divisor g(x, y) = y - (c2*x^2 + c1*x + c0), c2 != 0,
/// div(g) = (P1) + (P2) + (P3) + (P4) - 4(O), leading coeff -c2 at O in t = x/y.
#[derive(Clone, Debug)]
pub struct ConicDivisor {
    pub c2: u64,
    pub c1: u64,
    pub c0: u64,
    pub pts: [Point; 4],
}

impl ConicDivisor {
    pub fn from_three_points(
        curve: &WeierstrassCurve,
        p1: Point,
        p2: Point,
        p3: Point,
    ) -> Option<Self> {
        let p = curve.p;
        let (Point::Affine(x1, y1), Point::Affine(x2, y2), Point::Affine(x3, y3)) = (p1, p2, p3)
        else {
            return None;
        };
        if x1 == x2 || x1 == x3 || x2 == x3 {
            return None;
        }
        // Lagrange interpolation of unique quadratic q(x) = c2*x^2 + c1*x + c0
        let d1 = mod_mul(mod_sub(x1, x2, p), mod_sub(x1, x3, p), p);
        let d2 = mod_mul(mod_sub(x2, x1, p), mod_sub(x2, x3, p), p);
        let d3 = mod_mul(mod_sub(x3, x1, p), mod_sub(x3, x2, p), p);
        let l1 = mod_mul(y1, mod_inv(d1, p)?, p);
        let l2 = mod_mul(y2, mod_inv(d2, p)?, p);
        let l3 = mod_mul(y3, mod_inv(d3, p)?, p);

        let c2 = mod_add(mod_add(l1, l2, p), l3, p);
        if c2 == 0 {
            return None;
        }
        let c1 = mod_neg(
            mod_add(
                mod_add(
                    mod_mul(l1, mod_add(x2, x3, p), p),
                    mod_mul(l2, mod_add(x1, x3, p), p),
                    p,
                ),
                mod_mul(l3, mod_add(x1, x2, p), p),
                p,
            ),
            p,
        );
        let c0 = mod_add(
            mod_add(
                mod_mul(l1, mod_mul(x2, x3, p), p),
                mod_mul(l2, mod_mul(x1, x3, p), p),
                p,
            ),
            mod_mul(l3, mod_mul(x1, x2, p), p),
            p,
        );

        let sum = curve.add(curve.add(p1, p2), p3);
        let p4 = curve.neg(sum);
        let Point::Affine(x4, y4) = p4 else {
            return None;
        };
        if x4 == x1 || x4 == x2 || x4 == x3 {
            return None;
        }
        let q_x4 = mod_add(
            mod_add(mod_mul(c2, mod_mul(x4, x4, p), p), mod_mul(c1, x4, p), p),
            c0,
            p,
        );
        if q_x4 != y4 {
            return None;
        }
        Some(Self {
            c2,
            c1,
            c0,
            pts: [p1, p2, p3, p4],
        })
    }

    pub fn eval(&self, pt: Point, p: u64) -> u64 {
        let Point::Affine(x, y) = pt else {
            panic!("evaluate conic only at affine point");
        };
        let q = mod_add(
            mod_add(
                mod_mul(self.c2, mod_mul(x, x, p), p),
                mod_mul(self.c1, x, p),
                p,
            ),
            self.c0,
            p,
        );
        mod_sub(y, q, p)
    }
}

/// Exact Weil reciprocity product prod_{P in E} d_P(L1, L2) for disjoint-support lines.
/// Returns Some(prod) where prod MUST equal 1 mod p.
pub fn weil_reciprocity_line_line(l1: &LineDivisor, l2: &LineDivisor, p: u64) -> Option<u64> {
    let mut num = 1u64;
    for &q in &l2.pts {
        let v = l1.eval(q, p);
        if v == 0 {
            return None;
        }
        num = mod_mul(num, v, p);
    }
    let mut den = 1u64;
    for &pt in &l1.pts {
        let v = l2.eval(pt, p);
        if v == 0 {
            return None;
        }
        den = mod_mul(den, v, p);
    }
    // d_O(L1, L2) = (-1)^{(-3)*(-3)} * 1 = -1
    let d_inf = mod_neg(1, p);
    Some(mod_mul(d_inf, mod_mul(num, mod_inv(den, p)?, p), p))
}

/// Exact Weil reciprocity product prod_{P in E} d_P(L, C) for disjoint-support line & conic.
/// Returns Some(prod) where prod MUST equal 1 mod p.
pub fn weil_reciprocity_line_conic(l: &LineDivisor, c: &ConicDivisor, p: u64) -> Option<u64> {
    let mut num = 1u64;
    for &q in &c.pts {
        let v = l.eval(q, p);
        if v == 0 {
            return None;
        }
        num = mod_mul(num, v, p);
    }
    let mut den = 1u64;
    for &pt in &l.pts {
        let v = c.eval(pt, p);
        if v == 0 {
            return None;
        }
        den = mod_mul(den, v, p);
    }
    // d_O(L, C) = (-1)^{(-3)*(-4)} * 1^{-4} / (-c2)^{-3} = -c2^3
    let c2_3 = mod_mul(mod_mul(c.c2, c.c2, p), c.c2, p);
    let d_inf = mod_neg(c2_3, p);
    Some(mod_mul(d_inf, mod_mul(num, mod_inv(den, p)?, p), p))
}

/// Exact Weil reciprocity product prod_{P in E} d_P(C1, C2) for disjoint-support conics.
/// Returns Some(prod) where prod MUST equal 1 mod p.
pub fn weil_reciprocity_conic_conic(c1: &ConicDivisor, c2: &ConicDivisor, p: u64) -> Option<u64> {
    let mut num = 1u64;
    for &q in &c2.pts {
        let v = c1.eval(q, p);
        if v == 0 {
            return None;
        }
        num = mod_mul(num, v, p);
    }
    let mut den = 1u64;
    for &pt in &c1.pts {
        let v = c2.eval(pt, p);
        if v == 0 {
            return None;
        }
        den = mod_mul(den, v, p);
    }
    // d_O(C1, C2) = (-1)^{(-4)*(-4)} * (-c1.c2)^{-4} / (-c2.c2)^{-4} = (c2.c2 / c1.c2)^4
    let ratio = mod_mul(c2.c2, mod_inv(c1.c2, p)?, p);
    let d_inf = mod_pow(ratio, 4, p);
    Some(mod_mul(d_inf, mod_mul(num, mod_inv(den, p)?, p), p))
}

/// Precompute modular inverses inv[n] = n^{-1} mod p for n = 0..p in O(p) time.
pub fn precompute_inverses(p: u64) -> Vec<u64> {
    let pu = p as usize;
    let mut inv = vec![0u64; pu];
    if pu > 1 {
        inv[1] = 1;
        for i in 2..pu {
            let q = p / (i as u64);
            let r = (p % (i as u64)) as usize;
            inv[i] = mod_neg(mod_mul(q, inv[r], p), p);
        }
    }
    inv
}

/// Finite-field Kontsevich-Cathelineau 1-polylog £_1(t) = sum_{n=1}^{p-1} t^n / n mod p.
pub fn fp_polylog_1(t: u64, p: u64, inv: &[u64]) -> u64 {
    let tt = t % p;
    let mut pow_t = tt;
    let mut sum = 0u64;
    for &inv_n in inv.iter().skip(1) {
        sum = mod_add(sum, mod_mul(pow_t, inv_n, p), p);
        pow_t = mod_mul(pow_t, tt, p);
    }
    sum
}

/// Finite-field dilogarithm £_2(t) = sum_{n=1}^{p-1} t^n / n^2 mod p.
pub fn fp_polylog_2(t: u64, p: u64, inv2: &[u64]) -> u64 {
    let tt = t % p;
    let mut pow_t = tt;
    let mut sum = 0u64;
    for &inv_n2 in inv2.iter().skip(1) {
        sum = mod_add(sum, mod_mul(pow_t, inv_n2, p), p);
        pow_t = mod_mul(pow_t, tt, p);
    }
    sum
}

/// Exact Cathelineau 4-term identity:
/// £_1(x) - £_1(y) + x*£_1(y/x) + (1 - x)*£_1((1 - y)/(1 - x)) == 0 mod p.
pub fn cathelineau_4term_residual(x: u64, y: u64, p: u64, inv: &[u64]) -> Option<u64> {
    if x == 0 || x == 1 || y == 0 || y == 1 || x == y {
        return None;
    }
    let y_over_x = mod_mul(y, mod_inv(x, p)?, p);
    let one_m_x = mod_sub(1, x, p);
    let one_m_y = mod_sub(1, y, p);
    let ratio = mod_mul(one_m_y, mod_inv(one_m_x, p)?, p);
    let t1 = fp_polylog_1(x, p, inv);
    let t2 = fp_polylog_1(y, p, inv);
    let t3 = mod_mul(x, fp_polylog_1(y_over_x, p, inv), p);
    let t4 = mod_mul(one_m_x, fp_polylog_1(ratio, p, inv), p);
    Some(mod_add(mod_add(mod_sub(t1, t2, p), t3, p), t4, p))
}

/// Cross-ratio of 4 distinct x-coordinates: (x0 - x2)(x1 - x3) / ((x0 - x3)(x1 - x2)).
pub fn cross_ratio(x0: u64, x1: u64, x2: u64, x3: u64, p: u64) -> Option<u64> {
    let num = mod_mul(mod_sub(x0, x2, p), mod_sub(x1, x3, p), p);
    let den = mod_mul(mod_sub(x0, x3, p), mod_sub(x1, x2, p), p);
    Some(mod_mul(num, mod_inv(den, p)?, p))
}

/// 5-term Bloch cross-ratio sum in F_p dilogarithm £_2:
/// £_2(x) - £_2(y) + £_2(y/x) - £_2((1 - x^{-1})/(1 - y^{-1})) + £_2((1 - x)/(1 - y)).
pub fn bloch_5term_sum(x: u64, y: u64, p: u64, inv2: &[u64]) -> Option<u64> {
    if x == 0 || x == 1 || y == 0 || y == 1 || x == y {
        return None;
    }
    let y_over_x = mod_mul(y, mod_inv(x, p)?, p);
    let r4_num = mod_sub(1, mod_inv(x, p)?, p);
    let r4_den = mod_sub(1, mod_inv(y, p)?, p);
    let r4 = mod_mul(r4_num, mod_inv(r4_den, p)?, p);
    let r5 = mod_mul(mod_sub(1, x, p), mod_inv(mod_sub(1, y, p), p)?, p);
    let s1 = fp_polylog_2(x, p, inv2);
    let s2 = fp_polylog_2(y, p, inv2);
    let s3 = fp_polylog_2(y_over_x, p, inv2);
    let s4 = fp_polylog_2(r4, p, inv2);
    let s5 = fp_polylog_2(r5, p, inv2);
    Some(mod_add(
        mod_sub(mod_add(mod_sub(s1, s2, p), s3, p), s4, p),
        s5,
        p,
    ))
}

/// Positive control: smooth-factor index calculus over F_p^* for safe primes p = 2*q + 1.
#[derive(Clone, Debug)]
pub struct FpStarControlResult {
    pub primes: Vec<u64>,
    pub total_targets: usize,
    pub total_recovered: usize,
    pub legendre_mi: MiPermResult,
}

fn find_safe_prime(bits: u32, rng: &mut Rng) -> u64 {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = 1u64 << bits;
    let mut cand = next_prime(lo + rng.gen_range((hi - lo) / 2));
    loop {
        if cand >= hi {
            cand = next_prime(lo);
        }
        if (cand - 1).is_multiple_of(2) && is_prime((cand - 1) / 2) {
            return cand;
        }
        cand = next_prime(cand + 2);
    }
}

fn primitive_root_safe_prime(p: u64) -> u64 {
    let q = (p - 1) / 2;
    for g in 2..p {
        if mod_pow(g, 2, p) != 1 && mod_pow(g, q, p) != 1 {
            return g;
        }
    }
    unreachable!("safe prime always has primitive root")
}

fn smooth_factor(mut x: u64, fb: &[u64]) -> Option<Vec<u64>> {
    if x == 0 {
        return None;
    }
    let mut exps = vec![0u64; fb.len()];
    for (i, &pr) in fb.iter().enumerate() {
        while x.is_multiple_of(pr) {
            x /= pr;
            exps[i] += 1;
        }
    }
    if x == 1 {
        Some(exps)
    } else {
        None
    }
}

/// Solve linear system A * sol = rhs over prime field F_q via exact Gaussian elimination.
fn solve_linear_mod_q(mut rows: Vec<Vec<u64>>, mut rhs: Vec<u64>, n_cols: usize, q: u64) -> Option<Vec<u64>> {
    let m = rows.len();
    let mut pivot_row = 0usize;
    let mut pivot_cols = Vec::new();
    for col in 0..n_cols {
        let mut found = None;
        for (r, row) in rows.iter().enumerate().take(m).skip(pivot_row) {
            if !row[col].is_multiple_of(q) {
                found = Some(r);
                break;
            }
        }
        let r_idx = found?;
        rows.swap(pivot_row, r_idx);
        rhs.swap(pivot_row, r_idx);
        let inv_piv = mod_inv(rows[pivot_row][col], q)?;
        for val in rows[pivot_row].iter_mut().take(n_cols).skip(col) {
            *val = mod_mul(*val, inv_piv, q);
        }
        rhs[pivot_row] = mod_mul(rhs[pivot_row], inv_piv, q);

        let piv_row_copy = rows[pivot_row].clone();
        let piv_rhs = rhs[pivot_row];
        for r in 0..m {
            if r == pivot_row {
                continue;
            }
            let factor = rows[r][col];
            if factor == 0 {
                continue;
            }
            for (val, &pv) in rows[r]
                .iter_mut()
                .zip(piv_row_copy.iter())
                .take(n_cols)
                .skip(col)
            {
                let sub = mod_mul(factor, pv, q);
                *val = mod_sub(*val, sub, q);
            }
            let sub_rhs = mod_mul(factor, piv_rhs, q);
            rhs[r] = mod_sub(rhs[r], sub_rhs, q);
        }
        pivot_cols.push(col);
        pivot_row += 1;
        if pivot_row == n_cols {
            break;
        }
    }
    if pivot_cols.len() != n_cols {
        return None;
    }
    Some(rhs[..n_cols].to_vec())
}

pub fn run_fp_star_control(
    fp_star_bits: &[u32],
    targets_per_prime: usize,
    seed: u64,
    perm_trials: usize,
) -> FpStarControlResult {
    let mut rng = Rng::new(seed);
    let mut primes = Vec::new();
    let mut total_targets = 0usize;
    let mut total_recovered = 0usize;
    let mut leg_xs = Vec::new();
    let mut parity_ys = Vec::new();

    for &bits in fp_star_bits {
        let p = find_safe_prime(bits, &mut rng);
        primes.push(p);
        let q = (p - 1) / 2;
        let g = primitive_root_safe_prime(p);
        let fb_bound = match bits {
            0..=12 => 23u64,
            13..=14 => 37u64,
            _ => 53u64,
        };
        let fb: Vec<u64> = (2..=fb_bound).filter(|&x| is_prime(x)).collect();
        let nf = fb.len();

        // Collect smooth relations g^a mod p = prod p_i^{e_i}
        let mut mat_rows = Vec::new();
        let mut rhs = Vec::new();
        let mut logs_q: Option<Vec<u64>> = None;
        for attempt in 0..200_000u64 {
            let a = 1 + rng.gen_range(p - 2);
            let val = mod_pow(g, a, p);
            if let Some(exps) = smooth_factor(val, &fb) {
                mat_rows.push(exps.into_iter().map(|e| e % q).collect());
                rhs.push(a % q);
                if mat_rows.len() >= nf + 6 && (mat_rows.len() - nf).is_multiple_of(4) {
                    if let Some(sol) = solve_linear_mod_q(mat_rows.clone(), rhs.clone(), nf, q) {
                        logs_q = Some(sol);
                        break;
                    }
                }
            }
            if attempt == 199_999 {
                panic!("failed to collect full-rank smooth relation matrix for p={}", p);
            }
        }
        let logs_q = logs_q.expect("smooth logs solved");

        // Recover exact discrete logs for random targets
        for _ in 0..targets_per_prime {
            let k_true = 1 + rng.gen_range(p - 2);
            let h = mod_pow(g, k_true, p);
            total_targets += 1;

            let leg_bucket = if legendre(h, p) == 1 { 0usize } else { 1usize };
            leg_xs.push(leg_bucket);
            parity_ys.push((k_true % 2) as usize);

            // Individual logarithm stage: find s such that h * g^s mod p is FB-smooth
            let mut k_rec = None;
            for _ in 0..100_000u64 {
                let s = rng.gen_range(p - 1);
                let shifted = mod_mul(h, mod_pow(g, s, p), p);
                if let Some(exps) = smooth_factor(shifted, &fb) {
                    let mut sum_q = 0u64;
                    for (e, &l_i) in exps.iter().zip(logs_q.iter()) {
                        sum_q = mod_add(sum_q, mod_mul(e % q, l_i, q), q);
                    }
                    let k_mod_q = mod_sub(sum_q, s % q, q);
                    let k_mod_2 = if legendre(h, p) == 1 { 0u64 } else { 1u64 };
                    // CRT combine k_mod_q (mod q) and k_mod_2 (mod 2)
                    let cand = if k_mod_q % 2 == k_mod_2 {
                        k_mod_q
                    } else {
                        k_mod_q + q
                    };
                    if mod_pow(g, cand, p) == h {
                        k_rec = Some(cand);
                        break;
                    }
                }
            }
            if k_rec == Some(k_true) {
                total_recovered += 1;
            }
        }
    }

    let legendre_mi = mi_with_permutation_null(&leg_xs, 2, &parity_ys, 2, perm_trials, seed ^ 0x1111);
    FpStarControlResult {
        primes,
        total_targets,
        total_recovered,
        legendre_mi,
    }
}

#[derive(Clone, Debug)]
pub struct PolylogStatEntry {
    pub stat_name: String,
    pub target_name: String,
    pub res: MiPermResult,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub n_curves: usize,
    pub reciprocity_total: usize,
    pub reciprocity_passed: usize,
    pub cathelineau_total: usize,
    pub cathelineau_passed: usize,
    pub total_samples: usize,
    pub dilog_samples: usize,
    pub stats: Vec<PolylogStatEntry>,
    pub max_mi_bits: f64,
    pub max_abs_z: f64,
    pub fp_star_control: FpStarControlResult,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    curve_bits: &[u32],
    curves_per_bit: usize,
    curve_seed_base: u64,
    reciprocity_pairs_per_curve: usize,
    cathelineau_checks_per_curve: usize,
    samples_per_curve: usize,
    dilog_max_bits: u32,
    perm_trials: usize,
    perm_seed: u64,
    fp_star_bits: &[u32],
    fp_star_targets_per_prime: usize,
    fp_star_seed: u64,
) -> Panel2Report {
    let mut curves: Vec<(u32, WeierstrassCurve, u64, Point)> = Vec::new();
    for (bi, &bits) in curve_bits.iter().enumerate() {
        let found = generate_prime_order_curves(bits, curves_per_bit, curve_seed_base + bi as u64 * 100);
        for (c, n, g) in found {
            curves.push((bits, c, n, g));
        }
    }

    let mut reciprocity_total = 0usize;
    let mut reciprocity_passed = 0usize;
    let mut cathelineau_total = 0usize;
    let mut cathelineau_passed = 0usize;

    // Pooled feature vectors across all curves
    let mut steinberg_leg = Vec::new();
    let mut steinberg_mod8 = Vec::new();
    let mut cr_leg = Vec::new();
    let mut cr_mod8 = Vec::new();
    let mut y_k2 = Vec::new();
    let mut y_k3 = Vec::new();
    let mut y_k5 = Vec::new();
    let mut y_kmsb = Vec::new();

    // Dilogarithm & 5-term Bloch features (curves with bits <= dilog_max_bits)
    let mut dilog_leg = Vec::new();
    let mut bloch5_leg = Vec::new();
    let mut dy_k2 = Vec::new();
    let mut dy_k3 = Vec::new();
    let mut dy_k5 = Vec::new();
    let mut dy_kmsb = Vec::new();

    let mut rng = Rng::new(curve_seed_base ^ 0xBEEF_1190);

    for &(bits, curve, n, g) in &curves {
        let p = curve.p;
        // 1. Exact Weil-reciprocity conservation checks across line-line, line-conic, conic-conic
        let mut checked = 0usize;
        let mut guard = 0usize;
        while checked < reciprocity_pairs_per_curve && guard < reciprocity_pairs_per_curve * 20 {
            guard += 1;
            let mode = checked % 3;
            let res = match mode {
                0 => {
                    let a1 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let a2 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let b1 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let b2 = curve.mul(1 + rng.gen_range(n - 1), g);
                    if let (Some(l1), Some(l2)) = (
                        LineDivisor::from_two_points(&curve, a1, a2),
                        LineDivisor::from_two_points(&curve, b1, b2),
                    ) {
                        weil_reciprocity_line_line(&l1, &l2, p)
                    } else {
                        None
                    }
                }
                1 => {
                    let a1 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let a2 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let c1 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let c2 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let c3 = curve.mul(1 + rng.gen_range(n - 1), g);
                    if let (Some(l), Some(c)) = (
                        LineDivisor::from_two_points(&curve, a1, a2),
                        ConicDivisor::from_three_points(&curve, c1, c2, c3),
                    ) {
                        weil_reciprocity_line_conic(&l, &c, p)
                    } else {
                        None
                    }
                }
                _ => {
                    let a1 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let a2 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let a3 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let b1 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let b2 = curve.mul(1 + rng.gen_range(n - 1), g);
                    let b3 = curve.mul(1 + rng.gen_range(n - 1), g);
                    if let (Some(c1), Some(c2)) = (
                        ConicDivisor::from_three_points(&curve, a1, a2, a3),
                        ConicDivisor::from_three_points(&curve, b1, b2, b3),
                    ) {
                        weil_reciprocity_conic_conic(&c1, &c2, p)
                    } else {
                        None
                    }
                }
            };
            if let Some(prod) = res {
                reciprocity_total += 1;
                if prod == 1 {
                    reciprocity_passed += 1;
                }
                checked += 1;
            }
        }

        // 2. Precompute inverses for exact Cathelineau 4-term identity & F_p dilogarithm
        let inv = if bits <= dilog_max_bits {
            Some(precompute_inverses(p))
        } else {
            None
        };
        let inv2: Option<Vec<u64>> = inv
            .as_ref()
            .map(|tbl| tbl.iter().map(|&v| mod_mul(v, v, p)).collect());

        // Cathelineau 4-term exact identity check (on all 12..14b curves, plus quick check on 16b if small enough)
        if let Some(ref inv_tbl) = inv {
            let mut c_done = 0usize;
            while c_done < cathelineau_checks_per_curve {
                let x = 2 + rng.gen_range(p - 3);
                let y = 2 + rng.gen_range(p - 3);
                if x == y {
                    continue;
                }
                if let Some(rem) = cathelineau_4term_residual(x, y, p, inv_tbl) {
                    cathelineau_total += 1;
                    if rem == 0 {
                        cathelineau_passed += 1;
                    }
                    c_done += 1;
                }
            }
        } else {
            // Compute exact Cathelineau check via direct mod_pow on 16b/18b only for 32 checks?
            // Even faster: precompute inv in ~1ms for 16b and ~3ms for 18b!
            let inv_tmp = precompute_inverses(p);
            let mut c_done = 0usize;
            while c_done < cathelineau_checks_per_curve {
                let x = 2 + rng.gen_range(p - 3);
                let y = 2 + rng.gen_range(p - 3);
                if x == y {
                    continue;
                }
                if let Some(rem) = cathelineau_4term_residual(x, y, p, &inv_tmp) {
                    cathelineau_total += 1;
                    if rem == 0 {
                        cathelineau_passed += 1;
                    }
                    c_done += 1;
                }
            }
        }

        // 3. Trajectory samples P, [2]P, [3]P, Q = [k]P
        let p1 = g;
        let p2 = curve.add(g, g);
        let p3 = curve.add(p2, g);
        let p4 = curve.add(p3, g);
        let (Point::Affine(x1, _), Point::Affine(x2, _), Point::Affine(x3, _)) = (p1, p2, p3)
        else {
            continue;
        };
        let fixed_line = LineDivisor::from_two_points(&curve, p1, p2).expect("P, 2P valid line");

        let mut collected = 0usize;
        while collected < samples_per_curve {
            let k = 5 + rng.gen_range(n - 10);
            let q = curve.mul(k, g);
            let qp = curve.add(q, p1);
            let (Point::Affine(xq, _), Point::Affine(xqp, _)) = (q, qp) else {
                continue;
            };
            // Cross-ratio r = cr(x(P), x(2P), x(3P), x(Q)) and r' = cr(x(P), x(2P), x(3P), x(Q+P))
            let Some(r) = cross_ratio(x1, x2, x3, xq, p) else {
                continue;
            };
            let Some(rp) = cross_ratio(x1, x2, x3, xqp, p) else {
                continue;
            };
            if r <= 1 || rp <= 1 || r == rp {
                continue;
            }
            // Conic through P3, P4, Q -> Steinberg evaluation f_fixed(div_0(C_Q))
            let Some(conic_q) = ConicDivisor::from_three_points(&curve, p3, p4, q) else {
                continue;
            };
            let mut f_at_c = 1u64;
            let mut valid = true;
            for &pt in &conic_q.pts {
                let v = fixed_line.eval(pt, p);
                if v == 0 {
                    valid = false;
                    break;
                }
                f_at_c = mod_mul(f_at_c, v, p);
            }
            if !valid {
                continue;
            }
            let st_reg = mod_mul(f_at_c, mod_neg(mod_pow(conic_q.c2, 3, p), p), p);

            steinberg_leg.push(if legendre(st_reg, p) == 1 { 0 } else { 1 });
            steinberg_mod8.push((st_reg % 8) as usize);
            cr_leg.push(if legendre(r, p) == 1 { 0 } else { 1 });
            cr_mod8.push((r % 8) as usize);

            let t_k2 = (k % 2) as usize;
            let t_k3 = (k % 3) as usize;
            let t_k5 = (k % 5) as usize;
            let t_kmsb = if k >= n / 2 { 1 } else { 0 };
            y_k2.push(t_k2);
            y_k3.push(t_k3);
            y_k5.push(t_k5);
            y_kmsb.push(t_kmsb);

            if let Some(ref inv2_tbl) = inv2 {
                let d2 = fp_polylog_2(r, p, inv2_tbl);
                if let Some(b5) = bloch_5term_sum(r, rp, p, inv2_tbl) {
                    dilog_leg.push(if legendre(d2, p) == 1 { 0 } else { 1 });
                    bloch5_leg.push(if legendre(b5, p) == 1 { 0 } else { 1 });
                    dy_k2.push(t_k2);
                    dy_k3.push(t_k3);
                    dy_k5.push(t_k5);
                    dy_kmsb.push(t_kmsb);
                }
            }

            collected += 1;
        }
    }

    let mut stats = Vec::new();
    let targets_all: [(&str, &[usize], usize); 4] = [
        ("k_mod_2", &y_k2, 2),
        ("k_mod_3", &y_k3, 3),
        ("k_mod_5", &y_k5, 5),
        ("k_msb", &y_kmsb, 2),
    ];
    let features_all: [(&str, &[usize], usize); 4] = [
        ("steinberg_leg", &steinberg_leg, 2),
        ("steinberg_mod8", &steinberg_mod8, 8),
        ("cross_ratio_leg", &cr_leg, 2),
        ("cross_ratio_mod8", &cr_mod8, 8),
    ];
    let mut seed_ctr = perm_seed;
    for &(fname, fvec, fnx) in &features_all {
        for &(tname, tvec, tny) in &targets_all {
            seed_ctr += 1;
            let res = mi_with_permutation_null(fvec, fnx, tvec, tny, perm_trials, seed_ctr);
            stats.push(PolylogStatEntry {
                stat_name: fname.to_string(),
                target_name: tname.to_string(),
                res,
            });
        }
    }

    let targets_dilog: [(&str, &[usize], usize); 4] = [
        ("k_mod_2", &dy_k2, 2),
        ("k_mod_3", &dy_k3, 3),
        ("k_mod_5", &dy_k5, 5),
        ("k_msb", &dy_kmsb, 2),
    ];
    let features_dilog: [(&str, &[usize], usize); 2] = [
        ("fp_dilog_leg", &dilog_leg, 2),
        ("bloch_5term_leg", &bloch5_leg, 2),
    ];
    for &(fname, fvec, fnx) in &features_dilog {
        for &(tname, tvec, tny) in &targets_dilog {
            seed_ctr += 1;
            let res = mi_with_permutation_null(fvec, fnx, tvec, tny, perm_trials, seed_ctr);
            stats.push(PolylogStatEntry {
                stat_name: fname.to_string(),
                target_name: tname.to_string(),
                res,
            });
        }
    }

    let max_mi_bits = stats
        .iter()
        .map(|s| s.res.mi_bits)
        .fold(0.0f64, f64::max);
    let max_abs_z = stats
        .iter()
        .map(|s| s.res.z_score.abs())
        .fold(0.0f64, f64::max);

    let fp_star_control = run_fp_star_control(
        fp_star_bits,
        fp_star_targets_per_prime,
        fp_star_seed,
        perm_trials,
    );

    Panel2Report {
        n_curves: curves.len(),
        reciprocity_total,
        reciprocity_passed,
        cathelineau_total,
        cathelineau_passed,
        total_samples: steinberg_leg.len(),
        dilog_samples: dilog_leg.len(),
        stats,
        max_mi_bits,
        max_abs_z,
        fp_star_control,
    }
}
