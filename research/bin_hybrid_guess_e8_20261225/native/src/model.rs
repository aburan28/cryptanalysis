//! Exact `ECC2K-130` (`n = 131`, `rho = 2^60.81`) hybrid guess-and-determine cost model
//! (matching `crypto/examples/dreg_hybrid.rs`), Macaulay column counts `C(N, <= D)`,
//! exact analytical semi-regular Boolean Hilbert series `d_reg`, and prime-field non-transfer.

pub const N_FIELD_ECC2K130: usize = 131;
pub const RHO_LOG2_ECC2K130: f64 = 60.81;

/// Exact integer binomial coefficient `C(n, k)` for `n <= 500, k <= 6`.
pub fn binom_u128(n: u64, k: u64) -> u128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut num = 1u128;
    for i in 0..k {
        num = num * u128::from(n - i) / u128::from(i + 1);
    }
    num
}

/// Exact Boolean Macaulay column count `M(N, D) = sum_{j=0..=D} C(N, j)`.
pub fn macaulay_cols(n_vars: u64, d: u32) -> u128 {
    let mut total = 0u128;
    for j in 0..=u64::from(d) {
        if j > n_vars {
            break;
        }
        total += binom_u128(n_vars, j);
    }
    total
}

/// `log2(sum_{j=0..=d} C(n_vars, j))` in f64 (matching `dreg_hybrid.rs::log2_monomials`).
pub fn log2_monomials(n_vars: f64, d: u32) -> f64 {
    let mut total = 0.0f64;
    let mut binom = 1.0f64;
    for i in 0..=d {
        let fi = f64::from(i);
        if fi > n_vars {
            break;
        }
        total += binom;
        binom = binom * (n_vars - fi) / (fi + 1.0);
    }
    total.log2()
}

fn log2_add(a: f64, b: f64) -> f64 {
    a.max(b) + (1.0 + (-(a - b).abs()).exp2()).log2()
}

fn factorial_f64(m: usize) -> f64 {
    (1..=m).map(|k| k as f64).product()
}

/// Exact `ECC2K-130` total log2 cost (`dreg_hybrid.rs::total`) with oracle
/// `2^k * C(N - k, <= D)^w` per decomposition target, `N = (m - 2)*131 + m*l`.
pub fn ecc2k130_total_log2(m: usize, l: usize, degree: u32, w: f64, k: usize) -> f64 {
    let n = N_FIELD_ECC2K130;
    let unknowns = (m - 2) * n + m * l;
    let per_relation = (factorial_f64(m).log2() + n as f64 - (m * l) as f64).max(0.0);
    let targets = l as f64 + per_relation;
    let oracle = k as f64 + w * log2_monomials(unknowns.saturating_sub(k) as f64, degree);
    let algebra = (m as f64).log2() + (2 * l) as f64;
    log2_add(targets + oracle, algebra)
}

#[derive(Clone, Debug)]
pub struct ModelRow {
    pub m: usize,
    pub scenario: String,
    pub kappa: Option<usize>,
    pub w: f64,
    pub best_l: usize,
    pub k_at_best_l: usize,
    pub total_log2: f64,
    pub vs_rho_bits: f64,
}

fn best_over_l(
    m: usize,
    degree: u32,
    w: f64,
    kfun: &dyn Fn(usize) -> usize,
) -> (usize, usize, f64) {
    (4..=70)
        .map(|l| {
            let k = kfun(l);
            (l, k, ecc2k130_total_log2(m, l, degree, w, k))
        })
        .min_by(|a, b| a.2.total_cmp(&b.2))
        .expect("non-empty range")
}

/// Compute the full `ECC2K-130` (`m in {3, 4}`, `w in {1, 2}`) cost table,
/// including empirical linear slope `k(l) = round(slope * max(0, l - 6))`.
pub fn compute_ecc2k130_table(empirical_slope: f64) -> Vec<ModelRow> {
    let mut rows = Vec::new();
    for m in [3usize, 4] {
        for w in [1.0f64, 2.0] {
            for (name, deg) in [
                ("degree_4_k0_floor_contradicted", 4u32),
                ("degree_5_k0_baseline", 5u32),
            ] {
                let (l, k, tot) = best_over_l(m, deg, w, &|_| 0);
                rows.push(ModelRow {
                    m,
                    scenario: name.to_string(),
                    kappa: None,
                    w,
                    best_l: l,
                    k_at_best_l: k,
                    total_log2: tot,
                    vs_rho_bits: tot - RHO_LOG2_ECC2K130,
                });
            }
            for kappa in [1usize, 2, 3, 4] {
                let (l_c, k_c, tot_c) = best_over_l(m, 4, w, &|_| kappa);
                rows.push(ModelRow {
                    m,
                    scenario: "S_const_k_eq_kappa".to_string(),
                    kappa: Some(kappa),
                    w,
                    best_l: l_c,
                    k_at_best_l: k_c,
                    total_log2: tot_c,
                    vs_rho_bits: tot_c - RHO_LOG2_ECC2K130,
                });

                let (l_l, k_l, tot_l) =
                    best_over_l(m, 4, w, &|l| kappa.saturating_mul(l.saturating_sub(6)));
                rows.push(ModelRow {
                    m,
                    scenario: "S_lin_k_eq_kappa_l_minus_6".to_string(),
                    kappa: Some(kappa),
                    w,
                    best_l: l_l,
                    k_at_best_l: k_l,
                    total_log2: tot_l,
                    vs_rho_bits: tot_l - RHO_LOG2_ECC2K130,
                });
            }
            // Empirical linear fit from measured l = 6 -> 7 -> 8
            let (l_e, k_e, tot_e) = best_over_l(m, 4, w, &|l| {
                ((l.saturating_sub(6) as f64) * empirical_slope).ceil() as usize
            });
            rows.push(ModelRow {
                m,
                scenario: "S_lin_empirical_fit".to_string(),
                kappa: None,
                w,
                best_l: l_e,
                k_at_best_l: k_e,
                total_log2: tot_e,
                vs_rho_bits: tot_e - RHO_LOG2_ECC2K130,
            });
        }
    }
    rows
}

/// Break-even `k_max` (largest `k` with `2^k * C(N - k, <= 4)^w < C(N, <= 5)^w`)
/// for `m = 4, N = 2*131 + 4*l`.
pub fn breakeven_k_vs_deg5(l: usize, w: f64) -> usize {
    let nn = 2 * N_FIELD_ECC2K130 + 4 * l;
    let d5 = w * log2_monomials(nn as f64, 5);
    let mut count = 0usize;
    for k in 0..=200 {
        let hyb = k as f64 + w * log2_monomials((nn - k) as f64, 4);
        if hyb < d5 {
            count = k + 1;
        } else {
            break;
        }
    }
    count.saturating_sub(1)
}

/// Exact analytical degree of regularity `d_reg` of a Boolean semi-regular system
/// with `n_vars` variables, `n_deg2` quadratic equations, and `n_deg3` cubic equations:
/// first degree `d >= 1` where the coefficient of `t^d` in
///   `H(t) = (1 + t)^{n_vars} / ((1 + t^2)^{n_deg2} * (1 + t^3)^{n_deg3})`
/// Wait: for Boolean equations over `F_2[x]/(x^2+x)` (Bardet–Faugère–Salvy–Yang 2005):
///   `H_bool(t) = (1 + t)^{n_vars} * (1 - t^2)^{n_deg2} * (1 - t^3)^{n_deg3} / (1 - t)`?
/// No: the Koszul/Hilbert series of the Boolean quotient ring `B = F_2[x]/(x_i^2)` is `(1 + t)^N`,
/// and each semi-regular equation of degree `d_j` multiplies by `(1 + t^{d_j})^{-1}`?
/// Careful: in `F_2[x]/(x_i^2)`, `(1 - t^{d_j}) / (1 - t^{2 d_j})`? No: over `F_2`, an equation
/// `f_j` of degree `d_j` satisfies `f_j^2 = f_j` (in the Boolean ring, `f_j` is idempotent, NOT
/// nilpotent, and its leading term is square-free!).
/// The exact Bardet–Faugère–Salvy (2004, Theorem 1) Boolean semi-regular Hilbert series is:
///   `T_{N, (d_j)}(t) = (1 + t)^N / prod_j (1 + t^{d_j})` (equivalently `[(1+t)^N / prod(1+t^{d_j})]_+`
///   divided by `(1-t)` for cumulative Hilbert series, or `[prod(1 - t^{d_j}) / (1 - t)^N]` for non-Boolean;
///   for Boolean: `S(t) = (1 + t)^N / ((1 + t^2)^{n_deg2} * (1 + t^3)^{n_deg3})` — first `d` with `[t^d] S(t) <= 0`!).
/// Returns `None` if `S(t)` remains strictly positive up to `max_d` (e.g. underdetermined systems).
pub fn boolean_semi_regular_dreg(
    n_vars: usize,
    n_deg2: usize,
    n_deg3: usize,
    max_d: usize,
) -> Option<usize> {
    // Compute coefficients c[0..=max_d] of (1 + t)^{n_vars} / ((1 + t^2)^{n_deg2} * (1 + t^3)^{n_deg3})
    // using f64 (sufficient up to max_d = 16 where values are < 1e15, or exact i128!).
    // Use exact i128 for complete mathematical precision!
    let mut coeffs = vec![0i128; max_d + 1];
    coeffs[0] = 1;
    // Multiply by (1 + t) n_vars times
    for _ in 0..n_vars {
        for d in (1..=max_d).rev() {
            coeffs[d] = coeffs[d].saturating_add(coeffs[d - 1]);
        }
    }
    // Divide by (1 + t^2) n_deg2 times: if B(t) = A(t)/(1+t^2), then b[d] = a[d] - b[d-2]
    for _ in 0..n_deg2 {
        for d in 2..=max_d {
            coeffs[d] = coeffs[d].saturating_sub(coeffs[d - 2]);
        }
    }
    // Divide by (1 + t^3) n_deg3 times: b[d] = a[d] - b[d-3]
    for _ in 0..n_deg3 {
        for d in 3..=max_d {
            coeffs[d] = coeffs[d].saturating_sub(coeffs[d - 3]);
        }
    }
    for (d, &c) in coeffs.iter().enumerate().skip(1) {
        if c <= 0 {
            return Some(d);
        }
    }
    None
}
