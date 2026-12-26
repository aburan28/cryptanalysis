#![forbid(unsafe_code)]

/// Panel 2: Scoped First-Fall Cost & omega = 9/4 Operational Barrier Audit.
/// Audits c(omega) = 2*omega/3 across standard binary curve sizes and prime-field secp256k1.

#[derive(Clone, Debug)]
pub struct OmegaCurveRow {
    pub curve_name: String,
    pub field_kind: String,
    pub n_bits: usize,
    pub matched_rho_bits: f64,
    pub generic_half_n_bits: f64,
    pub omega_label: String,
    pub omega: f64,
    pub c_coeff: f64,
    pub asymp_l23_base_e_bits: f64,
    pub asymp_l23_base_2_bits: f64,
    pub kn_lit_ref_bits: Option<f64>,
    pub discrete_opt_m_ffd: usize,
    pub discrete_ffd_bits: f64,
    pub discrete_ffd_plus1_slack_bits: f64,
    pub discrete_kw_bits: f64,
    pub coherent_dense_mem_bits: f64,
    pub margin_over_rho_min_bits: f64,
    pub transfers_to_prime_field_fp: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub omega_nine_quarters_c_exact: (u64, u64), // (3, 2)
    pub turning_point_base_e_9_4: usize,
    pub turning_point_base_e_pub: usize,
    pub turning_point_base_2_9_4: usize,
    pub turning_point_base_2_pub: usize,
    pub kn_lit_turning_point_9_4: usize,
    pub kn_lit_turning_point_pub: usize,
    pub kn_lit_n131_9_4_bits: f64,
    pub kn_lit_n131_rho_bits: f64,
    pub kn_lit_n131_margin_bits: f64,
    pub secp256k1_transfers_to_prime_field_fp: bool,
    pub rows: Vec<OmegaCurveRow>,
}

/// Natural-log gamma via Lanczos approximation (zero-dep, < 1e-13 accuracy for x >= 1).
fn ln_gamma(z: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = z - 1.0;
    let mut x = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        x += c / (z + (i as f64));
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
}

fn log2_fact(k: usize) -> f64 {
    ln_gamma((k as f64) + 1.0) / std::f64::consts::LN_2
}

fn log2_binom(n: usize, k: usize) -> f64 {
    if k == 0 || k >= n {
        return 0.0;
    }
    (ln_gamma((n as f64) + 1.0) - ln_gamma((k as f64) + 1.0) - ln_gamma(((n - k) as f64) + 1.0))
        / std::f64::consts::LN_2
}

/// Asymptotic L_{2^n}(2/3, c) in base-e converted to log2 bits:
/// log2(exp(c * (n ln 2)^(2/3) * (ln(n ln 2))^(1/3))) = c * n^(2/3) * (ln(n ln 2) / ln 2)^(1/3).
pub fn asymp_l23_base_e_bits(n: usize, omega: f64) -> f64 {
    let nf = n as f64;
    let c = (2.0 * omega) / 3.0;
    let ln2 = std::f64::consts::LN_2;
    let lnq = nf * ln2;
    c * nf.powf(2.0 / 3.0) * (lnq.ln() / ln2).powf(1.0 / 3.0)
}

/// Asymptotic base-2 form: c * n^(2/3) * (log2 n)^(1/3).
pub fn asymp_l23_base_2_bits(n: usize, omega: f64) -> f64 {
    let nf = n as f64;
    let c = (2.0 * omega) / 3.0;
    c * nf.powf(2.0 / 3.0) * nf.log2().powf(1.0 / 3.0)
}

/// Discrete binomial-optimal FFD cost:
/// min_{m in 2..=12} max(2*n/m, n/m + log2(m!) + omega * log2(C(n + D, D))).
/// Returns (best_m, best_bits, plus1_slack_bits, coherent_dense_mem_bits).
fn discrete_ffd_cost(n: usize, omega: f64, kw_quad: bool) -> (usize, f64, f64, f64) {
    let mut best_m = 2usize;
    let mut best_bits = f64::INFINITY;
    let mut best_plus1 = f64::INFINITY;
    let mut best_mem = f64::INFINITY;
    for m in 2..=12 {
        let d = if kw_quad { m * m - m + 1 } else { m };
        let la_bits = 2.0 * (n as f64) / (m as f64);
        let mat_cols_bits = log2_binom(n + d, d);
        let rel_bits = (n as f64) / (m as f64) + log2_fact(m) + omega * mat_cols_bits;
        let total = la_bits.max(rel_bits);
        if total < best_bits {
            best_m = m;
            best_bits = total;
            let mat_cols_p1 = log2_binom(n + d + 1, d + 1);
            let rel_p1 = (n as f64) / (m as f64) + log2_fact(m) + omega * mat_cols_p1;
            best_plus1 = la_bits.max(rel_p1);
            best_mem = 2.0 * mat_cols_bits; // Coherent dense D^2 memory (EV-SEMBIN-f4408c O-6)
        }
    }
    (best_m, best_bits, best_plus1, best_mem)
}

fn find_turning_point(omega: f64, base_2: bool) -> usize {
    for n in 16..=4000 {
        let val = if base_2 {
            asymp_l23_base_2_bits(n, omega)
        } else {
            asymp_l23_base_e_bits(n, omega)
        };
        if val <= (n as f64) / 2.0 {
            return n;
        }
    }
    0
}

pub fn run_panel2_cost_audit() -> Panel2Report {
    // Curves: (name, field_kind, n_bits, matched_rho_bits, is_binary)
    let curves: [(&str, &str, usize, f64, bool); 5] = [
        ("ECC2K-130", "GF(2^131)", 131, 60.8, true),
        ("K-163", "GF(2^163)", 163, 77.2, true),
        ("B-233", "GF(2^233)", 233, 115.6, true),
        ("B-283", "GF(2^283)", 283, 140.6, true),
        ("secp256k1", "GF(p_256)", 256, 128.0, false),
    ];

    let omegas: [(&str, f64); 5] = [
        ("omega=2.0 (floor)", 2.0),
        ("omega=9/4 (barrier)", 2.25),
        ("omega=2.371552 (published)", 2.371_552),
        ("omega=2.807355 (Strassen)", 2.807_355),
        ("omega=3.0 (schoolbook)", 3.0),
    ];

    let mut rows = Vec::new();
    for &(cname, fkind, n, rho, is_bin) in &curves {
        for &(olabel, omega) in &omegas {
            let c = (2.0 * omega) / 3.0;
            if !is_bin {
                // Prime field E(F_p): no nontrivial Weil descent (extension degree 1), no char-2 Frobenius,
                // no Boolean quotient x_i^2 = x_i -> 0 transfer!
                rows.push(OmegaCurveRow {
                    curve_name: cname.to_string(),
                    field_kind: fkind.to_string(),
                    n_bits: n,
                    matched_rho_bits: rho,
                    generic_half_n_bits: (n as f64) / 2.0,
                    omega_label: olabel.to_string(),
                    omega,
                    c_coeff: c,
                    asymp_l23_base_e_bits: f64::INFINITY,
                    asymp_l23_base_2_bits: f64::INFINITY,
                    kn_lit_ref_bits: None,
                    discrete_opt_m_ffd: 0,
                    discrete_ffd_bits: f64::INFINITY,
                    discrete_ffd_plus1_slack_bits: f64::INFINITY,
                    discrete_kw_bits: f64::INFINITY,
                    coherent_dense_mem_bits: f64::INFINITY,
                    margin_over_rho_min_bits: f64::INFINITY,
                    transfers_to_prime_field_fp: false,
                });
                continue;
            }
            let ae = asymp_l23_base_e_bits(n, omega);
            let a2 = asymp_l23_base_2_bits(n, omega);
            let (bm, df, dfp1, mem) = discrete_ffd_cost(n, omega, false);
            let (_, dkw, _, _) = discrete_ffd_cost(n, omega, true);
            let kn_ref: Option<f64> = if n == 131 && (omega - 2.25).abs() < 1e-9 {
                Some(68.96_f64)
            } else {
                None
            };
            let min_cost = match kn_ref {
                Some(kr) => kr.min(ae).min(a2).min(df),
                None => ae.min(a2).min(df),
            };
            rows.push(OmegaCurveRow {
                curve_name: cname.to_string(),
                field_kind: fkind.to_string(),
                n_bits: n,
                matched_rho_bits: rho,
                generic_half_n_bits: (n as f64) / 2.0,
                omega_label: olabel.to_string(),
                omega,
                c_coeff: c,
                asymp_l23_base_e_bits: ae,
                asymp_l23_base_2_bits: a2,
                kn_lit_ref_bits: kn_ref,
                discrete_opt_m_ffd: bm,
                discrete_ffd_bits: df,
                discrete_ffd_plus1_slack_bits: dfp1,
                discrete_kw_bits: dkw,
                coherent_dense_mem_bits: mem,
                margin_over_rho_min_bits: min_cost - rho,
                transfers_to_prime_field_fp: false,
            });
        }
    }

    Panel2Report {
        omega_nine_quarters_c_exact: (3, 2),
        turning_point_base_e_9_4: find_turning_point(2.25, false),
        turning_point_base_e_pub: find_turning_point(2.371_552, false),
        turning_point_base_2_9_4: find_turning_point(2.25, true),
        turning_point_base_2_pub: find_turning_point(2.371_552, true),
        kn_lit_turning_point_9_4: 227,
        kn_lit_turning_point_pub: 357,
        kn_lit_n131_9_4_bits: 68.96,
        kn_lit_n131_rho_bits: 60.8,
        kn_lit_n131_margin_bits: 68.96 - 60.8,
        secp256k1_transfers_to_prime_field_fp: false,
        rows,
    }
}
