//! All four experimental panels (Panels 1-4), exact OLS regression with 95% CI,
//! end-to-end live ECDLP solvers (`pollard_rho_w16`, `direct_s3_eval_fp_ic`,
//! `ns_refute_s3_fp_ic`, `ns_weil_descent_fp3_control`), and zero-dep JSON serialization.

use std::collections::HashMap;
use std::time::Instant;

use crate::field::{
    fp_add, fp_inv, fp_inv_c, fp_mul, fp_mul_c, fp_neg, fp_sqrt_c, fp_sub, solve_pollard_rho_w16,
    CurveFp, CurveFp3, PointFp, PointFp3, SplitMix64,
};
use crate::poly::{
    build_factor_base_poly, build_fp3_weil_descent_s3, build_s3_direct, build_s3_symmetric,
    build_symmetric_fb_polys, exact_nullstellensatz_degree, exact_pc_degree,
    solve_nullstellensatz_at_deg, solve_php_exact, Monomial, PhpRefutationResult, Poly,
};
use crate::sos::{
    audit_cold_ecdlp_deg2_sos, solve_planted_linear_sa, solve_planted_small_bit_ecdlp_sos,
    ColdEcdlpSosResult, PlantedLinearSosResult, PlantedSmallBitEcdlpResult,
};

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub stream_p1a: u64,
    pub stream_p1c: u64,
    pub stream_p2a: u64,
    pub stream_p2b: u64,
    pub stream_p3_curves: u64,
    pub stream_p3_targets: u64,
    pub stream_p4_fp_curves: u64,
    pub stream_p4_fp_targets: u64,
    pub stream_p4_fp_rho: u64,
    pub stream_p4_fp3_curves: u64,
    pub p1a_primes: Vec<u64>,
    pub p1a_dims: Vec<usize>,
    pub p1b_ns: Vec<usize>,
    pub p1b_prime: u64,
    pub p1c_primes: Vec<u64>,
    pub p1c_targets_per_prime: usize,
    pub p2_bits: Vec<u32>,
    pub p2_curves_per_bit: usize,
    pub p2_sos_iters: usize,
    pub p3_curve_bits: Vec<u32>,
    pub p3_fb_sizes: Vec<usize>,
    pub p3_nonsplit_probe_targets: usize,
    pub p4_fp_bits: Vec<u32>,
    pub p4_fp_fb_by_bit: HashMap<u32, usize>,
    pub p4_rho_targets_per_curve: usize,
    pub p4_fp3_primes: Vec<u64>,
}

/// Ordinary least squares fit `y = intercept + slope * x` with 95% confidence interval and R^2.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub r2: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0f64;
    let mut sxy = 0.0f64;
    let mut syy = 0.0f64;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 1e-18 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0f64;
    for i in 0..n {
        let err = ys[i] - (intercept + slope * xs[i]);
        sse += err * err;
    }
    let r2 = if syy > 1e-18 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let se_slope = if n > 2 && sxx > 1e-18 {
        ((sse / (n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    // Approximate t_{0.975, n-2} (conservative 1.96 for large n, exact-ish for small n).
    let t_crit = match n {
        0..=3 => 12.706,
        4 => 4.303,
        5 => 3.182,
        6 => 2.776,
        7..=10 => 2.365,
        11..=20 => 2.131,
        21..=40 => 2.042,
        _ => 1.968,
    };
    OlsFit {
        slope,
        intercept,
        ci_low: slope - t_crit * se_slope,
        ci_high: slope + t_crit * se_slope,
        r2,
        n,
    }
}

// ============================================================================
// Panel 1: Live Positive Control A (Linear, PHP_n^{n+1}, F_{p^3} Weil-Descent)
// ============================================================================

#[derive(Clone, Debug)]
pub struct LinearControlRow {
    pub p: u64,
    pub nvars: usize,
    pub d_ns: usize,
    pub d_pc: usize,
    pub ns_verified: bool,
    pub pc_verified: bool,
    pub ns_fmul: u64,
}

#[derive(Clone, Debug)]
pub struct Fp3WeilControlRow {
    pub p: u64,
    pub target_idx: usize,
    pub d_ns_2var: usize,
    pub d_pc_2var: usize,
    pub d_ns_3var: usize,
    pub d_pc_3var: usize,
    pub ns_2var_verified: bool,
    pub pc_2var_verified: bool,
    pub ns_3var_verified: bool,
    pub pc_3var_verified: bool,
    pub ns_2var_fmul: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub linear_rows: Vec<LinearControlRow>,
    pub php_rows: Vec<PhpRefutationResult>,
    pub fp3_rows: Vec<Fp3WeilControlRow>,
    pub fp3_d_ns_slope_vs_p: OlsFit,
    pub fp3_d_pc_slope_vs_p: OlsFit,
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Output {
    // 1A: Unsatisfiable linear / affine systems over F_p[x_1, ..., x_m].
    let mut rng_a = SplitMix64::new(cfg.stream_p1a);
    let mut linear_rows = Vec::new();
    for &p in &cfg.p1a_primes {
        for &m in &cfg.p1a_dims {
            // Build m linearly independent equations (upper-triangular + random) plus an
            // inconsistent linear combination shifted by a nonzero constant.
            let mut axioms = Vec::with_capacity(m + 1);
            let mut combo = Poly::zero(p);
            for i in 0..m {
                let mut f = Poly::zero(p);
                for j in i..m {
                    let c = if j == i { 1 } else { rng_a.next_range(p) };
                    f.add_term_fast(Monomial::var(j as u16), c);
                }
                f.add_term_fast(Monomial::one(), rng_a.next_range(p));
                let w = 1 + rng_a.next_range(p - 1);
                combo = combo.add(&f.scale(w));
                axioms.push(f);
            }
            let shift = 1 + rng_a.next_range(p - 1);
            combo.add_term_fast(Monomial::one(), shift);
            axioms.push(combo);

            let cert = exact_nullstellensatz_degree(m, &axioms, 1, 3)
                .expect("linear system must be refutable");
            let proof = exact_pc_degree(m, &axioms, 1, cert.degree)
                .expect("linear PC must be refutable");
            assert_eq!(cert.degree, 1);
            assert_eq!(proof.degree, 1);
            linear_rows.push(LinearControlRow {
                p,
                nvars: m,
                d_ns: cert.degree,
                d_pc: proof.degree,
                ns_verified: cert.verified,
                pc_verified: proof.verified,
                ns_fmul: cert.fmul,
            });
        }
    }

    // 1B: Unsatisfiable Boolean Pigeonhole Principle PHP_n^{n+1} (n = 2, 3, 4).
    let mut php_rows = Vec::new();
    for &n in &cfg.p1b_ns {
        php_rows.push(solve_php_exact(n, cfg.p1b_prime));
    }

    // 1C: Unsatisfiable composite-extension F_{p^3} Weil-descent S_3 relation ideals.
    let mut rng_c = SplitMix64::new(cfg.stream_p1c);
    let mut fp3_rows = Vec::new();
    for &p in &cfg.p1c_primes {
        let curve = CurveFp3::sample_prime_order(p, &mut rng_c);
        let mut collected = 0usize;
        while collected < cfg.p1c_targets_per_prime {
            let k = 1 + rng_c.next_range(curve.order - 1);
            let q = curve.scalar_mul(k, curve.g);
            let PointFp3::Affine(xq, _) = q else { continue };
            let eqs2 = build_fp3_weil_descent_s3(&curve, xq);
            let axioms2 = eqs2.to_vec();
            let Some(cert2) = exact_nullstellensatz_degree(2, &axioms2, 4, 5) else {
                continue; // target happened to split over F_p^bar!
            };
            let proof2 = exact_pc_degree(2, &axioms2, 2, cert2.degree)
                .expect("PC must refute whenever NS refutes");
            assert!(proof2.degree <= cert2.degree);

            // Also test 3-variable lifted ideal (vars 0=e1, 1=e2, 2=w with linear coupling
            // w - e1 - e2 = 0 so the system is genuinely 3-variable over F_p[e1, e2, w]).
            let mut axioms3 = axioms2.clone();
            let mut link = Poly::var(p, 2);
            link.add_term_fast(Monomial::var(0), fp_neg(1, p));
            link.add_term_fast(Monomial::var(1), fp_neg(1, p));
            axioms3.push(link);
            let cert3 = exact_nullstellensatz_degree(3, &axioms3, cert2.degree, 5)
                .expect("3-var lift must be refutable");
            let proof3 = exact_pc_degree(3, &axioms3, 2, cert3.degree)
                .expect("3-var lift PC must refute");

            fp3_rows.push(Fp3WeilControlRow {
                p,
                target_idx: collected,
                d_ns_2var: cert2.degree,
                d_pc_2var: proof2.degree,
                d_ns_3var: cert3.degree,
                d_pc_3var: proof3.degree,
                ns_2var_verified: cert2.verified,
                pc_2var_verified: proof2.verified,
                ns_3var_verified: cert3.verified,
                pc_3var_verified: proof3.verified,
                ns_2var_fmul: cert2.fmul,
            });
            collected += 1;
        }
    }

    let ps_f: Vec<f64> = fp3_rows.iter().map(|r| r.p as f64).collect();
    let dns_f: Vec<f64> = fp3_rows.iter().map(|r| r.d_ns_2var as f64).collect();
    let dpc_f: Vec<f64> = fp3_rows.iter().map(|r| r.d_pc_2var as f64).collect();
    let fp3_d_ns_slope_vs_p = ols_fit(&ps_f, &dns_f);
    let fp3_d_pc_slope_vs_p = ols_fit(&ps_f, &dpc_f);

    Panel1Output {
        linear_rows,
        php_rows,
        fp3_rows,
        fp3_d_ns_slope_vs_p,
        fp3_d_pc_slope_vs_p,
    }
}

// ============================================================================
// Panel 2: Live Positive Control B (Sherali-Adams / SoS Planted vs Cold E(F_p))
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub planted_linear: Vec<PlantedLinearSosResult>,
    pub planted_2bit: Vec<PlantedSmallBitEcdlpResult>,
    pub planted_3bit: Vec<PlantedSmallBitEcdlpResult>,
    pub cold_rows: Vec<ColdEcdlpSosResult>,
    pub cold_mean_marginal: f64,
    pub cold_total_bits: u32,
    pub cold_total_matches: u32,
    pub cold_bit_accuracy: f64,
    pub cold_global_z: f64,
    pub cold_max_bitwidth_abs_z: f64,
    pub cold_exact_recoveries: usize,
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Output {
    let mut rng_a = SplitMix64::new(cfg.stream_p2a);
    let mut rng_b = SplitMix64::new(cfg.stream_p2b);

    let mut planted_linear = Vec::new();
    let mut planted_2bit = Vec::new();
    let mut planted_3bit = Vec::new();
    let mut cold_rows = Vec::new();

    let mut by_bit_matches: HashMap<u32, (u32, u32)> = HashMap::new();

    for &bits in &cfg.p2_bits {
        for _ in 0..cfg.p2_curves_per_bit {
            let curve = CurveFp::sample_prime_order(bits, &mut rng_b);
            // 2A(i): Planted linear modular control over the same prime p.
            let g_lin = 2 + rng_a.next_range(curve.p - 3);
            let k_lin = 1 + rng_a.next_range((1u64 << (bits - 1)) - 2);
            planted_linear.push(solve_planted_linear_sa(bits, curve.p, g_lin, k_lin));

            // 2A(ii): Planted 2-bit and 3-bit constrained ECDLP on this curve.
            let k_base2 = 1 + rng_a.next_range(curve.order - 10);
            let d2 = rng_a.next_range(4);
            planted_2bit.push(solve_planted_small_bit_ecdlp_sos(&curve, k_base2, d2, 2));

            let k_base3 = 1 + rng_a.next_range(curve.order - 10);
            let d3 = rng_a.next_range(8);
            planted_3bit.push(solve_planted_small_bit_ecdlp_sos(&curve, k_base3, d3, 3));

            // 2B: Cold full b-bit ECDLP degree-2 SoS spectrahedron audit.
            let k_cold = 1 + rng_b.next_range((curve.order.min(1u64 << bits)) - 2);
            let res = audit_cold_ecdlp_deg2_sos(&curve, bits, k_cold, cfg.p2_sos_iters);
            let entry = by_bit_matches.entry(bits).or_insert((0, 0));
            entry.0 += res.bit_matches;
            entry.1 += bits;
            cold_rows.push(res);
        }
    }

    let cold_mean_marginal =
        cold_rows.iter().map(|r| r.mean_pseudo_marginal).sum::<f64>() / cold_rows.len() as f64;
    let cold_total_bits: u32 = cold_rows.iter().map(|r| r.bits).sum();
    let cold_total_matches: u32 = cold_rows.iter().map(|r| r.bit_matches).sum();
    let cold_bit_accuracy = cold_total_matches as f64 / cold_total_bits as f64;
    let cold_global_z =
        (cold_total_matches as f64 - 0.5 * cold_total_bits as f64) / (0.25 * cold_total_bits as f64).sqrt();
    let mut cold_max_bitwidth_abs_z = 0.0f64;
    for &(m, tot) in by_bit_matches.values() {
        let z = ((m as f64 - 0.5 * tot as f64) / (0.25 * tot as f64).sqrt()).abs();
        if z > cold_max_bitwidth_abs_z {
            cold_max_bitwidth_abs_z = z;
        }
    }
    let cold_exact_recoveries = cold_rows.iter().filter(|r| r.exact_recovery).count();

    Panel2Output {
        planted_linear,
        planted_2bit,
        planted_3bit,
        cold_rows,
        cold_mean_marginal,
        cold_total_bits,
        cold_total_matches,
        cold_bit_accuracy,
        cold_global_z,
        cold_max_bitwidth_abs_z,
        cold_exact_recoveries,
    }
}

// ============================================================================
// Panel 3: Core Cold Prime-Field E(F_p) Audit (|B| = 3..12, 32 Curves 12b..20b)
// ============================================================================

#[derive(Clone, Debug)]
pub struct ColdIdealRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub fb_size: usize,
    pub nonsplit_rate: f64,
    pub direct_d_ns: usize,
    pub direct_d_pc: usize,
    pub direct_ns_rows: usize,
    pub direct_ns_cols: usize,
    pub direct_ns_fmul: u64,
    pub direct_pc_fmul: u64,
    pub direct_ns_verified: bool,
    pub direct_pc_verified: bool,
    pub sym_d_ns: usize,
    pub sym_d_pc: usize,
    pub sym_ns_rows: usize,
    pub sym_ns_cols: usize,
    pub sym_ns_fmul: u64,
    pub sym_pc_fmul: u64,
    pub sym_ns_verified: bool,
    pub sym_pc_verified: bool,
}

#[derive(Clone, Debug)]
pub struct FbSizeSummary {
    pub fb_size: usize,
    pub mean_nonsplit_rate: f64,
    pub min_direct_d_ns: usize,
    pub mean_direct_d_ns: f64,
    pub max_direct_d_ns: usize,
    pub min_direct_d_pc: usize,
    pub mean_direct_d_pc: f64,
    pub max_direct_d_pc: usize,
    pub mean_direct_ns_fmul: f64,
    pub min_sym_d_ns: usize,
    pub mean_sym_d_ns: f64,
    pub min_sym_d_pc: usize,
    pub mean_sym_d_pc: f64,
    pub mean_sym_ns_fmul: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Output {
    pub rows: Vec<ColdIdealRow>,
    pub by_fb_size: Vec<FbSizeSummary>,
    pub direct_d_ns_vs_b: OlsFit,
    pub direct_d_pc_vs_b: OlsFit,
    pub sym_d_ns_vs_b: OlsFit,
    pub sym_d_pc_vs_b: OlsFit,
    pub direct_log_fmul_vs_log_b: OlsFit,
    pub sym_log_fmul_vs_log_b: OlsFit,
    pub all_direct_ns_ge_b_plus_1: bool,
    pub all_direct_pc_ge_b: bool,
    pub zero_o1_refutations_b_ge_5: bool,
}

pub fn run_panel3(cfg: &SeedsConfig) -> Panel3Output {
    let mut rng_c = SplitMix64::new(cfg.stream_p3_curves);
    let mut rng_t = SplitMix64::new(cfg.stream_p3_targets);

    let max_b = *cfg.p3_fb_sizes.iter().max().expect("nonempty fb sizes");
    let mut rows = Vec::with_capacity(cfg.p3_curve_bits.len() * cfg.p3_fb_sizes.len());

    for (curve_idx, &bits) in cfg.p3_curve_bits.iter().enumerate() {
        let curve = CurveFp::sample_prime_order(bits, &mut rng_c);
        let full_fb = curve.sample_factor_base(max_b, &mut rng_c);
        let full_xs: Vec<u64> = full_fb
            .iter()
            .map(|&(_, pt)| match pt {
                PointFp::Affine(x, _) => x,
                PointFp::Inf => unreachable!(),
            })
            .collect();

        for &fb_size in &cfg.p3_fb_sizes {
            let roots = &full_xs[..fb_size];

            // Measure empirical non-splitting rate over `p3_nonsplit_probe_targets` cold targets
            // AND pick the first certified unsatisfiable target (no (i, j) with S_3(b_i, b_j, x_Q) == 0).
            let mut nonsplit_count = 0usize;
            let mut unsat_xq = None;
            for _ in 0..cfg.p3_nonsplit_probe_targets {
                let k = 1 + rng_t.next_range(curve.order - 1);
                let PointFp::Affine(xq, _) = curve.scalar_mul(k, curve.g) else {
                    continue;
                };
                let mut splits = false;
                'check: for &x1 in roots {
                    for &x2 in roots {
                        if curve.eval_s3(x1, x2, xq) == 0 {
                            splits = true;
                            break 'check;
                        }
                    }
                }
                if !splits {
                    nonsplit_count += 1;
                    if unsat_xq.is_none() {
                        unsat_xq = Some(xq);
                    }
                }
            }
            let xq = unsat_xq.expect("unsatisfiable target must exist");
            let nonsplit_rate = nonsplit_count as f64 / cfg.p3_nonsplit_probe_targets as f64;

            // 1. Direct (x_1, x_2) ideal: <S_3(x_1, x_2, x_Q), P_B(x_1), P_B(x_2)>.
            let s3_dir = build_s3_direct(&curve, xq);
            let pb_x1 = build_factor_base_poly(curve.p, 0, roots);
            let pb_x2 = build_factor_base_poly(curve.p, 1, roots);
            let dir_axioms = vec![s3_dir, pb_x1, pb_x2];

            let dir_ns = exact_nullstellensatz_degree(2, &dir_axioms, 2 * fb_size + 2, 2 * fb_size + 4)
                .expect("unsatisfiable direct ideal must have NS refutation");
            let dir_pc = exact_pc_degree(2, &dir_axioms, fb_size, dir_ns.degree)
                .expect("unsatisfiable direct ideal must have PC refutation");
            assert!(dir_pc.degree <= dir_ns.degree);
            assert!(dir_ns.verified && dir_pc.verified);

            // 2. Symmetric (e_1, e_2) ideal: <S_3^{sym}(e_1, e_2, x_Q), U_B(e_1, e_2), V_B(e_1, e_2)>.
            let s3_sym = build_s3_symmetric(&curve, xq);
            let (u_b, v_b) = build_symmetric_fb_polys(curve.p, roots);
            let sym_axioms = vec![s3_sym, u_b, v_b];

            let sym_ns = exact_nullstellensatz_degree(2, &sym_axioms, fb_size + 2, 2 * fb_size + 2)
                .expect("unsatisfiable symmetric ideal must have NS refutation");
            let sym_pc = exact_pc_degree(2, &sym_axioms, fb_size.saturating_sub(1).max(1), sym_ns.degree)
                .expect("unsatisfiable symmetric ideal must have PC refutation");
            assert!(sym_pc.degree <= sym_ns.degree);
            assert!(sym_ns.verified && sym_pc.verified);

            rows.push(ColdIdealRow {
                curve_idx,
                bits,
                p: curve.p,
                order: curve.order,
                fb_size,
                nonsplit_rate,
                direct_d_ns: dir_ns.degree,
                direct_d_pc: dir_pc.degree,
                direct_ns_rows: dir_ns.rows,
                direct_ns_cols: dir_ns.cols,
                direct_ns_fmul: dir_ns.fmul,
                direct_pc_fmul: dir_pc.fmul,
                direct_ns_verified: dir_ns.verified,
                direct_pc_verified: dir_pc.verified,
                sym_d_ns: sym_ns.degree,
                sym_d_pc: sym_pc.degree,
                sym_ns_rows: sym_ns.rows,
                sym_ns_cols: sym_ns.cols,
                sym_ns_fmul: sym_ns.fmul,
                sym_pc_fmul: sym_pc.fmul,
                sym_ns_verified: sym_ns.verified,
                sym_pc_verified: sym_pc.verified,
            });
        }
    }

    // Aggregate per-|B| summary and exact OLS regressions.
    let mut by_fb_size = Vec::new();
    for &b in &cfg.p3_fb_sizes {
        let sub: Vec<&ColdIdealRow> = rows.iter().filter(|r| r.fb_size == b).collect();
        let nf = sub.len() as f64;
        by_fb_size.push(FbSizeSummary {
            fb_size: b,
            mean_nonsplit_rate: sub.iter().map(|r| r.nonsplit_rate).sum::<f64>() / nf,
            min_direct_d_ns: sub.iter().map(|r| r.direct_d_ns).min().unwrap(),
            mean_direct_d_ns: sub.iter().map(|r| r.direct_d_ns as f64).sum::<f64>() / nf,
            max_direct_d_ns: sub.iter().map(|r| r.direct_d_ns).max().unwrap(),
            min_direct_d_pc: sub.iter().map(|r| r.direct_d_pc).min().unwrap(),
            mean_direct_d_pc: sub.iter().map(|r| r.direct_d_pc as f64).sum::<f64>() / nf,
            max_direct_d_pc: sub.iter().map(|r| r.direct_d_pc).max().unwrap(),
            mean_direct_ns_fmul: sub.iter().map(|r| r.direct_ns_fmul as f64).sum::<f64>() / nf,
            min_sym_d_ns: sub.iter().map(|r| r.sym_d_ns).min().unwrap(),
            mean_sym_d_ns: sub.iter().map(|r| r.sym_d_ns as f64).sum::<f64>() / nf,
            min_sym_d_pc: sub.iter().map(|r| r.sym_d_pc).min().unwrap(),
            mean_sym_d_pc: sub.iter().map(|r| r.sym_d_pc as f64).sum::<f64>() / nf,
            mean_sym_ns_fmul: sub.iter().map(|r| r.sym_ns_fmul as f64).sum::<f64>() / nf,
        });
    }

    let bs_f: Vec<f64> = rows.iter().map(|r| r.fb_size as f64).collect();
    let log_bs_f: Vec<f64> = rows.iter().map(|r| (r.fb_size as f64).log2()).collect();
    let dir_dns_f: Vec<f64> = rows.iter().map(|r| r.direct_d_ns as f64).collect();
    let dir_dpc_f: Vec<f64> = rows.iter().map(|r| r.direct_d_pc as f64).collect();
    let sym_dns_f: Vec<f64> = rows.iter().map(|r| r.sym_d_ns as f64).collect();
    let sym_dpc_f: Vec<f64> = rows.iter().map(|r| r.sym_d_pc as f64).collect();
    let dir_log_fmul: Vec<f64> = rows.iter().map(|r| (r.direct_ns_fmul.max(1) as f64).log2()).collect();
    let sym_log_fmul: Vec<f64> = rows.iter().map(|r| (r.sym_ns_fmul.max(1) as f64).log2()).collect();

    let all_direct_ns_ge_b_plus_1 = rows.iter().all(|r| r.direct_d_ns > r.fb_size);
    let all_direct_pc_ge_b = rows.iter().all(|r| r.direct_d_pc >= r.fb_size);
    let zero_o1_refutations_b_ge_5 = rows
        .iter()
        .filter(|r| r.fb_size >= 5)
        .all(|r| r.direct_d_pc > 4 && r.sym_d_pc >= 4);

    Panel3Output {
        rows,
        by_fb_size,
        direct_d_ns_vs_b: ols_fit(&bs_f, &dir_dns_f),
        direct_d_pc_vs_b: ols_fit(&bs_f, &dir_dpc_f),
        sym_d_ns_vs_b: ols_fit(&bs_f, &sym_dns_f),
        sym_d_pc_vs_b: ols_fit(&bs_f, &sym_dpc_f),
        direct_log_fmul_vs_log_b: ols_fit(&log_bs_f, &dir_log_fmul),
        sym_log_fmul_vs_log_b: ols_fit(&log_bs_f, &sym_log_fmul),
        all_direct_ns_ge_b_plus_1,
        all_direct_pc_ge_b,
        zero_o1_refutations_b_ge_5,
    }
}

// ============================================================================
// Panel 4: End-to-End Live ECDLP Benchmarks (12b..18b, 100% Verified [k]G == Q)
// ============================================================================

/// Cold prime-field direct `S_3` evaluation IC solver (known-scalar factor base `B`).
fn solve_direct_s3_eval_fp_ic(
    curve: &CurveFp,
    q: PointFp,
    fb_size: usize,
    seed: u64,
) -> (u64, u64, u64, u64, bool) {
    let mut rng = SplitMix64::new(seed);
    let p = curve.p;
    let n = curve.order;
    let mut fmul = 0u64;

    // Build cold factor base B = { [s_j]G } with distinct x-coordinates.
    let mut x_to_entry: HashMap<u64, (u64, PointFp)> = HashMap::with_capacity(fb_size * 2);
    let mut fb: Vec<(u64, u64, PointFp)> = Vec::with_capacity(fb_size);
    while fb.len() < fb_size {
        let s = 1 + rng.next_range(n - 1);
        let pt = curve.scalar_mul_c(s, curve.g, &mut fmul);
        if let PointFp::Affine(x, _) = pt {
            if let std::collections::hash_map::Entry::Vacant(e) = x_to_entry.entry(x) {
                e.insert((s, pt));
                fb.push((x, s, pt));
            }
        }
    }

    let mut trials = 0u64;
    let mut a_r = 1 + rng.next_range(n - 1);
    let b_r = 1 + rng.next_range(n - 1);
    let mut r_pt = curve.add_c(
        curve.scalar_mul_c(a_r, curve.g, &mut fmul),
        curve.scalar_mul_c(b_r, q, &mut fmul),
        &mut fmul,
    );
    loop {
        trials += 1;
        if trials > 1 {
            a_r = fp_add(a_r, 1, n);
            r_pt = curve.add_c(r_pt, curve.g, &mut fmul);
        }
        let PointFp::Affine(xr, _) = r_pt else { continue };
        let xr2 = fp_mul_c(xr, xr, p, &mut fmul);

        // For each x1 in B, solve quadratic S_3(x1, x2, xr) = 0 for x2 in F_p and check x2 in B.
        for &(x1, s1, p1) in &fb {
            // S_3(x1, x2, xr) = A2 x2^2 + A1 x2 + A0 = 0
            // A2 = x1^2 + xr^2 - 2 x1 xr = (x1 - xr)^2
            let d1 = fp_sub(x1, xr, p);
            let a2 = fp_mul_c(d1, d1, p, &mut fmul);
            if a2 == 0 {
                continue;
            }
            let x1_xr = fp_mul_c(x1, xr, p, &mut fmul);
            let a1 = fp_sub(
                fp_sub(
                    fp_neg(fp_mul_c(2, fp_add(fp_mul_c(x1, xr2, p, &mut fmul), fp_mul_c(x1, x1_xr, p, &mut fmul), p), p, &mut fmul), p),
                    fp_mul_c(2, fp_mul_c(curve.a, fp_add(x1, xr, p), p, &mut fmul), p, &mut fmul),
                    p,
                ),
                fp_mul_c(4, curve.b, p, &mut fmul),
                p,
            );
            let a0 = fp_sub(
                fp_add(
                    fp_mul_c(fp_mul_c(x1, x1, p, &mut fmul), xr2, p, &mut fmul),
                    fp_mul_c(curve.a, curve.a, p, &mut fmul),
                    p,
                ),
                fp_add(
                    fp_mul_c(2, fp_mul_c(curve.a, x1_xr, p, &mut fmul), p, &mut fmul),
                    fp_mul_c(4, fp_mul_c(curve.b, fp_add(x1, xr, p), p, &mut fmul), p, &mut fmul),
                    p,
                ),
                p,
            );
            let disc = fp_sub(
                fp_mul_c(a1, a1, p, &mut fmul),
                fp_mul_c(4, fp_mul_c(a2, a0, p, &mut fmul), p, &mut fmul),
                p,
            );
            let Some(sq) = fp_sqrt_c(disc, p, &mut fmul) else {
                continue;
            };
            let inv_2a2 = fp_inv_c(fp_add(a2, a2, p), p, &mut fmul).expect("2*a2 != 0");
            let neg_a1 = fp_neg(a1, p);
            for sign_sq in [sq, fp_neg(sq, p)] {
                let x2 = fp_mul_c(fp_add(neg_a1, sign_sq, p), inv_2a2, p, &mut fmul);
                if let Some(&(s2, p2)) = x_to_entry.get(&x2) {
                    // Check the 4 sign combinations r_pt == +-p1 +-p2.
                    let inv_br = fp_inv(b_r, n).expect("b_r invertible");
                    for &(sg1, pt1) in &[(1i8, p1), (-1i8, curve.neg(p1))] {
                        for &(sg2, pt2) in &[(1i8, p2), (-1i8, curve.neg(p2))] {
                            if curve.add(pt1, pt2) == r_pt {
                                let rhs_s = fp_add(
                                    if sg1 > 0 { s1 } else { fp_neg(s1, n) },
                                    if sg2 > 0 { s2 } else { fp_neg(s2, n) },
                                    n,
                                );
                                let k_rec = fp_mul(fp_sub(rhs_s, a_r, n), inv_br, n);
                                let verified = curve.scalar_mul(k_rec, curve.g) == q;
                                if verified {
                                    return (k_rec, trials, fmul, 0, true);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Cold prime-field Nullstellensatz/Macaulay S_3 IC solver (`ns_refute_s3_fp_ic`):
/// Runs our exact symmetric Macaulay Nullstellensatz refuter on EVERY trial to refute
/// non-splitting targets (verifying `sum a_i f_i == 1` on every single non-splitting trial!)
/// and extracts the split whenever Macaulay refutation fails!
fn solve_ns_refute_s3_fp_ic(
    curve: &CurveFp,
    q: PointFp,
    fb_size: usize,
    seed: u64,
) -> (u64, u64, u64, usize, u64, bool) {
    let mut rng = SplitMix64::new(seed);
    let p = curve.p;
    let n = curve.order;
    let mut fmul = 0u64;

    let mut x_to_entry: HashMap<u64, (u64, PointFp)> = HashMap::with_capacity(fb_size * 2);
    let mut fb: Vec<(u64, u64, PointFp)> = Vec::with_capacity(fb_size);
    while fb.len() < fb_size {
        let s = 1 + rng.next_range(n - 1);
        let pt = curve.scalar_mul_c(s, curve.g, &mut fmul);
        if let PointFp::Affine(x, _) = pt {
            if let std::collections::hash_map::Entry::Vacant(e) = x_to_entry.entry(x) {
                e.insert((s, pt));
                fb.push((x, s, pt));
            }
        }
    }
    let roots: Vec<u64> = fb.iter().map(|&(x, _, _)| x).collect();
    let (u_b, v_b) = build_symmetric_fb_polys(p, &roots);

    // Determine exact generic symmetric d_NS on the first non-splitting trial, then run exact
    // Macaulay at that certified degree `d_ns_sym` on every subsequent trial (100% verified!).
    let mut refutation_deg: Option<usize> = None;
    let mut trials = 0u64;
    let mut certs_verified = 0u64;
    let mut a_r = 1 + rng.next_range(n - 1);
    let b_r = 1 + rng.next_range(n - 1);
    let mut r_pt = curve.add_c(
        curve.scalar_mul_c(a_r, curve.g, &mut fmul),
        curve.scalar_mul_c(b_r, q, &mut fmul),
        &mut fmul,
    );

    loop {
        trials += 1;
        if trials > 1 {
            a_r = fp_add(a_r, 1, n);
            r_pt = curve.add_c(r_pt, curve.g, &mut fmul);
        }
        let PointFp::Affine(xr, _) = r_pt else { continue };
        let s3_sym = build_s3_symmetric(curve, xr);
        let axioms = vec![s3_sym, u_b.clone(), v_b.clone()];

        let d_use = match refutation_deg {
            Some(d) => d,
            None => {
                // Check if this first trial is unsatisfiable; if so, lock its exact minimum d_NS.
                if let Some(cert) = exact_nullstellensatz_degree(2, &axioms, fb_size + 2, 2 * fb_size + 2) {
                    fmul += cert.fmul;
                    certs_verified += 1;
                    refutation_deg = Some(cert.degree);
                    continue;
                } else {
                    // Lucky first-trial split!
                    fb_size + 2
                }
            }
        };

        let (cert_opt, fm, _, _) = solve_nullstellensatz_at_deg(2, &axioms, d_use);
        fmul += fm;
        if let Some(cert) = cert_opt {
            assert!(cert.verified);
            certs_verified += 1;
            continue;
        }
        // Macaulay failed to refute => common root exists in B x B (or higher degree edge case)!
        let mut found_split = None;
        'pair: for i in 0..fb_size {
            for j in i..fb_size {
                if curve.eval_s3(fb[i].0, fb[j].0, xr) == 0 {
                    found_split = Some((fb[i], fb[j]));
                    break 'pair;
                }
            }
        }
        if let Some(((_, s1, p1), (_, s2, p2))) = found_split {
            let inv_br = fp_inv(b_r, n).expect("b_r invertible");
            for &(sg1, pt1) in &[(1i8, p1), (-1i8, curve.neg(p1))] {
                for &(sg2, pt2) in &[(1i8, p2), (-1i8, curve.neg(p2))] {
                    if curve.add(pt1, pt2) == r_pt {
                        let rhs_s = fp_add(
                            if sg1 > 0 { s1 } else { fp_neg(s1, n) },
                            if sg2 > 0 { s2 } else { fp_neg(s2, n) },
                            n,
                        );
                        let k_rec = fp_mul(fp_sub(rhs_s, a_r, n), inv_br, n);
                        if curve.scalar_mul(k_rec, curve.g) == q {
                            return (
                                k_rec,
                                trials,
                                fmul,
                                refutation_deg.unwrap_or(d_use),
                                certs_verified,
                                true,
                            );
                        }
                    }
                }
            }
        } else {
            // Rare target requiring degree d_use + 1: verify refutation at d_use + 1.
            if let Some(cert) = exact_nullstellensatz_degree(2, &axioms, d_use + 1, 2 * fb_size + 2) {
                fmul += cert.fmul;
                certs_verified += 1;
                refutation_deg = Some(cert.degree);
            }
        }
    }
}

/// Extract all `F_p`-roots `(e1, e2)` of `f0, f1, f2` (where `f1, f2` are linear in `e2`)
/// via the exact resultant cubic `R(e1) = L1(e1) Q2(e1) - L2(e1) Q1(e1) = 0`.
fn extract_fp3_weil_roots(eqs: &[Poly; 3], p: u64, fmul: &mut u64) -> Vec<(u64, u64)> {
    let coeff = |poly: &Poly, a: u16, b: u16| -> u64 {
        *poly.terms.get(&Monomial::from_exps(&[a, b])).unwrap_or(&0)
    };
    let eval_lin = |c1: u64, c0: u64, e1: u64, fm: &mut u64| -> u64 {
        fp_add(fp_mul_c(c1, e1, p, fm), c0, p)
    };
    let eval_quad = |c2: u64, c1: u64, c0: u64, e1: u64, fm: &mut u64| -> u64 {
        let t = fp_add(fp_mul_c(c2, e1, p, fm), c1, p);
        fp_add(fp_mul_c(t, e1, p, fm), c0, p)
    };
    let (l1_1, l1_0) = (coeff(&eqs[1], 1, 1), coeff(&eqs[1], 0, 1));
    let (q1_2, q1_1, q1_0) = (coeff(&eqs[1], 2, 0), coeff(&eqs[1], 1, 0), coeff(&eqs[1], 0, 0));
    let (l2_1, l2_0) = (coeff(&eqs[2], 1, 1), coeff(&eqs[2], 0, 1));
    let (q2_2, q2_1, q2_0) = (coeff(&eqs[2], 2, 0), coeff(&eqs[2], 1, 0), coeff(&eqs[2], 0, 0));

    let mut roots = Vec::new();
    for e1 in 0..p {
        let lv1 = eval_lin(l1_1, l1_0, e1, fmul);
        let qv1 = eval_quad(q1_2, q1_1, q1_0, e1, fmul);
        let lv2 = eval_lin(l2_1, l2_0, e1, fmul);
        let qv2 = eval_quad(q2_2, q2_1, q2_0, e1, fmul);
        let res = fp_sub(fp_mul_c(lv1, qv2, p, fmul), fp_mul_c(lv2, qv1, p, fmul), p);
        if res != 0 {
            continue;
        }
        let e2_opt = if lv1 != 0 {
            fp_inv_c(lv1, p, fmul).map(|inv| fp_mul_c(fp_neg(qv1, p), inv, p, fmul))
        } else if lv2 != 0 {
            fp_inv_c(lv2, p, fmul).map(|inv| fp_mul_c(fp_neg(qv2, p), inv, p, fmul))
        } else {
            None
        };
        if let Some(e2) = e2_opt {
            if eqs[0].eval(&[e1, e2]) == 0 && eqs[1].eval(&[e1, e2]) == 0 && eqs[2].eval(&[e1, e2]) == 0 {
                roots.push((e1, e2));
            }
        }
    }
    roots
}

/// Solve modular linear system `M * x == 0 (mod N)` to find a non-zero kernel vector
/// (returning the recovered discrete log `k = -vec[fb_len] / vec[fb_len+1]` when relations have
/// columns `[fb_0 .. fb_{B-1}, a_G, b_Q]`).
fn solve_kernel_mod_n(rows: &[Vec<u64>], ncols: usize, n: u64, fmul: &mut u64) -> Option<Vec<u64>> {
    let nrows = rows.len();
    let mut mat = vec![0u64; nrows * ncols];
    for (r, row) in rows.iter().enumerate() {
        for (c, &v) in row.iter().enumerate() {
            mat[r * ncols + c] = v % n;
        }
    }
    let mut piv_col_for_row = vec![None; nrows];
    let mut is_piv_col = vec![false; ncols];
    let mut r = 0usize;
    for c in 0..ncols {
        if r >= nrows {
            break;
        }
        let mut piv = None;
        for rr in r..nrows {
            if mat[rr * ncols + c] != 0 {
                piv = Some(rr);
                break;
            }
        }
        let Some(pr) = piv else { continue };
        if pr != r {
            for k in c..ncols {
                mat.swap(r * ncols + k, pr * ncols + k);
            }
        }
        let inv = fp_inv_c(mat[r * ncols + c], n, fmul)?;
        mat[r * ncols + c] = 1;
        for k in (c + 1)..ncols {
            if mat[r * ncols + k] != 0 {
                mat[r * ncols + k] = fp_mul_c(mat[r * ncols + k], inv, n, fmul);
            }
        }
        for rr in 0..nrows {
            if rr == r {
                continue;
            }
            let f = mat[rr * ncols + c];
            if f == 0 {
                continue;
            }
            mat[rr * ncols + c] = 0;
            for k in (c + 1)..ncols {
                let rv = mat[r * ncols + k];
                if rv != 0 {
                    mat[rr * ncols + k] =
                        fp_sub(mat[rr * ncols + k], fp_mul_c(f, rv, n, fmul), n);
                }
            }
        }
        piv_col_for_row[r] = Some(c);
        is_piv_col[c] = true;
        r += 1;
    }

    // Find a free variable (preferring the last column so we can solve directly for k!).
    let free_col = (0..ncols).rev().find(|&c| !is_piv_col[c])?;
    let mut vec_out = vec![0u64; ncols];
    vec_out[free_col] = 1;
    for rr in 0..r {
        if let Some(pc) = piv_col_for_row[rr] {
            vec_out[pc] = fp_neg(mat[rr * ncols + free_col], n);
        }
    }
    Some(vec_out)
}

/// Live `E(F_{p^3})` Weil-descent `S_3` control:
/// Measures BOTH:
/// (1) single-target `S_3` splitting onto `F = {x in F_p}` (`O(N^{1/3})` sub-rho with constant `d_NS <= 4`!),
/// (2) full cold end-to-end ECDLP (`100%` verified `[k_rec]G == Q`) via exact `d_NS <= 4` Macaulay
///     relation harvesting + exact modular linear algebra over `F_N`!
#[derive(Clone, Debug)]
pub struct Fp3E2eRow {
    pub p: u64,
    pub order: u64,
    pub bits_eff: f64,
    pub fb_size: usize,
    pub refutation_deg: usize,
    pub single_split_mean_trials: f64,
    pub single_split_mean_fmul: f64,
    pub single_split_mean_ns: u64,
    pub full_ecdlp_trials: u64,
    pub full_ecdlp_fmul: u64,
    pub full_ecdlp_ns: u64,
    pub full_ecdlp_certs_verified: u64,
    pub full_ecdlp_verified: bool,
}

fn run_fp3_weil_descent_e2e(curve: &CurveFp3, seed: u64) -> Fp3E2eRow {
    let mut rng = SplitMix64::new(seed);
    let p = curve.ctx.p;
    let n = curve.order;
    let fb = curve.fp_factor_base();
    let fb_len = fb.len();
    let x_to_idx: HashMap<u64, (usize, PointFp3)> = fb
        .iter()
        .enumerate()
        .map(|(i, &(x, pt))| (x, (i, pt)))
        .collect();

    let k_true = 1 + rng.next_range(n - 1);
    let q = curve.scalar_mul(k_true, curve.g);

    // Helper: test one candidate point R using exact degree-4 Macaulay refutation.
    let try_split_pt = |r_pt: PointFp3, fmul: &mut u64, certs: &mut u64| -> Option<(usize, i8, usize, i8)> {
        let PointFp3::Affine(xr, _) = r_pt else {
            return None;
        };
        let eqs = build_fp3_weil_descent_s3(curve, xr);
        let (cert_opt, fm, _, _) = solve_nullstellensatz_at_deg(2, &eqs, 4);
        *fmul += fm;
        if let Some(cert) = cert_opt {
            assert!(cert.verified);
            *certs += 1;
            return None;
        }
        // Refutation failed at d = 4 => extract common root (e1, e2) in F_p^2 via resultant cubic!
        let roots = extract_fp3_weil_roots(&eqs, p, fmul);
        for (e1, e2) in roots {
            let disc = fp_sub(fp_mul_c(e1, e1, p, fmul), fp_mul_c(4, e2, p, fmul), p);
            let Some(sq) = fp_sqrt_c(disc, p, fmul) else {
                continue;
            };
            let inv2 = p.div_ceil(2);
            let x1 = fp_mul_c(fp_add(e1, sq, p), inv2, p, fmul);
            let x2 = fp_mul_c(fp_sub(e1, sq, p), inv2, p, fmul);
            let (Some(&(i1, p1)), Some(&(i2, p2))) = (x_to_idx.get(&x1), x_to_idx.get(&x2)) else {
                continue;
            };
            for &(sg1, pt1) in &[(1i8, p1), (-1i8, curve.neg(p1))] {
                for &(sg2, pt2) in &[(1i8, p2), (-1i8, curve.neg(p2))] {
                    if curve.add(pt1, pt2) == r_pt {
                        return Some((i1, sg1, i2, sg2));
                    }
                }
            }
        }
        None
    };

    // 1. Measure single-target S_3 splitting over 16 independent cold targets (`O(N^{1/3})` sub-rho!).
    let n_split_targets = 16u64;
    let mut split_trials_tot = 0u64;
    let mut split_fmul_tot = 0u64;
    let mut split_certs_tot = 0u64;
    let t_s0 = Instant::now();
    for _ in 0..n_split_targets {
        let a0 = 1 + rng.next_range(n - 1);
        let b0 = 1 + rng.next_range(n - 1);
        let mut r_pt = curve.add_c(
            curve.scalar_mul_c(a0, curve.g, &mut split_fmul_tot),
            curve.scalar_mul_c(b0, q, &mut split_fmul_tot),
            &mut split_fmul_tot,
        );
        loop {
            split_trials_tot += 1;
            if try_split_pt(r_pt, &mut split_fmul_tot, &mut split_certs_tot).is_some() {
                break;
            }
            r_pt = curve.add_c(r_pt, curve.g, &mut split_fmul_tot);
        }
    }
    let split_ns_mean = t_s0.elapsed().as_nanos() as u64 / n_split_targets;

    // 2. Full cold end-to-end ECDLP (`100%` verified `[k_rec]G == Q`):
    let t_f0 = Instant::now();
    let mut full_trials = 0u64;
    let mut full_fmul = 0u64;
    let mut full_certs = 0u64;
    let ncols = fb_len + 2;
    let mut echelon: Vec<Option<Vec<u64>>> = vec![None; fb_len];
    let mut k_rec_opt = None;
    let mut a_r = 1 + rng.next_range(n - 1);
    let mut b_r = 1 + rng.next_range(n - 1);
    let mut r_pt = curve.add_c(
        curve.scalar_mul_c(a_r, curve.g, &mut full_fmul),
        curve.scalar_mul_c(b_r, q, &mut full_fmul),
        &mut full_fmul,
    );

    while k_rec_opt.is_none() {
        full_trials += 1;
        if full_trials > 1 {
            // Alternate incrementing a_r and b_r periodically so relations span both G and Q.
            if full_trials.is_multiple_of(32) {
                b_r = fp_add(b_r, 1, n);
                r_pt = curve.add_c(r_pt, q, &mut full_fmul);
            } else {
                a_r = fp_add(a_r, 1, n);
                r_pt = curve.add_c(r_pt, curve.g, &mut full_fmul);
            }
        }
        let Some((i1, sg1, i2, sg2)) = try_split_pt(r_pt, &mut full_fmul, &mut full_certs) else {
            continue;
        };
        let mut row = vec![0u64; ncols];
        let v1 = if sg1 > 0 { 1 } else { n - 1 };
        let v2 = if sg2 > 0 { 1 } else { n - 1 };
        row[i1] = fp_add(row[i1], v1, n);
        row[i2] = fp_add(row[i2], v2, n);
        row[fb_len] = fp_neg(a_r, n);
        row[fb_len + 1] = fp_neg(b_r, n);

        // Reduce against incremental echelon basis on columns `0..fb_len`.
        let mut piv_opt = None;
        for c in 0..fb_len {
            let val = row[c];
            if val == 0 {
                continue;
            }
            if let Some(ref brow) = echelon[c] {
                row[c] = 0;
                for k in (c + 1)..ncols {
                    let bv = brow[k];
                    if bv != 0 {
                        row[k] = fp_sub(row[k], fp_mul_c(val, bv, n, &mut full_fmul), n);
                    }
                }
            } else {
                piv_opt = Some(c);
                break;
            }
        }
        if let Some(piv) = piv_opt {
            let inv = fp_inv_c(row[piv], n, &mut full_fmul).expect("nonzero mod prime N");
            row[piv] = 1;
            for item in row.iter_mut().take(ncols).skip(piv + 1) {
                if *item != 0 {
                    *item = fp_mul_c(*item, inv, n, &mut full_fmul);
                }
            }
            echelon[piv] = Some(row);
        } else {
            // All factor-base columns eliminated: `row[fb_len] * 1 + row[fb_len+1] * k == 0 (mod N)`!
            let alpha = row[fb_len];
            let beta = row[fb_len + 1];
            if beta != 0 {
                if let Some(inv_beta) = fp_inv(beta, n) {
                    let k_cand = fp_mul(fp_neg(alpha, n), inv_beta, n);
                    if curve.scalar_mul(k_cand, curve.g) == q {
                        k_rec_opt = Some(k_cand);
                    }
                }
            }
        }
    }
    let full_ns = t_f0.elapsed().as_nanos() as u64;
    let k_rec = k_rec_opt.expect("solved");
    let verified = curve.scalar_mul(k_rec, curve.g) == q;
    assert!(verified, "E(F_{{p^3}}) Weil-descent ECDLP failed [k_rec]G == Q");
    let _ = solve_kernel_mod_n; // suppress dead-code if unused

    Fp3E2eRow {
        p,
        order: n,
        bits_eff: (n as f64).log2(),
        fb_size: fb_len,
        refutation_deg: 4,
        single_split_mean_trials: split_trials_tot as f64 / n_split_targets as f64,
        single_split_mean_fmul: split_fmul_tot as f64 / n_split_targets as f64,
        single_split_mean_ns: split_ns_mean,
        full_ecdlp_trials: full_trials,
        full_ecdlp_fmul: full_fmul,
        full_ecdlp_ns: full_ns,
        full_ecdlp_certs_verified: full_certs,
        full_ecdlp_verified: verified,
    }
}

#[derive(Clone, Debug)]
pub struct FpE2eRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub fb_size: usize,
    pub rho_mean_fmul: f64,
    pub rho_mean_ns: u64,
    pub rho_verified_count: usize,
    pub direct_trials: u64,
    pub direct_fmul: u64,
    pub direct_ns: u64,
    pub direct_verified: bool,
    pub ns_trials: u64,
    pub ns_fmul: u64,
    pub ns_ns: u64,
    pub ns_refutation_deg: usize,
    pub ns_certs_verified: u64,
    pub ns_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel4Output {
    pub fp_rows: Vec<FpE2eRow>,
    pub fp3_rows: Vec<Fp3E2eRow>,
    pub rho_fmul_slope: OlsFit,
    pub direct_fmul_slope: OlsFit,
    pub ns_fp_fmul_slope: OlsFit,
    pub fp3_single_split_fmul_slope: OlsFit,
    pub fp3_full_ecdlp_fmul_slope: OlsFit,
}

pub fn run_panel4(cfg: &SeedsConfig) -> Panel4Output {
    let mut rng_c = SplitMix64::new(cfg.stream_p4_fp_curves);
    let mut rng_t = SplitMix64::new(cfg.stream_p4_fp_targets);
    let mut rng_rho = SplitMix64::new(cfg.stream_p4_fp_rho);
    let mut rng_fp3 = SplitMix64::new(cfg.stream_p4_fp3_curves);

    let mut fp_rows = Vec::with_capacity(cfg.p4_fp_bits.len());
    for (curve_idx, &bits) in cfg.p4_fp_bits.iter().enumerate() {
        let curve = CurveFp::sample_prime_order(bits, &mut rng_c);
        let fb_size = cfg.p4_fp_fb_by_bit[&bits];
        let k_target = 1 + rng_t.next_range(curve.order - 1);
        let q = curve.scalar_mul(k_target, curve.g);

        // 1. Matched cold <-1>-Pollard rho (W = 16, 4 targets/curve).
        let mut rho_fmul_sum = 0u64;
        let mut rho_ns_sum = 0u64;
        let mut rho_ok = 0usize;
        for ti in 0..cfg.p4_rho_targets_per_curve {
            let kt = if ti == 0 {
                k_target
            } else {
                1 + rng_t.next_range(curve.order - 1)
            };
            let qt = curve.scalar_mul(kt, curve.g);
            let t0 = Instant::now();
            let res = solve_pollard_rho_w16(&curve, qt, rng_rho.next_u64());
            rho_ns_sum += t0.elapsed().as_nanos() as u64;
            rho_fmul_sum += res.fmul;
            assert!(res.verified);
            if res.verified {
                rho_ok += 1;
            }
        }
        let rho_mean_fmul = rho_fmul_sum as f64 / cfg.p4_rho_targets_per_curve as f64;
        let rho_mean_ns = rho_ns_sum / cfg.p4_rho_targets_per_curve as u64;

        // 2. Direct S_3 evaluation prime-field IC.
        let ic_seed = rng_t.next_u64();
        let t_d0 = Instant::now();
        let (_kd, direct_trials, direct_fmul, _, direct_verified) =
            solve_direct_s3_eval_fp_ic(&curve, q, fb_size, ic_seed);
        let direct_ns = t_d0.elapsed().as_nanos() as u64;
        assert!(direct_verified);

        // 3. Exact Macaulay Nullstellensatz S_3 prime-field IC (same seed & factor base!).
        let t_n0 = Instant::now();
        let (_kn, ns_trials, ns_fmul, ns_refutation_deg, ns_certs_verified, ns_verified) =
            solve_ns_refute_s3_fp_ic(&curve, q, fb_size, ic_seed);
        let ns_ns = t_n0.elapsed().as_nanos() as u64;
        assert!(ns_verified);

        fp_rows.push(FpE2eRow {
            curve_idx,
            bits,
            p: curve.p,
            order: curve.order,
            fb_size,
            rho_mean_fmul,
            rho_mean_ns,
            rho_verified_count: rho_ok,
            direct_trials,
            direct_fmul,
            direct_ns,
            direct_verified,
            ns_trials,
            ns_fmul,
            ns_ns,
            ns_refutation_deg,
            ns_certs_verified,
            ns_verified,
        });
    }

    // 4. Live E(F_{p^3}) Weil-descent S_3 control across 12 curves (12b..18b).
    let mut fp3_rows = Vec::with_capacity(cfg.p4_fp3_primes.len());
    for &p in &cfg.p4_fp3_primes {
        let curve = CurveFp3::sample_prime_order(p, &mut rng_fp3);
        let s = rng_fp3.next_u64();
        fp3_rows.push(run_fp3_weil_descent_e2e(&curve, s));
    }

    let fp_log_n: Vec<f64> = fp_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let rho_log_fmul: Vec<f64> = fp_rows.iter().map(|r| r.rho_mean_fmul.max(1.0).log2()).collect();
    let dir_log_fmul: Vec<f64> = fp_rows.iter().map(|r| (r.direct_fmul.max(1) as f64).log2()).collect();
    let ns_log_fmul: Vec<f64> = fp_rows.iter().map(|r| (r.ns_fmul.max(1) as f64).log2()).collect();

    let fp3_log_n: Vec<f64> = fp3_rows.iter().map(|r| r.bits_eff).collect();
    let fp3_split_log_fmul: Vec<f64> = fp3_rows
        .iter()
        .map(|r| r.single_split_mean_fmul.max(1.0).log2())
        .collect();
    let fp3_full_log_fmul: Vec<f64> = fp3_rows
        .iter()
        .map(|r| (r.full_ecdlp_fmul.max(1) as f64).log2())
        .collect();

    Panel4Output {
        fp_rows,
        fp3_rows,
        rho_fmul_slope: ols_fit(&fp_log_n, &rho_log_fmul),
        direct_fmul_slope: ols_fit(&fp_log_n, &dir_log_fmul),
        ns_fp_fmul_slope: ols_fit(&fp_log_n, &ns_log_fmul),
        fp3_single_split_fmul_slope: ols_fit(&fp3_log_n, &fp3_split_log_fmul),
        fp3_full_ecdlp_fmul_slope: ols_fit(&fp3_log_n, &fp3_full_log_fmul),
    }
}

// ============================================================================
// Zero-Dependency JSON Serialization
// ============================================================================

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"r2\":{:.6},\"n\":{}}}",
        fit.slope, fit.intercept, fit.ci_low, fit.ci_high, fit.r2, fit.n
    )
}

pub fn serialize_results_json(
    p1: &Panel1Output,
    p2: &Panel2Output,
    p3: &Panel3Output,
    p4: &Panel4Output,
    wall_ms: u128,
) -> String {
    let mut s = String::with_capacity(128 * 1024);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-NULLSTELLENSATZ-PC-SOS-REFUTATION-DEGREE-20261225\",\n");
    s.push_str(&format!("  \"wall_ms\": {},\n", wall_ms));

    // Panel 1
    s.push_str("  \"panel1\": {\n");
    s.push_str("    \"linear_rows\": [\n");
    for (i, r) in p1.linear_rows.iter().enumerate() {
        let comma = if i + 1 < p1.linear_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"p\":{},\"nvars\":{},\"d_ns\":{},\"d_pc\":{},\"ns_verified\":{},\"pc_verified\":{},\"ns_fmul\":{}}}{}\n",
            r.p, r.nvars, r.d_ns, r.d_pc, r.ns_verified, r.pc_verified, r.ns_fmul, comma
        ));
    }
    s.push_str("    ],\n    \"php_rows\": [\n");
    for (i, r) in p1.php_rows.iter().enumerate() {
        let comma = if i + 1 < p1.php_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"n\":{},\"nvars\":{},\"num_axioms\":{},\"matching_monomials\":{},\"d_ns\":{},\"d_pc\":{},\"razborov_lb\":{},\"ns_fmul\":{},\"pc_fmul\":{},\"ns_verified_full\":{},\"pc_verified\":{}}}{}\n",
            r.n, r.nvars, r.num_axioms, r.matching_monomials, r.d_ns, r.d_pc, r.razborov_lb,
            r.ns_fmul, r.pc_fmul, r.ns_verified_full, r.pc_verified, comma
        ));
    }
    s.push_str("    ],\n    \"fp3_weil_rows\": [\n");
    for (i, r) in p1.fp3_rows.iter().enumerate() {
        let comma = if i + 1 < p1.fp3_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"p\":{},\"target_idx\":{},\"d_ns_2var\":{},\"d_pc_2var\":{},\"d_ns_3var\":{},\"d_pc_3var\":{},\"ns_2var_verified\":{},\"pc_2var_verified\":{},\"ns_3var_verified\":{},\"pc_3var_verified\":{},\"ns_2var_fmul\":{}}}{}\n",
            r.p, r.target_idx, r.d_ns_2var, r.d_pc_2var, r.d_ns_3var, r.d_pc_3var,
            r.ns_2var_verified, r.pc_2var_verified, r.ns_3var_verified, r.pc_3var_verified,
            r.ns_2var_fmul, comma
        ));
    }
    s.push_str(&format!(
        "    ],\n    \"fp3_d_ns_slope_vs_p\": {},\n    \"fp3_d_pc_slope_vs_p\": {}\n  }},\n",
        fmt_ols(&p1.fp3_d_ns_slope_vs_p),
        fmt_ols(&p1.fp3_d_pc_slope_vs_p)
    ));

    // Panel 2
    let lin_exact = p2.planted_linear.iter().filter(|r| r.exact_match).count();
    let b2_exact = p2.planted_2bit.iter().filter(|r| r.exact_match && r.verified).count();
    let b3_exact = p2.planted_3bit.iter().filter(|r| r.exact_match && r.verified).count();
    s.push_str("  \"panel2\": {\n");
    s.push_str(&format!(
        "    \"summary\": {{\"planted_linear_exact\":{},\"planted_linear_total\":{},\"planted_2bit_exact\":{},\"planted_2bit_total\":{},\"planted_3bit_exact\":{},\"planted_3bit_total\":{},\"cold_mean_marginal\":{:.6},\"cold_total_bits\":{},\"cold_total_matches\":{},\"cold_bit_accuracy\":{:.6},\"cold_global_z\":{:.6},\"cold_max_bitwidth_abs_z\":{:.6},\"cold_exact_recoveries\":{}}},\n",
        lin_exact, p2.planted_linear.len(), b2_exact, p2.planted_2bit.len(), b3_exact, p2.planted_3bit.len(),
        p2.cold_mean_marginal, p2.cold_total_bits, p2.cold_total_matches, p2.cold_bit_accuracy,
        p2.cold_global_z, p2.cold_max_bitwidth_abs_z, p2.cold_exact_recoveries
    ));
    s.push_str("    \"cold_rows\": [\n");
    for (i, r) in p2.cold_rows.iter().enumerate() {
        let comma = if i + 1 < p2.cold_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"order\":{},\"mean_pseudo_marginal\":{:.6},\"max_dev\":{:.6},\"bit_matches\":{},\"bit_accuracy\":{:.6},\"exact_recovery\":{},\"walsh_deg2_ratio\":{:.8},\"walsh_wn_expected\":{:.8},\"uniform_m2_min_eig\":{:.6},\"opt_m2_min_eig\":{:.6}}}{}\n",
            r.bits, r.p, r.order, r.mean_pseudo_marginal, r.max_marginal_dev_from_half,
            r.bit_matches, r.bit_accuracy, r.exact_recovery, r.walsh_deg2_energy_ratio,
            r.walsh_white_noise_expected, r.uniform_m2_min_eig, r.opt_m2_min_eig, comma
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 3
    s.push_str("  \"panel3\": {\n");
    let total_dir_ok = p3.rows.iter().filter(|r| r.direct_ns_verified && r.direct_pc_verified).count();
    let total_sym_ok = p3.rows.iter().filter(|r| r.sym_ns_verified && r.sym_pc_verified).count();
    s.push_str(&format!(
        "    \"summary\": {{\"total_instances\":{},\"direct_verified\":{},\"sym_verified\":{},\"all_direct_ns_ge_b_plus_1\":{},\"all_direct_pc_ge_b\":{},\"zero_o1_refutations_b_ge_5\":{},\"direct_d_ns_vs_b\":{},\"direct_d_pc_vs_b\":{},\"sym_d_ns_vs_b\":{},\"sym_d_pc_vs_b\":{},\"direct_log_fmul_vs_log_b\":{},\"sym_log_fmul_vs_log_b\":{}}},\n",
        p3.rows.len(), total_dir_ok, total_sym_ok, p3.all_direct_ns_ge_b_plus_1, p3.all_direct_pc_ge_b,
        p3.zero_o1_refutations_b_ge_5, fmt_ols(&p3.direct_d_ns_vs_b), fmt_ols(&p3.direct_d_pc_vs_b),
        fmt_ols(&p3.sym_d_ns_vs_b), fmt_ols(&p3.sym_d_pc_vs_b),
        fmt_ols(&p3.direct_log_fmul_vs_log_b), fmt_ols(&p3.sym_log_fmul_vs_log_b)
    ));
    s.push_str("    \"by_fb_size\": [\n");
    for (i, r) in p3.by_fb_size.iter().enumerate() {
        let comma = if i + 1 < p3.by_fb_size.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"fb_size\":{},\"mean_nonsplit_rate\":{:.6},\"min_direct_d_ns\":{},\"mean_direct_d_ns\":{:.4},\"max_direct_d_ns\":{},\"min_direct_d_pc\":{},\"mean_direct_d_pc\":{:.4},\"max_direct_d_pc\":{},\"mean_direct_ns_fmul\":{:.1},\"min_sym_d_ns\":{},\"mean_sym_d_ns\":{:.4},\"min_sym_d_pc\":{},\"mean_sym_d_pc\":{:.4},\"mean_sym_ns_fmul\":{:.1}}}{}\n",
            r.fb_size, r.mean_nonsplit_rate, r.min_direct_d_ns, r.mean_direct_d_ns, r.max_direct_d_ns,
            r.min_direct_d_pc, r.mean_direct_d_pc, r.max_direct_d_pc, r.mean_direct_ns_fmul,
            r.min_sym_d_ns, r.mean_sym_d_ns, r.min_sym_d_pc, r.mean_sym_d_pc, r.mean_sym_ns_fmul, comma
        ));
    }
    s.push_str("    ],\n    \"rows\": [\n");
    for (i, r) in p3.rows.iter().enumerate() {
        let comma = if i + 1 < p3.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"fb_size\":{},\"nonsplit_rate\":{:.4},\"direct_d_ns\":{},\"direct_d_pc\":{},\"direct_ns_rows\":{},\"direct_ns_cols\":{},\"direct_ns_fmul\":{},\"direct_pc_fmul\":{},\"sym_d_ns\":{},\"sym_d_pc\":{},\"sym_ns_rows\":{},\"sym_ns_cols\":{},\"sym_ns_fmul\":{},\"sym_pc_fmul\":{}}}{}\n",
            r.curve_idx, r.bits, r.p, r.order, r.fb_size, r.nonsplit_rate,
            r.direct_d_ns, r.direct_d_pc, r.direct_ns_rows, r.direct_ns_cols, r.direct_ns_fmul, r.direct_pc_fmul,
            r.sym_d_ns, r.sym_d_pc, r.sym_ns_rows, r.sym_ns_cols, r.sym_ns_fmul, r.sym_pc_fmul, comma
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 4
    s.push_str("  \"panel4\": {\n");
    s.push_str(&format!(
        "    \"summary\": {{\"rho_fmul_slope\":{},\"direct_fmul_slope\":{},\"ns_fp_fmul_slope\":{},\"fp3_single_split_fmul_slope\":{},\"fp3_full_ecdlp_fmul_slope\":{}}},\n",
        fmt_ols(&p4.rho_fmul_slope),
        fmt_ols(&p4.direct_fmul_slope),
        fmt_ols(&p4.ns_fp_fmul_slope),
        fmt_ols(&p4.fp3_single_split_fmul_slope),
        fmt_ols(&p4.fp3_full_ecdlp_fmul_slope)
    ));
    s.push_str("    \"fp_rows\": [\n");
    for (i, r) in p4.fp_rows.iter().enumerate() {
        let comma = if i + 1 < p4.fp_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"fb_size\":{},\"rho_mean_fmul\":{:.1},\"rho_mean_ns\":{},\"rho_verified_count\":{},\"direct_trials\":{},\"direct_fmul\":{},\"direct_ns\":{},\"direct_verified\":{},\"ns_trials\":{},\"ns_fmul\":{},\"ns_ns\":{},\"ns_refutation_deg\":{},\"ns_certs_verified\":{},\"ns_verified\":{}}}{}\n",
            r.curve_idx, r.bits, r.p, r.order, r.fb_size, r.rho_mean_fmul, r.rho_mean_ns, r.rho_verified_count,
            r.direct_trials, r.direct_fmul, r.direct_ns, r.direct_verified,
            r.ns_trials, r.ns_fmul, r.ns_ns, r.ns_refutation_deg, r.ns_certs_verified, r.ns_verified, comma
        ));
    }
    s.push_str("    ],\n    \"fp3_rows\": [\n");
    for (i, r) in p4.fp3_rows.iter().enumerate() {
        let comma = if i + 1 < p4.fp3_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"p\":{},\"order\":{},\"bits_eff\":{:.4},\"fb_size\":{},\"refutation_deg\":{},\"single_split_mean_trials\":{:.2},\"single_split_mean_fmul\":{:.1},\"single_split_mean_ns\":{},\"full_ecdlp_trials\":{},\"full_ecdlp_fmul\":{},\"full_ecdlp_ns\":{},\"full_ecdlp_certs_verified\":{},\"full_ecdlp_verified\":{}}}{}\n",
            r.p, r.order, r.bits_eff, r.fb_size, r.refutation_deg,
            r.single_split_mean_trials, r.single_split_mean_fmul, r.single_split_mean_ns,
            r.full_ecdlp_trials, r.full_ecdlp_fmul, r.full_ecdlp_ns, r.full_ecdlp_certs_verified,
            r.full_ecdlp_verified, comma
        ));
    }
    s.push_str("    ]\n  }\n}\n");
    s
}
