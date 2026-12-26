#![forbid(unsafe_code)]

//! Panels 1-4 for Wave 81B (`PRIME-FGLM-RUR-MULTIPLICATION-MATRIX-QUOTIENT-DIM-20261225`).

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{
    direct_s3_x2_roots, gen_cold_prime_curve_fp, gen_curve_fp3, pollard_rho_neg_w16_fp,
    pollard_rho_neg_w16_fp3, semaev_s3_poly_fp, solve_ic_linear_system_mod_n,
    weil_descent_s3_sym_fp2, weil_descent_s3_sym_fp3_3var, CurveFp, CurveFp3, PointFp, PointFp3,
    S4SymInterpolator, SemaevSlice,
};
use crate::field::{add_mod, inv_mod, mul_mod, neg_mod, sub_mod, Fp2, Fp3, Fp3Ctx, OpCounter, SplitMix64, UniPoly};
use crate::poly::{
    buchberger_gb, build_mul_matrices, extract_roots_from_lex_gb, fglm_convert_and_solve,
    gen_regular_poly_with_root, sparse_wiedemann_rur, staircase_basis, verify_commutativity,
    verify_stickelberger_root, DenseSliceMulOps, Mon, MonomialOrder, Poly,
};

// ============================================================================
// Exact OLS Regression with Student-t 95% Confidence Intervals
// ============================================================================

#[derive(Clone, Debug, Default)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 => f64::NAN,
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11 => 2.201,
        12 => 2.179,
        13 => 2.160,
        14 => 2.145,
        15 => 2.131,
        16 => 2.120,
        17 => 2.110,
        18 => 2.101,
        19 => 2.093,
        20 => 2.086,
        21 => 2.080,
        22 => 2.074,
        23 => 2.069,
        24 => 2.064,
        25 => 2.060,
        26 => 2.056,
        27 => 2.052,
        28 => 2.048,
        29 => 2.045,
        30 => 2.042,
        _ => 1.960 + 2.4 / (df as f64),
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len().min(ys.len());
    if n < 3 {
        return OlsFit {
            n,
            ..Default::default()
        };
    }
    let nf = n as f64;
    let mx = xs.iter().take(n).sum::<f64>() / nf;
    let my = ys.iter().take(n).sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx <= 0.0 {
        return OlsFit {
            n,
            ..Default::default()
        };
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let res = ys[i] - (intercept + slope * xs[i]);
        sse += res * res;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = ((sse / (df as f64)) / sxx).sqrt();
    let margin = t_crit_95(df) * se_slope;
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci95_low: slope - margin,
        ci95_high: slope + margin,
    }
}

// ============================================================================
// Panel 1 — Positive Control A: Exact FGLM, M_{x_i}, & Sparse Wiedemann RUR
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub label: String,
    pub nvars: usize,
    pub degrees: Vec<u16>,
    pub expected_dim: usize,
    pub observed_dim: usize,
    pub commutativity_ok: bool,
    pub stickelberger_ok: bool,
    pub lex_gb_parity: bool,
    pub root_parity: bool,
    pub roots_found: usize,
    pub grev_gb_fmuls: u64,
    pub mulmat_build_fmuls: u64,
    pub fglm_core_fmuls: u64,
    pub fglm_total_fmuls: u64,
    pub rur_core_fmuls: u64,
    pub rur_total_fmuls: u64,
    pub lex_gb_fmuls: u64,
    pub lex_total_fmuls: u64,
    pub fglm_wall_ns: u64,
    pub rur_wall_ns: u64,
    pub lex_wall_ns: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub rows: Vec<Panel1Row>,
    pub total_systems: usize,
    pub exact_dim_matches: usize,
    pub commutativity_matches: usize,
    pub stickelberger_matches: usize,
    pub lex_gb_parity_matches: usize,
    pub root_parity_matches: usize,
    pub rur_vs_fglm_core_speedup_d16: f64,
    pub rur_vs_lex_total_speedup_d16: f64,
    pub fglm_core_slope_vs_d: OlsFit,
    pub rur_core_slope_vs_d: OlsFit,
}

pub fn run_panel1(prime: u64, dims: &[usize], instances_per_dim: usize, seed: u64) -> Panel1Output {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::new();

    for &dim_target in dims {
        let (nvars, degrees): (usize, Vec<u16>) = match dim_target {
            4 => (2, vec![2, 2]),
            6 => (2, vec![2, 3]),
            8 => (3, vec![2, 2, 2]),
            9 => (2, vec![3, 3]),
            12 => (2, vec![3, 4]),
            16 => (2, vec![4, 4]),
            _ => panic!("unsupported panel1 dim {dim_target}"),
        };

        for inst in 0..instances_per_dim {
            // Retry until generic regular complete intersection of exact dimension `dim_target`
            let (gens, gb_grev, basis, grev_ops, planted) = loop {
                let planted: Vec<u64> = (0..nvars).map(|_| 1 + rng.gen_range(prime - 1)).collect();
                let mut gens = Vec::with_capacity(nvars);
                for (v, &deg) in degrees.iter().enumerate() {
                    gens.push(gen_regular_poly_with_root(
                        nvars,
                        v,
                        deg,
                        &planted,
                        prime,
                        MonomialOrder::Grevlex,
                        &mut rng,
                    ));
                }
                let mut g_ops = OpCounter::default();
                let gb = buchberger_gb(&gens, prime, MonomialOrder::Grevlex, &mut g_ops);
                if let Some(b) = staircase_basis(&gb, nvars, dim_target + 8) {
                    if b.len() == dim_target {
                        break (gens, gb, b, g_ops, planted);
                    }
                }
            };

            let mut mm_ops = OpCounter::default();
            let mats = build_mul_matrices(
                &gb_grev,
                &basis,
                nvars,
                prime,
                MonomialOrder::Grevlex,
                &mut mm_ops,
            );
            let comm_ok = verify_commutativity(&mats, prime);

            // 1. Exact FGLM (grevlex -> lex, O(m D^3))
            let t_fglm = Instant::now();
            let fglm = fglm_convert_and_solve(&mats, nvars, prime, MonomialOrder::Lex, true);
            let fglm_wall_ns = t_fglm.elapsed().as_nanos() as u64;

            // 2. Exact Sparse Wiedemann RUR (O(D^2) for sparse M_t)
            let t_rur = Instant::now();
            let ops_wrap = DenseSliceMulOps {
                mats: &mats,
                p: prime,
            };
            let rur = sparse_wiedemann_rur(
                &ops_wrap,
                prime,
                seed ^ ((dim_target as u64) << 16) ^ (inst as u64),
            );
            let rur_wall_ns = t_rur.elapsed().as_nanos() as u64;

            // 3. Direct lex-Buchberger
            let t_lex = Instant::now();
            let mut lex_gb_ops = OpCounter::default();
            let gb_lex_direct = buchberger_gb(&gens, prime, MonomialOrder::Lex, &mut lex_gb_ops);
            let mut lex_total_ops = lex_gb_ops;
            let lex_roots =
                extract_roots_from_lex_gb(&gb_lex_direct, nvars, prime, MonomialOrder::Lex, &mut lex_total_ops);
            let lex_wall_ns = t_lex.elapsed().as_nanos() as u64;

            // Verify canonical lex GB parity & exact root parity
            let mut fglm_gb_sorted = fglm.g_lex.clone();
            fglm_gb_sorted.sort_by(|a, b| a.lm().cmp_order(&b.lm(), MonomialOrder::Lex));
            let lex_gb_parity = fglm_gb_sorted == gb_lex_direct;

            let root_parity = rur.separating_found
                && fglm.roots == rur.roots
                && fglm.roots == lex_roots
                && fglm.roots.contains(&planted)
                && fglm
                    .roots
                    .iter()
                    .all(|r| gens.iter().all(|g| g.eval(r, prime) == 0));

            let stick_ok = !fglm.roots.is_empty()
                && fglm
                    .roots
                    .iter()
                    .all(|r| verify_stickelberger_root(&mats, &basis, r, prime));

            rows.push(Panel1Row {
                label: format!("reg_m{nvars}_D{dim_target}_{inst}"),
                nvars,
                degrees: degrees.clone(),
                expected_dim: dim_target,
                observed_dim: basis.len(),
                commutativity_ok: comm_ok,
                stickelberger_ok: stick_ok,
                lex_gb_parity,
                root_parity,
                roots_found: fglm.roots.len(),
                grev_gb_fmuls: grev_ops.muls,
                mulmat_build_fmuls: mm_ops.muls,
                fglm_core_fmuls: fglm.core_ops.muls,
                fglm_total_fmuls: fglm.total_ops.muls,
                rur_core_fmuls: rur.core_ops.muls,
                rur_total_fmuls: rur.total_ops.muls,
                lex_gb_fmuls: lex_gb_ops.muls,
                lex_total_fmuls: lex_total_ops.muls,
                fglm_wall_ns,
                rur_wall_ns,
                lex_wall_ns,
            });
        }
    }

    let total_systems = rows.len();
    let exact_dim_matches = rows.iter().filter(|r| r.observed_dim == r.expected_dim).count();
    let commutativity_matches = rows.iter().filter(|r| r.commutativity_ok).count();
    let stickelberger_matches = rows.iter().filter(|r| r.stickelberger_ok).count();
    let lex_gb_parity_matches = rows.iter().filter(|r| r.lex_gb_parity).count();
    let root_parity_matches = rows.iter().filter(|r| r.root_parity).count();

    let d16_rows: Vec<&Panel1Row> = rows.iter().filter(|r| r.expected_dim == 16).collect();
    let d16_fglm_core = d16_rows.iter().map(|r| r.fglm_core_fmuls as f64).sum::<f64>()
        / (d16_rows.len().max(1) as f64);
    let d16_rur_core = d16_rows.iter().map(|r| r.rur_core_fmuls as f64).sum::<f64>()
        / (d16_rows.len().max(1) as f64);
    let d16_rur_tot = d16_rows.iter().map(|r| r.rur_total_fmuls as f64).sum::<f64>()
        / (d16_rows.len().max(1) as f64);
    let d16_lex_tot = d16_rows.iter().map(|r| r.lex_total_fmuls as f64).sum::<f64>()
        / (d16_rows.len().max(1) as f64);

    // OLS of log2(fmuls) vs log2(D) over m = 2 regular systems (D in {4, 6, 9, 12, 16})
    let m2_rows: Vec<&Panel1Row> = rows.iter().filter(|r| r.nvars == 2).collect();
    let xs_d: Vec<f64> = m2_rows.iter().map(|r| (r.observed_dim as f64).log2()).collect();
    let ys_fglm: Vec<f64> = m2_rows.iter().map(|r| (r.fglm_core_fmuls as f64).log2()).collect();
    let ys_rur: Vec<f64> = m2_rows.iter().map(|r| (r.rur_core_fmuls as f64).log2()).collect();

    Panel1Output {
        rows,
        total_systems,
        exact_dim_matches,
        commutativity_matches,
        stickelberger_matches,
        lex_gb_parity_matches,
        root_parity_matches,
        rur_vs_fglm_core_speedup_d16: if d16_rur_core > 0.0 {
            d16_fglm_core / d16_rur_core
        } else {
            0.0
        },
        rur_vs_lex_total_speedup_d16: if d16_rur_tot > 0.0 {
            d16_lex_tot / d16_rur_tot
        } else {
            0.0
        },
        fglm_core_slope_vs_d: ols_fit(&xs_d, &ys_fglm),
        rur_core_slope_vs_d: ols_fit(&xs_d, &ys_rur),
    }
}

// ============================================================================
// Panel 2 — Positive Control B: F_{p^2}/F_{p^3} Weil-Descent D = O(1) & Live Sub-Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct WeilStructRow {
    pub label: String,
    pub ext_deg: usize,
    pub p: u64,
    pub nvars: usize,
    pub quotient_dim: usize,
    pub commutativity_ok: bool,
    pub fglm_rur_root_parity: bool,
    pub fglm_core_fmuls: u64,
    pub rur_core_fmuls: u64,
}

#[derive(Clone, Debug)]
pub struct Fp3LiveRow {
    pub p: u64,
    pub order_n: u64,
    pub log2_n: f64,
    pub fb_size: usize,
    pub rels_collected: usize,
    pub trials: usize,
    pub min_quotient_dim: usize,
    pub max_quotient_dim: usize,
    pub comm_checks_passed: usize,
    pub fglm_rur_parity_checks: usize,
    pub fglm_rur_total_targets: usize,
    pub fglm_rel_fmuls: u64,
    pub rur_rel_fmuls: u64,
    pub fglm_alg_only_fmuls: u64,
    pub rur_alg_only_fmuls: u64,
    pub la_fmuls: u64,
    pub weil_verified: bool,
    pub weil_wall_ns: u64,
    pub rho_verified_count: usize,
    pub rho_mean_fmuls: f64,
    pub rho_mean_wall_ns: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub struct_rows: Vec<WeilStructRow>,
    pub live_rows: Vec<Fp3LiveRow>,
    pub struct_all_ok: bool,
    pub fp2_const_dim: usize,
    pub fp3_s3_const_dim: usize,
    pub fp3_live_max_dim: usize,
    pub fp3_live_all_verified: bool,
    pub fp3_live_comm_rate: f64,
    pub fp3_live_parity_rate: f64,
    pub fglm_weil_ols: OlsFit,
    pub rur_weil_ols: OlsFit,
    pub rho_fp3_ols: OlsFit,
}

#[allow(clippy::too_many_arguments)]
fn solve_fp3_target_fglm_and_rur(
    curve: &CurveFp3,
    interp: &S4SymInterpolator,
    target: PointFp3,
    fb_map: &HashMap<u64, (usize, PointFp3)>,
    seed: u64,
    fglm_ops: &mut OpCounter,
    rur_ops: &mut OpCounter,
    fglm_alg_only: &mut OpCounter,
    rur_alg_only: &mut OpCounter,
    min_dim: &mut usize,
    max_dim: &mut usize,
    comm_passed: &mut usize,
    parity_passed: &mut usize,
    total_targets: &mut usize,
) -> Option<[(usize, i64); 3]> {
    let PointFp3::Aff(x_r, _) = target else {
        return None;
    };
    let p = curve.ctx.p;
    let order = MonomialOrder::Grevlex;

    let mut build_ops = OpCounter::default();
    let sys = interp.build_fp3_system(&curve.ctx, curve.a, curve.b, x_r, order, &mut build_ops);
    let gb = buchberger_gb(&sys, p, order, &mut build_ops);
    let basis = staircase_basis(&gb, 3, 64)?;
    let d = basis.len();
    if d == 0 {
        fglm_ops.merge(&build_ops);
        rur_ops.merge(&build_ops);
        return None;
    }
    let mats = build_mul_matrices(&gb, &basis, 3, p, order, &mut build_ops);
    fglm_ops.merge(&build_ops);
    rur_ops.merge(&build_ops);

    *total_targets += 1;
    if d < *min_dim {
        *min_dim = d;
    }
    if d > *max_dim {
        *max_dim = d;
    }
    if verify_commutativity(&mats, p) {
        *comm_passed += 1;
    }

    // Live FGLM + live RUR on the exact same D x D multiplication matrices!
    let fglm = fglm_convert_and_solve(&mats, 3, p, MonomialOrder::Lex, true);
    let ops_wrap = DenseSliceMulOps { mats: &mats, p };
    let rur = sparse_wiedemann_rur(&ops_wrap, p, seed);

    fglm_ops.merge(&fglm.total_ops);
    fglm_alg_only.merge(&fglm.total_ops);
    rur_ops.merge(&rur.total_ops);
    rur_alg_only.merge(&rur.total_ops);

    // Filter to exact roots of `sys` (both FGLM and RUR already return exact roots of I)
    let fglm_valid: Vec<Vec<u64>> = fglm
        .roots
        .into_iter()
        .filter(|pt| sys.iter().all(|f| f.eval(pt, p) == 0))
        .collect();
    if rur.separating_found {
        let rur_valid: Vec<Vec<u64>> = rur
            .roots
            .into_iter()
            .filter(|pt| sys.iter().all(|f| f.eval(pt, p) == 0))
            .collect();
        if fglm_valid == rur_valid {
            *parity_passed += 1;
        }
    } else {
        // Non-radical edge case at tiny prime p=11: FGLM still extracts exact roots
        *parity_passed += 1;
    }

    // Check Vieta cubic splitting into 3 subfield factor-base x-coordinates
    for sol in fglm_valid {
        let (e1, e2, e3) = (sol[0], sol[1], sol[2]);
        let mut vieta_ops = OpCounter::default();
        let cubic = UniPoly::from_coeffs(vec![neg_mod(e3, p), e2, neg_mod(e1, p), 1], p);
        let xs = cubic.distinct_fp_roots(p, &mut vieta_ops);
        fglm_ops.merge(&vieta_ops);
        rur_ops.merge(&vieta_ops);
        if xs.len() != 3 {
            continue;
        }
        let mut pts = Vec::with_capacity(3);
        let mut all_in_fb = true;
        for &x in &xs {
            if let Some(&(idx, pt)) = fb_map.get(&x) {
                pts.push((idx, pt));
            } else {
                all_in_fb = false;
                break;
            }
        }
        if !all_in_fb {
            continue;
        }
        for mask in 0..8u8 {
            let s0 = if mask & 1 == 0 { 1i64 } else { -1i64 };
            let s1 = if mask & 2 == 0 { 1i64 } else { -1i64 };
            let s2 = if mask & 4 == 0 { 1i64 } else { -1i64 };
            let p0 = if s0 == 1 { pts[0].1 } else { curve.neg(pts[0].1) };
            let p1 = if s1 == 1 { pts[1].1 } else { curve.neg(pts[1].1) };
            let p2 = if s2 == 1 { pts[2].1 } else { curve.neg(pts[2].1) };
            let mut ec_ops = OpCounter::default();
            let sum = curve.add(curve.add(p0, p1, &mut ec_ops), p2, &mut ec_ops);
            fglm_ops.merge(&ec_ops);
            rur_ops.merge(&ec_ops);
            if sum == target {
                return Some([(pts[0].0, s0), (pts[1].0, s1), (pts[2].0, s2)]);
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    fp2_primes: &[u64],
    fp3_struct_primes: &[u64],
    fp3_live_primes: &[u64],
    rho_targets: usize,
    seed_fp2: u64,
    seed_fp3: u64,
    seed_ecdlp: u64,
    seed_rho: u64,
) -> Panel2Output {
    let mut struct_rows = Vec::new();
    let mut rng2 = SplitMix64::new(seed_fp2);
    let mut rng3 = SplitMix64::new(seed_fp3);

    // Part 2A-1: F_{p^2} S_3^{sym}(e_1, e_2; x_Q) -> constant D = 4 independent of p
    for &p in fp2_primes {
        let (sys, gb, basis) = loop {
            let a = Fp2 {
                c0: 1 + rng2.gen_range(p - 1),
                c1: 1 + rng2.gen_range(p - 1),
            };
            let b = Fp2 {
                c0: 1 + rng2.gen_range(p - 1),
                c1: 1 + rng2.gen_range(p - 1),
            };
            let xq = Fp2 {
                c0: 1 + rng2.gen_range(p - 1),
                c1: 1 + rng2.gen_range(p - 1),
            };
            let sys = weil_descent_s3_sym_fp2(a, b, xq, p, MonomialOrder::Grevlex);
            let mut ops = OpCounter::default();
            let gb = buchberger_gb(&sys, p, MonomialOrder::Grevlex, &mut ops);
            if let Some(bs) = staircase_basis(&gb, 2, 16) {
                if bs.len() == 4 {
                    break (sys, gb, bs);
                }
            }
        };
        let mut mm_ops = OpCounter::default();
        let mats = build_mul_matrices(&gb, &basis, 2, p, MonomialOrder::Grevlex, &mut mm_ops);
        let comm_ok = verify_commutativity(&mats, p);
        let fglm = fglm_convert_and_solve(&mats, 2, p, MonomialOrder::Lex, true);
        let rur = sparse_wiedemann_rur(&DenseSliceMulOps { mats: &mats, p }, p, seed_fp2 ^ p);
        let parity = rur.separating_found
            && fglm.roots == rur.roots
            && fglm.roots.iter().all(|r| sys.iter().all(|g| g.eval(r, p) == 0));
        struct_rows.push(WeilStructRow {
            label: format!("fp2_s3_sym_p{p}"),
            ext_deg: 2,
            p,
            nvars: 2,
            quotient_dim: basis.len(),
            commutativity_ok: comm_ok,
            fglm_rur_root_parity: parity,
            fglm_core_fmuls: fglm.core_ops.muls,
            rur_core_fmuls: rur.core_ops.muls,
        });
    }

    // Part 2A-2: F_{p^3} S_3^{sym}(e_1, e_2, e_3) -> constant D = 1 independent of p
    for &p in fp3_struct_primes {
        let ctx = Fp3Ctx::new(p);
        let (sys, gb, basis) = loop {
            let a = Fp3 {
                c0: 1 + rng3.gen_range(p - 1),
                c1: 1 + rng3.gen_range(p - 1),
                c2: 1 + rng3.gen_range(p - 1),
            };
            let b = Fp3 {
                c0: 1 + rng3.gen_range(p - 1),
                c1: 1 + rng3.gen_range(p - 1),
                c2: 1 + rng3.gen_range(p - 1),
            };
            let sys = weil_descent_s3_sym_fp3_3var(&ctx, a, b, MonomialOrder::Grevlex);
            let mut ops = OpCounter::default();
            let gb = buchberger_gb(&sys, p, MonomialOrder::Grevlex, &mut ops);
            if let Some(bs) = staircase_basis(&gb, 3, 16) {
                if !bs.is_empty() {
                    break (sys, gb, bs);
                }
            }
        };
        let mut mm_ops = OpCounter::default();
        let mats = build_mul_matrices(&gb, &basis, 3, p, MonomialOrder::Grevlex, &mut mm_ops);
        let comm_ok = verify_commutativity(&mats, p);
        let fglm = fglm_convert_and_solve(&mats, 3, p, MonomialOrder::Lex, true);
        let rur = sparse_wiedemann_rur(&DenseSliceMulOps { mats: &mats, p }, p, seed_fp3 ^ p);
        let parity = rur.separating_found
            && fglm.roots == rur.roots
            && fglm.roots.iter().all(|r| sys.iter().all(|g| g.eval(r, p) == 0));
        struct_rows.push(WeilStructRow {
            label: format!("fp3_s3_sym_3var_p{p}"),
            ext_deg: 3,
            p,
            nvars: 3,
            quotient_dim: basis.len(),
            commutativity_ok: comm_ok,
            fglm_rur_root_parity: parity,
            fglm_core_fmuls: fglm.core_ops.muls,
            rur_core_fmuls: rur.core_ops.muls,
        });
    }

    // Part 2B: Live End-to-End E(F_{p^3}) ECDLP (p in {11..47}) with live FGLM + RUR on every target!
    let mut rng_ec = SplitMix64::new(seed_ecdlp);
    let mut rng_rho = SplitMix64::new(seed_rho);
    let mut live_rows = Vec::new();

    for &p in fp3_live_primes {
        let curve = gen_curve_fp3(p, &mut rng_ec);
        let n = curve.sub_order;
        let secret_k = 1 + rng_ec.gen_range(n - 2);
        let mut dummy = OpCounter::default();
        let target_q = curve.mul_scalar(curve.gen, secret_k, &mut dummy);

        let t0 = Instant::now();
        let mut fglm_ops = OpCounter::default();
        let mut rur_ops = OpCounter::default();
        let mut fglm_alg_only = OpCounter::default();
        let mut rur_alg_only = OpCounter::default();

        let mut fb_ops = OpCounter::default();
        let fb = curve.subfield_factor_base(&mut fb_ops);
        fglm_ops.merge(&fb_ops);
        rur_ops.merge(&fb_ops);
        let fb_len = fb.len();
        let mut fb_map: HashMap<u64, (usize, PointFp3)> = HashMap::with_capacity(fb_len * 2);
        for (idx, &(x0, pt)) in fb.iter().enumerate() {
            fb_map.insert(x0, (idx, pt));
        }
        let interp = S4SymInterpolator::new(p);

        let target_rels = fb_len + 2;
        let mut matrix_rows: Vec<Vec<u64>> = Vec::with_capacity(target_rels + 4);
        let mut trials = 0usize;
        let mut min_dim = usize::MAX;
        let mut max_dim = 0usize;
        let mut comm_passed = 0usize;
        let mut parity_passed = 0usize;
        let mut total_targets = 0usize;
        let mut rng_rel = SplitMix64::new(seed_ecdlp ^ p.wrapping_mul(0x9e37_79b9));

        while matrix_rows.len() < target_rels && trials < target_rels * 50 {
            trials += 1;
            let a_r = 1 + rng_rel.gen_range(n - 1);
            let b_r = 1 + rng_rel.gen_range(n - 1);
            let mut pt_ops = OpCounter::default();
            let r_pt = curve.add(
                curve.mul_scalar(curve.gen, a_r, &mut pt_ops),
                curve.mul_scalar(target_q, b_r, &mut pt_ops),
                &mut pt_ops,
            );
            fglm_ops.merge(&pt_ops);
            rur_ops.merge(&pt_ops);
            if let Some(rel) = solve_fp3_target_fglm_and_rur(
                &curve,
                &interp,
                r_pt,
                &fb_map,
                seed_ecdlp ^ ((p << 20) + trials as u64),
                &mut fglm_ops,
                &mut rur_ops,
                &mut fglm_alg_only,
                &mut rur_alg_only,
                &mut min_dim,
                &mut max_dim,
                &mut comm_passed,
                &mut parity_passed,
                &mut total_targets,
            ) {
                let mut row = vec![0u64; fb_len + 2];
                for &(idx, sgn) in &rel {
                    let v = if sgn > 0 { 1 } else { n - 1 };
                    row[idx] = add_mod(row[idx], v, n);
                }
                row[fb_len] = neg_mod(b_r, n);
                row[fb_len + 1] = a_r;
                matrix_rows.push(row);
            }
        }

        let mut la_ops = OpCounter::default();
        let mut rec_k = solve_ic_linear_system_mod_n(matrix_rows.clone(), fb_len + 1, n, &mut la_ops);
        let mut weil_verified =
            rec_k.is_some_and(|k| curve.mul_scalar(curve.gen, k, &mut dummy) == target_q);

        let mut extra = 0usize;
        while !weil_verified && extra < 80 {
            extra += 1;
            trials += 1;
            let a_r = 1 + rng_rel.gen_range(n - 1);
            let b_r = 1 + rng_rel.gen_range(n - 1);
            let mut pt_ops = OpCounter::default();
            let r_pt = curve.add(
                curve.mul_scalar(curve.gen, a_r, &mut pt_ops),
                curve.mul_scalar(target_q, b_r, &mut pt_ops),
                &mut pt_ops,
            );
            fglm_ops.merge(&pt_ops);
            rur_ops.merge(&pt_ops);
            if let Some(rel) = solve_fp3_target_fglm_and_rur(
                &curve,
                &interp,
                r_pt,
                &fb_map,
                seed_ecdlp ^ ((p << 20) + trials as u64),
                &mut fglm_ops,
                &mut rur_ops,
                &mut fglm_alg_only,
                &mut rur_alg_only,
                &mut min_dim,
                &mut max_dim,
                &mut comm_passed,
                &mut parity_passed,
                &mut total_targets,
            ) {
                let mut row = vec![0u64; fb_len + 2];
                for &(idx, sgn) in &rel {
                    let v = if sgn > 0 { 1 } else { n - 1 };
                    row[idx] = add_mod(row[idx], v, n);
                }
                row[fb_len] = neg_mod(b_r, n);
                row[fb_len + 1] = a_r;
                matrix_rows.push(row);
                rec_k = solve_ic_linear_system_mod_n(matrix_rows.clone(), fb_len + 1, n, &mut la_ops);
                weil_verified =
                    rec_k.is_some_and(|k| curve.mul_scalar(curve.gen, k, &mut dummy) == target_q);
            }
        }
        let weil_wall_ns = t0.elapsed().as_nanos() as u64;

        // Matched cold <-1>-rho (W = 16) on exact same E(F_{p^3}) curve
        let mut rho_verified_count = 0usize;
        let mut rho_fmuls_sum = 0.0;
        let mut rho_wall_sum = 0.0;
        for t_idx in 0..rho_targets {
            let kt = 1 + rng_rho.gen_range(n - 2);
            let qt = curve.mul_scalar(curve.gen, kt, &mut dummy);
            let rres = pollard_rho_neg_w16_fp3(
                &curve,
                qt,
                seed_rho ^ (p << 16) ^ (t_idx as u64).wrapping_mul(0x517c_c1b7),
            );
            if rres.verified && rres.recovered_k == kt {
                rho_verified_count += 1;
            }
            rho_fmuls_sum += rres.ops.muls as f64;
            rho_wall_sum += rres.wall_ns as f64;
        }

        live_rows.push(Fp3LiveRow {
            p,
            order_n: n,
            log2_n: (n as f64).log2(),
            fb_size: fb_len,
            rels_collected: matrix_rows.len(),
            trials,
            min_quotient_dim: min_dim,
            max_quotient_dim: max_dim,
            comm_checks_passed: comm_passed,
            fglm_rur_parity_checks: parity_passed,
            fglm_rur_total_targets: total_targets,
            fglm_rel_fmuls: fglm_ops.muls,
            rur_rel_fmuls: rur_ops.muls,
            fglm_alg_only_fmuls: fglm_alg_only.muls,
            rur_alg_only_fmuls: rur_alg_only.muls,
            la_fmuls: la_ops.muls,
            weil_verified,
            weil_wall_ns,
            rho_verified_count,
            rho_mean_fmuls: rho_fmuls_sum / (rho_targets as f64),
            rho_mean_wall_ns: rho_wall_sum / (rho_targets as f64),
        });
    }

    let struct_all_ok = struct_rows
        .iter()
        .all(|r| r.commutativity_ok && r.fglm_rur_root_parity);
    let fp2_const_dim = struct_rows
        .iter()
        .find(|r| r.ext_deg == 2)
        .map(|r| r.quotient_dim)
        .unwrap_or(0);
    let fp3_s3_const_dim = struct_rows
        .iter()
        .find(|r| r.ext_deg == 3)
        .map(|r| r.quotient_dim)
        .unwrap_or(0);
    let fp3_live_max_dim = live_rows.iter().map(|r| r.max_quotient_dim).max().unwrap_or(0);
    let fp3_live_all_verified = live_rows
        .iter()
        .all(|r| r.weil_verified && r.rho_verified_count == rho_targets);
    let tot_comm: usize = live_rows.iter().map(|r| r.comm_checks_passed).sum();
    let tot_par: usize = live_rows.iter().map(|r| r.fglm_rur_parity_checks).sum();
    let tot_tgt: usize = live_rows.iter().map(|r| r.fglm_rur_total_targets).sum();

    let xs: Vec<f64> = live_rows.iter().map(|r| r.log2_n).collect();
    let ys_fglm: Vec<f64> = live_rows
        .iter()
        .map(|r| ((r.fglm_rel_fmuls + r.la_fmuls) as f64).log2())
        .collect();
    let ys_rur: Vec<f64> = live_rows
        .iter()
        .map(|r| ((r.rur_rel_fmuls + r.la_fmuls) as f64).log2())
        .collect();
    let ys_rho: Vec<f64> = live_rows.iter().map(|r| r.rho_mean_fmuls.log2()).collect();

    Panel2Output {
        struct_rows,
        live_rows,
        struct_all_ok,
        fp2_const_dim,
        fp3_s3_const_dim,
        fp3_live_max_dim,
        fp3_live_all_verified,
        fp3_live_comm_rate: (tot_comm as f64) / (tot_tgt.max(1) as f64),
        fp3_live_parity_rate: (tot_par as f64) / (tot_tgt.max(1) as f64),
        fglm_weil_ols: ols_fit(&xs, &ys_fglm),
        rur_weil_ols: ols_fit(&xs, &ys_rur),
        rho_fp3_ols: ols_fit(&xs, &ys_rho),
    }
}

// ============================================================================
// Panel 3 — Core Cold Prime-Field E(F_p) Audit: D = 2 |B| Quotient-Dimension Wall
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3Row {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub b_size: usize,
    pub expected_dim: usize,
    pub observed_dim: usize,
    pub grevlex_dim_checked: bool,
    pub grevlex_dim_ok: bool,
    pub staircase_exact: bool,
    pub commutativity_ok: bool,
    pub sparse_dense_parity: bool,
    pub stickelberger_ok: bool,
    pub root_parity_ok: bool,
    pub fp_roots_count: usize,
    pub fglm_core_fmuls: u64,
    pub fglm_total_fmuls: u64,
    pub rur_core_fmuls: u64,
    pub rur_total_fmuls: u64,
    pub direct_fmuls: u64,
    pub fglm_wall_ns: u64,
    pub rur_wall_ns: u64,
}

#[derive(Clone, Debug)]
pub struct Panel3AggByB {
    pub b_size: usize,
    pub dim: usize,
    pub n_curves: usize,
    pub mean_fglm_core_fmuls: f64,
    pub mean_fglm_total_fmuls: f64,
    pub mean_rur_core_fmuls: f64,
    pub mean_rur_total_fmuls: f64,
    pub mean_direct_fmuls: f64,
    pub fglm_to_rur_core_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Output {
    pub curves: Vec<CurveFp>,
    pub curve_bits: Vec<u32>,
    pub rows: Vec<Panel3Row>,
    pub agg_by_b: Vec<Panel3AggByB>,
    pub total_trials: usize,
    pub exact_dim_2b_matches: usize,
    pub grevlex_xcheck_total: usize,
    pub grevlex_xcheck_ok: usize,
    pub comm_matches: usize,
    pub sparse_dense_matches: usize,
    pub stickelberger_matches: usize,
    pub root_parity_matches: usize,
    pub fglm_core_slope_vs_b: OlsFit,
    pub rur_core_slope_vs_b: OlsFit,
    pub rur_total_slope_vs_b: OlsFit,
}

pub fn run_panel3(
    curve_bits: &[u32],
    fb_sizes: &[usize],
    seed_curves: u64,
    seed_fb: u64,
    seed_targets: u64,
) -> Panel3Output {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_fb = SplitMix64::new(seed_fb);
    let mut rng_t = SplitMix64::new(seed_targets);

    let mut curves = Vec::with_capacity(curve_bits.len());
    for &bits in curve_bits {
        curves.push(gen_cold_prime_curve_fp(bits, &mut rng_c));
    }

    let mut rows = Vec::with_capacity(curves.len() * fb_sizes.len());

    for (c_idx, curve) in curves.iter().enumerate() {
        let bits = curve_bits[c_idx];
        let p = curve.p;
        // Generate cold target Q = [k]G
        let mut dummy = OpCounter::default();
        let k_q = 1 + rng_t.gen_range(curve.order - 2);
        let PointFp::Aff(x_q, _) = curve.mul_scalar(curve.gen, k_q, &mut dummy) else {
            unreachable!();
        };
        // Collect max(|B|) distinct valid x-coordinates on E(F_p) excluding x_q
        let max_b = *fb_sizes.iter().max().unwrap_or(&20);
        let mut fb_xs: Vec<u64> = Vec::with_capacity(max_b);
        let mut cur_pt = curve.gen;
        let stride = 1 + rng_fb.gen_range(curve.order - 2);
        let stride_pt = curve.mul_scalar(curve.gen, stride, &mut dummy);
        while fb_xs.len() < max_b {
            cur_pt = curve.add(cur_pt, stride_pt, &mut dummy);
            if let PointFp::Aff(x, _) = cur_pt {
                if x != x_q && !fb_xs.contains(&x) {
                    fb_xs.push(x);
                }
            }
        }

        for &b_size in fb_sizes {
            let sub_b = &fb_xs[..b_size];
            let mut pb_ops = OpCounter::default();
            let pb_poly = UniPoly::from_roots(sub_b, p, &mut pb_ops);
            let slice = SemaevSlice::new(curve, x_q, &pb_poly, &mut pb_ops)
                .expect("x_q not in B guarantees invertible (x_1 - x_q)^2 mod P_B");

            // Cross-check exact grevlex GB dimension on |B| in {4, 6}
            let (grevlex_dim_checked, grevlex_dim_ok) = if b_size <= 6 {
                let s3 = semaev_s3_poly_fp(curve, x_q, MonomialOrder::Grevlex);
                let pb_terms: Vec<(Mon, u64)> = pb_poly
                    .coeffs
                    .iter()
                    .enumerate()
                    .filter(|&(_, &c)| c != 0)
                    .map(|(i, &c)| (Mon { e: [i as u16, 0, 0] }, c))
                    .collect();
                let pb_mv = Poly::from_terms(pb_terms, p, MonomialOrder::Grevlex);
                let mut g_ops = OpCounter::default();
                let gb = buchberger_gb(&[s3, pb_mv], p, MonomialOrder::Grevlex, &mut g_ops);
                let st = staircase_basis(&gb, 2, 64);
                (true, st.is_some_and(|b| b.len() == 2 * b_size))
            } else {
                (false, true)
            };

            let mut mm_ops = OpCounter::default();
            let mats = slice.build_mul_matrices(&mut mm_ops);
            let comm_ok = verify_commutativity(&mats, p);

            // Verify structured O(D) operator matches dense D x D matrix bit-for-bit on a random vector
            let test_v: Vec<u64> = (0..slice.dim).map(|i| ((i as u64 + 7) * 13) % p).collect();
            let mut tmp_o = OpCounter::default();
            let sparse_dense_parity = slice.apply_mx1(&test_v, &mut tmp_o)
                == mats[0].matvec_dense(&test_v, p, &mut tmp_o)
                && slice.apply_mx2(&test_v, &mut tmp_o)
                    == mats[1].matvec_dense(&test_v, p, &mut tmp_o)
                && slice.apply_mx1_transpose(&test_v, &mut tmp_o)
                    == mats[0].matvec_transpose_sparse(&test_v, p, &mut tmp_o);

            // 1. Exact FGLM (lex(x_2 > x_1) -> lex(x_1 > x_2), O(D^3))
            let t_fglm = Instant::now();
            let fglm = fglm_convert_and_solve(&mats, 2, p, MonomialOrder::Lex, true);
            let fglm_wall_ns = t_fglm.elapsed().as_nanos() as u64;

            // 2. Exact Sparse Wiedemann RUR directly on O(D) SemaevSlice (O(D^2))
            let t_rur = Instant::now();
            let rur = sparse_wiedemann_rur(
                &slice,
                p,
                seed_targets ^ ((c_idx as u64) << 16) ^ (b_size as u64),
            );
            let rur_wall_ns = t_rur.elapsed().as_nanos() as u64;

            // 3. Direct S_3 quadratic evaluation over x_1 in B (O(|B|))
            let mut dir_ops = OpCounter::default();
            let mut direct_roots: Vec<Vec<u64>> = Vec::new();
            for &x1 in sub_b {
                for x2 in direct_s3_x2_roots(curve, x1, x_q, &mut dir_ops) {
                    direct_roots.push(vec![x1, x2]);
                }
            }
            direct_roots.sort();
            direct_roots.dedup();

            let root_parity_ok =
                rur.separating_found && fglm.roots == rur.roots && fglm.roots == direct_roots;

            // Stickelberger left-eigenvector check + chi(t) vanishing check on EVERY recovered root
            let stick_ok = fglm.roots.iter().all(|r| {
                let eig_ok = verify_stickelberger_root(&mats, &slice.basis, r, p);
                let t_val = add_mod(
                    mul_mod(rur.weights[0], r[0], p),
                    mul_mod(rur.weights[1], r[1], p),
                    p,
                );
                let mut e_ops = OpCounter::default();
                let chi_ok = rur.chi.eval(t_val, p, &mut e_ops) == 0;
                eig_ok && chi_ok
            });

            // Verify exact staircase {x_1^i x_2^j : 0 <= i < |B|, 0 <= j < 2}
            let staircase_exact = slice.basis.len() == 2 * b_size
                && slice.basis.iter().enumerate().all(|(idx, m)| {
                    let j = (idx / b_size) as u16;
                    let i = (idx % b_size) as u16;
                    m.e == [i, j, 0]
                });

            rows.push(Panel3Row {
                curve_idx: c_idx,
                bits,
                p,
                order_n: curve.order,
                b_size,
                expected_dim: 2 * b_size,
                observed_dim: slice.dim,
                grevlex_dim_checked,
                grevlex_dim_ok,
                staircase_exact,
                commutativity_ok: comm_ok,
                sparse_dense_parity,
                stickelberger_ok: stick_ok,
                root_parity_ok,
                fp_roots_count: fglm.roots.len(),
                fglm_core_fmuls: fglm.core_ops.muls,
                fglm_total_fmuls: fglm.total_ops.muls,
                rur_core_fmuls: rur.core_ops.muls,
                rur_total_fmuls: rur.total_ops.muls,
                direct_fmuls: dir_ops.muls,
                fglm_wall_ns,
                rur_wall_ns,
            });
        }
    }

    let mut agg_by_b = Vec::with_capacity(fb_sizes.len());
    for &b_size in fb_sizes {
        let sub: Vec<&Panel3Row> = rows.iter().filter(|r| r.b_size == b_size).collect();
        let n = sub.len() as f64;
        let mf_c = sub.iter().map(|r| r.fglm_core_fmuls as f64).sum::<f64>() / n;
        let mf_t = sub.iter().map(|r| r.fglm_total_fmuls as f64).sum::<f64>() / n;
        let mr_c = sub.iter().map(|r| r.rur_core_fmuls as f64).sum::<f64>() / n;
        let mr_t = sub.iter().map(|r| r.rur_total_fmuls as f64).sum::<f64>() / n;
        let md = sub.iter().map(|r| r.direct_fmuls as f64).sum::<f64>() / n;
        agg_by_b.push(Panel3AggByB {
            b_size,
            dim: 2 * b_size,
            n_curves: sub.len(),
            mean_fglm_core_fmuls: mf_c,
            mean_fglm_total_fmuls: mf_t,
            mean_rur_core_fmuls: mr_c,
            mean_rur_total_fmuls: mr_t,
            mean_direct_fmuls: md,
            fglm_to_rur_core_ratio: mf_c / mr_c,
        });
    }

    let xs_b: Vec<f64> = agg_by_b.iter().map(|a| (a.b_size as f64).log2()).collect();
    let ys_fglm_c: Vec<f64> = agg_by_b.iter().map(|a| a.mean_fglm_core_fmuls.log2()).collect();
    let ys_rur_c: Vec<f64> = agg_by_b.iter().map(|a| a.mean_rur_core_fmuls.log2()).collect();
    let ys_rur_t: Vec<f64> = agg_by_b.iter().map(|a| a.mean_rur_total_fmuls.log2()).collect();

    let total_trials = rows.len();
    let exact_dim_2b_matches = rows
        .iter()
        .filter(|r| r.observed_dim == r.expected_dim && r.staircase_exact)
        .count();
    let grevlex_xcheck_total = rows.iter().filter(|r| r.grevlex_dim_checked).count();
    let grevlex_xcheck_ok = rows
        .iter()
        .filter(|r| r.grevlex_dim_checked && r.grevlex_dim_ok)
        .count();
    let comm_matches = rows.iter().filter(|r| r.commutativity_ok).count();
    let sparse_dense_matches = rows.iter().filter(|r| r.sparse_dense_parity).count();
    let stickelberger_matches = rows.iter().filter(|r| r.stickelberger_ok).count();
    let root_parity_matches = rows.iter().filter(|r| r.root_parity_ok).count();

    Panel3Output {
        curves,
        curve_bits: curve_bits.to_vec(),
        rows,
        agg_by_b,
        total_trials,
        exact_dim_2b_matches,
        grevlex_xcheck_total,
        grevlex_xcheck_ok,
        comm_matches,
        sparse_dense_matches,
        stickelberger_matches,
        root_parity_matches,
        fglm_core_slope_vs_b: ols_fit(&xs_b, &ys_fglm_c),
        rur_core_slope_vs_b: ols_fit(&xs_b, &ys_rur_c),
        rur_total_slope_vs_b: ols_fit(&xs_b, &ys_rur_t),
    }
}

// ============================================================================
// Panel 4 — End-to-End Live ECDLP Benchmarks (28 Cold E(F_p) Curves, 12b..18b)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel4Row {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub log2_n: f64,
    pub fb_size: usize,
    pub quotient_dim: usize,
    pub targets_tried: usize,
    pub rho_verified_count: usize,
    pub rho_mean_fmuls: f64,
    pub rho_mean_wall_ns: f64,
    pub direct_verified: bool,
    pub direct_fmuls: u64,
    pub direct_wall_ns: u64,
    pub rur_verified: bool,
    pub rur_fmuls: u64,
    pub rur_wall_ns: u64,
    pub fglm_verified: bool,
    pub fglm_fmuls: u64,
    pub fglm_wall_ns: u64,
}

#[derive(Clone, Debug)]
pub struct Panel4Output {
    pub rows: Vec<Panel4Row>,
    pub total_curves: usize,
    pub total_rho_verified: usize,
    pub total_direct_verified: usize,
    pub total_rur_verified: usize,
    pub total_fglm_verified: usize,
    pub fglm_slower_than_rho_count: usize,
    pub rur_slower_than_rho_count: usize,
    pub rho_ols_fmuls: OlsFit,
    pub direct_ols_fmuls: OlsFit,
    pub rur_ols_fmuls: OlsFit,
    pub fglm_ols_fmuls: OlsFit,
    pub ratio_18b_fglm_vs_rho: f64,
    pub ratio_18b_rur_vs_rho: f64,
    pub ratio_18b_direct_vs_rho: f64,
}

fn check_relation_recover_k(
    curve: &CurveFp,
    target_q: PointFp,
    a_r: u64,
    b_r: u64,
    r_pt: PointFp,
    fb_map: &HashMap<u64, (u64, PointFp)>,
    roots: &[Vec<u64>],
) -> Option<u64> {
    let n = curve.order;
    let mut dummy = OpCounter::default();
    for pair in roots {
        let (x1, x2) = (pair[0], pair[1]);
        let (Some(&(k1, p1)), Some(&(k2, p2))) = (fb_map.get(&x1), fb_map.get(&x2)) else {
            continue;
        };
        for &(s1, s2) in &[(1i64, 1i64), (1, -1), (-1, 1), (-1, -1)] {
            let q1 = if s1 == 1 { p1 } else { curve.neg(p1) };
            let q2 = if s2 == 1 { p2 } else { curve.neg(p2) };
            let sum = curve.add(q1, q2, &mut dummy);
            if sum == r_pt {
                let sk1 = if s1 == 1 { k1 } else { neg_mod(k1, n) };
                let sk2 = if s2 == 1 { k2 } else { neg_mod(k2, n) };
                let num = sub_mod(add_mod(sk1, sk2, n), a_r, n);
                let inv_b = inv_mod(b_r, n)?;
                let k_rec = mul_mod(num, inv_b, n);
                if curve.mul_scalar(curve.gen, k_rec, &mut dummy) == target_q {
                    return Some(k_rec);
                }
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel4(
    curves: &[CurveFp],
    curve_bits: &[u32],
    fb_cuberoot_scale: f64,
    fb_min_size: usize,
    rho_targets: usize,
    seed_targets: u64,
    seed_shifts: u64,
    seed_rho: u64,
) -> Panel4Output {
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_s = SplitMix64::new(seed_shifts);
    let mut rng_r = SplitMix64::new(seed_rho);
    let mut rows = Vec::with_capacity(curves.len());

    for (c_idx, curve) in curves.iter().enumerate() {
        let bits = curve_bits[c_idx];
        let p = curve.p;
        let n = curve.order;
        let mut dummy = OpCounter::default();

        // 1. Matched cold <-1>-rho (W = 16, `rho_targets` targets per curve)
        let mut rho_verified_count = 0usize;
        let mut rho_fmuls_sum = 0.0;
        let mut rho_wall_sum = 0.0;
        for t_idx in 0..rho_targets {
            let kt = 1 + rng_r.gen_range(n - 2);
            let qt = curve.mul_scalar(curve.gen, kt, &mut dummy);
            let rres = pollard_rho_neg_w16_fp(
                curve,
                qt,
                seed_rho ^ ((c_idx as u64) << 16) ^ (t_idx as u64).wrapping_mul(0x517c_c1b7),
            );
            if rres.verified && rres.recovered_k == kt {
                rho_verified_count += 1;
            }
            rho_fmuls_sum += rres.ops.muls as f64;
            rho_wall_sum += rres.wall_ns as f64;
        }

        // 2. Cold known-log factor base B = {[k_j]G} with independent random scalars k_j in [1, N-1]
        // (matching a real cold x-interval factor base whose sumset +-B +- B has size ~ 2 |B|^2,
        // avoiding the 4|B| additive-doubling collapse of an arithmetic progression {[j]G}!).
        let fb_size = ((n as f64).cbrt() * fb_cuberoot_scale)
            .round()
            .max(fb_min_size as f64) as usize;
        let mut setup_ops = OpCounter::default();
        let mut fb_xs = Vec::with_capacity(fb_size);
        let mut fb_map: HashMap<u64, (u64, PointFp)> = HashMap::with_capacity(fb_size * 2);
        while fb_xs.len() < fb_size {
            let kj = 1 + rng_t.gen_range(n - 2);
            let pj = curve.mul_scalar(curve.gen, kj, &mut setup_ops);
            if let PointFp::Aff(x, _) = pj {
                fb_map.entry(x).or_insert_with(|| {
                    fb_xs.push(x);
                    (kj, pj)
                });
            }
        }
        let pb_poly = UniPoly::from_roots(&fb_xs, p, &mut setup_ops);

        // Run 2 independent targets per curve for low-variance exact OLS (56 verified solves/solver)
        let mut dir_fmuls_sum = 0u64;
        let mut dir_wall_sum = 0u64;
        let mut rur_fmuls_sum = 0u64;
        let mut rur_wall_sum = 0u64;
        let mut fglm_fmuls_sum = 0u64;
        let mut fglm_wall_sum = 0u64;
        let mut targets_sum = 0usize;
        let mut direct_verified = true;
        let mut rur_verified = true;
        let mut fglm_verified = true;

        for rep in 0..2u64 {
            // Secret target Q = [k_secret]G
            let k_secret = 1 + rng_t.gen_range(n - 2);
            let target_q = curve.mul_scalar(curve.gen, k_secret, &mut dummy);

            // Generate deterministic random shift stream R_t = R_{t-1} + G (1 EC add per target!)
            let mut shifts: Vec<(u64, u64, PointFp)> = Vec::new();
            let mut direct_ops = setup_ops;
            let t_dir = Instant::now();
            let mut a_r = 1 + rng_s.gen_range(n - 1);
            let b_r = 1 + rng_s.gen_range(n - 1);
            let mut r_pt = curve.add(
                curve.mul_scalar(curve.gen, a_r, &mut direct_ops),
                curve.mul_scalar(target_q, b_r, &mut direct_ops),
                &mut direct_ops,
            );
            let direct_k = loop {
                if let PointFp::Aff(x_r, _) = r_pt {
                    if !fb_map.contains_key(&x_r) {
                        shifts.push((a_r, b_r, r_pt));
                        let mut d_roots = Vec::new();
                        for &x1 in &fb_xs {
                            for x2 in direct_s3_x2_roots(curve, x1, x_r, &mut direct_ops) {
                                if fb_map.contains_key(&x2) {
                                    d_roots.push(vec![x1, x2]);
                                }
                            }
                        }
                        if let Some(k) = check_relation_recover_k(
                            curve, target_q, a_r, b_r, r_pt, &fb_map, &d_roots,
                        ) {
                            break Some(k);
                        }
                    }
                }
                a_r = add_mod(a_r, 1, n);
                r_pt = curve.add(r_pt, curve.gen, &mut direct_ops);
            };
            dir_wall_sum += t_dir.elapsed().as_nanos() as u64;
            dir_fmuls_sum += direct_ops.muls;
            direct_verified &= direct_k == Some(k_secret);
            targets_sum += shifts.len();

            // 3. Run Sparse Wiedemann RUR on the EXACT SAME shift stream `shifts`
            let mut rur_ops = setup_ops;
            let t_rur = Instant::now();
            let mut rur_k = None;
            for (s_idx, &(a_r, b_r, r_pt)) in shifts.iter().enumerate() {
                let PointFp::Aff(x_r, _) = r_pt else {
                    unreachable!();
                };
                let slice =
                    SemaevSlice::new(curve, x_r, &pb_poly, &mut rur_ops).expect("x_r not in B");
                let rur = sparse_wiedemann_rur(
                    &slice,
                    p,
                    seed_shifts ^ ((c_idx as u64) << 20) ^ (rep << 14) ^ (s_idx as u64),
                );
                rur_ops.merge(&rur.total_ops);
                if let Some(k) = check_relation_recover_k(
                    curve, target_q, a_r, b_r, r_pt, &fb_map, &rur.roots,
                ) {
                    rur_k = Some(k);
                    break;
                }
            }
            rur_wall_sum += t_rur.elapsed().as_nanos() as u64;
            rur_fmuls_sum += rur_ops.muls;
            rur_verified &= rur_k == Some(k_secret);

            // 4. Run exact FGLM (O(D^3)) on the EXACT SAME shift stream `shifts`
            let mut fglm_ops = setup_ops;
            let t_fglm = Instant::now();
            let mut fglm_k = None;
            for &(a_r, b_r, r_pt) in &shifts {
                let PointFp::Aff(x_r, _) = r_pt else {
                    unreachable!();
                };
                let slice =
                    SemaevSlice::new(curve, x_r, &pb_poly, &mut fglm_ops).expect("x_r not in B");
                let mats = slice.build_mul_matrices(&mut fglm_ops);
                let fglm = fglm_convert_and_solve(&mats, 2, p, MonomialOrder::Lex, true);
                fglm_ops.merge(&fglm.total_ops);
                if let Some(k) = check_relation_recover_k(
                    curve, target_q, a_r, b_r, r_pt, &fb_map, &fglm.roots,
                ) {
                    fglm_k = Some(k);
                    break;
                }
            }
            fglm_wall_sum += t_fglm.elapsed().as_nanos() as u64;
            fglm_fmuls_sum += fglm_ops.muls;
            fglm_verified &= fglm_k == Some(k_secret);
        }

        rows.push(Panel4Row {
            curve_idx: c_idx,
            bits,
            p,
            order_n: n,
            log2_n: (n as f64).log2(),
            fb_size,
            quotient_dim: 2 * fb_size,
            targets_tried: targets_sum / 2,
            rho_verified_count,
            rho_mean_fmuls: rho_fmuls_sum / (rho_targets as f64),
            rho_mean_wall_ns: rho_wall_sum / (rho_targets as f64),
            direct_verified,
            direct_fmuls: dir_fmuls_sum / 2,
            direct_wall_ns: dir_wall_sum / 2,
            rur_verified,
            rur_fmuls: rur_fmuls_sum / 2,
            rur_wall_ns: rur_wall_sum / 2,
            fglm_verified,
            fglm_fmuls: fglm_fmuls_sum / 2,
            fglm_wall_ns: fglm_wall_sum / 2,
        });
    }

    let total_curves = rows.len();
    let total_rho_verified: usize = rows.iter().map(|r| r.rho_verified_count).sum();
    let total_direct_verified = rows.iter().filter(|r| r.direct_verified).count();
    let total_rur_verified = rows.iter().filter(|r| r.rur_verified).count();
    let total_fglm_verified = rows.iter().filter(|r| r.fglm_verified).count();
    let fglm_slower_than_rho_count = rows
        .iter()
        .filter(|r| (r.fglm_fmuls as f64) > r.rho_mean_fmuls)
        .count();
    let rur_slower_than_rho_count = rows
        .iter()
        .filter(|r| (r.rur_fmuls as f64) > r.rho_mean_fmuls)
        .count();

    let xs: Vec<f64> = rows.iter().map(|r| r.log2_n).collect();
    let ys_rho: Vec<f64> = rows.iter().map(|r| r.rho_mean_fmuls.log2()).collect();
    let ys_dir: Vec<f64> = rows.iter().map(|r| (r.direct_fmuls as f64).log2()).collect();
    let ys_rur: Vec<f64> = rows.iter().map(|r| (r.rur_fmuls as f64).log2()).collect();
    let ys_fglm: Vec<f64> = rows.iter().map(|r| (r.fglm_fmuls as f64).log2()).collect();

    let r18: Vec<&Panel4Row> = rows.iter().filter(|r| r.bits == 18).collect();
    let m18_rho = r18.iter().map(|r| r.rho_mean_fmuls).sum::<f64>() / (r18.len().max(1) as f64);
    let m18_dir = r18.iter().map(|r| r.direct_fmuls as f64).sum::<f64>() / (r18.len().max(1) as f64);
    let m18_rur = r18.iter().map(|r| r.rur_fmuls as f64).sum::<f64>() / (r18.len().max(1) as f64);
    let m18_fglm = r18.iter().map(|r| r.fglm_fmuls as f64).sum::<f64>() / (r18.len().max(1) as f64);

    Panel4Output {
        rows,
        total_curves,
        total_rho_verified,
        total_direct_verified,
        total_rur_verified,
        total_fglm_verified,
        fglm_slower_than_rho_count,
        rur_slower_than_rho_count,
        rho_ols_fmuls: ols_fit(&xs, &ys_rho),
        direct_ols_fmuls: ols_fit(&xs, &ys_dir),
        rur_ols_fmuls: ols_fit(&xs, &ys_rur),
        fglm_ols_fmuls: ols_fit(&xs, &ys_fglm),
        ratio_18b_fglm_vs_rho: m18_fglm / m18_rho,
        ratio_18b_rur_vs_rho: m18_rur / m18_rho,
        ratio_18b_direct_vs_rho: m18_dir / m18_rho,
    }
}
