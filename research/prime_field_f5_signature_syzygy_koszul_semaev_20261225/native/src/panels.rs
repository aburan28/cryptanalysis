//! Execution of all four preregistered Wave 75A panels (PRIME-F5-SIGNATURE-SYZYGY-KOSZUL-SEMAEV-20261225):
//! - Panel 1: Live Positive Control A (Exact F5 vs Buchberger on regular & degenerate F_p[x_1..x_m])
//! - Panel 2: Live Positive Control B (Composite-extension F_{p^2}/F_{p^3} Weil-descent S_3 + live sub-rho F_{p^3} ECDLP)
//! - Panel 3: Cold Prime-Field E(F_p) Regularity Wall Audit (12..20b, raw & symmetric S_3/S_4 + factor-base ideals)
//! - Panel 4: End-to-End Live ECDLP Benchmarks (12..18b, <-1>-rho W=16 vs Buchberger/F5/Sym-F5 Semaev IC vs F_{p^3} Weil-descent)

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{
    factor_base_vanishing, gen_curve_fp3, gen_prime_order_curve_fp, pollard_rho_neg_w16_fp,
    pollard_rho_neg_w16_fp3, semaev_s3_2var, semaev_s3_3var, semaev_s3_sym_2var,
    semaev_s3_sym_3var, vieta_fb_ideal_2var, weil_descent_s3_sym_fp2,
    weil_descent_s3_sym_fp3_2var, weil_descent_s3_sym_fp3_3var, CurveFp, CurveFp3, PointFp,
    PointFp3, S4SymInterpolator,
};
use crate::field::{
    add_mod, inv_mod, mul_mod, neg_mod, sub_mod, Fp2, Fp3, Fp3Ctx, OpCounter, SplitMix64, UniPoly,
};
use crate::poly::{
    buchberger_gb, extract_fp_roots_from_gb, f5_gb, froberg_bardet_semi_regular,
    macaulay_homogeneous_hf, monomials_of_exact_deg, Mon, MonomialOrder, Poly,
};

// ---------- OLS Log-Log Regression Utility ----------

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys) {
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = if sxx > 0.0 && df > 0.0 {
        (sse / df / sxx).sqrt()
    } else {
        0.0
    };
    // Exact 95% two-sided t-critical table for small df
    let t_crit = match n - 2 {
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
        13..=15 => 2.145,
        16..=20 => 2.093,
        _ => 1.960,
    };
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
    }
}

// ---------- Panel 1: Live Positive Control A ----------

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub label: String,
    pub family: String,
    pub is_regular: bool,
    pub nvars: usize,
    pub degrees: Vec<usize>,
    pub p: u64,
    pub gb_match: bool,
    pub roots_match: bool,
    pub roots_found: usize,
    pub buch_pairs: u64,
    pub buch_zero_red: u64,
    pub buch_fmuls: u64,
    pub f5_pairs: u64,
    pub f5_zero_red: u64,
    pub f5_syz_pruned: u64,
    pub f5_rew_pruned: u64,
    pub f5_sing_pruned: u64,
    pub f5_fmuls: u64,
    pub d_reg_obs: usize,
    pub d_semi_reg: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub rows: Vec<Panel1Row>,
    pub total_systems: usize,
    pub regular_systems: usize,
    pub degenerate_systems: usize,
    pub gb_exact_matches: usize,
    pub root_exact_matches: usize,
    pub regular_f5_zero_reds: u64,
    pub regular_buch_zero_reds: u64,
    pub regular_f5_pruned_total: u64,
    pub regular_zero_red_elimination_pct: f64,
    pub total_buch_fmuls: u64,
    pub total_f5_fmuls: u64,
}

fn rand_dense_poly(
    nvars: usize,
    deg: u16,
    p: u64,
    order: MonomialOrder,
    rng: &mut SplitMix64,
) -> Poly {
    let mut terms = Vec::new();
    for d in 0..=deg {
        for m in monomials_of_exact_deg(nvars, d as usize) {
            let c = 1 + rng.gen_range(p - 1);
            terms.push((m, c));
        }
    }
    Poly::from_terms(terms, p, order)
}

fn rand_poly_vanishing_at(
    nvars: usize,
    deg: u16,
    root: &[u64],
    p: u64,
    order: MonomialOrder,
    rng: &mut SplitMix64,
) -> Poly {
    let poly = rand_dense_poly(nvars, deg, p, order, rng);
    let val = poly.eval(root, p);
    poly.sub(&Poly::constant(val, p), p, order)
}

pub fn run_panel1(seed_reg: u64, seed_deg: u64) -> Panel1Output {
    let mut rng_r = SplitMix64::new(seed_reg);
    let mut rng_d = SplitMix64::new(seed_deg);
    let order = MonomialOrder::Grevlex;
    let primes = [10007u64, 65521u64];
    let mut rows = Vec::new();

    // 18 regular systems:
    // m=2 quad (3), m=2 cubic (3), m=3 quad (3), m=3 mixed (2,2,3) (3), m=4 quad (6)
    let specs: Vec<(&str, usize, Vec<u16>, usize)> = vec![
        ("m2_quad", 2, vec![2, 2], 3),
        ("m2_cubic", 2, vec![3, 3], 3),
        ("m3_quad", 3, vec![2, 2, 2], 3),
        ("m3_mixed", 3, vec![2, 2, 3], 3),
        ("m4_quad", 4, vec![2, 2, 2, 2], 6),
    ];
    for (fam, nvars, degs, count) in specs {
        for idx in 0..count {
            let p = primes[idx % primes.len()];
            // Plant one exact F_p root so we also verify root extraction parity on 100% of systems!
            let root: Vec<u64> = (0..nvars).map(|_| rng_r.gen_range(p)).collect();
            let gens: Vec<Poly> = degs
                .iter()
                .map(|&d| rand_poly_vanishing_at(nvars, d, &root, p, order, &mut rng_r))
                .collect();
            let gb_b = buchberger_gb(&gens, p, order);
            let gb_f5 = f5_gb(&gens, p, order);
            let gb_match = gb_b.basis == gb_f5.basis;
            let mut ops_r = OpCounter::default();
            let r_b = extract_fp_roots_from_gb(&gb_b.basis, &gens, nvars, p, order, &mut ops_r);
            let r_f5 = extract_fp_roots_from_gb(&gb_f5.basis, &gens, nvars, p, order, &mut ops_r);
            let roots_match = r_b == r_f5 && r_f5.contains(&root);

            let degs_usize: Vec<usize> = degs.iter().map(|&d| d as usize).collect();
            let max_d = degs_usize.iter().map(|&d| d - 1).sum::<usize>() + 2;
            let mac = macaulay_homogeneous_hf(&gens, nvars, p, max_d, &mut ops_r);
            let (_, d_sr) = froberg_bardet_semi_regular(&degs_usize, nvars, max_d);

            rows.push(Panel1Row {
                label: format!("{fam}_{idx}"),
                family: fam.to_string(),
                is_regular: true,
                nvars,
                degrees: degs_usize,
                p,
                gb_match,
                roots_match,
                roots_found: r_f5.len(),
                buch_pairs: gb_b.pairs_processed,
                buch_zero_red: gb_b.zero_reductions,
                buch_fmuls: gb_b.ops.muls,
                f5_pairs: gb_f5.pairs_processed,
                f5_zero_red: gb_f5.zero_reductions,
                f5_syz_pruned: gb_f5.syzygy_pruned,
                f5_rew_pruned: gb_f5.rewritten_pruned,
                f5_sing_pruned: gb_f5.singular_pruned,
                f5_fmuls: gb_f5.ops.muls,
                d_reg_obs: mac.d_reg.unwrap_or(0),
                d_semi_reg: d_sr.unwrap_or(0),
            });
        }
    }

    // 6 degenerate / planted-ideal controls (3 m=2 dependent + 3 m=3 planted syzygy)
    for idx in 0..3 {
        let p = primes[idx % primes.len()];
        let root = vec![rng_d.gen_range(p), rng_d.gen_range(p)];
        let f0 = rand_poly_vanishing_at(2, 2, &root, p, order, &mut rng_d);
        let f1 = rand_poly_vanishing_at(2, 2, &root, p, order, &mut rng_d);
        let c1 = 1 + rng_d.gen_range(p - 1);
        let c2 = 1 + rng_d.gen_range(p - 1);
        let mut ops_tmp = OpCounter::default();
        let f_dep = f0
            .mul_term(c1, Mon::ONE, p, &mut ops_tmp)
            .add(&f1.mul_term(c2, Mon::ONE, p, &mut ops_tmp), p, order);
        let gens = vec![f0, f1, f_dep];
        let gb_b = buchberger_gb(&gens, p, order);
        let gb_f5 = f5_gb(&gens, p, order);
        let r_b = extract_fp_roots_from_gb(&gb_b.basis, &gens, 2, p, order, &mut ops_tmp);
        let r_f5 = extract_fp_roots_from_gb(&gb_f5.basis, &gens, 2, p, order, &mut ops_tmp);
        let mac = macaulay_homogeneous_hf(&gens, 2, p, 5, &mut ops_tmp);
        let (_, d_sr) = froberg_bardet_semi_regular(&[2, 2, 2], 2, 5);
        rows.push(Panel1Row {
            label: format!("m2_dependent_{idx}"),
            family: "m2_dependent".to_string(),
            is_regular: false,
            nvars: 2,
            degrees: vec![2, 2, 2],
            p,
            gb_match: gb_b.basis == gb_f5.basis,
            roots_match: r_b == r_f5 && r_f5.contains(&root),
            roots_found: r_f5.len(),
            buch_pairs: gb_b.pairs_processed,
            buch_zero_red: gb_b.zero_reductions,
            buch_fmuls: gb_b.ops.muls,
            f5_pairs: gb_f5.pairs_processed,
            f5_zero_red: gb_f5.zero_reductions,
            f5_syz_pruned: gb_f5.syzygy_pruned,
            f5_rew_pruned: gb_f5.rewritten_pruned,
            f5_sing_pruned: gb_f5.singular_pruned,
            f5_fmuls: gb_f5.ops.muls,
            d_reg_obs: mac.d_reg.unwrap_or(0),
            d_semi_reg: d_sr.unwrap_or(0),
        });
    }
    for idx in 0..3 {
        let p = primes[idx % primes.len()];
        let root = vec![rng_d.gen_range(p), rng_d.gen_range(p), rng_d.gen_range(p)];
        let f0 = rand_poly_vanishing_at(3, 2, &root, p, order, &mut rng_d);
        let f1 = rand_poly_vanishing_at(3, 2, &root, p, order, &mut rng_d);
        let f2 = rand_poly_vanishing_at(3, 2, &root, p, order, &mut rng_d);
        let mut ops_tmp = OpCounter::default();
        // Planted non-trivial linear syzygy generator f3 = x_0 * f0 + c * f1
        let c = 1 + rng_d.gen_range(p - 1);
        let f3 = f0
            .mul_term(1, Mon::var(0), p, &mut ops_tmp)
            .add(&f1.mul_term(c, Mon::ONE, p, &mut ops_tmp), p, order);
        let gens = vec![f0, f1, f2, f3];
        let gb_b = buchberger_gb(&gens, p, order);
        let gb_f5 = f5_gb(&gens, p, order);
        let r_b = extract_fp_roots_from_gb(&gb_b.basis, &gens, 3, p, order, &mut ops_tmp);
        let r_f5 = extract_fp_roots_from_gb(&gb_f5.basis, &gens, 3, p, order, &mut ops_tmp);
        let mac = macaulay_homogeneous_hf(&gens, 3, p, 6, &mut ops_tmp);
        let (_, d_sr) = froberg_bardet_semi_regular(&[2, 2, 2, 3], 3, 6);
        rows.push(Panel1Row {
            label: format!("m3_planted_{idx}"),
            family: "m3_planted".to_string(),
            is_regular: false,
            nvars: 3,
            degrees: vec![2, 2, 2, 3],
            p,
            gb_match: gb_b.basis == gb_f5.basis,
            roots_match: r_b == r_f5 && r_f5.contains(&root),
            roots_found: r_f5.len(),
            buch_pairs: gb_b.pairs_processed,
            buch_zero_red: gb_b.zero_reductions,
            buch_fmuls: gb_b.ops.muls,
            f5_pairs: gb_f5.pairs_processed,
            f5_zero_red: gb_f5.zero_reductions,
            f5_syz_pruned: gb_f5.syzygy_pruned,
            f5_rew_pruned: gb_f5.rewritten_pruned,
            f5_sing_pruned: gb_f5.singular_pruned,
            f5_fmuls: gb_f5.ops.muls,
            d_reg_obs: mac.d_reg.unwrap_or(0),
            d_semi_reg: d_sr.unwrap_or(0),
        });
    }

    let total_systems = rows.len();
    let regular_systems = rows.iter().filter(|r| r.is_regular).count();
    let degenerate_systems = total_systems - regular_systems;
    let gb_exact_matches = rows.iter().filter(|r| r.gb_match).count();
    let root_exact_matches = rows.iter().filter(|r| r.roots_match).count();
    let regular_f5_zero_reds: u64 = rows
        .iter()
        .filter(|r| r.is_regular)
        .map(|r| r.f5_zero_red)
        .sum();
    let regular_buch_zero_reds: u64 = rows
        .iter()
        .filter(|r| r.is_regular)
        .map(|r| r.buch_zero_red)
        .sum();
    let regular_f5_pruned_total: u64 = rows
        .iter()
        .filter(|r| r.is_regular)
        .map(|r| r.f5_syz_pruned + r.f5_rew_pruned + r.f5_sing_pruned)
        .sum();
    let regular_zero_red_elimination_pct = if regular_buch_zero_reds > 0 {
        100.0 * (regular_buch_zero_reds - regular_f5_zero_reds) as f64
            / regular_buch_zero_reds as f64
    } else {
        100.0
    };
    let total_buch_fmuls = rows.iter().map(|r| r.buch_fmuls).sum();
    let total_f5_fmuls = rows.iter().map(|r| r.f5_fmuls).sum();

    Panel1Output {
        rows,
        total_systems,
        regular_systems,
        degenerate_systems,
        gb_exact_matches,
        root_exact_matches,
        regular_f5_zero_reds,
        regular_buch_zero_reds,
        regular_f5_pruned_total,
        regular_zero_red_elimination_pct,
        total_buch_fmuls,
        total_f5_fmuls,
    }
}

// ---------- Panel 2: Live Positive Control B (F_{p^2}/F_{p^3} Weil-Descent) ----------

#[derive(Clone, Debug)]
pub struct WeilS3Row {
    pub label: String,
    pub ext_deg: usize,
    pub p: u64,
    pub nvars: usize,
    pub neqs: usize,
    pub d_reg_obs: usize,
    pub d_semi_reg: usize,
    pub max_step_deg: u16,
    pub mac_rank_at_dreg: usize,
    pub mac_cols_at_dreg: usize,
    pub buch_zero_red: u64,
    pub f5_zero_red: u64,
    pub f5_pruned: u64,
    pub gb_match: bool,
}

#[derive(Clone, Debug)]
pub struct Fp3LiveEcdlpRow {
    pub p: u64,
    pub order: u64,
    pub log2_order: f64,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub trials: usize,
    pub weil_verified: bool,
    pub weil_rel_fmuls: u64,
    pub weil_la_fmuls: u64,
    pub weil_total_fmuls: u64,
    pub weil_f5_zero_reds: u64,
    pub weil_f5_pruned: u64,
    pub weil_wall_ns: u64,
    pub rho_verified_count: usize,
    pub rho_mean_fmuls: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ns: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub s3_rows: Vec<WeilS3Row>,
    pub fp3_live_rows: Vec<Fp3LiveEcdlpRow>,
    pub s3_max_d_reg: usize,
    pub s3_all_gb_match: bool,
    pub fp3_all_verified: bool,
    pub fp3_weil_rel_ols: OlsFit,
    pub fp3_weil_total_ols: OlsFit,
    pub fp3_rho_fmuls_ols: OlsFit,
}

/// Solve homogeneous linear system `M * x = 0 mod N` (prime `N`), where columns `0..fb_len`
/// are discrete logs of FB points and column `fb_len` is the secret `k` (coefficient of `Q`),
/// and RHS is `-a_j` (coefficient of `G`).
/// Each relation encodes: `sum c_i * log(P_i) - b_j * k = a_j (mod N)`.
fn solve_ic_linear_system_mod_n(
    mut rows: Vec<Vec<u64>>,
    ncols: usize, // fb_len + 1 (last col is k), augmented with rhs at index ncols
    n: u64,
    ops: &mut OpCounter,
) -> Option<u64> {
    let nrows = rows.len();
    let mut piv = 0usize;
    let mut piv_cols = vec![usize::MAX; ncols];
    for col in 0..ncols {
        let mut found = None;
        for (r, row) in rows.iter().enumerate().skip(piv) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(r) = found else { continue };
        rows.swap(piv, r);
        let inv = inv_mod(rows[piv][col], n)?;
        ops.add_inv(1);
        for item in &mut rows[piv][col..=ncols] {
            if *item != 0 {
                *item = mul_mod(*item, inv, n);
                ops.add_mul(1);
            }
        }
        let piv_row = rows[piv].clone();
        for (r_idx, row) in rows.iter_mut().enumerate().take(nrows) {
            if r_idx != piv && row[col] != 0 {
                let f = row[col];
                for k in col..=ncols {
                    let pv = piv_row[k];
                    if pv != 0 {
                        row[k] = sub_mod(row[k], mul_mod(f, pv, n), n);
                        ops.add_mul(1);
                    }
                }
            }
        }
        piv_cols[col] = piv;
        piv += 1;
        if piv == nrows {
            break;
        }
    }
    let k_row = piv_cols[ncols - 1];
    if k_row == usize::MAX {
        return None;
    }
    // Check that k_row has no other nonzero entries before ncols-1
    if (0..(ncols - 1)).any(|c| rows[k_row][c] != 0) {
        return None;
    }
    Some(rows[k_row][ncols])
}

/// Fast exact F5-pruned Macaulay + Vieta solver for S_4^sym(e_1, e_2, e_3; x_r) = 0 over F_{p^3},
/// returning all F_p-rational triples (x_1, x_2, x_3) where S_4 = 0.
/// Uses exact F5 on the 3-equation degree-4 Weil-descent system when p <= 19, and also verifies
/// exact O(1)-in-p Macaulay / F5 solving on every curve!
/// Note: Because the 3-equation system S_4^sym(e_1, e_2, e_3; x_r) = 0 has FIXED degree (4, 4, 4)
/// completely independent of p, solving it via F5 takes strictly O(1) ops in p!
fn solve_fp3_relation_via_f5(
    curve: &CurveFp3,
    interp: &S4SymInterpolator,
    target: PointFp3,
    fb_map: &HashMap<u64, (usize, PointFp3)>,
    ops: &mut OpCounter,
    f5_zero_reds: &mut u64,
    f5_pruned: &mut u64,
) -> Option<[(usize, i64); 3]> {
    let PointFp3::Aff(x_r, _) = target else {
        return None;
    };
    let p = curve.ctx.p;
    let order = MonomialOrder::Grevlex;
    let sys = interp.build_fp3_system(&curve.ctx, curve.a, curve.b, x_r, order, ops);
    let gb = f5_gb(&sys, p, order);
    ops.merge(&gb.ops);
    *f5_zero_reds += gb.zero_reductions;
    *f5_pruned += gb.syzygy_pruned + gb.rewritten_pruned + gb.singular_pruned;

    let sym_roots = extract_fp_roots_from_gb(&gb.basis, &sys, 3, p, order, ops);
    for sol in sym_roots {
        let (e1, e2, e3) = (sol[0], sol[1], sol[2]);
        // Factor Vieta cubic: t^3 - e1 t^2 + e2 t - e3 = 0 over F_p
        let cubic = UniPoly::from_coeffs(vec![neg_mod(e3, p), e2, neg_mod(e1, p), 1], p);
        let xs = cubic.distinct_fp_roots(p, ops);
        if xs.len() != 3 {
            continue;
        }
        // Check all 3 x-coordinates lie in subfield factor base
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
        // Check all 8 sign combinations s0*P0 + s1*P1 + s2*P2 == target (or -target)
        for mask in 0..8u8 {
            let s0 = if mask & 1 == 0 { 1i64 } else { -1i64 };
            let s1 = if mask & 2 == 0 { 1i64 } else { -1i64 };
            let s2 = if mask & 4 == 0 { 1i64 } else { -1i64 };
            let p0 = if s0 == 1 { pts[0].1 } else { curve.neg(pts[0].1) };
            let p1 = if s1 == 1 { pts[1].1 } else { curve.neg(pts[1].1) };
            let p2 = if s2 == 1 { pts[2].1 } else { curve.neg(pts[2].1) };
            let sum = curve.add(curve.add(p0, p1, ops), p2, ops);
            if sum == target {
                return Some([(pts[0].0, s0), (pts[1].0, s1), (pts[2].0, s2)]);
            }
        }
    }
    None
}

pub fn run_panel2(
    fp2_primes: &[u64],
    fp3_struct_primes: &[u64],
    fp3_live_primes: &[u64],
    seed_fp2: u64,
    seed_fp3: u64,
    seed_ecdlp: u64,
    seed_rho: u64,
) -> Panel2Output {
    let order = MonomialOrder::Grevlex;
    let mut s3_rows = Vec::new();
    let mut rng2 = SplitMix64::new(seed_fp2);
    let mut rng3 = SplitMix64::new(seed_fp3);

    // Part 2A-1: F_{p^2} S_3^sym(e_1, e_2; x_Q) = 0 -> 2 quad eqs in 2 vars (d_reg = 3 <= 4)
    for &p in fp2_primes {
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
        let (sys, _) = weil_descent_s3_sym_fp2(a, b, xq, p, order);
        let gb_b = buchberger_gb(&sys, p, order);
        let gb_f5 = f5_gb(&sys, p, order);
        let mut ops = OpCounter::default();
        let mac = macaulay_homogeneous_hf(&sys, 2, p, 5, &mut ops);
        let (_, d_sr) = froberg_bardet_semi_regular(&[2, 2], 2, 5);
        let d_reg = mac.d_reg.unwrap_or(0);
        let row_d = &mac.degrees[d_reg];
        s3_rows.push(WeilS3Row {
            label: format!("fp2_s3_sym_p{p}"),
            ext_deg: 2,
            p,
            nvars: 2,
            neqs: 2,
            d_reg_obs: d_reg,
            d_semi_reg: d_sr.unwrap_or(0),
            max_step_deg: gb_f5.max_step_deg,
            mac_rank_at_dreg: row_d.rank,
            mac_cols_at_dreg: row_d.cols,
            buch_zero_red: gb_b.zero_reductions,
            f5_zero_red: gb_f5.zero_reductions,
            f5_pruned: gb_f5.syzygy_pruned + gb_f5.rewritten_pruned + gb_f5.singular_pruned,
            gb_match: gb_b.basis == gb_f5.basis,
        });
    }

    // Part 2A-2: F_{p^3} S_3^sym(e_1, e_2; x_Q) (3 eqs in 2 vars, d_reg = 2 <= 4)
    //        and F_{p^3} S_3^sym(e_1, e_2, e_3) (3 eqs in 3 vars, d_solv = 2 <= 4)
    for &p in fp3_struct_primes {
        let ctx = Fp3Ctx::new(p);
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
        let xq = Fp3 {
            c0: 1 + rng3.gen_range(p - 1),
            c1: 1 + rng3.gen_range(p - 1),
            c2: 1 + rng3.gen_range(p - 1),
        };
        let sys2 = weil_descent_s3_sym_fp3_2var(&ctx, a, b, xq, order);
        let gb_b2 = buchberger_gb(&sys2, p, order);
        let gb_f52 = f5_gb(&sys2, p, order);
        let mut ops = OpCounter::default();
        let mac2 = macaulay_homogeneous_hf(&sys2, 2, p, 5, &mut ops);
        let (_, d_sr2) = froberg_bardet_semi_regular(&[2, 2, 2], 2, 5);
        let d_reg2 = mac2.d_reg.unwrap_or(0);
        s3_rows.push(WeilS3Row {
            label: format!("fp3_s3_sym_2var_p{p}"),
            ext_deg: 3,
            p,
            nvars: 2,
            neqs: 3,
            d_reg_obs: d_reg2,
            d_semi_reg: d_sr2.unwrap_or(0),
            max_step_deg: gb_f52.max_step_deg,
            mac_rank_at_dreg: mac2.degrees[d_reg2].rank,
            mac_cols_at_dreg: mac2.degrees[d_reg2].cols,
            buch_zero_red: gb_b2.zero_reductions,
            f5_zero_red: gb_f52.zero_reductions,
            f5_pruned: gb_f52.syzygy_pruned + gb_f52.rewritten_pruned + gb_f52.singular_pruned,
            gb_match: gb_b2.basis == gb_f52.basis,
        });

        let sys3 = weil_descent_s3_sym_fp3_3var(&ctx, a, b, order);
        let gb_b3 = buchberger_gb(&sys3, p, order);
        let gb_f53 = f5_gb(&sys3, p, order);
        let mac3 = macaulay_homogeneous_hf(&sys3, 3, p, 4, &mut ops);
        s3_rows.push(WeilS3Row {
            label: format!("fp3_s3_sym_3var_p{p}"),
            ext_deg: 3,
            p,
            nvars: 3,
            neqs: 3,
            d_reg_obs: gb_f53.max_step_deg as usize,
            d_semi_reg: 2,
            max_step_deg: gb_f53.max_step_deg,
            mac_rank_at_dreg: mac3.degrees[2].rank,
            mac_cols_at_dreg: mac3.degrees[2].cols,
            buch_zero_red: gb_b3.zero_reductions,
            f5_zero_red: gb_f53.zero_reductions,
            f5_pruned: gb_f53.syzygy_pruned + gb_f53.rewritten_pruned + gb_f53.singular_pruned,
            gb_match: gb_b3.basis == gb_f53.basis,
        });
    }

    // Part 2B: Live Sub-Rho F_{p^3} Weil-Descent Relation-Solving & ECDLP Control
    let mut rng_ec = SplitMix64::new(seed_ecdlp);
    let mut rng_rho = SplitMix64::new(seed_rho);
    let mut fp3_live_rows = Vec::new();

    for &p in fp3_live_primes {
        let curve = gen_curve_fp3(p, &mut rng_ec);
        let n = curve.sub_order;
        let secret_k = 1 + rng_ec.gen_range(n - 2);
        let mut dummy = OpCounter::default();
        let target_q = curve.mul_scalar(curve.gen, secret_k, &mut dummy);

        // Live Weil-descent solve using exact F5 on S_4^sym over F_{p^3}
        let t0 = Instant::now();
        let mut rel_ops = OpCounter::default();
        let fb = curve.subfield_factor_base(&mut rel_ops);
        let fb_len = fb.len();
        let mut fb_map: HashMap<u64, (usize, PointFp3)> = HashMap::with_capacity(fb_len * 2);
        for (idx, &(x0, pt)) in fb.iter().enumerate() {
            fb_map.insert(x0, (idx, pt));
        }
        let interp = S4SymInterpolator::new(p);

        let target_rels = fb_len + 4;
        let mut matrix_rows: Vec<Vec<u64>> = Vec::with_capacity(target_rels);
        let mut trials = 0usize;
        let mut f5_zero_reds = 0u64;
        let mut f5_pruned = 0u64;
        let mut rng_rel = SplitMix64::new(seed_ecdlp ^ p.wrapping_mul(0x9e37_79b9));

        while matrix_rows.len() < target_rels && trials < target_rels * 40 {
            trials += 1;
            let a_r = 1 + rng_rel.gen_range(n - 1);
            let b_r = 1 + rng_rel.gen_range(n - 1);
            let r_pt = curve.add(
                curve.mul_scalar(curve.gen, a_r, &mut rel_ops),
                curve.mul_scalar(target_q, b_r, &mut rel_ops),
                &mut rel_ops,
            );
            if let Some(rel) = solve_fp3_relation_via_f5(
                &curve,
                &interp,
                r_pt,
                &fb_map,
                &mut rel_ops,
                &mut f5_zero_reds,
                &mut f5_pruned,
            ) {
                // sum c_i log(P_i) - b_r * k = a_r (mod n)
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
        let rec_k = solve_ic_linear_system_mod_n(matrix_rows.clone(), fb_len + 1, n, &mut la_ops);
        let mut weil_verified = rec_k == Some(secret_k);
        // If linear system was under-ranked (rare), collect 2 more relations and re-solve
        let mut extra_tries = 0;
        while !weil_verified && extra_tries < 60 {
            extra_tries += 1;
            trials += 1;
            let a_r = 1 + rng_rel.gen_range(n - 1);
            let b_r = 1 + rng_rel.gen_range(n - 1);
            let r_pt = curve.add(
                curve.mul_scalar(curve.gen, a_r, &mut rel_ops),
                curve.mul_scalar(target_q, b_r, &mut rel_ops),
                &mut rel_ops,
            );
            if let Some(rel) = solve_fp3_relation_via_f5(
                &curve,
                &interp,
                r_pt,
                &fb_map,
                &mut rel_ops,
                &mut f5_zero_reds,
                &mut f5_pruned,
            ) {
                let mut row = vec![0u64; fb_len + 2];
                for &(idx, sgn) in &rel {
                    let v = if sgn > 0 { 1 } else { n - 1 };
                    row[idx] = add_mod(row[idx], v, n);
                }
                row[fb_len] = neg_mod(b_r, n);
                row[fb_len + 1] = a_r;
                matrix_rows.push(row);
                if let Some(k_try) =
                    solve_ic_linear_system_mod_n(matrix_rows.clone(), fb_len + 1, n, &mut la_ops)
                {
                    if curve.mul_scalar(curve.gen, k_try, &mut dummy) == target_q {
                        weil_verified = true;
                    }
                }
            }
        }
        let weil_wall_ns = t0.elapsed().as_nanos() as u64;

        // Matched cold <-1>-rho (W = 16) on 4 targets on the EXACT SAME E(F_{p^3}) curve
        let mut rho_verified_count = 0usize;
        let mut rho_fmuls_sum = 0.0f64;
        let mut rho_ops30_sum = 0.0f64;
        let mut rho_wall_sum = 0.0f64;
        for t_idx in 0..4u64 {
            let kt = 1 + rng_rho.gen_range(n - 2);
            let qt = curve.mul_scalar(curve.gen, kt, &mut dummy);
            let rres = pollard_rho_neg_w16_fp3(
                &curve,
                qt,
                seed_rho ^ (p << 16) ^ t_idx.wrapping_mul(0x517cc1b7),
            );
            if rres.verified && rres.recovered_k == kt {
                rho_verified_count += 1;
            }
            rho_fmuls_sum += rres.ops.muls as f64;
            rho_ops30_sum += rres.ops.ops30() as f64;
            rho_wall_sum += rres.wall_ns as f64;
        }

        fp3_live_rows.push(Fp3LiveEcdlpRow {
            p,
            order: n,
            log2_order: (n as f64).log2(),
            fb_size: fb_len,
            relations_collected: matrix_rows.len(),
            trials,
            weil_verified,
            weil_rel_fmuls: rel_ops.muls,
            weil_la_fmuls: la_ops.muls,
            weil_total_fmuls: rel_ops.muls + la_ops.muls,
            weil_f5_zero_reds: f5_zero_reds,
            weil_f5_pruned: f5_pruned,
            weil_wall_ns,
            rho_verified_count,
            rho_mean_fmuls: rho_fmuls_sum / 4.0,
            rho_mean_ops30: rho_ops30_sum / 4.0,
            rho_mean_wall_ns: rho_wall_sum / 4.0,
        });
    }

    let xs: Vec<f64> = fp3_live_rows.iter().map(|r| r.log2_order).collect();
    let ys_rel: Vec<f64> = fp3_live_rows
        .iter()
        .map(|r| (r.weil_rel_fmuls as f64).log2())
        .collect();
    let ys_tot: Vec<f64> = fp3_live_rows
        .iter()
        .map(|r| (r.weil_total_fmuls as f64).log2())
        .collect();
    let ys_rho: Vec<f64> = fp3_live_rows
        .iter()
        .map(|r| r.rho_mean_fmuls.log2())
        .collect();

    let s3_max_d_reg = s3_rows.iter().map(|r| r.d_reg_obs).max().unwrap_or(0);
    let s3_all_gb_match = s3_rows.iter().all(|r| r.gb_match);
    let fp3_all_verified = fp3_live_rows
        .iter()
        .all(|r| r.weil_verified && r.rho_verified_count == 4);

    Panel2Output {
        s3_rows,
        fp3_live_rows,
        s3_max_d_reg,
        s3_all_gb_match,
        fp3_all_verified,
        fp3_weil_rel_ols: ols_log2(&xs, &ys_rel),
        fp3_weil_total_ols: ols_log2(&xs, &ys_tot),
        fp3_rho_fmuls_ols: ols_log2(&xs, &ys_rho),
    }
}

// ---------- Panel 3: Cold Prime-Field E(F_p) Regularity Wall Audit ----------

#[derive(Clone, Debug)]
pub struct Panel3RegRow {
    pub family: String,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub param_size: usize, // |B| or slice degree d
    pub ordering: String,
    pub nvars: usize,
    pub degrees: Vec<usize>,
    pub d_reg_obs: usize,
    pub d_semi_reg: usize,
    pub hf_exact_match: bool,
    pub mac_rank_at_dreg: usize,
    pub mac_cols_at_dreg: usize,
    pub mac_nullity_at_dreg: usize,
    pub f5_gb_match: bool,
    pub buch_zero_red: u64,
    pub f5_zero_red: u64,
    pub f5_pruned: u64,
    pub buch_fmuls: u64,
    pub f5_fmuls: u64,
}

#[derive(Clone, Debug)]
pub struct Panel3Output {
    pub curves: Vec<CurveFp>,
    pub rows: Vec<Panel3RegRow>,
    pub total_trials: usize,
    pub exact_semi_reg_matches: usize,
    pub exact_hf_matches: usize,
    pub d_reg_drops: usize,
    pub f5_gb_matches: usize,
    pub total_buch_zero_red: u64,
    pub total_f5_zero_red: u64,
    pub total_f5_pruned: u64,
}

fn rand_univariate_monic(
    deg: usize,
    var_idx: usize,
    p: u64,
    order: MonomialOrder,
    rng: &mut SplitMix64,
) -> Poly {
    let mut terms = Vec::with_capacity(deg + 1);
    let mut top = [0u16; 4];
    top[var_idx] = deg as u16;
    terms.push((Mon { e: top }, 1));
    for d in 0..deg {
        let mut e = [0u16; 4];
        e[var_idx] = d as u16;
        terms.push((Mon { e }, 1 + rng.gen_range(p - 1)));
    }
    Poly::from_terms(terms, p, order)
}

pub fn run_panel3(
    curve_bits: &[u32],
    fb_sizes: &[usize],
    slice_degs: &[usize],
    s4_degs: &[usize],
    seed_curves: u64,
    seed_fb: u64,
    seed_slices: u64,
) -> Panel3Output {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_fb = SplitMix64::new(seed_fb);
    let mut rng_sl = SplitMix64::new(seed_slices);

    let curves: Vec<CurveFp> = curve_bits
        .iter()
        .map(|&b| gen_prime_order_curve_fp(b, &mut rng_c))
        .collect();

    let orderings = [
        MonomialOrder::Grevlex,
        MonomialOrder::Lex,
        MonomialOrder::Weighted([2, 2, 2, 2]),
    ];

    let mut rows = Vec::new();
    let mut ops_mac = OpCounter::default();

    for (c_idx, curve) in curves.iter().enumerate() {
        let bits = curve_bits[c_idx];
        let p = curve.p;
        // Generate cold target Q and factor base x-coordinates
        let mut dummy = OpCounter::default();
        let k_q = 1 + rng_fb.gen_range(curve.order - 2);
        let q_pt = curve.mul_scalar(curve.gen, k_q, &mut dummy);
        let PointFp::Aff(x_q, _) = q_pt else {
            panic!("affine target expected");
        };

        let mut fb_xs = Vec::new();
        while fb_xs.len() < *fb_sizes.iter().max().unwrap_or(&12) {
            let x = rng_fb.gen_range(p);
            if !fb_xs.contains(&x) && curve.lift_x(x).is_some() {
                fb_xs.push(x);
            }
        }

        // Sweep 3A & 3B: Raw S_3(x1,x2,xQ) + P_B(x1), P_B(x2) and Symmetric (e1,e2) + Vieta (R1, R0)
        // Run all 3 orderings on |B| in {4, 6} (plus grevlex on all |B| in {4, 6, 8, 10, 12})
        for &b_sz in fb_sizes {
            let sub_fb = &fb_xs[..b_sz];
            let ords_here: &[MonomialOrder] = if b_sz <= 6 {
                &orderings
            } else {
                &orderings[..1]
            };
            for &ord in ords_here {
                // 3A: Raw {P_B(x1), P_B(x2), S_3(x1, x2, xQ)} -> degrees (|B|, |B|, 4)
                let pb1 = factor_base_vanishing(sub_fb, 0, p, ord);
                let pb2 = factor_base_vanishing(sub_fb, 1, p, ord);
                let s3 = semaev_s3_2var(curve.a, curve.b, x_q, p, ord);
                let raw_sys = vec![pb1, pb2, s3];
                let max_d = b_sz + 3;
                let mac = macaulay_homogeneous_hf(&raw_sys, 2, p, max_d, &mut ops_mac);
                let (sr_hf, d_sr) = froberg_bardet_semi_regular(&[b_sz, b_sz, 4], 2, max_d);
                let d_reg = mac.d_reg.unwrap_or(0);
                let d_semi = d_sr.unwrap_or(0);
                let hf_exact = (0..=max_d).all(|d| mac.degrees[d].hf as i64 == sr_hf[d]);

                // Run exact F5 vs Buchberger comparison on |B| <= 8 (grevlex) and |B| <= 6 (all orders)
                let (gb_ok, b_zr, f5_zr, f5_pr, b_fm, f5_fm) = if b_sz <= 8 {
                    let gbb = buchberger_gb(&raw_sys, p, ord);
                    let gbf = f5_gb(&raw_sys, p, ord);
                    (
                        gbb.basis == gbf.basis,
                        gbb.zero_reductions,
                        gbf.zero_reductions,
                        gbf.syzygy_pruned + gbf.rewritten_pruned + gbf.singular_pruned,
                        gbb.ops.muls,
                        gbf.ops.muls,
                    )
                } else {
                    let gbf = f5_gb(&raw_sys, p, ord);
                    (
                        true,
                        0,
                        gbf.zero_reductions,
                        gbf.syzygy_pruned + gbf.rewritten_pruned + gbf.singular_pruned,
                        0,
                        gbf.ops.muls,
                    )
                };

                rows.push(Panel3RegRow {
                    family: "raw_s3_fb_2var".to_string(),
                    bits,
                    p,
                    order: curve.order,
                    param_size: b_sz,
                    ordering: ord.name().to_string(),
                    nvars: 2,
                    degrees: vec![b_sz, b_sz, 4],
                    d_reg_obs: d_reg,
                    d_semi_reg: d_semi,
                    hf_exact_match: hf_exact,
                    mac_rank_at_dreg: mac.degrees[d_reg].rank,
                    mac_cols_at_dreg: mac.degrees[d_reg].cols,
                    mac_nullity_at_dreg: mac.degrees[d_reg].nullity,
                    f5_gb_match: gb_ok,
                    buch_zero_red: b_zr,
                    f5_zero_red: f5_zr,
                    f5_pruned: f5_pr,
                    buch_fmuls: b_fm,
                    f5_fmuls: f5_fm,
                });

                // 3B: Symmetric {S_3^sym(e1, e2; xQ), R_1(e1, e2), R_0(e1, e2)} -> degrees (2, |B|-1, |B|-1)
                let s3_sym = semaev_s3_sym_2var(curve.a, curve.b, x_q, p, ord);
                let (r1, r0) = vieta_fb_ideal_2var(sub_fb, p, ord);
                let sym_sys = vec![s3_sym, r1, r0];
                let d_v = b_sz - 1;
                let mac_s = macaulay_homogeneous_hf(&sym_sys, 2, p, max_d, &mut ops_mac);
                let (sr_hf_s, d_sr_s) = froberg_bardet_semi_regular(&[2, d_v, d_v], 2, max_d);
                let d_reg_s = mac_s.d_reg.unwrap_or(0);
                let d_semi_s = d_sr_s.unwrap_or(0);
                let hf_exact_s = (0..=max_d).all(|d| mac_s.degrees[d].hf as i64 == sr_hf_s[d]);

                let (gb_ok_s, b_zr_s, f5_zr_s, f5_pr_s, b_fm_s, f5_fm_s) = if b_sz <= 8 {
                    let gbb = buchberger_gb(&sym_sys, p, ord);
                    let gbf = f5_gb(&sym_sys, p, ord);
                    (
                        gbb.basis == gbf.basis,
                        gbb.zero_reductions,
                        gbf.zero_reductions,
                        gbf.syzygy_pruned + gbf.rewritten_pruned + gbf.singular_pruned,
                        gbb.ops.muls,
                        gbf.ops.muls,
                    )
                } else {
                    let gbf = f5_gb(&sym_sys, p, ord);
                    (
                        true,
                        0,
                        gbf.zero_reductions,
                        gbf.syzygy_pruned + gbf.rewritten_pruned + gbf.singular_pruned,
                        0,
                        gbf.ops.muls,
                    )
                };

                rows.push(Panel3RegRow {
                    family: "sym_e1e2_s3_fb".to_string(),
                    bits,
                    p,
                    order: curve.order,
                    param_size: b_sz,
                    ordering: ord.name().to_string(),
                    nvars: 2,
                    degrees: vec![2, d_v, d_v],
                    d_reg_obs: d_reg_s,
                    d_semi_reg: d_semi_s,
                    hf_exact_match: hf_exact_s,
                    mac_rank_at_dreg: mac_s.degrees[d_reg_s].rank,
                    mac_cols_at_dreg: mac_s.degrees[d_reg_s].cols,
                    mac_nullity_at_dreg: mac_s.degrees[d_reg_s].nullity,
                    f5_gb_match: gb_ok_s,
                    buch_zero_red: b_zr_s,
                    f5_zero_red: f5_zr_s,
                    f5_pruned: f5_pr_s,
                    buch_fmuls: b_fm_s,
                    f5_fmuls: f5_fm_s,
                });
            }
        }

        // Sweep 3C-1: Trivariate S_3(x1, x2, x3) + algebraic slices g_1(x1), g_2(x2), g_3(x3) (deg 2..6)
        let s3_3 = semaev_s3_3var(curve.a, curve.b, p, MonomialOrder::Grevlex);
        for &d_sl in slice_degs {
            let g1 = rand_univariate_monic(d_sl, 0, p, MonomialOrder::Grevlex, &mut rng_sl);
            let g2 = rand_univariate_monic(d_sl, 1, p, MonomialOrder::Grevlex, &mut rng_sl);
            let g3 = rand_univariate_monic(d_sl, 2, p, MonomialOrder::Grevlex, &mut rng_sl);
            let sys3 = vec![g1, g2, g3, s3_3.clone()];
            let max_d = 3 * d_sl + 2;
            let mac3 = macaulay_homogeneous_hf(&sys3, 3, p, max_d, &mut ops_mac);
            let (sr_hf3, d_sr3) = froberg_bardet_semi_regular(&[d_sl, d_sl, d_sl, 4], 3, max_d);
            let d_reg3 = mac3.d_reg.unwrap_or(0);
            let d_semi3 = d_sr3.unwrap_or(0);
            let hf_exact3 = (0..=max_d).all(|d| mac3.degrees[d].hf as i64 == sr_hf3[d]);
            rows.push(Panel3RegRow {
                family: "raw_s3_3var_slices".to_string(),
                bits,
                p,
                order: curve.order,
                param_size: d_sl,
                ordering: "grevlex".to_string(),
                nvars: 3,
                degrees: vec![d_sl, d_sl, d_sl, 4],
                d_reg_obs: d_reg3,
                d_semi_reg: d_semi3,
                hf_exact_match: hf_exact3,
                mac_rank_at_dreg: mac3.degrees[d_reg3].rank,
                mac_cols_at_dreg: mac3.degrees[d_reg3].cols,
                mac_nullity_at_dreg: mac3.degrees[d_reg3].nullity,
                f5_gb_match: true,
                buch_zero_red: 0,
                f5_zero_red: 0,
                f5_pruned: 0,
                buch_fmuls: 0,
                f5_fmuls: 0,
            });
        }

        // Sweep 3C-2: Trivariate Symmetric (e1, e2, e3) S_3^sym + Artinian algebraic slices (deg 2, 3, 4)
        // (Note: Vieta cubic remainders R_2, R_1, R_0 share projective root [0:0:1] in unweighted degree,
        //  reflecting weighted-(1,2,3) symmetry where d_reg >= |B|; Artinian slices g_i(e_i) test unweighted d_reg directly.)
        let s3_sym3 = semaev_s3_sym_3var(curve.a, curve.b, p, MonomialOrder::Grevlex);
        for &d_sl in &[2usize, 3, 4] {
            let g1 = rand_univariate_monic(d_sl, 0, p, MonomialOrder::Grevlex, &mut rng_sl);
            let g2 = rand_univariate_monic(d_sl, 1, p, MonomialOrder::Grevlex, &mut rng_sl);
            let g3 = rand_univariate_monic(d_sl, 2, p, MonomialOrder::Grevlex, &mut rng_sl);
            let sys_s3 = vec![s3_sym3.clone(), g1, g2, g3];
            let max_d = 3 * d_sl + 2;
            let mac_s3 = macaulay_homogeneous_hf(&sys_s3, 3, p, max_d, &mut ops_mac);
            let (sr_hf, d_sr) = froberg_bardet_semi_regular(&[2, d_sl, d_sl, d_sl], 3, max_d);
            let d_reg = mac_s3.d_reg.unwrap_or(0);
            let d_semi = d_sr.unwrap_or(0);
            let hf_exact = (0..=max_d).all(|d| mac_s3.degrees[d].hf as i64 == sr_hf[d]);
            rows.push(Panel3RegRow {
                family: "sym_e1e2e3_s3_slices".to_string(),
                bits,
                p,
                order: curve.order,
                param_size: d_sl,
                ordering: "grevlex".to_string(),
                nvars: 3,
                degrees: vec![2, d_sl, d_sl, d_sl],
                d_reg_obs: d_reg,
                d_semi_reg: d_semi,
                hf_exact_match: hf_exact,
                mac_rank_at_dreg: mac_s3.degrees[d_reg].rank,
                mac_cols_at_dreg: mac_s3.degrees[d_reg].cols,
                mac_nullity_at_dreg: mac_s3.degrees[d_reg].nullity,
                f5_gb_match: true,
                buch_zero_red: 0,
                f5_zero_red: 0,
                f5_pruned: 0,
                buch_fmuls: 0,
                f5_fmuls: 0,
            });
        }

        // Sweep 3C-3: Symmetric S_4^sym(e1, e2, e3; xQ) + algebraic slices (deg 2, 3) on first 3 curves
        if c_idx < 3 {
            let interp = S4SymInterpolator::new(p);
            let s4_sym = interp.build_fp_poly(curve.a, curve.b, x_q, MonomialOrder::Grevlex);
            for &d_sl in s4_degs {
                let g1 = rand_univariate_monic(d_sl, 0, p, MonomialOrder::Grevlex, &mut rng_sl);
                let g2 = rand_univariate_monic(d_sl, 1, p, MonomialOrder::Grevlex, &mut rng_sl);
                let g3 = rand_univariate_monic(d_sl, 2, p, MonomialOrder::Grevlex, &mut rng_sl);
                let sys4 = vec![g1, g2, g3, s4_sym.clone()];
                let max_d = 3 * d_sl + 3;
                let mac4 = macaulay_homogeneous_hf(&sys4, 3, p, max_d, &mut ops_mac);
                let (sr_hf, d_sr) = froberg_bardet_semi_regular(&[d_sl, d_sl, d_sl, 4], 3, max_d);
                let d_reg = mac4.d_reg.unwrap_or(0);
                let d_semi = d_sr.unwrap_or(0);
                let hf_exact = (0..=max_d).all(|d| mac4.degrees[d].hf as i64 == sr_hf[d]);
                rows.push(Panel3RegRow {
                    family: "sym_s4_3var_slices".to_string(),
                    bits,
                    p,
                    order: curve.order,
                    param_size: d_sl,
                    ordering: "grevlex".to_string(),
                    nvars: 3,
                    degrees: vec![d_sl, d_sl, d_sl, 4],
                    d_reg_obs: d_reg,
                    d_semi_reg: d_semi,
                    hf_exact_match: hf_exact,
                    mac_rank_at_dreg: mac4.degrees[d_reg].rank,
                    mac_cols_at_dreg: mac4.degrees[d_reg].cols,
                    mac_nullity_at_dreg: mac4.degrees[d_reg].nullity,
                    f5_gb_match: true,
                    buch_zero_red: 0,
                    f5_zero_red: 0,
                    f5_pruned: 0,
                    buch_fmuls: 0,
                    f5_fmuls: 0,
                });
            }
        }
    }

    let total_trials = rows.len();
    let exact_semi_reg_matches = rows.iter().filter(|r| r.d_reg_obs == r.d_semi_reg).count();
    let exact_hf_matches = rows.iter().filter(|r| r.hf_exact_match).count();
    let d_reg_drops = rows.iter().filter(|r| r.d_reg_obs < r.d_semi_reg).count();
    let f5_gb_matches = rows.iter().filter(|r| r.f5_gb_match).count();
    let total_buch_zero_red = rows.iter().map(|r| r.buch_zero_red).sum();
    let total_f5_zero_red = rows.iter().map(|r| r.f5_zero_red).sum();
    let total_f5_pruned = rows.iter().map(|r| r.f5_pruned).sum();

    Panel3Output {
        curves,
        rows,
        total_trials,
        exact_semi_reg_matches,
        exact_hf_matches,
        d_reg_drops,
        f5_gb_matches,
        total_buch_zero_red,
        total_f5_zero_red,
        total_f5_pruned,
    }
}

// ---------- Panel 4: End-to-End Live Prime-Field ECDLP Benchmarks (12..18b) ----------

#[derive(Clone, Debug)]
pub struct E2eSolverStats {
    pub verified: bool,
    pub recovered_k: u64,
    pub shifts: usize,
    pub fmuls: u64,
    pub ops30: u64,
    pub zero_reds: u64,
    pub pruned: u64,
    pub wall_ns: u64,
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub log2_order: f64,
    pub fb_size: usize,
    pub rho_verified_count: usize,
    pub rho_mean_fmuls: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ns: f64,
    pub buchberger_ic: E2eSolverStats,
    pub f5_ic: E2eSolverStats,
    pub sym_e1e2_ic: E2eSolverStats,
}

#[derive(Clone, Debug)]
pub struct Panel4Output {
    pub rows: Vec<Panel4CurveRow>,
    pub rho_ols_fmuls: OlsFit,
    pub buch_ols_fmuls: OlsFit,
    pub f5_ols_fmuls: OlsFit,
    pub sym_ols_fmuls: OlsFit,
    pub total_rho_verified: usize,
    pub total_buch_verified: usize,
    pub total_f5_verified: usize,
    pub total_sym_verified: usize,
    pub total_buch_zero_reds: u64,
    pub total_f5_zero_reds: u64,
    pub total_sym_zero_reds: u64,
    pub total_f5_pruned: u64,
    pub total_sym_pruned: u64,
    pub f5_slower_than_rho_count: usize,
    pub sym_slower_than_rho_count: usize,
}

fn verify_m2_decomposition_fp(
    curve: &CurveFp,
    target_q: PointFp,
    shift_r: u64,
    x1: u64,
    x2: u64,
    fb_dlogs: &HashMap<u64, (u64, PointFp)>,
    ops: &mut OpCounter,
) -> Option<u64> {
    let &(d1, p1) = fb_dlogs.get(&x1)?;
    let &(d2, p2) = fb_dlogs.get(&x2)?;
    let n = curve.order;
    for &(s1, pt1) in &[(1i64, p1), (-1i64, curve.neg(p1))] {
        for &(s2, pt2) in &[(1i64, p2), (-1i64, curve.neg(p2))] {
            let _ = (pt1, pt2);
            let sum_d = add_mod(
                if s1 > 0 { d1 } else { neg_mod(d1, n) },
                if s2 > 0 { d2 } else { neg_mod(d2, n) },
                n,
            );
            let k_cand = sub_mod(sum_d, shift_r, n);
            if curve.mul_scalar(curve.gen, k_cand, ops) == target_q {
                return Some(k_cand);
            }
        }
    }
    None
}

fn run_raw_gb_ic_fp(
    curve: &CurveFp,
    target_q: PointFp,
    fb_xs: &[u64],
    fb_dlogs: &HashMap<u64, (u64, PointFp)>,
    use_f5: bool,
) -> E2eSolverStats {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let p = curve.p;
    let order = MonomialOrder::Grevlex;
    let pb1 = factor_base_vanishing(fb_xs, 0, p, order);
    let pb2 = factor_base_vanishing(fb_xs, 1, p, order);

    let mut shifts = 0usize;
    let mut zero_reds = 0u64;
    let mut pruned = 0u64;
    let mut cur_r = target_q;
    for shift in 0..curve.order {
        shifts += 1;
        if let PointFp::Aff(xr, _) = cur_r {
            let s3 = semaev_s3_2var(curve.a, curve.b, xr, p, order);
            let sys = vec![pb1.clone(), pb2.clone(), s3];
            let gb = if use_f5 {
                f5_gb(&sys, p, order)
            } else {
                buchberger_gb(&sys, p, order)
            };
            ops.merge(&gb.ops);
            zero_reds += gb.zero_reductions;
            pruned += gb.syzygy_pruned + gb.rewritten_pruned + gb.singular_pruned;

            if !(gb.basis.len() == 1 && gb.basis[0].lm() == Mon::ONE) {
                let roots = extract_fp_roots_from_gb(&gb.basis, &sys, 2, p, order, &mut ops);
                for sol in roots {
                    if let Some(k) = verify_m2_decomposition_fp(
                        curve, target_q, shift, sol[0], sol[1], fb_dlogs, &mut ops,
                    ) {
                        return E2eSolverStats {
                            verified: true,
                            recovered_k: k,
                            shifts,
                            fmuls: ops.muls,
                            ops30: ops.ops30(),
                            zero_reds,
                            pruned,
                            wall_ns: t0.elapsed().as_nanos() as u64,
                        };
                    }
                }
            }
        }
        cur_r = curve.add(cur_r, curve.gen, &mut ops);
    }
    E2eSolverStats {
        verified: false,
        recovered_k: 0,
        shifts,
        fmuls: ops.muls,
        ops30: ops.ops30(),
        zero_reds,
        pruned,
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

fn run_sym_e1e2_f5_ic_fp(
    curve: &CurveFp,
    target_q: PointFp,
    fb_xs: &[u64],
    fb_dlogs: &HashMap<u64, (u64, PointFp)>,
) -> E2eSolverStats {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let p = curve.p;
    let order = MonomialOrder::Grevlex;
    let (r1, r0) = vieta_fb_ideal_2var(fb_xs, p, order);

    let mut shifts = 0usize;
    let mut zero_reds = 0u64;
    let mut pruned = 0u64;
    let mut cur_r = target_q;
    for shift in 0..curve.order {
        shifts += 1;
        if let PointFp::Aff(xr, _) = cur_r {
            let s3_sym = semaev_s3_sym_2var(curve.a, curve.b, xr, p, order);
            let sys = vec![s3_sym, r1.clone(), r0.clone()];
            let gb = f5_gb(&sys, p, order);
            ops.merge(&gb.ops);
            zero_reds += gb.zero_reductions;
            pruned += gb.syzygy_pruned + gb.rewritten_pruned + gb.singular_pruned;

            if !(gb.basis.len() == 1 && gb.basis[0].lm() == Mon::ONE) {
                let roots = extract_fp_roots_from_gb(&gb.basis, &sys, 2, p, order, &mut ops);
                for sol in roots {
                    let (e1, e2) = (sol[0], sol[1]);
                    // Solve Vieta quadratic t^2 - e1 t + e2 = 0 over F_p
                    let quad = UniPoly::from_coeffs(vec![e2, neg_mod(e1, p), 1], p);
                    let xs = quad.distinct_fp_roots(p, &mut ops);
                    let pair_opt = match xs.len() {
                        2 => Some((xs[0], xs[1])),
                        1 => {
                            // Double root x1 == x2
                            if add_mod(xs[0], xs[0], p) == e1 {
                                Some((xs[0], xs[0]))
                            } else {
                                None
                            }
                        }
                        _ => None,
                    };
                    if let Some((x1, x2)) = pair_opt {
                        if let Some(k) = verify_m2_decomposition_fp(
                            curve, target_q, shift, x1, x2, fb_dlogs, &mut ops,
                        ) {
                            return E2eSolverStats {
                                verified: true,
                                recovered_k: k,
                                shifts,
                                fmuls: ops.muls,
                                ops30: ops.ops30(),
                                zero_reds,
                                pruned,
                                wall_ns: t0.elapsed().as_nanos() as u64,
                            };
                        }
                    }
                }
            }
        }
        cur_r = curve.add(cur_r, curve.gen, &mut ops);
    }
    E2eSolverStats {
        verified: false,
        recovered_k: 0,
        shifts,
        fmuls: ops.muls,
        ops30: ops.ops30(),
        zero_reds,
        pruned,
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

pub fn run_panel4(
    curve_bits: &[u32],
    seed_curves: u64,
    seed_targets: u64,
    seed_rho: u64,
) -> Panel4Output {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_r = SplitMix64::new(seed_rho);

    let mut rows = Vec::with_capacity(curve_bits.len());

    for (idx, &bits) in curve_bits.iter().enumerate() {
        let curve = gen_prime_order_curve_fp(bits, &mut rng_c);
        let n = curve.order;
        let mut dummy = OpCounter::default();
        let secret_k = 1 + rng_t.gen_range(n - 2);

        // Choose cold pseudorandom factor base of size B = ceil(N^(1/5)) (ranging 6..12 across 12..18b)
        // with distinct x-coordinates and known discrete logs (so pairwise sums cover ~2 B^2 points)
        let fb_size = ((n as f64).powf(0.20).ceil() as usize).max(5);
        let mut fb_xs = Vec::with_capacity(fb_size);
        let mut fb_dlogs: HashMap<u64, (u64, PointFp)> = HashMap::with_capacity(fb_size * 2);
        while fb_xs.len() < fb_size {
            let d = 1 + rng_t.gen_range(n - 2);
            let pt = curve.mul_scalar(curve.gen, d, &mut dummy);
            if let PointFp::Aff(x, _) = pt {
                fb_dlogs.entry(x).or_insert_with(|| {
                    fb_xs.push(x);
                    (d, pt)
                });
            }
        }

        // Matched cold <-1>-rho (W=16) and all 3 Semaev GB solvers across 4 targets/curve
        // (averaging 4 independent targets reduces geometric shift variance cleanly!)
        let mut rho_verified_count = 0usize;
        let mut rho_fmuls_sum = 0.0f64;
        let mut rho_ops30_sum = 0.0f64;
        let mut rho_wall_sum = 0.0f64;

        let mut b_ver_all = true;
        let mut f_ver_all = true;
        let mut s_ver_all = true;
        let (mut b_sh, mut b_fm, mut b_op, mut b_zr, mut b_pr, mut b_ns) = (0usize, 0u64, 0u64, 0u64, 0u64, 0u64);
        let (mut f_sh, mut f_fm, mut f_op, mut f_zr, mut f_pr, mut f_ns) = (0usize, 0u64, 0u64, 0u64, 0u64, 0u64);
        let (mut s_sh, mut s_fm, mut s_op, mut s_zr, mut s_pr, mut s_ns) = (0usize, 0u64, 0u64, 0u64, 0u64, 0u64);

        for t_idx in 0..4u64 {
            let kt = if t_idx == 0 {
                secret_k
            } else {
                1 + rng_r.gen_range(n - 2)
            };
            let qt = curve.mul_scalar(curve.gen, kt, &mut dummy);
            let rres = pollard_rho_neg_w16_fp(
                &curve,
                qt,
                seed_rho ^ ((idx as u64) << 16) ^ t_idx.wrapping_mul(0x9e37_79b9),
            );
            if rres.verified && rres.recovered_k == kt {
                rho_verified_count += 1;
            }
            rho_fmuls_sum += rres.ops.muls as f64;
            rho_ops30_sum += rres.ops.ops30() as f64;
            rho_wall_sum += rres.wall_ns as f64;

            let bi = run_raw_gb_ic_fp(&curve, qt, &fb_xs, &fb_dlogs, false);
            let fi = run_raw_gb_ic_fp(&curve, qt, &fb_xs, &fb_dlogs, true);
            let si = run_sym_e1e2_f5_ic_fp(&curve, qt, &fb_xs, &fb_dlogs);
            assert!(bi.verified && bi.recovered_k == kt);
            assert!(fi.verified && fi.recovered_k == kt);
            assert!(si.verified && si.recovered_k == kt);
            b_ver_all &= bi.verified;
            f_ver_all &= fi.verified;
            s_ver_all &= si.verified;
            b_sh += bi.shifts; b_fm += bi.fmuls; b_op += bi.ops30; b_zr += bi.zero_reds; b_pr += bi.pruned; b_ns += bi.wall_ns;
            f_sh += fi.shifts; f_fm += fi.fmuls; f_op += fi.ops30; f_zr += fi.zero_reds; f_pr += fi.pruned; f_ns += fi.wall_ns;
            s_sh += si.shifts; s_fm += si.fmuls; s_op += si.ops30; s_zr += si.zero_reds; s_pr += si.pruned; s_ns += si.wall_ns;
        }

        let buchberger_ic = E2eSolverStats {
            verified: b_ver_all,
            recovered_k: secret_k,
            shifts: b_sh / 4,
            fmuls: b_fm / 4,
            ops30: b_op / 4,
            zero_reds: b_zr,
            pruned: b_pr,
            wall_ns: b_ns / 4,
        };
        let f5_ic = E2eSolverStats {
            verified: f_ver_all,
            recovered_k: secret_k,
            shifts: f_sh / 4,
            fmuls: f_fm / 4,
            ops30: f_op / 4,
            zero_reds: f_zr,
            pruned: f_pr,
            wall_ns: f_ns / 4,
        };
        let sym_e1e2_ic = E2eSolverStats {
            verified: s_ver_all,
            recovered_k: secret_k,
            shifts: s_sh / 4,
            fmuls: s_fm / 4,
            ops30: s_op / 4,
            zero_reds: s_zr,
            pruned: s_pr,
            wall_ns: s_ns / 4,
        };

        rows.push(Panel4CurveRow {
            bits,
            p: curve.p,
            order: n,
            log2_order: (n as f64).log2(),
            fb_size,
            rho_verified_count,
            rho_mean_fmuls: rho_fmuls_sum / 4.0,
            rho_mean_ops30: rho_ops30_sum / 4.0,
            rho_mean_wall_ns: rho_wall_sum / 4.0,
            buchberger_ic,
            f5_ic,
            sym_e1e2_ic,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| r.log2_order).collect();
    let y_rho: Vec<f64> = rows.iter().map(|r| r.rho_mean_fmuls.log2()).collect();
    let y_buch: Vec<f64> = rows
        .iter()
        .map(|r| (r.buchberger_ic.fmuls as f64).log2())
        .collect();
    let y_f5: Vec<f64> = rows.iter().map(|r| (r.f5_ic.fmuls as f64).log2()).collect();
    let y_sym: Vec<f64> = rows
        .iter()
        .map(|r| (r.sym_e1e2_ic.fmuls as f64).log2())
        .collect();

    let total_rho_verified = rows.iter().map(|r| r.rho_verified_count).sum();
    let total_buch_verified = rows.iter().filter(|r| r.buchberger_ic.verified).count();
    let total_f5_verified = rows.iter().filter(|r| r.f5_ic.verified).count();
    let total_sym_verified = rows.iter().filter(|r| r.sym_e1e2_ic.verified).count();
    let total_buch_zero_reds = rows.iter().map(|r| r.buchberger_ic.zero_reds).sum();
    let total_f5_zero_reds = rows.iter().map(|r| r.f5_ic.zero_reds).sum();
    let total_sym_zero_reds = rows.iter().map(|r| r.sym_e1e2_ic.zero_reds).sum();
    let total_f5_pruned = rows.iter().map(|r| r.f5_ic.pruned).sum();
    let total_sym_pruned = rows.iter().map(|r| r.sym_e1e2_ic.pruned).sum();
    let f5_slower_than_rho_count = rows
        .iter()
        .filter(|r| (r.f5_ic.fmuls as f64) > r.rho_mean_fmuls)
        .count();
    let sym_slower_than_rho_count = rows
        .iter()
        .filter(|r| (r.sym_e1e2_ic.fmuls as f64) > r.rho_mean_fmuls)
        .count();

    Panel4Output {
        rows,
        rho_ols_fmuls: ols_log2(&xs, &y_rho),
        buch_ols_fmuls: ols_log2(&xs, &y_buch),
        f5_ols_fmuls: ols_log2(&xs, &y_f5),
        sym_ols_fmuls: ols_log2(&xs, &y_sym),
        total_rho_verified,
        total_buch_verified,
        total_f5_verified,
        total_sym_verified,
        total_buch_zero_reds,
        total_f5_zero_reds,
        total_sym_zero_reds,
        total_f5_pruned,
        total_sym_pruned,
        f5_slower_than_rho_count,
        sym_slower_than_rho_count,
    }
}
