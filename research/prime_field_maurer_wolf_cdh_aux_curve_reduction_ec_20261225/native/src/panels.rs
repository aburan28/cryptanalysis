use crate::ec::{
    explicit_aux_dlog, explicit_lift_to_aux, find_primitive_root, find_smooth_aux_curve,
    generate_prime_order_curve, legendre, max_prime_factor, mod_add, mod_mul, mod_sub, AuxCurve,
    Point, PrimeOrderCurve, SplitMix64,
};
use crate::maurer::{
    cdh_from_sqdh, maurer_direct_mult_solve, maurer_wolf_solve_aux_curve, CdhOracle,
    ColdCoordCdhProxy, IdealCdhOracle, IdealSqdhOracle, SqdhOracle,
};
use crate::rho::pollard_rho_w16_neg;
use crate::stats::{auc_z_score, binary_match_z, mi_miller_madow_bits, ols_fit, pearson_r_and_z, roc_auc};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub experiment_id: String,
    pub smooth_bound_qmax: u64,
    pub s_p1_curves: u64,
    pub s_p1_aux: u64,
    pub s_p1_targets: u64,
    pub s_p1_rho: u64,
    pub s_p2a_pairs: u64,
    pub s_p2b_curves: u64,
    pub s_p2b_targets: u64,
    pub s_p3_curves: u64,
    pub s_p3_aux: u64,
    pub s_p3a_targets: u64,
    pub s_p3b_targets: u64,
    pub s_p4_targets: u64,
    pub s_p4_walks: u64,
    pub p1_bits: Vec<u32>,
    pub p2a_pairs_per_curve: usize,
    pub p2b_bits: Vec<u32>,
    pub p3_bits: Vec<u32>,
    pub p3_targets_per_curve: usize,
    pub p3_mi_bins: usize,
    pub p3_z_threshold: f64,
    pub p4_targets_per_curve: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_n: u64,
    pub n_mod_4: u64,
    pub nm1_qmax: u64,
    pub aux_a: u64,
    pub aux_b: u64,
    pub aux_order_m: u64,
    pub aux_qmax: u64,
    pub aux_candidates: u64,
    pub aux_search_ms: f64,
    pub shift_c: u64,
    pub cdh_queries: u64,
    pub solved: bool,
    pub matched_rho_ops: u64,
    pub matched_rho_solved: bool,
    pub speedup_rho_over_cdh: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub total_curves: usize,
    pub verified_count: usize,
    pub nonsmooth_nm1_count: usize,
    pub n_mod4_1_count: usize,
    pub n_mod4_3_count: usize,
    pub max_aux_qmax: u64,
    pub mean_cdh_queries: f64,
    pub cdh_query_ols: f64,
    pub cdh_query_ols_ci95_lo: f64,
    pub cdh_query_ols_ci95_hi: f64,
    pub cdh_query_r2: f64,
    pub matched_rho_verified: usize,
    pub matched_rho_ols: f64,
    pub matched_rho_ols_ci95_lo: f64,
    pub matched_rho_ols_ci95_hi: f64,
    pub mean_speedup_20b: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2ASummary {
    pub total_curves: usize,
    pub pairs_per_curve: usize,
    pub total_pairs: usize,
    pub cdh_from_sqdh_exact: usize,
    pub sqdh_from_cdh_exact: usize,
    pub total_sqdh_calls: u64,
    pub sqdh_calls_per_cdh: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2BRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub nm1_qmax: u64,
    pub prim_root: u64,
    pub cdh_queries: u64,
    pub solved: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2BSummary {
    pub total_curves: usize,
    pub verified_count: usize,
    pub max_nm1_qmax: u64,
    pub mean_cdh_queries: f64,
    pub cdh_query_ols: f64,
    pub cdh_query_ols_ci95_lo: f64,
    pub cdh_query_ols_ci95_hi: f64,
    pub cdh_query_r2: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3ARow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub aux_found: bool,
    pub aux_order_m: u64,
    pub aux_qmax: u64,
    pub aux_candidates: u64,
    pub aux_search_ms: f64,
    pub exact_hits_x2: usize,
    pub exact_hits_rhs: usize,
    pub exact_hits_xy: usize,
    pub auc_x2_vs_lsb_sq: f64,
    pub z_x2_vs_lsb_sq: f64,
    pub mi_x2_vs_lsb_sq: f64,
    pub auc_x_vs_qr_lift: f64,
    pub z_x_vs_qr_lift: f64,
    pub mi_x_vs_qr_lift: f64,
    pub leg_match_rate_qr_lift: f64,
    pub z_leg_vs_qr_lift: f64,
    pub lsb_x2_match_rate: f64,
    pub z_lsb_x2_vs_lsb_sq: f64,
    pub cold_mw_solved: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3ASummary {
    pub total_curves: usize,
    pub total_targets: usize,
    pub aux_found_count: usize,
    pub max_aux_qmax: u64,
    pub mean_aux_search_ms: f64,
    pub max_aux_search_ms: f64,
    pub total_aux_search_ms: f64,
    pub mean_aux_candidates: f64,
    pub total_exact_hits_x2: usize,
    pub total_exact_hits_rhs: usize,
    pub total_exact_hits_xy: usize,
    pub exact_hit_leaking_curves: usize,
    pub mean_auc_x2_vs_lsb_sq: f64,
    pub mean_mi_x2_vs_lsb_sq: f64,
    pub max_abs_z_x2_vs_lsb_sq: f64,
    pub pooled_z_x2_vs_lsb_sq: f64,
    pub mean_auc_x_vs_qr_lift: f64,
    pub mean_mi_x_vs_qr_lift: f64,
    pub max_abs_z_x_vs_qr_lift: f64,
    pub pooled_z_x_vs_qr_lift: f64,
    pub max_abs_z_leg_vs_qr_lift: f64,
    pub pooled_z_leg_vs_qr_lift: f64,
    pub max_abs_z_lsb_x2_vs_lsb_sq: f64,
    pub pooled_z_lsb_x2_vs_lsb_sq: f64,
    pub leaking_curves_lsb_sq: usize,
    pub leaking_curves_qr_lift: usize,
    pub cold_mw_solved_count: usize,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3BRow {
    pub idx: usize,
    pub bits: u32,
    pub order_n: u64,
    pub aux_order_m: u64,
    pub dlogs_computed: usize,
    pub auc_uvis_vs_msb_k: f64,
    pub z_uvis_vs_msb_k: f64,
    pub mi_uvis_vs_msb_k: f64,
    pub auc_uvis_vs_lsb_k: f64,
    pub z_uvis_vs_lsb_k: f64,
    pub pearson_r_uvis_k: f64,
    pub z_pearson_uvis_k: f64,
    pub direct_solves: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3BSummary {
    pub total_curves: usize,
    pub total_targets: usize,
    pub explicit_dlogs_computed: usize,
    pub mean_auc_uvis_vs_msb_k: f64,
    pub mean_mi_uvis_vs_msb_k: f64,
    pub max_abs_z_uvis_vs_msb_k: f64,
    pub pooled_z_uvis_vs_msb_k: f64,
    pub mean_auc_uvis_vs_lsb_k: f64,
    pub max_abs_z_uvis_vs_lsb_k: f64,
    pub mean_pearson_r_uvis_k: f64,
    pub max_abs_z_pearson_uvis_k: f64,
    pub pooled_z_pearson_uvis_k: f64,
    pub leaking_curves_count: usize,
    pub cold_coord_aux_solves: usize,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4Row {
    pub idx: usize,
    pub bits: u32,
    pub order_n: u64,
    pub targets: usize,
    pub verified: usize,
    pub mean_ops: f64,
    pub mean_s_rho: f64,
    pub total_restarts: u64,
    pub ram_bytes: usize,
    pub cold_mw_solved: bool,
    pub cold_coord_aux_solved: bool,
}

#[derive(Clone, Debug)]
pub struct Panel4Summary {
    pub total_curves: usize,
    pub total_targets: usize,
    pub total_verified: usize,
    pub total_restarts: u64,
    pub ram_bytes: usize,
    pub mean_s_rho: f64,
    pub rho_ops_ols: f64,
    pub rho_ops_ols_ci95_lo: f64,
    pub rho_ops_ols_ci95_hi: f64,
    pub rho_ops_r2: f64,
    pub cold_mw_solves: usize,
    pub cold_coord_aux_solves: usize,
    pub oracle_mw_solves: usize,
    pub oracle_mw_ols: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct FullResults {
    pub study_id: String,
    pub experiment_id: String,
    pub total_wall_ms: f64,
    pub panel1_summary: Panel1Summary,
    pub panel1_rows: Vec<Panel1Row>,
    pub panel2a_summary: Panel2ASummary,
    pub panel2b_summary: Panel2BSummary,
    pub panel2b_rows: Vec<Panel2BRow>,
    pub panel3a_summary: Panel3ASummary,
    pub panel3a_rows: Vec<Panel3ARow>,
    pub panel3b_summary: Panel3BSummary,
    pub panel3b_rows: Vec<Panel3BRow>,
    pub panel4_summary: Panel4Summary,
    pub panel4_rows: Vec<Panel4Row>,
}

pub fn run_all_panels(cfg: &SeedsConfig) -> FullResults {
    let t_total = Instant::now();

    // ---------------- PANEL 1 ----------------
    let t_p1 = Instant::now();
    let mut rng_p1_c = SplitMix64::new(cfg.s_p1_curves);
    let mut rng_p1_aux = SplitMix64::new(cfg.s_p1_aux);
    let mut rng_p1_t = SplitMix64::new(cfg.s_p1_targets);
    let mut rng_p1_rho = SplitMix64::new(cfg.s_p1_rho);

    let mut p1_curves: Vec<PrimeOrderCurve> = Vec::with_capacity(cfg.p1_bits.len());
    let mut p1_rows: Vec<Panel1Row> = Vec::with_capacity(cfg.p1_bits.len());

    for (idx, &bits) in cfg.p1_bits.iter().enumerate() {
        let pc = generate_prime_order_curve(
            bits,
            &mut rng_p1_c,
            true,
            false,
            cfg.smooth_bound_qmax,
        );
        let aux = find_smooth_aux_curve(pc.order, cfg.smooth_bound_qmax, &mut rng_p1_aux);
        let k = rng_p1_t.gen_range(2, pc.order - 1);
        let q_target = pc.curve.mul(k, pc.generator);

        let mut oracle = IdealCdhOracle::new(pc.curve, pc.generator, pc.order);
        let mw_res = maurer_wolf_solve_aux_curve(
            pc.curve,
            pc.generator,
            pc.order,
            q_target,
            &aux,
            &mut oracle,
            256,
        );
        let solved = mw_res.solved && mw_res.k_recovered == Some(k);

        let rho_res = pollard_rho_w16_neg(pc.curve, pc.generator, pc.order, q_target, &mut rng_p1_rho);
        let rho_ok = rho_res.solved && rho_res.k_recovered == Some(k);
        let speedup = (rho_res.ec_ops as f64) / (mw_res.cdh_queries.max(1) as f64);

        p1_rows.push(Panel1Row {
            idx,
            bits,
            p: pc.curve.p,
            a: pc.curve.a,
            b: pc.curve.b,
            order_n: pc.order,
            n_mod_4: pc.order % 4,
            nm1_qmax: max_prime_factor(pc.order - 1),
            aux_a: aux.curve.a,
            aux_b: aux.curve.b,
            aux_order_m: aux.order,
            aux_qmax: aux.max_prime_factor,
            aux_candidates: aux.candidates_tested,
            aux_search_ms: aux.search_ms,
            shift_c: mw_res.shift_c,
            cdh_queries: mw_res.cdh_queries,
            solved,
            matched_rho_ops: rho_res.ec_ops,
            matched_rho_solved: rho_ok,
            speedup_rho_over_cdh: speedup,
        });
        p1_curves.push(pc);
    }

    let p1_xs: Vec<f64> = p1_rows.iter().map(|r| (r.order_n as f64).log2()).collect();
    let p1_ys_cdh: Vec<f64> = p1_rows
        .iter()
        .map(|r| (r.cdh_queries.max(1) as f64).log2())
        .collect();
    let p1_ys_rho: Vec<f64> = p1_rows
        .iter()
        .map(|r| (r.matched_rho_ops.max(1) as f64).log2())
        .collect();
    let fit_p1_cdh = ols_fit(&p1_xs, &p1_ys_cdh);
    let fit_p1_rho = ols_fit(&p1_xs, &p1_ys_rho);
    let sp20: Vec<f64> = p1_rows
        .iter()
        .filter(|r| r.bits == 20)
        .map(|r| r.speedup_rho_over_cdh)
        .collect();
    let mean_speedup_20b = if sp20.is_empty() {
        0.0
    } else {
        sp20.iter().sum::<f64>() / (sp20.len() as f64)
    };

    let panel1_summary = Panel1Summary {
        total_curves: p1_rows.len(),
        verified_count: p1_rows.iter().filter(|r| r.solved).count(),
        nonsmooth_nm1_count: p1_rows
            .iter()
            .filter(|r| r.nm1_qmax > cfg.smooth_bound_qmax)
            .count(),
        n_mod4_1_count: p1_rows.iter().filter(|r| r.n_mod_4 == 1).count(),
        n_mod4_3_count: p1_rows.iter().filter(|r| r.n_mod_4 == 3).count(),
        max_aux_qmax: p1_rows.iter().map(|r| r.aux_qmax).max().unwrap_or(0),
        mean_cdh_queries: p1_rows.iter().map(|r| r.cdh_queries as f64).sum::<f64>()
            / (p1_rows.len() as f64),
        cdh_query_ols: fit_p1_cdh.slope,
        cdh_query_ols_ci95_lo: fit_p1_cdh.ci95_lo,
        cdh_query_ols_ci95_hi: fit_p1_cdh.ci95_hi,
        cdh_query_r2: fit_p1_cdh.r2,
        matched_rho_verified: p1_rows.iter().filter(|r| r.matched_rho_solved).count(),
        matched_rho_ols: fit_p1_rho.slope,
        matched_rho_ols_ci95_lo: fit_p1_rho.ci95_lo,
        matched_rho_ols_ci95_hi: fit_p1_rho.ci95_hi,
        mean_speedup_20b,
        wall_ms: t_p1.elapsed().as_secs_f64() * 1000.0,
    };

    // ---------------- PANEL 2A: Exact CDH <=> SQDH Equivalence ----------------
    let t_p2a = Instant::now();
    let mut rng_p2a = SplitMix64::new(cfg.s_p2a_pairs);
    let mut cdh_from_sqdh_exact = 0usize;
    let mut sqdh_from_cdh_exact = 0usize;
    let mut total_sqdh_calls = 0u64;
    let total_pairs = p1_curves.len() * cfg.p2a_pairs_per_curve;

    for pc in &p1_curves {
        let mut sq_oracle = IdealSqdhOracle::new(pc.curve, pc.generator, pc.order);
        let mut cdh_oracle = IdealCdhOracle::new(pc.curve, pc.generator, pc.order);
        for _ in 0..cfg.p2a_pairs_per_curve {
            let a = rng_p2a.gen_range(1, pc.order);
            let b = rng_p2a.gen_range(1, pc.order);
            let pa = pc.curve.mul(a, pc.generator);
            let pb = pc.curve.mul(b, pc.generator);
            let expected_ab = pc.curve.mul(mod_mul(a, b, pc.order), pc.generator);
            let expected_a2 = pc.curve.mul(mod_mul(a, a, pc.order), pc.generator);

            let got_ab = cdh_from_sqdh(pc.curve, pc.order, pa, pb, &mut sq_oracle);
            if got_ab == expected_ab {
                cdh_from_sqdh_exact += 1;
            }
            let got_a2 = cdh_oracle.cdh(pa, pa);
            if got_a2 == expected_a2 {
                sqdh_from_cdh_exact += 1;
            }
        }
        total_sqdh_calls += sq_oracle.query_count();
    }

    let panel2a_summary = Panel2ASummary {
        total_curves: p1_curves.len(),
        pairs_per_curve: cfg.p2a_pairs_per_curve,
        total_pairs,
        cdh_from_sqdh_exact,
        sqdh_from_cdh_exact,
        total_sqdh_calls,
        sqdh_calls_per_cdh: (total_sqdh_calls as f64) / (total_pairs as f64),
        wall_ms: t_p2a.elapsed().as_secs_f64() * 1000.0,
    };

    // ---------------- PANEL 2B: Smooth N - 1 Multiplicative F_N* Maurer Reduction ----------------
    let t_p2b = Instant::now();
    let mut rng_p2b_c = SplitMix64::new(cfg.s_p2b_curves);
    let mut rng_p2b_t = SplitMix64::new(cfg.s_p2b_targets);
    let mut p2b_rows = Vec::with_capacity(cfg.p2b_bits.len());

    for (idx, &bits) in cfg.p2b_bits.iter().enumerate() {
        let pc = generate_prime_order_curve(
            bits,
            &mut rng_p2b_c,
            false,
            true,
            cfg.smooth_bound_qmax,
        );
        let prim_root = find_primitive_root(pc.order);
        let k = rng_p2b_t.gen_range(2, pc.order - 1);
        let q_target = pc.curve.mul(k, pc.generator);
        let mut oracle = IdealCdhOracle::new(pc.curve, pc.generator, pc.order);
        let res = maurer_direct_mult_solve(
            pc.curve,
            pc.generator,
            pc.order,
            q_target,
            prim_root,
            &mut oracle,
        );
        let solved = res.solved && res.k_recovered == Some(k);
        p2b_rows.push(Panel2BRow {
            idx,
            bits,
            p: pc.curve.p,
            order_n: pc.order,
            nm1_qmax: max_prime_factor(pc.order - 1),
            prim_root,
            cdh_queries: res.cdh_queries,
            solved,
        });
    }

    let p2b_xs: Vec<f64> = p2b_rows.iter().map(|r| (r.order_n as f64).log2()).collect();
    let p2b_ys: Vec<f64> = p2b_rows
        .iter()
        .map(|r| (r.cdh_queries.max(1) as f64).log2())
        .collect();
    let fit_p2b = ols_fit(&p2b_xs, &p2b_ys);

    let panel2b_summary = Panel2BSummary {
        total_curves: p2b_rows.len(),
        verified_count: p2b_rows.iter().filter(|r| r.solved).count(),
        max_nm1_qmax: p2b_rows.iter().map(|r| r.nm1_qmax).max().unwrap_or(0),
        mean_cdh_queries: p2b_rows.iter().map(|r| r.cdh_queries as f64).sum::<f64>()
            / (p2b_rows.len() as f64),
        cdh_query_ols: fit_p2b.slope,
        cdh_query_ols_ci95_lo: fit_p2b.ci95_lo,
        cdh_query_ols_ci95_hi: fit_p2b.ci95_hi,
        cdh_query_r2: fit_p2b.r2,
        wall_ms: t_p2b.elapsed().as_secs_f64() * 1000.0,
    };

    // ---------------- PANEL 3A: Cold Abundance vs SQDH/CDH Oracle-Circularity Wall ----------------
    let t_p3a = Instant::now();
    let mut rng_p3_c = SplitMix64::new(cfg.s_p3_curves);
    let mut rng_p3_aux = SplitMix64::new(cfg.s_p3_aux);
    let mut rng_p3a_t = SplitMix64::new(cfg.s_p3a_targets);

    let mut cold_curves: Vec<PrimeOrderCurve> = Vec::with_capacity(cfg.p3_bits.len());
    let mut cold_aux: Vec<AuxCurve> = Vec::with_capacity(cfg.p3_bits.len());
    let mut p3a_rows: Vec<Panel3ARow> = Vec::with_capacity(cfg.p3_bits.len());

    let mut sum_z_x2_lsb = 0.0;
    let mut sum_z_x_qr = 0.0;
    let mut sum_z_leg_qr = 0.0;
    let mut sum_z_lsb_x2 = 0.0;
    let mut exact_hit_leaking_curves = 0usize;

    for (idx, &bits) in cfg.p3_bits.iter().enumerate() {
        let pc = generate_prime_order_curve(
            bits,
            &mut rng_p3_c,
            false,
            false,
            cfg.smooth_bound_qmax,
        );
        let aux = find_smooth_aux_curve(pc.order, cfg.smooth_bound_qmax, &mut rng_p3_aux);

        let n_t = cfg.p3_targets_per_curve;
        let mut scores_x = Vec::with_capacity(n_t);
        let mut scores_x2 = Vec::with_capacity(n_t);
        let mut labels_lsb_sq = Vec::with_capacity(n_t);
        let mut labels_qr_lift = Vec::with_capacity(n_t);
        let mut exact_hits_x2 = 0usize;
        let mut exact_hits_rhs = 0usize;
        let mut exact_hits_xy = 0usize;
        let mut leg_matches = 0usize;
        let mut lsb_x2_matches = 0usize;

        let p_f = pc.curve.p as f64;
        for _ in 0..n_t {
            let k = rng_p3a_t.gen_range(2, pc.order - 1);
            let q_pt = pc.curve.mul(k, pc.generator);
            let k2 = mod_mul(k, k, pc.order);
            let q_sq = pc.curve.mul(k2, pc.generator);

            let (xq, yq) = match q_pt {
                Point::Affine(x, y) => (x, y),
                Point::Infinity => (0, 0),
            };
            let x_sq_target = match q_sq {
                Point::Affine(x, _) => x,
                Point::Infinity => u64::MAX,
            };

            let xq2 = mod_mul(xq, xq, pc.curve.p);
            let xq3 = mod_mul(xq2, xq, pc.curve.p);
            let rhs_q = mod_add(
                mod_add(xq3, mod_mul(pc.curve.a, xq, pc.curve.p), pc.curve.p),
                pc.curve.b,
                pc.curve.p,
            );
            let xy_q = mod_mul(xq, yq, pc.curve.p);

            if xq2 == x_sq_target {
                exact_hits_x2 += 1;
            }
            if rhs_q == x_sq_target {
                exact_hits_rhs += 1;
            }
            if xy_q == x_sq_target {
                exact_hits_xy += 1;
            }

            let lsb_sq = (k2 & 1) == 1;
            let k3 = mod_mul(k2, k, pc.order);
            let rhs_aux_k = mod_add(
                mod_add(k3, mod_mul(aux.curve.a, k, pc.order), pc.order),
                aux.curve.b,
                pc.order,
            );
            let qr_lift = legendre(rhs_aux_k, pc.order) == 1;

            // Cold Legendre probe on x(Q) using the same (A, B) coefficients mod p
            let rhs_aux_xq = mod_add(
                mod_add(
                    xq3,
                    mod_mul(aux.curve.a % pc.curve.p, xq, pc.curve.p),
                    pc.curve.p,
                ),
                aux.curve.b % pc.curve.p,
                pc.curve.p,
            );
            let leg_pred = legendre(rhs_aux_xq, pc.curve.p) == 1;
            if leg_pred == qr_lift {
                leg_matches += 1;
            }
            if ((xq2 & 1) == 1) == lsb_sq {
                lsb_x2_matches += 1;
            }

            scores_x.push((xq as f64) / p_f);
            scores_x2.push((xq2 as f64) / p_f);
            labels_lsb_sq.push(lsb_sq);
            labels_qr_lift.push(qr_lift);
        }

        let auc_x2_lsb = roc_auc(&scores_x2, &labels_lsb_sq);
        let z_x2_lsb = auc_z_score(auc_x2_lsb, &labels_lsb_sq);
        let mi_x2_lsb = mi_miller_madow_bits(&scores_x2, &labels_lsb_sq, cfg.p3_mi_bins);

        let auc_x_qr = roc_auc(&scores_x, &labels_qr_lift);
        let z_x_qr = auc_z_score(auc_x_qr, &labels_qr_lift);
        let mi_x_qr = mi_miller_madow_bits(&scores_x, &labels_qr_lift, cfg.p3_mi_bins);

        let z_leg_qr = binary_match_z(leg_matches, n_t, 0.5);
        let z_lsb_x2 = binary_match_z(lsb_x2_matches, n_t, 0.5);

        sum_z_x2_lsb += z_x2_lsb;
        sum_z_x_qr += z_x_qr;
        sum_z_leg_qr += z_leg_qr;
        sum_z_lsb_x2 += z_lsb_x2;

        // Check exact hit rate against random ~ 2 / N (since x-coord is 2-to-1)
        let exp_p_hit = (2.0 / (pc.order as f64)).min(0.1);
        let max_hit_z = binary_match_z(exact_hits_x2, n_t, exp_p_hit)
            .max(binary_match_z(exact_hits_rhs, n_t, exp_p_hit))
            .max(binary_match_z(exact_hits_xy, n_t, exp_p_hit));
        if max_hit_z >= 5.0 {
            exact_hit_leaking_curves += 1;
        }

        // Cold Maurer-Wolf solve attempt with NO CDH oracle (coordinate-only proxy)
        let k_cold = rng_p3a_t.gen_range(2, pc.order - 1);
        let q_cold = pc.curve.mul(k_cold, pc.generator);
        let mut cold_proxy = ColdCoordCdhProxy::new(pc.curve);
        let cold_mw_res = maurer_wolf_solve_aux_curve(
            pc.curve,
            pc.generator,
            pc.order,
            q_cold,
            &aux,
            &mut cold_proxy,
            16,
        );
        let cold_mw_solved = cold_mw_res.solved && cold_mw_res.k_recovered == Some(k_cold);

        p3a_rows.push(Panel3ARow {
            idx,
            bits,
            p: pc.curve.p,
            order_n: pc.order,
            aux_found: aux.max_prime_factor <= cfg.smooth_bound_qmax,
            aux_order_m: aux.order,
            aux_qmax: aux.max_prime_factor,
            aux_candidates: aux.candidates_tested,
            aux_search_ms: aux.search_ms,
            exact_hits_x2,
            exact_hits_rhs,
            exact_hits_xy,
            auc_x2_vs_lsb_sq: auc_x2_lsb,
            z_x2_vs_lsb_sq: z_x2_lsb,
            mi_x2_vs_lsb_sq: mi_x2_lsb,
            auc_x_vs_qr_lift: auc_x_qr,
            z_x_vs_qr_lift: z_x_qr,
            mi_x_vs_qr_lift: mi_x_qr,
            leg_match_rate_qr_lift: (leg_matches as f64) / (n_t as f64),
            z_leg_vs_qr_lift: z_leg_qr,
            lsb_x2_match_rate: (lsb_x2_matches as f64) / (n_t as f64),
            z_lsb_x2_vs_lsb_sq: z_lsb_x2,
            cold_mw_solved,
        });

        cold_curves.push(pc);
        cold_aux.push(aux);
    }

    let nc = p3a_rows.len() as f64;
    let sqrt_nc = nc.sqrt();
    let z_thr = cfg.p3_z_threshold;

    let panel3a_summary = Panel3ASummary {
        total_curves: p3a_rows.len(),
        total_targets: p3a_rows.len() * cfg.p3_targets_per_curve,
        aux_found_count: p3a_rows.iter().filter(|r| r.aux_found).count(),
        max_aux_qmax: p3a_rows.iter().map(|r| r.aux_qmax).max().unwrap_or(0),
        mean_aux_search_ms: p3a_rows.iter().map(|r| r.aux_search_ms).sum::<f64>() / nc,
        max_aux_search_ms: p3a_rows
            .iter()
            .map(|r| r.aux_search_ms)
            .fold(0.0_f64, f64::max),
        total_aux_search_ms: p3a_rows.iter().map(|r| r.aux_search_ms).sum::<f64>(),
        mean_aux_candidates: p3a_rows.iter().map(|r| r.aux_candidates as f64).sum::<f64>() / nc,
        total_exact_hits_x2: p3a_rows.iter().map(|r| r.exact_hits_x2).sum(),
        total_exact_hits_rhs: p3a_rows.iter().map(|r| r.exact_hits_rhs).sum(),
        total_exact_hits_xy: p3a_rows.iter().map(|r| r.exact_hits_xy).sum(),
        exact_hit_leaking_curves,
        mean_auc_x2_vs_lsb_sq: p3a_rows.iter().map(|r| r.auc_x2_vs_lsb_sq).sum::<f64>() / nc,
        mean_mi_x2_vs_lsb_sq: p3a_rows.iter().map(|r| r.mi_x2_vs_lsb_sq).sum::<f64>() / nc,
        max_abs_z_x2_vs_lsb_sq: p3a_rows
            .iter()
            .map(|r| r.z_x2_vs_lsb_sq.abs())
            .fold(0.0_f64, f64::max),
        pooled_z_x2_vs_lsb_sq: sum_z_x2_lsb / sqrt_nc,
        mean_auc_x_vs_qr_lift: p3a_rows.iter().map(|r| r.auc_x_vs_qr_lift).sum::<f64>() / nc,
        mean_mi_x_vs_qr_lift: p3a_rows.iter().map(|r| r.mi_x_vs_qr_lift).sum::<f64>() / nc,
        max_abs_z_x_vs_qr_lift: p3a_rows
            .iter()
            .map(|r| r.z_x_vs_qr_lift.abs())
            .fold(0.0_f64, f64::max),
        pooled_z_x_vs_qr_lift: sum_z_x_qr / sqrt_nc,
        max_abs_z_leg_vs_qr_lift: p3a_rows
            .iter()
            .map(|r| r.z_leg_vs_qr_lift.abs())
            .fold(0.0_f64, f64::max),
        pooled_z_leg_vs_qr_lift: sum_z_leg_qr / sqrt_nc,
        max_abs_z_lsb_x2_vs_lsb_sq: p3a_rows
            .iter()
            .map(|r| r.z_lsb_x2_vs_lsb_sq.abs())
            .fold(0.0_f64, f64::max),
        pooled_z_lsb_x2_vs_lsb_sq: sum_z_lsb_x2 / sqrt_nc,
        leaking_curves_lsb_sq: p3a_rows
            .iter()
            .filter(|r| r.z_x2_vs_lsb_sq.abs() >= z_thr || r.z_lsb_x2_vs_lsb_sq.abs() >= z_thr)
            .count(),
        leaking_curves_qr_lift: p3a_rows
            .iter()
            .filter(|r| r.z_x_vs_qr_lift.abs() >= z_thr || r.z_leg_vs_qr_lift.abs() >= z_thr)
            .count(),
        cold_mw_solved_count: p3a_rows.iter().filter(|r| r.cold_mw_solved).count(),
        wall_ms: t_p3a.elapsed().as_secs_f64() * 1000.0,
    };

    // ---------------- PANEL 3B: Naive Coordinate-Space E_aux(x(Q)) Breakdown Wall ----------------
    let t_p3b = Instant::now();
    let mut rng_p3b_t = SplitMix64::new(cfg.s_p3b_targets);
    let mut p3b_rows = Vec::with_capacity(cold_curves.len());
    let mut sum_z_uvis_msb = 0.0;
    let mut sum_z_uvis_pear = 0.0;

    for (idx, (pc, aux)) in cold_curves.iter().zip(cold_aux.iter()).enumerate() {
        let n_t = cfg.p3_targets_per_curve;
        let mut uvis_norm = Vec::with_capacity(n_t);
        let mut k_norm = Vec::with_capacity(n_t);
        let mut labels_msb_k = Vec::with_capacity(n_t);
        let mut labels_lsb_k = Vec::with_capacity(n_t);
        let mut direct_solves = 0usize;

        let m_f = aux.order as f64;
        let n_f = pc.order as f64;
        let half_n = pc.order / 2;

        for _ in 0..n_t {
            let k = rng_p3b_t.gen_range(2, pc.order - 1);
            let q_pt = pc.curve.mul(k, pc.generator);
            let x_vis = match q_pt {
                Point::Affine(x, _) => x % pc.order,
                Point::Infinity => 0,
            };
            let (pt_vis, c_vis) = explicit_lift_to_aux(aux, x_vis);
            let u_vis = explicit_aux_dlog(aux, pt_vis);

            // Check if naive visible-coordinate dlog (u_vis mod N or (u_vis - c_vis) mod N) recovers k
            let guess1 = u_vis % pc.order;
            let guess2 = mod_sub(u_vis % pc.order, c_vis % pc.order, pc.order);
            if guess1 == k || guess2 == k {
                direct_solves += 1;
            }

            uvis_norm.push((u_vis as f64) / m_f);
            k_norm.push((k as f64) / n_f);
            labels_msb_k.push(k > half_n);
            labels_lsb_k.push((k & 1) == 1);
        }

        let auc_msb = roc_auc(&uvis_norm, &labels_msb_k);
        let z_msb = auc_z_score(auc_msb, &labels_msb_k);
        let mi_msb = mi_miller_madow_bits(&uvis_norm, &labels_msb_k, cfg.p3_mi_bins);

        let auc_lsb = roc_auc(&uvis_norm, &labels_lsb_k);
        let z_lsb = auc_z_score(auc_lsb, &labels_lsb_k);

        let (pear_r, pear_z) = pearson_r_and_z(&uvis_norm, &k_norm);

        sum_z_uvis_msb += z_msb;
        sum_z_uvis_pear += pear_z;

        p3b_rows.push(Panel3BRow {
            idx,
            bits: pc.bits,
            order_n: pc.order,
            aux_order_m: aux.order,
            dlogs_computed: n_t,
            auc_uvis_vs_msb_k: auc_msb,
            z_uvis_vs_msb_k: z_msb,
            mi_uvis_vs_msb_k: mi_msb,
            auc_uvis_vs_lsb_k: auc_lsb,
            z_uvis_vs_lsb_k: z_lsb,
            pearson_r_uvis_k: pear_r,
            z_pearson_uvis_k: pear_z,
            direct_solves,
        });
    }

    // Count how many cold curves had a direct solve on the dedicated Panel 4 target (1 target/curve)
    let mut cold_coord_aux_solves_p4 = vec![false; cold_curves.len()];
    let mut rng_p4_t = SplitMix64::new(cfg.s_p4_targets);
    let mut rng_p4_w = SplitMix64::new(cfg.s_p4_walks);

    // ---------------- PANEL 4: E2E Head-to-Head Benchmark ----------------
    let t_p4 = Instant::now();
    let mut p4_rows = Vec::with_capacity(cold_curves.len());
    let mut p4_xs = Vec::with_capacity(cold_curves.len());
    let mut p4_ys = Vec::with_capacity(cold_curves.len());
    let mut ram_bytes_obs = 0usize;

    for (idx, (pc, aux)) in cold_curves.iter().zip(cold_aux.iter()).enumerate() {
        let mut ops_sum = 0u64;
        let mut verified = 0usize;
        let mut restarts = 0u64;
        for t_i in 0..cfg.p4_targets_per_curve {
            let k = rng_p4_t.gen_range(2, pc.order - 1);
            let q_pt = pc.curve.mul(k, pc.generator);
            if t_i == 0 {
                // Also evaluate naive E_aux(x(Q)) on target 0 of each cold curve
                if let Point::Affine(x, _) = q_pt {
                    let (pt_vis, c_vis) = explicit_lift_to_aux(aux, x % pc.order);
                    let u_vis = explicit_aux_dlog(aux, pt_vis);
                    let g1 = u_vis % pc.order;
                    let g2 = mod_sub(u_vis % pc.order, c_vis % pc.order, pc.order);
                    if pc.curve.mul(g1, pc.generator) == q_pt || pc.curve.mul(g2, pc.generator) == q_pt {
                        cold_coord_aux_solves_p4[idx] = true;
                    }
                }
            }
            let r = pollard_rho_w16_neg(pc.curve, pc.generator, pc.order, q_pt, &mut rng_p4_w);
            ram_bytes_obs = r.ram_bytes;
            ops_sum += r.ec_ops;
            restarts += r.restarts;
            if r.solved && r.k_recovered == Some(k) {
                verified += 1;
            }
        }
        let mean_ops = (ops_sum as f64) / (cfg.p4_targets_per_curve as f64);
        let mean_s = mean_ops / (pc.order as f64).sqrt();
        p4_xs.push((pc.order as f64).log2());
        p4_ys.push(mean_ops.max(1.0).log2());
        p4_rows.push(Panel4Row {
            idx,
            bits: pc.bits,
            order_n: pc.order,
            targets: cfg.p4_targets_per_curve,
            verified,
            mean_ops,
            mean_s_rho: mean_s,
            total_restarts: restarts,
            ram_bytes: ram_bytes_obs,
            cold_mw_solved: p3a_rows[idx].cold_mw_solved,
            cold_coord_aux_solved: cold_coord_aux_solves_p4[idx],
        });
    }

    let fit_p4 = ols_fit(&p4_xs, &p4_ys);
    let cold_coord_aux_solves = cold_coord_aux_solves_p4.iter().filter(|&&b| b).count();

    let panel3b_summary = Panel3BSummary {
        total_curves: p3b_rows.len(),
        total_targets: p3b_rows.len() * cfg.p3_targets_per_curve,
        explicit_dlogs_computed: p3b_rows.iter().map(|r| r.dlogs_computed).sum(),
        mean_auc_uvis_vs_msb_k: p3b_rows.iter().map(|r| r.auc_uvis_vs_msb_k).sum::<f64>() / nc,
        mean_mi_uvis_vs_msb_k: p3b_rows.iter().map(|r| r.mi_uvis_vs_msb_k).sum::<f64>() / nc,
        max_abs_z_uvis_vs_msb_k: p3b_rows
            .iter()
            .map(|r| r.z_uvis_vs_msb_k.abs())
            .fold(0.0_f64, f64::max),
        pooled_z_uvis_vs_msb_k: sum_z_uvis_msb / sqrt_nc,
        mean_auc_uvis_vs_lsb_k: p3b_rows.iter().map(|r| r.auc_uvis_vs_lsb_k).sum::<f64>() / nc,
        max_abs_z_uvis_vs_lsb_k: p3b_rows
            .iter()
            .map(|r| r.z_uvis_vs_lsb_k.abs())
            .fold(0.0_f64, f64::max),
        mean_pearson_r_uvis_k: p3b_rows.iter().map(|r| r.pearson_r_uvis_k).sum::<f64>() / nc,
        max_abs_z_pearson_uvis_k: p3b_rows
            .iter()
            .map(|r| r.z_pearson_uvis_k.abs())
            .fold(0.0_f64, f64::max),
        pooled_z_pearson_uvis_k: sum_z_uvis_pear / sqrt_nc,
        leaking_curves_count: p3b_rows
            .iter()
            .filter(|r| {
                r.z_uvis_vs_msb_k.abs() >= z_thr
                    || r.z_uvis_vs_lsb_k.abs() >= z_thr
                    || r.z_pearson_uvis_k.abs() >= z_thr
            })
            .count(),
        cold_coord_aux_solves,
        wall_ms: t_p3b.elapsed().as_secs_f64() * 1000.0,
    };

    let panel4_summary = Panel4Summary {
        total_curves: p4_rows.len(),
        total_targets: p4_rows.iter().map(|r| r.targets).sum(),
        total_verified: p4_rows.iter().map(|r| r.verified).sum(),
        total_restarts: p4_rows.iter().map(|r| r.total_restarts).sum(),
        ram_bytes: ram_bytes_obs,
        mean_s_rho: p4_rows.iter().map(|r| r.mean_s_rho).sum::<f64>() / nc,
        rho_ops_ols: fit_p4.slope,
        rho_ops_ols_ci95_lo: fit_p4.ci95_lo,
        rho_ops_ols_ci95_hi: fit_p4.ci95_hi,
        rho_ops_r2: fit_p4.r2,
        cold_mw_solves: panel3a_summary.cold_mw_solved_count,
        cold_coord_aux_solves,
        oracle_mw_solves: panel1_summary.verified_count,
        oracle_mw_ols: panel1_summary.cdh_query_ols,
        wall_ms: t_p4.elapsed().as_secs_f64() * 1000.0,
    };

    FullResults {
        study_id: cfg.study_id.clone(),
        experiment_id: cfg.experiment_id.clone(),
        total_wall_ms: t_total.elapsed().as_secs_f64() * 1000.0,
        panel1_summary,
        panel1_rows: p1_rows,
        panel2a_summary,
        panel2b_summary,
        panel2b_rows: p2b_rows,
        panel3a_summary,
        panel3a_rows: p3a_rows,
        panel3b_summary,
        panel3b_rows: p3b_rows,
        panel4_summary,
        panel4_rows: p4_rows,
    }
}
