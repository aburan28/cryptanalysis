//! Execution of Panels 1, 2, 3A, 3B, and 4 for EXP-PSCH-001 (Wave 101D).

use std::time::Instant;

use crate::ec::{add_mod, generate_prime_order_curve, mul_mod, pollard_rho_negation, Curve, Point};
use crate::prng::{
    hash_challenge, mann_whitney_auc_z, miller_madow_mi_bits, ols_slope_ci95, SeedsConfig,
    SplitMix64,
};
use crate::schnorr::{
    extract_affine_nonce, extract_nonce_reuse, ros_concurrent_forge, schnorr_hvzk_simulate,
    schnorr_sign_with_nonce, schnorr_verify, solve_hnp_kannan_lll, SchnorrTranscript,
};

#[derive(Clone, Debug)]
pub struct Panel1CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub reuse_ok: usize,
    pub reuse_trials: usize,
    pub reuse_mean_ops: f64,
    pub affine_ok: usize,
    pub affine_trials: usize,
    pub affine_mean_ops: f64,
    pub ros_ell: usize,
    pub ros_verified: bool,
    pub ros_c_star_fresh: bool,
    pub ros_ops: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub total_curves: usize,
    pub total_reuse_trials: usize,
    pub total_reuse_ok: usize,
    pub reuse_ops_ols: f64,
    pub total_affine_trials: usize,
    pub total_affine_ok: usize,
    pub affine_ops_ols: f64,
    pub total_ros_forgeries_ok: usize,
    pub total_ros_fresh_ok: usize,
    pub ros_ops_ols: f64,
    pub ros_ops_ols_ci95: (f64, f64),
}

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub hnp_recovered: bool,
    pub hnp_lll_steps: u64,
    pub hnp_lll_swaps: u64,
    pub hnp_wall_us: f64,
    pub rho_verified: usize,
    pub rho_targets: usize,
    pub rho_mean_ops: f64,
    pub rho_mean_wall_us: f64,
    pub speedup_ops: f64,
    pub speedup_wall: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub total_curves: usize,
    pub leaked_msb_bits: u32,
    pub hnp_signatures_d: usize,
    pub total_hnp_recovered: usize,
    pub hnp_steps_ols: f64,
    pub hnp_steps_ols_ci95: (f64, f64),
    pub total_rho_targets: usize,
    pub total_rho_verified: usize,
    pub rho_ops_ols: f64,
    pub rho_ops_ols_ci95: (f64, f64),
    pub mean_speedup_ops_22b: f64,
    pub mean_speedup_wall_22b: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3ACurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub real_verified: usize,
    pub sim_verified: usize,
    pub dist_aucs: [f64; 4],
    pub dist_abs_zs: [f64; 4],
    pub dist_max_abs_z: f64,
    pub distinguished: bool,
    pub leak_aucs: [f64; 4],
    pub leak_abs_zs: [f64; 4],
    pub leak_mi_bc: [f64; 4],
    pub leak_max_abs_z: f64,
    pub leaked: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3ASummary {
    pub total_curves: usize,
    pub total_real_transcripts: usize,
    pub total_real_verified: usize,
    pub total_sim_transcripts: usize,
    pub total_sim_verified: usize,
    pub mean_dist_auc: f64,
    pub max_dist_abs_z: f64,
    pub curves_distinguished: usize,
    pub mean_leak_auc: f64,
    pub mean_leak_mi_bc: f64,
    pub max_leak_abs_z: f64,
    pub curves_leaked: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3BCurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub unbiased_hnp_recovered: bool,
    pub unbiased_hnp_steps: u64,
    pub passive_ps_pairs_tested: usize,
    pub passive_ps_hits: usize,
    pub passive_affine_tested: usize,
    pub passive_affine_hits: usize,
    pub hvzk_ros_ell: usize,
    pub hvzk_ros_sum_valid: bool,
    pub hvzk_ros_target_hash_forged: bool,
    pub hvzk_ros_k_recovered: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3BSummary {
    pub total_curves: usize,
    pub unbiased_hnp_recoveries: usize,
    pub passive_algebra_curves_broken: usize,
    pub total_passive_ps_pairs: usize,
    pub total_passive_ps_hits: usize,
    pub total_passive_affine_hits: usize,
    pub hvzk_ros_sum_valid_count: usize,
    pub hvzk_ros_target_forgeries: usize,
    pub hvzk_ros_k_recoveries: usize,
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub rho_verified: usize,
    pub rho_targets: usize,
    pub rho_mean_ops: f64,
    pub rho_mean_wall_us: f64,
    pub rho_restarts: u64,
    pub rho_walk_ram_bytes: usize,
}

#[derive(Clone, Debug)]
pub struct Panel4Summary {
    pub total_curves: usize,
    pub total_rho_targets: usize,
    pub total_rho_verified: usize,
    pub rho_ops_ols: f64,
    pub rho_ops_ols_ci95: (f64, f64),
    pub rho_walk_ram_bytes: usize,
    pub ps_control_ok: usize,
    pub ps_cold_ok: usize,
    pub ros_control_ok: usize,
    pub ros_cold_k_ok: usize,
    pub hnp_control_ok: usize,
    pub hnp_cold_ok: usize,
}

#[derive(Clone, Debug)]
pub struct FullResults {
    pub panel1_summary: Panel1Summary,
    pub panel1_curves: Vec<Panel1CurveRow>,
    pub panel2_summary: Panel2Summary,
    pub panel2_curves: Vec<Panel2CurveRow>,
    pub panel3a_summary: Panel3ASummary,
    pub panel3a_curves: Vec<Panel3ACurveRow>,
    pub panel3b_summary: Panel3BSummary,
    pub panel3b_curves: Vec<Panel3BCurveRow>,
    pub panel4_summary: Panel4Summary,
    pub panel4_curves: Vec<Panel4CurveRow>,
    pub total_wall_s: f64,
}

pub fn run_all_panels(cfg: &SeedsConfig) -> FullResults {
    let t_start = Instant::now();

    // =========================================================================
    // Panel 1: Positive Control A (Pointcheval-Stern Forking + Concurrent ROS)
    // =========================================================================
    let mut rng_p1_c = SplitMix64::new(cfg.streams["panel1_curve_gen"]);
    let mut rng_p1_f = SplitMix64::new(cfg.streams["panel1_forking_trials"]);
    let mut rng_p1_r = SplitMix64::new(cfg.streams["panel1_ros_sessions"]);

    let mut p1_rows = Vec::with_capacity(cfg.p1_bits.len());
    for (idx, &bits) in cfg.p1_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_p1_c);
        let mut reuse_ok = 0usize;
        let mut reuse_ops_sum = 0u64;
        let mut affine_ok = 0usize;
        let mut affine_ops_sum = 0u64;

        for _ in 0..cfg.p1_forking_trials {
            let k = rng_p1_f.range_in(1, curve.n);
            let q = curve.mul(k, curve.g);
            // Nonce-reuse extraction
            let r = rng_p1_f.range_in(1, curve.n);
            let c1 = rng_p1_f.range_in(1, curve.n);
            let mut c2 = rng_p1_f.range_in(1, curve.n);
            while c2 == c1 {
                c2 = add_mod(c2, 1, curve.n);
            }
            let t1 = schnorr_sign_with_nonce(&curve, k, r, c1);
            let t2 = schnorr_sign_with_nonce(&curve, k, r, c2);
            let (k_rec, ops) = extract_nonce_reuse(curve.n, &t1, &t2);
            reuse_ops_sum += ops;
            if schnorr_verify(&curve, q, &t1)
                && schnorr_verify(&curve, q, &t2)
                && k_rec == Some(k)
                && curve.mul(k_rec.unwrap(), curve.g) == q
            {
                reuse_ok += 1;
            }

            // Affine-nonce extraction: r2 = a*r1 + b mod N
            let r1 = rng_p1_f.range_in(1, curve.n);
            let a = rng_p1_f.range_in(1, curve.n);
            let b = rng_p1_f.range_in(1, curve.n);
            let r2 = add_mod(mul_mod(a, r1, curve.n), b, curve.n);
            let ca1 = rng_p1_f.range_in(1, curve.n);
            let mut ca2 = rng_p1_f.range_in(1, curve.n);
            let forbidden = mul_mod(a, ca1, curve.n);
            while ca2 == forbidden {
                ca2 = add_mod(ca2, 1, curve.n);
            }
            let ta1 = schnorr_sign_with_nonce(&curve, k, r1, ca1);
            let ta2 = schnorr_sign_with_nonce(&curve, k, r2, ca2);
            let (ka_rec, ops_a) = extract_affine_nonce(curve.n, &ta1, &ta2, a, b);
            affine_ops_sum += ops_a;
            if schnorr_verify(&curve, q, &ta1)
                && schnorr_verify(&curve, q, &ta2)
                && ka_rec == Some(k)
                && curve.mul(ka_rec.unwrap(), curve.g) == q
            {
                affine_ok += 1;
            }
        }

        let k_ros = rng_p1_r.range_in(1, curve.n);
        let q_ros = curve.mul(k_ros, curve.g);
        let target_msg = rng_p1_r.next_u64();
        let ros = ros_concurrent_forge(&curve, k_ros, q_ros, target_msg, &mut rng_p1_r);

        p1_rows.push(Panel1CurveRow {
            idx,
            bits,
            p: curve.p,
            n: curve.n,
            reuse_ok,
            reuse_trials: cfg.p1_forking_trials,
            reuse_mean_ops: (reuse_ops_sum as f64) / (cfg.p1_forking_trials as f64),
            affine_ok,
            affine_trials: cfg.p1_forking_trials,
            affine_mean_ops: (affine_ops_sum as f64) / (cfg.p1_forking_trials as f64),
            ros_ell: ros.ell,
            ros_verified: ros.verified,
            ros_c_star_fresh: ros.c_star_fresh,
            ros_ops: ros.solver_ops,
        });
    }

    let p1_ln_n: Vec<f64> = p1_rows.iter().map(|r| (r.n as f64).ln()).collect();
    let p1_reuse_y: Vec<f64> = p1_rows.iter().map(|r| r.reuse_mean_ops.ln()).collect();
    let p1_affine_y: Vec<f64> = p1_rows.iter().map(|r| r.affine_mean_ops.ln()).collect();
    let p1_ros_y: Vec<f64> = p1_rows.iter().map(|r| (r.ros_ops as f64).ln()).collect();
    let (reuse_ols, _, _) = ols_slope_ci95(&p1_ln_n, &p1_reuse_y);
    let (affine_ols, _, _) = ols_slope_ci95(&p1_ln_n, &p1_affine_y);
    let (ros_ols, ros_lo, ros_hi) = ols_slope_ci95(&p1_ln_n, &p1_ros_y);

    let panel1_summary = Panel1Summary {
        total_curves: p1_rows.len(),
        total_reuse_trials: p1_rows.iter().map(|r| r.reuse_trials).sum(),
        total_reuse_ok: p1_rows.iter().map(|r| r.reuse_ok).sum(),
        reuse_ops_ols: reuse_ols,
        total_affine_trials: p1_rows.iter().map(|r| r.affine_trials).sum(),
        total_affine_ok: p1_rows.iter().map(|r| r.affine_ok).sum(),
        affine_ops_ols: affine_ols,
        total_ros_forgeries_ok: p1_rows.iter().filter(|r| r.ros_verified).count(),
        total_ros_fresh_ok: p1_rows
            .iter()
            .filter(|r| r.ros_verified && r.ros_c_star_fresh)
            .count(),
        ros_ops_ols: ros_ols,
        ros_ops_ols_ci95: (ros_lo, ros_hi),
    };

    // =========================================================================
    // Panel 2: Positive Control B (Biased-Nonce Kannan-LLL HNP vs Matched Rho)
    // =========================================================================
    let mut rng_p2_c = SplitMix64::new(cfg.streams["panel2_curve_gen"]);
    let mut rng_p2_s = SplitMix64::new(cfg.streams["panel2_hnp_sigs"]);
    let mut rng_p2_rho = SplitMix64::new(cfg.streams["panel2_matched_rho"]);

    let mut p2_rows = Vec::with_capacity(cfg.p2_bits.len());
    for (idx, &bits) in cfg.p2_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_p2_c);
        let k = rng_p2_s.range_in(1, curve.n);
        let q = curve.mul(k, curve.g);
        let bound = (curve.n >> cfg.p2_leaked_msb_bits).max(2);
        let mut sigs = Vec::with_capacity(cfg.p2_hnp_d);
        for _ in 0..cfg.p2_hnp_d {
            let r = rng_p2_s.range_in(1, bound);
            let c = rng_p2_s.range_in(1, curve.n);
            let tr = schnorr_sign_with_nonce(&curve, k, r, c);
            assert!(schnorr_verify(&curve, q, &tr));
            sigs.push(tr);
        }

        let t0 = Instant::now();
        let hnp = solve_hnp_kannan_lll(&curve, q, &sigs, cfg.p2_leaked_msb_bits);
        let hnp_us = t0.elapsed().as_secs_f64() * 1e6;

        let mut rho_ok = 0usize;
        let mut rho_ops_sum = 0u64;
        let mut rho_us_sum = 0.0f64;
        for _ in 0..cfg.p2_rho_targets {
            let kt = rng_p2_rho.range_in(1, curve.n);
            let qt = curve.mul(kt, curve.g);
            let tr0 = Instant::now();
            let rr = pollard_rho_negation(&curve, qt, cfg.p2_rho_width, &mut rng_p2_rho);
            rho_us_sum += tr0.elapsed().as_secs_f64() * 1e6;
            rho_ops_sum += rr.ec_ops;
            if rr.verified && rr.k_rec == kt {
                rho_ok += 1;
            }
        }
        let rho_mean_ops = (rho_ops_sum as f64) / (cfg.p2_rho_targets as f64);
        let rho_mean_us = rho_us_sum / (cfg.p2_rho_targets as f64);
        let speedup_ops = rho_mean_ops / (hnp.lll_swaps.max(1) as f64);
        let speedup_wall = rho_mean_us / hnp_us.max(0.1);

        p2_rows.push(Panel2CurveRow {
            idx,
            bits,
            p: curve.p,
            n: curve.n,
            hnp_recovered: hnp.verified && hnp.k_rec == k,
            hnp_lll_steps: hnp.lll_steps,
            hnp_lll_swaps: hnp.lll_swaps,
            hnp_wall_us: hnp_us,
            rho_verified: rho_ok,
            rho_targets: cfg.p2_rho_targets,
            rho_mean_ops,
            rho_mean_wall_us: rho_mean_us,
            speedup_ops,
            speedup_wall,
        });
    }

    let p2_ln_n: Vec<f64> = p2_rows.iter().map(|r| (r.n as f64).ln()).collect();
    let p2_hnp_y: Vec<f64> = p2_rows
        .iter()
        .map(|r| (r.hnp_lll_steps.max(1) as f64).ln())
        .collect();
    let p2_rho_y: Vec<f64> = p2_rows.iter().map(|r| r.rho_mean_ops.ln()).collect();
    let (hnp_ols, hnp_lo, hnp_hi) = ols_slope_ci95(&p2_ln_n, &p2_hnp_y);
    let (p2_rho_ols, p2_rho_lo, p2_rho_hi) = ols_slope_ci95(&p2_ln_n, &p2_rho_y);
    let rows_22: Vec<&Panel2CurveRow> = p2_rows.iter().filter(|r| r.bits == 22).collect();
    let mean_sp_ops_22 =
        rows_22.iter().map(|r| r.speedup_ops).sum::<f64>() / (rows_22.len().max(1) as f64);
    let mean_sp_wall_22 =
        rows_22.iter().map(|r| r.speedup_wall).sum::<f64>() / (rows_22.len().max(1) as f64);

    let panel2_summary = Panel2Summary {
        total_curves: p2_rows.len(),
        leaked_msb_bits: cfg.p2_leaked_msb_bits,
        hnp_signatures_d: cfg.p2_hnp_d,
        total_hnp_recovered: p2_rows.iter().filter(|r| r.hnp_recovered).count(),
        hnp_steps_ols: hnp_ols,
        hnp_steps_ols_ci95: (hnp_lo, hnp_hi),
        total_rho_targets: p2_rows.iter().map(|r| r.rho_targets).sum(),
        total_rho_verified: p2_rows.iter().map(|r| r.rho_verified).sum(),
        rho_ops_ols: p2_rho_ols,
        rho_ops_ols_ci95: (p2_rho_lo, p2_rho_hi),
        mean_speedup_ops_22b: mean_sp_ops_22,
        mean_speedup_wall_22b: mean_sp_wall_22,
    };

    // =========================================================================
    // Panel 3A: Cold E(F_p) Perfect-HVZK Indistinguishability & Zero-Leakage
    // =========================================================================
    let mut rng_p3_c = SplitMix64::new(cfg.streams["panel3a_cold_curves"]);
    let mut rng_p3_real = SplitMix64::new(cfg.streams["panel3a_real_transcripts"]);
    let mut rng_p3_sim = SplitMix64::new(cfg.streams["panel3a_sim_transcripts"]);

    let mut cold_curves: Vec<Curve> = Vec::with_capacity(cfg.p3a_bits.len());
    for &bits in &cfg.p3a_bits {
        cold_curves.push(generate_prime_order_curve(bits, &mut rng_p3_c));
    }

    let mut p3a_rows = Vec::with_capacity(cold_curves.len());
    for (idx, curve) in cold_curves.iter().enumerate() {
        let m = cfg.p3a_transcripts;
        let mut real_ok = 0usize;
        let mut sim_ok = 0usize;

        let mut real_feats = [
            Vec::with_capacity(m),
            Vec::with_capacity(m),
            Vec::with_capacity(m),
            Vec::with_capacity(m),
        ];
        let mut sim_feats = [
            Vec::with_capacity(m),
            Vec::with_capacity(m),
            Vec::with_capacity(m),
            Vec::with_capacity(m),
        ];
        let mut ks = Vec::with_capacity(m);
        let mut hi_feats = [
            Vec::with_capacity(m / 2),
            Vec::with_capacity(m / 2),
            Vec::with_capacity(m / 2),
            Vec::with_capacity(m / 2),
        ];
        let mut lo_feats = [
            Vec::with_capacity(m / 2),
            Vec::with_capacity(m / 2),
            Vec::with_capacity(m / 2),
            Vec::with_capacity(m / 2),
        ];

        let k_mid = curve.n >> 1;
        for _ in 0..m {
            let k = rng_p3_real.range_in(1, curve.n);
            let q = curve.mul(k, curve.g);
            let r = rng_p3_real.range_u64(curve.n);
            let c = rng_p3_real.range_u64(curve.n);
            let tr_real = schnorr_sign_with_nonce(curve, k, r, c);
            if schnorr_verify(curve, q, &tr_real) {
                real_ok += 1;
            }
            let tr_sim = schnorr_hvzk_simulate(curve, q, &mut rng_p3_sim);
            if schnorr_verify(curve, q, &tr_sim) {
                sim_ok += 1;
            }

            let (rx, ry) = match tr_real.r_pt {
                Point::Affine(x, y) => (x, y),
                Point::Infinity => (0, 0),
            };
            let (sx, sy) = match tr_sim.r_pt {
                Point::Affine(x, y) => (x, y),
                Point::Infinity => (0, 0),
            };
            let rf = [rx, ry, tr_real.c, tr_real.s];
            let sf = [sx, sy, tr_sim.c, tr_sim.s];
            ks.push(k);
            for f in 0..4 {
                real_feats[f].push(rf[f]);
                sim_feats[f].push(sf[f]);
                if k >= k_mid {
                    hi_feats[f].push(rf[f]);
                } else {
                    lo_feats[f].push(rf[f]);
                }
            }
        }

        let mods = [curve.p, curve.p, curve.n, curve.n];
        let mut dist_aucs = [0.0; 4];
        let mut dist_abs_zs = [0.0; 4];
        let mut leak_aucs = [0.0; 4];
        let mut leak_abs_zs = [0.0; 4];
        let mut leak_mi_bc = [0.0; 4];

        for f in 0..4 {
            let (da, dz) = mann_whitney_auc_z(&real_feats[f], &sim_feats[f]);
            dist_aucs[f] = da;
            dist_abs_zs[f] = dz.abs();

            let (la, lz) = mann_whitney_auc_z(&hi_feats[f], &lo_feats[f]);
            leak_aucs[f] = la;
            leak_abs_zs[f] = lz.abs();
            leak_mi_bc[f] = miller_madow_mi_bits(
                &real_feats[f],
                mods[f],
                &ks,
                curve.n,
                cfg.p3a_mi_bins,
            );
        }

        let dist_max = dist_abs_zs.iter().copied().fold(0.0f64, f64::max);
        let leak_max = leak_abs_zs.iter().copied().fold(0.0f64, f64::max);

        p3a_rows.push(Panel3ACurveRow {
            idx,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            real_verified: real_ok,
            sim_verified: sim_ok,
            dist_aucs,
            dist_abs_zs,
            dist_max_abs_z: dist_max,
            distinguished: dist_max > cfg.p3a_distinguish_z_gate,
            leak_aucs,
            leak_abs_zs,
            leak_mi_bc,
            leak_max_abs_z: leak_max,
            leaked: leak_max > cfg.p3a_leakage_z_gate,
        });
    }

    let n_obs = (p3a_rows.len() * 4) as f64;
    let panel3a_summary = Panel3ASummary {
        total_curves: p3a_rows.len(),
        total_real_transcripts: p3a_rows.len() * cfg.p3a_transcripts,
        total_real_verified: p3a_rows.iter().map(|r| r.real_verified).sum(),
        total_sim_transcripts: p3a_rows.len() * cfg.p3a_transcripts,
        total_sim_verified: p3a_rows.iter().map(|r| r.sim_verified).sum(),
        mean_dist_auc: p3a_rows
            .iter()
            .flat_map(|r| r.dist_aucs.iter().copied())
            .sum::<f64>()
            / n_obs,
        max_dist_abs_z: p3a_rows
            .iter()
            .map(|r| r.dist_max_abs_z)
            .fold(0.0f64, f64::max),
        curves_distinguished: p3a_rows.iter().filter(|r| r.distinguished).count(),
        mean_leak_auc: p3a_rows
            .iter()
            .flat_map(|r| r.leak_aucs.iter().copied())
            .sum::<f64>()
            / n_obs,
        mean_leak_mi_bc: p3a_rows
            .iter()
            .flat_map(|r| r.leak_mi_bc.iter().copied())
            .sum::<f64>()
            / n_obs,
        max_leak_abs_z: p3a_rows
            .iter()
            .map(|r| r.leak_max_abs_z)
            .fold(0.0f64, f64::max),
        curves_leaked: p3a_rows.iter().filter(|r| r.leaked).count(),
    };

    // =========================================================================
    // Panel 3B: Cold Unbiased-LLL / Passive Non-Repeating Algebra / HVZK-ROS
    // =========================================================================
    let mut rng_3b_hnp = SplitMix64::new(cfg.streams["panel3b_unbiased_hnp"]);
    let mut rng_3b_alg = SplitMix64::new(cfg.streams["panel3b_passive_algebra"]);
    let mut rng_3b_ros = SplitMix64::new(cfg.streams["panel3b_hvzk_ros"]);

    let mut p3b_rows = Vec::with_capacity(cold_curves.len());
    for (idx, curve) in cold_curves.iter().enumerate() {
        let k = rng_3b_hnp.range_in(1, curve.n);
        let q = curve.mul(k, curve.g);

        // Probe 1: Unbiased-nonce LLL (r_i uniform in [0, N-1], no MSB bias)
        let mut unb_sigs = Vec::with_capacity(cfg.p3b_unbiased_hnp_d);
        for _ in 0..cfg.p3b_unbiased_hnp_d {
            let r = rng_3b_hnp.range_in(1, curve.n);
            let c = rng_3b_hnp.range_in(1, curve.n);
            let tr = schnorr_sign_with_nonce(curve, k, r, c);
            assert!(schnorr_verify(curve, q, &tr));
            unb_sigs.push(tr);
        }
        let unb_res = solve_hnp_kannan_lll(curve, q, &unb_sigs, cfg.p2_leaked_msb_bits);

        // Probe 2: Passive non-repeating Schnorr transcript algebra
        let m_pass = cfg.p3b_passive_transcripts;
        let mut used_nonces = Vec::with_capacity(m_pass);
        let mut pass_trs: Vec<SchnorrTranscript> = Vec::with_capacity(m_pass);
        while pass_trs.len() < m_pass {
            let r = rng_3b_alg.range_in(1, curve.n);
            if used_nonces.contains(&r) {
                continue;
            }
            used_nonces.push(r);
            let c = rng_3b_alg.range_in(1, curve.n);
            let tr = schnorr_sign_with_nonce(curve, k, r, c);
            assert!(schnorr_verify(curve, q, &tr));
            pass_trs.push(tr);
        }
        let mut ps_pairs = 0usize;
        let mut ps_hits = 0usize;
        for i in 0..m_pass {
            for j in (i + 1)..m_pass {
                if pass_trs[i].c != pass_trs[j].c {
                    ps_pairs += 1;
                    if let (Some(kc), _) = extract_nonce_reuse(curve.n, &pass_trs[i], &pass_trs[j]) {
                        if curve.mul(kc, curve.g) == q {
                            ps_hits += 1;
                        }
                    }
                }
            }
        }
        let mut aff_tested = 0usize;
        let mut aff_hits = 0usize;
        for tr in &pass_trs {
            // Test direct ratio s_i * c_i^{-1} mod N (equals k iff nonce r_i == 0)
            if tr.c != 0 {
                aff_tested += 1;
                if let Some(inv_c) = crate::ec::inv_mod(tr.c, curve.n) {
                    let kc = mul_mod(tr.s, inv_c, curve.n);
                    if curve.mul(kc, curve.g) == q {
                        aff_hits += 1;
                    }
                }
            }
        }

        // Probe 3: HVZK-self-simulated ROS linear combinations (no signing oracle)
        let ell = (64 - (curve.n - 1).leading_zeros()) as usize;
        let mut sim_trs = Vec::with_capacity(ell);
        let mut r_sum = Point::Infinity;
        let mut c_sum = 0u64;
        let mut s_sum = 0u64;
        for _ in 0..ell {
            let tr = schnorr_hvzk_simulate(curve, q, &mut rng_3b_ros);
            r_sum = curve.add(r_sum, tr.r_pt);
            c_sum = add_mod(c_sum, tr.c, curve.n);
            s_sum = add_mod(s_sum, tr.s, curve.n);
            sim_trs.push(tr);
        }
        let sum_tr = SchnorrTranscript {
            r_pt: r_sum,
            c: c_sum,
            s: s_sum,
        };
        let sum_valid = schnorr_verify(curve, q, &sum_tr);
        let (rx, ry) = match r_sum {
            Point::Affine(x, y) => (x, y),
            Point::Infinity => (0, 0),
        };
        let target_c = hash_challenge(curve.n, 0x4856_5a4b_524f_5331, rx, ry, idx as u64 + 1);
        let target_forged = c_sum == target_c && sum_valid;

        let mut hvzk_ros_k_rec = false;
        for tr in &sim_trs {
            if tr.c != sum_tr.c {
                if let (Some(kc), _) = extract_nonce_reuse(curve.n, &sum_tr, tr) {
                    if curve.mul(kc, curve.g) == q {
                        hvzk_ros_k_rec = true;
                    }
                }
            }
        }

        p3b_rows.push(Panel3BCurveRow {
            idx,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            unbiased_hnp_recovered: unb_res.verified && unb_res.k_rec == k,
            unbiased_hnp_steps: unb_res.lll_steps,
            passive_ps_pairs_tested: ps_pairs,
            passive_ps_hits: ps_hits,
            passive_affine_tested: aff_tested,
            passive_affine_hits: aff_hits,
            hvzk_ros_ell: ell,
            hvzk_ros_sum_valid: sum_valid,
            hvzk_ros_target_hash_forged: target_forged,
            hvzk_ros_k_recovered: hvzk_ros_k_rec,
        });
    }

    let panel3b_summary = Panel3BSummary {
        total_curves: p3b_rows.len(),
        unbiased_hnp_recoveries: p3b_rows.iter().filter(|r| r.unbiased_hnp_recovered).count(),
        passive_algebra_curves_broken: p3b_rows
            .iter()
            .filter(|r| r.passive_ps_hits > 0 || r.passive_affine_hits > 0)
            .count(),
        total_passive_ps_pairs: p3b_rows.iter().map(|r| r.passive_ps_pairs_tested).sum(),
        total_passive_ps_hits: p3b_rows.iter().map(|r| r.passive_ps_hits).sum(),
        total_passive_affine_hits: p3b_rows.iter().map(|r| r.passive_affine_hits).sum(),
        hvzk_ros_sum_valid_count: p3b_rows.iter().filter(|r| r.hvzk_ros_sum_valid).count(),
        hvzk_ros_target_forgeries: p3b_rows
            .iter()
            .filter(|r| r.hvzk_ros_target_hash_forged)
            .count(),
        hvzk_ros_k_recoveries: p3b_rows.iter().filter(|r| r.hvzk_ros_k_recovered).count(),
    };

    // =========================================================================
    // Panel 4: E2E Head-to-Head Benchmarks (W = 16 Negation Pollard Rho)
    // =========================================================================
    let mut rng_p4_t = SplitMix64::new(cfg.streams["panel4_rho_targets"]);
    let mut rng_p4_w = SplitMix64::new(cfg.streams["panel4_rho_walks"]);

    let mut p4_rows = Vec::with_capacity(cold_curves.len());
    for (idx, curve) in cold_curves.iter().enumerate() {
        let mut verified = 0usize;
        let mut ops_sum = 0u64;
        let mut us_sum = 0.0f64;
        let mut restarts_sum = 0u64;
        let mut ram_bytes = 0usize;

        for _ in 0..cfg.p4_rho_targets {
            let k = rng_p4_t.range_in(1, curve.n);
            let q = curve.mul(k, curve.g);
            let t0 = Instant::now();
            let rr = pollard_rho_negation(curve, q, cfg.p4_rho_width, &mut rng_p4_w);
            us_sum += t0.elapsed().as_secs_f64() * 1e6;
            ops_sum += rr.ec_ops;
            restarts_sum += rr.restarts;
            ram_bytes = rr.walk_ram_bytes;
            if rr.verified && rr.k_rec == k {
                verified += 1;
            }
        }

        p4_rows.push(Panel4CurveRow {
            idx,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            rho_verified: verified,
            rho_targets: cfg.p4_rho_targets,
            rho_mean_ops: (ops_sum as f64) / (cfg.p4_rho_targets as f64),
            rho_mean_wall_us: us_sum / (cfg.p4_rho_targets as f64),
            rho_restarts: restarts_sum,
            rho_walk_ram_bytes: ram_bytes,
        });
    }

    let p4_ln_n: Vec<f64> = p4_rows.iter().map(|r| (r.n as f64).ln()).collect();
    let p4_y: Vec<f64> = p4_rows.iter().map(|r| r.rho_mean_ops.ln()).collect();
    let (p4_ols, p4_lo, p4_hi) = ols_slope_ci95(&p4_ln_n, &p4_y);

    let panel4_summary = Panel4Summary {
        total_curves: p4_rows.len(),
        total_rho_targets: p4_rows.iter().map(|r| r.rho_targets).sum(),
        total_rho_verified: p4_rows.iter().map(|r| r.rho_verified).sum(),
        rho_ops_ols: p4_ols,
        rho_ops_ols_ci95: (p4_lo, p4_hi),
        rho_walk_ram_bytes: p4_rows.first().map(|r| r.rho_walk_ram_bytes).unwrap_or(0),
        ps_control_ok: p1_rows
            .iter()
            .filter(|r| r.reuse_ok == r.reuse_trials && r.affine_ok == r.affine_trials)
            .count(),
        ps_cold_ok: panel3b_summary.passive_algebra_curves_broken,
        ros_control_ok: panel1_summary.total_ros_fresh_ok,
        ros_cold_k_ok: panel3b_summary.hvzk_ros_k_recoveries,
        hnp_control_ok: panel2_summary.total_hnp_recovered,
        hnp_cold_ok: panel3b_summary.unbiased_hnp_recoveries,
    };

    FullResults {
        panel1_summary,
        panel1_curves: p1_rows,
        panel2_summary,
        panel2_curves: p2_rows,
        panel3a_summary,
        panel3a_curves: p3a_rows,
        panel3b_summary,
        panel3b_curves: p3b_rows,
        panel4_summary,
        panel4_curves: p4_rows,
        total_wall_s: t_start.elapsed().as_secs_f64(),
    }
}
