#![forbid(unsafe_code)]

mod fp_curve;
mod gf2n;
mod ic;
mod json_io;
mod koblitz;
mod linalg;
mod rho;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use fp_curve::{FpCurve, FpPoint};
use gf2n::Gf2n;
use ic::{run_engineered_fp_ic, run_engineered_koblitz_ic, run_naive_koblitz_ic};
use json_io::{parse_seeds_json, SeedsConfig};
use koblitz::{KPoint, KoblitzCurve};
use linalg::SplitMix64;
use rho::{solve_fp_rho_neg, solve_koblitz_rho_2n};

const MOD_R_PER_GAE: f64 = 25.0;

fn ols_slope_intercept(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = num / den;
    let intercept = my - slope * mx;
    (slope, intercept)
}

fn verify_koblitz_frobenius(curve: &KoblitzCurve, samples: usize, seed: u64) -> (usize, usize) {
    let mut rng = SplitMix64::new(seed);
    let mut pass = 0usize;
    let mut ops = 0u64;
    for _ in 0..samples {
        let k = 1 + (rng.next() % (curve.r - 1));
        let p = curve.mul(k, curve.g, &mut ops);
        let tp = curve.frob(p);
        let t2p = curve.frob(tp);
        let two_p = curve.add(p, p, &mut ops);
        // tau^2(P) - mu*tau(P) + 2*P = O
        let lhs = if curve.mu == 1 {
            curve.add(curve.sub(t2p, tp, &mut ops), two_p, &mut ops)
        } else {
            curve.add(curve.add(t2p, tp, &mut ops), two_p, &mut ops)
        };
        let eig = curve.mul(curve.lambda_tau, p, &mut ops);
        // Also check orbit size is exact 2n and canonicalization identity holds
        let (canon, s, j) = curve.canon_orbit(p);
        let mut tj_p = p;
        for _ in 0..j {
            tj_p = curve.frob(tj_p);
        }
        let recon = if s >= 0 { tj_p } else { curve.neg(tj_p) };
        if lhs == KPoint::Inf && eig == tp && recon == canon {
            pass += 1;
        }
    }
    (pass, samples)
}

fn verify_fp_frobenius_trivial(curve: &FpCurve, samples: usize, seed: u64) -> (usize, usize) {
    let mut rng = SplitMix64::new(seed);
    let mut trivial = 0usize;
    let mut ops = 0u64;
    for _ in 0..samples {
        let k = 1 + (rng.next() % (curve.r - 1));
        let p = curve.mul(k, curve.g, &mut ops);
        if curve.frob(p) == p {
            trivial += 1;
        }
    }
    (trivial, samples)
}

fn run_all(cfg: &SeedsConfig) -> String {
    let t_start = Instant::now();

    let mut panel1_rows = Vec::new();
    let mut panel2_rows = Vec::new();
    let mut k_retune_rows = Vec::new();
    let mut panel3_rows = Vec::new();

    let mut total_frob_pass = 0usize;
    let mut total_frob_checks = 0usize;
    let mut all_compression_exact = true;
    let mut panel1_min_total_ops_speedup = f64::INFINITY;
    let mut panel1_min_harvest_speedup = f64::INFINITY;
    let mut panel1_min_wall_speedup = f64::INFINITY;
    let mut panel1_verified_solves = 0usize;
    let mut panel1_total_solves = 0usize;

    let mut p2_log_norb = Vec::new();
    let mut p2_log_harvest_ops = Vec::new();
    let mut p2_log_setup_gae = Vec::new();
    let mut p2_log_cold_gae = Vec::new();
    let mut p2_log_desc_ops = Vec::new();
    let mut p2_log_rho_ops = Vec::new();
    let mut panel2_koblitz_verified_solves = 0usize;
    let mut panel2_koblitz_total_solves = 0usize;
    let mut panel2_min_cold_over_rho = f64::INFINITY;
    let mut panel2_min_retune_cold_over_rho = f64::INFINITY;
    let mut all_fb_logs_ok = true;

    // Panels 1 & 2: Binary Koblitz E_a(F_{2^n}), n in {13, 17, 19, 23}
    for ks in &cfg.koblitz_curves {
        let curve = KoblitzCurve {
            field: Gf2n::new(ks.n, ks.poly),
            a: ks.a,
            mu: ks.mu,
            cofactor: ks.cofactor,
            r: ks.r,
            g: KPoint::Aff { x: ks.gx, y: ks.gy },
            lambda_tau: ks.lambda_tau,
        };
        assert!(curve.is_on_curve(curve.g));

        // 1. Frobenius law & orbit exactness check
        let (fpass, ftotal) =
            verify_koblitz_frobenius(&curve, cfg.frobenius_check_samples_per_curve, ks.seed ^ 0xF0B);
        total_frob_pass += fpass;
        total_frob_checks += ftotal;

        // Deterministic targets
        let mut t_rng = SplitMix64::new(ks.seed ^ 0xA1B2_C3D4);
        let mut dummy_ops = 0u64;
        let mut targets = Vec::with_capacity(cfg.koblitz_targets_per_curve);
        for _ in 0..cfg.koblitz_targets_per_curve {
            let k = 1 + (t_rng.next() % (ks.r - 1));
            targets.push(curve.mul(k, curve.g, &mut dummy_ops));
        }

        // Panel 1: naive vs engineered setup
        let naive = run_naive_koblitz_ic(&curve, ks.k_orb, &targets, ks.seed ^ 0x1111);
        let eng_p1 = run_engineered_koblitz_ic(&curve, ks.k_orb, &targets, ks.seed ^ 0x2222);

        let expected_comp = (2 * ks.n) as f64;
        if (eng_p1.compression_ratio - expected_comp).abs() > 1e-9 {
            all_compression_exact = false;
        }
        if !naive.all_fb_logs_verified || !eng_p1.all_fb_logs_verified {
            all_fb_logs_ok = false;
        }
        panel1_verified_solves += naive.targets_verified + eng_p1.targets_verified;
        panel1_total_solves += naive.targets_total + eng_p1.targets_total;

        let naive_total_ops = (naive.fb_build_ops + naive.harvest_ops + naive.la_mod_r_ops) as f64;
        let eng_total_ops = (eng_p1.fb_build_ops + eng_p1.harvest_ops + eng_p1.la_mod_r_ops) as f64;
        let total_ops_speedup = naive_total_ops / eng_total_ops.max(1.0);
        let harvest_speedup = (naive.harvest_ops as f64) / (eng_p1.harvest_ops as f64).max(1.0);
        let la_speedup = (naive.la_mod_r_ops as f64) / (eng_p1.la_mod_r_ops as f64).max(1.0);
        let wall_speedup = naive.setup_wall_ms / eng_p1.setup_wall_ms.max(1e-4);

        panel1_min_total_ops_speedup = panel1_min_total_ops_speedup.min(total_ops_speedup);
        panel1_min_harvest_speedup = panel1_min_harvest_speedup.min(harvest_speedup);
        panel1_min_wall_speedup = panel1_min_wall_speedup.min(wall_speedup);

        panel1_rows.push(format!(
            concat!(
                "    {{\"id\":\"{}\",\"n\":{},\"a\":{},\"r\":{},\"n_orbits\":{},\"k_orb\":{},",
                "\"expanded_fb\":{},\"compression_ratio\":{:.2},\"frob_pass\":{},\"frob_total\":{},",
                "\"naive_vars\":{},\"naive_relations\":{},\"naive_harvest_ops\":{},\"naive_la_mod_r_ops\":{},\"naive_setup_wall_ms\":{:.3},",
                "\"naive_verified\":{},\"eng_relations\":{},\"eng_direct_hits\":{},\"eng_lp_merges\":{},\"eng_lp_table\":{},",
                "\"eng_harvest_ops\":{},\"eng_la_mod_r_ops\":{},",
                "\"eng_core_vars\":{},\"eng_peeled_vars\":{},\"eng_wiedemann_deg\":{},",
                "\"eng_setup_wall_ms\":{:.3},\"eng_verified\":{},",
                "\"harvest_speedup\":{:.2},\"la_speedup\":{:.2},\"total_ops_speedup\":{:.2},\"wall_speedup\":{:.2}}}"
            ),
            ks.id,
            ks.n,
            ks.a,
            ks.r,
            ks.n_orbits,
            ks.k_orb,
            eng_p1.expanded_fb_size,
            eng_p1.compression_ratio,
            fpass,
            ftotal,
            naive.n_vars,
            naive.relations_harvested,
            naive.harvest_ops,
            naive.la_mod_r_ops,
            naive.setup_wall_ms,
            naive.targets_verified,
            eng_p1.relations_harvested,
            eng_p1.direct_hits,
            eng_p1.lp_merges,
            eng_p1.lp_table_entries,
            eng_p1.harvest_ops,
            eng_p1.la_mod_r_ops,
            eng_p1.core_vars,
            eng_p1.peeled_vars,
            eng_p1.wiedemann_degree,
            eng_p1.setup_wall_ms,
            eng_p1.targets_verified,
            harvest_speedup,
            la_speedup,
            total_ops_speedup,
            wall_speedup
        ));

        // Panel 2: 8 independent cold runs of engineered Koblitz IC vs 8 matched 2n-Frobenius W=16 Pollard rho
        let mut setup_gaes = Vec::with_capacity(targets.len());
        let mut harvest_list = Vec::with_capacity(targets.len());
        let mut la_gae_list = Vec::with_capacity(targets.len());
        let mut desc_list = Vec::with_capacity(targets.len());
        let mut cold_gaes = Vec::with_capacity(targets.len());
        let mut ic_ram_sum = 0usize;
        let mut ic_verified_here = 0usize;

        let mut rho_ops_list = Vec::with_capacity(targets.len());
        let mut rho_restarts = 0u64;
        let mut rho_ram_bytes = 0usize;
        let mut rho_verified_here = 0usize;
        let mut rho_wall_ms = 0.0f64;
        let mut ic_cold_wall_ms = 0.0f64;

        for (ti, &q) in targets.iter().enumerate() {
            let run = run_engineered_koblitz_ic(
                &curve,
                ks.k_orb,
                &[q],
                ks.seed ^ ((ti as u64 + 100).wrapping_mul(0x3C6E_F372_FE94_F82B)),
            );
            if !run.all_fb_logs_verified {
                all_fb_logs_ok = false;
            }
            ic_verified_here += run.targets_verified;
            let s_gae = run.setup_gae(MOD_R_PER_GAE);
            let d_ops = run.mean_descent_ops();
            setup_gaes.push(s_gae);
            harvest_list.push((run.fb_build_ops + run.harvest_ops) as f64);
            la_gae_list.push(run.la_mod_r_ops as f64 / MOD_R_PER_GAE);
            desc_list.push(d_ops);
            cold_gaes.push(s_gae + d_ops);
            ic_ram_sum += run.setup_ram_bytes;
            ic_cold_wall_ms += run.setup_wall_ms + run.descent_wall_ms;

            let tr0 = Instant::now();
            let rr = solve_koblitz_rho_2n(
                &curve,
                q,
                ks.seed ^ ((ti as u64 + 500).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
            );
            rho_wall_ms += tr0.elapsed().as_secs_f64() * 1000.0;
            if rr.verified && rr.recovered_k < ks.r {
                rho_verified_here += 1;
            }
            rho_ops_list.push(rr.group_ops as f64);
            rho_restarts += rr.restarts;
            rho_ram_bytes = rr.ram_bytes;
        }

        panel2_koblitz_verified_solves += ic_verified_here.min(rho_verified_here);
        panel2_koblitz_total_solves += targets.len();

        let mean_harvest = mean(&harvest_list);
        let mean_la_gae = mean(&la_gae_list);
        let mean_setup = mean(&setup_gaes);
        let mean_desc = mean(&desc_list);
        let mean_cold = mean(&cold_gaes);
        let mean_rho = mean(&rho_ops_list);
        let mean_ic_ram = ic_ram_sum / targets.len();
        let setup_share_pct = 100.0 * mean_setup / mean_cold;
        let cold_over_rho = mean_cold / mean_rho;
        let online_over_rho = mean_desc / mean_rho;
        let l_star_live = mean_setup / (mean_rho - mean_desc).max(1.0);
        let s_ic_cold = mean_cold / (ks.r as f64).sqrt();
        let s_rho = mean_rho / (ks.r as f64).sqrt();

        panel2_min_cold_over_rho = panel2_min_cold_over_rho.min(cold_over_rho);

        p2_log_norb.push((ks.n_orbits as f64).ln());
        p2_log_harvest_ops.push(mean_harvest.ln());
        p2_log_setup_gae.push(mean_setup.ln());
        p2_log_cold_gae.push(mean_cold.ln());
        p2_log_desc_ops.push(mean_desc.ln());
        p2_log_rho_ops.push(mean_rho.ln());

        panel2_rows.push(format!(
            concat!(
                "    {{\"id\":\"{}\",\"n\":{},\"a\":{},\"r\":{},\"n_orbits\":{},\"k_orb\":{},",
                "\"mean_harvest_ops\":{:.2},\"mean_la_gae\":{:.2},\"mean_setup_gae\":{:.2},",
                "\"mean_descent_ops\":{:.2},\"mean_cold_gae\":{:.2},\"mean_rho_ops\":{:.2},",
                "\"setup_share_pct\":{:.2},\"cold_over_rho\":{:.3},\"online_over_rho\":{:.4},",
                "\"l_star_live\":{:.2},\"s_ic_cold\":{:.4},\"s_rho\":{:.4},",
                "\"ic_ram_bytes\":{},\"rho_ram_bytes\":{},\"rho_restarts\":{},",
                "\"ic_cold_wall_ms\":{:.3},\"rho_wall_ms\":{:.3},",
                "\"ic_verified\":{},\"rho_verified\":{},\"targets\":{}}}"
            ),
            ks.id,
            ks.n,
            ks.a,
            ks.r,
            ks.n_orbits,
            ks.k_orb,
            mean_harvest,
            mean_la_gae,
            mean_setup,
            mean_desc,
            mean_cold,
            mean_rho,
            setup_share_pct,
            cold_over_rho,
            online_over_rho,
            l_star_live,
            s_ic_cold,
            s_rho,
            mean_ic_ram,
            rho_ram_bytes,
            rho_restarts,
            ic_cold_wall_ms / targets.len() as f64,
            rho_wall_ms / targets.len() as f64,
            ic_verified_here,
            rho_verified_here,
            targets.len()
        ));

        // K-retune sweep across {0.5, 1.0, 1.5, 2.0} * k_orb (auditing LEAD-ICB-koblitz-setup-phase-cost K-retune lever)
        for &mult in &cfg.k_retune_multipliers {
            let k_try = ((ks.k_orb as f64 * mult).round() as usize).max(4);
            let r_try = run_engineered_koblitz_ic(
                &curve,
                k_try,
                &targets[..2],
                ks.seed ^ ((k_try as u64).wrapping_mul(0x7F4A_7C15)),
            );
            let cold_try = r_try.setup_gae(MOD_R_PER_GAE) + r_try.mean_descent_ops();
            let ratio_try = cold_try / mean_rho;
            panel2_min_retune_cold_over_rho = panel2_min_retune_cold_over_rho.min(ratio_try);
            if !r_try.all_fb_logs_verified || r_try.targets_verified != 2 {
                all_fb_logs_ok = false;
            }
            k_retune_rows.push(format!(
                concat!(
                    "    {{\"id\":\"{}\",\"mult\":{:.1},\"k_orb\":{},\"setup_gae\":{:.2},",
                    "\"descent_ops\":{:.2},\"cold_gae\":{:.2},\"cold_over_rho\":{:.3},\"verified\":{}}}"
                ),
                ks.id,
                mult,
                k_try,
                r_try.setup_gae(MOD_R_PER_GAE),
                r_try.mean_descent_ops(),
                cold_try,
                ratio_try,
                r_try.targets_verified
            ));
        }
    }

    // Panel 2 OLS scaling exponents vs log(N_orb) (full n=13..23 and asymptotic n=17..23)
    let (alpha_harvest, _) = ols_slope_intercept(&p2_log_norb, &p2_log_harvest_ops);
    let (alpha_setup, intercept_setup) = ols_slope_intercept(&p2_log_norb, &p2_log_setup_gae);
    let (alpha_cold, _) = ols_slope_intercept(&p2_log_norb, &p2_log_cold_gae);
    let (alpha_desc, _) = ols_slope_intercept(&p2_log_norb, &p2_log_desc_ops);
    let (alpha_rho, intercept_rho) = ols_slope_intercept(&p2_log_norb, &p2_log_rho_ops);
    let (alpha_setup_n17_23, intercept_setup_n17_23) =
        ols_slope_intercept(&p2_log_norb[1..], &p2_log_setup_gae[1..]);
    let (alpha_rho_n17_23, intercept_rho_n17_23) =
        ols_slope_intercept(&p2_log_norb[1..], &p2_log_rho_ops[1..]);

    // Panel 3: Prime-Field E(F_p) (n = 1) Comparison (8 curves x 8 cold solves = 64/64)
    let mut fp_frob_trivial_pass = 0usize;
    let mut fp_frob_checks = 0usize;
    let mut panel3_fp_verified_solves = 0usize;
    let mut panel3_fp_total_solves = 0usize;
    let mut panel3_min_cold_over_rho = f64::INFINITY;
    let mut fp_all_compression_2 = true;

    let mut p3_log_norb = Vec::new();
    let mut p3_log_setup_gae = Vec::new();
    let mut p3_log_rho_ops = Vec::new();

    for fs in &cfg.fp_curves {
        let curve = FpCurve {
            p: fs.p,
            a: fs.a,
            b: fs.b,
            r: fs.r,
            g: FpPoint::Aff { x: fs.gx, y: fs.gy },
        };
        assert!(curve.is_on_curve(curve.g));

        let (triv, fchk) =
            verify_fp_frobenius_trivial(&curve, cfg.frobenius_check_samples_per_curve, fs.seed ^ 0xF0B);
        fp_frob_trivial_pass += triv;
        fp_frob_checks += fchk;

        let mut t_rng = SplitMix64::new(fs.seed ^ 0xA1B2_C3D4);
        let mut dummy_ops = 0u64;
        let mut targets = Vec::with_capacity(cfg.fp_targets_per_curve);
        for _ in 0..cfg.fp_targets_per_curve {
            let k = 1 + (t_rng.next() % (fs.r - 1));
            targets.push(curve.mul(k, curve.g, &mut dummy_ops));
        }

        let mut setup_gaes = Vec::with_capacity(targets.len());
        let mut desc_list = Vec::with_capacity(targets.len());
        let mut cold_gaes = Vec::with_capacity(targets.len());
        let mut rho_ops_list = Vec::with_capacity(targets.len());
        let mut ic_verified_here = 0usize;
        let mut rho_verified_here = 0usize;
        let mut ic_ram_sum = 0usize;
        let mut rho_ram_bytes = 0usize;
        let mut comp_ratio = 0.0f64;

        for (ti, &q) in targets.iter().enumerate() {
            let run = run_engineered_fp_ic(
                &curve,
                fs.k_orb,
                &[q],
                fs.seed ^ ((ti as u64 + 100).wrapping_mul(0x3C6E_F372_FE94_F82B)),
            );
            comp_ratio = run.compression_ratio;
            if (comp_ratio - 2.0).abs() > 1e-9 {
                fp_all_compression_2 = false;
            }
            if !run.all_fb_logs_verified {
                all_fb_logs_ok = false;
            }
            ic_verified_here += run.targets_verified;
            let s_gae = run.setup_gae(MOD_R_PER_GAE);
            let d_ops = run.mean_descent_ops();
            setup_gaes.push(s_gae);
            desc_list.push(d_ops);
            cold_gaes.push(s_gae + d_ops);
            ic_ram_sum += run.setup_ram_bytes;

            let rr = solve_fp_rho_neg(
                &curve,
                q,
                fs.seed ^ ((ti as u64 + 500).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
            );
            if rr.verified && rr.recovered_k < fs.r {
                rho_verified_here += 1;
            }
            rho_ops_list.push(rr.group_ops as f64);
            rho_ram_bytes = rr.ram_bytes;
        }

        panel3_fp_verified_solves += ic_verified_here.min(rho_verified_here);
        panel3_fp_total_solves += targets.len();

        let n_orbits_fp = (fs.r - 1) / 2;
        let mean_setup = mean(&setup_gaes);
        let mean_desc = mean(&desc_list);
        let mean_cold = mean(&cold_gaes);
        let mean_rho = mean(&rho_ops_list);
        let cold_over_rho = mean_cold / mean_rho;
        let setup_share_pct = 100.0 * mean_setup / mean_cold;
        panel3_min_cold_over_rho = panel3_min_cold_over_rho.min(cold_over_rho);

        p3_log_norb.push((n_orbits_fp as f64).ln());
        p3_log_setup_gae.push(mean_setup.ln());
        p3_log_rho_ops.push(mean_rho.ln());

        panel3_rows.push(format!(
            concat!(
                "    {{\"id\":\"{}\",\"bits\":{},\"p\":{},\"r\":{},\"n_orbits\":{},\"k_orb\":{},",
                "\"frob_trivial_pass\":{},\"frob_checks\":{},\"compression_ratio\":{:.2},",
                "\"mean_setup_gae\":{:.2},\"mean_descent_ops\":{:.2},\"mean_cold_gae\":{:.2},",
                "\"mean_rho_ops\":{:.2},\"setup_share_pct\":{:.2},\"cold_over_rho\":{:.3},",
                "\"ic_ram_bytes\":{},\"rho_ram_bytes\":{},",
                "\"ic_verified\":{},\"rho_verified\":{},\"targets\":{}}}"
            ),
            fs.id,
            fs.bits,
            fs.p,
            fs.r,
            n_orbits_fp,
            fs.k_orb,
            triv,
            fchk,
            comp_ratio,
            mean_setup,
            mean_desc,
            mean_cold,
            mean_rho,
            setup_share_pct,
            cold_over_rho,
            ic_ram_sum / targets.len(),
            rho_ram_bytes,
            ic_verified_here,
            rho_verified_here,
            targets.len()
        ));
    }

    let (alpha_setup_fp, _) = ols_slope_intercept(&p3_log_norb, &p3_log_setup_gae);
    let (alpha_rho_fp, _) = ols_slope_intercept(&p3_log_norb, &p3_log_rho_ops);

    // Calibrated Extrapolation to ECC2K-130, K-163, K-233 (and matched prime-field n=1!)
    let mut extrap_rows = Vec::new();
    let ln2 = core::f64::consts::LN_2;
    let mut min_extrap_l_star_ecc2k130 = 0.0f64;

    for ex in &cfg.extrapolation_curves {
        let log2_2n = (2.0 * ex.n as f64).log2();
        let log2_norb_k = ex.log2_r - log2_2n;
        let ln_norb_k = log2_norb_k * ln2;

        // 1) Asymptotic exact 2/3-vs-1/2 model (balanced K = N_orb^{1/3}, 1LP M = sqrt(3 K N_orb))
        let asym_log2_setup = (2.0 / 3.0) * log2_norb_k + 0.5 * 3.0f64.log2();
        let asym_log2_rho = 0.5 * log2_norb_k + 0.5 * (core::f64::consts::FRAC_PI_2).log2();
        let asym_log2_l_star = asym_log2_setup - asym_log2_rho;

        // 2) Calibrated empirical OLS extrapolation from Panel 2 asymptotic regime (n=17..23)
        let emp_log2_setup = (intercept_setup_n17_23 + alpha_setup_n17_23 * ln_norb_k) / ln2;
        let emp_log2_rho = (intercept_rho_n17_23 + alpha_rho_n17_23 * ln_norb_k) / ln2;
        let emp_log2_l_star = emp_log2_setup - emp_log2_rho;
        let _ = (intercept_setup, intercept_rho);

        // 3) Matched prime-field E(F_p) (n=1, 2-fold negation only) asymptotic break-even
        let log2_norb_fp = ex.log2_r - 1.0;
        let fp_asym_log2_setup = (2.0 / 3.0) * log2_norb_fp + 0.5 * 3.0f64.log2();
        let fp_asym_log2_rho = 0.5 * log2_norb_fp + 0.5 * (core::f64::consts::FRAC_PI_2).log2();
        let fp_asym_log2_l_star = fp_asym_log2_setup - fp_asym_log2_rho;

        if ex.id == "ECC2K-130" {
            min_extrap_l_star_ecc2k130 = emp_log2_l_star.min(asym_log2_l_star);
        }

        extrap_rows.push(format!(
            concat!(
                "    {{\"id\":\"{}\",\"n\":{},\"log2_r\":{:.1},\"log2_n_orbits_koblitz\":{:.2},",
                "\"asym_log2_setup\":{:.2},\"asym_log2_rho\":{:.2},\"asym_log2_l_star\":{:.2},",
                "\"emp_log2_setup\":{:.2},\"emp_log2_rho\":{:.2},\"emp_log2_l_star\":{:.2},",
                "\"fp_asym_log2_setup\":{:.2},\"fp_asym_log2_rho\":{:.2},\"fp_asym_log2_l_star\":{:.2},",
                "\"fp_over_koblitz_setup_bits\":{:.2}}}"
            ),
            ex.id,
            ex.n,
            ex.log2_r,
            log2_norb_k,
            asym_log2_setup,
            asym_log2_rho,
            asym_log2_l_star,
            emp_log2_setup,
            emp_log2_rho,
            emp_log2_l_star,
            fp_asym_log2_setup,
            fp_asym_log2_rho,
            fp_asym_log2_l_star,
            fp_asym_log2_setup - asym_log2_setup
        ));
    }

    let frob_exact_pct = 100.0 * (total_frob_pass as f64) / (total_frob_checks as f64);
    let fp_frob_trivial_pct = 100.0 * (fp_frob_trivial_pass as f64) / (fp_frob_checks as f64);
    let elapsed_s = t_start.elapsed().as_secs_f64();

    let falsifier_triggered = !all_compression_exact
        || !all_fb_logs_ok
        || !fp_all_compression_2
        || total_frob_pass != total_frob_checks
        || fp_frob_trivial_pass != fp_frob_checks
        || panel1_verified_solves != panel1_total_solves
        || panel2_koblitz_verified_solves != panel2_koblitz_total_solves
        || panel3_fp_verified_solves != panel3_fp_total_solves;

    format!(
        concat!(
            "{{\n",
            "  \"experiment\": \"BIN-PRIME-KOBLITZ-SETUP-PHASE-VS-RHO-20261225\",\n",
            "  \"spec_id\": \"EXP-BPKS-001\",\n",
            "  \"lead_id\": \"LEAD-ICB-koblitz-setup-phase-cost\",\n",
            "  \"elapsed_s\": {:.4},\n",
            "  \"falsifier_triggered\": {},\n",
            "  \"transfers_to_prime_field_fp\": false,\n",
            "  \"panel1_frobenius_exact_pct\": {:.2},\n",
            "  \"panel1_frobenius_pass\": {},\n",
            "  \"panel1_frobenius_total\": {},\n",
            "  \"panel1_all_2n_compression_exact\": {},\n",
            "  \"panel1_min_total_ops_speedup\": {:.2},\n",
            "  \"panel1_min_harvest_speedup\": {:.2},\n",
            "  \"panel1_min_wall_speedup\": {:.2},\n",
            "  \"panel1_verified_solves\": {},\n",
            "  \"panel1_total_solves\": {},\n",
            "  \"panel2_alpha_harvest\": {:.4},\n",
            "  \"panel2_alpha_setup\": {:.4},\n",
            "  \"panel2_alpha_setup_n17_23\": {:.4},\n",
            "  \"panel2_alpha_cold\": {:.4},\n",
            "  \"panel2_alpha_descent\": {:.4},\n",
            "  \"panel2_alpha_rho\": {:.4},\n",
            "  \"panel2_alpha_rho_n17_23\": {:.4},\n",
            "  \"panel2_min_cold_over_rho\": {:.3},\n",
            "  \"panel2_min_retune_cold_over_rho\": {:.3},\n",
            "  \"panel2_koblitz_verified_solves\": {},\n",
            "  \"panel2_koblitz_total_solves\": {},\n",
            "  \"panel2_ecc2k130_min_log2_l_star\": {:.2},\n",
            "  \"panel3_fp_frobenius_trivial_pct\": {:.2},\n",
            "  \"panel3_fp_all_compression_2x\": {},\n",
            "  \"panel3_alpha_setup_fp\": {:.4},\n",
            "  \"panel3_alpha_rho_fp\": {:.4},\n",
            "  \"panel3_min_cold_over_rho\": {:.3},\n",
            "  \"panel3_fp_verified_solves\": {},\n",
            "  \"panel3_fp_total_solves\": {},\n",
            "  \"panel1_koblitz_setup_comparison\": [\n{}\n  ],\n",
            "  \"panel2_koblitz_vs_rho\": [\n{}\n  ],\n",
            "  \"panel2_k_retune_sweep\": [\n{}\n  ],\n",
            "  \"panel2_extrapolation\": [\n{}\n  ],\n",
            "  \"panel3_fp_vs_rho\": [\n{}\n  ]\n",
            "}}\n"
        ),
        elapsed_s,
        falsifier_triggered,
        frob_exact_pct,
        total_frob_pass,
        total_frob_checks,
        all_compression_exact,
        panel1_min_total_ops_speedup,
        panel1_min_harvest_speedup,
        panel1_min_wall_speedup,
        panel1_verified_solves,
        panel1_total_solves,
        alpha_harvest,
        alpha_setup,
        alpha_setup_n17_23,
        alpha_cold,
        alpha_desc,
        alpha_rho,
        alpha_rho_n17_23,
        panel2_min_cold_over_rho,
        panel2_min_retune_cold_over_rho,
        panel2_koblitz_verified_solves,
        panel2_koblitz_total_solves,
        min_extrap_l_star_ecc2k130,
        fp_frob_trivial_pct,
        fp_all_compression_2,
        alpha_setup_fp,
        alpha_rho_fp,
        panel3_min_cold_over_rho,
        panel3_fp_verified_solves,
        panel3_fp_total_solves,
        panel1_rows.join(",\n"),
        panel2_rows.join(",\n"),
        k_retune_rows.join(",\n"),
        extrap_rows.join(",\n"),
        panel3_rows.join(",\n")
    )
}

fn mean(xs: &[f64]) -> f64 {
    xs.iter().sum::<f64>() / xs.len() as f64
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::from("SEEDS.json");
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    let seeds_text = fs::read_to_string(&seeds_path)
        .unwrap_or_else(|e| panic!("failed to read {seeds_path}: {e}"));
    let cfg = parse_seeds_json(&seeds_text);
    let json = run_all(&cfg);

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).unwrap();
        }
    }
    fs::write(&out_path, &json).unwrap_or_else(|e| panic!("failed to write {out_path}: {e}"));
    println!("Wrote {} ({} bytes)", out_path, json.len());
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::{solve_2core_wiedemann_mod_r, solve_dense_mod_r, SparseRow};

    #[test]
    fn test_gf2n_inverse_and_half_trace() {
        for &(deg, poly) in &[(13, 0x201b), (17, 0x20009), (19, 0x80027), (23, 0x800021)] {
            let f = Gf2n::new(deg, poly);
            for x in [1u32, 2, 3, 7, 13, 42, 1025] {
                let inv = f.inv(x);
                assert_eq!(f.mul(x, inv), 1);
            }
            let mut checked_tr0 = 0;
            for z in 1u32..200 {
                if f.trace(z) == 0 {
                    let h = f.half_trace(z);
                    assert_eq!(f.add(f.sq(h), h), z);
                    checked_tr0 += 1;
                }
            }
            assert!(checked_tr0 > 50);
        }
    }

    #[test]
    fn test_koblitz_k13_frobenius_orbit_and_solvers() {
        let curve = KoblitzCurve {
            field: Gf2n::new(13, 0x201b),
            a: 0,
            mu: -1,
            cofactor: 4,
            r: 2003,
            g: KPoint::Aff { x: 4793, y: 7108 },
            lambda_tau: 89,
        };
        assert!(curve.is_on_curve(curve.g));
        let mut ops = 0;
        assert_eq!(curve.mul(curve.r, curve.g, &mut ops), KPoint::Inf);
        let (pass, total) = verify_koblitz_frobenius(&curve, 32, 12345);
        assert_eq!(pass, total);

        let targets = vec![
            curve.mul(317, curve.g, &mut ops),
            curve.mul(1499, curve.g, &mut ops),
        ];
        let eng = run_engineered_koblitz_ic(&curve, 6, &targets, 999);
        assert!(eng.all_fb_logs_verified);
        assert_eq!(eng.targets_verified, 2);
        assert!((eng.compression_ratio - 26.0).abs() < 1e-9);

        let naive = run_naive_koblitz_ic(&curve, 6, &targets, 888);
        assert!(naive.all_fb_logs_verified);
        assert_eq!(naive.targets_verified, 2);

        for (i, &q) in targets.iter().enumerate() {
            let rr = solve_koblitz_rho_2n(&curve, q, 777 + i as u64);
            assert!(rr.verified);
        }
    }

    #[test]
    fn test_fp_trivial_frobenius_and_solvers() {
        let curve = FpCurve {
            p: 5003,
            a: 1,
            b: 15,
            r: 5081,
            g: FpPoint::Aff { x: 2, y: 4998 },
        };
        assert!(curve.is_on_curve(curve.g));
        let mut ops = 0;
        assert_eq!(curve.mul(curve.r, curve.g, &mut ops), FpPoint::Inf);
        let (triv, total) = verify_fp_frobenius_trivial(&curve, 32, 54321);
        assert_eq!(triv, total);

        let targets = vec![
            curve.mul(1234, curve.g, &mut ops),
            curve.mul(4321, curve.g, &mut ops),
        ];
        let ic = run_engineered_fp_ic(&curve, 8, &targets, 444);
        assert!(ic.all_fb_logs_verified);
        assert_eq!(ic.targets_verified, 2);
        assert!((ic.compression_ratio - 2.0).abs() < 1e-9);

        for (i, &q) in targets.iter().enumerate() {
            let rr = solve_fp_rho_neg(&curve, q, 555 + i as u64);
            assert!(rr.verified);
        }
    }

    #[test]
    fn test_2core_wiedemann_matches_dense() {
        let r = 2003u64;
        let x_true = [123u64, 456, 789, 1011, 1317];
        let mk_row = |terms: Vec<(usize, u64)>| -> SparseRow {
            let mut rhs = 0u64;
            for &(c, a) in &terms {
                rhs = (rhs + a * x_true[c]) % r;
            }
            SparseRow { terms, rhs }
        };
        // 5-var consistent overdetermined system with 1 leaf (var 4) + 4-var 2-core
        let rows = vec![
            mk_row(vec![(0, 1), (1, 89)]),
            mk_row(vec![(1, 1), (2, 17)]),
            mk_row(vec![(2, 1), (3, 41)]),
            mk_row(vec![(3, 1), (0, 53)]),
            mk_row(vec![(0, 1), (2, 7)]),
            mk_row(vec![(3, 3), (4, 11)]), // var 4 is a degree-1 leaf!
        ];
        let d = solve_dense_mod_r(&rows, 5, r).unwrap();
        let w = solve_2core_wiedemann_mod_r(&rows, 5, r, 42).unwrap();
        assert_eq!(w.peeled_vars, 1);
        assert_eq!(w.core_vars, 4);
        assert_eq!(d.solution, x_true.to_vec());
        assert_eq!(w.solution, x_true.to_vec());
    }
}
