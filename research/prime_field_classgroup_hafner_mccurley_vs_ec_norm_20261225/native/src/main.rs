#![forbid(unsafe_code)]
//! Wave 77A Runner (`PRIME-CLASSGROUP-HAFNER-MCCURLEY-VS-EC-NORM-20261225`).
//! Reads immutable `SEEDS.json`, executes Panels 1, 2, and 3 deterministically,
//! and writes full audit results to `--out <path>`.

use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_cl_hm_vs_ec::{
    build_factor_base, choose_hm_bound, factor_smooth_form, factor_smooth_u64, isqrt_u64,
    matrix_rank_mod_q, mod_mul, ols_fit, recompose_from_factors, sample_cm_curve_with_endo,
    sample_prime_class_number_discriminant, sample_prime_order_ordinary_curve, sieve_primes,
    solve_cl_hafner_mccurley, solve_cl_pollard_rho_neg, solve_ec_pollard_rho_neg,
    solve_ec_s3_m2_ic, sqrt_mod_p, two_proportion_z, Bqf, EcPoint, OlsFit, SplitMix64,
};

// Minimal zero-dependency extractor for numeric fields and integer arrays in SEEDS.json.
fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn parse_f64_field(json: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(after.len());
    after[..end].parse::<f64>().expect("parse f64")
}

fn parse_i64_array(json: &str, key: &str) -> Vec<i64> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb + 1..].find(']').expect("missing ]");
    let body = &rest[lb + 1..lb + 1 + rb];
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<i64>().expect("parse i64"))
        .collect()
}

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r_squared\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}, \"n\": {}}}",
        f.slope, f.intercept, f.r_squared, f.ci95_lo, f.ci95_hi, f.n
    )
}

fn ec_smooth_bound_for_bits(bits: u32) -> u64 {
    match bits {
        0..=13 => 23,
        14..=15 => 31,
        16..=17 => 47,
        18 => 59,
        19 => 73,
        _ => 89,
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    // Parse streams & parameters from immutable SEEDS.json
    let s_p1_disc = parse_u64_field(&seeds_text, "panel1_disc_gen");
    let s_p1_gl = parse_u64_field(&seeds_text, "panel1_group_law");
    let s_p1_smooth = parse_u64_field(&seeds_text, "panel1_smooth_census");
    let s_p1_tgt = parse_u64_field(&seeds_text, "panel1_dlp_targets");
    let s_p1_hm = parse_u64_field(&seeds_text, "panel1_hm_walks");
    let s_p1_rho = parse_u64_field(&seeds_text, "panel1_rho_walks");

    let s_p2_gen = parse_u64_field(&seeds_text, "panel2_cm_curve_gen");
    let s_p2_chk = parse_u64_field(&seeds_text, "panel2_cm_checks");

    let s_p3_gen = parse_u64_field(&seeds_text, "panel3_curve_gen");
    let s_p3_smooth = parse_u64_field(&seeds_text, "panel3_smooth_audit");
    let s_p3_enrich = parse_u64_field(&seeds_text, "panel3_s3_enrichment");
    let s_p3_tgt = parse_u64_field(&seeds_text, "panel3_dlp_targets");
    let s_p3_rho = parse_u64_field(&seeds_text, "panel3_rho_walks");
    let s_p3_ic = parse_u64_field(&seeds_text, "panel3_s3_ic_walks");

    let p1_bits: Vec<u32> = parse_i64_array(&seeds_text, "panel1_disc_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let gl_triples_per_disc = parse_u64_field(&seeds_text, "group_law_triples_per_disc") as usize;
    let smooth_forms_per_disc = parse_u64_field(&seeds_text, "smooth_forms_per_disc") as usize;
    let p1_targets_per_disc = parse_u64_field(&seeds_text, "dlp_targets_per_disc") as usize;
    let p1_rho_w = parse_u64_field(&seeds_text, "rho_walk_width") as usize;
    let hm_scale_c = parse_f64_field(&seeds_text, "hm_fb_scale_c");
    let hm_min_bound = parse_u64_field(&seeds_text, "hm_fb_min_bound");
    let hm_extra_rels = parse_u64_field(&seeds_text, "hm_extra_relations") as usize;

    let p2_cm_discs = parse_i64_array(&seeds_text, "panel2_cm_discriminants");
    let p2_cm_bits: Vec<u32> = parse_i64_array(&seeds_text, "panel2_cm_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p2_targets = parse_u64_field(&seeds_text, "targets_per_curve") as usize;
    let p2_ideals = parse_u64_field(&seeds_text, "ideals_per_target") as usize;

    let p3_bits: Vec<u32> = parse_i64_array(&seeds_text, "panel3_curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p3_smooth_per_curve = parse_u64_field(&seeds_text, "smooth_points_per_curve") as usize;
    let p3_unif_samples = parse_u64_field(&seeds_text, "dickman_uniform_samples_per_curve") as usize;
    let p3_enrich_probes = parse_u64_field(&seeds_text, "s3_enrich_probes_per_group") as usize;
    let p3_enrich_factor = parse_f64_field(&seeds_text, "s3_enrich_fb_sqrt_factor");
    let p3_rho_targets = parse_u64_field(&seeds_text, "rho_targets_per_curve") as usize;
    let p3_ic_extra = parse_u64_field(&seeds_text, "s3_ic_extra_relations") as usize;

    // ========================================================================
    // PANEL 1: Live Positive Control A — Cl(Delta) Exact BQF & Hafner-McCurley
    // ========================================================================
    let small_primes = sieve_primes(2000);
    let mut rng_p1_disc = SplitMix64::new(s_p1_disc);
    let mut rng_p1_gl = SplitMix64::new(s_p1_gl);
    let mut rng_p1_sm = SplitMix64::new(s_p1_smooth);
    let mut rng_p1_tgt = SplitMix64::new(s_p1_tgt);
    let mut rng_p1_hm = SplitMix64::new(s_p1_hm);
    let mut rng_p1_rho = SplitMix64::new(s_p1_rho);

    let mut used_deltas = HashSet::new();
    let mut p1_rows_json = Vec::new();
    let mut p1_gl_total = 0u64;
    let mut p1_gl_passed = 0u64;
    let mut p1_smooth_total = 0u64;
    let mut p1_smooth_matched = 0u64;
    let mut p1_smooth_composite_total = 0u64;
    let mut p1_smooth_composite_matched = 0u64;
    let mut p1_hm_solves = 0u64;
    let mut p1_hm_verified = 0u64;
    let mut p1_rho_solves = 0u64;
    let mut p1_rho_verified = 0u64;
    let mut p1_hm_rels_total = 0u64;
    let mut p1_hm_rels_verified = 0u64;
    let mut p1_hm_fblogs_total = 0u64;
    let mut p1_hm_fblogs_verified = 0u64;

    let mut p1_log2_ord = Vec::new();
    let mut p1_log2_delta = Vec::new();
    let mut p1_log2_hm_ops = Vec::new();
    let mut p1_log2_rho_ops = Vec::new();
    let mut p1_log2_hm_ms = Vec::new();
    let mut p1_log2_rho_ms = Vec::new();

    let mut p1_upper_ops_wins = 0usize;
    let mut p1_upper_wall_wins = 0usize;
    let mut p1_upper_count = 0usize;
    let mut p1_36b_ops_speedups = Vec::new();
    let mut p1_36b_wall_speedups = Vec::new();

    for (idx, &bits) in p1_bits.iter().enumerate() {
        let inst = sample_prime_class_number_discriminant(
            bits,
            &mut rng_p1_disc,
            &small_primes,
            &used_deltas,
        );
        used_deltas.insert(inst.delta);
        let q = inst.class_number;
        let g = inst.generator;
        let id = Bqf::principal(inst.delta);

        // 1a. Exact Gauss group-law & Lagrange reduction audit (200 triples/disc)
        let mut gl_ok = 0u64;
        for _ in 0..gl_triples_per_disc {
            let f1 = g.pow(rng_p1_gl.gen_range(1, q), inst.delta);
            let f2 = g.pow(rng_p1_gl.gen_range(1, q), inst.delta);
            let f3 = g.pow(rng_p1_gl.gen_range(1, q), inst.delta);
            let assoc = Bqf::compose(Bqf::compose(f1, f2), f3)
                == Bqf::compose(f1, Bqf::compose(f2, f3));
            let comm = Bqf::compose(f1, f2) == Bqf::compose(f2, f1);
            let inv_ok = Bqf::compose(f1, f1.neg()) == id && Bqf::compose(f1, id) == f1;
            let red_ok = f1.is_reduced()
                && f1.disc() == inst.delta
                && 3 * f1.a * f1.a <= -inst.delta;
            if assoc && comm && inv_ok && red_ok {
                gl_ok += 1;
            }
        }
        p1_gl_total += gl_triples_per_disc as u64;
        p1_gl_passed += gl_ok;

        // 1b. Prime-form norm factorization census (3,200 smooth reduced forms/disc)
        let bound_b = choose_hm_bound(inst.delta, hm_scale_c, hm_min_bound);
        let fb = build_factor_base(inst.delta, bound_b);
        let census_steps: Vec<Bqf> = (0..8)
            .map(|_| g.pow(rng_p1_sm.gen_range(1, q), inst.delta))
            .collect();
        let mut cur = g.pow(rng_p1_sm.gen_range(1, q), inst.delta);
        let mut sm_found = 0usize;
        let mut sm_matched = 0usize;
        let mut sm_comp_found = 0u64;
        let mut sm_comp_matched = 0u64;
        let mut sm_trials = 0u64;
        while sm_found < smooth_forms_per_disc {
            let w = (rng_p1_sm.next_u64() as usize) & 7;
            cur = Bqf::compose(cur, census_steps[w]);
            sm_trials += 1;
            if let Some(exps) = factor_smooth_form(cur, &fb) {
                let omega: i64 = exps.iter().map(|&(_, e)| e.abs()).sum();
                sm_found += 1;
                let ok = recompose_from_factors(&fb, &exps, inst.delta) == cur;
                if ok {
                    sm_matched += 1;
                }
                if omega >= 2 {
                    sm_comp_found += 1;
                    if ok {
                        sm_comp_matched += 1;
                    }
                }
            }
        }
        p1_smooth_total += sm_found as u64;
        p1_smooth_matched += sm_matched as u64;
        p1_smooth_composite_total += sm_comp_found;
        p1_smooth_composite_matched += sm_comp_matched;

        // 1c. Cold head-to-head DLP: Hafner-McCurley IC vs <-1>-inversion W=16 Pollard rho
        let mut hm_ops_sum = 0.0f64;
        let mut hm_ms_sum = 0.0f64;
        let mut rho_ops_sum = 0.0f64;
        let mut rho_ms_sum = 0.0f64;
        let mut hm_ok_cnt = 0usize;
        let mut rho_ok_cnt = 0usize;

        for _ in 0..p1_targets_per_disc {
            let k_true = rng_p1_tgt.gen_range(2, q - 1);
            let h = g.pow(k_true, inst.delta);

            let hm = solve_cl_hafner_mccurley(
                &inst,
                h,
                hm_scale_c,
                hm_min_bound,
                hm_extra_rels,
                &mut rng_p1_hm,
            );
            assert!(hm.verified && hm.k_recovered == k_true);
            p1_hm_solves += 1;
            if hm.verified {
                p1_hm_verified += 1;
                hm_ok_cnt += 1;
            }
            p1_hm_rels_total += hm.relations_collected as u64;
            p1_hm_rels_verified += hm.relations_verified as u64;
            p1_hm_fblogs_total += hm.fb_size as u64;
            p1_hm_fblogs_verified += hm.fb_logs_verified as u64;
            hm_ops_sum += hm.group_ops as f64;
            hm_ms_sum += hm.wall_ms;

            let rho = solve_cl_pollard_rho_neg(&inst, h, p1_rho_w, &mut rng_p1_rho);
            assert!(rho.verified && rho.k_recovered == k_true);
            p1_rho_solves += 1;
            if rho.verified {
                p1_rho_verified += 1;
                rho_ok_cnt += 1;
            }
            rho_ops_sum += rho.group_ops as f64;
            rho_ms_sum += rho.wall_ms;
        }

        let n_tgt = p1_targets_per_disc as f64;
        let hm_ops_mean = hm_ops_sum / n_tgt;
        let hm_ms_mean = hm_ms_sum / n_tgt;
        let rho_ops_mean = rho_ops_sum / n_tgt;
        let rho_ms_mean = rho_ms_sum / n_tgt;
        let ops_speedup = rho_ops_mean / hm_ops_mean;
        let wall_speedup = rho_ms_mean / hm_ms_mean;

        if bits >= 30 {
            p1_upper_count += 1;
            if hm_ops_mean < rho_ops_mean {
                p1_upper_ops_wins += 1;
            }
            if hm_ms_mean < rho_ms_mean {
                p1_upper_wall_wins += 1;
            }
        }
        if bits == 36 {
            p1_36b_ops_speedups.push(ops_speedup);
            p1_36b_wall_speedups.push(wall_speedup);
        }

        p1_log2_ord.push((q as f64).log2());
        p1_log2_delta.push(((-inst.delta) as f64).log2());
        p1_log2_hm_ops.push(hm_ops_mean.log2());
        p1_log2_rho_ops.push(rho_ops_mean.log2());
        p1_log2_hm_ms.push(hm_ms_mean.max(1e-6).log2());
        p1_log2_rho_ms.push(rho_ms_mean.max(1e-6).log2());

        p1_rows_json.push(format!(
            "    {{\"index\": {}, \"bits\": {}, \"delta\": {}, \"ord_g\": {}, \"ord_bits\": {:.3}, \"bound_b\": {}, \"fb_size\": {}, \"group_law_passed\": {}, \"group_law_total\": {}, \"smooth_matched\": {}, \"smooth_total\": {}, \"smooth_rate\": {:.5}, \"hm_verified\": {}, \"rho_verified\": {}, \"hm_ops_mean\": {:.2}, \"rho_ops_mean\": {:.2}, \"ops_speedup_rho_over_hm\": {:.4}, \"hm_ms_mean\": {:.4}, \"rho_ms_mean\": {:.4}, \"wall_speedup_rho_over_hm\": {:.4}}}",
            idx,
            bits,
            inst.delta,
            q,
            (q as f64).log2(),
            bound_b,
            fb.len(),
            gl_ok,
            gl_triples_per_disc,
            sm_matched,
            sm_found,
            (sm_found as f64) / (sm_trials as f64),
            hm_ok_cnt,
            rho_ok_cnt,
            hm_ops_mean,
            rho_ops_mean,
            ops_speedup,
            hm_ms_mean,
            rho_ms_mean,
            wall_speedup,
        ));
    }

    let ols_hm_ops_vs_ord = ols_fit(&p1_log2_ord, &p1_log2_hm_ops);
    let ols_rho_ops_vs_ord = ols_fit(&p1_log2_ord, &p1_log2_rho_ops);
    let ols_hm_ms_vs_ord = ols_fit(&p1_log2_ord, &p1_log2_hm_ms);
    let ols_rho_ms_vs_ord = ols_fit(&p1_log2_ord, &p1_log2_rho_ms);
    let ols_hm_ops_vs_delta = ols_fit(&p1_log2_delta, &p1_log2_hm_ops);
    let ols_rho_ops_vs_delta = ols_fit(&p1_log2_delta, &p1_log2_rho_ops);
    let mean_36b_ops_speedup =
        p1_36b_ops_speedups.iter().sum::<f64>() / (p1_36b_ops_speedups.len() as f64);
    let mean_36b_wall_speedup =
        p1_36b_wall_speedups.iter().sum::<f64>() / (p1_36b_wall_speedups.len() as f64);

    // ========================================================================
    // PANEL 2: Live Positive Control B — End(E) = O_K Principal-Ideal Commutativity
    // ========================================================================
    let mut rng_p2_gen = SplitMix64::new(s_p2_gen);
    let mut rng_p2_chk = SplitMix64::new(s_p2_chk);
    let mut p2_rows_json = Vec::new();
    let mut p2_total_checks = 0u64;
    let mut p2_comm_passed = 0u64;
    let mut p2_scalar_passed = 0u64;
    let mut p2_systems_checked = 0u64;
    let mut p2_zero_rank_gain = 0u64;

    for &dk in &p2_cm_discs {
        for &bits in &p2_cm_bits {
            let cm = sample_cm_curve_with_endo(dk, bits, &mut rng_p2_gen);
            let c = &cm.curve;
            let n = c.order;
            let p_pt = c.generator;
            let ap = cm.endo.apply(c, p_pt);
            assert_eq!(ap, c.scalar_mul(cm.eigenvalue_lambda, p_pt));

            let mut comm_ok = 0u64;
            let mut scal_ok = 0u64;
            let mut zero_rg = 0u64;

            for _ in 0..p2_targets {
                let k = rng_p2_chk.gen_range(2, n - 1);
                let q_pt = c.scalar_mul(k, p_pt);
                let aq = cm.endo.apply(c, q_pt);

                // Augmented linear system over F_N for unknown k:
                // Row 0: [1, k] (original DLP equation [k]P = Q)
                let mut aug_rows: Vec<Vec<u64>> = Vec::with_capacity(1 + p2_ideals);
                aug_rows.push(vec![1u64, k]);

                for _ in 0..p2_ideals {
                    let u = rng_p2_chk.gen_range(1, n);
                    let v = rng_p2_chk.gen_range(1, n);
                    // Principal ideal alpha = u + v * alpha_K:
                    // alpha(P) = [u]P + [v]alpha_K(P), alpha(Q) = [u]Q + [v]alpha_K(Q)
                    let alpha_p = c.add(c.scalar_mul(u, p_pt), c.scalar_mul(v, ap));
                    let alpha_q = c.add(c.scalar_mul(u, q_pt), c.scalar_mul(v, aq));
                    let k_alpha_p = c.scalar_mul(k, alpha_p);

                    let lam_alpha = (u + mod_mul(v, cm.eigenvalue_lambda, n)) % n;
                    let lam_q = c.scalar_mul(lam_alpha, q_pt);

                    if alpha_q == k_alpha_p {
                        comm_ok += 1;
                    }
                    if alpha_q == lam_q {
                        scal_ok += 1;
                    }
                    aug_rows.push(vec![lam_alpha, mod_mul(lam_alpha, k, n)]);
                }

                let rk = matrix_rank_mod_q(&aug_rows, 2, n);
                p2_systems_checked += 1;
                if rk == 1 {
                    zero_rg += 1;
                    p2_zero_rank_gain += 1;
                }
            }

            let checks_here = (p2_targets * p2_ideals) as u64;
            p2_total_checks += checks_here;
            p2_comm_passed += comm_ok;
            p2_scalar_passed += scal_ok;

            p2_rows_json.push(format!(
                "    {{\"delta_k\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"j_invariant\": {}, \"eigenvalue_lambda\": {}, \"charpoly_trace\": {}, \"charpoly_norm\": {}, \"checks_total\": {}, \"commutativity_passed\": {}, \"scalar_collapse_passed\": {}, \"systems_checked\": {}, \"rank_gain_zero_count\": {}}}",
                dk,
                bits,
                c.p,
                c.order,
                c.j_invariant(),
                cm.eigenvalue_lambda,
                cm.charpoly_trace,
                cm.charpoly_norm,
                checks_here,
                comm_ok,
                scal_ok,
                p2_targets,
                zero_rg,
            ));
        }
    }

    // ========================================================================
    // PANEL 3: Core Cold Prime-Field E(F_p) Audit (32 Curves, 12b..20b)
    // ========================================================================
    let mut rng_p3_gen = SplitMix64::new(s_p3_gen);
    let mut rng_p3_sm = SplitMix64::new(s_p3_smooth);
    let mut rng_p3_enr = SplitMix64::new(s_p3_enrich);
    let mut rng_p3_tgt = SplitMix64::new(s_p3_tgt);
    let mut rng_p3_rho = SplitMix64::new(s_p3_rho);
    let mut rng_p3_ic = SplitMix64::new(s_p3_ic);

    let mut used_ec_p = HashSet::new();
    let mut p3_rows_json = Vec::new();

    let mut p3_ec_smooth_total = 0u64;
    let mut p3_ec_smooth_all_hits = 0u64;
    let mut p3_ec_smooth_trials = 0u64;
    let mut p3_unif_smooth_hits = 0u64;
    let mut p3_unif_smooth_trials = 0u64;
    let mut p3_hom_canon_matches = 0u64;
    let mut p3_hom_x_matches = 0u64;
    let mut p3_hom_expected_random = 0.0f64;

    let mut p3_enr_smooth_hits = 0u64;
    let mut p3_enr_smooth_probes = 0u64;
    let mut p3_enr_nonsmooth_hits = 0u64;
    let mut p3_enr_nonsmooth_probes = 0u64;
    let mut p3_enr_max_abs_z_curve = 0.0f64;

    let mut p3_rho_solves = 0u64;
    let mut p3_rho_verified = 0u64;
    let mut p3_ic_solves = 0u64;
    let mut p3_ic_verified = 0u64;
    let mut p3_ic_rels_total = 0u64;
    let mut p3_ic_s3_verified = 0u64;
    let mut p3_ic_loses_ops = 0usize;
    let mut p3_ic_loses_wall = 0usize;

    let mut p3_log2_n = Vec::new();
    let mut p3_log2_rho_ops = Vec::new();
    let mut p3_log2_ic_ops = Vec::new();
    let mut p3_log2_rho_ms = Vec::new();
    let mut p3_log2_ic_ms = Vec::new();
    let mut p3_20b_ic_over_rho_ops = Vec::new();
    let mut p3_20b_ic_over_rho_ms = Vec::new();

    for (idx, &bits) in p3_bits.iter().enumerate() {
        let c = sample_prime_order_ordinary_curve(bits, &mut rng_p3_gen, &used_ec_p);
        used_ec_p.insert(c.p);
        let n = c.order;
        let g = c.generator;

        // 3a. Dickman smoothness density & multiplicative-to-additive homomorphism test
        let b_ec = ec_smooth_bound_for_bits(bits);
        let sm_primes = sieve_primes(b_ec as usize);

        // Assign canonical curve point R_q to each prime q <= B_ec
        let mut prime_pts: Vec<EcPoint> = Vec::with_capacity(sm_primes.len());
        for &q_pr in &sm_primes {
            let x_q = q_pr % c.p;
            let pt = if let Some(y) = sqrt_mod_p(c.rhs(x_q), c.p) {
                let y_min = y.min(c.p - y);
                EcPoint::Aff(x_q, y_min)
            } else {
                let sc = ((q_pr * 17 + 3) % (n - 1)) + 1;
                c.scalar_mul(sc, g)
            };
            prime_pts.push(pt);
        }

        // Sample E(F_p) points P = [r]G until collecting p3_smooth_per_curve composite (Omega >= 2)
        // B-smooth x-coordinates (testing true multiplicativity, excluding trivial single-prime x=q_i).
        let mut ec_sm_found = 0usize;
        let mut ec_sm_all_hits = 0u64;
        let mut ec_sm_trials = 0u64;
        let mut hom_canon_ok = 0u64;
        let mut hom_x_ok = 0u64;
        let mut cur_pt = c.scalar_mul(rng_p3_sm.gen_range(1, n), g);
        let step_p = c.scalar_mul(rng_p3_sm.gen_range(1, n), g);

        while ec_sm_found < p3_smooth_per_curve {
            cur_pt = c.add(cur_pt, step_p);
            let EcPoint::Aff(xp, _) = cur_pt else {
                continue;
            };
            if xp == 0 {
                continue;
            }
            ec_sm_trials += 1;
            if let Some(exps) = factor_smooth_u64(xp, &sm_primes) {
                ec_sm_all_hits += 1;
                let omega: u32 = exps.iter().map(|&(_, e)| e).sum();
                if omega >= 2 {
                    ec_sm_found += 1;
                    let mut sum_pt = EcPoint::Inf;
                    for (p_idx, e) in exps {
                        let term = c.scalar_mul(u64::from(e), prime_pts[p_idx]);
                        sum_pt = c.add(sum_pt, term);
                    }
                    if sum_pt == cur_pt {
                        hom_canon_ok += 1;
                    }
                    if sum_pt == cur_pt || sum_pt == c.neg(cur_pt) {
                        hom_x_ok += 1;
                    }
                }
            }
        }
        // Matched uniform integer smoothness reference in [1, p-1] with exact 1:1 sample size
        // per curve (eliminating Simpson's-paradox bit-size weighting bias).
        let unif_n = ec_sm_trials;
        let _ = p3_unif_samples;
        let mut unif_hits = 0u64;
        for _ in 0..unif_n {
            let u = rng_p3_sm.gen_range(1, c.p);
            if factor_smooth_u64(u, &sm_primes).is_some() {
                unif_hits += 1;
            }
        }
        p3_unif_smooth_hits += unif_hits;
        p3_unif_smooth_trials += unif_n;

        p3_ec_smooth_total += ec_sm_found as u64;
        p3_ec_smooth_all_hits += ec_sm_all_hits;
        p3_ec_smooth_trials += ec_sm_trials;
        p3_hom_canon_matches += hom_canon_ok;
        p3_hom_x_matches += hom_x_ok;
        p3_hom_expected_random += (ec_sm_found as f64) / (n as f64);

        let ec_sm_rate = (ec_sm_all_hits as f64) / (ec_sm_trials as f64);
        let unif_sm_rate = (unif_hits as f64) / (unif_n as f64);
        let dickman_ratio = ec_sm_rate / unif_sm_rate.max(1e-12);

        // 3b. B-smooth x-coordinate enrichment test on S_3 2-split relations
        let f_enr = ((p3_enrich_factor * (isqrt_u64(n) as f64)).ceil() as usize).max(12);
        let mut enr_fb: Vec<EcPoint> = Vec::with_capacity(f_enr);
        let mut enr_seen_x: HashSet<u64> = HashSet::with_capacity(f_enr * 2);
        while enr_fb.len() < f_enr {
            let pt = c.random_point(&mut rng_p3_enr);
            if let EcPoint::Aff(x, _) = pt {
                if enr_seen_x.insert(x) {
                    enr_fb.push(pt);
                }
            }
        }
        let mut enr_pair_x: HashSet<u64> = HashSet::with_capacity(f_enr * f_enr);
        for (ii, &pi) in enr_fb.iter().enumerate() {
            if let EcPoint::Aff(rx, _) = c.add(pi, pi) {
                enr_pair_x.insert(rx);
            }
            for &pj in enr_fb.iter().skip(ii + 1) {
                if let EcPoint::Aff(rx, _) = c.add(pi, pj) {
                    enr_pair_x.insert(rx);
                }
                if let EcPoint::Aff(rx, _) = c.add(pi, c.neg(pj)) {
                    enr_pair_x.insert(rx);
                }
            }
        }
        let mut sm_enr_cnt = 0usize;
        let mut ns_enr_cnt = 0usize;
        let mut sm_enr_hits = 0u64;
        let mut ns_enr_hits = 0u64;
        let mut probe_pt = c.scalar_mul(rng_p3_enr.gen_range(1, n), g);
        let probe_step = c.scalar_mul(rng_p3_enr.gen_range(1, n), g);
        while sm_enr_cnt < p3_enrich_probes || ns_enr_cnt < p3_enrich_probes {
            probe_pt = c.add(probe_pt, probe_step);
            let EcPoint::Aff(xp, _) = probe_pt else {
                continue;
            };
            if xp == 0 {
                continue;
            }
            let is_sm = factor_smooth_u64(xp, &sm_primes).is_some();
            if is_sm && sm_enr_cnt < p3_enrich_probes {
                sm_enr_cnt += 1;
                if enr_pair_x.contains(&xp) {
                    sm_enr_hits += 1;
                }
            } else if !is_sm && ns_enr_cnt < p3_enrich_probes {
                ns_enr_cnt += 1;
                if enr_pair_x.contains(&xp) {
                    ns_enr_hits += 1;
                }
            }
        }
        p3_enr_smooth_hits += sm_enr_hits;
        p3_enr_smooth_probes += sm_enr_cnt as u64;
        p3_enr_nonsmooth_hits += ns_enr_hits;
        p3_enr_nonsmooth_probes += ns_enr_cnt as u64;
        let enr_z = two_proportion_z(
            sm_enr_hits,
            sm_enr_cnt as u64,
            ns_enr_hits,
            ns_enr_cnt as u64,
        );
        if enr_z.abs() > p3_enr_max_abs_z_curve {
            p3_enr_max_abs_z_curve = enr_z.abs();
        }
        let enr_ratio = ((sm_enr_hits as f64) / (sm_enr_cnt as f64))
            / ((ns_enr_hits as f64) / (ns_enr_cnt as f64)).max(1e-12);

        // 3c. Live head-to-head E(F_p) DLP: <-1>-rho (4 targets) vs optimal m=2 S_3 IC (1 target)
        let mut rho_ops_sum = 0.0f64;
        let mut rho_ms_sum = 0.0f64;
        let mut first_target_k = 0u64;
        for t_idx in 0..p3_rho_targets {
            let k_true = rng_p3_tgt.gen_range(2, n - 1);
            if t_idx == 0 {
                first_target_k = k_true;
            }
            let q_pt = c.scalar_mul(k_true, g);
            let r_res = solve_ec_pollard_rho_neg(&c, q_pt, p1_rho_w, &mut rng_p3_rho);
            assert!(r_res.verified && r_res.k_recovered == k_true);
            p3_rho_solves += 1;
            if r_res.verified {
                p3_rho_verified += 1;
            }
            rho_ops_sum += r_res.group_ops as f64;
            rho_ms_sum += r_res.wall_ms;
        }
        let rho_ops_mean = rho_ops_sum / (p3_rho_targets as f64);
        let rho_ms_mean = rho_ms_sum / (p3_rho_targets as f64);

        let q_ic = c.scalar_mul(first_target_k, g);
        let ic_res = solve_ec_s3_m2_ic(&c, q_ic, p3_ic_extra, &mut rng_p3_ic);
        assert!(ic_res.verified && ic_res.k_recovered == first_target_k);
        assert_eq!(ic_res.relations_collected, ic_res.s3_verified_relations);
        p3_ic_solves += 1;
        if ic_res.verified {
            p3_ic_verified += 1;
        }
        p3_ic_rels_total += ic_res.relations_collected as u64;
        p3_ic_s3_verified += ic_res.s3_verified_relations as u64;

        let ic_ops = ic_res.group_ops as f64;
        let ic_ms = ic_res.wall_ms;
        if ic_ops > rho_ops_mean {
            p3_ic_loses_ops += 1;
        }
        if ic_ms > rho_ms_mean {
            p3_ic_loses_wall += 1;
        }
        if bits == 20 {
            p3_20b_ic_over_rho_ops.push(ic_ops / rho_ops_mean);
            p3_20b_ic_over_rho_ms.push(ic_ms / rho_ms_mean);
        }

        p3_log2_n.push((n as f64).log2());
        p3_log2_rho_ops.push(rho_ops_mean.log2());
        p3_log2_ic_ops.push(ic_ops.log2());
        p3_log2_rho_ms.push(rho_ms_mean.max(1e-6).log2());
        p3_log2_ic_ms.push(ic_ms.max(1e-6).log2());

        p3_rows_json.push(format!(
            "    {{\"index\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"a\": {}, \"b\": {}, \"smooth_bound_b\": {}, \"ec_smooth_rate\": {:.5}, \"unif_smooth_rate\": {:.5}, \"dickman_ratio\": {:.4}, \"hom_canon_matches\": {}, \"hom_x_matches\": {}, \"smooth_points\": {}, \"enr_smooth_hits\": {}, \"enr_nonsmooth_hits\": {}, \"enr_probes\": {}, \"enr_ratio\": {:.4}, \"enr_z\": {:.4}, \"rho_ops_mean\": {:.2}, \"rho_ms_mean\": {:.4}, \"ic_fb_size\": {}, \"ic_rels\": {}, \"ic_s3_verified\": {}, \"ic_ops\": {}, \"ic_ms\": {:.4}, \"ic_over_rho_ops\": {:.4}, \"ic_over_rho_ms\": {:.4}}}",
            idx,
            bits,
            c.p,
            n,
            c.a,
            c.b,
            b_ec,
            ec_sm_rate,
            unif_sm_rate,
            dickman_ratio,
            hom_canon_ok,
            hom_x_ok,
            ec_sm_found,
            sm_enr_hits,
            ns_enr_hits,
            sm_enr_cnt,
            enr_ratio,
            enr_z,
            rho_ops_mean,
            rho_ms_mean,
            ic_res.fb_size,
            ic_res.relations_collected,
            ic_res.s3_verified_relations,
            ic_res.group_ops,
            ic_ms,
            ic_ops / rho_ops_mean,
            ic_ms / rho_ms_mean,
        ));
    }

    let pooled_ec_sm_rate = (p3_ec_smooth_all_hits as f64) / (p3_ec_smooth_trials as f64);
    let pooled_unif_sm_rate = (p3_unif_smooth_hits as f64) / (p3_unif_smooth_trials as f64);
    let pooled_dickman_ratio = pooled_ec_sm_rate / pooled_unif_sm_rate;
    let pooled_dickman_z = two_proportion_z(
        p3_ec_smooth_all_hits,
        p3_ec_smooth_trials,
        p3_unif_smooth_hits,
        p3_unif_smooth_trials,
    );

    let pooled_enr_sm_rate = (p3_enr_smooth_hits as f64) / (p3_enr_smooth_probes as f64);
    let pooled_enr_ns_rate = (p3_enr_nonsmooth_hits as f64) / (p3_enr_nonsmooth_probes as f64);
    let pooled_enr_ratio = pooled_enr_sm_rate / pooled_enr_ns_rate;
    let pooled_enr_z = two_proportion_z(
        p3_enr_smooth_hits,
        p3_enr_smooth_probes,
        p3_enr_nonsmooth_hits,
        p3_enr_nonsmooth_probes,
    );

    let ols_ec_rho_ops = ols_fit(&p3_log2_n, &p3_log2_rho_ops);
    let ols_ec_ic_ops = ols_fit(&p3_log2_n, &p3_log2_ic_ops);
    let ols_ec_rho_ms = ols_fit(&p3_log2_n, &p3_log2_rho_ms);
    let ols_ec_ic_ms = ols_fit(&p3_log2_n, &p3_log2_ic_ms);
    let mean_20b_ic_over_rho_ops =
        p3_20b_ic_over_rho_ops.iter().sum::<f64>() / (p3_20b_ic_over_rho_ops.len() as f64);
    let mean_20b_ic_over_rho_ms =
        p3_20b_ic_over_rho_ms.iter().sum::<f64>() / (p3_20b_ic_over_rho_ms.len() as f64);

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Assemble deterministic JSON output
    let json_out = format!(
        "{{\n  \"study_id\": \"PRIME-CLASSGROUP-HAFNER-MCCURLEY-VS-EC-NORM-20261225\",\n  \"expspec_id\": \"EXP-PCHM-001\",\n  \"total_wall_s\": {:.4},\n  \"panel1_summary\": {{\n    \"total_discriminants\": {},\n    \"group_law_passed\": {},\n    \"group_law_total\": {},\n    \"smooth_forms_matched\": {},\n    \"smooth_forms_total\": {},\n    \"smooth_composite_matched\": {},\n    \"smooth_composite_total\": {},\n    \"smooth_match_rate\": {:.6},\n    \"hm_solves\": {},\n    \"hm_verified\": {},\n    \"rho_solves\": {},\n    \"rho_verified\": {},\n    \"hm_relations_verified\": {},\n    \"hm_relations_total\": {},\n    \"hm_fblogs_verified\": {},\n    \"hm_fblogs_total\": {},\n    \"upper_30_36b_count\": {},\n    \"upper_30_36b_hm_ops_wins\": {},\n    \"upper_30_36b_hm_wall_wins\": {},\n    \"bits_36_mean_ops_speedup\": {:.4},\n    \"bits_36_mean_wall_speedup\": {:.4},\n    \"ols_hm_ops_vs_ord\": {},\n    \"ols_rho_ops_vs_ord\": {},\n    \"ols_hm_ms_vs_ord\": {},\n    \"ols_rho_ms_vs_ord\": {},\n    \"ols_hm_ops_vs_delta\": {},\n    \"ols_rho_ops_vs_delta\": {}\n  }},\n  \"panel1_rows\": [\n{}\n  ],\n  \"panel2_summary\": {{\n    \"total_cm_curves\": {},\n    \"cm_discriminants\": [-3, -4, -11, -19],\n    \"total_principal_ideal_checks\": {},\n    \"commutativity_passed\": {},\n    \"scalar_collapse_passed\": {},\n    \"linear_systems_checked\": {},\n    \"rank_gain_zero_systems\": {},\n    \"max_rank_gain\": {}\n  }},\n  \"panel2_rows\": [\n{}\n  ],\n  \"panel3_summary\": {{\n    \"total_curves\": {},\n    \"ec_smooth_points_tested\": {},\n    \"ec_smooth_trials\": {},\n    \"ec_smooth_rate\": {:.6},\n    \"unif_smooth_hits\": {},\n    \"unif_smooth_trials\": {},\n    \"unif_smooth_rate\": {:.6},\n    \"pooled_dickman_ratio\": {:.6},\n    \"pooled_dickman_z\": {:.4},\n    \"hom_canon_matches\": {},\n    \"hom_canon_rate\": {:.8},\n    \"hom_x_matches\": {},\n    \"hom_x_rate\": {:.8},\n    \"hom_expected_random_matches\": {:.4},\n    \"enr_smooth_hits\": {},\n    \"enr_smooth_probes\": {},\n    \"enr_nonsmooth_hits\": {},\n    \"enr_nonsmooth_probes\": {},\n    \"enr_smooth_rate\": {:.6},\n    \"enr_nonsmooth_rate\": {:.6},\n    \"pooled_enr_ratio\": {:.6},\n    \"pooled_enr_z\": {:.4},\n    \"max_curve_abs_enr_z\": {:.4},\n    \"ec_rho_solves\": {},\n    \"ec_rho_verified\": {},\n    \"ec_ic_solves\": {},\n    \"ec_ic_verified\": {},\n    \"ec_ic_rels_total\": {},\n    \"ec_ic_s3_verified\": {},\n    \"ec_ic_loses_ops_curves\": {},\n    \"ec_ic_loses_wall_curves\": {},\n    \"bits_20_mean_ic_over_rho_ops\": {:.4},\n    \"bits_20_mean_ic_over_rho_ms\": {:.4},\n    \"ols_ec_rho_ops\": {},\n    \"ols_ec_ic_ops\": {},\n    \"ols_ec_rho_ms\": {},\n    \"ols_ec_ic_ms\": {}\n  }},\n  \"panel3_rows\": [\n{}\n  ]\n}}\n",
        total_wall_s,
        p1_bits.len(),
        p1_gl_passed,
        p1_gl_total,
        p1_smooth_matched,
        p1_smooth_total,
        p1_smooth_composite_matched,
        p1_smooth_composite_total,
        (p1_smooth_matched as f64) / (p1_smooth_total as f64),
        p1_hm_solves,
        p1_hm_verified,
        p1_rho_solves,
        p1_rho_verified,
        p1_hm_rels_verified,
        p1_hm_rels_total,
        p1_hm_fblogs_verified,
        p1_hm_fblogs_total,
        p1_upper_count,
        p1_upper_ops_wins,
        p1_upper_wall_wins,
        mean_36b_ops_speedup,
        mean_36b_wall_speedup,
        fmt_ols(&ols_hm_ops_vs_ord),
        fmt_ols(&ols_rho_ops_vs_ord),
        fmt_ols(&ols_hm_ms_vs_ord),
        fmt_ols(&ols_rho_ms_vs_ord),
        fmt_ols(&ols_hm_ops_vs_delta),
        fmt_ols(&ols_rho_ops_vs_delta),
        p1_rows_json.join(",\n"),
        p2_cm_discs.len() * p2_cm_bits.len(),
        p2_total_checks,
        p2_comm_passed,
        p2_scalar_passed,
        p2_systems_checked,
        p2_zero_rank_gain,
        if p2_zero_rank_gain == p2_systems_checked { 0 } else { 1 },
        p2_rows_json.join(",\n"),
        p3_bits.len(),
        p3_ec_smooth_total,
        p3_ec_smooth_trials,
        pooled_ec_sm_rate,
        p3_unif_smooth_hits,
        p3_unif_smooth_trials,
        pooled_unif_sm_rate,
        pooled_dickman_ratio,
        pooled_dickman_z,
        p3_hom_canon_matches,
        (p3_hom_canon_matches as f64) / (p3_ec_smooth_total as f64),
        p3_hom_x_matches,
        (p3_hom_x_matches as f64) / (p3_ec_smooth_total as f64),
        p3_hom_expected_random,
        p3_enr_smooth_hits,
        p3_enr_smooth_probes,
        p3_enr_nonsmooth_hits,
        p3_enr_nonsmooth_probes,
        pooled_enr_sm_rate,
        pooled_enr_ns_rate,
        pooled_enr_ratio,
        pooled_enr_z,
        p3_enr_max_abs_z_curve,
        p3_rho_solves,
        p3_rho_verified,
        p3_ic_solves,
        p3_ic_verified,
        p3_ic_rels_total,
        p3_ic_s3_verified,
        p3_ic_loses_ops,
        p3_ic_loses_wall,
        mean_20b_ic_over_rho_ops,
        mean_20b_ic_over_rho_ms,
        fmt_ols(&ols_ec_rho_ops),
        fmt_ols(&ols_ec_ic_ops),
        fmt_ols(&ols_ec_rho_ms),
        fmt_ols(&ols_ec_ic_ms),
        p3_rows_json.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, json_out).expect("write results.json");

    println!(
        "Wave 77A complete in {:.3}s | P1 Cl(Delta): {}/{} GL, {}/{} smooth, HM slope={:.4} vs rho={:.4} (36b speedup {:.2}x ops, {:.2}x wall) | P2 CM: {}/{} comm, {}/{} rank_gain=0 | P3 E(F_p): {}/{} hom ({:.5}%), Dickman={:.4}x, S3 enr={:.4}x (Z={:+.3}), EC rho={:.4} vs S3 IC={:.4} (loses {}/{})",
        total_wall_s,
        p1_gl_passed,
        p1_gl_total,
        p1_smooth_matched,
        p1_smooth_total,
        ols_hm_ops_vs_ord.slope,
        ols_rho_ops_vs_ord.slope,
        mean_36b_ops_speedup,
        mean_36b_wall_speedup,
        p2_comm_passed,
        p2_total_checks,
        p2_zero_rank_gain,
        p2_systems_checked,
        p3_hom_canon_matches,
        p3_ec_smooth_total,
        100.0 * (p3_hom_canon_matches as f64) / (p3_ec_smooth_total as f64),
        pooled_dickman_ratio,
        pooled_enr_ratio,
        pooled_enr_z,
        ols_ec_rho_ops.slope,
        ols_ec_ic_ops.slope,
        p3_ic_loses_ops,
        p3_bits.len(),
    );
}
