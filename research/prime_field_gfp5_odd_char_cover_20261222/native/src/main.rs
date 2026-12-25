#![forbid(unsafe_code)]

use gfp5_odd_char_cover::{
    build_subfield_fb, check_weil_restriction_reducible, curve_order_bsgs, cyclefree_pollard_rho,
    factor_u64, gfp5_s4_s5_ic_solve, probe_splitting_probabilities, Curve, Fp5Ctx, OpCounter,
    Point, Rng,
};
use std::env;
use std::fs;
use std::time::Instant;

fn median_f64(vals: &mut [f64]) -> f64 {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

fn find_generator(ctx: &Fp5Ctx, curve: &Curve, order: u64, r: u64, rng: &mut Rng) -> Point {
    let mut ops = OpCounter::default();
    let cofactor = order / r;
    loop {
        let pt = curve.random_point(ctx, rng, &mut ops);
        let g = curve.scalar_mul(ctx, pt, cofactor, &mut ops);
        if g != Point::Inf && curve.scalar_mul(ctx, g, r, &mut ops) == Point::Inf {
            return g;
        }
    }
}

fn main() {
    let start_total = Instant::now();
    let args: Vec<String> = env::args().collect();
    let out_path = args.windows(2).find(|w| w[0] == "--out").map(|w| w[1].clone());

    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"GFP5-ODD-CHAR-COVER-20261222\",\n");

    // ------------------------------------------------------------
    // PART A: Weil-restriction Frobenius polynomial irreducibility
    // ------------------------------------------------------------
    let part_a_primes = [7u64, 11, 13, 17, 19];
    let n_non_sub = 20usize;
    let n_planted = 4usize;
    let mut rng_a = Rng::new(2026122201);
    let mut rng_ap = Rng::new(2026122202);

    let mut total_non_sub = 0usize;
    let mut total_non_sub_reducible = 0usize;
    let mut total_planted = 0usize;
    let mut total_planted_reducible = 0usize;

    json.push_str("  \"part_a\": {\n    \"cells\": [\n");
    for (pi, &p) in part_a_primes.iter().enumerate() {
        let ctx = Fp5Ctx::new(p);
        let mut cell_non_sub_red = 0usize;
        let mut cell_planted_red = 0usize;

        for ci in 0..n_non_sub {
            let curve = loop {
                let a = ctx.random_elem(&mut rng_a);
                let b = ctx.random_elem(&mut rng_a);
                let c = Curve { a, b };
                if !c.is_nonsingular(&ctx) {
                    continue;
                }
                let j = c.j_invariant(&ctx);
                if !ctx.is_in_fp(&j) {
                    break c;
                }
            };
            let order = curve_order_bsgs(&ctx, &curve, 1000 + p * 100 + ci as u64);
            let trace = (ctx.q as i64) + 1 - (order as i64);
            let res = check_weil_restriction_reducible(p, trace);
            total_non_sub += 1;
            if res.reducible {
                cell_non_sub_red += 1;
                total_non_sub_reducible += 1;
            }
        }

        for ci in 0..n_planted {
            let curve = loop {
                let a = ctx.from_fp(rng_ap.next_range(p));
                let b = ctx.from_fp(rng_ap.next_range(p));
                let c = Curve { a, b };
                if c.is_nonsingular(&ctx) {
                    break c;
                }
            };
            let order = curve_order_bsgs(&ctx, &curve, 5000 + p * 100 + ci as u64);
            let trace = (ctx.q as i64) + 1 - (order as i64);
            let res = check_weil_restriction_reducible(p, trace);
            total_planted += 1;
            if res.reducible {
                cell_planted_red += 1;
                total_planted_reducible += 1;
            }
        }

        let comma = if pi + 1 < part_a_primes.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"p\": {}, \"q\": {}, \"non_subfield\": {}, \"non_subfield_reducible\": {}, \"planted_subfield\": {}, \"planted_subfield_reducible\": {}}}{}\n",
            p, ctx.q, n_non_sub, cell_non_sub_red, n_planted, cell_planted_red, comma
        ));
    }
    json.push_str(&format!(
        "    ],\n    \"total_non_subfield\": {},\n    \"total_non_subfield_reducible\": {},\n    \"total_planted_subfield\": {},\n    \"total_planted_subfield_reducible\": {}\n  }},\n",
        total_non_sub, total_non_sub_reducible, total_planted, total_planted_reducible
    ));

    // ------------------------------------------------------------
    // PART B: Splitting census + verified DLP solves (Stream A & A')
    // ------------------------------------------------------------
    let part_b_primes = [5u64, 7, 11];
    let targets_per_stream = 5usize;
    let split_probes = 1000usize;
    let mut rng_curve = Rng::new(2026122203);
    let mut rng_sa = Rng::new(2026122204);
    let mut rng_sap = Rng::new(2026122205);
    let mut rng_ctrl = Rng::new(2026122207);

    let mut total_rho_verified = 0usize;
    let mut total_rho_runs = 0usize;
    let mut total_ic_verified = 0usize;
    let mut total_ic_runs = 0usize;
    let mut total_ctrl_verified = 0usize;
    let mut p11_ic_over_rho = 0.0f64;
    let mut p2_ok = true;
    let mut p3_ok = true;
    let mut p5_ok = true;

    json.push_str("  \"part_b\": {\n    \"cells\": [\n");
    for (pi, &p) in part_b_primes.iter().enumerate() {
        let ctx = Fp5Ctx::new(p);
        let q_threshold = p * p * p;
        // Select a non-subfield ordinary curve with large prime factor r > p^3 and |F_half| >= 2
        let (curve, order, r, fb_len) = loop {
            let a = ctx.random_elem(&mut rng_curve);
            let b = ctx.random_elem(&mut rng_curve);
            let c = Curve { a, b };
            if !c.is_nonsingular(&ctx) {
                continue;
            }
            let j = c.j_invariant(&ctx);
            if ctx.is_in_fp(&j) {
                continue;
            }
            let ord = curve_order_bsgs(&ctx, &c, 9000 + p);
            let trace = (ctx.q as i64) + 1 - (ord as i64);
            if trace % (p as i64) == 0 {
                continue;
            }
            let &(r, _) = factor_u64(ord).last().unwrap();
            if r <= q_threshold {
                continue;
            }
            let mut ops = OpCounter::default();
            let fb = build_subfield_fb(&ctx, &c, r, &mut ops);
            if fb.len() >= 2 {
                break (c, ord, r, fb.len());
            }
        };

        let g = find_generator(&ctx, &curve, order, r, &mut rng_curve);
        let split = probe_splitting_probabilities(&ctx, &curve, g, r, split_probes, 2026122206 + p);
        if !(split.p_times_prob_4 >= 0.5 / 24.0 && split.p_times_prob_4 <= 2.0 / 24.0) {
            p2_ok = false;
        }
        if (p == 5 || p == 7) && !(split.prob_5 >= 0.5 / 120.0 && split.prob_5 <= 2.0 / 120.0) {
            p3_ok = false;
        }

        // Stream A and Stream A'
        let mut rho_fpm_a = Vec::new();
        let mut rho_ns_a = Vec::new();
        let mut ic_fpm_a = Vec::new();
        let mut ic_ns_a = Vec::new();
        let mut ic_trials_a = Vec::new();

        let mut rho_fpm_ap = Vec::new();
        let mut rho_ns_ap = Vec::new();
        let mut ic_fpm_ap = Vec::new();
        let mut ic_ns_ap = Vec::new();

        for ti in 0..targets_per_stream {
            // Stream A
            let x_a = 1 + rng_sa.next_range(r - 1);
            let mut tmp_ops = OpCounter::default();
            let q_a = curve.scalar_mul(&ctx, g, x_a, &mut tmp_ops);

            let t0 = Instant::now();
            let rho_a = cyclefree_pollard_rho(&ctx, &curve, g, q_a, r, 10000 + p * 100 + ti as u64);
            let rho_dt_a = t0.elapsed().as_nanos() as f64;
            total_rho_runs += 1;
            if rho_a.verified && rho_a.x == x_a {
                total_rho_verified += 1;
            }
            rho_fpm_a.push(rho_a.fpm as f64);
            rho_ns_a.push(rho_dt_a);

            let t1 = Instant::now();
            let ic_a = gfp5_s4_s5_ic_solve(&ctx, &curve, g, q_a, r, 20000 + p * 100 + ti as u64);
            let ic_dt_a = t1.elapsed().as_nanos() as f64;
            total_ic_runs += 1;
            if ic_a.verified && ic_a.x == x_a {
                total_ic_verified += 1;
            }
            ic_fpm_a.push(ic_a.total_fpm as f64);
            ic_ns_a.push(ic_dt_a);
            ic_trials_a.push(ic_a.trials as f64);

            // Stream A'
            let x_ap = 1 + rng_sap.next_range(r - 1);
            let q_ap = curve.scalar_mul(&ctx, g, x_ap, &mut tmp_ops);

            let t2 = Instant::now();
            let rho_ap = cyclefree_pollard_rho(&ctx, &curve, g, q_ap, r, 30000 + p * 100 + ti as u64);
            let rho_dt_ap = t2.elapsed().as_nanos() as f64;
            total_rho_runs += 1;
            if rho_ap.verified && rho_ap.x == x_ap {
                total_rho_verified += 1;
            }
            rho_fpm_ap.push(rho_ap.fpm as f64);
            rho_ns_ap.push(rho_dt_ap);

            let t3 = Instant::now();
            let ic_ap = gfp5_s4_s5_ic_solve(&ctx, &curve, g, q_ap, r, 40000 + p * 100 + ti as u64);
            let ic_dt_ap = t3.elapsed().as_nanos() as f64;
            total_ic_runs += 1;
            if ic_ap.verified && ic_ap.x == x_ap {
                total_ic_verified += 1;
            }
            ic_fpm_ap.push(ic_ap.total_fpm as f64);
            ic_ns_ap.push(ic_dt_ap);
        }

        // Planted subfield control (1 per prime = 3 total)
        let ctrl_curve = loop {
            let a = ctx.from_fp(rng_ctrl.next_range(p));
            let b = ctx.from_fp(rng_ctrl.next_range(p));
            let c = Curve { a, b };
            if c.is_nonsingular(&ctx) {
                break c;
            }
        };
        let ctrl_ord = curve_order_bsgs(&ctx, &ctrl_curve, 7700 + p);
        let &(ctrl_r, _) = factor_u64(ctrl_ord).last().unwrap();
        let ctrl_g = find_generator(&ctx, &ctrl_curve, ctrl_ord, ctrl_r, &mut rng_ctrl);
        let ctrl_x = 1 + rng_ctrl.next_range(ctrl_r - 1);
        let mut c_ops = OpCounter::default();
        let ctrl_q = ctrl_curve.scalar_mul(&ctx, ctrl_g, ctrl_x, &mut c_ops);
        let ctrl_rho = cyclefree_pollard_rho(&ctx, &ctrl_curve, ctrl_g, ctrl_q, ctrl_r, 50000 + p);
        if ctrl_rho.verified && ctrl_rho.x == ctrl_x {
            total_ctrl_verified += 1;
        }

        let med_rho_fpm_a = median_f64(&mut rho_fpm_a);
        let med_rho_ns_a = median_f64(&mut rho_ns_a);
        let med_ic_fpm_a = median_f64(&mut ic_fpm_a);
        let med_ic_ns_a = median_f64(&mut ic_ns_a);
        let med_ic_trials_a = median_f64(&mut ic_trials_a);

        let med_rho_fpm_ap = median_f64(&mut rho_fpm_ap);
        let med_rho_ns_ap = median_f64(&mut rho_ns_ap);
        let med_ic_fpm_ap = median_f64(&mut ic_fpm_ap);
        let med_ic_ns_ap = median_f64(&mut ic_ns_ap);

        let ratio_a = med_ic_fpm_a / med_rho_fpm_a;
        let aa_rho_ratio = med_rho_fpm_a / med_rho_fpm_ap;
        if !(0.5..=2.0).contains(&aa_rho_ratio) {
            p5_ok = false;
        }
        if p == 11 {
            p11_ic_over_rho = ratio_a;
        }

        let comma = if pi + 1 < part_b_primes.len() { "," } else { "" };
        json.push_str(&format!(
            concat!(
                "      {{\n",
                "        \"p\": {}, \"q\": {}, \"order\": {}, \"r\": {}, \"fb_size_half\": {},\n",
                "        \"split_probes\": {}, \"hits_4\": {}, \"hits_5\": {},\n",
                "        \"prob_4\": {:.6}, \"p_times_prob_4\": {:.6}, \"prob_5\": {:.6},\n",
                "        \"stream_a\": {{\"rho_median_fpm\": {:.1}, \"rho_median_ns\": {:.1}, \"ic_median_fpm\": {:.1}, \"ic_median_ns\": {:.1}, \"ic_median_trials\": {:.1}, \"ic_over_rho_fpm\": {:.4}}},\n",
                "        \"stream_a_prime\": {{\"rho_median_fpm\": {:.1}, \"rho_median_ns\": {:.1}, \"ic_median_fpm\": {:.1}, \"ic_median_ns\": {:.1}}},\n",
                "        \"aa_rho_fpm_ratio\": {:.4},\n",
                "        \"planted_ctrl_verified\": {}\n",
                "      }}{}\n"
            ),
            p, ctx.q, order, r, fb_len,
            split.probes, split.hits_4, split.hits_5,
            split.prob_4, split.p_times_prob_4, split.prob_5,
            med_rho_fpm_a, med_rho_ns_a, med_ic_fpm_a, med_ic_ns_a, med_ic_trials_a, ratio_a,
            med_rho_fpm_ap, med_rho_ns_ap, med_ic_fpm_ap, med_ic_ns_ap,
            aa_rho_ratio,
            ctrl_rho.verified && ctrl_rho.x == ctrl_x,
            comma
        ));
    }
    json.push_str(&format!(
        "    ],\n    \"total_rho_verified\": {},\n    \"total_rho_runs\": {},\n    \"total_ic_verified\": {},\n    \"total_ic_runs\": {},\n    \"total_planted_ctrl_verified\": {}\n  }},\n",
        total_rho_verified, total_rho_runs, total_ic_verified, total_ic_runs, total_ctrl_verified
    ));

    // ------------------------------------------------------------
    // PART C: JV (n-1) closure arithmetic at p = 2^64 - 2^32 + 1
    // ------------------------------------------------------------
    let p_target: u128 = (1u128 << 64) - (1u128 << 32) + 1;
    let p_f64 = p_target as f64;
    let rho_bits = 160.0f64;
    let log2_24_p2 = (24.0 * p_f64 * p_f64).log2();
    let breakeven_c_pdp4_bits = rho_bits - log2_24_p2;
    let log2_24_p = (24.0 * p_f64).log2();
    let log2_120_p = (120.0 * p_f64).log2();

    json.push_str(&format!(
        concat!(
            "  \"part_c\": {{\n",
            "    \"target_prime\": \"{}\",\n",
            "    \"target_prime_log2\": {:.6},\n",
            "    \"rho_bits\": {:.2},\n",
            "    \"oa_sdh_24p_bits\": {:.4},\n",
            "    \"jv_n_minus_1_24p2_bits\": {:.4},\n",
            "    \"jv_n_minus_1_breakeven_c_pdp4_bits\": {:.4},\n",
            "    \"s5_full_120p_bits\": {:.4}\n",
            "  }},\n"
        ),
        p_target, p_f64.log2(), rho_bits, log2_24_p, log2_24_p2, breakeven_c_pdp4_bits, log2_120_p
    ));

    // ------------------------------------------------------------
    // Falsifier & Predictions Verdict
    // ------------------------------------------------------------
    let cover_floor_broken = total_non_sub_reducible >= 1;
    let ic_beats_rho_p11 = p11_ic_over_rho < 1.0;
    let falsifier_triggered = cover_floor_broken || ic_beats_rho_p11;
    let p1_ok = total_non_sub_reducible == 0 && total_planted_reducible == total_planted;
    let p4_ok = total_rho_verified == total_rho_runs
        && total_ic_verified == total_ic_runs
        && total_ctrl_verified == part_b_primes.len();
    let p6_ok = (27.0..=28.0).contains(&breakeven_c_pdp4_bits);
    let elapsed_s = start_total.elapsed().as_secs_f64();

    json.push_str(&format!(
        concat!(
            "  \"verdicts\": {{\n",
            "    \"falsifier_name\": \"gfp5_cover_or_jv_beats_rho\",\n",
            "    \"falsifier_triggered\": {},\n",
            "    \"cover_floor_broken\": {},\n",
            "    \"ic_beats_rho_p11\": {},\n",
            "    \"p11_ic_over_rho_fpm\": {:.4},\n",
            "    \"P1_weil_restriction_exact\": {},\n",
            "    \"P2_split_4_band\": {},\n",
            "    \"P3_split_5_band\": {},\n",
            "    \"P4_dlp_verified_100pct\": {},\n",
            "    \"P5_aa_rho_stability\": {},\n",
            "    \"P6_breakeven_c_pdp4_in_27_28\": {}\n",
            "  }},\n",
            "  \"elapsed_s\": {:.4}\n",
            "}}\n"
        ),
        falsifier_triggered, cover_floor_broken, ic_beats_rho_p11, p11_ic_over_rho,
        p1_ok, p2_ok, p3_ok, p4_ok, p5_ok, p6_ok, elapsed_s
    ));

    if let Some(path) = out_path {
        if let Some(parent) = std::path::Path::new(&path).parent() {
            let _ = fs::create_dir_all(parent);
        }
        fs::write(&path, &json).expect("failed to write output JSON");
        eprintln!("Wrote {} in {:.3}s", path, elapsed_s);
    } else {
        print!("{}", json);
    }
}
