#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use bin_koblitz_rho_ref::gf2::Fe131;
use bin_koblitz_rho_ref::koblitz::{
    run_panel1, run_panel2, Ecc2k130, KoblitzCurveSmall, Panel1Result, Panel2Result, Scalar131,
};
use bin_koblitz_rho_ref::prime_fp::{run_panel3, Panel3Result, PrimeCurve};
use bin_koblitz_rho_ref::stats::{
    escape_json, parse_hex_131, parse_hex_u64, parse_json, SummaryStats,
};

fn fmt_summary(s: &SummaryStats) -> String {
    format!(
        "{{\"n\":{},\"mean\":{:.6},\"median\":{:.6},\"std\":{:.6},\"cv\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6}}}",
        s.n, s.mean, s.median, s.std, s.cv, s.ci95_low, s.ci95_high
    )
}

fn serialize_results(
    study_id: &str,
    lead_id: &str,
    p1: &Panel1Result,
    p2: &Panel2Result,
    p3: &Panel3Result,
    wall_s: f64,
) -> String {
    let mut out = String::with_capacity(32768);
    out.push_str("{\n");
    out.push_str(&format!("  \"study_id\": \"{}\",\n", escape_json(study_id)));
    out.push_str(&format!("  \"lead_id\": \"{}\",\n", escape_json(lead_id)));
    out.push_str(&format!("  \"wall_time_s\": {wall_s:.6},\n"));

    // Panel 1
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_solves\": {},\n", p1.total_solves));
    out.push_str(&format!("    \"total_verified\": {},\n", p1.total_verified));
    out.push_str(&format!(
        "    \"total_replay_verified\": {},\n",
        p1.total_replay_verified
    ));
    out.push_str(&format!("    \"aa_replay_runs\": {},\n", p1.aa_replay_runs));
    out.push_str(&format!(
        "    \"aa_replay_exact\": {},\n",
        p1.aa_replay_exact
    ));
    out.push_str(&format!(
        "    \"aa_wall_drift_pct\": {:.6},\n",
        p1.aa_wall_drift_pct
    ));
    out.push_str(&format!(
        "    \"ols_plain\": {{\"slope\":{:.6},\"slope_se\":{:.6},\"r2\":{:.6}}},\n",
        p1.ols_plain.slope, p1.ols_plain.slope_se, p1.ols_plain.r2
    ));
    out.push_str(&format!(
        "    \"ols_neg\": {{\"slope\":{:.6},\"slope_se\":{:.6},\"r2\":{:.6}}},\n",
        p1.ols_neg.slope, p1.ols_neg.slope_se, p1.ols_neg.r2
    ));
    out.push_str(&format!(
        "    \"ols_strong_normalized\": {{\"slope\":{:.6},\"slope_se\":{:.6},\"r2\":{:.6}}},\n",
        p1.ols_strong.slope, p1.ols_strong.slope_se, p1.ols_strong.r2
    ));
    out.push_str(&format!(
        "    \"pooled_w32_eea180_fmul_per_step\": {:.6},\n",
        p1.pooled_w32_eea180_fmul
    ));
    out.push_str(&format!(
        "    \"pooled_w64_eea180_fmul_per_step\": {:.6},\n",
        p1.pooled_w64_eea180_fmul
    ));
    out.push_str(&format!(
        "    \"pooled_w1024_eea180_fmul_per_step\": {:.6},\n",
        p1.pooled_w1024_eea180_fmul
    ));
    out.push_str(&format!(
        "    \"w32_to_w1024_fmul_speedup\": {:.6},\n",
        p1.w32_to_w1024_fmul_speedup
    ));
    out.push_str(&format!(
        "    \"w32_to_w1024_ns_speedup\": {:.6}\n",
        p1.w32_to_w1024_ns_speedup
    ));
    out.push_str("  },\n");

    out.push_str("  \"panel1_rungs\": [\n");
    for (ri, r) in p1.rungs.iter().enumerate() {
        out.push_str("    {\n");
        out.push_str(&format!("      \"n\": {},\n", r.n));
        out.push_str(&format!("      \"order_n\": {},\n", r.order_n));
        out.push_str(&format!("      \"targets\": {},\n", r.targets));
        out.push_str(&format!("      \"floor_plain\": {:.6},\n", r.floor_plain));
        out.push_str(&format!("      \"floor_neg\": {:.6},\n", r.floor_neg));
        out.push_str(&format!("      \"floor_strong\": {:.6},\n", r.floor_strong));
        out.push_str(&format!(
            "      \"plain_steps\": {},\n",
            fmt_summary(&r.plain_steps)
        ));
        out.push_str(&format!(
            "      \"neg_steps\": {},\n",
            fmt_summary(&r.neg_steps)
        ));
        out.push_str(&format!(
            "      \"strong_w32_steps\": {},\n",
            fmt_summary(&r.strong_w32_steps)
        ));
        out.push_str(&format!(
            "      \"strong_w1024_steps\": {},\n",
            fmt_summary(&r.strong_w1024_steps)
        ));
        out.push_str(&format!(
            "      \"plain_over_floor\": {:.6},\n",
            r.plain_over_floor
        ));
        out.push_str(&format!(
            "      \"neg_over_floor\": {:.6},\n",
            r.neg_over_floor
        ));
        out.push_str(&format!(
            "      \"strong_over_floor\": {:.6},\n",
            r.strong_over_floor
        ));
        out.push_str(&format!(
            "      \"plain_over_strong\": {:.6},\n",
            r.plain_over_strong
        ));
        out.push_str(&format!(
            "      \"theory_sqrt_2n\": {:.6},\n",
            r.theory_sqrt_2n
        ));
        out.push_str(&format!(
            "      \"neg_over_strong\": {:.6},\n",
            r.neg_over_strong
        ));
        out.push_str(&format!(
            "      \"w32_vs_w1024_step_ratio\": {:.6},\n",
            r.w32_vs_w1024_step_ratio
        ));
        out.push_str(&format!(
            "      \"w32_vs_w1024_max_step_diff\": {},\n",
            r.w32_vs_w1024_max_step_diff
        ));
        out.push_str(&format!(
            "      \"verified_solves\": {},\n",
            r.verified_solves
        ));
        out.push_str(&format!(
            "      \"replay_verified\": {},\n",
            r.replay_verified
        ));
        out.push_str("      \"pricing\": [\n");
        for (pi, p) in r.pricing.iter().enumerate() {
            out.push_str(&format!(
                "        {{\"batch_w\":{},\"steps\":{},\"raw_fmul_per_step\":{:.6},\"raw_fsqr_per_step\":{:.6},\"raw_finv_per_step\":{:.8},\"fmul_eq_eea180_per_step\":{:.6},\"fmul_eq_ops30_per_step\":{:.6},\"fmul_itoh_tsujii_per_step\":{:.6},\"ns_per_step\":{:.6}}}{}\n",
                p.batch_w,
                p.steps,
                p.raw_fmul_per_step,
                p.raw_fsqr_per_step,
                p.raw_finv_per_step,
                p.fmul_eq_eea180_per_step,
                p.fmul_eq_ops30_per_step,
                p.fmul_itoh_tsujii_per_step,
                p.ns_per_step,
                if pi + 1 < r.pricing.len() { "," } else { "" }
            ));
        }
        out.push_str("      ]\n");
        out.push_str(if ri + 1 < p1.rungs.len() {
            "    },\n"
        } else {
            "    }\n"
        });
    }
    out.push_str("  ],\n");

    // Panel 2
    let fmt_walk131 = |w: &bin_koblitz_rho_ref::koblitz::LiveWalk131Result| -> String {
        let certs: Vec<String> = w
            .sample_certs
            .iter()
            .map(|c| {
                format!(
                    "{{\"lane_id\":{},\"trail_steps\":{},\"dp_x_can_hex\":\"{}\",\"replayed_exact\":{},\"scalar_verified\":{}}}",
                    c.lane_id, c.trail_steps, c.dp_x_can_hex, c.replayed_exact, c.scalar_verified
                )
            })
            .collect();
        format!(
            "{{\"batch_w\":{},\"rounds\":{},\"total_steps\":{},\"dp_bits\":{},\"final_points_on_curve\":{},\"final_points_total\":{},\"dps_found\":{},\"dps_replay_verified\":{},\"dps_scalar_verified\":{},\"raw_fmul_per_step\":{:.6},\"raw_fsqr_per_step\":{:.6},\"raw_finv_per_step\":{:.8},\"fmul_eq_eea180_per_step\":{:.6},\"fmul_itoh_tsujii_per_step\":{:.6},\"ns_per_step\":{:.6},\"sample_certs\":[{}]}}",
            w.batch_w,
            w.rounds,
            w.total_steps,
            w.dp_bits,
            w.final_points_on_curve,
            w.final_points_total,
            w.dps_found,
            w.dps_replay_verified,
            w.dps_scalar_verified,
            w.raw_fmul_per_step,
            w.raw_fsqr_per_step,
            w.raw_finv_per_step,
            w.fmul_eq_eea180_per_step,
            w.fmul_itoh_tsujii_per_step,
            w.ns_per_step,
            certs.join(",")
        )
    };
    out.push_str("  \"panel2_ecc2k130\": {\n");
    out.push_str(&format!("    \"iso_total\": {},\n", p2.iso_total));
    out.push_str(&format!("    \"iso_passed\": {},\n", p2.iso_passed));
    out.push_str(&format!(
        "    \"canon_exhaustive_checked\": {},\n",
        p2.canon_exhaustive_checked
    ));
    out.push_str(&format!(
        "    \"canon_exhaustive_exact\": {},\n",
        p2.canon_exhaustive_exact
    ));
    out.push_str(&format!("    \"equiv_total\": {},\n", p2.equiv_total));
    out.push_str(&format!(
        "    \"equiv_tau_passed\": {},\n",
        p2.equiv_tau_passed
    ));
    out.push_str(&format!(
        "    \"equiv_neg_passed\": {},\n",
        p2.equiv_neg_passed
    ));
    out.push_str(&format!(
        "    \"canon_poly_ns\": {},\n",
        fmt_summary(&p2.canon_poly_ns)
    ));
    out.push_str(&format!(
        "    \"canon_onb_ns\": {},\n",
        fmt_summary(&p2.canon_onb_ns)
    ));
    out.push_str(&format!("    \"canon_speedup\": {:.6},\n", p2.canon_speedup));
    out.push_str(&format!(
        "    \"canon_aa_drift_pct\": {:.6},\n",
        p2.canon_aa_drift_pct
    ));
    out.push_str(&format!(
        "    \"walk_w64\": {},\n",
        fmt_walk131(&p2.walk_w64)
    ));
    out.push_str(&format!(
        "    \"walk_w1024\": {},\n",
        fmt_walk131(&p2.walk_w1024)
    ));
    out.push_str(&format!(
        "    \"total_live_steps\": {},\n",
        p2.total_live_steps
    ));
    out.push_str(&format!(
        "    \"projected_ecc2k130_log2_steps\": {:.6},\n",
        p2.projected_ecc2k130_log2_steps
    ));
    out.push_str(&format!(
        "    \"projected_ecc2k130_w32_log2_fmul\": {:.6},\n",
        p2.projected_ecc2k130_w32_log2_fmul
    ));
    out.push_str(&format!(
        "    \"projected_ecc2k130_w1024_log2_fmul\": {:.6},\n",
        p2.projected_ecc2k130_w1024_log2_fmul
    ));
    out.push_str(&format!(
        "    \"projected_ecc2k130_canonical_fmul_per_step\": {:.6}\n",
        p2.projected_ecc2k130_canonical_fmul_per_step
    ));
    out.push_str("  },\n");

    // Panel 3
    out.push_str("  \"panel3_prime_parity\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p3.total_curves));
    out.push_str(&format!("    \"total_solves\": {},\n", p3.total_solves));
    out.push_str(&format!("    \"total_verified\": {},\n", p3.total_verified));
    out.push_str(&format!(
        "    \"invariant_target_tuples\": {},\n",
        p3.invariant_target_tuples
    ));
    out.push_str(&format!(
        "    \"total_target_tuples\": {},\n",
        p3.total_target_tuples
    ));
    out.push_str(&format!(
        "    \"max_step_diff_across_w\": {},\n",
        p3.max_step_diff_across_w
    ));
    out.push_str(&format!(
        "    \"ols_steps\": {{\"slope\":{:.6},\"slope_se\":{:.6},\"r2\":{:.6}}},\n",
        p3.ols_steps.slope, p3.ols_steps.slope_se, p3.ols_steps.r2
    ));
    out.push_str(&format!(
        "    \"w16_to_w1024_ops30_speedup\": {:.6},\n",
        p3.w16_to_w1024_ops30_speedup
    ));
    out.push_str(&format!(
        "    \"w16_to_w1024_ops80_speedup\": {:.6},\n",
        p3.w16_to_w1024_ops80_speedup
    ));
    out.push_str(&format!(
        "    \"w16_to_w1024_ns_speedup\": {:.6},\n",
        p3.w16_to_w1024_ns_speedup
    ));
    out.push_str("    \"by_batch_w\": [\n");
    for (i, row) in p3.by_batch_w.iter().enumerate() {
        out.push_str(&format!(
            "      {{\"batch_w\":{},\"raw_fmul_per_step\":{:.6},\"raw_fsqr_per_step\":{:.6},\"raw_finv_per_step\":{:.8},\"ops30_per_step\":{:.6},\"ops80_per_step\":{:.6},\"ns_per_step\":{:.6}}}{}\n",
            row.batch_w,
            row.raw_fmul_per_step,
            row.raw_fsqr_per_step,
            row.raw_finv_per_step,
            row.ops30_per_step,
            row.ops80_per_step,
            row.ns_per_step,
            if i + 1 < p3.by_batch_w.len() { "," } else { "" }
        ));
    }
    out.push_str("    ],\n");
    out.push_str("    \"by_bits\": [\n");
    for (i, row) in p3.by_bits.iter().enumerate() {
        out.push_str(&format!(
            "      {{\"bits\":{},\"curves\":{},\"solves\":{},\"verified\":{},\"step_invariant_pairs\":{},\"total_pairs\":{},\"mean_steps\":{:.6},\"floor_neg\":{:.6},\"ratio_over_floor\":{:.6}}}{}\n",
            row.bits,
            row.curves,
            row.solves,
            row.verified,
            row.step_invariant_pairs,
            row.total_pairs,
            row.mean_steps,
            row.floor_neg,
            row.ratio_over_floor,
            if i + 1 < p3.by_bits.len() { "," } else { "" }
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  }\n");
    out.push_str("}\n");
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t_all = Instant::now();
    let seeds_src = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let root = parse_json(&seeds_src);

    let study_id = root.get("study_id").as_str();
    let lead_id = root.get("lead_id").as_str();

    // Parse Panel 1
    let p1_cfg = root.get("panel1_config");
    let p1_curves: Vec<KoblitzCurveSmall> = root
        .get("panel1_koblitz_curves")
        .as_arr()
        .iter()
        .map(|c| {
            KoblitzCurveSmall::new(
                c.get("n").as_u64() as u32,
                parse_hex_u64(c.get("poly_mask_hex").as_str()),
                c.get("order_n").as_u64(),
                parse_hex_u64(c.get("gx_hex").as_str()),
                parse_hex_u64(c.get("gy_hex").as_str()),
                parse_hex_u64(c.get("tau_lambda_hex").as_str()),
                c.get("itoh_tsujii_muls").as_u64() as u32,
                c.get("dp_bits_plain").as_u64() as u32,
                c.get("dp_bits_neg").as_u64() as u32,
                c.get("dp_bits_strong").as_u64() as u32,
            )
        })
        .collect();
    let pricing_widths: Vec<usize> = p1_cfg
        .get("pricing_batch_widths")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let aa_sizes: Vec<u32> = p1_cfg
        .get("aa_replay_sizes")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();

    let t_p1 = Instant::now();
    let p1 = run_panel1(
        &p1_curves,
        p1_cfg.get("targets_per_size").as_usize(),
        p1_cfg.get("r_steps").as_usize(),
        p1_cfg.get("lanes_w32").as_usize(),
        &pricing_widths,
        p1_cfg.get("pricing_bench_steps").as_usize(),
        &aa_sizes,
        p1_cfg.get("aa_wall_blocks").as_usize(),
        p1_cfg.get("bootstrap_resamples").as_usize(),
        p1_cfg.get("bootstrap_seed").as_u64(),
        parse_hex_u64(p1_cfg.get("target_seed_base").as_str()),
        parse_hex_u64(p1_cfg.get("walk_seed_base").as_str()),
    );
    eprintln!("[timing] Panel 1 done in {:.3}s", t_p1.elapsed().as_secs_f64());

    // Parse Panel 2
    let t_p2 = Instant::now();
    let p2_cfg = root.get("panel2_ecc2k130");
    let (glo, ghi) = parse_hex_131(p2_cfg.get("onb2_gamma_poly_hex").as_str());
    let (rlo, rhi) = parse_hex_131(p2_cfg.get("order_r_hex").as_str());
    let (llo, lhi) = parse_hex_131(p2_cfg.get("tau_lambda_hex").as_str());
    let (gxlo, gxhi) = parse_hex_131(p2_cfg.get("gx_poly_hex").as_str());
    let (gylo, gyhi) = parse_hex_131(p2_cfg.get("gy_poly_hex").as_str());
    let ecc130 = Ecc2k130::new(
        Fe131::new(glo, ghi),
        Scalar131::new(rlo, rhi),
        Scalar131::new(llo, lhi),
        Fe131::new(gxlo, gxhi),
        Fe131::new(gylo, gyhi),
    );
    let p2 = run_panel2(
        &ecc130,
        p2_cfg.get("isomorphism_checks").as_usize(),
        p2_cfg.get("equivariance_checks").as_usize(),
        p2_cfg.get("canon_bench_points").as_usize(),
        p2_cfg.get("canon_bench_blocks").as_usize(),
        p2_cfg.get("walk_r_steps").as_usize(),
        p2_cfg.get("walk_dp_bits").as_u64() as u32,
        p2_cfg.get("walk_w64_rounds").as_usize(),
        p2_cfg.get("walk_w1024_rounds").as_usize(),
        parse_hex_u64(p2_cfg.get("iso_seed").as_str()),
        parse_hex_u64(p2_cfg.get("equiv_seed").as_str()),
        parse_hex_u64(p2_cfg.get("walk_seed").as_str()),
        p1_cfg.get("bootstrap_resamples").as_usize(),
        p1_cfg.get("bootstrap_seed").as_u64() ^ 0x2222,
    );
    eprintln!("[timing] Panel 2 done in {:.3}s", t_p2.elapsed().as_secs_f64());

    // Parse Panel 3
    let t_p3 = Instant::now();
    let p3_cfg = root.get("panel3_config");
    let p3_curves: Vec<PrimeCurve> = root
        .get("panel3_prime_curves")
        .as_arr()
        .iter()
        .map(|c| {
            PrimeCurve::new(
                c.get("bits").as_u64() as u32,
                c.get("curve_idx").as_usize(),
                c.get("p").as_u64(),
                c.get("a").as_u64(),
                c.get("b").as_u64(),
                c.get("order_n").as_u64(),
                c.get("gx").as_u64(),
                c.get("gy").as_u64(),
                c.get("j_inv").as_u64(),
                c.get("dp_bits").as_u64() as u32,
            )
        })
        .collect();
    let p3_widths: Vec<usize> = p3_cfg
        .get("batch_widths")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let p3 = run_panel3(
        &p3_curves,
        p3_cfg.get("targets_per_curve").as_usize(),
        p3_cfg.get("lanes_per_target").as_usize(),
        p3_cfg.get("r_steps").as_usize(),
        &p3_widths,
        p3_cfg.get("pricing_bench_steps").as_usize(),
        parse_hex_u64(p3_cfg.get("target_seed_base").as_str()),
        parse_hex_u64(p3_cfg.get("walk_seed_base").as_str()),
    );
    eprintln!("[timing] Panel 3 done in {:.3}s", t_p3.elapsed().as_secs_f64());

    let wall_s = t_all.elapsed().as_secs_f64();
    let json = serialize_results(study_id, lead_id, &p1, &p2, &p3, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out parent");
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 62B complete in {wall_s:.3}s | P1: {}/{} verified ({}/{} replay), W32->W1024 {:.3}->{:.3} fmul ({:.2}x) | P2: {}/{} iso, canon ONB speedup {:.2}x, live {} steps ({}/{} DPs replayed) | P3: {}/{} verified, {}/{} step-invariant",
        p1.total_verified,
        p1.total_solves,
        p1.total_replay_verified,
        p1.total_solves,
        p1.pooled_w32_eea180_fmul,
        p1.pooled_w1024_eea180_fmul,
        p1.w32_to_w1024_fmul_speedup,
        p2.iso_passed,
        p2.iso_total,
        p2.canon_speedup,
        p2.total_live_steps,
        p2.walk_w64.dps_replay_verified + p2.walk_w1024.dps_replay_verified,
        p2.walk_w64.dps_found + p2.walk_w1024.dps_found,
        p3.total_verified,
        p3.total_solves,
        p3.invariant_target_tuples,
        p3.total_target_tuples
    );
}
