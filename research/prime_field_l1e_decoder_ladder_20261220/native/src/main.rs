#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;

use l1e_decoder_ladder::experiment::{run_full_experiment, run_otto_arm, FullExperimentReport};

fn format_report_json(rep: &FullExperimentReport, wall_secs: f64) -> String {
    let mut s = String::with_capacity(16384);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"L1E-20261220\",\n");
    s.push_str(&format!("  \"wall_seconds\": {:.6},\n", wall_secs));
    s.push_str(&format!(
        "  \"total_bijection_mismatches\": {},\n",
        rep.total_bijection_mismatches
    ));
    s.push_str(&format!(
        "  \"total_conv2_mismatches\": {},\n",
        rep.total_conv2_mismatches
    ));
    s.push_str(&format!(
        "  \"total_rho_failures\": {},\n",
        rep.total_rho_failures
    ));
    s.push_str(&format!(
        "  \"max_aa_rel_gap\": {:.6},\n",
        rep.max_aa_rel_gap
    ));
    s.push_str(&format!("  \"p1_pass\": {},\n", rep.p1_pass));
    s.push_str(&format!("  \"p2_pass\": {},\n", rep.p2_pass));
    s.push_str(&format!("  \"p3_pass\": {},\n", rep.p3_pass));
    s.push_str(&format!(
        "  \"falsifier_fired\": {},\n",
        rep.falsifier_fired
    ));

    // Rho summaries
    s.push_str("  \"rho\": [\n");
    for (idx, r) in rep.rho.iter().enumerate() {
        let comma = if idx + 1 < rep.rho.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"r\": {}, \"mean_group_ops\": {:.3}, \"mean_field_ops\": {:.3}, \"field_ops_per_group_op\": {:.4}, \"verified\": {}, \"total\": {}}}{}\n",
            r.p, r.r, r.mean_group_ops, r.mean_field_ops, r.field_ops_per_group_op, r.verified_count, r.total_count, comma
        ));
    }
    s.push_str("  ],\n");

    // Exponent fits
    s.push_str("  \"exponent_fits\": [\n");
    for (idx, f) in rep.fits.iter().enumerate() {
        let comma = if idx + 1 < rep.fits.len() { "," } else { "" };
        let wins: Vec<String> = f
            .c_windows
            .iter()
            .map(|(lbl, val)| format!("{{\"window\": \"{}\", \"c\": {:.6}}}", lbl, val))
            .collect();
        s.push_str(&format!(
            "    {{\"m\": {}, \"decoder\": \"{}\", \"coordinate_accessible\": {}, \"unit\": \"{}\", \"c_all\": {:.6}, \"threshold\": {:.3}, \"falsifier_fired\": {}, \"windows\": [{}]}}{}\n",
            f.m,
            f.decoder,
            f.coordinate_accessible,
            f.unit,
            f.c_all,
            f.threshold,
            f.falsifier_fired,
            wins.join(", "),
            comma
        ));
    }
    s.push_str("  ],\n");

    // Cells
    s.push_str("  \"cells\": [\n");
    for (cidx, c) in rep.cells.iter().enumerate() {
        let ccomma = if cidx + 1 < rep.cells.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\n      \"p\": {}, \"b_curve\": {}, \"r\": {}, \"m\": {}, \"B\": {}, \"n_ntt\": {}, \"t_bench\": {:.6}, \"bijection_mismatches\": {}, \"conv2_mismatches\": {},\n      \"decoders\": [\n",
            c.p, c.b_curve, c.r, c.m, c.fb_size, c.n_ntt, c.t_bench, c.bijection_mismatches, c.conv2_mismatches
        ));
        for (didx, d) in c.decoders.iter().enumerate() {
            let dcomma = if didx + 1 < c.decoders.len() { "," } else { "" };
            s.push_str(&format!(
                "        {{\"name\": \"{}\", \"coordinate_accessible\": {}, \"setup_group_ops\": {}, \"setup_field_ops\": {}, \"online_group_ops_mean\": {:.3}, \"online_field_ops_mean\": {:.3}, \"amortized_group_ops\": {:.3}, \"amortized_field_ops\": {:.3}, \"amortized_set0_cost\": {:.3}, \"amortized_set1_cost\": {:.3}, \"aa_rel_gap\": {:.6}, \"ratio_to_bench_group\": {:.3}, \"ratio_to_bench_field\": {:.3}, \"total_hits\": {}}}{}\n",
                d.name,
                d.coordinate_accessible,
                d.setup_group_ops,
                d.setup_field_ops,
                d.online_group_ops_mean,
                d.online_field_ops_mean,
                d.amortized_group_ops,
                d.amortized_field_ops,
                d.amortized_set0_cost,
                d.amortized_set1_cost,
                d.aa_rel_gap,
                d.ratio_to_bench_group,
                d.ratio_to_bench_field,
                d.total_hits,
                dcomma
            ));
        }
        s.push_str(&format!("      ]\n    }}{}\n", ccomma));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() >= 2 && args[1] == "--otto-arm" {
        let arm = &args[2];
        let mut seed = 1u64;
        if let Ok(s) = env::var("OTTO_SEED") {
            seed = s.parse().expect("valid OTTO_SEED");
        }
        let mut i = 3;
        while i + 1 < args.len() {
            if args[i] == "--seed" {
                seed = args[i + 1].parse().expect("valid --seed");
            }
            i += 2;
        }
        println!("{}", run_otto_arm(arm, seed));
        return;
    }

    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(args[i + 1].clone());
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let rep = run_full_experiment();
    let wall = t0.elapsed().as_secs_f64();
    let json = format_report_json(&rep, wall);

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("write results json");
        eprintln!(
            "L1E complete in {:.3}s | P1={} P2={} P3={} falsifier={} | wrote {}",
            wall, rep.p1_pass, rep.p2_pass, rep.p3_pass, rep.falsifier_fired, path
        );
    } else {
        println!("{json}");
    }
}
