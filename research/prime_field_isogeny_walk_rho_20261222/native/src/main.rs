#![forbid(unsafe_code)]

use isogeny_walk_rho::{
    dp_bits_for_size, solve_rho_iso_dual_walk, solve_rho_neg_single,
    solve_rho_velu_transport_only, splitmix64, Curve, CurveSpec, Point, SolveStats, VeluIso,
    CURVES,
};
use std::env;
use std::fs::File;
use std::io::Write;
use std::path::PathBuf;

const STREAM_A_SEED: u64 = 0x2026_1222_5a1e_a001;
const STREAM_A_PRIME_SEED: u64 = 0x2026_1222_9c3f_b002;
const SOLVES_PER_CELL: usize = 200;

#[derive(Clone, Debug)]
struct CellSummary {
    bits: u32,
    ell: u64,
    p: u64,
    r: u64,
    stream: String,
    arm: String,
    n: usize,
    verified: usize,
    mean_steps: f64,
    mean_velu_evals: f64,
    mean_field_muls: f64,
    mean_wall_ns: f64,
    mean_dp_inserts: f64,
    steps_samples: Vec<u64>,
    wall_ns_samples: Vec<u64>,
    muls_samples: Vec<u64>,
}

fn log_ratio_ci(num: &[u64], den: &[u64]) -> (f64, f64, f64) {
    assert_eq!(num.len(), den.len());
    let n = num.len() as f64;
    let logs: Vec<f64> = num
        .iter()
        .zip(den.iter())
        .map(|(&a, &b)| ((a.max(1) as f64) / (b.max(1) as f64)).ln())
        .collect();
    let mean_log = logs.iter().sum::<f64>() / n;
    let var_log = logs
        .iter()
        .map(|x| {
            let d = x - mean_log;
            d * d
        })
        .sum::<f64>()
        / (n - 1.0).max(1.0);
    let se = (var_log / n).sqrt();
    let z = 1.959_963_984_540_054;
    (mean_log.exp(), (mean_log - z * se).exp(), (mean_log + z * se).exp())
}

fn summarize_cell(
    spec: &CurveSpec,
    stream: &str,
    arm: &str,
    stats: &[SolveStats],
) -> CellSummary {
    let n = stats.len();
    let nf = n as f64;
    let verified = stats.iter().filter(|s| s.verified).count();
    let mean_steps = stats.iter().map(|s| s.steps as f64).sum::<f64>() / nf;
    let mean_velu_evals = stats.iter().map(|s| s.velu_evals as f64).sum::<f64>() / nf;
    let mean_field_muls = stats.iter().map(|s| s.field_muls as f64).sum::<f64>() / nf;
    let mean_wall_ns = stats.iter().map(|s| s.wall_ns as f64).sum::<f64>() / nf;
    let mean_dp_inserts = stats.iter().map(|s| s.dp_inserts as f64).sum::<f64>() / nf;
    CellSummary {
        bits: spec.bits,
        ell: spec.ell,
        p: spec.p,
        r: spec.r,
        stream: stream.to_string(),
        arm: arm.to_string(),
        n,
        verified,
        mean_steps,
        mean_velu_evals,
        mean_field_muls,
        mean_wall_ns,
        mean_dp_inserts,
        steps_samples: stats.iter().map(|s| s.steps).collect(),
        wall_ns_samples: stats.iter().map(|s| s.wall_ns).collect(),
        muls_samples: stats.iter().map(|s| s.field_muls).collect(),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_path = if let Some(pos) = args.iter().position(|a| a == "--out") {
        PathBuf::from(args.get(pos + 1).expect("--out requires path"))
    } else {
        PathBuf::from("measurements.json")
    };
    let solves_per_cell = if let Some(pos) = args.iter().position(|a| a == "--n") {
        args.get(pos + 1)
            .expect("--n requires integer")
            .parse::<usize>()
            .expect("invalid --n")
    } else {
        SOLVES_PER_CELL
    };

    let streams = [
        ("stream_a", STREAM_A_SEED),
        ("stream_a_prime", STREAM_A_PRIME_SEED),
    ];

    let mut cells: Vec<CellSummary> = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    for spec in CURVES {
        let curve = Curve { p: spec.p, a: spec.a, b: spec.b, r: spec.r };
        let iso = VeluIso::new(&curve, spec.ell, spec.tx, spec.ty);
        let g = Point::Affine { x: spec.gx, y: spec.gy };
        let dp_bits = dp_bits_for_size(spec.bits);

        for (stream_name, base_seed) in streams {
            let mut rng = base_seed ^ ((spec.bits as u64) << 32) ^ (spec.ell << 16) ^ spec.r;
            let mut s_base = Vec::with_capacity(solves_per_cell);
            let mut s_trans = Vec::with_capacity(solves_per_cell);
            let mut s_dual = Vec::with_capacity(solves_per_cell);

            for idx in 0..solves_per_cell {
                let secret = 1 + (splitmix64(&mut rng) % (spec.r - 1));
                let walk_seed = splitmix64(&mut rng);
                let q = curve.mul(g, secret);

                // Rotate arm execution order by index to eliminate cache/thermal ordering bias.
                let (r1, r2, r3) = match idx % 3 {
                    0 => {
                        let a = solve_rho_neg_single(&curve, g, q, dp_bits, walk_seed);
                        let b = solve_rho_velu_transport_only(&curve, &iso, g, q, dp_bits, walk_seed);
                        let c = solve_rho_iso_dual_walk(&curve, &iso, g, q, dp_bits, walk_seed);
                        (a, b, c)
                    }
                    1 => {
                        let b = solve_rho_velu_transport_only(&curve, &iso, g, q, dp_bits, walk_seed);
                        let c = solve_rho_iso_dual_walk(&curve, &iso, g, q, dp_bits, walk_seed);
                        let a = solve_rho_neg_single(&curve, g, q, dp_bits, walk_seed);
                        (a, b, c)
                    }
                    _ => {
                        let c = solve_rho_iso_dual_walk(&curve, &iso, g, q, dp_bits, walk_seed);
                        let a = solve_rho_neg_single(&curve, g, q, dp_bits, walk_seed);
                        let b = solve_rho_velu_transport_only(&curve, &iso, g, q, dp_bits, walk_seed);
                        (a, b, c)
                    }
                };

                assert!(r1.verified && r1.recovered_x == secret, "rho_neg_single failed");
                assert!(r2.verified && r2.recovered_x == secret, "rho_velu_transport_only failed");
                assert!(r3.verified && r3.recovered_x == secret, "rho_iso_dual_walk failed");
                s_base.push(r1);
                s_trans.push(r2);
                s_dual.push(r3);
            }

            total_solves += 3 * solves_per_cell;
            total_verified += s_base.iter().filter(|s| s.verified).count()
                + s_trans.iter().filter(|s| s.verified).count()
                + s_dual.iter().filter(|s| s.verified).count();

            cells.push(summarize_cell(spec, stream_name, "rho_neg_single", &s_base));
            cells.push(summarize_cell(spec, stream_name, "rho_velu_transport_only", &s_trans));
            cells.push(summarize_cell(spec, stream_name, "rho_iso_dual_walk", &s_dual));
        }
    }

    // Helper to pool samples by predicate
    let pool = |arm: &str, pred: &dyn Fn(&CellSummary) -> bool| -> (Vec<u64>, Vec<u64>, Vec<u64>, f64) {
        let mut st = Vec::new();
        let mut wa = Vec::new();
        let mut mu = Vec::new();
        let mut ve_sum = 0.0;
        let mut ve_n = 0usize;
        for c in &cells {
            if c.arm == arm && pred(c) {
                st.extend_from_slice(&c.steps_samples);
                wa.extend_from_slice(&c.wall_ns_samples);
                mu.extend_from_slice(&c.muls_samples);
                ve_sum += c.mean_velu_evals * (c.n as f64);
                ve_n += c.n;
            }
        }
        (st, wa, mu, ve_sum / (ve_n.max(1) as f64))
    };

    // Pooled 20-22 bit falsifier check
    let is_20_22 = |c: &CellSummary| c.bits == 20 || c.bits == 22;
    let (b_st, b_wa, b_mu, _) = pool("rho_neg_single", &is_20_22);
    let (t_st, t_wa, t_mu, t_ve) = pool("rho_velu_transport_only", &is_20_22);
    let (d_st, d_wa, d_mu, d_ve) = pool("rho_iso_dual_walk", &is_20_22);

    let t_st_ci = log_ratio_ci(&t_st, &b_st);
    let t_wa_ci = log_ratio_ci(&t_wa, &b_wa);
    let t_mu_ci = log_ratio_ci(&t_mu, &b_mu);
    let d_st_ci = log_ratio_ci(&d_st, &b_st);
    let d_wa_ci = log_ratio_ci(&d_wa, &b_wa);
    let d_mu_ci = log_ratio_ci(&d_mu, &b_mu);

    let trans_triggers =
        t_st_ci.0 < 0.90 && t_wa_ci.0 < 0.95 && t_st_ci.2 < 0.99 && t_wa_ci.2 < 0.99 && total_verified == total_solves;
    let dual_triggers =
        d_st_ci.0 < 0.90 && d_wa_ci.0 < 0.95 && d_st_ci.2 < 0.99 && d_wa_ci.2 < 0.99 && total_verified == total_solves;
    let falsifier_triggered = trans_triggers || dual_triggers;

    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"ISOGENY-WALK-RHO-20261222\",\n");
    json.push_str(&format!("  \"solves_per_cell\": {},\n", solves_per_cell));
    json.push_str(&format!("  \"total_solves\": {},\n", total_solves));
    json.push_str(&format!("  \"total_verified\": {},\n", total_verified));
    json.push_str(&format!("  \"correctness_rate\": {:.6},\n", (total_verified as f64) / (total_solves as f64)));
    json.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    json.push_str(&format!("  \"verdict\": \"{}\",\n", if falsifier_triggered { "falsified" } else { "null_retained_negative" }));

    json.push_str("  \"pooled_20_22\": {\n");
    json.push_str(&format!("    \"n_paired_solves\": {},\n", b_st.len()));
    json.push_str(&format!(
        "    \"rho_neg_single\": {{ \"mean_steps\": {:.2}, \"mean_wall_ns\": {:.2}, \"mean_field_muls\": {:.2}, \"mean_velu_evals\": 0.00 }},\n",
        b_st.iter().map(|&x| x as f64).sum::<f64>() / b_st.len() as f64,
        b_wa.iter().map(|&x| x as f64).sum::<f64>() / b_wa.len() as f64,
        b_mu.iter().map(|&x| x as f64).sum::<f64>() / b_mu.len() as f64
    ));
    json.push_str(&format!(
        "    \"rho_velu_transport_only\": {{ \"mean_steps\": {:.2}, \"mean_wall_ns\": {:.2}, \"mean_field_muls\": {:.2}, \"mean_velu_evals\": {:.2}, \"steps_ratio\": {:.6}, \"steps_ci95\": [{:.6}, {:.6}], \"wall_ns_ratio\": {:.6}, \"wall_ns_ci95\": [{:.6}, {:.6}], \"field_muls_ratio\": {:.6}, \"field_muls_ci95\": [{:.6}, {:.6}] }},\n",
        t_st.iter().map(|&x| x as f64).sum::<f64>() / t_st.len() as f64,
        t_wa.iter().map(|&x| x as f64).sum::<f64>() / t_wa.len() as f64,
        t_mu.iter().map(|&x| x as f64).sum::<f64>() / t_mu.len() as f64,
        t_ve,
        t_st_ci.0, t_st_ci.1, t_st_ci.2,
        t_wa_ci.0, t_wa_ci.1, t_wa_ci.2,
        t_mu_ci.0, t_mu_ci.1, t_mu_ci.2
    ));
    json.push_str(&format!(
        "    \"rho_iso_dual_walk\": {{ \"mean_steps\": {:.2}, \"mean_wall_ns\": {:.2}, \"mean_field_muls\": {:.2}, \"mean_velu_evals\": {:.2}, \"steps_ratio\": {:.6}, \"steps_ci95\": [{:.6}, {:.6}], \"wall_ns_ratio\": {:.6}, \"wall_ns_ci95\": [{:.6}, {:.6}], \"field_muls_ratio\": {:.6}, \"field_muls_ci95\": [{:.6}, {:.6}] }}\n",
        d_st.iter().map(|&x| x as f64).sum::<f64>() / d_st.len() as f64,
        d_wa.iter().map(|&x| x as f64).sum::<f64>() / d_wa.len() as f64,
        d_mu.iter().map(|&x| x as f64).sum::<f64>() / d_mu.len() as f64,
        d_ve,
        d_st_ci.0, d_st_ci.1, d_st_ci.2,
        d_wa_ci.0, d_wa_ci.1, d_wa_ci.2,
        d_mu_ci.0, d_mu_ci.1, d_mu_ci.2
    ));
    json.push_str("  },\n");

    // Per-bit-size summary (pooled across ell=2,3 and both streams)
    json.push_str("  \"by_bits\": [\n");
    for (bi, &bits) in [16u32, 18, 20, 22].iter().enumerate() {
        let pred = |c: &CellSummary| c.bits == bits;
        let (bs, bw, bm, _) = pool("rho_neg_single", &pred);
        let (ts, tw, tm, tve) = pool("rho_velu_transport_only", &pred);
        let (ds, dw, dm, dve) = pool("rho_iso_dual_walk", &pred);
        let tsr = log_ratio_ci(&ts, &bs);
        let twr = log_ratio_ci(&tw, &bw);
        let dsr = log_ratio_ci(&ds, &bs);
        let dwr = log_ratio_ci(&dw, &bw);
        let tmr = log_ratio_ci(&tm, &bm);
        let dmr = log_ratio_ci(&dm, &bm);
        json.push_str("    {\n");
        json.push_str(&format!("      \"bits\": {}, \"n_paired\": {},\n", bits, bs.len()));
        json.push_str(&format!(
            "      \"rho_neg_single\": {{ \"mean_steps\": {:.2}, \"mean_wall_ns\": {:.2}, \"mean_field_muls\": {:.2}, \"mean_velu_evals\": 0.00 }},\n",
            bs.iter().map(|&x| x as f64).sum::<f64>() / bs.len() as f64,
            bw.iter().map(|&x| x as f64).sum::<f64>() / bw.len() as f64,
            bm.iter().map(|&x| x as f64).sum::<f64>() / bm.len() as f64
        ));
        json.push_str(&format!(
            "      \"rho_velu_transport_only\": {{ \"mean_steps\": {:.2}, \"mean_wall_ns\": {:.2}, \"mean_field_muls\": {:.2}, \"mean_velu_evals\": {:.2}, \"steps_ratio\": {:.6}, \"steps_ci95\": [{:.6}, {:.6}], \"wall_ns_ratio\": {:.6}, \"wall_ns_ci95\": [{:.6}, {:.6}], \"field_muls_ratio\": {:.6} }},\n",
            ts.iter().map(|&x| x as f64).sum::<f64>() / ts.len() as f64,
            tw.iter().map(|&x| x as f64).sum::<f64>() / tw.len() as f64,
            tm.iter().map(|&x| x as f64).sum::<f64>() / tm.len() as f64,
            tve, tsr.0, tsr.1, tsr.2, twr.0, twr.1, twr.2, tmr.0
        ));
        json.push_str(&format!(
            "      \"rho_iso_dual_walk\": {{ \"mean_steps\": {:.2}, \"mean_wall_ns\": {:.2}, \"mean_field_muls\": {:.2}, \"mean_velu_evals\": {:.2}, \"steps_ratio\": {:.6}, \"steps_ci95\": [{:.6}, {:.6}], \"wall_ns_ratio\": {:.6}, \"wall_ns_ci95\": [{:.6}, {:.6}], \"field_muls_ratio\": {:.6} }}\n",
            ds.iter().map(|&x| x as f64).sum::<f64>() / ds.len() as f64,
            dw.iter().map(|&x| x as f64).sum::<f64>() / dw.len() as f64,
            dm.iter().map(|&x| x as f64).sum::<f64>() / dm.len() as f64,
            dve, dsr.0, dsr.1, dsr.2, dwr.0, dwr.1, dwr.2, dmr.0
        ));
        json.push_str(if bi + 1 < 4 { "    },\n" } else { "    }\n" });
    }
    json.push_str("  ],\n");

    // Per-cell records (without raw sample arrays to keep JSON compact)
    json.push_str("  \"cells\": [\n");
    for (ci, c) in cells.iter().enumerate() {
        json.push_str(&format!(
            "    {{ \"bits\": {}, \"ell\": {}, \"p\": {}, \"r\": {}, \"stream\": \"{}\", \"arm\": \"{}\", \"n\": {}, \"verified\": {}, \"mean_steps\": {:.2}, \"mean_velu_evals\": {:.2}, \"mean_field_muls\": {:.2}, \"mean_wall_ns\": {:.2}, \"mean_dp_inserts\": {:.2} }}{}\n",
            c.bits, c.ell, c.p, c.r, c.stream, c.arm, c.n, c.verified,
            c.mean_steps, c.mean_velu_evals, c.mean_field_muls, c.mean_wall_ns, c.mean_dp_inserts,
            if ci + 1 < cells.len() { "," } else { "" }
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).expect("create out dir");
        }
    }
    let mut f = File::create(&out_path).expect("create output file");
    f.write_all(json.as_bytes()).expect("write output json");
    println!(
        "Wrote {} ({} solves, {} verified, falsifier_triggered={})",
        out_path.display(),
        total_solves,
        total_verified,
        falsifier_triggered
    );
}
