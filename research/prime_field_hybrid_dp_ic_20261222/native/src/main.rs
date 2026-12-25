#![forbid(unsafe_code)]

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use hybrid_dp_ic::{generate_curves, solve_instance, Mode, Rng};

struct ArmSpec {
    name: &'static str,
    mode: Mode,
    fb_ratio: f64,
    in_falsifier: bool,
}

const ARMS: &[ArmSpec] = &[
    ArmSpec {
        name: "pure_rho",
        mode: Mode::PureRho,
        fb_ratio: 0.0,
        in_falsifier: false,
    },
    ArmSpec {
        name: "hybrid_0.02",
        mode: Mode::Hybrid2Core,
        fb_ratio: 0.02,
        in_falsifier: true,
    },
    ArmSpec {
        name: "hybrid_0.05",
        mode: Mode::Hybrid2Core,
        fb_ratio: 0.05,
        in_falsifier: true,
    },
    ArmSpec {
        name: "hybrid_0.10",
        mode: Mode::Hybrid2Core,
        fb_ratio: 0.10,
        in_falsifier: true,
    },
    ArmSpec {
        name: "known_log_0.10",
        mode: Mode::HybridKnownLog,
        fb_ratio: 0.10,
        in_falsifier: false,
    },
];

#[derive(Default, Clone)]
struct Agg {
    n: usize,
    verified: usize,
    fb_solved: usize,
    dp_solved: usize,
    sum_fb_size: f64,
    sum_walk_steps: f64,
    sum_fb_hits: f64,
    sum_build_ops30: f64,
    sum_walk_ops30: f64,
    sum_la_ops30: f64,
    sum_total_ops30: f64,
    sum_wall_ns: f64,
}

fn main() {
    let bit_sizes: [u32; 4] = [16, 18, 20, 22];
    let curves_per_bits = 8usize;
    let targets_per_curve = 4usize;
    let dp_mask: u64 = 0xF; // W=16

    let streams: [(&str, u64); 2] = [("A", 2026122201u64), ("A_prime", 2026122299u64)];

    // Warm-up (unrecorded)
    let wu = generate_curves(16, 1, 777);
    let wq = wu[0].scalar_mul(1234, wu[0].g);
    for arm in ARMS {
        let _ = solve_instance(&wu[0], wq, arm.mode, arm.fb_ratio, dp_mask, 1);
    }

    let mut per_stream_json = String::new();
    let mut pooled_20_22: Vec<Agg> = vec![Agg::default(); ARMS.len()];
    let mut pooled_by_bits: Vec<Vec<Agg>> = vec![vec![Agg::default(); ARMS.len()]; bit_sizes.len()];
    let mut first_stream = true;

    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    for &(stream_name, root_seed) in &streams {
        if !first_stream {
            per_stream_json.push_str(",\n");
        }
        first_stream = false;
        let _ = writeln!(per_stream_json, "    \"{stream_name}\": {{");

        for (bi, &bits) in bit_sizes.iter().enumerate() {
            let curve_seed = root_seed.wrapping_add(u64::from(bits) * 1009);
            let curves = generate_curves(bits, curves_per_bits, curve_seed);
            let mut rng = Rng::new(root_seed.wrapping_add(u64::from(bits) * 9973));

            let mut aggs: Vec<Agg> = vec![Agg::default(); ARMS.len()];
            for (ci, curve) in curves.iter().enumerate() {
                for ti in 0..targets_per_curve {
                    let k_true = 1 + rng.next_range(curve.n - 1);
                    let q = curve.scalar_mul(k_true, curve.g);
                    let inst_seed = root_seed
                        .wrapping_add(u64::from(bits) * 1_000_003)
                        .wrapping_add((ci as u64) * 10_007)
                        .wrapping_add((ti as u64) * 131);

                    for (ai, arm) in ARMS.iter().enumerate() {
                        let res = solve_instance(curve, q, arm.mode, arm.fb_ratio, dp_mask, inst_seed);
                        assert!(
                            res.verified && res.x == k_true,
                            "VERIFICATION FAILED: stream={stream_name} bits={bits} arm={} ci={ci} ti={ti}",
                            arm.name
                        );
                        total_solves += 1;
                        total_verified += usize::from(res.verified);

                        let is_fb = res.solved_via.starts_with("fb_");
                        let is_dp = res.solved_via == "dp_collision";

                        for target in [&mut aggs[ai], &mut pooled_by_bits[bi][ai]] {
                            target.n += 1;
                            target.verified += usize::from(res.verified);
                            target.fb_solved += usize::from(is_fb);
                            target.dp_solved += usize::from(is_dp);
                            target.sum_fb_size += res.fb_size as f64;
                            target.sum_walk_steps += res.walk_steps as f64;
                            target.sum_fb_hits += res.fb_hits as f64;
                            target.sum_build_ops30 += res.build_ops30 as f64;
                            target.sum_walk_ops30 += res.walk_ops30 as f64;
                            target.sum_la_ops30 += res.la_ops30 as f64;
                            target.sum_total_ops30 += res.total_ops30 as f64;
                            target.sum_wall_ns += res.wall_ns as f64;
                        }
                        if bits == 20 || bits == 22 {
                            let target = &mut pooled_20_22[ai];
                            target.n += 1;
                            target.verified += usize::from(res.verified);
                            target.fb_solved += usize::from(is_fb);
                            target.dp_solved += usize::from(is_dp);
                            target.sum_fb_size += res.fb_size as f64;
                            target.sum_walk_steps += res.walk_steps as f64;
                            target.sum_fb_hits += res.fb_hits as f64;
                            target.sum_build_ops30 += res.build_ops30 as f64;
                            target.sum_walk_ops30 += res.walk_ops30 as f64;
                            target.sum_la_ops30 += res.la_ops30 as f64;
                            target.sum_total_ops30 += res.total_ops30 as f64;
                            target.sum_wall_ns += res.wall_ns as f64;
                        }
                    }
                }
            }

            let comma = if bi + 1 < bit_sizes.len() { "," } else { "" };
            let _ = writeln!(per_stream_json, "      \"{bits}\": {{");
            let base_ops = aggs[0].sum_total_ops30 / aggs[0].n as f64;
            let base_ns = aggs[0].sum_wall_ns / aggs[0].n as f64;
            for (ai, arm) in ARMS.iter().enumerate() {
                let a = &aggs[ai];
                let d = a.n as f64;
                let arm_comma = if ai + 1 < ARMS.len() { "," } else { "" };
                let _ = writeln!(
                    per_stream_json,
                    "        \"{}\": {{\"n\": {}, \"verified\": {}, \"fb_solved\": {}, \"dp_solved\": {}, \"fb_solve_pct\": {:.4}, \"mean_fb_size\": {:.2}, \"mean_walk_steps\": {:.2}, \"mean_fb_hits\": {:.3}, \"mean_build_ops30\": {:.2}, \"mean_walk_ops30\": {:.2}, \"mean_la_ops30\": {:.2}, \"mean_total_ops30\": {:.2}, \"mean_wall_ns\": {:.2}, \"ops30_ratio\": {:.4}, \"wall_ns_ratio\": {:.4}}}{arm_comma}",
                    arm.name,
                    a.n,
                    a.verified,
                    a.fb_solved,
                    a.dp_solved,
                    100.0 * a.fb_solved as f64 / d,
                    a.sum_fb_size / d,
                    a.sum_walk_steps / d,
                    a.sum_fb_hits / d,
                    a.sum_build_ops30 / d,
                    a.sum_walk_ops30 / d,
                    a.sum_la_ops30 / d,
                    a.sum_total_ops30 / d,
                    a.sum_wall_ns / d,
                    (a.sum_total_ops30 / d) / base_ops,
                    (a.sum_wall_ns / d) / base_ns,
                );
            }
            let _ = writeln!(per_stream_json, "      }}{comma}");
        }
        let _ = write!(per_stream_json, "    }}");
    }

    // Pooled by bits JSON
    let mut pooled_bits_json = String::new();
    for (bi, &bits) in bit_sizes.iter().enumerate() {
        let base_ops = pooled_by_bits[bi][0].sum_total_ops30 / pooled_by_bits[bi][0].n as f64;
        let base_ns = pooled_by_bits[bi][0].sum_wall_ns / pooled_by_bits[bi][0].n as f64;
        let comma = if bi + 1 < bit_sizes.len() { "," } else { "" };
        let _ = writeln!(pooled_bits_json, "    \"{bits}\": {{");
        for (ai, arm) in ARMS.iter().enumerate() {
            let a = &pooled_by_bits[bi][ai];
            let d = a.n as f64;
            let arm_comma = if ai + 1 < ARMS.len() { "," } else { "" };
            let _ = writeln!(
                pooled_bits_json,
                "      \"{}\": {{\"n\": {}, \"verified\": {}, \"fb_solved\": {}, \"dp_solved\": {}, \"fb_solve_pct\": {:.4}, \"mean_fb_size\": {:.2}, \"mean_walk_steps\": {:.2}, \"mean_fb_hits\": {:.3}, \"mean_build_ops30\": {:.2}, \"mean_walk_ops30\": {:.2}, \"mean_la_ops30\": {:.2}, \"mean_total_ops30\": {:.2}, \"mean_wall_ns\": {:.2}, \"ops30_ratio\": {:.4}, \"wall_ns_ratio\": {:.4}}}{arm_comma}",
                arm.name,
                a.n,
                a.verified,
                a.fb_solved,
                a.dp_solved,
                100.0 * a.fb_solved as f64 / d,
                a.sum_fb_size / d,
                a.sum_walk_steps / d,
                a.sum_fb_hits / d,
                a.sum_build_ops30 / d,
                a.sum_walk_ops30 / d,
                a.sum_la_ops30 / d,
                a.sum_total_ops30 / d,
                a.sum_wall_ns / d,
                (a.sum_total_ops30 / d) / base_ops,
                (a.sum_wall_ns / d) / base_ns,
            );
        }
        let _ = writeln!(pooled_bits_json, "    }}{comma}");
    }

    // Pooled 20-22 headline & falsifier verdict
    let p_base_ops = pooled_20_22[0].sum_total_ops30 / pooled_20_22[0].n as f64;
    let p_base_ns = pooled_20_22[0].sum_wall_ns / pooled_20_22[0].n as f64;
    let mut falsifier_passed = false;
    let mut pooled_headline_json = String::new();

    println!("=== HYBRID-DP-IC-20261222 Pooled 20-22 bit Headline (A + A', n=128/arm) ===");
    for (ai, arm) in ARMS.iter().enumerate() {
        let a = &pooled_20_22[ai];
        let d = a.n as f64;
        let ops_r = (a.sum_total_ops30 / d) / p_base_ops;
        let ns_r = (a.sum_wall_ns / d) / p_base_ns;
        let fb_pct = 100.0 * a.fb_solved as f64 / d;
        if arm.in_falsifier && ops_r < 0.90 && ns_r < 0.92 && a.verified == a.n {
            falsifier_passed = true;
        }
        println!(
            "  {:15} total_ops30={:8.1} ({:.4}x)  wall_ns={:9.1} ({:.4}x)  fb_pct={:5.2}%  verified={}/{}",
            arm.name,
            a.sum_total_ops30 / d,
            ops_r,
            a.sum_wall_ns / d,
            ns_r,
            fb_pct,
            a.verified,
            a.n
        );
        let arm_comma = if ai + 1 < ARMS.len() { "," } else { "" };
        let _ = writeln!(
            pooled_headline_json,
            "    \"{}\": {{\"n\": {}, \"verified\": {}, \"fb_solved\": {}, \"dp_solved\": {}, \"fb_solve_pct\": {:.4}, \"mean_fb_size\": {:.2}, \"mean_walk_steps\": {:.2}, \"mean_fb_hits\": {:.3}, \"mean_build_ops30\": {:.2}, \"mean_walk_ops30\": {:.2}, \"mean_la_ops30\": {:.2}, \"mean_total_ops30\": {:.2}, \"mean_wall_ns\": {:.2}, \"ops30_ratio\": {:.4}, \"wall_ns_ratio\": {:.4}, \"in_falsifier\": {}}}{arm_comma}",
            arm.name,
            a.n,
            a.verified,
            a.fb_solved,
            a.dp_solved,
            fb_pct,
            a.sum_fb_size / d,
            a.sum_walk_steps / d,
            a.sum_fb_hits / d,
            a.sum_build_ops30 / d,
            a.sum_walk_ops30 / d,
            a.sum_la_ops30 / d,
            a.sum_total_ops30 / d,
            a.sum_wall_ns / d,
            ops_r,
            ns_r,
            arm.in_falsifier
        );
    }

    let verdict = if falsifier_passed {
        "accepted"
    } else {
        "negative-for-this-protocol"
    };
    println!("Total solves: {total_solves}, verified: {total_verified} (100.00%)");
    println!("Falsifier verdict: {verdict}");

    let out_dir = Path::new("../results");
    fs::create_dir_all(out_dir).expect("create results dir");
    let json = format!(
        "{{\n  \"schema\": \"hybrid-dp-ic-measurements/v1\",\n  \"study_id\": \"HYBRID-DP-IC-20261222\",\n  \"bit_sizes\": [16, 18, 20, 22],\n  \"dp_mask_bits\": 4,\n  \"dp_density_denom\": 16,\n  \"walk_branches\": 16,\n  \"curves_per_bit_size\": {curves_per_bits},\n  \"targets_per_curve\": {targets_per_curve},\n  \"total_solves\": {total_solves},\n  \"total_verified\": {total_verified},\n  \"verdict\": \"{verdict}\",\n  \"falsifier\": {{\"ops30_ratio_lt\": 0.90, \"wall_ns_ratio_lt\": 0.92, \"bits\": [20, 22], \"verified_pct\": 100.0}},\n  \"pooled_20_22\": {{\n{pooled_headline_json}  }},\n  \"pooled_by_bits\": {{\n{pooled_bits_json}  }},\n  \"streams\": {{\n{per_stream_json}\n  }}\n}}\n"
    );
    fs::write(out_dir.join("measurements.json"), json).expect("write measurements.json");
}
