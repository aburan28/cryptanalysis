//! Experiment driver for COPPERSMITH-SEMAEV-AP-20261222.
//! Zero dependencies, `#![forbid(unsafe_code)]`.

#![forbid(unsafe_code)]

mod bigint;
mod ec;
mod lll;
mod solvers;

use crate::ec::{Curve, OpCounter, Point};
use crate::lll::howgrave_graham_solve_quad;
use crate::solvers::{
    solve_coppersmith_hg_s3, solve_cyclefree_pollard_rho, solve_s3_direct_lookup, ApFactorBase,
    Rng, SolveStats,
};
use std::env;
use std::fs;
use std::time::Instant;

fn curve_for_bits(bits: u32) -> Curve {
    match bits {
        16 => Curve {
            p: 65521,
            a: 1,
            b: 35,
            order: 65761,
        },
        18 => Curve {
            p: 262139,
            a: 2,
            b: 4,
            order: 262351,
        },
        20 => Curve {
            p: 1048573,
            a: 1,
            b: 14,
            order: 1048193,
        },
        _ => panic!("unsupported bit size {bits}"),
    }
}

fn planted_instance(
    curve: &Curve,
    g: Point,
    x_bound: i64,
    rng: &mut Rng,
    ops: &mut OpCounter,
) -> (u64, u64, i64) {
    loop {
        let k1 = 1 + rng.range(curve.order - 1);
        let k2 = 1 + rng.range(curve.order - 1);
        if k1 == k2 {
            continue;
        }
        let p1 = curve.scalar_mul(g, k1, ops);
        let p2 = curve.scalar_mul(g, k2, ops);
        let p3 = curve.sub(p2, p1, ops);
        if let (
            Point::Affine { x: x1, .. },
            Point::Affine { x: x2, .. },
            Point::Affine { x: x3, .. },
        ) = (p1, p2, p3)
        {
            let span = (2 * x_bound - 1) as u64;
            let t0 = (rng.range(span) as i64) - (x_bound - 1);
            let d = 1 + rng.range(curve.p - 1);
            let x0 = curve.norm(x3 as i128 - (t0 as i128) * (d as i128));
            if let Some((a1, a0)) = curve.s3_ap_monic(x1, x2, x0, d, ops) {
                debug_assert_eq!(curve.eval_monic_quad(a1, a0, t0), 0);
                return (a1, a0, t0);
            }
        }
    }
}

fn mean_u64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.iter().map(|&v| v as f64).sum::<f64>() / (vals.len() as f64)
}

fn median_u64(vals: &[u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    let mut s = vals.to_vec();
    s.sort();
    s[s.len() / 2]
}

fn summarize_arm(stats: &[SolveStats]) -> String {
    let n = stats.len();
    let verified = stats.iter().filter(|s| s.verified).count();
    let online_ops: Vec<u64> = stats.iter().map(|s| s.online_ops30).collect();
    let cold_ops: Vec<u64> = stats.iter().map(|s| s.cold_ops30).collect();
    let online_ns: Vec<u64> = stats.iter().map(|s| s.online_ns).collect();
    let cold_ns: Vec<u64> = stats.iter().map(|s| s.cold_ns).collect();
    let steps: Vec<u64> = stats.iter().map(|s| s.steps).collect();
    let lll_calls: Vec<u64> = stats.iter().map(|s| s.lll_calls).collect();
    format!(
        "{{\"n\":{},\"verified\":{},\"mean_online_ops30\":{:.2},\"median_online_ops30\":{},\"mean_cold_ops30\":{:.2},\"median_cold_ops30\":{},\"mean_online_ns\":{:.2},\"median_online_ns\":{},\"mean_cold_ns\":{:.2},\"median_cold_ns\":{},\"mean_steps\":{:.2},\"mean_lll_calls\":{:.2}}}",
        n,
        verified,
        mean_u64(&online_ops),
        median_u64(&online_ops),
        mean_u64(&cold_ops),
        median_u64(&cold_ops),
        mean_u64(&online_ns),
        median_u64(&online_ns),
        mean_u64(&cold_ns),
        median_u64(&cold_ns),
        mean_u64(&steps),
        mean_u64(&lll_calls)
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let prime_bits = [16u32, 18, 20];
    let betas = [0.25f64, 0.35, 0.40, 0.45, 0.50];
    let configs: [(u32, u32); 2] = [(1, 1), (2, 1)];
    let planted_trials = 64usize;
    let sweep_trials = 48usize;
    let solves_per_stream = 16usize;
    let ap_beta = 0.35f64;

    // Part I-a: Planted small-root control (beta = 0.25, m = 2, t_shift = 1)
    let mut planted_json = Vec::new();
    let mut rng_ctrl = Rng::new(2026122201);
    for &bits in &prime_bits {
        let curve = curve_for_bits(bits);
        let g = curve.find_generator();
        let x_bound = (curve.p as f64).powf(0.25).floor() as i64;
        let mut recovered = 0usize;
        let mut hg_ok = 0usize;
        let mut false_roots = 0usize;
        let mut wall_ns = Vec::with_capacity(planted_trials);
        let mut lll_ops_v = Vec::with_capacity(planted_trials);
        for _ in 0..planted_trials {
            let mut ops = OpCounter::default();
            let (a1, a0, t0) = planted_instance(&curve, g, x_bound, &mut rng_ctrl, &mut ops);
            let t_start = Instant::now();
            let res = howgrave_graham_solve_quad(&curve, a1, a0, x_bound, 2, 1);
            wall_ns.push(t_start.elapsed().as_nanos() as u64);
            lll_ops_v.push(res.lll_ops);
            if res.hg_norm_satisfied {
                hg_ok += 1;
            }
            if res.roots.contains(&t0) {
                recovered += 1;
            }
            for &rt in &res.roots {
                if curve.eval_monic_quad(a1, a0, rt) != 0 {
                    false_roots += 1;
                }
            }
        }
        eprintln!(
            "[planted] bits={bits} X={x_bound} recovered={recovered}/{planted_trials} hg_ok={hg_ok}/{planted_trials} mean_ns={:.0} mean_lll_ops={:.0}",
            mean_u64(&wall_ns),
            mean_u64(&lll_ops_v)
        );
        planted_json.push(format!(
            "{{\"bits\":{bits},\"p\":{},\"beta\":0.25,\"x_bound\":{x_bound},\"m\":2,\"t_shift\":1,\"dim\":5,\"trials\":{planted_trials},\"recovered\":{recovered},\"recovery_rate\":{:.6},\"hg_norm_pass\":{hg_ok},\"hg_norm_rate\":{:.6},\"false_roots\":{false_roots},\"mean_wall_ns\":{:.2},\"mean_lll_ops\":{:.2}}}",
            curve.p,
            recovered as f64 / planted_trials as f64,
            hg_ok as f64 / planted_trials as f64,
            mean_u64(&wall_ns),
            mean_u64(&lll_ops_v)
        ));
    }

    // Part I-b: Beta sweep
    let mut sweep_json = Vec::new();
    let mut rng_sweep = Rng::new(2026122217);
    for &bits in &prime_bits {
        let curve = curve_for_bits(bits);
        let g = curve.find_generator();
        for &(m, t_shift) in &configs {
            let dim = (m as usize) * 2 + (t_shift as usize);
            for &beta in &betas {
                let x_bound = (curve.p as f64).powf(beta).floor() as i64;
                let mut recovered = 0usize;
                let mut hg_ok = 0usize;
                let mut false_roots = 0usize;
                let mut wall_ns = Vec::with_capacity(sweep_trials);
                let mut lll_ops_v = Vec::with_capacity(sweep_trials);
                for _ in 0..sweep_trials {
                    let mut ops = OpCounter::default();
                    let (a1, a0, t0) =
                        planted_instance(&curve, g, x_bound, &mut rng_sweep, &mut ops);
                    let t_start = Instant::now();
                    let res = howgrave_graham_solve_quad(&curve, a1, a0, x_bound, m, t_shift);
                    wall_ns.push(t_start.elapsed().as_nanos() as u64);
                    lll_ops_v.push(res.lll_ops);
                    if res.hg_norm_satisfied {
                        hg_ok += 1;
                    }
                    if res.roots.contains(&t0) {
                        recovered += 1;
                    }
                    for &rt in &res.roots {
                        if curve.eval_monic_quad(a1, a0, rt) != 0 {
                            false_roots += 1;
                        }
                    }
                }
                eprintln!(
                    "[sweep] bits={bits} m={m} t={t_shift} beta={beta:.2} X={x_bound} rec={recovered}/{sweep_trials} hg_ok={hg_ok}/{sweep_trials} mean_ns={:.0}",
                    mean_u64(&wall_ns)
                );
                sweep_json.push(format!(
                    "{{\"bits\":{bits},\"p\":{},\"m\":{m},\"t_shift\":{t_shift},\"dim\":{dim},\"beta\":{beta:.2},\"x_bound\":{x_bound},\"trials\":{sweep_trials},\"recovered\":{recovered},\"recovery_rate\":{:.6},\"hg_norm_pass\":{hg_ok},\"hg_norm_rate\":{:.6},\"false_roots\":{false_roots},\"mean_wall_ns\":{:.2},\"mean_lll_ops\":{:.2}}}",
                    curve.p,
                    recovered as f64 / sweep_trials as f64,
                    hg_ok as f64 / sweep_trials as f64,
                    mean_u64(&wall_ns),
                    mean_u64(&lll_ops_v)
                ));
            }
        }
    }

    // Part II: End-to-end blind ECDLP solve comparison (Stream A and Stream A')
    let streams: [(&str, u64); 2] = [("A", 2026122201), ("A_prime", 2026122299)];
    let mut ecdlp_json = Vec::new();
    let mut all_verified = true;

    for &(stream_name, stream_seed) in &streams {
        for &bits in &prime_bits {
            let curve = curve_for_bits(bits);
            let g = curve.find_generator();
            let mut rng = Rng::new(stream_seed ^ (bits as u64 * 0x9e37));
            let x_bound = (curve.p as f64).powf(ap_beta).floor() as i64;
            let x0 = 1 + rng.range(curve.p - 1);
            let d = 1 + rng.range(curve.p - 1);
            let fb = ApFactorBase::build(&curve, g, x0, d, x_bound);

            let mut hg_stats = Vec::with_capacity(solves_per_stream);
            let mut direct_stats = Vec::with_capacity(solves_per_stream);
            let mut rho_stats = Vec::with_capacity(solves_per_stream);
            let mut ops_tmp = OpCounter::default();

            for idx in 0..solves_per_stream {
                let secret = 1 + rng.range(curve.order - 1);
                let q = curve.scalar_mul(g, secret, &mut ops_tmp);
                let sseed = stream_seed ^ ((bits as u64) << 16) ^ (idx as u64 + 1);

                // For p=20 bits, cap coppersmith_hg_s3 wall budget? No, at beta=0.35, X ~ 127,
                // p/X ~ 8256 expected steps; wait! Check how long 8256 LLL calls takes!
                // Let's measure first with 16 solves on 16/18 bits; on 20 bits we'll see exact timing.
                let st_hg = solve_coppersmith_hg_s3(&curve, g, q, &fb, 2, 1, sseed);
                let st_dir = solve_s3_direct_lookup(&curve, g, q, &fb, sseed);
                let st_rho = solve_cyclefree_pollard_rho(&curve, g, q, sseed);

                all_verified &= st_hg.verified && st_dir.verified && st_rho.verified;
                hg_stats.push(st_hg);
                direct_stats.push(st_dir);
                rho_stats.push(st_rho);
            }

            eprintln!(
                "[ecdlp] stream={stream_name} bits={bits} fb_size={} fb_setup_ops30={} hg_cold_ops={:.0} dir_cold_ops={:.0} rho_cold_ops={:.0}",
                fb.entries.len(),
                fb.setup_ops30,
                mean_u64(&hg_stats.iter().map(|s| s.cold_ops30).collect::<Vec<_>>()),
                mean_u64(&direct_stats.iter().map(|s| s.cold_ops30).collect::<Vec<_>>()),
                mean_u64(&rho_stats.iter().map(|s| s.cold_ops30).collect::<Vec<_>>()),
            );

            ecdlp_json.push(format!(
                "{{\"stream\":\"{stream_name}\",\"bits\":{bits},\"p\":{},\"order\":{},\"ap_beta\":{ap_beta:.2},\"x_bound\":{x_bound},\"fb_size\":{},\"fb_setup_ops30\":{},\"fb_setup_ns\":{},\"coppersmith_hg_s3\":{},\"s3_direct_lookup\":{},\"cyclefree_pollard_rho\":{}}}",
                curve.p,
                curve.order,
                fb.entries.len(),
                fb.setup_ops30,
                fb.setup_ns,
                summarize_arm(&hg_stats),
                summarize_arm(&direct_stats),
                summarize_arm(&rho_stats)
            ));
        }
    }

    let json = format!(
        "{{\n  \"study_id\": \"COPPERSMITH-SEMAEV-AP-20261222\",\n  \"all_blind_solves_verified\": {all_verified},\n  \"planted_control\": [\n    {}\n  ],\n  \"beta_sweep\": [\n    {}\n  ],\n  \"ecdlp_bench\": [\n    {}\n  ]\n}}\n",
        planted_json.join(",\n    "),
        sweep_json.join(",\n    "),
        ecdlp_json.join(",\n    ")
    );

    if let Some(parent) = std::path::Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, json).expect("write results json");
    eprintln!("Wrote {out_path} (all_verified={all_verified})");
}
