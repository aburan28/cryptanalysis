#![forbid(unsafe_code)]

use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use hnp_nonce_leak_ctrl::{
    cyclefree_pollard_rho, generate_hnp_instance, solve_hnp_lll, Curve, SplitMix64,
};

struct StreamSpec {
    name: &'static str,
    seed_toy32: u64,
    seed_toy48: u64,
    rho_seed_toy32: u64,
    rho_seed_toy48: u64,
}

const STREAMS: [StreamSpec; 2] = [
    StreamSpec {
        name: "A",
        seed_toy32: 2_026_122_200_320_001,
        seed_toy48: 2_026_122_200_480_001,
        rho_seed_toy32: 2_026_122_200_329_001,
        rho_seed_toy48: 2_026_122_200_489_001,
    },
    StreamSpec {
        name: "A_prime",
        seed_toy32: 2_026_122_200_320_002,
        seed_toy48: 2_026_122_200_480_002,
        rho_seed_toy32: 2_026_122_200_329_002,
        rho_seed_toy48: 2_026_122_200_489_002,
    },
];

const SCHEDULE_32: [(u32, usize); 7] = [
    (0, 12),
    (1, 24),
    (2, 20),
    (3, 14),
    (4, 12),
    (6, 10),
    (8, 8),
];

const SCHEDULE_48: [(u32, usize); 7] = [
    (0, 12),
    (1, 24),
    (2, 24),
    (3, 20),
    (4, 16),
    (6, 12),
    (8, 10),
];

fn median_u64(vals: &mut [u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    vals.sort_unstable();
    let mid = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[mid]
    } else {
        (vals[mid - 1] + vals[mid]) / 2
    }
}

fn run_curve_hnp(
    curve: &Curve,
    schedule: &[(u32, usize)],
    trials: usize,
    stream_name: &str,
    seed: u64,
) -> (Vec<String>, bool, bool) {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::new();
    let mut null_ok = true;
    let mut pos_ok = true;

    for &(leak_bits, d_sig) in schedule {
        let mut recovered = 0usize;
        let mut verified = 0usize;
        let mut canonical = 0usize;
        let mut overflows = 0usize;
        let mut total_ns: u128 = 0;
        let mut total_iters: u128 = 0;
        let mut total_swaps: u128 = 0;
        let mut ns_samples = Vec::with_capacity(trials);

        for _ in 0..trials {
            let inst = generate_hnp_instance(curve, leak_bits, d_sig, &mut rng);
            let res = solve_hnp_lll(curve, &inst);
            if res.overflowed {
                overflows += 1;
            }
            if res.recovered.is_some() {
                recovered += 1;
                if res.exact_verified && res.recovered == Some(inst.d_secret) {
                    verified += 1;
                }
                if res.canonical_row {
                    canonical += 1;
                }
            }
            total_ns += res.elapsed_ns as u128;
            total_iters += res.lll_iters as u128;
            total_swaps += res.swaps as u128;
            ns_samples.push(res.elapsed_ns);
        }

        let rate = (recovered as f64) / (trials as f64);
        let mean_ns = (total_ns as f64) / (trials as f64);
        let med_ns = median_u64(&mut ns_samples);
        let mean_iters = (total_iters as f64) / (trials as f64);
        let mean_swaps = (total_swaps as f64) / (trials as f64);

        if leak_bits == 0 && recovered > 0 {
            null_ok = false;
        }
        if (leak_bits == 6 || leak_bits == 8) && rate < 0.90 {
            pos_ok = false;
        }

        rows.push(format!(
            "    {{\"stream\": \"{stream_name}\", \"curve\": \"{}\", \"bits\": {}, \"leak_bits\": {leak_bits}, \"d_sig\": {d_sig}, \"trials\": {trials}, \"recovered\": {recovered}, \"exact_verified\": {verified}, \"canonical_row\": {canonical}, \"overflows\": {overflows}, \"recovery_rate\": {rate:.6}, \"mean_ns\": {mean_ns:.1}, \"median_ns\": {med_ns}, \"mean_lll_iters\": {mean_iters:.2}, \"mean_swaps\": {mean_swaps:.2}}}",
            curve.name, curve.bits
        ));
    }

    (rows, null_ok, pos_ok)
}

fn run_curve_rho(
    curve: &Curve,
    trials: usize,
    stream_name: &str,
    seed: u64,
) -> String {
    let mut rng = SplitMix64::new(seed);
    let mut recovered = 0usize;
    let mut verified = 0usize;
    let mut total_ns: u128 = 0;
    let mut total_ops: u128 = 0;

    for t in 0..trials {
        let d = rng.next_nonzero(curve.n);
        let q = curve.mul(d, curve.g);
        let res = cyclefree_pollard_rho(curve, q, seed.wrapping_add(t as u64 + 1));
        if res.recovered == Some(d) {
            recovered += 1;
        }
        if res.exact_verified {
            verified += 1;
        }
        total_ns += res.elapsed_ns as u128;
        total_ops += res.group_ops as u128;
    }

    let mean_ns = (total_ns as f64) / (trials as f64);
    let mean_ops = (total_ops as f64) / (trials as f64);
    format!(
        "    {{\"stream\": \"{stream_name}\", \"curve\": \"{}\", \"bits\": {}, \"trials\": {trials}, \"recovered\": {recovered}, \"exact_verified\": {verified}, \"mean_ns\": {mean_ns:.1}, \"mean_group_ops\": {mean_ops:.1}}}",
        curve.name, curve.bits
    )
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let c32 = Curve::toy32();
    let c48 = Curve::toy48();

    let mut hnp_rows = Vec::new();
    let mut rho_rows = Vec::new();
    let mut all_null_ok = true;
    let mut all_pos_ok = true;

    for st in &STREAMS {
        let (r32, n32, p32) = run_curve_hnp(&c32, &SCHEDULE_32, 40, st.name, st.seed_toy32);
        let (r48, n48, p48) = run_curve_hnp(&c48, &SCHEDULE_48, 40, st.name, st.seed_toy48);
        hnp_rows.extend(r32);
        hnp_rows.extend(r48);
        all_null_ok &= n32 && n48;
        all_pos_ok &= p32 && p48;

        rho_rows.push(run_curve_rho(&c32, 8, st.name, st.rho_seed_toy32));
        rho_rows.push(run_curve_rho(&c48, 1, st.name, st.rho_seed_toy48));
    }

    let total_wall_s = t0.elapsed().as_secs_f64();
    let falsifier_fired = !all_null_ok || !all_pos_ok;
    let verdict = if falsifier_fired {
        "FALSIFIER_FIRED"
    } else {
        "PASS"
    };

    let json = format!(
        "{{\n  \"study_id\": \"HNP-NONCE-LEAK-CONTROL-20261222\",\n  \"total_wall_s\": {total_wall_s:.4},\n  \"null_control_zero_recovery\": {all_null_ok},\n  \"biased_l6_l8_ge_90pct\": {all_pos_ok},\n  \"falsifier_fired\": {falsifier_fired},\n  \"verdict\": \"{verdict}\",\n  \"hnp_cells\": [\n{}\n  ],\n  \"rho_baselines\": [\n{}\n  ]\n}}\n",
        hnp_rows.join(",\n"),
        rho_rows.join(",\n")
    );

    if let Some(p) = out_path {
        if let Some(parent) = p.parent() {
            fs::create_dir_all(parent).expect("create results dir");
        }
        fs::write(&p, &json).expect("write json");
    } else {
        print!("{json}");
    }
}
