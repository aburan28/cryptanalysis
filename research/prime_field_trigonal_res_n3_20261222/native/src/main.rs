#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;
use trigonal_res_n3_parity::{run_prime, PrimeSummary};

fn map_u64_to_json(m: &std::collections::BTreeMap<String, u64>) -> String {
    let mut parts = Vec::new();
    for (k, v) in m {
        parts.push(format!("\"{k}\": {v}"));
    }
    format!("{{{}}}", parts.join(", "))
}

fn map_usize_to_json(m: &std::collections::BTreeMap<String, usize>) -> String {
    let mut parts = Vec::new();
    for (k, v) in m {
        parts.push(format!("\"{k}\": {v}"));
    }
    format!("{{{}}}", parts.join(", "))
}

fn map_u32_u64_to_json(m: &std::collections::BTreeMap<u32, u64>) -> String {
    let mut parts = Vec::new();
    for (k, v) in m {
        parts.push(format!("\"{k}\": {v}"));
    }
    format!("{{{}}}", parts.join(", "))
}

fn summary_to_json(s: &PrimeSummary) -> String {
    let min_str = s
        .slice_t_e_min
        .map_or_else(|| "null".to_string(), |v| v.to_string());
    let max_str = s
        .slice_t_e_max
        .map_or_else(|| "null".to_string(), |v| v.to_string());
    format!(
        "    {{\n\
         \"q\": {},\n\
         \"primitive_root\": {},\n\
         \"exhaust_total_checked\": {},\n\
         \"exhaust_smooth_curves\": {},\n\
         \"exhaust_mod3_congruence_ok\": {},\n\
         \"exhaust_slice_a1_a2_zero\": {},\n\
         \"exhaust_slice_rate\": {:.12},\n\
         \"one_over_q2\": {:.12},\n\
         \"exhaust_slice_ratio_to_1_over_q2\": {:.6},\n\
         \"target_ordinary_nonsubfield_count\": {},\n\
         \"matched_distinct_traces\": {},\n\
         \"matched_coverage\": {:.6},\n\
         \"matched_curve_instances\": {},\n\
         \"matched_distinct_mod3\": [{}, {}, {}],\n\
         \"matched_curves_mod3\": [{}, {}, {}],\n\
         \"target_distinct_mod3\": [{}, {}, {}],\n\
         \"matched_aut_counts\": {},\n\
         \"matched_aut_distinct_traces\": {},\n\
         \"sample_curves_requested\": {},\n\
         \"sample_trials\": {},\n\
         \"sample_smooth_curves\": {},\n\
         \"sample_mod3_congruence_ok\": {},\n\
         \"sample_slice_a1_a2_zero\": {},\n\
         \"sample_slice_rate\": {:.12},\n\
         \"sample_slice_matched_curves\": {},\n\
         \"sample_matched_distinct_traces\": {},\n\
         \"sample_matched_curves_mod3\": [{}, {}, {}],\n\
         \"sample_subset_of_exhaustive\": {},\n\
         \"root_count_hist_on_slice\": {},\n\
         \"slice_t_e_min\": {},\n\
         \"slice_t_e_max\": {}\n\
         }}",
        s.q,
        s.primitive_root,
        s.exhaust_total_checked,
        s.exhaust_smooth_curves,
        s.exhaust_mod3_congruence_ok,
        s.exhaust_slice_a1_a2_zero,
        s.exhaust_slice_rate,
        s.one_over_q2,
        s.exhaust_slice_ratio_to_1_over_q2,
        s.target_ordinary_nonsubfield_count,
        s.matched_distinct_traces,
        s.matched_coverage,
        s.matched_curve_instances,
        s.matched_distinct_mod3[0],
        s.matched_distinct_mod3[1],
        s.matched_distinct_mod3[2],
        s.matched_curves_mod3[0],
        s.matched_curves_mod3[1],
        s.matched_curves_mod3[2],
        s.target_distinct_mod3[0],
        s.target_distinct_mod3[1],
        s.target_distinct_mod3[2],
        map_u64_to_json(&s.matched_aut_counts),
        map_usize_to_json(&s.matched_aut_distinct_traces),
        s.sample_curves_requested,
        s.sample_trials,
        s.sample_smooth_curves,
        s.sample_mod3_congruence_ok,
        s.sample_slice_a1_a2_zero,
        s.sample_slice_rate,
        s.sample_slice_matched_curves,
        s.sample_matched_distinct_traces,
        s.sample_matched_curves_mod3[0],
        s.sample_matched_curves_mod3[1],
        s.sample_matched_curves_mod3[2],
        s.sample_subset_of_exhaustive,
        map_u32_u64_to_json(&s.root_count_hist_on_slice),
        min_str,
        max_str
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut samples_per_prime = 200_000u64;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            "--samples" => {
                i += 1;
                samples_per_prime = args[i].parse().expect("valid --samples u64");
            }
            other => {
                panic!("unknown argument: {other}");
            }
        }
        i += 1;
    }

    let primes = [
        (7u32, 0x2026_1222_0000_0007u64),
        (13u32, 0x2026_1222_0000_000du64),
        (19u32, 0x2026_1222_0000_0013u64),
        (31u32, 0x2026_1222_0000_001fu64),
    ];

    let start = Instant::now();
    let mut results = Vec::new();
    for (q, seed) in primes {
        results.push(run_prime(q, samples_per_prime, seed));
    }
    let elapsed_ms = start.elapsed().as_millis();

    let all_cov_ge_10pct = results.iter().all(|r| r.matched_coverage >= 0.10);
    let all_mod3_populated_ge_13 = results
        .iter()
        .filter(|r| r.q >= 13)
        .all(|r| r.matched_distinct_mod3.iter().all(|&c| c > 0));
    let falsifier_triggered = all_cov_ge_10pct && all_mod3_populated_ge_13;

    let body: Vec<String> = results.iter().map(summary_to_json).collect();
    let json = format!(
        "{{\n  \"experiment_id\": \"TRIGONAL-RES-N3-PARITY-20261222\",\n  \"samples_per_prime\": {},\n  \"elapsed_ms\": {},\n  \"all_cov_ge_10pct\": {},\n  \"all_mod3_populated_ge_13\": {},\n  \"falsifier_triggered\": {},\n  \"primes\": [\n{}\n  ]\n}}\n",
        samples_per_prime,
        elapsed_ms,
        all_cov_ge_10pct,
        all_mod3_populated_ge_13,
        falsifier_triggered,
        body.join(",\n")
    );

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("write output json");
    } else {
        print!("{json}");
    }
}
