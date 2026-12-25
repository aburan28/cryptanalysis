#![forbid(unsafe_code)]

mod bsgs;
mod ec;
mod ic;
mod rho;

use std::env;
use std::fs;
use std::time::Instant;

use bsgs::solve_bsgs;
use ec::{frozen_curves, peak_rss_kb, Curve, Point, SplitMix64};
use ic::{fb_size_for_m5_wide, solve_m5_ic, SearchArm};
use rho::solve_cyclefree_dp_rho;

const STREAM_A_TARGETS: usize = 8;
const STREAM_A_PRIME_TARGETS: usize = 4;
const RHO_BATCH_W: usize = 16;

const DOM_STREAM_A_TARGETS: u64 = 0x1212_3434_5656_7878;
const DOM_STREAM_A_PRIME_TARGETS: u64 = 0x9A9A_BCBC_DEF0_1234;
const DOM_IC_STREAM_A: u64 = 0x5656_7878_9A9A_BCBC;
const DOM_IC_STREAM_A_PRIME: u64 = 0x5B5B_6C6C_7D7D_8E8E;
const DOM_RHO_STREAM_A: u64 = 0xABAB_CDCD_1234_5678;
const DOM_RHO_STREAM_A_PRIME: u64 = 0xA1A1_B2B2_C3C3_D4D4;

#[derive(Clone, Debug)]
struct SolveRow {
    stream: &'static str,
    curve_id: &'static str,
    p: u64,
    r: u64,
    bits: u32,
    arm: &'static str,
    target_idx: usize,
    verified: bool,
    fb_b: usize,
    table_left_entries: usize,
    table_right_entries: usize,
    lp_cache_bytes: usize,
    table_bytes_est: usize,
    peak_rss_kb: u64,
    tb_ns: u64,
    search_ns: u64,
    la_ns: u64,
    total_ns: u64,
    tb_ops30: u64,
    search_ops30: u64,
    la_ops30: u64,
    total_ops30: u64,
    trials_or_steps: u64,
    table_hits: u64,
    miss_hits: u64,
    total_rels: u64,
}

impl SolveRow {
    fn to_json(&self) -> String {
        format!(
            concat!(
                "{{\"stream\":\"{}\",\"curve_id\":\"{}\",\"p\":{},\"r\":{},\"bits\":{},",
                "\"arm\":\"{}\",\"target_idx\":{},\"verified\":{},\"fb_b\":{},",
                "\"table_left_entries\":{},\"table_right_entries\":{},",
                "\"lp_cache_bytes\":{},\"table_bytes_est\":{},\"peak_rss_kb\":{},",
                "\"tb_ns\":{},\"search_ns\":{},\"la_ns\":{},\"total_ns\":{},",
                "\"tb_ops30\":{},\"search_ops30\":{},\"la_ops30\":{},\"total_ops30\":{},",
                "\"trials_or_steps\":{},\"table_hits\":{},\"miss_hits\":{},\"total_rels\":{}}}"
            ),
            self.stream,
            self.curve_id,
            self.p,
            self.r,
            self.bits,
            self.arm,
            self.target_idx,
            self.verified,
            self.fb_b,
            self.table_left_entries,
            self.table_right_entries,
            self.lp_cache_bytes,
            self.table_bytes_est,
            self.peak_rss_kb,
            self.tb_ns,
            self.search_ns,
            self.la_ns,
            self.total_ns,
            self.tb_ops30,
            self.search_ops30,
            self.la_ops30,
            self.total_ops30,
            self.trials_or_steps,
            self.table_hits,
            self.miss_hits,
            self.total_rels,
        )
    }
}

fn curve_bits(p: u64) -> u32 {
    match p {
        1_048_583 => 20,
        4_194_319 => 22,
        16_777_259 => 24,
        67_108_879 => 26,
        268_435_459 => 28,
        _ => 64 - p.leading_zeros(),
    }
}

fn derive_targets(curve: &Curve, domain: u64, count: usize) -> Vec<(u64, Point)> {
    let mut rng = SplitMix64::new(domain ^ curve.p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let secret = rng.next_range(curve.r - 3) + 2;
        let q = curve.scalar_mul_raw(secret, curve.g);
        assert!(q != Point::Infinity, "target point hit infinity");
        out.push((secret, q));
    }
    out
}

fn verify_scalar(curve: &Curve, q: Point, cand: Option<u64>) -> bool {
    match cand {
        Some(x) => curve.scalar_mul_raw(x, curve.g) == q,
        None => false,
    }
}

fn run_stream(
    stream_name: &'static str,
    curves: &[Curve],
    dom_targets: u64,
    dom_ic: u64,
    dom_rho: u64,
    n_targets: usize,
    rows: &mut Vec<SolveRow>,
) {
    let arms = [
        SearchArm::FusedOaBatch,
        SearchArm::FusedOaBatch2Core16k,
        SearchArm::FusedOaBatch2Core64k,
        SearchArm::FusedOaBatch2Core256k,
    ];
    for curve in curves {
        let bits = curve_bits(curve.p);
        let fb_b = fb_size_for_m5_wide(curve.p);
        let targets = derive_targets(curve, dom_targets, n_targets);

        for (t_idx, &(_secret, q)) in targets.iter().enumerate() {
            for (a_idx, &arm) in arms.iter().enumerate() {
                let seed = dom_ic
                    ^ curve.p.wrapping_mul(0x517C_C1B7_2722_0A95)
                    ^ ((t_idx as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15))
                    ^ ((a_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9));
                let res = solve_m5_ic(curve, q, seed, arm);
                let verified = verify_scalar(curve, q, res.recovered_x);
                assert!(
                    verified,
                    "verification failed: {} {} {} target {}",
                    stream_name,
                    curve.id,
                    arm.name(),
                    t_idx
                );
                let total_ns = res.tb_wall_ns + res.sr_wall_ns + res.la_wall_ns;
                let tb_ops30 = res.tb_counters.total_ops(30);
                let search_ops30 = res.sr_counters.total_ops(30);
                let la_ops30 = res.la_counters.total_ops(30);
                rows.push(SolveRow {
                    stream: stream_name,
                    curve_id: curve.id,
                    p: curve.p,
                    r: curve.r,
                    bits,
                    arm: arm.name(),
                    target_idx: t_idx,
                    verified,
                    fb_b,
                    table_left_entries: res.table_left_entries,
                    table_right_entries: res.table_right_entries,
                    lp_cache_bytes: res.lp_cache_bytes,
                    table_bytes_est: res.table_bytes_est,
                    peak_rss_kb: res.peak_rss_kb,
                    tb_ns: res.tb_wall_ns,
                    search_ns: res.sr_wall_ns,
                    la_ns: res.la_wall_ns,
                    total_ns,
                    tb_ops30,
                    search_ops30,
                    la_ops30,
                    total_ops30: tb_ops30 + search_ops30 + la_ops30,
                    trials_or_steps: res.trials,
                    table_hits: res.table_hits,
                    miss_hits: res.miss_hits,
                    total_rels: res.table_hits + res.miss_hits,
                });
            }

            let bsgs_res = solve_bsgs(curve, q);
            let verified_bsgs = verify_scalar(curve, q, bsgs_res.recovered_x);
            assert!(
                verified_bsgs,
                "verification failed: {} {} bsgs target {}",
                stream_name, curve.id, t_idx
            );
            let tb_ops30 = bsgs_res.tb_counters.total_ops(30);
            let sr_ops30 = bsgs_res.sr_counters.total_ops(30);
            rows.push(SolveRow {
                stream: stream_name,
                curve_id: curve.id,
                p: curve.p,
                r: curve.r,
                bits,
                arm: "bsgs",
                target_idx: t_idx,
                verified: verified_bsgs,
                fb_b: 0,
                table_left_entries: bsgs_res.baby_steps as usize,
                table_right_entries: 0,
                lp_cache_bytes: 0,
                table_bytes_est: bsgs_res.table_bytes_est,
                peak_rss_kb: bsgs_res.peak_rss_kb,
                tb_ns: bsgs_res.tb_wall_ns,
                search_ns: bsgs_res.sr_wall_ns,
                la_ns: 0,
                total_ns: bsgs_res.tb_wall_ns + bsgs_res.sr_wall_ns,
                tb_ops30,
                search_ops30: sr_ops30,
                la_ops30: 0,
                total_ops30: tb_ops30 + sr_ops30,
                trials_or_steps: bsgs_res.baby_steps + bsgs_res.giant_steps,
                table_hits: 0,
                miss_hits: 0,
                total_rels: 0,
            });

            let rho_seed = dom_rho
                ^ curve.p.wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ ((t_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9));
            let t0 = Instant::now();
            let res = solve_cyclefree_dp_rho(curve, q, RHO_BATCH_W, rho_seed);
            let wall_ns = t0.elapsed().as_nanos() as u64;
            let verified = verify_scalar(curve, q, res.recovered_x);
            assert!(
                verified,
                "verification failed: {} {} rho target {}",
                stream_name, curve.id, t_idx
            );
            let ops30 = res.counters.total_ops(30);
            rows.push(SolveRow {
                stream: stream_name,
                curve_id: curve.id,
                p: curve.p,
                r: curve.r,
                bits,
                arm: "cyclefree_pollard_rho",
                target_idx: t_idx,
                verified,
                fb_b: 0,
                table_left_entries: 0,
                table_right_entries: 0,
                lp_cache_bytes: 0,
                table_bytes_est: 0,
                peak_rss_kb: peak_rss_kb(),
                tb_ns: 0,
                search_ns: wall_ns,
                la_ns: 0,
                total_ns: wall_ns,
                tb_ops30: 0,
                search_ops30: ops30,
                la_ops30: 0,
                total_ops30: ops30,
                trials_or_steps: res.steps,
                table_hits: 0,
                miss_hits: 0,
                total_rels: 0,
            });
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(args[i + 1].clone());
            i += 2;
        } else {
            panic!("unknown argument: {}", args[i]);
        }
    }

    let curves = frozen_curves();
    assert_eq!(curves.len(), 5, "expected 5 curves at p in {{20,22,24,26,28}}");
    for c in &curves {
        c.validate();
    }

    let t_start = Instant::now();
    let mut rows = Vec::new();
    run_stream(
        "A",
        &curves,
        DOM_STREAM_A_TARGETS,
        DOM_IC_STREAM_A,
        DOM_RHO_STREAM_A,
        STREAM_A_TARGETS,
        &mut rows,
    );
    run_stream(
        "A_prime",
        &curves,
        DOM_STREAM_A_PRIME_TARGETS,
        DOM_IC_STREAM_A_PRIME,
        DOM_RHO_STREAM_A_PRIME,
        STREAM_A_PRIME_TARGETS,
        &mut rows,
    );
    let elapsed_s = t_start.elapsed().as_secs_f64();
    let verified_count = rows.iter().filter(|r| r.verified).count();
    let total_count = rows.len();
    let peak_rss = peak_rss_kb();

    let mut json = String::with_capacity(rows.len() * 340 + 256);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"M5-MISS-COLLISION-AUDIT-20261222\",\n");
    json.push_str(&format!("  \"elapsed_s\": {elapsed_s:.6},\n"));
    json.push_str(&format!("  \"total_solves\": {total_count},\n"));
    json.push_str(&format!("  \"verified_solves\": {verified_count},\n"));
    json.push_str(&format!("  \"peak_rss_kb\": {peak_rss},\n"));
    json.push_str("  \"rows\": [\n");
    for (idx, row) in rows.iter().enumerate() {
        json.push_str("    ");
        json.push_str(&row.to_json());
        if idx + 1 < rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ]\n}\n");

    if let Some(path) = out_path {
        if let Some(parent) = std::path::Path::new(&path).parent() {
            fs::create_dir_all(parent).expect("create output dir");
        }
        fs::write(&path, &json).expect("write output json");
        eprintln!(
            "Wrote {total_count} solves ({verified_count}/{total_count} verified) to {path} in {elapsed_s:.3}s (peak RSS {peak_rss} KiB)"
        );
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curves_validate_ordinary_prime_order() {
        let curves = frozen_curves();
        assert_eq!(curves.len(), 5);
        for c in &curves {
            c.validate();
        }
    }

    #[test]
    fn all_arms_solve_and_verify_p20() {
        let curve = frozen_curves().into_iter().next().unwrap();
        let targets = derive_targets(&curve, DOM_STREAM_A_TARGETS, 1);
        let (_secret, q) = targets[0];
        for arm in [
            SearchArm::FusedOaBatch,
            SearchArm::FusedOaBatch2Core16k,
            SearchArm::FusedOaBatch2Core64k,
            SearchArm::FusedOaBatch2Core256k,
        ] {
            let res = solve_m5_ic(&curve, q, DOM_IC_STREAM_A, arm);
            assert!(
                verify_scalar(&curve, q, res.recovered_x),
                "{} failed",
                arm.name()
            );
            assert!(res.table_hits + res.miss_hits > 0);
        }
        let bsgs_res = solve_bsgs(&curve, q);
        assert!(verify_scalar(&curve, q, bsgs_res.recovered_x));
        let rho_res = solve_cyclefree_dp_rho(&curve, q, RHO_BATCH_W, DOM_RHO_STREAM_A);
        assert!(verify_scalar(&curve, q, rho_res.recovered_x));
    }
}
