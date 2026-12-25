#![forbid(unsafe_code)]

mod ec;
mod ic;
mod rho;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use ec::{frozen_curves, peak_rss_kb, Curve, SplitMix64};
use ic::{fb_size_for, solve_ic, IcMode};
use rho::solve_cyclefree_dp_rho;

const MASTER_SEED: u64 = 0x2026_1222_5678_ABCD;
const DOMAIN_TARGETS_A: u64 = 0x2222_3333_4444_5555;
const DOMAIN_TARGETS_AP: u64 = 0xB8B8_C7C7_D6D6_E5E5;
const DOMAIN_IC_A: u64 = 0x6666_7777_8888_9999;
const DOMAIN_IC_AP: u64 = 0x6B6B_7C7C_8D8D_9E9E;
const DOMAIN_RHO_A: u64 = 0xAAAA_BBBB_CCCC_DDDD;
const DOMAIN_RHO_AP: u64 = 0xA0A0_B1B1_C2C2_D3D3;

const LP1_MULT: usize = 4;
const RHO_BATCH_W: usize = 16;
const STREAM_A_TARGETS: usize = 8;
const STREAM_AP_TARGETS: usize = 4;

fn derive_seed(domain: u64, curve_idx: usize, target_idx: usize, salt: u64) -> u64 {
    let mut rng = SplitMix64::new(
        MASTER_SEED
            ^ domain
            ^ ((curve_idx as u64).wrapping_mul(0x9E37_79B9))
            ^ ((target_idx as u64).wrapping_mul(0xBF58_476D))
            ^ salt,
    );
    rng.next_u64()
}

fn generate_targets(curve: &Curve, domain: u64, curve_idx: usize, count: usize) -> Vec<u64> {
    let mut rng = SplitMix64::new(derive_seed(domain, curve_idx, 0, 0));
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        out.push(rng.next_range(curve.r - 3) + 2);
    }
    out
}

#[derive(Clone, Debug)]
struct Row {
    stream: &'static str,
    curve_id: &'static str,
    p: u64,
    r: u64,
    bits_r: u32,
    solver: &'static str,
    m: usize,
    width: &'static str,
    fb_b: usize,
    target_idx: usize,
    verified: bool,
    trials_or_steps: u64,
    full_relations: u64,
    lp1_partials: u64,
    lp1_merges: u64,
    table_left_entries: usize,
    table_right_entries: usize,
    lp_table_entries: usize,
    table_bytes_est: usize,
    peak_rss_kb: u64,
    tb_ops10: u64,
    tb_ops30: u64,
    sr_ops10: u64,
    sr_ops30: u64,
    la_ops10: u64,
    la_ops30: u64,
    total_ops10: u64,
    total_ops30: u64,
    tb_wall_ns: u64,
    sr_wall_ns: u64,
    la_wall_ns: u64,
    total_wall_ns: u64,
}

struct StreamCfg {
    name: &'static str,
    target_domain: u64,
    ic_domain: u64,
    rho_domain: u64,
    n_targets: usize,
}

fn run_stream(curves: &[Curve], cfg: &StreamCfg, rows: &mut Vec<Row>) {
    let arities = [4usize, 5, 6];
    let widths = ["wide"];
    for (c_idx, curve) in curves.iter().enumerate() {
        curve.validate();
        let secrets = generate_targets(curve, cfg.target_domain, c_idx, cfg.n_targets);
        let bits_r = 64 - curve.r.leading_zeros();

        // Cycle-free DP Pollard rho baseline
        for (t_idx, &x_secret) in secrets.iter().enumerate() {
            let q = curve.scalar_mul_raw(x_secret, curve.g);
            let seed = derive_seed(cfg.rho_domain, c_idx, t_idx, 0);
            let t0 = Instant::now();
            let out = solve_cyclefree_dp_rho(curve, q, RHO_BATCH_W, seed);
            let wall_ns = t0.elapsed().as_nanos() as u64;
            let verified =
                matches!(out.recovered_x, Some(x) if curve.scalar_mul_raw(x, curve.g) == q);
            assert!(
                verified,
                "rho failed stream={} curve={} t={t_idx} got={:?} exp={x_secret}",
                cfg.name, curve.id, out.recovered_x
            );
            let ops10 = out.counters.total_ops(10);
            let ops30 = out.counters.total_ops(30);
            rows.push(Row {
                stream: cfg.name,
                curve_id: curve.id,
                p: curve.p,
                r: curve.r,
                bits_r,
                solver: "cyclefree_pollard_rho",
                m: 0,
                width: "rho",
                fb_b: 0,
                target_idx: t_idx,
                verified,
                trials_or_steps: out.steps,
                full_relations: 0,
                lp1_partials: 0,
                lp1_merges: 0,
                table_left_entries: 0,
                table_right_entries: 0,
                lp_table_entries: 0,
                table_bytes_est: 0,
                peak_rss_kb: peak_rss_kb(),
                tb_ops10: 0,
                tb_ops30: 0,
                sr_ops10: ops10,
                sr_ops30: ops30,
                la_ops10: 0,
                la_ops30: 0,
                total_ops10: ops10,
                total_ops30: ops30,
                tb_wall_ns: 0,
                sr_wall_ns: wall_ns,
                la_wall_ns: 0,
                total_wall_ns: wall_ns,
            });
        }

        // Wide IC arities m in {4, 5, 6}
        for &m in &arities {
            for &width in &widths {
                let fb_b = fb_size_for(curve.p, m, width);
                for &(solver_name, mode) in &[
                    ("ic_plain_mitm", IcMode::PlainMitm),
                    ("ic_2core_lp1", IcMode::TwoCoreLp1),
                ] {
                    for (t_idx, &x_secret) in secrets.iter().enumerate() {
                        let q = curve.scalar_mul_raw(x_secret, curve.g);
                        let seed =
                            derive_seed(cfg.ic_domain, c_idx, t_idx, (m as u64) * 100 + fb_b as u64);
                        let t0 = Instant::now();
                        let out = solve_ic(curve, q, m, fb_b, LP1_MULT, seed, mode);
                        let total_wall_ns = t0.elapsed().as_nanos() as u64;
                        let verified = matches!(
                            out.recovered_x,
                            Some(x) if curve.scalar_mul_raw(x, curve.g) == q
                        );
                        assert!(
                            verified,
                            "ic failed stream={} curve={} solver={solver_name} m={m} width={width} B={fb_b} t={t_idx} got={:?} exp={x_secret} trials={} full={} merges={}",
                            cfg.name, curve.id, out.recovered_x, out.trials, out.full_relations, out.lp1_merges
                        );
                        let tb_ops10 = out.tb_counters.total_ops(10);
                        let tb_ops30 = out.tb_counters.total_ops(30);
                        let sr_ops10 = out.sr_counters.total_ops(10);
                        let sr_ops30 = out.sr_counters.total_ops(30);
                        let la_ops10 = out.la_counters.total_ops(10);
                        let la_ops30 = out.la_counters.total_ops(30);
                        rows.push(Row {
                            stream: cfg.name,
                            curve_id: curve.id,
                            p: curve.p,
                            r: curve.r,
                            bits_r,
                            solver: solver_name,
                            m,
                            width,
                            fb_b,
                            target_idx: t_idx,
                            verified,
                            trials_or_steps: out.trials,
                            full_relations: out.full_relations,
                            lp1_partials: out.lp1_partials,
                            lp1_merges: out.lp1_merges,
                            table_left_entries: out.table_left_entries,
                            table_right_entries: out.table_right_entries,
                            lp_table_entries: out.lp_table_entries,
                            table_bytes_est: out.table_bytes_est,
                            peak_rss_kb: out.peak_rss_kb,
                            tb_ops10,
                            tb_ops30,
                            sr_ops10,
                            sr_ops30,
                            la_ops10,
                            la_ops30,
                            total_ops10: tb_ops10 + sr_ops10 + la_ops10,
                            total_ops30: tb_ops30 + sr_ops30 + la_ops30,
                            tb_wall_ns: out.tb_wall_ns,
                            sr_wall_ns: out.sr_wall_ns,
                            la_wall_ns: out.la_wall_ns,
                            total_wall_ns,
                        });
                    }
                }
            }
        }
        eprintln!(
            "done stream={} curve={} peak_rss_kb={}",
            cfg.name,
            curve.id,
            peak_rss_kb()
        );
    }
}

fn parent_dir(p: &Path) -> Option<&Path> {
    p.parent().filter(|x| !x.as_os_str().is_empty())
}

fn write_json(path: &Path, total_wall_s: f64, rows: &[Row]) {
    if let Some(parent) = parent_dir(path) {
        fs::create_dir_all(parent).expect("create results dir");
    }
    let mut s = String::with_capacity(rows.len() * 320);
    s.push_str("{\n");
    s.push_str("  \"experiment_id\": \"M5-M6-EXPONENT-TURNOVER-20261222\",\n");
    s.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));
    s.push_str(&format!("  \"total_solves\": {},\n", rows.len()));
    let verified_count = rows.iter().filter(|r| r.verified).count();
    s.push_str(&format!("  \"verified_solves\": {},\n", verified_count));
    s.push_str(&format!("  \"final_peak_rss_kb\": {},\n", peak_rss_kb()));
    s.push_str("  \"rows\": [\n");
    for (i, r) in rows.iter().enumerate() {
        let comma = if i + 1 < rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"stream\":\"{}\",\"curve_id\":\"{}\",\"p\":{},\"r\":{},\"bits_r\":{},\"solver\":\"{}\",\"m\":{},\"width\":\"{}\",\"fb_b\":{},\"target_idx\":{},\"verified\":{},\"trials_or_steps\":{},\"full_relations\":{},\"lp1_partials\":{},\"lp1_merges\":{},\"table_left_entries\":{},\"table_right_entries\":{},\"lp_table_entries\":{},\"table_bytes_est\":{},\"peak_rss_kb\":{},\"tb_ops10\":{},\"tb_ops30\":{},\"sr_ops10\":{},\"sr_ops30\":{},\"la_ops10\":{},\"la_ops30\":{},\"total_ops10\":{},\"total_ops30\":{},\"tb_wall_ns\":{},\"sr_wall_ns\":{},\"la_wall_ns\":{},\"total_wall_ns\":{}}}{}\n",
            r.stream,
            r.curve_id,
            r.p,
            r.r,
            r.bits_r,
            r.solver,
            r.m,
            r.width,
            r.fb_b,
            r.target_idx,
            if r.verified { "true" } else { "false" },
            r.trials_or_steps,
            r.full_relations,
            r.lp1_partials,
            r.lp1_merges,
            r.table_left_entries,
            r.table_right_entries,
            r.lp_table_entries,
            r.table_bytes_est,
            r.peak_rss_kb,
            r.tb_ops10,
            r.tb_ops30,
            r.sr_ops10,
            r.sr_ops30,
            r.la_ops10,
            r.la_ops30,
            r.total_ops10,
            r.total_ops30,
            r.tb_wall_ns,
            r.sr_wall_ns,
            r.la_wall_ns,
            r.total_wall_ns,
            comma
        ));
    }
    s.push_str("  ]\n}\n");
    fs::write(path, s).expect("write measurements json");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_path = args
        .get(1)
        .map(String::as_str)
        .unwrap_or("../results/measurements.json");

    let curves = frozen_curves();
    let mut rows = Vec::new();
    let t_all = Instant::now();

    run_stream(
        &curves,
        &StreamCfg {
            name: "A",
            target_domain: DOMAIN_TARGETS_A,
            ic_domain: DOMAIN_IC_A,
            rho_domain: DOMAIN_RHO_A,
            n_targets: STREAM_A_TARGETS,
        },
        &mut rows,
    );
    run_stream(
        &curves,
        &StreamCfg {
            name: "A_prime",
            target_domain: DOMAIN_TARGETS_AP,
            ic_domain: DOMAIN_IC_AP,
            rho_domain: DOMAIN_RHO_AP,
            n_targets: STREAM_AP_TARGETS,
        },
        &mut rows,
    );

    let total_wall_s = t_all.elapsed().as_secs_f64();
    write_json(Path::new(out_path), total_wall_s, &rows);
    eprintln!(
        "DONE: {} solves ({} verified) in {:.3}s -> {}",
        rows.len(),
        rows.iter().filter(|r| r.verified).count(),
        total_wall_s,
        out_path
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::Point;

    #[test]
    fn all_frozen_curves_are_ordinary_prime_order() {
        for c in frozen_curves() {
            c.validate();
        }
    }

    #[test]
    fn m4_m5_m6_and_rho_recover_exact_blind_log() {
        let curves = frozen_curves();
        let c = &curves[0]; // p65537
        let secret = 12345u64;
        let q = c.scalar_mul_raw(secret, c.g);

        let rho_out = solve_cyclefree_dp_rho(c, q, RHO_BATCH_W, 42);
        assert_eq!(rho_out.recovered_x, Some(secret));
        assert_eq!(c.scalar_mul_raw(rho_out.recovered_x.unwrap(), c.g), q);

        for m in [4usize, 5, 6] {
            let b = fb_size_for(c.p, m, "wide");
            for mode in [IcMode::PlainMitm, IcMode::TwoCoreLp1] {
                let out = solve_ic(c, q, m, b, LP1_MULT, 100 + m as u64, mode);
                assert!(
                    matches!(out.recovered_x, Some(x) if c.scalar_mul_raw(x, c.g) == q),
                    "failed m={m} mode={mode:?} got={:?}",
                    out.recovered_x
                );
                assert!(out.table_left_entries > 0);
                assert!(out.tb_counters.total_ops(30) > 0);
            }
        }
        let _ = Point::Infinity;
    }
}
