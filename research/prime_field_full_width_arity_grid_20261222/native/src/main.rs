#![forbid(unsafe_code)]

mod ec;
mod ic;
mod rho;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use ec::{frozen_curves, Curve, SplitMix64};
use ic::{fb_size_for, solve_ic, IcMode};
use rho::solve_cyclefree_dp_rho;

const MASTER_SEED: u64 = 0x2026_1222_F011_A217;
const DOMAIN_TARGETS_A: u64 = 0x1111_2222_3333_4444;
const DOMAIN_TARGETS_AP: u64 = 0xA9A9_B8B8_C7C7_D6D6;
const DOMAIN_IC_A: u64 = 0x5555_6666_7777_8888;
const DOMAIN_IC_AP: u64 = 0x5A5A_6B6B_7C7C_8D8D;
const DOMAIN_RHO_A: u64 = 0x9999_AAAA_BBBB_CCCC;
const DOMAIN_RHO_AP: u64 = 0x9F9F_A0A0_B1B1_C2C2;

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
    table_left: usize,
    table_right: usize,
    rel_ops10: u64,
    rel_ops30: u64,
    la_ops10: u64,
    la_ops30: u64,
    total_ops10: u64,
    total_ops30: u64,
    rel_wall_ns: u64,
    la_wall_ns: u64,
    total_wall_ns: u64,
}

struct StreamCfg {
    name: &'static str,
    target_domain: u64,
    ic_domain: u64,
    rho_domain: u64,
    n_targets: usize,
    widths: &'static [&'static str],
}

fn run_stream(curves: &[Curve], cfg: &StreamCfg, rows: &mut Vec<Row>) {
    let stream_name = cfg.name;
    let target_domain = cfg.target_domain;
    let ic_domain = cfg.ic_domain;
    let rho_domain = cfg.rho_domain;
    let n_targets = cfg.n_targets;
    let widths = cfg.widths;
    let arities = [2usize, 3, 4, 5];
    for (c_idx, curve) in curves.iter().enumerate() {
        curve.validate();
        let secrets = generate_targets(curve, target_domain, c_idx, n_targets);
        let bits_r = 64 - curve.r.leading_zeros();

        // Cycle-free DP Pollard rho baseline
        for (t_idx, &x_secret) in secrets.iter().enumerate() {
            let q = curve.scalar_mul_raw(x_secret, curve.g);
            let seed = derive_seed(rho_domain, c_idx, t_idx, 0);
            let t0 = Instant::now();
            let out = solve_cyclefree_dp_rho(curve, q, RHO_BATCH_W, seed);
            let wall_ns = t0.elapsed().as_nanos() as u64;
            let verified = matches!(out.recovered_x, Some(x) if curve.scalar_mul_raw(x, curve.g) == q);
            assert!(
                verified,
                "rho failed stream={stream_name} curve={} t={t_idx} got={:?} exp={x_secret}",
                curve.id, out.recovered_x
            );
            let ops10 = out.counters.total_ops(10);
            let ops30 = out.counters.total_ops(30);
            rows.push(Row {
                stream: stream_name,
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
                table_left: 0,
                table_right: 0,
                rel_ops10: ops10,
                rel_ops30: ops30,
                la_ops10: 0,
                la_ops30: 0,
                total_ops10: ops10,
                total_ops30: ops30,
                rel_wall_ns: wall_ns,
                la_wall_ns: 0,
                total_wall_ns: wall_ns,
            });
        }

        // IC arity-width grid
        for &m in &arities {
            for &width in widths {
                let fb_b = fb_size_for(curve.p, m, width);
                for &(solver_name, mode) in &[
                    ("ic_plain_mitm", IcMode::PlainMitm),
                    ("ic_2core_lp1", IcMode::TwoCoreLp1),
                ] {
                    for (t_idx, &x_secret) in secrets.iter().enumerate() {
                        let q = curve.scalar_mul_raw(x_secret, curve.g);
                        let seed = derive_seed(ic_domain, c_idx, t_idx, (m as u64) * 100 + fb_b as u64);
                        let t0 = Instant::now();
                        let out = solve_ic(curve, q, m, fb_b, LP1_MULT, seed, mode);
                        let total_wall_ns = t0.elapsed().as_nanos() as u64;
                        let verified = matches!(
                            out.recovered_x,
                            Some(x) if curve.scalar_mul_raw(x, curve.g) == q
                        );
                        assert!(
                            verified,
                            "ic failed stream={stream_name} curve={} solver={solver_name} m={m} width={width} B={fb_b} t={t_idx} got={:?} exp={x_secret} trials={} full={} merges={}",
                            curve.id, out.recovered_x, out.trials, out.full_relations, out.lp1_merges
                        );
                        let rel_ops10 = out.rel_counters.total_ops(10);
                        let rel_ops30 = out.rel_counters.total_ops(30);
                        let la_ops10 = out.la_counters.total_ops(10);
                        let la_ops30 = out.la_counters.total_ops(30);
                        rows.push(Row {
                            stream: stream_name,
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
                            table_left: out.table_left_size,
                            table_right: out.table_right_size,
                            rel_ops10,
                            rel_ops30,
                            la_ops10,
                            la_ops30,
                            total_ops10: rel_ops10 + la_ops10,
                            total_ops30: rel_ops30 + la_ops30,
                            rel_wall_ns: out.rel_wall_ns,
                            la_wall_ns: out.la_wall_ns,
                            total_wall_ns,
                        });
                    }
                }
            }
        }
        eprintln!("done stream={stream_name} curve={}", curve.id);
    }
}

fn write_json(path: &Path, total_wall_s: f64, rows: &[Row]) {
    if let Some(parent) = parent_dir(path) {
        fs::create_dir_all(parent).expect("create results dir");
    }
    let mut s = String::with_capacity(rows.len() * 256);
    s.push_str("{\n");
    s.push_str("  \"experiment_id\": \"FULL-WIDTH-ARITY-GRID-20261222\",\n");
    s.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));
    s.push_str(&format!("  \"total_solves\": {},\n", rows.len()));
    let verified_count = rows.iter().filter(|r| r.verified).count();
    s.push_str(&format!("  \"verified_solves\": {},\n", verified_count));
    s.push_str("  \"rows\": [\n");
    for (i, r) in rows.iter().enumerate() {
        let comma = if i + 1 < rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"stream\":\"{}\",\"curve_id\":\"{}\",\"p\":{},\"r\":{},\"bits_r\":{},\"solver\":\"{}\",\"m\":{},\"width\":\"{}\",\"fb_b\":{},\"target_idx\":{},\"verified\":{},\"trials_or_steps\":{},\"full_relations\":{},\"lp1_partials\":{},\"lp1_merges\":{},\"table_left\":{},\"table_right\":{},\"rel_ops10\":{},\"rel_ops30\":{},\"la_ops10\":{},\"la_ops30\":{},\"total_ops10\":{},\"total_ops30\":{},\"rel_wall_ns\":{},\"la_wall_ns\":{},\"total_wall_ns\":{}}}{}\n",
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
            r.table_left,
            r.table_right,
            r.rel_ops10,
            r.rel_ops30,
            r.la_ops10,
            r.la_ops30,
            r.total_ops10,
            r.total_ops30,
            r.rel_wall_ns,
            r.la_wall_ns,
            r.total_wall_ns,
            comma
        ));
    }
    s.push_str("  ]\n}\n");
    fs::write(path, s).expect("write measurements json");
}

fn parent_dir(p: &Path) -> Option<&Path> {
    p.parent().filter(|x| !x.as_os_str().is_empty())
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
            widths: &["narrow", "balanced", "wide"],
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
            widths: &["balanced"],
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
    fn all_arities_and_rho_recover_exact_blind_log() {
        let curves = frozen_curves();
        let c = &curves[0]; // p4093
        let secret = 1234u64;
        let q = c.scalar_mul_raw(secret, c.g);

        let rho_out = solve_cyclefree_dp_rho(c, q, RHO_BATCH_W, 42);
        assert_eq!(rho_out.recovered_x, Some(secret));
        assert_eq!(c.scalar_mul_raw(rho_out.recovered_x.unwrap(), c.g), q);

        for m in [2usize, 3, 4, 5] {
            let b = fb_size_for(c.p, m, "balanced");
            for mode in [IcMode::PlainMitm, IcMode::TwoCoreLp1] {
                let out = solve_ic(c, q, m, b, LP1_MULT, 100 + m as u64, mode);
                assert!(
                    matches!(out.recovered_x, Some(x) if c.scalar_mul_raw(x, c.g) == q),
                    "failed m={m} mode={mode:?} got={:?}",
                    out.recovered_x
                );
            }
        }
        let _ = Point::Infinity;
    }
}
