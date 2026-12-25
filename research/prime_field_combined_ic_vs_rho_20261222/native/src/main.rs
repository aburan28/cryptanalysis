#![forbid(unsafe_code)]

mod ec;
mod ic;
mod rho;

use std::env;
use std::fs;
use std::time::Instant;

use ec::{frozen_curves, Curve, SplitMix64};
use ic::{solve_ic_m2, FactorPools};
use rho::{solve_best_of_2_shared_pm, solve_plain_dp};

const MASTER_SEED: u64 = 0x2026_1222_C04B_17ED;
const DOMAIN_TARGETS: u64 = 0x1111_2222_3333_4444;
const DOMAIN_IC_STREAM: u64 = 0x5555_6666_7777_8888;
const DOMAIN_RHO_WALK: u64 = 0x9999_AAAA_BBBB_CCCC;
const LP1_MULT: usize = 4;
const RHO_BATCH_W: usize = 16;

fn derive_seed(domain: u64, curve_idx: usize, target_idx: usize) -> u64 {
    let mut rng = SplitMix64::new(
        MASTER_SEED ^ domain ^ ((curve_idx as u64).wrapping_mul(0x9E37_79B9)) ^ (target_idx as u64),
    );
    rng.next_u64()
}

fn generate_targets(curve: &Curve, curve_idx: usize, count: usize) -> Vec<u64> {
    let mut rng = SplitMix64::new(derive_seed(DOMAIN_TARGETS, curve_idx, 0));
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        out.push(rng.next_range(curve.r - 3) + 2);
    }
    out
}

#[derive(Clone, Debug)]
struct SolveRow {
    curve_id: &'static str,
    p: u64,
    r: u64,
    fb_b: usize,
    arm: String,
    target_idx: usize,
    verified: bool,
    trials_or_steps: u64,
    fp_mul: u64,
    fp_sqr: u64,
    fp_inv: u64,
    fr_mul: u64,
    fr_inv: u64,
    table_ops: u64,
    ops10: u64,
    ops30: u64,
    wall_ms: f64,
}

fn run_arm_on_curve(
    curve: &Curve,
    curve_idx: usize,
    arm: &str,
    targets: usize,
) -> Vec<SolveRow> {
    curve.validate();
    let secrets = generate_targets(curve, curve_idx, targets);
    let pools = if arm.starts_with("ic_") {
        Some(FactorPools::build(curve, LP1_MULT))
    } else {
        None
    };

    let mut rows = Vec::with_capacity(targets);
    for (t_idx, &x_secret) in secrets.iter().enumerate() {
        let q = curve.scalar_mul_raw(x_secret, curve.g);
        let t0 = Instant::now();
        let (recovered_x, trials_or_steps, counters) = match arm {
            "ic_baseline_fullrank_m2" => {
                let seed = derive_seed(DOMAIN_IC_STREAM, curve_idx, t_idx);
                let out = solve_ic_m2(curve, q, pools.as_ref().unwrap(), seed, false);
                (out.recovered_x, out.trials, out.counters)
            }
            "ic_combined_2core_lp1_m2" => {
                let seed = derive_seed(DOMAIN_IC_STREAM, curve_idx, t_idx);
                let out = solve_ic_m2(curve, q, pools.as_ref().unwrap(), seed, true);
                (out.recovered_x, out.trials, out.counters)
            }
            "rho_plain_dp_w16" | "rho_plain_dp_w16_aa" => {
                let seed = derive_seed(DOMAIN_RHO_WALK, curve_idx, t_idx);
                let out = solve_plain_dp(curve, q, RHO_BATCH_W, seed);
                (out.recovered_x, out.steps, out.counters)
            }
            "rho_bestof2_shared_pm_w16" => {
                let seed = derive_seed(DOMAIN_RHO_WALK, curve_idx, t_idx);
                let out = solve_best_of_2_shared_pm(curve, q, RHO_BATCH_W, seed);
                (out.recovered_x, out.steps, out.counters)
            }
            other => panic!("unknown arm: {other}"),
        };
        let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

        let verified = match recovered_x {
            Some(x_cand) => curve.scalar_mul_raw(x_cand, curve.g) == q,
            None => false,
        };
        assert!(
            verified,
            "blind verification failed: curve={} arm={} target={} got={:?} expected={}",
            curve.id, arm, t_idx, recovered_x, x_secret
        );

        rows.push(SolveRow {
            curve_id: curve.id,
            p: curve.p,
            r: curve.r,
            fb_b: curve.fb_b,
            arm: arm.to_string(),
            target_idx: t_idx,
            verified,
            trials_or_steps,
            fp_mul: counters.fp_mul,
            fp_sqr: counters.fp_sqr,
            fp_inv: counters.fp_inv,
            fr_mul: counters.fr_mul,
            fr_inv: counters.fr_inv,
            table_ops: counters.table_ops,
            ops10: counters.total_ops(10),
            ops30: counters.total_ops(30),
            wall_ms,
        });
    }
    rows
}

fn to_json(rows: &[SolveRow]) -> String {
    let mut s = String::from("[\n");
    for (i, row) in rows.iter().enumerate() {
        let comma = if i + 1 == rows.len() { "" } else { "," };
        s.push_str(&format!(
            "  {{\"curve_id\":\"{}\",\"p\":{},\"r\":{},\"fb_b\":{},\"arm\":\"{}\",\"target_idx\":{},\"verified\":{},\"trials_or_steps\":{},\"fp_mul\":{},\"fp_sqr\":{},\"fp_inv\":{},\"fr_mul\":{},\"fr_inv\":{},\"table_ops\":{},\"ops10\":{},\"ops30\":{},\"wall_ms\":{:.6}}}{}\n",
            row.curve_id,
            row.p,
            row.r,
            row.fb_b,
            row.arm,
            row.target_idx,
            row.verified,
            row.trials_or_steps,
            row.fp_mul,
            row.fp_sqr,
            row.fp_inv,
            row.fr_mul,
            row.fr_inv,
            row.table_ops,
            row.ops10,
            row.ops30,
            row.wall_ms,
            comma
        ));
    }
    s.push(']');
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut arm_arg = String::from("all");
    let mut curve_arg = String::from("all");
    let mut out_path: Option<String> = None;
    let mut targets: usize = 20;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--arm" => {
                arm_arg = args[i + 1].clone();
                i += 2;
            }
            "--curve" => {
                curve_arg = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--targets" => {
                targets = args[i + 1].parse().expect("valid targets integer");
                i += 2;
            }
            other => panic!("unknown argument: {other}"),
        }
    }

    let curves = frozen_curves();
    let arms: Vec<&str> = if arm_arg == "all" {
        vec![
            "ic_baseline_fullrank_m2",
            "ic_combined_2core_lp1_m2",
            "rho_plain_dp_w16",
            "rho_bestof2_shared_pm_w16",
            "rho_plain_dp_w16_aa",
        ]
    } else {
        vec![arm_arg.as_str()]
    };

    let mut all_rows = Vec::new();
    for (c_idx, curve) in curves.iter().enumerate() {
        if curve_arg != "all" && curve.id != curve_arg {
            continue;
        }
        for &arm in &arms {
            let mut rows = run_arm_on_curve(curve, c_idx, arm, targets);
            all_rows.append(&mut rows);
        }
    }

    let json = to_json(&all_rows);
    if let Some(path) = out_path {
        fs::write(&path, &json).expect("write output json");
    } else {
        println!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_frozen_curves_validate() {
        for c in frozen_curves() {
            c.validate();
        }
    }

    #[test]
    fn all_solvers_recover_blind_p65537() {
        let curve = frozen_curves()[0];
        let arms = [
            "ic_baseline_fullrank_m2",
            "ic_combined_2core_lp1_m2",
            "rho_plain_dp_w16",
            "rho_bestof2_shared_pm_w16",
        ];
        for arm in arms {
            let rows = run_arm_on_curve(&curve, 0, arm, 3);
            assert_eq!(rows.len(), 3);
            assert!(rows.iter().all(|r| r.verified));
        }
    }

    #[test]
    fn aa_control_is_exact_match() {
        let curve = frozen_curves()[0];
        let a = run_arm_on_curve(&curve, 0, "rho_plain_dp_w16", 5);
        let b = run_arm_on_curve(&curve, 0, "rho_plain_dp_w16_aa", 5);
        for (ra, rb) in a.iter().zip(b.iter()) {
            assert_eq!(ra.trials_or_steps, rb.trials_or_steps);
            assert_eq!(ra.ops10, rb.ops10);
            assert_eq!(ra.ops30, rb.ops30);
        }
    }
}
