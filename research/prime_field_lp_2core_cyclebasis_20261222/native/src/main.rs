#![forbid(unsafe_code)]

mod ec;
mod rho;
mod solver;

use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;

use ec::{mod_add, mod_neg, Curve, OpCounters, Point, SplitMix64};
use rho::solve_pollard_rho;
use solver::{Lp1Table, Lp2CycleBasis, Relation, TwoCoreSolver};

const MASTER_SEED: u64 = 0x2026_1222_C0EC_BA51;
const DOMAIN_TARGETS: u64 = 0x1111_2222_3333_4444;
const DOMAIN_STREAM: u64 = 0x5555_6666_7777_8888;
const DOMAIN_RHO: u64 = 0x9999_AAAA_BBBB_CCCC;
const DOMAIN_AA: u64 = 0xDDDD_EEEE_FFFF_0001;

const TARGETS_PER_CELL: usize = 20;
const TESKE_ENTRIES: usize = 16;

fn frozen_curves() -> [Curve; 4] {
    [
        Curve {
            id: "p262147",
            p: 262_147,
            a: 1,
            b: 6,
            r: 262_111,
            g: Point::Affine { x: 2, y: 4 },
            factor_base_b: 64,
            dp_mask_bits: 3,
        },
        Curve {
            id: "p524309",
            p: 524_309,
            a: 1,
            b: 73,
            r: 524_053,
            g: Point::Affine { x: 2, y: 335_714 },
            factor_base_b: 81,
            dp_mask_bits: 3,
        },
        Curve {
            id: "p1048583",
            p: 1_048_583,
            a: 1,
            b: 104,
            r: 1_048_601,
            g: Point::Affine { x: 4, y: 49_280 },
            factor_base_b: 102,
            dp_mask_bits: 4,
        },
        Curve {
            id: "p4194319",
            p: 4_194_319,
            a: 1,
            b: 57,
            r: 4_194_389,
            g: Point::Affine { x: 2, y: 2_565_856 },
            factor_base_b: 161,
            dp_mask_bits: 4,
        },
    ]
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum IcArm {
    FullOnly,
    Lp1,
    Lp2,
}

impl IcArm {
    fn as_str(self) -> &'static str {
        match self {
            IcArm::FullOnly => "full_only_2core",
            IcArm::Lp1 => "lp1_2core",
            IcArm::Lp2 => "lp2_2core",
        }
    }
}

#[derive(Clone, Debug, Default)]
struct TrialOutcome {
    trials: u64,
    counters: OpCounters,
    recovered_x: Option<u64>,
    full_direct: u64,
    lp1_seen: u64,
    lp2_seen: u64,
    lp_merged_full: u64,
    full_to_solver: u64,
    odd_cycles_rooted: u64,
    max_core_size: usize,
}

struct Pools {
    f_pts: Vec<Point>,
    l1_pts: Vec<Point>,
    f_map: HashMap<u64, usize>,
    l1_map: HashMap<u64, usize>,
}

impl Pools {
    fn build(curve: &Curve, lp_mult: usize) -> Self {
        let (f_pts, l1_pts) = curve.build_pools(lp_mult);
        let mut f_map = HashMap::with_capacity(f_pts.len());
        for (i, pt) in f_pts.iter().enumerate() {
            if let Point::Affine { x, .. } = pt {
                f_map.insert(*x, i);
            }
        }
        let mut l1_map = HashMap::with_capacity(l1_pts.len());
        for (i, pt) in l1_pts.iter().enumerate() {
            if let Point::Affine { x, .. } = pt {
                l1_map.insert(*x, i);
            }
        }
        Self {
            f_pts,
            l1_pts,
            f_map,
            l1_map,
        }
    }
}

/// Run a single blind `(curve, m, Q)` instance under one of the three IC arms.
/// All three arms consume the exact same `(a, b, idx)` stream from `stream_seed`.
fn run_ic_arm(
    curve: &Curve,
    pools: &Pools,
    q: Point,
    m: usize,
    arm: IcArm,
    stream_seed: u64,
    max_trials: u64,
) -> TrialOutcome {
    let r = curve.r;
    let b_len = pools.f_pts.len();
    let l_len = pools.l1_pts.len();
    let mut rng = SplitMix64::new(stream_seed);
    let mut counters = OpCounters::default();
    let mut out = TrialOutcome::default();

    // Precompute deterministic Teske r-adding walk table for R = a*G + b*Q.
    let mut step_a = [0u64; TESKE_ENTRIES];
    let mut step_b = [0u64; TESKE_ENTRIES];
    let mut step_pt = [Point::Infinity; TESKE_ENTRIES];
    for i in 0..TESKE_ENTRIES {
        let da = 1 + rng.next_range(r - 1);
        let db = 1 + rng.next_range(r - 1);
        step_a[i] = da;
        step_b[i] = db;
        step_pt[i] = curve.add(curve.mul(da, curve.g), curve.mul(db, q));
    }

    let mut a = 1 + rng.next_range(r - 1);
    let mut b = 1 + rng.next_range(r - 1);
    let mut r_pt = curve.add(curve.mul(a, curve.g), curve.mul(b, q));

    let mut lp1_table = Lp1Table::new();
    let mut lp2_graph = Lp2CycleBasis::new(l_len);
    let mut solver = TwoCoreSolver::new(b_len);

    for t in 0..max_trials {
        out.trials = t + 1;

        // Advance walk: 1 EC add + 2 F_r adds.
        let k = match r_pt {
            Point::Affine { x, .. } => (x as usize) % TESKE_ENTRIES,
            Point::Infinity => (t as usize) % TESKE_ENTRIES,
        };
        r_pt = curve.add_counted(r_pt, step_pt[k], &mut counters.fp_ops);
        a = mod_add(a, step_a[k], r);
        b = mod_add(b, step_b[k], r);
        counters.fr_ops += 2;

        // Primary candidate (shared across full_only, lp1, lp2):
        // Draw m-1 indices from F and compute P_m = R - sum P_i.
        let i1 = rng.next_range(b_len as u64) as usize;
        let i2 = if m == 3 {
            rng.next_range(b_len as u64) as usize
        } else {
            0
        };
        // Secondary candidate index (always drawn to keep stream synchronized across arms;
        // only evaluated & charged for lp2_2core).
        let j1 = rng.next_range(l_len as u64) as usize;
        let j2 = if m == 3 {
            rng.next_range(b_len as u64) as usize
        } else {
            0
        };

        let mut p_last = curve.sub_counted(r_pt, pools.f_pts[i1], &mut counters.fp_ops);
        if m == 3 {
            p_last = curve.sub_counted(p_last, pools.f_pts[i2], &mut counters.fp_ops);
        }

        if let Point::Affine { x: xm, y: ym } = p_last {
            counters.table_ops += 1;
            if let Some(&im) = pools.f_map.get(&xm) {
                let (_, sm) = curve.canonical_sign(ym);
                let mut coeffs = Vec::with_capacity(m);
                coeffs.push((i1, 1));
                if m == 3 {
                    coeffs.push((i2, 1));
                }
                coeffs.push((im, sm));
                let rel = Relation::from_unsorted(coeffs, mod_neg(a, r), mod_neg(b, r), r);
                out.full_direct += 1;
                out.full_to_solver += 1;
                if let Some(x_found) = solver.push_full(rel, curve, q, &mut counters) {
                    out.recovered_x = Some(x_found);
                    break;
                }
            } else if arm != IcArm::FullOnly {
                counters.table_ops += 1;
                if let Some(&lm) = pools.l1_map.get(&xm) {
                    let (_, sm) = curve.canonical_sign(ym);
                    let mut coeffs = Vec::with_capacity(m - 1);
                    coeffs.push((i1, 1));
                    if m == 3 {
                        coeffs.push((i2, 1));
                    }
                    let rel = Relation::from_unsorted(coeffs, mod_neg(a, r), mod_neg(b, r), r);
                    out.lp1_seen += 1;
                    let maybe_full = match arm {
                        IcArm::Lp1 => lp1_table.insert(lm, sm, rel, r, &mut counters),
                        IcArm::Lp2 => {
                            lp2_graph.add_edge((lm + 1, sm), (0, 1), rel, r, &mut counters)
                        }
                        IcArm::FullOnly => None,
                    };
                    if let Some(full_rel) = maybe_full {
                        out.lp_merged_full += 1;
                        out.full_to_solver += 1;
                        if let Some(x_found) = solver.push_full(full_rel, curve, q, &mut counters) {
                            out.recovered_x = Some(x_found);
                            break;
                        }
                    }
                }
            }
        }

        // For lp2_2core: evaluate one additional 2LP candidate with P_1' in L_1 (charged at exact cost!).
        if arm == IcArm::Lp2 {
            let mut p_last2 = curve.sub_counted(r_pt, pools.l1_pts[j1], &mut counters.fp_ops);
            if m == 3 {
                p_last2 = curve.sub_counted(p_last2, pools.f_pts[j2], &mut counters.fp_ops);
            }
            if let Point::Affine { x: xm, y: ym } = p_last2 {
                counters.table_ops += 1;
                if let Some(&im) = pools.f_map.get(&xm) {
                    // 1LP relation: P_j1 (+ P_j2) + sm * P_im - a*G - b*Q = O
                    let (_, sm) = curve.canonical_sign(ym);
                    let mut coeffs = Vec::with_capacity(m - 1);
                    if m == 3 {
                        coeffs.push((j2, 1));
                    }
                    coeffs.push((im, sm));
                    let rel = Relation::from_unsorted(coeffs, mod_neg(a, r), mod_neg(b, r), r);
                    out.lp1_seen += 1;
                    if let Some(full_rel) =
                        lp2_graph.add_edge((j1 + 1, 1), (0, 1), rel, r, &mut counters)
                    {
                        out.lp_merged_full += 1;
                        out.full_to_solver += 1;
                        if let Some(x_found) = solver.push_full(full_rel, curve, q, &mut counters) {
                            out.recovered_x = Some(x_found);
                            break;
                        }
                    }
                } else {
                    counters.table_ops += 1;
                    if let Some(&lm) = pools.l1_map.get(&xm) {
                        // 2LP relation: P_j1 + sm * P_lm (+ P_j2) - a*G - b*Q = O
                        let (_, sm) = curve.canonical_sign(ym);
                        let coeffs = if m == 3 { vec![(j2, 1)] } else { Vec::new() };
                        let rel = Relation::from_unsorted(coeffs, mod_neg(a, r), mod_neg(b, r), r);
                        out.lp2_seen += 1;
                        let maybe_full = if j1 == lm {
                            let coef = mod_add(1, sm, r);
                            if coef == 0 {
                                Some(rel)
                            } else {
                                lp2_graph.add_edge(
                                    (j1 + 1, 1),
                                    (lm + 1, sm),
                                    rel,
                                    r,
                                    &mut counters,
                                )
                            }
                        } else {
                            lp2_graph.add_edge((j1 + 1, 1), (lm + 1, sm), rel, r, &mut counters)
                        };
                        if let Some(full_rel) = maybe_full {
                            out.lp_merged_full += 1;
                            out.full_to_solver += 1;
                            if let Some(x_found) =
                                solver.push_full(full_rel, curve, q, &mut counters)
                            {
                                out.recovered_x = Some(x_found);
                                break;
                            }
                        }
                    }
                }
            }
        }
    }

    out.counters = counters;
    out.odd_cycles_rooted = lp2_graph.odd_cycles_rooted;
    out.max_core_size = solver.max_core_size;
    out
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (x, y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    let mut ss_res = 0.0;
    let mut ss_tot = 0.0;
    for (x, y) in xs.iter().zip(ys.iter()) {
        let pred = intercept + slope * x;
        ss_res += (y - pred) * (y - pred);
        ss_tot += (y - my) * (y - my);
    }
    let r2 = if ss_tot > 0.0 {
        1.0 - ss_res / ss_tot
    } else {
        1.0
    };
    (slope, intercept, r2)
}

#[derive(Clone, Debug)]
struct ArmSummary {
    arm: &'static str,
    curve_id: &'static str,
    p: u64,
    r: u64,
    m: usize,
    lp_mult: usize,
    targets: usize,
    verified: usize,
    mean_trials: f64,
    mean_fp_ops: f64,
    mean_fr_ops: f64,
    mean_table_ops: f64,
    mean_total_charged: f64,
    mean_full_direct: f64,
    mean_lp1_seen: f64,
    mean_lp2_seen: f64,
    mean_lp_merged_full: f64,
    mean_max_core: f64,
}

fn run_experiment(out_path: &str) {
    let curves = frozen_curves();
    let mut primary_rows: Vec<ArmSummary> = Vec::new();
    let mut sens_rows: Vec<ArmSummary> = Vec::new();

    for (ci, curve) in curves.iter().enumerate() {
        let pools4 = Pools::build(curve, 4);
        let pools8 = Pools::build(curve, 8);

        for &m in &[2usize, 3usize] {
            let mut target_rng =
                SplitMix64::new(MASTER_SEED ^ DOMAIN_TARGETS ^ ((ci as u64) << 16) ^ (m as u64));
            let mut targets = Vec::with_capacity(TARGETS_PER_CELL);
            for _ in 0..TARGETS_PER_CELL {
                let x_sec = 2 + target_rng.next_range(curve.r - 3);
                let q = curve.mul(x_sec, curve.g);
                targets.push((x_sec, q));
            }

            let max_trials = 5_000_000u64;
            for &arm in &[IcArm::FullOnly, IcArm::Lp1, IcArm::Lp2] {
                let mut sum_trials = 0u64;
                let mut sum_fp = 0u64;
                let mut sum_fr = 0u64;
                let mut sum_tab = 0u64;
                let mut sum_tot = 0u64;
                let mut sum_fd = 0u64;
                let mut sum_lp1 = 0u64;
                let mut sum_lp2 = 0u64;
                let mut sum_merged = 0u64;
                let mut sum_core = 0usize;
                let mut verified = 0usize;

                for (ti, &(x_sec, q)) in targets.iter().enumerate() {
                    let s_seed = MASTER_SEED
                        ^ DOMAIN_STREAM
                        ^ ((ci as u64) << 24)
                        ^ ((m as u64) << 16)
                        ^ (ti as u64);
                    let res = run_ic_arm(curve, &pools4, q, m, arm, s_seed, max_trials);
                    if let Some(xf) = res.recovered_x {
                        if xf == x_sec && curve.mul(xf, curve.g) == q {
                            verified += 1;
                        }
                    }
                    sum_trials += res.trials;
                    sum_fp += res.counters.fp_ops;
                    sum_fr += res.counters.fr_ops;
                    sum_tab += res.counters.table_ops;
                    sum_tot += res.counters.total();
                    sum_fd += res.full_direct;
                    sum_lp1 += res.lp1_seen;
                    sum_lp2 += res.lp2_seen;
                    sum_merged += res.lp_merged_full;
                    sum_core += res.max_core_size;
                }
                let n = TARGETS_PER_CELL as f64;
                primary_rows.push(ArmSummary {
                    arm: arm.as_str(),
                    curve_id: curve.id,
                    p: curve.p,
                    r: curve.r,
                    m,
                    lp_mult: 4,
                    targets: TARGETS_PER_CELL,
                    verified,
                    mean_trials: sum_trials as f64 / n,
                    mean_fp_ops: sum_fp as f64 / n,
                    mean_fr_ops: sum_fr as f64 / n,
                    mean_table_ops: sum_tab as f64 / n,
                    mean_total_charged: sum_tot as f64 / n,
                    mean_full_direct: sum_fd as f64 / n,
                    mean_lp1_seen: sum_lp1 as f64 / n,
                    mean_lp2_seen: sum_lp2 as f64 / n,
                    mean_lp_merged_full: sum_merged as f64 / n,
                    mean_max_core: sum_core as f64 / n,
                });
            }

            // Sensitivity sweep: lp_mult = 8 for lp1_2core & lp2_2core.
            for &arm in &[IcArm::Lp1, IcArm::Lp2] {
                let mut sum_trials = 0u64;
                let mut sum_fp = 0u64;
                let mut sum_fr = 0u64;
                let mut sum_tab = 0u64;
                let mut sum_tot = 0u64;
                let mut sum_fd = 0u64;
                let mut sum_lp1 = 0u64;
                let mut sum_lp2 = 0u64;
                let mut sum_merged = 0u64;
                let mut sum_core = 0usize;
                let mut verified = 0usize;

                for (ti, &(x_sec, q)) in targets.iter().enumerate() {
                    let s_seed = MASTER_SEED
                        ^ DOMAIN_STREAM
                        ^ ((ci as u64) << 24)
                        ^ ((m as u64) << 16)
                        ^ (ti as u64);
                    let res = run_ic_arm(curve, &pools8, q, m, arm, s_seed, max_trials);
                    if let Some(xf) = res.recovered_x {
                        if xf == x_sec && curve.mul(xf, curve.g) == q {
                            verified += 1;
                        }
                    }
                    sum_trials += res.trials;
                    sum_fp += res.counters.fp_ops;
                    sum_fr += res.counters.fr_ops;
                    sum_tab += res.counters.table_ops;
                    sum_tot += res.counters.total();
                    sum_fd += res.full_direct;
                    sum_lp1 += res.lp1_seen;
                    sum_lp2 += res.lp2_seen;
                    sum_merged += res.lp_merged_full;
                    sum_core += res.max_core_size;
                }
                let n = TARGETS_PER_CELL as f64;
                sens_rows.push(ArmSummary {
                    arm: arm.as_str(),
                    curve_id: curve.id,
                    p: curve.p,
                    r: curve.r,
                    m,
                    lp_mult: 8,
                    targets: TARGETS_PER_CELL,
                    verified,
                    mean_trials: sum_trials as f64 / n,
                    mean_fp_ops: sum_fp as f64 / n,
                    mean_fr_ops: sum_fr as f64 / n,
                    mean_table_ops: sum_tab as f64 / n,
                    mean_total_charged: sum_tot as f64 / n,
                    mean_full_direct: sum_fd as f64 / n,
                    mean_lp1_seen: sum_lp1 as f64 / n,
                    mean_lp2_seen: sum_lp2 as f64 / n,
                    mean_lp_merged_full: sum_merged as f64 / n,
                    mean_max_core: sum_core as f64 / n,
                });
            }

            // Matched cycle-free distinguished-point Pollard rho.
            let mut sum_steps = 0u64;
            let mut sum_fp = 0u64;
            let mut sum_fr = 0u64;
            let mut sum_tab = 0u64;
            let mut sum_tot = 0u64;
            let mut sum_coll = 0u64;
            let mut verified = 0usize;
            for (ti, &(x_sec, q)) in targets.iter().enumerate() {
                let r_seed = MASTER_SEED
                    ^ DOMAIN_RHO
                    ^ ((ci as u64) << 24)
                    ^ ((m as u64) << 16)
                    ^ (ti as u64);
                let res = solve_pollard_rho(curve, q, r_seed, 200_000);
                if let Some(xf) = res.recovered_x {
                    if xf == x_sec && curve.mul(xf, curve.g) == q {
                        verified += 1;
                    }
                }
                sum_steps += res.steps;
                sum_fp += res.counters.fp_ops;
                sum_fr += res.counters.fr_ops;
                sum_tab += res.counters.table_ops;
                sum_tot += res.counters.total();
                sum_coll += res.dp_collisions;
            }
            let n = TARGETS_PER_CELL as f64;
            primary_rows.push(ArmSummary {
                arm: "cyclefree_pollard_rho",
                curve_id: curve.id,
                p: curve.p,
                r: curve.r,
                m,
                lp_mult: 0,
                targets: TARGETS_PER_CELL,
                verified,
                mean_trials: sum_steps as f64 / n,
                mean_fp_ops: sum_fp as f64 / n,
                mean_fr_ops: sum_fr as f64 / n,
                mean_table_ops: sum_tab as f64 / n,
                mean_total_charged: sum_tot as f64 / n,
                mean_full_direct: 0.0,
                mean_lp1_seen: 0.0,
                mean_lp2_seen: 0.0,
                mean_lp_merged_full: sum_coll as f64 / n,
                mean_max_core: 0.0,
            });
        }
    }

    // A/A Replicate Control: p262147, m=2, 20 targets run twice identically.
    let c0 = &curves[0];
    let p0 = Pools::build(c0, 4);
    let mut aa_rng = SplitMix64::new(MASTER_SEED ^ DOMAIN_AA);
    let mut aa_mismatches = 0usize;
    let mut aa_sum1 = 0u64;
    let mut aa_sum2 = 0u64;
    for ti in 0..TARGETS_PER_CELL {
        let x_sec = 2 + aa_rng.next_range(c0.r - 3);
        let q = c0.mul(x_sec, c0.g);
        let s_seed = MASTER_SEED ^ DOMAIN_AA ^ ((ti as u64) + 1);
        let r1 = run_ic_arm(c0, &p0, q, 2, IcArm::FullOnly, s_seed, 5_000_000);
        let r2 = run_ic_arm(c0, &p0, q, 2, IcArm::FullOnly, s_seed, 5_000_000);
        aa_sum1 += r1.counters.total();
        aa_sum2 += r2.counters.total();
        if r1.trials != r2.trials
            || r1.counters.total() != r2.counters.total()
            || r1.recovered_x != r2.recovered_x
        {
            aa_mismatches += 1;
        }
    }

    // Planted Positive Control: inject [x_secret]G - Q = O directly into TwoCoreSolver.
    let mut planted_ok = 0usize;
    for ti in 0..TARGETS_PER_CELL {
        let x_sec = 2 + (ti as u64) * 1337;
        let q = c0.mul(x_sec, c0.g);
        let mut solver = TwoCoreSolver::new(c0.factor_base_b);
        let mut cnt = OpCounters::default();
        let rel = Relation::from_unsorted(Vec::new(), x_sec % c0.r, c0.r - 1, c0.r);
        if solver.push_full(rel, c0, q, &mut cnt) == Some(x_sec) {
            planted_ok += 1;
        }
    }

    // OLS scaling exponents vs log_2(r) for each arm and m.
    let mut slopes_json = Vec::new();
    let mut falsifier_slope_lt_05 = false;
    for &m in &[2usize, 3usize] {
        for &arm_name in &[
            "full_only_2core",
            "lp1_2core",
            "lp2_2core",
            "cyclefree_pollard_rho",
        ] {
            let mut xs = Vec::new();
            let mut ys = Vec::new();
            for row in &primary_rows {
                if row.m == m && row.arm == arm_name {
                    xs.push((row.r as f64).log2());
                    ys.push(row.mean_total_charged.log2());
                }
            }
            let (slope, intercept, r2) = ols_slope(&xs, &ys);
            if (arm_name == "lp1_2core" || arm_name == "lp2_2core") && slope < 0.50 {
                falsifier_slope_lt_05 = true;
            }
            slopes_json.push(format!(
                "    {{\"arm\": \"{arm_name}\", \"m\": {m}, \"slope\": {slope:.6}, \"intercept\": {intercept:.6}, \"r2\": {r2:.6}}}"
            ));
        }
    }

    // Check falsifier condition 1: lp1 or lp2 beats rho in mean_total_charged at p >= 1048583.
    let mut falsifier_beats_rho = false;
    for curve in &curves {
        if curve.p < 1_048_583 {
            continue;
        }
        for &m in &[2usize, 3usize] {
            let rho_cost = primary_rows
                .iter()
                .find(|row| row.p == curve.p && row.m == m && row.arm == "cyclefree_pollard_rho")
                .map(|r| r.mean_total_charged)
                .unwrap_or(f64::INFINITY);
            for &arm_name in &["lp1_2core", "lp2_2core"] {
                if let Some(row) = primary_rows
                    .iter()
                    .find(|row| row.p == curve.p && row.m == m && row.arm == arm_name)
                {
                    if row.mean_total_charged < rho_cost {
                        falsifier_beats_rho = true;
                    }
                }
            }
        }
    }

    let format_rows = |rows: &[ArmSummary]| -> String {
        rows.iter()
            .map(|r| {
                format!(
                    "    {{\"arm\": \"{}\", \"curve_id\": \"{}\", \"p\": {}, \"r\": {}, \"m\": {}, \"lp_mult\": {}, \"targets\": {}, \"verified\": {}, \"mean_trials\": {:.3}, \"mean_fp_ops\": {:.3}, \"mean_fr_ops\": {:.3}, \"mean_table_ops\": {:.3}, \"mean_total_charged\": {:.3}, \"mean_full_direct\": {:.3}, \"mean_lp1_seen\": {:.3}, \"mean_lp2_seen\": {:.3}, \"mean_lp_merged_full\": {:.3}, \"mean_max_core\": {:.3}}}",
                    r.arm, r.curve_id, r.p, r.r, r.m, r.lp_mult, r.targets, r.verified,
                    r.mean_trials, r.mean_fp_ops, r.mean_fr_ops, r.mean_table_ops,
                    r.mean_total_charged, r.mean_full_direct, r.mean_lp1_seen,
                    r.mean_lp2_seen, r.mean_lp_merged_full, r.mean_max_core
                )
            })
            .collect::<Vec<_>>()
            .join(",\n")
    };

    let json = format!(
        "{{\n  \"experiment_id\": \"LP-2CORE-CYCLEBASIS-20261222\",\n  \"primary_lp_mult\": 4,\n  \"sensitivity_lp_mult\": 8,\n  \"targets_per_cell\": {TARGETS_PER_CELL},\n  \"controls\": {{\n    \"aa_mismatches\": {aa_mismatches},\n    \"aa_sum_run1\": {aa_sum1},\n    \"aa_sum_run2\": {aa_sum2},\n    \"planted_recovered\": {planted_ok},\n    \"planted_total\": {TARGETS_PER_CELL}\n  }},\n  \"falsifier\": {{\n    \"beats_rho_at_p_ge_1048583\": {falsifier_beats_rho},\n    \"ic_slope_lt_0_50\": {falsifier_slope_lt_05},\n    \"triggered\": {}\n  }},\n  \"ols_slopes\": [\n{}\n  ],\n  \"primary_results\": [\n{}\n  ],\n  \"sensitivity_lp8_results\": [\n{}\n  ]\n}}\n",
        falsifier_beats_rho || falsifier_slope_lt_05,
        slopes_json.join(",\n"),
        format_rows(&primary_rows),
        format_rows(&sens_rows)
    );

    if let Some(parent) = Path::new(out_path).parent() {
        let _ = fs::create_dir_all(parent);
    }
    fs::write(out_path, &json).expect("failed to write results summary JSON");

    // Print concise headline summary to stdout for benchrec capture.
    println!("LP-2CORE-CYCLEBASIS-20261222 complete -> {out_path}");
    println!(
        "controls: aa_mismatches={aa_mismatches} planted={planted_ok}/{TARGETS_PER_CELL}"
    );
    println!(
        "falsifier: beats_rho_at_p_ge_1048583={falsifier_beats_rho} ic_slope_lt_0_50={falsifier_slope_lt_05}"
    );
    for s in &slopes_json {
        println!("slope: {}", s.trim());
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_path = args
        .windows(2)
        .find(|w| w[0] == "--out")
        .map(|w| w[1].clone())
        .unwrap_or_else(|| "results-summary.json".to_string());
    run_experiment(&out_path);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curves_have_prime_order_generators() {
        for c in frozen_curves() {
            assert!(c.is_on_curve(c.g), "G not on curve {}", c.id);
            assert_eq!(c.mul(c.r, c.g), Point::Infinity, "r*G != O on {}", c.id);
            assert_ne!(c.mul(c.r - 1, c.g), Point::Infinity, "(r-1)*G == O on {}", c.id);
        }
    }

    #[test]
    fn lp1_collision_cancels_on_curve() {
        let c = frozen_curves()[0];
        let (f_pts, _l1_pts) = c.build_pools(4);
        let q = c.mul(12345, c.g);
        let mut tab = Lp1Table::new();
        let mut cnt = OpCounters::default();

        // Verify exact 1LP collision cancellation with known discrete log.
        let x_sec = 12345u64;
        let k_lp = 777u64;
        let lp_pt = c.mul(k_lp, c.g);
        assert!(c.is_on_curve(lp_pt));
        // Relation 1: 1 * lp_pt + (-k_lp) * G + 0 * Q = O
        let rel_a = Relation::from_unsorted(Vec::new(), mod_neg(k_lp, c.r), 0, c.r);
        assert!(tab.insert(0, 1, rel_a, c.r, &mut cnt).is_none());
        // Relation 2: (-1) * lp_pt + (k_lp - x_sec) * G + 1 * Q = O
        let a2 = mod_add(k_lp, mod_neg(x_sec, c.r), c.r);
        let rel_b = Relation::from_unsorted(Vec::new(), a2, 1, c.r);
        let merged = tab
            .insert(0, c.r - 1, rel_b, c.r, &mut cnt)
            .expect("collision expected");
        assert!(merged.verify_on_curve(&c, &f_pts, q));
        assert_eq!(merged.b, c.r - 1);
    }

    #[test]
    fn lp2_cycle_basis_even_and_odd_cycles_verify_on_curve() {
        let c = frozen_curves()[0];
        let (f_pts, _) = c.build_pools(4);
        let x_sec = 42424u64;
        let q = c.mul(x_sec, c.g);
        let mut graph = Lp2CycleBasis::new(4);
        let mut cnt = OpCounters::default();

        // Assign known discrete logs to 3 large-prime vertices u=1,2,3 (0-indexed: 0,1,2)
        let k1 = 1001u64;
        let k2 = 2002u64;
        let k3 = 3003u64;
        // Edge (1, 2): P_1 - P_2 + (k2 - k1)*G = O
        let e1 = Relation::from_unsorted(Vec::new(), mod_add(k2, mod_neg(k1, c.r), c.r), 0, c.r);
        assert!(graph
            .add_edge((1, 1), (2, c.r - 1), e1, c.r, &mut cnt)
            .is_none());
        // Edge (2, 3): P_2 + P_3 - (k2 + k3)*G = O
        let e2 = Relation::from_unsorted(Vec::new(), mod_neg(mod_add(k2, k3, c.r), c.r), 0, c.r);
        assert!(graph.add_edge((2, 1), (3, 1), e2, c.r, &mut cnt).is_none());
        // Even cycle edge (1, 3): P_1 + P_3 - (k1 + k3 - x_sec)*G - Q = O
        let a3 = mod_neg(mod_add(mod_add(k1, k3, c.r), mod_neg(x_sec, c.r), c.r), c.r);
        let e3 = Relation::from_unsorted(Vec::new(), a3, c.r - 1, c.r);
        let cyc = graph
            .add_edge((1, 1), (3, 1), e3, c.r, &mut cnt)
            .expect("even cycle expected");
        assert!(cyc.verify_on_curve(&c, &f_pts, q));
        assert_ne!(cyc.b, 0);

        // Odd cycle test on vertex 1: 2*P_1 - 2*k1*G = O -> roots vertex 1 to ROOT
        let odd_e = Relation::from_unsorted(Vec::new(), mod_neg(mod_add(k1, k1, c.r), c.r), 0, c.r);
        let _ = graph.add_edge((1, 1), (1, 1), odd_e, c.r, &mut cnt);
        assert_eq!(graph.odd_cycles_rooted, 1);
    }

    #[test]
    fn pollard_rho_recovers_blind_target() {
        let c = frozen_curves()[0];
        let x_sec = 98_765u64;
        let q = c.mul(x_sec, c.g);
        let res = solve_pollard_rho(&c, q, 0xCAFE_BABE, 200_000);
        assert_eq!(res.recovered_x, Some(x_sec));
    }

    #[test]
    fn ic_arms_recover_blind_target_p262147() {
        let c = frozen_curves()[0];
        let pools = Pools::build(&c, 4);
        let x_sec = 55_123u64;
        let q = c.mul(x_sec, c.g);
        for arm in [IcArm::FullOnly, IcArm::Lp1, IcArm::Lp2] {
            let res = run_ic_arm(&c, &pools, q, 2, arm, 0x1234_5678_9ABC_DEF0, 2_000_000);
            assert_eq!(res.recovered_x, Some(x_sec), "arm {:?} failed", arm);
        }
    }
}
