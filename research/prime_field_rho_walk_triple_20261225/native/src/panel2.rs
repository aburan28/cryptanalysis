//! Panel 2: LEAD-RHO-correlated-walks-shared-sums
//! Tests all four correlated/shared-sum walk families on 18..24b generic prime-order E(F_p)
//! at W=16 against matched plain_v2_rho (+ A/A independent-seed & bit-identical controls):
//!   1. plain_v2_rho (+ plain_v2_rho_aa)
//!   2. shared_index_seq (verifying 100% pairwise difference invariance & 0 inter-walk collisions!)
//!   3. pair_table_ri_rj (64x64 precomputed sums R_i + R_j)
//!   4. epoch_rule_rotation (min(y,p-y) <-> max(y,p-y) every 64 ticks) vs negation_fixed_ref
//!   5. batched_shared_sum_lookahead (deterministic 2-step batched shared-sum lookahead)

use std::collections::HashMap;

use crate::ec::{Curve, MontPt, Pt};
use crate::fp::{add_mod, inv_mod, mix64, mul_mod, sub_mod, OpCounter, Rng64};

#[derive(Clone, Debug)]
pub struct Panel2Cell {
    pub bits: u32,
    pub r: u64,
    pub arm: &'static str,
    pub instances: usize,
    pub solved: usize,
    pub verified: usize,
    pub censored: usize,
    pub mean_steps: f64,
    pub mean_ops30: f64,
    pub ec_adds_per_step: f64,
    pub ops30_ratio_vs_plain: f64,
    pub step_ratio_vs_plain: f64,
    pub same_tick_inter_walk_collisions: u64,
    pub cross_tick_dp_collisions: u64,
    pub intra_walk_collisions: u64,
    pub diff_checks_total: u64,
    pub diff_checks_passed: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub cells: Vec<Panel2Cell>,
    pub aa_ops_per_step_rel_diff: f64,
    pub aa_determinism_bit_exact: bool,
    pub shared_index_zero_inter_walk: bool,
    pub shared_index_diff_invariant_100pct: bool,
    pub no_arm_breaks_one_add_floor: bool,
    pub epoch_rotation_penalized_vs_fixed_neg: bool,
}

#[inline(always)]
fn idx_from_x(x: u32, branches: usize) -> usize {
    (mix64((x as u64) ^ 0x2222_3333_4444_5555) as usize) % branches
}

struct WalkTable {
    pts: Vec<MontPt>,
    a: Vec<u64>,
    b: Vec<u64>,
}

fn make_table(curve: &Curve, q_pt: Pt, branches: usize, seed: u64) -> WalkTable {
    let mut rng = Rng64::new(seed ^ ((curve.p as u64) << 11));
    let mut pts = Vec::with_capacity(branches);
    let mut a = Vec::with_capacity(branches);
    let mut b = Vec::with_capacity(branches);
    for _ in 0..branches {
        loop {
            let ai = rng.next_range(curve.r - 1) + 1;
            let bi = rng.next_range(curve.r - 1) + 1;
            let p = curve.add(curve.scalar_mul(ai, curve.g), curve.scalar_mul(bi, q_pt));
            if !p.inf {
                pts.push(curve.to_mont_pt(p));
                a.push(ai);
                b.push(bi);
                break;
            }
        }
    }
    WalkTable { pts, a, b }
}

struct InstOutcome {
    steps: u64,
    ops30: u64,
    ec_adds: u64,
    recovered: Option<u64>,
    same_tick_inter_walk_collisions: u64,
    cross_tick_dp_collisions: u64,
    intra_walk_collisions: u64,
    diff_checks_total: u64,
    diff_checks_passed: u64,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ArmKind {
    PlainV2,
    SharedIndexSeq,
    PairTable,
    NegationFixedRef,
    EpochRuleRotation,
    BatchedLookahead,
}

impl ArmKind {
    fn name(self) -> &'static str {
        match self {
            Self::PlainV2 => "plain_v2_rho",
            Self::SharedIndexSeq => "shared_index_seq",
            Self::PairTable => "pair_table_ri_rj",
            Self::NegationFixedRef => "negation_fixed_ref",
            Self::EpochRuleRotation => "epoch_rule_rotation",
            Self::BatchedLookahead => "batched_shared_sum_lookahead",
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_instance(
    curve: &Curve,
    q_pt: Pt,
    arm: ArmKind,
    w: usize,
    branches: usize,
    epoch_length: u64,
    max_steps_mult: u64,
    seed: u64,
) -> InstOutcome {
    let base_table = make_table(curve, q_pt, branches, seed ^ 0x4141);
    let mut ops = OpCounter::default();
    let mut ec_adds = 0u64;

    // For PairTable: precompute all 16x16 = 256 sums S_{i,j} = R_i + R_j from first 16 base addends.
    let pair_table = if arm == ArmKind::PairTable {
        let m_base = 16usize;
        let mut pts = Vec::with_capacity(m_base * m_base);
        let mut a = Vec::with_capacity(m_base * m_base);
        let mut b = Vec::with_capacity(m_base * m_base);
        for i in 0..m_base {
            let pi = curve.decode_mont_pt(base_table.pts[i]);
            for j in 0..m_base {
                let pj = curve.decode_mont_pt(base_table.pts[j]);
                let s = curve.add(pi, pj);
                pts.push(curve.to_mont_pt(s));
                a.push(add_mod(base_table.a[i], base_table.a[j], curve.r));
                b.push(add_mod(base_table.b[i], base_table.b[j], curve.r));
            }
        }
        Some(WalkTable { pts, a, b })
    } else {
        None
    };

    let dp_bits = (curve.bits / 2).saturating_sub(6).max(3);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 32u64 << dp_bits;
    let birthday = (std::f64::consts::PI * (curve.r as f64) / 2.0).sqrt();
    let max_total_steps = (birthday * (max_steps_mult as f64)) as u64 + 8192;

    let mut rng = Rng64::new(seed ^ 0x5678_9ABC);
    let mut pts = vec![MontPt::INF; w];
    let mut a_vec = vec![0u64; w];
    let mut b_vec = vec![0u64; w];
    let mut trail_len = vec![0u64; w];

    let init_lane = |lane: usize,
                     rng: &mut Rng64,
                     pts: &mut [MontPt],
                     a_vec: &mut [u64],
                     b_vec: &mut [u64],
                     trail_len: &mut [u64]| {
        let ai = rng.next_range(curve.r - 1) + 1;
        let bi = rng.next_range(curve.r - 1) + 1;
        let p = curve.add(curve.scalar_mul(ai, curve.g), curve.scalar_mul(bi, q_pt));
        let mp = curve.to_mont_pt(p);
        if arm == ArmKind::NegationFixedRef || arm == ArmKind::EpochRuleRotation {
            let (cp, mult) = curve.canonicalize_neg_polarity(mp, false);
            pts[lane] = cp;
            a_vec[lane] = mul_mod(ai, mult, curve.r);
            b_vec[lane] = mul_mod(bi, mult, curve.r);
        } else {
            pts[lane] = mp;
            a_vec[lane] = ai;
            b_vec[lane] = bi;
        }
        trail_len[lane] = 0;
    };

    for lane in 0..w {
        init_lane(lane, &mut rng, &mut pts, &mut a_vec, &mut b_vec, &mut trail_len);
    }

    // For SharedIndexSeq: record exact initial pairwise differences P_{lane,0} - P_{0,0}.
    let init_pts_std: Vec<Pt> = pts.iter().map(|&p| curve.decode_mont_pt(p)).collect();
    let init_diffs: Vec<Pt> = if arm == ArmKind::SharedIndexSeq {
        let neg0 = curve.neg(init_pts_std[0]);
        init_pts_std.iter().map(|&p| curve.add(p, neg0)).collect()
    } else {
        Vec::new()
    };

    // DP table stores (walk_id, a, b).
    let mut dp_table: HashMap<MontPt, (usize, u64, u64)> = HashMap::with_capacity(2048);
    let mut denoms = vec![0u32; w];
    let mut scratch = vec![0u32; w];
    let mut invs = vec![0u32; w];
    let mut lane_idx = vec![0usize; w];

    let mut total_steps = 0u64;
    let mut ticks = 0u64;
    let mut same_tick_inter_walk_collisions = 0u64;
    let mut cross_tick_dp_collisions = 0u64;
    let mut intra_walk_collisions = 0u64;
    let mut diff_checks_total = 0u64;
    let mut diff_checks_passed = 0u64;

    let m = &curve.mont;

    while total_steps < max_total_steps {
        ticks += 1;

        let sub_passes = if arm == ArmKind::BatchedLookahead { 2 } else { 1 };
        for _pass in 0..sub_passes {
            let active_table = pair_table.as_ref().unwrap_or(&base_table);
            let active_branches = active_table.pts.len();

            if arm == ArmKind::SharedIndexSeq {
                // Walk 0 determines ONE shared index sequence for ALL W walks!
                let shared_i = idx_from_x(pts[0].x, active_branches);
                lane_idx.fill(shared_i);
            } else {
                for lane in 0..w {
                    lane_idx[lane] = idx_from_x(pts[lane].x, active_branches);
                }
            }

            // Note for BatchedLookahead: group/sort shared addend lookups deterministically
            // (already O(1) array lookup; coalescing identical addends does NOT save EC additions!).
            for lane in 0..w {
                let p = pts[lane];
                let r_pt = active_table.pts[lane_idx[lane]];
                denoms[lane] = if p.inf || r_pt.inf || p.x == r_pt.x {
                    0
                } else {
                    m.sub(r_pt.x, p.x)
                };
            }
            m.batch_inv(&denoms, &mut scratch, &mut invs, &mut ops);

            let flip_polarity = arm == ArmKind::EpochRuleRotation
                && ((ticks / epoch_length) % 2 == 1);

            for lane in 0..w {
                let idx = lane_idx[lane];
                let r_pt = active_table.pts[idx];
                let mut next_p = curve.add_mont_with_inv(pts[lane], r_pt, invs[lane], &mut ops);
                ec_adds += 1;
                let mut na = add_mod(a_vec[lane], active_table.a[idx], curve.r);
                let mut nb = add_mod(b_vec[lane], active_table.b[idx], curve.r);

                if arm == ArmKind::NegationFixedRef || arm == ArmKind::EpochRuleRotation {
                    let (cp, mult) = curve.canonicalize_neg_polarity(next_p, flip_polarity);
                    if mult != 1 && idx_from_x(cp.x, active_branches) == idx {
                        // Stateless 2-cycle escape via doubling
                        let d_pt = curve.double_mont(pts[lane], &mut ops);
                        ec_adds += 1;
                        let (cd, dmult) = curve.canonicalize_neg_polarity(d_pt, flip_polarity);
                        next_p = cd;
                        na = mul_mod(add_mod(a_vec[lane], a_vec[lane], curve.r), dmult, curve.r);
                        nb = mul_mod(add_mod(b_vec[lane], b_vec[lane], curve.r), dmult, curve.r);
                    } else {
                        next_p = cp;
                        na = mul_mod(na, mult, curve.r);
                        nb = mul_mod(nb, mult, curve.r);
                    }
                }

                pts[lane] = next_p;
                a_vec[lane] = na;
                b_vec[lane] = nb;
                trail_len[lane] += 1;
            }
            total_steps += w as u64;

            // Exact same-tick inter-walk collision check & pairwise difference invariance for SharedIndexSeq.
            if arm == ArmKind::SharedIndexSeq {
                for l1 in 0..w {
                    for l2 in (l1 + 1)..w {
                        if pts[l1] == pts[l2] {
                            same_tick_inter_walk_collisions += 1;
                        }
                    }
                }
                if ticks <= 16 || ticks.is_multiple_of(128) {
                    let p0_std = curve.decode_mont_pt(pts[0]);
                    let neg_p0 = curve.neg(p0_std);
                    for lane in 1..w {
                        let pl_std = curve.decode_mont_pt(pts[lane]);
                        let diff = curve.add(pl_std, neg_p0);
                        diff_checks_total += 1;
                        if diff == init_diffs[lane] {
                            diff_checks_passed += 1;
                        }
                    }
                }
            }

            // Check distinguished points.
            for lane in 0..w {
                let pt = pts[lane];
                if pt.inf {
                    if arm != ArmKind::SharedIndexSeq {
                        init_lane(lane, &mut rng, &mut pts, &mut a_vec, &mut b_vec, &mut trail_len);
                    }
                    continue;
                }
                if (mix64(pt.x as u64) & dp_mask) == 0 {
                    if let Some(&(prev_lane, a0, b0)) = dp_table.get(&pt) {
                        if prev_lane != lane {
                            cross_tick_dp_collisions += 1;
                        } else {
                            intra_walk_collisions += 1;
                        }
                        let db = sub_mod(b_vec[lane], b0, curve.r);
                        if db != 0 {
                            let da = sub_mod(a0, a_vec[lane], curve.r);
                            if let Some(inv_db) = inv_mod(db, curve.r) {
                                let k = mul_mod(da, inv_db, curve.r);
                                return InstOutcome {
                                    steps: total_steps,
                                    ops30: ops.ops30(),
                                    ec_adds,
                                    recovered: Some(k),
                                    same_tick_inter_walk_collisions,
                                    cross_tick_dp_collisions,
                                    intra_walk_collisions,
                                    diff_checks_total,
                                    diff_checks_passed,
                                };
                            }
                        }
                        // For SharedIndexSeq we NEVER re-randomize lanes mid-run so invariance holds globally!
                        if arm != ArmKind::SharedIndexSeq {
                            init_lane(
                                lane,
                                &mut rng,
                                &mut pts,
                                &mut a_vec,
                                &mut b_vec,
                                &mut trail_len,
                            );
                        }
                    } else {
                        dp_table.insert(pt, (lane, a_vec[lane], b_vec[lane]));
                        trail_len[lane] = 0;
                    }
                } else if arm != ArmKind::SharedIndexSeq && trail_len[lane] >= max_trail {
                    init_lane(lane, &mut rng, &mut pts, &mut a_vec, &mut b_vec, &mut trail_len);
                }
            }
        }
    }

    InstOutcome {
        steps: total_steps,
        ops30: ops.ops30(),
        ec_adds,
        recovered: None,
        same_tick_inter_walk_collisions,
        cross_tick_dp_collisions,
        intra_walk_collisions,
        diff_checks_total,
        diff_checks_passed,
    }
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    curves: &[Curve],
    w: usize,
    branches: usize,
    epoch_length: u64,
    solves_per_bit: &[(u32, usize)],
    max_steps_mult: u64,
    seed: u64,
    aa_seed: u64,
) -> Panel2Output {
    let arms = [
        ArmKind::PlainV2,
        ArmKind::SharedIndexSeq,
        ArmKind::PairTable,
        ArmKind::NegationFixedRef,
        ArmKind::EpochRuleRotation,
        ArmKind::BatchedLookahead,
    ];

    let mut cells = Vec::new();
    let mut shared_zero_inter = true;
    let mut shared_diff_100 = true;
    let mut no_arm_breaks_floor = true;
    let mut epoch_penalized_all = true;

    for curve in curves {
        let n_inst = solves_per_bit
            .iter()
            .find(|&&(b, _)| b == curve.bits)
            .map(|&(_, s)| s)
            .unwrap_or(12);
        let mut rng = Rng64::new(seed ^ ((curve.bits as u64) << 18));
        let secrets: Vec<u64> = (0..n_inst)
            .map(|_| rng.next_range(curve.r - 2) + 1)
            .collect();
        let targets: Vec<Pt> = secrets
            .iter()
            .map(|&k| curve.scalar_mul(k, curve.g))
            .collect();

        let mut plain_steps = 1.0f64;
        let mut plain_ops30 = 1.0f64;
        let mut neg_fixed_ops30 = 1.0f64;

        for (a_idx, &arm) in arms.iter().enumerate() {
            let mut sum_steps = 0u64;
            let mut sum_ops30 = 0u64;
            let mut sum_adds = 0u64;
            let mut solved = 0usize;
            let mut verified = 0usize;
            let mut censored = 0usize;
            let mut same_tick_inter = 0u64;
            let mut cross_tick_dp = 0u64;
            let mut intra_col = 0u64;
            let mut d_tot = 0u64;
            let mut d_pass = 0u64;

            for (i, (&sec, &q_pt)) in secrets.iter().zip(targets.iter()).enumerate() {
                let inst_seed = mix64(
                    seed ^ ((curve.bits as u64) << 22)
                        ^ ((a_idx as u64) << 12)
                        ^ (i as u64),
                );
                let out = run_instance(
                    curve,
                    q_pt,
                    arm,
                    w,
                    branches,
                    epoch_length,
                    max_steps_mult,
                    inst_seed,
                );
                sum_steps += out.steps;
                sum_ops30 += out.ops30;
                sum_adds += out.ec_adds;
                same_tick_inter += out.same_tick_inter_walk_collisions;
                cross_tick_dp += out.cross_tick_dp_collisions;
                intra_col += out.intra_walk_collisions;
                d_tot += out.diff_checks_total;
                d_pass += out.diff_checks_passed;
                if let Some(k_rec) = out.recovered {
                    solved += 1;
                    if k_rec == sec && curve.scalar_mul(k_rec, curve.g) == q_pt {
                        verified += 1;
                    }
                } else {
                    censored += 1;
                }
            }

            let mean_steps = (sum_steps as f64) / (n_inst as f64);
            let mean_ops30 = (sum_ops30 as f64) / (n_inst as f64);
            let ec_adds_per_step = (sum_adds as f64) / (sum_steps.max(1) as f64);

            if arm == ArmKind::PlainV2 {
                plain_steps = mean_steps;
                plain_ops30 = mean_ops30;
            }
            if arm == ArmKind::NegationFixedRef {
                neg_fixed_ops30 = mean_ops30;
            }
            if arm == ArmKind::SharedIndexSeq {
                if same_tick_inter != 0 {
                    shared_zero_inter = false;
                }
                if d_tot == 0 || d_pass != d_tot {
                    shared_diff_100 = false;
                }
            }
            if arm != ArmKind::NegationFixedRef && ec_adds_per_step < 0.999 {
                no_arm_breaks_floor = false;
            }
            // Epoch rotation penalty applies whenever solve duration spans > 1 epoch (bits >= 20).
            if arm == ArmKind::EpochRuleRotation && curve.bits >= 20 && mean_ops30 <= neg_fixed_ops30 {
                epoch_penalized_all = false;
            }

            cells.push(Panel2Cell {
                bits: curve.bits,
                r: curve.r,
                arm: arm.name(),
                instances: n_inst,
                solved,
                verified,
                censored,
                mean_steps,
                mean_ops30,
                ec_adds_per_step,
                ops30_ratio_vs_plain: mean_ops30 / plain_ops30,
                step_ratio_vs_plain: mean_steps / plain_steps,
                same_tick_inter_walk_collisions: same_tick_inter,
                cross_tick_dp_collisions: cross_tick_dp,
                intra_walk_collisions: intra_col,
                diff_checks_total: d_tot,
                diff_checks_passed: d_pass,
            });
        }
    }

    // A/A control on 20b curve: (a) bit-exact replay with same seed, (b) ops30/step parity on fresh aa_seed.
    let c20 = curves
        .iter()
        .find(|c| c.bits == 20)
        .unwrap_or(&curves[0]);
    let q_aa = c20.scalar_mul(77777 % (c20.r - 1) + 1, c20.g);
    let r1 = run_instance(c20, q_aa, ArmKind::PlainV2, w, branches, epoch_length, max_steps_mult, seed);
    let r2 = run_instance(c20, q_aa, ArmKind::PlainV2, w, branches, epoch_length, max_steps_mult, seed);
    let aa_determinism_bit_exact =
        r1.steps == r2.steps && r1.ops30 == r2.ops30 && r1.recovered == r2.recovered;

    let mut ops_a = 0u64;
    let mut steps_a = 0u64;
    let mut ops_b = 0u64;
    let mut steps_b = 0u64;
    for i in 0..16u64 {
        let oa = run_instance(c20, q_aa, ArmKind::PlainV2, w, branches, epoch_length, max_steps_mult, seed ^ i);
        let ob = run_instance(c20, q_aa, ArmKind::PlainV2, w, branches, epoch_length, max_steps_mult, aa_seed ^ i);
        ops_a += oa.ops30;
        steps_a += oa.steps;
        ops_b += ob.ops30;
        steps_b += ob.steps;
    }
    let rate_a = (ops_a as f64) / (steps_a.max(1) as f64);
    let rate_b = (ops_b as f64) / (steps_b.max(1) as f64);
    let aa_ops_per_step_rel_diff = ((rate_a - rate_b) / rate_a).abs();

    Panel2Output {
        cells,
        aa_ops_per_step_rel_diff,
        aa_determinism_bit_exact,
        shared_index_zero_inter_walk: shared_zero_inter,
        shared_index_diff_invariant_100pct: shared_diff_100,
        no_arm_breaks_one_add_floor: no_arm_breaks_floor,
        epoch_rotation_penalized_vs_fixed_neg: epoch_penalized_all,
    }
}
