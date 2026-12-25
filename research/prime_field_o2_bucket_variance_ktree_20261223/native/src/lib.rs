#![forbid(unsafe_code)]
//! Zero-dependency Rust harness for `PRIME-O2-BUCKET-VARIANCE-KTREE-20261223`
//! (`LEAD-EXO-four-list-ktree-join`, `H-ECDLP-2ade73`, `IDEA-20260904-f7d47d`).

pub mod fp_curve;
pub mod ktree_solvers;
pub mod ntt_variance;

use fp_curve::{AffinePoint, CurveFp, SplitMix64};
use ktree_solvers::{
    solve_bsgs_plain, solve_cyclefree_pollard_rho_w16, solve_wagner_4tree, KTreeFilterMode,
};
use ntt_variance::{
    build_filter_labels, build_filter_labels_cached, compute_kernel_stats,
    direct_additive_joint_table, evaluate_jackknife_vs_exact, evaluate_quasigroup_and_mle,
    exact_additive_joint_table_ntt, exact_additive_joint_table_ntt_with_scratch,
    exact_planted_dlog_interval_joint_table,
    fold_quotient_joint_table, non_identity_additive_joint_table_from_full, ols_1d, ols_2d,
    optimal_ntt_len, CurveShaCache, FilterArm, JackknifeStats, KernelStats, NttPlan, NttScratch,
    QuasigroupMleStats,
};
use std::collections::HashMap;
use std::fs;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;
use std::time::Instant;

// Sealed domain salts matching `SEEDS.json` verbatim
pub const MASTER_SEED: u64 = 0x02B0_C4E7_2026_1223;
pub const DOM_POINT_SHUFFLE: u64 = 0x1111_02B0_2026_1223;
pub const DOM_ORBIT_SHUFFLE: u64 = 0x2222_02B0_2026_1223;
pub const DOM_JACKKNIFE_SAMPLER: u64 = 0x3333_02B0_2026_1223;
pub const DOM_KTREE_TARGETS_A: u64 = 0x4444_02B0_2026_1223;
pub const DOM_KTREE_TARGETS_A_PRIME: u64 = 0x5555_02B0_2026_1223;
pub const DOM_KTREE_LEAVES: u64 = 0x6666_02B0_2026_1223;
pub const DOM_POLLARD_RHO: u64 = 0x7777_02B0_2026_1223;

#[derive(Clone, Copy, Debug)]
pub struct SealedCurveRow {
    pub bits: u32,
    pub rep: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub gx: u64,
    pub gy: u64,
}

impl SealedCurveRow {
    pub fn to_curve(self) -> CurveFp {
        CurveFp {
            p: self.p,
            a: self.a,
            b: self.b,
            n: self.n,
            g: AffinePoint::new(self.gx, self.gy),
        }
    }
}

pub const STAGE0_FIXTURE: SealedCurveRow = SealedCurveRow {
    bits: 16,
    rep: 0,
    p: 65_539,
    a: 0,
    b: 11,
    n: 65_287,
    gx: 2,
    gy: 29_831,
};

pub const ANCHOR_12B: SealedCurveRow = SealedCurveRow {
    bits: 12,
    rep: 0,
    p: 4_093,
    a: 1,
    b: 22,
    n: 4_049,
    gx: 4,
    gy: 1_121,
};

pub const LADDER_13_TO_20B: [SealedCurveRow; 24] = [
    SealedCurveRow { bits: 13, rep: 0, p:     8_191, a: 1, b:  5, n:     8_053, gx: 0, gy:     789 },
    SealedCurveRow { bits: 13, rep: 1, p:     8_191, a: 1, b: 25, n:     8_117, gx: 0, gy:       5 },
    SealedCurveRow { bits: 13, rep: 2, p:     8_191, a: 1, b: 28, n:     8_317, gx: 2, gy:   1_857 },
    SealedCurveRow { bits: 14, rep: 0, p:    16_381, a: 1, b: 61, n:    16_361, gx: 1, gy:   3_303 },
    SealedCurveRow { bits: 14, rep: 1, p:    16_381, a: 1, b: 64, n:    16_631, gx: 0, gy:       8 },
    SealedCurveRow { bits: 14, rep: 2, p:    16_411, a: 1, b: 36, n:    16_657, gx: 0, gy:       6 },
    SealedCurveRow { bits: 15, rep: 0, p:    32_749, a: 1, b: 23, n:    32_653, gx: 1, gy:       5 },
    SealedCurveRow { bits: 15, rep: 1, p:    32_749, a: 1, b: 36, n:    33_049, gx: 0, gy:       6 },
    SealedCurveRow { bits: 15, rep: 2, p:    32_749, a: 1, b: 42, n:    32_783, gx: 0, gy:   8_024 },
    SealedCurveRow { bits: 16, rep: 0, p:    65_521, a: 1, b: 35, n:    65_761, gx: 0, gy:  22_627 },
    SealedCurveRow { bits: 16, rep: 1, p:    65_521, a: 1, b: 60, n:    65_699, gx: 0, gy:     512 },
    SealedCurveRow { bits: 16, rep: 2, p:    65_539, a: 1, b:  4, n:    65_423, gx: 0, gy:       2 },
    SealedCurveRow { bits: 17, rep: 0, p:   131_071, a: 1, b: 25, n:   131_101, gx: 0, gy:       5 },
    SealedCurveRow { bits: 17, rep: 1, p:   131_071, a: 1, b: 35, n:   130_829, gx: 0, gy:  44_072 },
    SealedCurveRow { bits: 17, rep: 2, p:   131_071, a: 1, b: 56, n:   131_059, gx: 0, gy:  20_040 },
    SealedCurveRow { bits: 18, rep: 0, p:   262_139, a: 1, b: 52, n:   261_439, gx: 3, gy:  12_728 },
    SealedCurveRow { bits: 18, rep: 1, p:   262_139, a: 1, b: 56, n:   262_399, gx: 1, gy:  97_485 },
    SealedCurveRow { bits: 18, rep: 2, p:   262_139, a: 1, b: 70, n:   261_973, gx: 2, gy:   2_048 },
    SealedCurveRow { bits: 19, rep: 0, p:   524_287, a: 1, b:  9, n:   524_369, gx: 0, gy:       3 },
    SealedCurveRow { bits: 19, rep: 1, p:   524_287, a: 1, b: 25, n:   525_209, gx: 0, gy:       5 },
    SealedCurveRow { bits: 19, rep: 2, p:   524_287, a: 1, b: 48, n:   525_257, gx: 1, gy:   5_120 },
    SealedCurveRow { bits: 20, rep: 0, p: 1_048_573, a: 1, b: 14, n: 1_048_193, gx: 1, gy:       4 },
    SealedCurveRow { bits: 20, rep: 1, p: 1_048_573, a: 1, b: 32, n: 1_047_043, gx: 3, gy: 498_887 },
    SealedCurveRow { bits: 20, rep: 2, p: 1_048_573, a: 1, b: 71, n: 1_048_387, gx: 0, gy: 102_123 },
];

pub const FIXED_M_GRID: [usize; 4] = [16, 32, 40, 64];

#[inline]
pub fn round_cbrt_p(p: u64) -> usize {
    ((p as f64).cbrt().round() as usize).max(4)
}

#[inline]
fn derive_seed(domain: u64, bits: u32, rep: usize, m: usize, tag: u64) -> u64 {
    let mut sm = SplitMix64::new(
        MASTER_SEED
            ^ domain
            ^ ((bits as u64) << 40)
            ^ ((rep as u64) << 28)
            ^ ((m as u64) << 12)
            ^ tag,
    );
    sm.next_u64()
}

pub fn read_peak_rss_kb() -> u64 {
    if let Ok(txt) = fs::read_to_string("/proc/self/status") {
        for line in txt.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(num_str) = rest.split_whitespace().next() {
                    if let Ok(val) = num_str.parse::<u64>() {
                        return val;
                    }
                }
            }
        }
    }
    0
}

// ---------------- High-Level Suite Data Structures ----------------

#[derive(Clone, Debug)]
pub struct Stage0ArmRecord {
    pub arm: &'static str,
    pub stats: KernelStats,
    pub non_identity_g: f64,
    pub non_identity_w: f64,
    pub quasi_mle: Option<QuasigroupMleStats>,
}

#[derive(Clone, Debug)]
pub struct LadderCellRecord {
    pub bits: u32,
    pub rep: usize,
    pub p: u64,
    pub n: u64,
    pub m_req: usize,
    pub is_operating_point: bool,
    pub arm: &'static str,
    pub stats: KernelStats,
    pub direct_verified: bool,
    pub quasi_mle: Option<QuasigroupMleStats>,
    pub jackknife: Option<JackknifeStats>,
}

#[derive(Clone, Debug)]
pub struct ArmScalingSummary {
    pub arm: &'static str,
    pub alpha_m: f64,
    pub se_alpha_m: f64,
    pub beta_p: f64,
    pub se_beta_p: f64,
    pub r2_2d: f64,
    pub gamma_w: Option<f64>,
    pub se_gamma_w: Option<f64>,
    pub gamma_mw: Option<f64>,
    pub se_gamma_mw: Option<f64>,
    pub a_eff: Option<f64>,
    pub a_eff_ci95_lo: Option<f64>,
    pub a_eff_ci95_hi: Option<f64>,
    pub mean_w_by_bits_op: Vec<(u32, f64)>,
    pub mean_g_by_bits_op: Vec<(u32, f64)>,
    pub mean_w_excess_xy_op: Vec<(u32, f64)>,
    pub mean_w_excess_even_op: Vec<(u32, f64)>,
}

#[derive(Clone, Debug)]
pub struct SolverBitRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub m_buckets: usize,
    pub l_size: usize,
    pub stream: &'static str,
    pub solver: &'static str,
    pub instances: usize,
    pub verified_count: usize,
    pub mean_ops30: f64,
    pub median_ops30: f64,
    pub mean_group_adds: f64,
    pub mean_rotations_or_batches: f64,
    pub mean_wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct SolverSlopeSummary {
    pub solver: &'static str,
    pub ops30_slope: f64,
    pub ops30_se: f64,
    pub ops30_ci95_lo: f64,
    pub ops30_ci95_hi: f64,
    pub group_adds_slope: f64,
    pub ratio_vs_rho_14b: f64,
    pub ratio_vs_rho_16b: f64,
    pub ratio_vs_rho_18b: f64,
    pub ratio_vs_rho_20b: f64,
}

#[derive(Clone, Debug)]
pub struct FullSuiteSummary {
    pub verdict: &'static str,
    pub falsifier_triggered: bool,
    pub stage0_windows_passed: bool,
    pub direct_12b_13b_mismatches: usize,
    pub stage0_arms: Vec<Stage0ArmRecord>,
    pub ladder_cells_count: usize,
    pub ladder_cells: Vec<LadderCellRecord>,
    pub arm_scaling: Vec<ArmScalingSummary>,
    pub solver_rows_canonical: Vec<SolverBitRow>,
    pub solver_slopes_canonical: Vec<SolverSlopeSummary>,
    pub solver_rows_diag_5_12: Vec<SolverBitRow>,
    pub solver_slopes_diag_5_12: Vec<SolverSlopeSummary>,
    pub total_ecdlp_solves: usize,
    pub total_ecdlp_verified: usize,
    pub elapsed_s: f64,
    pub peak_rss_kb: u64,
}

pub fn run_full_suite() -> FullSuiteSummary {
    let t_start = Instant::now();

    // =========================================================================
    // STAGE 0 + 12b DIRECT ANCHOR + 24-CURVE PRECOMP OVERLAPPED IN PARALLEL!
    // =========================================================================
    struct CurvePrecomp {
        row: SealedCurveRow,
        pts: Vec<AffinePoint>,
        sha_cache: CurveShaCache,
        l_ntt: usize,
        m_op: usize,
    }

    let (stage0_arms, direct_12b_mismatches, curves) = thread::scope(|outer| {
        let h_s0 = outer.spawn(|| {
            let s0_curve = STAGE0_FIXTURE.to_curve();
            let s0_pts = s0_curve.build_dlog_table();
            let s0_m = 40usize;
            let s0_arm_list = [
                FilterArm::IntervalX,
                FilterArm::ResidueX,
                FilterArm::Stage0Sha256StrX,
                FilterArm::ShaFeistelNull,
                FilterArm::MarginalShuffleNull,
                FilterArm::OrbitShuffleDiag,
                FilterArm::PlantedDlogIntervalPosCtrl,
                FilterArm::PlantedSelectiveB0PosCtrl,
            ];
            let s0_pts_ref = &s0_pts;
            let s0_l_ntt = optimal_ntt_len(s0_pts.len());
            let s0_plan = NttPlan::new(s0_l_ntt);
            let s0_plan_ref = &s0_plan;
            thread::scope(|scope| {
                let mut handles = Vec::with_capacity(s0_arm_list.len());
                for (a_idx, &arm) in s0_arm_list.iter().enumerate() {
                    handles.push(scope.spawn(move || {
                        let seed = derive_seed(DOM_POINT_SHUFFLE, 16, 99, s0_m, a_idx as u64);
                        let (h, m_eff) = build_filter_labels(arm, s0_pts_ref, s0_curve.p, s0_m, seed);
                        let (tab, den, sizes) = if arm == FilterArm::PlantedDlogIntervalPosCtrl {
                            exact_planted_dlog_interval_joint_table(h.len(), m_eff)
                        } else {
                            let mut scratch = NttScratch::default();
                            exact_additive_joint_table_ntt_with_scratch(&h, m_eff, s0_plan_ref, &mut scratch)
                        };
                        let stats = compute_kernel_stats(&tab, &den, &sizes);
                        let (ni_tab, ni_den) = non_identity_additive_joint_table_from_full(&tab, &h, m_eff);
                        let ni_stats = compute_kernel_stats(&ni_tab, &ni_den, &sizes);
                        let quasi_mle = if arm == FilterArm::IntervalX {
                            Some(evaluate_quasigroup_and_mle(
                                &h,
                                m_eff,
                                stats.winner_offset,
                                seed ^ 0xABCD,
                                2_000_000,
                            ))
                        } else {
                            None
                        };
                        Stage0ArmRecord {
                            arm: arm.as_str(),
                            stats,
                            non_identity_g: ni_stats.g,
                            non_identity_w: ni_stats.w,
                            quasi_mle,
                        }
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect::<Vec<_>>()
            })
        });

        let h_12b = outer.spawn(|| {
            let mut mism = 0usize;
            let c12 = ANCHOR_12B.to_curve();
            let pts12 = c12.build_dlog_table();
            for &m in &[16usize, 32, 40] {
                for &arm in &[
                    FilterArm::IntervalX,
                    FilterArm::ResidueX,
                    FilterArm::ShaFeistelNull,
                    FilterArm::PlantedDlogIntervalPosCtrl,
                ] {
                    let (h, m_eff) = build_filter_labels(arm, &pts12, c12.p, m, 0x12B0);
                    let (ntt_tab, _, _) = exact_additive_joint_table_ntt(&h, m_eff);
                    let dir_tab = direct_additive_joint_table(&h, m_eff);
                    if ntt_tab != dir_tab {
                        mism += 1;
                    }
                }
            }
            mism
        });

        let h_curves = outer.spawn(|| {
            let curve_order: Vec<usize> = (0..LADDER_13_TO_20B.len()).rev().collect();
            let precomp_slots: Vec<Mutex<Option<CurvePrecomp>>> = (0..LADDER_13_TO_20B.len())
                .map(|_| Mutex::new(None))
                .collect();
            let next_c = AtomicUsize::new(0);
            let order_ref = &curve_order;
            let slots_ref = &precomp_slots;
            thread::scope(|s| {
                for _ in 0..24usize {
                    s.spawn(|| loop {
                        let idx = next_c.fetch_add(1, Ordering::Relaxed);
                        if idx >= order_ref.len() {
                            break;
                        }
                        let c_idx = order_ref[idx];
                        let row = LADDER_13_TO_20B[c_idx];
                        let curve = row.to_curve();
                        let pts = curve.build_dlog_table();
                        let sha_cache = CurveShaCache::build_single_threaded(&pts);
                        let l_ntt = optimal_ntt_len(pts.len());
                        let m_op = round_cbrt_p(row.p);
                        *slots_ref[c_idx].lock().unwrap() = Some(CurvePrecomp {
                            row,
                            pts,
                            sha_cache,
                            l_ntt,
                            m_op,
                        });
                    });
                }
            });
            precomp_slots
                .into_iter()
                .map(|m| m.into_inner().unwrap().unwrap())
                .collect::<Vec<_>>()
        });

        (
            h_s0.join().unwrap(),
            h_12b.join().unwrap(),
            h_curves.join().unwrap(),
        )
    });
    let mut direct_12b_13b_mismatches = direct_12b_mismatches;

    let find_s0 = |name: &str| -> &Stage0ArmRecord {
        stage0_arms
            .iter()
            .find(|r| r.arm == name)
            .expect("missing Stage-0 arm")
    };
    let s0_int = find_s0("interval_x");
    let s0_res = find_s0("residue_x");
    let s0_sha_str = find_s0("sha256_str_x");
    let s0_plant = find_s0("planted_dlog_interval_posctrl");

    let stage0_windows_passed = (1.001..=1.004).contains(&s0_int.stats.m_delta_max)
        && (1.082..=1.086).contains(&s0_int.stats.g)
        && (1.001..=1.004).contains(&s0_res.stats.m_delta_max)
        && (1.082..=1.086).contains(&s0_res.stats.g)
        && (1.080..=1.084).contains(&s0_sha_str.stats.g)
        && (20.00..=20.03).contains(&s0_plant.stats.g);
    assert!(
        stage0_windows_passed,
        "Stage-0 calibration fixture missed H-ECDLP-2ade73 windows!"
    );

    let all_arms = [
        FilterArm::IntervalX,
        FilterArm::ResidueX,
        FilterArm::QuadCharSignedY,
        FilterArm::ShaFeistelNull,
        FilterArm::MarginalShuffleNull,
        FilterArm::PlantedDlogIntervalPosCtrl,
        FilterArm::ShaXEvenDiag,
        FilterArm::OrbitShuffleDiag,
        FilterArm::PlantedSelectiveB0PosCtrl,
    ];

    // Build shared `NttPlan` per unique `l_ntt` (`8` plans total!)
    let mut unique_ls: Vec<usize> = curves.iter().map(|c| c.l_ntt).collect();
    unique_ls.sort_unstable();
    unique_ls.dedup();
    let plan_map: HashMap<usize, NttPlan> = thread::scope(|s| {
        let handles: Vec<_> = unique_ls
            .iter()
            .map(|&l| s.spawn(move || (l, NttPlan::new(l))))
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    // Retain curve dlog tables for Part B Rep-0 curves (`14, 16, 18, 20`b)
    let mut rep0_dlog_lookup: HashMap<u32, HashMap<u64, u32>> = HashMap::new();
    for cp in &curves {
        if cp.row.rep == 0 && matches!(cp.row.bits, 14 | 16 | 18 | 20) {
            let mut map = HashMap::with_capacity(cp.pts.len());
            for (idx, pt) in cp.pts.iter().enumerate() {
                map.insert(pt.compressed_key(), idx as u32);
            }
            rep0_dlog_lookup.insert(cp.row.bits, map);
        }
    }

    // 2. Flatten all unique `(c_idx, m_req, arm_i)` kernel jobs (bundling M=64 -> fold 32, 16 & QuadChar 32 -> 16!)
    struct NttJob {
        c_idx: usize,
        m_req: usize,
        arm_i: usize,
        fold_32_16: bool,
        fold_16_only: bool,
        weight: u64,
    }
    let mut jobs: Vec<NttJob> = Vec::new();
    for (c_idx, cp) in curves.iter().enumerate() {
        let mut unique_ms = vec![64usize, 40, 32, 16];
        if !unique_ms.contains(&cp.m_op) {
            unique_ms.push(cp.m_op);
        }
        for (arm_i, &arm) in all_arms.iter().enumerate() {
            let is_quotient = matches!(
                arm,
                FilterArm::ResidueX | FilterArm::ShaFeistelNull | FilterArm::ShaXEvenDiag
            );
            for &m_req in &unique_ms {
                if arm == FilterArm::QuadCharSignedY {
                    if m_req != 32 {
                        continue; // M=16 folds directly from M=32 since h_16 == h_32 mod 16!
                    }
                    jobs.push(NttJob {
                        c_idx,
                        m_req: 32,
                        arm_i,
                        fold_32_16: false,
                        fold_16_only: true,
                        weight: (cp.l_ntt as u64) * 32 * 32,
                    });
                    continue;
                }
                if is_quotient && (m_req == 32 || m_req == 16) {
                    continue; // Folded directly from m_req == 64!
                }
                let weight = if arm == FilterArm::PlantedDlogIntervalPosCtrl {
                    1
                } else {
                    (cp.l_ntt as u64) * (m_req as u64) * (m_req as u64)
                };
                jobs.push(NttJob {
                    c_idx,
                    m_req,
                    arm_i,
                    fold_32_16: is_quotient && m_req == 64,
                    fold_16_only: false,
                    weight,
                });
            }
        }
    }
    // Schedule heaviest `20b M=102` NTTs first for zero straggler tail!
    jobs.sort_by_key(|a| std::cmp::Reverse(a.weight));

    // 3. Zero-barrier memory-tiered 48-worker lock-free pool (0 inner thread::scope barriers, 0 stripes_buf copies!):
    //    Workers `0..13` start on `t0` (21 jobs, 1.71 GiB -> 22.2 GiB), then steal `t1 -> t2 -> t3`.
    //    Workers `13..18` start on `t1` (21 jobs, 1.07 GiB -> +5.3 GiB), then steal `t2 -> t3`.
    //    Workers `18..32` start on `t2` (78 jobs, 0.54..0.67 GiB -> +9.0 GiB), then steal `t3`.
    //    Workers `32..48` drain `t3` (648 jobs, <= 0.34 GiB -> +4.0 GiB). Peak RSS <= 38 GiB, 0 swaps!
    let mut tier0: Vec<NttJob> = Vec::new();
    let mut tier1: Vec<NttJob> = Vec::new();
    let mut tier2: Vec<NttJob> = Vec::new();
    let mut tier3: Vec<NttJob> = Vec::new();
    for j in jobs {
        let buf_elems = curves[j.c_idx].l_ntt * j.m_req;
        if all_arms[j.arm_i] == FilterArm::PlantedDlogIntervalPosCtrl {
            tier3.push(j);
        } else if buf_elems > 140_000_000 {
            tier0.push(j); // 20b M=102 -> 21 jobs (1.71 GiB)
        } else if buf_elems > 90_000_000 {
            tier1.push(j); // 20b M=64 -> 21 jobs (1.07 GiB)
        } else if buf_elems > 45_000_000 {
            tier2.push(j); // 0.54..0.67 GiB -> 78 jobs
        } else {
            tier3.push(j); // <= 0.34 GiB -> 648 jobs
        }
    }

    type StatsKey = (usize, usize, usize);
    type StatsVal = (KernelStats, bool);
    let stats_results: Mutex<HashMap<StatsKey, StatsVal>> =
        Mutex::new(HashMap::with_capacity(24 * 5 * 9));
    let mismatch_counter = AtomicUsize::new(0);
    {
        let next_t0 = AtomicUsize::new(0);
        let next_t1 = AtomicUsize::new(0);
        let next_t2 = AtomicUsize::new(0);
        let next_t3 = AtomicUsize::new(0);
        let t0_ref = &tier0;
        let t1_ref = &tier1;
        let t2_ref = &tier2;
        let t3_ref = &tier3;
        let curves_ref = &curves;
        let plans_ref = &plan_map;
        let all_arms_ref = &all_arms;
        let stats_ref = &stats_results;
        let mismatch_ref = &mismatch_counter;
        let workers = 68usize;

        thread::scope(|s| {
            for w_id in 0..workers {
                let next_t0_ref = &next_t0;
                let next_t1_ref = &next_t1;
                let next_t2_ref = &next_t2;
                let next_t3_ref = &next_t3;
                s.spawn(move || {
                    let mut scratch = NttScratch::default();
                    let mut local_out: Vec<(StatsKey, StatsVal)> = Vec::new();
                    let run_one = |job: &NttJob,
                                   scratch: &mut NttScratch,
                                   local_out: &mut Vec<(StatsKey, StatsVal)>| {
                        let cp = &curves_ref[job.c_idx];
                        let arm = all_arms_ref[job.arm_i];
                        let dom = if arm == FilterArm::OrbitShuffleDiag {
                            DOM_ORBIT_SHUFFLE
                        } else {
                            DOM_POINT_SHUFFLE
                        };
                        let seed =
                            derive_seed(dom, cp.row.bits, cp.row.rep, job.m_req, job.arm_i as u64);

                        let (tab, den, sizes) = if arm == FilterArm::PlantedDlogIntervalPosCtrl {
                            exact_planted_dlog_interval_joint_table(cp.pts.len(), job.m_req)
                        } else {
                            let (hv, mef) = build_filter_labels_cached(
                                arm,
                                &cp.pts,
                                cp.row.p,
                                job.m_req,
                                seed,
                                Some(&cp.sha_cache),
                            );
                            let plan = &plans_ref[&cp.l_ntt];
                            exact_additive_joint_table_ntt_with_scratch(&hv, mef, plan, scratch)
                        };

                        let mut direct_ver = false;
                        if cp.row.bits == 13 && cp.row.rep == 0 && job.m_req == 16 {
                            let (hv, mef) = build_filter_labels_cached(
                                arm,
                                &cp.pts,
                                cp.row.p,
                                16,
                                seed,
                                Some(&cp.sha_cache),
                            );
                            let dir = direct_additive_joint_table(&hv, mef);
                            if tab != dir {
                                mismatch_ref.fetch_add(1, Ordering::Relaxed);
                            }
                            direct_ver = true;
                        }
                        let st = compute_kernel_stats(&tab, &den, &sizes);
                        local_out.push(((job.c_idx, job.m_req, job.arm_i), (st, direct_ver)));

                        if job.fold_32_16 && sizes.len() == 64 {
                            for &m_sm in &[32usize, 16usize] {
                                let (t_sm, d_sm, s_sm) =
                                    fold_quotient_joint_table(&tab, &sizes, m_sm);
                                let mut dv_sm = false;
                                if cp.row.bits == 13 && cp.row.rep == 0 && m_sm == 16 {
                                    let seed16 = derive_seed(
                                        dom,
                                        cp.row.bits,
                                        cp.row.rep,
                                        16,
                                        job.arm_i as u64,
                                    );
                                    let (hv16, mef16) = build_filter_labels_cached(
                                        arm,
                                        &cp.pts,
                                        cp.row.p,
                                        16,
                                        seed16,
                                        Some(&cp.sha_cache),
                                    );
                                    let dir16 = direct_additive_joint_table(&hv16, mef16);
                                    if t_sm != dir16 {
                                        mismatch_ref.fetch_add(1, Ordering::Relaxed);
                                    }
                                    dv_sm = true;
                                }
                                let st_sm = compute_kernel_stats(&t_sm, &d_sm, &s_sm);
                                local_out.push(((job.c_idx, m_sm, job.arm_i), (st_sm, dv_sm)));
                            }
                        } else if job.fold_16_only && sizes.len() == 32 {
                            let (t_sm, d_sm, s_sm) = fold_quotient_joint_table(&tab, &sizes, 16);
                            let mut dv_sm = false;
                            if cp.row.bits == 13 && cp.row.rep == 0 {
                                let seed16 = derive_seed(
                                    dom,
                                    cp.row.bits,
                                    cp.row.rep,
                                    16,
                                    job.arm_i as u64,
                                );
                                let (hv16, mef16) = build_filter_labels_cached(
                                    arm,
                                    &cp.pts,
                                    cp.row.p,
                                    16,
                                    seed16,
                                    Some(&cp.sha_cache),
                                );
                                let dir16 = direct_additive_joint_table(&hv16, mef16);
                                if t_sm != dir16 {
                                    mismatch_ref.fetch_add(1, Ordering::Relaxed);
                                }
                                dv_sm = true;
                            }
                            let st_sm = compute_kernel_stats(&t_sm, &d_sm, &s_sm);
                            local_out.push(((job.c_idx, 16, job.arm_i), (st_sm, dv_sm)));
                        }
                    };

                    if w_id < 12 {
                        loop {
                            let i = next_t0_ref.fetch_add(1, Ordering::Relaxed);
                            if i >= t0_ref.len() { break; }
                            run_one(&t0_ref[i], &mut scratch, &mut local_out);
                        }
                    }
                    if w_id < 18 {
                        loop {
                            let i = next_t1_ref.fetch_add(1, Ordering::Relaxed);
                            if i >= t1_ref.len() { break; }
                            run_one(&t1_ref[i], &mut scratch, &mut local_out);
                        }
                    }
                    if w_id < 36 {
                        loop {
                            let i = next_t2_ref.fetch_add(1, Ordering::Relaxed);
                            if i >= t2_ref.len() { break; }
                            run_one(&t2_ref[i], &mut scratch, &mut local_out);
                        }
                    }
                    loop {
                        let i = next_t3_ref.fetch_add(1, Ordering::Relaxed);
                        if i >= t3_ref.len() { break; }
                        run_one(&t3_ref[i], &mut scratch, &mut local_out);
                    }
                    let mut guard = stats_ref.lock().unwrap();
                    for (k, v) in local_out {
                        guard.insert(k, v);
                    }
                });
            }
        });
    }
    direct_12b_13b_mismatches += mismatch_counter.load(Ordering::Relaxed);
    let stats_map = stats_results.into_inner().unwrap();

    // 4. Run the 8 Rep-0 IntervalX operating-point quasigroup/MLE & jackknife anchors in parallel!
    let anchor_indices: Vec<usize> = curves
        .iter()
        .enumerate()
        .filter(|(_, cp)| cp.row.rep == 0)
        .map(|(idx, _)| idx)
        .collect();
    let anchor_results: HashMap<usize, (QuasigroupMleStats, Option<JackknifeStats>)> = {
        let curves_ref = &curves;
        let stats_ref = &stats_map;
        thread::scope(|s| {
            let handles: Vec<_> = anchor_indices
                .iter()
                .map(|&c_idx| {
                    s.spawn(move || {
                        let cp = &curves_ref[c_idx];
                        let seed = derive_seed(DOM_POINT_SHUFFLE, cp.row.bits, 0, cp.m_op, 0);
                        let (hv, mef) = build_filter_labels_cached(
                            FilterArm::IntervalX,
                            &cp.pts,
                            cp.row.p,
                            cp.m_op,
                            seed,
                            Some(&cp.sha_cache),
                        );
                        let (st, _) = &stats_ref[&(c_idx, cp.m_op, 0)];
                        let qm = evaluate_quasigroup_and_mle(
                            &hv,
                            mef,
                            st.winner_offset,
                            derive_seed(DOM_JACKKNIFE_SAMPLER, cp.row.bits, 0, cp.m_op, 0x55),
                            1_000_000,
                        );
                        let jk = if cp.row.bits >= 16 {
                            Some(evaluate_jackknife_vs_exact(
                                &hv,
                                mef,
                                st.winner_offset,
                                st.w,
                                2_000_000,
                                20,
                                derive_seed(DOM_JACKKNIFE_SAMPLER, cp.row.bits, 0, cp.m_op, 0x99),
                            ))
                        } else {
                            None
                        };
                        (c_idx, (qm, jk))
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        })
    };

    // 5. Assemble deterministic `ladder_cells` and `rep0_winner_bucket` in exact canonical order!
    let mut ladder_cells = Vec::new();
    let mut rep0_winner_bucket: HashMap<u32, (usize, usize)> = HashMap::new();
    for (c_idx, cp) in curves.iter().enumerate() {
        let m_schedules: Vec<(usize, bool)> =
            vec![(64, false), (40, false), (32, false), (16, false), (cp.m_op, true)];
        for &(m_req, is_op) in &m_schedules {
            for (arm_i, &arm) in all_arms.iter().enumerate() {
                if arm == FilterArm::QuadCharSignedY && (is_op || (m_req != 16 && m_req != 32)) {
                    continue;
                }
                let (stats, direct_verified) = stats_map[&(c_idx, m_req, arm_i)].clone();
                if cp.row.rep == 0
                    && is_op
                    && arm == FilterArm::IntervalX
                    && matches!(cp.row.bits, 14 | 16 | 18 | 20)
                {
                    rep0_winner_bucket
                        .insert(cp.row.bits, (stats.winner_offset, stats.winner_target_bucket));
                }
                let (quasi_mle, jackknife) = if cp.row.rep == 0 && is_op && arm == FilterArm::IntervalX {
                    let (qm, jk) = anchor_results[&c_idx].clone();
                    (Some(qm), jk)
                } else {
                    (None, None)
                };
                ladder_cells.push(LadderCellRecord {
                    bits: cp.row.bits,
                    rep: cp.row.rep,
                    p: cp.row.p,
                    n: cp.row.n,
                    m_req,
                    is_operating_point: is_op,
                    arm: arm.as_str(),
                    stats,
                    direct_verified: direct_verified && !is_op,
                    quasi_mle,
                    jackknife,
                });
            }
        }
    }
    assert_eq!(direct_12b_13b_mismatches, 0, "12b/13b direct vs NTT mismatch!");

    // Build lookup of null W at operating points `(bits, rep)` for excess calculation
    let mut null_xy_op: HashMap<(u32, usize), f64> = HashMap::new();
    let mut null_even_op: HashMap<(u32, usize), f64> = HashMap::new();
    for cell in &ladder_cells {
        if cell.is_operating_point && cell.arm == "sha_feistel_null" {
            null_xy_op.insert((cell.bits, cell.rep), cell.stats.w);
        }
        if cell.is_operating_point && cell.arm == "sha_x_even_diag" {
            null_even_op.insert((cell.bits, cell.rep), cell.stats.w);
        }
    }

    // Fit 2D and 1D scaling regressions across arms
    let mut arm_scaling = Vec::new();
    for &arm in &all_arms {
        let arm_name = arm.as_str();
        let mut ln_ms = Vec::new();
        let mut ln_ps = Vec::new();
        let mut ln_ws = Vec::new();

        for cell in &ladder_cells {
            if !cell.is_operating_point && cell.arm == arm_name && cell.stats.w > 0.0 {
                ln_ms.push((cell.stats.m_eff as f64).ln());
                ln_ps.push((cell.p as f64).ln());
                ln_ws.push(cell.stats.w.ln());
            }
        }
        let fit2d = ols_2d(&ln_ms, &ln_ps, &ln_ws);

        // Operating-point 1D fit across `13..20`b (`24` curves) if the arm runs at `M = round(p^{1/3})`
        let mut op_ln_p = Vec::new();
        let mut op_ln_w = Vec::new();
        let mut op_ln_mw = Vec::new();
        let mut mean_w_by_bits_op = Vec::new();
        let mut mean_g_by_bits_op = Vec::new();
        let mut mean_w_excess_xy_op = Vec::new();
        let mut mean_w_excess_even_op = Vec::new();

        if arm != FilterArm::QuadCharSignedY {
            for b in 13..=20 {
                let mut sum_w = 0.0f64;
                let mut sum_g = 0.0f64;
                let mut sum_ex_xy = 0.0f64;
                let mut sum_ex_ev = 0.0f64;
                let mut cnt = 0usize;
                for cell in &ladder_cells {
                    if cell.is_operating_point && cell.bits == b && cell.arm == arm_name {
                        op_ln_p.push((cell.p as f64).ln());
                        op_ln_w.push(cell.stats.w.max(1e-18).ln());
                        op_ln_mw.push(((cell.stats.m_eff as f64) * cell.stats.w.max(1e-18)).ln());
                        sum_w += cell.stats.w;
                        sum_g += cell.stats.g;
                        let n_xy = *null_xy_op.get(&(cell.bits, cell.rep)).unwrap_or(&0.0);
                        let n_ev = *null_even_op.get(&(cell.bits, cell.rep)).unwrap_or(&0.0);
                        sum_ex_xy += (cell.stats.w - n_xy).max(0.0);
                        sum_ex_ev += (cell.stats.w - n_ev).max(0.0);
                        cnt += 1;
                    }
                }
                let cf = cnt as f64;
                mean_w_by_bits_op.push((b, sum_w / cf));
                mean_g_by_bits_op.push((b, sum_g / cf));
                mean_w_excess_xy_op.push((b, sum_ex_xy / cf));
                mean_w_excess_even_op.push((b, sum_ex_ev / cf));
            }
            let fit_w = ols_1d(&op_ln_p, &op_ln_w);
            let fit_mw = ols_1d(&op_ln_p, &op_ln_mw);
            let a_eff = 3.0 * fit_mw.slope + 0.5;
            let a_eff_se = 3.0 * fit_mw.se_slope;
            arm_scaling.push(ArmScalingSummary {
                arm: arm_name,
                alpha_m: fit2d.alpha_m,
                se_alpha_m: fit2d.se_alpha_m,
                beta_p: fit2d.beta_p,
                se_beta_p: fit2d.se_beta_p,
                r2_2d: fit2d.r2,
                gamma_w: Some(fit_w.slope),
                se_gamma_w: Some(fit_w.se_slope),
                gamma_mw: Some(fit_mw.slope),
                se_gamma_mw: Some(fit_mw.se_slope),
                a_eff: Some(a_eff),
                a_eff_ci95_lo: Some(a_eff - 1.96 * a_eff_se),
                a_eff_ci95_hi: Some(a_eff + 1.96 * a_eff_se),
                mean_w_by_bits_op,
                mean_g_by_bits_op,
                mean_w_excess_xy_op,
                mean_w_excess_even_op,
            });
        } else {
            // For `quad_char_signed_y` (M in {16, 32}, 24 curves x 2 tuple widths = 48 cells),
            // fit `ln(W / M)` vs `ln p` (normalizing the combinatorial linear-M baseline `W ~ M / p`),
            // yielding `beta_p_norm` with 46 degrees of freedom across the full 128x `p`-ladder!
            let mut norm_ln_p = Vec::new();
            let mut norm_ln_wm = Vec::new();
            for cell in &ladder_cells {
                if !cell.is_operating_point && cell.arm == arm_name && cell.stats.w > 0.0 {
                    norm_ln_p.push((cell.p as f64).ln());
                    norm_ln_wm.push((cell.stats.w / (cell.stats.m_eff as f64)).ln());
                }
            }
            let fit_norm = ols_1d(&norm_ln_p, &norm_ln_wm);
            let gamma_w_imp = 1.0 / 3.0 + fit_norm.slope;
            let gamma_mw_imp = 2.0 / 3.0 + fit_norm.slope;
            let se_gmw = fit_norm.se_slope;
            let a_eff = 3.0 * gamma_mw_imp + 0.5;
            let a_eff_se = 3.0 * se_gmw;
            for b in 13..=20 {
                let mut sw = 0.0f64;
                let mut sg = 0.0f64;
                let mut cnt = 0usize;
                for cell in &ladder_cells {
                    if !cell.is_operating_point
                        && cell.bits == b
                        && cell.m_req == 32
                        && cell.arm == arm_name
                    {
                        sw += cell.stats.w;
                        sg += cell.stats.g;
                        cnt += 1;
                    }
                }
                mean_w_by_bits_op.push((b, sw / (cnt as f64)));
                mean_g_by_bits_op.push((b, sg / (cnt as f64)));
            }
            arm_scaling.push(ArmScalingSummary {
                arm: arm_name,
                alpha_m: fit2d.alpha_m,
                se_alpha_m: fit2d.se_alpha_m,
                beta_p: fit2d.beta_p,
                se_beta_p: fit2d.se_beta_p,
                r2_2d: fit2d.r2,
                gamma_w: Some(gamma_w_imp),
                se_gamma_w: Some(se_gmw),
                gamma_mw: Some(gamma_mw_imp),
                se_gamma_mw: Some(se_gmw),
                a_eff: Some(a_eff),
                a_eff_ci95_lo: Some(a_eff - 1.96 * a_eff_se),
                a_eff_ci95_hi: Some(a_eff + 1.96 * a_eff_se),
                mean_w_by_bits_op,
                mean_g_by_bits_op,
                mean_w_excess_xy_op,
                mean_w_excess_even_op,
            });
        }
    }

    // =========================================================================
    // PART B: End-to-End 4-List Wagner k-Tree ECDLP Benchmark (14b, 16b, 18b, 20b)
    // =========================================================================
    let bench_bits = [14u32, 16, 18, 20];
    let streams = [("A", DOM_KTREE_TARGETS_A), ("A_prime", DOM_KTREE_TARGETS_A_PRIME)];
    let mut solver_rows_canonical = Vec::new();
    let mut solver_rows_diag_5_12 = Vec::new();
    let mut total_ecdlp_solves = 0usize;
    let mut total_ecdlp_verified = 0usize;

    let run_solver_panel = |is_diag_5_12: bool,
                            out_rows: &mut Vec<SolverBitRow>,
                            tot_solves: &mut usize,
                            tot_verif: &mut usize| {
        for &bits in &bench_bits {
            let curve_row = LADDER_13_TO_20B
                .iter()
                .copied()
                .find(|r| r.bits == bits && r.rep == 0)
                .expect("missing Rep 0 curve");
            let curve = curve_row.to_curve();
            let dlog_map = rep0_dlog_lookup.get(&bits).expect("missing dlog map");
            let &(win_off, win_c) = rep0_winner_bucket.get(&bits).expect("missing winner bucket");

            let (m_buckets, l_size, inst_per_stream) = if !is_diag_5_12 {
                let m = ((curve.n as f64).cbrt().round() as usize).max(4);
                let l = ((2.0 * (curve.n as f64).cbrt()).ceil() as usize).max(8);
                (m, l, 24usize)
            } else {
                let m = ((curve.n as f64).powf(0.25).round() as usize).max(4);
                let l = ((0.75 * (curve.n as f64).powf(5.0 / 12.0)).ceil() as usize).max(8);
                (m, l, 8usize)
            };

            for &(stream_name, stream_dom) in &streams {
                let mut t_rng = SplitMix64::new(derive_seed(
                    stream_dom,
                    bits,
                    0,
                    m_buckets,
                    is_diag_5_12 as u64,
                ));
                let mut targets: Vec<(u64, AffinePoint)> = Vec::with_capacity(inst_per_stream);
                for _ in 0..inst_per_stream {
                    let k_star = 1 + t_rng.next_bounded(curve.n - 1);
                    let q_pt = curve.scalar_mul_uncounted(curve.g, k_star);
                    targets.push((k_star, q_pt));
                }

                let solver_names = [
                    "wagner_4tree_interval_x",
                    "wagner_4tree_planted_dlog",
                    "bsgs_plain",
                    "cyclefree_pollard_rho_w16",
                ];

                for (s_idx, &s_name) in solver_names.iter().enumerate() {
                    // Run all `inst_per_stream` independent instances in parallel across threads!
                    let targets_ref = &targets;
                    let outcomes: Vec<_> = thread::scope(|scope| {
                        let mut handles = Vec::with_capacity(inst_per_stream);
                        for (inst_i, &(k_true, q_pt)) in targets_ref.iter().enumerate() {
                            let inst_seed = derive_seed(
                                if s_idx == 3 { DOM_POLLARD_RHO } else { DOM_KTREE_LEAVES },
                                bits,
                                inst_i,
                                m_buckets,
                                ((s_idx as u64) << 8) ^ (stream_dom & 0xFF) ^ ((is_diag_5_12 as u64) << 16),
                            );
                            handles.push(scope.spawn(move || {
                                let out = match s_idx {
                                    0 => solve_wagner_4tree(
                                        &curve,
                                        q_pt,
                                        KTreeFilterMode::IntervalX {
                                            winner_offset: if is_diag_5_12 { 0 } else { win_off },
                                            winner_target_bucket: if is_diag_5_12 {
                                                m_buckets / 2
                                            } else {
                                                win_c
                                            },
                                        },
                                        None,
                                        l_size,
                                        m_buckets,
                                        128,
                                        32_768,
                                        inst_seed,
                                    ),
                                    1 => solve_wagner_4tree(
                                        &curve,
                                        q_pt,
                                        KTreeFilterMode::PlantedDlog,
                                        Some(dlog_map),
                                        l_size,
                                        m_buckets,
                                        128,
                                        32_768,
                                        inst_seed,
                                    ),
                                    2 => solve_bsgs_plain(&curve, q_pt),
                                    _ => solve_cyclefree_pollard_rho_w16(&curve, q_pt, 16, 64, inst_seed),
                                };
                                assert!(
                                    out.verified && out.k_recovered == k_true,
                                    "ECDLP recovery failure on solver={s_name} bits={bits} inst={inst_i}: got {} expected {k_true}",
                                    out.k_recovered
                                );
                                out
                            }));
                        }
                        handles.into_iter().map(|h| h.join().unwrap()).collect()
                    });

                    let cnt = outcomes.len();
                    *tot_solves += cnt;
                    let verif = outcomes.iter().filter(|o| o.verified).count();
                    *tot_verif += verif;

                    let mut ops30_vec: Vec<f64> =
                        outcomes.iter().map(|o| o.ops.ops30() as f64).collect();
                    ops30_vec.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    let median_ops30 = if cnt % 2 == 1 {
                        ops30_vec[cnt / 2]
                    } else {
                        0.5 * (ops30_vec[cnt / 2 - 1] + ops30_vec[cnt / 2])
                    };
                    let cf = cnt as f64;
                    let mean_ops30 = ops30_vec.iter().sum::<f64>() / cf;
                    let mean_group_adds =
                        outcomes.iter().map(|o| o.group_adds as f64).sum::<f64>() / cf;
                    let mean_rot = outcomes
                        .iter()
                        .map(|o| o.rotations_or_batches as f64)
                        .sum::<f64>()
                        / cf;
                    let mean_wall_ms =
                        outcomes.iter().map(|o| (o.wall_us as f64) / 1000.0).sum::<f64>() / cf;

                    out_rows.push(SolverBitRow {
                        bits,
                        p: curve.p,
                        n: curve.n,
                        m_buckets,
                        l_size,
                        stream: stream_name,
                        solver: s_name,
                        instances: cnt,
                        verified_count: verif,
                        mean_ops30,
                        median_ops30,
                        mean_group_adds,
                        mean_rotations_or_batches: mean_rot,
                        mean_wall_ms,
                    });
                }
            }
        }
    };

    run_solver_panel(
        false,
        &mut solver_rows_canonical,
        &mut total_ecdlp_solves,
        &mut total_ecdlp_verified,
    );
    run_solver_panel(
        true,
        &mut solver_rows_diag_5_12,
        &mut total_ecdlp_solves,
        &mut total_ecdlp_verified,
    );

    let summarize_solver_slopes = |rows: &[SolverBitRow]| -> Vec<SolverSlopeSummary> {
        let solver_names = [
            "wagner_4tree_interval_x",
            "wagner_4tree_planted_dlog",
            "bsgs_plain",
            "cyclefree_pollard_rho_w16",
        ];
        let mut rho_by_bits = HashMap::new();
        for &b in &bench_bits {
            let sub: Vec<&SolverBitRow> = rows
                .iter()
                .filter(|r| r.bits == b && r.solver == "cyclefree_pollard_rho_w16")
                .collect();
            let mean_rho = sub.iter().map(|r| r.mean_ops30).sum::<f64>() / (sub.len() as f64);
            rho_by_bits.insert(b, mean_rho);
        }

        let mut out = Vec::new();
        for &s_name in &solver_names {
            let mut ln_ns = Vec::new();
            let mut ln_ops = Vec::new();
            let mut ln_adds = Vec::new();
            let mut ratios = [0.0f64; 4];
            for (bi, &b) in bench_bits.iter().enumerate() {
                let sub: Vec<&SolverBitRow> = rows
                    .iter()
                    .filter(|r| r.bits == b && r.solver == s_name)
                    .collect();
                for r in &sub {
                    ln_ns.push((r.n as f64).ln());
                    ln_ops.push(r.mean_ops30.ln());
                    ln_adds.push(r.mean_group_adds.ln());
                }
                let mean_s = sub.iter().map(|r| r.mean_ops30).sum::<f64>() / (sub.len() as f64);
                ratios[bi] = mean_s / rho_by_bits[&b];
            }
            let fit_ops = ols_1d(&ln_ns, &ln_ops);
            let fit_adds = ols_1d(&ln_ns, &ln_adds);
            out.push(SolverSlopeSummary {
                solver: s_name,
                ops30_slope: fit_ops.slope,
                ops30_se: fit_ops.se_slope,
                ops30_ci95_lo: fit_ops.ci95_lo,
                ops30_ci95_hi: fit_ops.ci95_hi,
                group_adds_slope: fit_adds.slope,
                ratio_vs_rho_14b: ratios[0],
                ratio_vs_rho_16b: ratios[1],
                ratio_vs_rho_18b: ratios[2],
                ratio_vs_rho_20b: ratios[3],
            });
        }
        out
    };

    let solver_slopes_canonical = summarize_solver_slopes(&solver_rows_canonical);
    let solver_slopes_diag_5_12 = summarize_solver_slopes(&solver_rows_diag_5_12);

    // =========================================================================
    // FROZEN FALSIFIER & DECISION GATE EVALUATION
    // =========================================================================
    let get_arm_scale = |name: &str| -> &ArmScalingSummary {
        arm_scaling.iter().find(|a| a.arm == name).unwrap()
    };
    let sc_int = get_arm_scale("interval_x");
    let sc_res = get_arm_scale("residue_x");
    let sc_qc = get_arm_scale("quad_char_signed_y");

    let max_a_eff = sc_int
        .a_eff
        .unwrap()
        .max(sc_res.a_eff.unwrap())
        .max(sc_qc.a_eff.unwrap());
    let max_ci95_hi = sc_int
        .a_eff_ci95_hi
        .unwrap()
        .max(sc_res.a_eff_ci95_hi.unwrap())
        .max(sc_qc.a_eff_ci95_hi.unwrap());

    // Positive-control ratios at 20b operating point
    let mut v_unif_plant_20b = 0.0f64;
    let mut v_unif_null_20b = 0.0f64;
    let mut w_sel_20b = 0.0f64;
    let mut w_null_20b = 0.0f64;
    let mut quasi_g_20b = 0.0f64;
    for cell in &ladder_cells {
        if cell.is_operating_point && cell.bits == 20 {
            match cell.arm {
                "planted_dlog_interval_posctrl" => v_unif_plant_20b += cell.stats.v_unif / 3.0,
                "sha_feistel_null" => {
                    v_unif_null_20b += cell.stats.v_unif / 3.0;
                    w_null_20b += cell.stats.w / 3.0;
                }
                "planted_selective_b0_posctrl" => w_sel_20b += cell.stats.w / 3.0,
                "interval_x" => {
                    if let Some(qm) = &cell.quasi_mle {
                        quasi_g_20b = qm.g_quasi;
                    }
                }
                _ => {}
            }
        }
    }
    let posctrl_v_unif_ratio_20b = v_unif_plant_20b / v_unif_null_20b.max(1e-18);
    let posctrl_sel_w_ratio_20b = w_sel_20b / w_null_20b.max(1e-18);

    let sl_int = solver_slopes_canonical
        .iter()
        .find(|s| s.solver == "wagner_4tree_interval_x")
        .unwrap();
    let sl_plant = solver_slopes_canonical
        .iter()
        .find(|s| s.solver == "wagner_4tree_planted_dlog")
        .unwrap();

    let small_w_confirmed = stage0_windows_passed
        && direct_12b_13b_mismatches == 0
        && total_ecdlp_verified == total_ecdlp_solves
        && max_a_eff < 0.05
        && max_ci95_hi < 0.50
        && quasi_g_20b <= 1.50
        && posctrl_v_unif_ratio_20b > 100.0
        && posctrl_sel_w_ratio_20b > 50.0
        && sl_int.ratio_vs_rho_20b > 50.0
        && sl_plant.ratio_vs_rho_20b < 1.0
        && sl_plant.ops30_slope < 0.42;

    let (verdict, falsifier_triggered) = if small_w_confirmed {
        ("SMALL-W-CONFIRMED-KTREE-BARRIER-CLOSED", false)
    } else {
        ("FALSIFIER-LARGE-W-OR-SUBRHO-COORDINATE-FILTER", true)
    };

    FullSuiteSummary {
        verdict,
        falsifier_triggered,
        stage0_windows_passed,
        direct_12b_13b_mismatches,
        stage0_arms,
        ladder_cells_count: ladder_cells.len(),
        ladder_cells,
        arm_scaling,
        solver_rows_canonical,
        solver_slopes_canonical,
        solver_rows_diag_5_12,
        solver_slopes_diag_5_12,
        total_ecdlp_solves,
        total_ecdlp_verified,
        elapsed_s: t_start.elapsed().as_secs_f64(),
        peak_rss_kb: read_peak_rss_kb(),
    }
}

pub fn render_measurements_json(s: &FullSuiteSummary) -> String {
    let mut out = String::with_capacity(65_536);
    out.push_str("{\n");
    out.push_str("  \"experiment_id\": \"PRIME-O2-BUCKET-VARIANCE-KTREE-20261223\",\n");
    out.push_str(&format!("  \"verdict\": \"{}\",\n", s.verdict));
    out.push_str(&format!("  \"falsifier_triggered\": {},\n", s.falsifier_triggered));
    out.push_str(&format!("  \"stage0_windows_passed\": {},\n", s.stage0_windows_passed));
    out.push_str(&format!(
        "  \"direct_12b_13b_mismatches\": {},\n",
        s.direct_12b_13b_mismatches
    ));
    out.push_str(&format!("  \"ladder_cells_count\": {},\n", s.ladder_cells_count));
    out.push_str(&format!("  \"total_ecdlp_solves\": {},\n", s.total_ecdlp_solves));
    out.push_str(&format!("  \"total_ecdlp_verified\": {},\n", s.total_ecdlp_verified));
    out.push_str(&format!("  \"elapsed_s\": {:.6},\n", s.elapsed_s));
    out.push_str(&format!("  \"peak_rss_kb\": {},\n", s.peak_rss_kb));

    // Stage 0 arms
    out.push_str("  \"stage0_fixture\": {\n");
    out.push_str("    \"p\": 65539, \"a\": 0, \"b\": 11, \"n\": 65287, \"m\": 40,\n");
    out.push_str("    \"arms\": [\n");
    for (i, r) in s.stage0_arms.iter().enumerate() {
        let comma = if i + 1 == s.stage0_arms.len() { "" } else { "," };
        let qm_str = if let Some(qm) = &r.quasi_mle {
            format!(
                "{{\"exact\":{},\"pairs\":{},\"m_delta_mle\":{:.6},\"g_mle\":{:.6},\"w_mle\":{:.8},\"m_delta_quasi\":{:.6},\"g_quasi\":{:.6},\"w_quasi\":{:.8}}}",
                qm.exact_whole_group, qm.total_pairs_evaluated, qm.m_delta_mle, qm.g_mle, qm.w_mle, qm.m_delta_quasi, qm.g_quasi, qm.w_quasi
            )
        } else {
            "null".to_string()
        };
        out.push_str(&format!(
            "      {{\"arm\":\"{}\",\"m_eff\":{},\"m_delta_d0\":{:.6},\"g_d0\":{:.6},\"m_delta_max\":{:.6},\"m_delta_winner\":{:.6},\"g\":{:.6},\"winner_offset\":{},\"winner_target_bucket\":{},\"w\":{:.9},\"q_min\":{:.8},\"g_cs\":{:.6},\"v_unif\":{:.6},\"w_cond\":{:.6},\"non_identity_g\":{:.6},\"non_identity_w\":{:.9},\"quasi_mle\":{}}}{}\n",
            r.arm, r.stats.m_eff, r.stats.m_delta_d0, r.stats.g_d0, r.stats.m_delta_max,
            r.stats.m_delta_winner, r.stats.g, r.stats.winner_offset, r.stats.winner_target_bucket,
            r.stats.w, r.stats.q_min, r.stats.g_cs, r.stats.v_unif, r.stats.w_cond,
            r.non_identity_g, r.non_identity_w, qm_str, comma
        ));
    }
    out.push_str("    ]\n  },\n");

    // Arm scaling fits
    out.push_str("  \"part_a_arm_scaling\": [\n");
    for (i, a) in s.arm_scaling.iter().enumerate() {
        let comma = if i + 1 == s.arm_scaling.len() { "" } else { "," };
        let w_series: Vec<String> = a
            .mean_w_by_bits_op
            .iter()
            .map(|(b, v)| format!("{{\"bits\":{b},\"mean_w\":{v:.9}}}"))
            .collect();
        let g_series: Vec<String> = a
            .mean_g_by_bits_op
            .iter()
            .map(|(b, v)| format!("{{\"bits\":{b},\"mean_g\":{v:.6}}}"))
            .collect();
        let ex_ev: Vec<String> = a
            .mean_w_excess_even_op
            .iter()
            .map(|(b, v)| format!("{{\"bits\":{b},\"w_excess_even\":{v:.9}}}"))
            .collect();
        out.push_str(&format!(
            "    {{\"arm\":\"{}\",\"alpha_m\":{:.6},\"se_alpha_m\":{:.6},\"beta_p\":{:.6},\"se_beta_p\":{:.6},\"r2_2d\":{:.6},\"gamma_w\":{:.6},\"se_gamma_w\":{:.6},\"gamma_mw\":{:.6},\"se_gamma_mw\":{:.6},\"a_eff\":{:.6},\"a_eff_ci95_lo\":{:.6},\"a_eff_ci95_hi\":{:.6},\"op_w_by_bits\":[{}],\"op_g_by_bits\":[{}],\"op_w_excess_even\":[{}]}}{}\n",
            a.arm, a.alpha_m, a.se_alpha_m, a.beta_p, a.se_beta_p, a.r2_2d,
            a.gamma_w.unwrap_or(0.0), a.se_gamma_w.unwrap_or(0.0),
            a.gamma_mw.unwrap_or(0.0), a.se_gamma_mw.unwrap_or(0.0),
            a.a_eff.unwrap_or(0.0), a.a_eff_ci95_lo.unwrap_or(0.0), a.a_eff_ci95_hi.unwrap_or(0.0),
            w_series.join(","), g_series.join(","), ex_ev.join(","), comma
        ));
    }
    out.push_str("  ],\n");

    // Quasigroup / MLE & Jackknife operating-point anchors
    let qm_cells: Vec<&LadderCellRecord> = s
        .ladder_cells
        .iter()
        .filter(|c| c.quasi_mle.is_some())
        .collect();
    out.push_str("  \"part_a_quasigroup_and_jackknife_anchors\": [\n");
    for (i, c) in qm_cells.iter().enumerate() {
        let comma = if i + 1 == qm_cells.len() { "" } else { "," };
        let qm = c.quasi_mle.as_ref().unwrap();
        let jk_str = if let Some(jk) = &c.jackknife {
            format!(
                "{{\"n_pairs\":{},\"n_blocks\":{},\"w_exact\":{:.9},\"w_plugin\":{:.9},\"w_jackknife\":{:.9},\"se_jackknife\":{:.9},\"plugin_abs_bias\":{:.9},\"jackknife_abs_error\":{:.9}}}",
                jk.n_pairs, jk.n_blocks, jk.w_exact, jk.w_plugin, jk.w_jackknife, jk.se_jackknife, jk.plugin_abs_bias, jk.jackknife_abs_error
            )
        } else {
            "null".to_string()
        };
        out.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"n\":{},\"m\":{},\"g_additive\":{:.6},\"w_additive\":{:.9},\"g_quasi\":{:.6},\"m_delta_quasi\":{:.6},\"g_mle\":{:.6},\"m_delta_mle\":{:.6},\"exact_tensor\":{},\"jackknife\":{}}}{}\n",
            c.bits, c.p, c.n, c.stats.m_eff, c.stats.g, c.stats.w, qm.g_quasi, qm.m_delta_quasi, qm.g_mle, qm.m_delta_mle, qm.exact_whole_group, jk_str, comma
        ));
    }
    out.push_str("  ],\n");

    // Operating-point + stream A/A_prime cells (compact summary for Otto & report)
    let op_cells: Vec<&LadderCellRecord> = s
        .ladder_cells
        .iter()
        .filter(|c| c.is_operating_point || (c.arm == "quad_char_signed_y" && c.m_req == 32))
        .collect();
    out.push_str("  \"part_a_operating_cells\": [\n");
    for (i, c) in op_cells.iter().enumerate() {
        let comma = if i + 1 == op_cells.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"bits\":{},\"rep\":{},\"p\":{},\"n\":{},\"m\":{},\"arm\":\"{}\",\"m_delta_max\":{:.6},\"g\":{:.6},\"g_cs\":{:.6},\"w\":{:.9},\"v_unif\":{:.6},\"w_cond\":{:.6},\"q_min\":{:.8}}}{}\n",
            c.bits, c.rep, c.p, c.n, c.stats.m_eff, c.arm, c.stats.m_delta_max, c.stats.g,
            c.stats.g_cs, c.stats.w, c.stats.v_unif, c.stats.w_cond, c.stats.q_min, comma
        ));
    }
    out.push_str("  ],\n");

    // Part B canonical solver rows & slopes
    out.push_str("  \"part_b_ktree_benchmark\": {\n");
    out.push_str("    \"canonical_slopes\": [\n");
    for (i, sl) in s.solver_slopes_canonical.iter().enumerate() {
        let comma = if i + 1 == s.solver_slopes_canonical.len() { "" } else { "," };
        out.push_str(&format!(
            "      {{\"solver\":\"{}\",\"ops30_slope\":{:.6},\"ops30_se\":{:.6},\"ops30_ci95_lo\":{:.6},\"ops30_ci95_hi\":{:.6},\"group_adds_slope\":{:.6},\"ratio_vs_rho_14b\":{:.6},\"ratio_vs_rho_16b\":{:.6},\"ratio_vs_rho_18b\":{:.6},\"ratio_vs_rho_20b\":{:.6}}}{}\n",
            sl.solver, sl.ops30_slope, sl.ops30_se, sl.ops30_ci95_lo, sl.ops30_ci95_hi,
            sl.group_adds_slope, sl.ratio_vs_rho_14b, sl.ratio_vs_rho_16b, sl.ratio_vs_rho_18b, sl.ratio_vs_rho_20b, comma
        ));
    }
    out.push_str("    ],\n");
    out.push_str("    \"canonical_rows\": [\n");
    for (i, r) in s.solver_rows_canonical.iter().enumerate() {
        let comma = if i + 1 == s.solver_rows_canonical.len() { "" } else { "," };
        out.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"n\":{},\"m_buckets\":{},\"l_size\":{},\"stream\":\"{}\",\"solver\":\"{}\",\"instances\":{},\"verified_count\":{},\"mean_ops30\":{:.3},\"median_ops30\":{:.3},\"mean_group_adds\":{:.3},\"mean_rotations_or_batches\":{:.3},\"mean_wall_ms\":{:.4}}}{}\n",
            r.bits, r.p, r.n, r.m_buckets, r.l_size, r.stream, r.solver, r.instances,
            r.verified_count, r.mean_ops30, r.median_ops30, r.mean_group_adds,
            r.mean_rotations_or_batches, r.mean_wall_ms, comma
        ));
    }
    out.push_str("    ],\n");
    out.push_str("    \"diag_5_12_slopes\": [\n");
    for (i, sl) in s.solver_slopes_diag_5_12.iter().enumerate() {
        let comma = if i + 1 == s.solver_slopes_diag_5_12.len() { "" } else { "," };
        out.push_str(&format!(
            "      {{\"solver\":\"{}\",\"ops30_slope\":{:.6},\"ops30_se\":{:.6},\"group_adds_slope\":{:.6},\"ratio_vs_rho_20b\":{:.6}}}{}\n",
            sl.solver, sl.ops30_slope, sl.ops30_se, sl.group_adds_slope, sl.ratio_vs_rho_20b, comma
        ));
    }
    out.push_str("    ]\n  }\n}\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use fp_curve::{sha256, OpCounter};

    #[test]
    fn test_fips_sha256_nist_vectors() {
        let abc = sha256(b"abc");
        let expected_hex = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
        let actual_hex: String = abc.iter().map(|b| format!("{b:02x}")).collect();
        assert_eq!(actual_hex, expected_hex);
    }

    #[test]
    fn test_stage0_fixture_exact_reproduction() {
        let curve = STAGE0_FIXTURE.to_curve();
        let pts = curve.build_dlog_table();
        assert_eq!(pts.len(), 65_287);

        let (h_int, m_int) = build_filter_labels(FilterArm::IntervalX, &pts, curve.p, 40, 1);
        let (t_int, d_int, s_int) = exact_additive_joint_table_ntt(&h_int, m_int);
        let st_int = compute_kernel_stats(&t_int, &d_int, &s_int);
        assert!((st_int.m_delta_max - 1.00231).abs() < 2e-5);
        assert!((st_int.g - 1.08409).abs() < 2e-5);

        let (h_sha, m_sha) =
            build_filter_labels(FilterArm::Stage0Sha256StrX, &pts, curve.p, 40, 1);
        let (t_sha, d_sha, s_sha) = exact_additive_joint_table_ntt(&h_sha, m_sha);
        let st_sha = compute_kernel_stats(&t_sha, &d_sha, &s_sha);
        assert!((st_sha.g - 1.08207).abs() < 2e-5);
    }

    #[test]
    fn test_ntt_matches_direct_12b_and_batch_add() {
        let curve = ANCHOR_12B.to_curve();
        let pts = curve.build_dlog_table();
        let (h, m_eff) = build_filter_labels(FilterArm::IntervalX, &pts, curve.p, 16, 42);
        let (ntt_tab, _, _) = exact_additive_joint_table_ntt(&h, m_eff);
        let dir_tab = direct_additive_joint_table(&h, m_eff);
        assert_eq!(ntt_tab, dir_tab);

        // Verify 8-thread parallel 2D-NTT and optimal_ntt_len triangle wrap-around on 13b Rep 2 (n=8317 > 8192)!
        let plan12 = NttPlan::new(optimal_ntt_len(pts.len()));
        let mut sc12 = NttScratch::default();
        let (par_tab, _, _) =
            ntt_variance::exact_additive_joint_table_ntt_2d(&h, m_eff, &plan12, &mut sc12, 8);
        assert_eq!(par_tab, dir_tab);

        let c13_r2 = LADDER_13_TO_20B[2].to_curve(); // n = 8317 > 8192, triggers triangle wrap-around!
        let pts13 = c13_r2.build_dlog_table();
        assert_eq!(optimal_ntt_len(pts13.len()), 16_384);
        let (h13, m13) = build_filter_labels(FilterArm::IntervalX, &pts13, c13_r2.p, 20, 7);
        let (ntt13, _, _) = exact_additive_joint_table_ntt(&h13, m13);
        let dir13 = direct_additive_joint_table(&h13, m13);
        assert_eq!(ntt13, dir13);

        // Verify analytical O(M^2) planted_dlog_interval matches direct O(N^2) and NTT bit-identically!
        let (h_p, m_p) = build_filter_labels(FilterArm::PlantedDlogIntervalPosCtrl, &pts, curve.p, 40, 0);
        let (ana_tab, ana_den, ana_sz) = exact_planted_dlog_interval_joint_table(pts.len(), m_p);
        let (ntt_p, ntt_den, ntt_sz) = exact_additive_joint_table_ntt(&h_p, m_p);
        let dir_p = direct_additive_joint_table(&h_p, m_p);
        assert_eq!(ana_tab, dir_p);
        assert_eq!(ana_tab, ntt_p);
        assert_eq!(ana_den, ntt_den);
        assert_eq!(ana_sz, ntt_sz);

        // Verify batch_add_pairs matches add_uncounted across edge cases (O, P==-Q, P==Q, generic)
        let p1 = [
            AffinePoint::INFINITY,
            pts[5],
            pts[7],
            pts[11],
            pts[100],
        ];
        let p2 = [
            pts[9],
            curve.neg(pts[5]),
            pts[7],
            pts[23],
            AffinePoint::INFINITY,
        ];
        let mut out = [AffinePoint::INFINITY; 5];
        let mut dens = Vec::new();
        let mut nums = Vec::new();
        let mut sc = Vec::new();
        let mut ops = OpCounter::default();
        curve.batch_add_pairs(&p1, &p2, &mut out, &mut dens, &mut nums, &mut sc, &mut ops);
        for i in 0..5 {
            assert_eq!(out[i], curve.add_uncounted(p1[i], p2[i]));
        }
    }

    #[test]
    fn test_all_four_ecdlp_solvers_14b() {
        let curve = LADDER_13_TO_20B[3].to_curve(); // 14b Rep 0
        let pts = curve.build_dlog_table();
        let mut dlog_map = HashMap::with_capacity(pts.len());
        for (idx, pt) in pts.iter().enumerate() {
            dlog_map.insert(pt.compressed_key(), idx as u32);
        }
        let k_true = 9_876u64;
        let q_pt = curve.scalar_mul_uncounted(curve.g, k_true);

        let o1 = solve_wagner_4tree(
            &curve,
            q_pt,
            KTreeFilterMode::PlantedDlog,
            Some(&dlog_map),
            51,
            25,
            128,
            4096,
            0x1234,
        );
        assert!(o1.verified && o1.k_recovered == k_true);

        let o2 = solve_wagner_4tree(
            &curve,
            q_pt,
            KTreeFilterMode::IntervalX {
                winner_offset: 0,
                winner_target_bucket: 12,
            },
            None,
            51,
            25,
            128,
            4096,
            0x5678,
        );
        assert!(o2.verified && o2.k_recovered == k_true);

        let o3 = solve_bsgs_plain(&curve, q_pt);
        assert!(o3.verified && o3.k_recovered == k_true);

        let o4 = solve_cyclefree_pollard_rho_w16(&curve, q_pt, 16, 64, 0x9ABC);
        assert!(o4.verified && o4.k_recovered == k_true);
    }
}
