//! Panel 1: LEAD-RHO-best-of-candidates-indegree
//! - Positive-control random-mapping simulator (N=65536, k in {1,2,4,8})
//! - Exact full-graph E(F_p) in-degree census on the 16-bit prime curve
//! - End-to-end verified DP solves across 16..24b (plain_k1, indep_k{2,4,8}, shared_pm_k{2,4,8})
//! - Actual Montgomery simultaneous batch-inversion pricing at W in {1, 16, 64}

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{Curve, MontPt, Pt};
use crate::fp::{add_mod, inv_mod, mix64, mul_mod, sub_mod, OpCounter, Rng64};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BestOfKVariant {
    PlainK1,
    IndepK2,
    IndepK4,
    IndepK8,
    SharedPmK2,
    SharedPmK4,
    SharedPmK8,
}

impl BestOfKVariant {
    pub const ALL: [BestOfKVariant; 7] = [
        Self::PlainK1,
        Self::IndepK2,
        Self::IndepK4,
        Self::IndepK8,
        Self::SharedPmK2,
        Self::SharedPmK4,
        Self::SharedPmK8,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Self::PlainK1 => "plain_k1",
            Self::IndepK2 => "indep_k2",
            Self::IndepK4 => "indep_k4",
            Self::IndepK8 => "indep_k8",
            Self::SharedPmK2 => "shared_pm_k2",
            Self::SharedPmK4 => "shared_pm_k4",
            Self::SharedPmK8 => "shared_pm_k8",
        }
    }

    pub fn k(self) -> usize {
        match self {
            Self::PlainK1 => 1,
            Self::IndepK2 | Self::SharedPmK2 => 2,
            Self::IndepK4 | Self::SharedPmK4 => 4,
            Self::IndepK8 | Self::SharedPmK8 => 8,
        }
    }

    pub fn is_shared_pm(self) -> bool {
        matches!(self, Self::SharedPmK2 | Self::SharedPmK4 | Self::SharedPmK8)
    }

    /// Number of denominators per walk per step.
    pub fn denoms_per_walk(self) -> usize {
        match self {
            Self::PlainK1 | Self::SharedPmK2 => 1,
            Self::IndepK2 | Self::SharedPmK4 => 2,
            Self::IndepK4 | Self::SharedPmK8 => 4,
            Self::IndepK8 => 8,
        }
    }
}

#[derive(Clone, Debug)]
pub struct RandomMapRow {
    pub k: usize,
    pub var_indegree_measured: f64,
    pub var_indegree_theory: f64,
    pub max_indegree: u64,
    pub mean_steps: f64,
    pub step_ratio: f64,
    pub step_ratio_theory: f64,
    pub net_cand_work_ratio: f64,
    pub net_cand_work_theory: f64,
}

#[derive(Clone, Debug)]
pub struct EcCensusRow {
    pub variant: &'static str,
    pub k: usize,
    pub shared_pm: bool,
    pub n_points: u64,
    pub var_indegree_measured: f64,
    pub var_indegree_theory: f64,
    pub max_indegree: u64,
    pub pred_step_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1SolveCell {
    pub bits: u32,
    pub r: u64,
    pub variant: &'static str,
    pub k: usize,
    pub solves: usize,
    pub verified: usize,
    pub mean_steps: f64,
    pub c_const: f64,
    pub step_ratio_vs_k1: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1PricingRow {
    pub variant: &'static str,
    pub k: usize,
    pub shared_pm: bool,
    pub batch_w: usize,
    pub fmul_per_step: f64,
    pub fsqr_per_step: f64,
    pub finv_per_step: f64,
    pub ops30_per_step: f64,
    pub ns_per_step: f64,
    pub step_ratio_pooled: f64,
    pub net_ops30_ratio: f64,
    pub net_ns_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub random_map_control: Vec<RandomMapRow>,
    pub ec_16b_census: Vec<EcCensusRow>,
    pub solve_cells: Vec<Panel1SolveCell>,
    pub pricing_rows: Vec<Panel1PricingRow>,
    pub total_solves: usize,
    pub total_verified: usize,
    pub all_batched_lose: bool,
}

/// Score a point/index uniformly on u64 for best-of-k selection.
#[inline(always)]
fn score_x(x: u32) -> u64 {
    mix64((x as u64) ^ 0x517C_C1B7_2722_0A95)
}

#[inline(always)]
fn branch_idx(x: u32, salt: u64, branches: usize) -> usize {
    (mix64((x as u64) ^ salt) as usize) % branches
}

/// Positive-control oracle-free random-mapping simulator.
pub fn run_random_mapping_control(n: usize, replicates: usize, seed: u64) -> Vec<RandomMapRow> {
    let ks = [1usize, 2, 4, 8];
    let mut raw_means = Vec::new();
    let mut rows = Vec::new();

    for &k in &ks {
        let mut var_sum = 0.0;
        let mut max_deg_all = 0u64;
        let mut steps_sum = 0u64;
        let mut trials_total = 0u64;

        for rep in 0..replicates {
            let map_seed = mix64(seed ^ ((k as u64) << 16) ^ (rep as u64));
            let score_seed = mix64(map_seed ^ 0xCAFE_BABE_1234_5678);
            let mut next = vec![0u32; n];
            let mut deg = vec![0u32; n];

            for (x, nxt) in next.iter_mut().enumerate() {
                let mut best_y = 0usize;
                let mut best_s = u64::MAX;
                for j in 0..k {
                    let y = (mix64(map_seed ^ ((x as u64) << 4) ^ (j as u64)) as usize) % n;
                    let s = mix64(score_seed ^ (y as u64));
                    if s < best_s {
                        best_s = s;
                        best_y = y;
                    }
                }
                *nxt = best_y as u32;
                deg[best_y] += 1;
            }

            let mut sq_diff = 0.0f64;
            for &d in &deg {
                let dd = (d as f64) - 1.0;
                sq_diff += dd * dd;
                if (d as u64) > max_deg_all {
                    max_deg_all = d as u64;
                }
            }
            var_sum += sq_diff / (n as f64);

            // Collision step trials on this exact mapping.
            let mut rng = Rng64::new(map_seed ^ 0x9999_1111);
            let mut seen = vec![0u32; n];
            let mut stamp = 0u32;
            for _ in 0..128 {
                stamp += 1;
                let mut cur = rng.next_range(n as u64) as usize;
                let mut steps = 0u64;
                while seen[cur] != stamp {
                    seen[cur] = stamp;
                    cur = next[cur] as usize;
                    steps += 1;
                }
                steps_sum += steps;
                trials_total += 1;
            }
        }

        let mean_var = var_sum / (replicates as f64);
        let mean_steps = (steps_sum as f64) / (trials_total as f64);
        raw_means.push(mean_steps);
        let kf = k as f64;
        let var_theory = (kf * kf) / (2.0 * kf - 1.0);
        let step_ratio_theory = ((2.0 * kf - 1.0) / (kf * kf)).sqrt();
        let net_theory = (2.0 * kf - 1.0).sqrt();

        rows.push(RandomMapRow {
            k,
            var_indegree_measured: mean_var,
            var_indegree_theory: var_theory,
            max_indegree: max_deg_all,
            mean_steps,
            step_ratio: 1.0,
            step_ratio_theory,
            net_cand_work_ratio: 1.0,
            net_cand_work_theory: net_theory,
        });
    }

    let base_steps = raw_means[0];
    for row in &mut rows {
        row.step_ratio = row.mean_steps / base_steps;
        row.net_cand_work_ratio = (row.k as f64) * row.step_ratio;
    }
    rows
}

struct AddendTable {
    pts: Vec<MontPt>,
    a: Vec<u64>,
    b: Vec<u64>,
}

fn build_addends(curve: &Curve, q_pt: Pt, branches: usize, seed: u64) -> AddendTable {
    let mut rng = Rng64::new(seed ^ ((curve.p as u64) << 12));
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
    AddendTable { pts, a, b }
}

/// Advance W walks by one step under a BestOfKVariant using exact Montgomery batch inversion.
/// Tracks linear combinations (a, b) mod r when `track_ab` is true.
#[allow(clippy::too_many_arguments)]
fn batch_step_best_of_k(
    curve: &Curve,
    table: &AddendTable,
    variant: BestOfKVariant,
    pts: &mut [MontPt],
    a_vec: &mut [u64],
    b_vec: &mut [u64],
    denoms: &mut [u32],
    scratch: &mut [u32],
    invs: &mut [u32],
    ops: &mut OpCounter,
    track_ab: bool,
) {
    let w = pts.len();
    let branches = table.pts.len();
    let m = &curve.mont;
    let dpw = variant.denoms_per_walk();
    let total_d = w * dpw;

    // 1. Collect denominators (x_R - x_P) for all walks and candidate pairs/points.
    // We also cache chosen table indices in a small stack/local buffer per walk.
    let mut idxs = [0usize; 64 * 8];
    debug_assert!(total_d <= idxs.len());

    for (lane, &p) in pts.iter().enumerate() {
        for j in 0..dpw {
            let salt = 0x1000_0001u64.wrapping_mul((j as u64) + 1);
            let idx = branch_idx(p.x, salt, branches);
            let slot = lane * dpw + j;
            idxs[slot] = idx;
            let r_pt = table.pts[idx];
            denoms[slot] = if p.inf || r_pt.inf || p.x == r_pt.x {
                0
            } else {
                m.sub(r_pt.x, p.x)
            };
        }
    }

    // 2. One Montgomery simultaneous batch inversion across all dpw * W denominators.
    m.batch_inv(
        &denoms[..total_d],
        &mut scratch[..total_d],
        &mut invs[..total_d],
        ops,
    );

    // 3. Evaluate candidates and advance each lane to the winning image.
    match variant {
        BestOfKVariant::PlainK1 => {
            for lane in 0..w {
                let idx = idxs[lane];
                let r_pt = table.pts[idx];
                pts[lane] = curve.add_mont_with_inv(pts[lane], r_pt, invs[lane], ops);
                if track_ab {
                    a_vec[lane] = add_mod(a_vec[lane], table.a[idx], curve.r);
                    b_vec[lane] = add_mod(b_vec[lane], table.b[idx], curve.r);
                }
            }
        }
        BestOfKVariant::IndepK2 | BestOfKVariant::IndepK4 | BestOfKVariant::IndepK8 => {
            for lane in 0..w {
                let p = pts[lane];
                let mut best_score = u64::MAX;
                let mut best_j = 0usize;
                let mut best_x = 0u32;
                let mut best_lam = 0u32;
                let mut best_fallback = false;

                for j in 0..dpw {
                    let slot = lane * dpw + j;
                    let idx = idxs[slot];
                    let r_pt = table.pts[idx];
                    if p.inf || r_pt.inf || p.x == r_pt.x {
                        // Rare degenerate fallback: evaluate full add.
                        let cand = curve.add_mont_with_inv(p, r_pt, invs[slot], ops);
                        let sc = score_x(cand.x);
                        if sc < best_score {
                            best_score = sc;
                            best_j = j;
                            best_x = cand.x;
                            best_lam = cand.y;
                            best_fallback = true;
                        }
                    } else {
                        let dy = m.sub(r_pt.y, p.y);
                        let lam = m.mul(dy, invs[slot]);
                        let x3 = m.sub(m.sub(m.sqr(lam), p.x), r_pt.x);
                        ops.fmul += 1;
                        ops.fsqr += 1;
                        let sc = score_x(x3);
                        if sc < best_score {
                            best_score = sc;
                            best_j = j;
                            best_x = x3;
                            best_lam = lam;
                            best_fallback = false;
                        }
                    }
                }
                let win_idx = idxs[lane * dpw + best_j];
                if best_fallback {
                    let r_pt = table.pts[win_idx];
                    pts[lane] = curve.add_mont_with_inv(p, r_pt, invs[lane * dpw + best_j], ops);
                } else {
                    let y3 = m.sub(m.mul(best_lam, m.sub(p.x, best_x)), p.y);
                    ops.fmul += 1;
                    pts[lane] = MontPt {
                        x: best_x,
                        y: y3,
                        inf: false,
                    };
                }
                if track_ab {
                    a_vec[lane] = add_mod(a_vec[lane], table.a[win_idx], curve.r);
                    b_vec[lane] = add_mod(b_vec[lane], table.b[win_idx], curve.r);
                }
            }
        }
        BestOfKVariant::SharedPmK2 | BestOfKVariant::SharedPmK4 | BestOfKVariant::SharedPmK8 => {
            for lane in 0..w {
                let p = pts[lane];
                let cur_idx0 = idxs[lane * dpw];
                let mut best_score = u64::MAX;
                let mut best_x = 0u32;
                let mut best_lam = 0u32;
                let mut best_j = 0usize;
                let mut best_idx = cur_idx0;
                let mut best_neg = false;
                let mut best_fallback = false;

                // Keep runner-up to break stateless 2-cycles on ANY pair j in 0..dpw.
                let mut sec_score = u64::MAX;
                let mut sec_x = 0u32;
                let mut sec_lam = 0u32;
                let mut sec_idx = cur_idx0;
                let mut sec_neg = false;
                let mut sec_fallback = false;

                for j in 0..dpw {
                    let slot = lane * dpw + j;
                    let idx = idxs[slot];
                    let r_pt = table.pts[idx];
                    if p.inf || r_pt.inf || p.x == r_pt.x {
                        let cand_p = curve.add_mont_with_inv(p, r_pt, invs[slot], ops);
                        let sc = score_x(cand_p.x);
                        if sc < best_score {
                            sec_score = best_score;
                            sec_x = best_x;
                            sec_lam = best_lam;
                            sec_idx = best_idx;
                            sec_neg = best_neg;
                            sec_fallback = best_fallback;
                            best_score = sc;
                            best_x = cand_p.x;
                            best_lam = cand_p.y;
                            best_j = j;
                            best_idx = idx;
                            best_neg = false;
                            best_fallback = true;
                        }
                    } else {
                        let inv_dx = invs[slot];
                        // Candidate 1: P + R
                        let dy_p = m.sub(r_pt.y, p.y);
                        let lam_p = m.mul(dy_p, inv_dx);
                        let x_p = m.sub(m.sub(m.sqr(lam_p), p.x), r_pt.x);
                        // Candidate 2: P - R (shares inv_dx = (x_R - x_P)^{-1}!)
                        let neg_ry = m.neg(r_pt.y);
                        let dy_m = m.sub(neg_ry, p.y);
                        let lam_m = m.mul(dy_m, inv_dx);
                        let x_m = m.sub(m.sub(m.sqr(lam_m), p.x), r_pt.x);
                        ops.fmul += 2;
                        ops.fsqr += 2;

                        let salt_j = 0x1000_0001u64.wrapping_mul((j as u64) + 1);
                        for &(cx, clam, cneg) in &[(x_p, lam_p, false), (x_m, lam_m, true)] {
                            // Stateless 2-cycle filter: penalize any candidate whose pair-j branch
                            // bounces back to the same addend idx (0 extra EC ops!).
                            let mut sc = score_x(cx);
                            if branch_idx(cx, salt_j, branches) == idx {
                                sc = u64::MAX - 1;
                            }
                            if sc < best_score {
                                sec_score = best_score;
                                sec_x = best_x;
                                sec_lam = best_lam;
                                sec_idx = best_idx;
                                sec_neg = best_neg;
                                sec_fallback = best_fallback;
                                best_score = sc;
                                best_x = cx;
                                best_lam = clam;
                                best_j = j;
                                best_idx = idx;
                                best_neg = cneg;
                                best_fallback = false;
                            } else if sc < sec_score {
                                sec_score = sc;
                                sec_x = cx;
                                sec_lam = clam;
                                sec_idx = idx;
                                sec_neg = cneg;
                                sec_fallback = false;
                            }
                        }
                    }
                }

                // Also guard against cross-pair bounce on primary pair.
                let salt_win = 0x1000_0001u64.wrapping_mul((best_j as u64) + 1);
                let use_sec = !best_fallback
                    && sec_score < u64::MAX - 1
                    && branch_idx(best_x, salt_win, branches) == best_idx;

                let (wx, wlam, widx, wneg, wfb) = if use_sec {
                    (sec_x, sec_lam, sec_idx, sec_neg, sec_fallback)
                } else {
                    (best_x, best_lam, best_idx, best_neg, best_fallback)
                };

                if wfb {
                    let r_pt = table.pts[widx];
                    let r_eff = if wneg && !r_pt.inf {
                        MontPt {
                            x: r_pt.x,
                            y: m.neg(r_pt.y),
                            inf: false,
                        }
                    } else {
                        r_pt
                    };
                    pts[lane] = curve.add_mont_with_inv(p, r_eff, 0, ops);
                } else {
                    let y3 = m.sub(m.mul(wlam, m.sub(p.x, wx)), p.y);
                    ops.fmul += 1;
                    pts[lane] = MontPt {
                        x: wx,
                        y: y3,
                        inf: false,
                    };
                }
                if track_ab {
                    if wneg {
                        a_vec[lane] = sub_mod(a_vec[lane], table.a[widx], curve.r);
                        b_vec[lane] = sub_mod(b_vec[lane], table.b[widx], curve.r);
                    } else {
                        a_vec[lane] = add_mod(a_vec[lane], table.a[widx], curve.r);
                        b_vec[lane] = add_mod(b_vec[lane], table.b[widx], curve.r);
                    }
                }
            }
        }
    }
}

/// Exact full-graph in-degree census over all r points of the 16-bit curve.
fn run_ec_16b_census(curve: &Curve, branches: usize, seed: u64) -> Vec<EcCensusRow> {
    let q_pt = curve.scalar_mul(12345 % (curve.r - 1) + 1, curve.g);
    let table = build_addends(curve, q_pt, branches, seed ^ 0xCE15_0016);
    let n = curve.r as usize;

    // Enumerate all r points of E(F_p).
    let mut all_pts = Vec::with_capacity(n);
    let mut pt_to_id: HashMap<MontPt, usize> = HashMap::with_capacity(n * 2);
    let mut cur = Pt::INF;
    for id in 0..n {
        let mp = curve.to_mont_pt(cur);
        all_pts.push(mp);
        pt_to_id.insert(mp, id);
        cur = curve.add(cur, curve.g);
    }
    assert_eq!(pt_to_id.len(), n);

    let mut rows = Vec::new();
    let mut denoms = vec![0u32; 64 * 8];
    let mut scratch = vec![0u32; 64 * 8];
    let mut invs = vec![0u32; 64 * 8];
    let mut dummy_a = [0u64; 64];
    let mut dummy_b = [0u64; 64];

    for &variant in &BestOfKVariant::ALL {
        let mut deg = vec![0u32; n];
        let mut ops = OpCounter::default();
        let mut pos = 0;
        while pos < n {
            let chunk = (n - pos).min(64);
            let mut buf = all_pts[pos..pos + chunk].to_vec();
            batch_step_best_of_k(
                curve,
                &table,
                variant,
                &mut buf,
                &mut dummy_a[..chunk],
                &mut dummy_b[..chunk],
                &mut denoms,
                &mut scratch,
                &mut invs,
                &mut ops,
                false,
            );
            for img in buf {
                let id = *pt_to_id.get(&img).expect("image must lie on curve");
                deg[id] += 1;
            }
            pos += chunk;
        }

        let mut sq_diff = 0.0f64;
        let mut max_deg = 0u64;
        for &d in &deg {
            let dd = (d as f64) - 1.0;
            sq_diff += dd * dd;
            if (d as u64) > max_deg {
                max_deg = d as u64;
            }
        }
        let var_m = sq_diff / (n as f64);
        let kf = variant.k() as f64;
        let var_th = (kf * kf) / (2.0 * kf - 1.0);
        rows.push(EcCensusRow {
            variant: variant.name(),
            k: variant.k(),
            shared_pm: variant.is_shared_pm(),
            n_points: curve.r,
            var_indegree_measured: var_m,
            var_indegree_theory: var_th,
            max_indegree: max_deg,
            pred_step_ratio: (1.0 / var_m).sqrt(),
        });
    }

    rows
}

/// Solve a single ECDLP instance via W=16 DP Pollard rho with a BestOfKVariant.
fn solve_best_of_k_dp(
    curve: &Curve,
    q_pt: Pt,
    variant: BestOfKVariant,
    branches: usize,
    seed: u64,
) -> (u64, Option<u64>) {
    let w = 16usize;
    let table = build_addends(curve, q_pt, branches, seed ^ 0x7777);
    let dp_bits = (curve.bits / 2).saturating_sub(7).max(2);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 32u64 << dp_bits;
    let max_total_steps = ((curve.r as f64).sqrt() * 30.0) as u64 + 10_000;

    let mut rng = Rng64::new(seed ^ 0xBEEF_1234);
    let mut pts = vec![MontPt::INF; w];
    let mut a_vec = vec![0u64; w];
    let mut b_vec = vec![0u64; w];
    let mut trail_len = vec![0u64; w];

    let reinit = |lane: usize,
                  rng: &mut Rng64,
                  pts: &mut [MontPt],
                  a_vec: &mut [u64],
                  b_vec: &mut [u64],
                  trail_len: &mut [u64]| {
        let ai = rng.next_range(curve.r - 1) + 1;
        let bi = rng.next_range(curve.r - 1) + 1;
        let p = curve.add(curve.scalar_mul(ai, curve.g), curve.scalar_mul(bi, q_pt));
        pts[lane] = curve.to_mont_pt(p);
        a_vec[lane] = ai;
        b_vec[lane] = bi;
        trail_len[lane] = 0;
    };

    for lane in 0..w {
        reinit(lane, &mut rng, &mut pts, &mut a_vec, &mut b_vec, &mut trail_len);
    }

    let mut dp_table: HashMap<MontPt, (u64, u64)> = HashMap::with_capacity(2048);
    let mut denoms = vec![0u32; w * 8];
    let mut scratch = vec![0u32; w * 8];
    let mut invs = vec![0u32; w * 8];
    let mut ops = OpCounter::default();
    let mut total_steps = 0u64;

    while total_steps < max_total_steps {
        batch_step_best_of_k(
            curve,
            &table,
            variant,
            &mut pts,
            &mut a_vec,
            &mut b_vec,
            &mut denoms,
            &mut scratch,
            &mut invs,
            &mut ops,
            true,
        );
        total_steps += w as u64;

        for lane in 0..w {
            trail_len[lane] += 1;
            let pt = pts[lane];
            if pt.inf {
                reinit(lane, &mut rng, &mut pts, &mut a_vec, &mut b_vec, &mut trail_len);
                continue;
            }
            if (mix64(pt.x as u64) & dp_mask) == 0 {
                if let Some(&(a0, b0)) = dp_table.get(&pt) {
                    let db = sub_mod(b_vec[lane], b0, curve.r);
                    if db != 0 {
                        let da = sub_mod(a0, a_vec[lane], curve.r);
                        if let Some(inv_db) = inv_mod(db, curve.r) {
                            let k = mul_mod(da, inv_db, curve.r);
                            return (total_steps, Some(k));
                        }
                    }
                    // Trivial collision -> restart lane
                    reinit(lane, &mut rng, &mut pts, &mut a_vec, &mut b_vec, &mut trail_len);
                } else {
                    dp_table.insert(pt, (a_vec[lane], b_vec[lane]));
                    trail_len[lane] = 0;
                }
            } else if trail_len[lane] >= max_trail {
                reinit(lane, &mut rng, &mut pts, &mut a_vec, &mut b_vec, &mut trail_len);
            }
        }
    }

    (total_steps, None)
}

/// Measure exact field ops & wall-clock ns/step for (variant, W) via Montgomery batch inversion.
fn benchmark_variant_batch(
    curve: &Curve,
    table: &AddendTable,
    variant: BestOfKVariant,
    w: usize,
    total_steps: usize,
    seed: u64,
) -> (OpCounter, f64, f64) {
    let mut rng = Rng64::new(seed ^ (w as u64) ^ ((variant.k() as u64) << 8));
    let mut pts = Vec::with_capacity(w);
    for _ in 0..w {
        let s = rng.next_range(curve.r - 1) + 1;
        pts.push(curve.to_mont_pt(curve.scalar_mul(s, curve.g)));
    }
    let mut a_vec = vec![0u64; w];
    let mut b_vec = vec![0u64; w];
    let dpw = variant.denoms_per_walk();
    let mut denoms = vec![0u32; w * dpw];
    let mut scratch = vec![0u32; w * dpw];
    let mut invs = vec![0u32; w * dpw];
    let mut ops = OpCounter::default();

    let total_ticks = (total_steps / w).max(5);
    let rounds = 5usize;
    let ticks_per_round = (total_ticks / rounds).max(1);
    // Warmup
    for _ in 0..16 {
        batch_step_best_of_k(
            curve,
            table,
            variant,
            &mut pts,
            &mut a_vec,
            &mut b_vec,
            &mut denoms,
            &mut scratch,
            &mut invs,
            &mut ops,
            false,
        );
    }
    ops = OpCounter::default();
    let mut round_ns = [0.0f64; 5];
    let round_steps = (ticks_per_round * w) as f64;
    for slot in &mut round_ns {
        let t0 = Instant::now();
        for _ in 0..ticks_per_round {
            batch_step_best_of_k(
                curve,
                table,
                variant,
                &mut pts,
                &mut a_vec,
                &mut b_vec,
                &mut denoms,
                &mut scratch,
                &mut invs,
                &mut ops,
                false,
            );
        }
        *slot = (t0.elapsed().as_nanos() as f64) / round_steps;
    }
    round_ns.sort_by(|a, b| a.total_cmp(b));
    let median_ns_per_step = round_ns[rounds / 2];
    // Prevent dead-code elimination by checking final point state.
    let sink: u64 = pts.iter().map(|p| p.x as u64).sum();
    assert!(sink > 0 || w == 0);

    (ops, round_steps * (rounds as f64), median_ns_per_step)
}

pub fn run_panel1(
    curves: &[Curve],
    branches: usize,
    solves_per_bit: &[(u32, usize)],
    timing_steps: usize,
    random_map_n: usize,
    random_map_reps: usize,
    seed: u64,
) -> Panel1Output {
    let random_map_control = run_random_mapping_control(random_map_n, random_map_reps, seed);

    let curve16 = curves
        .iter()
        .find(|c| c.bits == 16)
        .expect("16b curve required");
    let ec_16b_census = run_ec_16b_census(curve16, branches, seed);

    let mut solve_cells = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    // Pooled step ratio accumulator across bit sizes per variant.
    let mut ratio_sum = [0.0f64; 7];
    let mut ratio_cnt = [0usize; 7];

    for curve in curves {
        let n_solves = solves_per_bit
            .iter()
            .find(|&&(b, _)| b == curve.bits)
            .map(|&(_, s)| s)
            .unwrap_or(16);
        let mut rng = Rng64::new(seed ^ ((curve.bits as u64) << 20));
        let secrets: Vec<u64> = (0..n_solves)
            .map(|_| rng.next_range(curve.r - 2) + 1)
            .collect();
        let targets: Vec<Pt> = secrets
            .iter()
            .map(|&k| curve.scalar_mul(k, curve.g))
            .collect();

        let birthday_const = (std::f64::consts::PI * (curve.r as f64) / 2.0).sqrt();
        let mut base_mean = 1.0f64;

        for (v_idx, &variant) in BestOfKVariant::ALL.iter().enumerate() {
            let mut steps_sum = 0u64;
            let mut ver_cnt = 0usize;
            for (s_idx, (&secret, &q_pt)) in secrets.iter().zip(targets.iter()).enumerate() {
                let inst_seed = mix64(
                    seed ^ ((curve.bits as u64) << 24)
                        ^ ((v_idx as u64) << 16)
                        ^ (s_idx as u64),
                );
                let (steps, rec) = solve_best_of_k_dp(curve, q_pt, variant, branches, inst_seed);
                steps_sum += steps;
                if let Some(k_rec) = rec {
                    if k_rec == secret && curve.scalar_mul(k_rec, curve.g) == q_pt {
                        ver_cnt += 1;
                    }
                }
            }
            let mean_steps = (steps_sum as f64) / (n_solves as f64);
            if v_idx == 0 {
                base_mean = mean_steps;
            }
            let step_ratio = mean_steps / base_mean;
            ratio_sum[v_idx] += step_ratio;
            ratio_cnt[v_idx] += 1;
            total_solves += n_solves;
            total_verified += ver_cnt;

            solve_cells.push(Panel1SolveCell {
                bits: curve.bits,
                r: curve.r,
                variant: variant.name(),
                k: variant.k(),
                solves: n_solves,
                verified: ver_cnt,
                mean_steps,
                c_const: mean_steps / birthday_const,
                step_ratio_vs_k1: step_ratio,
            });
        }
    }

    // Montgomery batched pricing on the largest Panel 1 curve (24b) across W in {1, 16, 64}.
    let curve24 = curves
        .iter()
        .find(|c| c.bits == 24)
        .expect("24b curve required");
    let q24 = curve24.scalar_mul(0x12345 % (curve24.r - 1) + 1, curve24.g);
    let table24 = build_addends(curve24, q24, branches, seed ^ 0x2424);

    let mut pricing_rows = Vec::new();
    let mut all_batched_lose = true;

    for &w in &[1usize, 16, 64] {
        let mut plain_ops30 = 1.0f64;
        let mut plain_ns = 1.0f64;

        for (v_idx, &variant) in BestOfKVariant::ALL.iter().enumerate() {
            let (ops, actual_steps, ns_per_step) =
                benchmark_variant_batch(curve24, &table24, variant, w, timing_steps, seed);
            let fmul_ps = (ops.fmul as f64) / actual_steps;
            let fsqr_ps = (ops.fsqr as f64) / actual_steps;
            let finv_ps = (ops.finv as f64) / actual_steps;
            let ops30_ps = (ops.ops30() as f64) / actual_steps;

            if v_idx == 0 {
                plain_ops30 = ops30_ps;
                plain_ns = ns_per_step;
            }
            let step_ratio_pooled = ratio_sum[v_idx] / (ratio_cnt[v_idx] as f64);
            let net_ops30_ratio = step_ratio_pooled * (ops30_ps / plain_ops30);
            let net_ns_ratio = step_ratio_pooled * (ns_per_step / plain_ns);

            if w >= 16 && v_idx > 0 && (net_ops30_ratio < 1.00 || net_ns_ratio < 0.97) {
                all_batched_lose = false;
            }

            pricing_rows.push(Panel1PricingRow {
                variant: variant.name(),
                k: variant.k(),
                shared_pm: variant.is_shared_pm(),
                batch_w: w,
                fmul_per_step: fmul_ps,
                fsqr_per_step: fsqr_ps,
                finv_per_step: finv_ps,
                ops30_per_step: ops30_ps,
                ns_per_step,
                step_ratio_pooled,
                net_ops30_ratio,
                net_ns_ratio,
            });
        }
    }

    Panel1Output {
        random_map_control,
        ec_16b_census,
        solve_cells,
        pricing_rows,
        total_solves,
        total_verified,
        all_batched_lose,
    }
}
