#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use crate::ec::{
    fp_add, fp_inv, fp_mul, fp_sub, generate_prime_order_curves, Curve, OpCounter, Point, Rng,
};

pub const BATCH_W: usize = 16;
pub const WALK_STEPS: usize = 32;
pub const PANEL2_RUNGS: [u32; 3] = [20, 22, 24];
pub const PANEL2_S_BASE: [usize; 3] = [256, 512, 1024];
pub const PANEL2_W_DP: [u64; 3] = [32, 45, 64];
pub const CURVES_PER_RUNG: usize = 2;
pub const TARGETS_PER_CURVE: usize = 256;
pub const ROUNDS_PER_CURVE: usize = 4;
pub const TARGETS_PER_ROUND: usize = 64;
pub const POOL_RATIO_R: usize = 2;
pub const CHAIN_CAP_MULT: u64 = 8;
pub const WORKING_POOL_CAP_MULT: usize = 2;
pub const K_EVAL_WALKS: usize = 4;

/// Shared deterministic pure-P additive walk table `X -> X + [a_{x mod 32}]P`.
#[derive(Clone, Debug)]
pub struct PurePWalk {
    pub step_a: [u64; WALK_STEPS],
    pub step_pt: [Point; WALK_STEPS],
}

impl PurePWalk {
    pub fn build(curve: &Curve, rng: &mut Rng) -> Self {
        let mut step_a = [0u64; WALK_STEPS];
        let mut step_pt = [Point::Inf; WALK_STEPS];
        for j in 0..WALK_STEPS {
            let a = 1 + rng.gen_range(curve.order - 1);
            step_a[j] = a;
            step_pt[j] = curve.scalar_mul(a, curve.gen);
        }
        Self { step_a, step_pt }
    }
}

#[derive(Clone, Copy, Debug)]
struct BasinEntry {
    y: u64,
    log_d: u64,
    hits: u64,
    total_len: u64,
    first_seen: u64,
}

/// Working pool with strict per-admission cap `<= cap_entries` (EV-ECDLP-f6b3f5 item (f)).
struct WorkingPool {
    entries: HashMap<u64, BasinEntry>,
    cap_entries: usize,
    seq: u64,
    max_observed: usize,
}

impl WorkingPool {
    fn new(cap_entries: usize) -> Self {
        Self {
            entries: HashMap::with_capacity(cap_entries + 16),
            cap_entries,
            seq: 0,
            max_observed: 0,
        }
    }

    fn admit(&mut self, dp_x: u64, dp_y: u64, log_d: u64, chain_len: u64) {
        if let Some(e) = self.entries.get_mut(&dp_x) {
            e.hits += 1;
            e.total_len += chain_len;
            return;
        }
        self.seq += 1;
        if self.entries.len() >= self.cap_entries {
            // Evict single lowest-priority entry (fewest hits, shortest total_len, oldest) before insert
            // so pool size NEVER exceeds cap_entries.
            if let Some((&evict_x, _)) = self.entries.iter().min_by_key(|&(_, e)| {
                (e.hits, e.total_len, u64::MAX - e.first_seen)
            }) {
                self.entries.remove(&evict_x);
            }
        }
        self.entries.insert(
            dp_x,
            BasinEntry {
                y: dp_y,
                log_d,
                hits: 1,
                total_len: chain_len,
                first_seen: self.seq,
            },
        );
        if self.entries.len() > self.max_observed {
            self.max_observed = self.entries.len();
        }
    }

    fn select_top(&self, k: usize) -> HashMap<u64, (u64, u64)> {
        let mut items: Vec<(u64, BasinEntry)> =
            self.entries.iter().map(|(&x, &e)| (x, e)).collect();
        items.sort_by(|a, b| {
            b.1.hits
                .cmp(&a.1.hits)
                .then_with(|| b.1.total_len.cmp(&a.1.total_len))
                .then_with(|| a.1.first_seen.cmp(&b.1.first_seen))
        });
        let take = k.min(items.len());
        let mut table = HashMap::with_capacity(take + 8);
        for &(dp_x, e) in items.iter().take(take) {
            table.insert(dp_x, (e.log_d, e.y));
        }
        table
    }
}

/// Execute `num_walks` offline W=16 Montgomery-batched walks under `walk_tbl` from random `[k_0]P`,
/// admitting every reached DP into `pool`.
fn run_offline_dp_precomp(
    curve: &Curve,
    walk_tbl: &PurePWalk,
    num_walks: usize,
    w_dp: u64,
    chain_cap: u64,
    rng: &mut Rng,
    pool: &mut WorkingPool,
) -> (OpCounter, u64) {
    let mut c = OpCounter::default();
    let n = curve.order;

    let mut lane_pt = [Point::Inf; BATCH_W];
    let mut lane_log = [0u64; BATCH_W];
    let mut lane_len = [0u64; BATCH_W];
    let mut lane_active = [false; BATCH_W];
    let mut launched = 0usize;

    let init_lane = |pt_slot: &mut Point,
                     log_slot: &mut u64,
                     len_slot: &mut u64,
                     act_slot: &mut bool,
                     launched: &mut usize,
                     rng: &mut Rng,
                     c: &mut OpCounter| {
        if *launched < num_walks {
            let k0 = 1 + rng.gen_range(n - 1);
            *pt_slot = curve.scalar_mul_counted(k0, curve.gen, c);
            *log_slot = k0;
            *len_slot = 0;
            *act_slot = true;
            *launched += 1;
        } else {
            *pt_slot = Point::Inf;
            *act_slot = false;
        }
    };

    for w in 0..BATCH_W {
        init_lane(
            &mut lane_pt[w],
            &mut lane_log[w],
            &mut lane_len[w],
            &mut lane_active[w],
            &mut launched,
            rng,
            &mut c,
        );
    }

    let mut pairs = [(Point::Inf, Point::Inf); BATCH_W];
    let mut next_pt = [Point::Inf; BATCH_W];
    let mut total_walk_steps = 0u64;
    let max_iters = ((num_walks / BATCH_W) + 4) * (chain_cap as usize) + 64;

    for _ in 0..max_iters {
        let mut any_active = false;
        for w in 0..BATCH_W {
            if !lane_active[w] {
                pairs[w] = (Point::Inf, Point::Inf);
                continue;
            }
            match lane_pt[w] {
                Point::Affine(x, y) => {
                    if (x % w_dp) == 0 {
                        pool.admit(x, y, lane_log[w], lane_len[w] + 1);
                        init_lane(
                            &mut lane_pt[w],
                            &mut lane_log[w],
                            &mut lane_len[w],
                            &mut lane_active[w],
                            &mut launched,
                            rng,
                            &mut c,
                        );
                    } else if lane_len[w] >= chain_cap {
                        init_lane(
                            &mut lane_pt[w],
                            &mut lane_log[w],
                            &mut lane_len[w],
                            &mut lane_active[w],
                            &mut launched,
                            rng,
                            &mut c,
                        );
                    }
                }
                Point::Inf => {
                    init_lane(
                        &mut lane_pt[w],
                        &mut lane_log[w],
                        &mut lane_len[w],
                        &mut lane_active[w],
                        &mut launched,
                        rng,
                        &mut c,
                    );
                }
            }
            if lane_active[w] {
                if let Point::Affine(x, _) = lane_pt[w] {
                    any_active = true;
                    let idx = (x as usize) % WALK_STEPS;
                    pairs[w] = (lane_pt[w], walk_tbl.step_pt[idx]);
                    lane_log[w] = fp_add(lane_log[w], walk_tbl.step_a[idx], n);
                    lane_len[w] += 1;
                    total_walk_steps += 1;
                } else {
                    pairs[w] = (Point::Inf, Point::Inf);
                }
            } else {
                pairs[w] = (Point::Inf, Point::Inf);
            }
        }
        if !any_active {
            break;
        }
        curve.batch_add_counted(&pairs, &mut next_pt, &mut c);
        for w in 0..BATCH_W {
            if lane_active[w] {
                lane_pt[w] = next_pt[w];
            }
        }
    }

    (c, total_walk_steps)
}

/// Negative control precomputation: sample `s_base` uniform random distinguished points
/// (`x % w_dp == 0`) with known logs via incremental `[k_0 + j]P` W=16 batched stepping
/// (ZERO walk basin size-bias).
fn build_random_null_table(
    curve: &Curve,
    s_base: usize,
    w_dp: u64,
    rng: &mut Rng,
) -> (HashMap<u64, (u64, u64)>, OpCounter, u64) {
    let mut c = OpCounter::default();
    let n = curve.order;
    let mut table: HashMap<u64, (u64, u64)> = HashMap::with_capacity(s_base + 16);

    let mut lane_pt = [Point::Inf; BATCH_W];
    let mut lane_log = [0u64; BATCH_W];
    for w in 0..BATCH_W {
        let k0 = 1 + rng.gen_range(n - 1);
        lane_pt[w] = curve.scalar_mul_counted(k0, curve.gen, &mut c);
        lane_log[w] = k0;
    }

    let step_inc = 1u64;
    let step_pt = curve.gen;
    let mut pairs = [(Point::Inf, Point::Inf); BATCH_W];
    let mut next_pt = [Point::Inf; BATCH_W];
    let mut steps = 0u64;
    let max_rounds = ((s_base as u64) * w_dp * 4 / (BATCH_W as u64) + 128) as usize;

    for _ in 0..max_rounds {
        if table.len() >= s_base {
            break;
        }
        for w in 0..BATCH_W {
            if let Point::Affine(x, y) = lane_pt[w] {
                if (x % w_dp) == 0 && table.len() < s_base {
                    table.entry(x).or_insert((lane_log[w], y));
                }
            }
            pairs[w] = (lane_pt[w], step_pt);
            lane_log[w] = fp_add(lane_log[w], step_inc, n);
            steps += 1;
        }
        curve.batch_add_counted(&pairs, &mut next_pt, &mut c);
        lane_pt = next_pt;
    }

    (table, c, steps)
}

/// Cold W=16 batched Montgomery-inversion Pollard rho solver (strictly bounded, 100% verified).
pub fn solve_cyclefree_pollard_rho_w16(curve: &Curve, q: Point, seed: u64) -> (u64, bool, OpCounter, u64, usize) {
    let mut c = OpCounter::default();
    let n = curve.order;
    if q == Point::Inf {
        return (0, true, c, 0, 0);
    }
    if q == curve.gen {
        return (1, true, c, 0, 0);
    }

    let dp_bits: u32 = if curve.bits <= 20 { 3 } else if curve.bits <= 22 { 4 } else { 5 };
    let dp_mask: u64 = (1u64 << dp_bits) - 1;
    let max_rounds_per_attempt: usize = ((1usize << (curve.bits / 2)) * 8).max(512);
    let mut peak_table = 0usize;
    let mut walk_steps = 0u64;

    for attempt in 0..16u64 {
        let mut rng = Rng::new(seed ^ attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let mut step_a = [0u64; WALK_STEPS];
        let mut step_b = [0u64; WALK_STEPS];
        let mut step_pt = [Point::Inf; WALK_STEPS];
        for j in 0..WALK_STEPS {
            let a = 1 + rng.gen_range(n - 1);
            let b = if j % 2 == 0 { 1 + rng.gen_range(n - 1) } else { 0 };
            step_a[j] = a;
            step_b[j] = b;
            let pa = curve.scalar_mul_counted(a, curve.gen, &mut c);
            let pb = if b == 0 {
                Point::Inf
            } else {
                curve.scalar_mul_counted(b, q, &mut c)
            };
            step_pt[j] = curve.add_counted(pa, pb, &mut c);
        }

        let mut lane_a = [0u64; BATCH_W];
        let mut lane_b = [0u64; BATCH_W];
        let mut lane_pt = [Point::Inf; BATCH_W];
        for w in 0..BATCH_W {
            let a = 1 + rng.gen_range(n - 1);
            let b = 1 + rng.gen_range(n - 1);
            lane_a[w] = a;
            lane_b[w] = b;
            let pa = curve.scalar_mul_counted(a, curve.gen, &mut c);
            let pb = curve.scalar_mul_counted(b, q, &mut c);
            lane_pt[w] = curve.add_counted(pa, pb, &mut c);
        }

        let mut table: HashMap<u64, (u64, u64, u64)> = HashMap::with_capacity(512);
        let mut pairs = [(Point::Inf, Point::Inf); BATCH_W];
        let mut next_pt = [Point::Inf; BATCH_W];

        for _round in 0..max_rounds_per_attempt {
            for w in 0..BATCH_W {
                if let Point::Affine(x, y) = lane_pt[w] {
                    if (x & dp_mask) == 0 {
                        if let Some(&(oa, ob, oy)) = table.get(&x) {
                            let (da, db) = if y == oy {
                                (fp_sub(lane_a[w], oa, n), fp_sub(ob, lane_b[w], n))
                            } else {
                                (fp_add(lane_a[w], oa, n), fp_sub(0, fp_add(lane_b[w], ob, n), n))
                            };
                            if db != 0 {
                                let cand = fp_mul(da, fp_inv(db, n), n);
                                if curve.scalar_mul(cand, curve.gen) == q {
                                    peak_table = peak_table.max(table.len());
                                    return (cand, true, c, walk_steps, peak_table);
                                }
                            }
                        } else {
                            table.insert(x, (lane_a[w], lane_b[w], y));
                            if table.len() > peak_table {
                                peak_table = table.len();
                            }
                        }
                    }
                    let idx = (x as usize) % WALK_STEPS;
                    pairs[w] = (lane_pt[w], step_pt[idx]);
                    lane_a[w] = fp_add(lane_a[w], step_a[idx], n);
                    lane_b[w] = fp_add(lane_b[w], step_b[idx], n);
                    walk_steps += 1;
                } else {
                    if lane_b[w] != 0 {
                        let cand = fp_mul(fp_sub(0, lane_a[w], n), fp_inv(lane_b[w], n), n);
                        if curve.scalar_mul(cand, curve.gen) == q {
                            return (cand, true, c, walk_steps, peak_table);
                        }
                    }
                    pairs[w] = (Point::Inf, step_pt[0]);
                    lane_a[w] = fp_add(lane_a[w], step_a[0], n);
                    lane_b[w] = fp_add(lane_b[w], step_b[0], n);
                    walk_steps += 1;
                }
            }
            curve.batch_add_counted(&pairs, &mut next_pt, &mut c);
            lane_pt = next_pt;
        }
    }

    (0, false, c, walk_steps, peak_table)
}

struct OnlineSolveResult {
    x: u64,
    verified: bool,
    hit_table: bool,
    hit_within_k4: bool,
    ops: OpCounter,
    walk_steps: u64,
    /// DPs observed during online walks: `(dp_x, dp_y, offset_from_q, chain_len)`
    observed_dps: Vec<(u64, u64, u64, u64)>,
}

/// Online W=16 Montgomery-batched advice-table solve with honest rho fallback on wave cap.
#[allow(clippy::too_many_arguments)]
fn solve_with_advice_table(
    curve: &Curve,
    walk_tbl: &PurePWalk,
    table: &HashMap<u64, (u64, u64)>,
    q: Point,
    w_dp: u64,
    chain_cap: u64,
    max_waves: usize,
    record_dps: bool,
    online_rng: &mut Rng,
    fallback_seed: u64,
) -> OnlineSolveResult {
    let mut c = OpCounter::default();
    let n = curve.order;
    let mut observed_dps: Vec<(u64, u64, u64, u64)> = Vec::new();
    let mut total_walk_steps = 0u64;
    let mut completed_walks = 0usize;

    for _wave in 0..max_waves {
        let mut lane_pt = [Point::Inf; BATCH_W];
        let mut lane_off = [0u64; BATCH_W];
        let mut lane_len = [0u64; BATCH_W];
        let mut lane_active = [true; BATCH_W];
        let mut init_pairs = [(Point::Inf, Point::Inf); BATCH_W];

        for w in 0..BATCH_W {
            let r = 1 + online_rng.gen_range(n - 1);
            let rp = curve.scalar_mul_counted(r, curve.gen, &mut c);
            init_pairs[w] = (q, rp);
            lane_off[w] = r;
        }
        curve.batch_add_counted(&init_pairs, &mut lane_pt, &mut c);

        let mut pairs = [(Point::Inf, Point::Inf); BATCH_W];
        let mut next_pt = [Point::Inf; BATCH_W];

        for _step in 0..=chain_cap {
            let mut any_active = false;
            for w in 0..BATCH_W {
                if !lane_active[w] {
                    pairs[w] = (Point::Inf, Point::Inf);
                    continue;
                }
                match lane_pt[w] {
                    Point::Affine(x, y) => {
                        if (x % w_dp) == 0 {
                            completed_walks += 1;
                            if record_dps {
                                observed_dps.push((x, y, lane_off[w], lane_len[w] + 1));
                            }
                            if let Some(&(log_d, dy)) = table.get(&x) {
                                // Check both positive (+log_d) and negation (-log_d) match
                                let cand = if y == dy {
                                    fp_sub(log_d, lane_off[w], n)
                                } else {
                                    fp_sub(fp_sub(0, log_d, n), lane_off[w], n)
                                };
                                if curve.scalar_mul(cand, curve.gen) == q {
                                    return OnlineSolveResult {
                                        x: cand,
                                        verified: true,
                                        hit_table: true,
                                        hit_within_k4: completed_walks <= K_EVAL_WALKS,
                                        ops: c,
                                        walk_steps: total_walk_steps,
                                        observed_dps,
                                    };
                                }
                            }
                            lane_active[w] = false;
                            pairs[w] = (Point::Inf, Point::Inf);
                        } else if lane_len[w] >= chain_cap {
                            completed_walks += 1;
                            lane_active[w] = false;
                            pairs[w] = (Point::Inf, Point::Inf);
                        } else {
                            any_active = true;
                            let idx = (x as usize) % WALK_STEPS;
                            pairs[w] = (lane_pt[w], walk_tbl.step_pt[idx]);
                            lane_off[w] = fp_add(lane_off[w], walk_tbl.step_a[idx], n);
                            lane_len[w] += 1;
                            total_walk_steps += 1;
                        }
                    }
                    Point::Inf => {
                        // Q + [lane_off]P == Inf => x = -lane_off mod n
                        let cand = fp_sub(0, lane_off[w], n);
                        if curve.scalar_mul(cand, curve.gen) == q {
                            return OnlineSolveResult {
                                x: cand,
                                verified: true,
                                hit_table: true,
                                hit_within_k4: completed_walks < K_EVAL_WALKS,
                                ops: c,
                                walk_steps: total_walk_steps,
                                observed_dps,
                            };
                        }
                        completed_walks += 1;
                        lane_active[w] = false;
                        pairs[w] = (Point::Inf, Point::Inf);
                    }
                }
            }
            if !any_active {
                break;
            }
            curve.batch_add_counted(&pairs, &mut next_pt, &mut c);
            for w in 0..BATCH_W {
                if lane_active[w] {
                    lane_pt[w] = next_pt[w];
                }
            }
        }
    }

    // Honest fallback to W=16 Pollard rho
    let (fx, fok, fops, fsteps, _) = solve_cyclefree_pollard_rho_w16(curve, q, fallback_seed);
    c.add_assign(&fops);
    OnlineSolveResult {
        x: fx,
        verified: fok,
        hit_table: false,
        hit_within_k4: false,
        ops: c,
        walk_steps: total_walk_steps + fsteps,
        observed_dps,
    }
}

#[derive(Clone, Debug)]
pub struct Panel2ArmRow {
    pub bits: u32,
    pub arm: &'static str,
    pub s_base: usize,
    pub s_active: usize,
    pub s_peak: usize,
    pub w_dp: u64,
    pub targets: usize,
    pub verified: usize,
    pub mean_precomp_ops30: f64,
    pub mean_precomp_steps: f64,
    pub mean_online_ops30_all: f64,
    pub mean_online_steps_all: f64,
    pub mean_online_ops30_r3: f64,
    pub mean_online_steps_r3: f64,
    pub table_hit_rate_all: f64,
    pub table_hit_rate_r3: f64,
    pub eps4_all: f64,
    pub eps4_r3: f64,
    pub mean_cold_total_ops30: f64,
    pub mean_amort256_total_ops30: f64,
    pub tmd_prod_s_active_all: f64,
    pub tmd_prod_s_active_r3: f64,
    pub tmd_prod_s_peak_r3: f64,
    pub wall_ms_total: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub curves: Vec<(u32, u64, u64, u64, u64)>, // (bits, p, a, b, order)
    pub rows: Vec<Panel2ArmRow>,
    pub total_solves: usize,
    pub total_verified: usize,
    pub exact_recovery_rate: f64,
    pub max_working_pool_ratio: f64,
    pub min_tmd_product_active: f64,
    pub min_tmd_product_peak: f64,
    pub min_null_vs_standard_ops30: f64,
    pub r3_ratio_065_vs_100_ops30: [f64; 3],
    pub r3_ratio_075_vs_100_ops30: [f64; 3],
    pub precomp_saving_065: f64,
    pub precomp_saving_075: f64,
}

#[derive(Clone, Copy)]
enum Panel2Arm {
    BlStandard,
    BlResel065,
    BlResel075,
    BlRandomNull,
    ColdRhoW16,
}

impl Panel2Arm {
    const ALL: [Panel2Arm; 5] = [
        Panel2Arm::BlStandard,
        Panel2Arm::BlResel065,
        Panel2Arm::BlResel075,
        Panel2Arm::BlRandomNull,
        Panel2Arm::ColdRhoW16,
    ];

    fn name(self) -> &'static str {
        match self {
            Panel2Arm::BlStandard => "bl_standard_advice",
            Panel2Arm::BlResel065 => "bl_reselected_065T",
            Panel2Arm::BlResel075 => "bl_reselected_075T",
            Panel2Arm::BlRandomNull => "bl_random_null",
            Panel2Arm::ColdRhoW16 => "cyclefree_pollard_rho_w16",
        }
    }
}

pub fn run_panel2(
    curve_seed: u64,
    walk_seed: u64,
    target_seed: u64,
    precomp_seed: u64,
    online_seed: u64,
    rho_seed: u64,
) -> Panel2Summary {
    let mut curve_rng = Rng::new(curve_seed);
    let mut walk_rng = Rng::new(walk_seed);
    let mut tgt_rng = Rng::new(target_seed);
    let mut used = HashSet::new();

    let mut curve_meta = Vec::new();
    let mut rows = Vec::with_capacity(15);
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;
    let mut max_working_pool_ratio = 0.0f64;
    let mut min_tmd_active = f64::INFINITY;
    let mut min_tmd_peak = f64::INFINITY;
    let mut min_null_vs_std = f64::INFINITY;
    let mut r3_065 = [0.0f64; 3];
    let mut r3_075 = [0.0f64; 3];
    let mut precomp_sav_065_acc = 0.0f64;
    let mut precomp_sav_075_acc = 0.0f64;

    for (rung_idx, (&bits, (&s_base, &w_dp))) in PANEL2_RUNGS
        .iter()
        .zip(PANEL2_S_BASE.iter().zip(PANEL2_W_DP.iter()))
        .enumerate()
    {
        let curves = generate_prime_order_curves(bits, CURVES_PER_RUNG, &mut curve_rng, &mut used);
        let chain_cap = CHAIN_CAP_MULT * w_dp;
        let working_cap = WORKING_POOL_CAP_MULT * s_base;

        let mut walk_tables = Vec::with_capacity(CURVES_PER_RUNG);
        let mut curve_targets: Vec<Vec<(u64, Point)>> = Vec::with_capacity(CURVES_PER_RUNG);

        for c in &curves {
            curve_meta.push((c.bits, c.p, c.a, c.b, c.order));
            walk_tables.push(PurePWalk::build(c, &mut walk_rng));
            let mut tgts = Vec::with_capacity(TARGETS_PER_CURVE);
            for _ in 0..TARGETS_PER_CURVE {
                let x = 1 + tgt_rng.gen_range(c.order - 1);
                let q = c.scalar_mul(x, c.gen);
                tgts.push((x, q));
            }
            curve_targets.push(tgts);
        }

        let mut rung_arm_rows: Vec<Panel2ArmRow> = Vec::with_capacity(5);

        for (arm_idx, &arm) in Panel2Arm::ALL.iter().enumerate() {
            let t0 = Instant::now();
            let s_active = match arm {
                Panel2Arm::BlStandard | Panel2Arm::BlRandomNull => s_base,
                Panel2Arm::BlResel065 => ((0.65 * (s_base as f64)).round() as usize).max(1),
                Panel2Arm::BlResel075 => ((0.75 * (s_base as f64)).round() as usize).max(1),
                Panel2Arm::ColdRhoW16 => 0,
            };

            let mut precomp_ops_sum = 0.0f64;
            let mut precomp_steps_sum = 0.0f64;
            let mut online_ops_all_sum = 0.0f64;
            let mut online_steps_all_sum = 0.0f64;
            let mut online_ops_r3_sum = 0.0f64;
            let mut online_steps_r3_sum = 0.0f64;
            let mut hits_all = 0usize;
            let mut hits_r3 = 0usize;
            let mut eps4_all_cnt = 0usize;
            let mut eps4_r3_cnt = 0usize;
            let mut ver_cnt = 0usize;
            let mut s_peak_max = s_active;
            let mut mean_order_sum = 0.0f64;

            for (ci, curve) in curves.iter().enumerate() {
                mean_order_sum += curve.order as f64;
                let walk_tbl = &walk_tables[ci];
                let mut prng = Rng::new(
                    precomp_seed
                        ^ ((rung_idx as u64) << 16)
                        ^ ((ci as u64) << 8)
                        ^ (arm_idx as u64),
                );
                let mut orng = Rng::new(
                    online_seed
                        ^ ((rung_idx as u64) << 16)
                        ^ ((ci as u64) << 8)
                        ^ (arm_idx as u64),
                );

                match arm {
                    Panel2Arm::ColdRhoW16 => {
                        for (ti, &(true_x, q)) in curve_targets[ci].iter().enumerate() {
                            let fseed = rho_seed
                                ^ ((rung_idx as u64) << 24)
                                ^ ((ci as u64) << 16)
                                ^ (ti as u64);
                            let (rx, ok, ops, wsteps, pk) =
                                solve_cyclefree_pollard_rho_w16(curve, q, fseed);
                            if ok && rx == true_x {
                                ver_cnt += 1;
                            }
                            if pk > s_peak_max {
                                s_peak_max = pk;
                            }
                            online_ops_all_sum += ops.ops30() as f64;
                            online_steps_all_sum += wsteps as f64;
                            if ti >= (ROUNDS_PER_CURVE - 1) * TARGETS_PER_ROUND {
                                online_ops_r3_sum += ops.ops30() as f64;
                                online_steps_r3_sum += wsteps as f64;
                            }
                        }
                    }
                    Panel2Arm::BlRandomNull => {
                        let (table, pops, psteps) =
                            build_random_null_table(curve, s_base, w_dp, &mut prng);
                        precomp_ops_sum += pops.ops30() as f64;
                        precomp_steps_sum += psteps as f64;
                        s_peak_max = s_peak_max.max(table.len());

                        for (ti, &(true_x, q)) in curve_targets[ci].iter().enumerate() {
                            let fseed = rho_seed
                                ^ ((rung_idx as u64) << 24)
                                ^ ((ci as u64) << 16)
                                ^ (ti as u64);
                            let res = solve_with_advice_table(
                                curve,
                                walk_tbl,
                                &table,
                                q,
                                w_dp,
                                chain_cap,
                                2,
                                false,
                                &mut orng,
                                fseed,
                            );
                            if res.verified && res.x == true_x {
                                ver_cnt += 1;
                            }
                            if res.hit_table {
                                hits_all += 1;
                            }
                            if res.hit_within_k4 {
                                eps4_all_cnt += 1;
                            }
                            online_ops_all_sum += res.ops.ops30() as f64;
                            online_steps_all_sum += res.walk_steps as f64;
                            if ti >= (ROUNDS_PER_CURVE - 1) * TARGETS_PER_ROUND {
                                online_ops_r3_sum += res.ops.ops30() as f64;
                                online_steps_r3_sum += res.walk_steps as f64;
                                if res.hit_table {
                                    hits_r3 += 1;
                                }
                                if res.hit_within_k4 {
                                    eps4_r3_cnt += 1;
                                }
                            }
                        }
                    }
                    Panel2Arm::BlStandard | Panel2Arm::BlResel065 | Panel2Arm::BlResel075 => {
                        let is_reselect = !matches!(arm, Panel2Arm::BlStandard);
                        let init_walks = POOL_RATIO_R * s_active;
                        let mut pool = WorkingPool::new(working_cap);
                        let (pops, psteps) = run_offline_dp_precomp(
                            curve,
                            walk_tbl,
                            init_walks,
                            w_dp,
                            chain_cap,
                            &mut prng,
                            &mut pool,
                        );
                        precomp_ops_sum += pops.ops30() as f64;
                        precomp_steps_sum += psteps as f64;
                        let mut active_table = pool.select_top(s_active);

                        for round in 0..ROUNDS_PER_CURVE {
                            let start_t = round * TARGETS_PER_ROUND;
                            let end_t = start_t + TARGETS_PER_ROUND;
                            for (offset, &(true_x, q)) in
                                curve_targets[ci][start_t..end_t].iter().enumerate()
                            {
                                let ti = start_t + offset;
                                let fseed = rho_seed
                                    ^ ((rung_idx as u64) << 24)
                                    ^ ((ci as u64) << 16)
                                    ^ (ti as u64);
                                let res = solve_with_advice_table(
                                    curve,
                                    walk_tbl,
                                    &active_table,
                                    q,
                                    w_dp,
                                    chain_cap,
                                    8,
                                    is_reselect,
                                    &mut orng,
                                    fseed,
                                );
                                if res.verified && res.x == true_x {
                                    ver_cnt += 1;
                                    if is_reselect {
                                        for &(dx, dy, off_q, clen) in &res.observed_dps {
                                            let log_d = fp_add(res.x, off_q, curve.order);
                                            pool.admit(dx, dy, log_d, clen);
                                        }
                                    }
                                }
                                if res.hit_table {
                                    hits_all += 1;
                                }
                                if res.hit_within_k4 {
                                    eps4_all_cnt += 1;
                                }
                                online_ops_all_sum += res.ops.ops30() as f64;
                                online_steps_all_sum += res.walk_steps as f64;
                                if round == ROUNDS_PER_CURVE - 1 {
                                    online_ops_r3_sum += res.ops.ops30() as f64;
                                    online_steps_r3_sum += res.walk_steps as f64;
                                    if res.hit_table {
                                        hits_r3 += 1;
                                    }
                                    if res.hit_within_k4 {
                                        eps4_r3_cnt += 1;
                                    }
                                }
                            }
                            if is_reselect && round + 1 < ROUNDS_PER_CURVE {
                                active_table = pool.select_top(s_active);
                            }
                        }

                        let pk = if is_reselect {
                            pool.max_observed
                        } else {
                            active_table.len()
                        };
                        if pk > s_peak_max {
                            s_peak_max = pk;
                        }
                        if is_reselect {
                            assert!(
                                pool.max_observed <= working_cap,
                                "working pool cap breached"
                            );
                            let ratio = (pool.max_observed as f64) / (s_base as f64);
                            if ratio > max_working_pool_ratio {
                                max_working_pool_ratio = ratio;
                            }
                        }
                    }
                }
            }

            let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
            let n_all = (CURVES_PER_RUNG * TARGETS_PER_CURVE) as f64;
            let n_r3 = (CURVES_PER_RUNG * TARGETS_PER_ROUND) as f64;
            let n_curves = CURVES_PER_RUNG as f64;
            let mean_n = mean_order_sum / n_curves;

            let mean_pre_ops = precomp_ops_sum / n_curves;
            let mean_pre_steps = precomp_steps_sum / n_curves;
            let mean_on_ops_all = online_ops_all_sum / n_all;
            let mean_on_steps_all = online_steps_all_sum / n_all;
            let mean_on_ops_r3 = online_ops_r3_sum / n_r3;
            let mean_on_steps_r3 = online_steps_r3_sum / n_r3;

            let tmd_act_all = (s_active as f64) * mean_on_steps_all * mean_on_steps_all / mean_n;
            let tmd_act_r3 = (s_active as f64) * mean_on_steps_r3 * mean_on_steps_r3 / mean_n;
            let tmd_pk_r3 = (s_peak_max as f64) * mean_on_steps_r3 * mean_on_steps_r3 / mean_n;

            if matches!(
                arm,
                Panel2Arm::BlStandard | Panel2Arm::BlResel065 | Panel2Arm::BlResel075
            ) {
                if tmd_act_all < min_tmd_active {
                    min_tmd_active = tmd_act_all;
                }
                if tmd_act_r3 < min_tmd_active {
                    min_tmd_active = tmd_act_r3;
                }
                if tmd_pk_r3 < min_tmd_peak {
                    min_tmd_peak = tmd_pk_r3;
                }
            }

            total_solves += CURVES_PER_RUNG * TARGETS_PER_CURVE;
            total_verified += ver_cnt;

            rung_arm_rows.push(Panel2ArmRow {
                bits,
                arm: arm.name(),
                s_base,
                s_active,
                s_peak: s_peak_max,
                w_dp,
                targets: CURVES_PER_RUNG * TARGETS_PER_CURVE,
                verified: ver_cnt,
                mean_precomp_ops30: mean_pre_ops,
                mean_precomp_steps: mean_pre_steps,
                mean_online_ops30_all: mean_on_ops_all,
                mean_online_steps_all: mean_on_steps_all,
                mean_online_ops30_r3: mean_on_ops_r3,
                mean_online_steps_r3: mean_on_steps_r3,
                table_hit_rate_all: (hits_all as f64) / n_all,
                table_hit_rate_r3: (hits_r3 as f64) / n_r3,
                eps4_all: (eps4_all_cnt as f64) / n_all,
                eps4_r3: (eps4_r3_cnt as f64) / n_r3,
                mean_cold_total_ops30: mean_pre_ops + mean_on_ops_all,
                mean_amort256_total_ops30: mean_pre_ops / (TARGETS_PER_CURVE as f64)
                    + mean_on_ops_all,
                tmd_prod_s_active_all: tmd_act_all,
                tmd_prod_s_active_r3: tmd_act_r3,
                tmd_prod_s_peak_r3: tmd_pk_r3,
                wall_ms_total: wall_ms,
            });
        }

        let std_row = &rung_arm_rows[0];
        let r065_row = &rung_arm_rows[1];
        let r075_row = &rung_arm_rows[2];
        let null_row = &rung_arm_rows[3];

        let null_ratio = null_row.mean_online_ops30_all / std_row.mean_online_ops30_all.max(1.0);
        if null_ratio < min_null_vs_std {
            min_null_vs_std = null_ratio;
        }
        r3_065[rung_idx] = r065_row.mean_online_ops30_r3 / std_row.mean_online_ops30_r3.max(1.0);
        r3_075[rung_idx] = r075_row.mean_online_ops30_r3 / std_row.mean_online_ops30_r3.max(1.0);
        precomp_sav_065_acc += 1.0 - (r065_row.mean_precomp_ops30 / std_row.mean_precomp_ops30);
        precomp_sav_075_acc += 1.0 - (r075_row.mean_precomp_ops30 / std_row.mean_precomp_ops30);

        rows.extend(rung_arm_rows);
    }

    Panel2Summary {
        curves: curve_meta,
        rows,
        total_solves,
        total_verified,
        exact_recovery_rate: (total_verified as f64) / (total_solves as f64),
        max_working_pool_ratio,
        min_tmd_product_active: min_tmd_active,
        min_tmd_product_peak: min_tmd_peak,
        min_null_vs_standard_ops30: min_null_vs_std,
        r3_ratio_065_vs_100_ops30: r3_065,
        r3_ratio_075_vs_100_ops30: r3_075,
        precomp_saving_065: precomp_sav_065_acc / 3.0,
        precomp_saving_075: precomp_sav_075_acc / 3.0,
    }
}
