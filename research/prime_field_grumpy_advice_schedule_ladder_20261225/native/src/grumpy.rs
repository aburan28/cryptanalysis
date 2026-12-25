#![forbid(unsafe_code)]

use crate::ec::{gcd_u64, mod_inv, Rng};

pub const PANEL1_PRIMES: [u64; 6] = [1031, 4099, 16411, 65537, 262147, 1048583];
pub const PANEL1_RUNG_LABELS: [&str; 6] = ["2^10", "2^12", "2^14", "2^16", "2^18", "2^20"];
pub const NULL_B_COMPOSITE: u64 = 2062;
pub const MC_TARGETS_PER_CELL: usize = 2048;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Schedule {
    BsgsStandard,
    Grumpy1g,
    Grumpy2g,
    Grumpy3gTiered,
}

impl Schedule {
    pub const ALL: [Schedule; 4] = [
        Schedule::BsgsStandard,
        Schedule::Grumpy1g,
        Schedule::Grumpy2g,
        Schedule::Grumpy3gTiered,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Schedule::BsgsStandard => "bsgs_standard",
            Schedule::Grumpy1g => "grumpy_giants_1g",
            Schedule::Grumpy2g => "grumpy_giants_2g",
            Schedule::Grumpy3gTiered => "grumpy_giants_3g_tiered",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MatchArm {
    Plain,
    Negation,
}

impl MatchArm {
    pub const ALL: [MatchArm; 2] = [MatchArm::Plain, MatchArm::Negation];

    pub fn name(self) -> &'static str {
        match self {
            MatchArm::Plain => "plain",
            MatchArm::Negation => "negation",
        }
    }
}

/// Deterministic store-all schedule generator: returns `(class c in 0..4, offset u in 0..l)`
/// representing the group element `(c * x + u) mod l`.
#[inline]
pub fn schedule_step(l: u64, sched: Schedule, arm: MatchArm, t: u64) -> (usize, u64) {
    let lf = l as f64;
    let sq = lf.sqrt();
    match (sched, arm) {
        (Schedule::BsgsStandard, MatchArm::Plain) => {
            let m = (sq.round() as u64).max(1);
            if t < m {
                (0, t % l)
            } else {
                let j = t - m;
                let prod = ((j as u128) * (m as u128) % (l as u128)) as u64;
                (1, if prod == 0 { 0 } else { l - prod })
            }
        }
        (Schedule::BsgsStandard, MatchArm::Negation) => {
            let m = ((lf / 2.0).sqrt().round() as u64).max(1);
            if t < m {
                (0, t % l)
            } else {
                let j = t - m;
                let off = (((2 * j + 1) as u128) * (m as u128) % (l as u128)) as u64;
                (1, off)
            }
        }
        (Schedule::Grumpy1g, MatchArm::Plain) => {
            let m = (sq.round() as u64).max(1);
            let k = t / 2;
            if t.is_multiple_of(2) {
                (0, k % l)
            } else {
                let prod = ((k as u128) * (m as u128) % (l as u128)) as u64;
                (1, if prod == 0 { 0 } else { l - prod })
            }
        }
        (Schedule::Grumpy1g, MatchArm::Negation) => {
            let m = ((lf / 2.0).sqrt().round() as u64).max(1);
            let k = t / 2;
            if t.is_multiple_of(2) {
                (0, k % l)
            } else {
                let off = (((2 * k + 1) as u128) * (m as u128) % (l as u128)) as u64;
                (1, off)
            }
        }
        (Schedule::Grumpy2g, MatchArm::Plain) => {
            let s = ((0.55 * sq).round() as u64).max(1);
            let d2 = (5 * l) / 8;
            let k = t / 3;
            match t % 3 {
                0 => (0, k % l),
                1 => (1, (((k as u128) * (s as u128)) % (l as u128)) as u64),
                _ => (2, (((d2 as u128) + (k as u128) * ((s + 1) as u128)) % (l as u128)) as u64),
            }
        }
        (Schedule::Grumpy2g, MatchArm::Negation) => {
            let s = ((0.40 * sq).round() as u64).max(1);
            let d2 = (11 * l) / 16;
            let k = t / 3;
            match t % 3 {
                0 => (0, k % l),
                1 => (1, (((k as u128) * ((2 * s) as u128)) % (l as u128)) as u64),
                _ => (2, (((d2 as u128) + (k as u128) * ((2 * s + 1) as u128)) % (l as u128)) as u64),
            }
        }
        (Schedule::Grumpy3gTiered, MatchArm::Plain) => {
            let s = ((0.55 * sq).round() as u64).max(1);
            let d2 = (11 * l) / 16;
            let d3 = (7 * l) / 16;
            if t < 3 * s {
                let k = t / 3;
                match t % 3 {
                    0 => (0, k % l),
                    1 => (1, (((k as u128) * (s as u128)) % (l as u128)) as u64),
                    _ => (2, (((d2 as u128) + (k as u128) * ((s + 1) as u128)) % (l as u128)) as u64),
                }
            } else {
                let rem = t - 3 * s;
                let k = rem / 3;
                match rem % 3 {
                    0 => (1, ((((s + k) as u128) * (s as u128)) % (l as u128)) as u64),
                    1 => (2, (((d2 as u128) + ((s + k) as u128) * ((s + 1) as u128)) % (l as u128)) as u64),
                    _ => (3, (((d3 as u128) + (k as u128) * ((s + 2) as u128)) % (l as u128)) as u64),
                }
            }
        }
        (Schedule::Grumpy3gTiered, MatchArm::Negation) => {
            let s = ((0.40 * sq).round() as u64).max(1);
            let d2 = (11 * l) / 16;
            let d3 = (5 * l) / 16;
            if t < 3 * s {
                let k = t / 3;
                match t % 3 {
                    0 => (0, k % l),
                    1 => (1, ((((2 * k + 1) as u128) * (s as u128)) % (l as u128)) as u64),
                    _ => (2, (((d2 as u128) + (k as u128) * ((2 * s + 1) as u128)) % (l as u128)) as u64),
                }
            } else {
                let rem = t - 3 * s;
                let k = rem / 2;
                if rem.is_multiple_of(2) {
                    (1, ((((2 * (s + k) + 1) as u128) * (s as u128)) % (l as u128)) as u64)
                } else {
                    (3, (((d3 as u128) + (k as u128) * ((2 * s + 3) as u128)) % (l as u128)) as u64)
                }
            }
        }
    }
}

#[inline]
fn mark_bit(bits: &mut [u64], x: u64, cov_cnt: &mut u64) {
    let word = (x >> 6) as usize;
    let mask = 1u64 << (x & 63);
    if (bits[word] & mask) == 0 {
        bits[word] |= mask;
        *cov_cnt += 1;
    }
}

#[derive(Clone, Debug)]
pub struct CoveredSetResult {
    pub exact_sum_num: u128,
    pub exact_mean_steps: f64,
    pub exact_c: f64,
    pub cov_at_1p5_frac: f64,
    pub horizon_steps: u64,
    pub peak_memory: u64,
    pub full_coverage: bool,
}

/// Instrument 1: Exact Covered-Set Counter (zero sampling variance).
/// Computes `exact_sum_num = sum_{t=0}^{M-1} (l - |C_t|)` via class-grouped bitset marking.
/// Shares zero marking code with Instrument 2 (`per_target_simulate`).
pub fn covered_set_exact(l: u64, sched: Schedule, arm: MatchArm) -> CoveredSetResult {
    let n_words = (l as usize).div_ceil(64);
    let mut bits = vec![0u64; n_words];
    let mut cov_cnt = 0u64;
    let mut by_class: [Vec<u64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];

    // Precompute modular inverses for nonzero deltas in 1..=6
    let mut inv_pos = [None; 7];
    let mut inv_neg = [None; 7];
    for d in 1..=6usize {
        if let Some(iv) = mod_inv(d as u64, l) {
            inv_pos[d] = Some(iv);
            inv_neg[d] = Some(if iv == 0 { 0 } else { l - iv });
        }
    }

    let sq = (l as f64).sqrt();
    let n15 = (1.5 * sq).round() as u64;
    let mut cov15 = 0u64;
    let mut sum_uncov: u128 = 0;
    let max_steps = ((3.5 * sq) as u64) + 128;
    let negate = arm == MatchArm::Negation;

    let mut step = 0u64;
    for t in 0..max_steps {
        if cov_cnt >= l {
            break;
        }
        if t == n15 {
            cov15 = cov_cnt;
        }
        sum_uncov += (l - cov_cnt) as u128;

        let (c, u) = schedule_step(l, sched, arm, t);

        // Positive matches against every other class c2 != c:
        // (c - c2) * x == (u2 - u) mod l
        for (c2, list) in by_class.iter().enumerate() {
            if c2 == c || list.is_empty() {
                continue;
            }
            let diff = c.abs_diff(c2);
            let inv_opt = if c > c2 { inv_pos[diff] } else { inv_neg[diff] };
            if let Some(inv) = inv_opt {
                if inv == 1 {
                    for &u2 in list {
                        let x = if u2 >= u { u2 - u } else { u2 + l - u };
                        mark_bit(&mut bits, x, &mut cov_cnt);
                    }
                } else if inv == l - 1 {
                    for &u2 in list {
                        let x = if u >= u2 { u - u2 } else { u + l - u2 };
                        mark_bit(&mut bits, x, &mut cov_cnt);
                    }
                } else {
                    let inv128 = inv as u128;
                    let l128 = l as u128;
                    for &u2 in list {
                        let rhs = if u2 >= u { u2 - u } else { u2 + l - u };
                        let x = ((rhs as u128) * inv128 % l128) as u64;
                        mark_bit(&mut bits, x, &mut cov_cnt);
                    }
                }
            }
        }

        // Negation matches against all classes c2 where c + c2 > 0:
        // (c + c2) * x == -(u + u2) mod l
        if negate {
            for (c2, list) in by_class.iter().enumerate() {
                let sum_c = c + c2;
                if sum_c == 0 || list.is_empty() {
                    continue;
                }
                if let Some(inv) = inv_pos[sum_c] {
                    let inv128 = inv as u128;
                    let l128 = l as u128;
                    for &u2 in list {
                        let s_u = {
                            let s = u + u2;
                            if s >= l { s - l } else { s }
                        };
                        let neg_s = if s_u == 0 { 0 } else { l - s_u };
                        let x = if inv == 1 {
                            neg_s
                        } else {
                            ((neg_s as u128) * inv128 % l128) as u64
                        };
                        mark_bit(&mut bits, x, &mut cov_cnt);
                    }
                }
            }
            // Self-negation: 2*c * x == -2*u mod l (for c > 0)
            if c > 0 {
                if let Some(inv) = inv_pos[2 * c] {
                    let two_u = {
                        let s = u + u;
                        if s >= l { s - l } else { s }
                    };
                    let neg_two_u = if two_u == 0 { 0 } else { l - two_u };
                    let x = (((neg_two_u as u128) * (inv as u128)) % (l as u128)) as u64;
                    mark_bit(&mut bits, x, &mut cov_cnt);
                }
            }
        }

        by_class[c].push(u);
        step = t + 1;
    }

    if step <= n15 {
        cov15 = cov_cnt;
    }

    let exact_mean = (sum_uncov as f64) / (l as f64);
    CoveredSetResult {
        exact_sum_num: sum_uncov,
        exact_mean_steps: exact_mean,
        exact_c: exact_mean / sq,
        cov_at_1p5_frac: (cov15 as f64) / (l as f64),
        horizon_steps: step,
        peak_memory: step,
        full_coverage: cov_cnt == l,
    }
}

/// EXP-GRUMPY-eb8675 POS-CLASSICAL anchor: static BSGS with `m = round(0.75 * sqrt(l))`
/// evaluated at `n = round(1.5 * sqrt(l))` (exact asymptote 0.5625).
pub fn pos_classical_cov15(l: u64) -> f64 {
    let sq = (l as f64).sqrt();
    let m = (0.75 * sq).round() as u64;
    let n15 = (1.5 * sq).round() as u64;
    let g_steps = n15.saturating_sub(m);
    let n_words = (l as usize).div_ceil(64);
    let mut bits = vec![0u64; n_words];
    let mut cov = 0u64;
    for j in 0..g_steps {
        let base = ((j as u128) * (m as u128) % (l as u128)) as u64;
        for i in 0..m {
            let x = (base + i) % l;
            mark_bit(&mut bits, x, &mut cov);
        }
    }
    (cov as f64) / (l as f64)
}

/// Reusable open-addressed hash table for Instrument 2 (zero per-target allocations).
pub struct ColliderTable {
    keys: Vec<u64>,
    vals: Vec<(usize, u64, i8)>, // (class c, offset u, canonical sign +1/-1)
    gen: Vec<u32>,
    cur_gen: u32,
    mask: usize,
}

impl ColliderTable {
    pub fn new(min_cap: usize) -> Self {
        let cap = min_cap.next_power_of_two().max(256);
        Self {
            keys: vec![0; cap],
            vals: vec![(0, 0, 1); cap],
            gen: vec![0; cap],
            cur_gen: 1,
            mask: cap - 1,
        }
    }

    pub fn clear(&mut self) {
        self.cur_gen = self.cur_gen.wrapping_add(1);
        if self.cur_gen == 0 {
            self.gen.fill(0);
            self.cur_gen = 1;
        }
    }

    #[inline]
    fn hash_slot(&self, key: u64) -> usize {
        let mut z = key.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        z ^= z >> 30;
        (z as usize) & self.mask
    }

    pub fn insert_or_get(&mut self, key: u64, val: (usize, u64, i8)) -> Option<(usize, u64, i8)> {
        let mut idx = self.hash_slot(key);
        for _ in 0..=self.mask {
            if self.gen[idx] != self.cur_gen {
                self.gen[idx] = self.cur_gen;
                self.keys[idx] = key;
                self.vals[idx] = val;
                return None;
            }
            if self.keys[idx] == key {
                return Some(self.vals[idx]);
            }
            idx = (idx + 1) & self.mask;
        }
        None
    }
}

#[derive(Clone, Copy, Debug)]
pub struct TargetSimOutcome {
    pub steps: u64,
    pub solved_unique: bool,
    pub ambiguous_collisions: u64,
}

/// Instrument 2: Independent Per-Target Group-Element Simulator.
/// Computes actual element `v = (c*x + u) mod l` (canonicalized under negation arm) and solves
/// linear congruences ONLY when `gcd(A, l) == 1`, verifying `x_rec == target_x`.
pub fn per_target_simulate(
    l: u64,
    sched: Schedule,
    arm: MatchArm,
    target_x: u64,
    tbl: &mut ColliderTable,
) -> TargetSimOutcome {
    tbl.clear();
    let max_steps = ((3.5 * (l as f64).sqrt()) as u64) + 128;
    let negate = arm == MatchArm::Negation;
    let mut ambig = 0u64;

    for t in 0..max_steps {
        let (c, u) = schedule_step(l, sched, arm, t);
        let v = (((c as u128) * (target_x as u128) + (u as u128)) % (l as u128)) as u64;
        let (key, sign) = if negate {
            let neg_v = if v == 0 { 0 } else { l - v };
            if v <= neg_v { (v, 1i8) } else { (neg_v, -1i8) }
        } else {
            (v, 1i8)
        };

        // Check self-negation collision: v == -v mod l (i.e., 2*v == 0 mod l) with c > 0
        if negate && c > 0 && (2 * v).is_multiple_of(l) {
            let a_coeff = (2 * c) as u64;
            if gcd_u64(a_coeff, l) == 1 {
                let two_u = (2 * u) % l;
                let rhs = if two_u == 0 { 0 } else { l - two_u };
                if let Some(inv) = mod_inv(a_coeff, l) {
                    let x_rec = (((rhs as u128) * (inv as u128)) % (l as u128)) as u64;
                    if x_rec == target_x {
                        return TargetSimOutcome {
                            steps: t + 1,
                            solved_unique: true,
                            ambiguous_collisions: ambig,
                        };
                    }
                }
            } else {
                ambig += 1;
            }
        }

        if let Some((c2, u2, sign2)) = tbl.insert_or_get(key, (c, u, sign)) {
            // Form linear congruence A*x == B (mod l)
            let (a_signed, b_mod): (i64, u64) = if !negate || sign == sign2 {
                // c*x + u == c2*x + u2 (mod l) => (c - c2)*x == (u2 - u) (mod l)
                let a = (c as i64) - (c2 as i64);
                let b = if u2 >= u { u2 - u } else { u2 + l - u };
                (a, b)
            } else {
                // c*x + u == -(c2*x + u2) (mod l) => (c + c2)*x == -(u + u2) (mod l)
                let a = (c as i64) + (c2 as i64);
                let s = (u + u2) % l;
                let b = if s == 0 { 0 } else { l - s };
                (a, b)
            };

            if a_signed != 0 {
                let (a_abs, rhs) = if a_signed > 0 {
                    (a_signed as u64, b_mod)
                } else {
                    ((-a_signed) as u64, if b_mod == 0 { 0 } else { l - b_mod })
                };
                if gcd_u64(a_abs, l) == 1 {
                    if let Some(inv) = mod_inv(a_abs, l) {
                        let x_rec = (((rhs as u128) * (inv as u128)) % (l as u128)) as u64;
                        if x_rec == target_x {
                            return TargetSimOutcome {
                                steps: t + 1,
                                solved_unique: true,
                                ambiguous_collisions: ambig,
                            };
                        }
                    }
                } else {
                    ambig += 1;
                }
            }
        }
    }

    TargetSimOutcome {
        steps: max_steps,
        solved_unique: false,
        ambiguous_collisions: ambig,
    }
}

#[derive(Clone, Debug)]
pub struct Panel1CellRow {
    pub rung: &'static str,
    pub l: u64,
    pub schedule: &'static str,
    pub arm: &'static str,
    pub exact_sum_num: u128,
    pub exact_mean_steps: f64,
    pub exact_c: f64,
    pub cov_at_1p5: f64,
    pub horizon_steps: u64,
    pub peak_memory: u64,
    pub peak_mem_over_sqrt_l: f64,
    pub full_coverage: bool,
    pub mc_targets: usize,
    pub mc_verified: usize,
    pub mc_mean_steps: f64,
    pub mc_c: f64,
    pub mc_se_steps: f64,
    pub mc_z_score: f64,
}

#[derive(Clone, Debug)]
pub struct ExhaustiveM1Row {
    pub l: u64,
    pub schedule: &'static str,
    pub arm: &'static str,
    pub covered_sum_num: u128,
    pub sim_sum_num: u128,
    pub abs_discrepancy: u128,
    pub all_verified: bool,
}

#[derive(Clone, Debug)]
pub struct TrackScalingRow {
    pub schedule: &'static str,
    pub arm: &'static str,
    pub ols_exponent: f64,
    pub c_at_2p10: f64,
    pub c_at_2p20: f64,
    pub mem_over_sqrt_at_2p20: f64,
    pub max_abs_mc_z: f64,
}

#[derive(Clone, Debug)]
pub struct NullBControl {
    pub composite_l: u64,
    pub naive_covered_steps_sum: u128,
    pub unique_sim_solved: usize,
    pub unique_sim_total: usize,
    pub ambiguous_targets: usize,
    pub total_ambiguous_collisions: u64,
    pub instruments_disagree: bool,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub rows: Vec<Panel1CellRow>,
    pub m1_exhaustive: Vec<ExhaustiveM1Row>,
    pub m1_max_discrepancy: u128,
    pub tracks: Vec<TrackScalingRow>,
    pub null_b: NullBControl,
    pub pos_bsgs_all_pass: bool,
    pub pos_bsgs_max_err_scaled: f64,
    pub pos_classical_all_pass: bool,
    pub pos_classical_max_err_scaled: f64,
    pub bl_pin_all_pass: bool,
    pub bl_pin_min_cov15: f64,
    pub best_plain_c_20b: f64,
    pub best_neg_c_20b: f64,
    pub min_ols_exponent: f64,
    pub max_ols_exponent: f64,
    pub total_mc_targets: usize,
    pub total_mc_verified: usize,
    pub pooled_mc_z: f64,
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        num += dx * (y - my);
        den += dx * dx;
    }
    if den > 0.0 { num / den } else { 0.0 }
}

pub fn run_panel1(mc_seed: u64) -> Panel1Summary {
    let mut rng = Rng::new(mc_seed);
    let mut rows = Vec::with_capacity(48);
    let mut m1_exhaustive = Vec::with_capacity(16);
    let mut m1_max_discrepancy = 0u128;

    let mut tbl = ColliderTable::new(16_384);
    let mut pos_bsgs_all_pass = true;
    let mut pos_bsgs_max_err_scaled = 0.0f64;
    let mut pos_classical_all_pass = true;
    let mut pos_classical_max_err_scaled = 0.0f64;
    let mut bl_pin_all_pass = true;
    let mut bl_pin_min_cov15 = 1.0f64;

    let mut total_mc_targets = 0usize;
    let mut total_mc_verified = 0usize;
    let mut pooled_z_sum = 0.0f64;
    let mut pooled_z_cnt = 0usize;

    for (&l, &rung) in PANEL1_PRIMES.iter().zip(PANEL1_RUNG_LABELS.iter()) {
        let sq = (l as f64).sqrt();
        // POS-CLASSICAL check at every prime
        let c_cl = pos_classical_cov15(l);
        let err_cl = (c_cl - 0.5625).abs() * sq;
        if err_cl > pos_classical_max_err_scaled {
            pos_classical_max_err_scaled = err_cl;
        }
        if err_cl > 1.0 {
            pos_classical_all_pass = false;
        }

        for &arm in &MatchArm::ALL {
            for &sched in &Schedule::ALL {
                let cov = covered_set_exact(l, sched, arm);

                // Exhaustive M1 check on l in {1031, 4099}
                if l == 1031 || l == 4099 {
                    let mut sim_sum = 0u128;
                    let mut all_ok = true;
                    for x in 0..l {
                        let res = per_target_simulate(l, sched, arm, x, &mut tbl);
                        if !res.solved_unique {
                            all_ok = false;
                        }
                        sim_sum += res.steps as u128;
                    }
                    let disc = cov.exact_sum_num.abs_diff(sim_sum);
                    if disc > m1_max_discrepancy {
                        m1_max_discrepancy = disc;
                    }
                    m1_exhaustive.push(ExhaustiveM1Row {
                        l,
                        schedule: sched.name(),
                        arm: arm.name(),
                        covered_sum_num: cov.exact_sum_num,
                        sim_sum_num: sim_sum,
                        abs_discrepancy: disc,
                        all_verified: all_ok,
                    });
                }

                // POS-BSGS check on grumpy_giants_1g plain
                if sched == Schedule::Grumpy1g && arm == MatchArm::Plain {
                    let err_b = (cov.exact_c - (4.0 / 3.0)).abs() * sq;
                    if err_b > pos_bsgs_max_err_scaled {
                        pos_bsgs_max_err_scaled = err_b;
                    }
                    if err_b > 2.0 {
                        pos_bsgs_all_pass = false;
                    }
                }

                // BL-PIN check on grumpy_giants_2g plain (cov15 >= 23/32 - 1/sqrt(l))
                if sched == Schedule::Grumpy2g && arm == MatchArm::Plain {
                    if cov.cov_at_1p5_frac < bl_pin_min_cov15 {
                        bl_pin_min_cov15 = cov.cov_at_1p5_frac;
                    }
                    if cov.cov_at_1p5_frac < (23.0 / 32.0) - (1.0 / sq) {
                        bl_pin_all_pass = false;
                    }
                }

                // Per-target Monte Carlo (2,048 uniform targets)
                let mut sum_s = 0.0f64;
                let mut sum_s2 = 0.0f64;
                let mut ver = 0usize;
                for _ in 0..MC_TARGETS_PER_CELL {
                    let x = rng.gen_range(l);
                    let out = per_target_simulate(l, sched, arm, x, &mut tbl);
                    if out.solved_unique {
                        ver += 1;
                    }
                    let sf = out.steps as f64;
                    sum_s += sf;
                    sum_s2 += sf * sf;
                }
                total_mc_targets += MC_TARGETS_PER_CELL;
                total_mc_verified += ver;
                let nf = MC_TARGETS_PER_CELL as f64;
                let mc_mean = sum_s / nf;
                let var = ((sum_s2 / nf) - mc_mean * mc_mean).max(1e-12);
                let se = (var / nf).sqrt();
                let z = (mc_mean - cov.exact_mean_steps) / se;
                pooled_z_sum += z;
                pooled_z_cnt += 1;

                rows.push(Panel1CellRow {
                    rung,
                    l,
                    schedule: sched.name(),
                    arm: arm.name(),
                    exact_sum_num: cov.exact_sum_num,
                    exact_mean_steps: cov.exact_mean_steps,
                    exact_c: cov.exact_c,
                    cov_at_1p5: cov.cov_at_1p5_frac,
                    horizon_steps: cov.horizon_steps,
                    peak_memory: cov.peak_memory,
                    peak_mem_over_sqrt_l: (cov.peak_memory as f64) / sq,
                    full_coverage: cov.full_coverage,
                    mc_targets: MC_TARGETS_PER_CELL,
                    mc_verified: ver,
                    mc_mean_steps: mc_mean,
                    mc_c: mc_mean / sq,
                    mc_se_steps: se,
                    mc_z_score: z,
                });
            }
        }
    }

    // NULL-B composite control: l = 2062 = 2 * 1031 on grumpy_giants_2g plain.
    // On even l = 2062, class 0 vs 2 yields 2x == u2 - u (mod 2062), which has gcd(2, 2062) = 2
    // and fails unique-x recovery whenever it collides before a gcd=1 collision.
    let naive_null_b = {
        // Naive counter that ignores gcd != 1 (treats 2x = rhs as solving x = rhs/2 mod l)
        let l = NULL_B_COMPOSITE;
        let sq = (l as f64).sqrt();
        let max_steps = ((3.5 * sq) as u64) + 128;
        let mut bits = vec![0u64; (l as usize).div_ceil(64)];
        let mut cov_cnt = 0u64;
        let mut stored: Vec<(usize, u64)> = Vec::new();
        let mut sum_uncov = 0u128;
        for t in 0..max_steps {
            if cov_cnt >= l {
                break;
            }
            sum_uncov += (l - cov_cnt) as u128;
            let (c, u) = schedule_step(l, Schedule::Grumpy2g, MatchArm::Plain, t);
            for &(c2, u2) in &stored {
                if c == c2 {
                    continue;
                }
                let diff = c.abs_diff(c2) as u64;
                let rhs = if c > c2 {
                    if u2 >= u { u2 - u } else { u2 + l - u }
                } else if u >= u2 {
                    u - u2
                } else {
                    u + l - u2
                };
                if diff == 1 {
                    mark_bit(&mut bits, rhs, &mut cov_cnt);
                } else if diff == 2 && rhs % 2 == 0 {
                    // Naive even-modulus marking marks both roots (rhs/2 and rhs/2 + l/2)
                    mark_bit(&mut bits, rhs / 2, &mut cov_cnt);
                    mark_bit(&mut bits, rhs / 2 + l / 2, &mut cov_cnt);
                }
            }
            stored.push((c, u));
        }
        sum_uncov
    };

    let mut null_b_unique_solved = 0usize;
    let mut null_b_ambig_targets = 0usize;
    let mut null_b_total_ambig = 0u64;
    let mut null_b_sim_sum = 0u128;
    for x in 0..NULL_B_COMPOSITE {
        let out = per_target_simulate(
            NULL_B_COMPOSITE,
            Schedule::Grumpy2g,
            MatchArm::Plain,
            x,
            &mut tbl,
        );
        if out.solved_unique {
            null_b_unique_solved += 1;
        }
        if out.ambiguous_collisions > 0 {
            null_b_ambig_targets += 1;
            null_b_total_ambig += out.ambiguous_collisions;
        }
        null_b_sim_sum += out.steps as u128;
    }

    let null_b = NullBControl {
        composite_l: NULL_B_COMPOSITE,
        naive_covered_steps_sum: naive_null_b,
        unique_sim_solved: null_b_unique_solved,
        unique_sim_total: NULL_B_COMPOSITE as usize,
        ambiguous_targets: null_b_ambig_targets,
        total_ambiguous_collisions: null_b_total_ambig,
        instruments_disagree: (naive_null_b != null_b_sim_sum) && (null_b_ambig_targets > 0),
    };

    // Per-track OLS log-log scaling exponents across 2^10..2^20
    let mut tracks = Vec::with_capacity(8);
    let mut min_ols = f64::INFINITY;
    let mut max_ols = f64::NEG_INFINITY;
    let mut best_plain_20 = f64::INFINITY;
    let mut best_neg_20 = f64::INFINITY;

    for &arm in &MatchArm::ALL {
        for &sched in &Schedule::ALL {
            let sub: Vec<&Panel1CellRow> = rows
                .iter()
                .filter(|r| r.schedule == sched.name() && r.arm == arm.name())
                .collect();
            let xs: Vec<f64> = sub.iter().map(|r| (r.l as f64).log2()).collect();
            let ys: Vec<f64> = sub.iter().map(|r| r.exact_mean_steps.log2()).collect();
            let slope = ols_slope(&xs, &ys);
            if slope < min_ols {
                min_ols = slope;
            }
            if slope > max_ols {
                max_ols = slope;
            }
            let c10 = sub.first().map(|r| r.exact_c).unwrap_or(0.0);
            let c20 = sub.last().map(|r| r.exact_c).unwrap_or(0.0);
            let mem20 = sub.last().map(|r| r.peak_mem_over_sqrt_l).unwrap_or(0.0);
            let max_z = sub
                .iter()
                .map(|r| r.mc_z_score.abs())
                .fold(0.0f64, f64::max);

            if arm == MatchArm::Plain && c20 < best_plain_20 {
                best_plain_20 = c20;
            }
            if arm == MatchArm::Negation && c20 < best_neg_20 {
                best_neg_20 = c20;
            }

            tracks.push(TrackScalingRow {
                schedule: sched.name(),
                arm: arm.name(),
                ols_exponent: slope,
                c_at_2p10: c10,
                c_at_2p20: c20,
                mem_over_sqrt_at_2p20: mem20,
                max_abs_mc_z: max_z,
            });
        }
    }

    let pooled_mc_z = pooled_z_sum / (pooled_z_cnt as f64).sqrt();

    Panel1Summary {
        rows,
        m1_exhaustive,
        m1_max_discrepancy,
        tracks,
        null_b,
        pos_bsgs_all_pass,
        pos_bsgs_max_err_scaled,
        pos_classical_all_pass,
        pos_classical_max_err_scaled,
        bl_pin_all_pass,
        bl_pin_min_cov15,
        best_plain_c_20b: best_plain_20,
        best_neg_c_20b: best_neg_20,
        min_ols_exponent: min_ols,
        max_ols_exponent: max_ols,
        total_mc_targets,
        total_mc_verified,
        pooled_mc_z,
    }
}
