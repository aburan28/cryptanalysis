#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

const W: usize = 16;
const RHO_BRANCHES: usize = 32;
const BSGS_ENTRY_BYTES: u64 = 24; // (x: u64, y: u64, j: u64)
const RHO_ENTRY_BYTES: u64 = 32; // (x: u64, y: u64, a: u64, b: u64)
const N_SOLVES: usize = 48;

#[derive(Clone, Copy, Debug)]
struct Curve {
    label: &'static str,
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    n: u64,
    gx: u64,
    gy: u64,
    j: u64,
    trace: i64,
    rho_dp_bits: u32,
}

const CURVES: [Curve; 4] = [
    Curve {
        label: "c20",
        bits: 20,
        p: 1_048_583,
        a: 2,
        b: 22,
        n: 1_048_799,
        gx: 1,
        gy: 1_048_578,
        j: 271_195,
        trace: -215,
        rho_dp_bits: 5,
    },
    Curve {
        label: "c22",
        bits: 22,
        p: 4_194_319,
        a: 2,
        b: 47,
        n: 4_194_217,
        gx: 1,
        gy: 610_707,
        j: 962_287,
        trace: 103,
        rho_dp_bits: 6,
    },
    Curve {
        label: "c24",
        bits: 24,
        p: 16_777_259,
        a: 1,
        b: 17,
        n: 16_781_879,
        gx: 1,
        gy: 8_778_154,
        j: 15_848_891,
        trace: -4619,
        rho_dp_bits: 6,
    },
    Curve {
        label: "c26",
        bits: 26,
        p: 67_108_879,
        a: 2,
        b: 35,
        n: 67_098_323,
        gx: 2,
        gy: 64_448_332,
        j: 25_510_173,
        trace: 10_557,
        rho_dp_bits: 7,
    },
];

#[derive(Clone, Copy, Debug)]
struct BsgsArm {
    name: &'static str,
    num: u64,
    den: u64,
}

const BSGS_ARMS: [BsgsArm; 4] = [
    BsgsArm {
        name: "bsgs_m1_16",
        num: 1,
        den: 16,
    },
    BsgsArm {
        name: "bsgs_m1_4",
        num: 1,
        den: 4,
    },
    BsgsArm {
        name: "bsgs_m1",
        num: 1,
        den: 1,
    },
    BsgsArm {
        name: "bsgs_m4",
        num: 4,
        den: 1,
    },
];

#[derive(Clone, Copy, Debug, Default)]
struct Cost {
    mul: u64,
    sqr: u64,
    inv: u64,
}

impl Cost {
    fn ops(self, inv_w: u64) -> u64 {
        self.mul + self.sqr + inv_w * self.inv
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
struct Rng {
    state: u64,
}

impl Rng {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn range(&mut self, lo: u64, hi: u64) -> u64 {
        lo + (self.next_u64() % (hi - lo))
    }
}

#[inline]
fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn mod_inv_raw(a: u64, m: u64) -> u64 {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "element not invertible modulo {m}");
    if t < 0 {
        t += m as i128;
    }
    t as u64
}

fn isqrt(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

fn ec_neg(pt: Point, p: u64) -> Point {
    match pt {
        Point::Inf => Point::Inf,
        Point::Aff(x, y) => Point::Aff(x, mod_neg(y, p)),
    }
}

fn ec_add(c: &Curve, p1: Point, p2: Point, cost: &mut Cost) -> Point {
    match (p1, p2) {
        (Point::Inf, q) => q,
        (q, Point::Inf) => q,
        (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
            if x1 == x2 {
                if mod_add(y1, y2, c.p) == 0 {
                    return Point::Inf;
                }
                let x1_sq = mod_mul(x1, x1, c.p);
                let num = mod_add(mod_add(mod_add(x1_sq, x1_sq, c.p), x1_sq, c.p), c.a, c.p);
                let den = mod_add(y1, y1, c.p);
                let inv_d = mod_inv_raw(den, c.p);
                cost.sqr += 1;
                cost.inv += 1;
                let lam = mod_mul(num, inv_d, c.p);
                cost.mul += 1;
                let lam_sq = mod_mul(lam, lam, c.p);
                cost.sqr += 1;
                let x3 = mod_sub(mod_sub(lam_sq, x1, c.p), x2, c.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, c.p), c.p), y1, c.p);
                cost.mul += 1;
                Point::Aff(x3, y3)
            } else {
                let num = mod_sub(y2, y1, c.p);
                let den = mod_sub(x2, x1, c.p);
                let inv_d = mod_inv_raw(den, c.p);
                cost.inv += 1;
                let lam = mod_mul(num, inv_d, c.p);
                cost.mul += 1;
                let lam_sq = mod_mul(lam, lam, c.p);
                cost.sqr += 1;
                let x3 = mod_sub(mod_sub(lam_sq, x1, c.p), x2, c.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, c.p), c.p), y1, c.p);
                cost.mul += 1;
                Point::Aff(x3, y3)
            }
        }
    }
}

fn ec_mul(c: &Curve, mut k: u64, pt: Point, cost: &mut Cost) -> Point {
    let mut res = Point::Inf;
    let mut addend = pt;
    while k > 0 {
        if (k & 1) == 1 {
            res = ec_add(c, res, addend, cost);
        }
        k >>= 1;
        if k > 0 {
            addend = ec_add(c, addend, addend, cost);
        }
    }
    res
}

fn ec_mul_unchecked(c: &Curve, k: u64, pt: Point) -> Point {
    let mut dummy = Cost::default();
    ec_mul(c, k, pt, &mut dummy)
}

/// Montgomery batch inversion for up to `W` nonzero denominators mod `p`.
fn batch_inv(vals: &[u64; W], active: &[bool; W], count: usize, p: u64, cost: &mut Cost) -> [u64; W] {
    let mut out = [0u64; W];
    let mut idxs = [0usize; W];
    let mut prefix = [0u64; W];
    let mut m = 0usize;
    for i in 0..count {
        if active[i] && vals[i] != 0 {
            idxs[m] = i;
            prefix[m] = if m == 0 {
                vals[i]
            } else {
                cost.mul += 1;
                mod_mul(prefix[m - 1], vals[i], p)
            };
            m += 1;
        }
    }
    if m == 0 {
        return out;
    }
    let mut acc = mod_inv_raw(prefix[m - 1], p);
    cost.inv += 1;
    for j in (1..m).rev() {
        let idx = idxs[j];
        out[idx] = mod_mul(acc, prefix[j - 1], p);
        acc = mod_mul(acc, vals[idx], p);
        cost.mul += 2;
    }
    out[idxs[0]] = acc;
    out
}

/// Batched addition `out[i] = p1[i] + p2[i]` for `i in 0..count` using a single Montgomery batch inversion.
fn ec_add_batch(
    c: &Curve,
    p1: &[Point; W],
    p2: &[Point; W],
    count: usize,
    out: &mut [Point; W],
    cost: &mut Cost,
) {
    let mut dens = [0u64; W];
    let mut active = [false; W];
    for i in 0..count {
        if let (Point::Aff(x1, _), Point::Aff(x2, _)) = (p1[i], p2[i]) {
            if x1 != x2 {
                dens[i] = mod_sub(x2, x1, c.p);
                active[i] = true;
            }
        }
    }
    let invs = batch_inv(&dens, &active, count, c.p, cost);
    for i in 0..count {
        if active[i] {
            if let (Point::Aff(x1, y1), Point::Aff(x2, y2)) = (p1[i], p2[i]) {
                let num = mod_sub(y2, y1, c.p);
                let lam = mod_mul(num, invs[i], c.p);
                cost.mul += 1;
                let lam_sq = mod_mul(lam, lam, c.p);
                cost.sqr += 1;
                let x3 = mod_sub(mod_sub(lam_sq, x1, c.p), x2, c.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, c.p), c.p), y1, c.p);
                cost.mul += 1;
                out[i] = Point::Aff(x3, y3);
            }
        } else {
            out[i] = ec_add(c, p1[i], p2[i], cost);
        }
    }
}

/// Compact open-addressed hash table storing `(x, y) -> j` for BSGS baby steps.
/// Sentinel `j == u64::MAX` marks an empty slot.
struct BabyTable {
    keys_x: Vec<u64>,
    keys_y: Vec<u64>,
    vals: Vec<u64>,
    mask: usize,
    entries: usize,
}

impl BabyTable {
    fn with_expected(expected: usize) -> Self {
        let min_cap = ((expected as f64) / 0.7).ceil() as usize;
        let cap = min_cap.max(16).next_power_of_two();
        Self {
            keys_x: vec![0; cap],
            keys_y: vec![0; cap],
            vals: vec![u64::MAX; cap],
            mask: cap - 1,
            entries: 0,
        }
    }

    #[inline]
    fn hash(x: u64, y: u64) -> usize {
        let mut h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y.wrapping_mul(0xbf58_476d_1ce4_e5b9);
        h ^= h >> 30;
        h = h.wrapping_mul(0x94d0_49bb_1331_11eb);
        (h ^ (h >> 31)) as usize
    }

    #[inline]
    fn insert(&mut self, x: u64, y: u64, j: u64) {
        let mut idx = Self::hash(x, y) & self.mask;
        loop {
            if self.vals[idx] == u64::MAX {
                self.keys_x[idx] = x;
                self.keys_y[idx] = y;
                self.vals[idx] = j;
                self.entries += 1;
                return;
            }
            if self.keys_x[idx] == x && self.keys_y[idx] == y {
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    fn get(&self, x: u64, y: u64) -> Option<u64> {
        let mut idx = Self::hash(x, y) & self.mask;
        loop {
            let v = self.vals[idx];
            if v == u64::MAX {
                return None;
            }
            if self.keys_x[idx] == x && self.keys_y[idx] == y {
                return Some(v);
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn cap_bytes(&self) -> u64 {
        (self.vals.len() as u64) * BSGS_ENTRY_BYTES
    }
}

#[derive(Clone, Copy, Debug)]
struct SolveOutcome {
    x: u64,
    cost: Cost,
    baby_steps: u64,
    giant_steps: u64,
    total_steps: u64,
    peak_entries: u64,
    memory_bytes: u64,
    table_cap_bytes: u64,
    restarts: u64,
    wall_ns: u64,
}

fn bsgs_budget(n: u64, arm: BsgsArm) -> u64 {
    let s = isqrt(n);
    ((s * arm.num) / arm.den).max(1)
}

fn bsgs_solve(c: &Curve, q: Point, m: u64) -> SolveOutcome {
    let t0 = Instant::now();
    let mut cost = Cost::default();
    let g = Point::Aff(c.gx, c.gy);

    // Precompute small progression g_step[k] = (k + 1) * G for k in 0..W
    let mut g_step = [Point::Inf; W];
    g_step[0] = g;
    for k in 1..W {
        g_step[k] = ec_add(c, g_step[k - 1], g, &mut cost);
    }

    // Build cold baby-step table: j*G for j in 0..m
    let mut table = BabyTable::with_expected(m as usize);
    let mut inf_present = true; // j = 0 is Point::Inf
    let mut placed: u64 = 1;
    let first_end = m.min((W as u64) + 1);
    for j in 1..first_end {
        if let Point::Aff(x, y) = g_step[(j - 1) as usize] {
            table.insert(x, y, j);
        }
        placed += 1;
    }

    let mut base = g_step[W - 1];
    let mut bases = [Point::Inf; W];
    let mut batch_out = [Point::Inf; W];
    while placed < m {
        let count = (m - placed).min(W as u64) as usize;
        bases.fill(base);
        ec_add_batch(c, &bases, &g_step, count, &mut batch_out, &mut cost);
        for (k, &pt) in batch_out.iter().enumerate().take(count) {
            let j = placed + k as u64;
            match pt {
                Point::Inf => inf_present = true,
                Point::Aff(x, y) => table.insert(x, y, j),
            }
        }
        base = batch_out[count - 1];
        placed += count as u64;
    }

    // Compute giant step base -M*G and progression (k + 1) * (-M*G)
    let m_g = ec_mul(c, m, g, &mut cost);
    let neg_m_g = ec_neg(m_g, c.p);
    let mut giant_step = [Point::Inf; W];
    giant_step[0] = neg_m_g;
    for k in 1..W {
        giant_step[k] = ec_add(c, giant_step[k - 1], neg_m_g, &mut cost);
    }

    // Check giant step i = 0 (gamma = Q)
    let check_hit = |pt: Point| -> Option<u64> {
        match pt {
            Point::Inf => {
                if inf_present {
                    Some(0)
                } else {
                    None
                }
            }
            Point::Aff(x, y) => table.get(x, y),
        }
    };

    let (found_i, found_j) = if let Some(j) = check_hit(q) {
        (0u64, j)
    } else {
        let max_i = (c.n / m) + 2;
        let mut gamma = q;
        let mut i_done: u64 = 0;
        let mut ans = None;
        while i_done <= max_i {
            let count = (max_i + 1 - i_done).min(W as u64) as usize;
            bases.fill(gamma);
            ec_add_batch(c, &bases, &giant_step, count, &mut batch_out, &mut cost);
            for (k, &pt) in batch_out.iter().enumerate().take(count) {
                if let Some(j) = check_hit(pt) {
                    ans = Some((i_done + 1 + k as u64, j));
                    break;
                }
            }
            if ans.is_some() {
                break;
            }
            gamma = batch_out[count - 1];
            i_done += count as u64;
        }
        ans.expect("BSGS failed to find discrete log")
    };

    let x = ((found_i as u128 * m as u128 + found_j as u128) % c.n as u128) as u64;
    let wall_ns = t0.elapsed().as_nanos() as u64;
    SolveOutcome {
        x,
        cost,
        baby_steps: m,
        giant_steps: found_i,
        total_steps: m + found_i,
        peak_entries: m,
        memory_bytes: m * BSGS_ENTRY_BYTES,
        table_cap_bytes: table.cap_bytes(),
        restarts: 0,
        wall_ns,
    }
}

#[derive(Clone, Copy)]
struct Lane {
    p: Point,
    a: u64,
    b: u64,
    since_dp: u64,
}

fn rho_solve(c: &Curve, q: Point, rng: &mut Rng) -> SolveOutcome {
    let t0 = Instant::now();
    let mut cost = Cost::default();
    let g = Point::Aff(c.gx, c.gy);
    let dp_bits = c.rho_dp_bits;
    let dp_mask = (1u64 << dp_bits) - 1;
    let cycle_cap = 20u64 << dp_bits;

    // 32-branch r-adding walk step table: R_k = [u_k]G + [v_k]Q
    let mut r_pts = [Point::Inf; RHO_BRANCHES];
    let mut r_u = [0u64; RHO_BRANCHES];
    let mut r_v = [0u64; RHO_BRANCHES];
    for k in 0..RHO_BRANCHES {
        let u = rng.range(1, c.n);
        let v = rng.range(1, c.n);
        let p_u = ec_mul(c, u, g, &mut cost);
        let p_v = ec_mul(c, v, q, &mut cost);
        r_pts[k] = ec_add(c, p_u, p_v, &mut cost);
        r_u[k] = u;
        r_v[k] = v;
    }

    let make_lane = |rng: &mut Rng, cost: &mut Cost| -> Lane {
        let a = rng.range(1, c.n);
        let b = rng.range(1, c.n);
        let pa = ec_mul(c, a, g, cost);
        let pb = ec_mul(c, b, q, cost);
        Lane {
            p: ec_add(c, pa, pb, cost),
            a,
            b,
            since_dp: 0,
        }
    };

    let mut lanes = [Lane {
        p: Point::Inf,
        a: 0,
        b: 0,
        since_dp: 0,
    }; W];
    for lane in &mut lanes {
        *lane = make_lane(rng, &mut cost);
    }

    let mut dp_table: HashMap<(u64, u64), (u64, u64)> = HashMap::new();
    let mut peak_entries: u64 = 0;
    let mut total_steps: u64 = 0;
    let mut restarts: u64 = 0;

    let mut cur_pts = [Point::Inf; W];
    let mut step_pts = [Point::Inf; W];
    let mut next_pts = [Point::Inf; W];
    let mut branch = [0usize; W];

    let found_x = loop {
        for i in 0..W {
            let b_idx = match lanes[i].p {
                Point::Inf => 0,
                Point::Aff(x, y) => ((x ^ (y >> 1)) as usize) & (RHO_BRANCHES - 1),
            };
            branch[i] = b_idx;
            cur_pts[i] = lanes[i].p;
            step_pts[i] = r_pts[b_idx];
        }

        ec_add_batch(c, &cur_pts, &step_pts, W, &mut next_pts, &mut cost);

        let mut solved: Option<u64> = None;
        for i in 0..W {
            total_steps += 1;
            let k = branch[i];
            lanes[i].p = next_pts[i];
            lanes[i].a = mod_add(lanes[i].a, r_u[k], c.n);
            lanes[i].b = mod_add(lanes[i].b, r_v[k], c.n);
            lanes[i].since_dp += 1;

            if let Point::Aff(x, y) = lanes[i].p {
                if (x & dp_mask) == 0 {
                    lanes[i].since_dp = 0;
                    if let Some(&(old_a, old_b)) = dp_table.get(&(x, y)) {
                        if old_b != lanes[i].b {
                            let num = mod_sub(old_a, lanes[i].a, c.n);
                            let den = mod_sub(lanes[i].b, old_b, c.n);
                            let inv_d = mod_inv_raw(den, c.n);
                            let cand = mod_mul(num, inv_d, c.n);
                            if ec_mul_unchecked(c, cand, g) == q {
                                solved = Some(cand);
                                break;
                            }
                        }
                        lanes[i] = make_lane(rng, &mut cost);
                        restarts += 1;
                    } else {
                        dp_table.insert((x, y), (lanes[i].a, lanes[i].b));
                        let len = dp_table.len() as u64;
                        if len > peak_entries {
                            peak_entries = len;
                        }
                    }
                } else if lanes[i].since_dp > cycle_cap {
                    lanes[i] = make_lane(rng, &mut cost);
                    restarts += 1;
                }
            } else {
                lanes[i] = make_lane(rng, &mut cost);
                restarts += 1;
            }
        }
        if let Some(x) = solved {
            break x;
        }
    };

    let wall_ns = t0.elapsed().as_nanos() as u64;
    let table_cap_bytes = (dp_table.capacity() as u64) * RHO_ENTRY_BYTES;
    SolveOutcome {
        x: found_x,
        cost,
        baby_steps: 0,
        giant_steps: total_steps,
        total_steps,
        peak_entries,
        memory_bytes: peak_entries * RHO_ENTRY_BYTES,
        table_cap_bytes,
        restarts,
        wall_ns,
    }
}

#[derive(Clone, Debug)]
struct CellSummary {
    curve: &'static str,
    bits: u32,
    p: u64,
    n: u64,
    sqrt_n: f64,
    arm: &'static str,
    stream: &'static str,
    c_m: Option<f64>,
    m_budget: u64,
    n_solves: usize,
    verified_solves: usize,
    exact_recovery_rate: f64,
    mean_steps: f64,
    se_steps: f64,
    c_mean: f64,
    se_c: f64,
    mean_baby_steps: f64,
    mean_giant_steps: f64,
    mean_ops10: f64,
    mean_ops30: f64,
    ops30_per_step: f64,
    ops30_over_sqrt_n: f64,
    mean_wall_ns: f64,
    median_wall_ns: f64,
    mean_peak_entries: f64,
    max_peak_entries: u64,
    mean_memory_bytes: f64,
    max_memory_bytes: u64,
    mean_table_cap_bytes: f64,
    mean_restarts: f64,
    t_giant_m_over_n: Option<f64>,
    t_total_m_over_n: Option<f64>,
}

fn mean(vals: &[f64]) -> f64 {
    vals.iter().sum::<f64>() / (vals.len() as f64)
}

fn std_err(vals: &[f64]) -> f64 {
    if vals.len() <= 1 {
        return 0.0;
    }
    let m = mean(vals);
    let var = vals.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / ((vals.len() - 1) as f64);
    (var / (vals.len() as f64)).sqrt()
}

fn median(vals: &mut [u64]) -> f64 {
    vals.sort_unstable();
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2] as f64
    } else {
        (vals[n / 2 - 1] as f64 + vals[n / 2] as f64) / 2.0
    }
}

fn summarize(
    c: &Curve,
    arm: &'static str,
    stream: &'static str,
    c_m: Option<f64>,
    m_budget: u64,
    outcomes: &[SolveOutcome],
    verified: usize,
) -> CellSummary {
    let sqrt_n = (c.n as f64).sqrt();
    let steps: Vec<f64> = outcomes.iter().map(|o| o.total_steps as f64).collect();
    let baby: Vec<f64> = outcomes.iter().map(|o| o.baby_steps as f64).collect();
    let giant: Vec<f64> = outcomes.iter().map(|o| o.giant_steps as f64).collect();
    let ops10: Vec<f64> = outcomes.iter().map(|o| o.cost.ops(10) as f64).collect();
    let ops30: Vec<f64> = outcomes.iter().map(|o| o.cost.ops(30) as f64).collect();
    let walls: Vec<f64> = outcomes.iter().map(|o| o.wall_ns as f64).collect();
    let mut walls_u64: Vec<u64> = outcomes.iter().map(|o| o.wall_ns).collect();
    let peaks: Vec<f64> = outcomes.iter().map(|o| o.peak_entries as f64).collect();
    let mems: Vec<f64> = outcomes.iter().map(|o| o.memory_bytes as f64).collect();
    let caps: Vec<f64> = outcomes.iter().map(|o| o.table_cap_bytes as f64).collect();
    let restarts: Vec<f64> = outcomes.iter().map(|o| o.restarts as f64).collect();

    let mean_steps = mean(&steps);
    let se_steps = std_err(&steps);
    let mean_giant = mean(&giant);
    let mean_ops30 = mean(&ops30);

    let (t_giant_m_over_n, t_total_m_over_n) = if m_budget > 0 {
        let nf = c.n as f64;
        let mf = m_budget as f64;
        (Some(mean_giant * mf / nf), Some(mean_steps * mf / nf))
    } else {
        (None, None)
    };

    CellSummary {
        curve: c.label,
        bits: c.bits,
        p: c.p,
        n: c.n,
        sqrt_n,
        arm,
        stream,
        c_m,
        m_budget,
        n_solves: outcomes.len(),
        verified_solves: verified,
        exact_recovery_rate: (verified as f64) / (outcomes.len() as f64),
        mean_steps,
        se_steps,
        c_mean: mean_steps / sqrt_n,
        se_c: se_steps / sqrt_n,
        mean_baby_steps: mean(&baby),
        mean_giant_steps: mean_giant,
        mean_ops10: mean(&ops10),
        mean_ops30,
        ops30_per_step: mean_ops30 / mean_steps,
        ops30_over_sqrt_n: mean_ops30 / sqrt_n,
        mean_wall_ns: mean(&walls),
        median_wall_ns: median(&mut walls_u64),
        mean_peak_entries: mean(&peaks),
        max_peak_entries: outcomes.iter().map(|o| o.peak_entries).max().unwrap_or(0),
        mean_memory_bytes: mean(&mems),
        max_memory_bytes: outcomes.iter().map(|o| o.memory_bytes).max().unwrap_or(0),
        mean_table_cap_bytes: mean(&caps),
        mean_restarts: mean(&restarts),
        t_giant_m_over_n,
        t_total_m_over_n,
    }
}

fn opt_f64_json(v: Option<f64>) -> String {
    match v {
        Some(x) => format!("{x:.6}"),
        None => "null".to_string(),
    }
}

fn cell_to_json(s: &CellSummary) -> String {
    format!(
        concat!(
            "    {{\n",
            "      \"curve\": \"{}\",\n",
            "      \"bits\": {},\n",
            "      \"p\": {},\n",
            "      \"n\": {},\n",
            "      \"sqrt_n\": {:.6},\n",
            "      \"arm\": \"{}\",\n",
            "      \"stream\": \"{}\",\n",
            "      \"c_m\": {},\n",
            "      \"m_budget\": {},\n",
            "      \"n_solves\": {},\n",
            "      \"verified_solves\": {},\n",
            "      \"exact_recovery_rate\": {:.6},\n",
            "      \"mean_steps\": {:.4},\n",
            "      \"se_steps\": {:.4},\n",
            "      \"c_mean\": {:.6},\n",
            "      \"se_c\": {:.6},\n",
            "      \"mean_baby_steps\": {:.4},\n",
            "      \"mean_giant_steps\": {:.4},\n",
            "      \"mean_ops10\": {:.4},\n",
            "      \"mean_ops30\": {:.4},\n",
            "      \"ops30_per_step\": {:.6},\n",
            "      \"ops30_over_sqrt_n\": {:.6},\n",
            "      \"mean_wall_ns\": {:.2},\n",
            "      \"median_wall_ns\": {:.2},\n",
            "      \"mean_peak_entries\": {:.4},\n",
            "      \"max_peak_entries\": {},\n",
            "      \"mean_memory_bytes\": {:.2},\n",
            "      \"max_memory_bytes\": {},\n",
            "      \"mean_table_cap_bytes\": {:.2},\n",
            "      \"mean_restarts\": {:.6},\n",
            "      \"t_giant_m_over_n\": {},\n",
            "      \"t_total_m_over_n\": {}\n",
            "    }}"
        ),
        s.curve,
        s.bits,
        s.p,
        s.n,
        s.sqrt_n,
        s.arm,
        s.stream,
        opt_f64_json(s.c_m),
        s.m_budget,
        s.n_solves,
        s.verified_solves,
        s.exact_recovery_rate,
        s.mean_steps,
        s.se_steps,
        s.c_mean,
        s.se_c,
        s.mean_baby_steps,
        s.mean_giant_steps,
        s.mean_ops10,
        s.mean_ops30,
        s.ops30_per_step,
        s.ops30_over_sqrt_n,
        s.mean_wall_ns,
        s.median_wall_ns,
        s.mean_peak_entries,
        s.max_peak_entries,
        s.mean_memory_bytes,
        s.max_memory_bytes,
        s.mean_table_cap_bytes,
        s.mean_restarts,
        opt_f64_json(s.t_giant_m_over_n),
        opt_f64_json(s.t_total_m_over_n),
    )
}

fn verify_curve_params(c: &Curve) {
    let g = Point::Aff(c.gx, c.gy);
    // On curve check: y^2 == x^3 + a*x + b (mod p)
    let lhs = mod_mul(c.gy, c.gy, c.p);
    let x2 = mod_mul(c.gx, c.gx, c.p);
    let x3 = mod_mul(x2, c.gx, c.p);
    let rhs = mod_add(mod_add(x3, mod_mul(c.a, c.gx, c.p), c.p), c.b, c.p);
    assert_eq!(lhs, rhs, "generator not on curve {}", c.label);
    // j != 0, 1728
    assert!(c.j != 0 && c.j != 1728, "curve {} not ordinary", c.label);
    // Ordinary trace t != 0
    assert_ne!(c.trace, 0, "curve {} is supersingular", c.label);
    assert_eq!(c.p as i64 + 1 - c.n as i64, c.trace, "trace mismatch {}", c.label);
    // [n]G == Inf
    assert_eq!(ec_mul_unchecked(c, c.n, g), Point::Inf, "[n]G != O for {}", c.label);
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_path = if args.len() > 2 && args[1] == "--out" {
        Some(args[2].clone())
    } else {
        None
    };

    for c in &CURVES {
        verify_curve_params(c);
    }

    let streams: [(&'static str, u64, u64); 2] = [
        ("A", 2_026_122_211, 2_026_122_212),
        ("A'", 2_026_122_213, 2_026_122_214),
    ];

    let mut cells: Vec<CellSummary> = Vec::new();
    let mut total_solves: usize = 0;
    let mut total_verified: usize = 0;

    for (stream_name, sec_seed, solver_seed) in streams {
        for c in &CURVES {
            let g = Point::Aff(c.gx, c.gy);
            let mut sec_rng = Rng::new(sec_seed ^ ((c.bits as u64) << 32) ^ c.p);
            let secrets: Vec<u64> = (0..N_SOLVES).map(|_| sec_rng.range(1, c.n)).collect();
            let targets: Vec<Point> = secrets
                .iter()
                .map(|&s| ec_mul_unchecked(c, s, g))
                .collect();

            // Configurable-memory cold BSGS arms
            for arm in &BSGS_ARMS {
                let m = bsgs_budget(c.n, *arm);
                let mut outcomes = Vec::with_capacity(N_SOLVES);
                let mut verified = 0usize;
                for &q in &targets {
                    let out = bsgs_solve(c, q, m);
                    if ec_mul_unchecked(c, out.x, g) == q {
                        verified += 1;
                    }
                    outcomes.push(out);
                }
                total_solves += N_SOLVES;
                total_verified += verified;
                assert_eq!(verified, N_SOLVES, "BSGS verification failure on {} {}", c.label, arm.name);
                let s = summarize(
                    c,
                    arm.name,
                    stream_name,
                    Some((arm.num as f64) / (arm.den as f64)),
                    m,
                    &outcomes,
                    verified,
                );
                eprintln!(
                    "{:>3} {:>2} {:>21} | M={:>6} c={:>7.3} ops30={:>10.1} wall_us={:>8.1} mem_B={:>9.0} TM/n={:>6.3} ok={}/{}",
                    s.curve,
                    s.stream,
                    s.arm,
                    s.m_budget,
                    s.c_mean,
                    s.mean_ops30,
                    s.mean_wall_ns / 1000.0,
                    s.mean_memory_bytes,
                    s.t_giant_m_over_n.unwrap_or(0.0),
                    s.verified_solves,
                    s.n_solves,
                );
                cells.push(s);
            }

            // O(1)-memory cyclefree_pollard_rho (W = 16)
            let mut solver_rng = Rng::new(solver_seed ^ ((c.bits as u64) << 32) ^ c.p);
            let mut outcomes = Vec::with_capacity(N_SOLVES);
            let mut verified = 0usize;
            for &q in &targets {
                let out = rho_solve(c, q, &mut solver_rng);
                if ec_mul_unchecked(c, out.x, g) == q {
                    verified += 1;
                }
                outcomes.push(out);
            }
            total_solves += N_SOLVES;
            total_verified += verified;
            assert_eq!(verified, N_SOLVES, "Rho verification failure on {}", c.label);
            let s = summarize(
                c,
                "cyclefree_pollard_rho",
                stream_name,
                None,
                0,
                &outcomes,
                verified,
            );
            eprintln!(
                "{:>3} {:>2} {:>21} | dp={:>5} c={:>7.3} ops30={:>10.1} wall_us={:>8.1} mem_B={:>9.0} rst={:>4.2} ok={}/{}",
                s.curve,
                s.stream,
                s.arm,
                c.rho_dp_bits,
                s.c_mean,
                s.mean_ops30,
                s.mean_wall_ns / 1000.0,
                s.mean_memory_bytes,
                s.mean_restarts,
                s.verified_solves,
                s.n_solves,
            );
            cells.push(s);
        }
    }

    // Evaluate pre-registered falsifier on pooled A+A' at 24 and 26 bits
    let pooled_metric = |curve: &str, arm: &str| -> (f64, f64, usize, usize) {
        let mut ops = 0.0;
        let mut wall = 0.0;
        let mut ver = 0usize;
        let mut tot = 0usize;
        let mut cnt = 0usize;
        for s in &cells {
            if s.curve == curve && s.arm == arm {
                ops += s.mean_ops30;
                wall += s.mean_wall_ns;
                ver += s.verified_solves;
                tot += s.n_solves;
                cnt += 1;
            }
        }
        (ops / cnt as f64, wall / cnt as f64, ver, tot)
    };

    let mut falsifier_triggered = false;
    let mut falsifier_checks = Vec::new();
    for curve in ["c24", "c26"] {
        let (rho_ops, rho_wall, _, _) = pooled_metric(curve, "cyclefree_pollard_rho");
        for arm in ["bsgs_m1_16", "bsgs_m1_4"] {
            let (b_ops, b_wall, ver, tot) = pooled_metric(curve, arm);
            let triggered = ver == tot && b_ops < rho_ops && b_wall < rho_wall;
            if triggered {
                falsifier_triggered = true;
            }
            falsifier_checks.push(format!(
                "    {{\n      \"curve\": \"{curve}\",\n      \"arm\": \"{arm}\",\n      \"pooled_bsgs_ops30\": {b_ops:.4},\n      \"pooled_rho_ops30\": {rho_ops:.4},\n      \"ops30_ratio_vs_rho\": {:.6},\n      \"pooled_bsgs_wall_ns\": {b_wall:.2},\n      \"pooled_rho_wall_ns\": {rho_wall:.2},\n      \"wall_ratio_vs_rho\": {:.6},\n      \"exact_recovery_rate\": {:.6},\n      \"triggered\": {triggered}\n    }}",
                b_ops / rho_ops,
                b_wall / rho_wall,
                (ver as f64) / (tot as f64),
            ));
        }
    }

    let cells_json = cells.iter().map(cell_to_json).collect::<Vec<_>>().join(",\n");
    let checks_json = falsifier_checks.join(",\n");
    let json = format!(
        concat!(
            "{{\n",
            "  \"experiment\": \"TMD-BSGS-VS-RHO-20261222\",\n",
            "  \"batch_width_w\": {},\n",
            "  \"n_solves_per_cell\": {},\n",
            "  \"total_solves\": {},\n",
            "  \"total_verified\": {},\n",
            "  \"exact_recovery_rate\": {:.6},\n",
            "  \"falsifier_triggered\": {},\n",
            "  \"falsifier_checks\": [\n{}\n  ],\n",
            "  \"cells\": [\n{}\n  ]\n",
            "}}\n"
        ),
        W,
        N_SOLVES,
        total_solves,
        total_verified,
        (total_verified as f64) / (total_solves as f64),
        falsifier_triggered,
        checks_json,
        cells_json,
    );

    if let Some(p) = out_path {
        if let Some(parent) = Path::new(&p).parent() {
            fs::create_dir_all(parent).expect("create results dir");
        }
        fs::write(&p, &json).expect("write json output");
        eprintln!("Wrote {p} ({total_verified}/{total_solves} verified, falsifier_triggered={falsifier_triggered})");
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curves_ordinary_prime_order() {
        for c in &CURVES {
            verify_curve_params(c);
        }
    }

    #[test]
    fn test_bsgs_all_budgets_recover_exact() {
        let c = &CURVES[0];
        let g = Point::Aff(c.gx, c.gy);
        let mut rng = Rng::new(42);
        for _ in 0..8 {
            let x = rng.range(1, c.n);
            let q = ec_mul_unchecked(c, x, g);
            for arm in &BSGS_ARMS {
                let m = bsgs_budget(c.n, *arm);
                let out = bsgs_solve(c, q, m);
                assert_eq!(out.x, x, "BSGS {} failed for secret {}", arm.name, x);
                assert_eq!(ec_mul_unchecked(c, out.x, g), q);
                assert_eq!(out.total_steps, out.baby_steps + out.giant_steps);
                assert_eq!(out.memory_bytes, m * BSGS_ENTRY_BYTES);
            }
        }
    }

    #[test]
    fn test_rho_recovers_exact() {
        let c = &CURVES[0];
        let g = Point::Aff(c.gx, c.gy);
        let mut rng = Rng::new(99);
        for _ in 0..8 {
            let x = rng.range(1, c.n);
            let q = ec_mul_unchecked(c, x, g);
            let out = rho_solve(c, q, &mut rng);
            assert_eq!(out.x, x, "rho failed for secret {}", x);
            assert_eq!(ec_mul_unchecked(c, out.x, g), q);
            assert_eq!(out.memory_bytes, out.peak_entries * RHO_ENTRY_BYTES);
        }
    }

    #[test]
    fn test_bsgs_handles_zero_and_boundary() {
        let c = &CURVES[0];
        let g = Point::Aff(c.gx, c.gy);
        let m = bsgs_budget(c.n, BSGS_ARMS[2]);
        for x in [0u64, 1, m - 1, m, m + 1, c.n - 1] {
            let q = ec_mul_unchecked(c, x, g);
            let out = bsgs_solve(c, q, m);
            assert_eq!(out.x, x, "BSGS boundary failed for x={x}");
        }
    }
}
