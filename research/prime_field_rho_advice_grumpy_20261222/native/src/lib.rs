#![forbid(unsafe_code)]

use std::collections::HashMap;

/// Exact charged F_p operation counters.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CostCounters {
    pub mul: u64,
    pub sqr: u64,
    pub add: u64,
    pub inv: u64,
}

impl CostCounters {
    pub fn add_assign(&mut self, other: CostCounters) {
        self.mul += other.mul;
        self.sqr += other.sqr;
        self.add += other.add;
        self.inv += other.inv;
    }

    pub fn ops(&self, inv_w: u64) -> u64 {
        self.mul + self.sqr + inv_w * self.inv
    }
}

/// Deterministic SplitMix64 PRNG (zero external dependencies).
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn range_u64(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        // Rejection sampling for exact uniformity.
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }

    pub fn secret_nonzero(&mut self, r: u64) -> u64 {
        1 + self.range_u64(r - 1)
    }
}

/// Short Weierstrass curve y^2 = x^3 + ax + b over F_p with prime order r.
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub label: &'static str,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: Point,
    pub rho_dp_bits: u32,
    pub advice_t_adv: usize,
    pub advice_dp_bits: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine { x: u64, y: u64 },
}

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    let r = if s >= m as u128 { s - m as u128 } else { s };
    r as u64
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p), "division by zero mod p");
    mod_pow(a, p - 2, p)
}

/// Montgomery batch inversion over F_p.
/// Zero inputs are left as 0; non-zero inputs are inverted using exactly 1 inversion
/// and 3*(m - 1) multiplications for m non-zero elements.
pub fn batch_inv(values: &[u64], p: u64, cost: &mut CostCounters) -> Vec<u64> {
    let n = values.len();
    let mut out = vec![0u64; n];
    let mut nz_idx = Vec::with_capacity(n);
    let mut prefix = Vec::with_capacity(n);
    let mut acc = 1u64;
    for (i, &v) in values.iter().enumerate() {
        let vm = v % p;
        if vm != 0 {
            nz_idx.push(i);
            prefix.push(acc);
            if nz_idx.len() > 1 {
                cost.mul += 1;
            }
            acc = mod_mul(acc, vm, p);
        }
    }
    let m = nz_idx.len();
    if m == 0 {
        return out;
    }
    cost.inv += 1;
    let mut inv_acc = mod_inv(acc, p);
    for k in (0..m).rev() {
        let idx = nz_idx[k];
        let v = values[idx] % p;
        if k > 0 {
            cost.mul += 2;
        }
        let inv_v = mod_mul(inv_acc, prefix[k], p);
        out[idx] = inv_v;
        if k > 0 {
            inv_acc = mod_mul(inv_acc, v, p);
        }
    }
    out
}

impl Curve {
    pub fn on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine { x, y } => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: if y == 0 { 0 } else { self.p - y },
            },
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, cost: &mut CostCounters) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling: lambda = (3*x1^2 + a) / (2*y1)
                    cost.sqr += 1;
                    cost.mul += 2;
                    cost.inv += 1;
                    cost.add += 3;
                    let x1sq = mod_mul(x1, x1, p);
                    let num = mod_add(mod_mul(3, x1sq, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p), p);
                    cost.sqr += 1;
                    cost.add += 3;
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    cost.mul += 1;
                    Point::Affine { x: x3, y: y3 }
                } else {
                    // Distinct x: lambda = (y2 - y1) / (x2 - x1)
                    cost.inv += 1;
                    cost.mul += 2;
                    cost.sqr += 1;
                    cost.add += 6;
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn add_with_inv_dx(
        &self,
        p1: Point,
        p2: Point,
        inv_den: u64,
        cost: &mut CostCounters,
    ) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Fallback doubling using pre-inverted 2*y1.
                    cost.sqr += 2;
                    cost.mul += 3;
                    cost.add += 6;
                    let x1sq = mod_mul(x1, x1, p);
                    let num = mod_add(mod_mul(3, x1sq, p), self.a, p);
                    let lam = mod_mul(num, inv_den, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    cost.mul += 2;
                    cost.sqr += 1;
                    cost.add += 6;
                    let num = mod_sub(y2, y1, p);
                    let lam = mod_mul(num, inv_den, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut sink = CostCounters::default();
        self.add_counted(p1, p2, &mut sink)
    }

    pub fn mul_scalar(&self, mut k: u64, mut base: Point) -> Point {
        k %= self.r;
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn verify_log(&self, q: Point, x: u64) -> bool {
        self.mul_scalar(x, self.g) == q
    }
}

pub const CURVES: [Curve; 3] = [
    Curve {
        label: "c16",
        bits: 16,
        p: 65537,
        a: 2,
        b: 25,
        r: 65371,
        g: Point::Affine { x: 2, y: 13243 },
        rho_dp_bits: 4,
        advice_t_adv: 64,
        advice_dp_bits: 5,
    },
    Curve {
        label: "c18",
        bits: 18,
        p: 262147,
        a: 1,
        b: 6,
        r: 262111,
        g: Point::Affine { x: 2, y: 4 },
        rho_dp_bits: 5,
        advice_t_adv: 128,
        advice_dp_bits: 5,
    },
    Curve {
        label: "c20",
        bits: 20,
        p: 1048583,
        a: 2,
        b: 22,
        r: 1048799,
        g: Point::Affine { x: 1, y: 1048578 },
        rho_dp_bits: 5,
        advice_t_adv: 256,
        advice_dp_bits: 6,
    },
];

pub const BRANCHES: usize = 32;
pub const BATCH_W: usize = 16;

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub x: u64,
    pub verified: bool,
    pub steps: u64,
    pub cost: CostCounters,
    pub peak_entries: usize,
    pub restarts: u64,
}

#[derive(Clone, Copy, Debug)]
struct StepEntry {
    a: u64,
    b: u64,
    pt: Point,
}

fn build_r_add_table(curve: &Curve, q: Point, seed: u64) -> Vec<StepEntry> {
    let mut rng = Rng::new(seed ^ 0x517c_c1b7_2722_0a95);
    let mut out = Vec::with_capacity(BRANCHES);
    for _ in 0..BRANCHES {
        let a = rng.secret_nonzero(curve.r);
        let b = rng.secret_nonzero(curve.r);
        let pt = curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q));
        out.push(StepEntry { a, b, pt });
    }
    out
}

fn build_g_only_table(curve: &Curve, seed: u64) -> Vec<(u64, Point)> {
    let mut rng = Rng::new(seed ^ 0xa5a5_5a5a_f0f0_0f0f);
    let mut out = Vec::with_capacity(BRANCHES);
    for _ in 0..BRANCHES {
        let a = rng.secret_nonzero(curve.r);
        let pt = curve.mul_scalar(a, curve.g);
        out.push((a, pt));
    }
    out
}

#[inline]
pub fn hash_point(pt: Point) -> u64 {
    let (x, y) = match pt {
        Point::Inf => (0xffff_ffff_ffff_ffff, 0),
        Point::Affine { x, y } => (x, y),
    };
    let mut z = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 30)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

#[inline]
pub fn is_dp(pt: Point, dp_bits: u32) -> bool {
    if dp_bits == 0 {
        return true;
    }
    let mask = (1u64 << dp_bits) - 1;
    (hash_point(pt) & mask) == 0
}

#[inline]
fn branch_idx(pt: Point) -> usize {
    (hash_point(pt) >> 16) as usize % BRANCHES
}

#[inline]
fn solve_from_collision(curve: &Curve, a1: u64, b1: u64, a2: u64, b2: u64) -> Option<u64> {
    let r = curve.r;
    let db = mod_sub(b2, b1, r);
    if db == 0 {
        return None;
    }
    let da = mod_sub(a1, a2, r);
    let inv_db = mod_inv(db, r);
    Some(mod_mul(da, inv_db, r))
}

#[inline]
fn lane_den(p1: Point, p2: Point, p: u64) -> u64 {
    match (p1, p2) {
        (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
            if x1 == x2 {
                if mod_add(y1, y2, p) == 0 {
                    0
                } else {
                    mod_add(y1, y1, p)
                }
            } else {
                mod_sub(x2, x1, p)
            }
        }
        _ => 0,
    }
}

/// 1. plain_dp_rho: W = 16 Montgomery-batched cycle-free DP Pollard rho (no negation map).
pub fn solve_plain_dp_rho(curve: &Curve, q: Point, seed: u64) -> SolveResult {
    let table = build_r_add_table(curve, q, seed);
    let mut rng = Rng::new(seed ^ 0x1111_2222_3333_4444);
    let dp_bits = curve.rho_dp_bits;
    let max_walk = (20u64 << dp_bits).max(256);

    let mut dp_table: HashMap<Point, (u64, u64)> = HashMap::new();
    let mut cost = CostCounters::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let mut peak_entries = 0usize;

    #[derive(Clone, Copy)]
    struct Lane {
        pt: Point,
        a: u64,
        b: u64,
        walk_len: u64,
    }

    let mut lanes: Vec<Lane> = (0..BATCH_W)
        .map(|_| {
            let a = rng.secret_nonzero(curve.r);
            let b = rng.secret_nonzero(curve.r);
            let pt = curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q));
            Lane {
                pt,
                a,
                b,
                walk_len: 0,
            }
        })
        .collect();

    let max_total = 40 * (curve.r as f64).sqrt() as u64 + 10_000;
    while total_steps < max_total {
        let mut dens = [0u64; BATCH_W];
        let mut chosen = [0usize; BATCH_W];
        for i in 0..BATCH_W {
            let bi = branch_idx(lanes[i].pt);
            chosen[i] = bi;
            dens[i] = lane_den(lanes[i].pt, table[bi].pt, curve.p);
        }
        let inv_dens = batch_inv(&dens, curve.p, &mut cost);
        for i in 0..BATCH_W {
            let st = table[chosen[i]];
            let next_pt = curve.add_with_inv_dx(lanes[i].pt, st.pt, inv_dens[i], &mut cost);
            let next_a = mod_add(lanes[i].a, st.a, curve.r);
            let next_b = mod_add(lanes[i].b, st.b, curve.r);
            lanes[i].pt = next_pt;
            lanes[i].a = next_a;
            lanes[i].b = next_b;
            lanes[i].walk_len += 1;
            total_steps += 1;

            if is_dp(next_pt, dp_bits) {
                if let Some(&(oa, ob)) = dp_table.get(&next_pt) {
                    if let Some(x) = solve_from_collision(curve, oa, ob, next_a, next_b) {
                        if curve.verify_log(q, x) {
                            return SolveResult {
                                x,
                                verified: true,
                                steps: total_steps,
                                cost,
                                peak_entries: peak_entries.max(dp_table.len()),
                                restarts,
                            };
                        }
                    }
                    // Self-collision or useless collision: restart lane with fresh offset.
                    let a = rng.secret_nonzero(curve.r);
                    let b = rng.secret_nonzero(curve.r);
                    lanes[i] = Lane {
                        pt: curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q)),
                        a,
                        b,
                        walk_len: 0,
                    };
                    restarts += 1;
                } else {
                    dp_table.insert(next_pt, (next_a, next_b));
                    peak_entries = peak_entries.max(dp_table.len());
                    lanes[i].walk_len = 0;
                }
            } else if lanes[i].walk_len >= max_walk {
                let a = rng.secret_nonzero(curve.r);
                let b = rng.secret_nonzero(curve.r);
                lanes[i] = Lane {
                    pt: curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q)),
                    a,
                    b,
                    walk_len: 0,
                };
                restarts += 1;
            }
        }
    }
    SolveResult {
        x: 0,
        verified: false,
        steps: total_steps,
        cost,
        peak_entries,
        restarts,
    }
}

/// 2. best_of_2_shared_pm_w16: W = 16 Montgomery-batched DP rho evaluating both
///    P + R and P - R from one shared denominator (x2 - x1) per lane.
///    Uses DP-first selection (tie-break by smaller hash).
pub fn solve_best_of_2_shared_pm_w16(curve: &Curve, q: Point, seed: u64) -> SolveResult {
    let table = build_r_add_table(curve, q, seed);
    let mut rng = Rng::new(seed ^ 0x2222_3333_4444_5555);
    let dp_bits = curve.rho_dp_bits;
    let max_walk = (20u64 << dp_bits).max(256);

    let mut dp_table: HashMap<Point, (u64, u64)> = HashMap::new();
    let mut cost = CostCounters::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let mut peak_entries = 0usize;

    #[derive(Clone, Copy)]
    struct Lane {
        pt: Point,
        a: u64,
        b: u64,
        walk_len: u64,
    }

    let mut lanes: Vec<Lane> = (0..BATCH_W)
        .map(|_| {
            let a = rng.secret_nonzero(curve.r);
            let b = rng.secret_nonzero(curve.r);
            let pt = curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q));
            Lane {
                pt,
                a,
                b,
                walk_len: 0,
            }
        })
        .collect();

    let p = curve.p;
    let max_total = 40 * (curve.r as f64).sqrt() as u64 + 10_000;
    while total_steps < max_total {
        let mut dens = [0u64; BATCH_W];
        let mut chosen = [0usize; BATCH_W];
        for i in 0..BATCH_W {
            let bi = branch_idx(lanes[i].pt);
            chosen[i] = bi;
            dens[i] = lane_den(lanes[i].pt, table[bi].pt, p);
        }
        let inv_dens = batch_inv(&dens, p, &mut cost);
        for i in 0..BATCH_W {
            let st = table[chosen[i]];
            let (next_pt, next_a, next_b) = match (lanes[i].pt, st.pt) {
                (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) if x1 != x2 => {
                    let inv_dx = inv_dens[i];
                    // Shared denominator gives BOTH P+R and P-R with 1 inversion:
                    // lam_plus  = (y2 - y1) * inv_dx
                    // lam_minus = (-y2 - y1) * inv_dx
                    // Extra cost over single addition: 1 mul (lam_minus), 1 sqr (x3m), 1 mul (y3m), adds.
                    cost.mul += 3;
                    cost.sqr += 2;
                    cost.add += 11;
                    let ny2 = if y2 == 0 { 0 } else { p - y2 };
                    let lam_p = mod_mul(mod_sub(y2, y1, p), inv_dx, p);
                    let x3p = mod_sub(mod_sub(mod_mul(lam_p, lam_p, p), x1, p), x2, p);
                    let y3p = mod_sub(mod_mul(lam_p, mod_sub(x1, x3p, p), p), y1, p);
                    let pt_p = Point::Affine { x: x3p, y: y3p };

                    let lam_m = mod_mul(mod_sub(ny2, y1, p), inv_dx, p);
                    let x3m = mod_sub(mod_sub(mod_mul(lam_m, lam_m, p), x1, p), x2, p);
                    let y3m = mod_sub(mod_mul(lam_m, mod_sub(x1, x3m, p), p), y1, p);
                    let pt_m = Point::Affine { x: x3m, y: y3m };

                    let dp_p = is_dp(pt_p, dp_bits);
                    let dp_m = is_dp(pt_m, dp_bits);
                    let pick_plus = if dp_p && !dp_m {
                        true
                    } else if dp_m && !dp_p {
                        false
                    } else {
                        hash_point(pt_p) <= hash_point(pt_m)
                    };
                    if pick_plus {
                        (
                            pt_p,
                            mod_add(lanes[i].a, st.a, curve.r),
                            mod_add(lanes[i].b, st.b, curve.r),
                        )
                    } else {
                        (
                            pt_m,
                            mod_sub(lanes[i].a, st.a, curve.r),
                            mod_sub(lanes[i].b, st.b, curve.r),
                        )
                    }
                }
                _ => (
                    curve.add_with_inv_dx(lanes[i].pt, st.pt, inv_dens[i], &mut cost),
                    mod_add(lanes[i].a, st.a, curve.r),
                    mod_add(lanes[i].b, st.b, curve.r),
                ),
            };

            lanes[i].pt = next_pt;
            lanes[i].a = next_a;
            lanes[i].b = next_b;
            lanes[i].walk_len += 1;
            total_steps += 1;

            if is_dp(next_pt, dp_bits) {
                if let Some(&(oa, ob)) = dp_table.get(&next_pt) {
                    if let Some(x) = solve_from_collision(curve, oa, ob, next_a, next_b) {
                        if curve.verify_log(q, x) {
                            return SolveResult {
                                x,
                                verified: true,
                                steps: total_steps,
                                cost,
                                peak_entries: peak_entries.max(dp_table.len()),
                                restarts,
                            };
                        }
                    }
                    let a = rng.secret_nonzero(curve.r);
                    let b = rng.secret_nonzero(curve.r);
                    lanes[i] = Lane {
                        pt: curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q)),
                        a,
                        b,
                        walk_len: 0,
                    };
                    restarts += 1;
                } else {
                    dp_table.insert(next_pt, (next_a, next_b));
                    peak_entries = peak_entries.max(dp_table.len());
                    lanes[i].walk_len = 0;
                }
            } else if lanes[i].walk_len >= max_walk {
                let a = rng.secret_nonzero(curve.r);
                let b = rng.secret_nonzero(curve.r);
                lanes[i] = Lane {
                    pt: curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q)),
                    a,
                    b,
                    walk_len: 0,
                };
                restarts += 1;
            }
        }
    }
    SolveResult {
        x: 0,
        verified: false,
        steps: total_steps,
        cost,
        peak_entries,
        restarts,
    }
}

/// 3. grumpy_store_all: zero-precomputation store-all r-adding random walk
///    (stores every visited point with no DP filter; stops on first useful collision).
pub fn solve_grumpy_store_all(curve: &Curve, q: Point, seed: u64) -> SolveResult {
    let table = build_r_add_table(curve, q, seed);
    let mut rng = Rng::new(seed ^ 0x3333_4444_5555_6666);
    let mut visited: HashMap<Point, (u64, u64)> = HashMap::new();
    let mut cost = CostCounters::default();
    let mut steps = 0u64;
    let mut restarts = 0u64;

    let mut a = rng.secret_nonzero(curve.r);
    let mut b = rng.secret_nonzero(curve.r);
    let mut pt = curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q));
    visited.insert(pt, (a, b));

    let max_steps = 20 * (curve.r as f64).sqrt() as u64 + 1000;
    while steps < max_steps {
        let st = table[branch_idx(pt)];
        pt = curve.add_counted(pt, st.pt, &mut cost);
        a = mod_add(a, st.a, curve.r);
        b = mod_add(b, st.b, curve.r);
        steps += 1;

        if let Some(&(oa, ob)) = visited.get(&pt) {
            if let Some(x) = solve_from_collision(curve, oa, ob, a, b) {
                if curve.verify_log(q, x) {
                    return SolveResult {
                        x,
                        verified: true,
                        steps,
                        cost,
                        peak_entries: visited.len(),
                        restarts,
                    };
                }
            }
            // Restart on useless collision.
            a = rng.secret_nonzero(curve.r);
            b = rng.secret_nonzero(curve.r);
            pt = curve.add(curve.mul_scalar(a, curve.g), curve.mul_scalar(b, q));
            restarts += 1;
        } else {
            visited.insert(pt, (a, b));
        }
    }
    SolveResult {
        x: 0,
        verified: false,
        steps,
        cost,
        peak_entries: visited.len(),
        restarts,
    }
}

/// Diagnostic reference: balanced deterministic BSGS (no negation map, M = floor(sqrt(r/2))).
pub fn solve_bsgs_balanced(curve: &Curve, q: Point) -> SolveResult {
    let m = (((curve.r as f64) / 2.0).sqrt().floor() as u64).max(1);
    let mut babies: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cost = CostCounters::default();
    let mut steps = 0u64;

    let mut cur = Point::Inf;
    babies.insert(cur, 0);
    for j in 1..m {
        cur = curve.add_counted(cur, curve.g, &mut cost);
        steps += 1;
        babies.insert(cur, j);
    }

    let neg_mg = curve.neg(curve.mul_scalar(m, curve.g));
    let mut giant = q;
    let max_giants = curve.r / m + 2;
    for i in 0..max_giants {
        if let Some(&j) = babies.get(&giant) {
            let x = mod_add(mod_mul(i, m, curve.r), j, curve.r);
            if curve.verify_log(q, x) {
                return SolveResult {
                    x,
                    verified: true,
                    steps,
                    cost,
                    peak_entries: babies.len(),
                    restarts: 0,
                };
            }
        }
        giant = curve.add_counted(giant, neg_mg, &mut cost);
        steps += 1;
    }
    SolveResult {
        x: 0,
        verified: false,
        steps,
        cost,
        peak_entries: babies.len(),
        restarts: 0,
    }
}

/// 4. advice_table_bl: Bernstein-Lange precomputed DP advice table reused across K targets.
#[derive(Clone, Debug)]
pub struct AdviceTable {
    pub step_table: Vec<(u64, Point)>,
    pub dp_map: HashMap<Point, u64>,
    pub dp_bits: u32,
    pub offline_steps: u64,
    pub offline_cost: CostCounters,
    pub capped_walks: u64,
}

impl AdviceTable {
    pub fn build(curve: &Curve, seed: u64) -> Self {
        let step_table = build_g_only_table(curve, seed);
        let mut rng = Rng::new(seed ^ 0x4444_5555_6666_7777);
        let target_entries = curve.advice_t_adv;
        let dp_bits = curve.advice_dp_bits;
        let max_walk = (16u64 << dp_bits).max(256);

        let mut dp_map: HashMap<Point, u64> = HashMap::with_capacity(target_entries);
        let mut offline_cost = CostCounters::default();
        let mut offline_steps = 0u64;
        let mut capped_walks = 0u64;

        let max_offline = (target_entries as u64) * (1u64 << dp_bits) * 20 + 50_000;
        while dp_map.len() < target_entries && offline_steps < max_offline {
            let mut a = rng.secret_nonzero(curve.r);
            let mut pt = curve.mul_scalar(a, curve.g);
            let mut walk_len = 0u64;
            while walk_len < max_walk {
                let (sa, sp) = step_table[branch_idx(pt)];
                pt = curve.add_counted(pt, sp, &mut offline_cost);
                a = mod_add(a, sa, curve.r);
                offline_steps += 1;
                walk_len += 1;
                if is_dp(pt, dp_bits) {
                    dp_map.entry(pt).or_insert(a);
                    break;
                }
            }
            if walk_len >= max_walk {
                capped_walks += 1;
            }
        }
        Self {
            step_table,
            dp_map,
            dp_bits,
            offline_steps,
            offline_cost,
            capped_walks,
        }
    }

    pub fn solve_online(&self, curve: &Curve, q: Point, seed: u64) -> SolveResult {
        let mut rng = Rng::new(seed ^ 0x7777_8888_9999_aaaa);
        let max_walk = (16u64 << self.dp_bits).max(256);
        let mut cost = CostCounters::default();
        let mut steps = 0u64;
        let mut restarts = 0u64;
        let max_steps = 40 * curve.r + 10_000;

        let mut attempt = 0u64;
        while steps < max_steps {
            let c0 = if attempt == 0 {
                0
            } else {
                rng.secret_nonzero(curve.r)
            };
            attempt += 1;
            let mut c = c0;
            let mut pt = if c0 == 0 {
                q
            } else {
                curve.add(q, curve.mul_scalar(c0, curve.g))
            };
            let mut walk_len = 0u64;
            while walk_len < max_walk {
                let (sa, sp) = self.step_table[branch_idx(pt)];
                pt = curve.add_counted(pt, sp, &mut cost);
                c = mod_add(c, sa, curve.r);
                steps += 1;
                walk_len += 1;
                if is_dp(pt, self.dp_bits) {
                    if let Some(&a_stored) = self.dp_map.get(&pt) {
                        let x = mod_sub(a_stored, c, curve.r);
                        if curve.verify_log(q, x) {
                            return SolveResult {
                                x,
                                verified: true,
                                steps,
                                cost,
                                peak_entries: self.dp_map.len(),
                                restarts,
                            };
                        }
                    }
                    break;
                }
            }
            restarts += 1;
        }
        SolveResult {
            x: 0,
            verified: false,
            steps,
            cost,
            peak_entries: self.dp_map.len(),
            restarts,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curves_are_valid_prime_order() {
        for c in &CURVES {
            assert!(c.on_curve(c.g), "G not on curve {}", c.label);
            assert_eq!(
                c.mul_scalar(c.r, c.g),
                Point::Inf,
                "[r]G != Inf on {}",
                c.label
            );
            assert_ne!(
                c.mul_scalar(c.r - 1, c.g),
                Point::Inf,
                "[r-1]G == Inf on {}",
                c.label
            );
        }
    }

    #[test]
    fn batch_inv_matches_individual() {
        let p = 65537u64;
        let vals = [0u64, 1, 2, 17, 12345, 0, 65536, 42];
        let mut cost = CostCounters::default();
        let invs = batch_inv(&vals, p, &mut cost);
        for (&v, &iv) in vals.iter().zip(invs.iter()) {
            if v == 0 {
                assert_eq!(iv, 0);
            } else {
                assert_eq!(mod_mul(v, iv, p), 1);
            }
        }
        assert_eq!(cost.inv, 1);
    }

    #[test]
    fn all_schedules_recover_blind_secrets_c16() {
        let c = &CURVES[0];
        let mut rng = Rng::new(987654321);
        let adv = AdviceTable::build(c, 11111);
        assert_eq!(adv.dp_map.len(), c.advice_t_adv);

        for i in 0..8u64 {
            let x = rng.secret_nonzero(c.r);
            let q = c.mul_scalar(x, c.g);

            let r1 = solve_plain_dp_rho(c, q, 20000 + i);
            assert!(r1.verified && r1.x == x, "plain_dp_rho failed");

            let r2 = solve_best_of_2_shared_pm_w16(c, q, 30000 + i);
            assert!(r2.verified && r2.x == x, "best_of_2 failed");

            let r3 = solve_grumpy_store_all(c, q, 40000 + i);
            assert!(r3.verified && r3.x == x, "grumpy_store_all failed");

            let r4 = solve_bsgs_balanced(c, q);
            assert!(r4.verified && r4.x == x, "bsgs_balanced failed");

            let r5 = adv.solve_online(c, q, 50000 + i);
            assert!(r5.verified && r5.x == x, "advice_table_bl failed");
        }
    }
}
