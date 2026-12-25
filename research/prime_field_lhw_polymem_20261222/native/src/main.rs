#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::time::Instant;

// ---------------------------------------------------------------------------
// SplitMix64 deterministic PRNG
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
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

    fn next_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        // Rejection sampling for unbiased range.
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let x = self.next_u64();
            if x < zone {
                return x % bound;
            }
        }
    }
}

fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

// ---------------------------------------------------------------------------
// Combinatorics: exact binomial coefficients and unranking
// ---------------------------------------------------------------------------

fn binom(n: u32, k: u32) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut num: u128 = 1;
    let mut den: u128 = 1;
    for i in 0..k {
        num *= (n - i) as u128;
        den *= (i + 1) as u128;
    }
    (num / den) as u64
}

fn unrank_comb(n: u32, k: u32, mut rank: u64) -> u64 {
    let mut mask: u64 = 0;
    let mut rem_k = k;
    for bit in (0..n).rev() {
        if rem_k == 0 {
            break;
        }
        let c = binom(bit, rem_k);
        if rank >= c {
            rank -= c;
            mask |= 1u64 << bit;
            rem_k -= 1;
        }
    }
    debug_assert_eq!(mask.count_ones(), k);
    mask
}

fn map_comb_to_subset(subset_bits: &[u32], local_k: u32, rank: u64) -> u64 {
    let local_mask = unrank_comb(subset_bits.len() as u32, local_k, rank);
    let mut global_mask: u64 = 0;
    for (idx, &bit_pos) in subset_bits.iter().enumerate() {
        if (local_mask >> idx) & 1 == 1 {
            global_mask |= 1u64 << bit_pos;
        }
    }
    global_mask
}

// ---------------------------------------------------------------------------
// Exact modular arithmetic & primality
// ---------------------------------------------------------------------------

fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 0..s - 1 {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

// ---------------------------------------------------------------------------
// F_p operation counter & short Weierstrass curve E(F_p)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct FpStats {
    add: u64,
    sub: u64,
    mul: u64,
    sqr: u64,
    inv: u64,
}

impl FpStats {
    fn total(&self) -> u64 {
        self.add + self.sub + self.mul + self.sqr + self.inv
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Point {
    Inf,
    Aff { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    g: Point,
}

impl Curve {
    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff { x, y } => {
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

    fn neg(&self, pt: Point, stats: &mut FpStats) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff { x, y } => {
                if y == 0 {
                    Point::Aff { x, y: 0 }
                } else {
                    stats.sub += 1;
                    Point::Aff { x, y: self.p - y }
                }
            }
        }
    }

    fn add(&self, p1: Point, p2: Point, stats: &mut FpStats) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff { x: x1, y: y1 }, Point::Aff { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling: lambda = (3*x1^2 + a) / (2*y1)
                    stats.sqr += 1;
                    let x1_sq = mod_mul(x1, x1, p);
                    stats.add += 2;
                    let three_x1_sq = mod_add(mod_add(x1_sq, x1_sq, p), x1_sq, p);
                    stats.add += 1;
                    let num = mod_add(three_x1_sq, self.a, p);
                    stats.add += 1;
                    let den = mod_add(y1, y1, p);
                    stats.inv += 1;
                    let inv_den = mod_inv(den, p).expect("nonzero denominator");
                    stats.mul += 1;
                    let lam = mod_mul(num, inv_den, p);
                    stats.sqr += 1;
                    let lam_sq = mod_mul(lam, lam, p);
                    stats.sub += 2;
                    let x3 = mod_sub(mod_sub(lam_sq, x1, p), x1, p);
                    stats.sub += 1;
                    let dx = mod_sub(x1, x3, p);
                    stats.mul += 1;
                    let ldx = mod_mul(lam, dx, p);
                    stats.sub += 1;
                    let y3 = mod_sub(ldx, y1, p);
                    Point::Aff { x: x3, y: y3 }
                } else {
                    // Point addition: lambda = (y2 - y1) / (x2 - x1)
                    stats.sub += 1;
                    let num = mod_sub(y2, y1, p);
                    stats.sub += 1;
                    let den = mod_sub(x2, x1, p);
                    stats.inv += 1;
                    let inv_den = mod_inv(den, p).expect("nonzero denominator");
                    stats.mul += 1;
                    let lam = mod_mul(num, inv_den, p);
                    stats.sqr += 1;
                    let lam_sq = mod_mul(lam, lam, p);
                    stats.sub += 2;
                    let x3 = mod_sub(mod_sub(lam_sq, x1, p), x2, p);
                    stats.sub += 1;
                    let dx = mod_sub(x1, x3, p);
                    stats.mul += 1;
                    let ldx = mod_mul(lam, dx, p);
                    stats.sub += 1;
                    let y3 = mod_sub(ldx, y1, p);
                    Point::Aff { x: x3, y: y3 }
                }
            }
        }
    }

    fn sub(&self, p1: Point, p2: Point, stats: &mut FpStats) -> Point {
        let neg_p2 = self.neg(p2, stats);
        self.add(p1, neg_p2, stats)
    }

    fn mul_scalar(&self, mut pt: Point, mut k: u64, stats: &mut FpStats) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt, stats);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add(pt, pt, stats);
            }
        }
        acc
    }

    fn build_pow2_table(&self, m: u32, stats: &mut FpStats) -> Vec<Point> {
        let mut tbl = Vec::with_capacity(m as usize);
        let mut cur = self.g;
        for _ in 0..m {
            tbl.push(cur);
            cur = self.add(cur, cur, stats);
        }
        tbl
    }

    fn eval_mask(&self, mut mask: u64, pow2_g: &[Point], stats: &mut FpStats) -> Point {
        let mut acc = Point::Inf;
        while mask != 0 {
            let i = mask.trailing_zeros() as usize;
            acc = self.add(acc, pow2_g[i], stats);
            mask &= mask - 1;
        }
        acc
    }
}

/// Deterministic prime-order curve with p >= 2^25 verified via Legendre trace
/// and point order check.
fn select_curve() -> Curve {
    // Fixed prime p = 2^25 + 35 = 33554467.
    let p: u64 = 33_554_467;
    assert!(p >= (1u64 << 25));
    assert!(is_prime_u64(p));
    let a: u64 = 1;
    // Search b >= 1 for a prime-order curve using BSGS in the Hasse interval.
    let sqrt_p = (p as f64).sqrt().ceil() as i64;
    let lo = (p as i64) + 1 - 2 * sqrt_p;
    let hi = (p as i64) + 1 + 2 * sqrt_p;
    let m_step = (2 * sqrt_p as u64).isqrt() + 2;

    for b in 1u64..1000 {
        // Non-singular: 4a^3 + 27b^2 != 0 mod p
        let disc = mod_add(
            mod_mul(4, mod_mul(mod_mul(a, a, p), a, p), p),
            mod_mul(27, mod_mul(b, b, p), p),
            p,
        );
        if disc == 0 {
            continue;
        }
        let dummy_curve = Curve {
            p,
            a,
            b,
            r: 0,
            g: Point::Inf,
        };
        let mut stats = FpStats::default();
        // Find a point on E(F_p)
        let mut found_pt = None;
        for x in 1u64..200 {
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
                b,
                p,
            );
            if mod_pow(rhs, (p - 1) / 2, p) == 1 {
                // p = 3 mod 4 check: 33554467 % 4 == 3
                let y = mod_pow(rhs, (p + 1) / 4, p);
                let pt = Point::Aff { x, y };
                if dummy_curve.is_on_curve(pt) {
                    found_pt = Some(pt);
                    break;
                }
            }
        }
        let g = match found_pt {
            Some(pt) => pt,
            None => continue,
        };

        // BSGS for order of g inside [lo, hi].
        let mut baby = HashMap::with_capacity(m_step as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..m_step {
            baby.insert(cur, j);
            cur = dummy_curve.add(cur, g, &mut stats);
        }
        let step = cur; // [m_step]G
        let base_pt = dummy_curve.mul_scalar(g, lo as u64, &mut stats);
        let neg_step = dummy_curve.neg(step, &mut stats);
        let mut gamma = base_pt;
        let max_i = ((hi - lo) as u64) / m_step + 2;
        let mut candidates = Vec::new();
        for i in 0..=max_i {
            if let Some(&j) = baby.get(&gamma) {
                let ord = (lo as u64) + i * m_step + j;
                if ord >= (lo as u64) && ord <= (hi as u64) {
                    candidates.push(ord);
                }
            }
            gamma = dummy_curve.add(gamma, neg_step, &mut stats);
        }
        //Wait: gamma = [lo - i*m_step]G, so gamma == [j]G => [lo - i*m_step - j]G = O.
        // We want gamma = [lo + i*m_step]G! Let's redo with +step.
        candidates.clear();
        let mut gamma = base_pt;
        for i in 0..=max_i {
            if let Some(&j) = baby.get(&gamma) {
                let ord = (lo as u64) + i * m_step - j;
                if ord >= (lo as u64) && ord <= (hi as u64) {
                    candidates.push(ord);
                }
            }
            gamma = dummy_curve.add(gamma, step, &mut stats);
        }
        if candidates.len() == 1 {
            let r = candidates[0];
            if r > (1u64 << 25) && is_prime_u64(r) {
                let c = Curve { p, a, b, r, g };
                let check = c.mul_scalar(g, r, &mut stats);
                if check == Point::Inf {
                    return c;
                }
            }
        }
    }
    panic!("failed to find prime-order curve");
}

// ---------------------------------------------------------------------------
// Point hashing for deterministic walks
// ---------------------------------------------------------------------------

fn hash_point(salt: u64, pt: Point) -> u64 {
    match pt {
        Point::Inf => mix64(salt ^ 0xdead_beef_cafe_babe),
        Point::Aff { x, y } => {
            let h1 = mix64(salt ^ x.wrapping_mul(0x517c_c1b7_2722_0a95));
            mix64(h1 ^ y.wrapping_add(0x9e37_79b9_7f4a_7c15))
        }
    }
}

// ---------------------------------------------------------------------------
// Solver outcome
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct SolveOutcome {
    recovered_k: u64,
    exact_match: bool,
    group_verified: bool,
    steps: u64,
    restarts: u64,
    same_side_collisions: u64,
    tail_zero_restarts: u64,
    false_collision_restarts: u64,
    peak_dynamic_entries: u64,
    base_table_entries: u64,
    fp: FpStats,
}

// ---------------------------------------------------------------------------
// Arm 1: lhw_polymem_rho (O(1) dynamic memory Floyd walk over L_0 U L_1)
// ---------------------------------------------------------------------------

fn polymem_step_label(salt: u64, pt: Point, m: u32, w1: u32, w2: u32) -> (u8, u64) {
    let h = hash_point(salt, pt);
    let side = (h & 1) as u8;
    let w_side = if side == 0 { w1 } else { w2 };
    let rank = (h >> 1) % binom(m, w_side);
    let mask = unrank_comb(m, w_side, rank);
    (side, mask)
}

struct PolymemCtx<'a> {
    curve: &'a Curve,
    q: Point,
    pow2_g: &'a [Point],
    m: u32,
    w1: u32,
    w2: u32,
}

fn polymem_step_eval(ctx: &PolymemCtx<'_>, salt: u64, pt: Point, stats: &mut FpStats) -> Point {
    let (side, mask) = polymem_step_label(salt, pt, ctx.m, ctx.w1, ctx.w2);
    let s = ctx.curve.eval_mask(mask, ctx.pow2_g, stats);
    if side == 0 {
        s
    } else {
        ctx.curve.sub(ctx.q, s, stats)
    }
}

fn solve_lhw_polymem_rho(
    curve: &Curve,
    q: Point,
    m: u32,
    w: u32,
    true_k: u64,
    solver_seed: u64,
) -> SolveOutcome {
    let mut stats = FpStats::default();
    let pow2_g = curve.build_pow2_table(m, &mut stats);
    let w1 = w / 2;
    let w2 = w - w1;
    let ctx = PolymemCtx {
        curve,
        q,
        pow2_g: &pow2_g,
        m,
        w1,
        w2,
    };
    let mut steps: u64 = 0;
    let mut restarts: u64 = 0;
    let mut same_side_collisions: u64 = 0;
    let mut tail_zero_restarts: u64 = 0;
    let mut false_collision_restarts: u64 = 0;
    // Dynamic EC points held simultaneously: tortoise, hare, prev_tortoise, prev_hare.
    let peak_dynamic_entries: u64 = 4;

    let max_restarts: u64 = 200_000;
    for restart in 0..max_restarts {
        let salt = mix64(solver_seed ^ restart.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let seed_pt = Point::Aff {
            x: restart % curve.p,
            y: salt % curve.p,
        };
        let x0 = polymem_step_eval(&ctx, salt, seed_pt, &mut stats);
        steps += 1;

        let mut tortoise = polymem_step_eval(&ctx, salt, x0, &mut stats);
        let h1 = polymem_step_eval(&ctx, salt, x0, &mut stats);
        let mut hare = polymem_step_eval(&ctx, salt, h1, &mut stats);
        steps += 3;

        while tortoise != hare {
            tortoise = polymem_step_eval(&ctx, salt, tortoise, &mut stats);
            let h_mid = polymem_step_eval(&ctx, salt, hare, &mut stats);
            hare = polymem_step_eval(&ctx, salt, h_mid, &mut stats);
            steps += 3;
        }

        // Find cycle entry predecessors (p1, p2) with F(p1) == F(p2) and p1 != p2.
        let mut p1 = x0;
        let mut p2 = tortoise;
        if p1 == p2 {
            tail_zero_restarts += 1;
            restarts += 1;
            continue;
        }
        loop {
            let n1 = polymem_step_eval(&ctx, salt, p1, &mut stats);
            let n2 = polymem_step_eval(&ctx, salt, p2, &mut stats);
            steps += 2;
            if n1 == n2 {
                break;
            }
            p1 = n1;
            p2 = n2;
        }

        let (side1, mask1) = polymem_step_label(salt, p1, m, w1, w2);
        let (side2, mask2) = polymem_step_label(salt, p2, m, w1, w2);
        if side1 != side2 {
            let k_cand = mod_add(mask1 % curve.r, mask2 % curve.r, curve.r);
            let check = curve.mul_scalar(curve.g, k_cand, &mut stats);
            if check == q {
                return SolveOutcome {
                    recovered_k: k_cand,
                    exact_match: k_cand == true_k,
                    group_verified: true,
                    steps,
                    restarts,
                    same_side_collisions,
                    tail_zero_restarts,
                    false_collision_restarts,
                    peak_dynamic_entries,
                    base_table_entries: m as u64,
                    fp: stats,
                };
            }
            false_collision_restarts += 1;
        } else {
            same_side_collisions += 1;
        }
        restarts += 1;
    }

    panic!(
        "lhw_polymem_rho failed to recover k={} (m={}, w={})",
        true_k, m, w
    );
}

// ---------------------------------------------------------------------------
// Arm 2: lhw_mitm_reference (exact split-weight MITM)
// ---------------------------------------------------------------------------

fn solve_lhw_mitm_reference(
    curve: &Curve,
    q: Point,
    m: u32,
    w: u32,
    true_k: u64,
    solver_seed: u64,
) -> SolveOutcome {
    let mut stats = FpStats::default();
    let pow2_g = curve.build_pow2_table(m, &mut stats);
    let m1 = m / 2;
    let m2 = m - m1;
    let w1 = w / 2;
    let w2 = w - w1;
    let n1 = binom(m1, w1);
    let n2 = binom(m2, w2);

    let mut steps: u64 = 0;
    let mut peak_dynamic_entries: u64 = 0;
    let mut rng = SplitMix64::new(solver_seed);
    let mut perm: Vec<u32> = (0..m).collect();

    for trial in 0..10_000u64 {
        // Deterministic Fisher-Yates shuffle.
        for i in (1..m as usize).rev() {
            let j = rng.next_range((i + 1) as u64) as usize;
            perm.swap(i, j);
        }
        let s0 = &perm[..m1 as usize];
        let s1 = &perm[m1 as usize..];

        let mut table: HashMap<Point, u64> = HashMap::with_capacity(n1 as usize);
        for rank in 0..n1 {
            let mask_a = map_comb_to_subset(s0, w1, rank);
            let pt = curve.eval_mask(mask_a, &pow2_g, &mut stats);
            table.insert(pt, mask_a);
            steps += 1;
        }
        if (table.len() as u64) > peak_dynamic_entries {
            peak_dynamic_entries = table.len() as u64;
        }

        for rank in 0..n2 {
            let mask_b = map_comb_to_subset(s1, w2, rank);
            let pt_b = curve.eval_mask(mask_b, &pow2_g, &mut stats);
            let target = curve.sub(q, pt_b, &mut stats);
            steps += 1;
            if let Some(&mask_a) = table.get(&target) {
                let k_cand = mod_add(mask_a % curve.r, mask_b % curve.r, curve.r);
                let check = curve.mul_scalar(curve.g, k_cand, &mut stats);
                if check == q {
                    return SolveOutcome {
                        recovered_k: k_cand,
                        exact_match: k_cand == true_k,
                        group_verified: true,
                        steps,
                        restarts: trial,
                        same_side_collisions: 0,
                        tail_zero_restarts: 0,
                        false_collision_restarts: 0,
                        peak_dynamic_entries,
                        base_table_entries: m as u64,
                        fp: stats,
                    };
                }
            }
        }
    }

    panic!(
        "lhw_mitm_reference failed to recover k={} (m={}, w={})",
        true_k, m, w
    );
}

// ---------------------------------------------------------------------------
// Arm 3: cyclefree_pollard_rho (generic full-group DP Pollard rho)
// ---------------------------------------------------------------------------

fn solve_cyclefree_pollard_rho(
    curve: &Curve,
    q: Point,
    m: u32,
    true_k: u64,
    solver_seed: u64,
) -> SolveOutcome {
    let mut stats = FpStats::default();
    let r = curve.r;
    let mut rng = SplitMix64::new(solver_seed);

    const N_BRANCH: usize = 16;
    const DP_MASK: u64 = 0x0F; // 1/16 distinguished point density.
    const MAX_WALK_LEN: u64 = 8_192;

    let mut alphas = [0u64; N_BRANCH];
    let mut betas = [0u64; N_BRANCH];
    let mut steps_pts = [Point::Inf; N_BRANCH];
    for j in 0..N_BRANCH {
        alphas[j] = rng.next_range(r);
        betas[j] = rng.next_range(r);
        let p_a = curve.mul_scalar(curve.g, alphas[j], &mut stats);
        let p_b = curve.mul_scalar(q, betas[j], &mut stats);
        steps_pts[j] = curve.add(p_a, p_b, &mut stats);
    }

    let mut table: HashMap<Point, (u64, u64)> = HashMap::new();
    let mut total_steps: u64 = 0;
    let mut restarts: u64 = 0;
    let mut peak_dynamic_entries: u64 = 0;

    for walk in 0..50_000u64 {
        let mut a = rng.next_range(r);
        let mut b = rng.next_range(r);
        let p_a = curve.mul_scalar(curve.g, a, &mut stats);
        let p_b = curve.mul_scalar(q, b, &mut stats);
        let mut pt = curve.add(p_a, p_b, &mut stats);
        let mut walk_steps: u64 = 0;

        while walk_steps < MAX_WALK_LEN {
            let h = hash_point(solver_seed ^ 0x4450_5248_4f30_0001, pt);
            if (h & DP_MASK) == 0 {
                if let Some(&(a1, b1)) = table.get(&pt) {
                    let db = mod_sub(b, b1, r);
                    if db != 0 {
                        let da = mod_sub(a1, a, r);
                        if let Some(inv_db) = mod_inv(db, r) {
                            let k_cand = mod_mul(da, inv_db, r);
                            let check = curve.mul_scalar(curve.g, k_cand, &mut stats);
                            if check == q {
                                return SolveOutcome {
                                    recovered_k: k_cand,
                                    exact_match: k_cand == true_k,
                                    group_verified: true,
                                    steps: total_steps,
                                    restarts,
                                    same_side_collisions: 0,
                                    tail_zero_restarts: 0,
                                    false_collision_restarts: 0,
                                    peak_dynamic_entries,
                                    base_table_entries: N_BRANCH as u64,
                                    fp: stats,
                                };
                            }
                        }
                    }
                    // Degenerate collision: start a fresh walk.
                    break;
                }
                table.insert(pt, (a, b));
                if (table.len() as u64) > peak_dynamic_entries {
                    peak_dynamic_entries = table.len() as u64;
                }
            }
            let j = (h & (N_BRANCH as u64 - 1)) as usize;
            pt = curve.add(pt, steps_pts[j], &mut stats);
            a = mod_add(a, alphas[j], r);
            b = mod_add(b, betas[j], r);
            total_steps += 1;
            walk_steps += 1;
        }
        restarts = walk + 1;
    }

    panic!(
        "cyclefree_pollard_rho failed to recover k={} (m={})",
        true_k, m
    );
}

// ---------------------------------------------------------------------------
// Target sampling & main benchmark harness
// ---------------------------------------------------------------------------

fn sample_targets(m: u32, w: u32, count: usize, seed: u64) -> Vec<u64> {
    let total = binom(m, w);
    let mut rng = SplitMix64::new(seed);
    let mut chosen = HashSet::with_capacity(count);
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let rank = rng.next_range(total);
        if chosen.insert(rank) {
            out.push(unrank_comb(m, w, rank));
        }
    }
    out
}

struct RowMeta<'a> {
    cell: &'a str,
    arm: &'a str,
    m: u32,
    w: u32,
    target_idx: usize,
    k: u64,
    is_aa: bool,
    sqrt_cmw: f64,
}

fn json_row(meta: &RowMeta<'_>, o: &SolveOutcome) -> String {
    let step_ratio = (o.steps as f64) / meta.sqrt_cmw;
    format!(
        "{{\"cell\":\"{}\",\"arm\":\"{}\",\"m\":{},\"w\":{},\"target_idx\":{},\"k\":{},\"is_aa\":{},\"recovered_k\":{},\"exact_match\":{},\"group_verified\":{},\"steps\":{},\"step_ratio_sqrt_cmw\":{:.6},\"restarts\":{},\"same_side_collisions\":{},\"tail_zero_restarts\":{},\"false_collision_restarts\":{},\"peak_dynamic_entries\":{},\"base_table_entries\":{},\"fp_add\":{},\"fp_sub\":{},\"fp_mul\":{},\"fp_sqr\":{},\"fp_inv\":{},\"fp_total\":{}}}",
        meta.cell,
        meta.arm,
        meta.m,
        meta.w,
        meta.target_idx,
        meta.k,
        meta.is_aa,
        o.recovered_k,
        o.exact_match,
        o.group_verified,
        o.steps,
        step_ratio,
        o.restarts,
        o.same_side_collisions,
        o.tail_zero_restarts,
        o.false_collision_restarts,
        o.peak_dynamic_entries,
        o.base_table_entries,
        o.fp.add,
        o.fp.sub,
        o.fp.mul,
        o.fp.sqr,
        o.fp.inv,
        o.fp.total(),
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_dir = args
        .get(1)
        .map(|s| s.as_str())
        .unwrap_or("../results");
    fs::create_dir_all(out_dir).expect("create results dir");

    let t0 = Instant::now();
    let curve = select_curve();
    let (gx, gy) = match curve.g {
        Point::Aff { x, y } => (x, y),
        Point::Inf => unreachable!(),
    };
    eprintln!(
        "Curve selected: p={} ({:.2} bits), a={}, b={}, r={} ({:.2} bits), G=({}, {})",
        curve.p,
        (curve.p as f64).log2(),
        curve.a,
        curve.b,
        curve.r,
        (curve.r as f64).log2(),
        gx,
        gy
    );

    let cells: &[(u32, u32, u64)] = &[
        (16, 4, 0x1604_2026_1222_0001),
        (16, 5, 0x1605_2026_1222_0002),
        (16, 6, 0x1606_2026_1222_0003),
        (20, 4, 0x2004_2026_1222_0004),
        (20, 5, 0x2005_2026_1222_0005),
        (20, 6, 0x2006_2026_1222_0006),
        (24, 4, 0x2404_2026_1222_0007),
        (24, 5, 0x2405_2026_1222_0008),
        (24, 6, 0x2406_2026_1222_0009),
    ];
    let targets_per_cell = 30usize;
    let seed_poly: u64 = 0x706f_6c79_2026_1222;
    let seed_mitm: u64 = 0x6d69_746d_2026_1222;
    let seed_rho: u64 = 0x7268_6f30_2026_1222;

    let raw_path = format!("{}/raw_runs.jsonl", out_dir);
    let mut writer = BufWriter::new(File::create(&raw_path).expect("create raw_runs.jsonl"));

    let mut total_targets = 0usize;
    let mut aa_primary: Vec<String> = Vec::new();
    let mut aa_replicate: Vec<String> = Vec::new();

    for &(m, w, cell_seed) in cells {
        let cell_name = format!("m{}_w{}", m, w);
        let targets = sample_targets(m, w, targets_per_cell, cell_seed);
        let sqrt_cmw = (binom(m, w) as f64).sqrt();
        let mut dummy_stats = FpStats::default();
        for (idx, &k) in targets.iter().enumerate() {
            let q = curve.mul_scalar(curve.g, k, &mut dummy_stats);
            let s_poly = mix64(seed_poly ^ cell_seed ^ idx as u64);
            let s_mitm = mix64(seed_mitm ^ cell_seed ^ idx as u64);
            let s_rho = mix64(seed_rho ^ cell_seed ^ idx as u64);

            let o_poly = solve_lhw_polymem_rho(&curve, q, m, w, k, s_poly);
            let o_mitm = solve_lhw_mitm_reference(&curve, q, m, w, k, s_mitm);
            let o_rho = solve_cyclefree_pollard_rho(&curve, q, m, k, s_rho);

            assert!(o_poly.exact_match && o_poly.group_verified);
            assert!(o_mitm.exact_match && o_mitm.group_verified);
            assert!(o_rho.exact_match && o_rho.group_verified);

            let r_poly = json_row(
                &RowMeta { cell: &cell_name, arm: "lhw_polymem_rho", m, w, target_idx: idx, k, is_aa: false, sqrt_cmw },
                &o_poly,
            );
            let r_mitm = json_row(
                &RowMeta { cell: &cell_name, arm: "lhw_mitm_reference", m, w, target_idx: idx, k, is_aa: false, sqrt_cmw },
                &o_mitm,
            );
            let r_rho = json_row(
                &RowMeta { cell: &cell_name, arm: "cyclefree_pollard_rho", m, w, target_idx: idx, k, is_aa: false, sqrt_cmw },
                &o_rho,
            );
            writeln!(writer, "{}", r_poly).unwrap();
            writeln!(writer, "{}", r_mitm).unwrap();
            writeln!(writer, "{}", r_rho).unwrap();

            if m == 20 && w == 5 {
                aa_primary.push(r_poly);
                aa_primary.push(r_mitm);
                aa_primary.push(r_rho);
            }
            total_targets += 1;
        }
        eprintln!("Completed cell {} ({} targets)", cell_name, targets_per_cell);
    }

    // A/A deterministic replicate on (m=20, w=5).
    {
        let m = 20u32;
        let w = 5u32;
        let cell_seed: u64 = 0x2005_2026_1222_0005;
        let cell_name = "m20_w5";
        let targets = sample_targets(m, w, targets_per_cell, cell_seed);
        let sqrt_cmw = (binom(m, w) as f64).sqrt();
        let mut dummy_stats = FpStats::default();
        for (idx, &k) in targets.iter().enumerate() {
            let q = curve.mul_scalar(curve.g, k, &mut dummy_stats);
            let s_poly = mix64(seed_poly ^ cell_seed ^ idx as u64);
            let s_mitm = mix64(seed_mitm ^ cell_seed ^ idx as u64);
            let s_rho = mix64(seed_rho ^ cell_seed ^ idx as u64);

            let o_poly = solve_lhw_polymem_rho(&curve, q, m, w, k, s_poly);
            let o_mitm = solve_lhw_mitm_reference(&curve, q, m, w, k, s_mitm);
            let o_rho = solve_cyclefree_pollard_rho(&curve, q, m, k, s_rho);

            let r_poly = json_row(
                &RowMeta { cell: cell_name, arm: "lhw_polymem_rho", m, w, target_idx: idx, k, is_aa: true, sqrt_cmw },
                &o_poly,
            );
            let r_mitm = json_row(
                &RowMeta { cell: cell_name, arm: "lhw_mitm_reference", m, w, target_idx: idx, k, is_aa: true, sqrt_cmw },
                &o_mitm,
            );
            let r_rho = json_row(
                &RowMeta { cell: cell_name, arm: "cyclefree_pollard_rho", m, w, target_idx: idx, k, is_aa: true, sqrt_cmw },
                &o_rho,
            );
            writeln!(writer, "{}", r_poly).unwrap();
            writeln!(writer, "{}", r_mitm).unwrap();
            writeln!(writer, "{}", r_rho).unwrap();

            aa_replicate.push(r_poly);
            aa_replicate.push(r_mitm);
            aa_replicate.push(r_rho);
        }
    }
    writer.flush().unwrap();

    // Check exact A/A parity after normalizing is_aa flag.
    let mut aa_mismatches = 0usize;
    assert_eq!(aa_primary.len(), aa_replicate.len());
    for (p, r) in aa_primary.iter().zip(aa_replicate.iter()) {
        if p != &r.replace("\"is_aa\":true", "\"is_aa\":false") {
            aa_mismatches += 1;
        }
    }

    let meta_path = format!("{}/run_meta.json", out_dir);
    let elapsed_ms = t0.elapsed().as_millis();
    let meta = format!(
        "{{\n  \"experiment_id\": \"LHW-POLYMEM-COLLISION-20261222\",\n  \"curve\": {{\"p\": {}, \"a\": {}, \"b\": {}, \"r\": {}, \"gx\": {}, \"gy\": {}}},\n  \"total_primary_targets\": {},\n  \"aa_control_cell\": \"m20_w5\",\n  \"aa_control_rows\": {},\n  \"aa_mismatches\": {},\n  \"elapsed_ms\": {}\n}}\n",
        curve.p, curve.a, curve.b, curve.r, gx, gy, total_targets, aa_replicate.len(), aa_mismatches, elapsed_ms
    );
    fs::write(&meta_path, meta).expect("write run_meta.json");
    eprintln!(
        "Done in {} ms: {} primary targets, A/A mismatches = {}",
        elapsed_ms, total_targets, aa_mismatches
    );
    assert_eq!(aa_mismatches, 0, "A/A replicate mismatch");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_binom_and_unrank() {
        assert_eq!(binom(16, 4), 1820);
        assert_eq!(binom(16, 5), 4368);
        assert_eq!(binom(16, 6), 8008);
        assert_eq!(binom(20, 4), 4845);
        assert_eq!(binom(20, 5), 15504);
        assert_eq!(binom(20, 6), 38760);
        assert_eq!(binom(24, 4), 10626);
        assert_eq!(binom(24, 5), 42504);
        assert_eq!(binom(24, 6), 134596);
        let mut seen = HashSet::new();
        for rank in 0..binom(6, 3) {
            let mask = unrank_comb(6, 3, rank);
            assert_eq!(mask.count_ones(), 3);
            assert!(mask < (1 << 6));
            assert!(seen.insert(mask));
        }
        assert_eq!(seen.len(), 20);
    }

    #[test]
    fn test_curve_prime_order() {
        let c = select_curve();
        assert!(c.p >= (1u64 << 25));
        assert!(is_prime_u64(c.p));
        assert!(c.r > (1u64 << 25));
        assert!(is_prime_u64(c.r));
        assert!(c.is_on_curve(c.g));
        let mut st = FpStats::default();
        assert_eq!(c.mul_scalar(c.g, c.r, &mut st), Point::Inf);
        assert_ne!(c.mul_scalar(c.g, c.r - 1, &mut st), Point::Inf);
    }

    #[test]
    fn test_all_three_solvers_small() {
        let c = select_curve();
        let mut st = FpStats::default();
        let k = unrank_comb(16, 4, 123);
        let q = c.mul_scalar(c.g, k, &mut st);
        let o1 = solve_lhw_polymem_rho(&c, q, 16, 4, k, 42);
        let o2 = solve_lhw_mitm_reference(&c, q, 16, 4, k, 43);
        let o3 = solve_cyclefree_pollard_rho(&c, q, 16, k, 44);
        assert!(o1.exact_match && o1.group_verified && o1.peak_dynamic_entries < 10);
        assert!(o2.exact_match && o2.group_verified);
        assert!(o3.exact_match && o3.group_verified);
    }
}
