#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let thresh = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= thresh {
                return r % bound;
            }
        }
    }
}

#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Counted prime-field and elliptic-curve operation metrics.
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
    pub group_ops: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc: u64 = 1 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    if a == 0 || p <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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
        t += p as i128;
    }
    Some(t as u64)
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x
}

/// Short Weierstrass curve `y^2 = x^3 + a*x + b (mod p)` of prime order `n`.
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    /// Canonical representative of `{P, -P}` with `y <= p / 2`.
    #[inline]
    pub fn canon(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Aff(x, y) => {
                if y <= self.p / 2 {
                    (Point::Aff(x, y), false)
                } else {
                    (Point::Aff(x, self.p - y), true)
                }
            }
        }
    }

    #[inline]
    pub fn add_counted(&self, p1: Point, p2: Point, ctr: &mut OpCounter) -> Point {
        ctr.group_ops += 1;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let denom = add_mod(y1, y1, self.p);
                    let Some(inv) = inv_mod(denom, self.p) else {
                        return Point::Inf;
                    };
                    ctr.finv += 1;
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(add_mod(x1_sq, x1_sq, self.p), add_mod(x1_sq, self.a, self.p), self.p);
                    let lam = mul_mod(num, inv, self.p);
                    let lam_sq = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam_sq, x1, self.p), x1, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ctr.fmul += 4;
                    Point::Aff(x3, y3)
                } else {
                    let dx = sub_mod(x2, x1, self.p);
                    let Some(inv) = inv_mod(dx, self.p) else {
                        return Point::Inf;
                    };
                    ctr.finv += 1;
                    let dy = sub_mod(y2, y1, self.p);
                    let lam = mul_mod(dy, inv, self.p);
                    let lam_sq = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam_sq, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ctr.fmul += 3;
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul_counted(&self, mut k: u64, mut base: Point, ctr: &mut OpCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, ctr);
            }
        }
        acc
    }

    pub fn mul(&self, k: u64, base: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.mul_counted(k, base, &mut dummy)
    }

    /// Multiply by signed `i128` scalar modulo `self.n`.
    pub fn mul_signed(&self, k: i128, base: Point) -> Point {
        let n = self.n as i128;
        let km = ((k % n) + n) % n;
        self.mul(km as u64, base)
    }
}

/// Tonelli-Shanks square root mod odd prime `p`.
pub fn sqrt_mod_prime(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

fn find_point_on_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Point> {
    for _ in 0..256 {
        let x = rng.gen_range(p);
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        if let Some(y) = sqrt_mod_prime(rhs, p) {
            if y != 0 {
                return Some(Point::Aff(x, y));
            }
        }
    }
    None
}

/// Exact group order `#E(F_p)` via direct Legendre sum for `p <= 20000`,
/// or Hasse-BSGS order computation for larger primes (`p <= 2^24`).
fn count_curve_order(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let pt = find_point_on_curve(p, a, b, rng)?;
    if p <= 20_000 {
        let mut total: i64 = (p as i64) + 1;
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
            total += legendre_symbol(rhs, p) as i64;
        }
        return Some((total as u64, pt));
    }

    // Hasse-BSGS in `[p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]`.
    let tmp_curve = Curve { bits: 0, p, a, b, n: p, g: pt };
    let two_sqrt = 2 * isqrt_u64(p) + 4;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = isqrt_u64(width) + 2;

    // Baby steps: j*pt -> j for j = 0..m
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m + 2) as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = tmp_curve.add(cur, pt);
    }
    let m_pt = cur; // [m]pt
    let neg_m_pt = tmp_curve.neg(m_pt);

    let mut cur_giant = tmp_curve.mul(lo, pt);
    let mut candidates: Vec<u64> = Vec::new();
    let max_i = width / m + 2;
    for i in 0..=max_i {
        // Check if cur_giant == -j*pt => (lo + i*m + j)*pt == Inf
        let neg_g = tmp_curve.neg(cur_giant);
        if let Some(&j) = baby.get(&neg_g) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi {
                candidates.push(cand);
            }
        }
        // Also check cur_giant == +j*pt => (lo + i*m - j)*pt == Inf
        if let Some(&j) = baby.get(&cur_giant) {
            if lo + i * m >= j {
                let cand = lo + i * m - j;
                if cand >= lo && cand <= hi {
                    candidates.push(cand);
                }
            }
        }
        cur_giant = tmp_curve.add(cur_giant, m_pt);
        let _ = neg_m_pt;
    }
    candidates.sort_unstable();
    candidates.dedup();

    // Filter candidates by verifying `[cand]P == Inf` on 4 independent random points.
    let mut check_pts = vec![pt];
    for _ in 0..4 {
        if let Some(q) = find_point_on_curve(p, a, b, rng) {
            check_pts.push(q);
        }
    }
    let mut surviving: Vec<u64> = candidates
        .into_iter()
        .filter(|&cand| {
            is_prime_u64(cand)
                && check_pts.iter().all(|&q| tmp_curve.mul(cand, q) == Point::Inf)
        })
        .collect();
    if surviving.len() == 1 {
        let order = surviving.pop().unwrap();
        // Verify generator has exact prime order `order`.
        if tmp_curve.mul(order, pt) == Point::Inf && pt != Point::Inf {
            return Some((order, pt));
        }
    }
    None
}

/// Sample a prime-order non-anomalous ordinary curve `E(F_p)` of exact prime bit-length `bits`.
pub fn sample_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    loop {
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        if p > hi {
            p -= 2;
        }
        if !is_prime_u64(p) || p <= 17 {
            continue;
        }
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Non-singular: 4*a^3 + 27*b^2 != 0 (mod p); also j != 0, 1728 since a,b != 0.
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if let Some((n, g)) = count_curve_order(p, a, b, rng) {
                if n != p && is_prime_u64(n) && n > 64 {
                    let c = Curve { bits, p, a, b, n, g };
                    if c.is_on_curve(g) && c.mul(n, g) == Point::Inf {
                        return c;
                    }
                }
            }
        }
    }
}

/// Build `r` stratified coprime jumps with exact mean `~ target_mean`.
pub fn make_jumps(target_mean: u64, r: usize, even: bool, seed: u64) -> Vec<u64> {
    let mut rng = SplitMix64::new(seed ^ target_mean.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let m = target_mean.max(if even { 4 } else { 2 });
    let mut jumps = Vec::with_capacity(r);
    for i in 0..r {
        let lo = ((2 * m * (i as u64)) / (r as u64) + 1).max(1);
        let hi = ((2 * m * ((i + 1) as u64)) / (r as u64)).max(lo);
        let mut v = lo + rng.gen_range(hi - lo + 1);
        if even {
            v = ((v / 2) * 2).max(2);
        }
        jumps.push(v);
    }
    if !even {
        let mut g = jumps[0];
        for &v in &jumps[1..] {
            g = gcd_u64(g, v);
        }
        if g > 1 {
            jumps[0] = if jumps[0] > 1 { jumps[0] - 1 } else { 1 };
        }
    }
    jumps
}

/// Build `r` strictly distinct jumps in `[1, max(2*r+1, 2*target_mean)]` (for negation walk).
pub fn make_distinct_jumps(target_mean: u64, r: usize, seed: u64) -> Vec<u64> {
    let mut rng = SplitMix64::new(seed ^ target_mean.wrapping_mul(0xBF58_476D_1CE4_E5B9));
    let upper = (2 * target_mean).max((2 * r + 4) as u64);
    let mut used = std::collections::HashSet::with_capacity(r * 2);
    let mut jumps = Vec::with_capacity(r);
    for i in 0..r {
        let lo = ((upper * (i as u64)) / (r as u64) + 1).max(1);
        let hi = ((upper * ((i + 1) as u64)) / (r as u64)).max(lo);
        let mut v = lo + rng.gen_range(hi - lo + 1);
        while used.contains(&v) {
            v += 1;
            if v > upper + (r as u64) {
                v = 1;
            }
        }
        used.insert(v);
        jumps.push(v);
    }
    let mut g = jumps[0];
    for &v in &jumps[1..] {
        g = gcd_u64(g, v);
    }
    if g > 1 && !used.contains(&1) {
        jumps[0] = 1;
    }
    jumps
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PartitionMode {
    HashOfX,
    CoordinateStructured,
}

#[inline]
fn select_jump_index(pt: Point, r: usize, mode: PartitionMode, p: u64, salt: u64) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Aff(x, y) => match mode {
            PartitionMode::HashOfX => (mix64(x ^ salt) as usize) % r,
            PartitionMode::CoordinateStructured => {
                // Algebraic coordinate partition: (x mod (r/2)) modulated by Legendre (x/p) and y-parity!
                let half = (r / 2).max(1);
                let base = (x as usize) % half;
                let leg = legendre_symbol(x, p);
                let leg_shift = if leg >= 0 { 0 } else { half };
                let y_bit = (y & 1) as usize;
                ((base ^ y_bit) + leg_shift) % r
            }
        },
    }
}

#[inline]
fn dp_mask_for_width(w: u64, denom: u64) -> u64 {
    let sw = isqrt_u64(w).max(2);
    let target_l = (sw / denom).max(1);
    let mut bits = 0u32;
    while (1u64 << (bits + 1)) <= target_l && bits < 10 {
        bits += 1;
    }
    (1u64 << bits) - 1
}

#[inline]
fn is_dp_x(x: u64, mask: u64, salt: u64) -> bool {
    (mix64(x ^ salt ^ 0xA5A5_5A5A_1234_5678) & mask) == 0
}

#[inline]
fn mod_n_signed(val: i128, n: u64) -> u64 {
    let nn = n as i128;
    (((val % nn) + nn) % nn) as u64
}

/// Complete solve record for any kangaroo or Pollard-rho run.
#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub k_true: u64,
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub wall_steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub dp_peak_entries: usize,
    pub peak_bytes: usize,
    pub cycle_escapes: u64,
    pub bucket_chi2: f64,
    pub wall_ms: f64,
}

fn bucket_chi2(counts: &[u64]) -> f64 {
    let total: u64 = counts.iter().sum();
    if total == 0 || counts.is_empty() {
        return 0.0;
    }
    let exp = (total as f64) / (counts.len() as f64);
    counts
        .iter()
        .map(|&c| {
            let d = (c as f64) - exp;
            (d * d) / exp
        })
        .sum()
}

/// Configuration for classical 2-kangaroo solver.
#[derive(Clone, Copy, Debug)]
pub struct Kang2Cfg {
    pub a: u64,
    pub w: u64,
    pub c_ratio: f64,
    pub mode: PartitionMode,
    pub narrow_mode: bool,
    pub seed: u64,
}

/// 1. Classical 2-Kangaroo (1 Tame + 1 Wild) with configurable normalized step `c = m / sqrt(W)`
///    and partition mode (`HashOfX` or `CoordinateStructured`), with self-cycle detection.
pub fn solve_kang_2(curve: &Curve, q: Point, k_true: u64, cfg: Kang2Cfg) -> SolveOutcome {
    let t0 = Instant::now();
    let sw = (cfg.w as f64).sqrt().max(2.0);
    let r = 32usize;
    let m = (cfg.c_ratio * sw).round().max(2.0) as u64;
    let dp_mask = dp_mask_for_width(cfg.w, if cfg.narrow_mode { 12 } else { 48 });
    let max_ops = ((80.0 * sw) as u64).max(4000);

    let mut ctr = OpCounter::default();
    let mut wall_steps: u64 = 0;
    let mut dp_peak: usize = 0;
    let mut escapes: u64 = 0;
    let mut buckets = vec![0u64; r];

    for attempt in 0u64..8 {
        let salt = mix64(cfg.seed ^ attempt.wrapping_mul(0x517C_C1B7_2722_0A95));
        let jumps = make_jumps(m, r, false, salt);
        let jump_pts: Vec<Point> = jumps.iter().map(|&s| curve.mul(s, curve.g)).collect();

        let t_start_d = cfg.a + cfg.w / 2 + attempt;
        let mut t_pt = curve.mul(t_start_d % curve.n, curve.g);
        let mut t_dist: i128 = t_start_d as i128;

        let mut w_pt = q;
        let mut w_dist: i128 = 0;

        // Classical 2-kangaroo DP tables keyed by exact group element Point (NO negation map!)
        let mut t_dps: HashMap<Point, i128> = HashMap::with_capacity(64);
        let mut w_dps: HashMap<Point, i128> = HashMap::with_capacity(64);

        let mut ops_this = 0u64;
        while ops_this < max_ops {
            wall_steps += 1;

            // Tame step
            let t_idx = select_jump_index(t_pt, r, cfg.mode, curve.p, salt);
            buckets[t_idx] += 1;
            t_pt = curve.add_counted(t_pt, jump_pts[t_idx], &mut ctr);
            t_dist += jumps[t_idx] as i128;
            ops_this += 1;

            if let Point::Aff(tx, _) = t_pt {
                if is_dp_x(tx, dp_mask, salt) {
                    if let Some(&wd) = w_dps.get(&t_pt) {
                        let k_cand = mod_n_signed(t_dist - wd, curve.n);
                        if curve.mul(k_cand, curve.g) == q {
                            dp_peak = dp_peak.max(t_dps.len() + w_dps.len());
                            return SolveOutcome {
                                k_true,
                                k_rec: k_cand,
                                verified: true,
                                group_ops: ctr.group_ops,
                                wall_steps,
                                fmul: ctr.fmul,
                                finv: ctr.finv,
                                ops30: ctr.ops30(),
                                dp_peak_entries: dp_peak,
                                peak_bytes: dp_peak * 32 + r * 24,
                                cycle_escapes: escapes,
                                bucket_chi2: bucket_chi2(&buckets),
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            };
                        }
                    }
                    if let std::collections::hash_map::Entry::Vacant(e) = t_dps.entry(t_pt) {
                        e.insert(t_dist);
                    } else {
                        escapes += 1;
                        // Local +1 step escape preserves linear kangaroo trajectory (no random birthday teleport!)
                        t_pt = curve.add_counted(t_pt, curve.g, &mut ctr);
                        t_dist += 1;
                    }
                }
            }

            // Wild step
            let w_idx = select_jump_index(w_pt, r, cfg.mode, curve.p, salt);
            buckets[w_idx] += 1;
            w_pt = curve.add_counted(w_pt, jump_pts[w_idx], &mut ctr);
            w_dist += jumps[w_idx] as i128;
            ops_this += 1;

            if let Point::Aff(wx, _) = w_pt {
                if is_dp_x(wx, dp_mask, salt) {
                    if let Some(&td) = t_dps.get(&w_pt) {
                        let k_cand = mod_n_signed(td - w_dist, curve.n);
                        if curve.mul(k_cand, curve.g) == q {
                            dp_peak = dp_peak.max(t_dps.len() + w_dps.len());
                            return SolveOutcome {
                                k_true,
                                k_rec: k_cand,
                                verified: true,
                                group_ops: ctr.group_ops,
                                wall_steps,
                                fmul: ctr.fmul,
                                finv: ctr.finv,
                                ops30: ctr.ops30(),
                                dp_peak_entries: dp_peak,
                                peak_bytes: dp_peak * 32 + r * 24,
                                cycle_escapes: escapes,
                                bucket_chi2: bucket_chi2(&buckets),
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            };
                        }
                    }
                    if let std::collections::hash_map::Entry::Vacant(e) = w_dps.entry(w_pt) {
                        e.insert(w_dist);
                    } else {
                        escapes += 1;
                        // Local +1 step escape preserves linear kangaroo trajectory
                        w_pt = curve.add_counted(w_pt, curve.g, &mut ctr);
                        w_dist += 1;
                    }
                }
            }

            dp_peak = dp_peak.max(t_dps.len() + w_dps.len());
        }
    }

    SolveOutcome {
        k_true,
        k_rec: 0,
        verified: false,
        group_ops: ctr.group_ops,
        wall_steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        dp_peak_entries: dp_peak,
        peak_bytes: dp_peak * 32 + r * 24,
        cycle_escapes: escapes,
        bucket_chi2: bucket_chi2(&buckets),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// 2. 4-Kangaroo Galbraith-Pollard-Ruprai / Gaudry-Schost (2 Tame + 2 Wild, even parity jumps).
///    Centered interval `[-W/2, W/2]`: T0 at `0` (even), T1 at `1` (odd),
///    W0 at `+Q'`, W1 at `-Q' + G`, even jumps with per-coset mean `0.375 * sqrt(W)`
///    (raw even jump mean `0.75 * sqrt(W)`), theoretical constant `~ 1.71 * sqrt(W)`.
pub fn solve_kang_4_gs(
    curve: &Curve,
    q: Point,
    k_true: u64,
    a: u64,
    w: u64,
    narrow_mode: bool,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let sw = (w as f64).sqrt().max(2.0);
    let r = 32usize;
    let m_even = (0.75 * sw).round().max(4.0) as u64;
    let dp_mask = dp_mask_for_width(w, if narrow_mode { 16 } else { 64 });
    let max_ops = ((80.0 * sw) as u64).max(4000);

    let mid = a + w / 2;
    let mid_g = curve.mul(mid % curve.n, curve.g);
    let q_shift = curve.add(q, curve.neg(mid_g)); // Q' = [k']G, k' = k - mid in [-W/2, W/2]
    let inv2 = inv_mod(2, curve.n).unwrap();

    let mut ctr = OpCounter::default();
    let mut wall_steps: u64 = 0;
    let mut dp_peak: usize = 0;
    let mut buckets = vec![0u64; r];

    for attempt in 0u64..8 {
        let salt = mix64(seed ^ 0x4444_4444 ^ attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let jumps = make_jumps(m_even, r, true, salt);
        let jump_pts: Vec<Point> = jumps.iter().map(|&s| curve.mul(s, curve.g)).collect();

        // Each kangaroo: (point, kind_is_wild, sign_of_kprime (+1/-1/0), offset_d)
        // Invariant: point == [sign * k' + offset_d]G
        let shift_even = (attempt * 2) as i128;
        let mut kangs: [(Point, bool, i8, i128); 4] = [
            (curve.mul_signed(shift_even, curve.g), false, 0, shift_even),
            (curve.mul_signed(1 + shift_even, curve.g), false, 0, 1 + shift_even),
            (q_shift, true, 1, 0),
            (curve.add(curve.neg(q_shift), curve.g), true, -1, 1),
        ];

        // DP table keyed by exact group element Point (NO equivalence-class negation quotient!)
        let mut dps: HashMap<Point, (bool, i8, i128)> = HashMap::with_capacity(64);
        let mut ops_this = 0u64;

        while ops_this < max_ops {
            wall_steps += 1;
            for kg in &mut kangs {
                let idx = select_jump_index(kg.0, r, PartitionMode::HashOfX, curve.p, salt);
                buckets[idx] += 1;
                kg.0 = curve.add_counted(kg.0, jump_pts[idx], &mut ctr);
                kg.3 += jumps[idx] as i128;
                ops_this += 1;

                if let Point::Aff(kx, _) = kg.0 {
                    if is_dp_x(kx, dp_mask, salt) {
                        if let Some(&(o_wild, o_sign, o_off)) = dps.get(&kg.0) {
                            let lhs_coeff = (kg.2 as i128) - (o_sign as i128);
                            let rhs_val = o_off - kg.3;
                            let kprime_opt = match lhs_coeff {
                                1 => Some(mod_n_signed(rhs_val, curve.n)),
                                -1 => Some(mod_n_signed(-rhs_val, curve.n)),
                                2 => Some(mul_mod(mod_n_signed(rhs_val, curve.n), inv2, curve.n)),
                                -2 => Some(mul_mod(mod_n_signed(-rhs_val, curve.n), inv2, curve.n)),
                                _ => None,
                            };
                            if let Some(kp) = kprime_opt {
                                let k_cand = add_mod(mid % curve.n, kp, curve.n);
                                if curve.mul(k_cand, curve.g) == q {
                                    dp_peak = dp_peak.max(dps.len());
                                    return SolveOutcome {
                                        k_true,
                                        k_rec: k_cand,
                                        verified: true,
                                        group_ops: ctr.group_ops,
                                        wall_steps,
                                        fmul: ctr.fmul,
                                        finv: ctr.finv,
                                        ops30: ctr.ops30(),
                                        dp_peak_entries: dp_peak,
                                        peak_bytes: dp_peak * 40 + r * 24,
                                        cycle_escapes: attempt,
                                        bucket_chi2: bucket_chi2(&buckets),
                                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                    };
                                }
                            }
                            let _ = o_wild;
                        } else {
                            dps.insert(kg.0, (kg.1, kg.2, kg.3));
                        }
                    }
                }
            }
            dp_peak = dp_peak.max(dps.len());
        }
    }

    SolveOutcome {
        k_true,
        k_rec: 0,
        verified: false,
        group_ops: ctr.group_ops,
        wall_steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        dp_peak_entries: dp_peak,
        peak_bytes: dp_peak * 40 + r * 24,
        cycle_escapes: 8,
        bucket_chi2: bucket_chi2(&buckets),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// 3. Galbraith-Ruprai Negation-Map Equivalence-Class Kangaroo (`P ~ -P`, canonical `y <= p/2`,
///    deterministic 2-cycle breaking, DP-walk in Tame `[0, W/2]` & Wild `k' + [-W/4, W/4]`).
pub fn solve_kang_neg_gr(
    curve: &Curve,
    q: Point,
    k_true: u64,
    a: u64,
    w: u64,
    narrow_mode: bool,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let sw = (w as f64).sqrt().max(2.0);
    let r = if w < 256 { 16usize } else { 64usize };
    // Large distinct jumps (~ sqrt(W)) avoid small 4-cycles in negation walk.
    let step_m = (sw.round() as u64).max(4);
    // DP rate ~ 1/8 (smaller for tiny narrow intervals) so DP trails stay short & merge cleanly.
    let dp_mask = if sw < 24.0 {
        1u64
    } else if sw < 64.0 || narrow_mode {
        3u64
    } else {
        7u64
    };
    let max_trail = 6 * (dp_mask + 1);
    let max_ops = ((60.0 * sw) as u64).max(4000);

    let mid = a + w / 2;
    let mid_g = curve.mul(mid % curve.n, curve.g);
    let q_shift = curve.add(q, curve.neg(mid_g));
    let inv2 = inv_mod(2, curve.n).unwrap();

    let half_w = (w / 2).max(2) as i128;
    let quarter_w = (w / 4).max(1) as i128;

    let mut ctr = OpCounter::default();
    let mut wall_steps: u64 = 0;
    let mut dp_peak: usize = 0;
    let mut total_escapes: u64 = 0;
    let mut buckets = vec![0u64; r];

    for attempt in 0u64..8 {
        let salt = mix64(seed ^ 0x7777_7777 ^ attempt.wrapping_mul(0xBF58_476D_1CE4_E5B9));
        let jumps = make_distinct_jumps(step_m, r, salt);
        let jump_pts: Vec<Point> = jumps.iter().map(|&s| curve.mul(s, curve.g)).collect();

        // Precompute small O(1) restart pool (32 tame offsets in [0, W/2] and 32 wild offsets in [-W/4, W/4])
        // plus small stride shifts so every restart uses <= 1 EC op and stays strictly O(1) RAM.
        let mut rng = SplitMix64::new(salt ^ 0x1357_2468);
        let pool_n = 32usize;
        let t_pool_off: Vec<i128> = (0..pool_n)
            .map(|_| rng.gen_range((half_w as u64) + 1) as i128)
            .collect();
        let t_pool_pts: Vec<Point> = t_pool_off
            .iter()
            .map(|&d| curve.mul_signed(d, curve.g))
            .collect();
        let w_pool_off: Vec<i128> = (0..pool_n)
            .map(|_| (rng.gen_range((2 * quarter_w as u64) + 1) as i128) - quarter_w)
            .collect();
        let w_pool_pts: Vec<Point> = w_pool_off
            .iter()
            .map(|&d| curve.mul_signed(d, curve.g))
            .collect();

        let mut t_cursor = 0usize;
        let mut w_cursor = 0usize;
        let mut t_epoch: i128 = 0;
        let mut w_epoch: i128 = 0;
        let stride_g = curve.mul(1, curve.g);
        let mut t_epoch_pt = Point::Inf;
        let mut w_epoch_pt = q_shift;

        // Helper to pick fresh canonical tame start: [t_off]G (0 or 1 EC add)
        let mut spawn_tame = |ctr: &mut OpCounter| -> (Point, i128) {
            let idx = t_cursor % pool_n;
            t_cursor += 1;
            if t_cursor.is_multiple_of(pool_n) {
                t_epoch += 1;
                t_epoch_pt = curve.add_counted(t_epoch_pt, stride_g, ctr);
            }
            let raw_d = t_pool_off[idx] + t_epoch;
            let raw_pt = if t_epoch == 0 {
                t_pool_pts[idx]
            } else {
                curve.add_counted(t_pool_pts[idx], t_epoch_pt, ctr)
            };
            let (cpt, flipped) = curve.canon(raw_pt);
            (cpt, if flipped { -raw_d } else { raw_d })
        };

        // Helper to pick fresh canonical wild start: Q' + [w_off]G (1 EC add)
        let mut spawn_wild = |ctr: &mut OpCounter| -> (Point, i8, i128) {
            let idx = w_cursor % pool_n;
            w_cursor += 1;
            if w_cursor.is_multiple_of(pool_n) {
                w_epoch += 1;
                w_epoch_pt = curve.add_counted(w_epoch_pt, stride_g, ctr);
            }
            let raw_off = w_pool_off[idx] + w_epoch;
            let raw_pt = curve.add_counted(w_epoch_pt, w_pool_pts[idx], ctr);
            let (cpt, flipped) = curve.canon(raw_pt);
            if flipped {
                (cpt, -1i8, -raw_off)
            } else {
                (cpt, 1i8, raw_off)
            }
        };

        // Initial spawn without charging pool setup
        let (mut t_pt, mut t_off) = {
            let mut dummy = OpCounter::default();
            spawn_tame(&mut dummy)
        };
        let (mut w_pt, mut w_sign, mut w_off) = {
            let mut dummy = OpCounter::default();
            spawn_wild(&mut dummy)
        };
        let mut t_age = 0u64;
        let mut w_age = 0u64;

        // DP table: x -> (is_wild, sign_of_kp, off)
        // Because ALL stored points are canonical (y <= p/2), matching `x` guarantees exact point equality!
        let mut dps: HashMap<u64, (bool, i8, i128)> = HashMap::with_capacity(64);
        let mut ops_this = 0u64;

        while ops_this < max_ops {
            wall_steps += 1;

            // Tame step on canonical equivalence class with deterministic 2-cycle escape
            let t_idx = select_jump_index(t_pt, r, PartitionMode::HashOfX, curve.p, salt);
            buckets[t_idx] += 1;
            let raw_t = curve.add_counted(t_pt, jump_pts[t_idx], &mut ctr);
            let (mut next_t, flipped_t) = curve.canon(raw_t);
            let mut next_t_off = if flipped_t {
                -(t_off + jumps[t_idx] as i128)
            } else {
                t_off + jumps[t_idx] as i128
            };
            ops_this += 1;
            if flipped_t
                && select_jump_index(next_t, r, PartitionMode::HashOfX, curve.p, salt) == t_idx
            {
                let esc = (t_idx + 1) % r;
                let raw_t2 = curve.add_counted(t_pt, jump_pts[esc], &mut ctr);
                let (c2, f2) = curve.canon(raw_t2);
                next_t = c2;
                next_t_off = if f2 {
                    -(t_off + jumps[esc] as i128)
                } else {
                    t_off + jumps[esc] as i128
                };
                ops_this += 1;
                total_escapes += 1;
            }
            t_pt = next_t;
            t_off = next_t_off;
            t_age += 1;

            if let Point::Aff(tx, _) = t_pt {
                if is_dp_x(tx, dp_mask, salt) {
                    if let Some(&(o_wild, o_sign, o_off)) = dps.get(&tx) {
                        if o_wild {
                            // o_sign * k' + o_off == t_off (mod n)
                            let kp = if o_sign == 1 {
                                mod_n_signed(t_off - o_off, curve.n)
                            } else {
                                mod_n_signed(o_off - t_off, curve.n)
                            };
                            let k_cand = add_mod(mid % curve.n, kp, curve.n);
                            if curve.mul(k_cand, curve.g) == q {
                                dp_peak = dp_peak.max(dps.len());
                                return SolveOutcome {
                                    k_true,
                                    k_rec: k_cand,
                                    verified: true,
                                    group_ops: ctr.group_ops,
                                    wall_steps,
                                    fmul: ctr.fmul,
                                    finv: ctr.finv,
                                    ops30: ctr.ops30(),
                                    dp_peak_entries: dp_peak,
                                    peak_bytes: dp_peak * 32 + r * 24 + pool_n * 24,
                                    cycle_escapes: total_escapes,
                                    bucket_chi2: bucket_chi2(&buckets),
                                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                };
                            }
                        }
                    } else {
                        dps.insert(tx, (false, 0, t_off));
                    }
                    let (nt, no) = spawn_tame(&mut ctr);
                    t_pt = nt;
                    t_off = no;
                    t_age = 0;
                } else if t_age >= max_trail {
                    let (nt, no) = spawn_tame(&mut ctr);
                    t_pt = nt;
                    t_off = no;
                    t_age = 0;
                    total_escapes += 1;
                }
            } else {
                let (nt, no) = spawn_tame(&mut ctr);
                t_pt = nt;
                t_off = no;
                t_age = 0;
            }

            // Wild step on canonical equivalence class with deterministic 2-cycle escape
            let w_idx = select_jump_index(w_pt, r, PartitionMode::HashOfX, curve.p, salt);
            buckets[w_idx] += 1;
            let raw_w = curve.add_counted(w_pt, jump_pts[w_idx], &mut ctr);
            let (mut next_w, flipped_w) = curve.canon(raw_w);
            let mut next_w_sign = if flipped_w { -w_sign } else { w_sign };
            let mut next_w_off = if flipped_w {
                -(w_off + jumps[w_idx] as i128)
            } else {
                w_off + jumps[w_idx] as i128
            };
            ops_this += 1;
            if flipped_w
                && select_jump_index(next_w, r, PartitionMode::HashOfX, curve.p, salt) == w_idx
            {
                let esc = (w_idx + 1) % r;
                let raw_w2 = curve.add_counted(w_pt, jump_pts[esc], &mut ctr);
                let (c2, f2) = curve.canon(raw_w2);
                next_w = c2;
                next_w_sign = if f2 { -w_sign } else { w_sign };
                next_w_off = if f2 {
                    -(w_off + jumps[esc] as i128)
                } else {
                    w_off + jumps[esc] as i128
                };
                ops_this += 1;
                total_escapes += 1;
            }
            w_pt = next_w;
            w_sign = next_w_sign;
            w_off = next_w_off;
            w_age += 1;

            if let Point::Aff(wx, _) = w_pt {
                if is_dp_x(wx, dp_mask, salt) {
                    if let Some(&(o_wild, o_sign, o_off)) = dps.get(&wx) {
                        let kp_opt = if !o_wild {
                            // w_sign * k' + w_off == o_off (mod n)
                            Some(if w_sign == 1 {
                                mod_n_signed(o_off - w_off, curve.n)
                            } else {
                                mod_n_signed(w_off - o_off, curve.n)
                            })
                        } else if w_sign != o_sign {
                            // (w_sign - o_sign) * k' == o_off - w_off (mod n), diff is +/-2
                            let diff = (w_sign as i128) - (o_sign as i128);
                            let rhs = if diff > 0 { o_off - w_off } else { w_off - o_off };
                            Some(mul_mod(mod_n_signed(rhs, curve.n), inv2, curve.n))
                        } else {
                            None
                        };
                        if let Some(kp) = kp_opt {
                            let k_cand = add_mod(mid % curve.n, kp, curve.n);
                            if curve.mul(k_cand, curve.g) == q {
                                dp_peak = dp_peak.max(dps.len());
                                return SolveOutcome {
                                    k_true,
                                    k_rec: k_cand,
                                    verified: true,
                                    group_ops: ctr.group_ops,
                                    wall_steps,
                                    fmul: ctr.fmul,
                                    finv: ctr.finv,
                                    ops30: ctr.ops30(),
                                    dp_peak_entries: dp_peak,
                                    peak_bytes: dp_peak * 32 + r * 24 + pool_n * 24,
                                    cycle_escapes: total_escapes,
                                    bucket_chi2: bucket_chi2(&buckets),
                                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                };
                            }
                        }
                    } else {
                        dps.insert(wx, (true, w_sign, w_off));
                    }
                    let (nw, ns, no) = spawn_wild(&mut ctr);
                    w_pt = nw;
                    w_sign = ns;
                    w_off = no;
                    w_age = 0;
                } else if w_age >= max_trail {
                    let (nw, ns, no) = spawn_wild(&mut ctr);
                    w_pt = nw;
                    w_sign = ns;
                    w_off = no;
                    w_age = 0;
                    total_escapes += 1;
                }
            } else {
                let (nw, ns, no) = spawn_wild(&mut ctr);
                w_pt = nw;
                w_sign = ns;
                w_off = no;
                w_age = 0;
            }

            dp_peak = dp_peak.max(dps.len());
        }
    }

    SolveOutcome {
        k_true,
        k_rec: 0,
        verified: false,
        group_ops: ctr.group_ops,
        wall_steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        dp_peak_entries: dp_peak,
        peak_bytes: dp_peak * 32 + r * 24,
        cycle_escapes: total_escapes,
        bucket_chi2: bucket_chi2(&buckets),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// 4. Multi-Kangaroo Parallel Swarm (`M in {2, 4, 8}`, `M/2` tame + `M/2` wild, van Oorschot-Wiener
///    scaling `m = 0.25 * M * sqrt(W)`): demonstrates `~M`-fold wall-step drop with invariant
///    `Theta(sqrt(W))` total group operations!
pub fn solve_kang_swarm(
    curve: &Curve,
    q: Point,
    k_true: u64,
    a: u64,
    w: u64,
    m_swarm: usize,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let sw = (w as f64).sqrt().max(2.0);
    let r = 32usize;
    let half_m = (m_swarm / 2).max(1);
    let mean_step = (0.25 * (m_swarm as f64) * sw).round().max(2.0) as u64;
    let dp_mask = dp_mask_for_width(w, (16 * m_swarm as u64).max(32));
    let max_ops = ((80.0 * sw) as u64).max(4000);

    let mut ctr = OpCounter::default();
    let mut wall_steps: u64 = 0;
    let mut dp_peak: usize = 0;
    let mut escapes: u64 = 0;
    let mut buckets = vec![0u64; r];

    for attempt in 0u64..8 {
        let salt = mix64(seed ^ (m_swarm as u64 * 0x1234_5678) ^ attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let jumps = make_jumps(mean_step, r, false, salt);
        let jump_pts: Vec<Point> = jumps.iter().map(|&s| curve.mul(s, curve.g)).collect();

        // Van Oorschot-Wiener spacing: tame start at a + W/2 + j*step_off, wild start at Q + j*step_off
        let sep = (sw / (m_swarm as f64)).round().max(1.0) as u64;
        let mut tames: Vec<(Point, i128)> = (0..half_m)
            .map(|j| {
                let d = a + w / 2 + (j as u64) * sep + attempt;
                (curve.mul(d % curve.n, curve.g), d as i128)
            })
            .collect();
        let mut wilds: Vec<(Point, i128)> = (0..half_m)
            .map(|j| {
                let d = (j as u64) * sep;
                (curve.add(q, curve.mul(d % curve.n, curve.g)), d as i128)
            })
            .collect();

        let mut t_dps: HashMap<Point, i128> = HashMap::with_capacity(64);
        let mut w_dps: HashMap<Point, i128> = HashMap::with_capacity(64);
        let mut ops_this = 0u64;

        while ops_this < max_ops {
            wall_steps += 1;
            for t in &mut tames {
                let idx = select_jump_index(t.0, r, PartitionMode::HashOfX, curve.p, salt);
                buckets[idx] += 1;
                t.0 = curve.add_counted(t.0, jump_pts[idx], &mut ctr);
                t.1 += jumps[idx] as i128;
                ops_this += 1;
                if let Point::Aff(tx, _) = t.0 {
                    if is_dp_x(tx, dp_mask, salt) {
                        if let Some(&wd) = w_dps.get(&t.0) {
                            let k_cand = mod_n_signed(t.1 - wd, curve.n);
                            if curve.mul(k_cand, curve.g) == q {
                                dp_peak = dp_peak.max(t_dps.len() + w_dps.len());
                                return SolveOutcome {
                                    k_true,
                                    k_rec: k_cand,
                                    verified: true,
                                    group_ops: ctr.group_ops,
                                    wall_steps,
                                    fmul: ctr.fmul,
                                    finv: ctr.finv,
                                    ops30: ctr.ops30(),
                                    dp_peak_entries: dp_peak,
                                    peak_bytes: dp_peak * 32 + r * 24,
                                    cycle_escapes: escapes,
                                    bucket_chi2: bucket_chi2(&buckets),
                                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                };
                            }
                        }
                        if let std::collections::hash_map::Entry::Vacant(e) = t_dps.entry(t.0) {
                            e.insert(t.1);
                        } else {
                            escapes += 1;
                            let nd = a + (mix64(salt ^ escapes ^ 0x1111) % w.max(1));
                            t.0 = curve.mul(nd % curve.n, curve.g);
                            t.1 = nd as i128;
                        }
                    }
                }
            }
            for wk in &mut wilds {
                let idx = select_jump_index(wk.0, r, PartitionMode::HashOfX, curve.p, salt);
                buckets[idx] += 1;
                wk.0 = curve.add_counted(wk.0, jump_pts[idx], &mut ctr);
                wk.1 += jumps[idx] as i128;
                ops_this += 1;
                if let Point::Aff(wx, _) = wk.0 {
                    if is_dp_x(wx, dp_mask, salt) {
                        if let Some(&td) = t_dps.get(&wk.0) {
                            let k_cand = mod_n_signed(td - wk.1, curve.n);
                            if curve.mul(k_cand, curve.g) == q {
                                dp_peak = dp_peak.max(t_dps.len() + w_dps.len());
                                return SolveOutcome {
                                    k_true,
                                    k_rec: k_cand,
                                    verified: true,
                                    group_ops: ctr.group_ops,
                                    wall_steps,
                                    fmul: ctr.fmul,
                                    finv: ctr.finv,
                                    ops30: ctr.ops30(),
                                    dp_peak_entries: dp_peak,
                                    peak_bytes: dp_peak * 32 + r * 24,
                                    cycle_escapes: escapes,
                                    bucket_chi2: bucket_chi2(&buckets),
                                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                };
                            }
                        }
                        if let std::collections::hash_map::Entry::Vacant(e) = w_dps.entry(wk.0) {
                            e.insert(wk.1);
                        } else {
                            escapes += 1;
                            let shift = (mix64(salt ^ escapes ^ 0x2222) % (w / 2).max(2)) + 1;
                            wk.0 = curve.add(q, curve.mul(shift % curve.n, curve.g));
                            wk.1 = shift as i128;
                        }
                    }
                }
            }
            dp_peak = dp_peak.max(t_dps.len() + w_dps.len());
        }
    }

    SolveOutcome {
        k_true,
        k_rec: 0,
        verified: false,
        group_ops: ctr.group_ops,
        wall_steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        dp_peak_entries: dp_peak,
        peak_bytes: dp_peak * 32 + r * 24,
        cycle_escapes: escapes,
        bucket_chi2: bucket_chi2(&buckets),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// 5. Matched `W = 16` Negation-Map Distinguished-Point Pollard Rho (`O(1)` RAM, `P ~ -P`,
///    canonical `y <= p/2`, deterministic 2-cycle escape, theoretical constant `sqrt(pi/4) ~ 0.886`).
pub fn solve_rho_neg_w16(curve: &Curve, q: Point, k_true: u64, seed: u64) -> SolveOutcome {
    let t0 = Instant::now();
    let r = 16usize;
    let sw = (curve.n as f64).sqrt().max(2.0);
    let dp_mask = dp_mask_for_width(curve.n, 32);
    let max_trail = 10 * (dp_mask + 1);
    let max_ops = ((40.0 * sw) as u64).max(4000);

    let mut ctr = OpCounter::default();
    let mut dp_peak: usize = 0;
    let mut escapes: u64 = 0;
    let mut buckets = vec![0u64; r];

    for attempt in 0u64..8 {
        let salt = mix64(seed ^ 0x9999_9999 ^ attempt.wrapping_mul(0x94D0_49BB_1331_11EB));
        let mut rng = SplitMix64::new(salt);

        // W = 16 adding walk table: M_i = [a_i]G + [b_i]Q
        let mut add_a = Vec::with_capacity(r);
        let mut add_b = Vec::with_capacity(r);
        let mut add_pt = Vec::with_capacity(r);
        for _ in 0..r {
            let ai = 1 + rng.gen_range(curve.n - 1);
            let bi = 1 + rng.gen_range(curve.n - 1);
            let pt = curve.add(curve.mul(ai, curve.g), curve.mul(bi, q));
            add_a.push(ai);
            add_b.push(bi);
            add_pt.push(pt);
        }

        let spawn = |rng: &mut SplitMix64| -> (Point, u64, u64) {
            let a0 = 1 + rng.gen_range(curve.n - 1);
            let b0 = 1 + rng.gen_range(curve.n - 1);
            let raw = curve.add(curve.mul(a0, curve.g), curve.mul(b0, q));
            let (cpt, flipped) = curve.canon(raw);
            if flipped {
                (cpt, sub_mod(0, a0, curve.n), sub_mod(0, b0, curve.n))
            } else {
                (cpt, a0, b0)
            }
        };

        let (mut cur, mut ca, mut cb) = spawn(&mut rng);
        let mut age = 0u64;
        // Short-cycle ring buffer (len 8, 64 bytes O(1) RAM) eliminates fruitless 2/4/6/8-cycles immediately!
        let mut recent_x = [u64::MAX; 8];
        let mut recent_pos = 0usize;
        // DP table: x -> (a, b) where canon point == [a]G + [b]Q
        let mut dps: HashMap<u64, (u64, u64)> = HashMap::with_capacity(64);
        let mut ops_this = 0u64;

        while ops_this < max_ops {
            let idx = select_jump_index(cur, r, PartitionMode::HashOfX, curve.p, salt);
            buckets[idx] += 1;
            let raw = curve.add_counted(cur, add_pt[idx], &mut ctr);
            let (mut nxt, flipped) = curve.canon(raw);
            let mut na = add_mod(ca, add_a[idx], curve.n);
            let mut nb = add_mod(cb, add_b[idx], curve.n);
            if flipped {
                na = sub_mod(0, na, curve.n);
                nb = sub_mod(0, nb, curve.n);
            }
            ops_this += 1;
            if flipped && select_jump_index(nxt, r, PartitionMode::HashOfX, curve.p, salt) == idx {
                let esc = (idx + 1) % r;
                let raw2 = curve.add_counted(cur, add_pt[esc], &mut ctr);
                let (nxt2, f2) = curve.canon(raw2);
                na = add_mod(ca, add_a[esc], curve.n);
                nb = add_mod(cb, add_b[esc], curve.n);
                if f2 {
                    na = sub_mod(0, na, curve.n);
                    nb = sub_mod(0, nb, curve.n);
                }
                nxt = nxt2;
                ops_this += 1;
                escapes += 1;
            }
            cur = nxt;
            ca = na;
            cb = nb;
            age += 1;

            if let Point::Aff(cx, _) = cur {
                if recent_x.contains(&cx) {
                    let (nc, na0, nb0) = spawn(&mut rng);
                    cur = nc;
                    ca = na0;
                    cb = nb0;
                    age = 0;
                    recent_x = [u64::MAX; 8];
                    escapes += 1;
                    continue;
                }
                recent_x[recent_pos] = cx;
                recent_pos = (recent_pos + 1) & 7;

                if is_dp_x(cx, dp_mask, salt) {
                    if let Some(&(oa, ob)) = dps.get(&cx) {
                        if cb != ob {
                            let num = sub_mod(oa, ca, curve.n);
                            let den = sub_mod(cb, ob, curve.n);
                            if let Some(inv_d) = inv_mod(den, curve.n) {
                                let k_cand = mul_mod(num, inv_d, curve.n);
                                if curve.mul(k_cand, curve.g) == q {
                                    dp_peak = dp_peak.max(dps.len());
                                    return SolveOutcome {
                                        k_true,
                                        k_rec: k_cand,
                                        verified: true,
                                        group_ops: ctr.group_ops,
                                        wall_steps: ctr.group_ops,
                                        fmul: ctr.fmul,
                                        finv: ctr.finv,
                                        ops30: ctr.ops30(),
                                        dp_peak_entries: dp_peak,
                                        peak_bytes: dp_peak * 24 + r * 32 + 64,
                                        cycle_escapes: escapes,
                                        bucket_chi2: bucket_chi2(&buckets),
                                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                    };
                                }
                            }
                        }
                        let (nc, na0, nb0) = spawn(&mut rng);
                        cur = nc;
                        ca = na0;
                        cb = nb0;
                        age = 0;
                        recent_x = [u64::MAX; 8];
                        escapes += 1;
                    } else {
                        dps.insert(cx, (ca, cb));
                        age = 0;
                    }
                } else if age >= max_trail {
                    let (nc, na0, nb0) = spawn(&mut rng);
                    cur = nc;
                    ca = na0;
                    cb = nb0;
                    age = 0;
                    recent_x = [u64::MAX; 8];
                    escapes += 1;
                }
            } else {
                let (nc, na0, nb0) = spawn(&mut rng);
                cur = nc;
                ca = na0;
                cb = nb0;
                age = 0;
                recent_x = [u64::MAX; 8];
            }
            dp_peak = dp_peak.max(dps.len());
        }
    }

    SolveOutcome {
        k_true,
        k_rec: 0,
        verified: false,
        group_ops: ctr.group_ops,
        wall_steps: ctr.group_ops,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        dp_peak_entries: dp_peak,
        peak_bytes: dp_peak * 24 + r * 32,
        cycle_escapes: escapes,
        bucket_chi2: bucket_chi2(&buckets),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// OLS log2(y) = slope * log2(x) + intercept with 95% confidence interval (`t_crit`).
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub r2: f64,
}

pub fn ols_log2(xs: &[f64], ys: &[f64], t_crit: f64) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    let lx: Vec<f64> = xs.iter().map(|v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.log2()).collect();
    let mx = lx.iter().sum::<f64>() / (n as f64);
    let my = ly.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ly[i] - (slope * lx[i] + intercept);
        sse += err * err;
    }
    let df = (n.saturating_sub(2)).max(1) as f64;
    let se_slope = if sxx > 0.0 {
        (sse / df / sxx).sqrt()
    } else {
        0.0
    };
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 0.0 };
    OlsFit {
        n,
        slope,
        intercept,
        ci_low: slope - t_crit * se_slope,
        ci_high: slope + t_crit * se_slope,
        r2,
    }
}

pub fn mean_f64(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

pub fn std_f64(xs: &[f64]) -> f64 {
    if xs.len() < 2 {
        return 0.0;
    }
    let m = mean_f64(xs);
    let var = xs.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / ((xs.len() - 1) as f64);
    var.sqrt()
}

pub fn quantile_f64(xs: &[f64], q: f64) -> f64 {
    if xs.is_empty() {
        return 0.0;
    }
    let mut s = xs.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let pos = ((s.len() - 1) as f64) * q.clamp(0.0, 1.0);
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    let frac = pos - (lo as f64);
    s[lo] * (1.0 - frac) + s[hi] * frac
}

pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len();
    if n < 2 || n != ys.len() {
        return 0.0;
    }
    let mx = mean_f64(xs);
    let my = mean_f64(ys);
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    if dx2 <= 0.0 || dy2 <= 0.0 {
        0.0
    } else {
        num / (dx2 * dy2).sqrt()
    }
}

pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    if a.len() < 2 || b.len() < 2 {
        return 0.0;
    }
    let ma = mean_f64(a);
    let mb = mean_f64(b);
    let va = std_f64(a).powi(2) / (a.len() as f64);
    let vb = std_f64(b).powi(2) / (b.len() as f64);
    let denom = (va + vb).sqrt();
    if denom <= 0.0 {
        0.0
    } else {
        (ma - mb) / denom
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_group_law_and_negation() {
        let mut rng = SplitMix64::new(12345);
        for bits in [12u32, 14, 16, 18] {
            let c = sample_prime_order_curve(bits, &mut rng);
            assert!(is_prime_u64(c.p));
            assert!(is_prime_u64(c.n));
            assert_ne!(c.n, c.p);
            assert!(c.is_on_curve(c.g));
            assert_eq!(c.mul(c.n, c.g), Point::Inf);
            let k1 = 1 + rng.gen_range(c.n - 2);
            let k2 = 1 + rng.gen_range(c.n - 2);
            let p1 = c.mul(k1, c.g);
            let p2 = c.mul(k2, c.g);
            assert_eq!(c.add(p1, p2), c.mul((k1 + k2) % c.n, c.g));
            let (cp, flipped) = c.canon(p1);
            assert!(c.is_on_curve(cp));
            if let Point::Aff(_, y) = cp {
                assert!(y <= c.p / 2);
            }
            if flipped {
                assert_eq!(c.neg(cp), p1);
            } else {
                assert_eq!(cp, p1);
            }
        }
    }

    #[test]
    fn test_all_five_solvers_exact_recovery() {
        let mut rng = SplitMix64::new(987654);
        let c = sample_prime_order_curve(14, &mut rng);
        let k = 1 + rng.gen_range(c.n - 2);
        let q = c.mul(k, c.g);

        let r2 = solve_kang_2(
            &c,
            q,
            k,
            Kang2Cfg {
                a: 0,
                w: c.n,
                c_ratio: 0.50,
                mode: PartitionMode::HashOfX,
                narrow_mode: false,
                seed: 11,
            },
        );
        assert!(r2.verified && r2.k_rec == k);

        let r2c = solve_kang_2(
            &c,
            q,
            k,
            Kang2Cfg {
                a: 0,
                w: c.n,
                c_ratio: 0.50,
                mode: PartitionMode::CoordinateStructured,
                narrow_mode: false,
                seed: 12,
            },
        );
        assert!(r2c.verified && r2c.k_rec == k);

        let r4 = solve_kang_4_gs(&c, q, k, 0, c.n, false, 13);
        assert!(r4.verified && r4.k_rec == k);

        let rn = solve_kang_neg_gr(&c, q, k, 0, c.n, false, 14);
        assert!(rn.verified && rn.k_rec == k);

        let rs = solve_kang_swarm(&c, q, k, 0, c.n, 4, 15);
        assert!(rs.verified && rs.k_rec == k);

        let rrho = solve_rho_neg_w16(&c, q, k, 16);
        assert!(rrho.verified && rrho.k_rec == k);
    }

    #[test]
    fn test_narrow_interval_recovery() {
        let mut rng = SplitMix64::new(20261225);
        let c = sample_prime_order_curve(18, &mut rng);
        let w = isqrt_u64(c.n);
        let a = 1 + rng.gen_range(c.n - w - 2);
        let k = a + rng.gen_range(w + 1);
        let q = c.mul(k, c.g);

        let r2 = solve_kang_2(
            &c,
            q,
            k,
            Kang2Cfg {
                a,
                w,
                c_ratio: 0.50,
                mode: PartitionMode::HashOfX,
                narrow_mode: true,
                seed: 101,
            },
        );
        let r4 = solve_kang_4_gs(&c, q, k, a, w, true, 102);
        let rn = solve_kang_neg_gr(&c, q, k, a, w, true, 103);
        assert!(r2.verified && r2.k_rec == k);
        assert!(r4.verified && r4.k_rec == k);
        assert!(rn.verified && rn.k_rec == k);
    }

    #[test]
    fn test_amgm_ucurve_minimum_interior() {
        // Verify on a 14-bit curve that c=0.50 beats c=0.15 cleanly over 12 targets.
        let mut rng = SplitMix64::new(55555);
        let c = sample_prime_order_curve(14, &mut rng);
        let mut ops_low = Vec::new();
        let mut ops_opt = Vec::new();
        for t in 0..12u64 {
            let k = 1 + rng.gen_range(c.n - 2);
            let q = c.mul(k, c.g);
            let r_low = solve_kang_2(
                &c,
                q,
                k,
                Kang2Cfg {
                    a: 0,
                    w: c.n,
                    c_ratio: 0.15,
                    mode: PartitionMode::HashOfX,
                    narrow_mode: false,
                    seed: 1000 + t,
                },
            );
            let r_opt = solve_kang_2(
                &c,
                q,
                k,
                Kang2Cfg {
                    a: 0,
                    w: c.n,
                    c_ratio: 0.50,
                    mode: PartitionMode::HashOfX,
                    narrow_mode: false,
                    seed: 2000 + t,
                },
            );
            assert!(r_low.verified && r_opt.verified);
            ops_low.push(r_low.group_ops as f64);
            ops_opt.push(r_opt.group_ops as f64);
        }
        assert!(mean_f64(&ops_opt) < mean_f64(&ops_low));
    }

    #[test]
    fn test_ols_and_stats() {
        let xs = [16.0, 64.0, 256.0, 1024.0];
        let ys = [4.0, 8.0, 16.0, 32.0];
        let fit = ols_log2(&xs, &ys, 2.0);
        assert!((fit.slope - 0.5).abs() < 1e-12);
        assert!((fit.r2 - 1.0).abs() < 1e-12);
        assert!((pearson_r(&xs, &xs) - 1.0).abs() < 1e-12);
    }
}
