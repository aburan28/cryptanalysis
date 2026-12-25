#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

/// Deterministic SplitMix64 PRNG (zero dependencies).
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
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

    pub fn next_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        let r = self.next_u64();
        ((u128::from(r) * u128::from(upper)) >> 64) as u64
    }
}

/// Exact F_p operation counter. `ops30 = muls + sqrs + 30 * invs`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

impl OpCounter {
    pub fn ops30(self) -> u64 {
        self.muls + self.sqrs + 30 * self.invs
    }

    pub fn add_assign(&mut self, other: OpCounter) {
        self.muls += other.muls;
        self.sqrs += other.sqrs;
        self.invs += other.invs;
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let m128 = u128::from(m);
    if s >= m128 { (s - m128) as u64 } else { s as u64 }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { m - (b - a) }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn mod_mul_counted(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.muls += 1;
    mod_mul(a, b, m)
}

#[inline]
pub fn mod_sqr_counted(a: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.sqrs += 1;
    mod_mul(a, a, m)
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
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

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

#[inline]
pub fn mod_inv_counted(a: u64, m: u64, ops: &mut OpCounter) -> Option<u64> {
    ops.invs += 1;
    mod_inv(a, m)
}

/// Exact deterministic primality test (trial division, instant for <= 32 bits).
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

pub fn isqrt(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

/// Legendre symbol / Tonelli-Shanks for odd prime p.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => {
                if y == 0 {
                    Point::Affine { x, y: 0 }
                } else {
                    Point::Affine { x, y: self.p - y }
                }
            }
        }
    }

    /// Canonicalize under negation map: returns `(point, flipped)` with `y <= p / 2`.
    #[inline]
    pub fn canonicalize(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Infinity => (Point::Infinity, false),
            Point::Affine { x, y } => {
                if y > self.p / 2 {
                    (Point::Affine { x, y: self.p - y }, true)
                } else {
                    (Point::Affine { x, y }, false)
                }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    // Point doubling
                    let denom = mod_add(y1, y1, self.p);
                    let inv = match mod_inv_counted(denom, self.p, ops) {
                        Some(v) => v,
                        None => return Point::Infinity,
                    };
                    let x1_sq = mod_sqr_counted(x1, self.p, ops);
                    let three_x1_sq = mod_add(mod_add(x1_sq, x1_sq, self.p), x1_sq, self.p);
                    let num = mod_add(three_x1_sq, self.a, self.p);
                    let lambda = mod_mul_counted(num, inv, self.p, ops);
                    let lam_sq = mod_sqr_counted(lambda, self.p, ops);
                    let x3 = mod_sub(lam_sq, mod_add(x1, x1, self.p), self.p);
                    let dx = mod_sub(x1, x3, self.p);
                    let y3 = mod_sub(mod_mul_counted(lambda, dx, self.p, ops), y1, self.p);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let denom = mod_sub(x2, x1, self.p);
                    let inv = match mod_inv_counted(denom, self.p, ops) {
                        Some(v) => v,
                        None => return Point::Infinity,
                    };
                    let lambda = mod_mul_counted(num, inv, self.p, ops);
                    let lam_sq = mod_sqr_counted(lambda, self.p, ops);
                    let x3 = mod_sub(mod_sub(lam_sq, x1, self.p), x2, self.p);
                    let dx = mod_sub(x1, x3, self.p);
                    let y3 = mod_sub(mod_mul_counted(lambda, dx, self.p, ops), y1, self.p);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        k %= self.n;
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_unbounded(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Exact curve order via Legendre symbols (fast for <= 22 bits only? Use BSGS instead!).
    fn find_point_order_in_hasse(&self, pt: Point) -> Option<u64> {
        let two_sqrt = 2 * isqrt(self.p) + 2;
        let low = (self.p + 1).saturating_sub(two_sqrt);
        let high = self.p + 1 + two_sqrt;
        let span = high - low + 1;
        let m = isqrt(span) + 1;

        // Baby steps: j * pt for j in 0..m
        let mut table: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Infinity;
        for j in 0..m {
            match cur {
                Point::Infinity => {
                    if j > 0 {
                        return Some(j);
                    }
                }
                Point::Affine { x, y } => {
                    table.entry(x).or_default().push((y, j));
                }
            }
            cur = self.add(cur, pt);
        }

        let step = cur; // +m * pt
        let mut gamma = self.scalar_mul_unbounded(low, pt);
        let mut found: Vec<u64> = Vec::new();
        for i in 0..=(span / m + 2) {
            let candidate_base = low + i * m;
            match gamma {
                Point::Infinity => {
                    if candidate_base >= low && candidate_base <= high {
                        found.push(candidate_base);
                    }
                }
                Point::Affine { x, y } => {
                    if let Some(entries) = table.get(&x) {
                        for &(yj, j) in entries {
                            if y == yj && candidate_base >= j {
                                let cand = candidate_base - j;
                                if cand >= low && cand <= high {
                                    found.push(cand);
                                }
                            }
                        }
                    }
                }
            }
            gamma = self.add(gamma, step);
        }
        found.sort_unstable();
        found.dedup();
        if found.len() == 1 {
            let n = found[0];
            if is_prime(n) && n > 2 * two_sqrt && self.scalar_mul_unbounded(n, pt) == Point::Infinity {
                return Some(n);
            }
        }
        None
    }
}

/// Generate `count` distinct ordinary (`j != 0, 1728`) prime-order curves whose
/// group order `n` has exact bit length `bits`.
pub fn generate_curves(bits: u32, count: usize, seed: u64) -> Vec<Curve> {
    let mut rng = Rng::new(seed);
    let n_lo = 1u64 << (bits - 1);
    let n_hi = (1u64 << bits) - 1;
    let mut curves = Vec::with_capacity(count);
    let mut seen_p = std::collections::HashSet::new();

    while curves.len() < count {
        // Pick a prime p inside [n_lo, n_hi] (avoiding boundary Hasse overflow)
        let span = n_hi - n_lo;
        let mut p = n_lo + rng.next_range(span);
        if p.is_multiple_of(2) {
            p += 1;
        }
        if p < n_lo || p > n_hi {
            continue;
        }
        while !is_prime(p) && p <= n_hi {
            p += 2;
        }
        if p > n_hi || seen_p.contains(&p) {
            continue;
        }

        // Try a few random (a, b) with a != 0, b != 0 (j != 0, 1728)
        for _ in 0..24 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            // Find a point G
            let mut g_opt = None;
            for _ in 0..16 {
                let x = rng.next_range(p);
                let rhs = mod_add(mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p), b, p);
                if rhs == 0 {
                    continue;
                }
                if let Some(y) = mod_sqrt(rhs, p) {
                    g_opt = Some(Point::Affine { x, y });
                    break;
                }
            }
            let g = match g_opt {
                Some(pt) => pt,
                None => continue,
            };
            let trial = Curve { p, a, b, n: p, g };
            if let Some(n) = trial.find_point_order_in_hasse(g) {
                if n >= n_lo && n <= n_hi && is_prime(n) {
                    let c = Curve { p, a, b, n, g };
                    debug_assert!(c.is_on_curve(g));
                    debug_assert_eq!(c.scalar_mul(n, g), Point::Infinity);
                    seen_p.insert(p);
                    curves.push(c);
                    break;
                }
            }
        }
    }
    curves
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    PureRho,
    Hybrid2Core,
    HybridKnownLog,
}

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub x: u64,
    pub verified: bool,
    pub solved_via: &'static str,
    pub fb_size: usize,
    pub walk_steps: u64,
    pub dp_lookups: u64,
    pub dp_hits: u64,
    pub fb_lookups: u64,
    pub fb_hits: u64,
    pub cycle_escapes: u64,
    pub restarts: u64,
    pub build_ops30: u64,
    pub walk_ops30: u64,
    pub la_ops30: u64,
    pub total_ops30: u64,
    pub wall_ns: u64,
}

struct WalkStep {
    pt: Point,
    alpha: u64,
    beta: u64,
}

fn make_walk_steps(curve: &Curve, q: Point, rng: &mut Rng, count: usize) -> Vec<WalkStep> {
    let mut steps = Vec::with_capacity(count);
    for _ in 0..count {
        let alpha = 1 + rng.next_range(curve.n - 1);
        let beta = 1 + rng.next_range(curve.n - 1);
        let pt = curve.add(curve.scalar_mul(alpha, curve.g), curve.scalar_mul(beta, q));
        steps.push(WalkStep { pt, alpha, beta });
    }
    steps
}

/// Core solver supporting `PureRho`, `Hybrid2Core`, and `HybridKnownLog`.
pub fn solve_instance(
    curve: &Curve,
    q: Point,
    mode: Mode,
    fb_ratio: f64,
    dp_mask: u64,
    seed: u64,
) -> SolveResult {
    let t0 = Instant::now();
    let mut rng = Rng::new(seed);
    let n = curve.n;

    // 1. Precompute 16 deterministic r-adding walk steps.
    let steps = make_walk_steps(curve, q, &mut rng, 16);

    // 2. Build factor base (counted in build_ops30 and wall_ns!).
    let mut build_ops = OpCounter::default();
    let fb_size = match mode {
        Mode::PureRho => 0usize,
        Mode::Hybrid2Core | Mode::HybridKnownLog => {
            let raw = (fb_ratio * (n as f64).sqrt()).round() as isize;
            raw.max(2) as usize
        }
    };

    // Map canonical x -> (index, optional known log s_i for HybridKnownLog)
    let mut fb_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(fb_size);
    if fb_size > 0 {
        let s0 = 1 + rng.next_range(n - 1);
        let mut cur_s = s0;
        // Start point (not counted as full scalar mul? Actually step incrementally with G;
        // start at G and add random offset only once — use single add per FB point so FB build is
        // as cheap as possible for the hybrid!)
        let mut cur_pt = curve.scalar_mul(s0, curve.g);
        // Count the initial s0*G conservatively as bit-length ops? Actually even cheaper:
        // count 1 add per FB element (lower-bounding build cost — strictly generous to the hybrid).
        while fb_map.len() < fb_size {
            if let Point::Affine { x, .. } = cur_pt {
                let (_, flipped) = curve.canonicalize(cur_pt);
                let canon_s = if flipped {
                    if cur_s == 0 { 0 } else { n - cur_s }
                } else {
                    cur_s
                };
                let next_idx = fb_map.len();
                if let std::collections::hash_map::Entry::Vacant(e) = fb_map.entry(x) {
                    e.insert((next_idx, canon_s));
                }
            }
            cur_pt = curve.add_counted(cur_pt, curve.g, &mut build_ops);
            cur_s = mod_add(cur_s, 1, n);
        }
    }

    let mut walk_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    // 2-core table for unknown-log FB: maps fb_idx -> (a, b) representing a + b*k == x_idx (mod n)
    let mut fb_relations: HashMap<usize, (u64, u64)> = if mode == Mode::Hybrid2Core {
        HashMap::with_capacity(fb_size)
    } else {
        HashMap::new()
    };

    let mut walk_steps = 0u64;
    let mut dp_lookups = 0u64;
    let mut dp_hits = 0u64;
    let mut fb_lookups = 0u64;
    let mut fb_hits = 0u64;
    let mut cycle_escapes = 0u64;
    let mut restarts = 0u64;

    let mut a = 1 + rng.next_range(n - 1);
    let mut b = 1 + rng.next_range(n - 1);
    let mut r = curve.add_counted(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q), &mut walk_ops);
    let (r_canon, flipped) = curve.canonicalize(r);
    r = r_canon;
    if flipped {
        a = if a == 0 { 0 } else { n - a };
        b = if b == 0 { 0 } else { n - b };
    }
    let mut prev_x = u64::MAX;
    let mut steps_since_dp = 0u64;
    let fruitless_limit = 20 * (dp_mask + 1);

    let mut solved_x: Option<u64> = None;
    let mut solved_via: &'static str = "none";

    let max_steps = (50.0 * (n as f64).sqrt()).ceil() as u64 + 1024;

    while solved_x.is_none() && walk_steps < max_steps {
        walk_steps += 1;
        steps_since_dp += 1;

        let x = match r {
            Point::Infinity => {
                // Direct hit: a*G + b*Q == O
                if b != 0 {
                    if let Some(inv_b) = mod_inv_counted(b, n, &mut la_ops) {
                        let neg_a = if a == 0 { 0 } else { n - a };
                        let cand = mod_mul_counted(neg_a, inv_b, n, &mut la_ops);
                        if curve.scalar_mul(cand, curve.g) == q {
                            solved_x = Some(cand);
                            solved_via = "infinity_hit";
                            break;
                        }
                    }
                }
                restarts += 1;
                a = 1 + rng.next_range(n - 1);
                b = 1 + rng.next_range(n - 1);
                let nr = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
                let (nc, fl) = curve.canonicalize(nr);
                if fl {
                    a = if a == 0 { 0 } else { n - a };
                    b = if b == 0 { 0 } else { n - b };
                }
                r = nc;
                prev_x = u64::MAX;
                continue;
            }
            Point::Affine { x, .. } => x,
        };

        // Factor-base lookup on EVERY step for hybrid modes.
        if mode != Mode::PureRho {
            fb_lookups += 1;
            if let Some(&(idx, known_s)) = fb_map.get(&x) {
                fb_hits += 1;
                match mode {
                    Mode::HybridKnownLog => {
                        // Immediate solve: a + b*k == known_s (mod n)
                        if b != 0 {
                            if let Some(inv_b) = mod_inv_counted(b, n, &mut la_ops) {
                                let rhs = mod_sub(known_s, a, n);
                                let cand = mod_mul_counted(rhs, inv_b, n, &mut la_ops);
                                if curve.scalar_mul(cand, curve.g) == q {
                                    solved_x = Some(cand);
                                    solved_via = "fb_known_log";
                                    break;
                                }
                            }
                        }
                    }
                    Mode::Hybrid2Core => {
                        // Unknown-log 2-core relation: a + b*k == x_idx (mod n)
                        if let Some(&(a_prev, b_prev)) = fb_relations.get(&idx) {
                            let db = mod_sub(b, b_prev, n);
                            if db != 0 {
                                if let Some(inv_db) = mod_inv_counted(db, n, &mut la_ops) {
                                    let da = mod_sub(a_prev, a, n);
                                    let cand = mod_mul_counted(da, inv_db, n, &mut la_ops);
                                    if curve.scalar_mul(cand, curve.g) == q {
                                        solved_x = Some(cand);
                                        solved_via = "fb_2core";
                                        break;
                                    }
                                }
                            }
                        } else {
                            fb_relations.insert(idx, (a, b));
                        }
                    }
                    Mode::PureRho => unreachable!(),
                }
            }
        }

        // Distinguished-point check (W=16 -> x & 0xF == 0)
        if x & dp_mask == 0 {
            steps_since_dp = 0;
            dp_lookups += 1;
            if let Some(&(a_prev, b_prev)) = dp_table.get(&x) {
                dp_hits += 1;
                let db = mod_sub(b, b_prev, n);
                if db != 0 {
                    if let Some(inv_db) = mod_inv_counted(db, n, &mut la_ops) {
                        let da = mod_sub(a_prev, a, n);
                        let cand = mod_mul_counted(da, inv_db, n, &mut la_ops);
                        if curve.scalar_mul(cand, curve.g) == q {
                            solved_x = Some(cand);
                            solved_via = "dp_collision";
                            break;
                        }
                    }
                } else {
                    // Self-collision / degenerate: restart walk with fresh offset
                    restarts += 1;
                    a = 1 + rng.next_range(n - 1);
                    b = 1 + rng.next_range(n - 1);
                    let nr = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
                    let (nc, fl) = curve.canonicalize(nr);
                    if fl {
                        a = if a == 0 { 0 } else { n - a };
                        b = if b == 0 { 0 } else { n - b };
                    }
                    r = nc;
                    prev_x = u64::MAX;
                    continue;
                }
            } else {
                dp_table.insert(x, (a, b));
            }
        }

        // Fruitless-cycle escape (when a negation cycle contains no DP)
        if steps_since_dp >= fruitless_limit {
            cycle_escapes += 1;
            steps_since_dp = 0;
            restarts += 1;
            a = 1 + rng.next_range(n - 1);
            b = 1 + rng.next_range(n - 1);
            let nr = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
            let (nc, fl) = curve.canonicalize(nr);
            if fl {
                a = if a == 0 { 0 } else { n - a };
                b = if b == 0 { 0 } else { n - b };
            }
            r = nc;
            prev_x = u64::MAX;
            continue;
        }

        // Advance walk by canonical branch index
        let branch = (x as usize) & 15;
        let st = &steps[branch];
        let mut next_r = curve.add_counted(r, st.pt, &mut walk_ops);
        let mut next_a = mod_add(a, st.alpha, n);
        let mut next_b = mod_add(b, st.beta, n);
        let (nc, fl) = curve.canonicalize(next_r);
        next_r = nc;
        if fl {
            next_a = if next_a == 0 { 0 } else { n - next_a };
            next_b = if next_b == 0 { 0 } else { n - next_b };
        }

        // Cycle-free escape for immediate negation 2-cycles
        if let Point::Affine { x: nx, .. } = next_r {
            if nx == prev_x {
                cycle_escapes += 1;
                let dbl = curve.add_counted(r, r, &mut walk_ops);
                let mut da = mod_add(a, a, n);
                let mut db = mod_add(b, b, n);
                let (dc, dfl) = curve.canonicalize(dbl);
                if dfl {
                    da = if da == 0 { 0 } else { n - da };
                    db = if db == 0 { 0 } else { n - db };
                }
                next_r = dc;
                next_a = da;
                next_b = db;
            }
        }

        prev_x = x;
        r = next_r;
        a = next_a;
        b = next_b;
    }

    let wall_ns = t0.elapsed().as_nanos() as u64;
    let final_x = solved_x.unwrap_or(0);
    let verified = solved_x.is_some() && curve.scalar_mul(final_x, curve.g) == q;

    let mut total_ops = OpCounter::default();
    total_ops.add_assign(build_ops);
    total_ops.add_assign(walk_ops);
    total_ops.add_assign(la_ops);

    SolveResult {
        x: final_x,
        verified,
        solved_via,
        fb_size,
        walk_steps,
        dp_lookups,
        dp_hits,
        fb_lookups,
        fb_hits,
        cycle_escapes,
        restarts,
        build_ops30: build_ops.ops30(),
        walk_ops30: walk_ops.ops30(),
        la_ops30: la_ops.ops30(),
        total_ops30: total_ops.ops30(),
        wall_ns,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mod_inv_and_sqrt() {
        let p = 65537u64;
        for a in [1u64, 2, 3, 17, 12345, 65536] {
            let inv = mod_inv(a, p).unwrap();
            assert_eq!(mod_mul(a, inv, p), 1);
        }
        let s = mod_sqrt(4, p).unwrap();
        assert_eq!(mod_mul(s, s, p), 4);
    }

    #[test]
    fn test_curve_generation_ordinary_prime_order() {
        let curves = generate_curves(16, 4, 2026122201);
        assert_eq!(curves.len(), 4);
        for c in &curves {
            assert_ne!(c.a, 0);
            assert_ne!(c.b, 0);
            assert!(is_prime(c.p));
            assert!(is_prime(c.n));
            assert!(c.n >= (1 << 15) && c.n < (1 << 16));
            assert!(c.is_on_curve(c.g));
            assert_eq!(c.scalar_mul(c.n, c.g), Point::Infinity);
        }
    }

    #[test]
    fn test_all_modes_verify_100_percent() {
        let curves = generate_curves(16, 2, 42);
        let c = &curves[0];
        let mut rng = Rng::new(12345);
        for t in 0..4u64 {
            let k_true = 1 + rng.next_range(c.n - 1);
            let q = c.scalar_mul(k_true, c.g);
            for (mode, ratio) in [
                (Mode::PureRho, 0.0),
                (Mode::Hybrid2Core, 0.02),
                (Mode::Hybrid2Core, 0.05),
                (Mode::Hybrid2Core, 0.10),
                (Mode::HybridKnownLog, 0.10),
            ] {
                let res = solve_instance(c, q, mode, ratio, 0xF, 999 + t);
                assert!(res.verified, "failed mode={mode:?} ratio={ratio} t={t}");
                assert_eq!(res.x, k_true);
                assert_eq!(c.scalar_mul(res.x, c.g), q);
                assert_eq!(
                    res.total_ops30,
                    res.build_ops30 + res.walk_ops30 + res.la_ops30
                );
            }
        }
    }
}
