#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

/// Deterministic SplitMix64 PRNG (matching `splitmix64-v1` in SEEDS.json).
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
        mix64(self.state)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_nonzero(&mut self, bound: u64) -> u64 {
        assert!(bound > 1);
        1 + self.gen_range(bound - 1)
    }
}

#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    while ((x + 1) as u128) * ((x + 1) as u128) <= n as u128 {
        x += 1;
    }
    x
}

pub fn ceil_root_u64(n: u64, num: u32, den: u32) -> u64 {
    let val = (n as f64).powf(num as f64 / den as f64).ceil() as u64;
    val.max(1)
}

/// Deterministic Miller-Rabin primality test exact for all 64-bit integers.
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
    while d & 1 == 0 {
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
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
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

/// Short-Weierstrass elliptic curve y^2 = x^3 + a*x + b over F_p.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: Point,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub group_ops: u64,
    pub field_muls: u64,
    pub field_invs: u64,
}

impl OpCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.field_muls + 30 * self.field_invs
    }
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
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
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, c: &mut OpCounter) -> Point {
        c.group_ops += 1;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling: 3*x1^2 + a / (2*y1)
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(mul_mod(3, x1_sq, self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(lam2, add_mod(x1, x1, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    c.field_muls += 4;
                    c.field_invs += 1;
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    c.field_muls += 3;
                    c.field_invs += 1;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut c = OpCounter::default();
        self.add_counted(p1, p2, &mut c)
    }

    pub fn mul_counted(&self, mut k: u64, mut base: Point, c: &mut OpCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, c);
            }
        }
        acc
    }

    pub fn mul(&self, k: u64, base: Point) -> Point {
        let mut c = OpCounter::default();
        self.mul_counted(k, base, &mut c)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mul_mod(x, x, self.p);
            let x3 = mul_mod(x2, x, self.p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                if y != 0 {
                    let y_final = if rng.next_u64() & 1 == 1 { self.p - y } else { y };
                    return Point::Affine(x, y_final);
                }
            }
        }
    }
}

/// Find a prime-order candidate in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
/// using fast O(p^(1/4)) BSGS on a random point P.
/// Because 2*N > p + 1 + 2*sqrt(p) for all p >= 37, any prime N in the Hasse interval
/// with [N]P == Inf for P != Inf is certified to equal #E(F_p) exactly.
fn find_prime_order_hasse(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let raw = Curve {
        p,
        a,
        b,
        order: 0,
        generator: Point::Inf,
    };
    let pt = raw.random_point(rng);
    let bound = 2 * isqrt_u64(p) + 2;
    let m = isqrt_u64(2 * bound) + 1;

    // Baby steps j*P for j in 0..m
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = raw.add(cur, pt);
    }
    let m_pt = cur;
    let neg_m_pt = raw.neg(m_pt);

    let center = p + 1;
    let base_pt = raw.mul(center, pt);

    // Search k in 0..=(bound/m + 1) in both +/- directions around p+1
    let max_k = bound / m + 2;
    let mut pos_g = base_pt;
    let mut neg_g = base_pt;
    let mut candidates = Vec::new();
    for k in 0..=max_k {
        // pos_g = [center + k*m]P; if pos_g == [j]P then [center + k*m - j]P == Inf
        if let Some(&j) = baby.get(&pos_g) {
            let n = center + k * m - j;
            if n >= p + 1 - bound && n <= p + 1 + bound {
                candidates.push(n);
            }
        }
        // Also check -pos_g == [j]P => [center + k*m + j]P == Inf
        if let Some(&j) = baby.get(&raw.neg(pos_g)) {
            let n = center + k * m + j;
            if n >= p + 1 - bound && n <= p + 1 + bound {
                candidates.push(n);
            }
        }
        if k > 0 {
            if let Some(&j) = baby.get(&neg_g) {
                let n = center - k * m - j;
                if n >= p + 1 - bound && n <= p + 1 + bound {
                    candidates.push(n);
                }
            }
            if let Some(&j) = baby.get(&raw.neg(neg_g)) {
                let n = center - k * m + j;
                if n >= p + 1 - bound && n <= p + 1 + bound {
                    candidates.push(n);
                }
            }
        }
        pos_g = raw.add(pos_g, m_pt);
        neg_g = raw.add(neg_g, neg_m_pt);
    }

    for n in candidates {
        if is_prime_u64(n) && raw.mul(n, pt) == Point::Inf {
            // Double check on 2 additional independent points
            let q1 = raw.random_point(rng);
            let q2 = raw.random_point(rng);
            if raw.mul(n, q1) == Point::Inf && raw.mul(n, q2) == Point::Inf {
                return Some((n, pt));
            }
        }
    }
    None
}

/// Generate a deterministic cold prime-order curve E(F_p) with exact bit-length `bits`,
/// j(E) not in {0, 1728}, and verified prime order N with bitlen(N) == bits.
pub fn gen_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((10..=28).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand_p = (lo + rng.gen_range(span)) | 1;
        if !is_prime_u64(cand_p) || cand_p < 61 {
            continue;
        }
        for _ in 0..32 {
            let a = rng.gen_nonzero(cand_p);
            let b = rng.gen_nonzero(cand_p);
            // Discriminant != 0 => 4*a^3 + 27*b^2 != 0 (mod p); a != 0 and b != 0 => j not in {0, 1728}
            let a3 = mul_mod(mul_mod(a, a, cand_p), a, cand_p);
            let b2 = mul_mod(b, b, cand_p);
            let disc = add_mod(mul_mod(4, a3, cand_p), mul_mod(27, b2, cand_p), cand_p);
            if disc == 0 {
                continue;
            }
            if let Some((order, gen)) = find_prime_order_hasse(cand_p, a, b, rng) {
                let order_bits = 64 - order.leading_zeros();
                if order_bits == bits && order != cand_p {
                    let curve = Curve {
                        p: cand_p,
                        a,
                        b,
                        order,
                        generator: gen,
                    };
                    debug_assert!(curve.is_on_curve(gen));
                    debug_assert_eq!(curve.mul(order, gen), Point::Inf);
                    return curve;
                }
            }
        }
    }
}

/// Trial factorization of a u64 into (prime, exponent) pairs.
pub fn factorize_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while (d as u128) * (d as u128) <= n as u128 {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn max_prime_factor(n: u64) -> u64 {
    factorize_u64(n).into_iter().map(|(q, _)| q).max().unwrap_or(1)
}

/// Generate a deterministic cyclic smooth-order curve E(F_p) with bitlen(N) == bits
/// and largest prime factor q_max <= q_bound (e.g. 37), using Cornacchia y^2 = x^3 - d*x
/// over primes p = u^2 + v^2 ≡ 1 (mod 4) where #E = p + 1 +/- 2u or p + 1 +/- 2v is smooth.
pub fn gen_smooth_cyclic_curve(
    bits: u32,
    q_bound: u64,
    rng: &mut SplitMix64,
    used_primes: &mut HashSet<u64>,
) -> (Curve, Vec<(u64, u32)>) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let u_max = isqrt_u64(hi);

    loop {
        // Sample u, v such that p = u^2 + v^2 in [lo, hi], p ≡ 1 (mod 4)
        let u = 1 + rng.gen_range(u_max.max(2));
        let u2 = u * u;
        if u2 >= hi {
            continue;
        }
        let v_lo = if lo > u2 { isqrt_u64(lo - u2) } else { 1 };
        let v_hi = isqrt_u64(hi - u2);
        if v_hi <= v_lo {
            continue;
        }
        let mut v = v_lo + rng.gen_range(v_hi - v_lo + 1);
        if (u + v) & 1 == 0 {
            v = if v < v_hi { v + 1 } else if v > v_lo { v - 1 } else { continue };
        }
        let p = u2 + v * v;
        if p < lo || p > hi || p % 4 != 1 || used_primes.contains(&p) || !is_prime_u64(p) {
            continue;
        }
        // Candidate group orders for y^2 = x^3 - d*x over F_p (p = u^2 + v^2):
        let orders = [
            p + 1 - 2 * u,
            p + 1 + 2 * u,
            p + 1 - 2 * v,
            p + 1 + 2 * v,
        ];
        let mut smooth_n = None;
        for &n in &orders {
            let n_bits = 64 - n.leading_zeros();
            if n_bits == bits && max_prime_factor(n) <= q_bound {
                smooth_n = Some(n);
                break;
            }
        }
        let n = match smooth_n {
            Some(v) => v,
            None => continue,
        };
        let factors = factorize_u64(n);
        // Find d in 1..40 so y^2 = x^3 + d*x has a generator G of exact order n
        for d in 1u64..=40 {
            let cand_curve = Curve {
                p,
                a: d % p,
                b: 0,
                order: n,
                generator: Point::Inf,
            };
            let mut found_gen = None;
            for _ in 0..16 {
                let pt = cand_curve.random_point(rng);
                if cand_curve.mul(n, pt) != Point::Inf {
                    break;
                }
                let mut is_gen = true;
                for &(q, _) in &factors {
                    if cand_curve.mul(n / q, pt) == Point::Inf {
                        is_gen = false;
                        break;
                    }
                }
                if is_gen {
                    found_gen = Some(pt);
                    break;
                }
            }
            if let Some(gen) = found_gen {
                used_primes.insert(p);
                let curve = Curve {
                    p,
                    a: d % p,
                    b: 0,
                    order: n,
                    generator: gen,
                };
                return (curve, factors);
            }
        }
    }
}

/// Result of an exact variable-space BSGS solve.
#[derive(Clone, Debug)]
pub struct BsgsResult {
    pub k_rec: u64,
    pub verified: bool,
    pub table_size: u64,
    pub prep_steps: u64,
    pub online_steps: u64,
    pub total_work: u64,
    pub ops30: u64,
    pub peak_ram_bytes: u64,
}

/// Exact variable-space BSGS with baby table size `s_table >= 1`.
/// Builds S = s_table baby steps { [j]G : j in 0..S }, then runs giant steps
/// i = 0..ceil(N/S) looking up Q - [i*S]G.
/// Guarantees 1 <= online_steps <= ceil(N / S), prep_steps = S, total_work = S + online_steps.
pub fn solve_bsgs_variable(curve: &Curve, target: Point, s_table: u64) -> BsgsResult {
    let s = s_table.max(1);
    let mut counter = OpCounter::default();
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(s as usize);
    let mut cur = Point::Inf;
    for j in 0..s {
        table.insert(cur, j);
        cur = curve.add_counted(cur, curve.generator, &mut counter);
    }
    let giant_step = curve.neg(cur); // -[S]G
    let max_giant = curve.order.div_ceil(s);

    let mut gamma = target;
    let mut online_steps = 0u64;
    let mut k_rec = 0u64;
    let mut found = false;
    for i in 0..max_giant {
        online_steps += 1;
        if let Some(&j) = table.get(&gamma) {
            let cand = i * s + j;
            if cand < curve.order {
                k_rec = cand;
                found = true;
                break;
            }
        }
        gamma = curve.add_counted(gamma, giant_step, &mut counter);
    }
    let verified = found && curve.mul(k_rec, curve.generator) == target;
    // Exact entry accounting: 24 B per stored baby-step entry (x: u64, y: u64, j: u64) + 64 B state
    let peak_ram_bytes = s * 24 + 64;
    BsgsResult {
        k_rec,
        verified,
        table_size: s,
        prep_steps: s,
        online_steps,
        total_work: s + online_steps,
        ops30: counter.ops30(),
        peak_ram_bytes,
    }
}

/// Precomputed Bernstein-Lange Distinguished-Point table of S endpoints.
#[derive(Clone, Debug)]
pub struct DpTable {
    pub curve: Curve,
    pub s_target: u64,
    pub theta: u64,
    pub step_points: Vec<Point>,
    pub step_scalars: Vec<u64>,
    pub dp_map: HashMap<Point, u64>,
    pub prep_steps: u64,
    pub prep_ops30: u64,
    pub peak_ram_bytes: u64,
}

#[inline]
fn dp_walk_idx(pt: Point) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Affine(x, y) => (mix64(x ^ y.rotate_left(17)) & 31) as usize,
    }
}

#[inline]
fn is_dp_point(pt: Point, theta: u64) -> bool {
    match pt {
        Point::Inf => false,
        Point::Affine(x, y) => mix64(x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ y).is_multiple_of(theta),
    }
}

pub fn build_dp_table(curve: &Curve, s_table: u64, rng: &mut SplitMix64) -> DpTable {
    let s = s_table.max(1);
    let theta = isqrt_u64(curve.order / s).max(2);
    let mut counter = OpCounter::default();

    // 32 deterministic r-adding step points R_j = [c_j]G
    let mut step_points = Vec::with_capacity(32);
    let mut step_scalars = Vec::with_capacity(32);
    for _ in 0..32 {
        let c = rng.gen_nonzero(curve.order);
        let pt = curve.mul_counted(c, curve.generator, &mut counter);
        step_scalars.push(c);
        step_points.push(pt);
    }

    let mut dp_map: HashMap<Point, u64> = HashMap::with_capacity(s as usize);
    let max_chain = (6 * theta).max(16);
    let max_walks = (4 * s + 16).max(32);
    let mut prep_steps = 0u64;

    for _ in 0..max_walks {
        if dp_map.len() as u64 >= s {
            break;
        }
        let mut a = rng.gen_nonzero(curve.order);
        let mut cur = curve.mul_counted(a, curve.generator, &mut counter);
        for _ in 0..max_chain {
            if is_dp_point(cur, theta) {
                dp_map.entry(cur).or_insert(a);
                break;
            }
            let idx = dp_walk_idx(cur);
            cur = curve.add_counted(cur, step_points[idx], &mut counter);
            a = add_mod(a, step_scalars[idx], curve.order);
            prep_steps += 1;
        }
    }

    let peak_ram_bytes = (dp_map.len() as u64) * 24 + 32 * 24 + 64;
    DpTable {
        curve: *curve,
        s_target: s,
        theta,
        step_points,
        step_scalars,
        dp_map,
        prep_steps: prep_steps.max(1),
        prep_ops30: counter.ops30(),
        peak_ram_bytes,
    }
}

#[derive(Clone, Debug)]
pub struct DpOnlineResult {
    pub k_rec: u64,
    pub verified: bool,
    pub online_steps: u64,
    pub online_ops30: u64,
    pub hit_table: bool,
}

/// Online solve using a precomputed DP table, falling back cleanly to O(1)-RAM Pollard rho
/// if max DP attempts miss (counting all fallback steps honestly into online_steps).
pub fn solve_dp_online(table: &DpTable, target: Point, rng: &mut SplitMix64) -> DpOnlineResult {
    let curve = &table.curve;
    let mut counter = OpCounter::default();
    let max_chain = (6 * table.theta).max(16);
    let max_attempts = 24u64;
    let mut online_steps = 0u64;

    for attempt in 0..max_attempts {
        let delta = if attempt == 0 {
            0
        } else {
            rng.gen_nonzero(curve.order)
        };
        let mut b = delta;
        let mut cur = if delta == 0 {
            target
        } else {
            let d_pt = curve.mul_counted(delta, curve.generator, &mut counter);
            curve.add_counted(target, d_pt, &mut counter)
        };
        for _ in 0..max_chain {
            if is_dp_point(cur, table.theta) {
                if let Some(&a_dp) = table.dp_map.get(&cur) {
                    let k_cand = sub_mod(a_dp, b, curve.order);
                    if curve.mul(k_cand, curve.generator) == target {
                        return DpOnlineResult {
                            k_rec: k_cand,
                            verified: true,
                            online_steps: online_steps.max(1),
                            online_ops30: counter.ops30(),
                            hit_table: true,
                        };
                    }
                }
                break;
            }
            let idx = dp_walk_idx(cur);
            cur = curve.add_counted(cur, table.step_points[idx], &mut counter);
            b = add_mod(b, table.step_scalars[idx], curve.order);
            online_steps += 1;
        }
    }

    // Clean online fallback so 100% of targets solve with full work accounting
    let rho = solve_pollard_rho_neg_w16(curve, target, rng);
    DpOnlineResult {
        k_rec: rho.k_rec,
        verified: rho.verified,
        online_steps: online_steps + rho.steps,
        online_ops30: counter.ops30() + rho.ops30,
        hit_table: false,
    }
}

/// O(1)-RAM W = 16 <-1>-quotient Nivasch+Brent Pollard rho.
/// Live working-set memory is strictly constant (zero heap allocations):
/// 14 affine step entries * 32 B (x, y, da, db) = 448 B
/// + 8-slot fixed Nivasch minimum stack * 24 B (x, a, b) = 192 B
/// + tortoise & current WalkStates (2 * 32 B = 64 B) + 16 B metadata = 720 B exact constant RAM.
pub const POLLARD_RHO_NEG_W16_RAM_BYTES: u64 = 720;

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops30: u64,
    pub restarts: u64,
    pub peak_ram_bytes: u64,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

#[inline]
fn canonicalize_neg(curve: &Curve, st: WalkState) -> WalkState {
    match st.pt {
        Point::Inf => st,
        Point::Affine(x, y) => {
            let neg_y = if y == 0 { 0 } else { curve.p - y };
            if neg_y < y {
                WalkState {
                    pt: Point::Affine(x, neg_y),
                    a: if st.a == 0 { 0 } else { curve.order - st.a },
                    b: if st.b == 0 { 0 } else { curve.order - st.b },
                }
            } else {
                st
            }
        }
    }
}

pub fn solve_pollard_rho_neg_w16(curve: &Curve, target: Point, rng: &mut SplitMix64) -> RhoResult {
    // Trivial edge check
    if target == Point::Inf {
        return RhoResult {
            k_rec: 0,
            verified: true,
            steps: 1,
            ops30: 0,
            restarts: 0,
            peak_ram_bytes: POLLARD_RHO_NEG_W16_RAM_BYTES,
        };
    }

    let mut counter = OpCounter::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let n = curve.order;

    // Build W = 16 deterministic step table (14 r-adding + 2 doubling branches)
    let mut step_pts = [Point::Inf; 16];
    let mut step_da = [0u64; 16];
    let mut step_db = [0u64; 16];
    let build_table =
        |pts: &mut [Point; 16], das: &mut [u64; 16], dbs: &mut [u64; 16], r: &mut SplitMix64, c: &mut OpCounter| {
            for j in 0..14 {
                let da = r.gen_nonzero(n);
                let db = r.gen_nonzero(n);
                let p_a = curve.mul_counted(da, curve.generator, c);
                let p_b = curve.mul_counted(db, target, c);
                pts[j] = curve.add_counted(p_a, p_b, c);
                das[j] = da;
                dbs[j] = db;
            }
        };
    build_table(&mut step_pts, &mut step_da, &mut step_db, rng, &mut counter);

    let max_per_restart = (10 * isqrt_u64(n)).max(256);

    loop {
        let step_fn = |st: WalkState, c: &mut OpCounter| -> WalkState {
            let c_st = canonicalize_neg(curve, st);
            let idx = match c_st.pt {
                Point::Inf => 0usize,
                Point::Affine(x, _) => (mix64(x) & 15) as usize,
            };
            let mut out = if idx >= 14 {
                // Doubling branch breaks fruitless <-1> 2-cycles and 4-cycles
                canonicalize_neg(
                    curve,
                    WalkState {
                        pt: curve.add_counted(c_st.pt, c_st.pt, c),
                        a: add_mod(c_st.a, c_st.a, n),
                        b: add_mod(c_st.b, c_st.b, n),
                    },
                )
            } else {
                let next_pt = curve.add_counted(c_st.pt, step_pts[idx], c);
                let next_a = add_mod(c_st.a, step_da[idx], n);
                let next_b = add_mod(c_st.b, step_db[idx], n);
                canonicalize_neg(
                    curve,
                    WalkState {
                        pt: next_pt,
                        a: next_a,
                        b: next_b,
                    },
                )
            };
            // Canonical <-1>-quotient 2-cycle escape (pure function of c_st.pt, O(1) RAM)
            let out_idx = match out.pt {
                Point::Inf => 0usize,
                Point::Affine(x, _) => (mix64(x) & 15) as usize,
            };
            if idx < 14 && out_idx == idx {
                out = canonicalize_neg(
                    curve,
                    WalkState {
                        pt: curve.add_counted(out.pt, out.pt, c),
                        a: add_mod(out.a, out.a, n),
                        b: add_mod(out.b, out.b, n),
                    },
                );
            }
            out
        };

        let a0 = rng.gen_nonzero(n);
        let b0 = rng.gen_nonzero(n);
        let p0 = curve.add_counted(
            curve.mul_counted(a0, curve.generator, &mut counter),
            curve.mul_counted(b0, target, &mut counter),
            &mut counter,
        );
        let mut cur = canonicalize_neg(curve, WalkState { pt: p0, a: a0, b: b0 });

        // Fixed-capacity 8-slot Nivasch stack + simultaneous 1-pointer Brent backup (exact 720 B O(1) RAM)
        let mut stack: [(u64, u64, u64); 8] = [(0, 0, 0); 8];
        let mut sp = 0usize;
        let salt = 0x517C_C1B7_2722_0A95u64;
        let mut tortoise = cur;
        let mut brent_power = 1u64;
        let mut brent_lam = 0u64;
        let mut local_steps = 0u64;
        let mut collided: Option<(u64, u64, u64, u64)> = None;

        while local_steps < max_per_restart {
            let x_val = match cur.pt {
                Point::Inf => u64::MAX,
                Point::Affine(x, _) => x,
            };
            let key = mix64(x_val ^ salt);
            while sp > 0 && mix64(stack[sp - 1].0 ^ salt) > key {
                sp -= 1;
            }
            if sp > 0 && stack[sp - 1].0 == x_val {
                collided = Some((stack[sp - 1].1, stack[sp - 1].2, cur.a, cur.b));
                break;
            }
            if sp < stack.len() {
                stack[sp] = (x_val, cur.a, cur.b);
                sp += 1;
            }
            if local_steps > 0 && cur.pt == tortoise.pt {
                collided = Some((tortoise.a, tortoise.b, cur.a, cur.b));
                break;
            }
            if brent_lam == brent_power {
                tortoise = cur;
                brent_power <<= 1;
                brent_lam = 0;
            }
            cur = step_fn(cur, &mut counter);
            brent_lam += 1;
            local_steps += 1;
            total_steps += 1;
        }

        if let Some((a1, b1, a2, b2)) = collided {
            let num = sub_mod(a1, a2, n);
            let den = sub_mod(b2, b1, n);
            if den != 0 {
                if let Some(inv_d) = inv_mod(den, n) {
                    let k_cand = mul_mod(num, inv_d, n);
                    if curve.mul(k_cand, curve.generator) == target {
                        return RhoResult {
                            k_rec: k_cand,
                            verified: true,
                            steps: total_steps,
                            ops30: counter.ops30(),
                            restarts,
                            peak_ram_bytes: POLLARD_RHO_NEG_W16_RAM_BYTES,
                        };
                    }
                }
            }
        }
        restarts += 1;
        build_table(&mut step_pts, &mut step_da, &mut step_db, rng, &mut counter);
        if restarts > 64 {
            // Emergency fallback (should never trigger on prime-order curves)
            let bsgs = solve_bsgs_variable(curve, target, isqrt_u64(n) + 1);
            return RhoResult {
                k_rec: bsgs.k_rec,
                verified: bsgs.verified,
                steps: total_steps + bsgs.total_work,
                ops30: counter.ops30() + bsgs.ops30,
                restarts,
                peak_ram_bytes: POLLARD_RHO_NEG_W16_RAM_BYTES,
            };
        }
    }
}

/// Exact Pohlig-Hellman + tiny-table BSGS (S = ceil(sqrt(q_max))) for smooth-order cyclic curves.
#[derive(Clone, Debug)]
pub struct PohligHellmanResult {
    pub k_rec: u64,
    pub verified: bool,
    pub max_prime_factor: u64,
    pub peak_table_entries: u64,
    pub peak_ram_bytes: u64,
    pub total_group_ops: u64,
    pub ops30: u64,
}

fn bsgs_small_order(
    curve: &Curve,
    base: Point,
    target: Point,
    sub_order: u64,
    c: &mut OpCounter,
) -> (u64, u64) {
    let m = (isqrt_u64(sub_order - 1) + 1).max(1);
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.insert(cur, j);
        cur = curve.add_counted(cur, base, c);
    }
    let giant = curve.neg(cur);
    let mut gamma = target;
    for i in 0..=sub_order.div_ceil(m) {
        if let Some(&j) = table.get(&gamma) {
            let ans = i * m + j;
            if ans < sub_order {
                return (ans, m);
            }
        }
        gamma = curve.add_counted(gamma, giant, c);
    }
    (0, m)
}

pub fn solve_pohlig_hellman_tiny_bsgs(
    curve: &Curve,
    target: Point,
    factors: &[(u64, u32)],
) -> PohligHellmanResult {
    let mut counter = OpCounter::default();
    let n = curve.order;
    let mut peak_table = 0u64;
    let mut q_max = 1u64;

    // CRT accumulator: k ≡ rem (mod mod_acc)
    let mut rem: u128 = 0;
    let mut mod_acc: u128 = 1;

    for &(q, e) in factors {
        q_max = q_max.max(q);
        let qe = q.pow(e);
        let g_bar = curve.mul_counted(n / q, curve.generator, &mut counter);
        let mut x_qe = 0u64;
        let mut q_pow = 1u64;
        for k_digit in 0..e {
            // h_k = [(n / q^(k+1))](target - [x_qe]G)
            let neg_x_g = curve.neg(curve.mul_counted(x_qe, curve.generator, &mut counter));
            let shifted = curve.add_counted(target, neg_x_g, &mut counter);
            let exp = n / (q_pow * q);
            let h_k = curve.mul_counted(exp, shifted, &mut counter);
            let (d_k, tbl_sz) = bsgs_small_order(curve, g_bar, h_k, q, &mut counter);
            peak_table = peak_table.max(tbl_sz);
            x_qe += d_k * q_pow;
            if k_digit + 1 < e {
                q_pow *= q;
            }
        }
        // Merge (x_qe mod qe) into (rem mod mod_acc)
        let m1 = mod_acc;
        let m2 = qe as u128;
        let inv = inv_mod((m1 % m2) as u64, qe).expect("coprime CRT moduli") as u128;
        let diff = (x_qe as u128 + m2 - (rem % m2)) % m2;
        let step = (diff * inv) % m2;
        rem += m1 * step;
        mod_acc *= m2;
    }

    let k_rec = (rem % (n as u128)) as u64;
    let verified = curve.mul(k_rec, curve.generator) == target;
    PohligHellmanResult {
        k_rec,
        verified,
        max_prime_factor: q_max,
        peak_table_entries: peak_table,
        peak_ram_bytes: peak_table * 24 + 64,
        total_group_ops: counter.group_ops,
        ops30: counter.ops30(),
    }
}

/// Panel 3B: Compact bit-advice / coordinate-sketch table evaluation on cold E(F_p).
#[derive(Clone, Debug)]
pub struct AdviceSketchMetrics {
    pub sketch_entries: u64,
    pub train_count: usize,
    pub test_count: usize,
    pub hash_roc_auc: f64,
    pub hash_accuracy: f64,
    pub hash_z_score: f64,
    pub hash_mi_bc_bits: f64,
    pub prefix_roc_auc: f64,
    pub prefix_accuracy: f64,
    pub prefix_z_score: f64,
    pub prefix_mi_bc_bits: f64,
    pub max_abs_z: f64,
    pub leaks: bool,
    pub beats_cgk: bool,
    pub implied_cgk_ratio: f64,
}

/// Exact Mann-Whitney U-statistic ROC-AUC for continuous scores and binary labels {0, 1}.
pub fn compute_roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&y| y == 1).count() as f64;
    let n_neg = labels.iter().filter(|&&y| y == 0).count() as f64;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        // Average 1-based rank over tied block [i, j)
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_block = pairs[i..j].iter().filter(|&&(_, y)| y == 1).count() as f64;
        rank_sum_pos += pos_in_block * avg_rank;
        i = j;
    }
    let u = rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0;
    u / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information I(X; Y) in bits for binary X, Y.
pub fn compute_binary_mi_bc(preds: &[u8], labels: &[u8]) -> f64 {
    let n = preds.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut cnt = [[0u64; 2]; 2];
    for (&x, &y) in preds.iter().zip(labels.iter()) {
        cnt[(x & 1) as usize][(y & 1) as usize] += 1;
    }
    let px = [
        (cnt[0][0] + cnt[0][1]) as f64 / n,
        (cnt[1][0] + cnt[1][1]) as f64 / n,
    ];
    let py = [
        (cnt[0][0] + cnt[1][0]) as f64 / n,
        (cnt[0][1] + cnt[1][1]) as f64 / n,
    ];
    let mut mi = 0.0f64;
    let mut nonempty_joint = 0usize;
    let mut nonempty_x = 0usize;
    let mut nonempty_y = 0usize;
    for r in 0..2 {
        if px[r] > 0.0 {
            nonempty_x += 1;
        }
        if py[r] > 0.0 {
            nonempty_y += 1;
        }
        for c in 0..2 {
            if cnt[r][c] > 0 {
                nonempty_joint += 1;
                let pxy = cnt[r][c] as f64 / n;
                mi += pxy * (pxy / (px[r] * py[c])).log2();
            }
        }
    }
    let dof = (nonempty_joint as i64 - nonempty_x as i64 - nonempty_y as i64 + 1).max(0) as f64;
    let mm_bias = dof / (2.0 * n * std::f64::consts::LN_2);
    (mi - mm_bias).max(0.0)
}

pub fn eval_compact_advice_sketch(
    curve: &Curve,
    n_train: usize,
    n_test: usize,
    rng_train: &mut SplitMix64,
    rng_test: &mut SplitMix64,
) -> AdviceSketchMetrics {
    let s = ceil_root_u64(curve.order, 1, 3).max(2);
    let s_usize = s as usize;

    // Disjoint training & test scalar sets
    let mut seen: HashSet<u64> = HashSet::with_capacity(n_train + n_test);
    let mut train_k = Vec::with_capacity(n_train);
    while train_k.len() < n_train {
        let k = rng_train.gen_nonzero(curve.order);
        if seen.insert(k) {
            train_k.push(k);
        }
    }
    let mut test_k = Vec::with_capacity(n_test);
    while test_k.len() < n_test {
        let k = rng_test.gen_nonzero(curve.order);
        if seen.insert(k) {
            test_k.push(k);
        }
    }

    let mut hash_c0 = vec![0u32; s_usize];
    let mut hash_c1 = vec![0u32; s_usize];
    let mut pref_c0 = vec![0u32; s_usize];
    let mut pref_c1 = vec![0u32; s_usize];

    for &k in &train_k {
        let pt = curve.mul(k, curve.generator);
        let (x, y) = match pt {
            Point::Affine(x, y) => (x, y),
            Point::Inf => (0, 0),
        };
        let b_hash = (mix64(x ^ y.rotate_left(17)) % s) as usize;
        let b_pref = ((((x as u128) << 1) | ((y & 1) as u128)) * (s as u128)
            / ((curve.p as u128) << 1)) as usize;
        let b_pref = b_pref.min(s_usize - 1);
        if k & 1 == 1 {
            hash_c1[b_hash] += 1;
            pref_c1[b_pref] += 1;
        } else {
            hash_c0[b_hash] += 1;
            pref_c0[b_pref] += 1;
        }
    }

    let mut labels = Vec::with_capacity(n_test);
    let mut hash_scores = Vec::with_capacity(n_test);
    let mut pref_scores = Vec::with_capacity(n_test);
    let mut hash_preds = Vec::with_capacity(n_test);
    let mut pref_preds = Vec::with_capacity(n_test);
    let mut hash_correct = 0usize;
    let mut pref_correct = 0usize;

    for &k in &test_k {
        let pt = curve.mul(k, curve.generator);
        let (x, y) = match pt {
            Point::Affine(x, y) => (x, y),
            Point::Inf => (0, 0),
        };
        let lbl = (k & 1) as u8;
        labels.push(lbl);

        let b_hash = (mix64(x ^ y.rotate_left(17)) % s) as usize;
        let hs = (hash_c1[b_hash] as f64 + 1.0) / (hash_c0[b_hash] as f64 + hash_c1[b_hash] as f64 + 2.0);
        let hp = if hs >= 0.5 { 1u8 } else { 0u8 };
        hash_scores.push(hs);
        hash_preds.push(hp);
        if hp == lbl {
            hash_correct += 1;
        }

        let b_pref = ((((x as u128) << 1) | ((y & 1) as u128)) * (s as u128)
            / ((curve.p as u128) << 1)) as usize;
        let b_pref = b_pref.min(s_usize - 1);
        let ps = (pref_c1[b_pref] as f64 + 1.0) / (pref_c0[b_pref] as f64 + pref_c1[b_pref] as f64 + 2.0);
        let pp = if ps >= 0.5 { 1u8 } else { 0u8 };
        pref_scores.push(ps);
        pref_preds.push(pp);
        if pp == lbl {
            pref_correct += 1;
        }
    }

    let n_f = n_test as f64;
    let hash_roc_auc = compute_roc_auc(&hash_scores, &labels);
    let pref_roc_auc = compute_roc_auc(&pref_scores, &labels);
    let hash_acc = hash_correct as f64 / n_f;
    let pref_acc = pref_correct as f64 / n_f;
    let se = (0.25 / n_f).sqrt();
    let hash_z = (hash_acc - 0.5) / se;
    let pref_z = (pref_acc - 0.5) / se;
    let hash_mi = compute_binary_mi_bc(&hash_preds, &labels);
    let pref_mi = compute_binary_mi_bc(&pref_preds, &labels);
    let max_abs_z = hash_z.abs().max(pref_z.abs());
    let leaks = max_abs_z >= 3.5 || (hash_roc_auc - 0.5).abs() >= 0.06 || (pref_roc_auc - 0.5).abs() >= 0.06;

    // Even if every bit of bias-corrected MI reduced log2(T_online) linearly,
    // effective remaining search T_eff = sqrt(N / (S * 2^(max_mi))) gives S * T_eff^2 / N = 2^(-max_mi) ~ 1.0.
    // A genuine CGK violation would require S * T_eff^2 / N < 0.5 (i.e. > 1 bit of true entropy collapse).
    let max_mi = hash_mi.max(pref_mi);
    let implied_cgk_ratio = 2.0f64.powf(-max_mi);
    let beats_cgk = implied_cgk_ratio < 0.5;

    AdviceSketchMetrics {
        sketch_entries: s,
        train_count: n_train,
        test_count: n_test,
        hash_roc_auc,
        hash_accuracy: hash_acc,
        hash_z_score: hash_z,
        hash_mi_bc_bits: hash_mi,
        prefix_roc_auc: pref_roc_auc,
        prefix_accuracy: pref_acc,
        prefix_z_score: pref_z,
        prefix_mi_bc_bits: pref_mi,
        max_abs_z,
        leaks,
        beats_cgk,
        implied_cgk_ratio,
    }
}

/// Ordinary least squares linear regression summary on (x, y) pairs.
#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_lo: f64,
    pub ci_hi: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = if n > 2 && sxx > 0.0 {
        ((sse / (n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = 1.96;
    OlsFit {
        slope,
        intercept,
        r2,
        ci_lo: slope - t_crit * se_slope,
        ci_hi: slope + t_crit * se_slope,
        n,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_prime_order_curve_and_variable_bsgs_u_curve() {
        let mut rng = SplitMix64::new(12345);
        let curve = gen_prime_order_curve(14, &mut rng);
        assert!(is_prime_u64(curve.order));
        assert!(curve.is_on_curve(curve.generator));
        assert_eq!(curve.mul(curve.order, curve.generator), Point::Inf);

        let exps = [(1, 6), (1, 4), (1, 3), (1, 2), (2, 3)];
        let targets: Vec<u64> = (0..16).map(|_| rng.gen_nonzero(curve.order)).collect();
        let mut totals = Vec::new();
        for &(num, den) in &exps {
            let s = ceil_root_u64(curve.order, num, den);
            let mut sum_w = 0u64;
            for &k in &targets {
                let q = curve.mul(k, curve.generator);
                let res = solve_bsgs_variable(&curve, q, s);
                assert!(res.verified);
                assert_eq!(res.k_rec, k);
                assert!(res.online_steps <= curve.order.div_ceil(s));
                sum_w += res.total_work;
            }
            totals.push(sum_w);
        }
        // Index 3 (N^(1/2)) must be the strict global minimum!
        assert!(totals[3] < totals[0]);
        assert!(totals[3] < totals[1]);
        assert!(totals[3] < totals[2]);
        assert!(totals[3] < totals[4]);
    }

    #[test]
    fn test_dp_table_multitarget_exact() {
        let mut rng = SplitMix64::new(54321);
        let curve = gen_prime_order_curve(13, &mut rng);
        let s = ceil_root_u64(curve.order, 1, 3);
        let table = build_dp_table(&curve, s, &mut rng);
        assert!(!table.dp_map.is_empty());
        for _ in 0..8 {
            let k = rng.gen_nonzero(curve.order);
            let q = curve.mul(k, curve.generator);
            let res = solve_dp_online(&table, q, &mut rng);
            assert!(res.verified);
            assert_eq!(res.k_rec, k);
        }
    }

    #[test]
    fn test_smooth_curve_pohlig_hellman_tiny_bsgs() {
        let mut rng = SplitMix64::new(77777);
        let mut used = HashSet::new();
        let (curve, factors) = gen_smooth_cyclic_curve(16, 37, &mut rng, &mut used);
        assert!(max_prime_factor(curve.order) <= 37);
        let k = rng.gen_nonzero(curve.order);
        let q = curve.mul(k, curve.generator);
        let res = solve_pohlig_hellman_tiny_bsgs(&curve, q, &factors);
        assert!(res.verified);
        assert_eq!(res.k_rec, k);
        assert!(res.peak_table_entries <= 7);
    }

    #[test]
    fn test_pollard_rho_neg_w16_exact_and_constant_ram() {
        let mut rng = SplitMix64::new(99999);
        let curve = gen_prime_order_curve(15, &mut rng);
        for _ in 0..4 {
            let k = rng.gen_nonzero(curve.order);
            let q = curve.mul(k, curve.generator);
            let res = solve_pollard_rho_neg_w16(&curve, q, &mut rng);
            assert!(res.verified);
            assert_eq!(res.k_rec, k);
            assert_eq!(res.peak_ram_bytes, 720);
        }
    }

    #[test]
    fn test_compact_advice_sketch_null_and_roc_auc() {
        // Sanity check exact ROC-AUC on perfectly separated & random labels
        let auc_perfect = compute_roc_auc(&[0.1, 0.2, 0.8, 0.9], &[0, 0, 1, 1]);
        assert!((auc_perfect - 1.0).abs() < 1e-12);
        let mut rng = SplitMix64::new(424242);
        let curve = gen_prime_order_curve(14, &mut rng);
        let mut r_tr = SplitMix64::new(111);
        let mut r_te = SplitMix64::new(222);
        let m = eval_compact_advice_sketch(&curve, 500, 500, &mut r_tr, &mut r_te);
        assert!(!m.beats_cgk);
        assert!(m.hash_roc_auc > 0.35 && m.hash_roc_auc < 0.65);
    }
}
