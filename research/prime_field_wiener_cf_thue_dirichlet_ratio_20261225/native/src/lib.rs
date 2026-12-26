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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, lo: u64, hi_inclusive: u64) -> u64 {
        assert!(lo <= hi_inclusive);
        let span = hi_inclusive - lo;
        if span == u64::MAX {
            return self.next_u64();
        }
        let width = span + 1;
        let zone = u64::MAX - (u64::MAX % width);
        loop {
            let v = self.next_u64();
            if v < zone {
                return lo + (v % width);
            }
        }
    }
}

/// Exact integer arithmetic helpers.
pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn mod_inv_u128(a: u128, m: u128) -> Option<u128> {
    if m <= 1 {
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
    Some(t as u128)
}

pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    mod_inv_u128(a as u128, m as u128).map(|v| v as u64)
}

pub fn mod_pow_u64(mut base: u64, mut exp: u64, modulus: u64) -> u64 {
    if modulus == 1 {
        return 0;
    }
    let mut acc: u128 = 1;
    let m = modulus as u128;
    let mut b = (base as u128) % m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = (acc * b) % m;
        }
        b = (b * b) % m;
        exp >>= 1;
    }
    base = acc as u64;
    base
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL_PRIMES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL_PRIMES {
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
        d >>= 1;
        s += 1;
    }
    'outer: for &a in &SMALL_PRIMES {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = (((x as u128) * (x as u128)) % (n as u128)) as u64;
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n <= 1 {
        return n;
    }
    let shift = (128 - n.leading_zeros()).div_ceil(2);
    let mut x = 1u128 << shift;
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            break;
        }
        x = nx;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

pub fn isqrt_u64(n: u64) -> u64 {
    isqrt_u128(n as u128) as u64
}

pub fn iquadrt_u64(n: u64) -> u64 {
    isqrt_u64(isqrt_u64(n))
}

pub fn sample_prime_in_range(rng: &mut SplitMix64, lo: u64, hi: u64) -> u64 {
    assert!(lo <= hi);
    loop {
        let mut cand = rng.gen_range(lo, hi) | 1;
        if cand < lo {
            cand = lo | 1;
        }
        if cand <= hi && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Short-Weierstrass elliptic curve `y^2 = x^3 + a*x + b (mod p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

impl EcCurve {
    pub fn add_mod(&self, x: u64, y: u64) -> u64 {
        let s = (x as u128) + (y as u128);
        let p = self.p as u128;
        (if s >= p { s - p } else { s }) as u64
    }

    pub fn sub_mod(&self, x: u64, y: u64) -> u64 {
        if x >= y {
            x - y
        } else {
            self.p - (y - x)
        }
    }

    pub fn mul_mod(&self, x: u64, y: u64) -> u64 {
        (((x as u128) * (y as u128)) % (self.p as u128)) as u64
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = self.mul_mod(y, y);
                let x2 = self.mul_mod(x, x);
                let x3 = self.mul_mod(x2, x);
                let ax = self.mul_mod(self.a, x);
                let rhs = self.add_mod(self.add_mod(x3, ax), self.b);
                lhs == rhs
            }
        }
    }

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

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.add_mod(y1, y2) == 0 {
                        return Point::Inf;
                    }
                    let num = self.add_mod(self.mul_mod(3, self.mul_mod(x1, x1)), self.a);
                    let den = self.add_mod(y1, y1);
                    let inv = mod_inv_u64(den, self.p).expect("prime p invertible");
                    let lam = self.mul_mod(num, inv);
                    let x3 = self.sub_mod(self.mul_mod(lam, lam), self.add_mod(x1, x2));
                    let y3 = self.sub_mod(self.mul_mod(lam, self.sub_mod(x1, x3)), y1);
                    Point::Aff(x3, y3)
                } else {
                    let num = self.sub_mod(y2, y1);
                    let den = self.sub_mod(x2, x1);
                    let inv = mod_inv_u64(den, self.p).expect("prime p invertible");
                    let lam = self.mul_mod(num, inv);
                    let x3 = self.sub_mod(self.mul_mod(lam, lam), self.add_mod(x1, x2));
                    let y3 = self.sub_mod(self.mul_mod(lam, self.sub_mod(x1, x3)), y1);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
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

    /// Tonelli-Shanks square root mod prime `p`.
    pub fn sqrt_mod(&self, n: u64) -> Option<u64> {
        let p = self.p;
        let n = n % p;
        if n == 0 {
            return Some(0);
        }
        if mod_pow_u64(n, (p - 1) >> 1, p) != 1 {
            return None;
        }
        if p % 4 == 3 {
            return Some(mod_pow_u64(n, (p + 1) >> 2, p));
        }
        let mut q = p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while mod_pow_u64(z, (p - 1) >> 1, p) != p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = mod_pow_u64(z, q, p);
        let mut t = mod_pow_u64(n, q, p);
        let mut r = mod_pow_u64(n, (q + 1) >> 1, p);
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.mul_mod(t, t);
            while tmp != 1 {
                tmp = self.mul_mod(tmp, tmp);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.mul_mod(b, b);
            }
            m = i;
            c = self.mul_mod(b, b);
            t = self.mul_mod(t, c);
            r = self.mul_mod(r, b);
        }
        Some(r)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(1, self.p - 1);
            let rhs = self.add_mod(
                self.add_mod(self.mul_mod(self.mul_mod(x, x), x), self.mul_mod(self.a, x)),
                self.b,
            );
            if let Some(y) = self.sqrt_mod(rhs) {
                if y != 0 {
                    let y_final = if rng.next_u64() & 1 == 1 { self.p - y } else { y };
                    return Point::Aff(x, y_final);
                }
            }
        }
    }

    /// Check ordinary prime-order via Hasse-interval BSGS on a single point `pt`.
    /// Returns `Some(N)` if `N = #E(F_p)` is prime, `N != p`, and verified on a second point.
    pub fn find_prime_order_bsgs(&self, rng: &mut SplitMix64) -> Option<(u64, Point)> {
        let p = self.p;
        let pt = self.random_point(rng);
        let h_bound = 2 * isqrt_u64(p) + 2;
        let m = isqrt_u64(2 * h_bound) + 1;

        let mut table: HashMap<u64, (u64, u64)> = HashMap::with_capacity((m as usize) + 2);
        let mut cur = Point::Inf;
        for j in 0..=m {
            match cur {
                Point::Inf => {
                    table.entry(u64::MAX).or_insert((j, 0));
                }
                Point::Aff(x, y) => {
                    table.entry(x).or_insert((j, y));
                }
            }
            cur = self.add(cur, pt);
        }

        let step = self.scalar_mul(2 * m, pt);
        let center = self.scalar_mul(p + 1, pt);
        let max_k = h_bound.div_ceil(2 * m) + 1;

        let mut candidates: Vec<u64> = Vec::new();
        let mut pos_pt = center;
        let mut neg_pt = center;
        for k in 0..=max_k {
            let probes: [(i64, Point); 2] = if k == 0 {
                [(0, center), (0, Point::Inf)]
            } else {
                [(k as i64, pos_pt), (-(k as i64), neg_pt)]
            };
            let limit = if k == 0 { 1 } else { 2 };
            for &(ksign, qpt) in &probes[..limit] {
                let key = match qpt {
                    Point::Inf => u64::MAX,
                    Point::Aff(x, _) => x,
                };
                if let Some(&(j, y_baby)) = table.get(&key) {
                    let y_q = match qpt {
                        Point::Inf => 0,
                        Point::Aff(_, y) => y,
                    };
                    let base_n = (p as i64) + 1 + ksign * (2 * m as i64);
                    let n1 = base_n - (j as i64);
                    let n2 = base_n + (j as i64);
                    let ordered = if y_q == y_baby { [n1, n2] } else { [n2, n1] };
                    for cand in ordered {
                        if cand > 0 {
                            let c = cand as u64;
                            let diff = c.abs_diff(p + 1);
                            if diff <= h_bound
                                && c > 4 * isqrt_u64(p)
                                && c != p
                                && is_prime_u64(c)
                                && self.scalar_mul(c, pt) == Point::Inf
                                && !candidates.contains(&c)
                            {
                                candidates.push(c);
                            }
                        }
                    }
                }
            }
            pos_pt = self.add(pos_pt, step);
            neg_pt = self.add(neg_pt, self.neg(step));
        }

        if candidates.len() != 1 {
            return None;
        }
        let n = candidates[0];
        let pt2 = self.random_point(rng);
        if self.scalar_mul(n, pt2) != Point::Inf {
            return None;
        }
        Some((n, pt))
    }
}

/// Generate a random ordinary prime-order elliptic curve over a `bits`-bit prime field (`j != 0, 1728`).
pub fn generate_prime_order_curve(rng: &mut SplitMix64, bits: u32) -> (EcCurve, Point) {
    assert!((10..=26).contains(&bits));
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    loop {
        let p = sample_prime_in_range(rng, lo, hi);
        for _ in 0..32 {
            let a = rng.gen_range(1, p - 1);
            let b = rng.gen_range(1, p - 1);
            // Discriminant 4a^3 + 27b^2 != 0 mod p; a != 0, b != 0 ensures j != 0, 1728.
            let a2 = (((a as u128) * (a as u128)) % (p as u128)) as u64;
            let a3 = (((a2 as u128) * (a as u128)) % (p as u128)) as u64;
            let b2 = (((b as u128) * (b as u128)) % (p as u128)) as u64;
            let disc = (4u128 * (a3 as u128) + 27u128 * (b2 as u128)) % (p as u128);
            if disc == 0 {
                continue;
            }
            let candidate = EcCurve { p, a, b, order: 0 };
            if let Some((order, g)) = candidate.find_prime_order_bsgs(rng) {
                let curve = EcCurve { p, a, b, order };
                return (curve, g);
            }
        }
    }
}

/// Exact integer Euclidean continued fraction expansion of `num / den` (`den > 0`).
/// Returns partial quotients `[a_0, a_1, ...]` and convergents `[(c_i, d_i)]`.
pub fn continued_fraction_convergents(mut num: u128, mut den: u128) -> (Vec<u128>, Vec<(u128, u128)>) {
    assert!(den > 0);
    let mut quotients = Vec::new();
    let mut convergents = Vec::new();
    let mut c_prev2: u128 = 0;
    let mut c_prev1: u128 = 1;
    let mut d_prev2: u128 = 1;
    let mut d_prev1: u128 = 0;

    while den != 0 {
        let q = num / den;
        let r = num % den;
        let c = q * c_prev1 + c_prev2;
        let d = q * d_prev1 + d_prev2;
        quotients.push(q);
        convergents.push((c, d));
        c_prev2 = c_prev1;
        c_prev1 = c;
        d_prev2 = d_prev1;
        d_prev1 = d;
        num = den;
        den = r;
    }
    (quotients, convergents)
}

/// Wiener continued-fraction attack on RSA `(e, M)`.
/// Returns `Some((d_rec, p_rec, q_rec, steps_used))` if recovered, or `None` with total CF steps tested.
pub fn wiener_cf_attack(e: u64, m: u64) -> (Option<(u64, u64, u64)>, usize) {
    let (_, convs) = continued_fraction_convergents(e as u128, m as u128);
    let e128 = e as u128;
    let m128 = m as u128;
    for (idx, &(c, d)) in convs.iter().enumerate() {
        let steps = idx + 1;
        if c == 0 || d == 0 || d >= m128 {
            continue;
        }
        let ed = e128.saturating_mul(d);
        if ed <= 1 || !(ed - 1).is_multiple_of(c) {
            continue;
        }
        let phi = (ed - 1) / c;
        if phi >= m128 {
            continue;
        }
        let s = m128 + 1 - phi;
        let s2 = match s.checked_mul(s) {
            Some(v) => v,
            None => continue,
        };
        let four_m = 4 * m128;
        if s2 < four_m {
            continue;
        }
        let disc = s2 - four_m;
        let r = isqrt_u128(disc);
        if r * r != disc {
            continue;
        }
        if !(s + r).is_multiple_of(2) || s < r {
            continue;
        }
        let p_cand = (s + r) / 2;
        let q_cand = (s - r) / 2;
        if p_cand > 1
            && q_cand > 1
            && p_cand * q_cand == m128
            && ((e128 * d) % ((p_cand - 1) * (q_cand - 1)) == 1)
        {
            return (Some((d as u64, p_cand as u64, q_cand as u64)), steps);
        }
    }
    (None, convs.len())
}

/// Live odd trial factoring returning `(q_small, odd_divisions_tested)`.
pub fn live_odd_trial_factor(m: u64) -> (u64, u64) {
    let mut steps = 0u64;
    let mut f = 3u64;
    while (f as u128) * (f as u128) <= (m as u128) {
        steps += 1;
        if m.is_multiple_of(f) {
            return (f, steps);
        }
        f += 2;
    }
    (m, steps)
}

/// Coordinate-only rational-ratio BSGS: searches `1 <= |a|, b <= B` for `[b]Q == +/- [a]G`.
/// Returns `(Option<k_rec>, group_ops)`.
pub fn rational_ratio_bsgs(
    curve: &EcCurve,
    g: Point,
    q: Point,
    bound_b: u64,
) -> (Option<u64>, u64) {
    let n = curve.order;
    let mut table: HashMap<u64, (u64, u64)> = HashMap::with_capacity((bound_b as usize) + 2);
    let mut ops = 0u64;
    let mut cur = Point::Inf;
    for a in 1..=bound_b {
        cur = curve.add(cur, g);
        ops += 1;
        if let Point::Aff(x, y) = cur {
            table.entry(x).or_insert((a, y));
        }
    }

    let mut giant = Point::Inf;
    for b in 1..=bound_b {
        giant = curve.add(giant, q);
        ops += 1;
        if let Point::Aff(x, y) = giant {
            if let Some(&(a, y_a)) = table.get(&x) {
                if let Some(b_inv) = mod_inv_u64(b % n, n) {
                    let k_cand = if y == y_a {
                        (((a as u128) * (b_inv as u128)) % (n as u128)) as u64
                    } else {
                        let neg_a = n - (a % n);
                        (((neg_a as u128) * (b_inv as u128)) % (n as u128)) as u64
                    };
                    if curve.scalar_mul(k_cand, g) == q {
                        return (Some(k_cand), ops);
                    }
                }
            }
        }
    }
    (None, ops)
}

/// Matched `W = 16` negation-map Pollard rho with Floyd cycle detection and clean restart guard.
/// Returns `(k_rec, group_ops, restarts)`.
pub fn pollard_rho_w16_neg(
    curve: &EcCurve,
    g: Point,
    q: Point,
    seed: u64,
    width: usize,
) -> (u64, u64, u64) {
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut step_pts = Vec::with_capacity(width);
        let mut step_a = Vec::with_capacity(width);
        let mut step_b = Vec::with_capacity(width);
        for _ in 0..width {
            let ca = rng.gen_range(1, n - 1);
            let cb = rng.gen_range(1, n - 1);
            let pt = curve.add(curve.scalar_mul(ca, g), curve.scalar_mul(cb, q));
            step_pts.push(pt);
            step_a.push(ca);
            step_b.push(cb);
        }

        let canonicalize = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            match pt {
                Point::Inf => (Point::Inf, a, b),
                Point::Aff(x, y) => {
                    if y > curve.p - y {
                        let na = if a == 0 { 0 } else { n - a };
                        let nb = if b == 0 { 0 } else { n - b };
                        (Point::Aff(x, curve.p - y), na, nb)
                    } else {
                        (Point::Aff(x, y), a, b)
                    }
                }
            }
        };

        let walk_step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64, u64) {
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => (x as usize) % width,
            };
            let next_pt = curve.add(pt, step_pts[idx]);
            let next_a = ((a as u128 + step_a[idx] as u128) % (n as u128)) as u64;
            let next_b = ((b as u128 + step_b[idx] as u128) % (n as u128)) as u64;
            // Cycle-free <-1>-rho (Wiener-Zuccherato 2-cycle escape):
            // If next_pt is negated and maps to the same partition `idx`, it would form a
            // fruitless 2-cycle `pt <-> -(pt + S_idx)`. Escape deterministically via doubling.
            let is_two_cycle = match next_pt {
                Point::Aff(nx, ny) => ny > curve.p - ny && (nx as usize) % width == idx,
                Point::Inf => false,
            };
            if is_two_cycle {
                let dbl_pt = curve.add(pt, pt);
                let dbl_a = ((a as u128 * 2) % (n as u128)) as u64;
                let dbl_b = ((b as u128 * 2) % (n as u128)) as u64;
                let (cp, ca, cb) = canonicalize(dbl_pt, dbl_a, dbl_b);
                (cp, ca, cb, 2)
            } else {
                let (cp, ca, cb) = canonicalize(next_pt, next_a, next_b);
                (cp, ca, cb, 1)
            }
        };

        let a0 = rng.gen_range(1, n - 1);
        let b0 = rng.gen_range(1, n - 1);
        let p0 = curve.add(curve.scalar_mul(a0, g), curve.scalar_mul(b0, q));
        let (mut t_pt, mut t_a, mut t_b) = canonicalize(p0, a0, b0);
        let (mut h_pt, mut h_a, mut h_b) = (t_pt, t_a, t_b);

        let max_steps = 12 * isqrt_u64(n) + 256;
        let mut steps = 0u64;
        while steps < max_steps {
            let (nt, na, nb, op_t) = walk_step(t_pt, t_a, t_b);
            t_pt = nt;
            t_a = na;
            t_b = nb;
            total_ops += op_t;

            let (nh1, ha1, hb1, op_h1) = walk_step(h_pt, h_a, h_b);
            let (nh2, ha2, hb2, op_h2) = walk_step(nh1, ha1, hb1);
            h_pt = nh2;
            h_a = ha2;
            h_b = hb2;
            total_ops += op_h1 + op_h2;
            steps += 1;

            if t_pt == h_pt {
                // Either [t_a]G + [t_b]Q = +([h_a]G + [h_b]Q) or -([h_a]G + [h_b]Q).
                let candidates = [
                    (
                        (t_a + n - h_a) % n,
                        (h_b + n - t_b) % n,
                    ),
                    (
                        (t_a + h_a) % n,
                        (n - ((t_b + h_b) % n)) % n,
                    ),
                ];
                for &(da, db) in &candidates {
                    if db != 0 {
                        if let Some(inv_db) = mod_inv_u64(db, n) {
                            let k_cand = (((da as u128) * (inv_db as u128)) % (n as u128)) as u64;
                            if curve.scalar_mul(k_cand, g) == q {
                                return (k_cand, total_ops, restarts);
                            }
                        }
                    }
                }
                break;
            }
        }
        restarts += 1;
    }
}

/// Exact 2D Gauss reduction on `L_k = { (a, b) in Z^2 : a - k*b == 0 (mod N) }`
/// followed by exhaustive local lattice search `c1 in -3..=3, c2 in -2..=2`
/// to find the **exact global l_infinity shortest non-zero vector** `(a*, b*)` with `b* > 0`.
pub fn exact_thue_dirichlet_shortest(k: u64, n: u64) -> (i64, u64) {
    let mut u = (n as i128, 0i128);
    let mut v = (k as i128, 1i128);

    let norm2 = |w: (i128, i128)| -> i128 { w.0 * w.0 + w.1 * w.1 };
    let dot = |w1: (i128, i128), w2: (i128, i128)| -> i128 { w1.0 * w2.0 + w1.1 * w2.1 };

    if norm2(v) < norm2(u) {
        std::mem::swap(&mut u, &mut v);
    }

    loop {
        let nu = norm2(u);
        if nu == 0 {
            break;
        }
        let d = dot(u, v);
        // Nearest integer rounding of d / nu
        let mu = if d >= 0 {
            (2 * d + nu) / (2 * nu)
        } else {
            (2 * d - nu) / (2 * nu)
        };
        if mu == 0 {
            break;
        }
        v = (v.0 - mu * u.0, v.1 - mu * u.1);
        if norm2(v) < norm2(u) {
            std::mem::swap(&mut u, &mut v);
        } else {
            break;
        }
    }

    // Exhaustive guaranteed global l_infinity optimum over c1 in -3..=3, c2 in -2..=2.
    let mut best_a = 0i128;
    let mut best_b = 0i128;
    let mut best_linf = i128::MAX;
    let mut best_prod = i128::MAX;

    for c1 in -3i128..=3 {
        for c2 in -2i128..=2 {
            if c1 == 0 && c2 == 0 {
                continue;
            }
            let mut a = c1 * u.0 + c2 * v.0;
            let mut b = c1 * u.1 + c2 * v.1;
            if b < 0 {
                a = -a;
                b = -b;
            }
            if b == 0 {
                continue;
            }
            let linf = a.abs().max(b);
            let prod = a.abs() * b;
            if linf < best_linf || (linf == best_linf && prod < best_prod) {
                best_linf = linf;
                best_prod = prod;
                best_a = a;
                best_b = b;
            }
        }
    }

    (best_a as i64, best_b as u64)
}

/// Statistics helpers: OLS with 95% confidence interval, ROC-AUC, Miller-Madow MI_bc.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub r2: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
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
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let s2 = sse / ((n - 2) as f64);
    let se_slope = if sxx > 0.0 { (s2 / sxx).sqrt() } else { 0.0 };
    // t_{0.975} conservative approximation (~2.07 for df=22, 1.96 for large n)
    let t_crit = if n <= 10 {
        2.306
    } else if n <= 30 {
        2.074
    } else {
        1.96
    };
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        slope,
        intercept,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        r2,
        n,
    }
}

/// ROC-AUC with average rank for ties.
pub fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut indexed: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    indexed.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&y| y == 1).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum = 0.0;
    let mut i = 0usize;
    while i < indexed.len() {
        let mut j = i + 1;
        while j < indexed.len() && (indexed[j].0 - indexed[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for &(_, lab) in &indexed[i..j] {
            if lab == 1 {
                rank_sum += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information `MI_bc` (in bits) between quantile-binned score
/// (`num_bins` bins) and binary label `y in {0, 1}`.
pub fn mi_bc_bits(scores: &[f64], labels: &[u8], num_bins: usize) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let n = scores.len();
    if n == 0 || num_bins < 2 {
        return 0.0;
    }
    let mut sorted = scores.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let mut edges = Vec::with_capacity(num_bins - 1);
    for b in 1..num_bins {
        let idx = (b * n - 1) / num_bins;
        edges.push(sorted[idx.min(n - 1)]);
    }

    let mut counts = vec![[0usize; 2]; num_bins];
    let mut row_tot = vec![0usize; num_bins];
    let mut col_tot = [0usize; 2];
    for (&s, &y) in scores.iter().zip(labels.iter()) {
        let mut bin = 0usize;
        while bin < edges.len() && s > edges[bin] {
            bin += 1;
        }
        let yi = (y & 1) as usize;
        counts[bin][yi] += 1;
        row_tot[bin] += 1;
        col_tot[yi] += 1;
    }

    let nf = n as f64;
    let mut mi = 0.0;
    let mut nonempty_bins = 0usize;
    let mut nonempty_cells = 0usize;
    for b in 0..num_bins {
        if row_tot[b] > 0 {
            nonempty_bins += 1;
        }
        for y in 0..2 {
            let c = counts[b][y];
            if c > 0 {
                nonempty_cells += 1;
                let pxy = (c as f64) / nf;
                let px = (row_tot[b] as f64) / nf;
                let py = (col_tot[y] as f64) / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let nonempty_y = usize::from(col_tot[0] > 0) + usize::from(col_tot[1] > 0);
    // Miller-Madow correction in bits: (m_xy - m_x - m_y + 1) / (2 * N * ln 2)
    let df = (nonempty_cells as isize) - (nonempty_bins as isize) - (nonempty_y as isize) + 1;
    let bias = if df > 0 {
        (df as f64) / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - bias).max(0.0)
}

/// Zero-dependency SEEDS.json parser for our exact schema.
#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub panel1_rsa_moduli: u64,
    pub panel1_rsa_keys: u64,
    pub panel2_small_rat_curves: u64,
    pub panel2_small_rat_targets: u64,
    pub panel2_rho_walks: u64,
    pub panel3_cold_fp_curves: u64,
    pub panel3_cold_fp_keys: u64,
    pub panel4_cold_targets: u64,
    pub panel4_rho_walks: u64,
    pub panel1_rsa_bits: Vec<u32>,
    pub panel2_curve_bits: Vec<u32>,
    pub panel3_curve_bits: Vec<u32>,
    pub panel1_wiener_d_divisor: u64,
    pub panel1_cliff_min_exp: f64,
    pub panel1_cliff_max_exp: f64,
    pub panel1_live_trial_div_max_bits: u32,
    pub panel2_targets_per_curve: usize,
    pub panel2_rho_walk_width: usize,
    pub panel3_cold_keys_per_curve: usize,
    pub panel4_rho_walk_width: usize,
    pub panel4_seeds_per_curve: usize,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("invalid u64")
}

fn extract_f64(json: &str, key: &str) -> f64 {
    let needle = format!("\"{}\"", key);
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
        .unwrap_or(after.len());
    after[..end].parse::<f64>().expect("invalid f64")
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{}\"", key);
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let open = rest.find('[').expect("missing [");
    let close = rest[open..].find(']').expect("missing ]");
    let inner = &rest[open + 1..open + close];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("invalid u32 in array"))
            }
        })
        .collect()
}

impl SeedsConfig {
    pub fn from_json_str(json: &str) -> Self {
        Self {
            master_seed: extract_u64(json, "master_seed"),
            panel1_rsa_moduli: extract_u64(json, "panel1_rsa_moduli"),
            panel1_rsa_keys: extract_u64(json, "panel1_rsa_keys"),
            panel2_small_rat_curves: extract_u64(json, "panel2_small_rat_curves"),
            panel2_small_rat_targets: extract_u64(json, "panel2_small_rat_targets"),
            panel2_rho_walks: extract_u64(json, "panel2_rho_walks"),
            panel3_cold_fp_curves: extract_u64(json, "panel3_cold_fp_curves"),
            panel3_cold_fp_keys: extract_u64(json, "panel3_cold_fp_keys"),
            panel4_cold_targets: extract_u64(json, "panel4_cold_targets"),
            panel4_rho_walks: extract_u64(json, "panel4_rho_walks"),
            panel1_rsa_bits: extract_u32_array(json, "panel1_rsa_bits"),
            panel2_curve_bits: extract_u32_array(json, "panel2_curve_bits"),
            panel3_curve_bits: extract_u32_array(json, "panel3_curve_bits"),
            panel1_wiener_d_divisor: extract_u64(json, "wiener_d_divisor"),
            panel1_cliff_min_exp: extract_f64(json, "cliff_min_exp"),
            panel1_cliff_max_exp: extract_f64(json, "cliff_max_exp"),
            panel1_live_trial_div_max_bits: extract_u64(json, "live_trial_div_max_bits") as u32,
            panel2_targets_per_curve: extract_u64(json, "targets_per_curve") as usize,
            panel2_rho_walk_width: extract_u64(json, "rho_walk_width") as usize,
            panel3_cold_keys_per_curve: extract_u64(json, "cold_keys_per_curve") as usize,
            panel4_rho_walk_width: extract_u64(json, "rho_walk_width") as usize,
            panel4_seeds_per_curve: extract_u64(json, "seeds_per_curve") as usize,
        }
    }
}

/// Panel 1 result records.
#[derive(Clone, Debug)]
pub struct Panel1ModulusRow {
    pub index: usize,
    pub bits: u32,
    pub m: u64,
    pub p: u64,
    pub q: u64,
    pub d_small: u64,
    pub e_small: u64,
    pub wiener_bound: u64,
    pub wiener_recovered: bool,
    pub wiener_cf_steps: usize,
    pub cliff_d: u64,
    pub cliff_recovered: bool,
    pub cliff_cf_steps: usize,
    pub td_steps: u64,
    pub td_live_verified: bool,
    pub speedup_td_over_cf: f64,
    pub wall_ns: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub rows: Vec<Panel1ModulusRow>,
    pub total_moduli: usize,
    pub wiener_recovered_count: usize,
    pub cliff_recovered_count: usize,
    pub live_td_verified_count: usize,
    pub wiener_cf_steps_ols: OlsFit,
    pub td_steps_ols: OlsFit,
    pub mean_cf_steps: f64,
    pub max_60b_speedup: f64,
    pub mean_60b_speedup: f64,
    pub wall_ms: f64,
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Report {
    let t0 = Instant::now();
    let mut rng_mod = SplitMix64::new(cfg.panel1_rsa_moduli);
    let mut rng_key = SplitMix64::new(cfg.panel1_rsa_keys);
    let mut rows = Vec::with_capacity(cfg.panel1_rsa_bits.len());

    for (index, &bits) in cfg.panel1_rsa_bits.iter().enumerate() {
        let half = bits / 2;
        // Choose balanced primes q < p < 2*q so M = p*q has exact bit-length `bits` or `bits-1`.
        let p_lo = (1u64 << (half - 1)) + (1u64 << (half - 2));
        let p_hi = (1u64 << half) - 1;
        let (p, q, m) = loop {
            let a = sample_prime_in_range(&mut rng_mod, p_lo, p_hi);
            let b = sample_prime_in_range(&mut rng_mod, p_lo, p_hi);
            if a == b {
                continue;
            }
            let (hi_p, lo_q) = if a > b { (a, b) } else { (b, a) };
            if hi_p < 2 * lo_q {
                let prod = (hi_p as u128) * (lo_q as u128);
                if prod < (1u128 << bits) && prod >= (1u128 << (bits - 1)) {
                    break (hi_p, lo_q, prod as u64);
                }
            }
        };

        let phi = (p - 1) * (q - 1);
        let wiener_bound = (iquadrt_u64(m) / cfg.panel1_wiener_d_divisor).max(5);
        let d_small = loop {
            let cand = rng_key.gen_range(3, wiener_bound) | 1;
            if cand <= wiener_bound && gcd_u64(cand, phi) == 1 {
                break cand;
            }
        };
        let e_small = mod_inv_u64(d_small, phi).expect("coprime d_small");

        let t_atk = Instant::now();
        let (rec, cf_steps) = wiener_cf_attack(e_small, m);
        let wall_ns = t_atk.elapsed().as_nanos() as u64;
        let wiener_recovered = matches!(rec, Some((dr, pr, qr)) if dr == d_small && pr == p && qr == q);

        // Cliff control: d > M^{0.35} (in [M^{0.37}, M^{0.45}]).
        let cliff_lo = ((m as f64).powf(cfg.panel1_cliff_min_exp).ceil() as u64).max(wiener_bound + 4);
        let cliff_hi = ((m as f64).powf(cfg.panel1_cliff_max_exp).floor() as u64).max(cliff_lo + 8);
        let cliff_d = loop {
            let cand = rng_key.gen_range(cliff_lo, cliff_hi) | 1;
            if gcd_u64(cand, phi) == 1 {
                break cand;
            }
        };
        let cliff_e = mod_inv_u64(cliff_d, phi).expect("coprime cliff_d");
        let (cliff_rec, cliff_cf_steps) = wiener_cf_attack(cliff_e, m);
        let cliff_recovered = cliff_rec.is_some();

        let exact_td_steps = (q - 1) / 2;
        let td_live_verified = if bits <= cfg.panel1_live_trial_div_max_bits {
            let (q_found, live_steps) = live_odd_trial_factor(m);
            q_found == q && live_steps == exact_td_steps
        } else {
            false
        };

        let speedup = (exact_td_steps as f64) / (cf_steps.max(1) as f64);
        rows.push(Panel1ModulusRow {
            index,
            bits,
            m,
            p,
            q,
            d_small,
            e_small,
            wiener_bound,
            wiener_recovered,
            wiener_cf_steps: cf_steps,
            cliff_d,
            cliff_recovered,
            cliff_cf_steps,
            td_steps: exact_td_steps,
            td_live_verified,
            speedup_td_over_cf: speedup,
            wall_ns,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.m as f64).log2()).collect();
    let ys_cf: Vec<f64> = rows.iter().map(|r| (r.wiener_cf_steps as f64).log2()).collect();
    let ys_td: Vec<f64> = rows.iter().map(|r| (r.td_steps as f64).log2()).collect();
    let wiener_cf_steps_ols = ols_fit(&xs, &ys_cf);
    let td_steps_ols = ols_fit(&xs, &ys_td);
    let wiener_recovered_count = rows.iter().filter(|r| r.wiener_recovered).count();
    let cliff_recovered_count = rows.iter().filter(|r| r.cliff_recovered).count();
    let live_td_verified_count = rows.iter().filter(|r| r.td_live_verified).count();
    let mean_cf_steps = rows.iter().map(|r| r.wiener_cf_steps as f64).sum::<f64>() / (rows.len() as f64);
    let b60: Vec<f64> = rows.iter().filter(|r| r.bits == 60).map(|r| r.speedup_td_over_cf).collect();
    let max_60b_speedup = b60.iter().copied().fold(0.0f64, f64::max);
    let mean_60b_speedup = b60.iter().sum::<f64>() / (b60.len().max(1) as f64);

    Panel1Report {
        total_moduli: rows.len(),
        rows,
        wiener_recovered_count,
        cliff_recovered_count,
        live_td_verified_count,
        wiener_cf_steps_ols,
        td_steps_ols,
        mean_cf_steps,
        max_60b_speedup,
        mean_60b_speedup,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// Panel 2 result records.
#[derive(Clone, Debug)]
pub struct Panel2TargetRow {
    pub curve_idx: usize,
    pub target_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub bound_b: u64,
    pub true_a: i64,
    pub true_b: u64,
    pub true_k: u64,
    pub bsgs_verified: bool,
    pub bsgs_ops: u64,
    pub bsgs_wall_ns: u64,
    pub rho_verified: bool,
    pub rho_ops: u64,
    pub rho_wall_ns: u64,
    pub speedup_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2TierSummary {
    pub bits: u32,
    pub targets: usize,
    pub bsgs_verified: usize,
    pub rho_verified: usize,
    pub mean_bound_b: f64,
    pub mean_bsgs_ops: f64,
    pub mean_rho_ops: f64,
    pub mean_speedup_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub total_curves: usize,
    pub total_targets: usize,
    pub bsgs_verified: usize,
    pub rho_verified: usize,
    pub bsgs_ops_ols: OlsFit,
    pub rho_ops_ols: OlsFit,
    pub speedup_22b_mean: f64,
    pub speedup_22b_max: f64,
    pub tiers: Vec<Panel2TierSummary>,
    pub rows: Vec<Panel2TargetRow>,
    pub wall_ms: f64,
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Report {
    let t0 = Instant::now();
    let mut rng_curves = SplitMix64::new(cfg.panel2_small_rat_curves);
    let mut rng_targets = SplitMix64::new(cfg.panel2_small_rat_targets);
    let mut rng_walks = SplitMix64::new(cfg.panel2_rho_walks);
    let mut rows = Vec::with_capacity(cfg.panel2_curve_bits.len() * cfg.panel2_targets_per_curve);

    for (curve_idx, &bits) in cfg.panel2_curve_bits.iter().enumerate() {
        let (curve, g) = generate_prime_order_curve(&mut rng_curves, bits);
        let n = curve.order;
        let bound_b = iquadrt_u64(n).max(3);

        for target_idx in 0..cfg.panel2_targets_per_curve {
            let (true_a, true_b, true_k) = loop {
                let b = rng_targets.gen_range(1, bound_b);
                let a_abs = rng_targets.gen_range(1, bound_b);
                if gcd_u64(a_abs, b) != 1 {
                    continue;
                }
                let sign = if rng_targets.next_u64() & 1 == 1 { -1i64 } else { 1i64 };
                let a_signed = sign * (a_abs as i64);
                let b_inv = mod_inv_u64(b % n, n).expect("b < N invertible");
                let a_mod = if a_signed >= 0 {
                    (a_signed as u64) % n
                } else {
                    n - ((-a_signed) as u64 % n)
                };
                let k = (((a_mod as u128) * (b_inv as u128)) % (n as u128)) as u64;
                if k > 1 && k < n - 1 {
                    break (a_signed, b, k);
                }
            };
            let q = curve.scalar_mul(true_k, g);

            let tb = Instant::now();
            let (rec_bsgs, bsgs_ops) = rational_ratio_bsgs(&curve, g, q, bound_b);
            let bsgs_wall_ns = tb.elapsed().as_nanos() as u64;
            let bsgs_verified = rec_bsgs == Some(true_k) && curve.scalar_mul(true_k, g) == q;

            let walk_seed = rng_walks.next_u64();
            let tr = Instant::now();
            let (rec_rho, rho_ops, _) = pollard_rho_w16_neg(&curve, g, q, walk_seed, cfg.panel2_rho_walk_width);
            let rho_wall_ns = tr.elapsed().as_nanos() as u64;
            let rho_verified = rec_rho == true_k && curve.scalar_mul(rec_rho, g) == q;

            rows.push(Panel2TargetRow {
                curve_idx,
                target_idx,
                bits,
                p: curve.p,
                n,
                bound_b,
                true_a,
                true_b,
                true_k,
                bsgs_verified,
                bsgs_ops,
                bsgs_wall_ns,
                rho_verified,
                rho_ops,
                rho_wall_ns,
                speedup_ops: (rho_ops as f64) / (bsgs_ops.max(1) as f64),
            });
        }
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.n as f64).log2()).collect();
    let ys_bsgs: Vec<f64> = rows.iter().map(|r| (r.bsgs_ops as f64).log2()).collect();
    let ys_rho: Vec<f64> = rows.iter().map(|r| (r.rho_ops as f64).log2()).collect();
    let bsgs_ops_ols = ols_fit(&xs, &ys_bsgs);
    let rho_ops_ols = ols_fit(&xs, &ys_rho);

    let mut unique_bits: Vec<u32> = cfg.panel2_curve_bits.clone();
    unique_bits.sort_unstable();
    unique_bits.dedup();
    let mut tiers = Vec::new();
    for b in unique_bits {
        let sub: Vec<&Panel2TargetRow> = rows.iter().filter(|r| r.bits == b).collect();
        let cnt = sub.len() as f64;
        tiers.push(Panel2TierSummary {
            bits: b,
            targets: sub.len(),
            bsgs_verified: sub.iter().filter(|r| r.bsgs_verified).count(),
            rho_verified: sub.iter().filter(|r| r.rho_verified).count(),
            mean_bound_b: sub.iter().map(|r| r.bound_b as f64).sum::<f64>() / cnt,
            mean_bsgs_ops: sub.iter().map(|r| r.bsgs_ops as f64).sum::<f64>() / cnt,
            mean_rho_ops: sub.iter().map(|r| r.rho_ops as f64).sum::<f64>() / cnt,
            mean_speedup_ops: sub.iter().map(|r| r.rho_ops as f64).sum::<f64>()
                / sub.iter().map(|r| r.bsgs_ops as f64).sum::<f64>(),
        });
    }

    let b22: Vec<f64> = rows.iter().filter(|r| r.bits == 22).map(|r| r.speedup_ops).collect();
    let speedup_22b_mean = tiers.last().map(|t| t.mean_speedup_ops).unwrap_or(0.0);
    let speedup_22b_max = b22.iter().copied().fold(0.0f64, f64::max);

    Panel2Report {
        total_curves: cfg.panel2_curve_bits.len(),
        total_targets: rows.len(),
        bsgs_verified: rows.iter().filter(|r| r.bsgs_verified).count(),
        rho_verified: rows.iter().filter(|r| r.rho_verified).count(),
        bsgs_ops_ols,
        rho_ops_ols,
        speedup_22b_mean,
        speedup_22b_max,
        tiers,
        rows,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// Cold curve bundle reused between Panel 3 and Panel 4.
#[derive(Clone, Debug)]
pub struct ColdCurveInstance {
    pub idx: usize,
    pub bits: u32,
    pub curve: EcCurve,
    pub g: Point,
}

#[derive(Clone, Debug)]
pub struct Panel3TierSummary {
    pub bits: u32,
    pub curves: usize,
    pub keys: usize,
    pub mean_n: f64,
    pub mean_sqrt_n: f64,
    pub mean_norm_radius: f64,
    pub median_b50: f64,
    pub median_b50_over_sqrt_n: f64,
    pub p90_b90_over_sqrt_n: f64,
    pub n14_box_hits: usize,
    pub n14_box_rate: f64,
    pub theoretical_farey_n14_rate: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub total_curves: usize,
    pub total_cold_keys: usize,
    pub cf_primary_curve_recoveries: usize,
    pub cf_total_convergents_tested: u64,
    pub cf_observed_random_hits: u64,
    pub cf_expected_random_hits: f64,
    pub cf_mean_length: f64,
    pub cf_mean_khinchin_geom: f64,
    pub auc_len_half: f64,
    pub auc_len_parity: f64,
    pub auc_maxa_half: f64,
    pub auc_maxa_parity: f64,
    pub auc_khinchin_half: f64,
    pub auc_khinchin_parity: f64,
    pub mi_bc_len_half_bits: f64,
    pub mi_bc_maxa_half_bits: f64,
    pub mi_bc_khinchin_half_bits: f64,
    pub mi_bc_len_parity_bits: f64,
    pub thue_congruence_verified: usize,
    pub thue_product_bound_verified: usize,
    pub thue_sqrt_bound_verified: usize,
    pub mean_norm_radius: f64,
    pub median_norm_radius: f64,
    pub p90_norm_radius: f64,
    pub total_n14_box_hits: usize,
    pub tier_18b_n14_box_hits: usize,
    pub tier_18b_n14_box_rate: f64,
    pub b50_ols: OlsFit,
    pub b90_ols: OlsFit,
    pub tiers: Vec<Panel3TierSummary>,
    pub wall_ms: f64,
}

pub fn generate_cold_curves(cfg: &SeedsConfig) -> Vec<ColdCurveInstance> {
    let mut rng = SplitMix64::new(cfg.panel3_cold_fp_curves);
    cfg.panel3_curve_bits
        .iter()
        .enumerate()
        .map(|(idx, &bits)| {
            let (curve, g) = generate_prime_order_curve(&mut rng, bits);
            ColdCurveInstance { idx, bits, curve, g }
        })
        .collect()
}

/// Test CF convergents of `num / den` (`1 <= d_i <= sqrt(N)`) against scalar `k mod N` via
/// `[d_i]Q == +/- [c_i]G`, equivalent to `(k * d_i) mod N == +/- c_i mod N`.
fn audit_cf_ratio_scalar(num: u64, den: u64, k: u64, n: u64, sqrt_n: u64) -> (u64, bool, Vec<u128>) {
    if den == 0 {
        return (0, false, Vec::new());
    }
    let (quots, convs) = continued_fraction_convergents(num as u128, den as u128);
    let n128 = n as u128;
    let k128 = k as u128;
    let mut tested = 0u64;
    let mut hit = false;
    for &(c, d) in &convs {
        if d == 0 || d > (sqrt_n as u128) {
            continue;
        }
        tested += 1;
        let kd = (k128 * d) % n128;
        let cm = c % n128;
        if cm != 0 && (kd == cm || kd == n128 - cm) {
            hit = true;
        }
    }
    (tested, hit, quots)
}

/// Live coordinate-only CF probe checking `[d_i]Q == +/- [c_i]G` directly with EC arithmetic.
pub fn live_cf_coordinate_probe(curve: &EcCurve, g: Point, q: Point) -> (Option<u64>, u64) {
    let (qx, qy) = match q {
        Point::Inf => return (None, 0),
        Point::Aff(x, y) => (x, y),
    };
    let gx = match g {
        Point::Inf => 1,
        Point::Aff(x, _) => x.max(1),
    };
    let n = curve.order;
    let sqrt_n = isqrt_u64(n);
    let ratios = [(qx, curve.p), (qy, curve.p), (qx, gx)];
    let mut tested = 0u64;
    for &(num, den) in &ratios {
        let (_, convs) = continued_fraction_convergents(num as u128, den as u128);
        for &(c, d) in &convs {
            if d == 0 || d > (sqrt_n as u128) || c == 0 {
                continue;
            }
            tested += 1;
            let lhs = curve.scalar_mul((d % (n as u128)) as u64, q);
            let rhs = curve.scalar_mul((c % (n as u128)) as u64, g);
            if lhs == rhs || lhs == curve.neg(rhs) {
                if let Some(d_inv) = mod_inv_u64((d % (n as u128)) as u64, n) {
                    let cm = (c % (n as u128)) as u64;
                    let k_cand = if lhs == rhs {
                        (((cm as u128) * (d_inv as u128)) % (n as u128)) as u64
                    } else {
                        ((((n - cm) % n) as u128 * (d_inv as u128)) % (n as u128)) as u64
                    };
                    if curve.scalar_mul(k_cand, g) == q {
                        return (Some(k_cand), tested);
                    }
                }
            }
        }
    }
    (None, tested)
}

#[derive(Default)]
struct Panel3TierAcc {
    curves: usize,
    sum_n: f64,
    sum_sqrt_n: f64,
    radii: Vec<f64>,
    norm_radii: Vec<f64>,
    n14_hits: usize,
}

pub fn run_panel3(cfg: &SeedsConfig, cold_curves: &[ColdCurveInstance]) -> Panel3Report {
    let t0 = Instant::now();
    let mut rng_keys = SplitMix64::new(cfg.panel3_cold_fp_keys);
    let keys_per_curve = cfg.panel3_cold_keys_per_curve;
    let total_cold_keys = cold_curves.len() * keys_per_curve;

    let mut scores_len = Vec::with_capacity(total_cold_keys);
    let mut scores_maxa = Vec::with_capacity(total_cold_keys);
    let mut scores_khinchin = Vec::with_capacity(total_cold_keys);
    let mut labels_half = Vec::with_capacity(total_cold_keys);
    let mut labels_parity = Vec::with_capacity(total_cold_keys);

    let mut all_norm_radii = Vec::with_capacity(total_cold_keys);
    let mut cf_primary_curve_recoveries = 0usize;
    let mut cf_total_convergents_tested = 0u64;
    let mut cf_observed_random_hits = 0u64;
    let mut cf_expected_random_hits = 0.0f64;

    let mut thue_congruence_verified = 0usize;
    let mut thue_product_bound_verified = 0usize;
    let mut thue_sqrt_bound_verified = 0usize;
    let mut total_n14_box_hits = 0usize;

    let mut per_curve_log2_n = Vec::with_capacity(cold_curves.len());
    let mut per_curve_log2_b50 = Vec::with_capacity(cold_curves.len());
    let mut per_curve_log2_b90 = Vec::with_capacity(cold_curves.len());

    // Per-tier accumulators keyed by bits
    let mut tier_map: HashMap<u32, Panel3TierAcc> = HashMap::new();

    for inst in cold_curves {
        let curve = &inst.curve;
        let n = curve.order;
        let sqrt_n = isqrt_u64(n);
        let sqrt_nf = (n as f64).sqrt();
        let n14_bound = iquadrt_u64(n);
        let gx = match inst.g {
            Point::Inf => 1,
            Point::Aff(x, _) => x.max(1),
        };

        let mut curve_radii = Vec::with_capacity(keys_per_curve);
        let mut curve_norm_radii = Vec::with_capacity(keys_per_curve);
        let mut curve_n14_hits = 0usize;

        for j in 0..keys_per_curve {
            let k = rng_keys.gen_range(2, n - 2);
            let q = curve.scalar_mul(k, inst.g);
            let (qx, qy) = match q {
                Point::Aff(x, y) => (x, y),
                Point::Inf => unreachable!("k in [2, N-2] on prime-order curve"),
            };

            // 3A: CF audit of x(Q)/p, y(Q)/p, x(Q)/x(G)
            let (t1, h1, quots_x) = audit_cf_ratio_scalar(qx, curve.p, k, n, sqrt_n);
            let (t2, h2, _) = audit_cf_ratio_scalar(qy, curve.p, k, n, sqrt_n);
            let (t3, h3, _) = audit_cf_ratio_scalar(qx, gx, k, n, sqrt_n);
            let tested = t1 + t2 + t3;
            cf_total_convergents_tested += tested;
            // Each convergent tests +/- c_i/d_i (2 residues mod N).
            cf_expected_random_hits += (2.0 * (tested as f64)) / (n as f64);
            if h1 || h2 || h3 {
                cf_observed_random_hits += 1;
            }
            if j == 0 && (h1 || h2 || h3) {
                cf_primary_curve_recoveries += 1;
            }

            // CF partial quotient stats on x(Q)/p (skip a_0 = 0 since x(Q) < p)
            let tail = if quots_x.len() > 1 { &quots_x[1..] } else { &quots_x[..] };
            let cf_len = tail.len() as f64;
            let cf_max_a = tail.iter().copied().max().unwrap_or(1) as f64;
            let khinchin_geom = if tail.is_empty() {
                1.0
            } else {
                let sum_ln: f64 = tail.iter().map(|&a| (a.max(1) as f64).ln()).sum();
                (sum_ln / (tail.len() as f64)).exp()
            };

            scores_len.push(cf_len);
            scores_maxa.push(cf_max_a.ln());
            scores_khinchin.push(khinchin_geom);
            labels_half.push(u8::from(k >= n / 2));
            labels_parity.push((k & 1) as u8);

            // 3B: Exact Thue-Dirichlet shortest rational representation (a*, b*)
            let (a_star, b_star) = exact_thue_dirichlet_shortest(k, n);
            let lhs = (a_star as i128).rem_euclid(n as i128);
            let rhs = ((k as i128) * (b_star as i128)).rem_euclid(n as i128);
            if lhs == rhs && b_star >= 1 {
                thue_congruence_verified += 1;
            }
            let a_abs = a_star.unsigned_abs();
            if (a_abs as u128) * (b_star as u128) <= (n as u128) {
                thue_product_bound_verified += 1;
            }
            let radius = a_abs.max(b_star);
            if radius <= sqrt_n {
                thue_sqrt_bound_verified += 1;
            }
            if radius <= n14_bound {
                total_n14_box_hits += 1;
                curve_n14_hits += 1;
            }

            let norm_r = (radius as f64) / sqrt_nf;
            curve_radii.push(radius as f64);
            curve_norm_radii.push(norm_r);
            all_norm_radii.push(norm_r);
        }

        curve_radii.sort_by(|a, b| a.total_cmp(b));
        let b50 = curve_radii[curve_radii.len() / 2];
        let b90 = curve_radii[(curve_radii.len() * 9) / 10];
        per_curve_log2_n.push((n as f64).log2());
        per_curve_log2_b50.push(b50.log2());
        per_curve_log2_b90.push(b90.log2());

        let entry = tier_map.entry(inst.bits).or_default();
        entry.curves += 1;
        entry.sum_n += n as f64;
        entry.sum_sqrt_n += sqrt_nf;
        entry.radii.extend_from_slice(&curve_radii);
        entry.norm_radii.extend_from_slice(&curve_norm_radii);
        entry.n14_hits += curve_n14_hits;
    }

    let b50_ols = ols_fit(&per_curve_log2_n, &per_curve_log2_b50);
    let b90_ols = ols_fit(&per_curve_log2_n, &per_curve_log2_b90);

    all_norm_radii.sort_by(|a, b| a.total_cmp(b));
    let mean_norm_radius = all_norm_radii.iter().sum::<f64>() / (all_norm_radii.len() as f64);
    let median_norm_radius = all_norm_radii[all_norm_radii.len() / 2];
    let p90_norm_radius = all_norm_radii[(all_norm_radii.len() * 9) / 10];

    let mut unique_bits: Vec<u32> = tier_map.keys().copied().collect();
    unique_bits.sort_unstable();
    let mut tiers = Vec::new();
    let mut tier_18b_n14_box_hits = 0usize;
    let mut tier_18b_n14_box_rate = 0.0;
    let farey_const = 12.0 / (std::f64::consts::PI * std::f64::consts::PI);

    for b in unique_bits {
        let mut acc = tier_map.remove(&b).expect("tier exists");
        acc.radii.sort_by(|x, y| x.total_cmp(y));
        acc.norm_radii.sort_by(|x, y| x.total_cmp(y));
        let keys = acc.radii.len();
        let mean_n = acc.sum_n / (acc.curves as f64);
        let mean_sqrt_n = acc.sum_sqrt_n / (acc.curves as f64);
        let mean_nr = acc.norm_radii.iter().sum::<f64>() / (keys as f64);
        let med_b50 = acc.radii[keys / 2];
        let med_b50_norm = acc.norm_radii[keys / 2];
        let p90_norm = acc.norm_radii[(keys * 9) / 10];
        let rate = (acc.n14_hits as f64) / (keys as f64);
        let theo = farey_const / mean_sqrt_n;
        if b == 18 {
            tier_18b_n14_box_hits = acc.n14_hits;
            tier_18b_n14_box_rate = rate;
        }
        tiers.push(Panel3TierSummary {
            bits: b,
            curves: acc.curves,
            keys,
            mean_n,
            mean_sqrt_n,
            mean_norm_radius: mean_nr,
            median_b50: med_b50,
            median_b50_over_sqrt_n: med_b50_norm,
            p90_b90_over_sqrt_n: p90_norm,
            n14_box_hits: acc.n14_hits,
            n14_box_rate: rate,
            theoretical_farey_n14_rate: theo,
        });
    }

    let cf_mean_length = scores_len.iter().sum::<f64>() / (scores_len.len() as f64);
    let cf_mean_khinchin_geom = scores_khinchin.iter().sum::<f64>() / (scores_khinchin.len() as f64);

    Panel3Report {
        total_curves: cold_curves.len(),
        total_cold_keys,
        cf_primary_curve_recoveries,
        cf_total_convergents_tested,
        cf_observed_random_hits,
        cf_expected_random_hits,
        cf_mean_length,
        cf_mean_khinchin_geom,
        auc_len_half: roc_auc(&scores_len, &labels_half),
        auc_len_parity: roc_auc(&scores_len, &labels_parity),
        auc_maxa_half: roc_auc(&scores_maxa, &labels_half),
        auc_maxa_parity: roc_auc(&scores_maxa, &labels_parity),
        auc_khinchin_half: roc_auc(&scores_khinchin, &labels_half),
        auc_khinchin_parity: roc_auc(&scores_khinchin, &labels_parity),
        mi_bc_len_half_bits: mi_bc_bits(&scores_len, &labels_half, 16),
        mi_bc_maxa_half_bits: mi_bc_bits(&scores_maxa, &labels_half, 16),
        mi_bc_khinchin_half_bits: mi_bc_bits(&scores_khinchin, &labels_half, 16),
        mi_bc_len_parity_bits: mi_bc_bits(&scores_len, &labels_parity, 16),
        thue_congruence_verified,
        thue_product_bound_verified,
        thue_sqrt_bound_verified,
        mean_norm_radius,
        median_norm_radius,
        p90_norm_radius,
        total_n14_box_hits,
        tier_18b_n14_box_hits,
        tier_18b_n14_box_rate,
        b50_ols,
        b90_ols,
        tiers,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// Panel 4 live benchmark summary across all five arms.
#[derive(Clone, Debug)]
pub struct Panel4TierRow {
    pub bits: u32,
    pub solves: usize,
    pub rho_verified: usize,
    pub mean_rho_ops: f64,
    pub cf_probe_solved: usize,
    pub rational_bsgs_n14_solved: usize,
    pub mean_rational_bsgs_n14_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4Report {
    pub total_cold_curves: usize,
    pub total_rho_solves: usize,
    pub rho_verified: usize,
    pub rho_ops_ols: OlsFit,
    pub rho_total_restarts: u64,
    pub cold_cf_probe_solved: usize,
    pub cold_cf_probe_total_convs: u64,
    pub cold_rational_bsgs_n14_solved: usize,
    pub cold_rational_bsgs_n14_total_ops: u64,
    pub tiers: Vec<Panel4TierRow>,
    pub wall_ms: f64,
}

#[derive(Default)]
struct Panel4TierAcc {
    solves: usize,
    rho_verified: usize,
    rho_ops: u64,
    cf_solved: usize,
    rat_solved: usize,
    rat_ops: u64,
    curves: usize,
}

pub fn run_panel4(cfg: &SeedsConfig, cold_curves: &[ColdCurveInstance]) -> Panel4Report {
    let t0 = Instant::now();
    let mut rng_targets = SplitMix64::new(cfg.panel4_cold_targets);
    let mut rng_walks = SplitMix64::new(cfg.panel4_rho_walks);

    let mut xs_rho = Vec::new();
    let mut ys_rho = Vec::new();
    let mut rho_verified = 0usize;
    let mut rho_total_restarts = 0u64;
    let mut cold_cf_probe_solved = 0usize;
    let mut cold_cf_probe_total_convs = 0u64;
    let mut cold_rational_bsgs_n14_solved = 0usize;
    let mut cold_rational_bsgs_n14_total_ops = 0u64;

    let mut tier_map: HashMap<u32, Panel4TierAcc> = HashMap::new();

    for inst in cold_curves {
        let curve = &inst.curve;
        let n = curve.order;
        let bound_b = iquadrt_u64(n).max(3);

        // Primary cold target for CF probe & N^{1/4} rational BSGS probe (also seed 0 of Pollard rho)
        let mut curve_targets = Vec::with_capacity(cfg.panel4_seeds_per_curve);
        for _ in 0..cfg.panel4_seeds_per_curve {
            let k = rng_targets.gen_range(2, n - 2);
            let q = curve.scalar_mul(k, inst.g);
            curve_targets.push((k, q));
        }

        let (k0, q0) = curve_targets[0];
        let (cf_rec, cf_tested) = live_cf_coordinate_probe(curve, inst.g, q0);
        cold_cf_probe_total_convs += cf_tested;
        let cf_hit = cf_rec == Some(k0);
        if cf_hit {
            cold_cf_probe_solved += 1;
        }

        let (rat_rec, rat_ops) = rational_ratio_bsgs(curve, inst.g, q0, bound_b);
        cold_rational_bsgs_n14_total_ops += rat_ops;
        let rat_hit = rat_rec == Some(k0);
        if rat_hit {
            cold_rational_bsgs_n14_solved += 1;
        }

        let entry = tier_map.entry(inst.bits).or_default();
        entry.cf_solved += usize::from(cf_hit);
        entry.rat_solved += usize::from(rat_hit);
        entry.rat_ops += rat_ops;
        entry.curves += 1;

        for &(k, q) in &curve_targets {
            let walk_seed = rng_walks.next_u64();
            let (k_rec, ops, restarts) =
                pollard_rho_w16_neg(curve, inst.g, q, walk_seed, cfg.panel4_rho_walk_width);
            rho_total_restarts += restarts;
            let ok = k_rec == k && curve.scalar_mul(k_rec, inst.g) == q;
            if ok {
                rho_verified += 1;
                entry.rho_verified += 1;
            }
            entry.solves += 1;
            entry.rho_ops += ops;
            xs_rho.push((n as f64).log2());
            ys_rho.push((ops as f64).log2());
        }
    }

    let rho_ops_ols = ols_fit(&xs_rho, &ys_rho);
    let mut unique_bits: Vec<u32> = tier_map.keys().copied().collect();
    unique_bits.sort_unstable();
    let mut tiers = Vec::new();
    for b in unique_bits {
        let acc = &tier_map[&b];
        tiers.push(Panel4TierRow {
            bits: b,
            solves: acc.solves,
            rho_verified: acc.rho_verified,
            mean_rho_ops: (acc.rho_ops as f64) / (acc.solves as f64),
            cf_probe_solved: acc.cf_solved,
            rational_bsgs_n14_solved: acc.rat_solved,
            mean_rational_bsgs_n14_ops: (acc.rat_ops as f64) / (acc.curves as f64),
        });
    }

    Panel4Report {
        total_cold_curves: cold_curves.len(),
        total_rho_solves: xs_rho.len(),
        rho_verified,
        rho_ops_ols,
        rho_total_restarts,
        cold_cf_probe_solved,
        cold_cf_probe_total_convs,
        cold_rational_bsgs_n14_solved,
        cold_rational_bsgs_n14_total_ops,
        tiers,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cf_determinant_identity_and_wiener_recovery() {
        let (_, convs) = continued_fraction_convergents(17993, 90581);
        for w in convs.windows(2) {
            let (c0, d0) = w[0];
            let (c1, d1) = w[1];
            let det = (c1 as i128) * (d0 as i128) - (c0 as i128) * (d1 as i128);
            assert!(det == 1 || det == -1);
        }
        // Classic Wiener textbook example: p=379, q=239, M=90581, e=17993, d=5
        let (rec, steps) = wiener_cf_attack(17993, 90581);
        assert_eq!(rec, Some((5, 379, 239)));
        assert!(steps <= 10);
    }

    #[test]
    fn test_wiener_cliff_rejects_large_d() {
        let p = 65521u64;
        let q = 49999u64;
        let m = p * q;
        let phi = (p - 1) * (q - 1);
        let d_large = 1_000_003u64; // > M^{0.38}
        assert_eq!(gcd_u64(d_large, phi), 1);
        let e = mod_inv_u64(d_large, phi).unwrap();
        let (rec, _) = wiener_cf_attack(e, m);
        assert!(rec.is_none());
    }

    #[test]
    fn test_exact_thue_dirichlet_matches_bruteforce() {
        let n = 257u64;
        let sqrt_n = isqrt_u64(n);
        for k in 1..n {
            let (a_star, b_star) = exact_thue_dirichlet_shortest(k, n);
            assert_eq!(
                (a_star as i128).rem_euclid(n as i128),
                ((k as i128) * (b_star as i128)).rem_euclid(n as i128)
            );
            let r_gauss = a_star.unsigned_abs().max(b_star);
            assert!(r_gauss <= sqrt_n);
            assert!((a_star.unsigned_abs() as u128) * (b_star as u128) <= (n as u128));

            // Brute-force check over all b in 1..=sqrt_n
            let mut best_bf = u64::MAX;
            for b in 1..=sqrt_n {
                let rem = (k * b) % n;
                let a_abs = rem.min(n - rem);
                let r = a_abs.max(b);
                if r < best_bf {
                    best_bf = r;
                }
            }
            assert_eq!(r_gauss, best_bf, "mismatch at k={k}, n={n}");
        }
    }

    #[test]
    fn test_small_rational_bsgs_and_pollard_rho() {
        let mut rng = SplitMix64::new(42);
        let (curve, g) = generate_prime_order_curve(&mut rng, 14);
        let n = curve.order;
        let bound_b = iquadrt_u64(n).max(3);
        let a = -(bound_b as i64 - 1);
        let b = bound_b;
        let b_inv = mod_inv_u64(b, n).unwrap();
        let a_mod = n - ((-a) as u64);
        let k = (((a_mod as u128) * (b_inv as u128)) % (n as u128)) as u64;
        let q = curve.scalar_mul(k, g);

        let (rec_bsgs, ops_bsgs) = rational_ratio_bsgs(&curve, g, q, bound_b);
        assert_eq!(rec_bsgs, Some(k));
        assert!(ops_bsgs <= 2 * bound_b);

        let (rec_rho, _, _) = pollard_rho_w16_neg(&curve, g, q, 12345, 16);
        assert_eq!(rec_rho, k);
    }

    #[test]
    fn test_ols_auc_mi_sanity() {
        let xs = [10.0, 12.0, 14.0, 16.0, 18.0];
        let ys = [5.0, 6.0, 7.0, 8.0, 9.0];
        let fit = ols_fit(&xs, &ys);
        assert!((fit.slope - 0.5).abs() < 1e-12);
        let auc = roc_auc(&[1.0, 2.0, 3.0, 4.0], &[0, 0, 1, 1]);
        assert!((auc - 1.0).abs() < 1e-12);
        let mi = mi_bc_bits(&[1.0, 2.0, 3.0, 4.0], &[0, 0, 1, 1], 2);
        assert!(mi > 0.5);
    }
}
