//! Zero-dependency exact elliptic-curve arithmetic over prime fields `F_p`,
//! deterministic SplitMix64 PRNG, deterministic Miller-Rabin primality, and
//! Hasse-interval BSGS prime-order curve generation.

use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG matching `splitmix64-v1`.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

/// Stateless SplitMix64 mixing function for walk step hashing and DP checks.
#[inline]
pub fn mix64(x: u64, seed: u64) -> u64 {
    let mut z = x ^ seed;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

/// Exact modular inverse via extended Euclidean algorithm for `a in 1..m`, `gcd(a, m) = 1`.
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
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

/// Deterministic Miller-Rabin primality test exact for all 64-bit unsigned integers.
pub fn is_prime(n: u64) -> bool {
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
    'outer: for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// Legendre symbol `(a / p)` returning `-1, 0, +1` for odd prime `p`.
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Affine point on short-Weierstrass curve `E(F_p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

/// Prime-order short-Weierstrass elliptic curve `y^2 = x^3 + a*x + b (mod p)`.
#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                let lam = if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Infinity,
                    };
                    mod_mul(num, inv, p)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Infinity,
                    };
                    mod_mul(num, inv, p)
                };
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                Point::Affine(x3, y3)
            }
        }
    }

    /// Scalar multiplication `[k]P` with `k >= 0`.
    pub fn mul(&self, mut k: u64, pt: Point) -> Point {
        let mut res = Point::Infinity;
        let mut cur = pt;
        while k > 0 {
            if (k & 1) == 1 {
                res = self.add(res, cur);
            }
            cur = self.add(cur, cur);
            k >>= 1;
        }
        res
    }

    /// Signed scalar multiplication `[k]P` where `k` may be negative.
    pub fn mul_signed(&self, k: i128, pt: Point) -> Point {
        let n = self.n as i128;
        let km = ((k % n) + n) % n;
        self.mul(km as u64, pt)
    }

    /// Canonicalize `P` under `<-1>` so `y <= p / 2`, returning `(P_canon, flipped)`.
    #[inline]
    pub fn canonicalize(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Infinity => (Point::Infinity, false),
            Point::Affine(x, y) => {
                if y > (self.p >> 1) {
                    (Point::Affine(x, self.p - y), true)
                } else {
                    (Point::Affine(x, y), false)
                }
            }
        }
    }
}

/// Find a square root modulo prime `p == 3 (mod 4)`.
fn sqrt_mod_p3(rhs: u64, p: u64) -> Option<u64> {
    if rhs == 0 {
        return Some(0);
    }
    if legendre(rhs, p) != 1 {
        return None;
    }
    let y = mod_pow(rhs, (p + 1) >> 2, p);
    if mod_mul(y, y, p) == rhs % p {
        Some(y)
    } else {
        None
    }
}

/// Exact prime order verification via Hasse-interval BSGS on `y^2 = x^3 + a*x + b (mod p)`.
/// Returns `Some((n, g))` iff `#E(F_p) = n` is prime (and `n != p` non-anomalous) with generator `g`.
fn try_prime_order_curve(p: u64, a: u64, b: u64, bits: u32) -> Option<Curve> {
    // Non-singular check: 4a^3 + 27b^2 != 0 mod p
    let a3 = mod_mul(a, mod_mul(a, a, p), p);
    let b2 = mod_mul(b, b, p);
    let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    if disc == 0 {
        return None;
    }

    let tmp = Curve {
        bits,
        p,
        a,
        b,
        n: 0,
        g: Point::Infinity,
    };

    // Find a random-looking non-trivial point G
    let mut g_opt = None;
    for x in 1..p {
        let rhs = mod_add(
            mod_add(mod_mul(x, mod_mul(x, x, p), p), mod_mul(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_p3(rhs, p) {
            if y != 0 {
                g_opt = Some(Point::Affine(x, y));
                break;
            }
        }
    }
    let g = g_opt?;

    // Hasse bound: |#E(F_p) - (p + 1)| <= 2 * sqrt(p)
    let hasse = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(hasse);
    let hi = p + 1 + hasse;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(4);

    // Baby steps: j*G for j in 0..m
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Infinity;
    for j in 0..m {
        baby.insert(cur, j);
        cur = tmp.add(cur, g);
    }
    let m_g = cur;

    // Giant steps: base = lo*G, check -cur in baby
    let mut giant = tmp.mul(lo, g);
    let steps = span / m + 2;
    let mut cands = Vec::new();
    for i in 0..=steps {
        let neg_giant = tmp.neg(giant);
        if let Some(&j) = baby.get(&neg_giant) {
            let cand = lo + i * m + j;
            if cand >= lo
                && cand <= hi
                && cand != p
                && is_prime(cand)
                && tmp.mul(cand, g) == Point::Infinity
            {
                cands.push(cand);
            }
        }
        giant = tmp.add(giant, m_g);
    }

    // Must have a unique prime order in the Hasse interval, and confirm with a second point!
    if cands.len() != 1 {
        return None;
    }
    let n = cands[0];
    // Confirm a second independent point is also annihilated by n (certifies #E(F_p) == n).
    let mut checked = 0;
    for x in (p / 3)..p {
        let rhs = mod_add(
            mod_add(mod_mul(x, mod_mul(x, x, p), p), mod_mul(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_p3(rhs, p) {
            let q = Point::Affine(x, y);
            if tmp.mul(n, q) != Point::Infinity {
                return None;
            }
            checked += 1;
            if checked >= 3 {
                break;
            }
        }
    }
    if checked < 2 {
        return None;
    }

    let curve = Curve {
        bits,
        p,
        a,
        b,
        n,
        g,
    };
    debug_assert!(curve.is_on_curve(g));
    debug_assert_eq!(curve.mul(n, g), Point::Infinity);
    Some(curve)
}

/// Deterministically generate a prime-order non-anomalous short-Weierstrass curve
/// with `p in (2^{bits-1}, 2^bits)`, `p == 3 (mod 4)`, and prime `#E(F_p) = n`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = (1u64 << (bits - 1)) + 3;
    let span = (1u64 << (bits - 1)) - 4;
    loop {
        let mut p = lo + (rng.next_range(span / 4) * 4);
        // Ensure p == 3 (mod 4)
        p = (p & !3) | 3;
        if p < (1u64 << (bits - 1)) || p >= (1u64 << bits) || !is_prime(p) {
            continue;
        }
        let a = 1 + rng.next_range(p - 2);
        for _ in 0..24 {
            let b = 1 + rng.next_range(p - 2);
            if let Some(c) = try_prime_order_curve(p, a, b, bits) {
                return c;
            }
        }
    }
}
