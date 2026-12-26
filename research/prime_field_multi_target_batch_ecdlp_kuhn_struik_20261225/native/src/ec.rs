//! Exact prime-field F_p arithmetic and short-Weierstrass prime-order E(F_p) group law.

use crate::prng::SplitMix64;

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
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
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn neg_mod(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

/// Exact modular inverse using iterative extended Euclidean algorithm (i128 safe).
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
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

/// Deterministic 64-bit Miller-Rabin primality test.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mul_mod(t, t, p);
        while tmp != 1 {
            tmp = mul_mod(tmp, tmp, p);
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

#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline]
pub fn isqrt_ceil_u128(n: u128) -> u64 {
    if n == 0 {
        return 0;
    }
    let mut r = (n as f64).sqrt() as u128;
    while r * r < n {
        r += 1;
    }
    while r > 0 && (r - 1) * (r - 1) >= n {
        r -= 1;
    }
    r as u64
}

#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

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
            Point::Affine(x, y) => Point::Affine(x, neg_mod(y, self.p)),
        }
    }

    /// Canonical representative under negation map: y <= p - y.
    /// Returns (canonical_point, flipped_sign).
    #[inline]
    pub fn canonicalize(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Affine(x, y) => {
                let ny = neg_mod(y, self.p);
                if y <= ny {
                    (Point::Affine(x, y), false)
                } else {
                    (Point::Affine(x, ny), true)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let num = add_mod(
                        mul_mod(3, mul_mod(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = add_mod(y1, y1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(
                        sub_mod(mul_mod(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = inv_mod(den, self.p).expect("x2 != x1 mod prime p");
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(
                        sub_mod(mul_mod(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    #[inline]
    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn verify_dlog(&self, k: u64, q: Point) -> bool {
        if k == 0 || k >= self.n {
            return false;
        }
        self.scalar_mul(k, self.g) == q
    }
}

/// Fast O(p) quadratic-character table for exact curve order counting.
fn build_chi_table(p: u64) -> Vec<i8> {
    let pu = p as usize;
    let mut chi = vec![-1i8; pu];
    chi[0] = 0;
    for x in 1..=pu / 2 {
        let sq = ((x as u64 * x as u64) % p) as usize;
        chi[sq] = 1;
    }
    chi
}

fn exact_curve_order(p: u64, a: u64, b: u64, chi: &[i8]) -> u64 {
    let mut sum: i64 = (p as i64) + 1;
    let pu = p as usize;
    for x in 0..pu {
        let xu = x as u64;
        let x2 = (xu * xu) % p;
        let x3 = (x2 * xu) % p;
        let rhs = (x3 + (a * xu) % p + b) % p;
        sum += chi[rhs as usize] as i64;
    }
    sum as u64
}

fn random_b_bit_prime(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand > 5 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Deterministically generate an ordinary (non-anomalous) prime-order short-Weierstrass
/// elliptic curve E(F_p) with exact b-bit prime p and verified generator G of prime order N.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = random_b_bit_prime(bits, rng);
        let chi = build_chi_table(p);
        let a = 1 + rng.gen_range(p - 1);
        let b_start = 1 + rng.gen_range(p - 1);
        for offset in 0..64u64 {
            let b = add_mod(b_start, offset, p);
            if b == 0 {
                continue;
            }
            // Non-singularity: 4 a^3 + 27 b^2 != 0 mod p
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let n = exact_curve_order(p, a, b, &chi);
            // Require ordinary (#E != p), prime order, and same bit-length neighborhood (> 2^(b-2))
            if n == p || !is_prime_u64(n) || n <= (1u64 << (bits - 2)) {
                continue;
            }
            // Find deterministic generator G != Inf
            let mut g = Point::Inf;
            for x in 1..p {
                let rhs = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
                    b,
                    p,
                );
                if let Some(y) = sqrt_mod_prime(rhs, p) {
                    if y != 0 {
                        g = Point::Affine(x, y);
                        break;
                    }
                }
            }
            if let Point::Affine(_, _) = g {
                let curve = Curve {
                    bits,
                    p,
                    a,
                    b,
                    n,
                    g,
                };
                if curve.is_on_curve(g) && curve.scalar_mul(n, g) == Point::Inf {
                    return curve;
                }
            }
        }
    }
}
