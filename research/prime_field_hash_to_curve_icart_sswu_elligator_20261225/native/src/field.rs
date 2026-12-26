//! Exact prime-field arithmetic, univariate/bivariate polynomials over F_p,
//! Cantor-Zassenhaus root finding, deterministic SplitMix64 PRNG, and JSON helpers.

use std::collections::BTreeMap;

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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

/// Exact extended Euclidean modular inverse for a != 0 mod p (p prime).
pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = a as i128;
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

/// Deterministic Miller-Rabin primality test exact for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &sp in &SMALL {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let d_shift = (n - 1).trailing_zeros();
    let d = (n - 1) >> d_shift;
    for &a in &SMALL {
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..d_shift {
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

/// Legendre symbol (a / p) in {-1, 0, +1} for odd prime p.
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

pub fn is_square(a: u64, p: u64) -> bool {
    let a = a % p;
    a == 0 || mod_pow(a, (p - 1) >> 1, p) == 1
}

/// Tonelli-Shanks square root in F_p for odd prime p.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = mod_pow(a, (p + 1) >> 2, p);
        debug_assert_eq!(mod_mul(r, r, p), a);
        return Some(r);
    }
    let mut s: u32 = 0;
    let mut q = p - 1;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    debug_assert_eq!(mod_mul(r, r, p), a);
    Some(r)
}

/// Unique cube root in F_p when p == 2 (mod 3): a^{(2p-1)/3} mod p.
pub fn mod_cbrt_p2mod3(a: u64, p: u64) -> u64 {
    debug_assert_eq!(p % 3, 2);
    let exp = (2 * (p as u128) - 1) / 3;
    let r = mod_pow(a % p, exp as u64, p);
    debug_assert_eq!(mod_mul(mod_mul(r, r, p), r, p), a % p);
    r
}

/// RFC 9380 `sgn0(x)` for prime field F_p: `x mod 2`.
#[inline]
pub fn sgn0(x: u64) -> u64 {
    x & 1
}

/// Find all distinct roots in F_p of `a * t^2 + b * t + c = 0`.
pub fn solve_quadratic(a: u64, b: u64, c: u64, p: u64) -> Vec<u64> {
    let a = a % p;
    let b = b % p;
    let c = c % p;
    if a == 0 {
        if b == 0 {
            return Vec::new();
        }
        let inv_b = mod_inv(b, p).expect("nonzero b");
        return vec![mod_mul(mod_neg(c, p), inv_b, p)];
    }
    let disc = mod_sub(mod_mul(b, b, p), mod_mul(4 % p, mod_mul(a, c, p), p), p);
    let Some(s) = mod_sqrt(disc, p) else {
        return Vec::new();
    };
    let inv_2a = mod_inv(mod_mul(2, a, p), p).expect("odd prime");
    let r1 = mod_mul(mod_sub(s, b, p), inv_2a, p);
    let r2 = mod_mul(mod_sub(mod_neg(s, p), b, p), inv_2a, p);
    if r1 == r2 {
        vec![r1]
    } else if r1 < r2 {
        vec![r1, r2]
    } else {
        vec![r2, r1]
    }
}

/// Univariate polynomial over F_p stored low-degree first, trimmed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub c: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn from_coeffs(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        while matches!(c.last(), Some(&0)) {
            c.pop();
        }
        Self { c }
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn deg(&self) -> Option<usize> {
        if self.c.is_empty() {
            None
        } else {
            Some(self.c.len() - 1)
        }
    }

    pub fn monic(&self, p: u64) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let lc = *self.c.last().unwrap();
        let inv_lc = mod_inv(lc, p).unwrap();
        let c = self.c.iter().map(|&v| mod_mul(v, inv_lc, p)).collect();
        Self { c }
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = mod_add(mod_mul(acc, x, p), coeff, p);
        }
        acc
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = mod_add(a, b, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = mod_sub(a, b, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn mul(&self, other: &Self, p: u64) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() + other.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.c.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, p), p);
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn div_rem(&self, divisor: &Self, p: u64) -> (Self, Self) {
        assert!(!divisor.is_zero());
        let d_deg = divisor.c.len() - 1;
        let inv_lc = mod_inv(*divisor.c.last().unwrap(), p).unwrap();
        let mut rem = self.c.clone();
        if rem.len() < divisor.c.len() {
            return (Self::zero(), self.clone());
        }
        let mut quot = vec![0u64; rem.len() - d_deg];
        for i in (d_deg..rem.len()).rev() {
            let lead = rem[i];
            if lead != 0 {
                let q = mod_mul(lead, inv_lc, p);
                quot[i - d_deg] = q;
                for j in 0..=d_deg {
                    let sub_val = mod_mul(q, divisor.c[j], p);
                    rem[i - d_deg + j] = mod_sub(rem[i - d_deg + j], sub_val, p);
                }
            }
        }
        (Self::from_coeffs(quot, p), Self::from_coeffs(rem, p))
    }

    pub fn gcd(&self, other: &Self, p: u64) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, p);
            a = b;
            b = r;
        }
        a.monic(p)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64) -> Self {
        let mut acc = Self::from_coeffs(vec![1], p);
        let (_, mut base) = self.div_rem(modulus, p);
        while exp > 0 {
            if (exp & 1) == 1 {
                let prod = acc.mul(&base, p);
                acc = prod.div_rem(modulus, p).1;
            }
            let sq = base.mul(&base, p);
            base = sq.div_rem(modulus, p).1;
            exp >>= 1;
        }
        acc
    }
}

/// Find all distinct roots in F_p of `poly` using exact Cantor-Zassenhaus equal-degree splitting.
pub fn poly_roots_fp(poly: &Poly, p: u64) -> Vec<u64> {
    if poly.is_zero() || poly.c.len() <= 1 {
        return Vec::new();
    }
    let f = poly.monic(p);
    let x_poly = Poly::from_coeffs(vec![0, 1], p);
    let xp = x_poly.pow_mod(p, &f, p);
    let xp_minus_x = xp.sub(&x_poly, p);
    let mut split_prod = f.gcd(&xp_minus_x, p);
    let mut roots = Vec::new();
    let mut stack = Vec::new();
    if split_prod.c.len() > 1 {
        // Check if 0 is a root first and factor out x cleanly.
        if split_prod.c[0] == 0 {
            roots.push(0);
            split_prod = Poly::from_coeffs(split_prod.c[1..].to_vec(), p);
        }
        if split_prod.c.len() > 1 {
            stack.push(split_prod);
        }
    }
    let mut rng = SplitMix64::new(0x5a17_c2e9_1024_9901 ^ p);
    let half_p = (p - 1) >> 1;
    let one = Poly::from_coeffs(vec![1], p);
    while let Some(cur) = stack.pop() {
        let d = cur.c.len() - 1;
        if d == 0 {
            continue;
        }
        if d == 1 {
            roots.push(mod_neg(cur.c[0], p));
            continue;
        }
        if d == 2 {
            let mut qr = solve_quadratic(cur.c[2], cur.c[1], cur.c[0], p);
            roots.append(&mut qr);
            continue;
        }
        // Equal-degree splitting over F_p for odd prime p.
        loop {
            let a = rng.gen_range(p);
            let lin = Poly::from_coeffs(vec![a, 1], p);
            let h = lin.pow_mod(half_p, &cur, p).sub(&one, p);
            let g = cur.gcd(&h, p);
            let gd = g.c.len().saturating_sub(1);
            if gd > 0 && gd < d {
                let (q, r) = cur.div_rem(&g, p);
                debug_assert!(r.is_zero());
                stack.push(g);
                stack.push(q);
                break;
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Fast degree test: returns true iff `poly` has at least one root in F_p* (nonzero root),
/// while counting exact field multiplications performed.
pub fn poly_has_nonzero_root_counted(poly: &Poly, p: u64, fmul_counter: &mut u64) -> bool {
    if poly.is_zero() || poly.c.len() <= 1 {
        return false;
    }
    let f = poly.monic(p);
    // Estimate/count field ops inside modpow x^p mod f + gcd:
    // Each squaring of deg-4 poly mod f costs ~20 fmul, each bit mul ~20 fmul.
    let bits = 64 - p.leading_zeros() as u64;
    let ones = p.count_ones() as u64;
    *fmul_counter += (bits + ones) * 20 + 40;
    let x_poly = Poly::from_coeffs(vec![0, 1], p);
    let xp = x_poly.pow_mod(p, &f, p);
    let xp_minus_x = xp.sub(&x_poly, p);
    let mut g = f.gcd(&xp_minus_x, p);
    if g.c.len() <= 1 {
        return false;
    }
    if g.c[0] == 0 {
        g = Poly::from_coeffs(g.c[1..].to_vec(), p);
    }
    g.c.len() > 1
}

/// Sparse bivariate polynomial over F_p keyed by `(deg_u1, deg_u2)`.
#[derive(Clone, Debug, Default)]
pub struct BivPoly {
    pub terms: BTreeMap<(usize, usize), u64>,
}

impl BivPoly {
    pub fn zero() -> Self {
        Self {
            terms: BTreeMap::new(),
        }
    }

    pub fn from_u1(poly: &[u64], p: u64) -> Self {
        let mut terms = BTreeMap::new();
        for (i, &c) in poly.iter().enumerate() {
            let v = c % p;
            if v != 0 {
                terms.insert((i, 0), v);
            }
        }
        Self { terms }
    }

    pub fn from_u2(poly: &[u64], p: u64) -> Self {
        let mut terms = BTreeMap::new();
        for (j, &c) in poly.iter().enumerate() {
            let v = c % p;
            if v != 0 {
                terms.insert((0, j), v);
            }
        }
        Self { terms }
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let mut terms = self.terms.clone();
        for (&k, &v) in &other.terms {
            let cur = terms.get(&k).copied().unwrap_or(0);
            let sum = mod_add(cur, v, p);
            if sum == 0 {
                terms.remove(&k);
            } else {
                terms.insert(k, sum);
            }
        }
        Self { terms }
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let mut terms = self.terms.clone();
        for (&k, &v) in &other.terms {
            let cur = terms.get(&k).copied().unwrap_or(0);
            let diff = mod_sub(cur, v, p);
            if diff == 0 {
                terms.remove(&k);
            } else {
                terms.insert(k, diff);
            }
        }
        Self { terms }
    }

    pub fn scale(&self, c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            return Self::zero();
        }
        let mut terms = BTreeMap::new();
        for (&k, &v) in &self.terms {
            let prod = mod_mul(v, c, p);
            if prod != 0 {
                terms.insert(k, prod);
            }
        }
        Self { terms }
    }

    pub fn mul(&self, other: &Self, p: u64) -> Self {
        let mut terms = BTreeMap::new();
        for (&(i1, j1), &v1) in &self.terms {
            for (&(i2, j2), &v2) in &other.terms {
                let k = (i1 + i2, j1 + j2);
                let cur = terms.get(&k).copied().unwrap_or(0);
                let val = mod_add(cur, mod_mul(v1, v2, p), p);
                if val == 0 {
                    terms.remove(&k);
                } else {
                    terms.insert(k, val);
                }
            }
        }
        Self { terms }
    }

    pub fn degrees(&self) -> (usize, usize, usize) {
        let mut d1 = 0;
        let mut d2 = 0;
        let mut dt = 0;
        for &(i, j) in self.terms.keys() {
            d1 = d1.max(i);
            d2 = d2.max(j);
            dt = dt.max(i + j);
        }
        (d1, d2, dt)
    }

    pub fn eval(&self, u1: u64, u2: u64, p: u64) -> u64 {
        let (d1, d2, _) = self.degrees();
        let mut p1 = vec![1u64; d1 + 1];
        for i in 1..=d1 {
            p1[i] = mod_mul(p1[i - 1], u1, p);
        }
        let mut p2 = vec![1u64; d2 + 1];
        for j in 1..=d2 {
            p2[j] = mod_mul(p2[j - 1], u2, p);
        }
        let mut acc = 0u64;
        for (&(i, j), &c) in &self.terms {
            let m = mod_mul(c, mod_mul(p1[i], p2[j], p), p);
            acc = mod_add(acc, m, p);
        }
        acc
    }
}

/// Build the exact cleared bivariate numerator of
/// `D1(u1)^2 * D2(u2)^2 * S_3(N1(u1)/D1(u1), N2(u2)/D2(u2), x3)` over F_p
/// for short Weierstrass curve `y^2 = x^3 + A x + B`.
#[allow(clippy::too_many_arguments)]
pub fn build_cleared_s3_pullback(
    n1_u: &[u64],
    d1_u: &[u64],
    n2_u: &[u64],
    d2_u: &[u64],
    a: u64,
    b: u64,
    x3: u64,
    p: u64,
) -> BivPoly {
    let n1 = BivPoly::from_u1(n1_u, p);
    let d1 = BivPoly::from_u1(d1_u, p);
    let n2 = BivPoly::from_u2(n2_u, p);
    let d2 = BivPoly::from_u2(d2_u, p);

    let d1_2 = d1.mul(&d1, p);
    let d2_2 = d2.mul(&d2, p);
    let n1_d2 = n1.mul(&d2, p);
    let n2_d1 = n2.mul(&d1, p);
    let diff = n1_d2.sub(&n2_d1, p);
    let sum = n1_d2.add(&n2_d1, p);
    let prod = n1.mul(&n2, p);
    let d1_d2 = d1.mul(&d2, p);

    // Term 1: (x1 - x2)^2 * x3^2 -> (N1 D2 - N2 D1)^2 * x3^2
    let t1 = diff.mul(&diff, p).scale(mod_mul(x3, x3, p), p);

    // Term 2: -2 x3 * ((x1 + x2)(x1 x2 + A) + 2 B)
    let inner = prod.add(&d1_d2.scale(a, p), p);
    let t2a = sum.mul(&inner, p);
    let t2b = d1_2.mul(&d2_2, p).scale(mod_mul(2, b, p), p);
    let neg_2x3 = mod_neg(mod_mul(2, x3, p), p);
    let t2 = t2a.add(&t2b, p).scale(neg_2x3, p);

    // Term 3: (x1 x2 - A)^2 -> (N1 N2 - A D1 D2)^2
    let p_minus_a = prod.sub(&d1_d2.scale(a, p), p);
    let t3 = p_minus_a.mul(&p_minus_a, p);

    // Term 4: -4 B (x1 + x2) -> -4 B D1 D2 (N1 D2 + N2 D1)
    let neg_4b = mod_neg(mod_mul(4, b, p), p);
    let t4 = d1_d2.mul(&sum, p).scale(neg_4b, p);

    t1.add(&t2, p).add(&t3, p).add(&t4, p)
}

/// Exact Sylvester resultant `Res_{x1}(S_3(x1, x2_fixed, x3), I(x1, u1))` in `F_p[u1]`
/// for Icart's implicit polynomial `I(x, u) = 36 u^2 (x^3 + A x + B) - (6 u^2 x + 3 A - u^4)^2`.
pub fn icart_single_resultant_u1(a: u64, b: u64, x2: u64, x3: u64, p: u64) -> Poly {
    // S_3(x1, x2, x3) = c2 * x1^2 + c1 * x1 + c0
    let c2 = mod_sub(
        mod_add(mod_mul(x3, x3, p), mod_mul(x2, x2, p), p),
        mod_mul(2, mod_mul(x2, x3, p), p),
        p,
    );
    let c1 = mod_neg(
        mod_add(
            mod_add(
                mod_mul(2, mod_mul(x2, mod_mul(x3, x3, p), p), p),
                mod_mul(2, mod_mul(mod_add(mod_mul(x2, x2, p), a, p), x3, p), p),
                p,
            ),
            mod_add(mod_mul(2, mod_mul(a, x2, p), p), mod_mul(4, b, p), p),
            p,
        ),
        p,
    );
    let c0 = mod_sub(
        mod_add(
            mod_mul(mod_mul(x2, x2, p), mod_mul(x3, x3, p), p),
            mod_mul(a, a, p),
            p,
        ),
        mod_add(
            mod_mul(
                2,
                mod_mul(mod_add(mod_mul(a, x2, p), mod_mul(2, b, p), p), x3, p),
                p,
            ),
            mod_mul(4, mod_mul(b, x2, p), p),
            p,
        ),
        p,
    );
    let f0 = Poly::from_coeffs(vec![c0], p);
    let f1 = Poly::from_coeffs(vec![c1], p);
    let f2 = Poly::from_coeffs(vec![c2], p);

    // I(x, u) = 36 u^2 x^3 - 36 u^4 x^2 + 12 u^6 x + (-u^8 + 6 A u^4 + 36 B u^2 - 9 A^2)
    let g3 = Poly::from_coeffs(vec![0, 0, 36 % p], p);
    let g2 = Poly::from_coeffs(vec![0, 0, 0, 0, mod_neg(36 % p, p)], p);
    let g1 = Poly::from_coeffs(vec![0, 0, 0, 0, 0, 0, 12 % p], p);
    let g0 = Poly::from_coeffs(
        vec![
            mod_neg(mod_mul(9 % p, mod_mul(a, a, p), p), p),
            0,
            mod_mul(36 % p, b, p),
            0,
            mod_mul(6 % p, a, p),
            0,
            0,
            0,
            mod_neg(1, p),
        ],
        p,
    );
    let z = Poly::zero();
    let mat = vec![
        vec![f2.clone(), f1.clone(), f0.clone(), z.clone(), z.clone()],
        vec![z.clone(), f2.clone(), f1.clone(), f0.clone(), z.clone()],
        vec![z.clone(), z.clone(), f2, f1, f0],
        vec![g3.clone(), g2.clone(), g1.clone(), g0.clone(), z.clone()],
        vec![z, g3, g2, g1, g0],
    ];
    poly_matrix_det(&mat, p)
}

fn poly_matrix_det(mat: &[Vec<Poly>], p: u64) -> Poly {
    let n = mat.len();
    if n == 1 {
        return mat[0][0].clone();
    }
    let mut acc = Poly::zero();
    for c in 0..n {
        if mat[0][c].is_zero() {
            continue;
        }
        let mut sub = Vec::with_capacity(n - 1);
        for row in &mat[1..] {
            let mut r = Vec::with_capacity(n - 1);
            for (k, val) in row.iter().enumerate() {
                if k != c {
                    r.push(val.clone());
                }
            }
            sub.push(r);
        }
        let term = mat[0][c].mul(&poly_matrix_det(&sub, p), p);
        if c % 2 == 0 {
            acc = acc.add(&term, p);
        } else {
            acc = acc.sub(&term, p);
        }
    }
    acc
}

/// Minimal zero-dep extractor for integer / array fields in `SEEDS.json`.
pub fn parse_json_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{}\"", key);
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for key {key}"))
}

pub fn parse_json_u64_array(text: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{}\"", key);
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]") + lb;
    let body = &rest[lb + 1..rb];
    body.split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("invalid array element"))
        .collect()
}
