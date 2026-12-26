#![forbid(unsafe_code)]

use std::collections::HashMap;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG (splitmix64-v1)
// ============================================================================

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
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        for _ in 0..1024 {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
        self.next_u64() % bound
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

// ============================================================================
// 2. Exact Prime-Field Arithmetic (u64 / u128)
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    let p128 = p as u128;
    (if s >= p128 { s - p128 } else { s }) as u64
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
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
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

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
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

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    // Deterministic bases for all 64-bit integers.
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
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

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while z < p && mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    for _ in 0..128 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while i < m && tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    None
}

/// Find a primitive cube root of unity zeta3 in F_p* (zeta3^2 + zeta3 + 1 == 0 mod p).
pub fn primitive_cube_root(p: u64) -> Option<u64> {
    if p % 3 != 1 {
        return None;
    }
    let exp = (p - 1) / 3;
    for g in 2..p.min(10_000) {
        let z = mod_pow(g, exp, p);
        if z != 1 && mod_mul(z, z, p) != 1 && mod_pow(z, 3, p) == 1 {
            return Some(z);
        }
    }
    None
}

// ============================================================================
// 3. Prime-Order Elliptic Curves E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
    pub is_j0: bool,
    pub zeta3: Option<u64>,
    pub cm_lambda: Option<u64>,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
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

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    return self.double(p1);
                }
                let dy = mod_sub(y2, y1, self.p);
                let dx = mod_sub(x2, x1, self.p);
                let inv_dx = mod_inv(dx, self.p).expect("prime p and x1 != x2");
                let lam = mod_mul(dy, inv_dx, self.p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mod_mul(x, x, self.p);
                let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
                let den = mod_add(y, y, self.p);
                let inv_den = mod_inv(den, self.p).expect("prime p and y != 0");
                let lam = mod_mul(num, inv_den, self.p);
                let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x, x, self.p), self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, self.p), self.p), y, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, pt: Point) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    pub fn phi_j0(&self, pt: Point) -> Point {
        let z = self.zeta3.expect("curve is not j=0");
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(mod_mul(z, x, self.p), y),
        }
    }
}

fn raw_add(p: u64, a: u64, p1: Point, p2: Point) -> Point {
    match (p1, p2) {
        (Point::Inf, q) => q,
        (q, Point::Inf) => q,
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            if x1 == x2 {
                if mod_add(y1, y2, p) == 0 {
                    return Point::Inf;
                }
                return raw_double(p, a, p1);
            }
            let dy = mod_sub(y2, y1, p);
            let dx = mod_sub(x2, x1, p);
            let inv_dx = mod_inv(dx, p).unwrap();
            let lam = mod_mul(dy, inv_dx, p);
            let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
            Point::Affine(x3, y3)
        }
    }
}

fn raw_double(p: u64, a: u64, pt: Point) -> Point {
    match pt {
        Point::Inf => Point::Inf,
        Point::Affine(x, y) => {
            if y == 0 {
                return Point::Inf;
            }
            let x2 = mod_mul(x, x, p);
            let num = mod_add(mod_mul(3, x2, p), a, p);
            let den = mod_add(y, y, p);
            let inv_den = mod_inv(den, p).unwrap();
            let lam = mod_mul(num, inv_den, p);
            let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x, x, p), p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, p), p), y, p);
            Point::Affine(x3, y3)
        }
    }
}

fn raw_neg(p: u64, pt: Point) -> Point {
    match pt {
        Point::Inf => Point::Inf,
        Point::Affine(x, y) => {
            if y == 0 {
                Point::Affine(x, 0)
            } else {
                Point::Affine(x, p - y)
            }
        }
    }
}

fn raw_scalar_mul(p: u64, a: u64, mut k: u64, pt: Point) -> Point {
    let mut acc = Point::Inf;
    let mut base = pt;
    while k > 0 {
        if (k & 1) == 1 {
            acc = raw_add(p, a, acc, base);
        }
        base = raw_double(p, a, base);
        k >>= 1;
    }
    acc
}

fn random_point(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Point> {
    for _ in 0..256 {
        let x = rng.gen_range(p);
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = mod_sqrt(rhs, p) {
            if y != 0 {
                return Some(Point::Affine(x, y));
            }
        }
    }
    None
}

/// Find a prime group order N in the Hasse interval (p+1 - 2*sqrt(p), p+1 + 2*sqrt(p))
/// using BSGS on a single point P. By Hasse's theorem, for p >= 37, a prime N in the
/// Hasse interval satisfying [N]P = O with P != O uniquely certifies #E(F_p) = N.
fn bsgs_prime_order(p: u64, a: u64, pt: Point) -> Option<u64> {
    if p < 37 || pt == Point::Inf {
        return None;
    }
    let hasse_half = (2.0 * (p as f64).sqrt()).floor() as u64;
    let low = (p + 1).saturating_sub(hasse_half);
    let high = p + 1 + hasse_half;
    let width = high - low + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: (-j)*P for j in 0..m, so [low + i*m]P == [-j]P => [low + i*m + j]P == O
    let neg_pt = raw_neg(p, pt);
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = raw_add(p, a, cur, neg_pt);
    }
    // Giant steps: start at low*P, step by +m*P = -cur
    let step = raw_neg(p, cur);
    let mut gamma = raw_scalar_mul(p, a, low, pt);
    let max_i = width / m + 2;
    for i in 0..=max_i {
        if let Some(&j) = table.get(&gamma) {
            let cand = low + i * m + j;
            if cand >= low
                && cand <= high
                && cand != p
                && is_prime_u64(cand)
                && raw_scalar_mul(p, a, cand, pt) == Point::Inf
            {
                return Some(cand);
            }
        }
        gamma = raw_add(p, a, gamma, step);
    }
    None
}

pub fn random_prime_bits(bits: u32, mod3_eq1: bool, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = lo;
    for _ in 0..200_000 {
        let mut cand = (lo + rng.gen_range(span)) | 1;
        if mod3_eq1 {
            let rem = cand % 6;
            if rem != 1 {
                cand = cand.wrapping_sub(rem).wrapping_add(7);
                if cand >= (1u64 << bits) {
                    cand -= 6;
                }
            }
        }
        if cand >= lo
            && cand < (1u64 << bits)
            && is_prime_u64(cand)
            && (!mod3_eq1 || cand % 3 == 1)
        {
            return cand;
        }
    }
    panic!("failed to sample prime of {bits} bits");
}

pub fn generate_generic_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    for _ in 0..50_000 {
        let p = random_prime_bits(bits, false, rng);
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let disc = mod_add(
                mod_mul(4, mod_mul(mod_mul(a, a, p), a, p), p),
                mod_mul(27, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            if let Some(pt) = random_point(p, a, b, rng) {
                if let Some(order) = bsgs_prime_order(p, a, pt) {
                    let c = Curve {
                        p,
                        a,
                        b,
                        order,
                        gen: pt,
                        is_j0: false,
                        zeta3: None,
                        cm_lambda: None,
                    };
                    debug_assert!(c.is_on_curve(pt));
                    debug_assert_eq!(c.scalar_mul(order, pt), Point::Inf);
                    return c;
                }
            }
        }
    }
    panic!("failed to generate generic prime-order curve of {bits} bits");
}

pub fn generate_j0_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    for _ in 0..50_000 {
        let p = random_prime_bits(bits, true, rng);
        let zeta3 = match primitive_cube_root(p) {
            Some(z) => z,
            None => continue,
        };
        for _ in 0..24 {
            let b = 1 + rng.gen_range(p - 1);
            if let Some(pt) = random_point(p, 0, b, rng) {
                if let Some(order) = bsgs_prime_order(p, 0, pt) {
                    if order % 3 != 1 {
                        continue;
                    }
                    let lam1 = match primitive_cube_root(order) {
                        Some(l) => l,
                        None => continue,
                    };
                    let lam2 = order - 1 - lam1;
                    let phi_p = match pt {
                        Point::Affine(x, y) => Point::Affine(mod_mul(zeta3, x, p), y),
                        Point::Inf => unreachable!(),
                    };
                    let cm_lambda = if raw_scalar_mul(p, 0, lam1, pt) == phi_p {
                        lam1
                    } else if raw_scalar_mul(p, 0, lam2, pt) == phi_p {
                        lam2
                    } else {
                        continue;
                    };
                    let c = Curve {
                        p,
                        a: 0,
                        b,
                        order,
                        gen: pt,
                        is_j0: true,
                        zeta3: Some(zeta3),
                        cm_lambda: Some(cm_lambda),
                    };
                    debug_assert_eq!(c.scalar_mul(cm_lambda, pt), c.phi_j0(pt));
                    return c;
                }
            }
        }
    }
    panic!("failed to generate j=0 prime-order curve of {bits} bits");
}

// ============================================================================
// 4. Univariate Polynomial Arithmetic over F_p
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            Self::zero()
        } else {
            Self { coeffs: vec![c] }
        }
    }

    pub fn from_vec(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn trim(&mut self) {
        while self.coeffs.last() == Some(&0) {
            self.coeffs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn lc(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        if p < (1u64 << 31) {
            for &c in self.coeffs.iter().rev() {
                acc = (acc * x + c) % p;
            }
        } else {
            for &c in self.coeffs.iter().rev() {
                acc = mod_add(mod_mul(acc, x, p), c, p);
            }
        }
        acc
    }

    pub fn scale(&self, s: u64, p: u64) -> Self {
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let coeffs = self.coeffs.iter().map(|&c| mod_mul(c, s, p)).collect();
        Self { coeffs }
    }

    pub fn make_monic(&self, p: u64) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv = mod_inv(self.lc(), p).expect("nonzero lc over prime field");
        self.scale(inv, p)
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = mod_add(a, b, p);
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = mod_sub(a, b, p);
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    pub fn mul(&self, other: &Self, p: u64) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, p), p);
            }
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    pub fn div_rem(&self, divisor: &Self, p: u64) -> (Self, Self) {
        assert!(!divisor.is_zero(), "polynomial division by zero");
        let mut rem = self.coeffs.clone();
        while rem.last() == Some(&0) {
            rem.pop();
        }
        let d_deg = divisor.coeffs.len() - 1;
        if rem.len() < divisor.coeffs.len() {
            return (Self::zero(), Self { coeffs: rem });
        }
        let inv_lc = mod_inv(divisor.lc(), p).expect("nonzero divisor lc");
        let q_len = rem.len() - d_deg;
        let mut q = vec![0u64; q_len];
        for i in (d_deg..rem.len()).rev() {
            let coeff = rem[i];
            if coeff == 0 {
                continue;
            }
            let factor = mod_mul(coeff, inv_lc, p);
            let shift = i - d_deg;
            q[shift] = factor;
            for j in 0..=d_deg {
                let sub_val = mod_mul(factor, divisor.coeffs[j], p);
                rem[shift + j] = mod_sub(rem[shift + j], sub_val, p);
            }
        }
        let mut q_poly = Self { coeffs: q };
        q_poly.trim();
        let mut r_poly = Self { coeffs: rem };
        r_poly.trim();
        (q_poly, r_poly)
    }

    pub fn gcd(a: &Self, b: &Self, p: u64) -> Self {
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let (_, r) = x.div_rem(&y, p);
            x = y;
            y = r;
        }
        x.make_monic(p)
    }
}

// ============================================================================
// 5. Exact Cauchy / Pade Rational-Function Reconstruction over F_p
// ============================================================================

#[derive(Clone, Debug)]
pub struct PadeFit {
    pub u: Poly,
    pub v: Poly,
    pub deg_u: Option<usize>,
    pub deg_v: Option<usize>,
    pub gcd_deg: usize,
    pub rank: usize,
    pub nullity: usize,
    pub valid_denominator: bool,
}

/// Solve homogeneous system A(x_i) - z_i B(x_i) == 0 (mod p) for deg A <= d, deg B <= d.
/// Reduces (A, B) by gcd(A, B) to minimal reduced form u/v with v monic.
pub fn pade_reconstruct_linear(pts: &[(u64, u64)], d: usize, p: u64) -> Option<PadeFit> {
    let m = pts.len();
    let cols = 2 * d + 2;
    let mut mat = vec![0u64; m * cols];
    for (row_idx, &(xi, zi)) in pts.iter().enumerate() {
        let row = &mut mat[row_idx * cols..(row_idx + 1) * cols];
        let mut xp = 1u64;
        for c in 0..=d {
            row[c] = xp;
            let neg_z_xp = if zi == 0 || xp == 0 {
                0
            } else {
                p - mod_mul(zi, xp, p)
            };
            row[d + 1 + c] = neg_z_xp;
            xp = mod_mul(xp, xi, p);
        }
    }

    // Exact Gaussian elimination to RREF over F_p.
    let mut pivot_cols: Vec<usize> = Vec::with_capacity(cols);
    let mut pivot_row = 0usize;
    for col in 0..cols {
        if pivot_row >= m {
            break;
        }
        let mut found = None;
        for r in pivot_row..m {
            if mat[r * cols + col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(r_piv) = found else {
            continue;
        };
        if r_piv != pivot_row {
            for c in col..cols {
                mat.swap(pivot_row * cols + c, r_piv * cols + c);
            }
        }
        let inv_p = mod_inv(mat[pivot_row * cols + col], p).unwrap();
        for c in col..cols {
            mat[pivot_row * cols + c] = mod_mul(mat[pivot_row * cols + c], inv_p, p);
        }
        // Eliminate all other rows to get RREF directly.
        for r in 0..m {
            if r == pivot_row {
                continue;
            }
            let factor = mat[r * cols + col];
            if factor == 0 {
                continue;
            }
            for c in col..cols {
                let prod = mod_mul(factor, mat[pivot_row * cols + c], p);
                mat[r * cols + c] = mod_sub(mat[r * cols + c], prod, p);
            }
        }
        pivot_cols.push(col);
        pivot_row += 1;
    }

    let rank = pivot_cols.len();
    let nullity = cols - rank;
    if nullity == 0 {
        return None;
    }

    // Find the last free column so that B is preferentially nonzero.
    let mut is_pivot = vec![false; cols];
    for &pc in &pivot_cols {
        is_pivot[pc] = true;
    }
    let free_col = (0..cols).rev().find(|&c| !is_pivot[c]).unwrap();

    let mut sol = vec![0u64; cols];
    sol[free_col] = 1;
    for (r_idx, &pc) in pivot_cols.iter().enumerate() {
        let entry = mat[r_idx * cols + free_col];
        sol[pc] = if entry == 0 { 0 } else { p - entry };
    }

    let a_poly = Poly::from_vec(sol[0..=d].to_vec(), p);
    let b_poly = Poly::from_vec(sol[d + 1..cols].to_vec(), p);
    let g = Poly::gcd(&a_poly, &b_poly, p);
    let gcd_deg = g.deg().unwrap_or(0);
    let (u_raw, rem_a) = a_poly.div_rem(&g, p);
    let (v_raw, rem_b) = b_poly.div_rem(&g, p);
    debug_assert!(rem_a.is_zero() && rem_b.is_zero());

    if v_raw.is_zero() {
        return Some(PadeFit {
            u: u_raw.make_monic(p),
            v: Poly::zero(),
            deg_u: u_raw.deg(),
            deg_v: None,
            gcd_deg,
            rank,
            nullity,
            valid_denominator: false,
        });
    }
    let inv_lc_v = mod_inv(v_raw.lc(), p).unwrap();
    let u = u_raw.scale(inv_lc_v, p);
    let v = v_raw.scale(inv_lc_v, p);
    let deg_u = u.deg();
    let deg_v = v.deg();
    Some(PadeFit {
        u,
        v,
        deg_u,
        deg_v,
        gcd_deg,
        rank,
        nullity,
        valid_denominator: true,
    })
}

/// Evaluate whether u(x) / v(x) == z (mod p) with v(x) != 0 (no inversion needed).
#[inline]
pub fn rational_matches(u: &Poly, v: &Poly, x: u64, z: u64, p: u64) -> bool {
    let vx = v.eval(x, p);
    if vx == 0 {
        return false;
    }
    let ux = u.eval(x, p);
    ux == mod_mul(z, vx, p)
}

// ============================================================================
// 6. Fast Exact Minimal Rational-Degree D_min(f) via Lagrange + EEA
// ============================================================================

/// Precomputed curve abscissa table for O(m^2) lazy-accumulated Lagrange interpolation
/// on small-field (p < 2^15) curves in Panel 2A.
pub struct CurveInterpPrecomp {
    pub p: u64,
    pub m: usize,
    pub xs: Vec<u64>,
    pub modulus_poly: Poly,
    pub bary_weights: Vec<u64>,
    /// Row-major m x m matrix where row i holds coefficients of M(x)/(x - xs[i]).
    pub basis_q: Vec<u32>,
}

impl CurveInterpPrecomp {
    pub fn build(curve: &Curve) -> Self {
        let p = curve.p;
        let m = ((curve.order - 1) / 2) as usize;
        let mut xs = Vec::with_capacity(m);
        let mut cur = curve.gen;
        for _ in 0..m {
            match cur {
                Point::Affine(x, _) => xs.push(x),
                Point::Inf => panic!("unexpected Inf for i <= (N-1)/2"),
            }
            cur = curve.add(cur, curve.gen);
        }
        // Build M(x) = prod_{i=0}^{m-1} (x - xs[i])
        let mut mod_c = vec![0u64; m + 1];
        mod_c[0] = 1;
        for (k, &xi) in xs.iter().enumerate() {
            let neg_xi = if xi == 0 { 0 } else { p - xi };
            // Multiply current degree-k poly by (x - xi)
            for j in (1..=k + 1).rev() {
                let shifted = mod_c[j - 1];
                let scaled = mod_mul(mod_c[j], neg_xi, p);
                mod_c[j] = mod_add(shifted, scaled, p);
            }
            mod_c[0] = mod_mul(mod_c[0], neg_xi, p);
        }
        let modulus_poly = Poly::from_vec(mod_c.clone(), p);
        debug_assert_eq!(modulus_poly.deg(), Some(m));

        // Derivative M'(x) and barycentric weights w_i = 1 / M'(xs[i])
        let mut deriv_c = vec![0u64; m];
        for (j, slot) in deriv_c.iter_mut().enumerate() {
            *slot = mod_mul((j + 1) as u64 % p, mod_c[j + 1], p);
        }
        let deriv_poly = Poly::from_vec(deriv_c, p);
        let mut bary_weights = Vec::with_capacity(m);
        for &xi in &xs {
            let dval = deriv_poly.eval(xi, p);
            bary_weights.push(mod_inv(dval, p).expect("distinct abscissas => M'(xi) != 0"));
        }

        // Precompute Q_i(x) = M(x) / (x - xs[i]) by synthetic division (from top down).
        // Stored transposed [j * m + i] so computing coeff j of I(x) is a contiguous dot product!
        let mut basis_q = vec![0u32; m * m];
        for (i, &xi) in xs.iter().enumerate() {
            let mut prev = mod_c[m]; // = 1
            for j in (0..m).rev() {
                basis_q[j * m + i] = prev as u32;
                if j > 0 {
                    prev = mod_add(mod_c[j], mod_mul(prev, xi, p), p);
                }
            }
        }

        Self {
            p,
            m,
            xs,
            modulus_poly,
            bary_weights,
            basis_q,
        }
    }

    /// Compute the exact Lagrange interpolating polynomial I(x) of degree < m for zs[0..m].
    pub fn lagrange_interpolate(&self, zs: &[u64]) -> Poly {
        debug_assert_eq!(zs.len(), self.m);
        let p = self.p;
        let m = self.m;
        let mut cw = vec![0u64; m];
        for i in 0..m {
            cw[i] = mod_mul(zs[i], self.bary_weights[i], p);
        }
        let mut coeffs = vec![0u64; m];
        // For p < 2^16 and m < 2^16, m * p^2 < 2^48 << 2^64, so lazy u64 accumulation never overflows!
        let can_lazy = (m as u128) * (p as u128) * (p as u128) < (u64::MAX as u128);
        if can_lazy {
            for (j, slot) in coeffs.iter_mut().enumerate() {
                let row = &self.basis_q[j * m..(j + 1) * m];
                let mut acc: u64 = 0;
                for i in 0..m {
                    acc += cw[i] * (row[i] as u64);
                }
                *slot = acc % p;
            }
        } else {
            for (j, slot) in coeffs.iter_mut().enumerate() {
                let row = &self.basis_q[j * m..(j + 1) * m];
                let mut acc: u128 = 0;
                for i in 0..m {
                    acc += (cw[i] as u128) * (row[i] as u128);
                }
                *slot = (acc % (p as u128)) as u64;
            }
        }
        Poly::from_vec(coeffs, p)
    }

    /// Compute the EXACT minimal reduced rational-function degree D_min(f) interpolating
    /// all m pairs (xs[i], zs[i]) with v(xs[i]) != 0, via the Extended Euclidean Algorithm
    /// on (M(x), I(x)), and constructively verify the witness (u, v) on all m points!
    pub fn exact_min_rational_degree(&self, zs: &[u64], verify_all_points: bool) -> (usize, bool) {
        let p = self.p;
        let m = self.m;
        let interp = self.lagrange_interpolate(zs);

        // Run Extended Euclidean Algorithm on (r_0 = M, r_1 = I), (t_0 = 0, t_1 = 1).
        // Fast inner loop using u64 arithmetic when p < 2^31.
        let mut rs: Vec<Poly> = Vec::with_capacity(m + 2);
        let mut ts: Vec<Poly> = Vec::with_capacity(m + 2);
        rs.push(self.modulus_poly.clone());
        rs.push(interp);
        ts.push(Poly::zero());
        ts.push(Poly::constant(1, p));

        let use_u64 = p < (1u64 << 31);
        while !rs.last().unwrap().is_zero() {
            let len = rs.len();
            let (q, r_next) = if use_u64 {
                poly_div_rem_fast(&rs[len - 2], &rs[len - 1], p)
            } else {
                rs[len - 2].div_rem(&rs[len - 1], p)
            };
            let qt = if use_u64 {
                poly_mul_fast(&q, &ts[len - 1], p)
            } else {
                q.mul(&ts[len - 1], p)
            };
            let t_next = ts[len - 2].sub(&qt, p);
            rs.push(r_next);
            ts.push(t_next);
        }
        // Now rs[last] == 0, and last >= 1.
        let last = rs.len() - 1;

        // Scan D = 0..m to find the exact minimal D for which a valid (u, v) exists.
        for d in 0..m {
            // Find unique idx in 0..last with deg(rs[idx]) > d >= deg(rs[idx+1]).
            // Since deg(rs) is strictly decreasing from m down to -inf, binary/linear search works.
            let mut idx = 0usize;
            while idx + 1 < last && rs[idx + 1].deg().is_some_and(|dg| dg > d) {
                idx += 1;
            }
            let r_a = &rs[idx + 1];
            let t_a = &ts[idx + 1];
            let deg_ta = t_a.deg().unwrap_or(0);

            // Condition 1: (r_a, t_a) itself has max(deg r_a, deg t_a) <= d and gcd(r_a, t_a) == 1.
            if deg_ta <= d {
                let g = Poly::gcd(r_a, t_a, p);
                if g.deg() == Some(0) {
                    let ok = if verify_all_points {
                        self.verify_witness(r_a, t_a, zs)
                    } else {
                        true
                    };
                    return (d, ok);
                }
            }

            // Condition 2: idx + 1 < last and deg(t_{idx+2}) <= d (equivalently m - deg(r_a) <= d).
            // Then (r_b + c * r_a, t_b + c * t_a) avoids all m roots of M for at least p - m > 0 scalars c.
            if idx + 1 < last {
                let r_b = &rs[idx + 2];
                let t_b = &ts[idx + 2];
                let deg_tb = t_b.deg().unwrap_or(0);
                if deg_tb <= d {
                    if !verify_all_points {
                        return (d, true);
                    }
                    // Construct explicit witness c in 0..p avoiding all m roots of M.
                    for c in 0..p {
                        let v_cand = t_b.add(&t_a.scale(c, p), p);
                        let mut all_nz = true;
                        for &xi in &self.xs {
                            if v_cand.eval(xi, p) == 0 {
                                all_nz = false;
                                break;
                            }
                        }
                        if all_nz {
                            let u_cand = r_b.add(&r_a.scale(c, p), p);
                            let ok = self.verify_witness(&u_cand, &v_cand, zs);
                            return (d, ok);
                        }
                    }
                    panic!("impossible: p > m guarantees valid c avoiding all roots of M");
                }
            }
        }
        panic!("D_min must be < m");
    }

    fn verify_witness(&self, u: &Poly, v: &Poly, zs: &[u64]) -> bool {
        let p = self.p;
        for (&xi, &zi) in self.xs.iter().zip(zs.iter()).take(self.m) {
            let vx = v.eval(xi, p);
            if vx == 0 {
                return false;
            }
            let ux = u.eval(xi, p);
            if ux != mod_mul(zi, vx, p) {
                return false;
            }
        }
        true
    }
}

fn poly_mul_fast(a: &Poly, b: &Poly, p: u64) -> Poly {
    if a.is_zero() || b.is_zero() {
        return Poly::zero();
    }
    let na = a.coeffs.len();
    let nb = b.coeffs.len();
    let mut out = vec![0u64; na + nb - 1];
    for i in 0..na {
        let ai = a.coeffs[i];
        if ai == 0 {
            continue;
        }
        for j in 0..nb {
            let prod = (ai * b.coeffs[j]) % p;
            let s = out[i + j] + prod;
            out[i + j] = if s >= p { s - p } else { s };
        }
    }
    let mut res = Poly { coeffs: out };
    res.trim();
    res
}

fn poly_div_rem_fast(a: &Poly, b: &Poly, p: u64) -> (Poly, Poly) {
    let mut rem = a.coeffs.clone();
    while rem.last() == Some(&0) {
        rem.pop();
    }
    let d_deg = b.coeffs.len() - 1;
    if rem.len() < b.coeffs.len() {
        return (Poly::zero(), Poly { coeffs: rem });
    }
    let inv_lc = mod_inv(b.lc(), p).unwrap();
    let q_len = rem.len() - d_deg;
    let mut q = vec![0u64; q_len];
    for i in (d_deg..rem.len()).rev() {
        let coeff = rem[i];
        if coeff == 0 {
            continue;
        }
        let factor = (coeff * inv_lc) % p;
        let shift = i - d_deg;
        q[shift] = factor;
        for j in 0..=d_deg {
            let sub_val = (factor * b.coeffs[j]) % p;
            let cur = rem[shift + j];
            rem[shift + j] = if cur >= sub_val {
                cur - sub_val
            } else {
                p - (sub_val - cur)
            };
        }
    }
    let mut q_poly = Poly { coeffs: q };
    q_poly.trim();
    let mut r_poly = Poly { coeffs: rem };
    r_poly.trim();
    (q_poly, r_poly)
}

// ============================================================================
// 7. Exact Minimal Eisenstein Lattice Norm for j=0 Curves (D = -3)
// ============================================================================

#[inline]
pub fn eisenstein_norm(a: i128, b: i128) -> u64 {
    let v = a * a - a * b + b * b;
    debug_assert!(v >= 0);
    v as u64
}

#[inline]
fn eisenstein_dot2(u: (i128, i128), v: (i128, i128)) -> i128 {
    2 * u.0 * v.0 - u.0 * v.1 - u.1 * v.0 + 2 * u.1 * v.1
}

/// Exact 2D Gauss-Lagrange reduction on {(a, b) : a + b*lambda == 0 (mod N)} in
/// the Eisenstein metric N(a, b) = a^2 - a*b + b^2, returning shortest representative
/// (a, b) with a + b*lambda == k (mod N) and its exact norm N_min(alpha_k).
pub fn exact_min_eisenstein_norm(k: u64, lambda: u64, order: u64) -> (i128, i128, u64) {
    let n = order as i128;
    let lam = lambda as i128;
    let mut v1 = (n, 0i128);
    let mut v2 = (-lam, 1i128);

    // 2D Gauss-Lagrange reduction in Eisenstein inner product
    for _ in 0..256 {
        let n1 = eisenstein_dot2(v1, v1);
        let n2 = eisenstein_dot2(v2, v2);
        if n2 < n1 {
            std::mem::swap(&mut v1, &mut v2);
        }
        let n1 = eisenstein_dot2(v1, v1);
        let dot = eisenstein_dot2(v1, v2);
        // Nearest integer mu = round(dot / n1)
        let mu = if dot >= 0 {
            (2 * dot + n1) / (2 * n1)
        } else {
            (2 * dot - n1) / (2 * n1)
        };
        if mu == 0 {
            break;
        }
        v2 = (v2.0 - mu * v1.0, v2.1 - mu * v1.1);
    }

    // Solve (k, 0) = alpha * v1 + beta * v2 over R
    let det = v1.0 * v2.1 - v1.1 * v2.0;
    assert_eq!(det.unsigned_abs() as u64, order);
    let k128 = k as i128;
    let alpha = (k128 * v2.1) as f64 / (det as f64);
    let beta = (-k128 * v1.1) as f64 / (det as f64);
    let c1 = alpha.round() as i128;
    let c2 = beta.round() as i128;

    let mut best = (k128, 0i128, eisenstein_norm(k128, 0));
    for d1 in (c1 - 2)..=(c1 + 2) {
        for d2 in (c2 - 2)..=(c2 + 2) {
            let a = k128 - d1 * v1.0 - d2 * v2.0;
            let b = -d1 * v1.1 - d2 * v2.1;
            let nm = eisenstein_norm(a, b);
            if nm < best.2 {
                best = (a, b, nm);
            }
        }
    }
    let check = (best.0 + best.1 * lam).rem_euclid(n) as u64;
    assert_eq!(check, k % order);
    best
}

// ============================================================================
// 8. Matched Cycle-Free W = 16 Pollard Rho Solver
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u32,
}

/// Honest cycle-free W=16 additive-walk Pollard rho: single continuous walk stopping
/// at the exact first collision (no hidden per-trail scalar_mul overhead).
pub fn pollard_rho_w16(
    curve: &Curve,
    q_pt: Point,
    width: usize,
    seed: u64,
) -> RhoResult {
    let n = curve.order;
    let sqrt_n = (n as f64).sqrt();
    let mut total_ops = 0u64;
    let max_steps = ((16.0 * sqrt_n) as u64).max(2000);

    for attempt in 0..32u32 {
        let mut rng = SplitMix64::new(
            seed.wrapping_add((attempt as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
        );
        let mut step_a = Vec::with_capacity(width);
        let mut step_b = Vec::with_capacity(width);
        let mut step_pt = Vec::with_capacity(width);
        for _ in 0..width {
            let a = 1 + rng.gen_range(n - 1);
            let b = 1 + rng.gen_range(n - 1);
            let pt = curve.add(curve.scalar_mul(a, curve.gen), curve.scalar_mul(b, q_pt));
            step_a.push(a);
            step_b.push(b);
            step_pt.push(pt);
        }

        let mut a = 1 + rng.gen_range(n - 1);
        let mut b = 1 + rng.gen_range(n - 1);
        let mut pt = curve.add(curve.scalar_mul(a, curve.gen), curve.scalar_mul(b, q_pt));

        let mut visited: HashMap<Point, (u64, u64)> = HashMap::with_capacity((2.0 * sqrt_n) as usize + 64);
        visited.insert(pt, (a, b));

        for _ in 0..max_steps {
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (x as usize) % width,
            };
            pt = curve.add(pt, step_pt[idx]);
            a = mod_add(a, step_a[idx], n);
            b = mod_add(b, step_b[idx], n);
            total_ops += 1;

            if let Some(&(prev_a, prev_b)) = visited.get(&pt) {
                let db = mod_sub(b, prev_b, n);
                if db != 0 {
                    let da = mod_sub(prev_a, a, n);
                    if let Some(inv_db) = mod_inv(db, n) {
                        let k_rec = mod_mul(da, inv_db, n);
                        if curve.scalar_mul(k_rec, curve.gen) == q_pt {
                            return RhoResult {
                                recovered_k: k_rec,
                                verified: true,
                                group_ops: total_ops,
                                restarts: attempt,
                            };
                        }
                    }
                }
                // Degenerate collision: restart with new walk table
                break;
            }
            visited.insert(pt, (a, b));
        }
    }

    RhoResult {
        recovered_k: 0,
        verified: false,
        group_ops: total_ops,
        restarts: 32,
    }
}

// ============================================================================
// 9. Helper: Free Lattes Evaluation Pairs (x([i]P), x([i]Q))
// ============================================================================

/// Generate M evaluation pairs (x([i]P), x([i]Q)) for i = start_i .. start_i + count.
pub fn generate_lattes_pairs(
    curve: &Curve,
    q_pt: Point,
    start_i: u64,
    count: usize,
) -> Vec<(u64, u64)> {
    let mut pairs = Vec::with_capacity(count);
    let mut p_cur = curve.scalar_mul(start_i, curve.gen);
    let mut q_cur = curve.scalar_mul(start_i, q_pt);
    for _ in 0..count {
        let xi = match p_cur {
            Point::Affine(x, _) => x,
            Point::Inf => panic!("Inf encountered in generate_lattes_pairs"),
        };
        let zi = match q_cur {
            Point::Affine(x, _) => x,
            Point::Inf => panic!("Inf encountered in generate_lattes_pairs (Q)"),
        };
        pairs.push((xi, zi));
        p_cur = curve.add(p_cur, curve.gen);
        q_cur = curve.add(q_cur, q_pt);
    }
    pairs
}

// ============================================================================
// 10. Unit Tests (strict bounded loops, < 3 s release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_field_and_poly_arithmetic() {
        let p = 1009u64;
        for a in [1u64, 2, 17, 500, 1008] {
            let inv = mod_inv(a, p).unwrap();
            assert_eq!(mod_mul(a, inv, p), 1);
        }
        let f = Poly::from_vec(vec![3, 2, 1], p); // (x + 1)^2 + 2
        let g = Poly::from_vec(vec![5, 1], p); // x + 5
        let h = Poly::from_vec(vec![7, 4, 1], p);
        let fg = f.mul(&g, p);
        let fh = f.mul(&h, p);
        let g_computed = Poly::gcd(&fg, &fh, p);
        assert_eq!(g_computed, f.make_monic(p));
    }

    #[test]
    fn test_pade_small_k_and_underdegree_sharpness() {
        let mut rng = SplitMix64::new(424242);
        let curve = generate_generic_prime_order_curve(16, &mut rng);
        for k in [2u64, 3, 4, 5] {
            let q_pt = curve.scalar_mul(k, curve.gen);
            let d = (k * k) as usize;
            let train = generate_lattes_pairs(&curve, q_pt, 1, 2 * d + 2);
            let fit = pade_reconstruct_linear(&train, d, curve.p).expect("exact recovery");
            assert!(fit.valid_denominator);
            assert_eq!(fit.deg_u, Some(d));
            assert_eq!(fit.deg_v, Some(d - 1));
            assert_eq!(fit.nullity, 1);

            let heldout = generate_lattes_pairs(&curve, q_pt, (2 * d + 3) as u64, 50);
            for &(x, z) in &heldout {
                assert!(rational_matches(&fit.u, &fit.v, x, z, curve.p));
            }

            // Under-degree sharpness: D = k^2 - 1 with M = 2D + 2 must have trivial kernel
            let d_under = d - 1;
            let train_under = &train[0..2 * d_under + 2];
            assert!(
                pade_reconstruct_linear(train_under, d_under, curve.p).is_none(),
                "under-degree D=k^2-1 should have trivial kernel"
            );
        }
    }

    #[test]
    fn test_pade_j0_small_norm_cm_endomorphism() {
        let mut rng = SplitMix64::new(777777);
        let curve = generate_j0_prime_order_curve(18, &mut rng);
        let lam = curve.cm_lambda.unwrap();
        let n = curve.order;
        for &(a, b, expected_deg) in &[(2i64, 1i64, 3usize), (0, 2, 4), (3, 1, 7), (0, 3, 9), (4, 1, 13)] {
            assert_eq!(eisenstein_norm(a as i128, b as i128) as usize, expected_deg);
            let k = ((a as i128 + (b as i128) * (lam as i128)).rem_euclid(n as i128)) as u64;
            let q_pt = curve.scalar_mul(k, curve.gen);
            let train = generate_lattes_pairs(&curve, q_pt, 1, 2 * expected_deg + 2);
            let fit = pade_reconstruct_linear(&train, expected_deg, curve.p).expect("CM recovery");
            assert!(fit.valid_denominator);
            assert_eq!(fit.deg_u, Some(expected_deg));
            assert_eq!(fit.deg_v, Some(expected_deg - 1));
            let heldout = generate_lattes_pairs(&curve, q_pt, (2 * expected_deg + 3) as u64, 50);
            for &(x, z) in &heldout {
                assert!(rational_matches(&fit.u, &fit.v, x, z, curve.p));
            }
        }
    }

    #[test]
    fn test_eea_dmin_crosscheck_vs_gaussian_elimination() {
        // Cross-check exact_min_rational_degree against direct brute-force Gaussian elimination
        // on a tiny prime-order curve (p ~ 53..73, m ~ 25..35).
        let mut rng = SplitMix64::new(987654);
        let curve = generate_generic_prime_order_curve(6, &mut rng);
        let pre = CurveInterpPrecomp::build(&curve);
        let m = pre.m;
        for k in [2u64, 3, curve.order / 2, curve.order / 3 + 1, curve.order - 5] {
            let q_pt = curve.scalar_mul(k, curve.gen);
            let pairs = generate_lattes_pairs(&curve, q_pt, 1, m);
            let zs: Vec<u64> = pairs.iter().map(|&(_, z)| z).collect();
            let (d_eea, verified) = pre.exact_min_rational_degree(&zs, true);
            assert!(verified, "EEA witness must interpolate all m points");

            // Verify no valid rational function of degree < d_eea exists via Gaussian elimination!
            if d_eea > 0 {
                let d_less = d_eea - 1;
                if let Some(fit) = pade_reconstruct_linear(&pairs, d_less, curve.p) {
                    // If linear system had a kernel vector (which can happen only when a common root
                    // makes it vanish on some xi, or if nullity >= 2), check if ANY kernel vector
                    // avoids all roots when nullity == 1!
                    if fit.nullity == 1 {
                        let all_match = pairs
                            .iter()
                            .all(|&(x, z)| rational_matches(&fit.u, &fit.v, x, z, curve.p));
                        assert!(
                            !all_match,
                            "Gaussian elimination found valid fit at d={d_less} < d_eea={d_eea} for k={k}, m={m}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn test_j0_dmin_equals_eisenstein_norm_in_incircle() {
        let mut rng = SplitMix64::new(1357911);
        let curve = generate_j0_prime_order_curve(10, &mut rng);
        let pre = CurveInterpPrecomp::build(&curve);
        let lam = curve.cm_lambda.unwrap();
        let ceiling = (curve.order - 1) / 4;
        let mut incircle_checked = 0usize;
        for _ in 0..10 {
            let k = 1 + rng.gen_range(curve.order - 1);
            let (_, _, norm_min) = exact_min_eisenstein_norm(k, lam, curve.order);
            let q_pt = curve.scalar_mul(k, curve.gen);
            let pairs = generate_lattes_pairs(&curve, q_pt, 1, pre.m);
            let zs: Vec<u64> = pairs.iter().map(|&(_, z)| z).collect();
            let (d_min, ok) = pre.exact_min_rational_degree(&zs, true);
            assert!(ok);
            if norm_min < ceiling {
                assert_eq!(d_min as u64, norm_min);
                incircle_checked += 1;
            }
        }
        assert!(incircle_checked >= 6);
    }

    #[test]
    fn test_pollard_rho_w16_verified() {
        let mut rng = SplitMix64::new(314159);
        let curve = generate_generic_prime_order_curve(15, &mut rng);
        for t in 0..4u64 {
            let k = 1 + rng.gen_range(curve.order - 1);
            let q_pt = curve.scalar_mul(k, curve.gen);
            let res = pollard_rho_w16(&curve, q_pt, 16, 1000 + t);
            assert!(res.verified);
            assert_eq!(res.recovered_k, k);
        }
    }
}
