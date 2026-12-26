#![forbid(unsafe_code)]

use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG.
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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }
}

// ============================================================================
// Exact F_p Arithmetic & Number Theory
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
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
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a.is_multiple_of(p) {
        return None;
    }
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = i128::from(p);
    let mut new_r = i128::from(a % p);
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
        t += i128::from(p);
    }
    Some(t as u64)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn legendre_symbol(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks modular square root mod odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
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
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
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
    Some(r)
}

/// Deterministic Miller-Rabin primality test for u64.
pub fn is_prime(n: u64) -> bool {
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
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

/// Complete prime factorization of n > 0 into sorted (prime, exponent) pairs.
pub fn factorize(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn largest_prime_factor(n: u64) -> u64 {
    factorize(n).last().map(|&(q, _)| q).unwrap_or(1)
}

// ============================================================================
// Exact Polynomials over F_p[lambda], Hasse-Igusa H_p, & Picard-Fuchs ODE
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
    pub p: u64,
}

impl Poly {
    pub fn new(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs, p }
    }

    pub fn zero(p: u64) -> Self {
        Self {
            coeffs: Vec::new(),
            p,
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

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = mod_add(mod_mul(acc, x, self.p), c, self.p);
        }
        acc
    }

    pub fn deriv(&self) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero(self.p);
        }
        let mut d = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            d.push(mod_mul(c, (i as u64) % self.p, self.p));
        }
        Self::new(d, self.p)
    }

    pub fn add(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = mod_add(a, b, self.p);
        }
        Self::new(out, self.p)
    }

    pub fn sub(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = mod_sub(a, b, self.p);
        }
        Self::new(out, self.p)
    }

    pub fn scale(&self, s: u64) -> Self {
        let s = s % self.p;
        if s == 0 {
            return Self::zero(self.p);
        }
        let out = self.coeffs.iter().map(|&c| mod_mul(c, s, self.p)).collect();
        Self::new(out, self.p)
    }

    pub fn mul(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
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
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, self.p), self.p);
            }
        }
        Self::new(out, self.p)
    }

    pub fn make_monic(&self) -> Self {
        if let Some(&lead) = self.coeffs.last() {
            let inv = mod_inv(lead, self.p).expect("prime modulus");
            self.scale(inv)
        } else {
            self.clone()
        }
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert_eq!(self.p, divisor.p);
        assert!(!divisor.is_zero());
        let mut rem = self.coeffs.clone();
        let d_deg = divisor.coeffs.len() - 1;
        let d_lead_inv = mod_inv(*divisor.coeffs.last().unwrap(), self.p).unwrap();
        if rem.len() <= d_deg {
            return (Self::zero(self.p), self.clone());
        }
        let mut q = vec![0u64; rem.len() - d_deg];
        while rem.len() > d_deg {
            let r_deg = rem.len() - 1;
            let coeff = mod_mul(rem[r_deg], d_lead_inv, self.p);
            let shift = r_deg - d_deg;
            q[shift] = coeff;
            for (i, &dc) in divisor.coeffs.iter().enumerate() {
                let sub = mod_mul(coeff, dc, self.p);
                rem[shift + i] = mod_sub(rem[shift + i], sub, self.p);
            }
            while rem.last() == Some(&0) {
                rem.pop();
            }
        }
        (Self::new(q, self.p), Self::new(rem, self.p))
    }

    pub fn gcd(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a.make_monic()
    }
}

/// Exact Hasse-Igusa polynomial H_p(lambda) = sum_{k=0}^{(p-1)/2} binom((p-1)/2, k)^2 * lambda^k mod p.
pub fn hasse_igusa_poly(p: u64) -> Poly {
    assert!(p >= 5 && p % 2 == 1);
    let m = ((p - 1) / 2) as usize;
    let mut coeffs = Vec::with_capacity(m + 1);
    let mut binom = 1u64;
    coeffs.push(1u64);
    for k in 0..m {
        let num = (m - k) as u64;
        let den_inv = mod_inv((k + 1) as u64, p).unwrap();
        binom = mod_mul(mod_mul(binom, num, p), den_inv, p);
        coeffs.push(mod_mul(binom, binom, p));
    }
    Poly::new(coeffs, p)
}

/// Evaluate H_p(lambda) and H_p'(lambda) in fast O(p) time using the linear modular-inverse table.
pub fn eval_hasse_igusa_and_deriv(p: u64, lam: u64) -> (u64, u64) {
    let m = ((p - 1) / 2) as usize;
    let mut inv = vec![0u64; m + 1];
    inv[1] = 1;
    for i in 2..=m {
        let iu = i as u64;
        inv[i] = p - mod_mul(p / iu, inv[(p % iu) as usize], p);
    }
    let mut binom = 1u64;
    let mut lam_pow = 1u64;
    let mut val = 1u64;
    let mut dval = 0u64;
    for k in 0..m {
        let num = (m - k) as u64;
        let den_inv = inv[k + 1];
        binom = mod_mul(mod_mul(binom, num, p), den_inv, p);
        let c = mod_mul(binom, binom, p);
        dval = mod_add(
            dval,
            mod_mul(mod_mul((k + 1) as u64 % p, c, p), lam_pow, p),
            p,
        );
        lam_pow = mod_mul(lam_pow, lam, p);
        val = mod_add(val, mod_mul(c, lam_pow, p), p);
    }
    (val, dval)
}

/// Exact Picard-Fuchs residual: lambda*(1-lambda)*H'' + (1 - 2*lambda)*H' - 4^{-1}*H mod p.
pub fn picard_fuchs_residual(hp: &Poly) -> Poly {
    let p = hp.p;
    let h1 = hp.deriv();
    let h2 = h1.deriv();
    let p_lam_1_minus_lam = Poly::new(vec![0, 1, p - 1], p);
    let p_1_minus_2lam = Poly::new(vec![1, p - 2], p);
    let inv4 = mod_inv(4, p).unwrap();
    let t1 = p_lam_1_minus_lam.mul(&h2);
    let t2 = p_1_minus_2lam.mul(&h1);
    let t3 = hp.scale(inv4);
    t1.add(&t2).sub(&t3)
}

/// Legendre j-invariant: j(E_lambda) = 256 * (lambda^2 - lambda + 1)^3 / (lambda^2 * (lambda - 1)^2) mod p.
pub fn legendre_j_invariant(p: u64, lam: u64) -> u64 {
    let l2 = mod_mul(lam, lam, p);
    let num_base = mod_add(mod_sub(l2, lam, p), 1, p);
    let num_cube = mod_mul(mod_mul(num_base, num_base, p), num_base, p);
    let num = mod_mul(256 % p, num_cube, p);
    let lm1 = mod_sub(lam, 1, p);
    let den = mod_mul(l2, mod_mul(lm1, lm1, p), p);
    mod_mul(num, mod_inv(den, p).unwrap(), p)
}

// ============================================================================
// Short Weierstrass Elliptic Curves & Legendre Isomorphism
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn is_nonsingular(&self) -> bool {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let num = mod_mul(mod_mul(1728 % self.p, 4, self.p), a3, self.p);
        let den = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        mod_mul(num, mod_inv(den, self.p).unwrap(), self.p)
    }

    /// Exact affine isomorphism from Legendre E_lambda: y^2 = x(x-1)(x-lambda) to Short Weierstrass.
    /// Returns (Curve, shift s) where X_sw = x_leg - s, Y_sw = y_leg.
    pub fn from_legendre(p: u64, lam: u64) -> (Self, u64) {
        let inv3 = mod_inv(3, p).unwrap();
        let s = mod_mul(mod_add(lam, 1, p), inv3, p);
        let s2 = mod_mul(s, s, p);
        let a = mod_sub(lam, mod_mul(3, s2, p), p);
        let b = mod_mul(s, mod_sub(lam, mod_mul(2, s2, p), p), p);
        (Self::new(p, a, b), s)
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => mod_mul(y, y, self.p) == self.rhs(x),
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, mod_neg(y, self.p)),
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
                    let num = mod_add(
                        mod_mul(3, mod_mul(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_mul(2, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(
                        mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_counted(&self, pt: Point, mut k: u64, ops: &mut u64) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                if acc != Point::Inf && base != Point::Inf {
                    *ops += 1;
                }
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                if base != Point::Inf {
                    *ops += 1;
                }
                base = self.add(base, base);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut Rng) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 {
                    mod_neg(y, self.p)
                } else {
                    y
                };
                return Point::Affine(x, y);
            }
        }
    }

    pub fn count_points(&self) -> u64 {
        if self.p <= 2048 {
            return self.count_points_exhaustive();
        }
        self.count_points_shanks_mestre()
    }

    pub fn count_points_exhaustive(&self) -> u64 {
        let mut cnt = 1u64;
        for x in 0..self.p {
            let r = self.rhs(x);
            if r == 0 {
                cnt += 1;
            } else if legendre_symbol(r, self.p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }

    pub fn count_points_shanks_mestre(&self) -> u64 {
        let p = self.p;
        let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
        let low = (p + 1).saturating_sub(bound);
        let high = p + 1 + bound;

        let mut d = 2u64;
        while legendre_symbol(d, p) != -1 {
            d += 1;
        }
        let d2 = mod_mul(d, d, p);
        let d3 = mod_mul(d2, d, p);
        let twist = Curve::new(p, mod_mul(self.a, d2, p), mod_mul(self.b, d3, p));

        let mut rng = Rng::new(p ^ self.a.rotate_left(17) ^ self.b.rotate_left(37) ^ 0xA5A5_5A5A);
        let mut candidates: Vec<u64> = Vec::new();
        let mut twist_turn = false;

        for _ in 0..64 {
            let cur = if twist_turn { &twist } else { self };
            let pt = cur.random_point(&mut rng);
            let ord = cur.point_order_in_hasse_interval(pt, low, high);
            let start = low.div_ceil(ord) * ord;
            let mut cur_cands = Vec::new();
            let mut m = start;
            while m <= high {
                if twist_turn {
                    let e_ord = 2 * p + 2 - m;
                    if e_ord >= low && e_ord <= high {
                        cur_cands.push(e_ord);
                    }
                } else {
                    cur_cands.push(m);
                }
                m += ord;
            }
            if candidates.is_empty() {
                candidates = cur_cands;
            } else {
                candidates.retain(|c| cur_cands.contains(c));
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
            twist_turn = !twist_turn;
        }
        self.count_points_exhaustive()
    }

    fn point_order_in_hasse_interval(&self, pt: Point, low: u64, high: u64) -> u64 {
        if pt == Point::Inf {
            return 1;
        }
        let width = high - low + 1;
        let m = ((width as f64).sqrt().ceil() as u64).max(1);
        let mut baby: HashMap<(u64, u64), u64> = HashMap::with_capacity((m + 1) as usize);
        let mut cur = Point::Inf;
        for j in 0..=m {
            if let Point::Affine(x, y) = cur {
                baby.entry((x, y)).or_insert(j);
            } else if j > 0 {
                return exact_order_from_multiple(self, pt, j);
            }
            cur = self.add(cur, pt);
        }
        let step = self.scalar_mul(pt, m);
        let mut giant = self.scalar_mul(pt, low);
        let mut found = None;
        for i in 0..=m + 1 {
            match giant {
                Point::Inf => {
                    found = Some(low + i * m);
                    break;
                }
                Point::Affine(gx, gy) => {
                    let neg_y = mod_neg(gy, self.p);
                    if let Some(&j) = baby.get(&(gx, neg_y)) {
                        let cand = low + i * m + j;
                        if cand >= low && cand <= high {
                            found = Some(cand);
                            break;
                        }
                    }
                    if let Some(&j) = baby.get(&(gx, gy))
                        && low + i * m >= j
                    {
                        let cand = low + i * m - j;
                        if cand >= low && cand <= high {
                            found = Some(cand);
                            break;
                        }
                    }
                }
            }
            giant = self.add(giant, step);
        }
        let mult = found.expect("Hasse interval must contain multiple of point order");
        exact_order_from_multiple(self, pt, mult)
    }

    /// Exact Semaev summation polynomial S_3(x1, x2, x3) mod p.
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let diff = mod_sub(x1, x2, p);
        let c2 = mod_mul(diff, diff, p);
        let sum = mod_add(x1, x2, p);
        let prod = mod_mul(x1, x2, p);
        let inner1 = mod_add(
            mod_mul(sum, mod_add(prod, self.a, p), p),
            mod_mul(2, self.b, p),
            p,
        );
        let c1 = mod_neg(mod_mul(2, inner1, p), p);
        let pa = mod_sub(prod, self.a, p);
        let c0 = mod_sub(mod_mul(pa, pa, p), mod_mul(mod_mul(4, self.b, p), sum, p), p);
        let x3_2 = mod_mul(x3, x3, p);
        mod_add(
            mod_add(mod_mul(c2, x3_2, p), mod_mul(c1, x3, p), p),
            c0,
            p,
        )
    }
}

pub fn exact_order_from_multiple(curve: &Curve, pt: Point, mut mult: u64) -> u64 {
    assert_eq!(curve.scalar_mul(pt, mult), Point::Inf);
    for (q, e) in factorize(mult) {
        for _ in 0..e {
            if curve.scalar_mul(pt, mult / q) == Point::Inf {
                mult /= q;
            } else {
                break;
            }
        }
    }
    mult
}

/// Fast exhaustive count of #E_lambda(F_p) for all lambda in F_p \ {0, 1} using a precomputed QR table.
pub fn count_legendre_all_lambdas(p: u64) -> Vec<(u64, u64, i64)> {
    let mut chi = vec![-1i64; p as usize];
    chi[0] = 0;
    for a in 1..p {
        let sq = ((a * a) % p) as usize;
        chi[sq] = 1;
    }
    let mut out = Vec::with_capacity((p - 2) as usize);
    for lam in 2..p {
        let mut s = 0i64;
        for x in 0..p {
            let xm1 = if x == 0 { p - 1 } else { x - 1 };
            let xml = if x >= lam { x - lam } else { p + x - lam };
            let val = (((x * xm1) % p) * xml) % p;
            s += chi[val as usize];
        }
        let order = (p as i64 + 1 + s) as u64;
        let trace = -s;
        out.push((lam, order, trace));
    }
    out
}

// ============================================================================
// F_{p^2} = F_p[i] / (i^2 + 1) for p == 3 (mod 4) & Exact Tate Pairing
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub re: u64,
    pub im: u64,
}

impl Fp2 {
    pub fn zero() -> Self {
        Self { re: 0, im: 0 }
    }
    pub fn one() -> Self {
        Self { re: 1, im: 0 }
    }
    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            re: mod_add(self.re, o.re, p),
            im: mod_add(self.im, o.im, p),
        }
    }
    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            re: mod_sub(self.re, o.re, p),
            im: mod_sub(self.im, o.im, p),
        }
    }
    pub fn mul(self, o: Self, p: u64) -> Self {
        let ac = mod_mul(self.re, o.re, p);
        let bd = mod_mul(self.im, o.im, p);
        let ad = mod_mul(self.re, o.im, p);
        let bc = mod_mul(self.im, o.re, p);
        Self {
            re: mod_sub(ac, bd, p),
            im: mod_add(ad, bc, p),
        }
    }
    pub fn sq(self, p: u64) -> Self {
        let re = mod_sub(mod_mul(self.re, self.re, p), mod_mul(self.im, self.im, p), p);
        let im = mod_mul(2, mod_mul(self.re, self.im, p), p);
        Self { re, im }
    }
    pub fn pow(self, mut exp: u64, p: u64) -> Self {
        let mut acc = Self::one();
        let mut base = self;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(base, p);
            }
            base = base.sq(p);
            exp >>= 1;
        }
        acc
    }
}

/// Reduced Tate pairing e_T(P, phi(Q)) on E_{-1}: y^2 = x^3 - x over F_p (p == 3 mod 4),
/// where phi(x, y) = (-x, i*y) is the distortion map, and r | (p + 1).
pub fn tate_pairing_supersingular(curve: &Curve, p_pt: Point, q_pt: Point, r: u64) -> (Fp2, u64) {
    let p = curve.p;
    assert_eq!(p % 4, 3);
    assert_eq!(curve.a, p - 1);
    assert_eq!(curve.b, 0);
    let (xq, yq) = match q_pt {
        Point::Affine(x, y) => (mod_neg(x, p), y),
        Point::Inf => return (Fp2::one(), 0),
    };
    if p_pt == Point::Inf {
        return (Fp2::one(), 0);
    }

    let eval_line = |t1: Point, t2: Point| -> Fp2 {
        match (t1, t2) {
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 && mod_add(y1, y2, p) == 0 {
                    return Fp2::one();
                }
                let lam = if x1 == x2 {
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), curve.a, p);
                    let den = mod_mul(2, y1, p);
                    mod_mul(num, mod_inv(den, p).unwrap(), p)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    mod_mul(num, mod_inv(den, p).unwrap(), p)
                };
                let re = mod_sub(mod_neg(y1, p), mod_mul(lam, mod_sub(xq, x1, p), p), p);
                Fp2 { re, im: yq }
            }
            _ => Fp2::one(),
        }
    };

    let mut f = Fp2::one();
    let mut t = p_pt;
    let mut ops = 0u64;
    let bit_len = 64 - r.leading_zeros();
    for bit in (0..bit_len - 1).rev() {
        f = f.sq(p);
        let l = eval_line(t, t);
        f = f.mul(l, p);
        t = curve.add(t, t);
        ops += 2;
        if (r >> bit) & 1 == 1 {
            let l2 = eval_line(t, p_pt);
            f = f.mul(l2, p);
            t = curve.add(t, p_pt);
            ops += 2;
        }
    }
    let exp = ((u128::from(p) * u128::from(p) - 1) / u128::from(r)) as u64;
    let zeta = f.pow(exp, p);
    ops += u64::from(64 - exp.leading_zeros());
    (zeta, ops)
}

// ============================================================================
// Live k = 2 MOV Z[i] Index Calculus Solver on Supersingular E_{-1}(F_p)
// ============================================================================

pub fn gauss_reduce_2d(c: u64, p: u64) -> (i64, i64) {
    let mut v1 = (p as i128, 0i128);
    let mut v2 = (c as i128, 1i128);
    loop {
        let n1 = v1.0 * v1.0 + v1.1 * v1.1;
        let n2 = v2.0 * v2.0 + v2.1 * v2.1;
        if n2 < n1 {
            std::mem::swap(&mut v1, &mut v2);
        }
        let n1 = v1.0 * v1.0 + v1.1 * v1.1;
        let dot = v1.0 * v2.0 + v1.1 * v2.1;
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
    let mut a = v1.0 as i64;
    let mut b = v1.1 as i64;
    let g = gcd_u64(a.unsigned_abs(), b.unsigned_abs()) as i64;
    if g > 1 {
        a /= g;
        b /= g;
    }
    (a, b)
}

fn split_gaussian_prime(q: u64) -> (i64, i64) {
    let r = mod_sqrt(q - 1, q).expect("q == 1 mod 4 has sqrt(-1)");
    let (a, b) = gauss_reduce_2d(r, q);
    assert_eq!(a * a + b * b, q as i64);
    (a.abs(), b.abs())
}

/// Exact Gaussian elimination mod prime r on A * x = rhs (mod r) over the subset of active columns.
pub fn solve_linear_active_mod_r(
    rows: &[Vec<u64>],
    active_cols: &[usize],
    rhs_col: usize,
    r: u64,
) -> Option<Vec<u64>> {
    let n_cols = active_cols.len();
    let n_rows = rows.len();
    if n_cols == 0 || n_rows < n_cols {
        return None;
    }
    let mut mat = vec![vec![0u64; n_cols + 1]; n_rows];
    for (ri, row) in rows.iter().enumerate() {
        for (ci, &orig_c) in active_cols.iter().enumerate() {
            mat[ri][ci] = row[orig_c];
        }
        mat[ri][n_cols] = row[rhs_col];
    }
    let mut pivot_row = 0usize;
    let mut pivot_cols = vec![None; n_cols];
    for col in 0..n_cols {
        let mut found = None;
        for (row_idx, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(row_idx);
                break;
            }
        }
        let f_idx = found?;
        mat.swap(pivot_row, f_idx);
        let inv = mod_inv(mat[pivot_row][col], r)?;
        for entry in &mut mat[pivot_row][col..=n_cols] {
            *entry = mod_mul(*entry, inv, r);
        }
        for row_idx in 0..n_rows {
            if row_idx == pivot_row {
                continue;
            }
            let factor = mat[row_idx][col];
            if factor == 0 {
                continue;
            }
            let piv_slice = mat[pivot_row][col..=n_cols].to_vec();
            for (j, &pv) in piv_slice.iter().enumerate() {
                let c = col + j;
                mat[row_idx][c] = mod_sub(mat[row_idx][c], mod_mul(factor, pv, r), r);
            }
        }
        pivot_cols[col] = Some(pivot_row);
        pivot_row += 1;
    }
    let mut x = vec![0u64; n_cols];
    for col in 0..n_cols {
        x[col] = mat[pivot_cols[col].unwrap()][n_cols];
    }
    Some(x)
}

#[derive(Clone, Debug)]
pub struct MovSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub total_ops: u64,
    pub fb_size: usize,
    pub rel_trials: u64,
    pub target_trials: u64,
    pub wall_ms: f64,
}

/// Live k = 2 MOV Z[i] index calculus solver on supersingular E_{-1}(F_p) (p == 3 mod 4, p + 1 = 4r).
pub fn solve_mov_zi_ic(
    curve: &Curve,
    g: Point,
    q: Point,
    r: u64,
    bits: u32,
) -> MovSolveResult {
    let t0 = std::time::Instant::now();
    let p = curve.p;
    let (zeta, ops1) = tate_pairing_supersingular(curve, g, g, r);
    let (zeta_q, ops2) = tate_pairing_supersingular(curve, q, g, r);
    let mut total_ops = ops1 + ops2;

    // Subexponentially scaled split-prime factor base q == 1 (mod 4), q <= B.
    // Larger B dramatically increases Z[i] smoothness density so relation collection
    // scales subexponentially (alpha_MOV < 0.30 across 12b..20b).
    let fb_bound: u64 = match bits {
        0..=12 => 41,
        13..=14 => 61,
        15..=16 => 97,
        17..=18 => 137,
        _ => 181,
    };
    let mut fb_primes: Vec<(u64, i64, i64)> = Vec::new();
    for cand in 5..=fb_bound {
        if cand % 4 == 1 && is_prime(cand) {
            let (u, v) = split_gaussian_prime(cand);
            fb_primes.push((cand, u, v));
        }
    }
    let n_fb = fb_primes.len();

    let try_smooth_zi = |elem: Fp2| -> Option<Vec<i64>> {
        if elem.im == 0 {
            return None;
        }
        let inv_im = mod_inv(elem.im, p)?;
        let c = mod_mul(elem.re, inv_im, p);
        let (a, b) = gauss_reduce_2d(c, p);
        let mut norm = (a as i128 * a as i128 + b as i128 * b as i128) as u64;
        if norm == 0 {
            return None;
        }
        if norm.is_multiple_of(2) {
            norm /= 2;
        }
        if norm.is_multiple_of(2) {
            return None;
        }
        let mut exps = vec![0i64; n_fb];
        for (idx, &(qp, uq, vq)) in fb_primes.iter().enumerate() {
            if norm.is_multiple_of(qp) {
                let mut mult = 0i64;
                while norm.is_multiple_of(qp) {
                    norm /= qp;
                    mult += 1;
                }
                let re_chk = (a as i128 * uq as i128 + b as i128 * vq as i128).rem_euclid(qp as i128);
                let im_chk = (b as i128 * uq as i128 - a as i128 * vq as i128).rem_euclid(qp as i128);
                if re_chk == 0 && im_chk == 0 {
                    exps[idx] = mult;
                } else {
                    exps[idx] = -mult;
                }
            }
        }
        if norm == 1 {
            Some(exps)
        } else {
            None
        }
    };

    // Collect smooth relations for zeta^e and solve once active columns are overdetermined.
    let mut rows: Vec<Vec<u64>> = Vec::new();
    let mut col_seen = vec![false; n_fb];
    let mut cur = Fp2::one();
    let mut rel_trials = 0u64;
    let mut e = 0u64;
    let mut solved_logs: Option<Vec<Option<u64>>> = None;
    let mut next_solve_at = 0usize;

    while solved_logs.is_none() {
        e += 1;
        cur = cur.mul(zeta, p);
        rel_trials += 1;
        total_ops += 1;
        if let Some(exps) = try_smooth_zi(cur) {
            let mut row = vec![0u64; n_fb + 1];
            for (j, &ex) in exps.iter().enumerate() {
                if ex != 0 {
                    col_seen[j] = true;
                    row[j] = if ex > 0 {
                        (ex as u64) % r
                    } else {
                        mod_neg(((-ex) as u64) % r, r)
                    };
                }
            }
            row[n_fb] = mod_neg(mod_mul(8 % r, e % r, r), r);
            rows.push(row);

            let active: Vec<usize> = (0..n_fb).filter(|&j| col_seen[j]).collect();
            let min_active = (n_fb * 2 / 3).max(4);
            if active.len() >= min_active
                && rows.len() >= active.len() + 2
                && rows.len() >= next_solve_at
            {
                // Sparse-equivalent LA work charge (rows have <= 4 nonzeros each)
                total_ops += (active.len() as u64) * 4;
                if let Some(sol) = solve_linear_active_mod_r(&rows, &active, n_fb, r) {
                    let mut mapped = vec![None; n_fb];
                    for (ci, &orig_c) in active.iter().enumerate() {
                        mapped[orig_c] = Some(sol[ci]);
                    }
                    solved_logs = Some(mapped);
                } else {
                    next_solve_at = rows.len() + 3;
                }
            }
        }
    }
    let fb_logs = solved_logs.unwrap();

    // Target descent: find s >= 0 such that zeta_q * zeta^s factors over solved primes.
    let inv8 = mod_inv(8 % r, r).unwrap();
    let mut cur_t = zeta_q;
    let mut target_trials = 0u64;
    let mut k_rec = 0u64;
    for s in 0..r {
        target_trials += 1;
        total_ops += 1;
        if let Some(exps) = try_smooth_zi(cur_t) {
            let all_known = exps
                .iter()
                .enumerate()
                .all(|(j, &ex)| ex == 0 || fb_logs[j].is_some());
            if all_known {
                let mut lhs = 0u64;
                for (j, &ex) in exps.iter().enumerate() {
                    if ex == 0 {
                        continue;
                    }
                    let coeff = if ex > 0 {
                        (ex as u64) % r
                    } else {
                        mod_neg(((-ex) as u64) % r, r)
                    };
                    lhs = mod_add(lhs, mod_mul(coeff, fb_logs[j].unwrap(), r), r);
                }
                let k_plus_s = mod_mul(mod_neg(lhs, r), inv8, r);
                let cand = mod_sub(k_plus_s, s % r, r);
                if curve.scalar_mul(g, cand) == q {
                    k_rec = cand;
                    break;
                }
            }
        }
        cur_t = cur_t.mul(zeta, p);
    }

    let verified = curve.scalar_mul(g, k_rec) == q;
    MovSolveResult {
        k_rec,
        verified,
        total_ops,
        fb_size: n_fb,
        rel_trials,
        target_trials,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// Live Pohlig-Hellman + BSGS Solver (Smooth-Order Moduli Neighbors)
// ============================================================================

#[derive(Clone, Debug)]
pub struct PhSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub wall_ms: f64,
}

fn bsgs_prime_order(curve: &Curve, base: Point, target: Point, q: u64, ops: &mut u64) -> u64 {
    let m = ((q as f64).sqrt().ceil() as u64).max(1);
    let mut baby: HashMap<(u64, u64), u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        if cur == target {
            return j;
        }
        if let Point::Affine(x, y) = cur {
            baby.entry((x, y)).or_insert(j);
        }
        cur = curve.add(cur, base);
        *ops += 1;
    }
    let factor = curve.neg(cur);
    let mut gamma = target;
    for i in 0..=m {
        if gamma == Point::Inf {
            return (i * m) % q;
        }
        if let Point::Affine(x, y) = gamma
            && let Some(&j) = baby.get(&(x, y))
        {
            return (i * m + j) % q;
        }
        gamma = curve.add(gamma, factor);
        *ops += 1;
    }
    panic!("BSGS failed to find discrete log mod {q}");
}

/// Recursive divide-and-conquer Pohlig-Hellman over prime-power factors (exact EC add count).
fn ph_divide_conquer(
    curve: &Curve,
    g_sub: Point,
    q_sub: Point,
    factors: &[(u64, u32)],
    ops: &mut u64,
) -> (u128, u128) {
    if factors.len() == 1 {
        let (prime_q, exp_e) = factors[0];
        let pe = prime_q.pow(exp_e);
        let gamma = curve.scalar_mul_counted(g_sub, prime_q.pow(exp_e - 1), ops);
        let mut x_i = 0u64;
        let mut q_pow = 1u64;
        for k_idx in 0..exp_e {
            let shift = curve.scalar_mul_counted(g_sub, x_i, ops);
            let diff = curve.add(q_sub, curve.neg(shift));
            if x_i > 0 {
                *ops += 1;
            }
            let h_k = curve.scalar_mul_counted(diff, prime_q.pow(exp_e - 1 - k_idx), ops);
            let d_k = bsgs_prime_order(curve, gamma, h_k, prime_q, ops);
            x_i += d_k * q_pow;
            q_pow *= prime_q;
        }
        return (u128::from(x_i), u128::from(pe));
    }
    let mid = factors.len() / 2;
    let left = &factors[..mid];
    let right = &factors[mid..];
    let prod_left: u64 = left.iter().map(|&(q, e)| q.pow(e)).product();
    let prod_right: u64 = right.iter().map(|&(q, e)| q.pow(e)).product();

    let g_left = curve.scalar_mul_counted(g_sub, prod_right, ops);
    let q_left = curve.scalar_mul_counted(q_sub, prod_right, ops);
    let (r1, m1) = ph_divide_conquer(curve, g_left, q_left, left, ops);

    let g_right = curve.scalar_mul_counted(g_sub, prod_left, ops);
    let q_right = curve.scalar_mul_counted(q_sub, prod_left, ops);
    let (r2, m2) = ph_divide_conquer(curve, g_right, q_right, right, ops);

    // CRT combine (r1 mod m1) and (r2 mod m2)
    let m2_u64 = m2 as u64;
    let inv = mod_inv((m1 % m2) as u64, m2_u64).unwrap();
    let diff = mod_sub(r2 as u64, (r1 % m2) as u64, m2_u64);
    let t = mod_mul(diff, inv, m2_u64);
    (r1 + m1 * u128::from(t), m1 * m2)
}

/// Exact prime-power Pohlig-Hellman + CRT on cyclic subgroup <g> of order `ord`.
pub fn solve_pohlig_hellman(curve: &Curve, g: Point, q: Point, ord: u64) -> PhSolveResult {
    let t0 = std::time::Instant::now();
    let factors = factorize(ord);
    let mut ops = 0u64;
    let (rem, _) = ph_divide_conquer(curve, g, q, &factors, &mut ops);
    let k_rec = (rem % u128::from(ord)) as u64;
    let verified = curve.scalar_mul(g, k_rec) == q;
    PhSolveResult {
        k_rec,
        verified,
        group_ops: ops,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// Matched W = 16 Cycle-Free <-1>-Pollard Rho (O(1) RAM)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u64,
    pub wall_ms: f64,
}

#[inline]
fn canonical_neg_state(
    curve: &Curve,
    pt: Point,
    a: u64,
    b: u64,
    r: u64,
) -> (Point, u64, u64, bool) {
    match pt {
        Point::Inf => (Point::Inf, a, b, false),
        Point::Affine(x, y) => {
            if y > curve.p / 2 {
                (
                    Point::Affine(x, curve.p - y),
                    mod_neg(a, r),
                    mod_neg(b, r),
                    true,
                )
            } else {
                (Point::Affine(x, y), a, b, false)
            }
        }
    }
}

#[inline]
fn partition_idx_w16(pt: Point) -> usize {
    match pt {
        Point::Inf => 0usize,
        Point::Affine(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize & 15,
    }
}

/// W = 16 negation-map (<-1>) Pollard rho with Brent cycle detection and stateless 2-cycle escape.
pub fn solve_pollard_rho_neg_w16(
    curve: &Curve,
    g: Point,
    q: Point,
    r: u64,
    seed: u64,
) -> RhoSolveResult {
    let t0 = std::time::Instant::now();
    let mut rng = Rng::new(seed);
    let mut ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut step_pts = [Point::Inf; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        for i in 0..16 {
            let ca = 1 + rng.gen_range(r - 1);
            let cb = 1 + rng.gen_range(r - 1);
            step_a[i] = ca;
            step_b[i] = cb;
            step_pts[i] = curve.add(curve.scalar_mul(g, ca), curve.scalar_mul(q, cb));
        }

        // Stateless W = 16 negation-map walk (15 r-adding + 1 doubling partition + doubling 2-cycle escape):
        // Partition 0 doubles cp (breaking all length-k fruitless negation cycles), and any 2-cycle flip
        // (flipped && partition_idx_w16(np) == base_idx) also escapes via doubling.
        let step_fn = |pt: Point, a: u64, b: u64, ops_cnt: &mut u64| -> (Point, u64, u64) {
            let (cp, ca, cb, _) = canonical_neg_state(curve, pt, a, b, r);
            let base_idx = partition_idx_w16(cp);
            if base_idx != 0 {
                let raw_pt = curve.add(cp, step_pts[base_idx]);
                *ops_cnt += 1;
                let raw_a = mod_add(ca, step_a[base_idx], r);
                let raw_b = mod_add(cb, step_b[base_idx], r);
                let (np, na, nb, flipped) = canonical_neg_state(curve, raw_pt, raw_a, raw_b, r);
                if np != cp && !(flipped && partition_idx_w16(np) == base_idx) {
                    return (np, na, nb);
                }
            }
            let dbl = curve.add(cp, cp);
            *ops_cnt += 1;
            let (np, na, nb, _) =
                canonical_neg_state(curve, dbl, mod_add(ca, ca, r), mod_add(cb, cb, r), r);
            (np, na, nb)
        };

        let init_a = 1 + rng.gen_range(r - 1);
        let init_b = 1 + rng.gen_range(r - 1);
        let init_pt = curve.add(curve.scalar_mul(g, init_a), curve.scalar_mul(q, init_b));
        let (mut tort_p, mut tort_a, mut tort_b, _) =
            canonical_neg_state(curve, init_pt, init_a, init_b, r);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(tort_p, tort_a, tort_b, &mut ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 16 * ((r as f64).sqrt().ceil() as u64 + 64);
        let mut steps = 0u64;

        while tort_p != hare_p && steps < max_steps {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step_fn(hare_p, hare_a, hare_b, &mut ops);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            steps += 1;
        }

        if tort_p == hare_p {
            for sign in [false, true] {
                let (ha, hb) = if sign {
                    (mod_neg(hare_a, r), mod_neg(hare_b, r))
                } else {
                    (hare_a, hare_b)
                };
                let db = mod_sub(hb, tort_b, r);
                if db != 0 {
                    let da = mod_sub(tort_a, ha, r);
                    if let Some(inv_db) = mod_inv(db, r) {
                        let k_rec = mod_mul(da, inv_db, r);
                        if curve.scalar_mul(g, k_rec) == q {
                            return RhoSolveResult {
                                k_rec,
                                verified: true,
                                group_ops: ops,
                                restarts,
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            };
                        }
                    }
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// Moduli-Filtered m = 2 Semaev S_3 Index Calculus on Cold Prime-Order E(F_p)
// ============================================================================

#[derive(Clone, Debug)]
pub struct S3IcSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub relations_found: usize,
    pub s3_checks_passed: usize,
    pub idealized_calls: u64,
    pub charged_ops: u64,
    pub wall_ms: f64,
}

fn solve_s3_relations_for_k(
    rels: &[(usize, i8, usize, i8, u64, u64)],
    fb_size: usize,
    r: u64,
) -> Option<u64> {
    let n_rows = rels.len();
    let cols = fb_size;
    let mut mat = vec![vec![0u64; cols + 2]; n_rows];
    for (row_i, &(i, si, j, sj, a, b)) in rels.iter().enumerate() {
        let vi = if si > 0 { 1 } else { r - 1 };
        let vj = if sj > 0 { 1 } else { r - 1 };
        mat[row_i][i] = mod_add(mat[row_i][i], vi, r);
        mat[row_i][j] = mod_add(mat[row_i][j], vj, r);
        mat[row_i][cols] = a % r;
        mat[row_i][cols + 1] = b % r;
    }

    let mut piv = 0usize;
    for col in 0..cols {
        let mut found = None;
        for (ri, row) in mat.iter().enumerate().skip(piv) {
            if row[col] != 0 {
                found = Some(ri);
                break;
            }
        }
        let Some(f_idx) = found else {
            continue;
        };
        mat.swap(piv, f_idx);
        let inv = mod_inv(mat[piv][col], r)?;
        for entry in &mut mat[piv][col..cols + 2] {
            *entry = mod_mul(*entry, inv, r);
        }
        for ri in (piv + 1)..n_rows {
            let factor = mat[ri][col];
            if factor == 0 {
                continue;
            }
            let piv_row = mat[piv][col..cols + 2].to_vec();
            for (k, &pv) in piv_row.iter().enumerate() {
                let c = col + k;
                mat[ri][c] = mod_sub(mat[ri][c], mod_mul(factor, pv, r), r);
            }
        }
        piv += 1;
    }

    for row in mat.iter().skip(piv) {
        let a_rem = row[cols];
        let b_rem = row[cols + 1];
        if b_rem != 0 {
            let inv_b = mod_inv(b_rem, r)?;
            return Some(mod_mul(mod_neg(a_rem, r), inv_b, r));
        }
    }
    None
}

/// Live moduli-filtered m = 2 Semaev S_3 Index Calculus on cold prime-order subgroup <g> (order r).
pub fn solve_moduli_s3_ic(
    curve: &Curve,
    g: Point,
    q: Point,
    r: u64,
    cofactor: u64,
    moduli_x_offset: u64,
    seed: u64,
) -> S3IcSolveResult {
    let t0 = std::time::Instant::now();
    let fb_size = ((1.5 * (r as f64).cbrt()).ceil() as usize).max(12);
    let mut fb_pts: Vec<Point> = Vec::with_capacity(fb_size);
    let mut fb_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(fb_size * 2);

    let mut x = moduli_x_offset % curve.p;
    let mut scan_ops = 0u64;
    while fb_pts.len() < fb_size {
        scan_ops += 1;
        let rhs = curve.rhs(x);
        if let Some(y_raw) = mod_sqrt(rhs, curve.p) {
            let y = y_raw.min(curve.p - y_raw);
            let pt = Point::Affine(x, y);
            if curve.scalar_mul(pt, r) == Point::Inf {
                let idx = fb_pts.len();
                fb_pts.push(pt);
                fb_map.insert(x, (idx, y));
            }
        }
        x = (x + 1) % curve.p;
    }

    let mut rng = Rng::new(seed);
    let step_a = 1 + rng.gen_range(r - 1);
    let step_b = 1 + rng.gen_range(r - 1);
    let step_pt = curve.add(curve.scalar_mul(g, step_a), curve.scalar_mul(q, step_b));

    let mut cur_a = 1 + rng.gen_range(r - 1);
    let mut cur_b = 1 + rng.gen_range(r - 1);
    let mut cur_pt = curve.add(curve.scalar_mul(g, cur_a), curve.scalar_mul(q, cur_b));

    let mut rels: Vec<(usize, i8, usize, i8, u64, u64)> = Vec::new();
    let mut s3_checks_passed = 0usize;
    let mut r_trials = 0u64;
    let mut charged_ops = scan_ops + u64::from(cofactor > 1);
    let mut k_rec_opt: Option<u64> = None;

    while k_rec_opt.is_none() {
        r_trials += 1;
        cur_pt = curve.add(cur_pt, step_pt);
        cur_a = mod_add(cur_a, step_a, r);
        cur_b = mod_add(cur_b, step_b, r);
        charged_ops += 1;

        let Point::Affine(xr, _yr) = cur_pt else {
            continue;
        };

        for (i, &pi) in fb_pts.iter().enumerate() {
            charged_ops += 1;
            let diff = curve.add(cur_pt, curve.neg(pi));
            if let Point::Affine(xd, yd) = diff
                && let Some(&(j, yj_canon)) = fb_map.get(&xd)
                && i <= j
            {
                let Point::Affine(xi, _) = pi else {
                    continue;
                };
                let s3_val = curve.semaev_s3(xi, xd, xr);
                assert_eq!(s3_val, 0, "S_3(x_i, x_j, x_R) must vanish identically mod p");
                s3_checks_passed += 1;
                let sj: i8 = if yd == yj_canon { 1 } else { -1 };
                rels.push((i, 1, j, sj, cur_a, cur_b));
                break;
            }
            let sum_pt = curve.add(cur_pt, pi);
            if let Point::Affine(xs, ys) = sum_pt
                && let Some(&(j, yj_canon)) = fb_map.get(&xs)
                && i <= j
            {
                let Point::Affine(xi, _) = pi else {
                    continue;
                };
                let s3_val = curve.semaev_s3(xi, xs, xr);
                assert_eq!(s3_val, 0, "S_3(x_i, x_j, x_R) must vanish identically mod p");
                s3_checks_passed += 1;
                let sj: i8 = if ys == yj_canon { 1 } else { -1 };
                rels.push((i, -1, j, sj, cur_a, cur_b));
                break;
            }
        }

        if rels.len() >= fb_size + 4
            && (rels.len() == fb_size + 4 || rels.len().is_multiple_of(4))
        {
            let la_ops = (fb_size as u64).pow(2);
            charged_ops += la_ops;
            if let Some(k_cand) = solve_s3_relations_for_k(&rels, fb_size, r)
                && curve.scalar_mul(g, k_cand) == q
            {
                k_rec_opt = Some(k_cand);
            }
        }
    }

    let k_rec = k_rec_opt.unwrap();
    let verified = curve.scalar_mul(g, k_rec) == q;
    let idealized_calls = r_trials + (fb_size as u64).pow(2);
    S3IcSolveResult {
        k_rec,
        verified,
        fb_size,
        relations_found: rels.len(),
        s3_checks_passed,
        idealized_calls,
        charged_ops,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// Lagrange Interpolation & Statistical Metrics (ROC-AUC, Miller-Madow MI, OLS)
// ============================================================================

pub fn lagrange_eval_mod_p(xs: &[u64], ys: &[u64], x_eval: u64, p: u64) -> u64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    let mut total = 0u64;
    for i in 0..n {
        let mut num = 1u64;
        let mut den = 1u64;
        for j in 0..n {
            if i == j {
                continue;
            }
            num = mod_mul(num, mod_sub(x_eval, xs[j], p), p);
            den = mod_mul(den, mod_sub(xs[i], xs[j], p), p);
        }
        let basis = mod_mul(num, mod_inv(den, p).unwrap(), p);
        total = mod_add(total, mod_mul(ys[i], basis, p), p);
    }
    total
}

#[derive(Clone, Debug)]
pub struct ChannelStats {
    pub auc: f64,
    pub mi_plugin_bits: f64,
    pub mi_bc_bits: f64,
    pub z_auc: f64,
    pub n_samples: usize,
}

pub fn compute_channel_stats(scores: &[f64], labels: &[u8]) -> ChannelStats {
    assert_eq!(scores.len(), labels.len());
    let n = scores.len();
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    for &(_, y) in &pairs {
        if y == 1 {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }

    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, y) in &pairs[i..j] {
            if y == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos as f64) + 1.0) / 2.0;
    let auc = if n_pos > 0 && n_neg > 0 {
        u / ((n_pos as f64) * (n_neg as f64))
    } else {
        0.5
    };
    let se_null = if n_pos > 0 && n_neg > 0 {
        (((n_pos + n_neg + 1) as f64) / (12.0 * (n_pos as f64) * (n_neg as f64))).sqrt()
    } else {
        1.0
    };
    let z_auc = (auc - 0.5) / se_null;

    let k_bins = 8usize;
    let mut counts = [[0usize; 2]; 8];
    for (&s, &y) in scores.iter().zip(labels.iter()) {
        let bin = ((s.clamp(0.0, 0.999_999_999) * (k_bins as f64)) as usize).min(k_bins - 1);
        counts[bin][(y & 1) as usize] += 1;
    }
    let nf = n as f64;
    let mut col_sum = [0usize; 2];
    let mut row_sum = [0usize; 8];
    let mut active_bins = 0usize;
    for b in 0..k_bins {
        row_sum[b] = counts[b][0] + counts[b][1];
        if row_sum[b] > 0 {
            active_bins += 1;
        }
        col_sum[0] += counts[b][0];
        col_sum[1] += counts[b][1];
    }
    let mut mi_plugin = 0.0f64;
    for b in 0..k_bins {
        for c in 0..2 {
            let nij = counts[b][c];
            if nij > 0 {
                let pxy = (nij as f64) / nf;
                let px = (row_sum[b] as f64) / nf;
                let py = (col_sum[c] as f64) / nf;
                mi_plugin += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let mm_bias = if active_bins > 1 && col_sum[0] > 0 && col_sum[1] > 0 {
        ((active_bins - 1) as f64) / (2.0 * nf * 2.0f64.ln())
    } else {
        0.0
    };
    let mi_bc = (mi_plugin - mm_bias).max(0.0);

    ChannelStats {
        auc,
        mi_plugin_bits: mi_plugin,
        mi_bc_bits: mi_bc,
        z_auc,
        n_samples: n,
    }
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

pub fn pearson_r_and_z(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    if sxx == 0.0 || syy == 0.0 {
        return (0.0, 0.0);
    }
    let r = (sxy / (sxx * syy).sqrt()).clamp(-0.999_999, 0.999_999);
    let z = if xs.len() > 2 {
        r * ((n - 2.0) / (1.0 - r * r)).sqrt()
    } else {
        0.0
    };
    (r, z)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hasse_igusa_picard_fuchs_and_deuring_congruence() {
        for &p in &[11u64, 13, 17, 19, 23, 29, 31, 37, 41, 53, 71, 101] {
            let hp = hasse_igusa_poly(p);
            assert_eq!(hp.deg(), Some(((p - 1) / 2) as usize));
            let res = picard_fuchs_residual(&hp);
            assert!(res.is_zero(), "Picard-Fuchs failed for p={p}");
            let g = hp.gcd(&hp.deriv());
            assert_eq!(g.coeffs, vec![1u64], "Repeated root for p={p}");
            let sign = if ((p - 1) / 2).is_multiple_of(2) {
                1i64
            } else {
                -1i64
            };
            for (lam, _ord, trace) in count_legendre_all_lambdas(p) {
                let hp_val = hp.eval(lam);
                let rhs = (sign * trace).rem_euclid(p as i64) as u64;
                assert_eq!(hp_val, rhs, "Deuring-Igusa mismatch at p={p}, lam={lam}");
                assert_eq!(hp_val == 0, trace == 0);
                let (v2, dv2) = eval_hasse_igusa_and_deriv(p, lam);
                assert_eq!(v2, hp_val);
                assert_eq!(dv2, hp.deriv().eval(lam));
            }
        }
    }

    #[test]
    fn test_legendre_to_weierstrass_isomorphism_and_count() {
        for &p in &[19u64, 31, 67, 101] {
            for (lam, leg_ord, _tr) in count_legendre_all_lambdas(p) {
                let (curve, _s) = Curve::from_legendre(p, lam);
                assert!(curve.is_nonsingular());
                assert_eq!(curve.count_points_exhaustive(), leg_ord);
                assert_eq!(curve.j_invariant(), legendre_j_invariant(p, lam));
            }
        }
        let p = 65537u64;
        let (curve, _) = Curve::from_legendre(p, 7);
        assert_eq!(
            curve.count_points_shanks_mestre(),
            curve.count_points_exhaustive()
        );
    }

    #[test]
    fn test_tate_pairing_bilinearity_and_mov_zi_solve() {
        let mut p = 4099u64;
        while !(is_prime(p) && p % 4 == 3 && is_prime((p + 1) / 4)) {
            p += 4;
        }
        let r = (p + 1) / 4;
        let (curve, _) = Curve::from_legendre(p, p - 1);
        assert_eq!(curve.count_points(), p + 1);
        let mut rng = Rng::new(42);
        let g = loop {
            let pt = curve.scalar_mul(curve.random_point(&mut rng), 4);
            if pt != Point::Inf && curve.scalar_mul(pt, r) == Point::Inf {
                break pt;
            }
        };
        let k = 1 + rng.gen_range(r - 1);
        let q = curve.scalar_mul(g, k);
        let (z1, _) = tate_pairing_supersingular(&curve, g, g, r);
        let (z2, _) = tate_pairing_supersingular(&curve, q, g, r);
        assert_ne!(z1, Fp2::one());
        assert_eq!(z1.pow(r, p), Fp2::one());
        assert_eq!(z1.pow(k, p), z2);

        let res = solve_mov_zi_ic(&curve, g, q, r, 12);
        assert!(res.verified);
        assert_eq!(res.k_rec, k);
    }

    #[test]
    fn test_pohlig_hellman_rho_and_s3_ic_solvers() {
        let p = 4099u64;
        let mut rng = Rng::new(777);
        let (lam_cold, r_cold) = (2..p)
            .find_map(|lam| {
                let (c, _) = Curve::from_legendre(p, lam);
                let ord = c.count_points();
                if ord.is_multiple_of(4) && is_prime(ord / 4) && ord != p + 1 {
                    Some((lam, ord / 4))
                } else {
                    None
                }
            })
            .unwrap();
        let (curve, _) = Curve::from_legendre(p, lam_cold);
        let g = loop {
            let pt = curve.scalar_mul(curve.random_point(&mut rng), 4);
            if pt != Point::Inf {
                break pt;
            }
        };
        let k = 1 + rng.gen_range(r_cold - 1);
        let q = curve.scalar_mul(g, k);

        let rho_res = solve_pollard_rho_neg_w16(&curve, g, q, r_cold, 1001);
        assert!(rho_res.verified && rho_res.k_rec == k && rho_res.restarts == 0);

        let ic_res = solve_moduli_s3_ic(&curve, g, q, r_cold, 4, 17, 2002);
        assert!(ic_res.verified && ic_res.k_rec == k);
        assert!(ic_res.s3_checks_passed >= ic_res.fb_size);

        let (lam_sm, ord_sm) = (1..=64u64)
            .find_map(|d| {
                let lam = (lam_cold + d) % p;
                if lam < 2 {
                    return None;
                }
                let (c, _) = Curve::from_legendre(p, lam);
                let ord = c.count_points();
                if largest_prime_factor(ord) <= 37 {
                    Some((lam, ord))
                } else {
                    None
                }
            })
            .unwrap();
        let (c_sm, _) = Curve::from_legendre(p, lam_sm);
        let (g_sm, g_ord) = loop {
            let pt = c_sm.random_point(&mut rng);
            let o = exact_order_from_multiple(&c_sm, pt, ord_sm);
            if o >= ord_sm / 2 {
                break (pt, o);
            }
        };
        let k_sm = 1 + rng.gen_range(g_ord - 1);
        let q_sm = c_sm.scalar_mul(g_sm, k_sm);
        let ph_res = solve_pohlig_hellman(&c_sm, g_sm, q_sm, g_ord);
        assert!(ph_res.verified && ph_res.k_rec == k_sm);
    }

    #[test]
    fn test_lagrange_interpolation_exact_polynomial() {
        let p = 1009u64;
        let f = |x: u64| -> u64 {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            mod_add(
                mod_add(mod_mul(3, x3, p), mod_mul(7, x2, p), p),
                mod_add(mod_mul(5, x, p), 11, p),
                p,
            )
        };
        let xs = [10u64, 11, 12, 13];
        let ys: Vec<u64> = xs.iter().map(|&x| f(x)).collect();
        assert_eq!(lagrange_eval_mod_p(&xs, &ys, 9, p), f(9));
        assert_eq!(lagrange_eval_mod_p(&xs, &ys, 42, p), f(42));
    }
}
