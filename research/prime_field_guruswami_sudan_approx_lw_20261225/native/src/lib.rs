#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1)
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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
            return 0;
        }
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

// ============================================================================
// 2. Exact Prime-Field Arithmetic (F_p) & Operation Accounting
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Field {
    pub p: u64,
    barrett_mu: u128,
}

impl Field {
    pub fn new(p: u64) -> Self {
        assert!(p >= 3 && is_prime_u64(p), "modulus must be an odd prime");
        let barrett_mu = (1u128 << 64) / (p as u128);
        Self { p, barrett_mu }
    }

    #[inline]
    pub fn reduce_u64(&self, x: u64) -> u64 {
        if self.p < (1u64 << 24) && x < (1u64 << 48) {
            let q = ((x as u128 * self.barrett_mu) >> 64) as u64;
            let mut r = x - q * self.p;
            if r >= self.p {
                r -= self.p;
            }
            r
        } else {
            x % self.p
        }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        if self.p < (1u64 << 24) {
            self.reduce_u64(a * b)
        } else {
            ((a as u128 * b as u128) % (self.p as u128)) as u64
        }
    }

    #[inline]
    pub fn mul_c(&self, a: u64, b: u64, ctr: &mut OpCounter) -> u64 {
        ctr.fmul += 1;
        self.mul(a, b)
    }

    #[inline]
    pub fn sq(&self, a: u64) -> u64 {
        self.mul(a, a)
    }

    #[inline]
    pub fn sq_c(&self, a: u64, ctr: &mut OpCounter) -> u64 {
        ctr.fmul += 1;
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        acc
    }

    pub fn inv(&self, a: u64) -> u64 {
        assert!(a != 0, "division by zero in F_p");
        let (mut t, mut new_t) = (0i128, 1i128);
        let (mut r, mut new_r) = (self.p as i128, (a % self.p) as i128);
        while new_r != 0 {
            let q = r / new_r;
            let tmp_t = t - q * new_t;
            t = new_t;
            new_t = tmp_t;
            let tmp_r = r - q * new_r;
            r = new_r;
            new_r = tmp_r;
        }
        assert_eq!(r, 1, "element not invertible");
        if t < 0 {
            t += self.p as i128;
        }
        t as u64
    }

    pub fn inv_c(&self, a: u64, ctr: &mut OpCounter) -> u64 {
        ctr.finv += 1;
        self.inv(a)
    }

    pub fn legendre(&self, a: u64) -> i32 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let r = self.pow(a, (self.p - 1) / 2);
        if r == 1 {
            1
        } else {
            -1
        }
    }

    pub fn sqrt(&self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(a, (self.p + 1) / 4));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.sq(t);
            while tt != 1 {
                tt = self.sq(tt);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

pub fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u128;
    let mut b = (base as u128) % (m as u128);
    let m128 = m as u128;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = (acc * b) % m128;
        }
        b = (b * b) % m128;
        exp >>= 1;
    }
    base = acc as u64;
    base
}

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
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = ((x as u128 * x as u128) % (n as u128)) as u64;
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

pub fn sample_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn binom_table(max_n: usize, f: Field) -> Vec<Vec<u64>> {
    let mut c = vec![vec![0u64; max_n + 1]; max_n + 1];
    for i in 0..=max_n {
        c[i][0] = 1;
        c[i][i] = 1;
        for j in 1..i {
            c[i][j] = f.add(c[i - 1][j - 1], c[i - 1][j]);
        }
    }
    c
}

// ============================================================================
// 3. Exact Univariate Polynomials over F_p[X] & Cantor-Zassenhaus Roots
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Poly {
    pub c: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn from_coeffs(mut c: Vec<u64>, f: Field) -> Self {
        for x in &mut c {
            *x %= f.p;
        }
        while c.last() == Some(&0) {
            c.pop();
        }
        Self { c }
    }

    pub fn constant(a: u64, f: Field) -> Self {
        let a = a % f.p;
        if a == 0 {
            Self::zero()
        } else {
            Self { c: vec![a] }
        }
    }

    pub fn x_monomial() -> Self {
        Self { c: vec![0, 1] }
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn deg(&self) -> usize {
        if self.c.is_empty() {
            0
        } else {
            self.c.len() - 1
        }
    }

    pub fn lead(&self) -> u64 {
        *self.c.last().unwrap_or(&0)
    }

    pub fn trim(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    pub fn eval(&self, x: u64, f: Field) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = f.add(f.mul(acc, x), coeff);
        }
        acc
    }

    pub fn add(&self, other: &Self, f: Field) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.c.get(i).unwrap_or(&0);
            let b = *other.c.get(i).unwrap_or(&0);
            *slot = f.add(a, b);
        }
        let mut p = Self { c: out };
        p.trim();
        p
    }

    pub fn sub(&self, other: &Self, f: Field) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.c.get(i).unwrap_or(&0);
            let b = *other.c.get(i).unwrap_or(&0);
            *slot = f.sub(a, b);
        }
        let mut p = Self { c: out };
        p.trim();
        p
    }

    pub fn scale(&self, s: u64, f: Field) -> Self {
        let s = s % f.p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.c.len());
        for &a in &self.c {
            out.push(f.mul(a, s));
        }
        let mut p = Self { c: out };
        p.trim();
        p
    }

    pub fn mul(&self, other: &Self, f: Field) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() + other.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.c.iter().enumerate() {
                if b != 0 {
                    out[i + j] = f.add(out[i + j], f.mul(a, b));
                }
            }
        }
        let mut p = Self { c: out };
        p.trim();
        p
    }

    pub fn monic(&self, f: Field) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv_lc = f.inv(self.lead());
        self.scale(inv_lc, f)
    }

    pub fn div_rem(&self, divisor: &Self, f: Field) -> (Self, Self) {
        assert!(!divisor.is_zero(), "polynomial division by zero");
        if self.is_zero() || self.c.len() < divisor.c.len() {
            return (Self::zero(), self.clone());
        }
        let d_deg = divisor.deg();
        let inv_lc = f.inv(divisor.lead());
        let mut rem = self.c.clone();
        let mut quot = vec![0u64; self.c.len() - divisor.c.len() + 1];
        for i in (d_deg..self.c.len()).rev() {
            let coef = rem[i];
            if coef != 0 {
                let q = f.mul(coef, inv_lc);
                quot[i - d_deg] = q;
                for j in 0..=d_deg {
                    let sub = f.mul(q, divisor.c[j]);
                    rem[i - d_deg + j] = f.sub(rem[i - d_deg + j], sub);
                }
            }
        }
        let mut qp = Self { c: quot };
        let mut rp = Self { c: rem };
        qp.trim();
        rp.trim();
        (qp, rp)
    }

    pub fn gcd(&self, other: &Self, f: Field) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, f);
            a = b;
            b = r;
        }
        a.monic(f)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, f: Field) -> Self {
        let mut acc = Self::constant(1, f);
        let (_, mut base) = self.div_rem(modulus, f);
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = acc.mul(&base, f);
                acc = prod.div_rem(modulus, f).1;
            }
            let sq = base.mul(&base, f);
            base = sq.div_rem(modulus, f).1;
            exp >>= 1;
        }
        acc
    }

    /// Shift polynomial: returns f(x0 + T) as a polynomial in T.
    pub fn shift(&self, x0: u64, f: Field) -> Self {
        if self.is_zero() || x0 == 0 {
            return self.clone();
        }
        let mut acc = Self::zero();
        let lin = Poly::from_coeffs(vec![x0, 1], f);
        for &coeff in self.c.iter().rev() {
            acc = acc.mul(&lin, f).add(&Self::constant(coeff, f), f);
        }
        acc
    }
}

pub fn lagrange_interpolate(points: &[(u64, u64)], f: Field) -> Poly {
    let n = points.len();
    let mut total = Poly::zero();
    for i in 0..n {
        let (xi, yi) = points[i];
        if yi == 0 {
            continue;
        }
        let mut num = Poly::constant(1, f);
        let mut den = 1u64;
        for (j, &(xj, _)) in points.iter().enumerate() {
            if i == j {
                continue;
            }
            num = num.mul(&Poly::from_coeffs(vec![f.neg(xj), 1], f), f);
            den = f.mul(den, f.sub(xi, xj));
        }
        let scale = f.mul(yi, f.inv(den));
        total = total.add(&num.scale(scale, f), f);
    }
    total
}

/// Exact Cantor-Zassenhaus distinct root finder over F_p.
pub fn find_roots_fp(poly: &Poly, f: Field, rng: &mut SplitMix64) -> Vec<u64> {
    if poly.is_zero() || poly.deg() == 0 {
        return Vec::new();
    }
    let m = poly.monic(f);
    // Compute g = gcd(m(Y), Y^p - Y)
    let x_poly = Poly::x_monomial();
    let xp = x_poly.pow_mod(f.p, &m, f);
    let xp_minus_x = xp.sub(&x_poly, f);
    let g = m.gcd(&xp_minus_x, f);
    let mut roots = Vec::new();
    let mut stack = vec![g];
    let exp = (f.p - 1) / 2;
    while let Some(cur) = stack.pop() {
        if cur.is_zero() || cur.deg() == 0 {
            continue;
        }
        if cur.deg() == 1 {
            // cur(Y) = Y + c0 => root = -c0
            let r = f.neg(*cur.c.first().unwrap_or(&0));
            roots.push(r);
            continue;
        }
        // Check if 0 is a root first
        if cur.c[0] == 0 {
            roots.push(0);
            let shifted = Poly {
                c: cur.c[1..].to_vec(),
            };
            stack.push(shifted);
            continue;
        }
        // Split cur via gcd(cur, (Y + a)^((p-1)/2) - 1)
        let mut split_done = false;
        for _ in 0..64 {
            let a = rng.gen_range(f.p);
            let lin = Poly::from_coeffs(vec![a, 1], f);
            let h = lin.pow_mod(exp, &cur, f).sub(&Poly::constant(1, f), f);
            let d = cur.gcd(&h, f);
            if d.deg() > 0 && d.deg() < cur.deg() {
                let (q, _) = cur.div_rem(&d, f);
                stack.push(d);
                stack.push(q);
                split_done = true;
                break;
            }
        }
        assert!(split_done, "Cantor-Zassenhaus failed to split square-free root product");
    }
    roots.sort_unstable();
    roots.dedup();
    for &r in &roots {
        assert_eq!(poly.eval(r, f), 0, "extracted root failed evaluation check");
    }
    roots
}

/// Rational reconstruction via Extended Euclidean Algorithm:
/// Given S(T) mod T^M and max_deg d (with 2*d + 1 <= M), find (u, v) with
/// deg(u) <= d, deg(v) <= d, v monic, v(T) * S(T) == u(T) (mod T^M).
pub fn pade_reconstruct(series: &[u64], d_max: usize, f: Field) -> Option<(Poly, Poly)> {
    let m = series.len();
    assert!(m > 2 * d_max);
    let mut r0 = vec![0u64; m + 1];
    r0[m] = 1;
    let mut r_prev = Poly { c: r0 };
    let mut r_curr = Poly::from_coeffs(series.to_vec(), f);
    let mut t_prev = Poly::zero();
    let mut t_curr = Poly::constant(1, f);

    while !r_curr.is_zero() && r_curr.deg() > d_max {
        let (q, r_next) = r_prev.div_rem(&r_curr, f);
        let t_next = t_prev.sub(&q.mul(&t_curr, f), f);
        r_prev = r_curr;
        r_curr = r_next;
        t_prev = t_curr;
        t_curr = t_next;
    }

    if t_curr.is_zero() || t_curr.deg() > d_max {
        return None;
    }
    // Cancel common factor gcd(r_curr, t_curr)
    let g = r_curr.gcd(&t_curr, f);
    let u = if g.deg() > 0 {
        r_curr.div_rem(&g, f).0
    } else {
        r_curr
    };
    let v = if g.deg() > 0 {
        t_curr.div_rem(&g, f).0
    } else {
        t_curr
    };
    if v.is_zero() {
        return None;
    }
    let inv_lc = f.inv(v.lead());
    let u_norm = u.scale(inv_lc, f);
    let v_norm = v.scale(inv_lc, f);
    // Verify u(T) == v(T) * S(T) mod T^m
    let prod = v_norm.mul(&Poly::from_coeffs(series.to_vec(), f), f);
    for k in 0..m {
        let pk = *prod.c.get(k).unwrap_or(&0);
        let uk = *u_norm.c.get(k).unwrap_or(&0);
        if pk != uk {
            return None;
        }
    }
    Some((u_norm, v_norm))
}

// ============================================================================
// 4. Exact Bivariate Polynomials Q(X, Y) over F_p[X, Y] & Roth-Ruckenstein
// ============================================================================

#[derive(Clone, Debug)]
pub struct BiPoly {
    /// q[j] is the univariate polynomial in X multiplying Y^j.
    pub q: Vec<Poly>,
}

impl BiPoly {
    pub fn trim(&mut self) {
        for p in &mut self.q {
            p.trim();
        }
        while self.q.last().is_some_and(|p| p.is_zero()) {
            self.q.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.q.is_empty()
    }

    pub fn deg_y(&self) -> usize {
        if self.q.is_empty() {
            0
        } else {
            self.q.len() - 1
        }
    }

    pub fn lead_y(&self) -> Poly {
        self.q.last().cloned().unwrap_or_else(Poly::zero)
    }

    /// Evaluate exact (a, b)-th Hasse derivative D_{a,b} Q(x0, y0) mod p.
    pub fn hasse_deriv(&self, a: usize, b: usize, x0: u64, y0: u64, binom: &[Vec<u64>], f: Field) -> u64 {
        let mut x_pows = vec![1u64; 1];
        let mut max_i = 0usize;
        for p in &self.q {
            if p.c.len() > max_i {
                max_i = p.c.len();
            }
        }
        if max_i > 1 {
            x_pows.resize(max_i, 1);
            for k in 1..max_i {
                x_pows[k] = f.mul(x_pows[k - 1], x0);
            }
        }
        let mut y_pows = vec![1u64; self.q.len().max(1)];
        for k in 1..self.q.len() {
            y_pows[k] = f.mul(y_pows[k - 1], y0);
        }

        let mut total = 0u64;
        for (j, px) in self.q.iter().enumerate() {
            if j < b {
                continue;
            }
            let cj = f.mul(binom[j][b], y_pows[j - b]);
            if cj == 0 {
                continue;
            }
            let mut inner = 0u64;
            for (i, &coeff) in px.c.iter().enumerate() {
                if i < a || coeff == 0 {
                    continue;
                }
                let term = f.mul(coeff, f.mul(binom[i][a], x_pows[i - a]));
                inner = f.add(inner, term);
            }
            total = f.add(total, f.mul(inner, cj));
        }
        total
    }

    /// Evaluate Q(X, f(X)) in F_p[X].
    pub fn eval_y_poly(&self, y_poly: &Poly, f: Field) -> Poly {
        let mut acc = Poly::zero();
        for qj in self.q.iter().rev() {
            acc = acc.mul(y_poly, f).add(qj, f);
        }
        acc
    }

    /// Evaluate cleared rational substitution v(X)^ell * Q(X, u(X)/v(X)) in F_p[X].
    pub fn eval_y_rational(&self, u: &Poly, v: &Poly, f: Field) -> Poly {
        if self.is_zero() {
            return Poly::zero();
        }
        let ell = self.deg_y();
        let mut u_pows = Vec::with_capacity(ell + 1);
        let mut v_pows = Vec::with_capacity(ell + 1);
        u_pows.push(Poly::constant(1, f));
        v_pows.push(Poly::constant(1, f));
        for _ in 0..ell {
            u_pows.push(u_pows.last().unwrap().mul(u, f));
            v_pows.push(v_pows.last().unwrap().mul(v, f));
        }
        let mut acc = Poly::zero();
        for (j, qj) in self.q.iter().enumerate() {
            if qj.is_zero() {
                continue;
            }
            let term = qj.mul(&u_pows[j], f).mul(&v_pows[ell - j], f);
            acc = acc.add(&term, f);
        }
        acc
    }

    /// Return Q(x0 + T, Y).
    pub fn shift_x(&self, x0: u64, f: Field) -> Self {
        let mut out = BiPoly {
            q: self.q.iter().map(|p| p.shift(x0, f)).collect(),
        };
        out.trim();
        out
    }

    /// Evaluate univariate Q(0, Y).
    pub fn eval_x_zero(&self, f: Field) -> Poly {
        let c: Vec<u64> = self
            .q
            .iter()
            .map(|p| *p.c.first().unwrap_or(&0))
            .collect();
        Poly::from_coeffs(c, f)
    }

    /// Divide out largest power of X dividing Q(X, Y).
    pub fn strip_x_factor(&self) -> Self {
        let mut min_x = usize::MAX;
        for p in &self.q {
            if let Some(pos) = p.c.iter().position(|&v| v != 0) {
                if pos < min_x {
                    min_x = pos;
                }
            }
        }
        if min_x == 0 || min_x == usize::MAX {
            return self.clone();
        }
        let q = self
            .q
            .iter()
            .map(|p| {
                if p.c.len() <= min_x {
                    Poly::zero()
                } else {
                    Poly {
                        c: p.c[min_x..].to_vec(),
                    }
                }
            })
            .collect();
        let mut out = BiPoly { q };
        out.trim();
        out
    }

    /// Substitute Y -> r + X * Y and strip maximal power of X.
    pub fn subst_y_linear_and_strip(&self, r: u64, binom: &[Vec<u64>], f: Field) -> Self {
        let ell = self.deg_y();
        let mut new_q = vec![Poly::zero(); ell + 1];
        for (j, qj) in self.q.iter().enumerate() {
            if qj.is_zero() {
                continue;
            }
            // (r + X*Y)^j = sum_{k=0}^j binom(j, k) * r^(j-k) * X^k * Y^k
            let mut r_pows = vec![1u64; j + 1];
            for m in 1..=j {
                r_pows[m] = f.mul(r_pows[m - 1], r);
            }
            for k in 0..=j {
                let scale = f.mul(binom[j][k], r_pows[j - k]);
                if scale == 0 {
                    continue;
                }
                let scaled = qj.scale(scale, f);
                if scaled.is_zero() {
                    continue;
                }
                // Multiply by X^k
                let mut shifted = vec![0u64; k + scaled.c.len()];
                shifted[k..].copy_from_slice(&scaled.c);
                new_q[k] = new_q[k].add(&Poly { c: shifted }, f);
            }
        }
        let mut out = BiPoly { q: new_q };
        out.trim();
        out.strip_x_factor()
    }
}

/// Exact Roth-Ruckenstein factor extractor: finds ALL polynomials f(X) with
/// deg(f) <= d_max such that Q(X, f(X)) == 0 identically in F_p[X].
pub fn roth_ruckenstein_poly(
    q_orig: &BiPoly,
    d_max: usize,
    f: Field,
    rng: &mut SplitMix64,
) -> Vec<Poly> {
    if q_orig.is_zero() || q_orig.deg_y() == 0 {
        return Vec::new();
    }
    let binom = binom_table(q_orig.deg_y().max(4), f);
    let q0 = q_orig.strip_x_factor();
    let mut found = Vec::new();
    let mut seen: HashSet<Poly> = HashSet::new();
    let mut prefix = Vec::with_capacity(d_max + 1);

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        q_cur: &BiPoly,
        depth: usize,
        d_max: usize,
        prefix: &mut Vec<u64>,
        q_orig: &BiPoly,
        binom: &[Vec<u64>],
        f: Field,
        rng: &mut SplitMix64,
        found: &mut Vec<Poly>,
        seen: &mut HashSet<Poly>,
    ) {
        let g = q_cur.eval_x_zero(f);
        let roots = find_roots_fp(&g, f, rng);
        for r in roots {
            prefix.push(r);
            // Check if current prefix is already an exact root of Q(X, Y)
            let cand = Poly::from_coeffs(prefix.clone(), f);
            if !seen.contains(&cand) && q_orig.eval_y_poly(&cand, f).is_zero() {
                seen.insert(cand.clone());
                found.push(cand);
            }
            if depth < d_max {
                let q_next = q_cur.subst_y_linear_and_strip(r, binom, f);
                if !q_next.is_zero() {
                    dfs(
                        &q_next,
                        depth + 1,
                        d_max,
                        prefix,
                        q_orig,
                        binom,
                        f,
                        rng,
                        found,
                        seen,
                    );
                }
            }
            prefix.pop();
        }
    }

    dfs(
        &q0, 0, d_max, &mut prefix, q_orig, &binom, f, rng, &mut found, &mut seen,
    );
    found
}

/// Exact Roth-Ruckenstein power-series extractor up to precision T^(prec) (length = prec),
/// used for rational factor extraction v(X) Y - u(X) | Q(X, Y).
pub fn roth_ruckenstein_series(
    q_shifted: &BiPoly,
    prec: usize,
    f: Field,
    rng: &mut SplitMix64,
) -> Vec<Vec<u64>> {
    if q_shifted.is_zero() || q_shifted.deg_y() == 0 || prec == 0 {
        return Vec::new();
    }
    let binom = binom_table(q_shifted.deg_y().max(4), f);
    let q0 = q_shifted.strip_x_factor();
    let mut series_list = Vec::new();
    let mut prefix = Vec::with_capacity(prec);

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        q_cur: &BiPoly,
        depth: usize,
        prec: usize,
        prefix: &mut Vec<u64>,
        binom: &[Vec<u64>],
        f: Field,
        rng: &mut SplitMix64,
        out: &mut Vec<Vec<u64>>,
    ) {
        if out.len() >= 128 {
            return;
        }
        let g = q_cur.eval_x_zero(f);
        let roots = find_roots_fp(&g, f, rng);
        for r in roots {
            prefix.push(r);
            if depth + 1 == prec {
                out.push(prefix.clone());
            } else {
                // Check if Y == r is an exact root of q_cur (exact terminating polynomial)
                if q_cur.eval_y_poly(&Poly::constant(r, f), f).is_zero() {
                    let mut full = prefix.clone();
                    full.resize(prec, 0);
                    out.push(full);
                }
                let q_next = q_cur.subst_y_linear_and_strip(r, binom, f);
                if !q_next.is_zero() && q_next.deg_y() > 0 {
                    dfs(&q_next, depth + 1, prec, prefix, binom, f, rng, out);
                }
            }
            prefix.pop();
        }
    }

    dfs(&q0, 0, prec, &mut prefix, &binom, f, rng, &mut series_list);
    series_list
}

// ============================================================================
// 5. Fast Exact Homogeneous Nullspace Solver over F_p
// ============================================================================

/// Find a guaranteed nonzero vector v in F_p^ncols such that A * v = 0 mod p.
/// Requires ncols > nrows (or rank < ncols).
pub fn find_nullspace_vector(mat: &mut [Vec<u64>], ncols: usize, f: Field) -> Option<Vec<u64>> {
    let nrows = mat.len();
    let mut pivot_cols = Vec::with_capacity(nrows);
    let mut row = 0usize;

    for col in 0..ncols {
        if row >= nrows {
            break;
        }
        let mut piv = None;
        for (r, rvec) in mat.iter().enumerate().skip(row) {
            if rvec[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(piv_r) = piv else {
            continue;
        };
        mat.swap(row, piv_r);
        let inv_p = f.inv(mat[row][col]);
        if inv_p != 1 {
            for val in mat[row][col..ncols].iter_mut() {
                if *val != 0 {
                    *val = f.mul(*val, inv_p);
                }
            }
        }
        let p = f.p;
        let use_fast = p < (1u64 << 24);
        let mu = f.barrett_mu;
        let (top, bot) = mat.split_at_mut(row + 1);
        let piv_row = &top[row];
        for rvec in bot.iter_mut() {
            let factor = rvec[col];
            if factor == 0 {
                continue;
            }
            let neg_factor = p - factor;
            rvec[col] = 0;
            if use_fast {
                for k in (col + 1)..ncols {
                    let pv = piv_row[k];
                    if pv != 0 {
                        let x = rvec[k] + neg_factor * pv;
                        let q = ((x as u128 * mu) >> 64) as u64;
                        let mut rem = x - q * p;
                        if rem >= p {
                            rem -= p;
                        }
                        rvec[k] = rem;
                    }
                }
            } else {
                for k in (col + 1)..ncols {
                    let pv = piv_row[k];
                    if pv != 0 {
                        rvec[k] = f.add(rvec[k], f.mul(neg_factor, pv));
                    }
                }
            }
        }
        pivot_cols.push((row, col));
        row += 1;
    }

    let pivot_set: HashSet<usize> = pivot_cols.iter().map(|&(_, c)| c).collect();
    let free_col = (0..ncols).rfind(|c| !pivot_set.contains(c))?;

    let mut v = vec![0u64; ncols];
    v[free_col] = 1;
    for &(r, pcol) in pivot_cols.iter().rev() {
        let mut sum = 0u64;
        for (c, &vc) in v.iter().enumerate().skip(pcol + 1) {
            let a = mat[r][c];
            if a != 0 && vc != 0 {
                sum = f.add(sum, f.mul(a, vc));
            }
        }
        v[pcol] = f.neg(sum);
    }
    Some(v)
}

// ============================================================================
// 6. Guruswami-Sudan Polynomial & Rational List-Decoders + Berlekamp-Welch
// ============================================================================

#[derive(Clone, Debug)]
pub struct GsPolyResult {
    pub weighted_deg: usize,
    pub ell: usize,
    pub num_monomials: usize,
    pub num_constraints: usize,
    pub hasse_max_residual: u64,
    pub q_x0_root_count: usize,
    pub extracted: Vec<(Poly, usize)>, // (f, agreement_count)
}

pub fn gs_min_weighted_deg(n: usize, d: usize, s: usize) -> (usize, usize, usize, usize) {
    let constraints = n * s * (s + 1) / 2;
    let mut big_d = 1usize;
    loop {
        let ell = big_d / d;
        let mut mons = 0usize;
        for j in 0..=ell {
            mons += big_d - j * d + 1;
        }
        if mons > constraints {
            return (big_d, ell, mons, constraints);
        }
        big_d += 1;
    }
}

pub fn gs_list_decode_poly(
    points: &[(u64, u64)],
    d: usize,
    s: usize,
    f: Field,
    rng: &mut SplitMix64,
) -> GsPolyResult {
    let n = points.len();
    let (big_d, ell, num_monomials, num_constraints) = gs_min_weighted_deg(n, d, s);
    let mut mons = Vec::with_capacity(num_monomials);
    for j in 0..=ell {
        for i in 0..=(big_d - j * d) {
            mons.push((i, j));
        }
    }
    let binom = binom_table(big_d.max(ell).max(s), f);
    let mut mat = vec![vec![0u64; num_monomials]; num_constraints];
    let mut r_idx = 0usize;
    let mut x_pows = vec![1u64; big_d + 1];
    let mut y_pows = vec![1u64; ell + 1];

    for &(xi, yi) in points {
        x_pows[0] = 1;
        for k in 1..=big_d {
            x_pows[k] = f.mul(x_pows[k - 1], xi);
        }
        y_pows[0] = 1;
        for k in 1..=ell {
            y_pows[k] = f.mul(y_pows[k - 1], yi);
        }
        for a in 0..s {
            for b in 0..(s - a) {
                let row = &mut mat[r_idx];
                for (col, &(i, j)) in mons.iter().enumerate() {
                    if i >= a && j >= b {
                        let c1 = f.mul(binom[i][a], binom[j][b]);
                        let p1 = f.mul(x_pows[i - a], y_pows[j - b]);
                        row[col] = f.mul(c1, p1);
                    }
                }
                r_idx += 1;
            }
        }
    }

    let vec_q = find_nullspace_vector(&mut mat, num_monomials, f)
        .expect("underdetermined GS system must have nonzero nullspace");
    let mut q_polys = vec![vec![0u64; big_d + 1]; ell + 1];
    for (col, &(i, j)) in mons.iter().enumerate() {
        q_polys[j][i] = vec_q[col];
    }
    let mut q_bi = BiPoly {
        q: q_polys
            .into_iter()
            .map(|c| Poly::from_coeffs(c, f))
            .collect(),
    };
    q_bi.trim();
    assert!(!q_bi.is_zero(), "interpolated Q(X, Y) must be nonzero");

    // Verify ALL Hasse-derivative vanishing constraints identically
    let mut hasse_max_residual = 0u64;
    for &(xi, yi) in points {
        for a in 0..s {
            for b in 0..(s - a) {
                let val = q_bi.hasse_deriv(a, b, xi, yi, &binom, f);
                if val > hasse_max_residual {
                    hasse_max_residual = val;
                }
            }
        }
    }

    // Diagnostic: root count of Q(x0, Y) at smallest x0 with lc_Y(Q)(x0) != 0
    let lc_y = q_bi.lead_y();
    let mut x0 = 0u64;
    while x0 < f.p && lc_y.eval(x0, f) == 0 {
        x0 += 1;
    }
    let q_at_x0 = Poly::from_coeffs(
        q_bi.q.iter().map(|p| p.eval(x0, f)).collect(),
        f,
    );
    let q_x0_root_count = find_roots_fp(&q_at_x0, f, rng).len();

    let factors = roth_ruckenstein_poly(&q_bi, d, f, rng);
    let mut extracted = Vec::with_capacity(factors.len());
    for cand in factors {
        let agree = points
            .iter()
            .filter(|&&(x, y)| cand.eval(x, f) == y)
            .count();
        extracted.push((cand, agree));
    }

    GsPolyResult {
        weighted_deg: big_d,
        ell,
        num_monomials,
        num_constraints,
        hasse_max_residual,
        q_x0_root_count,
        extracted,
    }
}

/// Exact Berlekamp-Welch unique decoder for degree-d RS codes over F_p.
/// Returns Some(f) iff a degree-<=d polynomial agrees on >= n - floor((n-d-1)/2) points.
pub fn berlekamp_welch_decode(points: &[(u64, u64)], d: usize, f: Field) -> Option<Poly> {
    let n = points.len();
    if n <= d {
        return None;
    }
    let e = (n - d - 1) / 2;
    // Unknowns: E_0..E_e (e+1), N_0..N_{d+e} (d+e+1); total = d + 2*e + 2 > n
    let ncols = (e + 1) + (d + e + 1);
    let mut mat = vec![vec![0u64; ncols]; n];
    for (r, &(xi, yi)) in points.iter().enumerate() {
        let mut xp = 1u64;
        for cell in mat[r].iter_mut().take(e + 1) {
            *cell = f.mul(yi, xp);
            xp = f.mul(xp, xi);
        }
        let mut xp2 = 1u64;
        for j in 0..=(d + e) {
            mat[r][e + 1 + j] = f.neg(xp2);
            xp2 = f.mul(xp2, xi);
        }
    }
    let v = find_nullspace_vector(&mut mat, ncols, f)?;
    let e_poly = Poly::from_coeffs(v[0..=e].to_vec(), f);
    let n_poly = Poly::from_coeffs(v[(e + 1)..ncols].to_vec(), f);
    if e_poly.is_zero() {
        return None;
    }
    let (quot, rem) = n_poly.div_rem(&e_poly, f);
    if !rem.is_zero() || quot.deg() > d {
        return None;
    }
    let agree = points
        .iter()
        .filter(|&&(x, y)| quot.eval(x, f) == y)
        .count();
    if agree >= n - e {
        Some(quot)
    } else {
        None
    }
}

#[derive(Clone, Debug)]
pub struct GsRationalResult {
    pub num_monomials: usize,
    pub num_constraints: usize,
    pub hasse_max_residual: u64,
    pub extracted: Vec<(Poly, Poly, usize)>, // (u, v_monic, agreement)
}

/// Exact multiplicity-s bidegree-(dx, ell) rational Guruswami-Sudan list-decoder.
pub fn gs_list_decode_rational(
    points: &[(u64, u64)],
    d_max: usize,
    s: usize,
    ell: usize,
    dx: usize,
    f: Field,
    rng: &mut SplitMix64,
) -> GsRationalResult {
    let n = points.len();
    let num_monomials = (dx + 1) * (ell + 1);
    let num_constraints = n * s * (s + 1) / 2;
    assert!(
        num_monomials > num_constraints,
        "rational GS requires (dx+1)*(ell+1) > n*s*(s+1)/2"
    );

    let binom = binom_table(dx.max(ell).max(s), f);
    let mut mat = vec![vec![0u64; num_monomials]; num_constraints];
    let mut x_pows = vec![1u64; dx + 1];
    let mut y_pows = vec![1u64; ell + 1];
    let mut r_idx = 0usize;

    for &(xi, yi) in points {
        x_pows[0] = 1;
        for k in 1..=dx {
            x_pows[k] = f.mul(x_pows[k - 1], xi);
        }
        y_pows[0] = 1;
        for k in 1..=ell {
            y_pows[k] = f.mul(y_pows[k - 1], yi);
        }
        for a in 0..s {
            for b in 0..(s - a) {
                let row = &mut mat[r_idx];
                for j in b..=ell {
                    let cj = f.mul(binom[j][b], y_pows[j - b]);
                    if cj == 0 {
                        continue;
                    }
                    let base = j * (dx + 1);
                    for i in a..=dx {
                        let ci = f.mul(binom[i][a], x_pows[i - a]);
                        row[base + i] = f.mul(ci, cj);
                    }
                }
                r_idx += 1;
            }
        }
    }

    let vec_q = find_nullspace_vector(&mut mat, num_monomials, f)
        .expect("underdetermined rational GS system must have nonzero nullspace");
    let mut q_polys = Vec::with_capacity(ell + 1);
    for j in 0..=ell {
        let base = j * (dx + 1);
        q_polys.push(Poly::from_coeffs(vec_q[base..(base + dx + 1)].to_vec(), f));
    }
    let mut q_bi = BiPoly { q: q_polys };
    q_bi.trim();
    assert!(!q_bi.is_zero(), "rational Q(X, Y) must be nonzero");

    let mut hasse_max_residual = 0u64;
    for &(xi, yi) in points {
        for a in 0..s {
            for b in 0..(s - a) {
                let val = q_bi.hasse_deriv(a, b, xi, yi, &binom, f);
                if val > hasse_max_residual {
                    hasse_max_residual = val;
                }
            }
        }
    }

    // Pick a non-pole shift x0 where lc_Y(Q)(x0) != 0 (guarantees v(x0) != 0!)
    let lc_y = q_bi.lead_y();
    let mut x0 = 0u64;
    while x0 < f.p && lc_y.eval(x0, f) == 0 {
        x0 += 1;
    }
    assert!(x0 < f.p, "no non-pole evaluation point found");

    let q_shifted = q_bi.shift_x(x0, f);
    let prec = 2 * d_max + 1;
    let series_list = roth_ruckenstein_series(&q_shifted, prec, f, rng);

    let mut extracted = Vec::new();
    let mut seen: HashSet<(Poly, Poly)> = HashSet::new();
    let neg_x0 = f.neg(x0);
    for ser in series_list {
        if let Some((u_t, v_t)) = pade_reconstruct(&ser, d_max, f) {
            let u_x = u_t.shift(neg_x0, f);
            let v_x = v_t.shift(neg_x0, f);
            if v_x.is_zero() {
                continue;
            }
            let inv_lc = f.inv(v_x.lead());
            let u_norm = u_x.scale(inv_lc, f);
            let v_norm = v_x.scale(inv_lc, f);
            if seen.contains(&(u_norm.clone(), v_norm.clone())) {
                continue;
            }
            if q_bi.eval_y_rational(&u_norm, &v_norm, f).is_zero() {
                let agree = points
                    .iter()
                    .filter(|&&(x, y)| {
                        let vx = v_norm.eval(x, f);
                        vx != 0 && f.mul(vx, y) == u_norm.eval(x, f)
                    })
                    .count();
                seen.insert((u_norm.clone(), v_norm.clone()));
                extracted.push((u_norm, v_norm, agree));
            }
        }
    }

    GsRationalResult {
        num_monomials,
        num_constraints,
        hasse_max_residual,
        extracted,
    }
}

// ============================================================================
// 7. Short-Weierstrass Elliptic Curves E(F_p), Lattes Maps & Pollard Rho W=16
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub f: Field,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let lhs = self.f.sq(y);
                let rhs = self.f.add(
                    self.f.add(self.f.mul(self.f.sq(x), x), self.f.mul(self.a, x)),
                    self.b,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, self.f.neg(y)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if self.f.add(y1, y2) == 0 {
                        return Point::Infinity;
                    }
                    let num = self.f.add(self.f.mul(3, self.f.sq(x1)), self.a);
                    let den = self.f.add(y1, y1);
                    let lam = self.f.mul(num, self.f.inv(den));
                    let x3 = self.f.sub(self.f.sq(lam), self.f.add(x1, x1));
                    let y3 = self.f.sub(self.f.mul(lam, self.f.sub(x1, x3)), y1);
                    Point::Affine(x3, y3)
                } else {
                    let lam = self.f.mul(self.f.sub(y2, y1), self.f.inv(self.f.sub(x2, x1)));
                    let x3 = self.f.sub(self.f.sub(self.f.sq(lam), x1), x2);
                    let y3 = self.f.sub(self.f.mul(lam, self.f.sub(x1, x3)), y1);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add_c(&self, p1: Point, p2: Point, ctr: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if self.f.add(y1, y2) == 0 {
                        return Point::Infinity;
                    }
                    let x1sq = self.f.sq_c(x1, ctr);
                    let three_x1sq = self.f.add(self.f.add(x1sq, x1sq), x1sq);
                    let num = self.f.add(three_x1sq, self.a);
                    let den = self.f.add(y1, y1);
                    let inv_d = self.f.inv_c(den, ctr);
                    let lam = self.f.mul_c(num, inv_d, ctr);
                    let lam2 = self.f.sq_c(lam, ctr);
                    let x3 = self.f.sub(lam2, self.f.add(x1, x1));
                    let y3 = self.f.sub(self.f.mul_c(lam, self.f.sub(x1, x3), ctr), y1);
                    Point::Affine(x3, y3)
                } else {
                    let inv_dx = self.f.inv_c(self.f.sub(x2, x1), ctr);
                    let lam = self.f.mul_c(self.f.sub(y2, y1), inv_dx, ctr);
                    let lam2 = self.f.sq_c(lam, ctr);
                    let x3 = self.f.sub(self.f.sub(lam2, x1), x2);
                    let y3 = self.f.sub(self.f.mul_c(lam, self.f.sub(x1, x3), ctr), y1);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul_scalar(&self, pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Infinity;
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

    /// Exact Lattes rational map L_k(x) = u(x) / v(x) (v monic) for k in {2, 3}.
    pub fn lattes_map(&self, k: u64) -> (Poly, Poly) {
        let f = self.f;
        let a = self.a;
        let b = self.b;
        let x = Poly::x_monomial();
        let a2 = f.sq(a);
        let a3 = f.mul(a2, a);
        let b2 = f.sq(b);
        let ab = f.mul(a, b);
        let psi2_sq = Poly::from_coeffs(
            vec![f.mul(4, b), f.mul(4, a), 0, 4],
            f,
        );
        match k {
            2 => {
                // phi_2(x) = x^4 - 2 A x^2 - 8 B x + A^2
                let phi2 = Poly::from_coeffs(
                    vec![a2, f.neg(f.mul(8, b)), f.neg(f.mul(2, a)), 0, 1],
                    f,
                );
                let inv_lc = f.inv(psi2_sq.lead());
                (phi2.scale(inv_lc, f), psi2_sq.scale(inv_lc, f))
            }
            3 => {
                // psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2
                let psi3 = Poly::from_coeffs(
                    vec![f.neg(a2), f.mul(12, b), f.mul(6, a), 0, 3],
                    f,
                );
                let psi3_sq = psi3.mul(&psi3, f);
                // psi_4 / (2 y) = 2 (x^6 + 5 A x^4 + 20 B x^3 - 5 A^2 x^2 - 4 A B x - 8 B^2 - A^3)
                let c0 = f.sub(f.neg(f.mul(8, b2)), a3);
                let c1 = f.neg(f.mul(4, ab));
                let c2 = f.neg(f.mul(5, a2));
                let c3 = f.mul(20, b);
                let c4 = f.mul(5, a);
                let psi4_over_2y = Poly::from_coeffs(
                    vec![c0, c1, c2, c3, c4, 0, 1],
                    f,
                )
                .scale(2, f);
                // phi_3(x) = x * psi_3^2 - psi_2^2 * (psi_4 / (2y))
                let phi3 = x.mul(&psi3_sq, f).sub(&psi2_sq.mul(&psi4_over_2y, f), f);
                let inv_lc = f.inv(psi3_sq.lead());
                (phi3.scale(inv_lc, f), psi3_sq.scale(inv_lc, f))
            }
            _ => panic!("lattes_map implemented for k in {{2, 3}}"),
        }
    }
}

fn find_point_on_curve(f: Field, a: u64, b: u64, rng: &mut SplitMix64) -> Point {
    loop {
        let x = rng.gen_range(f.p);
        let rhs = f.add(f.add(f.mul(f.sq(x), x), f.mul(a, x)), b);
        if let Some(y) = f.sqrt(rhs) {
            if y != 0 {
                return Point::Affine(x, y);
            }
        }
    }
}

fn count_curve_order_exact_small(f: Field, a: u64, b: u64) -> u64 {
    let mut count = 1i64;
    for x in 0..f.p {
        let rhs = f.add(f.add(f.mul(f.sq(x), x), f.mul(a, x)), b);
        count += 1 + f.legendre(rhs) as i64;
    }
    count as u64
}

/// Fast Hasse-interval BSGS point-order finder for prime-order screening up to 24b.
/// Returns Some(N) iff N is prime and equals the exact group order #E(F_p).
fn detect_prime_order_bsgs(f: Field, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let tmp = Curve {
        f,
        a,
        b,
        order: 0,
        gen: Point::Infinity,
    };
    let pt = find_point_on_curve(f, a, b, rng);
    let two_sqrt_p = (2.0 * (f.p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (f.p + 1).saturating_sub(two_sqrt_p);
    let hi = f.p + 1 + two_sqrt_p;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: [j]P for j = 0..m-1
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize * 2);
    let mut cur = Point::Infinity;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, pt);
    }
    let step = tmp.neg(cur); // -[m]P
    let mut giant = tmp.neg(tmp.mul_scalar(pt, lo)); // -[lo]P so giant == [j]P <=> [lo + i*m + j]P == O
    let mut candidates = Vec::new();
    let num_giant = width / m + 2;
    for i in 0..=num_giant {
        if let Some(&j) = baby.get(&giant) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && tmp.mul_scalar(pt, cand) == Point::Infinity {
                candidates.push(cand);
            }
        }
        giant = tmp.add(giant, step);
    }
    // For a prime-order curve, the order N is the UNIQUE multiple of ord(P) in [lo, hi]
    // and must itself be prime.
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() != 1 {
        return None;
    }
    let n = candidates[0];
    if !is_prime_u64(n) {
        return None;
    }
    // Confirm a second independent random point also has order dividing n
    for _ in 0..3 {
        let q = find_point_on_curve(f, a, b, rng);
        if tmp.mul_scalar(q, n) != Point::Infinity {
            return None;
        }
    }
    Some((n, pt))
}

pub fn sample_prime_order_curve(
    bits: u32,
    require_n_lt_p: bool,
    rng: &mut SplitMix64,
) -> Curve {
    loop {
        let p = sample_prime_bits(bits, rng);
        let f = Field::new(p);
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Non-singular and j not in {0, 1728} (guaranteed since a != 0 and b != 0)
            let disc = f.add(f.mul(4, f.mul(f.sq(a), a)), f.mul(27, f.sq(b)));
            if disc == 0 {
                continue;
            }
            if bits <= 15 {
                let order = count_curve_order_exact_small(f, a, b);
                if is_prime_u64(order) && (!require_n_lt_p || order < p) {
                    let gen = find_point_on_curve(f, a, b, rng);
                    let curve = Curve { f, a, b, order, gen };
                    assert_eq!(curve.mul_scalar(gen, order), Point::Infinity);
                    return curve;
                }
            } else if let Some((order, gen)) = detect_prime_order_bsgs(f, a, b, rng) {
                if !require_n_lt_p || order < p {
                    let curve = Curve { f, a, b, order, gen };
                    assert_eq!(curve.mul_scalar(gen, order), Point::Infinity);
                    return curve;
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub peak_bytes: usize,
}

/// Teske W=16 adding-walk Pollard rho with Brent cycle detection and deterministic restarts.
pub fn pollard_rho_w16(curve: &Curve, target_q: Point, seed: u64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    let mut ctr = OpCounter::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    // Precompute W=16 random step points R_m = [alpha_m]G + [beta_m]Q
    let mut alphas = [0u64; W];
    let mut betas = [0u64; W];
    let mut r_pts = [Point::Infinity; W];
    for m in 0..W {
        alphas[m] = 1 + rng.gen_range(n - 1);
        betas[m] = 1 + rng.gen_range(n - 1);
        let pa = curve.mul_scalar(curve.gen, alphas[m]);
        let pb = curve.mul_scalar(target_q, betas[m]);
        r_pts[m] = curve.add(pa, pb);
    }

    let step_fn = |pt: Point, a: u64, b: u64, ctr: &mut OpCounter| -> (Point, u64, u64) {
        let idx = match pt {
            Point::Infinity => 0usize,
            Point::Affine(x, _) => (x as usize) & (W - 1),
        };
        let np = curve.add_c(pt, r_pts[idx], ctr);
        let na = (a + alphas[idx]) % n;
        let nb = (b + betas[idx]) % n;
        (np, na, nb)
    };

    let peak_bytes = std::mem::size_of_val(&alphas)
        + std::mem::size_of_val(&betas)
        + std::mem::size_of_val(&r_pts)
        + 128;

    loop {
        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(
            curve.mul_scalar(curve.gen, a0),
            curve.mul_scalar(target_q, b0),
        );

        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(p0, a0, b0, &mut ctr);
        total_steps += 1;

        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hare_p, hare_a, hare_b, &mut ctr);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_steps += 1;
        }

        let db = if hare_b >= tort_b {
            hare_b - tort_b
        } else {
            hare_b + n - tort_b
        };
        if db != 0 {
            let da = if tort_a >= hare_a {
                tort_a - hare_a
            } else {
                tort_a + n - hare_a
            };
            let fn_order = Field::new(n);
            let k_rec = fn_order.mul(da, fn_order.inv(db));
            let verified = curve.mul_scalar(curve.gen, k_rec) == target_q;
            return RhoResult {
                recovered_k: k_rec,
                verified,
                steps: total_steps,
                restarts,
                fmul: ctr.fmul,
                finv: ctr.finv,
                ops30: ctr.ops30(),
                peak_bytes,
            };
        }
        restarts += 1;
    }
}

// ============================================================================
// 8. Cauchy-Schwarz Shift-Overlap & Statistical Helpers
// ============================================================================

#[derive(Clone, Debug)]
pub struct ShiftOverlapAudit {
    pub size_s: usize,
    pub sum_nonzero_overlaps: u64,
    pub expected_sum: u64,
    pub sum_identity_ok: bool,
    pub max_nonzero_overlap: usize,
    pub pigeonhole_ceil: usize,
    pub pigeonhole_ok: bool,
}

/// Exact Cauchy-Schwarz shift-overlap check on S subset Z/NZ:
/// Computes sum_{a=1}^{N-1} |S cap (S - a)| and max_{a=1}^{N-1} |S cap (S - a)|.
pub fn audit_shift_overlap(n: usize, s_set: &[usize]) -> ShiftOverlapAudit {
    let m = s_set.len();
    let expected_sum = (m as u64) * (m.saturating_sub(1) as u64);
    if m < 2 {
        return ShiftOverlapAudit {
            size_s: m,
            sum_nonzero_overlaps: 0,
            expected_sum: 0,
            sum_identity_ok: true,
            max_nonzero_overlap: 0,
            pigeonhole_ceil: 0,
            pigeonhole_ok: true,
        };
    }
    // Count differences a = (y - x) mod N for all ordered pairs (x, y) in S x S with x != y.
    // For each a != 0, count[a] == |S cap (S - a)|!
    let mut counts = vec![0usize; n];
    for &x in s_set {
        for &y in s_set {
            if x != y {
                let a = if y >= x { y - x } else { y + n - x };
                counts[a] += 1;
            }
        }
    }
    let mut sum_nz = 0u64;
    let mut max_nz = 0usize;
    for &c in counts.iter().skip(1) {
        sum_nz += c as u64;
        if c > max_nz {
            max_nz = c;
        }
    }
    let pigeonhole_ceil = ((expected_sum as usize) + (n - 2)) / (n - 1);
    ShiftOverlapAudit {
        size_s: m,
        sum_nonzero_overlaps: sum_nz,
        expected_sum,
        sum_identity_ok: sum_nz == expected_sum,
        max_nonzero_overlap: max_nz,
        pigeonhole_ceil,
        pigeonhole_ok: max_nz >= pigeonhole_ceil,
    }
}

pub fn mean_and_std(xs: &[f64]) -> (f64, f64) {
    if xs.is_empty() {
        return (0.0, 0.0);
    }
    let n = xs.len() as f64;
    let mu = xs.iter().sum::<f64>() / n;
    if xs.len() < 2 {
        return (mu, 0.0);
    }
    let var = xs.iter().map(|&x| (x - mu) * (x - mu)).sum::<f64>() / (n - 1.0);
    (mu, var.sqrt())
}

pub fn two_sample_z(a: &[f64], b: &[f64]) -> f64 {
    let (ma, sa) = mean_and_std(a);
    let (mb, sb) = mean_and_std(b);
    let se = ((sa * sa) / (a.len().max(1) as f64) + (sb * sb) / (b.len().max(1) as f64)).sqrt();
    if se <= 1e-15 {
        0.0
    } else {
        (ma - mb) / se
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
        syy += (y - my) * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = (sse / df / sxx).sqrt();
    // Critical t_{0.975, df} (exact for common df, accurate approximation otherwise)
    let t_crit = match n - 2 {
        14 => 2.1448,
        18 => 2.1009,
        22 => 2.0739,
        62 => 1.9990,
        _ => 1.96 + 2.4 / df,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
    }
}

// ============================================================================
// 9. Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_barrett_and_field_inverses() {
        let mut rng = SplitMix64::new(12345);
        for bits in [12, 16, 20] {
            let p = sample_prime_bits(bits, &mut rng);
            let f = Field::new(p);
            for _ in 0..200 {
                let a = 1 + rng.gen_range(p - 1);
                let b = rng.gen_range(p);
                let prod = f.mul(a, b);
                assert_eq!(prod, ((a as u128 * b as u128) % p as u128) as u64);
                let inv = f.inv(a);
                assert_eq!(f.mul(a, inv), 1);
            }
        }
    }

    #[test]
    fn test_cantor_zassenhaus_and_pade() {
        let mut rng = SplitMix64::new(98765);
        let p = sample_prime_bits(18, &mut rng);
        let f = Field::new(p);
        let expected_roots = vec![0, 7, 42, 1337, p - 5];
        let mut poly = Poly::constant(1, f);
        for &r in &expected_roots {
            poly = poly.mul(&Poly::from_coeffs(vec![f.neg(r), 1], f), f);
        }
        // Multiply by an irreducible quadratic x^2 - non_residue
        let mut nr = 2u64;
        while f.legendre(nr) != -1 {
            nr += 1;
        }
        poly = poly.mul(&Poly::from_coeffs(vec![f.neg(nr), 0, 1], f), f);
        let got = find_roots_fp(&poly, f, &mut rng);
        assert_eq!(got, expected_roots);

        // Test Padé reconstruction of a random degree-(4, 3) rational function
        let u = Poly::from_coeffs(vec![11, 23, 5, 19, 1], f);
        let v = Poly::from_coeffs(vec![7, 13, 29, 1], f);
        let mut series = vec![0u64; 9];
        let inv_v0 = f.inv(v.c[0]);
        for m in 0..9 {
            let mut rhs = *u.c.get(m).unwrap_or(&0);
            for j in 1..=m.min(v.deg()) {
                rhs = f.sub(rhs, f.mul(v.c[j], series[m - j]));
            }
            series[m] = f.mul(rhs, inv_v0);
        }
        let (ru, rv) = pade_reconstruct(&series, 4, f).expect("pade must succeed");
        assert_eq!(ru, u);
        assert_eq!(rv, v);
    }

    #[test]
    fn test_gs_poly_list_decoding_75_percent_corruption() {
        let mut rng = SplitMix64::new(2026122501);
        let p = sample_prime_bits(16, &mut rng);
        let f = Field::new(p);
        // n=48, d=2, s=3, t=12 (75% corruption!)
        let planted = Poly::from_coeffs(vec![123, 456, 789], f);
        let mut pts = Vec::with_capacity(48);
        for i in 0..48u64 {
            let x = 100 + i * 17;
            let y = if i < 12 {
                planted.eval(x, f)
            } else {
                let mut noise = rng.gen_range(p);
                while noise == planted.eval(x, f) {
                    noise = rng.gen_range(p);
                }
                noise
            };
            pts.push((x, y));
        }
        // Berlekamp-Welch must fail at 75% corruption
        assert!(berlekamp_welch_decode(&pts, 2, f).is_none());
        // Guruswami-Sudan s=3 must recover exact planted polynomial
        let res = gs_list_decode_poly(&pts, 2, 3, f, &mut rng);
        assert_eq!(res.hasse_max_residual, 0);
        assert!(res.extracted.iter().any(|(g, agree)| g == &planted && *agree == 12));
    }

    #[test]
    fn test_gs_rational_lattes_k2_60_percent_corruption() {
        let mut rng = SplitMix64::new(2026122502);
        let curve = sample_prime_order_curve(16, false, &mut rng);
        let (u_true, v_true) = curve.lattes_map(2);
        let mut pts = Vec::with_capacity(80);
        let mut cur = curve.gen;
        let mut i = 0usize;
        while pts.len() < 80 {
            if let Point::Affine(x, _) = cur {
                if let Point::Affine(xk, _) = curve.mul_scalar(cur, 2) {
                    // Verify Lattes identity on every true point
                    let vx = v_true.eval(x, curve.f);
                    assert_ne!(vx, 0);
                    assert_eq!(curve.f.mul(vx, xk), u_true.eval(x, curve.f));
                    let y = if i < 32 {
                        xk
                    } else {
                        let mut noise = rng.gen_range(curve.f.p);
                        while noise == xk {
                            noise = rng.gen_range(curve.f.p);
                        }
                        noise
                    };
                    pts.push((x, y));
                    i += 1;
                }
            }
            cur = curve.add(cur, curve.gen);
        }
        let res = gs_list_decode_rational(&pts, 4, 2, 7, 30, curve.f, &mut rng);
        assert_eq!(res.hasse_max_residual, 0);
        assert!(res
            .extracted
            .iter()
            .any(|(u, v, agree)| u == &u_true && v == &v_true && *agree == 32));
    }

    #[test]
    fn test_gs_rational_lattes_k3_60_percent_corruption() {
        let mut rng = SplitMix64::new(2026122504);
        let curve = sample_prime_order_curve(16, false, &mut rng);
        let (u_true, v_true) = curve.lattes_map(3);
        let q3 = curve.mul_scalar(curve.gen, 3);
        let mut pts = Vec::with_capacity(150);
        let mut cur_p = curve.gen;
        let mut cur_q = q3;
        let mut seen = HashSet::new();
        while pts.len() < 150 {
            if let (Point::Affine(x, _), Point::Affine(xk, _)) = (cur_p, cur_q) {
                let vx = v_true.eval(x, curve.f);
                if vx != 0 && seen.insert(x) {
                    assert_eq!(curve.f.mul(vx, xk), u_true.eval(x, curve.f));
                    let y = if pts.len() < 60 {
                        xk
                    } else {
                        let mut noise = rng.gen_range(curve.f.p);
                        while noise == xk {
                            noise = rng.gen_range(curve.f.p);
                        }
                        noise
                    };
                    pts.push((x, y));
                }
            }
            cur_p = curve.add(cur_p, curve.gen);
            cur_q = curve.add(cur_q, q3);
        }
        let res = gs_list_decode_rational(&pts, 9, 2, 6, 64, curve.f, &mut rng);
        assert_eq!(res.hasse_max_residual, 0);
        assert!(res
            .extracted
            .iter()
            .any(|(u, v, agree)| u == &u_true && v == &v_true && *agree == 60));
    }

    #[test]
    fn test_cauchy_schwarz_shift_overlap_and_rho() {
        let mut rng = SplitMix64::new(2026122503);
        let curve = sample_prime_order_curve(12, true, &mut rng);
        let k_true = 1 + rng.gen_range(curve.order - 2);
        let q = curve.mul_scalar(curve.gen, k_true);
        let rho = pollard_rho_w16(&curve, q, 777);
        assert!(rho.verified);
        assert_eq!(rho.recovered_k, k_true);

        // Verify Cauchy-Schwarz shift-overlap identity on a test subset of Z/NZ
        let n = 101usize;
        let s: Vec<usize> = vec![1, 4, 9, 16, 25, 36, 49, 64, 81, 10, 20, 30, 40, 50];
        let aud = audit_shift_overlap(n, &s);
        assert!(aud.sum_identity_ok);
        assert!(aud.pigeonhole_ok);
        assert_eq!(aud.sum_nonzero_overlaps, 14 * 13);
    }
}
