#![forbid(unsafe_code)]

use std::collections::HashMap;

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

    pub fn next_range(&mut self, bound: u64) -> u64 {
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

#[inline]
pub fn mod_i128(x: i128, m: u64) -> u64 {
    let mm = m as i128;
    let r = x % mm;
    if r < 0 {
        (r + mm) as u64
    } else {
        r as u64
    }
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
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
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = pow_mod(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn kronecker_odd_prime(d: i64, p: u64) -> i8 {
    legendre_symbol(mod_i128(d as i128, p), p)
}

pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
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
    let mut r = pow_mod(a, q.div_ceil(2), p);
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

pub fn factor_u128(mut n: u128) -> Vec<(u128, u32)> {
    let mut res = Vec::new();
    let mut d = 2u128;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            res.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        res.push((n, 1));
    }
    res
}

pub fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

/// Exact class number h(D) for negative discriminant D < 0 (D = 0 or 1 mod 4) via reduced forms.
pub fn class_number_neg_disc(d: i64) -> u64 {
    debug_assert!(d < 0);
    let abs_d = (-d) as u64;
    let max_a = isqrt_u64(abs_d / 3);
    let mut h = 0u64;
    for a in 1..=max_a {
        let start_b = -(a as i64) + 1;
        let end_b = a as i64;
        for b in start_b..=end_b {
            let num = (b as i128) * (b as i128) - (d as i128);
            let denom = 4i128 * (a as i128);
            if num % denom != 0 {
                continue;
            }
            let c = (num / denom) as u64;
            if c < a {
                continue;
            }
            if a == c && b < 0 {
                continue;
            }
            if gcd_u64(a, gcd_u64(b.unsigned_abs(), c)) == 1 {
                h += 1;
            }
        }
    }
    h
}

/// Exact number of F_p-rational supersingular j-invariants (Delfs-Galbraith 2013 Thm 2.7).
pub fn expected_fp_ss_count(p: u64) -> u64 {
    let pi = p as i64;
    if p % 4 == 1 {
        class_number_neg_disc(-4 * pi) / 2
    } else if p % 8 == 3 {
        2 * class_number_neg_disc(-pi)
    } else {
        class_number_neg_disc(-pi)
    }
}

/// F_{p^2} = F_p[u] / (u^2 - non_res)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct Fp2Ctx {
    pub p: u64,
    pub non_res: u64,
}

impl Fp2Ctx {
    pub fn new(p: u64) -> Self {
        let non_res = if p % 4 == 3 {
            p - 1
        } else {
            let mut nr = 2u64;
            while legendre_symbol(nr, p) != -1 {
                nr += 1;
            }
            nr
        };
        Self { p, non_res }
    }

    pub fn zero(&self) -> Fp2 {
        Fp2 { c0: 0, c1: 0 }
    }

    pub fn one(&self) -> Fp2 {
        Fp2 { c0: 1, c1: 0 }
    }

    pub fn embed(&self, x: u64) -> Fp2 {
        Fp2 {
            c0: x % self.p,
            c1: 0,
        }
    }

    pub fn add(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: add_mod(a.c0, b.c0, self.p),
            c1: add_mod(a.c1, b.c1, self.p),
        }
    }

    pub fn sub(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: sub_mod(a.c0, b.c0, self.p),
            c1: sub_mod(a.c1, b.c1, self.p),
        }
    }

    pub fn neg(&self, a: Fp2) -> Fp2 {
        Fp2 {
            c0: if a.c0 == 0 { 0 } else { self.p - a.c0 },
            c1: if a.c1 == 0 { 0 } else { self.p - a.c1 },
        }
    }

    pub fn mul(&self, a: Fp2, b: Fp2) -> Fp2 {
        let a0b0 = mul_mod(a.c0, b.c0, self.p);
        let a1b1 = mul_mod(a.c1, b.c1, self.p);
        let nr_a1b1 = mul_mod(self.non_res, a1b1, self.p);
        let c0 = add_mod(a0b0, nr_a1b1, self.p);
        let c1 = add_mod(
            mul_mod(a.c0, b.c1, self.p),
            mul_mod(a.c1, b.c0, self.p),
            self.p,
        );
        Fp2 { c0, c1 }
    }

    pub fn sq(&self, a: Fp2) -> Fp2 {
        self.mul(a, a)
    }

    pub fn inv(&self, a: Fp2) -> Option<Fp2> {
        if a.c0 == 0 && a.c1 == 0 {
            return None;
        }
        let norm = sub_mod(
            mul_mod(a.c0, a.c0, self.p),
            mul_mod(self.non_res, mul_mod(a.c1, a.c1, self.p), self.p),
            self.p,
        );
        let inv_n = inv_mod(norm, self.p)?;
        Some(Fp2 {
            c0: mul_mod(a.c0, inv_n, self.p),
            c1: mul_mod(sub_mod(0, a.c1, self.p), inv_n, self.p),
        })
    }

    pub fn pow_counted(&self, mut base: Fp2, mut exp: u128, mul_ops: &mut u64) -> Fp2 {
        let mut acc = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
                *mul_ops += 1;
            }
            base = self.sq(base);
            *mul_ops += 1;
            exp >>= 1;
        }
        acc
    }

    pub fn sqrt(&self, a: Fp2) -> Option<Fp2> {
        if a.c0 == 0 && a.c1 == 0 {
            return Some(self.zero());
        }
        if a.c1 == 0 {
            if let Some(r) = sqrt_mod_prime(a.c0, self.p) {
                return Some(Fp2 { c0: r, c1: 0 });
            }
            let q = mul_mod(a.c0, inv_mod(self.non_res, self.p)?, self.p);
            let r = sqrt_mod_prime(q, self.p)?;
            return Some(Fp2 { c0: 0, c1: r });
        }
        let norm = sub_mod(
            mul_mod(a.c0, a.c0, self.p),
            mul_mod(self.non_res, mul_mod(a.c1, a.c1, self.p), self.p),
            self.p,
        );
        let delta = sqrt_mod_prime(norm, self.p)?;
        let inv2 = self.p.div_ceil(2);
        let cand1 = mul_mod(add_mod(a.c0, delta, self.p), inv2, self.p);
        let x = if let Some(r) = sqrt_mod_prime(cand1, self.p) {
            r
        } else {
            let cand2 = mul_mod(sub_mod(a.c0, delta, self.p), inv2, self.p);
            sqrt_mod_prime(cand2, self.p)?
        };
        let inv_2x = inv_mod(add_mod(x, x, self.p), self.p)?;
        let y = mul_mod(a.c1, inv_2x, self.p);
        Some(Fp2 { c0: x, c1: y })
    }
}

/// Polynomial over F_{p^2}: coeffs[i] is coefficient of X^i, trimmed so top coeff != 0.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Fp2Poly {
    pub coeffs: Vec<Fp2>,
}

impl Fp2Poly {
    pub fn trim(mut coeffs: Vec<Fp2>) -> Self {
        while let Some(last) = coeffs.last() {
            if last.c0 == 0 && last.c1 == 0 {
                coeffs.pop();
            } else {
                break;
            }
        }
        Self { coeffs }
    }

    pub fn degree(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn monic(&self, ctx: &Fp2Ctx) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let lc_inv = ctx.inv(*self.coeffs.last().unwrap()).unwrap();
        let coeffs = self.coeffs.iter().map(|&c| ctx.mul(c, lc_inv)).collect();
        Self::trim(coeffs)
    }

    pub fn mul(&self, other: &Self, ctx: &Fp2Ctx) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self { coeffs: Vec::new() };
        }
        let mut out = vec![ctx.zero(); self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a.c0 == 0 && a.c1 == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b.c0 == 0 && b.c1 == 0 {
                    continue;
                }
                let prod = ctx.mul(a, b);
                out[i + j] = ctx.add(out[i + j], prod);
            }
        }
        Self::trim(out)
    }

    pub fn div_rem(&self, divisor: &Self, ctx: &Fp2Ctx) -> (Self, Self) {
        assert!(!divisor.is_zero());
        if self.is_zero() || self.coeffs.len() < divisor.coeffs.len() {
            return (Self { coeffs: Vec::new() }, self.clone());
        }
        let mut rem = self.coeffs.clone();
        let d_len = divisor.coeffs.len();
        let lc_inv = ctx.inv(divisor.coeffs[d_len - 1]).unwrap();
        let q_len = rem.len() - d_len + 1;
        let mut q = vec![ctx.zero(); q_len];
        for i in (0..q_len).rev() {
            let coef = ctx.mul(rem[i + d_len - 1], lc_inv);
            q[i] = coef;
            if coef.c0 != 0 || coef.c1 != 0 {
                for j in 0..d_len {
                    let sub = ctx.mul(coef, divisor.coeffs[j]);
                    rem[i + j] = ctx.sub(rem[i + j], sub);
                }
            }
        }
        (Self::trim(q), Self::trim(rem))
    }

    pub fn gcd(&self, other: &Self, ctx: &Fp2Ctx) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, ctx);
            a = b;
            b = r;
        }
        a.monic(ctx)
    }

    pub fn pow_mod(&self, mut exp: u128, modulus: &Self, ctx: &Fp2Ctx) -> Self {
        let mut acc = Self {
            coeffs: vec![ctx.one()],
        };
        let (_, mut base) = self.div_rem(modulus, ctx);
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = acc.mul(&base, ctx);
                acc = prod.div_rem(modulus, ctx).1;
            }
            let sq = base.mul(&base, ctx);
            base = sq.div_rem(modulus, ctx).1;
            exp >>= 1;
        }
        acc
    }

    /// Find all roots in F_{p^2} of a separable polynomial known to split completely over F_{p^2}.
    pub fn find_all_roots_fp2(&self, ctx: &Fp2Ctx, rng: &mut SplitMix64) -> Vec<Fp2> {
        let mut roots = Vec::new();
        let mut stack = vec![self.monic(ctx)];
        let half_exp = ((ctx.p as u128) * (ctx.p as u128) - 1) / 2;
        while let Some(f) = stack.pop() {
            let deg = f.degree();
            if deg == 0 {
                continue;
            }
            if deg == 1 {
                roots.push(ctx.neg(f.coeffs[0]));
                continue;
            }
            loop {
                let a = Fp2 {
                    c0: rng.next_range(ctx.p),
                    c1: rng.next_range(ctx.p),
                };
                let x_plus_a = Self {
                    coeffs: vec![a, ctx.one()],
                };
                let mut pw = x_plus_a.pow_mod(half_exp, &f, ctx);
                if pw.coeffs.is_empty() {
                    pw.coeffs.push(ctx.neg(ctx.one()));
                } else {
                    pw.coeffs[0] = ctx.sub(pw.coeffs[0], ctx.one());
                    pw = Self::trim(pw.coeffs);
                }
                let g = f.gcd(&pw, ctx);
                if g.degree() > 0 && g.degree() < deg {
                    let (q, _) = f.div_rem(&g, ctx);
                    stack.push(g);
                    stack.push(q);
                    break;
                }
            }
        }
        roots
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl EcCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn is_nonsingular(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let num = mul_mod(1728 % self.p, mul_mod(4, a3, self.p), self.p);
        let den = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        mul_mod(num, inv_mod(den, self.p).unwrap(), self.p)
    }

    pub fn from_j(p: u64, j: u64) -> Self {
        let j = j % p;
        let j1728 = 1728 % p;
        if j == 0 {
            Self::new(p, 0, 1)
        } else if j == j1728 {
            Self::new(p, 1, 0)
        } else {
            let diff = sub_mod(j1728, j, p);
            let a = mul_mod(3, mul_mod(j, diff, p), p);
            let b = mul_mod(2, mul_mod(j, mul_mod(diff, diff, p), p), p);
            Self::new(p, a, b)
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = add_mod(
                        mul_mod(3, mul_mod(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = add_mod(y1, y1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                    let x3 = sub_mod(mul_mod(lam, lam, self.p), add_mod(x1, x1, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                    let x3 = sub_mod(mul_mod(lam, lam, self.p), add_mod(x1, x2, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPoint {
        loop {
            let x = rng.next_range(self.p);
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_prime(rhs, self.p) {
                let y = if rng.next_u64() & 1 == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return EcPoint::Affine(x, y);
            }
        }
    }

    /// Exact point count by Legendre sum: fast for small p (<= 4096).
    pub fn count_points_exact_small(&self) -> u64 {
        let mut sum: i64 = (self.p as i64) + 1;
        for x in 0..self.p {
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            sum += legendre_symbol(rhs, self.p) as i64;
        }
        sum as u64
    }

    /// Fast exact prime-order check in Hasse interval via BSGS for p >= 37.
    /// Returns Some(N) iff #E(F_p) = N is prime.
    pub fn prime_order_fast(&self, rng: &mut SplitMix64) -> Option<u64> {
        let pt = self.random_point(rng);
        if pt == EcPoint::Inf {
            return None;
        }
        let h_bound = 2 * isqrt_u64(self.p) + 2;
        let lo = (self.p + 1).saturating_sub(h_bound);
        let hi = self.p + 1 + h_bound;
        let width = hi - lo + 1;
        let m = isqrt_u64(width) + 1;

        let mut table: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = EcPoint::Inf;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = self.add(cur, pt);
        }
        let step = self.scalar_mul(pt, m);
        let neg_step = self.neg(step);
        let mut gamma = self.scalar_mul(pt, lo);
        let mut candidates = Vec::new();
        for i in 0..=m {
            if let Some(&j) = table.get(&gamma) {
                let n_cand = lo + i * m - j;
                if n_cand >= lo && n_cand <= hi && is_prime_u64(n_cand) {
                    candidates.push(n_cand);
                }
            }
            if let Some(&j) = table.get(&self.neg(gamma)) {
                let n_cand = lo + i * m + j;
                if n_cand >= lo && n_cand <= hi && is_prime_u64(n_cand) {
                    candidates.push(n_cand);
                }
            }
            gamma = self.add(gamma, neg_step);
        }
        candidates.sort_unstable();
        candidates.dedup();
        for n in candidates {
            if self.scalar_mul(pt, n) == EcPoint::Inf {
                // Verify on a second independent point; for p >= 37, 2*n > hi so prime n in Hasse interval is exact #E(F_p)!
                let pt2 = self.random_point(rng);
                if self.scalar_mul(pt2, n) == EcPoint::Inf {
                    return Some(n);
                }
            }
        }
        None
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub verified: bool,
    pub steps: u64,
    pub field_ops: u64,
    pub ram_bytes: usize,
}

/// W=16 Teske r-adding Pollard rho with Floyd tortoise-hare (strictly O(1) RAM)
/// and negation-aware x-coordinate collision detection (catches P == +-Q).
pub fn pollard_rho_w16_neg(
    curve: &EcCurve,
    g: EcPoint,
    q: EcPoint,
    order: u64,
    seed: u64,
) -> RhoResult {
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;
    let ram_bytes = 16 * 32 + 64; // 576 B strictly O(1) RAM

    let mut step_u = [0u64; 16];
    let mut step_v = [0u64; 16];
    let mut step_pt = [EcPoint::Inf; 16];
    for i in 0..16 {
        step_u[i] = 1 + rng.next_range(order - 1);
        step_v[i] = 1 + rng.next_range(order - 1);
        step_pt[i] = curve.add(
            curve.scalar_mul(g, step_u[i]),
            curve.scalar_mul(q, step_v[i]),
        );
    }

    let step_fn = |pt: EcPoint, a: u64, b: u64, steps: &mut u64| -> (EcPoint, u64, u64) {
        let idx = match pt {
            EcPoint::Inf => 0,
            EcPoint::Affine(x, y) => ((x ^ (y.wrapping_mul(3))) as usize) & 15,
        };
        let next = curve.add(pt, step_pt[idx]);
        *steps += 1;
        let na = add_mod(a, step_u[idx], order);
        let nb = add_mod(b, step_v[idx], order);
        (next, na, nb)
    };

    for _ in 0..64 {
        let mut a_t = 1 + rng.next_range(order - 1);
        let mut b_t = 1 + rng.next_range(order - 1);
        let mut tort = curve.add(curve.scalar_mul(g, a_t), curve.scalar_mul(q, b_t));
        let (mut hare, mut a_h, mut b_h) = (tort, a_t, b_t);

        let limit = 24 * (isqrt_u64(order) + 16);
        for _ in 0..limit {
            let t1 = step_fn(tort, a_t, b_t, &mut total_steps);
            tort = t1.0;
            a_t = t1.1;
            b_t = t1.2;

            let h1 = step_fn(hare, a_h, b_h, &mut total_steps);
            let h2 = step_fn(h1.0, h1.1, h1.2, &mut total_steps);
            hare = h2.0;
            a_h = h2.1;
            b_h = h2.2;

            if let (EcPoint::Affine(xt, yt), EcPoint::Affine(xh, yh)) = (tort, hare) {
                if xt == xh {
                    // Handles both tort == hare (yt == yh) and tort == -hare (yt == p - yh)
                    let (da, db) = if yt == yh {
                        (sub_mod(a_t, a_h, order), sub_mod(b_h, b_t, order))
                    } else {
                        (add_mod(a_t, a_h, order), sub_mod(0, add_mod(b_t, b_h, order), order))
                    };
                    if db != 0 {
                        if let Some(inv_db) = inv_mod(db, order) {
                            let cand = mul_mod(da, inv_db, order);
                            if curve.scalar_mul(g, cand) == q {
                                let iters = (total_steps / 3).max(1);
                                return RhoResult {
                                    verified: true,
                                    steps: iters,
                                    field_ops: total_steps.max(1) * 15,
                                    ram_bytes,
                                };
                            }
                        }
                    }
                    if yt == yh {
                        break; // rare degenerate cycle -> restart
                    }
                }
            }
        }
    }

    RhoResult {
        verified: false,
        steps: (total_steps / 3).max(1),
        field_ops: total_steps * 15,
        ram_bytes,
    }
}

/// Simple OLS linear regression y = intercept + slope * x.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
    let se = if xs.len() > 2 && sxx > 0.0 {
        (sse / (n - 2.0) / sxx).sqrt()
    } else {
        0.0
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - 1.96 * se,
        ci95_high: slope + 1.96 * se,
    }
}

pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx <= 0.0 || syy <= 0.0 {
        0.0
    } else {
        sxy / (sxx * syy).sqrt()
    }
}

pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let na = a.len() as f64;
    let nb = b.len() as f64;
    let ma = a.iter().sum::<f64>() / na;
    let mb = b.iter().sum::<f64>() / nb;
    let va = a.iter().map(|&x| (x - ma).powi(2)).sum::<f64>() / (na - 1.0).max(1.0);
    let vb = b.iter().map(|&x| (x - mb).powi(2)).sum::<f64>() / (nb - 1.0).max(1.0);
    let se = (va / na + vb / nb).sqrt();
    if se <= 0.0 {
        0.0
    } else {
        (ma - mb) / se
    }
}

/// ROC AUC predicting binary label (0 or 1) from continuous score.
pub fn roc_auc(scores: &[f64], labels: &[u8]) -> (f64, f64) {
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut n0 = 0.0;
    let mut n1 = 0.0;
    let mut rank_sum_1 = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, lbl) in &pairs[i..j] {
            if lbl == 1 {
                n1 += 1.0;
                rank_sum_1 += avg_rank;
            } else {
                n0 += 1.0;
            }
        }
        i = j;
    }
    if n0 == 0.0 || n1 == 0.0 {
        return (0.5, 0.0);
    }
    let u = rank_sum_1 - n1 * (n1 + 1.0) / 2.0;
    let auc = u / (n0 * n1);
    let se = ((n0 + n1 + 1.0) / (12.0 * n0 * n1)).sqrt();
    let z = (auc - 0.5) / se;
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information (in bits) between 8-bin quantile score and binary label.
pub fn mi_bc_8bin(scores: &[f64], labels: &[u8]) -> f64 {
    let n = scores.len();
    if n == 0 {
        return 0.0;
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| scores[a].total_cmp(&scores[b]));
    let mut counts = [[0usize; 2]; 8];
    let mut tot_y = [0usize; 2];
    for (rank, &i) in idx.iter().enumerate() {
        let bin = (rank * 8) / n;
        let y = (labels[i] & 1) as usize;
        counts[bin][y] += 1;
        tot_y[y] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0;
    let mut active_bins = 0usize;
    for row in &counts {
        let bin_tot = row[0] + row[1];
        if bin_tot == 0 {
            continue;
        }
        active_bins += 1;
        for (y, &c) in row.iter().enumerate() {
            if c > 0 && tot_y[y] > 0 {
                let pxy = c as f64 / nf;
                let px = bin_tot as f64 / nf;
                let py = tot_y[y] as f64 / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let df = (active_bins.saturating_sub(1)) as f64;
    let mm_bias = df / (2.0 * nf * std::f64::consts::LN_2);
    (mi - mm_bias).max(0.0)
}
