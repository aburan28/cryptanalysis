#![forbid(unsafe_code)]

use crate::SplitMix64;

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let pm = u128::from(p);
    (if s >= pm { s - pm } else { s }) as u64
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn fp_mul_counted(a: u64, b: u64, p: u64, fmuls: &mut u64) -> u64 {
    *fmuls += 1;
    fp_mul(a, b, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(a != 0, "division by zero in F_p");
    fp_pow(a, p - 2, p)
}

pub fn fp_legendre(a: u64, p: u64) -> i8 {
    let x = a % p;
    if x == 0 {
        return 0;
    }
    let r = fp_pow(x, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

/// Exact Tonelli-Shanks square root mod odd prime `p`.
pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while fp_legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul(t, t, p);
        while tt != 1 {
            tt = fp_mul(tt, tt, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r)
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    'outer: for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = fp_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// Univariate polynomial over `F_p` stored in ascending degree `c[0] + c[1] x + ...`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
    pub p: u64,
}

impl PolyFp {
    pub fn zero(p: u64) -> Self {
        Self {
            coeffs: Vec::new(),
            p,
        }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let mut out = Self {
            coeffs: vec![c % p],
            p,
        };
        out.trim();
        out
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        let mut out = Self { coeffs, p };
        out.trim();
        out
    }

    pub fn trim(&mut self) {
        while self.coeffs.last() == Some(&0) {
            self.coeffs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn degree(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn lead(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn make_monic(&self, fmuls: &mut u64) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let inv = fp_inv(self.lead(), self.p);
        let coeffs = self
            .coeffs
            .iter()
            .map(|&c| fp_mul_counted(c, inv, self.p, fmuls))
            .collect();
        Self::from_coeffs(coeffs, self.p)
    }

    pub fn eval(&self, x: u64, fmuls: &mut u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul_counted(acc, x, self.p, fmuls), c, self.p);
        }
        acc
    }

    pub fn add(&self, other: &Self) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, &c) in self.coeffs.iter().enumerate() {
            out[i] = fp_add(out[i], c, self.p);
        }
        for (i, &c) in other.coeffs.iter().enumerate() {
            out[i] = fp_add(out[i], c, self.p);
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, &c) in self.coeffs.iter().enumerate() {
            out[i] = fp_add(out[i], c, self.p);
        }
        for (i, &c) in other.coeffs.iter().enumerate() {
            out[i] = fp_sub(out[i], c, self.p);
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn mul(&self, other: &Self, fmuls: &mut u64) -> Self {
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
                let prod = fp_mul_counted(a, b, self.p, fmuls);
                out[i + j] = fp_add(out[i + j], prod, self.p);
            }
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn div_rem(&self, divisor: &Self, fmuls: &mut u64) -> (Self, Self) {
        assert!(!divisor.is_zero(), "poly division by zero");
        let Some(db) = divisor.degree() else {
            unreachable!()
        };
        let mut rem = self.coeffs.clone();
        while rem.last() == Some(&0) {
            rem.pop();
        }
        if rem.len() <= db {
            return (Self::zero(self.p), Self::from_coeffs(rem, self.p));
        }
        let inv_lead = fp_inv(divisor.lead(), self.p);
        let mut quot = vec![0u64; rem.len() - db];
        while rem.len() > db {
            let deg_r = rem.len() - 1;
            let coeff = fp_mul_counted(rem[deg_r], inv_lead, self.p, fmuls);
            let shift = deg_r - db;
            quot[shift] = coeff;
            for (j, &dj) in divisor.coeffs.iter().enumerate() {
                if dj != 0 {
                    let sub_v = fp_mul_counted(coeff, dj, self.p, fmuls);
                    rem[shift + j] = fp_sub(rem[shift + j], sub_v, self.p);
                }
            }
            while rem.last() == Some(&0) {
                rem.pop();
            }
        }
        (
            Self::from_coeffs(quot, self.p),
            Self::from_coeffs(rem, self.p),
        )
    }

    pub fn gcd(&self, other: &Self, fmuls: &mut u64) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, fmuls);
            a = b;
            b = r;
        }
        a.make_monic(fmuls)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, fmuls: &mut u64) -> Self {
        let mut base = self.div_rem(modulus, fmuls).1;
        let mut acc = Self::constant(1, self.p);
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(&base, fmuls).div_rem(modulus, fmuls).1;
            }
            base = base.mul(&base, fmuls).div_rem(modulus, fmuls).1;
            exp >>= 1;
        }
        acc
    }

    /// Build `prod_{r in roots} (x - r)` over `F_p`.
    pub fn from_roots(roots: &[u64], p: u64, fmuls: &mut u64) -> Self {
        let mut acc = Self::constant(1, p);
        for &r in roots {
            let lin = Self::from_coeffs(vec![fp_neg(r % p, p), 1], p);
            acc = acc.mul(&lin, fmuls);
        }
        acc
    }

    /// Exact Lagrange/Newton interpolation through `(xs[i], ys[i])` over `F_p`.
    pub fn interpolate(xs: &[u64], ys: &[u64], p: u64, fmuls: &mut u64) -> Self {
        let n = xs.len();
        assert_eq!(n, ys.len());
        let mut dd = ys.to_vec();
        for j in 1..n {
            for i in (j..n).rev() {
                let num = fp_sub(dd[i], dd[i - 1], p);
                let den = fp_sub(xs[i], xs[i - j], p);
                let inv = fp_inv(den, p);
                dd[i] = fp_mul_counted(num, inv, p, fmuls);
            }
        }
        let mut poly = Self::zero(p);
        for i in (0..n).rev() {
            let lin = Self::from_coeffs(vec![fp_neg(xs[i] % p, p), 1], p);
            poly = poly.mul(&lin, fmuls).add(&Self::constant(dd[i], p));
        }
        poly
    }

    /// Exact Cantor-Zassenhaus distinct root finder in `F_p` (sorted, deduplicated).
    pub fn roots_fp(&self, rng: &mut SplitMix64, fmuls: &mut u64) -> Vec<u64> {
        let mut f = self.make_monic(fmuls);
        if f.degree().unwrap_or(0) == 0 {
            return Vec::new();
        }
        let mut roots = Vec::new();
        // Extract root x = 0 if present.
        if f.coeffs[0] == 0 {
            roots.push(0);
            while !f.coeffs.is_empty() && f.coeffs[0] == 0 {
                f.coeffs.remove(0);
            }
        }
        if f.degree().unwrap_or(0) == 0 {
            return roots;
        }
        // Compute g = gcd(f, x^p - x) to isolate all distinct F_p-rational roots.
        let x_poly = Self::from_coeffs(vec![0, 1], self.p);
        let xp = x_poly.pow_mod(self.p, &f, fmuls);
        let g = f.gcd(&xp.sub(&x_poly), fmuls);
        if g.degree().unwrap_or(0) == 0 {
            return roots;
        }
        let mut stack = vec![g];
        let half = (self.p - 1) / 2;
        while let Some(cur) = stack.pop() {
            let deg = cur.degree().unwrap_or(0);
            if deg == 0 {
                continue;
            }
            if deg == 1 {
                roots.push(fp_neg(cur.coeffs[0], self.p));
                continue;
            }
            if deg == 2 {
                // Direct quadratic formula for speed.
                let b = cur.coeffs[1];
                let c = cur.coeffs[0];
                let disc = fp_sub(
                    fp_mul_counted(b, b, self.p, fmuls),
                    fp_mul_counted(4 % self.p, c, self.p, fmuls),
                    self.p,
                );
                if let Some(s) = fp_sqrt(disc, self.p) {
                    let inv2 = fp_inv(2, self.p);
                    let r1 = fp_mul_counted(fp_sub(s, b, self.p), inv2, self.p, fmuls);
                    let r2 = fp_mul_counted(fp_sub(fp_neg(s, self.p), b, self.p), inv2, self.p, fmuls);
                    roots.push(r1);
                    if r2 != r1 {
                        roots.push(r2);
                    }
                }
                continue;
            }
            // Random Cantor-Zassenhaus split: gcd((x + a)^((p-1)/2) - 1, cur).
            loop {
                let a = rng.next_range(self.p);
                let xa = Self::from_coeffs(vec![a, 1], self.p);
                let h = xa
                    .pow_mod(half, &cur, fmuls)
                    .sub(&Self::constant(1, self.p));
                let d = cur.gcd(&h, fmuls);
                let dd = d.degree().unwrap_or(0);
                if dd > 0 && dd < deg {
                    let (q, _) = cur.div_rem(&d, fmuls);
                    stack.push(d);
                    stack.push(q);
                    break;
                }
            }
        }
        roots.sort();
        roots.dedup();
        roots
    }

    pub fn roots_fp_torus(&self, rng: &mut SplitMix64, fmuls: &mut u64) -> Vec<u64> {
        self.roots_fp(rng, fmuls)
            .into_iter()
            .filter(|&r| r != 0)
            .collect()
    }
}

/// Elliptic curve `y^2 = x^3 + a*x + b` over `F_p`.
#[derive(Clone, Copy, Debug)]
pub struct EcFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp {
    Inf,
    Aff(u64, u64),
}

impl EcFp {
    pub fn is_on_curve(&self, pt: PtFp) -> bool {
        match pt {
            PtFp::Inf => true,
            PtFp::Aff(x, y) => {
                let lhs = fp_mul(y, y, self.p);
                let x2 = fp_mul(x, x, self.p);
                let x3 = fp_mul(x2, x, self.p);
                let rhs = fp_add(fp_add(x3, fp_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PtFp) -> PtFp {
        match pt {
            PtFp::Inf => PtFp::Inf,
            PtFp::Aff(x, y) => PtFp::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn add_counted(&self, p1: PtFp, p2: PtFp, fmuls: &mut u64) -> PtFp {
        match (p1, p2) {
            (PtFp::Inf, q) | (q, PtFp::Inf) => q,
            (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, self.p) == 0 {
                        return PtFp::Inf;
                    }
                    let num = fp_add(
                        fp_mul_counted(
                            3 % self.p,
                            fp_mul_counted(x1, x1, self.p, fmuls),
                            self.p,
                            fmuls,
                        ),
                        self.a,
                        self.p,
                    );
                    let den = fp_add(y1, y1, self.p);
                    *fmuls += 1; // count field inversion as at least 1 op + mul
                    let lam = fp_mul_counted(num, fp_inv(den, self.p), self.p, fmuls);
                    let x3 = fp_sub(
                        fp_sub(fp_mul_counted(lam, lam, self.p, fmuls), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = fp_sub(
                        fp_mul_counted(lam, fp_sub(x1, x3, self.p), self.p, fmuls),
                        y1,
                        self.p,
                    );
                    PtFp::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    *fmuls += 1;
                    let lam = fp_mul_counted(num, fp_inv(den, self.p), self.p, fmuls);
                    let x3 = fp_sub(
                        fp_sub(fp_mul_counted(lam, lam, self.p, fmuls), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = fp_sub(
                        fp_mul_counted(lam, fp_sub(x1, x3, self.p), self.p, fmuls),
                        y1,
                        self.p,
                    );
                    PtFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: PtFp, p2: PtFp) -> PtFp {
        let mut dummy = 0u64;
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul(&self, pt: PtFp, mut k: u64) -> PtFp {
        let mut acc = PtFp::Inf;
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

    pub fn lift_x(&self, x: u64) -> Option<PtFp> {
        let x2 = fp_mul(x, x, self.p);
        let rhs = fp_add(
            fp_add(fp_mul(x2, x, self.p), fp_mul(self.a, x, self.p), self.p),
            self.b,
            self.p,
        );
        let y = fp_sqrt(rhs, self.p)?;
        let y_can = y.min(fp_neg(y, self.p));
        Some(PtFp::Aff(x, y_can))
    }

    pub fn generator(&self) -> PtFp {
        for x in 1..self.p {
            if let Some(pt) = self.lift_x(x)
                && pt != PtFp::Inf
                && self.mul(pt, self.order) == PtFp::Inf
            {
                return pt;
            }
        }
        panic!("no generator found on prime-order curve");
    }
}

/// Exact point count `#E(F_p)` via Legendre-symbol summation for `p <= 2^20`.
pub fn count_ec_points_fp(p: u64, a: u64, b: u64) -> u64 {
    let mut total: i64 = 1 + (p as i64);
    for x in 0..p {
        let x2 = fp_mul(x, x, p);
        let rhs = fp_add(fp_add(fp_mul(x2, x, p), fp_mul(a, x, p), p), b, p);
        total += i64::from(fp_legendre(rhs, p));
    }
    total as u64
}

/// Generate a deterministic prime-order curve `E(F_p)` at exact bit-length `bits`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> EcFp {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    loop {
        let mut p = lo + (rng.next_range((hi - lo) / 2) * 2);
        if p.is_multiple_of(2) {
            p += 1;
        }
        while !is_prime_u64(p) {
            p += 2;
            if p >= hi {
                p = lo;
            }
        }
        for _ in 0..24 {
            let a = rng.next_nonzero_fp(p);
            let b = rng.next_nonzero_fp(p);
            let disc = fp_add(
                fp_mul(4 % p, fp_mul(a, fp_mul(a, a, p), p), p),
                fp_mul(27 % p, fp_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let ord = count_ec_points_fp(p, a, b);
            if ord != p && is_prime_u64(ord) {
                return EcFp {
                    p,
                    a,
                    b,
                    order: ord,
                };
            }
        }
    }
}

/// Cubic extension field `F_{p^3} = F_p[t] / (t^3 + c1*t + c0)`.
#[derive(Clone, Copy, Debug)]
pub struct Fp3Field {
    pub p: u64,
    pub c1: u64,
    pub c0: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp3 {
    pub c: [u64; 3],
}

impl Fp3 {
    pub const ZERO: Self = Self { c: [0, 0, 0] };
    pub const ONE: Self = Self { c: [1, 0, 0] };

    pub const fn new(c0: u64, c1: u64, c2: u64) -> Self {
        Self { c: [c0, c1, c2] }
    }

    pub const fn from_fp(x: u64) -> Self {
        Self { c: [x, 0, 0] }
    }

    pub const fn is_zero(self) -> bool {
        self.c[0] == 0 && self.c[1] == 0 && self.c[2] == 0
    }
}

impl Fp3Field {
    /// Deterministic irreducible cubic `t^3 + c1*t + c0` over `F_p`.
    pub fn new(p: u64) -> Self {
        for c1 in 0..p {
            for c0 in 1..p {
                let mut has_root = false;
                for x in 0..p {
                    let x2 = fp_mul(x, x, p);
                    let x3 = fp_mul(x2, x, p);
                    let v = fp_add(fp_add(x3, fp_mul(c1, x, p), p), c0, p);
                    if v == 0 {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    return Self { p, c1, c0 };
                }
            }
        }
        panic!("no irreducible cubic found over F_{p}");
    }

    pub fn add(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c: [
                fp_add(a.c[0], b.c[0], self.p),
                fp_add(a.c[1], b.c[1], self.p),
                fp_add(a.c[2], b.c[2], self.p),
            ],
        }
    }

    pub fn sub(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c: [
                fp_sub(a.c[0], b.c[0], self.p),
                fp_sub(a.c[1], b.c[1], self.p),
                fp_sub(a.c[2], b.c[2], self.p),
            ],
        }
    }

    pub fn neg(&self, a: Fp3) -> Fp3 {
        Fp3 {
            c: [
                fp_neg(a.c[0], self.p),
                fp_neg(a.c[1], self.p),
                fp_neg(a.c[2], self.p),
            ],
        }
    }

    pub fn mul_counted(&self, a: Fp3, b: Fp3, fmuls: &mut u64) -> Fp3 {
        let p = self.p;
        let mut d = [0u64; 5];
        for i in 0..3 {
            for j in 0..3 {
                let prod = fp_mul_counted(a.c[i], b.c[j], p, fmuls);
                d[i + j] = fp_add(d[i + j], prod, p);
            }
        }
        // Reduce t^4 = -c1*t^2 - c0*t and t^3 = -c1*t - c0.
        let d4 = d[4];
        if d4 != 0 {
            d[2] = fp_sub(d[2], fp_mul_counted(d4, self.c1, p, fmuls), p);
            d[1] = fp_sub(d[1], fp_mul_counted(d4, self.c0, p, fmuls), p);
        }
        let d3 = d[3];
        if d3 != 0 {
            d[1] = fp_sub(d[1], fp_mul_counted(d3, self.c1, p, fmuls), p);
            d[0] = fp_sub(d[0], fp_mul_counted(d3, self.c0, p, fmuls), p);
        }
        Fp3 {
            c: [d[0], d[1], d[2]],
        }
    }

    pub fn mul(&self, a: Fp3, b: Fp3) -> Fp3 {
        let mut dummy = 0u64;
        self.mul_counted(a, b, &mut dummy)
    }

    pub fn pow_u128(&self, mut base: Fp3, mut exp: u128) -> Fp3 {
        let mut acc = Fp3::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    pub fn inv(&self, a: Fp3) -> Fp3 {
        assert!(!a.is_zero(), "division by zero in F_{{p^3}}");
        let q = u128::from(self.p).pow(3);
        self.pow_u128(a, q - 2)
    }

    pub fn is_square(&self, a: Fp3) -> bool {
        if a.is_zero() {
            return true;
        }
        let q = u128::from(self.p).pow(3);
        self.pow_u128(a, (q - 1) / 2) == Fp3::ONE
    }

    /// Exact Tonelli-Shanks square root in `F_{p^3}`.
    pub fn sqrt(&self, n: Fp3) -> Option<Fp3> {
        if n.is_zero() {
            return Some(Fp3::ZERO);
        }
        if !self.is_square(n) {
            return None;
        }
        let q = u128::from(self.p).pow(3);
        if q % 4 == 3 {
            return Some(self.pow_u128(n, (q + 1) / 4));
        }
        let mut qq = q - 1;
        let mut s = 0u32;
        while qq & 1 == 0 {
            qq >>= 1;
            s += 1;
        }
        let mut z = Fp3::new(0, 1, 0);
        let mut idx = 1u64;
        while self.is_square(z) {
            idx += 1;
            z = Fp3::new(idx % self.p, (idx / self.p) % self.p, 1 % self.p);
        }
        let mut m = s;
        let mut c = self.pow_u128(z, qq);
        let mut t = self.pow_u128(n, qq);
        let mut r = self.pow_u128(n, qq.div_ceil(2));
        while t != Fp3::ONE {
            let mut i = 1u32;
            let mut tt = self.mul(t, t);
            while tt != Fp3::ONE {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let b = self.pow_u128(c, 1u128 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

/// Elliptic curve `y^2 = x^3 + A*x + B` over `F_{p^3}`.
#[derive(Clone, Copy, Debug)]
pub struct EcFp3 {
    pub field: Fp3Field,
    pub a: Fp3,
    pub b: Fp3,
    pub order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

impl EcFp3 {
    pub fn is_on_curve(&self, pt: PtFp3) -> bool {
        match pt {
            PtFp3::Inf => true,
            PtFp3::Aff(x, y) => {
                let lhs = self.field.mul(y, y);
                let x2 = self.field.mul(x, x);
                let x3 = self.field.mul(x2, x);
                let rhs = self.field.add(self.field.add(x3, self.field.mul(self.a, x)), self.b);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PtFp3) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(x, self.field.neg(y)),
        }
    }

    pub fn add(&self, p1: PtFp3, p2: PtFp3) -> PtFp3 {
        let f = &self.field;
        match (p1, p2) {
            (PtFp3::Inf, q) | (q, PtFp3::Inf) => q,
            (PtFp3::Aff(x1, y1), PtFp3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if f.add(y1, y2).is_zero() {
                        return PtFp3::Inf;
                    }
                    let x1_2 = f.mul(x1, x1);
                    let num = f.add(f.mul(Fp3::from_fp(3 % f.p), x1_2), self.a);
                    let den = f.add(y1, y1);
                    let lam = f.mul(num, f.inv(den));
                    let x3 = f.sub(f.sub(f.mul(lam, lam), x1), x2);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                    PtFp3::Aff(x3, y3)
                } else {
                    let num = f.sub(y2, y1);
                    let den = f.sub(x2, x1);
                    let lam = f.mul(num, f.inv(den));
                    let x3 = f.sub(f.sub(f.mul(lam, lam), x1), x2);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                    PtFp3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, pt: PtFp3, mut k: u64) -> PtFp3 {
        let mut acc = PtFp3::Inf;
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

    pub fn lift_x(&self, x: Fp3) -> Option<PtFp3> {
        let f = &self.field;
        let x2 = f.mul(x, x);
        let rhs = f.add(f.add(f.mul(x2, x), f.mul(self.a, x)), self.b);
        let y = f.sqrt(rhs)?;
        let ny = f.neg(y);
        let y_can = if y.c <= ny.c { y } else { ny };
        Some(PtFp3::Aff(x, y_can))
    }

    /// Exact point count `#E(F_{p^3})` by enumerating all `p^3` x-coordinates (fast for `p <= 43`).
    pub fn count_points(field: Fp3Field, a: Fp3, b: Fp3) -> u64 {
        let p = field.p;
        let q = u128::from(p).pow(3);
        let half = (q - 1) / 2;
        let mut total = 1u64;
        for c0 in 0..p {
            for c1 in 0..p {
                for c2 in 0..p {
                    let x = Fp3::new(c0, c1, c2);
                    let x2 = field.mul(x, x);
                    let rhs = field.add(field.add(field.mul(x2, x), field.mul(a, x)), b);
                    if rhs.is_zero() {
                        total += 1;
                    } else if field.pow_u128(rhs, half) == Fp3::ONE {
                        total += 2;
                    }
                }
            }
        }
        total
    }

    /// Generate a deterministic strictly prime-order curve `E(F_{p^3})` with `A, B in F_{p^3} \ F_p`.
    pub fn generate_prime_order(p: u64, rng: &mut SplitMix64) -> Self {
        let field = Fp3Field::new(p);
        loop {
            let a = Fp3::new(
                rng.next_range(p),
                rng.next_nonzero_fp(p),
                rng.next_range(p),
            );
            let b = Fp3::new(
                rng.next_range(p),
                rng.next_range(p),
                rng.next_nonzero_fp(p),
            );
            let a3 = field.mul(a, field.mul(a, a));
            let b2 = field.mul(b, b);
            let disc = field.add(
                field.mul(Fp3::from_fp(4 % p), a3),
                field.mul(Fp3::from_fp(27 % p), b2),
            );
            if disc.is_zero() {
                continue;
            }
            let ord = Self::count_points(field, a, b);
            if is_prime_u64(ord) {
                return Self {
                    field,
                    a,
                    b,
                    order: ord,
                };
            }
        }
    }

    pub fn generator(&self) -> PtFp3 {
        let p = self.field.p;
        for c0 in 1..p {
            if let Some(pt) = self.lift_x(Fp3::new(c0, 1 % p, 0))
                && pt != PtFp3::Inf
                && self.mul(pt, self.order) == PtFp3::Inf
            {
                return pt;
            }
        }
        for c0 in 0..p {
            for c1 in 0..p {
                if let Some(pt) = self.lift_x(Fp3::new(c0, c1, 0))
                    && pt != PtFp3::Inf
                    && self.mul(pt, self.order) == PtFp3::Inf
                {
                    return pt;
                }
            }
        }
        panic!("no generator found on E(F_{{p^3}})");
    }
}

/// Exact left-kernel discrete-log extractor for index calculus over prime order `mod_n`:
/// Each relation row is `(fb_coeffs[0..fb_len], a, b)` representing `sum_j c_j P_j = a*G + b*Q`.
/// Eliminating the factor-base columns yields rows with all-zero factor-base entries and residual
/// `(0) = A*G + B*Q (mod mod_n)`, immediately recovering `k = -A / B (mod mod_n)` without waiting
/// for every factor-base element to be hit (zero coupon-collector stalls).
pub fn solve_ic_dlog_from_relations(
    rows: &[Vec<u64>],
    fb_len: usize,
    mod_n: u64,
) -> Vec<u64> {
    let ncols = fb_len + 2;
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| r.iter().map(|&v| v % mod_n).collect())
        .collect();
    let nrows = mat.len();
    let mut r = 0usize;
    for c in 0..fb_len {
        if r >= nrows {
            break;
        }
        let Some(piv) = (r..nrows).find(|&i| mat[i][c] != 0) else {
            continue;
        };
        mat.swap(r, piv);
        let inv = fp_inv(mat[r][c], mod_n);
        for val in mat[r].iter_mut().skip(c) {
            if *val != 0 {
                *val = fp_mul(*val, inv, mod_n);
            }
        }
        let pivot_row = mat[r].clone();
        for row in mat.iter_mut().skip(r + 1) {
            let factor = row[c];
            if factor == 0 {
                continue;
            }
            row[c] = 0;
            for col in (c + 1)..ncols {
                let pv = pivot_row[col];
                if pv != 0 {
                    row[col] = fp_sub(row[col], fp_mul(factor, pv, mod_n), mod_n);
                }
            }
        }
        r += 1;
    }

    let mut candidates = Vec::new();
    for row in mat.iter().skip(r) {
        // Row satisfies: row[fb_len] * 1 + row[fb_len + 1] * k == 0 (mod mod_n)
        let a_rem = row[fb_len];
        let b_rem = row[fb_len + 1];
        if b_rem != 0 {
            let k = fp_mul(fp_neg(a_rem, mod_n), fp_inv(b_rem, mod_n), mod_n);
            candidates.push(k);
        }
    }
    candidates
}

/// Exact Gaussian elimination over `F_mod` (`mod_n` prime) to find a nontrivial kernel vector `A * v = 0`.
pub fn kernel_vector_mod(rows: &[Vec<u64>], ncols: usize, mod_n: u64) -> Option<Vec<u64>> {
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| r.iter().map(|&v| v % mod_n).collect())
        .collect();
    let nrows = mat.len();
    let mut pivot_col = vec![None; nrows];
    let mut pivot_row_for_col = vec![None; ncols];
    let mut r = 0usize;
    for c in 0..ncols {
        if r >= nrows {
            break;
        }
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(piv) = piv else {
            continue;
        };
        mat.swap(r, piv);
        let inv = fp_inv(mat[r][c], mod_n);
        for val in mat[r].iter_mut().skip(c) {
            *val = fp_mul(*val, inv, mod_n);
        }
        let pivot_row = mat[r].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i == r || row[c] == 0 {
                continue;
            }
            let factor = row[c];
            for (v, &pv) in row.iter_mut().skip(c).zip(pivot_row.iter().skip(c)) {
                if pv != 0 {
                    *v = fp_sub(*v, fp_mul(factor, pv, mod_n), mod_n);
                }
            }
        }
        pivot_col[r] = Some(c);
        pivot_row_for_col[c] = Some(r);
        r += 1;
    }

    // Pick a free column (prefer the last columns, corresponding to target Q).
    let free_col = (0..ncols).rev().find(|&c| pivot_row_for_col[c].is_none())?;
    let mut vec = vec![0u64; ncols];
    vec[free_col] = 1;
    for (col, pr) in pivot_row_for_col.iter().enumerate() {
        if let Some(ri) = *pr {
            vec[col] = fp_neg(mat[ri][free_col], mod_n);
        }
    }
    Some(vec)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_poly_cz_roots_and_interp() {
        let p = 10007u64;
        let mut rng = SplitMix64::new(42);
        let mut fmuls = 0u64;
        let roots = vec![5u64, 17, 123, 4567, 9999];
        let poly = PolyFp::from_roots(&roots, p, &mut fmuls);
        let found = poly.roots_fp(&mut rng, &mut fmuls);
        assert_eq!(found, roots);

        let xs: Vec<u64> = (1..=6).collect();
        let ys: Vec<u64> = xs.iter().map(|&x| poly.eval(x, &mut fmuls)).collect();
        let interp = PolyFp::interpolate(&xs, &ys, p, &mut fmuls);
        assert_eq!(interp, poly);
    }

    #[test]
    fn test_ec_fp3_group_law() {
        let mut rng = SplitMix64::new(12345);
        let curve = EcFp3::generate_prime_order(11, &mut rng);
        assert!(is_prime_u64(curve.order));
        let g = curve.generator();
        assert!(curve.is_on_curve(g));
        assert_eq!(curve.mul(g, curve.order), PtFp3::Inf);
        let p2 = curve.mul(g, 17);
        let p3 = curve.mul(g, 29);
        assert_eq!(curve.add(p2, p3), curve.mul(g, 46));
    }
}
