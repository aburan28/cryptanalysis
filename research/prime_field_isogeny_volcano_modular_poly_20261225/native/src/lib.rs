#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

/// Exact prime-field operation counter (`ops30 = fmul + 30 * finv`).
#[derive(Clone, Copy, Debug, Default)]
pub struct CostCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl CostCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul.saturating_add(30u64.saturating_mul(self.finv))
    }

    pub fn add_assign(&mut self, other: CostCounter) {
        self.fmul = self.fmul.saturating_add(other.fmul);
        self.finv = self.finv.saturating_add(other.finv);
    }
}

// ============================================================================
// Modular arithmetic over F_p and F_{p^2} = F_p[i] (i^2 = -1, p == 3 mod 4)
// ============================================================================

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

#[inline]
pub fn mod_mul_c(a: u64, b: u64, p: u64, ctr: &mut CostCounter) -> u64 {
    ctr.fmul += 1;
    mod_mul(a, b, p)
}

#[inline]
pub fn mod_from_i128(v: i128, p: u64) -> u64 {
    v.rem_euclid(p as i128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_pow_c(mut base: u64, mut exp: u64, p: u64, ctr: &mut CostCounter) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_c(res, base, p, ctr);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul_c(base, base, p, ctr);
        }
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t): (i128, i128) = (0, 1);
    let (mut r, mut new_r): (i128, i128) = (p as i128, a as i128);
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

pub fn mod_inv_c(a: u64, p: u64, ctr: &mut CostCounter) -> Option<u64> {
    ctr.finv += 1;
    mod_inv(a, p)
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
    let mut x = (n as f64).sqrt() as u64 + 1;
    loop {
        let nx = (x + n / x) / 2;
        if nx >= x {
            return x;
        }
        x = nx;
    }
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &small in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'outer: for &a in &witnesses {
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

pub fn factorize_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut facs = Vec::new();
    if n < 2 {
        return facs;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            facs.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        facs.push((n, 1));
    }
    facs
}

/// Exact multiplicative order of `p` modulo prime `n` (embedding degree `ord_n(p)`).
pub fn embedding_degree(p: u64, n: u64) -> u64 {
    if n <= 1 || p.is_multiple_of(n) {
        return 0;
    }
    let phi = n - 1;
    let facs = factorize_u64(phi);
    let mut ord = phi;
    let base = p % n;
    for (q, e) in facs {
        for _ in 0..e {
            if mod_pow(base, ord / q, n) == 1 {
                ord /= q;
            } else {
                break;
            }
        }
    }
    ord
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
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

/// Quadratic extension element `a + b*i` in `F_{p^2} = F_p[i]/(i^2 + 1)` (`p == 3 mod 4`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Fp2 {
    pub a: u64,
    pub b: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { a: 0, b: 0 };
    pub const ONE: Self = Self { a: 1, b: 0 };

    pub fn from_fp(a: u64, p: u64) -> Self {
        Self { a: a % p, b: 0 }
    }

    pub fn from_i128(v: i128, p: u64) -> Self {
        Self {
            a: mod_from_i128(v, p),
            b: 0,
        }
    }

    pub fn is_zero(self) -> bool {
        self.a == 0 && self.b == 0
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            a: mod_add(self.a, o.a, p),
            b: mod_add(self.b, o.b, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            a: mod_sub(self.a, o.a, p),
            b: mod_sub(self.b, o.b, p),
        }
    }

    pub fn neg(self, p: u64) -> Self {
        Self {
            a: mod_neg(self.a, p),
            b: mod_neg(self.b, p),
        }
    }

    pub fn mul(self, o: Self, p: u64) -> Self {
        let ac = mod_mul(self.a, o.a, p);
        let bd = mod_mul(self.b, o.b, p);
        let ad = mod_mul(self.a, o.b, p);
        let bc = mod_mul(self.b, o.a, p);
        Self {
            a: mod_sub(ac, bd, p),
            b: mod_add(ad, bc, p),
        }
    }

    pub fn inv(self, p: u64) -> Option<Self> {
        let norm = mod_add(mod_mul(self.a, self.a, p), mod_mul(self.b, self.b, p), p);
        let inv_n = mod_inv(norm, p)?;
        Some(Self {
            a: mod_mul(self.a, inv_n, p),
            b: mod_mul(mod_neg(self.b, p), inv_n, p),
        })
    }
}

// ============================================================================
// Univariate Polynomial Arithmetic & Cantor-Zassenhaus over F_p and F_{p^2}
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub c: Vec<u64>,
}

impl PolyFp {
    pub fn new(mut c: Vec<u64>, p: u64) -> Self {
        for x in &mut c {
            *x %= p;
        }
        while c.last() == Some(&0) {
            c.pop();
        }
        Self { c }
    }

    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn one() -> Self {
        Self { c: vec![1] }
    }

    pub fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn lead(&self) -> u64 {
        *self.c.last().unwrap_or(&0)
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = mod_add(mod_mul(acc, x, p), coeff, p);
        }
        acc
    }

    pub fn make_monic(&self, p: u64, ctr: &mut CostCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = self.lead();
        if lc == 1 {
            return self.clone();
        }
        let inv = mod_inv_c(lc, p, ctr).expect("nonzero lead");
        Self {
            c: self.c.iter().map(|&v| mod_mul_c(v, inv, p, ctr)).collect(),
        }
    }

    pub fn add(&self, o: &Self, p: u64) -> Self {
        let n = self.c.len().max(o.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.c.get(i).unwrap_or(&0);
            let b = *o.c.get(i).unwrap_or(&0);
            *slot = mod_add(a, b, p);
        }
        Self::new(out, p)
    }

    pub fn sub(&self, o: &Self, p: u64) -> Self {
        let n = self.c.len().max(o.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.c.get(i).unwrap_or(&0);
            let b = *o.c.get(i).unwrap_or(&0);
            *slot = mod_sub(a, b, p);
        }
        Self::new(out, p)
    }

    pub fn mul(&self, o: &Self, p: u64, ctr: &mut CostCounter) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() + o.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in o.c.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = mod_mul_c(a, b, p, ctr);
                out[i + j] = mod_add(out[i + j], prod, p);
            }
        }
        Self::new(out, p)
    }

    pub fn div_rem(&self, d: &Self, p: u64, ctr: &mut CostCounter) -> (Self, Self) {
        assert!(!d.is_zero());
        if self.c.len() < d.c.len() {
            return (Self::zero(), self.clone());
        }
        let mut r = self.c.clone();
        let d_deg = d.c.len() - 1;
        let q_len = self.c.len() - d_deg;
        let mut q = vec![0u64; q_len];
        let inv_lc = if d.lead() == 1 {
            1
        } else {
            mod_inv_c(d.lead(), p, ctr).expect("nonzero lead")
        };
        for i in (0..q_len).rev() {
            let coeff = r[i + d_deg];
            if coeff == 0 {
                continue;
            }
            let factor = if inv_lc == 1 {
                coeff
            } else {
                mod_mul_c(coeff, inv_lc, p, ctr)
            };
            q[i] = factor;
            for j in 0..=d_deg {
                let sub = mod_mul_c(factor, d.c[j], p, ctr);
                r[i + j] = mod_sub(r[i + j], sub, p);
            }
        }
        (Self::new(q, p), Self::new(r, p))
    }

    pub fn gcd(a: &Self, b: &Self, p: u64, ctr: &mut CostCounter) -> Self {
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let (_, r) = x.div_rem(&y, p, ctr);
            x = y;
            y = r;
        }
        x.make_monic(p, ctr)
    }

    pub fn pow_mod(&self, mut exp: u64, modu: &Self, p: u64, ctr: &mut CostCounter) -> Self {
        let mut res = Self::one();
        let (_, mut base) = self.div_rem(modu, p, ctr);
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = res.mul(&base, p, ctr);
                let (_, rem) = prod.div_rem(modu, p, ctr);
                res = rem;
            }
            exp >>= 1;
            if exp > 0 {
                let sq = base.mul(&base, p, ctr);
                let (_, rem) = sq.div_rem(modu, p, ctr);
                base = rem;
            }
        }
        res
    }
}

/// Exact Cantor-Zassenhaus root finder over `F_p`, returning sorted `(root, multiplicity)`.
pub fn roots_fp(f: &PolyFp, p: u64, ctr: &mut CostCounter) -> Vec<(u64, usize)> {
    if f.deg() <= 0 {
        return Vec::new();
    }
    let f_monic = f.make_monic(p, ctr);
    let x_poly = PolyFp::new(vec![0, 1], p);
    let xp = x_poly.pow_mod(p, &f_monic, p, ctr);
    let xp_minus_x = xp.sub(&x_poly, p);
    let g = PolyFp::gcd(&f_monic, &xp_minus_x, p, ctr);
    if g.deg() <= 0 {
        return Vec::new();
    }
    let mut distinct = Vec::new();
    let mut stack = vec![g];
    let mut shift = 0u64;
    let half_pm1 = (p - 1) / 2;
    let mut guard = 0usize;
    while let Some(cur) = stack.pop() {
        if cur.deg() <= 0 {
            continue;
        }
        if cur.deg() == 1 {
            let r = mod_neg(cur.c[0], p);
            distinct.push(r);
            continue;
        }
        let mut split = false;
        while guard < 512 {
            guard += 1;
            let c = shift % p;
            shift = shift.wrapping_add(1);
            if cur.eval(c, p) == 0 {
                distinct.push(c);
                let lin = PolyFp::new(vec![mod_neg(c, p), 1], p);
                let (q, _) = cur.div_rem(&lin, p, ctr);
                stack.push(q);
                split = true;
                break;
            }
            let x_plus_c = PolyFp::new(vec![c, 1], p);
            let h = x_plus_c
                .pow_mod(half_pm1, &cur, p, ctr)
                .sub(&PolyFp::one(), p);
            let d = PolyFp::gcd(&cur, &h, p, ctr);
            if d.deg() > 0 && d.deg() < cur.deg() {
                let (q, _) = cur.div_rem(&d, p, ctr);
                stack.push(d);
                stack.push(q);
                split = true;
                break;
            }
        }
        assert!(split, "Cantor-Zassenhaus F_p failed to split");
    }
    distinct.sort_unstable();
    distinct.dedup();
    let mut out = Vec::with_capacity(distinct.len());
    for r in distinct {
        let mut rem_poly = f_monic.clone();
        let lin = PolyFp::new(vec![mod_neg(r, p), 1], p);
        let mut mult = 0usize;
        while !rem_poly.is_zero() && rem_poly.eval(r, p) == 0 {
            let (q, rem) = rem_poly.div_rem(&lin, p, ctr);
            debug_assert!(rem.is_zero());
            rem_poly = q;
            mult += 1;
        }
        out.push((r, mult));
    }
    out
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp2 {
    pub c: Vec<Fp2>,
}

impl PolyFp2 {
    pub fn new(mut c: Vec<Fp2>) -> Self {
        while c.last().is_some_and(|x| x.is_zero()) {
            c.pop();
        }
        Self { c }
    }

    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn one() -> Self {
        Self { c: vec![Fp2::ONE] }
    }

    pub fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn lead(&self) -> Fp2 {
        *self.c.last().unwrap_or(&Fp2::ZERO)
    }

    pub fn eval(&self, x: Fp2, p: u64) -> Fp2 {
        let mut acc = Fp2::ZERO;
        for &coeff in self.c.iter().rev() {
            acc = acc.mul(x, p).add(coeff, p);
        }
        acc
    }

    pub fn make_monic(&self, p: u64) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = self.lead();
        if lc == Fp2::ONE {
            return self.clone();
        }
        let inv = lc.inv(p).expect("nonzero lead");
        Self {
            c: self.c.iter().map(|&v| v.mul(inv, p)).collect(),
        }
    }

    pub fn sub(&self, o: &Self, p: u64) -> Self {
        let n = self.c.len().max(o.c.len());
        let mut out = vec![Fp2::ZERO; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.c.get(i).unwrap_or(&Fp2::ZERO);
            let b = *o.c.get(i).unwrap_or(&Fp2::ZERO);
            *slot = a.sub(b, p);
        }
        Self::new(out)
    }

    pub fn mul(&self, o: &Self, p: u64) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero();
        }
        let mut out = vec![Fp2::ZERO; self.c.len() + o.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, &b) in o.c.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                out[i + j] = out[i + j].add(a.mul(b, p), p);
            }
        }
        Self::new(out)
    }

    pub fn div_rem(&self, d: &Self, p: u64) -> (Self, Self) {
        assert!(!d.is_zero());
        if self.c.len() < d.c.len() {
            return (Self::zero(), self.clone());
        }
        let mut r = self.c.clone();
        let d_deg = d.c.len() - 1;
        let q_len = self.c.len() - d_deg;
        let mut q = vec![Fp2::ZERO; q_len];
        let inv_lc = d.lead().inv(p).expect("nonzero lead");
        for i in (0..q_len).rev() {
            let coeff = r[i + d_deg];
            if coeff.is_zero() {
                continue;
            }
            let factor = coeff.mul(inv_lc, p);
            q[i] = factor;
            for j in 0..=d_deg {
                r[i + j] = r[i + j].sub(factor.mul(d.c[j], p), p);
            }
        }
        (Self::new(q), Self::new(r))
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

    pub fn pow_mod_u128(&self, mut exp: u128, modu: &Self, p: u64) -> Self {
        let mut res = Self::one();
        let (_, mut base) = self.div_rem(modu, p);
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = res.mul(&base, p);
                let (_, rem) = prod.div_rem(modu, p);
                res = rem;
            }
            exp >>= 1;
            if exp > 0 {
                let sq = base.mul(&base, p);
                let (_, rem) = sq.div_rem(modu, p);
                base = rem;
            }
        }
        res
    }
}

/// Exact Cantor-Zassenhaus root finder over `F_{p^2}`, returning sorted `(root, multiplicity)`.
pub fn roots_fp2(f: &PolyFp2, p: u64) -> Vec<(Fp2, usize)> {
    if f.deg() <= 0 {
        return Vec::new();
    }
    let f_monic = f.make_monic(p);
    let q: u128 = (p as u128) * (p as u128);
    let x_poly = PolyFp2::new(vec![Fp2::ZERO, Fp2::ONE]);
    let xq = x_poly.pow_mod_u128(q, &f_monic, p);
    let g = PolyFp2::gcd(&f_monic, &xq.sub(&x_poly, p), p);
    if g.deg() <= 0 {
        return Vec::new();
    }
    let mut distinct = Vec::new();
    let mut stack = vec![g];
    let mut rng = SplitMix64::new(p ^ 0x517c_c1b7_2722_0a95);
    let half_qm1 = (q - 1) / 2;
    let mut guard = 0usize;
    while let Some(cur) = stack.pop() {
        if cur.deg() <= 0 {
            continue;
        }
        if cur.deg() == 1 {
            distinct.push(cur.c[0].neg(p));
            continue;
        }
        let mut split = false;
        while guard < 512 {
            guard += 1;
            let c = Fp2 {
                a: rng.gen_range(p),
                b: rng.gen_range(p),
            };
            if cur.eval(c, p).is_zero() {
                distinct.push(c);
                let lin = PolyFp2::new(vec![c.neg(p), Fp2::ONE]);
                let (qt, _) = cur.div_rem(&lin, p);
                stack.push(qt);
                split = true;
                break;
            }
            let x_plus_c = PolyFp2::new(vec![c, Fp2::ONE]);
            let h = x_plus_c
                .pow_mod_u128(half_qm1, &cur, p)
                .sub(&PolyFp2::one(), p);
            let d = PolyFp2::gcd(&cur, &h, p);
            if d.deg() > 0 && d.deg() < cur.deg() {
                let (qt, _) = cur.div_rem(&d, p);
                stack.push(d);
                stack.push(qt);
                split = true;
                break;
            }
        }
        assert!(split, "Cantor-Zassenhaus F_{{p^2}} failed to split");
    }
    distinct.sort();
    distinct.dedup();
    let mut out = Vec::with_capacity(distinct.len());
    for r in distinct {
        let mut rem_poly = f_monic.clone();
        let lin = PolyFp2::new(vec![r.neg(p), Fp2::ONE]);
        let mut mult = 0usize;
        while !rem_poly.is_zero() && rem_poly.eval(r, p).is_zero() {
            let (qt, rem) = rem_poly.div_rem(&lin, p);
            debug_assert!(rem.is_zero());
            rem_poly = qt;
            mult += 1;
        }
        out.push((r, mult));
    }
    out
}

// ============================================================================
// Exact Classical Modular Polynomials Phi_2(X, Y) and Phi_3(X, Y)
// ============================================================================

/// Exact integer coefficients of Phi_2(X, Y) evaluated at X = j as a degree-3 poly in Y over F_p.
pub fn phi2_poly_fp(j: u64, p: u64, ctr: &mut CostCounter) -> PolyFp {
    let j1 = j % p;
    let j2 = mod_mul_c(j1, j1, p, ctr);
    let j3 = mod_mul_c(j2, j1, p, ctr);

    let k1488 = mod_from_i128(1488, p);
    let k162000 = mod_from_i128(162_000, p);
    let k40773375 = mod_from_i128(40_773_375, p);
    let k8748m = mod_from_i128(8_748_000_000, p);
    let k157t = mod_from_i128(157_464_000_000_000, p);

    // c3 = 1
    let c3 = 1u64 % p;
    // c2 = -j^2 + 1488 j - 162000
    let c2 = mod_sub(mod_sub(mod_mul_c(k1488, j1, p, ctr), j2, p), k162000, p);
    // c1 = 1488 j^2 + 40773375 j + 8748000000
    let c1 = mod_add(
        mod_add(
            mod_mul_c(k1488, j2, p, ctr),
            mod_mul_c(k40773375, j1, p, ctr),
            p,
        ),
        k8748m,
        p,
    );
    // c0 = j^3 - 162000 j^2 + 8748000000 j - 157464000000000
    let c0 = mod_sub(
        mod_add(
            mod_sub(j3, mod_mul_c(k162000, j2, p, ctr), p),
            mod_mul_c(k8748m, j1, p, ctr),
            p,
        ),
        k157t,
        p,
    );

    PolyFp::new(vec![c0, c1, c2, c3], p)
}

pub fn phi2_eval_fp(x: u64, y: u64, p: u64) -> u64 {
    let mut ctr = CostCounter::default();
    phi2_poly_fp(x, p, &mut ctr).eval(y % p, p)
}

/// Exact Phi_2(j, Y) as a monic degree-3 polynomial in Y over F_{p^2}.
pub fn phi2_poly_fp2(j: Fp2, p: u64) -> PolyFp2 {
    let j2 = j.mul(j, p);
    let j3 = j2.mul(j, p);

    let k1488 = Fp2::from_i128(1488, p);
    let k162000 = Fp2::from_i128(162_000, p);
    let k40773375 = Fp2::from_i128(40_773_375, p);
    let k8748m = Fp2::from_i128(8_748_000_000, p);
    let k157t = Fp2::from_i128(157_464_000_000_000, p);

    let c3 = Fp2::ONE;
    let c2 = k1488.mul(j, p).sub(j2, p).sub(k162000, p);
    let c1 = k1488
        .mul(j2, p)
        .add(k40773375.mul(j, p), p)
        .add(k8748m, p);
    let c0 = j3
        .sub(k162000.mul(j2, p), p)
        .add(k8748m.mul(j, p), p)
        .sub(k157t, p);

    PolyFp2::new(vec![c0, c1, c2, c3])
}

pub fn phi2_eval_fp2(x: Fp2, y: Fp2, p: u64) -> Fp2 {
    phi2_poly_fp2(x, p).eval(y, p)
}

/// Exact classical modular polynomial Phi_3(j, Y) (degree 4 in Y) over F_p.
pub fn phi3_poly_fp(j: u64, p: u64, ctr: &mut CostCounter) -> PolyFp {
    let j1 = j % p;
    let j2 = mod_mul_c(j1, j1, p, ctr);
    let j3 = mod_mul_c(j2, j1, p, ctr);
    let j4 = mod_mul_c(j2, j2, p, ctr);

    let k2232 = mod_from_i128(2232, p);
    let k1069956 = mod_from_i128(1_069_956, p);
    let k36864000 = mod_from_i128(36_864_000, p);
    let k2587918086 = mod_from_i128(2_587_918_086, p);
    let k8900222976000 = mod_from_i128(8_900_222_976_000, p);
    let k452984832000000 = mod_from_i128(452_984_832_000_000, p);
    let k770845966336000000 = mod_from_i128(770_845_966_336_000_000, p);
    let k1855425871872e9 = mod_from_i128(1_855_425_871_872_000_000_000i128, p);

    // c4 = 1
    let c4 = 1u64 % p;
    // c3 = -j^3 + 2232 j^2 - 1069956 j + 36864000
    let c3 = mod_add(
        mod_sub(
            mod_sub(mod_mul_c(k2232, j2, p, ctr), j3, p),
            mod_mul_c(k1069956, j1, p, ctr),
            p,
        ),
        k36864000,
        p,
    );
    // c2 = 2232 j^3 + 2587918086 j^2 + 8900222976000 j + 452984832000000
    let c2 = mod_add(
        mod_add(
            mod_add(
                mod_mul_c(k2232, j3, p, ctr),
                mod_mul_c(k2587918086, j2, p, ctr),
                p,
            ),
            mod_mul_c(k8900222976000, j1, p, ctr),
            p,
        ),
        k452984832000000,
        p,
    );
    // c1 = -1069956 j^3 + 8900222976000 j^2 - 770845966336000000 j + 1855425871872000000000
    let c1 = mod_add(
        mod_sub(
            mod_sub(
                mod_mul_c(k8900222976000, j2, p, ctr),
                mod_mul_c(k1069956, j3, p, ctr),
                p,
            ),
            mod_mul_c(k770845966336000000, j1, p, ctr),
            p,
        ),
        k1855425871872e9,
        p,
    );
    // c0 = j^4 + 36864000 j^3 + 452984832000000 j^2 + 1855425871872000000000 j
    let c0 = mod_add(
        mod_add(
            mod_add(j4, mod_mul_c(k36864000, j3, p, ctr), p),
            mod_mul_c(k452984832000000, j2, p, ctr),
            p,
        ),
        mod_mul_c(k1855425871872e9, j1, p, ctr),
        p,
    );

    PolyFp::new(vec![c0, c1, c2, c3, c4], p)
}

pub fn phi3_eval_fp(x: u64, y: u64, p: u64) -> u64 {
    let mut ctr = CostCounter::default();
    phi3_poly_fp(x, p, &mut ctr).eval(y % p, p)
}

// ============================================================================
// Short-Weierstrass Elliptic Curves E(F_p) & Exact Velu 2- and 3-Isogenies
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn discriminant_nonzero(&self) -> bool {
        let p = self.p;
        let a3 = mod_mul(mod_mul(self.a, self.a, p), self.a, p);
        let b2 = mod_mul(self.b, self.b, p);
        let d = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        d != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mod_mul(mod_mul(self.a, self.a, p), self.a, p);
        let b2 = mod_mul(self.b, self.b, p);
        let num = mod_mul(4, a3, p);
        let den = mod_add(num, mod_mul(27, b2, p), p);
        let inv_den = mod_inv(den, p).expect("nonsingular curve");
        mod_mul(mod_mul(1728 % p, num, p), inv_den, p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let p = self.p;
                let lhs = mod_mul(y, y, p);
                let x2 = mod_mul(x, x, p);
                let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p), self.b, p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add_c(&self, p1: Point, p2: Point, ctr: &mut CostCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let x1sq = mod_mul_c(x1, x1, p, ctr);
                    let num = mod_add(mod_add(mod_add(x1sq, x1sq, p), x1sq, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv_c(den, p, ctr).expect("nonzero 2y");
                    let lam = mod_mul_c(num, inv, p, ctr);
                    let x3 = mod_sub(mod_sub(mod_mul_c(lam, lam, p, ctr), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, ctr), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv_c(den, p, ctr).expect("nonzero dx");
                    let lam = mod_mul_c(num, inv, p, ctr);
                    let x3 = mod_sub(mod_sub(mod_mul_c(lam, lam, p, ctr), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, ctr), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut ctr = CostCounter::default();
        self.add_c(p1, p2, &mut ctr)
    }

    pub fn mul_c(&self, mut k: u64, mut base: Point, ctr: &mut CostCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_c(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_c(base, base, ctr);
            }
        }
        acc
    }

    pub fn mul(&self, k: u64, base: Point) -> Point {
        let mut ctr = CostCounter::default();
        self.mul_c(k, base, &mut ctr)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        let p = self.p;
        for _ in 0..10_000 {
            let x = rng.gen_range(p);
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = mod_sqrt(rhs, p) {
                let y = if rng.next_u64() & 1 == 1 {
                    mod_neg(y, p)
                } else {
                    y
                };
                return Point::Aff(x, y);
            }
        }
        Point::Inf
    }

    /// Exact Legendre sum point count (fast for p <= 30_000).
    pub fn count_points_legendre(&self) -> u64 {
        let p = self.p;
        let exp = (p - 1) / 2;
        let mut cnt = 1u64;
        for x in 0..p {
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if rhs == 0 {
                cnt += 1;
            } else if mod_pow(rhs, exp, p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }

    /// Exact point count via Legendre sum (small p) or Shanks-Mestre BSGS (larger p).
    pub fn count_points_exact(&self) -> u64 {
        let p = self.p;
        if p <= 8_000 {
            return self.count_points_legendre();
        }
        // Shanks-Mestre BSGS on E and its quadratic twist E^d.
        let mut d = 2u64;
        while mod_pow(d, (p - 1) / 2, p) != p - 1 {
            d += 1;
        }
        let d2 = mod_mul(d, d, p);
        let d3 = mod_mul(d2, d, p);
        let twist = Curve::new(p, mod_mul(self.a, d2, p), mod_mul(self.b, d3, p));

        let bound = 2 * isqrt_u64(p) + 1;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let span = hi - lo + 1;
        let m = isqrt_u64(span) + 1;

        let mut rng = SplitMix64::new(p ^ self.a.rotate_left(17) ^ self.b.rotate_left(33) ^ 0x1234_5678);
        let mut candidates: Option<Vec<u64>> = None;

        for iter in 0..64 {
            let use_twist = iter % 2 == 1;
            let c = if use_twist { &twist } else { self };
            let pt = c.random_point(&mut rng);
            if pt == Point::Inf {
                continue;
            }
            // Baby steps: j*pt for j in 0..=m
            let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
            let mut cur = Point::Inf;
            for j in 0..=m {
                baby.entry(cur).or_insert(j);
                cur = c.add(cur, pt);
            }
            // Giant steps across [lo, hi]
            let step = c.mul(m, pt);
            let mut base = c.mul(lo, pt);
            let mut hits = Vec::new();
            let num_giant = span / m + 2;
            for i in 0..=num_giant {
                let target = c.neg(base);
                if let Some(&j) = baby.get(&target) {
                    let ord_cand = lo + i * m + j;
                    if ord_cand >= lo && ord_cand <= hi {
                        let e_cand = if use_twist {
                            2 * (p + 1) - ord_cand
                        } else {
                            ord_cand
                        };
                        if e_cand >= lo && e_cand <= hi {
                            hits.push(e_cand);
                        }
                    }
                }
                base = c.add(base, step);
            }
            hits.sort_unstable();
            hits.dedup();
            if hits.is_empty() {
                continue;
            }
            // Expand hits by exact point order? Wait: `hits` already lists ALL multiples of ord(pt)
            // inside [lo, hi] that collide with baby steps! Let's be 100% sure: for every `k` in `[lo, hi]`
            // with `k*pt == O`, write `k - lo = i*m + j` with `0 <= j < m`; then `(lo + i*m)*pt = -(j*pt)`
            // so `target = -base = j*pt` IS in `baby`! Thus `hits` is a guaranteed superset of `#E(F_p)`.
            candidates = match candidates {
                None => Some(hits),
                Some(prev) => {
                    let set: BTreeSet<u64> = hits.into_iter().collect();
                    Some(prev.into_iter().filter(|x| set.contains(x)).collect())
                }
            };
            if let Some(ref cands) = candidates
                && cands.len() == 1
            {
                return cands[0];
            }
        }
        // Fallback (exact Legendre sum if ambiguity remained, e.g., tiny exponent group).
        self.count_points_legendre()
    }

    /// 2-division polynomial `x^3 + A x + B`.
    pub fn psi2_poly(&self) -> PolyFp {
        PolyFp::new(vec![self.b, self.a, 0, 1], self.p)
    }

    /// 3-division polynomial `3 x^4 + 6 A x^2 + 12 B x - A^2`.
    pub fn psi3_poly(&self) -> PolyFp {
        let p = self.p;
        let c0 = mod_neg(mod_mul(self.a, self.a, p), p);
        let c1 = mod_mul(12, self.b, p);
        let c2 = mod_mul(6, self.a, p);
        let c3 = 0u64;
        let c4 = 3u64 % p;
        PolyFp::new(vec![c0, c1, c2, c3, c4], p)
    }

    /// Exact Velu 2-isogeny from rational 2-torsion abscissa `x0` (`x0^3 + A x0 + B == 0`).
    pub fn velu_2_isogeny(&self, x0: u64, ctr: &mut CostCounter) -> (Curve, Velu2Map) {
        let p = self.p;
        let x0sq = mod_mul_c(x0, x0, p, ctr);
        let t = mod_add(mod_mul_c(3, x0sq, p, ctr), self.a, p);
        let w = mod_mul_c(x0, t, p, ctr);
        let ap = mod_sub(self.a, mod_mul_c(5, t, p, ctr), p);
        let bp = mod_sub(self.b, mod_mul_c(7, w, p, ctr), p);
        (Curve::new(p, ap, bp), Velu2Map { p, x0, t })
    }

    /// Exact Velu 3-isogeny from rational 3-torsion abscissa `x0` (`psi_3(x0) == 0`).
    /// Works identically for both `E(F_p)[3]` and quadratic-twist `E^d(F_p)[3]` kernels!
    pub fn velu_3_isogeny(&self, x0: u64, ctr: &mut CostCounter) -> (Curve, Velu3Map) {
        let p = self.p;
        let x0sq = mod_mul_c(x0, x0, p, ctr);
        let x0cu = mod_mul_c(x0sq, x0, p, ctr);
        let gx = mod_add(mod_mul_c(3, x0sq, p, ctr), self.a, p);
        let v = mod_add(gx, gx, p);
        let rhs = mod_add(mod_add(x0cu, mod_mul_c(self.a, x0, p, ctr), p), self.b, p);
        let u = mod_mul_c(4, rhs, p, ctr);
        let w = mod_add(u, mod_mul_c(x0, v, p, ctr), p);
        let ap = mod_sub(self.a, mod_mul_c(5, v, p, ctr), p);
        let bp = mod_sub(self.b, mod_mul_c(7, w, p, ctr), p);
        (Curve::new(p, ap, bp), Velu3Map { p, x0, v, u })
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Velu2Map {
    pub p: u64,
    pub x0: u64,
    pub t: u64,
}

impl Velu2Map {
    pub fn apply_c(&self, pt: Point, ctr: &mut CostCounter) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if x == self.x0 {
                    return Point::Inf;
                }
                let p = self.p;
                let dx = mod_sub(x, self.x0, p);
                let inv_dx = mod_inv_c(dx, p, ctr).expect("nonzero dx");
                let inv_dx2 = mod_mul_c(inv_dx, inv_dx, p, ctr);
                let xp = mod_add(x, mod_mul_c(self.t, inv_dx, p, ctr), p);
                let factor = mod_sub(1, mod_mul_c(self.t, inv_dx2, p, ctr), p);
                let yp = mod_mul_c(y, factor, p, ctr);
                Point::Aff(xp, yp)
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Velu3Map {
    pub p: u64,
    pub x0: u64,
    pub v: u64,
    pub u: u64,
}

impl Velu3Map {
    pub fn apply_c(&self, pt: Point, ctr: &mut CostCounter) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if x == self.x0 {
                    return Point::Inf;
                }
                let p = self.p;
                let dx = mod_sub(x, self.x0, p);
                let inv_dx = mod_inv_c(dx, p, ctr).expect("nonzero dx");
                let inv_dx2 = mod_mul_c(inv_dx, inv_dx, p, ctr);
                let inv_dx3 = mod_mul_c(inv_dx2, inv_dx, p, ctr);
                let xp = mod_add(
                    mod_add(x, mod_mul_c(self.v, inv_dx, p, ctr), p),
                    mod_mul_c(self.u, inv_dx2, p, ctr),
                    p,
                );
                let u2 = mod_add(self.u, self.u, p);
                let factor = mod_sub(
                    mod_sub(1, mod_mul_c(self.v, inv_dx2, p, ctr), p),
                    mod_mul_c(u2, inv_dx3, p, ctr),
                    p,
                );
                let yp = mod_mul_c(y, factor, p, ctr);
                Point::Aff(xp, yp)
            }
        }
    }
}

// ============================================================================
// Negation-Aware W=16 Pollard Rho (O(1) Memory, 100% Verified)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u32,
    pub ops30: u64,
    pub fmul: u64,
    pub finv: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

#[derive(Clone, Copy)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

pub fn pollard_rho_w16_neg(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    seed: u64,
) -> RhoResult {
    let t0 = Instant::now();
    let mut ctr = CostCounter::default();
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    // Peak working-set memory: 16 precomputed (Point, u64, u64) walk steps + 2 states = ~640 B.
    let peak_bytes = 16 * std::mem::size_of::<RhoState>() + 2 * std::mem::size_of::<RhoState>();

    for attempt in 0..32u32 {
        if attempt > 0 {
            restarts += 1;
        }
        // O(W) Teske mixed walk (12 distinct adding steps + 4 doubling steps -> instant mixing over Z/NZ):
        let mut step_pts = [Point::Inf; 12];
        let mut step_a = [0u64; 12];
        let mut step_b = [0u64; 12];
        let g2 = curve.add_c(g, g, &mut ctr);
        let q2 = curve.add_c(q, q, &mut ctr);
        step_pts[0] = curve.add_c(g, q, &mut ctr);
        step_a[0] = 1;
        step_b[0] = 1;
        step_pts[1] = curve.add_c(g2, q, &mut ctr);
        step_a[1] = 2;
        step_b[1] = 1;
        step_pts[2] = curve.add_c(g, q2, &mut ctr);
        step_a[2] = 1;
        step_b[2] = 2;
        for r in 3..12 {
            let i1 = r - 1;
            let i2 = (rng.next_u64() as usize) % (r - 1);
            step_pts[r] = curve.add_c(step_pts[i1], step_pts[i2], &mut ctr);
            step_a[r] = mod_add(step_a[i1], step_a[i2], n);
            step_b[r] = mod_add(step_b[i1], step_b[i2], n);
            if step_pts[r] == Point::Inf {
                step_pts[r] = curve.add_c(step_pts[i1], g, &mut ctr);
                step_a[r] = mod_add(step_a[i1], 1, n);
                step_b[r] = step_b[i1];
            }
        }
        if attempt > 0 {
            let idx_g = (attempt as usize) % 12;
            let idx_q = (attempt as usize + 5) % 12;
            step_pts[idx_g] = curve.add_c(step_pts[idx_g], g, &mut ctr);
            step_a[idx_g] = mod_add(step_a[idx_g], 1, n);
            step_pts[idx_q] = curve.add_c(step_pts[idx_q], q, &mut ctr);
            step_b[idx_q] = mod_add(step_b[idx_q], 1, n);
        }

        let (init_pt, init_a, init_b) = if attempt == 0 {
            let idx = (rng.next_u64() as usize) % 10 + 2;
            (step_pts[idx], step_a[idx], step_b[idx])
        } else {
            let ca = 1 + rng.gen_range(n - 1);
            let cb = 1 + rng.gen_range(n - 1);
            let pa = curve.mul_c(ca, g, &mut ctr);
            let pb = curve.mul_c(cb, q, &mut ctr);
            (curve.add_c(pa, pb, &mut ctr), ca, cb)
        };

        let advance = |st: RhoState, ctr: &mut CostCounter| -> RhoState {
            let idx = match st.pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => (x as usize) & 15,
            };
            if idx < 12 {
                let npt = curve.add_c(st.pt, step_pts[idx], ctr);
                let na = mod_add(st.a, step_a[idx], n);
                let nb = mod_add(st.b, step_b[idx], n);
                RhoState {
                    pt: npt,
                    a: na,
                    b: nb,
                }
            } else {
                let npt = curve.add_c(st.pt, st.pt, ctr);
                let na = mod_add(st.a, st.a, n);
                let nb = mod_add(st.b, st.b, n);
                RhoState {
                    pt: npt,
                    a: na,
                    b: nb,
                }
            }
        };

        // Brent cycle detection with negation-aware collision test `x(tort) == x(hare)`.
        let mut tort = RhoState {
            pt: init_pt,
            a: init_a,
            b: init_b,
        };
        let mut hare = advance(tort, &mut ctr);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 40 * (isqrt_u64(n) + 8);

        for _ in 0..max_steps {
            let collided = match (tort.pt, hare.pt) {
                (Point::Inf, Point::Inf) => true,
                (Point::Aff(x1, _), Point::Aff(x2, _)) => x1 == x2,
                _ => false,
            };
            if collided {
                // Check same sign or negated sign:
                // If tort.pt == hare.pt:  (a1 - a2) G = (b2 - b1) Q
                // If tort.pt == -hare.pt: (a1 + a2) G = -(b1 + b2) Q
                let neg_match = match (tort.pt, hare.pt) {
                    (Point::Aff(_, y1), Point::Aff(_, y2)) => y1 != y2,
                    _ => false,
                };
                let (da, db) = if neg_match {
                    (
                        mod_add(tort.a, hare.a, n),
                        mod_neg(mod_add(tort.b, hare.b, n), n),
                    )
                } else {
                    (mod_sub(tort.a, hare.a, n), mod_sub(hare.b, tort.b, n))
                };
                if db != 0
                    && let Some(inv_db) = mod_inv(db, n)
                {
                    let k_rec = mod_mul(da, inv_db, n);
                    let check = curve.mul(k_rec, g);
                    if check == q {
                        return RhoResult {
                            k_rec,
                            verified: true,
                            steps: total_steps,
                            restarts,
                            ops30: ctr.ops30(),
                            fmul: ctr.fmul,
                            finv: ctr.finv,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            peak_bytes,
                        };
                    }
                }
                break; // Degenerate collision -> deterministic restart
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = advance(hare, &mut ctr);
            total_steps += 1;
            lam += 1;
        }
    }

    RhoResult {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        restarts,
        ops30: ctr.ops30(),
        fmul: ctr.fmul,
        finv: ctr.finv,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
    }
}

// ============================================================================
// Statistics Helpers (OLS with 95% CI, Pearson r, Miller-Madow MI_bc)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (slope * x + intercept);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se = (sse / ((n - 2) as f64) / sxx).sqrt();
    // Exact t_{0.975, df} for df=26 is 2.0555; general fallback 1.96 + 2.4/df
    let t_crit = match n - 2 {
        26 => 2.0555,
        30 => 2.0423,
        df => 1.96 + 2.4 / (df as f64),
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se,
        ci95_hi: slope + t_crit * se,
        n,
    }
}

pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let nf = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
    if sxx <= 1e-18 || syy <= 1e-18 {
        return 0.0;
    }
    sxy / (sxx * syy).sqrt()
}

/// Miller-Madow bias-corrected mutual information in bits for binary `(x_bit, y_bit)` pairs.
pub fn mi_bc_binary(xs: &[bool], ys: &[bool]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n == 0.0 {
        return (0.0, 0.0);
    }
    let mut c = [[0usize; 2]; 2];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        c[usize::from(x)][usize::from(y)] += 1;
    }
    let px = [(c[0][0] + c[0][1]) as f64 / n, (c[1][0] + c[1][1]) as f64 / n];
    let py = [(c[0][0] + c[1][0]) as f64 / n, (c[0][1] + c[1][1]) as f64 / n];
    let nx = usize::from(px[0] > 0.0) + usize::from(px[1] > 0.0);
    let ny = usize::from(py[0] > 0.0) + usize::from(py[1] > 0.0);
    if nx <= 1 || ny <= 1 {
        return (0.0, 0.0);
    }
    let mut mi_raw = 0.0;
    for i in 0..2 {
        for j in 0..2 {
            if c[i][j] > 0 {
                let pxy = c[i][j] as f64 / n;
                mi_raw += pxy * (pxy / (px[i] * py[j])).log2();
            }
        }
    }
    let mm_bias = ((nx - 1) * (ny - 1)) as f64 / (2.0 * n * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm_bias).max(0.0);
    (mi_raw, mi_bc)
}

// ============================================================================
// Panel 1: Exact Phi_2/Phi_3 vs Velu + Multi-Level Kohel Volcanoes
// ============================================================================

#[derive(Clone, Debug)]
pub struct VolcanoReport {
    pub ell: u64,
    pub height: usize,
    pub crater_name: String,
    pub d0: i64,
    pub kronecker: i32,
    pub p: u64,
    pub j_crater: u64,
    pub total_vertices: usize,
    pub expected_vertices: usize,
    pub crater_horiz_deg: usize,
    pub expected_crater_horiz_deg: usize,
    pub crater_total_deg: usize,
    pub interior_count: usize,
    pub interior_deg_ok: usize,
    pub floor_count: usize,
    pub floor_deg_ok: usize,
    pub valuation_exact_matches: usize,
    pub all_laws_ok: bool,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub velu_phi2_total: usize,
    pub velu_phi2_exact: usize,
    pub velu_phi3_total: usize,
    pub velu_phi3_exact: usize,
    pub volcanoes: Vec<VolcanoReport>,
    pub volcanoes_total: usize,
    pub volcanoes_all_ok: usize,
    pub total_volcano_vertices: usize,
    pub total_valuation_exact: usize,
}

fn find_volcano_prime(ell: u64, h: usize, d0_abs: u64, j_crater_z: i128, rng: &mut SplitMix64) -> (u64, u64) {
    // 4p = t^2 + |D_crater| * (ell^h * u)^2, with ell not dividing u, t^2 == -|D_crater|*(ell^h u)^2 mod 4
    let ell_h = ell.pow(h as u32);
    let min_p = 32_768u64;
    for u in 1u64..400 {
        if u.is_multiple_of(ell) {
            continue;
        }
        let v = ell_h * u;
        let dv2 = (d0_abs as u128) * (v as u128) * (v as u128);
        let start_t = (rng.gen_range(200) + 1) | 1;
        for step in 0..800u64 {
            let t = start_t + step;
            let num = (t as u128) * (t as u128) + dv2;
            if !num.is_multiple_of(4) {
                continue;
            }
            let p_cand = (num / 4) as u64;
            if p_cand < min_p || !is_prime_u64(p_cand) {
                continue;
            }
            if p_cand.is_multiple_of(ell) || p_cand.is_multiple_of(d0_abs) {
                continue;
            }
            // Also verify `v` has exact ell-adic valuation `h` and `j_crater` not 0 or 1728 mod p
            let jc = mod_from_i128(j_crater_z, p_cand);
            if jc == 0 || jc == 1728 % p_cand {
                continue;
            }
            return (p_cand, t);
        }
    }
    panic!("Failed to find volcano prime for ell={ell}, h={h}, |D|={d0_abs}");
}

pub fn run_panel1(seed_phi2: u64, seed_phi3: u64, seed_volc: u64) -> Panel1Report {
    // 1A: 120 live Velu 2-isogenies vs Phi_2(j, Y)
    let mut rng2 = SplitMix64::new(seed_phi2);
    let mut velu_phi2_exact = 0usize;
    let velu_phi2_total = 120usize;
    let mut found2 = 0usize;
    let mut ctr = CostCounter::default();
    while found2 < velu_phi2_total {
        let p = (1u64 << 12) + rng2.gen_range(1u64 << 13);
        if !is_prime_u64(p) || p <= 37 {
            continue;
        }
        let a = 1 + rng2.gen_range(p - 1);
        let x0 = rng2.gen_range(p);
        // Force x0 to be a root of x^3 + A x + B = 0 -> B = -(x0^3 + A x0) mod p
        let b = mod_neg(
            mod_add(mod_mul(mod_mul(x0, x0, p), x0, p), mod_mul(a, x0, p), p),
            p,
        );
        let curve = Curve::new(p, a, b);
        if !curve.discriminant_nonzero() {
            continue;
        }
        let j1 = curve.j_invariant();
        if j1 == 0 || j1 == 1728 % p {
            continue;
        }
        let (cod, map) = curve.velu_2_isogeny(x0, &mut ctr);
        if !cod.discriminant_nonzero() {
            continue;
        }
        let j2 = cod.j_invariant();
        let eval_zero = phi2_eval_fp(j1, j2, p) == 0;
        let poly = phi2_poly_fp(j1, p, &mut ctr);
        let rts = roots_fp(&poly, p, &mut ctr);
        let in_roots = rts.iter().any(|&(r, _)| r == j2);
        // Also verify homomorphism on a random point
        let pt = curve.random_point(&mut rng2);
        let p2 = curve.add(pt, pt);
        let push_ok = cod.is_on_curve(map.apply_c(pt, &mut ctr))
            && cod.add(map.apply_c(pt, &mut ctr), map.apply_c(pt, &mut ctr))
                == map.apply_c(p2, &mut ctr);
        if eval_zero && in_roots && push_ok {
            velu_phi2_exact += 1;
        }
        found2 += 1;
    }

    // 1B: 120 live Velu 3-isogenies vs Phi_3(j, Y)
    let mut rng3 = SplitMix64::new(seed_phi3);
    let mut velu_phi3_exact = 0usize;
    let velu_phi3_total = 120usize;
    let mut found3 = 0usize;
    while found3 < velu_phi3_total {
        let p = (1u64 << 12) + rng3.gen_range(1u64 << 13);
        if !is_prime_u64(p) || p <= 37 {
            continue;
        }
        let a = 1 + rng3.gen_range(p - 1);
        let x0 = 1 + rng3.gen_range(p - 1);
        // Solve psi_3(x0) = 3 x0^4 + 6 A x0^2 + 12 B x0 - A^2 = 0 for B:
        // 12 B x0 = A^2 - 3 x0^4 - 6 A x0^2
        let x0_2 = mod_mul(x0, x0, p);
        let x0_4 = mod_mul(x0_2, x0_2, p);
        let rhs = mod_sub(
            mod_sub(mod_mul(a, a, p), mod_mul(3, x0_4, p), p),
            mod_mul(6, mod_mul(a, x0_2, p), p),
            p,
        );
        let den = mod_mul(12, x0, p);
        let Some(inv_den) = mod_inv(den, p) else {
            continue;
        };
        let b = mod_mul(rhs, inv_den, p);
        let curve = Curve::new(p, a, b);
        if !curve.discriminant_nonzero() {
            continue;
        }
        let j1 = curve.j_invariant();
        if j1 == 0 || j1 == 1728 % p {
            continue;
        }
        let (cod, map) = curve.velu_3_isogeny(x0, &mut ctr);
        if !cod.discriminant_nonzero() {
            continue;
        }
        let j2 = cod.j_invariant();
        let eval_zero = phi3_eval_fp(j1, j2, p) == 0;
        let poly = phi3_poly_fp(j1, p, &mut ctr);
        let rts = roots_fp(&poly, p, &mut ctr);
        let in_roots = rts.iter().any(|&(r, _)| r == j2);
        let pt = curve.random_point(&mut rng3);
        let p3 = curve.mul(5, pt);
        let mpt = map.apply_c(pt, &mut ctr);
        let push_ok = cod.is_on_curve(mpt) && cod.mul(5, mpt) == map.apply_c(p3, &mut ctr);
        if eval_zero && in_roots && push_ok {
            velu_phi3_exact += 1;
        }
        found3 += 1;
    }

    // 1C: 21 Explicit Multi-Level Kohel Volcanoes (12 for ell=2, 9 for ell=3)
    let mut rng_v = SplitMix64::new(seed_volc);
    let ell2_specs: [(&str, i64, i128, i32); 3] = [
        ("inert_D-11", -11, -32_768, -1),
        ("ramified_D-8", -8, 8_000, 0),
        ("split_D-7", -7, -3_375, 1),
    ];
    let ell3_specs: [(&str, i64, i128, i32); 3] = [
        ("inert_D-7", -7, -3_375, -1),
        ("ramified_D-12", -12, 54_000, 0),
        ("split_D-11", -11, -32_768, 1),
    ];

    let mut volcanoes = Vec::new();
    let mut all_configs: Vec<(u64, usize, &str, i64, i128, i32)> = Vec::new();
    for h in 1..=4usize {
        for &(name, d0, jc, kron) in &ell2_specs {
            all_configs.push((2, h, name, d0, jc, kron));
        }
    }
    for h in 1..=3usize {
        for &(name, d0, jc, kron) in &ell3_specs {
            all_configs.push((3, h, name, d0, jc, kron));
        }
    }

    for (ell, h, name, d0, jc_z, kron) in all_configs {
        let (p, _t) = find_volcano_prime(ell, h, d0.unsigned_abs(), jc_z, &mut rng_v);
        let j_crater = mod_from_i128(jc_z, p);

        // BFS from j_crater over F_p roots of Phi_ell(j, Y)
        let mut depth: BTreeMap<u64, usize> = BTreeMap::new();
        let mut adj: BTreeMap<u64, Vec<(u64, usize)>> = BTreeMap::new();
        let mut q = VecDeque::new();
        depth.insert(j_crater, 0);
        q.push_back(j_crater);

        while let Some(u) = q.pop_front() {
            let poly = if ell == 2 {
                phi2_poly_fp(u, p, &mut ctr)
            } else {
                phi3_poly_fp(u, p, &mut ctr)
            };
            let rts = roots_fp(&poly, p, &mut ctr);
            let du = depth[&u];
            for &(v, _) in &rts {
                if let std::collections::btree_map::Entry::Vacant(e) = depth.entry(v) {
                    e.insert(du + 1);
                    q.push_back(v);
                }
            }
            adj.insert(u, rts);
        }

        // Verify Kohel degree laws
        let expected_crater_horiz = (1 + kron) as usize;
        let desc0 = (ell as i32 - kron) as usize;
        let mut expected_vertices = 1usize;
        let mut level_sz = desc0;
        for _ in 1..=h {
            expected_vertices += level_sz;
            level_sz *= ell as usize;
        }

        let crater_edges = &adj[&j_crater];
        let crater_horiz_deg = crater_edges
            .iter()
            .filter(|&&(v, _)| v == j_crater)
            .map(|&(_, m)| m)
            .sum::<usize>();
        let crater_total_deg = crater_edges.iter().map(|&(_, m)| m).sum::<usize>();

        let mut interior_count = 0usize;
        let mut interior_deg_ok = 0usize;
        let mut floor_count = 0usize;
        let mut floor_deg_ok = 0usize;
        let mut floor_nodes = Vec::new();

        for (&u, &d) in &depth {
            let deg: usize = adj[&u].iter().map(|&(_, m)| m).sum();
            if d == 0 {
                continue;
            } else if d < h {
                interior_count += 1;
                if deg == (ell as usize + 1) {
                    interior_deg_ok += 1;
                }
            } else if d == h {
                floor_count += 1;
                if deg == 1 {
                    floor_deg_ok += 1;
                }
            }
            if deg == 1 {
                floor_nodes.push(u);
            }
        }

        // Recover ell-adic valuation v_ell(v) strictly from graph topology via shortest path to floor (deg == 1)
        let mut dist_floor: BTreeMap<u64, usize> = BTreeMap::new();
        let mut fq = VecDeque::new();
        for &fn_node in &floor_nodes {
            dist_floor.insert(fn_node, 0);
            fq.push_back(fn_node);
        }
        while let Some(u) = fq.pop_front() {
            let du = dist_floor[&u];
            for &(v, _) in &adj[&u] {
                if let std::collections::btree_map::Entry::Vacant(e) = dist_floor.entry(v) {
                    e.insert(du + 1);
                    fq.push_back(v);
                }
            }
        }

        let mut valuation_exact_matches = 0usize;
        for (&u, &d) in &depth {
            let true_val = h - d;
            if dist_floor.get(&u) == Some(&true_val) {
                valuation_exact_matches += 1;
            }
        }

        let all_laws_ok = depth.len() == expected_vertices
            && crater_horiz_deg == expected_crater_horiz
            && crater_total_deg == (ell as usize + 1)
            && interior_deg_ok == interior_count
            && floor_deg_ok == floor_count
            && valuation_exact_matches == depth.len();

        volcanoes.push(VolcanoReport {
            ell,
            height: h,
            crater_name: name.to_string(),
            d0,
            kronecker: kron,
            p,
            j_crater,
            total_vertices: depth.len(),
            expected_vertices,
            crater_horiz_deg,
            expected_crater_horiz_deg: expected_crater_horiz,
            crater_total_deg,
            interior_count,
            interior_deg_ok,
            floor_count,
            floor_deg_ok,
            valuation_exact_matches,
            all_laws_ok,
        });
    }

    let volcanoes_total = volcanoes.len();
    let volcanoes_all_ok = volcanoes.iter().filter(|v| v.all_laws_ok).count();
    let total_volcano_vertices = volcanoes.iter().map(|v| v.total_vertices).sum();
    let total_valuation_exact = volcanoes.iter().map(|v| v.valuation_exact_matches).sum();

    Panel1Report {
        velu_phi2_total,
        velu_phi2_exact,
        velu_phi3_total,
        velu_phi3_exact,
        volcanoes,
        volcanoes_total,
        volcanoes_all_ok,
        total_volcano_vertices,
        total_valuation_exact,
    }
}

// ============================================================================
// Panel 2: Supersingular F_{p^2} Phi_2 Ramanujan Expander & Claw-Finding
// ============================================================================

#[derive(Clone, Debug)]
pub struct SupersingularPrimeReport {
    pub bits: u32,
    pub p: u64,
    pub num_vertices: usize,
    pub expected_eichler_deuring: usize,
    pub regular3_vertices: usize,
    pub floor_vertices: usize,
    pub diameter: usize,
    pub claw_targets: usize,
    pub claw_verified: usize,
    pub mean_claw_path_len: f64,
    pub max_claw_path_len: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub primes: Vec<SupersingularPrimeReport>,
    pub total_primes: usize,
    pub eichler_deuring_exact: usize,
    pub total_vertices: usize,
    pub total_regular3_vertices: usize,
    pub total_floor_vertices: usize,
    pub total_claw_targets: usize,
    pub total_claw_verified: usize,
}

fn eichler_deuring_ss_count(p: u64) -> usize {
    // For p >= 5, p == 3 mod 4:
    // p == 7 mod 12 => floor(p/12) + 1; p == 11 mod 12 => floor(p/12) + 2.
    let base = (p / 12) as usize;
    match p % 12 {
        7 => base + 1,
        11 => base + 2,
        _ => unreachable!("p must be 3 mod 4 and prime >= 7"),
    }
}

/// Meet-in-the-middle claw-finding path between `start` and `goal` in the `Phi_2` graph.
fn mitm_claw_path(
    adj: &HashMap<Fp2, Vec<Fp2>>,
    start: Fp2,
    goal: Fp2,
) -> Option<Vec<Fp2>> {
    if start == goal {
        return Some(vec![start]);
    }
    let mut par_f: HashMap<Fp2, Fp2> = HashMap::new();
    let mut par_b: HashMap<Fp2, Fp2> = HashMap::new();
    let mut q_f = VecDeque::new();
    let mut q_b = VecDeque::new();
    par_f.insert(start, start);
    par_b.insert(goal, goal);
    q_f.push_back(start);
    q_b.push_back(goal);

    let mut meeting: Option<Fp2> = None;
    while !q_f.is_empty() && !q_b.is_empty() && meeting.is_none() {
        // Expand smaller frontier by one full layer
        if q_f.len() <= q_b.len() {
            let sz = q_f.len();
            for _ in 0..sz {
                let u = q_f.pop_front().unwrap();
                for &v in &adj[&u] {
                    if let std::collections::hash_map::Entry::Vacant(e) = par_f.entry(v) {
                        e.insert(u);
                        if par_b.contains_key(&v) {
                            meeting = Some(v);
                            break;
                        }
                        q_f.push_back(v);
                    }
                }
                if meeting.is_some() {
                    break;
                }
            }
        } else {
            let sz = q_b.len();
            for _ in 0..sz {
                let u = q_b.pop_front().unwrap();
                for &v in &adj[&u] {
                    if let std::collections::hash_map::Entry::Vacant(e) = par_b.entry(v) {
                        e.insert(u);
                        if par_f.contains_key(&v) {
                            meeting = Some(v);
                            break;
                        }
                        q_b.push_back(v);
                    }
                }
                if meeting.is_some() {
                    break;
                }
            }
        }
    }

    let mid = meeting?;
    let mut left = Vec::new();
    let mut cur = mid;
    loop {
        left.push(cur);
        let prev = par_f[&cur];
        if prev == cur {
            break;
        }
        cur = prev;
    }
    left.reverse();
    let mut cur = mid;
    loop {
        let next = par_b[&cur];
        if next == cur {
            break;
        }
        left.push(next);
        cur = next;
    }
    Some(left)
}

pub fn run_panel2(
    ss_bits: &[u32],
    claw_targets_per_prime: usize,
    seed_primes: u64,
    seed_targets: u64,
) -> Panel2Report {
    let mut rng_p = SplitMix64::new(seed_primes);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut used_primes = BTreeSet::new();
    let mut reports = Vec::with_capacity(ss_bits.len());

    for &bits in ss_bits {
        let lo = 1u64 << (bits - 1);
        let span = 1u64 << (bits - 1);
        let p = loop {
            let cand = (lo + rng_p.gen_range(span)) | 3; // force 3 mod 4
            if cand >= 19 && is_prime_u64(cand) && !used_primes.contains(&cand) {
                used_primes.insert(cand);
                break cand;
            }
        };

        let j1728 = Fp2::from_fp(1728 % p, p);
        let mut adj_mult: HashMap<Fp2, Vec<(Fp2, usize)>> = HashMap::new();
        let mut adj_simple: HashMap<Fp2, Vec<Fp2>> = HashMap::new();
        let mut q = VecDeque::new();
        adj_mult.insert(j1728, Vec::new());
        q.push_back(j1728);

        while let Some(u) = q.pop_front() {
            let poly = phi2_poly_fp2(u, p);
            let rts = roots_fp2(&poly, p);
            let mut nbrs = Vec::with_capacity(rts.len());
            for &(v, _) in &rts {
                nbrs.push(v);
                if let std::collections::hash_map::Entry::Vacant(e) = adj_mult.entry(v) {
                    e.insert(Vec::new());
                    q.push_back(v);
                }
            }
            adj_simple.insert(u, nbrs);
            adj_mult.insert(u, rts);
        }

        let mut vertices: Vec<Fp2> = adj_mult.keys().copied().collect();
        vertices.sort();
        let num_vertices = vertices.len();
        let expected_ed = eichler_deuring_ss_count(p);
        let mut regular3_vertices = 0usize;
        let mut floor_vertices = 0usize;
        for &u in &vertices {
            let deg: usize = adj_mult[&u].iter().map(|&(_, m)| m).sum();
            if deg == 3 {
                regular3_vertices += 1;
            }
            if deg <= 1 {
                floor_vertices += 1;
            }
        }

        // Exact undirected simple-graph diameter via all-pairs BFS (n <= 700 is instant).
        let idx_map: HashMap<Fp2, usize> = vertices
            .iter()
            .enumerate()
            .map(|(i, &v)| (v, i))
            .collect();
        let mut adj_idx: Vec<Vec<usize>> = vec![Vec::new(); num_vertices];
        for (i, &u) in vertices.iter().enumerate() {
            for &v in &adj_simple[&u] {
                let j = idx_map[&v];
                if i != j {
                    adj_idx[i].push(j);
                    adj_idx[j].push(i);
                }
            }
        }
        for row in &mut adj_idx {
            row.sort_unstable();
            row.dedup();
        }
        let mut diameter = 0usize;
        let mut dist = vec![usize::MAX; num_vertices];
        let mut bq = VecDeque::new();
        for s in 0..num_vertices {
            dist.fill(usize::MAX);
            dist[s] = 0;
            bq.push_back(s);
            while let Some(u) = bq.pop_front() {
                let du = dist[u];
                if du > diameter {
                    diameter = du;
                }
                for &v in &adj_idx[u] {
                    if dist[v] == usize::MAX {
                        dist[v] = du + 1;
                        bq.push_back(v);
                    }
                }
            }
        }

        // Symmetrized simple adjacency for MITM claw finding (Phi_2(X,Y) is symmetric!).
        let mut sym_adj: HashMap<Fp2, Vec<Fp2>> = HashMap::with_capacity(num_vertices);
        for (i, &u) in vertices.iter().enumerate() {
            let nbrs: Vec<Fp2> = adj_idx[i].iter().map(|&j| vertices[j]).collect();
            sym_adj.insert(u, nbrs);
        }

        let non_1728: Vec<Fp2> = vertices.iter().copied().filter(|&v| v != j1728).collect();
        let mut claw_verified = 0usize;
        let mut total_len = 0usize;
        let mut max_len = 0usize;
        for _ in 0..claw_targets_per_prime {
            let start = non_1728[rng_t.gen_range(non_1728.len() as u64) as usize];
            if let Some(path) = mitm_claw_path(&sym_adj, start, j1728) {
                let ok = path.first() == Some(&start)
                    && path.last() == Some(&j1728)
                    && path.windows(2).all(|w| phi2_eval_fp2(w[0], w[1], p).is_zero());
                if ok {
                    claw_verified += 1;
                    let plen = path.len() - 1;
                    total_len += plen;
                    if plen > max_len {
                        max_len = plen;
                    }
                }
            }
        }

        reports.push(SupersingularPrimeReport {
            bits,
            p,
            num_vertices,
            expected_eichler_deuring: expected_ed,
            regular3_vertices,
            floor_vertices,
            diameter,
            claw_targets: claw_targets_per_prime,
            claw_verified,
            mean_claw_path_len: total_len as f64 / claw_targets_per_prime as f64,
            max_claw_path_len: max_len,
        });
    }

    let total_primes = reports.len();
    let eichler_deuring_exact = reports
        .iter()
        .filter(|r| r.num_vertices == r.expected_eichler_deuring)
        .count();
    let total_vertices = reports.iter().map(|r| r.num_vertices).sum();
    let total_regular3_vertices = reports.iter().map(|r| r.regular3_vertices).sum();
    let total_floor_vertices = reports.iter().map(|r| r.floor_vertices).sum();
    let total_claw_targets = reports.iter().map(|r| r.claw_targets).sum();
    let total_claw_verified = reports.iter().map(|r| r.claw_verified).sum();

    Panel2Report {
        primes: reports,
        total_primes,
        eichler_deuring_exact,
        total_vertices,
        total_regular3_vertices,
        total_floor_vertices,
        total_claw_targets,
        total_claw_verified,
    }
}

// ============================================================================
// Panel 3 & Panel 4: Cold Prime-Order E(F_p) Corpus, Isolation, Tate Invariance,
//                    Zero Leakage, & Live Benchmarks
// ============================================================================

#[derive(Clone, Debug)]
pub struct ColdCurveInstance {
    pub idx: usize,
    pub bits: u32,
    pub curve: Curve,
    pub n: u64,
    pub trace: i64,
    pub disc: i128,
    pub disc_mod8: u64,
    pub v3_disc: u32,
    pub j: u64,
    pub emb_deg: u64,
    pub g: Point,
}

pub fn sample_cold_prime_order_corpus(
    bits_list: &[u32],
    min_emb_deg: u64,
    seed: u64,
) -> Vec<ColdCurveInstance> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(bits_list.len());
    let mut used_p = BTreeSet::new();

    for (idx, &bits) in bits_list.iter().enumerate() {
        // Alternate slots: even indices require p == 1 mod 3 and t == 1 mod 3 (live twist-3-torsion Phi_3 roots);
        // odd indices require p == 2 mod 3 (proving Mod-3 Dichotomy -> 0 Phi_3 roots).
        let want_twist3 = idx % 2 == 0;
        let lo = 1u64 << (bits - 1);
        let span = 1u64 << (bits - 1);
        let inst = 'curve_search: loop {
            let p = (lo + rng.gen_range(span)) | 1;
            if !is_prime_u64(p) || used_p.contains(&p) {
                continue;
            }
            if want_twist3 && p % 3 != 1 {
                continue;
            }
            if !want_twist3 && p % 3 != 2 {
                continue;
            }
            for _ in 0..40 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                let curve = Curve::new(p, a, b);
                if !curve.discriminant_nonzero() {
                    continue;
                }
                let j = curve.j_invariant();
                if j == 0 || j == 1728 % p {
                    continue;
                }
                let n = curve.count_points_exact();
                if n == p || n <= 19 || !is_prime_u64(n) {
                    continue;
                }
                let trace = (p as i64) + 1 - (n as i64);
                if want_twist3 && trace.rem_euclid(3) != 1 {
                    continue;
                }
                let emb_deg = embedding_degree(p, n);
                if emb_deg < min_emb_deg {
                    continue;
                }
                let g = curve.random_point(&mut rng);
                if g == Point::Inf || curve.mul(n, g) != Point::Inf {
                    continue;
                }
                let disc = (trace as i128) * (trace as i128) - 4 * (p as i128);
                let disc_mod8 = disc.rem_euclid(8) as u64;
                let mut tmp = disc.unsigned_abs();
                let mut v3 = 0u32;
                while tmp > 0 && tmp.is_multiple_of(3) {
                    tmp /= 3;
                    v3 += 1;
                }
                used_p.insert(p);
                break 'curve_search ColdCurveInstance {
                    idx,
                    bits,
                    curve,
                    n,
                    trace,
                    disc,
                    disc_mod8,
                    v3_disc: v3,
                    j,
                    emb_deg,
                    g,
                };
            }
        };
        out.push(inst);
    }
    out
}

#[derive(Clone, Debug)]
pub struct Panel3CurveAudit {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub trace: i64,
    pub p_mod3: u64,
    pub t_mod3: u64,
    pub disc_mod8: u64,
    pub v3_disc: u32,
    pub j: u64,
    pub emb_deg: u64,
    pub phi2_fp_roots: usize,
    pub phi3_fp_roots_at_origin: usize,
    pub phi3_component_visited: usize,
    pub phi3_tate_order_matches: usize,
    pub phi3_emb_deg_matches: usize,
    pub phi3_weak_neighbors: usize,
    pub phi3_velu_chain_steps: usize,
    pub phi3_velu_pushforward_ok: usize,
    pub mean_rho_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub curves: Vec<Panel3CurveAudit>,
    pub total_curves: usize,
    pub disc_mod8_eq5_count: usize,
    pub phi2_zero_root_count: usize,
    pub curves_with_phi3_roots: usize,
    pub mod3_dichotomy_exact_count: usize,
    pub total_phi3_neighbors_visited: usize,
    pub total_phi3_tate_matches: usize,
    pub total_phi3_emb_matches: usize,
    pub total_weak_neighbors: usize,
    pub total_velu_chain_steps: usize,
    pub total_velu_pushforward_ok: usize,
    pub leakage_rho_solves: usize,
    pub leakage_rho_verified: usize,
    pub r_phi3_roots_vs_rho: f64,
    pub r_v3_disc_vs_rho: f64,
    pub r_j_norm_vs_rho: f64,
    pub max_abs_r: f64,
    pub mi_bc_phi2: f64,
    pub mi_bc_phi3_has_root: f64,
    pub mi_bc_v3_ge2: f64,
    pub mi_bc_j_half: f64,
    pub max_mi_bc: f64,
}

pub fn run_panel3(
    corpus: &[ColdCurveInstance],
    max_depth: usize,
    leakage_seeds_per_curve: usize,
    seed_leakage: u64,
) -> Panel3Report {
    let mut rng = SplitMix64::new(seed_leakage);
    let mut ctr = CostCounter::default();
    let mut audits = Vec::with_capacity(corpus.len());

    let mut all_phi2_bit = Vec::with_capacity(corpus.len() * leakage_seeds_per_curve);
    let mut all_phi3_bit = Vec::with_capacity(corpus.len() * leakage_seeds_per_curve);
    let mut all_v3_bit = Vec::with_capacity(corpus.len() * leakage_seeds_per_curve);
    let mut all_j_bit = Vec::with_capacity(corpus.len() * leakage_seeds_per_curve);
    let mut all_rho_ratios = Vec::with_capacity(corpus.len() * leakage_seeds_per_curve);

    let mut leakage_rho_solves = 0usize;
    let mut leakage_rho_verified = 0usize;

    for inst in corpus {
        let p = inst.curve.p;
        let phi2_p = phi2_poly_fp(inst.j, p, &mut ctr);
        let r2 = roots_fp(&phi2_p, p, &mut ctr);
        let phi2_fp_roots = r2.len();

        let phi3_p = phi3_poly_fp(inst.j, p, &mut ctr);
        let r3 = roots_fp(&phi3_p, p, &mut ctr);
        let phi3_fp_roots_at_origin = r3.len();

        // BFS over concrete Velu 3-isogeny neighbors up to depth `max_depth` (bounded to 64 vertices)
        let mut visited: HashMap<u64, (Curve, usize)> = HashMap::new();
        let mut q = VecDeque::new();
        visited.insert(inst.j, (inst.curve, 0));
        q.push_back((inst.j, inst.curve, 0usize));

        while let Some((_ju, cu, du)) = q.pop_front() {
            if du >= max_depth || visited.len() >= 64 {
                continue;
            }
            let psi3 = cu.psi3_poly();
            let ker_roots = roots_fp(&psi3, p, &mut ctr);
            for (x0, _) in ker_roots {
                let (cod, _) = cu.velu_3_isogeny(x0, &mut ctr);
                if !cod.discriminant_nonzero() {
                    continue;
                }
                let jv = cod.j_invariant();
                debug_assert_eq!(phi3_eval_fp(cu.j_invariant(), jv, p), 0);
                if !visited.contains_key(&jv) && visited.len() < 64 {
                    visited.insert(jv, (cod, du + 1));
                    q.push_back((jv, cod, du + 1));
                }
            }
        }

        // Verify Tate order invariance, embedding degree invariance, and 0 weak neighbors on ALL reached neighbors!
        let mut tate_ok = 0usize;
        let mut emb_ok = 0usize;
        let mut weak_cnt = 0usize;
        for (&jv, &(cv, _d)) in &visited {
            if jv == inst.j {
                continue;
            }
            let nv = cv.count_points_exact();
            let embv = embedding_degree(p, nv);
            if nv == inst.n {
                tate_ok += 1;
            }
            if embv == inst.emb_deg {
                emb_ok += 1;
            }
            if !is_prime_u64(nv) || nv == p || embv <= 20 {
                weak_cnt += 1;
            }
        }
        let phi3_neighbors = visited.len() - 1;

        // Live concrete Velu 3-isogeny chain pushforward verification up to `max_depth` steps
        let k_test = 2 + rng.gen_range(inst.n - 3);
        let q_test = inst.curve.mul(k_test, inst.g);
        let mut cur_c = inst.curve;
        let mut cur_g = inst.g;
        let mut cur_q = q_test;
        let mut prev_j = u64::MAX;
        let mut chain_steps = 0usize;
        let mut push_ok = 0usize;
        for _ in 0..max_depth {
            let psi3 = cur_c.psi3_poly();
            let ker_roots = roots_fp(&psi3, p, &mut ctr);
            if ker_roots.is_empty() {
                break;
            }
            // Prefer non-backtracking step if possible
            let mut chosen = None;
            for (x0, _) in &ker_roots {
                let (cod, map) = cur_c.velu_3_isogeny(*x0, &mut ctr);
                if !cod.discriminant_nonzero() {
                    continue;
                }
                let jnext = cod.j_invariant();
                if chosen.is_none() || jnext != prev_j {
                    chosen = Some((cod, map, jnext));
                    if jnext != prev_j {
                        break;
                    }
                }
            }
            let Some((next_c, map, jnext)) = chosen else {
                break;
            };
            let next_g = map.apply_c(cur_g, &mut ctr);
            let next_q = map.apply_c(cur_q, &mut ctr);
            chain_steps += 1;
            if next_c.is_on_curve(next_g)
                && next_c.is_on_curve(next_q)
                && next_g != Point::Inf
                && next_c.mul(k_test, next_g) == next_q
                && phi3_eval_fp(cur_c.j_invariant(), jnext, p) == 0
            {
                push_ok += 1;
            }
            prev_j = cur_c.j_invariant();
            cur_c = next_c;
            cur_g = next_g;
            cur_q = next_q;
        }

        // 3C: Run `leakage_seeds_per_curve` cold Pollard rho solves for zero-leakage correlation & MI_bc
        let sqrtn = (inst.n as f64).sqrt();
        let mut sum_ratio = 0.0;
        for _ in 0..leakage_seeds_per_curve {
            let k_sec = 2 + rng.gen_range(inst.n - 3);
            let q_pt = inst.curve.mul(k_sec, inst.g);
            let rseed = rng.next_u64();
            let res = pollard_rho_w16_neg(&inst.curve, inst.n, inst.g, q_pt, rseed);
            leakage_rho_solves += 1;
            if res.verified {
                leakage_rho_verified += 1;
            }
            let ratio = res.steps as f64 / sqrtn;
            sum_ratio += ratio;
            all_phi2_bit.push(phi2_fp_roots > 0);
            all_phi3_bit.push(phi3_fp_roots_at_origin > 0);
            all_v3_bit.push(inst.v3_disc >= 2);
            all_j_bit.push(inst.j >= p / 2);
            all_rho_ratios.push(ratio);
        }

        audits.push(Panel3CurveAudit {
            idx: inst.idx,
            bits: inst.bits,
            p,
            n: inst.n,
            trace: inst.trace,
            p_mod3: p % 3,
            t_mod3: inst.trace.rem_euclid(3) as u64,
            disc_mod8: inst.disc_mod8,
            v3_disc: inst.v3_disc,
            j: inst.j,
            emb_deg: inst.emb_deg,
            phi2_fp_roots,
            phi3_fp_roots_at_origin,
            phi3_component_visited: phi3_neighbors,
            phi3_tate_order_matches: tate_ok,
            phi3_emb_deg_matches: emb_ok,
            phi3_weak_neighbors: weak_cnt,
            phi3_velu_chain_steps: chain_steps,
            phi3_velu_pushforward_ok: push_ok,
            mean_rho_ratio: sum_ratio / leakage_seeds_per_curve as f64,
        });
    }

    // Compute curve-level Pearson correlations
    let ys_curve: Vec<f64> = audits.iter().map(|a| a.mean_rho_ratio).collect();
    let xs_phi3: Vec<f64> = audits
        .iter()
        .map(|a| a.phi3_fp_roots_at_origin as f64)
        .collect();
    let xs_v3: Vec<f64> = audits.iter().map(|a| a.v3_disc as f64).collect();
    let xs_j: Vec<f64> = audits.iter().map(|a| a.j as f64 / a.p as f64).collect();

    let r_phi3 = pearson_r(&xs_phi3, &ys_curve);
    let r_v3 = pearson_r(&xs_v3, &ys_curve);
    let r_j = pearson_r(&xs_j, &ys_curve);
    let max_abs_r = r_phi3.abs().max(r_v3.abs()).max(r_j.abs());

    // Compute solve-level Miller-Madow bias-corrected MI_bc against median rho ratio
    let mut sorted_r = all_rho_ratios.clone();
    sorted_r.sort_by(|a, b| a.total_cmp(b));
    let med_r = sorted_r[sorted_r.len() / 2];
    let y_bits: Vec<bool> = all_rho_ratios.iter().map(|&r| r >= med_r).collect();
    let (_, mi_bc_phi2) = mi_bc_binary(&all_phi2_bit, &y_bits);
    let (_, mi_bc_phi3) = mi_bc_binary(&all_phi3_bit, &y_bits);
    let (_, mi_bc_v3) = mi_bc_binary(&all_v3_bit, &y_bits);
    let (_, mi_bc_j) = mi_bc_binary(&all_j_bit, &y_bits);
    let max_mi_bc = mi_bc_phi2.max(mi_bc_phi3).max(mi_bc_v3).max(mi_bc_j);

    let total_curves = audits.len();
    let disc_mod8_eq5_count = audits.iter().filter(|a| a.disc_mod8 == 5).count();
    let phi2_zero_root_count = audits.iter().filter(|a| a.phi2_fp_roots == 0).count();
    let curves_with_phi3_roots = audits
        .iter()
        .filter(|a| a.phi3_fp_roots_at_origin > 0)
        .count();
    let mod3_dichotomy_exact_count = audits
        .iter()
        .filter(|a| (a.phi3_fp_roots_at_origin > 0) == (a.p_mod3 == 1 && a.t_mod3 == 1))
        .count();
    let total_phi3_neighbors_visited = audits.iter().map(|a| a.phi3_component_visited).sum();
    let total_phi3_tate_matches = audits.iter().map(|a| a.phi3_tate_order_matches).sum();
    let total_phi3_emb_matches = audits.iter().map(|a| a.phi3_emb_deg_matches).sum();
    let total_weak_neighbors = audits.iter().map(|a| a.phi3_weak_neighbors).sum();
    let total_velu_chain_steps = audits.iter().map(|a| a.phi3_velu_chain_steps).sum();
    let total_velu_pushforward_ok = audits.iter().map(|a| a.phi3_velu_pushforward_ok).sum();

    Panel3Report {
        curves: audits,
        total_curves,
        disc_mod8_eq5_count,
        phi2_zero_root_count,
        curves_with_phi3_roots,
        mod3_dichotomy_exact_count,
        total_phi3_neighbors_visited,
        total_phi3_tate_matches,
        total_phi3_emb_matches,
        total_weak_neighbors,
        total_velu_chain_steps,
        total_velu_pushforward_ok,
        leakage_rho_solves,
        leakage_rho_verified,
        r_phi3_roots_vs_rho: r_phi3,
        r_v3_disc_vs_rho: r_v3,
        r_j_norm_vs_rho: r_j,
        max_abs_r,
        mi_bc_phi2,
        mi_bc_phi3_has_root: mi_bc_phi3,
        mi_bc_v3_ge2: mi_bc_v3,
        mi_bc_j_half: mi_bc_j,
        max_mi_bc,
    }
}

// ============================================================================
// Panel 4: End-to-End Live Benchmarks (28 Core 12b..18b Cold Prime-Order Curves)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel4CurveBench {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub has_phi3_roots: bool,
    pub rho_verified: usize,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ms: f64,
    pub rho_peak_bytes: usize,
    pub walk_rho_verified: usize,
    pub walk_steps_taken: usize,
    pub walk_overhead_ops30: u64,
    pub walk_rho_mean_ops30: f64,
    pub pushed_rho_mean_ops30: f64,
    pub walk_rho_mean_wall_ms: f64,
    pub overhead_ratio: f64,
    pub weak_search_nodes: usize,
    pub weak_search_ops30: u64,
    pub weak_neighbors_found: usize,
}

#[derive(Clone, Debug)]
pub struct Panel4Report {
    pub curves: Vec<Panel4CurveBench>,
    pub total_curves: usize,
    pub total_solves_per_arm: usize,
    pub rho_verified: usize,
    pub walk_rho_verified: usize,
    pub weak_search_curves_found: usize,
    pub max_rho_peak_bytes: usize,
    pub ols_rho_ops30: OlsFit,
    pub ols_walk_rho_ops30: OlsFit,
    pub ols_pushed_rho_ops30: OlsFit,
    pub mean_overhead_ratio_all: f64,
    pub mean_overhead_ratio_walkable: f64,
    pub walk_slower_curves: usize,
}

pub fn run_panel4(
    core_corpus: &[ColdCurveInstance],
    targets_per_curve: usize,
    max_walk_steps: usize,
    seed_targets: u64,
    seed_walks: u64,
) -> Panel4Report {
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_w = SplitMix64::new(seed_walks);
    let mut benches = Vec::with_capacity(core_corpus.len());

    let mut xs_log2n = Vec::with_capacity(core_corpus.len());
    let mut ys_rho = Vec::with_capacity(core_corpus.len());
    let mut ys_walk = Vec::with_capacity(core_corpus.len());
    let mut ys_pushed = Vec::with_capacity(core_corpus.len());

    for inst in core_corpus {
        let p = inst.curve.p;
        // Generate `targets_per_curve` identical (k_sec, Q) targets for arms 1 and 2
        let mut targets = Vec::with_capacity(targets_per_curve);
        for _ in 0..targets_per_curve {
            let k_sec = 2 + rng_t.gen_range(inst.n - 3);
            let q_pt = inst.curve.mul(k_sec, inst.g);
            let wseed = rng_w.next_u64();
            targets.push((k_sec, q_pt, wseed));
        }

        // Arm 1: direct pollard_rho_w16_neg
        let mut rho_ver = 0usize;
        let mut rho_ops_sum = 0.0;
        let mut rho_ms_sum = 0.0;
        let mut rho_peak = 0usize;
        for &(_k, q_pt, wseed) in &targets {
            let r = pollard_rho_w16_neg(&inst.curve, inst.n, inst.g, q_pt, wseed);
            if r.verified {
                rho_ver += 1;
            }
            rho_ops_sum += r.ops30 as f64;
            rho_ms_sum += r.wall_ms;
            rho_peak = rho_peak.max(r.peak_bytes);
        }

        // Arm 2: phi3_volcano_walk_pushforward_rho
        // For each target: probe Phi_2(j, Y) and Phi_3(j, Y) via CZ, walk up to `max_walk_steps` Velu 3-isogenies
        // pushing (G, Q) forward, then run identical pollard_rho_w16_neg on (E_s, G_s, Q_s).
        let mut walk_ver = 0usize;
        let mut walk_ops_sum = 0.0;
        let mut pushed_ops_sum = 0.0;
        let mut walk_ms_sum = 0.0;
        let mut walk_steps_taken = 0usize;
        let mut sample_walk_overhead = 0u64;
        let mut has_phi3 = false;

        for (ti, &(_k, q_pt, wseed)) in targets.iter().enumerate() {
            let t0 = Instant::now();
            let mut wctr = CostCounter::default();
            // Probe Phi_2 and Phi_3 at origin
            let p2 = phi2_poly_fp(inst.j, p, &mut wctr);
            let _r2 = roots_fp(&p2, p, &mut wctr);
            let p3 = phi3_poly_fp(inst.j, p, &mut wctr);
            let r3 = roots_fp(&p3, p, &mut wctr);
            if !r3.is_empty() {
                has_phi3 = true;
            }

            let mut cur_c = inst.curve;
            let mut cur_g = inst.g;
            let mut cur_q = q_pt;
            let mut prev_j = u64::MAX;
            let mut steps = 0usize;

            if !r3.is_empty() {
                for _ in 0..max_walk_steps {
                    let cur_j = cur_c.j_invariant();
                    let psi3 = cur_c.psi3_poly();
                    let ker = roots_fp(&psi3, p, &mut wctr);
                    if ker.is_empty() {
                        break;
                    }
                    let mut chosen = None;
                    for (x0, _) in &ker {
                        let (cod, map) = cur_c.velu_3_isogeny(*x0, &mut wctr);
                        if !cod.discriminant_nonzero() {
                            continue;
                        }
                        let jn = cod.j_invariant();
                        if chosen.is_none() || jn != prev_j {
                            chosen = Some((cod, map, jn));
                            if jn != prev_j {
                                break;
                            }
                        }
                    }
                    let Some((next_c, map, jn)) = chosen else {
                        break;
                    };
                    debug_assert_eq!(phi3_eval_fp(cur_j, jn, p), 0);
                    let next_g = map.apply_c(cur_g, &mut wctr);
                    let next_q = map.apply_c(cur_q, &mut wctr);
                    prev_j = cur_j;
                    cur_c = next_c;
                    cur_g = next_g;
                    cur_q = next_q;
                    steps += 1;
                }
            }
            if ti == 0 {
                walk_steps_taken = steps;
                sample_walk_overhead = wctr.ops30();
            }
            let walk_ms = t0.elapsed().as_secs_f64() * 1000.0;
            let r = pollard_rho_w16_neg(&cur_c, inst.n, cur_g, cur_q, wseed);
            // Verify recovered scalar back on the ORIGINAL curve (E_0, G_0, Q_0)!
            if r.verified && inst.curve.mul(r.k_rec, inst.g) == q_pt {
                walk_ver += 1;
            }
            walk_ops_sum += (wctr.ops30() + r.ops30) as f64;
            pushed_ops_sum += r.ops30 as f64;
            walk_ms_sum += walk_ms + r.wall_ms;
        }

        // Arm 3: volcano_weak_neighbor_search (depth <= 12 across Phi_2 and Phi_3)
        let mut sctr = CostCounter::default();
        let p2s = phi2_poly_fp(inst.j, p, &mut sctr);
        let _ = roots_fp(&p2s, p, &mut sctr);
        let mut vis: HashMap<u64, (Curve, usize)> = HashMap::new();
        let mut sq = VecDeque::new();
        vis.insert(inst.j, (inst.curve, 0));
        sq.push_back((inst.j, inst.curve, 0usize));
        while let Some((ju, cu, du)) = sq.pop_front() {
            if du >= max_walk_steps || vis.len() >= 64 {
                continue;
            }
            let p3s = phi3_poly_fp(ju, p, &mut sctr);
            let r3s = roots_fp(&p3s, p, &mut sctr);
            if r3s.is_empty() {
                continue;
            }
            let psi3 = cu.psi3_poly();
            for (x0, _) in roots_fp(&psi3, p, &mut sctr) {
                let (cod, _) = cu.velu_3_isogeny(x0, &mut sctr);
                if !cod.discriminant_nonzero() {
                    continue;
                }
                let jv = cod.j_invariant();
                if !vis.contains_key(&jv) && vis.len() < 64 {
                    vis.insert(jv, (cod, du + 1));
                    sq.push_back((jv, cod, du + 1));
                }
            }
        }
        let mut weak_found = 0usize;
        for (&jv, &(cv, _)) in &vis {
            if jv == inst.j {
                continue;
            }
            let nv = cv.count_points_exact();
            let embv = embedding_degree(p, nv);
            if !is_prime_u64(nv) || nv == p || embv <= 20 {
                weak_found += 1;
            }
        }

        let rho_mean_ops30 = rho_ops_sum / targets_per_curve as f64;
        let walk_rho_mean_ops30 = walk_ops_sum / targets_per_curve as f64;
        let pushed_rho_mean_ops30 = pushed_ops_sum / targets_per_curve as f64;
        let overhead_ratio = walk_rho_mean_ops30 / rho_mean_ops30;

        xs_log2n.push((inst.n as f64).log2());
        ys_rho.push(rho_mean_ops30.log2());
        ys_walk.push(walk_rho_mean_ops30.log2());
        ys_pushed.push(pushed_rho_mean_ops30.log2());

        benches.push(Panel4CurveBench {
            idx: inst.idx,
            bits: inst.bits,
            p,
            n: inst.n,
            has_phi3_roots: has_phi3,
            rho_verified: rho_ver,
            rho_mean_ops30,
            rho_mean_wall_ms: rho_ms_sum / targets_per_curve as f64,
            rho_peak_bytes: rho_peak,
            walk_rho_verified: walk_ver,
            walk_steps_taken,
            walk_overhead_ops30: sample_walk_overhead,
            walk_rho_mean_ops30,
            pushed_rho_mean_ops30,
            walk_rho_mean_wall_ms: walk_ms_sum / targets_per_curve as f64,
            overhead_ratio,
            weak_search_nodes: vis.len(),
            weak_search_ops30: sctr.ops30(),
            weak_neighbors_found: weak_found,
        });
    }

    let total_curves = benches.len();
    let total_solves_per_arm = total_curves * targets_per_curve;
    let rho_verified = benches.iter().map(|b| b.rho_verified).sum();
    let walk_rho_verified = benches.iter().map(|b| b.walk_rho_verified).sum();
    let weak_search_curves_found = benches.iter().filter(|b| b.weak_neighbors_found > 0).count();
    let max_rho_peak_bytes = benches
        .iter()
        .map(|b| b.rho_peak_bytes)
        .max()
        .unwrap_or(0);
    let ols_rho_ops30 = ols_log2(&xs_log2n, &ys_rho);
    let ols_walk_rho_ops30 = ols_log2(&xs_log2n, &ys_walk);
    let ols_pushed_rho_ops30 = ols_log2(&xs_log2n, &ys_pushed);
    let mean_overhead_ratio_all =
        benches.iter().map(|b| b.overhead_ratio).sum::<f64>() / total_curves as f64;
    let walkable: Vec<&Panel4CurveBench> = benches.iter().filter(|b| b.has_phi3_roots).collect();
    let mean_overhead_ratio_walkable = if walkable.is_empty() {
        1.0
    } else {
        walkable.iter().map(|b| b.overhead_ratio).sum::<f64>() / walkable.len() as f64
    };
    let walk_slower_curves = benches.iter().filter(|b| b.overhead_ratio > 1.0).count();

    Panel4Report {
        curves: benches,
        total_curves,
        total_solves_per_arm,
        rho_verified,
        walk_rho_verified,
        weak_search_curves_found,
        max_rho_peak_bytes,
        ols_rho_ops30,
        ols_walk_rho_ops30,
        ols_pushed_rho_ops30,
        mean_overhead_ratio_all,
        mean_overhead_ratio_walkable,
        walk_slower_curves,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_phi2_phi3_symmetry_and_cm_zeros() {
        let p = 1_000_003u64;
        for &(x, y) in &[(1728i128, 1728), (0, 54000), (1728, 287496), (-3375, -3375), (-3375, 16581375), (8000, 8000)] {
            let xm = mod_from_i128(x, p);
            let ym = mod_from_i128(y, p);
            assert_eq!(phi2_eval_fp(xm, ym, p), 0);
            assert_eq!(phi2_eval_fp(ym, xm, p), 0);
        }
        for &(x, y) in &[(0i128, 0), (0, -12288000), (8000, 8000), (-32768, -32768), (54000, 54000)] {
            let xm = mod_from_i128(x, p);
            let ym = mod_from_i128(y, p);
            assert_eq!(phi3_eval_fp(xm, ym, p), 0);
            assert_eq!(phi3_eval_fp(ym, xm, p), 0);
        }
        // Phi_3(1728, 1728) != 0 mod 1000003
        assert_ne!(phi3_eval_fp(1728, 1728, p), 0);
        // General symmetry check
        for x in [7u64, 12345, 99991] {
            for y in [42u64, 54321, 77777] {
                assert_eq!(phi2_eval_fp(x, y, p), phi2_eval_fp(y, x, p));
                assert_eq!(phi3_eval_fp(x, y, p), phi3_eval_fp(y, x, p));
            }
        }
    }

    #[test]
    fn test_shanks_mestre_matches_legendre() {
        let p = 10_007u64;
        for b in 1..15u64 {
            let c = Curve::new(p, 3, b);
            if !c.discriminant_nonzero() {
                continue;
            }
            assert_eq!(c.count_points_legendre(), c.count_points_exact());
        }
    }

    #[test]
    fn test_fp2_roots_supersingular_small_prime() {
        let p = 107u64; // p == 11 mod 12 => #SS = 107/12 + 2 = 10
        let j1728 = Fp2::from_fp(1728 % p, p);
        let poly = phi2_poly_fp2(j1728, p);
        let rts = roots_fp2(&poly, p);
        let sum_m: usize = rts.iter().map(|&(_, m)| m).sum();
        assert_eq!(sum_m, 3);
        for &(r, _) in &rts {
            assert!(phi2_eval_fp2(j1728, r, p).is_zero());
        }
    }

    #[test]
    fn test_panel1_velu_and_volcanoes() {
        let rep = run_panel1(202612258611, 202612258612, 202612258613);
        assert_eq!(rep.velu_phi2_exact, 120);
        assert_eq!(rep.velu_phi3_exact, 120);
        assert_eq!(rep.volcanoes_all_ok, 21);
        assert_eq!(rep.total_valuation_exact, rep.total_volcano_vertices);
    }

    #[test]
    fn test_panel2_supersingular_smoke() {
        let rep = run_panel2(&[9, 10], 3, 202612258621, 202612258622);
        assert_eq!(rep.eichler_deuring_exact, 2);
        assert_eq!(rep.total_regular3_vertices, rep.total_vertices);
        assert_eq!(rep.total_floor_vertices, 0);
        assert_eq!(rep.total_claw_verified, 6);
    }
}
