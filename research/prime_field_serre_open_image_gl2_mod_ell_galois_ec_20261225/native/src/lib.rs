#![forbid(unsafe_code)]

use std::collections::HashMap;

// ============================================================================
// Deterministic PRNG (splitmix64-v1)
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        if bound == 1 {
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

// ============================================================================
// Exact u64 / u128 Prime-Field & Number-Theoretic Arithmetic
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
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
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
        if (exp & 1) == 1 {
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &q in &SMALL {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    'witness: for &a in &SMALL {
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
                continue 'witness;
            }
        }
        return false;
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) >> 1, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) >> 2, p));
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
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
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

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut c = 0u32;
    while n.is_multiple_of(2) {
        n >>= 1;
        c += 1;
    }
    if c > 0 {
        out.push((2, c));
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += 2;
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn is_smooth_u64(mut n: u64, bound: u64) -> bool {
    if n == 0 {
        return false;
    }
    let mut d = 2u64;
    while d <= bound && n > 1 {
        while n.is_multiple_of(d) {
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    n == 1
}

/// Exact multiplicative order of `a mod n` for `gcd(a, n) == 1` and prime `n`.
pub fn mult_order_mod_prime(a: u64, n: u64) -> u64 {
    let a = a % n;
    debug_assert!(a != 0 && is_prime_u64(n));
    let mut ord = n - 1;
    for (q, _) in factor_u64(n - 1) {
        while ord.is_multiple_of(q) && mod_pow(a, ord / q, n) == 1 {
            ord /= q;
        }
    }
    ord
}

/// Exact CRT over pairwise-coprime moduli.
pub fn crt_pair(r1: u64, m1: u64, r2: u64, m2: u64) -> (u64, u64) {
    let inv = mod_inv(m1 % m2, m2).expect("CRT moduli must be coprime");
    let diff = mod_sub(r2 % m2, r1 % m2, m2);
    let k = mod_mul(diff, inv, m2);
    let m = m1 * m2;
    let r = (r1 as u128 + (m1 as u128) * (k as u128)) % (m as u128);
    (r as u64, m)
}

pub fn crt_many(residues: &[(u64, u64)]) -> (u64, u64) {
    let mut acc_r = 0u64;
    let mut acc_m = 1u64;
    for &(r, m) in residues {
        let (nr, nm) = crt_pair(acc_r, acc_m, r % m, m);
        acc_r = nr;
        acc_m = nm;
    }
    (acc_r, acc_m)
}

pub fn random_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

// ============================================================================
// F_{p^2} = F_p[i] / (i^2 + 1) for p == 3 mod 4
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0 };

    pub fn from_fp(x: u64) -> Self {
        Self { c0: x, c1: 0 }
    }

    pub fn add(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: mod_add(self.c0, rhs.c0, p),
            c1: mod_add(self.c1, rhs.c1, p),
        }
    }

    pub fn sub(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: mod_sub(self.c0, rhs.c0, p),
            c1: mod_sub(self.c1, rhs.c1, p),
        }
    }

    pub fn neg(self, p: u64) -> Self {
        Self {
            c0: mod_neg(self.c0, p),
            c1: mod_neg(self.c1, p),
        }
    }

    pub fn mul(self, rhs: Self, p: u64) -> Self {
        let ac = mod_mul(self.c0, rhs.c0, p);
        let bd = mod_mul(self.c1, rhs.c1, p);
        let ad = mod_mul(self.c0, rhs.c1, p);
        let bc = mod_mul(self.c1, rhs.c0, p);
        Self {
            c0: mod_sub(ac, bd, p),
            c1: mod_add(ad, bc, p),
        }
    }

    pub fn sq(self, p: u64) -> Self {
        let a2 = mod_mul(self.c0, self.c0, p);
        let b2 = mod_mul(self.c1, self.c1, p);
        let ab = mod_mul(self.c0, self.c1, p);
        Self {
            c0: mod_sub(a2, b2, p),
            c1: mod_add(ab, ab, p),
        }
    }

    pub fn frob(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: mod_neg(self.c1, p),
        }
    }

    pub fn inv(self, p: u64) -> Option<Self> {
        let norm = mod_add(mod_mul(self.c0, self.c0, p), mod_mul(self.c1, self.c1, p), p);
        let ninv = mod_inv(norm, p)?;
        Some(Self {
            c0: mod_mul(self.c0, ninv, p),
            c1: mod_mul(mod_neg(self.c1, p), ninv, p),
        })
    }

    pub fn pow(mut self, mut exp: u128, p: u64) -> Self {
        let mut acc = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(self, p);
            }
            self = self.sq(p);
            exp >>= 1;
        }
        acc
    }
}

// ============================================================================
// Short Weierstrass Elliptic Curves over F_p and F_{p^2}
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

impl CurveFp {
    pub fn is_nonsingular(&self) -> bool {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Aff(x, y) => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Aff(x, y) => PointFp::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn double(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Aff(x, y) => {
                if y == 0 {
                    return PointFp::Inf;
                }
                let p = self.p;
                let num = mod_add(mod_mul(3, mod_mul(x, x, p), p), self.a, p);
                let den = mod_add(y, y, p);
                let lam = mod_mul(num, mod_inv(den, p).expect("nonzero 2y"), p);
                let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x, x, p), p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, p), p), y, p);
                PointFp::Aff(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p1);
                    }
                    return PointFp::Inf;
                }
                let p = self.p;
                let num = mod_sub(y2, y1, p);
                let den = mod_sub(x2, x1, p);
                let lam = mod_mul(num, mod_inv(den, p).expect("x1 != x2"), p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                PointFp::Aff(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut pt: PointFp, mut k: u64) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.double(pt);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut pt: PointFp, mut k: u64, ops: &mut u64) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
                *ops += 1;
            }
            k >>= 1;
            if k > 0 {
                pt = self.double(pt);
                *ops += 1;
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(y) = sqrt_mod_prime(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 0 {
                    y
                } else {
                    mod_neg(y, self.p)
                };
                return PointFp::Aff(x, y);
            }
        }
    }

    /// Exact point count via Legendre sum (fast for p <= 10,000) or exact Mestre/BSGS Hasse.
    pub fn exact_order(&self, rng: &mut SplitMix64) -> u64 {
        if self.p <= 10_000 {
            let mut count = 1u64;
            for x in 0..self.p {
                let leg = legendre_symbol(self.rhs(x), self.p);
                count = (count as i64 + 1 + leg as i64) as u64;
            }
            return count;
        }
        // Mestre BSGS using E and its quadratic twist E^d
        let p = self.p;
        let bound = (2.0 * (p as f64).sqrt()).floor() as i64;
        let lo = (p as i64 + 1 - bound).max(1) as u64;
        let hi = (p as i64 + 1 + bound) as u64;

        let mut d = 2u64;
        while legendre_symbol(d, p) != -1 {
            d += 1;
        }
        let d2 = mod_mul(d, d, p);
        let d3 = mod_mul(d2, d, p);
        let twist = CurveFp {
            p,
            a: mod_mul(self.a, d2, p),
            b: mod_mul(self.b, d3, p),
        };

        let mut mult_e = 1u64;
        let mut mult_t = 1u64;

        for iter in 0..64 {
            let use_twist = (iter & 1) == 1;
            let cur = if use_twist { &twist } else { self };
            let pt = cur.random_point(rng);
            if pt == PointFp::Inf {
                continue;
            }
            let ord = cur.point_order_hasse(pt, lo, hi);
            if use_twist {
                mult_t = lcm_u64_sat(mult_t, ord, hi + 1);
            } else {
                mult_e = lcm_u64_sat(mult_e, ord, hi + 1);
            }
            // Check how many candidate orders n in [lo, hi] satisfy mult_e | n and mult_t | (2p+2 - n)
            let mut found = 0u64;
            let mut found_cnt = 0u32;
            let first = lo.div_ceil(mult_e) * mult_e;
            let mut cand = first;
            while cand <= hi {
                let twist_n = 2 * p + 2 - cand;
                if twist_n.is_multiple_of(mult_t) {
                    found = cand;
                    found_cnt += 1;
                    if found_cnt > 1 {
                        break;
                    }
                }
                cand += mult_e;
            }
            if found_cnt == 1 {
                return found;
            }
        }
        // Fallback direct sum (never expected to trigger)
        let mut count = 1u64;
        for x in 0..p {
            let leg = legendre_symbol(self.rhs(x), p);
            count = (count as i64 + 1 + leg as i64) as u64;
        }
        count
    }

    fn point_order_hasse(&self, pt: PointFp, lo: u64, hi: u64) -> u64 {
        let span = hi - lo + 1;
        let m = ((span as f64).sqrt().ceil() as u64).max(1);
        let mut table: HashMap<PointFp, u64> = HashMap::with_capacity(m as usize + 2);
        let mut cur = PointFp::Inf;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = self.add(cur, pt);
        }
        let step = self.scalar_mul(pt, m);
        let mut giant = self.scalar_mul(pt, lo);
        let mut k_cand = 0u64;
        for i in 0..=m + 1 {
            let neg_g = self.neg(giant);
            if let Some(&j) = table.get(&neg_g) {
                let cand = lo + i * m + j;
                if cand > 0 && self.scalar_mul(pt, cand) == PointFp::Inf {
                    k_cand = cand;
                    break;
                }
            }
            giant = self.add(giant, step);
        }
        debug_assert!(k_cand > 0);
        // Reduce k_cand to exact order
        let mut ord = k_cand;
        for (q, _) in factor_u64(k_cand) {
            while ord.is_multiple_of(q) && self.scalar_mul(pt, ord / q) == PointFp::Inf {
                ord /= q;
            }
        }
        ord
    }

    pub fn is_on_curve_fp2(&self, pt: PointFp2) -> bool {
        match pt {
            PointFp2::Inf => true,
            PointFp2::Aff(x, y) => {
                let p = self.p;
                let y2 = y.sq(p);
                let x3 = x.sq(p).mul(x, p);
                let ax = Fp2::from_fp(self.a).mul(x, p);
                let rhs = x3.add(ax, p).add(Fp2::from_fp(self.b), p);
                y2 == rhs
            }
        }
    }

    pub fn frob_fp2(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Aff(x, y) => PointFp2::Aff(x.frob(self.p), y.frob(self.p)),
        }
    }

    pub fn neg_fp2(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Aff(x, y) => PointFp2::Aff(x, y.neg(self.p)),
        }
    }

    pub fn double_fp2(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Aff(x, y) => {
                if y == Fp2::ZERO {
                    return PointFp2::Inf;
                }
                let p = self.p;
                let num = Fp2::from_fp(3)
                    .mul(x.sq(p), p)
                    .add(Fp2::from_fp(self.a), p);
                let den = y.add(y, p);
                let lam = num.mul(den.inv(p).expect("nonzero 2y"), p);
                let x3 = lam.sq(p).sub(x.add(x, p), p);
                let y3 = lam.mul(x.sub(x3, p), p).sub(y, p);
                PointFp2::Aff(x3, y3)
            }
        }
    }

    pub fn add_fp2(&self, p1: PointFp2, p2: PointFp2) -> PointFp2 {
        match (p1, p2) {
            (PointFp2::Inf, q) | (q, PointFp2::Inf) => q,
            (PointFp2::Aff(x1, y1), PointFp2::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_fp2(p1);
                    }
                    return PointFp2::Inf;
                }
                let p = self.p;
                let lam = y2.sub(y1, p).mul(x2.sub(x1, p).inv(p).expect("x1 != x2"), p);
                let x3 = lam.sq(p).sub(x1, p).sub(x2, p);
                let y3 = lam.mul(x1.sub(x3, p), p).sub(y1, p);
                PointFp2::Aff(x3, y3)
            }
        }
    }

    pub fn scalar_mul_fp2(&self, mut pt: PointFp2, mut k: u64) -> PointFp2 {
        let mut acc = PointFp2::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_fp2(acc, pt);
            }
            pt = self.double_fp2(pt);
            k >>= 1;
        }
        acc
    }

    /// Exact reduced Tate pairing e_N(P, R) in F_{p^2}^* for P in G_1 subset E(F_p)[N]
    /// and R in G_2 subset E[N](F_{p^2}) with G_1 cap G_2 = {O}.
    pub fn reduced_tate_pairing_fp2(&self, pt_p: PointFp, pt_r: PointFp2, order_n: u64) -> Fp2 {
        let p = self.p;
        let (rx, ry) = match pt_r {
            PointFp2::Aff(x, y) => (x, y),
            PointFp2::Inf => return Fp2::ONE,
        };
        if pt_p == PointFp::Inf {
            return Fp2::ONE;
        }
        let mut t = pt_p;
        let mut f_num = Fp2::ONE;
        let mut f_den = Fp2::ONE;
        let bits = 64 - order_n.leading_zeros();
        for bit_idx in (0..bits - 1).rev() {
            // Double step: tangent at T and vertical at 2T
            f_num = f_num.sq(p);
            f_den = f_den.sq(p);
            if let PointFp::Aff(tx, ty) = t {
                if ty == 0 {
                    // Vertical tangent
                    let v = rx.sub(Fp2::from_fp(tx), p);
                    f_num = f_num.mul(v, p);
                    t = PointFp::Inf;
                } else {
                    let num = mod_add(mod_mul(3, mod_mul(tx, tx, p), p), self.a, p);
                    let den = mod_add(ty, ty, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("2ty != 0"), p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(tx, tx, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(tx, x3, p), p), ty, p);
                    // Line: (ry - ty) - lam * (rx - tx)
                    let line = ry
                        .sub(Fp2::from_fp(ty), p)
                        .sub(Fp2::from_fp(lam).mul(rx.sub(Fp2::from_fp(tx), p), p), p);
                    let vert = rx.sub(Fp2::from_fp(x3), p);
                    f_num = f_num.mul(line, p);
                    f_den = f_den.mul(vert, p);
                    t = PointFp::Aff(x3, y3);
                }
            }
            if ((order_n >> bit_idx) & 1) == 1 {
                // Add step: chord T + P
                match (t, pt_p) {
                    (PointFp::Inf, q) => {
                        t = q;
                    }
                    (PointFp::Aff(tx, ty), PointFp::Aff(px, py)) => {
                        if tx == px {
                            if ty == py {
                                let num = mod_add(mod_mul(3, mod_mul(tx, tx, p), p), self.a, p);
                                let den = mod_add(ty, ty, p);
                                let lam = mod_mul(num, mod_inv(den, p).expect("2ty != 0"), p);
                                let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(tx, tx, p), p);
                                let y3 = mod_sub(mod_mul(lam, mod_sub(tx, x3, p), p), ty, p);
                                let line = ry.sub(Fp2::from_fp(ty), p).sub(
                                    Fp2::from_fp(lam).mul(rx.sub(Fp2::from_fp(tx), p), p),
                                    p,
                                );
                                let vert = rx.sub(Fp2::from_fp(x3), p);
                                f_num = f_num.mul(line, p);
                                f_den = f_den.mul(vert, p);
                                t = PointFp::Aff(x3, y3);
                            } else {
                                // T + P = O: vertical line x - tx
                                let line = rx.sub(Fp2::from_fp(tx), p);
                                f_num = f_num.mul(line, p);
                                t = PointFp::Inf;
                            }
                        } else {
                            let lam = mod_mul(
                                mod_sub(py, ty, p),
                                mod_inv(mod_sub(px, tx, p), p).expect("px != tx"),
                                p,
                            );
                            let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), tx, p), px, p);
                            let y3 = mod_sub(mod_mul(lam, mod_sub(tx, x3, p), p), ty, p);
                            let line = ry.sub(Fp2::from_fp(ty), p).sub(
                                Fp2::from_fp(lam).mul(rx.sub(Fp2::from_fp(tx), p), p),
                                p,
                            );
                            let vert = rx.sub(Fp2::from_fp(x3), p);
                            f_num = f_num.mul(line, p);
                            f_den = f_den.mul(vert, p);
                            t = PointFp::Aff(x3, y3);
                        }
                    }
                    _ => {}
                }
            }
        }
        debug_assert_eq!(t, PointFp::Inf);
        let f = f_num.mul(f_den.inv(p).expect("nonzero miller denominator"), p);
        let final_exp: u128 = ((p as u128) * (p as u128) - 1) / (order_n as u128);
        f.pow(final_exp, p)
    }
}

fn lcm_u64_sat(a: u64, b: u64, cap: u64) -> u64 {
    let g = gcd_u64(a, b);
    let v = (a as u128) * ((b / g) as u128);
    if v > cap as u128 {
        cap
    } else {
        v as u64
    }
}

/// BSGS discrete logarithm in mu_N(F_{p^2}^*) for Panel 2 Tate pairing solve.
pub fn bsgs_fp2(g: Fp2, h: Fp2, order_n: u64, p: u64) -> Option<u64> {
    let m = ((order_n as f64).sqrt().ceil() as u64).max(1);
    let mut table: HashMap<Fp2, u64> = HashMap::with_capacity(m as usize + 2);
    let mut cur = Fp2::ONE;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = cur.mul(g, p);
    }
    let gm_inv = cur.inv(p)?;
    let mut gamma = h;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let k = i * m + j;
            if k < order_n {
                return Some(k);
            }
        }
        gamma = gamma.mul(gm_inv, p);
    }
    None
}

// ============================================================================
// Univariate Polynomials over F_p (for Division Polynomials & Schoof's Alg)
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub c: Vec<u64>, // ascending powers c[i] * x^i; trimmed (no trailing zeros)
}

impl PolyFp {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn constant(v: u64, p: u64) -> Self {
        let v = v % p;
        if v == 0 {
            Self::zero()
        } else {
            Self { c: vec![v] }
        }
    }

    pub fn x_poly() -> Self {
        Self { c: vec![0, 1] }
    }

    pub fn from_coeffs(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        let mut r = Self { c };
        r.trim();
        r
    }

    pub fn trim(&mut self) {
        while matches!(self.c.last(), Some(&0)) {
            self.c.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn deg(&self) -> isize {
        if self.c.is_empty() {
            -1
        } else {
            (self.c.len() - 1) as isize
        }
    }

    pub fn lead(&self) -> u64 {
        self.c.last().copied().unwrap_or(0)
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = mod_add(mod_mul(acc, x, p), coeff, p);
        }
        acc
    }

    pub fn make_monic(&self, p: u64, fmuls: &mut u64) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let linv = mod_inv(self.lead(), p).expect("nonzero lead");
        *fmuls += 1;
        let c = self
            .c
            .iter()
            .map(|&v| {
                *fmuls += 1;
                mod_mul(v, linv, p)
            })
            .collect();
        Self { c }
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut c = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = rhs.c.get(i).copied().unwrap_or(0);
            c.push(mod_add(a, b, p));
        }
        let mut r = Self { c };
        r.trim();
        r
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut c = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = rhs.c.get(i).copied().unwrap_or(0);
            c.push(mod_sub(a, b, p));
        }
        let mut r = Self { c };
        r.trim();
        r
    }

    pub fn neg(&self, p: u64) -> Self {
        Self {
            c: self.c.iter().map(|&v| mod_neg(v, p)).collect(),
        }
    }

    pub fn scale(&self, s: u64, p: u64, fmuls: &mut u64) -> Self {
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let c = self
            .c
            .iter()
            .map(|&v| {
                *fmuls += 1;
                mod_mul(v, s, p)
            })
            .collect();
        let mut r = Self { c };
        r.trim();
        r
    }

    pub fn mul(&self, rhs: &Self, p: u64, fmuls: &mut u64) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut c = vec![0u64; self.c.len() + rhs.c.len() - 1];
        for (i, &ai) in self.c.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in rhs.c.iter().enumerate() {
                if bj == 0 {
                    continue;
                }
                *fmuls += 1;
                c[i + j] = mod_add(c[i + j], mod_mul(ai, bj, p), p);
            }
        }
        let mut r = Self { c };
        r.trim();
        r
    }

    pub fn div_rem(&self, modulus: &Self, p: u64, fmuls: &mut u64) -> (Self, Self) {
        debug_assert!(!modulus.is_zero());
        if self.deg() < modulus.deg() {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.c.clone();
        let mdeg = modulus.c.len() - 1;
        let qlen = rem.len() - mdeg;
        let mut quot = vec![0u64; qlen];
        let minv = mod_inv(modulus.c[mdeg], p).expect("nonzero mod lead");
        for i in (0..qlen).rev() {
            let coeff = rem[i + mdeg];
            if coeff == 0 {
                continue;
            }
            *fmuls += 1;
            let q = mod_mul(coeff, minv, p);
            quot[i] = q;
            for j in 0..=mdeg {
                if modulus.c[j] != 0 {
                    *fmuls += 1;
                    let sub = mod_mul(q, modulus.c[j], p);
                    rem[i + j] = mod_sub(rem[i + j], sub, p);
                }
            }
        }
        let mut qp = Self { c: quot };
        qp.trim();
        let mut rp = Self { c: rem };
        rp.trim();
        (qp, rp)
    }

    pub fn rem(&self, modulus: &Self, p: u64, fmuls: &mut u64) -> Self {
        self.div_rem(modulus, p, fmuls).1
    }

    pub fn mul_mod(&self, rhs: &Self, modulus: &Self, p: u64, fmuls: &mut u64) -> Self {
        self.mul(rhs, p, fmuls).rem(modulus, p, fmuls)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64, fmuls: &mut u64) -> Self {
        let mut base = self.rem(modulus, p, fmuls);
        let mut acc = Self::constant(1, p);
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul_mod(&base, modulus, p, fmuls);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul_mod(&base, modulus, p, fmuls);
            }
        }
        acc
    }

    pub fn gcd(&self, rhs: &Self, p: u64, fmuls: &mut u64) -> Self {
        let mut a = self.clone();
        let mut b = rhs.clone();
        while !b.is_zero() {
            let r = a.rem(&b, p, fmuls);
            a = b;
            b = r;
        }
        a.make_monic(p, fmuls)
    }

    /// Extended GCD returning `(g, u)` with `g = gcd(self, modulus)` monic and `u * self == g (mod modulus)`.
    pub fn ext_gcd(&self, modulus: &Self, p: u64, fmuls: &mut u64) -> (Self, Self) {
        let mut r0 = modulus.clone();
        let mut r1 = self.rem(modulus, p, fmuls);
        let mut t0 = Self::zero();
        let mut t1 = Self::constant(1, p);
        while !r1.is_zero() {
            let (q, r2) = r0.div_rem(&r1, p, fmuls);
            let t2 = t0.sub(&q.mul(&t1, p, fmuls), p);
            r0 = r1;
            r1 = r2;
            t0 = t1;
            t1 = t2;
        }
        if r0.is_zero() {
            return (Self::zero(), Self::zero());
        }
        let linv = mod_inv(r0.lead(), p).expect("nonzero gcd lead");
        let g = r0.scale(linv, p, fmuls);
        let u = t0.scale(linv, p, fmuls).rem(modulus, p, fmuls);
        (g, u)
    }
}

/// Build reduced division polynomials `f_0 .. f_max_m` over `F_p[x]`, where:
/// `psi_m(x, y) = f_m(x)` for odd `m`, and `psi_m(x, y) = 2 y * f_m(x)` for even `m`.
pub fn build_division_polys(curve: &CurveFp, max_m: usize, fmuls: &mut u64) -> Vec<PolyFp> {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let e_poly = PolyFp::from_coeffs(vec![b, a, 0, 1], p);
    let four_e = e_poly.scale(4 % p, p, fmuls);
    let sixteen_e2 = four_e.mul(&four_e, p, fmuls);

    let mut f = vec![PolyFp::zero(); max_m.max(4) + 1];
    f[0] = PolyFp::zero();
    f[1] = PolyFp::constant(1, p);
    f[2] = PolyFp::constant(1, p);

    let a2 = mod_mul(a, a, p);
    let a3 = mod_mul(a2, a, p);
    let b2 = mod_mul(b, b, p);
    let ab = mod_mul(a, b, p);

    // f_3 = 3 x^4 + 6 a x^2 + 12 b x - a^2
    f[3] = PolyFp::from_coeffs(
        vec![
            mod_neg(a2, p),
            mod_mul(12 % p, b, p),
            mod_mul(6 % p, a, p),
            0,
            3 % p,
        ],
        p,
    );
    // f_4 = 2 x^6 + 10 a x^4 + 40 b x^3 - 10 a^2 x^2 - 8 a b x - 2 a^3 - 16 b^2
    f[4] = PolyFp::from_coeffs(
        vec![
            mod_neg(mod_add(mod_mul(2, a3, p), mod_mul(16 % p, b2, p), p), p),
            mod_neg(mod_mul(8 % p, ab, p), p),
            mod_neg(mod_mul(10 % p, a2, p), p),
            mod_mul(40 % p, b, p),
            mod_mul(10 % p, a, p),
            0,
            2 % p,
        ],
        p,
    );

    for m in 5..=max_m {
        if m % 2 == 1 {
            let k = m / 2;
            let fk2 = f[k].mul(&f[k], p, fmuls);
            let fk3 = fk2.mul(&f[k], p, fmuls);
            let fkp1_2 = f[k + 1].mul(&f[k + 1], p, fmuls);
            let fkp1_3 = fkp1_2.mul(&f[k + 1], p, fmuls);
            let t1 = f[k + 2].mul(&fk3, p, fmuls);
            let t2 = f[k - 1].mul(&fkp1_3, p, fmuls);
            if k % 2 == 1 {
                let rhs = sixteen_e2.mul(&t2, p, fmuls);
                f[m] = t1.sub(&rhs, p);
            } else {
                let lhs = sixteen_e2.mul(&t1, p, fmuls);
                f[m] = lhs.sub(&t2, p);
            }
        } else {
            let k = m / 2;
            let fkm1_2 = f[k - 1].mul(&f[k - 1], p, fmuls);
            let fkp1_2 = f[k + 1].mul(&f[k + 1], p, fmuls);
            let term1 = f[k + 2].mul(&fkm1_2, p, fmuls);
            let term2 = f[k - 2].mul(&fkp1_2, p, fmuls);
            let diff = term1.sub(&term2, p);
            f[m] = f[k].mul(&diff, p, fmuls);
        }
    }
    f
}

// ============================================================================
// Genuine Schoof's Algorithm & GL_2(F_ell) Frobenius Conjugacy-Class Analyzer
// ============================================================================

/// Point `(X(x), y * Y_c(x))` in the coordinate ring `(F_p[x]/(M(x)))[y]/(y^2 - E(x))`.
#[derive(Clone, Debug)]
struct RingPt {
    inf: bool,
    x: PolyFp,
    yc: PolyFp,
}

impl RingPt {
    fn inf() -> Self {
        Self {
            inf: true,
            x: PolyFp::zero(),
            yc: PolyFp::zero(),
        }
    }

    fn aff(x: PolyFp, yc: PolyFp) -> Self {
        Self { inf: false, x, yc }
    }

    fn reduce(&self, modulus: &PolyFp, p: u64, fmuls: &mut u64) -> Self {
        if self.inf {
            Self::inf()
        } else {
            Self::aff(self.x.rem(modulus, p, fmuls), self.yc.rem(modulus, p, fmuls))
        }
    }
}

enum RingOp {
    Ok(RingPt),
    Factor(PolyFp),
}

fn ring_double(
    pt: &RingPt,
    curve: &CurveFp,
    e_poly: &PolyFp,
    modulus: &PolyFp,
    fmuls: &mut u64,
) -> RingOp {
    if pt.inf {
        return RingOp::Ok(RingPt::inf());
    }
    let p = curve.p;
    let den = e_poly
        .mul_mod(&pt.yc, modulus, p, fmuls)
        .scale(2, p, fmuls);
    if den.is_zero() {
        return RingOp::Ok(RingPt::inf());
    }
    let (g, inv) = den.ext_gcd(modulus, p, fmuls);
    if g.deg() > 0 {
        return RingOp::Factor(g);
    }
    let x2 = pt.x.mul_mod(&pt.x, modulus, p, fmuls);
    let num = x2
        .scale(3, p, fmuls)
        .add(&PolyFp::constant(curve.a, p), p)
        .rem(modulus, p, fmuls);
    // lam = y * lam_c where lam_c = (3 x^2 + a) / (2 E(x) y_c)
    let lam_c = num.mul_mod(&inv, modulus, p, fmuls);
    // lam^2 = E(x) * lam_c^2
    let lam2 = e_poly.mul_mod(&lam_c.mul_mod(&lam_c, modulus, p, fmuls), modulus, p, fmuls);
    let x3 = lam2.sub(&pt.x, p).sub(&pt.x, p).rem(modulus, p, fmuls);
    let yc3 = lam_c
        .mul_mod(&pt.x.sub(&x3, p), modulus, p, fmuls)
        .sub(&pt.yc, p)
        .rem(modulus, p, fmuls);
    RingOp::Ok(RingPt::aff(x3, yc3))
}

fn ring_add(
    p1: &RingPt,
    p2: &RingPt,
    curve: &CurveFp,
    e_poly: &PolyFp,
    modulus: &PolyFp,
    fmuls: &mut u64,
) -> RingOp {
    if p1.inf {
        return RingOp::Ok(p2.clone());
    }
    if p2.inf {
        return RingOp::Ok(p1.clone());
    }
    let p = curve.p;
    let dx = p2.x.sub(&p1.x, p).rem(modulus, p, fmuls);
    if dx.is_zero() {
        let sy = p1.yc.add(&p2.yc, p).rem(modulus, p, fmuls);
        if sy.is_zero() {
            return RingOp::Ok(RingPt::inf());
        }
        let g = sy.gcd(modulus, p, fmuls);
        if g.deg() > 0 {
            return RingOp::Factor(g);
        }
        return ring_double(p1, curve, e_poly, modulus, fmuls);
    }
    let (g, inv) = dx.ext_gcd(modulus, p, fmuls);
    if g.deg() > 0 {
        return RingOp::Factor(g);
    }
    let dy = p2.yc.sub(&p1.yc, p).rem(modulus, p, fmuls);
    // lam = y * lam_c where lam_c = (yc2 - yc1) / (x2 - x1)
    let lam_c = dy.mul_mod(&inv, modulus, p, fmuls);
    let lam2 = e_poly.mul_mod(&lam_c.mul_mod(&lam_c, modulus, p, fmuls), modulus, p, fmuls);
    let x3 = lam2.sub(&p1.x, p).sub(&p2.x, p).rem(modulus, p, fmuls);
    let yc3 = lam_c
        .mul_mod(&p1.x.sub(&x3, p), modulus, p, fmuls)
        .sub(&p1.yc, p)
        .rem(modulus, p, fmuls);
    RingOp::Ok(RingPt::aff(x3, yc3))
}

fn ring_scalar_mul(
    base: &RingPt,
    k: u64,
    curve: &CurveFp,
    e_poly: &PolyFp,
    modulus: &PolyFp,
    fmuls: &mut u64,
) -> RingOp {
    let mut acc = RingPt::inf();
    let mut cur = base.clone();
    let mut e = k;
    while e > 0 {
        if (e & 1) == 1 {
            match ring_add(&acc, &cur, curve, e_poly, modulus, fmuls) {
                RingOp::Ok(nx) => acc = nx,
                RingOp::Factor(g) => return RingOp::Factor(g),
            }
        }
        e >>= 1;
        if e > 0 {
            match ring_double(&cur, curve, e_poly, modulus, fmuls) {
                RingOp::Ok(nx) => cur = nx,
                RingOp::Factor(g) => return RingOp::Factor(g),
            }
        }
    }
    RingOp::Ok(acc)
}

/// Compute exact Frobenius trace `t mod ell` directly via Schoof's algorithm in `F_p[x]/(psi_ell)`.
pub fn schoof_trace_mod_ell(
    curve: &CurveFp,
    ell: u64,
    div_polys: &[PolyFp],
    fmuls: &mut u64,
) -> u64 {
    let p = curve.p;
    let e_poly = PolyFp::from_coeffs(vec![curve.b, curve.a, 0, 1], p);
    if ell == 2 {
        let xp = PolyFp::x_poly().pow_mod(p, &e_poly, p, fmuls);
        let xpmx = xp.sub(&PolyFp::x_poly(), p).rem(&e_poly, p, fmuls);
        let g = e_poly.gcd(&xpmx, p, fmuls);
        return if g.deg() > 0 { 0 } else { 1 };
    }

    let mut modulus = div_polys[ell as usize].make_monic(p, fmuls);
    let p_l = p % ell;
    let xp_init = PolyFp::x_poly().pow_mod(p, &modulus, p, fmuls);
    let xpp_init = xp_init.pow_mod(p, &modulus, p, fmuls);
    let yp_init = e_poly.pow_mod((p - 1) >> 1, &modulus, p, fmuls);
    let ypp_init = yp_init.mul_mod(&yp_init.pow_mod(p, &modulus, p, fmuls), &modulus, p, fmuls);

    let mut base_p = RingPt::aff(PolyFp::x_poly().rem(&modulus, p, fmuls), PolyFp::constant(1, p));
    let mut pi_p = RingPt::aff(xp_init, yp_init);
    let mut pi2_p = RingPt::aff(xpp_init, ypp_init);

    loop {
        let pl_pt = match ring_scalar_mul(&base_p, p_l, curve, &e_poly, &modulus, fmuls) {
            RingOp::Ok(pt) => pt,
            RingOp::Factor(g) => {
                modulus = g;
                base_p = base_p.reduce(&modulus, p, fmuls);
                pi_p = pi_p.reduce(&modulus, p, fmuls);
                pi2_p = pi2_p.reduce(&modulus, p, fmuls);
                continue;
            }
        };

        // Check if pi^2(P) and [p_l]P share an x-coordinate on a factor of modulus
        let dx_s = pi2_p.x.sub(&pl_pt.x, p).rem(&modulus, p, fmuls);
        let g_eq = dx_s.gcd(&modulus, p, fmuls);
        if g_eq.deg() > 0 {
            let sub_m = g_eq;
            let sy = pi2_p.yc.add(&pl_pt.yc, p).rem(&sub_m, p, fmuls);
            let g_zero = sy.gcd(&sub_m, p, fmuls);
            if g_zero.deg() > 0 {
                // pi^2(P) + [p_l]P = O => t == 0 mod ell
                return 0;
            }
            // Otherwise pi^2(P) == [p_l]P on sub_m => pi(P) = +- [w]P where w^2 = p_l mod ell
            let mut w = 1u64;
            while w < ell && (w * w) % ell != p_l {
                w += 1;
            }
            if w < ell {
                modulus = sub_m.clone();
                base_p = base_p.reduce(&modulus, p, fmuls);
                pi_p = pi_p.reduce(&modulus, p, fmuls);
                if let RingOp::Ok(w_pt) =
                    ring_scalar_mul(&base_p, w, curve, &e_poly, &modulus, fmuls)
                {
                    let dy_pos = pi_p.yc.sub(&w_pt.yc, p).rem(&modulus, p, fmuls);
                    if dy_pos.gcd(&modulus, p, fmuls).deg() > 0 {
                        return (2 * w) % ell;
                    }
                    return (ell - ((2 * w) % ell)) % ell;
                }
            }
            // If no square root w exists, shrink away from sub_m? Impossible on valid E[ell].
            let (q_rem, _) = modulus.div_rem(&sub_m, p, fmuls);
            modulus = q_rem.make_monic(p, fmuls);
            base_p = base_p.reduce(&modulus, p, fmuls);
            pi_p = pi_p.reduce(&modulus, p, fmuls);
            pi2_p = pi2_p.reduce(&modulus, p, fmuls);
            continue;
        }

        let s_pt = match ring_add(&pi2_p, &pl_pt, curve, &e_poly, &modulus, fmuls) {
            RingOp::Ok(pt) => pt,
            RingOp::Factor(g) => {
                modulus = g;
                base_p = base_p.reduce(&modulus, p, fmuls);
                pi_p = pi_p.reduce(&modulus, p, fmuls);
                pi2_p = pi2_p.reduce(&modulus, p, fmuls);
                continue;
            }
        };

        if s_pt.inf {
            return 0;
        }

        // Incremental scan tau = 1 ..= (ell - 1)/2 comparing S against [tau]pi(P)
        let mut q_tau = pi_p.clone();
        let mut restarted = false;
        for tau in 1..=(ell / 2) {
            if tau > 1 {
                match ring_add(&q_tau, &pi_p, curve, &e_poly, &modulus, fmuls) {
                    RingOp::Ok(nx) => q_tau = nx,
                    RingOp::Factor(g) => {
                        modulus = g;
                        base_p = base_p.reduce(&modulus, p, fmuls);
                        pi_p = pi_p.reduce(&modulus, p, fmuls);
                        pi2_p = pi2_p.reduce(&modulus, p, fmuls);
                        restarted = true;
                        break;
                    }
                }
            }
            let dx = s_pt.x.sub(&q_tau.x, p).rem(&modulus, p, fmuls);
            let g_hit = dx.gcd(&modulus, p, fmuls);
            if g_hit.deg() > 0 {
                let dy_pos = s_pt.yc.sub(&q_tau.yc, p).rem(&g_hit, p, fmuls);
                if dy_pos.gcd(&g_hit, p, fmuls).deg() > 0 {
                    return tau;
                }
                return ell - tau;
            }
        }
        if !restarted {
            return 0;
        }
    }
}

/// Complete Schoof-CRT `#E(F_p)` reconstruction across `primes`.
pub fn schoof_crt_order(curve: &CurveFp, primes: &[u64]) -> (u64, i64, Vec<(u64, u64)>, u64) {
    let mut fmuls = 0u64;
    let max_ell = *primes.iter().max().unwrap_or(&2) as usize;
    let div_polys = build_division_polys(curve, max_ell, &mut fmuls);
    let mut residues = Vec::with_capacity(primes.len());
    for &ell in primes {
        let tl = schoof_trace_mod_ell(curve, ell, &div_polys, &mut fmuls);
        residues.push((tl, ell));
    }
    let (t_crt, m_crt) = crt_many(&residues);
    let t_signed = if t_crt > m_crt / 2 {
        t_crt as i64 - m_crt as i64
    } else {
        t_crt as i64
    };
    let order = (curve.p as i64 + 1 - t_signed) as u64;
    (order, t_signed, residues, fmuls)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Gl2ConjugacyClass {
    BorelOneEigenvalue,
    SplitCartan,
    NonSplitCartan,
    UnipotentRamified,
}

impl Gl2ConjugacyClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::BorelOneEigenvalue => "borel_1_eigenvalue",
            Self::SplitCartan => "split_cartan",
            Self::NonSplitCartan => "non_split_cartan",
            Self::UnipotentRamified => "unipotent_ramified",
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Gl2FrobAnalysis {
    pub ell: u64,
    pub tr_mod_ell: u64,
    pub det_mod_ell: u64,
    pub det_i_minus_m: u64,
    pub disc_mod_ell: u64,
    pub class: Gl2ConjugacyClass,
}

/// Exact `GL_2(F_ell)` Frobenius characteristic polynomial `X^2 - t*X + p mod ell` analyzer.
pub fn analyze_gl2_frobenius(p: u64, t_signed: i64, ell: u64) -> Gl2FrobAnalysis {
    let tr = (t_signed.rem_euclid(ell as i64)) as u64;
    let det = p % ell;
    // det(I - M) = (1 - tr + det) mod ell
    let det_i_minus_m = mod_add(mod_sub(1 % ell, tr, ell), det, ell);
    let disc = mod_sub(mod_mul(tr, tr, ell), mod_mul(4 % ell, det, ell), ell);

    let class = if det_i_minus_m == 0 {
        Gl2ConjugacyClass::BorelOneEigenvalue
    } else if ell == 2 {
        // det(I - M) == 1 mod 2 => X^2 + X + 1 irreducible over F_2
        Gl2ConjugacyClass::NonSplitCartan
    } else if disc == 0 {
        Gl2ConjugacyClass::UnipotentRamified
    } else if legendre_symbol(disc, ell) == 1 {
        Gl2ConjugacyClass::SplitCartan
    } else {
        Gl2ConjugacyClass::NonSplitCartan
    };

    Gl2FrobAnalysis {
        ell,
        tr_mod_ell: tr,
        det_mod_ell: det,
        det_i_minus_m,
        disc_mod_ell: disc,
        class,
    }
}

// ============================================================================
// Live EC Pohlig-Hellman (Panel 1B Borel Smooth-Order Control)
// ============================================================================

fn bsgs_ec_small(curve: &CurveFp, g: PointFp, h: PointFp, order: u64, ops: &mut u64) -> Option<u64> {
    let m = ((order as f64).sqrt().ceil() as u64).max(1);
    let mut table: HashMap<PointFp, u64> = HashMap::with_capacity(m as usize + 2);
    let mut cur = PointFp::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = curve.add(cur, g);
        *ops += 1;
    }
    let neg_step = curve.neg(cur);
    let mut gamma = h;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let k = i * m + j;
            if k < order {
                return Some(k);
            }
        }
        gamma = curve.add(gamma, neg_step);
        *ops += 1;
    }
    None
}

/// Exact prime-power EC Pohlig-Hellman + CRT solver. Returns `(k, ec_ops)`.
pub fn pohlig_hellman_ec(curve: &CurveFp, g: PointFp, q: PointFp, order: u64) -> Option<(u64, u64)> {
    let mut ops = 0u64;
    let factors = factor_u64(order);
    let mut crt_parts: Vec<(u64, u64)> = Vec::with_capacity(factors.len());

    for (ell, exp) in factors {
        let pe = ell.pow(exp);
        let g_sub = curve.scalar_mul_counted(g, order / ell, &mut ops);
        let mut x_acc = 0u64;
        let mut ell_pow = 1u64;
        for j in 0..exp {
            let q_shifted = if x_acc == 0 {
                q
            } else {
                let gx = curve.scalar_mul_counted(g, x_acc, &mut ops);
                ops += 1;
                curve.add(q, curve.neg(gx))
            };
            let h_j = curve.scalar_mul_counted(q_shifted, order / (ell_pow * ell), &mut ops);
            let d_j = bsgs_ec_small(curve, g_sub, h_j, ell, &mut ops)?;
            x_acc += d_j * ell_pow;
            ell_pow *= ell;
            let _ = j;
        }
        crt_parts.push((x_acc, pe));
    }

    let (k_rec, m_tot) = crt_many(&crt_parts);
    debug_assert_eq!(m_tot, order);
    Some((k_rec % order, ops))
}

// ============================================================================
// Cycle-Free W = 16 Negation Pollard Rho (Panel 4 E2E Cold Baseline)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub k: u64,
    pub ops: u64,
    pub restarts: u32,
    pub ram_bytes: usize,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: PointFp,
    a: u64,
    b: u64,
}

#[inline]
fn canonicalize_neg(curve: &CurveFp, st: &mut WalkState, order_n: u64) -> bool {
    if let PointFp::Aff(x, y) = st.pt {
        let neg_y = mod_neg(y, curve.p);
        if neg_y < y {
            st.pt = PointFp::Aff(x, neg_y);
            st.a = if st.a == 0 { 0 } else { order_n - st.a };
            st.b = if st.b == 0 { 0 } else { order_n - st.b };
            return true;
        }
    }
    false
}

/// Cycle-free W = 16 Teske negation Pollard rho with Brent cycle detection and O(1) RAM.
pub fn pollard_rho_negation_w16(
    curve: &CurveFp,
    g: PointFp,
    q: PointFp,
    order_n: u64,
    seed: u64,
) -> Option<RhoResult> {
    const W: usize = 16;
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;
    let ram_bytes = std::mem::size_of::<[(PointFp, u64, u64); W]>()
        + 2 * std::mem::size_of::<WalkState>();

    for attempt in 0..32u32 {
        let mut table = [(PointFp::Inf, 0u64, 0u64); W];
        for slot in &mut table {
            let ca = 1 + rng.gen_range(order_n - 1);
            let cb = 1 + rng.gen_range(order_n - 1);
            let pt = curve.add(curve.scalar_mul(g, ca), curve.scalar_mul(q, cb));
            *slot = (pt, ca, cb);
        }

        let step = |st: &mut WalkState, ops: &mut u64| {
            let idx = match st.pt {
                PointFp::Inf => 0usize,
                PointFp::Aff(x, _) => (x as usize) & (W - 1),
            };
            let (tp, ta, tb) = table[idx];
            st.pt = curve.add(st.pt, tp);
            st.a = mod_add(st.a, ta, order_n);
            st.b = mod_add(st.b, tb, order_n);
            *ops += 1;
            let flipped = canonicalize_neg(curve, st, order_n);
            // Memoryless 2-cycle escape: if negation flipped sign and landed back in the
            // same partition bucket `idx`, the next step would add `T[idx]` and bounce back.
            let next_idx = match st.pt {
                PointFp::Inf => 0usize,
                PointFp::Aff(nx, _) => (nx as usize) & (W - 1),
            };
            if flipped && next_idx == idx {
                st.pt = curve.double(st.pt);
                st.a = mod_add(st.a, st.a, order_n);
                st.b = mod_add(st.b, st.b, order_n);
                *ops += 1;
                let _ = canonicalize_neg(curve, st, order_n);
            }
        };

        let a0 = 1 + rng.gen_range(order_n - 1);
        let b0 = 1 + rng.gen_range(order_n - 1);
        let mut tort = WalkState {
            pt: curve.add(curve.scalar_mul(g, a0), curve.scalar_mul(q, b0)),
            a: a0,
            b: b0,
        };
        canonicalize_neg(curve, &mut tort, order_n);
        let mut hare = tort;
        step(&mut hare, &mut total_ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 40 * ((order_n as f64).sqrt() as u64 + 64);
        let mut steps_this = 0u64;

        while tort.pt != hare.pt && steps_this < max_steps {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            step(&mut hare, &mut total_ops);
            lam += 1;
            steps_this += 1;
        }

        if tort.pt == hare.pt {
            let db = mod_sub(tort.b, hare.b, order_n);
            if db != 0 {
                let da = mod_sub(hare.a, tort.a, order_n);
                if let Some(inv_db) = mod_inv(db, order_n) {
                    let cand = mod_mul(da, inv_db, order_n);
                    if curve.scalar_mul(g, cand) == q {
                        return Some(RhoResult {
                            k: cand,
                            ops: total_ops,
                            restarts: attempt,
                            ram_bytes,
                        });
                    }
                    let cand_neg = mod_neg(cand, order_n);
                    if curve.scalar_mul(g, cand_neg) == q {
                        return Some(RhoResult {
                            k: cand_neg,
                            ops: total_ops,
                            restarts: attempt,
                            ram_bytes,
                        });
                    }
                }
            }
        }
    }
    None
}

// ============================================================================
// Statistical Helpers: OLS Slope, AUC, Bias-Corrected MI, Two-Sided Z
// ============================================================================

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return 0.0;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den.abs() < 1e-18 {
        0.0
    } else {
        num / den
    }
}

/// Binary feature (`0` or `1`) vs binary label (`k mod 2`) AUC, Miller-Madow `MI_bc` (bits), and `|Z|`.
pub fn binary_leakage_stats(counts: [[u64; 2]; 2]) -> (f64, f64, f64) {
    let n00 = counts[0][0] as f64;
    let n01 = counts[0][1] as f64;
    let n10 = counts[1][0] as f64;
    let n11 = counts[1][1] as f64;
    let n = n00 + n01 + n10 + n11;
    if n == 0.0 {
        return (0.5, 0.0, 0.0);
    }
    // AUC of score in {0, 1} predicting label=1:
    // P(score_pos > score_neg) + 0.5 * P(score_pos == score_neg)
    let neg_tot = n00 + n10;
    let pos_tot = n01 + n11;
    let auc = if neg_tot > 0.0 && pos_tot > 0.0 {
        (n11 * n00 + 0.5 * (n11 * n10 + n01 * n00)) / (pos_tot * neg_tot)
    } else {
        0.5
    };

    // Mutual information in bits + Miller-Madow bias correction (df = 1)
    let mut mi_raw = 0.0;
    let r = [n00 + n01, n10 + n11];
    let c = [neg_tot, pos_tot];
    for (i, &ri) in r.iter().enumerate() {
        for (j, &cj) in c.iter().enumerate() {
            let nij = counts[i][j] as f64;
            if nij > 0.0 && ri > 0.0 && cj > 0.0 {
                mi_raw += (nij / n) * ((nij * n) / (ri * cj)).log2();
            }
        }
    }
    let mm_bias = 1.0 / (2.0 * n * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm_bias).max(0.0);

    // Two-proportion Z-score
    let p_pool = pos_tot / n;
    let z = if r[0] > 0.0 && r[1] > 0.0 && p_pool > 0.0 && p_pool < 1.0 {
        let p0 = n01 / r[0];
        let p1 = n11 / r[1];
        let se = (p_pool * (1.0 - p_pool) * (1.0 / r[0] + 1.0 / r[1])).sqrt();
        if se > 0.0 {
            (p1 - p0).abs() / se
        } else {
            0.0
        }
    } else {
        0.0
    };
    (auc, mi_bc, z)
}

/// Discrete `K x 2` contingency table Miller-Madow bias-corrected MI in bits.
pub fn discrete_mi_bc(counts: &[[u64; 2]]) -> f64 {
    let mut n = 0.0;
    let mut c0 = 0.0;
    let mut c1 = 0.0;
    let mut active_rows = 0usize;
    for row in counts {
        let s = (row[0] + row[1]) as f64;
        if s > 0.0 {
            active_rows += 1;
        }
        c0 += row[0] as f64;
        c1 += row[1] as f64;
        n += s;
    }
    if n == 0.0 || c0 == 0.0 || c1 == 0.0 || active_rows <= 1 {
        return 0.0;
    }
    let mut mi_raw = 0.0;
    let cols = [c0, c1];
    for row in counts {
        let ri = (row[0] + row[1]) as f64;
        if ri == 0.0 {
            continue;
        }
        for (j, &cj) in cols.iter().enumerate() {
            let nij = row[j] as f64;
            if nij > 0.0 {
                mi_raw += (nij / n) * ((nij * n) / (ri * cj)).log2();
            }
        }
    }
    let df = (active_rows - 1) as f64;
    let mm_bias = df / (2.0 * n * std::f64::consts::LN_2);
    (mi_raw - mm_bias).max(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_schoof_crt_matches_exact_count() {
        let mut rng = SplitMix64::new(42);
        let primes = [2, 3, 5, 7, 11, 13, 17];
        for bits in [12u32, 14, 16, 18] {
            let p = random_prime_bits(&mut rng, bits);
            let curve = loop {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                let c = CurveFp { p, a, b };
                if c.is_nonsingular() {
                    break c;
                }
            };
            let exact = curve.exact_order(&mut rng);
            let (schoof_ord, t_signed, residues, fmuls) = schoof_crt_order(&curve, &primes);
            assert_eq!(schoof_ord, exact, "Schoof-CRT mismatch at p={p}");
            assert_eq!(exact as i64, p as i64 + 1 - t_signed);
            assert!(fmuls > 0);
            for (tl, ell) in residues {
                let gl2 = analyze_gl2_frobenius(p, t_signed, ell);
                assert_eq!(gl2.tr_mod_ell, tl);
                assert_eq!(gl2.det_i_minus_m, exact % ell);
            }
        }
    }

    #[test]
    fn test_division_polys_vanish_on_torsion() {
        // E: y^2 = x^3 + x over F_107 (p == 3 mod 4, #E = 108 = 4 * 27)
        let curve = CurveFp { p: 107, a: 1, b: 0 };
        let mut fmuls = 0u64;
        let f = build_division_polys(&curve, 9, &mut fmuls);
        // Find a 3-torsion point
        let mut rng = SplitMix64::new(7);
        let g3 = loop {
            let pt = curve.random_point(&mut rng);
            let q = curve.scalar_mul(pt, 36);
            if q != PointFp::Inf {
                assert_eq!(curve.scalar_mul(q, 3), PointFp::Inf);
                break q;
            }
        };
        if let PointFp::Aff(x3, _) = g3 {
            assert_eq!(f[3].eval(x3, curve.p), 0);
            assert_ne!(f[5].eval(x3, curve.p), 0);
        }
    }

    #[test]
    fn test_pohlig_hellman_exact() {
        let mut rng = SplitMix64::new(1234);
        // Find a 19-smooth curve at 14b
        let (curve, order, g) = loop {
            let p = random_prime_bits(&mut rng, 14);
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let c = CurveFp { p, a, b };
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.exact_order(&mut rng);
            if is_smooth_u64(ord, 19) {
                let pt = c.random_point(&mut rng);
                let mut exact_gen = true;
                for (q, _) in factor_u64(ord) {
                    if c.scalar_mul(pt, ord / q) == PointFp::Inf {
                        exact_gen = false;
                        break;
                    }
                }
                if exact_gen {
                    break (c, ord, pt);
                }
            }
        };
        for _ in 0..10 {
            let k = 1 + rng.gen_range(order - 1);
            let q = curve.scalar_mul(g, k);
            let (k_rec, ops) = pohlig_hellman_ec(&curve, g, q, order).expect("PH solve");
            assert_eq!(k_rec, k);
            assert_eq!(curve.scalar_mul(g, k_rec), q);
            assert!(ops > 0);
        }
    }

    #[test]
    fn test_k2_eigenspace_and_tate_pairing() {
        // p = 4 * 257 - 1 = 1027? No, 1027 = 13*79; try N = 263 -> p = 4*263 - 1 = 1051 (prime, 3 mod 4)
        let n = 263u64;
        let p = 4 * n - 1;
        assert!(is_prime_u64(p) && p % 4 == 3);
        let curve = CurveFp { p, a: 1, b: 0 };
        let mut rng = SplitMix64::new(99);
        let g = loop {
            let pt = curve.random_point(&mut rng);
            let cand = curve.scalar_mul(pt, 4);
            if cand != PointFp::Inf {
                assert_eq!(curve.scalar_mul(cand, n), PointFp::Inf);
                break cand;
            }
        };
        let (gx, gy) = match g {
            PointFp::Aff(x, y) => (x, y),
            PointFp::Inf => unreachable!(),
        };
        let h = PointFp2::Aff(Fp2::from_fp(mod_neg(gx, p)), Fp2 { c0: 0, c1: gy });
        assert!(curve.is_on_curve_fp2(h));
        assert_eq!(curve.frob_fp2(h), curve.neg_fp2(h));
        assert_eq!(curve.frob_fp2(h), curve.scalar_mul_fp2(h, p));

        let gt = curve.reduced_tate_pairing_fp2(g, h, n);
        assert_ne!(gt, Fp2::ONE);
        assert_eq!(gt.pow(n as u128, p), Fp2::ONE);

        let k = 173u64;
        let q = curve.scalar_mul(g, k);
        let ht = curve.reduced_tate_pairing_fp2(q, h, n);
        assert_eq!(ht, gt.pow(k as u128, p));
        let k_rec = bsgs_fp2(gt, ht, n, p).expect("Tate BSGS solve");
        assert_eq!(k_rec, k);
    }

    #[test]
    fn test_pollard_rho_negation_w16() {
        let mut rng = SplitMix64::new(2026);
        let (curve, n, g) = loop {
            let p = random_prime_bits(&mut rng, 13);
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let c = CurveFp { p, a, b };
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.exact_order(&mut rng);
            if ord > 19 && ord != p && is_prime_u64(ord) {
                let pt = c.random_point(&mut rng);
                if pt != PointFp::Inf {
                    break (c, ord, pt);
                }
            }
        };
        let k = 1 + rng.gen_range(n - 1);
        let q = curve.scalar_mul(g, k);
        let res = pollard_rho_negation_w16(&curve, g, q, n, 777).expect("rho solve");
        assert_eq!(res.k, k);
        assert_eq!(curve.scalar_mul(g, res.k), q);
        assert!(res.ram_bytes < 1024);
    }

    #[test]
    fn test_gl2_classification_and_ell3_zero_split() {
        // Every non-Borel matrix in GL_2(F_3) has zero split-Cartan possibility
        for p in [5u64, 7, 11, 13, 17, 19] {
            for t in -3i64..=3 {
                let gl2 = analyze_gl2_frobenius(p, t, 3);
                if gl2.det_i_minus_m != 0 {
                    assert_ne!(
                        gl2.class,
                        Gl2ConjugacyClass::SplitCartan,
                        "F_3^* \\ {{1}} has only one element"
                    );
                }
            }
        }
        // Check Borel <-> ell | (p + 1 - t)
        let g_borel = analyze_gl2_frobenius(101, 2, 5); // 101 + 1 - 2 = 100 == 0 mod 5
        assert_eq!(g_borel.class, Gl2ConjugacyClass::BorelOneEigenvalue);
        assert_eq!(g_borel.det_i_minus_m, 0);
        // Check Split Cartan mod 5: eigenvalues {2, 3} => tr = 0, det = 1 => det(I-M) = 2 != 0, disc = -4 == 1 (QR)
        let g_split = analyze_gl2_frobenius(101, 0, 5);
        assert_eq!(g_split.class, Gl2ConjugacyClass::SplitCartan);
        // Check Non-Split Cartan mod 5: tr = 0, det = 2 => det(I-M) = 3 != 0, disc = -8 == 2 (QNR)
        let g_nonsplit = analyze_gl2_frobenius(107, 0, 5);
        assert_eq!(g_nonsplit.class, Gl2ConjugacyClass::NonSplitCartan);
        // Check Unipotent/Ramified mod 5: (X - 2)^2 = X^2 - 4X + 4 => tr = 4, det = 4 => det(I-M) = 1 != 0, disc = 0
        let g_unip = analyze_gl2_frobenius(109, 4, 5);
        assert_eq!(g_unip.class, Gl2ConjugacyClass::UnipotentRamified);
    }

    #[test]
    fn test_leakage_stats_calibration() {
        let (auc_perf, mi_perf, z_perf) = binary_leakage_stats([[500, 0], [0, 500]]);
        assert!((auc_perf - 1.0).abs() < 1e-9);
        assert!(mi_perf > 0.99);
        assert!(z_perf > 30.0);

        let (auc_null, mi_null, z_null) = binary_leakage_stats([[250, 250], [250, 250]]);
        assert!((auc_null - 0.5).abs() < 1e-9);
        assert_eq!(mi_null, 0.0);
        assert_eq!(z_null, 0.0);
    }
}
