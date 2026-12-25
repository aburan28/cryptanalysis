#![forbid(unsafe_code)]

use std::collections::HashMap;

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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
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

// ---------------------------------------------------------------------------
// u64 / u128 modular arithmetic (strictly overflow-free)
// ---------------------------------------------------------------------------

#[inline]
pub fn add_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn sub_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod_u64(res, base, m);
        }
        base = mul_mod_u64(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod_u64(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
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

#[inline]
pub fn add_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let a = a % m;
    let b = b % m;
    if a >= m - b {
        a - (m - b)
    } else {
        a + b
    }
}

#[inline]
pub fn sub_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn neg_mod_u128(a: u128, m: u128) -> u128 {
    let a = a % m;
    if a == 0 {
        0
    } else {
        m - a
    }
}

/// Strictly overflow-free multiplication modulo any `m <= 2^127`.
#[inline]
pub fn mul_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let a = a % m;
    let b = b % m;
    if let Some(p) = a.checked_mul(b) {
        return p % m;
    }
    let mut res = 0u128;
    let mut x = a;
    let mut y = b;
    while y > 0 {
        if y & 1 == 1 {
            res = add_mod_u128(res, x, m);
        }
        x = add_mod_u128(x, x, m);
        y >>= 1;
    }
    res
}

pub fn pow_mod_u128(mut base: u128, mut exp: u128, m: u128) -> u128 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u128;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod_u128(res, base, m);
        }
        base = mul_mod_u128(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod_u128(a: u128, m: u128) -> Option<u128> {
    if m <= 1 {
        return None;
    }
    // Extended Euclidean algorithm using unsigned arithmetic + sign flags to avoid i128 overflow.
    let mut old_r = m;
    let mut r = a % m;
    let mut old_s: u128 = 0;
    let mut old_s_neg = false;
    let mut s: u128 = 1;
    let mut s_neg = false;

    while r != 0 {
        let q = old_r / r;
        let next_r = old_r - q * r;
        old_r = r;
        r = next_r;

        // next_s = old_s - q * s
        let qs = q.checked_mul(s).unwrap_or_else(|| mul_mod_u128(q, s, m));
        let (next_s, next_s_neg) = signed_sub_u128(old_s, old_s_neg, qs, s_neg);
        old_s = s;
        old_s_neg = s_neg;
        s = next_s;
        s_neg = next_s_neg;
    }
    if old_r != 1 {
        return None;
    }
    let ans = if old_s_neg {
        let rem = old_s % m;
        if rem == 0 {
            0
        } else {
            m - rem
        }
    } else {
        old_s % m
    };
    debug_assert_eq!(mul_mod_u128(a, ans, m), 1);
    Some(ans)
}

fn signed_sub_u128(a: u128, a_neg: bool, b: u128, b_neg: bool) -> (u128, bool) {
    // compute (a_sign * a) - (b_sign * b) = (a_sign * a) + ((-b_sign) * b)
    let nb_neg = !b_neg;
    if a_neg == nb_neg {
        (a + b, a_neg)
    } else if a >= b {
        (a - b, a_neg)
    } else {
        (b - a, nb_neg)
    }
}

pub fn pow_u128(base: u128, exp: u32) -> u128 {
    let mut r = 1u128;
    for _ in 0..exp {
        r = r.checked_mul(base).expect("u128 power overflow");
    }
    r
}

pub fn vp_i128(mut n: i128, p: u64) -> Option<u32> {
    if n == 0 {
        return None;
    }
    if n < 0 {
        n = -n;
    }
    let pi = p as i128;
    let mut v = 0u32;
    while n % pi == 0 {
        n /= pi;
        v += 1;
    }
    Some(v)
}

pub fn is_prime_u64(n: u64) -> bool {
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    // Deterministic bases for all u64.
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &BASES {
        let a = a % n;
        if a == 0 {
            continue;
        }
        let mut x = pow_mod_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod_u64(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn legendre_u64(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod_u64(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime `p`.
pub fn sqrt_mod_u64(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_u64(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_u64(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_u64(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_u64(z, q, p);
    let mut t = pow_mod_u64(n, q, p);
    let mut r = pow_mod_u64(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod_u64(t, t, p);
        while tt != 1 {
            tt = mul_mod_u64(tt, tt, p);
            i += 1;
        }
        let b = pow_mod_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod_u64(b, b, p);
        t = mul_mod_u64(t, c, p);
        r = mul_mod_u64(r, b, p);
    }
    Some(r)
}

pub fn small_primes_up_to(bound: u64) -> Vec<u64> {
    let mut res = Vec::new();
    for x in 2..=bound {
        if is_prime_u64(x) {
            res.push(x);
        }
    }
    res
}

pub fn first_n_primes(n: usize) -> Vec<u64> {
    let mut res = Vec::with_capacity(n);
    let mut x = 2u64;
    while res.len() < n {
        if is_prime_u64(x) {
            res.push(x);
        }
        x += 1;
    }
    res
}

// ---------------------------------------------------------------------------
// Smooth short-Weierstrass Elliptic Curve over F_p: y^2 = x^3 + a*x + b
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        let a3 = mul_mod_u64(mul_mod_u64(a, a, p), a, p);
        let b2 = mul_mod_u64(b, b, p);
        let disc = add_mod_u64(mul_mod_u64(4, a3, p), mul_mod_u64(27, b2, p), p);
        if disc == 0 {
            return None;
        }
        Some(Self { p, a, b })
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mul_mod_u64(mul_mod_u64(self.a, self.a, p), self.a, p);
        let b2 = mul_mod_u64(self.b, self.b, p);
        let num = mul_mod_u64(1728 % p, mul_mod_u64(4, a3, p), p);
        let den = add_mod_u64(mul_mod_u64(4, a3, p), mul_mod_u64(27, b2, p), p);
        mul_mod_u64(num, inv_mod_u64(den, p).unwrap(), p)
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Aff(x, y) => PointFp::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        let p = self.p;
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod_u64(y1, y2, p) == 0 {
                        return PointFp::Inf;
                    }
                    let num = add_mod_u64(mul_mod_u64(3, mul_mod_u64(x1, x1, p), p), self.a, p);
                    let den = mul_mod_u64(2, y1, p);
                    let lam = mul_mod_u64(num, inv_mod_u64(den, p).unwrap(), p);
                    let x3 = sub_mod_u64(mul_mod_u64(lam, lam, p), mul_mod_u64(2, x1, p), p);
                    let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
                    PointFp::Aff(x3, y3)
                } else {
                    let num = sub_mod_u64(y2, y1, p);
                    let den = sub_mod_u64(x2, x1, p);
                    let lam = mul_mod_u64(num, inv_mod_u64(den, p).unwrap(), p);
                    let x3 = sub_mod_u64(
                        sub_mod_u64(mul_mod_u64(lam, lam, p), x1, p),
                        x2,
                        p,
                    );
                    let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
                    PointFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: PointFp) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        let p = self.p;
        loop {
            let x = rng.gen_range(p);
            let x2 = mul_mod_u64(x, x, p);
            let rhs = add_mod_u64(
                add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = sqrt_mod_u64(rhs, p) {
                let y = if y != 0 && (rng.next_u64() & 1) == 1 {
                    p - y
                } else {
                    y
                };
                return PointFp::Aff(x, y);
            }
        }
    }

    /// Exact point count `#E(F_p)` via direct enumeration for small `p <= 4096`
    /// and Shanks-Mestre BSGS for larger `p`.
    pub fn order(&self) -> u64 {
        let p = self.p;
        if p <= 4096 {
            let mut cnt = 1u64;
            for x in 0..p {
                let x2 = mul_mod_u64(x, x, p);
                let rhs = add_mod_u64(
                    add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(self.a, x, p), p),
                    self.b,
                    p,
                );
                let leg = legendre_u64(rhs, p);
                cnt += (1 + leg) as u64;
            }
            return cnt;
        }

        // Shanks-Mestre BSGS across curve + quadratic twist to pin order uniquely.
        let mut rng = SplitMix64::new(p ^ (self.a.wrapping_mul(0x9E37_79B9)) ^ self.b);
        let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;

        // Maintain exact candidate list by finding multiples of point orders in [lo, hi].
        let mut candidates: Option<Vec<u64>> = None;
        for _ in 0..24 {
            let pt = self.random_point(&mut rng);
            let ord_cands = bsgs_multiples(self, pt, lo, hi);
            candidates = match candidates {
                None => Some(ord_cands),
                Some(prev) => {
                    let set: std::collections::HashSet<u64> = ord_cands.into_iter().collect();
                    Some(prev.into_iter().filter(|x| set.contains(x)).collect())
                }
            };
            if let Some(ref c) = candidates {
                if c.len() == 1 {
                    return c[0];
                }
            }
        }
        // Fallback: intersect using quadratic twist orders `2(p+1) - #E`.
        let mut d = 2u64;
        while legendre_u64(d, p) != -1 {
            d += 1;
        }
        let d2 = mul_mod_u64(d, d, p);
        let d3 = mul_mod_u64(d2, d, p);
        let twist = CurveFp::new(p, mul_mod_u64(self.a, d2, p), mul_mod_u64(self.b, d3, p)).unwrap();
        for _ in 0..24 {
            let pt = twist.random_point(&mut rng);
            let tw_cands = bsgs_multiples(&twist, pt, lo, hi);
            let mapped: std::collections::HashSet<u64> =
                tw_cands.into_iter().map(|t| 2 * (p + 1) - t).collect();
            if let Some(prev) = candidates.take() {
                let next: Vec<u64> = prev.into_iter().filter(|x| mapped.contains(x)).collect();
                if next.len() == 1 {
                    return next[0];
                }
                candidates = Some(next);
            }
        }
        candidates.unwrap()[0]
    }
}

fn bsgs_multiples(curve: &CurveFp, pt: PointFp, lo: u64, hi: u64) -> Vec<u64> {
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(1);
    let mut table: HashMap<PointFp, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
    let neg_pt = curve.neg(pt);
    let mut cur = PointFp::Inf;
    for j in 0..m {
        table.entry(cur).or_default().push(j);
        cur = curve.add(cur, neg_pt); // stores [-j]P -> j
    }
    let giant = curve.neg(cur); // +[m]P
    let mut gamma = curve.mul(lo, pt);
    let mut res = Vec::new();
    let steps = span / m + 2;
    for i in 0..=steps {
        if let Some(js) = table.get(&gamma) {
            for &j in js {
                let cand = lo + i * m + j;
                if cand >= lo && cand <= hi && curve.mul(cand, pt) == PointFp::Inf {
                    res.push(cand);
                }
            }
        }
        gamma = curve.add(gamma, giant);
    }
    res.sort_unstable();
    res.dedup();
    res
}

// ---------------------------------------------------------------------------
// Complete Renes-Costello-Batina (RCB) projective arithmetic over Z/M Z
// for short Weierstrass curve Y^2 = X^3 + a X + b (mod M), M = p^k, p >= 5
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProjPt {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

#[derive(Clone, Copy, Debug)]
pub struct CurveZpk {
    pub p: u64,
    pub m: u128,
    pub a: u128,
    pub b: u128,
    pub b3: u128,
}

impl CurveZpk {
    pub fn new(p: u64, m: u128, a: u128, b: u128) -> Self {
        let a = a % m;
        let b = b % m;
        let b3 = mul_mod_u128(3, b, m);
        Self { p, m, a, b, b3 }
    }

    pub fn inf() -> ProjPt {
        ProjPt { x: 0, y: 1, z: 0 }
    }

    /// Raw Renes-Costello-Batina (2015) Algorithm 1 projective addition over `Z/p^k Z`.
    fn rcb_add(&self, p1: ProjPt, p2: ProjPt) -> ProjPt {
        let m = self.m;
        let add = |u, v| add_mod_u128(u, v, m);
        let sub = |u, v| sub_mod_u128(u, v, m);
        let mul = |u, v| mul_mod_u128(u, v, m);

        let t0 = mul(p1.x, p2.x);
        let t1 = mul(p1.y, p2.y);
        let t2 = mul(p1.z, p2.z);
        let t3 = sub(sub(mul(add(p1.x, p1.y), add(p2.x, p2.y)), t0), t1);
        let t4 = sub(sub(mul(add(p1.x, p1.z), add(p2.x, p2.z)), t0), t2);
        let t5 = sub(sub(mul(add(p1.y, p1.z), add(p2.y, p2.z)), t1), t2);

        let z3_0 = mul(self.a, t4);
        let x3_0 = mul(self.b3, t2);
        let z3_1 = add(x3_0, z3_0);
        let x3_1 = sub(t1, z3_1);
        let z3_2 = add(t1, z3_1);
        let mut y3 = mul(x3_1, z3_2);

        // Exact Algorithm 1 (ePrint 2015/1060):
        let t1_a = mul(3, t0);
        let t2_a = mul(self.a, t2);
        let t4_a = mul(self.b3, t4);
        let t1_b = add(t1_a, t2_a);
        let t2_b = sub(t0, t2_a);
        let t2_c = mul(self.a, t2_b);
        let t4_b = add(t4_a, t2_c);
        let t0_b = mul(t1_b, t4_b);
        y3 = add(y3, t0_b);
        let t0_c = mul(t5, t4_b);
        let x3 = sub(mul(t3, x3_1), t0_c);
        let t0_d = mul(t3, t1_b);
        let z3 = add(mul(t5, z3_2), t0_d);

        ProjPt { x: x3, y: y3, z: z3 }
    }

    fn is_zero_mod_p(&self, pt: ProjPt) -> bool {
        let p = self.p as u128;
        pt.x.is_multiple_of(p) && pt.y.is_multiple_of(p) && pt.z.is_multiple_of(p)
    }

    /// Exception-free projective addition over `Z/p^k Z` (handles 2-torsion pairs
    /// where RCB Algorithm 1 evaluates to `(0, 0, 0) mod p` via auxiliary point shift
    /// `(P1 + S) + (P2 - S)`).
    pub fn add(&self, p1: ProjPt, p2: ProjPt) -> ProjPt {
        let res = self.rcb_add(p1, p2);
        if !self.is_zero_mod_p(res) {
            return res;
        }
        let p = self.p;
        let a_fp = (self.a % (p as u128)) as u64;
        let b_fp = (self.b % (p as u128)) as u64;
        for x0 in 0..p {
            let x2 = mul_mod_u64(x0, x0, p);
            let rhs = add_mod_u64(
                add_mod_u64(mul_mod_u64(x2, x0, p), mul_mod_u64(a_fp, x0, p), p),
                b_fp,
                p,
            );
            if let Some(y0) = sqrt_mod_u64(rhs, p) {
                if y0 == 0 {
                    continue;
                }
                if let Some(s_pt) = self.hensel_lift_y(x0 as u128, y0) {
                    let a_pt = self.rcb_add(p1, s_pt);
                    let b_pt = self.rcb_add(p2, self.neg(s_pt));
                    if !self.is_zero_mod_p(a_pt) && !self.is_zero_mod_p(b_pt) {
                        let c_pt = self.rcb_add(a_pt, b_pt);
                        if !self.is_zero_mod_p(c_pt) {
                            return c_pt;
                        }
                    }
                }
            }
        }
        panic!("CurveZpk::add failed to find non-exceptional auxiliary shift");
    }

    pub fn neg(&self, pt: ProjPt) -> ProjPt {
        ProjPt {
            x: pt.x,
            y: neg_mod_u128(pt.y, self.m),
            z: pt.z,
        }
    }

    pub fn mul(&self, mut k: u64, mut base: ProjPt) -> ProjPt {
        let mut acc = Self::inf();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Formal-group parameter `t = -X / Y mod m` for a point in `E_1(Z/p^k Z)` (where `p | Z, p | X, p \nmid Y`).
    pub fn formal_t(&self, pt: ProjPt) -> Option<u128> {
        let inv_y = inv_mod_u128(pt.y, self.m)?;
        Some(mul_mod_u128(neg_mod_u128(pt.x, self.m), inv_y, self.m))
    }

    /// Hensel-lift an affine point `(x0, y0) in E(F_p)` (`y0 != 0 mod p`) to `E(Z/p^k Z)` with prescribed `x_lift`.
    pub fn hensel_lift_y(&self, x_lift: u128, y0: u64) -> Option<ProjPt> {
        let m = self.m;
        let x = x_lift % m;
        let x2 = mul_mod_u128(x, x, m);
        let x3 = mul_mod_u128(x2, x, m);
        let rhs = add_mod_u128(add_mod_u128(x3, mul_mod_u128(self.a, x, m), m), self.b, m);
        let mut y = (y0 as u128) % m;
        if y.is_multiple_of(self.p as u128) {
            return None;
        }
        for _ in 0..8 {
            let f = sub_mod_u128(mul_mod_u128(y, y, m), rhs, m);
            if f == 0 {
                break;
            }
            let df = mul_mod_u128(2, y, m);
            let inv_df = inv_mod_u128(df, m)?;
            y = sub_mod_u128(y, mul_mod_u128(f, inv_df, m), m);
        }
        debug_assert_eq!(mul_mod_u128(y, y, m), rhs);
        Some(ProjPt { x, y, z: 1 })
    }
}

// ---------------------------------------------------------------------------
// Minimal SEEDS.json parser (zero external dependencies)
// ---------------------------------------------------------------------------

pub struct SeedsConfig {
    pub streams: HashMap<String, u64>,
    pub nodal_safe_prime_bits: Vec<u32>,
    pub homomorphism_pairs_per_prime: usize,
    pub dlp_targets_per_prime: usize,
    pub tate_primes: Vec<u64>,
    pub tate_precisions: Vec<u32>,
    pub tate_targets_per_instance: usize,
    pub curve_bit_schedule: Vec<u32>,
    pub defect_pairs_per_curve: usize,
    pub smoothness_bound: u64,
    pub mi_scalars_per_curve: usize,
    pub mi_bins: usize,
    pub tseries_max_depth: usize,
    pub tseries_degree_k_max: usize,
    pub global_37a1_primes: Vec<u64>,
    pub global_37a1_precisions: Vec<u32>,
    pub global_37a1_m_max: usize,
    pub anomalous_bit_schedule: Vec<u32>,
    pub anomalous_targets_per_curve: usize,
    pub target_cm_bit_schedule: Vec<u32>,
    pub target_generic_bit_schedule: Vec<u32>,
    pub teichmuller_precisions: Vec<u32>,
    pub teichmuller_points_per_curve: usize,
    pub noncanon_scalars_per_curve: usize,
    pub noncanon_mi_bins: usize,
    pub noncanon_perm_replicates: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{}\":", key);
    let idx = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = text[idx + pat.len()..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("bad integer for {key}"))
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{}\":", key);
    let idx = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[idx + pat.len()..];
    let lbr = rest.find('[').expect("missing '['");
    let rbr = rest[lbr..].find(']').expect("missing ']'") + lbr;
    rest[lbr + 1..rbr]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("bad array int"))
        .collect()
}

impl SeedsConfig {
    pub fn parse(text: &str) -> Self {
        let stream_keys = [
            "panel1_nodal_primes",
            "panel1_nodal_pairs",
            "panel1_nodal_targets",
            "panel1_cuspidal_pairs",
            "panel1_cuspidal_targets",
            "panel1_tate_params",
            "panel2_curve_gen",
            "panel2_defect_pairs",
            "panel2_smooth_null",
            "panel2_mi_scalars",
            "panel2_tseries",
            "panel3_anomalous_gen",
            "panel3_anomalous_targets",
            "panel3_target_cm_curves",
            "panel3_target_generic_curves",
            "panel3_noncanon_lifts",
            "panel3_perm_null",
        ];
        let mut streams = HashMap::new();
        for &k in &stream_keys {
            streams.insert(k.to_string(), extract_u64(text, k));
        }
        Self {
            streams,
            nodal_safe_prime_bits: extract_u64_array(text, "nodal_safe_prime_bits")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            homomorphism_pairs_per_prime: extract_u64(text, "homomorphism_pairs_per_prime")
                as usize,
            dlp_targets_per_prime: extract_u64(text, "dlp_targets_per_prime") as usize,
            tate_primes: extract_u64_array(text, "tate_primes"),
            tate_precisions: extract_u64_array(text, "tate_precisions")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            tate_targets_per_instance: extract_u64(text, "tate_targets_per_instance") as usize,
            curve_bit_schedule: extract_u64_array(text, "curve_bit_schedule")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            defect_pairs_per_curve: extract_u64(text, "defect_pairs_per_curve") as usize,
            smoothness_bound: extract_u64(text, "smoothness_bound"),
            mi_scalars_per_curve: extract_u64(text, "mi_scalars_per_curve") as usize,
            mi_bins: extract_u64(text, "mi_bins") as usize,
            tseries_max_depth: extract_u64(text, "tseries_max_depth") as usize,
            tseries_degree_k_max: extract_u64(text, "tseries_degree_k_max") as usize,
            global_37a1_primes: extract_u64_array(text, "global_37a1_primes"),
            global_37a1_precisions: extract_u64_array(text, "global_37a1_precisions")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            global_37a1_m_max: extract_u64(text, "global_37a1_m_max") as usize,
            anomalous_bit_schedule: extract_u64_array(text, "anomalous_bit_schedule")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            anomalous_targets_per_curve: extract_u64(text, "anomalous_targets_per_curve") as usize,
            target_cm_bit_schedule: extract_u64_array(text, "target_cm_bit_schedule")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            target_generic_bit_schedule: extract_u64_array(text, "target_generic_bit_schedule")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            teichmuller_precisions: extract_u64_array(text, "teichmuller_precisions")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            teichmuller_points_per_curve: extract_u64(text, "teichmuller_points_per_curve")
                as usize,
            noncanon_scalars_per_curve: extract_u64(text, "noncanon_scalars_per_curve") as usize,
            noncanon_mi_bins: extract_u64(text, "noncanon_mi_bins") as usize,
            noncanon_perm_replicates: extract_u64(text, "noncanon_perm_replicates") as usize,
        }
    }

    pub fn stream(&self, name: &str) -> SplitMix64 {
        SplitMix64::new(*self.streams.get(name).unwrap_or_else(|| panic!("missing stream {name}")))
    }
}

/// Compute discrete mutual information in bits between two `bins`-binned integer arrays.
pub fn mutual_information_bits(xs: &[usize], ys: &[usize], bins: usize) -> f64 {
    let n = xs.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut joint = vec![0usize; bins * bins];
    let mut px = vec![0usize; bins];
    let mut py = vec![0usize; bins];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * bins + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let mut mi = 0.0f64;
    for i in 0..bins {
        if px[i] == 0 {
            continue;
        }
        for j in 0..bins {
            let c = joint[i * bins + j];
            if c == 0 || py[j] == 0 {
                continue;
            }
            let pij = c as f64 / n;
            let pi = px[i] as f64 / n;
            let pj = py[j] as f64 / n;
            mi += pij * (pij / (pi * pj)).log2();
        }
    }
    mi
}

/// Ordinary least squares `R^2` between two equal-length float slices.
pub fn ols_r_squared(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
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
    if sxx <= 1e-18 || syy <= 1e-18 {
        return 0.0;
    }
    (sxy * sxy) / (sxx * syy)
}
