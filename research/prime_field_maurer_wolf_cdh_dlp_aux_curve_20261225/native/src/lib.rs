#![forbid(unsafe_code)]

use std::collections::HashMap;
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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo < hi);
        let span = hi - lo;
        lo + (self.next_u64() % span)
    }
}

// ============================================================================
// Exact u64 / u128 Prime-Field & Number-Theoretic Primitives
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
    let a = a % m;
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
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

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (u128::from(x) + 1) * (u128::from(x) + 1) <= u128::from(n) {
        x += 1;
    }
    while u128::from(x) * u128::from(x) > u128::from(n) {
        x -= 1;
    }
    x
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
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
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

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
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
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2i = mod_mul(t, t, p);
        while t2i != 1 {
            t2i = mod_mul(t2i, t2i, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        r = mod_mul(r, b, p);
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        m = i;
    }
    Some(r)
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut cnt = 0u32;
    while n.is_multiple_of(2) {
        n >>= 1;
        cnt += 1;
    }
    if cnt > 0 {
        out.push((2, cnt));
    }
    let mut d = 3u64;
    while u128::from(d) * u128::from(d) <= u128::from(n) {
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

pub fn largest_prime_factor(n: u64) -> u64 {
    factor_u64(n).into_iter().map(|(p, _)| p).max().unwrap_or(1)
}

pub fn is_smooth(n: u64, bound: u64) -> bool {
    n >= 1 && largest_prime_factor(n) <= bound
}

pub fn crt_list(congruences: &[(u64, u64)]) -> (u64, u64) {
    let mut r_acc: u128 = 0;
    let mut m_acc: u128 = 1;
    for &(r_i, m_i) in congruences {
        let m_u = u128::from(m_i);
        let r_u = u128::from(r_i % m_i);
        let diff = (r_u + m_u - (r_acc % m_u)) % m_u;
        let inv = u128::from(mod_inv((m_acc % m_u) as u64, m_i).expect("coprime moduli in CRT"));
        let k = (diff * inv) % m_u;
        r_acc += m_acc * k;
        m_acc *= m_u;
    }
    ((r_acc % m_acc) as u64, m_acc as u64)
}

pub fn find_primitive_root(p: u64) -> u64 {
    let factors = factor_u64(p - 1);
    for g in 2..p {
        if factors
            .iter()
            .all(|&(q, _)| mod_pow(g, (p - 1) / q, p) != 1)
        {
            return g;
        }
    }
    unreachable!("prime field always has a primitive root");
}

pub fn multiplicative_order_mod(base: u64, modulus: u64) -> u64 {
    if gcd_u64(base, modulus) != 1 {
        return 0;
    }
    let mut ord = modulus - 1; // modulus is prime
    for (q, _) in factor_u64(ord) {
        while ord.is_multiple_of(q) && mod_pow(base, ord / q, modulus) == 1 {
            ord /= q;
        }
    }
    ord
}

// ============================================================================
// Elliptic Curve E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct EcCost {
    pub fmul: u64,
    pub finv: u64,
    pub ec_adds: u64,
}

impl EcCost {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: EcPoint,
}

impl EcCurve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let mut dummy = EcCost::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn add_counted(&self, p1: EcPoint, p2: EcPoint, cost: &mut EcCost) -> EcPoint {
        cost.ec_adds += 1;
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = mod_add(
                        mod_mul(3, mod_mul(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_add(y1, y1, self.p);
                    let inv = mod_inv(den, self.p).expect("2*y != 0");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    cost.fmul += 5;
                    cost.finv += 1;
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("x2 != x1");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    cost.fmul += 3;
                    cost.finv += 1;
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        self.add(p1, self.neg(p2))
    }

    pub fn sub_counted(&self, p1: EcPoint, p2: EcPoint, cost: &mut EcCost) -> EcPoint {
        self.add_counted(p1, self.neg(p2), cost)
    }

    pub fn mul(&self, mut base: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn mul_counted(&self, mut base: EcPoint, mut k: u64, cost: &mut EcCost) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, cost);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, cost);
            }
        }
        acc
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        let num = mod_mul(1728 % self.p, mod_mul(4, a3, self.p), self.p);
        mod_mul(num, mod_inv(disc, self.p).expect("non-singular"), self.p)
    }
}

/// Fast Hasse-interval BSGS point-order finder.
/// Returns exact `ord(P)` and, when `ord(P) > 4*sqrt(p)`, certifies unique `#E(F_p)`.
pub fn find_point_order_in_hasse(curve: &EcCurve, pt: EcPoint) -> Option<(u64, u64)> {
    let p = curve.p;
    let bound = 2 * isqrt_u64(p) + 2;
    let center = p + 1;
    let lo = center.saturating_sub(bound);
    let hi = center + bound;
    let span = hi - lo + 1;
    let step = isqrt_u64(span) + 1;

    // Baby steps: j*P for j in 0..=step (store x -> (j, y))
    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity((step + 2) as usize);
    let mut cur = EcPoint::Inf;
    for j in 0..=step {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }

    let giant_step = curve.mul(pt, step);
    let neg_giant = curve.neg(giant_step);
    let mut gamma = curve.mul(pt, lo);
    let mut candidate_m = None;
    for i in 0..=step {
        if let Some(&j) = baby.get(&curve.neg(gamma)) {
            let m = lo + i * step + j;
            if m >= lo && m <= hi && curve.mul(pt, m) == EcPoint::Inf {
                candidate_m = Some(m);
                break;
            }
        }
        gamma = curve.add(gamma, giant_step);
    }
    let _ = neg_giant;
    let m = candidate_m?;

    // Compute exact order of pt dividing m
    let mut ord = m;
    for (q, _) in factor_u64(ord) {
        while ord.is_multiple_of(q) && curve.mul(pt, ord / q) == EcPoint::Inf {
            ord /= q;
        }
    }
    if ord > 2 * bound {
        // Unique multiple of ord in Hasse interval is exact #E(F_p)
        Some((ord, m))
    } else {
        None
    }
}

pub fn sample_point_on_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<EcPoint> {
    for _ in 0..64 {
        let x = rng.gen_range(1, p);
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = tonelli_shanks(rhs, p) {
            if y != 0 {
                return Some(EcPoint::Affine(x, y));
            }
        }
    }
    None
}

pub fn sample_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range(lo, hi) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Sample a prime-order ordinary curve E(F_p) of exact bit-length `bits` (for p)
/// meeting a custom predicate on (p, N).
pub fn sample_prime_order_curve<F>(bits: u32, rng: &mut SplitMix64, predicate: F) -> EcCurve
where
    F: Fn(u64, u64) -> bool,
{
    loop {
        let p = sample_prime_of_bits(bits, rng);
        for _ in 0..24 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let tmp = EcCurve {
                p,
                a,
                b,
                n: 0,
                g: EcPoint::Inf,
            };
            let j_inv = tmp.j_invariant();
            if j_inv == 0 || j_inv == (1728 % p) {
                continue;
            }
            let Some(pt) = sample_point_on_curve(p, a, b, rng) else {
                continue;
            };
            let Some((ord, m)) = find_point_order_in_hasse(&tmp, pt) else {
                continue;
            };
            if ord == m && m != p && is_prime_u64(m) && predicate(p, m) {
                let curve = EcCurve { p, a, b, n: m, g: pt };
                debug_assert!(curve.is_on_curve(pt));
                debug_assert_eq!(curve.mul(pt, m), EcPoint::Inf);
                return curve;
            }
        }
    }
}

/// Deterministically construct a certified cyclic `smooth_bound`-smooth auxiliary curve
/// E_aux(F_N): Y^2 = X^3 + A X + B over the scalar field F_N.
pub fn find_smooth_aux_curve(n_field: u64, smooth_bound: u64, rng: &mut SplitMix64) -> EcCurve {
    loop {
        let a = rng.gen_range(1, n_field);
        let b = rng.gen_range(1, n_field);
        let a3 = mod_mul(mod_mul(a, a, n_field), a, n_field);
        let b2 = mod_mul(b, b, n_field);
        let disc = mod_add(mod_mul(4, a3, n_field), mod_mul(27, b2, n_field), n_field);
        if disc == 0 {
            continue;
        }
        let tmp = EcCurve {
            p: n_field,
            a,
            b,
            n: 0,
            g: EcPoint::Inf,
        };
        let Some(pt) = sample_point_on_curve(n_field, a, b, rng) else {
            continue;
        };
        let Some((ord, m)) = find_point_order_in_hasse(&tmp, pt) else {
            continue;
        };
        if ord == m && is_smooth(m, smooth_bound) {
            let aux = EcCurve {
                p: n_field,
                a,
                b,
                n: m,
                g: pt,
            };
            debug_assert!(aux.is_on_curve(pt));
            debug_assert_eq!(aux.mul(pt, m), EcPoint::Inf);
            return aux;
        }
    }
}

// ============================================================================
// Strict Black-Box CDH and SQDH Oracles
// ============================================================================

/// Black-box CDH oracle on E(F_p): exposes ONLY `cdh([a]G, [b]G) = [a*b mod N]G`.
/// Never sees any target secret scalar; resolves internal scalars via BSGS.
pub struct CdhOracle {
    curve: EcCurve,
    bsgs_step: u64,
    baby: HashMap<EcPoint, u64>,
    neg_giant: EcPoint,
    queries: u64,
}

impl CdhOracle {
    pub fn new(curve: EcCurve) -> Self {
        let bsgs_step = (isqrt_u64(curve.n) * 2).clamp(64, 4096).min(curve.n);
        let mut baby = HashMap::with_capacity((bsgs_step + 1) as usize);
        let mut cur = EcPoint::Inf;
        for j in 0..bsgs_step {
            baby.insert(cur, j);
            cur = curve.add(cur, curve.g);
        }
        let neg_giant = curve.neg(cur);
        Self {
            curve,
            bsgs_step,
            baby,
            neg_giant,
            queries: 0,
        }
    }

    fn dlog_internal(&self, target: EcPoint) -> u64 {
        if target == EcPoint::Inf {
            return 0;
        }
        let mut cur = target;
        let max_i = self.curve.n / self.bsgs_step + 1;
        for i in 0..=max_i {
            if let Some(&j) = self.baby.get(&cur) {
                return (i * self.bsgs_step + j) % self.curve.n;
            }
            cur = self.curve.add(cur, self.neg_giant);
        }
        unreachable!("target must lie in <G>");
    }

    pub fn curve(&self) -> EcCurve {
        self.curve
    }

    pub fn queries(&self) -> u64 {
        self.queries
    }

    pub fn reset_queries(&mut self) {
        self.queries = 0;
    }

    pub fn cdh(&mut self, p: EcPoint, q: EcPoint) -> EcPoint {
        self.queries += 1;
        if p == EcPoint::Inf || q == EcPoint::Inf {
            return EcPoint::Inf;
        }
        let a = self.dlog_internal(p);
        self.curve.mul(q, a)
    }
}

/// Strict black-box SQDH oracle: exposes ONLY `sqdh([a]G) = [a^2 mod N]G`.
pub struct SqdhOracle<'a> {
    inner: &'a mut CdhOracle,
    sqdh_queries: u64,
}

impl<'a> SqdhOracle<'a> {
    pub fn new(inner: &'a mut CdhOracle) -> Self {
        Self {
            inner,
            sqdh_queries: 0,
        }
    }

    pub fn sqdh(&mut self, p: EcPoint) -> EcPoint {
        self.sqdh_queries += 1;
        self.inner.cdh(p, p)
    }

    pub fn queries(&self) -> u64 {
        self.sqdh_queries
    }
}

/// Exact `SQDH -> CDH` polarization:
/// `[a*b]G = [4^{-1} mod N] (sqdh(A + B) - sqdh(A - B))` using only 2 SQDH calls.
pub fn cdh_via_sqdh(curve: &EcCurve, sqdh: &mut SqdhOracle<'_>, a_pt: EcPoint, b_pt: EcPoint) -> EcPoint {
    let inv4 = mod_inv(4, curve.n).expect("odd prime order N has 4^-1 mod N");
    let sum = curve.add(a_pt, b_pt);
    let diff = curve.sub(a_pt, b_pt);
    let s1 = sqdh.sqdh(sum);
    let s2 = sqdh.sqdh(diff);
    curve.mul(curve.sub(s1, s2), inv4)
}

// ============================================================================
// Exact Implicit-Exponent Field & E_{aux}(F_N) Arithmetic (CDH Oracle Trait)
// ============================================================================

/// Abstraction for a CDH oracle (either genuine black-box `CdhOracle` or a cold predictor).
pub trait CdhProvider {
    fn cdh(&mut self, p: EcPoint, q: EcPoint) -> EcPoint;
    fn queries(&self) -> u64;
}

impl CdhProvider for CdhOracle {
    fn cdh(&mut self, p: EcPoint, q: EcPoint) -> EcPoint {
        CdhOracle::cdh(self, p, q)
    }

    fn queries(&self) -> u64 {
        CdhOracle::queries(self)
    }
}

/// Implicit-exponent field operations over E(F_p) representing F_N via `a |-> [a]G`.
pub struct ImplicitField<'a, O: CdhProvider> {
    pub curve: EcCurve,
    pub oracle: &'a mut O,
    pub group_ops: u64,
}

impl<'a, O: CdhProvider> ImplicitField<'a, O> {
    pub fn new(curve: EcCurve, oracle: &'a mut O) -> Self {
        Self {
            curve,
            oracle,
            group_ops: 0,
        }
    }

    pub fn enc(&mut self, c: u64) -> EcPoint {
        let c = c % self.curve.n;
        if c == 0 {
            return EcPoint::Inf;
        }
        if c == 1 {
            return self.curve.g;
        }
        let mut cost = EcCost::default();
        let pt = self.curve.mul_counted(self.curve.g, c, &mut cost);
        self.group_ops += cost.ec_adds;
        pt
    }

    pub fn add(&mut self, x: EcPoint, y: EcPoint) -> EcPoint {
        self.group_ops += 1;
        self.curve.add(x, y)
    }

    pub fn sub(&mut self, x: EcPoint, y: EcPoint) -> EcPoint {
        self.group_ops += 1;
        self.curve.sub(x, y)
    }

    pub fn neg(&self, x: EcPoint) -> EcPoint {
        self.curve.neg(x)
    }

    pub fn mul_const(&mut self, c: u64, x: EcPoint) -> EcPoint {
        let c = c % self.curve.n;
        if c == 0 || x == EcPoint::Inf {
            return EcPoint::Inf;
        }
        if c == 1 {
            return x;
        }
        if c == 2 {
            return self.add(x, x);
        }
        if c == 3 {
            let x2 = self.add(x, x);
            return self.add(x2, x);
        }
        if c == 4 {
            let x2 = self.add(x, x);
            return self.add(x2, x2);
        }
        if c == 8 {
            let x2 = self.add(x, x);
            let x4 = self.add(x2, x2);
            return self.add(x4, x4);
        }
        let mut cost = EcCost::default();
        let res = self.curve.mul_counted(x, c, &mut cost);
        self.group_ops += cost.ec_adds;
        res
    }

    pub fn mul(&mut self, x: EcPoint, y: EcPoint) -> EcPoint {
        self.oracle.cdh(x, y)
    }

    pub fn sq(&mut self, x: EcPoint) -> EcPoint {
        self.oracle.cdh(x, x)
    }

    pub fn pow(&mut self, mut base: EcPoint, mut exp: u64) -> EcPoint {
        if exp == 0 {
            return self.curve.g;
        }
        if base == EcPoint::Inf {
            return EcPoint::Inf;
        }
        let mut acc = self.curve.g;
        let mut started = false;
        while exp > 0 {
            if (exp & 1) == 1 {
                if !started {
                    acc = base;
                    started = true;
                } else {
                    acc = self.mul(acc, base);
                }
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sq(base);
            }
        }
        acc
    }

    pub fn inv(&mut self, x: EcPoint) -> Option<EcPoint> {
        if x == EcPoint::Inf {
            return None;
        }
        Some(self.pow(x, self.curve.n - 2))
    }

    pub fn legendre(&mut self, x: EcPoint) -> Option<i8> {
        if x == EcPoint::Inf {
            return Some(0);
        }
        let v = self.pow(x, (self.curve.n - 1) / 2);
        if v == self.curve.g {
            Some(1)
        } else if v == self.curve.neg(self.curve.g) {
            Some(-1)
        } else {
            None
        }
    }

    /// Exact Tonelli-Shanks square root in the exponent for any odd prime N.
    pub fn sqrt(&mut self, x: EcPoint) -> Option<EcPoint> {
        if x == EcPoint::Inf {
            return Some(EcPoint::Inf);
        }
        let n = self.curve.n;
        if n % 4 == 3 {
            let r = self.pow(x, (n + 1) / 4);
            if self.sq(r) == x {
                return Some(r);
            }
            return None;
        }
        let mut q = n - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while legendre_symbol(z, n) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.enc(mod_pow(z, q, n));
        let mut t = self.pow(x, q);
        let mut r = self.pow(x, q.div_ceil(2));
        let mut guard = 0u32;
        while t != self.curve.g {
            guard += 1;
            if guard > s + 2 {
                return None;
            }
            let mut i = 1u32;
            let mut t2i = self.sq(t);
            while t2i != self.curve.g {
                t2i = self.sq(t2i);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            r = self.mul(r, b);
            c = self.sq(b);
            t = self.mul(t, c);
            m = i;
        }
        if self.sq(r) == x {
            Some(r)
        } else {
            None
        }
    }

    // ---- Affine implicit E_{aux}(F_N) addition (used for direct algebraic parity tests) ----

    pub fn aux_affine_add(
        &mut self,
        aux_a: u64,
        p1: Option<(EcPoint, EcPoint)>,
        p2: Option<(EcPoint, EcPoint)>,
    ) -> Option<(EcPoint, EcPoint)> {
        match (p1, p2) {
            (None, q) => q,
            (q, None) => q,
            (Some((x1, y1)), Some((x2, y2))) => {
                if x1 == x2 {
                    if self.add(y1, y2) == EcPoint::Inf {
                        return None;
                    }
                    let x1sq = self.sq(x1);
                    let three_x1sq = self.mul_const(3, x1sq);
                    let a_enc = self.enc(aux_a);
                    let num = self.add(three_x1sq, a_enc);
                    let den = self.add(y1, y1);
                    let inv = self.inv(den)?;
                    let lam = self.mul(num, inv);
                    let lam2 = self.sq(lam);
                    let x12 = self.add(x1, x2);
                    let x3 = self.sub(lam2, x12);
                    let dx = self.sub(x1, x3);
                    let lx = self.mul(lam, dx);
                    let y3 = self.sub(lx, y1);
                    Some((x3, y3))
                } else {
                    let num = self.sub(y2, y1);
                    let den = self.sub(x2, x1);
                    let inv = self.inv(den)?;
                    let lam = self.mul(num, inv);
                    let lam2 = self.sq(lam);
                    let x12 = self.add(x1, x2);
                    let x3 = self.sub(lam2, x12);
                    let dx = self.sub(x1, x3);
                    let lx = self.mul(lam, dx);
                    let y3 = self.sub(lx, y1);
                    Some((x3, y3))
                }
            }
        }
    }
}

/// Implicit Jacobian point `(X : Y : Z)` on `E_{aux}(F_N)` stored as `[X]G, [Y]G, [Z]G`.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ImpJacPoint {
    Inf,
    Jac(EcPoint, EcPoint, EcPoint),
}

impl<'a, O: CdhProvider> ImplicitField<'a, O> {
    pub fn jac_double(&mut self, aux_a: u64, pt: ImpJacPoint) -> ImpJacPoint {
        let ImpJacPoint::Jac(x1, y1, z1) = pt else {
            return ImpJacPoint::Inf;
        };
        if y1 == EcPoint::Inf {
            return ImpJacPoint::Inf;
        }
        let xx = self.sq(x1);
        let yy = self.sq(y1);
        let yyyy = self.sq(yy);
        let zz = self.sq(z1);
        let zzzz = self.sq(zz);
        let x1_yy = self.mul(x1, yy);
        let s = self.mul_const(4, x1_yy);
        let three_xx = self.mul_const(3, xx);
        let a_zzzz = self.mul_const(aux_a, zzzz);
        let m = self.add(three_xx, a_zzzz);
        let mm = self.sq(m);
        let two_s = self.add(s, s);
        let x3 = self.sub(mm, two_s);
        let s_minus_x3 = self.sub(s, x3);
        let m_sx = self.mul(m, s_minus_x3);
        let eight_yyyy = self.mul_const(8, yyyy);
        let y3 = self.sub(m_sx, eight_yyyy);
        let y1_z1 = self.mul(y1, z1);
        let z3 = self.add(y1_z1, y1_z1);
        ImpJacPoint::Jac(x3, y3, z3)
    }

    pub fn jac_add(&mut self, aux_a: u64, p1: ImpJacPoint, p2: ImpJacPoint) -> ImpJacPoint {
        match (p1, p2) {
            (ImpJacPoint::Inf, q) => q,
            (q, ImpJacPoint::Inf) => q,
            (ImpJacPoint::Jac(x1, y1, z1), ImpJacPoint::Jac(x2, y2, z2)) => {
                let z1z1 = self.sq(z1);
                let z2z2 = self.sq(z2);
                let u1 = self.mul(x1, z2z2);
                let u2 = self.mul(x2, z1z1);
                let z2z2z2 = self.mul(z2, z2z2);
                let z1z1z1 = self.mul(z1, z1z1);
                let s1 = self.mul(y1, z2z2z2);
                let s2 = self.mul(y2, z1z1z1);
                if u1 == u2 {
                    if s1 == s2 {
                        return self.jac_double(aux_a, p1);
                    }
                    return ImpJacPoint::Inf;
                }
                let h = self.sub(u2, u1);
                let r = self.sub(s2, s1);
                let hh = self.sq(h);
                let hhh = self.mul(h, hh);
                let v = self.mul(u1, hh);
                let rr = self.sq(r);
                let two_v = self.add(v, v);
                let rr_hhh = self.sub(rr, hhh);
                let x3 = self.sub(rr_hhh, two_v);
                let v_minus_x3 = self.sub(v, x3);
                let r_vx = self.mul(r, v_minus_x3);
                let s1_hhh = self.mul(s1, hhh);
                let y3 = self.sub(r_vx, s1_hhh);
                let z1z2 = self.mul(z1, z2);
                let z3 = self.mul(z1z2, h);
                ImpJacPoint::Jac(x3, y3, z3)
            }
        }
    }

    /// Mixed addition of an implicit Jacobian point with a KNOWN affine point `(x2, y2)` on `E_{aux}`.
    pub fn jac_add_known_affine(
        &mut self,
        aux_a: u64,
        p1: ImpJacPoint,
        p2: EcPoint,
    ) -> ImpJacPoint {
        let EcPoint::Affine(x2, y2) = p2 else {
            return p1;
        };
        let ImpJacPoint::Jac(x1, y1, z1) = p1 else {
            let ex = self.enc(x2);
            let ey = self.enc(y2);
            return ImpJacPoint::Jac(ex, ey, self.curve.g);
        };
        let z1z1 = self.sq(z1);
        let u2 = self.mul_const(x2, z1z1);
        let z1z1z1 = self.mul(z1, z1z1);
        let s2 = self.mul_const(y2, z1z1z1);
        if x1 == u2 {
            if y1 == s2 {
                return self.jac_double(aux_a, p1);
            }
            return ImpJacPoint::Inf;
        }
        let h = self.sub(u2, x1);
        let r = self.sub(s2, y1);
        let hh = self.sq(h);
        let hhh = self.mul(h, hh);
        let v = self.mul(x1, hh);
        let rr = self.sq(r);
        let two_v = self.add(v, v);
        let rr_hhh = self.sub(rr, hhh);
        let x3 = self.sub(rr_hhh, two_v);
        let v_minus_x3 = self.sub(v, x3);
        let r_vx = self.mul(r, v_minus_x3);
        let y1_hhh = self.mul(y1, hhh);
        let y3 = self.sub(r_vx, y1_hhh);
        let z3 = self.mul(z1, h);
        ImpJacPoint::Jac(x3, y3, z3)
    }

    pub fn jac_mul(&mut self, aux_a: u64, mut base: ImpJacPoint, mut scalar: u64) -> ImpJacPoint {
        if scalar == 0 {
            return ImpJacPoint::Inf;
        }
        if scalar == 1 {
            return base;
        }
        let mut acc = ImpJacPoint::Inf;
        while scalar > 0 {
            if (scalar & 1) == 1 {
                acc = self.jac_add(aux_a, acc, base);
            }
            scalar >>= 1;
            if scalar > 0 {
                base = self.jac_double(aux_a, base);
            }
        }
        acc
    }

    /// Match an implicit Jacobian point `H = (X : Y : Z)` against a small list of known affine points
    /// using ONLY 2 CDH calls (`Z^2, Z^3`) and zero `imp_inv`!
    pub fn jac_match_known_table(&mut self, h: ImpJacPoint, table: &[EcPoint]) -> Option<u64> {
        match h {
            ImpJacPoint::Inf => {
                for (idx, &pt) in table.iter().enumerate() {
                    if pt == EcPoint::Inf {
                        return Some(idx as u64);
                    }
                }
                None
            }
            ImpJacPoint::Jac(hx, hy, hz) => {
                if hz == EcPoint::Inf {
                    return None;
                }
                let zz = self.sq(hz);
                let zzz = self.mul(hz, zz);
                for (idx, &pt) in table.iter().enumerate() {
                    if let EcPoint::Affine(tx, ty) = pt {
                        let lhs_x = self.mul_const(tx, zz);
                        if lhs_x == hx {
                            let lhs_y = self.mul_const(ty, zzz);
                            if lhs_y == hy {
                                return Some(idx as u64);
                            }
                        }
                    }
                }
                None
            }
        }
    }
}

// ============================================================================
// Panel 1: Live Maurer-Wolf E_{aux}(F_N) CDH -> DLP Reduction
// ============================================================================

#[derive(Clone, Debug)]
pub struct MaurerWolfOutcome {
    pub solved: bool,
    pub k_rec: u64,
    pub shift_d: u64,
    pub cdh_queries: u64,
    pub group_ops: u64,
    pub wall_ms: f64,
}

fn maurer_wolf_ph_recursive<O: CdhProvider>(
    imp: &mut ImplicitField<'_, O>,
    aux: &EcCurve,
    p_jac: ImpJacPoint,
    factors: &[(u64, u32)],
    out: &mut Vec<(u64, u64)>,
) -> bool {
    if factors.is_empty() {
        return true;
    }
    if factors.len() == 1 {
        let (q, e) = factors[0];
        let qe = q.pow(e);
        let cofactor = aux.n / qe;
        let g_q = aux.mul(aux.g, aux.n / q);
        let mut table = Vec::with_capacity(q as usize);
        let mut cur_t = EcPoint::Inf;
        for _ in 0..q {
            table.push(cur_t);
            cur_t = aux.add(cur_t, g_q);
        }

        let mut m_acc = 0u64;
        let mut q_pow = 1u64;
        let mut cur_p = p_jac;
        for j in 0..e {
            let exp_step = q.pow(e - 1 - j);
            let h_jac = imp.jac_mul(aux.a, cur_p, exp_step);
            let Some(digit) = imp.jac_match_known_table(h_jac, &table) else {
                return false;
            };
            m_acc += digit * q_pow;
            if j + 1 < e && digit != 0 {
                let shift_scalar = ((u128::from(digit) * u128::from(q_pow) * u128::from(cofactor))
                    % u128::from(aux.n)) as u64;
                let neg_shift = aux.neg(aux.mul(aux.g, shift_scalar));
                cur_p = imp.jac_add_known_affine(aux.a, cur_p, neg_shift);
            }
            q_pow *= q;
        }
        out.push((m_acc, qe));
        return true;
    }
    let mid = factors.len() / 2;
    let left = &factors[..mid];
    let right = &factors[mid..];
    let prod_left: u64 = left.iter().map(|&(q, e)| q.pow(e)).product();
    let prod_right: u64 = right.iter().map(|&(q, e)| q.pow(e)).product();
    let p_left = imp.jac_mul(aux.a, p_jac, prod_right);
    if !maurer_wolf_ph_recursive(imp, aux, p_left, left, out) {
        return false;
    }
    let p_right = imp.jac_mul(aux.a, p_jac, prod_left);
    maurer_wolf_ph_recursive(imp, aux, p_right, right, out)
}

/// Live Maurer-Wolf `CDH -> DLP` reduction using auxiliary smooth curve `aux` over `F_N`.
pub fn solve_maurer_wolf<O: CdhProvider>(
    curve: &EcCurve,
    aux: &EcCurve,
    target_q: EcPoint,
    oracle: &mut O,
    max_shifts: u64,
) -> MaurerWolfOutcome {
    let t0 = Instant::now();
    let q_start = oracle.queries();
    let mut imp = ImplicitField::new(*curve, oracle);
    let factors = factor_u64(aux.n);

    // Pre-encode aux.b once
    let b_enc = imp.enc(aux.b);

    for d in 0..max_shifts {
        let d_enc = imp.enc(d);
        let x_d = imp.add(target_q, d_enc);
        let x2 = imp.sq(x_d);
        let x3 = imp.mul(x2, x_d);
        let ax = imp.mul_const(aux.a, x_d);
        let x3_ax = imp.add(x3, ax);
        let rhs = imp.add(x3_ax, b_enc);
        let Some(leg) = imp.legendre(rhs) else {
            // Broken/cold oracle: Legendre did not return {0, +1, -1}
            continue;
        };
        if leg < 0 {
            continue;
        }
        let y_d = if leg == 0 {
            EcPoint::Inf
        } else {
            match imp.sqrt(rhs) {
                Some(r) => r,
                None => continue,
            }
        };
        let p_imp = ImpJacPoint::Jac(x_d, y_d, curve.g);
        let mut congruences = Vec::with_capacity(factors.len());
        if !maurer_wolf_ph_recursive(&mut imp, aux, p_imp, &factors, &mut congruences) {
            continue;
        }
        let (m_rec, _) = crt_list(&congruences);
        let p_rec = aux.mul(aux.g, m_rec);
        if let EcPoint::Affine(x_rec, _) = p_rec {
            let k_rec = mod_sub(x_rec, d % curve.n, curve.n);
            if curve.mul(curve.g, k_rec) == target_q {
                return MaurerWolfOutcome {
                    solved: true,
                    k_rec,
                    shift_d: d,
                    cdh_queries: imp.oracle.queries() - q_start,
                    group_ops: imp.group_ops,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                };
            }
        }
    }

    MaurerWolfOutcome {
        solved: false,
        k_rec: 0,
        shift_d: max_shifts,
        cdh_queries: imp.oracle.queries() - q_start,
        group_ops: imp.group_ops,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// Panel 2: Live Den Boer Smooth-(N - 1) F_N^* CDH -> DLP Reduction
// ============================================================================

#[derive(Clone, Debug)]
pub struct DenBoerOutcome {
    pub solved: bool,
    pub k_rec: u64,
    pub cdh_queries: u64,
    pub group_ops: u64,
    pub wall_ms: f64,
}

fn den_boer_ph_recursive<O: CdhProvider>(
    imp: &mut ImplicitField<'_, O>,
    prim_root: u64,
    cur_pt: EcPoint,
    factors: &[(u64, u32)],
    out: &mut Vec<(u64, u64)>,
) -> bool {
    let n = imp.curve.n;
    let nm1 = n - 1;
    if factors.is_empty() {
        return true;
    }
    if factors.len() == 1 {
        let (q, e) = factors[0];
        let qe = q.pow(e);
        let cofactor = nm1 / qe;
        let g_q = mod_pow(prim_root, nm1 / q, n);
        let mut table: HashMap<EcPoint, u64> = HashMap::with_capacity(q as usize);
        let mut cur_val = 1u64;
        for digit in 0..q {
            let pt = imp.enc(cur_val);
            table.insert(pt, digit);
            cur_val = mod_mul(cur_val, g_q, n);
        }

        let mut e_acc = 0u64;
        let mut q_pow = 1u64;
        let mut cur = cur_pt;
        for j in 0..e {
            let exp_step = q.pow(e - 1 - j);
            let h = imp.pow(cur, exp_step);
            let Some(&digit) = table.get(&h) else {
                return false;
            };
            e_acc += digit * q_pow;
            if j + 1 < e && digit != 0 {
                let shift_exp = ((u128::from(digit) * u128::from(q_pow) * u128::from(cofactor))
                    % u128::from(nm1)) as u64;
                let inv_shift = mod_inv(mod_pow(prim_root, shift_exp, n), n).expect("nonzero");
                cur = imp.mul_const(inv_shift, cur);
            }
            q_pow *= q;
        }
        out.push((e_acc, qe));
        return true;
    }
    let mid = factors.len() / 2;
    let left = &factors[..mid];
    let right = &factors[mid..];
    let prod_left: u64 = left.iter().map(|&(q, e)| q.pow(e)).product();
    let prod_right: u64 = right.iter().map(|&(q, e)| q.pow(e)).product();
    let cur_left = imp.pow(cur_pt, prod_right);
    if !den_boer_ph_recursive(imp, prim_root, cur_left, left, out) {
        return false;
    }
    let cur_right = imp.pow(cur_pt, prod_left);
    den_boer_ph_recursive(imp, prim_root, cur_right, right, out)
}

pub fn solve_den_boer<O: CdhProvider>(
    curve: &EcCurve,
    prim_root: u64,
    target_q: EcPoint,
    oracle: &mut O,
) -> DenBoerOutcome {
    let t0 = Instant::now();
    let q_start = oracle.queries();
    let mut imp = ImplicitField::new(*curve, oracle);
    let factors = factor_u64(curve.n - 1);
    let mut congruences = Vec::with_capacity(factors.len());
    let ok = den_boer_ph_recursive(&mut imp, prim_root, target_q, &factors, &mut congruences);
    if ok {
        let (e_rec, _) = crt_list(&congruences);
        let k_rec = mod_pow(prim_root, e_rec, curve.n);
        if curve.mul(curve.g, k_rec) == target_q {
            return DenBoerOutcome {
                solved: true,
                k_rec,
                cdh_queries: imp.oracle.queries() - q_start,
                group_ops: imp.group_ops,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            };
        }
    }
    DenBoerOutcome {
        solved: false,
        k_rec: 0,
        cdh_queries: imp.oracle.queries() - q_start,
        group_ops: imp.group_ops,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// Matched W=16 Cycle-Free Pollard Rho (O(1) RAM Baseline)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoOutcome {
    pub solved: bool,
    pub k_rec: u64,
    pub steps: u64,
    pub ops30: u64,
    pub peak_bytes: u64,
    pub restarts: u64,
    pub wall_ms: f64,
}

pub fn solve_pollard_rho_w16(curve: &EcCurve, target_q: EcPoint, seed: u64) -> RhoOutcome {
    const W: usize = 16;
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut total_cost = EcCost::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    let mut step_a = [0u64; W];
    let mut step_b = [0u64; W];
    let mut step_p = [EcPoint::Inf; W];
    // Peak RAM: 16 * (u64 + u64 + EcPoint(24B)) + state = 640 B (< 2 KiB)
    let peak_bytes = (W * (8 + 8 + 24) + 96) as u64;

    for attempt in 0..64u64 {
        if attempt > 0 {
            restarts += 1;
        }
        // Full-range Teske W=16 walk-table setup using only 4 base scalar muls + 12 adds
        let base_a0 = rng.gen_range(1, curve.n);
        let base_b0 = rng.gen_range(1, curve.n);
        let base_a1 = rng.gen_range(1, curve.n);
        let base_b1 = rng.gen_range(1, curve.n);
        step_a[0] = base_a0;
        step_b[0] = 0;
        step_p[0] = curve.mul_counted(curve.g, base_a0, &mut total_cost);
        step_a[1] = 0;
        step_b[1] = base_b0;
        step_p[1] = curve.mul_counted(target_q, base_b0, &mut total_cost);
        step_a[2] = base_a1;
        step_b[2] = 0;
        step_p[2] = curve.mul_counted(curve.g, base_a1, &mut total_cost);
        step_a[3] = 0;
        step_b[3] = base_b1;
        step_p[3] = curve.mul_counted(target_q, base_b1, &mut total_cost);
        for i in 4..W {
            let u = (rng.next_u64() as usize) % i;
            let v = (rng.next_u64() as usize) % i;
            step_a[i] = mod_add(step_a[u], step_a[v], curve.n);
            step_b[i] = mod_add(step_b[u], step_b[v], curve.n);
            step_p[i] = curve.add_counted(step_p[u], step_p[v], &mut total_cost);
            if step_p[i] == EcPoint::Inf {
                step_a[i] = mod_add(step_a[i], step_a[0], curve.n);
                step_p[i] = curve.add_counted(step_p[i], step_p[0], &mut total_cost);
            }
        }

        let u0 = (rng.next_u64() as usize) % W;
        let v0 = (rng.next_u64() as usize) % W;
        let mut a_t = mod_add(step_a[u0], step_a[v0], curve.n);
        let mut b_t = mod_add(step_b[u0], step_b[v0], curve.n);
        let mut x_t = curve.add_counted(step_p[u0], step_p[v0], &mut total_cost);

        let mut x_h = x_t;
        let mut a_h = a_t;
        let mut b_h = b_t;

        let mut power = 1u64;
        let mut lam = 1u64;
        let step_fn = |pt: EcPoint, a: u64, b: u64, cost: &mut EcCost| -> (EcPoint, u64, u64) {
            let idx = match pt {
                EcPoint::Inf => 0,
                EcPoint::Affine(x, y) => ((x ^ y.rotate_left(7)) as usize) & (W - 1),
            };
            let next_pt = curve.add_counted(pt, step_p[idx], cost);
            let next_a = mod_add(a, step_a[idx], curve.n);
            let next_b = mod_add(b, step_b[idx], curve.n);
            (next_pt, next_a, next_b)
        };

        let max_steps = (isqrt_u64(curve.n) * 32).max(2048);
        let mut found = false;
        for _ in 0..max_steps {
            let (nx, na, nb) = step_fn(x_h, a_h, b_h, &mut total_cost);
            x_h = nx;
            a_h = na;
            b_h = nb;
            total_steps += 1;

            if x_h == x_t {
                found = true;
                break;
            }
            if lam == power {
                x_t = x_h;
                a_t = a_h;
                b_t = b_h;
                power <<= 1;
                lam = 0;
            }
            lam += 1;
        }
        if found && b_t != b_h {
            let num = mod_sub(a_t, a_h, curve.n);
            let den = mod_sub(b_h, b_t, curve.n);
            if let Some(inv) = mod_inv(den, curve.n) {
                let k_rec = mod_mul(num, inv, curve.n);
                if curve.mul(curve.g, k_rec) == target_q {
                    return RhoOutcome {
                        solved: true,
                        k_rec,
                        steps: total_steps,
                        ops30: total_cost.ops30(),
                        peak_bytes,
                        restarts,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    };
                }
            }
        }
    }

    RhoOutcome {
        solved: false,
        k_rec: 0,
        steps: total_steps,
        ops30: total_cost.ops30(),
        peak_bytes,
        restarts,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// Panel 3B Control: Supersingular k=2 Distortion Reduced Tate Pairing
// ============================================================================

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub fn one() -> Self {
        Self { c0: 1, c1: 0 }
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            c0: mod_add(self.c0, o.c0, p),
            c1: mod_add(self.c1, o.c1, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            c0: mod_sub(self.c0, o.c0, p),
            c1: mod_sub(self.c1, o.c1, p),
        }
    }

    pub fn mul(self, o: Self, p: u64) -> Self {
        // (a + b i)(c + d i) = (ac - bd) + (ad + bc) i  (i^2 = -1)
        let ac = mod_mul(self.c0, o.c0, p);
        let bd = mod_mul(self.c1, o.c1, p);
        let ad = mod_mul(self.c0, o.c1, p);
        let bc = mod_mul(self.c1, o.c0, p);
        Self {
            c0: mod_sub(ac, bd, p),
            c1: mod_add(ad, bc, p),
        }
    }

    pub fn sq(self, p: u64) -> Self {
        self.mul(self, p)
    }

    pub fn pow_u128(mut self, mut exp: u128, p: u64) -> Self {
        let mut acc = Self::one();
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

/// Supersingular curve E(F_p): y^2 = x^3 + x, p = 3 mod 4, #E = p + 1 = h * r (r prime).
#[derive(Clone, Copy, Debug)]
pub struct SupersingularK2Curve {
    pub curve: EcCurve, // n = r (prime subgroup order), g = generator of E[r]
    pub cofactor: u64,
}

pub fn sample_supersingular_k2_curve(r_bits: u32, rng: &mut SplitMix64) -> SupersingularK2Curve {
    loop {
        let r = sample_prime_of_bits(r_bits, rng);
        for h in (4..2000u64).step_by(4) {
            let p = h * r - 1;
            if p % 4 == 3 && is_prime_u64(p) {
                let base_curve = EcCurve {
                    p,
                    a: 1,
                    b: 0,
                    n: r,
                    g: EcPoint::Inf,
                };
                if let Some(pt) = sample_point_on_curve(p, 1, 0, rng) {
                    let g = base_curve.mul(pt, h);
                    if g != EcPoint::Inf && base_curve.mul(g, r) == EcPoint::Inf {
                        let ss = SupersingularK2Curve {
                            curve: EcCurve {
                                p,
                                a: 1,
                                b: 0,
                                n: r,
                                g,
                            },
                            cofactor: h,
                        };
                        // Verify non-degeneracy e_hat(G, G) != 1
                        if distortion_tate_pairing(&ss, g, g) != Fp2::one() {
                            return ss;
                        }
                    }
                }
            }
        }
    }
}

/// Exact Miller algorithm reduced distortion Tate pairing `e_hat(P, Q) = tate_r(P, psi(Q))^{(p^2-1)/r}`
/// on `y^2 = x^3 + x` with `psi(x, y) = (-x, i*y)` over `F_{p^2}`.
/// Vertical lines evaluate in `F_p^*` and vanish under the final exponent `(p-1)*(p+1)/r`.
pub fn distortion_tate_pairing(ss: &SupersingularK2Curve, p_pt: EcPoint, q_pt: EcPoint) -> Fp2 {
    let p = ss.curve.p;
    let r = ss.curve.n;
    let (EcPoint::Affine(xp, yp), EcPoint::Affine(xq, yq)) = (p_pt, q_pt) else {
        return Fp2::one();
    };
    let psi_x = mod_neg(xq, p);
    let psi_y_im = yq;

    let eval_line = |xt: u64, yt: u64, lam: u64| -> Fp2 {
        // (i * yq) - yt - lam * (psi_x - xt)
        let dx = mod_sub(psi_x, xt, p);
        let c0 = mod_neg(mod_add(yt, mod_mul(lam, dx, p), p), p);
        Fp2 { c0, c1: psi_y_im }
    };

    let mut f = Fp2::one();
    let mut t = p_pt;
    let msb = 63 - r.leading_zeros();
    for bit_idx in (0..msb).rev() {
        f = f.sq(p);
        if let EcPoint::Affine(xt, yt) = t {
            let num = mod_add(mod_mul(3, mod_mul(xt, xt, p), p), 1, p);
            let den = mod_add(yt, yt, p);
            let lam = mod_mul(num, mod_inv(den, p).expect("2*yt != 0"), p);
            f = f.mul(eval_line(xt, yt, lam), p);
            t = ss.curve.add(t, t);
        }
        if ((r >> bit_idx) & 1) == 1 {
            if let EcPoint::Affine(xt, yt) = t {
                if xt == xp {
                    // T + P = O (final step when r is odd): vertical line in F_p disappears under final exp
                    t = ss.curve.add(t, p_pt);
                } else {
                    let num = mod_sub(yp, yt, p);
                    let den = mod_sub(xp, xt, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("xp != xt"), p);
                    f = f.mul(eval_line(xt, yt, lam), p);
                    t = ss.curve.add(t, p_pt);
                }
            }
        }
    }
    let final_exp: u128 = (u128::from(p) * u128::from(p) - 1) / u128::from(r);
    f.pow_u128(final_exp, p)
}

// ============================================================================
// Panel 3: Cold Coordinate CDH Predictors, Cold DDH Distinguishers, & Metrics
// ============================================================================

/// Cold coordinate-algebraic CDH predictor (NO access to discrete logs!).
/// Used both in Panel 3A and as the drop-in broken oracle in Panel 4 (`cold_ec_coord_cdh_maurer_probe`).
pub struct ColdCoordCdhPredictor {
    pub curve: EcCurve,
    pub queries: u64,
}

impl ColdCoordCdhPredictor {
    pub fn new(curve: EcCurve) -> Self {
        Self { curve, queries: 0 }
    }

    pub fn predict_x_prod_lift(&self, a_pt: EcPoint, b_pt: EcPoint) -> EcPoint {
        let (EcPoint::Affine(xa, _), EcPoint::Affine(xb, _)) = (a_pt, b_pt) else {
            return EcPoint::Inf;
        };
        let x_cand = mod_mul(xa, xb, self.curve.p);
        let rhs = mod_add(
            mod_add(
                mod_mul(mod_mul(x_cand, x_cand, self.curve.p), x_cand, self.curve.p),
                mod_mul(self.curve.a, x_cand, self.curve.p),
                self.curve.p,
            ),
            self.curve.b,
            self.curve.p,
        );
        if let Some(y) = tonelli_shanks(rhs, self.curve.p) {
            EcPoint::Affine(x_cand, y)
        } else {
            self.curve.add(a_pt, b_pt)
        }
    }

    pub fn predict_slope_lift(&self, a_pt: EcPoint, b_pt: EcPoint) -> EcPoint {
        let (EcPoint::Affine(xa, ya), EcPoint::Affine(xb, yb)) = (a_pt, b_pt) else {
            return EcPoint::Inf;
        };
        let x_cand = if xa != xb {
            let lam = mod_mul(
                mod_sub(yb, ya, self.curve.p),
                mod_inv(mod_sub(xb, xa, self.curve.p), self.curve.p).unwrap_or(1),
                self.curve.p,
            );
            mod_add(mod_mul(lam, lam, self.curve.p), mod_mul(xa, xb, self.curve.p), self.curve.p)
        } else {
            mod_mul(xa, xb, self.curve.p)
        };
        let rhs = mod_add(
            mod_add(
                mod_mul(mod_mul(x_cand, x_cand, self.curve.p), x_cand, self.curve.p),
                mod_mul(self.curve.a, x_cand, self.curve.p),
                self.curve.p,
            ),
            self.curve.b,
            self.curve.p,
        );
        if let Some(y) = tonelli_shanks(rhs, self.curve.p) {
            EcPoint::Affine(x_cand, y)
        } else {
            self.curve.sub(a_pt, b_pt)
        }
    }
}

impl CdhProvider for ColdCoordCdhPredictor {
    fn cdh(&mut self, p: EcPoint, q: EcPoint) -> EcPoint {
        self.queries += 1;
        self.predict_x_prod_lift(p, q)
    }

    fn queries(&self) -> u64 {
        self.queries
    }
}

/// Solve small dense linear system `A x = b` via Gaussian elimination with partial pivoting.
pub fn solve_linear_system(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for col in 0..n {
        let mut pivot = col;
        for row in (col + 1)..n {
            if a[row][col].abs() > a[pivot][col].abs() {
                pivot = row;
            }
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        let diag = a[col][col];
        if diag.abs() < 1e-12 {
            continue;
        }
        for row in (col + 1)..n {
            let factor = a[row][col] / diag;
            let pivot_row = a[col][col..n].to_vec();
            for (dst, &src) in a[row][col..n].iter_mut().zip(pivot_row.iter()) {
                *dst -= factor * src;
            }
            b[row] -= factor * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= a[i][j] * x[j];
        }
        x[i] = if a[i][i].abs() > 1e-12 {
            s / a[i][i]
        } else {
            0.0
        };
    }
    x
}

/// Ridge-regularized linear regressor on small feature vectors (`lambda = 1e-4`).
pub fn fit_ridge_linear(xs: &[Vec<f64>], ys: &[f64], ridge: f64) -> Vec<f64> {
    let d = xs[0].len();
    let mut xtx = vec![vec![0.0; d]; d];
    let mut xty = vec![0.0; d];
    for (row, &y) in xs.iter().zip(ys.iter()) {
        for i in 0..d {
            xty[i] += row[i] * y;
            for j in 0..d {
                xtx[i][j] += row[i] * row[j];
            }
        }
    }
    for (i, row) in xtx.iter_mut().enumerate() {
        row[i] += ridge;
    }
    solve_linear_system(xtx, xty)
}

pub fn dot(w: &[f64], x: &[f64]) -> f64 {
    w.iter().zip(x.iter()).map(|(a, b)| a * b).sum()
}

/// Exact ROC-AUC via Mann-Whitney U with exact tie averaging.
pub fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = pairs.iter().filter(|&&(_, y)| y == 1).count() as f64;
    let n_neg = pairs.iter().filter(|&&(_, y)| y == 0).count() as f64;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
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
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

/// Exact binary mutual information (in bits) with Miller-Madow bias correction.
pub fn binary_mi_bc(preds: &[u8], labels: &[u8]) -> f64 {
    let n = preds.len() as f64;
    if n <= 1.0 {
        return 0.0;
    }
    let mut c = [[0.0f64; 2]; 2];
    for (&p, &y) in preds.iter().zip(labels.iter()) {
        c[(p & 1) as usize][(y & 1) as usize] += 1.0;
    }
    let mut mi = 0.0;
    let row = [c[0][0] + c[0][1], c[1][0] + c[1][1]];
    let col = [c[0][0] + c[1][0], c[0][1] + c[1][1]];
    for i in 0..2 {
        for j in 0..2 {
            if c[i][j] > 0.0 {
                let pxy = c[i][j] / n;
                let px = row[i] / n;
                let py = col[j] / n;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    // Miller-Madow correction for 2x2 table: (2-1)*(2-1) / (2 * n * ln 2)
    let corr = 1.0 / (2.0 * n * std::f64::consts::LN_2);
    (mi - corr).max(0.0)
}

// ============================================================================
// OLS Log-Log Regression with Exact 95% CI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub r2: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0..=1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11 => 2.201,
        12 => 2.179,
        13 => 2.160,
        14 => 2.145,
        15 => 2.131,
        16 => 2.120,
        17 => 2.110,
        18 => 2.101,
        19 => 2.093,
        20..=25 => 2.069,
        26..=35 => 2.042,
        _ => 1.984,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let lx: Vec<f64> = xs.iter().map(|&v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|&v| v.max(1e-9).log2()).collect();
    let mx = lx.iter().sum::<f64>() / n as f64;
    let my = ly.iter().sum::<f64>() / n as f64;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ly[i] - (slope * lx[i] + intercept);
        sse += err * err;
    }
    let df = n - 2;
    let se_slope = if sxx > 0.0 {
        (sse / (df as f64 * sxx)).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_95(df);
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        0.0
    };
    OlsFit {
        slope,
        intercept,
        ci_low: slope - tc * se_slope,
        ci_high: slope + tc * se_slope,
        r2,
        n,
    }
}

// ============================================================================
// Unit Tests (Strict Mathematical & Parity Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_implicit_field_and_affine_vs_jacobian_parity() {
        let mut rng = SplitMix64::new(1234567);
        let curve = sample_prime_order_curve(13, &mut rng, |_, n| {
            largest_prime_factor(n - 1) > isqrt_u64(n)
        });
        let aux = find_smooth_aux_curve(curve.n, 29, &mut rng);
        let mut oracle = CdhOracle::new(curve);
        let mut imp = ImplicitField::new(curve, &mut oracle);

        // Verify imp_mul, imp_sq, imp_inv, imp_legendre, imp_sqrt
        for a in [2u64, 7, 19, 123, curve.n - 3] {
            let b = (a * 37 + 5) % curve.n;
            let ea = imp.enc(a);
            let eb = imp.enc(b);
            assert_eq!(imp.mul(ea, eb), imp.enc(mod_mul(a, b, curve.n)));
            assert_eq!(imp.sq(ea), imp.enc(mod_mul(a, a, curve.n)));
            let inv_a = imp.inv(ea).expect("nonzero inv");
            assert_eq!(inv_a, imp.enc(mod_inv(a, curve.n).unwrap()));
            let leg = imp.legendre(ea).unwrap();
            assert_eq!(leg, legendre_symbol(a, curve.n));
            if leg == 1 {
                let r = imp.sqrt(ea).expect("qr sqrt");
                assert_eq!(imp.sq(r), ea);
            }
        }

        // Verify affine implicit E_aux addition AND Jacobian implicit E_aux addition vs explicit E_aux
        let p1 = aux.mul(aux.g, 5);
        let p2 = aux.mul(aux.g, 11);
        let p3_exp = aux.add(p1, p2);
        let p4_exp = aux.add(p1, p1);

        let lift_aff = |imp: &mut ImplicitField<'_, CdhOracle>, pt: EcPoint| match pt {
            EcPoint::Inf => None,
            EcPoint::Affine(x, y) => Some((imp.enc(x), imp.enc(y))),
        };
        let l1 = lift_aff(&mut imp, p1);
        let l2 = lift_aff(&mut imp, p2);
        let l3 = imp.aux_affine_add(aux.a, l1, l2);
        let l4 = imp.aux_affine_add(aux.a, l1, l1);
        assert_eq!(l3, lift_aff(&mut imp, p3_exp));
        assert_eq!(l4, lift_aff(&mut imp, p4_exp));

        // Jacobian scalar multiplication match
        let (x1, y1) = match p1 {
            EcPoint::Affine(x, y) => (x, y),
            _ => unreachable!(),
        };
        let j1 = ImpJacPoint::Jac(imp.enc(x1), imp.enc(y1), curve.g);
        let j_mul = imp.jac_mul(aux.a, j1, 17);
        let exp_17 = aux.mul(p1, 17);
        assert_eq!(imp.jac_match_known_table(j_mul, &[exp_17]), Some(0));
    }

    #[test]
    fn test_maurer_wolf_live_recovery_nonsmooth_nm1_np1() {
        let mut rng = SplitMix64::new(7654321);
        let curve = sample_prime_order_curve(14, &mut rng, |_, n| {
            let s = isqrt_u64(n);
            largest_prime_factor(n - 1) > s && largest_prime_factor(n + 1) > s
        });
        let aux = find_smooth_aux_curve(curve.n, 29, &mut rng);
        assert!(is_smooth(aux.n, 29));
        let k_secret = rng.gen_range(2, curve.n - 1);
        let q = curve.mul(curve.g, k_secret);
        let mut oracle = CdhOracle::new(curve);
        let out = solve_maurer_wolf(&curve, &aux, q, &mut oracle, 64);
        assert!(out.solved);
        assert_eq!(out.k_rec, k_secret);
        assert_eq!(curve.mul(curve.g, out.k_rec), q);
    }

    #[test]
    fn test_den_boer_and_sqdh_polarization() {
        let mut rng = SplitMix64::new(9876543);
        let curve = sample_prime_order_curve(14, &mut rng, |_, n| is_smooth(n - 1, 29));
        let prim = find_primitive_root(curve.n);
        let k_secret = rng.gen_range(2, curve.n - 1);
        let q = curve.mul(curve.g, k_secret);
        let mut oracle = CdhOracle::new(curve);
        let out = solve_den_boer(&curve, prim, q, &mut oracle);
        assert!(out.solved);
        assert_eq!(out.k_rec, k_secret);

        // SQDH <-> CDH polarization on 50 triples
        let mut sqdh = SqdhOracle::new(&mut oracle);
        for _ in 0..50 {
            let a = rng.gen_range(1, curve.n);
            let b = rng.gen_range(1, curve.n);
            let pa = curve.mul(curve.g, a);
            let pb = curve.mul(curve.g, b);
            let got = cdh_via_sqdh(&curve, &mut sqdh, pa, pb);
            let expected = curve.mul(curve.g, mod_mul(a, b, curve.n));
            assert_eq!(got, expected);
        }
    }

    #[test]
    fn test_k2_distortion_tate_pairing_ddh_break() {
        let mut rng = SplitMix64::new(424242);
        let ss = sample_supersingular_k2_curve(13, &mut rng);
        let g = ss.curve.g;
        let r = ss.curve.n;
        let e_gg = distortion_tate_pairing(&ss, g, g);
        assert_ne!(e_gg, Fp2::one());
        for _ in 0..20 {
            let a = rng.gen_range(2, r);
            let b = rng.gen_range(2, r);
            let ab = mod_mul(a, b, r);
            let c = if ab + 1 < r { ab + 1 } else { 1 };
            let pa = ss.curve.mul(g, a);
            let pb = ss.curve.mul(g, b);
            let pab = ss.curve.mul(g, ab);
            let pc = ss.curve.mul(g, c);
            assert_eq!(
                distortion_tate_pairing(&ss, pa, pb),
                distortion_tate_pairing(&ss, g, pab)
            );
            assert_ne!(
                distortion_tate_pairing(&ss, pa, pb),
                distortion_tate_pairing(&ss, g, pc)
            );
        }
    }

    #[test]
    fn test_pollard_rho_w16_recovery() {
        let mut rng = SplitMix64::new(555111);
        let curve = sample_prime_order_curve(14, &mut rng, |_, _| true);
        let k_secret = rng.gen_range(2, curve.n - 1);
        let q = curve.mul(curve.g, k_secret);
        let out = solve_pollard_rho_w16(&curve, q, 777);
        assert!(out.solved);
        assert_eq!(out.k_rec, k_secret);
        assert!(out.peak_bytes < 2048);
    }

    #[test]
    fn test_affine_nonrepresentability_equivalence_on_curve() {
        let mut rng = SplitMix64::new(314159);
        let curve = sample_prime_order_curve(12, &mut rng, |_, _| true);
        let a = rng.gen_range(2, curve.n - 1);
        let b = rng.gen_range(2, curve.n - 1);
        let ab = mod_mul(a, b, curve.n);
        let pa = curve.mul(curve.g, a);
        let pb = curve.mul(curve.g, b);
        let pab = curve.mul(curve.g, ab);
        // Verify point-level affine combination == scalar-level mod N congruence
        for c1 in -2i64..=2 {
            for c2 in -2i64..=2 {
                let sc1 = if c1 >= 0 { c1 as u64 } else { curve.n - ((-c1) as u64) };
                let sc2 = if c2 >= 0 { c2 as u64 } else { curve.n - ((-c2) as u64) };
                let c0 = mod_sub(
                    ab,
                    mod_add(mod_mul(sc1, a, curve.n), mod_mul(sc2, b, curve.n), curve.n),
                    curve.n,
                );
                let lhs = curve.add(
                    curve.add(curve.mul(curve.g, c0), curve.mul(pa, sc1)),
                    curve.mul(pb, sc2),
                );
                assert_eq!(lhs, pab);
            }
        }
    }
}
