#![forbid(unsafe_code)]

use std::collections::HashMap;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Basic Modular Arithmetic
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

    pub fn next_range(&mut self, bound: u64) -> u64 {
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

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(m)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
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
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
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

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a % m);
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
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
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

pub fn factorize_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut cnt = 0u32;
    while n.is_multiple_of(2) {
        n /= 2;
        cnt += 1;
    }
    if cnt > 0 {
        out.push((2, cnt));
    }
    let mut f = 3u64;
    while f.saturating_mul(f) <= n {
        if n.is_multiple_of(f) {
            let mut e = 0u32;
            while n.is_multiple_of(f) {
                n /= f;
                e += 1;
            }
            out.push((f, e));
        }
        f += 2;
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn legendre(a: u64, p: u64) -> i32 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = mod_pow(r, (p - 1) / 2, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if legendre(a, p) != 1 {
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
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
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

pub fn crt_pair(a1: u64, m1: u64, a2: u64, m2: u64) -> u64 {
    let inv = mod_inv(m1 % m2, m2).expect("CRT moduli must be coprime");
    let diff = mod_sub(a2 % m2, a1 % m2, m2);
    let k = mod_mul(diff, inv, m2);
    a1 + m1 * k
}

// ============================================================================
// 2. Weil-Hasse Exact Trace-Zero Cardinality Formulas
// ============================================================================

pub fn t3_order_exact(p: u64, t: i64) -> u64 {
    let pi = i128::from(p);
    let ti = i128::from(t);
    let val = pi * pi + (ti - 1) * pi + (ti * ti + ti + 1);
    assert!(val > 0, "T_3 order must be positive");
    val as u64
}

pub fn efp3_order_exact(p: u64, t: i64) -> u128 {
    let pi = i128::from(p);
    let ti = i128::from(t);
    let t3 = ti * ti * ti - 3 * pi * ti;
    let val = pi * pi * pi + 1 - t3;
    assert!(val > 0);
    val as u128
}

pub fn t5_order_exact(p: u64, t: i64) -> u128 {
    let pi = i128::from(p);
    let ti = i128::from(t);
    let c4 = 1i128;
    let c3 = ti - 1;
    let c2 = ti * ti - 2 * ti + 1;
    let c1 = ti * ti * ti - 3 * ti * ti - 2 * ti - 1;
    let c0 = ti * ti * ti * ti + ti * ti * ti + ti * ti + ti + 1;
    let val = (((c4 * pi + c3) * pi + c2) * pi + c1) * pi + c0;
    assert!(val > 0, "T_5 order must be positive");
    val as u128
}

pub fn efp5_order_exact(p: u64, t: i64) -> u128 {
    let pi = i128::from(p);
    let ti = i128::from(t);
    let t2 = ti * ti;
    let t3 = t2 * ti;
    let t5 = t3 * t2 - 5 * pi * t3 + 5 * pi * pi * ti;
    let p5 = pi * pi * pi * pi * pi;
    let val = p5 + 1 - t5;
    assert!(val > 0);
    val as u128
}

// ============================================================================
// 3. Prime-Field Elliptic Curve E(F_p)
// ============================================================================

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
        let t1 = mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p);
        let t2 = mod_mul(27, mod_mul(b, b, p), p);
        if mod_add(t1, t2, p) == 0 {
            return None;
        }
        Some(Self { p, a, b })
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Aff(x, y) => mod_mul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Aff(x, y) => PointFp::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        match (p1, p2) {
            (PointFp::Inf, q) => q,
            (p, PointFp::Inf) => p,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return PointFp::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("nonzero 2y"), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    PointFp::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("distinct x"), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    PointFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: PointFp) -> PointFp {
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
        loop {
            let x = rng.next_range(self.p);
            let r = self.rhs(x);
            if let Some(y) = sqrt_mod_p(r, self.p) {
                let y = if rng.next_u64() & 1 == 1 {
                    mod_neg(y, self.p)
                } else {
                    y
                };
                return PointFp::Aff(x, y);
            }
        }
    }

    pub fn order_exhaustive(&self) -> u64 {
        let mut n = 1u64;
        for x in 0..self.p {
            let l = legendre(self.rhs(x), self.p);
            n = (n as i64 + 1 + i64::from(l)) as u64;
        }
        n
    }

    /// Exact group order via Hasse-interval BSGS (with twist/multi-point disambiguation).
    pub fn order_exact(&self) -> u64 {
        if self.p <= 4096 {
            return self.order_exhaustive();
        }
        let two_sqrt = ((self.p as f64).sqrt() * 2.0).floor() as u64 + 1;
        let lo = self.p + 1 - two_sqrt;
        let hi = self.p + 1 + two_sqrt;
        let width = hi - lo + 1;
        let m = ((width as f64).sqrt().ceil() as u64).max(1);

        let mut rng = SplitMix64::new(self.p ^ (self.a << 17) ^ (self.b << 33) ^ 0x51a7_9911);
        let mut candidates: Vec<u64> = Vec::new();
        for trial in 0..24 {
            let pt = self.random_point(&mut rng);
            if pt == PointFp::Inf {
                continue;
            }
            if trial == 0 || candidates.is_empty() {
                let mut table: HashMap<PointFp, u64> = HashMap::with_capacity(m as usize + 2);
                let mut cur = PointFp::Inf;
                for j in 0..m {
                    table.entry(cur).or_insert(j);
                    cur = self.add(cur, pt);
                }
                let m_pt = cur;
                let neg_m_pt = self.neg(m_pt);
                let mut giant = self.scalar_mul(lo, pt);
                let steps = width / m + 2;
                let mut found = Vec::new();
                for i in 0..=steps {
                    let target = self.neg(giant);
                    if let Some(&j) = table.get(&target) {
                        let cand = lo + i * m + j;
                        if cand >= lo && cand <= hi && self.scalar_mul(cand, pt) == PointFp::Inf {
                            found.push(cand);
                        }
                    }
                    giant = self.add(giant, neg_m_pt);
                }
                // Wait: giant started at lo*pt, we want (lo + i*m + j)*pt = Inf <=> j*pt = -(lo + i*m)*pt
                // Above subtracted m*pt instead of adding; fix by adding m_pt:
                found.clear();
                let mut giant = self.scalar_mul(lo, pt);
                for i in 0..=steps {
                    let target = self.neg(giant);
                    if let Some(&j) = table.get(&target) {
                        let cand = lo + i * m + j;
                        if cand >= lo && cand <= hi && self.scalar_mul(cand, pt) == PointFp::Inf {
                            found.push(cand);
                        }
                    }
                    giant = self.add(giant, m_pt);
                }
                // Also handle multiples of point order in [lo, hi]
                if !found.is_empty() {
                    let mut min_ord = found[0];
                    for &c in &found {
                        if c < min_ord {
                            min_ord = c;
                        }
                    }
                    // Extract exact order of pt from min_ord
                    let mut ord = min_ord;
                    for (qf, _) in factorize_u64(ord) {
                        while ord.is_multiple_of(qf) && self.scalar_mul(ord / qf, pt) == PointFp::Inf
                        {
                            ord /= qf;
                        }
                    }
                    let start = lo.div_ceil(ord) * ord;
                    let mut c = start;
                    while c <= hi {
                        candidates.push(c);
                        c += ord;
                    }
                }
            } else {
                candidates.retain(|&c| self.scalar_mul(c, pt) == PointFp::Inf);
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback if curve has non-cyclic / small-exponent structure: exhaustive
        self.order_exhaustive()
    }
}

/// W=16 negation-map distinguished-point Pollard rho on prime-order E(F_p).
pub fn pollard_rho_fp_w16_neg(
    curve: &CurveFp,
    g: PointFp,
    q: PointFp,
    order: u64,
    seed: u64,
) -> (u64, u64, u64) {
    let mut rng = SplitMix64::new(seed);
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_p = [PointFp::Inf; 16];
    for j in 0..16 {
        step_a[j] = rng.next_range(order - 1) + 1;
        step_b[j] = rng.next_range(order - 1) + 1;
        step_p[j] = curve.add(curve.scalar_mul(step_a[j], g), curve.scalar_mul(step_b[j], q));
    }

    let canon = |pt: PointFp, a: u64, b: u64| -> (PointFp, u64, u64) {
        match pt {
            PointFp::Inf => (PointFp::Inf, a, b),
            PointFp::Aff(x, y) => {
                let ny = mod_neg(y, curve.p);
                if ny < y {
                    (PointFp::Aff(x, ny), mod_neg(a, order), mod_neg(b, order))
                } else {
                    (pt, a, b)
                }
            }
        }
    };

    let sqrt_n = (order as f64).sqrt();
    let dp_bits = ((sqrt_n / 16.0).log2().floor() as i32).clamp(1, 14) as u32;
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = (1u64 << dp_bits) * 20;

    let mut dp_table: HashMap<PointFp, (u64, u64)> = HashMap::new();
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut a = rng.next_range(order - 1) + 1;
        let mut b = rng.next_range(order - 1) + 1;
        let pt0 = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, q));
        let (mut cur, na, nb) = canon(pt0, a, b);
        a = na;
        b = nb;

        for _ in 0..max_trail {
            let x_val = match cur {
                PointFp::Inf => 0,
                PointFp::Aff(x, _) => x,
            };
            let h = (x_val.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 52) as usize & 15;
            let nxt = curve.add(cur, step_p[h]);
            total_ops += 1;
            let (ncur, na, nb) = canon(
                nxt,
                mod_add(a, step_a[h], order),
                mod_add(b, step_b[h], order),
            );
            // Wiener-Zuccherato deterministic 2-cycle escape (100% Markov: depends only on cur)
            let nx_val = match ncur {
                PointFp::Inf => 0,
                PointFp::Aff(x, _) => x,
            };
            let h2 = (nx_val.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 52) as usize & 15;
            if h2 == h {
                let dbl = curve.add(cur, cur);
                total_ops += 1;
                let (dcur, da, db) = canon(dbl, mod_add(a, a, order), mod_add(b, b, order));
                cur = dcur;
                a = da;
                b = db;
            } else {
                cur = ncur;
                a = na;
                b = nb;
            }

            let is_dp = match cur {
                PointFp::Inf => true,
                PointFp::Aff(x, _) => (x & dp_mask) == 0,
            };
            if is_dp {
                if let Some(&(oa, ob)) = dp_table.get(&cur) {
                    let db = mod_sub(b, ob, order);
                    if db != 0 {
                        let da = mod_sub(oa, a, order);
                        let inv_db = mod_inv(db, order).expect("prime order");
                        let k = mod_mul(da, inv_db, order);
                        assert_eq!(curve.scalar_mul(k, g), q, "Fp rho verification failed");
                        return (k, total_ops, restarts);
                    }
                    // Self-collision; restart trail
                    restarts += 1;
                    break;
                } else {
                    dp_table.insert(cur, (a, b));
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 4. Cubic Extension Field F_{p^3} = F_p[u] / (u^3 + c1*u + c0) & E(F_{p^3})
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp3 {
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

impl Fp3 {
    pub const ZERO: Self = Self { c0: 0, c1: 0, c2: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0, c2: 0 };

    pub fn from_fp(x: u64) -> Self {
        Self { c0: x, c1: 0, c2: 0 }
    }

    pub fn is_zero(&self) -> bool {
        self.c0 == 0 && self.c1 == 0 && self.c2 == 0
    }

    pub fn is_in_fp(&self) -> bool {
        self.c1 == 0 && self.c2 == 0
    }
}

#[derive(Clone, Debug)]
pub struct Fp3Field {
    pub p: u64,
    pub c1: u64,
    pub c0: u64,
    pub u_p: Fp3,
    pub u2_p: Fp3,
}

impl Fp3Field {
    /// Find an explicit irreducible cubic u^3 + c1*u + c0 over F_p in O(log p) per candidate.
    pub fn find_irreducible(p: u64) -> Self {
        let c1_candidates: &[u64] = if p % 3 == 1 { &[0, 1, 2, 3] } else { &[1, 2, 3] };
        for &c1_try in c1_candidates {
            for c0_try in 1..p {
                if c1_try == 0 {
                    // u^3 + c0 is irreducible iff (-c0)^((p-1)/3) != 1 mod p
                    let neg_c0 = mod_neg(c0_try, p);
                    if mod_pow(neg_c0, (p - 1) / 3, p) != 1 {
                        return Self::new(p, 0, c0_try);
                    }
                    continue;
                }
                let f3 = [c0_try, c1_try, 0, 1];
                let mut xp = poly_pow_x_mod(p, &f3, p);
                if xp.len() < 2 {
                    xp.resize(2, 0);
                }
                xp[1] = mod_sub(xp[1], 1, p);
                poly_trim(&mut xp);
                if poly_gcd(&f3, &xp, p).len() == 1 {
                    return Self::new(p, c1_try, c0_try);
                }
            }
        }
        panic!("No irreducible cubic found over F_{p}");
    }

    pub fn new(p: u64, c1: u64, c0: u64) -> Self {
        let mut field = Self {
            p,
            c1: c1 % p,
            c0: c0 % p,
            u_p: Fp3::ZERO,
            u2_p: Fp3::ZERO,
        };
        let u = Fp3 { c0: 0, c1: 1, c2: 0 };
        let u_p = field.pow_u128(u, u128::from(p));
        let u2_p = field.mul(u_p, u_p);
        field.u_p = u_p;
        field.u2_p = u2_p;
        field
    }

    #[inline]
    pub fn add(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c0: mod_add(a.c0, b.c0, self.p),
            c1: mod_add(a.c1, b.c1, self.p),
            c2: mod_add(a.c2, b.c2, self.p),
        }
    }

    #[inline]
    pub fn sub(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c0: mod_sub(a.c0, b.c0, self.p),
            c1: mod_sub(a.c1, b.c1, self.p),
            c2: mod_sub(a.c2, b.c2, self.p),
        }
    }

    #[inline]
    pub fn neg(&self, a: Fp3) -> Fp3 {
        Fp3 {
            c0: mod_neg(a.c0, self.p),
            c1: mod_neg(a.c1, self.p),
            c2: mod_neg(a.c2, self.p),
        }
    }

    #[inline]
    pub fn scale(&self, s: u64, a: Fp3) -> Fp3 {
        Fp3 {
            c0: mod_mul(s, a.c0, self.p),
            c1: mod_mul(s, a.c1, self.p),
            c2: mod_mul(s, a.c2, self.p),
        }
    }

    pub fn mul(&self, a: Fp3, b: Fp3) -> Fp3 {
        let p = self.p;
        // (a0 + a1 u + a2 u^2)(b0 + b1 u + b2 u^2) mod (u^3 + c1 u + c0)
        // u^3 = -c1 u - c0
        // u^4 = -c1 u^2 - c0 u
        let d0 = mod_mul(a.c0, b.c0, p);
        let d1 = mod_add(mod_mul(a.c0, b.c1, p), mod_mul(a.c1, b.c0, p), p);
        let d2 = mod_add(
            mod_add(mod_mul(a.c0, b.c2, p), mod_mul(a.c1, b.c1, p), p),
            mod_mul(a.c2, b.c0, p),
            p,
        );
        let d3 = mod_add(mod_mul(a.c1, b.c2, p), mod_mul(a.c2, b.c1, p), p);
        let d4 = mod_mul(a.c2, b.c2, p);

        let r0 = mod_sub(d0, mod_mul(d3, self.c0, p), p);
        let r1 = mod_sub(
            mod_sub(d1, mod_mul(d3, self.c1, p), p),
            mod_mul(d4, self.c0, p),
            p,
        );
        let r2 = mod_sub(d2, mod_mul(d4, self.c1, p), p);
        Fp3 { c0: r0, c1: r1, c2: r2 }
    }

    #[inline]
    pub fn frob(&self, a: Fp3) -> Fp3 {
        // pi(a0 + a1 u + a2 u^2) = a0 + a1 u_p + a2 u2_p
        let p = self.p;
        Fp3 {
            c0: mod_add(
                mod_add(a.c0, mod_mul(a.c1, self.u_p.c0, p), p),
                mod_mul(a.c2, self.u2_p.c0, p),
                p,
            ),
            c1: mod_add(
                mod_mul(a.c1, self.u_p.c1, p),
                mod_mul(a.c2, self.u2_p.c1, p),
                p,
            ),
            c2: mod_add(
                mod_mul(a.c1, self.u_p.c2, p),
                mod_mul(a.c2, self.u2_p.c2, p),
                p,
            ),
        }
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

    pub fn inv(&self, a: Fp3) -> Option<Fp3> {
        if a.is_zero() {
            return None;
        }
        let a_p = self.frob(a);
        let a_p2 = self.frob(a_p);
        let adj = self.mul(a_p, a_p2);
        let norm = self.mul(a, adj);
        debug_assert!(norm.is_in_fp());
        let inv_n = mod_inv(norm.c0, self.p)?;
        Some(self.scale(inv_n, adj))
    }

    pub fn sqrt(&self, a: Fp3) -> Option<Fp3> {
        if a.is_zero() {
            return Some(Fp3::ZERO);
        }
        let q = u128::from(self.p) * u128::from(self.p) * u128::from(self.p);
        let chi = self.pow_u128(a, (q - 1) / 2);
        if chi != Fp3::ONE {
            return None;
        }
        if q % 4 == 3 {
            return Some(self.pow_u128(a, (q + 1) / 4));
        }
        let mut q_odd = q - 1;
        let mut s = 0u32;
        while q_odd.is_multiple_of(2) {
            q_odd >>= 1;
            s += 1;
        }
        // Find a QNR in F_p (since gcd(2, 3) = 1, any QNR in F_p is a QNR in F_{p^3}!)
        let mut z_fp = 2u64;
        while legendre(z_fp, self.p) != -1 {
            z_fp += 1;
        }
        let z = Fp3::from_fp(z_fp);
        let mut m = s;
        let mut c = self.pow_u128(z, q_odd);
        let mut t = self.pow_u128(a, q_odd);
        let mut r = self.pow_u128(a, q_odd.div_ceil(2));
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum PointFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

#[derive(Clone, Debug)]
pub struct CurveFp3 {
    pub field: Fp3Field,
    pub a: u64,
    pub b: u64,
}

impl CurveFp3 {
    pub fn new(field: Fp3Field, a: u64, b: u64) -> Self {
        let p = field.p;
        Self { field, a: a % p, b: b % p }
    }

    pub fn lift_fp(&self, pt: PointFp) -> PointFp3 {
        match pt {
            PointFp::Inf => PointFp3::Inf,
            PointFp::Aff(x, y) => PointFp3::Aff(Fp3::from_fp(x), Fp3::from_fp(y)),
        }
    }

    pub fn rhs(&self, x: Fp3) -> Fp3 {
        let x2 = self.field.mul(x, x);
        let x3 = self.field.mul(x2, x);
        let ax = self.field.scale(self.a, x);
        self.field.add(self.field.add(x3, ax), Fp3::from_fp(self.b))
    }

    pub fn is_on_curve(&self, pt: PointFp3) -> bool {
        match pt {
            PointFp3::Inf => true,
            PointFp3::Aff(x, y) => self.field.mul(y, y) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: PointFp3) -> PointFp3 {
        match pt {
            PointFp3::Inf => PointFp3::Inf,
            PointFp3::Aff(x, y) => PointFp3::Aff(x, self.field.neg(y)),
        }
    }

    pub fn frob(&self, pt: PointFp3) -> PointFp3 {
        match pt {
            PointFp3::Inf => PointFp3::Inf,
            PointFp3::Aff(x, y) => PointFp3::Aff(self.field.frob(x), self.field.frob(y)),
        }
    }

    pub fn add(&self, p1: PointFp3, p2: PointFp3) -> PointFp3 {
        match (p1, p2) {
            (PointFp3::Inf, q) => q,
            (p, PointFp3::Inf) => p,
            (PointFp3::Aff(x1, y1), PointFp3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.field.add(y1, y2).is_zero() {
                        return PointFp3::Inf;
                    }
                    let num = self.field.add(
                        self.field.scale(3, self.field.mul(x1, x1)),
                        Fp3::from_fp(self.a),
                    );
                    let den = self.field.scale(2, y1);
                    let lam = self.field.mul(num, self.field.inv(den).expect("nonzero 2y"));
                    let x3 = self.field.sub(self.field.sub(self.field.mul(lam, lam), x1), x2);
                    let y3 = self.field.sub(self.field.mul(lam, self.field.sub(x1, x3)), y1);
                    PointFp3::Aff(x3, y3)
                } else {
                    let num = self.field.sub(y2, y1);
                    let den = self.field.sub(x2, x1);
                    let lam = self.field.mul(num, self.field.inv(den).expect("distinct x"));
                    let x3 = self.field.sub(self.field.sub(self.field.mul(lam, lam), x1), x2);
                    let y3 = self.field.sub(self.field.mul(lam, self.field.sub(x1, x3)), y1);
                    PointFp3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul_u128(&self, mut k: u128, mut base: PointFp3) -> PointFp3 {
        let mut acc = PointFp3::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn trace3(&self, pt: PointFp3) -> PointFp3 {
        let p1 = self.frob(pt);
        let p2 = self.frob(p1);
        self.add(self.add(pt, p1), p2)
    }

    pub fn proj_t3(&self, pt: PointFp3) -> PointFp3 {
        let three_p = self.add(self.add(pt, pt), pt);
        let tr = self.trace3(pt);
        self.add(three_p, self.neg(tr))
    }

    pub fn split_orthogonal(&self, pt: PointFp3, n_fp: u64) -> (PointFp3, PointFp3) {
        let inv3 = mod_inv(3 % n_fp, n_fp).expect("3 coprime to N");
        let tr = self.trace3(pt);
        let p_fp = self.scalar_mul_u128(u128::from(inv3), tr);
        let p_t3 = self.add(pt, self.neg(p_fp));
        (p_fp, p_t3)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp3 {
        let p = self.field.p;
        loop {
            let x = Fp3 {
                c0: rng.next_range(p),
                c1: rng.next_range(p),
                c2: rng.next_range(p),
            };
            let r = self.rhs(x);
            if let Some(y) = self.field.sqrt(r) {
                let y = if rng.next_u64() & 1 == 1 {
                    self.field.neg(y)
                } else {
                    y
                };
                return PointFp3::Aff(x, y);
            }
        }
    }

    /// Evaluate S_3(x1, x2, x3) in F_{p^3}.
    pub fn semaev_s3(&self, x1: Fp3, x2: Fp3, x3: Fp3) -> Fp3 {
        let f = &self.field;
        let dx = f.sub(x1, x2);
        let dx2 = f.mul(dx, dx);
        let t1 = f.mul(dx2, f.mul(x3, x3));

        let s12 = f.add(x1, x2);
        let p12 = f.mul(x1, x2);
        let a_el = Fp3::from_fp(self.a);
        let b2_el = Fp3::from_fp(mod_mul(2, self.b, f.p));
        let mid = f.add(f.mul(s12, f.add(p12, a_el)), b2_el);
        let t2 = f.scale(mod_neg(2 % f.p, f.p), f.mul(mid, x3));

        let pma = f.sub(p12, a_el);
        let t3 = f.sub(f.mul(pma, pma), f.scale(mod_mul(4, self.b, f.p), s12));
        f.add(f.add(t1, t2), t3)
    }

    /// Check symmetric Frey-Lange compression identity on T_3(E) \ {O}:
    /// returns (s3_zero, symmetric_in_fp, compression_eq_zero, (e1, e2, e3)).
    pub fn check_t3_s3_compression(&self, pt: PointFp3) -> (bool, bool, bool, (u64, u64, u64)) {
        let x1 = match pt {
            PointFp3::Inf => return (true, true, true, (0, 0, 0)),
            PointFp3::Aff(x, _) => x,
        };
        let f = &self.field;
        let x2 = f.frob(x1);
        let x3 = f.frob(x2);
        let s3_val = self.semaev_s3(x1, x2, x3);

        let e1 = f.add(f.add(x1, x2), x3);
        let e2 = f.add(f.add(f.mul(x1, x2), f.mul(x1, x3)), f.mul(x2, x3));
        let e3 = f.mul(f.mul(x1, x2), x3);
        let in_fp = e1.is_in_fp() && e2.is_in_fp() && e3.is_in_fp();

        let p = f.p;
        let e1v = e1.c0;
        let e2v = e2.c0;
        let e3v = e3.c0;
        // e2^2 - 4*e1*e3 - 2*a*e2 - 4*b*e1 + a^2 == 0 (mod p)
        let lhs = mod_add(
            mod_sub(
                mod_sub(
                    mod_sub(
                        mod_mul(e2v, e2v, p),
                        mod_mul(4 % p, mod_mul(e1v, e3v, p), p),
                        p,
                    ),
                    mod_mul(mod_mul(2 % p, self.a, p), e2v, p),
                    p,
                ),
                mod_mul(mod_mul(4 % p, self.b, p), e1v, p),
                p,
            ),
            mod_mul(self.a, self.a, p),
            p,
        );
        (s3_val.is_zero(), in_fp, lhs == 0, (e1v, e2v, e3v))
    }

    /// Exact O(1) cubic Weil-restriction S_3(c1*u, c2*u, x_S) = 0 solver over F_p.
    /// Returns all unordered pairs (c1, c2) in F_p^2 (c1 <= c2) that satisfy S_3(c1*u, c2*u, x_S) = 0.
    pub fn solve_s3_line_cubic(&self, x_s: Fp3) -> Vec<(u64, u64)> {
        let f = &self.field;
        let p = f.p;
        let u = Fp3 { c0: 0, c1: 1, c2: 0 };
        let u2 = f.mul(u, u);
        let u3 = f.mul(u2, u);
        let u4 = f.mul(u3, u);
        let xs2 = f.mul(x_s, x_s);

        // A*s^2 + B*s*q + C*q^2 + D*s + E*q + F = 0
        let ca = f.mul(u2, xs2);
        let cb = f.scale(mod_neg(2 % p, p), f.mul(u3, x_s));
        let cc = u4;
        let cd = f.sub(
            f.scale(mod_neg(mod_mul(2 % p, self.a, p), p), f.mul(u, x_s)),
            f.scale(mod_mul(4 % p, self.b, p), u),
        );
        let ce = f.sub(
            f.scale(mod_neg(4 % p, p), f.mul(u2, xs2)),
            f.scale(mod_mul(2 % p, self.a, p), u2),
        );
        let cf = f.sub(
            Fp3::from_fp(mod_mul(self.a, self.a, p)),
            f.scale(mod_mul(4 % p, self.b, p), x_s),
        );

        let comp = |v: Fp3, idx: usize| -> u64 {
            match idx {
                0 => v.c0,
                1 => v.c1,
                _ => v.c2,
            }
        };

        // Pick a pivot component where C[piv] != 0 to eliminate q^2 from the other two components.
        let piv = (0..3).find(|&i| comp(cc, i) != 0).unwrap_or(0);
        let others: Vec<usize> = (0..3).filter(|&i| i != piv).collect();
        let cp = comp(cc, piv);

        // Build two equations linear in q: (p_k*s + r_k)*q + (al_k*s^2 + be_k*s + ga_k) = 0
        let make_lin = |idx: usize| -> (u64, u64, u64, u64, u64) {
            let ci = comp(cc, idx);
            let sub_elim = |v: Fp3| -> u64 {
                mod_sub(mod_mul(cp, comp(v, idx), p), mod_mul(ci, comp(v, piv), p), p)
            };
            (
                sub_elim(cb), // p_k (coeff of s*q)
                sub_elim(ce), // r_k (coeff of q)
                sub_elim(ca), // al_k (coeff of s^2)
                sub_elim(cd), // be_k (coeff of s)
                sub_elim(cf), // ga_k (const)
            )
        };
        let (p1, r1, al1, be1, ga1) = make_lin(others[0]);
        let (p2, r2, al2, be2, ga2) = make_lin(others[1]);

        // Cross-multiply to eliminate q:
        // (p2*s + r2)*(al1*s^2 + be1*s + ga1) - (p1*s + r1)*(al2*s^2 + be2*s + ga2) = 0
        let d3 = mod_sub(mod_mul(p2, al1, p), mod_mul(p1, al2, p), p);
        let d2 = mod_sub(
            mod_add(mod_mul(p2, be1, p), mod_mul(r2, al1, p), p),
            mod_add(mod_mul(p1, be2, p), mod_mul(r1, al2, p), p),
            p,
        );
        let d1 = mod_sub(
            mod_add(mod_mul(p2, ga1, p), mod_mul(r2, be1, p), p),
            mod_add(mod_mul(p1, ga2, p), mod_mul(r1, be2, p), p),
            p,
        );
        let d0 = mod_sub(mod_mul(r2, ga1, p), mod_mul(r1, ga2, p), p);

        let roots_s = find_poly_roots_deg3([d0, d1, d2, d3], p);
        let mut pairs = Vec::new();
        for s in roots_s {
            // Recover q from whichever linear equation has nonzero denominator
            let den1 = mod_add(mod_mul(p1, s, p), r1, p);
            let den2 = mod_add(mod_mul(p2, s, p), r2, p);
            let q_opt = if den1 != 0 {
                let num = mod_add(
                    mod_add(mod_mul(al1, mod_mul(s, s, p), p), mod_mul(be1, s, p), p),
                    ga1,
                    p,
                );
                Some(mod_mul(mod_neg(num, p), mod_inv(den1, p).expect("nz"), p))
            } else if den2 != 0 {
                let num = mod_add(
                    mod_add(mod_mul(al2, mod_mul(s, s, p), p), mod_mul(be2, s, p), p),
                    ga2,
                    p,
                );
                Some(mod_mul(mod_neg(num, p), mod_inv(den2, p).expect("nz"), p))
            } else {
                None
            };
            let Some(q) = q_opt else { continue };
            // Verify full equation in F_{p^3}
            let s2 = mod_mul(s, s, p);
            let sq = mod_mul(s, q, p);
            let q2 = mod_mul(q, q, p);
            let check = f.add(
                f.add(f.scale(s2, ca), f.scale(sq, cb)),
                f.add(f.scale(q2, cc), f.add(f.scale(s, cd), f.add(f.scale(q, ce), cf))),
            );
            if !check.is_zero() {
                continue;
            }
            // Solve T^2 - s*T + q = 0 in F_p
            let disc = mod_sub(s2, mod_mul(4 % p, q, p), p);
            if let Some(rt) = sqrt_mod_p(disc, p) {
                let inv2 = mod_inv(2, p).expect("odd p");
                let c1 = mod_mul(mod_add(s, rt, p), inv2, p);
                let c2 = mod_mul(mod_sub(s, rt, p), inv2, p);
                let pair = if c1 <= c2 { (c1, c2) } else { (c2, c1) };
                if !pairs.contains(&pair) {
                    pairs.push(pair);
                }
            }
        }
        pairs
    }
}

/// Find all roots in F_p of a polynomial c0 + c1*x + c2*x^2 + c3*x^3 mod p via Cantor-Zassenhaus.
pub fn find_poly_roots_deg3(coeffs: [u64; 4], p: u64) -> Vec<u64> {
    let mut poly = coeffs.to_vec();
    poly_trim(&mut poly);
    if poly.is_empty() {
        return Vec::new();
    }
    if poly.len() == 1 {
        return Vec::new();
    }
    // Compute g(x) = gcd(x^p - x, poly(x))
    let xp = poly_pow_x_mod(p, &poly, p);
    let mut xpmx = xp;
    if xpmx.len() < 2 {
        xpmx.resize(2, 0);
    }
    xpmx[1] = mod_sub(xpmx[1], 1, p);
    poly_trim(&mut xpmx);
    let g = poly_gcd(&poly, &xpmx, p);
    let mut roots = Vec::new();
    let mut rng = SplitMix64::new(p ^ 0xa5a5_1337 ^ coeffs[0]);
    poly_split_roots(&g, p, &mut rng, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    roots
}

fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn poly_monic(a: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    if let Some(&lc) = r.last() {
        let inv = mod_inv(lc, p).expect("nonzero lc");
        for c in &mut r {
            *c = mod_mul(*c, inv, p);
        }
    }
    r
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] = mod_add(out[i + j], mod_mul(ai, bj, p), p);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut d = b.to_vec();
    poly_trim(&mut d);
    if d.is_empty() {
        panic!("poly_rem by zero");
    }
    let deg_d = d.len() - 1;
    let inv_lc = mod_inv(d[deg_d], p).expect("nonzero lc");
    while r.len() >= d.len() {
        let shift = r.len() - d.len();
        let factor = mod_mul(*r.last().expect("nonempty"), inv_lc, p);
        for (i, &di) in d.iter().enumerate() {
            r[shift + i] = mod_sub(r[shift + i], mod_mul(factor, di, p), p);
        }
        poly_trim(&mut r);
    }
    r
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim(&mut x);
    poly_trim(&mut y);
    while !y.is_empty() {
        let r = poly_rem(&x, &y, p);
        x = y;
        y = r;
    }
    poly_monic(&x, p)
}

pub fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = poly_rem(base, modulus, p);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = poly_rem(&poly_mul(&acc, &b, p), modulus, p);
        }
        b = poly_rem(&poly_mul(&b, &b, p), modulus, p);
        exp >>= 1;
    }
    acc
}

pub fn poly_pow_x_mod(exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    poly_pow_mod(&[0, 1], exp, modulus, p)
}

fn poly_split_roots(f: &[u64], p: u64, rng: &mut SplitMix64, out: &mut Vec<u64>) {
    if f.len() <= 1 {
        return;
    }
    if f.len() == 2 {
        let inv = mod_inv(f[1], p).expect("nz");
        out.push(mod_mul(mod_neg(f[0], p), inv, p));
        return;
    }
    if f.len() == 3 {
        // Monic quadratic x^2 + b*x + c = 0
        let m = poly_monic(f, p);
        let b = m[1];
        let c = m[0];
        let disc = mod_sub(mod_mul(b, b, p), mod_mul(4 % p, c, p), p);
        if let Some(rt) = sqrt_mod_p(disc, p) {
            let inv2 = mod_inv(2, p).expect("odd p");
            out.push(mod_mul(mod_sub(rt, b, p), inv2, p));
            out.push(mod_mul(mod_sub(mod_neg(rt, p), b, p), inv2, p));
        }
        return;
    }
    // Degree 3 split via (x + a)^((p-1)/2) - 1
    loop {
        let a = rng.next_range(p);
        let mut h = poly_pow_mod(&[a, 1], (p - 1) / 2, f, p);
        if h.is_empty() {
            h.push(mod_neg(1, p));
        } else {
            h[0] = mod_sub(h[0], 1, p);
        }
        poly_trim(&mut h);
        let g = poly_gcd(f, &h, p);
        if g.len() > 1 && g.len() < f.len() {
            // Compute f / g via exact division
            let mut rem = f.to_vec();
            let mut q = vec![0u64; f.len() - g.len() + 1];
            let deg_g = g.len() - 1;
            let inv_lc = mod_inv(g[deg_g], p).expect("nz");
            while rem.len() >= g.len() {
                let shift = rem.len() - g.len();
                let fac = mod_mul(*rem.last().expect("ne"), inv_lc, p);
                q[shift] = fac;
                for (i, &gi) in g.iter().enumerate() {
                    rem[shift + i] = mod_sub(rem[shift + i], mod_mul(fac, gi, p), p);
                }
                poly_trim(&mut rem);
            }
            poly_trim(&mut q);
            poly_split_roots(&g, p, rng, out);
            poly_split_roots(&q, p, rng, out);
            return;
        }
    }
}

// ============================================================================
// 5. Frobenius Eigenvalue & Canonical 6-Fold Orbit on T_3(E)
// ============================================================================

/// Find exact Frobenius eigenvalue lambda_pi mod r such that pi(G) = [lambda_pi]G.
pub fn find_frobenius_eigenvalue_t3(curve: &CurveFp3, g: PointFp3, r: u64) -> u64 {
    // Solve x^2 + x + 1 = 0 (mod r)
    let disc = mod_sub(1, 4 % r, r);
    let rt = sqrt_mod_p(disc, r).expect("r = 1 mod 3 has sqrt(-3)");
    let inv2 = mod_inv(2, r).expect("odd r");
    let lam1 = mod_mul(mod_sub(rt, 1, r), inv2, r);
    let lam2 = mod_mul(mod_sub(mod_neg(rt, r), 1, r), inv2, r);
    let pi_g = curve.frob(g);
    if curve.scalar_mul_u128(u128::from(lam1), g) == pi_g {
        lam1
    } else {
        assert_eq!(
            curve.scalar_mul_u128(u128::from(lam2), g),
            pi_g,
            "Frobenius eigenvalue mismatch on T_3"
        );
        lam2
    }
}

/// Canonicalize P in T_3(E) under <-1, pi> (6-element orbit).
/// Returns (canon_point, multiplier_mod_r) where canon_point = [multiplier]P.
pub fn canonicalize_t3_orbit(
    curve: &CurveFp3,
    pt: PointFp3,
    lam_pi: u64,
    r: u64,
) -> (PointFp3, u64) {
    if pt == PointFp3::Inf {
        return (PointFp3::Inf, 1);
    }
    let p1 = curve.frob(pt);
    let p2 = curve.frob(p1);
    let lam2 = mod_mul(lam_pi, lam_pi, r);
    let cands = [
        (pt, 1u64),
        (curve.neg(pt), mod_neg(1, r)),
        (p1, lam_pi),
        (curve.neg(p1), mod_neg(lam_pi, r)),
        (p2, lam2),
        (curve.neg(p2), mod_neg(lam2, r)),
    ];
    let mut best = cands[0];
    for &c in &cands[1..] {
        if c.0 < best.0 {
            best = c;
        }
    }
    best
}

fn hash_point_fp3(pt: PointFp3) -> u64 {
    match pt {
        PointFp3::Inf => 0,
        PointFp3::Aff(x, y) => {
            let mut h = x.c0.wrapping_mul(0x9e37_79b9_7f4a_7c15);
            h ^= x.c1.wrapping_mul(0xbf58_476d_1ce4_e5b9);
            h ^= x.c2.wrapping_mul(0x94d0_49bb_1331_11eb);
            h ^= y.c0.wrapping_mul(0x517c_c1b7_2722_0a95);
            h ^ (h >> 32)
        }
    }
}

/// Distinguished-point W=16 Pollard rho on a prime-order subgroup of E(F_{p^3}) (bare OR <-1, pi> quotient).
pub fn pollard_rho_fp3_dp(
    curve: &CurveFp3,
    g: PointFp3,
    q: PointFp3,
    order: u64,
    frob_lam: Option<u64>,
    seed: u64,
) -> (u64, u64, u64) {
    let mut rng = SplitMix64::new(seed);
    let w = 16usize;
    let mut step_a = vec![0u64; w];
    let mut step_b = vec![0u64; w];
    let mut step_p = vec![PointFp3::Inf; w];
    for j in 0..w {
        step_a[j] = rng.next_range(order - 1) + 1;
        step_b[j] = rng.next_range(order - 1) + 1;
        step_p[j] = curve.add(
            curve.scalar_mul_u128(u128::from(step_a[j]), g),
            curve.scalar_mul_u128(u128::from(step_b[j]), q),
        );
    }

    let eff_n = if frob_lam.is_some() {
        (order as f64) / 6.0
    } else {
        order as f64
    };
    let sqrt_n = eff_n.sqrt();
    let dp_bits = ((sqrt_n / 18.0).log2().floor() as i32).clamp(1, 14) as u32;
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = (1u64 << dp_bits) * 16 + 32;

    let mut dp_table: HashMap<PointFp3, (u64, u64)> = HashMap::new();
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut a = rng.next_range(order - 1) + 1;
        let mut b = rng.next_range(order - 1) + 1;
        let mut cur = curve.add(
            curve.scalar_mul_u128(u128::from(a), g),
            curve.scalar_mul_u128(u128::from(b), q),
        );
        if let Some(lam) = frob_lam {
            let (cp, mult) = canonicalize_t3_orbit(curve, cur, lam, order);
            cur = cp;
            a = mod_mul(a, mult, order);
            b = mod_mul(b, mult, order);
        }

        for _ in 0..max_trail {
            let h = (hash_point_fp3(cur) as usize) & (w - 1);
            let mut nxt = curve.add(cur, step_p[h]);
            total_ops += 1;
            let mut na = mod_add(a, step_a[h], order);
            let mut nb = mod_add(b, step_b[h], order);
            if let Some(lam) = frob_lam {
                let (cp, mult) = canonicalize_t3_orbit(curve, nxt, lam, order);
                nxt = cp;
                na = mod_mul(na, mult, order);
                nb = mod_mul(nb, mult, order);
                // Wiener-Zuccherato deterministic 2-cycle escape (100% Markov on cur)
                let h2 = (hash_point_fp3(nxt) as usize) & (w - 1);
                if h2 == h {
                    let dbl = curve.add(cur, cur);
                    total_ops += 1;
                    let (dcp, dmult) = canonicalize_t3_orbit(curve, dbl, lam, order);
                    nxt = dcp;
                    na = mod_mul(mod_add(a, a, order), dmult, order);
                    nb = mod_mul(mod_add(b, b, order), dmult, order);
                }
            }
            cur = nxt;
            a = na;
            b = nb;

            let is_dp = (hash_point_fp3(cur) & dp_mask) == 0;
            if is_dp {
                if let Some(&(oa, ob)) = dp_table.get(&cur) {
                    let db = mod_sub(b, ob, order);
                    if db != 0 {
                        let da = mod_sub(oa, a, order);
                        let inv_db = mod_inv(db, order).expect("prime order");
                        let k = mod_mul(da, inv_db, order);
                        assert_eq!(
                            curve.scalar_mul_u128(u128::from(k), g),
                            q,
                            "Fp3 rho verification failed"
                        );
                        return (k, total_ops, restarts);
                    }
                    restarts += 1;
                    break;
                } else {
                    dp_table.insert(cur, (a, b));
                }
            }
        }
        restarts += 1;
    }
}

/// Bare DP Pollard rho directly on cyclic subgroup of E(F_{p^3}) of composite order M = N * r.
pub fn pollard_rho_efp3_bare_composite(
    curve: &CurveFp3,
    g: PointFp3,
    q: PointFp3,
    order: u64,
    seed: u64,
) -> (u64, u64) {
    let mut rng = SplitMix64::new(seed);
    let w = 16usize;
    let mut step_a = vec![0u64; w];
    let mut step_b = vec![0u64; w];
    let mut step_p = vec![PointFp3::Inf; w];
    for j in 0..w {
        step_a[j] = rng.next_range(order - 1) + 1;
        step_b[j] = rng.next_range(order - 1) + 1;
        step_p[j] = curve.add(
            curve.scalar_mul_u128(u128::from(step_a[j]), g),
            curve.scalar_mul_u128(u128::from(step_b[j]), q),
        );
    }

    let sqrt_m = (order as f64).sqrt();
    let dp_bits = ((sqrt_m / 18.0).log2().floor() as i32).clamp(1, 14) as u32;
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = (1u64 << dp_bits) * 20 + 64;

    let mut dp_table: HashMap<PointFp3, (u64, u64)> = HashMap::new();
    let mut total_ops = 0u64;

    loop {
        let mut a = rng.next_range(order - 1) + 1;
        let mut b = rng.next_range(order - 1) + 1;
        let mut cur = curve.add(
            curve.scalar_mul_u128(u128::from(a), g),
            curve.scalar_mul_u128(u128::from(b), q),
        );
        for _ in 0..max_trail {
            let h = (hash_point_fp3(cur) as usize) & (w - 1);
            cur = curve.add(cur, step_p[h]);
            total_ops += 1;
            a = mod_add(a, step_a[h], order);
            b = mod_add(b, step_b[h], order);
            if (hash_point_fp3(cur) & dp_mask) == 0 {
                if let Some(&(oa, ob)) = dp_table.get(&cur) {
                    let db = mod_sub(b, ob, order);
                    let g_div = gcd_u64(db, order);
                    if db != 0 && g_div == 1 {
                        let da = mod_sub(oa, a, order);
                        let inv_db = mod_inv(db, order).expect("coprime");
                        let k = mod_mul(da, inv_db, order);
                        assert_eq!(
                            curve.scalar_mul_u128(u128::from(k), g),
                            q,
                            "bare E(Fp3) composite rho failed"
                        );
                        return (k, total_ops);
                    }
                    break;
                } else {
                    dp_table.insert(cur, (a, b));
                }
            }
        }
    }
}

// ============================================================================
// 6. Scalar Wiedemann (Berlekamp-Massey) & Live O(p^{4/3}) T_3(E) Subspace IC
// ============================================================================

/// Berlekamp-Massey over F_r: returns minimal connection polynomial C(x) = 1 + c1*x + ... + cL*x^L
/// such that sum_{j=0}^L C[j] * s[i - j] = 0 for all i >= L.
pub fn berlekamp_massey(seq: &[u64], r: u64) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_val = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n];
        for i in 1..=l {
            if i < c.len() {
                d = mod_add(d, mod_mul(c[i], seq[n - i], r), r);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let coeff = mod_mul(d, mod_inv(b_val, r).expect("prime r"), r);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                c[i + m] = mod_sub(c[i + m], mod_mul(coeff, bi, r), r);
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                b_val = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    c
}

/// Sparse right-kernel solver over F_r via Scalar Wiedemann (O(m^2) ops for O(1)-weight rows).
/// Input rows: each row is Vec<(col, val)>, ncols = m, nrows >= m - 1.
/// Returns (kernel_vec, field_ops) with A * v = 0 and v != 0.
pub fn wiedemann_sparse_kernel(
    rows: &[Vec<(usize, u64)>],
    ncols: usize,
    r: u64,
    seed: u64,
) -> Option<(Vec<u64>, u64)> {
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;

    for _attempt in 0..8 {
        // Select ncols - 1 rows (or random combinations if more rows) and pad with 1 zero row -> square ncols x ncols
        let sq_rows: Vec<Vec<(usize, u64)>> = if rows.len() >= ncols - 1 {
            let mut v = Vec::with_capacity(ncols);
            for row in rows.iter().take(ncols - 1) {
                v.push(row.clone());
            }
            v.push(Vec::new());
            v
        } else {
            return None;
        };

        // Random invertible diagonal D to make D*A generic while preserving ker(D*A) = ker(A)
        let diag: Vec<u64> = (0..ncols).map(|_| rng.next_range(r - 1) + 1).collect();
        let u_vec: Vec<u64> = (0..ncols).map(|_| rng.next_range(r - 1) + 1).collect();
        let w_vec: Vec<u64> = (0..ncols).map(|_| rng.next_range(r - 1) + 1).collect();

        let matvec = |x: &[u64], ops: &mut u64| -> Vec<u64> {
            let mut out = vec![0u64; ncols];
            for (row_i, row) in sq_rows.iter().enumerate() {
                let mut acc = 0u64;
                for &(col, val) in row {
                    acc = mod_add(acc, mod_mul(val, x[col], r), r);
                    *ops += 1;
                }
                out[row_i] = mod_mul(diag[row_i], acc, r);
            }
            out
        };

        let mut seq = Vec::with_capacity(2 * ncols);
        let mut cur = w_vec.clone();
        for _ in 0..(2 * ncols) {
            let mut dot = 0u64;
            for i in 0..ncols {
                dot = mod_add(dot, mod_mul(u_vec[i], cur[i], r), r);
            }
            total_ops += ncols as u64;
            seq.push(dot);
            cur = matvec(&cur, &mut total_ops);
        }

        let poly = berlekamp_massey(&seq, r);
        total_ops += (poly.len() * poly.len()) as u64;
        // Connection polynomial C(x) = sum_{j=0}^L c_j x^j means minimal poly is P(t) = sum_{j=0}^L c_{L-j} t^j
        let deg = poly.len() - 1;
        if deg == 0 {
            continue;
        }
        // Check constant term of P(t) = poly[deg]. If zero, factor out t^k!
        let mut k_zero = 0usize;
        while k_zero < deg && poly[deg - k_zero] == 0 {
            k_zero += 1;
        }
        if k_zero == 0 {
            continue;
        }
        // Evaluate v = sum_{j=k_zero}^deg poly[deg - j] * M^{j - 1} w
        // Since P(M) w = 0 and P(t) = t * Q(t), M * (Q(M) w) = 0, and stepping M^(k_zero-1) yields nonzero kernel vec
        let mut acc = vec![0u64; ncols];
        let mut cur_v = w_vec;
        for power in 0..deg {
            let coeff = poly[deg - 1 - power];
            if coeff != 0 {
                for i in 0..ncols {
                    acc[i] = mod_add(acc[i], mod_mul(coeff, cur_v[i], r), r);
                }
            }
            if power + 1 < deg {
                cur_v = matvec(&cur_v, &mut total_ops);
            }
        }
        // If acc is nonzero, push through M until M*acc == 0
        if acc.iter().all(|&x| x == 0) {
            continue;
        }
        let mut v = acc;
        for _ in 0..=k_zero {
            let mv = matvec(&v, &mut total_ops);
            if mv.iter().all(|&x| x == 0) {
                // Verify against ALL original rows
                let ok = rows.iter().all(|row| {
                    let mut s = 0u64;
                    for &(col, val) in row {
                        s = mod_add(s, mod_mul(val, v[col], r), r);
                    }
                    s == 0
                });
                if ok && v.iter().any(|&x| x != 0) {
                    return Some((v, total_ops));
                }
                break;
            }
            v = mv;
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct Efp3IcReport {
    pub recovered_k: u64,
    pub verified: bool,
    pub factor_base_size: usize,
    pub table_ec_ops: u64,
    pub relation_ec_ops: u64,
    pub fp_rho_ops: u64,
    pub wiedemann_field_ops: u64,
    pub total_ec_ops: u64,
    pub total_work_ops: u64,
}

/// Live O(p^{4/3}) Trace-Zero Subspace Index Calculus + Sparse Wiedemann on E(F_{p^3}).
/// Solves Q = [k]G in cyclic subgroup of order M = N * r (N = #E(F_p) prime, r | #T_3(E) prime).
#[allow(clippy::too_many_arguments)]
pub fn solve_efp3_trace_zero_ic(
    curve_fp: &CurveFp,
    curve_fp3: &CurveFp3,
    g: PointFp3,
    q: PointFp3,
    n_fp: u64,
    r_t3: u64,
    lam_pi: u64,
    seed: u64,
) -> Efp3IcReport {
    let mut rng = SplitMix64::new(seed);
    // 1. Orthogonal split E(F_{p^3}) = E(F_p) (+) T_3(E)
    let (g_fp3, g_t3) = curve_fp3.split_orthogonal(g, n_fp);
    let (q_fp3, q_t3) = curve_fp3.split_orthogonal(q, n_fp);

    let g_fp = match g_fp3 {
        PointFp3::Inf => PointFp::Inf,
        PointFp3::Aff(x, y) => PointFp::Aff(x.c0, y.c0),
    };
    let q_fp = match q_fp3 {
        PointFp3::Inf => PointFp::Inf,
        PointFp3::Aff(x, y) => PointFp::Aff(x.c0, y.c0),
    };
    let (k_fp, fp_rho_ops, _) = pollard_rho_fp_w16_neg(curve_fp, g_fp, q_fp, n_fp, seed ^ 0x1111);

    // 2. Build <-1, pi>-quotient trace-zero factor base F of size B ~ r^{1/3} ~ p^{2/3}
    let b_size = ((r_t3 as f64).cbrt() * 0.72).ceil().max(6.0) as usize;
    let mut fb_pts: Vec<PointFp3> = Vec::with_capacity(b_size);
    let mut fb_seen: HashMap<PointFp3, usize> = HashMap::with_capacity(b_size * 2);
    // Generate factor base points from the prime-order subgroup <g_t3> (in practice via trace-zero subspace)
    while fb_pts.len() < b_size {
        let s = rng.next_range(r_t3 - 1) + 1;
        let pt = curve_fp3.scalar_mul_u128(u128::from(s), g_t3);
        let (cp, _) = canonicalize_t3_orbit(curve_fp3, pt, lam_pi, r_t3);
        if cp != PointFp3::Inf && !fb_seen.contains_key(&cp) {
            let idx = fb_pts.len();
            fb_seen.insert(cp, idx);
            fb_pts.push(cp);
        }
    }

    // 3. Precompute F +/- F table (size O(B^2) = O(r^{2/3}) = O(p^{4/3}))
    let mut sum_table: HashMap<PointFp3, (usize, usize, bool, u64)> =
        HashMap::with_capacity(b_size * b_size * 2);
    let mut table_ec_ops = 0u64;
    for u in 0..b_size {
        for v in u..b_size {
            let s_plus = curve_fp3.add(fb_pts[u], fb_pts[v]);
            table_ec_ops += 1;
            if s_plus != PointFp3::Inf {
                let (cp, mult) = canonicalize_t3_orbit(curve_fp3, s_plus, lam_pi, r_t3);
                sum_table.entry(cp).or_insert((u, v, true, mult));
            }
            if u != v {
                let s_minus = curve_fp3.add(fb_pts[u], curve_fp3.neg(fb_pts[v]));
                table_ec_ops += 1;
                if s_minus != PointFp3::Inf {
                    let (cp, mult) = canonicalize_t3_orbit(curve_fp3, s_minus, lam_pi, r_t3);
                    sum_table.entry(cp).or_insert((u, v, false, mult));
                }
            }
        }
    }

    // 4. Collect B + 6 relations R_i = a_i*G_t3 + b_i*Q_t3 in F +/- F (O(r / B) = O(r^{2/3}) = O(p^{4/3}) EC ops)
    let target_rels = b_size + 6;
    let mut rel_ec_ops = 0u64;
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(target_rels);

    // Precompute 16 additive walk steps
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_p = [PointFp3::Inf; 16];
    for j in 0..16 {
        step_a[j] = rng.next_range(r_t3 - 1) + 1;
        step_b[j] = rng.next_range(r_t3 - 1) + 1;
        step_p[j] = curve_fp3.add(
            curve_fp3.scalar_mul_u128(u128::from(step_a[j]), g_t3),
            curve_fp3.scalar_mul_u128(u128::from(step_b[j]), q_t3),
        );
    }

    let mut a = rng.next_range(r_t3 - 1) + 1;
    let mut b = rng.next_range(r_t3 - 1) + 1;
    let mut cur = curve_fp3.add(
        curve_fp3.scalar_mul_u128(u128::from(a), g_t3),
        curve_fp3.scalar_mul_u128(u128::from(b), q_t3),
    );
    let mut used_points: HashMap<(u64, u64), ()> = HashMap::new();

    while rows.len() < target_rels {
        let h = (rng.next_u64() as usize) & 15;
        cur = curve_fp3.add(cur, step_p[h]);
        rel_ec_ops += 1;
        a = mod_add(a, step_a[h], r_t3);
        b = mod_add(b, step_b[h], r_t3);

        if cur == PointFp3::Inf {
            continue;
        }
        let (cp, mult_r) = canonicalize_t3_orbit(curve_fp3, cur, lam_pi, r_t3);
        if let Some(&(u, v, is_plus, mult_s)) = sum_table.get(&cp) {
            // [mult_r] (a*G + b*Q) = [mult_s] (P_u +/- P_v)
            // => [mult_s] P_u +/- [mult_s] P_v - [mult_r*a] G - [mult_r*b] Q = O
            let key = (a, b);
            if used_points.contains_key(&key) {
                continue;
            }
            used_points.insert(key, ());
            let mut row: Vec<(usize, u64)> = Vec::with_capacity(4);
            if u == v {
                if is_plus {
                    row.push((u, mod_mul(2 % r_t3, mult_s, r_t3)));
                } else {
                    continue;
                }
            } else {
                row.push((u, mult_s));
                row.push((v, if is_plus { mult_s } else { mod_neg(mult_s, r_t3) }));
            }
            row.push((b_size, mod_neg(mod_mul(mult_r, a, r_t3), r_t3)));
            row.push((b_size + 1, mod_neg(mod_mul(mult_r, b, r_t3), r_t3)));
            rows.push(row);
        }
    }

    // 5. Solve sparse homogeneous system via Scalar Wiedemann over F_r (O(B^2) = O(p^{4/3}))
    let ncols = b_size + 2;
    let mut total_la_ops = 0u64;
    let mut k_t3_opt = None;

    // Try Wiedemann on the collected relations; if a rare FB element was never hit (free column),
    // prune unused columns first so the kernel is 1-dimensional!
    let mut active_cols = vec![false; ncols];
    active_cols[b_size] = true;
    active_cols[b_size + 1] = true;
    for row in &rows {
        for &(c, _) in row {
            active_cols[c] = true;
        }
    }
    let mut col_map = vec![usize::MAX; ncols];
    let mut active_count = 0usize;
    for c in 0..ncols {
        if active_cols[c] {
            col_map[c] = active_count;
            active_count += 1;
        }
    }
    let g_col = col_map[b_size];
    let q_col = col_map[b_size + 1];
    let mapped_rows: Vec<Vec<(usize, u64)>> = rows
        .iter()
        .map(|row| row.iter().map(|&(c, v)| (col_map[c], v)).collect())
        .collect();

    for retry in 0..6u64 {
        if let Some((vec_k, ops)) = wiedemann_sparse_kernel(
            &mapped_rows,
            active_count,
            r_t3,
            seed ^ 0x9999 ^ (retry * 0x12345),
        ) {
            total_la_ops += ops;
            if vec_k[g_col] != 0 {
                let cand = mod_mul(vec_k[q_col], mod_inv(vec_k[g_col], r_t3).expect("nz"), r_t3);
                if curve_fp3.scalar_mul_u128(u128::from(cand), g_t3) == q_t3 {
                    k_t3_opt = Some(cand);
                    break;
                }
            }
        }
    }

    // Fallback sparse Gaussian elimination if Wiedemann hit rank > 1 nullspace (tiny curves)
    let k_t3 = match k_t3_opt {
        Some(k) => k,
        None => {
            let (k, ops) = solve_dense_fallback(&mapped_rows, active_count, g_col, q_col, r_t3);
            total_la_ops += ops;
            assert_eq!(curve_fp3.scalar_mul_u128(u128::from(k), g_t3), q_t3);
            k
        }
    };

    let k_full = crt_pair(k_fp, n_fp, k_t3, r_t3);
    let verified = curve_fp3.scalar_mul_u128(u128::from(k_full), g) == q;
    assert!(verified, "E(F_{{p^3}}) IC verification failed");

    let total_ec_ops = table_ec_ops + rel_ec_ops + fp_rho_ops;
    // Count 1 EC op ~ 12 F_p ops (or report both EC ops and total weighted ops; here 1 field op / 12 + EC ops)
    let total_work_ops = total_ec_ops + total_la_ops / 8;

    Efp3IcReport {
        recovered_k: k_full,
        verified,
        factor_base_size: b_size,
        table_ec_ops,
        relation_ec_ops: rel_ec_ops,
        fp_rho_ops,
        wiedemann_field_ops: total_la_ops,
        total_ec_ops,
        total_work_ops,
    }
}

fn solve_dense_fallback(
    rows: &[Vec<(usize, u64)>],
    ncols: usize,
    g_col: usize,
    q_col: usize,
    r: u64,
) -> (u64, u64) {
    // Set x_G = 1 -> move g_col to RHS, solve for remaining unknowns
    let nrows = rows.len();
    let mut mat = vec![vec![0u64; ncols]; nrows];
    let mut rhs = vec![0u64; nrows];
    for (i, row) in rows.iter().enumerate() {
        for &(c, v) in row {
            if c == g_col {
                rhs[i] = mod_sub(rhs[i], v, r);
            } else {
                mat[i][c] = mod_add(mat[i][c], v, r);
            }
        }
    }
    let mut ops = 0u64;
    let mut piv_row = 0usize;
    let mut piv_col_for_row = vec![usize::MAX; nrows];
    for col in 0..ncols {
        if col == g_col {
            continue;
        }
        let Some(found) = (piv_row..nrows).find(|&rr| mat[rr][col] != 0) else {
            continue;
        };
        mat.swap(piv_row, found);
        rhs.swap(piv_row, found);
        let inv = mod_inv(mat[piv_row][col], r).expect("nz");
        for val in mat[piv_row].iter_mut().take(ncols).skip(col) {
            *val = mod_mul(*val, inv, r);
        }
        rhs[piv_row] = mod_mul(rhs[piv_row], inv, r);
        let piv_snapshot = mat[piv_row].clone();
        for rr in 0..nrows {
            if rr != piv_row && mat[rr][col] != 0 {
                let fac = mat[rr][col];
                for (val, &pv) in mat[rr]
                    .iter_mut()
                    .take(ncols)
                    .skip(col)
                    .zip(piv_snapshot.iter().take(ncols).skip(col))
                {
                    let sub = mod_mul(fac, pv, r);
                    *val = mod_sub(*val, sub, r);
                    ops += 1;
                }
                rhs[rr] = mod_sub(rhs[rr], mod_mul(fac, rhs[piv_row], r), r);
            }
        }
        piv_col_for_row[piv_row] = col;
        piv_row += 1;
    }
    for rr in 0..piv_row {
        if piv_col_for_row[rr] == q_col {
            return (rhs[rr], ops);
        }
    }
    panic!("Fallback linear system underdetermined for Q");
}

// ============================================================================
// 7. Quintic Extension Field F_{p^5} = F_p[u] / (u^5 + c1*u + c0) & E(F_{p^5})
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp5 {
    pub c: [u64; 5],
}

impl Fp5 {
    pub const ZERO: Self = Self { c: [0; 5] };
    pub const ONE: Self = Self { c: [1, 0, 0, 0, 0] };

    pub fn from_fp(x: u64) -> Self {
        Self { c: [x, 0, 0, 0, 0] }
    }

    pub fn is_zero(&self) -> bool {
        self.c == [0; 5]
    }

    pub fn is_in_fp(&self) -> bool {
        self.c[1] == 0 && self.c[2] == 0 && self.c[3] == 0 && self.c[4] == 0
    }
}

#[derive(Clone, Debug)]
pub struct Fp5Field {
    pub p: u64,
    pub c1: u64,
    pub c0: u64,
    pub u_pow_p: [Fp5; 5],
}

impl Fp5Field {
    /// Find an explicit irreducible quintic u^5 + c1*u + c0 over F_p in O(log p) per candidate.
    pub fn find_irreducible(p: u64) -> Self {
        let c1_candidates: &[u64] = if p % 5 == 1 { &[0, 1, 2, 3, 4] } else { &[1, 2, 3, 4] };
        for &c1_try in c1_candidates {
            for c0_try in 1..p {
                if c1_try == 0 {
                    let neg_c0 = mod_neg(c0_try, p);
                    if mod_pow(neg_c0, (p - 1) / 5, p) != 1 {
                        return Self::new(p, 0, c0_try);
                    }
                    continue;
                }
                let f5 = [c0_try, c1_try, 0, 0, 0, 1];
                let xp = poly_pow_x_mod(p, &f5, p);
                let mut xp_sub = xp.clone();
                if xp_sub.len() < 2 {
                    xp_sub.resize(2, 0);
                }
                xp_sub[1] = mod_sub(xp_sub[1], 1, p);
                poly_trim(&mut xp_sub);
                if poly_gcd(&f5, &xp_sub, p).len() != 1 {
                    continue;
                }
                let mut xp2 = poly_pow_mod(&xp, p, &f5, p);
                if xp2.len() < 2 {
                    xp2.resize(2, 0);
                }
                xp2[1] = mod_sub(xp2[1], 1, p);
                poly_trim(&mut xp2);
                if poly_gcd(&f5, &xp2, p).len() == 1 {
                    return Self::new(p, c1_try, c0_try);
                }
            }
        }
        panic!("No irreducible quintic found over F_{p}");
    }

    pub fn new(p: u64, c1: u64, c0: u64) -> Self {
        let mut f = Self {
            p,
            c1: c1 % p,
            c0: c0 % p,
            u_pow_p: [Fp5::ZERO; 5],
        };
        let u = Fp5 { c: [0, 1, 0, 0, 0] };
        let up = f.pow_u128(u, u128::from(p));
        let mut cur = Fp5::ONE;
        for j in 0..5 {
            f.u_pow_p[j] = cur;
            cur = f.mul(cur, up);
        }
        f
    }

    pub fn add(&self, a: Fp5, b: Fp5) -> Fp5 {
        let mut c = [0u64; 5];
        for (i, out) in c.iter_mut().enumerate() {
            *out = mod_add(a.c[i], b.c[i], self.p);
        }
        Fp5 { c }
    }

    pub fn sub(&self, a: Fp5, b: Fp5) -> Fp5 {
        let mut c = [0u64; 5];
        for (i, out) in c.iter_mut().enumerate() {
            *out = mod_sub(a.c[i], b.c[i], self.p);
        }
        Fp5 { c }
    }

    pub fn neg(&self, a: Fp5) -> Fp5 {
        let mut c = [0u64; 5];
        for (i, out) in c.iter_mut().enumerate() {
            *out = mod_neg(a.c[i], self.p);
        }
        Fp5 { c }
    }

    pub fn scale(&self, s: u64, a: Fp5) -> Fp5 {
        let mut c = [0u64; 5];
        for (i, out) in c.iter_mut().enumerate() {
            *out = mod_mul(s, a.c[i], self.p);
        }
        Fp5 { c }
    }

    pub fn mul(&self, a: Fp5, b: Fp5) -> Fp5 {
        let p = self.p;
        let mut d = [0u64; 9];
        for i in 0..5 {
            if a.c[i] == 0 {
                continue;
            }
            for j in 0..5 {
                d[i + j] = mod_add(d[i + j], mod_mul(a.c[i], b.c[j], p), p);
            }
        }
        // Reduce u^k for k = 8 down to 5 using u^5 = -c1*u - c0
        for k in (5..9).rev() {
            let dk = d[k];
            if dk != 0 {
                d[k - 5] = mod_sub(d[k - 5], mod_mul(dk, self.c0, p), p);
                d[k - 4] = mod_sub(d[k - 4], mod_mul(dk, self.c1, p), p);
            }
        }
        Fp5 { c: [d[0], d[1], d[2], d[3], d[4]] }
    }

    pub fn frob(&self, a: Fp5) -> Fp5 {
        let mut out = Fp5::ZERO;
        for j in 0..5 {
            if a.c[j] != 0 {
                let term = self.scale(a.c[j], self.u_pow_p[j]);
                out = self.add(out, term);
            }
        }
        out
    }

    pub fn pow_u128(&self, mut base: Fp5, mut exp: u128) -> Fp5 {
        let mut acc = Fp5::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    pub fn inv(&self, a: Fp5) -> Option<Fp5> {
        if a.is_zero() {
            return None;
        }
        let a1 = self.frob(a);
        let a2 = self.frob(a1);
        let a3 = self.frob(a2);
        let a4 = self.frob(a3);
        let adj = self.mul(self.mul(a1, a2), self.mul(a3, a4));
        let norm = self.mul(a, adj);
        debug_assert!(norm.is_in_fp());
        let inv_n = mod_inv(norm.c[0], self.p)?;
        Some(self.scale(inv_n, adj))
    }

    pub fn sqrt(&self, a: Fp5) -> Option<Fp5> {
        if a.is_zero() {
            return Some(Fp5::ZERO);
        }
        let pi = u128::from(self.p);
        let q = pi * pi * pi * pi * pi;
        if self.pow_u128(a, (q - 1) / 2) != Fp5::ONE {
            return None;
        }
        if q % 4 == 3 {
            return Some(self.pow_u128(a, (q + 1) / 4));
        }
        let mut q_odd = q - 1;
        let mut s = 0u32;
        while q_odd.is_multiple_of(2) {
            q_odd >>= 1;
            s += 1;
        }
        let mut z_fp = 2u64;
        while legendre(z_fp, self.p) != -1 {
            z_fp += 1;
        }
        let z = Fp5::from_fp(z_fp);
        let mut m = s;
        let mut c = self.pow_u128(z, q_odd);
        let mut t = self.pow_u128(a, q_odd);
        let mut r = self.pow_u128(a, q_odd.div_ceil(2));
        while t != Fp5::ONE {
            let mut i = 1u32;
            let mut tt = self.mul(t, t);
            while tt != Fp5::ONE {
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointFp5 {
    Inf,
    Aff(Fp5, Fp5),
}

#[derive(Clone, Debug)]
pub struct CurveFp5 {
    pub field: Fp5Field,
    pub a: u64,
    pub b: u64,
}

impl CurveFp5 {
    pub fn new(field: Fp5Field, a: u64, b: u64) -> Self {
        let p = field.p;
        Self { field, a: a % p, b: b % p }
    }

    pub fn rhs(&self, x: Fp5) -> Fp5 {
        let x2 = self.field.mul(x, x);
        let x3 = self.field.mul(x2, x);
        let ax = self.field.scale(self.a, x);
        self.field.add(self.field.add(x3, ax), Fp5::from_fp(self.b))
    }

    pub fn neg(&self, pt: PointFp5) -> PointFp5 {
        match pt {
            PointFp5::Inf => PointFp5::Inf,
            PointFp5::Aff(x, y) => PointFp5::Aff(x, self.field.neg(y)),
        }
    }

    pub fn frob(&self, pt: PointFp5) -> PointFp5 {
        match pt {
            PointFp5::Inf => PointFp5::Inf,
            PointFp5::Aff(x, y) => PointFp5::Aff(self.field.frob(x), self.field.frob(y)),
        }
    }

    pub fn add(&self, p1: PointFp5, p2: PointFp5) -> PointFp5 {
        match (p1, p2) {
            (PointFp5::Inf, q) => q,
            (p, PointFp5::Inf) => p,
            (PointFp5::Aff(x1, y1), PointFp5::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.field.add(y1, y2).is_zero() {
                        return PointFp5::Inf;
                    }
                    let num = self.field.add(
                        self.field.scale(3, self.field.mul(x1, x1)),
                        Fp5::from_fp(self.a),
                    );
                    let den = self.field.scale(2, y1);
                    let lam = self.field.mul(num, self.field.inv(den).expect("nz 2y"));
                    let x3 = self.field.sub(self.field.sub(self.field.mul(lam, lam), x1), x2);
                    let y3 = self.field.sub(self.field.mul(lam, self.field.sub(x1, x3)), y1);
                    PointFp5::Aff(x3, y3)
                } else {
                    let num = self.field.sub(y2, y1);
                    let den = self.field.sub(x2, x1);
                    let lam = self.field.mul(num, self.field.inv(den).expect("distinct x"));
                    let x3 = self.field.sub(self.field.sub(self.field.mul(lam, lam), x1), x2);
                    let y3 = self.field.sub(self.field.mul(lam, self.field.sub(x1, x3)), y1);
                    PointFp5::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul_u128(&self, mut k: u128, mut base: PointFp5) -> PointFp5 {
        let mut acc = PointFp5::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn trace5(&self, pt: PointFp5) -> PointFp5 {
        let mut cur = pt;
        let mut acc = pt;
        for _ in 1..5 {
            cur = self.frob(cur);
            acc = self.add(acc, cur);
        }
        acc
    }

    pub fn split_orthogonal(&self, pt: PointFp5, n_fp: u64) -> (PointFp5, PointFp5) {
        let inv5 = mod_inv(5 % n_fp, n_fp).expect("5 coprime to N");
        let tr = self.trace5(pt);
        let p_fp = self.scalar_mul_u128(u128::from(inv5), tr);
        let p_t5 = self.add(pt, self.neg(p_fp));
        (p_fp, p_t5)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp5 {
        let p = self.field.p;
        loop {
            let x = Fp5 {
                c: [
                    rng.next_range(p),
                    rng.next_range(p),
                    rng.next_range(p),
                    rng.next_range(p),
                    rng.next_range(p),
                ],
            };
            let r = self.rhs(x);
            if let Some(y) = self.field.sqrt(r) {
                let y = if rng.next_u64() & 1 == 1 {
                    self.field.neg(y)
                } else {
                    y
                };
                return PointFp5::Aff(x, y);
            }
        }
    }
}

// ============================================================================
// 8. Statistical Utilities: OLS Slope + 95% CI, ROC AUC, Miller-Madow MI
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r_squared: f64,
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let res = y - (slope * x + intercept);
        sse += res * res;
    }
    let dof = (xs.len().saturating_sub(2)).max(1) as f64;
    let se_slope = (sse / dof / sxx).sqrt();
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - 1.96 * se_slope,
        ci95_high: slope + 1.96 * se_slope,
        r_squared: r2,
    }
}

pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let mut pairs: Vec<(f64, bool)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    for &(_, lab) in &pairs {
        if lab {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, lab) in &pairs[i..j] {
            if lab {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) * 0.5;
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Miller-Madow bias-corrected mutual information in bits across bx x by bins.
pub fn mutual_information_bc(
    xs: &[usize],
    ys: &[usize],
    bx: usize,
    by: usize,
) -> (f64, f64) {
    let n = xs.len() as f64;
    let mut joint = vec![0u64; bx * by];
    let mut mx = vec![0u64; bx];
    let mut my = vec![0u64; by];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let xi = x % bx;
        let yi = y % by;
        joint[xi * by + yi] += 1;
        mx[xi] += 1;
        my[yi] += 1;
    }
    let mut mi_raw = 0.0;
    for xi in 0..bx {
        if mx[xi] == 0 {
            continue;
        }
        for yi in 0..by {
            let c = joint[xi * by + yi];
            if c == 0 {
                continue;
            }
            let pxy = (c as f64) / n;
            let px = (mx[xi] as f64) / n;
            let py = (my[yi] as f64) / n;
            mi_raw += pxy * (pxy / (px * py)).log2();
        }
    }
    let dof = ((bx - 1) * (by - 1)) as f64;
    let mm_bias = dof / (2.0 * n * std::f64::consts::LN_2);
    (mi_raw, mi_raw - mm_bias)
}

// ============================================================================
// 9. Unit Tests (< 1 s in release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_t3_and_t5_weil_hasse_identities() {
        for p in [19u64, 31, 43, 67, 101] {
            for t in -6i64..=6 {
                let n = (p as i64 + 1 - t) as u64;
                let t3 = t3_order_exact(p, t);
                let e3 = efp3_order_exact(p, t);
                assert_eq!(e3, u128::from(n) * u128::from(t3));
                let lhs = i128::from(t3) + i128::from(n) * (2 * i128::from(p) + i128::from(t) + 2);
                let rhs = 3 * (i128::from(p) * i128::from(p) + i128::from(p) + 1);
                assert_eq!(lhs, rhs);

                let t5 = t5_order_exact(p, t);
                let e5 = efp5_order_exact(p, t);
                assert_eq!(e5, u128::from(n) * t5);
                let phi5 = u128::from(p).pow(4)
                    + u128::from(p).pow(3)
                    + u128::from(p).pow(2)
                    + u128::from(p)
                    + 1;
                assert_eq!(t5 % u128::from(n), (5 * phi5) % u128::from(n));
            }
        }
    }

    #[test]
    fn test_fp3_orthogonal_splitting_and_s3_compression() {
        let p = 31u64;
        let curve_fp = CurveFp::new(p, 2, 3).expect("valid");
        let n_fp = curve_fp.order_exact();
        assert_eq!(n_fp, curve_fp.order_exhaustive());
        let t = p as i64 + 1 - n_fp as i64;
        let t3_ord = t3_order_exact(p, t);
        let f3 = Fp3Field::find_irreducible(p);
        let curve3 = CurveFp3::new(f3, 2, 3);
        let mut rng = SplitMix64::new(42);
        for _ in 0..30 {
            let pt = curve3.random_point(&mut rng);
            assert!(curve3.is_on_curve(pt));
            let (p_fp, p_t3) = curve3.split_orthogonal(pt, n_fp);
            assert_eq!(curve3.add(p_fp, p_t3), pt);
            assert_eq!(curve3.frob(p_fp), p_fp);
            assert_eq!(curve3.trace3(p_t3), PointFp3::Inf);
            assert_eq!(curve3.scalar_mul_u128(u128::from(t3_ord), p_t3), PointFp3::Inf);
            let (s3_z, in_fp, comp_z, _) = curve3.check_t3_s3_compression(p_t3);
            assert!(s3_z && in_fp && comp_z);
        }
    }

    #[test]
    fn test_s3_cubic_line_decomposer() {
        let p = 31u64;
        let f3 = Fp3Field::find_irreducible(p);
        let curve3 = CurveFp3::new(f3, 2, 3);
        let mut line_pts = Vec::new();
        for c in 0..p {
            let x = Fp3 { c0: 0, c1: c, c2: 0 };
            if let Some(y) = curve3.field.sqrt(curve3.rhs(x)) {
                line_pts.push((c, PointFp3::Aff(x, y)));
            }
        }
        assert!(line_pts.len() >= 8);
        for i in 0..5 {
            let (c1, p1) = line_pts[i];
            let (c2, p2) = line_pts[i + 3];
            let sum = curve3.add(p1, p2);
            if let PointFp3::Aff(xs, _) = sum {
                let sols = curve3.solve_s3_line_cubic(xs);
                let expected = if c1 <= c2 { (c1, c2) } else { (c2, c1) };
                assert!(sols.contains(&expected), "missed S_3 root {:?}", expected);
            }
        }
    }

    #[test]
    fn test_fp5_trace_zero_splitting() {
        let p = 19u64;
        let curve_fp = CurveFp::new(p, 1, 2).expect("valid");
        let n_fp = curve_fp.order_exact();
        assert!(!n_fp.is_multiple_of(5));
        let t = p as i64 + 1 - n_fp as i64;
        let t5_ord = t5_order_exact(p, t);
        let f5 = Fp5Field::find_irreducible(p);
        let curve5 = CurveFp5::new(f5, 1, 2);
        let mut rng = SplitMix64::new(99);
        for _ in 0..15 {
            let pt = curve5.random_point(&mut rng);
            let (p_fp, p_t5) = curve5.split_orthogonal(pt, n_fp);
            assert_eq!(curve5.add(p_fp, p_t5), pt);
            assert_eq!(curve5.frob(p_fp), p_fp);
            assert_eq!(curve5.trace5(p_t5), PointFp5::Inf);
            assert_eq!(curve5.scalar_mul_u128(t5_ord, p_t5), PointFp5::Inf);
        }
    }

    #[test]
    fn test_t3_frobenius_rho_and_efp3_ic() {
        // Find a small curve over p=31 with prime N > 3 and large prime r | #T_3(E)
        let p = 31u64;
        let mut found = None;
        for b in 1..30u64 {
            if let Some(c) = CurveFp::new(p, 2, b) {
                let n = c.order_exact();
                if is_prime_u64(n) && n > 5 {
                    let t = p as i64 + 1 - n as i64;
                    let t3 = t3_order_exact(p, t);
                    let facs = factorize_u64(t3);
                    let (r, e) = *facs.last().expect("fac");
                    if e == 1 && r > t3 / 8 && r % 3 == 1 && gcd_u64(n, t3) == 1 {
                        found = Some((c, n, t3, r));
                        break;
                    }
                }
            }
        }
        let (curve_fp, n_fp, t3_ord, r) = found.expect("curve");
        let f3 = Fp3Field::find_irreducible(p);
        let curve3 = CurveFp3::new(f3, curve_fp.a, curve_fp.b);
        let mut rng = SplitMix64::new(777);
        let g_t3 = loop {
            let pt = curve3.random_point(&mut rng);
            let (_, p_t3) = curve3.split_orthogonal(pt, n_fp);
            let cand = curve3.scalar_mul_u128(u128::from(t3_ord / r), p_t3);
            if cand != PointFp3::Inf {
                break cand;
            }
        };
        let lam = find_frobenius_eigenvalue_t3(&curve3, g_t3, r);
        let k_secret = 123 % (r - 1) + 1;
        let q_t3 = curve3.scalar_mul_u128(u128::from(k_secret), g_t3);
        let (k1, _, _) = pollard_rho_fp3_dp(&curve3, g_t3, q_t3, r, None, 1001);
        let (k2, _, _) = pollard_rho_fp3_dp(&curve3, g_t3, q_t3, r, Some(lam), 1002);
        assert_eq!(k1, k_secret);
        assert_eq!(k2, k_secret);

        let g_fp = curve_fp.random_point(&mut rng);
        let g_full = curve3.add(curve3.lift_fp(g_fp), g_t3);
        let k_full = 5432 % (n_fp * r - 1) + 1;
        let q_full = curve3.scalar_mul_u128(u128::from(k_full), g_full);
        let rep = solve_efp3_trace_zero_ic(&curve_fp, &curve3, g_full, q_full, n_fp, r, lam, 2026);
        assert!(rep.verified);
        assert_eq!(rep.recovered_k, k_full);
    }

    #[test]
    fn test_cold_fp_rho_and_bsgs_order_parity() {
        // Test 13-bit prime curve order BSGS vs exhaustive + Pollard rho
        let p = 8191u64; // prime (Mersenne 2^13 - 1)
        let c = CurveFp::new(p, 1, 7).expect("valid");
        let n_bsgs = c.order_exact();
        let n_exh = c.order_exhaustive();
        assert_eq!(n_bsgs, n_exh);

        // Find prime-order curve over p=4099
        let p2 = 4099u64;
        for b in 1..100u64 {
            if let Some(c2) = CurveFp::new(p2, 2, b) {
                let n = c2.order_exact();
                if is_prime_u64(n) {
                    let mut rng = SplitMix64::new(555);
                    let g = c2.random_point(&mut rng);
                    let k = 1777 % (n - 1) + 1;
                    let q = c2.scalar_mul(k, g);
                    let (kr, _, _) = pollard_rho_fp_w16_neg(&c2, g, q, n, 888);
                    assert_eq!(kr, k);
                    return;
                }
            }
        }
        panic!("no prime curve over 4099");
    }
}
