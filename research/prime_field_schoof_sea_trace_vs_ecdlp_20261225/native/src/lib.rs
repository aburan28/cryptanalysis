#![forbid(unsafe_code)]

use std::collections::HashMap;

/// Exact field-operation counter (shared across all solvers and panels).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpsCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpsCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, other: OpsCounter) {
        self.fmul += other.fmul;
        self.finv += other.finv;
    }
}

/// Deterministic splitmix64-v1 PRNG matching SEEDS.json.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        let zone = u64::MAX - (u64::MAX % span);
        loop {
            let v = self.next_u64();
            if v < zone {
                return lo + (v % span);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Scalar modular arithmetic over F_p (p < 2^62)
// ---------------------------------------------------------------------------

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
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
pub fn mod_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    ops.fmul += 1;
    mod_mul_raw(a, b, p)
}

pub fn mod_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_raw(res, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul_raw(base, base, p);
        }
    }
    res
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul(base, base, p, ops);
        }
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn egcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    let (mut old_r, mut r) = (a, b);
    let (mut old_s, mut s) = (1i128, 0i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        let tmp_r = old_r - q * r;
        old_r = r;
        r = tmp_r;
        let tmp_s = old_s - q * s;
        old_s = s;
        s = tmp_s;
        let tmp_t = old_t - q * t;
        old_t = t;
        t = tmp_t;
    }
    if old_r < 0 {
        (-old_r, -old_s, -old_t)
    } else {
        (old_r, old_s, old_t)
    }
}

pub fn mod_inv_raw(a: u64, p: u64) -> Option<u64> {
    if a == 0 || p <= 1 {
        return None;
    }
    let (g, x, _) = egcd_i128(a as i128, p as i128);
    if g != 1 {
        return None;
    }
    let mut r = x % p as i128;
    if r < 0 {
        r += p as i128;
    }
    Some(r as u64)
}

#[inline]
pub fn mod_inv(a: u64, p: u64, ops: &mut OpsCounter) -> Option<u64> {
    ops.finv += 1;
    mod_inv_raw(a, p)
}

pub fn legendre_raw(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow_raw(a, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn legendre(a: u64, p: u64, ops: &mut OpsCounter) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) / 2, p, ops);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_p_raw(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_raw(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_raw(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_raw(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_raw(z, q, p);
    let mut t = mod_pow_raw(n, q, p);
    let mut r = mod_pow_raw(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul_raw(t, t, p);
        while t2 != 1 {
            t2 = mod_mul_raw(t2, t2, p);
            i += 1;
        }
        let b = mod_pow_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul_raw(b, b, p);
        t = mod_mul_raw(t, c, p);
        r = mod_mul_raw(r, b, p);
    }
    Some(r)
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul_raw(x, x, n);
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n <= 1 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

pub fn factor_small_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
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

pub fn crt_pair(r1: i128, m1: i128, r2: i128, m2: i128) -> (i128, i128) {
    let (g, s, _) = egcd_i128(m1, m2);
    debug_assert_eq!(g, 1);
    let mut diff = (r2 - r1) % m2;
    if diff < 0 {
        diff += m2;
    }
    let mut k = (diff * s) % m2;
    if k < 0 {
        k += m2;
    }
    let m = m1 * m2;
    let mut r = (r1 + m1 * k) % m;
    if r < 0 {
        r += m;
    }
    (r, m)
}

// ---------------------------------------------------------------------------
// Short Weierstrass Elliptic Curve E: y^2 = x^3 + a*x + b over F_p
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

impl Curve {
    pub fn is_nonsingular(&self) -> bool {
        let a3 = mod_mul_raw(mod_mul_raw(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul_raw(self.b, self.b, self.p);
        let disc = mod_add(
            mod_mul_raw(4 % self.p, a3, self.p),
            mod_mul_raw(27 % self.p, b2, self.p),
            self.p,
        );
        disc != 0
    }

    pub fn rhs_raw(&self, x: u64) -> u64 {
        let x2 = mod_mul_raw(x, x, self.p);
        let x3 = mod_mul_raw(x2, x, self.p);
        let ax = mod_mul_raw(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                x < self.p && y < self.p && mod_mul_raw(y, y, self.p) == self.rhs_raw(x)
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, mod_neg(y, self.p)),
        }
    }

    pub fn double(&self, pt: Point, ops: &mut OpsCounter) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    return Point::Infinity;
                }
                let x2 = mod_mul(x, x, self.p, ops);
                let num = mod_add(mod_add(mod_add(x2, x2, self.p), x2, self.p), self.a, self.p);
                let den = mod_add(y, y, self.p);
                let inv_den = mod_inv(den, self.p, ops).expect("nonzero 2y");
                let lam = mod_mul(num, inv_den, self.p, ops);
                let lam2 = mod_mul(lam, lam, self.p, ops);
                let x3 = mod_sub(mod_sub(lam2, x, self.p), x, self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, self.p), self.p, ops), y, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point, ops: &mut OpsCounter) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    return self.double(p1, ops);
                }
                let dy = mod_sub(y2, y1, self.p);
                let dx = mod_sub(x2, x1, self.p);
                let inv_dx = mod_inv(dx, self.p, ops).expect("nonzero dx");
                let lam = mod_mul(dy, inv_dx, self.p, ops);
                let lam2 = mod_mul(lam, lam, self.p, ops);
                let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point, ops: &mut OpsCounter) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base, ops);
            }
        }
        acc
    }

    pub fn sample_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.range(0, self.p);
            let rhs = self.rhs_raw(x);
            if let Some(y) = sqrt_mod_p_raw(rhs, self.p) {
                let y_sel = if rng.next_u64() & 1 == 1 {
                    mod_neg(y, self.p)
                } else {
                    y
                };
                let pt = Point::Affine(x, y_sel);
                if pt != Point::Infinity {
                    return pt;
                }
            }
        }
    }

    pub fn quadratic_twist(&self) -> Curve {
        let mut d = 2u64;
        while legendre_raw(d, self.p) != -1 {
            d += 1;
        }
        let d2 = mod_mul_raw(d, d, self.p);
        let d3 = mod_mul_raw(d2, d, self.p);
        Curve {
            p: self.p,
            a: mod_mul_raw(self.a, d2, self.p),
            b: mod_mul_raw(self.b, d3, self.p),
        }
    }

    pub fn point_order(&self, pt: Point, group_order: u64) -> u64 {
        let mut dummy = OpsCounter::default();
        if pt == Point::Infinity {
            return 1;
        }
        let mut ord = group_order;
        for (q, _) in factor_small_u64(group_order) {
            while ord.is_multiple_of(q) && self.scalar_mul(ord / q, pt, &mut dummy) == Point::Infinity {
                ord /= q;
            }
        }
        ord
    }
}

/// Exact Shanks-Mestre Hasse-interval BSGS point counting (O(p^{1/4})).
pub fn count_points_hasse_bsgs(curve: &Curve, seed: u64, ops: &mut OpsCounter) -> u64 {
    let p = curve.p;
    if p <= 256 {
        let mut cnt = 1u64;
        for x in 0..p {
            let r = curve.rhs_raw(x);
            if r == 0 {
                cnt += 1;
            } else if legendre_raw(r, p) == 1 {
                cnt += 2;
            }
        }
        return cnt;
    }
    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = isqrt_u64(width) + 1;
    let twist = curve.quadratic_twist();
    let mut rng = SplitMix64::new(seed);
    let mut candidates: Option<Vec<u64>> = None;

    for trial in 0..64u64 {
        let use_twist = trial % 2 == 1;
        let c = if use_twist { &twist } else { curve };
        let pt = c.sample_point(&mut rng);
        // Baby steps: x([j]pt) -> j for j = 0..=m
        let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity((m + 2) as usize);
        let mut cur = Point::Infinity;
        for j in 0..=m {
            match cur {
                Point::Infinity => baby.entry(u64::MAX).or_default().push(j),
                Point::Affine(x, _) => baby.entry(x).or_default().push(j),
            }
            if j < m {
                cur = c.add(cur, pt, ops);
            }
        }
        // Giant steps: center at p + 1, step by 2*m (using +/- signs via x-coord)
        let step_size = 2 * m;
        let step_pt = c.scalar_mul(step_size, pt, ops);
        let q0 = c.scalar_mul(p + 1, pt, ops);
        let max_i = two_sqrt / step_size + 2;

        let mut found_orders: Vec<u64> = Vec::new();
        let mut check_giant = |g_pt: Point, base_n: i128, ops_c: &mut OpsCounter| {
            let key = match g_pt {
                Point::Infinity => u64::MAX,
                Point::Affine(x, _) => x,
            };
            if let Some(js) = baby.get(&key) {
                for &j in js {
                    for &sgn in &[-1i128, 1i128] {
                        let cand = base_n + sgn * (j as i128);
                        if cand >= lo as i128 && cand <= hi as i128 {
                            let cand_u = cand as u64;
                            if c.scalar_mul(cand_u, pt, ops_c) == Point::Infinity {
                                let ord_e = if use_twist {
                                    (2 * (p as i128 + 1) - cand) as u64
                                } else {
                                    cand_u
                                };
                                if ord_e >= lo && ord_e <= hi && !found_orders.contains(&ord_e) {
                                    found_orders.push(ord_e);
                                }
                            }
                        }
                    }
                }
            }
        };

        check_giant(q0, p as i128 + 1, ops);
        let mut gp = q0;
        let mut gm = q0;
        let neg_step = c.neg(step_pt);
        for i in 1..=max_i {
            gp = c.add(gp, step_pt, ops);
            gm = c.add(gm, neg_step, ops);
            check_giant(gp, p as i128 + 1 + (i * step_size) as i128, ops);
            check_giant(gm, p as i128 + 1 - (i * step_size) as i128, ops);
        }

        // Also include multiples of minimal positive annihilator inside [lo, hi]
        if let Some(&min_cand) = found_orders.iter().min() {
            // Find exact order of pt using min_cand
            let mut pt_ord = if use_twist {
                (2 * (p + 1)).saturating_sub(min_cand)
            } else {
                min_cand
            };
            // Ensure we have exact order of pt
            if c.scalar_mul(pt_ord, pt, ops) == Point::Infinity {
                for (q, _) in factor_small_u64(pt_ord) {
                    while pt_ord % q == 0
                        && c.scalar_mul(pt_ord / q, pt, ops) == Point::Infinity
                    {
                        pt_ord /= q;
                    }
                }
                let mut all_valid = Vec::new();
                let mut mult = lo.div_ceil(pt_ord) * pt_ord;
                while mult <= hi {
                    let ord_e = if use_twist {
                        (2 * (p as i128 + 1) - mult as i128) as u64
                    } else {
                        mult
                    };
                    if ord_e >= lo && ord_e <= hi {
                        all_valid.push(ord_e);
                    }
                    mult += pt_ord;
                }
                candidates = match candidates {
                    None => Some(all_valid),
                    Some(prev) => Some(prev.into_iter().filter(|x| all_valid.contains(x)).collect()),
                };
                if let Some(ref v) = candidates {
                    if v.len() == 1 {
                        return v[0];
                    }
                }
            }
        }
    }
    panic!("count_points_hasse_bsgs failed to isolate unique order for p={p}");
}

/// Exact O(p^{1/2}) Hasse-interval scan point counting: scans t in [-2*sqrt(p), 2*sqrt(p)].
pub fn count_points_hasse_scan(curve: &Curve, seed: u64, ops: &mut OpsCounter) -> u64 {
    let p = curve.p;
    let two_sqrt = 2 * isqrt_u64(p) + 1;
    let mut rng = SplitMix64::new(seed);
    let pt = curve.sample_point(&mut rng);
    let q0 = curve.scalar_mul(p + 1, pt, ops);
    if q0 == Point::Infinity {
        return p + 1;
    }
    let neg_pt = curve.neg(pt);
    let mut qp = q0;
    let mut qm = q0;
    for t in 1..=two_sqrt {
        qp = curve.add(qp, pt, ops);
        if qp == Point::Infinity {
            return p + 1 + t;
        }
        qm = curve.add(qm, neg_pt, ops);
        if qm == Point::Infinity {
            return p + 1 - t;
        }
    }
    panic!("count_points_hasse_scan failed for p={p}");
}

/// Exact O(p^{1/2}) full-range BSGS point counting over [1, 2p] (no Hasse narrowing).
pub fn count_points_full_bsgs(curve: &Curve, seed: u64, ops: &mut OpsCounter) -> u64 {
    let p = curve.p;
    let two_sqrt = 2 * isqrt_u64(p) + 1;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let b = isqrt_u64(hi) + 1;
    let mut rng = SplitMix64::new(seed);
    let pt = curve.sample_point(&mut rng);

    let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity((b + 1) as usize);
    let mut cur = Point::Infinity;
    for j in 0..=b {
        match cur {
            Point::Infinity => baby.entry(u64::MAX).or_default().push(j),
            Point::Affine(x, _) => baby.entry(x).or_default().push(j),
        }
        if j < b {
            cur = curve.add(cur, pt, ops);
        }
    }
    let step = curve.scalar_mul(2 * b, pt, ops);
    let mut giant = step;
    let max_i = hi / (2 * b) + 2;
    for i in 1..=max_i {
        let base = 2 * b * i;
        let key = match giant {
            Point::Infinity => u64::MAX,
            Point::Affine(x, _) => x,
        };
        if let Some(js) = baby.get(&key) {
            for &j in js {
                for cand in [base.saturating_sub(j), base + j] {
                    if cand >= lo && cand <= hi && curve.scalar_mul(cand, pt, ops) == Point::Infinity
                    {
                        return cand;
                    }
                }
            }
        }
        giant = curve.add(giant, step, ops);
    }
    panic!("count_points_full_bsgs failed for p={p}");
}

// ---------------------------------------------------------------------------
// Univariate Polynomials over F_p[x]
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub c: Vec<u64>,
}

impl Poly {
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

    pub fn one() -> Self {
        Self { c: vec![1] }
    }

    pub fn x() -> Self {
        Self { c: vec![0, 1] }
    }

    pub fn from_coeffs(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        while c.last() == Some(&0) {
            c.pop();
        }
        Self { c }
    }

    pub fn trim(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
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

    pub fn lc(&self) -> u64 {
        *self.c.last().unwrap_or(&0)
    }

    pub fn eval(&self, x: u64, p: u64, ops: &mut OpsCounter) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = mod_add(mod_mul(acc, x, p, ops), coeff, p);
        }
        acc
    }

    pub fn deriv(&self, p: u64) -> Poly {
        if self.c.len() <= 1 {
            return Poly::zero();
        }
        let mut out = Vec::with_capacity(self.c.len() - 1);
        for (i, &coeff) in self.c.iter().enumerate().skip(1) {
            out.push(mod_mul_raw(coeff, (i as u64) % p, p));
        }
        Poly::from_coeffs(out, p)
    }
}

pub fn poly_add(a: &Poly, b: &Poly, p: u64) -> Poly {
    let n = a.c.len().max(b.c.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let av = *a.c.get(i).unwrap_or(&0);
        let bv = *b.c.get(i).unwrap_or(&0);
        out.push(mod_add(av, bv, p));
    }
    let mut res = Poly { c: out };
    res.trim();
    res
}

pub fn poly_sub(a: &Poly, b: &Poly, p: u64) -> Poly {
    let n = a.c.len().max(b.c.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let av = *a.c.get(i).unwrap_or(&0);
        let bv = *b.c.get(i).unwrap_or(&0);
        out.push(mod_sub(av, bv, p));
    }
    let mut res = Poly { c: out };
    res.trim();
    res
}

pub fn poly_scale(a: &Poly, s: u64, p: u64, ops: &mut OpsCounter) -> Poly {
    let s = s % p;
    if s == 0 || a.is_zero() {
        return Poly::zero();
    }
    if s == 1 {
        return a.clone();
    }
    let mut out = Vec::with_capacity(a.c.len());
    for &coeff in &a.c {
        out.push(mod_mul(coeff, s, p, ops));
    }
    let mut res = Poly { c: out };
    res.trim();
    res
}

fn poly_mul_schoolbook(a: &[u64], b: &[u64], p: u64, ops: &mut OpsCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            if bv == 0 {
                continue;
            }
            let prod = mod_mul(av, bv, p, ops);
            out[i + j] = mod_add(out[i + j], prod, p);
        }
    }
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

fn poly_mul_karatsuba(a: &[u64], b: &[u64], p: u64, ops: &mut OpsCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    if a.len().min(b.len()) < 24 {
        return poly_mul_schoolbook(a, b, p, ops);
    }
    let m = a.len().max(b.len()) / 2;
    let a0 = &a[..a.len().min(m)];
    let a1 = if a.len() > m { &a[m..] } else { &[] };
    let b0 = &b[..b.len().min(m)];
    let b1 = if b.len() > m { &b[m..] } else { &[] };

    let z0 = poly_mul_karatsuba(a0, b0, p, ops);
    let z2 = poly_mul_karatsuba(a1, b1, p, ops);

    let sa_len = a0.len().max(a1.len());
    let mut sa = vec![0u64; sa_len];
    for (i, slot) in sa.iter_mut().enumerate().take(sa_len) {
        let v0 = *a0.get(i).unwrap_or(&0);
        let v1 = *a1.get(i).unwrap_or(&0);
        *slot = mod_add(v0, v1, p);
    }
    while sa.last() == Some(&0) {
        sa.pop();
    }

    let sb_len = b0.len().max(b1.len());
    let mut sb = vec![0u64; sb_len];
    for (i, slot) in sb.iter_mut().enumerate().take(sb_len) {
        let v0 = *b0.get(i).unwrap_or(&0);
        let v1 = *b1.get(i).unwrap_or(&0);
        *slot = mod_add(v0, v1, p);
    }
    while sb.last() == Some(&0) {
        sb.pop();
    }

    let mut z1 = poly_mul_karatsuba(&sa, &sb, p, ops);
    if z1.len() < z0.len().max(z2.len()) {
        z1.resize(z0.len().max(z2.len()), 0);
    }
    for (i, &v) in z0.iter().enumerate() {
        z1[i] = mod_sub(z1[i], v, p);
    }
    for (i, &v) in z2.iter().enumerate() {
        z1[i] = mod_sub(z1[i], v, p);
    }
    while z1.last() == Some(&0) {
        z1.pop();
    }

    let out_len = (a.len() + b.len()).saturating_sub(1);
    let mut out = vec![0u64; out_len];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = mod_add(out[i], v, p);
    }
    for (i, &v) in z1.iter().enumerate() {
        if i + m < out.len() {
            out[i + m] = mod_add(out[i + m], v, p);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * m < out.len() {
            out[i + 2 * m] = mod_add(out[i + 2 * m], v, p);
        }
    }
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

pub fn poly_mul(a: &Poly, b: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
    Poly {
        c: poly_mul_karatsuba(&a.c, &b.c, p, ops),
    }
}

fn poly_mul_trunc(a: &[u64], b: &[u64], max_len: usize, p: u64, ops: &mut OpsCounter) -> Vec<u64> {
    if max_len == 0 || a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let aa = &a[..a.len().min(max_len)];
    let bb = &b[..b.len().min(max_len)];
    let mut out = poly_mul_karatsuba(aa, bb, p, ops);
    if out.len() > max_len {
        out.truncate(max_len);
    }
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

/// Precomputed Newton-inverse Barrett context for fast monic polynomial reduction mod `m`.
pub struct BarrettMod {
    pub m: Poly,
    pub d: usize,
    pub inv_rev: Vec<u64>,
}

impl BarrettMod {
    pub fn new(m: &Poly, p: u64, ops: &mut OpsCounter) -> Self {
        let m_monic = poly_make_monic(m, p, ops);
        let d = m_monic.deg();
        if d < 24 {
            return Self {
                m: m_monic,
                d,
                inv_rev: Vec::new(),
            };
        }
        // rev(m) = sum_{i=0}^d m[d - i] x^i, with rev(m)[0] = 1
        let rev_m: Vec<u64> = m_monic.c.iter().rev().copied().collect();
        // Newton iteration: g_{k+1} = g_k * (2 - rev_m * g_k) mod x^{2^{k+1}}
        let mut g = vec![1u64];
        let mut prec = 1usize;
        while prec < d {
            let next_prec = (prec * 2).min(d);
            let rm_g = poly_mul_trunc(&rev_m, &g, next_prec, p, ops);
            let mut two_minus = vec![0u64; next_prec];
            two_minus[0] = mod_sub(2 % p, *rm_g.first().unwrap_or(&0), p);
            for (i, &v) in rm_g.iter().enumerate().skip(1).take(next_prec - 1) {
                two_minus[i] = mod_neg(v, p);
            }
            while two_minus.last() == Some(&0) {
                two_minus.pop();
            }
            g = poly_mul_trunc(&g, &two_minus, next_prec, p, ops);
            prec = next_prec;
        }
        Self {
            m: m_monic,
            d,
            inv_rev: g,
        }
    }

    pub fn rem(&self, a: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
        if a.c.len() <= self.d {
            return a.clone();
        }
        if self.d < 24 || a.c.len() > 2 * self.d + 1 {
            return poly_rem(a, &self.m, p, ops);
        }
        let n = a.deg();
        let k = n - self.d + 1; // degree of quotient + 1 <= d
        // rev_high(a) of length k: a[n], a[n-1], ..., a[d]
        let rev_a: Vec<u64> = a.c[self.d..=n].iter().rev().copied().collect();
        let rev_q = poly_mul_trunc(&rev_a, &self.inv_rev, k, p, ops);
        let mut q = vec![0u64; k];
        for (i, &v) in rev_q.iter().enumerate() {
            q[k - 1 - i] = v;
        }
        while q.last() == Some(&0) {
            q.pop();
        }
        // Only low `d` coefficients of q * m are needed since high terms cancel a
        let qm_low = poly_mul_trunc(&q, &self.m.c, self.d, p, ops);
        let mut r = vec![0u64; self.d];
        for (i, slot) in r.iter_mut().enumerate() {
            let av = *a.c.get(i).unwrap_or(&0);
            let qv = *qm_low.get(i).unwrap_or(&0);
            *slot = mod_sub(av, qv, p);
        }
        let mut res = Poly { c: r };
        res.trim();
        res
    }

    pub fn mul_mod(&self, a: &Poly, b: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
        let prod = poly_mul(a, b, p, ops);
        self.rem(&prod, p, ops)
    }

    pub fn pow_mod(&self, base: &Poly, exp: u64, p: u64, ops: &mut OpsCounter) -> Poly {
        if exp == 0 {
            return Poly::one();
        }
        // Special monomial skip when base == x
        if base.c.len() == 2 && base.c[0] == 0 && base.c[1] == 1 {
            let bits = 64 - exp.leading_zeros();
            let mut cur_exp = 0u64;
            let mut idx = bits;
            // Accumulate top bits while cur_exp < d
            while idx > 0 {
                let nxt = (cur_exp << 1) | ((exp >> (idx - 1)) & 1);
                if (nxt as usize) >= self.d {
                    break;
                }
                cur_exp = nxt;
                idx -= 1;
            }
            let mut c = vec![0u64; cur_exp as usize + 1];
            c[cur_exp as usize] = 1;
            let mut res = Poly { c };
            while idx > 0 {
                idx -= 1;
                res = self.mul_mod(&res, &res, p, ops);
                if (exp >> idx) & 1 == 1 {
                    // Multiply by x (pure shift + 1 subtraction, zero poly_mul!)
                    if !res.is_zero() {
                        res.c.insert(0, 0);
                        if res.c.len() > self.d {
                            let top = res.c.pop().unwrap();
                            if top != 0 {
                                for (i, &mc) in self.m.c.iter().enumerate().take(self.d) {
                                    if mc != 0 {
                                        let prod = mod_mul(top, mc, p, ops);
                                        res.c[i] = mod_sub(res.c[i], prod, p);
                                    }
                                }
                            }
                            res.trim();
                        }
                    }
                }
            }
            return res;
        }
        // 3-bit fixed window exponentiation
        let b1 = self.rem(base, p, ops);
        let mut tbl = Vec::with_capacity(8);
        tbl.push(Poly::one());
        tbl.push(b1.clone());
        for i in 2..8 {
            let nxt = self.mul_mod(&tbl[i - 1], &b1, p, ops);
            tbl.push(nxt);
        }
        let bits = (64 - exp.leading_zeros()) as usize;
        let mut res = Poly::one();
        let mut pos = bits;
        while pos > 0 {
            let w = pos.min(3);
            pos -= w;
            if res != Poly::one() {
                for _ in 0..w {
                    res = self.mul_mod(&res, &res, p, ops);
                }
            }
            let digit = ((exp >> pos) & ((1u64 << w) - 1)) as usize;
            if digit > 0 {
                if res == Poly::one() {
                    res = tbl[digit].clone();
                } else {
                    res = self.mul_mod(&res, &tbl[digit], p, ops);
                }
            }
        }
        res
    }

    pub fn compose_mod(&self, f: &Poly, g: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
        if f.is_zero() {
            return Poly::zero();
        }
        let d = f.c.len();
        if d == 1 {
            return f.clone();
        }
        let k = (isqrt_u64(d as u64) as usize).max(1);
        let mut gpows = Vec::with_capacity(k + 1);
        gpows.push(Poly::one());
        let g_red = self.rem(g, p, ops);
        gpows.push(g_red.clone());
        for i in 2..=k {
            let nxt = self.mul_mod(&gpows[i - 1], &g_red, p, ops);
            gpows.push(nxt);
        }
        let gk = &gpows[k];
        let blocks = d.div_ceil(k);
        let mut acc = Poly::zero();
        for blk in (0..blocks).rev() {
            if !acc.is_zero() {
                acc = self.mul_mod(&acc, gk, p, ops);
            }
            let lo = blk * k;
            let hi = (lo + k).min(d);
            let mut chunk = Poly::zero();
            for (j, &coeff) in f.c[lo..hi].iter().enumerate() {
                if coeff != 0 {
                    let term = poly_scale(&gpows[j], coeff, p, ops);
                    chunk = poly_add(&chunk, &term, p);
                }
            }
            acc = poly_add(&acc, &chunk, p);
        }
        self.rem(&acc, p, ops)
    }
}

pub fn poly_make_monic(a: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
    if a.is_zero() || a.lc() == 1 {
        return a.clone();
    }
    let inv_lc = mod_inv(a.lc(), p, ops).expect("nonzero lc");
    poly_scale(a, inv_lc, p, ops)
}

pub fn poly_div_rem(a: &Poly, b: &Poly, p: u64, ops: &mut OpsCounter) -> (Poly, Poly) {
    assert!(!b.is_zero(), "division by zero poly");
    if a.is_zero() || a.c.len() < b.c.len() {
        return (Poly::zero(), a.clone());
    }
    let db = b.deg();
    let inv_lb = if b.lc() == 1 {
        1
    } else {
        mod_inv(b.lc(), p, ops).expect("nonzero lc")
    };
    let mut rem = a.c.clone();
    let mut quot = vec![0u64; a.c.len() - b.c.len() + 1];
    for i in (db..a.c.len()).rev() {
        let coeff = rem[i];
        if coeff == 0 {
            continue;
        }
        let q = if inv_lb == 1 {
            coeff
        } else {
            mod_mul(coeff, inv_lb, p, ops)
        };
        quot[i - db] = q;
        rem[i] = 0;
        for j in 0..db {
            let bj = b.c[j];
            if bj != 0 {
                let prod = mod_mul(q, bj, p, ops);
                rem[i - db + j] = mod_sub(rem[i - db + j], prod, p);
            }
        }
    }
    let mut qp = Poly { c: quot };
    let mut rp = Poly { c: rem };
    qp.trim();
    rp.trim();
    (qp, rp)
}

pub fn poly_rem(a: &Poly, b: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
    poly_div_rem(a, b, p, ops).1
}

pub fn poly_mul_mod(a: &Poly, b: &Poly, m: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
    let prod = poly_mul(a, b, p, ops);
    poly_rem(&prod, m, p, ops)
}

pub fn poly_gcd(a: &Poly, b: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
    let mut r0 = a.clone();
    let mut r1 = b.clone();
    while !r1.is_zero() {
        let r2 = poly_rem(&r0, &r1, p, ops);
        r0 = r1;
        r1 = r2;
    }
    poly_make_monic(&r0, p, ops)
}

/// Returns Ok(inv) with a * inv == 1 mod m, or Err(g) where g = gcd(a, m) has deg >= 1.
pub fn poly_inv_mod(a: &Poly, m: &Poly, p: u64, ops: &mut OpsCounter) -> Result<Poly, Poly> {
    let mut old_r = poly_rem(a, m, p, ops);
    let mut r = m.clone();
    let mut old_s = Poly::one();
    let mut s = Poly::zero();
    while !r.is_zero() {
        let (q, rem) = poly_div_rem(&old_r, &r, p, ops);
        old_r = r;
        r = rem;
        let qs = poly_mul(&q, &s, p, ops);
        let new_s = poly_sub(&old_s, &qs, p);
        old_s = s;
        s = new_s;
    }
    if old_r.is_zero() || old_r.deg() > 0 {
        return Err(poly_make_monic(&old_r, p, ops));
    }
    let inv_c = mod_inv(old_r.lc(), p, ops).expect("nonzero constant gcd");
    Ok(poly_rem(&poly_scale(&old_s, inv_c, p, ops), m, p, ops))
}

pub fn poly_pow_mod(base: &Poly, mut exp: u64, m: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
    let mut res = Poly::one();
    let mut b = poly_rem(base, m, p, ops);
    while exp > 0 {
        if exp & 1 == 1 {
            res = poly_mul_mod(&res, &b, m, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            b = poly_mul_mod(&b, &b, m, p, ops);
        }
    }
    res
}

/// Brent-Kung baby-step giant-step modular composition: computes f(g(x)) mod h(x).
pub fn poly_compose_mod(f: &Poly, g: &Poly, h: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
    if f.is_zero() {
        return Poly::zero();
    }
    let d = f.c.len();
    if d == 1 {
        return f.clone();
    }
    let k = (isqrt_u64(d as u64) as usize).max(1);
    let mut gpows = Vec::with_capacity(k + 1);
    gpows.push(Poly::one());
    let g_red = poly_rem(g, h, p, ops);
    gpows.push(g_red.clone());
    for i in 2..=k {
        let nxt = poly_mul_mod(&gpows[i - 1], &g_red, h, p, ops);
        gpows.push(nxt);
    }
    let gk = &gpows[k];
    let blocks = d.div_ceil(k);
    let mut acc = Poly::zero();
    for blk in (0..blocks).rev() {
        if !acc.is_zero() {
            acc = poly_mul_mod(&acc, gk, h, p, ops);
        }
        let lo = blk * k;
        let hi = (lo + k).min(d);
        let mut chunk = Poly::zero();
        for (j, &coeff) in f.c[lo..hi].iter().enumerate() {
            if coeff != 0 {
                let term = poly_scale(&gpows[j], coeff, p, ops);
                chunk = poly_add(&chunk, &term, p);
            }
        }
        acc = poly_add(&acc, &chunk, p);
    }
    poly_rem(&acc, h, p, ops)
}

// ---------------------------------------------------------------------------
// Cantor-Zassenhaus Factorization over F_p[x] (overflow-proof for all d)
// ---------------------------------------------------------------------------

fn poly_norm_p_pow_d(a: &Poly, d: usize, g: &Poly, p: u64, ops: &mut OpsCounter) -> Poly {
    // Computes a^{(p^d - 1)/2} mod g = prod_{i=0}^{d-1} (a^{(p-1)/2})^{p^i} mod g
    let b = poly_pow_mod(a, (p - 1) / 2, g, p, ops);
    let mut acc = b.clone();
    let mut cur = b;
    for _ in 1..d {
        cur = poly_pow_mod(&cur, p, g, p, ops);
        acc = poly_mul_mod(&acc, &cur, g, p, ops);
    }
    acc
}

fn cz_equal_degree(
    f: &Poly,
    d: usize,
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpsCounter,
    out: &mut Vec<Poly>,
) {
    let mut stack = vec![poly_make_monic(f, p, ops)];
    while let Some(cur) = stack.pop() {
        if cur.deg() == d {
            out.push(cur);
            continue;
        }
        let mut split_done = false;
        for _attempt in 0..256 {
            let deg_a = rng.range(1, cur.deg() as u64) as usize;
            let mut coeffs = Vec::with_capacity(deg_a + 1);
            for _ in 0..=deg_a {
                coeffs.push(rng.range(0, p));
            }
            let a = Poly::from_coeffs(coeffs, p);
            if a.deg() == 0 {
                continue;
            }
            let g1 = poly_gcd(&a, &cur, p, ops);
            if g1.deg() > 0 && g1.deg() < cur.deg() {
                let (q, _) = poly_div_rem(&cur, &g1, p, ops);
                stack.push(poly_make_monic(&g1, p, ops));
                stack.push(poly_make_monic(&q, p, ops));
                split_done = true;
                break;
            }
            let w = poly_sub(&poly_norm_p_pow_d(&a, d, &cur, p, ops), &Poly::one(), p);
            let g2 = poly_gcd(&w, &cur, p, ops);
            if g2.deg() > 0 && g2.deg() < cur.deg() {
                let (q, _) = poly_div_rem(&cur, &g2, p, ops);
                stack.push(poly_make_monic(&g2, p, ops));
                stack.push(poly_make_monic(&q, p, ops));
                split_done = true;
                break;
            }
        }
        assert!(split_done, "CZ EDF failed to split degree-{} poly", cur.deg());
    }
}

/// Complete Cantor-Zassenhaus factorization of a square-free polynomial over F_p[x].
/// Returns sorted list of monic irreducible factors (degree, poly).
pub fn poly_factor_cz_sqfree(
    f: &Poly,
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpsCounter,
) -> Vec<Poly> {
    let mut rem = poly_make_monic(f, p, ops);
    let mut irreds = Vec::new();
    let mut x_pow = Poly::x();
    let mut d = 1usize;
    while rem.deg() >= 2 * d {
        x_pow = poly_pow_mod(&x_pow, p, &rem, p, ops);
        let diff = poly_sub(&x_pow, &Poly::x(), p);
        let g = poly_gcd(&diff, &rem, p, ops);
        if g.deg() > 0 {
            cz_equal_degree(&g, d, p, rng, ops, &mut irreds);
            let (q, r) = poly_div_rem(&rem, &g, p, ops);
            debug_assert!(r.is_zero());
            rem = poly_make_monic(&q, p, ops);
            x_pow = poly_rem(&x_pow, &rem, p, ops);
        }
        d += 1;
    }
    if rem.deg() > 0 {
        irreds.push(rem);
    }
    irreds.sort_by(|a, b| a.deg().cmp(&b.deg()).then_with(|| a.c.cmp(&b.c)));
    irreds
}

/// Extracts all F_p-roots of polynomial f(x) using gcd(f, x^p - x) + Cantor-Zassenhaus.
pub fn poly_fp_roots(f: &Poly, p: u64, rng: &mut SplitMix64, ops: &mut OpsCounter) -> Vec<u64> {
    if f.is_zero() || f.deg() == 0 {
        return Vec::new();
    }
    let m = poly_make_monic(f, p, ops);
    let xp = poly_pow_mod(&Poly::x(), p, &m, p, ops);
    let g = poly_gcd(&poly_sub(&xp, &Poly::x(), p), &m, p, ops);
    if g.deg() == 0 {
        return Vec::new();
    }
    let mut lin_factors = Vec::new();
    cz_equal_degree(&g, 1, p, rng, ops, &mut lin_factors);
    let mut roots: Vec<u64> = lin_factors
        .into_iter()
        .map(|lf| mod_neg(*lf.c.first().unwrap_or(&0), p))
        .collect();
    roots.sort_unstable();
    roots.dedup();
    roots
}

// ---------------------------------------------------------------------------
// Reduced Division Polynomials tilde_psi_n(x) & Scalar Multiplication Maps
// ---------------------------------------------------------------------------

/// Computes reduced division polynomials tilde_psi_0..=max_n over F_p[x]:
///   psi_n = tilde_psi_n        (n odd)
///   psi_n = 2*y * tilde_psi_n  (n even)
pub fn div_poly_table(curve: &Curve, max_n: usize, ops: &mut OpsCounter) -> Vec<Poly> {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let f2 = Poly::from_coeffs(
        vec![
            mod_mul_raw(4 % p, b, p),
            mod_mul_raw(4 % p, a, p),
            0,
            4 % p,
        ],
        p,
    );
    let f2_sq = poly_mul(&f2, &f2, p, ops);

    let mut t = vec![Poly::zero(); max_n.max(4) + 1];
    t[0] = Poly::zero();
    t[1] = Poly::one();
    t[2] = Poly::one();
    // tilde_psi_3 = 3 x^4 + 6 A x^2 + 12 B x - A^2
    let a2 = mod_mul(a, a, p, ops);
    t[3] = Poly::from_coeffs(
        vec![
            mod_neg(a2, p),
            mod_mul_raw(12 % p, b, p),
            mod_mul_raw(6 % p, a, p),
            0,
            3 % p,
        ],
        p,
    );
    // tilde_psi_4 = 2 x^6 + 10 A x^4 + 40 B x^3 - 10 A^2 x^2 - 8 A B x - 2 A^3 - 16 B^2
    let a3 = mod_mul(a2, a, p, ops);
    let b2 = mod_mul(b, b, p, ops);
    let ab = mod_mul(a, b, p, ops);
    let c0 = mod_neg(
        mod_add(mod_mul_raw(2 % p, a3, p), mod_mul_raw(16 % p, b2, p), p),
        p,
    );
    t[4] = Poly::from_coeffs(
        vec![
            c0,
            mod_neg(mod_mul_raw(8 % p, ab, p), p),
            mod_neg(mod_mul_raw(10 % p, a2, p), p),
            mod_mul_raw(40 % p, b, p),
            mod_mul_raw(10 % p, a, p),
            0,
            2 % p,
        ],
        p,
    );

    for n in 5..=max_n {
        if n % 2 == 1 {
            let m = n / 2;
            let pm2 = poly_mul(&t[m], &t[m], p, ops);
            let pm3 = poly_mul(&pm2, &t[m], p, ops);
            let pm1_2 = poly_mul(&t[m + 1], &t[m + 1], p, ops);
            let pm1_3 = poly_mul(&pm1_2, &t[m + 1], p, ops);
            let left = poly_mul(&t[m + 2], &pm3, p, ops);
            let right = poly_mul(&t[m - 1], &pm1_3, p, ops);
            t[n] = if m % 2 == 1 {
                let r_scaled = poly_mul(&f2_sq, &right, p, ops);
                poly_sub(&left, &r_scaled, p)
            } else {
                let l_scaled = poly_mul(&f2_sq, &left, p, ops);
                poly_sub(&l_scaled, &right, p)
            };
        } else {
            let m = n / 2;
            let pm_1_sq = poly_mul(&t[m - 1], &t[m - 1], p, ops);
            let pm_p1_sq = poly_mul(&t[m + 1], &t[m + 1], p, ops);
            let left = poly_mul(&t[m + 2], &pm_1_sq, p, ops);
            let right = poly_mul(&t[m - 2], &pm_p1_sq, p, ops);
            let diff = poly_sub(&left, &right, p);
            t[n] = poly_mul(&t[m], &diff, p, ops);
        }
    }
    t.truncate(max_n + 1);
    t
}

/// Rational expressions (num_x, den_x, num_y, den_y) for [m](x, y) = (num_x/den_x, y * num_y/den_y) mod h.
pub fn scalar_mul_rat_mod(
    curve: &Curve,
    psi: &[Poly],
    m: usize,
    h: &Poly,
    ops: &mut OpsCounter,
) -> (Poly, Poly, Poly, Poly) {
    let p = curve.p;
    let f2 = Poly::from_coeffs(
        vec![
            mod_mul_raw(4 % p, curve.b, p),
            mod_mul_raw(4 % p, curve.a, p),
            0,
            4 % p,
        ],
        p,
    );
    let x_poly = Poly::x();
    let psi_m = poly_rem(&psi[m], h, p, ops);
    let psi_m_sq = poly_mul_mod(&psi_m, &psi_m, h, p, ops);
    let psi_m_4 = poly_mul_mod(&psi_m_sq, &psi_m_sq, h, p, ops);
    let psi_prev = poly_rem(&psi[m - 1], h, p, ops);
    let psi_next = poly_rem(&psi[m + 1], h, p, ops);
    let prod_pn = poly_mul_mod(&psi_prev, &psi_next, h, p, ops);
    let psi_2m = poly_rem(&psi[2 * m], h, p, ops);

    if m % 2 == 1 {
        let den_x = psi_m_sq;
        let sub_term = poly_mul_mod(&f2, &prod_pn, h, p, ops);
        let num_x = poly_sub(&poly_mul_mod(&x_poly, &den_x, h, p, ops), &sub_term, p);
        let num_y = psi_2m;
        let den_y = psi_m_4;
        (num_x, den_x, num_y, den_y)
    } else {
        let den_x = poly_mul_mod(&f2, &psi_m_sq, h, p, ops);
        let num_x = poly_sub(&poly_mul_mod(&x_poly, &den_x, h, p, ops), &prod_pn, p);
        let f2_sq = poly_mul_mod(&f2, &f2, h, p, ops);
        let num_y = psi_2m;
        let den_y = poly_mul_mod(&f2_sq, &psi_m_4, h, p, ops);
        (num_x, den_x, num_y, den_y)
    }
}

// ---------------------------------------------------------------------------
// Exact Zero-Dep Schoof Point Counting over F_p[x]/(psi_ell(x)) + CRT
// ---------------------------------------------------------------------------

fn mod_inv_or_split(u: &Poly, h: &mut Poly, p: u64, ops: &mut OpsCounter) -> Option<Poly> {
    match poly_inv_mod(u, h, p, ops) {
        Ok(inv) => Some(inv),
        Err(g) => {
            if g.deg() > 0 && g.deg() < h.deg() {
                *h = g;
            }
            None
        }
    }
}

/// Computes Frobenius trace t mod ell for a prime ell >= 2 using exact division polynomials.
pub fn schoof_t_mod_ell(curve: &Curve, ell: u64, psi: &[Poly], ops: &mut OpsCounter) -> u64 {
    let p = curve.p;
    let f = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1], p);
    if ell == 2 {
        let xp = poly_pow_mod(&Poly::x(), p, &f, p, ops);
        let g = poly_gcd(&poly_sub(&xp, &Poly::x(), p), &f, p, ops);
        return if g.deg() > 0 { 0 } else { 1 };
    }

    let ell_u = ell as usize;
    let mut h = poly_make_monic(&psi[ell_u], p, ops);
    let q_raw = p % ell;
    assert!(q_raw > 0, "p must not be divisible by Schoof prime ell");
    let half_ell = (ell - 1) / 2;
    let (q_mod, q_neg) = if q_raw <= half_ell {
        (q_raw as usize, false)
    } else {
        ((ell - q_raw) as usize, true)
    };

    for iter_guard in 0..32u32 {
        assert!(h.deg() >= 1, "Schoof h collapsed to deg 0 for ell={ell}, p={p}, iter={iter_guard}");
        let bm = BarrettMod::new(&h, p, ops);
        let x1 = bm.pow_mod(&Poly::x(), p, p, ops);
        let y1 = bm.pow_mod(&f, (p - 1) / 2, p, ops);
        let x2 = bm.compose_mod(&x1, &x1, p, ops);
        let y1_p = bm.compose_mod(&y1, &x1, p, ops);
        let y2 = bm.mul_mod(&y1_p, &y1, p, ops);

        let (nx_q, dx_q, ny_q_raw, dy_q) = scalar_mul_rat_mod(curve, psi, q_mod, &h, ops);
        let ny_q = if q_neg {
            poly_sub(&Poly::zero(), &ny_q_raw, p)
        } else {
            ny_q_raw
        };

        // Check if pi^2(P) == +/- [q]P on some factor of h
        let diff_x2 = poly_sub(&poly_mul_mod(&x2, &dx_q, &h, p, ops), &nx_q, p);
        let gx = poly_gcd(&diff_x2, &h, p, ops);
        if gx.deg() > 0 {
            let diff_y2 = poly_sub(&poly_mul_mod(&y2, &dy_q, &gx, p, ops), &ny_q, p);
            let gy = poly_gcd(&diff_y2, &gx, p, ops);
            if gy.deg() == 0 {
                // pi^2(P) = -[q]P => pi^2 + q = 0 => t == 0 mod ell
                return 0;
            }
            // pi^2(P) = +[q]P on gy => q is a square mod ell, pi(P) = +/- [w]P, t == +/- 2w mod ell
            let w_opt = (1..=half_ell).find(|&w| (w * w) % ell == q_raw);
            let w = w_opt.expect("q must be a QR mod ell when pi^2 = +q");
            let (nx_w, dx_w, ny_w, dy_w) = scalar_mul_rat_mod(curve, psi, w as usize, &gy, ops);
            let gx_w = poly_gcd(
                &poly_sub(&poly_mul_mod(&x1, &dx_w, &gy, p, ops), &nx_w, p),
                &gy,
                p,
                ops,
            );
            if gx_w.deg() == 0 {
                // Unexpected split; restrict h to complement and retry
                let (rem_h, _) = poly_div_rem(&h, &gy, p, ops);
                h = poly_make_monic(&rem_h, p, ops);
                continue;
            }
            let gy_w = poly_gcd(
                &poly_sub(&poly_mul_mod(&y1, &dy_w, &gx_w, p, ops), &ny_w, p),
                &gx_w,
                p,
                ops,
            );
            return if gy_w.deg() > 0 {
                (2 * w) % ell
            } else {
                (ell - (2 * w) % ell) % ell
            };
        }

        // Case 2: x(pi^2(P)) != x([q]P) on all of h. Compute S = pi^2(P) + [q]P = (xs, ys*y).
        let Some(inv_dx_q) = mod_inv_or_split(&dx_q, &mut h, p, ops) else {
            continue;
        };
        let Some(inv_dy_q) = mod_inv_or_split(&dy_q, &mut h, p, ops) else {
            continue;
        };
        let xq = poly_mul_mod(&nx_q, &inv_dx_q, &h, p, ops);
        let yq = poly_mul_mod(&ny_q, &inv_dy_q, &h, p, ops);
        let dx_s = poly_sub(&x2, &xq, p);
        let Some(inv_dx_s) = mod_inv_or_split(&dx_s, &mut h, p, ops) else {
            continue;
        };
        let lam_s = poly_mul_mod(&poly_sub(&y2, &yq, p), &inv_dx_s, &h, p, ops);
        let lam_s2 = poly_mul_mod(&lam_s, &lam_s, &h, p, ops);
        let xs = poly_sub(
            &poly_sub(&poly_mul_mod(&lam_s2, &f, &h, p, ops), &x2, p),
            &xq,
            p,
        );
        let ys = poly_sub(&poly_mul_mod(&lam_s, &poly_sub(&x2, &xs, p), &h, p, ops), &y2, p);

        // Incrementally step T_t = [t] pi(P) for t = 1..=(ell-1)/2
        let mut xt = x1.clone();
        let mut yt = y1.clone();
        let mut restarted = false;
        let half = (ell - 1) / 2;
        for t in 1..=half {
            let gx_t = poly_gcd(&poly_sub(&xs, &xt, p), &h, p, ops);
            if gx_t.deg() > 0 {
                let gy_t = poly_gcd(&poly_sub(&ys, &yt, p), &gx_t, p, ops);
                return if gy_t.deg() > 0 { t } else { ell - t };
            }
            if t < half {
                if t == 1 {
                    // Double T_1 = (x1, y1 * y)
                    let x1_sq = poly_mul_mod(&x1, &x1, &h, p, ops);
                    let num = poly_add(
                        &poly_scale(&x1_sq, 3 % p, p, ops),
                        &Poly::constant(curve.a, p),
                        p,
                    );
                    let den = poly_mul_mod(&poly_scale(&y1, 2 % p, p, ops), &f, &h, p, ops);
                    let Some(inv_den) = mod_inv_or_split(&den, &mut h, p, ops) else {
                        restarted = true;
                        break;
                    };
                    let lam = poly_mul_mod(&num, &inv_den, &h, p, ops);
                    let lam2 = poly_mul_mod(&lam, &lam, &h, p, ops);
                    let x_nxt = poly_sub(
                        &poly_mul_mod(&lam2, &f, &h, p, ops),
                        &poly_scale(&x1, 2 % p, p, ops),
                        p,
                    );
                    let y_nxt =
                        poly_sub(&poly_mul_mod(&lam, &poly_sub(&x1, &x_nxt, p), &h, p, ops), &y1, p);
                    xt = x_nxt;
                    yt = y_nxt;
                } else {
                    // Add T_t + T_1
                    let dx = poly_sub(&xt, &x1, p);
                    let Some(inv_dx) = mod_inv_or_split(&dx, &mut h, p, ops) else {
                        restarted = true;
                        break;
                    };
                    let lam = poly_mul_mod(&poly_sub(&yt, &y1, p), &inv_dx, &h, p, ops);
                    let lam2 = poly_mul_mod(&lam, &lam, &h, p, ops);
                    let x_nxt = poly_sub(
                        &poly_sub(&poly_mul_mod(&lam2, &f, &h, p, ops), &xt, p),
                        &x1,
                        p,
                    );
                    let y_nxt =
                        poly_sub(&poly_mul_mod(&lam, &poly_sub(&xt, &x_nxt, p), &h, p, ops), &yt, p);
                    xt = x_nxt;
                    yt = y_nxt;
                }
            }
        }
        if !restarted {
            panic!("Schoof failed to find t mod {ell} for curve p={p}");
        }
    }
    panic!("Schoof exceeded 32 splits for ell={ell}, p={p}, h_deg={}", h.deg());
}

#[derive(Clone, Debug)]
pub struct SchoofResult {
    pub order: u64,
    pub trace: i64,
    pub primes_used: Vec<u64>,
    pub residues: Vec<(u64, u64)>,
    pub modulus_prod: u64,
}

/// Full zero-dep Schoof point counting using primes from `primes` until prod > 4*sqrt(p).
pub fn schoof_count_points(curve: &Curve, primes: &[u64], ops: &mut OpsCounter) -> SchoofResult {
    let bound = 4 * isqrt_u64(curve.p) + 1;
    let mut primes_used = Vec::new();
    let mut prod = 1u64;
    for &ell in primes {
        primes_used.push(ell);
        prod = prod.saturating_mul(ell);
        if prod > bound {
            break;
        }
    }
    assert!(
        prod > bound,
        "Schoof prime set product {prod} <= 4*sqrt(p)+1 ({bound})"
    );
    let max_ell = *primes_used.last().unwrap_or(&3) as usize;
    let psi = div_poly_table(curve, max_ell.max(4), ops);

    let mut residues = Vec::with_capacity(primes_used.len());
    let mut cur_r = 0i128;
    let mut cur_m = 1i128;
    for &ell in &primes_used {
        let t_ell = schoof_t_mod_ell(curve, ell, &psi, ops);
        residues.push((ell, t_ell));
        let (nr, nm) = crt_pair(cur_r, cur_m, t_ell as i128, ell as i128);
        cur_r = nr;
        cur_m = nm;
    }
    let trace = if cur_r * 2 > cur_m {
        (cur_r - cur_m) as i64
    } else {
        cur_r as i64
    };
    let order = (curve.p as i128 + 1 - trace as i128) as u64;
    SchoofResult {
        order,
        trace,
        primes_used,
        residues,
        modulus_prod: cur_m as u64,
    }
}

// ---------------------------------------------------------------------------
// Elkies vs Atkin Classification, Eigenvalue Kernel Extraction & Kohel-Velu
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PrimeClass {
    Elkies,
    Atkin,
    Ramified,
}

#[derive(Clone, Debug)]
pub struct ElkiesAudit {
    pub ell: u64,
    pub class: PrimeClass,
    pub disc_mod_ell: u64,
    pub eigenvalues: Option<(u64, u64)>,
    pub vieta_ok: bool,
    pub kernel_h1: Option<Poly>,
    pub kernel_h2: Option<Poly>,
    pub cz_factor_degrees: Vec<usize>,
    pub cz_verified: bool,
}

pub fn classify_prime_elkies_atkin(p: u64, trace: i64, ell: u64) -> (PrimeClass, u64) {
    let t_mod = trace.rem_euclid(ell as i64) as u64;
    let p_mod = p % ell;
    let disc = (t_mod * t_mod + 4 * ell - (4 * p_mod) % ell) % ell;
    let leg = legendre_raw(disc, ell);
    let cls = match leg {
        1 => PrimeClass::Elkies,
        -1 => PrimeClass::Atkin,
        _ => PrimeClass::Ramified,
    };
    (cls, disc)
}

/// Extracts exact Elkies degree-(ell-1)/2 kernel factors h_1(x), h_2(x) | tilde_psi_ell(x)
/// and cross-verifies against complete Cantor-Zassenhaus factorization over F_p[x].
pub fn audit_elkies_atkin(
    curve: &Curve,
    trace: i64,
    ell: u64,
    psi: &[Poly],
    rng: &mut SplitMix64,
    ops: &mut OpsCounter,
) -> ElkiesAudit {
    let p = curve.p;
    let (class, disc) = classify_prime_elkies_atkin(p, trace, ell);
    let h_full = poly_make_monic(&psi[ell as usize], p, ops);
    let cz_factors = poly_factor_cz_sqfree(&h_full, p, rng, ops);
    let cz_degs: Vec<usize> = cz_factors.iter().map(|f| f.deg()).collect();

    // Verify CZ product equals h_full
    let mut prod_cz = Poly::one();
    for fac in &cz_factors {
        prod_cz = poly_mul(&prod_cz, fac, p, ops);
    }
    let mut cz_ok = prod_cz == h_full;

    if class != PrimeClass::Elkies {
        return ElkiesAudit {
            ell,
            class,
            disc_mod_ell: disc,
            eigenvalues: None,
            vieta_ok: true,
            kernel_h1: None,
            kernel_h2: None,
            cz_factor_degrees: cz_degs,
            cz_verified: cz_ok,
        };
    }

    let t_mod = trace.rem_euclid(ell as i64) as u64;
    let p_mod = p % ell;
    let r = sqrt_mod_p_raw(disc, ell).expect("Elkies disc must be QR mod ell");
    let inv2 = ell.div_ceil(2);
    let l1_raw = ((t_mod + r) % ell * inv2) % ell;
    let l2_raw = ((t_mod + ell - r) % ell * inv2) % ell;
    let (lam1, lam2) = if l1_raw <= l2_raw {
        (l1_raw, l2_raw)
    } else {
        (l2_raw, l1_raw)
    };
    let vieta_ok = (lam1 + lam2) % ell == t_mod && (lam1 * lam2) % ell == p_mod;

    let f = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1], p);
    let x1 = poly_pow_mod(&Poly::x(), p, &h_full, p, ops);
    let y1 = poly_pow_mod(&f, (p - 1) / 2, &h_full, p, ops);

    let extract_kernel = |lam: u64, ops_c: &mut OpsCounter| -> Poly {
        let half = (ell - 1) / 2;
        let (m, neg_y) = if lam <= half {
            (lam as usize, false)
        } else {
            ((ell - lam) as usize, true)
        };
        let (nx, dx, ny, dy) = scalar_mul_rat_mod(curve, psi, m, &h_full, ops_c);
        let hx = poly_gcd(
            &poly_sub(&poly_mul_mod(&x1, &dx, &h_full, p, ops_c), &nx, p),
            &h_full,
            p,
            ops_c,
        );
        let ny_signed = if neg_y {
            poly_sub(&Poly::zero(), &ny, p)
        } else {
            ny
        };
        poly_gcd(
            &poly_sub(&poly_mul_mod(&y1, &dy, &hx, p, ops_c), &ny_signed, p),
            &hx,
            p,
            ops_c,
        )
    };

    let h1 = extract_kernel(lam1, ops);
    let h2 = extract_kernel(lam2, ops);
    let target_deg = ((ell - 1) / 2) as usize;

    // Verify both h1 and h2 have exact degree (ell-1)/2, divide h_full, and factor cleanly into CZ irreducibles
    let check_kernel = |hk: &Poly, ops_c: &mut OpsCounter| -> bool {
        if hk.deg() != target_deg {
            return false;
        }
        if !poly_rem(&h_full, hk, p, ops_c).is_zero() {
            return false;
        }
        // Reconstruct hk from matching CZ irreducible factors
        let mut rebuilt = Poly::one();
        for fac in &cz_factors {
            if poly_rem(hk, fac, p, ops_c).is_zero() {
                rebuilt = poly_mul(&rebuilt, fac, p, ops_c);
            }
        }
        rebuilt == *hk
    };
    cz_ok = cz_ok && check_kernel(&h1, ops) && check_kernel(&h2, ops) && h1 != h2;

    ElkiesAudit {
        ell,
        class,
        disc_mod_ell: disc,
        eigenvalues: Some((lam1, lam2)),
        vieta_ok,
        kernel_h1: Some(h1),
        kernel_h2: Some(h2),
        cz_factor_degrees: cz_degs,
        cz_verified: cz_ok,
    }
}

/// Exact SEA Elkies trace recovery t mod ell given ONLY the degree-(ell-1)/2 kernel polynomial h_ell(x):
/// Finds eigenvalue lambda in F_ell^* with pi(P) = [lambda]P on ker(h_ell), then t = lambda + p/lambda mod ell.
pub fn sea_t_mod_ell_from_kernel(
    curve: &Curve,
    ell: u64,
    h_ell: &Poly,
    psi: &[Poly],
    ops: &mut OpsCounter,
) -> (u64, u64) {
    let p = curve.p;
    let h = poly_make_monic(h_ell, p, ops);
    let f = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1], p);
    let bm = BarrettMod::new(&h, p, ops);
    let x1 = bm.pow_mod(&Poly::x(), p, p, ops);
    let y1 = bm.pow_mod(&f, (p - 1) / 2, p, ops);
    let half = (ell - 1) / 2;
    for m in 1..=half {
        let (nx, dx, ny, dy) = scalar_mul_rat_mod(curve, psi, m as usize, &h, ops);
        let diff_x = poly_sub(&bm.mul_mod(&x1, &dx, p, ops), &nx, p);
        if diff_x.is_zero() {
            let diff_y = poly_sub(&bm.mul_mod(&y1, &dy, p, ops), &ny, p);
            let lam = if diff_y.is_zero() { m } else { ell - m };
            let inv_lam = mod_inv_raw(lam, ell).expect("nonzero eigenvalue mod ell");
            let t_mod = (lam + ((p % ell) * inv_lam) % ell) % ell;
            return (lam, t_mod);
        }
    }
    panic!("sea_t_mod_ell_from_kernel failed to match eigenvalue for ell={ell}");
}

/// Fast Elkies kernel extraction (without full CZ) for timed Elkies pushforward rho.
pub fn extract_first_elkies_kernel(
    curve: &Curve,
    trace: i64,
    ell: u64,
    ops: &mut OpsCounter,
) -> Option<(u64, Poly)> {
    let p = curve.p;
    let (cls, disc) = classify_prime_elkies_atkin(p, trace, ell);
    if cls != PrimeClass::Elkies {
        return None;
    }
    let t_mod = trace.rem_euclid(ell as i64) as u64;
    let r = sqrt_mod_p_raw(disc, ell)?;
    let inv2 = ell.div_ceil(2);
    let lam = ((t_mod + r) % ell * inv2) % ell;

    let psi = div_poly_table(curve, (ell as usize).max(4), ops);
    let h_full = poly_make_monic(&psi[ell as usize], p, ops);
    let f = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1], p);
    let x1 = poly_pow_mod(&Poly::x(), p, &h_full, p, ops);
    let y1 = poly_pow_mod(&f, (p - 1) / 2, &h_full, p, ops);

    let half = (ell - 1) / 2;
    let (m, neg_y) = if lam <= half {
        (lam as usize, false)
    } else {
        ((ell - lam) as usize, true)
    };
    let (nx, dx, ny, dy) = scalar_mul_rat_mod(curve, &psi, m, &h_full, ops);
    let hx = poly_gcd(
        &poly_sub(&poly_mul_mod(&x1, &dx, &h_full, p, ops), &nx, p),
        &h_full,
        p,
        ops,
    );
    let ny_signed = if neg_y {
        poly_sub(&Poly::zero(), &ny, p)
    } else {
        ny
    };
    let hk = poly_gcd(
        &poly_sub(&poly_mul_mod(&y1, &dy, &hx, p, ops), &ny_signed, p),
        &hx,
        p,
        ops,
    );
    if hk.deg() == ((ell - 1) / 2) as usize {
        Some((lam, hk))
    } else {
        None
    }
}

/// Kohel-Velu rational ell-isogeny phi_ell: E -> E' directly from monic degree-(ell-1)/2 kernel h(x).
#[derive(Clone, Debug)]
pub struct VeluIsogeny {
    pub src: Curve,
    pub dst: Curve,
    pub ell: u64,
    pub kernel: Poly,
    pub num_x: Poly,
    pub num_y_fac: Poly,
}

impl VeluIsogeny {
    pub fn from_kernel(curve: &Curve, kernel_raw: &Poly, ops: &mut OpsCounter) -> Self {
        let p = curve.p;
        let h = poly_make_monic(kernel_raw, p, ops);
        let d = h.deg();
        let ell = (2 * d + 1) as u64;
        assert!(d >= 1, "Velu kernel degree must be >= 1");

        // Monic h(x) = x^d + c_{d-1} x^{d-1} + c_{d-2} x^{d-2} + c_{d-3} x^{d-3} + ...
        let c1 = h.c[d - 1];
        let c2 = if d >= 2 { h.c[d - 2] } else { 0 };
        let c3 = if d >= 3 { h.c[d - 3] } else { 0 };

        // Power sums of roots of h(x):
        let p1 = mod_neg(c1, p);
        let c1_sq = mod_mul(c1, c1, p, ops);
        let p2 = mod_sub(c1_sq, mod_mul_raw(2 % p, c2, p), p);
        let c1_cu = mod_mul(c1_sq, c1, p, ops);
        let c1_c2 = mod_mul(c1, c2, p, ops);
        let p3 = mod_sub(
            mod_add(mod_neg(c1_cu, p), mod_mul_raw(3 % p, c1_c2, p), p),
            mod_mul_raw(3 % p, c3, p),
            p,
        );

        let d_mod = (d as u64) % p;
        let v = mod_add(
            mod_mul_raw(6 % p, p2, p),
            mod_mul(mod_mul_raw(2 % p, d_mod, p), curve.a, p, ops),
            p,
        );
        let w = mod_add(
            mod_add(
                mod_mul_raw(10 % p, p3, p),
                mod_mul(mod_mul_raw(6 % p, curve.a, p), p1, p, ops),
                p,
            ),
            mod_mul(mod_mul_raw(4 % p, d_mod, p), curve.b, p, ops),
            p,
        );

        let a_dst = mod_sub(curve.a, mod_mul_raw(5 % p, v, p), p);
        let b_dst = mod_sub(curve.b, mod_mul_raw(7 % p, w, p), p);
        let dst = Curve {
            p,
            a: a_dst,
            b: b_dst,
        };

        // Precompute rational map polynomials:
        //   N(x) = (ell*x - 2*p1)*h^2 - 2*f'*h'*h + 4*f*(h'^2 - h*h'')
        //   D_y(x) = N'(x)*h(x) - 2*N(x)*h'(x)
        // so phi(x, y) = (N(x) / h(x)^2, y * D_y(x) / h(x)^3).
        let f = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1], p);
        let f_prime = f.deriv(p);
        let h_prime = h.deriv(p);
        let h_dprime = h_prime.deriv(p);
        let h_sq = poly_mul(&h, &h, p, ops);

        let lin = Poly::from_coeffs(vec![mod_neg(mod_mul_raw(2 % p, p1, p), p), ell % p], p);
        let term1 = poly_mul(&lin, &h_sq, p, ops);

        let term2 = poly_scale(
            &poly_mul(&poly_mul(&f_prime, &h_prime, p, ops), &h, p, ops),
            2 % p,
            p,
            ops,
        );

        let h_prime_sq = poly_mul(&h_prime, &h_prime, p, ops);
        let h_hdprime = poly_mul(&h, &h_dprime, p, ops);
        let term3 = poly_scale(
            &poly_mul(&f, &poly_sub(&h_prime_sq, &h_hdprime, p), p, ops),
            4 % p,
            p,
            ops,
        );

        let num_x = poly_add(&poly_sub(&term1, &term2, p), &term3, p);
        let num_x_prime = num_x.deriv(p);
        let num_y_fac = poly_sub(
            &poly_mul(&num_x_prime, &h, p, ops),
            &poly_scale(&poly_mul(&num_x, &h_prime, p, ops), 2 % p, p, ops),
            p,
        );

        Self {
            src: *curve,
            dst,
            ell,
            kernel: h,
            num_x,
            num_y_fac,
        }
    }

    pub fn eval_point(&self, pt: Point, ops: &mut OpsCounter) -> Point {
        let p = self.src.p;
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                let hv = self.kernel.eval(x, p, ops);
                if hv == 0 {
                    return Point::Infinity;
                }
                let inv_h = mod_inv(hv, p, ops).expect("nonzero kernel eval");
                let inv_h2 = mod_mul(inv_h, inv_h, p, ops);
                let inv_h3 = mod_mul(inv_h2, inv_h, p, ops);
                let nx = self.num_x.eval(x, p, ops);
                let ny = self.num_y_fac.eval(x, p, ops);
                let x_dst = mod_mul(nx, inv_h2, p, ops);
                let y_dst = mod_mul(mod_mul(y, ny, p, ops), inv_h3, p, ops);
                Point::Affine(x_dst, y_dst)
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Pohlig-Hellman Local k mod ell Extraction & Full CRT Solver
// ---------------------------------------------------------------------------

/// Extracts k mod ell via cofactor projection [ord_g / ell] Q = [k mod ell]([ord_g / ell] G).
pub fn cofactor_extract_k_mod_ell(
    curve: &Curve,
    g: Point,
    q_pt: Point,
    ord_g: u64,
    ell: u64,
    ops: &mut OpsCounter,
) -> Option<u64> {
    if !ord_g.is_multiple_of(ell) {
        return None;
    }
    let cof = ord_g / ell;
    let g_sub = curve.scalar_mul(cof, g, ops);
    let q_sub = curve.scalar_mul(cof, q_pt, ops);
    let mut cur = Point::Infinity;
    for r in 0..ell {
        if cur == q_sub {
            return Some(r);
        }
        cur = curve.add(cur, g_sub, ops);
    }
    None
}

/// Full Pohlig-Hellman CRT ECDLP solver for composite order ord_g (incremental subgroup projection).
pub fn pohlig_hellman_solve(
    curve: &Curve,
    g: Point,
    q_pt: Point,
    ord_g: u64,
    ops: &mut OpsCounter,
) -> u64 {
    let factors = factor_small_u64(ord_g);
    let mut cur_r = 0i128;
    let mut cur_m = 1i128;
    for (prime, exp) in factors {
        let pe = prime.pow(exp);
        let cof_pe = ord_g / pe;
        // Project G and Q into the prime-power subgroup of order prime^exp ONCE
        let g_pe = curve.scalar_mul(cof_pe, g, ops);
        let mut q_cur = curve.scalar_mul(cof_pe, q_pt, ops);
        let mut g_pows = Vec::with_capacity(exp as usize);
        g_pows.push(g_pe);
        for _ in 1..exp {
            let nxt = curve.scalar_mul(prime, *g_pows.last().unwrap(), ops);
            g_pows.push(nxt);
        }
        let g_base = *g_pows.last().unwrap(); // exact order `prime`
        // Precompute small subgroup table for `prime` (smooth primes <= 13)
        let mut table = Vec::with_capacity(prime as usize);
        let mut acc_p = Point::Infinity;
        for d in 0..prime {
            table.push(acc_p);
            if d + 1 < prime {
                acc_p = curve.add(acc_p, g_base, ops);
            }
        }
        let mut x_pe = 0u64;
        let mut p_pow = 1u64;
        for j in 0..exp {
            let mut proj = q_cur;
            for _ in 0..(exp - 1 - j) {
                proj = curve.scalar_mul(prime, proj, ops);
            }
            let digit = table
                .iter()
                .position(|&tp| tp == proj)
                .expect("Pohlig-Hellman digit must exist in cyclic subgroup")
                as u64;
            if digit > 0 {
                let sub = curve.scalar_mul(digit, g_pows[j as usize], ops);
                q_cur = curve.add(q_cur, curve.neg(sub), ops);
            }
            x_pe += digit * p_pow;
            p_pow *= prime;
        }
        let (nr, nm) = crt_pair(cur_r, cur_m, x_pe as i128, pe as i128);
        cur_r = nr;
        cur_m = nm;
    }
    cur_r as u64
}

// ---------------------------------------------------------------------------
// W=16 <-1>-Pollard Rho (Baseline + Divpoly-Guided Partition)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k: u64,
    pub steps: u64,
    pub restarts: u32,
    pub verified: bool,
    pub ops: OpsCounter,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

pub fn pollard_rho_w16_neg(
    curve: &Curve,
    g: Point,
    q_pt: Point,
    ord_g: u64,
    seed: u64,
    divpoly_pair: Option<(&Poly, &Poly)>,
) -> RhoResult {
    let p = curve.p;
    let half_p = p / 2;
    let mut ops = OpsCounter::default();
    let mut total_steps = 0u64;
    let mut rng = SplitMix64::new(seed);

    let max_restarts = 64u32;
    let max_steps_per_walk = (isqrt_u64(ord_g) * 24).max(2000);

    for restart in 0..max_restarts {
        // Precompute W=16 adding offsets R_i = [u_i]G + [v_i]Q via O(W) doubling-chain EC adds
        // (avoids small linear relations while keeping setup O(W) instead of O(W log N))
        let mut r_pts = [Point::Infinity; 16];
        let mut r_u = [0u64; 16];
        let mut r_v = [0u64; 16];
        let base_u = rng.range(1, 17).min(ord_g - 1);
        let base_v = rng.range(1, 17).min(ord_g - 1);
        r_pts[0] = curve.scalar_mul(base_u, g, &mut ops);
        r_u[0] = base_u;
        r_v[0] = 0;
        r_pts[1] = curve.scalar_mul(base_v, q_pt, &mut ops);
        r_u[1] = 0;
        r_v[1] = base_v;
        r_pts[2] = curve.add(r_pts[0], r_pts[1], &mut ops);
        r_u[2] = mod_add(r_u[0], r_u[1], ord_g);
        r_v[2] = mod_add(r_v[0], r_v[1], ord_g);
        for i in 3..16 {
            let dbl = curve.double(r_pts[i - 1], &mut ops);
            let du = mod_add(r_u[i - 1], r_u[i - 1], ord_g);
            let dv = mod_add(r_v[i - 1], r_v[i - 1], ord_g);
            let j = rng.range(0, (i - 1) as u64) as usize;
            let cand = curve.add(dbl, r_pts[j], &mut ops);
            if cand != Point::Infinity {
                r_pts[i] = cand;
                r_u[i] = mod_add(du, r_u[j], ord_g);
                r_v[i] = mod_add(dv, r_v[j], ord_g);
            } else {
                r_pts[i] = curve.add(dbl, g, &mut ops);
                r_u[i] = mod_add(du, 1, ord_g);
                r_v[i] = dv;
            }
        }

        let canonicalize = |pt: Point, a: u64, b: u64| -> (WalkState, bool) {
            match pt {
                Point::Infinity => (WalkState { pt, a, b }, false),
                Point::Affine(x, y) => {
                    if y > half_p {
                        (
                            WalkState {
                                pt: Point::Affine(x, p - y),
                                a: mod_neg(a, ord_g),
                                b: mod_neg(b, ord_g),
                            },
                            true,
                        )
                    } else {
                        (WalkState { pt, a, b }, false)
                    }
                }
            }
        };

        let select_idx = |pt: Point, ops_c: &mut OpsCounter| -> usize {
            match pt {
                Point::Infinity => 0,
                Point::Affine(x, _) => {
                    if let Some((psi3, psi5)) = divpoly_pair {
                        let v3 = psi3.eval(x, p, ops_c);
                        let v5 = psi5.eval(x, p, ops_c);
                        ((v3 ^ v5) as usize) & 15
                    } else {
                        ((x.wrapping_mul(0x9e37_79b9) ^ (x >> 7)) as usize) & 15
                    }
                }
            }
        };

        let step_fn = |st: WalkState, ops_c: &mut OpsCounter| -> WalkState {
            let idx = select_idx(st.pt, ops_c);
            let raw_pt = curve.add(st.pt, r_pts[idx], ops_c);
            let raw_a = mod_add(st.a, r_u[idx], ord_g);
            let raw_b = mod_add(st.b, r_v[idx], ord_g);
            let (cand, flipped) = canonicalize(raw_pt, raw_a, raw_b);
            // Deterministic memoryless 2-cycle tie-breaker for <-1> symmetry
            if flipped {
                if let (Point::Affine(cx, _), Point::Affine(nx, _)) = (st.pt, cand.pt) {
                    if nx < cx && select_idx(cand.pt, ops_c) == idx {
                        let idx2 = (idx + 1) & 15;
                        let raw_pt2 = curve.add(st.pt, r_pts[idx2], ops_c);
                        let raw_a2 = mod_add(st.a, r_u[idx2], ord_g);
                        let raw_b2 = mod_add(st.b, r_v[idx2], ord_g);
                        return canonicalize(raw_pt2, raw_a2, raw_b2).0;
                    }
                }
            }
            cand
        };

        let s_idx = rng.range(2, 16) as usize;
        let p0 = curve.add(r_pts[s_idx], r_pts[15 - s_idx], &mut ops);
        let a0 = mod_add(r_u[s_idx], r_u[15 - s_idx], ord_g);
        let b0 = mod_add(r_v[s_idx], r_v[15 - s_idx], ord_g);
        let mut tortoise = canonicalize(p0, a0, b0).0;
        let mut hare = step_fn(tortoise, &mut ops);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut walk_steps = 0u64;
        let mut collided = false;

        while walk_steps < max_steps_per_walk {
            if tortoise.pt == hare.pt {
                collided = true;
                break;
            }
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut ops);
            lam += 1;
            walk_steps += 1;
            total_steps += 1;
        }

        if !collided {
            continue;
        }

        // Solve a1 + b1*k == +/- (a2 + b2*k) mod ord_g
        for &sgn in &[1i8, -1i8] {
            let (da, db) = if sgn == 1 {
                (
                    mod_sub(tortoise.a, hare.a, ord_g),
                    mod_sub(hare.b, tortoise.b, ord_g),
                )
            } else {
                (
                    mod_add(tortoise.a, hare.a, ord_g),
                    mod_neg(mod_add(tortoise.b, hare.b, ord_g), ord_g),
                )
            };
            if db == 0 {
                continue;
            }
            let g_div = gcd_u64(db, ord_g);
            if da % g_div != 0 || g_div > 64 {
                continue;
            }
            let m_red = ord_g / g_div;
            let db_red = db / g_div;
            let da_red = da / g_div;
            if let Some(inv_db) = mod_inv_raw(db_red, m_red) {
                let k0 = mod_mul_raw(da_red, inv_db, m_red);
                for j in 0..g_div {
                    let k_cand = k0 + j * m_red;
                    let mut vops = OpsCounter::default();
                    if curve.scalar_mul(k_cand, g, &mut vops) == q_pt {
                        return RhoResult {
                            k: k_cand,
                            steps: total_steps,
                            restarts: restart,
                            verified: true,
                            ops,
                        };
                    }
                }
            }
        }
    }

    RhoResult {
        k: 0,
        steps: total_steps,
        restarts: max_restarts,
        verified: false,
        ops,
    }
}

// ---------------------------------------------------------------------------
// Corpus Generators (Prime-Order, Composite 13-Smooth, Cold Prime-Order)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct CurveInstance {
    pub bits: u32,
    pub curve: Curve,
    pub order: u64,
    pub trace: i64,
    pub gen: Point,
}

pub fn sample_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.range(lo, hi) | 1;
        if cand >= 19 && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn generate_prime_order_curve(
    bits: u32,
    min_elkies_357: usize,
    rng: &mut SplitMix64,
) -> CurveInstance {
    loop {
        let p = sample_prime_bits(bits, rng);
        for _ in 0..24 {
            let a = rng.range(1, p);
            let b = rng.range(1, p);
            let curve = Curve { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            let mut dummy = OpsCounter::default();
            let order = count_points_hasse_bsgs(&curve, rng.next_u64(), &mut dummy);
            if order == p || !is_prime_u64(order) {
                continue;
            }
            let trace = (p as i64 + 1) - order as i64;
            if min_elkies_357 > 0 {
                let mut elk_cnt = 0usize;
                for &ell in &[3u64, 5, 7] {
                    if classify_prime_elkies_atkin(p, trace, ell).0 == PrimeClass::Elkies {
                        elk_cnt += 1;
                    }
                }
                if elk_cnt < min_elkies_357 {
                    continue;
                }
            }
            let gen = curve.sample_point(rng);
            if curve.scalar_mul(order, gen, &mut dummy) == Point::Infinity {
                return CurveInstance {
                    bits,
                    curve,
                    order,
                    trace,
                    gen,
                };
            }
        }
    }
}

pub fn generate_composite_smooth_curve(
    bits: u32,
    smooth_bound: u64,
    rng: &mut SplitMix64,
) -> CurveInstance {
    loop {
        let p = sample_prime_bits(bits, rng);
        for _ in 0..48 {
            let a = rng.range(1, p);
            let b = rng.range(1, p);
            let curve = Curve { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            let mut dummy = OpsCounter::default();
            let order = count_points_hasse_bsgs(&curve, rng.next_u64(), &mut dummy);
            let facs = factor_small_u64(order);
            if facs.iter().any(|&(q, _)| q > smooth_bound) {
                continue;
            }
            let odd_small_cnt = facs
                .iter()
                .filter(|&&(q, _)| matches!(q, 3 | 5 | 7 | 11 | 13))
                .count();
            if odd_small_cnt < 2 {
                continue;
            }
            // Verify cyclic group by finding a generator of exact order == #E(F_p)
            let mut gen_opt = None;
            for _ in 0..24 {
                let pt = curve.sample_point(rng);
                if curve.point_order(pt, order) == order {
                    gen_opt = Some(pt);
                    break;
                }
            }
            if let Some(gen) = gen_opt {
                let trace = (p as i64 + 1) - order as i64;
                return CurveInstance {
                    bits,
                    curve,
                    order,
                    trace,
                    gen,
                };
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Statistical Summaries: Exact OLS + 95% CI, ROC AUC, Miller-Madow MI_bc
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=12 => 2.179,
        13..=15 => 2.131,
        16..=18 => 2.101,
        19..=21 => 2.086,
        22 => 2.074,
        23..=25 => 2.064,
        26 => 2.056,
        27..=30 => 2.045,
        31..=35 => 2.032,
        36..=45 => 2.021,
        46..=60 => 2.009,
        _ => 1.960,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let nf = n as f64;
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (slope * x + intercept);
        rss += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - rss / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (rss / (df as f64) / sxx).sqrt();
    let tc = t_crit_95(df);
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - tc * se_slope,
        ci95_hi: slope + tc * se_slope,
    }
}

/// Exact Mann-Whitney U ROC AUC with tie-averaging.
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n_pos = labels.iter().filter(|&&l| l).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }

    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for &(_, lab) in &pairs[i..j] {
            if lab {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

/// Returns (mi_plugin_bits, mi_bc_bits, mi_norm) with Miller-Madow bias correction.
pub fn mutual_info_discrete(xs: &[usize], ys: &[usize], kx: usize, ky: usize) -> (f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n == 0.0 {
        return (0.0, 0.0, 0.0);
    }
    let mut joint = vec![0u64; kx * ky];
    let mut px = vec![0u64; kx];
    let mut py = vec![0u64; ky];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ky + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let mut mi = 0.0;
    for x in 0..kx {
        if px[x] == 0 {
            continue;
        }
        for y in 0..ky {
            let c = joint[x * ky + y];
            if c == 0 {
                continue;
            }
            let pxy = c as f64 / n;
            let p_x = px[x] as f64 / n;
            let p_y = py[y] as f64 / n;
            mi += pxy * (pxy / (p_x * p_y)).log2();
        }
    }
    let mut hy = 0.0;
    for &c in &py {
        if c > 0 {
            let py_v = c as f64 / n;
            hy -= py_v * py_v.log2();
        }
    }
    let active_x = px.iter().filter(|&&c| c > 0).count().max(1);
    let active_y = py.iter().filter(|&&c| c > 0).count().max(1);
    let bias = ((active_x - 1) * (active_y - 1)) as f64 / (2.0 * n * std::f64::consts::LN_2);
    let mi_bc = (mi - bias).max(0.0);
    let mi_norm = if hy > 0.0 { mi / hy } else { 0.0 };
    (mi, mi_bc, mi_norm)
}

// ---------------------------------------------------------------------------
// Comprehensive Unit Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_div_poly_and_scalar_mul_exact() {
        let curve = Curve {
            p: 1009,
            a: 17,
            b: 29,
        };
        assert!(curve.is_nonsingular());
        let mut ops = OpsCounter::default();
        let psi = div_poly_table(&curve, 26, &mut ops);
        let mut rng = SplitMix64::new(42);
        let pt = curve.sample_point(&mut rng);
        let Point::Affine(px, py) = pt else {
            panic!("expected affine point");
        };
        let dummy_mod = Poly::from_coeffs(vec![1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], curve.p);
        let _ = dummy_mod;
        for m in 1usize..=11 {
            let exact = curve.scalar_mul(m as u64, pt, &mut ops);
            let Point::Affine(ex, ey) = exact else {
                continue;
            };
            // Evaluate rational formula directly on (px, py)
            let f2_val = mod_mul_raw(4, curve.rhs_raw(px), curve.p);
            let psi_m = psi[m].eval(px, curve.p, &mut ops);
            let psi_prev = psi[m - 1].eval(px, curve.p, &mut ops);
            let psi_next = psi[m + 1].eval(px, curve.p, &mut ops);
            let psi_2m = psi[2 * m].eval(px, curve.p, &mut ops);
            let psi_m2 = mod_mul_raw(psi_m, psi_m, curve.p);
            let psi_m4 = mod_mul_raw(psi_m2, psi_m2, curve.p);
            let (rx, ry) = if m % 2 == 1 {
                let den_x = psi_m2;
                let num_x = mod_sub(
                    mod_mul_raw(px, den_x, curve.p),
                    mod_mul_raw(f2_val, mod_mul_raw(psi_prev, psi_next, curve.p), curve.p),
                    curve.p,
                );
                let x_got = mod_mul_raw(num_x, mod_inv_raw(den_x, curve.p).unwrap(), curve.p);
                let y_got = mod_mul_raw(
                    py,
                    mod_mul_raw(psi_2m, mod_inv_raw(psi_m4, curve.p).unwrap(), curve.p),
                    curve.p,
                );
                (x_got, y_got)
            } else {
                let den_x = mod_mul_raw(f2_val, psi_m2, curve.p);
                let num_x = mod_sub(
                    mod_mul_raw(px, den_x, curve.p),
                    mod_mul_raw(psi_prev, psi_next, curve.p),
                    curve.p,
                );
                let x_got = mod_mul_raw(num_x, mod_inv_raw(den_x, curve.p).unwrap(), curve.p);
                let f2_sq = mod_mul_raw(f2_val, f2_val, curve.p);
                let den_y = mod_mul_raw(f2_sq, psi_m4, curve.p);
                let y_got = mod_mul_raw(
                    py,
                    mod_mul_raw(psi_2m, mod_inv_raw(den_y, curve.p).unwrap(), curve.p),
                    curve.p,
                );
                (x_got, y_got)
            };
            assert_eq!((rx, ry), (ex, ey), "scalar mul rat mismatch at m={m}");
        }
    }

    #[test]
    fn test_poly_compose_matches_frobenius_pow() {
        let p = 65521u64;
        let mut ops = OpsCounter::default();
        let h = Poly::from_coeffs(vec![7, 3, 11, 5, 2, 13, 1], p);
        let u = Poly::from_coeffs(vec![19, 41, 103, 55, 7, 2], p);
        let x1 = poly_pow_mod(&Poly::x(), p, &h, p, &mut ops);
        let via_pow = poly_pow_mod(&u, p, &h, p, &mut ops);
        let via_comp = poly_compose_mod(&u, &x1, &h, p, &mut ops);
        assert_eq!(via_pow, via_comp);
    }

    #[test]
    fn test_barrett_mod_matches_schoolbook() {
        let p = 1_000_003u64;
        let mut rng = SplitMix64::new(2026);
        let mut ops = OpsCounter::default();
        let mut mc: Vec<u64> = (0..60).map(|_| rng.range(0, p)).collect();
        mc.push(1);
        let m = Poly::from_coeffs(mc, p);
        let a = Poly::from_coeffs((0..115).map(|_| rng.range(0, p)).collect(), p);
        let bm = BarrettMod::new(&m, p, &mut ops);
        assert_eq!(bm.rem(&a, p, &mut ops), poly_rem(&a, &m, p, &mut ops));
        assert_eq!(
            bm.pow_mod(&Poly::x(), p, p, &mut ops),
            poly_pow_mod(&Poly::x(), p, &m, p, &mut ops)
        );
        let f = Poly::from_coeffs(vec![17, 5, 0, 1], p);
        assert_eq!(
            bm.pow_mod(&f, (p - 1) / 2, p, &mut ops),
            poly_pow_mod(&f, (p - 1) / 2, &m, p, &mut ops)
        );
    }

    #[test]
    fn test_schoof_matches_exact_across_primes() {
        let mut rng = SplitMix64::new(12345);
        let primes = [2u64, 3, 5, 7, 11, 13, 17];
        for &bits in &[12u32, 14, 16, 18, 20] {
            let inst = generate_prime_order_curve(bits, 1, &mut rng);
            let mut ops = OpsCounter::default();
            let sch = schoof_count_points(&inst.curve, &primes, &mut ops);
            assert_eq!(
                sch.order, inst.order,
                "Schoof order mismatch for {}b curve p={}",
                bits, inst.curve.p
            );
            assert_eq!(sch.trace, inst.trace);
        }
    }

    #[test]
    fn test_elkies_cz_and_velu_isogeny_homomorphism() {
        let mut rng = SplitMix64::new(99991);
        let inst = generate_prime_order_curve(16, 2, &mut rng);
        let mut ops = OpsCounter::default();
        let psi = div_poly_table(&inst.curve, 16, &mut ops);
        let mut checked_elkies = 0;
        for &ell in &[3u64, 5, 7] {
            let aud = audit_elkies_atkin(&inst.curve, inst.trace, ell, &psi, &mut rng, &mut ops);
            assert!(aud.cz_verified, "CZ verification failed for ell={ell}");
            assert!(aud.vieta_ok);
            if aud.class == PrimeClass::Elkies {
                checked_elkies += 1;
                let hk = aud.kernel_h1.as_ref().unwrap();
                let (sea_lam, sea_t) = sea_t_mod_ell_from_kernel(&inst.curve, ell, hk, &psi, &mut ops);
                let (lam1, lam2) = aud.eigenvalues.unwrap();
                assert!(sea_lam == lam1 || sea_lam == lam2);
                assert_eq!(sea_t, inst.trace.rem_euclid(ell as i64) as u64);
                let iso = VeluIsogeny::from_kernel(&inst.curve, hk, &mut ops);
                assert!(iso.dst.is_nonsingular());
                let g_dst = iso.eval_point(inst.gen, &mut ops);
                assert!(iso.dst.is_on_curve(g_dst));
                assert_ne!(g_dst, Point::Infinity);
                assert_eq!(
                    iso.dst.scalar_mul(inst.order, g_dst, &mut ops),
                    Point::Infinity
                );
                for k in [2u64, 7, 43, 1234, inst.order - 3] {
                    let q = inst.curve.scalar_mul(k, inst.gen, &mut ops);
                    let lhs = iso.eval_point(q, &mut ops);
                    let rhs = iso.dst.scalar_mul(k, g_dst, &mut ops);
                    assert_eq!(lhs, rhs, "Velu homomorphism mismatch for ell={ell}, k={k}");
                }
                let ord_dst = count_points_hasse_bsgs(&iso.dst, 777, &mut ops);
                assert_eq!(ord_dst, inst.order);
            }
        }
        assert!(checked_elkies >= 2);
    }

    #[test]
    fn test_pohlig_hellman_and_rho_verify() {
        let mut rng = SplitMix64::new(54321);
        let comp = generate_composite_smooth_curve(15, 13, &mut rng);
        let k_secret = rng.range(2, comp.order - 1);
        let mut ops = OpsCounter::default();
        let q = comp.curve.scalar_mul(k_secret, comp.gen, &mut ops);
        let k_ph = pohlig_hellman_solve(&comp.curve, comp.gen, q, comp.order, &mut ops);
        assert_eq!(k_ph, k_secret);

        let rho_res = pollard_rho_w16_neg(&comp.curve, comp.gen, q, comp.order, 111, None);
        assert!(rho_res.verified);
        assert_eq!(rho_res.k, k_secret);

        let prime_c = generate_prime_order_curve(14, 1, &mut rng);
        let k2 = rng.range(2, prime_c.order - 1);
        let q2 = prime_c.curve.scalar_mul(k2, prime_c.gen, &mut ops);
        let psi = div_poly_table(&prime_c.curve, 6, &mut ops);
        let rho_div = pollard_rho_w16_neg(
            &prime_c.curve,
            prime_c.gen,
            q2,
            prime_c.order,
            222,
            Some((&psi[3], &psi[5])),
        );
        assert!(rho_div.verified);
        assert_eq!(rho_div.k, k2);
    }
}
