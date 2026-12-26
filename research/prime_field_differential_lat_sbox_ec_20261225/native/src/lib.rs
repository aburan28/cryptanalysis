#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::f64::consts::PI;

/// Deterministic SplitMix64 PRNG matching `SEEDS.json`.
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

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        lo + self.gen_range(hi - lo + 1)
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    let am = a % p;
    let bm = b % p;
    if am >= bm {
        am - bm
    } else {
        p - (bm - am)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_add(1).saturating_mul(x.saturating_add(1)) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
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
        d /= 2;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450_775, 9_780_504, 1_795_265_022];
    'witness: for &a in &BASES {
        let a = a % n;
        if a == 0 {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Legendre symbol `(a / p) in {-1, 0, 1}` for odd prime `p`.
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else if r == p - 1 {
        -1
    } else {
        0
    }
}

/// Tonelli-Shanks square root mod odd prime `p`.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
            if i == m {
                return None;
            }
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

/// Solve `c2 * x^2 + c1 * x + c0 = 0 (mod p)` (`c2 != 0`, odd prime `p`).
pub fn solve_quadratic_mod(c2: u64, c1: u64, c0: u64, p: u64) -> Vec<u64> {
    let inv_2c2 = match inv_mod(mul_mod(2, c2, p), p) {
        Some(v) => v,
        None => return Vec::new(),
    };
    let disc = sub_mod(mul_mod(c1, c1, p), mul_mod(4, mul_mod(c2, c0, p), p), p);
    let root = match sqrt_mod(disc, p) {
        Some(r) => r,
        None => return Vec::new(),
    };
    let neg_c1 = sub_mod(0, c1, p);
    let r1 = mul_mod(add_mod(neg_c1, root, p), inv_2c2, p);
    let r2 = mul_mod(sub_mod(neg_c1, root, p), inv_2c2, p);
    if r1 == r2 {
        vec![r1]
    } else {
        vec![r1, r2]
    }
}

/// Short Weierstrass curve `y^2 = x^3 + a*x + b` over `F_p`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const INF: Point = Point {
        x: 0,
        y: 0,
        inf: true,
    };

    #[inline]
    pub fn affine(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64, order: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
            order,
        }
    }

    pub fn is_nonsingular(&self) -> bool {
        let p = self.p;
        let t1 = mul_mod(4, pow_mod(self.a, 3, p), p);
        let t2 = mul_mod(27, mul_mod(self.b, self.b, p), p);
        add_mod(t1, t2, p) != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        add_mod(add_mod(x3, mul_mod(self.a, x, p), p), self.b, p)
    }

    pub fn on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        mul_mod(pt.y, pt.y, self.p) == self.rhs(pt.x)
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::affine(pt.x, self.p - pt.y)
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        let p = self.p;
        let num = add_mod(mul_mod(3, mul_mod(pt.x, pt.x, p), p), self.a, p);
        let den = mul_mod(2, pt.y, p);
        let inv = match inv_mod(den, p) {
            Some(v) => v,
            None => return Point::INF,
        };
        let lam = mul_mod(num, inv, p);
        let x3 = sub_mod(mul_mod(lam, lam, p), mul_mod(2, pt.x, p), p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(pt.x, x3, p), p), pt.y, p);
        Point::affine(x3, y3)
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if add_mod(p1.y, p2.y, p) == 0 {
                return Point::INF;
            }
            return self.double(p1);
        }
        let num = sub_mod(p2.y, p1.y, p);
        let den = sub_mod(p2.x, p1.x, p);
        let inv = match inv_mod(den, p) {
            Some(v) => v,
            None => return Point::INF,
        };
        let lam = mul_mod(num, inv, p);
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
        Point::affine(x3, y3)
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    pub fn random_affine_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                if y != 0 {
                    let y_final = if rng.next_u64() & 1 == 0 {
                        y
                    } else {
                        self.p - y
                    };
                    return Point::affine(x, y_final);
                }
            }
        }
    }

    /// Exact point count via Legendre symbol summation (`O(p)` — fast for `p <= 2000`).
    pub fn count_points_legendre(&self) -> u64 {
        let mut acc: i64 = (self.p as i64) + 1;
        for x in 0..self.p {
            acc += i64::from(legendre(self.rhs(x), self.p));
        }
        acc as u64
    }

    /// Shanks-Mestre BSGS search for an annihilating multiple `m` of `pt` inside
    /// the Hasse interval `[p + 1 - 2*sqrt(p) - 2, p + 1 + 2*sqrt(p) + 2]`.
    pub fn hasse_bsgs_annihilator(&self, pt: Point) -> Option<u64> {
        let p = self.p;
        let bound = 2 * isqrt_u64(p) + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let span = hi - lo + 1;
        let m_step = isqrt_u64(span) + 1;

        let mut babies: HashMap<Point, u64> = HashMap::with_capacity(m_step as usize + 1);
        let mut cur = Point::INF;
        for j in 0..m_step {
            babies.entry(cur).or_insert(j);
            cur = self.add(cur, pt);
        }
        let giant = self.neg(cur); // -[m_step]P
        let mut gamma = self.mul(lo, pt);
        let max_i = (span / m_step) + 2;
        for i in 0..=max_i {
            if let Some(&j) = babies.get(&self.neg(gamma)) {
                let cand = lo + i * m_step + j;
                if cand > 0 && self.mul(cand, pt).inf {
                    return Some(cand);
                }
            }
            // Also check +gamma in case babies has -gamma
            if let Some(&j) = babies.get(&gamma) {
                let base_exp = lo + i * m_step;
                if base_exp >= j {
                    let cand = base_exp - j;
                    if cand >= lo && cand <= hi && cand > 0 && self.mul(cand, pt).inf {
                        return Some(cand);
                    }
                }
            }
            gamma = self.add(gamma, self.neg(giant)); // +[m_step]P
        }
        None
    }
}

pub fn random_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((4..=60).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = rng.gen_range_inclusive(lo, hi) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Generate a prime-order curve `E(F_p)` over a fixed small odd prime `p`.
pub fn generate_prime_order_curve_for_prime(rng: &mut SplitMix64, p: u64) -> (Curve, Point) {
    loop {
        let a = rng.gen_range(p);
        let b = rng.gen_range(p);
        let mut c = Curve::new(p, a, b, 0);
        if !c.is_nonsingular() {
            continue;
        }
        let ord = c.count_points_legendre();
        if ord != p && is_prime_u64(ord) {
            c.order = ord;
            let g = c.random_affine_point(rng);
            assert!(c.on_curve(g));
            assert!(c.mul(ord, g).inf);
            return (c, g);
        }
    }
}

/// Generate a cold prime-order curve `E(F_p)` of `bits` (`12..=20`), certified via Hasse BSGS.
pub fn generate_prime_order_curve_bits(rng: &mut SplitMix64, bits: u32) -> (Curve, Point) {
    loop {
        let p = random_prime_bits(rng, bits);
        let h_margin = 4 * isqrt_u64(p) + 4;
        for _ in 0..32 {
            let a = rng.gen_range(p);
            let b = rng.gen_range(p);
            let mut c = Curve::new(p, a, b, 0);
            if !c.is_nonsingular() {
                continue;
            }
            let g = c.random_affine_point(rng);
            if let Some(m) = c.hasse_bsgs_annihilator(g) {
                if m > h_margin && m != p && is_prime_u64(m) && c.mul(m, g).inf {
                    c.order = m;
                    return (c, g);
                }
            }
        }
    }
}

/// Generate an even-order curve `#E(F_p) = 2 * N` (`N` odd prime) with unique rational
/// `2`-torsion `(x0, 0)` and generator `G` of order `2*N` satisfying `((x(G) - x0)/p) == -1`.
pub fn generate_even_order_2torsion_curve(
    rng: &mut SplitMix64,
    bits: u32,
) -> (Curve, Point, u64, u64) {
    loop {
        let p = random_prime_bits(rng, bits);
        let h_margin = 4 * isqrt_u64(p) + 4;
        for _ in 0..48 {
            let a = rng.gen_range(p);
            let x0 = rng.gen_range(p);
            let x0_3 = pow_mod(x0, 3, p);
            let ax0 = mul_mod(a, x0, p);
            let b = sub_mod(0, add_mod(x0_3, ax0, p), p);
            let mut c = Curve::new(p, a, b, 0);
            if !c.is_nonsingular() {
                continue;
            }
            // Discriminant of quadratic cofactor (x^3 + ax + b)/(x - x0) = x^2 + x0*x + (x0^2 + a)
            // is x0^2 - 4*(x0^2 + a) = -3*x0^2 - 4*a. Require QNR so (x0, 0) is unique 2-torsion.
            let qdisc = sub_mod(
                0,
                add_mod(mul_mod(3, mul_mod(x0, x0, p), p), mul_mod(4, a, p), p),
                p,
            );
            if legendre(qdisc, p) != -1 {
                continue;
            }
            // Find point G with chi(x(G) - x0) == -1.
            let mut g = Point::INF;
            for _ in 0..32 {
                let cand = c.random_affine_point(rng);
                if cand.x != x0 && legendre(sub_mod(cand.x, x0, p), p) == -1 {
                    g = cand;
                    break;
                }
            }
            if g.inf {
                continue;
            }
            if let Some(m) = c.hasse_bsgs_annihilator(g) {
                if m.is_multiple_of(2) {
                    let n_odd = m / 2;
                    if n_odd > h_margin
                        && n_odd != p
                        && is_prime_u64(n_odd)
                        && c.mul(m, g).inf
                        && !c.mul(2, g).inf
                        && c.mul(n_odd, g) == Point::affine(x0, 0)
                    {
                        c.order = m;
                        return (c, g, x0, n_odd);
                    }
                }
            }
        }
    }
}

/// Exact DDT statistics for a map `f: F_p -> F_p`.
#[derive(Clone, Debug)]
pub struct DdtStatsFp {
    pub du: u64,
    pub du_nonzero: u64,
    pub bct_switches: u64,
    pub bct_rate: f64,
    pub hist: [u64; 8],
}

pub fn compute_ddt_fp(p: u64, f: &[u64]) -> DdtStatsFp {
    let pu = p as usize;
    assert_eq!(f.len(), pu);
    let mut counts = vec![0u64; pu];
    let mut counts_nz = vec![0u64; pu];
    let mut du = 0u64;
    let mut du_nz = 0u64;
    let mut bct_switches = 0u64;
    let mut hist = [0u64; 8];

    for a in 1..pu {
        counts.fill(0);
        counts_nz.fill(0);
        for x in 0..pu {
            let xa = if x + a < pu { x + a } else { x + a - pu };
            let d = sub_mod(f[xa], f[x], p) as usize;
            counts[d] += 1;
            if x != 0 && xa != 0 {
                counts_nz[d] += 1;
            }
        }
        for d in 0..pu {
            let c = counts[d];
            if c > du {
                du = c;
            }
            if counts_nz[d] > du_nz {
                du_nz = counts_nz[d];
            }
            if c >= 2 {
                bct_switches += c * (c - 1);
            }
            let bucket = if c >= 7 { 7 } else { c as usize };
            hist[bucket] += 1;
        }
    }
    let denom = ((p - 1) as f64) * (p as f64) * ((p - 1) as f64);
    DdtStatsFp {
        du,
        du_nonzero: du_nz,
        bct_switches,
        bct_rate: (bct_switches as f64) / denom,
        hist,
    }
}

/// Exact DDT and Boomerang statistics for `S_G: {1..N-1} -> F_p` (`s_g[0]` ignored).
#[derive(Clone, Debug)]
pub struct DdtStatsEc {
    pub du: u64,
    pub ddt_zero_min: u64,
    pub ddt_zero_max: u64,
    pub bct_switches: u64,
    pub bct_rate: f64,
    pub bct_ratio_to_uniform: f64,
    pub tv_poisson: f64,
    pub hist: [u64; 8],
}

pub fn compute_ddt_ec(p: u64, n: u64, s_g: &[u64]) -> DdtStatsEc {
    let pu = p as usize;
    let nu = n as usize;
    assert_eq!(s_g.len(), nu);
    let mut counts = vec![0u64; pu];
    let mut du = 0u64;
    let mut ddt_zero_min = u64::MAX;
    let mut ddt_zero_max = 0u64;
    let mut bct_switches = 0u64;
    let mut hist = [0u64; 8];

    for a in 1..nu {
        counts.fill(0);
        for k in 1..nu {
            let ka = if k + a < nu { k + a } else { k + a - nu };
            if ka == 0 {
                continue;
            }
            let d = sub_mod(s_g[ka], s_g[k], p) as usize;
            counts[d] += 1;
        }
        let c0 = counts[0];
        if c0 < ddt_zero_min {
            ddt_zero_min = c0;
        }
        if c0 > ddt_zero_max {
            ddt_zero_max = c0;
        }
        for &c in &counts {
            if c > du {
                du = c;
            }
            if c >= 2 {
                bct_switches += c * (c - 1);
            }
            let bucket = if c >= 7 { 7 } else { c as usize };
            hist[bucket] += 1;
        }
    }

    let total_cells = ((n - 1) * p) as f64;
    let lam = ((n - 2) as f64) / (p as f64);
    let mut tv = 0.0f64;
    let mut poisson_tail = 1.0f64;
    let mut fact = 1.0f64;
    let mut lam_pow = 1.0f64;
    let exp_neg_lam = (-lam).exp();
    for (r, &h_r) in hist.iter().enumerate() {
        let emp = (h_r as f64) / total_cells;
        let theo = if r < 7 {
            if r > 0 {
                fact *= r as f64;
                lam_pow *= lam;
            }
            let pr = exp_neg_lam * lam_pow / fact;
            poisson_tail -= pr;
            pr
        } else {
            poisson_tail.max(0.0)
        };
        tv += (emp - theo).abs();
    }
    let tv_poisson = 0.5 * tv;
    let denom = ((n - 1) as f64) * ((n - 2) as f64) * ((n - 3) as f64);
    let bct_rate = (bct_switches as f64) / denom;
    DdtStatsEc {
        du,
        ddt_zero_min,
        ddt_zero_max,
        bct_switches,
        bct_rate,
        bct_ratio_to_uniform: bct_rate * (p as f64),
        tv_poisson,
        hist,
    }
}

/// In-place radix-2 Cooley-Tukey FFT over `(re, im)` pairs.
pub fn fft_radix2(buf: &mut [(f64, f64)], inverse: bool) {
    let n = buf.len();
    assert!(n.is_power_of_two());
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            buf.swap(i, j);
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let ang = sign * 2.0 * PI / (len as f64);
        let wlen = (ang.cos(), ang.sin());
        for chunk in buf.chunks_exact_mut(len) {
            let mut w = (1.0f64, 0.0f64);
            for k in 0..half {
                let u = chunk[k];
                let v0 = chunk[k + half];
                let v = (v0.0 * w.0 - v0.1 * w.1, v0.0 * w.1 + v0.1 * w.0);
                chunk[k] = (u.0 + v.0, u.1 + v.1);
                chunk[k + half] = (u.0 - v.0, u.1 - v.1);
                w = (w.0 * wlen.0 - w.1 * wlen.1, w.0 * wlen.1 + w.1 * wlen.0);
            }
        }
        len <<= 1;
    }
    if inverse {
        let inv_n = 1.0 / (n as f64);
        for c in buf.iter_mut() {
            c.0 *= inv_n;
            c.1 *= inv_n;
        }
    }
}

/// Bluestein Chirp-Z exact arbitrary-length DFT plan computing
/// `X[a] = sum_{k=0}^{n-1} x[k] * exp(+2*pi*i * a * k / n)`.
pub struct BluesteinPlan {
    n: usize,
    m: usize,
    chirp: Vec<(f64, f64)>,
    kernel_fft: Vec<(f64, f64)>,
}

impl BluesteinPlan {
    pub fn new(n: usize) -> Self {
        let m = (2 * n - 1).next_power_of_two();
        let mut chirp = vec![(0.0, 0.0); n];
        let mut kernel = vec![(0.0, 0.0); m];
        for k in 0..n {
            // exp(+i * pi * k^2 / n) -> angle = pi * ((k*k) % (2*n)) / n
            let sq_mod = ((k as u128 * k as u128) % (2 * n as u128)) as f64;
            let ang = PI * sq_mod / (n as f64);
            let c = (ang.cos(), ang.sin());
            chirp[k] = c;
            // kernel[k] = conj(chirp[k]) = exp(-i * pi * k^2 / n)
            kernel[k] = (c.0, -c.1);
            if k > 0 {
                kernel[m - k] = (c.0, -c.1);
            }
        }
        fft_radix2(&mut kernel, false);
        Self {
            n,
            m,
            chirp,
            kernel_fft: kernel,
        }
    }

    pub fn dft_plus(&self, input: &[(f64, f64)], work: &mut Vec<(f64, f64)>, out: &mut [(f64, f64)]) {
        assert_eq!(input.len(), self.n);
        assert_eq!(out.len(), self.n);
        work.clear();
        work.resize(self.m, (0.0, 0.0));
        for k in 0..self.n {
            let x = input[k];
            let c = self.chirp[k];
            work[k] = (x.0 * c.0 - x.1 * c.1, x.0 * c.1 + x.1 * c.0);
        }
        fft_radix2(work, false);
        for (w, &b) in work.iter_mut().zip(self.kernel_fft.iter()) {
            let a = *w;
            *w = (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
        }
        fft_radix2(work, true);
        for a in 0..self.n {
            let w = work[a];
            let c = self.chirp[a];
            out[a] = (w.0 * c.0 - w.1 * c.1, w.0 * c.1 + w.1 * c.0);
        }
    }
}

#[derive(Clone, Debug)]
pub struct LatStats {
    pub max_lat: f64,
    pub min_lat: f64,
    pub max_lat_nonzero_a: f64,
    pub max_lat_norm: f64,
    pub max_lat_nonzero_a_norm: f64,
    pub max_parseval_err: f64,
}

/// Exact Fourier/Matsui `LAT` for `f: F_p -> F_p` (`exclude_zero_domain = true` gives Kloosterman sum).
pub fn compute_lat_fp(p: u64, f: &[u64], exclude_zero_domain: bool) -> LatStats {
    let pu = p as usize;
    assert_eq!(f.len(), pu);
    let plan = BluesteinPlan::new(pu);
    let mut roots = vec![(0.0, 0.0); pu];
    for (t, r) in roots.iter_mut().enumerate() {
        let ang = 2.0 * PI * (t as f64) / (p as f64);
        *r = (ang.cos(), ang.sin());
    }
    let mut inp = vec![(0.0, 0.0); pu];
    let mut out = vec![(0.0, 0.0); pu];
    let mut work = Vec::with_capacity(plan.m);

    let mut max_lat = 0.0f64;
    let mut min_lat = f64::INFINITY;
    let mut max_lat_nz = 0.0f64;
    let mut max_parseval_err = 0.0f64;
    let domain_sz = if exclude_zero_domain { pu - 1 } else { pu };
    let expected_parseval = (pu as f64) * (domain_sz as f64);

    // Exact conjugate symmetry: |LAT(-a, -b)| == |LAT(a, b)| so b in 1..=(p-1)/2 suffices.
    let half_b = (pu - 1) / 2;
    for b in 1..=half_b {
        for x in 0..pu {
            if exclude_zero_domain && x == 0 {
                inp[x] = (0.0, 0.0);
            } else {
                let idx = ((b as u64 * f[x]) % p) as usize;
                inp[x] = roots[idx];
            }
        }
        plan.dft_plus(&inp, &mut work, &mut out);
        let mut psum = 0.0f64;
        for (a, &(re, im)) in out.iter().enumerate() {
            let mag2 = re * re + im * im;
            psum += mag2;
            let mag = mag2.sqrt();
            if mag > max_lat {
                max_lat = mag;
            }
            if mag < min_lat {
                min_lat = mag;
            }
            if a != 0 && mag > max_lat_nz {
                max_lat_nz = mag;
            }
        }
        let err = (psum - expected_parseval).abs();
        if err > max_parseval_err {
            max_parseval_err = err;
        }
    }
    let sp = (p as f64).sqrt();
    LatStats {
        max_lat,
        min_lat,
        max_lat_nonzero_a: max_lat_nz,
        max_lat_norm: max_lat / sp,
        max_lat_nonzero_a_norm: max_lat_nz / sp,
        max_parseval_err,
    }
}

/// Exact additive-character `LAT` for `S_G: {1..N-1} -> F_p` (`s_g[0]` ignored).
pub fn compute_lat_ec(p: u64, n: u64, s_g: &[u64]) -> LatStats {
    let pu = p as usize;
    let nu = n as usize;
    assert_eq!(s_g.len(), nu);
    let plan = BluesteinPlan::new(nu);
    let mut roots = vec![(0.0, 0.0); pu];
    for (t, r) in roots.iter_mut().enumerate() {
        let ang = 2.0 * PI * (t as f64) / (p as f64);
        *r = (ang.cos(), ang.sin());
    }
    let mut inp = vec![(0.0, 0.0); nu];
    let mut out = vec![(0.0, 0.0); nu];
    let mut work = Vec::with_capacity(plan.m);

    let mut max_lat = 0.0f64;
    let mut min_lat = f64::INFINITY;
    let mut max_lat_nz = 0.0f64;
    let mut max_parseval_err = 0.0f64;
    let expected_parseval = (nu as f64) * ((nu - 1) as f64);

    let half_b = (pu - 1) / 2;
    for b in 1..=half_b {
        inp[0] = (0.0, 0.0);
        for k in 1..nu {
            let idx = ((b as u64 * s_g[k]) % p) as usize;
            inp[k] = roots[idx];
        }
        plan.dft_plus(&inp, &mut work, &mut out);
        let mut psum = 0.0f64;
        for (a, &(re, im)) in out.iter().enumerate() {
            let mag2 = re * re + im * im;
            psum += mag2;
            let mag = mag2.sqrt();
            if mag > max_lat {
                max_lat = mag;
            }
            if mag < min_lat {
                min_lat = mag;
            }
            if a != 0 && mag > max_lat_nz {
                max_lat_nz = mag;
            }
        }
        let err = (psum - expected_parseval).abs();
        if err > max_parseval_err {
            max_parseval_err = err;
        }
    }
    let sn = (n as f64).sqrt();
    LatStats {
        max_lat,
        min_lat,
        max_lat_nonzero_a: max_lat_nz,
        max_lat_norm: max_lat / sn,
        max_lat_nonzero_a_norm: max_lat_nz / sn,
        max_parseval_err,
    }
}

/// Exact rank-based ROC AUC with tie averaging.
pub fn roc_auc(pairs: &[(f64, u8)]) -> f64 {
    let mut v: Vec<(f64, u8)> = pairs.to_vec();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = v.iter().filter(|x| x.1 == 1).count() as f64;
    let n_neg = v.iter().filter(|x| x.1 == 0).count() as f64;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < v.len() {
        let mut j = i + 1;
        while j < v.len() && v[j].0 == v[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        let pos_in_group = v[i..j].iter().filter(|x| x.1 == 1).count() as f64;
        rank_sum_pos += pos_in_group * avg_rank;
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information in bits between two binary vectors.
pub fn mi_bc_bits(y_true: &[u8], y_pred: &[u8]) -> f64 {
    assert_eq!(y_true.len(), y_pred.len());
    let n = y_true.len() as f64;
    if n <= 1.0 {
        return 0.0;
    }
    let mut c = [[0u64; 2]; 2];
    for (&yt, &yp) in y_true.iter().zip(y_pred.iter()) {
        c[(yt & 1) as usize][(yp & 1) as usize] += 1;
    }
    let mut row = [0f64; 2];
    let mut col = [0f64; 2];
    let mut nonzero_cells = 0usize;
    let mut nonzero_rows = 0usize;
    let mut nonzero_cols = 0usize;
    for r in 0..2 {
        row[r] = (c[r][0] + c[r][1]) as f64;
        if row[r] > 0.0 {
            nonzero_rows += 1;
        }
    }
    for k in 0..2 {
        col[k] = (c[0][k] + c[1][k]) as f64;
        if col[k] > 0.0 {
            nonzero_cols += 1;
        }
    }
    let mut mi_nats = 0.0f64;
    for r in 0..2 {
        for k in 0..2 {
            if c[r][k] > 0 {
                nonzero_cells += 1;
                let pxy = (c[r][k] as f64) / n;
                let px = row[r] / n;
                let py = col[k] / n;
                mi_nats += pxy * (pxy / (px * py)).ln();
            }
        }
    }
    // Miller-Madow correction in nats: (df) / (2N)
    let df = (nonzero_cells as i64) - (nonzero_rows as i64) - (nonzero_cols as i64) + 1;
    let corr = if df > 0 {
        (df as f64) / (2.0 * n)
    } else {
        0.0
    };
    ((mi_nats - corr) / 2.0f64.ln()).max(0.0)
}

pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    if dx2 <= 0.0 || dy2 <= 0.0 {
        0.0
    } else {
        num / (dx2 * dy2).sqrt()
    }
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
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
    let slope = if den > 0.0 { num / den } else { 0.0 };
    (slope, my - slope * mx)
}

/// Canonical representative under negation `P <-> -P` (`y <= p/2`).
#[inline]
fn canon_neg(curve: &Curve, pt: Point) -> (Point, bool) {
    if pt.inf || pt.y <= curve.p / 2 {
        (pt, false)
    } else {
        (Point::affine(pt.x, curve.p - pt.y), true)
    }
}

/// Live `W = 16` stateless negation-map cycle-free Pollard rho solver (Brent's algorithm) in `O(1)` RAM.
/// Returns `(k_rec, group_ops, ram_bytes, restarts)`.
pub fn pollard_rho_w16_neg(curve: &Curve, g: Point, q: Point, base_seed: u64) -> (u64, u64, usize, u64) {
    const W: usize = 16;
    let n = curve.order;
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    // Constant-size RAM footprint: 16 step entries * (Point + 2*u64) + 2 walk states
    let ram_bytes = W * (std::mem::size_of::<Point>() + 16) + 2 * (std::mem::size_of::<Point>() + 16);

    let canonical = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
        let (cn, flipped) = canon_neg(curve, pt);
        if flipped {
            (cn, sub_mod(0, a, n), sub_mod(0, b, n))
        } else {
            (cn, a, b)
        }
    };

    loop {
        let mut rng = SplitMix64::new(base_seed.wrapping_add(restarts.wrapping_mul(0x9E37_79B9)));
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let mut step_p = [Point::INF; W];
        for i in 0..W {
            step_a[i] = rng.gen_range_inclusive(1, n - 1);
            step_b[i] = rng.gen_range_inclusive(1, n - 1);
            step_p[i] = curve.add(curve.mul(step_a[i], g), curve.mul(step_b[i], q));
        }

        let part_idx = |pt: Point| -> usize {
            if pt.inf {
                0
            } else {
                ((pt.x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize) & (W - 1)
            }
        };

        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let idx = part_idx(pt);
            let next_raw = curve.add(pt, step_p[idx]);
            *ops += 1;
            let cand = canonical(
                next_raw,
                add_mod(a, step_a[idx], n),
                add_mod(b, step_b[idx], n),
            );
            // Stateless deterministic 2-cycle escape: if cand stays in same partition, double instead.
            if part_idx(cand.0) == idx {
                let dbl_raw = curve.double(pt);
                *ops += 1;
                canonical(dbl_raw, add_mod(a, a, n), add_mod(b, b, n))
            } else {
                cand
            }
        };

        let a0 = rng.gen_range_inclusive(1, n - 1);
        let b0 = rng.gen_range_inclusive(1, n - 1);
        let p0_raw = curve.add(curve.mul(a0, g), curve.mul(b0, q));
        let mut tort = canonical(p0_raw, a0, b0);
        let mut hare = step_fn(tort.0, tort.1, tort.2, &mut total_ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 40 * isqrt_u64(n) + 256;
        let mut steps = 0u64;
        let mut collided = false;

        while steps < max_steps {
            if tort.0 == hare.0 {
                collided = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2, &mut total_ops);
            lam += 1;
            steps += 1;
        }

        if collided {
            let candidates = [
                (sub_mod(tort.1, hare.1, n), sub_mod(hare.2, tort.2, n)),
                (
                    add_mod(tort.1, hare.1, n),
                    sub_mod(0, add_mod(tort.2, hare.2, n), n),
                ),
            ];
            for &(da, db) in &candidates {
                if db != 0 {
                    if let Some(inv_db) = inv_mod(db, n) {
                        let cand = mul_mod(da, inv_db, n);
                        if curve.mul(cand, g) == q {
                            return (cand, total_ops, ram_bytes, restarts);
                        }
                    }
                }
            }
        }
        restarts += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_modular_and_tonelli_shanks() {
        for &p in &[257u64, 293, 331, 449, 599, 751, 997] {
            assert!(is_prime_u64(p));
            for x in 1..20 {
                let inv = inv_mod(x, p).unwrap();
                assert_eq!(mul_mod(x, inv, p), 1);
                let sq = mul_mod(x, x, p);
                let r = sqrt_mod(sq, p).unwrap();
                assert_eq!(mul_mod(r, r, p), sq);
            }
        }
    }

    #[test]
    fn test_panel1_ddt_and_lat_identities() {
        // Test p = 257 (2 mod 3) and p = 331 (1 mod 3)
        for &p in &[257u64, 331u64] {
            let pu = p as usize;
            let c = 73u64;
            let d = 19u64;
            let f_aff: Vec<u64> = (0..pu)
                .map(|x| add_mod(mul_mod(c, x as u64, p), d, p))
                .collect();
            let ddt_aff = compute_ddt_fp(p, &f_aff);
            let lat_aff = compute_lat_fp(p, &f_aff, false);
            assert_eq!(ddt_aff.du, p);
            assert!((lat_aff.max_lat - p as f64).abs() < 1e-6);
            assert!(lat_aff.max_parseval_err < 1e-6);

            let f_sq: Vec<u64> = (0..pu).map(|x| mul_mod(x as u64, x as u64, p)).collect();
            let ddt_sq = compute_ddt_fp(p, &f_sq);
            let lat_sq = compute_lat_fp(p, &f_sq, false);
            assert_eq!(ddt_sq.du, 1);
            assert!((lat_sq.max_lat - (p as f64).sqrt()).abs() < 1e-6);
            assert!((lat_sq.min_lat - (p as f64).sqrt()).abs() < 1e-6);
            assert!(lat_sq.max_parseval_err < 1e-6);

            let f_cu: Vec<u64> = (0..pu).map(|x| pow_mod(x as u64, 3, p)).collect();
            let ddt_cu = compute_ddt_fp(p, &f_cu);
            let lat_cu = compute_lat_fp(p, &f_cu, false);
            assert_eq!(ddt_cu.du, 2);
            assert!(lat_cu.max_lat <= 2.0 * (p as f64).sqrt() + 1e-6);

            let f_inv: Vec<u64> = (0..pu)
                .map(|x| if x == 0 { 0 } else { inv_mod(x as u64, p).unwrap() })
                .collect();
            let ddt_inv = compute_ddt_fp(p, &f_inv);
            let kl_inv = compute_lat_fp(p, &f_inv, true);
            assert_eq!(ddt_inv.du, if p % 3 == 1 { 4 } else { 2 });
            assert_eq!(ddt_inv.du_nonzero, 2);
            assert!(kl_inv.max_lat_nonzero_a <= 2.0 * (p as f64).sqrt() + 1e-6);
        }
    }

    #[test]
    fn test_bluestein_exact_vs_naive_dft() {
        let n = 43usize;
        let plan = BluesteinPlan::new(n);
        let mut rng = SplitMix64::new(12345);
        let inp: Vec<(f64, f64)> = (0..n)
            .map(|_| {
                let ang = 2.0 * PI * (rng.gen_range(n as u64) as f64) / (n as f64);
                (ang.cos(), ang.sin())
            })
            .collect();
        let mut work = Vec::new();
        let mut fast = vec![(0.0, 0.0); n];
        plan.dft_plus(&inp, &mut work, &mut fast);
        for (a, &(fre, fim)) in fast.iter().enumerate() {
            let mut sre = 0.0;
            let mut sim = 0.0;
            for (k, &(xre, xim)) in inp.iter().enumerate() {
                let ang = 2.0 * PI * ((a * k) as f64) / (n as f64);
                let (c, s) = (ang.cos(), ang.sin());
                sre += xre * c - xim * s;
                sim += xre * s + xim * c;
            }
            assert!((fre - sre).abs() < 1e-9);
            assert!((fim - sim).abs() < 1e-9);
        }
    }

    #[test]
    fn test_exact_bct_equals_ddt_sum_squares_identity() {
        let mut rng = SplitMix64::new(777);
        let (curve, g) = generate_prime_order_curve_for_prime(&mut rng, 43);
        let n = curve.order as usize;
        let mut s_g = vec![0u64; n];
        let mut cur = Point::INF;
        for slot in s_g.iter_mut().skip(1) {
            cur = curve.add(cur, g);
            *slot = cur.x;
        }
        let stats = compute_ddt_ec(curve.p, curve.order, &s_g);
        // Exact negation symmetry forces DDT(a, 0) == 1 for every a != 0.
        assert_eq!(stats.ddt_zero_min, 1);
        assert_eq!(stats.ddt_zero_max, 1);

        // Brute-force O(N^3) count of boomerang switches Delta_a Delta_b S_G(k) == 0 mod p.
        let mut brute = 0u64;
        for a in 1..n {
            for b in 1..n {
                for k in 1..n {
                    let ka = (k + a) % n;
                    let kb = (k + b) % n;
                    let kab = (k + a + b) % n;
                    if ka == 0 || kb == 0 || kab == 0 {
                        continue;
                    }
                    let d1 = sub_mod(s_g[ka], s_g[k], curve.p);
                    let d2 = sub_mod(s_g[kab], s_g[kb], curve.p);
                    if d1 == d2 {
                        brute += 1;
                    }
                }
            }
        }
        assert_eq!(stats.bct_switches, brute);
    }

    #[test]
    fn test_even_order_2descent_and_pollard_rho() {
        let mut rng = SplitMix64::new(20261225);
        let (ec_even, g_even, x0, n_odd) = generate_even_order_2torsion_curve(&mut rng, 12);
        assert_eq!(ec_even.order, 2 * n_odd);
        for k in [1u64, 2, 3, 17, 100, 101] {
            let q = ec_even.mul(k, g_even);
            if q.inf || q.x == x0 {
                continue;
            }
            let chi_q = legendre(sub_mod(q.x, x0, ec_even.p), ec_even.p);
            let expected = if k % 2 == 0 { 1 } else { -1 };
            assert_eq!(chi_q, expected);
            let q_shift = ec_even.add(q, g_even);
            if !q_shift.inf && q_shift.x != x0 {
                let chi_qs = legendre(sub_mod(q_shift.x, x0, ec_even.p), ec_even.p);
                assert_eq!(chi_qs, -chi_q);
            }
        }

        let (ec_prime, g_prime) = generate_prime_order_curve_bits(&mut rng, 12);
        let k_true = rng.gen_range_inclusive(2, ec_prime.order - 2);
        let q = ec_prime.mul(k_true, g_prime);
        let (k_rec, _ops, _ram, _restarts) = pollard_rho_w16_neg(&ec_prime, g_prime, q, 42);
        assert_eq!(k_rec, k_true);
        assert_eq!(ec_prime.mul(k_rec, g_prime), q);
    }
}
