#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

// ============================================================================
// SplitMix64 deterministic PRNG (splitmix64-v1)
// ============================================================================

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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range_u64(&mut self, lo: u64, hi_inclusive: u64) -> u64 {
        debug_assert!(lo <= hi_inclusive);
        let span = hi_inclusive - lo;
        if span == u64::MAX {
            return self.next_u64();
        }
        let width = span + 1;
        let threshold = width.wrapping_neg() % width;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return lo + (r % width);
            }
        }
    }
}

#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

// ============================================================================
// Exact Prime-Field Arithmetic (u64 modulus, u128 intermediate)
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    if s >= u128::from(p) {
        (s - u128::from(p)) as u64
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
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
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
    for small in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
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
    while (q & 1) == 0 {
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
    let mut c = 0u32;
    while (n & 1) == 0 {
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

pub fn all_divisors(n: u64) -> Vec<u64> {
    let fac = factor_u64(n);
    let mut divs = vec![1u64];
    for (p, e) in fac {
        let cur_len = divs.len();
        let mut pw = 1u64;
        for _ in 0..e {
            pw *= p;
            for i in 0..cur_len {
                divs.push(divs[i] * pw);
            }
        }
    }
    divs
}

pub fn primitive_root_mod_prime(n: u64) -> u64 {
    let phi = n - 1;
    let fac = factor_u64(phi);
    'outer: for g in 2..n {
        for &(q, _) in &fac {
            if mod_pow(g, phi / q, n) == 1 {
                continue 'outer;
            }
        }
        return g;
    }
    unreachable!("prime always has a primitive root")
}

// ============================================================================
// Short Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a*x + b
// ============================================================================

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

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl Curve {
    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mod_mul(pt.y, pt.y, self.p);
        let x2 = mod_mul(pt.x, pt.x, self.p);
        let x3 = mod_mul(x2, pt.x, self.p);
        let rhs = mod_add(mod_add(x3, mod_mul(self.a, pt.x, self.p), self.p), self.b, self.p);
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::affine(pt.x, self.p - pt.y)
        }
    }

    #[inline]
    pub fn double(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        let x2 = mod_mul(pt.x, pt.x, self.p);
        let num = mod_add(mod_add(mod_add(x2, x2, self.p), x2, self.p), self.a, self.p);
        let den = mod_add(pt.y, pt.y, self.p);
        let inv = mod_inv(den, self.p).expect("prime modulus inverse");
        let lam = mod_mul(num, inv, self.p);
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), pt.x, self.p), pt.x, self.p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(pt.x, x3, self.p), self.p), pt.y, self.p);
        Point::affine(x3, y3)
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double(p1);
            } else {
                return Point::INF;
            }
        }
        let num = mod_sub(p2.y, p1.y, self.p);
        let den = mod_sub(p2.x, p1.x, self.p);
        let inv = mod_inv(den, self.p).expect("prime modulus inverse");
        let lam = mod_mul(num, inv, self.p);
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), p1.x, self.p), p2.x, self.p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
        Point::affine(x3, y3)
    }

    pub fn mul(&self, mut base: Point, mut k: u64) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }

    pub fn mul_signed(&self, base: Point, k: i128) -> Point {
        if k >= 0 {
            self.mul(base, k as u64)
        } else {
            self.neg(self.mul(base, (-k) as u64))
        }
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range_u64(0, self.p - 1);
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 0 {
                    y
                } else if y == 0 {
                    0
                } else {
                    self.p - y
                };
                let pt = Point::affine(x, y);
                if !pt.inf {
                    return pt;
                }
            }
        }
    }
}

/// 4-bit fixed-base comb table for fast, honestly counted scalar multiplication [s]P.
pub struct FixedComb4 {
    tables: Vec<[Point; 16]>,
}

impl FixedComb4 {
    pub fn build(curve: &Curve, base: Point, max_bits: u32) -> (Self, u64) {
        let windows = max_bits.div_ceil(4) as usize;
        let mut tables = Vec::with_capacity(windows);
        let mut cur = base;
        let mut ops = 0u64;
        for w in 0..windows {
            let mut tbl = [Point::INF; 16];
            tbl[1] = cur;
            for i in 2..16 {
                tbl[i] = curve.add(tbl[i - 1], cur);
                ops += 1;
            }
            tables.push(tbl);
            if w + 1 < windows {
                for _ in 0..4 {
                    cur = curve.double(cur);
                    ops += 1;
                }
            }
        }
        (Self { tables }, ops)
    }

    pub fn mul(&self, curve: &Curve, mut s: u64) -> (Point, u64) {
        let mut acc = Point::INF;
        let mut ops = 0u64;
        for tbl in &self.tables {
            let nib = (s & 0xF) as usize;
            s >>= 4;
            if nib != 0 {
                if acc.inf {
                    acc = tbl[nib];
                } else {
                    acc = curve.add(acc, tbl[nib]);
                    ops += 1;
                }
            }
            if s == 0 {
                break;
            }
        }
        (acc, ops)
    }
}

/// Exact BSGS Hasse-interval order check returning Some(N) when #E(F_p) is strictly prime N.
fn find_prime_order_hasse(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Curve> {
    let mut tmp = Curve {
        p,
        a,
        b,
        order: 0,
        gen: Point::INF,
    };
    let g = tmp.random_point(rng);
    let h_rad = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(h_rad);
    let hi = p + 1 + h_rad;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::INF;
    for j in 0..m {
        if cur.inf {
            baby.entry(u64::MAX).or_default().push(j);
        } else {
            baby.entry(cur.x).or_default().push(j);
        }
        cur = tmp.add(cur, g);
    }

    let step_pt = tmp.mul(g, m);
    let mut giant = tmp.mul(g, lo);
    let mut candidates = Vec::new();
    let max_i = width / m + 2;
    for i in 0..=max_i {
        let key = if giant.inf { u64::MAX } else { giant.x };
        if let Some(js) = baby.get(&key) {
            for &j in js {
                let base_exp = lo + i * m;
                // giant = [base_exp]G; if giant == [j]G => [base_exp - j]G == O; if giant == -[j]G => [base_exp + j]G == O
                if base_exp >= j {
                    let cand = base_exp - j;
                    if cand >= lo && cand <= hi && tmp.mul(g, cand).inf {
                        candidates.push(cand);
                    }
                }
                let cand2 = base_exp + j;
                if cand2 >= lo && cand2 <= hi && tmp.mul(g, cand2).inf {
                    candidates.push(cand2);
                }
            }
        }
        giant = tmp.add(giant, step_pt);
    }
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() != 1 {
        return None;
    }
    let n = candidates[0];
    if !is_prime_u64(n) {
        return None;
    }
    // Verify second independent point has order dividing n (proves #E(F_p) = n uniquely in Hasse interval).
    let h = tmp.random_point(rng);
    if !tmp.mul(h, n).inf {
        return None;
    }
    tmp.order = n;
    tmp.gen = g;
    Some(tmp)
}

/// Generate a prime-order curve with floor(log2(N)) == bits and N > min_order.
pub fn generate_prime_order_curve(bits: u32, min_order: u64, rng: &mut SplitMix64) -> Curve {
    let lo_p = (1u64 << bits) + (1u64 << (bits - 2));
    let hi_p = (1u64 << (bits + 1)) - 1;
    loop {
        let mut p = rng.gen_range_u64(lo_p, hi_p) | 1;
        while p <= hi_p && !is_prime_u64(p) {
            p += 2;
        }
        if p > hi_p {
            continue;
        }
        for _ in 0..24 {
            let a = rng.gen_range_u64(1, p - 1);
            let b = rng.gen_range_u64(1, p - 1);
            let disc = mod_add(
                mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
                mod_mul(27, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            if let Some(curve) = find_prime_order_hasse(p, a, b, rng) {
                let ord_bits = 63 - curve.order.leading_zeros();
                if ord_bits == bits && curve.order > min_order {
                    return curve;
                }
            }
        }
    }
}

/// Generate a prime-order curve whose N - 1 has a divisor d close to N^(1/3) with even M = (N-1)/d.
pub fn generate_cheon_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, u64) {
    loop {
        let curve = generate_prime_order_curve(bits, 1u64 << bits, rng);
        let n = curve.order;
        let target = (n as f64).cbrt();
        let lo = (0.55 * target).max(4.0);
        let hi = 1.85 * target;
        let divs = all_divisors(n - 1);
        let mut best: Option<(f64, u64)> = None;
        for d in divs {
            if d < 4 {
                continue;
            }
            let m = (n - 1) / d;
            if (m & 1) != 0 || m < 4 {
                continue;
            }
            let df = d as f64;
            if df >= lo && df <= hi {
                let err = (df / target).ln().abs();
                if best.is_none() || err < best.unwrap().0 {
                    best = Some((err, d));
                }
            }
        }
        if let Some((_, d)) = best {
            return (curve, d);
        }
    }
}

// ============================================================================
// Panel 1 Solvers: Exact 2-Stage Cheon BSGS & Cold W=16 Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct CheonSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub cheon_steps: u64,
    pub cheon_ec_ops: u64,
    pub stage1_steps: u64,
    pub stage2_steps: u64,
    pub peak_table_entries: usize,
}

pub fn solve_cheon_rm1(
    curve: &Curve,
    q_pt: Point,
    q_d: Point,
    d: u64,
    zeta: u64,
) -> CheonSolveResult {
    let n = curve.order;
    let m = (n - 1) / d;
    debug_assert_eq!(d * m, n - 1);
    debug_assert_eq!(m % 2, 0);

    let max_bits = 64 - n.leading_zeros();
    let (comb_g, pre_g) = FixedComb4::build(curve, curve.gen, max_bits);
    let (comb_qd, pre_qd) = FixedComb4::build(curve, q_d, max_bits);
    let mut ec_ops = pre_g + pre_qd;
    let mut stage1_steps = 0u64;

    // Stage 1: Recover u in [0, M) where Q_d = [zeta^(d*u)]G.
    // Since M is even, zeta^(d * M/2) == -1 mod N, so x([zeta^(d*u)]G) == x([zeta^(d*(u + M/2))]G).
    // Search u_half in [0, M/2) using BSGS on x-coordinates!
    let half_m = m / 2;
    let b1 = ((half_m as f64).sqrt().ceil() as u64).max(1);
    let step_h = mod_pow(zeta, d, n);
    let mut baby1: HashMap<u64, u64> = HashMap::with_capacity(b1 as usize + 1);
    let mut sc = 1u64;
    for i in 0..b1 {
        let (pt, ops) = comb_g.mul(curve, sc);
        ec_ops += ops;
        stage1_steps += 1;
        baby1.entry(pt.x).or_insert(i);
        sc = mod_mul(sc, step_h, n);
    }

    let step_h_inv = mod_inv(step_h, n).expect("invertible mod prime N");
    let giant_mul = mod_pow(step_h_inv, b1, n);
    let m1 = half_m.div_ceil(b1);
    let mut g_sc = 1u64;
    let mut u_found: Option<u64> = None;
    's1: for j in 0..=m1 {
        let (pt, ops) = comb_qd.mul(curve, g_sc);
        ec_ops += ops;
        stage1_steps += 1;
        if let Some(&i) = baby1.get(&pt.x) {
            let cand1 = (i + j * b1) % m;
            let cand2 = (cand1 + half_m) % m;
            for cand in [cand1, cand2] {
                let s_chk = mod_pow(step_h, cand, n);
                let (chk_pt, chk_ops) = comb_g.mul(curve, s_chk);
                ec_ops += chk_ops;
                if chk_pt == q_d {
                    u_found = Some(cand);
                    break 's1;
                }
            }
        }
        g_sc = mod_mul(g_sc, giant_mul, n);
    }
    let u = u_found.expect("Cheon Stage 1 must recover u");
    let peak_s1 = baby1.len();

    // Stage 2: Recover v in [0, d) where Q = [zeta^(u + v*M)]G.
    let (comb_q, pre_q) = FixedComb4::build(curve, q_pt, max_bits);
    ec_ops += pre_q;
    let mut stage2_steps = 0u64;
    let b2 = ((d as f64).sqrt().ceil() as u64).max(1);
    let base_u = mod_pow(zeta, u, n);
    let step_v = mod_pow(zeta, m, n);
    let mut baby2: HashMap<Point, u64> = HashMap::with_capacity(b2 as usize + 1);
    let mut sc2 = base_u;
    for i in 0..b2 {
        let (pt, ops) = comb_g.mul(curve, sc2);
        ec_ops += ops;
        stage2_steps += 1;
        baby2.entry(pt).or_insert(i);
        sc2 = mod_mul(sc2, step_v, n);
    }

    let step_v_inv = mod_inv(step_v, n).expect("invertible mod prime N");
    let giant_mul2 = mod_pow(step_v_inv, b2, n);
    let m2 = d.div_ceil(b2);
    let mut g_sc2 = 1u64;
    let mut v_found: Option<u64> = None;
    for j in 0..=m2 {
        let (pt, ops) = comb_q.mul(curve, g_sc2);
        ec_ops += ops;
        stage2_steps += 1;
        if let Some(&i) = baby2.get(&pt) {
            let v_cand = (i + j * b2) % d;
            let k_cand = mod_pow(zeta, u + v_cand * m, n);
            if curve.mul(curve.gen, k_cand) == q_pt {
                v_found = Some(v_cand);
                break;
            }
        }
        g_sc2 = mod_mul(g_sc2, giant_mul2, n);
    }
    let v = v_found.expect("Cheon Stage 2 must recover v");
    let k_rec = mod_pow(zeta, u + v * m, n);
    let verified = curve.mul(curve.gen, k_rec) == q_pt;

    CheonSolveResult {
        k_rec,
        verified,
        cheon_steps: stage1_steps + stage2_steps,
        cheon_ec_ops: ec_ops,
        stage1_steps,
        stage2_steps,
        peak_table_entries: peak_s1.max(baby2.len()),
    }
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub ec_ops: u64,
    pub restarts: u64,
}

/// Standard cold W=16 additive-walk Pollard rho with Brent cycle detection.
pub fn solve_pollard_rho_w16(curve: &Curve, q_pt: Point, seed: u64) -> RhoSolveResult {
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut jump_a = [0u64; 16];
        let mut jump_b = [0u64; 16];
        let mut jump_pt = [Point::INF; 16];
        for i in 0..16 {
            let a = rng.gen_range_u64(1, n - 1);
            let b = rng.gen_range_u64(1, n - 1);
            jump_a[i] = a;
            jump_b[i] = b;
            jump_pt[i] = curve.add(curve.mul(curve.gen, a), curve.mul(q_pt, b));
            total_ops += 1; // partition table entry setup
        }
        let step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = (mix64(pt.x) & 15) as usize;
            let npt = curve.add(pt, jump_pt[idx]);
            let na = mod_add(a, jump_a[idx], n);
            let nb = mod_add(b, jump_b[idx], n);
            (npt, na, nb)
        };

        let a0 = rng.gen_range_u64(1, n - 1);
        let b0 = rng.gen_range_u64(1, n - 1);
        let p0 = curve.add(curve.mul(curve.gen, a0), curve.mul(q_pt, b0));

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (p0, a0, b0);
        let mut hare = step(p0, a0, b0);
        total_ops += 1;

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2);
            total_ops += 1;
            lam += 1;
        }

        let db = mod_sub(tort.2, hare.2, n);
        if db != 0 {
            let da = mod_sub(hare.1, tort.1, n);
            let inv_db = mod_inv(db, n).expect("prime N");
            let k_rec = mod_mul(da, inv_db, n);
            let verified = curve.mul(curve.gen, k_rec) == q_pt;
            if verified {
                return RhoSolveResult {
                    k_rec,
                    verified,
                    ec_ops: total_ops,
                    restarts,
                };
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// Panel 2 Solvers: Bounded-Interval k in [0, W] (4 Matched Solvers)
// ============================================================================

#[derive(Clone, Debug)]
pub struct IntervalSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub table_entries: usize,
    pub peak_ram_bytes: usize,
    pub restarts: u64,
}

/// Solver 1: <-1>-quotiented centered BSGS on [-W/2, W/2] (~1.00 * sqrt(W) ops, O(sqrt(W)) RAM).
pub fn solve_bsgs_centered_negation(curve: &Curve, q_pt: Point, w: u64) -> IntervalSolveResult {
    let half_w = w / 2;
    let q_cent = curve.add(q_pt, curve.neg(curve.mul(curve.gen, half_w)));
    let sq = (w as f64).sqrt();
    let b = ((sq / 2.0).floor() as u64).max(1);
    let mut steps = 0u64;

    // Baby steps: x([i]G) -> i for i in 0..=b
    let mut baby: HashMap<u64, u64> = HashMap::with_capacity(b as usize + 2);
    let mut cur = Point::INF;
    for i in 0..=b {
        let key = if cur.inf { u64::MAX } else { cur.x };
        baby.entry(key).or_insert(i);
        if i < b {
            cur = curve.add(cur, curve.gen);
            steps += 1;
        }
    }

    let stride = 2 * b;
    let stride_pt = curve.mul(curve.gen, stride);
    let neg_stride_pt = curve.neg(stride_pt);
    let max_j = (half_w / stride) + 2;

    let try_hit = |j: u64, i: u64| -> Option<u64> {
        let base = (j * stride) as i128;
        let ii = i as i128;
        let hw = half_w as i128;
        for kp in [base + ii, base - ii, -(base + ii), -(base - ii)] {
            let k_cand = hw + kp;
            if k_cand >= 0 && k_cand <= w as i128 {
                let ku = k_cand as u64;
                if curve.mul(curve.gen, ku) == q_pt {
                    return Some(ku);
                }
            }
        }
        None
    };

    let mut q_minus = q_cent; // Q' - [2jB]G
    let mut q_plus = q_cent;  // Q' + [2jB]G
    let mut k_found: Option<u64> = None;

    'outer: for j in 0..=max_j {
        let key_m = if q_minus.inf { u64::MAX } else { q_minus.x };
        if let Some(&i) = baby.get(&key_m) {
            if let Some(k) = try_hit(j, i) {
                k_found = Some(k);
                break 'outer;
            }
        }
        if j > 0 {
            let key_p = if q_plus.inf { u64::MAX } else { q_plus.x };
            if let Some(&i) = baby.get(&key_p) {
                if let Some(k) = try_hit(j, i) {
                    k_found = Some(k);
                    break 'outer;
                }
            }
        }
        q_minus = curve.add(q_minus, neg_stride_pt);
        q_plus = curve.add(q_plus, stride_pt);
        steps += 2;
    }

    let k_rec = k_found.expect("centered negation BSGS must solve");
    let verified = curve.mul(curve.gen, k_rec) == q_pt;
    let table_entries = baby.len();
    IntervalSolveResult {
        k_rec,
        verified,
        steps,
        table_entries,
        peak_ram_bytes: table_entries * 24,
        restarts: 0,
    }
}

pub struct JumpTable {
    pub jumps: Vec<u64>,
    pub pts: Vec<Point>,
    pub mean: f64,
}

pub fn build_jump_table(
    curve: &Curve,
    beta: f64,
    r: usize,
    even: bool,
    rng: &mut SplitMix64,
) -> JumpTable {
    let mut jumps = Vec::with_capacity(r);
    if even {
        let half = (beta / 2.0).max(2.0);
        let hi = (2.0 * half).round().max(2.0) as u64;
        let mut raw: Vec<u64> = (0..r).map(|_| rng.gen_range_u64(1, hi)).collect();
        let mean_raw = raw.iter().sum::<u64>() as f64 / r as f64;
        let sc = half / mean_raw;
        for v in &mut raw {
            *v = ((*v as f64 * sc).round() as u64).max(1);
        }
        raw[0] = 1; // guarantees gcd(raw) == 1 => gcd(2*raw) == 2
        for v in raw {
            jumps.push(2 * v);
        }
    } else {
        let hi = (2.0 * beta).round().max(2.0) as u64;
        let mut raw: Vec<u64> = (0..r).map(|_| rng.gen_range_u64(1, hi)).collect();
        let mean_raw = raw.iter().sum::<u64>() as f64 / r as f64;
        let sc = beta / mean_raw;
        for v in &mut raw {
            *v = ((*v as f64 * sc).round() as u64).max(1);
        }
        raw[0] = 1; // guarantees gcd == 1
        jumps = raw;
    }
    let pts = jumps.iter().map(|&s| curve.mul(curve.gen, s)).collect();
    let mean = jumps.iter().sum::<u64>() as f64 / r as f64;
    JumpTable { jumps, pts, mean }
}

/// Solver 2: Classic interleaved Pollard 2-kangaroo (Tame at W/2, Wild at Q) with DP table (~2.00 * sqrt(W)).
pub fn solve_pollard_2kangaroo(
    curve: &Curve,
    q_pt: Point,
    w: u64,
    dp_bits: u32,
    jt: &JumpTable,
) -> IntervalSolveResult {
    let mask = (1u64 << dp_bits) - 1;
    let r_mask = jt.jumps.len() - 1;
    let sq = (w as f64).sqrt();
    let max_steps_attempt = (24.0 * sq).ceil() as u64;

    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let mut peak_entries = 0usize;

    let n = curve.order as i128;
    loop {
        let salt = mix64(0x2000_0000_0000_0000u64.wrapping_add(restarts));
        let half_w = w / 2;
        let mut p_t = curve.mul(curve.gen, half_w + restarts);
        let mut d_t: i128 = (half_w + restarts) as i128;
        let mut p_w = q_pt;
        let mut d_w: i128 = 0;

        let mut dp_table: HashMap<Point, (bool, i128)> = HashMap::new(); // Point -> (is_wild, dist)
        let mut attempt_steps = 0u64;

        while attempt_steps < max_steps_attempt {
            // Tame step
            let kt = if p_t.inf { u64::MAX } else { p_t.x ^ p_t.y.rotate_left(17) };
            if (mix64(kt ^ salt) & mask) == 0 {
                if let Some(&(was_wild, prev_d)) = dp_table.get(&p_t) {
                    if was_wild {
                        let k_cand = (d_t - prev_d).rem_euclid(n) as u64;
                        if k_cand <= w && curve.mul(curve.gen, k_cand) == q_pt {
                            peak_entries = peak_entries.max(dp_table.len());
                            return IntervalSolveResult {
                                k_rec: k_cand,
                                verified: true,
                                steps: total_steps,
                                table_entries: peak_entries,
                                peak_ram_bytes: peak_entries * 24,
                                restarts,
                            };
                        }
                    }
                } else {
                    dp_table.insert(p_t, (false, d_t));
                }
            }
            let h_t = (mix64(kt ^ 0x1357_9BDF_2468_ACE0u64 ^ salt) as usize) & r_mask;
            p_t = curve.add(p_t, jt.pts[h_t]);
            d_t += jt.jumps[h_t] as i128;
            total_steps += 1;
            attempt_steps += 1;

            // Wild step
            let kw = if p_w.inf { u64::MAX } else { p_w.x ^ p_w.y.rotate_left(17) };
            if (mix64(kw ^ salt) & mask) == 0 {
                if let Some(&(was_wild, prev_d)) = dp_table.get(&p_w) {
                    if !was_wild {
                        let k_cand = (prev_d - d_w).rem_euclid(n) as u64;
                        if k_cand <= w && curve.mul(curve.gen, k_cand) == q_pt {
                            peak_entries = peak_entries.max(dp_table.len());
                            return IntervalSolveResult {
                                k_rec: k_cand,
                                verified: true,
                                steps: total_steps,
                                table_entries: peak_entries,
                                peak_ram_bytes: peak_entries * 24,
                                restarts,
                            };
                        }
                    }
                } else {
                    dp_table.insert(p_w, (true, d_w));
                }
            }
            let h_w = (mix64(kw ^ 0x1357_9BDF_2468_ACE0u64 ^ salt) as usize) & r_mask;
            p_w = curve.add(p_w, jt.pts[h_w]);
            d_w += jt.jumps[h_w] as i128;
            total_steps += 1;
            attempt_steps += 1;
        }
        peak_entries = peak_entries.max(dp_table.len());
        restarts += 1;
    }
}

/// Solver 3: Galbraith-Pollard-Ruprai 4-kangaroo (~1.714 * sqrt(W), even jumps, DP table).
/// Centered k' = k - W/2 in [-W/2, W/2]:
///   T1 = a (even), T2 = a + 1 (odd) with a = floor(0.30 * W) & ~1,
///   W1 = +Q' (parity p), W2 = -Q' (same parity p).
/// Even jumps keep T1 and T2 disjoint while placing {T_p, W1, W2} on the same parity class!
pub fn solve_four_kangaroo(
    curve: &Curve,
    q_pt: Point,
    w: u64,
    dp_bits: u32,
    jt_even: &JumpTable,
) -> IntervalSolveResult {
    let half_w = w / 2;
    let q_cent = curve.add(q_pt, curve.neg(curve.mul(curve.gen, half_w)));
    let neg_q_cent = curve.neg(q_cent);
    let mask = (1u64 << dp_bits) - 1;
    let r_mask = jt_even.jumps.len() - 1;
    let sq = (w as f64).sqrt();
    let max_steps_attempt = (24.0 * sq).ceil() as u64;

    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let mut peak_entries = 0usize;

    let n = curve.order as i128;
    let inv2 = curve.order.div_ceil(2);
    let a_base = (((0.30 * w as f64).floor() as u64) & !1) as i128;

    loop {
        let salt = mix64(0x4000_0000_0000_0000u64.wrapping_add(restarts));
        let shift = (2 * restarts) as i128;
        let t1_start = a_base + shift;
        let t2_start = a_base + 1 + shift;

        // State: (Point, coeff_kp in {0, 1, -1}, offset)
        let mut kangs: [(Point, i8, i128); 4] = [
            (curve.mul_signed(curve.gen, t1_start), 0, t1_start),
            (curve.mul_signed(curve.gen, t2_start), 0, t2_start),
            (q_cent, 1, 0),
            (neg_q_cent, -1, 0),
        ];

        let mut dp_table: HashMap<Point, (i8, i128)> = HashMap::new();
        let mut attempt_steps = 0u64;

        while attempt_steps < max_steps_attempt {
            for kang in &mut kangs {
                let (pt, ck, off) = *kang;
                let key_pt = if pt.inf { u64::MAX } else { pt.x ^ pt.y.rotate_left(19) };
                if (mix64(key_pt ^ salt) & mask) == 0 {
                    if let Some(&(pck, poff)) = dp_table.get(&pt) {
                        if pck != ck {
                            // (ck - pck) * k' == poff - off (mod N)
                            let dck = i128::from(ck) - i128::from(pck);
                            let rhs_mod = (poff - off).rem_euclid(n) as u64;
                            let kp_mod = match dck {
                                1 => rhs_mod,
                                -1 => mod_sub(0, rhs_mod, curve.order),
                                2 => mod_mul(rhs_mod, inv2, curve.order),
                                -2 => mod_mul(mod_sub(0, rhs_mod, curve.order), inv2, curve.order),
                                _ => unreachable!(),
                            };
                            let k_cand = mod_add(kp_mod, half_w, curve.order);
                            if k_cand <= w && curve.mul(curve.gen, k_cand) == q_pt {
                                peak_entries = peak_entries.max(dp_table.len());
                                return IntervalSolveResult {
                                    k_rec: k_cand,
                                    verified: true,
                                    steps: total_steps,
                                    table_entries: peak_entries,
                                    peak_ram_bytes: peak_entries * 24,
                                    restarts,
                                };
                            }
                        }
                    } else {
                        dp_table.insert(pt, (ck, off));
                    }
                }
                let h = (mix64(key_pt ^ 0x2468_ACE0_1357_9BDFu64 ^ salt) as usize) & r_mask;
                let npt = curve.add(pt, jt_even.pts[h]);
                let noff = off + jt_even.jumps[h] as i128;
                *kang = (npt, ck, noff);
                total_steps += 1;
                attempt_steps += 1;
            }
        }
        peak_entries = peak_entries.max(dp_table.len());
        restarts += 1;
    }
}

pub struct GprJumpTable {
    pub jumps: Vec<u64>,
    pub pts: Vec<Point>,
    pub esc_jumps: Vec<u64>,
    pub esc_pts: Vec<Point>,
}

pub fn build_gpr_jump_table(
    curve: &Curve,
    w: u64,
    dp_bits: u32,
    r: usize,
    rng: &mut SplitMix64,
) -> GprJumpTable {
    let l = (1u64 << dp_bits) as f64;
    let max_j = ((w as f64) / (12.0 * l.sqrt()))
        .round()
        .clamp(4.0, (w / 32).max(4) as f64) as u64;
    let mut jumps: Vec<u64> = (0..r).map(|_| rng.gen_range_u64(1, max_j)).collect();
    jumps[0] = 1;
    let esc_jumps: Vec<u64> = (0..r).map(|_| rng.gen_range_u64(1, max_j)).collect();
    let pts = jumps.iter().map(|&s| curve.mul(curve.gen, s)).collect();
    let esc_pts = esc_jumps.iter().map(|&s| curve.mul(curve.gen, s)).collect();
    GprJumpTable {
        jumps,
        pts,
        esc_jumps,
        esc_pts,
    }
}

/// Solver 4: Galbraith-Ruprai <-1>-equivalence-class centered walk on [-W/2, W/2]
/// with canonical y <= (p-1)/2, deterministic memoryless 2-cycle escape, 1-EC-add
/// wrap-around launchers, and DP table (~1.36..1.45 * sqrt(W), O(1) RAM).
pub fn solve_gpr_equivalence_kangaroo(
    curve: &Curve,
    q_pt: Point,
    w: u64,
    dp_bits: u32,
    jt: &GprJumpTable,
    start_seed: u64,
) -> IntervalSolveResult {
    let half_w = w / 2;
    let q_cent = curve.add(q_pt, curve.neg(curve.mul(curve.gen, half_w)));
    let mask = (1u64 << dp_bits) - 1;
    let r_mask = jt.jumps.len() - 1;
    let l = 1u64 << dp_bits;
    let max_walk = (l * 6).max(12);
    let sq = (w as f64).sqrt();
    let max_steps_attempt = (20.0 * sq).ceil() as u64;

    let half_p = (curve.p - 1) / 2;
    let canon = |pt: Point, ck: i8, off: i128| -> (Point, i8, i128) {
        if pt.inf || pt.y <= half_p {
            (pt, ck, off)
        } else {
            (curve.neg(pt), -ck, -off)
        }
    };

    // Wrap-around 1-EC-add launchers for Tame in [0, W/2] and Wild offset in [-W/4, W/4]
    let t_max = half_w as i128;
    let t_span = t_max + 1;
    let w_half = (w / 4) as i128;
    let w_span = 2 * w_half + 1;
    let stride_t = ((t_max as f64 * 0.618_033_988_7).round() as i128).max(1);
    let stride_w = ((w_span as f64 * 0.618_033_988_7).round() as i128).max(1);

    let pt_stride_t = curve.mul(curve.gen, stride_t as u64);
    let pt_wrap_t = curve.mul_signed(curve.gen, stride_t - t_span);
    let pt_stride_w = curve.mul(curve.gen, stride_w as u64);
    let pt_wrap_w = curve.mul_signed(curve.gen, stride_w - w_span);

    let n = curve.order as i128;
    let inv2 = curve.order.div_ceil(2);
    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let mut peak_entries = 0usize;
    let mut rng = SplitMix64::new(start_seed);

    loop {
        let salt = mix64(0x6000_0000_0000_0000u64.wrapping_add(restarts));
        let mut t_cur = rng.gen_range_u64(0, half_w) as i128;
        let mut p_t_launch = curve.mul(curve.gen, t_cur as u64);
        let mut w_cur = (rng.gen_range_u64(0, (2 * w_half) as u64) as i128) - w_half;
        let mut p_w_launch = curve.add(q_cent, curve.mul_signed(curve.gen, w_cur));

        let mut dp_table: HashMap<u64, (i8, i128)> = HashMap::new(); // x -> (ck, off), 16B packed
        let mut attempt_steps = 0u64;
        let mut turn = 0u64;

        while attempt_steps < max_steps_attempt {
            let is_wild = (turn & 1) == 1;
            turn += 1;

            let (mut pt, mut ck, mut off) = if !is_wild {
                if t_cur + stride_t > t_max {
                    t_cur += stride_t - t_span;
                    p_t_launch = curve.add(p_t_launch, pt_wrap_t);
                } else {
                    t_cur += stride_t;
                    p_t_launch = curve.add(p_t_launch, pt_stride_t);
                }
                total_steps += 1; // honestly charge launcher addition
                attempt_steps += 1;
                (p_t_launch, 0i8, t_cur)
            } else {
                if w_cur + stride_w > w_half {
                    w_cur += stride_w - w_span;
                    p_w_launch = curve.add(p_w_launch, pt_wrap_w);
                } else {
                    w_cur += stride_w;
                    p_w_launch = curve.add(p_w_launch, pt_stride_w);
                }
                total_steps += 1; // honestly charge launcher addition
                attempt_steps += 1;
                (p_w_launch, 1i8, w_cur)
            };

            let mut prev: Option<(Point, i8, i128)> = None;
            let mut recent_x = [u64::MAX - 1; 6];
            let mut recent_len = 0usize;
            for _ in 0..max_walk {
                let xk = if pt.inf { u64::MAX } else { pt.x };
                if (mix64(xk ^ 0xAAAA_AAAA_AAAA_AAAAu64 ^ salt) & mask) == 0 {
                    if let Some(&(pck, poff)) = dp_table.get(&xk) {
                        let cases = [
                            (i128::from(ck) - i128::from(pck), poff - off),
                            (i128::from(ck) + i128::from(pck), -(poff + off)),
                        ];
                        for (dck, rhs) in cases {
                            if dck != 0 {
                                let rhs_mod = rhs.rem_euclid(n) as u64;
                                let kp_mod = match dck {
                                    1 => rhs_mod,
                                    -1 => mod_sub(0, rhs_mod, curve.order),
                                    2 => mod_mul(rhs_mod, inv2, curve.order),
                                    -2 => mod_mul(mod_sub(0, rhs_mod, curve.order), inv2, curve.order),
                                    _ => continue,
                                };
                                let k_cand = mod_add(kp_mod, half_w, curve.order);
                                if k_cand <= w && curve.mul(curve.gen, k_cand) == q_pt {
                                    peak_entries = peak_entries.max(dp_table.len());
                                    return IntervalSolveResult {
                                        k_rec: k_cand,
                                        verified: true,
                                        steps: total_steps,
                                        table_entries: peak_entries,
                                        peak_ram_bytes: peak_entries * 16,
                                        restarts,
                                    };
                                }
                            }
                        }
                    } else {
                        dp_table.insert(xk, (ck, off));
                    }
                    break;
                }

                let (cpt, cck, coff) = canon(pt, ck, off);
                let cx = if cpt.inf { u64::MAX } else { cpt.x };
                let h = (mix64(cx ^ salt) as usize) & r_mask;
                let mut npt = curve.add(cpt, jt.pts[h]);
                let mut nck = cck;
                let mut noff = coff + jt.jumps[h] as i128;
                total_steps += 1;
                attempt_steps += 1;

                let nx = if npt.inf { u64::MAX } else { npt.x };
                if let Some((ppt, pck, poff)) = prev {
                    let px = if ppt.inf { u64::MAX } else { ppt.x };
                    if nx == px {
                        // Deterministic memoryless 2-cycle escape from canonical smaller-x endpoint
                        let (e_pt, e_ck, e_off) = if cx < px {
                            (cpt, cck, coff)
                        } else {
                            canon(ppt, pck, poff)
                        };
                        let ex = if e_pt.inf { u64::MAX } else { e_pt.x };
                        let eh = (mix64(ex ^ 0xCAFE_BABE_DEAD_BEEFu64 ^ salt) as usize) & r_mask;
                        npt = curve.add(e_pt, jt.esc_pts[eh]);
                        nck = e_ck;
                        noff = e_off + jt.esc_jumps[eh] as i128;
                        total_steps += 1;
                        attempt_steps += 1;
                        prev = None;
                    } else if recent_x[..recent_len].contains(&nx) {
                        // Short fruitless 4/6-cycle detected: abort walk cleanly instead of looping
                        break;
                    } else {
                        prev = Some((pt, ck, off));
                    }
                } else {
                    prev = Some((pt, ck, off));
                }
                recent_x[recent_len % 6] = cx;
                if recent_len < 6 {
                    recent_len += 1;
                }
                pt = npt;
                ck = nck;
                off = noff;
            }
        }
        peak_entries = peak_entries.max(dp_table.len());
        restarts += 1;
    }
}

// ============================================================================
// Panel 3: Short-Exponent Indistinguishability Audit Helpers
// ============================================================================

/// Build bitset of all x-coordinates representable as P_i +- P_j from the B_pairs smallest-x points.
pub fn build_m2_smooth_bitset(curve: &Curve, smooth_c: f64) -> (Vec<u64>, usize) {
    let b_pairs = ((smooth_c * (curve.order as f64).sqrt()).ceil() as usize).max(4);
    let mut base_pts = Vec::with_capacity(b_pairs);
    let mut x = 1u64;
    while base_pts.len() < b_pairs && x < curve.p {
        let x2 = mod_mul(x, x, curve.p);
        let rhs = mod_add(
            mod_add(mod_mul(x2, x, curve.p), mod_mul(curve.a, x, curve.p), curve.p),
            curve.b,
            curve.p,
        );
        if let Some(y) = mod_sqrt(rhs, curve.p) {
            base_pts.push(Point::affine(x, y));
        }
        x += 1;
    }
    let words = (curve.p as usize).div_ceil(64);
    let mut bits = vec![0u64; words];
    let set_bit = |bits: &mut [u64], xv: u64| {
        let idx = xv as usize;
        bits[idx >> 6] |= 1u64 << (idx & 63);
    };
    for (i, &pi) in base_pts.iter().enumerate() {
        let neg_pi = curve.neg(pi);
        for &pj in &base_pts[i..] {
            let s1 = curve.add(pi, pj);
            if !s1.inf {
                set_bit(&mut bits, s1.x);
            }
            let s2 = curve.add(neg_pi, pj);
            if !s2.inf {
                set_bit(&mut bits, s2.x);
            }
        }
    }
    (bits, base_pts.len())
}

#[inline]
pub fn bitset_contains(bits: &[u64], x: u64) -> bool {
    let idx = x as usize;
    ((bits[idx >> 6] >> (idx & 63)) & 1) == 1
}

/// Sample `count` strictly distinct integers uniformly from `[lo, hi_inclusive]` without replacement.
pub fn sample_distinct_u64(
    lo: u64,
    hi_inclusive: u64,
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<u64> {
    let span = (hi_inclusive - lo + 1) as usize;
    assert!(count <= span, "cannot sample more distinct elements than span");
    if count * 2 >= span {
        let mut all: Vec<u64> = (lo..=hi_inclusive).collect();
        for i in 0..count {
            let j = rng.gen_range_u64(i as u64, (span - 1) as u64) as usize;
            all.swap(i, j);
        }
        all.truncate(count);
        all
    } else {
        let mut seen = HashSet::with_capacity(count * 2);
        let mut out = Vec::with_capacity(count);
        while out.len() < count {
            let v = rng.gen_range_u64(lo, hi_inclusive);
            if seen.insert(v) {
                out.push(v);
            }
        }
        out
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
    assert!(n == ys.len() && n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let pred = intercept + slope * xs[i];
        let err = ys[i] - pred;
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = (sse / ((n - 2) as f64) / sxx).sqrt();
    let t_crit = 1.96;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
    }
}

/// Two-sample Kolmogorov-Smirnov distance D_KS on normalized values in [0, 1].
pub fn two_sample_ks(a: &[f64], b: &[f64]) -> f64 {
    let mut sa = a.to_vec();
    let mut sb = b.to_vec();
    sa.sort_by(|x, y| x.total_cmp(y));
    sb.sort_by(|x, y| x.total_cmp(y));
    let na = sa.len() as f64;
    let nb = sb.len() as f64;
    let (mut i, mut j) = (0usize, 0usize);
    let mut max_d = 0.0f64;
    while i < sa.len() && j < sb.len() {
        let v = sa[i].min(sb[j]);
        while i < sa.len() && sa[i] <= v {
            i += 1;
        }
        while j < sb.len() && sb[j] <= v {
            j += 1;
        }
        let d = ((i as f64) / na - (j as f64) / nb).abs();
        if d > max_d {
            max_d = d;
        }
    }
    max_d
}

/// Inverse standard normal CDF approximation (Acklam) for converting p-values to |Z|.
pub fn normal_z_from_two_sided_p(p_val: f64) -> f64 {
    let p = (p_val * 0.5).clamp(1e-300, 0.5);
    let t = (-2.0 * p.ln()).sqrt();
    // Rational approximation (Abramowitz & Stegun 26.2.23)
    let c0 = 2.515_517;
    let c1 = 0.802_853;
    let c2 = 0.010_328;
    let d1 = 1.432_788;
    let d2 = 0.189_269;
    let d3 = 0.001_308;
    (t - (c0 + c1 * t + c2 * t * t) / (1.0 + d1 * t + d2 * t * t + d3 * t * t * t)).max(0.0)
}

/// Asymptotic Kolmogorov survival probability P(D_KS >= d).
pub fn ks_p_value(d: f64, n1: usize, n2: usize) -> f64 {
    let en = ((n1 as f64 * n2 as f64) / (n1 as f64 + n2 as f64)).sqrt();
    let lam = (en + 0.12 + 0.11 / en) * d;
    if lam <= 0.0 {
        return 1.0;
    }
    let mut sum = 0.0;
    for k in 1..=100 {
        let kf = k as f64;
        let term = (-2.0 * kf * kf * lam * lam).exp();
        if k % 2 == 1 {
            sum += term;
        } else {
            sum -= term;
        }
        if term < 1e-15 {
            break;
        }
    }
    (2.0 * sum).clamp(1e-300, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_prime_order_curve_and_comb_parity() {
        let mut rng = SplitMix64::new(12345);
        let curve = generate_prime_order_curve(16, 1 << 16, &mut rng);
        assert!(is_prime_u64(curve.p));
        assert!(is_prime_u64(curve.order));
        assert!(curve.is_on_curve(curve.gen));
        assert!(curve.mul(curve.gen, curve.order).inf);
        let (comb, _) = FixedComb4::build(&curve, curve.gen, 64 - curve.order.leading_zeros());
        for s in [1u64, 7, 123, 9999, curve.order - 1] {
            let expected = curve.mul(curve.gen, s);
            let (got, _) = comb.mul(&curve, s);
            assert_eq!(got, expected);
        }
    }

    #[test]
    fn test_cheon_rm1_and_rho_parity() {
        let mut rng = SplitMix64::new(67890);
        let (curve, d) = generate_cheon_curve(18, &mut rng);
        let zeta = primitive_root_mod_prime(curve.order);
        let k = rng.gen_range_u64(1, curve.order - 1);
        let q = curve.mul(curve.gen, k);
        let q_d = curve.mul(curve.gen, mod_pow(k, d, curve.order));
        let res = solve_cheon_rm1(&curve, q, q_d, d, zeta);
        assert!(res.verified);
        assert_eq!(res.k_rec, k);
        let rho = solve_pollard_rho_w16(&curve, q, 999);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, k);
    }

    #[test]
    fn test_all_four_interval_solvers_exact() {
        let mut rng = SplitMix64::new(424242);
        let curve = generate_prime_order_curve(20, 1 << 20, &mut rng);
        let w = 1u64 << 12;
        let sq = (w as f64).sqrt();
        let jt2 = build_jump_table(&curve, 0.50 * sq, 64, false, &mut rng);
        let jt4 = build_jump_table(&curve, 0.54 * sq, 64, true, &mut rng);
        let jtg = build_gpr_jump_table(&curve, w, 2, 256, &mut rng);
        for t in 0..4u64 {
            let k = rng.gen_range_u64(0, w);
            let q = curve.mul(curve.gen, k);
            let r1 = solve_bsgs_centered_negation(&curve, q, w);
            let r2 = solve_pollard_2kangaroo(&curve, q, w, 1, &jt2);
            let r3 = solve_four_kangaroo(&curve, q, w, 1, &jt4);
            let r4 = solve_gpr_equivalence_kangaroo(&curve, q, w, 2, &jtg, 700 + t);
            assert!(r1.verified && r1.k_rec == k);
            assert!(r2.verified && r2.k_rec == k);
            assert!(r3.verified && r3.k_rec == k);
            assert!(r4.verified && r4.k_rec == k);
        }
    }

    #[test]
    fn test_m2_smooth_bitset_exact() {
        let mut rng = SplitMix64::new(314159);
        let curve = generate_prime_order_curve(16, 1 << 16, &mut rng);
        let (bits, n_pts) = build_m2_smooth_bitset(&curve, 0.25);
        assert!(n_pts >= 60);
        let mut hits = 0usize;
        for k in 1..=256u64 {
            let pt = curve.mul(curve.gen, k);
            if !pt.inf && bitset_contains(&bits, pt.x) {
                hits += 1;
            }
        }
        assert!(hits > 5 && hits < 100);
    }
}
