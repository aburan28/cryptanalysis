#![forbid(unsafe_code)]

use std::collections::{BTreeSet, HashMap};

/// Centralized F_p operation counter charged identically across all arms.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FpOps {
    pub mul: u64,
    pub sqr: u64,
    pub add_sub: u64,
    pub inv: u64,
}

impl FpOps {
    pub fn raw_muls(&self) -> u64 {
        self.mul + self.sqr
    }

    pub fn total_fp_ops(&self) -> u64 {
        self.mul + self.sqr + self.add_sub + self.inv
    }

    pub fn charged_eq_muls(&self, inv_weight: u64) -> u64 {
        self.mul + self.sqr + inv_weight * self.inv
    }

    pub fn merge(&mut self, other: &FpOps) {
        self.mul += other.mul;
        self.sqr += other.sqr;
        self.add_sub += other.add_sub;
        self.inv += other.inv;
    }

    pub fn to_json(&self, inv_weight: u64) -> String {
        format!(
            "{{\"mul\":{},\"sqr\":{},\"add_sub\":{},\"inv\":{},\"raw_muls\":{},\"total_fp_ops\":{},\"charged_eq_muls_w1\":{},\"charged_eq_muls_w{}\":{}}}",
            self.mul,
            self.sqr,
            self.add_sub,
            self.inv,
            self.raw_muls(),
            self.total_fp_ops(),
            self.charged_eq_muls(1),
            inv_weight,
            self.charged_eq_muls(inv_weight),
        )
    }
}

/// Deterministic PRNG (SplitMix64) for reproducible factor bases, targets, and rho walks.
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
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

    pub fn gen_range(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }
}

// --- Uncharged helper field ops (for setup / ground-truth verification) ---

pub fn fp_add_raw(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

pub fn fp_sub_raw(a: u64, b: u64, p: u64) -> u64 {
    let am = a % p;
    let bm = b % p;
    if am >= bm { am - bm } else { p - (bm - am) }
}

pub fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul_raw(acc, base, p);
        }
        base = fp_mul_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_inv_raw(a: u64, p: u64) -> u64 {
    let a = a % p;
    assert!(a != 0, "division by zero mod {}", p);
    fp_pow_raw(a, p - 2, p)
}

pub fn tonelli_raw(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow_raw(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow_raw(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow_raw(z, q, p);
    let mut t = fp_pow_raw(n, q, p);
    let mut r = fp_pow_raw(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul_raw(t, t, p);
        while tt != 1 {
            tt = fp_mul_raw(tt, tt, p);
            i += 1;
        }
        let b = fp_pow_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul_raw(b, b, p);
        t = fp_mul_raw(t, c, p);
        r = fp_mul_raw(r, b, p);
    }
    Some(r)
}

// --- Charged field ops ---

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.add_sub += 1;
    fp_add_raw(a, b, p)
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.add_sub += 1;
    fp_sub_raw(a, b, p)
}

#[inline]
pub fn fp_neg(a: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.add_sub += 1;
    let a = a % p;
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.mul += 1;
    fp_mul_raw(a, b, p)
}

#[inline]
pub fn fp_sqr(a: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.sqr += 1;
    fp_mul_raw(a, a, p)
}

#[inline]
pub fn fp_inv(a: u64, p: u64, ops: &mut FpOps) -> u64 {
    let a = a % p;
    assert!(a != 0, "division by zero mod {}", p);
    ops.inv += 1;
    fp_inv_raw(a, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64, ops: &mut FpOps) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(base, p, ops);
        }
    }
    acc
}

pub fn tonelli_charged(n: u64, p: u64, ops: &mut FpOps) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow(n, (p - 1) / 2, p, ops) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p, ops));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p, ops);
    let mut t = fp_pow(n, q, p, ops);
    let mut r = fp_pow(n, q.div_ceil(2), p, ops);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_sqr(t, p, ops);
        while tt != 1 {
            tt = fp_sqr(tt, p, ops);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p, ops);
        m = i;
        c = fp_sqr(b, p, ops);
        t = fp_mul(t, c, p, ops);
        r = fp_mul(r, b, p, ops);
    }
    Some(r)
}

// --- Short Weierstrass curve E: y^2 = x^3 + a*x + b over F_p ---

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = fp_mul_raw(y, y, self.p);
                let rhs = fp_add_raw(
                    fp_add_raw(fp_mul_raw(fp_mul_raw(x, x, self.p), x, self.p), fp_mul_raw(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add_raw(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = FpOps::default();
        self.add_charged(p1, p2, &mut dummy)
    }

    pub fn add_charged(&self, p1: Point, p2: Point, ops: &mut FpOps) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if fp_add_raw(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let x1_sq = fp_sqr(x1, p, ops);
                    let three_x1_sq = fp_add(fp_add(x1_sq, x1_sq, p, ops), x1_sq, p, ops);
                    let num = fp_add(three_x1_sq, self.a, p, ops);
                    let den = fp_add(y1, y1, p, ops);
                    let inv_den = fp_inv(den, p, ops);
                    let lam = fp_mul(num, inv_den, p, ops);
                    let x3 = fp_sub(fp_sub(fp_sqr(lam, p, ops), x1, p, ops), x2, p, ops);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p, ops), p, ops), y1, p, ops);
                    Point::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p, ops);
                    let den = fp_sub(x2, x1, p, ops);
                    let inv_den = fp_inv(den, p, ops);
                    let lam = fp_mul(num, inv_den, p, ops);
                    let x3 = fp_sub(fp_sub(fp_sqr(lam, p, ops), x1, p, ops), x2, p, ops);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p, ops), p, ops), y1, p, ops);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_raw(&self, mut k: u64, pt: Point) -> Point {
        let mut r = Point::Inf;
        let mut q = pt;
        while k > 0 {
            if k & 1 == 1 {
                r = self.add_raw(r, q);
            }
            q = self.add_raw(q, q);
            k >>= 1;
        }
        r
    }

    pub fn lift_x_raw(&self, x: u64) -> Option<Point> {
        let x = x % self.p;
        let rhs = fp_add_raw(
            fp_add_raw(
                fp_mul_raw(fp_mul_raw(x, x, self.p), x, self.p),
                fp_mul_raw(self.a, x, self.p),
                self.p,
            ),
            self.b,
            self.p,
        );
        tonelli_raw(rhs, self.p).map(|y| {
            let y_can = y.min(self.p - y);
            Point::Aff(x, y_can)
        })
    }

    pub fn lift_x_charged(&self, x: u64, ops: &mut FpOps) -> Option<Point> {
        let p = self.p;
        let x = x % p;
        let x2 = fp_sqr(x, p, ops);
        let x3 = fp_mul(x2, x, p, ops);
        let ax = fp_mul(self.a, x, p, ops);
        let rhs = fp_add(fp_add(x3, ax, p, ops), self.b, p, ops);
        tonelli_charged(rhs, p, ops).map(|y| {
            let y_can = y.min(p - y);
            Point::Aff(x, y_can)
        })
    }
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

pub fn count_curve_points(a: u64, b: u64, p: u64) -> u64 {
    let mut count = 1u64; // point at infinity
    for x in 0..p {
        let rhs = fp_add_raw(
            fp_add_raw(fp_mul_raw(fp_mul_raw(x, x, p), x, p), fp_mul_raw(a, x, p), p),
            b,
            p,
        );
        if rhs == 0 {
            count += 1;
        } else if fp_pow_raw(rhs, (p - 1) / 2, p) == 1 {
            count += 2;
        }
    }
    count
}

fn non_singular(a: u64, b: u64, p: u64) -> bool {
    let a3 = fp_mul_raw(fp_mul_raw(a, a, p), a, p);
    let b2 = fp_mul_raw(b, b, p);
    let disc = fp_add_raw(fp_mul_raw(4, a3, p), fp_mul_raw(27, b2, p), p);
    disc != 0
}

pub fn find_prime_order_curve(p: u64) -> (Curve, Point) {
    for a in 1..20u64 {
        for b in 1..200u64 {
            if !non_singular(a, b, p) {
                continue;
            }
            let n = count_curve_points(a, b, p);
            if is_prime_u64(n) {
                let c = Curve { p, a, b, n };
                for x in 1..p {
                    if let Some(pt) = c.lift_x_raw(x) {
                        if pt != Point::Inf && c.mul_raw(n, pt) == Point::Inf {
                            return (c, pt);
                        }
                    }
                }
            }
        }
    }
    panic!("no prime-order curve found for p={}", p);
}

/// Finds a curve with 8 | #E(F_p) and exact cyclic torsion points (T8, T4, T2).
pub fn find_cofactor8_curve(p: u64) -> (Curve, Point, Point, Point) {
    for a in 1..20u64 {
        for b in 1..200u64 {
            if !non_singular(a, b, p) {
                continue;
            }
            let n = count_curve_points(a, b, p);
            if !n.is_multiple_of(8) {
                continue;
            }
            let c = Curve { p, a, b, n };
            let mut odd = n;
            while odd.is_multiple_of(2) {
                odd /= 2;
            }
            for x in 1..p {
                if let Some(pt) = c.lift_x_raw(x) {
                    let q = c.mul_raw(odd, pt);
                    if q == Point::Inf {
                        continue;
                    }
                    let mut ord = 1u64;
                    let mut t = q;
                    while t != Point::Inf {
                        t = c.add_raw(t, t);
                        ord *= 2;
                    }
                    if ord == 8 {
                        let t4 = c.mul_raw(2, q);
                        let t2 = c.mul_raw(4, q);
                        assert!(t4 != Point::Inf && t2 != Point::Inf);
                        assert!(c.mul_raw(8, q) == Point::Inf);
                        assert!(c.mul_raw(4, t4) == Point::Inf);
                        assert!(c.mul_raw(2, t2) == Point::Inf);
                        return (c, q, t4, t2);
                    }
                }
            }
        }
    }
    panic!("no cofactor-8 curve found for p={}", p);
}

/// Deterministically sample `k` points with distinct x-coordinates (and y != 0).
pub fn sample_factor_base(curve: &Curve, k: usize, seed: u64) -> Vec<Point> {
    let mut rng = Rng::new(seed);
    let mut seen_x = BTreeSet::new();
    let mut base = Vec::with_capacity(k);
    let mut guard = 0usize;
    while base.len() < k {
        guard += 1;
        assert!(guard < 1_000_000, "failed to sample factor base");
        let x = rng.gen_range(curve.p - 1) + 1;
        if seen_x.contains(&x) {
            continue;
        }
        if let Some(pt @ Point::Aff(_, y)) = curve.lift_x_raw(x) {
            if y != 0 {
                seen_x.insert(x);
                base.push(pt);
            }
        }
    }
    base
}

// --- S_3, S_4 (exact rank-6 CP), and S_5 (exact rank-15/13/6 CP) ---

/// Coefficients (c0, c1, c2) of S_3(x1, x2, u) = c0 + c1*u + c2*u^2.
pub fn s3_coeffs_charged(x1: u64, x2: u64, a: u64, b: u64, p: u64, ops: &mut FpOps) -> [u64; 3] {
    let diff = fp_sub(x1, x2, p, ops);
    let c2 = fp_sqr(diff, p, ops);
    let e1 = fp_add(x1, x2, p, ops);
    let e2 = fp_mul(x1, x2, p, ops);
    let e2_plus_a = fp_add(e2, a, p, ops);
    let two_b = fp_add(b, b, p, ops);
    let t1 = fp_add(fp_mul(e1, e2_plus_a, p, ops), two_b, p, ops);
    let c1 = fp_neg(fp_add(t1, t1, p, ops), p, ops);
    let e2_minus_a = fp_sub(e2, a, p, ops);
    let four_b = fp_add(two_b, two_b, p, ops);
    let c0 = fp_sub(fp_sqr(e2_minus_a, p, ops), fp_mul(four_b, e1, p, ops), p, ops);
    [c0, c1, c2]
}

pub fn s3_coeffs_raw(x1: u64, x2: u64, a: u64, b: u64, p: u64) -> [u64; 3] {
    let mut dummy = FpOps::default();
    s3_coeffs_charged(x1, x2, a, b, p, &mut dummy)
}

/// Exact rank-6 Bezout resultant CP factor u(x1, x2) in F_p^6.
/// S_4(x1,x2,x3,x4) = sum_{t=0}^5 u[t] * v[t].
pub fn s4_cp_u(c: &[u64; 3], p: u64, ops: &mut FpOps) -> [u64; 6] {
    let [a0, a1, a2] = *c;
    let a2_2 = fp_sqr(a2, p, ops);
    let a0_2 = fp_sqr(a0, p, ops);
    let a0_a2 = fp_mul(a0, a2, p, ops);
    let a1_2 = fp_sqr(a1, p, ops);
    let a1_a2 = fp_mul(a1, a2, p, ops);
    let a0_a1 = fp_mul(a0, a1, p, ops);
    [a2_2, a0_2, a0_a2, a1_2, a1_a2, a0_a1]
}

/// Exact rank-6 Bezout resultant CP factor v(x3, x4) in F_p^6.
pub fn s4_cp_v(d: &[u64; 3], p: u64, ops: &mut FpOps) -> [u64; 6] {
    let [b0, b1, b2] = *d;
    let b0_2 = fp_sqr(b0, p, ops);
    let b2_2 = fp_sqr(b2, p, ops);
    let b0_b2 = fp_mul(b0, b2, p, ops);
    let b1_2 = fp_sqr(b1, p, ops);
    let two_b0_b2 = fp_add(b0_b2, b0_b2, p, ops);
    let v2 = fp_sub(b1_2, two_b0_b2, p, ops);
    let neg_b0_b1 = fp_neg(fp_mul(b0, b1, p, ops), p, ops);
    let neg_b1_b2 = fp_neg(fp_mul(b1, b2, p, ops), p, ops);
    [b0_2, b2_2, v2, b0_b2, neg_b0_b1, neg_b1_b2]
}

#[inline]
pub fn dot_charged(u: &[u64], v: &[u64], p: u64, ops: &mut FpOps) -> u64 {
    let mut acc = 0u64;
    for (i, (&ui, &vi)) in u.iter().zip(v.iter()).enumerate() {
        let prod = fp_mul(ui, vi, p, ops);
        if i == 0 {
            acc = prod;
        } else {
            acc = fp_add(acc, prod, p, ops);
        }
    }
    acc
}

/// Exact 15-element degree-4 symmetric monomial basis phi(a0, a1, a2).
pub const MONOMIAL_EXP4: [(u32, u32, u32); 15] = [
    (4, 0, 0),
    (3, 1, 0),
    (3, 0, 1),
    (2, 2, 0),
    (2, 1, 1),
    (2, 0, 2),
    (1, 3, 0),
    (1, 2, 1),
    (1, 1, 2),
    (1, 0, 3),
    (0, 4, 0),
    (0, 3, 1),
    (0, 2, 2),
    (0, 1, 3),
    (0, 0, 4),
];

pub fn phi4_charged(c: &[u64; 3], p: u64, ops: &mut FpOps) -> [u64; 15] {
    let [a0, a1, a2] = *c;
    // Build degree-2 products (6 ops) then degree-4 products
    let a00 = fp_sqr(a0, p, ops);
    let a01 = fp_mul(a0, a1, p, ops);
    let a02 = fp_mul(a0, a2, p, ops);
    let a11 = fp_sqr(a1, p, ops);
    let a12 = fp_mul(a1, a2, p, ops);
    let a22 = fp_sqr(a2, p, ops);
    [
        fp_sqr(a00, p, ops),        // (4,0,0)
        fp_mul(a00, a01, p, ops),   // (3,1,0)
        fp_mul(a00, a02, p, ops),   // (3,0,1)
        fp_mul(a00, a11, p, ops),   // (2,2,0)
        fp_mul(a00, a12, p, ops),   // (2,1,1)
        fp_mul(a00, a22, p, ops),   // (2,0,2)
        fp_mul(a01, a11, p, ops),   // (1,3,0)
        fp_mul(a01, a12, p, ops),   // (1,2,1)
        fp_mul(a01, a22, p, ops),   // (1,1,2)
        fp_mul(a02, a22, p, ops),   // (1,0,3)
        fp_sqr(a11, p, ops),        // (0,4,0)
        fp_mul(a11, a12, p, ops),   // (0,3,1)
        fp_mul(a11, a22, p, ops),   // (0,2,2)
        fp_mul(a12, a22, p, ops),   // (0,1,3)
        fp_sqr(a22, p, ops),        // (0,0,4)
    ]
}

fn res22_charged(a: &[u64; 3], b: &[u64; 3], p: u64, ops: &mut FpOps) -> u64 {
    let t1 = fp_sub(fp_mul(a[2], b[0], p, ops), fp_mul(a[0], b[2], p, ops), p, ops);
    let t2 = fp_sub(fp_mul(a[2], b[1], p, ops), fp_mul(a[1], b[2], p, ops), p, ops);
    let t3 = fp_sub(fp_mul(a[1], b[0], p, ops), fp_mul(a[0], b[1], p, ops), p, ops);
    fp_sub(fp_sqr(t1, p, ops), fp_mul(t2, t3, p, ops), p, ops)
}

fn poly_mul_charged(a: &[u64], b: &[u64], p: u64, ops: &mut FpOps) -> Vec<u64> {
    let mut res = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            let prod = fp_mul(ai, bj, p, ops);
            res[i + j] = fp_add(res[i + j], prod, p, ops);
        }
    }
    res
}

fn det_mod_p_charged(mat: &mut [Vec<u64>], p: u64, ops: &mut FpOps) -> u64 {
    let n = mat.len();
    let mut det = 1u64;
    for i in 0..n {
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().skip(i) {
            if row[i] != 0 {
                piv = Some(r);
                break;
            }
        }
        let piv = match piv {
            Some(r) => r,
            None => return 0,
        };
        if piv != i {
            mat.swap(i, piv);
            det = fp_neg(det, p, ops);
        }
        let diag = mat[i][i];
        det = fp_mul(det, diag, p, ops);
        let inv_diag = fp_inv(diag, p, ops);
        let pivot_row = mat[i].clone();
        for row in mat.iter_mut().skip(i + 1) {
            if row[i] != 0 {
                let factor = fp_mul(row[i], inv_diag, p, ops);
                for (j, &pj) in pivot_row.iter().enumerate().skip(i) {
                    let sub = fp_mul(factor, pj, p, ops);
                    row[j] = fp_sub(row[j], sub, p, ops);
                }
            }
        }
    }
    det
}

/// Exact S_5(x1, x2, x3, x4; x_r) = Res_v(S_3(x3, x4, v), S_4(x1, x2, v, x_r)).
pub fn s5_via_sylvester_charged(
    x1: u64,
    x2: u64,
    x3: u64,
    x4: u64,
    x_r: u64,
    curve: &Curve,
    ops: &mut FpOps,
) -> u64 {
    let p = curve.p;
    let a12 = s3_coeffs_charged(x1, x2, curve.a, curve.b, p, ops);
    let ys: [u64; 5] = [0, 1, 2, 3, 4].map(|v| {
        let cvr = s3_coeffs_charged(v, x_r, curve.a, curve.b, p, ops);
        res22_charged(&a12, &cvr, p, ops)
    });
    // Lagrange interpolation on v in {0, 1, 2, 3, 4}
    let mut q = [0u64; 5];
    for (i, &yi) in ys.iter().enumerate() {
        let mut num = vec![1u64];
        let mut den = 1u64;
        for j in 0..5 {
            if i == j {
                continue;
            }
            let neg_j = if j == 0 { 0 } else { p - (j as u64) };
            num = poly_mul_charged(&num, &[neg_j, 1], p, ops);
            den = fp_mul(den, fp_sub(i as u64, j as u64, p, ops), p, ops);
        }
        let scale = fp_mul(yi, fp_inv(den, p, ops), p, ops);
        for k in 0..5 {
            let term = fp_mul(scale, num[k], p, ops);
            q[k] = fp_add(q[k], term, p, ops);
        }
    }
    let c34 = s3_coeffs_charged(x3, x4, curve.a, curve.b, p, ops);
    let mut syl = vec![vec![0u64; 6]; 6];
    for i in 0..2 {
        for j in 0..5 {
            syl[i][i + j] = q[4 - j];
        }
    }
    for i in 0..4 {
        syl[2 + i][i] = c34[2];
        syl[2 + i][i + 1] = c34[1];
        syl[2 + i][i + 2] = c34[0];
    }
    det_mod_p_charged(&mut syl, p, ops)
}

/// Exact Gaussian elimination rank over F_p.
pub fn rank_mod_p(matrix: &[Vec<u64>], p: u64) -> usize {
    if matrix.is_empty() {
        return 0;
    }
    let mut rows: Vec<Vec<u64>> = matrix.to_vec();
    let n = rows.len();
    let m = rows[0].len();
    let mut rank = 0usize;
    for col in 0..m {
        let mut piv = None;
        for (r, row) in rows.iter().enumerate().skip(rank) {
            if row[col] % p != 0 {
                piv = Some(r);
                break;
            }
        }
        let piv = match piv {
            Some(r) => r,
            None => continue,
        };
        rows.swap(rank, piv);
        let inv = fp_inv_raw(rows[rank][col], p);
        for val in rows[rank].iter_mut().take(m) {
            *val = fp_mul_raw(*val, inv, p);
        }
        let pivot_row = rows[rank].clone();
        for (r, row) in rows.iter_mut().enumerate().take(n) {
            if r != rank && row[col] != 0 {
                let f = row[col];
                for (c, &pv) in pivot_row.iter().enumerate().take(m) {
                    let sub = fp_mul_raw(f, pv, p);
                    row[c] = fp_sub_raw(row[c], sub, p);
                }
            }
        }
        rank += 1;
        if rank == n {
            break;
        }
    }
    rank
}

/// Invert a square matrix over F_p (charging every op).
fn invert_matrix_charged(mat: &[Vec<u64>], p: u64, ops: &mut FpOps) -> Option<Vec<Vec<u64>>> {
    let n = mat.len();
    let mut aug: Vec<Vec<u64>> = (0..n)
        .map(|i| {
            let mut row = mat[i].clone();
            row.extend((0..n).map(|j| if i == j { 1 } else { 0 }));
            row
        })
        .collect();
    for col in 0..n {
        let mut piv = None;
        for (r, row) in aug.iter().enumerate().skip(col) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let piv = piv?;
        if piv != col {
            aug.swap(col, piv);
        }
        let inv = fp_inv(aug[col][col], p, ops);
        for val in aug[col].iter_mut().skip(col) {
            *val = fp_mul(*val, inv, p, ops);
        }
        let pivot_row = aug[col].clone();
        for (r, row) in aug.iter_mut().enumerate() {
            if r != col && row[col] != 0 {
                let f = row[col];
                for (c, &pv) in pivot_row.iter().enumerate().skip(col) {
                    let sub = fp_mul(f, pv, p, ops);
                    row[c] = fp_sub(row[c], sub, p, ops);
                }
            }
        }
    }
    Some(aug.into_iter().map(|r| r[n..].to_vec()).collect())
}

fn mat_mul_charged(a: &[Vec<u64>], b: &[Vec<u64>], p: u64, ops: &mut FpOps) -> Vec<Vec<u64>> {
    let m = a.len();
    let k = a[0].len();
    let n = b[0].len();
    let mut out = vec![vec![0u64; n]; m];
    for i in 0..m {
        for t in 0..k {
            let ait = a[i][t];
            if ait == 0 {
                continue;
            }
            for j in 0..n {
                let btj = b[t][j];
                if btj == 0 {
                    continue;
                }
                let prod = fp_mul(ait, btj, p, ops);
                out[i][j] = fp_add(out[i][j], prod, p, ops);
            }
        }
    }
    out
}

fn transpose(a: &[Vec<u64>]) -> Vec<Vec<u64>> {
    let m = a.len();
    let n = a[0].len();
    (0..n).map(|j| (0..m).map(|i| a[i][j]).collect()).collect()
}

/// Exact rank-r CP decomposition C = L * U of an n x n matrix over F_p.
/// Returns (rank, L (n x r), U (r x n)).
pub fn exact_rank_r_factor_charged(
    c: &[Vec<u64>],
    p: u64,
    ops: &mut FpOps,
) -> (usize, Vec<Vec<u64>>, Vec<Vec<u64>>) {
    let n = c.len();
    let mut rem: Vec<Vec<u64>> = c.to_vec();
    let mut l_cols: Vec<Vec<u64>> = Vec::new();
    let mut u_rows: Vec<Vec<u64>> = Vec::new();

    for _step in 0..n {
        // Find any non-zero pivot in rem
        let mut found = None;
        'outer: for (r, row) in rem.iter().enumerate() {
            for (col, &val) in row.iter().enumerate() {
                if val != 0 {
                    found = Some((r, col, val));
                    break 'outer;
                }
            }
        }
        let (pr, pc, pval) = match found {
            Some(x) => x,
            None => break,
        };
        let inv_p = fp_inv(pval, p, ops);
        let l_col: Vec<u64> = (0..n).map(|r| fp_mul(rem[r][pc], inv_p, p, ops)).collect();
        let u_row: Vec<u64> = rem[pr].clone();
        // Rank-1 update: rem -= l_col * u_row^T
        for r in 0..n {
            if l_col[r] == 0 {
                continue;
            }
            let lr = l_col[r];
            for col in 0..n {
                if u_row[col] == 0 {
                    continue;
                }
                let sub = fp_mul(lr, u_row[col], p, ops);
                rem[r][col] = fp_sub(rem[r][col], sub, p, ops);
            }
        }
        l_cols.push(l_col);
        u_rows.push(u_row);
    }
    let rank = l_cols.len();
    let l_mat: Vec<Vec<u64>> = (0..n)
        .map(|i| (0..rank).map(|t| l_cols[t][i]).collect())
        .collect();
    (rank, l_mat, u_rows)
}

/// Exact 15x15 bilinear form matrix C(x_r) such that S_5(x1,x2,x3,x4; x_r) = phi(a)^T C(x_r) phi(b).
pub fn build_s5_cp_factor(
    curve: &Curve,
    x_r: u64,
    ops: &mut FpOps,
) -> (usize, Vec<Vec<u64>>, Vec<Vec<u64>>) {
    let p = curve.p;
    // Select 15 pairs whose phi4 vectors form an invertible 15x15 matrix over F_p.
    let mut selected_pairs: Vec<(u64, u64)> = Vec::with_capacity(15);
    let mut phi_rows: Vec<Vec<u64>> = Vec::with_capacity(15);
    let mut x1 = 1u64;
    while selected_pairs.len() < 15 && x1 < p {
        for x2 in (x1 + 1)..p {
            let c = s3_coeffs_raw(x1, x2, curve.a, curve.b, p);
            let mut dummy = FpOps::default();
            let phi = phi4_charged(&c, p, &mut dummy).to_vec();
            let mut test = phi_rows.clone();
            test.push(phi.clone());
            if rank_mod_p(&test, p) == phi_rows.len() + 1 {
                selected_pairs.push((x1, x2));
                phi_rows.push(phi);
                if selected_pairs.len() == 15 {
                    break;
                }
            }
        }
        x1 += 1;
    }
    assert_eq!(selected_pairs.len(), 15, "could not find 15 independent phi4 vectors mod {}", p);

    // Charge phi4 construction for the 15 basis pairs
    let mut phi_mat = Vec::with_capacity(15);
    for &(px, py) in &selected_pairs {
        let c = s3_coeffs_charged(px, py, curve.a, curve.b, p, ops);
        phi_mat.push(phi4_charged(&c, p, ops).to_vec());
    }
    let phi_inv = invert_matrix_charged(&phi_mat, p, ops).expect("basis matrix must be invertible");
    let phi_inv_t = transpose(&phi_inv);

    // Evaluate the 15x15 Gram matrix S[i][j] = S_5(pair_i, pair_j; x_r)
    let mut s_mat = vec![vec![0u64; 15]; 15];
    for i in 0..15 {
        for j in 0..15 {
            s_mat[i][j] = s5_via_sylvester_charged(
                selected_pairs[i].0,
                selected_pairs[i].1,
                selected_pairs[j].0,
                selected_pairs[j].1,
                x_r,
                curve,
                ops,
            );
        }
    }
    // C = Phi^{-1} * S * Phi^{-T}
    let tmp = mat_mul_charged(&phi_inv, &s_mat, p, ops);
    let c_mat = mat_mul_charged(&tmp, &phi_inv_t, p, ops);
    exact_rank_r_factor_charged(&c_mat, p, ops)
}

/// Canonical relation key: sorted pair-of-pairs ((i, j), (k, l)) with i < j, k < l, (i, j) <= (k, l),
/// plus canonical sign bits (bit0: s_i, bit1: s_j, bit2: s_k, bit3: s_l where 0 = +, 1 = -).
/// Normalized so the first non-zero-index sign is 0 (for R = O).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct RelationKey {
    pub i: usize,
    pub j: usize,
    pub k: usize,
    pub l: usize,
    pub signs: u8,
}

fn signed_pt(curve: &Curve, pt: Point, neg: bool) -> Point {
    if neg { curve.neg(pt) } else { pt }
}

/// Verify all sign combinations for an unordered 4-tuple (i, j, k, l) against target R,
/// returning all valid canonical RelationKeys.
fn verify_and_emit_relations(
    curve: &Curve,
    base: &[Point],
    target: Point,
    quad: (usize, usize, usize, usize),
    ops: &mut FpOps,
    out: &mut BTreeSet<RelationKey>,
) {
    let (i, j, k, l) = quad;
    let pi = base[i];
    let pj = base[j];
    let pk = base[k];
    let pl = base[l];
    for mask in 0u8..16u8 {
        let s0 = (mask & 1) != 0;
        let s1 = (mask & 2) != 0;
        let s2 = (mask & 4) != 0;
        let s3 = (mask & 8) != 0;
        // For R = O, enforce s0 == false to identify +-rel
        if target == Point::Inf && s0 {
            continue;
        }
        let sum1 = curve.add_charged(signed_pt(curve, pi, s0), signed_pt(curve, pj, s1), ops);
        let sum2 = curve.add_charged(signed_pt(curve, pk, s2), signed_pt(curve, pl, s3), ops);
        let total = curve.add_charged(sum1, sum2, ops);
        if total == target {
            out.insert(RelationKey { i, j, k, l, signs: mask });
        }
    }
}

/// Arm (a): Exact rank-6 CP evaluator for S_4 (R = O).
pub fn run_cp_rank6_s4(curve: &Curve, base: &[Point]) -> (BTreeSet<RelationKey>, FpOps, usize) {
    let mut ops = FpOps::default();
    let p = curve.p;
    let v = base.len();
    let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(v * (v - 1) / 2);
    let mut u_vecs: Vec<[u64; 6]> = Vec::new();
    let mut v_vecs: Vec<[u64; 6]> = Vec::new();

    // Precompute exact rank-6 CP factors for all m pairs
    for (i, &bi) in base.iter().enumerate() {
        let xi = match bi { Point::Aff(x, _) => x, _ => continue };
        for (j, &bj) in base.iter().enumerate().skip(i + 1) {
            let xj = match bj { Point::Aff(x, _) => x, _ => continue };
            let c = s3_coeffs_charged(xi, xj, curve.a, curve.b, p, &mut ops);
            u_vecs.push(s4_cp_u(&c, p, &mut ops));
            v_vecs.push(s4_cp_v(&c, p, &mut ops));
            pairs.push((i, j));
        }
    }

    let m = pairs.len();
    let mut relations = BTreeSet::new();
    let mut zero_hits = 0usize;
    for a_idx in 0..m {
        for b_idx in a_idx..m {
            let val = dot_charged(&u_vecs[a_idx], &v_vecs[b_idx], p, &mut ops);
            if val == 0 {
                zero_hits += 1;
                let (i, j) = pairs[a_idx];
                let (k, l) = pairs[b_idx];
                // Root extraction via quadratic S_3(x_i, x_j, u) = 0 and signed point lifting
                if let (Point::Aff(xi, _), Point::Aff(xj, _)) = (base[i], base[j]) {
                    let c = s3_coeffs_charged(xi, xj, curve.a, curve.b, p, &mut ops);
                    if c[2] != 0 {
                        let disc = fp_sub(
                            fp_sqr(c[1], p, &mut ops),
                            fp_mul(4, fp_mul(c[0], c[2], p, &mut ops), p, &mut ops),
                            p,
                            &mut ops,
                        );
                        if let Some(sqrt_d) = tonelli_charged(disc, p, &mut ops) {
                            let inv_2c2 = fp_inv(fp_add(c[2], c[2], p, &mut ops), p, &mut ops);
                            let neg_c1 = fp_neg(c[1], p, &mut ops);
                            let r1 = fp_mul(fp_add(neg_c1, sqrt_d, p, &mut ops), inv_2c2, p, &mut ops);
                            let r2 = fp_mul(fp_sub(neg_c1, sqrt_d, p, &mut ops), inv_2c2, p, &mut ops);
                            let _ = curve.lift_x_charged(r1, &mut ops);
                            let _ = curve.lift_x_charged(r2, &mut ops);
                        }
                    }
                }
                verify_and_emit_relations(curve, base, Point::Inf, (i, j, k, l), &mut ops, &mut relations);
            }
        }
    }
    (relations, ops, zero_hits)
}

/// Arm (b): Exact rank-r CP evaluator for S_5 (r=15 generic/ord2, r=6 ord4, r=13 ord8).
pub fn run_cp_s5(
    curve: &Curve,
    base: &[Point],
    target: Point,
) -> (BTreeSet<RelationKey>, FpOps, usize, usize) {
    let mut ops = FpOps::default();
    let p = curve.p;
    let x_r = match target {
        Point::Aff(x, _) => x,
        Point::Inf => panic!("target for S_5 must be affine"),
    };
    let (rank, l_mat, u_mat) = build_s5_cp_factor(curve, x_r, &mut ops);
    let l_t = transpose(&l_mat);

    let v = base.len();
    let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(v * (v - 1) / 2);
    let mut u_vecs: Vec<Vec<u64>> = Vec::new();
    let mut v_vecs: Vec<Vec<u64>> = Vec::new();

    for (i, &bi) in base.iter().enumerate() {
        let xi = match bi { Point::Aff(x, _) => x, _ => continue };
        for (j, &bj) in base.iter().enumerate().skip(i + 1) {
            let xj = match bj { Point::Aff(x, _) => x, _ => continue };
            let c = s3_coeffs_charged(xi, xj, curve.a, curve.b, p, &mut ops);
            let phi = phi4_charged(&c, p, &mut ops);
            // u_vec = L^T * phi (length rank), v_vec = U * phi (length rank)
            let mut uv = vec![0u64; rank];
            let mut vv = vec![0u64; rank];
            for t in 0..rank {
                uv[t] = dot_charged(&l_t[t], &phi, p, &mut ops);
                vv[t] = dot_charged(&u_mat[t], &phi, p, &mut ops);
            }
            u_vecs.push(uv);
            v_vecs.push(vv);
            pairs.push((i, j));
        }
    }

    let m = pairs.len();
    let mut relations = BTreeSet::new();
    let mut zero_hits = 0usize;
    for a_idx in 0..m {
        for b_idx in a_idx..m {
            let val = dot_charged(&u_vecs[a_idx], &v_vecs[b_idx], p, &mut ops);
            if val == 0 {
                zero_hits += 1;
                let (i, j) = pairs[a_idx];
                let (k, l) = pairs[b_idx];
                // Charge signed point lifting / root extraction check on every zero hit
                if let (Point::Aff(xi, _), Point::Aff(xj, _)) = (base[i], base[j]) {
                    let c = s3_coeffs_charged(xi, xj, curve.a, curve.b, p, &mut ops);
                    if c[2] != 0 {
                        let disc = fp_sub(
                            fp_sqr(c[1], p, &mut ops),
                            fp_mul(4, fp_mul(c[0], c[2], p, &mut ops), p, &mut ops),
                            p,
                            &mut ops,
                        );
                        if let Some(sqrt_d) = tonelli_charged(disc, p, &mut ops) {
                            let inv_2c2 = fp_inv(fp_add(c[2], c[2], p, &mut ops), p, &mut ops);
                            let neg_c1 = fp_neg(c[1], p, &mut ops);
                            let r1 = fp_mul(fp_add(neg_c1, sqrt_d, p, &mut ops), inv_2c2, p, &mut ops);
                            let _ = curve.lift_x_charged(r1, &mut ops);
                        }
                    }
                }
                verify_and_emit_relations(curve, base, target, (i, j, k, l), &mut ops, &mut relations);
            }
        }
    }
    (relations, ops, rank, zero_hits)
}

/// Arm (c): Direct E(F_p) pairwise secant/MITM hash-table join.
pub fn run_direct_secant_mitm(
    curve: &Curve,
    base: &[Point],
    target: Point,
) -> (BTreeSet<RelationKey>, FpOps) {
    let mut ops = FpOps::default();
    let v = base.len();
    // Build table mapping Point (canonical affine x or Inf) -> list of (pair_idx, i, j, s_i, s_j)
    type PairEntry = (usize, usize, usize, u8);
    let mut table: HashMap<(u64, u64), Vec<PairEntry>> = HashMap::new();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut pair_entries: Vec<(usize, usize, u8, Point)> = Vec::new();

    for i in 0..v {
        for j in (i + 1)..v {
            let pidx = pairs.len();
            pairs.push((i, j));
            let pi = base[i];
            let pj = base[j];
            for mask in 0u8..4u8 {
                let s0 = (mask & 1) != 0;
                let s1 = (mask & 2) != 0;
                let pt = curve.add_charged(signed_pt(curve, pi, s0), signed_pt(curve, pj, s1), &mut ops);
                let key = match pt {
                    Point::Inf => (u64::MAX, u64::MAX),
                    Point::Aff(x, y) => (x, y),
                };
                table.entry(key).or_default().push((pidx, i, j, mask));
                pair_entries.push((pidx, i * 10000 + j, mask, pt));
            }
        }
    }

    let mut relations = BTreeSet::new();
    for (pidx_a, packed_ij, mask_a, pt_a) in &pair_entries {
        let i = packed_ij / 10000;
        let j = packed_ij % 10000;
        let need = curve.add_charged(target, curve.neg(*pt_a), &mut ops);
        let key = match need {
            Point::Inf => (u64::MAX, u64::MAX),
            Point::Aff(x, y) => (x, y),
        };
        if let Some(matches) = table.get(&key) {
            for &(pidx_b, k, l, mask_b) in matches {
                if pidx_b < *pidx_a {
                    continue;
                }
                let full_mask = mask_a | (mask_b << 2);
                if target == Point::Inf && (full_mask & 1) != 0 {
                    continue;
                }
                relations.insert(RelationKey { i, j, k, l, signs: full_mask });
            }
        }
    }
    (relations, ops)
}

/// Arm (d): Cycle-free distinguished-point Pollard rho (16-branch r-adding walk).
pub fn run_cyclefree_pollard_rho(
    curve: &Curve,
    g: Point,
    q: Point,
    seed: u64,
    branches: usize,
) -> (Option<u64>, FpOps, u64, usize) {
    let mut ops = FpOps::default();
    let mut rng = Rng::new(seed);
    let n = curve.n;

    // Precompute r-adding walk steps c_j = a_j*G + b_j*Q
    let mut step_pts = Vec::with_capacity(branches);
    let mut step_a = Vec::with_capacity(branches);
    let mut step_b = Vec::with_capacity(branches);
    for _ in 0..branches {
        let aj = rng.gen_range(n - 1) + 1;
        let bj = rng.gen_range(n - 1) + 1;
        // Charge scalar mul ops honestly using double-and-add on curve
        let pa = mul_charged(curve, aj, g, &mut ops);
        let pb = mul_charged(curve, bj, q, &mut ops);
        let pc = curve.add_charged(pa, pb, &mut ops);
        step_a.push(aj);
        step_b.push(bj);
        step_pts.push(pc);
    }

    // DP mask scaled to ~sqrt(n)/16
    let dp_mask: u64 = if n < 2000 {
        3
    } else if n < 8000 {
        7
    } else if n < 32000 {
        15
    } else {
        31
    };

    // Map x -> (y, a, b)
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let mut total_steps = 0u64;
    let mut restarts = 0usize;

    let max_total_steps = (n as f64).sqrt() as u64 * 40 + 5000;
    while total_steps < max_total_steps {
        let mut a = rng.gen_range(n - 1) + 1;
        let mut b = rng.gen_range(n - 1) + 1;
        let mut cur = curve.add_charged(
            mul_charged(curve, a, g, &mut ops),
            mul_charged(curve, b, q, &mut ops),
            &mut ops,
        );
        let walk_cap = (n as f64).sqrt() as u64 * 6 + 200;
        for _ in 0..walk_cap {
            if let Point::Aff(x, y) = cur {
                if (x & dp_mask) == 0 {
                    if let Some(&(y0, a0, b0)) = dp_table.get(&x) {
                        // Try both y == y0 and y == -y0
                        let (da, db) = if y == y0 {
                            (fp_sub_raw(a, a0, n), fp_sub_raw(b0, b, n))
                        } else {
                            (fp_add_raw(a, a0, n), fp_neg_raw(fp_add_raw(b, b0, n), n))
                        };
                        if db != 0 {
                            let cand = fp_mul_raw(da, fp_inv_raw(db, n), n);
                            if curve.mul_raw(cand, g) == q {
                                return (Some(cand), ops, total_steps, dp_table.len());
                            }
                        }
                        break; // restart from new random point
                    } else {
                        dp_table.insert(x, (y, a, b));
                    }
                }
                let idx = (x as usize) % branches;
                cur = curve.add_charged(cur, step_pts[idx], &mut ops);
                a = fp_add_raw(a, step_a[idx], n);
                b = fp_add_raw(b, step_b[idx], n);
            } else {
                // Hit point at infinity: a*G + b*Q = O
                if b != 0 {
                    let cand = fp_mul_raw(fp_neg_raw(a, n), fp_inv_raw(b, n), n);
                    if curve.mul_raw(cand, g) == q {
                        return (Some(cand), ops, total_steps, dp_table.len());
                    }
                }
                break;
            }
            total_steps += 1;
        }
        restarts += 1;
        if restarts > 200 {
            break;
        }
    }
    (None, ops, total_steps, dp_table.len())
}

fn fp_neg_raw(a: u64, p: u64) -> u64 {
    let a = a % p;
    if a == 0 { 0 } else { p - a }
}

fn mul_charged(curve: &Curve, mut k: u64, pt: Point, ops: &mut FpOps) -> Point {
    let mut r = Point::Inf;
    let mut q = pt;
    while k > 0 {
        if k & 1 == 1 {
            r = curve.add_charged(r, q, ops);
        }
        k >>= 1;
        if k > 0 {
            q = curve.add_charged(q, q, ops);
        }
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_s4_cp_rank6_exact_parity() {
        let (curve, _g) = find_prime_order_curve(1009);
        let base = sample_factor_base(&curve, 12, 33009001);
        let (rel_cp, _ops_cp, _hits) = run_cp_rank6_s4(&curve, &base);
        let (rel_dir, _ops_dir) = run_direct_secant_mitm(&curve, &base, Point::Inf);
        assert_eq!(rel_cp, rel_dir, "S_4 CP rank-6 must have 100% parity with direct MITM");
    }

    #[test]
    fn test_s5_rank_drops_and_parity() {
        let (curve, t8, t4, t2) = find_cofactor8_curve(1009);
        let base = sample_factor_base(&curve, 8, 33009002);
        let mut ops_g = FpOps::default();
        let (rg, _, _) = build_s5_cp_factor(&curve, match base[0] { Point::Aff(x, _) => x, _ => unreachable!() }, &mut ops_g);
        let (r2, _, _) = build_s5_cp_factor(&curve, match t2 { Point::Aff(x, _) => x, _ => unreachable!() }, &mut ops_g);
        let (r4, _, _) = build_s5_cp_factor(&curve, match t4 { Point::Aff(x, _) => x, _ => unreachable!() }, &mut ops_g);
        let (r8, _, _) = build_s5_cp_factor(&curve, match t8 { Point::Aff(x, _) => x, _ => unreachable!() }, &mut ops_g);
        assert_eq!(rg, 15, "generic S_5 rank must be 15");
        assert_eq!(r2, 15, "order-2 S_5 rank must be 15");
        assert_eq!(r4, 6, "order-4 S_5 rank must be 6");
        assert_eq!(r8, 13, "order-8 S_5 rank must be 13");

        for &target in &[t4, t8] {
            let (rel_cp, _ops_cp, _rank, _hits) = run_cp_s5(&curve, &base, target);
            let (rel_dir, _ops_dir) = run_direct_secant_mitm(&curve, &base, target);
            assert_eq!(rel_cp, rel_dir, "S_5 CP must have 100% parity with direct MITM");
        }
    }

    #[test]
    fn test_cyclefree_pollard_rho_recovers_key() {
        let (curve, g) = find_prime_order_curve(1009);
        let x_secret = 421u64;
        let q = curve.mul_raw(x_secret, g);
        let (found, ops, _steps, _dp) = run_cyclefree_pollard_rho(&curve, g, q, 33009201, 16);
        assert_eq!(found, Some(x_secret));
        assert!(ops.charged_eq_muls(10) > 0);
    }
}
