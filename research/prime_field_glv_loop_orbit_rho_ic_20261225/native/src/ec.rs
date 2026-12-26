//! Short Weierstrass elliptic curves E(F_p): y^2 = x^3 + a*x + b
//! with affine & Jacobian coordinates, exact field-op accounting, BSGS, and curve generation.

use std::collections::HashMap;

use crate::fp::{
    add_mod, cornacchia_4p, inv_mod, is_prime, isqrt_u64, legendre, mul_mod, neg_mod, pow_mod,
    sqrt_mod, sub_mod, SplitMix64,
};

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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct JacPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCount {
    pub fmul: u64,
    pub fsqr: u64,
    pub finv: u64,
    pub dbl: u64,
    pub add: u64,
}

impl OpCount {
    pub fn ms_total(&self) -> u64 {
        self.fmul + self.fsqr
    }

    pub fn group_ops(&self) -> u64 {
        self.dbl + self.add
    }

    pub fn add_assign(&mut self, other: &OpCount) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.finv += other.finv;
        self.dbl += other.dbl;
        self.add += other.add;
    }
}

impl JacPoint {
    pub fn infinity() -> Self {
        Self { x: 1, y: 1, z: 0 }
    }

    pub fn is_infinity(&self) -> bool {
        self.z == 0
    }

    pub fn from_affine(pt: Point) -> Self {
        match pt {
            Point::Infinity => Self::infinity(),
            Point::Affine(x, y) => Self { x, y, z: 1 },
        }
    }
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn is_nonsingular(&self) -> bool {
        let p = self.p;
        let a3 = mul_mod(mul_mod(self.a, self.a, p), self.a, p);
        let b2 = mul_mod(self.b, self.b, p);
        let disc = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
        disc != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mul_mod(mul_mod(self.a, self.a, p), self.a, p);
        let b2 = mul_mod(self.b, self.b, p);
        let num = mul_mod(1728 % p, mul_mod(4 % p, a3, p), p);
        let den = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
        mul_mod(num, inv_mod(den, p).expect("nonsingular"), p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let p = self.p;
                let lhs = mul_mod(y, y, p);
                let x2 = mul_mod(x, x, p);
                let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(self.a, x, p), p), self.b, p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, neg_mod(y, self.p)),
        }
    }

    pub fn add_affine(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let num = add_mod(mul_mod(3 % p, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let lam = mul_mod(num, inv_mod(den, p).expect("y != 0"), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let lam = mul_mod(num, inv_mod(den, p).expect("x1 != x2"), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn sub_affine(&self, p1: Point, p2: Point) -> Point {
        self.add_affine(p1, self.neg(p2))
    }

    pub fn scalar_mul_affine(&self, mut k: u64, pt: Point) -> Point {
        let mut acc = Point::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_affine(acc, base);
            }
            base = self.add_affine(base, base);
            k >>= 1;
        }
        acc
    }

    /// Jacobian doubling with EFD-exact branch specialization:
    /// - `a == 0`: 3M + 4S
    /// - `a == p - 3`: dbl-2001-b (3M + 5S)
    /// - general `a`: standard (4M + 6S)
    pub fn jac_dbl(&self, q: JacPoint, ops: &mut OpCount) -> JacPoint {
        if q.is_infinity() || q.y == 0 {
            return JacPoint::infinity();
        }
        ops.dbl += 1;
        let p = self.p;
        if self.a == 0 {
            // 3M + 4S
            let xx = mul_mod(q.x, q.x, p);
            let yy = mul_mod(q.y, q.y, p);
            let yyyy = mul_mod(yy, yy, p);
            let s = mul_mod(4 % p, mul_mod(q.x, yy, p), p);
            let m = mul_mod(3 % p, xx, p);
            let x3 = sub_mod(mul_mod(m, m, p), add_mod(s, s, p), p);
            let y3 = sub_mod(mul_mod(m, sub_mod(s, x3, p), p), mul_mod(8 % p, yyyy, p), p);
            let z3 = add_mod(mul_mod(q.y, q.z, p), mul_mod(q.y, q.z, p), p);
            ops.fsqr += 4;
            ops.fmul += 3;
            JacPoint {
                x: x3,
                y: y3,
                z: z3,
            }
        } else if self.a == p - 3 {
            // dbl-2001-b: 3M + 5S
            let delta = mul_mod(q.z, q.z, p);
            let gamma = mul_mod(q.y, q.y, p);
            let beta = mul_mod(q.x, gamma, p);
            let x_minus_d = sub_mod(q.x, delta, p);
            let x_plus_d = add_mod(q.x, delta, p);
            let prod = mul_mod(x_minus_d, x_plus_d, p);
            let alpha = add_mod(add_mod(prod, prod, p), prod, p);
            let beta2 = add_mod(beta, beta, p);
            let beta4 = add_mod(beta2, beta2, p);
            let beta8 = add_mod(beta4, beta4, p);
            let x3 = sub_mod(mul_mod(alpha, alpha, p), beta8, p);
            let y_plus_z = add_mod(q.y, q.z, p);
            let z3 = sub_mod(
                sub_mod(mul_mod(y_plus_z, y_plus_z, p), gamma, p),
                delta,
                p,
            );
            let g2 = mul_mod(gamma, gamma, p);
            let g4 = add_mod(g2, g2, p);
            let g8 = add_mod(g4, g4, p);
            let g8_2 = add_mod(g8, g8, p);
            let y3 = sub_mod(mul_mod(alpha, sub_mod(beta4, x3, p), p), g8_2, p);
            ops.fsqr += 5;
            ops.fmul += 3;
            JacPoint {
                x: x3,
                y: y3,
                z: z3,
            }
        } else {
            // General a: 4M + 6S
            let z2 = mul_mod(q.z, q.z, p);
            let z4 = mul_mod(z2, z2, p);
            let xx = mul_mod(q.x, q.x, p);
            let yy = mul_mod(q.y, q.y, p);
            let yyyy = mul_mod(yy, yy, p);
            let xyy = mul_mod(q.x, yy, p);
            let s2 = add_mod(xyy, xyy, p);
            let s = add_mod(s2, s2, p);
            let m = add_mod(
                add_mod(add_mod(xx, xx, p), xx, p),
                mul_mod(self.a, z4, p),
                p,
            );
            let x3 = sub_mod(mul_mod(m, m, p), add_mod(s, s, p), p);
            let y4_2 = add_mod(yyyy, yyyy, p);
            let y4_4 = add_mod(y4_2, y4_2, p);
            let y4_8 = add_mod(y4_4, y4_4, p);
            let y3 = sub_mod(mul_mod(m, sub_mod(s, x3, p), p), y4_8, p);
            let yz = mul_mod(q.y, q.z, p);
            let z3 = add_mod(yz, yz, p);
            ops.fsqr += 6;
            ops.fmul += 4;
            JacPoint {
                x: x3,
                y: y3,
                z: z3,
            }
        }
    }

    /// Mixed Jacobian + Affine addition (madd-2007-bl: 7M + 4S). Curve coeff `a` never appears!
    pub fn jac_madd(&self, q: JacPoint, r: Point, ops: &mut OpCount) -> JacPoint {
        let (x2, y2) = match r {
            Point::Infinity => return q,
            Point::Affine(x, y) => (x, y),
        };
        if q.is_infinity() {
            return JacPoint {
                x: x2,
                y: y2,
                z: 1,
            };
        }
        let p = self.p;
        let z1z1 = mul_mod(q.z, q.z, p);
        let u2 = mul_mod(x2, z1z1, p);
        let s2 = mul_mod(y2, mul_mod(q.z, z1z1, p), p);
        let h = sub_mod(u2, q.x, p);
        if h == 0 {
            if s2 == q.y {
                return self.jac_dbl(q, ops);
            } else {
                return JacPoint::infinity();
            }
        }
        ops.add += 1;
        let hh = mul_mod(h, h, p);
        let i2 = add_mod(hh, hh, p);
        let i = add_mod(i2, i2, p);
        let j = mul_mod(h, i, p);
        let dy = sub_mod(s2, q.y, p);
        let rr = add_mod(dy, dy, p);
        let v = mul_mod(q.x, i, p);
        let x3 = sub_mod(sub_mod(mul_mod(rr, rr, p), j, p), add_mod(v, v, p), p);
        let y1j = mul_mod(q.y, j, p);
        let y3 = sub_mod(mul_mod(rr, sub_mod(v, x3, p), p), add_mod(y1j, y1j, p), p);
        let z1h = add_mod(q.z, h, p);
        let z3 = sub_mod(sub_mod(mul_mod(z1h, z1h, p), z1z1, p), hh, p);
        ops.fmul += 7;
        ops.fsqr += 4;
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Full Jacobian + Jacobian addition (add-2007-bl: 11M + 5S). Curve coeff `a` never appears!
    pub fn jac_add(&self, q1: JacPoint, q2: JacPoint, ops: &mut OpCount) -> JacPoint {
        if q1.is_infinity() {
            return q2;
        }
        if q2.is_infinity() {
            return q1;
        }
        let p = self.p;
        let z1z1 = mul_mod(q1.z, q1.z, p);
        let z2z2 = mul_mod(q2.z, q2.z, p);
        let u1 = mul_mod(q1.x, z2z2, p);
        let u2 = mul_mod(q2.x, z1z1, p);
        let s1 = mul_mod(q1.y, mul_mod(q2.z, z2z2, p), p);
        let s2 = mul_mod(q2.y, mul_mod(q1.z, z1z1, p), p);
        let h = sub_mod(u2, u1, p);
        if h == 0 {
            if s1 == s2 {
                return self.jac_dbl(q1, ops);
            } else {
                return JacPoint::infinity();
            }
        }
        ops.add += 1;
        let i_base = add_mod(h, h, p);
        let i = mul_mod(i_base, i_base, p);
        let j = mul_mod(h, i, p);
        let r_base = sub_mod(s2, s1, p);
        let r = add_mod(r_base, r_base, p);
        let v = mul_mod(u1, i, p);
        let x3 = sub_mod(sub_mod(mul_mod(r, r, p), j, p), add_mod(v, v, p), p);
        let s1j = mul_mod(s1, j, p);
        let y3 = sub_mod(mul_mod(r, sub_mod(v, x3, p), p), add_mod(s1j, s1j, p), p);
        let z1z2 = add_mod(q1.z, q2.z, p);
        let z3 = mul_mod(
            sub_mod(sub_mod(mul_mod(z1z2, z1z2, p), z1z1, p), z2z2, p),
            h,
            p,
        );
        ops.fmul += 11;
        ops.fsqr += 5;
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn jac_neg(&self, q: JacPoint) -> JacPoint {
        if q.is_infinity() {
            q
        } else {
            JacPoint {
                x: q.x,
                y: neg_mod(q.y, self.p),
                z: q.z,
            }
        }
    }

    pub fn jac_to_affine(&self, q: JacPoint, ops: &mut OpCount) -> Point {
        if q.is_infinity() {
            return Point::Infinity;
        }
        let p = self.p;
        let z_inv = inv_mod(q.z, p).expect("nonzero z");
        let z_inv2 = mul_mod(z_inv, z_inv, p);
        let z_inv3 = mul_mod(z_inv2, z_inv, p);
        let x = mul_mod(q.x, z_inv2, p);
        let y = mul_mod(q.y, z_inv3, p);
        ops.finv += 1;
        ops.fsqr += 1;
        ops.fmul += 3;
        Point::Affine(x, y)
    }

    /// Find a random point on E(F_p).
    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        let p = self.p;
        loop {
            let x = rng.range(1, p);
            let rhs = add_mod(
                add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(self.a, x, p), p),
                self.b,
                p,
            );
            if rhs == 0 {
                return Point::Affine(x, 0);
            }
            if let Some(y) = sqrt_mod(rhs, p) {
                let y = if (rng.next_u64() & 1) == 1 {
                    neg_mod(y, p)
                } else {
                    y
                };
                return Point::Affine(x, y);
            }
        }
    }

    /// Exact Baby-Step Giant-Step for small subgroup order `n` (<= 2^26): find `k in [0, n)` with `[k]P = Q`.
    pub fn bsgs_dlog(&self, base: Point, target: Point, n: u64) -> Option<u64> {
        let m = isqrt_u64(n) + 1;
        let mut table = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Infinity;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = self.add_affine(cur, base);
        }
        let factor = self.neg(self.scalar_mul_affine(m, base));
        let mut gamma = target;
        for i in 0..=m {
            if let Some(&j) = table.get(&gamma) {
                let cand = i * m + j;
                if cand < n && self.scalar_mul_affine(cand, base) == target {
                    return Some(cand);
                }
            }
            gamma = self.add_affine(gamma, factor);
        }
        None
    }

    /// Fast exact point count `#E(F_p)` via Hasse-interval BSGS (exact for prime p <= 2^26).
    pub fn count_points_hasse_bsgs(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        let two_sqrt = 2 * isqrt_u64(p) + 2;
        let lo = (p + 1).saturating_sub(two_sqrt);
        let hi = p + 1 + two_sqrt;
        let mut candidates: Vec<u64> = Vec::new();
        for _ in 0..24 {
            let pt = self.random_point(rng);
            if pt == Point::Infinity {
                continue;
            }
            // Find multiples of ord(pt) in [lo, hi] via BSGS centered at p+1
            let m = isqrt_u64(2 * two_sqrt) + 1;
            let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
            let mut cur = Point::Infinity;
            for j in 0..m {
                baby.entry(cur).or_insert(j);
                cur = self.add_affine(cur, pt);
            }
            let step = self.scalar_mul_affine(m, pt);
            let neg_step = self.neg(step);
            let base = self.scalar_mul_affine(p + 1, pt);
            // Check base + i*step = -baby_j => (p+1 + i*m + j)*pt = O
            // Also base - i*step = -baby_j => (p+1 - i*m + j)*pt = O
            let mut found = Vec::new();
            let mut g_pos = base;
            let mut g_neg = base;
            let max_i = (two_sqrt / m) + 2;
            for i in 0..=max_i {
                if let Some(&j) = baby.get(&self.neg(g_pos)) {
                    let v = p + 1 + i * m + j;
                    if v >= lo && v <= hi && self.scalar_mul_affine(v, pt) == Point::Infinity {
                        found.push(v);
                    }
                }
                if i > 0 {
                    if let Some(&j) = baby.get(&self.neg(g_neg)) {
                        let v = (p + 1 + j).saturating_sub(i * m);
                        if v >= lo && v <= hi && self.scalar_mul_affine(v, pt) == Point::Infinity {
                            found.push(v);
                        }
                    }
                }
                g_pos = self.add_affine(g_pos, step);
                g_neg = self.add_affine(g_neg, neg_step);
            }
            found.sort_unstable();
            found.dedup();
            if candidates.is_empty() {
                candidates = found;
            } else {
                candidates.retain(|c| found.binary_search(c).is_ok());
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback exact Legendre sum for tiny primes if needed
        if candidates.len() == 1 {
            return candidates[0];
        }
        let mut count = 1u64;
        for x in 0..p {
            let rhs = add_mod(
                add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(self.a, x, p), p),
                self.b,
                p,
            );
            count += (1 + legendre(rhs, p)) as u64;
        }
        count
    }

    /// Find a generator of the prime-order subgroup E(F_p)[N] where #E(F_p) = h * N.
    pub fn find_subgroup_generator(&self, h: u64, n: u64, rng: &mut SplitMix64) -> Point {
        loop {
            let pt = self.random_point(rng);
            let g = self.scalar_mul_affine(h, pt);
            if g != Point::Infinity && self.scalar_mul_affine(n, g) == Point::Infinity {
                return g;
            }
        }
    }
}

/// Construct a curve E: y^2 = x^3 + 3c*x + 2c with given j-invariant (j != 0, 1728).
pub fn curve_from_j(p: u64, j: u64) -> (Curve, Curve) {
    let j = j % p;
    assert!(j != 0 && j != 1728 % p);
    let den = sub_mod(1728 % p, j, p);
    let c = mul_mod(j, inv_mod(den, p).unwrap(), p);
    let a = mul_mod(3, c, p);
    let b = mul_mod(2, c, p);
    let e0 = Curve::new(p, a, b);
    // Find non-square u for quadratic twist
    let mut u = 2u64;
    while legendre(u, p) != -1 {
        u += 1;
    }
    let u2 = mul_mod(u, u, p);
    let u3 = mul_mod(u2, u, p);
    let e1 = Curve::new(p, mul_mod(a, u2, p), mul_mod(b, u3, p));
    (e0, e1)
}

/// Generate a prime-order j=0 curve (D=-3, h=1, p ≡ 1 mod 3) with N having `bits` bits.
pub fn gen_j0_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, u64, u64, Point, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut p = rng.range(lo, hi) | 1;
        while p % 3 != 1 {
            p += 2;
        }
        if p >= hi || !is_prime(p) {
            continue;
        }
        let Some((t, v)) = cornacchia_4p(p, 3) else {
            continue;
        };
        let traces = [
            t as i64,
            -(t as i64),
            ((t + 3 * v) / 2) as i64,
            -(((t + 3 * v) / 2) as i64),
            ((t as i64) - (3 * v as i64)) / 2,
            -(((t as i64) - (3 * v as i64)) / 2),
        ];
        let mut prime_order: Option<u64> = None;
        for &tr in &traces {
            let ord_i = (p as i64) + 1 - tr;
            if ord_i > 0 {
                let ord = ord_i as u64;
                if ord >= lo && ord < hi && is_prime(ord) {
                    prime_order = Some(ord);
                    break;
                }
            }
        }
        let Some(n) = prime_order else {
            continue;
        };
        // Find b in 1..40 hitting order n
        for b in 1..40u64 {
            let e = Curve::new(p, 0, b);
            let pt = e.random_point(rng);
            if pt != Point::Infinity && e.scalar_mul_affine(n, pt) == Point::Infinity {
                // Find primitive cube root beta of unity in F_p
                let mut beta = 0u64;
                for g in 2..p {
                    let cand = pow_mod(g, (p - 1) / 3, p);
                    if cand != 1 {
                        beta = cand;
                        break;
                    }
                }
                assert_ne!(beta, 0);
                assert_eq!(pow_mod(beta, 3, p), 1);
                let gen = e.find_subgroup_generator(1, n, rng);
                return (e, 1, n, gen, beta);
            }
        }
    }
}

/// Generate a j=1728 curve (D=-4, minimal cofactor h=2, p ≡ 1 mod 4) with prime N having `bits` bits.
pub fn gen_j1728_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, u64, u64, Point, u64) {
    let lo_n = 1u64 << (bits - 1);
    let hi_n = 1u64 << bits;
    let lo_p = 2 * lo_n;
    let hi_p = 2 * hi_n;
    loop {
        let mut p = rng.range(lo_p, hi_p) | 1;
        while p % 4 != 1 {
            p += 2;
        }
        if p >= hi_p || !is_prime(p) {
            continue;
        }
        let Some((t, v)) = cornacchia_4p(p, 4) else {
            continue;
        };
        // 4p = t^2 + 4v^2 => t even, p = (t/2)^2 + v^2
        let a_c = t / 2;
        let b_c = v;
        let mut prime_n: Option<u64> = None;
        for &tr in &[2 * (a_c as i64), -2 * (a_c as i64), 2 * (b_c as i64), -2 * (b_c as i64)] {
            let ord_i = (p as i64) + 1 - tr;
            if ord_i > 0 && ord_i % 2 == 0 {
                let n = (ord_i / 2) as u64;
                if n >= lo_n && n < hi_n && is_prime(n) {
                    prime_n = Some(n);
                    break;
                }
            }
        }
        let Some(n) = prime_n else {
            continue;
        };
        for a in 1..40u64 {
            // Require A non-square so E[2] = Z/2Z (minimal h=2)
            if legendre(a, p) != -1 {
                continue;
            }
            let e = Curve::new(p, a, 0);
            let pt = e.random_point(rng);
            let q = e.scalar_mul_affine(2, pt);
            if q != Point::Infinity && e.scalar_mul_affine(n, q) == Point::Infinity {
                let i_p = sqrt_mod(p - 1, p).expect("p ≡ 1 mod 4");
                let gen = e.find_subgroup_generator(2, n, rng);
                return (e, 2, n, gen, i_p);
            }
        }
    }
}

/// Generate a small-CM curve with fundamental discriminant D in {-7, -8, -11, -19} and prime subgroup order N of `bits` bits.
pub fn gen_small_cm_curve(disc: i64, bits: u32, rng: &mut SplitMix64) -> (Curve, u64, u64, Point) {
    let (j_int, d_abs, h): (i64, u64, u64) = match disc {
        -7 => (-3375, 7, 4),
        -8 => (8000, 8, 2),
        -11 => (-32768, 11, 1),
        -19 => (-884736, 19, 1),
        _ => panic!("unsupported small-CM disc"),
    };
    let lo_n = 1u64 << (bits - 1);
    let hi_n = 1u64 << bits;
    let lo_p = h * lo_n;
    let hi_p = h * hi_n;
    // Generate p directly from 4p = t^2 + d_abs * v^2 for instant deterministic hit!
    let v_max = isqrt_u64((4 * hi_p) / d_abs) + 1;
    loop {
        let v = rng.range(1, v_max.max(2));
        let dv2 = (d_abs as u128) * (v as u128) * (v as u128);
        if dv2 >= 4 * (hi_p as u128) {
            continue;
        }
        let t_lo_sq = (4 * (lo_p as u128)).saturating_sub(dv2);
        let t_hi_sq = 4 * (hi_p as u128) - dv2;
        let t_lo = isqrt_u64(t_lo_sq as u64);
        let t_hi = isqrt_u64(t_hi_sq as u64);
        if t_lo + 2 >= t_hi {
            continue;
        }
        let mut t = rng.range(t_lo.max(1), t_hi);
        // Ensure t^2 + d_abs*v^2 ≡ 0 mod 4
        if !(t * t + d_abs * v * v).is_multiple_of(4) {
            t += 1;
        }
        if !(t * t + d_abs * v * v).is_multiple_of(4) {
            continue;
        }
        let p128 = ((t as u128) * (t as u128) + dv2) / 4;
        if p128 < lo_p as u128 || p128 >= hi_p as u128 {
            continue;
        }
        let p = p128 as u64;
        if p <= 100 || !is_prime(p) {
            continue;
        }
        // Avoid degenerate j mod p == 0 or 1728
        let j_mod = (((j_int % (p as i64)) + (p as i64)) % (p as i64)) as u64;
        if j_mod == 0 || j_mod == 1728 % p {
            continue;
        }
        let mut found_n: Option<u64> = None;
        for &sgn in &[1i64, -1i64] {
            let ord_i = (p as i64) + 1 - sgn * (t as i64);
            if ord_i > 0 && (ord_i as u64).is_multiple_of(h) {
                let n = (ord_i as u64) / h;
                if n >= lo_n && n < hi_n && is_prime(n) {
                    found_n = Some(n);
                    break;
                }
            }
        }
        let Some(n) = found_n else {
            continue;
        };
        let (e0, e1) = curve_from_j(p, j_mod);
        for e in [e0, e1] {
            let pt = e.random_point(rng);
            let q = e.scalar_mul_affine(h, pt);
            if q != Point::Infinity && e.scalar_mul_affine(n, q) == Point::Infinity {
                // Verify exact point count on small primes or via Hasse bound (h*n is unique in Hasse interval for p > 100)
                let gen = e.find_subgroup_generator(h, n, rng);
                return (e, h, n, gen);
            }
        }
    }
}
