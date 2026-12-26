use std::collections::HashMap;

use crate::arith::{
    add_mod, gcd_u64, inv_mod, is_prime_u64, legendre, mul_mod, neg_mod, pow_mod,
    prime_factors_u64, sample_prime_bits, sqrt_mod, sub_mod, Ops, SplitMix64,
};
use crate::fpext::{ExtField, FpExt};

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointExt {
    Inf,
    Affine(FpExt, FpExt),
}

impl Curve {
    pub fn is_nonsingular(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let num = mul_mod(1728 % self.p, mul_mod(4, a3, self.p), self.p);
        let den = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        mul_mod(num, inv_mod(den, self.p).unwrap(), self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let rhs = add_mod(
                    add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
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
            Point::Affine(x, y) => Point::Affine(x, neg_mod(y, self.p)),
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut Ops) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(mul_mod(3, x1_sq, self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    ops.finv += 1;
                    let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x1, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ops.fmul += 5;
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    ops.finv += 1;
                    let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ops.fmul += 3;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = Ops::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn mul_counted(&self, mut pt: Point, mut k: u64, ops: &mut Ops) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, pt, ops);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add_counted(pt, pt, ops);
            }
        }
        acc
    }

    pub fn mul(&self, pt: Point, k: u64) -> Point {
        let mut dummy = Ops::default();
        self.mul_counted(pt, k, &mut dummy)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let y_choice = if rng.next_u64() & 1 == 0 {
                    y
                } else {
                    neg_mod(y, self.p)
                };
                return Point::Affine(x, y_choice);
            }
        }
    }

    pub fn embed_point(&self, pt: Point) -> PointExt {
        match pt {
            Point::Inf => PointExt::Inf,
            Point::Affine(x, y) => {
                PointExt::Affine(FpExt::from_fp(x, self.p), FpExt::from_fp(y, self.p))
            }
        }
    }

    pub fn is_on_curve_ext(&self, ext: &ExtField, pt: PointExt) -> bool {
        match pt {
            PointExt::Inf => true,
            PointExt::Affine(x, y) => {
                let lhs = ext.sq(y);
                let x2 = ext.sq(x);
                let x3 = ext.mul(x2, x);
                let ax = ext.scale_fp(x, self.a);
                let rhs = ext.add(ext.add(x3, ax), FpExt::from_fp(self.b, self.p));
                lhs == rhs
            }
        }
    }

    pub fn neg_ext(&self, ext: &ExtField, pt: PointExt) -> PointExt {
        match pt {
            PointExt::Inf => PointExt::Inf,
            PointExt::Affine(x, y) => PointExt::Affine(x, ext.neg(y)),
        }
    }

    pub fn frob_ext(&self, ext: &ExtField, pt: PointExt) -> PointExt {
        match pt {
            PointExt::Inf => PointExt::Inf,
            PointExt::Affine(x, y) => PointExt::Affine(ext.frob(x), ext.frob(y)),
        }
    }

    pub fn add_ext(&self, ext: &ExtField, p1: PointExt, p2: PointExt) -> PointExt {
        match (p1, p2) {
            (PointExt::Inf, q) | (q, PointExt::Inf) => q,
            (PointExt::Affine(x1, y1), PointExt::Affine(x2, y2)) => {
                if x1 == x2 {
                    if ext.add(y1, y2).is_zero(ext.k) {
                        return PointExt::Inf;
                    }
                    let x1_sq = ext.sq(x1);
                    let num = ext.add(ext.scale_fp(x1_sq, 3 % self.p), FpExt::from_fp(self.a, self.p));
                    let den = ext.add(y1, y1);
                    let lam = ext.mul(num, ext.inv(den).unwrap());
                    let x3 = ext.sub(ext.sub(ext.sq(lam), x1), x1);
                    let y3 = ext.sub(ext.mul(lam, ext.sub(x1, x3)), y1);
                    PointExt::Affine(x3, y3)
                } else {
                    let num = ext.sub(y2, y1);
                    let den = ext.sub(x2, x1);
                    let lam = ext.mul(num, ext.inv(den).unwrap());
                    let x3 = ext.sub(ext.sub(ext.sq(lam), x1), x2);
                    let y3 = ext.sub(ext.mul(lam, ext.sub(x1, x3)), y1);
                    PointExt::Affine(x3, y3)
                }
            }
        }
    }

    pub fn sub_ext(&self, ext: &ExtField, p1: PointExt, p2: PointExt) -> PointExt {
        self.add_ext(ext, p1, self.neg_ext(ext, p2))
    }

    pub fn mul_ext_u128(&self, ext: &ExtField, mut pt: PointExt, mut k: u128) -> PointExt {
        let mut acc = PointExt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_ext(ext, acc, pt);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add_ext(ext, pt, pt);
            }
        }
        acc
    }

    pub fn random_point_ext(&self, ext: &ExtField, rng: &mut SplitMix64) -> PointExt {
        loop {
            let x = ext.random_elem(rng);
            if x.is_in_base_field(ext.k) {
                continue;
            }
            let x2 = ext.sq(x);
            let x3 = ext.mul(x2, x);
            let ax = ext.scale_fp(x, self.a);
            let rhs = ext.add(ext.add(x3, ax), FpExt::from_fp(self.b, self.p));
            if let Some(y) = ext.sqrt(rhs, rng) {
                return PointExt::Affine(x, y);
            }
        }
    }
}

/// Weil trace recurrence for #E(F_{p^k}) = p^k + 1 - t_k.
pub fn ext_curve_order(p: u64, t: i64, k: usize) -> u128 {
    let p_i = p as i128;
    let t_i = t as i128;
    let mut t_prev2: i128 = 2;
    let mut t_prev1: i128 = t_i;
    let tk = match k {
        0 => 2,
        1 => t_i,
        _ => {
            for _ in 2..=k {
                let next = t_i * t_prev1 - p_i * t_prev2;
                t_prev2 = t_prev1;
                t_prev1 = next;
            }
            t_prev1
        }
    };
    let mut pk: i128 = 1;
    for _ in 0..k {
        pk *= p_i;
    }
    (pk + 1 - tk) as u128
}

/// Fast Jacobian-coordinate point arithmetic over F_p for Shanks-Mestre order counting.
#[derive(Clone, Copy, Debug)]
struct JacPoint {
    x: u64,
    y: u64,
    z: u64,
}

impl JacPoint {
    fn inf() -> Self {
        Self { x: 0, y: 1, z: 0 }
    }
    fn from_affine(pt: Point) -> Self {
        match pt {
            Point::Inf => Self::inf(),
            Point::Affine(x, y) => Self { x, y, z: 1 },
        }
    }
    fn to_affine(self, p: u64) -> Point {
        if self.z == 0 {
            return Point::Inf;
        }
        let zi = inv_mod(self.z, p).unwrap();
        let zi2 = mul_mod(zi, zi, p);
        let zi3 = mul_mod(zi2, zi, p);
        Point::Affine(mul_mod(self.x, zi2, p), mul_mod(self.y, zi3, p))
    }
}

fn jac_double(pt: JacPoint, a: u64, p: u64) -> JacPoint {
    if pt.z == 0 || pt.y == 0 {
        return JacPoint::inf();
    }
    let y2 = mul_mod(pt.y, pt.y, p);
    let s = mul_mod(4, mul_mod(pt.x, y2, p), p);
    let z2 = mul_mod(pt.z, pt.z, p);
    let z4 = mul_mod(z2, z2, p);
    let x2 = mul_mod(pt.x, pt.x, p);
    let m = add_mod(mul_mod(3, x2, p), mul_mod(a, z4, p), p);
    let x3 = sub_mod(mul_mod(m, m, p), add_mod(s, s, p), p);
    let y4 = mul_mod(y2, y2, p);
    let y3 = sub_mod(mul_mod(m, sub_mod(s, x3, p), p), mul_mod(8, y4, p), p);
    let z3 = mul_mod(2, mul_mod(pt.y, pt.z, p), p);
    JacPoint { x: x3, y: y3, z: z3 }
}

fn jac_add(p1: JacPoint, p2: JacPoint, a: u64, p: u64) -> JacPoint {
    if p1.z == 0 {
        return p2;
    }
    if p2.z == 0 {
        return p1;
    }
    let z1z1 = mul_mod(p1.z, p1.z, p);
    let z2z2 = mul_mod(p2.z, p2.z, p);
    let u1 = mul_mod(p1.x, z2z2, p);
    let u2 = mul_mod(p2.x, z1z1, p);
    let s1 = mul_mod(p1.y, mul_mod(p2.z, z2z2, p), p);
    let s2 = mul_mod(p2.y, mul_mod(p1.z, z1z1, p), p);
    if u1 == u2 {
        if s1 == s2 {
            return jac_double(p1, a, p);
        } else {
            return JacPoint::inf();
        }
    }
    let h = sub_mod(u2, u1, p);
    let h2 = mul_mod(h, h, p);
    let h3 = mul_mod(h, h2, p);
    let r = sub_mod(s2, s1, p);
    let u1h2 = mul_mod(u1, h2, p);
    let x3 = sub_mod(sub_mod(mul_mod(r, r, p), h3, p), add_mod(u1h2, u1h2, p), p);
    let y3 = sub_mod(mul_mod(r, sub_mod(u1h2, x3, p), p), mul_mod(s1, h3, p), p);
    let z3 = mul_mod(h, mul_mod(p1.z, p2.z, p), p);
    JacPoint { x: x3, y: y3, z: z3 }
}

fn jac_mul(mut pt: JacPoint, mut k: u64, a: u64, p: u64) -> JacPoint {
    let mut acc = JacPoint::inf();
    while k > 0 {
        if k & 1 == 1 {
            acc = jac_add(acc, pt, a, p);
        }
        k >>= 1;
        if k > 0 {
            pt = jac_double(pt, a, p);
        }
    }
    acc
}

/// Exact Shanks-Mestre point counting for E(F_p) (fast and exact for p <= 2^26).
pub fn curve_order_bsgs(curve: &Curve, rng: &mut SplitMix64) -> u64 {
    let p = curve.p;
    if p <= 200 {
        // Direct exhaustive count for tiny primes
        let mut count = 1u64;
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, p), mul_mod(curve.a, x, p), p),
                curve.b,
                p,
            );
            if rhs == 0 {
                count += 1;
            } else if legendre(rhs, p) == 1 {
                count += 2;
            }
        }
        return count;
    }

    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;

    // Intersect candidate orders across random points (and quadratic twist if needed)
    let mut lcm_ord = 1u64;
    let mut candidates: Vec<u64> = Vec::new();
    let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;

    // Pick quadratic non-residue d for twist fallback
    let mut d_twist = 2u64;
    while legendre(d_twist, p) != -1 {
        d_twist += 1;
    }
    let twist = Curve {
        p,
        a: mul_mod(curve.a, mul_mod(d_twist, d_twist, p), p),
        b: mul_mod(
            curve.b,
            mul_mod(mul_mod(d_twist, d_twist, p), d_twist, p),
            p,
        ),
    };

    for trial in 0..40 {
        let use_twist = trial % 2 == 1 && !candidates.is_empty();
        let active = if use_twist { &twist } else { curve };
        let pt = active.random_point(rng);
        let jpt = JacPoint::from_affine(pt);

        // Baby steps: x([j]pt) -> j for 0..=m
        let mut table: HashMap<u64, u64> = HashMap::with_capacity((m + 2) as usize);
        let mut cur = Point::Inf;
        for j in 0..=m {
            if let Point::Affine(x, _) = cur {
                table.entry(x).or_insert(j);
            } else {
                table.entry(u64::MAX).or_insert(0);
            }
            cur = active.add(cur, pt);
        }

        let step = jac_mul(jpt, 2 * m, active.a, p).to_affine(p);
        let neg_step = active.neg(step);
        let base_pt = jac_mul(jpt, p + 1, active.a, p).to_affine(p);

        let mut mults = Vec::new();
        let mut cur_pos = base_pt;
        let mut cur_neg = base_pt;
        let max_i = (bound / (2 * m)) + 2;
        for i in 0..=max_i {
            // Check cur_pos = [p + 1 + 2*i*m] P
            let key_pos = match cur_pos {
                Point::Inf => u64::MAX,
                Point::Affine(x, _) => x,
            };
            if let Some(&j) = table.get(&key_pos) {
                let c1 = (p + 1) + 2 * i * m + j;
                let c2 = ((p + 1) + 2 * i * m).saturating_sub(j);
                for c in [c1, c2] {
                    if c >= lo && c <= hi && jac_mul(jpt, c, active.a, p).z == 0 {
                        mults.push(c);
                    }
                }
            }
            if i > 0 {
                let key_neg = match cur_neg {
                    Point::Inf => u64::MAX,
                    Point::Affine(x, _) => x,
                };
                if let Some(&j) = table.get(&key_neg) {
                    let base_n = (p + 1).saturating_sub(2 * i * m);
                    let c1 = base_n + j;
                    let c2 = base_n.saturating_sub(j);
                    for c in [c1, c2] {
                        if c >= lo && c <= hi && jac_mul(jpt, c, active.a, p).z == 0 {
                            mults.push(c);
                        }
                    }
                }
            }
            cur_pos = active.add(cur_pos, step);
            cur_neg = active.add(cur_neg, neg_step);
        }
        mults.sort_unstable();
        mults.dedup();
        if mults.is_empty() {
            continue;
        }
        // Compute exact order of pt using first multiple
        let mut ord = mults[0];
        for (q, _) in prime_factors_u64(ord) {
            while ord.is_multiple_of(q) && jac_mul(jpt, ord / q, active.a, p).z == 0 {
                ord /= q;
            }
        }
        if !use_twist {
            let g = gcd_u64(lcm_ord, ord);
            lcm_ord = lcm_ord.saturating_mul(ord / g);
            if candidates.is_empty() {
                // Generate all multiples of lcm_ord in [lo, hi]
                let start = lo.div_ceil(lcm_ord) * lcm_ord;
                let mut c = start;
                while c <= hi {
                    candidates.push(c);
                    c += lcm_ord;
                }
            } else {
                candidates.retain(|&c| c.is_multiple_of(ord));
            }
        } else {
            // Twist order is 2*(p+1) - n, must be divisible by ord
            candidates.retain(|&n| (2 * (p + 1) - n).is_multiple_of(ord));
        }

        if candidates.len() == 1 {
            return candidates[0];
        }
    }
    assert_eq!(
        candidates.len(),
        1,
        "Shanks-Mestre failed to uniquely determine order for p={p}, candidates={candidates:?}"
    );
    candidates[0]
}

/// Sample a random ordinary prime-order E(F_p) curve with exact bit-length `bits` (j not in {0, 1728}).
pub fn sample_prime_order_curve(
    bits: u32,
    rng: &mut SplitMix64,
    avoid_special_j: bool,
) -> (Curve, u64, Point) {
    loop {
        let p = sample_prime_bits(rng, bits);
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let c = Curve { p, a, b };
            if !c.is_nonsingular() {
                continue;
            }
            if avoid_special_j {
                let j = c.j_invariant();
                if j == 0 || j == (1728 % p) {
                    continue;
                }
            }
            let n = curve_order_bsgs(&c, rng);
            if n == p + 1 || n == p {
                // Avoid supersingular (t=0) and anomalous (t=1) for ordinary prime-order corpus
                continue;
            }
            if is_prime_u64(n) {
                let g = loop {
                    let pt = c.random_point(rng);
                    if pt != Point::Inf && c.mul(pt, n) == Point::Inf {
                        break pt;
                    }
                };
                return (c, n, g);
            }
        }
    }
}

/// Explicit curve endomorphisms tested in Panels 1 and 2A.
#[derive(Clone, Copy, Debug)]
pub enum Endo {
    Id,
    Neg,
    Scalar(u64),
    /// j = 0, E: y^2 = x^3 + B, omega(x, y) = (zeta3 * x, y)
    OmegaCm3(u64),
    /// j = 0, omega^2
    Omega2Cm3(u64),
    /// j = 1728, E: y^2 = x^3 + A*x, i(x, y) = (-x, alpha * y) where alpha^2 = -1 in F_p
    ICm4(u64),
    /// j = 1728, -i
    NegICm4(u64),
    /// D = -8, E_cm8^(d): y^2 = x^3 - 270*d^2*x + 1512*d^3, Velu degree-2 psi = sqrt(-2)
    /// Parameters: (d, s) where s^2 = -2 mod p
    VeluCm8(u64, u64),
    /// Frobenius endomorphism (acts as identity on F_p, non-trivial on F_{p^k})
    Frob,
    /// Supersingular distortion map on y^2 = x^3 + x (p == 3 mod 4, k = 2, i^2 = -1):
    /// phi(x, y) = (-x, i * y)
    SupersingularDistortion,
}

impl Endo {
    pub fn name(&self) -> &'static str {
        match self {
            Endo::Id => "id",
            Endo::Neg => "neg",
            Endo::Scalar(2) => "mul_2",
            Endo::Scalar(3) => "mul_3",
            Endo::Scalar(_) => "scalar",
            Endo::OmegaCm3(_) => "omega_cm3",
            Endo::Omega2Cm3(_) => "omega2_cm3",
            Endo::ICm4(_) => "i_cm4",
            Endo::NegICm4(_) => "neg_i_cm4",
            Endo::VeluCm8(_, _) => "velu_sqrt_neg2",
            Endo::Frob => "frob_p",
            Endo::SupersingularDistortion => "ss_distortion_phi",
        }
    }

    pub fn eval_fp(&self, curve: &Curve, pt: Point) -> Point {
        let p = curve.p;
        match (self, pt) {
            (_, Point::Inf) => Point::Inf,
            (Endo::Id, q) | (Endo::Frob, q) => q,
            (Endo::Neg, q) => curve.neg(q),
            (Endo::Scalar(c), q) => curve.mul(q, *c),
            (Endo::OmegaCm3(z3), Point::Affine(x, y)) => Point::Affine(mul_mod(*z3, x, p), y),
            (Endo::Omega2Cm3(z3), Point::Affine(x, y)) => {
                let z3_2 = mul_mod(*z3, *z3, p);
                Point::Affine(mul_mod(z3_2, x, p), y)
            }
            (Endo::ICm4(alpha), Point::Affine(x, y)) => {
                Point::Affine(neg_mod(x, p), mul_mod(*alpha, y, p))
            }
            (Endo::NegICm4(alpha), Point::Affine(x, y)) => {
                Point::Affine(neg_mod(x, p), neg_mod(mul_mod(*alpha, y, p), p))
            }
            (Endo::VeluCm8(d, s), Point::Affine(big_x, big_y)) => {
                let inv_9d = inv_mod(mul_mod(9 % p, *d, p), p).unwrap();
                let x = mul_mod(sub_mod(big_x, mul_mod(12 % p, *d, p), p), inv_9d, p);
                if x == 0 {
                    return Point::Inf;
                }
                let x2 = mul_mod(x, x, p);
                let num_x = add_mod(add_mod(x2, mul_mod(4, x, p), p), 2, p);
                let den_x = mul_mod(2, x, p);
                let xp = neg_mod(mul_mod(num_x, inv_mod(den_x, p).unwrap(), p), p);
                let big_xp = mul_mod(*d, add_mod(mul_mod(9 % p, xp, p), 12 % p, p), p);

                let num_y = mul_mod(big_y, sub_mod(x2, 2, p), p);
                let den_y = mul_mod(mul_mod(2, *s, p), x2, p);
                let big_yp = mul_mod(num_y, inv_mod(den_y, p).unwrap(), p);
                Point::Affine(big_xp, big_yp)
            }
            (Endo::SupersingularDistortion, _) => {
                panic!("supersingular distortion map outputs F_{{p^2}} points; use eval_ext")
            }
        }
    }

    pub fn eval_ext(&self, curve: &Curve, ext: &ExtField, pt: PointExt) -> PointExt {
        let p = curve.p;
        match (self, pt) {
            (_, PointExt::Inf) => PointExt::Inf,
            (Endo::Id, q) => q,
            (Endo::Frob, q) => curve.frob_ext(ext, q),
            (Endo::Neg, q) => curve.neg_ext(ext, q),
            (Endo::Scalar(c), q) => curve.mul_ext_u128(ext, q, *c as u128),
            (Endo::OmegaCm3(z3), PointExt::Affine(x, y)) => {
                PointExt::Affine(ext.scale_fp(x, *z3), y)
            }
            (Endo::Omega2Cm3(z3), PointExt::Affine(x, y)) => {
                let z3_2 = mul_mod(*z3, *z3, p);
                PointExt::Affine(ext.scale_fp(x, z3_2), y)
            }
            (Endo::ICm4(alpha), PointExt::Affine(x, y)) => {
                PointExt::Affine(ext.neg(x), ext.scale_fp(y, *alpha))
            }
            (Endo::NegICm4(alpha), PointExt::Affine(x, y)) => {
                PointExt::Affine(ext.neg(x), ext.neg(ext.scale_fp(y, *alpha)))
            }
            (Endo::VeluCm8(d, s), PointExt::Affine(big_x, big_y)) => {
                let inv_9d = inv_mod(mul_mod(9 % p, *d, p), p).unwrap();
                let x = ext.scale_fp(
                    ext.sub(big_x, FpExt::from_fp(mul_mod(12 % p, *d, p), p)),
                    inv_9d,
                );
                if x.is_zero(ext.k) {
                    return PointExt::Inf;
                }
                let x2 = ext.sq(x);
                let num_x = ext.add(
                    ext.add(x2, ext.scale_fp(x, 4 % p)),
                    FpExt::from_fp(2 % p, p),
                );
                let den_x = ext.scale_fp(x, 2 % p);
                let xp = ext.neg(ext.mul(num_x, ext.inv(den_x).unwrap()));
                let big_xp = ext.scale_fp(
                    ext.add(ext.scale_fp(xp, 9 % p), FpExt::from_fp(12 % p, p)),
                    *d,
                );

                let num_y = ext.mul(big_y, ext.sub(x2, FpExt::from_fp(2 % p, p)));
                let den_y = ext.mul(FpExt::from_fp(mul_mod(2, *s, p), p), x2);
                let big_yp = ext.mul(num_y, ext.inv(den_y).unwrap());
                PointExt::Affine(big_xp, big_yp)
            }
            (Endo::SupersingularDistortion, PointExt::Affine(x, y)) => {
                assert_eq!(ext.k, 2);
                let mut iu = FpExt::zero();
                iu.c[1] = 1;
                PointExt::Affine(ext.neg(x), ext.mul(y, iu))
            }
        }
    }
}

/// Sample a generator P of E(F_p)[r] (assuming r | n and r^2 does not divide n, or checking exact order r).
pub fn sample_subgroup_gen_fp(curve: &Curve, n: u64, r: u64, rng: &mut SplitMix64) -> Point {
    let mut cof = n;
    while cof.is_multiple_of(r) {
        cof /= r;
    }
    loop {
        let pt = curve.random_point(rng);
        let mut q = curve.mul(pt, cof);
        if q == Point::Inf {
            continue;
        }
        loop {
            let next = curve.mul(q, r);
            if next == Point::Inf {
                return q;
            }
            q = next;
        }
    }
}

/// Sample R in E(F_{p^k})[r] \ E(F_p)[r] (in the p-eigenspace G_2 = ker(Frob_p - [p])).
pub fn sample_g2_generator(
    curve: &Curve,
    ext: &ExtField,
    t: i64,
    r: u64,
    rng: &mut SplitMix64,
) -> PointExt {
    let n_ext = ext_curve_order(curve.p, t, ext.k);
    let r128 = r as u128;
    let mut cof = n_ext;
    while cof.is_multiple_of(r128) {
        cof /= r128;
    }
    loop {
        let s = curve.random_point_ext(ext, rng);
        let mut q = curve.mul_ext_u128(ext, s, cof);
        if q == PointExt::Inf {
            continue;
        }
        loop {
            let next = curve.mul_ext_u128(ext, q, r128);
            if next == PointExt::Inf {
                break;
            }
            q = next;
        }
        // Anti-trace projection onto G_2 = ker(Frob - [p]): R = Frob(q) - q
        let fq = curve.frob_ext(ext, q);
        let r_pt = curve.sub_ext(ext, fq, q);
        if r_pt == PointExt::Inf {
            continue;
        }
        // Verify R is in E(F_{p^k})[r] \ E(F_p)[r]
        let fr = curve.frob_ext(ext, r_pt);
        if fr != r_pt && curve.mul_ext_u128(ext, r_pt, r128) == PointExt::Inf {
            return r_pt;
        }
    }
}

/// Find primitive cube root of unity zeta_3 in F_p^* (requires p == 1 mod 3).
pub fn primitive_cube_root(p: u64) -> u64 {
    assert_eq!(p % 3, 1);
    for g in 2..p {
        let z = pow_mod(g, (p - 1) / 3, p);
        if z != 1 {
            return z;
        }
    }
    unreachable!()
}

/// Teske W-adding Pollard rho with Brent cycle detection for prime-order E(F_p).
#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub k: u64,
    pub steps: u64,
    pub ops: Ops,
    pub restarts: u32,
}

pub fn pollard_rho_w16(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    w: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let mut ops = Ops::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    loop {
        // Build W step increments M_i = a_i * G + b_i * Q in O(W) additions (no O(W log N) setup bias)
        let mut step_pts = Vec::with_capacity(w);
        let mut step_a = Vec::with_capacity(w);
        let mut step_b = Vec::with_capacity(w);
        step_pts.push(g);
        step_a.push(1u64);
        step_b.push(0u64);
        if w > 1 {
            step_pts.push(q);
            step_a.push(0u64);
            step_b.push(1u64);
        }
        for i in 2..w {
            let u = (rng.next_u64() as usize) % i;
            let v = (rng.next_u64() as usize) % i;
            let pt = curve.add_counted(step_pts[u], step_pts[v], &mut ops);
            let ai = add_mod(step_a[u], step_a[v], n);
            let bi = add_mod(step_b[u], step_b[v], n);
            step_pts.push(pt);
            step_a.push(ai);
            step_b.push(bi);
        }

        let s1 = (rng.next_u64() as usize) % w;
        let s2 = (rng.next_u64() as usize) % w;
        let mut x = curve.add_counted(step_pts[s1], step_pts[s2], &mut ops);
        let mut a = add_mod(step_a[s1], step_a[s2], n);
        let mut b = add_mod(step_b[s1], step_b[s2], n);

        let step_fn = |pt: Point, ca: u64, cb: u64, ops: &mut Ops| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(px, _) => (px as usize) % w,
            };
            let npt = curve.add_counted(pt, step_pts[idx], ops);
            let na = add_mod(ca, step_a[idx], n);
            let nb = add_mod(cb, step_b[idx], n);
            (npt, na, nb)
        };

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = x;
        let mut ta = a;
        let mut tb = b;
        let (nx, na, nb) = step_fn(x, a, b, &mut ops);
        x = nx;
        a = na;
        b = nb;
        total_steps += 1;

        while tort != x {
            if power == lam {
                tort = x;
                ta = a;
                tb = b;
                power <<= 1;
                lam = 0;
            }
            let (nx, na, nb) = step_fn(x, a, b, &mut ops);
            x = nx;
            a = na;
            b = nb;
            lam += 1;
            total_steps += 1;
        }

        let db = sub_mod(tb, b, n);
        if db != 0 {
            let da = sub_mod(a, ta, n);
            if let Some(db_inv) = inv_mod(db, n) {
                let k = mul_mod(da, db_inv, n);
                if curve.mul(g, k) == q {
                    return RhoResult {
                        k,
                        steps: total_steps,
                        ops,
                        restarts,
                    };
                }
            }
        }
        restarts += 1;
    }
}
