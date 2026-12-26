//! Coordinate-input binary elliptic nets and regularized Zhang gate weights.
//!
//! This module evaluates the rank-two Stange net on `y^2+xy=x^3+a x^2+b`
//! over `F_(2^m)`, including signed arbitrary-width indices.  It continues
//! the regularized quotient through a relation `R_v=O`:
//!
//! ```text
//! X_v = x_1 W_v^2 - W_(v+e) W_(v-e)
//! C_(b,v) = W_(b v) / W_v                   (W_v != 0)
//! C_(b,v) = b X_v^((b^2-1)/2)              (W_v = 0, odd b)
//! Omega(v) = C_(M,v) W_(M v + 2 e),        (odd annihilator M)
//! ```
//!
//! The implementation uses the confluent determinant for small indices and
//! Zhang's parity reduction for large indices.  It does not implement the
//! analytic sphere-sum evaluator and makes no runtime or challenge-solve
//! claim.  `Omega` is the search weight; `X_v` alone is not an indicator.

use std::collections::HashMap;

use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Signed, ToPrimitive, Zero};

use crate::binary_ecc::curve::{point_add, point_neg, scalar_mul, BinaryCurve, BinaryPoint};
use crate::binary_ecc::f2m::{F2mElement, IrreduciblePoly};
use crate::cryptanalysis::zhang_binary_sphere::{
    for_each_sphere_vector, isqrt_u64, value_of_digits, SphereWitness,
};

#[derive(Clone, Copy)]
struct F2Ctx<'a> {
    irr: &'a IrreduciblePoly,
    m: u32,
}

impl<'a> F2Ctx<'a> {
    #[inline]
    fn zero(&self) -> F2mElement {
        F2mElement::zero(self.m)
    }
    #[inline]
    fn one(&self) -> F2mElement {
        F2mElement::one(self.m)
    }
    #[inline]
    fn add(&self, a: &F2mElement, b: &F2mElement) -> F2mElement {
        a.add(b)
    }
    #[inline]
    fn mul(&self, a: &F2mElement, b: &F2mElement) -> F2mElement {
        a.mul(b, self.irr)
    }
    #[inline]
    fn square(&self, a: &F2mElement) -> F2mElement {
        self.mul(a, a)
    }
    #[inline]
    fn inv(&self, a: &F2mElement) -> F2mElement {
        a.flt_inverse(self.irr)
            .expect("nonzero binary-field inverse")
    }
    fn pow(&self, base: &F2mElement, exp: &BigUint) -> F2mElement {
        if exp.is_zero() {
            return self.one();
        }
        let mut acc = self.one();
        for i in (0..exp.bits()).rev() {
            acc = self.square(&acc);
            if exp.bit(i) {
                acc = self.mul(&acc, base);
            }
        }
        acc
    }
}

fn point_coords(point: &BinaryPoint) -> Result<(F2mElement, F2mElement), String> {
    match point {
        BinaryPoint::Affine { x, y } => Ok((x.clone(), y.clone())),
        BinaryPoint::Infinity => Err("elliptic-net base point must be finite".into()),
    }
}

/// Signed scalar multiplication used for independent relation checks.
pub fn signed_mul(curve: &BinaryCurve, point: &BinaryPoint, scalar: &BigInt) -> BinaryPoint {
    if scalar.is_negative() {
        point_neg(&scalar_mul(curve, point, &scalar.magnitude().clone()))
    } else {
        scalar_mul(curve, point, &scalar.magnitude().clone())
    }
}

/// Evaluate `[a]P+[b]Q` independently of the net evaluator.
pub fn relation_point(
    curve: &BinaryCurve,
    p: &BinaryPoint,
    q: &BinaryPoint,
    a: &BigInt,
    b: &BigInt,
) -> BinaryPoint {
    point_add(curve, &signed_mul(curve, p, a), &signed_mul(curve, q, b))
}

/// A regularized value and its two adjacent net entries.
#[derive(Clone, Debug)]
pub struct RegularizedValue {
    pub w: F2mElement,
    pub w_plus: F2mElement,
    pub w_minus: F2mElement,
    pub x: F2mElement,
}

/// Rank-two binary elliptic net on `(P,Q)` with a declared odd annihilator.
pub struct BinaryNet2<'a> {
    pub curve: &'a BinaryCurve,
    pub p: BinaryPoint,
    pub q: BinaryPoint,
    pub annihilator: BigUint,
    ctx: F2Ctx<'a>,
    x1: F2mElement,
    y1: F2mElement,
    z1: F2mElement,
    z1_inv: F2mElement,
    x2: F2mElement,
    y2: F2mElement,
    z2: F2mElement,
    memo: HashMap<(BigInt, BigInt), F2mElement>,
    pub calls: u64,
}

impl<'a> BinaryNet2<'a> {
    /// Construct a coordinate-input evaluator.  The two binary challenge
    /// models have `a1=1,a3=a4=0`, hence `Z=2y+a1*x+a3=x`.  Degenerate
    /// columns are rejected instead of being confused with search zeros.
    pub fn new(
        curve: &'a BinaryCurve,
        p: BinaryPoint,
        q: BinaryPoint,
        annihilator: BigUint,
    ) -> Result<Self, String> {
        if annihilator.is_zero() || !annihilator.bit(0) {
            return Err("Zhang's gate requires a positive odd annihilator".into());
        }
        if !curve.is_on_curve(&p) || !curve.is_on_curve(&q) {
            return Err("net base point is not on the declared curve".into());
        }
        if scalar_mul(curve, &p, &annihilator) != BinaryPoint::Infinity
            || scalar_mul(curve, &q, &annihilator) != BinaryPoint::Infinity
        {
            return Err("declared annihilator does not annihilate both base points".into());
        }
        let (x1, y1) = point_coords(&p)?;
        let (x2, y2) = point_coords(&q)?;
        if x1 == x2 {
            return Err("coincident base abscissae require the column-shift construction".into());
        }
        let z1 = x1.clone();
        let z2 = x2.clone();
        if z1.is_zero() || z2.is_zero() {
            return Err("Z=0 (2-torsion) is not an admissible net column".into());
        }
        let ctx = F2Ctx {
            irr: &curve.irreducible,
            m: curve.m,
        };
        let z1_inv = ctx.inv(&z1);
        Ok(Self {
            curve,
            p,
            q,
            annihilator,
            ctx,
            x1,
            y1,
            z1,
            z1_inv,
            x2,
            y2,
            z2,
            memo: HashMap::new(),
            calls: 0,
        })
    }

    /// Evaluate `W_(a,b)` at a signed arbitrary-width index.
    pub fn w(&mut self, a: &BigInt, b: &BigInt) -> F2mElement {
        if a.is_zero() && b.is_zero() {
            return self.ctx.zero();
        }
        if a.is_negative() && b.is_negative() {
            return self.w(&-a, &-b);
        }
        let key = (a.clone(), b.clone());
        if let Some(value) = self.memo.get(&key) {
            return value.clone();
        }
        self.calls += 1;
        let value = self.eval_uncached(a, b);
        self.memo.insert(key, value.clone());
        value
    }

    fn small_abs(v: &BigInt) -> bool {
        v.abs() <= BigInt::from(4u8)
    }

    fn eval_uncached(&mut self, a: &BigInt, b: &BigInt) -> F2mElement {
        if Self::small_abs(a) && Self::small_abs(b) {
            return self.w_det(a, b);
        }
        let two = BigInt::from(2u8);
        let one = BigInt::one();
        let a_even = (a % &two).is_zero();
        let b_even = (b % &two).is_zero();
        let (ba, bb) = if a_even && b_even {
            (two.clone(), BigInt::zero())
        } else {
            (
                if a_even { BigInt::zero() } else { one.clone() },
                if b_even { BigInt::zero() } else { one.clone() },
            )
        };
        let ua = (a + &ba) / &two;
        let ub = (b + &bb) / &two;
        let wa = (a - &ba) / &two;
        let wb = (b - &bb) / &two;
        let wb_value = if ba == two && bb.is_zero() {
            self.z1.clone()
        } else {
            self.ctx.one()
        };

        let up = self.w(&(&ua + &one), &ub);
        let um = self.w(&(&ua - &one), &ub);
        let wp = self.w(&(&wa + &one), &wb);
        let wm = self.w(&(&wa - &one), &wb);
        let wu = self.w(&ua, &ub);
        let ww = self.w(&wa, &wb);
        let term1 = self.ctx.mul(&self.ctx.mul(&up, &um), &self.ctx.square(&ww));
        let term2 = self.ctx.mul(&self.ctx.mul(&wp, &wm), &self.ctx.square(&wu));
        let numerator = self.ctx.add(&term1, &term2);
        if ba == BigInt::from(2u8) && bb.is_zero() {
            self.ctx.mul(&numerator, &self.z1_inv)
        } else {
            debug_assert_eq!(wb_value, self.ctx.one());
            numerator
        }
    }

    fn basis_functions(u: usize) -> Vec<(usize, bool)> {
        let mut out = Vec::with_capacity(u);
        if u == 0 {
            return out;
        }
        out.push((0, false));
        let mut order = 2usize;
        while out.len() < u {
            if order.is_multiple_of(2) {
                out.push((order / 2, false));
            } else {
                out.push(((order - 3) / 2, true));
            }
            order += 1;
        }
        out
    }

    fn binom_mod2(n: usize, k: usize) -> bool {
        if k > n {
            return false;
        }
        let mut c = 1u128;
        for i in 1..=k {
            c = c * ((n - k + i) as u128) / (i as u128);
        }
        c & 1 == 1
    }

    fn x_power_coeffs(&self, x: &F2mElement, power: usize, m: usize) -> Vec<F2mElement> {
        let mut out = vec![self.ctx.zero(); m];
        if m == 0 {
            return out;
        }
        for h in 0..=((m - 1).min(power)) {
            if !Self::binom_mod2(power, h) {
                continue;
            }
            let mut xp = self.ctx.one();
            for _ in 0..(power - h) {
                xp = self.ctx.mul(&xp, x);
            }
            out[h] = xp;
        }
        out
    }

    /// Formal ordinate coefficients at `eps R` in `w=x-x_R`.
    fn eta_coeffs(
        &self,
        x: &F2mElement,
        y: &F2mElement,
        z: &F2mElement,
        eps_negative: bool,
        m: usize,
    ) -> Vec<F2mElement> {
        let mut b = vec![self.ctx.zero(); m];
        if m == 0 {
            return b;
        }
        b[0] = if eps_negative {
            self.ctx.add(x, y)
        } else {
            y.clone()
        };
        // N(x+w)=(x+w)^3+a(x+w)^2+b.  In characteristic two:
        // N_1=x^2, N_2=x+a, N_3=1; the constant b does not enter h>0.
        let n1 = self.ctx.square(x);
        let n2 = self.ctx.add(x, &self.curve.a);
        let n3 = self.ctx.one();
        let pref = self.ctx.inv(z);
        for h in 1..m {
            let nh = match h {
                1 => n1.clone(),
                2 => n2.clone(),
                3 => n3.clone(),
                _ => self.ctx.zero(),
            };
            let mut inside = self.ctx.add(&nh, &b[h - 1]);
            for j in 1..h {
                inside = self.ctx.add(&inside, &self.ctx.mul(&b[j], &b[h - j]));
            }
            b[h] = self.ctx.mul(&pref, &inside);
        }
        b
    }

    fn w_det(&self, a: &BigInt, b: &BigInt) -> F2mElement {
        if a.is_zero() && b.is_zero() {
            return self.ctx.zero();
        }
        struct Entry<'b> {
            x: &'b F2mElement,
            y: &'b F2mElement,
            z: &'b F2mElement,
            eps_negative: bool,
            m: usize,
        }
        let mut entries = Vec::new();
        if !a.is_zero() {
            entries.push(Entry {
                x: &self.x1,
                y: &self.y1,
                z: &self.z1,
                eps_negative: a.is_negative(),
                m: a.abs().to_usize().expect("small determinant index"),
            });
        }
        if !b.is_zero() {
            entries.push(Entry {
                x: &self.x2,
                y: &self.y2,
                z: &self.z2,
                eps_negative: b.is_negative(),
                m: b.abs().to_usize().expect("small determinant index"),
            });
        }
        let u: usize = entries.iter().map(|e| e.m).sum();
        let basis = Self::basis_functions(u);
        let mut matrix = vec![vec![self.ctx.zero(); u]; u];
        let mut row = 0usize;
        let mut z_factor = self.ctx.one();
        for entry in &entries {
            let eta = self.eta_coeffs(entry.x, entry.y, entry.z, entry.eps_negative, entry.m);
            for h in 0..entry.m {
                for (col, &(power, has_y)) in basis.iter().enumerate() {
                    let xp = self.x_power_coeffs(entry.x, power, entry.m);
                    matrix[row][col] = if has_y {
                        let mut acc = self.ctx.zero();
                        for j in 0..=h {
                            acc = self.ctx.add(&acc, &self.ctx.mul(&xp[h - j], &eta[j]));
                        }
                        acc
                    } else {
                        xp[h].clone()
                    };
                }
                row += 1;
            }
            let hi = entry.m * (entry.m - 1) / 2;
            z_factor = self
                .ctx
                .mul(&z_factor, &self.ctx.pow(entry.z, &BigUint::from(hi)));
        }
        let det = self.determinant(matrix);
        let mut denominator = self.ctx.one();
        for i in 0..entries.len() {
            for j in (i + 1)..entries.len() {
                if entries[i].eps_negative == entries[j].eps_negative {
                    let diff = self.ctx.add(entries[j].x, entries[i].x);
                    denominator = self.ctx.mul(
                        &denominator,
                        &self
                            .ctx
                            .pow(&diff, &BigUint::from(entries[i].m * entries[j].m)),
                    );
                }
            }
        }
        self.ctx
            .mul(&self.ctx.mul(&det, &z_factor), &self.ctx.inv(&denominator))
    }

    fn determinant(&self, mut a: Vec<Vec<F2mElement>>) -> F2mElement {
        let n = a.len();
        let mut det = self.ctx.one();
        for i in 0..n {
            let mut pivot = i;
            while pivot < n && a[pivot][i].is_zero() {
                pivot += 1;
            }
            if pivot == n {
                return self.ctx.zero();
            }
            if pivot != i {
                a.swap(pivot, i);
            }
            let piv = a[i][i].clone();
            det = self.ctx.mul(&det, &piv);
            let inv = self.ctx.inv(&piv);
            for j in (i + 1)..n {
                if a[j][i].is_zero() {
                    continue;
                }
                let factor = self.ctx.mul(&a[j][i], &inv);
                for k in i..n {
                    let term = self.ctx.mul(&factor, &a[i][k]);
                    a[j][k] = self.ctx.add(&a[j][k], &term);
                }
            }
        }
        det
    }

    /// Evaluate `W_v`, its neighbors, and regularized `X_v`.
    pub fn regularized(&mut self, a: &BigInt, b: &BigInt) -> RegularizedValue {
        let one = BigInt::one();
        let w = self.w(a, b);
        let w_plus = self.w(&(a + &one), b);
        let w_minus = self.w(&(a - &one), b);
        let x = self.ctx.add(
            &self.ctx.mul(&self.x1, &self.ctx.square(&w)),
            &self.ctx.mul(&w_plus, &w_minus),
        );
        RegularizedValue {
            w,
            w_plus,
            w_minus,
            x,
        }
    }

    fn exponent_mod_field_order(&self, b: &BigUint) -> BigUint {
        let ell = (b * b - BigUint::one()) >> 1u32;
        let field_order = (BigUint::one() << self.curve.m) - BigUint::one();
        ell % field_order
    }

    /// Regularized `C_(b,v)` for positive odd `b`, without division at zero.
    pub fn quotient(&mut self, b: &BigUint, a: &BigInt, c: &BigInt) -> F2mElement {
        assert!(!b.is_zero() && b.bit(0), "b must be positive odd");
        let regular = self.regularized(a, c);
        if regular.w.is_zero() {
            // b is odd, hence b=1 in characteristic two.
            return self.ctx.pow(&regular.x, &self.exponent_mod_field_order(b));
        }
        let b_int = BigInt::from_biguint(Sign::Plus, b.clone());
        let wbv = self.w(&(&b_int * a), &(&b_int * c));
        self.ctx.mul(&wbv, &self.ctx.inv(&regular.w))
    }

    /// The single-link gate `Omega(v)=C_(M,v) W_(M v+2 e_1)`.
    /// Under the declared annihilator, this is nonzero exactly at a relation.
    pub fn omega(&mut self, a: &BigInt, c: &BigInt) -> F2mElement {
        let quotient = self.quotient(&self.annihilator.clone(), a, c);
        let m = BigInt::from_biguint(Sign::Plus, self.annihilator.clone());
        let last = self.w(&(&m * a + BigInt::from(2u8)), &(&m * c));
        self.ctx.mul(&quotient, &last)
    }

    /// Directly enumerate `sum_{||x||^2=J} Omega(C+val(x),-1)`.
    /// This is a brute-force correctness control, not the analytic evaluator.
    pub fn weighted_sphere_sum(
        &mut self,
        center: &BigInt,
        dim: usize,
        j: u64,
        radix: u64,
        point_limit: usize,
    ) -> Option<F2mElement> {
        let mut sum = self.ctx.zero();
        let minus_one = BigInt::from(-1);
        let ok = for_each_sphere_vector(dim, j, point_limit, |digits| {
            let index = center + value_of_digits(digits, radix);
            let value = self.omega(&index, &minus_one);
            sum = self.ctx.add(&sum, &value);
        });
        if ok {
            Some(sum)
        } else {
            None
        }
    }

    /// Recover a search scalar using only weighted restricted-sphere sums.
    pub fn recover_weighted_witness(
        &mut self,
        center: &BigInt,
        dim: usize,
        j: u64,
        radix: u64,
        point_limit: usize,
    ) -> Option<SphereWitness> {
        let mut center = center.clone();
        let mut dim = dim;
        let mut j = j;
        let mut queries = 0u64;
        let mut point_evaluations = 0u64;
        while dim > 0 {
            let max_digit = isqrt_u64(j) as i64;
            let power = BigInt::from(radix).pow((dim - 1) as u32);
            let mut found = false;
            for digit in -max_digit..=max_digit {
                let square = (digit as u64) * (digit as u64);
                if square > j {
                    continue;
                }
                let next_center = &center + &power * digit;
                queries += 1;
                let sum = self.weighted_sphere_sum(
                    &next_center,
                    dim - 1,
                    j - square,
                    radix,
                    point_limit,
                )?;
                point_evaluations += 1;
                if !sum.is_zero() {
                    center = next_center;
                    j -= square;
                    dim -= 1;
                    found = true;
                    break;
                }
            }
            if !found {
                return None;
            }
        }
        let minus_one = BigInt::from(-1);
        if relation_point(self.curve, &self.p, &self.q, &center, &minus_one)
            != BinaryPoint::Infinity
        {
            return None;
        }
        Some(SphereWitness {
            scalar: center,
            queries,
            point_evaluations,
        })
    }

    /// Independent `x([a]P+[c]Q)`; `None` denotes a relation at infinity.
    pub fn relation_x(&self, a: &BigInt, c: &BigInt) -> Option<F2mElement> {
        match relation_point(self.curve, &self.p, &self.q, a, c) {
            BinaryPoint::Infinity => None,
            BinaryPoint::Affine { x, .. } => Some(x),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_index_calculus;
    use crate::ecc::certicom;

    fn fe(m: u32, value: u64) -> F2mElement {
        F2mElement::from_biguint(&BigUint::from(value), m)
    }

    fn gf16_points(curve: &BinaryCurve) -> Vec<BinaryPoint> {
        let mut points = vec![BinaryPoint::Infinity];
        for x in 0..16u64 {
            for y in 0..16u64 {
                let p = BinaryPoint::Affine {
                    x: fe(4, x),
                    y: fe(4, y),
                };
                if curve.is_on_curve(&p) {
                    points.push(p);
                }
            }
        }
        points
    }

    fn point_order(curve: &BinaryCurve, point: &BinaryPoint) -> u64 {
        for k in 1..=128u64 {
            if scalar_mul(curve, point, &BigUint::from(k)) == BinaryPoint::Infinity {
                return k;
            }
        }
        panic!("small test point order not found")
    }

    fn gf16_fixture() -> (BinaryCurve, BinaryPoint, BinaryPoint, BigUint) {
        // Search the tiny curve family for an admissible odd-order basis pair;
        // a single convenient b need not contain one.
        for a in 0..16u64 {
            for b in 1..16u64 {
                let curve = BinaryCurve {
                    m: 4,
                    irreducible: IrreduciblePoly {
                        degree: 4,
                        low_terms: vec![0, 1],
                    },
                    a: fe(4, a),
                    b: fe(4, b),
                    generator: BinaryPoint::Infinity,
                    order: BigUint::one(),
                    cofactor: BigUint::one(),
                };
                let points = gf16_points(&curve);
                for p in &points {
                    for q in &points {
                        let (px, qx) = match (p, q) {
                            (
                                BinaryPoint::Affine { x: px, .. },
                                BinaryPoint::Affine { x: qx, .. },
                            ) if px != qx && !px.is_zero() && !qx.is_zero() => (px, qx),
                            _ => continue,
                        };
                        let _ = (px, qx);
                        let rp = point_order(&curve, p);
                        let rq = point_order(&curve, q);
                        if rp % 2 == 1 && rq % 2 == 1 {
                            let m = BigUint::from(rp / num_integer::Integer::gcd(&rp, &rq) * rq);
                            return (curve, p.clone(), q.clone(), m);
                        }
                    }
                }
            }
        }
        panic!("no valid odd-order GF(16) basis pair")
    }

    fn assert_wx(net: &mut BinaryNet2, a: &BigInt, b: &BigInt) {
        let regular = net.regularized(a, b);
        match net.relation_x(a, b) {
            None => {
                assert!(regular.w.is_zero(), "relation must give W=0 at ({a},{b})");
                assert!(!regular.x.is_zero(), "regularized X=0 at ({a},{b})");
            }
            Some(xr) => {
                assert!(!regular.w.is_zero(), "off-relation W=0 at ({a},{b})");
                assert_eq!(
                    regular.x,
                    net.ctx.mul(&net.ctx.square(&regular.w), &xr),
                    "X identity at ({a},{b})"
                );
            }
        }
    }

    #[test]
    fn gf16_coordinate_net_regularization_and_gate() {
        let (curve, p, q, m) = gf16_fixture();
        let mut net = BinaryNet2::new(&curve, p.clone(), q.clone(), m.clone()).unwrap();
        assert!(net.regularized(&BigInt::zero(), &BigInt::zero()).x == net.ctx.one());
        for a in -4..=4i64 {
            for b in -4..=4i64 {
                assert_wx(&mut net, &BigInt::from(a), &BigInt::from(b));
                let aa = BigInt::from(a);
                let bb = BigInt::from(b);
                let omega = net.omega(&aa, &bb);
                let relation = net.relation_x(&aa, &bb).is_none();
                assert_eq!(!omega.is_zero(), relation, "Omega support at ({a},{b})");
                for small_b in [1u64, 3, 5] {
                    let c = net.quotient(&BigUint::from(small_b), &aa, &bb);
                    let regular = net.regularized(&aa, &bb);
                    if regular.w.is_zero() {
                        assert!(!c.is_zero());
                    } else {
                        let bi = BigInt::from(small_b);
                        let wbv = net.w(&(&bi * &aa), &(&bi * &bb));
                        assert_eq!(c, net.ctx.mul(&wbv, &net.ctx.inv(&regular.w)));
                    }
                }
                let bc = net.quotient(&BigUint::from(9u8), &aa, &bb);
                let left = net.quotient(&BigUint::from(3u8), &(&aa * 3), &(&bb * 3));
                let right = net.quotient(&BigUint::from(3u8), &aa, &bb);
                assert_eq!(
                    bc,
                    net.ctx.mul(&left, &right),
                    "C multiplicativity at ({a},{b})"
                );
            }
        }

        // In an odd-order subgroup, off-relation x(R_v)=0 cannot occur:
        // x=0 is 2-torsion on this binary model, which an odd annihilator
        // cannot annihilate.  Omega is nevertheless the required weight.

        let candidates = [
            (BigInt::from(2), BigInt::from(1)),
            (BigInt::from(1), BigInt::from(-1)),
            (BigInt::from(1), BigInt::from(2)),
            (BigInt::from(-1), BigInt::from(2)),
            (BigInt::from(3), BigInt::from(1)),
            (BigInt::from(2), BigInt::from(-1)),
        ];
        let mut selected = None;
        for u in &candidates {
            for v in &candidates {
                let up = (&u.0 + &v.0, &u.1 + &v.1);
                let um = (&u.0 - &v.0, &u.1 - &v.1);
                if net.relation_x(&u.0, &u.1).is_some()
                    && net.relation_x(&v.0, &v.1).is_some()
                    && net.relation_x(&up.0, &up.1).is_some()
                    && net.relation_x(&um.0, &um.1).is_some()
                {
                    selected = Some((u.clone(), v.clone()));
                    break;
                }
            }
            if selected.is_some() {
                break;
            }
        }
        let (u, v) = selected.expect("nonrelation Ward fixture");
        let w_uv = net.w(&(&u.0 + &v.0), &(&u.1 + &v.1));
        let w_umv = net.w(&(&u.0 - &v.0), &(&u.1 - &v.1));
        let lhs = net.ctx.mul(&w_uv, &w_umv);
        let xu = net
            .relation_x(&u.0, &u.1)
            .expect("chosen u is not a relation");
        let xv = net
            .relation_x(&v.0, &v.1)
            .expect("chosen v is not a relation");
        let wu = net.w(&u.0, &u.1);
        let wv = net.w(&v.0, &v.1);
        let rhs = net.ctx.mul(
            &net.ctx.add(&xu, &xv),
            &net.ctx.mul(&net.ctx.square(&wu), &net.ctx.square(&wv)),
        );
        assert_eq!(lhs, rhs, "Ward identity (3.5)");
    }

    #[test]
    fn gf16_weighted_sphere_matches_indicator_and_recovers() {
        let (curve, p, _, _) = gf16_fixture();
        let r = point_order(&curve, &p);
        let mut fixture = None;
        for k in 2..r {
            let q = scalar_mul(&curve, &p, &BigUint::from(k));
            if let Ok(net) = BinaryNet2::new(&curve, p.clone(), q.clone(), BigUint::from(r)) {
                fixture = Some((k, q, net));
                break;
            }
        }
        let (k, q, mut net) = fixture.expect("nondegenerate weighted target");
        let j = k * k;
        let sum = net
            .weighted_sphere_sum(&BigInt::zero(), 1, j, 5, 10_000)
            .expect("small weighted sphere");
        assert!(!sum.is_zero());
        let weighted = net
            .recover_weighted_witness(&BigInt::zero(), 1, j, 5, 10_000)
            .expect("weighted witness");
        let indicator = crate::cryptanalysis::zhang_binary_sphere::recover_indicator_witness(
            &curve,
            &p,
            &q,
            &BigInt::zero(),
            1,
            j,
            5,
            10_000,
        )
        .expect("independent indicator witness");
        assert_eq!(weighted.scalar, indicator.scalar);
        assert_eq!(weighted.scalar, BigInt::from(k));
        assert_eq!(scalar_mul(&curve, &p, &BigUint::from(k)), q);
    }

    fn check_public_zeros(curve: BinaryCurve, p: BinaryPoint, q: BinaryPoint) {
        let r = curve.order.clone();
        let mut net = BinaryNet2::new(&curve, p, q, r.clone()).unwrap();
        for (a, b) in [
            (0, 0),
            (1, 0),
            (0, 1),
            (1, 1),
            (2, 0),
            (0, 2),
            (2, 1),
            (1, 2),
        ] {
            assert_wx(&mut net, &BigInt::from(a), &BigInt::from(b));
        }
        let r_big = BigInt::from_biguint(Sign::Plus, r);
        for (a, b) in [
            (r_big.clone(), BigInt::zero()),
            (BigInt::zero(), r_big.clone()),
            (r_big.clone(), r_big.clone()),
        ] {
            assert_wx(&mut net, &a, &b);
            let regular = net.regularized(&a, &b);
            assert!(regular.w.is_zero());
            assert_eq!(
                regular.x,
                net.ctx.add(
                    &net.ctx.zero(),
                    &net.ctx.mul(&regular.w_plus, &regular.w_minus)
                )
            );
            assert!(!net.omega(&a, &b).is_zero());
        }
    }

    #[test]
    fn ecc2k130_public_subgroup_zero_fixtures() {
        let kc = ecc2k130_index_calculus::curve().unwrap();
        let q = ecc2k130_index_calculus::target(&kc).unwrap();
        check_public_zeros(kc.curve.clone(), kc.curve.generator.clone(), q);
    }

    #[test]
    fn ecc2_131_public_subgroup_zero_fixtures() {
        let (curve, q) = certicom::binary_challenge("ECC2-131").unwrap();
        check_public_zeros(curve.clone(), curve.generator.clone(), q);
    }
}
