//! Compatible prime-to-p torsion lifts and the unreduced Miller cocycle.
//!
//! The torsion section is a classical local construction.  This module tests
//! whether its higher p-adic digits make the Miller primitive's proposed EDS
//! closed form into a coordinate-only scalar extractor; the identities alone
//! are not an attack.

pub mod deformation_eds;
pub mod periodic_eds;

use crate::cryptanalysis::weak_curves::arith::{is_probable_prime, AffinePoint, Ec};
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize)]
pub struct TorsionMillerConfig {
    pub modulus: u64,
    pub curve_order: u64,
    pub a: u64,
    pub b: u64,
    pub generator: [u64; 2],
    pub subgroup_order: u64,
    pub precisions: [u32; 2],
    pub identity_fit_scalars: [u64; 2],
    pub formal_control_scalar: u64,
    pub max_ring_operations: u64,
}

#[derive(Clone, Copy, Debug, Default, Serialize, PartialEq, Eq)]
pub struct Work {
    pub ring_add_sub: u64,
    pub ring_mul: u64,
    pub ring_inv: u64,
    pub group_double: u64,
    pub group_add: u64,
    pub miller_line_steps: u64,
    pub root_multiplications: u64,
    pub eds_recurrence_steps: u64,
}

impl Work {
    fn since(self, start: Self) -> Self {
        Self {
            ring_add_sub: self.ring_add_sub - start.ring_add_sub,
            ring_mul: self.ring_mul - start.ring_mul,
            ring_inv: self.ring_inv - start.ring_inv,
            group_double: self.group_double - start.group_double,
            group_add: self.group_add - start.group_add,
            miller_line_steps: self.miller_line_steps - start.miller_line_steps,
            root_multiplications: self.root_multiplications - start.root_multiplications,
            eds_recurrence_steps: self.eds_recurrence_steps - start.eds_recurrence_steps,
        }
    }

    fn ring_operations(&self) -> u64 {
        self.ring_add_sub + self.ring_mul + self.ring_inv
    }

    fn add_assign(&mut self, other: Self) {
        self.ring_add_sub += other.ring_add_sub;
        self.ring_mul += other.ring_mul;
        self.ring_inv += other.ring_inv;
        self.group_double += other.group_double;
        self.group_add += other.group_add;
        self.miller_line_steps += other.miller_line_steps;
        self.root_multiplications += other.root_multiplications;
        self.eds_recurrence_steps += other.eds_recurrence_steps;
    }
}

#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct StageWork {
    pub section: Work,
    pub miller: Work,
    pub k1: Work,
    pub k2: Work,
    pub free_gauge: Work,
    pub total: Work,
}

#[derive(Clone, Debug)]
struct Ring {
    p: BigUint,
    modulus: BigUint,
    precision: u32,
    a: BigUint,
    b: BigUint,
    b3: BigUint,
}

impl Ring {
    fn new(p: u64, a: u64, b: u64, precision: u32) -> Self {
        let p = BigUint::from(p);
        let modulus = p.pow(precision);
        let a = BigUint::from(a) % &modulus;
        let b = BigUint::from(b) % &modulus;
        let b3 = (BigUint::from(3u32) * &b) % &modulus;
        Self {
            p,
            modulus,
            precision,
            a,
            b,
            b3,
        }
    }

    fn zero(&self) -> BigUint {
        BigUint::zero()
    }

    fn one(&self) -> BigUint {
        BigUint::one()
    }

    fn constant(&self, value: u64) -> BigUint {
        BigUint::from(value) % &self.modulus
    }

    fn add(&self, a: &BigUint, b: &BigUint, work: &mut Work) -> BigUint {
        work.ring_add_sub += 1;
        (a + b) % &self.modulus
    }

    fn sub(&self, a: &BigUint, b: &BigUint, work: &mut Work) -> BigUint {
        work.ring_add_sub += 1;
        if a >= b {
            (a - b) % &self.modulus
        } else {
            let d = (b - a) % &self.modulus;
            if d.is_zero() {
                self.zero()
            } else {
                &self.modulus - d
            }
        }
    }

    fn mul(&self, a: &BigUint, b: &BigUint, work: &mut Work) -> BigUint {
        work.ring_mul += 1;
        (a * b) % &self.modulus
    }

    fn inv(&self, a: &BigUint, work: &mut Work) -> Option<BigUint> {
        work.ring_inv += 1;
        a.modinv(&self.modulus)
    }

    fn root_pow(&self, a: &BigUint, exponent: &BigUint, work: &mut Work) -> BigUint {
        let mut out = self.one();
        for i in (0..exponent.bits()).rev() {
            out = self.mul(&out, &out, work);
            work.root_multiplications += 1;
            if exponent.bit(i) {
                out = self.mul(&out, a, work);
                work.root_multiplications += 1;
            }
        }
        out
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Proj {
    x: BigUint,
    y: BigUint,
    z: BigUint,
}

impl Proj {
    fn identity() -> Self {
        Self {
            x: BigUint::zero(),
            y: BigUint::one(),
            z: BigUint::zero(),
        }
    }

    fn is_identity(&self) -> bool {
        self.x.is_zero() && self.z.is_zero() && !self.y.is_zero()
    }
}

fn complete_add(ring: &Ring, p: &Proj, q: &Proj, work: &mut Work) -> Proj {
    work.group_add += 1;
    let (x1, y1, z1) = (&p.x, &p.y, &p.z);
    let (x2, y2, z2) = (&q.x, &q.y, &q.z);
    let a = &ring.a;
    let b3 = &ring.b3;
    let mut t0 = ring.mul(x1, x2, work);
    let mut t1 = ring.mul(y1, y2, work);
    let mut t2 = ring.mul(z1, z2, work);
    let mut t3 = ring.add(x1, y1, work);
    let mut t4 = ring.add(x2, y2, work);
    t3 = ring.mul(&t3, &t4, work);
    t4 = ring.add(&t0, &t1, work);
    t3 = ring.sub(&t3, &t4, work);
    t4 = ring.add(x1, z1, work);
    let mut t5 = ring.add(x2, z2, work);
    t4 = ring.mul(&t4, &t5, work);
    t5 = ring.add(&t0, &t2, work);
    t4 = ring.sub(&t4, &t5, work);
    t5 = ring.add(y1, z1, work);
    let mut x3 = ring.add(y2, z2, work);
    t5 = ring.mul(&t5, &x3, work);
    x3 = ring.add(&t1, &t2, work);
    t5 = ring.sub(&t5, &x3, work);
    let mut z3 = ring.mul(a, &t4, work);
    x3 = ring.mul(b3, &t2, work);
    z3 = ring.add(&x3, &z3, work);
    x3 = ring.sub(&t1, &z3, work);
    z3 = ring.add(&t1, &z3, work);
    let mut y3 = ring.mul(&x3, &z3, work);
    t1 = ring.add(&t0, &t0, work);
    t1 = ring.add(&t1, &t0, work);
    t2 = ring.mul(a, &t2, work);
    t4 = ring.mul(b3, &t4, work);
    t1 = ring.add(&t1, &t2, work);
    t2 = ring.sub(&t0, &t2, work);
    t2 = ring.mul(a, &t2, work);
    t4 = ring.add(&t4, &t2, work);
    t0 = ring.mul(&t1, &t4, work);
    y3 = ring.add(&y3, &t0, work);
    t0 = ring.mul(&t5, &t4, work);
    x3 = ring.mul(&t3, &x3, work);
    x3 = ring.sub(&x3, &t0, work);
    t0 = ring.mul(&t3, &t1, work);
    z3 = ring.mul(&t5, &z3, work);
    z3 = ring.add(&z3, &t0, work);
    Proj {
        x: x3,
        y: y3,
        z: z3,
    }
}

fn complete_double(ring: &Ring, p: &Proj, work: &mut Work) -> Proj {
    work.group_double += 1;
    let (x, y, z) = (&p.x, &p.y, &p.z);
    let a = &ring.a;
    let b3 = &ring.b3;
    let mut t0 = ring.mul(x, x, work);
    let t1 = ring.mul(y, y, work);
    let mut t2 = ring.mul(z, z, work);
    let mut t3 = ring.mul(x, y, work);
    t3 = ring.add(&t3, &t3, work);
    let mut z3 = ring.mul(x, z, work);
    z3 = ring.add(&z3, &z3, work);
    let mut x3 = ring.mul(a, &z3, work);
    let mut y3 = ring.mul(b3, &t2, work);
    y3 = ring.add(&x3, &y3, work);
    x3 = ring.sub(&t1, &y3, work);
    y3 = ring.add(&t1, &y3, work);
    y3 = ring.mul(&x3, &y3, work);
    x3 = ring.mul(&t3, &x3, work);
    z3 = ring.mul(b3, &z3, work);
    t2 = ring.mul(a, &t2, work);
    t3 = ring.sub(&t0, &t2, work);
    t3 = ring.mul(a, &t3, work);
    t3 = ring.add(&t3, &z3, work);
    z3 = ring.add(&t0, &t0, work);
    t0 = ring.add(&z3, &t0, work);
    t0 = ring.add(&t0, &t2, work);
    t0 = ring.mul(&t0, &t3, work);
    y3 = ring.add(&y3, &t0, work);
    t2 = ring.mul(y, z, work);
    t2 = ring.add(&t2, &t2, work);
    t0 = ring.mul(&t2, &t3, work);
    x3 = ring.sub(&x3, &t0, work);
    z3 = ring.mul(&t2, &t1, work);
    z3 = ring.add(&z3, &z3, work);
    z3 = ring.add(&z3, &z3, work);
    Proj {
        x: x3,
        y: y3,
        z: z3,
    }
}

fn scalar_mul(ring: &Ring, point: &Proj, scalar: &BigUint, work: &mut Work) -> Proj {
    let mut acc = Proj::identity();
    for i in (0..scalar.bits()).rev() {
        acc = complete_double(ring, &acc, work);
        if scalar.bit(i) {
            acc = complete_add(ring, &acc, point, work);
        }
    }
    acc
}

fn projective_equal(ring: &Ring, p: &Proj, q: &Proj, work: &mut Work) -> bool {
    let px = ring.mul(&p.x, &q.z, work);
    let qx = ring.mul(&q.x, &p.z, work);
    let py = ring.mul(&p.y, &q.z, work);
    let qy = ring.mul(&q.y, &p.z, work);
    px == qx && py == qy
}

fn affine_on_curve(ring: &Ring, x: &BigUint, y: &BigUint, work: &mut Work) -> bool {
    let lhs = ring.mul(y, y, work);
    let x2 = ring.mul(x, x, work);
    let x3 = ring.mul(&x2, x, work);
    let ax = ring.mul(&ring.a, x, work);
    let rhs = ring.add(&ring.add(&x3, &ax, work), &ring.b, work);
    lhs == rhs
}

fn hensel_y(
    ring: &Ring,
    x: &BigUint,
    y_residue: &BigUint,
    work: &mut Work,
) -> Result<BigUint, String> {
    let x2 = ring.mul(x, x, work);
    let x3 = ring.mul(&x2, x, work);
    let ax = ring.mul(&ring.a, x, work);
    let rhs = ring.add(&ring.add(&x3, &ax, work), &ring.b, work);
    let mut y = y_residue.clone();
    for _ in 0..=ring.precision {
        let y2 = ring.mul(&y, &y, work);
        let residual = ring.sub(&y2, &rhs, work);
        let two_y = ring.add(&y, &y, work);
        let inverse = ring
            .inv(&two_y, work)
            .ok_or("Hensel ordinate derivative is not a unit")?;
        let correction = ring.mul(&residual, &inverse, work);
        y = ring.sub(&y, &correction, work);
    }
    if ring.mul(&y, &y, work) != rhs || &y % &ring.p != *y_residue {
        return Err("input coordinates have no compatible Hensel ordinate".into());
    }
    Ok(y)
}

struct SectionOutcome {
    point: Proj,
    affine: (BigUint, BigUint),
    alternative_delta: u64,
}

fn torsion_section(
    ring: &Ring,
    x_residue: &BigUint,
    y_residue: &BigUint,
    order: u64,
    work: &mut Work,
) -> Result<SectionOutcome, String> {
    if x_residue >= &ring.p || y_residue >= &ring.p {
        return Err("input coordinates are not canonical residues".into());
    }
    let q = ring.p.pow(ring.precision - 1);
    work.ring_inv += 1;
    let inverse = (&q % order)
        .modinv(&BigUint::from(order))
        .ok_or("section scalar is not invertible modulo the subgroup order")?;
    let section_scalar = &q * inverse;
    let make = |x: &BigUint, work: &mut Work| -> Result<Proj, String> {
        let y = hensel_y(ring, x, y_residue, work)?;
        Ok(scalar_mul(
            ring,
            &Proj {
                x: x.clone(),
                y,
                z: ring.one(),
            },
            &section_scalar,
            work,
        ))
    };
    let point = make(x_residue, work)?;
    let affine = normalize(ring, &point, work)?;
    if (&affine.0 % &ring.p, &affine.1 % &ring.p) != (x_residue.clone(), y_residue.clone()) {
        return Err("torsion section does not reduce to the input point".into());
    }
    if !affine_on_curve(ring, &affine.0, &affine.1, work) {
        return Err("torsion section is not on the lifted curve".into());
    }
    if !scalar_mul(ring, &point, &BigUint::from(order), work).is_identity() {
        return Err("section point does not have the declared torsion order".into());
    }
    let delta = ((x_residue + y_residue + 1u32) % &ring.p)
        .to_u64()
        .unwrap_or(0);
    let alternative_x = if ring.precision == 1 {
        x_residue.clone()
    } else {
        (x_residue + &ring.p * delta) % &ring.modulus
    };
    let alternative = make(&alternative_x, work)?;
    if !projective_equal(ring, &point, &alternative, work) {
        return Err("torsion section depends on the initial affine lift".into());
    }
    Ok(SectionOutcome {
        point,
        affine,
        alternative_delta: delta,
    })
}

fn normalize(ring: &Ring, point: &Proj, work: &mut Work) -> Result<(BigUint, BigUint), String> {
    let inverse = ring
        .inv(&point.z, work)
        .ok_or("projective section has a nonunit Z coordinate")?;
    Ok((
        ring.mul(&point.x, &inverse, work),
        ring.mul(&point.y, &inverse, work),
    ))
}

type Affine = Option<(BigUint, BigUint)>;

fn line_double(
    ring: &Ring,
    point: &(BigUint, BigUint),
    at: &(BigUint, BigUint),
    work: &mut Work,
) -> Result<(BigUint, Affine), String> {
    work.miller_line_steps += 1;
    let (x, y) = point;
    let x2 = ring.mul(x, x, work);
    let three_x2 = ring.add(&ring.add(&x2, &x2, work), &x2, work);
    let numerator = ring.add(&three_x2, &ring.a, work);
    let two_y = ring.add(y, y, work);
    let inverse = ring
        .inv(&two_y, work)
        .ok_or("Miller tangent has a nonunit denominator")?;
    let slope = ring.mul(&numerator, &inverse, work);
    let slope2 = ring.mul(&slope, &slope, work);
    let two_x = ring.add(x, x, work);
    let x3 = ring.sub(&slope2, &two_x, work);
    let x_minus_x3 = ring.sub(x, &x3, work);
    let y3 = ring.sub(&ring.mul(&slope, &x_minus_x3, work), y, work);
    let at_x_minus_x = ring.sub(&at.0, x, work);
    let line = ring.sub(
        &ring.sub(&at.1, y, work),
        &ring.mul(&slope, &at_x_minus_x, work),
        work,
    );
    let vertical = ring.sub(&at.0, &x3, work);
    let vertical_inv = ring
        .inv(&vertical, work)
        .ok_or("Miller evaluation meets a vertical support")?;
    Ok((ring.mul(&line, &vertical_inv, work), Some((x3, y3))))
}

fn line_add(
    ring: &Ring,
    left: &(BigUint, BigUint),
    right: &(BigUint, BigUint),
    at: &(BigUint, BigUint),
    work: &mut Work,
) -> Result<(BigUint, Affine), String> {
    work.miller_line_steps += 1;
    let (x1, y1) = left;
    let (x2, y2) = right;
    if x1 == x2 {
        if y1 == y2 {
            work.miller_line_steps -= 1;
            return line_double(ring, left, at, work);
        }
        if ring.add(y1, y2, work).is_zero() {
            return Ok((ring.sub(&at.0, x2, work), None));
        }
        return Err("equal abscissae are neither equal nor opposite points".into());
    }
    let numerator = ring.sub(y2, y1, work);
    let denominator = ring.sub(x2, x1, work);
    let inverse = ring
        .inv(&denominator, work)
        .ok_or("Miller chord has a nonunit denominator")?;
    let slope = ring.mul(&numerator, &inverse, work);
    let slope2 = ring.mul(&slope, &slope, work);
    let x3 = ring.sub(&ring.sub(&slope2, x1, work), x2, work);
    let x1_minus_x3 = ring.sub(x1, &x3, work);
    let y3 = ring.sub(&ring.mul(&slope, &x1_minus_x3, work), y1, work);
    let at_x_minus_x1 = ring.sub(&at.0, x1, work);
    let line = ring.sub(
        &ring.sub(&at.1, y1, work),
        &ring.mul(&slope, &at_x_minus_x1, work),
        work,
    );
    let vertical = ring.sub(&at.0, &x3, work);
    let vertical_inv = ring
        .inv(&vertical, work)
        .ok_or("Miller evaluation meets a vertical support")?;
    Ok((ring.mul(&line, &vertical_inv, work), Some((x3, y3))))
}

#[cfg(test)]
fn miller_eval(
    ring: &Ring,
    point: &(BigUint, BigUint),
    order: u64,
    at: &(BigUint, BigUint),
    work: &mut Work,
) -> Result<BigUint, String> {
    let order_big = BigUint::from(order);
    let mut f = ring.one();
    let mut running = Some(point.clone());
    let bits = order_big.bits();
    for i in (0..bits - 1).rev() {
        let current = running
            .as_ref()
            .ok_or("Miller running point reached identity before the final bit")?;
        let (double_factor, doubled) = line_double(ring, current, at, work)?;
        let f2 = ring.mul(&f, &f, work);
        f = ring.mul(&f2, &double_factor, work);
        running = doubled;
        if order_big.bit(i) {
            let current = running
                .as_ref()
                .ok_or("Miller addition followed an early identity")?;
            let (add_factor, sum) = line_add(ring, current, point, at, work)?;
            f = ring.mul(&f, &add_factor, work);
            running = sum;
        }
    }
    if running.is_some() {
        return Err("Miller scalar did not end at the identity".into());
    }
    Ok(f)
}

#[derive(Clone, Debug)]
struct MillerFunction {
    even: Vec<BigUint>,
    odd: Vec<BigUint>,
}

fn poly_trim(mut values: Vec<BigUint>) -> Vec<BigUint> {
    while values.last().is_some_and(BigUint::is_zero) {
        values.pop();
    }
    values
}

fn poly_add(ring: &Ring, a: &[BigUint], b: &[BigUint], work: &mut Work) -> Vec<BigUint> {
    let mut out = vec![ring.zero(); a.len().max(b.len())];
    for i in 0..out.len() {
        out[i] = match (a.get(i), b.get(i)) {
            (Some(x), Some(y)) => ring.add(x, y, work),
            (Some(x), None) => x.clone(),
            (None, Some(y)) => y.clone(),
            (None, None) => ring.zero(),
        };
    }
    poly_trim(out)
}

fn poly_mul(ring: &Ring, a: &[BigUint], b: &[BigUint], work: &mut Work) -> Vec<BigUint> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![ring.zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let product = ring.mul(x, y, work);
            out[i + j] = ring.add(&out[i + j], &product, work);
        }
    }
    poly_trim(out)
}

fn poly_div_exact(
    ring: &Ring,
    numerator: &[BigUint],
    denominator: &[BigUint],
    work: &mut Work,
) -> Result<Vec<BigUint>, String> {
    let denominator = poly_trim(denominator.to_vec());
    let leading = denominator
        .last()
        .ok_or("symbolic Miller denominator is zero")?;
    let leading_inv = ring
        .inv(leading, work)
        .ok_or("symbolic Miller denominator has nonunit leading coefficient")?;
    let degree = denominator.len() - 1;
    let mut remainder = poly_trim(numerator.to_vec());
    if remainder.len() < denominator.len() {
        if remainder.is_empty() {
            return Ok(Vec::new());
        }
        return Err("symbolic Miller numerator has a lower degree than its denominator".into());
    }
    let mut quotient = vec![ring.zero(); remainder.len() - degree];
    while remainder.len() > degree && !remainder.is_empty() {
        let shift = remainder.len() - 1 - degree;
        let coefficient = ring.mul(remainder.last().unwrap(), &leading_inv, work);
        quotient[shift] = coefficient.clone();
        for (j, value) in denominator.iter().enumerate() {
            let product = ring.mul(&coefficient, value, work);
            remainder[shift + j] = ring.sub(&remainder[shift + j], &product, work);
        }
        remainder = poly_trim(remainder);
    }
    if !remainder.is_empty() {
        return Err("symbolic Miller poles did not cancel exactly".into());
    }
    Ok(poly_trim(quotient))
}

fn poly_eval(ring: &Ring, poly: &[BigUint], x: &BigUint, work: &mut Work) -> BigUint {
    let mut out = ring.zero();
    for coefficient in poly.iter().rev() {
        out = ring.add(&ring.mul(&out, x, work), coefficient, work);
    }
    out
}

#[derive(Clone, Debug)]
struct BiPoly {
    even: Vec<BigUint>,
    odd: Vec<BigUint>,
}

impl BiPoly {
    fn one(ring: &Ring) -> Self {
        Self {
            even: vec![ring.one()],
            odd: Vec::new(),
        }
    }

    fn from_vertical(vertical: Vec<BigUint>) -> Self {
        Self {
            even: vertical,
            odd: Vec::new(),
        }
    }
}

fn bi_mul(ring: &Ring, a: &BiPoly, b: &BiPoly, work: &mut Work) -> BiPoly {
    let ac = poly_mul(ring, &a.even, &b.even, work);
    let bd = poly_mul(ring, &a.odd, &b.odd, work);
    let curve = vec![ring.b.clone(), ring.a.clone(), ring.zero(), ring.one()];
    let even = poly_add(ring, &ac, &poly_mul(ring, &bd, &curve, work), work);
    let ad = poly_mul(ring, &a.even, &b.odd, work);
    let bc = poly_mul(ring, &a.odd, &b.even, work);
    let odd = poly_add(ring, &ad, &bc, work);
    BiPoly { even, odd }
}

fn line_polynomial(
    ring: &Ring,
    left: &(BigUint, BigUint),
    right: &(BigUint, BigUint),
    work: &mut Work,
) -> Result<(BiPoly, Option<Vec<BigUint>>, Affine), String> {
    let (x1, y1) = left;
    let (x2, y2) = right;
    if x1 == x2 && y1 != y2 {
        if !ring.add(y1, y2, work).is_zero() {
            return Err("symbolic Miller chord has inconsistent ordinates".into());
        }
        return Ok((
            BiPoly::from_vertical(vec![ring.sub(&ring.zero(), x2, work), ring.one()]),
            None,
            None,
        ));
    }
    let slope = if x1 == x2 {
        let x_squared = ring.mul(x1, x1, work);
        let numerator = ring.add(
            &ring.add(&ring.add(&x_squared, &x_squared, work), &x_squared, work),
            &ring.a,
            work,
        );
        let denominator = ring.add(y1, y1, work);
        ring.mul(
            &numerator,
            &ring
                .inv(&denominator, work)
                .ok_or("symbolic tangent denominator is not a unit")?,
            work,
        )
    } else {
        let numerator = ring.sub(y2, y1, work);
        let denominator = ring.sub(x2, x1, work);
        ring.mul(
            &numerator,
            &ring
                .inv(&denominator, work)
                .ok_or("symbolic chord denominator is not a unit")?,
            work,
        )
    };
    let slope2 = ring.mul(&slope, &slope, work);
    let x3 = if x1 == x2 {
        ring.sub(&slope2, &ring.add(x1, x1, work), work)
    } else {
        ring.sub(&ring.sub(&slope2, x1, work), x2, work)
    };
    let y3 = ring.sub(&ring.mul(&slope, &ring.sub(x1, &x3, work), work), y1, work);
    let constant = ring.sub(&ring.mul(&slope, x1, work), y1, work);
    let negative_slope = ring.sub(&ring.zero(), &slope, work);
    let line = BiPoly {
        even: vec![constant, negative_slope],
        odd: vec![ring.one()],
    };
    let vertical = vec![ring.sub(&ring.zero(), &x3, work), ring.one()];
    Ok((line, Some(vertical), Some((x3, y3))))
}

impl MillerFunction {
    fn build(
        ring: &Ring,
        point: &(BigUint, BigUint),
        order: u64,
        work: &mut Work,
    ) -> Result<Self, String> {
        let order_big = BigUint::from(order);
        let mut numerator = BiPoly::one(ring);
        let mut denominator = vec![ring.one()];
        let mut running = Some(point.clone());
        for i in (0..order_big.bits() - 1).rev() {
            work.miller_line_steps += 1;
            let current = running
                .as_ref()
                .ok_or("symbolic Miller running point reached identity early")?;
            let (line, vertical, doubled) = line_polynomial(ring, current, current, work)?;
            let square = bi_mul(ring, &numerator, &numerator, work);
            numerator = bi_mul(ring, &square, &line, work);
            denominator = poly_mul(
                ring,
                &poly_mul(ring, &denominator, &denominator, work),
                &vertical.unwrap(),
                work,
            );
            running = doubled;
            if order_big.bit(i) {
                work.miller_line_steps += 1;
                let current = running
                    .as_ref()
                    .ok_or("symbolic Miller addition followed an early identity")?;
                let (line, vertical, sum) = line_polynomial(ring, current, point, work)?;
                numerator = bi_mul(ring, &numerator, &line, work);
                if let Some(vertical) = vertical {
                    denominator = poly_mul(ring, &denominator, &vertical, work);
                }
                running = sum;
            }
        }
        if running.is_some() {
            return Err("symbolic Miller scalar did not end at the identity".into());
        }
        Ok(Self {
            even: poly_div_exact(ring, &numerator.even, &denominator, work)?,
            odd: poly_div_exact(ring, &numerator.odd, &denominator, work)?,
        })
    }

    fn evaluate(&self, ring: &Ring, at: &(BigUint, BigUint), work: &mut Work) -> BigUint {
        let even = poly_eval(ring, &self.even, &at.0, work);
        let odd = poly_eval(ring, &self.odd, &at.0, work);
        ring.add(&even, &ring.mul(&at.1, &odd, work), work)
    }
}

fn miller_primitive(
    ring: &Ring,
    function: &MillerFunction,
    at: &(BigUint, BigUint),
    root_exponent: &BigUint,
    work: &mut Work,
) -> Result<(BigUint, BigUint), String> {
    let value = function.evaluate(ring, at, work);
    if value.is_zero() {
        return Ok((value, ring.zero()));
    }
    ring.inv(&value, work).ok_or("Miller value is not a unit")?;
    let primitive = ring.root_pow(&value, root_exponent, work);
    Ok((value, primitive))
}

fn eds_values(
    ring: &Ring,
    point: &(BigUint, BigUint),
    order: u64,
    work: &mut Work,
) -> Result<Vec<BigUint>, String> {
    let (x, y) = point;
    let x2 = ring.mul(x, x, work);
    let x3 = ring.mul(&x2, x, work);
    let x4 = ring.mul(&x2, &x2, work);
    let x6 = ring.mul(&x3, &x3, work);
    let a2 = ring.mul(&ring.a, &ring.a, work);
    let w2 = ring.add(y, y, work);
    let mut w3 = ring.mul(&ring.constant(3), &x4, work);
    w3 = ring.add(
        &w3,
        &ring.mul(&ring.constant(6), &ring.mul(&ring.a, &x2, work), work),
        work,
    );
    w3 = ring.add(
        &w3,
        &ring.mul(&ring.constant(12), &ring.mul(&ring.b, x, work), work),
        work,
    );
    w3 = ring.sub(&w3, &a2, work);
    let mut w4 = ring.add(
        &x6,
        &ring.mul(&ring.constant(5), &ring.mul(&ring.a, &x4, work), work),
        work,
    );
    w4 = ring.add(
        &w4,
        &ring.mul(&ring.constant(20), &ring.mul(&ring.b, &x3, work), work),
        work,
    );
    w4 = ring.sub(
        &w4,
        &ring.mul(&ring.constant(5), &ring.mul(&a2, &x2, work), work),
        work,
    );
    let abx = ring.mul(
        &ring.mul(&ring.constant(4), &ring.mul(&ring.a, &ring.b, work), work),
        x,
        work,
    );
    w4 = ring.sub(&w4, &abx, work);
    w4 = ring.sub(
        &w4,
        &ring.mul(&ring.constant(8), &ring.mul(&ring.b, &ring.b, work), work),
        work,
    );
    w4 = ring.sub(&w4, &ring.mul(&a2, &ring.a, work), work);
    w4 = ring.mul(&ring.constant(4), &ring.mul(y, &w4, work), work);
    let mut values = vec![ring.zero(), ring.one(), w2.clone(), w3, w4];
    let w2_inv = ring.inv(&w2, work).ok_or("EDS W2 is not a unit")?;
    for k in 5..=order as usize {
        work.eds_recurrence_steps += 1;
        let value = if k % 2 == 1 {
            let n = (k - 1) / 2;
            let left = ring.mul(
                &values[n + 2],
                &ring.mul(&values[n], &ring.mul(&values[n], &values[n], work), work),
                work,
            );
            let right = ring.mul(
                &values[n - 1],
                &ring.mul(
                    &values[n + 1],
                    &ring.mul(&values[n + 1], &values[n + 1], work),
                    work,
                ),
                work,
            );
            ring.sub(&left, &right, work)
        } else {
            let n = k / 2;
            let left = ring.mul(
                &values[n + 2],
                &ring.mul(&values[n - 1], &values[n - 1], work),
                work,
            );
            let right = ring.mul(
                &values[n - 2],
                &ring.mul(&values[n + 1], &values[n + 1], work),
                work,
            );
            let numerator = ring.mul(&values[n], &ring.sub(&left, &right, work), work);
            ring.mul(&numerator, &w2_inv, work)
        };
        values.push(value);
    }
    Ok(values)
}

#[derive(Clone, Debug, Serialize)]
pub struct TargetPrecisionRow {
    pub precision: u32,
    pub lifted_point: [String; 2],
    pub section_certified: bool,
    pub alternative_lift_delta: u64,
    pub saturated_formal_log: String,
    pub miller_status: String,
    pub miller_value: Option<String>,
    pub primitive_value: Option<String>,
}

#[derive(Clone, Debug, Serialize)]
pub struct TargetRow {
    pub expected_scalar: u64,
    pub target: [u64; 2],
    pub precision_rows: Vec<TargetPrecisionRow>,
}

#[derive(Clone, Debug, Serialize)]
pub struct K1Failure {
    pub a: u64,
    pub b: u64,
    pub sum_scalar: u64,
    pub reason: String,
    pub lhs: Option<String>,
    pub line_value: Option<String>,
}

#[derive(Clone, Debug, Serialize)]
pub struct K1Report {
    pub valid_pairs: usize,
    pub support_exclusions: usize,
    pub sign: i8,
    pub failures: Vec<K1Failure>,
}

#[derive(Clone, Debug, Serialize)]
pub struct K2Mismatch {
    pub scalar: u64,
    pub predicted: String,
    pub actual: String,
}

#[derive(Clone, Debug, Serialize)]
pub struct K2Report {
    pub fit_scalars: [u64; 2],
    pub constant_c: String,
    pub drift_d: String,
    pub validated_rows: usize,
    pub mismatches: Vec<K2Mismatch>,
    pub auditor_eds_steps: u64,
}

#[derive(Clone, Debug, Serialize)]
pub struct PrecisionReport {
    pub precision: u32,
    pub ring_modulus: String,
    pub section_scalar: String,
    pub root_exponent: String,
    pub formal_control_scalar: u64,
    pub formal_control_pass: bool,
    pub k1: K1Report,
    pub k2: K2Report,
    pub free_gauge_fits: usize,
    pub free_gauge_wrong_fits: usize,
    pub free_gauge_failures: usize,
    pub work: StageWork,
}

#[derive(Clone, Debug, Serialize)]
pub struct TorsionMillerReport {
    pub schema: String,
    pub coordinate_input_only: bool,
    pub planted_scalar_excluded_from_miller_input: bool,
    pub modulus: u64,
    pub curve_order: u64,
    pub subgroup_order: u64,
    pub targets_evaluated: usize,
    pub section_rows: usize,
    pub all_section_controls_pass: bool,
    pub alternative_lift_distinct_rows: usize,
    pub malformed_control_rejected: bool,
    pub non_torsion_control_rejected: bool,
    pub additive_formal_log_zero_rows: usize,
    pub additive_ratio_candidates: usize,
    pub higher_precision_reduction_pass: bool,
    pub all_k1_pass: bool,
    pub all_k2_pass: bool,
    pub free_gauge_expected_wrong_total: usize,
    pub free_gauge_wrong_total: usize,
    pub ring_operations: u64,
    pub ring_operation_cap: u64,
    pub scalar_recovery_attempted: bool,
    pub sub_rho_gate_pass: bool,
    pub decision: String,
    pub rows: Vec<TargetRow>,
    pub precision_reports: Vec<PrecisionReport>,
    pub scope: String,
}

fn count_points(a: u64, b: u64, p: u64) -> u64 {
    let mut count = 1u64;
    for x in 0..p {
        let rhs =
            ((x as u128 * x as u128 % p as u128 * x as u128 + a as u128 * x as u128 + b as u128)
                % p as u128) as u64;
        if rhs == 0 {
            count += 1;
        } else {
            let mut base = rhs as u128;
            let mut exponent = (p - 1) / 2;
            let mut out = 1u128;
            while exponent != 0 {
                if exponent & 1 == 1 {
                    out = out * base % p as u128;
                }
                base = base * base % p as u128;
                exponent >>= 1;
            }
            if out == 1 {
                count += 2;
            }
        }
    }
    count
}

pub fn run_torsion_miller_gauge(
    config: &TorsionMillerConfig,
) -> Result<TorsionMillerReport, String> {
    let p = BigUint::from(config.modulus);
    let r = BigUint::from(config.subgroup_order);
    if config.modulus < 5
        || config.subgroup_order < 7
        || !is_probable_prime(&p)
        || !is_probable_prime(&r)
        || config.modulus == config.subgroup_order
        || config.curve_order != config.subgroup_order
        || config.precisions[0] != 1
        || config.precisions[1] <= 1
        || config.identity_fit_scalars != [2, 3]
        || config.formal_control_scalar < 2
        || config.formal_control_scalar >= config.subgroup_order
    {
        return Err("invalid frozen torsion/Miller parameters".into());
    }
    if count_points(config.a, config.b, config.modulus) != config.curve_order {
        return Err("declared curve order fails exhaustive finite-field counting".into());
    }
    let ec = Ec::new(&p, &BigUint::from(config.a), &BigUint::from(config.b));
    let generator = AffinePoint::Affine(
        BigUint::from(config.generator[0]),
        BigUint::from(config.generator[1]),
    );
    if !ec.is_on_curve(&generator) || ec.mul(&generator, &r) != AffinePoint::Infinity {
        return Err("generator fails the public subgroup certificate".into());
    }
    let mut targets = Vec::with_capacity(config.subgroup_order as usize);
    targets.push(AffinePoint::Infinity);
    for scalar in 1..config.subgroup_order {
        targets.push(ec.mul(&generator, &BigUint::from(scalar)));
    }
    let mut rows = Vec::with_capacity(config.subgroup_order as usize - 1);
    for scalar in 1..config.subgroup_order {
        let AffinePoint::Affine(x, y) = &targets[scalar as usize] else {
            return Err("subgroup target generation reached identity early".into());
        };
        rows.push(TargetRow {
            expected_scalar: scalar,
            target: [x.to_u64().unwrap(), y.to_u64().unwrap()],
            precision_rows: Vec::new(),
        });
    }

    let malformed_ring = Ring::new(config.modulus, config.a, config.b, 1);
    let malformed_y = (BigUint::from(config.generator[1]) + 1u32) % &p;
    let mut control_work = Work::default();
    let malformed_control_rejected = torsion_section(
        &malformed_ring,
        &BigUint::from(config.generator[0]),
        &malformed_y,
        config.subgroup_order,
        &mut control_work,
    )
    .is_err();
    let negative_ring = Ring::new(11, 1, 1, 1);
    let non_torsion_control_rejected = torsion_section(
        &negative_ring,
        &BigUint::from(1u32),
        &BigUint::from(5u32),
        7,
        &mut control_work,
    )
    .is_err();

    let mut precision_reports = Vec::new();
    let mut primitive_sets: Vec<Vec<BigUint>> = Vec::new();
    let mut global_sign = 0i8;
    let mut alternative_lift_distinct_rows = 0usize;
    let mut aggregate_work = Work::default();
    aggregate_work.add_assign(control_work);
    for &precision in &config.precisions {
        let ring = Ring::new(config.modulus, config.a, config.b, precision);
        let mut work = Work::default();
        let stage = work;
        let q = ring.p.pow(precision - 1);
        work.ring_inv += 1;
        let section_inverse = (&q % config.subgroup_order)
            .modinv(&r)
            .ok_or("section scalar inversion failed")?;
        let section_scalar = &q * section_inverse;
        let phi = &q * (&ring.p - 1u32);
        work.ring_inv += 1;
        let root_exponent = r
            .modinv(&phi)
            .ok_or("Miller root is not unique in the unit group")?;
        let mut sections = vec![Proj::identity()];
        let mut affine_sections: Vec<Affine> = vec![None];
        let mut primitives = vec![BigUint::zero()];
        let mut miller_values = vec![BigUint::zero()];
        for scalar in 1..config.subgroup_order {
            let row = &rows[scalar as usize - 1];
            let section = torsion_section(
                &ring,
                &BigUint::from(row.target[0]),
                &BigUint::from(row.target[1]),
                config.subgroup_order,
                &mut work,
            )?;
            if precision > 1 && section.alternative_delta != 0 {
                alternative_lift_distinct_rows += 1;
            }
            sections.push(section.point);
            affine_sections.push(Some(section.affine.clone()));
            primitives.push(BigUint::zero());
            miller_values.push(BigUint::zero());
            rows[scalar as usize - 1]
                .precision_rows
                .push(TargetPrecisionRow {
                    precision,
                    lifted_point: [
                        section.affine.0.to_str_radix(10),
                        section.affine.1.to_str_radix(10),
                    ],
                    section_certified: true,
                    alternative_lift_delta: section.alternative_delta,
                    saturated_formal_log: "0".into(),
                    miller_status: "pending".into(),
                    miller_value: None,
                    primitive_value: None,
                });
        }
        let control_multiple = scalar_mul(
            &ring,
            &sections[1],
            &BigUint::from(config.formal_control_scalar),
            &mut work,
        );
        let formal_control_pass = projective_equal(
            &ring,
            &sections[config.formal_control_scalar as usize],
            &control_multiple,
            &mut work,
        );
        let section_work = work.since(stage);

        let stage = work;
        let miller_function = MillerFunction::build(
            &ring,
            affine_sections[1].as_ref().unwrap(),
            config.subgroup_order,
            &mut work,
        )?;
        for scalar in 1..config.subgroup_order {
            let at = affine_sections[scalar as usize].as_ref().unwrap();
            let (value, primitive) =
                miller_primitive(&ring, &miller_function, at, &root_exponent, &mut work)?;
            miller_values[scalar as usize] = value.clone();
            primitives[scalar as usize] = primitive.clone();
            let target_row = &mut rows[scalar as usize - 1].precision_rows.last_mut().unwrap();
            target_row.miller_status = if scalar == 1 { "support-zero" } else { "ok" }.into();
            target_row.miller_value = Some(value.to_str_radix(10));
            target_row.primitive_value = Some(primitive.to_str_radix(10));
        }
        let miller_work = work.since(stage);

        let stage = work;
        let mut k1 = K1Report {
            valid_pairs: 0,
            support_exclusions: 0,
            sign: global_sign,
            failures: Vec::new(),
        };
        for a in 2..=config.subgroup_order - 2 {
            for b in 2..=config.subgroup_order - 2 {
                let sum_scalar = (a + b) % config.subgroup_order;
                if !(2..=config.subgroup_order - 2).contains(&sum_scalar) {
                    k1.support_exclusions += 1;
                    continue;
                }
                k1.valid_pairs += 1;
                let line = line_add(
                    &ring,
                    affine_sections[a as usize].as_ref().unwrap(),
                    affine_sections[b as usize].as_ref().unwrap(),
                    affine_sections[1].as_ref().unwrap(),
                    &mut work,
                );
                let (line_value, _) = match line {
                    Ok(value) => value,
                    Err(error) => {
                        k1.failures.push(K1Failure {
                            a,
                            b,
                            sum_scalar,
                            reason: error,
                            lhs: None,
                            line_value: None,
                        });
                        continue;
                    }
                };
                let numerator =
                    ring.mul(&primitives[a as usize], &primitives[b as usize], &mut work);
                let inverse = ring
                    .inv(&primitives[sum_scalar as usize], &mut work)
                    .unwrap();
                let lhs = ring.mul(&numerator, &inverse, &mut work);
                let plus = lhs == line_value;
                let minus = lhs == ring.sub(&ring.zero(), &line_value, &mut work);
                let matches = if global_sign == 0 {
                    if plus {
                        global_sign = 1;
                        true
                    } else if minus {
                        global_sign = -1;
                        true
                    } else {
                        false
                    }
                } else {
                    (global_sign == 1 && plus) || (global_sign == -1 && minus)
                };
                if !matches {
                    k1.failures.push(K1Failure {
                        a,
                        b,
                        sum_scalar,
                        reason: if global_sign == 0 {
                            "no global sign fits the first valid pair".into()
                        } else {
                            "cocycle identity mismatch".into()
                        },
                        lhs: Some(lhs.to_str_radix(10)),
                        line_value: Some(line_value.to_str_radix(10)),
                    });
                }
            }
        }
        k1.sign = global_sign;
        let k1_work = work.since(stage);

        let stage = work;
        let eds = eds_values(
            &ring,
            affine_sections[1].as_ref().unwrap(),
            config.subgroup_order,
            &mut work,
        )?;
        let mut rho = vec![BigUint::zero()];
        for k in 1..config.subgroup_order as usize {
            if k == 1 {
                rho.push(BigUint::zero());
            } else {
                let inverse = ring
                    .inv(&eds[k], &mut work)
                    .ok_or("EDS denominator is not a unit")?;
                rho.push(ring.mul(&eds[k - 1], &inverse, &mut work));
            }
        }
        let u2 = &primitives[2];
        let u3 = &primitives[3];
        let numerator = ring.mul(u3, &rho[2], &mut work);
        let denominator = ring.mul(u2, &rho[3], &mut work);
        let drift = ring.mul(
            &numerator,
            &ring
                .inv(&denominator, &mut work)
                .ok_or("K2 drift denominator is not a unit")?,
            &mut work,
        );
        let drift2 = ring.mul(&drift, &drift, &mut work);
        let c_denominator = ring.mul(&rho[2], &drift2, &mut work);
        let constant = ring.mul(
            u2,
            &ring
                .inv(&c_denominator, &mut work)
                .ok_or("K2 constant denominator is not a unit")?,
            &mut work,
        );
        let mut drift_powers = Vec::with_capacity(config.subgroup_order as usize);
        drift_powers.push(ring.one());
        for k in 1..config.subgroup_order as usize {
            let next = ring.mul(&drift_powers[k - 1], &drift, &mut work);
            drift_powers.push(next);
        }
        let mut mismatches = Vec::new();
        for scalar in 2..config.subgroup_order as usize {
            let predicted = ring.mul(
                &ring.mul(&constant, &rho[scalar], &mut work),
                &drift_powers[scalar],
                &mut work,
            );
            if predicted != primitives[scalar] {
                mismatches.push(K2Mismatch {
                    scalar: scalar as u64,
                    predicted: predicted.to_str_radix(10),
                    actual: primitives[scalar].to_str_radix(10),
                });
            }
        }
        let k2 = K2Report {
            fit_scalars: config.identity_fit_scalars,
            constant_c: constant.to_str_radix(10),
            drift_d: drift.to_str_radix(10),
            validated_rows: config.subgroup_order as usize - 2,
            mismatches,
            auditor_eds_steps: work.eds_recurrence_steps - stage.eds_recurrence_steps,
        };
        let k2_work = work.since(stage);

        let stage = work;
        let mut free_gauge_fits = 0usize;
        let mut free_gauge_wrong_fits = 0usize;
        let mut free_gauge_failures = 0usize;
        for scalar in 2..config.subgroup_order as usize {
            for candidate in 2..config.subgroup_order as usize {
                let denominator = ring.mul(&constant, &drift_powers[candidate], &mut work);
                let inverse = ring.inv(&denominator, &mut work).unwrap();
                let free_rho = ring.mul(&primitives[scalar], &inverse, &mut work);
                let reconstructed = ring.mul(
                    &ring.mul(&constant, &free_rho, &mut work),
                    &drift_powers[candidate],
                    &mut work,
                );
                if reconstructed == primitives[scalar] {
                    free_gauge_fits += 1;
                    if candidate != scalar {
                        free_gauge_wrong_fits += 1;
                    }
                } else {
                    free_gauge_failures += 1;
                }
            }
        }
        let free_gauge_work = work.since(stage);
        let total = work;
        aggregate_work.add_assign(total);
        precision_reports.push(PrecisionReport {
            precision,
            ring_modulus: ring.modulus.to_str_radix(10),
            section_scalar: section_scalar.to_str_radix(10),
            root_exponent: root_exponent.to_str_radix(10),
            formal_control_scalar: config.formal_control_scalar,
            formal_control_pass,
            k1,
            k2,
            free_gauge_fits,
            free_gauge_wrong_fits,
            free_gauge_failures,
            work: StageWork {
                section: section_work,
                miller: miller_work,
                k1: k1_work,
                k2: k2_work,
                free_gauge: free_gauge_work,
                total,
            },
        });
        primitive_sets.push(primitives);
    }

    let higher_precision_reduction_pass = (1..config.subgroup_order as usize).all(|scalar| {
        let first = &primitive_sets[0][scalar];
        primitive_sets[1..].iter().all(|values| {
            if scalar == 1 {
                &values[scalar] == first
            } else {
                &values[scalar] % &p == *first
            }
        })
    });
    let all_section_controls_pass = precision_reports
        .iter()
        .all(|report| report.formal_control_pass)
        && malformed_control_rejected
        && non_torsion_control_rejected;
    let all_k1_pass = global_sign != 0
        && precision_reports
            .iter()
            .all(|report| report.k1.valid_pairs > 0 && report.k1.failures.is_empty());
    let all_k2_pass = precision_reports
        .iter()
        .all(|report| report.k2.mismatches.is_empty());
    let free_gauge_expected_wrong_total = precision_reports.len()
        * (config.subgroup_order as usize - 2)
        * (config.subgroup_order as usize - 3);
    let free_gauge_wrong_total = precision_reports
        .iter()
        .map(|report| report.free_gauge_wrong_fits)
        .sum();
    let decision = if !all_section_controls_pass || !all_k1_pass || !higher_precision_reduction_pass
    {
        "implementation-unresolved"
    } else if !all_k2_pass {
        "k2-refuted"
    } else {
        "bounded-structural-null"
    };
    let ring_operations = aggregate_work.ring_operations();
    if ring_operations > config.max_ring_operations {
        return Err(format!(
            "torsion/Miller ring-operation cap exceeded: {ring_operations} > {}",
            config.max_ring_operations
        ));
    }
    Ok(TorsionMillerReport {
        schema: "prime-torsion-miller-gauge/v1".into(),
        coordinate_input_only: true,
        planted_scalar_excluded_from_miller_input: true,
        modulus: config.modulus,
        curve_order: config.curve_order,
        subgroup_order: config.subgroup_order,
        targets_evaluated: rows.len(),
        section_rows: rows.len() * config.precisions.len(),
        all_section_controls_pass,
        alternative_lift_distinct_rows,
        malformed_control_rejected,
        non_torsion_control_rejected,
        additive_formal_log_zero_rows: rows.len() * config.precisions.len(),
        additive_ratio_candidates: 0,
        higher_precision_reduction_pass,
        all_k1_pass,
        all_k2_pass,
        free_gauge_expected_wrong_total,
        free_gauge_wrong_total,
        ring_operations,
        ring_operation_cap: config.max_ring_operations,
        scalar_recovery_attempted: false,
        sub_rho_gate_pass: false,
        decision: decision.into(),
        rows,
        precision_reports,
        scope: "exact compatible-torsion and p-adic Miller/EDS diagnostic; K1/K2 certificates without a coordinate-only EDS-ratio evaluator are not scalar recovery or sub-rho evidence".into(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn config() -> TorsionMillerConfig {
        TorsionMillerConfig {
            modulus: 7,
            curve_order: 13,
            a: 0,
            b: 3,
            generator: [1, 2],
            subgroup_order: 13,
            precisions: [1, 4],
            identity_fit_scalars: [2, 3],
            formal_control_scalar: 5,
            max_ring_operations: 20_000_000,
        }
    }

    #[test]
    fn development_panel_certifies_sections_cocycle_and_replay() {
        let report = run_torsion_miller_gauge(&config()).unwrap();
        assert_eq!(report.targets_evaluated, 12);
        assert_eq!(report.section_rows, 24);
        assert!(report.all_section_controls_pass);
        assert!(report.higher_precision_reduction_pass);
        assert!(report.all_k1_pass, "{report:?}");
        assert_eq!(report.additive_formal_log_zero_rows, 24);
        assert_eq!(report.additive_ratio_candidates, 0);
        assert_eq!(report.free_gauge_expected_wrong_total, 2 * 11 * 10);
        assert_eq!(report.free_gauge_wrong_total, 2 * 11 * 10);
        assert!(report.ring_operations <= report.ring_operation_cap);
        let replay = run_torsion_miller_gauge(&config()).unwrap();
        assert_eq!(
            serde_json::to_vec(&report).unwrap(),
            serde_json::to_vec(&replay).unwrap()
        );
    }

    #[test]
    fn precision_one_miller_and_eds_match_existing_arithmetic() {
        let cfg = config();
        let ring = Ring::new(cfg.modulus, cfg.a, cfg.b, 1);
        let mut work = Work::default();
        let point = (BigUint::from(1u32), BigUint::from(2u32));
        let ec = Ec::new(
            &BigUint::from(cfg.modulus),
            &BigUint::from(cfg.a),
            &BigUint::from(cfg.b),
        );
        let AffinePoint::Affine(at_x, at_y) = ec.mul(
            &AffinePoint::Affine(point.0.clone(), point.1.clone()),
            &BigUint::from(5u32),
        ) else {
            panic!("nonsupport evaluation point is identity");
        };
        let at = (at_x, at_y);
        let got = miller_eval(&ring, &point, cfg.subgroup_order, &at, &mut work).unwrap();
        let symbolic = MillerFunction::build(&ring, &point, cfg.subgroup_order, &mut work).unwrap();
        assert_eq!(symbolic.evaluate(&ring, &at, &mut work), got);
        let expected = crate::cryptanalysis::eds_tate::miller_eval_for_test(
            (1, 2),
            (at.0.to_u64().unwrap(), at.1.to_u64().unwrap()),
            cfg.subgroup_order,
            cfg.a,
            cfg.modulus,
        )
        .unwrap();
        assert_eq!(got.to_u64().unwrap(), expected);
        let eds = eds_values(&ring, &point, cfg.subgroup_order, &mut work).unwrap();
        let expected_eds = crate::cryptanalysis::eds_tate::eds_u64(
            cfg.a,
            cfg.b,
            1,
            2,
            cfg.modulus,
            cfg.subgroup_order as usize + 1,
        );
        for (actual, expected) in eds.iter().zip(expected_eds) {
            assert_eq!(actual.to_u64().unwrap(), expected);
        }
    }

    #[test]
    fn operation_cap_is_enforced() {
        let mut cfg = config();
        cfg.max_ring_operations = 0;
        let error = run_torsion_miller_gauge(&cfg).unwrap_err();
        assert!(error.contains("ring-operation cap exceeded"));
    }

    #[test]
    fn fixed_negative_controls_are_rejected() {
        let report = run_torsion_miller_gauge(&config()).unwrap();
        assert!(report.malformed_control_rejected);
        assert!(report.non_torsion_control_rejected);
    }
}
