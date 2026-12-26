//! A succinct SAT constraint for cofactor-projected normal-weight abscissae.
//!
//! This is a factor-base membership gadget, not a relation collector. A
//! constructed positive and a published-target negative have bounded
//! coordinate-input checks; uniform query cost and ordinary-target
//! decomposition yield remain unmeasured.

use num_bigint::BigUint;
use num_traits::{One, Zero};

use crate::binary_ecc::{BinaryPoint, F2mElement, IrreduciblePoly};
use crate::cryptanalysis::ecc2k130_index_calculus::{CheckpointBasis, DEGREE};
use crate::cryptanalysis::koblitz_index_calculus::KoblitzCurve;
use crate::cryptanalysis::sat::Solver;

pub struct ProjectedWeightSatEncoding {
    pub solver: Solver,
    normal_start: u32,
}

impl ProjectedWeightSatEncoding {
    /// Normal-basis seed abscissa from a satisfying model. The caller must
    /// independently replay any decoded point witness in the group.
    pub fn seed_coordinates(&self) -> BigUint {
        let model = self.solver.model();
        let mut out = BigUint::zero();
        for i in 0..DEGREE {
            if model[(self.normal_start + i - 1) as usize] {
                out.set_bit(i as u64, true);
            }
        }
        out
    }

    /// Fix the seed for a deterministic encoding control.
    pub fn fix_seed(&mut self, coordinates: &BigUint) -> Result<(), String> {
        if coordinates.bits() > u64::from(DEGREE) {
            return Err("normal coordinate exceeds ECC2K-130 field degree".into());
        }
        for i in 0..DEGREE {
            let var = (self.normal_start + i) as i32;
            self.solver
                .add_clause(vec![if coordinates.bit(i as u64) { var } else { -var }]);
        }
        Ok(())
    }
}

/// A Sinz sequential counter for at most `k` of the listed positive literals.
pub(crate) fn add_at_most(solver: &mut Solver, lits: &[u32], k: usize) {
    let n = lits.len();
    if k >= n {
        return;
    }
    if k == 0 {
        for &lit in lits {
            solver.add_clause(vec![-(lit as i32)]);
        }
        return;
    }
    let first = *solver.add_vars(((n - 1) * k) as u32).start();
    let s = |i: usize, j: usize| (first + (i * k + j) as u32) as i32;
    let x = |i: usize| lits[i] as i32;
    solver.add_clause(vec![-x(0), s(0, 0)]);
    for j in 1..k {
        solver.add_clause(vec![-s(0, j)]);
    }
    for i in 1..n - 1 {
        solver.add_clause(vec![-x(i), s(i, 0)]);
        solver.add_clause(vec![-s(i - 1, 0), s(i, 0)]);
        for j in 1..k {
            solver.add_clause(vec![-x(i), -s(i - 1, j - 1), s(i, j)]);
            solver.add_clause(vec![-s(i - 1, j), s(i, j)]);
        }
        solver.add_clause(vec![-x(i), -s(i - 1, k - 1)]);
    }
    solver.add_clause(vec![-x(n - 1), -s(n - 2, k - 1)]);
}

/// Rows of the Frobenius square map, in polynomial-basis coordinates.
pub(crate) fn frobenius_rows(irr: &IrreduciblePoly, squarings: usize) -> Vec<Vec<usize>> {
    let n = irr.degree as usize;
    let mut rows = vec![Vec::new(); n];
    for i in 0..n {
        let basis = F2mElement::from_bit_positions(&[i as u32], irr.degree);
        let mut image = basis;
        for _ in 0..squarings {
            image = image.square(irr);
        }
        let image = image.to_biguint();
        for (t, row) in rows.iter_mut().enumerate() {
            if image.bit(t as u64) {
                row.push(i);
            }
        }
    }
    rows
}

pub(crate) fn add_linear_map(solver: &mut Solver, input: u32, output: u32, rows: &[Vec<usize>]) {
    for (t, row) in rows.iter().enumerate() {
        let mut vars = vec![output + t as u32];
        vars.extend(row.iter().map(|i| input + *i as u32));
        solver.add_xor(&vars, false);
    }
}

/// Quadratic ANF of `u^4*u^8` in the same normal-coordinate source bits.
/// The coefficients depend only on the published field and basis conversion,
/// so one table is shared by all five projected leaves in a circuit.
pub struct CorrelatedFrobeniusProduct {
    diagonal: Vec<BigUint>,
    pairs: Vec<(usize, usize, BigUint)>,
}

impl CorrelatedFrobeniusProduct {
    pub fn new(conversion: &[Vec<usize>], irr: &IrreduciblePoly) -> Result<Self, String> {
        let n = DEGREE as usize;
        if irr.degree != DEGREE || conversion.len() != n {
            return Err("correlated product requires exact ECC2K-130 field rows".into());
        }
        let mut basis_bits = vec![BigUint::zero(); n];
        for (t, row) in conversion.iter().enumerate() {
            for &i in row {
                if i >= n {
                    return Err("normal conversion row index exceeds field degree".into());
                }
                basis_bits[i].set_bit(t as u64, true);
            }
        }
        let fourth: Vec<_> = basis_bits
            .iter()
            .map(|bits| {
                let point = F2mElement::from_biguint(bits, DEGREE);
                point.square(irr).square(irr)
            })
            .collect();
        let eighth: Vec<_> = fourth.iter().map(|point| point.square(irr)).collect();
        let diagonal = (0..n)
            .map(|i| fourth[i].mul(&eighth[i], irr).to_biguint())
            .collect();
        let mut pairs = Vec::with_capacity(n * (n - 1) / 2);
        for i in 0..n {
            for j in i + 1..n {
                let coefficient = fourth[i]
                    .mul(&eighth[j], irr)
                    .add(&fourth[j].mul(&eighth[i], irr))
                    .to_biguint();
                pairs.push((i, j, coefficient));
            }
        }
        Ok(Self { diagonal, pairs })
    }

    pub fn pair_count(&self) -> usize {
        self.pairs.len()
    }

    /// Enforce `output=u^4*u^8` for normal-coordinate bits `normal..normal+131`.
    pub fn add(&self, solver: &mut Solver, normal: u32, output: u32) {
        let mut parity: Vec<Vec<u32>> = (0..DEGREE).map(|t| vec![output + t]).collect();
        for (i, coefficient) in self.diagonal.iter().enumerate() {
            for (t, row) in parity.iter_mut().enumerate() {
                if coefficient.bit(t as u64) {
                    row.push(normal + i as u32);
                }
            }
        }
        for (i, j, coefficient) in &self.pairs {
            let and = *solver.add_vars(1).start();
            let a = (normal + *i as u32) as i32;
            let b = (normal + *j as u32) as i32;
            let q = and as i32;
            solver.add_clause(vec![-q, a]);
            solver.add_clause(vec![-q, b]);
            solver.add_clause(vec![q, -a, -b]);
            for (t, row) in parity.iter_mut().enumerate() {
                if coefficient.bit(t as u64) {
                    row.push(and);
                }
            }
        }
        for row in parity {
            solver.add_xor(&row, false);
        }
    }
}

/// Constrain a field product to its output, or to one, using exact 131-bit
/// polynomial reduction and a Tseitin AND for every coefficient product.
pub(crate) fn add_product(
    solver: &mut Solver,
    left: u32,
    right: u32,
    output: Option<u32>,
    product_is_one: bool,
    irr: &IrreduciblePoly,
) {
    let n = irr.degree as usize;
    let first_and = *solver.add_vars((n * n) as u32).start();
    let mut powers = Vec::with_capacity(2 * n - 1);
    let mut power = BigUint::one();
    for _ in 0..2 * n - 1 {
        powers.push(power.clone());
        power <<= 1usize;
        if power.bit(n as u64) {
            power.set_bit(n as u64, false);
            for &term in &irr.low_terms {
                let old = power.bit(term as u64);
                power.set_bit(term as u64, !old);
            }
        }
    }
    let mut rows = vec![Vec::new(); n];
    for i in 0..n {
        for j in 0..n {
            let q = first_and + (i * n + j) as u32;
            let (a, b, ql) = (
                (left + i as u32) as i32,
                (right + j as u32) as i32,
                q as i32,
            );
            solver.add_clause(vec![-ql, a]);
            solver.add_clause(vec![-ql, b]);
            solver.add_clause(vec![ql, -a, -b]);
            for (t, row) in rows.iter_mut().enumerate() {
                if powers[i + j].bit(t as u64) {
                    row.push(q);
                }
            }
        }
    }
    for (t, row) in rows.iter_mut().enumerate() {
        if let Some(first) = output {
            row.push(first + t as u32);
        }
        solver.add_xor(row, product_is_one && t == 0);
    }
}

/// A recursive binary polynomial product with Karatsuba's three subproducts.
/// Every nonlinear leaf is one Tseitin AND; all split/combine work is XOR.
/// The final coefficients are reduced by the same exact field polynomial as
/// `add_product`. This is an optional encoding, not an arithmetic shortcut.
fn schoolbook_coefficients(solver: &mut Solver, left: &[u32], right: &[u32]) -> Vec<u32> {
    let n = left.len();
    let mut coefficients = vec![Vec::new(); 2 * n - 1];
    for i in 0..n {
        for j in 0..n {
            let q = *solver.add_vars(1).start();
            solver.add_clause(vec![-(q as i32), left[i] as i32]);
            solver.add_clause(vec![-(q as i32), right[j] as i32]);
            solver.add_clause(vec![q as i32, -(left[i] as i32), -(right[j] as i32)]);
            coefficients[i + j].push(q);
        }
    }
    coefficients
        .into_iter()
        .map(|mut terms| {
            if terms.len() == 1 {
                terms[0]
            } else {
                let output = *solver.add_vars(1).start();
                terms.push(output);
                solver.add_xor(&terms, false);
                output
            }
        })
        .collect()
}

fn karatsuba_coefficients(
    solver: &mut Solver,
    left: &[u32],
    right: &[u32],
    leaf_threshold: usize,
) -> Vec<u32> {
    debug_assert_eq!(left.len(), right.len());
    let n = left.len();
    if n <= leaf_threshold {
        return schoolbook_coefficients(solver, left, right);
    }
    let k = n / 2;
    let m = n - k;
    let mut left_sum = Vec::with_capacity(m);
    let mut right_sum = Vec::with_capacity(m);
    for i in 0..m {
        if i < k {
            let a = *solver.add_vars(1).start();
            let b = *solver.add_vars(1).start();
            solver.add_xor(&[a, left[i], left[k + i]], false);
            solver.add_xor(&[b, right[i], right[k + i]], false);
            left_sum.push(a);
            right_sum.push(b);
        } else {
            left_sum.push(left[k + i]);
            right_sum.push(right[k + i]);
        }
    }
    let low = karatsuba_coefficients(solver, &left[..k], &right[..k], leaf_threshold);
    let high = karatsuba_coefficients(solver, &left[k..], &right[k..], leaf_threshold);
    let mixed = karatsuba_coefficients(solver, &left_sum, &right_sum, leaf_threshold);
    let mut coefficients = Vec::with_capacity(2 * n - 1);
    for t in 0..2 * n - 1 {
        let mut terms = Vec::with_capacity(5);
        if t < low.len() {
            terms.push(low[t]);
        }
        if (k..k + low.len()).contains(&t) {
            terms.push(low[t - k]);
        }
        if (k..k + mixed.len()).contains(&t) {
            terms.push(mixed[t - k]);
        }
        if (k..k + high.len()).contains(&t) {
            terms.push(high[t - k]);
        }
        if (2 * k..2 * k + high.len()).contains(&t) {
            terms.push(high[t - 2 * k]);
        }
        if terms.len() == 1 {
            coefficients.push(terms[0]);
        } else {
            let output = *solver.add_vars(1).start();
            terms.push(output);
            solver.add_xor(&terms, false);
            coefficients.push(output);
        }
    }
    coefficients
}

/// Constrain a full-width field multiplication with a Karatsuba Boolean
/// circuit. `output=None, product_is_one=true` asserts an inverse product.
pub(crate) fn add_product_karatsuba(
    solver: &mut Solver,
    left: u32,
    right: u32,
    output: Option<u32>,
    product_is_one: bool,
    irr: &IrreduciblePoly,
) {
    add_product_karatsuba_with_threshold(solver, left, right, output, product_is_one, irr, 1);
}

/// Hybrid product with a fixed schoolbook leaf width of 32 bits.
pub(crate) fn add_product_karatsuba32(
    solver: &mut Solver,
    left: u32,
    right: u32,
    output: Option<u32>,
    product_is_one: bool,
    irr: &IrreduciblePoly,
) {
    add_product_karatsuba_with_threshold(solver, left, right, output, product_is_one, irr, 32);
}

/// One Karatsuba split at degree 131, with schoolbook leaves of at most 128 bits.
pub(crate) fn add_product_karatsuba128(
    solver: &mut Solver,
    left: u32,
    right: u32,
    output: Option<u32>,
    product_is_one: bool,
    irr: &IrreduciblePoly,
) {
    add_product_karatsuba_with_threshold(solver, left, right, output, product_is_one, irr, 128);
}

fn add_product_karatsuba_with_threshold(
    solver: &mut Solver,
    left: u32,
    right: u32,
    output: Option<u32>,
    product_is_one: bool,
    irr: &IrreduciblePoly,
    leaf_threshold: usize,
) {
    let n = irr.degree as usize;
    let left_bits: Vec<_> = (0..n).map(|i| left + i as u32).collect();
    let right_bits: Vec<_> = (0..n).map(|i| right + i as u32).collect();
    let coefficients = karatsuba_coefficients(solver, &left_bits, &right_bits, leaf_threshold);
    let mut rows = vec![Vec::new(); n];
    let mut residue = BigUint::one();
    for &coefficient in &coefficients {
        for (t, row) in rows.iter_mut().enumerate() {
            if residue.bit(t as u64) {
                row.push(coefficient);
            }
        }
        residue <<= 1usize;
        if residue.bit(n as u64) {
            residue.set_bit(n as u64, false);
            for &term in &irr.low_terms {
                let old = residue.bit(term as u64);
                residue.set_bit(term as u64, !old);
            }
        }
    }
    for (t, row) in rows.iter_mut().enumerate() {
        if let Some(first) = output {
            row.push(first + t as u32);
        }
        solver.add_xor(row, product_is_one && t == 0);
    }
}

pub(crate) type ProductAdder = fn(&mut Solver, u32, u32, Option<u32>, bool, &IrreduciblePoly);

fn trace_basis_bits(irr: &IrreduciblePoly) -> Vec<usize> {
    let n = irr.degree as usize;
    let mut bits = Vec::new();
    for i in 0..n {
        let mut power = F2mElement::from_bit_positions(&[i as u32], irr.degree);
        let mut trace = F2mElement::zero(irr.degree);
        for _ in 0..n {
            trace = trace.add(&power);
            power = power.square(irr);
        }
        debug_assert!(trace.is_zero() || trace == F2mElement::one(irr.degree));
        if !trace.is_zero() {
            bits.push(i);
        }
    }
    bits
}

/// Encode membership in the ECC2K-130 cofactor-projected normal-weight base.
///
/// The seed x is normal-weight-bounded and has a rational lift because
/// `Tr(x + 1/x²)=0` on `y²+xy=x³+1`. The two equations `x²*v=1` eliminate
/// zero denominators in the rational x-only doubling formula. The returned
/// solver fixes the projected x coordinate, not a discrete logarithm.
pub fn encode_projected_weight_x(
    curve: &KoblitzCurve,
    projected_x: &F2mElement,
    max_weight: usize,
) -> Result<ProjectedWeightSatEncoding, String> {
    if curve.n != DEGREE
        || curve.a != 0
        || curve.cofactor != BigUint::from(4u8)
        || curve.curve.b != F2mElement::one(DEGREE)
        || max_weight > DEGREE as usize
    {
        return Err("projected-weight SAT requires the ECC2K-130 K0 parameters".into());
    }
    let n = DEGREE as usize;
    let irr = &curve.curve.irreducible;
    let mut solver = Solver::new((7 * n) as u32);
    let normal = 1u32;
    let u = normal + DEGREE;
    let inv_u2 = u + DEGREE;
    let z = inv_u2 + DEGREE;
    let inv_z2 = z + DEGREE;
    let u2 = inv_z2 + DEGREE;
    let z2 = u2 + DEGREE;

    // Exact normal-to-polynomial linear conversion.
    let conversion = CheckpointBasis::new()?;
    let mut conversion_rows = vec![Vec::new(); n];
    for i in 0..n {
        let image = conversion
            .from_coordinates(&(BigUint::one() << i))?
            .to_biguint();
        for (t, row) in conversion_rows.iter_mut().enumerate() {
            if image.bit(t as u64) {
                row.push(normal + i as u32);
            }
        }
    }
    for (t, row) in conversion_rows.iter_mut().enumerate() {
        row.push(u + t as u32);
        solver.add_xor(row, false);
    }
    let square = frobenius_rows(irr, 1);
    add_linear_map(&mut solver, u, u2, &square);
    add_product(&mut solver, u2, inv_u2, None, true, irr);
    for t in 0..n {
        solver.add_xor(&[z + t as u32, u2 + t as u32, inv_u2 + t as u32], false);
    }
    add_linear_map(&mut solver, z, z2, &square);
    add_product(&mut solver, z2, inv_z2, None, true, irr);
    let target_bits = projected_x.to_biguint();
    for t in 0..n {
        solver.add_xor(
            &[z2 + t as u32, inv_z2 + t as u32],
            target_bits.bit(t as u64),
        );
    }
    // For nonzero u, y exists over the base field iff Tr(u + 1/u²)=0.
    let mut trace_row = Vec::new();
    for i in trace_basis_bits(irr) {
        trace_row.extend([u + i as u32, inv_u2 + i as u32]);
    }
    solver.add_xor(&trace_row, false);
    let normal_lits: Vec<u32> = (0..DEGREE).map(|i| normal + i).collect();
    add_at_most(&mut solver, &normal_lits, max_weight);
    Ok(ProjectedWeightSatEncoding {
        solver,
        normal_start: normal,
    })
}

/// Compact projected-weight membership for a verified nonzero prime-subgroup
/// point. This eliminates both inversions from `x([4]P)`:
///
/// `x([4]P) * (u^12 + u^4) = u^16 + u^8 + 1`, where `u=x(P)`.
///
/// The equation rejects `u=0` and `u=1` by itself (RHS is one at either
/// pole). It needs only the product `u^4 * u^8`; the other powers are
/// Frobenius-linear. A seed x without a rational curve lift cannot satisfy
/// this equation for a rational point of odd prime order: its quadratic
/// Frobenius conjugate is its negative, so its fourth multiple would be
/// both rational and negated by Frobenius, hence 2-torsion. The target
/// subgroup check below is therefore part of the membership contract.
pub fn encode_projected_weight_x_polynomial(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
) -> Result<ProjectedWeightSatEncoding, String> {
    encode_projected_weight_x_polynomial_with_backend(curve, target, max_weight, false)
}

/// The same exact projected membership equation with a recursive Karatsuba
/// Boolean product. Candidate witnesses still require independent group
/// replay; lower CNF storage alone does not imply faster search.
pub fn encode_projected_weight_x_polynomial_karatsuba(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
) -> Result<ProjectedWeightSatEncoding, String> {
    encode_projected_weight_x_polynomial_with_backend(curve, target, max_weight, true)
}

fn encode_projected_weight_x_polynomial_with_backend(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    karatsuba: bool,
) -> Result<ProjectedWeightSatEncoding, String> {
    if curve.n != DEGREE
        || curve.a != 0
        || curve.cofactor != BigUint::from(4u8)
        || curve.curve.b != F2mElement::one(DEGREE)
        || max_weight > DEGREE as usize
    {
        return Err("polynomial projection SAT requires ECC2K-130 K0".into());
    }
    let BinaryPoint::Affine { x: target_x, .. } = target else {
        return Err("projected target must be a nonzero subgroup point".into());
    };
    if !curve.curve.is_on_curve(target)
        || curve.mul(target, &curve.subgroup_order) != BinaryPoint::Infinity
    {
        return Err("projected target must be a prime-subgroup point".into());
    }
    let n = DEGREE as usize;
    let irr = &curve.curve.irreducible;
    let mut solver = Solver::new((5 * n) as u32);
    let normal = 1u32;
    let u = normal + DEGREE;
    let u4 = u + DEGREE;
    let u8 = u4 + DEGREE;
    let product = u8 + DEGREE;

    let conversion = CheckpointBasis::new()?;
    let mut conversion_rows = vec![Vec::new(); n];
    for i in 0..n {
        let image = conversion
            .from_coordinates(&(BigUint::one() << i))?
            .to_biguint();
        for (t, row) in conversion_rows.iter_mut().enumerate() {
            if image.bit(t as u64) {
                row.push(normal + i as u32);
            }
        }
    }
    for (t, row) in conversion_rows.iter_mut().enumerate() {
        row.push(u + t as u32);
        solver.add_xor(row, false);
    }
    add_linear_map(&mut solver, u, u4, &frobenius_rows(irr, 2));
    add_linear_map(&mut solver, u, u8, &frobenius_rows(irr, 3));
    if karatsuba {
        add_product_karatsuba(&mut solver, u4, u8, Some(product), false, irr);
    } else {
        add_product(&mut solver, u4, u8, Some(product), false, irr);
    }

    let u16_rows = frobenius_rows(irr, 4);
    let mut multiplied_rows = vec![Vec::new(); n];
    for i in 0..n {
        let basis = F2mElement::from_bit_positions(&[i as u32], DEGREE);
        let image = basis.mul(target_x, irr).to_biguint();
        for (t, row) in multiplied_rows.iter_mut().enumerate() {
            if image.bit(t as u64) {
                row.extend([product + i as u32, u4 + i as u32]);
            }
        }
    }
    for (t, row) in multiplied_rows.iter_mut().enumerate() {
        row.push(u8 + t as u32);
        row.extend(u16_rows[t].iter().map(|i| u + *i as u32));
        solver.add_xor(row, t == 0);
    }
    let normal_lits: Vec<u32> = (0..DEGREE).map(|i| normal + i).collect();
    add_at_most(&mut solver, &normal_lits, max_weight);
    Ok(ProjectedWeightSatEncoding {
        solver,
        normal_start: normal,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::BinaryPoint;
    use crate::cryptanalysis::ecc2k130_index_calculus::{
        cofactor_four_abscissa, curve, target, ProjectedNormalWeightMembership,
    };
    use crate::cryptanalysis::koblitz_index_calculus::points_with_x;
    use crate::cryptanalysis::sat::SolveResult;

    fn allocate_field(solver: &mut Solver) -> u32 {
        *solver.add_vars(DEGREE).start()
    }

    fn fix_field(solver: &mut Solver, first: u32, value: &F2mElement) {
        let bits = value.to_biguint();
        for i in 0..DEGREE {
            let var = (first + i) as i32;
            solver.add_clause(vec![if bits.bit(i as u64) { var } else { -var }]);
        }
    }

    fn exact_product_control(product_adder: ProductAdder, label: &str) {
        let kc = curve().unwrap();
        let irr = &kc.curve.irreducible;
        let zero = F2mElement::zero(DEGREE);
        let one = F2mElement::one(DEGREE);
        let high = F2mElement::from_bit_positions(&[130], DEGREE);
        let next_high = F2mElement::from_bit_positions(&[129], DEGREE);
        let BinaryPoint::Affine { x: generator_x, .. } = kc.generator() else {
            unreachable!()
        };
        let BinaryPoint::Affine { x: target_x, .. } = target(&kc).unwrap() else {
            unreachable!()
        };
        let pairs = [
            (zero.clone(), zero),
            (one.clone(), one),
            (high, next_high),
            (generator_x.clone(), target_x),
        ];
        let mut baseline = Solver::new(0);
        let (a, b, c) = (
            allocate_field(&mut baseline),
            allocate_field(&mut baseline),
            allocate_field(&mut baseline),
        );
        let started = std::time::Instant::now();
        add_product(&mut baseline, a, b, Some(c), false, irr);
        eprintln!(
            "schoolbook_product vars={} clauses={} xors={} setup_s={:.6}",
            baseline.n_vars(),
            baseline.n_original_clauses(),
            baseline.n_xors(),
            started.elapsed().as_secs_f64()
        );
        let mut candidate = Solver::new(0);
        let (a, b, c) = (
            allocate_field(&mut candidate),
            allocate_field(&mut candidate),
            allocate_field(&mut candidate),
        );
        let started = std::time::Instant::now();
        product_adder(&mut candidate, a, b, Some(c), false, irr);
        eprintln!(
            "{label}_product vars={} clauses={} xors={} setup_s={:.6}",
            candidate.n_vars(),
            candidate.n_original_clauses(),
            candidate.n_xors(),
            started.elapsed().as_secs_f64()
        );
        assert!(candidate.n_original_clauses() < baseline.n_original_clauses());
        for (i, (left, right)) in pairs.iter().enumerate() {
            let expected = left.mul(right, irr);
            for flip in [false, true] {
                let mut solver = Solver::new(0);
                let (a, b, c) = (
                    allocate_field(&mut solver),
                    allocate_field(&mut solver),
                    allocate_field(&mut solver),
                );
                product_adder(&mut solver, a, b, Some(c), false, irr);
                fix_field(&mut solver, a, left);
                fix_field(&mut solver, b, right);
                let output = if flip {
                    F2mElement::from_biguint(&(expected.to_biguint() ^ BigUint::one()), DEGREE)
                } else {
                    expected.clone()
                };
                fix_field(&mut solver, c, &output);
                let result = solver.solve();
                eprintln!("{label}_case={i} flipped={flip} result={result:?}");
                assert!(matches!(
                    (flip, result),
                    (false, SolveResult::Sat) | (true, SolveResult::Unsat)
                ));
            }
        }
    }

    #[test]
    fn exact_karatsuba_product_matches_reference_and_rejects_mutation() {
        exact_product_control(add_product_karatsuba, "karatsuba");
    }

    #[test]
    fn exact_karatsuba32_product_matches_reference_and_rejects_mutation() {
        exact_product_control(add_product_karatsuba32, "karatsuba32");
    }

    #[test]
    fn exact_karatsuba128_product_matches_reference_and_rejects_mutation() {
        exact_product_control(add_product_karatsuba128, "karatsuba128");
    }

    fn fix_arithmetic_witness(
        encoding: &mut ProjectedWeightSatEncoding,
        seed_x: &F2mElement,
        irr: &IrreduciblePoly,
    ) {
        let u2 = seed_x.square(irr);
        let inv_u2 = u2.flt_inverse(irr).unwrap();
        let z = u2.add(&inv_u2);
        let z2 = z.square(irr);
        let inv_z2 = z2.flt_inverse(irr).unwrap();
        let n = DEGREE;
        for (first, value) in [
            (1 + n, seed_x),
            (1 + 2 * n, &inv_u2),
            (1 + 3 * n, &z),
            (1 + 4 * n, &inv_z2),
            (1 + 5 * n, &u2),
            (1 + 6 * n, &z2),
        ] {
            fix_field(&mut encoding.solver, first, value);
        }
    }

    #[test]
    fn fixed_weight_two_seed_matches_exact_projection() {
        let kc = curve().unwrap();
        let conversion = CheckpointBasis::new().unwrap();
        let (seed, seed_x, lifted, x4) = (1..DEGREE)
            .find_map(|tail| {
                let seed = BigUint::one() | (BigUint::one() << tail);
                let x = conversion.from_coordinates(&seed).ok()?;
                let lifted = points_with_x(&kc.curve, &x).into_iter().next()?;
                let x4 = cofactor_four_abscissa(&x, &kc.curve.b, &kc.curve.irreducible)?;
                Some((seed, x, lifted, x4))
            })
            .unwrap();
        let BinaryPoint::Affine { x: group_x, .. } = kc.mul(&lifted, &BigUint::from(4u8)) else {
            panic!("projected seed was infinity");
        };
        assert_eq!(x4, group_x);
        let mut positive = encode_projected_weight_x(&kc, &x4, 2).unwrap();
        positive.fix_seed(&seed).unwrap();
        fix_arithmetic_witness(&mut positive, &seed_x, &kc.curve.irreducible);
        assert_eq!(positive.solver.solve(), SolveResult::Sat);
        assert_eq!(positive.seed_coordinates(), seed);

        let mut wrong =
            encode_projected_weight_x(&kc, &x4.add(&F2mElement::one(DEGREE)), 2).unwrap();
        wrong.fix_seed(&seed).unwrap();
        fix_arithmetic_witness(&mut wrong, &seed_x, &kc.curve.irreducible);
        assert_eq!(wrong.solver.solve(), SolveResult::Unsat);
        let mut too_light = encode_projected_weight_x(&kc, &x4, 1).unwrap();
        too_light.fix_seed(&seed).unwrap();
        fix_arithmetic_witness(&mut too_light, &seed_x, &kc.curve.irreducible);
        assert_eq!(too_light.solver.solve(), SolveResult::Unsat);
    }

    #[test]
    fn polynomial_projection_matches_exact_group_with_fixed_wires() {
        let kc = curve().unwrap();
        let conversion = CheckpointBasis::new().unwrap();
        let (seed, seed_x, lifted) = (1..DEGREE)
            .find_map(|tail| {
                let seed = BigUint::one() | (BigUint::one() << tail);
                let x = conversion.from_coordinates(&seed).ok()?;
                let lifted = points_with_x(&kc.curve, &x).into_iter().next()?;
                Some((seed, x, lifted))
            })
            .unwrap();
        let target = kc.mul(&lifted, &BigUint::from(4u8));
        let BinaryPoint::Affine { x: target_x, .. } = &target else {
            panic!("projected seed was infinity");
        };
        let u4 = seed_x
            .square(&kc.curve.irreducible)
            .square(&kc.curve.irreducible);
        let u8 = u4.square(&kc.curve.irreducible);
        let u16 = u8.square(&kc.curve.irreducible);
        let product = u4.mul(&u8, &kc.curve.irreducible);
        let lhs = target_x.mul(&product.add(&u4), &kc.curve.irreducible);
        let rhs = u16.add(&u8).add(&F2mElement::one(DEGREE));
        assert_eq!(lhs, rhs);
        let fix_wires = |enc: &mut ProjectedWeightSatEncoding| {
            enc.fix_seed(&seed).unwrap();
            for (first, value) in [
                (1 + DEGREE, &seed_x),
                (1 + 2 * DEGREE, &u4),
                (1 + 3 * DEGREE, &u8),
                (1 + 4 * DEGREE, &product),
            ] {
                fix_field(&mut enc.solver, first, value);
            }
        };
        let mut positive = encode_projected_weight_x_polynomial(&kc, &target, 2).unwrap();
        fix_wires(&mut positive);
        assert_eq!(positive.solver.solve(), SolveResult::Sat);
        assert_eq!(positive.seed_coordinates(), seed);
        let projected_x = cofactor_four_abscissa(&seed_x, &kc.curve.b, &kc.curve.irreducible);
        assert_eq!(projected_x.as_ref(), Some(target_x));

        let mut wrong_target = kc.mul(kc.generator(), &BigUint::from(2u8));
        if matches!(&wrong_target, BinaryPoint::Affine { x, .. } if x == target_x) {
            wrong_target = kc.mul(kc.generator(), &BigUint::from(3u8));
        }
        let mut negative = encode_projected_weight_x_polynomial(&kc, &wrong_target, 2).unwrap();
        fix_wires(&mut negative);
        assert_eq!(negative.solver.solve(), SolveResult::Unsat);
        let mut too_light = encode_projected_weight_x_polynomial(&kc, &target, 1).unwrap();
        fix_wires(&mut too_light);
        assert_eq!(too_light.solver.solve(), SolveResult::Unsat);
    }

    #[test]
    #[ignore = "bounded separately: measures free SAT membership query on exact ECC2K-130"]
    fn polynomial_projection_unfixed_query() {
        let kc = curve().unwrap();
        let conversion = CheckpointBasis::new().unwrap();
        let lifted = (1..DEGREE)
            .find_map(|tail| {
                let seed = BigUint::one() | (BigUint::one() << tail);
                let x = conversion.from_coordinates(&seed).ok()?;
                points_with_x(&kc.curve, &x).into_iter().next()
            })
            .unwrap();
        let target = kc.mul(&lifted, &BigUint::from(4u8));
        let mut encoding = encode_projected_weight_x_polynomial(&kc, &target, 2).unwrap();
        assert_eq!(encoding.solver.solve(), SolveResult::Sat);
        let seed = conversion
            .from_coordinates(&encoding.seed_coordinates())
            .unwrap();
        let BinaryPoint::Affine { x, .. } = target else {
            unreachable!()
        };
        assert_eq!(
            cofactor_four_abscissa(&seed, &kc.curve.b, &kc.curve.irreducible),
            Some(x)
        );
        assert!(!points_with_x(&kc.curve, &seed).is_empty());
    }

    #[test]
    #[ignore = "bounded separately: negative coordinate-input membership query"]
    fn polynomial_projection_public_target_negative_query() {
        let kc = curve().unwrap();
        let public_target = target(&kc).unwrap();
        let control = ProjectedNormalWeightMembership::new(&kc).unwrap();
        assert!(!control.contains(&public_target, 2).unwrap());
        let mut encoding = encode_projected_weight_x_polynomial(&kc, &public_target, 2).unwrap();
        assert_eq!(encoding.solver.solve(), SolveResult::Unsat);
    }
}
