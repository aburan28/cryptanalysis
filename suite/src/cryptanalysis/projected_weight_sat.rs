//! A succinct SAT constraint for cofactor-projected normal-weight abscissae.
//!
//! This is a factor-base membership gadget, not a relation collector. Its
//! exact-curve controls fix a known seed; unrestricted SAT query cost and
//! ordinary-target decomposition yield remain unmeasured.

use num_bigint::BigUint;
use num_traits::{One, Zero};

use crate::binary_ecc::{F2mElement, IrreduciblePoly};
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
fn add_at_most(solver: &mut Solver, lits: &[u32], k: usize) {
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
fn square_rows(irr: &IrreduciblePoly) -> Vec<Vec<usize>> {
    let n = irr.degree as usize;
    let mut rows = vec![Vec::new(); n];
    for i in 0..n {
        let basis = F2mElement::from_bit_positions(&[i as u32], irr.degree);
        let image = basis.square(irr).to_biguint();
        for (t, row) in rows.iter_mut().enumerate() {
            if image.bit(t as u64) {
                row.push(i);
            }
        }
    }
    rows
}

fn add_square(solver: &mut Solver, input: u32, output: u32, rows: &[Vec<usize>]) {
    for (t, row) in rows.iter().enumerate() {
        let mut vars = vec![output + t as u32];
        vars.extend(row.iter().map(|i| input + *i as u32));
        solver.add_xor(&vars, false);
    }
}

/// Constrain two field elements to multiply to one, using exact 131-bit
/// polynomial reduction and a Tseitin AND for every coefficient product.
fn add_product_one(solver: &mut Solver, left: u32, right: u32, irr: &IrreduciblePoly) {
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
    for (t, row) in rows.iter().enumerate() {
        solver.add_xor(row, t == 0);
    }
}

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
    let square = square_rows(irr);
    add_square(&mut solver, u, u2, &square);
    add_product_one(&mut solver, u2, inv_u2, irr);
    for t in 0..n {
        solver.add_xor(&[z + t as u32, u2 + t as u32, inv_u2 + t as u32], false);
    }
    add_square(&mut solver, z, z2, &square);
    add_product_one(&mut solver, z2, inv_z2, irr);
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::BinaryPoint;
    use crate::cryptanalysis::ecc2k130_index_calculus::{cofactor_four_abscissa, curve};
    use crate::cryptanalysis::koblitz_index_calculus::points_with_x;
    use crate::cryptanalysis::sat::SolveResult;

    fn fix_field(solver: &mut Solver, first: u32, value: &F2mElement) {
        let bits = value.to_biguint();
        for i in 0..DEGREE {
            let var = (first + i) as i32;
            solver.add_clause(vec![if bits.bit(i as u64) { var } else { -var }]);
        }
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
}
