//! Exact GF(2^131) binary S4 circuit for three K0 source abscissae and
//! one variable residual abscissa. This is a candidate component for the
//! six-source relation search; satisfying x-coordinates still require an
//! independent rational lift and group-addition check.

use crate::binary_ecc::IrreduciblePoly;
use crate::cryptanalysis::ecc2k130_index_calculus::DEGREE;
use crate::cryptanalysis::projected_s3_sat::allocate_field;
use crate::cryptanalysis::projected_weight_sat::{add_linear_map, frobenius_rows, ProductAdder};
use crate::cryptanalysis::sat::Solver;

fn xor_field(solver: &mut Solver, inputs: &[u32], one: bool) -> u32 {
    let out = allocate_field(solver);
    for bit in 0..DEGREE {
        let mut row = Vec::with_capacity(inputs.len() + 1);
        row.push(out + bit);
        row.extend(inputs.iter().map(|&start| start + bit));
        solver.add_xor(&row, one && bit == 0);
    }
    out
}

fn square_field(solver: &mut Solver, input: u32, square: &[Vec<usize>]) -> u32 {
    let out = allocate_field(solver);
    add_linear_map(solver, input, out, square);
    out
}

fn product_field(
    solver: &mut Solver,
    left: u32,
    right: u32,
    irr: &IrreduciblePoly,
    product: ProductAdder,
) -> u32 {
    let out = allocate_field(solver);
    product(solver, left, right, Some(out), false, irr);
    out
}

/// Add the symmetrized binary `S4(x1,x2,x3,z)=0` for K0 (`b=1`).
/// The coefficients are the same characteristic-two symmetric form used by
/// the exact S6 Sylvester verifier; Horner evaluation uses four products.
/// This function does not enforce rational lifts of its four abscissae.
pub fn add_variable_s4_with_product(
    solver: &mut Solver,
    sources: [u32; 3],
    z: u32,
    irr: &IrreduciblePoly,
    product: ProductAdder,
) {
    assert_eq!(irr.degree, DEGREE);
    let square = frobenius_rows(irr, 1);
    let [x, y, v] = sources;
    let a = xor_field(solver, &[x, y, v], false);
    let xy = product_field(solver, x, y, irr, product);
    let xv = product_field(solver, x, v, irr, product);
    let yv = product_field(solver, y, v, irr, product);
    let b = xor_field(solver, &[xy, xv, yv], false);
    let c = product_field(solver, xy, v, irr, product);

    let a2 = square_field(solver, a, &square);
    let b2 = square_field(solver, b, &square);
    let c2 = square_field(solver, c, &square);
    let a4 = square_field(solver, a2, &square);
    let b4 = square_field(solver, b2, &square);
    let c4 = square_field(solver, c2, &square);

    // S4 = C0 + C1*z + C2*z² + C3*z³ + C4*z⁴.
    let c0 = xor_field(solver, &[a4, c4, c2], false);
    let a2_plus_c2 = xor_field(solver, &[a2, c2], false);
    let c1 = product_field(solver, c, a2_plus_c2, irr, product);
    let a2c2 = product_field(solver, a2, c2, irr, product);
    let c2_coefficient = xor_field(solver, &[b2, a2c2], false);
    let cb2 = product_field(solver, c, b2, irr, product);
    let c3 = xor_field(solver, &[c, cb2], false);
    let c4_coefficient = xor_field(solver, &[b4, c2], true);

    let h3 = product_field(solver, c4_coefficient, z, irr, product);
    let h3 = xor_field(solver, &[h3, c3], false);
    let h2 = product_field(solver, h3, z, irr, product);
    let h2 = xor_field(solver, &[h2, c2_coefficient], false);
    let h1 = product_field(solver, h2, z, irr, product);
    let h1 = xor_field(solver, &[h1, c1], false);
    let h0 = product_field(solver, h1, z, irr, product);
    for bit in 0..DEGREE {
        solver.add_xor(&[h0 + bit, c0 + bit], false);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::{BinaryPoint, F2mElement};
    use crate::cryptanalysis::binary_semaev_s4::{elementary_symmetric_3, symmetrised_s4_eval};
    use crate::cryptanalysis::ecc2k130_index_calculus::{curve, CheckpointBasis};
    use crate::cryptanalysis::koblitz_index_calculus::points_with_x;
    use crate::cryptanalysis::projected_weight_sat::add_product_karatsuba128;
    use crate::cryptanalysis::sat::SolveResult;
    use num_bigint::BigUint;
    use num_traits::One;

    fn fix(solver: &mut Solver, start: u32, value: &F2mElement) {
        let bits = value.to_biguint();
        for bit in 0..DEGREE {
            let variable = (start + bit) as i32;
            solver.add_clause(vec![if bits.bit(bit as u64) {
                variable
            } else {
                -variable
            }]);
        }
    }

    fn exact_s4_case(xs: &[F2mElement; 3], z: &F2mElement) -> SolveResult {
        let kc = curve().unwrap();
        let mut solver = Solver::new(0);
        let wires: [u32; 4] = std::array::from_fn(|_| allocate_field(&mut solver));
        add_variable_s4_with_product(
            &mut solver,
            [wires[0], wires[1], wires[2]],
            wires[3],
            &kc.curve.irreducible,
            add_product_karatsuba128,
        );
        let (lowered, clauses) = solver.lower_short_xors_to_cnf(4).unwrap();
        eprintln!(
            "s4_circuit vars={} clauses={} xors={} lowered={} added_clauses={}",
            solver.n_vars(),
            solver.n_original_clauses(),
            solver.n_xors(),
            lowered,
            clauses
        );
        for (wire, value) in wires[..3].iter().zip(xs) {
            fix(&mut solver, *wire, value);
        }
        fix(&mut solver, wires[3], z);
        solver.solve()
    }

    #[test]
    fn exact_s4_group_positive_and_altered_abscissa() {
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let mut points = Vec::new();
        for tail in 1..DEGREE - 3 {
            let seed = BigUint::one()
                | (BigUint::one() << tail)
                | (BigUint::one() << (tail + 1))
                | (BigUint::one() << (tail + 2))
                | (BigUint::one() << (tail + 3));
            let x = basis.from_coordinates(&seed).unwrap();
            if let Some(lift) = points_with_x(&kc.curve, &x).first() {
                points.push(lift.clone());
            }
            if points.len() == 3 {
                break;
            }
        }
        assert_eq!(points.len(), 3);
        let xs: [F2mElement; 3] = std::array::from_fn(|i| match &points[i] {
            BinaryPoint::Affine { x, .. } => x.clone(),
            BinaryPoint::Infinity => unreachable!(),
        });
        let sum = points
            .iter()
            .fold(BinaryPoint::Infinity, |acc, point| kc.add(&acc, point));
        let BinaryPoint::Affine { x: z, .. } = sum else {
            panic!("constructed three-sum is identity")
        };
        let (e1, e2, e3) = elementary_symmetric_3(&xs[0], &xs[1], &xs[2], &kc.curve.irreducible);
        assert!(symmetrised_s4_eval(&e1, &e2, &e3, &z, &kc.curve.irreducible).is_zero());
        assert_eq!(exact_s4_case(&xs, &z), SolveResult::Sat);

        let wrong = (17u32..)
            .map(|k| kc.mul(kc.generator(), &BigUint::from(k)))
            .find_map(|point| match point {
                BinaryPoint::Affine { x, .. }
                    if !symmetrised_s4_eval(&e1, &e2, &e3, &x, &kc.curve.irreducible).is_zero() =>
                {
                    Some(x)
                }
                _ => None,
            })
            .unwrap();
        assert_eq!(exact_s4_case(&xs, &wrong), SolveResult::Unsat);
    }

    #[test]
    fn exact_s4_deterministic_algebraic_tuple() {
        let kc = curve().unwrap();
        let irr = &kc.curve.irreducible;
        let t = F2mElement::from_bit_positions(&[1], DEGREE);
        let xs = [F2mElement::one(DEGREE), t.clone(), t.square(irr)];
        let z = F2mElement::from_bit_positions(&[3], DEGREE);
        let (e1, e2, e3) = elementary_symmetric_3(&xs[0], &xs[1], &xs[2], irr);
        let expected = if symmetrised_s4_eval(&e1, &e2, &e3, &z, irr).is_zero() {
            SolveResult::Sat
        } else {
            SolveResult::Unsat
        };
        assert_eq!(exact_s4_case(&xs, &z), expected);
    }
}
