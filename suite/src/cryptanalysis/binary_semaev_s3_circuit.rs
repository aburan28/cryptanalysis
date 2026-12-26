//! Full-width binary S3 circuit with finite coordinate domains.
//!
//! This is a two-summand correctness control for explicit Frobenius-orbit
//! bases, not an ECC2K-130 relation-yield claim. The field width is not
//! limited by a machine-word Boolean monomial mask.

use num_bigint::BigUint;
use num_traits::{One, Zero};

use crate::binary_ecc::{F2mElement, IrreduciblePoly};
use crate::cryptanalysis::koblitz_index_calculus::add_coordinate_domain_big;
use crate::cryptanalysis::sat::Solver;

pub struct WideS3DomainEncoding {
    pub solver: Solver,
    n: u32,
}

impl WideS3DomainEncoding {
    /// The two abscissae in a satisfying assignment. S3 alone does not prove
    /// that their rational lifts sum to a requested curve point.
    pub fn decode(&self) -> [F2mElement; 2] {
        let model = self.solver.model();
        std::array::from_fn(|side| {
            let mut bits = BigUint::zero();
            for i in 0..self.n as usize {
                if model[side * self.n as usize + i] {
                    bits.set_bit(i as u64, true);
                }
            }
            F2mElement::from_biguint(&bits, self.n)
        })
    }
}

/// Encode S3(x1,x2,x3)=0 with x1 and x2 restricted to exact finite domains.
/// Domain codes are polynomial-basis abscissae, not low-word hashes. A caller
/// must lift, sign-check, and group-add any returned pair before using it as
/// a relation.
pub fn encode_s3_finite_domain(
    irr: &IrreduciblePoly,
    b: &F2mElement,
    x3: &F2mElement,
    left: &[BigUint],
    right: &[BigUint],
) -> Result<WideS3DomainEncoding, String> {
    let n = irr.degree as usize;
    if n == 0 || n > 256 || left.is_empty() || right.is_empty() {
        return Err("S3 circuit requires degree 1..=256 and nonempty domains".into());
    }
    let limit = BigUint::one() << n;
    if left.iter().chain(right).any(|x| x >= &limit) {
        return Err("domain abscissa exceeds field degree".into());
    }
    let mut solver = Solver::new((3 * n + n * n) as u32);
    let x1 = |i: usize| (i + 1) as u32;
    let x2 = |i: usize| (n + i + 1) as u32;
    let p = |i: usize| (2 * n + i + 1) as u32;
    let and = |i: usize, j: usize| (3 * n + i * n + j + 1) as u32;

    // Each AND variable is exactly x1_i * x2_j, including the reverse
    // implication needed to exclude spurious SAT models.
    for i in 0..n {
        for j in 0..n {
            let (a, c, q) = (x1(i) as i32, x2(j) as i32, and(i, j) as i32);
            solver.add_clause(vec![-q, a]);
            solver.add_clause(vec![-q, c]);
            solver.add_clause(vec![q, -a, -c]);
        }
    }

    // z^k modulo the declared irreducible polynomial, for k <= 2n-2.
    let mut powers = Vec::with_capacity(2 * n - 1);
    let mut power = BigUint::one();
    for _ in 0..(2 * n - 1) {
        powers.push(power.clone());
        power <<= 1usize;
        if power.bit(n as u64) {
            power.set_bit(n as u64, false);
            for &term in &irr.low_terms {
                if term as usize >= n {
                    return Err("invalid field reduction term".into());
                }
                let old = power.bit(term as u64);
                power.set_bit(term as u64, !old);
            }
        }
    }
    let mut product_rows = vec![Vec::new(); n];
    for i in 0..n {
        for j in 0..n {
            for t in 0..n {
                if powers[i + j].bit(t as u64) {
                    product_rows[t].push(and(i, j));
                }
            }
        }
    }
    for (t, row) in product_rows.iter_mut().enumerate() {
        row.push(p(t));
        solver.add_xor(row, false);
    }

    // S3=(x1+x2)^2*x3^2 + (x1*x2)*x3 + (x1*x2)^2 + b.
    // The final two terms are linear in the product bits p_i. Construct
    // their field-linear maps from exact basis-vector arithmetic.
    let x3_sq = x3.square(irr);
    let mut equations = vec![Vec::new(); n];
    for i in 0..n {
        let basis = F2mElement::from_bit_positions(&[i as u32], irr.degree);
        let squared = basis.square(irr);
        let a = squared.mul(&x3_sq, irr).to_biguint();
        let bc = basis.mul(x3, irr).add(&squared).to_biguint();
        for t in 0..n {
            if a.bit(t as u64) {
                equations[t].extend([x1(i), x2(i)]);
            }
            if bc.bit(t as u64) {
                equations[t].push(p(i));
            }
        }
    }
    let b_bits = b.to_biguint();
    for (t, row) in equations.iter().enumerate() {
        solver.add_xor(row, b_bits.bit(t as u64));
    }

    let mut left_codes = left.to_vec();
    left_codes.sort_unstable();
    left_codes.dedup();
    let mut right_codes = right.to_vec();
    right_codes.sort_unstable();
    right_codes.dedup();
    add_coordinate_domain_big(&mut solver, 0, n, &left_codes);
    add_coordinate_domain_big(&mut solver, n, n, &right_codes);
    Ok(WideS3DomainEncoding {
        solver,
        n: irr.degree,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::BinaryPoint;
    use crate::cryptanalysis::binary_semaev::binary_semaev_s3;
    use crate::cryptanalysis::ecc2k130_index_calculus::{
        curve, projected_hamming_weight_two_factor_base,
    };
    use crate::cryptanalysis::sat::SolveResult;

    #[test]
    fn exact_curve_constructed_pair_and_negative_coordinate() {
        let kc = curve().unwrap();
        let fb = projected_hamming_weight_two_factor_base(&kc).unwrap();
        let first = fb
            .points
            .iter()
            .find(|point| matches!(point, BinaryPoint::Affine { x, .. } if x.to_biguint().bit(100)))
            .unwrap();
        let BinaryPoint::Affine { x: first_x, .. } = first else {
            unreachable!()
        };
        let second = fb
            .points
            .iter()
            .find(|point| {
                matches!(point, BinaryPoint::Affine { x, .. }
                if x.to_biguint().bit(100) && x != first_x)
            })
            .unwrap();
        let sum = kc.add(first, second);
        let (
            BinaryPoint::Affine { x: x1, .. },
            BinaryPoint::Affine { x: x2, .. },
            BinaryPoint::Affine { x: x3, .. },
        ) = (first, second, &sum)
        else {
            panic!("selected pair did not produce affine points");
        };
        let domain1 = [x1.to_biguint()];
        let domain2 = [x2.to_biguint()];
        let mut positive =
            encode_s3_finite_domain(&kc.curve.irreducible, &kc.curve.b, x3, &domain1, &domain2)
                .unwrap();
        assert_eq!(positive.solver.solve(), SolveResult::Sat);
        let decoded = positive.decode();
        assert_eq!(decoded[0], *x1);
        assert_eq!(decoded[1], *x2);
        assert!(binary_semaev_s3(x1, x2, x3, &kc.curve.b, &kc.curve.irreducible).is_zero());
        assert_eq!(kc.add(first, second), sum);

        let mut wrong_x = x3.clone();
        wrong_x = wrong_x.add(&F2mElement::one(kc.n));
        if binary_semaev_s3(x1, x2, &wrong_x, &kc.curve.b, &kc.curve.irreducible).is_zero() {
            wrong_x = wrong_x.add(&F2mElement::from_bit_positions(&[1], kc.n));
        }
        assert!(!binary_semaev_s3(x1, x2, &wrong_x, &kc.curve.b, &kc.curve.irreducible).is_zero());
        let mut negative = encode_s3_finite_domain(
            &kc.curve.irreducible,
            &kc.curve.b,
            &wrong_x,
            &domain1,
            &domain2,
        )
        .unwrap();
        assert_eq!(negative.solver.solve(), SolveResult::Unsat);
    }
}
