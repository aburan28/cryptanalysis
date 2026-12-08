//! Mixed geometric Frobenius charts for point-decomposition controls.
//!
//! A chart is not a full orbit-union decomposition oracle: callers must
//! enumerate every required relative shift and verify lifted point witnesses.
use crate::binary_ecc::{F2mElement, IrreduciblePoly};
use crate::cryptanalysis::koblitz_groebner::{sym_semaev_s3, FieldStructure, SymElement};
use crate::cryptanalysis::pq_groebner_f2::F2BoolPoly;

/// Bases `span(z, ..., z^ell)` and its `2^shift` Frobenius image.
pub fn geometric_chart(
    irr: &IrreduciblePoly,
    ell: u32,
    shift: u32,
) -> Result<(Vec<F2mElement>, Vec<F2mElement>), String> {
    if ell == 0 || ell >= irr.degree || shift >= irr.degree {
        return Err("invalid chart dimension or Frobenius shift".into());
    }
    let seed: Vec<_> = (1..=ell)
        .map(|i| F2mElement::from_bit_positions(&[i], irr.degree))
        .collect();
    let shifted = seed.iter().map(|v| v.square_k_times(shift, irr)).collect();
    Ok((seed, shifted))
}

/// Rank over F2 of elements in the declared field representation.
pub fn field_span_dimension(elements: &[F2mElement], n: u32) -> usize {
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; n as usize];
    let mut rank = 0;
    for element in elements {
        let mut bits = element.raw_bits().to_vec();
        bits.resize((n as usize).div_ceil(64), 0);
        for bit in (0..n as usize).rev() {
            if (bits[bit / 64] >> (bit % 64)) & 1 == 0 {
                continue;
            }
            if let Some(pivot) = &pivots[bit] {
                for (x, y) in bits.iter_mut().zip(pivot) {
                    *x ^= y;
                }
            } else {
                pivots[bit] = Some(bits);
                rank += 1;
                break;
            }
        }
    }
    rank
}

/// Dimensions of `span(V+W)` and `span(V W)` using actual field arithmetic.
pub fn chart_dimensions(
    v: &[F2mElement],
    w: &[F2mElement],
    irr: &IrreduciblePoly,
) -> (usize, usize) {
    let union: Vec<_> = v.iter().chain(w).cloned().collect();
    let products: Vec<_> = v
        .iter()
        .flat_map(|a| w.iter().map(move |b| a.mul(b, irr)))
        .collect();
    (
        field_span_dimension(&union, irr.degree),
        field_span_dimension(&products, irr.degree),
    )
}

/// The exact Boolean S3 equations for a mixed chart on the existing <=63-bit
/// symbolic field backend. Returned roots still need point lifting and replay.
pub fn mixed_s3(
    v: &[F2mElement],
    w: &[F2mElement],
    target_x: &F2mElement,
    b: &F2mElement,
    st: &FieldStructure,
) -> Result<Vec<F2BoolPoly>, String> {
    let n_vars = v.len() + w.len();
    if st.n > 63 || n_vars > 63 {
        return Err("symbolic backend supports at most 63 field bits and variables".into());
    }
    let x = SymElement::from_subspace_vars(v, 0, st.n, n_vars);
    let y = SymElement::from_subspace_vars(w, v.len(), st.n, n_vars);
    let target = SymElement::constant(target_x, st.n, n_vars);
    Ok(sym_semaev_s3(&x, &y, &target, b, st))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::BinaryPoint;
    use crate::cryptanalysis::koblitz_groebner::solving_degree;
    use crate::cryptanalysis::koblitz_index_calculus::{points_with_x, KoblitzCurve};
    use num_traits::ToPrimitive;

    fn element(bits: u64, n: u32) -> F2mElement {
        F2mElement::from_bit_positions(
            &(0..n).filter(|i| bits & (1 << i) != 0).collect::<Vec<_>>(),
            n,
        )
    }

    fn value(basis: &[F2mElement], bits: u64, n: u32) -> F2mElement {
        basis
            .iter()
            .enumerate()
            .fold(F2mElement::zero(n), |acc, (i, v)| {
                if bits & (1 << i) != 0 {
                    acc.add(v)
                } else {
                    acc
                }
            })
    }

    #[test]
    fn exact_131_chart_dimensions() {
        let irr = IrreduciblePoly {
            degree: 131,
            low_terms: vec![0, 1, 2, 13],
        };
        let (v, w) = geometric_chart(&irr, 16, 1).unwrap();
        assert_eq!(chart_dimensions(&v, &w, &irr), (24, 46));
        // z^1..z^16 union z^2,z^4,..,z^32 has 24 exponents;
        // i+2j with 1<=i,j<=16 fills 3..48, hence 46 exponents.
    }

    #[test]
    fn all_subgroup_point_coordinates_match_exhaustive_group_addition() {
        check_subgroup_point_coordinates(2, false);
    }

    #[test]
    fn wider_chart_has_a_positive_group_witness() {
        check_subgroup_point_coordinates(4, true);
    }

    fn check_subgroup_point_coordinates(ell: u32, require_positive: bool) {
        let kc = KoblitzCurve::new(0, 7).expect("K_0 over F_2^7");
        let irr = &kc.curve.irreducible;
        let st = FieldStructure::new(7, irr);
        let r = kc.subgroup_order.to_u64().unwrap();
        let mut target = BinaryPoint::Infinity;
        let mut positives = 0;
        for _ in 1..r {
            target = kc.add(&target, kc.generator());
            let target_x = match &target {
                BinaryPoint::Affine { x, .. } => x,
                _ => panic!("unexpected identity"),
            };
            let mut found = Vec::new();
            for shift in 0..=2 {
                let (v, w) = geometric_chart(irr, ell, shift).unwrap();
                let equations = mixed_s3(&v, &w, target_x, &F2mElement::one(7), &st).unwrap();
                let mut group_result = false;
                let mut filtered_result = false;
                for assignment in 0..(1u64 << (2 * ell)) {
                    let x = value(&v, assignment & ((1 << ell) - 1), 7);
                    let y = value(&w, assignment >> ell, 7);
                    let polynomial_pass = equations.iter().all(|eq| {
                        eq.terms
                            .iter()
                            .filter(|m| m.mask & assignment == m.mask)
                            .count()
                            % 2
                            == 0
                    });
                    for left in points_with_x(&kc.curve, &x) {
                        if kc.mul(&left, &kc.subgroup_order) != BinaryPoint::Infinity {
                            continue;
                        }
                        for right in points_with_x(&kc.curve, &y) {
                            if kc.mul(&right, &kc.subgroup_order) != BinaryPoint::Infinity {
                                continue;
                            }
                            if kc.add(&left, &right) == target {
                                group_result = true;
                                if polynomial_pass {
                                    filtered_result = true;
                                }
                            }
                        }
                    }
                }
                assert_eq!(
                    filtered_result, group_result,
                    "target={target:?} shift={shift}"
                );
                positives += usize::from(group_result);
                found.push((
                    group_result,
                    solving_degree(&equations, (2 * ell) as usize, 4).0,
                ));
            }
            println!("point={target:?} shift_found_degree={found:?}");
        }
        assert!(
            !require_positive || positives > 0,
            "positive-control chart had no subgroup relations"
        );
    }

    #[test]
    fn mixed_equations_match_field_arithmetic_and_report_degree_controls() {
        let irr = IrreduciblePoly {
            degree: 7,
            low_terms: vec![0, 1],
        };
        let st = FieldStructure::new(7, &irr);
        let one = F2mElement::one(7);
        for x_r in 0..128u64 {
            let target = element(x_r, 7);
            let mut outcomes = Vec::new();
            for shift in 0..=2 {
                let (v, w) = geometric_chart(&irr, 2, shift).unwrap();
                let equations = mixed_s3(&v, &w, &target, &one, &st).unwrap();
                for assignment in 0..16u64 {
                    let x = value(&v, assignment & 3, 7);
                    let y = value(&w, assignment >> 2, 7);
                    let xy = x.mul(&y, &irr);
                    let direct = x
                        .add(&y)
                        .square(&irr)
                        .mul(&target.square(&irr), &irr)
                        .add(&xy.mul(&target, &irr))
                        .add(&xy.square(&irr))
                        .add(&one);
                    for (i, equation) in equations.iter().enumerate() {
                        let bit = equation
                            .terms
                            .iter()
                            .filter(|m| m.mask & assignment == m.mask)
                            .count()
                            % 2;
                        assert_eq!(
                            bit as u64,
                            (direct.raw_bits()[0] >> i) & 1,
                            "target={x_r} shift={shift} assignment={assignment} coordinate={i}"
                        );
                    }
                }
                outcomes.push(solving_degree(&equations, 4, 4).0);
            }
            println!("target={x_r} shifts_0_1_2={outcomes:?}");
        }
    }
}
