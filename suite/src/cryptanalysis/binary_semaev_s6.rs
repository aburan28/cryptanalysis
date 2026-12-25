//! Five-slot binary Semaev control. The two quartics are joined by their
//! Sylvester resultant; the small Boolean descent is an exhaustive oracle.
//! It is deliberately bounded to five one-bit slots and is not a degree-131
//! relation search.

use std::collections::BTreeMap;

use num_bigint::BigUint;
use num_traits::{One, Zero};

use crate::binary_ecc::{curve::point_neg, BinaryPoint, F2mElement, IrreduciblePoly};
use crate::cryptanalysis::binary_semaev_s4::AnfPoly;
use crate::cryptanalysis::ecc2k130_index_calculus::{
    self, adjacent_frobenius_sum_x, CheckpointBasis, DEGREE,
};
use crate::cryptanalysis::koblitz_index_calculus::{points_with_x, KoblitzCurve};

fn s4_coefficients(x: [&F2mElement; 3], irr: &IrreduciblePoly) -> [F2mElement; 5] {
    let [x1, x2, x3] = x;
    let a = x1.add(x2).add(x3);
    let b = x1.mul(x2, irr).add(&x1.mul(x3, irr)).add(&x2.mul(x3, irr));
    let c = x1.mul(x2, irr).mul(x3, irr);
    let a2 = a.square(irr);
    let b2 = b.square(irr);
    let c2 = c.square(irr);
    let one = F2mElement::one(irr.degree);
    [
        a2.square(irr).add(&c2.square(irr)).add(&c2),
        c.mul(&a2.add(&c2), irr),
        b2.add(&a2.mul(&c2, irr)),
        c.mul(&one.add(&b2), irr),
        one.add(&b2.square(irr)).add(&c2),
    ]
}

/// Evaluate `S6(x1,...,x6)` for the binary Koblitz curve with `b=1`.
/// The subset recurrence computes the characteristic-two determinant of the
/// 8 by 8 Sylvester matrix without field inversions.
pub fn s6_eval(xs: [&F2mElement; 6], irr: &IrreduciblePoly) -> F2mElement {
    let left = s4_coefficients([xs[0], xs[1], xs[2]], irr);
    let right = s4_coefficients([xs[3], xs[4], xs[5]], irr);
    let zero = F2mElement::zero(irr.degree);
    let mut matrix: [[F2mElement; 8]; 8] =
        std::array::from_fn(|_| std::array::from_fn(|_| zero.clone()));
    for shift in 0..4 {
        for degree in 0..=4 {
            matrix[shift][shift + degree] = left[4 - degree].clone();
            matrix[4 + shift][shift + degree] = right[4 - degree].clone();
        }
    }
    let mut dp = vec![zero; 256];
    dp[0] = F2mElement::one(irr.degree);
    for mask in 1usize..256 {
        let row = mask.count_ones() as usize - 1;
        let mut value = F2mElement::zero(irr.degree);
        for col in 0..8 {
            if mask & (1 << col) != 0 {
                value = value.add(&dp[mask ^ (1 << col)].mul(&matrix[row][col], irr));
            }
        }
        dp[mask] = value;
    }
    dp[255].clone()
}

/// Exhaustively descend five binary choices `x_i = slots[i] + bit_i*delta[i]`.
/// Returns one ANF equation per field coordinate. Its 32 evaluations make it
/// a toy correctness oracle, not a scalable symbolic descent.
pub fn five_bit_descent(
    slots: &[F2mElement; 5],
    deltas: &[F2mElement; 5],
    target_x: &F2mElement,
    irr: &IrreduciblePoly,
) -> Vec<AnfPoly> {
    let mut truth = vec![[false; 32]; irr.degree as usize];
    for assignment in 0..32usize {
        let chosen: [F2mElement; 5] = std::array::from_fn(|i| {
            if assignment & (1 << i) == 0 {
                slots[i].clone()
            } else {
                slots[i].add(&deltas[i])
            }
        });
        let xs = [
            &chosen[0], &chosen[1], &chosen[2], &chosen[3], &chosen[4], target_x,
        ];
        let bits = s6_eval(xs, irr).to_biguint();
        for (coordinate, row) in truth.iter_mut().enumerate() {
            row[assignment] = bits.bit(coordinate as u64);
        }
    }
    truth
        .into_iter()
        .map(|mut row| {
            for bit in 0..5 {
                for mask in 0..32 {
                    if mask & (1 << bit) != 0 {
                        row[mask] ^= row[mask ^ (1 << bit)];
                    }
                }
            }
            let mut polynomial = AnfPoly::zero();
            for (mask, coefficient) in row.into_iter().enumerate() {
                if coefficient {
                    let mut monomial = AnfPoly::one();
                    for bit in 0..5 {
                        if mask & (1 << bit) != 0 {
                            monomial = monomial.mul(&AnfPoly::var(bit));
                        }
                    }
                    polynomial.xor_assign(&monomial);
                }
            }
            polynomial
        })
        .collect()
}

/// An independently replayed five-point row. Each `(x, c)` means `c` times
/// the canonical rational point with abscissa `x`; coefficients are modulo
/// the published prime subgroup order and include Frobenius signs.
pub struct ProjectedFiveWitness {
    pub points: [BinaryPoint; 5],
    pub signed_frobenius_row: Vec<(BigUint, BigUint)>,
    pub adjacent_branches: [bool; 5],
}

fn signed_frobenius_term(
    curve: &KoblitzCurve,
    point: &BinaryPoint,
) -> Result<(BigUint, BigUint, BinaryPoint), String> {
    let mut current = point.clone();
    let mut smallest = None;
    for _ in 0..DEGREE {
        let BinaryPoint::Affine { x, .. } = &current else {
            return Err("projected orbit contains the identity".into());
        };
        let bits = x.to_biguint();
        if smallest.as_ref().is_none_or(|old: &BigUint| bits < *old) {
            smallest = Some(bits);
        }
        current = curve.frobenius(&current);
    }
    if current != *point {
        return Err("Frobenius orbit did not close".into());
    }
    let column_x = smallest.ok_or("empty Frobenius orbit")?;
    let x = F2mElement::from_biguint(&column_x, DEGREE);
    let canonical = points_with_x(&curve.curve, &x)
        .into_iter()
        .min_by_key(|p| match p {
            BinaryPoint::Affine { y, .. } => y.to_biguint(),
            BinaryPoint::Infinity => BigUint::zero(),
        })
        .ok_or("canonical Frobenius abscissa has no rational lift")?;
    let mut transported = canonical.clone();
    let mut coefficient = BigUint::one();
    for _ in 0..DEGREE {
        if transported == *point {
            return Ok((column_x, coefficient, canonical));
        }
        if point_neg(&transported) == *point {
            return Ok((column_x, &curve.subgroup_order - &coefficient, canonical));
        }
        transported = curve.frobenius(&transported);
        coefficient = coefficient * &curve.lambda % &curve.subgroup_order;
    }
    Err("point is outside its signed Frobenius orbit".into())
}

/// Verify five claimed cofactor-projected normal-coordinate seeds against a
/// coordinate-input ECC2K-130 target. S6 is checked over the exact field;
/// every accepted witness is also replayed by group addition and reduced to
/// signed Frobenius columns. This verifies candidates, but does not find them.
pub fn verify_projected_five_sum(
    target: &BinaryPoint,
    seeds: &[BigUint; 5],
    max_weight: u32,
) -> Result<Option<ProjectedFiveWitness>, String> {
    verify_projected_five_sum_with_adjacent(target, seeds, &[false; 5], max_weight)
}

/// Verify five seeds whose selected leaves may be `P+Frob(P)`. The returned
/// signed row remains on the original projected factor-log columns.
pub fn verify_projected_five_sum_with_adjacent(
    target: &BinaryPoint,
    seeds: &[BigUint; 5],
    adjacent_branches: &[bool; 5],
    max_weight: u32,
) -> Result<Option<ProjectedFiveWitness>, String> {
    if max_weight > DEGREE {
        return Err("normal-weight cap exceeds field degree".into());
    }
    let curve = ecc2k130_index_calculus::curve()?;
    if target == &BinaryPoint::Infinity
        || !curve.curve.is_on_curve(target)
        || curve.mul(target, &curve.subgroup_order) != BinaryPoint::Infinity
    {
        return Err("five-sum target must be a nonzero prime-subgroup point".into());
    }
    let basis = CheckpointBasis::new()?;
    let mut choices = Vec::with_capacity(5);
    let mut source_choices = Vec::with_capacity(5);
    let mut projected_xs = Vec::with_capacity(5);
    for (seed, adjacent) in seeds.iter().zip(adjacent_branches) {
        if seed.bits() > u64::from(DEGREE) || seed.count_ones() > u64::from(max_weight) {
            return Err("seed exceeds normal-coordinate width or weight cap".into());
        }
        let x = basis.from_coordinates(seed)?;
        let projected: Vec<BinaryPoint> = points_with_x(&curve.curve, &x)
            .iter()
            .map(|point| curve.mul(point, &BigUint::from(4u8)))
            .filter(|point| *point != BinaryPoint::Infinity)
            .collect();
        let Some(BinaryPoint::Affine { x, .. }) = projected.first() else {
            return Ok(None);
        };
        let chosen_x = if *adjacent {
            adjacent_frobenius_sum_x(x, &curve)?
        } else {
            x.clone()
        };
        projected_xs.push(chosen_x);
        let chosen: Vec<_> = projected
            .iter()
            .map(|point| {
                if *adjacent {
                    curve.add(point, &curve.frobenius(point))
                } else {
                    point.clone()
                }
            })
            .collect();
        if chosen.iter().any(|point| *point == BinaryPoint::Infinity) {
            return Err("adjacent branch produced identity".into());
        }
        source_choices.push(projected);
        choices.push(chosen);
    }
    for mask in 0..32usize {
        let points: [BinaryPoint; 5] = std::array::from_fn(|i| {
            choices[i][((mask >> i) & 1).min(choices[i].len() - 1)].clone()
        });
        let sum = points
            .iter()
            .fold(BinaryPoint::Infinity, |acc, point| curve.add(&acc, point));
        if &sum != target {
            continue;
        }
        let BinaryPoint::Affine { x: target_x, .. } = target else {
            unreachable!()
        };
        if !s6_eval(
            [
                &projected_xs[0],
                &projected_xs[1],
                &projected_xs[2],
                &projected_xs[3],
                &projected_xs[4],
                target_x,
            ],
            &curve.curve.irreducible,
        )
        .is_zero()
        {
            return Err("exact group witness failed the independent S6 check".into());
        }
        let mut columns: BTreeMap<BigUint, (BigUint, BinaryPoint)> = BTreeMap::new();
        for (i, point) in points.iter().enumerate() {
            let source = &source_choices[i][((mask >> i) & 1).min(source_choices[i].len() - 1)];
            let fold_point = if adjacent_branches[i] { source } else { point };
            let (key, mut coefficient, representative) = signed_frobenius_term(&curve, fold_point)?;
            if adjacent_branches[i] {
                coefficient =
                    coefficient * (&curve.lambda + BigUint::one()) % &curve.subgroup_order;
            }
            let entry = columns
                .entry(key)
                .or_insert_with(|| (BigUint::zero(), representative));
            entry.0 = (&entry.0 + coefficient) % &curve.subgroup_order;
        }
        let mut row_sum = BinaryPoint::Infinity;
        let mut row = Vec::new();
        for (key, (coefficient, representative)) in columns {
            row_sum = curve.add(&row_sum, &curve.mul(&representative, &coefficient));
            if !coefficient.is_zero() {
                row.push((key, coefficient));
            }
        }
        if &row_sum != target {
            return Err("signed Frobenius row failed group replay".into());
        }
        return Ok(Some(ProjectedFiveWitness {
            points,
            signed_frobenius_row: row,
            adjacent_branches: *adjacent_branches,
        }));
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::curve::{point_add, BinaryCurve, BinaryPoint};
    use crate::cryptanalysis::ecc2k130_index_calculus;
    use num_bigint::BigUint;

    #[test]
    fn five_slot_s6_descent_matches_group_witness_and_direct_truth_table() {
        let irr = IrreduciblePoly {
            degree: 7,
            low_terms: vec![0, 1],
        };
        let e = |v: u32| F2mElement::from_biguint(&BigUint::from(v), 7);
        let generator = BinaryPoint::Affine { x: e(12), y: e(17) };
        let curve = BinaryCurve {
            m: 7,
            irreducible: irr.clone(),
            a: e(0),
            b: e(1),
            generator: generator.clone(),
            order: BigUint::from(1u8),
            cofactor: BigUint::from(1u8),
        };
        assert!(curve.is_on_curve(&generator));
        let mut multiple = BinaryPoint::Infinity;
        let mut sum = BinaryPoint::Infinity;
        let slots: [F2mElement; 5] = std::array::from_fn(|_| e(0));
        let mut slots = slots;
        for slot in &mut slots {
            multiple = point_add(&curve, &multiple, &generator);
            let BinaryPoint::Affine { x, .. } = &multiple else {
                panic!("unexpected infinity")
            };
            *slot = x.clone();
            sum = point_add(&curve, &sum, &multiple);
        }
        let BinaryPoint::Affine { x: target_x, .. } = sum else {
            panic!("unexpected infinity")
        };
        let deltas = std::array::from_fn(|_| e(1));
        let equations = five_bit_descent(&slots, &deltas, &target_x, &irr);
        assert_eq!(equations.len(), 7);
        let mut solutions = 0;
        for mask in 0..32usize {
            let chosen: [F2mElement; 5] = std::array::from_fn(|i| {
                if mask & (1 << i) == 0 {
                    slots[i].clone()
                } else {
                    slots[i].add(&deltas[i])
                }
            });
            let value = s6_eval(
                [
                    &chosen[0], &chosen[1], &chosen[2], &chosen[3], &chosen[4], &target_x,
                ],
                &irr,
            );
            let assignment: [bool; 5] = std::array::from_fn(|i| mask & (1 << i) != 0);
            assert_eq!(
                equations.iter().all(|p| !p.eval(&assignment)),
                value.is_zero()
            );
            solutions += usize::from(value.is_zero());
        }
        assert!(s6_eval(
            [&slots[0], &slots[1], &slots[2], &slots[3], &slots[4], &target_x],
            &irr
        )
        .is_zero());
        assert_eq!(solutions, 3);
    }

    #[test]
    fn s6_exact_ecc2k130_group_witness() {
        let curve = ecc2k130_index_calculus::curve().unwrap();
        let mut sum = BinaryPoint::Infinity;
        let mut xs = Vec::new();
        for scalar in 1u8..=5 {
            let point = curve.mul(&curve.curve.generator, &BigUint::from(scalar));
            let BinaryPoint::Affine { x, .. } = &point else {
                panic!("unexpected infinity")
            };
            xs.push(x.clone());
            sum = curve.add(&sum, &point);
        }
        let BinaryPoint::Affine { x: target_x, .. } = sum else {
            panic!("unexpected infinity")
        };
        assert!(s6_eval(
            [&xs[0], &xs[1], &xs[2], &xs[3], &xs[4], &target_x],
            &curve.curve.irreducible
        )
        .is_zero());
    }

    #[test]
    fn projected_five_seed_witness_replays_signed_frobenius_row() {
        let curve = ecc2k130_index_calculus::curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let mut seeds = Vec::new();
        let mut points = Vec::new();
        for tail in 1..DEGREE - 3 {
            let coordinate = BigUint::one()
                | (BigUint::one() << tail)
                | (BigUint::one() << (tail + 1))
                | (BigUint::one() << (tail + 2))
                | (BigUint::one() << (tail + 3));
            let x = basis.from_coordinates(&coordinate).unwrap();
            if let Some(lift) = points_with_x(&curve.curve, &x).first() {
                let point = curve.mul(lift, &BigUint::from(4u8));
                if point != BinaryPoint::Infinity {
                    seeds.push(coordinate);
                    points.push(point);
                }
            }
            if seeds.len() == 5 {
                break;
            }
        }
        let target = points
            .iter()
            .fold(BinaryPoint::Infinity, |acc, point| curve.add(&acc, point));
        assert_ne!(target, BinaryPoint::Infinity);
        let seeds: [BigUint; 5] = seeds.try_into().unwrap();
        let verified = verify_projected_five_sum(&target, &seeds, 5)
            .unwrap()
            .expect("constructed five-sum witness");
        assert_eq!(
            verified
                .points
                .iter()
                .fold(BinaryPoint::Infinity, |acc, point| curve.add(&acc, point)),
            target
        );
        assert!(!verified.signed_frobenius_row.is_empty());
        let public_target = ecc2k130_index_calculus::target(&curve).unwrap();
        assert!(verify_projected_five_sum(&public_target, &seeds, 5)
            .unwrap()
            .is_none());

        let adjacent_branches = [false, true, false, true, false];
        let adjacent_points: [BinaryPoint; 5] = std::array::from_fn(|i| {
            if adjacent_branches[i] {
                curve.add(&points[i], &curve.frobenius(&points[i]))
            } else {
                points[i].clone()
            }
        });
        let adjacent_target = adjacent_points
            .iter()
            .fold(BinaryPoint::Infinity, |acc, point| curve.add(&acc, point));
        let adjacent = verify_projected_five_sum_with_adjacent(
            &adjacent_target,
            &seeds,
            &adjacent_branches,
            5,
        )
        .unwrap()
        .expect("adjacent five-sum witness");
        assert_eq!(adjacent.points, adjacent_points);
        assert_eq!(adjacent.adjacent_branches, adjacent_branches);
        assert!(!adjacent.signed_frobenius_row.is_empty());
        assert!(verify_projected_five_sum_with_adjacent(
            &public_target,
            &seeds,
            &adjacent_branches,
            5,
        )
        .unwrap()
        .is_none());
    }
}
