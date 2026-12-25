//! Exact-width S3 search over two implicit cofactor-projected normal-weight
//! domains. A model is only a candidate until rational lifts and the group
//! sum are replayed; this two-summand primitive is not a five-sum oracle.

use num_bigint::BigUint;
use num_traits::{One, Zero};

use crate::binary_ecc::{BinaryPoint, F2mElement, IrreduciblePoly};
use crate::cryptanalysis::ecc2k130_index_calculus::{CheckpointBasis, DEGREE};
use crate::cryptanalysis::koblitz_index_calculus::{points_with_x, KoblitzCurve};
use crate::cryptanalysis::projected_weight_sat::{
    add_at_most, add_linear_map, add_product, frobenius_rows, CorrelatedFrobeniusProduct,
    ProductAdder,
};
use crate::cryptanalysis::sat::{SolveResult, Solver};

#[derive(Clone, Copy)]
pub(crate) struct Side {
    pub(crate) normal: u32,
    pub(crate) projected_x: u32,
}

/// A pair whose projected rational lifts sum exactly to the requested target.
pub struct VerifiedProjectedPair {
    pub seed_coordinates: [BigUint; 2],
    pub points: [BinaryPoint; 2],
}

/// A bounded search distinguishes a proved empty domain from an exhausted
/// candidate budget or an exhausted SAT conflict budget.
pub enum PairSearch {
    Witness(Box<VerifiedProjectedPair>),
    Unsat,
    Exhausted,
}

pub struct ProjectedS3Encoding {
    pub solver: Solver,
    sides: [Side; 2],
    #[cfg(test)]
    pair_product: u32,
    target: BinaryPoint,
}

pub(crate) fn model_field(model: &[bool], first: u32) -> BigUint {
    let mut bits = BigUint::zero();
    for i in 0..DEGREE {
        if model[(first + i - 1) as usize] {
            bits.set_bit(i as u64, true);
        }
    }
    bits
}

pub(crate) fn allocate_field(solver: &mut Solver) -> u32 {
    *solver.add_vars(DEGREE).start()
}

pub(crate) fn conversion_rows() -> Result<Vec<Vec<usize>>, String> {
    let conversion = CheckpointBasis::new()?;
    let mut rows = vec![Vec::new(); DEGREE as usize];
    for i in 0..DEGREE as usize {
        let image = conversion
            .from_coordinates(&(BigUint::one() << i))?
            .to_biguint();
        for (t, row) in rows.iter_mut().enumerate() {
            if image.bit(t as u64) {
                row.push(i);
            }
        }
    }
    Ok(rows)
}

/// Append a variable-target version of the inversion-free projection identity
/// `x*(u^12+u^4)=u^16+u^8+1`. Without a rational point for `x`, this identity
/// permits nonrational seed lifts; `replay_model` filters those models.
pub(crate) fn add_side(
    solver: &mut Solver,
    irr: &IrreduciblePoly,
    conversion: &[Vec<usize>],
    f4: &[Vec<usize>],
    f8: &[Vec<usize>],
    f16: &[Vec<usize>],
    max_weight: usize,
) -> Side {
    add_side_with_product(
        solver,
        irr,
        conversion,
        f4,
        f8,
        f16,
        max_weight,
        add_product,
    )
}

pub(crate) fn add_side_with_product(
    solver: &mut Solver,
    irr: &IrreduciblePoly,
    conversion: &[Vec<usize>],
    f4: &[Vec<usize>],
    f8: &[Vec<usize>],
    f16: &[Vec<usize>],
    max_weight: usize,
    product_adder: ProductAdder,
) -> Side {
    add_side_with_source_product(
        solver,
        irr,
        conversion,
        f4,
        f8,
        f16,
        max_weight,
        product_adder,
        None,
    )
}

pub(crate) fn add_side_with_source_product(
    solver: &mut Solver,
    irr: &IrreduciblePoly,
    conversion: &[Vec<usize>],
    f4: &[Vec<usize>],
    f8: &[Vec<usize>],
    f16: &[Vec<usize>],
    max_weight: usize,
    product_adder: ProductAdder,
    correlated_source: Option<&CorrelatedFrobeniusProduct>,
) -> Side {
    let normal = allocate_field(solver);
    let u = allocate_field(solver);
    let u4 = allocate_field(solver);
    let u8 = allocate_field(solver);
    let product = allocate_field(solver);
    let denominator = allocate_field(solver);
    let projected_x = allocate_field(solver);
    let projected_product = allocate_field(solver);
    add_linear_map(solver, normal, u, conversion);
    add_linear_map(solver, u, u4, f4);
    add_linear_map(solver, u, u8, f8);
    if let Some(correlated) = correlated_source {
        correlated.add(solver, normal, product);
    } else {
        product_adder(solver, u4, u8, Some(product), false, irr);
    }
    for t in 0..DEGREE {
        solver.add_xor(&[denominator + t, product + t, u4 + t], false);
    }
    product_adder(
        solver,
        projected_x,
        denominator,
        Some(projected_product),
        false,
        irr,
    );
    for (t, row) in f16.iter().enumerate() {
        let mut equation = vec![projected_product + t as u32, u8 + t as u32];
        equation.extend(row.iter().map(|i| u + *i as u32));
        solver.add_xor(&equation, t == 0);
    }
    let normal_lits: Vec<u32> = (0..DEGREE).map(|i| normal + i).collect();
    add_at_most(solver, &normal_lits, max_weight);
    Side {
        normal,
        projected_x,
    }
}

/// Build the exact GF(2^131) S3 relation for two implicit projected bases.
/// S3 is a necessary x-only condition; returned SAT assignments need the
/// independent group replay provided by `solve_verified`.
pub fn encode_projected_s3_pair(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
) -> Result<ProjectedS3Encoding, String> {
    if curve.n != DEGREE
        || curve.a != 0
        || curve.cofactor != BigUint::from(4u8)
        || curve.curve.b != F2mElement::one(DEGREE)
        || max_weight > DEGREE as usize
    {
        return Err("projected S3 requires ECC2K-130 K0".into());
    }
    let BinaryPoint::Affine { x: target_x, .. } = target else {
        return Err("S3 target must be a nonzero prime-subgroup point".into());
    };
    if !curve.curve.is_on_curve(target)
        || curve.mul(target, &curve.subgroup_order) != BinaryPoint::Infinity
    {
        return Err("S3 target must be a prime-subgroup point".into());
    }
    let irr = &curve.curve.irreducible;
    let conversion = conversion_rows()?;
    let f4 = frobenius_rows(irr, 2);
    let f8 = frobenius_rows(irr, 3);
    let f16 = frobenius_rows(irr, 4);
    let mut solver = Solver::new(0);
    let sides = std::array::from_fn(|_| {
        add_side(&mut solver, irr, &conversion, &f4, &f8, &f16, max_weight)
    });
    let pair_product = allocate_field(&mut solver);
    add_product(
        &mut solver,
        sides[0].projected_x,
        sides[1].projected_x,
        Some(pair_product),
        false,
        irr,
    );
    // S3=(x1+x2)^2*X^2+(x1*x2)*X+(x1*x2)^2+1.
    let target_squared = target_x.square(irr);
    let square = frobenius_rows(irr, 1);
    let n = DEGREE as usize;
    let mut equations = vec![Vec::new(); n];
    for i in 0..n {
        let basis = F2mElement::from_bit_positions(&[i as u32], DEGREE);
        let squared = basis.square(irr);
        let lhs = squared.mul(&target_squared, irr).to_biguint();
        let product_term = basis.mul(target_x, irr).to_biguint();
        for t in 0..n {
            if lhs.bit(t as u64) {
                equations[t].extend([
                    sides[0].projected_x + i as u32,
                    sides[1].projected_x + i as u32,
                ]);
            }
            if product_term.bit(t as u64) {
                equations[t].push(pair_product + i as u32);
            }
        }
    }
    for (t, row) in square.iter().enumerate() {
        equations[t].extend(row.iter().map(|i| pair_product + *i as u32));
        solver.add_xor(&equations[t], t == 0);
    }
    Ok(ProjectedS3Encoding {
        solver,
        sides,
        #[cfg(test)]
        pair_product,
        target: target.clone(),
    })
}

impl ProjectedS3Encoding {
    /// Fix one side's normal-coordinate seed for a deterministic control.
    pub fn fix_seed(&mut self, side: usize, coordinates: &BigUint) -> Result<(), String> {
        if side >= 2 || coordinates.bits() > u64::from(DEGREE) {
            return Err("invalid projected S3 seed".into());
        }
        for i in 0..DEGREE {
            let var = (self.sides[side].normal + i) as i32;
            self.solver
                .add_clause(vec![if coordinates.bit(i as u64) { var } else { -var }]);
        }
        Ok(())
    }

    /// Decode and independently replay one candidate using rational lifts,
    /// cofactor multiplication, and exact group addition.
    pub fn replay_model(
        &self,
        curve: &KoblitzCurve,
        target: &BinaryPoint,
    ) -> Result<Option<VerifiedProjectedPair>, String> {
        if target != &self.target {
            return Err("replay target differs from encoded S3 target".into());
        }
        let model = self.solver.model();
        let conversion = CheckpointBasis::new()?;
        let seeds = self.sides.map(|side| model_field(&model, side.normal));
        let mut choices = Vec::with_capacity(2);
        for (side, coordinates) in self.sides.iter().zip(&seeds) {
            let x = conversion.from_coordinates(coordinates)?;
            let projected_x =
                F2mElement::from_biguint(&model_field(&model, side.projected_x), DEGREE);
            let lifted = points_with_x(&curve.curve, &x)
                .iter()
                .map(|point| curve.mul(point, &BigUint::from(4u8)))
                .filter(|point| matches!(point, BinaryPoint::Affine { x, .. } if x == &projected_x))
                .collect::<Vec<_>>();
            if lifted.is_empty() {
                return Ok(None);
            }
            choices.push(lifted);
        }
        for first in &choices[0] {
            for second in &choices[1] {
                if &curve.add(first, second) == target {
                    return Ok(Some(VerifiedProjectedPair {
                        seed_coordinates: seeds,
                        points: [first.clone(), second.clone()],
                    }));
                }
            }
        }
        Ok(None)
    }

    /// Search up to `max_models` SAT candidates. A failed replay blocks the
    /// complete seed pair, while UNSAT is returned only after a SAT proof.
    pub fn solve_verified(
        &mut self,
        curve: &KoblitzCurve,
        target: &BinaryPoint,
        max_models: usize,
    ) -> Result<PairSearch, String> {
        for _ in 0..max_models {
            match self.solver.solve() {
                SolveResult::Unsat => return Ok(PairSearch::Unsat),
                SolveResult::Unknown => return Ok(PairSearch::Exhausted),
                SolveResult::Sat => {
                    if let Some(witness) = self.replay_model(curve, target)? {
                        return Ok(PairSearch::Witness(Box::new(witness)));
                    }
                    let model = self.solver.model();
                    let mut block = Vec::with_capacity(2 * DEGREE as usize);
                    for side in self.sides {
                        for i in 0..DEGREE {
                            let var = side.normal + i;
                            block.push(if model[(var - 1) as usize] {
                                -(var as i32)
                            } else {
                                var as i32
                            });
                        }
                    }
                    self.solver.reset_search();
                    self.solver.add_clause(block);
                }
            }
        }
        Ok(PairSearch::Exhausted)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_index_calculus::curve;

    fn fix_field(solver: &mut Solver, first: u32, value: &F2mElement) {
        let bits = value.to_biguint();
        for i in 0..DEGREE {
            let var = (first + i) as i32;
            solver.add_clause(vec![if bits.bit(i as u64) { var } else { -var }]);
        }
    }

    fn fix_side_witness(
        encoding: &mut ProjectedS3Encoding,
        side: usize,
        seed_x: &F2mElement,
        projected_x: &F2mElement,
        irr: &IrreduciblePoly,
    ) {
        let n = DEGREE;
        let first = encoding.sides[side].normal;
        let u4 = seed_x.square(irr).square(irr);
        let u8 = u4.square(irr);
        let product = u4.mul(&u8, irr);
        let denominator = product.add(&u4);
        let projected_product = projected_x.mul(&denominator, irr);
        for (start, value) in [
            (first + n, seed_x),
            (first + 2 * n, &u4),
            (first + 3 * n, &u8),
            (first + 4 * n, &product),
            (first + 5 * n, &denominator),
            (first + 6 * n, projected_x),
            (first + 7 * n, &projected_product),
        ] {
            fix_field(&mut encoding.solver, start, value);
        }
    }

    #[test]
    fn exact_curve_fixed_projected_pair_replays() {
        let kc = curve().unwrap();
        let conversion = CheckpointBasis::new().unwrap();
        let mut seeds = Vec::new();
        for tail in 1..DEGREE {
            let coordinates = BigUint::one() | (BigUint::one() << tail);
            let x = conversion.from_coordinates(&coordinates).unwrap();
            if let Some(lift) = points_with_x(&kc.curve, &x).first() {
                let projected = kc.mul(lift, &BigUint::from(4u8));
                if projected != BinaryPoint::Infinity {
                    seeds.push((coordinates, projected));
                }
            }
            if seeds.len() == 2 {
                break;
            }
        }
        let target = kc.add(&seeds[0].1, &seeds[1].1);
        assert_ne!(target, BinaryPoint::Infinity);
        let mut encoding = encode_projected_s3_pair(&kc, &target, 2).unwrap();
        encoding.fix_seed(0, &seeds[0].0).unwrap();
        encoding.fix_seed(1, &seeds[1].0).unwrap();
        for (side, (coordinates, point)) in seeds.iter().enumerate() {
            let seed_x = conversion.from_coordinates(coordinates).unwrap();
            let BinaryPoint::Affine { x, .. } = point else {
                unreachable!()
            };
            fix_side_witness(&mut encoding, side, &seed_x, x, &kc.curve.irreducible);
        }
        let (BinaryPoint::Affine { x: x1, .. }, BinaryPoint::Affine { x: x2, .. }) =
            (&seeds[0].1, &seeds[1].1)
        else {
            unreachable!()
        };
        let pair_product = x1.mul(x2, &kc.curve.irreducible);
        fix_field(&mut encoding.solver, encoding.pair_product, &pair_product);
        let PairSearch::Witness(witness) = encoding.solve_verified(&kc, &target, 1).unwrap() else {
            panic!("fixed projected pair should replay");
        };
        assert_eq!(
            witness.seed_coordinates,
            [seeds[0].0.clone(), seeds[1].0.clone()]
        );
        assert_eq!(kc.add(&witness.points[0], &witness.points[1]), target);

        let wrong_target = kc.mul(kc.generator(), &BigUint::from(17u8));
        let mut wrong = encode_projected_s3_pair(&kc, &wrong_target, 2).unwrap();
        wrong.fix_seed(0, &seeds[0].0).unwrap();
        wrong.fix_seed(1, &seeds[1].0).unwrap();
        for (side, (coordinates, point)) in seeds.iter().enumerate() {
            let seed_x = conversion.from_coordinates(coordinates).unwrap();
            let BinaryPoint::Affine { x, .. } = point else {
                unreachable!()
            };
            fix_side_witness(&mut wrong, side, &seed_x, x, &kc.curve.irreducible);
        }
        fix_field(&mut wrong.solver, wrong.pair_product, &pair_product);
        assert!(matches!(
            wrong.solve_verified(&kc, &wrong_target, 1).unwrap(),
            PairSearch::Unsat
        ));
    }

    #[test]
    #[ignore = "bounded separately: unrestricted constructed pair query is not a yield benchmark"]
    fn exact_curve_free_projected_pair_query() {
        let kc = curve().unwrap();
        let conversion = CheckpointBasis::new().unwrap();
        let mut points = Vec::new();
        for tail in 1..DEGREE {
            let coordinates = BigUint::one() | (BigUint::one() << tail);
            let x = conversion.from_coordinates(&coordinates).unwrap();
            if let Some(lift) = points_with_x(&kc.curve, &x).first() {
                let projected = kc.mul(lift, &BigUint::from(4u8));
                if projected != BinaryPoint::Infinity {
                    points.push(projected);
                }
            }
            if points.len() == 2 {
                break;
            }
        }
        let target = kc.add(&points[0], &points[1]);
        let mut encoding = encode_projected_s3_pair(&kc, &target, 2).unwrap();
        encoding.solver.conflict_budget = 10_000;
        match encoding.solve_verified(&kc, &target, 4).unwrap() {
            PairSearch::Witness(witness) => {
                assert_eq!(kc.add(&witness.points[0], &witness.points[1]), target);
            }
            PairSearch::Unsat => panic!("known constructed pair was excluded"),
            PairSearch::Exhausted => eprintln!("censored: SAT conflict or model budget exhausted"),
        }
    }
}
