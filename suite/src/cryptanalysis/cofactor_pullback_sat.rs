//! Five-point ECC2K-130 relation search with the cofactor moved to the target.
//! SAT x-coordinate roots are provisional until exact source and projected
//! group sums, S6, and signed original-column rows have been replayed.

use num_bigint::BigUint;
use num_traits::{One, Zero};

use crate::binary_ecc::{BinaryPoint, F2mElement};
use crate::cryptanalysis::binary_semaev_s6::{
    verify_projected_five_sum_with_adjacent, ProjectedFiveWitness,
};
use crate::cryptanalysis::ecc2k130_index_calculus::{CheckpointBasis, DEGREE};
use crate::cryptanalysis::koblitz_index_calculus::{points_with_x, KoblitzCurve};
use crate::cryptanalysis::projected_five_sat::{
    add_fixed_target_s3_with_product, add_variable_s3_with_product,
};
use crate::cryptanalysis::projected_s3_sat::{allocate_field, conversion_rows, model_field};
use crate::cryptanalysis::projected_weight_sat::{
    add_at_most, add_linear_map, add_product_karatsuba128, frobenius_rows,
};
use crate::cryptanalysis::sat::{SolveResult, Solver};

pub enum PullbackFiveSearch {
    Witness(Box<ProjectedFiveWitness>),
    Unsat,
    Exhausted,
}

pub struct PullbackFiveEncoding {
    pub solver: Solver,
    seeds: [u32; 5],
    sources: [u32; 5],
    bridges: [u32; 3],
    target: BinaryPoint,
    branch_target: BinaryPoint,
    max_weight: usize,
}

/// The four exact targets of the unprojected source-point sum. This uses
/// coordinates of `Q` only; no scalar that generated `Q` enters the circuit.
pub fn pullback_targets(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
) -> Result<[BinaryPoint; 4], String> {
    if curve.n != DEGREE
        || curve.a != 0
        || curve.cofactor != BigUint::from(4u8)
        || curve.curve.b != F2mElement::one(DEGREE)
        || *target == BinaryPoint::Infinity
        || !curve.curve.is_on_curve(target)
        || curve.mul(target, &curve.subgroup_order) != BinaryPoint::Infinity
    {
        return Err("pullback requires a nonzero ECC2K-130 prime-subgroup target".into());
    }
    let four = BigUint::from(4u8);
    let inverse_four = (1u8..=4)
        .map(|k| &curve.subgroup_order * BigUint::from(k) + BigUint::one())
        .find(|candidate| candidate % &four == BigUint::zero())
        .ok_or("four is not invertible modulo the subgroup order")?
        / &four;
    let root = curve.mul(target, &inverse_four);
    if curve.mul(&root, &four) != *target {
        return Err("subgroup pullback failed exact cofactor replay".into());
    }
    let mut kernel = vec![BinaryPoint::Infinity];
    for x in [F2mElement::zero(DEGREE), F2mElement::one(DEGREE)] {
        kernel.extend(points_with_x(&curve.curve, &x));
    }
    if kernel.len() != 4
        || kernel
            .iter()
            .any(|point| curve.mul(point, &four) != BinaryPoint::Infinity)
    {
        return Err("rational cofactor kernel is not E(F2) of order four".into());
    }
    let targets: [BinaryPoint; 4] = kernel
        .into_iter()
        .map(|torsion| curve.add(&root, &torsion))
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| "wrong pullback target count")?;
    if targets
        .iter()
        .any(|point| *point == BinaryPoint::Infinity || curve.mul(point, &four) != *target)
    {
        return Err("cofactor target branch failed exact replay".into());
    }
    Ok(targets)
}

/// Exact chained-S3 circuit over five unprojected normal-weight source x's.
pub fn encode_pullback_five_s3(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    torsion_branch: usize,
    max_weight: usize,
) -> Result<PullbackFiveEncoding, String> {
    if max_weight == 0 || max_weight > DEGREE as usize || torsion_branch >= 4 {
        return Err("invalid pullback source weight or torsion branch".into());
    }
    let branch_target = pullback_targets(curve, target)?[torsion_branch].clone();
    let BinaryPoint::Affine { x: branch_x, .. } = &branch_target else {
        return Err("pullback branch target is identity".into());
    };
    let irr = &curve.curve.irreducible;
    let conversion = conversion_rows()?;
    let square = frobenius_rows(irr, 1);
    let mut solver = Solver::new(0);
    let mut seeds = [0u32; 5];
    let mut sources = [0u32; 5];
    for i in 0..5 {
        seeds[i] = allocate_field(&mut solver);
        sources[i] = allocate_field(&mut solver);
        let normal_bits: Vec<_> = (0..DEGREE).map(|bit| seeds[i] + bit).collect();
        add_at_most(&mut solver, &normal_bits, max_weight);
        solver.add_clause(normal_bits.iter().map(|&bit| bit as i32).collect());
        add_linear_map(&mut solver, seeds[i], sources[i], &conversion);
    }
    let bridges = std::array::from_fn(|_| allocate_field(&mut solver));
    for (x, y, z) in [
        (sources[0], sources[1], bridges[0]),
        (bridges[0], sources[2], bridges[1]),
        (bridges[1], sources[3], bridges[2]),
    ] {
        add_variable_s3_with_product(&mut solver, x, y, z, irr, &square, add_product_karatsuba128);
    }
    add_fixed_target_s3_with_product(
        &mut solver,
        bridges[2],
        sources[4],
        branch_x,
        irr,
        add_product_karatsuba128,
    );
    let priority: Vec<u32> = seeds
        .iter()
        .flat_map(|&start| (0..DEGREE).map(move |bit| start + bit))
        .collect();
    solver.set_branch_priority(&priority);
    Ok(PullbackFiveEncoding {
        solver,
        seeds,
        sources,
        bridges,
        target: target.clone(),
        branch_target,
        max_weight,
    })
}

impl PullbackFiveEncoding {
    pub fn input_wires(&self) -> [u32; 5] {
        self.seeds
    }

    pub fn source_wires(&self) -> [u32; 5] {
        self.sources
    }

    pub fn bridge_wires(&self) -> [u32; 3] {
        self.bridges
    }

    pub fn branch_target(&self) -> &BinaryPoint {
        &self.branch_target
    }

    pub fn seed_coordinates(&self) -> [BigUint; 5] {
        let model = self.solver.model();
        self.seeds.map(|start| model_field(&model, start))
    }

    pub fn fix_seed(&mut self, side: usize, seed: &BigUint) -> Result<(), String> {
        if side >= 5
            || seed.bits() > u64::from(DEGREE)
            || seed.count_ones() > self.max_weight as u64
        {
            return Err("invalid fixed pullback seed".into());
        }
        for bit in 0..DEGREE {
            let var = (self.seeds[side] + bit) as i32;
            self.solver
                .add_clause(vec![if seed.bit(bit as u64) { var } else { -var }]);
        }
        Ok(())
    }

    fn source_sum_matches_branch(
        &self,
        curve: &KoblitzCurve,
        seeds: &[BigUint; 5],
    ) -> Result<bool, String> {
        let basis = CheckpointBasis::new()?;
        let mut choices = Vec::with_capacity(5);
        for seed in seeds {
            let x = basis.from_coordinates(seed)?;
            let lifts = points_with_x(&curve.curve, &x);
            if lifts.is_empty() {
                return Ok(false);
            }
            choices.push(lifts);
        }
        for signs in 0..32 {
            let sum = (0..5).fold(BinaryPoint::Infinity, |acc, i| {
                curve.add(
                    &acc,
                    &choices[i][((signs >> i) & 1).min(choices[i].len() - 1)],
                )
            });
            if sum == self.branch_target {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Only exact source and projected group witnesses leave this method.
    pub fn solve_verified(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
    ) -> Result<PullbackFiveSearch, String> {
        for _ in 0..max_models {
            match self.solver.solve() {
                SolveResult::Unsat => return Ok(PullbackFiveSearch::Unsat),
                SolveResult::Unknown => return Ok(PullbackFiveSearch::Exhausted),
                SolveResult::Sat => {
                    let seeds = self.seed_coordinates();
                    if self.source_sum_matches_branch(curve, &seeds)? {
                        let branches = [false; 5];
                        let witness = verify_projected_five_sum_with_adjacent(
                            &self.target,
                            &seeds,
                            &branches,
                            self.max_weight as u32,
                        )?
                        .ok_or("source group match failed projected group/S6 replay")?;
                        return Ok(PullbackFiveSearch::Witness(Box::new(witness)));
                    }
                    let model = self.solver.model();
                    let mut block = Vec::with_capacity(5 * DEGREE as usize);
                    for start in self.seeds {
                        for bit in 0..DEGREE {
                            let var = start + bit;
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
        Ok(PullbackFiveSearch::Exhausted)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::curve::point_neg;
    use crate::cryptanalysis::ecc2k130_index_calculus::curve;

    fn fix_field(solver: &mut Solver, start: u32, value: &F2mElement) {
        let bits = value.to_biguint();
        for bit in 0..DEGREE {
            let var = (start + bit) as i32;
            solver.add_clause(vec![if bits.bit(bit as u64) { var } else { -var }]);
        }
    }

    #[test]
    fn exact_cofactor_pullback_four_branches_and_fixed_five_witness() {
        let started = std::time::Instant::now();
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let mut seeds = Vec::new();
        let mut sources = Vec::new();
        for tail in 1..DEGREE - 3 {
            let seed = BigUint::one()
                | (BigUint::one() << tail)
                | (BigUint::one() << (tail + 1))
                | (BigUint::one() << (tail + 2))
                | (BigUint::one() << (tail + 3));
            let x = basis.from_coordinates(&seed).unwrap();
            if let Some(lift) = points_with_x(&kc.curve, &x).first() {
                seeds.push(seed);
                sources.push(lift.clone());
            }
            if seeds.len() == 5 {
                break;
            }
        }
        let seeds: [BigUint; 5] = seeds.try_into().unwrap();
        let sources: [BinaryPoint; 5] = sources.try_into().unwrap();
        for flip in [false, true] {
            let mut selected = sources.clone();
            if flip {
                selected[0] = point_neg(&selected[0]);
            }
            let mut partial = BinaryPoint::Infinity;
            let mut bridges = Vec::new();
            for (i, point) in selected.iter().enumerate() {
                partial = kc.add(&partial, point);
                if (1..4).contains(&i) {
                    let BinaryPoint::Affine { x, .. } = &partial else {
                        panic!("constructed source partial sum is identity")
                    };
                    bridges.push(x.clone());
                }
            }
            let source_sum = partial;
            let q = kc.mul(&source_sum, &BigUint::from(4u8));
            let targets = pullback_targets(&kc, &q).unwrap();
            let branch = targets
                .iter()
                .position(|point| *point == source_sum)
                .unwrap();
            assert_eq!(
                targets.iter().filter(|point| **point == source_sum).count(),
                1
            );
            if flip {
                continue;
            }
            let mut encoding = encode_pullback_five_s3(&kc, &q, branch, 5).unwrap();
            let (lowered, clauses) = encoding.solver.lower_short_xors_to_cnf(4).unwrap();
            eprintln!("pullback_lowered_xors={lowered} added_clauses={clauses}");
            eprintln!(
                "pullback_circuit vars={} clauses={} xors={}",
                encoding.solver.n_vars(),
                encoding.solver.n_original_clauses(),
                encoding.solver.n_xors(),
            );
            let source_wires = encoding.source_wires();
            let bridge_wires = encoding.bridge_wires();
            for i in 0..5 {
                encoding.fix_seed(i, &seeds[i]).unwrap();
                let BinaryPoint::Affine { x, .. } = &selected[i] else {
                    unreachable!()
                };
                fix_field(&mut encoding.solver, source_wires[i], x);
            }
            for (start, x) in bridge_wires.into_iter().zip(bridges) {
                fix_field(&mut encoding.solver, start, &x);
            }
            let result = encoding.solve_verified(&kc, 1).unwrap();
            assert!(matches!(result, PullbackFiveSearch::Witness(_)));
            let wrong_q = kc.mul(kc.generator(), &BigUint::from(17u8));
            assert_ne!(wrong_q, q);
            let mut wrong = encode_pullback_five_s3(&kc, &wrong_q, branch, 5).unwrap();
            wrong.solver.lower_short_xors_to_cnf(4).unwrap();
            let source_wires = wrong.source_wires();
            let bridge_wires = wrong.bridge_wires();
            for i in 0..5 {
                wrong.fix_seed(i, &seeds[i]).unwrap();
                let BinaryPoint::Affine { x, .. } = &selected[i] else {
                    unreachable!()
                };
                fix_field(&mut wrong.solver, source_wires[i], x);
            }
            let mut sum = BinaryPoint::Infinity;
            for (i, point) in selected.iter().enumerate() {
                sum = kc.add(&sum, point);
                if (1..4).contains(&i) {
                    let BinaryPoint::Affine { x, .. } = &sum else {
                        unreachable!()
                    };
                    fix_field(&mut wrong.solver, bridge_wires[i - 1], x);
                }
            }
            assert!(matches!(
                wrong.solve_verified(&kc, 1).unwrap(),
                PullbackFiveSearch::Unsat
            ));
        }
        eprintln!(
            "pullback_fixed_control_total_s={:.3}",
            started.elapsed().as_secs_f64()
        );
    }
}
