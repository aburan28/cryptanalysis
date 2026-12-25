//! Six-source ECC2K-130 pullback search. S3 coordinates are provisional;
//! every returned row is independently replayed in the exact group.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use num_bigint::BigUint;
use num_traits::Zero;

use crate::binary_ecc::{curve::point_neg, BinaryPoint};
use crate::cryptanalysis::binary_semaev_s6::signed_frobenius_term;
use crate::cryptanalysis::cofactor_pullback_sat::pullback_targets;
use crate::cryptanalysis::ecc2k130_index_calculus::{CheckpointBasis, DEGREE};
use crate::cryptanalysis::koblitz_index_calculus::{points_with_x, KoblitzCurve};
use crate::cryptanalysis::projected_five_sat::{
    add_fixed_target_s3_with_product, add_variable_s3_with_product,
};
use crate::cryptanalysis::projected_five_union_sat::first_bridge_clauses;
use crate::cryptanalysis::projected_s3_sat::{allocate_field, conversion_rows, model_field};
use crate::cryptanalysis::projected_weight_sat::{
    add_at_most, add_linear_map, add_product_karatsuba128, frobenius_rows,
};
use crate::cryptanalysis::sat::{SolveResult, Solver};

pub struct SixPullbackWitness {
    pub seeds: [BigUint; 6],
    pub source_points: [BinaryPoint; 6],
    pub projected_points: [BinaryPoint; 6],
    pub signed_frobenius_row: Vec<(BigUint, BigUint)>,
    pub torsion_branch: usize,
}

pub enum SixPullbackSearch {
    Witness(Box<SixPullbackWitness>),
    Unsat,
    Unknown,
    Rejected,
}

pub struct SixPullbackEncoding {
    pub solver: Solver,
    seeds: [u32; 6],
    sources: [u32; 6],
    bridges: [u32; 4],
    target: BinaryPoint,
    branch_target: BinaryPoint,
    torsion_branch: usize,
    max_weight: usize,
    target_root: bool,
}

#[derive(Default, Debug)]
pub struct SixTargetRootStats {
    pub activations: usize,
    pub rootless: usize,
    pub guarded_clauses: usize,
    pub group_ns: u64,
}

/// Verify a proposed six-source relation without consulting a SAT model.
pub fn verify_six_pullback_witness(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    torsion_branch: usize,
    seeds: &[BigUint; 6],
    max_weight: usize,
) -> Result<Option<SixPullbackWitness>, String> {
    if max_weight == 0 || max_weight > DEGREE as usize || torsion_branch >= 4 {
        return Err("invalid six-source weight or branch".into());
    }
    let branch_target = &pullback_targets(curve, target)?[torsion_branch];
    let basis = CheckpointBasis::new()?;
    let mut choices = Vec::with_capacity(6);
    for seed in seeds {
        if seed.is_zero()
            || seed.bits() > u64::from(DEGREE)
            || seed.count_ones() > max_weight as u64
        {
            return Err("six-source seed outside normal-weight domain".into());
        }
        let x = basis.from_coordinates(seed)?;
        let lifts = points_with_x(&curve.curve, &x);
        if lifts.is_empty() {
            return Ok(None);
        }
        choices.push(lifts);
    }
    for mask in 0..64usize {
        let source_points: [BinaryPoint; 6] = std::array::from_fn(|i| {
            choices[i][((mask >> i) & 1).min(choices[i].len() - 1)].clone()
        });
        let source_sum = source_points
            .iter()
            .fold(BinaryPoint::Infinity, |acc, point| curve.add(&acc, point));
        if &source_sum != branch_target {
            continue;
        }
        let projected_points: [BinaryPoint; 6] =
            std::array::from_fn(|i| curve.mul(&source_points[i], &BigUint::from(4u8)));
        if projected_points.contains(&BinaryPoint::Infinity) {
            return Err("source projected to identity".into());
        }
        let projected_sum = projected_points
            .iter()
            .fold(BinaryPoint::Infinity, |acc, point| curve.add(&acc, point));
        if &projected_sum != target {
            return Err("six-source projected group replay failed".into());
        }
        let mut columns: BTreeMap<BigUint, (BigUint, BinaryPoint)> = BTreeMap::new();
        for point in &projected_points {
            let (key, coefficient, representative) = signed_frobenius_term(curve, point)?;
            let entry = columns
                .entry(key)
                .or_insert_with(|| (BigUint::zero(), representative));
            entry.0 = (&entry.0 + coefficient) % &curve.subgroup_order;
        }
        let mut signed_frobenius_row = Vec::new();
        let mut row_sum = BinaryPoint::Infinity;
        for (key, (coefficient, representative)) in columns {
            if !coefficient.is_zero() {
                row_sum = curve.add(&row_sum, &curve.mul(&representative, &coefficient));
                signed_frobenius_row.push((key, coefficient));
            }
        }
        if &row_sum != target {
            return Err("six-source signed Frobenius row replay failed".into());
        }
        return Ok(Some(SixPullbackWitness {
            seeds: seeds.clone(),
            source_points,
            projected_points,
            signed_frobenius_row,
            torsion_branch,
        }));
    }
    Ok(None)
}

/// Six unknown sparse source x-coordinates and four bridge x-coordinates.
pub fn encode_pullback_six_s3(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    torsion_branch: usize,
    max_weight: usize,
) -> Result<SixPullbackEncoding, String> {
    encode_pullback_six_s3_inner(curve, target, torsion_branch, max_weight, false)
}

/// Omit the last S3 gadget and insert exact target-dependent bridge roots
/// lazily when the sixth sparse source support is fixed.
pub fn encode_pullback_six_target_root(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    torsion_branch: usize,
    max_weight: usize,
) -> Result<SixPullbackEncoding, String> {
    encode_pullback_six_s3_inner(curve, target, torsion_branch, max_weight, true)
}

fn encode_pullback_six_s3_inner(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    torsion_branch: usize,
    max_weight: usize,
    target_root: bool,
) -> Result<SixPullbackEncoding, String> {
    if max_weight == 0 || max_weight > DEGREE as usize || torsion_branch >= 4 {
        return Err("invalid six-source weight or branch".into());
    }
    let branch_target = pullback_targets(curve, target)?[torsion_branch].clone();
    let BinaryPoint::Affine { x: branch_x, .. } = &branch_target else {
        return Err("pullback branch target is identity".into());
    };
    let irr = &curve.curve.irreducible;
    let conversion = conversion_rows()?;
    let square = frobenius_rows(irr, 1);
    let mut solver = Solver::new(0);
    let mut seeds = [0u32; 6];
    let mut sources = [0u32; 6];
    for i in 0..6 {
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
        (bridges[2], sources[4], bridges[3]),
    ] {
        add_variable_s3_with_product(&mut solver, x, y, z, irr, &square, add_product_karatsuba128);
    }
    if !target_root {
        add_fixed_target_s3_with_product(
            &mut solver,
            bridges[3],
            sources[5],
            branch_x,
            irr,
            add_product_karatsuba128,
        );
    }
    let first_five: Vec<u32> = seeds[..5]
        .iter()
        .flat_map(|&start| (0..DEGREE).map(move |bit| start + bit))
        .collect();
    let last: Vec<u32> = (0..DEGREE).map(|bit| seeds[5] + bit).collect();
    if target_root {
        solver.set_branch_priority_tiers(&[&first_five, &last]);
    } else {
        let priority: Vec<u32> = first_five.into_iter().chain(last).collect();
        solver.set_branch_priority(&priority);
    }
    Ok(SixPullbackEncoding {
        solver,
        seeds,
        sources,
        bridges,
        target: target.clone(),
        branch_target,
        torsion_branch,
        max_weight,
        target_root,
    })
}

impl SixPullbackEncoding {
    pub fn source_wires(&self) -> [u32; 6] {
        self.sources
    }

    pub fn bridge_wires(&self) -> [u32; 4] {
        self.bridges
    }

    pub fn fix_seed(&mut self, side: usize, seed: &BigUint) -> Result<(), String> {
        if side >= 6
            || seed.is_zero()
            || seed.bits() > u64::from(DEGREE)
            || seed.count_ones() > self.max_weight as u64
        {
            return Err("invalid fixed six-source seed".into());
        }
        for bit in 0..DEGREE {
            let var = (self.seeds[side] + bit) as i32;
            self.solver
                .add_clause(vec![if seed.bit(bit as u64) { var } else { -var }]);
        }
        Ok(())
    }

    pub fn solve_verified(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
    ) -> Result<SixPullbackSearch, String> {
        if self.target_root {
            return Err("target-root encoding requires its exact theory solver".into());
        }
        for _ in 0..max_models {
            match self.solver.solve() {
                SolveResult::Unsat => return Ok(SixPullbackSearch::Unsat),
                SolveResult::Unknown => return Ok(SixPullbackSearch::Unknown),
                SolveResult::Sat => {
                    let model = self.solver.model();
                    let seeds = self.seeds.map(|start| model_field(&model, start));
                    if let Some(witness) = verify_six_pullback_witness(
                        curve,
                        &self.target,
                        self.torsion_branch,
                        &seeds,
                        self.max_weight,
                    )? {
                        return Ok(SixPullbackSearch::Witness(Box::new(witness)));
                    }
                    let mut block = Vec::with_capacity(6 * DEGREE as usize);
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
        Ok(SixPullbackSearch::Rejected)
    }

    /// Search with exact target-coupled roots for the last bridge.
    pub fn solve_verified_target_root(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
    ) -> Result<(SixPullbackSearch, SixTargetRootStats), String> {
        if !self.target_root || self.max_weight != 5 {
            return Err("target-root search requires its weight-five encoding".into());
        }
        let basis = CheckpointBasis::new()?;
        let last = self.seeds[5];
        let bridge = self.bridges[3];
        let branch_target = self.branch_target.clone();
        let trigger_vars: Vec<u32> = (0..DEGREE).map(|bit| last + bit).collect();
        let mut seen = HashSet::new();
        let mut stats = SixTargetRootStats::default();
        let mut theory = |assignment: &[Option<bool>]| {
            let mut seed = BigUint::zero();
            for bit in 0..DEGREE {
                if assignment[(last + bit - 1) as usize] == Some(true) {
                    seed.set_bit(bit as u64, true);
                }
            }
            if !seen.insert(seed.clone()) {
                return None;
            }
            let started = std::time::Instant::now();
            let support_only = seed.count_ones() == 5;
            let mut guard = Vec::new();
            for bit in 0..DEGREE {
                let present = seed.bit(bit as u64);
                if !support_only || present {
                    let var = (last + bit) as i32;
                    guard.push(if present { -var } else { var });
                }
            }
            let x = basis
                .from_coordinates(&seed)
                .expect("normal seed is in range");
            let mut roots = BTreeSet::new();
            for point in points_with_x(&curve.curve, &x) {
                if let BinaryPoint::Affine { x, .. } = curve.add(&branch_target, &point_neg(&point))
                {
                    roots.insert(x.to_biguint());
                }
            }
            assert!(roots.len() <= 2, "six-source last leaf has over two roots");
            let roots: Vec<_> = roots.into_iter().collect();
            let clauses = first_bridge_clauses(&guard, bridge, &roots);
            stats.activations += 1;
            stats.rootless += usize::from(roots.is_empty());
            stats.guarded_clauses += clauses.len();
            stats.group_ns += started.elapsed().as_nanos() as u64;
            if stats.activations <= 8 {
                eprintln!(
                    "six_target_root activation={} roots={} guard={} clauses={}",
                    stats.activations,
                    roots.len(),
                    guard.len(),
                    clauses.len()
                );
            }
            Some(clauses)
        };
        let mut outcome = SixPullbackSearch::Rejected;
        for _ in 0..max_models {
            match self
                .solver
                .solve_with_lazy_clauses(&trigger_vars, &mut theory)
            {
                SolveResult::Unsat => {
                    outcome = SixPullbackSearch::Unsat;
                    break;
                }
                SolveResult::Unknown => {
                    outcome = SixPullbackSearch::Unknown;
                    break;
                }
                SolveResult::Sat => {
                    let model = self.solver.model();
                    let seeds = self.seeds.map(|start| model_field(&model, start));
                    if let Some(witness) = verify_six_pullback_witness(
                        curve,
                        &self.target,
                        self.torsion_branch,
                        &seeds,
                        self.max_weight,
                    )? {
                        outcome = SixPullbackSearch::Witness(Box::new(witness));
                        break;
                    }
                    let mut block = Vec::with_capacity(6 * DEGREE as usize);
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
        let _ = theory;
        Ok((outcome, stats))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_traits::One;

    use crate::binary_ecc::F2mElement;
    use crate::cryptanalysis::ecc2k130_index_calculus::curve;

    fn fix_field(solver: &mut Solver, start: u32, value: &F2mElement) {
        let bits = value.to_biguint();
        for bit in 0..DEGREE {
            let var = (start + bit) as i32;
            solver.add_clause(vec![if bits.bit(bit as u64) { var } else { -var }]);
        }
    }

    fn fixed_witness_and_wrong_target(target_root: bool) {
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
            if seeds.len() == 6 {
                break;
            }
        }
        let seeds: [BigUint; 6] = seeds.try_into().unwrap();
        let sources: [BinaryPoint; 6] = sources.try_into().unwrap();
        let mut partial = BinaryPoint::Infinity;
        let mut bridges = Vec::new();
        for (i, point) in sources.iter().enumerate() {
            partial = kc.add(&partial, point);
            if (1..5).contains(&i) {
                let BinaryPoint::Affine { x, .. } = &partial else {
                    panic!("constructed source partial sum is identity")
                };
                bridges.push(x.clone());
            }
        }
        let target = kc.mul(&partial, &BigUint::from(4u8));
        let branches = pullback_targets(&kc, &target).unwrap();
        let branch = branches.iter().position(|point| *point == partial).unwrap();
        assert_eq!(
            branches.iter().filter(|point| **point == partial).count(),
            1
        );
        let witness = verify_six_pullback_witness(&kc, &target, branch, &seeds, 5)
            .unwrap()
            .unwrap();
        assert_eq!(witness.source_points, sources);
        assert!(!witness.signed_frobenius_row.is_empty());

        let mut encoding = if target_root {
            encode_pullback_six_target_root(&kc, &target, branch, 5).unwrap()
        } else {
            encode_pullback_six_s3(&kc, &target, branch, 5).unwrap()
        };
        let (lowered, clauses) = encoding.solver.lower_short_xors_to_cnf(4).unwrap();
        eprintln!("six_lowered_xors={lowered} added_clauses={clauses}");
        eprintln!(
            "six_circuit vars={} clauses={} xors={}",
            encoding.solver.n_vars(),
            encoding.solver.n_original_clauses(),
            encoding.solver.n_xors(),
        );
        let source_wires = encoding.source_wires();
        let bridge_wires = encoding.bridge_wires();
        for i in 0..6 {
            encoding.fix_seed(i, &seeds[i]).unwrap();
            let BinaryPoint::Affine { x, .. } = &sources[i] else {
                unreachable!()
            };
            fix_field(&mut encoding.solver, source_wires[i], x);
        }
        for (start, x) in bridge_wires.into_iter().zip(&bridges) {
            fix_field(&mut encoding.solver, start, x);
        }
        if target_root {
            let (result, stats) = encoding.solve_verified_target_root(&kc, 1).unwrap();
            assert!(matches!(result, SixPullbackSearch::Witness(_)));
            assert_eq!(stats.activations, 1);
            assert_eq!(stats.rootless, 0);
            assert!(stats.guarded_clauses > 0);
        } else {
            assert!(matches!(
                encoding.solve_verified(&kc, 1).unwrap(),
                SixPullbackSearch::Witness(_)
            ));
        }

        let wrong_target = kc.mul(kc.generator(), &BigUint::from(17u8));
        assert_ne!(wrong_target, target);
        let mut wrong = if target_root {
            encode_pullback_six_target_root(&kc, &wrong_target, branch, 5).unwrap()
        } else {
            encode_pullback_six_s3(&kc, &wrong_target, branch, 5).unwrap()
        };
        wrong.solver.lower_short_xors_to_cnf(4).unwrap();
        let source_wires = wrong.source_wires();
        let bridge_wires = wrong.bridge_wires();
        for i in 0..6 {
            wrong.fix_seed(i, &seeds[i]).unwrap();
            let BinaryPoint::Affine { x, .. } = &sources[i] else {
                unreachable!()
            };
            fix_field(&mut wrong.solver, source_wires[i], x);
        }
        for (start, x) in bridge_wires.into_iter().zip(&bridges) {
            fix_field(&mut wrong.solver, start, x);
        }
        if target_root {
            let (result, _) = wrong.solve_verified_target_root(&kc, 1).unwrap();
            assert!(matches!(result, SixPullbackSearch::Unsat));
        } else {
            assert!(matches!(
                wrong.solve_verified(&kc, 1).unwrap(),
                SixPullbackSearch::Unsat
            ));
        }
        eprintln!(
            "six_fixed_control_total_s={:.3}",
            started.elapsed().as_secs_f64()
        );
    }

    #[test]
    fn exact_six_pullback_fixed_witness_and_wrong_target() {
        fixed_witness_and_wrong_target(false);
    }

    #[test]
    fn exact_six_target_root_fixed_witness_and_wrong_target() {
        fixed_witness_and_wrong_target(true);
    }
}
