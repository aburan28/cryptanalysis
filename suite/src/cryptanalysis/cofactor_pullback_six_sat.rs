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
    first_root: bool,
    target_root: bool,
}

#[derive(Default, Debug)]
pub struct SixTargetRootStats {
    pub first_activations: usize,
    pub first_rootless: usize,
    pub first_finite_pairs: usize,
    pub first_guarded_clauses: usize,
    pub unary_checks: usize,
    pub unary_blocks: usize,
    pub activations: usize,
    pub rootless: usize,
    pub guarded_clauses: usize,
    pub group_ns: u64,
}

fn sparse_seed_guard(seed: &BigUint, start: u32, max_weight: usize) -> Vec<i32> {
    let support_only = seed.count_ones() == max_weight as u64;
    (0..DEGREE)
        .filter_map(|bit| {
            let present = seed.bit(bit as u64);
            (!support_only || present).then_some(if present {
                -((start + bit) as i32)
            } else {
                (start + bit) as i32
            })
        })
        .collect()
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
    encode_pullback_six_s3_inner(curve, target, torsion_branch, max_weight, false, false)
}

/// Omit the last S3 gadget and insert exact target-dependent bridge roots
/// lazily when the sixth sparse source support is fixed.
pub fn encode_pullback_six_target_root(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    torsion_branch: usize,
    max_weight: usize,
) -> Result<SixPullbackEncoding, String> {
    encode_pullback_six_s3_inner(curve, target, torsion_branch, max_weight, false, true)
}

/// Lazily constrain both endpoint bridges by exact group-root sets.
pub fn encode_pullback_six_dual_endpoint(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    torsion_branch: usize,
    max_weight: usize,
) -> Result<SixPullbackEncoding, String> {
    encode_pullback_six_s3_inner(curve, target, torsion_branch, max_weight, true, true)
}

fn encode_pullback_six_s3_inner(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    torsion_branch: usize,
    max_weight: usize,
    first_root: bool,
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
    if !first_root {
        add_variable_s3_with_product(
            &mut solver,
            sources[0],
            sources[1],
            bridges[0],
            irr,
            &square,
            add_product_karatsuba128,
        );
    }
    for (x, y, z) in [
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
    if first_root {
        let first_pair: Vec<u32> = seeds[..2]
            .iter()
            .flat_map(|&start| (0..DEGREE).map(move |bit| start + bit))
            .collect();
        let middle: Vec<u32> = seeds[2..5]
            .iter()
            .flat_map(|&start| (0..DEGREE).map(move |bit| start + bit))
            .collect();
        solver.set_branch_priority_tiers(&[&first_pair, &last, &middle]);
    } else if target_root {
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
        first_root,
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
        if self.target_root || self.first_root {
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
        self.solve_verified_target_root_inner(curve, max_models, false)
    }

    /// Opt-in exact unary rational-lift blocks for the first five sources.
    pub fn solve_verified_target_root_unary(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
    ) -> Result<(SixPullbackSearch, SixTargetRootStats), String> {
        if !self.first_root {
            return Err("unary source pruning requires dual-endpoint encoding".into());
        }
        self.solve_verified_target_root_inner(curve, max_models, true)
    }

    fn solve_verified_target_root_inner(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
        unary_filter: bool,
    ) -> Result<(SixPullbackSearch, SixTargetRootStats), String> {
        if !self.target_root || !matches!(self.max_weight, 4 | 5) {
            return Err("target-root search requires weight four or five".into());
        }
        let first_root = self.first_root;
        let max_weight = self.max_weight;
        let basis = CheckpointBasis::new()?;
        let first = [self.seeds[0], self.seeds[1]];
        let middle = [self.seeds[2], self.seeds[3], self.seeds[4]];
        let first_bridge = self.bridges[0];
        let last = self.seeds[5];
        let bridge = self.bridges[3];
        let branch_target = self.branch_target.clone();
        let trigger_vars: Vec<u32> = if first_root {
            first
                .iter()
                .flat_map(|&start| (0..DEGREE).map(move |bit| start + bit))
                .collect()
        } else {
            (0..DEGREE).map(|bit| last + bit).collect()
        };
        let mut seen_first = HashSet::new();
        let mut seen_last = HashSet::new();
        let mut seen_leaf: [HashSet<BigUint>; 5] = std::array::from_fn(|_| HashSet::new());
        let mut stats = SixTargetRootStats::default();
        let mut theory = |assignment: &[Option<bool>]| {
            let mut updates = Vec::new();
            if first_root {
                let pair: [BigUint; 2] = first.map(|start| {
                    let mut seed = BigUint::zero();
                    for bit in 0..DEGREE {
                        if assignment[(start + bit - 1) as usize] == Some(true) {
                            seed.set_bit(bit as u64, true);
                        }
                    }
                    seed
                });
                if seen_first.insert(pair.clone()) {
                    let started = std::time::Instant::now();
                    let mut guard = Vec::new();
                    let mut lifts: [Vec<BinaryPoint>; 2] = std::array::from_fn(|_| Vec::new());
                    for i in 0..2 {
                        guard.extend(sparse_seed_guard(&pair[i], first[i], max_weight));
                        let x = basis
                            .from_coordinates(&pair[i])
                            .expect("normal seed in range");
                        lifts[i] = points_with_x(&curve.curve, &x);
                    }
                    let mut invalid = false;
                    if unary_filter {
                        for i in 0..2 {
                            if seen_leaf[i].insert(pair[i].clone()) {
                                stats.unary_checks += 1;
                                if lifts[i].is_empty() {
                                    let clause = sparse_seed_guard(&pair[i], first[i], max_weight);
                                    stats.unary_blocks += 1;
                                    if stats.unary_blocks <= 8 {
                                        eprintln!(
                                            "six_unary block={} side={} weight={} guard={}",
                                            stats.unary_blocks,
                                            i,
                                            pair[i].count_ones(),
                                            clause.len()
                                        );
                                    }
                                    updates.push(clause);
                                }
                            }
                            invalid |= lifts[i].is_empty();
                        }
                    }
                    let mut roots = BTreeSet::new();
                    if !invalid {
                        for left in &lifts[0] {
                            for right in &lifts[1] {
                                if let BinaryPoint::Affine { x, .. } = curve.add(left, right) {
                                    roots.insert(x.to_biguint());
                                }
                            }
                        }
                    }
                    assert!(
                        roots.len() <= 2,
                        "six-source first bridge has over two roots"
                    );
                    let roots: Vec<_> = roots.into_iter().collect();
                    let clauses = if invalid {
                        Vec::new()
                    } else {
                        first_bridge_clauses(&guard, first_bridge, &roots)
                    };
                    stats.first_activations += 1;
                    stats.first_rootless += usize::from(roots.is_empty());
                    if !roots.is_empty() {
                        stats.first_finite_pairs += 1;
                        if stats.first_finite_pairs == 1 {
                            eprintln!(
                                "six_first_finite pair={} roots={}",
                                stats.first_activations,
                                roots.len()
                            );
                        }
                    }
                    stats.first_guarded_clauses += clauses.len();
                    stats.group_ns += started.elapsed().as_nanos() as u64;
                    if stats.first_activations <= 8 {
                        eprintln!(
                            "six_first_root activation={} roots={} guard={} clauses={}",
                            stats.first_activations,
                            roots.len(),
                            guard.len(),
                            clauses.len()
                        );
                    }
                    updates.extend(clauses);
                }
            }
            if unary_filter {
                for (offset, &start) in middle.iter().enumerate() {
                    if (0..DEGREE).any(|bit| assignment[(start + bit - 1) as usize].is_none()) {
                        continue;
                    }
                    let mut seed = BigUint::zero();
                    for bit in 0..DEGREE {
                        if assignment[(start + bit - 1) as usize] == Some(true) {
                            seed.set_bit(bit as u64, true);
                        }
                    }
                    if !seen_leaf[offset + 2].insert(seed.clone()) {
                        continue;
                    }
                    let started = std::time::Instant::now();
                    let x = basis.from_coordinates(&seed).expect("normal seed in range");
                    let finite = !points_with_x(&curve.curve, &x).is_empty();
                    stats.unary_checks += 1;
                    if !finite {
                        let clause = sparse_seed_guard(&seed, start, max_weight);
                        stats.unary_blocks += 1;
                        if stats.unary_blocks <= 8 {
                            eprintln!(
                                "six_unary block={} side={} weight={} guard={}",
                                stats.unary_blocks,
                                offset + 2,
                                seed.count_ones(),
                                clause.len()
                            );
                        }
                        updates.push(clause);
                    }
                    stats.group_ns += started.elapsed().as_nanos() as u64;
                }
            }
            if !(0..DEGREE).all(|bit| assignment[(last + bit - 1) as usize].is_some()) {
                return (!updates.is_empty()).then_some(updates);
            }
            let mut seed = BigUint::zero();
            for bit in 0..DEGREE {
                if assignment[(last + bit - 1) as usize] == Some(true) {
                    seed.set_bit(bit as u64, true);
                }
            }
            if !seen_last.insert(seed.clone()) {
                return (!updates.is_empty()).then_some(updates);
            }
            let started = std::time::Instant::now();
            let guard = sparse_seed_guard(&seed, last, max_weight);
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
            updates.extend(clauses);
            Some(updates)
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

    fn fixed_witness_and_wrong_target(
        target_root: bool,
        dual_endpoint: bool,
        event_xor: bool,
        unary_filter: bool,
        max_weight: usize,
    ) {
        let started = std::time::Instant::now();
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let mut seeds = Vec::new();
        let mut sources = Vec::new();
        for tail in 1..DEGREE - (max_weight as u32 - 2) {
            let mut seed = BigUint::one();
            for offset in 0..max_weight - 1 {
                seed |= BigUint::one() << (tail + offset as u32);
            }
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
        let witness = verify_six_pullback_witness(&kc, &target, branch, &seeds, max_weight)
            .unwrap()
            .unwrap();
        assert_eq!(witness.source_points, sources);
        assert!(!witness.signed_frobenius_row.is_empty());

        let mut encoding = if dual_endpoint {
            encode_pullback_six_dual_endpoint(&kc, &target, branch, max_weight).unwrap()
        } else if target_root {
            encode_pullback_six_target_root(&kc, &target, branch, max_weight).unwrap()
        } else {
            encode_pullback_six_s3(&kc, &target, branch, max_weight).unwrap()
        };
        let (lowered, clauses) = encoding.solver.lower_short_xors_to_cnf(4).unwrap();
        if event_xor {
            encoding.solver.set_xor_local_propagation();
        }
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
            let (result, stats) = if unary_filter {
                encoding.solve_verified_target_root_unary(&kc, 1).unwrap()
            } else {
                encoding.solve_verified_target_root(&kc, 1).unwrap()
            };
            assert!(matches!(result, SixPullbackSearch::Witness(_)));
            assert_eq!(stats.activations, 1);
            assert_eq!(stats.rootless, 0);
            assert!(stats.guarded_clauses > 0);
            if dual_endpoint {
                assert_eq!(stats.first_activations, 1);
                assert_eq!(stats.first_rootless, 0);
                assert!(stats.first_guarded_clauses > 0);
            }
            if unary_filter {
                assert_eq!(stats.unary_blocks, 0);
                assert!(stats.unary_checks >= 2);
            }
        } else {
            assert!(matches!(
                encoding.solve_verified(&kc, 1).unwrap(),
                SixPullbackSearch::Witness(_)
            ));
        }

        let wrong_target = kc.mul(kc.generator(), &BigUint::from(17u8));
        assert_ne!(wrong_target, target);
        let mut wrong = if dual_endpoint {
            encode_pullback_six_dual_endpoint(&kc, &wrong_target, branch, max_weight).unwrap()
        } else if target_root {
            encode_pullback_six_target_root(&kc, &wrong_target, branch, max_weight).unwrap()
        } else {
            encode_pullback_six_s3(&kc, &wrong_target, branch, max_weight).unwrap()
        };
        wrong.solver.lower_short_xors_to_cnf(4).unwrap();
        if event_xor {
            wrong.solver.set_xor_local_propagation();
        }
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
            let (result, _) = if unary_filter {
                wrong.solve_verified_target_root_unary(&kc, 1).unwrap()
            } else {
                wrong.solve_verified_target_root(&kc, 1).unwrap()
            };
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
        fixed_witness_and_wrong_target(false, false, false, false, 5);
    }

    #[test]
    fn exact_six_target_root_fixed_witness_and_wrong_target() {
        fixed_witness_and_wrong_target(true, false, false, false, 5);
    }

    #[test]
    fn exact_six_dual_endpoint_fixed_witness_and_wrong_target() {
        fixed_witness_and_wrong_target(true, true, false, false, 5);
    }

    #[test]
    fn exact_six_dual_endpoint_event_fixed_witness_and_wrong_target() {
        fixed_witness_and_wrong_target(true, true, true, false, 5);
    }

    #[test]
    fn exact_six_dual_unary_fixed_witness_and_wrong_target() {
        fixed_witness_and_wrong_target(true, true, true, true, 5);
    }

    #[test]
    fn exact_six_weight_four_dual_unary_fixed_witness_and_wrong_target() {
        fixed_witness_and_wrong_target(true, true, true, true, 4);
    }

    #[test]
    fn dual_endpoint_sparse_guards_cover_saturated_and_unsaturated_seeds() {
        let start = 1u32;
        let weight_four = (BigUint::one() << 4u8) - BigUint::one();
        let weight_five = (BigUint::one() << 5u8) - BigUint::one();
        let guard_four = sparse_seed_guard(&weight_four, start, 5);
        let guard_four_saturated = sparse_seed_guard(&weight_four, start, 4);
        let guard_five = sparse_seed_guard(&weight_five, start, 5);
        assert_eq!(guard_four.len(), DEGREE as usize);
        assert_eq!(guard_four_saturated, vec![-1, -2, -3, -4]);
        assert_eq!(guard_five.len(), 5);
        let fires = |guard: &[i32], seed: &BigUint| {
            guard.iter().any(|&lit| {
                let bit = (lit.unsigned_abs() - start) as u64;
                seed.bit(bit) == (lit > 0)
            })
        };
        assert!(!fires(&guard_four, &weight_four));
        assert!(!fires(&guard_five, &weight_five));
        assert!(fires(&guard_four, &weight_five));
        let other_five = &weight_five - BigUint::one() + (BigUint::one() << 5u8);
        assert!(fires(&guard_five, &other_five));
    }

    #[test]
    fn dual_endpoint_rootless_first_pair_is_unsat() {
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let missing = (0..DEGREE)
            .map(|bit| BigUint::one() << bit)
            .find(|seed| {
                let x = basis.from_coordinates(seed).unwrap();
                points_with_x(&kc.curve, &x).is_empty()
            })
            .expect("some weight-one abscissa has no rational lift");
        let mut encoding = encode_pullback_six_dual_endpoint(&kc, kc.generator(), 0, 5).unwrap();
        encoding.solver.lower_short_xors_to_cnf(4).unwrap();
        encoding.fix_seed(0, &missing).unwrap();
        encoding.fix_seed(1, &BigUint::one()).unwrap();
        encoding.solver.conflict_budget = 100;
        let (result, stats) = encoding.solve_verified_target_root(&kc, 1).unwrap();
        assert!(matches!(result, SixPullbackSearch::Unsat));
        assert_eq!(stats.first_activations, 1);
        assert_eq!(stats.first_rootless, 1);
    }

    #[test]
    fn dual_unary_blocks_invalid_first_and_middle_sources() {
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let mut good = Vec::new();
        let mut bad = None;
        for bit in 0..DEGREE {
            let seed = BigUint::one() << bit;
            let x = basis.from_coordinates(&seed).unwrap();
            if points_with_x(&kc.curve, &x).is_empty() {
                bad.get_or_insert(seed);
            }
            if bad.is_some() {
                break;
            }
        }
        for tail in 1..DEGREE - 3 {
            let seed = BigUint::one()
                | (BigUint::one() << tail)
                | (BigUint::one() << (tail + 1))
                | (BigUint::one() << (tail + 2))
                | (BigUint::one() << (tail + 3));
            let x = basis.from_coordinates(&seed).unwrap();
            if !points_with_x(&kc.curve, &x).is_empty() {
                good.push(seed);
            }
            if good.len() == 2 {
                break;
            }
        }
        let bad = bad.expect("some weight-one abscissa has no rational lift");
        assert_eq!(good.len(), 2);
        for side in [0, 2] {
            let mut encoding =
                encode_pullback_six_dual_endpoint(&kc, kc.generator(), 0, 5).unwrap();
            encoding.solver.lower_short_xors_to_cnf(4).unwrap();
            encoding.solver.set_xor_local_propagation();
            encoding
                .fix_seed(0, if side == 0 { &bad } else { &good[0] })
                .unwrap();
            encoding.fix_seed(1, &good[1]).unwrap();
            if side == 2 {
                encoding.fix_seed(2, &bad).unwrap();
            }
            encoding.solver.conflict_budget = 1_000;
            let (result, stats) = encoding.solve_verified_target_root_unary(&kc, 1).unwrap();
            assert!(matches!(result, SixPullbackSearch::Unsat));
            assert!(stats.unary_blocks >= 1);
            assert!(stats.unary_checks >= 1);
            if side == 2 {
                assert!(stats.first_finite_pairs >= 1);
            }
        }
    }
}
