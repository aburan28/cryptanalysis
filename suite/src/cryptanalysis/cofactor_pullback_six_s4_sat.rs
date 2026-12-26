//! Six-source ECC2K-130 search with a single full-width symmetrized S4
//! constraint on the middle three leaves. The residual abscissa is lazily
//! restricted by exact endpoint group arithmetic; every model is replayed.

use std::collections::{BTreeSet, HashSet};

use num_bigint::BigUint;
use num_traits::Zero;

use crate::binary_ecc::{curve::point_neg, BinaryPoint};
use crate::cryptanalysis::cofactor_pullback_sat::pullback_targets;
use crate::cryptanalysis::cofactor_pullback_six_sat::{
    verify_six_pullback_witness, SixPullbackSearch,
};
use crate::cryptanalysis::ecc2k130_index_calculus::{CheckpointBasis, DEGREE};
use crate::cryptanalysis::full_width_s4_sat::add_variable_s4_with_product;
use crate::cryptanalysis::koblitz_index_calculus::{points_with_x, KoblitzCurve};
use crate::cryptanalysis::projected_s3_sat::{allocate_field, conversion_rows, model_field};
use crate::cryptanalysis::projected_weight_sat::{
    add_at_most, add_linear_map, add_product_karatsuba128,
};
use crate::cryptanalysis::sat::{SolveResult, Solver};

#[derive(Debug, Default)]
pub struct SixS4Stats {
    pub activations: usize,
    pub rootless: usize,
    pub finite: usize,
    pub guarded_clauses: usize,
    pub group_ns: u64,
}

pub struct SixS4Encoding {
    pub solver: Solver,
    seeds: [u32; 6],
    sources: [u32; 6],
    residual: u32,
    target: BinaryPoint,
    branch_target: BinaryPoint,
    branch: usize,
    max_weight: usize,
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

/// Exact CNF for `guard is false => bridge belongs to roots`, for up to
/// eight distinct abscissae. A small set of distinguishing bits identifies
/// each root; every other bit is conditional on that identifier. Unsupported
/// distinguishing-bit patterns are forbidden. This prevents mixed roots.
pub(crate) fn guarded_root_set_clauses(
    guard: &[i32],
    bridge: u32,
    roots: &[BigUint],
    width: u32,
) -> Vec<Vec<i32>> {
    assert!(width > 0 && width <= DEGREE);
    let roots: Vec<_> = roots
        .iter()
        .cloned()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    assert!(roots.len() <= 8);
    assert!(roots.iter().all(|root| root.bits() <= u64::from(width)));
    if roots.is_empty() {
        return vec![guard.to_vec()];
    }

    let mut distinguishing = Vec::new();
    while (0..roots.len()).any(|i| {
        (i + 1..roots.len()).any(|j| {
            distinguishing
                .iter()
                .all(|&bit| roots[i].bit(bit) == roots[j].bit(bit))
        })
    }) {
        let next = (0..width as u64)
            .find(|bit| {
                !distinguishing.contains(bit)
                    && (0..roots.len()).any(|i| {
                        (i + 1..roots.len()).any(|j| {
                            roots[i].bit(*bit) != roots[j].bit(*bit)
                                && distinguishing
                                    .iter()
                                    .all(|&old| roots[i].bit(old) == roots[j].bit(old))
                        })
                    })
            })
            .expect("distinct roots must have a distinguishing bit");
        distinguishing.push(next);
    }
    let signature = |root: &BigUint| {
        distinguishing
            .iter()
            .enumerate()
            .fold(0usize, |mask, (i, &bit)| {
                mask | ((root.bit(bit) as usize) << i)
            })
    };
    let supported: BTreeSet<_> = roots.iter().map(&signature).collect();
    let mut clauses = Vec::new();
    for pattern in 0..(1usize << distinguishing.len()) {
        if supported.contains(&pattern) {
            continue;
        }
        let mut clause = guard.to_vec();
        for (i, &bit) in distinguishing.iter().enumerate() {
            let variable = (bridge + bit as u32) as i32;
            clause.push(if pattern & (1 << i) != 0 {
                -variable
            } else {
                variable
            });
        }
        clauses.push(clause);
    }
    for root in &roots {
        let pattern = signature(root);
        let mut mismatch = guard.to_vec();
        for (i, &bit) in distinguishing.iter().enumerate() {
            let variable = (bridge + bit as u32) as i32;
            mismatch.push(if pattern & (1 << i) != 0 {
                -variable
            } else {
                variable
            });
        }
        for bit in 0..width {
            if distinguishing.contains(&(bit as u64)) {
                continue;
            }
            let mut clause = mismatch.clone();
            let variable = (bridge + bit) as i32;
            clause.push(if root.bit(bit as u64) {
                variable
            } else {
                -variable
            });
            clauses.push(clause);
        }
    }
    clauses
}

fn endpoint_roots(
    curve: &KoblitzCurve,
    basis: &CheckpointBasis,
    branch_target: &BinaryPoint,
    seeds: &[BigUint; 3],
) -> Result<Vec<BigUint>, String> {
    let mut lifts = Vec::with_capacity(3);
    for seed in seeds {
        let x = basis.from_coordinates(seed)?;
        let choices = points_with_x(&curve.curve, &x);
        if choices.is_empty() {
            return Ok(Vec::new());
        }
        lifts.push(choices);
    }
    let mut roots = BTreeSet::new();
    for p0 in &lifts[0] {
        for p1 in &lifts[1] {
            for p5 in &lifts[2] {
                let endpoint_sum = curve.add(&curve.add(p0, p1), p5);
                let residual = curve.add(branch_target, &point_neg(&endpoint_sum));
                if let BinaryPoint::Affine { x, .. } = residual {
                    roots.insert(x.to_biguint());
                }
            }
        }
    }
    assert!(
        roots.len() <= 8,
        "three endpoint lifts produced over eight roots"
    );
    Ok(roots.into_iter().collect())
}

/// Six weight-bounded source domains plus one variable-residual S4 equation.
pub fn encode_pullback_six_s4_residual(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    branch: usize,
    max_weight: usize,
) -> Result<SixS4Encoding, String> {
    if max_weight == 0 || max_weight > DEGREE as usize || branch >= 4 {
        return Err("invalid six-source weight or branch".into());
    }
    let branch_target = pullback_targets(curve, target)?[branch].clone();
    let conversion = conversion_rows()?;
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
    let residual = allocate_field(&mut solver);
    add_variable_s4_with_product(
        &mut solver,
        [sources[2], sources[3], sources[4]],
        residual,
        &curve.curve.irreducible,
        add_product_karatsuba128,
    );
    let endpoints: Vec<u32> = [seeds[0], seeds[1], seeds[5]]
        .into_iter()
        .flat_map(|start| (0..DEGREE).map(move |bit| start + bit))
        .collect();
    let middle: Vec<u32> = seeds[2..5]
        .iter()
        .flat_map(|&start| (0..DEGREE).map(move |bit| start + bit))
        .collect();
    solver.set_branch_priority_tiers(&[&endpoints, &middle]);
    Ok(SixS4Encoding {
        solver,
        seeds,
        sources,
        residual,
        target: target.clone(),
        branch_target,
        branch,
        max_weight,
    })
}

impl SixS4Encoding {
    pub fn source_wires(&self) -> [u32; 6] {
        self.sources
    }

    pub fn residual_wire(&self) -> u32 {
        self.residual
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

    /// Search under the caller's SAT budget. Models are accepted only after
    /// the separate exact six-point and signed-row verifier replays them.
    pub fn solve_verified(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
    ) -> Result<(SixPullbackSearch, SixS4Stats), String> {
        let basis = CheckpointBasis::new()?;
        let endpoint_starts = [self.seeds[0], self.seeds[1], self.seeds[5]];
        let trigger: Vec<u32> = endpoint_starts
            .iter()
            .flat_map(|&start| (0..DEGREE).map(move |bit| start + bit))
            .collect();
        let residual = self.residual;
        let branch_target = self.branch_target.clone();
        let max_weight = self.max_weight;
        let mut seen = HashSet::new();
        let mut stats = SixS4Stats::default();
        let mut theory = |assignment: &[Option<bool>]| {
            let endpoint_seeds: [BigUint; 3] = endpoint_starts.map(|start| {
                let mut seed = BigUint::zero();
                for bit in 0..DEGREE {
                    if assignment[(start + bit - 1) as usize] == Some(true) {
                        seed.set_bit(bit as u64, true);
                    }
                }
                seed
            });
            if !seen.insert(endpoint_seeds.clone()) {
                return None;
            }
            let started = std::time::Instant::now();
            let roots = endpoint_roots(curve, &basis, &branch_target, &endpoint_seeds)
                .expect("normal endpoint seed in range");
            let guard: Vec<_> = endpoint_starts
                .into_iter()
                .zip(&endpoint_seeds)
                .flat_map(|(start, seed)| sparse_seed_guard(seed, start, max_weight))
                .collect();
            let clauses = guarded_root_set_clauses(&guard, residual, &roots, DEGREE);
            stats.activations += 1;
            stats.rootless += usize::from(roots.is_empty());
            stats.finite += usize::from(!roots.is_empty());
            stats.guarded_clauses += clauses.len();
            stats.group_ns += started.elapsed().as_nanos() as u64;
            if stats.activations <= 8 {
                eprintln!(
                    "s4_residual_root activation={} roots={} guard={} clauses={}",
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
            match self.solver.solve_with_lazy_clauses(&trigger, &mut theory) {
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
                        self.branch,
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
    use crate::binary_ecc::F2mElement;
    use crate::cryptanalysis::ecc2k130_index_calculus::curve;
    use num_traits::One;

    fn fix_field(solver: &mut Solver, start: u32, value: &F2mElement) {
        let bits = value.to_biguint();
        for bit in 0..DEGREE {
            let var = (start + bit) as i32;
            solver.add_clause(vec![if bits.bit(bit as u64) { var } else { -var }]);
        }
    }

    #[test]
    fn guarded_up_to_eight_roots_are_exact() {
        let cases: [&[u32]; 5] = [
            &[],
            &[3],
            &[3, 12],
            &[0, 3, 9, 14],
            &[0, 1, 3, 5, 7, 9, 11, 15],
        ];
        for roots in cases {
            let roots_big: Vec<_> = roots.iter().map(|&value| BigUint::from(value)).collect();
            let clauses = guarded_root_set_clauses(&[-1], 2, &roots_big, 4);
            for active in [false, true] {
                for value in 0..16u32 {
                    let mut solver = Solver::new(5);
                    for clause in &clauses {
                        solver.add_clause(clause.clone());
                    }
                    solver.add_clause(vec![if active { 1 } else { -1 }]);
                    for bit in 0..4 {
                        let var = (2 + bit) as i32;
                        solver.add_clause(vec![if value & (1 << bit) != 0 { var } else { -var }]);
                    }
                    let expected = !active || roots.contains(&value);
                    assert_eq!(solver.solve() == SolveResult::Sat, expected);
                }
            }
        }
    }

    #[test]
    fn exact_six_s4_residual_fixed_witness_and_wrong_target() {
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
        let source_sum = sources
            .iter()
            .fold(BinaryPoint::Infinity, |acc, point| kc.add(&acc, point));
        let target = kc.mul(&source_sum, &BigUint::from(4u8));
        let branch = pullback_targets(&kc, &target)
            .unwrap()
            .iter()
            .position(|point| *point == source_sum)
            .unwrap();
        let middle_sum = sources[2..5]
            .iter()
            .fold(BinaryPoint::Infinity, |acc, point| kc.add(&acc, point));
        let BinaryPoint::Affine { x: residual_x, .. } = middle_sum else {
            panic!("constructed middle sum is identity")
        };
        let witness = verify_six_pullback_witness(&kc, &target, branch, &seeds, 5)
            .unwrap()
            .unwrap();
        assert_eq!(witness.source_points, sources);
        assert!(!witness.signed_frobenius_row.is_empty());

        let mut encoding = encode_pullback_six_s4_residual(&kc, &target, branch, 5).unwrap();
        let (lowered, clauses) = encoding.solver.lower_short_xors_to_cnf(4).unwrap();
        encoding.solver.set_xor_local_propagation();
        eprintln!("s4_six_lowered_xors={lowered} added_clauses={clauses}");
        eprintln!(
            "s4_six_circuit vars={} clauses={} xors={}",
            encoding.solver.n_vars(),
            encoding.solver.n_original_clauses(),
            encoding.solver.n_xors()
        );
        let source_wires = encoding.source_wires();
        for i in 0..6 {
            encoding.fix_seed(i, &seeds[i]).unwrap();
            let BinaryPoint::Affine { x, .. } = &sources[i] else {
                unreachable!()
            };
            fix_field(&mut encoding.solver, source_wires[i], x);
        }
        let residual_wire = encoding.residual_wire();
        fix_field(&mut encoding.solver, residual_wire, &residual_x);
        let (result, stats) = encoding.solve_verified(&kc, 1).unwrap();
        assert!(matches!(result, SixPullbackSearch::Witness(_)));
        assert_eq!(stats.activations, 1);
        assert_eq!(stats.rootless, 0);

        let endpoint_seeds = [seeds[0].clone(), seeds[1].clone(), seeds[5].clone()];
        let wrong_target = (17u32..)
            .map(|k| kc.mul(kc.generator(), &BigUint::from(k)))
            .find(|point| {
                pullback_targets(&kc, point)
                    .ok()
                    .and_then(|branches| {
                        endpoint_roots(&kc, &basis, &branches[branch], &endpoint_seeds).ok()
                    })
                    .is_some_and(|roots| !roots.contains(&residual_x.to_biguint()))
            })
            .unwrap();
        let mut wrong = encode_pullback_six_s4_residual(&kc, &wrong_target, branch, 5).unwrap();
        wrong.solver.lower_short_xors_to_cnf(4).unwrap();
        wrong.solver.set_xor_local_propagation();
        let source_wires = wrong.source_wires();
        for i in 0..6 {
            wrong.fix_seed(i, &seeds[i]).unwrap();
            let BinaryPoint::Affine { x, .. } = &sources[i] else {
                unreachable!()
            };
            fix_field(&mut wrong.solver, source_wires[i], x);
        }
        let residual_wire = wrong.residual_wire();
        fix_field(&mut wrong.solver, residual_wire, &residual_x);
        let (result, stats) = wrong.solve_verified(&kc, 1).unwrap();
        assert!(matches!(result, SixPullbackSearch::Unsat));
        assert_eq!(stats.activations, 1);
        eprintln!(
            "s4_six_fixed_control_total_s={:.3}",
            started.elapsed().as_secs_f64()
        );
    }
}
