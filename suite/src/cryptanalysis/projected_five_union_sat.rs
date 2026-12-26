//! Exact two-arm ECC2K-130 five-summand SAT candidate circuit. Each leaf
//! chooses a projected normal-weight point or its adjacent-Frobenius image.
//! A model is accepted only after S6, direct group and original-column row
//! replay. This encoding has no established ordinary-target relation yield.

use std::collections::{BTreeSet, HashSet};

use num_bigint::BigUint;

use crate::binary_ecc::curve::point_neg;
use crate::binary_ecc::{BinaryPoint, F2mElement};
use crate::cryptanalysis::binary_semaev_s6::{
    verify_projected_five_sum_with_adjacent, ProjectedFiveWitness,
};
use crate::cryptanalysis::ecc2k130_index_calculus::{CheckpointBasis, DEGREE};
use crate::cryptanalysis::koblitz_index_calculus::{points_with_x, KoblitzCurve};
use crate::cryptanalysis::projected_five_sat::{
    add_fixed_target_s3_with_product, add_variable_s3_with_product,
};
use crate::cryptanalysis::projected_s3_sat::{
    add_side_with_source_product, allocate_field, conversion_rows, model_field, Side,
};
use crate::cryptanalysis::projected_weight_sat::{
    add_linear_map, add_product, add_product_karatsuba, add_product_karatsuba128,
    add_product_karatsuba32, frobenius_rows, CorrelatedFrobeniusProduct, ProductAdder,
};
use crate::cryptanalysis::sat::{SolveResult, Solver};

#[derive(Clone, Copy)]
struct UnionSide {
    source: Side,
    #[cfg(test)]
    transformed: Option<u32>,
    #[cfg(test)]
    product: Option<u32>,
    #[cfg(test)]
    squared: Option<u32>,
    chosen: u32,
    branch: Option<u32>,
}

pub enum UnionFiveSearch {
    Witness(Box<ProjectedFiveWitness>),
    Unsat,
    Exhausted,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct LazyBridgeStats {
    pub activations: usize,
    pub target_activations: usize,
    pub target_roots: usize,
    pub leaf_checks: usize,
    pub blocked_leaves: usize,
    pub leaf_guarded_clauses: usize,
    pub blocked_pairs: usize,
    pub guarded_clauses: usize,
    pub group_ns: u64,
}

/// Guarded exact consequences for a bridge with zero, one or two possible
/// abscissae. The two-root case uses a differing anchor bit, so the clauses
/// enforce one whole root rather than an arbitrary bitwise mixture.
pub(crate) fn first_bridge_clauses(guard: &[i32], bridge: u32, roots: &[BigUint]) -> Vec<Vec<i32>> {
    assert!(roots.len() <= 2);
    if roots.is_empty() {
        return vec![guard.to_vec()];
    }
    let anchor = if roots.len() == 2 {
        (0..DEGREE).find(|&t| roots[0].bit(t as u64) != roots[1].bit(t as u64))
    } else {
        None
    };
    let mut clauses = Vec::new();
    for t in 0..DEGREE {
        let variable = (bridge + t) as i32;
        let bit = roots[0].bit(t as u64);
        if roots.len() == 1 || roots[1].bit(t as u64) == bit {
            let mut clause = guard.to_vec();
            clause.push(if bit { variable } else { -variable });
            clauses.push(clause);
        } else if Some(t) != anchor {
            let anchor_variable = (bridge + anchor.unwrap()) as i32;
            let equal = bit == roots[0].bit(anchor.unwrap() as u64);
            let mut first = guard.to_vec();
            let mut second = guard.to_vec();
            if equal {
                first.extend([-anchor_variable, variable]);
                second.extend([anchor_variable, -variable]);
            } else {
                first.extend([anchor_variable, variable]);
                second.extend([-anchor_variable, -variable]);
            }
            clauses.push(first);
            clauses.push(second);
        }
    }
    clauses
}

fn target_root_abscissae(
    curve: &KoblitzCurve,
    basis: &CheckpointBasis,
    target: &BinaryPoint,
    seed: &BigUint,
    adjacent: bool,
) -> Vec<BigUint> {
    let mut roots = BTreeSet::new();
    for chosen in finite_chosen_leaf_points(curve, basis, seed, adjacent) {
        if let BinaryPoint::Affine { x, .. } = curve.add(target, &point_neg(&chosen)) {
            roots.insert(x.to_biguint());
        }
    }
    assert!(roots.len() <= 2, "last leaf has more than two target roots");
    roots.into_iter().collect()
}

fn finite_chosen_leaf_points(
    curve: &KoblitzCurve,
    basis: &CheckpointBasis,
    seed: &BigUint,
    adjacent: bool,
) -> Vec<BinaryPoint> {
    let seed_x = basis.from_coordinates(seed).expect("valid normal seed");
    let mut choices = Vec::new();
    for lift in points_with_x(&curve.curve, &seed_x) {
        let source = curve.mul(&lift, &BigUint::from(4u8));
        if source == BinaryPoint::Infinity {
            continue;
        }
        let chosen = if adjacent {
            curve.add(&source, &curve.frobenius(&source))
        } else {
            source
        };
        if chosen != BinaryPoint::Infinity {
            choices.push(chosen);
        }
    }
    choices
}

/// Negation of the current support and selector assignment. Under the
/// at-most-five circuit, five chosen one-bits determine every zero-bit.
fn leaf_block_guard(side: UnionSide, seed: &BigUint, adjacent: bool) -> Vec<i32> {
    let exact_weight_five = seed.count_ones() == 5;
    let mut guard = Vec::new();
    for t in 0..DEGREE {
        let bit = seed.bit(t as u64);
        if !exact_weight_five || bit {
            let var = (side.source.normal + t) as i32;
            guard.push(if bit { -var } else { var });
        }
    }
    if let Some(selector) = side.branch {
        let var = selector as i32;
        guard.push(if adjacent { -var } else { var });
    }
    guard
}

/// Exact finite root domain, encoded without fresh variables so it can be
/// inserted during SAT search. A few existing bridge bits identify each root.
fn finite_bridge_clauses(guard: &[i32], bridge: u32, roots: &[BigUint]) -> Vec<Vec<i32>> {
    if roots.is_empty() {
        return vec![guard.to_vec()];
    }
    let mut anchors = Vec::new();
    loop {
        let signatures: BTreeSet<Vec<bool>> = roots
            .iter()
            .map(|root| anchors.iter().map(|&t| root.bit(t as u64)).collect())
            .collect();
        if signatures.len() == roots.len() {
            break;
        }
        let next = (0..DEGREE)
            .filter(|t| !anchors.contains(t))
            .max_by_key(|&t| {
                roots
                    .iter()
                    .map(|root| {
                        let mut signature: Vec<_> =
                            anchors.iter().map(|&a| root.bit(a as u64)).collect();
                        signature.push(root.bit(t as u64));
                        signature
                    })
                    .collect::<BTreeSet<_>>()
                    .len()
            })
            .expect("distinct roots differ on a field bit");
        anchors.push(next);
    }
    let mut clauses = Vec::new();
    for pattern in 0..(1usize << anchors.len()) {
        let mut mismatch = guard.to_vec();
        for (i, &t) in anchors.iter().enumerate() {
            let var = (bridge + t) as i32;
            mismatch.push(if pattern & (1 << i) == 0 { var } else { -var });
        }
        let matched = roots.iter().find(|root| {
            anchors
                .iter()
                .enumerate()
                .all(|(i, &t)| root.bit(t as u64) == (pattern & (1 << i) != 0))
        });
        if let Some(root) = matched {
            for t in 0..DEGREE {
                if anchors.contains(&t) {
                    continue;
                }
                let mut clause = mismatch.clone();
                let var = (bridge + t) as i32;
                clause.push(if root.bit(t as u64) { var } else { -var });
                clauses.push(clause);
            }
        } else {
            clauses.push(mismatch);
        }
    }
    clauses
}

pub struct ProjectedFiveUnionEncoding {
    pub solver: Solver,
    sides: [UnionSide; 5],
    bridges: [u32; 3],
    target: BinaryPoint,
    max_weight: usize,
}

/// The original projected x is nonzero for any rational source in this base.
/// `x*z=x²+1` then forces `z=x+1/x` without an inversion gadget. Models
/// without a rational source are filtered by independent group replay.
fn add_union_side(
    solver: &mut Solver,
    curve: &KoblitzCurve,
    conversion: &[Vec<usize>],
    f4: &[Vec<usize>],
    f8: &[Vec<usize>],
    f16: &[Vec<usize>],
    square: &[Vec<usize>],
    max_weight: usize,
    allow_adjacent: bool,
    product_adder: ProductAdder,
    correlated_source: Option<&CorrelatedFrobeniusProduct>,
) -> UnionSide {
    let irr = &curve.curve.irreducible;
    let source = add_side_with_source_product(
        solver,
        irr,
        conversion,
        f4,
        f8,
        f16,
        max_weight,
        product_adder,
        correlated_source,
    );
    if !allow_adjacent {
        return UnionSide {
            source,
            #[cfg(test)]
            transformed: None,
            #[cfg(test)]
            product: None,
            #[cfg(test)]
            squared: None,
            chosen: source.projected_x,
            branch: None,
        };
    }
    let transformed = allocate_field(solver);
    let product = allocate_field(solver);
    let squared = allocate_field(solver);
    product_adder(
        solver,
        source.projected_x,
        transformed,
        Some(product),
        false,
        irr,
    );
    add_linear_map(solver, source.projected_x, squared, square);
    for t in 0..DEGREE {
        solver.add_xor(&[product + t, squared + t], t == 0);
    }
    let chosen = allocate_field(solver);
    let branch = *solver.add_vars(1).start();
    let b = branch as i32;
    for t in 0..DEGREE {
        let p = (source.projected_x + t) as i32;
        let z = (transformed + t) as i32;
        let c = (chosen + t) as i32;
        // branch=0 => chosen=p; branch=1 => chosen=z.
        solver.add_clause(vec![b, -p, c]);
        solver.add_clause(vec![b, p, -c]);
        solver.add_clause(vec![-b, -z, c]);
        solver.add_clause(vec![-b, z, -c]);
    }
    UnionSide {
        source,
        #[cfg(test)]
        transformed: Some(transformed),
        #[cfg(test)]
        product: Some(product),
        #[cfg(test)]
        squared: Some(squared),
        chosen,
        branch: Some(branch),
    }
}

pub fn encode_projected_five_union_s3(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
) -> Result<ProjectedFiveUnionEncoding, String> {
    encode_projected_five_union_s3_masked(curve, target, max_weight, [true; 5])
}

/// Restrict adjacent-image arms to the declared slots. This changes the
/// searched family and avoids allocating transform gadgets at other slots.
pub fn encode_projected_five_union_s3_masked(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    adjacent_mask: [bool; 5],
) -> Result<ProjectedFiveUnionEncoding, String> {
    encode_projected_five_union_s3_masked_with_product(
        curve,
        target,
        max_weight,
        adjacent_mask,
        add_product,
        0,
        false,
    )
}

/// Experimental whole-circuit Karatsuba backend. Candidate relations still
/// require exact group/S6 and signed-column replay before acceptance.
pub fn encode_projected_five_union_s3_masked_karatsuba(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    adjacent_mask: [bool; 5],
) -> Result<ProjectedFiveUnionEncoding, String> {
    encode_projected_five_union_s3_masked_with_product(
        curve,
        target,
        max_weight,
        adjacent_mask,
        add_product_karatsuba,
        0,
        false,
    )
}

/// Experimental threshold-32 Karatsuba backend for the same masked family.
pub fn encode_projected_five_union_s3_masked_karatsuba32(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    adjacent_mask: [bool; 5],
) -> Result<ProjectedFiveUnionEncoding, String> {
    encode_projected_five_union_s3_masked_with_product(
        curve,
        target,
        max_weight,
        adjacent_mask,
        add_product_karatsuba32,
        0,
        false,
    )
}

/// Experimental one-split Karatsuba backend for the same masked family.
pub fn encode_projected_five_union_s3_masked_karatsuba128(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    adjacent_mask: [bool; 5],
) -> Result<ProjectedFiveUnionEncoding, String> {
    encode_projected_five_union_s3_masked_with_product(
        curve,
        target,
        max_weight,
        adjacent_mask,
        add_product_karatsuba128,
        0,
        false,
    )
}

/// Same masked five-S3 circuit, with only `u^4*u^8` on each projected
/// source replaced by its exact quadratic normal-coordinate ANF.
pub fn encode_projected_five_union_s3_correlated_source(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    adjacent_mask: [bool; 5],
) -> Result<ProjectedFiveUnionEncoding, String> {
    encode_projected_five_union_s3_masked_with_source(
        curve,
        target,
        max_weight,
        adjacent_mask,
        add_product_karatsuba128,
        0,
        false,
        true,
    )
}

/// Experimental decomposition where exact group-root theory replaces the
/// first S3 circuit. The other three S3 links remain encoded.
pub fn encode_projected_five_union_s3_lazy_first_bridge(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    adjacent_mask: [bool; 5],
) -> Result<ProjectedFiveUnionEncoding, String> {
    encode_projected_five_union_s3_masked_with_product(
        curve,
        target,
        max_weight,
        adjacent_mask,
        add_product_karatsuba128,
        1,
        false,
    )
}

/// Exact three-leaf group-root theory replaces the first two S3 links.
pub fn encode_projected_five_union_s3_lazy_three_leaf_bridge(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    adjacent_mask: [bool; 5],
) -> Result<ProjectedFiveUnionEncoding, String> {
    encode_projected_five_union_s3_masked_with_product(
        curve,
        target,
        max_weight,
        adjacent_mask,
        add_product_karatsuba128,
        2,
        false,
    )
}

/// Replace the fixed-target S3 link with exact Q-P5 abscissa roots.
/// The first two links also use the existing three-leaf group theory.
pub fn encode_projected_five_union_s3_target_root_bridge(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    adjacent_mask: [bool; 5],
) -> Result<ProjectedFiveUnionEncoding, String> {
    encode_projected_five_union_s3_masked_with_product(
        curve,
        target,
        max_weight,
        adjacent_mask,
        add_product_karatsuba128,
        2,
        true,
    )
}

fn encode_projected_five_union_s3_masked_with_product(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    adjacent_mask: [bool; 5],
    product_adder: ProductAdder,
    lazy_prefix: usize,
    lazy_target: bool,
) -> Result<ProjectedFiveUnionEncoding, String> {
    encode_projected_five_union_s3_masked_with_source(
        curve,
        target,
        max_weight,
        adjacent_mask,
        product_adder,
        lazy_prefix,
        lazy_target,
        false,
    )
}

fn encode_projected_five_union_s3_masked_with_source(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    adjacent_mask: [bool; 5],
    product_adder: ProductAdder,
    lazy_prefix: usize,
    lazy_target: bool,
    correlated_source: bool,
) -> Result<ProjectedFiveUnionEncoding, String> {
    if curve.n != DEGREE
        || curve.a != 0
        || curve.cofactor != BigUint::from(4u8)
        || curve.curve.b != F2mElement::one(DEGREE)
        || max_weight > DEGREE as usize
    {
        return Err("five-sum union SAT requires ECC2K-130 K0".into());
    }
    let BinaryPoint::Affine { x: target_x, .. } = target else {
        return Err("five-sum union target must be nonzero".into());
    };
    if !curve.curve.is_on_curve(target)
        || curve.mul(target, &curve.subgroup_order) != BinaryPoint::Infinity
    {
        return Err("five-sum union target must be in the prime subgroup".into());
    }
    let irr = &curve.curve.irreducible;
    let conversion = conversion_rows()?;
    let correlated_rows = if correlated_source {
        Some(CorrelatedFrobeniusProduct::new(&conversion, irr)?)
    } else {
        None
    };
    let f4 = frobenius_rows(irr, 2);
    let f8 = frobenius_rows(irr, 3);
    let f16 = frobenius_rows(irr, 4);
    let square = frobenius_rows(irr, 1);
    let mut solver = Solver::new(0);
    let sides = std::array::from_fn(|i| {
        add_union_side(
            &mut solver,
            curve,
            &conversion,
            &f4,
            &f8,
            &f16,
            &square,
            max_weight,
            adjacent_mask[i],
            product_adder,
            correlated_rows.as_ref(),
        )
    });
    let bridges: [u32; 3] = std::array::from_fn(|_| allocate_field(&mut solver));
    for (i, (x, y, z)) in [
        (sides[0].chosen, sides[1].chosen, bridges[0]),
        (bridges[0], sides[2].chosen, bridges[1]),
        (bridges[1], sides[3].chosen, bridges[2]),
    ]
    .into_iter()
    .enumerate()
    {
        if i >= lazy_prefix {
            add_variable_s3_with_product(&mut solver, x, y, z, irr, &square, product_adder);
        }
    }
    if !lazy_target {
        add_fixed_target_s3_with_product(
            &mut solver,
            bridges[2],
            sides[4].chosen,
            target_x,
            irr,
            product_adder,
        );
    }
    let priorities: Vec<u32> = sides
        .iter()
        .flat_map(|side| (0..DEGREE).map(move |t| side.source.normal + t))
        .collect();
    solver.set_branch_priority(&priorities);
    Ok(ProjectedFiveUnionEncoding {
        solver,
        sides,
        bridges,
        target: target.clone(),
        max_weight,
    })
}

impl ProjectedFiveUnionEncoding {
    /// Free seed and branch wire indices for external exact-circuit solving.
    /// Every external candidate still requires independent group replay.
    pub fn input_wires(&self) -> ([u32; 5], [Option<u32>; 5]) {
        (
            self.sides.map(|side| side.source.normal),
            self.sides.map(|side| side.branch),
        )
    }

    pub fn seed_coordinates(&self) -> [BigUint; 5] {
        let model = self.solver.model();
        self.sides
            .map(|side| model_field(&model, side.source.normal))
    }

    pub fn adjacent_branches(&self) -> [bool; 5] {
        let model = self.solver.model();
        self.sides
            .map(|side| side.branch.is_some_and(|b| model[(b - 1) as usize]))
    }

    pub fn fix_seed_and_branch(
        &mut self,
        side: usize,
        coordinates: &BigUint,
        adjacent: bool,
    ) -> Result<(), String> {
        if side >= 5 || coordinates.bits() > u64::from(DEGREE) {
            return Err("invalid five-sum union seed or side".into());
        }
        let source = self.sides[side];
        if adjacent && source.branch.is_none() {
            return Err("adjacent branch is outside the encoded mask".into());
        }
        for t in 0..DEGREE {
            let var = (source.source.normal + t) as i32;
            self.solver
                .add_clause(vec![if coordinates.bit(t as u64) { var } else { -var }]);
        }
        if let Some(branch) = source.branch {
            self.solver.add_clause(vec![if adjacent {
                branch as i32
            } else {
                -(branch as i32)
            }]);
        }
        Ok(())
    }

    pub fn solve_verified(&mut self, max_models: usize) -> Result<UnionFiveSearch, String> {
        for _ in 0..max_models {
            match self.solver.solve() {
                SolveResult::Unsat => return Ok(UnionFiveSearch::Unsat),
                SolveResult::Unknown => return Ok(UnionFiveSearch::Exhausted),
                SolveResult::Sat => {
                    let seeds = self.seed_coordinates();
                    let branches = self.adjacent_branches();
                    if let Some(witness) = verify_projected_five_sum_with_adjacent(
                        &self.target,
                        &seeds,
                        &branches,
                        self.max_weight as u32,
                    )? {
                        return Ok(UnionFiveSearch::Witness(Box::new(witness)));
                    }
                    let model = self.solver.model();
                    let mut block = Vec::with_capacity(5 * (DEGREE as usize + 1));
                    for side in self.sides {
                        for var in (0..DEGREE)
                            .map(|t| side.source.normal + t)
                            .chain(side.branch)
                        {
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
        Ok(UnionFiveSearch::Exhausted)
    }

    /// Replace the first S3 link by lazy, exact group-root consequences.
    /// Every returned model still goes through the independent five-point
    /// verifier. The remaining S3 links stay in the Boolean circuit.
    pub fn solve_verified_lazy_first_bridge(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
    ) -> Result<(UnionFiveSearch, LazyBridgeStats), String> {
        if self.max_weight != 5 {
            return Err("lazy first bridge requires the weight-five cap".into());
        }
        let basis = CheckpointBasis::new()?;
        let sides = [self.sides[0], self.sides[1]];
        let bridge = self.bridges[0];
        let mut trigger_vars: Vec<u32> = sides
            .iter()
            .flat_map(|side| {
                (0..DEGREE)
                    .map(move |t| side.source.normal + t)
                    .chain(side.branch)
            })
            .collect();
        trigger_vars.sort_unstable();
        let mut priorities: Vec<u32> = self
            .sides
            .iter()
            .flat_map(|side| (0..DEGREE).map(move |t| side.source.normal + t))
            .collect();
        priorities.extend(sides.iter().filter_map(|side| side.branch));
        self.solver.set_branch_priority(&priorities);

        let mut seen = HashSet::new();
        let mut stats = LazyBridgeStats::default();
        let mut theory = |assignment: &[Option<bool>]| {
            let seeds: [BigUint; 2] = std::array::from_fn(|i| {
                let mut seed = BigUint::default();
                for t in 0..DEGREE {
                    if assignment[(sides[i].source.normal + t - 1) as usize] == Some(true) {
                        seed.set_bit(t as u64, true);
                    }
                }
                seed
            });
            let branches: [bool; 2] = std::array::from_fn(|i| {
                sides[i]
                    .branch
                    .is_some_and(|v| assignment[(v - 1) as usize] == Some(true))
            });
            if !seen.insert((seeds.clone(), branches)) {
                return None;
            }
            let started = std::time::Instant::now();
            let mut guard = Vec::new();
            let mut choices: [Vec<BinaryPoint>; 2] = std::array::from_fn(|_| Vec::new());
            for i in 0..2 {
                let support_only = seeds[i].count_ones() == 5;
                for t in 0..DEGREE {
                    let bit = seeds[i].bit(t as u64);
                    if !support_only || bit {
                        let var = (sides[i].source.normal + t) as i32;
                        guard.push(if bit { -var } else { var });
                    }
                }
                if let Some(selector) = sides[i].branch {
                    let var = selector as i32;
                    guard.push(if branches[i] { -var } else { var });
                }
                let seed_x = basis
                    .from_coordinates(&seeds[i])
                    .expect("valid normal seed");
                for lift in points_with_x(&curve.curve, &seed_x) {
                    let source = curve.mul(&lift, &BigUint::from(4u8));
                    if source == BinaryPoint::Infinity {
                        continue;
                    }
                    let chosen = if branches[i] {
                        curve.add(&source, &curve.frobenius(&source))
                    } else {
                        source
                    };
                    if chosen != BinaryPoint::Infinity {
                        choices[i].push(chosen);
                    }
                }
            }
            let mut roots = BTreeSet::new();
            for left in &choices[0] {
                for right in &choices[1] {
                    if let BinaryPoint::Affine { x, .. } = curve.add(left, right) {
                        roots.insert(x.to_biguint());
                    }
                }
            }
            assert!(roots.len() <= 2, "first S3 has more than two group roots");
            let roots: Vec<_> = roots.into_iter().collect();
            let clauses = first_bridge_clauses(&guard, bridge, &roots);
            stats.activations += 1;
            stats.blocked_pairs += usize::from(roots.is_empty());
            stats.guarded_clauses += clauses.len();
            stats.group_ns += started.elapsed().as_nanos() as u64;
            if stats.activations <= 8 {
                eprintln!(
                    "lazy_bridge activation={} roots={} guard={} clauses={}",
                    stats.activations,
                    roots.len(),
                    guard.len(),
                    clauses.len()
                );
            }
            Some(clauses)
        };
        let mut outcome = UnionFiveSearch::Exhausted;
        for _ in 0..max_models {
            match self
                .solver
                .solve_with_lazy_clauses(&trigger_vars, &mut theory)
            {
                SolveResult::Unsat => {
                    outcome = UnionFiveSearch::Unsat;
                    break;
                }
                SolveResult::Unknown => break,
                SolveResult::Sat => {
                    let seeds = self.seed_coordinates();
                    let branches = self.adjacent_branches();
                    if let Some(witness) = verify_projected_five_sum_with_adjacent(
                        &self.target,
                        &seeds,
                        &branches,
                        self.max_weight as u32,
                    )? {
                        outcome = UnionFiveSearch::Witness(Box::new(witness));
                        break;
                    }
                    let model = self.solver.model();
                    let mut block = Vec::with_capacity(5 * (DEGREE as usize + 1));
                    for side in self.sides {
                        for var in (0..DEGREE)
                            .map(|t| side.source.normal + t)
                            .chain(side.branch)
                        {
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

    /// Replace the first two S3 links by the exact abscissae of three
    /// projected group points. A model is accepted only after independent
    /// five-point group, S6 and signed-row replay.
    pub fn solve_verified_lazy_three_leaf_bridge(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
    ) -> Result<(UnionFiveSearch, LazyBridgeStats), String> {
        self.solve_verified_lazy_three_leaf_bridge_inner(curve, max_models, false, false, false)
    }

    pub fn solve_verified_target_root_bridge(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
    ) -> Result<(UnionFiveSearch, LazyBridgeStats), String> {
        self.solve_verified_lazy_three_leaf_bridge_inner(curve, max_models, true, false, false)
    }

    pub fn solve_verified_target_root_tiered(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
    ) -> Result<(UnionFiveSearch, LazyBridgeStats), String> {
        self.solve_verified_lazy_three_leaf_bridge_inner(curve, max_models, true, true, false)
    }

    pub fn solve_verified_target_root_leaf_filtered(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
    ) -> Result<(UnionFiveSearch, LazyBridgeStats), String> {
        self.solve_verified_lazy_three_leaf_bridge_inner(curve, max_models, true, true, true)
    }

    fn solve_verified_lazy_three_leaf_bridge_inner(
        &mut self,
        curve: &KoblitzCurve,
        max_models: usize,
        target_root: bool,
        tiered: bool,
        leaf_filter: bool,
    ) -> Result<(UnionFiveSearch, LazyBridgeStats), String> {
        if self.max_weight != 5 {
            return Err("lazy three-leaf bridge requires the weight-five cap".into());
        }
        let basis = CheckpointBasis::new()?;
        let sides = [self.sides[0], self.sides[1], self.sides[2]];
        let leaf_sides = [self.sides[0], self.sides[1], self.sides[2], self.sides[3]];
        let bridge = self.bridges[1];
        let last = self.sides[4];
        let target = self.target.clone();
        let target_bridge = self.bridges[2];
        let trigger_sides: &[UnionSide] = if target_root {
            std::slice::from_ref(&last)
        } else {
            &sides
        };
        let mut trigger_vars: Vec<u32> = trigger_sides
            .iter()
            .flat_map(|side| {
                (0..DEGREE)
                    .map(move |t| side.source.normal + t)
                    .chain(side.branch)
            })
            .collect();
        trigger_vars.sort_unstable();
        if tiered {
            let vars = |slice: &[UnionSide]| -> Vec<u32> {
                slice
                    .iter()
                    .flat_map(|side| {
                        (0..DEGREE)
                            .map(move |t| side.source.normal + t)
                            .chain(side.branch)
                    })
                    .collect()
            };
            let fourth = vars(std::slice::from_ref(&self.sides[3]));
            let first_three = vars(&sides);
            let final_support = vars(std::slice::from_ref(&last));
            self.solver
                .set_branch_priority_tiers(&[&fourth, &first_three, &final_support]);
        } else {
            let priority_sides: &[UnionSide] = if target_root {
                std::slice::from_ref(&last)
            } else {
                &self.sides
            };
            let mut priorities: Vec<u32> = priority_sides
                .iter()
                .flat_map(|side| (0..DEGREE).map(move |t| side.source.normal + t))
                .collect();
            priorities.extend(if target_root {
                last.branch.into_iter().collect::<Vec<_>>()
            } else {
                sides.iter().filter_map(|side| side.branch).collect()
            });
            self.solver.set_branch_priority(&priorities);
        }

        let mut seen = HashSet::new();
        let mut seen_target = HashSet::new();
        let mut seen_leaf: [HashSet<(BigUint, bool)>; 4] = std::array::from_fn(|_| HashSet::new());
        let mut stats = LazyBridgeStats::default();
        let mut theory = |assignment: &[Option<bool>]| {
            let mut target_clauses = Vec::new();
            if target_root {
                let mut last_seed = BigUint::default();
                for t in 0..DEGREE {
                    if assignment[(last.source.normal + t - 1) as usize] == Some(true) {
                        last_seed.set_bit(t as u64, true);
                    }
                }
                let last_branch = last
                    .branch
                    .is_some_and(|v| assignment[(v - 1) as usize] == Some(true));
                if seen_target.insert((last_seed.clone(), last_branch)) {
                    let started = std::time::Instant::now();
                    let mut guard = Vec::new();
                    let support_only = last_seed.count_ones() == 5;
                    for t in 0..DEGREE {
                        let bit = last_seed.bit(t as u64);
                        if !support_only || bit {
                            let var = (last.source.normal + t) as i32;
                            guard.push(if bit { -var } else { var });
                        }
                    }
                    if let Some(selector) = last.branch {
                        let var = selector as i32;
                        guard.push(if last_branch { -var } else { var });
                    }
                    let roots =
                        target_root_abscissae(curve, &basis, &target, &last_seed, last_branch);
                    target_clauses = first_bridge_clauses(&guard, target_bridge, &roots);
                    stats.target_activations += 1;
                    stats.target_roots += roots.len();
                    stats.guarded_clauses += target_clauses.len();
                    stats.group_ns += started.elapsed().as_nanos() as u64;
                    if stats.target_activations <= 8 {
                        eprintln!(
                            "lazy_target_root activation={} roots={} guard={} clauses={}",
                            stats.target_activations,
                            roots.len(),
                            guard.len(),
                            target_clauses.len()
                        );
                    }
                }
            }
            if leaf_filter {
                let mut blocked_this_frontier = false;
                for (i, side) in leaf_sides.iter().enumerate() {
                    if (0..DEGREE)
                        .any(|t| assignment[(side.source.normal + t - 1) as usize].is_none())
                        || side
                            .branch
                            .is_some_and(|v| assignment[(v - 1) as usize].is_none())
                    {
                        continue;
                    }
                    let mut seed = BigUint::default();
                    for t in 0..DEGREE {
                        if assignment[(side.source.normal + t - 1) as usize] == Some(true) {
                            seed.set_bit(t as u64, true);
                        }
                    }
                    let adjacent = side
                        .branch
                        .is_some_and(|v| assignment[(v - 1) as usize] == Some(true));
                    if !seen_leaf[i].insert((seed.clone(), adjacent)) {
                        continue;
                    }
                    let started = std::time::Instant::now();
                    let finite =
                        !finite_chosen_leaf_points(curve, &basis, &seed, adjacent).is_empty();
                    stats.leaf_checks += 1;
                    if stats.leaf_checks <= 8 {
                        eprintln!(
                            "lazy_leaf check={} side={} weight={} finite={}",
                            stats.leaf_checks,
                            i,
                            seed.count_ones(),
                            finite
                        );
                    }
                    if !finite {
                        let clause = leaf_block_guard(*side, &seed, adjacent);
                        stats.blocked_leaves += 1;
                        stats.leaf_guarded_clauses += 1;
                        stats.guarded_clauses += 1;
                        blocked_this_frontier = true;
                        if stats.blocked_leaves <= 8 {
                            eprintln!(
                                "lazy_leaf block={} side={} weight={} guard={}",
                                stats.blocked_leaves,
                                i,
                                seed.count_ones(),
                                clause.len()
                            );
                        }
                        target_clauses.push(clause);
                    }
                    stats.group_ns += started.elapsed().as_nanos() as u64;
                }
                if blocked_this_frontier {
                    return Some(target_clauses);
                }
            }
            if target_root
                && sides.iter().any(|side| {
                    (0..DEGREE).any(|t| assignment[(side.source.normal + t - 1) as usize].is_none())
                        || side
                            .branch
                            .is_some_and(|v| assignment[(v - 1) as usize].is_none())
                })
            {
                return if target_clauses.is_empty() {
                    None
                } else {
                    Some(target_clauses)
                };
            }
            let seeds: [BigUint; 3] = std::array::from_fn(|i| {
                let mut seed = BigUint::default();
                for t in 0..DEGREE {
                    if assignment[(sides[i].source.normal + t - 1) as usize] == Some(true) {
                        seed.set_bit(t as u64, true);
                    }
                }
                seed
            });
            let branches: [bool; 3] = std::array::from_fn(|i| {
                sides[i]
                    .branch
                    .is_some_and(|v| assignment[(v - 1) as usize] == Some(true))
            });
            if !seen.insert((seeds.clone(), branches)) {
                return if target_clauses.is_empty() {
                    None
                } else {
                    Some(target_clauses)
                };
            }
            let started = std::time::Instant::now();
            let mut guard = Vec::new();
            let mut choices: [Vec<BinaryPoint>; 3] = std::array::from_fn(|_| Vec::new());
            for i in 0..3 {
                let support_only = seeds[i].count_ones() == 5;
                for t in 0..DEGREE {
                    let bit = seeds[i].bit(t as u64);
                    if !support_only || bit {
                        let var = (sides[i].source.normal + t) as i32;
                        guard.push(if bit { -var } else { var });
                    }
                }
                if let Some(selector) = sides[i].branch {
                    let var = selector as i32;
                    guard.push(if branches[i] { -var } else { var });
                }
                let seed_x = basis
                    .from_coordinates(&seeds[i])
                    .expect("valid normal seed");
                for lift in points_with_x(&curve.curve, &seed_x) {
                    let source = curve.mul(&lift, &BigUint::from(4u8));
                    if source == BinaryPoint::Infinity {
                        continue;
                    }
                    let chosen = if branches[i] {
                        curve.add(&source, &curve.frobenius(&source))
                    } else {
                        source
                    };
                    if chosen != BinaryPoint::Infinity {
                        choices[i].push(chosen);
                    }
                }
            }
            let mut roots = BTreeSet::new();
            for first in &choices[0] {
                for second in &choices[1] {
                    let pair = curve.add(first, second);
                    for third in &choices[2] {
                        if let BinaryPoint::Affine { x, .. } = curve.add(&pair, third) {
                            roots.insert(x.to_biguint());
                        }
                    }
                }
            }
            assert!(roots.len() <= 4, "three leaves have more than four x roots");
            let roots: Vec<_> = roots.into_iter().collect();
            let clauses = finite_bridge_clauses(&guard, bridge, &roots);
            stats.activations += 1;
            stats.blocked_pairs += usize::from(roots.is_empty());
            stats.guarded_clauses += clauses.len();
            stats.group_ns += started.elapsed().as_nanos() as u64;
            if stats.activations <= 8 {
                eprintln!(
                    "lazy_three_leaf activation={} roots={} guard={} clauses={}",
                    stats.activations,
                    roots.len(),
                    guard.len(),
                    clauses.len()
                );
            }
            target_clauses.extend(clauses);
            Some(target_clauses)
        };
        let mut outcome = UnionFiveSearch::Exhausted;
        for _ in 0..max_models {
            match self
                .solver
                .solve_with_lazy_clauses(&trigger_vars, &mut theory)
            {
                SolveResult::Unsat => {
                    outcome = UnionFiveSearch::Unsat;
                    break;
                }
                SolveResult::Unknown => break,
                SolveResult::Sat => {
                    let seeds = self.seed_coordinates();
                    let branches = self.adjacent_branches();
                    if let Some(witness) = verify_projected_five_sum_with_adjacent(
                        &self.target,
                        &seeds,
                        &branches,
                        self.max_weight as u32,
                    )? {
                        outcome = UnionFiveSearch::Witness(Box::new(witness));
                        break;
                    }
                    let model = self.solver.model();
                    let mut block = Vec::with_capacity(5 * (DEGREE as usize + 1));
                    for side in self.sides {
                        for var in (0..DEGREE)
                            .map(|t| side.source.normal + t)
                            .chain(side.branch)
                        {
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
    use crate::cryptanalysis::ecc2k130_index_calculus::{
        adjacent_frobenius_sum_x, curve, CheckpointBasis,
    };
    use crate::cryptanalysis::koblitz_index_calculus::points_with_x;
    use num_traits::One;

    fn bridge_clause_control(roots: &[BigUint], candidate: &BigUint) -> SolveResult {
        let mut solver = Solver::new(DEGREE + 1);
        solver.add_clause(vec![1]);
        for clause in first_bridge_clauses(&[-1], 2, roots) {
            solver.add_clause(clause);
        }
        for t in 0..DEGREE {
            let variable = (2 + t) as i32;
            solver.add_clause(vec![if candidate.bit(t as u64) {
                variable
            } else {
                -variable
            }]);
        }
        solver.solve()
    }

    fn finite_clause_control(roots: &[BigUint], candidate: &BigUint) -> SolveResult {
        let mut solver = Solver::new(DEGREE + 1);
        solver.add_clause(vec![1]);
        for clause in finite_bridge_clauses(&[-1], 2, roots) {
            solver.add_clause(clause);
        }
        for t in 0..DEGREE {
            let variable = (2 + t) as i32;
            solver.add_clause(vec![if candidate.bit(t as u64) {
                variable
            } else {
                -variable
            }]);
        }
        solver.solve()
    }

    #[test]
    fn lazy_three_leaf_finite_roots_reject_mixtures() {
        let roots: Vec<BigUint> = [0u8, 3, 5, 6].into_iter().map(BigUint::from).collect();
        for root in &roots {
            assert!(matches!(
                finite_clause_control(&roots, root),
                SolveResult::Sat
            ));
        }
        for nonroot in [1u8, 2, 4, 7] {
            assert!(matches!(
                finite_clause_control(&roots, &BigUint::from(nonroot)),
                SolveResult::Unsat
            ));
        }
        assert!(matches!(
            finite_clause_control(&[], &BigUint::default()),
            SolveResult::Unsat
        ));
    }

    #[test]
    fn lazy_first_bridge_guarded_roots_reject_bitwise_mixtures() {
        let zero = BigUint::default();
        let one = BigUint::one();
        let two = &one << 1usize;
        let three = &one | &two;
        assert!(matches!(
            bridge_clause_control(&[], &zero),
            SolveResult::Unsat
        ));
        assert!(matches!(
            bridge_clause_control(&[three.clone()], &three),
            SolveResult::Sat
        ));
        assert!(matches!(
            bridge_clause_control(&[three.clone()], &two),
            SolveResult::Unsat
        ));
        assert!(matches!(
            bridge_clause_control(&[zero.clone(), three.clone()], &zero),
            SolveResult::Sat
        ));
        assert!(matches!(
            bridge_clause_control(&[zero.clone(), three.clone()], &three),
            SolveResult::Sat
        ));
        assert!(matches!(
            bridge_clause_control(&[zero, three], &one),
            SolveResult::Unsat
        ));
    }

    #[test]
    fn leaf_rationality_guard_blocks_only_impossible_assigned_support() {
        use crate::cryptanalysis::projected_weight_sat::add_at_most;

        let side = UnionSide {
            source: Side {
                normal: 1,
                projected_x: 1,
            },
            transformed: None,
            product: None,
            squared: None,
            chosen: 1,
            branch: Some(DEGREE + 1),
        };
        let solve_candidate = |blocked: &BigUint, candidate: &BigUint, selector: bool| {
            let mut solver = Solver::new(DEGREE + 1);
            add_at_most(&mut solver, &(1..=DEGREE).collect::<Vec<_>>(), 5);
            solver.add_clause(leaf_block_guard(side, blocked, true));
            for t in 0..DEGREE {
                let var = (t + 1) as i32;
                solver.add_clause(vec![if candidate.bit(t as u64) { var } else { -var }]);
            }
            solver.add_clause(vec![if selector {
                (DEGREE + 1) as i32
            } else {
                -((DEGREE + 1) as i32)
            }]);
            solver.solve()
        };
        let five = (0..5).fold(BigUint::default(), |mut n, t| {
            n.set_bit(t, true);
            n
        });
        let mut another_five = five.clone();
        another_five.set_bit(0, false);
        another_five.set_bit(5, true);
        assert_eq!(leaf_block_guard(side, &five, true).len(), 6);
        assert_eq!(solve_candidate(&five, &five, true), SolveResult::Unsat);
        assert_eq!(solve_candidate(&five, &five, false), SolveResult::Sat);
        assert_eq!(
            solve_candidate(&five, &another_five, true),
            SolveResult::Sat
        );

        let mut four = five;
        four.set_bit(4, false);
        assert_eq!(
            leaf_block_guard(side, &four, true).len(),
            DEGREE as usize + 1
        );
        assert_eq!(solve_candidate(&four, &four, true), SolveResult::Unsat);
        assert_eq!(
            solve_candidate(&four, &another_five, true),
            SolveResult::Sat
        );
    }

    #[test]
    fn leaf_rationality_exactly_distinguishes_weight_five_lifts() {
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let mut rational = None;
        let mut nonrational = None;
        for tail in 1..DEGREE - 3 {
            let seed = (0..5).fold(BigUint::default(), |mut n, offset| {
                n.set_bit(
                    if offset == 0 {
                        0
                    } else {
                        (tail + offset - 1) as u64
                    },
                    true,
                );
                n
            });
            let x = basis.from_coordinates(&seed).unwrap();
            let lifts = points_with_x(&kc.curve, &x);
            if lifts.is_empty() {
                assert!(finite_chosen_leaf_points(&kc, &basis, &seed, false).is_empty());
                nonrational = Some(seed);
            } else if !finite_chosen_leaf_points(&kc, &basis, &seed, false).is_empty() {
                rational = Some(seed);
            }
            if rational.is_some() && nonrational.is_some() {
                break;
            }
        }
        assert!(rational.is_some() && nonrational.is_some());
    }

    fn fix_field(solver: &mut Solver, first: u32, value: &F2mElement) {
        let bits = value.to_biguint();
        for t in 0..DEGREE {
            let var = (first + t) as i32;
            solver.add_clause(vec![if bits.bit(t as u64) { var } else { -var }]);
        }
    }

    fn fixed_witness_control(lower_short_xors: bool, adjacent_mask: [bool; 5], backend: u8) {
        let started = std::time::Instant::now();
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let irr = &kc.curve.irreducible;
        let branches = [false, true, false, true, false];
        let mut seeds = Vec::new();
        let mut projected = Vec::new();
        for tail in 1..DEGREE - 3 {
            let seed = BigUint::one()
                | (BigUint::one() << tail)
                | (BigUint::one() << (tail + 1))
                | (BigUint::one() << (tail + 2))
                | (BigUint::one() << (tail + 3));
            let x = basis.from_coordinates(&seed).unwrap();
            if let Some(lift) = points_with_x(&kc.curve, &x).first() {
                let point = kc.mul(lift, &BigUint::from(4u8));
                if point != BinaryPoint::Infinity {
                    seeds.push(seed);
                    projected.push(point);
                }
            }
            if seeds.len() == 5 {
                break;
            }
        }
        let seeds: [BigUint; 5] = seeds.try_into().unwrap();
        let projected: [BinaryPoint; 5] = projected.try_into().unwrap();
        let chosen_points: [BinaryPoint; 5] = std::array::from_fn(|i| {
            if branches[i] {
                kc.add(&projected[i], &kc.frobenius(&projected[i]))
            } else {
                projected[i].clone()
            }
        });
        let mut partial = BinaryPoint::Infinity;
        let mut bridges = Vec::new();
        for (i, point) in chosen_points.iter().enumerate() {
            partial = kc.add(&partial, point);
            if (1..4).contains(&i) {
                let BinaryPoint::Affine { x, .. } = &partial else {
                    panic!("constructed partial sum is infinity")
                };
                bridges.push(x.clone());
            }
        }
        let target = partial;
        let bridges: [F2mElement; 3] = bridges.try_into().unwrap();
        if (131..=133).contains(&backend) {
            let roots = target_root_abscissae(&kc, &basis, &target, &seeds[4], branches[4]);
            assert!(roots.contains(&bridges[2].to_biguint()));
            assert!(matches!(
                bridge_clause_control(&roots, &bridges[2].to_biguint()),
                SolveResult::Sat
            ));
        }
        let fixed = |encoding: &mut ProjectedFiveUnionEncoding| {
            for (i, seed) in seeds.iter().enumerate() {
                encoding.fix_seed_and_branch(i, seed, branches[i]).unwrap();
                let side = encoding.sides[i];
                let u = basis.from_coordinates(seed).unwrap();
                let u4 = u.square(irr).square(irr);
                let u8 = u4.square(irr);
                let source_product = u4.mul(&u8, irr);
                let denominator = source_product.add(&u4);
                let BinaryPoint::Affine { x, .. } = &projected[i] else {
                    unreachable!()
                };
                let projected_product = x.mul(&denominator, irr);
                for (start, value) in [
                    (side.source.normal + DEGREE, &u),
                    (side.source.normal + 2 * DEGREE, &u4),
                    (side.source.normal + 3 * DEGREE, &u8),
                    (side.source.normal + 4 * DEGREE, &source_product),
                    (side.source.normal + 5 * DEGREE, &denominator),
                    (side.source.normal + 6 * DEGREE, x),
                    (side.source.normal + 7 * DEGREE, &projected_product),
                ] {
                    fix_field(&mut encoding.solver, start, value);
                }
                let transformed = adjacent_frobenius_sum_x(x, &kc).unwrap();
                let product = x.mul(&transformed, irr);
                let squared = x.square(irr);
                let chosen = if branches[i] { &transformed } else { x };
                if let (Some(z), Some(p), Some(s)) = (side.transformed, side.product, side.squared)
                {
                    for (start, value) in [(z, &transformed), (p, &product), (s, &squared)] {
                        fix_field(&mut encoding.solver, start, value);
                    }
                }
                fix_field(&mut encoding.solver, side.chosen, chosen);
            }
            for (start, value) in encoding.bridges.into_iter().zip(&bridges) {
                fix_field(&mut encoding.solver, start, value);
            }
        };
        let mut encoding = match backend {
            0 => encode_projected_five_union_s3_masked(&kc, &target, 5, adjacent_mask),
            1 => encode_projected_five_union_s3_masked_karatsuba(&kc, &target, 5, adjacent_mask),
            32 => encode_projected_five_union_s3_masked_karatsuba32(&kc, &target, 5, adjacent_mask),
            128 => {
                encode_projected_five_union_s3_masked_karatsuba128(&kc, &target, 5, adjacent_mask)
            }
            134 | 135 => {
                encode_projected_five_union_s3_correlated_source(&kc, &target, 5, adjacent_mask)
            }
            129 => encode_projected_five_union_s3_lazy_first_bridge(&kc, &target, 5, adjacent_mask),
            130 => encode_projected_five_union_s3_lazy_three_leaf_bridge(
                &kc,
                &target,
                5,
                adjacent_mask,
            ),
            131 => {
                encode_projected_five_union_s3_target_root_bridge(&kc, &target, 5, adjacent_mask)
            }
            132 => {
                encode_projected_five_union_s3_target_root_bridge(&kc, &target, 5, adjacent_mask)
            }
            133 => {
                encode_projected_five_union_s3_target_root_bridge(&kc, &target, 5, adjacent_mask)
            }
            _ => panic!("unknown product backend"),
        }
        .unwrap();
        if lower_short_xors {
            let conversion_started = std::time::Instant::now();
            let (rows, clauses) = encoding.solver.lower_short_xors_to_cnf(4).unwrap();
            eprintln!(
                "union_short_xor_lowering rows={rows} clauses={clauses} conversion_s={:.3}",
                conversion_started.elapsed().as_secs_f64()
            );
        }
        if backend == 135 {
            encoding.solver.set_xor_local_propagation();
        }
        eprintln!(
            "union_circuit vars={} clauses={} xors={} build_s={:.3}",
            encoding.solver.n_vars(),
            encoding.solver.n_original_clauses(),
            encoding.solver.n_xors(),
            started.elapsed().as_secs_f64()
        );
        fixed(&mut encoding);
        let batch32 = backend == 131
            || backend == 132
            || backend == 133
            || backend == 130 && std::env::var_os("ECC2K130_XOR_BATCH32").is_some();
        let control_polarity = if batch32 {
            std::env::var("ECC2K130_XOR_CONTROL").ok()
        } else {
            None
        };
        if batch32 {
            encoding.solver.set_xor_decision_batch(32);
        }
        if backend == 130 && std::env::var_os("ECC2K130_SAT_TELEMETRY").is_some() {
            encoding
                .solver
                .enable_telemetry(std::time::Duration::from_secs(1));
        }
        if control_polarity.as_deref() != Some("negative") {
            let positive = if (129..=133).contains(&backend) {
                let (result, stats) = if backend == 129 {
                    encoding.solve_verified_lazy_first_bridge(&kc, 1)
                } else if backend == 131 {
                    encoding.solve_verified_target_root_bridge(&kc, 1)
                } else if backend == 132 {
                    encoding.solve_verified_target_root_tiered(&kc, 1)
                } else if backend == 133 {
                    encoding.solve_verified_target_root_leaf_filtered(&kc, 1)
                } else {
                    encoding.solve_verified_lazy_three_leaf_bridge(&kc, 1)
                }
                .unwrap();
                assert!(stats.activations > 0);
                if (131..=133).contains(&backend) {
                    assert!(stats.target_activations > 0);
                }
                if backend == 133 {
                    assert!(stats.leaf_checks >= 4);
                    assert_eq!(stats.blocked_leaves, 0);
                }
                eprintln!("lazy_bridge_positive_stats={stats:?}");
                if batch32 {
                    eprintln!("batch32_positive_solver_stats={:?}", encoding.solver.stats);
                }
                result
            } else {
                encoding.solve_verified(1).unwrap()
            };
            if backend == 135 {
                eprintln!(
                    "event_xor_positive_solver_stats={:?}",
                    encoding.solver.stats
                );
            }
            let UnionFiveSearch::Witness(witness) = positive else {
                panic!("fixed union witness failed");
            };
            assert_eq!(witness.points, chosen_points);
            assert_eq!(witness.adjacent_branches, branches);
            assert!(!witness.signed_frobenius_row.is_empty());
        }
        if control_polarity.as_deref() == Some("positive") {
            return;
        }

        let wrong_target = kc.mul(kc.generator(), &BigUint::from(17u8));
        let mut wrong = match backend {
            0 => encode_projected_five_union_s3_masked(&kc, &wrong_target, 5, adjacent_mask),
            1 => encode_projected_five_union_s3_masked_karatsuba(
                &kc,
                &wrong_target,
                5,
                adjacent_mask,
            ),
            32 => encode_projected_five_union_s3_masked_karatsuba32(
                &kc,
                &wrong_target,
                5,
                adjacent_mask,
            ),
            128 => encode_projected_five_union_s3_masked_karatsuba128(
                &kc,
                &wrong_target,
                5,
                adjacent_mask,
            ),
            134 | 135 => encode_projected_five_union_s3_correlated_source(
                &kc,
                &wrong_target,
                5,
                adjacent_mask,
            ),
            129 => encode_projected_five_union_s3_lazy_first_bridge(
                &kc,
                &wrong_target,
                5,
                adjacent_mask,
            ),
            130 => encode_projected_five_union_s3_lazy_three_leaf_bridge(
                &kc,
                &wrong_target,
                5,
                adjacent_mask,
            ),
            131 => encode_projected_five_union_s3_target_root_bridge(
                &kc,
                &wrong_target,
                5,
                adjacent_mask,
            ),
            132 => encode_projected_five_union_s3_target_root_bridge(
                &kc,
                &wrong_target,
                5,
                adjacent_mask,
            ),
            133 => encode_projected_five_union_s3_target_root_bridge(
                &kc,
                &wrong_target,
                5,
                adjacent_mask,
            ),
            _ => panic!("unknown product backend"),
        }
        .unwrap();
        if lower_short_xors {
            wrong.solver.lower_short_xors_to_cnf(4).unwrap();
        }
        if backend == 135 {
            wrong.solver.set_xor_local_propagation();
        }
        fixed(&mut wrong);
        if batch32 {
            wrong.solver.set_xor_decision_batch(32);
        }
        if backend == 130 && std::env::var_os("ECC2K130_SAT_TELEMETRY").is_some() {
            wrong
                .solver
                .enable_telemetry(std::time::Duration::from_secs(1));
        }
        let negative = if (129..=133).contains(&backend) {
            let (result, stats) = if backend == 129 {
                wrong.solve_verified_lazy_first_bridge(&kc, 1)
            } else if backend == 131 {
                wrong.solve_verified_target_root_bridge(&kc, 1)
            } else if backend == 132 {
                wrong.solve_verified_target_root_tiered(&kc, 1)
            } else if backend == 133 {
                wrong.solve_verified_target_root_leaf_filtered(&kc, 1)
            } else {
                wrong.solve_verified_lazy_three_leaf_bridge(&kc, 1)
            }
            .unwrap();
            eprintln!(
                "lazy_bridge_negative_unsat={} stats={stats:?}",
                matches!(result, UnionFiveSearch::Unsat)
            );
            if batch32 {
                eprintln!("batch32_negative_solver_stats={:?}", wrong.solver.stats);
            }
            result
        } else {
            wrong.solve_verified(1).unwrap()
        };
        if backend == 135 {
            eprintln!("event_xor_negative_solver_stats={:?}", wrong.solver.stats);
        }
        assert!(matches!(negative, UnionFiveSearch::Unsat));
        eprintln!(
            "union_fixed_control_total_s={:.3}",
            started.elapsed().as_secs_f64()
        );
    }

    #[test]
    #[ignore = "original native-XOR fixed control exceeded the frozen 2-GiB cap"]
    fn exact_union_five_s3_fixed_witness_replays() {
        fixed_witness_control(false, [true; 5], 0);
    }

    #[test]
    #[ignore = "mixed-XOR full-union fixed control exceeded the frozen 2-GiB cap"]
    fn exact_union_five_s3_mixed_xor_fixed_witness_replays() {
        fixed_witness_control(true, [true; 5], 0);
    }

    #[test]
    fn exact_union_five_s3_two_arm_fixed_witness_replays() {
        fixed_witness_control(false, [false, true, false, true, false], 0);
    }

    #[test]
    fn exact_union_five_s3_two_arm_karatsuba_fixed_witness_replays() {
        fixed_witness_control(false, [false, true, false, true, false], 1);
    }

    #[test]
    fn exact_union_five_s3_two_arm_karatsuba32_fixed_witness_replays() {
        fixed_witness_control(false, [false, true, false, true, false], 32);
    }

    #[test]
    fn exact_union_five_s3_two_arm_karatsuba128_fixed_witness_replays() {
        fixed_witness_control(false, [false, true, false, true, false], 128);
    }

    #[test]
    fn exact_union_five_s3_two_arm_karatsuba128_mixed_xor_fixed_witness_replays() {
        fixed_witness_control(true, [false, true, false, true, false], 128);
    }

    #[test]
    fn exact_union_five_s3_correlated_source_fixed_witness_replays() {
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let rows =
            CorrelatedFrobeniusProduct::new(&conversion_rows().unwrap(), &kc.curve.irreducible)
                .unwrap();
        assert_eq!(rows.pair_count(), 8_515);
        for (seed, mutate) in [
            (0u32, false),
            (1, false),
            (3, false),
            (31, false),
            (31, true),
        ] {
            let mut solver = Solver::new(0);
            let normal = allocate_field(&mut solver);
            let output = allocate_field(&mut solver);
            rows.add(&mut solver, normal, output);
            let seed = BigUint::from(seed);
            for t in 0..DEGREE {
                let var = (normal + t) as i32;
                solver.add_clause(vec![if seed.bit(t as u64) { var } else { -var }]);
            }
            let u = basis.from_coordinates(&seed).unwrap();
            let u4 = u
                .square(&kc.curve.irreducible)
                .square(&kc.curve.irreducible);
            let u8 = u4.square(&kc.curve.irreducible);
            let mut expected = u4.mul(&u8, &kc.curve.irreducible).to_biguint();
            if mutate {
                expected.set_bit(0, !expected.bit(0));
            }
            fix_field(
                &mut solver,
                output,
                &F2mElement::from_biguint(&expected, DEGREE),
            );
            assert_eq!(
                solver.solve(),
                if mutate {
                    SolveResult::Unsat
                } else {
                    SolveResult::Sat
                },
                "correlated product seed={seed} mutate={mutate}"
            );
        }
        fixed_witness_control(true, [false, true, false, true, false], 134);
    }

    #[test]
    fn exact_union_five_s3_event_xor_fixed_witness_replays() {
        fixed_witness_control(true, [false, true, false, true, false], 135);
    }

    #[test]
    fn exact_union_five_s3_lazy_first_bridge_fixed_witness_replays() {
        fixed_witness_control(true, [false, true, false, true, false], 129);
    }

    #[test]
    fn exact_union_five_s3_lazy_three_leaf_bridge_fixed_witness_replays() {
        fixed_witness_control(true, [false, true, false, true, false], 130);
    }

    #[test]
    fn exact_union_five_s3_target_root_bridge_fixed_witness_replays() {
        fixed_witness_control(true, [false, true, false, true, false], 131);
    }

    #[test]
    fn exact_union_five_s3_target_root_tiered_fixed_witness_replays() {
        fixed_witness_control(true, [false, true, false, true, false], 132);
    }

    #[test]
    fn exact_union_five_s3_target_root_leaf_filtered_fixed_witness_replays() {
        fixed_witness_control(true, [false, true, false, true, false], 133);
    }
}
