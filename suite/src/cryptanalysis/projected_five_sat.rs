//! Full-width five-summand candidate circuit over an implicit projected
//! normal-weight base. Four chained S3 equations replace a direct S6
//! resultant circuit. Every SAT model remains provisional until the exact
//! five-point verifier checks it; no useful free-query yield is assumed.

use num_bigint::BigUint;

use crate::binary_ecc::{BinaryPoint, F2mElement, IrreduciblePoly};
use crate::cryptanalysis::binary_semaev_s6::{verify_projected_five_sum, ProjectedFiveWitness};
use crate::cryptanalysis::ecc2k130_index_calculus::{
    normal_frobenius_cycle, CheckpointBasis, DEGREE,
};
use crate::cryptanalysis::koblitz_index_calculus::{points_with_x, KoblitzCurve};
use crate::cryptanalysis::projected_s3_sat::{
    add_side_with_product, allocate_field, conversion_rows, model_field, Side,
};
use crate::cryptanalysis::projected_weight_sat::{
    add_linear_map, add_product, add_product_karatsuba128, frobenius_rows, ProductAdder,
};
use crate::cryptanalysis::projected_window_sat::{add_cyclic_window, contains_normal_window};
use crate::cryptanalysis::sat::{SolveResult, Solver};

/// A bounded query separates proof of nonexistence from budget exhaustion.
pub enum FiveSearch {
    Witness(Box<ProjectedFiveWitness>),
    Unsat,
    Exhausted,
}

pub struct ProjectedFiveSatEncoding {
    pub solver: Solver,
    sides: [Side; 5],
    bridges: [u32; 3],
    target: BinaryPoint,
    max_weight: usize,
    cyclic_window: Option<usize>,
    chart_selectors: Option<[u32; 5]>,
}

/// Append S3(x,y,z)=0 as `((x+y)z+xy)^2+xyz+1=0` over the exact
/// binary field. Squaring the combined term saves one field register and
/// 131 parity rows compared with squaring three terms separately.
pub(crate) fn add_variable_s3(
    solver: &mut Solver,
    x: u32,
    y: u32,
    z: u32,
    irr: &IrreduciblePoly,
    square: &[Vec<usize>],
) {
    add_variable_s3_with_product(solver, x, y, z, irr, square, add_product);
}

pub(crate) fn add_variable_s3_with_product(
    solver: &mut Solver,
    x: u32,
    y: u32,
    z: u32,
    irr: &IrreduciblePoly,
    square: &[Vec<usize>],
    product_adder: ProductAdder,
) {
    let pair_product = allocate_field(solver);
    let sum = allocate_field(solver);
    let sum_product = allocate_field(solver);
    let squared_input = allocate_field(solver);
    let first_product = allocate_field(solver);
    let second_product = allocate_field(solver);
    product_adder(solver, x, y, Some(pair_product), false, irr);
    for t in 0..DEGREE {
        solver.add_xor(&[sum + t, x + t, y + t], false);
    }
    product_adder(solver, sum, z, Some(sum_product), false, irr);
    for t in 0..DEGREE {
        solver.add_xor(
            &[squared_input + t, sum_product + t, pair_product + t],
            false,
        );
    }
    add_linear_map(solver, squared_input, first_product, square);
    product_adder(solver, pair_product, z, Some(second_product), false, irr);
    for t in 0..DEGREE {
        solver.add_xor(&[first_product + t, second_product + t], t == 0);
    }
}

/// Specialize S3(x,y,z) when z is a known abscissa. In characteristic two,
/// `((x+y)z+xy)^2+xyz+1=0`; only `xy` needs a nonlinear multiplier.
pub(crate) fn add_fixed_target_s3(
    solver: &mut Solver,
    x: u32,
    y: u32,
    z: &F2mElement,
    irr: &IrreduciblePoly,
) {
    add_fixed_target_s3_with_product(solver, x, y, z, irr, add_product);
}

pub(crate) fn add_fixed_target_s3_with_product(
    solver: &mut Solver,
    x: u32,
    y: u32,
    z: &F2mElement,
    irr: &IrreduciblePoly,
    product_adder: ProductAdder,
) {
    let pair_product = allocate_field(solver);
    product_adder(solver, x, y, Some(pair_product), false, irr);
    let mut rows = vec![Vec::new(); DEGREE as usize];
    for i in 0..DEGREE {
        let basis = F2mElement::from_bit_positions(&[i], DEGREE);
        let z_basis = basis.mul(z, irr);
        let leaf_image = z_basis.square(irr).to_biguint();
        let pair_image = basis.square(irr).add(&z_basis).to_biguint();
        for (t, row) in rows.iter_mut().enumerate() {
            if leaf_image.bit(t as u64) {
                row.extend([x + i, y + i]);
            }
            if pair_image.bit(t as u64) {
                row.push(pair_product + i);
            }
        }
    }
    for (t, row) in rows.iter().enumerate() {
        solver.add_xor(row, t == 0);
    }
}

/// Build five implicit projected normal-weight domains and four chained S3
/// equations for a coordinate-input prime-subgroup target on ECC2K-130 K0.
/// The circuit is sound only after independent group replay of a SAT model.
pub fn encode_projected_five_s3(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
) -> Result<ProjectedFiveSatEncoding, String> {
    encode_projected_five_s3_with_source(curve, target, max_weight, None, add_product)
}

/// Exact static five-S3 circuit over the Frobenius-cyclic window source.
/// A satisfying assignment still requires independent group/S6 replay.
pub fn encode_projected_five_s3_cyclic_window(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    window: usize,
) -> Result<ProjectedFiveSatEncoding, String> {
    if window == 0 || window * 2 >= DEGREE as usize {
        return Err("cyclic source window must be shorter than half the field degree".into());
    }
    encode_projected_five_s3_with_source(
        curve,
        target,
        window,
        Some(window),
        add_product_karatsuba128,
    )
}

fn encode_projected_five_s3_with_source(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    max_weight: usize,
    cyclic_window: Option<usize>,
    product_adder: ProductAdder,
) -> Result<ProjectedFiveSatEncoding, String> {
    if curve.n != DEGREE
        || curve.a != 0
        || curve.cofactor != BigUint::from(4u8)
        || curve.curve.b != F2mElement::one(DEGREE)
        || max_weight > DEGREE as usize
    {
        return Err("five-sum SAT requires ECC2K-130 K0".into());
    }
    let BinaryPoint::Affine { x: target_x, .. } = target else {
        return Err("five-sum target must be nonzero".into());
    };
    if !curve.curve.is_on_curve(target)
        || curve.mul(target, &curve.subgroup_order) != BinaryPoint::Infinity
    {
        return Err("five-sum target must be in the prime subgroup".into());
    }
    let irr = &curve.curve.irreducible;
    let conversion = conversion_rows()?;
    let f4 = frobenius_rows(irr, 2);
    let f8 = frobenius_rows(irr, 3);
    let f16 = frobenius_rows(irr, 4);
    let square = frobenius_rows(irr, 1);
    let mut solver = Solver::new(0);
    let sides = std::array::from_fn(|_| {
        add_side_with_product(
            &mut solver,
            irr,
            &conversion,
            &f4,
            &f8,
            &f16,
            if cyclic_window.is_some() {
                DEGREE as usize
            } else {
                max_weight
            },
            product_adder,
        )
    });
    let chart_selectors = if let Some(window) = cyclic_window {
        let cycle = normal_frobenius_cycle()?;
        let mut selectors = [0u32; 5];
        for (i, side) in sides.iter().enumerate() {
            selectors[i] = add_cyclic_window(&mut solver, side.normal, &cycle, window)?;
        }
        Some(selectors)
    } else {
        None
    };
    let bridges: [u32; 3] = std::array::from_fn(|_| allocate_field(&mut solver));
    for (x, y, z) in [
        (sides[0].projected_x, sides[1].projected_x, bridges[0]),
        (bridges[0], sides[2].projected_x, bridges[1]),
        (bridges[1], sides[3].projected_x, bridges[2]),
    ] {
        add_variable_s3_with_product(&mut solver, x, y, z, irr, &square, product_adder);
    }
    add_fixed_target_s3_with_product(
        &mut solver,
        bridges[2],
        sides[4].projected_x,
        target_x,
        irr,
        product_adder,
    );
    let mut priorities: Vec<u32> = chart_selectors
        .iter()
        .flat_map(|starts| {
            starts
                .iter()
                .flat_map(|start| (0..DEGREE).map(move |t| *start + t))
        })
        .collect();
    priorities.extend(
        sides
            .iter()
            .flat_map(|side| (0..DEGREE).map(move |t| side.normal + t)),
    );
    solver.set_branch_priority(&priorities);
    Ok(ProjectedFiveSatEncoding {
        solver,
        sides,
        bridges,
        target: target.clone(),
        max_weight,
        cyclic_window,
        chart_selectors,
    })
}

impl ProjectedFiveSatEncoding {
    /// Normal seed wires and optional one-hot chart selector starts.
    pub fn input_wires(&self) -> ([u32; 5], Option<[u32; 5]>) {
        (self.sides.map(|side| side.normal), self.chart_selectors)
    }

    /// Decode the five normal-coordinate seed abscissae from a SAT model.
    pub fn seed_coordinates(&self) -> [BigUint; 5] {
        let model = self.solver.model();
        self.sides.map(|side| model_field(&model, side.normal))
    }

    /// Fix one seed for a deterministic encoding control.
    pub fn fix_seed(&mut self, side: usize, coordinates: &BigUint) -> Result<(), String> {
        if side >= 5 || coordinates.bits() > u64::from(DEGREE) {
            return Err("invalid five-sum seed".into());
        }
        if let Some(window) = self.cyclic_window {
            let cycle = normal_frobenius_cycle()?;
            if !contains_normal_window(coordinates, &cycle, window) {
                return Err("seed is outside the cyclic-window source".into());
            }
        }
        for t in 0..DEGREE {
            let var = (self.sides[side].normal + t) as i32;
            self.solver
                .add_clause(vec![if coordinates.bit(t as u64) { var } else { -var }]);
        }
        Ok(())
    }

    /// Fix one S3 bridge abscissa in a deterministic constructed control.
    pub fn fix_bridge_abscissa(&mut self, bridge: usize, x: &F2mElement) -> Result<(), String> {
        let first = *self.bridges.get(bridge).ok_or("invalid S3 bridge index")?;
        let bits = x.to_biguint();
        for t in 0..DEGREE {
            let var = (first + t) as i32;
            self.solver
                .add_clause(vec![if bits.bit(t as u64) { var } else { -var }]);
        }
        Ok(())
    }

    /// Fix a known normal-basis seed and all field wires implied by its
    /// cofactor projection. This leaves four seed domains free for a hybrid
    /// five-sum query. It does not fix a sign for the projected point.
    pub fn fix_projected_seed(
        &mut self,
        curve: &KoblitzCurve,
        side: usize,
        coordinates: &BigUint,
    ) -> Result<BinaryPoint, String> {
        if side >= 5
            || coordinates.bits() > u64::from(DEGREE)
            || coordinates.count_ones() > self.max_weight as u64
            || curve.n != DEGREE
            || curve.a != 0
            || curve.cofactor != BigUint::from(4u8)
        {
            return Err("invalid projected seed or ECC2K-130 curve".into());
        }
        let basis = CheckpointBasis::new()?;
        let irr = &curve.curve.irreducible;
        let u = basis.from_coordinates(coordinates)?;
        let lift = points_with_x(&curve.curve, &u)
            .into_iter()
            .next()
            .ok_or("seed has no rational curve lift")?;
        let projected = curve.mul(&lift, &BigUint::from(4u8));
        let BinaryPoint::Affine { x, .. } = &projected else {
            return Err("seed projects to the identity".into());
        };
        let u4 = u.square(irr).square(irr);
        let u8 = u4.square(irr);
        let product = u4.mul(&u8, irr);
        let denominator = product.add(&u4);
        let projected_product = x.mul(&denominator, irr);
        self.fix_seed(side, coordinates)?;
        let first = self.sides[side].normal;
        for (start, value) in [
            (first + DEGREE, &u),
            (first + 2 * DEGREE, &u4),
            (first + 3 * DEGREE, &u8),
            (first + 4 * DEGREE, &product),
            (first + 5 * DEGREE, &denominator),
            (first + 6 * DEGREE, x),
            (first + 7 * DEGREE, &projected_product),
        ] {
            let bits = value.to_biguint();
            for t in 0..DEGREE {
                let var = (start + t) as i32;
                self.solver
                    .add_clause(vec![if bits.bit(t as u64) { var } else { -var }]);
            }
        }
        Ok(projected)
    }

    /// Query the circuit and replay each candidate by the independent S6 and
    /// group verifier. The caller may set `solver.conflict_budget` before use.
    pub fn solve_verified(&mut self, max_models: usize) -> Result<FiveSearch, String> {
        for _ in 0..max_models {
            match self.solver.solve() {
                SolveResult::Unsat => return Ok(FiveSearch::Unsat),
                SolveResult::Unknown => return Ok(FiveSearch::Exhausted),
                SolveResult::Sat => {
                    let seeds = self.seed_coordinates();
                    if let Some(window) = self.cyclic_window {
                        let cycle = normal_frobenius_cycle()?;
                        if seeds
                            .iter()
                            .any(|seed| !contains_normal_window(seed, &cycle, window))
                        {
                            return Err("SAT model violated the cyclic-window source".into());
                        }
                    }
                    if let Some(witness) =
                        verify_projected_five_sum(&self.target, &seeds, self.max_weight as u32)?
                    {
                        return Ok(FiveSearch::Witness(Box::new(witness)));
                    }
                    let model = self.solver.model();
                    let mut block = Vec::with_capacity(5 * DEGREE as usize);
                    for side in self.sides {
                        for t in 0..DEGREE {
                            let var = side.normal + t;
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
        Ok(FiveSearch::Exhausted)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_index_calculus::{curve, target, CheckpointBasis};
    use crate::cryptanalysis::koblitz_index_calculus::points_with_x;
    use num_traits::One;

    fn fix_field(solver: &mut Solver, first: u32, value: &F2mElement) {
        let bits = value.to_biguint();
        for t in 0..DEGREE {
            let var = (first + t) as i32;
            solver.add_clause(vec![if bits.bit(t as u64) { var } else { -var }]);
        }
    }

    fn constructed_inputs() -> ([BigUint; 5], [BinaryPoint; 5], [F2mElement; 3], BinaryPoint) {
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let mut seeds = Vec::new();
        let mut points = Vec::new();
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
                    points.push(point);
                }
            }
            if seeds.len() == 5 {
                break;
            }
        }
        let points: [BinaryPoint; 5] = points.try_into().unwrap();
        let mut partial = BinaryPoint::Infinity;
        let mut bridges = Vec::new();
        for (i, point) in points.iter().enumerate() {
            partial = kc.add(&partial, point);
            if (1..4).contains(&i) {
                let BinaryPoint::Affine { x, .. } = &partial else {
                    panic!("constructed partial sum is infinity")
                };
                bridges.push(x.clone());
            }
        }
        (
            seeds.try_into().unwrap(),
            points,
            bridges.try_into().unwrap(),
            partial,
        )
    }

    fn fix_constructed_inputs(
        encoding: &mut ProjectedFiveSatEncoding,
        seeds: &[BigUint; 5],
        points: &[BinaryPoint; 5],
        bridges: &[F2mElement; 3],
        first_side: usize,
    ) {
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let irr = &kc.curve.irreducible;
        for (i, seed) in seeds.iter().enumerate().skip(first_side) {
            encoding.fix_seed(i, seed).unwrap();
            let first = encoding.sides[i].normal;
            let seed_x = basis.from_coordinates(seed).unwrap();
            let u4 = seed_x.square(irr).square(irr);
            let u8 = u4.square(irr);
            let product = u4.mul(&u8, irr);
            let denominator = product.add(&u4);
            let BinaryPoint::Affine { x, .. } = &points[i] else {
                unreachable!()
            };
            let projected_product = x.mul(&denominator, irr);
            for (start, value) in [
                (first + DEGREE, &seed_x),
                (first + 2 * DEGREE, &u4),
                (first + 3 * DEGREE, &u8),
                (first + 4 * DEGREE, &product),
                (first + 5 * DEGREE, &denominator),
                (first + 6 * DEGREE, x),
                (first + 7 * DEGREE, &projected_product),
            ] {
                fix_field(&mut encoding.solver, start, value);
            }
        }
        for (first, value) in encoding.bridges.into_iter().zip(bridges) {
            fix_field(&mut encoding.solver, first, value);
        }
    }

    #[test]
    fn exact_five_s3_fixed_witness_replays() {
        let kc = curve().unwrap();
        let (seeds, points, bridges, target) = constructed_inputs();
        let mut encoding = encode_projected_five_s3(&kc, &target, 5).unwrap();
        fix_constructed_inputs(&mut encoding, &seeds, &points, &bridges, 0);
        let FiveSearch::Witness(witness) = encoding.solve_verified(1).unwrap() else {
            panic!("fixed five-point witness did not solve and replay");
        };
        assert!(!witness.signed_frobenius_row.is_empty());

        let wrong_target = kc.mul(kc.generator(), &BigUint::from(17u8));
        let mut wrong = encode_projected_five_s3(&kc, &wrong_target, 5).unwrap();
        fix_constructed_inputs(&mut wrong, &seeds, &points, &bridges, 0);
        assert!(matches!(
            wrong.solve_verified(1).unwrap(),
            FiveSearch::Unsat
        ));
    }

    #[test]
    fn hybrid_fixed_seed_arithmetic_replays() {
        let kc = curve().unwrap();
        let (seeds, points, bridges, target) = constructed_inputs();
        let mut encoding = encode_projected_five_s3(&kc, &target, 5).unwrap();
        let fixed = encoding.fix_projected_seed(&kc, 0, &seeds[0]).unwrap();
        assert_eq!(fixed, points[0]);
        fix_constructed_inputs(&mut encoding, &seeds, &points, &bridges, 1);
        assert!(matches!(
            encoding.solve_verified(1).unwrap(),
            FiveSearch::Witness(_)
        ));

        let wrong_target = kc.mul(kc.generator(), &BigUint::from(17u8));
        let mut wrong = encode_projected_five_s3(&kc, &wrong_target, 5).unwrap();
        wrong.fix_projected_seed(&kc, 0, &seeds[0]).unwrap();
        fix_constructed_inputs(&mut wrong, &seeds, &points, &bridges, 1);
        assert!(matches!(
            wrong.solve_verified(1).unwrap(),
            FiveSearch::Unsat
        ));
    }

    #[test]
    #[ignore = "bounded separately: hybrid public-target five-sum SAT query"]
    fn hybrid_weight_two_public_target_query() {
        let kc = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let (tail, seed) = (1..DEGREE)
            .find_map(|tail| {
                let seed = BigUint::one() | (BigUint::one() << tail);
                let x = basis.from_coordinates(&seed).unwrap();
                let lift = points_with_x(&kc.curve, &x).into_iter().next()?;
                (kc.mul(&lift, &BigUint::from(4u8)) != BinaryPoint::Infinity)
                    .then_some((tail, seed))
            })
            .expect("weight-two projected seed");
        eprintln!("hybrid_fixed_tail={tail} seed={seed:x}");
        let public_target = target(&kc).unwrap();
        let mut encoding = encode_projected_five_s3(&kc, &public_target, 5).unwrap();
        encoding.fix_projected_seed(&kc, 0, &seed).unwrap();
        encoding.solver.conflict_budget = 100;
        match encoding.solve_verified(1).unwrap() {
            FiveSearch::Witness(witness) => {
                let sum = witness
                    .points
                    .iter()
                    .fold(BinaryPoint::Infinity, |acc, point| kc.add(&acc, point));
                assert_eq!(sum, public_target);
            }
            FiveSearch::Unsat => eprintln!("UNSAT: fixed first projected weight-two seed"),
            FiveSearch::Exhausted => eprintln!("censored: hybrid SAT budget exhausted"),
        }
    }

    #[test]
    fn exact_five_s3_short_xor_lowering_replays() {
        let kc = curve().unwrap();
        let (seeds, points, bridges, target) = constructed_inputs();
        let mut encoding = encode_projected_five_s3(&kc, &target, 5).unwrap();
        let (rows, clauses) = encoding.solver.lower_short_xors_to_cnf(4).unwrap();
        assert!(rows > 2_000 && clauses > rows);
        fix_constructed_inputs(&mut encoding, &seeds, &points, &bridges, 0);
        assert!(matches!(
            encoding.solve_verified(1).unwrap(),
            FiveSearch::Witness(_)
        ));

        let wrong_target = kc.mul(kc.generator(), &BigUint::from(17u8));
        let mut wrong = encode_projected_five_s3(&kc, &wrong_target, 5).unwrap();
        wrong.solver.lower_short_xors_to_cnf(4).unwrap();
        fix_constructed_inputs(&mut wrong, &seeds, &points, &bridges, 0);
        assert!(matches!(
            wrong.solve_verified(1).unwrap(),
            FiveSearch::Unsat
        ));
    }

    #[test]
    #[ignore = "bounded separately: short-XOR-lowered public-target SAT query"]
    fn exact_five_s3_short_xor_public_target_query() {
        let started = std::time::Instant::now();
        let kc = curve().unwrap();
        let public_target = target(&kc).unwrap();
        let mut encoding = encode_projected_five_s3(&kc, &public_target, 5).unwrap();
        let (rows, clauses) = encoding.solver.lower_short_xors_to_cnf(4).unwrap();
        eprintln!(
            "short_xor_setup rows_lowered={rows} clauses_added={clauses} vars={} clauses={} xors={} setup_s={:.3}",
            encoding.solver.n_vars(),
            encoding.solver.n_original_clauses(),
            encoding.solver.n_xors(),
            started.elapsed().as_secs_f64()
        );
        encoding.solver.conflict_budget = 100;
        match encoding.solve_verified(1).unwrap() {
            FiveSearch::Witness(witness) => {
                let sum = witness
                    .points
                    .iter()
                    .fold(BinaryPoint::Infinity, |acc, point| kc.add(&acc, point));
                assert_eq!(sum, public_target);
            }
            FiveSearch::Unsat => eprintln!("UNSAT: short-XOR-lowered five-S3 circuit"),
            FiveSearch::Exhausted => eprintln!("censored: short-XOR SAT budget exhausted"),
        }
    }

    #[test]
    fn exact_five_s3_circuit_constructs_for_public_target() {
        let kc = curve().unwrap();
        let public_target = target(&kc).unwrap();
        let encoding = encode_projected_five_s3(&kc, &public_target, 5).unwrap();
        eprintln!(
            "five_s3_size vars={} clauses={} xors={}",
            encoding.solver.n_vars(),
            encoding.solver.n_original_clauses(),
            encoding.solver.n_xors()
        );
        assert!(encoding.solver.n_vars() > 300_000);
        assert!(encoding.solver.n_original_clauses() > 1_000_000);
        assert!(encoding.solver.n_xors() > 2_000);
    }

    #[test]
    #[ignore = "bounded separately: ordinary-target five-sum SAT query"]
    fn exact_five_s3_public_target_query() {
        let kc = curve().unwrap();
        let public_target = target(&kc).unwrap();
        let mut encoding = encode_projected_five_s3(&kc, &public_target, 5).unwrap();
        encoding.solver.conflict_budget = 100;
        match encoding.solve_verified(1).unwrap() {
            FiveSearch::Witness(witness) => {
                let sum = witness
                    .points
                    .iter()
                    .fold(BinaryPoint::Infinity, |acc, point| kc.add(&acc, point));
                assert_eq!(sum, public_target);
            }
            FiveSearch::Unsat => eprintln!("UNSAT: exact chained S3 five-sum circuit"),
            FiveSearch::Exhausted => eprintln!("censored: SAT budget exhausted"),
        }
    }
}
