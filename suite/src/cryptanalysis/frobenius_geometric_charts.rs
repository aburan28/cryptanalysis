//! Mixed geometric Frobenius charts for point-decomposition controls.
//!
//! A chart is not a full orbit-union decomposition oracle: callers must
//! enumerate every required relative shift and verify lifted point witnesses.
use crate::binary_ecc::{BinaryPoint, F2mElement, IrreduciblePoly};
use crate::cryptanalysis::koblitz_groebner::{
    solve_boolean_system_filtered, sym_semaev_s3, FieldStructure, SolveOptions, SolveStats,
    SymElement,
};
use crate::cryptanalysis::koblitz_index_calculus::{points_with_x, KoblitzCurve};
use crate::cryptanalysis::pq_groebner_f2::{F2BoolMono, F2BoolPoly};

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

/// Descend the mixed S3 system using full-width field coefficients.
/// The Boolean monomials are still limited to 64 variables by the solver.
/// The inputs are field elements in the basis and modulus specified by `irr`.
pub fn mixed_s3_wide(
    v: &[F2mElement],
    w: &[F2mElement],
    target_x: &F2mElement,
    b: &F2mElement,
    irr: &IrreduciblePoly,
) -> Result<Vec<F2BoolPoly>, String> {
    let n_vars = v
        .len()
        .checked_add(w.len())
        .ok_or("variable count overflow")?;
    if n_vars > 64 || irr.degree == 0 {
        return Err("wide descent requires a nonzero field and at most 64 variables".into());
    }
    let mut terms = vec![Vec::new(); irr.degree as usize];
    let mut add_coefficient = |coefficient: &F2mElement, monomial: u64| {
        for (limb, &word) in coefficient.raw_bits().iter().enumerate() {
            let mut bits = word;
            while bits != 0 {
                let bit = bits.trailing_zeros() as usize;
                let coordinate = 64 * limb + bit;
                if coordinate < terms.len() {
                    terms[coordinate].push(F2BoolMono::from_mask(monomial));
                }
                bits &= bits - 1;
            }
        }
    };
    add_coefficient(b, 0);
    let target_square = target_x.square(irr);
    for (i, basis) in v.iter().chain(w).enumerate() {
        let coefficient = basis.square(irr).mul(&target_square, irr);
        add_coefficient(&coefficient, 1u64 << i);
    }
    for (i, a) in v.iter().enumerate() {
        for (j, c) in w.iter().enumerate() {
            let product = a.mul(c, irr);
            let coefficient = product.mul(target_x, irr).add(&product.square(irr));
            add_coefficient(&coefficient, (1u64 << i) | (1u64 << (v.len() + j)));
        }
    }
    Ok(terms
        .into_iter()
        .map(|row| F2BoolPoly::from_monos(row, n_vars))
        .collect())
}

/// Replay a Boolean chart assignment against the public point coordinates.
/// No input scalar or secret logarithm is used; S3 roots that do not lift to
/// two subgroup points whose sum is the target are rejected.
pub fn verify_chart_assignment(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    v: &[F2mElement],
    w: &[F2mElement],
    assignment: u64,
) -> Result<Option<(BinaryPoint, BinaryPoint)>, String> {
    let n_vars = v
        .len()
        .checked_add(w.len())
        .ok_or("variable count overflow")?;
    if n_vars > 64 || (n_vars < 64 && assignment >> n_vars != 0) {
        return Err("assignment exceeds the chart variables".into());
    }
    if *target == BinaryPoint::Infinity
        || !curve.curve.is_on_curve(target)
        || curve.mul(target, &curve.subgroup_order) != BinaryPoint::Infinity
    {
        return Err("target must be a nonidentity subgroup point".into());
    }
    let mut x1 = F2mElement::zero(curve.n);
    let mut x2 = F2mElement::zero(curve.n);
    for (i, value) in v.iter().chain(w).enumerate() {
        if assignment & (1u64 << i) != 0 {
            if i < v.len() {
                x1 = x1.add(value);
            } else {
                x2 = x2.add(value);
            }
        }
    }
    for left in points_with_x(&curve.curve, &x1) {
        if curve.mul(&left, &curve.subgroup_order) != BinaryPoint::Infinity {
            continue;
        }
        for right in points_with_x(&curve.curve, &x2) {
            if curve.mul(&right, &curve.subgroup_order) == BinaryPoint::Infinity
                && curve.add(&left, &right) == *target
            {
                return Ok(Some((left, right)));
            }
        }
    }
    Ok(None)
}

/// A single chart query with its charged construction, solve and replay work.
pub struct ChartAttempt {
    /// The checked decomposition, when found.
    pub witness: Option<(BinaryPoint, BinaryPoint)>,
    /// True only when the search found no witness and was not cut short.
    pub exhaustive_negative: bool,
    /// Boolean roots sent through point lifting and group replay.
    pub roots_checked: usize,
    /// Coefficient construction time; excludes input/base construction.
    pub construction_ns: u128,
    /// Solver time including root verification.
    pub solve_ns: u128,
    /// Point lifting and verification time, included in `solve_ns`.
    pub verification_ns: u128,
    /// Solver reductions, splits, and maximum actual Macaulay degree.
    pub solver: SolveStats,
}

/// Search one chart using only target coordinates, with explicit solver limits.
/// A limit hit is never reported as a proof that no decomposition exists.
pub fn evaluate_chart(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    v: &[F2mElement],
    w: &[F2mElement],
    options: &SolveOptions,
) -> Result<ChartAttempt, String> {
    use std::time::Instant;
    if options.max_solutions == 0 || options.node_budget == 0 {
        return Err("chart solver limits must be positive".into());
    }
    let target_x = match target {
        BinaryPoint::Affine { x, .. }
            if curve.curve.is_on_curve(target)
                && curve.mul(target, &curve.subgroup_order) == BinaryPoint::Infinity =>
        {
            x
        }
        _ => return Err("target must be a nonidentity subgroup point".into()),
    };
    let started = Instant::now();
    let equations = mixed_s3_wide(v, w, target_x, &curve.curve.b, &curve.curve.irreducible)?;
    let construction_ns = started.elapsed().as_nanos();
    let started = Instant::now();
    let mut witness = None;
    let mut verification_ns = 0;
    let mut verification_error = None;
    let mut roots_checked = 0usize;
    let (roots, solver) =
        solve_boolean_system_filtered(&equations, v.len() + w.len(), options, |assignment| {
            let verify_started = Instant::now();
            roots_checked += 1;
            match verify_chart_assignment(curve, target, v, w, assignment) {
                Ok(found) => witness = found,
                Err(error) => verification_error = Some(error),
            }
            verification_ns += verify_started.elapsed().as_nanos();
            witness.is_some() || verification_error.is_some()
        });
    let solve_ns = started.elapsed().as_nanos();
    if let Some(error) = verification_error {
        return Err(error);
    }
    // The solver can collapse free variables absent from its reduced system
    // to one representative. A rejected polynomial root does not rule out
    // another assignment in that free-variable family lifting to a witness.
    // With no polynomial roots, on the other hand, there is no such family.
    let exhaustive_negative = witness.is_none() && !solver.exhausted && roots.is_empty();
    Ok(ChartAttempt {
        witness,
        exhaustive_negative,
        roots_checked,
        construction_ns,
        solve_ns,
        verification_ns,
        solver,
    })
}

/// Accounting and outcome for the labelled Frobenius-union chart search.
pub struct UnionAttempt {
    pub witness: Option<(BinaryPoint, BinaryPoint)>,
    pub charts_total: usize,
    pub charts_attempted: usize,
    pub exhaustive_negative: bool,
    pub inconclusive_charts: usize,
    pub roots_checked: usize,
    pub max_degree_built: u32,
    pub reductions: usize,
    pub splits: usize,
    /// Includes all chart setup, solving, and verification.
    pub total_ns: u128,
    pub construction_ns: u128,
    pub solve_ns: u128,
    pub verification_ns: u128,
}

/// Search labelled ordered pairs of Frobenius charts. `chart_limit` limits
/// work only when explicitly set; a truncated scan is never exhaustive.
pub fn evaluate_union(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    ell: u32,
    options: &SolveOptions,
    chart_limit: Option<usize>,
) -> Result<UnionAttempt, String> {
    use std::time::Instant;
    let started = Instant::now();
    let n = curve.n as usize;
    let total = n.checked_mul(n).ok_or("chart count overflow")?;
    let mut result = UnionAttempt {
        witness: None,
        charts_total: total,
        charts_attempted: 0,
        exhaustive_negative: false,
        inconclusive_charts: 0,
        roots_checked: 0,
        max_degree_built: 0,
        reductions: 0,
        splits: 0,
        total_ns: 0,
        construction_ns: 0,
        solve_ns: 0,
        verification_ns: 0,
    };
    let irr = &curve.curve.irreducible;
    let (seed, _) = geometric_chart(irr, ell, 0)?;
    'charts: for i in 0..curve.n {
        let v: Vec<_> = seed.iter().map(|x| x.square_k_times(i, irr)).collect();
        for j in 0..curve.n {
            if chart_limit.is_some_and(|limit| result.charts_attempted >= limit) {
                break 'charts;
            }
            let w: Vec<_> = seed.iter().map(|x| x.square_k_times(j, irr)).collect();
            let attempt = evaluate_chart(curve, target, &v, &w, options)?;
            result.charts_attempted += 1;
            result.inconclusive_charts +=
                usize::from(attempt.witness.is_none() && !attempt.exhaustive_negative);
            result.roots_checked += attempt.roots_checked;
            result.max_degree_built = result.max_degree_built.max(attempt.solver.max_degree_built);
            result.reductions += attempt.solver.reductions;
            result.splits += attempt.solver.splits;
            result.construction_ns += attempt.construction_ns;
            result.solve_ns += attempt.solve_ns;
            result.verification_ns += attempt.verification_ns;
            if attempt.witness.is_some() {
                result.witness = attempt.witness;
                break 'charts;
            }
        }
    }
    result.exhaustive_negative = result.witness.is_none()
        && result.charts_attempted == total
        && result.inconclusive_charts == 0;
    result.total_ns = started.elapsed().as_nanos();
    Ok(result)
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

    fn assert_wide_equations_match_direct(
        irr: &IrreduciblePoly,
        v: &[F2mElement],
        w: &[F2mElement],
        target: &F2mElement,
        assignments: &[u64],
    ) {
        let n = irr.degree;
        let eqs = mixed_s3_wide(v, w, target, &F2mElement::one(n), irr).unwrap();
        let mask = if v.len() == 64 {
            u64::MAX
        } else {
            (1u64 << v.len()) - 1
        };
        for &assignment in assignments {
            let x = value(v, assignment & mask, n);
            let y = value(w, assignment >> v.len(), n);
            let xy = x.mul(&y, irr);
            let direct = x
                .add(&y)
                .square(irr)
                .mul(&target.square(irr), irr)
                .add(&xy.mul(target, irr))
                .add(&xy.square(irr))
                .add(&F2mElement::one(n));
            for (i, eq) in eqs.iter().enumerate() {
                let actual = eq
                    .terms
                    .iter()
                    .filter(|m| m.mask & assignment == m.mask)
                    .count()
                    % 2;
                let expected = (direct.raw_bits()[i / 64] >> (i % 64)) & 1;
                assert_eq!(
                    actual as u64, expected,
                    "assignment={assignment} coordinate={i}"
                );
            }
        }
    }

    #[test]
    fn wide_descent_matches_existing_backend_on_toy_fields() {
        for n in [7, 9, 13] {
            let kc = KoblitzCurve::new(0, n).unwrap();
            let irr = &kc.curve.irreducible;
            let st = FieldStructure::new(n, irr);
            for shift in [0, 1, 2] {
                let (v, w) = geometric_chart(irr, 3, shift).unwrap();
                for bits in [1, 3, 11, 21] {
                    let target = element(bits, n);
                    let old = mixed_s3(&v, &w, &target, &F2mElement::one(n), &st).unwrap();
                    let wide = mixed_s3_wide(&v, &w, &target, &F2mElement::one(n), irr).unwrap();
                    assert_eq!(
                        serde_json::to_value(old).unwrap(),
                        serde_json::to_value(wide).unwrap()
                    );
                    assert_wide_equations_match_direct(
                        irr,
                        &v,
                        &w,
                        &target,
                        &(0..64).collect::<Vec<_>>(),
                    );
                }
            }
        }
    }

    #[test]
    fn wide_descent_checks_public_ecc2k130_coordinates() {
        use crate::cryptanalysis::ecc2k130_index_calculus as profile;
        let kc = profile::curve().unwrap();
        let target = profile::target(&kc).unwrap();
        let target_x = match &target {
            BinaryPoint::Affine { x, .. } => x,
            _ => unreachable!(),
        };
        let irr = &kc.curve.irreducible;
        for shift in [0, 1, 2, 65, 130] {
            let (v, w) = geometric_chart(irr, 16, shift).unwrap();
            assert_wide_equations_match_direct(
                irr,
                &v,
                &w,
                target_x,
                &[
                    0,
                    1,
                    2,
                    1 << 15,
                    1 << 16,
                    1 << 31,
                    0xa5a5_5a5a,
                    u32::MAX as u64,
                ],
            );
        }
        let generator = kc.generator();
        let doubled = kc.add(generator, generator);
        let x = match generator {
            BinaryPoint::Affine { x, .. } => x.clone(),
            _ => unreachable!(),
        };
        let witness = verify_chart_assignment(&kc, &doubled, &[x.clone()], &[x], 3)
            .unwrap()
            .unwrap();
        assert_eq!(kc.add(&witness.0, &witness.1), doubled);
        assert!(verify_chart_assignment(&kc, &BinaryPoint::Infinity, &[], &[], 0).is_err());
    }

    #[test]
    fn relative_frobenius_frames_preserve_point_sums() {
        let curve = KoblitzCurve::new(0, 7).unwrap();
        let p = curve.generator().clone();
        let q = curve.add(&p, &p);
        let iterate = |mut point: BinaryPoint, count: u32| {
            for _ in 0..count {
                point = curve.frobenius(&point);
            }
            point
        };
        for i in 0..curve.n {
            for j in 0..curve.n {
                let target = curve.add(&iterate(p.clone(), i), &iterate(q.clone(), j));
                let normalized = iterate(target, (curve.n - i) % curve.n);
                let reference = curve.add(&p, &iterate(q.clone(), (j + curve.n - i) % curve.n));
                assert_eq!(normalized, reference, "i={i} j={j}");
            }
        }
    }

    #[test]
    fn heldout_union_scan_matches_independent_group_enumeration() {
        use crate::cryptanalysis::koblitz_groebner::{SolveOptions, SolverEngine, SplitRule};
        use num_bigint::BigUint;
        let options = SolveOptions {
            engine: SolverEngine::MatrixF4 { max_degree: 3 },
            max_solutions: usize::MAX,
            node_budget: 50_000,
            split_rule: SplitRule::LowestFree,
        };
        for n in [7u32, 9] {
            let kc = KoblitzCurve::new(0, n).unwrap();
            let irr = &kc.curve.irreducible;
            let (seed, _) = geometric_chart(irr, 4, 0).unwrap();
            let mut base = Vec::new();
            for shift in 0..n {
                let basis: Vec<_> = seed.iter().map(|x| x.square_k_times(shift, irr)).collect();
                for mask in 0..16 {
                    let x = value(&basis, mask, n);
                    for p in points_with_x(&kc.curve, &x) {
                        if kc.mul(&p, &kc.subgroup_order) == BinaryPoint::Infinity
                            && !base.contains(&p)
                        {
                            base.push(p);
                        }
                    }
                }
            }
            let indices: Vec<u64> = if n == 7 {
                (1..kc.subgroup_order.to_u64().unwrap()).collect()
            } else {
                vec![3, 5, 7, 11, 13, 17, 19, 23]
            };
            for scalar in indices {
                let target = kc.mul(kc.generator(), &BigUint::from(scalar));
                assert_ne!(target, BinaryPoint::Infinity);
                let expected = base
                    .iter()
                    .any(|p| base.iter().any(|q| kc.add(p, q) == target));
                let report = evaluate_union(&kc, &target, 4, &options, None).unwrap();
                if let Some((p, q)) = &report.witness {
                    assert_eq!(kc.add(p, q), target);
                }
                assert_eq!(
                    report.witness.is_some(),
                    expected,
                    "n={n} target={target:?}"
                );
                if report.exhaustive_negative {
                    assert!(
                        !expected,
                        "an exhaustive negative cannot hide a group witness"
                    );
                }
                if !expected && report.roots_checked > 0 {
                    assert!(
                        !report.exhaustive_negative,
                        "rejected roots are inconclusive"
                    );
                }
                assert!(
                    report.verification_ns <= report.solve_ns && report.solve_ns <= report.total_ns
                );
                println!("n={n} target={target:?} base={} found={} charts={}/{} incomplete={} roots={} degree={} reductions={} splits={} construction_ns={} solve_ns={} verify_ns={} total_ns={}",
                    base.len(), report.witness.is_some(), report.charts_attempted, report.charts_total,
                    report.inconclusive_charts, report.roots_checked, report.max_degree_built,
                    report.reductions, report.splits, report.construction_ns, report.solve_ns,
                    report.verification_ns, report.total_ns);
            }
            let target = kc.generator();
            let truncated = evaluate_union(&kc, target, 4, &options, Some(0)).unwrap();
            assert_eq!(truncated.charts_attempted, 0);
            assert!(!truncated.exhaustive_negative);
        }
    }

    #[test]
    fn public_ecc2k130_chart_degree_and_cost_control() {
        use crate::cryptanalysis::ecc2k130_index_calculus as profile;
        use crate::cryptanalysis::koblitz_groebner::{SolveOptions, SolverEngine, SplitRule};
        let kc = profile::curve().unwrap();
        let target = profile::target(&kc).unwrap();
        let options = SolveOptions {
            engine: SolverEngine::MatrixF4 { max_degree: 3 },
            max_solutions: usize::MAX,
            node_budget: 50_000,
            split_rule: SplitRule::LowestFree,
        };
        for shift in [0, 1, 2, 65, 130] {
            let (v, w) = geometric_chart(&kc.curve.irreducible, 4, shift).unwrap();
            let result = evaluate_chart(&kc, &target, &v, &w, &options).unwrap();
            if let Some((p, q)) = &result.witness {
                assert_eq!(kc.add(p, q), target);
            }
            assert!(result.verification_ns <= result.solve_ns);
            println!("n=131 shift={shift} found={} negative={} roots={} degree={} reductions={} splits={} construction_ns={} solve_ns={} verify_ns={}",
                result.witness.is_some(), result.exhaustive_negative, result.roots_checked,
                result.solver.max_degree_built, result.solver.reductions, result.solver.splits,
                result.construction_ns, result.solve_ns, result.verification_ns);
        }
    }

    #[test]
    #[ignore = "full 131^2-chart public challenge control"]
    fn public_ecc2k130_full_union_control() {
        use crate::cryptanalysis::ecc2k130_index_calculus as profile;
        use crate::cryptanalysis::koblitz_groebner::{SolveOptions, SolverEngine, SplitRule};
        let kc = profile::curve().unwrap();
        let target = profile::target(&kc).unwrap();
        let options = SolveOptions {
            engine: SolverEngine::MatrixF4 { max_degree: 3 },
            max_solutions: usize::MAX,
            node_budget: 50_000,
            split_rule: SplitRule::LowestFree,
        };
        let result = evaluate_union(&kc, &target, 4, &options, None).unwrap();
        if let Some((p, q)) = &result.witness {
            assert_eq!(kc.add(p, q), target);
        }
        println!("n=131 full_union found={} exhaustive_negative={} charts={}/{} incomplete={} roots={} degree={} reductions={} splits={} construction_ns={} solve_ns={} verify_ns={} total_ns={}",
            result.witness.is_some(), result.exhaustive_negative, result.charts_attempted,
            result.charts_total, result.inconclusive_charts, result.roots_checked,
            result.max_degree_built, result.reductions, result.splits, result.construction_ns,
            result.solve_ns, result.verification_ns, result.total_ns);
        assert!(
            result.witness.is_some() || result.exhaustive_negative,
            "full scan is inconclusive: {} of {} charts, {} incomplete",
            result.charts_attempted,
            result.charts_total,
            result.inconclusive_charts
        );
    }

    #[test]
    #[ignore = "matched-size n=131 exploratory degree-two comparison"]
    fn ecc2k130_matched_degree_two_control() {
        use crate::cryptanalysis::ecc2k130_index_calculus as profile;
        use crate::cryptanalysis::koblitz_groebner::solving_degree;
        use num_bigint::BigUint;
        use sha3::{
            digest::{ExtendableOutput, Update, XofReader},
            Shake256,
        };
        use std::time::Instant;
        let kc = profile::curve().unwrap();
        let irr = &kc.curve.irreducible;
        let make_random = |label: &str| {
            let mut hash = Shake256::default();
            hash.update(label.as_bytes());
            let mut reader = hash.finalize_xof();
            (0..16)
                .map(|_| {
                    let mut bytes = [0u8; 17];
                    reader.read(&mut bytes);
                    bytes[16] &= 7;
                    F2mElement::from_biguint(&BigUint::from_bytes_le(&bytes), 131)
                })
                .collect::<Vec<_>>()
        };
        let random_v = make_random("crax/frob-chart/dreg-control/v1/left");
        let random_w = make_random("crax/frob-chart/dreg-control/v1/right");
        assert_eq!(field_span_dimension(&random_v, 131), 16);
        assert_eq!(field_span_dimension(&random_w, 131), 16);
        let (geo_v, geo_w) = geometric_chart(irr, 16, 1).unwrap();
        let targets = [
            ("challenge", profile::target(&kc).unwrap()),
            ("synthetic_3", kc.mul(kc.generator(), &BigUint::from(3u8))),
            ("synthetic_11", kc.mul(kc.generator(), &BigUint::from(11u8))),
        ];
        for (target_name, target) in &targets {
            let x = match target {
                BinaryPoint::Affine { x, .. } => x,
                _ => panic!("invalid target"),
            };
            for (arm, v, w) in [
                ("geometric_same", &geo_v, &geo_v),
                ("geometric_shift_one", &geo_v, &geo_w),
                ("unrelated", &random_v, &random_w),
            ] {
                let started = Instant::now();
                let dims = chart_dimensions(v, w, irr);
                let eqs = mixed_s3_wide(v, w, x, &kc.curve.b, irr).unwrap();
                let (degree, profiles) = solving_degree(&eqs, 32, 2);
                let p = profiles
                    .first()
                    .expect("degree-two matrix exceeded a limit");
                println!("target={target_name} arm={arm} sum_dim={} product_dim={} resolved={degree:?} rows={} cols={} rank={} refuted={} pinned={} occurring={} total_ns={}",
                    dims.0, dims.1, p.rows, p.cols, p.rank, p.refuted, p.vars_determined,
                    p.vars_occurring, started.elapsed().as_nanos());
            }
        }
    }

    #[test]
    #[ignore = "all 131^2 charts for two 131-bit bases"]
    fn ecc2k130_all_shift_degree_two_control() {
        use crate::cryptanalysis::ecc2k130_index_calculus as profile;
        use crate::cryptanalysis::koblitz_groebner::solving_degree;
        use num_bigint::BigUint;
        use sha3::{
            digest::{ExtendableOutput, Update, XofReader},
            Shake256,
        };
        use std::time::Instant;

        let curve = profile::curve().unwrap();
        let target = profile::target(&curve).unwrap();
        let irr = &curve.curve.irreducible;
        let (geometric, _) = geometric_chart(irr, 16, 0).unwrap();
        let mut hash = Shake256::default();
        hash.update(b"crax/frob-chart/dreg-control/v1/left");
        let mut reader = hash.finalize_xof();
        let random: Vec<_> = (0..16)
            .map(|_| {
                let mut bytes = [0u8; 17];
                reader.read(&mut bytes);
                bytes[16] &= 7;
                F2mElement::from_biguint(&BigUint::from_bytes_le(&bytes), 131)
            })
            .collect();
        assert_eq!(field_span_dimension(&random, 131), 16);

        // A pair in pi^i(V) x pi^j(V) sums to R iff its preimage in
        // V x pi^(j-i)(V) sums to pi^(-i)(R). Charge every ordered pair.
        let mut target_frames = Vec::with_capacity(131);
        let mut point = target.clone();
        for _ in 0..131 {
            match &point {
                BinaryPoint::Affine { x, .. } => target_frames.push(x.clone()),
                _ => panic!("nonidentity subgroup point became identity"),
            }
            point = curve.frobenius(&point);
        }
        assert_eq!(point, target);
        for (label, seed) in [("geometric", geometric), ("unrelated", random)] {
            let started = Instant::now();
            let shifts: Vec<Vec<_>> = (0..131)
                .map(|delta| seed.iter().map(|x| x.square_k_times(delta, irr)).collect())
                .collect();
            let mut total_refuted = 0usize;
            let mut total_pinned = 0usize;
            let mut total_unresolved = 0usize;
            let mut total_capped = 0usize;
            let mut construction_ns = 0u128;
            let mut profile_ns = 0u128;
            for (delta, shifted) in shifts.iter().enumerate() {
                let dims = chart_dimensions(&seed, shifted, irr);
                let mut refuted = 0usize;
                let mut pinned = 0usize;
                let mut unresolved = 0usize;
                let mut capped = 0usize;
                for i in 0..131 {
                    let x = &target_frames[(131 - i) % 131];
                    let t = Instant::now();
                    let eqs = mixed_s3_wide(&seed, shifted, x, &curve.curve.b, irr).unwrap();
                    construction_ns += t.elapsed().as_nanos();
                    let t = Instant::now();
                    let (_, profiles) = solving_degree(&eqs, 32, 2);
                    profile_ns += t.elapsed().as_nanos();
                    match profiles.first() {
                        None => capped += 1,
                        Some(p) if p.refuted => refuted += 1,
                        Some(p) if p.resolves() => pinned += 1,
                        Some(_) => unresolved += 1,
                    }
                }
                total_refuted += refuted;
                total_pinned += pinned;
                total_unresolved += unresolved;
                total_capped += capped;
                println!("arm={label} delta={delta} sum_dim={} product_dim={} refuted={refuted} pinned={pinned} unresolved={unresolved} capped={capped}", dims.0, dims.1);
            }
            assert_eq!(
                total_refuted + total_pinned + total_unresolved + total_capped,
                131 * 131
            );
            println!("arm={label} charts={} refuted={total_refuted} pinned={total_pinned} unresolved={total_unresolved} capped={total_capped} construction_ns={construction_ns} profile_ns={profile_ns} total_ns={}", 131 * 131, started.elapsed().as_nanos());
        }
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
