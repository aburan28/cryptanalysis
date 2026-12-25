//! Rank audit for coefficients of row-product polynomials on the elliptic curve.

use std::collections::HashSet;

use crate::ec::{Curve, Work, add, inv, mul, pow, sub};
use crate::{Rng, Tagged, random_tagged};

const MIN_RIGHT_SIZE: usize = 16;
const ORDERS: [usize; 5] = [1, 2, 4, 8, 16];

fn determinant_4(mut matrix: [[u64; 4]; 4], p: u64, work: &mut Work) -> u64 {
    let mut determinant = 1;
    for column in 0..4 {
        let Some(pivot) = (column..4).find(|&row| matrix[row][column] != 0) else {
            return 0;
        };
        if pivot != column {
            matrix.swap(pivot, column);
            determinant = sub(0, determinant, p, work);
        }
        let lead = matrix[column][column];
        determinant = mul(determinant, lead, p, work);
        let inverse = inv(lead, p, work);
        for row in column + 1..4 {
            let factor = mul(matrix[row][column], inverse, p, work);
            for cell in column..4 {
                matrix[row][cell] = sub(
                    matrix[row][cell],
                    mul(factor, matrix[column][cell], p, work),
                    p,
                    work,
                );
            }
        }
    }
    determinant
}

fn linear_family_certificate(poly: &[u64], curve: &Curve, work: &mut Work) -> (u64, u64, u64) {
    let (c0, c1, p) = (poly[0], poly[1], curve.p);
    assert_ne!(c1, 0);
    let ac1 = mul(curve.a, c1, p, work);
    let matrix = [
        [c0, c1, 0, 0],
        [ac1, sub(0, mul(2, c0, p, work), p, work), c1, 0],
        [0, 0, 0, sub(0, mul(2, c1, p, work), p, work)],
        [mul(mul(2, curve.b, p, work), c1, p, work), ac1, c0, 0],
    ];
    let determinant = determinant_4(matrix, p, work);
    let root = mul(sub(0, c0, p, work), inv(c1, p, work), p, work);
    let source_rhs = add(
        add(pow(root, 3, p, work), mul(curve.a, root, p, work), p, work),
        curve.b,
        p,
        work,
    );
    let formula = mul(4, mul(pow(c1, 4, p, work), source_rhs, p, work), p, work);
    assert_eq!(determinant, formula);
    assert_ne!(determinant, 0);
    assert!(curve.q > 5);
    (root, source_rhs, determinant)
}

fn nonidentity_tagged(
    curve: &Curve,
    challenge: crate::ec::Point,
    rng: &mut Rng,
    work: &mut Work,
    identity_resamples: &mut u64,
) -> Tagged {
    loop {
        let tagged = random_tagged(curve, challenge, rng, work);
        if tagged.point.is_some() {
            return tagged;
        }
        *identity_resamples += 1;
    }
}

fn distinct_tagged(
    curve: &Curve,
    challenge: crate::ec::Point,
    rng: &mut Rng,
    work: &mut Work,
    seen: &mut HashSet<crate::ec::Point>,
    identity_resamples: &mut u64,
    duplicate_resamples: &mut u64,
    hash_probes: &mut u64,
) -> Tagged {
    loop {
        let tagged = nonidentity_tagged(curve, challenge, rng, work, identity_resamples);
        *hash_probes += 1;
        if seen.insert(tagged.point) {
            return tagged;
        }
        *duplicate_resamples += 1;
    }
}

fn weighted_value(
    left: crate::ec::Point,
    right: crate::ec::Point,
    poly: &[u64],
    twist: u64,
    p: u64,
    work: &mut Work,
) -> (u64, u64, u64) {
    let (Some(a), Some(b)) = (left, right) else {
        return (0, 0, 0);
    };
    let dx = sub(b.x, a.x, p, work);
    let dy = sub(b.y, a.y, p, work);
    let d = mul(dx, dx, p, work);
    let n = sub(
        mul(dy, dy, p, work),
        mul(add(a.x, b.x, p, work), d, p, work),
        p,
        work,
    );
    let h = crate::weighted_rank::homogeneous(poly, n, d, p, work);
    (mul(twist, h, p, work), n, d)
}

fn root_product(roots: &[u64], p: u64, work: &mut Work, updates: &mut u64) -> Vec<u64> {
    let mut coefficients = vec![1_u64];
    for &root in roots {
        let mut next = vec![0_u64; coefficients.len() + 1];
        for (index, &coefficient) in coefficients.iter().enumerate() {
            next[index] = sub(next[index], mul(root, coefficient, p, work), p, work);
            next[index + 1] = add(next[index + 1], coefficient, p, work);
            *updates += 2;
        }
        coefficients = next;
    }
    coefficients
}

pub fn run(p: u64, length: usize, seed: u64, filter_index: usize) -> bool {
    if p != 10009 || !(16..=64).contains(&length) || seed == 0 || !(1..=11).contains(&filter_index)
    {
        eprintln!(
            "row coefficient rank needs p=10009, length 16..64, seed nonzero, filter-index 1..11"
        );
        return false;
    }
    let Some((base, setup_work)) = crate::isogeny::fast_polynomial_filters(p) else {
        return false;
    };
    let Some(extra) = crate::shift_algebra::extra_fixture_filters(p) else {
        return false;
    };
    let registry_entries = extra.len();
    let registry_coefficients_loaded: usize = extra.iter().map(|(_, poly, _)| poly.len()).sum();
    let mut filters: Vec<(Vec<u64>, u64)> = base.into_iter().skip(1).collect();
    filters.extend(extra.into_iter().map(|(_, poly, twist)| (poly, twist)));
    let (poly, twist) = &filters[filter_index - 1];
    let degree = poly.len() - 1;
    let right_size = MIN_RIGHT_SIZE.max(4 * degree);
    if length < 4 * degree {
        eprintln!("row coefficient rank needs length at least 4 times the selected filter degree");
        return false;
    }
    assert_ne!(*twist, 0);
    let mut fixture_work = Work::default();
    let curve = Curve::certified_fast_fixture(p, &mut fixture_work);
    let mut certificate_work = Work::default();
    let linear_certificate =
        (degree == 1).then(|| linear_family_certificate(poly, &curve, &mut certificate_work));
    assert!(p as usize > right_size);
    let mut challenge_work = Work::default();
    let challenge = curve.scalar(77, curve.g, &mut challenge_work);
    let mut rng = Rng::new(seed);
    let mut list_work = Work::default();
    let mut identity_resamples = 0_u64;
    let mut duplicate_resamples = 0_u64;
    let mut distinctness_hash_probes = 0_u64;
    let mut left_seen = HashSet::new();
    let left: Vec<_> = (0..length)
        .map(|_| {
            distinct_tagged(
                &curve,
                challenge,
                &mut rng,
                &mut list_work,
                &mut left_seen,
                &mut identity_resamples,
                &mut duplicate_resamples,
                &mut distinctness_hash_probes,
            )
        })
        .collect();
    let right_sets: Vec<Vec<_>> = (0..length)
        .map(|_| {
            let mut right_seen = HashSet::new();
            (0..right_size)
                .map(|_| {
                    distinct_tagged(
                        &curve,
                        challenge,
                        &mut rng,
                        &mut list_work,
                        &mut right_seen,
                        &mut identity_resamples,
                        &mut duplicate_resamples,
                        &mut distinctness_hash_probes,
                    )
                })
                .collect()
        })
        .collect();
    let mut matrices = vec![vec![vec![0_u64; length]; length]; ORDERS.len()];
    let mut base_matrix = vec![vec![0_u64; right_size]; length];
    let mut pair_work = Work::default();
    let mut product_work = Work::default();
    let mut verification_work = Work::default();
    let (mut exceptional_pairs, mut product_updates, mut verified_pairs) = (0_u64, 0_u64, 0_u64);
    for (variant, right) in right_sets.iter().enumerate() {
        for (row, left_point) in left.iter().enumerate() {
            let mut roots = Vec::with_capacity(right_size);
            for (column, right_point) in right.iter().enumerate() {
                let (value, numerator, denominator) = weighted_value(
                    left_point.point,
                    right_point.point,
                    poly,
                    *twist,
                    p,
                    &mut pair_work,
                );
                roots.push(value);
                if variant == 0 {
                    base_matrix[row][column] = value;
                }
                if left_point.point.is_none() || right_point.point.is_none() || denominator == 0 {
                    exceptional_pairs += 1;
                } else if variant == 0 {
                    let sum = curve
                        .plus(left_point.point, right_point.point, &mut verification_work)
                        .unwrap();
                    assert_eq!(
                        mul(sum.x, denominator, p, &mut verification_work),
                        numerator
                    );
                    verified_pairs += 1;
                }
            }
            let coefficients = root_product(&roots, p, &mut product_work, &mut product_updates);
            assert_eq!(coefficients.len(), right_size + 1);
            for (index, &order) in ORDERS.iter().enumerate() {
                matrices[index][row][variant] = coefficients[right_size - order];
            }
        }
    }
    let mut ranks = Vec::new();
    let mut bounds = Vec::new();
    let (mut pivot_checks, mut row_eliminations, mut cloned_cells) = (0_u64, 0_u64, 0_u64);
    let mut rank_work = Work::default();
    let (base_rank, base_pivots, base_eliminations, base_cells, base_work) =
        crate::addition::audited_rank(&base_matrix, p);
    assert!(base_rank <= 4 * degree);
    pivot_checks += base_pivots;
    row_eliminations += base_eliminations;
    cloned_cells += base_cells;
    rank_work += base_work;
    for (index, matrix) in matrices.iter().enumerate() {
        let (rank, pivots, eliminations, cells, work) = crate::addition::audited_rank(matrix, p);
        let bound = (4 * degree * ORDERS[index]).min(length);
        assert!(rank <= bound);
        ranks.push(rank);
        bounds.push(bound);
        pivot_checks += pivots;
        row_eliminations += eliminations;
        cloned_cells += cells;
        rank_work += work;
    }
    let mut total = setup_work;
    total += fixture_work;
    total += certificate_work;
    total += challenge_work;
    total += list_work;
    total += pair_work;
    total += product_work;
    total += verification_work;
    total += rank_work;
    let full_base_span_certified = base_rank == 4 * degree || linear_certificate.is_some();
    let certified_full_family_span_dimensions: Vec<_> = if full_base_span_certified {
        ORDERS.iter().map(|&order| 4 * degree * order).collect()
    } else {
        Vec::new()
    };
    println!(
        "isogeny_row_coefficient_rank p={p} q={} length={length} seed={seed} filter_index={filter_index} filter_degree={degree} right_size={right_size} orders={ORDERS:?} base_family_rank={base_rank} base_family_rank_upper={} full_base_span_certified={full_base_span_certified} coefficient_ranks={ranks:?} riemann_roch_rank_uppers={bounds:?} certified_full_family_span_dimensions={certified_full_family_span_dimensions:?} linear_certificate={linear_certificate:?} pair_values_materialized={} explicit_row_coefficients={} exceptional_pair_values={exceptional_pairs} verified_regular_pairs={verified_pairs} product_coefficient_updates={product_updates} stored_matrix_cells={} cloned_rank_cells={cloned_cells} pivot_checks={pivot_checks} row_eliminations={row_eliminations} identity_resamples={identity_resamples} duplicate_resamples={duplicate_resamples} distinctness_hash_probes={distinctness_hash_probes} rng_draws={} rng_rejections={} extra_filter_source=precomputed_fixture_registry registry_entries={registry_entries} registry_coefficients_loaded={registry_coefficients_loaded} setup_work={setup_work} fixture_work={fixture_work} certificate_work={certificate_work} challenge_work={challenge_work} list_work={list_work} pair_work={pair_work} product_work={product_work} verification_work={verification_work} rank_work={rank_work} total_work={total} scope=charged_symbolic_coefficient_rank_diagnostic_not_compressed_reporter",
        curve.q,
        4 * degree,
        length * length * right_size,
        length * length * (right_size + 1),
        matrices.len() * length * length,
        rng.draws,
        rng.rejections,
    );
    true
}
