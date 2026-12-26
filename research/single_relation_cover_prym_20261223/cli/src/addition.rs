//! Exact rank audit for the elliptic addition-coordinate kernel.
//! This diagnostic enumerates every input pair and runs cubic elimination.

use std::collections::HashSet;

use crate::Rng;
use crate::ec::{self, Curve, Work, add, inv, mul, pow, sub};

#[derive(Default)]
struct RankWork {
    pivot_checks: u64,
    row_eliminations: u64,
    cloned_cells: u64,
    arithmetic: Work,
}

fn rank(matrix: &[Vec<u64>], modulus: u64, work: &mut RankWork) -> usize {
    let width = matrix.first().map_or(0, Vec::len);
    let mut rows = matrix.to_vec();
    work.cloned_cells += (rows.len() * width) as u64;
    let mut next = 0;
    for column in 0..width {
        let mut pivot = None;
        for row in next..rows.len() {
            work.pivot_checks += 1;
            if rows[row][column] != 0 {
                pivot = Some(row);
                break;
            }
        }
        let Some(pivot) = pivot else { continue };
        rows.swap(next, pivot);
        let inverse = inv(rows[next][column], modulus, &mut work.arithmetic);
        for cell in column..width {
            rows[next][cell] = mul(rows[next][cell], inverse, modulus, &mut work.arithmetic);
        }
        for row in next + 1..rows.len() {
            let coefficient = rows[row][column];
            if coefficient == 0 {
                continue;
            }
            work.row_eliminations += 1;
            for cell in column..width {
                rows[row][cell] = sub(
                    rows[row][cell],
                    mul(coefficient, rows[next][cell], modulus, &mut work.arithmetic),
                    modulus,
                    &mut work.arithmetic,
                );
            }
        }
        next += 1;
        if next == rows.len() {
            break;
        }
    }
    next
}

pub(crate) fn audited_rank(matrix: &[Vec<u64>], modulus: u64) -> (usize, u64, u64, u64, Work) {
    let mut work = RankWork::default();
    let value = rank(matrix, modulus, &mut work);
    (
        value,
        work.pivot_checks,
        work.row_eliminations,
        work.cloned_cells,
        work.arithmetic,
    )
}

fn quadratic_character(value: u64, modulus: u64, work: &mut Work) -> u64 {
    if value == 0 {
        0
    } else {
        pow(value, (modulus - 1) / 2, modulus, work)
    }
}

pub fn run(
    field_p: u64,
    length: usize,
    x_bound: u64,
    seed: u64,
    power_degree: Option<u64>,
    quadratic_shifts: usize,
) -> bool {
    if ec::fixture(field_p).is_none() || !(2..=32).contains(&length) {
        eprintln!("addition-rank-audit needs a supported field and length 2..32");
        return false;
    }
    let mut setup_work = Work::default();
    let curve = Curve::certified_fixture(field_p, &mut setup_work);
    if x_bound == 0 || x_bound > curve.p || 2 * length as u64 > (curve.q - 1) / 2 || seed == 0 {
        eprintln!("invalid x bound, list length, or seed for this fixture");
        return false;
    }
    if let Some(degree) = power_degree {
        if degree < 2 || (curve.p - 1) % degree != 0 {
            eprintln!("power degree must divide p-1 and be at least 2");
            return false;
        }
    }
    if quadratic_shifts > 8 || quadratic_shifts as u64 >= curve.p {
        eprintln!("quadratic shifts must be at most 8 and smaller than p");
        return false;
    }
    let mut rng = Rng::new(seed);
    let mut seen = HashSet::new();
    let mut scalars = Vec::with_capacity(2 * length);
    let mut duplicate_draws = 0_u64;
    while scalars.len() < 2 * length {
        let scalar = rng.below((curve.q - 1) / 2) + 1;
        if seen.insert(scalar) {
            scalars.push(scalar);
        } else {
            duplicate_draws += 1;
        }
    }
    let points: Vec<_> = scalars
        .into_iter()
        .map(|scalar| curve.scalar(scalar, curve.g, &mut setup_work).unwrap())
        .collect();
    let (left, right) = points.split_at(length);
    let mut pair_work = Work::default();
    let mut numerator = vec![vec![0; length]; length];
    let mut denominator = vec![vec![0; length]; length];
    let mut sum_x = vec![vec![0; length]; length];
    let mut indicator = vec![vec![0; length]; length];
    let mut power_indicator = power_degree.map(|_| vec![vec![0; length]; length]);
    let mut quadratic_indicator = (quadratic_shifts > 0).then(|| vec![vec![0; length]; length]);
    let mut character_matrices = vec![vec![vec![0; length]; length]; quadratic_shifts];
    let mut power_work = Work::default();
    let mut quadratic_work = Work::default();
    let mut filter_hits = 0_u64;
    let mut power_hits = 0_u64;
    let mut quadratic_hits = 0_u64;
    let mut quadratic_interval_overlap = 0_u64;
    let mut verified_character_equalities = 0_u64;
    let mut verified_factorizations = 0_u64;
    for (i, point) in left.iter().enumerate() {
        for (j, other) in right.iter().enumerate() {
            assert_ne!(point.x, other.x);
            let z = curve
                .plus(Some(*point), Some(*other), &mut pair_work)
                .expect("sum is nonidentity");
            let delta = sub(point.x, other.x, curve.p, &mut pair_work);
            let d = mul(delta, delta, curve.p, &mut pair_work);
            let n = mul(z.x, d, curve.p, &mut pair_work);
            let x2_u = mul(
                mul(point.x, point.x, curve.p, &mut pair_work),
                other.x,
                curve.p,
                &mut pair_work,
            );
            let u2_a = add(
                mul(other.x, other.x, curve.p, &mut pair_work),
                curve.a,
                curve.p,
                &mut pair_work,
            );
            let x_u2a = mul(point.x, u2_a, curve.p, &mut pair_work);
            let au_2b = add(
                mul(curve.a, other.x, curve.p, &mut pair_work),
                mul(2, curve.b, curve.p, &mut pair_work),
                curve.p,
                &mut pair_work,
            );
            let two_yv = mul(
                2,
                mul(point.y, other.y, curve.p, &mut pair_work),
                curve.p,
                &mut pair_work,
            );
            let factored = sub(
                add(
                    add(x2_u, x_u2a, curve.p, &mut pair_work),
                    au_2b,
                    curve.p,
                    &mut pair_work,
                ),
                two_yv,
                curve.p,
                &mut pair_work,
            );
            assert_eq!(n, factored);
            verified_factorizations += 1;
            numerator[i][j] = n;
            denominator[i][j] = d;
            sum_x[i][j] = z.x;
            indicator[i][j] = u64::from(z.x < x_bound);
            filter_hits += indicator[i][j];
            if let (Some(degree), Some(matrix)) = (power_degree, power_indicator.as_mut()) {
                let selected =
                    z.x == 0 || pow(z.x, (curve.p - 1) / degree, curve.p, &mut power_work) == 1;
                matrix[i][j] = u64::from(selected);
                power_hits += matrix[i][j];
            }
            if let Some(matrix) = quadratic_indicator.as_mut() {
                let mut selected = true;
                for shift in 0..quadratic_shifts {
                    let shift_value = shift as u64;
                    let shifted_z = sub(z.x, shift_value, curve.p, &mut quadratic_work);
                    let shifted_n = sub(
                        n,
                        mul(shift_value, d, curve.p, &mut quadratic_work),
                        curve.p,
                        &mut quadratic_work,
                    );
                    let character_z = quadratic_character(shifted_z, curve.p, &mut quadratic_work);
                    let character_n = quadratic_character(shifted_n, curve.p, &mut quadratic_work);
                    assert_eq!(character_z, character_n);
                    verified_character_equalities += 1;
                    character_matrices[shift][i][j] = character_z;
                    selected &= character_z == 1;
                }
                matrix[i][j] = u64::from(selected);
                quadratic_hits += matrix[i][j];
                quadratic_interval_overlap += matrix[i][j] * indicator[i][j];
            }
        }
    }
    let mut rank_work = RankWork::default();
    let numerator_rank = rank(&numerator, curve.p, &mut rank_work);
    let denominator_rank = rank(&denominator, curve.p, &mut rank_work);
    let coordinate_rank = rank(&sum_x, curve.p, &mut rank_work);
    let indicator_rank = rank(&indicator, curve.p, &mut rank_work);
    let power_indicator_rank = power_indicator
        .as_ref()
        .map(|matrix| rank(matrix, curve.p, &mut rank_work));
    let quadratic_indicator_rank = quadratic_indicator
        .as_ref()
        .map(|matrix| rank(matrix, curve.p, &mut rank_work));
    let character_ranks: Vec<usize> = character_matrices
        .iter()
        .map(|matrix| rank(matrix, curve.p, &mut rank_work))
        .collect();
    assert!(numerator_rank <= 4 && denominator_rank <= 3);
    let mut total = setup_work;
    total += pair_work;
    total += power_work;
    total += quadratic_work;
    total += rank_work.arithmetic;
    println!(
        "addition_rank_audit p={} q={} length={length} x_bound={x_bound} seed={seed} rng_draws={} rng_rejections={} duplicate_draws={duplicate_draws} scalar_set_cells={} pairs={} filter_hits={filter_hits} filter_fraction={:.9} power_degree={power_degree:?} power_coordinate_count={:?} power_membership_exponent={:?} power_tests={} power_hits={power_hits} power_fraction={:.9} quadratic_shifts={quadratic_shifts} quadratic_tests={} quadratic_hits={quadratic_hits} quadratic_fraction={:.9} quadratic_interval_overlap={quadratic_interval_overlap} verified_character_equalities={verified_character_equalities} numerator_rank={numerator_rank} denominator_rank={denominator_rank} coordinate_rank={coordinate_rank} indicator_rank={indicator_rank} power_indicator_rank={power_indicator_rank:?} quadratic_indicator_rank={quadratic_indicator_rank:?} character_ranks={character_ranks:?} verified_factorizations={verified_factorizations} matrix_cells={} rank_cloned_cells={} pivot_checks={} row_eliminations={} setup_work={setup_work} pair_work={pair_work} power_work={power_work} quadratic_work={quadratic_work} rank_work={} total_work={total} identity=x_sum_times_x_difference_squared_has_rank_at_most_four scope=seeded_distinct_point_quadratic_pair_census_and_cubic_rank_diagnostic_not_locator",
        curve.p,
        curve.q,
        rng.draws,
        rng.rejections,
        seen.len(),
        length * length,
        filter_hits as f64 / (length * length) as f64,
        power_degree.map(|degree| (curve.p - 1) / degree + 1),
        power_degree.map(|degree| (curve.p - 1) / degree),
        if power_degree.is_some() {
            length * length
        } else {
            0
        },
        power_hits as f64 / (length * length) as f64,
        quadratic_shifts * length * length,
        quadratic_hits as f64 / (length * length) as f64,
        (4 + usize::from(power_degree.is_some())
            + usize::from(quadratic_shifts > 0)
            + quadratic_shifts)
            * length
            * length,
        rank_work.cloned_cells,
        rank_work.pivot_checks,
        rank_work.row_eliminations,
        rank_work.arithmetic
    );
    true
}
