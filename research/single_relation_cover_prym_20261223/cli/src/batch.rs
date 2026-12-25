//! Six-point offline-PDP baselines. The scan mode uses O(f²) setup and
//! O(f⁴) work per target; prefix precomputation uses O(f⁴) setup and
//! O(f²) work per target. Neither reaches the O(f²) total batch budget.

use std::collections::HashMap;

use crate::ec::{Affine, Curve, Point, Work, add, inv, mul, sub};
use crate::sparse::{self, SparseWork};
use crate::{Rng, random_tagged};

#[derive(Clone, Copy)]
struct PairEntry {
    point: Point,
    columns: [(usize, u64); 2],
}

fn make_grid(
    curve: &Curve,
    signed: &[(Point, Point)],
    start: usize,
    end: usize,
    work: &mut Work,
) -> Vec<PairEntry> {
    let mut grid = Vec::new();
    for i in start..end {
        for j in i + 1..end {
            for sign_i in 0..2 {
                for sign_j in 0..2 {
                    let left = if sign_i == 0 {
                        signed[i].0
                    } else {
                        signed[i].1
                    };
                    let right = if sign_j == 0 {
                        signed[j].0
                    } else {
                        signed[j].1
                    };
                    grid.push(PairEntry {
                        point: curve.plus(left, right, work),
                        columns: [
                            (i, if sign_i == 0 { 1 } else { curve.q - 1 }),
                            (j, if sign_j == 0 { 1 } else { curve.q - 1 }),
                        ],
                    });
                }
            }
        }
    }
    grid
}

fn audit_coverage(
    curve: &Curve,
    a: &[PairEntry],
    b: &[PairEntry],
    c: &[PairEntry],
    x_start: u64,
) -> Work {
    let mut work = Work::default();
    let mut counts: HashMap<Point, u64> = HashMap::new();
    let mut pair_prefixes = 0_u64;
    let mut triples = 0_u64;
    for left in a {
        for middle in b {
            pair_prefixes += 1;
            let prefix = curve.plus(left.point, middle.point, &mut work);
            for right in c {
                triples += 1;
                let point = curve.plus(prefix, right.point, &mut work);
                *counts.entry(point).or_insert(0) += 1;
            }
        }
    }
    let identity = usize::from(counts.contains_key(&None));
    let nonidentity_covered = counts.len() - identity;
    let singleton_targets = counts.values().filter(|&&count| count == 1).count();
    let max_witnesses = counts.values().copied().max().unwrap_or(0);
    let energy: u128 = counts.values().map(|&count| u128::from(count).pow(2)).sum();
    let triples_sq = u128::from(triples).pow(2);
    let cs_covered_lower = (triples_sq + energy - 1) / energy;
    let cs_nonidentity_lower = cs_covered_lower.saturating_sub(1);
    let collision_pairs = (energy - u128::from(triples)) / 2;
    let ideal_random_base_energy =
        triples as f64 + (triples as f64) * ((triples - 1) as f64) / curve.q as f64;
    let observed_to_ideal_energy_ratio = energy as f64 / ideal_random_base_energy;
    println!(
        "batch_pdp_coverage x_start={x_start} pair_prefixes={pair_prefixes} triples={triples} covered_targets={} nonidentity_covered={nonidentity_covered} nonidentity_coverage_fraction={:.9} identity_covered={identity} singleton_targets={singleton_targets} max_witnesses_per_target={max_witnesses} sum_collision_energy={energy} ideal_random_base_expected_energy={ideal_random_base_energy:.6} observed_to_ideal_energy_ratio={observed_to_ideal_energy_ratio:.6} equal_sum_tuple_pairs={collision_pairs} cs_covered_lower={cs_covered_lower} cs_nonidentity_lower={cs_nonidentity_lower} cs_nonidentity_fraction_lower={:.9} energy_square_cells={} hash_probes={triples} hash_inserts={} hash_capacity={} stored_count_cells={} audit_work={work} energy_proof=distinct_signed_vectors_have_uniform_differences scope=exact_exhaustive_diagnostic_not_locator",
        counts.len(),
        nonidentity_covered as f64 / (curve.q - 1) as f64,
        cs_nonidentity_lower as f64 / (curve.q - 1) as f64,
        counts.len(),
        counts.len(),
        counts.capacity(),
        counts.len()
    );
    work
}

pub fn run(
    field_p: u64,
    columns: usize,
    query_cap: usize,
    seed: u64,
    coverage_audit: bool,
    x_start: u64,
    precompute_prefix: bool,
) -> bool {
    if crate::ec::fixture(field_p).is_none() {
        eprintln!("batch-pdp-toy supports p=211, 1009, or 10009");
        return false;
    }
    let mut setup = Work::default();
    let curve = Curve::certified_fixture(field_p, &mut setup);
    if x_start >= curve.p {
        eprintln!("x-start must be smaller than p={}", curve.p);
        return false;
    }
    let challenge = curve.scalar(77, curve.g, &mut setup);
    let mut base_work = Work::default();
    let mut first_root = vec![None; curve.p as usize];
    for y in 1..curve.p {
        let square = mul(y, y, curve.p, &mut base_work) as usize;
        first_root[square].get_or_insert(y);
    }
    let mut signed = Vec::with_capacity(columns);
    let mut x_checks = 0_u64;
    let mut x_last = x_start;
    for x in x_start..curve.p {
        x_checks += 1;
        let right = add(
            add(
                mul(
                    x,
                    mul(x, x, curve.p, &mut base_work),
                    curve.p,
                    &mut base_work,
                ),
                mul(curve.a, x, curve.p, &mut base_work),
                curve.p,
                &mut base_work,
            ),
            curve.b,
            curve.p,
            &mut base_work,
        );
        if let Some(y) = first_root[right as usize] {
            let point = Some(Affine { x, y });
            assert!(curve.on_curve(point, &mut base_work));
            signed.push((point, curve.neg(point)));
            x_last = x;
            if signed.len() == columns {
                break;
            }
        }
    }
    if signed.len() < columns {
        eprintln!("only {} signed columns available", signed.len());
        return false;
    }
    let block = columns / 3;
    let mut grid_work = Work::default();
    let a = make_grid(&curve, &signed, 0, block, &mut grid_work);
    let b = make_grid(&curve, &signed, block, 2 * block, &mut grid_work);
    let c = make_grid(&curve, &signed, 2 * block, columns, &mut grid_work);
    let audit_work = if coverage_audit {
        audit_coverage(&curve, &a, &b, &c, x_start)
    } else {
        Work::default()
    };
    let mut table: HashMap<Point, Vec<PairEntry>> = HashMap::new();
    if !precompute_prefix {
        for entry in &c {
            table.entry(entry.point).or_default().push(*entry);
        }
    }
    let table_capacity = table.capacity();
    let bucket_capacity: usize = table.values().map(Vec::capacity).sum();
    let mut prefix_work = Work::default();
    let mut prefix_table: HashMap<Point, Vec<(PairEntry, PairEntry)>> = HashMap::new();
    if precompute_prefix {
        for &left in &a {
            for &middle in &b {
                let sum = curve.plus(left.point, middle.point, &mut prefix_work);
                prefix_table.entry(sum).or_default().push((left, middle));
            }
        }
    }
    let prefix_table_capacity = prefix_table.capacity();
    let prefix_bucket_capacity: usize = prefix_table.values().map(Vec::capacity).sum();
    let prefix_builds = if precompute_prefix {
        a.len() * b.len()
    } else {
        0
    };
    let prefix_duplicate_entries = prefix_builds - prefix_table.len();
    let prefix_collision_pairs: u128 = prefix_table
        .values()
        .map(|bucket| {
            let size = bucket.len() as u128;
            size * (size - 1) / 2
        })
        .sum();

    let mut rng = Rng::new(seed);
    let mut query_work = Work::default();
    let mut verification_work = Work::default();
    let mut sparse_work = SparseWork::default();
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut alphas = Vec::new();
    let mut betas = Vec::new();
    let mut queries = 0_u64;
    let mut identity_targets = 0_u64;
    let mut misses = 0_u64;
    let mut left_subtractions = 0_u64;
    let mut pair_probes = 0_u64;
    let mut prefix_probes = 0_u64;
    let mut right_subtractions = 0_u64;
    let mut match_checks = 0_u64;
    let mut kernel_failures = 0_u64;
    let mut zero_beta = 0_u64;
    let mut point_verifications = 0_u64;
    let mut recovered = None;
    for _ in 0..query_cap {
        queries += 1;
        let target = random_tagged(&curve, challenge, &mut rng, &mut query_work);
        if target.point.is_none() {
            identity_targets += 1;
            continue;
        }
        let mut chosen = None;
        if precompute_prefix {
            'find_prefix: for &right in &c {
                right_subtractions += 1;
                let wanted = curve.plus(target.point, curve.neg(right.point), &mut query_work);
                prefix_probes += 1;
                if let Some(candidates) = prefix_table.get(&wanted) {
                    for &(left, middle) in candidates {
                        match_checks += 1;
                        chosen = Some((left, middle, right));
                        break 'find_prefix;
                    }
                }
            }
        } else {
            'find_pair: for left in &a {
                left_subtractions += 1;
                let remainder = curve.plus(target.point, curve.neg(left.point), &mut query_work);
                for middle in &b {
                    pair_probes += 1;
                    let wanted = curve.plus(remainder, curve.neg(middle.point), &mut query_work);
                    if let Some(candidates) = table.get(&wanted) {
                        for &right in candidates {
                            match_checks += 1;
                            chosen = Some((*left, *middle, right));
                            break 'find_pair;
                        }
                    }
                }
            }
        }
        let Some((left, middle, right)) = chosen else {
            misses += 1;
            continue;
        };
        let mut row = Vec::with_capacity(6);
        row.extend(left.columns);
        row.extend(middle.columns);
        row.extend(right.columns);
        let mut checked = None;
        for &(column, coefficient) in &row {
            let point = if coefficient == 1 {
                signed[column].0
            } else {
                signed[column].1
            };
            checked = curve.plus(checked, point, &mut query_work);
        }
        assert_eq!(checked, target.point);
        rows.push(row);
        alphas.push(target.alpha);
        betas.push(target.beta);
        if rows.len() < columns + 1 {
            continue;
        }
        let Some(kernel) = sparse::kernel(&rows, curve.q, &mut rng, &mut sparse_work) else {
            kernel_failures += 1;
            continue;
        };
        let mut numerator = 0;
        let mut denominator = 0;
        for ((&weight, &alpha), &beta) in kernel.iter().zip(&alphas).zip(&betas) {
            numerator = add(
                numerator,
                mul(weight, alpha, curve.q, &mut query_work),
                curve.q,
                &mut query_work,
            );
            denominator = add(
                denominator,
                mul(weight, beta, curve.q, &mut query_work),
                curve.q,
                &mut query_work,
            );
        }
        if denominator == 0 {
            assert_eq!(numerator, 0);
            zero_beta += 1;
            continue;
        }
        let candidate = sub(
            0,
            mul(
                numerator,
                inv(denominator, curve.q, &mut verification_work),
                curve.q,
                &mut verification_work,
            ),
            curve.q,
            &mut verification_work,
        );
        point_verifications += 1;
        assert_eq!(
            curve.scalar(candidate, curve.g, &mut verification_work),
            challenge
        );
        recovered = Some(candidate);
        break;
    }
    let mut total = setup;
    total += base_work;
    total += grid_work;
    total += prefix_work;
    total += audit_work;
    total += query_work;
    total += sparse_work.arithmetic;
    total += verification_work;
    let candidate_triples = a.len() * b.len() * c.len();
    let claim = if precompute_prefix {
        "f4_preprocessing_f2_per_attempt_not_cube_root"
    } else {
        "f2_preprocessing_f4_per_attempt_not_cube_root"
    };
    println!(
        "batch_pdp_setup p={} q={} columns={columns} signed_points={} x_start={x_start} x_last={x_last} block_sizes=[{},{},{}] grid_sizes=[{},{},{}] grid_entries={} candidate_triples={candidate_triples} expected_witnesses_per_uniform_target={:.6} x_checks={x_checks} root_table_cells={} table_keys={} table_capacity={table_capacity} bucket_capacity={bucket_capacity} stored_pair_entries={} prefix_table_keys={} prefix_table_capacity={prefix_table_capacity} prefix_bucket_capacity={prefix_bucket_capacity} stored_prefix_entries={} prefix_builds={} prefix_duplicate_entries={prefix_duplicate_entries} prefix_collision_pairs={prefix_collision_pairs} setup_work={setup} base_work={base_work} grid_work={grid_work} prefix_work={prefix_work} scope=point_only_squarefree_three_pair_grids",
        curve.p,
        curve.q,
        signed.len() * 2,
        block,
        block,
        columns - 2 * block,
        a.len(),
        b.len(),
        c.len(),
        a.len() + b.len() + c.len(),
        candidate_triples as f64 / curve.q as f64,
        curve.p,
        table.len(),
        if precompute_prefix { 0 } else { c.len() },
        prefix_table.len(),
        prefix_builds,
        prefix_builds
    );
    println!(
        "batch_pdp_total queries={queries} identity_targets={identity_targets} misses={misses} accepted_rows={} left_subtractions={left_subtractions} right_subtractions={right_subtractions} pair_hash_probes={pair_probes} prefix_hash_probes={prefix_probes} match_checks={match_checks} kernel_failures={kernel_failures} kernel_attempts={} kernel_failed_attempts={} kernel_spmv_calls={} kernel_spmv_products={} zero_beta={zero_beta} rng_draws={} rng_rejections={} point_verifications={point_verifications} recovered_log={recovered:?} verified_by_point_recomputation={} row_storage_cells={} alpha_beta_cells={} coverage_audit={coverage_audit} precompute_prefix={precompute_prefix} setup_work={setup} base_work={base_work} grid_work={grid_work} prefix_work={prefix_work} audit_work={audit_work} query_work={query_work} sparse_work={} verification_work={verification_work} total_work={total} claim={claim}",
        rows.len(),
        sparse_work.attempts,
        sparse_work.failed_attempts,
        sparse_work.spmv_calls,
        sparse_work.spmv_products,
        rng.draws,
        rng.rejections,
        recovered.is_some(),
        rows.len() * 6,
        rows.len() * 2,
        sparse_work.arithmetic
    );
    recovered.is_some()
}
