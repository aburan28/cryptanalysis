mod addition;
mod batch;
mod character;
mod circulant_spectrum;
mod cover;
mod cover_genus;
mod cover_trace;
mod density;
mod ec;
mod isogeny;
mod progression_complexity;
mod prym_shift_search;
mod prym_surface;
mod relation_budget;
mod row_coefficient_rank;
mod row_product;
mod shift_algebra;
mod sparse;
mod weighted_rank;
mod window;

use std::collections::{HashMap, HashSet};

use ec::{Curve, Point, Work, add, inv, mul, sub};

pub struct Rng {
    state: u64,
    pub draws: u64,
    pub rejections: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        assert_ne!(seed, 0);
        Self {
            state: seed,
            draws: 0,
            rejections: 0,
        }
    }

    pub fn next(&mut self) -> u64 {
        self.state ^= self.state << 13;
        self.state ^= self.state >> 7;
        self.state ^= self.state << 17;
        self.draws += 1;
        self.state
    }

    pub fn below(&mut self, bound: u64) -> u64 {
        assert_ne!(bound, 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let value = self.next();
            if value >= threshold {
                return value % bound;
            }
            self.rejections += 1;
        }
    }
}

#[derive(Clone, Copy)]
struct Tagged {
    point: Point,
    alpha: u64,
    beta: u64,
}

struct Witness {
    indices: Vec<usize>,
    seen: u64,
}

fn random_tagged(curve: &Curve, challenge: Point, rng: &mut Rng, work: &mut Work) -> Tagged {
    let alpha = rng.below(curve.q);
    let beta = rng.below(curve.q);
    let point = curve.plus(
        curve.scalar(alpha, curve.g, work),
        curve.scalar(beta, challenge, work),
        work,
    );
    Tagged { point, alpha, beta }
}

fn progression(
    curve: &Curve,
    challenge: Point,
    length: usize,
    rng: &mut Rng,
    work: &mut Work,
) -> Vec<Tagged> {
    let start = random_tagged(curve, challenge, rng, work);
    let step = random_tagged(curve, challenge, rng, work);
    let mut list = Vec::with_capacity(length);
    let mut current = start;
    for _ in 0..length {
        list.push(current);
        current = Tagged {
            point: curve.plus(current.point, step.point, work),
            alpha: add(current.alpha, step.alpha, curve.q, work),
            beta: add(current.beta, step.beta, curve.q, work),
        };
    }
    list
}

fn six_progression(length: usize, round_cap: usize) -> bool {
    let mut setup = Work::default();
    let curve = Curve::certified_toy(&mut setup);
    let secret = 77;
    let challenge = curve.scalar(secret, curve.g, &mut setup);
    assert!(curve.on_curve(curve.g, &mut setup));
    assert!(curve.on_curve(challenge, &mut setup));
    let mut rng = Rng::new(20261204);
    let mut list_work = Work::default();
    let mut search_work = Work::default();
    let mut verification_work = Work::default();
    let mut rounds_used = 0;
    let mut hash_inserts = 0_u64;
    let mut hash_probes = 0_u64;
    let mut pair_sums = 0_u64;
    let mut triple_sums = 0_u64;
    let mut table_capacity = 0_u64;
    let mut bucket_capacity = 0_u64;
    let mut match_checks = 0_u64;
    let mut point_verifications = 0_u64;
    let mut recovered = None;
    for round in 1..=round_cap {
        rounds_used = round;
        let lists: [Vec<Tagged>; 6] = std::array::from_fn(|_| {
            progression(&curve, challenge, length, &mut rng, &mut list_work)
        });
        let mut table: HashMap<Point, Vec<[usize; 3]>> = HashMap::new();
        for (i, a) in lists[0].iter().enumerate() {
            for (j, b) in lists[1].iter().enumerate() {
                let pair = curve.plus(a.point, b.point, &mut search_work);
                pair_sums += 1;
                for (k, c) in lists[2].iter().enumerate() {
                    let sum = curve.plus(pair, c.point, &mut search_work);
                    triple_sums += 1;
                    hash_inserts += 1;
                    table.entry(sum).or_default().push([i, j, k]);
                }
            }
        }
        'right: for (i, a) in lists[3].iter().enumerate() {
            for (j, b) in lists[4].iter().enumerate() {
                let pair = curve.plus(a.point, b.point, &mut search_work);
                pair_sums += 1;
                for (k, c) in lists[5].iter().enumerate() {
                    let sum = curve.plus(pair, c.point, &mut search_work);
                    triple_sums += 1;
                    hash_probes += 1;
                    if let Some(candidates) = table.get(&curve.neg(sum)) {
                        for &[left_i, left_j, left_k] in candidates {
                            match_checks += 1;
                            let picks = [
                                lists[0][left_i],
                                lists[1][left_j],
                                lists[2][left_k],
                                lists[3][i],
                                lists[4][j],
                                lists[5][k],
                            ];
                            let mut point_sum = None;
                            let mut alpha = 0;
                            let mut beta = 0;
                            for t in picks {
                                point_sum = curve.plus(point_sum, t.point, &mut verification_work);
                                alpha = add(alpha, t.alpha, curve.q, &mut verification_work);
                                beta = add(beta, t.beta, curve.q, &mut verification_work);
                            }
                            assert_eq!(point_sum, None);
                            if beta == 0 {
                                continue;
                            }
                            let candidate = sub(
                                0,
                                mul(
                                    alpha,
                                    inv(beta, curve.q, &mut verification_work),
                                    curve.q,
                                    &mut verification_work,
                                ),
                                curve.q,
                                &mut verification_work,
                            );
                            point_verifications += 1;
                            let check = curve.scalar(candidate, curve.g, &mut verification_work);
                            assert!(curve.on_curve(check, &mut verification_work));
                            assert_eq!(check, challenge);
                            recovered = Some(candidate);
                            break 'right;
                        }
                    }
                }
            }
        }
        table_capacity += table.capacity() as u64;
        bucket_capacity += table.values().map(|v| v.capacity() as u64).sum::<u64>();
        if recovered.is_some() {
            break;
        }
    }
    let mut total = setup;
    total += list_work;
    total += search_work;
    total += verification_work;
    let expected_relations = (length as f64).powi(6) / curve.q as f64;
    let lower = expected_relations / (1.0 + expected_relations - 1.0 / curve.q as f64);
    println!(
        "six_progression p={} q={} length={} expected_relations={expected_relations:.6} ideal_existence_lower={lower:.9} proof=pairwise_independent_tuple_sums assumption=independent_uniform_tagged_seeds",
        curve.p, curve.q, length
    );
    println!(
        "six_progression_total rounds_used={rounds_used} failed_rounds={} pair_sums={pair_sums} triple_sums={triple_sums} hash_inserts={hash_inserts} hash_probes={hash_probes} match_checks={match_checks} table_capacity={table_capacity} bucket_capacity={bucket_capacity} rng_draws={} rng_rejections={} point_verifications={point_verifications} recovered_log={recovered:?} verified_by_point_recomputation={} setup_work={setup} list_work={list_work} search_work={search_work} verification_work={verification_work} total_work={total} claim=toy_square_root_search",
        rounds_used - usize::from(recovered.is_some()),
        rng.draws,
        rng.rejections,
        recovered.is_some()
    );
    recovered.is_some()
}

fn visit_multisets(
    curve: &Curve,
    base: &[Point],
    start: usize,
    remaining: usize,
    sum: Point,
    path: &mut Vec<usize>,
    table: &mut HashMap<Point, Witness>,
    work: &mut Work,
    visits: &mut u64,
    leaves: &mut u64,
    hash_probes: &mut u64,
    hash_inserts: &mut u64,
    distinct_columns: bool,
    distinct_rejections: &mut u64,
    reservoir: bool,
    selector_rng: &mut Rng,
    replacements: &mut u64,
) {
    if remaining == 0 {
        *leaves += 1;
        *hash_probes += 1;
        match table.entry(sum) {
            std::collections::hash_map::Entry::Vacant(entry) => {
                entry.insert(Witness {
                    indices: path.clone(),
                    seen: 1,
                });
                *hash_inserts += 1;
            }
            std::collections::hash_map::Entry::Occupied(mut entry) => {
                let witness = entry.get_mut();
                witness.seen += 1;
                if reservoir && selector_rng.below(witness.seen) == 0 {
                    witness.indices.clone_from(path);
                    *replacements += 1;
                }
            }
        }
        return;
    }
    for index in start..base.len() {
        *visits += 1;
        if distinct_columns && path.last().is_some_and(|&last| index / 2 <= last / 2) {
            *distinct_rejections += 1;
            continue;
        }
        path.push(index);
        visit_multisets(
            curve,
            base,
            index,
            remaining - 1,
            curve.plus(sum, base[index], work),
            path,
            table,
            work,
            visits,
            leaves,
            hash_probes,
            hash_inserts,
            distinct_columns,
            distinct_rejections,
            reservoir,
            selector_rng,
            replacements,
        );
        path.pop();
    }
}

fn audit_decomposition_rows(
    table: &HashMap<Point, Witness>,
    columns: usize,
    q: u64,
    selector: &str,
) -> Work {
    let mut work = Work::default();
    let mut entries: Vec<_> = table.iter().collect();
    let mut sort_comparisons = 0_u64;
    entries.sort_by(|a, b| {
        sort_comparisons += 1;
        a.0.map(|p| (p.x, p.y)).cmp(&b.0.map(|p| (p.x, p.y)))
    });
    let mut column_degrees = vec![0_u64; columns];
    let mut support_histogram = [0_u64; 7];
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; columns];
    let mut distinct = HashSet::new();
    let mut rows = 0_u64;
    let mut identity_entry = 0_u64;
    let mut row_init_cells = 0_u64;
    let mut coefficient_updates = 0_u64;
    let mut support_scans = 0_u64;
    let mut rank_pivot_probes = 0_u64;
    let mut rank_cell_updates = 0_u64;
    let mut rank = 0_usize;
    let mut distinct_row_copy_cells = 0_u64;
    for (point, witness) in entries {
        if point.is_none() {
            identity_entry += 1;
            continue;
        }
        rows += 1;
        let mut row = vec![0; columns];
        row_init_cells += columns as u64;
        for &index in &witness.indices {
            let coefficient = if index % 2 == 0 { 1 } else { q - 1 };
            row[index / 2] = add(row[index / 2], coefficient, q, &mut work);
            coefficient_updates += 1;
        }
        let mut support = 0_usize;
        for (index, &coefficient) in row.iter().enumerate() {
            support_scans += 1;
            if coefficient != 0 {
                support += 1;
                column_degrees[index] += 1;
            }
        }
        assert!(support <= 6);
        support_histogram[support] += 1;
        distinct.insert(row.clone());
        distinct_row_copy_cells += columns as u64;
        for column in 0..columns {
            rank_pivot_probes += 1;
            if row[column] == 0 {
                continue;
            }
            if let Some(pivot) = &pivots[column] {
                let factor = row[column];
                for cell in column..columns {
                    row[cell] = sub(
                        row[cell],
                        mul(factor, pivot[cell], q, &mut work),
                        q,
                        &mut work,
                    );
                    rank_cell_updates += 1;
                }
            } else {
                let inverse = inv(row[column], q, &mut work);
                for cell in column..columns {
                    row[cell] = mul(row[cell], inverse, q, &mut work);
                    rank_cell_updates += 1;
                }
                pivots[column] = Some(row);
                rank += 1;
                break;
            }
        }
    }
    let untouched = column_degrees.iter().filter(|&&degree| degree == 0).count();
    let min_degree = column_degrees.iter().copied().min().unwrap_or(0);
    let max_degree = column_degrees.iter().copied().max().unwrap_or(0);
    println!(
        "decomposition_row_audit target_rows={rows} identity_table_entry={identity_entry} columns={columns} rank={rank} untouched_columns={untouched} min_column_degree={min_degree} max_column_degree={max_degree} distinct_rows={} support_histogram={support_histogram:?} sort_comparisons={sort_comparisons} row_init_cells={row_init_cells} coefficient_updates={coefficient_updates} support_scans={support_scans} distinct_hash_probes={rows} distinct_hash_inserts={} distinct_hash_capacity={} distinct_row_copy_cells={distinct_row_copy_cells} rank_pivot_probes={rank_pivot_probes} rank_cell_updates={rank_cell_updates} audit_work={work} selector={selector} scope=exact_toy_point_only_oracle",
        distinct.len(),
        distinct.len(),
        distinct.capacity()
    );
    work
}

fn decomposition_toy(
    x_bound: u64,
    query_cap: usize,
    row_audit: bool,
    reservoir: bool,
    distinct_columns: bool,
) -> bool {
    let mut setup = Work::default();
    let curve = Curve::certified_toy(&mut setup);
    let secret = 77;
    let challenge = curve.scalar(secret, curve.g, &mut setup);
    assert!(curve.on_curve(challenge, &mut setup));
    let mut base_work = Work::default();
    let mut base = Vec::new();
    for x in 0..x_bound {
        let mut first_y = None;
        for y in 1..curve.p {
            let point = Some(ec::Affine { x, y });
            if curve.on_curve(point, &mut base_work) {
                first_y = Some(y);
                break;
            }
        }
        if let Some(y) = first_y {
            base.push(Some(ec::Affine { x, y }));
            base.push(Some(ec::Affine { x, y: curve.p - y }));
        }
    }
    let columns = base.len() / 2;
    assert!(columns > 0 && columns < curve.q as usize);
    if distinct_columns && columns < 6 {
        eprintln!(
            "distinct-columns requires at least six signed columns; x_bound={x_bound} gives {columns}"
        );
        return false;
    }
    let mut table_work = Work::default();
    let mut table = HashMap::new();
    let (mut visits, mut leaves, mut hash_probes, mut hash_inserts) = (0, 0, 0, 0);
    let mut distinct_rejections = 0;
    let mut selector_rng = Rng::new(20261205);
    let mut replacements = 0;
    visit_multisets(
        &curve,
        &base,
        0,
        6,
        None,
        &mut Vec::new(),
        &mut table,
        &mut table_work,
        &mut visits,
        &mut leaves,
        &mut hash_probes,
        &mut hash_inserts,
        distinct_columns,
        &mut distinct_rejections,
        reservoir,
        &mut selector_rng,
        &mut replacements,
    );
    let selector = if reservoir {
        "uniform_reservoir"
    } else {
        "lexicographic_first"
    };
    let audit_work = if row_audit {
        audit_decomposition_rows(&table, columns, curve.q, selector)
    } else {
        Work::default()
    };
    let mut rng = Rng::new(20261204);
    let mut query_work = Work::default();
    let mut verification_work = Work::default();
    let mut sparse_work = sparse::SparseWork::default();
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut alphas = Vec::new();
    let mut betas = Vec::new();
    let mut query_count = 0;
    let mut identity_targets = 0;
    let mut failed_lookups = 0;
    let mut kernel_failures = 0;
    let mut zero_beta = 0;
    let mut point_verifications = 0;
    let mut recovered = None;
    for _ in 0..query_cap {
        query_count += 1;
        let alpha = rng.below(curve.q);
        let beta = rng.below(curve.q);
        let target = curve.plus(
            curve.scalar(alpha, curve.g, &mut query_work),
            curve.scalar(beta, challenge, &mut query_work),
            &mut query_work,
        );
        if target.is_none() {
            identity_targets += 1;
            continue;
        }
        let Some(witness) = table.get(&target) else {
            failed_lookups += 1;
            continue;
        };
        let mut check = None;
        let mut dense = vec![0_u64; columns];
        for &index in &witness.indices {
            check = curve.plus(check, base[index], &mut query_work);
            let coefficient = if index % 2 == 0 { 1 } else { curve.q - 1 };
            dense[index / 2] = add(dense[index / 2], coefficient, curve.q, &mut query_work);
        }
        assert_eq!(check, target);
        let row: Vec<_> = dense
            .into_iter()
            .enumerate()
            .filter_map(|(index, coefficient)| (coefficient != 0).then_some((index, coefficient)))
            .collect();
        rows.push(row);
        alphas.push(alpha);
        betas.push(beta);
        if rows.len() < columns + 1 {
            continue;
        }
        let Some(kernel) = sparse::kernel(&rows, curve.q, &mut rng, &mut sparse_work) else {
            kernel_failures += 1;
            continue;
        };
        let mut numerator = 0;
        let mut denominator = 0;
        for ((&weight, &a), &b) in kernel.iter().zip(&alphas).zip(&betas) {
            numerator = add(
                numerator,
                mul(weight, a, curve.q, &mut query_work),
                curve.q,
                &mut query_work,
            );
            denominator = add(
                denominator,
                mul(weight, b, curve.q, &mut query_work),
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
        let candidate_point = curve.scalar(candidate, curve.g, &mut verification_work);
        point_verifications += 1;
        assert!(curve.on_curve(candidate_point, &mut verification_work));
        assert_eq!(candidate_point, challenge);
        recovered = Some(candidate);
        break;
    }
    let mut total = setup;
    total += base_work;
    total += table_work;
    total += audit_work;
    total += query_work;
    total += verification_work;
    total += sparse_work.arithmetic;
    println!(
        "decomposition_base p={} q={} x_bound={x_bound} base_points={} signed_columns={columns} base_work={base_work}",
        curve.p,
        curve.q,
        base.len()
    );
    println!(
        "decomposition_table multisets={leaves} generation_placements={visits} distinct_column_rejections={distinct_rejections} distinct_columns={distinct_columns} hash_probes={hash_probes} hash_inserts={hash_inserts} covered_targets={} table_capacity={} stored_witness_cells={} selector={selector} selector_rng_draws={} selector_rng_rejections={} selector_replacements={replacements} table_work={table_work} oracle=explicit_multiset_table",
        table.len(),
        table.capacity(),
        table.values().map(|w| w.indices.len()).sum::<usize>(),
        selector_rng.draws,
        selector_rng.rejections
    );
    println!(
        "decomposition_total queries={query_count} identity_targets={identity_targets} failed_lookups={failed_lookups} accepted_rows={} zero_beta_dependencies={zero_beta} kernel_failures={kernel_failures} kernel_attempts={} kernel_failed_attempts={} kernel_spmv_calls={} kernel_spmv_products={} rng_draws={} rng_rejections={} point_verifications={point_verifications} recovered_log={recovered:?} verified_by_point_recomputation={} setup_work={setup} base_work={base_work} table_work={table_work} row_audit={row_audit} row_audit_work={audit_work} query_work={query_work} sparse_work={} verification_work={verification_work} total_work={total} claim=toy_exhaustive_oracle_not_sub_square_root",
        rows.len(),
        sparse_work.attempts,
        sparse_work.failed_attempts,
        sparse_work.spmv_calls,
        sparse_work.spmv_products,
        rng.draws,
        rng.rejections,
        recovered.is_some(),
        sparse_work.arithmetic
    );
    recovered.is_some()
}

fn usage() {
    println!("single_relation six-progression [--length N] [--rounds N]");
    println!(
        "single_relation window-birthday [--field-p 211|1009|10009] [--length N] [--rounds N] [--seed N] [--power-degree D] [--quadratic-shifts K]"
    );
    println!("single_relation density-sweep [--field-p 211|1009|10009] [--power-degree D]");
    println!("single_relation quadratic-density [--field-p 211|1009|10009] --quadratic-shifts K");
    println!(
        "single_relation batch-pdp-toy [--field-p 211|1009|10009] [--columns F] [--x-start X] [--queries N] [--seed N] [--coverage-audit] [--precompute-prefix]"
    );
    println!("single_relation character-audit [--field-p 211|1009|10009] [--power-degree D]");
    println!(
        "single_relation decomposition-toy [--x-bound X] [--queries N] [--row-audit] [--reservoir-witness] [--distinct-columns]"
    );
    println!("single_relation support-model [--width N] [--trials N]");
    println!("single_relation relation-budget [--field-p 211|1009|10009] [--selected-points S]");
    println!("single_relation cover-audit [--x-bound X]");
    println!("single_relation cover-fiber-genus [--field-p 10009]");
    println!("single_relation cover-trace [--field-p 10009]");
    println!(
        "single_relation prym-sweep [--field-p 211|1009|10009] --quadratic-shifts K [--x-start C]"
    );
    println!("single_relation prym-surface-audit [--field-p 211|1009] --quadratic-shifts K");
    println!("single_relation prym-shift-search [--field-p 211|1009|10009]");
    println!(
        "single_relation shift-algebra [--field-p 211|1009|10009] --target-j J [--model-a A --model-b B]"
    );
    println!("single_relation shift-algebra-neighbor3 [--field-p 211|1009|10009]");
    println!("single_relation shift-algebra-neighbor5 [--field-p 211|1009|10009]");
    println!("single_relation shift-algebra-neighbor7 [--field-p 211|1009|10009]");
    println!("single_relation shift-algebra-neighbor11 [--field-p 211|1009|10009]");
    println!("single_relation isogeny3-audit [--field-p 211|1009|10009] --x-start C");
    println!(
        "single_relation isogeny3-filter-overlap [--field-p 211|1009|10009] --x-start C1 --second-shift C2"
    );
    println!(
        "single_relation isogeny-filter-family [--field-p 211|1009|10009] --x-start C1 --second-shift C2 --third-shift C3 --fourth-shift C4"
    );
    println!(
        "single_relation isogeny-filter-birthday [--field-p 211|1009|10009] --x-start C1 --second-shift C2 --third-shift C3 --fourth-shift C4 [--length N] [--rounds N] [--seed N]"
    );
    println!(
        "single_relation isogeny-filter-birthday-auto [--field-p 211|1009|10009] [--length N] [--rounds N] [--seed N]"
    );
    println!("single_relation isogeny-filter-prepare-fast [--field-p 211|1009|10009]");
    println!(
        "single_relation isogeny-filter-rank [--field-p 211|1009|10009] [--length N] [--seed N]"
    );
    println!(
        "single_relation isogeny-filter-rank-extended [--length N] [--seed N] [--filters 4|5|8|11]"
    );
    println!(
        "single_relation isogeny-progression-complexity [--length 64..2048] [--seed N] [--filters 4|5|8|11]"
    );
    println!(
        "single_relation isogeny-weighted-rank [--length 4..64] [--seed N] [--filter-index 1..11] [--power-cap 1..16]"
    );
    println!(
        "single_relation isogeny-circulant-spectrum [--filter-index 1..11] [--filters 4|5|8|11]"
    );
    println!("single_relation isogeny-row-product [--length 4..32] [--seed N]");
    println!(
        "single_relation isogeny-row-coefficient-rank [--length 16..64] [--seed N] [--filter-index 1..11]"
    );
    println!(
        "single_relation isogeny-filter-birthday-fast [--field-p 211|1009|10009] [--length N] [--rounds N] [--seed N]"
    );
    println!(
        "single_relation isogeny-progression-audit [--field-p 211|1009|10009] [--length N] [--rounds N] [--seed N] [--step-ratio K]"
    );
    println!("single_relation probability-sweep");
    println!(
        "single_relation addition-rank-audit [--field-p 211|1009|10009] [--length N] [--x-bound X] [--seed N] [--power-degree D] [--quadratic-shifts K]"
    );
}

fn probability_sweep() {
    let mut factorial = 1_u64;
    for m in 2..=9_u64 {
        factorial *= m;
        let lambda = (1_u64 << (m - 1)) as f64 / factorial as f64;
        let proved_lower = lambda / (1.0 + lambda);
        let poisson_heuristic = 1.0 - (-lambda).exp();
        let generic_split_exponent = m.div_ceil(2) as f64 / m as f64;
        let locator_exponent_in_base = m as f64 / 3.0;
        let target_lambda = 2.0 * lambda;
        let target_lower = target_lambda / (1.0 + target_lambda);
        let factor_base_exponent = 1.0 / m as f64;
        let linear_algebra_exponent = 2.0 / m as f64;
        let cube_root_exponent = 1.0 / 3.0;
        let per_query_budget_exponent = cube_root_exponent - factor_base_exponent;
        let per_query_budget_in_base = locator_exponent_in_base - 1.0;
        let reciprocal_coverage_lower = 1.0 / target_lower;
        println!(
            "probability_row m={m} asymptotic_lambda={lambda:.9} proved_existence_lower={proved_lower:.9} poisson_heuristic={poisson_heuristic:.9} generic_split_exponent={generic_split_exponent:.9} required_locator_exponent_in_base={:.9}",
            locator_exponent_in_base
        );
        println!(
            "many_relation_row m={m} ideal_target_lambda={target_lambda:.9} ideal_target_coverage_lower={target_lower:.9} reciprocal_coverage_lower={reciprocal_coverage_lower:.9} factor_base_exponent={factor_base_exponent:.9} quadratic_sparse_la_exponent={linear_algebra_exponent:.9} per_attempt_decomposition_budget_exponent={per_query_budget_exponent:.9} per_attempt_decomposition_budget_in_base={per_query_budget_in_base:.9} offline_batch_budget_exponent={cube_root_exponent:.9} offline_batch_budget_in_base={locator_exponent_in_base:.9} quadratic_la_fits_cube_root={} assumptions=independent_uniform_signed_base_and_uniform_targets_not_fixed_coordinate_base",
            m >= 6
        );
    }
    println!(
        "probability_total single_rows=8 many_relation_rows=8 integer_factorial_muls=8 integer_bit_shifts=8 integer_ceil_divisions=8 real_divisions=72 real_add_sub=40 real_muls=8 real_exponentials=8 real_unary_negations=8 assumptions=independent_uniform_tagged_points_for_single_relation_and_ideal_independent_uniform_signed_base_for_target_decomposition note=fixed_coordinate_base_coverage_and_rank_unproved"
    );
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        usage();
        return;
    }
    let mut length = if args[0] == "window-birthday" {
        6
    } else if args[0] == "isogeny-progression-complexity" {
        512
    } else if args[0] == "isogeny-weighted-rank" {
        32
    } else if args[0] == "isogeny-row-product" {
        16
    } else if args[0] == "isogeny-row-coefficient-rank" {
        64
    } else {
        3
    };
    let mut length_specified = false;
    let mut round_cap = 16_usize;
    let mut step_ratio = 1_usize;
    let mut seed = 20261206_u64;
    let mut power_degree = None;
    let mut power_cap = 1_usize;
    let mut quadratic_shifts = 0_usize;
    let mut field_p = if args[0] == "relation-budget"
        || args[0] == "cover-fiber-genus"
        || args[0] == "cover-trace"
        || args[0] == "isogeny-filter-rank-extended"
        || args[0] == "isogeny-progression-complexity"
        || args[0] == "isogeny-weighted-rank"
        || args[0] == "isogeny-circulant-spectrum"
        || args[0] == "isogeny-row-product"
        || args[0] == "isogeny-row-coefficient-rank"
    {
        10009
    } else if args[0] == "batch-pdp-toy" {
        1009
    } else {
        211
    };
    let mut columns = 9_usize;
    let mut x_start = 0_u64;
    let mut second_shift = None;
    let mut third_shift = None;
    let mut fourth_shift = None;
    let mut target_j = None;
    let mut model_a = None;
    let mut model_b = None;
    let mut width = 64_usize;
    let mut selected_points = None;
    let mut filter_count = if args[0] == "isogeny-progression-complexity" {
        4
    } else {
        11
    };
    let mut filter_index = 1_usize;
    let mut trials = 8_usize;
    let mut x_bound = if args[0] == "cover-audit" { 64 } else { 8 };
    let mut query_cap = 10_000_usize;
    let mut row_audit = false;
    let mut reservoir = false;
    let mut distinct_columns = false;
    let mut coverage_audit = false;
    let mut precompute_prefix = false;
    let mut cursor = 1;
    while cursor < args.len() {
        if args[cursor] == "--row-audit" {
            row_audit = true;
            cursor += 1;
            continue;
        }
        if args[cursor] == "--reservoir-witness" {
            reservoir = true;
            cursor += 1;
            continue;
        }
        if args[cursor] == "--distinct-columns" {
            distinct_columns = true;
            cursor += 1;
            continue;
        }
        if args[cursor] == "--coverage-audit" {
            coverage_audit = true;
            cursor += 1;
            continue;
        }
        if args[cursor] == "--precompute-prefix" {
            precompute_prefix = true;
            cursor += 1;
            continue;
        }
        if cursor + 1 >= args.len() {
            usage();
            std::process::exit(2);
        }
        let value = args[cursor + 1].parse::<usize>().unwrap_or_else(|_| {
            usage();
            std::process::exit(2)
        });
        match args[cursor].as_str() {
            "--length" => {
                length = value;
                length_specified = true;
            }
            "--rounds" => round_cap = value,
            "--step-ratio" => step_ratio = value,
            "--seed" => seed = value as u64,
            "--power-degree" => power_degree = Some(value as u64),
            "--power-cap" => power_cap = value,
            "--quadratic-shifts" => quadratic_shifts = value,
            "--field-p" => field_p = value as u64,
            "--columns" => columns = value,
            "--x-start" => x_start = value as u64,
            "--second-shift" => second_shift = Some(value as u64),
            "--third-shift" => third_shift = Some(value as u64),
            "--fourth-shift" => fourth_shift = Some(value as u64),
            "--target-j" => target_j = Some(value as u64),
            "--model-a" => model_a = Some(value as u64),
            "--model-b" => model_b = Some(value as u64),
            "--width" => width = value,
            "--selected-points" => selected_points = Some(value as u64),
            "--filters" => filter_count = value,
            "--filter-index" => filter_index = value,
            "--trials" => trials = value,
            "--x-bound" => x_bound = value as u64,
            "--queries" => query_cap = value,
            _ => {
                usage();
                std::process::exit(2);
            }
        }
        cursor += 2;
    }
    if (args[0] == "window-birthday"
        || args[0] == "isogeny-filter-birthday"
        || args[0] == "isogeny-filter-birthday-auto"
        || args[0] == "isogeny-filter-birthday-fast"
        || args[0] == "isogeny-progression-audit"
        || args[0] == "isogeny-filter-rank"
        || args[0] == "isogeny-filter-rank-extended")
        && !length_specified
    {
        length = match field_p {
            211 => 6,
            1009 => 10,
            10009 => 22,
            _ => length,
        };
    }
    match args[0].as_str() {
        "cover-fiber-genus" => {
            if !cover_genus::run(field_p) {
                std::process::exit(1);
            }
        }
        "cover-trace" => {
            if !cover_trace::run(field_p) {
                std::process::exit(1);
            }
        }
        "relation-budget" => {
            if !relation_budget::run(
                field_p,
                selected_points.unwrap_or(if field_p == 10009 { 676 } else { 0 }),
            ) {
                std::process::exit(1);
            }
        }
        "six-progression" if (2..=16).contains(&length) && (1..=128).contains(&round_cap) => {
            if !six_progression(length, round_cap) {
                std::process::exit(1);
            }
        }
        "window-birthday"
            if (2..=32).contains(&length) && (1..=128).contains(&round_cap) && seed != 0 =>
        {
            if !window::run(
                field_p,
                length,
                round_cap,
                seed,
                power_degree,
                quadratic_shifts,
            ) {
                std::process::exit(1);
            }
        }
        "density-sweep" => {
            if !density::run(field_p, power_degree) {
                std::process::exit(1);
            }
        }
        "quadratic-density" => {
            if !density::quadratic_run(field_p, quadratic_shifts) {
                std::process::exit(1);
            }
        }
        "addition-rank-audit" => {
            if !addition::run(
                field_p,
                length,
                x_bound,
                seed,
                power_degree,
                quadratic_shifts,
            ) {
                std::process::exit(1);
            }
        }
        "batch-pdp-toy"
            if (6..=18).contains(&columns) && (1..=10_000).contains(&query_cap) && seed != 0 =>
        {
            if !batch::run(
                field_p,
                columns,
                query_cap,
                seed,
                coverage_audit,
                x_start,
                precompute_prefix,
            ) {
                std::process::exit(1);
            }
        }
        "character-audit" => {
            if !character::run(field_p, power_degree) {
                std::process::exit(1);
            }
        }
        "support-model" if (6..=512).contains(&width) && (1..=128).contains(&trials) => {
            sparse::support_model(width, trials)
        }
        "decomposition-toy"
            if (2..=32).contains(&x_bound) && (1..=100_000).contains(&query_cap) =>
        {
            if !decomposition_toy(x_bound, query_cap, row_audit, reservoir, distinct_columns) {
                std::process::exit(1);
            }
        }
        "probability-sweep" if args.len() == 1 => probability_sweep(),
        "cover-audit" if (2..=64).contains(&x_bound) => {
            if !cover::run(x_bound) {
                std::process::exit(1);
            }
        }
        "prym-sweep" => {
            if !cover::prym_sweep(field_p, quadratic_shifts, x_start) {
                std::process::exit(1);
            }
        }
        "prym-surface-audit" => {
            if !prym_surface::run(field_p, quadratic_shifts) {
                std::process::exit(1);
            }
        }
        "prym-shift-search" => {
            if !prym_shift_search::run(field_p) {
                std::process::exit(1);
            }
        }
        "shift-algebra" if target_j.is_some() && model_a.is_some() == model_b.is_some() => {
            if !shift_algebra::run(field_p, target_j.unwrap(), model_a.zip(model_b)) {
                std::process::exit(1);
            }
        }
        "shift-algebra-neighbor3" => {
            if !shift_algebra::neighbor_family(field_p) {
                std::process::exit(1);
            }
        }
        "shift-algebra-neighbor5" => {
            if !shift_algebra::neighbor5_probe(field_p) {
                std::process::exit(1);
            }
        }
        "shift-algebra-neighbor7" => {
            if !shift_algebra::neighbor7_probe(field_p) {
                std::process::exit(1);
            }
        }
        "shift-algebra-neighbor11" => {
            if !shift_algebra::neighbor11_probe(field_p) {
                std::process::exit(1);
            }
        }
        "isogeny3-audit" => {
            if !isogeny::run(field_p, x_start) {
                std::process::exit(1);
            }
        }
        "isogeny3-filter-overlap" if second_shift.is_some() => {
            if !isogeny::overlap(field_p, x_start, second_shift.unwrap()) {
                std::process::exit(1);
            }
        }
        "isogeny-filter-family"
            if second_shift.is_some() && third_shift.is_some() && fourth_shift.is_some() =>
        {
            if !isogeny::family(
                field_p,
                [
                    x_start,
                    second_shift.unwrap(),
                    third_shift.unwrap(),
                    fourth_shift.unwrap(),
                ],
            ) {
                std::process::exit(1);
            }
        }
        "isogeny-filter-birthday"
            if second_shift.is_some()
                && third_shift.is_some()
                && fourth_shift.is_some()
                && (2..=32).contains(&length)
                && (1..=128).contains(&round_cap)
                && seed != 0 =>
        {
            if !isogeny::birthday(
                field_p,
                [
                    x_start,
                    second_shift.unwrap(),
                    third_shift.unwrap(),
                    fourth_shift.unwrap(),
                ],
                length,
                round_cap,
                seed,
            ) {
                std::process::exit(1);
            }
        }
        "isogeny-filter-birthday-auto"
            if (2..=32).contains(&length) && (1..=128).contains(&round_cap) && seed != 0 =>
        {
            if !isogeny::birthday_discovered(field_p, length, round_cap, seed) {
                std::process::exit(1);
            }
        }
        "isogeny-filter-prepare-fast" => {
            if !isogeny::prepare_fast(field_p) {
                std::process::exit(1);
            }
        }
        "isogeny-filter-rank" if (2..=32).contains(&length) && seed != 0 => {
            if !isogeny::filter_rank_audit(field_p, length, seed) {
                std::process::exit(1);
            }
        }
        "isogeny-filter-rank-extended" => {
            if !isogeny::filter_rank_extended(field_p, length, seed, filter_count) {
                std::process::exit(1);
            }
        }
        "isogeny-progression-complexity" => {
            if !progression_complexity::run(field_p, length, seed, filter_count) {
                std::process::exit(1);
            }
        }
        "isogeny-weighted-rank" => {
            if !weighted_rank::run(field_p, length, seed, filter_index, power_cap) {
                std::process::exit(1);
            }
        }
        "isogeny-circulant-spectrum" => {
            if !circulant_spectrum::run(field_p, filter_index, filter_count) {
                std::process::exit(1);
            }
        }
        "isogeny-row-product" => {
            if !row_product::run(field_p, length, seed) {
                std::process::exit(1);
            }
        }
        "isogeny-row-coefficient-rank" => {
            if !row_coefficient_rank::run(field_p, length, seed, filter_index) {
                std::process::exit(1);
            }
        }
        "isogeny-filter-birthday-fast"
            if (2..=32).contains(&length) && (1..=128).contains(&round_cap) && seed != 0 =>
        {
            if !isogeny::birthday_fast(field_p, length, round_cap, seed) {
                std::process::exit(1);
            }
        }
        "isogeny-progression-audit"
            if (2..=32).contains(&length)
                && (1..=128).contains(&round_cap)
                && seed != 0
                && (1..=length).contains(&step_ratio) =>
        {
            if !isogeny::progression_reporter(field_p, length, round_cap, seed, step_ratio) {
                std::process::exit(1);
            }
        }
        _ => {
            usage();
            std::process::exit(2);
        }
    }
}
