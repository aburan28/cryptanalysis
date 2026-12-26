use crate::Rng;
use crate::ec::{Work, add, certify_prime, inv, mul, sub};

#[derive(Default)]
pub struct SparseWork {
    pub arithmetic: Work,
    pub attempts: u64,
    pub failed_attempts: u64,
    pub spmv_calls: u64,
    pub spmv_products: u64,
    pub dot_cells: u64,
    pub bm_terms: u64,
    pub bm_updates: u64,
    pub candidate_cells: u64,
    pub candidate_checks: u64,
    pub vector_cells_allocated: u64,
}

fn transpose_mul(
    rows: &[Vec<(usize, u64)>],
    input: &[u64],
    q: u64,
    work: &mut SparseWork,
) -> Vec<u64> {
    assert_eq!(rows.len(), input.len());
    let mut output = vec![0; rows.len()];
    work.vector_cells_allocated += rows.len() as u64;
    work.spmv_calls += 1;
    for (row, &value) in rows.iter().zip(input) {
        for &(column, coefficient) in row {
            output[column] = add(
                output[column],
                mul(coefficient, value, q, &mut work.arithmetic),
                q,
                &mut work.arithmetic,
            );
            work.spmv_products += 1;
        }
    }
    output
}

fn dot(left: &[u64], right: &[u64], q: u64, work: &mut SparseWork) -> u64 {
    let mut result = 0;
    for (&a, &b) in left.iter().zip(right) {
        result = add(
            result,
            mul(a, b, q, &mut work.arithmetic),
            q,
            &mut work.arithmetic,
        );
        work.dot_cells += 1;
    }
    result
}

fn berlekamp_massey(sequence: &[u64], q: u64, work: &mut SparseWork) -> Vec<u64> {
    let mut connection = vec![1];
    let mut previous = vec![1];
    let mut degree = 0_usize;
    let mut shift = 1_usize;
    let mut prior_discrepancy = 1_u64;
    for position in 0..sequence.len() {
        let mut discrepancy = sequence[position];
        for index in 1..=degree {
            discrepancy = add(
                discrepancy,
                mul(
                    connection[index],
                    sequence[position - index],
                    q,
                    &mut work.arithmetic,
                ),
                q,
                &mut work.arithmetic,
            );
            work.bm_terms += 1;
        }
        if discrepancy == 0 {
            shift += 1;
            continue;
        }
        let old = connection.clone();
        work.vector_cells_allocated += old.len() as u64;
        let scale = mul(
            discrepancy,
            inv(prior_discrepancy, q, &mut work.arithmetic),
            q,
            &mut work.arithmetic,
        );
        connection.resize(connection.len().max(previous.len() + shift), 0);
        for (index, &coefficient) in previous.iter().enumerate() {
            connection[index + shift] = sub(
                connection[index + shift],
                mul(scale, coefficient, q, &mut work.arithmetic),
                q,
                &mut work.arithmetic,
            );
            work.bm_updates += 1;
        }
        if 2 * degree <= position {
            degree = position + 1 - degree;
            previous = old;
            prior_discrepancy = discrepancy;
            shift = 1;
        } else {
            shift += 1;
        }
    }
    connection.truncate(degree + 1);
    work.vector_cells_allocated += connection.len() as u64;
    connection
}

pub fn kernel(
    rows: &[Vec<(usize, u64)>],
    q: u64,
    rng: &mut Rng,
    work: &mut SparseWork,
) -> Option<Vec<u64>> {
    let n = rows.len();
    for _ in 0..16 {
        work.attempts += 1;
        let projection: Vec<u64> = (0..n).map(|_| rng.below(q)).collect();
        let start: Vec<u64> = (0..n).map(|_| rng.below(q)).collect();
        work.vector_cells_allocated += (2 * n) as u64;
        let mut vectors = vec![start];
        let mut sequence = Vec::with_capacity(2 * n);
        for _ in 0..2 * n {
            sequence.push(dot(&projection, vectors.last().unwrap(), q, work));
            vectors.push(transpose_mul(rows, vectors.last().unwrap(), q, work));
        }
        work.vector_cells_allocated += (2 * n) as u64;
        let connection = berlekamp_massey(&sequence, q, work);
        let degree = connection.len() - 1;
        let zero_order = connection.iter().rev().take_while(|&&v| v == 0).count();
        if zero_order == 0 || zero_order > degree {
            work.failed_attempts += 1;
            continue;
        }
        let mut candidate = vec![0; n];
        work.vector_cells_allocated += n as u64;
        for power in (zero_order - 1)..degree {
            let coefficient = connection[degree - 1 - power];
            for cell in 0..n {
                candidate[cell] = add(
                    candidate[cell],
                    mul(coefficient, vectors[power][cell], q, &mut work.arithmetic),
                    q,
                    &mut work.arithmetic,
                );
                work.candidate_cells += 1;
            }
        }
        if candidate.iter().any(|&v| v != 0) {
            let check = transpose_mul(rows, &candidate, q, work);
            work.candidate_checks += 1;
            if check.iter().all(|&v| v == 0) {
                return Some(candidate);
            }
        }
        work.failed_attempts += 1;
    }
    None
}

pub fn support_model(width: usize, trials: usize) {
    let q = 203_311;
    let mut setup = Work::default();
    assert!(certify_prime(q, &mut setup));
    let mut rng = Rng::new(20261204);
    let mut work = SparseWork::default();
    let mut support_draws = 0_u64;
    let mut duplicate_draws = 0_u64;
    let mut support_comparisons = 0_u64;
    let mut coefficient_draws = 0_u64;
    let mut input_cells_allocated = 0_u64;
    let mut untouched_total = 0_u64;
    let mut successes = 0_usize;
    for trial in 1..=trials {
        let start_attempts = work.attempts;
        let mut rows = Vec::with_capacity(width);
        let mut degrees = vec![0_u64; width];
        input_cells_allocated += (2 * width) as u64;
        for _ in 0..width {
            let mut row = Vec::with_capacity(6);
            input_cells_allocated += 6;
            while row.len() < 6 {
                let column = rng.below(width as u64) as usize;
                support_draws += 1;
                let mut duplicate = false;
                for &(prior, _) in &row {
                    support_comparisons += 1;
                    duplicate |= prior == column;
                }
                if duplicate {
                    duplicate_draws += 1;
                    continue;
                }
                let sign = rng.below(2);
                coefficient_draws += 1;
                row.push((column, if sign == 0 { 1 } else { q - 1 }));
                degrees[column] += 1;
            }
            rows.push(row);
        }
        let untouched = degrees.iter().filter(|&&degree| degree == 0).count();
        untouched_total += untouched as u64;
        let found = kernel(&rows, q, &mut rng, &mut work).is_some();
        successes += usize::from(found);
        println!(
            "support_round trial={trial} untouched={untouched} kernel_found={found} attempts={}",
            work.attempts - start_attempts
        );
    }
    let f = width as f64;
    let expected_untouched = f * (1.0 - 6.0 / f).powf(f);
    println!(
        "support_total width={width} trials={trials} successes={successes} failures={} untouched_total={untouched_total} ideal_expected_untouched={expected_untouched:.6} ideal_full_coverage_upper={:.9} support_draws={support_draws} duplicate_draws={duplicate_draws} support_comparisons={support_comparisons} coefficient_draws={coefficient_draws} input_cells_allocated={input_cells_allocated} rng_draws={} rng_rejections={} krylov_attempts={} failed_krylov_attempts={} spmv_calls={} spmv_products={} dot_cells={} bm_terms={} bm_updates={} candidate_cells={} candidate_checks={} vector_cells_allocated={} prime_setup={} arithmetic={} model=independent_uniform_six_distinct_supports_random_signs claim=measured_model_only",
        trials - successes,
        (1.0 / expected_untouched).min(1.0),
        rng.draws,
        rng.rejections,
        work.attempts,
        work.failed_attempts,
        work.spmv_calls,
        work.spmv_products,
        work.dot_cells,
        work.bm_terms,
        work.bm_updates,
        work.candidate_cells,
        work.candidate_checks,
        work.vector_cells_allocated,
        setup,
        work.arithmetic
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_kernel_verifies_a_real_left_dependency() {
        let rows = vec![vec![(0, 1)], vec![(1, 1)], vec![(0, 1), (1, 1)]];
        let mut rng = Rng::new(20261204);
        let mut work = SparseWork::default();
        let k = kernel(&rows, 203_311, &mut rng, &mut work).unwrap();
        assert!(k.iter().any(|&v| v != 0));
        assert_eq!(transpose_mul(&rows, &k, 203_311, &mut work), [0, 0, 0]);
    }
}
