//! First-moment work barrier for explicit filtered meet-in-the-middle relations.

use crate::ec::fixture;

// Smallest number of independent explicit queries on each side whose
// first-moment expectation t^2 * selected / q^2 reaches one.
fn unit_expectation_queries(q: u64, selected: u64) -> u64 {
    assert!(selected > 0 && selected <= q);
    let target = u128::from(q) * u128::from(q);
    let mut low = 0_u64;
    let mut high = q;
    while low < high {
        let mid = low + (high - low) / 2;
        if u128::from(mid) * u128::from(mid) * u128::from(selected) >= target {
            high = mid;
        } else {
            low = mid + 1;
        }
    }
    low
}

fn row(m: usize, n: f64, q: f64, selected: f64) -> (f64, f64, f64, f64, f64) {
    let left = n.powi((m / 2) as i32);
    let right = n.powi((m - m / 2) as i32);
    let expected_matches = left * right * selected / (q * q);
    let success_upper = expected_matches.min(1.0);
    let poisson_success = -(-expected_matches).exp_m1();
    let expected_rounds_lower = 1.0 / success_upper;
    let explicit_sums_lower = (left + right) * expected_rounds_lower;
    let poisson_expected_explicit_sums = (left + right) / poisson_success;
    (
        expected_matches,
        success_upper,
        poisson_success,
        explicit_sums_lower,
        poisson_expected_explicit_sums,
    )
}

pub fn run(p: u64, selected: u64) -> bool {
    let Some((_, _, q)) = fixture(p) else {
        eprintln!("relation-budget needs a supported prime-field fixture");
        return false;
    };
    if selected == 0 || selected >= q {
        eprintln!("selected-points must lie in 1..q");
        return false;
    }
    let qf = q as f64;
    let sf = selected as f64;
    let fixed_n = qf.cbrt().round().max(2.0);
    println!(
        "relation_budget p={p} q={q} selected={selected} fixed_n={} model=independent_uniform_tagged_lists explicit_reporter=enumerate_both_sides success_upper=first_moment_markov poisson_success=heuristic setup_linear_algebra_verification=extra_nonnegative_work",
        fixed_n as u64
    );
    let target_queries_per_side = fixed_n;
    let required_queries_for_unit_expectation = unit_expectation_queries(q, selected);
    let target_query_expected_matches = target_queries_per_side.powi(2) * sf / qf.powi(2);
    let full_pair_queries_per_side = fixed_n.powi(2);
    let full_pair_expected_matches = full_pair_queries_per_side.powi(2) * sf / qf.powi(2);
    println!(
        "relation_oracle_query_budget p={p} q={q} selected={selected} list_size={} target_queries_per_side={} target_query_expected_matches={target_query_expected_matches:.9} target_query_success_upper={:.9} required_queries_per_side_for_unit_expectation={required_queries_for_unit_expectation} full_pair_queries_per_side={} full_pair_expected_matches={full_pair_expected_matches:.9} model=independent_uniform_explicit_pair_sum_queries first_moment_success_upper=markov scope=scalar_model_no_field_or_group_operations_not_a_lower_bound_against_algebraic_batch_reporting",
        fixed_n as u64,
        target_queries_per_side as u64,
        target_query_expected_matches.min(1.0),
        full_pair_queries_per_side as u64
    );
    for m in 2..=9 {
        let (fixed_lambda, fixed_upper, fixed_poisson, fixed_work, fixed_poisson_work) =
            row(m, fixed_n, qf, sf);
        let threshold = (qf * qf / sf).powf(1.0 / m as f64).max(2.0);
        let low = threshold.floor().max(2.0);
        let high = threshold.ceil().max(2.0);
        let low_row = row(m, low, qf, sf);
        let high_row = row(m, high, qf, sf);
        let (optimized_n, optimized) = if low_row.3 <= high_row.3 {
            (low, low_row)
        } else {
            (high, high_row)
        };
        let asymptotic_n_exponent = 4.0 / (3.0 * m as f64);
        let asymptotic_work_exponent = 4.0 * ((m + 1) / 2) as f64 / (3.0 * m as f64);
        println!(
            "relation_budget_row m={m} split={}+{} fixed_n={} fixed_expected_matches={fixed_lambda:.6} fixed_success_upper={fixed_upper:.6} fixed_poisson_success={fixed_poisson:.6} fixed_expected_explicit_sums_lower={fixed_work:.3} fixed_poisson_expected_explicit_sums={fixed_poisson_work:.3} optimized_bound_n={} optimized_expected_matches={:.6} optimized_success_upper={:.6} optimized_poisson_success={:.6} optimized_expected_explicit_sums_lower={:.3} optimized_poisson_expected_explicit_sums={:.3} asymptotic_n_exponent_for_s=q^(2/3)={asymptotic_n_exponent:.6} asymptotic_explicit_work_exponent_for_s=q^(2/3)={asymptotic_work_exponent:.6}",
            m / 2,
            m - m / 2,
            fixed_n as u64,
            optimized_n as u64,
            optimized.0,
            optimized.1,
            optimized.2,
            optimized.3,
            optimized.4
        );
    }
    true
}

#[cfg(test)]
mod tests {
    use super::unit_expectation_queries;

    #[test]
    fn integer_threshold_is_minimal_on_fixture_and_boundary_cases() {
        for (q, selected) in [(10_099, 676), (239, 1), (239, 238), (10_099, 10_099)] {
            let t = unit_expectation_queries(q, selected);
            let target = u128::from(q) * u128::from(q);
            assert!(u128::from(t) * u128::from(t) * u128::from(selected) >= target);
            assert!(
                t == 0 || u128::from(t - 1) * u128::from(t - 1) * u128::from(selected) < target
            );
        }
    }
}
