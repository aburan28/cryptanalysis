//! Genus certificate for the multiquadratic cover formed by Prym filters.

use crate::ec::{Curve, Work};

pub fn run(p: u64) -> bool {
    if p != 10009 {
        eprintln!("cover-fiber-genus currently uses the certified p=10009 filter family");
        return false;
    }
    let Some((base, setup_work)) = crate::isogeny::fast_polynomial_filters(p) else {
        return false;
    };
    let Some(extra) = crate::shift_algebra::extra_fixture_filters(p) else {
        return false;
    };
    let mut filters: Vec<(Vec<u64>, u64)> = base.into_iter().skip(1).collect();
    filters.extend(extra.into_iter().map(|(_, poly, twist)| (poly, twist)));
    assert_eq!(filters.len(), 11);
    let mut fixture_work = Work::default();
    let curve = Curve::certified_fast_fixture(p, &mut fixture_work);
    let mut gcd_work = Work::default();
    let list_size = (curve.q as f64).cbrt().round().max(2.0) as u64;
    let pair_cells_per_side = list_size * list_size;
    for (count, measured) in [(4, 676_u64), (5, 334), (8, 36), (11, 6)] {
        let mut polys = vec![vec![curve.b, curve.a, 0, 1]];
        polys.extend(filters.iter().take(count).map(|(poly, _)| poly.clone()));
        let (independent, gcd_checks, divisions) =
            crate::shift_algebra::squarefree_coprime(&polys, p, &mut gcd_work);
        assert!(independent);
        let total_degree: usize = filters
            .iter()
            .take(count)
            .map(|(poly, _)| poly.len() - 1)
            .sum();
        let cover_degree = 1_u128 << count;
        let branch_points = 2 * total_degree;
        let genus = 1_u128 + (cover_degree / 2) * total_degree as u128;
        let degrees: Vec<usize> = filters
            .iter()
            .take(count)
            .map(|(poly, _)| poly.len() - 1)
            .collect();
        let mut prym_dimension_sum = 0_u128;
        let mut maximum_prym_dimension = 0_usize;
        let mut subset_degree_additions = 0_u64;
        for subset in 1..(1_usize << count) {
            let dimension: usize = degrees
                .iter()
                .enumerate()
                .filter(|(index, _)| subset & (1 << index) != 0)
                .map(|(_, degree)| {
                    subset_degree_additions += 1;
                    *degree
                })
                .sum();
            maximum_prym_dimension = maximum_prym_dimension.max(dimension);
            prym_dimension_sum += dimension as u128;
        }
        assert_eq!(prym_dimension_sum, genus - 1);
        let uniform_center = (curve.q - 1) as f64 / cover_degree as f64;
        let error_bound = (total_degree as f64 + 1.0 - 1.0 / cover_degree as f64)
            * (p as f64).sqrt()
            + 2.0 * total_degree as f64;
        let certified_selected_lower = (uniform_center - error_bound).max(0.0);
        let measured_pair_survivors = pair_cells_per_side as f64 * measured as f64 / curve.q as f64;
        let uniform_pair_survivors = pair_cells_per_side as f64 / cover_degree as f64;
        let measured_cross_matches =
            (pair_cells_per_side as f64).powi(2) * measured as f64 / (curve.q as f64).powi(2);
        let uniform_cross_matches =
            (pair_cells_per_side as f64).powi(2) / (curve.q as f64 * cover_degree as f64);
        let first_moment_success_upper = measured_cross_matches.min(1.0);
        let expected_rounds_lower = 1.0 / first_moment_success_upper;
        let full_round_pair_cells_lower = 2.0 * pair_cells_per_side as f64 * expected_rounds_lower;
        println!(
            "cover_fiber_genus p={p} q={} filters={count} filter_total_degree={total_degree} branch_points_on_E={branch_points} cover_degree={cover_degree} genus={genus} nontrivial_character_pryms={} maximum_prym_dimension={maximum_prym_dimension} prym_dimension_sum={prym_dimension_sum} subset_enumerations={} subset_degree_additions={subset_degree_additions} squarefree_pairwise_coprime={independent} gcd_checks={gcd_checks} polynomial_divisions={divisions} uniform_selected_center={uniform_center:.3} selected_error_bound={error_bound:.3} certified_selected_lower={certified_selected_lower:.3} stored_fixture_selected={measured} list_size={list_size} pair_cells_per_side={pair_cells_per_side} uniform_pair_survivors={uniform_pair_survivors:.3} measured_pair_survivors={measured_pair_survivors:.3} uniform_cross_matches={uniform_cross_matches:.6} measured_cross_matches={measured_cross_matches:.6} measured_first_moment_success_upper={first_moment_success_upper:.6} expected_rounds_lower={expected_rounds_lower:.3} full_round_pair_cells_lower={full_round_pair_cells_lower:.3} scope=exact_riemann_hurwitz_genus_and_charged_polynomial_certificate_not_point_census_or_pair_reporter",
            curve.q,
            cover_degree - 1,
            cover_degree - 1
        );
    }
    let mut total = setup_work;
    total += fixture_work;
    total += gcd_work;
    println!(
        "cover_fiber_genus_total p={p} list_size={list_size} target_filters_log2_list_size={:.6} pair_survivor_exponent_constraint=alpha>=1/3 cross_match_exponent_constraint=alpha<=1/3 weil_relative_error_constraint=alpha<1/2_if_total_degree_polylog setup_work={setup_work} fixture_work={fixture_work} gcd_work={gcd_work} total_work={total} field_x_scans=0 model=independent_uniform_four_lists_filter_count_alpha_log2_p",
        (list_size as f64).log2()
    );
    true
}
