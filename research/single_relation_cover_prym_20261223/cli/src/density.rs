//! Exact finite-field density audit for interval and cyclic-cover sieves.

use crate::ec::{Curve, Work, add, certify_prime, fixture, mul, pow, sub};
use crate::window;

fn rhs(x: u64, p: u64, a: u64, b: u64, work: &mut Work) -> u64 {
    add(
        add(
            mul(x, mul(x, x, p, work), p, work),
            mul(a, x, p, work),
            p,
            work,
        ),
        b,
        p,
        work,
    )
}

pub fn run(field_p: u64, degree_override: Option<u64>) -> bool {
    let Some((a, b, q)) = fixture(field_p) else {
        eprintln!("density-sweep supports p=211, 1009, or 10009");
        return false;
    };
    let (length, default_degree) = match field_p {
        211 => (6, 6),
        1009 => (10, 9),
        10009 => (22, 24),
        _ => unreachable!(),
    };
    let degree = degree_override.unwrap_or(default_degree);
    if degree < 2 || (field_p - 1) % degree != 0 {
        eprintln!(
            "power degree must divide p-1={} and be at least 2",
            field_p - 1
        );
        return false;
    }
    assert_ne!(b % field_p, 0); // Ensures f(u^degree) has no repeated root at u=0.
    let mut setup = Work::default();
    assert!(certify_prime(field_p, &mut setup));
    assert!(certify_prime(q, &mut setup));
    let a_cubed = pow(a, 3, field_p, &mut setup);
    let b_squared = pow(b, 2, field_p, &mut setup);
    let discriminant = add(
        mul(4, a_cubed, field_p, &mut setup),
        mul(27, b_squared, field_p, &mut setup),
        field_p,
        &mut setup,
    );
    assert_ne!(discriminant, 0);

    let mut density_work = Work::default();
    let mut square_roots = vec![0_u8; field_p as usize];
    for y in 0..field_p {
        let square = mul(y, y, field_p, &mut density_work);
        square_roots[square as usize] += 1;
    }
    let x_bound = field_p.div_ceil(length as u64);
    let mut counted_order = 1_u64;
    let mut interval_points = 0_u64;
    let mut power_points = 0_u64;
    let mut zero_x_points = 0_u64;
    for x in 0..field_p {
        let count = square_roots[rhs(x, field_p, a, b, &mut density_work) as usize] as u64;
        counted_order += count;
        if x < x_bound {
            interval_points += count;
        }
        if x == 0 {
            zero_x_points = count;
            power_points += count;
        } else if pow(x, (field_p - 1) / degree, field_p, &mut density_work) == 1 {
            power_points += count;
        }
    }
    assert_eq!(counted_order, q);

    let mut cover_work = Work::default();
    let mut cover_affine_points = 0_u64;
    for u in 0..field_p {
        let x = pow(u, degree, field_p, &mut cover_work);
        let count = square_roots[rhs(x, field_p, a, b, &mut cover_work) as usize] as u64;
        cover_affine_points += count;
    }
    let fiber_identity = degree * (power_points - zero_x_points) + zero_x_points;
    assert_eq!(cover_affine_points, fiber_identity);
    let cover_genus = (3 * degree - 1) / 2;
    let cover_infinity_points = if degree % 2 == 0 { 2 } else { 1 };
    let mut total = setup;
    total += density_work;
    total += cover_work;
    println!(
        "density_fixture p={field_p} a={a} b={b} q={q} counted_order={counted_order} length={length} x_bound={x_bound} degree={degree} cover_genus={cover_genus} power_membership_exponent={} square_root_table_cells={field_p} square_root_table_writes={field_p} x_checks={field_p} power_membership_tests={} cover_u_checks={field_p} setup_work={setup} density_work={density_work} cover_work={cover_work} total_work={total} scope=exact_prime_field_fixture",
        (field_p - 1) / degree,
        field_p - 1
    );
    for (filter, points) in [
        ("x_interval", interval_points),
        ("power_cover", power_points),
    ] {
        let m = window::moments(length as usize, points, q);
        println!(
            "density_filter p={field_p} filter={filter} selected_points={points} expected_survivors_per_side={:.6} expected_cover_lift_records_per_side={:.6} expected_cross_matches={:.6} uniform_pair_checks_for_mean_one={:.6} exact_second_moment={:.6} proved_match_success_lower={:.6} proved_informative_success_lower={:.6}",
            m.survivors,
            if filter == "power_cover" {
                (length * length) as f64 * cover_affine_points as f64 / q as f64
            } else {
                0.0
            },
            m.matches,
            m.uniform_pair_checks_for_mean_one,
            m.second,
            m.match_lower,
            m.informative_lower
        );
    }
    println!(
        "density_cover p={field_p} degree={degree} genus={cover_genus} zero_x_points={zero_x_points} power_image_points={power_points} cover_affine_points={cover_affine_points} cover_infinity_points={cover_infinity_points} cover_total_points={} fiber_identity_verified=true cover_relation_locator=not_implemented",
        cover_affine_points + cover_infinity_points
    );
    true
}

pub fn quadratic_run(field_p: u64, shifts: usize) -> bool {
    if fixture(field_p).is_none() || !(1..=8).contains(&shifts) {
        eprintln!("quadratic-density needs p=211, 1009, or 10009 and 1..8 shifts");
        return false;
    }
    let mut setup = Work::default();
    let curve = Curve::certified_fixture(field_p, &mut setup);
    if shifts as u64 >= curve.p {
        eprintln!("shift count must be smaller than p");
        return false;
    }
    let mut proof_work = Work::default();
    for shift in 0..shifts as u64 {
        if rhs(shift, curve.p, curve.a, curve.b, &mut proof_work) == 0 {
            eprintln!("shift {shift} is a root of the curve cubic; squarefree bound unavailable");
            return false;
        }
    }
    let mut sieve_work = Work::default();
    let mut coordinate_hits = 0_u64;
    let mut selected_affine_points = 0_u64;
    let mut character_tests = 0_u64;
    let mut curve_character_tests = 0_u64;
    for x in shifts as u64..curve.p {
        let mut selected = true;
        for shift in 0..shifts as u64 {
            let value = sub(x, shift, curve.p, &mut sieve_work);
            character_tests += 1;
            if pow(value, (curve.p - 1) / 2, curve.p, &mut sieve_work) != 1 {
                selected = false;
                break;
            }
        }
        if !selected {
            continue;
        }
        coordinate_hits += 1;
        let value = rhs(x, curve.p, curve.a, curve.b, &mut sieve_work);
        curve_character_tests += 1;
        selected_affine_points += if value == 0 {
            1
        } else if pow(value, (curve.p - 1) / 2, curve.p, &mut sieve_work) == 1 {
            2
        } else {
            0
        };
    }
    let mut sqrt_ceil = 0_u64;
    while sqrt_ceil * sqrt_ceil < curve.p {
        sqrt_ceil += 1;
    }
    let denominator = 1_u128 << shifts;
    let main_numerator = u128::from(curve.q - 1);
    // Expand prod_i(1 + chi(x-i))/2^K. For a nonempty subset of size s,
    // Weil bounds the two squarefree sums for g_S and f*g_S by
    // (s-1)*sqrt(p) and (s+2)*sqrt(p). Averaging 2s+1 over all
    // nonempty subsets gives K+1-2^-K. Excluding x=i costs at most K.
    let error_numerator = ((shifts as u128 + 1) * denominator - 1) * u128::from(sqrt_ceil)
        + shifts as u128 * denominator;
    let certified_lower_points = if main_numerator > error_numerator {
        (main_numerator - error_numerator).div_ceil(denominator)
    } else {
        0
    };
    let certified_upper_points = (main_numerator + error_numerator) / denominator;
    assert!(u128::from(selected_affine_points) >= certified_lower_points);
    assert!(u128::from(selected_affine_points) <= certified_upper_points);
    let cover_degree = 1_u64 << shifts;
    let prym_total_dimension = shifts as u64 * (cover_degree / 2);
    let cover_genus = 1 + prym_total_dimension;
    let prym_factor_count = cover_degree - 1;
    let mut prym_dimension_counts = Vec::with_capacity(shifts);
    let mut binomial = 1_u64;
    for size in 1..=shifts {
        binomial = binomial * (shifts - size + 1) as u64 / size as u64;
        prym_dimension_counts.push(binomial);
    }
    assert_eq!(prym_dimension_counts.iter().sum::<u64>(), prym_factor_count);
    assert_eq!(
        prym_dimension_counts
            .iter()
            .enumerate()
            .map(|(index, count)| (index as u64 + 1) * count)
            .sum::<u64>(),
        prym_total_dimension
    );
    let mut total = setup;
    total += proof_work;
    total += sieve_work;
    println!(
        "quadratic_density p={} q={} shifts={shifts} coordinate_hits={coordinate_hits} selected_affine_points={selected_affine_points} selected_point_fraction={:.9} expected_main_numerator={main_numerator} expected_main_denominator={denominator} weil_error_numerator={error_numerator} weil_error_denominator={denominator} sqrt_ceil={sqrt_ceil} certified_lower_points={certified_lower_points} certified_upper_points={certified_upper_points} cover_degree={cover_degree} cover_genus={cover_genus} prym_factor_count={prym_factor_count} prym_total_dimension={prym_total_dimension} prym_dimension_counts={prym_dimension_counts:?} prym_binomial_muls={shifts} prym_binomial_divisions={shifts} zero_shift_coordinates_excluded={shifts} character_tests={character_tests} curve_character_tests={curve_character_tests} shift_root_checks={shifts} setup_work={setup} proof_work={proof_work} sieve_work={sieve_work} total_work={total} theorem=squarefree_quadratic_character_sum_bound_and_multiquadratic_cover_genus scope=exact_full_field_census_not_pair_locator",
        curve.p,
        curve.q,
        selected_affine_points as f64 / (curve.q - 1) as f64
    );
    true
}
