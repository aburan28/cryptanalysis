//! A four-list coordinate-window birthday reduction.
//! Pair enumeration is explicit; a near-linear window-pair reporter is missing.

use std::collections::HashMap;

use crate::ec::{Curve, Point, Work, add, inv, mul, pow, sub};
use crate::{Rng, Tagged, random_tagged};

pub struct Moments {
    pub survivors: f64,
    pub matches: f64,
    pub second: f64,
    pub match_lower: f64,
    pub informative_lower: f64,
    pub poisson_heuristic: f64,
    pub uniform_pair_checks_for_mean_one: f64,
}

pub fn moments(length: usize, selected_points: u64, group_order: u64) -> Moments {
    let n = length as f64;
    let s = selected_points as f64;
    let q = group_order as f64;
    let m = n * n;
    let survivors = m * s / q;
    let matches = m * m * s / (q * q);
    // Distinct pair sums on one side are pairwise independent. Two match
    // indicators only covary when they reuse a complete left or right pair.
    let second =
        matches + 2.0 * matches * (m - 1.0) / q + matches.powi(2) * (1.0 - 1.0 / m).powi(2);
    let match_lower = matches.powi(2) / second;
    Moments {
        survivors,
        matches,
        second,
        match_lower,
        informative_lower: match_lower * (1.0 - 1.0 / q),
        poisson_heuristic: 1.0 - (-matches).exp(),
        uniform_pair_checks_for_mean_one: q / s.sqrt(),
    }
}

fn selected_x(
    x: u64,
    curve: &Curve,
    x_bound: u64,
    power_degree: Option<u64>,
    quadratic_shifts: usize,
    work: &mut Work,
) -> bool {
    if quadratic_shifts > 0 {
        for shift in 0..quadratic_shifts as u64 {
            if x == shift
                || pow(
                    sub(x, shift, curve.p, work),
                    (curve.p - 1) / 2,
                    curve.p,
                    work,
                ) != 1
            {
                return false;
            }
        }
        return true;
    }
    match power_degree {
        None => x < x_bound,
        Some(degree) => x == 0 || pow(x, (curve.p - 1) / degree, curve.p, work) == 1,
    }
}

fn selected_point(
    point: Point,
    curve: &Curve,
    x_bound: u64,
    power_degree: Option<u64>,
    quadratic_shifts: usize,
    work: &mut Work,
) -> bool {
    point.is_some_and(|p| selected_x(p.x, curve, x_bound, power_degree, quadratic_shifts, work))
}

pub fn run(
    field_p: u64,
    length: usize,
    round_cap: usize,
    seed: u64,
    power_degree: Option<u64>,
    quadratic_shifts: usize,
) -> bool {
    let mut setup = Work::default();
    if crate::ec::fixture(field_p).is_none() {
        eprintln!("window-birthday supports p=211, 1009, or 10009");
        return false;
    }
    let curve = Curve::certified_fixture(field_p, &mut setup);
    if let Some(degree) = power_degree {
        if degree < 2 || (curve.p - 1) % degree != 0 {
            eprintln!(
                "power degree must divide p-1={} and be at least 2",
                curve.p - 1
            );
            return false;
        }
    }
    if quadratic_shifts > 8
        || quadratic_shifts as u64 >= curve.p
        || (quadratic_shifts > 0 && power_degree.is_some())
    {
        eprintln!("use at most eight quadratic shifts and choose only one cover filter");
        return false;
    }
    let secret = 77;
    let challenge = curve.scalar(secret, curve.g, &mut setup);
    let x_bound = if quadratic_shifts > 0 {
        0
    } else {
        curve.p.div_ceil(length as u64)
    };
    let mut window_work = Work::default();
    let mut window_points = 0_u64;
    let mut square_roots = vec![0_u8; curve.p as usize];
    for y in 0..curve.p {
        let square = mul(y, y, curve.p, &mut window_work);
        square_roots[square as usize] += 1;
    }
    for x in 0..curve.p {
        if !selected_x(
            x,
            &curve,
            x_bound,
            power_degree,
            quadratic_shifts,
            &mut window_work,
        ) {
            continue;
        }
        let right = add(
            add(
                mul(
                    x,
                    mul(x, x, curve.p, &mut window_work),
                    curve.p,
                    &mut window_work,
                ),
                mul(curve.a, x, curve.p, &mut window_work),
                curve.p,
                &mut window_work,
            ),
            curve.b,
            curve.p,
            &mut window_work,
        );
        window_points += square_roots[right as usize] as u64;
    }

    let mut rng = Rng::new(seed);
    let mut list_work = Work::default();
    let mut pair_work = Work::default();
    let mut filter_work = Work::default();
    let mut verification_work = Work::default();
    let mut rounds_used = 0;
    let mut pair_sums = 0_u64;
    let mut left_survivors = 0_u64;
    let mut right_survivors = 0_u64;
    let mut hash_inserts = 0_u64;
    let mut hash_probes = 0_u64;
    let mut match_checks = 0_u64;
    let mut zero_beta = 0_u64;
    let mut point_verifications = 0_u64;
    let mut table_capacity = 0_u64;
    let mut bucket_capacity = 0_u64;
    let mut recovered = None;
    for round in 1..=round_cap {
        rounds_used = round;
        let lists: [Vec<Tagged>; 4] = std::array::from_fn(|_| {
            (0..length)
                .map(|_| random_tagged(&curve, challenge, &mut rng, &mut list_work))
                .collect()
        });
        let mut table: HashMap<Point, Vec<[usize; 2]>> = HashMap::new();
        for (i, a) in lists[0].iter().enumerate() {
            for (j, b) in lists[1].iter().enumerate() {
                pair_sums += 1;
                let sum = curve.plus(a.point, b.point, &mut pair_work);
                if !selected_point(
                    sum,
                    &curve,
                    x_bound,
                    power_degree,
                    quadratic_shifts,
                    &mut filter_work,
                ) {
                    continue;
                }
                left_survivors += 1;
                hash_inserts += 1;
                table.entry(sum).or_default().push([i, j]);
            }
        }
        'right: for c in &lists[2] {
            for d in &lists[3] {
                pair_sums += 1;
                let sum = curve.plus(c.point, d.point, &mut pair_work);
                if !selected_point(
                    sum,
                    &curve,
                    x_bound,
                    power_degree,
                    quadratic_shifts,
                    &mut filter_work,
                ) {
                    continue;
                }
                right_survivors += 1;
                hash_probes += 1;
                if let Some(candidates) = table.get(&curve.neg(sum)) {
                    for &[li, lj] in candidates {
                        match_checks += 1;
                        let picks = [lists[0][li], lists[1][lj], *c, *d];
                        let mut point_sum = None;
                        let mut alpha = 0;
                        let mut beta = 0;
                        for pick in picks {
                            point_sum = curve.plus(point_sum, pick.point, &mut verification_work);
                            alpha = add(alpha, pick.alpha, curve.q, &mut verification_work);
                            beta = add(beta, pick.beta, curve.q, &mut verification_work);
                        }
                        assert_eq!(point_sum, None);
                        if beta == 0 {
                            zero_beta += 1;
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
                        assert_eq!(
                            curve.scalar(candidate, curve.g, &mut verification_work),
                            challenge
                        );
                        recovered = Some(candidate);
                        break 'right;
                    }
                }
            }
        }
        table_capacity += table.capacity() as u64;
        bucket_capacity += table
            .values()
            .map(|bucket| bucket.capacity() as u64)
            .sum::<u64>();
        if recovered.is_some() {
            break;
        }
    }
    let mut total = setup;
    total += window_work;
    total += list_work;
    total += pair_work;
    total += filter_work;
    total += verification_work;
    let model = moments(length, window_points, curve.q);
    let expected_survivors_per_side = model.survivors;
    let expected_matches = model.matches;
    let second_moment = model.second;
    let proved_success_lower = model.match_lower;
    let proved_informative_lower = model.informative_lower;
    let poisson_success_heuristic = model.poisson_heuristic;
    let uniform_pair_checks_for_mean_one = model.uniform_pair_checks_for_mean_one;
    let filter = if quadratic_shifts > 0 {
        "multiquadratic_cover"
    } else if power_degree.is_some() {
        "power_cover"
    } else {
        "x_interval"
    };
    let degree = power_degree.unwrap_or(0);
    let cover_genus = power_degree.map_or(0, |d| (3 * d - 1) / 2);
    let multiquadratic_cover_degree = if quadratic_shifts > 0 {
        1_u64 << quadratic_shifts
    } else {
        0
    };
    let multiquadratic_cover_genus = if quadratic_shifts > 0 {
        1 + quadratic_shifts as u64 * (multiquadratic_cover_degree / 2)
    } else {
        0
    };
    let zero_x_points = square_roots[curve.b as usize] as u64;
    let expected_cover_lift_records_per_side = if quadratic_shifts > 0 {
        expected_survivors_per_side * multiquadratic_cover_degree as f64
    } else if degree == 0 {
        0.0
    } else {
        (length * length) as f64 * (degree * (window_points - zero_x_points) + zero_x_points) as f64
            / curve.q as f64
    };
    println!(
        "window_model p={} q={} length={length} seed={seed} filter={filter} x_bound={x_bound} power_degree={degree} quadratic_shifts={quadratic_shifts} power_cover_genus={cover_genus} multiquadratic_cover_degree={multiquadratic_cover_degree} multiquadratic_cover_genus={multiquadratic_cover_genus} window_group_points={window_points} zero_x_points={zero_x_points} expected_survivors_per_side={expected_survivors_per_side:.6} expected_cover_lift_records_per_side={expected_cover_lift_records_per_side:.6} expected_cross_matches={expected_matches:.6} uniform_pair_checks_for_mean_one={uniform_pair_checks_for_mean_one:.6} exact_second_moment={second_moment:.6} proved_match_success_lower={proved_success_lower:.6} proved_informative_success_lower={proved_informative_lower:.6} poisson_success_heuristic={poisson_success_heuristic:.6} proof=pairwise_independent_distinct_pair_sums_and_second_moment assumptions=independent_uniform_tagged_list_points",
        curve.p, curve.q
    );
    println!(
        "window_total rounds_used={rounds_used} failed_rounds={} pair_sums={pair_sums} left_survivors={left_survivors} right_survivors={right_survivors} hash_inserts={hash_inserts} hash_probes={hash_probes} match_checks={match_checks} zero_beta={zero_beta} table_capacity={table_capacity} bucket_capacity={bucket_capacity} setup_root_table_cells={} window_root_table_cells={} window_root_table_writes={} window_x_checks={} rng_draws={} rng_rejections={} point_verifications={point_verifications} recovered_log={recovered:?} verified_by_point_recomputation={} setup_work={setup} window_work={window_work} list_work={list_work} pair_work={pair_work} filter_work={filter_work} verification_work={verification_work} total_work={total} claim=toy_window_birthday_explicit_quadratic_pair_locator",
        rounds_used - usize::from(recovered.is_some()),
        2 * curve.p,
        curve.p,
        curve.p,
        curve.p,
        rng.draws,
        rng.rejections,
        recovered.is_some()
    );
    recovered.is_some()
}
