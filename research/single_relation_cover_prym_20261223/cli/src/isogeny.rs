//! Exact degree-three isogeny neighbor audit for a split Prym cover.

use std::collections::HashMap;

use crate::cover::{curve_rhs, j_invariant, prym_short_coefficients};
use crate::ec::{Affine, Curve, Point, Work, add, inv, mul, pow, sub};
use crate::{Rng, Tagged, random_tagged};

fn velu_three(
    point: Point,
    root: u64,
    tangent: u64,
    kernel_y_squared: u64,
    source: &Curve,
    target: &Curve,
    work: &mut Work,
) -> Point {
    let p = point?;
    if p.x == root {
        return None;
    }
    let modulus = source.p;
    let inverse = inv(sub(p.x, root, modulus, work), modulus, work);
    let inverse_squared = mul(inverse, inverse, modulus, work);
    let inverse_cubed = mul(inverse_squared, inverse, modulus, work);
    let x_image = add(
        add(
            p.x,
            mul(mul(2, tangent, modulus, work), inverse, modulus, work),
            modulus,
            work,
        ),
        mul(
            mul(4, kernel_y_squared, modulus, work),
            inverse_squared,
            modulus,
            work,
        ),
        modulus,
        work,
    );
    let derivative = sub(
        sub(
            1,
            mul(
                mul(2, tangent, modulus, work),
                inverse_squared,
                modulus,
                work,
            ),
            modulus,
            work,
        ),
        mul(
            mul(8, kernel_y_squared, modulus, work),
            inverse_cubed,
            modulus,
            work,
        ),
        modulus,
        work,
    );
    let image = Some(Affine {
        x: x_image,
        y: mul(p.y, derivative, modulus, work),
    });
    assert!(target.on_curve(image, work));
    image
}

fn pullback_numerator(
    x: u64,
    kernel_x: u64,
    tangent: u64,
    kernel_y_squared: u64,
    scale_squared: u64,
    prym_shift: u64,
    modulus: u64,
    work: &mut Work,
) -> u64 {
    let delta = sub(x, kernel_x, modulus, work);
    let delta_squared = mul(delta, delta, modulus, work);
    let inside = add(
        add(
            mul(x, delta_squared, modulus, work),
            mul(mul(2, tangent, modulus, work), delta, modulus, work),
            modulus,
            work,
        ),
        mul(4, kernel_y_squared, modulus, work),
        modulus,
        work,
    );
    sub(
        mul(scale_squared, inside, modulus, work),
        mul(prym_shift, delta_squared, modulus, work),
        modulus,
        work,
    )
}

fn quadratic_character_from_roots(value: u64, square_roots: &[u8]) -> i8 {
    match square_roots[value as usize] {
        0 => -1,
        1 => 0,
        2 => 1,
        _ => unreachable!(),
    }
}

fn pullback_coefficients(
    kernel_x: u64,
    tangent: u64,
    kernel_y_squared: u64,
    scale_squared: u64,
    prym_shift: u64,
    p: u64,
    work: &mut Work,
) -> [u64; 4] {
    let root_squared = mul(kernel_x, kernel_x, p, work);
    let c3 = scale_squared;
    let c2 = sub(
        0,
        add(
            mul(scale_squared, mul(2, kernel_x, p, work), p, work),
            prym_shift,
            p,
            work,
        ),
        p,
        work,
    );
    let c1 = add(
        mul(
            scale_squared,
            add(root_squared, mul(2, tangent, p, work), p, work),
            p,
            work,
        ),
        mul(mul(2, kernel_x, p, work), prym_shift, p, work),
        p,
        work,
    );
    let c0 = sub(
        mul(
            scale_squared,
            sub(
                mul(4, kernel_y_squared, p, work),
                mul(mul(2, tangent, p, work), kernel_x, p, work),
                p,
                work,
            ),
            p,
            work,
        ),
        mul(prym_shift, root_squared, p, work),
        p,
        work,
    );
    [c3, c2, c1, c0]
}

#[derive(Clone, Copy)]
struct FilterSpec {
    twist: u64,
    coefficients: [u64; 4],
    audit_work: Work,
}

pub fn run(field_p: u64, shift: u64) -> bool {
    run_with_filter(field_p, shift).0
}

fn run_with_filter(field_p: u64, shift: u64) -> (bool, Option<FilterSpec>) {
    if crate::ec::fixture(field_p).is_none() {
        eprintln!("isogeny3-audit supports p=211, 1009, or 10009");
        return (false, None);
    }
    let mut setup = Work::default();
    let source = Curve::certified_fixture(field_p, &mut setup);
    if shift >= source.p {
        eprintln!("shift must be smaller than p");
        return (false, None);
    }
    let f_shift = curve_rhs(shift, &source, &mut setup);
    if f_shift == 0 {
        eprintln!("shift is a root of the curve cubic");
        return (false, None);
    }
    let inverse_three = inv(3, source.p, &mut setup);
    let inverse_twenty_seven = inv(27, source.p, &mut setup);
    let (prym_a, prym_b) = prym_short_coefficients(
        shift,
        f_shift,
        &source,
        inverse_three,
        inverse_twenty_seven,
        &mut setup,
    );
    let prym = Curve {
        p: source.p,
        a: prym_a,
        b: prym_b,
        q: 0,
        g: None,
    };
    let source_j = j_invariant(source.a, source.b, source.p, &mut setup);
    let prym_j = j_invariant(prym_a, prym_b, source.p, &mut setup);
    let mut root_work = Work::default();
    let mut square_roots = vec![0_u8; source.p as usize];
    for y in 0..source.p {
        let square = mul(y, y, source.p, &mut root_work);
        square_roots[square as usize] += 1;
    }
    let mut prym_order = 1_u64;
    for x in 0..source.p {
        prym_order += u64::from(square_roots[curve_rhs(x, &prym, &mut root_work) as usize]);
    }
    let mut search_work = Work::default();
    let source_a_squared = mul(source.a, source.a, source.p, &mut search_work);
    let mut division_roots = Vec::new();
    let mut neighbor_j = Vec::new();
    let mut matching_roots = Vec::new();
    let mut matched_scales = Vec::new();
    let mut target_x_checks = 0_u64;
    let mut scale_checks = 0_u64;
    let mut map_checks = 0_u64;
    let mut full_map_checks = 0_u64;
    let mut full_map_work = Work::default();
    let mut pullback_checks = 0_u64;
    let mut pullback_selected = 0_u64;
    let mut undefined_quartic_t = 0_u64;
    let mut pullback_cubic_roots = 0_u64;
    let mut pullback_root_values = Vec::new();
    let mut pullback_coefficients_output = None;
    let mut pullback_quadratic_discriminant = None;
    let mut pullback_quadratic_character = None;
    let mut pullback_work = Work::default();
    let mut fiber_product_work = Work::default();
    let mut fiber_product_x_checks = 0_u64;
    let mut filter = None;
    for root in 0..source.p {
        let p = source.p;
        let square = mul(root, root, p, &mut search_work);
        let fourth = mul(square, square, p, &mut search_work);
        let division = sub(
            add(
                add(
                    mul(3, fourth, p, &mut search_work),
                    mul(
                        mul(6, source.a, p, &mut search_work),
                        square,
                        p,
                        &mut search_work,
                    ),
                    p,
                    &mut search_work,
                ),
                mul(
                    mul(12, source.b, p, &mut search_work),
                    root,
                    p,
                    &mut search_work,
                ),
                p,
                &mut search_work,
            ),
            source_a_squared,
            p,
            &mut search_work,
        );
        if division != 0 {
            continue;
        }
        division_roots.push(root);
        let tangent = add(
            mul(3, square, p, &mut search_work),
            source.a,
            p,
            &mut search_work,
        );
        let cube = mul(square, root, p, &mut search_work);
        let velu_sum = add(
            add(
                mul(5, cube, p, &mut search_work),
                mul(
                    mul(3, source.a, p, &mut search_work),
                    root,
                    p,
                    &mut search_work,
                ),
                p,
                &mut search_work,
            ),
            mul(2, source.b, p, &mut search_work),
            p,
            &mut search_work,
        );
        let target_a = sub(
            source.a,
            mul(10, tangent, p, &mut search_work),
            p,
            &mut search_work,
        );
        let target_b = sub(
            source.b,
            mul(14, velu_sum, p, &mut search_work),
            p,
            &mut search_work,
        );
        let target = Curve {
            p,
            a: target_a,
            b: target_b,
            q: 0,
            g: None,
        };
        let j = j_invariant(target_a, target_b, p, &mut search_work);
        neighbor_j.push(j);
        let mut target_order = 1_u64;
        for x in 0..p {
            target_x_checks += 1;
            target_order +=
                u64::from(square_roots[curve_rhs(x, &target, &mut search_work) as usize]);
        }
        assert_eq!(target_order, source.q);
        if j != prym_j {
            continue;
        }
        matching_roots.push(root);
        let mut found_scale = None;
        for scale in 1..p {
            scale_checks += 1;
            let square = mul(scale, scale, p, &mut search_work);
            let fourth = mul(square, square, p, &mut search_work);
            let sixth = mul(fourth, square, p, &mut search_work);
            if mul(target_a, fourth, p, &mut search_work) == prym_a
                && mul(target_b, sixth, p, &mut search_work) == prym_b
            {
                found_scale = Some(scale);
                break;
            }
        }
        if let Some(scale) = found_scale {
            matched_scales.push((root, scale));
            let kernel_y_squared = curve_rhs(root, &source, &mut search_work);
            let base = source.g;
            let double = source.plus(base, base, &mut search_work);
            let image = velu_three(
                base,
                root,
                tangent,
                kernel_y_squared,
                &source,
                &target,
                &mut search_work,
            );
            let double_image = velu_three(
                double,
                root,
                tangent,
                kernel_y_squared,
                &source,
                &target,
                &mut search_work,
            );
            assert_eq!(target.plus(image, image, &mut search_work), double_image);
            map_checks += 2;
            let image = image.expect("generator does not lie in degree-three kernel");
            let scale_squared = mul(scale, scale, p, &mut search_work);
            let scale_cubed = mul(scale_squared, scale, p, &mut search_work);
            let quadratic_coefficient = add(
                mul(
                    3,
                    mul(shift, shift, p, &mut pullback_work),
                    p,
                    &mut pullback_work,
                ),
                source.a,
                p,
                &mut pullback_work,
            );
            let prym_shift = mul(quadratic_coefficient, inverse_three, p, &mut pullback_work);
            let scaled = Some(Affine {
                x: mul(scale_squared, image.x, p, &mut search_work),
                y: mul(scale_cubed, image.y, p, &mut search_work),
            });
            assert!(prym.on_curve(scaled, &mut search_work));
            map_checks += 1;
            let mut source_point = None;
            let mut expected_image = None;
            for _ in 0..source.q {
                let image = velu_three(
                    source_point,
                    root,
                    tangent,
                    kernel_y_squared,
                    &source,
                    &target,
                    &mut full_map_work,
                );
                let scaled_image = image.map(|point| Affine {
                    x: mul(scale_squared, point.x, p, &mut full_map_work),
                    y: mul(scale_cubed, point.y, p, &mut full_map_work),
                });
                assert!(prym.on_curve(scaled_image, &mut full_map_work));
                assert_eq!(scaled_image, expected_image);
                full_map_checks += 1;
                if let (Some(source_affine), Some(prym_affine)) = (source_point, scaled_image) {
                    let delta = sub(source_affine.x, root, p, &mut pullback_work);
                    let delta_squared = mul(delta, delta, p, &mut pullback_work);
                    let numerator = pullback_numerator(
                        source_affine.x,
                        root,
                        tangent,
                        kernel_y_squared,
                        scale_squared,
                        prym_shift,
                        p,
                        &mut pullback_work,
                    );
                    let u = sub(prym_affine.x, prym_shift, p, &mut pullback_work);
                    assert_eq!(mul(u, delta_squared, p, &mut pullback_work), numerator);
                    pullback_checks += 1;
                    if u == 0 {
                        undefined_quartic_t += 1;
                    } else {
                        let quartic_t = mul(
                            f_shift,
                            inv(u, p, &mut pullback_work),
                            p,
                            &mut pullback_work,
                        );
                        let polynomial_character = quadratic_character_from_roots(
                            mul(f_shift, numerator, p, &mut pullback_work),
                            &square_roots,
                        );
                        let lift_character =
                            quadratic_character_from_roots(quartic_t, &square_roots);
                        assert_eq!(polynomial_character, lift_character);
                        pullback_selected += u64::from(lift_character == 1);
                    }
                }
                source_point = source.plus(source_point, source.g, &mut full_map_work);
                expected_image = prym.plus(expected_image, scaled, &mut full_map_work);
            }
            assert_eq!(source_point, None);
            assert_eq!(expected_image, None);
            let coefficients = pullback_coefficients(
                root,
                tangent,
                kernel_y_squared,
                scale_squared,
                prym_shift,
                p,
                &mut pullback_work,
            );
            pullback_coefficients_output = Some(coefficients);
            if filter.is_none() {
                filter = Some(FilterSpec {
                    twist: f_shift,
                    coefficients,
                    audit_work: Work::default(),
                });
            }
            for x in 0..p {
                let numerator = pullback_numerator(
                    x,
                    root,
                    tangent,
                    kernel_y_squared,
                    scale_squared,
                    prym_shift,
                    p,
                    &mut pullback_work,
                );
                let horner = add(
                    mul(
                        add(
                            mul(
                                add(
                                    mul(coefficients[0], x, p, &mut pullback_work),
                                    coefficients[1],
                                    p,
                                    &mut pullback_work,
                                ),
                                x,
                                p,
                                &mut pullback_work,
                            ),
                            coefficients[2],
                            p,
                            &mut pullback_work,
                        ),
                        x,
                        p,
                        &mut pullback_work,
                    ),
                    coefficients[3],
                    p,
                    &mut pullback_work,
                );
                assert_eq!(numerator, horner);
                if numerator == 0 {
                    pullback_cubic_roots += 1;
                    pullback_root_values.push(x);
                }
            }
            if pullback_root_values.len() == 1 {
                let zero = pullback_root_values[0];
                let quadratic_linear = add(
                    coefficients[1],
                    mul(coefficients[0], zero, p, &mut pullback_work),
                    p,
                    &mut pullback_work,
                );
                let quadratic_constant = add(
                    coefficients[2],
                    mul(quadratic_linear, zero, p, &mut pullback_work),
                    p,
                    &mut pullback_work,
                );
                assert_eq!(
                    add(
                        coefficients[3],
                        mul(quadratic_constant, zero, p, &mut pullback_work),
                        p,
                        &mut pullback_work
                    ),
                    0
                );
                let discriminant = sub(
                    mul(quadratic_linear, quadratic_linear, p, &mut pullback_work),
                    mul(
                        mul(4, coefficients[0], p, &mut pullback_work),
                        quadratic_constant,
                        p,
                        &mut pullback_work,
                    ),
                    p,
                    &mut pullback_work,
                );
                pullback_quadratic_discriminant = Some(discriminant);
                pullback_quadratic_character =
                    Some(quadratic_character_from_roots(discriminant, &square_roots));
            }
            // D: y^2=f(x), z^2=f(c)N(x). The factor f(c) is essential:
            // it is the quadratic twist selected by the quartic lift.
            // Count D and its three quotients, including infinity.
            let pullback_leading = mul(f_shift, coefficients[0], p, &mut fiber_product_work);
            let mut source_points = 1_u64;
            let mut pullback_curve_points = 1_u64;
            let mut product_points = u64::from(square_roots[pullback_leading as usize]);
            let mut fiber_product_points = u64::from(square_roots[pullback_leading as usize]);
            let mut common_roots = 0_u64;
            for x in 0..p {
                let f = curve_rhs(x, &source, &mut fiber_product_work);
                let n = pullback_numerator(
                    x,
                    root,
                    tangent,
                    kernel_y_squared,
                    scale_squared,
                    prym_shift,
                    p,
                    &mut fiber_product_work,
                );
                let pulled_n = mul(f_shift, n, p, &mut fiber_product_work);
                let fn_product = mul(f, pulled_n, p, &mut fiber_product_work);
                let f_fibers = u64::from(square_roots[f as usize]);
                let n_fibers = u64::from(square_roots[pulled_n as usize]);
                source_points += f_fibers;
                pullback_curve_points += n_fibers;
                product_points += u64::from(square_roots[fn_product as usize]);
                fiber_product_points += f_fibers * n_fibers;
                common_roots += u64::from(f == 0 && pulled_n == 0);
                fiber_product_x_checks += 1;
            }
            assert_eq!(source_points, source.q);
            assert_eq!(
                fiber_product_points + 2 * (p + 1),
                source_points + pullback_curve_points + product_points
            );
            assert_eq!(prym_order, source.q);
            assert_eq!(fiber_product_points, source.q + prym_order - (p + 1));
            let source_trace = p as i128 + 1 - source_points as i128;
            let pullback_curve_trace = p as i128 + 1 - pullback_curve_points as i128;
            let product_trace = p as i128 + 1 - product_points as i128;
            assert_eq!(product_trace, source_trace - pullback_curve_trace);
            println!(
                "isogeny3_fiber_product p={p} shift={shift} cover_twist={f_shift} cover_twist_character={} source_points={source_points} pullback_curve_points={pullback_curve_points} product_curve_points={product_points} fiber_product_points={fiber_product_points} source_trace={source_trace} pullback_curve_trace={pullback_curve_trace} product_trace={product_trace} twist_partner_trace={} common_rational_roots={common_roots} numerator_root_count={pullback_cubic_roots} numerator_quadratic_character={pullback_quadratic_character:?} x_checks={fiber_product_x_checks} integer_fiber_muls={fiber_product_x_checks} character_table_reads={} point_count_identity=true cover_base_change_identity=true trace_factor_identity=true work={fiber_product_work}",
                quadratic_character_from_roots(f_shift, &square_roots),
                -pullback_curve_trace,
                3 * fiber_product_x_checks + 2
            );
            println!(
                "isogeny3_map p={} q={} shift={shift} kernel_x={root} kernel_y_squared={kernel_y_squared} tangent={tangent} target_a={target_a} target_b={target_b} prym_a={prym_a} prym_b={prym_b} prym_scale={scale} prym_quadratic_shift={prym_shift} full_map_checks={} pullback_checks={pullback_checks} pullback_selected={pullback_selected} undefined_quartic_t={undefined_quartic_t} pullback_cubic_roots={pullback_cubic_roots} pullback_root_values={pullback_root_values:?} pullback_coefficients={pullback_coefficients_output:?} pullback_quadratic_discriminant={pullback_quadratic_discriminant:?} pullback_quadratic_character={pullback_quadratic_character:?} pullback_field_x_checks={} formula=x_image_x_plus_2t_over_x_minus_r_plus_4s2_over_x_minus_r_squared_y_image_y_times_derivative verified_on_all_rational_group_points=true full_map_work={full_map_work} pullback_work={pullback_work}",
                source.p, source.q, source.q, source.p
            );
        }
    }
    let mut total = setup;
    total += root_work;
    total += search_work;
    total += full_map_work;
    total += pullback_work;
    total += fiber_product_work;
    if let Some(ref mut spec) = filter {
        spec.audit_work = total;
    }
    println!(
        "isogeny3_audit p={} q={} shift={shift} source_j={source_j} prym_j={prym_j} prym_short_a={prym_a} prym_short_b={prym_b} prym_order={prym_order} equal_order={} division_roots={division_roots:?} neighbor_j={neighbor_j:?} matching_roots={matching_roots:?} matched_scales={matched_scales:?} root_table_cells={} root_table_writes={} division_root_tests={} target_x_checks={target_x_checks} prym_x_checks={} scale_checks={scale_checks} map_checks={map_checks} full_map_checks={full_map_checks} pullback_checks={pullback_checks} pullback_selected={pullback_selected} undefined_quartic_t={undefined_quartic_t} pullback_cubic_roots={pullback_cubic_roots} pullback_coefficients={pullback_coefficients_output:?} pullback_root_values={pullback_root_values:?} pullback_quadratic_character={pullback_quadratic_character:?} fiber_product_x_checks={fiber_product_x_checks} setup_work={setup} root_work={root_work} search_work={search_work} full_map_work={full_map_work} pullback_work={pullback_work} fiber_product_work={fiber_product_work} total_work={total} claim=exact_degree_three_neighbor_audit_not_general_isogeny_search_or_ecdlp_locator",
        source.p,
        source.q,
        prym_order == source.q,
        source.p,
        source.p,
        source.p,
        source.p
    );
    (true, filter)
}

fn cubic_value(coefficients: [u64; 4], x: u64, p: u64, work: &mut Work) -> u64 {
    let mut value = coefficients[0];
    for coefficient in &coefficients[1..] {
        value = add(mul(value, x, p, work), *coefficient, p, work);
    }
    value
}

pub fn overlap(field_p: u64, first_shift: u64, second_shift: u64) -> bool {
    let (first_ok, first) = run_with_filter(field_p, first_shift);
    if !first_ok {
        return false;
    }
    let (second_ok, second) = run_with_filter(field_p, second_shift);
    if !second_ok {
        return false;
    }
    let (Some(first), Some(second)) = (first, second) else {
        eprintln!("both shifts need an explicit rational degree-three Prym map");
        return false;
    };
    let mut work = Work::default();
    let source = Curve::certified_fast_fixture(field_p, &mut work);
    let p = source.p;
    let mut square_roots = vec![0_u8; p as usize];
    for y in 0..p {
        let square = mul(y, y, p, &mut work);
        square_roots[square as usize] += 1;
    }
    // Indices 0, 1, 2 denote nonsquare, zero, and square.
    let mut counts = [[0_u64; 3]; 3];
    for x in 0..p {
        let f = curve_rhs(x, &source, &mut work);
        let weight = u64::from(square_roots[f as usize]);
        let first_value = mul(
            first.twist,
            cubic_value(first.coefficients, x, p, &mut work),
            p,
            &mut work,
        );
        let second_value = mul(
            second.twist,
            cubic_value(second.coefficients, x, p, &mut work),
            p,
            &mut work,
        );
        let first_class = (quadratic_character_from_roots(first_value, &square_roots) + 1) as usize;
        let second_class =
            (quadratic_character_from_roots(second_value, &square_roots) + 1) as usize;
        counts[first_class][second_class] += weight;
    }
    let affine_points: u64 = counts.iter().flatten().sum();
    assert_eq!(affine_points, source.q - 1);
    let first_selected: u64 = counts[2].iter().sum();
    let second_selected: u64 = counts.iter().map(|row| row[2]).sum();
    let both_selected = counts[2][2];
    let independent_expected =
        first_selected as f64 * second_selected as f64 / affine_points as f64;
    let mut total = first.audit_work;
    total += second.audit_work;
    total += work;
    println!(
        "isogeny3_filter_overlap p={p} q={} shifts=[{first_shift},{second_shift}] classes_minus_zero_plus={counts:?} affine_points={affine_points} first_selected={first_selected} second_selected={second_selected} both_selected={both_selected} independent_expected={independent_expected:.3} x_checks={p} root_table_cells={p} root_table_writes={p} character_table_reads={} overlap_work={work} full_total_work={total} scope=full_field_filter_census_not_pair_reporter",
        source.q,
        3 * p
    );
    true
}

#[derive(Clone, Copy)]
struct LinearFilter {
    twist: u64,
    slope: u64,
    intercept: u64,
}

fn isomorphic_filter(
    source: &Curve,
    shift: u64,
    square_roots: &[u8],
    work: &mut Work,
) -> Option<LinearFilter> {
    let p = source.p;
    if shift >= p {
        return None;
    }
    let twist = curve_rhs(shift, source, work);
    if twist == 0 {
        return None;
    }
    let inverse_three = inv(3, p, work);
    let inverse_twenty_seven = inv(27, p, work);
    let (prym_a, prym_b) = prym_short_coefficients(
        shift,
        twist,
        source,
        inverse_three,
        inverse_twenty_seven,
        work,
    );
    let prym = Curve {
        p,
        a: prym_a,
        b: prym_b,
        q: 0,
        g: None,
    };
    let mut order = 1_u64;
    for x in 0..p {
        order += u64::from(square_roots[curve_rhs(x, &prym, work) as usize]);
    }
    if order != source.q {
        return None;
    }
    let quadratic_coefficient = add(
        mul(3, mul(shift, shift, p, work), p, work),
        source.a,
        p,
        work,
    );
    let prym_shift = mul(quadratic_coefficient, inverse_three, p, work);
    for scale in 1..p {
        let square = mul(scale, scale, p, work);
        let fourth = mul(square, square, p, work);
        let sixth = mul(fourth, square, p, work);
        if mul(source.a, fourth, p, work) == prym_a && mul(source.b, sixth, p, work) == prym_b {
            let intercept = sub(0, prym_shift, p, work);
            println!(
                "isogeny_filter_linear p={p} shift={shift} prym_order={order} scale={scale} slope={square} intercept={intercept} twist={twist} scale_tests={scale} prym_x_checks={p} work={work}"
            );
            return Some(LinearFilter {
                twist,
                slope: square,
                intercept,
            });
        }
    }
    None
}

struct FamilyContext {
    source: Curve,
    square_roots: Vec<u8>,
    cubics: [FilterSpec; 2],
    linears: [LinearFilter; 2],
    selected_points: u64,
    work: Work,
}

fn family_with_filters(field_p: u64, shifts: [u64; 4]) -> Option<FamilyContext> {
    let (first_ok, first) = run_with_filter(field_p, shifts[0]);
    let (second_ok, second) = run_with_filter(field_p, shifts[1]);
    if !first_ok || !second_ok {
        return None;
    }
    let (Some(first), Some(second)) = (first, second) else {
        eprintln!("first two shifts need rational degree-three Prym maps");
        return None;
    };
    let mut work = Work::default();
    let source = Curve::certified_fast_fixture(field_p, &mut work);
    let p = source.p;
    let mut square_roots = vec![0_u8; p as usize];
    for y in 0..p {
        let square = mul(y, y, p, &mut work);
        square_roots[square as usize] += 1;
    }
    let Some(third) = isomorphic_filter(&source, shifts[2], &square_roots, &mut work) else {
        eprintln!("third shift needs an isomorphic Prym curve");
        return None;
    };
    let Some(fourth) = isomorphic_filter(&source, shifts[3], &square_roots, &mut work) else {
        eprintln!("fourth shift needs an isomorphic Prym curve");
        return None;
    };
    let mut mask_counts = [0_u64; 16];
    for x in 0..p {
        let f = curve_rhs(x, &source, &mut work);
        let cubics = [first, second];
        let linears = [third, fourth];
        let mut mask = 0_usize;
        for (i, filter) in cubics.iter().enumerate() {
            let value = mul(
                filter.twist,
                cubic_value(filter.coefficients, x, p, &mut work),
                p,
                &mut work,
            );
            mask |= usize::from(square_roots[value as usize] == 2) << i;
        }
        for (i, filter) in linears.iter().enumerate() {
            let linear = add(
                mul(filter.slope, x, p, &mut work),
                filter.intercept,
                p,
                &mut work,
            );
            let value = mul(filter.twist, linear, p, &mut work);
            mask |= usize::from(square_roots[value as usize] == 2) << (i + 2);
        }
        mask_counts[mask] += u64::from(square_roots[f as usize]);
    }
    assert_eq!(mask_counts.iter().sum::<u64>(), source.q - 1);
    let mut marginal = [0_u64; 4];
    let mut prefix = [0_u64; 4];
    for (mask, count) in mask_counts.iter().enumerate() {
        for i in 0..4 {
            if mask & (1 << i) != 0 {
                marginal[i] += count;
            }
            if mask & ((1 << (i + 1)) - 1) == (1 << (i + 1)) - 1 {
                prefix[i] += count;
            }
        }
    }
    let expected = marginal
        .iter()
        .fold((source.q - 1) as f64, |value, &count| {
            value * count as f64 / (source.q - 1) as f64
        });
    let mut polys = vec![vec![source.b, source.a, 0, 1]];
    polys.push(first.coefficients.into_iter().rev().collect());
    polys.push(second.coefficients.into_iter().rev().collect());
    polys.push(vec![third.intercept, third.slope]);
    polys.push(vec![fourth.intercept, fourth.slope]);
    let total_degree: usize = polys[1..].iter().map(|poly| poly.len() - 1).sum();
    let mut independence_work = Work::default();
    let (independent, gcd_checks, poly_divisions) =
        crate::shift_algebra::squarefree_coprime(&polys, p, &mut independence_work);
    let weil_center = (source.q - 1) as f64 / 16.0;
    let weil_error =
        (total_degree as f64 + 1.0 - 1.0 / 16.0) * (p as f64).sqrt() + 2.0 * total_degree as f64;
    if independent {
        assert!((prefix[3] as f64 - weil_center).abs() <= weil_error);
    }
    println!(
        "isogeny_filter_weil p={p} shifts={shifts:?} factor_degrees=[3,3,1,1] total_degree={total_degree} squarefree_pairwise_coprime={independent} gcd_checks={gcd_checks} polynomial_divisions={poly_divisions} expected_center={weil_center:.3} error_bound={weil_error:.3} observed_points={} theorem_applies={independent} independence_work={independence_work} scope=character_sum_bound_not_pair_reporter",
        prefix[3]
    );
    work += independence_work;
    let mut full_setup = first.audit_work;
    full_setup += second.audit_work;
    full_setup += work;
    println!(
        "isogeny_filter_family p={p} q={} shifts={shifts:?} mask_counts={mask_counts:?} marginal_selected={marginal:?} prefix_selected={prefix:?} four_way_selected={} independent_expected={expected:.3} affine_points={} x_checks={p} linear_prym_x_checks={} root_table_cells={p} root_table_writes={p} character_table_reads={} family_local_work={work} full_setup_work={full_setup} scope=full_field_four_filter_census_not_pair_reporter",
        source.q,
        prefix[3],
        source.q - 1,
        2 * p,
        7 * p
    );
    Some(FamilyContext {
        source,
        square_roots,
        cubics: [first, second],
        linears: [third, fourth],
        selected_points: prefix[3],
        work: full_setup,
    })
}

pub fn family(field_p: u64, shifts: [u64; 4]) -> bool {
    family_with_filters(field_p, shifts).is_some()
}

struct FastFamily {
    source: Curve,
    cubics: [FilterSpec; 2],
    linears: [LinearFilter; 2],
    shifts: [u64; 4],
    center: f64,
    error: f64,
    work: Work,
}

fn fast_family(field_p: u64) -> Option<FastFamily> {
    let discovered = crate::shift_algebra::discover_neighbor_family(field_p)?;
    let mut setup = Work::default();
    let source = Curve::certified_fast_fixture(field_p, &mut setup);
    let p = source.p;
    let inverse_three = inv(3, p, &mut setup);
    let mut cubics = [FilterSpec {
        twist: 0,
        coefficients: [0; 4],
        audit_work: Work::default(),
    }; 2];
    for (i, &(shift, scale, kernel_x)) in discovered.cubic_maps.iter().enumerate() {
        let twist = curve_rhs(shift, &source, &mut setup);
        let kernel_y_squared = curve_rhs(kernel_x, &source, &mut setup);
        let tangent = add(
            mul(3, mul(kernel_x, kernel_x, p, &mut setup), p, &mut setup),
            source.a,
            p,
            &mut setup,
        );
        let scale_squared = mul(scale, scale, p, &mut setup);
        let a2 = add(
            mul(3, mul(shift, shift, p, &mut setup), p, &mut setup),
            source.a,
            p,
            &mut setup,
        );
        let m = mul(a2, inverse_three, p, &mut setup);
        let coefficients = pullback_coefficients(
            kernel_x,
            tangent,
            kernel_y_squared,
            scale_squared,
            m,
            p,
            &mut setup,
        );
        cubics[i] = FilterSpec {
            twist,
            coefficients,
            audit_work: Work::default(),
        };
    }
    let mut linears = [LinearFilter {
        twist: 0,
        slope: 0,
        intercept: 0,
    }; 2];
    for (i, &(shift, scale)) in discovered.linear_maps.iter().enumerate() {
        let twist = curve_rhs(shift, &source, &mut setup);
        let slope = mul(scale, scale, p, &mut setup);
        let a2 = add(
            mul(3, mul(shift, shift, p, &mut setup), p, &mut setup),
            source.a,
            p,
            &mut setup,
        );
        let m = mul(a2, inverse_three, p, &mut setup);
        linears[i] = LinearFilter {
            twist,
            slope,
            intercept: sub(0, m, p, &mut setup),
        };
    }
    let polynomials = vec![
        vec![source.b, source.a, 0, 1],
        cubics[0].coefficients.into_iter().rev().collect(),
        cubics[1].coefficients.into_iter().rev().collect(),
        vec![linears[0].intercept, linears[0].slope],
        vec![linears[1].intercept, linears[1].slope],
    ];
    let (independent, gcd_checks, divisions) =
        crate::shift_algebra::squarefree_coprime(&polynomials, p, &mut setup);
    if !independent {
        eprintln!("fast pullback factors are not squarefree and pairwise coprime");
        return None;
    }
    let center = (source.q - 1) as f64 / 16.0;
    let error = (8.0 + 1.0 - 1.0 / 16.0) * (p as f64).sqrt() + 16.0;
    let mut total = discovered.work;
    total += setup;
    println!(
        "isogeny_filter_fast_setup p={p} q={} shifts={:?} cubic_coefficients={:?} cubic_twists={:?} linear_coefficients={:?} linear_twists={:?} gcd_checks={gcd_checks} polynomial_divisions={divisions} squarefree_pairwise_coprime=true density_center={center:.3} density_error_bound={error:.3} source_certified_by_hasse=true field_x_scans=0 discovery_work={} setup_work={setup} total_work={total} scope=polylog_fixed_degree_setup_not_pair_reporter",
        source.q,
        discovered.shifts,
        [cubics[0].coefficients, cubics[1].coefficients],
        [cubics[0].twist, cubics[1].twist],
        [
            (linears[0].slope, linears[0].intercept),
            (linears[1].slope, linears[1].intercept)
        ],
        [linears[0].twist, linears[1].twist],
        discovered.work
    );
    Some(FastFamily {
        source,
        cubics,
        linears,
        shifts: discovered.shifts,
        center,
        error,
        work: total,
    })
}

pub fn prepare_fast(field_p: u64) -> bool {
    fast_family(field_p).is_some()
}

pub(crate) fn fast_polynomial_filters(field_p: u64) -> Option<(Vec<(Vec<u64>, u64)>, Work)> {
    let family = fast_family(field_p)?;
    let source = family.source;
    let filters = vec![
        (vec![source.b, source.a, 0, 1], 1),
        (
            family.cubics[0].coefficients.into_iter().rev().collect(),
            family.cubics[0].twist,
        ),
        (
            family.cubics[1].coefficients.into_iter().rev().collect(),
            family.cubics[1].twist,
        ),
        (
            vec![family.linears[0].intercept, family.linears[0].slope],
            family.linears[0].twist,
        ),
        (
            vec![family.linears[1].intercept, family.linears[1].slope],
            family.linears[1].twist,
        ),
    ];
    Some((filters, family.work))
}

pub fn filter_rank_audit(field_p: u64, length: usize, seed: u64) -> bool {
    let Some(fast) = fast_family(field_p) else {
        return false;
    };
    let curve = fast.source;
    let mut challenge_work = Work::default();
    let challenge = curve.scalar(77, curve.g, &mut challenge_work);
    let mut rng = Rng::new(seed);
    let mut list_work = Work::default();
    let left: Vec<_> = (0..length)
        .map(|_| random_tagged(&curve, challenge, &mut rng, &mut list_work))
        .collect();
    let right: Vec<_> = (0..length)
        .map(|_| random_tagged(&curve, challenge, &mut rng, &mut list_work))
        .collect();
    let mut character_matrices = vec![vec![vec![0_u64; length]; length]; 4];
    let mut indicator = vec![vec![0_u64; length]; length];
    let mut pair_work = Work::default();
    let mut character_work = Work::default();
    let mut filter_hits = 0_u64;
    let mut zero_sums = 0_u64;
    let mut zero_characters = 0_u64;
    let mut character_tests = 0_u64;
    for (i, a) in left.iter().enumerate() {
        for (j, b) in right.iter().enumerate() {
            let Some(sum) = curve.plus(a.point, b.point, &mut pair_work) else {
                zero_sums += 1;
                continue;
            };
            let mut accepted = true;
            for (index, filter) in fast.cubics.iter().enumerate() {
                let value = mul(
                    filter.twist,
                    cubic_value(filter.coefficients, sum.x, curve.p, &mut character_work),
                    curve.p,
                    &mut character_work,
                );
                let character = if value == 0 {
                    zero_characters += 1;
                    0
                } else {
                    pow(value, (curve.p - 1) / 2, curve.p, &mut character_work)
                };
                character_tests += 1;
                character_matrices[index][i][j] = character;
                accepted &= character == 1;
            }
            for (index, filter) in fast.linears.iter().enumerate() {
                let linear = add(
                    mul(filter.slope, sum.x, curve.p, &mut character_work),
                    filter.intercept,
                    curve.p,
                    &mut character_work,
                );
                let value = mul(filter.twist, linear, curve.p, &mut character_work);
                let character = if value == 0 {
                    zero_characters += 1;
                    0
                } else {
                    pow(value, (curve.p - 1) / 2, curve.p, &mut character_work)
                };
                character_tests += 1;
                character_matrices[index + 2][i][j] = character;
                accepted &= character == 1;
            }
            indicator[i][j] = u64::from(accepted);
            filter_hits += indicator[i][j];
        }
    }
    let mut ranks = Vec::new();
    let mut pivot_checks = 0_u64;
    let mut row_eliminations = 0_u64;
    let mut cloned_cells = 0_u64;
    let mut rank_work = Work::default();
    for matrix in character_matrices.iter().chain(std::iter::once(&indicator)) {
        let (value, pivots, eliminations, cells, work) =
            crate::addition::audited_rank(matrix, curve.p);
        ranks.push(value);
        pivot_checks += pivots;
        row_eliminations += eliminations;
        cloned_cells += cells;
        rank_work += work;
    }
    let mut total = fast.work;
    total += challenge_work;
    total += list_work;
    total += pair_work;
    total += character_work;
    total += rank_work;
    println!(
        "isogeny_filter_rank p={} q={} length={length} seed={seed} shifts={:?} pair_sums={} filter_hits={filter_hits} zero_sums={zero_sums} zero_characters={zero_characters} character_tests={character_tests} character_ranks={:?} indicator_rank={} matrix_cells={} cloned_cells={cloned_cells} pivot_checks={pivot_checks} row_eliminations={row_eliminations} rng_draws={} rng_rejections={} setup_work={} challenge_work={challenge_work} list_work={list_work} pair_work={pair_work} character_work={character_work} rank_work={rank_work} total_work={total} scope=explicit_pair_matrix_rank_diagnostic_not_reporter",
        curve.p,
        curve.q,
        fast.shifts,
        length * length,
        &ranks[..4],
        ranks[4],
        5 * length * length,
        rng.draws,
        rng.rejections,
        fast.work
    );
    true
}

pub fn filter_rank_extended(field_p: u64, length: usize, seed: u64, filter_count: usize) -> bool {
    if field_p != 10009
        || ![4, 5, 8, 11].contains(&filter_count)
        || !(2..=32).contains(&length)
        || seed == 0
    {
        eprintln!("extended rank audit needs p=10009, length 2..32, and filters 4|5|8|11");
        return false;
    }
    let Some((base, setup_work)) = fast_polynomial_filters(field_p) else {
        return false;
    };
    let Some(extra) = crate::shift_algebra::extra_fixture_filters(field_p) else {
        return false;
    };
    let mut filters: Vec<(Vec<u64>, u64)> = base.into_iter().skip(1).collect();
    filters.extend(
        extra
            .iter()
            .take(filter_count - 4)
            .map(|(_, poly, twist)| (poly.clone(), *twist)),
    );
    let mut work = Work::default();
    let curve = Curve::certified_fast_fixture(field_p, &mut work);
    let mut polys = vec![vec![curve.b, curve.a, 0, 1]];
    polys.extend(filters.iter().map(|(poly, _)| poly.clone()));
    let (independent, gcd_checks, poly_divisions) =
        crate::shift_algebra::squarefree_coprime(&polys, curve.p, &mut work);
    assert!(independent);
    let mut challenge_work = Work::default();
    let challenge = curve.scalar(77, curve.g, &mut challenge_work);
    let mut rng = Rng::new(seed);
    let mut list_work = Work::default();
    let left: Vec<_> = (0..length)
        .map(|_| random_tagged(&curve, challenge, &mut rng, &mut list_work))
        .collect();
    let right: Vec<_> = (0..length)
        .map(|_| random_tagged(&curve, challenge, &mut rng, &mut list_work))
        .collect();
    let prefixes: Vec<usize> = [4, 5, 8, 11]
        .into_iter()
        .filter(|&count| count <= filter_count)
        .collect();
    let mut character_matrices = vec![vec![vec![0_u64; length]; length]; filter_count];
    let mut indicators = vec![vec![vec![0_u64; length]; length]; prefixes.len()];
    let mut hits = vec![0_u64; prefixes.len()];
    let mut pair_work = Work::default();
    let mut character_work = Work::default();
    let mut zero_sums = 0_u64;
    let mut zero_characters = 0_u64;
    for (i, a) in left.iter().enumerate() {
        for (j, b) in right.iter().enumerate() {
            let Some(sum) = curve.plus(a.point, b.point, &mut pair_work) else {
                zero_sums += 1;
                continue;
            };
            let mut passes = true;
            for (index, (poly, twist)) in filters.iter().enumerate() {
                let value = poly.iter().rev().fold(0_u64, |acc, &coefficient| {
                    add(
                        mul(acc, sum.x, curve.p, &mut character_work),
                        coefficient,
                        curve.p,
                        &mut character_work,
                    )
                });
                let twisted = mul(value, *twist, curve.p, &mut character_work);
                let character = if twisted == 0 {
                    zero_characters += 1;
                    0
                } else {
                    pow(twisted, (curve.p - 1) / 2, curve.p, &mut character_work)
                };
                character_matrices[index][i][j] = character;
                passes &= character == 1;
                if let Some(prefix) = prefixes.iter().position(|&count| count == index + 1) {
                    indicators[prefix][i][j] = u64::from(passes);
                    hits[prefix] += u64::from(passes);
                }
            }
        }
    }
    let mut character_ranks = Vec::new();
    let mut indicator_ranks = Vec::new();
    let mut pivot_checks = 0_u64;
    let mut row_eliminations = 0_u64;
    let mut cloned_cells = 0_u64;
    let mut rank_work = Work::default();
    for (index, matrix) in character_matrices
        .iter()
        .chain(indicators.iter())
        .enumerate()
    {
        let (rank, pivots, eliminations, cells, charged) =
            crate::addition::audited_rank(matrix, curve.p);
        if index < filter_count {
            character_ranks.push(rank);
        } else {
            indicator_ranks.push(rank);
        }
        pivot_checks += pivots;
        row_eliminations += eliminations;
        cloned_cells += cells;
        rank_work += charged;
    }
    let mut total = setup_work;
    total += work;
    total += challenge_work;
    total += list_work;
    total += pair_work;
    total += character_work;
    total += rank_work;
    println!(
        "isogeny_filter_rank_extended p={} q={} length={length} seed={seed} filters={filter_count} prefix_sizes={prefixes:?} prefix_hits={hits:?} character_ranks={character_ranks:?} indicator_ranks={indicator_ranks:?} zero_sums={zero_sums} zero_characters={zero_characters} character_tests={} independent={independent} gcd_checks={gcd_checks} poly_divisions={poly_divisions} matrix_cells={} cloned_cells={cloned_cells} pivot_checks={pivot_checks} row_eliminations={row_eliminations} rng_draws={} rng_rejections={} setup_work={setup_work} independence_work={work} challenge_work={challenge_work} list_work={list_work} pair_work={pair_work} character_work={character_work} rank_work={rank_work} total_work={total} scope=explicit_pair_matrix_rank_diagnostic_not_reporter",
        curve.p,
        curve.q,
        filter_count * (length * length - zero_sums as usize),
        (filter_count + prefixes.len()) * length * length,
        rng.draws,
        rng.rejections
    );
    true
}

pub fn birthday_fast(field_p: u64, length: usize, round_cap: usize, seed: u64) -> bool {
    let Some(fast) = fast_family(field_p) else {
        return false;
    };
    let family = FamilyContext {
        source: fast.source,
        square_roots: Vec::new(),
        cubics: fast.cubics,
        linears: fast.linears,
        selected_points: 0,
        work: fast.work,
    };
    birthday_core(
        family,
        fast.shifts,
        length,
        round_cap,
        seed,
        Work::default(),
        true,
        false,
        Some((fast.center, fast.error)),
    )
}

fn tagged_progression(
    start: Tagged,
    step: Tagged,
    length: usize,
    curve: &Curve,
    work: &mut Work,
) -> Vec<Tagged> {
    let mut result = Vec::with_capacity(length);
    let mut current = start;
    for _ in 0..length {
        result.push(current);
        current = Tagged {
            point: curve.plus(current.point, step.point, work),
            alpha: add(current.alpha, step.alpha, curve.q, work),
            beta: add(current.beta, step.beta, curve.q, work),
        };
    }
    result
}

pub fn progression_reporter(
    field_p: u64,
    length: usize,
    round_cap: usize,
    seed: u64,
    step_ratio: usize,
) -> bool {
    let Some(fast) = fast_family(field_p) else {
        return false;
    };
    let family = FamilyContext {
        source: fast.source,
        square_roots: Vec::new(),
        cubics: fast.cubics,
        linears: fast.linears,
        selected_points: 0,
        work: fast.work,
    };
    let curve = family.source;
    let classes_per_side = (step_ratio + 1) * (length - 1) + 1;
    if step_ratio == 0 || step_ratio > length || classes_per_side as u64 >= curve.q {
        eprintln!("step ratio must be 1..length and pair support must fit below q");
        return false;
    }
    let mut challenge_work = Work::default();
    let challenge = curve.scalar(77, curve.g, &mut challenge_work);
    let mut rng = Rng::new(seed);
    let mut list_work = Work::default();
    let mut pair_work = Work::default();
    let mut filter_work = Work::default();
    let mut verify_work = Work::default();
    let mut rounds_used = 0_usize;
    let mut class_checks = 0_u64;
    let mut filter_tests = 0_u64;
    let mut left_survivors = 0_u64;
    let mut right_survivors = 0_u64;
    let mut match_checks = 0_u64;
    let mut zero_beta = 0_u64;
    let mut zero_step_rejections = 0_u64;
    let mut table_capacity = 0_u64;
    let mut recovered = None;
    for round in 1..=round_cap {
        rounds_used = round;
        let starts: [Tagged; 4] =
            std::array::from_fn(|_| random_tagged(&curve, challenge, &mut rng, &mut list_work));
        let steps: [Tagged; 2] = std::array::from_fn(|_| {
            loop {
                let candidate = random_tagged(&curve, challenge, &mut rng, &mut list_work);
                if candidate.point.is_some() {
                    break candidate;
                }
                zero_step_rejections += 1;
            }
        });
        let scaled_steps: [Tagged; 2] = std::array::from_fn(|i| Tagged {
            point: curve.scalar(step_ratio as u64, steps[i].point, &mut list_work),
            alpha: mul(step_ratio as u64, steps[i].alpha, curve.q, &mut list_work),
            beta: mul(step_ratio as u64, steps[i].beta, curve.q, &mut list_work),
        });
        let list_steps = [steps[0], scaled_steps[0], steps[1], scaled_steps[1]];
        let lists: [Vec<Tagged>; 4] = std::array::from_fn(|i| {
            tagged_progression(starts[i], list_steps[i], length, &curve, &mut list_work)
        });
        let mut table: HashMap<Point, (usize, usize)> = HashMap::new();
        for sum_index in 0..classes_per_side {
            let j = (sum_index / step_ratio).min(length - 1);
            let i = sum_index - step_ratio * j;
            assert!(i < length);
            let point = curve.plus(lists[0][i].point, lists[1][j].point, &mut pair_work);
            class_checks += 1;
            if family_accepts(point, &family, &mut filter_work, &mut filter_tests) {
                left_survivors += 1;
                assert!(table.insert(point, (i, j)).is_none());
            }
        }
        'right: for sum_index in 0..classes_per_side {
            let j = (sum_index / step_ratio).min(length - 1);
            let i = sum_index - step_ratio * j;
            assert!(i < length);
            let point = curve.plus(lists[2][i].point, lists[3][j].point, &mut pair_work);
            class_checks += 1;
            if !family_accepts(point, &family, &mut filter_work, &mut filter_tests) {
                continue;
            }
            right_survivors += 1;
            if let Some(&(li, lj)) = table.get(&curve.neg(point)) {
                match_checks += 1;
                let picks = [lists[0][li], lists[1][lj], lists[2][i], lists[3][j]];
                let mut point_sum = None;
                let mut alpha = 0;
                let mut beta = 0;
                for pick in picks {
                    point_sum = curve.plus(point_sum, pick.point, &mut verify_work);
                    alpha = add(alpha, pick.alpha, curve.q, &mut verify_work);
                    beta = add(beta, pick.beta, curve.q, &mut verify_work);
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
                        inv(beta, curve.q, &mut verify_work),
                        curve.q,
                        &mut verify_work,
                    ),
                    curve.q,
                    &mut verify_work,
                );
                assert_eq!(
                    curve.scalar(candidate, curve.g, &mut verify_work),
                    challenge
                );
                recovered = Some(candidate);
                break 'right;
            }
        }
        table_capacity += table.capacity() as u64;
        if recovered.is_some() {
            break;
        }
    }
    let mut total = family.work;
    total += challenge_work;
    total += list_work;
    total += pair_work;
    total += filter_work;
    total += verify_work;
    let distinct_pair_fraction = classes_per_side as f64 / (length * length) as f64;
    let expected_matches_center =
        (classes_per_side * classes_per_side) as f64 * fast.center / (curve.q as f64).powi(2);
    let selected_upper = ((fast.center + fast.error).ceil() as u64).min(curve.q - 1);
    let proved_success_upper = ((classes_per_side * classes_per_side) as f64
        * selected_upper as f64
        / (curve.q as f64).powi(2))
    .min(1.0);
    let proved_expected_rounds_lower = 1.0 / proved_success_upper;
    println!(
        "isogeny_progression_model p={} q={} length={length} step_ratio={step_ratio} raw_pairs_per_side={} distinct_sums_per_side={classes_per_side} distinct_pair_fraction={distinct_pair_fraction:.6} filter_density_center={:.3} expected_cross_matches_center={expected_matches_center:.9} density_error_bound={:.3} certified_selected_upper={selected_upper} proved_per_round_success_upper={proved_success_upper:.9} proved_expected_rounds_lower={proved_expected_rounds_lower:.3} assumption=independent_random_progression_starts_and_steps proof=first_moment_plus_markov",
        curve.p,
        curve.q,
        length * length,
        fast.center,
        fast.error
    );
    println!(
        "isogeny_progression_total rounds_used={rounds_used} failed_rounds={} class_checks={class_checks} filter_tests={filter_tests} left_survivors={left_survivors} right_survivors={right_survivors} match_checks={match_checks} zero_beta={zero_beta} zero_step_rejections={zero_step_rejections} table_capacity={table_capacity} rng_draws={} rng_rejections={} recovered_log={recovered:?} setup_work={} challenge_work={challenge_work} list_work={list_work} pair_work={pair_work} filter_work={filter_work} verify_work={verify_work} total_work={total} claim=linear_time_pair_support_with_collapsed_entropy_not_cube_root_solver",
        rounds_used - usize::from(recovered.is_some()),
        rng.draws,
        rng.rejections,
        family.work
    );
    recovered.is_some()
}

fn filter_square(value: u64, family: &FamilyContext, work: &mut Work) -> bool {
    if family.square_roots.is_empty() {
        value != 0 && pow(value, (family.source.p - 1) / 2, family.source.p, work) == 1
    } else {
        family.square_roots[value as usize] == 2
    }
}

fn family_accepts(point: Point, family: &FamilyContext, work: &mut Work, tests: &mut u64) -> bool {
    let Some(point) = point else {
        return false;
    };
    let p = family.source.p;
    for filter in family.cubics {
        let value = mul(
            filter.twist,
            cubic_value(filter.coefficients, point.x, p, work),
            p,
            work,
        );
        *tests += 1;
        if !filter_square(value, family, work) {
            return false;
        }
    }
    for filter in family.linears {
        let linear = add(
            mul(filter.slope, point.x, p, work),
            filter.intercept,
            p,
            work,
        );
        let value = mul(filter.twist, linear, p, work);
        *tests += 1;
        if !filter_square(value, family, work) {
            return false;
        }
    }
    true
}

pub fn birthday(
    field_p: u64,
    shifts: [u64; 4],
    length: usize,
    round_cap: usize,
    seed: u64,
) -> bool {
    birthday_with_discovery(
        field_p,
        shifts,
        length,
        round_cap,
        seed,
        Work::default(),
        false,
    )
}

pub fn birthday_discovered(field_p: u64, length: usize, round_cap: usize, seed: u64) -> bool {
    let Some(discovered) = crate::shift_algebra::discover_neighbor_family(field_p) else {
        return false;
    };
    birthday_with_discovery(
        field_p,
        discovered.shifts,
        length,
        round_cap,
        seed,
        discovered.work,
        true,
    )
}

fn birthday_with_discovery(
    field_p: u64,
    shifts: [u64; 4],
    length: usize,
    round_cap: usize,
    seed: u64,
    discovery_work: Work,
    discovery_included: bool,
) -> bool {
    let Some(family) = family_with_filters(field_p, shifts) else {
        return false;
    };
    birthday_core(
        family,
        shifts,
        length,
        round_cap,
        seed,
        discovery_work,
        discovery_included,
        true,
        None,
    )
}

fn birthday_core(
    family: FamilyContext,
    shifts: [u64; 4],
    length: usize,
    round_cap: usize,
    seed: u64,
    discovery_work: Work,
    discovery_included: bool,
    audits_included: bool,
    density_bound: Option<(f64, f64)>,
) -> bool {
    let curve = family.source;
    let mut challenge_work = Work::default();
    let challenge = curve.scalar(77, curve.g, &mut challenge_work);
    let mut rng = Rng::new(seed);
    let mut list_work = Work::default();
    let mut pair_work = Work::default();
    let mut filter_work = Work::default();
    let mut verification_work = Work::default();
    let mut pair_sums = 0_u64;
    let mut filter_tests = 0_u64;
    let mut left_survivors = 0_u64;
    let mut right_survivors = 0_u64;
    let mut hash_inserts = 0_u64;
    let mut hash_probes = 0_u64;
    let mut match_checks = 0_u64;
    let mut zero_beta = 0_u64;
    let mut table_capacity = 0_u64;
    let mut bucket_capacity = 0_u64;
    let mut rounds_used = 0_usize;
    let mut recovered = None;
    for round in 1..=round_cap {
        rounds_used = round;
        let lists: [Vec<Tagged>; 4] = std::array::from_fn(|_| {
            (0..length)
                .map(|_| random_tagged(&curve, challenge, &mut rng, &mut list_work))
                .collect()
        });
        let mut table: HashMap<Point, Vec<[usize; 2]>> = HashMap::new();
        for (i, left) in lists[0].iter().enumerate() {
            for (j, right) in lists[1].iter().enumerate() {
                pair_sums += 1;
                let sum = curve.plus(left.point, right.point, &mut pair_work);
                if family_accepts(sum, &family, &mut filter_work, &mut filter_tests) {
                    left_survivors += 1;
                    hash_inserts += 1;
                    table.entry(sum).or_default().push([i, j]);
                }
            }
        }
        'right: for right1 in &lists[2] {
            for right2 in &lists[3] {
                pair_sums += 1;
                let sum = curve.plus(right1.point, right2.point, &mut pair_work);
                if !family_accepts(sum, &family, &mut filter_work, &mut filter_tests) {
                    continue;
                }
                right_survivors += 1;
                hash_probes += 1;
                if let Some(candidates) = table.get(&curve.neg(sum)) {
                    for &[i, j] in candidates {
                        match_checks += 1;
                        let picks = [lists[0][i], lists[1][j], *right1, *right2];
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
    let mut total = discovery_work;
    total += family.work;
    total += challenge_work;
    total += list_work;
    total += pair_work;
    total += filter_work;
    total += verification_work;
    if let Some((center, error)) = density_bound {
        println!(
            "isogeny_filter_birthday_model p={} q={} shifts={shifts:?} length={length} selected_points=unknown density_center={center:.3} density_error_bound={error:.3} proved_informative_success_lower=unavailable_on_this_fixture requirement=fast_pair_reporter_missing",
            curve.p, curve.q
        );
    } else {
        let model = crate::window::moments(length, family.selected_points, curve.q);
        println!(
            "isogeny_filter_birthday_model p={} q={} shifts={shifts:?} length={length} selected_points={} expected_survivors_per_side={:.6} expected_matches={:.6} proved_informative_success_lower={:.6} explicit_pair_checks_for_mean_one={:.6} requirement=fast_pair_reporter_missing",
            curve.p,
            curve.q,
            family.selected_points,
            model.survivors,
            model.matches,
            model.informative_lower,
            model.uniform_pair_checks_for_mean_one
        );
    }
    println!(
        "isogeny_filter_birthday_total rounds_used={rounds_used} failed_rounds={} pair_sums={pair_sums} filter_tests={filter_tests} left_survivors={left_survivors} right_survivors={right_survivors} hash_inserts={hash_inserts} hash_probes={hash_probes} match_checks={match_checks} zero_beta={zero_beta} table_capacity={table_capacity} bucket_capacity={bucket_capacity} rng_draws={} rng_rejections={} recovered_log={recovered:?} discovery_work={discovery_work} full_family_setup_work={} challenge_work={challenge_work} list_work={list_work} pair_work={pair_work} filter_work={filter_work} verification_work={verification_work} birthday_total_work={total} includes_two_isogeny_audits={audits_included} shift_discovery_included={discovery_included} claim=toy_explicit_quadratic_pair_locator",
        rounds_used - usize::from(recovered.is_some()),
        rng.draws,
        rng.rejections,
        family.work
    );
    recovered.is_some()
}
