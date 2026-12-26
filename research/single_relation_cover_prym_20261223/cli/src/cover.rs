//! A charged toy audit of the bielliptic cover v² = u⁶ + a u² + b.
//! Its two elliptic quotients are E: y² = x³ + a x + b and a Prym E'.

use std::collections::HashSet;

use crate::ec::{Affine, Curve, Point, Work, add, inv, mul, pow, sub};

pub(crate) fn curve_rhs(x: u64, curve: &Curve, work: &mut Work) -> u64 {
    add(
        add(
            mul(x, mul(x, x, curve.p, work), curve.p, work),
            mul(curve.a, x, curve.p, work),
            curve.p,
            work,
        ),
        curve.b,
        curve.p,
        work,
    )
}

pub(crate) fn j_invariant(a: u64, b: u64, p: u64, work: &mut Work) -> u64 {
    let four_a_cubed = mul(4, pow(a, 3, p, work), p, work);
    let denominator = add(four_a_cubed, mul(27, pow(b, 2, p, work), p, work), p, work);
    assert_ne!(denominator, 0);
    mul(
        mul(1728, four_a_cubed, p, work),
        inv(denominator, p, work),
        p,
        work,
    )
}

pub(crate) fn prym_short_coefficients(
    shift: u64,
    f_shift: u64,
    curve: &Curve,
    inverse_three: u64,
    inverse_twenty_seven: u64,
    work: &mut Work,
) -> (u64, u64) {
    let p = curve.p;
    let a2 = add(
        mul(3, mul(shift, shift, p, work), p, work),
        curve.a,
        p,
        work,
    );
    let a4 = mul(mul(3, shift, p, work), f_shift, p, work);
    let a6 = mul(f_shift, f_shift, p, work);
    let a2_square = mul(a2, a2, p, work);
    let short_a = sub(a4, mul(a2_square, inverse_three, p, work), p, work);
    let linear_term = mul(mul(a2, a4, p, work), inverse_three, p, work);
    let cubic_term = mul(
        mul(2, mul(a2, a2_square, p, work), p, work),
        inverse_twenty_seven,
        p,
        work,
    );
    let short_b = add(sub(a6, linear_term, p, work), cubic_term, p, work);
    (short_a, short_b)
}

pub fn prym_sweep(field_p: u64, shifts: usize, start: u64) -> bool {
    if crate::ec::fixture(field_p).is_none() || !(1..=8).contains(&shifts) {
        eprintln!("prym-sweep needs p=211, 1009, or 10009 and 1..8 shifts");
        return false;
    }
    let mut setup = Work::default();
    let e = Curve::certified_fixture(field_p, &mut setup);
    let inverse_three = inv(3, e.p, &mut setup);
    let inverse_twenty_seven = inv(27, e.p, &mut setup);
    let j_e = j_invariant(e.a, e.b, e.p, &mut setup);
    if start >= e.p || shifts as u64 > e.p - start {
        eprintln!("shift interval must lie within 0..p");
        return false;
    }
    let mut root_work = Work::default();
    let mut square_roots = vec![0_u8; e.p as usize];
    for y in 0..e.p {
        let square = mul(y, y, e.p, &mut root_work);
        square_roots[square as usize] += 1;
    }
    let mut total = setup;
    total += root_work;
    let mut equal_trace_factors = 0_u64;
    let mut shared_order_factors = 0_u64;
    let mut isomorphic_factors = 0_u64;
    let mut geometry_total = Work::default();
    for shift in start..start + shifts as u64 {
        let mut count_work = Work::default();
        let f_shift = curve_rhs(shift, &e, &mut count_work);
        if f_shift == 0 {
            eprintln!("shift {shift} is a root of the curve cubic");
            return false;
        }
        let mut cover_affine_points = 0_u64;
        for u in 0..e.p {
            let t = mul(u, u, e.p, &mut count_work);
            let x = add(t, shift, e.p, &mut count_work);
            let right = curve_rhs(x, &e, &mut count_work);
            cover_affine_points += u64::from(square_roots[right as usize]);
        }
        let cover_points = cover_affine_points + 2;
        let mut prym_affine_points = 0_u64;
        for t in 0..e.p {
            let x = add(t, shift, e.p, &mut count_work);
            let right = mul(t, curve_rhs(x, &e, &mut count_work), e.p, &mut count_work);
            prym_affine_points += u64::from(square_roots[right as usize]);
        }
        let prym_points = prym_affine_points + 2;
        assert_eq!(cover_points + e.p + 1, e.q + prym_points);
        let e_trace = e.p as i64 + 1 - e.q as i64;
        let prym_trace = e.p as i64 + 1 - prym_points as i64;
        let same_trace = e_trace == prym_trace;
        let shared_prime_order = prym_points % e.q == 0;
        let mut geometry_work = Work::default();
        let (short_a, short_b) = prym_short_coefficients(
            shift,
            f_shift,
            &e,
            inverse_three,
            inverse_twenty_seven,
            &mut geometry_work,
        );
        let j_prym = j_invariant(short_a, short_b, e.p, &mut geometry_work);
        let same_j = j_prym == j_e;
        let short_curve = Curve {
            p: e.p,
            a: short_a,
            b: short_b,
            q: 0,
            g: None,
        };
        let mut short_points = 1_u64;
        for x in 0..e.p {
            short_points +=
                u64::from(square_roots[curve_rhs(x, &short_curve, &mut geometry_work) as usize]);
        }
        assert_eq!(short_points, prym_points);
        let mut scale_checks = 0_u64;
        let mut isomorphic_scale = None;
        if same_j {
            for scale in 1..e.p {
                scale_checks += 1;
                let square = mul(scale, scale, e.p, &mut geometry_work);
                let fourth = mul(square, square, e.p, &mut geometry_work);
                let sixth = mul(fourth, square, e.p, &mut geometry_work);
                if mul(e.a, fourth, e.p, &mut geometry_work) == short_a
                    && mul(e.b, sixth, e.p, &mut geometry_work) == short_b
                {
                    isomorphic_scale = Some(scale);
                    break;
                }
            }
        }
        equal_trace_factors += u64::from(same_trace);
        shared_order_factors += u64::from(shared_prime_order);
        isomorphic_factors += u64::from(isomorphic_scale.is_some());
        total += count_work;
        total += geometry_work;
        geometry_total += geometry_work;
        println!(
            "prym_shift p={} q={} shift={shift} cover_genus=2 prym_dimension=1 cover_affine_points={cover_affine_points} cover_points={cover_points} prym_affine_points={prym_affine_points} prym_points={prym_points} e_trace={e_trace} prym_trace={prym_trace} same_trace={same_trace} shared_prime_order={shared_prime_order} short_a={short_a} short_b={short_b} short_points={short_points} j_e={j_e} j_prym={j_prym} same_j={same_j} isomorphic_scale={isomorphic_scale:?} cover_x_checks={} prym_t_checks={} short_x_checks={} scale_checks={scale_checks} order_mod_checks=1 point_count_identity_verified=true short_point_count_verified=true count_work={count_work} geometry_work={geometry_work} model=double_cover_w_squared_equals_x_minus_shift_and_quartic_prym_v_squared_equals_t_times_f_t_plus_shift",
            e.p, e.q, e.p, e.p, e.p
        );
    }
    println!(
        "prym_sweep_total p={} q={} shift_start={start} shifts={shifts} equal_trace_factors={equal_trace_factors} shared_order_factors={shared_order_factors} isomorphic_factors={isomorphic_factors} root_table_cells={} root_table_writes={} cover_x_checks={} prym_t_checks={} short_x_checks={} order_mod_checks={shifts} setup_work={setup} root_work={root_work} geometry_work={geometry_total} total_work={total} scope=exact_full_field_point_census_not_relation_locator",
        e.p,
        e.q,
        e.p,
        e.p,
        e.p * shifts as u64,
        e.p * shifts as u64,
        e.p * shifts as u64
    );
    true
}

#[derive(Default)]
struct SixCounts {
    placements: u64,
    leaves: u64,
    e_zero: u64,
    prym_zero: u64,
    both_zero: u64,
}

fn visit_six(
    e: &Curve,
    prym: &Curve,
    base: &[(Point, Point)],
    start: usize,
    remaining: usize,
    e_sum: Point,
    prym_sum: Point,
    counts: &mut SixCounts,
    work: &mut Work,
) {
    if remaining == 0 {
        counts.leaves += 1;
        counts.e_zero += u64::from(e_sum.is_none());
        counts.prym_zero += u64::from(prym_sum.is_none());
        counts.both_zero += u64::from(e_sum.is_none() && prym_sum.is_none());
        return;
    }
    for index in start..base.len() {
        for sign in 0..2 {
            counts.placements += 1;
            let e_point = if sign == 0 {
                base[index].0
            } else {
                e.neg(base[index].0)
            };
            let prym_point = if sign == 0 {
                base[index].1
            } else {
                prym.neg(base[index].1)
            };
            visit_six(
                e,
                prym,
                base,
                index + 1,
                remaining - 1,
                e.plus(e_sum, e_point, work),
                prym.plus(prym_sum, prym_point, work),
                counts,
                work,
            );
        }
    }
}

pub fn run(x_bound: u64) -> bool {
    let mut setup = Work::default();
    let e = Curve::certified_toy(&mut setup);
    let p = e.p;
    let inv_three = inv(3, p, &mut setup);
    let inv_twenty_seven = inv(27, p, &mut setup);
    let sixteen_sq = mul(16, 16, p, &mut setup);
    let sixteen_cu = mul(16, sixteen_sq, p, &mut setup);
    let prym_a = sub(0, mul(sixteen_sq, inv_three, p, &mut setup), p, &mut setup);
    let prym_b = add(
        mul(
            mul(2, sixteen_cu, p, &mut setup),
            inv_twenty_seven,
            p,
            &mut setup,
        ),
        mul(65, 65, p, &mut setup),
        p,
        &mut setup,
    );
    let discriminant = add(
        mul(4, pow(prym_a, 3, p, &mut setup), p, &mut setup),
        mul(27, pow(prym_b, 2, p, &mut setup), p, &mut setup),
        p,
        &mut setup,
    );
    assert_ne!(discriminant, 0);
    let mut prym = Curve {
        p,
        a: prym_a,
        b: prym_b,
        q: 0,
        g: None,
    };
    for x in 0..p {
        for y in 0..p {
            if prym.on_curve(Some(Affine { x, y }), &mut setup) {
                prym.q += 1;
            }
        }
    }
    prym.q += 1;

    let mut cover_work = Work::default();
    let mut affine_points = 0_u64;
    let mut singular_checks = 0_u64;
    let mut mapped_points = 0_u64;
    let mut e_images = HashSet::new();
    let mut prym_images = HashSet::new();
    for u in 0..p {
        let u2 = mul(u, u, p, &mut cover_work);
        let u5 = pow(u, 5, p, &mut cover_work);
        let u6 = mul(u5, u, p, &mut cover_work);
        let rhs = add(
            add(u6, mul(16, u2, p, &mut cover_work), p, &mut cover_work),
            65,
            p,
            &mut cover_work,
        );
        let derivative = add(
            mul(6, u5, p, &mut cover_work),
            mul(32, u, p, &mut cover_work),
            p,
            &mut cover_work,
        );
        singular_checks += 1;
        assert!(!(rhs == 0 && derivative == 0));
        for v in 0..p {
            cover_work.point_checks += 1;
            if mul(v, v, p, &mut cover_work) != rhs {
                continue;
            }
            affine_points += 1;
            if u == 0 {
                continue;
            }
            let e_point = Some(Affine { x: u2, y: v });
            assert!(e.on_curve(e_point, &mut cover_work));
            let inverse_u = inv(u, p, &mut cover_work);
            let inverse_u2 = mul(inverse_u, inverse_u, p, &mut cover_work);
            let inverse_u3 = mul(inverse_u2, inverse_u, p, &mut cover_work);
            let prym_point = Some(Affine {
                x: add(
                    mul(65, inverse_u2, p, &mut cover_work),
                    mul(16, inv_three, p, &mut cover_work),
                    p,
                    &mut cover_work,
                ),
                y: mul(
                    mul(65, v, p, &mut cover_work),
                    inverse_u3,
                    p,
                    &mut cover_work,
                ),
            });
            assert!(prym.on_curve(prym_point, &mut cover_work));
            mapped_points += 1;
            e_images.insert(e_point);
            prym_images.insert(prym_point);
        }
    }
    let cover_points = affine_points + 2; // monic sextic has two rational points at infinity.
    assert_eq!(cover_points, e.q + prym.q - (p + 1));

    let mut base_work = Work::default();
    let mut base = Vec::new();
    let mut square_tests = 0_u64;
    for x in 1..x_bound.min(p) {
        let mut root = None;
        for u in 1..p {
            square_tests += 1;
            if mul(u, u, p, &mut base_work) == x {
                root = Some(u);
                break;
            }
        }
        let Some(u) = root else {
            continue;
        };
        let mut y_choice = None;
        for y in 1..p {
            if e.on_curve(Some(Affine { x, y }), &mut base_work) {
                y_choice = Some(y);
                break;
            }
        }
        let Some(y) = y_choice else {
            continue;
        };
        let inverse_u = inv(u, p, &mut base_work);
        let inverse_u2 = mul(inverse_u, inverse_u, p, &mut base_work);
        let inverse_u3 = mul(inverse_u2, inverse_u, p, &mut base_work);
        let e_point = Some(Affine { x, y });
        let prym_point = Some(Affine {
            x: add(
                mul(65, inverse_u2, p, &mut base_work),
                mul(16, inv_three, p, &mut base_work),
                p,
                &mut base_work,
            ),
            y: mul(mul(65, y, p, &mut base_work), inverse_u3, p, &mut base_work),
        });
        assert!(prym.on_curve(prym_point, &mut base_work));
        base.push((e_point, prym_point));
    }
    let mut six_work = Work::default();
    let mut counts = SixCounts::default();
    if base.len() >= 6 {
        visit_six(
            &e,
            &prym,
            &base,
            0,
            6,
            None,
            None,
            &mut counts,
            &mut six_work,
        );
    }
    let mut total = setup;
    total += cover_work;
    total += base_work;
    total += six_work;
    println!(
        "cover_geometry p={p} e_order={} prym_order={} prym_short_a={prym_a} prym_short_b={prym_b} cover_affine_points={affine_points} cover_total_points={cover_points} point_count_identity_verified=true singular_checks={singular_checks} mapped_affine_points={mapped_points} image_hash_probes={} image_hash_inserts={} e_image_hash_capacity={} prym_image_hash_capacity={} distinct_e_images={} distinct_prym_images={} cover_work={cover_work} setup_work={setup} model=v_squared_equals_u_six_plus_16u_squared_plus_65",
        e.q,
        prym.q,
        2 * mapped_points,
        e_images.len() + prym_images.len(),
        e_images.capacity(),
        prym_images.capacity(),
        e_images.len(),
        prym_images.len()
    );
    println!(
        "cover_six x_bound={x_bound} lifted_signed_columns={} square_tests={square_tests} placements={} leaves={} e_zero={} prym_zero={} both_zero={} base_work={base_work} six_work={six_work} total_work={total} claim=toy_cover_audit_not_sub_square_root",
        base.len(),
        counts.placements,
        counts.leaves,
        counts.e_zero,
        counts.prym_zero,
        counts.both_zero
    );
    true
}
