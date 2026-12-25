//! Charged F_p and F_{p²} point census for dimension-two Prym factors.

use crate::ec::{Curve, Work, add, mul, pow, sub};

#[derive(Clone, Copy)]
struct Fp2 {
    a: u64,
    b: u64,
}

fn index(value: Fp2, p: usize) -> usize {
    value.a as usize + p * value.b as usize
}

fn plus(left: Fp2, right: Fp2, p: u64, work: &mut Work) -> Fp2 {
    Fp2 {
        a: add(left.a, right.a, p, work),
        b: add(left.b, right.b, p, work),
    }
}

fn times(
    left: Fp2,
    right: Fp2,
    p: u64,
    nonsquare: u64,
    work: &mut Work,
    fp2_muls: &mut u64,
) -> Fp2 {
    *fp2_muls += 1;
    let ac = mul(left.a, right.a, p, work);
    let bd = mul(left.b, right.b, p, work);
    let real = add(ac, mul(bd, nonsquare, p, work), p, work);
    let imag = add(
        mul(left.a, right.b, p, work),
        mul(left.b, right.a, p, work),
        p,
        work,
    );
    Fp2 { a: real, b: imag }
}

fn rhs_one(x: u64, curve: &Curve, work: &mut Work) -> u64 {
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

fn rhs_two(x: Fp2, curve: &Curve, nonsquare: u64, work: &mut Work, fp2_muls: &mut u64) -> Fp2 {
    let square = times(x, x, curve.p, nonsquare, work, fp2_muls);
    let cube = times(square, x, curve.p, nonsquare, work, fp2_muls);
    let ax = Fp2 {
        a: mul(curve.a, x.a, curve.p, work),
        b: mul(curve.a, x.b, curve.p, work),
    };
    plus(
        plus(cube, ax, curve.p, work),
        Fp2 { a: curve.b, b: 0 },
        curve.p,
        work,
    )
}

pub fn run(field_p: u64, shifts: usize) -> bool {
    if !matches!(field_p, 211 | 1009) || shifts < 2 || shifts > if field_p == 211 { 8 } else { 4 } {
        eprintln!("prym-surface-audit needs p=211 with 2..8 shifts or p=1009 with 2..4 shifts");
        return false;
    }
    let mut setup = Work::default();
    let curve = Curve::certified_fixture(field_p, &mut setup);
    for shift in 0..shifts as u64 {
        if rhs_one(shift, &curve, &mut setup) == 0 {
            eprintln!("shift {shift} is a root of the curve cubic");
            return false;
        }
    }
    let mut nonsquare_tests = 0_u64;
    let nonsquare = (2..curve.p)
        .find(|&candidate| {
            nonsquare_tests += 1;
            pow(candidate, (curve.p - 1) / 2, curve.p, &mut setup) == curve.p - 1
        })
        .expect("odd prime field has a nonsquare");
    let p = curve.p as usize;
    let field_size = p * p;
    let mut root_work = Work::default();
    let mut fp2_muls = 0_u64;
    let mut square_roots_one = vec![0_u8; p];
    for y in 0..curve.p {
        let square = mul(y, y, curve.p, &mut root_work);
        square_roots_one[square as usize] += 1;
    }
    let mut square_roots_two = vec![0_u8; field_size];
    for b in 0..curve.p {
        for a in 0..curve.p {
            let square = times(
                Fp2 { a, b },
                Fp2 { a, b },
                curve.p,
                nonsquare,
                &mut root_work,
                &mut fp2_muls,
            );
            square_roots_two[index(square, p)] += 1;
        }
    }
    let mut base_work = Work::default();
    let mut f_count_one = vec![0_u8; p];
    for x in 0..curve.p {
        f_count_one[x as usize] = square_roots_one[rhs_one(x, &curve, &mut base_work) as usize];
    }
    assert_eq!(
        f_count_one
            .iter()
            .map(|&count| u64::from(count))
            .sum::<u64>()
            + 1,
        curve.q
    );
    let mut f_count_two = vec![0_u8; field_size];
    for b in 0..curve.p {
        for a in 0..curve.p {
            let x = Fp2 { a, b };
            let right = rhs_two(x, &curve, nonsquare, &mut base_work, &mut fp2_muls);
            f_count_two[index(x, p)] = square_roots_two[index(right, p)];
        }
    }
    let e_two = f_count_two
        .iter()
        .map(|&count| u64::from(count))
        .sum::<u64>()
        + 1;
    let e_trace = curve.p as i128 + 1 - curve.q as i128;
    assert_eq!(
        e_two as i128,
        curve.p as i128 * curve.p as i128 + 1 - (e_trace * e_trace - 2 * curve.p as i128)
    );
    let mut total = setup;
    total += root_work;
    total += base_work;
    let mut pair_count = 0_u64;
    let mut e_factors = 0_u64;
    let mut q_divisible = 0_u64;
    let mut pair_work = Work::default();
    for first in 0..shifts as u64 {
        for second in first + 1..shifts as u64 {
            pair_count += 1;
            let mut current_work = Work::default();
            let mut cover_one = 2_u64; // Two rational points above E's infinity.
            for x in 0..curve.p {
                let g = mul(
                    sub(x, first, curve.p, &mut current_work),
                    sub(x, second, curve.p, &mut current_work),
                    curve.p,
                    &mut current_work,
                );
                cover_one +=
                    u64::from(f_count_one[x as usize]) * u64::from(square_roots_one[g as usize]);
            }
            let mut cover_two = 2_u64;
            for b in 0..curve.p {
                for a in 0..curve.p {
                    let x = Fp2 { a, b };
                    let left = Fp2 {
                        a: sub(a, first, curve.p, &mut current_work),
                        b,
                    };
                    let right = Fp2 {
                        a: sub(a, second, curve.p, &mut current_work),
                        b,
                    };
                    let g = times(
                        left,
                        right,
                        curve.p,
                        nonsquare,
                        &mut current_work,
                        &mut fp2_muls,
                    );
                    cover_two += u64::from(f_count_two[index(x, p)])
                        * u64::from(square_roots_two[index(g, p)]);
                }
            }
            let trace_one = curve.q as i128 - cover_one as i128;
            let trace_two = e_two as i128 - cover_two as i128;
            let double_a2 = trace_one * trace_one - trace_two;
            assert_eq!(double_a2 % 2, 0);
            let a2 = double_a2 / 2;
            let prym_order =
                curve.p as i128 * curve.p as i128 + 1 - (curve.p as i128 + 1) * trace_one + a2;
            assert!(prym_order > 0);
            let other_trace = trace_one - e_trace;
            let e_factor = a2 == 2 * curve.p as i128 + e_trace * other_trace;
            let divisible_by_q = prym_order % curve.q as i128 == 0;
            e_factors += u64::from(e_factor);
            q_divisible += u64::from(divisible_by_q);
            pair_work += current_work;
            println!(
                "prym_surface_pair p={} q={} shifts=[{first},{second}] cover_genus=3 prym_dimension=2 cover_points_fp={cover_one} cover_points_fp2={cover_two} e_points_fp={} e_points_fp2={e_two} prym_trace_fp={trace_one} prym_trace_fp2={trace_two} prym_a2={a2} prym_order_fp={prym_order} e_factor={e_factor} prym_order_divisible_by_q={divisible_by_q} fp_x_checks={} fp2_x_checks={field_size} fp2_muls={field_size} order_mod_checks=1 pair_work={current_work} scope=full_extension_field_census_not_locator",
                curve.p, curve.q, curve.q, curve.p
            );
        }
    }
    total += pair_work;
    println!(
        "prym_surface_total p={} q={} shifts={shifts} pairs={pair_count} e_factor_pairs={e_factors} q_divisible_pairs={q_divisible} nonsquare={nonsquare} nonsquare_tests={nonsquare_tests} root_table_cells={} root_table_writes={} f_count_cells={} f_count_writes={} fp2_muls={fp2_muls} fp_x_checks={} fp2_x_checks={} setup_work={setup} root_work={root_work} base_work={base_work} pair_work={pair_work} total_work={total} theorem=degree_four_prym_weil_polynomial_from_fp_and_fp2_counts scope=exact_quadratic_extension_census_not_sub_square_root",
        curve.p,
        curve.q,
        p + field_size,
        p + field_size,
        p + field_size,
        p + field_size,
        p * pair_count as usize,
        field_size * pair_count as usize
    );
    true
}
