//! Exact all-shift elliptic Prym point counts via an additive NTT.

use crate::cover::{j_invariant, prym_short_coefficients};
use crate::ec::{Curve, Work, add, inv, mul};

const MOD: u64 = 998_244_353;

#[derive(Default)]
struct NttWork {
    adds: u64,
    muls: u64,
    pow_squares: u64,
    butterflies: u64,
    swaps: u64,
}

fn add_mod(a: u64, b: u64, w: &mut NttWork) -> u64 {
    w.adds += 1;
    let sum = a + b;
    if sum >= MOD { sum - MOD } else { sum }
}

fn sub_mod(a: u64, b: u64, w: &mut NttWork) -> u64 {
    w.adds += 1;
    if a >= b { a - b } else { a + MOD - b }
}

fn mul_mod(a: u64, b: u64, w: &mut NttWork) -> u64 {
    w.muls += 1;
    a * b % MOD
}

fn pow_mod(mut a: u64, mut exponent: u64, w: &mut NttWork) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul_mod(result, a, w);
        }
        a = mul_mod(a, a, w);
        w.pow_squares += 1;
        exponent >>= 1;
    }
    result
}

fn ntt(values: &mut [u64], inverse: bool, w: &mut NttWork) {
    let n = values.len();
    let mut reversed = 0;
    for index in 1..n {
        let mut bit = n >> 1;
        while reversed & bit != 0 {
            reversed ^= bit;
            bit >>= 1;
        }
        reversed ^= bit;
        if index < reversed {
            values.swap(index, reversed);
            w.swaps += 1;
        }
    }
    let mut span = 2;
    while span <= n {
        let exponent = (MOD - 1) / span as u64;
        let root = pow_mod(
            3,
            if inverse {
                MOD - 1 - exponent
            } else {
                exponent
            },
            w,
        );
        for block in (0..n).step_by(span) {
            let mut twiddle = 1;
            for offset in 0..span / 2 {
                let upper = values[block + offset];
                let lower = mul_mod(values[block + offset + span / 2], twiddle, w);
                values[block + offset] = add_mod(upper, lower, w);
                values[block + offset + span / 2] = sub_mod(upper, lower, w);
                twiddle = mul_mod(twiddle, root, w);
                w.butterflies += 1;
            }
        }
        span *= 2;
    }
    if inverse {
        let inverse_n = pow_mod(n as u64, MOD - 2, w);
        for value in values {
            *value = mul_mod(*value, inverse_n, w);
        }
    }
}

fn rhs(x: u64, curve: &Curve, w: &mut Work) -> u64 {
    add(
        add(
            mul(x, mul(x, x, curve.p, w), curve.p, w),
            mul(curve.a, x, curve.p, w),
            curve.p,
            w,
        ),
        curve.b,
        curve.p,
        w,
    )
}

pub fn run(field_p: u64) -> bool {
    if crate::ec::fixture(field_p).is_none() {
        eprintln!("prym-shift-search supports p=211, 1009, or 10009");
        return false;
    }
    let mut setup = Work::default();
    let curve = Curve::certified_fixture(field_p, &mut setup);
    let p = curve.p as usize;
    let n = (2 * p - 1).next_power_of_two();
    assert!(n <= (1 << 23) && 2 * curve.p < MOD);
    let mut character_work = Work::default();
    let mut character = vec![-1_i8; p];
    character[0] = 0;
    for value in 1..curve.p {
        character[mul(value, value, curve.p, &mut character_work) as usize] = 1;
    }
    let cubic: Vec<i8> = (0..curve.p)
        .map(|x| character[rhs(x, &curve, &mut character_work) as usize])
        .collect();
    let encode = |value: i8| match value {
        -1 => MOD - 1,
        0 => 0,
        1 => 1,
        _ => unreachable!(),
    };
    let mut left = vec![0_u64; n];
    let mut right = vec![0_u64; n];
    for position in 0..p {
        left[position] = encode(character[(p - position) % p]);
        right[position] = encode(cubic[position]);
    }
    let mut transform_work = NttWork::default();
    ntt(&mut left, false, &mut transform_work);
    ntt(&mut right, false, &mut transform_work);
    for index in 0..n {
        left[index] = mul_mod(left[index], right[index], &mut transform_work);
    }
    ntt(&mut left, true, &mut transform_work);
    let mut correlations = Vec::with_capacity(p);
    let mut matching = Vec::new();
    let mut excluded_roots = 0_u64;
    let mut correlation_sum = 0_i64;
    let mut minimum = i64::MAX;
    let mut maximum = i64::MIN;
    for shift in 0..p {
        let mut value = left[shift];
        if shift + p < 2 * p - 1 {
            value = add_mod(value, left[shift + p], &mut transform_work);
        }
        let correlation = if value > MOD / 2 {
            value as i64 - MOD as i64
        } else {
            value as i64
        };
        assert!(correlation.unsigned_abs() <= curve.p);
        correlations.push(correlation);
        correlation_sum += correlation;
        minimum = minimum.min(correlation);
        maximum = maximum.max(correlation);
        if cubic[shift] == 0 {
            excluded_roots += 1;
        } else if curve.p as i64 + 2 + correlation == curve.q as i64 {
            matching.push(shift as u64);
        }
    }
    assert_eq!(correlation_sum, 0);
    let mut direct_shifts: Vec<u64> = (0..curve.p.min(4)).collect();
    if let Some(&first) = matching.first() {
        if !direct_shifts.contains(&first) {
            direct_shifts.push(first);
        }
    }
    let direct_checks = direct_shifts.len();
    for shift in direct_shifts {
        let direct: i64 = (0..curve.p)
            .map(|t| {
                i64::from(character[t as usize])
                    * i64::from(cubic[((t + shift) % curve.p) as usize])
            })
            .sum();
        assert_eq!(direct, correlations[shift as usize]);
    }
    let mut geometry_work = Work::default();
    let inverse_three = inv(3, curve.p, &mut geometry_work);
    let inverse_twenty_seven = inv(27, curve.p, &mut geometry_work);
    let source_j = j_invariant(curve.a, curve.b, curve.p, &mut geometry_work);
    let mut matching_j = Vec::with_capacity(matching.len());
    let mut isomorphic_j_shifts = Vec::new();
    for &shift in &matching {
        let f_shift = rhs(shift, &curve, &mut geometry_work);
        let (short_a, short_b) = prym_short_coefficients(
            shift,
            f_shift,
            &curve,
            inverse_three,
            inverse_twenty_seven,
            &mut geometry_work,
        );
        let prym_j = j_invariant(short_a, short_b, curve.p, &mut geometry_work);
        matching_j.push((shift, prym_j));
        if prym_j == source_j {
            isomorphic_j_shifts.push(shift);
        }
    }
    let mut total = setup;
    total += character_work;
    total += geometry_work;
    println!(
        "prym_shift_search p={} q={} shifts_checked={} excluded_singular_shifts={excluded_roots} matching_count={} first_matching_shift={:?} matching_shifts={matching:?} source_j={source_j} matching_j={matching_j:?} isomorphic_j_shifts={isomorphic_j_shifts:?} target_correlation={} minimum_correlation={minimum} maximum_correlation={maximum} correlation_sum={correlation_sum} ntt_modulus={MOD} ntt_size={n} ntt_transforms=3 ntt_cells={} character_cells={} square_table_writes={} cubic_character_evaluations={} direct_checks={direct_checks} direct_terms={} ntt_adds={} ntt_muls={} ntt_pow_squares={} ntt_butterflies={} ntt_bit_swaps={} setup_work={setup} character_work={character_work} geometry_work={geometry_work} total_field_work={total} identity=prym_order_equals_p_plus_2_plus_circular_character_correlation scope=all_shift_structural_search_not_ecdlp_locator",
        curve.p,
        curve.q,
        curve.p,
        matching.len(),
        matching.first(),
        curve.q as i64 - curve.p as i64 - 2,
        2 * n,
        2 * p,
        curve.p - 1,
        curve.p,
        direct_checks * p,
        transform_work.adds,
        transform_work.muls,
        transform_work.pow_squares,
        transform_work.butterflies,
        transform_work.swaps
    );
    true
}
