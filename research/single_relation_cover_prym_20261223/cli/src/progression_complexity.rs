//! Linear-complexity diagnostic for Prym characters on an elliptic progression.

use crate::Rng;
use crate::ec::{Curve, Work, add, inv, mul, pow, sub};

fn evaluate(poly: &[u64], x: u64, p: u64, work: &mut Work) -> u64 {
    poly.iter().rev().fold(0, |acc, &coefficient| {
        add(mul(acc, x, p, work), coefficient, p, work)
    })
}

fn berlekamp_massey(sequence: &[u64], p: u64, work: &mut Work) -> usize {
    let (mut current, mut previous) = (vec![1], vec![1]);
    let (mut order, mut gap, mut last) = (0_usize, 1_usize, 1_u64);
    for n in 0..sequence.len() {
        let mut discrepancy = sequence[n];
        for i in 1..=order {
            discrepancy = add(
                discrepancy,
                mul(*current.get(i).unwrap_or(&0), sequence[n - i], p, work),
                p,
                work,
            );
        }
        if discrepancy == 0 {
            gap += 1;
            continue;
        }
        let saved = current.clone();
        let factor = mul(discrepancy, inv(last, p, work), p, work);
        current.resize(current.len().max(previous.len() + gap), 0);
        for (i, &coefficient) in previous.iter().enumerate() {
            current[i + gap] = sub(current[i + gap], mul(factor, coefficient, p, work), p, work);
        }
        if 2 * order <= n {
            order = n + 1 - order;
            previous = saved;
            last = discrepancy;
            gap = 1;
        } else {
            gap += 1;
        }
    }
    for n in order..sequence.len() {
        let residual = (1..=order).fold(sequence[n], |acc, i| {
            add(
                acc,
                mul(*current.get(i).unwrap_or(&0), sequence[n - i], p, work),
                p,
                work,
            )
        });
        assert_eq!(residual, 0);
    }
    order
}

pub fn run(p: u64, length: usize, seed: u64, filter_count: usize) -> bool {
    if p != 10009
        || !(64..=2048).contains(&length)
        || seed == 0
        || ![4, 5, 8, 11].contains(&filter_count)
    {
        eprintln!(
            "progression complexity needs p=10009, length 64..2048, seed nonzero, filters 4|5|8|11"
        );
        return false;
    }
    let Some((base, setup_work)) = crate::isogeny::fast_polynomial_filters(p) else {
        return false;
    };
    let Some(extra) = crate::shift_algebra::extra_fixture_filters(p) else {
        return false;
    };
    let mut filters: Vec<(Vec<u64>, u64)> = base.into_iter().skip(1).collect();
    filters.extend(
        extra
            .iter()
            .take(filter_count - 4)
            .map(|(_, poly, twist)| (poly.clone(), *twist)),
    );
    let mut orbit_work = Work::default();
    let curve = Curve::certified_fast_fixture(p, &mut orbit_work);
    let mut rng = Rng::new(seed);
    let start = rng.below(curve.q - 1) + 1;
    let mut point = curve.scalar(start, curve.g, &mut orbit_work);
    let mut characters = vec![vec![0_u64; length]; filter_count];
    let mut indicator = vec![0_u64; length];
    let (mut hits, mut zero_points, mut zero_characters) = (0_u64, 0_u64, 0_u64);
    for index in 0..length {
        if let Some(affine) = point {
            let mut passes = true;
            for (filter_index, (poly, twist)) in filters.iter().enumerate() {
                let value = mul(
                    *twist,
                    evaluate(poly, affine.x, p, &mut orbit_work),
                    p,
                    &mut orbit_work,
                );
                let character = if value == 0 {
                    zero_characters += 1;
                    0
                } else {
                    pow(value, (p - 1) / 2, p, &mut orbit_work)
                };
                characters[filter_index][index] = character;
                passes &= character == 1;
            }
            indicator[index] = u64::from(passes);
            hits += u64::from(passes);
        } else {
            zero_points += 1;
        }
        point = curve.plus(point, curve.g, &mut orbit_work);
    }
    let control: Vec<u64> = (0..length)
        .map(|_| if rng.below(2) == 0 { 1 } else { p - 1 })
        .collect();
    let mut recurrence_work = Work::default();
    let character_orders: Vec<usize> = characters
        .iter()
        .map(|sequence| berlekamp_massey(sequence, p, &mut recurrence_work))
        .collect();
    let indicator_order = berlekamp_massey(&indicator, p, &mut recurrence_work);
    let control_order = berlekamp_massey(&control, p, &mut recurrence_work);
    let mut total = setup_work;
    total += orbit_work;
    total += recurrence_work;
    println!(
        "isogeny_progression_complexity p={p} q={} length={length} seed={seed} start={start} filters={filter_count} hits={hits} zero_points={zero_points} zero_characters={zero_characters} character_orders={character_orders:?} indicator_order={indicator_order} random_binary_order={control_order} rng_draws={} rng_rejections={} setup_work={setup_work} orbit_work={orbit_work} recurrence_work={recurrence_work} total_work={total} scope=charged_linear_complexity_diagnostic_not_fast_reporter",
        curve.q, rng.draws, rng.rejections
    );
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn berlekamp_massey_recovers_a_short_fibonacci_recurrence() {
        let mut sequence = vec![1_u64, 1];
        for i in 2..64 {
            sequence.push((sequence[i - 1] + sequence[i - 2]) % 211);
        }
        let mut work = Work::default();
        assert_eq!(berlekamp_massey(&sequence, 211, &mut work), 2);
        assert_eq!(berlekamp_massey(&vec![0; 64], 211, &mut work), 0);
    }
}
