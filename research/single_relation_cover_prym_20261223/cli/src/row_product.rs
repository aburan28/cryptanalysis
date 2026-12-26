//! Charged row-product and residue-gcd attempt at a pair reporter.

use std::collections::HashSet;

use crate::ec::{Curve, Work, add, inv, mul, pow, sub};
use crate::{Rng, random_tagged};

#[derive(Default)]
struct PolyCounts {
    product_updates: u64,
    multiply_checks: u64,
    remainder_checks: u64,
    division_steps: u64,
    gcd_steps: u64,
}

fn trim(poly: &mut Vec<u64>) {
    while poly.last() == Some(&0) {
        poly.pop();
    }
}

fn rem(
    mut dividend: Vec<u64>,
    divisor: &[u64],
    p: u64,
    work: &mut Work,
    counts: &mut PolyCounts,
) -> Vec<u64> {
    assert!(!divisor.is_empty());
    let lead_inverse = inv(*divisor.last().unwrap(), p, work);
    while dividend.len() >= divisor.len() {
        let offset = dividend.len() - divisor.len();
        let factor = mul(*dividend.last().unwrap(), lead_inverse, p, work);
        for (index, &coefficient) in divisor.iter().enumerate() {
            counts.remainder_checks += 1;
            if coefficient != 0 {
                dividend[offset + index] = sub(
                    dividend[offset + index],
                    mul(factor, coefficient, p, work),
                    p,
                    work,
                );
            }
        }
        counts.division_steps += 1;
        trim(&mut dividend);
    }
    dividend
}

fn multiply_mod(
    left: &[u64],
    right: &[u64],
    modulus: &[u64],
    p: u64,
    work: &mut Work,
    counts: &mut PolyCounts,
) -> Vec<u64> {
    if left.is_empty() || right.is_empty() {
        return Vec::new();
    }
    let mut product = vec![0_u64; left.len() + right.len() - 1];
    for (i, &a) in left.iter().enumerate() {
        for (j, &b) in right.iter().enumerate() {
            counts.multiply_checks += 1;
            product[i + j] = add(product[i + j], mul(a, b, p, work), p, work);
        }
    }
    trim(&mut product);
    if product.len() >= modulus.len() {
        rem(product, modulus, p, work, counts)
    } else {
        product
    }
}

fn product_of_linear_roots(
    roots: &[u64],
    p: u64,
    work: &mut Work,
    counts: &mut PolyCounts,
) -> Vec<u64> {
    let mut product = vec![1_u64];
    for &root in roots {
        let mut next = vec![0_u64; product.len() + 1];
        for (index, &coefficient) in product.iter().enumerate() {
            next[index] = sub(next[index], mul(root, coefficient, p, work), p, work);
            next[index + 1] = add(next[index + 1], coefficient, p, work);
            counts.product_updates += 2;
        }
        product = next;
    }
    product
}

fn x_power_minus_one_mod(
    modulus: &[u64],
    exponent: u64,
    p: u64,
    work: &mut Work,
    counts: &mut PolyCounts,
) -> Vec<u64> {
    let (mut power, mut base, mut result) = (exponent, vec![0, 1], vec![1]);
    while power != 0 {
        if power & 1 != 0 {
            result = multiply_mod(&result, &base, modulus, p, work, counts);
        }
        base = multiply_mod(&base, &base, modulus, p, work, counts);
        power >>= 1;
    }
    if result.is_empty() {
        result.push(0);
    }
    result[0] = sub(result[0], 1, p, work);
    trim(&mut result);
    result
}

fn gcd(
    mut left: Vec<u64>,
    mut right: Vec<u64>,
    p: u64,
    work: &mut Work,
    counts: &mut PolyCounts,
) -> Vec<u64> {
    while !right.is_empty() {
        let remainder = rem(left, &right, p, work, counts);
        left = right;
        right = remainder;
        counts.gcd_steps += 1;
    }
    left
}

fn evaluate(poly: &[u64], x: u64, p: u64, work: &mut Work) -> u64 {
    poly.iter().rev().fold(0, |value, &coefficient| {
        add(mul(value, x, p, work), coefficient, p, work)
    })
}

pub fn run(p: u64, length: usize, seed: u64) -> bool {
    if p != 10009 || !(4..=32).contains(&length) || seed == 0 {
        eprintln!("row-product audit needs p=10009, length 4..32, seed nonzero");
        return false;
    }
    let Some((filters, setup_work)) = crate::isogeny::fast_polynomial_filters(p) else {
        return false;
    };
    let (poly, twist) = &filters[3]; // Third pulled-back filter, of degree one.
    assert_eq!(poly.len(), 2);
    let mut fixture_work = Work::default();
    let curve = Curve::certified_fast_fixture(p, &mut fixture_work);
    let mut challenge_work = Work::default();
    let challenge = curve.scalar(77, curve.g, &mut challenge_work);
    let mut list_work = Work::default();
    let mut rng = Rng::new(seed);
    let left: Vec<_> = (0..length)
        .map(|_| random_tagged(&curve, challenge, &mut rng, &mut list_work))
        .collect();
    let right: Vec<_> = (0..length)
        .map(|_| random_tagged(&curve, challenge, &mut rng, &mut list_work))
        .collect();
    let mut pair_work = Work::default();
    let mut direct_work = Work::default();
    let mut poly_work = Work::default();
    let mut verify_work = Work::default();
    let mut counts = PolyCounts::default();
    let (mut selected, mut distinct_selected, mut exceptions, mut locator_evaluations) =
        (0_u64, 0_u64, 0_u64, 0_u64);
    for a in &left {
        let mut roots = Vec::with_capacity(length);
        let mut direct_signs = Vec::with_capacity(length);
        let mut unique = HashSet::new();
        for b in &right {
            let (Some(pa), Some(pb)) = (a.point, b.point) else {
                roots.push(0);
                direct_signs.push(0);
                exceptions += 1;
                continue;
            };
            let dx = sub(pb.x, pa.x, p, &mut pair_work);
            let dy = sub(pb.y, pa.y, p, &mut pair_work);
            let d = mul(dx, dx, p, &mut pair_work);
            if d == 0 {
                roots.push(0);
                direct_signs.push(0);
                exceptions += 1;
                continue;
            }
            let numerator = sub(
                mul(dy, dy, p, &mut pair_work),
                mul(add(pa.x, pb.x, p, &mut pair_work), d, p, &mut pair_work),
                p,
                &mut pair_work,
            );
            let h = add(
                mul(poly[0], d, p, &mut pair_work),
                mul(poly[1], numerator, p, &mut pair_work),
                p,
                &mut pair_work,
            );
            let value = mul(*twist, h, p, &mut pair_work);
            let sign = if value == 0 {
                0
            } else {
                pow(value, (p - 1) / 2, p, &mut direct_work)
            };
            roots.push(value);
            direct_signs.push(sign);
            if sign == 1 {
                selected += 1;
                unique.insert(value);
            }
            let sum = curve.plus(a.point, b.point, &mut verify_work).unwrap();
            let direct = mul(
                *twist,
                evaluate(poly, sum.x, p, &mut verify_work),
                p,
                &mut verify_work,
            );
            assert_eq!(
                sign,
                if direct == 0 {
                    0
                } else {
                    pow(direct, (p - 1) / 2, p, &mut verify_work)
                }
            );
        }
        let row_product = product_of_linear_roots(&roots, p, &mut poly_work, &mut counts);
        let residue =
            x_power_minus_one_mod(&row_product, (p - 1) / 2, p, &mut poly_work, &mut counts);
        let common = gcd(row_product, residue, p, &mut poly_work, &mut counts);
        let degree = common.len() - 1;
        assert_eq!(degree, unique.len());
        distinct_selected += degree as u64;
        for (&root, &sign) in roots.iter().zip(&direct_signs) {
            let in_gcd = evaluate(&common, root, p, &mut poly_work) == 0;
            locator_evaluations += 1;
            assert_eq!(in_gcd, sign == 1);
        }
    }
    let mut total = setup_work;
    total += fixture_work;
    total += challenge_work;
    total += list_work;
    total += pair_work;
    total += direct_work;
    total += poly_work;
    total += verify_work;
    println!(
        "isogeny_row_product p={p} q={} length={length} seed={seed} pair_values_materialized={} explicit_row_coefficients={} selected_pairs={selected} distinct_selected_root_values={distinct_selected} exceptional_pairs={exceptions} locator_evaluations={locator_evaluations} product_coefficient_updates={} polynomial_multiply_checks={} polynomial_remainder_checks={} polynomial_division_steps={} polynomial_gcd_steps={} rng_draws={} rng_rejections={} setup_work={setup_work} fixture_work={fixture_work} challenge_work={challenge_work} list_work={list_work} pair_work={pair_work} direct_character_work={direct_work} polynomial_work={poly_work} verification_work={verify_work} total_work={total} scope=charged_row_product_diagnostic_not_implicit_pair_reporter",
        curve.q,
        length * length,
        length * (length + 1),
        counts.product_updates,
        counts.multiply_checks,
        counts.remainder_checks,
        counts.division_steps,
        counts.gcd_steps,
        rng.draws,
        rng.rejections
    );
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_residue_roots_count_once_in_gcd() {
        let p = 11;
        let mut work = Work::default();
        let mut counts = PolyCounts::default();
        let roots = [1, 1, 3, 2, 0]; // 1 and 3 are squares modulo 11.
        let product = product_of_linear_roots(&roots, p, &mut work, &mut counts);
        let residue = x_power_minus_one_mod(&product, 5, p, &mut work, &mut counts);
        let common = gcd(product, residue, p, &mut work, &mut counts);
        assert_eq!(common.len() - 1, 2);
        assert_ne!(evaluate(&common, 0, p, &mut work), 0);
        assert_ne!(evaluate(&common, 2, p, &mut work), 0);
    }
}
