//! Exact cyclic-convolution rank of Prym predicates on the certified group.

use crate::ec::{Curve, Point, Work, inv, mul, pow, sub};

fn evaluate(poly: &[u64], x: u64, p: u64, work: &mut Work) -> u64 {
    poly.iter().rev().fold(0, |value, &coefficient| {
        crate::ec::add(mul(value, x, p, work), coefficient, p, work)
    })
}

fn trim(poly: &mut Vec<u64>) {
    while poly.last() == Some(&0) {
        poly.pop();
    }
}

fn remainder(
    mut dividend: Vec<u64>,
    divisor: &[u64],
    p: u64,
    work: &mut Work,
    checks: &mut u64,
) -> Vec<u64> {
    let inverse_lead = inv(*divisor.last().unwrap(), p, work);
    while dividend.len() >= divisor.len() {
        let offset = dividend.len() - divisor.len();
        let factor = mul(*dividend.last().unwrap(), inverse_lead, p, work);
        for (index, &coefficient) in divisor.iter().enumerate() {
            *checks += 1;
            if coefficient != 0 {
                dividend[offset + index] = sub(
                    dividend[offset + index],
                    mul(factor, coefficient, p, work),
                    p,
                    work,
                );
            }
        }
        trim(&mut dividend);
    }
    dividend
}

fn cyclic_rank(sequence: &[u64], p: u64, work: &mut Work) -> (usize, u64, u64) {
    let q = sequence.len();
    assert_ne!(q as u64 % p, 0);
    let mut modulus = vec![0_u64; q + 1];
    modulus[0] = p - 1;
    modulus[q] = 1;
    let mut polynomial = sequence.to_vec();
    trim(&mut polynomial);
    let (mut divisions, mut coefficient_checks) = (0_u64, 0_u64);
    while !polynomial.is_empty() {
        modulus = remainder(modulus, &polynomial, p, work, &mut coefficient_checks);
        divisions += 1;
        std::mem::swap(&mut modulus, &mut polynomial);
    }
    // A cyclic convolution matrix has rank q - deg gcd(F(z), z^q - 1).
    (q - (modulus.len() - 1), divisions, coefficient_checks)
}

pub fn run(p: u64, filter_index: usize, filter_count: usize) -> bool {
    if p != 10009 || !(1..=11).contains(&filter_index) || ![4, 5, 8, 11].contains(&filter_count) {
        eprintln!("circulant spectrum needs p=10009, filter-index 1..11, filters 4|5|8|11");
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
    let mut orbit_work = Work::default();
    let curve = Curve::certified_fast_fixture(p, &mut orbit_work);
    let q = curve.q as usize;
    let mut character = vec![0_u64; q];
    let mut indicator = vec![0_u64; q];
    let mut point: Point = None;
    let (mut hits, mut zeros, mut zero_points) = (0_u64, 0_u64, 0_u64);
    for index in 0..q {
        if let Some(affine) = point {
            let mut passes = true;
            for (filter_id, (poly, twist)) in filters.iter().take(filter_count).enumerate() {
                let value = mul(
                    *twist,
                    evaluate(poly, affine.x, p, &mut orbit_work),
                    p,
                    &mut orbit_work,
                );
                let sign = if value == 0 {
                    zeros += 1;
                    0
                } else {
                    pow(value, (p - 1) / 2, p, &mut orbit_work)
                };
                if filter_id + 1 == filter_index {
                    character[index] = sign;
                }
                passes &= sign == 1;
            }
            // The individual filter can be outside the selected prefix.
            if filter_index > filter_count {
                let (poly, twist) = &filters[filter_index - 1];
                let value = mul(
                    *twist,
                    evaluate(poly, affine.x, p, &mut orbit_work),
                    p,
                    &mut orbit_work,
                );
                character[index] = if value == 0 {
                    0
                } else {
                    pow(value, (p - 1) / 2, p, &mut orbit_work)
                };
            }
            indicator[index] = u64::from(passes);
            hits += u64::from(passes);
        } else {
            zero_points += 1;
        }
        point = curve.plus(point, curve.g, &mut orbit_work);
    }
    assert_eq!(point, None);
    assert_eq!(zero_points, 1);
    let mut gcd_work = Work::default();
    let (character_rank, character_divisions, character_checks) =
        cyclic_rank(&character, p, &mut gcd_work);
    let (indicator_rank, indicator_divisions, indicator_checks) =
        cyclic_rank(&indicator, p, &mut gcd_work);
    let mut total = setup_work;
    total += orbit_work;
    total += gcd_work;
    println!(
        "isogeny_circulant_spectrum p={p} q={q} filter_index={filter_index} filters={filter_count} selected_group_points={hits} character_rank={character_rank} character_fourier_support={character_rank} indicator_rank={indicator_rank} indicator_fourier_support={indicator_rank} zero_points={zero_points} zero_characters={zeros} character_gcd_divisions={character_divisions} indicator_gcd_divisions={indicator_divisions} character_coefficient_checks={character_checks} indicator_coefficient_checks={indicator_checks} setup_work={setup_work} orbit_work={orbit_work} gcd_work={gcd_work} total_work={total} scope=charged_full_group_spectrum_diagnostic_not_pair_reporter"
    );
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cyclic_rank_distinguishes_dense_and_sparse_spectra() {
        let mut work = Work::default();
        assert_eq!(cyclic_rank(&[1, 0, 0, 0, 0, 0, 0], 11, &mut work).0, 7);
        assert_eq!(cyclic_rank(&[1, 1, 1, 1, 1, 1, 1], 11, &mut work).0, 1);
        assert_eq!(cyclic_rank(&[1, 10, 0, 0, 0, 0, 0], 11, &mut work).0, 6);
    }
}
