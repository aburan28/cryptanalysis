//! All character-Prym traces from one charged toy-field scan and a Walsh transform.

use crate::ec::{Curve, Work, add, mul, pow};

fn evaluate(poly: &[u64], x: u64, p: u64, work: &mut Work) -> u64 {
    poly.iter()
        .rev()
        .fold(0, |v, &a| add(mul(v, x, p, work), a, p, work))
}

fn masks(values: &[(Vec<u64>, u64)], x: Option<u64>, p: u64, work: &mut Work) -> (usize, usize) {
    let mut negative = 0_usize;
    let mut zero = 0_usize;
    for (i, (poly, twist)) in values.iter().enumerate() {
        let value = if let Some(x) = x {
            evaluate(poly, x, p, work)
        } else {
            *poly.last().unwrap()
        };
        let twisted = mul(*twist, value, p, work);
        if twisted == 0 {
            zero |= 1 << i;
        } else if pow(twisted, (p - 1) / 2, p, work) == p - 1 {
            negative |= 1 << i;
        }
    }
    (negative, zero)
}

pub fn run(p: u64) -> bool {
    if p != 10009 {
        eprintln!("cover-trace currently uses the certified p=10009 filter family");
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
    let k = filters.len();
    assert_eq!(k, 11);
    let size = 1_usize << k;
    let mut scan_work = Work::default();
    let curve = Curve::certified_fast_fixture(p, &mut scan_work);
    let mut certificate_work = Work::default();
    let mut polys = vec![vec![curve.b, curve.a, 0, 1]];
    polys.extend(filters.iter().map(|(poly, _)| poly.clone()));
    let (independent, gcd_checks, divisions) =
        crate::shift_algebra::squarefree_coprime(&polys, p, &mut certificate_work);
    assert!(independent);
    let prefixes = [4_usize, 5, 8, 11];
    let mut selected_affine = [0_u64; 4];
    let mut direct_cover_points = [0_i64; 4];
    let mut histogram = vec![0_i64; size];
    let mut zero_patterns = Vec::new();
    let mut record = |negative: usize, zero: usize, affine: bool| {
        if zero == 0 {
            histogram[negative] += 1;
        } else {
            zero_patterns.push((negative, zero));
        }
        for (i, &count) in prefixes.iter().enumerate() {
            let mask = (1_usize << count) - 1;
            if negative & mask == 0 {
                let zero_count = (zero & mask).count_ones() as usize;
                direct_cover_points[i] += (1_usize << (count - zero_count)) as i64;
                if affine && zero_count == 0 {
                    selected_affine[i] += 1;
                }
            }
        }
    };
    // At O, x has even pole order; the local square class is the leading coefficient.
    let (negative, zero) = masks(&filters, None, p, &mut scan_work);
    assert_eq!(zero, 0);
    record(negative, zero, false);
    let mut point = curve.g;
    for _ in 1..curve.q {
        let affine = point.unwrap();
        let (negative, zero) = masks(&filters, Some(affine.x), p, &mut scan_work);
        record(negative, zero, true);
        point = curve.plus(point, curve.g, &mut scan_work);
    }
    assert_eq!(point, None);
    let mut traces = histogram;
    let mut butterflies = 0_u64;
    for bit in 0..k {
        for mask in 0..size {
            if mask & (1 << bit) == 0 {
                let left = traces[mask];
                let right = traces[mask | (1 << bit)];
                traces[mask] = left + right;
                traces[mask | (1 << bit)] = left - right;
                butterflies += 1;
            }
        }
    }
    let mut zero_subset_updates = 0_u64;
    for (negative, zero) in &zero_patterns {
        for subset in 0..size {
            if subset & zero == 0 {
                traces[subset] += if (subset & negative).count_ones() & 1 == 0 {
                    1
                } else {
                    -1
                };
                zero_subset_updates += 1;
            }
        }
    }
    assert_eq!(traces[0], curve.q as i64);
    let degrees: Vec<usize> = filters.iter().map(|(poly, _)| poly.len() - 1).collect();
    let mut subset_degree_additions = 0_u64;
    for subset in 1..size {
        let dimension: usize = degrees
            .iter()
            .enumerate()
            .filter(|(i, _)| subset & (1 << i) != 0)
            .map(|(_, degree)| {
                subset_degree_additions += 1;
                *degree
            })
            .sum();
        assert!((traces[subset] as f64).abs() <= 2.0 * dimension as f64 * (p as f64).sqrt());
    }
    for (i, &count) in prefixes.iter().enumerate() {
        let cover_points: i64 = traces[..(1 << count)].iter().sum();
        assert_eq!(cover_points, direct_cover_points[i]);
        let total_degree: usize = degrees[..count].iter().sum();
        let genus = 1 + (1_usize << (count - 1)) * total_degree;
        println!(
            "cover_trace_prefix p={p} q={} filters={count} genus={genus} selected_affine={} cover_points={cover_points} branch_lifts={} expected_uniform_selected={:.3}",
            curve.q,
            selected_affine[i],
            cover_points - ((1_i64 << count) * selected_affine[i] as i64),
            (curve.q - 1) as f64 / (1 << count) as f64
        );
    }
    let mut total = setup_work;
    total += certificate_work;
    total += scan_work;
    println!(
        "cover_trace_total p={p} q={} characters={} field_points_scanned={} zero_patterns={} walsh_butterflies={butterflies} zero_subset_updates={zero_subset_updates} subset_degree_additions={subset_degree_additions} gcd_checks={gcd_checks} polynomial_divisions={divisions} setup_work={setup_work} certificate_work={certificate_work} scan_work={scan_work} total_work={total} scope=charged_full_field_diagnostic_not_fast_pair_reporter",
        curve.q,
        size,
        curve.q,
        zero_patterns.len()
    );
    true
}
