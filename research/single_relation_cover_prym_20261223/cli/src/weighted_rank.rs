//! Rank audit for polynomial pullbacks before and after quadratic character.

use crate::ec::{Curve, Work, add, mul, pow, sub};
use crate::{Rng, random_tagged};

fn eval(poly: &[u64], x: u64, p: u64, w: &mut Work) -> u64 {
    poly.iter()
        .rev()
        .fold(0, |v, &a| add(mul(v, x, p, w), a, p, w))
}

pub(crate) fn homogeneous(poly: &[u64], n: u64, d: u64, p: u64, w: &mut Work) -> u64 {
    let degree = poly.len() - 1;
    let mut np = vec![1; degree + 1];
    let mut dp = vec![1; degree + 1];
    for k in 1..=degree {
        np[k] = mul(np[k - 1], n, p, w);
        dp[k] = mul(dp[k - 1], d, p, w);
    }
    (0..=degree).fold(0, |v, k| {
        add(
            v,
            mul(poly[k], mul(np[k], dp[degree - k], p, w), p, w),
            p,
            w,
        )
    })
}

pub fn run(p: u64, length: usize, seed: u64, filter_index: usize, power_cap: usize) -> bool {
    if p != 10009
        || !(4..=64).contains(&length)
        || seed == 0
        || !(1..=11).contains(&filter_index)
        || !(1..=16).contains(&power_cap)
    {
        eprintln!(
            "weighted rank needs p=10009, length 4..64, seed nonzero, filter-index 1..11, power-cap 1..16"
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
    filters.extend(extra.into_iter().map(|(_, poly, twist)| (poly, twist)));
    let (poly, twist) = &filters[filter_index - 1];
    let degree = poly.len() - 1;
    let mut fixture_work = Work::default();
    let curve = Curve::certified_fast_fixture(p, &mut fixture_work);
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
    let mut matrices = vec![vec![vec![0_u64; length]; length]; 4];
    let mut higher_powers = vec![vec![vec![0_u64; length]; length]; power_cap - 1];
    let mut pair_work = Work::default();
    let mut formula_work = Work::default();
    let (mut regular, mut exceptions, mut zeros) = (0_u64, 0_u64, 0_u64);
    for (i, a) in left.iter().enumerate() {
        for (j, b) in right.iter().enumerate() {
            let (Some(pa), Some(pb)) = (a.point, b.point) else {
                exceptions += 1;
                continue;
            };
            let dx = sub(pb.x, pa.x, p, &mut formula_work);
            let dy = sub(pb.y, pa.y, p, &mut formula_work);
            let d = mul(dx, dx, p, &mut formula_work);
            let n = sub(
                mul(dy, dy, p, &mut formula_work),
                mul(
                    add(pa.x, pb.x, p, &mut formula_work),
                    d,
                    p,
                    &mut formula_work,
                ),
                p,
                &mut formula_work,
            );
            let h = homogeneous(poly, n, d, p, &mut formula_work);
            matrices[0][i][j] = n;
            matrices[1][i][j] = d;
            matrices[2][i][j] = h;
            let mut h_power = h;
            for matrix in &mut higher_powers {
                h_power = mul(h_power, h, p, &mut formula_work);
                matrix[i][j] = h_power;
            }
            let weighted = mul(*twist, h, p, &mut formula_work);
            let character = if weighted == 0 {
                zeros += 1;
                0
            } else {
                pow(weighted, (p - 1) / 2, p, &mut formula_work)
            };
            matrices[3][i][j] = character;
            if d == 0 {
                exceptions += 1;
                continue;
            }
            regular += 1;
            let image = curve.plus(a.point, b.point, &mut pair_work).unwrap();
            assert_eq!(mul(image.x, d, p, &mut formula_work), n);
            let direct = mul(
                *twist,
                eval(poly, image.x, p, &mut formula_work),
                p,
                &mut formula_work,
            );
            let direct_character = if direct == 0 {
                0
            } else {
                pow(direct, (p - 1) / 2, p, &mut formula_work)
            };
            assert_eq!(character, direct_character);
        }
    }
    let mut ranks = Vec::new();
    let (mut cells, mut pivots, mut eliminations) = (0_u64, 0_u64, 0_u64);
    let mut rank_work = Work::default();
    for matrix in &matrices {
        let (rank, pc, re, cc, w) = crate::addition::audited_rank(matrix, p);
        ranks.push(rank);
        pivots += pc;
        eliminations += re;
        cells += cc;
        rank_work += w;
    }
    let mut power_ranks = vec![ranks[2]];
    for matrix in &higher_powers {
        let (rank, pc, re, cc, w) = crate::addition::audited_rank(matrix, p);
        power_ranks.push(rank);
        pivots += pc;
        eliminations += re;
        cells += cc;
        rank_work += w;
    }
    // N and D have pole order at most four in the left point, so the
    // homogeneous pullback lies in L(4*degree*O), of dimension 4*degree.
    assert!(ranks[0] <= 4 && ranks[1] <= 3 && ranks[2] <= 4 * degree);
    for (exponent, &rank) in (1..=power_cap).zip(&power_ranks) {
        // H^e belongs to L(4*d*e*O), including exceptional pair cells.
        assert!(rank <= (4 * degree * exponent).min(length));
    }
    let power_bounds: Vec<_> = (1..=power_cap)
        .map(|exponent| (4 * degree * exponent).min(length))
        .collect();
    let mut total = setup_work;
    total += fixture_work;
    total += challenge_work;
    total += list_work;
    total += pair_work;
    total += formula_work;
    total += rank_work;
    println!(
        "isogeny_weighted_rank p={p} q={} length={length} seed={seed} filter_index={filter_index} filter_degree={degree} numerator_rank={} denominator_rank={} weighted_rank={} certified_weighted_rank_upper={} power_cap={power_cap} power_ranks={power_ranks:?} certified_power_rank_uppers={power_bounds:?} character_rank={} regular_pairs={regular} exceptional_pairs={exceptions} zero_characters={zeros} pair_cells={} cloned_cells={cells} pivot_checks={pivots} row_eliminations={eliminations} rng_draws={} rng_rejections={} setup_work={setup_work} fixture_work={fixture_work} challenge_work={challenge_work} list_work={list_work} pair_work={pair_work} formula_work={formula_work} rank_work={rank_work} total_work={total} scope=charged_weighted_polynomial_rank_diagnostic_not_reporter",
        curve.q,
        ranks[0],
        ranks[1],
        ranks[2],
        4 * degree,
        ranks[3],
        length * length,
        rng.draws,
        rng.rejections
    );
    true
}
