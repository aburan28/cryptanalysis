use std::collections::{BTreeMap, HashMap};

use crate::ec::{
    mod_add, mod_inv, mod_mul, mod_sub, next_prime_ge, tonelli_shanks, Curve, FmCounter, Point,
    SplitMix64,
};

#[derive(Clone, Debug)]
pub struct HashedFbResult {
    pub fb_size: usize,
    pub relations_collected: usize,
    pub sumset_group_ops: u64,
    pub brute_sumset_ops_est: u64,
    pub la_mod_ops: u64,
    pub recovered_x: u64,
    pub verified: bool,
}

#[derive(Clone, Debug)]
struct RelationRow {
    a: u64,
    b: u64,
    coeffs: Vec<u64>,
}

/// Deterministic inverse-hash factor base enumeration (Akshima et al. §2/§4).
/// No scalar knowledge of factor-base elements is used at any stage.
fn build_inverse_hash_fb(
    curve: &Curve,
    target_b: usize,
    rng: &mut SplitMix64,
) -> (Vec<Point>, u64, u64) {
    let s_hash = next_prime_ge(2 * curve.p + 1);
    let alpha = 1 + rng.next_range(s_hash - 1);
    let beta = rng.next_range(s_hash);
    let alpha_inv = mod_inv(alpha, s_hash).expect("alpha invertible mod s_hash");

    let mut fb = Vec::with_capacity(target_b);
    let mut seen: HashMap<Point, usize> = HashMap::with_capacity(target_b * 2);
    let mut t = 0u64;
    while fb.len() < target_b && t < s_hash {
        let z = mod_mul(alpha_inv, mod_sub(t, beta, s_hash), s_hash);
        let x = z >> 1;
        let parity = z & 1;
        if x < curve.p {
            let x2 = mod_mul(x, x, curve.p);
            let x3 = mod_mul(x2, x, curve.p);
            let rhs = mod_add(
                mod_add(x3, mod_mul(curve.a, x, curve.p), curve.p),
                curve.b,
                curve.p,
            );
            if let Some(y0) = tonelli_shanks(rhs, curve.p) {
                let y = if (y0 & 1) == parity {
                    y0
                } else if y0 == 0 {
                    0
                } else {
                    curve.p - y0
                };
                if (y & 1) == parity || y == 0 {
                    let pt = Point::Aff(x, y);
                    if let std::collections::hash_map::Entry::Vacant(e) = seen.entry(pt) {
                        e.insert(fb.len());
                        fb.push(pt);
                    }
                }
            }
        }
        t += 1;
    }
    (fb, s_hash, t)
}

/// Exact streaming modular Gaussian elimination over Z / N Z (prime N) returning
/// a nontrivial row dependency whose Q-scalar weight sum(v_i * b_i) != 0 (mod N).
fn find_valid_dependency(
    rows: &[RelationRow],
    fb_len: usize,
    n: u64,
    la_ops: &mut u64,
) -> Option<Vec<u64>> {
    let r_len = rows.len();
    // pivot col -> (normalized pivot row, combination vector of length r_len)
    let mut pivots: BTreeMap<usize, (Vec<u64>, Vec<u64>)> = BTreeMap::new();

    for (i, rel) in rows.iter().enumerate() {
        let mut cur = rel.coeffs.clone();
        let mut comb = vec![0u64; r_len];
        comb[i] = 1;

        for (&col, (prow, pcomb)) in &pivots {
            let factor = cur[col];
            if factor == 0 {
                continue;
            }
            for c in col..fb_len {
                if prow[c] != 0 {
                    cur[c] = mod_sub(cur[c], mod_mul(factor, prow[c], n), n);
                    *la_ops += 1;
                }
            }
            for k in 0..=i {
                if pcomb[k] != 0 {
                    comb[k] = mod_sub(comb[k], mod_mul(factor, pcomb[k], n), n);
                    *la_ops += 1;
                }
            }
        }

        if let Some(pcol) = (0..fb_len).find(|&c| cur[c] != 0) {
            let inv = mod_inv(cur[pcol], n).expect("prime modulus N");
            *la_ops += 1;
            for cell in cur.iter_mut().take(fb_len).skip(pcol) {
                if *cell != 0 {
                    *cell = mod_mul(*cell, inv, n);
                    *la_ops += 1;
                }
            }
            for item in comb.iter_mut().take(i + 1) {
                if *item != 0 {
                    *item = mod_mul(*item, inv, n);
                    *la_ops += 1;
                }
            }
            pivots.insert(pcol, (cur, comb));
        } else {
            // Dependency found: verify sum(v_i * b_i) != 0 (mod N)
            let mut b_sum = 0u64;
            for (k, &v_k) in comb.iter().enumerate() {
                if v_k != 0 {
                    b_sum = mod_add(b_sum, mod_mul(v_k, rows[k].b, n), n);
                }
            }
            if b_sum != 0 {
                return Some(comb);
            }
        }
    }
    None
}

/// Complete hashed-factor-base index calculus over Z / N Z (m = 2 or m = 3).
pub fn solve_hashed_fb(
    curve: &Curve,
    q: Point,
    m: usize,
    fb_factor: f64,
    rng: &mut SplitMix64,
) -> HashedFbResult {
    assert!(m == 2 || m == 3);
    let n = curve.order;
    let raw_b = (fb_factor * (n as f64).powf(1.0 / (m as f64))).ceil() as usize;
    let target_b = raw_b.clamp(4, (n as usize).saturating_sub(2));
    let (fb, _hash_prime, _hash_tau) = build_inverse_hash_fb(curve, target_b, rng);
    let b_len = fb.len();

    let mut fb_map: HashMap<Point, usize> = HashMap::with_capacity(b_len * 2);
    for (idx, &pt) in fb.iter().enumerate() {
        fb_map.insert(pt, idx);
    }

    let mut cnt = FmCounter::default();
    let mut pair_map: HashMap<Point, (usize, usize)> = HashMap::new();
    if m == 3 {
        pair_map.reserve(b_len * (b_len + 1) / 2);
        for i in 0..b_len {
            for j in i..b_len {
                let s = curve.add(fb[i], fb[j], &mut cnt);
                pair_map.entry(s).or_insert((i, j));
            }
        }
    }

    let mut rows: Vec<RelationRow> = Vec::with_capacity(b_len + 8);
    let mut probes_attempted = 0u64;
    let mut la_mod_ops = 0u64;
    let mut needed = b_len + 4;

    loop {
        while rows.len() < needed {
            probes_attempted += 1;
            let a_sc = 1 + rng.next_range(n - 1);
            let b_sc = 1 + rng.next_range(n - 1);
            let p1 = curve.scalar_mul(a_sc, curve.gen, &mut cnt);
            let p2 = curve.scalar_mul(b_sc, q, &mut cnt);
            let target = curve.add(p1, p2, &mut cnt);

            if m == 2 {
                let mut found = None;
                for (j, &fj) in fb.iter().enumerate() {
                    let rem = curve.add(target, curve.neg(fj), &mut cnt);
                    if let Some(&k) = fb_map.get(&rem) {
                        found = Some((j, k));
                        break;
                    }
                }
                if let Some((j, k)) = found {
                    let mut coeffs = vec![0u64; b_len];
                    coeffs[j] = mod_add(coeffs[j], 1, n);
                    coeffs[k] = mod_add(coeffs[k], 1, n);
                    // Algebraic sanity: fb[j] + fb[k] == target
                    debug_assert_eq!(curve.add(fb[j], fb[k], &mut FmCounter::default()), target);
                    rows.push(RelationRow {
                        a: a_sc,
                        b: b_sc,
                        coeffs,
                    });
                }
            } else {
                let mut found = None;
                for (k, &fk) in fb.iter().enumerate() {
                    let rem = curve.add(target, curve.neg(fk), &mut cnt);
                    if let Some(&(i, j)) = pair_map.get(&rem) {
                        found = Some((i, j, k));
                        break;
                    }
                }
                if let Some((i, j, k)) = found {
                    let mut coeffs = vec![0u64; b_len];
                    coeffs[i] = mod_add(coeffs[i], 1, n);
                    coeffs[j] = mod_add(coeffs[j], 1, n);
                    coeffs[k] = mod_add(coeffs[k], 1, n);
                    rows.push(RelationRow {
                        a: a_sc,
                        b: b_sc,
                        coeffs,
                    });
                }
            }
        }

        if let Some(v) = find_valid_dependency(&rows, b_len, n, &mut la_mod_ops) {
            let mut a_sum = 0u64;
            let mut b_sum = 0u64;
            for (i, &vi) in v.iter().enumerate() {
                if vi != 0 {
                    a_sum = mod_add(a_sum, mod_mul(vi, rows[i].a, n), n);
                    b_sum = mod_add(b_sum, mod_mul(vi, rows[i].b, n), n);
                }
            }
            let inv_b = mod_inv(b_sum, n).expect("b_sum nonzero mod prime N");
            let x_rec = mod_mul(mod_sub(0, a_sum, n), inv_b, n);
            let verified = curve.scalar_mul_clean(x_rec, curve.gen) == q;

            let brute_per_probe = if m == 2 {
                (b_len as u64) * (b_len as u64 + 1) / 2
            } else {
                (b_len as u64) * (b_len as u64 + 1) * (b_len as u64 + 2) / 6
            };
            let brute_sumset_ops_est = probes_attempted.saturating_mul(brute_per_probe);

            return HashedFbResult {
                fb_size: b_len,
                relations_collected: rows.len(),
                sumset_group_ops: cnt.group_ops,
                brute_sumset_ops_est,
                la_mod_ops,
                recovered_x: x_rec,
                verified,
            };
        }
        needed += 4;
    }
}
