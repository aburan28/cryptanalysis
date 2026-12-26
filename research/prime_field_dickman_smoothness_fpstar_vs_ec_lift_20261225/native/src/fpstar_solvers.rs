#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

use crate::arith::{
    add_mod, first_n_primes, inv_mod, isqrt_u64, mul_mod, pow_mod, rational_reconstruct, sub_mod,
};
use crate::prng::SplitMix64;

#[derive(Clone, Debug)]
#[allow(dead_code)]
pub struct FpStarSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub b_bound: u64,
    pub rel_ops: u64,
    pub la_ops: u64,
    pub descent_ops: u64,
    pub total_ops: u64,
    pub ops30: u64,
    pub wall_us: u64,
    pub relations: usize,
    pub lp_merges: usize,
}

/// Cold W=16 distinguished-point Pollard rho in the prime-order subgroup G_q of F_p^*.
pub fn fpstar_rho_w16(
    p: u64,
    q: u64,
    g: u64,
    h: u64,
    rng: &mut SplitMix64,
) -> FpStarSolveResult {
    let t0 = Instant::now();
    const W: usize = 16;
    const R: usize = 32;

    let mut mult_val = [0u64; R];
    let mut mult_a = [0u64; R];
    let mut mult_b = [0u64; R];
    for j in 0..R {
        let a = rng.gen_range(q);
        let b = rng.gen_range(q);
        mult_a[j] = a;
        mult_b[j] = b;
        mult_val[j] = mul_mod(pow_mod(g, a, p), pow_mod(h, b, p), p);
    }

    let q_bits = 64 - q.leading_zeros();
    let dp_bits = (q_bits / 2).saturating_sub(5).clamp(1, 12);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut x = [0u64; W];
    let mut a = [0u64; W];
    let mut b = [0u64; W];
    let mut group_ops = 0u64;
    let mut invs = 0u64;

    let a0_init = rng.gen_range(q);
    let b0_init = rng.gen_range(q);
    let x0_init = mul_mod(pow_mod(g, a0_init, p), pow_mod(h, b0_init, p), p);
    group_ops += q_bits as u64;
    for i in 0..W {
        let j = i % R;
        a[i] = add_mod(a0_init, mult_a[j], q);
        b[i] = add_mod(b0_init, mult_b[j], q);
        x[i] = mul_mod(x0_init, mult_val[j], p);
        group_ops += 1;
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let k_rec;
    let solved;
    let mut steps_since_reseed = [0u64; W];
    let max_walk_steps = 8 * (1u64 << dp_bits).max(16);

    'outer: loop {
        for i in 0..W {
            let idx = (x[i] as usize) & (R - 1);
            x[i] = mul_mod(x[i], mult_val[idx], p);
            a[i] = add_mod(a[i], mult_a[idx], q);
            b[i] = add_mod(b[i], mult_b[idx], q);
            group_ops += 1;
            steps_since_reseed[i] += 1;

            if (x[i] & dp_mask) == 0 {
                steps_since_reseed[i] = 0;
                if let Some(&(a0, b0)) = dp_table.get(&x[i]) {
                    let db = sub_mod(b[i], b0, q);
                    if db != 0
                        && let Some(inv_db) = inv_mod(db, q)
                    {
                        invs += 1;
                        let da = sub_mod(a0, a[i], q);
                        let cand = mul_mod(da, inv_db, q);
                        if pow_mod(g, cand, p) == h {
                            k_rec = cand;
                            solved = true;
                            break 'outer;
                        }
                    }
                    // Self-collision / degenerate: reseed this lane
                    let ai = rng.gen_range(q);
                    let bi = rng.gen_range(q);
                    a[i] = ai;
                    b[i] = bi;
                    x[i] = mul_mod(pow_mod(g, ai, p), pow_mod(h, bi, p), p);
                    group_ops += 2 * (q_bits as u64);
                } else {
                    dp_table.insert(x[i], (a[i], b[i]));
                }
            } else if steps_since_reseed[i] > max_walk_steps {
                steps_since_reseed[i] = 0;
                let ai = rng.gen_range(q);
                let bi = rng.gen_range(q);
                a[i] = ai;
                b[i] = bi;
                x[i] = mul_mod(pow_mod(g, ai, p), pow_mod(h, bi, p), p);
                group_ops += 2 * (q_bits as u64);
            }
        }
    }

    let verified = solved && pow_mod(g, k_rec, p) == h;
    let wall_us = t0.elapsed().as_micros() as u64;
    let ops30 = group_ops + 30 * invs;
    FpStarSolveResult {
        k_rec,
        verified,
        fb_size: 0,
        b_bound: 0,
        rel_ops: 0,
        la_ops: 0,
        descent_ops: 0,
        total_ops: group_ops,
        ops30,
        wall_us,
        relations: 0,
        lp_merges: 0,
    }
}

/// Exact Sparse Markowitz Gaussian Elimination modulo prime q.
/// Each row is (sparse_coeffs: Vec<(col_idx, coeff_mod_q)>, rhs_mod_q).
/// Returns (Option<solution_vec>, la_muls, la_invs).
pub fn solve_sparse_mod_q(
    n_vars: usize,
    raw_rows: &[(Vec<(usize, i64)>, u64)],
    q: u64,
) -> (Option<Vec<u64>>, u64, u64) {
    let mut rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::with_capacity(raw_rows.len());
    for (coeffs, rhs) in raw_rows {
        let mut r: Vec<(usize, u64)> = Vec::with_capacity(coeffs.len());
        for &(c, e) in coeffs {
            let v = e.rem_euclid(q as i64) as u64;
            if v != 0 {
                r.push((c, v));
            }
        }
        r.sort_unstable_by_key(|x| x.0);
        // Merge duplicate column indices if any
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(r.len());
        for (c, v) in r {
            if let Some(last) = merged.last_mut()
                && last.0 == c
            {
                last.1 = add_mod(last.1, v, q);
                continue;
            }
            merged.push((c, v));
        }
        merged.retain(|x| x.1 != 0);
        if !merged.is_empty() {
            rows.push((merged, rhs % q));
        }
    }

    let mut la_muls = 0u64;
    let mut la_invs = 0u64;
    let mut used_row = vec![false; rows.len()];
    let mut pivot_order: Vec<(usize, usize)> = Vec::with_capacity(n_vars); // (row_idx, col_idx)
    let mut col_done = vec![false; n_vars];

    for _step in 0..n_vars {
        // Count column degrees among remaining rows
        let mut col_deg = vec![0usize; n_vars];
        for (ri, (r, _)) in rows.iter().enumerate() {
            if used_row[ri] {
                continue;
            }
            for &(c, _) in r {
                if !col_done[c] {
                    col_deg[c] += 1;
                }
            }
        }
        // Pick an uneliminated column with minimum nonzero degree (> 0)
        let mut best_col = None;
        let mut best_cdeg = usize::MAX;
        for c in 0..n_vars {
            if !col_done[c] && col_deg[c] > 0 && col_deg[c] < best_cdeg {
                best_cdeg = col_deg[c];
                best_col = Some(c);
                if best_cdeg == 1 {
                    break;
                }
            }
        }
        let Some(pcol) = best_col else {
            return (None, la_muls, la_invs);
        };

        // Pick shortest remaining row containing pcol (Markowitz heuristic)
        let mut best_row = None;
        let mut best_rlen = usize::MAX;
        for (ri, (r, _)) in rows.iter().enumerate() {
            if used_row[ri] {
                continue;
            }
            if r.binary_search_by_key(&pcol, |x| x.0).is_ok() && r.len() < best_rlen {
                best_rlen = r.len();
                best_row = Some(ri);
            }
        }
        let prow = best_row.expect("pivot row exists");
        used_row[prow] = true;
        col_done[pcol] = true;
        pivot_order.push((prow, pcol));

        // Normalize pivot row so coeff of pcol is 1
        let pval = {
            let r = &rows[prow].0;
            let pos = r.binary_search_by_key(&pcol, |x| x.0).unwrap();
            r[pos].1
        };
        if pval != 1 {
            let inv_p = inv_mod(pval, q).expect("invertible mod prime q");
            la_invs += 1;
            for entry in &mut rows[prow].0 {
                entry.1 = mul_mod(entry.1, inv_p, q);
                la_muls += 1;
            }
            rows[prow].1 = mul_mod(rows[prow].1, inv_p, q);
            la_muls += 1;
        }

        let (piv_vec, piv_rhs) = rows[prow].clone();

        // Eliminate pcol from all remaining unused rows
        for ri in 0..rows.len() {
            if used_row[ri] {
                continue;
            }
            let pos = match rows[ri].0.binary_search_by_key(&pcol, |x| x.0) {
                Ok(p) => p,
                Err(_) => continue,
            };
            let factor = rows[ri].0[pos].1;
            let neg_factor = if factor == 0 { 0 } else { q - factor };
            // Merge rows[ri].0 + neg_factor * piv_vec
            let old = &rows[ri].0;
            let mut merged: Vec<(usize, u64)> = Vec::with_capacity(old.len() + piv_vec.len());
            let (mut i, mut j) = (0usize, 0usize);
            while i < old.len() && j < piv_vec.len() {
                if old[i].0 < piv_vec[j].0 {
                    merged.push(old[i]);
                    i += 1;
                } else if old[i].0 > piv_vec[j].0 {
                    let v = mul_mod(neg_factor, piv_vec[j].1, q);
                    la_muls += 1;
                    if v != 0 {
                        merged.push((piv_vec[j].0, v));
                    }
                    j += 1;
                } else {
                    let v = add_mod(old[i].1, mul_mod(neg_factor, piv_vec[j].1, q), q);
                    la_muls += 1;
                    if v != 0 {
                        merged.push((old[i].0, v));
                    }
                    i += 1;
                    j += 1;
                }
            }
            while i < old.len() {
                merged.push(old[i]);
                i += 1;
            }
            while j < piv_vec.len() {
                let v = mul_mod(neg_factor, piv_vec[j].1, q);
                la_muls += 1;
                if v != 0 {
                    merged.push((piv_vec[j].0, v));
                }
                j += 1;
            }
            rows[ri].0 = merged;
            rows[ri].1 = add_mod(rows[ri].1, mul_mod(neg_factor, piv_rhs, q), q);
            la_muls += 1;
        }
    }

    // Back-substitution in reverse pivot order
    let mut sol = vec![0u64; n_vars];
    for &(prow, pcol) in pivot_order.iter().rev() {
        let mut acc = rows[prow].1;
        for &(c, coeff) in &rows[prow].0 {
            if c != pcol {
                acc = sub_mod(acc, mul_mod(coeff, sol[c], q), q);
                la_muls += 1;
            }
        }
        sol[pcol] = acc;
    }

    (Some(sol), la_muls, la_invs)
}

/// Trial division over factor base `fb`, returning:
/// - `Some((exps, 1))` if completely smooth
/// - `Some((exps, rem))` if `1 < rem <= b_lp` (1-Large-Prime partial)
/// - `None` otherwise
fn trial_factor_over_fb(mut v: u64, fb: &[u64], b_lp: u64) -> Option<(Vec<(usize, i64)>, u64)> {
    if v == 0 {
        return None;
    }
    let mut exps: Vec<(usize, i64)> = Vec::new();
    for (idx, &pr) in fb.iter().enumerate() {
        if v.is_multiple_of(pr) {
            let mut e = 0i64;
            while v.is_multiple_of(pr) {
                v /= pr;
                e += 1;
            }
            exps.push((idx, e));
            if v == 1 {
                return Some((exps, 1));
            }
        }
        if pr * pr > v {
            break;
        }
    }
    if v == 1 {
        return Some((exps, 1));
    }
    if let Ok(pos) = fb.binary_search(&v) {
        exps.push((pos, 1));
        return Some((exps, 1));
    }
    if v <= b_lp {
        return Some((exps, v));
    }
    None
}

fn direct_fb_size(bits: u32) -> usize {
    match bits {
        0..=14 => 8,
        15..=16 => 10,
        17..=18 => 13,
        19..=20 => 16,
        21..=22 => 20,
        23..=24 => 25,
        25..=26 => 32,
        27..=28 => 40,
        29..=30 => 48,
        31..=32 => 58,
        _ => 68,
    }
}

fn ratrec_fb_size(bits: u32) -> usize {
    match bits {
        0..=14 => 7,
        15..=16 => 8,
        17..=18 => 10,
        19..=20 => 13,
        21..=22 => 16,
        23..=24 => 20,
        25..=26 => 25,
        27..=28 => 31,
        29..=30 => 38,
        31..=32 => 45,
        _ => 54,
    }
}

fn verify_fb_logs(p: u64, q: u64, g: u64, fb: &[u64], logs: &[u64]) -> bool {
    for (i, &pr) in fb.iter().enumerate() {
        let lhs = pow_mod(g, add_mod(logs[i], logs[i], q), p);
        let rhs = mul_mod(pr % p, pr % p, p);
        if lhs != rhs {
            return false;
        }
    }
    true
}

/// Live cold single-target textbook Adleman L_p[1/2] Index Calculus in G_q \subset F_p^*
/// using direct g^a mod p smoothness + 1LP birthday merging + sparse Markowitz LA + descent.
pub fn fpstar_ic_direct(
    bits: u32,
    p: u64,
    q: u64,
    g: u64,
    h: u64,
    rng: &mut SplitMix64,
) -> FpStarSolveResult {
    let t0 = Instant::now();
    let fb_size = direct_fb_size(bits);
    let fb = first_n_primes(fb_size);
    let b_bound = *fb.last().unwrap();
    let b_lp = (b_bound * 48).min(b_bound.saturating_mul(b_bound).saturating_sub(1));

    let mut rel_ops = 0u64;
    let mut la_ops = 0u64;
    let mut la_invs = 0u64;
    let mut relations: Vec<(Vec<(usize, i64)>, u64)> = Vec::new();
    let mut seen_col = vec![0usize; fb_size];
    let mut partials: HashMap<u64, (Vec<(usize, i64)>, u64)> = HashMap::new();
    let mut lp_merges = 0usize;

    let mut cur_a = rng.gen_range_inclusive(1, q - 1);
    let mut cur_v = pow_mod(g, cur_a, p);
    rel_ops += (bits as u64) * 2;

    let target_rels = fb_size + 10;
    let fb_logs: Vec<u64> = loop {
        while relations.len() < target_rels || seen_col.contains(&0) {
            cur_v = mul_mod(cur_v, g, p);
            cur_a = add_mod(cur_a, 1, q);
            rel_ops += 1;

            if let Some((exps, rem)) = trial_factor_over_fb(cur_v, &fb, b_lp) {
                if rem == 1 {
                    for &(idx, _) in &exps {
                        seen_col[idx] += 1;
                    }
                    relations.push((exps, cur_a));
                } else if let Some((prev_exps, prev_a)) = partials.get(&rem) {
                    // Combine cur - prev to cancel large prime `rem`
                    let mut combined: Vec<(usize, i64)> =
                        Vec::with_capacity(exps.len() + prev_exps.len());
                    for &(idx, e) in &exps {
                        combined.push((idx, e));
                    }
                    for &(idx, e) in prev_exps {
                        combined.push((idx, -e));
                    }
                    combined.sort_unstable_by_key(|x| x.0);
                    let mut merged: Vec<(usize, i64)> = Vec::with_capacity(combined.len());
                    for (idx, e) in combined {
                        if let Some(last) = merged.last_mut()
                            && last.0 == idx
                        {
                            last.1 += e;
                            continue;
                        }
                        merged.push((idx, e));
                    }
                    merged.retain(|x| x.1 != 0);
                    if !merged.is_empty() {
                        for &(idx, _) in &merged {
                            seen_col[idx] += 1;
                        }
                        let rhs = sub_mod(cur_a, *prev_a, q);
                        relations.push((merged, rhs));
                        lp_merges += 1;
                    }
                } else {
                    partials.insert(rem, (exps, cur_a));
                }
            }
        }

        let (sol_opt, muls, invs) = solve_sparse_mod_q(fb_size, &relations, q);
        la_ops += muls;
        la_invs += invs;
        if let Some(sol) = sol_opt
            && verify_fb_logs(p, q, g, &fb, &sol)
        {
            break sol;
        }
        // Rank deficient: gather 6 more relations and retry
        let extra_target = relations.len() + 6;
        while relations.len() < extra_target {
            cur_v = mul_mod(cur_v, g, p);
            cur_a = add_mod(cur_a, 1, q);
            rel_ops += 1;
            if let Some((exps, 1)) = trial_factor_over_fb(cur_v, &fb, 1) {
                relations.push((exps, cur_a));
            }
        }
    };

    // Individual-log descent: h * g^s mod p is B-smooth -> k = (sum e_i L_i - s) mod q
    let mut descent_ops = 0u64;
    let mut s = rng.gen_range_inclusive(1, q - 1);
    let mut w = mul_mod(h, pow_mod(g, s, p), p);
    descent_ops += (bits as u64) * 2;
    let k_rec = loop {
        if let Some((exps, 1)) = trial_factor_over_fb(w, &fb, 1) {
            let mut acc = 0u64;
            for (idx, e) in exps {
                let term = mul_mod(e as u64, fb_logs[idx], q);
                acc = add_mod(acc, term, q);
                descent_ops += 1;
            }
            let cand = sub_mod(acc, s, q);
            if pow_mod(g, cand, p) == h {
                break cand;
            }
        }
        w = mul_mod(w, g, p);
        s = add_mod(s, 1, q);
        descent_ops += 1;
    };

    let verified = pow_mod(g, k_rec, p) == h;
    let total_ops = rel_ops + la_ops + descent_ops;
    let ops30 = total_ops + 30 * la_invs;
    let wall_us = t0.elapsed().as_micros() as u64;
    FpStarSolveResult {
        k_rec,
        verified,
        fb_size,
        b_bound,
        rel_ops,
        la_ops,
        descent_ops,
        total_ops,
        ops30,
        wall_us,
        relations: relations.len(),
        lp_merges,
    }
}

/// Live cold single-target Half-GCD Rational-Reconstruction L_p[1/2] Index Calculus in G_q \subset F_p^*.
/// Uses g^a == +/- r / s (mod p) with |r|, s <= sqrt(p), 1LP merging, exact sparse Markowitz LA mod q
/// (where -1 vanishes identically modulo odd prime q), and rational-reconstruction descent.
pub fn fpstar_ic_ratrec(
    bits: u32,
    p: u64,
    q: u64,
    g: u64,
    h: u64,
    rng: &mut SplitMix64,
) -> FpStarSolveResult {
    let t0 = Instant::now();
    let fb_size = ratrec_fb_size(bits);
    let fb = first_n_primes(fb_size);
    let b_bound = *fb.last().unwrap();
    let b_lp = (b_bound * 16).min(b_bound.saturating_mul(b_bound).saturating_sub(1));
    let sqrt_p = isqrt_u64(p);

    let mut rel_ops = 0u64;
    let mut la_ops = 0u64;
    let mut la_invs = 0u64;
    let mut relations: Vec<(Vec<(usize, i64)>, u64)> = Vec::new();
    let mut seen_col = vec![0usize; fb_size];
    let mut partials: HashMap<u64, (Vec<(usize, i64)>, u64)> = HashMap::new();
    let mut lp_merges = 0usize;

    let mut cur_a = rng.gen_range_inclusive(1, q - 1);
    let mut cur_v = pow_mod(g, cur_a, p);
    rel_ops += (bits as u64) * 2;

    let target_rels = fb_size + 10;
    let fb_logs: Vec<u64> = loop {
        while relations.len() < target_rels || seen_col.contains(&0) {
            cur_v = mul_mod(cur_v, g, p);
            cur_a = add_mod(cur_a, 1, q);
            rel_ops += 1;

            if let Some((_neg, num, den, _steps)) = rational_reconstruct(cur_v, p, sqrt_p)
                && let (Some((num_exps, num_rem)), Some((den_exps, den_rem))) = (
                    trial_factor_over_fb(num, &fb, b_lp),
                    trial_factor_over_fb(den, &fb, b_lp),
                )
            {
                // Accept full smooth (both rem == 1) OR single 1LP (exactly one rem > 1)
                if num_rem > 1 && den_rem > 1 {
                    continue;
                }
                let mut exps: Vec<(usize, i64)> =
                    Vec::with_capacity(num_exps.len() + den_exps.len());
                for &(idx, e) in &num_exps {
                    exps.push((idx, e));
                }
                for &(idx, e) in &den_exps {
                    exps.push((idx, -e));
                }
                exps.sort_unstable_by_key(|x| x.0);
                let mut merged: Vec<(usize, i64)> = Vec::with_capacity(exps.len());
                for (idx, e) in exps {
                    if let Some(last) = merged.last_mut()
                        && last.0 == idx
                    {
                        last.1 += e;
                        continue;
                    }
                    merged.push((idx, e));
                }
                merged.retain(|x| x.1 != 0);
                if merged.is_empty() {
                    continue;
                }

                if num_rem == 1 && den_rem == 1 {
                    for &(idx, _) in &merged {
                        seen_col[idx] += 1;
                    }
                    relations.push((merged, cur_a));
                } else {
                    // Single large prime: store normalized so lp exponent is +1
                    let (lp, lp_sign) = if num_rem > 1 {
                        (num_rem, 1i64)
                    } else {
                        (den_rem, -1i64)
                    };
                    let (norm_exps, norm_rhs) = if lp_sign == 1 {
                        (merged, cur_a)
                    } else {
                        let neg_e = merged.into_iter().map(|(i, e)| (i, -e)).collect();
                        let neg_a = if cur_a == 0 { 0 } else { q - cur_a };
                        (neg_e, neg_a)
                    };
                    if let Some((prev_exps, prev_rhs)) = partials.get(&lp) {
                        let mut comb: Vec<(usize, i64)> =
                            Vec::with_capacity(norm_exps.len() + prev_exps.len());
                        for &(idx, e) in &norm_exps {
                            comb.push((idx, e));
                        }
                        for &(idx, e) in prev_exps {
                            comb.push((idx, -e));
                        }
                        comb.sort_unstable_by_key(|x| x.0);
                        let mut fin: Vec<(usize, i64)> = Vec::with_capacity(comb.len());
                        for (idx, e) in comb {
                            if let Some(last) = fin.last_mut()
                                && last.0 == idx
                            {
                                last.1 += e;
                                continue;
                            }
                            fin.push((idx, e));
                        }
                        fin.retain(|x| x.1 != 0);
                        if !fin.is_empty() {
                            for &(idx, _) in &fin {
                                seen_col[idx] += 1;
                            }
                            let rhs = sub_mod(norm_rhs, *prev_rhs, q);
                            relations.push((fin, rhs));
                            lp_merges += 1;
                        }
                    } else {
                        partials.insert(lp, (norm_exps, norm_rhs));
                    }
                }
            }
        }

        let (sol_opt, muls, invs) = solve_sparse_mod_q(fb_size, &relations, q);
        la_ops += muls;
        la_invs += invs;
        if let Some(sol) = sol_opt
            && verify_fb_logs(p, q, g, &fb, &sol)
        {
            break sol;
        }
        let extra_target = relations.len() + 6;
        while relations.len() < extra_target {
            cur_v = mul_mod(cur_v, g, p);
            cur_a = add_mod(cur_a, 1, q);
            rel_ops += 1;
            if let Some((_neg, num, den, _)) = rational_reconstruct(cur_v, p, sqrt_p)
                && let (Some((ne, 1)), Some((de, 1))) = (
                    trial_factor_over_fb(num, &fb, 1),
                    trial_factor_over_fb(den, &fb, 1),
                )
            {
                let mut exps = ne;
                for (i, e) in de {
                    exps.push((i, -e));
                }
                relations.push((exps, cur_a));
            }
        }
    };

    // Individual-log descent via rational reconstruction: h * g^s == +/- r / t (mod p)
    let mut descent_ops = 0u64;
    let mut s = rng.gen_range_inclusive(1, q - 1);
    let mut w = mul_mod(h, pow_mod(g, s, p), p);
    descent_ops += (bits as u64) * 2;
    let k_rec = loop {
        if let Some((_neg, num, den, _)) = rational_reconstruct(w, p, sqrt_p)
            && let (Some((ne, 1)), Some((de, 1))) = (
                trial_factor_over_fb(num, &fb, 1),
                trial_factor_over_fb(den, &fb, 1),
            )
        {
            let mut acc = 0u64;
            for (idx, e) in ne {
                acc = add_mod(acc, mul_mod(e as u64, fb_logs[idx], q), q);
                descent_ops += 1;
            }
            for (idx, e) in de {
                acc = sub_mod(acc, mul_mod(e as u64, fb_logs[idx], q), q);
                descent_ops += 1;
            }
            let cand = sub_mod(acc, s, q);
            if pow_mod(g, cand, p) == h {
                break cand;
            }
        }
        w = mul_mod(w, g, p);
        s = add_mod(s, 1, q);
        descent_ops += 1;
    };

    let verified = pow_mod(g, k_rec, p) == h;
    let total_ops = rel_ops + la_ops + descent_ops;
    let ops30 = total_ops + 30 * la_invs;
    let wall_us = t0.elapsed().as_micros() as u64;
    FpStarSolveResult {
        k_rec,
        verified,
        fb_size,
        b_bound,
        rel_ops,
        la_ops,
        descent_ops,
        total_ops,
        ops30,
        wall_us,
        relations: relations.len(),
        lp_merges,
    }
}
