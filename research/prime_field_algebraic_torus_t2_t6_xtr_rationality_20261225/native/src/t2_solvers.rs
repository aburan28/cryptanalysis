#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

use crate::arith::{
    add_mod, cornacchia_two_squares, half_gcd_cayley_basis, inv_mod, mul_mod, sieve_primes,
    sub_mod,
};
use crate::prng::SplitMix64;
use crate::torus::{cayley_inverse, cayley_projective, Fp2};

/// Factor-base prime `pi = a + b i` in `Z[i]` with norm `ell = a^2 + b^2 == 1 mod 4`.
#[derive(Clone, Debug)]
pub struct GaussFbPrime {
    pub ell: u64,
    pub r_ell: u64, // a * b^{-1} mod ell, satisfies r_ell^2 == -1 mod ell
    pub beta4: Fp2, // ((a + b i)/(a - b i))^4 in G_q
}

#[derive(Clone, Debug)]
pub struct T2SolveResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub group_ops: u64,
    pub ops30: u64,
    pub wall_us: u64,
}

/// Build the first `fb_size` Gaussian primes with rational norm `ell == 1 mod 4` (`ell < p`).
pub fn build_gaussian_fb(fb_size: usize, p: u64) -> Vec<GaussFbPrime> {
    let mut limit = (fb_size * 30).max(200);
    loop {
        let primes = sieve_primes(limit);
        let mut fb = Vec::with_capacity(fb_size);
        for ell in primes {
            if ell % 4 == 1 && ell < p {
                let (a, b, r_ell) = cornacchia_two_squares(ell);
                let beta = cayley_projective(a as i64, b, p);
                let beta4 = beta.sq(p).sq(p);
                fb.push(GaussFbPrime {
                    ell,
                    r_ell,
                    beta4,
                });
                if fb.len() == fb_size {
                    return fb;
                }
            }
        }
        limit *= 2;
    }
}

/// Choose `L_{p^2}[1/2]` factor-base size for bit length `b` of prime `p = 4q - 1`.
pub fn tuned_t2_fb_size(bits: u32) -> usize {
    match bits {
        0..=16 => 6,
        17..=18 => 7,
        19..=20 => 9,
        21..=22 => 12,
        23..=24 => 15,
        25..=26 => 19,
        27..=28 => 23,
        29..=30 => 28,
        _ => 36,
    }
}

/// Montgomery batch inversion modulo `p`. Returns `invs` with `invs[i] = vals[i]^{-1} mod p`
/// (or `0` if `vals[i] == 0`), plus `(mul_count, inv_count)`.
fn batch_inv_mod(vals: &[u64], p: u64) -> (Vec<u64>, u64, u64) {
    let n = vals.len();
    if n == 0 {
        return (Vec::new(), 0, 0);
    }
    let mut prefix = vec![1u64; n];
    let mut acc = 1u64;
    let mut muls = 0u64;
    for i in 0..n {
        if vals[i] != 0 {
            prefix[i] = acc;
            acc = mul_mod(acc, vals[i], p);
            muls += 1;
        }
    }
    let mut inv_acc = inv_mod(acc, p).unwrap_or(0);
    let mut out = vec![0u64; n];
    for i in (0..n).rev() {
        if vals[i] != 0 {
            out[i] = mul_mod(inv_acc, prefix[i], p);
            inv_acc = mul_mod(inv_acc, vals[i], p);
            muls += 2;
        }
    }
    (out, muls, 1)
}

/// Try factoring `u + c i` (norm `u^2 + c^2`) over `fb` with optional `1LP` bound `b_lp`.
/// Returns `(Option<sparse_row>, Option<(large_prime, lp_sign)>, div_steps)`.
#[allow(clippy::type_complexity)]
fn factor_gaussian_norm(
    u: i64,
    c: u64,
    fb: &[GaussFbPrime],
    b_lp: u64,
) -> (Option<Vec<(usize, i64)>>, Option<(u64, i8)>, u64) {
    let norm128 = (u as i128) * (u as i128) + (c as i128) * (c as i128);
    if norm128 <= 1 {
        return (Some(Vec::new()), None, 1);
    }
    let mut rem = norm128 as u64;
    // Strip ramified prime (1 + i), since ((1 + i)/(1 - i))^4 = i^4 = 1 mod q.
    rem >>= rem.trailing_zeros();
    let mut row: Vec<(usize, i64)> = Vec::new();
    let mut steps = 0u64;
    for (idx, fbp) in fb.iter().enumerate() {
        let ell = fbp.ell;
        steps += 1;
        if rem.is_multiple_of(ell) {
            let mut e = 0i64;
            while rem.is_multiple_of(ell) {
                rem /= ell;
                e += 1;
            }
            let u_mod = u.rem_euclid(ell as i64) as u64;
            let cr = mul_mod(c % ell, fbp.r_ell, ell);
            let signed_e = if u_mod == cr { e } else { -e };
            row.push((idx, signed_e));
            if rem == 1 {
                return (Some(row), None, steps);
            }
        }
        if ell * ell > rem {
            // rem > 1 has no prime factor <= ell, so rem is guaranteed prime!
            if let Ok(pos) = fb.binary_search_by_key(&rem, |x| x.ell) {
                let u_mod = u.rem_euclid(rem as i64) as u64;
                let cr = mul_mod(c % rem, fb[pos].r_ell, rem);
                let signed_e = if u_mod == cr { 1i64 } else { -1i64 };
                row.push((pos, signed_e));
                return (Some(row), None, steps + 1);
            }
            break;
        }
    }
    if rem == 1 {
        return (Some(row), None, steps);
    }
    if b_lp > 0 && rem <= b_lp {
        let u_mod = u.rem_euclid(rem as i64) as u64;
        if let Some(c_inv) = inv_mod(c % rem, rem) {
            let r = mul_mod(u_mod, c_inv, rem);
            let lp_sign = if r < rem - r { 1i8 } else { -1i8 };
            return (Some(row), Some((rem, lp_sign)), steps + 1);
        }
    }
    (None, None, steps)
}

/// Convert signed integer row into canonical sparse `mod q` row sorted by column index.
fn normalize_row_mod_q(raw: &[(usize, i64)], q: u64) -> Vec<(usize, u64)> {
    let mut map: Vec<(usize, i64)> = raw.to_vec();
    map.sort_unstable_by_key(|&(c, _)| c);
    let mut out: Vec<(usize, u64)> = Vec::new();
    let mut i = 0;
    while i < map.len() {
        let col = map[i].0;
        let mut acc = 0i128;
        while i < map.len() && map[i].0 == col {
            acc += map[i].1 as i128;
            i += 1;
        }
        let v = acc.rem_euclid(q as i128) as u64;
        if v != 0 {
            out.push((col, v));
        }
    }
    out
}

/// Exact sparse Markowitz Gaussian elimination modulo prime `q`, solving
/// every uniquely determined column (avoiding coupon-collector stalls on rare tail primes).
/// Returns `(solved_logs, solved_mask, la_ops)`.
fn solve_sparse_active_mod_q(
    rows_in: &[(Vec<(usize, u64)>, u64)],
    ncols: usize,
    q: u64,
) -> (Vec<u64>, Vec<bool>, u64) {
    let mut rows: Vec<(Vec<(usize, u64)>, u64)> = rows_in.to_vec();
    let mut used_row = vec![false; rows.len()];
    let mut used_col = vec![false; ncols];
    let mut pivot_order: Vec<(usize, usize)> = Vec::with_capacity(ncols);
    let mut la_ops = 0u64;

    for _step in 0..ncols {
        let mut col_counts = vec![0usize; ncols];
        for (r_idx, (r, _)) in rows.iter().enumerate() {
            if used_row[r_idx] {
                continue;
            }
            for &(c, _) in r {
                if !used_col[c] {
                    col_counts[c] += 1;
                }
            }
        }
        let mut best: Option<(usize, usize, usize)> = None;
        for (r_idx, (r, _)) in rows.iter().enumerate() {
            if used_row[r_idx] || r.is_empty() {
                continue;
            }
            let r_nnz = r.len();
            for &(c, _) in r {
                if used_col[c] {
                    continue;
                }
                let score = (r_nnz - 1) * (col_counts[c].saturating_sub(1));
                if best.is_none_or(|(_, _, bs)| score < bs) {
                    best = Some((r_idx, c, score));
                    if score == 0 {
                        break;
                    }
                }
            }
            if best.is_some_and(|(_, _, bs)| bs == 0) {
                break;
            }
        }
        let Some((p_row, p_col, _)) = best else {
            break;
        };
        used_row[p_row] = true;
        used_col[p_col] = true;
        pivot_order.push((p_row, p_col));

        let p_coeff = rows[p_row]
            .0
            .iter()
            .find(|&&(c, _)| c == p_col)
            .map(|&(_, v)| v)
            .expect("pivot col in pivot row");
        let p_inv = inv_mod(p_coeff, q).expect("q prime");
        la_ops += 1;
        if p_inv != 1 {
            for (_, v) in &mut rows[p_row].0 {
                *v = mul_mod(*v, p_inv, q);
                la_ops += 1;
            }
            rows[p_row].1 = mul_mod(rows[p_row].1, p_inv, q);
            la_ops += 1;
        }
        let pivot_vec = rows[p_row].0.clone();
        let pivot_rhs = rows[p_row].1;

        for r_idx in 0..rows.len() {
            if used_row[r_idx] {
                continue;
            }
            let factor = match rows[r_idx].0.iter().find(|&&(c, _)| c == p_col) {
                Some(&(_, v)) => v,
                None => continue,
            };
            let new_rhs = sub_mod(rows[r_idx].1, mul_mod(factor, pivot_rhs, q), q);
            la_ops += 1;
            let mut merged: Vec<(usize, u64)> =
                Vec::with_capacity(rows[r_idx].0.len() + pivot_vec.len());
            let mut i = 0;
            let mut j = 0;
            let a = &rows[r_idx].0;
            let b = &pivot_vec;
            while i < a.len() && j < b.len() {
                if a[i].0 < b[j].0 {
                    merged.push(a[i]);
                    i += 1;
                } else if b[j].0 < a[i].0 {
                    let sub_v = mul_mod(factor, b[j].1, q);
                    let nv = if sub_v == 0 { 0 } else { q - sub_v };
                    la_ops += 1;
                    if nv != 0 {
                        merged.push((b[j].0, nv));
                    }
                    j += 1;
                } else {
                    let sub_v = mul_mod(factor, b[j].1, q);
                    let nv = sub_mod(a[i].1, sub_v, q);
                    la_ops += 1;
                    if nv != 0 {
                        merged.push((a[i].0, nv));
                    }
                    i += 1;
                    j += 1;
                }
            }
            while i < a.len() {
                merged.push(a[i]);
                i += 1;
            }
            while j < b.len() {
                let sub_v = mul_mod(factor, b[j].1, q);
                let nv = if sub_v == 0 { 0 } else { q - sub_v };
                la_ops += 1;
                if nv != 0 {
                    merged.push((b[j].0, nv));
                }
                j += 1;
            }
            rows[r_idx] = (merged, new_rhs);
        }
    }

    // Back-substitution in reverse pivot order; a pivot column is uniquely determined
    // iff every other column appearing in its row is already uniquely determined.
    let mut sol = vec![0u64; ncols];
    let mut solved = vec![false; ncols];
    for &(p_row, p_col) in pivot_order.iter().rev() {
        let mut all_known = true;
        for &(c, _) in &rows[p_row].0 {
            if c != p_col && !solved[c] {
                all_known = false;
                break;
            }
        }
        if !all_known {
            continue;
        }
        let mut rhs = rows[p_row].1;
        for &(c, v) in &rows[p_row].0 {
            if c != p_col {
                rhs = sub_mod(rhs, mul_mod(v, sol[c], q), q);
                la_ops += 1;
            }
        }
        sol[p_col] = rhs;
        solved[p_col] = true;
    }
    (sol, solved, la_ops)
}

/// Live zero-dep `Z[i]` Gaussian-integer `L_{p^2}[1/2]` index calculus solver in
/// the prime-order subgroup `G_q \subset T_2(F_p)` (`p = 4q - 1`).
pub fn solve_t2_zi_ic(
    p: u64,
    q: u64,
    g: Fp2,
    h: Fp2,
    bits: u32,
    rng: &mut SplitMix64,
) -> T2SolveResult {
    let t0 = Instant::now();
    let fb_size = tuned_t2_fb_size(bits);
    let fb = build_gaussian_fb(fb_size, p);
    let b_max = fb.last().map(|x| x.ell).unwrap_or(5);
    let b_lp = (b_max * 60).min(b_max * b_max - 1);

    type PartialRel = (Vec<(usize, i64)>, u64, i8);
    let mut relations: Vec<(Vec<(usize, u64)>, u64)> = Vec::with_capacity(fb_size + 32);
    let mut partials: HashMap<u64, PartialRel> = HashMap::new();
    let mut group_ops = 0u64;
    let mut fp_muls = 0u64;
    let mut fp_invs = 0u64;
    let mut aux_steps = 0u64;

    const BATCH: usize = 32;
    const COMBOS: [(i64, i64); 4] = [(1, 0), (0, 1), (1, 1), (1, -1)];
    let norm_cap: i128 = 2 * (p as i128);
    let mut cur_a = rng.gen_in(1, q);
    let mut cur_alpha = g.pow_u64(cur_a, p);
    group_ops += bits as u64;
    fp_muls += 3 * (bits as u64);

    let min_solved = (fb_size * 3).div_ceil(4).max(4);
    let mut target_rels = fb_size + 4;
    let mut total_la_ops = 0u64;
    let (logs, solved_mask): (Vec<u64>, Vec<bool>) = loop {
        while relations.len() < target_rels {
            let mut batch_a = [0u64; BATCH];
            let mut batch_y = [0u64; BATCH];
            let mut batch_den = [0u64; BATCH];
            let mut b_len = 0usize;
            while b_len < BATCH {
                cur_a += 1;
                if cur_a >= q {
                    cur_a = 1;
                    cur_alpha = g;
                } else {
                    cur_alpha = cur_alpha.mul(g, p);
                    group_ops += 1;
                    fp_muls += 3;
                }
                if cur_alpha == Fp2::one() {
                    continue;
                }
                batch_a[b_len] = cur_a;
                batch_y[b_len] = cur_alpha.c1;
                batch_den[b_len] = sub_mod(1, cur_alpha.c0, p);
                b_len += 1;
            }
            let (invs, bm, bi) = batch_inv_mod(&batch_den[..b_len], p);
            fp_muls += bm;
            fp_invs += bi;

            for i in 0..b_len {
                let t = mul_mod(batch_y[i], invs[i], p);
                fp_muls += 1;
                let ((u1, c1), (u2, c2), hg_steps) = half_gcd_cayley_basis(t, p);
                aux_steps += hg_steps;
                for &(m, n) in &COMBOS {
                    let raw_u = m * u1 + n * u2;
                    let raw_c = m * c1 + n * c2;
                    if raw_c == 0 || raw_c.unsigned_abs() >= p {
                        continue;
                    }
                    let cand_norm = (raw_u as i128) * (raw_u as i128)
                        + (raw_c as i128) * (raw_c as i128);
                    if cand_norm > norm_cap {
                        continue;
                    }
                    let (u, c) = if raw_c > 0 {
                        (raw_u, raw_c as u64)
                    } else {
                        (-raw_u, (-raw_c) as u64)
                    };
                    let (opt_row, opt_lp, dsteps) = factor_gaussian_norm(u, c, &fb, b_lp);
                    aux_steps += dsteps;
                    if let Some(raw_row) = opt_row {
                        if let Some((lp, lp_sign)) = opt_lp {
                            if let Some((prev_row, prev_a, prev_sign)) = partials.get(&lp) {
                                let mut combined = raw_row;
                                let merged_a = if *prev_sign == lp_sign {
                                    for &(col, e) in prev_row {
                                        combined.push((col, -e));
                                    }
                                    sub_mod(batch_a[i], *prev_a, q)
                                } else {
                                    for &(col, e) in prev_row {
                                        combined.push((col, e));
                                    }
                                    add_mod(batch_a[i], *prev_a, q)
                                };
                                let norm_row = normalize_row_mod_q(&combined, q);
                                if !norm_row.is_empty() {
                                    relations.push((norm_row, merged_a));
                                    if relations.len() >= target_rels {
                                        break;
                                    }
                                }
                            } else {
                                partials.insert(lp, (raw_row, batch_a[i], lp_sign));
                            }
                        } else {
                            let norm_row = normalize_row_mod_q(&raw_row, q);
                            if !norm_row.is_empty() {
                                relations.push((norm_row, batch_a[i]));
                                if relations.len() >= target_rels {
                                    break;
                                }
                            }
                        }
                    }
                }
                if relations.len() >= target_rels {
                    break;
                }
            }
        }

        let (sol, mask, la_ops) = solve_sparse_active_mod_q(&relations, fb_size, q);
        total_la_ops += la_ops;
        let solved_cnt = mask.iter().filter(|&&b| b).count();
        if solved_cnt >= min_solved {
            break (sol, mask);
        }
        target_rels += 8;
    };

    // Algebraic self-verification of every solved factor-base logarithm: g^{4 L_j} == beta4[j].
    let g4 = g.sq(p).sq(p);
    for (j, fbp) in fb.iter().enumerate() {
        if solved_mask[j] {
            debug_assert_eq!(
                g4.pow_u64(logs[j], p),
                fbp.beta4,
                "FB log mismatch at j={j} ell={}",
                fbp.ell
            );
        }
    }

    // Individual-log descent: find s >= 0 so that h * g^s is smooth over solved FB
    // (or hits a stored 1LP partial whose FB primes are all solved).
    let mut s = 0u64;
    let mut cur_gamma = h;
    let recovered_k: u64 = 'descent: loop {
        let mut batch_s = [0u64; BATCH];
        let mut batch_y = [0u64; BATCH];
        let mut batch_den = [0u64; BATCH];
        let mut b_len = 0usize;
        while b_len < BATCH {
            if cur_gamma != Fp2::one() {
                batch_s[b_len] = s;
                batch_y[b_len] = cur_gamma.c1;
                batch_den[b_len] = sub_mod(1, cur_gamma.c0, p);
                b_len += 1;
            } else {
                break 'descent (q - (s % q)) % q;
            }
            s += 1;
            cur_gamma = cur_gamma.mul(g, p);
            group_ops += 1;
            fp_muls += 3;
        }
        let (invs, bm, bi) = batch_inv_mod(&batch_den[..b_len], p);
        fp_muls += bm;
        fp_invs += bi;
        for i in 0..b_len {
            let t = mul_mod(batch_y[i], invs[i], p);
            fp_muls += 1;
            let ((u1, c1), (u2, c2), hg_steps) = half_gcd_cayley_basis(t, p);
            aux_steps += hg_steps;
            for &(m, n) in &COMBOS {
                let raw_u = m * u1 + n * u2;
                let raw_c = m * c1 + n * c2;
                if raw_c == 0 || raw_c.unsigned_abs() >= p {
                    continue;
                }
                let (u, c) = if raw_c > 0 {
                    (raw_u, raw_c as u64)
                } else {
                    (-raw_u, (-raw_c) as u64)
                };
                let (opt_row, opt_lp, dsteps) = factor_gaussian_norm(u, c, &fb, b_lp);
                aux_steps += dsteps;
                if let Some(raw_row) = opt_row {
                    if !raw_row.iter().all(|&(col, _)| solved_mask[col]) {
                        continue;
                    }
                    match opt_lp {
                        None => {
                            let mut sum_log = 0u64;
                            for (col, e) in raw_row {
                                let e_mod = e.rem_euclid(q as i64) as u64;
                                sum_log = add_mod(sum_log, mul_mod(e_mod, logs[col], q), q);
                            }
                            let k_rec = sub_mod(sum_log, batch_s[i] % q, q);
                            break 'descent k_rec;
                        }
                        Some((lp, lp_sign)) => {
                            if let Some((prev_row, prev_a, prev_sign)) = partials.get(&lp) {
                                if prev_row.iter().all(|&(col, _)| solved_mask[col]) {
                                    let mut combined = raw_row;
                                    let eff_rhs = if *prev_sign == lp_sign {
                                        for &(col, e) in prev_row {
                                            combined.push((col, -e));
                                        }
                                        sub_mod(*prev_a, batch_s[i] % q, q)
                                    } else {
                                        for &(col, e) in prev_row {
                                            combined.push((col, e));
                                        }
                                        sub_mod(0, add_mod(*prev_a, batch_s[i] % q, q), q)
                                    };
                                    let mut sum_log = 0u64;
                                    for (col, e) in combined {
                                        let e_mod = e.rem_euclid(q as i64) as u64;
                                        sum_log =
                                            add_mod(sum_log, mul_mod(e_mod, logs[col], q), q);
                                    }
                                    let k_rec = add_mod(sum_log, eff_rhs, q);
                                    break 'descent k_rec;
                                }
                            }
                        }
                    }
                }
            }
        }
    };

    let verified = g.pow_u64(recovered_k, p) == h;
    let ops30 = fp_muls + 30 * fp_invs + total_la_ops + (aux_steps / 4);
    let wall_us = t0.elapsed().as_micros() as u64;

    T2SolveResult {
        recovered_k,
        verified,
        fb_size,
        group_ops: group_ops + total_la_ops,
        ops30,
        wall_us,
    }
}

/// Matched cold `W = 16`-walk distinguished-point Pollard rho in `G_q \subset T_2(F_p)`
/// with a `32`-entry `r`-adding step table.
pub fn solve_t2_rho_w16(
    p: u64,
    q: u64,
    g: Fp2,
    h: Fp2,
    rng: &mut SplitMix64,
) -> T2SolveResult {
    let t0 = Instant::now();
    const W: usize = 16;
    const R: usize = 32;
    let q_bits = 64 - q.leading_zeros();
    let dp_bits = (q_bits / 2).saturating_sub(5).clamp(1, 9);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut total_steps = 0u64;

    let recovered_k = loop {
        // Build 32-entry r-adding walk table.
        let mut step_a = [0u64; R];
        let mut step_b = [0u64; R];
        let mut step_elem = [Fp2::one(); R];
        for i in 0..R {
            let a = rng.gen_in(1, q);
            let b = rng.gen_in(1, q);
            step_a[i] = a;
            step_b[i] = b;
            step_elem[i] = g.pow_u64(a, p).mul(h.pow_u64(b, p), p);
        }

        // Initialize W = 16 independent walks.
        let mut cur_a = [0u64; W];
        let mut cur_b = [0u64; W];
        let mut cur_x = [Fp2::one(); W];
        for w in 0..W {
            let a = rng.gen_in(1, q);
            let b = rng.gen_in(1, q);
            cur_a[w] = a;
            cur_b[w] = b;
            cur_x[w] = g.pow_u64(a, p).mul(h.pow_u64(b, p), p);
        }

        let mut dps: HashMap<Fp2, (u64, u64)> = HashMap::new();
        let max_steps = ((q as f64).sqrt() * 24.0) as u64 + 10_000;
        let mut local_steps = 0u64;
        let mut found: Option<u64> = None;

        'walk: while local_steps < max_steps {
            for w in 0..W {
                let x = cur_x[w];
                // Partition by mixed bits of x.c0 ^ x.c1
                let idx = ((x.c0 ^ (x.c1.wrapping_mul(0x9e37))) as usize) & (R - 1);
                cur_x[w] = x.mul(step_elem[idx], p);
                cur_a[w] = add_mod(cur_a[w], step_a[idx], q);
                cur_b[w] = add_mod(cur_b[w], step_b[idx], q);
                total_steps += 1;
                local_steps += 1;

                if (cur_x[w].c0 & dp_mask) == 0 {
                    if let Some(&(a0, b0)) = dps.get(&cur_x[w]) {
                        let db = sub_mod(cur_b[w], b0, q);
                        if db != 0 {
                            let da = sub_mod(a0, cur_a[w], q);
                            if let Some(db_inv) = inv_mod(db, q) {
                                found = Some(mul_mod(da, db_inv, q));
                                break 'walk;
                            }
                        }
                    } else {
                        dps.insert(cur_x[w], (cur_a[w], cur_b[w]));
                    }
                }
            }
        }

        if let Some(k) = found {
            break k;
        }
    };

    let verified = g.pow_u64(recovered_k, p) == h;
    // Each T_2 step is 1 F_{p^2} mul = 3 F_p muls in ops30.
    let ops30 = total_steps * 3;
    let wall_us = t0.elapsed().as_micros() as u64;

    T2SolveResult {
        recovered_k,
        verified,
        fb_size: 0,
        group_ops: total_steps,
        ops30,
        wall_us,
    }
}

/// Verify an exact `Z[i] -> T_2(F_p)` smooth Gaussian factorization lift for `(u, c)` and `alpha`:
/// checks `alpha^4 == prod_j (beta4[j])^{signed_e_j}` in `G_q`.
pub fn verify_zi_t2_lift(alpha: Fp2, row: &[(usize, i64)], fb: &[GaussFbPrime], p: u64) -> bool {
    let lhs = alpha.sq(p).sq(p);
    let mut rhs = Fp2::one();
    for &(col, e) in row {
        let base = if e >= 0 {
            fb[col].beta4
        } else {
            fb[col].beta4.conj(p) // inverse in T_2(F_p) is exact conjugate!
        };
        let mag = e.unsigned_abs();
        rhs = rhs.mul(base.pow_u64(mag, p), p);
    }
    lhs == rhs
}

/// Helper to test affine Cayley lift `(t + i)/(t - i)` directly for Panel 2 smoothness audit.
pub fn verify_affine_cayley_t2_lift(t: u64, row: &[(usize, i64)], fb: &[GaussFbPrime], p: u64) -> bool {
    let alpha = cayley_projective(t as i64, 1, p);
    verify_zi_t2_lift(alpha, row, fb, p)
}

/// Helper to check whether `cayley_inverse` matches `(u, c)` projective Cayley lift.
pub fn verify_projective_cayley_eq(alpha: Fp2, u: i64, c: u64, p: u64) -> bool {
    if let Some(t) = cayley_inverse(alpha, p) {
        let lhs = (c as i128 * t as i128 - u as i128).rem_euclid(p as i128);
        lhs == 0 && cayley_projective(u, c, p) == alpha
    } else {
        false
    }
}
