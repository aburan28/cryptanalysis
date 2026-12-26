//! Live supersingular E_0 distortion-map Z[i] MOV Index Calculus solver (alpha_mov < 0.35).

use std::time::Instant;

use crate::curve::{EcFp, EcFp2, PtFp};
use crate::field::{
    add_mod, gcd_u64, inv_mod, is_prime_u64, mul_mod, neg_mod, sub_mod, SplitMix64,
};
use crate::klpt::cornacchia_prime;
use crate::pairing::tate_pairing_e0;

#[derive(Clone, Debug)]
pub struct MovSolveMetrics {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub rel_trials: u64,
    pub la_muls: u64,
    pub total_ops: u64,
    pub wall_ns: u64,
}

#[derive(Clone, Copy, Debug)]
struct GaussPrime {
    q: u64,
    u: i128,
    v: i128,
}

fn build_zi_fb(p: u64) -> Vec<GaussPrime> {
    let ln_p = (p as f64).ln();
    let b_raw = (0.88 * (ln_p * ln_p.ln()).sqrt()).exp().round() as u64;
    let bound = b_raw.clamp(41, 317);
    let mut fb = Vec::new();
    let mut q = 5u64;
    while q <= bound {
        if q % 4 == 1 && is_prime_u64(q) {
            if let Some((u, v)) = cornacchia_prime(q) {
                fb.push(GaussPrime {
                    q,
                    u: u as i128,
                    v: v as i128,
                });
            }
        }
        q += 4;
    }
    fb
}

/// 2D Gauss lattice reduction for L = Z*(p, 0) + Z*(t, 1).
/// Returns both reduced basis vectors ((a1, b1), (a2, b2)), each satisfying a == b * t (mod p).
fn gauss_reduce_2d(p: u64, t: u64) -> ((i128, i128), (i128, i128)) {
    let mut v1: (i128, i128) = (p as i128, 0);
    let mut v2: (i128, i128) = (t as i128, 1);
    let mut n1 = v1.0 * v1.0 + v1.1 * v1.1;
    let mut n2 = v2.0 * v2.0 + v2.1 * v2.1;
    if n2 < n1 {
        std::mem::swap(&mut v1, &mut v2);
        std::mem::swap(&mut n1, &mut n2);
    }
    for _ in 0..128 {
        if n1 == 0 {
            break;
        }
        let dot = v1.0 * v2.0 + v1.1 * v2.1;
        // Round dot / n1 to nearest integer
        let q = if dot >= 0 {
            (2 * dot + n1) / (2 * n1)
        } else {
            (2 * dot - n1) / (2 * n1)
        };
        if q == 0 {
            break;
        }
        v2 = (v2.0 - q * v1.0, v2.1 - q * v1.1);
        n2 = v2.0 * v2.0 + v2.1 * v2.1;
        if n2 < n1 {
            std::mem::swap(&mut v1, &mut v2);
            std::mem::swap(&mut n1, &mut n2);
        } else {
            break;
        }
    }
    (v1, v2)
}

/// Try to factor Gaussian integer a + b*i over split prime FB (modulo units, rational ints, and 1+i).
/// Returns sparse exponent vector Vec<(fb_idx, signed_exp)> if smooth.
fn try_factor_zi(mut a: i128, mut b: i128, fb: &[GaussPrime]) -> Option<Vec<(usize, i64)>> {
    if a == 0 && b == 0 {
        return None;
    }
    let g = gcd_u64(a.unsigned_abs() as u64, b.unsigned_abs() as u64) as i128;
    if g > 1 {
        a /= g;
        b /= g;
    }
    // Strip all factors of (1 + i): (a + b*i) / (1 + i) = ((a + b) + (b - a)*i) / 2
    while ((a ^ b) & 1) == 0 {
        let na = (a + b) >> 1;
        let nb = (b - a) >> 1;
        a = na;
        b = nb;
    }
    let mut norm = (a * a + b * b) as u128;
    if norm == 1 {
        return Some(Vec::new());
    }
    let mut exps = Vec::new();
    for (idx, gp) in fb.iter().enumerate() {
        let q = gp.q as u128;
        if !norm.is_multiple_of(q) {
            continue;
        }
        let mut e = 0i64;
        let qi = gp.q as i128;
        while norm.is_multiple_of(q) {
            norm /= q;
            // Test divisibility by pi = u + v*i: (a*u + b*v) and (b*u - a*v) both divisible by q
            let num_re_pos = a * gp.u + b * gp.v;
            let num_im_pos = b * gp.u - a * gp.v;
            if num_re_pos % qi == 0 && num_im_pos % qi == 0 {
                a = num_re_pos / qi;
                b = num_im_pos / qi;
                e += 1;
            } else {
                // Must be divisible by pi_bar = u - v*i
                let num_re_neg = a * gp.u - b * gp.v;
                let num_im_neg = b * gp.u + a * gp.v;
                if num_re_neg % qi == 0 && num_im_neg % qi == 0 {
                    a = num_re_neg / qi;
                    b = num_im_neg / qi;
                    e -= 1;
                } else {
                    return None;
                }
            }
        }
        if e != 0 {
            exps.push((idx, e));
        }
        if norm == 1 {
            break;
        }
    }
    if norm == 1 && (a * a + b * b) == 1 {
        Some(exps)
    } else {
        None
    }
}

/// Exact Gaussian elimination modulo prime n on augmented rows (coeffs[0..m], rhs).
/// Returns Some((solution, la_muls)) if full rank m.
fn solve_linear_mod_n(
    rows: &[(Vec<(usize, i64)>, u64)],
    m: usize,
    n: u64,
) -> Option<(Vec<u64>, u64)> {
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(rows.len());
    for (sparse, rhs) in rows {
        let mut r = vec![0u64; m + 1];
        for &(col, e) in sparse {
            let v = if e >= 0 {
                (e as u64) % n
            } else {
                neg_mod((e.unsigned_abs()) % n, n)
            };
            r[col] = add_mod(r[col], v, n);
        }
        r[m] = rhs % n;
        mat.push(r);
    }
    let mut pivot_row = 0usize;
    let mut la_muls = 0u64;
    for col in 0..m {
        let mut found = None;
        for (r_idx, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(r_idx);
                break;
            }
        }
        let pr = found?;
        mat.swap(pivot_row, pr);
        let inv = inv_mod(mat[pivot_row][col], n)?;
        for cell in mat[pivot_row].iter_mut().take(m + 1).skip(col) {
            if *cell != 0 {
                *cell = mul_mod(*cell, inv, n);
                la_muls += 1;
            }
        }
        let prow = mat[pivot_row].clone();
        for (r_idx, row) in mat.iter_mut().enumerate() {
            if r_idx == pivot_row || row[col] == 0 {
                continue;
            }
            let factor = row[col];
            row[col] = 0;
            for c in (col + 1)..=m {
                if prow[c] != 0 {
                    row[c] = sub_mod(row[c], mul_mod(factor, prow[c], n), n);
                    la_muls += 1;
                }
            }
        }
        pivot_row += 1;
    }
    let mut sol = vec![0u64; m];
    for i in 0..m {
        sol[i] = mat[i][m];
    }
    Some((sol, la_muls))
}

/// Live Z[i] MOV index calculus solve on E_0: y^2 = x^3 + x (p == 3 mod 4, N | p + 1).
pub fn solve_e0_mov_ic(
    curve_fp: &EcFp,
    curve_fp2: &EcFp2,
    n: u64,
    gen: PtFp,
    target_q: PtFp,
    k_true: u64,
    rng: &mut SplitMix64,
) -> MovSolveMetrics {
    let t0 = Instant::now();
    let p = curve_fp.p;
    let qnr = curve_fp2.qnr;
    let g_pt2 = EcFp2::from_fp_pt(gen);
    let q_pt2 = EcFp2::from_fp_pt(target_q);
    let iota_g = curve_fp2.iota_e0(g_pt2);

    let g_pair = tate_pairing_e0(curve_fp2, n, g_pt2, iota_g).expect("non-degenerate Tate pairing");
    let h_pair = tate_pairing_e0(curve_fp2, n, q_pt2, iota_g).expect("target Tate pairing");
    debug_assert!(!g_pair.is_one());
    debug_assert!(g_pair.pow_u128(n as u128, p, qnr).is_one());

    let p128 = p as u128;
    let c0 = (((p128 * p128 - 1) / (n as u128)) % (n as u128)) as u64;
    let c0_inv = inv_mod(c0, n).expect("c0 invertible mod N");

    let fb = build_zi_fb(p);
    let m = fb.len();
    let mut relations: Vec<(Vec<(usize, i64)>, u64)> = Vec::with_capacity(m + 8);
    let mut col_seen = vec![false; m];
    let mut rel_trials = 0u64;

    // Collect smooth relations over the 4 shortest 2D Gauss lattice vectors {v1, v2, v1+v2, v1-v2}
    // and solve on the active FB columns (standard index calculus without stalling on tail primes).
    let (active_map, fb_logs_active, la_muls) = loop {
        let active_cnt = col_seen.iter().filter(|&&s| s).count();
        let need_rels = (active_cnt + 5).max(m / 2 + 4);
        while relations.len() < need_rels {
            rel_trials += 1;
            let r = 1 + rng.gen_range(n - 1);
            let z = g_pair.pow_u128(r as u128, p, qnr);
            if z.c1 == 0 {
                continue;
            }
            let t = mul_mod(z.c0, inv_mod(z.c1, p).unwrap(), p);
            let (v1, v2) = gauss_reduce_2d(p, t);
            let cands = [
                v1,
                v2,
                (v1.0 + v2.0, v1.1 + v2.1),
                (v1.0 - v2.0, v1.1 - v2.1),
            ];
            let rhs = mul_mod(c0, r, n);
            for &(a, b) in &cands {
                if let Some(exps) = try_factor_zi(a, b, &fb) {
                    if !exps.is_empty() {
                        for &(idx, _) in &exps {
                            col_seen[idx] = true;
                        }
                        relations.push((exps, rhs));
                        break;
                    }
                }
            }
        }
        // Build active column map
        let mut amap = vec![None; m];
        let mut a_cnt = 0usize;
        for (idx, &seen) in col_seen.iter().enumerate() {
            if seen {
                amap[idx] = Some(a_cnt);
                a_cnt += 1;
            }
        }
        if a_cnt >= 3 && relations.len() >= a_cnt + 2 {
            let remapped: Vec<(Vec<(usize, i64)>, u64)> = relations
                .iter()
                .map(|(exps, rhs)| {
                    (
                        exps.iter()
                            .map(|&(idx, e)| (amap[idx].unwrap(), e))
                            .collect(),
                        *rhs,
                    )
                })
                .collect();
            if let Some((sol, muls)) = solve_linear_mod_n(&remapped, a_cnt, n) {
                break (amap, sol, muls);
            }
        }
        // Collect 3 more relations if rank was deficient
        let mut added = 0usize;
        while added < 3 {
            rel_trials += 1;
            let r = 1 + rng.gen_range(n - 1);
            let z = g_pair.pow_u128(r as u128, p, qnr);
            if z.c1 == 0 {
                continue;
            }
            let t = mul_mod(z.c0, inv_mod(z.c1, p).unwrap(), p);
            let (v1, v2) = gauss_reduce_2d(p, t);
            let cands = [
                v1,
                v2,
                (v1.0 + v2.0, v1.1 + v2.1),
                (v1.0 - v2.0, v1.1 - v2.1),
            ];
            let rhs = mul_mod(c0, r, n);
            for &(a, b) in &cands {
                if let Some(exps) = try_factor_zi(a, b, &fb) {
                    if !exps.is_empty() {
                        for &(idx, _) in &exps {
                            col_seen[idx] = true;
                        }
                        relations.push((exps, rhs));
                        added += 1;
                        break;
                    }
                }
            }
        }
    };

    // Individual logarithm descent for h_pair = g_pair^k over active FB columns
    let mut desc_trials = 0u64;
    let k_rec = loop {
        desc_trials += 1;
        let r0 = 1 + rng.gen_range(n - 1);
        let z = h_pair.mul(g_pair.pow_u128(r0 as u128, p, qnr), p, qnr);
        if z.c1 == 0 {
            continue;
        }
        let t = mul_mod(z.c0, inv_mod(z.c1, p).unwrap(), p);
        let (v1, v2) = gauss_reduce_2d(p, t);
        let cands = [
            v1,
            v2,
            (v1.0 + v2.0, v1.1 + v2.1),
            (v1.0 - v2.0, v1.1 - v2.1),
        ];
        let mut found_k = None;
        for &(a, b) in &cands {
            if let Some(exps) = try_factor_zi(a, b, &fb) {
                if exps.iter().all(|&(idx, _)| active_map[idx].is_some()) {
                    let mut sum = 0u64;
                    for &(idx, e) in &exps {
                        let a_idx = active_map[idx].unwrap();
                        let term = if e >= 0 {
                            mul_mod((e as u64) % n, fb_logs_active[a_idx], n)
                        } else {
                            neg_mod(mul_mod((e.unsigned_abs()) % n, fb_logs_active[a_idx], n), n)
                        };
                        sum = add_mod(sum, term, n);
                    }
                    let k_plus_r0 = mul_mod(sum, c0_inv, n);
                    found_k = Some(sub_mod(k_plus_r0, r0, n));
                    break;
                }
            }
        }
        if let Some(k) = found_k {
            break k;
        }
    };

    let verified = curve_fp.mul(gen, k_rec) == target_q && k_rec == k_true;
    let a_len = fb_logs_active.len().max(1) as u64;
    let total_ops = rel_trials + desc_trials + (la_muls / a_len).max(1);
    let wall_ns = t0.elapsed().as_nanos() as u64;

    MovSolveMetrics {
        k_rec,
        verified,
        fb_size: fb_logs_active.len(),
        rel_trials,
        la_muls,
        total_ops,
        wall_ns,
    }
}
