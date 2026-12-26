//! Exact live DLP solvers:
//! 1. Exact sparse Wiedemann linear algebra over `F_N` (Berlekamp-Massey + kernel extraction)
//! 2. Gaudry-Theriault `1LP` + Wiedemann index calculus on genus-3 `JacOdd(F_q)` (`O(q^{4/3})`)
//! 3. GTTD `2LP` signed-cycle Gaudry-Theriault index calculus on genus-2 `JacEven2(F_p)` (`O(p^1)`)
//! 4. Matched `W = 16` Pollard rho (with negation where applicable) on `EcFp`, `EcFq3`, `JacOdd`, `JacEven2`.

use std::collections::HashMap;

use crate::field::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_sqrt, fp_sqrt_raw, fp_sub, poly_deg, poly_eval,
    poly_split_linear_roots, EcFp, EcPoint, FieldCounters, SplitMix64,
};
use crate::jac::{DivEven2, DivOdd, JacEven2, JacOdd};
use crate::weil_fq3::{EcFq3, EcFq3Point};

#[derive(Clone, Debug)]
pub struct SolveStats {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub la_ops30: u64,
    pub wall_ms: f64,
    pub relations: u64,
}

// ---------------------------------------------------------------------------
// Exact Sparse Wiedemann Linear Algebra over F_N
// ---------------------------------------------------------------------------

/// Sparse row: `(col_idx, coeff_mod_N)`
pub type SparseRow = Vec<(usize, u64)>;

fn sparse_matvec_t(
    rows: &[SparseRow],
    n_cols: usize,
    v: &[u64],
    modulus: u64,
    ctr: &mut FieldCounters,
) -> Vec<u64> {
    // Computes M * v where M = rows[0..n_cols] (square n_cols x n_cols) transposed:
    // (M^T * v)[c] = sum_r rows[r][c] * v[r]
    let mut out = vec![0u64; n_cols];
    for (r, row) in rows.iter().take(n_cols).enumerate() {
        let vr = v[r];
        if vr == 0 {
            continue;
        }
        for &(c, val) in row {
            let prod = fp_mul(val, vr, modulus, ctr);
            out[c] = fp_add(out[c], prod, modulus);
        }
    }
    out
}

/// Exact Berlekamp-Massey over `F_N`: returns connection polynomial `C(x) = [1, c_1, ..., c_L]`
/// such that `sum_{j=0}^L C[j] * s[i - j] == 0` for all `i >= L`.
fn berlekamp_massey(seq: &[u64], modulus: u64, ctr: &mut FieldCounters) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n];
        for i in 1..=l {
            if i < c.len() {
                let prod = fp_mul(c[i], seq[n - i], modulus, ctr);
                d = fp_add(d, prod, modulus);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let inv_bb = fp_inv(bb, modulus, ctr);
            let coef = fp_mul(d, inv_bb, modulus, ctr);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                let prod = fp_mul(coef, b[i], modulus, ctr);
                c[i + m] = fp_sub(c[i + m], prod, modulus);
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    c
}

/// Finds a nonzero left-kernel vector `v` of an `R x B` sparse matrix `rows` (`R > B`) over `F_N`
/// (`sum_i v[i] * rows[i] == 0 mod N`) using exact sparse Wiedemann (`O(B^2)` ops).
/// Falls back to sparse Gaussian elimination only if random projections hit a degenerate subspace.
pub fn find_left_kernel_wiedemann(
    rows: &[SparseRow],
    n_cols: usize,
    modulus: u64,
    rng: &mut SplitMix64,
    ctr: &mut FieldCounters,
) -> Option<Vec<u64>> {
    let n_rows = rows.len();
    assert!(n_rows > n_cols);
    let b = n_cols;
    if b == 0 {
        let mut v = vec![0u64; n_rows];
        v[0] = 1;
        return Some(v);
    }

    // Try up to 4 random Wiedemann projections to solve M^T y = rhs (where M = rows[0..b])
    for attempt in 0..4 {
        let extra_row_idx = b + (attempt % (n_rows - b));
        let mut rhs = vec![0u64; b];
        for &(c, val) in &rows[extra_row_idx] {
            if c < b {
                rhs[c] = fp_add(rhs[c], val, modulus);
            }
        }
        let u: Vec<u64> = (0..b).map(|_| 1 + rng.next_range(modulus - 1)).collect();

        // Build Krylov scalar sequence s_k = u . (M^T)^k rhs for k = 0 .. 2*b + 2
        let seq_len = 2 * b + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = rhs.clone();
        for _ in 0..seq_len {
            let mut dot = 0u64;
            for j in 0..b {
                if cur[j] != 0 {
                    dot = fp_add(dot, fp_mul(u[j], cur[j], modulus, ctr), modulus);
                }
            }
            seq.push(dot);
            cur = sparse_matvec_t(rows, b, &cur, modulus, ctr);
        }
        let conn = berlekamp_massey(&seq, modulus, ctr);
        let deg = conn.len() - 1;
        if deg == 0 {
            continue;
        }
        // Minimal polynomial p(t) = sum_{j=0}^deg conn[deg - j] * t^j
        // Constant term is conn[deg].
        let mut p_coeffs: Vec<u64> = conn.iter().rev().copied().collect();
        // Strip leading zeros if any
        while p_coeffs.len() > 1 && *p_coeffs.last().unwrap() == 0 {
            p_coeffs.pop();
        }
        let d_p = p_coeffs.len() - 1;
        if d_p == 0 {
            continue;
        }
        if p_coeffs[0] != 0 {
            // Solve M^T y = rhs: y = -p_0^{-1} * sum_{k=1}^{d_p} p_k (M^T)^{k-1} rhs
            let inv_p0 = fp_inv(p_coeffs[0], modulus, ctr);
            let neg_inv_p0 = fp_neg(inv_p0, modulus);
            let mut y = vec![0u64; b];
            let mut cur_v = rhs.clone();
            for &pk in p_coeffs.iter().skip(1) {
                if pk != 0 {
                    for j in 0..b {
                        if cur_v[j] != 0 {
                            let term = fp_mul(pk, cur_v[j], modulus, ctr);
                            y[j] = fp_add(y[j], term, modulus);
                        }
                    }
                }
                cur_v = sparse_matvec_t(rows, b, &cur_v, modulus, ctr);
            }
            for slot in &mut y {
                *slot = fp_mul(*slot, neg_inv_p0, modulus, ctr);
            }
            // Verify M^T y == rhs!
            let check = sparse_matvec_t(rows, b, &y, modulus, ctr);
            if check == rhs {
                let mut full_v = vec![0u64; n_rows];
                full_v[..b].copy_from_slice(&y);
                full_v[extra_row_idx] = modulus - 1;
                return Some(full_v);
            }
        } else {
            // M^T is singular: find smallest k0 >= 1 with p_coeffs[k0] != 0,
            // then w = sum_{k >= k0} p_k (M^T)^{k - k0} rhs satisfies (M^T)^{k0} w = 0
            if let Some(k0) = p_coeffs.iter().position(|&c| c != 0) {
                let mut w = vec![0u64; b];
                let mut cur_v = rhs.clone();
                for &pk in p_coeffs.iter().skip(k0) {
                    if pk != 0 {
                        for j in 0..b {
                            if cur_v[j] != 0 {
                                w[j] = fp_add(w[j], fp_mul(pk, cur_v[j], modulus, ctr), modulus);
                            }
                        }
                    }
                    cur_v = sparse_matvec_t(rows, b, &cur_v, modulus, ctr);
                }
                for _ in 0..k0 {
                    if w.iter().all(|&x| x == 0) {
                        break;
                    }
                    let next = sparse_matvec_t(rows, b, &w, modulus, ctr);
                    if next.iter().all(|&x| x == 0) {
                        let mut full_v = vec![0u64; n_rows];
                        full_v[..b].copy_from_slice(&w);
                        return Some(full_v);
                    }
                    w = next;
                }
            }
        }
    }

    // Exact sparse Gaussian fallback (only if all 4 Wiedemann projections missed rank-deficiency)
    let mut aug: Vec<(Vec<u64>, Vec<u64>)> = Vec::with_capacity(n_rows);
    for (r_idx, row) in rows.iter().enumerate() {
        let mut dense = vec![0u64; b];
        for &(c, val) in row {
            if c < b {
                dense[c] = fp_add(dense[c], val, modulus);
            }
        }
        let mut comb = vec![0u64; n_rows];
        comb[r_idx] = 1;
        aug.push((dense, comb));
    }
    let mut piv_row = 0usize;
    for col in 0..b {
        let Some(found) = (piv_row..n_rows).find(|&r| aug[r].0[col] != 0) else {
            continue;
        };
        aug.swap(piv_row, found);
        let inv_p = fp_inv(aug[piv_row].0[col], modulus, ctr);
        for c in col..b {
            if aug[piv_row].0[c] != 0 {
                aug[piv_row].0[c] = fp_mul(aug[piv_row].0[c], inv_p, modulus, ctr);
            }
        }
        for c in 0..n_rows {
            if aug[piv_row].1[c] != 0 {
                aug[piv_row].1[c] = fp_mul(aug[piv_row].1[c], inv_p, modulus, ctr);
            }
        }
        let (piv_d, piv_c) = aug[piv_row].clone();
        for (r, (row_d, row_c)) in aug.iter_mut().enumerate() {
            if r == piv_row || row_d[col] == 0 {
                continue;
            }
            let f = row_d[col];
            for c in col..b {
                if piv_d[c] != 0 {
                    row_d[c] = fp_sub(row_d[c], fp_mul(f, piv_d[c], modulus, ctr), modulus);
                }
            }
            for c in 0..n_rows {
                if piv_c[c] != 0 {
                    row_c[c] = fp_sub(row_c[c], fp_mul(f, piv_c[c], modulus, ctr), modulus);
                }
            }
        }
        piv_row += 1;
    }
    for (row_d, row_c) in aug.into_iter().skip(piv_row) {
        if row_d.iter().all(|&x| x == 0) && row_c.iter().any(|&x| x != 0) {
            return Some(row_c);
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Live Gaudry-Theriault 1LP + Wiedemann Index Calculus on Genus-3 JacOdd(F_q)
// ---------------------------------------------------------------------------

pub fn solve_jac3_gaudry_1lp_wiedemann(
    jac: &JacOdd,
    order_n: u64,
    d_g: &DivOdd,
    d_q: &DivOdd,
    seed: u64,
) -> SolveStats {
    let t0 = std::time::Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FieldCounters::default();
    let q = jac.p;

    // Enumerate affine F_q points on C_3: y^2 = f(x) (canonical y <= q/2, y != 0)
    let mut all_pts: Vec<(u64, u64)> = Vec::new();
    for x in 0..q {
        let val = poly_eval(&jac.f, x, q, &mut ctr);
        if val == 0 {
            continue; // 2-torsion annihilated mod odd prime N
        }
        if let Some(y) = fp_sqrt_raw(val, q) {
            let y_can = y.min(q - y);
            all_pts.push((x, y_can));
        }
    }

    // Factor base size B = ceil(1.15 * q^{2/3}), clamped to available points
    let target_b = ((1.15 * (q as f64).powf(2.0 / 3.0)).ceil() as usize)
        .max(4)
        .min(all_pts.len());
    let mut fb_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(target_b);
    let mut lp_map: HashMap<u64, u64> = HashMap::new();
    for (idx, &(x, y_can)) in all_pts.iter().enumerate() {
        if idx < target_b {
            fb_map.insert(x, (idx, y_can));
        } else {
            lp_map.insert(x, y_can);
        }
    }

    // Build 16-entry uniformly-mixed Teske walk table via ONE Shamir-seeded base + doubling chain
    let mut step_table: Vec<(u64, u64, DivOdd)> = Vec::with_capacity(16);
    let a_seed = 1 + rng.next_range(order_n - 1);
    let b_seed = 1 + rng.next_range(order_n - 1);
    let r0 = jac.add(
        &jac.scalar_mul(a_seed, d_g, &mut ctr),
        &jac.scalar_mul(b_seed, d_q, &mut ctr),
        &mut ctr,
    );
    step_table.push((a_seed, b_seed, r0));
    step_table.push((fp_add(a_seed, 1, order_n), b_seed, jac.add(&step_table[0].2, d_g, &mut ctr)));
    for j in 2..16 {
        let i1 = rng.next_range(j as u64) as usize;
        let dbl_d = jac.add(&step_table[j - 1].2, &step_table[j - 1].2, &mut ctr);
        let dbl_a = fp_add(step_table[j - 1].0, step_table[j - 1].0, order_n);
        let dbl_b = fp_add(step_table[j - 1].1, step_table[j - 1].1, order_n);
        let dj = jac.add(&dbl_d, &step_table[i1].2, &mut ctr);
        step_table.push((fp_add(dbl_a, step_table[i1].0, order_n), fp_add(dbl_b, step_table[i1].1, order_n), dj));
    }

    let mut cur_a = step_table[15].0;
    let mut cur_b = step_table[15].1;
    let mut cur_d = step_table[15].2.clone();

    let mut rel_rows: Vec<SparseRow> = Vec::new();
    let mut rel_ab: Vec<(u64, u64)> = Vec::new();
    // 1LP table: large_prime_x -> (a, b, lp_sign_mod_N, fb_row)
    let mut lp_table: HashMap<u64, (u64, u64, u64, SparseRow)> = HashMap::new();

    let target_rels = target_b + 3;
    let mut steps = 0u64;
    let mut la_ops30_total = 0u64;
    let max_steps = 400_000u64;

    while steps < max_steps {
        let idx = (cur_d.u.first().copied().unwrap_or(0)
            ^ cur_d.v.first().copied().unwrap_or(0)
            ^ steps) as usize
            & 15;
        let (sa, sb, ref sd) = step_table[idx];
        cur_a = fp_add(cur_a, sa, order_n);
        cur_b = fp_add(cur_b, sb, order_n);
        cur_d = jac.add(&cur_d, sd, &mut ctr);
        steps += 1;

        let du = poly_deg(&cur_d.u);
        if du <= 0 {
            if cur_b != 0 {
                let k_rec = fp_mul(
                    fp_neg(cur_a, order_n),
                    fp_inv(cur_b, order_n, &mut ctr),
                    order_n,
                    &mut ctr,
                );
                let ver = jac.scalar_mul(k_rec, d_g, &mut FieldCounters::default()) == *d_q;
                return SolveStats {
                    k_rec,
                    verified: ver,
                    steps,
                    fmul: ctr.fmul,
                    finv: ctr.finv,
                    ops30: ctr.ops30(),
                    la_ops30: la_ops30_total,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    relations: rel_rows.len() as u64,
                };
            }
            continue;
        }

        if let Some(roots) = poly_split_linear_roots(&cur_d.u, q, &mut ctr, &mut rng) {
            // Classify roots into FB vs 1LP (ignore 2-torsion roots where y == 0 since 2P = 0 mod odd N)
            let mut fb_acc: HashMap<usize, u64> = HashMap::new();
            let mut lp_hit: Option<(u64, u64)> = None;
            let mut too_many_lp = false;

            for r in roots {
                let yr = poly_eval(&cur_d.v, r, q, &mut ctr);
                if yr == 0 {
                    continue; // 2-torsion
                }
                if let Some(&(col, y_can)) = fb_map.get(&r) {
                    let sgn = if yr == y_can { 1u64 } else { order_n - 1 };
                    let entry = fb_acc.entry(col).or_insert(0);
                    *entry = fp_add(*entry, sgn, order_n);
                } else if let Some(&y_can) = lp_map.get(&r) {
                    let sgn = if yr == y_can { 1u64 } else { order_n - 1 };
                    if let Some((lx, ls)) = lp_hit {
                        if lx == r {
                            let ns = fp_add(ls, sgn, order_n);
                            if ns == 0 {
                                lp_hit = None;
                            } else {
                                lp_hit = Some((lx, ns));
                            }
                        } else {
                            too_many_lp = true;
                            break;
                        }
                    } else {
                        lp_hit = Some((r, sgn));
                    }
                } else {
                    too_many_lp = true;
                    break;
                }
            }

            if too_many_lp {
                continue;
            }

            let mut row: SparseRow = fb_acc
                .into_iter()
                .filter(|&(_, v)| v != 0)
                .collect();
            row.sort_unstable_by_key(|&(c, _)| c);

            match lp_hit {
                None => {
                    if row.is_empty() {
                        if cur_b != 0 {
                            let k_rec = fp_mul(
                                fp_neg(cur_a, order_n),
                                fp_inv(cur_b, order_n, &mut ctr),
                                order_n,
                                &mut ctr,
                            );
                            let ver = jac.scalar_mul(k_rec, d_g, &mut FieldCounters::default()) == *d_q;
                            if ver {
                                return SolveStats {
                                    k_rec,
                                    verified: true,
                                    steps,
                                    fmul: ctr.fmul,
                                    finv: ctr.finv,
                                    ops30: ctr.ops30(),
                                    la_ops30: la_ops30_total,
                                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                    relations: rel_rows.len() as u64,
                                };
                            }
                        }
                    } else {
                        rel_rows.push(row);
                        rel_ab.push((cur_a, cur_b));
                    }
                }
                Some((lx, ls)) => {
                    if let Some(&(pa, pb, pls, ref prow)) = lp_table.get(&lx) {
                        // Merge: ls * prev - pls * cur eliminates lx!
                        let mut merged: HashMap<usize, u64> = HashMap::new();
                        for &(c, v) in prow {
                            let term = fp_mul(ls, v, order_n, &mut ctr);
                            let e = merged.entry(c).or_insert(0);
                            *e = fp_add(*e, term, order_n);
                        }
                        for &(c, v) in &row {
                            let term = fp_mul(pls, v, order_n, &mut ctr);
                            let e = merged.entry(c).or_insert(0);
                            *e = fp_sub(*e, term, order_n);
                        }
                        let ma = fp_sub(
                            fp_mul(ls, pa, order_n, &mut ctr),
                            fp_mul(pls, cur_a, order_n, &mut ctr),
                            order_n,
                        );
                        let mb = fp_sub(
                            fp_mul(ls, pb, order_n, &mut ctr),
                            fp_mul(pls, cur_b, order_n, &mut ctr),
                            order_n,
                        );
                        let mut mrow: SparseRow =
                            merged.into_iter().filter(|&(_, v)| v != 0).collect();
                        mrow.sort_unstable_by_key(|&(c, _)| c);
                        if !mrow.is_empty() {
                            rel_rows.push(mrow);
                            rel_ab.push((ma, mb));
                        } else if mb != 0 {
                            let k_rec = fp_mul(
                                fp_neg(ma, order_n),
                                fp_inv(mb, order_n, &mut ctr),
                                order_n,
                                &mut ctr,
                            );
                            if jac.scalar_mul(k_rec, d_g, &mut FieldCounters::default()) == *d_q {
                                return SolveStats {
                                    k_rec,
                                    verified: true,
                                    steps,
                                    fmul: ctr.fmul,
                                    finv: ctr.finv,
                                    ops30: ctr.ops30(),
                                    la_ops30: la_ops30_total,
                                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                    relations: rel_rows.len() as u64,
                                };
                            }
                        }
                    } else {
                        lp_table.insert(lx, (cur_a, cur_b, ls, row));
                    }
                }
            }

            if rel_rows.len() >= target_rels {
                let mut la_ctr = FieldCounters::default();
                if let Some(ker) =
                    find_left_kernel_wiedemann(&rel_rows, target_b, order_n, &mut rng, &mut la_ctr)
                {
                    let mut sum_a = 0u64;
                    let mut sum_b = 0u64;
                    for (i, &vi) in ker.iter().enumerate() {
                        if vi != 0 {
                            sum_a = fp_add(sum_a, fp_mul(vi, rel_ab[i].0, order_n, &mut la_ctr), order_n);
                            sum_b = fp_add(sum_b, fp_mul(vi, rel_ab[i].1, order_n, &mut la_ctr), order_n);
                        }
                    }
                    la_ops30_total += la_ctr.ops30();
                    ctr.add_assign(&la_ctr);
                    if sum_b != 0 {
                        let k_rec = fp_mul(
                            fp_neg(sum_a, order_n),
                            fp_inv(sum_b, order_n, &mut ctr),
                            order_n,
                            &mut ctr,
                        );
                        if jac.scalar_mul(k_rec, d_g, &mut FieldCounters::default()) == *d_q {
                            return SolveStats {
                                k_rec,
                                verified: true,
                                steps,
                                fmul: ctr.fmul,
                                finv: ctr.finv,
                                ops30: ctr.ops30(),
                                la_ops30: la_ops30_total,
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                relations: rel_rows.len() as u64,
                            };
                        }
                    }
                } else {
                    la_ops30_total += la_ctr.ops30();
                    ctr.add_assign(&la_ctr);
                }
                // Need a couple more relations if kernel had sum_b == 0
                if rel_rows.len() >= target_b + 12 {
                    rel_rows.truncate(target_b);
                    rel_ab.truncate(target_b);
                }
            }
        }
    }

    SolveStats {
        k_rec: 0,
        verified: false,
        steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        la_ops30: la_ops30_total,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        relations: rel_rows.len() as u64,
    }
}

// ---------------------------------------------------------------------------
// Live GTTD 2LP Signed-Cycle Gaudry-Theriault IC on Genus-2 JacEven2(F_p)
// ---------------------------------------------------------------------------

struct SignedUf {
    parent: HashMap<u64, u64>,
    sgn: HashMap<u64, i8>,
    da: HashMap<u64, u64>,
    db: HashMap<u64, u64>,
    anchor: HashMap<u64, (u64, u64)>,
    n: u64,
}

impl SignedUf {
    fn new(n: u64) -> Self {
        Self {
            parent: HashMap::new(),
            sgn: HashMap::new(),
            da: HashMap::new(),
            db: HashMap::new(),
            anchor: HashMap::new(),
            n,
        }
    }

    fn signed_mod(&self, s: i8, v: u64) -> u64 {
        if s >= 0 {
            v % self.n
        } else {
            fp_neg(v % self.n, self.n)
        }
    }

    fn find(&mut self, x: u64) -> (u64, i8, u64, u64) {
        if let std::collections::hash_map::Entry::Vacant(e) = self.parent.entry(x) {
            e.insert(x);
            self.sgn.insert(x, 1);
            self.da.insert(x, 0);
            self.db.insert(x, 0);
            return (x, 1, 0, 0);
        }
        let p = self.parent[&x];
        if p == x {
            return (x, 1, 0, 0);
        }
        let (r, ps, pa, pb) = self.find(p);
        let sx = self.sgn[&x];
        let ns = sx * ps;
        let na = fp_add(self.da[&x], self.signed_mod(sx, pa), self.n);
        let nb = fp_add(self.db[&x], self.signed_mod(sx, pb), self.n);
        self.parent.insert(x, r);
        self.sgn.insert(x, ns);
        self.da.insert(x, na);
        self.db.insert(x, nb);
        (r, ns, na, nb)
    }

    /// Inserts relation `s1 * V_{r1} + s2 * V_{r2} = (a, b) mod N`.
    /// Returns `Some((fa, fb))` with `fa + fb * k = 0 mod N` and `fb != 0` when a cycle resolves `k`.
    fn add_edge(
        &mut self,
        r1: u64,
        s1: i8,
        r2: u64,
        s2: i8,
        cur_a: u64,
        cur_b: u64,
    ) -> Option<(u64, u64)> {
        let (root1, sg1, a1, b1) = self.find(r1);
        let (root2, sg2, a2, b2) = self.find(r2);
        let c1 = s1 * sg1;
        let c2 = s2 * sg2;
        let ra = fp_sub(
            fp_sub(cur_a, self.signed_mod(s1, a1), self.n),
            self.signed_mod(s2, a2),
            self.n,
        );
        let rb = fp_sub(
            fp_sub(cur_b, self.signed_mod(s1, b1), self.n),
            self.signed_mod(s2, b2),
            self.n,
        );
        if root1 != root2 {
            let new_sgn = -c1 * c2;
            let new_da = self.signed_mod(c1, ra);
            let new_db = self.signed_mod(c1, rb);
            self.parent.insert(root1, root2);
            self.sgn.insert(root1, new_sgn);
            self.da.insert(root1, new_da);
            self.db.insert(root1, new_db);
            if let Some((oa, ob)) = self.anchor.remove(&root1) {
                let two_da = fp_add(new_da, new_da, self.n);
                let two_db = fp_add(new_db, new_db, self.n);
                let na2 = self.signed_mod(new_sgn, fp_sub(oa, two_da, self.n));
                let nb2 = self.signed_mod(new_sgn, fp_sub(ob, two_db, self.n));
                if let Some(&(oa2, ob2)) = self.anchor.get(&root2) {
                    let fa = fp_sub(na2, oa2, self.n);
                    let fb = fp_sub(nb2, ob2, self.n);
                    if fb != 0 {
                        return Some((fa, fb));
                    }
                } else {
                    self.anchor.insert(root2, (na2, nb2));
                }
            }
            None
        } else if c1 + c2 == 0 {
            if rb != 0 {
                Some((ra, rb))
            } else {
                None
            }
        } else {
            let na2 = self.signed_mod(c1, ra);
            let nb2 = self.signed_mod(c1, rb);
            if let Some(&(oa, ob)) = self.anchor.get(&root1) {
                let fa = fp_sub(na2, oa, self.n);
                let fb = fp_sub(nb2, ob, self.n);
                if fb != 0 {
                    return Some((fa, fb));
                }
            } else {
                self.anchor.insert(root1, (na2, nb2));
            }
            None
        }
    }
}

pub fn solve_jac2_gaudry_2lp(
    ec: &EcFp,
    jac: &JacEven2,
    g_pt: EcPoint,
    q_pt: EcPoint,
    d2_rand: &DivEven2,
    n_e2: u64,
    seed: u64,
) -> SolveStats {
    let t0 = std::time::Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FieldCounters::default();
    let mut la_ctr = FieldCounters::default();
    let p = ec.p;
    let n = ec.order;
    let d_g = jac.pi_star(g_pt);
    let d_q = jac.pi_star(q_pt);

    // Build 16-entry uniformly-mixed walk table via ONE random seed + doubling chain
    let mut steps_tbl: Vec<(u64, u64, DivEven2)> = Vec::with_capacity(16);
    let a_seed = 1 + rng.next_range(n - 1);
    let b_seed = 1 + rng.next_range(n - 1);
    let c_seed = 1 + rng.next_range(n_e2.max(2) - 1);
    let r0 = jac.add(
        &jac.add(
            &jac.scalar_mul(a_seed, &d_g, &mut ctr),
            &jac.scalar_mul(b_seed, &d_q, &mut ctr),
            &mut ctr,
        ),
        &jac.scalar_mul(c_seed, d2_rand, &mut ctr),
        &mut ctr,
    );
    let r1 = jac.add(&jac.add(&r0, &d_g, &mut ctr), d2_rand, &mut ctr);
    steps_tbl.push((a_seed, b_seed, r0));
    steps_tbl.push((fp_add(a_seed, 1, n), b_seed, r1));
    for j in 2..16 {
        let i1 = rng.next_range(j as u64) as usize;
        let dbl_d = jac.add(&steps_tbl[j - 1].2, &steps_tbl[j - 1].2, &mut ctr);
        let dbl_a = fp_add(steps_tbl[j - 1].0, steps_tbl[j - 1].0, n);
        let dbl_b = fp_add(steps_tbl[j - 1].1, steps_tbl[j - 1].1, n);
        let dj = jac.add(&dbl_d, &steps_tbl[i1].2, &mut ctr);
        steps_tbl.push((fp_add(dbl_a, steps_tbl[i1].0, n), fp_add(dbl_b, steps_tbl[i1].1, n), dj));
    }

    let mut uf = SignedUf::new(n);
    let mut cur_a = steps_tbl[15].0;
    let mut cur_b = steps_tbl[15].1;
    let mut cur_d = steps_tbl[15].2.clone();
    let inv2 = p.div_ceil(2);

    let mut steps = 0u64;
    let mut splits = 0u64;
    let max_steps = (8 * p).max(50_000);

    while steps < max_steps {
        let idx = (cur_d.u.first().copied().unwrap_or(0)
            ^ cur_d.v.first().copied().unwrap_or(0)
            ^ steps) as usize
            & 15;
        let (sa, sb, ref sd) = steps_tbl[idx];
        cur_a = fp_add(cur_a, sa, n);
        cur_b = fp_add(cur_b, sb, n);
        cur_d = jac.add(&cur_d, sd, &mut ctr);
        steps += 1;

        if poly_deg(&cur_d.u) != 2 {
            continue;
        }
        let u0 = cur_d.u[0];
        let u1 = cur_d.u[1];
        let u1_sq = fp_mul(u1, u1, p, &mut ctr);
        let four_u0 = fp_mul(4 % p, u0, p, &mut ctr);
        let disc = fp_sub(u1_sq, four_u0, p);
        let Some(sd_root) = fp_sqrt(disc, p, &mut ctr) else {
            continue;
        };
        splits += 1;
        let r1 = fp_mul(fp_add(fp_neg(u1, p), sd_root, p), inv2, p, &mut ctr);
        let r2 = fp_mul(fp_sub(fp_neg(u1, p), sd_root, p), inv2, p, &mut ctr);
        let y1 = poly_eval(&cur_d.v, r1, p, &mut ctr);
        let y2 = poly_eval(&cur_d.v, r2, p, &mut ctr);
        let s1: i8 = if y1 <= p - y1 { 1 } else { -1 };
        let s2: i8 = if y2 <= p - y2 { 1 } else { -1 };

        // Count O(1) Union-Find modular updates into la_ctr
        la_ctr.fmul += 2;
        if let Some((fa, fb)) = uf.add_edge(r1, s1, r2, s2, cur_a, cur_b) {
            let k_rec = fp_mul(
                fp_neg(fa, n),
                fp_inv(fb, n, &mut la_ctr),
                n,
                &mut la_ctr,
            );
            ctr.add_assign(&la_ctr);
            let verified = ec.mul(k_rec, g_pt, &mut FieldCounters::default()) == q_pt;
            return SolveStats {
                k_rec,
                verified,
                steps,
                fmul: ctr.fmul,
                finv: ctr.finv,
                ops30: ctr.ops30(),
                la_ops30: la_ctr.ops30(),
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                relations: splits,
            };
        }
    }

    ctr.add_assign(&la_ctr);
    SolveStats {
        k_rec: 0,
        verified: false,
        steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        la_ops30: la_ctr.ops30(),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        relations: splits,
    }
}

// ---------------------------------------------------------------------------
// Matched W = 16 Pollard Rho Solvers (Brent Cycle Detection, Bounded Restarts)
// ---------------------------------------------------------------------------

pub fn solve_ec_fp_rho_w16_neg(ec: &EcFp, g: EcPoint, q: EcPoint, seed: u64) -> SolveStats {
    let t0 = std::time::Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FieldCounters::default();
    let n = ec.order;

    let mut total_steps = 0u64;
    for restart in 0..16u64 {
        // Build 16-entry uniformly-mixed walk table: ONE random seed r0 + 1-add Fibonacci chain
        let mut steps_tbl: Vec<(u64, u64, EcPoint)> = Vec::with_capacity(16);
        let a_seed = 1 + rng.next_range(n - 1);
        let b_seed = 1 + rng.next_range(n - 1);
        let r0 = ec.add(ec.mul(a_seed, g, &mut ctr), ec.mul(b_seed, q, &mut ctr), &mut ctr);
        steps_tbl.push((a_seed, b_seed, r0));
        steps_tbl.push((fp_add(a_seed, 1, n), b_seed, ec.add(r0, g, &mut ctr)));
        for j in 2..16 {
            let i1 = j - 1;
            let i2 = j - 2;
            let pt = ec.add(steps_tbl[i1].2, steps_tbl[i2].2, &mut ctr);
            steps_tbl.push((
                fp_add(steps_tbl[i1].0, steps_tbl[i2].0, n),
                fp_add(steps_tbl[i1].1, steps_tbl[i2].1, n),
                pt,
            ));
        }

        let step_fn = |pt: EcPoint, a: u64, b: u64, ctr: &mut FieldCounters| -> (EcPoint, u64, u64) {
            let idx = match pt {
                EcPoint::Inf => 0usize,
                EcPoint::Aff(x, y) => ((x ^ y.rotate_left(5) ^ restart) as usize) & 15,
            };
            let (sa, sb, spt) = steps_tbl[idx];
            (ec.add(pt, spt, ctr), fp_add(a, sa, n), fp_add(b, sb, n))
        };

        let i0 = rng.next_range(16) as usize;
        let i1 = rng.next_range(16) as usize;
        let i2 = rng.next_range(16) as usize;
        let t01 = ec.add(steps_tbl[i0].2, steps_tbl[i1].2, &mut ctr);
        let p0 = (
            ec.add(t01, steps_tbl[i2].2, &mut ctr),
            fp_add(fp_add(steps_tbl[i0].0, steps_tbl[i1].0, n), steps_tbl[i2].0, n),
            fp_add(fp_add(steps_tbl[i0].1, steps_tbl[i1].1, n), steps_tbl[i2].1, n),
        );

        let mut tort = p0;
        let mut hare = step_fn(p0.0, p0.1, p0.2, &mut ctr);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;

        let max_iter = 24 * ((n as f64).sqrt().ceil() as u64).max(100);
        let mut collided = false;
        for _ in 0..max_iter {
            let hit = match (tort.0, hare.0) {
                (EcPoint::Inf, EcPoint::Inf) => true,
                (EcPoint::Aff(x1, _), EcPoint::Aff(x2, _)) => x1 == x2,
                _ => false,
            };
            if hit {
                collided = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2, &mut ctr);
            total_steps += 1;
            lam += 1;
        }
        if !collided {
            continue;
        }
        let candidates = if tort.0 == hare.0 {
            [(fp_sub(tort.1, hare.1, n), fp_sub(hare.2, tort.2, n))]
        } else {
            [(fp_add(tort.1, hare.1, n), fp_neg(fp_add(tort.2, hare.2, n), n))]
        };
        for &(da, db) in &candidates {
            if db != 0 {
                let k_rec = fp_mul(da, fp_inv(db, n, &mut ctr), n, &mut ctr);
                if ec.mul(k_rec, g, &mut FieldCounters::default()) == q {
                    return SolveStats {
                        k_rec,
                        verified: true,
                        steps: total_steps,
                        fmul: ctr.fmul,
                        finv: ctr.finv,
                        ops30: ctr.ops30(),
                        la_ops30: 0,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        relations: 0,
                    };
                }
            }
        }
    }

    SolveStats {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        la_ops30: 0,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        relations: 0,
    }
}

pub fn solve_jac2_pullback_rho(
    ec: &EcFp,
    jac: &JacEven2,
    g_pt: EcPoint,
    q_pt: EcPoint,
    seed: u64,
) -> SolveStats {
    let t0 = std::time::Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FieldCounters::default();
    let n = ec.order;
    let d_g = jac.pi_star(g_pt);
    let d_q = jac.pi_star(q_pt);

    let mut total_steps = 0u64;
    for restart in 0..16u64 {
        // Build 16-entry uniformly-mixed walk table: ONE random seed r0 + 1-add Fibonacci chain
        let mut steps_tbl: Vec<(u64, u64, DivEven2)> = Vec::with_capacity(16);
        let a_seed = 1 + rng.next_range(n - 1);
        let b_seed = 1 + rng.next_range(n - 1);
        let r0 = jac.add(
            &jac.scalar_mul(a_seed, &d_g, &mut ctr),
            &jac.scalar_mul(b_seed, &d_q, &mut ctr),
            &mut ctr,
        );
        steps_tbl.push((a_seed, b_seed, r0.clone()));
        steps_tbl.push((fp_add(a_seed, 1, n), b_seed, jac.add(&r0, &d_g, &mut ctr)));
        for j in 2..16 {
            let i1 = j - 1;
            let i2 = j - 2;
            let dj = jac.add(&steps_tbl[i1].2, &steps_tbl[i2].2, &mut ctr);
            steps_tbl.push((
                fp_add(steps_tbl[i1].0, steps_tbl[i2].0, n),
                fp_add(steps_tbl[i1].1, steps_tbl[i2].1, n),
                dj,
            ));
        }

        let step_fn = |d: &DivEven2, a: u64, b: u64, ctr: &mut FieldCounters| -> (DivEven2, u64, u64) {
            let u0 = d.u.first().copied().unwrap_or(0);
            let v0 = d.v.first().copied().unwrap_or(0);
            let h = u0.wrapping_mul(0x9e37_79b9) ^ v0.rotate_left(5) ^ restart;
            let idx = ((h ^ (h >> 8)) as usize) & 15;
            let (sa, sb, ref sd) = steps_tbl[idx];
            (jac.add(d, sd, ctr), fp_add(a, sa, n), fp_add(b, sb, n))
        };

        let i0 = rng.next_range(16) as usize;
        let i1 = rng.next_range(16) as usize;
        let i2 = rng.next_range(16) as usize;
        let d01 = jac.add(&steps_tbl[i0].2, &steps_tbl[i1].2, &mut ctr);
        let (d0, a0, b0) = (
            jac.add(&d01, &steps_tbl[i2].2, &mut ctr),
            fp_add(fp_add(steps_tbl[i0].0, steps_tbl[i1].0, n), steps_tbl[i2].0, n),
            fp_add(fp_add(steps_tbl[i0].1, steps_tbl[i1].1, n), steps_tbl[i2].1, n),
        );
        let mut tort = (d0.clone(), a0, b0);
        let mut hare = step_fn(&d0, a0, b0, &mut ctr);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_iter = 24 * ((n as f64).sqrt().ceil() as u64).max(100);
        let mut hit = false;
        for _ in 0..max_iter {
            if tort.0 == hare.0 {
                hit = true;
                break;
            }
            if power == lam {
                tort = hare.clone();
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(&hare.0, hare.1, hare.2, &mut ctr);
            total_steps += 1;
            lam += 1;
        }
        if !hit {
            continue;
        }
        let da = fp_sub(tort.1, hare.1, n);
        let db = fp_sub(hare.2, tort.2, n);
        if db != 0 {
            let k_rec = fp_mul(da, fp_inv(db, n, &mut ctr), n, &mut ctr);
            if ec.mul(k_rec, g_pt, &mut FieldCounters::default()) == q_pt {
                return SolveStats {
                    k_rec,
                    verified: true,
                    steps: total_steps,
                    fmul: ctr.fmul,
                    finv: ctr.finv,
                    ops30: ctr.ops30(),
                    la_ops30: 0,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    relations: 0,
                };
            }
        }
    }

    SolveStats {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        la_ops30: 0,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        relations: 0,
    }
}

pub fn solve_jac3_rho_w16(
    jac: &JacOdd,
    order_n: u64,
    d_g: &DivOdd,
    d_q: &DivOdd,
    seed: u64,
) -> SolveStats {
    let t0 = std::time::Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FieldCounters::default();

    let mut total_steps = 0u64;
    for restart in 0..16u64 {
        let mut steps_tbl: Vec<(u64, u64, DivOdd)> = Vec::with_capacity(16);
        let a_seed = 1 + rng.next_range(order_n - 1);
        let b_seed = 1 + rng.next_range(order_n - 1);
        let r0 = jac.add(
            &jac.scalar_mul(a_seed, d_g, &mut ctr),
            &jac.scalar_mul(b_seed, d_q, &mut ctr),
            &mut ctr,
        );
        steps_tbl.push((a_seed, b_seed, r0.clone()));
        steps_tbl.push((fp_add(a_seed, 1, order_n), b_seed, jac.add(&r0, d_g, &mut ctr)));
        for j in 2..16 {
            let i1 = j - 1;
            let i2 = j - 2;
            let dj = jac.add(&steps_tbl[i1].2, &steps_tbl[i2].2, &mut ctr);
            steps_tbl.push((
                fp_add(steps_tbl[i1].0, steps_tbl[i2].0, order_n),
                fp_add(steps_tbl[i1].1, steps_tbl[i2].1, order_n),
                dj,
            ));
        }

        let step_fn = |d: &DivOdd, a: u64, b: u64, ctr: &mut FieldCounters| -> (DivOdd, u64, u64) {
            let u0 = d.u.first().copied().unwrap_or(0);
            let u1 = d.u.get(1).copied().unwrap_or(0);
            let v0 = d.v.first().copied().unwrap_or(0);
            let h = u0.wrapping_mul(0x9e37_79b9) ^ u1.wrapping_mul(0x517c_c1b7) ^ v0 ^ restart;
            let idx = ((h ^ (h >> 8)) as usize) & 15;
            let (sa, sb, ref sd) = steps_tbl[idx];
            (
                jac.add(d, sd, ctr),
                fp_add(a, sa, order_n),
                fp_add(b, sb, order_n),
            )
        };

        let i0 = rng.next_range(16) as usize;
        let i1 = rng.next_range(16) as usize;
        let i2 = rng.next_range(16) as usize;
        let d01 = jac.add(&steps_tbl[i0].2, &steps_tbl[i1].2, &mut ctr);
        let (d0, a0, b0) = (
            jac.add(&d01, &steps_tbl[i2].2, &mut ctr),
            fp_add(fp_add(steps_tbl[i0].0, steps_tbl[i1].0, order_n), steps_tbl[i2].0, order_n),
            fp_add(fp_add(steps_tbl[i0].1, steps_tbl[i1].1, order_n), steps_tbl[i2].1, order_n),
        );
        let mut tort = (d0.clone(), a0, b0);
        let mut hare = step_fn(&d0, a0, b0, &mut ctr);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_iter = 24 * ((order_n as f64).sqrt().ceil() as u64).max(100);
        let mut hit = false;
        for _ in 0..max_iter {
            if tort.0 == hare.0 {
                hit = true;
                break;
            }
            if power == lam {
                tort = hare.clone();
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(&hare.0, hare.1, hare.2, &mut ctr);
            total_steps += 1;
            lam += 1;
        }
        if !hit {
            continue;
        }
        let da = fp_sub(tort.1, hare.1, order_n);
        let db = fp_sub(hare.2, tort.2, order_n);
        if db != 0 {
            let k_rec = fp_mul(da, fp_inv(db, order_n, &mut ctr), order_n, &mut ctr);
            if jac.scalar_mul(k_rec, d_g, &mut FieldCounters::default()) == *d_q {
                return SolveStats {
                    k_rec,
                    verified: true,
                    steps: total_steps,
                    fmul: ctr.fmul,
                    finv: ctr.finv,
                    ops30: ctr.ops30(),
                    la_ops30: 0,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    relations: 0,
                };
            }
        }
    }

    SolveStats {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        la_ops30: 0,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        relations: 0,
    }
}

pub fn solve_ec_fq3_rho_w16(
    e1: &EcFq3,
    order_n: u64,
    g: EcFq3Point,
    q_pt: EcFq3Point,
    seed: u64,
) -> SolveStats {
    let t0 = std::time::Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FieldCounters::default();

    let mut total_steps = 0u64;
    for restart in 0..16u64 {
        let mut steps_tbl: Vec<(u64, u64, EcFq3Point)> = Vec::with_capacity(16);
        let a_seed = 1 + rng.next_range(order_n - 1);
        let b_seed = 1 + rng.next_range(order_n - 1);
        let r0 = e1.add(e1.mul(a_seed, g, &mut ctr), e1.mul(b_seed, q_pt, &mut ctr), &mut ctr);
        steps_tbl.push((a_seed, b_seed, r0));
        steps_tbl.push((fp_add(a_seed, 1, order_n), b_seed, e1.add(r0, g, &mut ctr)));
        for j in 2..16 {
            let i1 = j - 1;
            let i2 = j - 2;
            let pt = e1.add(steps_tbl[i1].2, steps_tbl[i2].2, &mut ctr);
            steps_tbl.push((
                fp_add(steps_tbl[i1].0, steps_tbl[i2].0, order_n),
                fp_add(steps_tbl[i1].1, steps_tbl[i2].1, order_n),
                pt,
            ));
        }

        let step_fn = |pt: EcFq3Point, a: u64, b: u64, ctr: &mut FieldCounters| -> (EcFq3Point, u64, u64) {
            let idx = match pt {
                EcFq3Point::Inf => 0usize,
                EcFq3Point::Aff(x, y) => ((x.0 ^ (x.1 << 1) ^ (x.2 << 2) ^ y.0 ^ restart) as usize) & 15,
            };
            let (sa, sb, spt) = steps_tbl[idx];
            (
                e1.add(pt, spt, ctr),
                fp_add(a, sa, order_n),
                fp_add(b, sb, order_n),
            )
        };

        let i0 = rng.next_range(16) as usize;
        let i1 = rng.next_range(16) as usize;
        let i2 = rng.next_range(16) as usize;
        let p01 = e1.add(steps_tbl[i0].2, steps_tbl[i1].2, &mut ctr);
        let (p0, a0, b0) = (
            e1.add(p01, steps_tbl[i2].2, &mut ctr),
            fp_add(fp_add(steps_tbl[i0].0, steps_tbl[i1].0, order_n), steps_tbl[i2].0, order_n),
            fp_add(fp_add(steps_tbl[i0].1, steps_tbl[i1].1, order_n), steps_tbl[i2].1, order_n),
        );
        let mut tort = (p0, a0, b0);
        let mut hare = step_fn(p0, a0, b0, &mut ctr);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_iter = 24 * ((order_n as f64).sqrt().ceil() as u64).max(100);
        let mut hit = false;
        for _ in 0..max_iter {
            if tort.0 == hare.0 {
                hit = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2, &mut ctr);
            total_steps += 1;
            lam += 1;
        }
        if !hit {
            continue;
        }
        let da = fp_sub(tort.1, hare.1, order_n);
        let db = fp_sub(hare.2, tort.2, order_n);
        if db != 0 {
            let k_rec = fp_mul(da, fp_inv(db, order_n, &mut ctr), order_n, &mut ctr);
            if e1.mul(k_rec, g, &mut FieldCounters::default()) == q_pt {
                return SolveStats {
                    k_rec,
                    verified: true,
                    steps: total_steps,
                    fmul: ctr.fmul,
                    finv: ctr.finv,
                    ops30: ctr.ops30(),
                    la_ops30: 0,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    relations: 0,
                };
            }
        }
    }

    SolveStats {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        la_ops30: 0,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        relations: 0,
    }
}
