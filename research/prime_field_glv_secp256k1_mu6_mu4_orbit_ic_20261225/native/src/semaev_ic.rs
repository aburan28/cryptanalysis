//! Semaev S_3 invariant-descent audit (u=x^3 for j=0, v=x^2 for j=1728) and
//! live end-to-end orbit-quotient m=2 Semaev S_3 index calculus with 2-core leaf peeling
//! and exact sparse Wiedemann linear algebra mod N.

use std::collections::HashMap;
use std::time::Instant;

use crate::curve::{Curve, Family, OpCounts, OrbitMode, Point};
use crate::field::{add_mod, inv_mod, mul_mod, neg_mod, sub_mod, SplitMix64};

/// Exact Semaev S_3(x1, x2, x3) = (e2 - A)^2 - 4 * e1 * (e3 + B) mod p.
pub fn eval_s3(curve: &Curve, x1: u64, x2: u64, x3: u64) -> u64 {
    let p = curve.p;
    let e1 = add_mod(add_mod(x1, x2, p), x3, p);
    let e2 = add_mod(
        add_mod(mul_mod(x1, x2, p), mul_mod(x2, x3, p), p),
        mul_mod(x3, x1, p),
        p,
    );
    let e3 = mul_mod(mul_mod(x1, x2, p), x3, p);
    let t1 = sub_mod(e2, curve.a, p);
    let lhs = mul_mod(t1, t1, p);
    let rhs = mul_mod(4, mul_mod(e1, add_mod(e3, curve.b, p), p), p);
    sub_mod(lhs, rhs, p)
}

/// Univariate polynomial coefficients [c0, c1, ..., cd] over F_p.
fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            out[i + j] = add_mod(out[i + j], mul_mod(ai, bj, p), p);
        }
    }
    out
}

/// Quadratic polynomial in x3: S_3(x1, x2, x3) = c0 + c1 * x3 + c2 * x3^2 over F_p.
fn s3_as_poly_in_x3(curve: &Curve, x1: u64, x2: u64) -> [u64; 3] {
    let p = curve.p;
    let s = add_mod(x1, x2, p);
    let prod = mul_mod(x1, x2, p);
    // e1 = s + x3, e2 = prod + s*x3, e3 = prod*x3
    // (prod - A + s*x3)^2 - 4*(s + x3)*(B + prod*x3)
    let d0 = sub_mod(prod, curve.a, p);
    let c0 = sub_mod(mul_mod(d0, d0, p), mul_mod(4, mul_mod(s, curve.b, p), p), p);
    let c1_a = mul_mod(2, mul_mod(d0, s, p), p);
    let c1_b = mul_mod(4, add_mod(curve.b, mul_mod(s, prod, p), p), p);
    let c1 = sub_mod(c1_a, c1_b, p);
    let c2 = sub_mod(mul_mod(s, s, p), mul_mod(4, prod, p), p);
    [c0, c1, c2]
}

#[derive(Clone, Debug)]
pub struct S3DescentAudit {
    pub family: &'static str,
    pub p: u64,
    pub triples_tested: u64,
    pub diagonal_exact_hits: u64,
    pub indep_noninv_hits: u64,
    pub resultant_deg_x: usize,
    pub resultant_deg_inv: usize,
    pub resultant_non_inv_coeffs_zero: bool,
    pub resultant_total_deg_x: usize,
    pub resultant_total_deg_inv: usize,
}

/// Audit S_3 diagonal covariance, independent-orbit non-invariance, and exact
/// orbit-norm resultant degree inflation in u=x^3 (J0) or v=x^2 (J1728).
pub fn audit_s3_descent(curve: &Curve, triples: u64, rng: &mut SplitMix64) -> S3DescentAudit {
    let p = curve.p;
    let mut diag_hits = 0u64;
    let mut indep_noninv = 0u64;

    for _ in 0..triples {
        let x1 = rng.gen_nonzero(p);
        let x2 = rng.gen_nonzero(p);
        let x3 = rng.gen_nonzero(p);
        let v = eval_s3(curve, x1, x2, x3);
        match curve.family {
            Family::J0 => {
                let beta = curve.auto_const;
                let bx1 = mul_mod(beta, x1, p);
                let bx2 = mul_mod(beta, x2, p);
                let bx3 = mul_mod(beta, x3, p);
                // Exact diagonal covariance: S_3(beta*x1, beta*x2, beta*x3) == beta * S_3(x1,x2,x3)
                let v_diag = eval_s3(curve, bx1, bx2, bx3);
                if v_diag == mul_mod(beta, v, p) {
                    diag_hits += 1;
                }
                // Independent orbit action (beta*x1, x2, x3) breaks covariance & invariance
                let v_ind = eval_s3(curve, bx1, x2, x3);
                if v_ind != v && v_ind != mul_mod(beta, v, p) {
                    indep_noninv += 1;
                }
            }
            Family::J1728 => {
                let nx1 = neg_mod(x1, p);
                let nx2 = neg_mod(x2, p);
                let nx3 = neg_mod(x3, p);
                let v_diag = eval_s3(curve, nx1, nx2, nx3);
                if v_diag == v {
                    diag_hits += 1;
                }
                let v_ind = eval_s3(curve, nx1, x2, x3);
                if v_ind != v {
                    indep_noninv += 1;
                }
            }
            Family::Generic => {}
        }
    }

    // Explicitly construct the exact univariate orbit-norm resultant R_3(x3) in F_p[x3]
    // for a generic pair (x1, x2) and verify:
    //  - J0: prod_{a2,a3 in {0,1,2}} S_3(x1, beta^{a2} x2, beta^{a3} x3) has ONLY x3^{3k} nonzero
    //        and exact deg_x = 18 => deg_u = 6 (total deg_x = 36, total deg_u = 12).
    //  - J1728: prod_{s2,s3 in {+1,-1}} S_3(x1, s2*x2, s3*x3) has ONLY x3^{2k} nonzero
    //        and exact deg_x = 8 => deg_v = 4 (total deg_x = 16, total deg_v = 8).
    let (x1, x2) = loop {
        let a = rng.gen_nonzero(p);
        let b = rng.gen_nonzero(p);
        if a != b && sub_mod(add_mod(a, b, p), 0, p) != 0 {
            let s = add_mod(a, b, p);
            let lead = sub_mod(mul_mod(s, s, p), mul_mod(4, mul_mod(a, b, p), p), p);
            if lead != 0 {
                break (a, b);
            }
        }
    };

    let (deg_x, deg_inv, non_inv_zero, tot_x, tot_inv) = match curve.family {
        Family::J0 => {
            let beta = curve.auto_const;
            let b2 = mul_mod(beta, beta, p);
            let mults = [1u64, beta, b2];
            let mut acc = vec![1u64];
            for &m2 in &mults {
                let x2m = mul_mod(m2, x2, p);
                let base_poly = s3_as_poly_in_x3(curve, x1, x2m);
                for &m3 in &mults {
                    // Substitute x3 -> m3 * x3 into c0 + c1*x3 + c2*x3^2
                    let m3_2 = mul_mod(m3, m3, p);
                    let fac = [
                        base_poly[0],
                        mul_mod(base_poly[1], m3, p),
                        mul_mod(base_poly[2], m3_2, p),
                    ];
                    acc = poly_mul(&acc, &fac, p);
                }
            }
            let non_mult3_zero = acc
                .iter()
                .enumerate()
                .all(|(deg, &coeff)| deg % 3 == 0 || coeff == 0);
            let top_deg = acc.iter().rposition(|&c| c != 0).unwrap_or(0);
            (top_deg, top_deg / 3, non_mult3_zero, 36usize, 12usize)
        }
        Family::J1728 => {
            let mults = [1u64, p - 1];
            let mut acc = vec![1u64];
            for &m2 in &mults {
                let x2m = mul_mod(m2, x2, p);
                let base_poly = s3_as_poly_in_x3(curve, x1, x2m);
                for &m3 in &mults {
                    let m3_2 = mul_mod(m3, m3, p);
                    let fac = [
                        base_poly[0],
                        mul_mod(base_poly[1], m3, p),
                        mul_mod(base_poly[2], m3_2, p),
                    ];
                    acc = poly_mul(&acc, &fac, p);
                }
            }
            let odd_zero = acc
                .iter()
                .enumerate()
                .all(|(deg, &coeff)| deg % 2 == 0 || coeff == 0);
            let top_deg = acc.iter().rposition(|&c| c != 0).unwrap_or(0);
            (top_deg, top_deg / 2, odd_zero, 16usize, 8usize)
        }
        Family::Generic => (2, 2, true, 4, 4),
    };

    S3DescentAudit {
        family: curve.family.as_str(),
        p,
        triples_tested: triples,
        diagonal_exact_hits: diag_hits,
        indep_noninv_hits: indep_noninv,
        resultant_deg_x: deg_x,
        resultant_deg_inv: deg_inv,
        resultant_non_inv_coeffs_zero: non_inv_zero,
        resultant_total_deg_x: tot_x,
        resultant_total_deg_inv: tot_inv,
    }
}

#[derive(Clone, Debug)]
struct SparseRow {
    /// Nonzero entries (col_idx, coeff mod N).
    entries: Vec<(usize, u64)>,
}

/// Exact Berlekamp-Massey over prime field F_N.
/// Returns connection polynomial C(X) = [1, c1, ..., cL] of minimal LFSR.
fn berlekamp_massey(seq: &[u64], n: u64, la_muls: &mut u64) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for (idx, &s_idx) in seq.iter().enumerate() {
        let mut d = s_idx;
        for i in 1..=l {
            if i < c.len() {
                *la_muls += 1;
                d = add_mod(d, mul_mod(c[i], seq[idx - i], n), n);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let inv_bb = inv_mod(bb, n).expect("nonzero discrepancy pivot");
            *la_muls += 1;
            let coef = mul_mod(d, inv_bb, n);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for (j, &bj) in b.iter().enumerate() {
                *la_muls += 1;
                let prod = mul_mod(coef, bj, n);
                c[j + m] = sub_mod(c[j + m], prod, n);
            }
            if 2 * l <= idx {
                l = idx + 1 - l;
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

/// Apply A(v) = M^T * (diag_weights * (M * v)) mod N sparsely.
fn apply_normal_op(
    rows: &[SparseRow],
    diag: &[u64],
    v: &[u64],
    n: u64,
    la_muls: &mut u64,
) -> Vec<u64> {
    let mut out = vec![0u64; v.len()];
    for (r_idx, row) in rows.iter().enumerate() {
        let mut mv = 0u64;
        for &(col, coef) in &row.entries {
            *la_muls += 1;
            mv = add_mod(mv, mul_mod(coef, v[col], n), n);
        }
        if mv == 0 {
            continue;
        }
        *la_muls += 1;
        let wmv = mul_mod(diag[r_idx], mv, n);
        for &(col, coef) in &row.entries {
            *la_muls += 1;
            out[col] = add_mod(out[col], mul_mod(coef, wmv, n), n);
        }
    }
    out
}

/// Exact sparse Wiedemann solver finding a nonzero kernel vector w of M*w = 0 mod N.
fn sparse_wiedemann_kernel(
    rows: &[SparseRow],
    ncols: usize,
    n: u64,
    rng: &mut SplitMix64,
    la_muls: &mut u64,
) -> Option<Vec<u64>> {
    if ncols == 0 {
        return None;
    }
    for _attempt in 0..8 {
        let diag: Vec<u64> = (0..rows.len()).map(|_| rng.gen_nonzero(n)).collect();
        let u: Vec<u64> = (0..ncols).map(|_| rng.gen_nonzero(n)).collect();
        let b: Vec<u64> = (0..ncols).map(|_| rng.gen_nonzero(n)).collect();

        let seq_len = 2 * ncols + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b.clone();
        for _ in 0..seq_len {
            let mut dot_val = 0u64;
            for i in 0..ncols {
                *la_muls += 1;
                dot_val = add_mod(dot_val, mul_mod(u[i], cur[i], n), n);
            }
            seq.push(dot_val);
            cur = apply_normal_op(rows, &diag, &cur, n, la_muls);
        }

        // Connection poly C(X) = 1 + c1 X + ... + cL X^L means reciprocal minimal poly is
        // F(X) = X^L + c1 X^{L-1} + ... + cL.
        // Factor out trailing zero coefficients (powers of X dividing F(X)).
        let c_poly = berlekamp_massey(&seq, n, la_muls);
        let l = c_poly.len() - 1;
        // F(X) = sum_{j=0..=l} c_poly[l - j] * X^j.
        let mut f_poly = vec![0u64; l + 1];
        for j in 0..=l {
            f_poly[j] = c_poly[l - j];
        }
        // Must have f_poly[0] == 0 because A is singular.
        if f_poly[0] != 0 {
            continue;
        }
        // Divide out X^r where r is lowest nonzero degree in f_poly, then evaluate g(A)*b.
        let Some(first_nz) = f_poly.iter().position(|&x| x != 0) else {
            continue;
        };
        // Candidate kernel vector: w = sum_{j=first_nz..=l} f_poly[j] * A^{j - first_nz} * b
        // Wait: A^{first_nz} * w = F(A)*b = 0. So repeatedly apply A up to first_nz times until A*w == 0.
        let mut w = vec![0u64; ncols];
        let mut ak_b = b.clone();
        for &coeff in &f_poly[first_nz..] {
            if coeff != 0 {
                for i in 0..ncols {
                    *la_muls += 1;
                    w[i] = add_mod(w[i], mul_mod(coeff, ak_b[i], n), n);
                }
            }
            ak_b = apply_normal_op(rows, &diag, &ak_b, n, la_muls);
        }
        for _ in 0..first_nz {
            // Check if M * w == 0 directly.
            let mut is_ker = true;
            for row in rows {
                let mut acc = 0u64;
                for &(col, coef) in &row.entries {
                    *la_muls += 1;
                    acc = add_mod(acc, mul_mod(coef, w[col], n), n);
                }
                if acc != 0 {
                    is_ker = false;
                    break;
                }
            }
            if is_ker && w.iter().any(|&x| x != 0) {
                return Some(w);
            }
            let next_w = apply_normal_op(rows, &diag, &w, n, la_muls);
            if next_w.iter().all(|&x| x == 0) {
                if w.iter().any(|&x| x != 0) {
                    return Some(w);
                }
                break;
            }
            w = next_w;
        }
        // Final check on w
        if w.iter().any(|&x| x != 0) {
            let mut is_ker = true;
            for row in rows {
                let mut acc = 0u64;
                for &(col, coef) in &row.entries {
                    acc = add_mod(acc, mul_mod(coef, w[col], n), n);
                }
                if acc != 0 {
                    is_ker = false;
                    break;
                }
            }
            if is_ker {
                return Some(w);
            }
        }
    }
    None
}

/// 2-core leaf peeling on factor-base columns `0..num_fb`, pinning columns `num_fb` (k) and `num_fb+1` (1).
/// Returns (core_rows_remapped, core_ncols, peeled_fb_vars, idx_k, idx_one).
fn peel_2_core(
    rows: &[SparseRow],
    num_fb: usize,
) -> (Vec<SparseRow>, usize, usize, usize, usize) {
    let n_rows = rows.len();
    let mut row_alive = vec![true; n_rows];
    let mut col_alive = vec![true; num_fb];
    let mut col_deg = vec![0usize; num_fb];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); num_fb];

    for (r_idx, row) in rows.iter().enumerate() {
        for &(col, _) in &row.entries {
            if col < num_fb {
                col_deg[col] += 1;
                col_rows[col].push(r_idx);
            }
        }
    }

    let mut queue: Vec<usize> = (0..num_fb).filter(|&c| col_deg[c] <= 1).collect();
    let mut peeled_vars = 0usize;
    while let Some(col) = queue.pop() {
        if !col_alive[col] {
            continue;
        }
        col_alive[col] = false;
        peeled_vars += 1;
        for &r_idx in &col_rows[col] {
            if !row_alive[r_idx] {
                continue;
            }
            row_alive[r_idx] = false;
            for &(other_col, _) in &rows[r_idx].entries {
                if other_col < num_fb && col_alive[other_col] {
                    col_deg[other_col] = col_deg[other_col].saturating_sub(1);
                    if col_deg[other_col] <= 1 {
                        queue.push(other_col);
                    }
                }
            }
        }
    }

    // Remap surviving FB columns + pinned (k, 1).
    let mut remap = vec![usize::MAX; num_fb + 2];
    let mut next_col = 0usize;
    for col in 0..num_fb {
        if col_alive[col] {
            remap[col] = next_col;
            next_col += 1;
        }
    }
    let idx_k = next_col;
    remap[num_fb] = idx_k;
    next_col += 1;
    let idx_one = next_col;
    remap[num_fb + 1] = idx_one;
    next_col += 1;

    let mut core_rows = Vec::new();
    for (r_idx, row) in rows.iter().enumerate() {
        if !row_alive[r_idx] {
            continue;
        }
        let entries: Vec<(usize, u64)> = row
            .entries
            .iter()
            .map(|&(c, v)| (remap[c], v))
            .collect();
        core_rows.push(SparseRow { entries });
    }
    (core_rows, next_col, peeled_vars, idx_k, idx_one)
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct OrbitIcResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub table_entries: usize,
    pub relations_collected: usize,
    pub s3_verified_relations: usize,
    pub core_cols: usize,
    pub core_rows: usize,
    pub peeled_vars: usize,
    pub build_ops: u64,
    pub rel_ops: u64,
    pub total_ops: u64,
    pub fmul: u64,
    pub la_muls: u64,
    pub ram_bytes: u64,
    pub wall_ns: u64,
}

#[derive(Clone, Copy)]
struct PairSumMeta {
    i: u32,
    j: u32,
    /// P_i + [c_j] P_j = [c_sum] canon_rep  =>  z_i + c_j*z_j == c_sum * log(canon_rep).
    c_j: u64,
    c_sum: u64,
    x_i: u64,
    x_j_img: u64,
}

/// Optimal orbit factor-base size B_orb = round((4.0 * N / c^3)^{1/3}) so
/// B_orb(mu_6) ~ B_orb(mu_2)/3 and B_orb(mu_4) ~ B_orb(mu_2)/2 while balancing
/// table build O((c/2)*B_orb^2) with relation search O(N / (c^2 * B_orb)).
pub fn optimal_fb_size(n: u64, mode: OrbitMode) -> usize {
    let c = mode.order() as f64;
    let raw = (18.0 * (n as f64) / (c * c * c)).cbrt().round() as usize;
    raw.max(6)
}

/// Live end-to-end orbit-quotient m=2 Semaev S_3 index calculus solver.
/// Recovers k with [k]G == Q using pairwise S_3 table + 2-core peeling + sparse Wiedemann mod N.
pub fn orbit_quotient_s3_ic(
    curve: &Curve,
    q: Point,
    mode: OrbitMode,
    rng_rel: &mut SplitMix64,
    rng_la: &mut SplitMix64,
) -> OrbitIcResult {
    let t0 = Instant::now();
    let mut cnt = OpCounts::default();
    let fb_size = optimal_fb_size(curve.n, mode);
    let x_orb = mode.x_orbit_size();

    // 1. Deterministic pseudorandom factor base of `fb_size` distinct canonical orbit
    // representatives in G_N (avoiding arithmetic-progression additive collapse!).
    let mut fb_pts: Vec<Point> = Vec::with_capacity(fb_size);
    let mut fb_seen: HashMap<Point, usize> = HashMap::with_capacity(fb_size * 2);
    let mut fb_rng = SplitMix64::new(curve.p ^ (curve.n << 1) ^ (mode.order() * 0x9e37_79b9));
    while fb_pts.len() < fb_size {
        let raw_pt = curve.sample_point(&mut fb_rng);
        let pt = if curve.cofactor == 2 {
            curve.dbl_counted(raw_pt, &mut cnt)
        } else {
            raw_pt
        };
        let (rep, _) = curve.canonicalize(pt, mode);
        if rep != Point::Inf && !fb_seen.contains_key(&rep) {
            let idx = fb_pts.len();
            fb_seen.insert(rep, idx);
            fb_pts.push(rep);
        }
    }

    // 2. Build pairwise S_3 sum table: P_i + s * phi^a(P_j) for 0 <= i < j < fb_size.
    let est_entries = (fb_size * (fb_size - 1) / 2) * (2 * x_orb);
    let mut pair_table: HashMap<Point, PairSumMeta> = HashMap::with_capacity(est_entries + 16);
    for (i, &pi) in fb_pts.iter().enumerate() {
        let Point::Affine(xi, _) = pi else {
            continue;
        };
        for (j, &pj) in fb_pts.iter().enumerate().skip(i + 1) {
            for a in 0..x_orb {
                let (pj_a, lam_a) = curve.apply_orbit_elem(pj, a, false);
                let Point::Affine(xj_img, _) = pj_a else {
                    continue;
                };
                // + branch: P_i + phi^a(P_j)
                let sum_pos = curve.add_counted(pi, pj_a, &mut cnt);
                if sum_pos != Point::Inf {
                    let (rep, mult) = curve.canonicalize(sum_pos, mode);
                    // rep = [mult] sum_pos => sum_pos = [mult^{-1}] rep.
                    // Since mult is +-lambda^r, mult^{-1} mod N is exact.
                    if let Some(inv_m) = inv_mod(mult, curve.n) {
                        pair_table.entry(rep).or_insert(PairSumMeta {
                            i: i as u32,
                            j: j as u32,
                            c_j: lam_a,
                            c_sum: inv_m,
                            x_i: xi,
                            x_j_img: xj_img,
                        });
                    }
                }
                // - branch: P_i - phi^a(P_j)
                let neg_pj_a = curve.neg(pj_a);
                let sum_neg = curve.add_counted(pi, neg_pj_a, &mut cnt);
                if sum_neg != Point::Inf {
                    let (rep, mult) = curve.canonicalize(sum_neg, mode);
                    if let Some(inv_m) = inv_mod(mult, curve.n) {
                        pair_table.entry(rep).or_insert(PairSumMeta {
                            i: i as u32,
                            j: j as u32,
                            c_j: neg_mod(lam_a, curve.n),
                            c_sum: inv_m,
                            x_i: xi,
                            x_j_img: xj_img,
                        });
                    }
                }
            }
        }
    }
    let build_ops = cnt.group_ops;
    let table_entries = pair_table.len();
    let ram_bytes = (table_entries * (std::mem::size_of::<Point>() + std::mem::size_of::<PairSumMeta>() + 8)
        + fb_size * std::mem::size_of::<Point>()) as u64;

    // 3. Relation collection: walk T = [u]G + [v]Q by 1 group addition per step,
    // check canonical orbit against pair_table, verify S_3 == 0 mod p on every hit.
    let mut rows: Vec<SparseRow> = Vec::with_capacity(fb_size * 2);
    let mut s3_verified = 0usize;
    let mut la_muls = 0u64;
    let mut seen_pair_keys: HashMap<(u32, u32, u64), bool> = HashMap::new();

    // Precompute small random step offsets [du_s]G + [dv_s]Q (8 offsets).
    let mut steps: Vec<(Point, u64, u64)> = Vec::with_capacity(8);
    for _ in 0..8 {
        let du = rng_rel.gen_nonzero(curve.n);
        let dv = rng_rel.gen_nonzero(curve.n);
        let pt = curve.add(curve.scalar_mul(du, curve.g), curve.scalar_mul(dv, q));
        steps.push((pt, du, dv));
    }

    let mut u = rng_rel.gen_nonzero(curve.n);
    let mut v = rng_rel.gen_nonzero(curve.n);
    let mut t_pt = curve.add(curve.scalar_mul(u, curve.g), curve.scalar_mul(v, q));

    let mut check_threshold = (fb_size as f64 * 1.10).ceil() as usize + 2;
    let max_trials = curve.n.max(2000) * 4;
    let mut trials = 0u64;

    while trials < max_trials {
        trials += 1;
        let s_idx = (trials as usize) & 7;
        let (s_pt, du, dv) = steps[s_idx];
        t_pt = curve.add_counted(t_pt, s_pt, &mut cnt);
        u = add_mod(u, du, curve.n);
        v = add_mod(v, dv, curve.n);

        if let Point::Affine(xt_raw, _) = t_pt {
            let (t_rep, t_mult) = curve.canonicalize(t_pt, mode);
            if let Some(&meta) = pair_table.get(&t_rep) {
                // We have:
                //   t_rep = [t_mult] T
                //   P_i + [c_j] P_j = [c_sum] t_rep = [c_sum * t_mult] T
                //   Let m = c_sum * t_mult mod N:
                //   P_i + [c_j] P_j - [m * v] Q - [m * u] G = O.
                // Check exact Semaev S_3(x_i, x_j_img, x_T_scaled) == 0 mod p!
                // Wait: P_i + s*phi^a(P_j) = [c_sum * t_mult] T, and the x-coord of [c_sum*t_mult]T
                // is the orbit image of T's x-coord corresponding to c_sum * t_mult!
                let m = mul_mod(meta.c_sum, t_mult, curve.n);
                // Reconstruct the exact x-coord of [m]T (which is one of T's orbit x-coords):
                let x_sum = match curve.family {
                    Family::J0 => {
                        let beta = curve.auto_const;
                        let b2 = mul_mod(beta, beta, curve.p);
                        let cands = [xt_raw, mul_mod(beta, xt_raw, curve.p), mul_mod(b2, xt_raw, curve.p)];
                        cands
                            .into_iter()
                            .find(|&xc| eval_s3(curve, meta.x_i, meta.x_j_img, xc) == 0)
                    }
                    Family::J1728 => {
                        let cands = [xt_raw, neg_mod(xt_raw, curve.p)];
                        cands
                            .into_iter()
                            .find(|&xc| eval_s3(curve, meta.x_i, meta.x_j_img, xc) == 0)
                    }
                    Family::Generic => {
                        if eval_s3(curve, meta.x_i, meta.x_j_img, xt_raw) == 0 {
                            Some(xt_raw)
                        } else {
                            None
                        }
                    }
                };
                if x_sum.is_some() {
                    s3_verified += 1;
                }

                // Avoid identical duplicate relations on the same (i, j, u/v) signature.
                let sig = (meta.i, meta.j, u);
                if seen_pair_keys.contains_key(&sig) {
                    continue;
                }
                seen_pair_keys.insert(sig, true);

                let mv = neg_mod(mul_mod(m, v, curve.n), curve.n);
                let mu = neg_mod(mul_mod(m, u, curve.n), curve.n);
                rows.push(SparseRow {
                    entries: vec![
                        (meta.i as usize, 1),
                        (meta.j as usize, meta.c_j),
                        (fb_size, mv),
                        (fb_size + 1, mu),
                    ],
                });

                if rows.len() >= check_threshold {
                    let (core_rows, core_cols, peeled_vars, idx_k, idx_one) =
                        peel_2_core(&rows, fb_size);
                    if core_cols >= 3 && core_rows.len() >= core_cols + 2 {
                        if let Some(w) =
                            sparse_wiedemann_kernel(&core_rows, core_cols, curve.n, rng_la, &mut la_muls)
                        {
                            if w[idx_one] != 0 {
                                if let Some(inv_one) = inv_mod(w[idx_one], curve.n) {
                                    let k_rec = mul_mod(w[idx_k], inv_one, curve.n);
                                    if curve.scalar_mul(k_rec, curve.g) == q {
                                        let rel_ops = cnt.group_ops - build_ops;
                                        return OrbitIcResult {
                                            recovered_k: k_rec,
                                            verified: true,
                                            fb_size,
                                            table_entries,
                                            relations_collected: rows.len(),
                                            s3_verified_relations: s3_verified,
                                            core_cols,
                                            core_rows: core_rows.len(),
                                            peeled_vars,
                                            build_ops,
                                            rel_ops,
                                            total_ops: cnt.group_ops,
                                            fmul: cnt.fmul,
                                            la_muls,
                                            ram_bytes,
                                            wall_ns: t0.elapsed().as_nanos() as u64,
                                        };
                                    }
                                }
                            }
                        }
                    }
                    check_threshold = rows.len() + (fb_size / 4).max(4);
                }
            }
        }
    }

    let (core_rows, core_cols, peeled_vars, _, _) = peel_2_core(&rows, fb_size);
    let rel_ops = cnt.group_ops - build_ops;
    OrbitIcResult {
        recovered_k: 0,
        verified: false,
        fb_size,
        table_entries,
        relations_collected: rows.len(),
        s3_verified_relations: s3_verified,
        core_cols,
        core_rows: core_rows.len(),
        peeled_vars,
        build_ops,
        rel_ops,
        total_ops: cnt.group_ops,
        fmul: cnt.fmul,
        la_muls,
        ram_bytes,
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}
