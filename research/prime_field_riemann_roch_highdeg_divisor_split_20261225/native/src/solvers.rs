#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use crate::curve::{Curve, Point};
use crate::field::{CostCounter, Fp};
use crate::rng::Rng;
use crate::rr::{combine_funcs, extract_residual_divisor, rr_kernel, PencilR2};

/// Sparse row of a mod-`N` relation matrix: pairs `(col_index, coeff_mod_N)`.
pub type SparseRow = Vec<(usize, u64)>;

/// Exact Berlekamp–Massey over prime field `F_N`, returning connection polynomial
/// `C(X) = c_0 + c_1 X + ... + c_L X^L` (`c_0 = 1`) such that
/// `sum_{j=0}^L c_j s_{i - j} = 0` for all `i >= L`.
fn berlekamp_massey(seq: &[u64], f: Fp, c: &mut CostCounter) -> Vec<u64> {
    let mut cur = vec![1u64];
    let mut prev = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_disc = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n];
        for i in 1..=l {
            if cur[i] != 0 && seq[n - i] != 0 {
                let prod = f.mul(cur[i], seq[n - i], c);
                d = f.add(d, prod);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let temp = cur.clone();
            let inv_b = f.inv(b_disc, c).expect("nonzero discrepancy");
            let coef = f.mul(d, inv_b, c);
            if cur.len() < prev.len() + m {
                cur.resize(prev.len() + m, 0);
            }
            for (i, &pv) in prev.iter().enumerate() {
                if pv != 0 {
                    let prod = f.mul(coef, pv, c);
                    cur[i + m] = f.sub(cur[i + m], prod);
                }
            }
            if 2 * l <= n {
                l = n + 1 - l;
                prev = temp;
                b_disc = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    cur.truncate(l + 1);
    cur
}

/// Applies `S v = A^T (D (A v))` in `F_N^cols` without ever forming `S` densely.
fn apply_sym_sparse(
    rows: &[SparseRow],
    diag: &[u64],
    v: &[u64],
    cols: usize,
    f: Fp,
    c: &mut CostCounter,
) -> Vec<u64> {
    let mut out = vec![0u64; cols];
    for (row, &d_i) in rows.iter().zip(diag.iter()) {
        let mut dot = 0u64;
        for &(col, val) in row {
            let prod = f.mul(val, v[col], c);
            dot = f.add(dot, prod);
        }
        if dot == 0 {
            continue;
        }
        let scaled = f.mul(dot, d_i, c);
        for &(col, val) in row {
            let prod = f.mul(scaled, val, c);
            out[col] = f.add(out[col], prod);
        }
    }
    out
}

/// Verifies `A v == 0 mod N`.
fn is_in_kernel(rows: &[SparseRow], v: &[u64], f: Fp) -> bool {
    for row in rows {
        let mut dot = 0u64;
        for &(col, val) in row {
            let prod = f.mul_raw(val, v[col]);
            dot = f.add(dot, prod);
        }
        if dot != 0 {
            return false;
        }
    }
    true
}

/// Exact sparse symmetric Wiedemann right-kernel solver over `F_N` (`N` prime).
/// Finds a nonzero vector `v` with `A v = 0 mod N` and `v[0] != 0`.
pub fn sparse_wiedemann_kernel(
    rows: &[SparseRow],
    cols: usize,
    n_mod: u64,
    rng: &mut Rng,
    c: &mut CostCounter,
) -> Option<Vec<u64>> {
    let f = Fp::new(n_mod);
    let r_len = rows.len();

    for _attempt in 0..16 {
        let diag: Vec<u64> = (0..r_len).map(|_| 1 + rng.gen_range(n_mod - 1)).collect();
        let u: Vec<u64> = (0..cols).map(|_| rng.gen_range(n_mod)).collect();
        let w: Vec<u64> = (0..cols).map(|_| 1 + rng.gen_range(n_mod - 1)).collect();

        // Generate Krylov scalar sequence s_t = u^T S^t w for t = 0..2*cols.
        let mut seq = Vec::with_capacity(2 * cols + 2);
        let mut cur = w.clone();
        for _ in 0..(2 * cols + 2) {
            let mut dot = 0u64;
            for (&ui, &ci) in u.iter().zip(cur.iter()) {
                if ui != 0 && ci != 0 {
                    let prod = f.mul(ui, ci, c);
                    dot = f.add(dot, prod);
                }
            }
            seq.push(dot);
            cur = apply_sym_sparse(rows, &diag, &cur, cols, f, c);
        }

        let conn = berlekamp_massey(&seq, f, c);
        // Minimal polynomial m(X) = sum_{j=0}^L m_j X^j where m_j = conn[L - j].
        let deg = conn.len() - 1;
        if deg == 0 {
            continue;
        }
        let mut min_poly = vec![0u64; deg + 1];
        for j in 0..=deg {
            min_poly[j] = conn[deg - j];
        }
        // Strip leading powers of X (so min_poly(X) = X^k * q(X) with k >= 1).
        let mut k_zero = 0usize;
        while k_zero <= deg && min_poly[k_zero] == 0 {
            k_zero += 1;
        }
        if k_zero == 0 || k_zero > deg {
            continue;
        }

        // Compute v = q(S) w where q(X) = sum_{j=k_zero}^deg min_poly[j] X^{j - k_zero}.
        let mut v = vec![0u64; cols];
        let mut cur_w = w;
        for &mj in &min_poly[k_zero..=deg] {
            if mj != 0 {
                for (vi, &wi) in v.iter_mut().zip(cur_w.iter()) {
                    let prod = f.mul(mj, wi, c);
                    *vi = f.add(*vi, prod);
                }
            }
            cur_w = apply_sym_sparse(rows, &diag, &cur_w, cols, f, c);
        }

        // Apply S repeatedly until S v == 0 while v != 0 (handles k_zero > 1).
        for _ in 0..k_zero {
            let sv = apply_sym_sparse(rows, &diag, &v, cols, f, c);
            if sv.iter().all(|&x| x == 0) {
                break;
            }
            v = sv;
        }

        if v[0] != 0 && is_in_kernel(rows, &v, f) {
            return Some(v);
        }
    }
    None
}

/// Builds a canonical half-factor-base `[G, Q, P_2, ..., P_{m-1}]` (distinct x-coordinates)
/// plus a fast lookup map `x -> (col_idx, canonical_y)`.
pub struct FactorBase {
    pub points: Vec<Point>,
    pub x_map: HashMap<u64, (usize, u64)>,
}

impl FactorBase {
    pub fn build(curve: &Curve, target_q: Point, size: usize) -> Self {
        let mut points = Vec::with_capacity(size);
        let mut x_map = HashMap::with_capacity(size * 2);

        if let Point::Aff(xg, yg) = curve.gen {
            points.push(curve.gen);
            x_map.insert(xg, (0, yg));
        }
        if let Point::Aff(xq, yq) = target_q {
            x_map.entry(xq).or_insert_with(|| {
                points.push(target_q);
                (1, yq)
            });
        }
        let all_canon = curve.list_canonical_points();
        for pt in all_canon {
            if points.len() >= size {
                break;
            }
            if let Point::Aff(x, y) = pt {
                x_map.entry(x).or_insert_with(|| {
                    let idx = points.len();
                    points.push(pt);
                    (idx, y)
                });
            }
        }
        Self { points, x_map }
    }

    pub fn lookup(&self, pt: Point) -> Option<(usize, i8)> {
        match pt {
            Point::Inf => None,
            Point::Aff(x, y) => self.x_map.get(&x).map(|&(idx, cy)| {
                if y == cy {
                    (idx, 1)
                } else {
                    (idx, -1)
                }
            }),
        }
    }
}

/// Converts signed `(col_idx, sign)` terms into a canonical sparse row mod `N` (combining duplicates).
fn to_sparse_row(terms: &[(usize, i8)], n_mod: u64) -> SparseRow {
    let mut acc: HashMap<usize, i64> = HashMap::new();
    for &(col, s) in terms {
        *acc.entry(col).or_insert(0) += s as i64;
    }
    let mut row: SparseRow = acc
        .into_iter()
        .filter_map(|(col, val)| {
            let v = val.rem_euclid(n_mod as i64) as u64;
            if v == 0 {
                None
            } else {
                Some((col, v))
            }
        })
        .collect();
    row.sort_by_key(|&(col, _)| col);
    row
}

#[derive(Clone, Debug)]
pub struct EcdlpSolveResult {
    pub verified: bool,
    pub k_rec: u64,
    pub trials: u64,
    pub ops30_total: u64,
    pub wall_us: u64,
}

/// Compresses sparse rows onto active columns (preserving col 0 = G and col 1 = Q).
fn compress_active_columns(rows: &[SparseRow], m: usize) -> (Vec<SparseRow>, usize) {
    let mut used = vec![false; m];
    used[0] = true;
    used[1] = true;
    for row in rows {
        for &(col, _) in row {
            used[col] = true;
        }
    }
    let mut remap = vec![usize::MAX; m];
    let mut active = 0usize;
    for (old, &is_u) in used.iter().enumerate() {
        if is_u {
            remap[old] = active;
            active += 1;
        }
    }
    let mapped = rows
        .iter()
        .map(|row| {
            let mut r: SparseRow = row.iter().map(|&(col, val)| (remap[col], val)).collect();
            r.sort_by_key(|&(col, _)| col);
            r
        })
        .collect();
    (mapped, active)
}

/// Live end-to-end ECDLP solver using Riemann–Roch `L(d * O)` with `r = 1` and exact sparse Wiedemann.
pub fn solve_ecdlp_rr_r1(
    curve: &Curve,
    target_q: Point,
    d: usize,
    fb_size: usize,
    rng: &mut Rng,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    // Handle trivial target Q == +/- G immediately if x(Q) == x(G).
    if target_q == curve.gen {
        return EcdlpSolveResult {
            verified: true,
            k_rec: 1,
            trials: 0,
            ops30_total: 0,
            wall_us: t0.elapsed().as_micros() as u64,
        };
    }
    if target_q == curve.neg(curve.gen) {
        return EcdlpSolveResult {
            verified: true,
            k_rec: curve.order - 1,
            trials: 0,
            ops30_total: 0,
            wall_us: t0.elapsed().as_micros() as u64,
        };
    }

    let fb = FactorBase::build(curve, target_q, fb_size);
    let m = fb.points.len();
    let mut target_rels = m + 12;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels + 32);
    let mut seen_rows: HashSet<SparseRow> = HashSet::with_capacity(target_rels * 2);
    let mut col_hits = vec![0usize; m];
    let mut c_collect = CostCounter::default();
    let mut c_la = CostCounter::default();
    let mut trials = 0u64;
    let n_mod = curve.order;

    let mut chosen_idx = vec![0usize; d - 1];
    let mut prescribed = Vec::with_capacity(d - 1);
    let mut terms = Vec::with_capacity(d);

    loop {
        while rows.len() < target_rels || col_hits[0] < 2 || col_hits[1] < 2 {
            trials += 1;
            let mut k_start = 0usize;
            if col_hits[0] < 2 {
                chosen_idx[0] = 0;
                k_start = 1;
            } else if col_hits[1] < 2 {
                chosen_idx[0] = 1;
                k_start = 1;
            }
            for slot in k_start..(d - 1) {
                loop {
                    let cand = rng.gen_usize(m);
                    if !chosen_idx[..slot].contains(&cand) {
                        chosen_idx[slot] = cand;
                        break;
                    }
                }
            }
            prescribed.clear();
            terms.clear();
            for &idx in &chosen_idx {
                let sign = if rng.next_u64() & 1 == 0 { 1i8 } else { -1i8 };
                let pt = if sign == 1 {
                    fb.points[idx]
                } else {
                    curve.neg(fb.points[idx])
                };
                prescribed.push((pt, 1usize));
                terms.push((idx, sign));
            }

            let ker = rr_kernel(curve, d, &prescribed, &[], &mut c_collect);
            if ker.is_empty() {
                continue;
            }
            let ext = extract_residual_divisor(curve, &ker[0], &prescribed, rng, &mut c_collect);
            if ext.splits_completely && ext.residual_points.len() == 1 {
                let q_res = ext.residual_points[0];
                if let Some((q_col, q_sign)) = fb.lookup(q_res) {
                    terms.push((q_col, q_sign));
                    let row = to_sparse_row(&terms, n_mod);
                    if !row.is_empty() && seen_rows.insert(row.clone()) {
                        for &(col, _) in &row {
                            col_hits[col] += 1;
                        }
                        rows.push(row);
                    }
                }
            }
        }

        let (comp_rows, active_m) = compress_active_columns(&rows, m);
        if let Some(v) = sparse_wiedemann_kernel(&comp_rows, active_m, n_mod, rng, &mut c_la) {
            let fn_field = Fp::new(n_mod);
            let inv_v0 = fn_field.inv(v[0], &mut c_la).expect("v0 != 0");
            let k_rec = fn_field.mul(v[1], inv_v0, &mut c_la);
            let verified = curve.scalar_mul_raw(k_rec, curve.gen) == target_q;
            if verified {
                let ops30_collect = c_collect.ops30();
                let ops30_la = c_la.ops30();
                return EcdlpSolveResult {
                    verified: true,
                    k_rec,
                    trials,
                    ops30_total: ops30_collect + ops30_la,
                    wall_us: t0.elapsed().as_micros() as u64,
                };
            }
        }
        target_rels = rows.len() + 12;
    }
}

/// Live end-to-end ECDLP solver using Riemann–Roch `L(d * O)` with `r = 2` linear pencil
/// (`f_lam = f1 + lam * f2`) and exact sparse Wiedemann.
pub fn solve_ecdlp_rr_r2_pencil(
    curve: &Curve,
    target_q: Point,
    d: usize,
    fb_size: usize,
    rng: &mut Rng,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    if target_q == curve.gen {
        return EcdlpSolveResult {
            verified: true,
            k_rec: 1,
            trials: 0,
            ops30_total: 0,
            wall_us: t0.elapsed().as_micros() as u64,
        };
    }
    if target_q == curve.neg(curve.gen) {
        return EcdlpSolveResult {
            verified: true,
            k_rec: curve.order - 1,
            trials: 0,
            ops30_total: 0,
            wall_us: t0.elapsed().as_micros() as u64,
        };
    }

    let fb = FactorBase::build(curve, target_q, fb_size);
    let m = fb.points.len();
    let mut target_rels = m + 12;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels + 32);
    let mut seen_rows: HashSet<SparseRow> = HashSet::with_capacity(target_rels * 2);
    let mut col_hits = vec![0usize; m];
    let mut c_collect = CostCounter::default();
    let mut c_la = CostCounter::default();
    let mut trials = 0u64;
    let n_mod = curve.order;
    let f = curve.f;

    let mut chosen_idx = vec![0usize; d - 2];
    let mut prescribed = Vec::with_capacity(d - 2);
    let mut terms = Vec::with_capacity(d);

    loop {
        while rows.len() < target_rels || col_hits[0] < 2 || col_hits[1] < 2 {
            let mut k_start = 0usize;
            if col_hits[0] < 2 {
                chosen_idx[0] = 0;
                k_start = 1;
            } else if col_hits[1] < 2 {
                chosen_idx[0] = 1;
                k_start = 1;
            } else if let Some((uncov, _)) = col_hits.iter().enumerate().find(|&(_, &h)| h == 0) {
                chosen_idx[0] = uncov;
                k_start = 1;
            }
            for slot in k_start..(d - 2) {
                loop {
                    let cand = rng.gen_usize(m);
                    if !chosen_idx[..slot].contains(&cand) {
                        chosen_idx[slot] = cand;
                        break;
                    }
                }
            }
            prescribed.clear();
            terms.clear();
            for &idx in &chosen_idx {
                let sign = if rng.next_u64() & 1 == 0 { 1i8 } else { -1i8 };
                let pt = if sign == 1 {
                    fb.points[idx]
                } else {
                    curve.neg(fb.points[idx])
                };
                prescribed.push((pt, 1usize));
                terms.push((idx, sign));
            }
            let ker = rr_kernel(curve, d, &prescribed, &[], &mut c_collect);
            if ker.len() < 2 {
                continue;
            }
            let Some(pencil) =
                PencilR2::build(curve, ker[0].clone(), ker[1].clone(), &prescribed, &mut c_collect)
            else {
                continue;
            };

            let lam_start = rng.gen_range(f.p);
            let max_scan = f.p.min(4096);
            for step in 0..max_scan {
                let lam = (lam_start + step) % f.p;
                trials += 1;
                if let Some((x1, x2)) = pencil.split_roots_at(lam, f, &mut c_collect) {
                    if fb.x_map.contains_key(&x1) && fb.x_map.contains_key(&x2) {
                        let func = combine_funcs(
                            d,
                            &[pencil.f1.clone(), pencil.f2.clone()],
                            &[1, lam],
                            f,
                            &mut c_collect,
                        );
                        let ext =
                            extract_residual_divisor(curve, &func, &prescribed, rng, &mut c_collect);
                        if ext.splits_completely
                            && ext.abel_jacobi_ok
                            && ext.residual_points.len() == 2
                        {
                            if let (Some((c1, s1)), Some((c2, s2))) = (
                                fb.lookup(ext.residual_points[0]),
                                fb.lookup(ext.residual_points[1]),
                            ) {
                                let mut full_terms = terms.clone();
                                full_terms.push((c1, s1));
                                full_terms.push((c2, s2));
                                let row = to_sparse_row(&full_terms, n_mod);
                                if !row.is_empty() && seen_rows.insert(row.clone()) {
                                    for &(col, _) in &row {
                                        col_hits[col] += 1;
                                    }
                                    rows.push(row);
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }

        let (comp_rows, active_m) = compress_active_columns(&rows, m);
        if let Some(v) = sparse_wiedemann_kernel(&comp_rows, active_m, n_mod, rng, &mut c_la) {
            let fn_field = Fp::new(n_mod);
            let inv_v0 = fn_field.inv(v[0], &mut c_la).expect("v0 != 0");
            let k_rec = fn_field.mul(v[1], inv_v0, &mut c_la);
            let verified = curve.scalar_mul_raw(k_rec, curve.gen) == target_q;
            if verified {
                let ops30_collect = c_collect.ops30();
                let ops30_la = c_la.ops30();
                return EcdlpSolveResult {
                    verified: true,
                    k_rec,
                    trials,
                    ops30_total: ops30_collect + ops30_la,
                    wall_us: t0.elapsed().as_micros() as u64,
                };
            }
        }
        target_rels = rows.len() + 12;
    }
}

/// Matched cold `W = 16` Montgomery-batched cycle-free `r`-adding Pollard rho baseline.
pub fn solve_ecdlp_pollard_rho_w16(
    curve: &Curve,
    target_q: Point,
    walks: usize,
    rng: &mut Rng,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let f = curve.f;
    let n = curve.order;
    let fn_field = Fp::new(n);
    let mut c = CostCounter::default();

    // 16-step r-adding table built incrementally in O(1) ops per entry (no 96-mul fixed overhead!)
    const R_STEPS: usize = 16;
    let mut step_u = [0u64; R_STEPS];
    let mut step_v = [0u64; R_STEPS];
    let mut step_pt = [Point::Inf; R_STEPS];
    step_u[0] = 1;
    step_v[0] = 0;
    step_pt[0] = curve.gen;
    step_u[1] = 0;
    step_v[1] = 1;
    step_pt[1] = target_q;
    for j in 2..R_STEPS {
        let i1 = rng.gen_usize(j);
        let i2 = rng.gen_usize(j);
        step_u[j] = fn_field.add(step_u[i1], step_u[i2]);
        step_v[j] = fn_field.add(step_v[i1], step_v[i2]);
        step_pt[j] = curve.add(step_pt[i1], step_pt[i2], &mut c);
    }

    let mut w_pts = Vec::with_capacity(walks);
    let mut w_a = Vec::with_capacity(walks);
    let mut w_b = Vec::with_capacity(walks);
    // Start walks from distinct O(1)-cost combinations of table entries + 1 randomized base.
    let base_a = 1 + rng.gen_range(n - 1);
    let base_b = 1 + rng.gen_range(n - 1);
    let base_pt = curve.add(
        curve.scalar_mul(base_a, curve.gen, &mut c),
        curve.scalar_mul(base_b, target_q, &mut c),
        &mut c,
    );
    for i in 0..walks {
        let j1 = i % R_STEPS;
        let j2 = (i * 5 + 3) % R_STEPS;
        let p_tmp = curve.add(base_pt, step_pt[j1], &mut c);
        let pt = curve.add(p_tmp, step_pt[j2], &mut c);
        let a = fn_field.add(fn_field.add(base_a, step_u[j1]), step_u[j2]);
        let b = fn_field.add(fn_field.add(base_b, step_v[j1]), step_v[j2]);
        w_pts.push(pt);
        w_a.push(a);
        w_b.push(b);
    }

    // Store canonical x-coordinates (negation map equivalence) in table for exact collision detection.
    // On small 10..15b curves, every point is stored (DP mask = 0) so there is zero DP overhead
    // and zero fruitless cycles.
    let mut table: HashMap<u64, (u64, u64, u64)> = HashMap::new(); // x -> (y, a, b)
    let mut total_steps = 0u64;
    let mut dens = vec![0u64; walks];
    let mut nums = vec![0u64; walks];
    let mut chosen = vec![0usize; walks];

    loop {
        // Check collisions first
        for i in 0..walks {
            if let Point::Aff(x, y) = w_pts[i] {
                if let Some(&(ty, ta, tb)) = table.get(&x) {
                    // Either P == T (y == ty) or P == -T (y == -ty)
                    let (da, db) = if y == ty {
                        (fn_field.sub(ta, w_a[i]), fn_field.sub(w_b[i], tb))
                    } else {
                        (fn_field.add(ta, w_a[i]), fn_field.neg(fn_field.add(w_b[i], tb)))
                    };
                    if db != 0 {
                        let inv_db = fn_field.inv(db, &mut c).expect("db != 0");
                        let k_rec = fn_field.mul(da, inv_db, &mut c);
                        let verified = curve.scalar_mul_raw(k_rec, curve.gen) == target_q;
                        if verified {
                            let ops = c.ops30();
                            return EcdlpSolveResult {
                                verified: true,
                                k_rec,
                                trials: total_steps,
                                ops30_total: ops,
                                wall_us: t0.elapsed().as_micros() as u64,
                            };
                        }
                    }
                    // Self-collision / fruitless: re-randomize this walk
                    let a = 1 + rng.gen_range(n - 1);
                    let b = 1 + rng.gen_range(n - 1);
                    let p1 = curve.scalar_mul(a, curve.gen, &mut c);
                    let p2 = curve.scalar_mul(b, target_q, &mut c);
                    w_pts[i] = curve.add(p1, p2, &mut c);
                    w_a[i] = a;
                    w_b[i] = b;
                } else {
                    table.insert(x, (y, w_a[i], w_b[i]));
                }
            }
        }

        // One Montgomery-batched step across all `walks` walks.
        for i in 0..walks {
            let idx = match w_pts[i] {
                Point::Inf => 0,
                Point::Aff(x, _) => (x as usize) & (R_STEPS - 1),
            };
            chosen[i] = idx;
            match (w_pts[i], step_pt[idx]) {
                (Point::Aff(x1, y1), Point::Aff(x2, y2)) if x1 != x2 => {
                    dens[i] = f.sub(x2, x1);
                    nums[i] = f.sub(y2, y1);
                }
                _ => {
                    dens[i] = 0;
                    nums[i] = 0;
                }
            }
        }

        let invs = f.batch_inv(&dens, &mut c);
        for i in 0..walks {
            let idx = chosen[i];
            total_steps += 1;
            if dens[i] != 0 {
                if let (Point::Aff(x1, y1), Point::Aff(x2, _)) = (w_pts[i], step_pt[idx]) {
                    let lam = f.mul(nums[i], invs[i], &mut c);
                    let lam2 = f.sqr(lam, &mut c);
                    let x3 = f.sub(f.sub(lam2, x1), x2);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3), &mut c), y1);
                    w_pts[i] = Point::Aff(x3, y3);
                }
            } else {
                w_pts[i] = curve.add(w_pts[i], step_pt[idx], &mut c);
            }
            w_a[i] = fn_field.add(w_a[i], step_u[idx]);
            w_b[i] = fn_field.add(w_b[i], step_v[idx]);
        }
    }
}
