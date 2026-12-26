#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};

use crate::fp::{PolyFp, fp_add, fp_inv, fp_mul_counted, fp_pow, fp_sub};
use crate::polytope::{Pt2, Pt3, mixed_volume_2d, mixed_volume_3d};
use crate::SplitMix64;

/// Sparse bivariate polynomial over `F_p`.
#[derive(Clone, Debug)]
pub struct Poly2 {
    pub terms: BTreeMap<(u32, u32), u64>,
    pub p: u64,
}

impl Poly2 {
    pub fn new(p: u64) -> Self {
        Self {
            terms: BTreeMap::new(),
            p,
        }
    }

    pub fn add_term(&mut self, i: u32, j: u32, c: u64) {
        let cm = c % self.p;
        if cm == 0 {
            return;
        }
        let entry = self.terms.entry((i, j)).or_insert(0);
        *entry = fp_add(*entry, cm, self.p);
        if *entry == 0 {
            self.terms.remove(&(i, j));
        }
    }

    pub fn newton_polytope(&self) -> Vec<Pt2> {
        self.terms
            .keys()
            .map(|&(i, j)| Pt2::new(i64::from(i), i64::from(j)))
            .collect()
    }

    pub fn total_degree(&self) -> u32 {
        self.terms.keys().map(|&(i, j)| i + j).max().unwrap_or(0)
    }

    pub fn max_deg_x(&self) -> u32 {
        self.terms.keys().map(|&(i, _)| i).max().unwrap_or(0)
    }

    pub fn max_deg_y(&self) -> u32 {
        self.terms.keys().map(|&(_, j)| j).max().unwrap_or(0)
    }

    pub fn eval(&self, x: u64, y: u64) -> u64 {
        let mut acc = 0u64;
        for (&(i, j), &c) in &self.terms {
            let t = crate::fp::fp_mul(
                c,
                crate::fp::fp_mul(fp_pow(x, u64::from(i), self.p), fp_pow(y, u64::from(j), self.p), self.p),
                self.p,
            );
            acc = fp_add(acc, t, self.p);
        }
        acc
    }

    pub fn specialize_x(&self, x: u64, fmuls: &mut u64) -> PolyFp {
        let dy = self.max_deg_y() as usize;
        let mut coeffs = vec![0u64; dy + 1];
        for (&(i, j), &c) in &self.terms {
            let xp = fp_pow(x, u64::from(i), self.p);
            let prod = fp_mul_counted(c, xp, self.p, fmuls);
            coeffs[j as usize] = fp_add(coeffs[j as usize], prod, self.p);
        }
        PolyFp::from_coeffs(coeffs, self.p)
    }
}

/// Sparse trivariate polynomial over `F_p`.
#[derive(Clone, Debug)]
pub struct Poly3 {
    pub terms: BTreeMap<(u32, u32, u32), u64>,
    pub p: u64,
}

impl Poly3 {
    pub fn new(p: u64) -> Self {
        Self {
            terms: BTreeMap::new(),
            p,
        }
    }

    pub fn add_term(&mut self, i: u32, j: u32, k: u32, c: u64) {
        let cm = c % self.p;
        if cm == 0 {
            return;
        }
        let entry = self.terms.entry((i, j, k)).or_insert(0);
        *entry = fp_add(*entry, cm, self.p);
        if *entry == 0 {
            self.terms.remove(&(i, j, k));
        }
    }

    pub fn newton_polytope(&self) -> Vec<Pt3> {
        self.terms
            .keys()
            .map(|&(i, j, k)| Pt3::new(i64::from(i), i64::from(j), i64::from(k)))
            .collect()
    }

    pub fn total_degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|&(i, j, k)| i + j + k)
            .max()
            .unwrap_or(0)
    }

    pub fn eval(&self, x: u64, y: u64, z: u64) -> u64 {
        let mut acc = 0u64;
        for (&(i, j, k), &c) in &self.terms {
            let xp = fp_pow(x, u64::from(i), self.p);
            let yp = fp_pow(y, u64::from(j), self.p);
            let zp = fp_pow(z, u64::from(k), self.p);
            let t = crate::fp::fp_mul(
                c,
                crate::fp::fp_mul(crate::fp::fp_mul(xp, yp, self.p), zp, self.p),
                self.p,
            );
            acc = fp_add(acc, t, self.p);
        }
        acc
    }

    pub fn specialize_x(&self, x: u64, fmuls: &mut u64) -> Poly2 {
        let mut out = Poly2::new(self.p);
        for (&(i, j, k), &c) in &self.terms {
            let xp = fp_pow(x, u64::from(i), self.p);
            let prod = fp_mul_counted(c, xp, self.p, fmuls);
            out.add_term(j, k, prod);
        }
        out
    }
}

/// Metrics returned by a Macaulay elimination solve.
#[derive(Clone, Debug)]
pub struct EliminationStats {
    pub matrix_rows: usize,
    pub matrix_cols: usize,
    pub fmuls: u64,
    pub elim_poly_deg: usize,
    pub roots_found: usize,
}

/// Exact row-echelon elimination over `F_p` returning nonzero univariate polynomials in `x`
/// from rows whose `elim_cols` entries vanish identically.
fn eliminate_macaulay(
    rows_raw: &[Vec<u64>],
    n_elim: usize,
    keep_degs: &[u32],
    p: u64,
    fmuls: &mut u64,
) -> Option<PolyFp> {
    let ncols = n_elim + keep_degs.len();
    let mut mat = rows_raw.to_vec();
    let nrows = mat.len();
    let mut r = 0usize;
    for c in 0..n_elim {
        if r >= nrows {
            break;
        }
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(piv) = piv else {
            continue;
        };
        mat.swap(r, piv);
        let inv = fp_inv(mat[r][c], p);
        for val in mat[r].iter_mut().skip(c) {
            if *val != 0 {
                *val = fp_mul_counted(*val, inv, p, fmuls);
            }
        }
        let pivot_row = mat[r].clone();
        for row in mat.iter_mut().skip(r + 1) {
            let factor = row[c];
            if factor == 0 {
                continue;
            }
            row[c] = 0;
            for col in (c + 1)..ncols {
                let pv = pivot_row[col];
                if pv != 0 {
                    let prod = fp_mul_counted(factor, pv, p, fmuls);
                    row[col] = fp_sub(row[col], prod, p);
                }
            }
        }
        r += 1;
    }

    let max_deg = keep_degs.iter().copied().max().unwrap_or(0) as usize;
    let mut g = PolyFp::zero(p);
    for row in mat.iter().skip(r) {
        let mut coeffs = vec![0u64; max_deg + 1];
        let mut nonzero = false;
        for (idx, &d) in keep_degs.iter().enumerate() {
            let v = row[n_elim + idx];
            if v != 0 {
                coeffs[d as usize] = v;
                nonzero = true;
            }
        }
        if nonzero {
            let poly = PolyFp::from_coeffs(coeffs, p);
            if g.is_zero() {
                g = poly.make_monic(fmuls);
            } else {
                g = g.gcd(&poly, fmuls);
            }
        }
    }
    if g.is_zero() || g.degree().unwrap_or(0) == 0 {
        None
    } else {
        Some(g)
    }
}

/// Build and solve a 2D Macaulay matrix given explicit shift sets `shifts_1`, `shifts_2`.
fn run_macaulay_2d_with_shifts(
    f1: &Poly2,
    f2: &Poly2,
    shifts1: &[(u32, u32)],
    shifts2: &[(u32, u32)],
    fmuls: &mut u64,
) -> (usize, usize, Option<PolyFp>) {
    let mut elim_set: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut keep_set: BTreeSet<u32> = BTreeSet::new();

    for &(sx, sy) in shifts1 {
        for &(i, j) in f1.terms.keys() {
            let (mi, mj) = (i + sx, j + sy);
            if mj == 0 {
                keep_set.insert(mi);
            } else {
                elim_set.insert((mi, mj));
            }
        }
    }
    for &(sx, sy) in shifts2 {
        for &(i, j) in f2.terms.keys() {
            let (mi, mj) = (i + sx, j + sy);
            if mj == 0 {
                keep_set.insert(mi);
            } else {
                elim_set.insert((mi, mj));
            }
        }
    }

    let elim_cols: Vec<(u32, u32)> = elim_set.into_iter().rev().collect();
    let keep_degs: Vec<u32> = keep_set.into_iter().rev().collect();
    let mut elim_map = BTreeMap::new();
    for (idx, &m) in elim_cols.iter().enumerate() {
        elim_map.insert(m, idx);
    }
    let mut keep_map = BTreeMap::new();
    for (idx, &d) in keep_degs.iter().enumerate() {
        keep_map.insert(d, elim_cols.len() + idx);
    }

    let ncols = elim_cols.len() + keep_degs.len();
    let nrows = shifts1.len() + shifts2.len();
    let mut rows = Vec::with_capacity(nrows);
    for &(sx, sy) in shifts1 {
        let mut row = vec![0u64; ncols];
        for (&(i, j), &c) in &f1.terms {
            let (mi, mj) = (i + sx, j + sy);
            let col = if mj == 0 {
                keep_map[&mi]
            } else {
                elim_map[&(mi, mj)]
            };
            row[col] = fp_add(row[col], c, f1.p);
        }
        rows.push(row);
    }
    for &(sx, sy) in shifts2 {
        let mut row = vec![0u64; ncols];
        for (&(i, j), &c) in &f2.terms {
            let (mi, mj) = (i + sx, j + sy);
            let col = if mj == 0 {
                keep_map[&mi]
            } else {
                elim_map[&(mi, mj)]
            };
            row[col] = fp_add(row[col], c, f2.p);
        }
        rows.push(row);
    }
    let poly = eliminate_macaulay(&rows, elim_cols.len(), &keep_degs, f1.p, fmuls);
    (nrows, ncols, poly)
}

/// Extract all exact torus roots `(x, y) in (F_p^*)^2` given univariate elimination polynomial `gx`.
fn backsub_2d_torus(
    f1: &Poly2,
    f2: &Poly2,
    gx: &PolyFp,
    rng: &mut SplitMix64,
    fmuls: &mut u64,
) -> Vec<(u64, u64)> {
    let mut roots = Vec::new();
    let xs = gx.roots_fp_torus(rng, fmuls);
    for x in xs {
        let p1 = f1.specialize_x(x, fmuls);
        let p2 = f2.specialize_x(x, fmuls);
        let g = p1.gcd(&p2, fmuls);
        for y in g.roots_fp_torus(rng, fmuls) {
            if f1.eval(x, y) == 0 && f2.eval(x, y) == 0 {
                roots.push((x, y));
            }
        }
    }
    roots.sort();
    roots.dedup();
    roots
}

/// Solve a 2D system via **Sparse Newton-Polytope Pruned Macaulay** (shifts bounded by exact Newton polytope y-extents).
pub fn solve_2d_sparse_toric(
    f1: &Poly2,
    f2: &Poly2,
    rng: &mut SplitMix64,
) -> (Vec<(u64, u64)>, EliminationStats) {
    let b1 = f1.max_deg_y();
    let b2 = f2.max_deg_y();
    let a1 = f1.max_deg_x();
    let a2 = f2.max_deg_x();
    let mv = mixed_volume_2d(&f1.newton_polytope(), &f2.newton_polytope()) as u32;
    let max_x_box = (mv + a1 + a2).max(2);

    for x_cap in a1.max(a2)..=max_x_box {
        let mut s1 = Vec::new();
        for sy in 0..b2 {
            for sx in 0..=(x_cap.saturating_sub(a1)) {
                s1.push((sx, sy));
            }
        }
        let mut s2 = Vec::new();
        for sy in 0..b1 {
            for sx in 0..=(x_cap.saturating_sub(a2)) {
                s2.push((sx, sy));
            }
        }
        let mut trial_fmuls = 0u64;
        let (rows, cols, maybe_g) = run_macaulay_2d_with_shifts(f1, f2, &s1, &s2, &mut trial_fmuls);
        if let Some(gx) = maybe_g
            && gx.degree().unwrap_or(0) <= (mv as usize) + 2
        {
            let elim_fmuls = trial_fmuls;
            let mut cz_fmuls = 0u64;
            let roots = backsub_2d_torus(f1, f2, &gx, rng, &mut cz_fmuls);
            return (
                roots.clone(),
                EliminationStats {
                    matrix_rows: rows,
                    matrix_cols: cols,
                    fmuls: elim_fmuls,
                    elim_poly_deg: gx.degree().unwrap_or(0),
                    roots_found: roots.len(),
                },
            );
        }
    }
    panic!("2D sparse toric Macaulay failed to eliminate y");
}

/// Solve a 2D system via **Dense Bézout Macaulay** (smallest dense simplex `Delta_D`).
pub fn solve_2d_dense_bezout(
    f1: &Poly2,
    f2: &Poly2,
    rng: &mut SplitMix64,
) -> (Vec<(u64, u64)>, EliminationStats) {
    let d1 = f1.total_degree();
    let d2 = f2.total_degree();
    let d_max = d1 + d2 + d1.max(d2) + 4;
    for deg in d1.max(d2)..=d_max {
        let mut s1 = Vec::new();
        if deg >= d1 {
            for sx in 0..=(deg - d1) {
                for sy in 0..=(deg - d1 - sx) {
                    s1.push((sx, sy));
                }
            }
        }
        let mut s2 = Vec::new();
        if deg >= d2 {
            for sx in 0..=(deg - d2) {
                for sy in 0..=(deg - d2 - sx) {
                    s2.push((sx, sy));
                }
            }
        }
        // Dense Bézout column space: ALL monomials in Delta_deg!
        let mut elim_cols = Vec::new();
        let mut keep_degs = Vec::new();
        for total in (0..=deg).rev() {
            for sy in (0..=total).rev() {
                let sx = total - sy;
                if sy == 0 {
                    keep_degs.push(sx);
                } else {
                    elim_cols.push((sx, sy));
                }
            }
        }
        let mut elim_map = BTreeMap::new();
        for (idx, &m) in elim_cols.iter().enumerate() {
            elim_map.insert(m, idx);
        }
        let mut keep_map = BTreeMap::new();
        for (idx, &d) in keep_degs.iter().enumerate() {
            keep_map.insert(d, elim_cols.len() + idx);
        }
        let ncols = elim_cols.len() + keep_degs.len();
        let nrows = s1.len() + s2.len();
        let mut rows = Vec::with_capacity(nrows);
        for &(sx, sy) in &s1 {
            let mut row = vec![0u64; ncols];
            for (&(i, j), &c) in &f1.terms {
                let (mi, mj) = (i + sx, j + sy);
                let col = if mj == 0 {
                    keep_map[&mi]
                } else {
                    elim_map[&(mi, mj)]
                };
                row[col] = fp_add(row[col], c, f1.p);
            }
            rows.push(row);
        }
        for &(sx, sy) in &s2 {
            let mut row = vec![0u64; ncols];
            for (&(i, j), &c) in &f2.terms {
                let (mi, mj) = (i + sx, j + sy);
                let col = if mj == 0 {
                    keep_map[&mi]
                } else {
                    elim_map[&(mi, mj)]
                };
                row[col] = fp_add(row[col], c, f2.p);
            }
            rows.push(row);
        }
        let mut trial_fmuls = 0u64;
        if let Some(gx) = eliminate_macaulay(&rows, elim_cols.len(), &keep_degs, f1.p, &mut trial_fmuls)
        {
            let elim_fmuls = trial_fmuls;
            let mut cz_fmuls = 0u64;
            let roots = backsub_2d_torus(f1, f2, &gx, rng, &mut cz_fmuls);
            return (
                roots.clone(),
                EliminationStats {
                    matrix_rows: nrows,
                    matrix_cols: ncols,
                    fmuls: elim_fmuls,
                    elim_poly_deg: gx.degree().unwrap_or(0),
                    roots_found: roots.len(),
                },
            );
        }
    }
    panic!("2D dense Bezout Macaulay failed to eliminate y");
}

/// Exact 3D back-substitution given univariate elimination polynomial `gx`.
fn backsub_3d_torus(
    f1: &Poly3,
    f2: &Poly3,
    f3: &Poly3,
    gx: &PolyFp,
    rng: &mut SplitMix64,
    fmuls: &mut u64,
) -> Vec<(u64, u64, u64)> {
    let mut roots = Vec::new();
    let xs = gx.roots_fp_torus(rng, fmuls);
    for x in xs {
        let q1 = f1.specialize_x(x, fmuls);
        let q2 = f2.specialize_x(x, fmuls);
        let q3 = f3.specialize_x(x, fmuls);
        // Solve 2D system q1 = q2 = 0 (or q1 = q3 = 0) and filter by all three!
        let (yz_roots, stats) = solve_2d_sparse_toric(&q1, &q2, rng);
        *fmuls += stats.fmuls;
        for (y, z) in yz_roots {
            if f1.eval(x, y, z) == 0 && f2.eval(x, y, z) == 0 && f3.eval(x, y, z) == 0 {
                roots.push((x, y, z));
            }
        }
        // If q1, q2 shared a common curve at x, fall back to q1, q3
        if roots.iter().all(|&(rx, _, _)| rx != x) && !q3.terms.is_empty() {
            let (yz_alt, stats2) = solve_2d_sparse_toric(&q1, &q3, rng);
            *fmuls += stats2.fmuls;
            for (y, z) in yz_alt {
                if f1.eval(x, y, z) == 0 && f2.eval(x, y, z) == 0 && f3.eval(x, y, z) == 0 {
                    roots.push((x, y, z));
                }
            }
        }
    }
    roots.sort();
    roots.dedup();
    roots
}

/// Build and eliminate a 3D Macaulay matrix for arbitrary polynomials `polys` and shift lists.
fn run_macaulay_3d(
    polys: &[Poly3],
    shifts: &[Vec<(u32, u32, u32)>],
    dense_deg: Option<u32>,
    fmuls: &mut u64,
) -> (usize, usize, Option<PolyFp>) {
    let p = polys[0].p;
    let mut elim_set: BTreeSet<(u32, u32, u32)> = BTreeSet::new();
    let mut keep_set: BTreeSet<u32> = BTreeSet::new();

    if let Some(deg) = dense_deg {
        for total in 0..=deg {
            for ix in 0..=total {
                for iy in 0..=(total - ix) {
                    let iz = total - ix - iy;
                    if iy == 0 && iz == 0 {
                        keep_set.insert(ix);
                    } else {
                        elim_set.insert((ix, iy, iz));
                    }
                }
            }
        }
    } else {
        for (poly, sh_list) in polys.iter().zip(shifts.iter()) {
            for &(sx, sy, sz) in sh_list {
                for &(i, j, k) in poly.terms.keys() {
                    let (mi, mj, mk) = (i + sx, j + sy, k + sz);
                    if mj == 0 && mk == 0 {
                        keep_set.insert(mi);
                    } else {
                        elim_set.insert((mi, mj, mk));
                    }
                }
            }
        }
    }

    let elim_cols: Vec<(u32, u32, u32)> = elim_set.into_iter().rev().collect();
    let keep_degs: Vec<u32> = keep_set.into_iter().rev().collect();
    let mut elim_map = BTreeMap::new();
    for (idx, &m) in elim_cols.iter().enumerate() {
        elim_map.insert(m, idx);
    }
    let mut keep_map = BTreeMap::new();
    for (idx, &d) in keep_degs.iter().enumerate() {
        keep_map.insert(d, elim_cols.len() + idx);
    }

    let ncols = elim_cols.len() + keep_degs.len();
    let nrows: usize = shifts.iter().map(Vec::len).sum();
    let mut rows = Vec::with_capacity(nrows);
    for (poly, sh_list) in polys.iter().zip(shifts.iter()) {
        for &(sx, sy, sz) in sh_list {
            let mut row = vec![0u64; ncols];
            for (&(i, j, k), &c) in &poly.terms {
                let (mi, mj, mk) = (i + sx, j + sy, k + sz);
                let col = if mj == 0 && mk == 0 {
                    keep_map[&mi]
                } else {
                    elim_map[&(mi, mj, mk)]
                };
                row[col] = fp_add(row[col], c, p);
            }
            rows.push(row);
        }
    }

    let poly = eliminate_macaulay(&rows, elim_cols.len(), &keep_degs, p, fmuls);
    (nrows, ncols, poly)
}

/// Newton-polytope support pre-reduction: linearly eliminates shared high-degree corner monomials
/// directly on the support of `(f1, f2, f3)` before building the sparse Macaulay matrix.
fn pre_reduce_support_3d(polys: &[Poly3], fmuls: &mut u64) -> Vec<Poly3> {
    let p = polys[0].p;
    let mut monoms: BTreeSet<(u32, u32, u32)> = BTreeSet::new();
    for f in polys {
        for &m in f.terms.keys() {
            monoms.insert(m);
        }
    }
    // Order monomials to eliminate (y, z)-bearing monomials first (highest degree first), keeping pure x last.
    let mut cols: Vec<(u32, u32, u32)> = monoms.into_iter().collect();
    cols.sort_by(|a, b| {
        let a_elim = a.1 > 0 || a.2 > 0;
        let b_elim = b.1 > 0 || b.2 > 0;
        b_elim
            .cmp(&a_elim)
            .then((b.0 + b.1 + b.2).cmp(&(a.0 + a.1 + a.2)))
            .then((b.1, b.2, b.0).cmp(&(a.1, a.2, a.0)))
    });
    let mut mat: Vec<Vec<u64>> = polys
        .iter()
        .map(|f| cols.iter().map(|m| *f.terms.get(m).unwrap_or(&0)).collect())
        .collect();
    let nrows = mat.len();
    let ncols = cols.len();
    let mut r = 0usize;
    for c in 0..ncols {
        if r >= nrows {
            break;
        }
        let Some(piv) = (r..nrows).find(|&i| mat[i][c] != 0) else {
            continue;
        };
        mat.swap(r, piv);
        let inv = fp_inv(mat[r][c], p);
        for val in mat[r].iter_mut().skip(c) {
            if *val != 0 {
                *val = fp_mul_counted(*val, inv, p, fmuls);
            }
        }
        let prow = mat[r].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i == r || row[c] == 0 {
                continue;
            }
            let fac = row[c];
            for col in c..ncols {
                if prow[col] != 0 {
                    let prod = fp_mul_counted(fac, prow[col], p, fmuls);
                    row[col] = fp_sub(row[col], prod, p);
                }
            }
        }
        r += 1;
    }
    mat.into_iter()
        .map(|row| {
            let mut out = Poly3::new(p);
            for (c_idx, &v) in row.iter().enumerate() {
                if v != 0 {
                    let (i, j, k) = cols[c_idx];
                    out.add_term(i, j, k, v);
                }
            }
            out
        })
        .collect()
}

/// Solve a 3D system via **Sparse Newton-Polytope Pruned Macaulay** (exact support reduction + tight Newton box).
pub fn solve_3d_sparse_toric(
    f1: &Poly3,
    f2: &Poly3,
    f3: &Poly3,
    rng: &mut SplitMix64,
) -> (Vec<(u64, u64, u64)>, EliminationStats) {
    let mut pre_fmuls = 0u64;
    let reduced = pre_reduce_support_3d(&[f1.clone(), f2.clone(), f3.clone()], &mut pre_fmuls);
    let mv = mixed_volume_3d(
        &f1.newton_polytope(),
        &f2.newton_polytope(),
        &f3.newton_polytope(),
    ) as usize;

    let max_x: Vec<u32> = reduced
        .iter()
        .map(|f| f.terms.keys().map(|&(i, _, _)| i).max().unwrap_or(0))
        .collect();
    let max_y: Vec<u32> = reduced
        .iter()
        .map(|f| f.terms.keys().map(|&(_, j, _)| j).max().unwrap_or(0))
        .collect();
    let max_z: Vec<u32> = reduced
        .iter()
        .map(|f| f.terms.keys().map(|&(_, _, k)| k).max().unwrap_or(0))
        .collect();

    // Tight Newton-polytope box bounds for (y, z): start at exact max_y / max_z and widen only if needed.
    let y_cap_base = max_y.iter().copied().max().unwrap_or(1).max(1);
    let z_cap_base = max_z.iter().copied().max().unwrap_or(1).max(1);
    let x_start = max_x.iter().copied().max().unwrap_or(1);
    let x_end = (mv as u32) + x_start + 3;

    for yz_pad in 0..=3u32 {
        let y_cap = y_cap_base + yz_pad;
        let z_cap = z_cap_base + yz_pad;
        for x_cap in x_start..=x_end {
            let mut shifts = Vec::with_capacity(3);
            for idx in 0..3 {
                let mut sh = Vec::new();
                if x_cap >= max_x[idx] && y_cap >= max_y[idx] && z_cap >= max_z[idx] {
                    for sx in 0..=(x_cap - max_x[idx]) {
                        for sy in 0..=(y_cap - max_y[idx]) {
                            for sz in 0..=(z_cap - max_z[idx]) {
                                sh.push((sx, sy, sz));
                            }
                        }
                    }
                }
                shifts.push(sh);
            }
            let mut trial_fmuls = pre_fmuls;
            let (rows, cols, maybe_g) = run_macaulay_3d(&reduced, &shifts, None, &mut trial_fmuls);
            if let Some(gx) = maybe_g
                && gx.degree().unwrap_or(0) <= mv + 2
            {
                let elim_fmuls = trial_fmuls;
                let mut cz_fmuls = 0u64;
                let roots = backsub_3d_torus(f1, f2, f3, &gx, rng, &mut cz_fmuls);
                return (
                    roots.clone(),
                    EliminationStats {
                        matrix_rows: rows,
                        matrix_cols: cols,
                        fmuls: elim_fmuls,
                        elim_poly_deg: gx.degree().unwrap_or(0),
                        roots_found: roots.len(),
                    },
                );
            }
        }
    }
    panic!("3D sparse toric Macaulay failed to eliminate (y, z)");
}

/// Solve a 3D system via **Dense Bézout Macaulay** (smallest working dense simplex `Delta_D`).
pub fn solve_3d_dense_bezout(
    f1: &Poly3,
    f2: &Poly3,
    f3: &Poly3,
    rng: &mut SplitMix64,
) -> (Vec<(u64, u64, u64)>, EliminationStats) {
    let polys = [f1.clone(), f2.clone(), f3.clone()];
    let degs: Vec<u32> = polys.iter().map(Poly3::total_degree).collect();
    let d_start = degs.iter().copied().max().unwrap_or(1);
    let d_end = degs.iter().copied().sum::<u32>() + 3;

    for deg in d_start..=d_end {
        let mut shifts = Vec::with_capacity(3);
        for &di in &degs {
            let mut sh = Vec::new();
            if deg >= di {
                let rem = deg - di;
                for sx in 0..=rem {
                    for sy in 0..=(rem - sx) {
                        for sz in 0..=(rem - sx - sy) {
                            sh.push((sx, sy, sz));
                        }
                    }
                }
            }
            shifts.push(sh);
        }
        let mut trial_fmuls = 0u64;
        let (rows, cols, maybe_g) = run_macaulay_3d(&polys, &shifts, Some(deg), &mut trial_fmuls);
        if let Some(gx) = maybe_g {
            let elim_fmuls = trial_fmuls;
            let mut cz_fmuls = 0u64;
            let roots = backsub_3d_torus(f1, f2, f3, &gx, rng, &mut cz_fmuls);
            return (
                roots.clone(),
                EliminationStats {
                    matrix_rows: rows,
                    matrix_cols: cols,
                    fmuls: elim_fmuls,
                    elim_poly_deg: gx.degree().unwrap_or(0),
                    roots_found: roots.len(),
                },
            );
        }
    }
    panic!("3D dense Bezout Macaulay failed to eliminate (y, z)");
}

/// Summary of one Positive Control A family.
#[derive(Clone, Debug)]
pub struct PositiveControlAFamily {
    pub name: String,
    pub dim: u32,
    pub bezout: u128,
    pub mixed_volume: u128,
    pub bkk_compression: f64,
    pub instances: usize,
    pub planted_recovered: usize,
    pub max_roots_seen: usize,
    pub bkk_bound_violations: usize,
    pub toric_rows: usize,
    pub toric_cols: usize,
    pub dense_rows: usize,
    pub dense_cols: usize,
    pub matrix_cell_ratio: f64,
    pub mean_toric_fmuls: f64,
    pub mean_dense_fmuls: f64,
    pub fmul_speedup: f64,
}

fn random_poly2_with_support(
    support: &[(u32, u32)],
    planted: (u64, u64),
    p: u64,
    rng: &mut SplitMix64,
) -> Poly2 {
    let mut poly = Poly2::new(p);
    for &(i, j) in support {
        if (i, j) == (0, 0) {
            continue;
        }
        poly.add_term(i, j, rng.next_nonzero_fp(p));
    }
    let val = poly.eval(planted.0, planted.1);
    let c0 = crate::fp::fp_neg(val, p);
    poly.add_term(0, 0, if c0 == 0 { 1 } else { c0 });
    if c0 == 0 {
        // Re-adjust constant term so planted root is exact zero.
        let adj = poly.eval(planted.0, planted.1);
        poly.add_term(0, 0, crate::fp::fp_neg(adj, p));
    }
    debug_assert_eq!(poly.eval(planted.0, planted.1), 0);
    poly
}

fn random_poly3_with_support(
    support: &[(u32, u32, u32)],
    planted: (u64, u64, u64),
    p: u64,
    rng: &mut SplitMix64,
) -> Poly3 {
    let mut poly = Poly3::new(p);
    for &(i, j, k) in support {
        if (i, j, k) == (0, 0, 0) {
            continue;
        }
        poly.add_term(i, j, k, rng.next_nonzero_fp(p));
    }
    let val = poly.eval(planted.0, planted.1, planted.2);
    poly.add_term(0, 0, 0, crate::fp::fp_neg(val, p));
    debug_assert_eq!(poly.eval(planted.0, planted.1, planted.2), 0);
    poly
}

/// Run all 7 Live Positive Control A sparse toric/multilinear families.
pub fn run_positive_control_a(
    primes: &[u64],
    instances_per_family: usize,
    rng: &mut SplitMix64,
) -> Vec<PositiveControlAFamily> {
    let mut out = Vec::new();

    // 2D families: (1,1), (1,3), (1,4)
    let fam_2d: Vec<(&str, Vec<(u32, u32)>)> = vec![
        ("2d_bilinear_1_1", vec![(0, 0), (1, 0), (0, 1), (1, 1)]),
        (
            "2d_bideg_1_3",
            vec![
                (0, 0),
                (1, 0),
                (0, 1),
                (1, 1),
                (0, 2),
                (1, 2),
                (0, 3),
                (1, 3),
            ],
        ),
        (
            "2d_bideg_1_4",
            vec![
                (0, 0),
                (1, 0),
                (0, 1),
                (1, 1),
                (0, 2),
                (1, 2),
                (0, 3),
                (1, 3),
                (0, 4),
                (1, 4),
            ],
        ),
    ];

    for (name, supp) in fam_2d {
        let mut planted_ok = 0usize;
        let mut max_roots = 0usize;
        let mut viol = 0usize;
        let mut sum_toric_fmuls = 0u64;
        let mut sum_dense_fmuls = 0u64;
        let mut t_rows = 0usize;
        let mut t_cols = 0usize;
        let mut d_rows = 0usize;
        let mut d_cols = 0usize;
        let mut mv_val = 0u128;
        let mut bez_val = 0u128;

        for inst in 0..instances_per_family {
            let p = primes[inst % primes.len()];
            let planted = (rng.next_nonzero_fp(p), rng.next_nonzero_fp(p));
            let f1 = random_poly2_with_support(&supp, planted, p, rng);
            let f2 = random_poly2_with_support(&supp, planted, p, rng);
            mv_val = mixed_volume_2d(&f1.newton_polytope(), &f2.newton_polytope());
            bez_val = u128::from(f1.total_degree()) * u128::from(f2.total_degree());

            let (r_toric, st_toric) = solve_2d_sparse_toric(&f1, &f2, rng);
            let (r_dense, st_dense) = solve_2d_dense_bezout(&f1, &f2, rng);
            assert_eq!(r_toric, r_dense, "toric/dense root mismatch on {name}");
            if r_toric.contains(&planted) {
                planted_ok += 1;
            }
            max_roots = max_roots.max(r_toric.len());
            if (r_toric.len() as u128) > mv_val {
                viol += 1;
            }
            t_rows = st_toric.matrix_rows;
            t_cols = st_toric.matrix_cols;
            d_rows = st_dense.matrix_rows;
            d_cols = st_dense.matrix_cols;
            sum_toric_fmuls += st_toric.fmuls;
            sum_dense_fmuls += st_dense.fmuls;
        }
        let n = instances_per_family as f64;
        let mean_t = (sum_toric_fmuls as f64) / n;
        let mean_d = (sum_dense_fmuls as f64) / n;
        out.push(PositiveControlAFamily {
            name: name.to_string(),
            dim: 2,
            bezout: bez_val,
            mixed_volume: mv_val,
            bkk_compression: (bez_val as f64) / (mv_val as f64),
            instances: instances_per_family,
            planted_recovered: planted_ok,
            max_roots_seen: max_roots,
            bkk_bound_violations: viol,
            toric_rows: t_rows,
            toric_cols: t_cols,
            dense_rows: d_rows,
            dense_cols: d_cols,
            matrix_cell_ratio: ((d_rows * d_cols) as f64) / ((t_rows * t_cols).max(1) as f64),
            mean_toric_fmuls: mean_t,
            mean_dense_fmuls: mean_d,
            fmul_speedup: mean_d / mean_t.max(1.0),
        });
    }

    // 3D families: trilinear (1,1,1), sparse corner (1,1,1), sparse corner (2,1,1), sparse cyclic-like
    type Supp3 = Vec<(u32, u32, u32)>;
    let fam_3d: Vec<(&str, [Supp3; 3])> = vec![
        (
            "3d_trilinear_1_1_1",
            [
                vec![
                    (0, 0, 0),
                    (1, 0, 0),
                    (0, 1, 0),
                    (0, 0, 1),
                    (1, 1, 0),
                    (1, 0, 1),
                    (0, 1, 1),
                    (1, 1, 1),
                ],
                vec![
                    (0, 0, 0),
                    (1, 0, 0),
                    (0, 1, 0),
                    (0, 0, 1),
                    (1, 1, 0),
                    (1, 0, 1),
                    (0, 1, 1),
                    (1, 1, 1),
                ],
                vec![
                    (0, 0, 0),
                    (1, 0, 0),
                    (0, 1, 0),
                    (0, 0, 1),
                    (1, 1, 0),
                    (1, 0, 1),
                    (0, 1, 1),
                    (1, 1, 1),
                ],
            ],
        ),
        (
            "3d_sparse_corner_1_1_1",
            [
                vec![(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)],
                vec![(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)],
                vec![(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)],
            ],
        ),
        (
            "3d_sparse_corner_2_1_1",
            [
                vec![(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 1, 1)],
                vec![(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 1, 1)],
                vec![(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 1, 1)],
            ],
        ),
        (
            "3d_cyclic_like_sparse",
            [
                vec![(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
                vec![(0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 0, 1)],
                vec![(0, 0, 0), (1, 1, 1)],
            ],
        ),
    ];

    for (name, supps) in fam_3d {
        let mut planted_ok = 0usize;
        let mut max_roots = 0usize;
        let mut viol = 0usize;
        let mut sum_toric_fmuls = 0u64;
        let mut sum_dense_fmuls = 0u64;
        let mut t_rows = 0usize;
        let mut t_cols = 0usize;
        let mut d_rows = 0usize;
        let mut d_cols = 0usize;
        let mut mv_val = 0u128;
        let mut bez_val = 0u128;

        for inst in 0..instances_per_family {
            let p = primes[inst % primes.len()];
            let planted = (
                rng.next_nonzero_fp(p),
                rng.next_nonzero_fp(p),
                rng.next_nonzero_fp(p),
            );
            let f1 = random_poly3_with_support(&supps[0], planted, p, rng);
            let f2 = random_poly3_with_support(&supps[1], planted, p, rng);
            let f3 = random_poly3_with_support(&supps[2], planted, p, rng);
            mv_val = mixed_volume_3d(
                &f1.newton_polytope(),
                &f2.newton_polytope(),
                &f3.newton_polytope(),
            );
            bez_val = u128::from(f1.total_degree())
                * u128::from(f2.total_degree())
                * u128::from(f3.total_degree());

            let (r_toric, st_toric) = solve_3d_sparse_toric(&f1, &f2, &f3, rng);
            let (r_dense, st_dense) = solve_3d_dense_bezout(&f1, &f2, &f3, rng);
            assert_eq!(r_toric, r_dense, "toric/dense 3D root mismatch on {name}");
            if r_toric.contains(&planted) {
                planted_ok += 1;
            }
            max_roots = max_roots.max(r_toric.len());
            if (r_toric.len() as u128) > mv_val {
                viol += 1;
            }
            t_rows = st_toric.matrix_rows;
            t_cols = st_toric.matrix_cols;
            d_rows = st_dense.matrix_rows;
            d_cols = st_dense.matrix_cols;
            sum_toric_fmuls += st_toric.fmuls;
            sum_dense_fmuls += st_dense.fmuls;
        }
        let n = instances_per_family as f64;
        let mean_t = (sum_toric_fmuls as f64) / n;
        let mean_d = (sum_dense_fmuls as f64) / n;
        out.push(PositiveControlAFamily {
            name: name.to_string(),
            dim: 3,
            bezout: bez_val,
            mixed_volume: mv_val,
            bkk_compression: (bez_val as f64) / (mv_val as f64),
            instances: instances_per_family,
            planted_recovered: planted_ok,
            max_roots_seen: max_roots,
            bkk_bound_violations: viol,
            toric_rows: t_rows,
            toric_cols: t_cols,
            dense_rows: d_rows,
            dense_cols: d_cols,
            matrix_cell_ratio: ((d_rows * d_cols) as f64) / ((t_rows * t_cols).max(1) as f64),
            mean_toric_fmuls: mean_t,
            mean_dense_fmuls: mean_d,
            fmul_speedup: mean_d / mean_t.max(1.0),
        });
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_positive_control_a_fast() {
        let mut rng = SplitMix64::new(777);
        let res = run_positive_control_a(&[10007], 2, &mut rng);
        assert_eq!(res.len(), 7);
        for fam in &res {
            eprintln!(
                "{:24} dim={} bez={:3} mv={:2} comp={:5.2}x toric={}x{} ({:.0} fmuls) dense={}x{} ({:.0} fmuls) mat={:.2}x fmul={:.2}x",
                fam.name,
                fam.dim,
                fam.bezout,
                fam.mixed_volume,
                fam.bkk_compression,
                fam.toric_rows,
                fam.toric_cols,
                fam.mean_toric_fmuls,
                fam.dense_rows,
                fam.dense_cols,
                fam.mean_dense_fmuls,
                fam.matrix_cell_ratio,
                fam.fmul_speedup
            );
            assert_eq!(fam.planted_recovered, 2, "failed {}", fam.name);
            assert_eq!(fam.bkk_bound_violations, 0, "violated MV on {}", fam.name);
        }
        // Check exact 16x compression on 3d_sparse_corner_2_1_1
        let c211 = res
            .iter()
            .find(|f| f.name == "3d_sparse_corner_2_1_1")
            .unwrap();
        assert_eq!(c211.bezout, 64);
        assert_eq!(c211.mixed_volume, 4);
        assert!(c211.fmul_speedup > 5.0);
    }
}
