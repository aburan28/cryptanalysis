//! Panel 1 — Positive Control: Live Manin-Symbol Space M_2(Gamma_0(N)) &
//! Exact Eichler-Shimura Hecke Eigenvalues (N in {11, 14, 15, 17, 19, 20, 21, 32, 37}).

use crate::bigint::{extended_gcd_i64, gcd_i64, gcd_u64, BigRat};
use std::collections::BTreeMap;

#[derive(Clone, Debug)]
pub struct Panel1CurveSpec {
    pub label: String,
    pub level: u64,
    pub a1: i64,
    pub a2: i64,
    pub a3: i64,
    pub a4: i64,
    pub a6: i64,
}

#[derive(Clone, Debug)]
pub struct HeckeCheckRow {
    pub curve_label: String,
    pub level: u64,
    pub ell: u64,
    pub eigenvalue: i64,
    pub frobenius_trace: i64,
    pub exact_match: bool,
}

#[derive(Clone, Debug)]
pub struct LevelReport {
    pub level: u64,
    pub p1_size: usize,
    pub expected_psi: usize,
    pub dim_m2_plus: usize,
    pub dim_s2_plus: usize,
    pub expected_genus: usize,
    pub num_cusps_plus: usize,
    pub hecke_invariance_ok: bool,
    pub curves: Vec<String>,
    pub checks_passed: usize,
    pub checks_total: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub levels: Vec<LevelReport>,
    pub hecke_rows: Vec<HeckeCheckRow>,
    pub levels_genus_matched: usize,
    pub levels_total: usize,
    pub p1_psi_matched: usize,
    pub hecke_checks_passed: usize,
    pub hecke_checks_total: usize,
    pub eichler_shimura_match_rate: f64,
}

/// Dedekind psi(N) = N * prod_{q | N} (1 + 1/q) = |P^1(Z/NZ)|.
pub fn dedekind_psi(mut n: u64) -> u64 {
    assert!(n >= 1);
    let mut res = n;
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            res = (res / d) * (d + 1);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        res = (res / n) * (n + 1);
    }
    res
}

/// Canonical representative of (c : d) in P^1(Z/NZ).
pub fn normalize_p1(c: i64, d: i64, n: u64) -> (u64, u64) {
    let n_i = n as i64;
    let cm = c.rem_euclid(n_i) as u64;
    let dm = d.rem_euclid(n_i) as u64;
    let g = gcd_u64(cm, n);
    if g == n {
        // c == 0 mod N -> (0 : 1)
        debug_assert_eq!(gcd_u64(dm, n), 1);
        return (0, 1);
    }
    let mut best_d = u64::MAX;
    for u in 1..n {
        if gcd_u64(u, n) == 1 && (u * cm) % n == g {
            let cand_d = (u * dm) % n;
            if cand_d < best_d {
                best_d = cand_d;
            }
        }
    }
    debug_assert_ne!(best_d, u64::MAX);
    (g, best_d)
}

/// Enumerate all elements of P^1(Z/NZ) in deterministic sorted order.
pub fn enumerate_p1(n: u64) -> Vec<(u64, u64)> {
    let mut set = BTreeMap::<(u64, u64), ()>::new();
    for c in 0..n {
        for d in 0..n {
            if gcd_u64(gcd_u64(c, d), n) == 1 {
                let rep = normalize_p1(c as i64, d as i64, n);
                set.insert(rep, ());
            }
        }
    }
    set.into_keys().collect()
}

/// Right action of 2x2 matrix [[a, b], [r, s]] on (c : d) in P^1(Z/NZ).
fn act_p1(pt: (u64, u64), mat: [i64; 4], n: u64) -> (u64, u64) {
    let c = pt.0 as i64;
    let d = pt.1 as i64;
    let nc = c * mat[0] + d * mat[2];
    let nd = c * mat[1] + d * mat[3];
    normalize_p1(nc, nd, n)
}

/// Lift (c : d) in P^1(Z/NZ) to an integer matrix [[a, b], [c', d']] in SL_2(Z)
/// with (c', d') == (c, d) mod N.
fn lift_to_sl2z(c_mod: u64, d_mod: u64, n: u64) -> [i64; 4] {
    let c0 = c_mod as i64;
    let d0 = d_mod as i64;
    let n_i = n as i64;
    // Find k >= 0 so gcd(c0, d0 + k*N) == 1 (or if c0 == 0, use c = N, d = 1).
    let (c, d) = if c0 == 0 {
        (n_i, 1i64)
    } else {
        let mut chosen_d = d0;
        let mut k = 0i64;
        while gcd_i64(c0, chosen_d) != 1 {
            k += 1;
            chosen_d = d0 + k * n_i;
        }
        (c0, chosen_d)
    };
    let (g, x, y) = extended_gcd_i64(d, c);
    assert_eq!(g, 1);
    // d*x + c*y = 1 -> a = x, b = -y gives a*d - b*c = d*x + c*y = 1.
    let a = x;
    let b = -y;
    debug_assert_eq!(a * d - b * c, 1);
    [a, b, c, d]
}

/// Canonical Gamma_0(N) I-invariant cusp class of reduced fraction p/q.
/// Two cusps p1/q1, p2/q2 are Gamma_0(N)-equivalent iff d = gcd(q1, N) = gcd(q2, N)
/// and p1*(q1/d) == p2*(q2/d) mod gcd(d, N/d).
/// Under I: p/q -> (-p)/q, the invariant negates mod g = gcd(d, N/d).
fn cusp_plus_class(p: i64, q: i64, n: u64) -> (u64, u64) {
    let n_i = n as i64;
    let (pr, qr) = if q == 0 {
        (1i64, 0i64)
    } else {
        let g = gcd_i64(p, q);
        let mut pr = p / g;
        let mut qr = q / g;
        if qr < 0 {
            pr = -pr;
            qr = -qr;
        }
        (pr, qr)
    };
    let d = gcd_u64(qr.rem_euclid(n_i) as u64, n);
    let g = gcd_u64(d, n / d);
    if g <= 1 {
        return (d, 0);
    }
    let s = (qr / (d as i64)).rem_euclid(g as i64) as u64;
    let pm = pr.rem_euclid(g as i64) as u64;
    let inv = (pm * s) % g;
    let neg_inv = (g - inv) % g;
    (d, inv.min(neg_inv))
}

/// Heilbronn-Merel matrices of determinant ell:
/// ad - bc = ell, a > b >= 0, d > c >= 0.
pub fn heilbronn_merel_matrices(ell: u64) -> Vec<[i64; 4]> {
    let mut mats = Vec::new();
    let ell_i = ell as i64;
    // Enumerate all a >= 1, d >= 1 with a*d >= ell and 0 <= b < a, 0 <= c < d.
    // Note: if b >= 1 and c >= 1, a >= b+1, d >= c+1 => ad - bc >= b + c + 1,
    // so b + c <= ell - 1, hence b <= ell - 1 and c <= ell - 1, and a*d = ell + b*c <= ell + (ell-1)^2.
    // Better: iterate over b in 0..ell, c in 0..ell, then target = ell + b*c, enumerate divisors a | target with a > b and d = target/a > c!
    for b in 0..ell_i {
        for c in 0..ell_i {
            let target = ell_i + b * c;
            // Find all positive divisors a of target with a > b and target/a > c.
            let mut a = 1i64;
            while a * a <= target {
                if target % a == 0 {
                    let d = target / a;
                    if a > b && d > c {
                        mats.push([a, b, c, d]);
                    }
                    if a != d && d > b && a > c {
                        mats.push([d, b, c, a]);
                    }
                }
                a += 1;
            }
        }
    }
    mats.sort_unstable();
    mats
}

/// Exact rational row-reduced echelon form (RREF) of a matrix, returning (rref_rows, pivot_cols).
fn rref_rat(mut mat: Vec<Vec<BigRat>>) -> (Vec<Vec<BigRat>>, Vec<usize>) {
    if mat.is_empty() {
        return (mat, Vec::new());
    }
    let m = mat.len();
    let n = mat[0].len();
    let mut pivots = Vec::new();
    let mut row = 0usize;
    for col in 0..n {
        if row >= m {
            break;
        }
        let mut piv = None;
        for (r, rvec) in mat.iter().enumerate().skip(row) {
            if !rvec[col].is_zero() {
                piv = Some(r);
                break;
            }
        }
        let Some(p) = piv else { continue };
        mat.swap(row, p);
        let inv = mat[row][col].inv();
        for cell in mat[row].iter_mut().take(n).skip(col) {
            *cell = cell.mul(&inv);
        }
        let piv_row = mat[row].clone();
        for (r, rvec) in mat.iter_mut().enumerate().take(m) {
            if r != row && !rvec[col].is_zero() {
                let factor = rvec[col].clone();
                for (cell, piv_cell) in rvec.iter_mut().zip(piv_row.iter()).take(n).skip(col) {
                    let sub = factor.mul(piv_cell);
                    *cell = cell.sub(&sub);
                }
            }
        }
        pivots.push(col);
        row += 1;
    }
    mat.truncate(pivots.len());
    (mat, pivots)
}

/// Compute a basis for the right kernel { v : A v = 0 } given RREF (rows, pivots).
fn kernel_basis_from_rref(rref: &[Vec<BigRat>], pivots: &[usize], ncols: usize) -> Vec<Vec<BigRat>> {
    let mut is_pivot = vec![false; ncols];
    for &p in pivots {
        is_pivot[p] = true;
    }
    let mut basis = Vec::new();
    for free_col in 0..ncols {
        if is_pivot[free_col] {
            continue;
        }
        let mut v = vec![BigRat::zero(); ncols];
        v[free_col] = BigRat::one();
        for (row_idx, &pcol) in pivots.iter().enumerate() {
            v[pcol] = rref[row_idx][free_col].neg();
        }
        basis.push(v);
    }
    basis
}

/// Solve A * x = b for exact rational x, assuming unique solution (A has full column rank).
fn solve_full_col_rank(a_cols: &[Vec<BigRat>], b: &[BigRat]) -> Option<Vec<BigRat>> {
    let nrows = b.len();
    let ncols = a_cols.len();
    let mut aug = vec![vec![BigRat::zero(); ncols + 1]; nrows];
    for r in 0..nrows {
        for c in 0..ncols {
            aug[r][c] = a_cols[c][r].clone();
        }
        aug[r][ncols] = b[r].clone();
    }
    let (rref, pivots) = rref_rat(aug);
    if pivots.len() != ncols || pivots.contains(&ncols) {
        return None;
    }
    // Verify consistency on zero rows (already checked by pivots not containing ncols).
    // Double-check exact reconstruction A*x == b.
    let mut x = vec![BigRat::zero(); ncols];
    for (r, &p) in pivots.iter().enumerate() {
        x[p] = rref[r][ncols].clone();
    }
    for r in 0..nrows {
        let mut sum = BigRat::zero();
        for c in 0..ncols {
            sum = sum.add(&a_cols[c][r].mul(&x[c]));
        }
        if sum != b[r] {
            return None;
        }
    }
    Some(x)
}

/// Exact Frobenius trace a_ell(E) = ell + 1 - #E(F_ell) by exhaustive point count over F_ell.
pub fn frobenius_trace_general_weierstrass(curve: &Panel1CurveSpec, ell: u64) -> i64 {
    let l = ell as i64;
    let a1 = curve.a1.rem_euclid(l);
    let a2 = curve.a2.rem_euclid(l);
    let a3 = curve.a3.rem_euclid(l);
    let a4 = curve.a4.rem_euclid(l);
    let a6 = curve.a6.rem_euclid(l);
    let mut count = 1i64; // point at infinity
    for x in 0..l {
        let rhs = (((x * x) % l * x) % l + a2 * ((x * x) % l) + a4 * x + a6).rem_euclid(l);
        for y in 0..l {
            let lhs = (y * y + a1 * x * y + a3 * y).rem_euclid(l);
            if lhs == rhs {
                count += 1;
            }
        }
    }
    l + 1 - count
}

/// Manin-symbol space M_2^+(Gamma_0(N)) and cuspidal subspace S_2^+(Gamma_0(N)).
pub struct ManinSpacePlus {
    pub level: u64,
    pub p1: Vec<(u64, u64)>,
    pub p1_index: BTreeMap<(u64, u64), usize>,
    /// Projection of each P^1 generator i into coordinates of M_2^+ (length dim_m2_plus).
    pub proj_m2: Vec<Vec<BigRat>>,
    pub dim_m2_plus: usize,
    pub num_cusps_plus: usize,
    /// Basis vectors of S_2^+(Gamma_0(N)) inside M_2^+(Gamma_0(N)), each of length dim_m2_plus.
    pub s2_basis: Vec<Vec<BigRat>>,
    /// Representative P^1 linear combination lifting each S_2^+ basis vector back to Q[P^1].
    pub s2_lifts: Vec<Vec<BigRat>>,
}

impl ManinSpacePlus {
    pub fn build(level: u64) -> Self {
        let p1 = enumerate_p1(level);
        let n_gen = p1.len();
        let mut p1_index = BTreeMap::new();
        for (i, &pt) in p1.iter().enumerate() {
            p1_index.insert(pt, i);
        }

        // Relations in Q[P^1]:
        // 1. 2-term: x + x*S = 0, S = [[0, -1], [1, 0]]
        // 2. 3-term: x + x*U + x*U^2 = 0, U = [[0, -1], [1, -1]], U^2 = [[-1, 1], [-1, 0]]
        // 3. +1 involution: x - x*I = 0, I = [[-1, 0], [0, 1]]
        let mat_s = [0, -1, 1, 0];
        let mat_u = [0, -1, 1, -1];
        let mat_u2 = [-1, 1, -1, 0];
        let mat_i = [-1, 0, 0, 1];

        let mut rel_rows: Vec<Vec<BigRat>> = Vec::with_capacity(3 * n_gen);
        for (idx, &pt) in p1.iter().enumerate() {
            // 2-term
            let s_idx = p1_index[&act_p1(pt, mat_s, level)];
            let mut r2 = vec![BigRat::zero(); n_gen];
            r2[idx] = r2[idx].add(&BigRat::one());
            r2[s_idx] = r2[s_idx].add(&BigRat::one());
            rel_rows.push(r2);

            // 3-term
            let u_idx = p1_index[&act_p1(pt, mat_u, level)];
            let u2_idx = p1_index[&act_p1(pt, mat_u2, level)];
            let mut r3 = vec![BigRat::zero(); n_gen];
            r3[idx] = r3[idx].add(&BigRat::one());
            r3[u_idx] = r3[u_idx].add(&BigRat::one());
            r3[u2_idx] = r3[u2_idx].add(&BigRat::one());
            rel_rows.push(r3);

            // I-involution: x - x*I = 0
            let i_idx = p1_index[&act_p1(pt, mat_i, level)];
            if i_idx != idx {
                let mut ri = vec![BigRat::zero(); n_gen];
                ri[idx] = BigRat::one();
                ri[i_idx] = BigRat::from_i64(-1);
                rel_rows.push(ri);
            }
        }

        // Row-reduce relations: non-pivot columns form a basis of the quotient M_2^+(Gamma_0(N))!
        let (rref, pivots) = rref_rat(rel_rows);
        let mut is_pivot = vec![false; n_gen];
        for &p in &pivots {
            is_pivot[p] = true;
        }
        let free_cols: Vec<usize> = (0..n_gen).filter(|&c| !is_pivot[c]).collect();
        let dim_m2_plus = free_cols.len();
        let mut free_pos = vec![None; n_gen];
        for (k, &fc) in free_cols.iter().enumerate() {
            free_pos[fc] = Some(k);
        }

        // Express each generator e_i in the quotient basis {e_{free_col}}:
        // For pivot column p at row r: e_p + sum_{fc} rref[r][fc] * e_{fc} = 0
        // => e_p = - sum_{fc} rref[r][fc] * e_{fc}.
        let mut proj_m2 = vec![vec![BigRat::zero(); dim_m2_plus]; n_gen];
        for (k, &fc) in free_cols.iter().enumerate() {
            proj_m2[fc][k] = BigRat::one();
        }
        for (r, &pcol) in pivots.iter().enumerate() {
            for (k, &fc) in free_cols.iter().enumerate() {
                if !rref[r][fc].is_zero() {
                    proj_m2[pcol][k] = rref[r][fc].neg();
                }
            }
        }

        // Build boundary map delta^+: M_2^+ -> B_2^+ on the free basis generators.
        let mut cusp_map: BTreeMap<(u64, u64), usize> = BTreeMap::new();
        let mut boundary_entries: Vec<(usize, usize)> = Vec::with_capacity(dim_m2_plus);
        for &fc in &free_cols {
            let (c_mod, d_mod) = p1[fc];
            let [a, b, c, d] = lift_to_sl2z(c_mod, d_mod, level);
            let c_inf = cusp_plus_class(a, c, level);
            let c_zero = cusp_plus_class(b, d, level);
            let next_id = cusp_map.len();
            let id_inf = *cusp_map.entry(c_inf).or_insert(next_id);
            let next_id2 = cusp_map.len();
            let id_zero = *cusp_map.entry(c_zero).or_insert(next_id2);
            boundary_entries.push((id_inf, id_zero));
        }
        let num_cusps_plus = cusp_map.len();

        let mut bmat = vec![vec![BigRat::zero(); dim_m2_plus]; num_cusps_plus];
        for (col, &(id_inf, id_zero)) in boundary_entries.iter().enumerate() {
            bmat[id_inf][col] = bmat[id_inf][col].add(&BigRat::one());
            bmat[id_zero][col] = bmat[id_zero][col].sub(&BigRat::one());
        }
        let (brref, bpivots) = rref_rat(bmat);
        let s2_basis = kernel_basis_from_rref(&brref, &bpivots, dim_m2_plus);

        // Lift each S_2^+ basis vector directly back to Q[P^1] using free_cols.
        let mut s2_lifts = Vec::with_capacity(s2_basis.len());
        for v in &s2_basis {
            let mut lift = vec![BigRat::zero(); n_gen];
            for (k, &fc) in free_cols.iter().enumerate() {
                lift[fc] = v[k].clone();
            }
            s2_lifts.push(lift);
        }

        Self {
            level,
            p1,
            p1_index,
            proj_m2,
            dim_m2_plus,
            num_cusps_plus,
            s2_basis,
            s2_lifts,
        }
    }

    /// Compute the exact rational matrix of Hecke operator T_ell restricted to S_2^+(Gamma_0(N)),
    /// returning None if T_ell fails to preserve S_2^+(Gamma_0(N)).
    pub fn hecke_matrix_on_s2(&self, ell: u64) -> Option<Vec<Vec<BigRat>>> {
        assert_eq!(gcd_u64(ell, self.level), 1);
        let g = self.s2_basis.len();
        if g == 0 {
            return Some(Vec::new());
        }
        let mats = heilbronn_merel_matrices(ell);
        // Apply T_ell to each S_2^+ basis lift, project back to M_2^+, and express in s2_basis.
        let mut t_mat = vec![vec![BigRat::zero(); g]; g];
        for (j, lift) in self.s2_lifts.iter().enumerate() {
            let mut img_m2 = vec![BigRat::zero(); self.dim_m2_plus];
            for (gen_idx, coeff) in lift.iter().enumerate() {
                if coeff.is_zero() {
                    continue;
                }
                let pt = self.p1[gen_idx];
                for &m in &mats {
                    let target_pt = act_p1(pt, m, self.level);
                    let target_idx = self.p1_index[&target_pt];
                    for (acc, proj_val) in img_m2
                        .iter_mut()
                        .zip(self.proj_m2[target_idx].iter())
                        .take(self.dim_m2_plus)
                    {
                        if !proj_val.is_zero() {
                            let add = coeff.mul(proj_val);
                            *acc = acc.add(&add);
                        }
                    }
                }
            }
            let coords = solve_full_col_rank(&self.s2_basis, &img_m2)?;
            for i in 0..g {
                t_mat[i][j] = coords[i].clone();
            }
        }
        Some(t_mat)
    }
}

/// For a 2x2 rational matrix M with known distinct integer eigenvalues (e1, e2),
/// return exact rational eigenvectors (v1, v2).
fn eigenvectors_2x2(m: &[Vec<BigRat>], e1: i64, e2: i64) -> (Vec<BigRat>, Vec<BigRat>) {
    let find_ev = |ev: i64| -> Vec<BigRat> {
        let ev_r = BigRat::from_i64(ev);
        let a = m[0][0].sub(&ev_r);
        let b = m[0][1].clone();
        let c = m[1][0].clone();
        let d = m[1][1].sub(&ev_r);
        if !b.is_zero() || !a.is_zero() {
            vec![b.neg(), a]
        } else {
            vec![d.neg(), c]
        }
    };
    (find_ev(e1), find_ev(e2))
}

fn mat2_eigenvalue_of_vec(m: &[Vec<BigRat>], v: &[BigRat]) -> Option<i64> {
    let w0 = m[0][0].mul(&v[0]).add(&m[0][1].mul(&v[1]));
    let w1 = m[1][0].mul(&v[0]).add(&m[1][1].mul(&v[1]));
    let lam = if !v[0].is_zero() {
        w0.div(&v[0])
    } else {
        w1.div(&v[1])
    };
    // Verify both coordinates match lam * v.
    if w0 != lam.mul(&v[0]) || w1 != lam.mul(&v[1]) {
        return None;
    }
    lam.to_i64()
}

pub fn run_panel1(
    levels: &[u64],
    expected_genera: &[usize],
    hecke_primes: &[u64],
    curves: &[Panel1CurveSpec],
) -> Panel1Report {
    let mut level_reports = Vec::new();
    let mut hecke_rows = Vec::new();
    let mut levels_genus_matched = 0usize;
    let mut p1_psi_matched = 0usize;
    let mut hecke_checks_passed = 0usize;
    let mut hecke_checks_total = 0usize;

    for (&level, &exp_g) in levels.iter().zip(expected_genera.iter()) {
        let space = ManinSpacePlus::build(level);
        let exp_psi = dedekind_psi(level) as usize;
        if space.p1.len() == exp_psi {
            p1_psi_matched += 1;
        }
        if space.s2_basis.len() == exp_g {
            levels_genus_matched += 1;
        }
        let level_curves: Vec<&Panel1CurveSpec> =
            curves.iter().filter(|c| c.level == level).collect();

        let mut hecke_invariance_ok = true;
        let mut level_checks_passed = 0usize;
        let mut level_checks_total = 0usize;

        if exp_g == 1 && level_curves.len() == 1 {
            let curve = level_curves[0];
            for &ell in hecke_primes {
                if level % ell == 0 {
                    continue;
                }
                let t_opt = space.hecke_matrix_on_s2(ell);
                let Some(t_mat) = t_opt else {
                    hecke_invariance_ok = false;
                    continue;
                };
                let eig = t_mat[0][0].to_i64().expect("integer eigenvalue on g=1");
                let a_ell = frobenius_trace_general_weierstrass(curve, ell);
                let ok = eig == a_ell;
                level_checks_total += 1;
                hecke_checks_total += 1;
                if ok {
                    level_checks_passed += 1;
                    hecke_checks_passed += 1;
                }
                hecke_rows.push(HeckeCheckRow {
                    curve_label: curve.label.clone(),
                    level,
                    ell,
                    eigenvalue: eig,
                    frobenius_trace: a_ell,
                    exact_match: ok,
                });
            }
        } else if exp_g == 2 && level_curves.len() == 2 {
            // Diagonalize T_2 simultaneously to separate 37a1 (a_2 = -2) and 37b1 (a_2 = 0).
            let t2 = space
                .hecke_matrix_on_s2(2)
                .expect("T_2 preserves S_2^+(Gamma_0(37))");
            let tr2 = t2[0][0].add(&t2[1][1]).to_i64().unwrap();
            let det2 = t2[0][0]
                .mul(&t2[1][1])
                .sub(&t2[0][1].mul(&t2[1][0]))
                .to_i64()
                .unwrap();
            // Characteristic polynomial x^2 - tr2 * x + det2 = 0.
            let disc = tr2 * tr2 - 4 * det2;
            let sqrt_d = (disc as f64).sqrt().round() as i64;
            assert_eq!(sqrt_d * sqrt_d, disc);
            let e_small = (tr2 - sqrt_d) / 2;
            let e_large = (tr2 + sqrt_d) / 2;
            let (v_small, v_large) = eigenvectors_2x2(&t2, e_small, e_large);

            // Match eigenvector to curve by a_2.
            let a2_c0 = frobenius_trace_general_weierstrass(level_curves[0], 2);
            let eigvecs = if a2_c0 == e_small {
                [(&v_small, level_curves[0]), (&v_large, level_curves[1])]
            } else {
                [(&v_large, level_curves[0]), (&v_small, level_curves[1])]
            };

            for &ell in hecke_primes {
                if level % ell == 0 {
                    continue;
                }
                let t_opt = space.hecke_matrix_on_s2(ell);
                let Some(t_mat) = t_opt else {
                    hecke_invariance_ok = false;
                    continue;
                };
                for &(vec_e, curve) in &eigvecs {
                    let eig_opt = mat2_eigenvalue_of_vec(&t_mat, vec_e);
                    let eig = eig_opt.expect("simultaneous rational eigenbasis on g=2");
                    let a_ell = frobenius_trace_general_weierstrass(curve, ell);
                    let ok = eig == a_ell;
                    level_checks_total += 1;
                    hecke_checks_total += 1;
                    if ok {
                        level_checks_passed += 1;
                        hecke_checks_passed += 1;
                    }
                    hecke_rows.push(HeckeCheckRow {
                        curve_label: curve.label.clone(),
                        level,
                        ell,
                        eigenvalue: eig,
                        frobenius_trace: a_ell,
                        exact_match: ok,
                    });
                }
            }
        }

        level_reports.push(LevelReport {
            level,
            p1_size: space.p1.len(),
            expected_psi: exp_psi,
            dim_m2_plus: space.dim_m2_plus,
            dim_s2_plus: space.s2_basis.len(),
            expected_genus: exp_g,
            num_cusps_plus: space.num_cusps_plus,
            hecke_invariance_ok,
            curves: level_curves.iter().map(|c| c.label.clone()).collect(),
            checks_passed: level_checks_passed,
            checks_total: level_checks_total,
        });
    }

    let match_rate = if hecke_checks_total == 0 {
        0.0
    } else {
        hecke_checks_passed as f64 / hecke_checks_total as f64
    };

    Panel1Report {
        levels: level_reports,
        hecke_rows,
        levels_genus_matched,
        levels_total: levels.len(),
        p1_psi_matched,
        hecke_checks_passed,
        hecke_checks_total,
        eichler_shimura_match_rate: match_rate,
    }
}
