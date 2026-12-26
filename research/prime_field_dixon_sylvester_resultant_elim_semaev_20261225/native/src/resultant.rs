#![forbid(unsafe_code)]

use crate::arith::{add_mod, det_mod, mul_mod_c, sub_mod, OpCounter};
use crate::poly::{BiPoly, Poly};

/// Build the exact `(m + n) x (m + n)` Sylvester matrix of two univariate polynomials
/// `a(y)` (formal degree `m`) and `b(y)` (formal degree `n`) over F_p and return its determinant.
pub fn sylvester_det_fixed_deg(
    a: &Poly,
    m: usize,
    b: &Poly,
    n: usize,
    p: u64,
    ops: &mut OpCounter,
) -> u64 {
    let dim = m + n;
    if dim == 0 {
        return 1;
    }
    let mut mat = vec![vec![0u64; dim]; dim];
    // First n rows: shifts of a(y) in descending order (a_m, a_{m-1}, ..., a_0).
    for row in 0..n {
        for j in 0..=m {
            mat[row][row + j] = a.coeff(m - j);
        }
    }
    // Next m rows: shifts of b(y) in descending order (b_n, b_{n-1}, ..., b_0).
    for row in 0..m {
        for j in 0..=n {
            mat[n + row][row + j] = b.coeff(n - j);
        }
    }
    det_mod(&mat, p, ops)
}

/// Build the exact `max(m, n) x max(m, n)` Cayley-Bezout matrix of `a(y)` (formal degree `m`)
/// and `b(y)` (formal degree `n`) over F_p and return its determinant.
///
/// Satisfies `B[i][j] = sum_{k=0}^{min(i,j)} (a_{i+j+1-k} b_k - a_k b_{i+j+1-k})`.
/// When `m == n`, `det(Bez(a, b)) = (-1)^{m(m-1)/2} * det(Syl(a, b))`.
/// When `m <= n` and `b` is monic (`b_n = 1`), `det(Bez(a, b)) = +- det(Syl(a, b))`.
pub fn bezout_det_fixed_deg(
    a: &Poly,
    m: usize,
    b: &Poly,
    n: usize,
    p: u64,
    ops: &mut OpCounter,
) -> u64 {
    let dim = m.max(n);
    if dim == 0 {
        return 1;
    }
    let mut mat = vec![vec![0u64; dim]; dim];
    // Antidiagonal prefix-sum construction in exact O(dim^2) field ops.
    for s in 0..=(2 * dim - 2) {
        let mut acc = 0u64;
        let k_max = s / 2;
        #[allow(clippy::needless_range_loop)]
        for k in 0..=k_max {
            let r = s + 1 - k;
            if r <= dim {
                let t1 = mul_mod_c(a.coeff(r), b.coeff(k), p, ops);
                let t2 = mul_mod_c(a.coeff(k), b.coeff(r), p, ops);
                acc = add_mod(acc, sub_mod(t1, t2, p), p);
            }
            let j = s - k;
            if k < dim && j < dim {
                mat[k][j] = acc;
                mat[j][k] = acc;
            }
        }
    }
    det_mod(&mat, p, ops)
}

/// Exact Sylvester resultant `Res_y(f, g) in F_p[x]` computed via evaluation-interpolation.
/// Returns `(resultant_poly, sylvester_dim)`.
pub fn sylvester_resultant_y(f: &BiPoly, g: &BiPoly, ops: &mut OpCounter) -> (Poly, usize) {
    assert_eq!(f.p, g.p);
    let p = f.p;
    let m = f.deg_y();
    let n = g.deg_y();
    let deg_bound = n * f.deg_x() + m * g.deg_x();
    assert!(
        (deg_bound as u64) < p,
        "prime p={} too small for interpolation degree bound {}",
        p,
        deg_bound
    );
    let num_pts = deg_bound + 1;
    let mut xs = Vec::with_capacity(num_pts);
    let mut ys = Vec::with_capacity(num_pts);
    for idx in 0..num_pts {
        let x_val = idx as u64;
        let fx = f.eval_x(x_val, ops);
        let gx = g.eval_x(x_val, ops);
        let val = sylvester_det_fixed_deg(&fx, m, &gx, n, p, ops);
        xs.push(x_val);
        ys.push(val);
    }
    (Poly::interpolate(&xs, &ys, p, ops), m + n)
}

/// Exact Bezout resultant `det(Bez_y(f, g)) in F_p[x]` computed via evaluation-interpolation.
/// Returns `(resultant_poly, bezout_dim)`.
pub fn bezout_resultant_y(f: &BiPoly, g: &BiPoly, ops: &mut OpCounter) -> (Poly, usize) {
    assert_eq!(f.p, g.p);
    let p = f.p;
    let m = f.deg_y();
    let n = g.deg_y();
    let deg_bound = n * f.deg_x() + m * g.deg_x();
    assert!(
        (deg_bound as u64) < p,
        "prime p={} too small for interpolation degree bound {}",
        p,
        deg_bound
    );
    let num_pts = deg_bound + 1;
    let mut xs = Vec::with_capacity(num_pts);
    let mut ys = Vec::with_capacity(num_pts);
    for idx in 0..num_pts {
        let x_val = idx as u64;
        let fx = f.eval_x(x_val, ops);
        let gx = g.eval_x(x_val, ops);
        let val = bezout_det_fixed_deg(&fx, m, &gx, n, p, ops);
        xs.push(x_val);
        ys.push(val);
    }
    (Poly::interpolate(&xs, &ys, p, ops), m.max(n))
}

/// A bivariate polynomial in `(x, y)` whose coefficients are univariate polynomials in parameter `z`.
/// `coeffs[ix][iy]` is a `Poly` in `z` multiplying `x^ix * y^iy`.
#[derive(Clone, Debug)]
pub struct ParamBiPoly {
    pub dx: usize,
    pub dy: usize,
    pub coeffs: Vec<Vec<Poly>>,
    pub p: u64,
}

impl ParamBiPoly {
    pub fn eval_z(&self, z_val: u64, ops: &mut OpCounter) -> Vec<Vec<u64>> {
        let mut grid = vec![vec![0u64; self.dy + 1]; self.dx + 1];
        for (ix, (g_row, c_row)) in grid.iter_mut().zip(self.coeffs.iter()).enumerate().take(self.dx + 1) {
            let _ = ix;
            for (slot, poly) in g_row.iter_mut().zip(c_row.iter()).take(self.dy + 1) {
                *slot = poly.eval_c(z_val, ops);
            }
        }
        grid
    }

    pub fn eval_z_bipoly(&self, z_val: u64, ops: &mut OpCounter) -> BiPoly {
        let grid = self.eval_z(z_val, ops);
        // BiPoly::from_grid expects grid[iy][ix]
        let mut by_y = vec![vec![0u64; self.dx + 1]; self.dy + 1];
        for (ix, row) in grid.iter().enumerate() {
            for (iy, &val) in row.iter().enumerate() {
                by_y[iy][ix] = val;
            }
        }
        BiPoly::from_grid(&by_y, self.p)
    }

    pub fn max_deg_z(&self) -> usize {
        let mut m = 0usize;
        for row in &self.coeffs {
            for poly in row {
                m = m.max(poly.deg_or_zero());
            }
        }
        m
    }
}

/// Compute the exact `(2 * dx * dy) x (2 * dx * dy)` 2-variable Dixon matrix over F_p for
/// concrete grids `f[ix][iy], g[ix][iy], h[ix][iy]` (`0 <= ix <= dx`, `0 <= iy <= dy`),
/// via exact synthetic division of `det M_3x3(x, y; alpha, beta)` by `(x - alpha)(y - beta)`.
pub fn dixon_matrix_2var(
    f: &[Vec<u64>],
    g: &[Vec<u64>],
    h: &[Vec<u64>],
    dx: usize,
    dy: usize,
    p: u64,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    let sx = dx + 1;
    let sy = 2 * dy + 1;
    let sa = 2 * dx + 1;
    let sb = dy + 1;
    let mut tensor = vec![0u64; sx * sy * sa * sb];
    let idx4 = |ix: usize, iy: usize, ia: usize, ib: usize| -> usize {
        (((ix * sy) + iy) * sa + ia) * sb + ib
    };

    // 6 permutations of the 3x3 Dixon determinant:
    // Row 1: (f(x,y), g(x,y), h(x,y))
    // Row 2: (f(a,y), g(a,y), h(a,y))
    // Row 3: (f(a,b), g(a,b), h(a,b))
    let polys = [f, g, h];
    let perms: [(usize, usize, usize, bool); 6] = [
        (0, 1, 2, true),
        (1, 2, 0, true),
        (2, 0, 1, true),
        (0, 2, 1, false),
        (1, 0, 2, false),
        (2, 1, 0, false),
    ];

    for &(p0, p1, p2, pos) in &perms {
        let a_p = polys[p0];
        let b_p = polys[p1];
        let c_p = polys[p2];
        for (ix, a_row) in a_p.iter().enumerate().take(dx + 1) {
            for (iy1, &av) in a_row.iter().enumerate().take(dy + 1) {
                if av == 0 {
                    continue;
                }
                for (ia1, b_row) in b_p.iter().enumerate().take(dx + 1) {
                    for (iy2, &bv) in b_row.iter().enumerate().take(dy + 1) {
                        if bv == 0 {
                            continue;
                        }
                        let ab = mul_mod_c(av, bv, p, ops);
                        let iy = iy1 + iy2;
                        for (ia2, c_row) in c_p.iter().enumerate().take(dx + 1) {
                            let ia = ia1 + ia2;
                            for (ib, &cv) in c_row.iter().enumerate().take(dy + 1) {
                                if cv == 0 {
                                    continue;
                                }
                                let prod = mul_mod_c(ab, cv, p, ops);
                                let pos_idx = idx4(ix, iy, ia, ib);
                                tensor[pos_idx] = if pos {
                                    add_mod(tensor[pos_idx], prod, p)
                                } else {
                                    sub_mod(tensor[pos_idx], prod, p)
                                };
                            }
                        }
                    }
                }
            }
        }
    }

    // Step 1: exact synthetic division by (x - a) along (ix, ia).
    let qx_sx = dx;
    let qx_sa = 2 * dx;
    let mut after_x = vec![0u64; qx_sx * sy * qx_sa * sb];
    let idx_ax = |ix: usize, iy: usize, ia: usize, ib: usize| -> usize {
        (((ix * sy) + iy) * qx_sa + ia) * sb + ib
    };
    for iy in 0..sy {
        for ib in 0..sb {
            let mut work = vec![vec![0u64; sa]; sx];
            for (ix, row) in work.iter_mut().enumerate().take(sx) {
                for (ia, slot) in row.iter_mut().enumerate().take(sa) {
                    *slot = tensor[idx4(ix, iy, ia, ib)];
                }
            }
            for ix in (1..sx).rev() {
                for ia in 0..sa {
                    let c = work[ix][ia];
                    if c != 0 {
                        assert!(ia < qx_sa, "Dixon x-division alpha degree overflow");
                        after_x[idx_ax(ix - 1, iy, ia, ib)] = c;
                        work[ix - 1][ia + 1] = add_mod(work[ix - 1][ia + 1], c, p);
                    }
                }
            }
            for &rem in &work[0] {
                debug_assert_eq!(rem, 0, "Dixon determinant not divisible by (x - alpha)");
            }
        }
    }

    // Step 2: exact synthetic division by (y - b) along (iy, ib).
    let qy_sy = 2 * dy;
    let qy_sb = dy;
    let dim = 2 * dx * dy;
    let mut dixon_mat = vec![vec![0u64; dim]; dim];
    for ix in 0..qx_sx {
        for ia in 0..qx_sa {
            let mut work = vec![vec![0u64; sb]; sy];
            for (iy, row) in work.iter_mut().enumerate().take(sy) {
                for (ib, slot) in row.iter_mut().enumerate().take(sb) {
                    *slot = after_x[idx_ax(ix, iy, ia, ib)];
                }
            }
            for iy in (1..sy).rev() {
                for ib in 0..sb {
                    let c = work[iy][ib];
                    if c != 0 {
                        assert!(ib < qy_sb, "Dixon y-division beta degree overflow");
                        let row_idx = ix * qy_sy + (iy - 1);
                        let col_idx = ia * qy_sb + ib;
                        dixon_mat[row_idx][col_idx] = c;
                        work[iy - 1][ib + 1] = add_mod(work[iy - 1][ib + 1], c, p);
                    }
                }
            }
            for &rem in &work[0] {
                debug_assert_eq!(rem, 0, "Dixon polynomial not divisible by (y - beta)");
            }
        }
    }
    dixon_mat
}

/// Compute the exact 2-variable Dixon resultant `Res_{x,y}(f, g, h) = det(Delta(z)) in F_p[z]`
/// via evaluation-interpolation over `z in F_p`. Returns `(resultant_z, dixon_dim)`.
pub fn dixon_resultant_2var(
    f: &ParamBiPoly,
    g: &ParamBiPoly,
    h: &ParamBiPoly,
    ops: &mut OpCounter,
) -> (Poly, usize) {
    assert_eq!(f.p, g.p);
    assert_eq!(f.p, h.p);
    let p = f.p;
    let dx = f.dx.max(g.dx).max(h.dx);
    let dy = f.dy.max(g.dy).max(h.dy);
    let dim = 2 * dx * dy;
    let deg_z_entry = f.max_deg_z() + g.max_deg_z() + h.max_deg_z();
    let deg_bound = dim * deg_z_entry;
    assert!(
        (deg_bound as u64) < p,
        "prime p={} too small for Dixon z-degree bound {}",
        p,
        deg_bound
    );
    let num_pts = deg_bound + 1;
    let mut xs = Vec::with_capacity(num_pts);
    let mut ys = Vec::with_capacity(num_pts);
    for idx in 0..num_pts {
        let z_val = idx as u64;
        let fg = f.eval_z(z_val, ops);
        let gg = g.eval_z(z_val, ops);
        let hg = h.eval_z(z_val, ops);
        let dmat = dixon_matrix_2var(&fg, &gg, &hg, dx, dy, p, ops);
        let val = det_mod(&dmat, p, ops);
        xs.push(z_val);
        ys.push(val);
    }
    (Poly::interpolate(&xs, &ys, p, ops), dim)
}
