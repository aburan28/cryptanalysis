#![forbid(unsafe_code)]

//! Exact Dixon / Cayley-Bezout resultant matrix engines, Sylvester matrices,
//! companion generalized eigenvalue pencils, and direct MITM baselines for:
//! - Panel 1A: Generic bidegree-(2,2) plane curve intersection (positive control)
//! - Panel 1B: Prime-field m=2 Semaev (S_3 + f_B)
//! - Panel 2:  Prime-field m=3 Semaev (S_4 + f_B), raw and symmetric (e_1, e_2, e_3)

use crate::fp::{det_mod, pivot_rows_cols, FpCtx, Poly, SplitMix64};
use crate::semaev::{symmetric_cubic_remainders, tri_eval, S3Poly, S4Poly, TriPoly};
use std::collections::{BTreeMap, BTreeSet};

/// Bivariate polynomial g(x, y) with max degree <= 2 in x and <= 2 in y.
#[derive(Clone, Debug)]
pub struct Bideg22 {
    /// c[i][j] = coeff of x^i * y^j
    pub c: [[u64; 3]; 3],
}

impl Bideg22 {
    pub fn eval(&self, x: u64, y: u64, ctx: &mut FpCtx) -> u64 {
        let px = [1u64, x, ctx.sqr(x)];
        let py = [1u64, y, ctx.sqr(y)];
        let mut acc = 0u64;
        for (i, &u) in px.iter().enumerate() {
            for (j, &v) in py.iter().enumerate() {
                let coeff = self.c[i][j];
                if coeff != 0 {
                    let uv = ctx.mul(u, v);
                    let term = ctx.mul(coeff, uv);
                    acc = ctx.add(acc, term);
                }
            }
        }
        acc
    }

    /// Evaluate as univariate polynomial in y at fixed x: A(x) y^2 + B(x) y + C(x).
    pub fn eval_in_y(&self, x: u64, ctx: &mut FpCtx) -> [u64; 3] {
        let x2 = ctx.sqr(x);
        let mut out = [0u64; 3];
        for (j, slot) in out.iter_mut().enumerate() {
            let t2 = ctx.mul(self.c[2][j], x2);
            let t1 = ctx.mul(self.c[1][j], x);
            *slot = ctx.add(ctx.add(t2, t1), self.c[0][j]);
        }
        out // [C(x), B(x), A(x)]
    }

    pub fn format_msolve(&self, vx: &str, vy: &str) -> String {
        let mut terms = Vec::new();
        for i in (0..=2).rev() {
            for j in (0..=2).rev() {
                let coeff = self.c[i][j];
                if coeff == 0 {
                    continue;
                }
                let mut parts = vec![coeff.to_string()];
                if i == 1 {
                    parts.push(vx.to_string());
                } else if i > 1 {
                    parts.push(format!("{}^{}", vx, i));
                }
                if j == 1 {
                    parts.push(vy.to_string());
                } else if j > 1 {
                    parts.push(format!("{}^{}", vy, j));
                }
                terms.push(parts.join("*"));
            }
        }
        if terms.is_empty() {
            "0".to_string()
        } else {
            terms.join(" + ")
        }
    }
}

/// Generate a generic bidegree-(2,2) pair, optionally passing through planted (x, y) roots.
pub fn sample_bideg22_pair(
    p: u64,
    planted: &[(u64, u64)],
    rng: &mut SplitMix64,
) -> (Bideg22, Bideg22) {
    let mut ctx = FpCtx::new(p);
    let make_one = |rng: &mut SplitMix64, ctx: &mut FpCtx| -> Bideg22 {
        let mut c = [[0u64; 3]; 3];
        for row in &mut c {
            for slot in row.iter_mut() {
                *slot = 1 + rng.gen_range(p - 1);
            }
        }
        // Adjust constant/linear terms so g(x_k, y_k) = 0 for planted roots.
        if planted.len() == 1 {
            let (x0, y0) = planted[0];
            c[0][0] = 0;
            let g = Bideg22 { c };
            let val = g.eval(x0, y0, ctx);
            c[0][0] = ctx.neg(val);
        } else if planted.len() == 2 {
            let (x0, y0) = planted[0];
            let (x1, y1) = planted[1];
            assert_ne!(x0, x1, "planted x-coordinates must be distinct");
            c[0][0] = 0;
            c[1][0] = 0;
            let g = Bideg22 { c };
            let v0 = g.eval(x0, y0, ctx);
            let v1 = g.eval(x1, y1, ctx);
            // Solve c00 + c10 * x0 = -v0, c00 + c10 * x1 = -v1
            let rhs0 = ctx.neg(v0);
            let rhs1 = ctx.neg(v1);
            let num = ctx.sub(rhs1, rhs0);
            let den = ctx.sub(x1, x0);
            let inv_den = ctx.inv(den);
            let c10 = ctx.mul(num, inv_den);
            let prod = ctx.mul(c10, x0);
            let c00 = ctx.sub(rhs0, prod);
            c[0][0] = c00;
            c[1][0] = c10;
        }
        Bideg22 { c }
    };
    let g1 = make_one(rng, &mut ctx);
    let g2 = make_one(rng, &mut ctx);
    for &(px, py) in planted {
        assert_eq!(g1.eval(px, py, &mut ctx), 0);
        assert_eq!(g2.eval(px, py, &mut ctx), 0);
    }
    (g1, g2)
}

#[derive(Clone, Debug)]
pub struct Bideg22SolveResult {
    pub roots: Vec<(u64, u64)>,
    pub bezout_dim: usize,
    pub sylvester_dim: usize,
    pub pencil_dim: usize,
    pub resultant_deg: usize,
    pub bezout_eq_sylvester: bool,
    pub pencil_eq_sylvester: bool,
    pub fmuls_bezout: u64,
    pub fmuls_sylvester: u64,
    pub fmuls_pencil: u64,
}

/// Evaluate the 2x2 Cayley-Bezout matrix B_y(x) (row-ordered so det(B_y) == +det(S_y)).
fn eval_bideg22_bezout(g1: &Bideg22, g2: &Bideg22, x: u64, ctx: &mut FpCtx) -> Vec<Vec<u64>> {
    let [c1, b1, a1] = g1.eval_in_y(x, ctx);
    let [c2, b2, a2] = g2.eval_in_y(x, ctx);
    let a1c2 = ctx.mul(a1, c2);
    let a2c1 = ctx.mul(a2, c1);
    let d_ac = ctx.sub(a1c2, a2c1);
    let a1b2 = ctx.mul(a1, b2);
    let a2b1 = ctx.mul(a2, b1);
    let d_ab = ctx.sub(a1b2, a2b1);
    let b1c2 = ctx.mul(b1, c2);
    let b2c1 = ctx.mul(b2, c1);
    let d_bc = ctx.sub(b1c2, b2c1);
    vec![vec![d_ac, d_ab], vec![d_bc, d_ac]]
}

/// Build quadratic matrix pencil S_y(x) = M_2 x^2 + M_1 x + M_0 (4x4 Sylvester matrix in y).
fn build_bideg22_sylvester_pencil(g1: &Bideg22, g2: &Bideg22) -> [[[u64; 4]; 4]; 3] {
    let mut mats = [[[0u64; 4]; 4]; 3];
    for (d, m) in mats.iter_mut().enumerate() {
        // Row 0: [A1_d, B1_d, C1_d, 0]
        m[0][0] = g1.c[d][2];
        m[0][1] = g1.c[d][1];
        m[0][2] = g1.c[d][0];
        // Row 1: [0, A1_d, B1_d, C1_d]
        m[1][1] = g1.c[d][2];
        m[1][2] = g1.c[d][1];
        m[1][3] = g1.c[d][0];
        // Row 2: [A2_d, B2_d, C2_d, 0]
        m[2][0] = g2.c[d][2];
        m[2][1] = g2.c[d][1];
        m[2][2] = g2.c[d][0];
        // Row 3: [0, A2_d, B2_d, C2_d]
        m[3][1] = g2.c[d][2];
        m[3][2] = g2.c[d][1];
        m[3][3] = g2.c[d][0];
    }
    mats
}

/// Evaluate companion generalized eigenvalue pencil L_0 - x * L_1 (size 2n x 2n)
/// for quadratic matrix polynomial M_2 x^2 + M_1 x + M_0.
/// Exact identity: det(L_0 - x * L_1) == det(M_2 x^2 + M_1 x + M_0).
pub fn eval_companion_pencil(
    m0: &[Vec<u64>],
    m1: &[Vec<u64>],
    m2: &[Vec<u64>],
    x: u64,
    ctx: &mut FpCtx,
) -> Vec<Vec<u64>> {
    let n = m0.len();
    let mut mat = vec![vec![0u64; 2 * n]; 2 * n];
    let neg_x = ctx.neg(x);
    for i in 0..n {
        // Top-left: -x * I_n; Top-right: +I_n
        mat[i][i] = neg_x;
        mat[i][n + i] = 1 % ctx.p;
        // Bottom-left: -M_0; Bottom-right: -M_1 - x * M_2
        for j in 0..n {
            mat[n + i][j] = ctx.neg(m0[i][j]);
            let xm2 = ctx.mul(x, m2[i][j]);
            mat[n + i][n + j] = ctx.neg(ctx.add(m1[i][j], xm2));
        }
    }
    mat
}

/// Solve bidegree-(2,2) intersection via exact 2x2 Cayley-Bezout, cross-checked against
/// 4x4 Sylvester and 8x8 companion generalized eigenvalue pencil.
pub fn solve_bideg22_dixon(
    g1: &Bideg22,
    g2: &Bideg22,
    p: u64,
    rng: &mut SplitMix64,
) -> Bideg22SolveResult {
    // 1. Primary solve: 2x2 Cayley-Bezout + 9-point Newton interpolation + Cantor-Zassenhaus
    let mut ctx_b = FpCtx::new(p);
    let xs: Vec<u64> = (0..9).map(|k| (k + 1) % p).collect();
    let mut ys_bezout = Vec::with_capacity(9);
    for &x in &xs {
        let bm = eval_bideg22_bezout(g1, g2, x, &mut ctx_b);
        ys_bezout.push(det_mod(&bm, &mut ctx_b));
    }
    let res_poly = Poly::newton_interpolate(&xs, &ys_bezout, &mut ctx_b);
    let res_deg = res_poly.deg().unwrap_or(0);
    let x_roots = res_poly.find_all_fp_roots(&mut ctx_b, rng);

    let mut roots = Vec::new();
    for x in x_roots {
        let [c1, b1, a1] = g1.eval_in_y(x, &mut ctx_b);
        let [c2, b2, a2] = g2.eval_in_y(x, &mut ctx_b);
        let p1 = Poly::from_coeffs(vec![c1, b1, a1], p);
        let p2 = Poly::from_coeffs(vec![c2, b2, a2], p);
        let g = p1.gcd(&p2, &mut ctx_b);
        let y_roots = g.find_all_fp_roots(&mut ctx_b, rng);
        for y in y_roots {
            if g1.eval(x, y, &mut ctx_b) == 0 && g2.eval(x, y, &mut ctx_b) == 0 {
                roots.push((x, y));
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    let fmuls_bezout = ctx_b.fmuls;

    // 2. Cross-check: 4x4 Sylvester matrix
    let mut ctx_s = FpCtx::new(p);
    let syl = build_bideg22_sylvester_pencil(g1, g2);
    let s0: Vec<Vec<u64>> = syl[0].iter().map(|r| r.to_vec()).collect();
    let s1: Vec<Vec<u64>> = syl[1].iter().map(|r| r.to_vec()).collect();
    let s2: Vec<Vec<u64>> = syl[2].iter().map(|r| r.to_vec()).collect();
    let mut ys_syl = Vec::with_capacity(9);
    for &x in &xs {
        let x2 = ctx_s.sqr(x);
        let mut mat = vec![vec![0u64; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                let t2 = ctx_s.mul(s2[i][j], x2);
                let t1 = ctx_s.mul(s1[i][j], x);
                mat[i][j] = ctx_s.add(ctx_s.add(t2, t1), s0[i][j]);
            }
        }
        ys_syl.push(det_mod(&mat, &mut ctx_s));
    }
    let fmuls_sylvester = ctx_s.fmuls;

    // 3. Cross-check: 8x8 companion generalized eigenvalue pencil L_0 - x * L_1
    let mut ctx_p = FpCtx::new(p);
    let mut ys_pencil = Vec::with_capacity(9);
    for &x in &xs {
        let pm = eval_companion_pencil(&s0, &s1, &s2, x, &mut ctx_p);
        ys_pencil.push(det_mod(&pm, &mut ctx_p));
    }
    let fmuls_pencil = ctx_p.fmuls;

    Bideg22SolveResult {
        roots,
        bezout_dim: 2,
        sylvester_dim: 4,
        pencil_dim: 8,
        resultant_deg: res_deg,
        bezout_eq_sylvester: ys_bezout == ys_syl,
        pencil_eq_sylvester: ys_pencil == ys_syl,
        fmuls_bezout,
        fmuls_sylvester,
        fmuls_pencil,
    }
}

/// Exhaustive O(p) sweep in x + quadratic root check in y for bidegree-(2,2) verification.
pub fn solve_bideg22_exhaustive(g1: &Bideg22, g2: &Bideg22, p: u64) -> Vec<(u64, u64)> {
    let mut ctx = FpCtx::new(p);
    let mut roots = Vec::new();
    for x in 0..p {
        let [c1, b1, a1] = g1.eval_in_y(x, &mut ctx);
        let cand_y = if a1 != 0 || b1 != 0 {
            ctx.solve_quadratic(a1, b1, c1)
        } else if c1 == 0 {
            let [c2, b2, a2] = g2.eval_in_y(x, &mut ctx);
            ctx.solve_quadratic(a2, b2, c2)
        } else {
            Vec::new()
        };
        for y in cand_y {
            if g1.eval(x, y, &mut ctx) == 0 && g2.eval(x, y, &mut ctx) == 0 {
                roots.push((x, y));
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

// ============================================================================
// Panel 1B: Prime-Field m = 2 Semaev (S_3 + f_B)
// ============================================================================

/// Build the exact |B| x |B| Cayley-Bezout matrix for (g(u) of deg <= 2, f(u) of deg n >= 2).
fn bezout_quad_vs_deg_n(g: [u64; 3], f: &[u64], ctx: &mut FpCtx) -> Vec<Vec<u64>> {
    let n = f.len() - 1;
    let mut mat = vec![vec![0u64; n]; n];
    for (a, &ga) in g.iter().enumerate() {
        if ga == 0 {
            continue;
        }
        for (b, &fb) in f.iter().enumerate() {
            if fb == 0 || a == b {
                continue;
            }
            let prod = ctx.mul(ga, fb);
            if a > b {
                for t in 0..(a - b) {
                    let row = b + t;
                    let col = a - 1 - t;
                    mat[row][col] = ctx.add(mat[row][col], prod);
                }
            } else {
                for t in 0..(b - a) {
                    let row = a + t;
                    let col = b - 1 - t;
                    mat[row][col] = ctx.sub(mat[row][col], prod);
                }
            }
        }
    }
    mat
}

#[derive(Clone, Debug)]
pub struct M2DixonResult {
    pub solutions: Vec<(u64, u64)>,
    pub dixon_dim: usize,
    pub sylvester_dim: usize,
    pub pencil_dim: usize,
    pub resultant_deg: usize,
    pub pencil_identity_ok: bool,
    pub sylvester_identity_ok: bool,
    pub fmuls: u64,
}

/// Solve {S_3(x_1, x_2, x_Q) = 0, f_B(x_1) = 0, f_B(x_2) = 0} via exact |B| x |B|
/// Cayley-Bezout/Dixon quadratic pencil D_2(x_1) = x_1^2 K_2 + x_1 K_1 + K_0.
pub fn solve_m2_dixon(
    s3: &S3Poly,
    fb_xs: &[u64],
    p: u64,
    rng: &mut SplitMix64,
) -> M2DixonResult {
    let mut ctx = FpCtx::new(p);
    let n = fb_xs.len();
    let f_b = Poly::from_roots(fb_xs, &mut ctx);
    assert_eq!(f_b.deg(), Some(n));

    // Assemble quadratic pencil D_2(x_1) = x_1^2 K_2 + x_1 K_1 + K_0
    let k0 = bezout_quad_vs_deg_n([s3.c[0][0], s3.c[0][1], s3.c[0][2]], &f_b.coeffs, &mut ctx);
    let k1 = bezout_quad_vs_deg_n([s3.c[1][0], s3.c[1][1], s3.c[1][2]], &f_b.coeffs, &mut ctx);
    let k2 = bezout_quad_vs_deg_n([s3.c[2][0], s3.c[2][1], s3.c[2][2]], &f_b.coeffs, &mut ctx);

    let deg_bound = 2 * n;
    let xs: Vec<u64> = (0..=deg_bound).map(|i| (i as u64 + 1) % p).collect();
    let mut ys = Vec::with_capacity(xs.len());
    let mut mat = vec![vec![0u64; n]; n];
    for &x in &xs {
        let x2 = ctx.sqr(x);
        for i in 0..n {
            for j in 0..n {
                let t2 = ctx.mul(k2[i][j], x2);
                let t1 = ctx.mul(k1[i][j], x);
                mat[i][j] = ctx.add(ctx.add(t2, t1), k0[i][j]);
            }
        }
        ys.push(det_mod(&mat, &mut ctx));
    }

    let res_poly = Poly::newton_interpolate(&xs, &ys, &mut ctx);
    let res_deg = res_poly.deg().unwrap_or(0);
    let g = res_poly.gcd(&f_b, &mut ctx);
    let x1_roots = g.find_all_fp_roots(&mut ctx, rng);

    let fb_set: BTreeSet<u64> = fb_xs.iter().copied().collect();
    let mut sols = Vec::new();
    for x1 in x1_roots {
        let (a_val, b_val, c_val) = s3.coeffs_in_x2(x1, &mut ctx);
        for x2 in ctx.solve_quadratic(a_val, b_val, c_val) {
            if fb_set.contains(&x2) && s3.eval(x1, x2, &mut ctx) == 0 {
                sols.push((x1, x2));
            }
        }
    }
    sols.sort_unstable();
    sols.dedup();
    let fmuls = ctx.fmuls;

    // Independent verification (not billed to Dixon fmuls):
    // 1. Companion generalized eigenvalue pencil (2n x 2n) matches det(D_2) at probe x = 1.
    let mut vctx = FpCtx::new(p);
    let probe_x = xs[0];
    let pmat = eval_companion_pencil(&k0, &k1, &k2, probe_x, &mut vctx);
    let det_pencil = det_mod(&pmat, &mut vctx);
    let pencil_identity_ok = det_pencil == ys[0];

    // 2. (n + 2) x (n + 2) Sylvester matrix matches +/- det(D_2) at probe x = 1.
    let sdim = n + 2;
    let mut smat = vec![vec![0u64; sdim]; sdim];
    let (pa, pb, pc) = s3.coeffs_in_x2(probe_x, &mut vctx);
    for r in 0..n {
        smat[r][r] = pa;
        smat[r][r + 1] = pb;
        smat[r][r + 2] = pc;
    }
    for r in 0..2 {
        for (j, &fc) in f_b.coeffs.iter().rev().enumerate() {
            smat[n + r][r + j] = fc;
        }
    }
    let det_syl = det_mod(&smat, &mut vctx);
    let sylvester_identity_ok = det_syl == ys[0] || det_syl == vctx.neg(ys[0]);

    M2DixonResult {
        solutions: sols,
        dixon_dim: n,
        sylvester_dim: sdim,
        pencil_dim: 2 * n,
        resultant_deg: res_deg,
        pencil_identity_ok,
        sylvester_identity_ok,
        fmuls,
    }
}

/// Direct O(|B|) S_3-quadratic-formula / pair-table MITM baseline for m = 2.
pub fn solve_m2_mitm(s3: &S3Poly, fb_xs: &[u64], p: u64) -> (Vec<(u64, u64)>, u64) {
    let mut ctx = FpCtx::new(p);
    let fb_set: BTreeSet<u64> = fb_xs.iter().copied().collect();
    let mut sols = Vec::new();
    for &x1 in fb_xs {
        let (a_val, b_val, c_val) = s3.coeffs_in_x2(x1, &mut ctx);
        for x2 in ctx.solve_quadratic(a_val, b_val, c_val) {
            if fb_set.contains(&x2) {
                sols.push((x1, x2));
            }
        }
    }
    sols.sort_unstable();
    sols.dedup();
    (sols, ctx.fmuls)
}

/// Exhaustive B^2 enumeration oracle for m = 2.
pub fn solve_m2_exhaustive(s3: &S3Poly, fb_xs: &[u64], p: u64) -> (Vec<(u64, u64)>, u64) {
    let mut ctx = FpCtx::new(p);
    let mut sols = Vec::new();
    for &x1 in fb_xs {
        for &x2 in fb_xs {
            if s3.eval(x1, x2, &mut ctx) == 0 {
                sols.push((x1, x2));
            }
        }
    }
    sols.sort_unstable();
    sols.dedup();
    (sols, ctx.fmuls)
}

// ============================================================================
// Panel 2: Prime-Field m = 3 Semaev (S_4 + f_B), Raw & Symmetric Trivariate Dixon
// ============================================================================

#[derive(Clone, Debug)]
pub struct M3RawDixonResult {
    pub solutions: Vec<(u64, u64, u64)>,
    pub dim: usize,
    pub rank: usize,
    pub ext_block_dim: usize,
    pub ext_deg: usize,
    pub quotient_deg: usize,
    pub quotient_identity_ok: bool,
    pub fmuls: u64,
}

/// Exact raw trivariate Dixon matrix D_3^raw(x_1) of size (|B|^2 + 16) x (|B|^2 + 16)
/// eliminating (x_2, x_3) from {S_4(x_1, x_2, x_3, x_Q), f_B(x_2), f_B(x_3)}.
/// Exact block identity: det(D_3^raw(x_1)) = det(D_3^ext(x_1)) * prod_{r2, r3 in B} S_4(x_1, r2, r3, x_Q),
/// where D_3^ext is the 16 x 16 corner block of degree 64 independent of B.
pub fn solve_m3_raw_dixon(
    s4: &S4Poly,
    fb_xs: &[u64],
    p: u64,
    rng: &mut SplitMix64,
) -> M3RawDixonResult {
    let mut ctx = FpCtx::new(p);
    let n = fb_xs.len();
    assert!(n >= 4, "m=3 Dixon requires |B| >= 4");
    let f_b = Poly::from_roots(fb_xs, &mut ctx);
    let f = &f_b.coeffs;

    let main_dim = n * n;
    let dim = main_dim + 16;

    // Row index: (i2 < n, i3 < n) -> i2 * n + i3; (i2 < 4, n <= i3 < n+4) -> main_dim + i2 * 4 + (i3 - n)
    let row_idx = |i2: usize, i3: usize| -> usize {
        if i3 < n {
            i2 * n + i3
        } else {
            main_dim + i2 * 4 + (i3 - n)
        }
    };
    // Col index: (l2 < n, l3 < n) -> l2 * n + l3; (n <= l2 < n+4, l3 < 4) -> main_dim + (l2 - n) * 4 + l3
    let col_idx = |l2: usize, l3: usize| -> usize {
        if l2 < n {
            l2 * n + l3
        } else {
            main_dim + (l2 - n) * 4 + l3
        }
    };

    // Assemble degree-4 matrix polynomial D_3^raw(x_1) = sum_{d=0}^4 x_1^d M_d
    // Accumulate into full (n + 4) x (n + 4) monomial grids first so high-degree
    // cross-terms between Terms 1, 2, 3 cancel identically to 0 outside the exact
    // (n^2 + 16) x (n^2 + 16) Dixon support.
    let stride = n + 4;
    let grid_dim = stride * stride;
    let mut mats = vec![vec![vec![0u64; dim]; dim]; 5];

    // Precompute Q_f(u, v) = (f(u) - f(v))/(u - v) coefficients: qf[i][l] = f[i + l + 1] for i + l < n
    let mut qf_nz = Vec::new();
    for i in 0..n {
        for l in 0..(n - i) {
            let c = f[i + l + 1];
            if c != 0 {
                qf_nz.push((i, l, c));
            }
        }
    }

    for (d, md) in mats.iter_mut().enumerate() {
        let mut grid = vec![vec![0u64; grid_dim]; grid_dim];
        for j in 0..=4 {
            for k in 0..=4 {
                let s = s4.c[d][j][k];
                if s == 0 {
                    continue;
                }
                // Term 3: + Q_f(x_2, a_2) * Q_f(x_3, a_3) * S_4(a_2, a_3)
                for &(i2, l2, c2) in &qf_nz {
                    let sc2 = ctx.mul(s, c2);
                    for &(i3, l3, c3) in &qf_nz {
                        let sc23 = ctx.mul(sc2, c3);
                        let r = i2 * stride + i3;
                        let c = (l2 + j) * stride + (l3 + k);
                        grid[r][c] = ctx.add(grid[r][c], sc23);
                    }
                }
                // Term 1: - Q_{S,2}(x_2, a_2, x_3) * f(a_2) * Q_f(x_3, a_3)
                if j > 0 {
                    for t in 0..j {
                        for (d2, &c2) in f.iter().enumerate() {
                            if c2 == 0 {
                                continue;
                            }
                            let sc2 = ctx.mul(s, c2);
                            let col2 = j - 1 - t + d2;
                            for &(i3, l3, c3) in &qf_nz {
                                let sc23 = ctx.mul(sc2, c3);
                                let r = t * stride + (i3 + k);
                                let c = col2 * stride + l3;
                                grid[r][c] = ctx.sub(grid[r][c], sc23);
                            }
                        }
                    }
                }
                // Term 2: - Q_f(x_2, a_2) * Q_{S,3}(a_2, x_3, a_3) * f(a_3)
                if k > 0 {
                    for t in 0..k {
                        for &(i2, l2, c2) in &qf_nz {
                            let sc2 = ctx.mul(s, c2);
                            for (d3, &c3) in f.iter().enumerate() {
                                if c3 == 0 {
                                    continue;
                                }
                                let sc23 = ctx.mul(sc2, c3);
                                let r = i2 * stride + t;
                                let c = (l2 + j) * stride + (k - 1 - t + d3);
                                grid[r][c] = ctx.sub(grid[r][c], sc23);
                            }
                        }
                    }
                }
            }
        }
        // Project onto exact (n^2 + 16) x (n^2 + 16) support and verify exact cancellation outside.
        for (gr, grow) in grid.iter().enumerate() {
            let i2 = gr / stride;
            let i3 = gr % stride;
            for (gc, &val) in grow.iter().enumerate() {
                if val == 0 {
                    continue;
                }
                let l2 = gc / stride;
                let l3 = gc % stride;
                assert!(
                    (i2 < n && i3 < n) || (i2 < 4 && i3 >= n && i3 < n + 4),
                    "unexpected row monomial ({}, {})",
                    i2,
                    i3
                );
                assert!(
                    (l2 < n && l3 < n) || (l2 >= n && l2 < n + 4 && l3 < 4),
                    "unexpected col monomial ({}, {})",
                    l2,
                    l3
                );
                let r = row_idx(i2, i3);
                let c = col_idx(l2, l3);
                md[r][c] = val;
            }
        }
    }

    // Evaluate det(D_3^raw(xi)) / det(D_3^ext(xi)) at 4 n^2 + 1 points with det(D_3^ext(xi)) != 0.
    let target_pts = 4 * n * n + 1;
    assert!(target_pts + 20 < p as usize, "p too small for degree-4B^2 interpolation");
    let mut xs = Vec::with_capacity(target_pts);
    let mut ys = Vec::with_capacity(target_pts);
    let mut eval_mat = vec![vec![0u64; dim]; dim];
    let mut ext_mat = vec![vec![0u64; 16]; 16];
    let mut first_full_rank = 0usize;

    for cand in 1..p {
        if xs.len() >= target_pts {
            break;
        }
        // Horner evaluation of ext_mat (bottom-right 16 x 16) first to check non-singularity.
        for i in 0..16 {
            for j in 0..16 {
                let mut acc = mats[4][main_dim + i][main_dim + j];
                for d in (0..4).rev() {
                    acc = ctx.mul(acc, cand);
                    acc = ctx.add(acc, mats[d][main_dim + i][main_dim + j]);
                }
                ext_mat[i][j] = acc;
            }
        }
        let det_ext = det_mod(&ext_mat, &mut ctx);
        if det_ext == 0 {
            continue;
        }

        // Horner evaluation of full dim x dim matrix
        for i in 0..dim {
            for j in 0..dim {
                let mut acc = mats[4][i][j];
                for d in (0..4).rev() {
                    acc = ctx.mul(acc, cand);
                    acc = ctx.add(acc, mats[d][i][j]);
                }
                eval_mat[i][j] = acc;
            }
        }
        let det_full = det_mod(&eval_mat, &mut ctx);
        if first_full_rank == 0 && det_full != 0 {
            first_full_rank = dim;
        }
        let inv_ext = ctx.inv(det_ext);
        let quot = ctx.mul(det_full, inv_ext);
        xs.push(cand);
        ys.push(quot);
    }
    assert_eq!(xs.len(), target_pts, "insufficient non-singular interpolation points");

    let res_poly = Poly::newton_interpolate(&xs, &ys, &mut ctx);
    let quot_deg = res_poly.deg().unwrap_or(0);
    let g = res_poly.gcd(&f_b, &mut ctx);
    let x1_roots = g.find_all_fp_roots(&mut ctx, rng);

    let mut sols = Vec::new();
    for x1 in x1_roots {
        for &x2 in fb_xs {
            for &x3 in fb_xs {
                if s4.eval(x1, x2, x3, &mut ctx) == 0 {
                    sols.push((x1, x2, x3));
                }
            }
        }
    }
    sols.sort_unstable();
    sols.dedup();
    let fmuls = ctx.fmuls;

    // Independent verification of exact quotient identity R_3(xi) == c * prod_{r2, r3 in B} S_4(xi, r2, r3, x_Q)
    let mut vctx = FpCtx::new(p);
    let mut ratios = Vec::new();
    for (&x_val, &y_val) in xs.iter().zip(ys.iter()).take(8) {
        let mut prod = 1u64;
        for &r2 in fb_xs {
            for &r3 in fb_xs {
                let v = s4.eval(x_val, r2, r3, &mut vctx);
                prod = vctx.mul(prod, v);
            }
        }
        if prod != 0 {
            let inv_p = vctx.inv(prod);
            ratios.push(vctx.mul(y_val, inv_p));
        }
    }
    let quotient_identity_ok =
        !ratios.is_empty() && ratios.iter().all(|&r| r == ratios[0]) && ratios[0] != 0;

    M3RawDixonResult {
        solutions: sols,
        dim,
        rank: first_full_rank,
        ext_block_dim: 16,
        ext_deg: 64,
        quotient_deg: quot_deg,
        quotient_identity_ok,
        fmuls,
    }
}

/// 5-tuple monomial (e1_deg, u_deg, v_deg, a_deg, b_deg) for symmetric Dixon polynomial.
type Poly5 = BTreeMap<(usize, usize, usize, usize, usize), u64>;

fn poly5_mul(a: &Poly5, b: &Poly5, ctx: &mut FpCtx) -> Poly5 {
    let mut out = Poly5::new();
    for (&(e1, u1, v1, a1, b1), &c1) in a {
        for (&(e2, u2, v2, a2, b2), &c2) in b {
            let key = (e1 + e2, u1 + u2, v1 + v2, a1 + a2, b1 + b2);
            let prod = ctx.mul(c1, c2);
            let cur = *out.get(&key).unwrap_or(&0);
            let s = ctx.add(cur, prod);
            if s == 0 {
                out.remove(&key);
            } else {
                out.insert(key, s);
            }
        }
    }
    out
}

/// Build bivariate polynomial in (e2, e3) from trivariate polynomial in (e1, e2, e3) at fixed e1.
fn eval_tri_at_e1(poly: &TriPoly, e1_val: u64, ctx: &mut FpCtx) -> BTreeMap<(usize, usize), u64> {
    let max_e1 = poly.keys().map(|k| k.0).max().unwrap_or(0);
    let mut pe1 = vec![1u64; max_e1 + 1];
    for t in 1..=max_e1 {
        pe1[t] = ctx.mul(pe1[t - 1], e1_val);
    }
    let mut out = BTreeMap::new();
    for (&(d1, d2, d3), &c) in poly {
        let v = ctx.mul(c, pe1[d1]);
        let cur = *out.get(&(d2, d3)).unwrap_or(&0);
        let s = ctx.add(cur, v);
        if s == 0 {
            out.remove(&(d2, d3));
        } else {
            out.insert((d2, d3), s);
        }
    }
    out
}

/// Exact univariate resultant Res_{v}(P(u, v), Q(u, v)) as a Poly in u via Sylvester determinant + interpolation.
fn bivariate_resultant_in_v(
    p_uv: &BTreeMap<(usize, usize), u64>,
    q_uv: &BTreeMap<(usize, usize), u64>,
    ctx: &mut FpCtx,
) -> Poly {
    let dv_p = p_uv.keys().map(|k| k.1).max().unwrap_or(0);
    let dv_q = q_uv.keys().map(|k| k.1).max().unwrap_or(0);
    let du_p = p_uv.keys().map(|k| k.0).max().unwrap_or(0);
    let du_q = q_uv.keys().map(|k| k.0).max().unwrap_or(0);
    if dv_p == 0 {
        let mut coeffs = vec![0u64; du_p + 1];
        for (&(i, _), &c) in p_uv {
            coeffs[i] = c;
        }
        return Poly::from_coeffs(coeffs, ctx.p);
    }
    if dv_q == 0 {
        let mut coeffs = vec![0u64; du_q + 1];
        for (&(i, _), &c) in q_uv {
            coeffs[i] = c;
        }
        return Poly::from_coeffs(coeffs, ctx.p);
    }
    let dim = dv_p + dv_q;
    let deg_bound = du_p * dv_q + du_q * dv_p;
    let n_pts = deg_bound + 1;
    let mut xs = Vec::with_capacity(n_pts);
    let mut ys = Vec::with_capacity(n_pts);
    for k in 0..n_pts {
        let u = (k as u64 + 1) % ctx.p;
        let max_u = du_p.max(du_q);
        let mut pu = vec![1u64; max_u + 1];
        for t in 1..=max_u {
            pu[t] = ctx.mul(pu[t - 1], u);
        }
        let mut cp = vec![0u64; dv_p + 1];
        for (&(i, j), &c) in p_uv {
            let term = ctx.mul(c, pu[i]);
            cp[j] = ctx.add(cp[j], term);
        }
        let mut cq = vec![0u64; dv_q + 1];
        for (&(i, j), &c) in q_uv {
            let term = ctx.mul(c, pu[i]);
            cq[j] = ctx.add(cq[j], term);
        }
        let mut mat = vec![vec![0u64; dim]; dim];
        for r in 0..dv_q {
            for j in 0..=dv_p {
                mat[r][r + j] = cp[dv_p - j];
            }
        }
        for r in 0..dv_p {
            for j in 0..=dv_q {
                mat[dv_q + r][r + j] = cq[dv_q - j];
            }
        }
        xs.push(u);
        ys.push(det_mod(&mat, ctx));
    }
    Poly::newton_interpolate(&xs, &ys, ctx)
}

fn eval_biv_at_u(poly: &BTreeMap<(usize, usize), u64>, u: u64, ctx: &mut FpCtx) -> Poly {
    let max_u = poly.keys().map(|k| k.0).max().unwrap_or(0);
    let max_v = poly.keys().map(|k| k.1).max().unwrap_or(0);
    let mut pu = vec![1u64; max_u + 1];
    for t in 1..=max_u {
        pu[t] = ctx.mul(pu[t - 1], u);
    }
    let mut coeffs = vec![0u64; max_v + 1];
    for (&(i, j), &c) in poly {
        let term = ctx.mul(c, pu[i]);
        coeffs[j] = ctx.add(coeffs[j], term);
    }
    Poly::from_coeffs(coeffs, ctx.p)
}

#[derive(Clone, Debug)]
pub struct M3SymDixonResult {
    pub distinct_triples: Vec<[u64; 3]>,
    pub rows: usize,
    pub cols: usize,
    pub generic_rank: usize,
    pub minor_deg: usize,
    pub minor_deg_bound: usize,
    pub e1_candidates: usize,
    pub fmuls: u64,
}

/// Exact symmetric (e_1, e_2, e_3) trivariate Dixon matrix D_3^sym(e_1) eliminating (e_2, e_3)
/// from {S_4_sym(e_1, e_2, e_3, x_Q), r_1(e_1, e_2, e_3), r_2(e_1, e_2, e_3)} with
/// Kapur-Saxena-Yang maximal non-singular minor extraction and r_0 = 0 filtering.
pub fn solve_m3_sym_dixon(
    s4_sym: &TriPoly,
    fb_xs: &[u64],
    p: u64,
    rng: &mut SplitMix64,
) -> M3SymDixonResult {
    let mut ctx = FpCtx::new(p);
    let f_b = Poly::from_roots(fb_xs, &mut ctx);
    let [r0, r1, r2] = symmetric_cubic_remainders(&f_b.coeffs, &mut ctx);

    let div_u = |poly: &TriPoly, ctx: &FpCtx| -> Poly5 {
        let mut out = Poly5::new();
        for (&(e1, j, k), &c) in poly {
            for t in 0..j {
                let key = (e1, t, k, j - 1 - t, 0);
                let cur = *out.get(&key).unwrap_or(&0);
                let s = ctx.add(cur, c);
                if s == 0 {
                    out.remove(&key);
                } else {
                    out.insert(key, s);
                }
            }
        }
        out
    };
    let div_v = |poly: &TriPoly, ctx: &FpCtx| -> Poly5 {
        let mut out = Poly5::new();
        for (&(e1, j, k), &c) in poly {
            for t in 0..k {
                let key = (e1, 0, t, j, k - 1 - t);
                let cur = *out.get(&key).unwrap_or(&0);
                let s = ctx.add(cur, c);
                if s == 0 {
                    out.remove(&key);
                } else {
                    out.insert(key, s);
                }
            }
        }
        out
    };
    let at_ab = |poly: &TriPoly| -> Poly5 {
        let mut out = Poly5::new();
        for (&(e1, j, k), &c) in poly {
            out.insert((e1, 0, 0, j, k), c);
        }
        out
    };

    let row1 = [div_u(s4_sym, &ctx), div_u(&r1, &ctx), div_u(&r2, &ctx)];
    let row2 = [div_v(s4_sym, &ctx), div_v(&r1, &ctx), div_v(&r2, &ctx)];
    let row3 = [at_ab(s4_sym), at_ab(&r1), at_ab(&r2)];

    let mut dixon_poly = Poly5::new();
    let perms = [
        ([0usize, 1, 2], true),
        ([1, 2, 0], true),
        ([2, 0, 1], true),
        ([0, 2, 1], false),
        ([1, 0, 2], false),
        ([2, 1, 0], false),
    ];
    for ([c0, c1, c2], pos) in perms {
        let p01 = poly5_mul(&row1[c0], &row2[c1], &mut ctx);
        let p012 = poly5_mul(&p01, &row3[c2], &mut ctx);
        for (key, val) in p012 {
            let cur = *dixon_poly.get(&key).unwrap_or(&0);
            let ns = if pos {
                ctx.add(cur, val)
            } else {
                ctx.sub(cur, val)
            };
            if ns == 0 {
                dixon_poly.remove(&key);
            } else {
                dixon_poly.insert(key, ns);
            }
        }
    }

    let mut row_set = BTreeSet::new();
    let mut col_set = BTreeSet::new();
    let mut max_e1_deg = 0usize;
    for &(e1, u, v, a, b) in dixon_poly.keys() {
        row_set.insert((u, v));
        col_set.insert((a, b));
        max_e1_deg = max_e1_deg.max(e1);
    }
    let rows: Vec<(usize, usize)> = row_set.into_iter().collect();
    let cols: Vec<(usize, usize)> = col_set.into_iter().collect();
    let nr = rows.len();
    let nc = cols.len();
    let rmap: BTreeMap<(usize, usize), usize> =
        rows.iter().enumerate().map(|(i, &k)| (k, i)).collect();
    let cmap: BTreeMap<(usize, usize), usize> =
        cols.iter().enumerate().map(|(i, &k)| (k, i)).collect();

    // Store matrix entries as sparse polynomials in e_1
    let mut poly_mat: Vec<Vec<Vec<(usize, u64)>>> = vec![vec![Vec::new(); nc]; nr];
    for (&(e1, u, v, a, b), &val) in &dixon_poly {
        poly_mat[rmap[&(u, v)]][cmap[&(a, b)]].push((e1, val));
    }

    // Helper to evaluate full matrix at e1_val
    let eval_full = |e1_val: u64, ctx: &mut FpCtx| -> Vec<Vec<u64>> {
        let mut pe1 = vec![1u64; max_e1_deg + 1];
        for t in 1..=max_e1_deg {
            pe1[t] = ctx.mul(pe1[t - 1], e1_val);
        }
        let mut m = vec![vec![0u64; nc]; nr];
        for r in 0..nr {
            for c in 0..nc {
                let mut acc = 0u64;
                for &(deg, coeff) in &poly_mat[r][c] {
                    let term = ctx.mul(coeff, pe1[deg]);
                    acc = ctx.add(acc, term);
                }
                m[r][c] = acc;
            }
        }
        m
    };

    // Find maximal generic rank and Kapur-Saxena-Yang pivot (prows, pcols) across 5 random probes
    let mut best_prows = Vec::new();
    let mut best_pcols = Vec::new();
    for _ in 0..5 {
        let probe = 1 + rng.gen_range(p - 1);
        let m = eval_full(probe, &mut ctx);
        let (pr, pc) = pivot_rows_cols(&m, &mut ctx);
        if pr.len() > best_prows.len() {
            best_prows = pr;
            best_pcols = pc;
        }
    }
    let generic_rank = best_prows.len();

    // Tight degree upper bound for det(M(e_1)) from selected minor rows/cols
    let mut sum_row_deg = 0usize;
    for &r in &best_prows {
        let mut rdeg = 0usize;
        for &c in &best_pcols {
            for &(d, _) in &poly_mat[r][c] {
                rdeg = rdeg.max(d);
            }
        }
        sum_row_deg += rdeg;
    }
    let mut sum_col_deg = 0usize;
    for &c in &best_pcols {
        let mut cdeg = 0usize;
        for &r in &best_prows {
            for &(d, _) in &poly_mat[r][c] {
                cdeg = cdeg.max(d);
            }
        }
        sum_col_deg += cdeg;
    }
    let minor_deg_bound = sum_row_deg.min(sum_col_deg);
    assert!(
        minor_deg_bound + 2 < p as usize,
        "p={} too small for symmetric minor deg bound {}",
        p,
        minor_deg_bound
    );

    // Evaluate minor det(M(e_1)) at minor_deg_bound + 1 points and Newton-interpolate
    let n_pts = minor_deg_bound + 1;
    let xs: Vec<u64> = (0..n_pts).map(|i| (i as u64 + 1) % p).collect();
    let mut ys = Vec::with_capacity(n_pts);
    let mut sub = vec![vec![0u64; generic_rank]; generic_rank];
    let mut pe1 = vec![1u64; max_e1_deg + 1];

    for &x in &xs {
        for t in 1..=max_e1_deg {
            pe1[t] = ctx.mul(pe1[t - 1], x);
        }
        for (ri, &r) in best_prows.iter().enumerate() {
            for (ci, &c) in best_pcols.iter().enumerate() {
                let mut acc = 0u64;
                for &(deg, coeff) in &poly_mat[r][c] {
                    let term = ctx.mul(coeff, pe1[deg]);
                    acc = ctx.add(acc, term);
                }
                sub[ri][ci] = acc;
            }
        }
        ys.push(det_mod(&sub, &mut ctx));
    }

    let minor_poly = Poly::newton_interpolate(&xs, &ys, &mut ctx);
    let minor_deg = minor_poly.deg().unwrap_or(0);
    let e1_roots = minor_poly.find_all_fp_roots(&mut ctx, rng);

    // Algebraic back-solve at each candidate root e_1
    let fb_set: BTreeSet<u64> = fb_xs.iter().copied().collect();
    let mut triples = BTreeSet::new();

    for &e1 in &e1_roots {
        let s4_e = eval_tri_at_e1(s4_sym, e1, &mut ctx);
        let r0_e = eval_tri_at_e1(&r0, e1, &mut ctx);
        let r1_e = eval_tri_at_e1(&r1, e1, &mut ctx);
        let r2_e = eval_tri_at_e1(&r2, e1, &mut ctx);

        // Eliminate e_3 between pairs to get a nonzero univariate polynomial in e_2
        let mut res_e2 = bivariate_resultant_in_v(&r1_e, &r2_e, &mut ctx);
        if res_e2.is_zero() {
            res_e2 = bivariate_resultant_in_v(&s4_e, &r2_e, &mut ctx);
        }
        if res_e2.is_zero() {
            res_e2 = bivariate_resultant_in_v(&s4_e, &r1_e, &mut ctx);
        }
        if res_e2.is_zero() {
            res_e2 = bivariate_resultant_in_v(&r0_e, &r2_e, &mut ctx);
        }
        let e2_roots = res_e2.find_all_fp_roots(&mut ctx, rng);
        for e2 in e2_roots {
            let p_s4 = eval_biv_at_u(&s4_e, e2, &mut ctx);
            let p_r0 = eval_biv_at_u(&r0_e, e2, &mut ctx);
            let p_r1 = eval_biv_at_u(&r1_e, e2, &mut ctx);
            let p_r2 = eval_biv_at_u(&r2_e, e2, &mut ctx);
            let mut g_e3 = Poly::zero();
            for poly in [&p_s4, &p_r0, &p_r1, &p_r2] {
                if !poly.is_zero() {
                    g_e3 = if g_e3.is_zero() {
                        poly.monic(&mut ctx)
                    } else {
                        g_e3.gcd(poly, &mut ctx)
                    };
                }
            }
            let e3_roots = g_e3.find_all_fp_roots(&mut ctx, rng);
            for e3 in e3_roots {
                if tri_eval(s4_sym, e1, e2, e3, &mut ctx) != 0
                    || tri_eval(&r0, e1, e2, e3, &mut ctx) != 0
                    || tri_eval(&r1, e1, e2, e3, &mut ctx) != 0
                    || tri_eval(&r2, e1, e2, e3, &mut ctx) != 0
                {
                    continue;
                }
                // Factor T^3 - e1 T^2 + e2 T - e3 = 0 over F_p
                let cubic = Poly::from_coeffs(vec![ctx.neg(e3), e2, ctx.neg(e1), 1], p);
                let xs_trip = cubic.find_all_fp_roots(&mut ctx, rng);
                if xs_trip.len() == 3 && xs_trip.iter().all(|x| fb_set.contains(x)) {
                    triples.insert([xs_trip[0], xs_trip[1], xs_trip[2]]);
                }
            }
        }
    }

    M3SymDixonResult {
        distinct_triples: triples.into_iter().collect(),
        rows: nr,
        cols: nc,
        generic_rank,
        minor_deg,
        minor_deg_bound,
        e1_candidates: e1_roots.len(),
        fmuls: ctx.fmuls,
    }
}

/// Direct O(|B|^2) pair-table MITM baseline for m = 3:
/// S_3(x_1, x_2, z) = 0 paired with S_3(x_3, x_Q, z) = 0.
pub fn solve_m3_mitm(
    a: u64,
    b: u64,
    x_q: u64,
    s4: &S4Poly,
    fb_xs: &[u64],
    p: u64,
) -> (Vec<(u64, u64, u64)>, u64) {
    let mut ctx = FpCtx::new(p);
    let mut table: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();
    let two = 2 % p;
    let four = 4 % p;

    for &x1 in fb_xs {
        for &x2 in fb_xs {
            // S_3(x1, x2, z) = A z^2 + B z + C
            let dx = ctx.sub(x1, x2);
            let ca = ctx.sqr(dx);
            let sum = ctx.add(x1, x2);
            let prod = ctx.mul(x1, x2);
            let pa_sum = ctx.add(prod, a);
            let t_s = ctx.mul(sum, pa_sum);
            let t_2b = ctx.mul(two, b);
            let inner = ctx.add(t_s, t_2b);
            let two_inner = ctx.mul(two, inner);
            let cb = ctx.neg(two_inner);
            let pa = ctx.sub(prod, a);
            let pa_sq = ctx.sqr(pa);
            let four_b = ctx.mul(four, b);
            let four_b_sum = ctx.mul(four_b, sum);
            let cc = ctx.sub(pa_sq, four_b_sum);
            for z in ctx.solve_quadratic(ca, cb, cc) {
                table.entry(z).or_default().push((x1, x2));
            }
        }
    }

    let s3_q = S3Poly::build(a, b, x_q, &mut ctx);
    let mut sols = BTreeSet::new();
    for &x3 in fb_xs {
        let (ca, cb, cc) = s3_q.coeffs_in_x2(x3, &mut ctx);
        for z in ctx.solve_quadratic(ca, cb, cc) {
            if let Some(pairs) = table.get(&z) {
                for &(x1, x2) in pairs {
                    if s4.eval(x1, x2, x3, &mut ctx) == 0 {
                        sols.insert((x1, x2, x3));
                    }
                }
            }
        }
        // Handle P_1 + (-P_1) = O -> x1 = x2, x3 = xQ
        if x3 == x_q {
            for &x1 in fb_xs {
                if s4.eval(x1, x1, x3, &mut ctx) == 0 {
                    sols.insert((x1, x1, x3));
                }
            }
        }
    }
    // Also check symmetry permutations where x1 == xQ and x2 == x3, etc.
    for &x1 in fb_xs {
        if x1 == x_q {
            for &x2 in fb_xs {
                if s4.eval(x1, x2, x2, &mut ctx) == 0 {
                    sols.insert((x1, x2, x2));
                }
                if s4.eval(x2, x1, x2, &mut ctx) == 0 {
                    sols.insert((x2, x1, x2));
                }
            }
        }
    }
    (sols.into_iter().collect(), ctx.fmuls)
}

pub struct M3ExhaustiveResult {
    pub ordered: Vec<(u64, u64, u64)>,
    pub distinct_triples: Vec<[u64; 3]>,
    pub fmuls: u64,
}

/// Exhaustive B^3 oracle returning both all ordered triples and distinct unordered triples.
pub fn solve_m3_exhaustive(s4: &S4Poly, fb_xs: &[u64], p: u64) -> M3ExhaustiveResult {
    let mut ctx = FpCtx::new(p);
    let mut ordered = Vec::new();
    let mut distinct_set = BTreeSet::new();
    for &x1 in fb_xs {
        for &x2 in fb_xs {
            for &x3 in fb_xs {
                if s4.eval(x1, x2, x3, &mut ctx) == 0 {
                    ordered.push((x1, x2, x3));
                    if x1 != x2 && x2 != x3 && x1 != x3 {
                        let mut arr = [x1, x2, x3];
                        arr.sort_unstable();
                        distinct_set.insert(arr);
                    }
                }
            }
        }
    }
    ordered.sort_unstable();
    ordered.dedup();
    M3ExhaustiveResult {
        ordered,
        distinct_triples: distinct_set.into_iter().collect(),
        fmuls: ctx.fmuls,
    }
}
