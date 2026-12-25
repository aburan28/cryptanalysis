//! Jet-by-jet `t^1..t^3` linear elimination, isotrivial `(1 + alpha t)` twist,
//! 2D cleared Mobius gauge group `Aut(P^1, 0)`, and exact mod-`p` Jacobian rank profiler.

use crate::fp_poly::{fp_add, fp_inv, fp_mul, fp_neg, fp_pow, fp_sub, CurveFp};

/// Evaluate `6k` raw section residuals `(res_{i,1} .. res_{i,6})` for `10 + 5k` raw unknowns:
/// `surf10 = [a1, a2, a3, a4, b1, b2, b3, b4, b5, b6]`,
/// `raw_secs[i] = [u_{i,1}, u_{i,2}, v_{i,1}, v_{i,2}, v_{i,3}]`.
pub fn eval_raw_6k(curve: &CurveFp, surf10: &[u64; 10], pts: &[(u64, u64)], raw_secs: &[[u64; 5]]) -> Vec<u64> {
    assert_eq!(pts.len(), raw_secs.len());
    let p = curve.p;
    let (a1, a2, a3, a4) = (surf10[0], surf10[1], surf10[2], surf10[3]);
    let (b1, b2, b3, b4, b5, b6) = (surf10[4], surf10[5], surf10[6], surf10[7], surf10[8], surf10[9]);
    let mut out = Vec::with_capacity(6 * pts.len());
    for (&(x, y), sec) in pts.iter().zip(raw_secs.iter()) {
        let (u1, u2, v1, v2, v3) = (sec[0], sec[1], sec[2], sec[3], sec[4]);
        let x2 = fp_mul(x, x, p);
        let cx = fp_add(fp_mul(3 % p, x2, p), curve.a, p);
        let u1_2 = fp_mul(u1, u1, p);
        let u1_3 = fp_mul(u1_2, u1, p);
        let u2_2 = fp_mul(u2, u2, p);
        let u2_3 = fp_mul(u2_2, u2, p);

        let g1 = fp_add(fp_add(fp_mul(cx, u1, p), fp_mul(a1, x, p), p), b1, p);
        let g2 = fp_add(
            fp_add(
                fp_add(fp_mul(cx, u2, p), fp_mul(fp_mul(3 % p, x, p), u1_2, p), p),
                fp_add(fp_mul(a1, u1, p), fp_mul(a2, x, p), p),
                p,
            ),
            b2,
            p,
        );
        let g3 = fp_add(
            fp_add(
                fp_add(u1_3, fp_mul(fp_mul(6 % p, x, p), fp_mul(u1, u2, p), p), p),
                fp_add(fp_mul(a1, u2, p), fp_mul(a2, u1, p), p),
                p,
            ),
            fp_add(fp_mul(a3, x, p), b3, p),
            p,
        );
        let g4 = fp_add(
            fp_add(
                fp_add(fp_mul(fp_mul(3 % p, x, p), u2_2, p), fp_mul(3 % p, fp_mul(u1_2, u2, p), p), p),
                fp_add(fp_mul(a2, u2, p), fp_mul(a3, u1, p), p),
                p,
            ),
            fp_add(fp_mul(a4, x, p), b4, p),
            p,
        );
        let g5 = fp_add(
            fp_add(fp_mul(3 % p, fp_mul(u1, u2_2, p), p), fp_mul(a3, u2, p), p),
            fp_add(fp_mul(a4, u1, p), b5, p),
            p,
        );
        let g6 = fp_add(fp_add(u2_3, fp_mul(a4, u2, p), p), b6, p);

        let two_y = fp_add(y, y, p);
        out.push(fp_sub(fp_mul(two_y, v1, p), g1, p));
        out.push(fp_sub(fp_add(fp_mul(two_y, v2, p), fp_mul(v1, v1, p), p), g2, p));
        out.push(fp_sub(fp_add(fp_mul(two_y, v3, p), fp_mul(2 % p, fp_mul(v1, v2, p), p), p), g3, p));
        out.push(fp_sub(fp_add(fp_mul(v2, v2, p), fp_mul(2 % p, fp_mul(v1, v3, p), p), p), g4, p));
        out.push(fp_sub(fp_mul(2 % p, fp_mul(v2, v3, p), p), g5, p));
        out.push(fp_sub(fp_mul(v3, v3, p), g6, p));
    }
    out
}

/// Closed-form `t^1..t^3` elimination returning `(v1, v2, v3)` for `(x, y)` and `(u1, u2)`.
pub fn eliminate_v123(curve: &CurveFp, surf10: &[u64; 10], x: u64, y: u64, u1: u64, u2: u64) -> [u64; 3] {
    let p = curve.p;
    let (a1, a2, a3) = (surf10[0], surf10[1], surf10[2]);
    let (b1, b2, b3) = (surf10[4], surf10[5], surf10[6]);
    let inv2y = fp_inv(fp_add(y, y, p), p);
    let x2 = fp_mul(x, x, p);
    let cx = fp_add(fp_mul(3 % p, x2, p), curve.a, p);
    let u1_2 = fp_mul(u1, u1, p);
    let u1_3 = fp_mul(u1_2, u1, p);

    let g1 = fp_add(fp_add(fp_mul(cx, u1, p), fp_mul(a1, x, p), p), b1, p);
    let v1 = fp_mul(g1, inv2y, p);
    let g2 = fp_add(
        fp_add(
            fp_add(fp_mul(cx, u2, p), fp_mul(fp_mul(3 % p, x, p), u1_2, p), p),
            fp_add(fp_mul(a1, u1, p), fp_mul(a2, x, p), p),
            p,
        ),
        b2,
        p,
    );
    let v2 = fp_mul(fp_sub(g2, fp_mul(v1, v1, p), p), inv2y, p);
    let g3 = fp_add(
        fp_add(
            fp_add(u1_3, fp_mul(fp_mul(6 % p, x, p), fp_mul(u1, u2, p), p), p),
            fp_add(fp_mul(a1, u2, p), fp_mul(a2, u1, p), p),
            p,
        ),
        fp_add(fp_mul(a3, x, p), b3, p),
        p,
    );
    let v3 = fp_mul(fp_sub(g3, fp_mul(2 % p, fp_mul(v1, v2, p), p), p), inv2y, p);
    [v1, v2, v3]
}

/// Evaluate reduced `(2k + 10) -> 3k` map `(R_{i,4}, R_{i,5}, R_{i,6})_{i=1}^k`.
/// `params` has length `10 + 2k`: `[a1..a4, b1..b6, u_{0,1}, u_{0,2}, ..., u_{k-1,1}, u_{k-1,2}]`.
pub fn eval_reduced_3k(curve: &CurveFp, params: &[u64], pts: &[(u64, u64)]) -> Vec<u64> {
    assert_eq!(params.len(), 10 + 2 * pts.len());
    let mut surf10 = [0u64; 10];
    surf10.copy_from_slice(&params[0..10]);
    let p = curve.p;
    let (a2, a3, a4) = (surf10[1], surf10[2], surf10[3]);
    let (b4, b5, b6) = (surf10[7], surf10[8], surf10[9]);
    let mut out = Vec::with_capacity(3 * pts.len());
    for (i, &(x, y)) in pts.iter().enumerate() {
        let u1 = params[10 + 2 * i];
        let u2 = params[10 + 2 * i + 1];
        let [v1, v2, v3] = eliminate_v123(curve, &surf10, x, y, u1, u2);
        let u1_2 = fp_mul(u1, u1, p);
        let u2_2 = fp_mul(u2, u2, p);
        let u2_3 = fp_mul(u2_2, u2, p);
        let g4 = fp_add(
            fp_add(
                fp_add(fp_mul(fp_mul(3 % p, x, p), u2_2, p), fp_mul(3 % p, fp_mul(u1_2, u2, p), p), p),
                fp_add(fp_mul(a2, u2, p), fp_mul(a3, u1, p), p),
                p,
            ),
            fp_add(fp_mul(a4, x, p), b4, p),
            p,
        );
        let g5 = fp_add(
            fp_add(fp_mul(3 % p, fp_mul(u1, u2_2, p), p), fp_mul(a3, u2, p), p),
            fp_add(fp_mul(a4, u1, p), b5, p),
            p,
        );
        let g6 = fp_add(fp_add(u2_3, fp_mul(a4, u2, p), p), b6, p);
        out.push(fp_sub(fp_add(fp_mul(v2, v2, p), fp_mul(2 % p, fp_mul(v1, v3, p), p), p), g4, p));
        out.push(fp_sub(fp_mul(2 % p, fp_mul(v2, v3, p), p), g5, p));
        out.push(fp_sub(fp_mul(v3, v3, p), g6, p));
    }
    out
}

/// Build `(2k + 10)` reduced parameter vector on the isotrivial twist locus `I(alpha)`:
/// `a(t) = (1 + alpha t)^4 A, b(t) = (1 + alpha t)^6 B, X_i(t) = (1 + alpha t)^2 x_i`.
pub fn build_isotrivial_params(curve: &CurveFp, alpha: u64, pts: &[(u64, u64)]) -> Vec<u64> {
    let p = curve.p;
    let al = alpha % p;
    let binom4 = [4u64, 6, 4, 1];
    let binom6 = [6u64, 15, 20, 15, 6, 1];
    let mut params = Vec::with_capacity(10 + 2 * pts.len());
    for (idx, &c) in binom4.iter().enumerate() {
        let pw = fp_pow(al, (idx + 1) as u64, p);
        params.push(fp_mul(fp_mul(c % p, pw, p), curve.a, p));
    }
    for (idx, &c) in binom6.iter().enumerate() {
        let pw = fp_pow(al, (idx + 1) as u64, p);
        params.push(fp_mul(fp_mul(c % p, pw, p), curve.b, p));
    }
    let al2 = fp_mul(al, al, p);
    for &(x, _) in pts {
        params.push(fp_mul(fp_mul(2 % p, al, p), x, p));
        params.push(fp_mul(al2, x, p));
    }
    params
}

/// Apply 2D cleared Mobius gauge transformation `(lambda, mu)` (`lambda != 0`) to a `(2k + 10)` vector.
pub fn apply_mobius_gauge_reduced(curve: &CurveFp, params: &[u64], pts: &[(u64, u64)], lam: u64, mu: u64) -> Vec<u64> {
    let p = curve.p;
    let lam = lam % p;
    let mu = mu % p;
    assert!(lam != 0);
    let a_old = [curve.a, params[0], params[1], params[2], params[3]];
    let b_old = [curve.b, params[4], params[5], params[6], params[7], params[8], params[9]];

    // tilde_a(t) = sum_{m=0}^4 a_m * (lam*t)^m * (1 + mu*t)^{4-m}
    let mut a_new = [0u64; 5];
    for (m, &am) in a_old.iter().enumerate() {
        let lam_m = fp_pow(lam, m as u64, p);
        let rem_d = 4 - m;
        for j in 0..=rem_d {
            let c = binom(rem_d, j) % p;
            let mu_j = fp_pow(mu, j as u64, p);
            let term = fp_mul(am, fp_mul(lam_m, fp_mul(c, mu_j, p), p), p);
            a_new[m + j] = fp_add(a_new[m + j], term, p);
        }
    }
    let mut b_new = [0u64; 7];
    for (m, &bm) in b_old.iter().enumerate() {
        let lam_m = fp_pow(lam, m as u64, p);
        let rem_d = 6 - m;
        for j in 0..=rem_d {
            let c = binom(rem_d, j) % p;
            let mu_j = fp_pow(mu, j as u64, p);
            let term = fp_mul(bm, fp_mul(lam_m, fp_mul(c, mu_j, p), p), p);
            b_new[m + j] = fp_add(b_new[m + j], term, p);
        }
    }
    let mut out = Vec::with_capacity(params.len());
    out.extend_from_slice(&a_new[1..5]);
    out.extend_from_slice(&b_new[1..7]);
    let mu2 = fp_mul(mu, mu, p);
    let lam2 = fp_mul(lam, lam, p);
    let lam_mu = fp_mul(lam, mu, p);
    for (i, &(x, _)) in pts.iter().enumerate() {
        let u1 = params[10 + 2 * i];
        let u2 = params[10 + 2 * i + 1];
        let nu1 = fp_add(fp_mul(fp_mul(2 % p, mu, p), x, p), fp_mul(lam, u1, p), p);
        let nu2 = fp_add(
            fp_add(fp_mul(mu2, x, p), fp_mul(lam_mu, u1, p), p),
            fp_mul(lam2, u2, p),
            p,
        );
        out.push(nu1);
        out.push(nu2);
    }
    out
}

#[inline]
fn binom(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let mut num = 1u64;
    let mut den = 1u64;
    for i in 0..k {
        num *= (n - i) as u64;
        den *= (i + 1) as u64;
    }
    num / den
}

#[derive(Clone, Copy)]
struct DualFp {
    v: u64,
    d: u64,
}

impl DualFp {
    #[inline]
    fn cst(v: u64) -> Self {
        Self { v, d: 0 }
    }
    #[inline]
    fn add(self, r: Self, p: u64) -> Self {
        Self { v: fp_add(self.v, r.v, p), d: fp_add(self.d, r.d, p) }
    }
    #[inline]
    fn sub(self, r: Self, p: u64) -> Self {
        Self { v: fp_sub(self.v, r.v, p), d: fp_sub(self.d, r.d, p) }
    }
    #[inline]
    fn mul(self, r: Self, p: u64) -> Self {
        Self {
            v: fp_mul(self.v, r.v, p),
            d: fp_add(fp_mul(self.v, r.d, p), fp_mul(self.d, r.v, p), p),
        }
    }
    #[inline]
    fn sc(self, c: u64, p: u64) -> Self {
        Self { v: fp_mul(c, self.v, p), d: fp_mul(c, self.d, p) }
    }
}

/// Exact `(3k) x (2k + 10)` Jacobian matrix `dR` over `F_p` computed via dual numbers `F_p[eps]/(eps^2)`.
pub fn jacobian_reduced_dual(curve: &CurveFp, params: &[u64], pts: &[(u64, u64)]) -> Vec<Vec<u64>> {
    let nvars = params.len();
    let neqs = 3 * pts.len();
    let p = curve.p;
    let mut mat = vec![vec![0u64; nvars]; neqs];

    for (col, _) in params.iter().enumerate() {
        let dp: Vec<DualFp> = (0..nvars)
            .map(|m| DualFp { v: params[m], d: u64::from(m == col) })
            .collect();
        let (a1, a2, a3, a4) = (dp[0], dp[1], dp[2], dp[3]);
        let (b1, b2, b3, b4, b5, b6) = (dp[4], dp[5], dp[6], dp[7], dp[8], dp[9]);

        for (idx, &(x, y)) in pts.iter().enumerate() {
            let u1 = dp[10 + 2 * idx];
            let u2 = dp[10 + 2 * idx + 1];
            let inv2y = fp_inv(fp_add(y, y, p), p);
            let cx = fp_add(fp_mul(3 % p, fp_mul(x, x, p), p), curve.a, p);
            let u1_2 = u1.mul(u1, p);
            let u1_3 = u1_2.mul(u1, p);
            let u2_2 = u2.mul(u2, p);
            let u2_3 = u2_2.mul(u2, p);

            let g1 = u1.sc(cx, p).add(a1.sc(x, p), p).add(b1, p);
            let v1 = g1.sc(inv2y, p);

            let g2 = u2
                .sc(cx, p)
                .add(u1_2.sc(fp_mul(3 % p, x, p), p), p)
                .add(a1.mul(u1, p), p)
                .add(a2.sc(x, p), p)
                .add(b2, p);
            let v2 = g2.sub(v1.mul(v1, p), p).sc(inv2y, p);

            let g3 = u1_3
                .add(u1.mul(u2, p).sc(fp_mul(6 % p, x, p), p), p)
                .add(a1.mul(u2, p), p)
                .add(a2.mul(u1, p), p)
                .add(a3.sc(x, p), p)
                .add(b3, p);
            let v3 = g3.sub(v1.mul(v2, p).sc(2 % p, p), p).sc(inv2y, p);

            let g4 = u2_2
                .sc(fp_mul(3 % p, x, p), p)
                .add(u1_2.mul(u2, p).sc(3 % p, p), p)
                .add(a2.mul(u2, p), p)
                .add(a3.mul(u1, p), p)
                .add(a4.sc(x, p), p)
                .add(b4, p);
            let g5 = u1
                .mul(u2_2, p)
                .sc(3 % p, p)
                .add(a3.mul(u2, p), p)
                .add(a4.mul(u1, p), p)
                .add(b5, p);
            let g6 = u2_3.add(a4.mul(u2, p), p).add(b6, p);

            let r4 = v2.mul(v2, p).add(v1.mul(v3, p).sc(2 % p, p), p).sub(g4, p);
            let r5 = v2.mul(v3, p).sc(2 % p, p).sub(g5, p);
            let r6 = v3.mul(v3, p).sub(g6, p);

            let _ = DualFp::cst(0);
            mat[3 * idx][col] = r4.d;
            mat[3 * idx + 1][col] = r5.d;
            mat[3 * idx + 2][col] = r6.d;
        }
    }
    mat
}

/// Independent exact degree-6 univariate Vandermonde interpolation Jacobian cross-checker (`p >= 11`).
pub fn jacobian_reduced_vandermonde(curve: &CurveFp, params: &[u64], pts: &[(u64, u64)]) -> Vec<Vec<u64>> {
    let p = curve.p;
    assert!(p >= 11);
    let mut aug = vec![vec![0u64; 14]; 7];
    for (r, row) in aug.iter_mut().enumerate() {
        for (c, cell) in row.iter_mut().enumerate().take(7) {
            *cell = fp_pow(r as u64, c as u64, p);
        }
        row[7 + r] = 1;
    }
    for col in 0..7 {
        let piv = (col..7).find(|&i| aug[i][col] != 0).unwrap();
        aug.swap(col, piv);
        let iv = fp_inv(aug[col][col], p);
        for v in &mut aug[col] {
            *v = fp_mul(*v, iv, p);
        }
        for i in 0..7 {
            if i != col && aug[i][col] != 0 {
                let f = aug[i][col];
                let piv_row = aug[col].clone();
                for (c, &pv) in piv_row.iter().enumerate() {
                    aug[i][c] = fp_sub(aug[i][c], fp_mul(f, pv, p), p);
                }
            }
        }
    }
    let weights_t1: Vec<u64> = (0..7).map(|j| aug[1][7 + j]).collect();

    let nvars = params.len();
    let neqs = 3 * pts.len();
    let mut mat = vec![vec![0u64; nvars]; neqs];
    for j in 0..nvars {
        let mut evals = Vec::with_capacity(7);
        for t in 0..7u64 {
            let mut pt = params.to_vec();
            pt[j] = fp_add(pt[j], t, p);
            evals.push(eval_reduced_3k(curve, &pt, pts));
        }
        for row in 0..neqs {
            let mut acc = 0u64;
            for t in 0..7 {
                acc = fp_add(acc, fp_mul(weights_t1[t], evals[t][row], p), p);
            }
            mat[row][j] = acc;
        }
    }
    mat
}

/// Exact row-reduced echelon rank over `F_p` (optionally restricting to a subset of columns).
pub fn rref_rank_mod_p(mat: &[Vec<u64>], active_cols: Option<&[usize]>, p: u64) -> usize {
    if mat.is_empty() {
        return 0;
    }
    let nrows = mat.len();
    let cols: Vec<usize> = match active_cols {
        Some(ac) => ac.to_vec(),
        None => (0..mat[0].len()).collect(),
    };
    let ncols = cols.len();
    let mut m: Vec<Vec<u64>> = mat
        .iter()
        .map(|row| cols.iter().map(|&c| row[c] % p).collect())
        .collect();

    let mut r = 0usize;
    for col in 0..ncols {
        if r >= nrows {
            break;
        }
        let Some(piv) = (r..nrows).find(|&i| m[i][col] != 0) else {
            continue;
        };
        m.swap(r, piv);
        let iv = fp_inv(m[r][col], p);
        for v in &mut m[r] {
            *v = fp_mul(*v, iv, p);
        }
        let piv_row = m[r].clone();
        for (i, row) in m.iter_mut().enumerate() {
            if i != r && row[col] != 0 {
                let f = row[col];
                for c in col..ncols {
                    row[c] = fp_sub(row[c], fp_mul(f, piv_row[c], p), p);
                }
            }
        }
        r += 1;
    }
    r
}

/// Helper checking `fp_neg` usage in first-order isotrivial differential formula.
pub fn expected_isotrivial_row_diff(x: u64, da4: u64, db4: u64, db5: u64, db6: u64, p: u64) -> [u64; 3] {
    [
        fp_neg(fp_add(fp_mul(x, da4, p), db4, p), p),
        fp_neg(db5, p),
        fp_neg(db6, p),
    ]
}
