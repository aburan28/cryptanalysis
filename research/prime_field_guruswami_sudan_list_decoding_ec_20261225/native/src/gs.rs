//! Exact Berlekamp-Welch unique decoder, Sudan (m=1) & Guruswami-Sudan (m=2)
//! bivariate Hasse-derivative interpolation, and Roth-Ruckenstein (2000) factorization.

#[cfg(test)]
use crate::field::mul_mod;
use crate::field::{
    add_mod, mul_mod_counted, poly_div_rem, poly_eval, poly_roots_fp, poly_trim,
    rref_nullspace, sub_mod, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct GsParams {
    pub weighted_deg: usize,
    pub num_monomials: usize,
    pub num_constraints: usize,
    pub max_y_deg: usize,
    pub tau_min: usize,
    pub t_max: usize,
}

pub fn num_monomials_weighted(d: usize, weight_y: usize) -> usize {
    let max_j = d / weight_y;
    let mut total = 0usize;
    for j in 0..=max_j {
        total += (d - weight_y * j) + 1;
    }
    total
}

pub fn gs_params(n: usize, k: usize, m: usize) -> GsParams {
    assert!(k >= 2 && m >= 1);
    let weight_y = k - 1;
    let num_constraints = n * m * (m + 1) / 2;
    let mut d = 1usize;
    while num_monomials_weighted(d, weight_y) <= num_constraints {
        d += 1;
    }
    let num_monomials = num_monomials_weighted(d, weight_y);
    let max_y_deg = d / weight_y;
    let tau_min = (d / m) + 1;
    let t_max = n.saturating_sub(tau_min);
    GsParams {
        weighted_deg: d,
        num_monomials,
        num_constraints,
        max_y_deg,
        tau_min,
        t_max,
    }
}

pub fn monomial_list(d: usize, weight_y: usize) -> Vec<(usize, usize)> {
    let max_j = d / weight_y;
    let mut mons = Vec::new();
    for j in 0..=max_j {
        let max_i = d - weight_y * j;
        for i in 0..=max_i {
            mons.push((i, j));
        }
    }
    mons
}

fn binomial_table(max_n: usize, p: u64) -> Vec<Vec<u64>> {
    let mut c = vec![vec![0u64; max_n + 1]; max_n + 1];
    for i in 0..=max_n {
        c[i][0] = 1;
        c[i][i] = 1;
        for j in 1..i {
            c[i][j] = add_mod(c[i - 1][j - 1], c[i - 1][j], p);
        }
    }
    c
}

/// Bivariate polynomial Q(x, y) = sum_j cols[j](x) * y^j
#[derive(Clone, Debug)]
pub struct BivPoly {
    /// `by_y[j]` is a univariate polynomial in x (coefficient of y^j).
    pub by_y: Vec<Vec<u64>>,
}

impl BivPoly {
    pub fn from_monomial_vec(mons: &[(usize, usize)], coeffs: &[u64]) -> Self {
        let max_j = mons.iter().map(|&(_, j)| j).max().unwrap_or(0);
        let mut by_y = vec![Vec::new(); max_j + 1];
        for (&(i, j), &c) in mons.iter().zip(coeffs.iter()) {
            if c == 0 {
                continue;
            }
            if by_y[j].len() <= i {
                by_y[j].resize(i + 1, 0);
            }
            by_y[j][i] = c;
        }
        let mut out = Self { by_y };
        out.trim();
        out
    }

    pub fn trim(&mut self) {
        for row in &mut self.by_y {
            poly_trim(row);
        }
        while let Some(last) = self.by_y.last() {
            if last.is_empty() {
                self.by_y.pop();
            } else {
                break;
            }
        }
    }

    pub fn is_zero(&self) -> bool {
        self.by_y.is_empty()
    }

    /// Strips maximal power x^r dividing Q(x, y), returning Q_tilde(x, y) = Q(x, y) / x^r.
    pub fn strip_x_factor(&self) -> Self {
        let mut min_x = usize::MAX;
        for row in &self.by_y {
            for (i, &c) in row.iter().enumerate() {
                if c != 0 {
                    if i < min_x {
                        min_x = i;
                    }
                    break;
                }
            }
        }
        if min_x == usize::MAX || min_x == 0 {
            return self.clone();
        }
        let mut by_y = Vec::with_capacity(self.by_y.len());
        for row in &self.by_y {
            if row.len() <= min_x {
                by_y.push(Vec::new());
            } else {
                by_y.push(row[min_x..].to_vec());
            }
        }
        let mut out = Self { by_y };
        out.trim();
        out
    }

    /// Returns univariate polynomial Q(0, y) in F_p[y].
    pub fn eval_x_zero(&self) -> Vec<u64> {
        let mut g = Vec::with_capacity(self.by_y.len());
        for row in &self.by_y {
            g.push(if row.is_empty() { 0 } else { row[0] });
        }
        poly_trim(&mut g);
        g
    }

    /// Computes Q_next(x, y_new) = Q(x, alpha + x * y_new) exactly.
    pub fn shift_y(&self, alpha: u64, binom: &[Vec<u64>], p: u64, ops: &mut u64) -> Self {
        let max_j = self.by_y.len().saturating_sub(1);
        let mut alpha_pow = vec![1u64; max_j + 1];
        for j in 1..=max_j {
            alpha_pow[j] = mul_mod_counted(alpha_pow[j - 1], alpha, p, ops);
        }
        let mut next_by_y: Vec<Vec<u64>> = vec![Vec::new(); max_j + 1];
        for (j, row) in self.by_y.iter().enumerate() {
            if row.is_empty() {
                continue;
            }
            for u in 0..=j {
                // coefficient of (x * y_new)^u in (alpha + x * y_new)^j is C(j, u) * alpha^{j - u}
                let mult = mul_mod_counted(binom[j][u], alpha_pow[j - u], p, ops);
                if mult == 0 {
                    continue;
                }
                let target_len = row.len() + u;
                if next_by_y[u].len() < target_len {
                    next_by_y[u].resize(target_len, 0);
                }
                for (i, &c) in row.iter().enumerate() {
                    if c != 0 {
                        let term = mul_mod_counted(c, mult, p, ops);
                        next_by_y[u][i + u] = add_mod(next_by_y[u][i + u], term, p);
                    }
                }
            }
        }
        let mut out = Self { by_y: next_by_y };
        out.trim();
        out
    }

    /// Evaluates Q(x, f(x)) == 0 identically (checked via exact polynomial evaluation at deg+1 points,
    /// or exact symbolic univariate substitution). Here we do exact symbolic univariate composition!
    pub fn vanishes_on_poly(&self, f: &[u64], p: u64, ops: &mut u64) -> bool {
        // Compute R(x) = sum_j by_y[j](x) * f(x)^j
        let mut f_pow = vec![1u64];
        let mut acc: Vec<u64> = Vec::new();
        for (j, row) in self.by_y.iter().enumerate() {
            if j > 0 {
                f_pow = crate::field::poly_mul(&f_pow, f, p, ops);
            }
            if !row.is_empty() {
                let term = crate::field::poly_mul(row, &f_pow, p, ops);
                acc = crate::field::poly_add(&acc, &term, p);
            }
        }
        acc.is_empty()
    }

    /// Evaluates Hasse derivative Q^{[a, b]}(x0, y0) mod p.
    #[cfg(test)]
    pub fn eval_hasse(&self, x0: u64, y0: u64, a: usize, b: usize, p: u64) -> u64 {
        let max_j = self.by_y.len().saturating_sub(1);
        let max_i = self
            .by_y
            .iter()
            .map(|r| r.len().saturating_sub(1))
            .max()
            .unwrap_or(0);
        let max_deg = max_i.max(max_j).max(a).max(b);
        let binom = binomial_table(max_deg, p);
        let mut xp = vec![1u64; max_i + 1];
        for i in 1..=max_i {
            xp[i] = mul_mod(xp[i - 1], x0, p);
        }
        let mut yp = vec![1u64; max_j + 1];
        for j in 1..=max_j {
            yp[j] = mul_mod(yp[j - 1], y0, p);
        }
        let mut sum = 0u64;
        for (j, row) in self.by_y.iter().enumerate() {
            if j < b {
                continue;
            }
            let cj = mul_mod(binom[j][b], yp[j - b], p);
            for (i, &coeff) in row.iter().enumerate() {
                if i < a || coeff == 0 {
                    continue;
                }
                let ci = mul_mod(binom[i][a], xp[i - a], p);
                let term = mul_mod(coeff, mul_mod(ci, cj, p), p);
                sum = add_mod(sum, term, p);
            }
        }
        sum
    }
}

#[derive(Clone, Debug)]
pub struct GsDecodeResult {
    pub tau_min: usize,
    pub t_max: usize,
    pub all_roots: Vec<Vec<u64>>,
    pub filtered_list: Vec<Vec<u64>>,
    pub field_ops: u64,
    pub max_agreement_any_root: usize,
}

struct RrCtx<'a> {
    q_orig: &'a BivPoly,
    k: usize,
    binom: &'a [Vec<u64>],
    p: u64,
    rng: &'a mut SplitMix64,
    ops: &'a mut u64,
    out: &'a mut Vec<Vec<u64>>,
}

fn rr_recurse(ctx: &mut RrCtx<'_>, q_cur: &BivPoly, idx: usize, current: &mut Vec<u64>) {
    if q_cur.is_zero() {
        return;
    }
    let q_tilde = q_cur.strip_x_factor();
    let g_y = q_tilde.eval_x_zero();
    if g_y.len() <= 1 {
        return;
    }
    let roots = poly_roots_fp(&g_y, ctx.p, ctx.rng, ctx.ops);
    for alpha in roots {
        current[idx] = alpha;
        if idx + 1 == ctx.k {
            let mut cand = current.clone();
            poly_trim(&mut cand);
            if ctx.q_orig.vanishes_on_poly(&cand, ctx.p, ctx.ops) {
                ctx.out.push(cand);
            }
        } else {
            let q_next = q_tilde.shift_y(alpha, ctx.binom, ctx.p, ctx.ops);
            rr_recurse(ctx, &q_next, idx + 1, current);
        }
    }
}

/// Exact Sudan (m=1) or Guruswami-Sudan (m>=2) list decoder over F_p.
pub fn guruswami_sudan_decode(
    points: &[(u64, u64)],
    k: usize,
    m: usize,
    tau_filter: usize,
    p: u64,
    rng: &mut SplitMix64,
) -> GsDecodeResult {
    let n = points.len();
    let params = gs_params(n, k, m);
    let mons = monomial_list(params.weighted_deg, k - 1);
    debug_assert_eq!(mons.len(), params.num_monomials);
    let mut ops = 0u64;

    let max_deg = params.weighted_deg.max(params.max_y_deg).max(m);
    let binom = binomial_table(max_deg, p);

    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(params.num_constraints);
    for &(x0, y0) in points {
        let mut xp = vec![1u64; params.weighted_deg + 1];
        for i in 1..=params.weighted_deg {
            xp[i] = mul_mod_counted(xp[i - 1], x0, p, &mut ops);
        }
        let mut yp = vec![1u64; params.max_y_deg + 1];
        for j in 1..=params.max_y_deg {
            yp[j] = mul_mod_counted(yp[j - 1], y0, p, &mut ops);
        }
        for a in 0..m {
            for b in 0..(m - a) {
                let mut row = vec![0u64; params.num_monomials];
                for (col, &(i, j)) in mons.iter().enumerate() {
                    if i >= a && j >= b {
                        let c_ab = mul_mod_counted(binom[i][a], binom[j][b], p, &mut ops);
                        let xy = mul_mod_counted(xp[i - a], yp[j - b], p, &mut ops);
                        row[col] = mul_mod_counted(c_ab, xy, p, &mut ops);
                    }
                }
                mat.push(row);
            }
        }
    }

    let (_rank, nullspace) = rref_nullspace(&mat, params.num_monomials, p, &mut ops);
    assert!(
        !nullspace.is_empty(),
        "N_mon > constraints guarantees a nonzero nullspace vector"
    );
    let q_poly = BivPoly::from_monomial_vec(&mons, &nullspace[0]);
    assert!(!q_poly.is_zero());

    let mut current = vec![0u64; k];
    let mut all_roots = Vec::new();
    {
        let mut ctx = RrCtx {
            q_orig: &q_poly,
            k,
            binom: &binom,
            p,
            rng,
            ops: &mut ops,
            out: &mut all_roots,
        };
        rr_recurse(&mut ctx, &q_poly, 0, &mut current);
    }
    all_roots.sort();
    all_roots.dedup();

    let mut filtered_list = Vec::new();
    let mut max_agreement_any_root = 0usize;
    for f in &all_roots {
        let mut agree = 0usize;
        for &(xi, yi) in points {
            if poly_eval(f, xi, p) == yi {
                agree += 1;
            }
        }
        if agree > max_agreement_any_root {
            max_agreement_any_root = agree;
        }
        if agree >= tau_filter {
            filtered_list.push(f.clone());
        }
    }

    GsDecodeResult {
        tau_min: params.tau_min,
        t_max: params.t_max,
        all_roots,
        filtered_list,
        field_ops: ops,
        max_agreement_any_root,
    }
}

/// Exact Berlekamp-Welch (1986) unique decoder over F_p.
pub fn berlekamp_welch_decode(
    points: &[(u64, u64)],
    k: usize,
    p: u64,
) -> (Option<Vec<u64>>, u64) {
    let n = points.len();
    let e = (n - k) / 2;
    let deg_e = e;
    let deg_n = e + k - 1;
    let cols_e = deg_e + 1;
    let cols_n = deg_n + 1;
    let total_cols = cols_e + cols_n;
    let mut ops = 0u64;

    let mut mat = Vec::with_capacity(n);
    for &(xi, yi) in points {
        let mut row = vec![0u64; total_cols];
        let mut xp = 1u64;
        for c in 0..cols_n {
            // + N(x_i)
            row[cols_e + c] = xp;
            if c < cols_e {
                // - y_i * E(x_i)
                let yx = mul_mod_counted(yi, xp, p, &mut ops);
                row[c] = sub_mod(0, yx, p);
            }
            xp = mul_mod_counted(xp, xi, p, &mut ops);
        }
        mat.push(row);
    }

    let (_rank, nullspace) = rref_nullspace(&mat, total_cols, p, &mut ops);
    for v in &nullspace {
        let mut e_poly = v[0..cols_e].to_vec();
        let mut n_poly = v[cols_e..total_cols].to_vec();
        poly_trim(&mut e_poly);
        poly_trim(&mut n_poly);
        if e_poly.is_empty() {
            continue;
        }
        let (quot, rem) = poly_div_rem(&n_poly, &e_poly, p, &mut ops);
        if rem.is_empty() && quot.len() <= k {
            let mut agree = 0usize;
            for &(xi, yi) in points {
                if poly_eval(&quot, xi, p) == yi {
                    agree += 1;
                }
            }
            if agree >= n - e {
                return (Some(quot), ops);
            }
        }
    }
    (None, ops)
}
