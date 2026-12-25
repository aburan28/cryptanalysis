#![forbid(unsafe_code)]

use crate::{
    AffinePoint, CanonicalRelation, PrimeCurve, fp_add, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sub,
};

pub const MAX_VARS: usize = 8;
pub type Monom = [u8; MAX_VARS];

/// Sparse multivariate polynomial over `F_p` in `<= 8` variables, sorted by packed `[u8; 8]`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SparsePoly {
    pub terms: Vec<(Monom, u64)>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TermSpec {
    Var(usize),
    Const(u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GagTopology {
    Chain,
    BalancedTree,
    Monolithic,
    ChainAa,
    MonolithicAa,
}

impl GagTopology {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Chain => "chain",
            Self::BalancedTree => "balanced_tree",
            Self::Monolithic => "monolithic",
            Self::ChainAa => "chain_aa",
            Self::MonolithicAa => "monolithic_aa",
        }
    }

    pub fn base_kind(&self) -> Self {
        match self {
            Self::Chain | Self::ChainAa => Self::Chain,
            Self::BalancedTree => Self::BalancedTree,
            Self::Monolithic | Self::MonolithicAa => Self::Monolithic,
        }
    }

    pub fn is_reversed_aa(&self) -> bool {
        matches!(self, Self::ChainAa | Self::MonolithicAa)
    }
}

/// Complete polynomial system ready for `msolve` or in-process DRL F4 verification.
#[derive(Clone, Debug)]
pub struct PolySystem {
    pub names: Vec<String>,
    pub polys: Vec<SparsePoly>,
    pub p: u64,
    pub m: usize,
    pub outer_var_indices: Vec<usize>,
}

impl PolySystem {
    pub fn render_msolve(&self) -> String {
        let mut out = String::new();
        out.push_str(&self.names.join(","));
        out.push('\n');
        out.push_str(&self.p.to_string());
        out.push('\n');
        for (idx, poly) in self.polys.iter().enumerate() {
            if idx > 0 {
                out.push_str(",\n");
            }
            out.push_str(&poly.format_msolve(&self.names));
        }
        out.push('\n');
        out
    }

    /// Evaluates every polynomial in the system on `vals` (`len == names.len()`), asserting all vanish mod `p`.
    pub fn verify_zero_residuals(&self, vals: &[u64]) -> bool {
        assert_eq!(vals.len(), self.names.len());
        self.polys.iter().all(|f| f.eval(vals, self.p) == 0)
    }
}

impl SparsePoly {
    pub fn zero() -> Self {
        Self { terms: Vec::new() }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let v = c % p;
        if v == 0 {
            Self::zero()
        } else {
            Self { terms: vec![([0u8; MAX_VARS], v)] }
        }
    }

    pub fn var(idx: usize) -> Self {
        assert!(idx < MAX_VARS);
        let mut m = [0u8; MAX_VARS];
        m[idx] = 1;
        Self { terms: vec![(m, 1)] }
    }

    pub fn from_raw(mut raw: Vec<(Monom, u64)>, p: u64) -> Self {
        raw.retain(|(_, c)| *c % p != 0);
        if raw.is_empty() {
            return Self::zero();
        }
        raw.sort_unstable_by_key(|(m, _)| u64::from_be_bytes(*m));
        let mut merged: Vec<(Monom, u64)> = Vec::with_capacity(raw.len());
        for (m, c) in raw {
            let cv = c % p;
            if cv == 0 {
                continue;
            }
            if let Some(last) = merged.last_mut()
                && last.0 == m
            {
                last.1 = fp_add(last.1, cv, p);
                if last.1 == 0 {
                    merged.pop();
                }
                continue;
            }
            merged.push((m, cv));
        }
        Self { terms: merged }
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let mut raw = Vec::with_capacity(self.terms.len() + other.terms.len());
        raw.extend_from_slice(&self.terms);
        raw.extend_from_slice(&other.terms);
        Self::from_raw(raw, p)
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let mut raw = Vec::with_capacity(self.terms.len() + other.terms.len());
        raw.extend_from_slice(&self.terms);
        for &(m, c) in &other.terms {
            raw.push((m, fp_neg(c % p, p)));
        }
        Self::from_raw(raw, p)
    }

    pub fn scale(&self, s: u64, p: u64) -> Self {
        let sv = s % p;
        if sv == 0 || self.terms.is_empty() {
            return Self::zero();
        }
        let mut terms = Vec::with_capacity(self.terms.len());
        for &(m, c) in &self.terms {
            let v = fp_mul(c, sv, p);
            if v != 0 {
                terms.push((m, v));
            }
        }
        Self { terms }
    }

    pub fn mul(&self, other: &Self, p: u64) -> Self {
        if self.terms.is_empty() || other.terms.is_empty() {
            return Self::zero();
        }
        let mut raw = Vec::with_capacity(self.terms.len() * other.terms.len());
        for &(m1, c1) in &self.terms {
            for &(m2, c2) in &other.terms {
                let mut m = [0u8; MAX_VARS];
                for k in 0..MAX_VARS {
                    m[k] = m1[k] + m2[k];
                }
                raw.push((m, fp_mul(c1, c2, p)));
            }
        }
        Self::from_raw(raw, p)
    }

    pub fn eval(&self, vals: &[u64], p: u64) -> u64 {
        let mut acc = 0u64;
        for &(m, c) in &self.terms {
            let mut prod = c % p;
            for (i, &v) in vals.iter().enumerate() {
                let e = m[i];
                if e == 1 {
                    prod = fp_mul(prod, v % p, p);
                } else if e > 1 {
                    prod = fp_mul(prod, fp_pow(v % p, e as u64, p), p);
                }
            }
            acc = fp_add(acc, prod, p);
        }
        acc
    }

    /// Re-indexes variables so old variable `v` moves to `old_to_new[v]`.
    pub fn permute_vars(&self, old_to_new: &[usize], p: u64) -> Self {
        let mut raw = Vec::with_capacity(self.terms.len());
        for &(m, c) in &self.terms {
            let mut nm = [0u8; MAX_VARS];
            for (old_i, &new_i) in old_to_new.iter().enumerate() {
                nm[new_i] = m[old_i];
            }
            raw.push((nm, c));
        }
        Self::from_raw(raw, p)
    }

    pub fn format_msolve(&self, names: &[String]) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for &(m, c) in self.terms.iter().rev() {
            let mut factors = Vec::new();
            for (i, name) in names.iter().enumerate() {
                let e = m[i];
                if e == 1 {
                    factors.push(name.clone());
                } else if e > 1 {
                    factors.push(format!("{name}^{e}"));
                }
            }
            if factors.is_empty() {
                parts.push(c.to_string());
            } else if c == 1 {
                parts.push(factors.join("*"));
            } else {
                parts.push(format!("{c}*{}", factors.join("*")));
            }
        }
        parts.join("+")
    }
}

/// Univariate factor-base membership polynomial `M_B(x_var) = prod_{x in fb_xs} (x_var - x)`.
pub fn membership_poly_sparse(fb_xs: &[u64], var_idx: usize, p: u64) -> SparsePoly {
    let x = SparsePoly::var(var_idx);
    let mut acc = SparsePoly::constant(1, p);
    for &root in fb_xs {
        let factor = x.sub(&SparsePoly::constant(root % p, p), p);
        acc = acc.mul(&factor, p);
    }
    acc
}

fn spec_to_poly(t: TermSpec, p: u64) -> SparsePoly {
    match t {
        TermSpec::Var(i) => SparsePoly::var(i),
        TermSpec::Const(c) => SparsePoly::constant(c, p),
    }
}

/// Quadratic coefficients `[C0, C1, C2]` of `S_3(t1, t2, W) = C2*W^2 + C1*W + C0`.
pub fn s3_quad_coeffs(p: u64, a: u64, b: u64, t1: TermSpec, t2: TermSpec) -> [SparsePoly; 3] {
    let u = spec_to_poly(t1, p);
    let v = spec_to_poly(t2, p);
    let diff = u.sub(&v, p);
    let c2 = diff.mul(&diff, p);

    let sum = u.add(&v, p);
    let prod = u.mul(&v, p);
    let a_c = SparsePoly::constant(a % p, p);
    let b2_c = SparsePoly::constant((2 * b) % p, p);
    let b4_c = SparsePoly::constant((4 * b) % p, p);

    let inner = sum.mul(&prod.add(&a_c, p), p).add(&b2_c, p);
    let c1 = inner.scale(fp_sub(0, 2 % p, p), p);

    let pa = prod.sub(&a_c, p);
    let c0 = pa.mul(&pa, p).sub(&sum.scale((4 * b) % p, p), p);
    let _ = b4_c;
    [c0, c1, c2]
}

/// Exact `S_3(t1, t2, t3)` over `F_p`.
pub fn s3_poly_fp(p: u64, a: u64, b: u64, t1: TermSpec, t2: TermSpec, t3: TermSpec) -> SparsePoly {
    let [c0, c1, c2] = s3_quad_coeffs(p, a, b, t1, t2);
    let w = spec_to_poly(t3, p);
    let w2 = w.mul(&w, p);
    c2.mul(&w2, p).add(&c1.mul(&w, p), p).add(&c0, p)
}

/// Exact `S_4(x1, x2, x3, t4) = Res_{w1}(S_3(x1, x2, w1), S_3(x3, t4, w1))` via `4x4` Sylvester / Bézout.
pub fn s4_poly_fp(
    p: u64,
    a: u64,
    b: u64,
    t1: TermSpec,
    t2: TermSpec,
    t3: TermSpec,
    t4: TermSpec,
) -> SparsePoly {
    let [c1, b1, a1] = s3_quad_coeffs(p, a, b, t1, t2);
    let [c2, b2, a2] = s3_quad_coeffs(p, a, b, t3, t4);
    let m0 = a1.mul(&c2, p).sub(&a2.mul(&c1, p), p);
    let m1 = a1.mul(&b2, p).sub(&a2.mul(&b1, p), p);
    let m2 = b1.mul(&c2, p).sub(&b2.mul(&c1, p), p);
    m0.mul(&m0, p).sub(&m1.mul(&m2, p), p)
}

/// Exact `S_5(x_{ix[0]}, x_{ix[1]}, x_{ix[2]}, x_{ix[3]}, x_r) = Res_{w2}(S_4(x1, x2, x3, w2), S_3(x4, x_r, w2))`
/// computed on a dense `9^4 = 6,561` grid via the exact 15-minor `6x6` Sylvester Laplace expansion
/// (`resDeg4Deg2` proved in `lean/GagContractionTopology.lean`).
pub fn s5_poly_fp(p: u64, a: u64, b: u64, x_r: u64, ix: [usize; 4]) -> SparsePoly {
    // 1. Build S_4(X0, X1, X2, W) in temporary slots (0, 1, 2, 3) and bucket into 5 dense 5x5x5 grids P[0..=4].
    let s4_w = s4_poly_fp(
        p,
        a,
        b,
        TermSpec::Var(0),
        TermSpec::Var(1),
        TermSpec::Var(2),
        TermSpec::Var(3),
    );
    let mut p_grids = [[0u64; 125]; 5];
    for &(m, coeff) in &s4_w.terms {
        let (e0, e1, e2, ew) = (m[0] as usize, m[1] as usize, m[2] as usize, m[3] as usize);
        debug_assert!(e0 <= 4 && e1 <= 4 && e2 <= 4 && ew <= 4);
        p_grids[ew][(e0 * 5 + e1) * 5 + e2] = coeff;
    }

    // Helper: multiply two 5x5x5 dense grids in (x1, x2, x3) into a 9x9x9 dense grid (`729` entries).
    let mul_grid3 = |g1: &[u64; 125], g2: &[u64; 125]| -> [u64; 729] {
        let mut out = [0u64; 729];
        for i0 in 0..5 {
            for i1 in 0..5 {
                for i2 in 0..5 {
                    let v1 = g1[(i0 * 5 + i1) * 5 + i2];
                    if v1 == 0 {
                        continue;
                    }
                    for j0 in 0..5 {
                        for j1 in 0..5 {
                            for j2 in 0..5 {
                                let v2 = g2[(j0 * 5 + j1) * 5 + j2];
                                if v2 != 0 {
                                    let idx = ((i0 + j0) * 9 + (i1 + j1)) * 9 + (i2 + j2);
                                    out[idx] = fp_add(out[idx], fp_mul(v1, v2, p), p);
                                }
                            }
                        }
                    }
                }
            }
        }
        out
    };

    let sub_grid3 = |g1: &[u64; 729], g2: &[u64; 729]| -> [u64; 729] {
        let mut out = [0u64; 729];
        for i in 0..729 {
            out[i] = fp_sub(g1[i], g2[i], p);
        }
        out
    };

    // 15 top 2x2 minors in (x1, x2, x3) matching `resDeg4Deg2`:
    let p4p4 = mul_grid3(&p_grids[4], &p_grids[4]);
    let p3p4 = mul_grid3(&p_grids[3], &p_grids[4]);
    let p2p4 = mul_grid3(&p_grids[2], &p_grids[4]);
    let p1p4 = mul_grid3(&p_grids[1], &p_grids[4]);
    let p0p4 = mul_grid3(&p_grids[0], &p_grids[4]);
    let p3p3 = mul_grid3(&p_grids[3], &p_grids[3]);
    let p2p3 = mul_grid3(&p_grids[2], &p_grids[3]);
    let p1p3 = mul_grid3(&p_grids[1], &p_grids[3]);
    let p0p3 = mul_grid3(&p_grids[0], &p_grids[3]);
    let p2p2 = mul_grid3(&p_grids[2], &p_grids[2]);
    let p1p2 = mul_grid3(&p_grids[1], &p_grids[2]);
    let p0p2 = mul_grid3(&p_grids[0], &p_grids[2]);
    let p1p1 = mul_grid3(&p_grids[1], &p_grids[1]);
    let p0p1 = mul_grid3(&p_grids[0], &p_grids[1]);
    let p0p0 = mul_grid3(&p_grids[0], &p_grids[0]);

    let top_minors: [([u64; 729], bool); 15] = [
        (p4p4, false),
        (p3p4, true),
        (p2p4, false),
        (p1p4, true),
        (p0p4, false),
        (sub_grid3(&p3p3, &p2p4), false),
        (sub_grid3(&p2p3, &p1p4), true),
        (sub_grid3(&p1p3, &p0p4), false),
        (p0p3, true),
        (sub_grid3(&p2p2, &p1p3), false),
        (sub_grid3(&p1p2, &p0p3), true),
        (p0p2, false),
        (sub_grid3(&p1p1, &p0p2), false),
        (p0p1, true),
        (p0p0, false),
    ];

    // 2. Build Q_2(x4), Q_1(x4), Q_0(x4) (each degree <= 2 in x4) for S_3(x4, x_r, w2).
    // S_3(x4, xr, w) = (x4 - xr)^2 w^2 - 2((x4 + xr)(xr*x4 + a) + 2b) w + ((xr*x4 - a)^2 - 4b(x4 + xr))
    let xr = x_r % p;
    let q2 = [fp_sqr(xr, p), fp_neg(fp_mul(2, xr, p), p), 1u64];
    let q1 = [
        fp_neg(fp_mul(2, fp_add(fp_mul(xr, a % p, p), (2 * b) % p, p), p), p),
        fp_neg(fp_mul(2, fp_add(fp_sqr(xr, p), a % p, p), p), p),
        fp_neg(fp_mul(2, xr, p), p),
    ];
    let q0 = [
        fp_sub(fp_sqr(a % p, p), fp_mul((4 * b) % p, xr, p), p),
        fp_neg(fp_add(fp_mul(2, fp_mul(a % p, xr, p), p), (4 * b) % p, p), p),
        fp_sqr(xr, p),
    ];

    let u_mul = |u: &[u64; 9], v: &[u64; 9]| -> [u64; 9] {
        let mut out = [0u64; 9];
        for i in 0..9 {
            if u[i] == 0 {
                continue;
            }
            for j in 0..(9 - i) {
                if v[j] != 0 {
                    out[i + j] = fp_add(out[i + j], fp_mul(u[i], v[j], p), p);
                }
            }
        }
        out
    };
    let u_sub = |u: &[u64; 9], v: &[u64; 9]| -> [u64; 9] {
        let mut out = [0u64; 9];
        for i in 0..9 {
            out[i] = fp_sub(u[i], v[i], p);
        }
        out
    };
    let u_add = |u: &[u64; 9], v: &[u64; 9]| -> [u64; 9] {
        let mut out = [0u64; 9];
        for i in 0..9 {
            out[i] = fp_add(u[i], v[i], p);
        }
        out
    };
    let u_scale = |u: &[u64; 9], s: u64| -> [u64; 9] {
        let mut out = [0u64; 9];
        for i in 0..9 {
            out[i] = fp_mul(u[i], s % p, p);
        }
        out
    };
    let lift3 = |q: &[u64; 3]| -> [u64; 9] { [q[0], q[1], q[2], 0, 0, 0, 0, 0, 0] };

    let q0_9 = lift3(&q0);
    let q1_9 = lift3(&q1);
    let q2_9 = lift3(&q2);

    let q0_2 = u_mul(&q0_9, &q0_9);
    let q0_3 = u_mul(&q0_2, &q0_9);
    let q0_4 = u_mul(&q0_2, &q0_2);
    let q1_2 = u_mul(&q1_9, &q1_9);
    let q1_3 = u_mul(&q1_2, &q1_9);
    let q1_4 = u_mul(&q1_2, &q1_2);
    let q2_2 = u_mul(&q2_9, &q2_9);
    let q2_3 = u_mul(&q2_2, &q2_9);
    let q2_4 = u_mul(&q2_2, &q2_2);

    let bot_minors: [[u64; 9]; 15] = [
        q0_4,
        u_mul(&q0_3, &q1_9),
        u_sub(&u_mul(&q0_2, &q1_2), &u_mul(&q0_3, &q2_9)),
        u_sub(&u_mul(&q0_9, &q1_3), &u_scale(&u_mul(&q0_2, &u_mul(&q1_9, &q2_9)), 2)),
        u_add(
            &u_sub(&q1_4, &u_scale(&u_mul(&q0_9, &u_mul(&q1_2, &q2_9)), 3)),
            &u_mul(&q0_2, &q2_2),
        ),
        u_mul(&q0_3, &q2_9),
        u_mul(&q0_2, &u_mul(&q1_9, &q2_9)),
        u_sub(&u_mul(&q0_9, &u_mul(&q1_2, &q2_9)), &u_mul(&q0_2, &q2_2)),
        u_sub(&u_mul(&q1_3, &q2_9), &u_scale(&u_mul(&q0_9, &u_mul(&q1_9, &q2_2)), 2)),
        u_mul(&q0_2, &q2_2),
        u_mul(&q0_9, &u_mul(&q1_9, &q2_2)),
        u_sub(&u_mul(&q1_2, &q2_2), &u_mul(&q0_9, &q2_3)),
        u_mul(&q0_9, &q2_3),
        u_mul(&q1_9, &q2_3),
        q2_4,
    ];

    // 3. Accumulate the 15 outer products into `9^4 = 6,561` entries.
    let mut full = vec![0u64; 6561];
    for ((top, is_neg), bot) in top_minors.iter().zip(bot_minors.iter()) {
        for (idx3, &tv) in top.iter().enumerate() {
            if tv == 0 {
                continue;
            }
            let base = idx3 * 9;
            for (e3, &bv) in bot.iter().enumerate() {
                if bv == 0 {
                    continue;
                }
                let prod = fp_mul(tv, bv, p);
                full[base + e3] = if *is_neg {
                    fp_sub(full[base + e3], prod, p)
                } else {
                    fp_add(full[base + e3], prod, p)
                };
            }
        }
    }

    let mut raw = Vec::new();
    for e0 in 0..9 {
        for e1 in 0..9 {
            for e2 in 0..9 {
                let base = ((e0 * 9 + e1) * 9 + e2) * 9;
                for e3 in 0..9 {
                    let c = full[base + e3];
                    if c != 0 {
                        let mut m = [0u8; MAX_VARS];
                        m[ix[0]] = e0 as u8;
                        m[ix[1]] = e1 as u8;
                        m[ix[2]] = e2 as u8;
                        m[ix[3]] = e3 as u8;
                        raw.push((m, c));
                    }
                }
            }
        }
    }
    SparsePoly::from_raw(raw, p)
}

/// Builds the prime-field `E(F_p)` GAG system (`m in {3, 4}`) for `topology` with linear separating form `z - sum c_v v`.
pub fn build_prime_gag_system(
    curve: &PrimeCurve,
    fb_xs: &[u64],
    x_r: u64,
    m: usize,
    topology: GagTopology,
    lin_coeffs: &[u64],
) -> PolySystem {
    assert!(m == 3 || m == 4);
    let p = curve.p;
    let base = topology.base_kind();
    let n_wires = if base == GagTopology::Monolithic { 0 } else { m - 2 };
    let nv = m + n_wires + 1;
    assert!(lin_coeffs.len() >= nv - 1);

    // Canonical variable order: x1..xm (0..m), w1..w_{m-2} (m..m+n_wires), z (nv - 1).
    let mut canon_polys = Vec::new();
    for i in 0..m {
        canon_polys.push(membership_poly_sparse(fb_xs, i, p));
    }

    match (m, base) {
        (3, GagTopology::Chain) => {
            canon_polys.push(s3_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(0),
                TermSpec::Var(1),
                TermSpec::Var(3),
            ));
            canon_polys.push(s3_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(3),
                TermSpec::Var(2),
                TermSpec::Const(x_r),
            ));
        }
        (3, GagTopology::BalancedTree) => {
            canon_polys.push(s3_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(1),
                TermSpec::Var(2),
                TermSpec::Var(3),
            ));
            canon_polys.push(s3_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(0),
                TermSpec::Var(3),
                TermSpec::Const(x_r),
            ));
        }
        (3, GagTopology::Monolithic) => {
            canon_polys.push(s4_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(0),
                TermSpec::Var(1),
                TermSpec::Var(2),
                TermSpec::Const(x_r),
            ));
        }
        (4, GagTopology::Chain) => {
            canon_polys.push(s3_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(0),
                TermSpec::Var(1),
                TermSpec::Var(4),
            ));
            canon_polys.push(s3_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(4),
                TermSpec::Var(2),
                TermSpec::Var(5),
            ));
            canon_polys.push(s3_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(5),
                TermSpec::Var(3),
                TermSpec::Const(x_r),
            ));
        }
        (4, GagTopology::BalancedTree) => {
            canon_polys.push(s3_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(0),
                TermSpec::Var(1),
                TermSpec::Var(4),
            ));
            canon_polys.push(s3_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(2),
                TermSpec::Var(3),
                TermSpec::Var(5),
            ));
            canon_polys.push(s3_poly_fp(
                p,
                curve.a,
                curve.b,
                TermSpec::Var(4),
                TermSpec::Var(5),
                TermSpec::Const(x_r),
            ));
        }
        (4, GagTopology::Monolithic) => {
            canon_polys.push(s5_poly_fp(p, curve.a, curve.b, x_r, [0, 1, 2, 3]));
        }
        _ => unreachable!(),
    }

    let (names, polys, outer_var_indices) = if topology.is_reversed_aa() {
        // Permute x1..xm -> xm..x1 and w1..w_k -> w_k..w1; keep z last.
        let mut old_to_new = vec![0usize; nv];
        let mut names = vec![String::new(); nv];
        let mut outer_idx = vec![0usize; m];
        for i in 0..m {
            let new_pos = m - 1 - i;
            old_to_new[i] = new_pos;
            names[new_pos] = format!("x{}", i + 1);
            outer_idx[i] = new_pos;
        }
        for w in 0..n_wires {
            let new_pos = m + (n_wires - 1 - w);
            old_to_new[m + w] = new_pos;
            names[new_pos] = format!("w{}", w + 1);
        }
        old_to_new[nv - 1] = nv - 1;
        names[nv - 1] = "z".to_string();

        let mut permuted: Vec<SparsePoly> =
            canon_polys.into_iter().map(|f| f.permute_vars(&old_to_new, p)).collect();
        permuted.push(build_separating_form(nv, lin_coeffs, p));
        (names, permuted, outer_idx)
    } else {
        let mut names = Vec::with_capacity(nv);
        for i in 0..m {
            names.push(format!("x{}", i + 1));
        }
        for w in 0..n_wires {
            names.push(format!("w{}", w + 1));
        }
        names.push("z".to_string());
        canon_polys.push(build_separating_form(nv, lin_coeffs, p));
        let outer_idx = (0..m).collect();
        (names, canon_polys, outer_idx)
    };

    PolySystem { names, polys, p, m, outer_var_indices }
}

pub fn build_separating_form(nv: usize, lin_coeffs: &[u64], p: u64) -> SparsePoly {
    let mut raw = Vec::with_capacity(nv);
    let mut mz = [0u8; MAX_VARS];
    mz[nv - 1] = 1;
    raw.push((mz, 1u64));
    for (v, &c) in lin_coeffs.iter().take(nv - 1).enumerate() {
        let mut mv = [0u8; MAX_VARS];
        mv[v] = 1;
        let neg_c = fp_neg(c % p, p);
        raw.push((mv, if neg_c == 0 { 1 } else { neg_c }));
    }
    SparsePoly::from_raw(raw, p)
}

/// Lifts a candidate `x_tuple` `(x_1, ..., x_m)` into a canonical sorted signed relation on `E(F_p)`
/// if all `x_i in fb_pts` and some sign vector `s_i in {-1, +1}` satisfies `sum s_i P_i = target`.
pub fn lift_prime_relation(
    curve: &PrimeCurve,
    fb_pts: &[(u64, u64)],
    mut xs: Vec<u64>,
    target: AffinePoint,
) -> Option<CanonicalRelation> {
    xs.sort_unstable();
    let mut pts = Vec::with_capacity(xs.len());
    for &x in &xs {
        let found = fb_pts.iter().copied().find(|&(fx, _)| fx == x)?;
        pts.push(found);
    }
    let m = pts.len();
    for mask in 0..(1usize << m) {
        let mut acc: AffinePoint = None;
        let mut rel = Vec::with_capacity(m);
        for (i, &pt) in pts.iter().enumerate() {
            let neg_bit = (mask >> i) & 1 == 1;
            let sgn = if neg_bit { -1i8 } else { 1i8 };
            let signed_pt = if neg_bit { curve.neg(Some(pt)) } else { Some(pt) };
            acc = curve.add(acc, signed_pt);
            rel.push((pt.0, sgn));
        }
        if acc == target {
            return Some(rel);
        }
    }
    None
}

/// Exact group-law tuple enumerator over `fb_pts` for `m in {3, 4}`, returning all canonical signed relations.
pub fn enumerate_prime_relations_exact(
    curve: &PrimeCurve,
    fb_pts: &[(u64, u64)],
    target: AffinePoint,
    m: usize,
) -> Vec<CanonicalRelation> {
    assert!(m == 3 || m == 4);
    let b_len = fb_pts.len();
    let mut found_x_tuples: Vec<Vec<u64>> = Vec::new();

    if m == 3 {
        for i0 in 0..b_len {
            for s0 in [false, true] {
                let p0 = if s0 { curve.neg(Some(fb_pts[i0])) } else { Some(fb_pts[i0]) };
                for i1 in i0..b_len {
                    for s1 in [false, true] {
                        let p1 = if s1 { curve.neg(Some(fb_pts[i1])) } else { Some(fb_pts[i1]) };
                        let p01 = curve.add(p0, p1);
                        for &pt2 in fb_pts.iter().skip(i1) {
                            for s2 in [false, true] {
                                let p2 = if s2 { curve.neg(Some(pt2)) } else { Some(pt2) };
                                if curve.add(p01, p2) == target {
                                    found_x_tuples.push(vec![fb_pts[i0].0, fb_pts[i1].0, pt2.0]);
                                }
                            }
                        }
                    }
                }
            }
        }
    } else {
        for i0 in 0..b_len {
            for s0 in [false, true] {
                let p0 = if s0 { curve.neg(Some(fb_pts[i0])) } else { Some(fb_pts[i0]) };
                for i1 in i0..b_len {
                    for s1 in [false, true] {
                        let p1 = if s1 { curve.neg(Some(fb_pts[i1])) } else { Some(fb_pts[i1]) };
                        let p01 = curve.add(p0, p1);
                        for i2 in i1..b_len {
                            for s2 in [false, true] {
                                let p2 = if s2 { curve.neg(Some(fb_pts[i2])) } else { Some(fb_pts[i2]) };
                                let p012 = curve.add(p01, p2);
                                for &pt3 in fb_pts.iter().skip(i2) {
                                    for s3 in [false, true] {
                                        let p3 = if s3 { curve.neg(Some(pt3)) } else { Some(pt3) };
                                        if curve.add(p012, p3) == target {
                                            found_x_tuples.push(vec![
                                                fb_pts[i0].0,
                                                fb_pts[i1].0,
                                                fb_pts[i2].0,
                                                pt3.0,
                                            ]);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    for xs in &mut found_x_tuples {
        xs.sort_unstable();
    }
    found_x_tuples.sort();
    found_x_tuples.dedup();

    let mut rels: Vec<CanonicalRelation> = found_x_tuples
        .into_iter()
        .filter_map(|xs| lift_prime_relation(curve, fb_pts, xs, target))
        .collect();
    rels.sort();
    rels.dedup();
    rels
}
