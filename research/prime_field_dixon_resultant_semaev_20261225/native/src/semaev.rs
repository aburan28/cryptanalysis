#![forbid(unsafe_code)]

//! Exact Semaev summation polynomials S_3(x_1, x_2, x_Q), S_4(x_1, x_2, x_3, x_Q),
//! elementary-symmetric S_4_sym(e_1, e_2, e_3, x_Q), and cubic membership remainders
//! r_0, r_1, r_2 from f_B(T) mod (T^3 - e_1 T^2 + e_2 T - e_3).

use crate::fp::FpCtx;
use std::collections::BTreeMap;

/// Bivariate polynomial in (x_1, x_2) of max degree <= 2 in each variable.
#[derive(Clone, Debug)]
pub struct S3Poly {
    /// c[i][j] is coefficient of x_1^i * x_2^j
    pub c: [[u64; 3]; 3],
}

impl S3Poly {
    /// Exact S_3(x_1, x_2, x_Q) for y^2 = x^3 + a x + b over F_p.
    pub fn build(a: u64, b: u64, x_q: u64, ctx: &mut FpCtx) -> Self {
        let xq2 = ctx.sqr(x_q);
        let two = 2 % ctx.p;
        let four = 4 % ctx.p;
        let a2 = ctx.sqr(a);
        let two_xq = ctx.mul(two, x_q);
        let two_xq2 = ctx.mul(two, xq2);
        let two_a = ctx.mul(two, a);
        let two_a_xq = ctx.mul(two_a, x_q);
        let four_b = ctx.mul(four, b);
        let four_b_xq = ctx.mul(four_b, x_q);

        let mut c = [[0u64; 3]; 3];
        // x_1^2 x_2^2
        c[2][2] = 1 % ctx.p;
        // x_1^2 x_2 and x_1 x_2^2: -2 x_Q
        c[2][1] = ctx.neg(two_xq);
        c[1][2] = ctx.neg(two_xq);
        // x_1^2 and x_2^2: x_Q^2
        c[2][0] = xq2;
        c[0][2] = xq2;
        // x_1 x_2: -2 x_Q^2 - 2 a
        c[1][1] = ctx.neg(ctx.add(two_xq2, two_a));
        // x_1 and x_2: -2 a x_Q - 4 b
        let lin = ctx.neg(ctx.add(two_a_xq, four_b));
        c[1][0] = lin;
        c[0][1] = lin;
        // constant: a^2 - 4 b x_Q
        c[0][0] = ctx.sub(a2, four_b_xq);
        Self { c }
    }

    pub fn eval(&self, x1: u64, x2: u64, ctx: &mut FpCtx) -> u64 {
        let p1 = [1u64, x1, ctx.sqr(x1)];
        let p2 = [1u64, x2, ctx.sqr(x2)];
        let mut acc = 0u64;
        for (i, &u) in p1.iter().enumerate() {
            for (j, &v) in p2.iter().enumerate() {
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

    /// Quadratic coefficients (A(x1), B(x1), C(x1)) of S_3(x1, x2, xQ) in x2.
    pub fn coeffs_in_x2(&self, x1: u64, ctx: &mut FpCtx) -> (u64, u64, u64) {
        let x1_sq = ctx.sqr(x1);
        let eval_col = |j: usize, ctx: &mut FpCtx| -> u64 {
            let t2 = ctx.mul(self.c[2][j], x1_sq);
            let t1 = ctx.mul(self.c[1][j], x1);
            ctx.add(ctx.add(t2, t1), self.c[0][j])
        };
        (eval_col(2, ctx), eval_col(1, ctx), eval_col(0, ctx))
    }

    /// Format as expanded polynomial string in `x1, x2` for msolve.
    pub fn format_msolve(&self, v1: &str, v2: &str) -> String {
        let mut terms = Vec::new();
        for i in (0..=2).rev() {
            for j in (0..=2).rev() {
                let coeff = self.c[i][j];
                if coeff == 0 {
                    continue;
                }
                let mut parts = vec![coeff.to_string()];
                if i == 1 {
                    parts.push(v1.to_string());
                } else if i > 1 {
                    parts.push(format!("{}^{}", v1, i));
                }
                if j == 1 {
                    parts.push(v2.to_string());
                } else if j > 1 {
                    parts.push(format!("{}^{}", v2, j));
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

/// Sparse trivariate polynomial over F_p keyed by (d0, d1, d2).
pub type TriPoly = BTreeMap<(usize, usize, usize), u64>;

pub fn tri_add(a: &TriPoly, b: &TriPoly, ctx: &FpCtx) -> TriPoly {
    let mut out = a.clone();
    for (&k, &v) in b {
        let cur = *out.get(&k).unwrap_or(&0);
        let s = ctx.add(cur, v);
        if s == 0 {
            out.remove(&k);
        } else {
            out.insert(k, s);
        }
    }
    out
}

pub fn tri_sub(a: &TriPoly, b: &TriPoly, ctx: &FpCtx) -> TriPoly {
    let mut out = a.clone();
    for (&k, &v) in b {
        let cur = *out.get(&k).unwrap_or(&0);
        let s = ctx.sub(cur, v);
        if s == 0 {
            out.remove(&k);
        } else {
            out.insert(k, s);
        }
    }
    out
}

pub fn tri_mul(a: &TriPoly, b: &TriPoly, ctx: &mut FpCtx) -> TriPoly {
    let mut out = TriPoly::new();
    for (&(i1, j1, k1), &v1) in a {
        for (&(i2, j2, k2), &v2) in b {
            let key = (i1 + i2, j1 + j2, k1 + k2);
            let prod = ctx.mul(v1, v2);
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

pub fn tri_scale(a: &TriPoly, s: u64, ctx: &mut FpCtx) -> TriPoly {
    if s == 0 {
        return TriPoly::new();
    }
    let mut out = TriPoly::new();
    for (&k, &v) in a {
        let nv = ctx.mul(v, s);
        if nv != 0 {
            out.insert(k, nv);
        }
    }
    out
}

pub fn tri_eval(poly: &TriPoly, x0: u64, x1: u64, x2: u64, ctx: &mut FpCtx) -> u64 {
    let mut max0 = 0usize;
    let mut max1 = 0usize;
    let mut max2 = 0usize;
    for &(i, j, k) in poly.keys() {
        max0 = max0.max(i);
        max1 = max1.max(j);
        max2 = max2.max(k);
    }
    let mut p0 = vec![1u64; max0 + 1];
    for t in 1..=max0 {
        p0[t] = ctx.mul(p0[t - 1], x0);
    }
    let mut p1 = vec![1u64; max1 + 1];
    for t in 1..=max1 {
        p1[t] = ctx.mul(p1[t - 1], x1);
    }
    let mut p2 = vec![1u64; max2 + 1];
    for t in 1..=max2 {
        p2[t] = ctx.mul(p2[t - 1], x2);
    }
    let mut acc = 0u64;
    for (&(i, j, k), &c) in poly {
        let t01 = ctx.mul(p0[i], p1[j]);
        let t012 = ctx.mul(t01, p2[k]);
        let term = ctx.mul(c, t012);
        acc = ctx.add(acc, term);
    }
    acc
}

pub fn tri_format_msolve(poly: &TriPoly, v0: &str, v1: &str, v2: &str) -> String {
    let mut terms = Vec::with_capacity(poly.len());
    for (&(i, j, k), &c) in poly.iter().rev() {
        if c == 0 {
            continue;
        }
        let mut parts = vec![c.to_string()];
        if i == 1 {
            parts.push(v0.to_string());
        } else if i > 1 {
            parts.push(format!("{}^{}", v0, i));
        }
        if j == 1 {
            parts.push(v1.to_string());
        } else if j > 1 {
            parts.push(format!("{}^{}", v1, j));
        }
        if k == 1 {
            parts.push(v2.to_string());
        } else if k > 1 {
            parts.push(format!("{}^{}", v2, k));
        }
        terms.push(parts.join("*"));
    }
    if terms.is_empty() {
        "0".to_string()
    } else {
        terms.join(" + ")
    }
}

/// Dense trivariate S_4(x_1, x_2, x_3, x_Q) with degree <= 4 in each variable.
#[derive(Clone, Debug)]
pub struct S4Poly {
    pub c: [[[u64; 5]; 5]; 5],
}

impl S4Poly {
    /// Compute exact S_4(x_1, x_2, x_3, x_Q) = Res_z(S_3(x_1, x_2, z), S_3(x_3, x_Q, z)).
    pub fn build(a: u64, b: u64, x_q: u64, ctx: &mut FpCtx) -> Self {
        let two = 2 % ctx.p;
        let four = 4 % ctx.p;
        let mut a1 = TriPoly::new();
        a1.insert((2, 0, 0), 1);
        a1.insert((1, 1, 0), ctx.neg(two));
        a1.insert((0, 2, 0), 1);

        let two_a = ctx.mul(two, a);
        let four_b = ctx.mul(four, b);
        let mut b1 = TriPoly::new();
        b1.insert((2, 1, 0), ctx.neg(two));
        b1.insert((1, 2, 0), ctx.neg(two));
        b1.insert((1, 0, 0), ctx.neg(two_a));
        b1.insert((0, 1, 0), ctx.neg(two_a));
        b1.insert((0, 0, 0), ctx.neg(four_b));
        b1.retain(|_, v| *v != 0);

        let mut c1 = TriPoly::new();
        c1.insert((2, 2, 0), 1);
        c1.insert((1, 1, 0), ctx.neg(two_a));
        c1.insert((1, 0, 0), ctx.neg(four_b));
        c1.insert((0, 1, 0), ctx.neg(four_b));
        c1.insert((0, 0, 0), ctx.sqr(a));
        c1.retain(|_, v| *v != 0);

        let xq2 = ctx.sqr(x_q);
        let two_xq = ctx.mul(two, x_q);
        let mut a2 = TriPoly::new();
        a2.insert((0, 0, 2), 1);
        a2.insert((0, 0, 1), ctx.neg(two_xq));
        a2.insert((0, 0, 0), xq2);
        a2.retain(|_, v| *v != 0);

        let xq2_a = ctx.add(xq2, a);
        let two_xq2_a = ctx.mul(two, xq2_a);
        let a_xq = ctx.mul(a, x_q);
        let two_b = ctx.mul(two, b);
        let axq_2b = ctx.add(a_xq, two_b);
        let two_axq_2b = ctx.mul(two, axq_2b);
        let mut b2 = TriPoly::new();
        b2.insert((0, 0, 2), ctx.neg(two_xq));
        b2.insert((0, 0, 1), ctx.neg(two_xq2_a));
        b2.insert((0, 0, 0), ctx.neg(two_axq_2b));
        b2.retain(|_, v| *v != 0);

        let two_a_xq = ctx.mul(two_a, x_q);
        let c2_1 = ctx.add(two_a_xq, four_b);
        let a_sq = ctx.sqr(a);
        let four_b_xq = ctx.mul(four_b, x_q);
        let mut c2 = TriPoly::new();
        c2.insert((0, 0, 2), xq2);
        c2.insert((0, 0, 1), ctx.neg(c2_1));
        c2.insert((0, 0, 0), ctx.sub(a_sq, four_b_xq));
        c2.retain(|_, v| *v != 0);

        let t1 = tri_sub(&tri_mul(&a1, &c2, ctx), &tri_mul(&a2, &c1, ctx), ctx);
        let t2 = tri_sub(&tri_mul(&a1, &b2, ctx), &tri_mul(&a2, &b1, ctx), ctx);
        let t3 = tri_sub(&tri_mul(&b1, &c2, ctx), &tri_mul(&b2, &c1, ctx), ctx);
        let s4 = tri_sub(&tri_mul(&t1, &t1, ctx), &tri_mul(&t2, &t3, ctx), ctx);

        let mut c = [[[0u64; 5]; 5]; 5];
        for (&(i, j, k), &v) in &s4 {
            assert!(i <= 4 && j <= 4 && k <= 4, "S4 exponent out of range");
            c[i][j][k] = v;
        }
        Self { c }
    }

    pub fn to_tripoly(&self) -> TriPoly {
        let mut out = TriPoly::new();
        for i in 0..=4 {
            for j in 0..=4 {
                for k in 0..=4 {
                    if self.c[i][j][k] != 0 {
                        out.insert((i, j, k), self.c[i][j][k]);
                    }
                }
            }
        }
        out
    }

    pub fn eval(&self, x1: u64, x2: u64, x3: u64, ctx: &mut FpCtx) -> u64 {
        let mut p1 = [1u64; 5];
        let mut p2 = [1u64; 5];
        let mut p3 = [1u64; 5];
        for t in 1..=4 {
            p1[t] = ctx.mul(p1[t - 1], x1);
            p2[t] = ctx.mul(p2[t - 1], x2);
            p3[t] = ctx.mul(p3[t - 1], x3);
        }
        let mut acc = 0u64;
        for (i, &u) in p1.iter().enumerate() {
            for (j, &v) in p2.iter().enumerate() {
                let uv = ctx.mul(u, v);
                for (k, &w) in p3.iter().enumerate() {
                    let coeff = self.c[i][j][k];
                    if coeff != 0 {
                        let uvw = ctx.mul(uv, w);
                        let term = ctx.mul(coeff, uvw);
                        acc = ctx.add(acc, term);
                    }
                }
            }
        }
        acc
    }

    /// Rewrite symmetric S_4(x_1, x_2, x_3, x_Q) uniquely into elementary symmetric
    /// coordinates (e_1, e_2, e_3) via exact lex leading-monomial reduction.
    pub fn to_symmetric_tripoly(&self, ctx: &mut FpCtx) -> TriPoly {
        let mut e1 = TriPoly::new();
        e1.insert((1, 0, 0), 1);
        e1.insert((0, 1, 0), 1);
        e1.insert((0, 0, 1), 1);

        let mut e2 = TriPoly::new();
        e2.insert((1, 1, 0), 1);
        e2.insert((1, 0, 1), 1);
        e2.insert((0, 1, 1), 1);

        let mut e3 = TriPoly::new();
        e3.insert((1, 1, 1), 1);

        let mut pow_e1 = vec![TriPoly::from([((0, 0, 0), 1)])];
        let mut pow_e2 = vec![TriPoly::from([((0, 0, 0), 1)])];
        let mut pow_e3 = vec![TriPoly::from([((0, 0, 0), 1)])];
        for _ in 0..4 {
            let next1 = tri_mul(pow_e1.last().unwrap(), &e1, ctx);
            let next2 = tri_mul(pow_e2.last().unwrap(), &e2, ctx);
            let next3 = tri_mul(pow_e3.last().unwrap(), &e3, ctx);
            pow_e1.push(next1);
            pow_e2.push(next2);
            pow_e3.push(next3);
        }

        let mut rem = self.to_tripoly();
        let mut sym = TriPoly::new();
        for _ in 0..256 {
            let Some((&(i, j, k), &c)) = rem.iter().next_back() else {
                break;
            };
            assert!(i >= j && j >= k, "S_4 is not symmetric at ({},{},{})", i, j, k);
            let d1 = i - j;
            let d2 = j - k;
            let d3 = k;
            let cur = *sym.get(&(d1, d2, d3)).unwrap_or(&0);
            let ns = ctx.add(cur, c);
            if ns == 0 {
                sym.remove(&(d1, d2, d3));
            } else {
                sym.insert((d1, d2, d3), ns);
            }
            let p12 = tri_mul(&pow_e1[d1], &pow_e2[d2], ctx);
            let p123 = tri_mul(&p12, &pow_e3[d3], ctx);
            let scaled = tri_scale(&p123, c, ctx);
            rem = tri_sub(&rem, &scaled, ctx);
        }
        assert!(rem.is_empty(), "symmetric reduction did not terminate cleanly");
        sym
    }
}

/// Compute [r_0, r_1, r_2] in F_p[e_1, e_2, e_3] where
/// f_B(T) = r_2 T^2 + r_1 T + r_0 (mod T^3 - e_1 T^2 + e_2 T - e_3).
pub fn symmetric_cubic_remainders(f_coeffs: &[u64], ctx: &mut FpCtx) -> [TriPoly; 3] {
    let mut r = [TriPoly::new(), TriPoly::new(), TriPoly::new()];
    let mut cur = [
        TriPoly::from([((0, 0, 0), 1)]),
        TriPoly::new(),
        TriPoly::new(),
    ];

    for &coeff in f_coeffs {
        if coeff != 0 {
            for idx in 0..3 {
                let scaled = tri_scale(&cur[idx], coeff, ctx);
                r[idx] = tri_add(&r[idx], &scaled, ctx);
            }
        }
        // Advance cur *= T mod (T^3 - e1 T^2 + e2 T - e3):
        // (a0, a1, a2) -> (a2 * e3, a0 - a2 * e2, a1 + a2 * e1)
        let mut na0 = TriPoly::new();
        let mut na2_e2_neg = TriPoly::new();
        let mut na2_e1 = TriPoly::new();
        for (&(i, j, k), &v) in &cur[2] {
            na0.insert((i, j, k + 1), v);
            na2_e2_neg.insert((i, j + 1, k), ctx.neg(v));
            na2_e1.insert((i + 1, j, k), v);
        }
        let na1 = tri_add(&cur[0], &na2_e2_neg, ctx);
        let na2 = tri_add(&cur[1], &na2_e1, ctx);
        cur = [na0, na1, na2];
    }
    r
}
