#![forbid(unsafe_code)]

use crate::field::{fp_add, fp_inv, fp_mul, fp_neg, fp_sub, Fp2Ctx, Fp3, Fp3Ctx, OpCounter};
use std::collections::BTreeMap;
use std::fs;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

/// Exact sparse multivariate polynomial over F_p in `nvars` variables.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MPoly {
    pub p: u64,
    pub nvars: usize,
    pub terms: BTreeMap<Vec<u8>, u64>,
}

impl MPoly {
    pub fn zero(p: u64, nvars: usize) -> Self {
        Self {
            p,
            nvars,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(c: u64, p: u64, nvars: usize) -> Self {
        let mut terms = BTreeMap::new();
        let c = c % p;
        if c != 0 {
            terms.insert(vec![0u8; nvars], c);
        }
        Self { p, nvars, terms }
    }

    pub fn var(idx: usize, p: u64, nvars: usize) -> Self {
        let mut m = vec![0u8; nvars];
        m[idx] = 1;
        let mut terms = BTreeMap::new();
        terms.insert(m, 1);
        Self { p, nvars, terms }
    }

    pub fn add(&self, other: &Self) -> Self {
        let mut terms = self.terms.clone();
        for (m, &c) in &other.terms {
            let e = terms.entry(m.clone()).or_insert(0);
            *e = fp_add(*e, c, self.p);
            if *e == 0 {
                terms.remove(m);
            }
        }
        Self {
            p: self.p,
            nvars: self.nvars,
            terms,
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        let mut terms = self.terms.clone();
        for (m, &c) in &other.terms {
            let e = terms.entry(m.clone()).or_insert(0);
            *e = fp_sub(*e, c, self.p);
            if *e == 0 {
                terms.remove(m);
            }
        }
        Self {
            p: self.p,
            nvars: self.nvars,
            terms,
        }
    }

    pub fn scale(&self, k: u64) -> Self {
        let k = k % self.p;
        if k == 0 {
            return Self::zero(self.p, self.nvars);
        }
        let mut terms = BTreeMap::new();
        for (m, &c) in &self.terms {
            let nc = fp_mul(c, k, self.p);
            if nc != 0 {
                terms.insert(m.clone(), nc);
            }
        }
        Self {
            p: self.p,
            nvars: self.nvars,
            terms,
        }
    }

    pub fn mul(&self, other: &Self) -> Self {
        let mut terms: BTreeMap<Vec<u8>, u64> = BTreeMap::new();
        for (m1, &c1) in &self.terms {
            for (m2, &c2) in &other.terms {
                let mut m = vec![0u8; self.nvars];
                for i in 0..self.nvars {
                    m[i] = m1[i] + m2[i];
                }
                let prod = fp_mul(c1, c2, self.p);
                let e = terms.entry(m).or_insert(0);
                *e = fp_add(*e, prod, self.p);
            }
        }
        terms.retain(|_, v| *v != 0);
        Self {
            p: self.p,
            nvars: self.nvars,
            terms,
        }
    }

    pub fn total_degree(&self) -> usize {
        self.terms
            .keys()
            .map(|m| m.iter().map(|&e| e as usize).sum())
            .max()
            .unwrap_or(0)
    }

    pub fn eval(&self, vals: &[u64]) -> u64 {
        let mut acc = 0u64;
        for (m, &c) in &self.terms {
            let mut term = c;
            for (i, &e) in m.iter().enumerate() {
                for _ in 0..e {
                    term = fp_mul(term, vals[i], self.p);
                }
            }
            acc = fp_add(acc, term, self.p);
        }
        acc
    }

    pub fn format_msolve(&self, names: &[&str]) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for (m, &c) in self.terms.iter().rev() {
            let mut facs = vec![c.to_string()];
            for (i, &e) in m.iter().enumerate() {
                if e == 1 {
                    facs.push(names[i].to_string());
                } else if e > 1 {
                    facs.push(format!("{}^{}", names[i], e));
                }
            }
            parts.push(facs.join("*"));
        }
        parts.join(" + ")
    }
}

/// Build monic univariate factor-base polynomial prod_{r in roots} (var - r).
pub fn fb_vanishing_poly(var_idx: usize, roots: &[u64], p: u64, nvars: usize) -> MPoly {
    let v = MPoly::var(var_idx, p, nvars);
    let mut acc = MPoly::constant(1, p, nvars);
    for &r in roots {
        acc = acc.mul(&v.sub(&MPoly::constant(r, p, nvars)));
    }
    acc
}

/// Direct S_3(x1, x2, x3) over F_p for y^2 = x^3 + a*x + b.
pub fn s3_fp(x1: &MPoly, x2: &MPoly, x3: &MPoly, a: u64, b: u64) -> MPoly {
    let p = x1.p;
    let nv = x1.nvars;
    let dx = x1.sub(x2);
    let sx = x1.add(x2);
    let px = x1.mul(x2);
    let ca = MPoly::constant(a, p, nv);
    let cb2 = MPoly::constant(fp_mul(2, b, p), p, nv);
    let t1 = dx.mul(&dx).mul(&x3.mul(x3));
    let t2 = sx.mul(&px.add(&ca)).add(&cb2).mul(x3).scale(2);
    let pxa = px.sub(&ca);
    let t3 = pxa.mul(&pxa).sub(&sx.scale(fp_mul(4, b, p)));
    t1.sub(&t2).add(&t3)
}

type PolyFp2 = [MPoly; 2];

fn p2_add(a: &PolyFp2, b: &PolyFp2) -> PolyFp2 {
    [a[0].add(&b[0]), a[1].add(&b[1])]
}

fn p2_sub(a: &PolyFp2, b: &PolyFp2) -> PolyFp2 {
    [a[0].sub(&b[0]), a[1].sub(&b[1])]
}

fn p2_mul(a: &PolyFp2, b: &PolyFp2, d: u64) -> PolyFp2 {
    let c0 = a[0].mul(&b[0]).add(&a[1].mul(&b[1]).scale(d));
    let c1 = a[0].mul(&b[1]).add(&a[1].mul(&b[0]));
    [c0, c1]
}

fn p2_const(val: u64, p: u64, nvars: usize) -> PolyFp2 {
    [MPoly::constant(val, p, nvars), MPoly::zero(p, nvars)]
}

/// Weil-descended S_3(x1, x2, x3) over F_{p^2} = F_p[u]/(u^2 - d), returning [G0, G1].
pub fn s3_fp2_weil(
    x1: &PolyFp2,
    x2: &PolyFp2,
    x3: &PolyFp2,
    a: u64,
    b: u64,
    fp2: &Fp2Ctx,
) -> PolyFp2 {
    let p = fp2.p;
    let d = fp2.d;
    let nv = x1[0].nvars;
    let dx = p2_sub(x1, x2);
    let sx = p2_add(x1, x2);
    let px = p2_mul(x1, x2, d);
    let ca = p2_const(a, p, nv);
    let cb2 = p2_const(fp_mul(2, b, p), p, nv);
    let c2 = p2_const(2 % p, p, nv);
    let c4b = p2_const(fp_mul(4, b, p), p, nv);

    let t1 = p2_mul(&p2_mul(&dx, &dx, d), &p2_mul(x3, x3, d), d);
    let mid = p2_add(&p2_mul(&sx, &p2_add(&px, &ca), d), &cb2);
    let t2 = p2_mul(&c2, &p2_mul(&mid, x3, d), d);
    let pxa = p2_sub(&px, &ca);
    let t3 = p2_sub(&p2_mul(&pxa, &pxa, d), &p2_mul(&c4b, &sx, d));
    p2_add(&p2_sub(&t1, &t2), &t3)
}

type PolyFp3 = [MPoly; 3];

fn p3_add(a: &PolyFp3, b: &PolyFp3) -> PolyFp3 {
    [a[0].add(&b[0]), a[1].add(&b[1]), a[2].add(&b[2])]
}

fn p3_sub(a: &PolyFp3, b: &PolyFp3) -> PolyFp3 {
    [a[0].sub(&b[0]), a[1].sub(&b[1]), a[2].sub(&b[2])]
}

fn p3_mul(a: &PolyFp3, b: &PolyFp3, fp3: &Fp3Ctx) -> PolyFp3 {
    let t0 = a[0].mul(&b[0]);
    let t1 = a[0].mul(&b[1]).add(&a[1].mul(&b[0]));
    let t2 = a[0]
        .mul(&b[2])
        .add(&a[1].mul(&b[1]))
        .add(&a[2].mul(&b[0]));
    let t3 = a[1].mul(&b[2]).add(&a[2].mul(&b[1]));
    let t4 = a[2].mul(&b[2]);
    let r0 = t0.add(&t3.scale(fp3.c0));
    let mut r1 = t1.add(&t4.scale(fp3.c0));
    let mut r2 = t2;
    if fp3.c1 != 0 {
        r1 = r1.add(&t3.scale(fp3.c1));
        r2 = r2.add(&t4.scale(fp3.c1));
    }
    [r0, r1, r2]
}

fn p3_const(val: u64, p: u64, nvars: usize) -> PolyFp3 {
    [
        MPoly::constant(val, p, nvars),
        MPoly::zero(p, nvars),
        MPoly::zero(p, nvars),
    ]
}

/// Weil-descended S_3(x1, x2, x3) over F_{p^3}, returning [H0, H1, H2].
pub fn s3_fp3_weil(
    x1: &PolyFp3,
    x2: &PolyFp3,
    x3: &PolyFp3,
    a: u64,
    b: u64,
    fp3: &Fp3Ctx,
) -> PolyFp3 {
    let p = fp3.p;
    let nv = x1[0].nvars;
    let dx = p3_sub(x1, x2);
    let sx = p3_add(x1, x2);
    let px = p3_mul(x1, x2, fp3);
    let ca = p3_const(a, p, nv);
    let cb2 = p3_const(fp_mul(2, b, p), p, nv);
    let c2 = p3_const(2 % p, p, nv);
    let c4b = p3_const(fp_mul(4, b, p), p, nv);

    let t1 = p3_mul(&p3_mul(&dx, &dx, fp3), &p3_mul(x3, x3, fp3), fp3);
    let mid = p3_add(&p3_mul(&sx, &p3_add(&px, &ca), fp3), &cb2);
    let t2 = p3_mul(&c2, &p3_mul(&mid, x3, fp3), fp3);
    let pxa = p3_sub(&px, &ca);
    let t3 = p3_sub(&p3_mul(&pxa, &pxa, fp3), &p3_mul(&c4b, &sx, fp3));
    p3_add(&p3_sub(&t1, &t2), &t3)
}

/// Exact 143 integer terms of symmetrized 4th Semaev polynomial S_4(e1, e2, e3; x4, A, B)
/// = Res_z(S_3(x1, x2, z), S_3(x3, x4, z)) where e1 = x1+x2+x3, e2 = x1x2+x2x3+x3x1, e3 = x1x2x3.
/// Tuple: (deg_e1, deg_e2, deg_e3, deg_x4, deg_A, deg_B, coeff).
const S4_SYM_TERMS: &[(u8, u8, u8, u8, u8, u8, i64)] = &[
    (0, 0, 0, 3, 0, 3, -64),
    (0, 0, 0, 3, 3, 1, -8),
    (0, 0, 0, 4, 4, 0, 1),
    (0, 0, 1, 0, 0, 3, -512),
    (0, 0, 1, 0, 3, 1, -64),
    (0, 0, 1, 1, 1, 2, -576),
    (0, 0, 1, 1, 4, 0, -64),
    (0, 0, 1, 2, 2, 1, -72),
    (0, 0, 1, 3, 0, 2, -192),
    (0, 0, 1, 3, 3, 0, -36),
    (0, 0, 2, 0, 0, 2, 192),
    (0, 0, 2, 1, 1, 1, 360),
    (0, 0, 2, 2, 2, 0, 198),
    (0, 0, 2, 3, 0, 1, -192),
    (0, 0, 3, 0, 0, 1, -24),
    (0, 0, 3, 1, 1, 0, -36),
    (0, 0, 3, 3, 0, 0, -64),
    (0, 0, 4, 0, 0, 0, 1),
    (0, 1, 0, 1, 0, 3, -256),
    (0, 1, 0, 1, 3, 1, -32),
    (0, 1, 0, 2, 1, 2, -96),
    (0, 1, 0, 2, 4, 0, -8),
    (0, 1, 0, 3, 2, 1, -16),
    (0, 1, 0, 4, 3, 0, -4),
    (0, 1, 1, 0, 2, 1, -32),
    (0, 1, 1, 1, 0, 2, 672),
    (0, 1, 1, 1, 3, 0, 16),
    (0, 1, 1, 2, 1, 1, 384),
    (0, 1, 1, 3, 2, 0, 68),
    (0, 1, 2, 0, 2, 0, -8),
    (0, 1, 2, 1, 0, 1, -48),
    (0, 1, 2, 2, 1, 0, -60),
    (0, 1, 3, 1, 0, 0, -4),
    (0, 2, 0, 0, 1, 2, 128),
    (0, 2, 0, 0, 4, 0, 16),
    (0, 2, 0, 2, 0, 2, 240),
    (0, 2, 0, 2, 3, 0, 16),
    (0, 2, 0, 3, 1, 1, 56),
    (0, 2, 0, 4, 2, 0, 6),
    (0, 2, 1, 0, 1, 1, -64),
    (0, 2, 1, 1, 2, 0, -48),
    (0, 2, 1, 2, 0, 1, -24),
    (0, 2, 1, 3, 1, 0, -28),
    (0, 2, 2, 2, 0, 0, 6),
    (0, 3, 0, 0, 0, 2, -64),
    (0, 3, 0, 1, 1, 1, -64),
    (0, 3, 0, 2, 2, 0, -8),
    (0, 3, 0, 3, 0, 1, -32),
    (0, 3, 0, 4, 1, 0, -4),
    (0, 3, 1, 3, 0, 0, -4),
    (0, 4, 0, 4, 0, 0, 1),
    (1, 0, 0, 2, 0, 3, 64),
    (1, 0, 0, 2, 3, 1, 8),
    (1, 0, 0, 3, 1, 2, -32),
    (1, 0, 0, 3, 4, 0, -4),
    (1, 0, 0, 4, 2, 1, -8),
    (1, 0, 1, 0, 1, 2, -64),
    (1, 0, 1, 1, 2, 1, -112),
    (1, 0, 1, 2, 0, 2, -96),
    (1, 0, 1, 2, 3, 0, -60),
    (1, 0, 1, 3, 1, 1, -16),
    (1, 0, 1, 4, 2, 0, -8),
    (1, 0, 2, 0, 1, 1, 40),
    (1, 0, 2, 1, 2, 0, 68),
    (1, 0, 2, 2, 0, 1, -168),
    (1, 0, 2, 3, 1, 0, 16),
    (1, 0, 3, 0, 1, 0, -4),
    (1, 0, 3, 2, 0, 0, -8),
    (1, 1, 0, 0, 0, 3, 256),
    (1, 1, 0, 0, 3, 1, 32),
    (1, 1, 0, 1, 1, 2, 128),
    (1, 1, 0, 1, 4, 0, 16),
    (1, 1, 0, 2, 2, 1, -8),
    (1, 1, 0, 3, 0, 2, 64),
    (1, 1, 0, 3, 3, 0, 4),
    (1, 1, 0, 4, 1, 1, 16),
    (1, 1, 1, 0, 0, 2, 32),
    (1, 1, 1, 0, 3, 0, 16),
    (1, 1, 1, 1, 1, 1, -48),
    (1, 1, 1, 2, 2, 0, -8),
    (1, 1, 1, 3, 0, 1, 80),
    (1, 1, 1, 4, 1, 0, 16),
    (1, 1, 2, 0, 0, 1, -8),
    (1, 1, 2, 1, 1, 0, 4),
    (1, 1, 2, 3, 0, 0, 16),
    (1, 2, 0, 0, 2, 1, 32),
    (1, 2, 0, 1, 0, 2, -128),
    (1, 2, 0, 1, 3, 0, 16),
    (1, 2, 0, 2, 1, 1, -56),
    (1, 2, 0, 3, 2, 0, 4),
    (1, 2, 0, 4, 0, 1, -8),
    (1, 2, 1, 1, 0, 1, 16),
    (1, 2, 1, 2, 1, 0, 4),
    (1, 2, 1, 4, 0, 0, -8),
    (1, 3, 0, 2, 0, 1, -8),
    (1, 3, 0, 3, 1, 0, -4),
    (2, 0, 0, 1, 0, 3, 64),
    (2, 0, 0, 1, 3, 1, 8),
    (2, 0, 0, 2, 1, 2, 64),
    (2, 0, 0, 2, 4, 0, 6),
    (2, 0, 0, 3, 2, 1, 8),
    (2, 0, 0, 4, 0, 2, 16),
    (2, 0, 1, 0, 2, 1, -8),
    (2, 0, 1, 1, 0, 2, -160),
    (2, 0, 1, 1, 3, 0, -28),
    (2, 0, 1, 2, 1, 1, -64),
    (2, 0, 1, 3, 2, 0, -48),
    (2, 0, 1, 4, 0, 1, 32),
    (2, 0, 2, 0, 2, 0, 6),
    (2, 0, 2, 1, 0, 1, -8),
    (2, 0, 2, 2, 1, 0, 16),
    (2, 0, 2, 4, 0, 0, 16),
    (2, 1, 0, 0, 1, 2, -32),
    (2, 1, 0, 0, 4, 0, -8),
    (2, 1, 0, 1, 2, 1, 32),
    (2, 1, 0, 2, 0, 2, -96),
    (2, 1, 0, 2, 3, 0, 4),
    (2, 1, 0, 3, 1, 1, -32),
    (2, 1, 1, 0, 1, 1, 16),
    (2, 1, 1, 1, 2, 0, 4),
    (2, 1, 1, 2, 0, 1, 48),
    (2, 1, 1, 3, 1, 0, 16),
    (2, 2, 0, 0, 0, 2, 16),
    (2, 2, 0, 1, 1, 1, 16),
    (2, 2, 0, 2, 2, 0, 6),
    (2, 2, 0, 3, 0, 1, -8),
    (3, 0, 0, 0, 0, 3, -64),
    (3, 0, 0, 0, 3, 1, -8),
    (3, 0, 0, 1, 1, 2, -32),
    (3, 0, 0, 1, 4, 0, -4),
    (3, 0, 0, 2, 2, 1, 8),
    (3, 0, 0, 3, 0, 2, -32),
    (3, 0, 1, 0, 3, 0, -4),
    (3, 0, 1, 1, 1, 1, 16),
    (3, 0, 1, 2, 2, 0, -8),
    (3, 0, 1, 3, 0, 1, 32),
    (3, 1, 0, 0, 2, 1, -8),
    (3, 1, 0, 1, 0, 2, 32),
    (3, 1, 0, 1, 3, 0, -4),
    (3, 1, 0, 2, 1, 1, 16),
    (4, 0, 0, 0, 4, 0, 1),
    (4, 0, 0, 1, 2, 1, -8),
    (4, 0, 0, 2, 0, 2, 16),
];

/// Build the 3 Weil-descended F_p polynomials [F0, F1, F2] in (e1, e2, e3)
/// from S_4(e1, e2, e3; x4, A, B) = 0 over F_{p^3}.
pub fn s4_sym_fp3_weil(x4: Fp3, a: Fp3, b: Fp3, fp3: &Fp3Ctx) -> [MPoly; 3] {
    let p = fp3.p;
    let mut dummy = OpCounter::default();
    // Precompute powers of x4, a, b up to degree 4 in F_{p^3}
    let mut px4 = [fp3.one(); 5];
    let mut pa = [fp3.one(); 5];
    let mut pb = [fp3.one(); 5];
    for i in 1..=4 {
        px4[i] = fp3.mul(px4[i - 1], x4, &mut dummy);
        pa[i] = fp3.mul(pa[i - 1], a, &mut dummy);
        pb[i] = fp3.mul(pb[i - 1], b, &mut dummy);
    }

    let mut polys = [
        MPoly::zero(p, 3),
        MPoly::zero(p, 3),
        MPoly::zero(p, 3),
    ];

    for &(k1, k2, k3, d4, da, db, coef) in S4_SYM_TERMS {
        let c_mod = coef.rem_euclid(p as i64) as u64;
        if c_mod == 0 {
            continue;
        }
        let mut val = fp3.mul(px4[d4 as usize], pa[da as usize], &mut dummy);
        val = fp3.mul(val, pb[db as usize], &mut dummy);
        val = fp3.mul(val, fp3.embed_fp(c_mod), &mut dummy);
        let mon = vec![k1, k2, k3];
        for comp in 0..3 {
            if val[comp] != 0 {
                let e = polys[comp].terms.entry(mon.clone()).or_insert(0);
                *e = fp_add(*e, val[comp], p);
                if *e == 0 {
                    polys[comp].terms.remove(&mon);
                }
            }
        }
    }
    polys
}

/// Telemetry & exact F_p solution set parsed from a live `msolve 0.11.0` run.
#[derive(Clone, Debug)]
pub struct MsolveResult {
    pub d_f4: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: u64,
    pub ideal_deg: i64,
    pub elapsed_s: f64,
    pub solutions: Vec<Vec<u64>>,
}

/// Parse a single polynomial string from msolve output, e.g. `1*y^2+99` or `1*t1^1+52*t2^3+49*t2^1`.
fn parse_msolve_poly(s: &str, var_names: &[&str], p: u64) -> Result<MPoly, String> {
    let nvars = var_names.len();
    let mut terms: BTreeMap<Vec<u8>, u64> = BTreeMap::new();
    let compact: String = s.chars().filter(|c| !c.is_whitespace()).collect();
    if compact.is_empty() || compact == "0" {
        return Ok(MPoly::zero(p, nvars));
    }
    // Split on '+' or '-' while keeping sign
    let bytes = compact.as_bytes();
    let mut idx = 0usize;
    while idx < bytes.len() {
        let mut neg = false;
        if bytes[idx] == b'+' {
            idx += 1;
        } else if bytes[idx] == b'-' {
            neg = true;
            idx += 1;
        }
        let start = idx;
        while idx < bytes.len() && bytes[idx] != b'+' && bytes[idx] != b'-' {
            idx += 1;
        }
        let tok = &compact[start..idx];
        if tok.is_empty() {
            continue;
        }
        let mut coeff = 1u64;
        let mut mon = vec![0u8; nvars];
        for part in tok.split('*') {
            if part.is_empty() {
                continue;
            }
            if part.as_bytes()[0].is_ascii_digit() {
                let c: u64 = part
                    .parse()
                    .map_err(|e| format!("bad coeff '{part}': {e}"))?;
                coeff = fp_mul(coeff, c % p, p);
            } else {
                let (vname, exp) = if let Some((vn, es)) = part.split_once('^') {
                    let e: u8 = es
                        .parse()
                        .map_err(|e| format!("bad exp '{es}': {e}"))?;
                    (vn, e)
                } else {
                    (part, 1u8)
                };
                let vi = var_names
                    .iter()
                    .position(|&nm| nm == vname)
                    .ok_or_else(|| format!("unknown var '{vname}' in '{s}'"))?;
                mon[vi] = mon[vi].saturating_add(exp);
            }
        }
        if neg {
            coeff = fp_neg(coeff, p);
        }
        if coeff != 0 {
            let e = terms.entry(mon).or_insert(0);
            *e = fp_add(*e, coeff, p);
            if *e == 0 {
                // will be retained below
            }
        }
    }
    terms.retain(|_, v| *v != 0);
    Ok(MPoly { p, nvars, terms })
}

/// Extract ALL F_p-rational solutions from a reduced lex Groebner basis over F_p (p <= 1009)
/// via exact triangular back-substitution from last variable down to variable 0.
fn extract_fp_solutions_from_lex_gb(
    gb: &[MPoly],
    input_polys: &[MPoly],
    p: u64,
    nvars: usize,
) -> Vec<Vec<u64>> {
    // Group each GB poly by its smallest active variable index (leading variable in lex order).
    let mut by_lead: Vec<Vec<&MPoly>> = vec![Vec::new(); nvars];
    for poly in gb {
        if poly.terms.is_empty() {
            continue;
        }
        let mut min_var = nvars;
        for m in poly.terms.keys() {
            for (i, &e) in m.iter().enumerate() {
                if e > 0 && i < min_var {
                    min_var = i;
                }
            }
        }
        if min_var == nvars {
            // Nonzero constant polynomial => no solutions!
            return Vec::new();
        }
        by_lead[min_var].push(poly);
    }

    // Partial solutions hold full length-nvars vectors with indices > level already filled.
    let mut partials: Vec<Vec<u64>> = vec![vec![0u64; nvars]];
    for level in (0..nvars).rev() {
        let polys = &by_lead[level];
        let mut next_partials: Vec<Vec<u64>> = Vec::new();
        for assign in &partials {
            // Specialize every poly at `level` into a univariate poly in x_{level}
            let mut univar_polys: Vec<Vec<u64>> = Vec::with_capacity(polys.len());
            let mut linear_root: Option<u64> = None;
            let mut impossible = false;
            for poly in polys {
                let mut deg = 0usize;
                for m in poly.terms.keys() {
                    deg = deg.max(m[level] as usize);
                }
                let mut coeffs = vec![0u64; deg + 1];
                for (m, &c) in &poly.terms {
                    let mut c_spec = c;
                    for (j, &e) in m.iter().enumerate().skip(level + 1) {
                        for _ in 0..e {
                            c_spec = fp_mul(c_spec, assign[j], p);
                        }
                    }
                    let d = m[level] as usize;
                    coeffs[d] = fp_add(coeffs[d], c_spec, p);
                }
                while coeffs.len() > 1 && *coeffs.last().unwrap() == 0 {
                    coeffs.pop();
                }
                if coeffs.len() == 1 {
                    if coeffs[0] != 0 {
                        impossible = true;
                        break;
                    }
                    continue;
                }
                if coeffs.len() == 2 && coeffs[1] != 0 {
                    let root = fp_mul(fp_neg(coeffs[0], p), fp_inv(coeffs[1], p), p);
                    if let Some(prev) = linear_root {
                        if prev != root {
                            impossible = true;
                            break;
                        }
                    } else {
                        linear_root = Some(root);
                    }
                }
                univar_polys.push(coeffs);
            }
            if impossible {
                continue;
            }
            let eval_univar = |coeffs: &[u64], x: u64| -> u64 {
                let mut acc = 0u64;
                for &c in coeffs.iter().rev() {
                    acc = fp_add(fp_mul(acc, x, p), c, p);
                }
                acc
            };
            if let Some(cand) = linear_root {
                if univar_polys.iter().all(|up| eval_univar(up, cand) == 0) {
                    let mut na = assign.clone();
                    na[level] = cand;
                    next_partials.push(na);
                }
            } else {
                for cand in 0..p {
                    if univar_polys.iter().all(|up| eval_univar(up, cand) == 0) {
                        let mut na = assign.clone();
                        na[level] = cand;
                        next_partials.push(na);
                    }
                }
            }
        }
        partials = next_partials;
        if partials.is_empty() {
            break;
        }
    }

    // Final exact verification against all input equations
    partials.retain(|sol| input_polys.iter().all(|f| f.eval(sol) == 0));
    partials.sort_unstable();
    partials.dedup();
    partials
}

/// Run live `msolve 0.11.0 -v 2` on a zero-dimensional F_p polynomial system (p < 2^15).
pub fn run_msolve(
    var_names: &[&str],
    p: u64,
    polys: &[MPoly],
) -> Result<MsolveResult, String> {
    let tid = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let dir = std::env::temp_dir();
    let in_path = dir.join(format!("wave56c_ms_{pid}_{tid}.ms"));
    let out_path = dir.join(format!("wave56c_ms_{pid}_{tid}.out"));

    let mut buf = String::new();
    buf.push_str(&var_names.join(", "));
    buf.push('\n');
    buf.push_str(&p.to_string());
    buf.push('\n');
    for (i, poly) in polys.iter().enumerate() {
        buf.push_str(&poly.format_msolve(var_names));
        if i + 1 < polys.len() {
            buf.push_str(",\n");
        } else {
            buf.push('\n');
        }
    }
    fs::write(&in_path, &buf).map_err(|e| format!("write msolve input failed: {e}"))?;

    let output = Command::new("msolve")
        .args(["-v", "2", "-f"])
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .output()
        .map_err(|e| format!("failed to spawn msolve: {e}"))?;

    let out_txt = fs::read_to_string(&out_path).unwrap_or_default();
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);

    if !output.status.success() {
        return Err(format!(
            "msolve exited {:?}: {}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        ));
    }

    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );

    let mut max_deg = polys.iter().map(MPoly::total_degree).max().unwrap_or(0);
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    let mut ideal_deg = -1i64;
    let mut elapsed_s = 0.0f64;

    for line in log.lines() {
        let trimmed = line.trim();
        let parts: Vec<&str> = trimmed.split_whitespace().collect();
        // F4 round lines: "<deg> <sel> <pairs> <R> x <C> ..."
        if parts.len() >= 6 && parts[4] == "x" {
            if let Ok(d) = parts[0].parse::<usize>() {
                if d > max_deg {
                    max_deg = d;
                }
            }
        }
        if let Some(rest) = trimmed.strip_prefix("max. matrix data") {
            let p2: Vec<&str> = rest.split_whitespace().collect();
            if p2.len() >= 3 && p2[1] == "x" {
                if let (Ok(r), Ok(c)) = (p2[0].parse::<usize>(), p2[2].parse::<usize>()) {
                    if (r as u64) * (c as u64) >= (peak_rows as u64) * (peak_cols as u64) {
                        peak_rows = r;
                        peak_cols = c;
                    }
                }
            }
        }
        if let Some(rest) = trimmed.strip_prefix("degree of ideal") {
            if let Ok(dg) = rest.trim().parse::<i64>() {
                ideal_deg = dg;
            }
        }
        if let Some(rest) = trimmed.strip_prefix("msolve overall time") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(t) = tok.parse::<f64>() {
                    elapsed_s = t;
                }
            }
        }
    }

    // Parse solution set from out_txt
    let trimmed_out = out_txt.trim();
    let solutions = if trimmed_out.starts_with("[-1]") {
        ideal_deg = 0;
        Vec::new()
    } else if trimmed_out.starts_with("[1,") {
        return Err(format!(
            "msolve reported positive-dimensional ideal: {trimmed_out}"
        ));
    } else {
        // Extract the last `[ ... ]` list containing the lex GB polynomials.
        // Format: [0, [p, nvars, deg, ['v1', ...], [0,1], [poly1, poly2, ...]]]:
        let last_close = trimmed_out
            .rfind("]]]")
            .ok_or_else(|| format!("unexpected msolve output format: {trimmed_out}"))?;
        let inner = &trimmed_out[..last_close];
        let poly_start = inner
            .rfind('[')
            .ok_or_else(|| format!("missing poly list '[' in msolve output: {trimmed_out}"))?;
        let poly_list_str = &inner[poly_start + 1..];
        let mut gb = Vec::new();
        for raw_p in poly_list_str.split(',') {
            let rp = raw_p.trim();
            if !rp.is_empty() {
                gb.push(parse_msolve_poly(rp, var_names, p)?);
            }
        }
        extract_fp_solutions_from_lex_gb(&gb, polys, p, var_names.len())
    };

    Ok(MsolveResult {
        d_f4: max_deg,
        peak_rows,
        peak_cols,
        peak_cells: (peak_rows as u64) * (peak_cols as u64),
        ideal_deg,
        elapsed_s,
        solutions,
    })
}
