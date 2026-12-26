//! Live Gaudry-Diem S_4 Weil-descent index calculus solver on native non-subfield E(F_{p^3}).
//!
//! For each random linear combination R = a*G + b*Q in E(F_{p^3}):
//! 1. Expand the exact 35-monomial symmetrized 4th Semaev polynomial S_4(e1, e2, e3; x_R) = 0
//!    over F_{p^3} and Weil-restrict into three degree-4 polynomials F_0, F_1, F_2 in F_p[e1, e2, e3].
//! 2. Solve the 0-dimensional ideal <F_0, F_1, F_2> via its fixed-size degree-10 Macaulay matrix
//!    (252 x 286, rank 222, Bezout quotient dim 64).
//! 3. Construct the 64 x 64 multiplication matrix M_{e3}, compute its exact characteristic
//!    polynomial via Hessenberg reduction, extract all F_p-roots via gcd(chi(t), t^p - t) and
//!    Cantor-Zassenhaus, and recover (e1, e2, e3) from the 1D (or M_{e2}-split) left eigenspaces.
//! 4. Factor t^3 - e1*t^2 + e2*t - e3 over F_p and verify exact +-P_1 +- P_2 +- P_3 = R.
//! 5. Solve the sparse relation matrix over Z / N Z and verify [k_rec]G == Q.

use std::collections::HashMap;
use std::time::Instant;

use crate::curve::{CurveFp3, PtFp3};
use crate::field::{
    add_mod, inv_mod, mul_mod, mul_mod_c, neg_mod, sub_mod, Fp3, Fp3Ctx, SplitMix64,
};

/// All 35 monomials (a, b, c) of total degree <= 4 in (e1, e2, e3) for S_4(e1, e2, e3; X).
pub const S4_MONS: [(usize, usize, usize); 35] = [
    (0, 0, 0),
    (0, 0, 1),
    (0, 1, 0),
    (1, 0, 0),
    (0, 0, 2),
    (0, 1, 1),
    (0, 2, 0),
    (1, 0, 1),
    (1, 1, 0),
    (2, 0, 0),
    (0, 0, 3),
    (0, 1, 2),
    (0, 2, 1),
    (0, 3, 0),
    (1, 0, 2),
    (1, 1, 1),
    (1, 2, 0),
    (2, 0, 1),
    (2, 1, 0),
    (3, 0, 0),
    (0, 0, 4),
    (0, 1, 3),
    (0, 2, 2),
    (0, 3, 1),
    (0, 4, 0),
    (1, 0, 3),
    (1, 1, 2),
    (1, 2, 1),
    (1, 3, 0),
    (2, 0, 2),
    (2, 1, 1),
    (2, 2, 0),
    (3, 0, 1),
    (3, 1, 0),
    (4, 0, 0),
];

/// Evaluate all 35 F_{p^3} coefficients of S_4(e1, e2, e3; X) for curve (A, B) and abscissa X.
pub fn s4_sym_coeffs(ctx: &Fp3Ctx, a: Fp3, b: Fp3, x: Fp3, muls: &mut u64) -> [Fp3; 35] {
    let p = ctx.p;
    let sc = |v: Fp3, k: i64| -> Fp3 {
        let km = ((k % (p as i64)) + (p as i64)) as u64 % p;
        Fp3 {
            c: [
                mul_mod(v.c[0], km, p),
                mul_mod(v.c[1], km, p),
                mul_mod(v.c[2], km, p),
            ],
        }
    };
    let add = |u: Fp3, v: Fp3| ctx.add(u, v);
    let mul = |u: Fp3, v: Fp3, m: &mut u64| ctx.mul_c(u, v, m);

    let a2 = mul(a, a, muls);
    let a3 = mul(a2, a, muls);
    let a4 = mul(a2, a2, muls);
    let b2 = mul(b, b, muls);
    let b3 = mul(b2, b, muls);
    let x2 = mul(x, x, muls);
    let x3 = mul(x2, x, muls);
    let x4 = mul(x2, x2, muls);

    let ab = mul(a, b, muls);
    let a2b = mul(a2, b, muls);
    let a3b = mul(a3, b, muls);
    let ab2 = mul(a, b2, muls);

    let ax = mul(a, x, muls);
    let ax2 = mul(a, x2, muls);
    let ax3 = mul(a, x3, muls);
    let ax4 = mul(a, x4, muls);

    let bx = mul(b, x, muls);
    let bx2 = mul(b, x2, muls);
    let bx3 = mul(b, x3, muls);
    let bx4 = mul(b, x4, muls);

    let a2x = mul(a2, x, muls);
    let a2x2 = mul(a2, x2, muls);
    let a2x3 = mul(a2, x3, muls);
    let a2x4 = mul(a2, x4, muls);

    let a3x = mul(a3, x, muls);
    let a3x2 = mul(a3, x2, muls);
    let a3x3 = mul(a3, x3, muls);
    let a3x4 = mul(a3, x4, muls);

    let a4x = mul(a4, x, muls);
    let a4x2 = mul(a4, x2, muls);
    let a4x3 = mul(a4, x3, muls);
    let a4x4 = mul(a4, x4, muls);

    let b2x = mul(b2, x, muls);
    let b2x2 = mul(b2, x2, muls);
    let b2x3 = mul(b2, x3, muls);
    let b2x4 = mul(b2, x4, muls);

    let b3x = mul(b3, x, muls);
    let b3x2 = mul(b3, x2, muls);
    let b3x3 = mul(b3, x3, muls);

    let abx = mul(ab, x, muls);
    let abx2 = mul(ab, x2, muls);
    let abx3 = mul(ab, x3, muls);
    let abx4 = mul(ab, x4, muls);

    let a2bx = mul(a2b, x, muls);
    let a2bx2 = mul(a2b, x2, muls);
    let a2bx3 = mul(a2b, x3, muls);
    let a2bx4 = mul(a2b, x4, muls);

    let a3bx = mul(a3b, x, muls);
    let a3bx2 = mul(a3b, x2, muls);
    let a3bx3 = mul(a3b, x3, muls);

    let ab2x = mul(ab2, x, muls);
    let ab2x2 = mul(ab2, x2, muls);
    let ab2x3 = mul(ab2, x3, muls);

    let sum = |terms: &[Fp3]| -> Fp3 {
        let mut acc = ctx.zero();
        for &t in terms {
            acc = add(acc, t);
        }
        acc
    };

    [
        // 0: (0,0,0): A^4*X^4 - 8*A^3*B*X^3 - 64*B^3*X^3
        sum(&[a4x4, sc(a3bx3, -8), sc(b3x3, -64)]),
        // 1: (0,0,1): -64*A^4*X - 64*A^3*B - 36*A^3*X^3 - 72*A^2*B*X^2 - 576*A*B^2*X - 512*B^3 - 192*B^2*X^3
        sum(&[
            sc(a4x, -64),
            sc(a3b, -64),
            sc(a3x3, -36),
            sc(a2bx2, -72),
            sc(ab2x, -576),
            sc(b3, -512),
            sc(b2x3, -192),
        ]),
        // 2: (0,1,0): -8*A^4*X^2 - 32*A^3*B*X - 4*A^3*X^4 - 16*A^2*B*X^3 - 96*A*B^2*X^2 - 256*B^3*X
        sum(&[
            sc(a4x2, -8),
            sc(a3bx, -32),
            sc(a3x4, -4),
            sc(a2bx3, -16),
            sc(ab2x2, -96),
            sc(b3x, -256),
        ]),
        // 3: (1,0,0): -4*A^4*X^3 + 8*A^3*B*X^2 - 8*A^2*B*X^4 - 32*A*B^2*X^3 + 64*B^3*X^2
        sum(&[
            sc(a4x3, -4),
            sc(a3bx2, 8),
            sc(a2bx4, -8),
            sc(ab2x3, -32),
            sc(b3x2, 64),
        ]),
        // 4: (0,0,2): 198*A^2*X^2 + 360*A*B*X + 192*B^2 - 192*B*X^3
        sum(&[sc(a2x2, 198), sc(abx, 360), sc(b2, 192), sc(bx3, -192)]),
        // 5: (0,1,1): 16*A^3*X - 32*A^2*B + 68*A^2*X^3 + 384*A*B*X^2 + 672*B^2*X
        sum(&[
            sc(a3x, 16),
            sc(a2b, -32),
            sc(a2x3, 68),
            sc(abx2, 384),
            sc(b2x, 672),
        ]),
        // 6: (0,2,0): 16*A^4 + 16*A^3*X^2 + 6*A^2*X^4 + 128*A*B^2 + 56*A*B*X^3 + 240*B^2*X^2
        sum(&[
            sc(a4, 16),
            sc(a3x2, 16),
            sc(a2x4, 6),
            sc(ab2, 128),
            sc(abx3, 56),
            sc(b2x2, 240),
        ]),
        // 7: (1,0,1): -60*A^3*X^2 - 112*A^2*B*X - 8*A^2*X^4 - 64*A*B^2 - 16*A*B*X^3 - 96*B^2*X^2
        sum(&[
            sc(a3x2, -60),
            sc(a2bx, -112),
            sc(a2x4, -8),
            sc(ab2, -64),
            sc(abx3, -16),
            sc(b2x2, -96),
        ]),
        // 8: (1,1,0): 16*A^4*X + 32*A^3*B + 4*A^3*X^3 - 8*A^2*B*X^2 + 128*A*B^2*X + 16*A*B*X^4 + 256*B^3 + 64*B^2*X^3
        sum(&[
            sc(a4x, 16),
            sc(a3b, 32),
            sc(a3x3, 4),
            sc(a2bx2, -8),
            sc(ab2x, 128),
            sc(abx4, 16),
            sc(b3, 256),
            sc(b2x3, 64),
        ]),
        // 9: (2,0,0): 6*A^4*X^2 + 8*A^3*B*X + 8*A^2*B*X^3 + 64*A*B^2*X^2 + 64*B^3*X + 16*B^2*X^4
        sum(&[
            sc(a4x2, 6),
            sc(a3bx, 8),
            sc(a2bx3, 8),
            sc(ab2x2, 64),
            sc(b3x, 64),
            sc(b2x4, 16),
        ]),
        // 10: (0,0,3): -36*A*X - 24*B - 64*X^3
        sum(&[sc(ax, -36), sc(b, -24), sc(x3, -64)]),
        // 11: (0,1,2): -8*A^2 - 60*A*X^2 - 48*B*X
        sum(&[sc(a2, -8), sc(ax2, -60), sc(bx, -48)]),
        // 12: (0,2,1): -48*A^2*X - 64*A*B - 28*A*X^3 - 24*B*X^2
        sum(&[sc(a2x, -48), sc(ab, -64), sc(ax3, -28), sc(bx2, -24)]),
        // 13: (0,3,0): -8*A^2*X^2 - 64*A*B*X - 4*A*X^4 - 64*B^2 - 32*B*X^3
        sum(&[
            sc(a2x2, -8),
            sc(abx, -64),
            sc(ax4, -4),
            sc(b2, -64),
            sc(bx3, -32),
        ]),
        // 14: (1,0,2): 68*A^2*X + 40*A*B + 16*A*X^3 - 168*B*X^2
        sum(&[sc(a2x, 68), sc(ab, 40), sc(ax3, 16), sc(bx2, -168)]),
        // 15: (1,1,1): 16*A^3 - 8*A^2*X^2 - 48*A*B*X + 16*A*X^4 + 32*B^2 + 80*B*X^3
        sum(&[
            sc(a3, 16),
            sc(a2x2, -8),
            sc(abx, -48),
            sc(ax4, 16),
            sc(b2, 32),
            sc(bx3, 80),
        ]),
        // 16: (1,2,0): 16*A^3*X + 32*A^2*B + 4*A^2*X^3 - 56*A*B*X^2 - 128*B^2*X - 8*B*X^4
        sum(&[
            sc(a3x, 16),
            sc(a2b, 32),
            sc(a2x3, 4),
            sc(abx2, -56),
            sc(b2x, -128),
            sc(bx4, -8),
        ]),
        // 17: (2,0,1): -28*A^3*X - 8*A^2*B - 48*A^2*X^3 - 64*A*B*X^2 - 160*B^2*X + 32*B*X^4
        sum(&[
            sc(a3x, -28),
            sc(a2b, -8),
            sc(a2x3, -48),
            sc(abx2, -64),
            sc(b2x, -160),
            sc(bx4, 32),
        ]),
        // 18: (2,1,0): -8*A^4 + 4*A^3*X^2 + 32*A^2*B*X - 32*A*B^2 - 32*A*B*X^3 - 96*B^2*X^2
        sum(&[
            sc(a4, -8),
            sc(a3x2, 4),
            sc(a2bx, 32),
            sc(ab2, -32),
            sc(abx3, -32),
            sc(b2x2, -96),
        ]),
        // 19: (3,0,0): -4*A^4*X - 8*A^3*B + 8*A^2*B*X^2 - 32*A*B^2*X - 64*B^3 - 32*B^2*X^3
        sum(&[
            sc(a4x, -4),
            sc(a3b, -8),
            sc(a2bx2, 8),
            sc(ab2x, -32),
            sc(b3, -64),
            sc(b2x3, -32),
        ]),
        // 20: (0,0,4): 1
        ctx.one(),
        // 21: (0,1,3): -4*X
        sc(x, -4),
        // 22: (0,2,2): 6*X^2
        sc(x2, 6),
        // 23: (0,3,1): -4*X^3
        sc(x3, -4),
        // 24: (0,4,0): X^4
        x4,
        // 25: (1,0,3): -4*A - 8*X^2
        sum(&[sc(a, -4), sc(x2, -8)]),
        // 26: (1,1,2): 4*A*X - 8*B + 16*X^3
        sum(&[sc(ax, 4), sc(b, -8), sc(x3, 16)]),
        // 27: (1,2,1): 4*A*X^2 + 16*B*X - 8*X^4
        sum(&[sc(ax2, 4), sc(bx, 16), sc(x4, -8)]),
        // 28: (1,3,0): -4*A*X^3 - 8*B*X^2
        sum(&[sc(ax3, -4), sc(bx2, -8)]),
        // 29: (2,0,2): 6*A^2 + 16*A*X^2 - 8*B*X + 16*X^4
        sum(&[sc(a2, 6), sc(ax2, 16), sc(bx, -8), sc(x4, 16)]),
        // 30: (2,1,1): 4*A^2*X + 16*A*B + 16*A*X^3 + 48*B*X^2
        sum(&[sc(a2x, 4), sc(ab, 16), sc(ax3, 16), sc(bx2, 48)]),
        // 31: (2,2,0): 6*A^2*X^2 + 16*A*B*X + 16*B^2 - 8*B*X^3
        sum(&[sc(a2x2, 6), sc(abx, 16), sc(b2, 16), sc(bx3, -8)]),
        // 32: (3,0,1): -4*A^3 - 8*A^2*X^2 + 16*A*B*X + 32*B*X^3
        sum(&[sc(a3, -4), sc(a2x2, -8), sc(abx, 16), sc(bx3, 32)]),
        // 33: (3,1,0): -4*A^3*X - 8*A^2*B + 16*A*B*X^2 + 32*B^2*X
        sum(&[sc(a3x, -4), sc(a2b, -8), sc(abx2, 16), sc(b2x, 32)]),
        // 34: (4,0,0): A^4 - 8*A^2*B*X + 16*B^2*X^2
        sum(&[a4, sc(a2bx, -8), sc(b2x2, 16)]),
    ]
}

/// Precomputed degree-10 Macaulay monomial layout (286 columns, 84 shifts, exact grevlex descending).
pub struct MacaulayPlan {
    pub mons: Vec<(usize, usize, usize)>,
    pub mon_idx: HashMap<(usize, usize, usize), usize>,
    pub shifts: Vec<(usize, usize, usize)>,
    /// shift_targets[s][t] = column index of shifts[s] * S4_MONS[t]
    pub shift_targets: Vec<[usize; 35]>,
    /// mul_e3[col] = Some(col of e3 * mons[col]) if deg <= 9
    pub mul_e3: Vec<Option<usize>>,
    /// mul_e2[col] = Some(col of e2 * mons[col]) if deg <= 9
    pub mul_e2: Vec<Option<usize>>,
    pub col_one: usize,
    pub col_e1: usize,
    pub col_e2: usize,
    pub col_e3: usize,
}

impl Default for MacaulayPlan {
    fn default() -> Self {
        Self::new()
    }
}

impl MacaulayPlan {
    pub fn new() -> Self {
        let mut mons = Vec::with_capacity(286);
        for d in 0..=10usize {
            for a in 0..=d {
                for b in 0..=(d - a) {
                    let c = d - a - b;
                    mons.push((a, b, c));
                }
            }
        }
        // Grevlex descending: larger total degree first, then smaller c, smaller b, smaller a.
        mons.sort_by(|&(a1, b1, c1), &(a2, b2, c2)| {
            let k1 = (a1 + b1 + c1, -(c1 as isize), -(b1 as isize), -(a1 as isize));
            let k2 = (a2 + b2 + c2, -(c2 as isize), -(b2 as isize), -(a2 as isize));
            k2.cmp(&k1)
        });
        assert_eq!(mons.len(), 286);
        let mut mon_idx = HashMap::with_capacity(512);
        for (i, &m) in mons.iter().enumerate() {
            mon_idx.insert(m, i);
        }
        let mut shifts = Vec::with_capacity(84);
        for d in 0..=6usize {
            for a in 0..=d {
                for b in 0..=(d - a) {
                    let c = d - a - b;
                    shifts.push((a, b, c));
                }
            }
        }
        assert_eq!(shifts.len(), 84);
        let mut shift_targets = Vec::with_capacity(84);
        for &(sa, sb, sc) in &shifts {
            let mut arr = [0usize; 35];
            for (t, &(a, b, c)) in S4_MONS.iter().enumerate() {
                arr[t] = mon_idx[&(a + sa, b + sb, c + sc)];
            }
            shift_targets.push(arr);
        }
        let mut mul_e3 = vec![None; 286];
        let mut mul_e2 = vec![None; 286];
        for (i, &(a, b, c)) in mons.iter().enumerate() {
            if a + b + c < 10 {
                mul_e3[i] = Some(mon_idx[&(a, b, c + 1)]);
                mul_e2[i] = Some(mon_idx[&(a, b + 1, c)]);
            }
        }
        let col_one = mon_idx[&(0, 0, 0)];
        let col_e1 = mon_idx[&(1, 0, 0)];
        let col_e2 = mon_idx[&(0, 1, 0)];
        let col_e3 = mon_idx[&(0, 0, 1)];
        Self {
            mons,
            mon_idx,
            shifts,
            shift_targets,
            mul_e3,
            mul_e2,
            col_one,
            col_e1,
            col_e2,
            col_e3,
        }
    }
}

/// Univariate polynomial over F_p (lowest degree first, trimmed so highest coeff != 0).
fn poly_trim(p: &mut Vec<u64>) {
    while p.last() == Some(&0) {
        p.pop();
    }
}

fn poly_mul(a: &[u64], b: &[u64], p: u64, muls: &mut u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            out[i + j] = add_mod(out[i + j], mul_mod_c(ai, bj, p, muls), p);
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_rem(mut a: Vec<u64>, b: &[u64], p: u64, muls: &mut u64) -> Vec<u64> {
    poly_trim(&mut a);
    if b.is_empty() {
        panic!("poly_rem by zero");
    }
    let db = b.len() - 1;
    let inv_lc = inv_mod(b[db], p).unwrap();
    while a.len() > db {
        let da = a.len() - 1;
        let coeff = mul_mod_c(a[da], inv_lc, p, muls);
        let shift = da - db;
        for i in 0..=db {
            let sub = mul_mod_c(coeff, b[i], p, muls);
            a[shift + i] = sub_mod(a[shift + i], sub, p);
        }
        poly_trim(&mut a);
    }
    a
}

fn poly_div_exact(mut a: Vec<u64>, b: &[u64], p: u64, muls: &mut u64) -> Vec<u64> {
    poly_trim(&mut a);
    let db = b.len() - 1;
    let inv_lc = inv_mod(b[db], p).unwrap();
    if a.len() <= db {
        return Vec::new();
    }
    let mut q = vec![0u64; a.len() - db];
    while a.len() > db {
        let da = a.len() - 1;
        let coeff = mul_mod_c(a[da], inv_lc, p, muls);
        let shift = da - db;
        q[shift] = coeff;
        for i in 0..=db {
            let sub = mul_mod_c(coeff, b[i], p, muls);
            a[shift + i] = sub_mod(a[shift + i], sub, p);
        }
        poly_trim(&mut a);
    }
    poly_trim(&mut q);
    q
}

fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64, muls: &mut u64) -> Vec<u64> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !b.is_empty() {
        let r = poly_rem(a, &b, p, muls);
        a = b;
        b = r;
    }
    if let Some(&lc) = a.last() {
        let inv_lc = inv_mod(lc, p).unwrap();
        for c in &mut a {
            *c = mul_mod_c(*c, inv_lc, p, muls);
        }
    }
    a
}

fn poly_pow_mod(mut base: Vec<u64>, mut exp: u64, modulus: &[u64], p: u64, muls: &mut u64) -> Vec<u64> {
    let mut res = vec![1u64];
    base = poly_rem(base, modulus, p, muls);
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = poly_mul(&res, &base, p, muls);
            res = poly_rem(prod, modulus, p, muls);
        }
        let sq = poly_mul(&base, &base, p, muls);
        base = poly_rem(sq, modulus, p, muls);
        exp >>= 1;
    }
    res
}

/// Extract all distinct F_p-roots of a polynomial f(t) in F_p[t] via gcd(f, t^p - t) + Cantor-Zassenhaus.
pub fn distinct_fp_roots(f: &[u64], p: u64, rng: &mut SplitMix64, muls: &mut u64) -> Vec<u64> {
    let mut f_vec = f.to_vec();
    poly_trim(&mut f_vec);
    if f_vec.len() <= 1 {
        return Vec::new();
    }
    // Compute t^p - t mod f
    let mut tp = poly_pow_mod(vec![0, 1], p, &f_vec, p, muls);
    if tp.len() < 2 {
        tp.resize(2, 0);
    }
    tp[1] = sub_mod(tp[1], 1, p);
    poly_trim(&mut tp);
    let g = poly_gcd(f_vec, tp, p, muls);
    let mut roots = Vec::new();
    let mut stack = vec![g];
    while let Some(cur) = stack.pop() {
        if cur.len() <= 1 {
            continue;
        }
        if cur.len() == 2 {
            // cur = c0 + c1*t = 0 => t = -c0 / c1
            let r = mul_mod_c(neg_mod(cur[0], p), inv_mod(cur[1], p).unwrap(), p, muls);
            roots.push(r);
            continue;
        }
        // Split via gcd(cur, (t + a)^((p-1)/2) - 1)
        let a = rng.gen_range(p);
        let mut h = poly_pow_mod(vec![a, 1], (p - 1) / 2, &cur, p, muls);
        if h.is_empty() {
            h.push(p - 1);
        } else {
            h[0] = sub_mod(h[0], 1, p);
        }
        poly_trim(&mut h);
        let d = poly_gcd(cur.clone(), h, p, muls);
        if d.len() > 1 && d.len() < cur.len() {
            let q = poly_div_exact(cur, &d, p, muls);
            stack.push(d);
            stack.push(q);
        } else {
            stack.push(cur);
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Exact characteristic polynomial det(t*I - M) of an n x n matrix over F_p via similarity to upper Hessenberg.
pub fn charpoly_hessenberg(mat: &[Vec<u64>], p: u64, muls: &mut u64) -> Vec<u64> {
    let n = mat.len();
    if n == 0 {
        return vec![1];
    }
    let mut h = mat.to_vec();
    for k in 0..(n.saturating_sub(2)) {
        // Find pivot in column k, rows k+1..n
        let mut piv = None;
        for (i, row) in h.iter().enumerate().skip(k + 1) {
            if row[k] != 0 {
                piv = Some(i);
                break;
            }
        }
        let piv = match piv {
            Some(i) => i,
            None => continue,
        };
        if piv != k + 1 {
            h.swap(k + 1, piv);
            for row in &mut h {
                row.swap(k + 1, piv);
            }
        }
        let inv_p = inv_mod(h[k + 1][k], p).unwrap();
        for i in (k + 2)..n {
            if h[i][k] == 0 {
                continue;
            }
            let fac = mul_mod_c(h[i][k], inv_p, p, muls);
            // Row_i -= fac * Row_{k+1}
            let piv_row = h[k + 1].clone();
            for (dst, &pv) in h[i].iter_mut().zip(piv_row.iter()).skip(k) {
                let v = mul_mod_c(fac, pv, p, muls);
                *dst = sub_mod(*dst, v, p);
            }
            // Col_{k+1} += fac * Col_i (similarity transform!)
            for row in &mut h {
                let v = mul_mod_c(fac, row[i], p, muls);
                row[k + 1] = add_mod(row[k + 1], v, p);
            }
        }
    }

    // Exact characteristic polynomial of upper Hessenberg matrix via recurrence:
    // p_0 = 1
    // p_m(t) = (t - h[m-1][m-1]) * p_{m-1}(t) - sum_{i=1}^{m-1} (prod_{j=i}^{m-1} h[j][j-1]) * h[i-1][m-1] * p_{i-1}(t)
    let mut polys: Vec<Vec<u64>> = Vec::with_capacity(n + 1);
    polys.push(vec![1u64]);
    for m in 1..=n {
        let diag = h[m - 1][m - 1];
        let prev = &polys[m - 1];
        let mut cur = vec![0u64; m + 1];
        // t * prev - diag * prev
        for (idx, &c) in prev.iter().enumerate() {
            cur[idx + 1] = add_mod(cur[idx + 1], c, p);
            if diag != 0 && c != 0 {
                cur[idx] = sub_mod(cur[idx], mul_mod_c(diag, c, p, muls), p);
            }
        }
        let mut sub_prod = 1u64;
        for i in (1..m).rev() {
            sub_prod = mul_mod_c(sub_prod, h[i][i - 1], p, muls);
            if sub_prod == 0 {
                break;
            }
            let coeff = mul_mod_c(sub_prod, h[i - 1][m - 1], p, muls);
            if coeff != 0 {
                for (idx, &c) in polys[i - 1].iter().enumerate() {
                    if c != 0 {
                        cur[idx] = sub_mod(cur[idx], mul_mod_c(coeff, c, p, muls), p);
                    }
                }
            }
        }
        poly_trim(&mut cur);
        polys.push(cur);
    }
    polys.pop().unwrap()
}

/// Compute nullspace basis of an m x n matrix over F_p.
fn nullspace_fp(mat: &[Vec<u64>], p: u64, muls: &mut u64) -> Vec<Vec<u64>> {
    let m = mat.len();
    if m == 0 {
        return Vec::new();
    }
    let n = mat[0].len();
    let mut a = mat.to_vec();
    let mut pivot_cols = Vec::new();
    let mut r = 0usize;
    for col in 0..n {
        if r >= m {
            break;
        }
        let mut piv = None;
        for (i, row) in a.iter().enumerate().skip(r) {
            if row[col] != 0 {
                piv = Some(i);
                break;
            }
        }
        let piv = match piv {
            Some(i) => i,
            None => continue,
        };
        a.swap(r, piv);
        let inv_v = inv_mod(a[r][col], p).unwrap();
        for cell in a[r].iter_mut().skip(col) {
            if *cell != 0 {
                *cell = mul_mod_c(*cell, inv_v, p, muls);
            }
        }
        for i in 0..m {
            if i == r || a[i][col] == 0 {
                continue;
            }
            let fac = a[i][col];
            let piv_row = a[r].clone();
            for (dst, &pv) in a[i].iter_mut().zip(piv_row.iter()).skip(col) {
                if pv != 0 {
                    *dst = sub_mod(*dst, mul_mod_c(fac, pv, p, muls), p);
                }
            }
        }
        pivot_cols.push(col);
        r += 1;
    }
    let mut is_piv = vec![false; n];
    for &c in &pivot_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::new();
    for free_col in 0..n {
        if is_piv[free_col] {
            continue;
        }
        let mut v = vec![0u64; n];
        v[free_col] = 1;
        for (row_idx, &pcol) in pivot_cols.iter().enumerate() {
            v[pcol] = neg_mod(a[row_idx][free_col], p);
        }
        basis.push(v);
    }
    basis
}

/// Given an exact F_p-root (e1, e2, e3), factor t^3 - e1*t^2 + e2*t - e3 over F_p (with multiplicity).
fn factor_cubic_fp(e1: u64, e2: u64, e3: u64, p: u64, rng: &mut SplitMix64, muls: &mut u64) -> Option<[u64; 3]> {
    let mut poly = vec![neg_mod(e3, p), e2, neg_mod(e1, p), 1];
    let mut roots = Vec::with_capacity(3);
    let distinct = distinct_fp_roots(&poly, p, rng, muls);
    for r in distinct {
        // Divide out (t - r) as many times as it divides poly.
        while poly.len() > 1 {
            // Synthetic division at r
            let mut val = 0u64;
            for &c in poly.iter().rev() {
                val = add_mod(mul_mod_c(val, r, p, muls), c, p);
            }
            if val != 0 {
                break;
            }
            roots.push(r);
            poly = poly_div_exact(poly, &[neg_mod(r, p), 1], p, muls);
        }
    }
    if roots.len() == 3 {
        roots.sort_unstable();
        Some([roots[0], roots[1], roots[2]])
    } else {
        None
    }
}

/// Solve Weil-restricted S_4(e1, e2, e3; x_R) = 0 for all F_p^3 roots (e1, e2, e3)
/// using the exact degree-10 Macaulay matrix + 64x64 multiplication matrix M_{e3}.
pub fn solve_s4_weil_descent_trial(
    curve: &CurveFp3,
    x_r: Fp3,
    plan: &MacaulayPlan,
    rng: &mut SplitMix64,
    muls: &mut u64,
) -> Vec<(u64, u64, u64)> {
    let p = curve.ctx.p;
    let p32 = p as u32;
    let coeffs = s4_sym_coeffs(&curve.ctx, curve.a, curve.b, x_r, muls);

    // Build F_0, F_1, F_2 as sparse arrays of (term_idx, u32 coeff).
    let mut f_sparse: [Vec<(usize, u32)>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for (t, c_fp3) in coeffs.iter().enumerate() {
        for (coord, slot) in f_sparse.iter_mut().enumerate() {
            let v = c_fp3.c[coord] as u32;
            if v != 0 {
                slot.push((t, v));
            }
        }
    }

    // Build and incrementally RREF the degree-10 Macaulay matrix (286 cols, target rank 222).
    // pivots[col] = Some(row) where row[col] == 1 and row[0..col] == 0.
    let mut pivots: Vec<Option<Vec<u32>>> = vec![None; 286];
    let mut rank = 0usize;

    let mut inv_table = vec![0u32; p as usize];
    for (i, slot) in inv_table.iter_mut().enumerate().skip(1) {
        *slot = inv_mod(i as u64, p).unwrap() as u32;
    }

    'build: for terms in &f_sparse {
        for targets in &plan.shift_targets {
            let mut row = vec![0u32; 286];
            let mut min_col = 286usize;
            for &(t, val) in terms {
                let col = targets[t];
                row[col] = val;
                if col < min_col {
                    min_col = col;
                }
            }
            let mut col = min_col;
            while col < 286 {
                let val = row[col];
                if val != 0 {
                    if let Some(ref prow) = pivots[col] {
                        let fac = p32 - val;
                        for k in col..286 {
                            let pv = prow[k];
                            if pv != 0 {
                                *muls += 1;
                                row[k] = (row[k] + fac * pv) % p32;
                            }
                        }
                    } else {
                        let inv_v = inv_table[val as usize];
                        for cell in row.iter_mut().skip(col) {
                            if *cell != 0 {
                                *muls += 1;
                                *cell = (*cell * inv_v) % p32;
                            }
                        }
                        pivots[col] = Some(row);
                        rank += 1;
                        if rank == 222 {
                            break 'build;
                        }
                        break;
                    }
                }
                col += 1;
            }
        }
    }

    // Standard basis columns (not pivots).
    let std_cols: Vec<usize> = (0..286).filter(|&c| pivots[c].is_none()).collect();
    let d_quot = std_cols.len();
    if d_quot == 0 || d_quot > 64 {
        return Vec::new();
    }
    // Verify all standard monomials have degree <= 9 so e3*m stays inside degree <= 10.
    if std_cols.iter().any(|&c| plan.mul_e3[c].is_none()) {
        return Vec::new();
    }

    // Back-substitute pivots from right to left so every pivot row is expressed purely in std_cols.
    let pivot_cols: Vec<usize> = (0..286).filter(|&c| pivots[c].is_some()).collect();
    for &c in pivot_cols.iter().rev() {
        let prow = pivots[c].as_ref().unwrap().clone();
        for &c2 in &pivot_cols {
            if c2 >= c {
                break;
            }
            let r2 = pivots[c2].as_mut().unwrap();
            let val = r2[c];
            if val != 0 {
                let fac = p32 - val;
                r2[c] = 0;
                for k in (c + 1)..286 {
                    let pv = prow[k];
                    if pv != 0 {
                        *muls += 1;
                        r2[k] = (r2[k] + fac * pv) % p32;
                    }
                }
            }
        }
    }

    let mut std_pos = vec![usize::MAX; 286];
    for (idx, &c) in std_cols.iter().enumerate() {
        std_pos[c] = idx;
    }

    let pos_one = std_pos[plan.col_one];
    let pos_e1 = std_pos[plan.col_e1];
    let pos_e2 = std_pos[plan.col_e2];
    let pos_e3 = std_pos[plan.col_e3];
    if pos_one == usize::MAX || pos_e1 == usize::MAX || pos_e2 == usize::MAX || pos_e3 == usize::MAX
    {
        return Vec::new();
    }

    // Build multiplication matrix M_var where column j is the normal form of var * std_mons[j].
    // Note: evaluation functional ev(m) is a right eigenvector of M_var^T!
    let build_mul_t = |mul_map: &[Option<usize>]| -> Vec<Vec<u64>> {
        let mut mt = vec![vec![0u64; d_quot]; d_quot];
        for (j, &scol) in std_cols.iter().enumerate() {
            let target = mul_map[scol].unwrap();
            if std_pos[target] != usize::MAX {
                mt[j][std_pos[target]] = 1;
            } else if let Some(ref prow) = pivots[target] {
                for (i, &st_c) in std_cols.iter().enumerate() {
                    let v = prow[st_c] as u64;
                    if v != 0 {
                        mt[j][i] = neg_mod(v, p);
                    }
                }
            }
        }
        mt
    };

    let m_e3_t = build_mul_t(&plan.mul_e3);
    let chi = charpoly_hessenberg(&m_e3_t, p, muls);
    let e3_roots = distinct_fp_roots(&chi, p, rng, muls);
    if e3_roots.is_empty() {
        return Vec::new();
    }

    let mut m_e2_t_opt: Option<Vec<Vec<u64>>> = None;
    let mut solutions = Vec::new();

    for lam in e3_roots {
        let mut shifted = m_e3_t.clone();
        for (i, row) in shifted.iter_mut().enumerate() {
            row[i] = sub_mod(row[i], lam, p);
        }
        let ker = nullspace_fp(&shifted, p, muls);
        if ker.len() == 1 {
            let w = &ker[0];
            if w[pos_one] != 0 {
                let inv_w0 = inv_mod(w[pos_one], p).unwrap();
                let e1 = mul_mod_c(w[pos_e1], inv_w0, p, muls);
                let e2 = mul_mod_c(w[pos_e2], inv_w0, p, muls);
                let e3 = mul_mod_c(w[pos_e3], inv_w0, p, muls);
                solutions.push((e1, e2, e3));
            }
        } else if ker.len() > 1 && ker.len() <= 8 {
            // Split repeated e3 eigenspace by restricting M_{e2}^T to ker.
            let m_e2_t = m_e2_t_opt.get_or_insert_with(|| build_mul_t(&plan.mul_e2));
            let kdim = ker.len();
            // Solve ker^T * coords = M_{e2}^T * ker[j] via a quick coordinate extraction.
            // Pick kdim independent pivot rows of ker.
            let mut basis_mat = vec![vec![0u64; kdim]; d_quot];
            for r in 0..d_quot {
                for c in 0..kdim {
                    basis_mat[r][c] = ker[c][r];
                }
            }
            // Find kdim pivot rows by running Gaussian elimination on ker (kdim x d_quot).
            let mut k_copy = ker.clone();
            let mut piv_coords = Vec::with_capacity(kdim);
            let mut rr = 0usize;
            for col in 0..d_quot {
                if rr >= kdim {
                    break;
                }
                if let Some(piv) = (rr..kdim).find(|&i| k_copy[i][col] != 0) {
                    k_copy.swap(rr, piv);
                    let inv_v = inv_mod(k_copy[rr][col], p).unwrap();
                    for cell in k_copy[rr].iter_mut().skip(col) {
                        *cell = mul_mod_c(*cell, inv_v, p, muls);
                    }
                    for i in 0..kdim {
                        if i != rr && k_copy[i][col] != 0 {
                            let fac = k_copy[i][col];
                            let piv_row = k_copy[rr].clone();
                            for (dst, &pv) in k_copy[i].iter_mut().zip(piv_row.iter()).skip(col) {
                                *dst = sub_mod(*dst, mul_mod_c(fac, pv, p, muls), p);
                            }
                        }
                    }
                    piv_coords.push(col);
                    rr += 1;
                }
            }
            if piv_coords.len() == kdim {
                // Now k_copy[c] has k_copy[c][piv_coords[c]] == 1 and 0 on other piv_coords!
                // Compute restricted kdim x kdim matrix R of M_{e2}^T on basis k_copy.
                let mut rest = vec![vec![0u64; kdim]; kdim];
                for c in 0..kdim {
                    let mut mv = vec![0u64; d_quot];
                    for (r, row) in m_e2_t.iter().enumerate() {
                        let mut acc = 0u64;
                        for (j, &val) in row.iter().enumerate() {
                            if val != 0 && k_copy[c][j] != 0 {
                                acc = add_mod(acc, mul_mod_c(val, k_copy[c][j], p, muls), p);
                            }
                        }
                        mv[r] = acc;
                    }
                    for r in 0..kdim {
                        rest[r][c] = mv[piv_coords[r]];
                    }
                }
                let chi2 = charpoly_hessenberg(&rest, p, muls);
                let e2_roots = distinct_fp_roots(&chi2, p, rng, muls);
                for mu in e2_roots {
                    let mut sh2 = rest.clone();
                    for (i, row) in sh2.iter_mut().enumerate() {
                        row[i] = sub_mod(row[i], mu, p);
                    }
                    let ker2 = nullspace_fp(&sh2, p, muls);
                    if ker2.len() == 1 {
                        let mut w = vec![0u64; d_quot];
                        for (c, &alpha) in ker2[0].iter().enumerate() {
                            if alpha != 0 {
                                for j in 0..d_quot {
                                    w[j] = add_mod(w[j], mul_mod_c(alpha, k_copy[c][j], p, muls), p);
                                }
                            }
                        }
                        if w[pos_one] != 0 {
                            let inv_w0 = inv_mod(w[pos_one], p).unwrap();
                            let e1 = mul_mod_c(w[pos_e1], inv_w0, p, muls);
                            let e2 = mul_mod_c(w[pos_e2], inv_w0, p, muls);
                            let e3 = mul_mod_c(w[pos_e3], inv_w0, p, muls);
                            solutions.push((e1, e2, e3));
                        }
                    }
                }
            }
        }
    }

    // Filter to exact roots satisfying F_0 = F_1 = F_2 = 0.
    let mut verified = Vec::new();
    for (e1, e2, e3) in solutions {
        let mut p1 = [1u64; 5];
        let mut p2 = [1u64; 5];
        let mut p3 = [1u64; 5];
        for i in 1..5 {
            p1[i] = mul_mod(p1[i - 1], e1, p);
            p2[i] = mul_mod(p2[i - 1], e2, p);
            p3[i] = mul_mod(p3[i - 1], e3, p);
        }
        let mut ok = true;
        for terms in &f_sparse {
            let mut acc = 0u64;
            for &(t, cval) in terms {
                let (a, b, c) = S4_MONS[t];
                let mon_v = mul_mod(mul_mod(p1[a], p2[b], p), p3[c], p);
                acc = add_mod(acc, mul_mod(cval as u64, mon_v, p), p);
            }
            if acc != 0 {
                ok = false;
                break;
            }
        }
        if ok && !verified.contains(&(e1, e2, e3)) {
            verified.push((e1, e2, e3));
        }
    }
    verified
}

/// Eliminate first `fb_len` columns of `rows` (each of length `fb_len + 2`, representing
/// sum_{i<fb_len} row[i]*P_i + row[fb_len]*G + row[fb_len+1]*Q == O mod N) and return k = -cG / cQ mod N.
pub fn solve_relation_matrix_mod_n(rows: &[Vec<u64>], fb_len: usize, order: u64, muls: &mut u64) -> Option<u64> {
    let mut mat = rows.to_vec();
    let num_rows = mat.len();
    let mut r = 0usize;
    for col in 0..fb_len {
        if r >= num_rows {
            break;
        }
        let piv = match (r..num_rows).find(|&i| mat[i][col] != 0) {
            Some(i) => i,
            None => continue,
        };
        mat.swap(r, piv);
        let inv_v = inv_mod(mat[r][col], order)?;
        for cell in mat[r].iter_mut().skip(col) {
            if *cell != 0 {
                *cell = mul_mod_c(*cell, inv_v, order, muls);
            }
        }
        for i in (r + 1)..num_rows {
            if mat[i][col] == 0 {
                continue;
            }
            let fac = mat[i][col];
            let piv_row = mat[r].clone();
            for (dst, &pv) in mat[i].iter_mut().zip(piv_row.iter()).skip(col) {
                if pv != 0 {
                    *dst = sub_mod(*dst, mul_mod_c(fac, pv, order, muls), order);
                }
            }
        }
        r += 1;
    }
    // Check reduced rows r..num_rows for a non-degenerate relation cG*G + cQ*Q == O.
    for row in mat.iter().skip(r) {
        let all_zero_fb = row[..fb_len].iter().all(|&v| v == 0);
        if all_zero_fb && row[fb_len + 1] != 0 {
            let inv_cq = inv_mod(row[fb_len + 1], order)?;
            let k = mul_mod(neg_mod(row[fb_len], order), inv_cq, order);
            return Some(k);
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct GaudryS4SolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub frob_fixed_count: usize,
    pub frob_on_curve_count: usize,
    pub trials: u64,
    pub relations: usize,
    pub group_ops: u64,
    pub fp_muls: u64,
    pub la_muls: u64,
    pub wall_us: u64,
}

/// Canonical y-choice in F_{p^3} for factor-base representative (x, y) modulo +-.
fn canon_y_fp3(ctx: &Fp3Ctx, y: Fp3) -> Fp3 {
    let ny = ctx.neg(y);
    if y.c <= ny.c { y } else { ny }
}

/// Run live Gaudry-Diem S_4 Weil-descent index calculus on a native non-subfield curve E/F_{p^3}.
pub fn solve_gaudry_s4_fp3(
    curve: &CurveFp3,
    order: u64,
    g_pt: PtFp3,
    q_pt: PtFp3,
    extra_rels: usize,
    plan: &MacaulayPlan,
    rng: &mut SplitMix64,
) -> GaudryS4SolveResult {
    let t0 = Instant::now();
    let p = curve.ctx.p;
    let mut gops = 0u64;
    let mut fp_muls = 0u64;

    // Enumerate F_p-abscissa factor base B_sub = {P in E(F_{p^3}) : x(P) in F_p} / +-.
    let mut fb_pts: Vec<PtFp3> = Vec::new();
    let mut x_to_fb: HashMap<u64, usize> = HashMap::new();
    let mut frob_fixed_count = 0usize;
    let mut frob_on_curve_count = 0usize;

    for x in 0..p {
        let xf = curve.ctx.from_fp(x);
        let rhs = curve.rhs(xf);
        if rhs.c == [0, 0, 0] {
            continue;
        }
        if let Some(y_raw) = curve.ctx.sqrt(rhs) {
            let y = canon_y_fp3(&curve.ctx, y_raw);
            let pt = PtFp3::Aff(xf, y);
            let fpt = curve.frob(pt);
            if curve.on_curve(fpt) {
                frob_on_curve_count += 1;
            }
            if fpt == pt || fpt == curve.neg(pt) {
                frob_fixed_count += 1;
            }
            let idx = fb_pts.len();
            fb_pts.push(pt);
            x_to_fb.insert(x, idx);
        }
    }
    let fb_len = fb_pts.len();
    let target_rels = fb_len + extra_rels;

    // Collect relations via live S_4 Weil-descent Macaulay solving.
    let mut rel_rows: Vec<Vec<u64>> = Vec::with_capacity(target_rels + 8);
    let mut trials = 0u64;

    loop {
        while rel_rows.len() < target_rels {
            trials += 1;
            let a = rng.gen_range(order - 1) + 1;
            let b = rng.gen_range(order - 1) + 1;
            // Compute R = a*G + b*Q (counting group ops and F_p muls)
            let ag = scalar_mul_fp3_c(curve, g_pt, a, &mut gops, &mut fp_muls);
            let bq = scalar_mul_fp3_c(curve, q_pt, b, &mut gops, &mut fp_muls);
            let r_pt = curve.add_c(ag, bq, &mut gops, &mut fp_muls);
            let x_r = match r_pt {
                PtFp3::Inf => continue,
                PtFp3::Aff(x, _) => x,
            };

            let roots_e = solve_s4_weil_descent_trial(curve, x_r, plan, rng, &mut fp_muls);
            let mut found_rel = false;
            for (e1, e2, e3) in roots_e {
                if let Some([x1, x2, x3]) = factor_cubic_fp(e1, e2, e3, p, rng, &mut fp_muls) {
                    if let (Some(&i1), Some(&i2), Some(&i3)) =
                        (x_to_fb.get(&x1), x_to_fb.get(&x2), x_to_fb.get(&x3))
                    {
                        let p1 = fb_pts[i1];
                        let p2 = fb_pts[i2];
                        let p3 = fb_pts[i3];
                        let neg_p2 = curve.neg(p2);
                        let neg_p3 = curve.neg(p3);
                        let neg_r = curve.neg(r_pt);

                        // Check all 4 relative sign combos (+1, s2, s3) against +R and -R.
                        'signs: for (s2, q2) in [(1i8, p2), (-1i8, neg_p2)] {
                            let s12 = curve.add_c(p1, q2, &mut gops, &mut fp_muls);
                            for (s3, q3) in [(1i8, p3), (-1i8, neg_p3)] {
                                let sum_pt = curve.add_c(s12, q3, &mut gops, &mut fp_muls);
                                let global_sign = if sum_pt == r_pt {
                                    1i8
                                } else if sum_pt == neg_r {
                                    -1i8
                                } else {
                                    0i8
                                };
                                if global_sign != 0 {
                                    // global_sign * (P_i1 + s2*P_i2 + s3*P_i3) == a*G + b*Q
                                    // => gs*P_i1 + (gs*s2)*P_i2 + (gs*s3)*P_i3 - a*G - b*Q == O
                                    let mut row = vec![0u64; fb_len + 2];
                                    let add_signed = |slot: &mut u64, s: i8| {
                                        if s > 0 {
                                            *slot = add_mod(*slot, 1, order);
                                        } else {
                                            *slot = sub_mod(*slot, 1, order);
                                        }
                                    };
                                    add_signed(&mut row[i1], global_sign);
                                    add_signed(&mut row[i2], global_sign * s2);
                                    add_signed(&mut row[i3], global_sign * s3);
                                    row[fb_len] = neg_mod(a, order);
                                    row[fb_len + 1] = neg_mod(b, order);
                                    rel_rows.push(row);
                                    found_rel = true;
                                    break 'signs;
                                }
                            }
                        }
                        if found_rel {
                            break;
                        }
                    }
                }
            }
        }

        let mut la_muls = 0u64;
        if let Some(k_rec) = solve_relation_matrix_mod_n(&rel_rows, fb_len, order, &mut la_muls) {
            let check_pt = curve.scalar_mul(g_pt, k_rec as u128);
            let verified = check_pt == q_pt;
            let wall_us = t0.elapsed().as_micros() as u64;
            return GaudryS4SolveResult {
                k_rec,
                verified,
                fb_size: fb_len,
                frob_fixed_count,
                frob_on_curve_count,
                trials,
                relations: rel_rows.len(),
                group_ops: gops,
                fp_muls: fp_muls + la_muls,
                la_muls,
                wall_us,
            };
        }
        // Need 2 more relations if rank was slightly short.
        let need = rel_rows.len() + 2;
        while rel_rows.len() < need {
            trials += 1;
            let a = rng.gen_range(order - 1) + 1;
            let b = rng.gen_range(order - 1) + 1;
            let ag = scalar_mul_fp3_c(curve, g_pt, a, &mut gops, &mut fp_muls);
            let bq = scalar_mul_fp3_c(curve, q_pt, b, &mut gops, &mut fp_muls);
            let r_pt = curve.add_c(ag, bq, &mut gops, &mut fp_muls);
            let x_r = match r_pt {
                PtFp3::Inf => continue,
                PtFp3::Aff(x, _) => x,
            };
            let roots_e = solve_s4_weil_descent_trial(curve, x_r, plan, rng, &mut fp_muls);
            for (e1, e2, e3) in roots_e {
                if let Some([x1, x2, x3]) = factor_cubic_fp(e1, e2, e3, p, rng, &mut fp_muls) {
                    if let (Some(&i1), Some(&i2), Some(&i3)) =
                        (x_to_fb.get(&x1), x_to_fb.get(&x2), x_to_fb.get(&x3))
                    {
                        let p1 = fb_pts[i1];
                        let p2 = fb_pts[i2];
                        let p3 = fb_pts[i3];
                        let neg_p2 = curve.neg(p2);
                        let neg_p3 = curve.neg(p3);
                        let neg_r = curve.neg(r_pt);
                        let mut hit = false;
                        's2: for (s2, q2) in [(1i8, p2), (-1i8, neg_p2)] {
                            let s12 = curve.add_c(p1, q2, &mut gops, &mut fp_muls);
                            for (s3, q3) in [(1i8, p3), (-1i8, neg_p3)] {
                                let sum_pt = curve.add_c(s12, q3, &mut gops, &mut fp_muls);
                                let gs = if sum_pt == r_pt {
                                    1i8
                                } else if sum_pt == neg_r {
                                    -1i8
                                } else {
                                    0i8
                                };
                                if gs != 0 {
                                    let mut row = vec![0u64; fb_len + 2];
                                    let add_signed = |slot: &mut u64, s: i8| {
                                        if s > 0 {
                                            *slot = add_mod(*slot, 1, order);
                                        } else {
                                            *slot = sub_mod(*slot, 1, order);
                                        }
                                    };
                                    add_signed(&mut row[i1], gs);
                                    add_signed(&mut row[i2], gs * s2);
                                    add_signed(&mut row[i3], gs * s3);
                                    row[fb_len] = neg_mod(a, order);
                                    row[fb_len + 1] = neg_mod(b, order);
                                    rel_rows.push(row);
                                    hit = true;
                                    break 's2;
                                }
                            }
                        }
                        if hit {
                            break;
                        }
                    }
                }
            }
        }
    }
}

fn scalar_mul_fp3_c(
    curve: &CurveFp3,
    pt: PtFp3,
    mut k: u64,
    gops: &mut u64,
    muls: &mut u64,
) -> PtFp3 {
    let mut acc = PtFp3::Inf;
    let mut base = pt;
    while k > 0 {
        if k & 1 == 1 {
            acc = curve.add_c(acc, base, gops, muls);
        }
        base = curve.add_c(base, base, gops, muls);
        k >>= 1;
    }
    acc
}
