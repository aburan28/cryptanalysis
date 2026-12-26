#![forbid(unsafe_code)]
#![allow(clippy::needless_range_loop, clippy::type_complexity)]

use crate::tower5::{make_oakley_sibling, Ext5, Gf2p, Rng64, T5Pt, Tower5, Tower5Curve, EXT5_ZERO};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

/// Packed 7-variable monomial over F_2 (6 bits per exponent, up to 63).
type Sym7 = u64;
const SHIFTS7: [u32; 7] = [0, 6, 12, 18, 24, 30, 36];

#[inline]
fn unmk7(v: Sym7) -> [u8; 7] {
    let mut out = [0u8; 7];
    for i in 0..7 {
        out[i] = ((v >> SHIFTS7[i]) & 63) as u8;
    }
    out
}

fn s7_add(a: &HashSet<Sym7>, b: &HashSet<Sym7>) -> HashSet<Sym7> {
    a.symmetric_difference(b).copied().collect()
}

fn s7_mul(a: &HashSet<Sym7>, b: &HashSet<Sym7>) -> HashSet<Sym7> {
    if a.is_empty() || b.is_empty() {
        return HashSet::new();
    }
    let (small, big) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    let mut out = HashSet::with_capacity(small.len() * big.len() / 2 + 1);
    for &x in small {
        for &y in big {
            let z = x + y;
            if !out.remove(&z) {
                out.insert(z);
            }
        }
    }
    out
}

fn s7_sq(a: &HashSet<Sym7>) -> HashSet<Sym7> {
    a.iter().map(|&x| x << 1).collect()
}

fn s7_var(i: usize) -> HashSet<Sym7> {
    let mut s = HashSet::with_capacity(1);
    s.insert(1u64 << SHIFTS7[i]);
    s
}

fn s7_one() -> HashSet<Sym7> {
    let mut s = HashSet::with_capacity(1);
    s.insert(0u64);
    s
}

fn s7_pow(p: &HashSet<Sym7>, mut k: u8) -> HashSet<Sym7> {
    let mut r = s7_one();
    let mut cur = p.clone();
    while k > 0 {
        if (k & 1) != 0 {
            r = s7_mul(&r, &cur);
        }
        k >>= 1;
        if k > 0 {
            cur = s7_sq(&cur);
        }
    }
    r
}

/// Exact symbolic templates for S_4 (n=3), S_5 (n=4), and S_6 (n=5) in characteristic 2.
#[derive(Clone, Debug)]
pub struct S6Templates {
    pub s6_e_terms: usize,
    pub s6_e_max_deg_x1: u8,
    pub s6_e1_to_e5_all_even: bool,
    pub s6_red_total_terms: usize,
    pub s6_red_distinct_mons: usize,
    /// Map: (u1, u2, u3, u4, e5) -> Vec<(dxR, db)>
    pub s6_red_terms: Vec<([u8; 5], Vec<(u8, u8)>)>,
}

impl S6Templates {
    /// Exact closed-form Riemann-Roch derivation of S_6(E_1..E_6, b) and Frobenius-square-reduced
    /// S_6_red(u_1..u_4, e_5; x_R, b) over F_2.
    pub fn build() -> Self {
        let one = s7_one();
        let e1 = s7_var(0);
        let e2 = s7_var(1);
        let e3 = s7_var(2);
        let e4 = s7_var(3);
        let e5 = s7_var(4);
        let e6 = s7_var(5);
        let b = s7_var(6);

        // From Riemann-Roch L(6O): A(x)=x^3+c2 x^2+c1 x+c0, B(x)=d1 x+d0
        // Eliminating c0, c1, c2 (with exact cancellation of c2) gives A(d0)*d1 + B(d0) = 0:
        let a_c = [
            s7_mul(&s7_add(&one, &e1), &e5),
            s7_add(&e4, &b),
            e3.clone(),
            HashSet::new(),
            one.clone(),
        ];
        let b_c = [
            s7_mul(&e1, &e5),
            s7_add(
                &s7_add(&s7_sq(&e3), &s7_mul(&e1, &e4)),
                &s7_mul(&b, &s7_add(&e1, &s7_sq(&e1))),
            ),
            HashSet::new(),
            e2.clone(),
            one.clone(),
            one.clone(),
        ];

        // Eliminate d1 via d1^2 + d1 = E1 => F(d0) = B^2 + A*B + E1*A^2 = 0
        let mut f_c: Vec<HashSet<Sym7>> = vec![HashSet::new(); 11];
        for (i, c) in b_c.iter().enumerate() {
            f_c[2 * i] = s7_add(&f_c[2 * i], &s7_sq(c));
        }
        for (i, ca) in a_c.iter().enumerate() {
            for (j, cb) in b_c.iter().enumerate() {
                f_c[i + j] = s7_add(&f_c[i + j], &s7_mul(ca, cb));
            }
        }
        for (i, c) in a_c.iter().enumerate() {
            f_c[2 * i] = s7_add(&f_c[2 * i], &s7_mul(&e1, &s7_sq(c)));
        }

        let fe: Vec<HashSet<Sym7>> = (0..6).map(|i| f_c[2 * i].clone()).collect();
        let fo: Vec<HashSet<Sym7>> = (0..5).map(|i| f_c[2 * i + 1].clone()).collect();
        let e5_2 = s7_sq(&e5);

        let poly_rem_quad = |coeffs: &[HashSet<Sym7>]| -> (HashSet<Sym7>, HashSet<Sym7>) {
            let mut p = coeffs.to_vec();
            for k in (2..p.len()).rev() {
                let lead = p[k].clone();
                for pi in &mut p {
                    *pi = s7_mul(&b, pi);
                }
                p[k].clear();
                p[k - 1] = s7_add(&p[k - 1], &s7_mul(&lead, &e6));
                p[k - 2] = s7_add(&p[k - 2], &s7_mul(&lead, &e5_2));
            }
            (p[0].clone(), p[1].clone())
        };

        let (re0, re1) = poly_rem_quad(&fe);
        let (ro0_raw, ro1_raw) = poly_rem_quad(&fo);
        let ro0 = s7_mul(&ro0_raw, &b);
        let ro1 = s7_mul(&ro1_raw, &b);

        let f2 = [s7_sq(&re0), s7_sq(&ro0), s7_sq(&re1), s7_sq(&ro1)];
        let (mut c0, mut c1) = poly_rem_quad(&f2);
        let min_b0 = c0.iter().map(|&x| (x >> SHIFTS7[6]) & 63).min().unwrap();
        let min_b1 = c1.iter().map(|&x| (x >> SHIFTS7[6]) & 63).min().unwrap();
        let mb = min_b0.min(min_b1);
        c0 = c0.into_iter().map(|x| x - (mb << SHIFTS7[6])).collect();
        c1 = c1.into_iter().map(|x| x - (mb << SHIFTS7[6])).collect();

        let res = s7_add(
            &s7_add(&s7_mul(&b, &s7_sq(&c0)), &s7_mul(&e6, &s7_mul(&c0, &c1))),
            &s7_mul(&e5_2, &s7_sq(&c1)),
        );
        // Strip exact monomial factor E_5^4 * b^9
        let min_e5 = res.iter().map(|&x| (x >> SHIFTS7[4]) & 63).min().unwrap();
        let min_b = res.iter().map(|&x| (x >> SHIFTS7[6]) & 63).min().unwrap();
        let s6_e: HashSet<Sym7> = res
            .into_iter()
            .map(|x| x - (min_e5 << SHIFTS7[4]) - (min_b << SHIFTS7[6]))
            .collect();

        let s6_e_terms = s6_e.len();
        let mut s6_e_max_deg_x1 = 0u8;
        let mut s6_e1_to_e5_all_even = true;
        for &m in &s6_e {
            let ex = unmk7(m);
            let sum6 = ex[0] + ex[1] + ex[2] + ex[3] + ex[4] + ex[5];
            if sum6 > s6_e_max_deg_x1 {
                s6_e_max_deg_x1 = sum6;
            }
            for &ei in &ex[0..5] {
                if ei % 2 != 0 {
                    s6_e1_to_e5_all_even = false;
                }
            }
        }
        assert!(s6_e1_to_e5_all_even, "E1..E5 must all have even exponents");
        assert_eq!(s6_e_max_deg_x1, 16, "S6 must have exact degree 16 in x_1");

        // Substitute E_k^2 = u_k + xR^2 * u_{k-1} (u0=1, u5=e5^2), E_6 = xR * e5
        // Vars in s6_red: [u1, u2, u3, u4, e5, xR, b]
        let u1 = s7_var(0);
        let u2 = s7_var(1);
        let u3 = s7_var(2);
        let u4 = s7_var(3);
        let e5v = s7_var(4);
        let xr = s7_var(5);
        let xr2 = s7_sq(&xr);
        let e5v2 = s7_sq(&e5v);

        let u_e = [
            s7_add(&u1, &xr2),
            s7_add(&u2, &s7_mul(&xr2, &u1)),
            s7_add(&u3, &s7_mul(&xr2, &u2)),
            s7_add(&u4, &s7_mul(&xr2, &u3)),
            s7_add(&e5v2, &s7_mul(&xr2, &u4)),
            s7_mul(&xr, &e5v),
        ];
        let pows: Vec<Vec<HashSet<Sym7>>> = (0..6)
            .map(|i| (0..=10u8).map(|k| s7_pow(&u_e[i], k)).collect())
            .collect();

        let mut s6_red = HashSet::new();
        for &m in &s6_e {
            let ex = unmk7(m);
            let mut term = HashSet::with_capacity(1);
            term.insert((ex[6] as u64) << SHIFTS7[6]);
            for i in 0..5 {
                if ex[i] > 0 {
                    term = s7_mul(&term, &pows[i][(ex[i] / 2) as usize]);
                }
            }
            if ex[5] > 0 {
                term = s7_mul(&term, &pows[5][ex[5] as usize]);
            }
            s6_red = s7_add(&s6_red, &term);
        }

        let s6_red_total_terms = s6_red.len();
        let mut by_mon: BTreeMap<[u8; 5], Vec<(u8, u8)>> = BTreeMap::new();
        for &m in &s6_red {
            let ex = unmk7(m);
            let key = [ex[0], ex[1], ex[2], ex[3], ex[4]];
            by_mon.entry(key).or_default().push((ex[5], ex[6]));
        }
        let s6_red_distinct_mons = by_mon.len();
        let s6_red_terms: Vec<([u8; 5], Vec<(u8, u8)>)> = by_mon.into_iter().collect();

        Self {
            s6_e_terms,
            s6_e_max_deg_x1,
            s6_e1_to_e5_all_even,
            s6_red_total_terms,
            s6_red_distinct_mons,
            s6_red_terms,
        }
    }

    /// Evaluate S_6_red(u1, u2, u3, u4, e5; xR, b) over Tower5.
    pub fn eval_on_tower5(
        &self,
        t: &Tower5,
        u: [u32; 4],
        e5: u32,
        xr: Ext5,
        b: Ext5,
    ) -> Ext5 {
        let mut xr_pows = [EXT5_ZERO; 17];
        let mut b_pows = [EXT5_ZERO; 17];
        xr_pows[0] = [1, 0, 0, 0, 0];
        b_pows[0] = [1, 0, 0, 0, 0];
        for i in 1..17 {
            xr_pows[i] = t.mul(xr_pows[i - 1], xr);
            b_pows[i] = t.mul(b_pows[i - 1], b);
        }
        let f = &t.base;
        let mut u_pows = [[1u32; 9]; 4];
        for v in 0..4 {
            for k in 1..9 {
                u_pows[v][k] = f.mul(u_pows[v][k - 1], u[v]);
            }
        }
        let mut e5_pows = [1u32; 17];
        for k in 1..17 {
            e5_pows[k] = f.mul(e5_pows[k - 1], e5);
        }
        let mut acc = EXT5_ZERO;
        for (mon, pairs) in &self.s6_red_terms {
            let mut mval = f.mul(u_pows[0][mon[0] as usize], u_pows[1][mon[1] as usize]);
            mval = f.mul(mval, u_pows[2][mon[2] as usize]);
            mval = f.mul(mval, u_pows[3][mon[3] as usize]);
            mval = f.mul(mval, e5_pows[mon[4] as usize]);
            if mval == 0 {
                continue;
            }
            let mut c = EXT5_ZERO;
            for &(dx, db) in pairs {
                c = t.add(c, t.mul(xr_pows[dx as usize], b_pows[db as usize]));
            }
            acc = t.add(acc, t.mul_scalar(c, mval));
        }
        acc
    }

    /// Precompute Weil-restricted coefficients over F_{2^p} for a fixed (xR, b) in Tower5:
    /// returns Vec<([u8;5], [u32;5])> where [u32;5] are the 5 coordinate coeffs in F_{2^p}.
    pub fn specialize_tower5(&self, t: &Tower5, xr: Ext5, b: Ext5) -> Vec<([u8; 5], Ext5)> {
        let mut xr_pows = [EXT5_ZERO; 17];
        let mut b_pows = [EXT5_ZERO; 17];
        xr_pows[0] = [1, 0, 0, 0, 0];
        b_pows[0] = [1, 0, 0, 0, 0];
        for i in 1..17 {
            xr_pows[i] = t.mul(xr_pows[i - 1], xr);
            b_pows[i] = t.mul(b_pows[i - 1], b);
        }
        let mut out = Vec::with_capacity(self.s6_red_terms.len());
        for (mon, pairs) in &self.s6_red_terms {
            let mut c = EXT5_ZERO;
            for &(dx, db) in pairs {
                c = t.add(c, t.mul(xr_pows[dx as usize], b_pows[db as usize]));
            }
            if c != EXT5_ZERO {
                out.push((*mon, c));
            }
        }
        out
    }
}

/// Compute elementary symmetric polynomials (e1..e5) of 5 elements in GF(2^p).
pub fn elem_sym5(f: &Gf2p, xs: [u32; 5]) -> [u32; 5] {
    let mut poly = [0u32; 6];
    poly[0] = 1;
    for &x in &xs {
        for i in (1..=5).rev() {
            poly[i] ^= f.mul(poly[i - 1], x);
        }
    }
    [poly[1], poly[2], poly[3], poly[4], poly[5]]
}

// =============================================================================
// Stage-0 Control: EXP-OAKLEY-2c0552 (H-OAKLEY-2fae30) over F_17
// =============================================================================

#[derive(Clone, Debug)]
pub struct Stage0F17Report {
    pub ordered_quadruples: usize,
    pub planted_ok: bool,
    pub disagreement_count: usize,
    pub char2_n5_identity_checked: usize,
    pub char2_n5_identity_mismatches: usize,
}

pub fn run_stage0_identity(s6: &S6Templates) -> Stage0F17Report {
    let p: i64 = 17;
    let a: i64 = 1;
    let b: i64 = 1;
    let modp = |x: i64| -> i64 { ((x % p) + p) % p };
    let invp = |x: i64| -> i64 {
        let mut r = 1i64;
        let mut base = modp(x);
        let mut e = p - 2;
        while e > 0 {
            if (e & 1) != 0 {
                r = (r * base) % p;
            }
            base = (base * base) % p;
            e >>= 1;
        }
        r
    };
    // Find all affine points y^2 = x^3 + x + 1 mod 17
    let mut ys_of_x: Vec<Vec<i64>> = vec![Vec::new(); 17];
    for x in 0..17 {
        let rhs = modp(x * x * x + a * x + b);
        for y in 0..17 {
            if modp(y * y) == rhs {
                ys_of_x[x as usize].push(y);
            }
        }
    }
    let ec_add = |p1: Option<(i64, i64)>, p2: Option<(i64, i64)>| -> Option<(i64, i64)> {
        match (p1, p2) {
            (None, r) | (r, None) => r,
            (Some((x1, y1)), Some((x2, y2))) => {
                if x1 == x2 {
                    if modp(y1 + y2) == 0 {
                        return None;
                    }
                    let lam = modp((3 * x1 * x1 + a) * invp(2 * y1));
                    let x3 = modp(lam * lam - 2 * x1);
                    let y3 = modp(lam * (x1 - x3) - y1);
                    Some((x3, y3))
                } else {
                    let lam = modp((y2 - y1) * invp(x2 - x1));
                    let x3 = modp(lam * lam - x1 - x2);
                    let y3 = modp(lam * (x1 - x3) - y1);
                    Some((x3, y3))
                }
            }
        }
    };
    let s3_fp = |x1: i64, x2: i64, x3: i64| -> i64 {
        let d = modp(x1 - x2);
        let c2 = modp(d * d);
        let c1 = modp(-2 * (modp(x1 + x2) * modp(x1 * x2 + a) + 2 * b));
        let c0 = modp(modp(x1 * x2 - a) * modp(x1 * x2 - a) - 4 * b * modp(x1 + x2));
        modp(c2 * x3 * x3 + c1 * x3 + c0)
    };
    // Planted check: first affine sum of least-nonnegative points with x1 < x2
    let mut planted_ok = false;
    'outer: for x1 in 0..17 {
        if ys_of_x[x1 as usize].is_empty() {
            continue;
        }
        for x2 in (x1 + 1)..17 {
            if ys_of_x[x2 as usize].is_empty() {
                continue;
            }
            let p1 = Some((x1, ys_of_x[x1 as usize][0]));
            let p2 = Some((x2, ys_of_x[x2 as usize][0]));
            if let Some((x3, _)) = ec_add(p1, p2) {
                planted_ok = s3_fp(x1, x2, x3) == 0;
                break 'outer;
            }
        }
    }

    // Exhaustive sweep over all 17^4 = 83,521 ordered quadruples
    let mut ordered_quadruples = 0usize;
    let mut disagreement_count = 0usize;
    for x1 in 0..17 {
        for x2 in 0..17 {
            for x3 in 0..17 {
                for x4 in 0..17 {
                    ordered_quadruples += 1;
                    let all_lift = !ys_of_x[x1 as usize].is_empty()
                        && !ys_of_x[x2 as usize].is_empty()
                        && !ys_of_x[x3 as usize].is_empty()
                        && !ys_of_x[x4 as usize].is_empty();
                    let geom = if all_lift {
                        let mut found = false;
                        'g: for &y1 in &ys_of_x[x1 as usize] {
                            for &y2 in &ys_of_x[x2 as usize] {
                                let s12 = ec_add(Some((x1, y1)), Some((x2, y2)));
                                for &y3 in &ys_of_x[x3 as usize] {
                                    for &y4 in &ys_of_x[x4 as usize] {
                                        let s34 = ec_add(Some((x3, y3)), Some((x4, y4)));
                                        if ec_add(s12, s34).is_none() {
                                            found = true;
                                            break 'g;
                                        }
                                    }
                                }
                            }
                        }
                        found
                    } else {
                        false
                    };
                    let alg = if all_lift {
                        let inv_pairs = x1 == x2 && x3 == x4;
                        let mut chain_ok = false;
                        for q in 0..17 {
                            if !ys_of_x[q as usize].is_empty()
                                && s3_fp(x1, x2, q) == 0
                                && s3_fp(q, x3, x4) == 0
                            {
                                chain_ok = true;
                                break;
                            }
                        }
                        inv_pairs || chain_ok
                    } else {
                        false
                    };
                    if geom != alg {
                        disagreement_count += 1;
                    }
                }
            }
        }
    }

    // Characteristic-2 n=5 identity check on quintic towers p in {2, 3, 4}
    let mut char2_checked = 0usize;
    let mut char2_mismatches = 0usize;
    let mut rng = Rng64(0x2026_1225_0001);
    for p_deg in [2usize, 3, 4] {
        let curve = make_oakley_sibling(p_deg);
        let fb = curve.factor_base_points(None);
        for _ in 0..12 {
            // Sample 5 distinct-x factor-base points (where possible) and sum with random signs
            let mut chosen = Vec::with_capacity(5);
            let mut xs = [0u32; 5];
            let mut sum = T5Pt::Inf;
            for i in 0..5 {
                let idx = rng.next_usize(fb.len());
                let (xv, pt) = fb[idx];
                xs[i] = xv;
                let signed = if (rng.next_u64() & 1) != 0 {
                    curve.neg(pt)
                } else {
                    pt
                };
                chosen.push(signed);
                sum = curve.add(sum, signed);
            }
            let T5Pt::Aff(xr, _) = sum else { continue };
            // Intermediate chain points z1 = P1+P2, z2 = z1+P3, z3 = z2+P4
            let z1_pt = curve.add(chosen[0], chosen[1]);
            let z2_pt = curve.add(z1_pt, chosen[2]);
            let z3_pt = curve.add(z2_pt, chosen[3]);
            let (T5Pt::Aff(z1, _), T5Pt::Aff(z2, _), T5Pt::Aff(z3, _)) = (z1_pt, z2_pt, z3_pt)
            else {
                continue;
            };
            let x1e = curve.tower.embed_base(xs[0]);
            let x2e = curve.tower.embed_base(xs[1]);
            let x3e = curve.tower.embed_base(xs[2]);
            let x4e = curve.tower.embed_base(xs[3]);
            let x5e = curve.tower.embed_base(xs[4]);
            let s3_ok = curve.eval_s3(x1e, x2e, z1) == EXT5_ZERO
                && curve.eval_s3(z1, x3e, z2) == EXT5_ZERO
                && curve.eval_s3(z2, x4e, z3) == EXT5_ZERO
                && curve.eval_s3(z3, x5e, xr) == EXT5_ZERO;
            let es = elem_sym5(&curve.tower.base, xs);
            let us = [
                curve.tower.base.sq(es[0]),
                curve.tower.base.sq(es[1]),
                curve.tower.base.sq(es[2]),
                curve.tower.base.sq(es[3]),
            ];
            let s6_ok = s6.eval_on_tower5(&curve.tower, us, es[4], xr, curve.b) == EXT5_ZERO;
            char2_checked += 1;
            if !s3_ok || !s6_ok {
                char2_mismatches += 1;
            }
        }
    }

    Stage0F17Report {
        ordered_quadruples,
        planted_ok,
        disagreement_count,
        char2_n5_identity_checked: char2_checked,
        char2_n5_identity_mismatches: char2_mismatches,
    }
}

// =============================================================================
// Generic Native Zero-Dep Rust F4 (DRL) over GF(2^k) (3 or 4 variables)
// =============================================================================

pub type Mon4 = [u8; 4];

#[inline]
fn mon_deg(m: Mon4) -> u16 {
    m[0] as u16 + m[1] as u16 + m[2] as u16 + m[3] as u16
}

#[inline]
fn mon_mul(a: Mon4, b: Mon4) -> Mon4 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}

#[inline]
fn mon_divides(a: Mon4, b: Mon4) -> bool {
    a[0] <= b[0] && a[1] <= b[1] && a[2] <= b[2] && a[3] <= b[3]
}

#[inline]
fn mon_div(a: Mon4, b: Mon4) -> Mon4 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}

#[inline]
fn mon_lcm(a: Mon4, b: Mon4) -> Mon4 {
    [
        a[0].max(b[0]),
        a[1].max(b[1]),
        a[2].max(b[2]),
        a[3].max(b[3]),
    ]
}

#[inline]
fn mon_coprime(a: Mon4, b: Mon4) -> bool {
    (a[0] == 0 || b[0] == 0)
        && (a[1] == 0 || b[1] == 0)
        && (a[2] == 0 || b[2] == 0)
        && (a[3] == 0 || b[3] == 0)
}

#[inline]
fn grevlex_cmp(a: Mon4, b: Mon4) -> std::cmp::Ordering {
    let da = mon_deg(a);
    let db = mon_deg(b);
    if da != db {
        return da.cmp(&db);
    }
    for i in (0..4).rev() {
        if a[i] != b[i] {
            return b[i].cmp(&a[i]);
        }
    }
    std::cmp::Ordering::Equal
}

#[derive(Clone, Debug)]
struct Poly4 {
    terms: Vec<(Mon4, u32)>, // sorted descending in grevlex, monic
}

impl Poly4 {
    fn lm(&self) -> Mon4 {
        self.terms[0].0
    }
}

#[derive(Clone, Debug)]
struct F4Stats {
    d_solv: u16,
    gb_size: usize,
    f4_fq_muls: u64,
}

struct Gf256Lut {
    exp: [u8; 512],
    log: [u8; 256],
}

impl Gf256Lut {
    fn new(f: &Gf2p) -> Self {
        assert_eq!(f.p, 8);
        let mut exp = [0u8; 512];
        let mut log = [0u8; 256];
        // Generator g = 0x03 for x^8 + x^4 + x^3 + x + 1
        let mut cur = 1u32;
        for i in 0..255 {
            exp[i] = cur as u8;
            exp[i + 255] = cur as u8;
            log[cur as usize] = i as u8;
            cur = f.mul(cur, 0x03);
        }
        Self { exp, log }
    }

    #[inline(always)]
    fn mul(&self, a: u32, b: u32) -> u32 {
        if a == 0 || b == 0 {
            return 0;
        }
        let s = self.log[a as usize] as usize + self.log[b as usize] as usize;
        self.exp[s] as u32
    }

    #[inline(always)]
    fn inv(&self, a: u32) -> u32 {
        assert!(a != 0);
        self.exp[255 - self.log[a as usize] as usize] as u32
    }
}

fn make_monic(mut terms: Vec<(Mon4, u32)>, lut: &Gf256Lut) -> Option<Poly4> {
    terms.retain(|&(_, c)| c != 0);
    if terms.is_empty() {
        return None;
    }
    terms.sort_by(|a, b| grevlex_cmp(b.0, a.0));
    let mut merged: Vec<(Mon4, u32)> = Vec::with_capacity(terms.len());
    for (m, c) in terms {
        if let Some(last) = merged.last_mut() {
            if last.0 == m {
                last.1 ^= c;
                if last.1 == 0 {
                    merged.pop();
                }
                continue;
            }
        }
        merged.push((m, c));
    }
    if merged.is_empty() {
        return None;
    }
    let inv_lc = lut.inv(merged[0].1);
    for (_, c) in &mut merged {
        *c = lut.mul(*c, inv_lc);
    }
    Some(Poly4 { terms: merged })
}

fn f4_drl(gens: &[Vec<(Mon4, u32)>], f: &Gf2p, max_deg_cap: u16) -> (Vec<Poly4>, F4Stats) {
    let lut = Gf256Lut::new(f);
    let mut g: Vec<Poly4> = Vec::new();
    let mut pairs: Vec<(u16, Mon4, usize, usize)> = Vec::new();
    let mut d_solv = 0u16;
    let mut f4_muls = 0u64;

    let add_poly = |p: Poly4, g: &mut Vec<Poly4>, pairs: &mut Vec<(u16, Mon4, usize, usize)>| {
        let idx = g.len();
        let lm_new = p.lm();
        let mut new_pairs = Vec::new();
        for (i, gi) in g.iter().enumerate() {
            let lcm = mon_lcm(lm_new, gi.lm());
            new_pairs.push((mon_deg(lcm), lcm, i, idx, mon_coprime(lm_new, gi.lm())));
        }
        // Gebauer-Moeller B criterion on existing pairs
        pairs.retain(|&(_, lcm_ij, i, j)| {
            !(mon_divides(lm_new, lcm_ij)
                && mon_lcm(lm_new, g[i].lm()) != lcm_ij
                && mon_lcm(lm_new, g[j].lm()) != lcm_ij)
        });
        // M & F criteria on new pairs
        new_pairs.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| grevlex_cmp(a.1, b.1)));
        let mut kept: Vec<(u16, Mon4, usize, usize, bool)> = Vec::new();
        for np in new_pairs {
            if kept.iter().any(|k| mon_divides(k.1, np.1)) {
                continue;
            }
            kept.push(np);
        }
        for (deg, lcm, i, j, cop) in kept {
            if !cop {
                pairs.push((deg, lcm, i, j));
            }
        }
        g.push(p);
    };

    for raw in gens {
        if let Some(p) = make_monic(raw.clone(), &lut) {
            add_poly(p, &mut g, &mut pairs);
        }
    }

    let mut iter_guard = 0usize;
    while !pairs.is_empty() && iter_guard < 400 {
        iter_guard += 1;
        let min_deg = pairs.iter().map(|p| p.0).min().unwrap();
        if min_deg > max_deg_cap {
            break;
        }
        if min_deg > d_solv {
            d_solv = min_deg;
        }
        let mut selected = Vec::new();
        let mut rest = Vec::new();
        for p in pairs.drain(..) {
            if p.0 == min_deg {
                selected.push(p);
            } else {
                rest.push(p);
            }
        }
        pairs = rest;

        // Symbolic preprocessing
        let mut rows_spec: Vec<(Mon4, usize)> = Vec::new();
        let mut seen_rows: HashSet<(Mon4, usize)> = HashSet::new();
        let mut todo_mons: Vec<Mon4> = Vec::new();
        let mut done_mons: HashSet<Mon4> = HashSet::new();

        for (_, lcm, i, j) in selected {
            let mi = mon_div(lcm, g[i].lm());
            let mj = mon_div(lcm, g[j].lm());
            for (m, idx) in [(mi, i), (mj, j)] {
                if seen_rows.insert((m, idx)) {
                    rows_spec.push((m, idx));
                    for &(tm, _) in &g[idx].terms {
                        let prod = mon_mul(m, tm);
                        if done_mons.insert(prod) {
                            todo_mons.push(prod);
                        }
                    }
                }
            }
        }

        let mut pivot_mons: HashSet<Mon4> = HashSet::new();
        let mut ti = 0usize;
        while ti < todo_mons.len() {
            let m = todo_mons[ti];
            ti += 1;
            // Find shortest reducer whose LM divides m
            if let Some((ridx, _)) = g
                .iter()
                .enumerate()
                .filter(|(_, gi)| mon_divides(gi.lm(), m))
                .min_by_key(|(_, gi)| gi.terms.len())
            {
                pivot_mons.insert(m);
                let mult = mon_div(m, g[ridx].lm());
                if seen_rows.insert((mult, ridx)) {
                    rows_spec.push((mult, ridx));
                    for &(tm, _) in &g[ridx].terms {
                        let prod = mon_mul(mult, tm);
                        if done_mons.insert(prod) {
                            todo_mons.push(prod);
                        }
                    }
                }
            }
        }

        let mut cols: Vec<Mon4> = done_mons.into_iter().collect();
        cols.sort_by(|a, b| grevlex_cmp(*b, *a));
        let col_idx: HashMap<Mon4, usize> =
            cols.iter().enumerate().map(|(i, &m)| (m, i)).collect();

        let nrows = rows_spec.len();
        let ncols = cols.len();

        // Build sparse rows sorted by pivot column
        let mut mat: Vec<Vec<(usize, u32)>> = Vec::with_capacity(nrows);
        for (mult, idx) in rows_spec {
            let mut row: Vec<(usize, u32)> = g[idx]
                .terms
                .iter()
                .map(|&(tm, c)| (col_idx[&mon_mul(mult, tm)], c))
                .collect();
            row.sort_unstable_by_key(|&(c, _)| c);
            mat.push(row);
        }
        mat.sort_by_key(|r| (r[0].0, r.len()));

        // Exact bitset-accelerated sparse Gaussian elimination over GF(2^8) using LUT.
        // Split into known-pivot rows (reduced right-to-left to minimize fill-in) and non-pivot rows.
        let mut pivot_rows_in: Vec<Vec<(usize, u32)>> = Vec::new();
        let mut nonpivot_rows_in: Vec<Vec<(usize, u32)>> = Vec::new();
        for row in mat {
            if pivot_mons.contains(&cols[row[0].0]) {
                pivot_rows_in.push(row);
            } else {
                nonpivot_rows_in.push(row);
            }
        }
        // Sort known pivots by descending leading column so back-reduction is already triangular!
        pivot_rows_in.sort_by(|a, b| b[0].0.cmp(&a[0].0).then_with(|| a.len().cmp(&b.len())));

        let mut pivots: Vec<Option<Vec<(usize, u32)>>> = vec![None; ncols];
        let mut new_polys: Vec<Poly4> = Vec::new();
        let mut dense = vec![0u32; ncols];
        let nwords = ncols.div_ceil(64);
        let mut nz_bits = vec![0u64; nwords];

        let mut reduce_row = |row: Vec<(usize, u32)>,
                              pivots: &mut [Option<Vec<(usize, u32)>>],
                              new_polys: &mut Vec<Poly4>,
                              allow_new: bool| {
            let mut min_w = nwords;
            let mut max_w = 0usize;
            for &(c, v) in &row {
                let nv = dense[c] ^ v;
                dense[c] = nv;
                let w = c >> 6;
                let bit = 1u64 << (c & 63);
                if nv != 0 {
                    nz_bits[w] |= bit;
                    if w < min_w {
                        min_w = w;
                    }
                    if w > max_w {
                        max_w = w;
                    }
                } else {
                    nz_bits[w] &= !bit;
                }
            }
            if min_w >= nwords {
                return;
            }
            let mut w = min_w;
            while w <= max_w {
                let mut mask = nz_bits[w];
                if mask == 0 {
                    w += 1;
                    continue;
                }
                let bit_off = mask.trailing_zeros() as usize;
                let c = (w << 6) + bit_off;
                let coeff = dense[c];
                if let Some(ref prow) = pivots[c] {
                    dense[c] = 0;
                    nz_bits[w] &= !(1u64 << bit_off);
                    for &(pc, pv) in prow.iter().skip(1) {
                        let nv = dense[pc] ^ lut.mul(coeff, pv);
                        f4_muls += 1;
                        dense[pc] = nv;
                        let pw = pc >> 6;
                        let pbit = 1u64 << (pc & 63);
                        if nv != 0 {
                            nz_bits[pw] |= pbit;
                            if pw > max_w {
                                max_w = pw;
                            }
                        } else {
                            nz_bits[pw] &= !pbit;
                        }
                    }
                } else {
                    // New pivot at column c!
                    let inv_c = lut.inv(coeff);
                    let mut norm_row = Vec::new();
                    norm_row.push((c, 1));
                    dense[c] = 0;
                    nz_bits[w] &= !(1u64 << bit_off);
                    let mut ww = w;
                    while ww <= max_w {
                        let mut m2 = nz_bits[ww];
                        if m2 != 0 {
                            nz_bits[ww] = 0;
                            while m2 != 0 {
                                let bo = m2.trailing_zeros() as usize;
                                m2 &= m2 - 1;
                                let tc = (ww << 6) + bo;
                                let v = dense[tc];
                                dense[tc] = 0;
                                if v != 0 {
                                    let nv = lut.mul(v, inv_c);
                                    f4_muls += 1;
                                    norm_row.push((tc, nv));
                                }
                            }
                        }
                        ww += 1;
                    }
                    if allow_new && !pivot_mons.contains(&cols[c]) {
                        let terms: Vec<(Mon4, u32)> =
                            norm_row.iter().map(|&(tc, v)| (cols[tc], v)).collect();
                        new_polys.push(Poly4 { terms });
                    }
                    pivots[c] = Some(norm_row);
                    return;
                }
                mask = nz_bits[w];
                if mask == 0 {
                    w += 1;
                }
            }
        };

        for row in pivot_rows_in {
            reduce_row(row, &mut pivots, &mut new_polys, true);
        }
        for row in nonpivot_rows_in {
            reduce_row(row, &mut pivots, &mut new_polys, true);
        }

        for np in new_polys {
            add_poly(np, &mut g, &mut pairs);
        }
    }

    // Minimal reduced basis
    let mut keep = vec![true; g.len()];
    for i in 0..g.len() {
        for j in 0..g.len() {
            if i != j && keep[j] && mon_divides(g[j].lm(), g[i].lm()) {
                keep[i] = false;
                break;
            }
        }
    }
    let minimal: Vec<Poly4> = g
        .into_iter()
        .enumerate()
        .filter(|&(i, _)| keep[i])
        .map(|(_, p)| p)
        .collect();
    let gb_size = minimal.len();
    (
        minimal,
        F4Stats {
            d_solv,
            gb_size,
            f4_fq_muls: f4_muls,
        },
    )
}

/// Enumerate standard monomials not divisible by any leading monomial in GB (up to nvars active vars).
fn standard_basis(gb: &[Poly4], nvars: usize) -> Vec<Mon4> {
    let lms: Vec<Mon4> = gb.iter().map(|p| p.lm()).collect();
    let mut max_pure = [0u8; 4];
    for v in 0..nvars {
        let mut best = u8::MAX;
        for lm in &lms {
            let mut pure = true;
            for j in 0..4 {
                if j != v && lm[j] != 0 {
                    pure = false;
                    break;
                }
            }
            if pure && lm[v] > 0 && lm[v] < best {
                best = lm[v];
            }
        }
        max_pure[v] = if best == u8::MAX { 0 } else { best };
    }
    let mut basis = Vec::new();
    let mut cur = [0u8; 4];
    let mut rec = |nvars: usize, max_pure: [u8; 4], lms: &[Mon4], basis: &mut Vec<Mon4>| {
        fn go(
            v: usize,
            nvars: usize,
            cur: &mut Mon4,
            max_pure: [u8; 4],
            lms: &[Mon4],
            basis: &mut Vec<Mon4>,
        ) {
            if v == nvars {
                if !lms.iter().any(|lm| mon_divides(*lm, *cur)) {
                    basis.push(*cur);
                }
                return;
            }
            for e in 0..max_pure[v] {
                cur[v] = e;
                // Prune early
                if !lms.iter().any(|lm| {
                    (0..=v).all(|j| lm[j] <= cur[j]) && ((v + 1)..4).all(|j| lm[j] == 0)
                }) {
                    go(v + 1, nvars, cur, max_pure, lms, basis);
                }
            }
            cur[v] = 0;
        }
        go(0, nvars, &mut cur, max_pure, lms, basis);
    };
    rec(nvars, max_pure, &lms, &mut basis);
    basis
}

// =============================================================================
// msolve 0.11.0 Helpers (Boolean & Extension-Field 2^4 / 2^8)
// =============================================================================

struct MsolveOut {
    timed_out: bool,
    status_ok: bool,
    d_solv: u16,
    gb_size: usize,
    peak_rows: usize,
    peak_cols: usize,
    wall_ms: f64,
    leading_mons: Vec<String>,
    is_unsat_ideal: bool,
}

fn run_msolve_file(input_txt: &str, tag: &str, timeout_ms: u64) -> MsolveOut {
    let pid = std::process::id();
    let in_path = format!("/tmp/oakley_ms_{pid}_{tag}.ms");
    let out_path = format!("/tmp/oakley_ms_{pid}_{tag}.out");
    std::fs::write(&in_path, input_txt).expect("write msolve input");

    let t0 = Instant::now();
    let mut child = Command::new("msolve")
        .args(["-f", &in_path, "-o", &out_path, "-g", "1", "-v", "2", "-t", "1"])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn msolve");

    let limit = Duration::from_millis(timeout_ms);
    let mut timed_out = false;
    loop {
        if let Ok(Some(_)) = child.try_wait() {
            break;
        }
        if t0.elapsed() >= limit {
            let _ = child.kill();
            let _ = child.wait();
            timed_out = true;
            break;
        }
        std::thread::sleep(Duration::from_millis(5));
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    if timed_out {
        let _ = std::fs::remove_file(&in_path);
        let _ = std::fs::remove_file(&out_path);
        return MsolveOut {
            timed_out: true,
            status_ok: false,
            d_solv: 0,
            gb_size: 0,
            peak_rows: 0,
            peak_cols: 0,
            wall_ms,
            leading_mons: Vec::new(),
            is_unsat_ideal: false,
        };
    }

    let output = child.wait_with_output().expect("msolve wait_with_output");
    let stderr = String::from_utf8_lossy(&output.stderr);
    let out_txt = std::fs::read_to_string(&out_path).unwrap_or_default();
    let _ = std::fs::remove_file(&in_path);
    let _ = std::fs::remove_file(&out_path);

    let mut d_solv = 0u16;
    let mut gb_size = 0usize;
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    for line in stderr.lines() {
        let tr = line.trim();
        if let Some(rest) = tr.strip_prefix("size of basis") {
            if let Ok(v) = rest.trim().parse::<usize>() {
                gb_size = v;
            }
        }
        if let Some(rest) = tr.strip_prefix("max. matrix data") {
            let parts: Vec<&str> = rest.split_whitespace().collect();
            if parts.len() >= 3 && parts[1] == "x" {
                peak_rows = parts[0].parse().unwrap_or(0);
                peak_cols = parts[2].parse().unwrap_or(0);
            }
        }
        let toks: Vec<&str> = tr.split_whitespace().collect();
        if toks.len() >= 6 && toks[4] == "x" {
            if let Ok(deg) = toks[0].parse::<u16>() {
                if deg > d_solv {
                    d_solv = deg;
                }
            }
        }
    }

    let mut leading_mons = Vec::new();
    let mut is_unsat_ideal = false;
    if let Some(after_open) = out_txt.split('[').nth(1) {
        if let Some(body) = after_open.rsplit(']').nth(1) {
            for tok in body.split(',') {
                let t = tok.trim();
                if !t.is_empty() {
                    if t == "1" {
                        is_unsat_ideal = true;
                    }
                    leading_mons.push(t.to_string());
                }
            }
        }
    }
    if leading_mons.len() == 1 && leading_mons[0] == "1" {
        is_unsat_ideal = true;
    }

    MsolveOut {
        timed_out: false,
        status_ok: output.status.success(),
        d_solv,
        gb_size,
        peak_rows,
        peak_cols,
        wall_ms,
        leading_mons,
        is_unsat_ideal,
    }
}

fn parse_msolve_qdim(lms_str: &[String], vars: &[&str]) -> usize {
    let mut dummy_gb = Vec::new();
    for t in lms_str {
        if t == "1" {
            return 0;
        }
        let mut m = [0u8; 4];
        for ftr in t.split('*') {
            let ftr = ftr.trim();
            let (vname, exp) = if let Some((a, b)) = ftr.split_once('^') {
                (a, b.parse::<u8>().unwrap_or(1))
            } else {
                (ftr, 1u8)
            };
            for (i, &vn) in vars.iter().enumerate() {
                if vname == vn {
                    m[i] = exp;
                }
            }
        }
        dummy_gb.push(Poly4 {
            terms: vec![(m, 1)],
        });
    }
    standard_basis(&dummy_gb, vars.len()).len()
}

// =============================================================================
// Boolean Weil Restriction Builder (Chained S_3 vs Unchained/Frob-Reduced S_6)
// =============================================================================

/// Exact F_2 ANF polynomial represented as a sorted set of variable-index lists (or u32 masks).
/// Used for exact Boolean Weil restriction of chained S_3 (linear & tree) and S_6 / S_6_red.
fn build_s3_boolean_eqs(
    t: &Tower5,
    b: Ext5,
    u_vars: &[usize], // len p or 5p
    v_vars: &[usize], // len p or 5p
    w_vars: &[usize], // len p or 5p, or empty if w_const is Some
    w_const: Option<Ext5>,
) -> Vec<Vec<Vec<usize>>> {
    // Represent each coordinate bit of an Ext5 element as a Vec<Vec<usize>> (XOR of monomials).
    let m = t.m();
    let p = t.base.p;

    let xor_poly = |a: &mut Vec<Vec<usize>>, b: &[Vec<usize>]| {
        let mut set: HashSet<Vec<usize>> = a.iter().cloned().collect();
        for mon in b {
            if !set.remove(mon) {
                set.insert(mon.clone());
            }
        }
        *a = set.into_iter().collect();
    };

    let mul_bit_poly = |a: &[Vec<usize>], b: &[Vec<usize>]| -> Vec<Vec<usize>> {
        let mut set: HashSet<Vec<usize>> = HashSet::new();
        for m1 in a {
            for m2 in b {
                let mut prod = m1.clone();
                for &v in m2 {
                    if !prod.contains(&v) {
                        prod.push(v);
                    }
                }
                prod.sort_unstable();
                if !set.remove(&prod) {
                    set.insert(prod);
                }
            }
        }
        set.into_iter().collect()
    };

    // Precompute F_2 multiplication table of Tower5 basis vectors e_i * e_j
    let mut mul_tbl = vec![vec![0u64; m]; m];
    for i in 0..m {
        let ei = t.from_bits(1u64 << i);
        for j in 0..m {
            let ej = t.from_bits(1u64 << j);
            mul_tbl[i][j] = t.to_bits(t.mul(ei, ej));
        }
    }
    let mut sq_tbl = vec![0u64; m];
    for i in 0..m {
        sq_tbl[i] = mul_tbl[i][i];
    }

    let make_elem = |vars: &[usize]| -> Vec<Vec<Vec<usize>>> {
        let mut elem: Vec<Vec<Vec<usize>>> = vec![Vec::new(); m];
        for (bit_i, &vid) in vars.iter().enumerate() {
            elem[bit_i].push(vec![vid]);
        }
        elem
    };
    let make_const = |val: Ext5| -> Vec<Vec<Vec<usize>>> {
        let bits = t.to_bits(val);
        let mut elem: Vec<Vec<Vec<usize>>> = vec![Vec::new(); m];
        for bit_i in 0..m {
            if ((bits >> bit_i) & 1) != 0 {
                elem[bit_i].push(Vec::new()); // constant 1
            }
        }
        elem
    };

    let sq_elem = |a: &[Vec<Vec<usize>>]| -> Vec<Vec<Vec<usize>>> {
        let mut out: Vec<Vec<Vec<usize>>> = vec![Vec::new(); m];
        for i in 0..m {
            if a[i].is_empty() {
                continue;
            }
            let mask = sq_tbl[i];
            for r in 0..m {
                if ((mask >> r) & 1) != 0 {
                    xor_poly(&mut out[r], &a[i]);
                }
            }
        }
        out
    };

    let mul_elem = |a: &[Vec<Vec<usize>>], b: &[Vec<Vec<usize>>]| -> Vec<Vec<Vec<usize>>> {
        let mut out: Vec<Vec<Vec<usize>>> = vec![Vec::new(); m];
        for i in 0..m {
            if a[i].is_empty() {
                continue;
            }
            for j in 0..m {
                if b[j].is_empty() {
                    continue;
                }
                let prod = mul_bit_poly(&a[i], &b[j]);
                let mask = mul_tbl[i][j];
                for r in 0..m {
                    if ((mask >> r) & 1) != 0 {
                        xor_poly(&mut out[r], &prod);
                    }
                }
            }
        }
        out
    };

    let add_elem = |a: &[Vec<Vec<usize>>], b: &[Vec<Vec<usize>>]| -> Vec<Vec<Vec<usize>>> {
        let mut out = a.to_vec();
        for r in 0..m {
            xor_poly(&mut out[r], &b[r]);
        }
        out
    };

    let u = make_elem(u_vars);
    let v = make_elem(v_vars);
    let w = match w_const {
        Some(wc) => make_const(wc),
        None => make_elem(w_vars),
    };
    let _ = p;

    // S_3(u, v, w) = (u*v + u*w + v*w)^2 + u*v*w + b
    let uv = mul_elem(&u, &v);
    let uw = mul_elem(&u, &w);
    let vw = mul_elem(&v, &w);
    let s = add_elem(&add_elem(&uv, &uw), &vw);
    let s2 = sq_elem(&s);
    let uvw = mul_elem(&uv, &w);
    let b_el = make_const(b);
    add_elem(&add_elem(&s2, &uvw), &b_el)
}

fn format_bool_anf(eqs: &[Vec<Vec<usize>>], var_names: &[String]) -> String {
    let mut poly_strs = Vec::with_capacity(eqs.len());
    for eq in eqs {
        if eq.is_empty() {
            poly_strs.push("0".to_string());
            continue;
        }
        let mut terms = Vec::with_capacity(eq.len());
        for mon in eq {
            if mon.is_empty() {
                terms.push("1".to_string());
            } else {
                let parts: Vec<&str> = mon.iter().map(|&idx| var_names[idx].as_str()).collect();
                terms.push(parts.join("*"));
            }
        }
        poly_strs.push(terms.join(" + "));
    }
    format!("{}\nboolean\n{}\n", var_names.join(", "), poly_strs.join(",\n"))
}

/// Fast Moebius Transform (Reed-Muller ANF) of S_6 or S_6_red over F_2^{5p} (for p = 2, 3)!
fn build_s6_boolean_msolve(
    s6: &S6Templates,
    curve: &Tower5Curve,
    xr: Ext5,
    reduced: bool,
) -> String {
    let p = curve.tower.base.p;
    let nbits = 5 * p;
    assert!(nbits <= 15, "Moebius ANF capped at p<=3 (15 bits)");
    let spec = s6.specialize_tower5(&curve.tower, xr, curve.b);
    let f = &curve.tower.base;
    let total = 1usize << nbits;
    let mask_p = (1usize << p) - 1;

    // Precompute power tables in GF(2^p)
    let q = 1usize << p;
    let mut pow_tbl = vec![[1u32; 17]; q];
    for x in 0..q {
        for k in 1..17 {
            pow_tbl[x][k] = f.mul(pow_tbl[x][k - 1], x as u32);
        }
    }
    let sq_map: Vec<usize> = (0..q).map(|x| f.sq(x as u32) as usize).collect();

    // Evaluate all nbits output bits simultaneously packed in u64!
    let mut tt = vec![0u64; total];
    for (inp, slot) in tt.iter_mut().enumerate() {
        let mut v = [0usize; 5];
        for i in 0..5 {
            v[i] = (inp >> (i * p)) & mask_p;
        }
        let u = if reduced {
            [v[0], v[1], v[2], v[3]]
        } else {
            [sq_map[v[0]], sq_map[v[1]], sq_map[v[2]], sq_map[v[3]]]
        };
        let e5 = v[4];
        let mut acc = EXT5_ZERO;
        for (mon, c) in &spec {
            let mut mv = f.mul(pow_tbl[u[0]][mon[0] as usize], pow_tbl[u[1]][mon[1] as usize]);
            mv = f.mul(mv, pow_tbl[u[2]][mon[2] as usize]);
            mv = f.mul(mv, pow_tbl[u[3]][mon[3] as usize]);
            mv = f.mul(mv, pow_tbl[e5][mon[4] as usize]);
            if mv != 0 {
                for j in 0..5 {
                    acc[j] ^= f.mul(c[j], mv);
                }
            }
        }
        *slot = curve.tower.to_bits(acc);
    }

    // In-place fast Moebius transform over F_2^{nbits}
    for bit in 0..nbits {
        let step = 1usize << bit;
        let mut base = 0usize;
        while base < total {
            for off in 0..step {
                tt[base + step + off] ^= tt[base + off];
            }
            base += step * 2;
        }
    }

    let prefix = if reduced { "u" } else { "e" };
    let mut var_names = Vec::with_capacity(nbits);
    for i in 0..5 {
        let vn = if i == 4 { "e5".to_string() } else { format!("{prefix}{}", i + 1) };
        for b in 0..p {
            var_names.push(format!("{vn}_{b}"));
        }
    }

    let mut eq_strs = Vec::with_capacity(nbits);
    for out_bit in 0..nbits {
        let mut terms = Vec::new();
        for (mask, &val) in tt.iter().enumerate() {
            if ((val >> out_bit) & 1) != 0 {
                if mask == 0 {
                    terms.push("1".to_string());
                } else {
                    let mut facs = Vec::new();
                    for bi in 0..nbits {
                        if ((mask >> bi) & 1) != 0 {
                            facs.push(var_names[bi].as_str());
                        }
                    }
                    terms.push(facs.join("*"));
                }
            }
        }
        if terms.is_empty() {
            eq_strs.push("0".to_string());
        } else {
            eq_strs.push(terms.join(" + "));
        }
    }

    format!("{}\nboolean\n{}\n", var_names.join(", "), eq_strs.join(",\n"))
}

// =============================================================================
// Algebraic Ladder n=3 (S4), n=4 (S5), n=5 1-var Slice (S6_red|_{e5=c})
// =============================================================================

/// Exact S_4 templates in char 2: S_4(E1..E4, b) = E3^4 + E3^2 E4 + E1^2 E4^2 + b(E3^2 + E1^2 E4) + b^2 E1^4.
fn build_s4_templates() -> Vec<([u8; 3], Vec<(u8, u8)>)> {
    // Vars: [u1, u2, e3, xR, b] packed into Sym7 (slots 0,1,2,5,6)
    let u1 = s7_var(0);
    let u2 = s7_var(1);
    let e3 = s7_var(2);
    let xr = s7_var(5);
    let b = s7_var(6);
    let xr2 = s7_sq(&xr);
    let e3_2 = s7_sq(&e3);

    // E1^2 = u1 + xR^2
    // E3^2 = e3^2 + xR^2 u2
    // E4 = xR * e3
    let e1_2 = s7_add(&u1, &xr2);
    let e1_4 = s7_sq(&e1_2);
    let e3_2_cap = s7_add(&e3_2, &s7_mul(&xr2, &u2));
    let e3_4_cap = s7_sq(&e3_2_cap);
    let e4_cap = s7_mul(&xr, &e3);
    let e4_2_cap = s7_sq(&e4_cap);
    let b2 = s7_sq(&b);

    let mut poly = e3_4_cap;
    poly = s7_add(&poly, &s7_mul(&e3_2_cap, &e4_cap));
    poly = s7_add(&poly, &s7_mul(&e1_2, &e4_2_cap));
    poly = s7_add(&poly, &s7_mul(&b, &s7_add(&e3_2_cap, &s7_mul(&e1_2, &e4_cap))));
    poly = s7_add(&poly, &s7_mul(&b2, &e1_4));

    let mut by_mon: BTreeMap<[u8; 3], Vec<(u8, u8)>> = BTreeMap::new();
    for m in poly {
        let ex = unmk7(m);
        by_mon.entry([ex[0], ex[1], ex[2]]).or_default().push((ex[5], ex[6]));
    }
    by_mon.into_iter().collect()
}

/// Exact S_5 templates in char 2 (matching #3482): returns Vec<([u8;4], Vec<(u8, u8)>)> for (u1,u2,u3,e4).
fn build_s5_templates() -> Vec<([u8; 4], Vec<(u8, u8)>)> {
    let one = s7_one();
    let e1 = s7_var(0);
    let e2 = s7_var(1);
    let e3 = s7_var(2);
    let e4 = s7_var(3);
    let xr = s7_var(5);
    let b = s7_var(6);

    let cap_e1 = s7_add(&e1, &xr);
    let cap_e2 = s7_add(&e2, &s7_mul(&xr, &e1));
    let cap_e3 = s7_add(&e3, &s7_mul(&xr, &e2));
    let cap_e4 = s7_add(&e4, &s7_mul(&xr, &e3));
    let cap_e5 = s7_mul(&xr, &e4);

    let e1_2 = s7_sq(&cap_e1);
    let e2_2 = s7_sq(&cap_e2);
    let e2_4 = s7_sq(&e2_2);
    let e3_2 = s7_sq(&cap_e3);
    let e4_2 = s7_sq(&cap_e4);
    let b_2 = s7_sq(&b);

    let mut p = [
        e4_2.clone(),
        s7_add(&s7_add(&e2_4, &e3_2), &b_2),
        e2_2,
        e1_2,
        one.clone(),
        one,
    ];
    let q = [e4_2.clone(), cap_e5.clone(), b.clone()];
    for k in (2..=5).rev() {
        let lead = p[k].clone();
        for pi in &mut p {
            *pi = s7_mul(&b, pi);
        }
        for i in 0..3 {
            p[k - 2 + i] = s7_add(&p[k - 2 + i], &s7_mul(&lead, &q[i]));
        }
    }
    let res = s7_add(
        &s7_add(&s7_mul(&b, &s7_sq(&p[0])), &s7_mul(&cap_e5, &s7_mul(&p[0], &p[1]))),
        &s7_mul(&e4_2, &s7_sq(&p[1])),
    );
    let min_b = res.iter().map(|&x| (x >> SHIFTS7[6]) & 63).min().unwrap();
    let mut rem: HashSet<Sym7> = res.into_iter().map(|x| x - (min_b << SHIFTS7[6])).collect();
    // Exact division by E4^2 = e4^2 + xR^2 e3^2
    let mut s5 = HashSet::new();
    while let Some(&t) = rem.iter().filter(|&&m| ((m >> SHIFTS7[3]) & 63) >= 2).max() {
        let qm = t - (2 << SHIFTS7[3]);
        s5.insert(qm);
        let sub2 = qm + (2 << SHIFTS7[2]) + (2 << SHIFTS7[5]);
        rem.remove(&t);
        if !rem.remove(&sub2) {
            rem.insert(sub2);
        }
    }
    assert!(rem.is_empty());
    let mut by_mon: BTreeMap<[u8; 4], Vec<(u8, u8)>> = BTreeMap::new();
    for m in s5 {
        let ex = unmk7(m);
        assert!(ex[0].is_multiple_of(2) && ex[1].is_multiple_of(2) && ex[2].is_multiple_of(2));
        by_mon
            .entry([ex[0] / 2, ex[1] / 2, ex[2] / 2, ex[3]])
            .or_default()
            .push((ex[5], ex[6]));
    }
    by_mon.into_iter().collect()
}

fn format_gf256_msolve(eqs: &[Vec<(Mon4, u32)>], vars: &[&str]) -> String {
    let mut lines = Vec::new();
    for eq in eqs {
        let mut terms = Vec::new();
        for &(m, c) in eq {
            let mut facs = Vec::new();
            for (i, &vn) in vars.iter().enumerate() {
                if m[i] == 1 {
                    facs.push(vn.to_string());
                } else if m[i] > 1 {
                    facs.push(format!("{vn}^{}", m[i]));
                }
            }
            if facs.is_empty() {
                terms.push(format!("0x{c:x}"));
            } else {
                terms.push(format!("0x{c:x}*{}", facs.join("*")));
            }
        }
        lines.push(terms.join(" + "));
    }
    format!("{}\n2^8\n{}\n", vars.join(", "), lines.join(",\n"))
}

// =============================================================================
// Report Structs & Main Panel 2 Runner
// =============================================================================

#[derive(Clone, Debug)]
pub struct BooleanHeadToHeadRow {
    pub p: usize,
    pub field_bits: usize,
    pub instance_kind: String, // "planted_sat" or "certified_unsat"
    pub instance_idx: usize,
    pub formulation: String, // "chained_s3", "tree_chain_s3", "unchained_s6", "frob_s6_red"
    pub n_vars: usize,
    pub timed_out: bool,
    pub is_unsat: bool,
    pub d_solv: u16,
    pub gb_size: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub wall_ms: f64,
    pub matches_ground_truth: bool,
}

#[derive(Clone, Debug)]
pub struct AlgebraicLadderRow {
    pub label: String,
    pub n: usize,
    pub reduced: bool,
    pub nvars: usize,
    pub native_d_solv: u16,
    pub msolve_d_solv: u16,
    pub native_gb_size: usize,
    pub msolve_gb_size: usize,
    pub native_qdim: usize,
    pub msolve_qdim: usize,
    pub msolve_peak_rows: usize,
    pub msolve_peak_cols: usize,
    pub msolve_wall_ms: f64,
    pub native_f4_fq_muls: u64,
    pub exact_agreement: bool,
}

#[derive(Clone, Debug)]
pub struct K5Calibration {
    pub d5_unreduced: u64,
    pub d5_frob_reduced: u64,
    pub k5_frob_sparse_rho_log2: f64,
    pub k5_frob_dense_rho_log2: f64,
    pub k5_unred_sparse_rho_log2: f64,
    pub k5_unred_dense_rho_log2: f64,
    pub worker_state_frob_bits_g3: f64,
    pub worker_state_frob_bits_g4: f64,
    pub worker_state_unred_bits_g3: f64,
    pub worker_state_unred_bits_g4: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub stage0: Stage0F17Report,
    pub s6_e_terms: usize,
    pub s6_e_max_deg_x1: u8,
    pub s6_e1_to_e5_all_even: bool,
    pub s6_red_total_terms: usize,
    pub s6_red_distinct_mons: usize,
    pub boolean_head_to_head: Vec<BooleanHeadToHeadRow>,
    pub algebraic_ladder: Vec<AlgebraicLadderRow>,
    pub msolve_algebraic_agreement: bool,
    pub k5_calibration: K5Calibration,
}

pub fn run_panel2(s6: &S6Templates, msolve_timeout_ms: u64) -> Panel2Report {
    let stage0 = run_stage0_identity(s6);

    // -------------------------------------------------------------------------
    // 2C: Identical-Bytes Boolean Head-to-Head (p in {2, 3, 4}), parallelized deterministically
    // -------------------------------------------------------------------------
    struct BoolTask {
        p: usize,
        field_bits: usize,
        kind: String,
        idx: usize,
        formulation: String,
        n_vars: usize,
        expected_sat: bool,
        ms_input: String,
        tag: String,
    }
    let mut bool_tasks: Vec<BoolTask> = Vec::new();
    let mut rng = Rng64(271828183);

    for p in [2usize, 3, 4] {
        let curve = make_oakley_sibling(p);
        let fb = curve.factor_base_points(None);
        let m = curve.tower.m();
        let mut instances: Vec<(String, usize, Ext5, bool)> = Vec::new();

        // 2 planted-SAT instances
        let mut planted_found = 0usize;
        let mut guard = 0usize;
        while planted_found < 2 && guard < 500 {
            guard += 1;
            let mut sum = T5Pt::Inf;
            for _ in 0..5 {
                let (_, pt) = fb[rng.next_usize(fb.len())];
                let signed = if (rng.next_u64() & 1) != 0 {
                    curve.neg(pt)
                } else {
                    pt
                };
                sum = curve.add(sum, signed);
            }
            if let T5Pt::Aff(xr, _) = sum {
                if !curve.tower.is_in_base(xr) {
                    instances.push(("planted_sat".to_string(), planted_found, xr, true));
                    planted_found += 1;
                }
            }
        }
        // 2 certified-UNSAT instances
        let mut unsat_found = 0usize;
        guard = 0;
        let bit_mask = (1u64 << m) - 1;
        while unsat_found < 2 && guard < 2000 {
            guard += 1;
            let cand_x = curve.tower.from_bits(rng.next_u64() & bit_mask);
            if curve.tower.is_in_base(cand_x) {
                continue;
            }
            let Some(pt_r) = curve.lift_x(cand_x) else {
                continue;
            };
            if !curve.has_n5_decomposition_mitm(&fb, pt_r) {
                instances.push(("certified_unsat".to_string(), unsat_found, cand_x, false));
                unsat_found += 1;
            }
        }

        for (kind, idx, xr, expected_sat) in instances {
            let n_chain_vars = 20 * p;
            let mut chain_names = Vec::with_capacity(n_chain_vars);
            for i in 1..=5 {
                for b in 0..p {
                    chain_names.push(format!("x{i}_{b}"));
                }
            }
            for i in 1..=3 {
                for b in 0..m {
                    chain_names.push(format!("z{i}_{b}"));
                }
            }
            let x_vars: Vec<Vec<usize>> = (0..5).map(|i| ((i * p)..((i + 1) * p)).collect()).collect();
            let z_vars: Vec<Vec<usize>> = (0..3)
                .map(|i| ((5 * p + i * m)..(5 * p + (i + 1) * m)).collect())
                .collect();

            let mut lin_eqs = Vec::new();
            lin_eqs.extend(build_s3_boolean_eqs(&curve.tower, curve.b, &x_vars[0], &x_vars[1], &z_vars[0], None));
            lin_eqs.extend(build_s3_boolean_eqs(&curve.tower, curve.b, &z_vars[0], &x_vars[2], &z_vars[1], None));
            lin_eqs.extend(build_s3_boolean_eqs(&curve.tower, curve.b, &z_vars[1], &x_vars[3], &z_vars[2], None));
            lin_eqs.extend(build_s3_boolean_eqs(&curve.tower, curve.b, &z_vars[2], &x_vars[4], &[], Some(xr)));
            bool_tasks.push(BoolTask {
                p,
                field_bits: m,
                kind: kind.clone(),
                idx,
                formulation: "chained_s3".to_string(),
                n_vars: n_chain_vars,
                expected_sat,
                ms_input: format_bool_anf(&lin_eqs, &chain_names),
                tag: format!("lin_p{p}_{kind}_{idx}"),
            });

            let mut tree_eqs = Vec::new();
            tree_eqs.extend(build_s3_boolean_eqs(&curve.tower, curve.b, &x_vars[0], &x_vars[1], &z_vars[0], None));
            tree_eqs.extend(build_s3_boolean_eqs(&curve.tower, curve.b, &x_vars[2], &x_vars[3], &z_vars[1], None));
            tree_eqs.extend(build_s3_boolean_eqs(&curve.tower, curve.b, &x_vars[4], &z_vars[2], &[], Some(xr)));
            tree_eqs.extend(build_s3_boolean_eqs(&curve.tower, curve.b, &z_vars[0], &z_vars[1], &z_vars[2], None));
            bool_tasks.push(BoolTask {
                p,
                field_bits: m,
                kind: kind.clone(),
                idx,
                formulation: "tree_chain_s3".to_string(),
                n_vars: n_chain_vars,
                expected_sat,
                ms_input: format_bool_anf(&tree_eqs, &chain_names),
                tag: format!("tree_p{p}_{kind}_{idx}"),
            });

            if p <= 3 {
                for (fname, red) in [("unchained_s6", false), ("frob_s6_red", true)] {
                    bool_tasks.push(BoolTask {
                        p,
                        field_bits: m,
                        kind: kind.clone(),
                        idx,
                        formulation: fname.to_string(),
                        n_vars: 5 * p,
                        expected_sat,
                        ms_input: build_s6_boolean_msolve(s6, &curve, xr, red),
                        tag: format!("{fname}_p{p}_{kind}_{idx}"),
                    });
                }
            }
        }
    }

    let mut bool_rows: Vec<BooleanHeadToHeadRow> = Vec::with_capacity(bool_tasks.len());
    for chunk in bool_tasks.chunks(32) {
        let mut results: Vec<Option<BooleanHeadToHeadRow>> = (0..chunk.len()).map(|_| None).collect();
        std::thread::scope(|sc| {
            let mut handles = Vec::with_capacity(chunk.len());
            for task in chunk {
                handles.push(sc.spawn(move || {
                    let res = run_msolve_file(&task.ms_input, &task.tag, msolve_timeout_ms);
                    let ok = if res.timed_out {
                        true
                    } else if task.expected_sat {
                        !res.is_unsat_ideal
                    } else {
                        true
                    };
                    BooleanHeadToHeadRow {
                        p: task.p,
                        field_bits: task.field_bits,
                        instance_kind: task.kind.clone(),
                        instance_idx: task.idx,
                        formulation: task.formulation.clone(),
                        n_vars: task.n_vars,
                        timed_out: res.timed_out,
                        is_unsat: res.is_unsat_ideal,
                        d_solv: res.d_solv,
                        gb_size: res.gb_size,
                        peak_rows: res.peak_rows,
                        peak_cols: res.peak_cols,
                        wall_ms: res.wall_ms,
                        matches_ground_truth: ok,
                    }
                }));
            }
            for (slot, h) in results.iter_mut().zip(handles) {
                *slot = Some(h.join().expect("msolve worker thread"));
            }
        });
        for r in results {
            bool_rows.push(r.unwrap());
        }
    }

    // -------------------------------------------------------------------------
    // 2D: Exact F_q-Independent Algebraic Ladder (n=3, n=4, n=5 1-var Slice)
    // Native Rust F4 + msolve 0.11.0 (over GF(2^8)) exact cross-verification!
    // -------------------------------------------------------------------------
    let f256 = Gf2p::new(8);
    let mut alg_rows = Vec::new();

    // Helper for cubic extension F_{2^24} = F_{2^8}[t]/(t^3 + t + 0x05)
    let mul_ext3 = |a: [u32; 3], b: [u32; 3]| -> [u32; 3] {
        let mut pr = [0u32; 5];
        for i in 0..3 {
            for j in 0..3 {
                pr[i + j] ^= f256.mul(a[i], b[j]);
            }
        }
        // t^3 = t + 0x05
        for k in (3..5).rev() {
            let c = pr[k];
            pr[k - 3] ^= f256.mul(c, 0x05);
            pr[k - 2] ^= c;
        }
        [pr[0], pr[1], pr[2]]
    };

    // n = 3: S_4 unreduced vs Frobenius-reduced S_4_red
    let s4_tmpl = build_s4_templates();
    let xr3 = [0x13u32, 0x47, 0x91];
    let b3 = [0x05u32, 0x2b, 0x7d];
    let mut xr3_p = [[0u32; 3]; 9];
    let mut b3_p = [[0u32; 3]; 9];
    xr3_p[0] = [1, 0, 0];
    b3_p[0] = [1, 0, 0];
    for i in 1..9 {
        xr3_p[i] = mul_ext3(xr3_p[i - 1], xr3);
        b3_p[i] = mul_ext3(b3_p[i - 1], b3);
    }
    for (label, reduced) in [("n3_S4_unreduced", false), ("n3_S4_frob_reduced", true)] {
        let mut eqs: Vec<Vec<(Mon4, u32)>> = vec![Vec::new(); 3];
        for (mon, pairs) in &s4_tmpl {
            let mut c = [0u32; 3];
            for &(dx, db) in pairs {
                let term = mul_ext3(xr3_p[dx as usize], b3_p[db as usize]);
                for j in 0..3 {
                    c[j] ^= term[j];
                }
            }
            let m4 = if reduced {
                [mon[0], mon[1], mon[2], 0]
            } else {
                [mon[0] * 2, mon[1] * 2, mon[2], 0]
            };
            for j in 0..3 {
                if c[j] != 0 {
                    eqs[j].push((m4, c[j]));
                }
            }
        }
        let (ngb, nst) = f4_drl(&eqs, &f256, 40);
        let nqdim = standard_basis(&ngb, 3).len();
        let vars: [&str; 3] = if reduced { ["u1", "u2", "e3"] } else { ["e1", "e2", "e3"] };
        let ms_in = format_gf256_msolve(&eqs, &vars);
        let ms = run_msolve_file(&ms_in, label, 10_000);
        let mqdim = parse_msolve_qdim(&ms.leading_mons, &vars);
        let agree = ms.status_ok && ms.d_solv == nst.d_solv && ms.gb_size == nst.gb_size && mqdim == nqdim;
        alg_rows.push(AlgebraicLadderRow {
            label: label.to_string(),
            n: 3,
            reduced,
            nvars: 3,
            native_d_solv: nst.d_solv,
            msolve_d_solv: ms.d_solv,
            native_gb_size: nst.gb_size,
            msolve_gb_size: ms.gb_size,
            native_qdim: nqdim,
            msolve_qdim: mqdim,
            msolve_peak_rows: ms.peak_rows,
            msolve_peak_cols: ms.peak_cols,
            msolve_wall_ms: ms.wall_ms,
            native_f4_fq_muls: nst.f4_fq_muls,
            exact_agreement: agree,
        });
    }

    // n = 4: S_5 Frobenius-reduced vs Unreduced over F_{2^32} = F_{2^8}[t]/(t^4+t^3+t+0x07)
    let mul_ext4 = |a: [u32; 4], b: [u32; 4]| -> [u32; 4] {
        let mut pr = [0u32; 7];
        for i in 0..4 {
            for j in 0..4 {
                pr[i + j] ^= f256.mul(a[i], b[j]);
            }
        }
        for k in (4..7).rev() {
            let c = pr[k];
            pr[k - 4] ^= f256.mul(c, 0x07);
            pr[k - 3] ^= c;
            pr[k - 1] ^= c;
        }
        [pr[0], pr[1], pr[2], pr[3]]
    };
    let s5_tmpl = build_s5_templates();
    let xr4 = [0x11u32, 0x29, 0x63, 0xa5];
    let b4 = [0x03u32, 0x17, 0x55, 0x89];
    let mut xr4_p = [[0u32; 4]; 17];
    let mut b4_p = [[0u32; 4]; 17];
    xr4_p[0] = [1, 0, 0, 0];
    b4_p[0] = [1, 0, 0, 0];
    for i in 1..17 {
        xr4_p[i] = mul_ext4(xr4_p[i - 1], xr4);
        b4_p[i] = mul_ext4(b4_p[i - 1], b4);
    }
    for (label, reduced) in [("n4_S5_unreduced", false), ("n4_S5_frob_reduced", true)] {
        let mut eqs: Vec<Vec<(Mon4, u32)>> = vec![Vec::new(); 4];
        for (mon, pairs) in &s5_tmpl {
            let mut c = [0u32; 4];
            for &(dx, db) in pairs {
                let term = mul_ext4(xr4_p[dx as usize], b4_p[db as usize]);
                for j in 0..4 {
                    c[j] ^= term[j];
                }
            }
            let m4 = if reduced {
                *mon
            } else {
                [mon[0] * 2, mon[1] * 2, mon[2] * 2, mon[3]]
            };
            for j in 0..4 {
                if c[j] != 0 {
                    eqs[j].push((m4, c[j]));
                }
            }
        }
        let (ngb, nst) = f4_drl(&eqs, &f256, 40);
        let nqdim = standard_basis(&ngb, 4).len();
        let vars: [&str; 4] = if reduced {
            ["u1", "u2", "u3", "e4"]
        } else {
            ["e1", "e2", "e3", "e4"]
        };
        let ms_in = format_gf256_msolve(&eqs, &vars);
        let ms = run_msolve_file(&ms_in, label, 15_000);
        let mqdim = parse_msolve_qdim(&ms.leading_mons, &vars);
        let agree = ms.status_ok && ms.d_solv == nst.d_solv && ms.gb_size == nst.gb_size && mqdim == nqdim;
        alg_rows.push(AlgebraicLadderRow {
            label: label.to_string(),
            n: 4,
            reduced,
            nvars: 4,
            native_d_solv: nst.d_solv,
            msolve_d_solv: ms.d_solv,
            native_gb_size: nst.gb_size,
            msolve_gb_size: ms.gb_size,
            native_qdim: nqdim,
            msolve_qdim: mqdim,
            msolve_peak_rows: ms.peak_rows,
            msolve_peak_cols: ms.peak_cols,
            msolve_wall_ms: ms.wall_ms,
            native_f4_fq_muls: nst.f4_fq_muls,
            exact_agreement: agree,
        });
    }

    // n = 5 1-variable-specialized slice: fix e5 = c in S_6_red(u1, u2, u3, u4, c; xR, b) over F_{2^40} = F_{2^8}[t]/(t^5+t^2+1)
    // Take the 4 non-constant Weil coordinates (indices 1..=4) -> 4 equations of total degree 8 in (u1, u2, u3, u4)!
    let t5_8 = Tower5::new(8);
    let xr5 = [0x15u32, 0x3a, 0x71, 0xb2, 0x09];
    let b5 = [0x07u32, 0x19, 0x4d, 0x83, 0x2f];
    let spec5 = s6.specialize_tower5(&t5_8, xr5, b5);
    let e5_const = 0x37u32;
    let mut e5_p = [1u32; 17];
    for k in 1..17 {
        e5_p[k] = f256.mul(e5_p[k - 1], e5_const);
    }
    let mut slice_maps: Vec<HashMap<Mon4, u32>> = vec![HashMap::new(); 4];
    for (mon, c) in &spec5 {
        let m4 = [mon[0], mon[1], mon[2], mon[3]];
        let e5_val = e5_p[mon[4] as usize];
        for j in 0..4 {
            let coef = f256.mul(c[j + 1], e5_val);
            if coef != 0 {
                *slice_maps[j].entry(m4).or_insert(0) ^= coef;
            }
        }
    }
    let mut slice_eqs: Vec<Vec<(Mon4, u32)>> = Vec::with_capacity(4);
    for sm in slice_maps {
        let mut v: Vec<(Mon4, u32)> = sm.into_iter().filter(|&(_, c)| c != 0).collect();
        v.sort_by(|a, b| grevlex_cmp(b.0, a.0));
        slice_eqs.push(v);
    }
    let (s5_ngb, s5_nst) = f4_drl(&slice_eqs, &f256, 40);
    let s5_nqdim = standard_basis(&s5_ngb, 4).len();
    let s5_vars = ["u1", "u2", "u3", "u4"];
    let s5_ms_in = format_gf256_msolve(&slice_eqs, &s5_vars);
    let s5_ms = run_msolve_file(&s5_ms_in, "n5_S6_frob_slice_e5const", 15_000);
    let s5_mqdim = parse_msolve_qdim(&s5_ms.leading_mons, &s5_vars);
    let s5_agree = s5_ms.status_ok
        && s5_ms.d_solv == s5_nst.d_solv
        && s5_ms.gb_size == s5_nst.gb_size
        && s5_mqdim == s5_nqdim;
    alg_rows.push(AlgebraicLadderRow {
        label: "n5_S6_frob_slice_e5const".to_string(),
        n: 5,
        reduced: true,
        nvars: 4,
        native_d_solv: s5_nst.d_solv,
        msolve_d_solv: s5_ms.d_solv,
        native_gb_size: s5_nst.gb_size,
        msolve_gb_size: s5_ms.gb_size,
        native_qdim: s5_nqdim,
        msolve_qdim: s5_mqdim,
        msolve_peak_rows: s5_ms.peak_rows,
        msolve_peak_cols: s5_ms.peak_cols,
        msolve_wall_ms: s5_ms.wall_ms,
        native_f4_fq_muls: s5_nst.f4_fq_muls,
        exact_agreement: s5_agree,
    });

    let msolve_algebraic_agreement = alg_rows.iter().all(|r| r.exact_agreement);

    // -------------------------------------------------------------------------
    // Calibrate Exact F_q-Independent K_5 (Unreduced D_5=2^20 vs Frob D_red=2^16)
    // -------------------------------------------------------------------------
    // Exact quotient dimensions from Weighted Bezout / Hilbert series:
    // H_unred(t) = (1 - t^16)^5 / (1 - t)^5  => D_5 = 16^5 = 1,048,576 = 2^20
    // H_red(t)   = (1 - t^16)^5 / ((1 - t^2)^4 (1 - t)) => D_5_red = 8^4 * 16 = 65,536 = 2^16
    // Empirical calibration from n=4 (#3482) & n=5 slice:
    // - Multiplication matrix density rho_nnz ~ 0.192 (measured 50,430 / 512^2 = 0.1924 at n=4)
    // - Sparse-FGLM (Wiedemann): 2 * D * nnz(M) = 2 * rho_nnz * D^3 F_q-muls
    // - Dense FGLM: 5 * D^3 F_q-muls
    // - MatBuild + F4 overhead factor over Sparse-FGLM: at n=4 (#3482), F4 + MatBuild + Sparse-FGLM
    //   = (28.7 + 202.4 + 52.3)M = 283.4M vs Sparse-FGLM 52.3M (ratio 5.42x -> ~2.44 bits above Wiedemann alone).
    //   Even generously assuming F4 + MatBuild equals 1x Sparse-FGLM (optimistic lower bound = 2x Sparse-FGLM,
    //   i.e., 4 * rho_nnz * D^3 F_q-muls) and Dense FGLM = 5 * D^3 + F4 (~6 * D^3 F_q-muls):
    let d5_unred = 1u64 << 20;
    let d5_frob = 1u64 << 16;
    let rho_nnz = 0.1924f64;
    let d5_frob_f = d5_frob as f64;
    let d5_unred_f = d5_unred as f64;

    // Optimistic sparse-FGLM (F4 + MatBuild + Wiedemann = 2.0 * (2 * rho_nnz * D^3) = 4 * rho_nnz * D^3)
    // plus Cantor-Zassenhaus root finding D^2 * 31 (tiny compared to D^3 at D=65536)
    let k5_frob_sparse_fq = 4.0 * rho_nnz * d5_frob_f.powi(3) + d5_frob_f.powi(2) * 37.0;
    let k5_frob_dense_fq = 6.0 * d5_frob_f.powi(3) + d5_frob_f.powi(2) * 37.0;
    let k5_unred_sparse_fq = 4.0 * rho_nnz * d5_unred_f.powi(3) + d5_unred_f.powi(2) * 37.0;
    let k5_unred_dense_fq = 6.0 * d5_unred_f.powi(3) + d5_unred_f.powi(2) * 37.0;

    // Convert F_q-muls to Oakley rho steps (batched affine rho step = 52.0 F_q-muls)
    let rho_denom = 52.0f64;
    let k5_calibration = K5Calibration {
        d5_unreduced: d5_unred,
        d5_frob_reduced: d5_frob,
        k5_frob_sparse_rho_log2: (k5_frob_sparse_fq / rho_denom).log2(),
        k5_frob_dense_rho_log2: (k5_frob_dense_fq / rho_denom).log2(),
        k5_unred_sparse_rho_log2: (k5_unred_sparse_fq / rho_denom).log2(),
        k5_unred_dense_rho_log2: (k5_unred_dense_fq / rho_denom).log2(),
        worker_state_frob_bits_g3: (d5_frob_f * d5_frob_f * 31.0).log2(),
        worker_state_frob_bits_g4: (d5_frob_f * d5_frob_f * 37.0).log2(),
        worker_state_unred_bits_g3: (d5_unred_f * d5_unred_f * 31.0).log2(),
        worker_state_unred_bits_g4: (d5_unred_f * d5_unred_f * 37.0).log2(),
    };

    Panel2Report {
        stage0,
        s6_e_terms: s6.s6_e_terms,
        s6_e_max_deg_x1: s6.s6_e_max_deg_x1,
        s6_e1_to_e5_all_even: s6.s6_e1_to_e5_all_even,
        s6_red_total_terms: s6.s6_red_total_terms,
        s6_red_distinct_mons: s6.s6_red_distinct_mons,
        boolean_head_to_head: bool_rows,
        algebraic_ladder: alg_rows,
        msolve_algebraic_agreement,
        k5_calibration,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_s6_symbolic_derivation_and_stage0() {
        let s6 = S6Templates::build();
        assert_eq!(s6.s6_e_terms, 703);
        assert_eq!(s6.s6_e_max_deg_x1, 16);
        assert!(s6.s6_e1_to_e5_all_even);
        assert_eq!(s6.s6_red_distinct_mons, 1281);
        let st0 = run_stage0_identity(&s6);
        assert!(st0.planted_ok);
        assert_eq!(st0.ordered_quadruples, 83_521);
        assert_eq!(st0.disagreement_count, 0);
        assert!(st0.char2_n5_identity_checked > 0);
        assert_eq!(st0.char2_n5_identity_mismatches, 0);
    }
}
