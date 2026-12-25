//! Genus-2 balanced Mumford divisor arithmetic on `C : Y^2 = F_6(X) = a_6 X^6 + a_4 X^4 + a_2 X^2 + a_0`:
//! 1. Full polynomial `xgcd` balanced degree-(2 + 2 -> 2) composition & reduction (`cantor_compose_reduce_poly`),
//! 2. `0`-inversion projective degree-(2 + 2 -> 2) balanced Mumford reducer for `D_shift + phi_2^*(R_j)`
//!    (covering both Lean-proved `phi_1^*(S_1) + phi_2^*(R_j)` and odd-2-coset `D_shift`),
//! 3. Exact anti-invariant Prym `im(1 - iota_1^*)` balanced Mumford composition.

use crate::curves::BiellipticCoverG2;
use crate::field::{Fp, OpMetrics};

/// Balanced degree-2 Mumford divisor `(u(X), v(X))` representing `[Q_1] + [Q_2] - (inf_+ + inf_-)`
/// where `u(X) = X^2 + b_1 X + b_0` (monic degree 2), `v(X) = c_1 X + c_0`, and `u | (F_6 - v^2)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BalancedDiv2 {
    pub b1: u64,
    pub b0: u64,
    pub c1: u64,
    pub c0: u64,
}

impl BalancedDiv2 {
    /// Anti-invariant Prym generator `[P] - [iota_1(P)] === [(x, y)] + [(-x, -y)] - (inf_+ + inf_-)`
    /// for an affine point `P = (x, y)` (`x != 0`) on `C(F_p)`:
    /// `u(X) = X^2 - x^2`, `v(X) = (y / x) X`.
    pub fn from_anti_invariant_point(fp: &Fp, x: u64, y: u64, m: &mut OpMetrics) -> Self {
        let inv_x = fp.inv(x, m).expect("x != 0");
        let b0 = fp.neg(fp.sqr(x, m), m);
        let c1 = fp.mul(y, inv_x, m);
        Self {
            b1: 0,
            b0,
            c1,
            c0: 0,
        }
    }

    /// Even `E_1`-pullback divisor `phi_1^*(S_1) = (X^2 - s_1, y_1)`.
    #[inline]
    pub fn from_phi1_pullback(fp: &Fp, s1: u64, y1: u64, m: &mut OpMetrics) -> Self {
        Self {
            b1: 0,
            b0: fp.neg(s1, m),
            c1: 0,
            c0: y1,
        }
    }

    /// `E_2`-pullback divisor `phi_2^*(R_2) = (X^2 - s_2, k_3 X)`.
    #[inline]
    pub fn from_phi2_pullback(fp: &Fp, s2: u64, k3: u64, m: &mut OpMetrics) -> Self {
        Self {
            b1: 0,
            b0: fp.neg(s2, m),
            c1: k3,
            c0: 0,
        }
    }

    /// Odd `E_1`-coset shift divisor `D_odd = [(x_w, 0)] + [(0, y_0)] - (inf_+ + inf_-)`:
    /// `u(X) = X(X - x_w) = X^2 - x_w X`, `v(X) = -(y_0 / x_w) X + y_0`.
    pub fn from_odd_coset_witness(fp: &Fp, x_w: u64, y_0: u64, m: &mut OpMetrics) -> Self {
        let inv_xw = fp.inv(x_w, m).expect("x_w != 0");
        let b1 = fp.neg(x_w, m);
        let c1 = fp.neg(fp.mul(y_0, inv_xw, m), m);
        Self {
            b1,
            b0: 0,
            c1,
            c0: y_0,
        }
    }

    /// Checks `u(X) | (F_6(X) - v(X)^2)` in `F_p[X]`.
    pub fn is_valid_on(&self, cover: &BiellipticCoverG2) -> bool {
        let fp = &cover.fp;
        let mut m = OpMetrics::default();
        let f6 = [cover.a0, 0, cover.a2, 0, cover.a4, 0, cover.a6];
        let v = [self.c0, self.c1];
        let u = [self.b0, self.b1, 1];
        let v2 = poly_mul(&v, &v, fp, &mut m);
        let diff = poly_sub(&f6, &v2, fp, &mut m);
        let (_, rem) = poly_divmod(&diff, &u, fp, &mut m);
        rem == vec![0]
    }
}

/// Result of `0`-inversion projective balanced Mumford reduction of `D_shift + phi_2^*(R_j)`:
/// non-monic quadratic `u_2 X^2 + u_1 X + u_0` (`u_2 != 0`) and cubic numerator
/// `V_num(X) = w_3 X^3 + w_2 X^2 + w_1 X + w_0` (`V(X) = V_num(X) / denom`).
#[derive(Clone, Copy, Debug)]
pub struct ProjReducedQuad {
    pub u2: u64,
    pub u1: u64,
    pub u0: u64,
    pub denom: u64,
    pub w3: u64,
    pub w2: u64,
    pub w1: u64,
    pub w0: u64,
}

impl ProjReducedQuad {
    /// Evaluates `-V(x) = -(w_3 x^3 + w_2 x^2 + w_1 x + w_0) * inv_denom` in `F_p`.
    #[inline]
    pub fn eval_minus_v(&self, fp: &Fp, inv_denom: u64, x: u64, m: &mut OpMetrics) -> u64 {
        let t1 = fp.add(fp.mul(self.w3, x, m), self.w2, m);
        let t2 = fp.add(fp.mul(t1, x, m), self.w1, m);
        let v_num = fp.add(fp.mul(t2, x, m), self.w0, m);
        fp.neg(fp.mul(v_num, inv_denom, m), m)
    }
}

/// `0`-inversion projective balanced Mumford reduction of `D_shift + phi_2^*(R_j)` where
/// `D_shift = (X^2 + b_1 X + b_0, c_1 X + c_0)` and `phi_2^*(R_j) = (X^2 - s_2, k_3 X)`.
/// Uses the Lean-proved `phi_1^*(S_1)` fast path when `b_1 == 0 && c_1 == 0`, and the exact
/// resultant closed form for general `D_shift`.
#[inline]
pub fn reduce_shift_plus_pullback_proj(
    cover: &BiellipticCoverG2,
    shift: &BalancedDiv2,
    s2: u64,
    k3: u64,
    k3_sq: u64,
    m: &mut OpMetrics,
) -> Option<ProjReducedQuad> {
    let fp = &cover.fp;
    if shift.b1 == 0 && shift.c1 == 0 {
        let s1 = fp.neg(shift.b0, m);
        let y1 = shift.c0;
        let ds = fp.sub(s2, s1, m);
        if ds == 0 {
            return None;
        }
        let ds_sq = fp.sqr(ds, m);
        let u2 = fp.sub(fp.mul(cover.a6, ds_sq, m), k3_sq, m);
        if u2 == 0 {
            return None;
        }
        let two_k3 = fp.add(k3, k3, m);
        let u1 = fp.mul(two_k3, y1, m);
        let a4_ds2 = fp.mul(cover.a4, ds_sq, m);
        let y1_sq = fp.sqr(y1, m);
        let two_k3_sq_s1 = fp.mul(fp.add(k3_sq, k3_sq, m), s1, m);
        let s12_u2 = fp.mul(fp.add(s1, s2, m), u2, m);
        let u0 = fp.add(
            fp.add(fp.sub(a4_ds2, y1_sq, m), two_k3_sq_s1, m),
            s12_u2,
            m,
        );
        let neg_y1 = fp.neg(y1, m);
        let w1 = fp.neg(fp.mul(k3, s1, m), m);
        let w0 = fp.mul(y1, s2, m);
        Some(ProjReducedQuad {
            u2,
            u1,
            u0,
            denom: ds,
            w3: k3,
            w2: neg_y1,
            w1,
            w0,
        })
    } else {
        let b0_plus_s2 = fp.add(shift.b0, s2, m);
        let b1_sq = fp.sqr(shift.b1, m);
        let denom = fp.sub(fp.sqr(b0_plus_s2, m), fp.mul(b1_sq, s2, m), m);
        if denom == 0 {
            return None;
        }
        let d1 = fp.sub(shift.c1, k3, m);
        let d0 = shift.c0;
        let a1 = fp.sub(
            fp.mul(shift.b1, d0, m),
            fp.mul(b0_plus_s2, d1, m),
            m,
        );
        let b1_b0 = fp.mul(shift.b1, shift.b0, m);
        let a0 = fp.sub(
            fp.mul(fp.sub(b1_sq, b0_plus_s2, m), d0, m),
            fp.mul(b1_b0, d1, m),
            m,
        );
        let w3 = a1;
        let w2 = a0;
        let w1 = fp.sub(fp.mul(denom, k3, m), fp.mul(s2, a1, m), m);
        let w0 = fp.neg(fp.mul(s2, a0, m), m);

        let d_sq = fp.sqr(denom, m);
        let u2 = fp.sub(fp.mul(cover.a6, d_sq, m), fp.sqr(w3, m), m);
        if u2 == 0 {
            return None;
        }
        let two_w3_w2 = fp.mul(fp.add(w3, w3, m), w2, m);
        let u1 = fp.neg(fp.add(two_w3_w2, fp.mul(shift.b1, u2, m), m), m);
        let two_w3_w1 = fp.mul(fp.add(w3, w3, m), w1, m);
        let b0_minus_s2 = fp.sub(shift.b0, s2, m);
        let u0 = fp.sub(
            fp.sub(
                fp.sub(
                    fp.sub(fp.mul(cover.a4, d_sq, m), fp.sqr(w2, m), m),
                    two_w3_w1,
                    m,
                ),
                fp.mul(shift.b1, u1, m),
                m,
            ),
            fp.mul(b0_minus_s2, u2, m),
            m,
        );
        Some(ProjReducedQuad {
            u2,
            u1,
            u0,
            denom,
            w3,
            w2,
            w1,
            w0,
        })
    }
}

/// Anti-invariant Prym Mumford divisor state in `im(1 - iota_1^*) subset ker(phi_{1*})`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AntiInvPrymDiv {
    /// Zero divisor in `Jac(C)`.
    Zero,
    /// Unbalanced infinity class `+-([inf_+] - [inf_-])` when `v_3^2 == a_6` (not supported on affine `F_C`).
    AtInfinity,
    /// Finite balanced anti-invariant divisor `(X^2 - s, k X)` (`s != 0`).
    Finite(u64, u64),
}

/// Exact balanced Mumford composition of two anti-invariant Prym divisors
/// `(X^2 - s_1, k_1 X)` and `(X^2 - s_2, k_2 X)` on `C : Y^2 = F_6(X)`
/// (handles distinct `s_1 != s_2`, opposite cancellation `D_1 + (-D_1) = 0`, and tangent doubling `2 D_1`).
pub fn compose_anti_invariant_prym(
    cover: &BiellipticCoverG2,
    d1: AntiInvPrymDiv,
    d2: AntiInvPrymDiv,
    m: &mut OpMetrics,
) -> AntiInvPrymDiv {
    let fp = &cover.fp;
    match (d1, d2) {
        (AntiInvPrymDiv::AtInfinity, _) | (_, AntiInvPrymDiv::AtInfinity) => {
            AntiInvPrymDiv::AtInfinity
        }
        (AntiInvPrymDiv::Zero, d) => d,
        (d, AntiInvPrymDiv::Zero) => d,
        (AntiInvPrymDiv::Finite(s1, k1), AntiInvPrymDiv::Finite(s2, k2)) => {
            let (v3, v1) = if s1 != s2 {
                let ds = fp.sub(s2, s1, m);
                let Some(inv_ds) = fp.inv(ds, m) else {
                    return AntiInvPrymDiv::AtInfinity;
                };
                let v3 = fp.mul(fp.sub(k2, k1, m), inv_ds, m);
                let v1 = fp.sub(k1, fp.mul(v3, s1, m), m);
                (v3, v1)
            } else {
                if fp.add(k1, k2, m) == 0 {
                    return AntiInvPrymDiv::Zero;
                }
                if k1 == 0 || s1 == 0 {
                    return AntiInvPrymDiv::AtInfinity;
                }
                debug_assert_eq!(k1, k2);
                let s1_sq = fp.sqr(s1, m);
                let three_a6 = fp.add(fp.add(cover.a6, cover.a6, m), cover.a6, m);
                let two_a4 = fp.add(cover.a4, cover.a4, m);
                let df_ds1 = fp.add(
                    fp.add(fp.mul(three_a6, s1_sq, m), fp.mul(two_a4, s1, m), m),
                    cover.a2,
                    m,
                );
                let num = fp.sub(df_ds1, fp.sqr(k1, m), m);
                let two_s1_k1 = fp.mul(fp.add(s1, s1, m), k1, m);
                let Some(inv_den) = fp.inv(two_s1_k1, m) else {
                    return AntiInvPrymDiv::AtInfinity;
                };
                let v3 = fp.mul(num, inv_den, m);
                let v1 = fp.sub(k1, fp.mul(v3, s1, m), m);
                (v3, v1)
            };
            let lead = fp.sub(cover.a6, fp.sqr(v3, m), m);
            if lead == 0 {
                return AntiInvPrymDiv::AtInfinity;
            }
            let Some(inv_lead) = fp.inv(lead, m) else {
                return AntiInvPrymDiv::AtInfinity;
            };
            let two_v3_v1 = fp.mul(fp.add(v3, v3, m), v1, m);
            let ratio = fp.mul(fp.sub(cover.a4, two_v3_v1, m), inv_lead, m);
            let s3 = fp.neg(fp.add(fp.add(s1, s2, m), ratio, m), m);
            if s3 == 0 {
                return AntiInvPrymDiv::AtInfinity;
            }
            let k3 = fp.neg(fp.add(fp.mul(v3, s3, m), v1, m), m);
            AntiInvPrymDiv::Finite(s3, k3)
        }
    }
}

// ============================================================================
// Reference univariate `F_p[X]` balanced Cantor arithmetic (for shift setup & unit tests)
// ============================================================================

fn poly_trim(mut p: Vec<u64>) -> Vec<u64> {
    while p.len() > 1 && *p.last().unwrap() == 0 {
        p.pop();
    }
    p
}

fn poly_add(a: &[u64], b: &[u64], fp: &Fp, m: &mut OpMetrics) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        out.push(fp.add(
            a.get(i).copied().unwrap_or(0),
            b.get(i).copied().unwrap_or(0),
            m,
        ));
    }
    poly_trim(out)
}

fn poly_sub(a: &[u64], b: &[u64], fp: &Fp, m: &mut OpMetrics) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        out.push(fp.sub(
            a.get(i).copied().unwrap_or(0),
            b.get(i).copied().unwrap_or(0),
            m,
        ));
    }
    poly_trim(out)
}

fn poly_mul(a: &[u64], b: &[u64], fp: &Fp, m: &mut OpMetrics) -> Vec<u64> {
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        for (j, &bv) in b.iter().enumerate() {
            let prod = fp.mul(av, bv, m);
            out[i + j] = fp.add(out[i + j], prod, m);
        }
    }
    poly_trim(out)
}

fn poly_divmod(a: &[u64], b: &[u64], fp: &Fp, m: &mut OpMetrics) -> (Vec<u64>, Vec<u64>) {
    let mut rem = poly_trim(a.to_vec());
    let div = poly_trim(b.to_vec());
    assert!(!(div.len() == 1 && div[0] == 0));
    if rem.len() < div.len() {
        return (vec![0], rem);
    }
    let inv_lead = fp.inv(*div.last().unwrap(), m).unwrap();
    let mut quo = vec![0u64; rem.len() - div.len() + 1];
    while rem.len() >= div.len() && !(rem.len() == 1 && rem[0] == 0) {
        let shift = rem.len() - div.len();
        let fac = fp.mul(*rem.last().unwrap(), inv_lead, m);
        quo[shift] = fac;
        for i in 0..div.len() {
            let prod = fp.mul(fac, div[i], m);
            rem[shift + i] = fp.sub(rem[shift + i], prod, m);
        }
        rem = poly_trim(rem);
    }
    (poly_trim(quo), rem)
}

fn poly_xgcd(a: &[u64], b: &[u64], fp: &Fp, m: &mut OpMetrics) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
    let mut old_r = poly_trim(a.to_vec());
    let mut r = poly_trim(b.to_vec());
    let mut old_s = vec![1u64];
    let mut s = vec![0u64];
    let mut old_t = vec![0u64];
    let mut t = vec![1u64];
    while !(r.len() == 1 && r[0] == 0) {
        let (quo, rem) = poly_divmod(&old_r, &r, fp, m);
        old_r = r;
        r = rem;
        let qs = poly_mul(&quo, &s, fp, m);
        let ns = poly_sub(&old_s, &qs, fp, m);
        old_s = s;
        s = ns;
        let qt = poly_mul(&quo, &t, fp, m);
        let nt = poly_sub(&old_t, &qt, fp, m);
        old_t = t;
        t = nt;
    }
    let inv = fp.inv(*old_r.last().unwrap(), m).unwrap();
    let g = old_r.into_iter().map(|c| fp.mul(c, inv, m)).collect();
    let u = old_s.into_iter().map(|c| fp.mul(c, inv, m)).collect();
    let v = old_t.into_iter().map(|c| fp.mul(c, inv, m)).collect();
    (g, u, v)
}

/// Full polynomial `xgcd` balanced degree-(2 + 2 -> 2) Cantor composition and reduction
/// on `C : Y^2 = F_6(X)`. Returns `None` if the reduced divisor degenerates below degree 2.
pub fn cantor_compose_reduce_poly(
    cover: &BiellipticCoverG2,
    d1: &BalancedDiv2,
    d2: &BalancedDiv2,
    m: &mut OpMetrics,
) -> Option<BalancedDiv2> {
    let fp = &cover.fp;
    let f6 = [cover.a0, 0, cover.a2, 0, cover.a4, 0, cover.a6];
    let u1 = [d1.b0, d1.b1, 1];
    let v1 = poly_trim(vec![d1.c0, d1.c1]);
    let u2 = [d2.b0, d2.b1, 1];
    let v2 = poly_trim(vec![d2.c0, d2.c1]);

    let (g1, e1, e2) = poly_xgcd(&u1, &u2, fp, m);
    let (u_comp, v_comp) = if g1 == vec![1] {
        let diff_v = poly_sub(&v2, &v1, fp, m);
        let (_, h) = poly_divmod(&poly_mul(&e1, &diff_v, fp, m), &u2, fp, m);
        let v_out = poly_add(&v1, &poly_mul(&u1, &h, fp, m), fp, m);
        let u_out = poly_mul(&u1, &u2, fp, m);
        (u_out, v_out)
    } else {
        let v_sum = poly_add(&v1, &v2, fp, m);
        let (d_gcd, c1, c2) = poly_xgcd(&g1, &v_sum, fp, m);
        let s1 = poly_mul(&c1, &e1, fp, m);
        let s2 = poly_mul(&c1, &e2, fp, m);
        let s3 = c2;
        let (u1d, _) = poly_divmod(&u1, &d_gcd, fp, m);
        let (u2d, _) = poly_divmod(&u2, &d_gcd, fp, m);
        let u_out = poly_mul(&u1d, &u2d, fp, m);

        let t1 = poly_mul(&s1, &poly_mul(&u1, &v2, fp, m), fp, m);
        let t2 = poly_mul(&s2, &poly_mul(&u2, &v1, fp, m), fp, m);
        let v1v2_f = poly_add(&poly_mul(&v1, &v2, fp, m), &f6, fp, m);
        let t3 = poly_mul(&s3, &v1v2_f, fp, m);
        let num = poly_add(&poly_add(&t1, &t2, fp, m), &t3, fp, m);
        let (q_num, _) = poly_divmod(&num, &d_gcd, fp, m);
        let (_, v_out) = poly_divmod(&q_num, &u_out, fp, m);
        (u_out, v_out)
    };

    if u_comp.len() - 1 == 2 {
        let inv = fp.inv(*u_comp.last().unwrap(), m)?;
        let b0 = fp.mul(u_comp[0], inv, m);
        let b1 = fp.mul(u_comp[1], inv, m);
        let u_mon = [b0, b1, 1];
        let (_, v_rem) = poly_divmod(&v_comp, &u_mon, fp, m);
        return Some(BalancedDiv2 {
            b1,
            b0,
            c1: v_rem.get(1).copied().unwrap_or(0),
            c0: v_rem[0],
        });
    }
    if u_comp.len() - 1 != 4 {
        return None;
    }
    let v_sq = poly_mul(&v_comp, &v_comp, fp, m);
    let diff = poly_sub(&f6, &v_sq, fp, m);
    let (u_raw, rem) = poly_divmod(&diff, &u_comp, fp, m);
    debug_assert_eq!(rem, vec![0]);
    if u_raw.len() - 1 != 2 {
        return None;
    }
    let inv = fp.inv(u_raw[2], m)?;
    let b0 = fp.mul(u_raw[0], inv, m);
    let b1 = fp.mul(u_raw[1], inv, m);
    let u_mon = [b0, b1, 1];
    let neg_v = poly_sub(&[0], &v_comp, fp, m);
    let (_, v_new) = poly_divmod(&neg_v, &u_mon, fp, m);
    Some(BalancedDiv2 {
        b1,
        b0,
        c1: v_new.get(1).copied().unwrap_or(0),
        c0: v_new[0],
    })
}
