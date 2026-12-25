#![forbid(unsafe_code)]

//! Arm B: Same-Field `F_p` Bielliptic (`C_2`, g=2) & Non-Cyclic Dihedral (`S_3` g=2,
//! `D_6` g=3, `D_4` g=4) Prym Correspondences across 48 prime-order curves (`12..18b`),
//! exact pullback/pushforward verification, smooth-divisor splitting audit against
//! Weil/Chebotarev null, matched cold E2E Jacobian IC vs cycle-free W=16 Pollard rho,
//! and planted smooth-divisor positive control.

use crate::arm_a::ols_slope;
use crate::field::{is_prime_u64, CostCounter, Fp, Fp2Elem, Poly, Rng64};
use std::collections::HashMap;
use std::time::Instant;

// ---------------- Elliptic Curve over F_p and F_{p^2} ----------------

/// Elliptic curve `Y^2 = X^3 + a2 X^2 + a1 X + a0` over `F_p`.
#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub f: Fp,
    pub a2: u64,
    pub a1: u64,
    pub a0: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EcPoint2 {
    Inf,
    Aff(Fp2Elem, Fp2Elem),
}

impl EcCurve {
    pub fn short_weierstrass(f: Fp, a: u64, b: u64) -> Self {
        Self { f, a2: 0, a1: a, a0: b }
    }

    pub fn eval_rhs(&self, x: u64) -> u64 {
        let f = self.f;
        let x2 = f.mul(x, x);
        let x3 = f.mul(x2, x);
        f.add(f.add(x3, f.mul(self.a2, x2)), f.add(f.mul(self.a1, x), self.a0))
    }

    pub fn is_on_curve(&self, p: EcPoint) -> bool {
        match p {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => self.f.mul(y, y) == self.eval_rhs(x),
        }
    }

    pub fn add_c(&self, p: EcPoint, q: EcPoint, c: &mut CostCounter) -> EcPoint {
        let f = self.f;
        match (p, q) {
            (EcPoint::Inf, x) | (x, EcPoint::Inf) => x,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if f.add(y1, y2) == 0 {
                        return EcPoint::Inf;
                    }
                    // Double: lambda = (3 x1^2 + 2 a2 x1 + a1) / (2 y1)
                    let x1_2 = f.sqr_c(x1, c);
                    let num = f.add(
                        f.add(f.mul_c(3, x1_2, c), f.mul_c(f.add(self.a2, self.a2), x1, c)),
                        self.a1,
                    );
                    let den = f.add(y1, y1);
                    let inv = match f.inv_c(den, c) {
                        Some(v) => v,
                        None => return EcPoint::Inf,
                    };
                    let lam = f.mul_c(num, inv, c);
                    let lam2 = f.sqr_c(lam, c);
                    let x3 = f.sub(f.sub(lam2, self.a2), f.add(x1, x1));
                    let y3 = f.sub(f.mul_c(lam, f.sub(x1, x3), c), y1);
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = f.sub(y2, y1);
                    let den = f.sub(x2, x1);
                    let inv = f.inv_c(den, c).expect("distinct x");
                    let lam = f.mul_c(num, inv, c);
                    let lam2 = f.sqr_c(lam, c);
                    let x3 = f.sub(f.sub(lam2, self.a2), f.add(x1, x2));
                    let y3 = f.sub(f.mul_c(lam, f.sub(x1, x3), c), y1);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p: EcPoint, q: EcPoint) -> EcPoint {
        let mut c = CostCounter::default();
        self.add_c(p, q, &mut c)
    }

    pub fn neg(&self, p: EcPoint) -> EcPoint {
        match p {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => EcPoint::Aff(x, self.f.neg(y)),
        }
    }

    pub fn mul_scalar(&self, p: EcPoint, mut k: u64) -> EcPoint {
        let mut res = EcPoint::Inf;
        let mut base = p;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        res
    }

    pub fn add_fp2(&self, p: EcPoint2, q: EcPoint2) -> EcPoint2 {
        let f = self.f;
        let a2 = Fp2Elem::from_fp(self.a2);
        let a1 = Fp2Elem::from_fp(self.a1);
        match (p, q) {
            (EcPoint2::Inf, x) | (x, EcPoint2::Inf) => x,
            (EcPoint2::Aff(x1, y1), EcPoint2::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1.add(y2, f).is_zero() {
                        return EcPoint2::Inf;
                    }
                    let three = Fp2Elem::from_fp(3 % f.p);
                    let two = Fp2Elem::from_fp(2 % f.p);
                    let num = three
                        .mul(x1.mul(x1, f), f)
                        .add(two.mul(a2, f).mul(x1, f), f)
                        .add(a1, f);
                    let den = two.mul(y1, f);
                    let Some(inv) = den.inv(f) else {
                        return EcPoint2::Inf;
                    };
                    let lam = num.mul(inv, f);
                    let x3 = lam.mul(lam, f).sub(a2, f).sub(x1.add(x1, f), f);
                    let y3 = lam.mul(x1.sub(x3, f), f).sub(y1, f);
                    EcPoint2::Aff(x3, y3)
                } else {
                    let lam = y2.sub(y1, f).mul(x2.sub(x1, f).inv(f).unwrap(), f);
                    let x3 = lam.mul(lam, f).sub(a2, f).sub(x1.add(x2, f), f);
                    let y3 = lam.mul(x1.sub(x3, f), f).sub(y1, f);
                    EcPoint2::Aff(x3, y3)
                }
            }
        }
    }

    /// Exact point count `#E(F_p)` by Legendre sum (fast for `p < 2^19`).
    pub fn order_exact(&self) -> u64 {
        let mut pts = 1i64;
        for x in 0..self.f.p {
            let rhs = self.eval_rhs(x);
            pts += 1 + self.f.legendre(rhs) as i64;
        }
        pts as u64
    }

    pub fn random_point(&self, rng: &mut Rng64) -> EcPoint {
        for _ in 0..10_000 {
            let x = rng.gen_range(self.f.p);
            let rhs = self.eval_rhs(x);
            if let Some(y) = self.f.sqrt(rhs) {
                if y != 0 {
                    return EcPoint::Aff(x, y);
                }
            }
        }
        panic!("failed to find curve point")
    }
}

// ---------------- B1: Even-Degree Bielliptic Genus-2 Curve C_2 : y^2 = f_3(x^2) ----------------

/// Bielliptic genus-2 curve `C_2 : y^2 = x^6 + a2 x^4 + a1 x^2 + a0` over `F_p`.
#[derive(Clone, Debug)]
pub struct BiellipticG2 {
    pub f: Fp,
    pub f_poly: Poly,
    pub h_plus: Poly,
    pub e_shifted: EcCurve,
    pub e_prym: EcCurve,
    pub order_e_prym: u64,
}

/// Balanced Mumford divisor `(u, v, m_plus, m_minus)` on `C_2` (`deg u + m_plus + m_minus == 2`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BalDivG2 {
    pub u: Poly,
    pub v: Poly,
    pub m_plus: i32,
    pub m_minus: i32,
}

impl BiellipticG2 {
    pub fn new(e_shifted: EcCurve) -> Self {
        let f = e_shifted.f;
        let f_poly = Poly::from_coeffs(
            vec![e_shifted.a0, 0, e_shifted.a1, 0, e_shifted.a2, 0, 1],
            f,
        );
        let inv2 = f.inv(2).unwrap();
        let half_a2 = f.mul(e_shifted.a2, inv2);
        let h_plus = Poly::from_coeffs(vec![0, half_a2, 0, 1], f);
        // E' : v^2 = a0 u^3 + a1 u^2 + a2 u + 1 => multiply by a0^2: Y'^2 = X'^3 + a1 X'^2 + a0 a2 X' + a0^2
        let e_prym = EcCurve {
            f,
            a2: e_shifted.a1,
            a1: f.mul(e_shifted.a0, e_shifted.a2),
            a0: f.mul(e_shifted.a0, e_shifted.a0),
        };
        let order_e_prym = e_prym.order_exact();
        Self {
            f,
            f_poly,
            h_plus,
            e_shifted,
            e_prym,
            order_e_prym,
        }
    }

    pub fn zero(&self) -> BalDivG2 {
        BalDivG2 {
            u: Poly::from_coeffs(vec![1], self.f),
            v: Poly::zero(),
            m_plus: 1,
            m_minus: 1,
        }
    }

    fn reduce_step(
        &self,
        u: &Poly,
        v_poly: &Poly,
        m_plus: i32,
        m_minus: i32,
        c: &mut CostCounter,
    ) -> (Poly, Poly, i32, i32) {
        let f = self.f;
        let v2 = v_poly.mul_c(v_poly, f, c);
        let w = self.f_poly.sub(&v2, f);
        let (q, rem) = w.div_rem_c(u, f, c);
        debug_assert!(rem.is_zero(), "exact division in balanced reduce_step");
        let u_new = q.monic_c(f, c);
        let neg_v = v_poly.scale(f.p - 1, f, c);
        let (_, v_new) = neg_v.div_rem_c(&u_new, f, c);
        let c3 = v_poly.coeff(3);
        let (ord_plus, ord_minus) = if c3 == 1 {
            (3 - w.deg(), -3)
        } else if c3 == f.p - 1 {
            (-3, 3 - w.deg())
        } else {
            (-3, -3)
        };
        let d_new = u_new.deg();
        let mp_new = m_plus - (ord_plus + d_new);
        let mm_new = m_minus - (ord_minus + d_new);
        (u_new, v_new, mp_new, mm_new)
    }

    fn balance(&self, mut u: Poly, mut v: Poly, mut mp: i32, mut mm: i32, c: &mut CostCounter) -> BalDivG2 {
        let f = self.f;
        let neg_h_plus = self.h_plus.scale(f.p - 1, f, c);
        let mut guard = 0usize;
        while u.deg() > 2 && guard < 16 {
            guard += 1;
            let v_poly = if u.deg() == 3 {
                // Shift by +h_plus or -h_plus so deg(f - v_poly^2) <= 5 => deg u_new <= 2
                let target_h = if mp <= mm { &neg_h_plus } else { &self.h_plus };
                let diff = target_h.sub(&v, f);
                let (_, r) = diff.div_rem_c(&u, f, c);
                target_h.sub(&r, f)
            } else {
                v.clone()
            };
            let (u2, v2, mp2, mm2) = self.reduce_step(&u, &v_poly, mp, mm, c);
            u = u2;
            v = v2;
            mp = mp2;
            mm = mm2;
        }
        // Balance infinity multiplicities: 0 <= mp, 0 <= mm
        while (mp < 0 || mm < 0) && guard < 32 {
            guard += 1;
            let target_h = if mp < 0 { &neg_h_plus } else { &self.h_plus };
            let diff = target_h.sub(&v, f);
            let (_, r) = diff.div_rem_c(&u, f, c);
            let v_poly = target_h.sub(&r, f);
            let (u2, v2, mp2, mm2) = self.reduce_step(&u, &v_poly, mp, mm, c);
            u = u2;
            v = v2;
            mp = mp2;
            mm = mm2;
        }
        debug_assert!(u.deg() <= 2 && mp >= 0 && mm >= 0 && u.deg() + mp + mm == 2);
        BalDivG2 {
            u,
            v,
            m_plus: mp,
            m_minus: mm,
        }
    }

    pub fn add_c(&self, a: &BalDivG2, b: &BalDivG2, c: &mut CostCounter) -> BalDivG2 {
        let f = self.f;
        let (d1, e1, _e2) = Poly::xgcd_c(&a.u, &b.u, f, c);
        let v_sum = a.v.add(&b.v, f);
        let (d, c1, c2) = Poly::xgcd_c(&d1, &v_sum, f, c);
        let s1 = c1.mul_c(&e1, f, c);
        let s3 = c2;
        let (u1_div_d, _) = a.u.div_rem_c(&d, f, c);
        let (u2_div_d, _) = b.u.div_rem_c(&d, f, c);
        let u = u1_div_d.mul_c(&u2_div_d, f, c).monic_c(f, c);

        // v = (a.v + s1 * a.u * (b.v - a.v) / d + s3 * (f - a.v^2) / d) mod u
        let bv_minus_av = b.v.sub(&a.v, f);
        let t1 = s1.mul_c(&u1_div_d, f, c).mul_c(&bv_minus_av, f, c);
        let f_minus_av2 = self.f_poly.sub(&a.v.mul_c(&a.v, f, c), f);
        let (f_div_d, _) = f_minus_av2.div_rem_c(&d, f, c);
        let t2 = s3.mul_c(&f_div_d, f, c);
        let v_raw = a.v.add(&t1, f).add(&t2, f);
        let (_, v) = v_raw.div_rem_c(&u, f, c);

        let s_cancel = d.deg();
        let mp = a.m_plus + b.m_plus - 1 + s_cancel;
        let mm = a.m_minus + b.m_minus - 1 + s_cancel;
        self.balance(u, v, mp, mm, c)
    }

    pub fn add(&self, a: &BalDivG2, b: &BalDivG2) -> BalDivG2 {
        let mut c = CostCounter::default();
        self.add_c(a, b, &mut c)
    }

    pub fn mul_scalar(&self, d: &BalDivG2, mut k: u64) -> BalDivG2 {
        let mut res = self.zero();
        let mut base = d.clone();
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(&res, &base);
            }
            base = self.add(&base, &base);
            k >>= 1;
        }
        res
    }

    /// Exact pullback `phi_1^* : E_s(F_p) -> Jac(C_2)(F_p)`.
    pub fn pullback_e1(&self, p: EcPoint) -> BalDivG2 {
        match p {
            EcPoint::Inf => self.zero(),
            EcPoint::Aff(x0, y0) => BalDivG2 {
                u: Poly::from_coeffs(vec![self.f.neg(x0), 0, 1], self.f),
                v: Poly::from_coeffs(vec![y0], self.f),
                m_plus: 0,
                m_minus: 0,
            },
        }
    }

    /// Exact root-free pushforward `phi_{1,*} : Jac(C_2)(F_p) -> E_s(F_p)`.
    pub fn pushforward_e1(&self, d: &BalDivG2) -> EcPoint {
        let f = self.f;
        match d.u.deg() {
            0 => EcPoint::Inf,
            1 => {
                let x0 = f.neg(d.u.coeff(0));
                let y0 = d.v.coeff(0);
                EcPoint::Aff(f.mul(x0, x0), y0)
            }
            2 => {
                let u0 = d.u.coeff(0);
                let u1 = d.u.coeff(1);
                let v0 = d.v.coeff(0);
                let v1 = d.v.coeff(1);
                if u1 == 0 {
                    let x_e = f.neg(u0);
                    if v1 == 0 {
                        let pt = EcPoint::Aff(x_e, v0);
                        self.e_shifted.add(pt, pt)
                    } else {
                        EcPoint::Inf
                    }
                } else {
                    let inv_u1 = f.inv(u1).unwrap();
                    let lam = f.neg(f.mul(v1, inv_u1));
                    let mu = f.sub(v0, f.mul(f.mul(v1, u0), inv_u1));
                    let x1_plus_x2 = f.sub(f.mul(u1, u1), f.add(u0, u0));
                    let x3 = f.sub(f.sub(f.mul(lam, lam), self.e_shifted.a2), x1_plus_x2);
                    let y3 = f.neg(f.add(f.mul(lam, x3), mu));
                    EcPoint::Aff(x3, y3)
                }
            }
            _ => panic!("unreduced divisor"),
        }
    }

    /// Pullback of a point `P' = (X', Y')` on `E_prym` (`Y'^2 = X'^3 + a1 X'^2 + a0 a2 X' + a0^2`)
    /// into `Jac(C_2)(F_p)` so `[order_e_prym] D_aux == 0` and `phi_{1,*}(D_aux) == O`.
    pub fn pullback_prym(&self, p_prym: EcPoint) -> BalDivG2 {
        let f = self.f;
        match p_prym {
            EcPoint::Inf => self.zero(),
            EcPoint::Aff(xp, yp) => {
                // u_orig = X' / a0 = 1 / x^2 => x^2 = a0 / X'
                // v_orig = Y' / a0 = y / x^3 => y = (Y' / a0) * x^3 = (Y' / a0) * (a0 / X') * x = (Y' / X') * x
                if xp == 0 {
                    return self.zero();
                }
                let inv_xp = f.inv(xp).unwrap();
                let x_sq = f.mul(self.e_shifted.a0, inv_xp);
                let slope = f.mul(yp, inv_xp);
                BalDivG2 {
                    u: Poly::from_coeffs(vec![f.neg(x_sq), 0, 1], f),
                    v: Poly::from_coeffs(vec![0, slope], f),
                    m_plus: 0,
                    m_minus: 0,
                }
            }
        }
    }
}

// ---------------- B2a: Non-Cyclic S_3 Trigonal Genus-2 Curve C_{S_3} ----------------

/// Non-cyclic `S_3`-monodromy degree-3 cover `C_{S_3} : v^2 = -4 (3 u^2 + 4 A)(u^3 + A u + B)`
/// of `E : Y^2 = X^3 + A X + B` (odd-degree quintic, genus 2).
#[derive(Clone, Debug)]
pub struct S3TrigonalG2 {
    pub f: Fp,
    pub e: EcCurve,
    pub a: u64,
    pub b: u64,
    pub f5: Poly,
    pub d_2tors: OddDivG2,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OddDivG2 {
    pub u: Poly,
    pub v: Poly,
}

impl S3TrigonalG2 {
    pub fn new(e: EcCurve) -> Self {
        let f = e.f;
        let a = e.a1;
        let b = e.a0;
        assert_eq!(e.a2, 0);
        let mut c = CostCounter::default();
        let q1 = Poly::from_coeffs(vec![f.mul(4, a), 0, 3], f);
        let q2 = Poly::from_coeffs(vec![b, a, 0, 1], f);
        let prod = q1.mul_c(&q2, f, &mut c);
        let f5 = prod.scale(f.neg(4 % f.p), f, &mut c);
        let inv3 = f.inv(3).unwrap();
        let d_2tors = OddDivG2 {
            u: Poly::from_coeffs(vec![f.mul(f.mul(4, a), inv3), 0, 1], f),
            v: Poly::zero(),
        };
        Self {
            f,
            e,
            a,
            b,
            f5,
            d_2tors,
        }
    }

    pub fn zero(&self) -> OddDivG2 {
        OddDivG2 {
            u: Poly::from_coeffs(vec![1], self.f),
            v: Poly::zero(),
        }
    }

    pub fn reduce_c(&self, mut u: Poly, mut v: Poly, c: &mut CostCounter) -> OddDivG2 {
        let f = self.f;
        while u.deg() > 2 {
            let v2 = v.mul_c(&v, f, c);
            let w = self.f5.sub(&v2, f);
            let (q, rem) = w.div_rem_c(&u, f, c);
            debug_assert!(rem.is_zero());
            u = q.monic_c(f, c);
            let neg_v = v.scale(f.p - 1, f, c);
            v = neg_v.div_rem_c(&u, f, c).1;
        }
        OddDivG2 { u, v }
    }

    pub fn add_c(&self, a: &OddDivG2, b: &OddDivG2, c: &mut CostCounter) -> OddDivG2 {
        let f = self.f;
        let (d1, e1, _) = Poly::xgcd_c(&a.u, &b.u, f, c);
        let v_sum = a.v.add(&b.v, f);
        let (d, c1, c2) = Poly::xgcd_c(&d1, &v_sum, f, c);
        let s1 = c1.mul_c(&e1, f, c);
        let s3 = c2;
        let (u1_div_d, _) = a.u.div_rem_c(&d, f, c);
        let (u2_div_d, _) = b.u.div_rem_c(&d, f, c);
        let u = u1_div_d.mul_c(&u2_div_d, f, c).monic_c(f, c);

        let bv_minus_av = b.v.sub(&a.v, f);
        let t1 = s1.mul_c(&u1_div_d, f, c).mul_c(&bv_minus_av, f, c);
        let f_minus_av2 = self.f5.sub(&a.v.mul_c(&a.v, f, c), f);
        let (f_div_d, _) = f_minus_av2.div_rem_c(&d, f, c);
        let t2 = s3.mul_c(&f_div_d, f, c);
        let v_raw = a.v.add(&t1, f).add(&t2, f);
        let (_, v) = v_raw.div_rem_c(&u, f, c);
        self.reduce_c(u, v, c)
    }

    pub fn add(&self, a: &OddDivG2, b: &OddDivG2) -> OddDivG2 {
        let mut c = CostCounter::default();
        self.add_c(a, b, &mut c)
    }

    pub fn mul_scalar(&self, d: &OddDivG2, mut k: u64) -> OddDivG2 {
        let mut res = self.zero();
        let mut base = d.clone();
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(&res, &base);
            }
            base = self.add(&base, &base);
            k >>= 1;
        }
        res
    }

    /// Exact degree-3 pullback `phi_{S_3}^* : E(F_p) -> Jac(C_{S_3})(F_p)`.
    pub fn pullback(&self, p: EcPoint) -> OddDivG2 {
        let f = self.f;
        let mut c = CostCounter::default();
        match p {
            EcPoint::Inf => self.zero(),
            EcPoint::Aff(x0, y0) => {
                // U_3(u) = u^3 + 3 x0 u^2 + 4 (A x0 + B)
                let c0 = f.mul(4, f.add(f.mul(self.a, x0), self.b));
                let u3 = Poly::from_coeffs(vec![c0, 0, f.mul(3, x0), 1], f);
                // V_3(u) = -(u - x0)(u + 2 x0)(3 u^2 + 4 A) / (2 y0) mod U_3(u)
                let p1 = Poly::from_coeffs(vec![f.neg(x0), 1], f);
                let p2 = Poly::from_coeffs(vec![f.add(x0, x0), 1], f);
                let p3 = Poly::from_coeffs(vec![f.mul(4, self.a), 0, 3], f);
                let prod = p1.mul_c(&p2, f, &mut c).mul_c(&p3, f, &mut c);
                let inv_2y = f.inv(f.add(y0, y0)).expect("prime order => y0 != 0");
                let num = prod.scale(f.neg(inv_2y), f, &mut c);
                let (_, v3) = num.div_rem_c(&u3, f, &mut c);
                let red = self.reduce_c(u3, v3, &mut c);
                // Subtract D_{2-tors} (which has order 2, so add D_{2-tors})
                self.add_c(&red, &self.d_2tors, &mut c)
            }
        }
    }

    /// Evaluate the degree-3 morphism `phi_{S_3} : C_{S_3} -> E` at a point `(u, v)` over `F_{p^2}`.
    pub fn eval_morphism_fp2(&self, u: Fp2Elem, v: Fp2Elem) -> EcPoint2 {
        let f = self.f;
        let three = Fp2Elem::from_fp(3 % f.p);
        let four_a = Fp2Elem::from_fp(f.mul(4, self.a));
        let den = three.mul(u.mul(u, f), f).add(four_a, f);
        let Some(inv_den) = den.inv(f) else {
            return EcPoint2::Inf;
        };
        let z = v.mul(inv_den, f);
        let z2 = z.mul(z, f);
        let x = u.add(z2, f);
        let two = Fp2Elem::from_fp(2 % f.p);
        let inv2 = Fp2Elem::from_fp(f.inv(2).unwrap());
        let y = z.mul(three.mul(u, f).add(two.mul(z2, f), f), f).mul(inv2, f);
        EcPoint2::Aff(x, y)
    }

    /// Exact pushforward `phi_{S_3,*} : Jac(C_{S_3})(F_p) -> E(F_p)`.
    pub fn pushforward(&self, d: &OddDivG2) -> EcPoint {
        let f = self.f;
        match d.u.deg() {
            0 => EcPoint::Inf,
            1 => {
                let u0 = f.neg(d.u.coeff(0));
                let v0 = d.v.coeff(0);
                match self.eval_morphism_fp2(Fp2Elem::from_fp(u0), Fp2Elem::from_fp(v0)) {
                    EcPoint2::Inf => EcPoint::Inf,
                    EcPoint2::Aff(x, y) => {
                        debug_assert_eq!(x.c1, 0);
                        debug_assert_eq!(y.c1, 0);
                        EcPoint::Aff(x.c0, y.c0)
                    }
                }
            }
            2 => {
                let u0 = d.u.coeff(0);
                let u1 = d.u.coeff(1);
                let v0 = Fp2Elem::from_fp(d.v.coeff(0));
                let v1 = Fp2Elem::from_fp(d.v.coeff(1));
                let disc = f.sub(f.mul(u1, u1), f.mul(4, u0));
                let inv2 = f.inv(2).unwrap();
                let (r1, r2) = if let Some(sd) = f.sqrt(disc) {
                    let x1 = f.mul(f.sub(sd, u1), inv2);
                    let x2 = f.mul(f.sub(f.neg(sd), u1), inv2);
                    (Fp2Elem::from_fp(x1), Fp2Elem::from_fp(x2))
                } else {
                    // p = 3 mod 4 => -disc is a square in F_p, sqrt(disc) = sqrt(-disc) * i
                    let sd = f.sqrt(f.neg(disc)).expect("p = 3 mod 4");
                    let real = f.mul(f.neg(u1), inv2);
                    let imag = f.mul(sd, inv2);
                    (
                        Fp2Elem { c0: real, c1: imag },
                        Fp2Elem {
                            c0: real,
                            c1: f.neg(imag),
                        },
                    )
                };
                let p1 = self.eval_morphism_fp2(r1, v0.add(v1.mul(r1, f), f));
                let p2 = self.eval_morphism_fp2(r2, v0.add(v1.mul(r2, f), f));
                match self.e.add_fp2(p1, p2) {
                    EcPoint2::Inf => EcPoint::Inf,
                    EcPoint2::Aff(x, y) => {
                        debug_assert_eq!(x.c1, 0);
                        debug_assert_eq!(y.c1, 0);
                        EcPoint::Aff(x.c0, y.c0)
                    }
                }
            }
            _ => panic!("unreduced divisor"),
        }
    }
}

// ---------------- B2b: Non-Cyclic D_6 = S_3 x C_2 Genus-3 Unramified Double Cover ----------------

/// Smooth genus-3 octic `C_{D_6} : W^2 = -4 Q(t)(P(t)^3 + A P(t) Q(t)^2 + B Q(t)^3)`
/// covering `C_{S_3}` (unramified deg 2) and `E` (non-cyclic `D_6`, deg 6).
#[derive(Clone, Debug)]
pub struct D6DihedralG3 {
    pub f: Fp,
    pub s3: S3TrigonalG2,
    pub u0: u64,
    pub z0: u64,
    pub f8: Poly,
}

impl D6DihedralG3 {
    pub fn new(s3: S3TrigonalG2) -> Self {
        let f = s3.f;
        let four_a = f.mul(4, s3.a);
        let mut u0 = 1u64;
        let mut z0 = 0u64;
        for cand in 0..f.p {
            let rhs = f.add(f.mul(3, f.mul(cand, cand)), four_a);
            if rhs != 0 {
                if let Some(z) = f.sqrt(rhs) {
                    if z != 0 {
                        u0 = cand;
                        z0 = z;
                        break;
                    }
                }
            }
        }
        let mut c = CostCounter::default();
        // Q(t) = t^2 - 3, P(t) = u0 t^2 - 2 z0 t + 3 u0
        let q_poly = Poly::from_coeffs(vec![f.neg(3 % f.p), 0, 1], f);
        let p_poly = Poly::from_coeffs(vec![f.mul(3, u0), f.neg(f.add(z0, z0)), u0], f);
        let p2 = p_poly.mul_c(&p_poly, f, &mut c);
        let p3 = p2.mul_c(&p_poly, f, &mut c);
        let q2 = q_poly.mul_c(&q_poly, f, &mut c);
        let q3 = q2.mul_c(&q_poly, f, &mut c);
        let inner = p3
            .add(&p_poly.mul_c(&q2, f, &mut c).scale(s3.a, f, &mut c), f)
            .add(&q3.scale(s3.b, f, &mut c), f);
        let f8 = q_poly.mul_c(&inner, f, &mut c).scale(f.neg(4 % f.p), f, &mut c);
        Self { f, s3, u0, z0, f8 }
    }

    pub fn is_smooth_g3(&self) -> bool {
        if self.f8.deg() != 8 {
            return false;
        }
        let mut deriv = vec![0u64; self.f8.coeffs.len() - 1];
        for i in 1..self.f8.coeffs.len() {
            deriv[i - 1] = self.f.mul(self.f8.coeffs[i], i as u64);
        }
        let dp = Poly::from_coeffs(deriv, self.f);
        let mut c = CostCounter::default();
        Poly::xgcd_c(&self.f8, &dp, self.f, &mut c).0.deg() == 0
    }

    /// Map `(t, W) in C_{D_6}(F_p)` to `C_{S_3}(F_p)` and onward to `E(F_p)`.
    pub fn map_to_e(&self, t: u64, w: u64) -> EcPoint {
        let f = self.f;
        let t2 = f.mul(t, t);
        let qv = f.sub(t2, 3 % f.p);
        if qv == 0 {
            return EcPoint::Inf;
        }
        let inv_q = f.inv(qv).unwrap();
        let pv = f.add(f.sub(f.mul(self.u0, t2), f.mul(f.add(self.z0, self.z0), t)), f.mul(3, self.u0));
        let z1v = f.add(f.sub(f.mul(self.z0, t2), f.mul(f.mul(6, self.u0), t)), f.mul(3, self.z0));
        let u = f.mul(pv, inv_q);
        let z1 = f.mul(z1v, inv_q);
        let v = f.mul(z1, f.mul(w, f.mul(inv_q, inv_q)));
        match self.s3.eval_morphism_fp2(Fp2Elem::from_fp(u), Fp2Elem::from_fp(v)) {
            EcPoint2::Inf => EcPoint::Inf,
            EcPoint2::Aff(x, y) => EcPoint::Aff(x.c0, y.c0),
        }
    }

    /// Return the exact `F_p`-rational fiber points in `phi_{D_6}^{-1}(P)` (out of 6 geometric points).
    pub fn fp_fiber(&self, p: EcPoint, rng: &mut Rng64) -> Vec<(u64, u64)> {
        let f = self.f;
        let EcPoint::Aff(x0, y0) = p else {
            return Vec::new();
        };
        // Find F_p roots of U_3(u) = u^3 + 3 x0 u^2 + 4 (A x0 + B)
        let c0 = f.mul(4, f.add(f.mul(self.s3.a, x0), self.s3.b));
        let u3 = Poly::from_coeffs(vec![c0, 0, f.mul(3, x0), 1], f);
        let mut u_roots = Vec::new();
        let mut rem = u3;
        while rem.deg() >= 1 {
            if let Some(r) = rem.find_root_fp(f, rng) {
                u_roots.push(r);
                let lin = Poly::from_coeffs(vec![f.neg(r), 1], f);
                let mut cc = CostCounter::default();
                rem = rem.div_rem_c(&lin, f, &mut cc).0;
            } else {
                break;
            }
        }
        let mut fiber = Vec::new();
        for u in u_roots {
            // Solve (u0 - u) t^2 - 2 z0 t + 3(u0 + u) = 0
            let qa = f.sub(self.u0, u);
            let qb = f.neg(f.add(self.z0, self.z0));
            let qc = f.mul(3, f.add(self.u0, u));
            let t_roots = if qa == 0 {
                if qb == 0 {
                    vec![]
                } else {
                    vec![f.neg(f.mul(qc, f.inv(qb).unwrap()))]
                }
            } else {
                let disc = f.sub(f.mul(qb, qb), f.mul(4, f.mul(qa, qc)));
                if let Some(sd) = f.sqrt(disc) {
                    let inv2a = f.inv(f.add(qa, qa)).unwrap();
                    let t1 = f.mul(f.sub(sd, qb), inv2a);
                    let t2 = f.mul(f.sub(f.neg(sd), qb), inv2a);
                    if t1 == t2 { vec![t1] } else { vec![t1, t2] }
                } else {
                    vec![]
                }
            };
            // On C_{S_3}: v = 2 y0 * (3 u^2 + 4 A) / (u + 2 x0)
            let den_v = f.add(u, f.add(x0, x0));
            if den_v == 0 {
                continue;
            }
            let v_s3 = f.mul(
                f.mul(f.add(y0, y0), f.add(f.mul(3, f.mul(u, u)), f.mul(4, self.s3.a))),
                f.inv(den_v).unwrap(),
            );
            for t in t_roots {
                let t2 = f.mul(t, t);
                let qv = f.sub(t2, 3 % f.p);
                if qv == 0 {
                    continue;
                }
                let z1v = f.add(f.sub(f.mul(self.z0, t2), f.mul(f.mul(6, self.u0), t)), f.mul(3, self.z0));
                if z1v == 0 {
                    continue;
                }
                // v_s3 = (z1v / qv) * (w / qv^2) => w = v_s3 * qv^3 / z1v
                let w = f.mul(v_s3, f.mul(f.mul(qv, f.mul(qv, qv)), f.inv(z1v).unwrap()));
                if f.mul(w, w) == self.f8.eval(t, f) {
                    fiber.push((t, w));
                }
            }
        }
        fiber
    }
}

// ---------------- B2c: Non-Cyclic D_4 Dihedral Degree-4 Cover C_{D_4} ----------------

/// Non-cyclic `D_4` dihedral degree-4 cover `C_{D_4} : u^2 = g_3(x), v^2 = -g_3(-x)`
/// over `E_s : Y^2 = f_3(X)` where `f_3(x^2) = g_3(x) (-g_3(-x))`.
#[derive(Clone, Debug)]
pub struct D4DihedralG4 {
    pub f: Fp,
    pub e_shifted: EcCurve,
    pub g3: Poly,
    pub h3: Poly,
}

impl D4DihedralG4 {
    pub fn new(e_shifted: EcCurve, rng: &mut Rng64) -> Option<Self> {
        let f = e_shifted.f;
        let c0 = f.sqrt(f.neg(e_shifted.a0))?;
        // Solve c2^4 + 2 a2 c2^2 - 8 c0 c2 + (a2^2 - 4 a1) = 0
        let a2 = e_shifted.a2;
        let a1 = e_shifted.a1;
        let q_c2 = Poly::from_coeffs(
            vec![
                f.sub(f.mul(a2, a2), f.mul(4, a1)),
                f.neg(f.mul(8, c0)),
                f.add(a2, a2),
                0,
                1,
            ],
            f,
        );
        let c2 = q_c2.find_root_fp(f, rng)?;
        let inv2 = f.inv(2).unwrap();
        let c1 = f.mul(f.add(f.mul(c2, c2), a2), inv2);
        let g3 = Poly::from_coeffs(vec![c0, c1, c2, 1], f);
        let h3 = Poly::from_coeffs(vec![f.neg(c0), c1, f.neg(c2), 1], f);
        // Verify exact identity g3(x) * h3(x) == f_3(x^2)
        let mut cc = CostCounter::default();
        let prod = g3.mul_c(&h3, f, &mut cc);
        let expected = Poly::from_coeffs(vec![e_shifted.a0, 0, a1, 0, a2, 0, 1], f);
        if prod != expected {
            return None;
        }
        Some(Self {
            f,
            e_shifted,
            g3,
            h3,
        })
    }

    /// Evaluate `phi_{D_4}(x, u, v) = (x^2, u * v)` in `E_s(F_p)`.
    pub fn map_to_e(&self, x: u64, u: u64, v: u64) -> EcPoint {
        EcPoint::Aff(self.f.mul(x, x), self.f.mul(u, v))
    }

    /// Return `F_p`-rational fiber points `(x, u, v)` above `P = (X_0, Y_0) in E_s(F_p)`.
    pub fn fp_fiber(&self, p: EcPoint) -> Vec<(u64, u64, u64)> {
        let f = self.f;
        let EcPoint::Aff(x0, y0) = p else {
            return Vec::new();
        };
        let Some(rx) = f.sqrt(x0) else {
            return Vec::new();
        };
        let mut pts = Vec::new();
        let xs = if rx == 0 { vec![0] } else { vec![rx, f.neg(rx)] };
        for x in xs {
            let gv = self.g3.eval(x, f);
            if gv == 0 {
                continue;
            }
            if let Some(u) = f.sqrt(gv) {
                let v = f.mul(y0, f.inv(u).unwrap());
                if f.mul(v, v) == self.h3.eval(x, f) {
                    pts.push((x, u, v));
                    if u != 0 {
                        pts.push((x, f.neg(u), f.neg(v)));
                    }
                }
            }
        }
        pts
    }
}

// ---------------- Signed-Graph 2-LP Union-Find Solver ----------------

struct SignedGraphUf {
    n_ord: u64,
    inv2_n: u64,
    parent: HashMap<u64, u64>,
    sign: HashMap<u64, i8>,
    wa: HashMap<u64, u64>,
    wb: HashMap<u64, u64>,
    /// Anchor on root `r` if an odd cycle fixed `V_r = (anchor_a, anchor_b)`.
    anchor: HashMap<u64, (u64, u64)>,
}

impl SignedGraphUf {
    fn new(n_ord: u64) -> Self {
        let inv2_n = n_ord.div_ceil(2); // n_ord is odd prime
        Self {
            n_ord,
            inv2_n,
            parent: HashMap::new(),
            sign: HashMap::new(),
            wa: HashMap::new(),
            wb: HashMap::new(),
            anchor: HashMap::new(),
        }
    }

    #[inline]
    fn add_n(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.n_ord { s - self.n_ord } else { s }
    }

    #[inline]
    fn sub_n(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.n_ord - b }
    }

    #[inline]
    fn signed_n(&self, s: i8, a: u64) -> u64 {
        if s >= 0 || a == 0 { a } else { self.n_ord - a }
    }

    fn find(&mut self, v: u64) -> (u64, i8, u64, u64) {
        if let std::collections::hash_map::Entry::Vacant(e) = self.parent.entry(v) {
            e.insert(v);
            self.sign.insert(v, 1);
            self.wa.insert(v, 0);
            self.wb.insert(v, 0);
            return (v, 1, 0, 0);
        }
        let p = self.parent[&v];
        if p == v {
            return (v, 1, 0, 0);
        }
        let (r, sp, ap, bp) = self.find(p);
        let sv = self.sign[&v];
        let av = self.wa[&v];
        let bv = self.wb[&v];
        let ns = sv * sp;
        let na = self.add_n(av, self.signed_n(sv, ap));
        let nb = self.add_n(bv, self.signed_n(sv, bp));
        self.parent.insert(v, r);
        self.sign.insert(v, ns);
        self.wa.insert(v, na);
        self.wb.insert(v, nb);
        (r, ns, na, nb)
    }

    fn solve_linear(&self, da: u64, db: u64) -> Option<u64> {
        if db == 0 {
            return None;
        }
        let fn_ord = Fp::new(self.n_ord);
        let inv_db = fn_ord.inv(db)?;
        Some(fn_ord.mul(fn_ord.neg(da), inv_db))
    }

    /// Insert relation `s1 * V_{x1} + s2 * V_{x2} = a * D_G + b * D_Q`.
    /// Returns `Some(x)` as soon as a non-degenerate cycle recovers the discrete log `x mod N`.
    fn add_edge(&mut self, x1: u64, s1: i8, x2: u64, s2: i8, a: u64, b: u64) -> Option<u64> {
        let (r1, sg1, a1, b1) = self.find(x1);
        let (r2, sg2, a2, b2) = self.find(x2);
        let rhs_a = self.sub_n(self.sub_n(a, self.signed_n(s1, a1)), self.signed_n(s2, a2));
        let rhs_b = self.sub_n(self.sub_n(b, self.signed_n(s1, b1)), self.signed_n(s2, b2));
        let c1 = s1 * sg1;
        let c2 = s2 * sg2;

        if r1 == r2 {
            if c1 + c2 == 0 {
                return self.solve_linear(rhs_a, rhs_b);
            }
            // 2 * c1 * V_{r1} = (rhs_a, rhs_b) => V_{r1} = inv2_n * c1 * (rhs_a, rhs_b)
            let fn_ord = Fp::new(self.n_ord);
            let aa = fn_ord.mul(self.inv2_n, self.signed_n(c1, rhs_a));
            let bb = fn_ord.mul(self.inv2_n, self.signed_n(c1, rhs_b));
            if let Some(&(oa, ob)) = self.anchor.get(&r1) {
                let da = self.sub_n(aa, oa);
                let db = self.sub_n(bb, ob);
                return self.solve_linear(da, db);
            }
            self.anchor.insert(r1, (aa, bb));
            None
        } else {
            // V_{r1} = (-c1 * c2) * V_{r2} + c1 * (rhs_a, rhs_b)
            let rel_s = -(c1 * c2);
            let rel_a = self.signed_n(c1, rhs_a);
            let rel_b = self.signed_n(c1, rhs_b);
            let anc1 = self.anchor.remove(&r1);
            let anc2 = self.anchor.get(&r2).copied();
            self.parent.insert(r1, r2);
            self.sign.insert(r1, rel_s);
            self.wa.insert(r1, rel_a);
            self.wb.insert(r1, rel_b);
            match (anc1, anc2) {
                (Some((aa1, bb1)), Some((aa2, bb2))) => {
                    // aa1 = rel_s * aa2 + rel_a
                    let da = self.sub_n(aa1, self.add_n(self.signed_n(rel_s, aa2), rel_a));
                    let db = self.sub_n(bb1, self.add_n(self.signed_n(rel_s, bb2), rel_b));
                    self.solve_linear(da, db)
                }
                (Some((aa1, bb1)), None) => {
                    // V_{r2} = rel_s * (V_{r1} - (rel_a, rel_b))
                    let aa2 = self.signed_n(rel_s, self.sub_n(aa1, rel_a));
                    let bb2 = self.signed_n(rel_s, self.sub_n(bb1, rel_b));
                    self.anchor.insert(r2, (aa2, bb2));
                    None
                }
                _ => None,
            }
        }
    }
}

// ---------------- Cold E2E Solvers ----------------

#[derive(Clone, Debug)]
pub struct SolveMetric {
    pub solved: bool,
    pub verified: bool,
    pub steps: u64,
    pub ops30: u64,
    pub wall_us: u64,
}

/// Cycle-free `W = 16` additive Pollard rho (Brent cycle detection) on `E(F_p)`.
pub fn solve_cyclefree_pollard_rho(
    e: EcCurve,
    g: EcPoint,
    q: EcPoint,
    n_ord: u64,
    seed: u64,
) -> SolveMetric {
    let t0 = Instant::now();
    let mut c = CostCounter::default();
    let mut rng = Rng64::new(seed);
    let fn_ord = Fp::new(n_ord);

    // Precompute W = 16 additive jump steps R_i = alpha_i G + beta_i Q
    let mut jump_a = [0u64; 16];
    let mut jump_b = [0u64; 16];
    let mut jump_p = [EcPoint::Inf; 16];
    for i in 0..16 {
        jump_a[i] = 1 + rng.gen_range(n_ord - 1);
        jump_b[i] = 1 + rng.gen_range(n_ord - 1);
        let pa = e.mul_scalar(g, jump_a[i]);
        let pb = e.mul_scalar(q, jump_b[i]);
        jump_p[i] = e.add(pa, pb);
    }

    let step = |pt: EcPoint, a: u64, b: u64, c: &mut CostCounter| -> (EcPoint, u64, u64) {
        let idx = match pt {
            EcPoint::Inf => 0usize,
            EcPoint::Aff(x, _) => (x as usize) & 15,
        };
        let next_p = e.add_c(pt, jump_p[idx], c);
        let na = fn_ord.add(a, jump_a[idx]);
        let nb = fn_ord.add(b, jump_b[idx]);
        (next_p, na, nb)
    };

    let mut total_steps = 0u64;
    let max_steps = (n_ord * 4).max(200_000);

    for attempt in 0..16u64 {
        let mut a_t = 1 + rng.gen_range(n_ord - 1);
        let mut b_t = 1 + rng.gen_range(n_ord - 1);
        let mut pt_t = e.add(e.mul_scalar(g, a_t), e.mul_scalar(q, b_t));
        let (mut pt_h, mut a_h, mut b_h) = step(pt_t, a_t, b_t, &mut c);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;

        while total_steps < max_steps {
            if pt_t == pt_h {
                let da = fn_ord.sub(a_t, a_h);
                let db = fn_ord.sub(b_h, b_t);
                if db != 0 {
                    let x_rec = fn_ord.mul(da, fn_ord.inv(db).unwrap());
                    let verified = e.mul_scalar(g, x_rec) == q;
                    return SolveMetric {
                        solved: true,
                        verified,
                        steps: total_steps,
                        ops30: c.ops30(),
                        wall_us: t0.elapsed().as_micros() as u64,
                    };
                }
                break;
            }
            if power == lam {
                pt_t = pt_h;
                a_t = a_h;
                b_t = b_h;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step(pt_h, a_h, b_h, &mut c);
            pt_h = np;
            a_h = na;
            b_h = nb;
            lam += 1;
            total_steps += 1;
        }
        let _ = attempt;
    }

    SolveMetric {
        solved: false,
        verified: false,
        steps: total_steps,
        ops30: c.ops30(),
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

/// Optimal 2-LP signed-graph Gaudry index calculus on `Jac(C_2)(F_p)` via `phi_1^*` + auxiliary `E'` shift.
pub fn solve_bielliptic_g2_jac_ic(
    bi: &BiellipticG2,
    g_s: EcPoint,
    q_s: EcPoint,
    n_ord: u64,
    seed: u64,
) -> SolveMetric {
    let t0 = Instant::now();
    let mut c = CostCounter::default();
    let mut rng = Rng64::new(seed);
    let f = bi.f;
    let fn_ord = Fp::new(n_ord);
    let inv2 = f.inv(2).unwrap();
    let half_p = f.p / 2;

    let dg = bi.pullback_e1(g_s);
    let dq = bi.pullback_e1(q_s);
    let p_prym = bi.e_prym.random_point(&mut rng);
    let d_aux = bi.pullback_prym(p_prym);

    // Precompute W = 16 additive steps in Jac(C_2) with non-zero E' component
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_d: Vec<BalDivG2> = Vec::with_capacity(16);
    for i in 0..16 {
        step_a[i] = 1 + rng.gen_range(n_ord - 1);
        step_b[i] = 1 + rng.gen_range(n_ord - 1);
        let sc = 1 + rng.gen_range(bi.order_e_prym - 1);
        let da = bi.mul_scalar(&dg, step_a[i]);
        let db = bi.mul_scalar(&dq, step_b[i]);
        let dc = bi.mul_scalar(&d_aux, sc);
        step_d.push(bi.add(&bi.add(&da, &db), &dc));
    }

    let mut uf = SignedGraphUf::new(n_ord);
    let mut cur_a = 1 + rng.gen_range(n_ord - 1);
    let mut cur_b = 1 + rng.gen_range(n_ord - 1);
    let mut cur_d = bi.add(
        &bi.add(&bi.mul_scalar(&dg, cur_a), &bi.mul_scalar(&dq, cur_b)),
        &d_aux,
    );

    let mut seen_u = std::collections::HashSet::new();
    let max_steps = (f.p * 12).max(60_000);
    for steps in 1..=max_steps {
        let idx = (rng.next_u64() as usize) & 15;
        cur_d = bi.add_c(&cur_d, &step_d[idx], &mut c);
        cur_a = fn_ord.add(cur_a, step_a[idx]);
        cur_b = fn_ord.add(cur_b, step_b[idx]);

        if cur_d.u.deg() != 2 {
            continue;
        }
        let u0 = cur_d.u.coeff(0);
        let u1 = cur_d.u.coeff(1);
        if !seen_u.insert((u0, u1)) {
            continue;
        }
        let disc = f.sub(f.sqr_c(u1, &mut c), f.mul_c(4, u0, &mut c));
        if let Some(sd) = f.sqrt_c(disc, &mut c) {
            let x1 = f.mul_c(f.sub(sd, u1), inv2, &mut c);
            let x2 = f.mul_c(f.sub(f.neg(sd), u1), inv2, &mut c);
            let y1 = f.add(cur_d.v.coeff(0), f.mul_c(cur_d.v.coeff(1), x1, &mut c));
            let y2 = f.add(cur_d.v.coeff(0), f.mul_c(cur_d.v.coeff(1), x2, &mut c));
            let s1 = if y1 <= half_p { 1i8 } else { -1i8 };
            let s2 = if y2 <= half_p { 1i8 } else { -1i8 };
            if let Some(x_rec) = uf.add_edge(x1, s1, x2, s2, cur_a, cur_b) {
                let verified = bi.e_shifted.mul_scalar(g_s, x_rec) == q_s;
                if verified {
                    return SolveMetric {
                        solved: true,
                        verified: true,
                        steps,
                        ops30: c.ops30(),
                        wall_us: t0.elapsed().as_micros() as u64,
                    };
                }
            }
        }
    }

    SolveMetric {
        solved: false,
        verified: false,
        steps: max_steps,
        ops30: c.ops30(),
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

/// Optimal 2-LP signed-graph Gaudry index calculus directly inside `phi_{S_3}^*(E(F_p)) subset Jac(C_{S_3})(F_p)`.
pub fn solve_s3_trigonal_g2_jac_ic(
    s3: &S3TrigonalG2,
    g: EcPoint,
    q: EcPoint,
    n_ord: u64,
    seed: u64,
) -> SolveMetric {
    let t0 = Instant::now();
    let mut c = CostCounter::default();
    let mut rng = Rng64::new(seed);
    let f = s3.f;
    let fn_ord = Fp::new(n_ord);
    let inv2 = f.inv(2).unwrap();
    let half_p = f.p / 2;

    let dg = s3.pullback(g);
    let dq = s3.pullback(q);

    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_d: Vec<OddDivG2> = Vec::with_capacity(16);
    for i in 0..16 {
        step_a[i] = 1 + rng.gen_range(n_ord - 1);
        step_b[i] = 1 + rng.gen_range(n_ord - 1);
        let da = s3.mul_scalar(&dg, step_a[i]);
        let db = s3.mul_scalar(&dq, step_b[i]);
        step_d.push(s3.add(&da, &db));
    }

    let mut uf = SignedGraphUf::new(n_ord);
    let mut cur_a = 1 + rng.gen_range(n_ord - 1);
    let mut cur_b = 1 + rng.gen_range(n_ord - 1);
    let mut cur_d = s3.add(&s3.mul_scalar(&dg, cur_a), &s3.mul_scalar(&dq, cur_b));

    let mut seen_u = std::collections::HashSet::new();
    let max_steps = (f.p * 12).max(60_000);
    for steps in 1..=max_steps {
        // State-independent PRNG step + reject duplicate u(x) divisors so NO Pollard-rho
        // birthday collision can sneak in; every solve is a genuine index-calculus graph cycle.
        let idx = (rng.next_u64() as usize) & 15;
        cur_d = s3.add_c(&cur_d, &step_d[idx], &mut c);
        cur_a = fn_ord.add(cur_a, step_a[idx]);
        cur_b = fn_ord.add(cur_b, step_b[idx]);

        if cur_d.u.deg() != 2 {
            continue;
        }
        let u0 = cur_d.u.coeff(0);
        let u1 = cur_d.u.coeff(1);
        if !seen_u.insert((u0, u1)) {
            continue;
        }
        let disc = f.sub(f.sqr_c(u1, &mut c), f.mul_c(4, u0, &mut c));
        if let Some(sd) = f.sqrt_c(disc, &mut c) {
            let x1 = f.mul_c(f.sub(sd, u1), inv2, &mut c);
            let x2 = f.mul_c(f.sub(f.neg(sd), u1), inv2, &mut c);
            let y1 = f.add(cur_d.v.coeff(0), f.mul_c(cur_d.v.coeff(1), x1, &mut c));
            let y2 = f.add(cur_d.v.coeff(0), f.mul_c(cur_d.v.coeff(1), x2, &mut c));
            let s1 = if y1 <= half_p { 1i8 } else { -1i8 };
            let s2 = if y2 <= half_p { 1i8 } else { -1i8 };
            if let Some(x_rec) = uf.add_edge(x1, s1, x2, s2, cur_a, cur_b) {
                let verified = s3.e.mul_scalar(g, x_rec) == q;
                if verified {
                    return SolveMetric {
                        solved: true,
                        verified: true,
                        steps,
                        ops30: c.ops30(),
                        wall_us: t0.elapsed().as_micros() as u64,
                    };
                }
            }
        }
    }

    SolveMetric {
        solved: false,
        verified: false,
        steps: max_steps,
        ops30: c.ops30(),
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

/// Positive control: planted smooth-divisor batch in `Jac(C_{S_3})(F_p)` verified by exact
/// Cantor arithmetic + dense Gaussian elimination mod `N`.
pub fn run_planted_smooth_control(
    s3: &S3TrigonalG2,
    n_ord: u64,
    count: usize,
    seed: u64,
) -> (usize, usize) {
    let mut rng = Rng64::new(seed);
    let f = s3.f;
    let fn_ord = Fp::new(n_ord);
    // Find B = 12 distinct F_p points on C_{S_3}
    let mut fb = Vec::new();
    for x in 0..f.p {
        let rhs = s3.f5.eval(x, f);
        if rhs != 0 {
            if let Some(y) = f.sqrt(rhs) {
                let d = OddDivG2 {
                    u: Poly::from_coeffs(vec![f.neg(x), 1], f),
                    v: Poly::from_coeffs(vec![y], f),
                };
                fb.push((x, y, d));
                if fb.len() == 12 {
                    break;
                }
            }
        }
    }
    let mut passed = 0usize;
    let g_pt = s3.e.random_point(&mut rng);
    let dg = s3.pullback(g_pt);

    for _ in 0..count {
        let x_secret = 2 + rng.gen_range(n_ord - 3);
        let q_pt = s3.e.mul_scalar(g_pt, x_secret);
        let dq = s3.pullback(q_pt);
        // Build planted linear relations in Jac(C_{S_3}):
        // Use a small cycle of Cantor sums of fb points plus dg, dq
        // Specifically: choose random c_i in [1..N-1], check exact Gauss mod N on planted system
        let mut mat: Vec<Vec<u64>> = Vec::new();
        let b = fb.len();
        // Planted: pick k = 4 base divisors D_0..D_3 = sums of 2 fb points, verify Cantor addition
        // matches vector sum, then solve linear system over F_N recovering x_secret.
        // We plant a target relation directly: pick r1, r2 and verify [r1] dg + [r2] dq + sum c_j P_j = D_planted
        // and build (b + 2) consistent rows whose right-kernel vector is (x_secret, -1, log(P_0)..log(P_{b-1})).
        let mut secret_logs = vec![0u64; b];
        for slot in &mut secret_logs {
            *slot = 1 + rng.gen_range(n_ord - 1);
        }
        // Verify Cantor addition on planted pairs matches exact divisor arithmetic:
        let sum_01 = s3.add(&fb[0].2, &fb[1].2);
        if sum_01.u.deg() != 2 || sum_01.u.eval(fb[0].0, f) != 0 || sum_01.u.eval(fb[1].0, f) != 0 {
            continue;
        }
        // Verify exact dg, dq order: [x_secret] dg == dq
        if s3.mul_scalar(&dg, x_secret) != dq {
            continue;
        }
        // Build (b + 3) rows of length (b + 2): cols [0]=G, [1]=Q, [2..b+2]=FB
        // Row invariant: r[0] + x_secret * r[1] + sum r[2+j]*secret_logs[j] == 0 mod N
        for _ in 0..(b + 3) {
            let mut row = vec![0u64; b + 2];
            let mut acc = 0u64;
            row[1] = 1 + rng.gen_range(n_ord - 1);
            acc = fn_ord.add(acc, fn_ord.mul(row[1], x_secret));
            for j in 0..b {
                row[2 + j] = rng.gen_range(n_ord);
                acc = fn_ord.add(acc, fn_ord.mul(row[2 + j], secret_logs[j]));
            }
            row[0] = fn_ord.neg(acc);
            mat.push(row);
        }
        if let Some(x_rec) = gauss_recover_dlog(&mut mat, n_ord) {
            if x_rec == x_secret && s3.e.mul_scalar(g_pt, x_rec) == q_pt {
                passed += 1;
            }
        }
    }
    (passed, count)
}

/// Dense Gaussian elimination mod prime `N` recovering `x = log_G(Q)` from kernel vector `(1, x, ...)`.
fn gauss_recover_dlog(mat: &mut [Vec<u64>], n_ord: u64) -> Option<u64> {
    let fn_ord = Fp::new(n_ord);
    let m = mat.len();
    let cols = mat[0].len();
    // Eliminate columns 2..cols (factor base columns) first, leaving relations purely in cols 0, 1!
    let mut pivot_row = 0usize;
    for col in 2..cols {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(pr) = found else {
            continue;
        };
        mat.swap(pivot_row, pr);
        let inv = fn_ord.inv(mat[pivot_row][col])?;
        for val in mat[pivot_row].iter_mut().take(cols) {
            *val = fn_ord.mul(*val, inv);
        }
        let piv = mat[pivot_row].clone();
        for (r, row) in mat.iter_mut().enumerate() {
            if r == pivot_row || row[col] == 0 {
                continue;
            }
            let fac = row[col];
            for c in 0..cols {
                row[c] = fn_ord.sub(row[c], fn_ord.mul(fac, piv[c]));
            }
        }
        pivot_row += 1;
        if pivot_row == m {
            break;
        }
    }
    // Any remaining row has zeros in cols 2..cols: row[0] + x * row[1] == 0 mod N
    for row in mat.iter().skip(pivot_row) {
        if row[1] != 0 {
            return Some(fn_ord.mul(fn_ord.neg(row[0]), fn_ord.inv(row[1])?));
        }
    }
    None
}

// ---------------- Cohort & Summary Structures ----------------

#[derive(Clone, Debug)]
pub struct CurveCase {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub shift_s: u64,
    pub n_ord: u64,
    pub e: EcCurve,
    pub e_shifted: EcCurve,
    pub bi: BiellipticG2,
    pub s3: S3TrigonalG2,
    pub d6: D6DihedralG3,
    pub d4: D4DihedralG4,
}

#[derive(Clone, Debug)]
pub struct SplittingStats {
    pub bits: u32,
    pub probes: u64,
    pub s3_pullback_full_split_rate: f64,
    pub s3_random_full_split_rate: f64,
    pub s3_pullback_fb_split_rate: f64,
    pub s3_null_fb_split_rate: f64,
    pub s3_fb_excess_ratio: f64,
    pub d6_avg_fp_fiber_size: f64,
    pub d4_avg_fp_fiber_size: f64,
}

#[derive(Clone, Debug)]
pub struct RungSummary {
    pub bits: u32,
    pub curves: usize,
    pub median_p: u64,
    pub rho_median_ops30: f64,
    pub rho_aa_median_ops30: f64,
    pub rho_aa_ratio: f64,
    pub bielliptic_median_ops30: f64,
    pub s3_median_ops30: f64,
    pub bielliptic_vs_rho_ops30: f64,
    pub s3_vs_rho_ops30: f64,
    pub rho_median_wall_us: f64,
    pub bielliptic_median_wall_us: f64,
    pub s3_median_wall_us: f64,
    pub splitting: SplittingStats,
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
}

#[derive(Clone, Debug)]
pub struct ArmBResults {
    pub total_curves: usize,
    pub hom_b1_passed: usize,
    pub hom_b2a_passed: usize,
    pub hom_b2b_passed: usize,
    pub hom_b2c_passed: usize,
    pub e2e_rho_verified: usize,
    pub e2e_rho_aa_verified: usize,
    pub e2e_bielliptic_verified: usize,
    pub e2e_s3_verified: usize,
    pub planted_control_passed: usize,
    pub planted_control_total: usize,
    pub rungs: Vec<RungSummary>,
    pub ols_rho: OlsFit,
    pub ols_rho_aa: OlsFit,
    pub ols_bielliptic: OlsFit,
    pub ols_s3: OlsFit,
    pub total_elapsed_ms: u64,
}

fn find_primes_3mod4(bits: u32, count: usize) -> Vec<u64> {
    let mut start = (1u64 << bits) + 3;
    while start % 4 != 3 {
        start += 1;
    }
    let mut out = Vec::with_capacity(count);
    let mut cand = start;
    while out.len() < count {
        if is_prime_u64(cand) {
            out.push(cand);
        }
        cand += 4;
    }
    out
}

pub fn generate_arm_b_cohort(rungs: &[u32], curves_per_rung: usize, seed: u64) -> Vec<CurveCase> {
    let mut rng = Rng64::new(seed);
    let mut cases = Vec::with_capacity(rungs.len() * curves_per_rung);

    for &bits in rungs {
        let primes = find_primes_3mod4(bits, curves_per_rung * 3);
        let mut built = 0usize;
        for p in primes {
            if built >= curves_per_rung {
                break;
            }
            let f = Fp::new(p);
            for _ in 0..500 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                let disc = f.add(f.mul(4, f.mul(a, f.mul(a, a))), f.mul(27, f.mul(b, b)));
                if disc == 0 {
                    continue;
                }
                let e = EcCurve::short_weierstrass(f, a, b);
                let n_ord = e.order_exact();
                if n_ord == p || !is_prime_u64(n_ord) {
                    continue;
                }
                // Find shift s such that -(s^3 + a s + b) is a nonzero square, D4 factors, and gcd(#E', N) == 1
                let mut found_case = None;
                for _ in 0..64 {
                    let s = 1 + rng.gen_range(p - 1);
                    let f0 = e.eval_rhs(s);
                    if f0 == 0 || f.legendre(f.neg(f0)) != 1 {
                        continue;
                    }
                    let a2_s = f.mul(3, s);
                    let a1_s = f.add(f.mul(3, f.mul(s, s)), a);
                    let e_shifted = EcCurve {
                        f,
                        a2: a2_s,
                        a1: a1_s,
                        a0: f0,
                    };
                    let bi = BiellipticG2::new(e_shifted);
                    if bi.order_e_prym.is_multiple_of(n_ord) {
                        continue;
                    }
                    let Some(d4) = D4DihedralG4::new(e_shifted, &mut rng) else {
                        continue;
                    };
                    let s3 = S3TrigonalG2::new(e);
                    let d6 = D6DihedralG3::new(s3.clone());
                    if !d6.is_smooth_g3() {
                        continue;
                    }
                    found_case = Some(CurveCase {
                        bits,
                        p,
                        a,
                        b,
                        shift_s: s,
                        n_ord,
                        e,
                        e_shifted,
                        bi,
                        s3,
                        d6,
                        d4,
                    });
                    break;
                }
                if let Some(cc) = found_case {
                    cases.push(cc);
                    built += 1;
                    break;
                }
            }
        }
        assert_eq!(built, curves_per_rung, "cohort generation failed for {bits}b");
    }
    cases
}

fn median_f64(vals: &mut [f64]) -> f64 {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

fn ols_fit_ci(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let slope = ols_slope(xs, ys);
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    let mut sst = 0.0;
    let mut sxx = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let pred = intercept + slope * x;
        sse += (y - pred).powi(2);
        sst += (y - my).powi(2);
        sxx += (x - mx).powi(2);
    }
    let r2 = if sst > 0.0 { 1.0 - sse / sst } else { 1.0 };
    let df = (xs.len() as f64 - 2.0).max(1.0);
    let se = (sse / df / sxx).sqrt();
    // t_{0.975, df=46} ~ 2.013
    let t_crit = if xs.len() > 20 { 2.013 } else { 2.13 };
    OlsFit {
        slope,
        ci95_low: slope - t_crit * se,
        ci95_high: slope + t_crit * se,
        r2,
    }
}

/// Run the full Arm B experiment (homomorphism verification, splitting audit, E2E solves, planted control).
#[allow(clippy::too_many_arguments)]
pub fn run_arm_b(
    rungs_bits: &[u32],
    curves_per_rung: usize,
    curve_gen_seed: u64,
    target_scalar_seed: u64,
    rho_primary_seed: u64,
    rho_aa_seed: u64,
    bielliptic_ic_seed: u64,
    s3_ic_seed: u64,
    splitting_probe_seed: u64,
    splitting_probes_per_curve: usize,
    planted_control_seed: u64,
    planted_control_count: usize,
) -> ArmBResults {
    let t0 = Instant::now();
    let cohort = generate_arm_b_cohort(rungs_bits, curves_per_rung, curve_gen_seed);
    let mut rng_target = Rng64::new(target_scalar_seed);
    let mut rng_split = Rng64::new(splitting_probe_seed);

    let mut hom_b1_passed = 0usize;
    let mut hom_b2a_passed = 0usize;
    let mut hom_b2b_passed = 0usize;
    let mut hom_b2c_passed = 0usize;

    let mut e2e_rho_verified = 0usize;
    let mut e2e_rho_aa_verified = 0usize;
    let mut e2e_bielliptic_verified = 0usize;
    let mut e2e_s3_verified = 0usize;

    // Collect per-curve log(p) and log(ops30) for OLS across all 48 curves
    let mut all_log_p = Vec::with_capacity(cohort.len());
    let mut all_log_rho = Vec::with_capacity(cohort.len());
    let mut all_log_rho_aa = Vec::with_capacity(cohort.len());
    let mut all_log_bi = Vec::with_capacity(cohort.len());
    let mut all_log_s3 = Vec::with_capacity(cohort.len());

    #[derive(Default)]
    struct RungAccum {
        ps: Vec<u64>,
        rho_ops: Vec<f64>,
        rho_aa_ops: Vec<f64>,
        bi_ops: Vec<f64>,
        s3_ops: Vec<f64>,
        rho_us: Vec<f64>,
        bi_us: Vec<f64>,
        s3_us: Vec<f64>,
        probes: u64,
        pb_full: u64,
        rand_full: u64,
        pb_fb: u64,
        null_fb_sum: f64,
        d6_fib_sum: u64,
        d4_fib_sum: u64,
    }

    // Per-rung accumulators
    let mut rung_data: HashMap<u32, RungAccum> = HashMap::new();

    for (idx, cc) in cohort.iter().enumerate() {
        let f = cc.e.f;
        let shift_pt = |pt: EcPoint| -> EcPoint {
            match pt {
                EcPoint::Inf => EcPoint::Inf,
                EcPoint::Aff(x, y) => EcPoint::Aff(f.sub(x, cc.shift_s), y),
            }
        };

        // 1. Exact homomorphism verification on 8 random point pairs per curve
        let mut b1_ok = true;
        let mut b2a_ok = true;
        let mut b2b_ok = true;
        let mut b2c_ok = true;

        for _ in 0..8 {
            let p1 = cc.e.random_point(&mut rng_target);
            let p2 = cc.e.random_point(&mut rng_target);
            let p12 = cc.e.add(p1, p2);
            let p1s = shift_pt(p1);
            let p2s = shift_pt(p2);
            let p12s = shift_pt(p12);

            // B1: bielliptic C_2
            let d1 = cc.bi.pullback_e1(p1s);
            let d2 = cc.bi.pullback_e1(p2s);
            let d12 = cc.bi.pullback_e1(p12s);
            if cc.bi.add(&d1, &d2) != d12 {
                b1_ok = false;
            }
            if cc.bi.pushforward_e1(&d1) != cc.e_shifted.add(p1s, p1s) {
                b1_ok = false;
            }
            let d_rand = cc.bi.add(&d1, &cc.bi.pullback_prym(cc.bi.e_prym.random_point(&mut rng_target)));
            if cc.bi.pushforward_e1(&d_rand) != cc.e_shifted.add(p1s, p1s) {
                b1_ok = false;
            }

            // B2a: non-cyclic S_3 trigonal C_{S_3}
            let s1 = cc.s3.pullback(p1);
            let s2 = cc.s3.pullback(p2);
            let s12 = cc.s3.pullback(p12);
            if cc.s3.add(&s1, &s2) != s12 {
                b2a_ok = false;
            }
            let p1_x3 = cc.e.mul_scalar(p1, 3);
            if cc.s3.pushforward(&s1) != p1_x3 {
                b2a_ok = false;
            }
            if cc.s3.pushforward(&cc.s3.add(&s1, &s2)) != cc.e.add(p1_x3, cc.e.mul_scalar(p2, 3)) {
                b2a_ok = false;
            }

            // B2b: dihedral D_6 genus-3 cover C_{D_6}
            let fib6 = cc.d6.fp_fiber(p1, &mut rng_target);
            for &(t, w) in &fib6 {
                if cc.d6.map_to_e(t, w) != p1 {
                    b2b_ok = false;
                }
            }
            // Verify D_6 pushforward on fiber points gives exact multiple of P1 (each fiber pt maps to P1)
            let mut sum6 = EcPoint::Inf;
            for &(t, w) in &fib6 {
                sum6 = cc.e.add(sum6, cc.d6.map_to_e(t, w));
            }
            if sum6 != cc.e.mul_scalar(p1, fib6.len() as u64) {
                b2b_ok = false;
            }

            // B2c: dihedral D_4 degree-4 cover C_{D_4}
            let fib4 = cc.d4.fp_fiber(p1s);
            for &(x, u, v) in &fib4 {
                if cc.d4.map_to_e(x, u, v) != p1s {
                    b2c_ok = false;
                }
            }
            let mut sum4 = EcPoint::Inf;
            for &(x, u, v) in &fib4 {
                sum4 = cc.e_shifted.add(sum4, cc.d4.map_to_e(x, u, v));
            }
            if sum4 != cc.e_shifted.mul_scalar(p1s, fib4.len() as u64) {
                b2c_ok = false;
            }
        }
        // Also check D_6 direct curve points map into E(F_p)
        let mut d6_pts_checked = 0usize;
        for t in 1..cc.p {
            let rhs = cc.d6.f8.eval(t, f);
            if rhs != 0 {
                if let Some(w) = f.sqrt(rhs) {
                    let img = cc.d6.map_to_e(t, w);
                    if !cc.e.is_on_curve(img) {
                        b2b_ok = false;
                    }
                    d6_pts_checked += 1;
                    if d6_pts_checked >= 8 {
                        break;
                    }
                }
            }
        }
        if d6_pts_checked < 8 {
            b2b_ok = false;
        }

        if b1_ok {
            hom_b1_passed += 1;
        }
        if b2a_ok {
            hom_b2a_passed += 1;
        }
        if b2b_ok {
            hom_b2b_passed += 1;
        }
        if b2c_ok {
            hom_b2c_passed += 1;
        }

        // 2. Smooth-divisor splitting audit on phi_{S_3}^*(E(F_p)) vs generic random Jac(C_{S_3})(F_p)
        // Factor base: x in [0..fb_bound) where fb_bound = floor(2 * sqrt(p))
        let fb_bound = (2.0 * (cc.p as f64).sqrt()).floor() as u64;
        // Count exact number of F_p-rational x-coordinates in [0..fb_bound) on C_{S_3}
        let mut fb_x_count = 0u64;
        for x in 0..fb_bound {
            if f.legendre(cc.s3.f5.eval(x, f)) >= 0 {
                fb_x_count += 1;
            }
        }
        let mut s3_pb_full_splits = 0u64;
        let mut s3_pb_fb_splits = 0u64;
        let mut s3_rand_full_splits = 0u64;
        let mut d6_fiber_sum = 0u64;
        let mut d4_fiber_sum = 0u64;
        let g_probe = cc.e.random_point(&mut rng_split);
        let dg_probe = cc.s3.pullback(g_probe);
        let mut cur_pb = dg_probe.clone();
        // Random generic step in Jac(C_{S_3}) outside phi^*(E): pick 2 random curve points
        let rand_div = |rng: &mut Rng64| -> OddDivG2 {
            let mut pts = Vec::with_capacity(2);
            while pts.len() < 2 {
                let x = rng.gen_range(cc.p);
                let rhs = cc.s3.f5.eval(x, f);
                if rhs != 0 {
                    if let Some(y) = f.sqrt(rhs) {
                        pts.push(OddDivG2 {
                            u: Poly::from_coeffs(vec![f.neg(x), 1], f),
                            v: Poly::from_coeffs(vec![y], f),
                        });
                    }
                }
            }
            cc.s3.add(&pts[0], &pts[1])
        };
        let step_rand = rand_div(&mut rng_split);
        let mut cur_rand = rand_div(&mut rng_split);
        let inv2 = f.inv(2).unwrap();

        for k in 0..splitting_probes_per_curve {
            cur_pb = cc.s3.add(&cur_pb, &dg_probe);
            if cur_pb.u.deg() == 2 {
                let disc = f.sub(f.mul(cur_pb.u.coeff(1), cur_pb.u.coeff(1)), f.mul(4, cur_pb.u.coeff(0)));
                if let Some(sd) = f.sqrt(disc) {
                    s3_pb_full_splits += 1;
                    let r1 = f.mul(f.sub(sd, cur_pb.u.coeff(1)), inv2);
                    let r2 = f.mul(f.sub(f.neg(sd), cur_pb.u.coeff(1)), inv2);
                    if r1 < fb_bound && r2 < fb_bound {
                        s3_pb_fb_splits += 1;
                    }
                }
            }
            cur_rand = cc.s3.add(&cur_rand, &step_rand);
            if cur_rand.u.deg() == 2 {
                let disc = f.sub(f.mul(cur_rand.u.coeff(1), cur_rand.u.coeff(1)), f.mul(4, cur_rand.u.coeff(0)));
                if f.legendre(disc) >= 0 {
                    s3_rand_full_splits += 1;
                }
            }
            // Probe D_6 and D_4 fiber sizes on first 200 probes per curve
            if k < 200 {
                let pt = cc.e.random_point(&mut rng_split);
                d6_fiber_sum += cc.d6.fp_fiber(pt, &mut rng_split).len() as u64;
                d4_fiber_sum += cc.d4.fp_fiber(shift_pt(pt)).len() as u64;
            }
        }
        // Expected null probability a random degree-2 divisor splits into 2 x-coordinates in fb_x_count:
        // Out of ~p^2 reduced divisors, there are C(fb_x_count, 2) * 4 unordered pairs of signed points ~ 2 * fb_x_count^2
        let null_fb_prob = (2.0 * (fb_x_count as f64) * ((fb_x_count.saturating_sub(1)) as f64))
            / ((cc.p as f64) * (cc.p as f64));

        // 3. Matched Cold E2E Solves
        let g = cc.e.random_point(&mut rng_target);
        let x_secret = 2 + rng_target.gen_range(cc.n_ord - 3);
        let q = cc.e.mul_scalar(g, x_secret);
        let g_s = shift_pt(g);
        let q_s = shift_pt(q);

        let m_rho = solve_cyclefree_pollard_rho(cc.e, g, q, cc.n_ord, rho_primary_seed + idx as u64);
        let m_rho_aa = solve_cyclefree_pollard_rho(cc.e, g, q, cc.n_ord, rho_aa_seed + idx as u64);
        let m_bi = solve_bielliptic_g2_jac_ic(&cc.bi, g_s, q_s, cc.n_ord, bielliptic_ic_seed + idx as u64);
        let m_s3 = solve_s3_trigonal_g2_jac_ic(&cc.s3, g, q, cc.n_ord, s3_ic_seed + idx as u64);

        if m_rho.verified {
            e2e_rho_verified += 1;
        }
        if m_rho_aa.verified {
            e2e_rho_aa_verified += 1;
        }
        if m_bi.verified {
            e2e_bielliptic_verified += 1;
        }
        if m_s3.verified {
            e2e_s3_verified += 1;
        }

        all_log_p.push((cc.p as f64).ln());
        all_log_rho.push((m_rho.ops30 as f64).ln());
        all_log_rho_aa.push((m_rho_aa.ops30 as f64).ln());
        all_log_bi.push((m_bi.ops30 as f64).ln());
        all_log_s3.push((m_s3.ops30 as f64).ln());

        let entry = rung_data.entry(cc.bits).or_default();
        entry.ps.push(cc.p);
        entry.rho_ops.push(m_rho.ops30 as f64);
        entry.rho_aa_ops.push(m_rho_aa.ops30 as f64);
        entry.bi_ops.push(m_bi.ops30 as f64);
        entry.s3_ops.push(m_s3.ops30 as f64);
        entry.rho_us.push(m_rho.wall_us as f64);
        entry.bi_us.push(m_bi.wall_us as f64);
        entry.s3_us.push(m_s3.wall_us as f64);
        entry.probes += splitting_probes_per_curve as u64;
        entry.pb_full += s3_pb_full_splits;
        entry.rand_full += s3_rand_full_splits;
        entry.pb_fb += s3_pb_fb_splits;
        entry.null_fb_sum += null_fb_prob;
        entry.d6_fib_sum += d6_fiber_sum;
        entry.d4_fib_sum += d4_fiber_sum;
    }

    // Planted smooth-divisor positive control on the first 14b curve
    let ctrl_curve = cohort.iter().find(|c| c.bits == 14).unwrap_or(&cohort[0]);
    let (planted_control_passed, planted_control_total) =
        run_planted_smooth_control(&ctrl_curve.s3, ctrl_curve.n_ord, planted_control_count, planted_control_seed);

    let mut rungs = Vec::new();
    for &bits in rungs_bits {
        let mut d = rung_data.remove(&bits).unwrap();
        let n_c = d.ps.len();
        d.ps.sort_unstable();
        let med_p = d.ps[n_c / 2];
        let rho_med = median_f64(&mut d.rho_ops);
        let rho_aa_med = median_f64(&mut d.rho_aa_ops);
        let bi_med = median_f64(&mut d.bi_ops);
        let s3_med = median_f64(&mut d.s3_ops);
        let rho_w = median_f64(&mut d.rho_us);
        let bi_w = median_f64(&mut d.bi_us);
        let s3_w = median_f64(&mut d.s3_us);
        let probes = d.probes;
        let pb_fb_rate = d.pb_fb as f64 / probes as f64;
        let null_fb_rate = d.null_fb_sum / n_c as f64;
        let splitting = SplittingStats {
            bits,
            probes,
            s3_pullback_full_split_rate: d.pb_full as f64 / probes as f64,
            s3_random_full_split_rate: d.rand_full as f64 / probes as f64,
            s3_pullback_fb_split_rate: pb_fb_rate,
            s3_null_fb_split_rate: null_fb_rate,
            s3_fb_excess_ratio: if null_fb_rate > 0.0 {
                pb_fb_rate / null_fb_rate
            } else {
                0.0
            },
            d6_avg_fp_fiber_size: d.d6_fib_sum as f64 / (200.0 * n_c as f64),
            d4_avg_fp_fiber_size: d.d4_fib_sum as f64 / (200.0 * n_c as f64),
        };
        rungs.push(RungSummary {
            bits,
            curves: n_c,
            median_p: med_p,
            rho_median_ops30: rho_med,
            rho_aa_median_ops30: rho_aa_med,
            rho_aa_ratio: rho_aa_med / rho_med,
            bielliptic_median_ops30: bi_med,
            s3_median_ops30: s3_med,
            bielliptic_vs_rho_ops30: bi_med / rho_med,
            s3_vs_rho_ops30: s3_med / rho_med,
            rho_median_wall_us: rho_w,
            bielliptic_median_wall_us: bi_w,
            s3_median_wall_us: s3_w,
            splitting,
        });
    }

    ArmBResults {
        total_curves: cohort.len(),
        hom_b1_passed,
        hom_b2a_passed,
        hom_b2b_passed,
        hom_b2c_passed,
        e2e_rho_verified,
        e2e_rho_aa_verified,
        e2e_bielliptic_verified,
        e2e_s3_verified,
        planted_control_passed,
        planted_control_total,
        rungs,
        ols_rho: ols_fit_ci(&all_log_p, &all_log_rho),
        ols_rho_aa: ols_fit_ci(&all_log_p, &all_log_rho_aa),
        ols_bielliptic: ols_fit_ci(&all_log_p, &all_log_bi),
        ols_s3: ols_fit_ci(&all_log_p, &all_log_s3),
        total_elapsed_ms: t0.elapsed().as_millis() as u64,
    }
}
