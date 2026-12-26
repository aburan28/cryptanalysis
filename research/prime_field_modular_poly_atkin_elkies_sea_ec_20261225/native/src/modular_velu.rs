//! Exact classical modular polynomials Phi_2(X, Y) and Phi_3(X, Y),
//! division polynomials psi_3(x) and psi_5(x), exact Velu 2-, 3-, and 5-isogenies
//! (including dual isogenies and exact Elkies Frobenius eigenvalue recovery),
//! and SEA small-prime trace control.

use crate::ec::{Curve, Point};
use crate::field::{
    fp_add, fp_from_i128, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sub, legendre_u64, OpCounter,
    SplitMix64,
};
use crate::poly::{find_irred_quadratics_fp, find_roots_fp, Poly};

/// Exact classical modular polynomial Phi_2(X, Y) evaluated as univariate poly in X at Y = j.
/// Phi_2(X, Y) = X^3 + Y^3 - X^2 Y^2 + 1488(X^2 Y + X Y^2) - 162000(X^2 + Y^2)
///             + 40773375 X Y + 8748000000(X + Y) - 157464000000000.
pub fn phi2_poly_at_y(y: u64, p: u64) -> Poly {
    let y = y % p;
    let y2 = fp_sqr(y, p);
    let y3 = fp_mul(y2, y, p);

    let c1488 = fp_from_i128(1488, p);
    let cm162000 = fp_from_i128(-162_000, p);
    let c40773375 = fp_from_i128(40_773_375, p);
    let c8748m = fp_from_i128(8_748_000_000, p);
    let cm157t = fp_from_i128(-157_464_000_000_000, p);

    // X^3 coefficient: 1
    let a3 = 1u64;
    // X^2 coefficient: -Y^2 + 1488 Y - 162000
    let a2 = fp_add(
        fp_add(fp_neg(y2, p), fp_mul(c1488, y, p), p),
        cm162000,
        p,
    );
    // X^1 coefficient: 1488 Y^2 + 40773375 Y + 8748000000
    let a1 = fp_add(
        fp_add(fp_mul(c1488, y2, p), fp_mul(c40773375, y, p), p),
        c8748m,
        p,
    );
    // X^0 coefficient: Y^3 - 162000 Y^2 + 8748000000 Y - 157464000000000
    let a0 = fp_add(
        fp_add(y3, fp_mul(cm162000, y2, p), p),
        fp_add(fp_mul(c8748m, y, p), cm157t, p),
        p,
    );

    Poly::from_coeffs(vec![a0, a1, a2, a3], p)
}

pub fn eval_phi2(x: u64, y: u64, p: u64) -> u64 {
    phi2_poly_at_y(y, p).eval(x % p)
}

/// Exact classical modular polynomial Phi_3(X, Y) evaluated as univariate poly in X at Y = j.
/// Phi_3(X, Y) = X^4 + Y^4 - X^3 Y^3 + 2232(X^3 Y^2 + X^2 Y^3) - 1069956(X^3 Y + X Y^3)
///             + 36864000(X^3 + Y^3) + 2587918086 X^2 Y^2 + 8900222976000(X^2 Y + X Y^2)
///             + 452984832000000(X^2 + Y^2) - 770845966336000000 X Y
///             + 1855425871872000000000(X + Y).
pub fn phi3_poly_at_y(y: u64, p: u64) -> Poly {
    let y = y % p;
    let y2 = fp_sqr(y, p);
    let y3 = fp_mul(y2, y, p);
    let y4 = fp_sqr(y2, p);

    let c2232 = fp_from_i128(2232, p);
    let cm1069956 = fp_from_i128(-1_069_956, p);
    let c36864000 = fp_from_i128(36_864_000, p);
    let c2587918086 = fp_from_i128(2_587_918_086, p);
    let c8900 = fp_from_i128(8_900_222_976_000, p);
    let c4529 = fp_from_i128(452_984_832_000_000, p);
    let cm7708 = fp_from_i128(-770_845_966_336_000_000, p);
    let c1855 = fp_from_i128(1_855_425_871_872_000_000_000, p);

    // X^4: 1
    let a4 = 1u64;
    // X^3: -Y^3 + 2232 Y^2 - 1069956 Y + 36864000
    let a3 = fp_add(
        fp_add(fp_neg(y3, p), fp_mul(c2232, y2, p), p),
        fp_add(fp_mul(cm1069956, y, p), c36864000, p),
        p,
    );
    // X^2: 2232 Y^3 + 2587918086 Y^2 + 8900222976000 Y + 452984832000000
    let a2 = fp_add(
        fp_add(fp_mul(c2232, y3, p), fp_mul(c2587918086, y2, p), p),
        fp_add(fp_mul(c8900, y, p), c4529, p),
        p,
    );
    // X^1: -1069956 Y^3 + 8900222976000 Y^2 - 770845966336000000 Y + 1855425871872000000000
    let a1 = fp_add(
        fp_add(fp_mul(cm1069956, y3, p), fp_mul(c8900, y2, p), p),
        fp_add(fp_mul(cm7708, y, p), c1855, p),
        p,
    );
    // X^0: Y^4 + 36864000 Y^3 + 452984832000000 Y^2 + 1855425871872000000000 Y
    let a0 = fp_add(
        fp_add(y4, fp_mul(c36864000, y3, p), p),
        fp_add(fp_mul(c4529, y2, p), fp_mul(c1855, y, p), p),
        p,
    );

    Poly::from_coeffs(vec![a0, a1, a2, a3, a4], p)
}

pub fn eval_phi3(x: u64, y: u64, p: u64) -> u64 {
    phi3_poly_at_y(y, p).eval(x % p)
}

/// 3-division polynomial psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2.
pub fn psi3_poly(curve: &Curve) -> Poly {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let c0 = fp_neg(fp_sqr(a, p), p);
    let c1 = fp_mul(12, b, p);
    let c2 = fp_mul(6, a, p);
    let c3 = 0u64;
    let c4 = 3u64;
    Poly::from_coeffs(vec![c0, c1, c2, c3, c4], p)
}

/// 5-division polynomial psi_5(x) via exact recurrence:
/// psi_5(x) = 16 (x^3 + A x + B)^2 * psi_4_tilde(x) - psi_3(x)^3
/// where psi_4_tilde(x) = 2 x^6 + 10 A x^4 + 40 B x^3 - 10 A^2 x^2 - 8 A B x - 2 A^3 - 16 B^2.
pub fn psi5_poly(curve: &Curve) -> Poly {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let a2 = fp_sqr(a, p);
    let a3 = fp_mul(a2, a, p);
    let b2 = fp_sqr(b, p);
    let ab = fp_mul(a, b, p);

    let f = Poly::from_coeffs(vec![b, a, 0, 1], p);
    let f2 = f.mul(&f);

    let t0 = fp_neg(fp_add(fp_mul(2, a3, p), fp_mul(16, b2, p), p), p);
    let t1 = fp_neg(fp_mul(8, ab, p), p);
    let t2 = fp_neg(fp_mul(10, a2, p), p);
    let t3 = fp_mul(40, b, p);
    let t4 = fp_mul(10, a, p);
    let t5 = 0u64;
    let t6 = 2u64;
    let psi4_tilde = Poly::from_coeffs(vec![t0, t1, t2, t3, t4, t5, t6], p);

    let psi3 = psi3_poly(curve);
    let psi3_3 = psi3.mul(&psi3).mul(&psi3);

    let term1 = f2.mul(&psi4_tilde).scale(16);
    term1.sub(&psi3_3)
}

#[derive(Clone, Copy, Debug)]
pub struct Velu2Isogeny {
    pub domain: Curve,
    pub codomain: Curve,
    pub x0: u64,
    pub v: u64,
}

impl Velu2Isogeny {
    pub fn from_x0(domain: &Curve, x0: u64) -> Self {
        let p = domain.p;
        let v = fp_add(fp_mul(3, fp_sqr(x0, p), p), domain.a, p);
        let w = fp_mul(x0, v, p);
        let a_p = fp_sub(domain.a, fp_mul(5, v, p), p);
        let b_p = fp_sub(domain.b, fp_mul(7, w, p), p);
        let codomain = Curve {
            p,
            a: a_p,
            b: b_p,
            order: domain.order,
            trace: domain.trace,
        };
        Self {
            domain: *domain,
            codomain,
            x0,
            v,
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if x == self.x0 {
                    return Point::Inf;
                }
                let p = self.domain.p;
                let dx = fp_sub(x, self.x0, p);
                let inv_dx = fp_inv(dx, p).expect("x != x0");
                let inv_dx2 = fp_sqr(inv_dx, p);
                let x_p = fp_add(x, fp_mul(self.v, inv_dx, p), p);
                let factor = fp_sub(1, fp_mul(self.v, inv_dx2, p), p);
                let y_p = fp_mul(y, factor, p);
                Point::Aff(x_p, y_p)
            }
        }
    }
}

pub fn find_all_velu2_isogenies(
    curve: &Curve,
    rng: &mut SplitMix64,
    counter: Option<&mut OpCounter>,
) -> Vec<Velu2Isogeny> {
    let cubic = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1], curve.p);
    let roots = find_roots_fp(&cubic, rng, counter);
    roots
        .into_iter()
        .map(|x0| Velu2Isogeny::from_x0(curve, x0))
        .collect()
}

#[derive(Clone, Copy, Debug)]
pub struct Velu3Isogeny {
    pub domain: Curve,
    pub codomain: Curve,
    pub x0: u64,
    pub v: u64,
    pub u: u64,
    /// Exact Frobenius eigenvalue lambda in {1, 2} mod 3.
    pub lambda_mod3: u64,
}

impl Velu3Isogeny {
    pub fn from_x0(domain: &Curve, x0: u64) -> Self {
        let p = domain.p;
        let x0_2 = fp_sqr(x0, p);
        let x0_3 = fp_mul(x0_2, x0, p);
        let v = fp_add(fp_mul(6, x0_2, p), fp_mul(2, domain.a, p), p);
        let y0_sq = fp_add(fp_add(x0_3, fp_mul(domain.a, x0, p), p), domain.b, p);
        let u = fp_mul(4, y0_sq, p);
        let w = fp_add(u, fp_mul(x0, v, p), p);
        let a_p = fp_sub(domain.a, fp_mul(5, v, p), p);
        let b_p = fp_sub(domain.b, fp_mul(7, w, p), p);
        let codomain = Curve {
            p,
            a: a_p,
            b: b_p,
            order: domain.order,
            trace: domain.trace,
        };
        let leg = legendre_u64(y0_sq, p);
        let lambda_mod3 = if leg == 1 { 1 } else { 2 };
        Self {
            domain: *domain,
            codomain,
            x0,
            v,
            u,
            lambda_mod3,
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if x == self.x0 {
                    return Point::Inf;
                }
                let p = self.domain.p;
                let dx = fp_sub(x, self.x0, p);
                let inv = fp_inv(dx, p).expect("x != x0");
                let inv2 = fp_sqr(inv, p);
                let inv3 = fp_mul(inv2, inv, p);

                let x_p = fp_add(
                    x,
                    fp_add(fp_mul(self.v, inv, p), fp_mul(self.u, inv2, p), p),
                    p,
                );
                let dy = fp_add(
                    fp_mul(self.v, inv2, p),
                    fp_mul(fp_mul(2, self.u, p), inv3, p),
                    p,
                );
                let y_p = fp_mul(y, fp_sub(1, dy, p), p);
                Point::Aff(x_p, y_p)
            }
        }
    }

    /// Evaluate kernel polynomial f_3(x) = x - x0 mod p.
    pub fn eval_kernel_poly(&self, x: u64) -> u64 {
        fp_sub(x, self.x0, self.domain.p)
    }

    /// Find the exact dual 3-isogeny phi_hat : codomain -> domain such that
    /// phi_hat(phi(P)) == [3]P, represented by the normalized Velu 3-isogeny
    /// on codomain plus scaling isomorphism (x'', y'') -> (x''/9, y''/27).
    pub fn find_dual(&self, rng: &mut SplitMix64) -> Option<Velu3Dual> {
        let p = self.domain.p;
        let target_a = fp_mul(81 % p, self.domain.a, p);
        let target_b = fp_mul(729 % p, self.domain.b, p);
        let cands = find_all_velu3_isogenies(&self.codomain, rng, None);
        let inv9 = fp_inv(9 % p, p)?;
        let inv27 = fp_inv(27 % p, p)?;
        for cand in cands {
            if cand.codomain.a == target_a && cand.codomain.b == target_b {
                return Some(Velu3Dual {
                    velu: cand,
                    inv_l2: inv9,
                    inv_l3: inv27,
                });
            }
        }
        None
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Velu3Dual {
    pub velu: Velu3Isogeny,
    pub inv_l2: u64,
    pub inv_l3: u64,
}

impl Velu3Dual {
    pub fn eval(&self, pt: Point) -> Point {
        match self.velu.eval(pt) {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                let p = self.velu.domain.p;
                Point::Aff(fp_mul(x, self.inv_l2, p), fp_mul(y, self.inv_l3, p))
            }
        }
    }
}

pub fn find_all_velu3_isogenies(
    curve: &Curve,
    rng: &mut SplitMix64,
    counter: Option<&mut OpCounter>,
) -> Vec<Velu3Isogeny> {
    let psi3 = psi3_poly(curve);
    let roots = find_roots_fp(&psi3, rng, counter);
    roots
        .into_iter()
        .map(|x0| Velu3Isogeny::from_x0(curve, x0))
        .collect()
}

/// Exact Velu 5-isogeny from a monic degree-2 kernel polynomial
/// f_5(x) = x^2 - s1*x + s2 over F_p (works even when f_5 is irreducible over F_p!).
#[derive(Clone, Debug)]
pub struct Velu5Isogeny {
    pub domain: Curve,
    pub codomain: Curve,
    pub f5: Poly,
    pub s1: u64,
    pub s2: u64,
    pub lambda_mod5: u64,
}

impl Velu5Isogeny {
    pub fn from_kernel_poly(domain: &Curve, f5_in: &Poly) -> Self {
        let p = domain.p;
        let f5 = f5_in.make_monic(None);
        assert_eq!(f5.deg(), 2);
        let s2 = f5.coeffs[0];
        let s1 = fp_neg(f5.coeffs[1], p);

        // Power sums of roots x1, x2 of x^2 - s1*x + s2:
        let p1 = s1;
        let p2 = fp_sub(fp_sqr(s1, p), fp_mul(2, s2, p), p);
        let p3 = fp_sub(
            fp_mul(fp_sqr(s1, p), s1, p),
            fp_mul(3, fp_mul(s1, s2, p), p),
            p,
        );

        // v = sum (6 x_i^2 + 2 A) = 6 p2 + 4 A
        let v = fp_add(fp_mul(6, p2, p), fp_mul(4, domain.a, p), p);
        // w = sum (10 x_i^3 + 6 A x_i + 4 B) = 10 p3 + 6 A p1 + 8 B
        let w = fp_add(
            fp_add(fp_mul(10, p3, p), fp_mul(6, fp_mul(domain.a, p1, p), p), p),
            fp_mul(8, domain.b, p),
            p,
        );
        let a_p = fp_sub(domain.a, fp_mul(5, v, p), p);
        let b_p = fp_sub(domain.b, fp_mul(7, w, p), p);
        let codomain = Curve {
            p,
            a: a_p,
            b: b_p,
            order: domain.order,
            trace: domain.trace,
        };
        let lambda_mod5 = recover_lambda_mod5(domain, &f5);
        Self {
            domain: *domain,
            codomain,
            f5,
            s1,
            s2,
            lambda_mod5,
        }
    }

    pub fn eval_kernel_poly(&self, x: u64) -> u64 {
        self.f5.eval(x)
    }

    /// Exact purely-F_p rational Velu evaluation using Kohel/Moody/Shumow identity:
    /// x'(x) = 5x - 2*s1 - 2*psi'(x)*(f'/f) + 4*psi(x)*((f'^2 - f*f'')/f^2)
    /// y'(x, y) = y * (dx'/dx).
    pub fn eval(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                let p = self.domain.p;
                let a = self.domain.a;
                let b = self.domain.b;

                let fv = self.f5.eval(x);
                if fv == 0 {
                    return Point::Inf;
                }
                let inv_f = fp_inv(fv, p).expect("f != 0");
                let inv_f2 = fp_sqr(inv_f, p);
                let inv_f3 = fp_mul(inv_f2, inv_f, p);

                // f'(x) = 2x - s1, f''(x) = 2, f'''(x) = 0
                let fp_v = fp_sub(fp_mul(2, x, p), self.s1, p);
                let fpp_v = 2u64;

                // psi(x) = x^3 + A x + B, psi'(x) = 3 x^2 + A, psi''(x) = 6 x
                let x2 = fp_sqr(x, p);
                let x3 = fp_mul(x2, x, p);
                let psi = fp_add(fp_add(x3, fp_mul(a, x, p), p), b, p);
                let psip = fp_add(fp_mul(3, x2, p), a, p);
                let psipp = fp_mul(6, x, p);

                // R1 = f'/f, R2 = (f'^2 - f*f'')/f^2
                let r1 = fp_mul(fp_v, inv_f, p);
                let num_r2 = fp_sub(fp_sqr(fp_v, p), fp_mul(fv, fpp_v, p), p);
                let r2 = fp_mul(num_r2, inv_f2, p);

                // x' = 5x - 2 s1 - 2 psi' R1 + 4 psi R2
                let x_p = fp_add(
                    fp_sub(
                        fp_sub(fp_mul(5, x, p), fp_mul(2, self.s1, p), p),
                        fp_mul(2, fp_mul(psip, r1, p), p),
                        p,
                    ),
                    fp_mul(4, fp_mul(psi, r2, p), p),
                    p,
                );

                // Derivatives:
                // R1' = (f'' f - f'^2) / f^2 = -R2
                let r1p = fp_neg(r2, p);
                // R2' = d/dx [ (f'^2 - 2f)/f^2 ] = (-2 f'^3 + 6 f f' f'' - 0) / f^3
                // Wait: let's verify directly!
                // R2 = sum 1/(x - x_i)^2  =>  R2' = -2 * sum 1/(x - x_i)^3!
                // And d/dx[(f'^2 - f f'') / f^2] (with f'''=0):
                // = [ (2 f' f'' - f' f'') f^2 - (f'^2 - f f'') * 2 f f' ] / f^4
                // = [ f' f'' f - 2 f'^3 + 2 f f' f'' ] / f^3
                // = (3 f f' f'' - 2 f'^3) / f^3!
                let fp3 = fp_mul(fp_sqr(fp_v, p), fp_v, p);
                let num_r2p = fp_sub(
                    fp_mul(3, fp_mul(fv, fp_mul(fp_v, fpp_v, p), p), p),
                    fp_mul(2, fp3, p),
                    p,
                );
                let r2p = fp_mul(num_r2p, inv_f3, p);

                // dx'/dx = 5 - 2(psi'' R1 + psi' R1') + 4(psi' R2 + psi R2')
                let term_a = fp_mul(
                    2,
                    fp_add(fp_mul(psipp, r1, p), fp_mul(psip, r1p, p), p),
                    p,
                );
                let term_b = fp_mul(
                    4,
                    fp_add(fp_mul(psip, r2, p), fp_mul(psi, r2p, p), p),
                    p,
                );
                let dxp = fp_add(fp_sub(5, term_a, p), term_b, p);
                let y_p = fp_mul(y, dxp, p);
                Point::Aff(x_p, y_p)
            }
        }
    }
}

/// Check if a monic quadratic f(x) | psi_5(x) is invariant under x([2]P)
/// (so its 2 roots are {x(P), x(2P)} forming a true cyclic 5-subgroup).
fn is_valid_5_kernel_quad(curve: &Curve, f: &Poly) -> bool {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    // x([2]P) = N2(x) / D2(x) where:
    // N2(x) = x^4 - 2 A x^2 - 8 B x + A^2
    // D2(x) = 4 (x^3 + A x + B)
    let n2 = Poly::from_coeffs(
        vec![
            fp_sqr(a, p),
            fp_neg(fp_mul(8, b, p), p),
            fp_neg(fp_mul(2, a, p), p),
            0,
            1,
        ],
        p,
    )
    .rem_c(f, None);
    let d2 = Poly::from_coeffs(
        vec![fp_mul(4, b, p), fp_mul(4, a, p), 0, 4 % p],
        p,
    )
    .rem_c(f, None);

    if d2.is_zero() {
        return false;
    }
    // Check N2^2 + c1 * N2 * D2 + c0 * D2^2 == 0 mod f
    let c0 = f.coeffs[0];
    let c1 = f.coeffs[1];
    let t1 = n2.mul(&n2);
    let t2 = n2.mul(&d2).scale(c1);
    let t3 = d2.mul(&d2).scale(c0);
    t1.add(&t2).add(&t3).rem_c(f, None).is_zero()
}

/// Recover exact Frobenius eigenvalue lambda in {1, 2, 3, 4} mod 5 from degree-2 kernel f5(x).
fn recover_lambda_mod5(curve: &Curve, f5: &Poly) -> u64 {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    // Test if f5 splits over F_p via discriminant s1^2 - 4 s2
    let s2 = f5.coeffs[0];
    let s1 = fp_neg(f5.coeffs[1], p);
    let disc = fp_sub(fp_sqr(s1, p), fp_mul(4, s2, p), p);
    if let Some(sd) = crate::field::tonelli_shanks(disc, p) {
        let inv2 = fp_inv(2, p).expect("odd p");
        let x1 = fp_mul(fp_add(s1, sd, p), inv2, p);
        let y1_sq = fp_add(
            fp_add(fp_mul(fp_sqr(x1, p), x1, p), fp_mul(a, x1, p), p),
            b,
            p,
        );
        if legendre_u64(y1_sq, p) == 1 {
            return 1;
        } else {
            return 4;
        }
    }
    // Otherwise f5 is irreducible over F_p, so pi(P) = +/- [2]P (lambda in {2, 3}).
    // Compute in F_p[x]/(f5(x)):
    // pi(y)/y = psi(x)^((p-1)/2) mod f5
    // y([2]P)/y(P) = (3x^2 + A) / (2 * psi(x)) * (x - x([2]P)) - 1 mod f5
    let psi = Poly::from_coeffs(vec![b, a, 0, 1], p).rem_c(f5, None);
    let pi_y_ratio = psi.pow_mod_u128_c(((p - 1) / 2) as u128, f5, None);

    let n2 = Poly::from_coeffs(
        vec![
            fp_sqr(a, p),
            fp_neg(fp_mul(8, b, p), p),
            fp_neg(fp_mul(2, a, p), p),
            0,
            1,
        ],
        p,
    )
    .rem_c(f5, None);
    let d2 = psi.scale(4);
    let inv_d2 = d2.inv_mod(f5).expect("4*psi invertible mod f5");
    let x2 = n2.mul(&inv_d2).rem_c(f5, None);

    let psip = Poly::from_coeffs(vec![a, 0, 3 % p], p).rem_c(f5, None);
    let inv_2psi = psi.scale(2).inv_mod(f5).expect("2*psi invertible mod f5");
    let x_minus_x2 = Poly::x(p).sub(&x2).rem_c(f5, None);
    let dbl_y_ratio = psip
        .mul(&inv_2psi)
        .rem_c(f5, None)
        .mul(&x_minus_x2)
        .rem_c(f5, None)
        .sub(&Poly::constant(1, p))
        .rem_c(f5, None);

    if pi_y_ratio == dbl_y_ratio {
        2
    } else {
        let neg_dbl = Poly::zero(p).sub(&dbl_y_ratio).rem_c(f5, None);
        assert_eq!(pi_y_ratio, neg_dbl, "eigenvalue ratio must match +/- 2");
        3
    }
}

/// Find all F_p-rational 5-isogeny kernel polynomials f_5(x) | psi_5(x) and build Velu5Isogeny.
pub fn find_all_velu5_isogenies(
    curve: &Curve,
    rng: &mut SplitMix64,
    mut counter: Option<&mut OpCounter>,
) -> Vec<Velu5Isogeny> {
    let p = curve.p;
    let psi5 = psi5_poly(curve);
    let mut kernels: Vec<Poly> = Vec::new();

    // 1. Linear roots in F_p paired via x([2]P)
    let lin_roots = find_roots_fp(&psi5, rng, counter.as_deref_mut());
    let mut used = vec![false; lin_roots.len()];
    for i in 0..lin_roots.len() {
        if used[i] {
            continue;
        }
        let x1 = lin_roots[i];
        let x1_2 = fp_sqr(x1, p);
        let x1_3 = fp_mul(x1_2, x1, p);
        let x1_4 = fp_sqr(x1_2, p);
        let num = fp_add(
            fp_sub(
                fp_sub(x1_4, fp_mul(2, fp_mul(curve.a, x1_2, p), p), p),
                fp_mul(8, fp_mul(curve.b, x1, p), p),
                p,
            ),
            fp_sqr(curve.a, p),
            p,
        );
        let den = fp_mul(
            4,
            fp_add(fp_add(x1_3, fp_mul(curve.a, x1, p), p), curve.b, p),
            p,
        );
        if let Some(inv_den) = fp_inv(den, p) {
            let x2 = fp_mul(num, inv_den, p);
            if let Some(j) = lin_roots.iter().position(|&r| r == x2) {
                if j != i && !used[j] {
                    used[i] = true;
                    used[j] = true;
                    // (x - x1)(x - x2) = x^2 - (x1+x2)x + x1*x2
                    let c0 = fp_mul(x1, x2, p);
                    let c1 = fp_neg(fp_add(x1, x2, p), p);
                    kernels.push(Poly::from_coeffs(vec![c0, c1, 1], p));
                }
            }
        }
    }

    // 2. Irreducible quadratic factors of psi_5(x) invariant under x([2]P)
    let quads = find_irred_quadratics_fp(&psi5, rng, counter);
    for q in quads {
        if is_valid_5_kernel_quad(curve, &q) {
            kernels.push(q);
        }
    }

    kernels.sort_by(|a, b| a.coeffs.cmp(&b.coeffs));
    kernels
        .into_iter()
        .map(|f5| Velu5Isogeny::from_kernel_poly(curve, &f5))
        .collect()
}

/// Verify Elkies trace congruence: lambda + p * lambda^{-1} == trace mod ell.
pub fn verify_elkies_trace(lambda: u64, p: u64, trace: i64, ell: u64) -> bool {
    let lam_inv = fp_inv(lambda % ell, ell).expect("lambda coprime to ell");
    let t_rec = fp_add(lambda % ell, fp_mul(p % ell, lam_inv, ell), ell);
    let t_true = (trace as i128).rem_euclid(ell as i128) as u64;
    t_rec == t_true
}

#[derive(Clone, Copy, Debug)]
pub struct SeaSmallTraceReport {
    pub phi2_roots: usize,
    pub phi3_roots: usize,
    pub psi5_kernels: usize,
    pub recovered_mod3: Option<u64>,
    pub recovered_mod5: Option<u64>,
    pub ops30: u64,
}

/// SEA small-prime trace control: factors Phi_2, Phi_3, and psi_5 and recovers
/// Frobenius trace mod 3 / mod 5 where rational isogenies exist.
pub fn sea_small_prime_control(curve: &Curve, rng: &mut SplitMix64) -> SeaSmallTraceReport {
    let mut counter = OpCounter::default();
    let j = curve.j_invariant();
    let p = curve.p;
    let p2 = phi2_poly_at_y(j, p);
    let r2 = find_roots_fp(&p2, rng, Some(&mut counter));
    let p3 = phi3_poly_at_y(j, p);
    let r3 = find_roots_fp(&p3, rng, Some(&mut counter));
    let v3 = find_all_velu3_isogenies(curve, rng, Some(&mut counter));
    let v5 = find_all_velu5_isogenies(curve, rng, Some(&mut counter));

    let recovered_mod3 = v3.first().map(|iso| {
        let lam = iso.lambda_mod3;
        let inv = fp_inv(lam, 3).unwrap();
        fp_add(lam, fp_mul(p % 3, inv, 3), 3)
    });
    let recovered_mod5 = v5.first().map(|iso| {
        let lam = iso.lambda_mod5;
        let inv = fp_inv(lam, 5).unwrap();
        fp_add(lam, fp_mul(p % 5, inv, 5), 5)
    });
    SeaSmallTraceReport {
        phi2_roots: r2.len(),
        phi3_roots: r3.len(),
        psi5_kernels: v5.len(),
        recovered_mod3,
        recovered_mod5,
        ops30: counter.ops30(),
    }
}

/// Quick helper for 3-volcano crater predicate: 9 | D_pi and (D_K / 3) = +1,
/// guaranteeing 4 distinct rational 3-isogenies (2 horizontal + 2 descending).
pub fn has_3_volcano_crater_cycle(curve: &Curve, rng: &mut SplitMix64) -> bool {
    let d = curve.frob_discriminant();
    if d % 9 != 0 {
        return false;
    }
    let mut dk = d;
    while dk % 9 == 0 {
        dk /= 9;
    }
    if dk.rem_euclid(3) != 1 {
        return false;
    }
    let v3 = find_all_velu3_isogenies(curve, rng, None);
    v3.len() == 4
}

/// Ascend from any curve with 9 | D_pi and (D_K / 3) = +1 to its 3-volcano crater
/// (4 rational 3-isogenies) in O(v_3(D_pi)) Velu 3-isogeny hops.
pub fn ascend_to_3_volcano_crater(curve: &Curve, rng: &mut SplitMix64) -> Option<Curve> {
    let d = curve.frob_discriminant();
    if d % 9 != 0 {
        return None;
    }
    let mut dk = d;
    while dk % 9 == 0 {
        dk /= 9;
    }
    if dk.rem_euclid(3) != 1 {
        return None;
    }
    let mut cur = *curve;
    for _ in 0..8 {
        let isos = find_all_velu3_isogenies(&cur, rng, None);
        if isos.len() == 4 {
            let j = cur.j_invariant();
            if j != 0 && j != (1728 % cur.p) {
                return Some(cur);
            }
            return None;
        }
        if isos.len() == 1 {
            cur = isos[0].codomain;
        } else {
            return None;
        }
    }
    None
}

/// Verify horizontal crater neighbor: a 3-isogeny target E' that STILL has 4 rational 3-isogenies.
pub fn find_horizontal_3_step(
    cur: &Curve,
    prev_j: Option<u64>,
    rng: &mut SplitMix64,
) -> Option<Velu3Isogeny> {
    let isos = find_all_velu3_isogenies(cur, rng, None);
    for iso in isos {
        let j_next = iso.codomain.j_invariant();
        if Some(j_next) == prev_j || j_next == cur.j_invariant() {
            continue;
        }
        let next_isos = find_all_velu3_isogenies(&iso.codomain, rng, None);
        if next_isos.len() == 4 {
            return Some(iso);
        }
    }
    None
}

/// Compute 3-isogeny chain of length `hops` staying on the volcano crater.
pub fn build_4hop_velu3_chain(start: &Curve, hops: usize, rng: &mut SplitMix64) -> Option<Vec<Velu3Isogeny>> {
    let mut chain = Vec::with_capacity(hops);
    let mut cur = *start;
    let mut prev_j = None;
    for _ in 0..hops {
        let step = find_horizontal_3_step(&cur, prev_j, rng)?;
        prev_j = Some(cur.j_invariant());
        cur = step.codomain;
        chain.push(step);
    }
    Some(chain)
}

/// Expected number of distinct F_p-roots of Phi_3(X, j(E)) when 3^2 does not divide D_pi
/// (or when on the crater / floor of a 3-volcano).
pub fn classify_ell_symbol(d_pi: i128, ell: u64) -> &'static str {
    let s = crate::field::kronecker_prime(d_pi, ell);
    if s == 1 {
        "elkies"
    } else if s == -1 {
        "atkin"
    } else {
        "ramified"
    }
}

pub fn check_pow_p(x: u64, p: u64) -> u64 {
    fp_pow(x, p, p)
}
