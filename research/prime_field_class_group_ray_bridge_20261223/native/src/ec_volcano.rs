//! Ordinary elliptic curves over F_p, exact cubic Hilbert class polynomials
//! for D_0 in {-23, -31, -59}, degree-{2, 3, 5} Velu isogenies, horizontal
//! Cl(O) crater 3-cycles, and depth v >= 2 descending volcano trees.

use crate::fp_poly::{
    batch_inv_c, fp_add, fp_from_i128, fp_inv, fp_inv_c, fp_mul, fp_mul_c, fp_neg, fp_sqr,
    fp_sqr_c, fp_sqrt, fp_sub, is_prime_u64, legendre, mod_inv_u64, poly_irred_deg2_factors_fp,
    poly_roots_fp, OpCounter, PolyFp, SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PtFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn on_curve(&self, pt: PtFp) -> bool {
        match pt {
            PtFp::Inf => true,
            PtFp::Aff(x, y) => {
                let lhs = fp_sqr(y, self.p);
                let x2 = fp_sqr(x, self.p);
                let rhs = fp_add(
                    fp_add(fp_mul(x2, x, self.p), fp_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = fp_mul(fp_sqr(self.a, p), self.a, p);
        let four_a3 = fp_mul(4 % p, a3, p);
        let b2 = fp_sqr(self.b, p);
        let denom = fp_add(four_a3, fp_mul(27 % p, b2, p), p);
        let num = fp_mul(1728 % p, four_a3, p);
        fp_mul(num, fp_inv(denom, p), p)
    }

    #[inline]
    pub fn neg(&self, pt: PtFp) -> PtFp {
        match pt {
            PtFp::Inf => PtFp::Inf,
            PtFp::Aff(x, y) => PtFp::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn dbl_c(&self, pt: PtFp, ops: &mut OpCounter) -> PtFp {
        let PtFp::Aff(x, y) = pt else {
            return PtFp::Inf;
        };
        if y == 0 {
            return PtFp::Inf;
        }
        let p = self.p;
        let x2 = fp_sqr_c(x, p, ops);
        let three_x2 = fp_add(fp_add(x2, x2, p), x2, p);
        let num = fp_add(three_x2, self.a, p);
        let den = fp_add(y, y, p);
        let lam = fp_mul_c(num, fp_inv_c(den, p, ops), p, ops);
        let x3 = fp_sub(fp_sqr_c(lam, p, ops), fp_add(x, x, p), p);
        let y3 = fp_sub(fp_mul_c(lam, fp_sub(x, x3, p), p, ops), y, p);
        PtFp::Aff(x3, y3)
    }

    pub fn add_c(&self, p1: PtFp, p2: PtFp, ops: &mut OpCounter) -> PtFp {
        match (p1, p2) {
            (PtFp::Inf, q) => q,
            (q, PtFp::Inf) => q,
            (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 && y1 != 0 {
                        return self.dbl_c(p1, ops);
                    }
                    return PtFp::Inf;
                }
                let p = self.p;
                let num = fp_sub(y2, y1, p);
                let den = fp_sub(x2, x1, p);
                let lam = fp_mul_c(num, fp_inv_c(den, p, ops), p, ops);
                let x3 = fp_sub(fp_sub(fp_sqr_c(lam, p, ops), x1, p), x2, p);
                let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, ops), y1, p);
                PtFp::Aff(x3, y3)
            }
        }
    }

    pub fn mul_c(&self, mut base: PtFp, mut k: u64, ops: &mut OpCounter) -> PtFp {
        let mut acc = PtFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_c(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.dbl_c(base, ops);
            }
        }
        acc
    }

    #[inline]
    pub fn add(&self, p1: PtFp, p2: PtFp) -> PtFp {
        let mut dummy = OpCounter::default();
        self.add_c(p1, p2, &mut dummy)
    }

    #[inline]
    pub fn mul(&self, base: PtFp, k: u64) -> PtFp {
        let mut dummy = OpCounter::default();
        self.mul_c(base, k, &mut dummy)
    }

    /// Montgomery-batched simultaneous additions `pts[i] = pts[i] + steps[i]` for a slice of lanes.
    pub fn batch_add_assign_c(&self, pts: &mut [PtFp], steps: &[PtFp], ops: &mut OpCounter) {
        let n = pts.len();
        assert_eq!(n, steps.len());
        let p = self.p;
        let mut dx = [0u64; 32];
        let mut inv_dx = [0u64; 32];
        let mut fallback = [false; 32];
        for i in 0..n {
            match (pts[i], steps[i]) {
                (PtFp::Aff(x1, _), PtFp::Aff(x2, _)) if x1 != x2 => {
                    dx[i] = fp_sub(x2, x1, p);
                }
                _ => {
                    dx[i] = 0;
                    fallback[i] = true;
                }
            }
        }
        batch_inv_c(&dx[..n], &mut inv_dx[..n], p, ops);
        for i in 0..n {
            if fallback[i] {
                pts[i] = self.add_c(pts[i], steps[i], ops);
            } else if let (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) = (pts[i], steps[i]) {
                let lam = fp_mul_c(fp_sub(y2, y1, p), inv_dx[i], p, ops);
                let x3 = fp_sub(fp_sub(fp_sqr_c(lam, p, ops), x1, p), x2, p);
                let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, ops), y1, p);
                pts[i] = PtFp::Aff(x3, y3);
            }
        }
    }
}

/// Exact integer coefficients `[1, c2, c1, c0]` of `H_{D_0}(X) = X^3 + c2 X^2 + c1 X + c0`.
pub fn hilbert_cubic_coeffs(disc_abs: u64) -> [i128; 4] {
    match disc_abs {
        23 => [1, 3_491_750, -5_151_296_875, 12_771_880_859_375],
        31 => [1, 39_491_307, -58_682_638_134, 1_566_028_350_940_383],
        59 => [1, 30_197_678_080, -140_811_576_541_184, 374_643_194_001_883_136],
        _ => panic!("unsupported |D_0| = {disc_abs}"),
    }
}

pub fn hilbert_poly_fp(disc_abs: u64, p: u64) -> PolyFp {
    let [c3, c2, c1, c0] = hilbert_cubic_coeffs(disc_abs);
    PolyFp::new(
        p,
        vec![
            fp_from_i128(c0, p),
            fp_from_i128(c1, p),
            fp_from_i128(c2, p),
            fp_from_i128(c3, p),
        ],
    )
}

/// Construct a short Weierstrass curve with exact `j(E) = j` (`j != 0, 1728`) and `#E(F_p) = target_order`.
pub fn curve_from_j_and_order(j: u64, p: u64, target_order: u64) -> CurveFp {
    assert!(j != 0 && j != 1728 % p, "special j-invariant encountered");
    let denom = fp_sub(1728 % p, j, p);
    let k = fp_mul(j, fp_inv(denom, p), p);
    let c0 = CurveFp {
        p,
        a: fp_mul(3 % p, k, p),
        b: fp_mul(2 % p, k, p),
    };
    let mut non_res = 2u64;
    while legendre(non_res, p) != -1 {
        non_res += 1;
    }
    let nr2 = fp_sqr(non_res, p);
    let nr3 = fp_mul(nr2, non_res, p);
    let c1 = CurveFp {
        p,
        a: fp_mul(c0.a, nr2, p),
        b: fp_mul(c0.b, nr3, p),
    };
    if curve_matches_order(&c0, target_order) && !curve_matches_order(&c1, target_order) {
        return c0;
    }
    if curve_matches_order(&c1, target_order) && !curve_matches_order(&c0, target_order) {
        return c1;
    }
    // Disambiguate if small torsion overlaps on first few probes
    assert!(curve_matches_order_strict(&c0, target_order) || curve_matches_order_strict(&c1, target_order));
    if curve_matches_order_strict(&c0, target_order) {
        c0
    } else {
        c1
    }
}

fn curve_matches_order(c: &CurveFp, target_order: u64) -> bool {
    let mut checked = 0usize;
    let mut x = 1u64;
    while x < c.p && checked < 12 {
        let rhs = fp_add(
            fp_add(fp_mul(fp_sqr(x, c.p), x, c.p), fp_mul(c.a, x, c.p), c.p),
            c.b,
            c.p,
        );
        if let Some(y) = fp_sqrt(rhs, c.p) {
            let pt = PtFp::Aff(x, y);
            if c.mul(pt, target_order) != PtFp::Inf {
                return false;
            }
            checked += 1;
        }
        x += 1;
    }
    checked > 0
}

fn curve_matches_order_strict(c: &CurveFp, target_order: u64) -> bool {
    let mut checked = 0usize;
    let mut x = 1u64;
    while x < c.p && checked < 32 {
        let rhs = fp_add(
            fp_add(fp_mul(fp_sqr(x, c.p), x, c.p), fp_mul(c.a, x, c.p), c.p),
            c.b,
            c.p,
        );
        if let Some(y) = fp_sqrt(rhs, c.p) {
            let pt = PtFp::Aff(x, y);
            if c.mul(pt, target_order) != PtFp::Inf {
                return false;
            }
            checked += 1;
        }
        x += 1;
    }
    checked > 0
}

#[derive(Clone, Debug)]
pub enum VeluKind {
    Deg2 { x_k: u64, t_k: u64 },
    Deg3 { x_k: u64, t_k: u64, u_k: u64 },
    Deg5 {
        s1: u64,
        s0: u64,
        a1: u64,
        a0: u64,
        b2: u64,
        b1: u64,
        b0: u64,
    },
}

#[derive(Clone, Debug)]
pub struct VeluIsogeny {
    pub degree: u64,
    pub domain: CurveFp,
    pub codomain: CurveFp,
    pub kind: VeluKind,
}

impl VeluIsogeny {
    pub fn deg2(domain: CurveFp, x_k: u64) -> Self {
        let p = domain.p;
        let t_k = fp_add(fp_mul(3 % p, fp_sqr(x_k, p), p), domain.a, p);
        let w_k = fp_mul(x_k, t_k, p);
        let codomain = CurveFp {
            p,
            a: fp_sub(domain.a, fp_mul(5 % p, t_k, p), p),
            b: fp_sub(domain.b, fp_mul(7 % p, w_k, p), p),
        };
        Self {
            degree: 2,
            domain,
            codomain,
            kind: VeluKind::Deg2 { x_k, t_k },
        }
    }

    pub fn deg3(domain: CurveFp, x_k: u64) -> Self {
        let p = domain.p;
        let x2 = fp_sqr(x_k, p);
        let gx = fp_add(fp_mul(3 % p, x2, p), domain.a, p);
        let t_k = fp_add(gx, gx, p); // v_K = 2 * (3 x_K^2 + a) for pair {+K, -K}
        let y2 = fp_add(
            fp_add(fp_mul(x2, x_k, p), fp_mul(domain.a, x_k, p), p),
            domain.b,
            p,
        );
        let u_k = fp_mul(4 % p, y2, p); // u_K = 4 * y_K^2 for pair {+K, -K}
        let w_k = fp_add(u_k, fp_mul(x_k, t_k, p), p);
        let codomain = CurveFp {
            p,
            a: fp_sub(domain.a, fp_mul(5 % p, t_k, p), p),
            b: fp_sub(domain.b, fp_mul(7 % p, w_k, p), p),
        };
        Self {
            degree: 3,
            domain,
            codomain,
            kind: VeluKind::Deg3 { x_k, t_k, u_k },
        }
    }

    /// Degree-5 Velu isogeny from monic quadratic factor `h(x) = x^2 - s1 * x + s0` of `psi_5(x)`.
    pub fn deg5(domain: CurveFp, monic_quad: &PolyFp) -> Self {
        assert_eq!(monic_quad.deg(), 2);
        let p = domain.p;
        let s0 = monic_quad.coeffs[0];
        let s1 = fp_neg(monic_quad.coeffs[1], p);
        let s1_sq = fp_sqr(s1, p);
        let p2 = fp_sub(s1_sq, fp_add(s0, s0, p), p);
        let p3 = fp_sub(
            fp_mul(s1_sq, s1, p),
            fp_mul(3 % p, fp_mul(s1, s0, p), p),
            p,
        );
        // For each pair {+-P_i} (i=1,2): v_i = 2*(3 x_i^2 + a), u_i = 4*(x_i^3 + a x_i + b)
        let gx_sum = fp_add(fp_mul(3 % p, p2, p), fp_add(domain.a, domain.a, p), p);
        let t_sum = fp_add(gx_sum, gx_sum, p);
        let y2_sum = fp_add(
            fp_add(p3, fp_mul(domain.a, s1, p), p),
            fp_add(domain.b, domain.b, p),
            p,
        );
        let u_sum = fp_mul(4 % p, y2_sum, p);
        let xv_sum = fp_mul(
            2 % p,
            fp_add(fp_mul(3 % p, p3, p), fp_mul(domain.a, s1, p), p),
            p,
        );
        let w_sum = fp_add(u_sum, xv_sum, p);
        let codomain = CurveFp {
            p,
            a: fp_sub(domain.a, fp_mul(5 % p, t_sum, p), p),
            b: fp_sub(domain.b, fp_mul(7 % p, w_sum, p), p),
        };
        let a1 = t_sum;
        let a0 = fp_neg(
            fp_mul(
                2 % p,
                fp_mul(fp_add(fp_mul(3 % p, s0, p), domain.a, p), s1, p),
                p,
            ),
            p,
        );
        let b2 = u_sum;
        let u1x2_u2x1 = fp_mul(
            4 % p,
            fp_add(
                fp_add(
                    fp_mul(s0, p2, p),
                    fp_mul(2 % p, fp_mul(domain.a, s0, p), p),
                    p,
                ),
                fp_mul(domain.b, s1, p),
                p,
            ),
            p,
        );
        let b1 = fp_neg(fp_add(u1x2_u2x1, u1x2_u2x1, p), p);
        let b0 = fp_mul(
            4 % p,
            fp_add(
                fp_add(
                    fp_mul(fp_sqr(s0, p), s1, p),
                    fp_mul(domain.a, fp_mul(s0, s1, p), p),
                    p,
                ),
                fp_mul(domain.b, p2, p),
                p,
            ),
            p,
        );
        Self {
            degree: 5,
            domain,
            codomain,
            kind: VeluKind::Deg5 {
                s1,
                s0,
                a1,
                a0,
                b2,
                b1,
                b0,
            },
        }
    }

    /// Full Velu denominator `D_phi(P) = prod_{T in ker(phi) \ {O}} (x(P) - x(T))`.
    pub fn full_denom(&self, pt: PtFp) -> Option<u64> {
        let PtFp::Aff(x, _) = pt else {
            return None;
        };
        let p = self.domain.p;
        match self.kind {
            VeluKind::Deg2 { x_k, .. } => {
                let dx = fp_sub(x, x_k, p);
                (dx != 0).then_some(dx)
            }
            VeluKind::Deg3 { x_k, .. } => {
                let dx = fp_sub(x, x_k, p);
                (dx != 0).then_some(fp_sqr(dx, p))
            }
            VeluKind::Deg5 { s1, s0, .. } => {
                let h = fp_add(fp_sub(fp_sqr(x, p), fp_mul(s1, x, p), p), s0, p);
                (h != 0).then_some(fp_sqr(h, p))
            }
        }
    }

    /// Kernel polynomial (half-denominator for odd `ell`, full `x - x_k` for `ell = 2`).
    pub fn half_denom(&self, pt: PtFp) -> Option<u64> {
        let PtFp::Aff(x, _) = pt else {
            return None;
        };
        let p = self.domain.p;
        match self.kind {
            VeluKind::Deg2 { x_k, .. } | VeluKind::Deg3 { x_k, .. } => {
                let dx = fp_sub(x, x_k, p);
                (dx != 0).then_some(dx)
            }
            VeluKind::Deg5 { s1, s0, .. } => {
                let h = fp_add(fp_sub(fp_sqr(x, p), fp_mul(s1, x, p), p), s0, p);
                (h != 0).then_some(h)
            }
        }
    }

    pub fn eval_c(&self, pt: PtFp, ops: &mut OpCounter) -> PtFp {
        let PtFp::Aff(x, y) = pt else {
            return PtFp::Inf;
        };
        let p = self.domain.p;
        match self.kind {
            VeluKind::Deg2 { x_k, t_k } => {
                let dx = fp_sub(x, x_k, p);
                if dx == 0 {
                    return PtFp::Inf;
                }
                let inv_dx = fp_inv_c(dx, p, ops);
                let inv_dx2 = fp_sqr_c(inv_dx, p, ops);
                let big_x = fp_add(x, fp_mul_c(t_k, inv_dx, p, ops), p);
                let deriv = fp_sub(1, fp_mul_c(t_k, inv_dx2, p, ops), p);
                let big_y = fp_mul_c(y, deriv, p, ops);
                PtFp::Aff(big_x, big_y)
            }
            VeluKind::Deg3 { x_k, t_k, u_k } => {
                let dx = fp_sub(x, x_k, p);
                if dx == 0 {
                    return PtFp::Inf;
                }
                let inv_dx = fp_inv_c(dx, p, ops);
                let inv_dx2 = fp_sqr_c(inv_dx, p, ops);
                let inv_dx3 = fp_mul_c(inv_dx2, inv_dx, p, ops);
                let t_div = fp_mul_c(t_k, inv_dx, p, ops);
                let u_div = fp_mul_c(u_k, inv_dx2, p, ops);
                let big_x = fp_add(fp_add(x, t_div, p), u_div, p);
                let term1 = fp_mul_c(t_k, inv_dx2, p, ops);
                let term2 = fp_mul_c(fp_add(u_k, u_k, p), inv_dx3, p, ops);
                let deriv = fp_sub(fp_sub(1, term1, p), term2, p);
                let big_y = fp_mul_c(y, deriv, p, ops);
                PtFp::Aff(big_x, big_y)
            }
            VeluKind::Deg5 {
                s1,
                s0,
                a1,
                a0,
                b2,
                b1,
                b0,
            } => {
                let x2 = fp_sqr_c(x, p, ops);
                let h = fp_add(fp_sub(x2, fp_mul_c(s1, x, p, ops), p), s0, p);
                if h == 0 {
                    return PtFp::Inf;
                }
                let inv_h = fp_inv_c(h, p, ops);
                let inv_h2 = fp_sqr_c(inv_h, p, ops);
                let inv_h3 = fp_mul_c(inv_h2, inv_h, p, ops);
                let ax = fp_add(fp_mul_c(a1, x, p, ops), a0, p);
                let bx = fp_add(
                    fp_add(fp_mul_c(b2, x2, p, ops), fp_mul_c(b1, x, p, ops), p),
                    b0,
                    p,
                );
                let big_x = fp_add(
                    fp_add(x, fp_mul_c(ax, inv_h, p, ops), p),
                    fp_mul_c(bx, inv_h2, p, ops),
                    p,
                );
                let hp = fp_sub(fp_add(x, x, p), s1, p);
                let num_a = fp_sub(
                    fp_mul_c(a1, h, p, ops),
                    fp_mul_c(ax, hp, p, ops),
                    p,
                );
                let bp = fp_add(fp_mul_c(fp_add(b2, b2, p), x, p, ops), b1, p);
                let num_b = fp_sub(
                    fp_mul_c(bp, h, p, ops),
                    fp_mul_c(fp_add(bx, bx, p), hp, p, ops),
                    p,
                );
                let deriv = fp_add(
                    fp_add(1, fp_mul_c(num_a, inv_h2, p, ops), p),
                    fp_mul_c(num_b, inv_h3, p, ops),
                    p,
                );
                let big_y = fp_mul_c(y, deriv, p, ops);
                PtFp::Aff(big_x, big_y)
            }
        }
    }

    #[inline]
    pub fn eval(&self, pt: PtFp) -> PtFp {
        let mut dummy = OpCounter::default();
        self.eval_c(pt, &mut dummy)
    }
}

pub fn psi2_roots(curve: &CurveFp) -> Vec<u64> {
    let poly = PolyFp::new(curve.p, vec![curve.b, curve.a, 0, 1]);
    poly_roots_fp(&poly)
}

pub fn psi3_roots(curve: &CurveFp) -> Vec<u64> {
    let p = curve.p;
    let c0 = fp_neg(fp_sqr(curve.a, p), p);
    let c1 = fp_mul(12 % p, curve.b, p);
    let c2 = fp_mul(6 % p, curve.a, p);
    let poly = PolyFp::new(p, vec![c0, c1, c2, 0, 3 % p]);
    poly_roots_fp(&poly)
}

/// Exact 5-division polynomial `psi_5(x)` of degree 12 via `psi_4 * psi_2^3 - psi_3^3`.
pub fn psi5_poly(curve: &CurveFp) -> PolyFp {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let a2 = fp_sqr(a, p);
    let a3 = fp_mul(a2, a, p);
    let b2 = fp_sqr(b, p);
    let f = PolyFp::new(p, vec![b, a, 0, 1]);
    let f_sq = f.mul(&f);
    let h6 = PolyFp::new(
        p,
        vec![
            fp_neg(fp_add(fp_mul(8 % p, b2, p), a3, p), p),
            fp_neg(fp_mul(4 % p, fp_mul(a, b, p), p), p),
            fp_neg(fp_mul(5 % p, a2, p), p),
            fp_mul(20 % p, b, p),
            fp_mul(5 % p, a, p),
            0,
            1,
        ],
    );
    let term1 = f_sq.mul(&h6).scale(32 % p);
    let psi3 = PolyFp::new(
        p,
        vec![
            fp_neg(a2, p),
            fp_mul(12 % p, b, p),
            fp_mul(6 % p, a, p),
            0,
            3 % p,
        ],
    );
    let psi3_cubed = psi3.mul(&psi3).mul(&psi3);
    term1.sub(&psi3_cubed)
}

pub fn all_rational_isogenies(curve: &CurveFp, ell: u64) -> Vec<VeluIsogeny> {
    match ell {
        2 => psi2_roots(curve)
            .into_iter()
            .map(|r| VeluIsogeny::deg2(*curve, r))
            .collect(),
        3 => psi3_roots(curve)
            .into_iter()
            .map(|r| VeluIsogeny::deg3(*curve, r))
            .collect(),
        5 => {
            let p5 = psi5_poly(curve);
            let mut out = Vec::new();
            // Include pairs from any F_p-rational linear roots if 5-torsion splits over F_p
            let lin_roots = poly_roots_fp(&p5);
            let mut used_lin = vec![false; lin_roots.len()];
            for i in 0..lin_roots.len() {
                if used_lin[i] {
                    continue;
                }
                for j in (i + 1)..lin_roots.len() {
                    if used_lin[j] {
                        continue;
                    }
                    let s1 = fp_add(lin_roots[i], lin_roots[j], curve.p);
                    let s0 = fp_mul(lin_roots[i], lin_roots[j], curve.p);
                    let q = PolyFp::new(curve.p, vec![s0, fp_neg(s1, curve.p), 1]);
                    let iso = VeluIsogeny::deg5(*curve, &q);
                    // Check if {+-x_i, +-x_j} actually forms a 5-subgroup (2*P_i has x == x_j)
                    let y2_i = fp_add(
                        fp_add(
                            fp_mul(fp_sqr(lin_roots[i], curve.p), lin_roots[i], curve.p),
                            fp_mul(curve.a, lin_roots[i], curve.p),
                            curve.p,
                        ),
                        curve.b,
                        curve.p,
                    );
                    if y2_i != 0 {
                        // Duplication x([2]P) = (3 x^2 + a)^2 / (4 y^2) - 2 x
                        let t_i = fp_add(
                            fp_mul(3 % curve.p, fp_sqr(lin_roots[i], curve.p), curve.p),
                            curve.a,
                            curve.p,
                        );
                        let x_dbl = fp_sub(
                            fp_mul(
                                fp_sqr(t_i, curve.p),
                                fp_inv(fp_mul(4 % curve.p, y2_i, curve.p), curve.p),
                                curve.p,
                            ),
                            fp_add(lin_roots[i], lin_roots[i], curve.p),
                            curve.p,
                        );
                        if x_dbl == lin_roots[j] {
                            used_lin[i] = true;
                            used_lin[j] = true;
                            out.push(iso);
                            break;
                        }
                    }
                }
            }
            for q in poly_irred_deg2_factors_fp(&p5) {
                // Verify q corresponds to a cyclic 5-kernel (not pairing two unrelated F_{p^2} roots):
                // in psi_5, if 5-torsion splits into quadratic factors over F_p, x([2]P) must share minimal poly q!
                // Compute x_dbl(x) mod q(x): (3x^2+a)^2 - 4(x^3+ax+b)(2x + x_2) where x_2 = s1 - x!
                let p = curve.p;
                let s0 = q.coeffs[0];
                let s1 = fp_neg(q.coeffs[1], p);
                let x_poly = PolyFp::x_poly(p);
                let t_poly = PolyFp::new(p, vec![curve.a, 0, 3 % p]);
                let y2_poly = PolyFp::new(p, vec![curve.b, curve.a, 0, 1]);
                // x([2]P) = x_2 = s1 - x  <=>  t(x)^2 - 4 y^2 (x + s1) == 0 mod q(x)
                let x_plus_s1 = x_poly.add(&PolyFp::new(p, vec![s1]));
                let chk = t_poly
                    .mul(&t_poly)
                    .sub(&y2_poly.mul(&x_plus_s1).scale(4 % p))
                    .rem_mod(&q);
                if chk.is_zero() {
                    let _ = s0;
                    out.push(VeluIsogeny::deg5(*curve, &q));
                }
            }
            out
        }
        _ => panic!("unsupported Velu degree {ell}"),
    }
}

/// Terminal Weierstrass isomorphism `(x, y) -> (u_inv2 * x, u_inv3 * y)` mapping `src -> dst` (`j(src) == j(dst)`).
#[derive(Clone, Copy, Debug)]
pub struct WeierstrassIso {
    pub p: u64,
    pub u_inv2: u64,
    pub u_inv3: u64,
}

impl WeierstrassIso {
    pub fn between(src: CurveFp, dst: CurveFp) -> (Self, Self) {
        assert_eq!(src.p, dst.p);
        assert_eq!(src.j_invariant(), dst.j_invariant());
        let p = src.p;
        // src.a = u^4 * dst.a, src.b = u^6 * dst.b => u^2 = (src.b / dst.b) * (dst.a / src.a)
        let ratio_b = fp_mul(src.b, fp_inv(dst.b, p), p);
        let ratio_a = fp_mul(src.a, fp_inv(dst.a, p), p);
        let u2 = fp_mul(ratio_b, fp_inv(ratio_a, p), p);
        let u = fp_sqrt(u2, p).expect("isogenous F_p-curves with equal j!=0,1728 must be F_p-isomorphic");
        let u_inv = fp_inv(u, p);
        let u_inv2 = fp_sqr(u_inv, p);
        let u_inv3 = fp_mul(u_inv2, u_inv, p);
        let pos = Self { p, u_inv2, u_inv3 };
        let neg = Self {
            p,
            u_inv2,
            u_inv3: fp_neg(u_inv3, p),
        };
        (pos, neg)
    }

    #[inline]
    pub fn eval_c(&self, pt: PtFp, ops: &mut OpCounter) -> PtFp {
        match pt {
            PtFp::Inf => PtFp::Inf,
            PtFp::Aff(x, y) => PtFp::Aff(
                fp_mul_c(x, self.u_inv2, self.p, ops),
                fp_mul_c(y, self.u_inv3, self.p, ops),
            ),
        }
    }

    #[inline]
    pub fn eval(&self, pt: PtFp) -> PtFp {
        let mut dummy = OpCounter::default();
        self.eval_c(pt, &mut dummy)
    }
}

/// Complete horizontal `h = 3` `ell`-isogeny crater cycle `E_0 -> E_1 -> E_2 -> E_0`.
#[derive(Clone, Debug)]
pub struct CraterCycle {
    pub ell: u64,
    pub curves: [CurveFp; 3],
    pub steps: [VeluIsogeny; 3],
    pub close_iso: WeierstrassIso,
    pub lambda_a: u64,
    pub trace_a: i64,
}

impl CraterCycle {
    pub fn eval_loop(&self, pt: PtFp) -> PtFp {
        let p1 = self.steps[0].eval(pt);
        let p2 = self.steps[1].eval(p1);
        let p3 = self.steps[2].eval(p2);
        self.close_iso.eval(p3)
    }
}

/// Descending level-2 volcano floor node under crater index `c_idx`.
#[derive(Clone, Debug)]
pub struct VolcanoTree {
    pub ell: u64,
    pub crater_j: [u64; 3],
    /// Level-1 descending branches per crater curve (`1` for `ell=2`, `2` for `ell=3`).
    pub level1_steps: [Vec<VeluIsogeny>; 3],
    /// Level-2 descending branches for each `(crater_idx, l1_branch_idx)`.
    pub level2_steps: [Vec<Vec<VeluIsogeny>>; 3],
    /// Sorted distinct floor `j`-invariants in `Cl(ell^2 O)`.
    pub floor_j_catalog: Vec<u64>,
}

impl VolcanoTree {
    pub fn floor_index(&self, j: u64) -> usize {
        self.floor_j_catalog
            .binary_search(&j)
            .expect("floor j-invariant must be in catalog")
    }
}

/// Complete volcano instance for one `(disc_abs, bits, rank_idx)` parameter tuple.
#[derive(Clone, Debug)]
pub struct VolcanoCell {
    pub disc_abs: u64,
    pub bits: u32,
    pub p: u64,
    pub trace_pi: i64,
    pub conductor_u: u64,
    pub curve_order: u64,
    pub r: u64,
    pub cofactor: u64,
    pub e0: CurveFp,
    pub g_r: PtFp,
    pub g_2r: Option<PtFp>,
    /// Primary horizontal crater cycle (`ell = 2` on `|D_0| in {23, 31}`, `ell = 3` on `|D_0| = 59`).
    pub primary_crater: CraterCycle,
    /// Odd-`ell` horizontal crater cycle (`ell = 3` on `|D_0| in {23, 59}`, `ell = 5` on `|D_0| = 31`).
    pub odd_crater: CraterCycle,
    /// Depth `v = 2` descending `ell`-volcano (`ell = 2` on `|D_0| in {23, 31}`, `ell = 3` on `|D_0| = 59`).
    pub volcano: VolcanoTree,
}

fn val_p(mut n: u64, p: u64) -> u32 {
    let mut c = 0;
    while n > 0 && n.is_multiple_of(p) {
        c += 1;
        n /= p;
    }
    c
}

/// Deterministically find the first `count` admissible volcano prime tuples `(p, r, cofactor, t, u)` at `bits`.
pub fn find_volcano_primes(disc_abs: u64, bits: u32, count: usize) -> Vec<(u64, u64, u64, i64, u64)> {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let mut out = Vec::new();
    let u_max = (((4 * hi) / disc_abs) as f64).sqrt() as u64 + 2;
    for u in 1..=u_max {
        match disc_abs {
            59 => {
                if u.is_multiple_of(2) || val_p(u, 3) < 2 {
                    continue;
                }
            }
            23 => {
                if val_p(u, 2) < 2 || !u.is_multiple_of(3) {
                    continue;
                }
            }
            31 => {
                if val_p(u, 2) < 2 || u.is_multiple_of(5) {
                    continue;
                }
            }
            _ => panic!("unsupported disc_abs"),
        }
        let du2 = disc_abs as u128 * (u as u128) * (u as u128);
        if du2 >= 4 * (hi as u128) {
            break;
        }
        let t_lo_sq = (4 * (lo as u128)).saturating_sub(du2);
        let mut t_abs = (t_lo_sq as f64).sqrt() as u64;
        let parity_req = u & 1;
        if (t_abs & 1) != parity_req {
            t_abs += 1;
        }
        let t_hi = (((4 * (hi as u128) - du2) as f64).sqrt() as u64) + 2;
        while t_abs <= t_hi {
            let sum = (t_abs as u128) * (t_abs as u128) + du2;
            if sum.is_multiple_of(4) {
                let p = (sum / 4) as u64;
                if p >= lo && p < hi && is_prime_u64(p) {
                    for sgn in [1i64, -1i64] {
                        if t_abs == 0 && sgn == -1 {
                            continue;
                        }
                        let t = sgn * (t_abs as i64);
                        let order = ((p as i64) + 1 - t) as u64;
                        if disc_abs == 59 {
                            if is_prime_u64(order) && order != p && !order.is_multiple_of(3) {
                                out.push((p, order, 1, t, u));
                            }
                        } else if order.is_multiple_of(4) {
                            let r = order / 4;
                            let odd_ell = if disc_abs == 23 { 3 } else { 5 };
                            if is_prime_u64(r) && r > 16 && r != p && !r.is_multiple_of(odd_ell) {
                                out.push((p, r, 4, t, u));
                            }
                        }
                        if out.len() >= count {
                            return out;
                        }
                    }
                }
            }
            t_abs += 2;
        }
    }
    panic!("insufficient volcano primes for |D_0|={disc_abs} at {bits} bits");
}

pub fn build_crater_cycle(
    e0: CurveFp,
    g_r: PtFp,
    r: u64,
    crater_j: [u64; 3],
    ell: u64,
    expected_abs_trace: i64,
) -> CraterCycle {
    assert_eq!(e0.j_invariant(), crater_j[0]);
    let isos0 = all_rational_isogenies(&e0, ell);
    // Pick a horizontal step from E_0 whose codomain j is in {crater_j[1], crater_j[2]}
    let step0 = isos0
        .into_iter()
        .find(|iso| {
            let j = iso.codomain.j_invariant();
            j == crater_j[1] || j == crater_j[2]
        })
        .expect("missing horizontal crater step 0");
    let e1 = step0.codomain;
    let j1 = e1.j_invariant();
    let j2_target = if j1 == crater_j[1] {
        crater_j[2]
    } else {
        crater_j[1]
    };
    let step1 = all_rational_isogenies(&e1, ell)
        .into_iter()
        .find(|iso| iso.codomain.j_invariant() == j2_target)
        .expect("missing horizontal crater step 1");
    let e2 = step1.codomain;
    let step2 = all_rational_isogenies(&e2, ell)
        .into_iter()
        .find(|iso| iso.codomain.j_invariant() == crater_j[0])
        .expect("missing horizontal crater step 2");
    let (iso_pos, iso_neg) = WeierstrassIso::between(step2.codomain, e0);

    // Determine lambda_a mod r such that phi_a(g_r) == [lambda_a] g_r and lambda_a^2 - t_a lambda_a + ell^3 == 0 mod r.
    // Rather than O(r) scan, solve the quadratic X^2 - (+-expected_abs_trace) X + ell^3 == 0 mod r directly in O(log r)!
    let norm_mod = (ell * ell * ell) % r;
    for &(close_iso, trace_a) in &[
        (iso_pos, expected_abs_trace),
        (iso_pos, -expected_abs_trace),
        (iso_neg, expected_abs_trace),
        (iso_neg, -expected_abs_trace),
    ] {
        let mapped_g = close_iso.eval(step2.eval(step1.eval(step0.eval(g_r))));
        let t_mod = fp_from_i128(trace_a as i128, r);
        let disc = fp_sub(fp_sqr(t_mod, r), fp_mul(4 % r, norm_mod, r), r);
        let roots = if disc == 0 {
            vec![fp_mul(t_mod, mod_inv_u64(2, r).unwrap(), r)]
        } else if let Some(s) = fp_sqrt(disc, r) {
            let inv2 = mod_inv_u64(2, r).unwrap();
            vec![
                fp_mul(fp_add(t_mod, s, r), inv2, r),
                fp_mul(fp_sub(t_mod, s, r), inv2, r),
            ]
        } else {
            Vec::new()
        };
        for lam in roots {
            if lam > 0 && e0.mul(g_r, lam) == mapped_g && trace_a > 0 {
                return CraterCycle {
                    ell,
                    curves: [e0, e1, e2],
                    steps: [step0, step1, step2],
                    close_iso,
                    lambda_a: lam,
                    trace_a,
                };
            }
        }
    }
    panic!("failed to match loop endomorphism eigenvalue mod r");
}

pub fn build_volcano_tree(crater: &CraterCycle, crater_j: [u64; 3]) -> VolcanoTree {
    let ell = crater.ell;
    let mut level1_steps: [Vec<VeluIsogeny>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut level2_steps: [Vec<Vec<VeluIsogeny>>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut floor_j_catalog = Vec::new();

    for c_idx in 0..3 {
        let c_curve = crater.curves[c_idx];
        let c_j = c_curve.j_invariant();
        let l1: Vec<VeluIsogeny> = all_rational_isogenies(&c_curve, ell)
            .into_iter()
            .filter(|iso| {
                let j = iso.codomain.j_invariant();
                !crater_j.contains(&j)
            })
            .collect();
        assert!(!l1.is_empty(), "crater must have descending volcano edges");
        let mut l2_for_c = Vec::with_capacity(l1.len());
        for iso1 in &l1 {
            let mut asc_filtered = Vec::new();
            let mut skipped_parent = false;
            for iso2 in all_rational_isogenies(&iso1.codomain, ell) {
                let j2 = iso2.codomain.j_invariant();
                if j2 == c_j && !skipped_parent {
                    skipped_parent = true;
                    continue;
                }
                floor_j_catalog.push(j2);
                asc_filtered.push(iso2);
            }
            assert_eq!(
                asc_filtered.len() as u64,
                ell,
                "level-1 volcano vertex must have ell descending level-2 edges"
            );
            l2_for_c.push(asc_filtered);
        }
        level1_steps[c_idx] = l1;
        level2_steps[c_idx] = l2_for_c;
    }
    floor_j_catalog.sort_unstable();
    floor_j_catalog.dedup();
    VolcanoTree {
        ell,
        crater_j,
        level1_steps,
        level2_steps,
        floor_j_catalog,
    }
}

pub fn build_volcano_cell(disc_abs: u64, bits: u32, rank_idx: usize, seed: u64) -> VolcanoCell {
    let tuples = find_volcano_primes(disc_abs, bits, rank_idx + 1);
    let (p, r, cofactor, trace_pi, conductor_u) = tuples[rank_idx];
    let order = r * cofactor;
    let h_poly = hilbert_poly_fp(disc_abs, p);
    let roots = poly_roots_fp(&h_poly);
    assert_eq!(roots.len(), 3, "Hilbert cubic must split into 3 distinct crater j-invariants");
    let crater_j = [roots[0], roots[1], roots[2]];
    let e0 = curve_from_j_and_order(crater_j[0], p, order);

    // Deterministic subgroup generators g_r (order r) and optional g_2r (order 2*r)
    let mut rng = SplitMix64::new(seed ^ ((disc_abs << 32) | ((bits as u64) << 8) | (rank_idx as u64)));
    let g_r = loop {
        let x = rng.range_inclusive(1, p - 1);
        let rhs = fp_add(
            fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(e0.a, x, p), p),
            e0.b,
            p,
        );
        if let Some(y) = fp_sqrt(rhs, p) {
            let pt = PtFp::Aff(x, y);
            let cand = e0.mul(pt, cofactor);
            if cand != PtFp::Inf && e0.mul(cand, r) == PtFp::Inf {
                break cand;
            }
        }
    };
    let g_2r = if cofactor >= 2 {
        Some('find_g2r: loop {
            let x = rng.range_inclusive(1, p - 1);
            let rhs = fp_add(
                fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(e0.a, x, p), p),
                e0.b,
                p,
            );
            if let Some(y) = fp_sqrt(rhs, p) {
                let pt = PtFp::Aff(x, y);
                for div in [cofactor / 2, 1] {
                    let cand = e0.mul(pt, div);
                    if cand != PtFp::Inf
                        && e0.mul(cand, r) != PtFp::Inf
                        && e0.mul(cand, 2 * r) == PtFp::Inf
                    {
                        break 'find_g2r cand;
                    }
                }
            }
        })
    } else {
        None
    };

    // Principal ideal generator traces for mathfrak{a}^3 = (alpha) (4 * ell^3 = t_a^2 + |D_0| b^2):
    // |D_0|=23, ell=2 => t_a=3; |D_0|=23, ell=3 => 4*27=108 => 108 - 23*1 = 85 (no), 108 - 23*4 = 16 = 4^2 => t_a = 4!
    // |D_0|=31, ell=2 => t_a=1; |D_0|=31, ell=5 => 4*125=500 => 500 - 31*16 = 4 = 2^2 => t_a = 2!
    // |D_0|=59, ell=3 => t_a=7.
    let (primary_ell, primary_ta) = match disc_abs {
        23 => (2, 3),
        31 => (2, 1),
        59 => (3, 7),
        _ => unreachable!(),
    };
    let primary_crater =
        build_crater_cycle(e0, g_r, r, crater_j, primary_ell, primary_ta);
    let odd_crater = match disc_abs {
        59 => primary_crater.clone(),
        23 => build_crater_cycle(e0, g_r, r, crater_j, 3, 4),
        31 => build_crater_cycle(e0, g_r, r, crater_j, 5, 2),
        _ => unreachable!(),
    };
    let volcano = build_volcano_tree(&primary_crater, crater_j);

    VolcanoCell {
        disc_abs,
        bits,
        p,
        trace_pi,
        conductor_u,
        curve_order: order,
        r,
        cofactor,
        e0,
        g_r,
        g_2r,
        primary_crater,
        odd_crater,
        volcano,
    }
}
