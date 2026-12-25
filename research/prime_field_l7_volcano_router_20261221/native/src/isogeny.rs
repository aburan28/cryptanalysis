/// Exact `l`-division polynomials over `F_p[X]` and Kohel/Vélu rational kernel-polynomial
/// `l`-isogeny constructor `(phi_x, phi_y)` for `l in {2, 3, 5, 7}`, verified against the
/// exact Weierstrass morphism polynomial identity over `F_p[X]`.
use crate::curve::{CurveFp, Point, canonicalize_fp_isomorphism};
use crate::fp::{
    FpOpCounter, FpOpWeights, SplitMix64, fp_add, fp_inv, fp_inv_c, fp_mul, fp_mul_c, fp_neg,
    fp_sqr, fp_sqr_c, fp_sub,
};
use crate::poly::{Poly, factor_monic};

/// An explicit `F_p`-rational separable `l`-isogeny `phi : src -> dst` between canonical
/// short Weierstrass models:
/// - For `l = 2`: `X(x) = c2 * N(x) / h(x)` (`deg N = 2, deg h = 1`),
///   `Y(x, y) = c3 * y * M(x) / h(x)^2` (`deg M = 2`).
/// - For odd `l in {3, 5, 7}`: `X(x) = c2 * N(x) / h(x)^2` (`deg N = l, deg h = (l-1)/2`),
///   `Y(x, y) = c3 * y * M(x) / h(x)^3` (`deg M = 3(l-1)/2`).
#[derive(Clone, Debug)]
pub struct RationalIsogeny {
    pub degree: u64,
    pub src: CurveFp,
    pub dst: CurveFp,
    pub kernel_poly: Poly,
    pub num_x: Poly,
    pub num_y: Poly,
    pub iso_c2: u64,
    pub iso_c3: u64,
    pub single_eval_fp_ops: u64,
    pub iso1_edge_price: u64,
}

impl RationalIsogeny {
    /// Evaluate `phi(P)` without op-counter mutation.
    #[cfg(test)]
    pub fn eval_point(&self, pt: Point) -> Point {
        let mut dummy = FpOpCounter::default();
        self.eval_point_c(pt, &mut dummy)
    }

    /// Evaluate `phi(P)` while charging every `F_p` field operation to `counter`.
    pub fn eval_point_c(&self, pt: Point, counter: &mut FpOpCounter) -> Point {
        assert!(self.src.is_on_curve(pt));
        let Point::Affine(x, y) = pt else {
            return Point::Infinity;
        };
        let p = self.src.p;
        let hx = self.kernel_poly.eval_c(x, p, counter);
        if hx == 0 {
            return Point::Infinity;
        }
        let inv_h = fp_inv_c(hx, p, counter).expect("hx != 0");
        let nx = self.num_x.eval_c(x, p, counter);
        let mx = self.num_y.eval_c(x, p, counter);

        let (raw_x, raw_y) = if self.degree == 2 {
            let inv_h2 = fp_sqr_c(inv_h, p, counter);
            let rx = fp_mul_c(nx, inv_h, p, counter);
            let y_mx = fp_mul_c(y, mx, p, counter);
            let ry = fp_mul_c(y_mx, inv_h2, p, counter);
            (rx, ry)
        } else {
            let inv_h2 = fp_sqr_c(inv_h, p, counter);
            let inv_h3 = fp_mul_c(inv_h2, inv_h, p, counter);
            let rx = fp_mul_c(nx, inv_h2, p, counter);
            let y_mx = fp_mul_c(y, mx, p, counter);
            let ry = fp_mul_c(y_mx, inv_h3, p, counter);
            (rx, ry)
        };

        let out_x = if self.iso_c2 == 1 {
            raw_x
        } else {
            fp_mul_c(self.iso_c2, raw_x, p, counter)
        };
        let out_y = if self.iso_c3 == 1 {
            raw_y
        } else {
            fp_mul_c(self.iso_c3, raw_y, p, counter)
        };
        let out = Point::Affine(out_x, out_y);
        debug_assert!(self.dst.is_on_curve(out));
        out
    }
}

/// Division polynomials `(f(x), A_3(x), A_4(x), A_5(x), A_7(x))` over `F_p[X]`, where:
/// `f(x) = x^3 + a x + b`, `psi_2 = 2y`, `psi_3 = A_3(x)`, `psi_4 = 2y A_4(x)`,
/// `psi_5 = A_5(x)`, `psi_7 = A_7(x)`.
pub struct DivisionPolys {
    pub f: Poly,
    pub f4: Poly,
    pub a3: Poly,
    pub a4: Poly,
    pub a5: Poly,
    pub a7: Poly,
}

pub fn build_division_polys(curve: &CurveFp) -> DivisionPolys {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let f = Poly::from_coeffs(vec![b, a, 0, 1], p);
    let f4 = f.scale(4 % p, p);

    // A_3(x) = 3 x^4 + 6 a x^2 + 12 b x - a^2
    let neg_a2 = fp_neg(fp_sqr(a, p), p);
    let c1_a3 = fp_mul(12 % p, b, p);
    let c2_a3 = fp_mul(6 % p, a, p);
    let a3 = Poly::from_coeffs(vec![neg_a2, c1_a3, c2_a3, 0, 3 % p], p);

    // A_4(x) = 2 x^6 + 10 a x^4 + 40 b x^3 - 10 a^2 x^2 - 8 a b x - 2 a^3 - 16 b^2
    let a2 = fp_sqr(a, p);
    let a3_val = fp_mul(a2, a, p);
    let b2 = fp_sqr(b, p);
    let c0_a4 = fp_neg(
        fp_add(fp_mul(2 % p, a3_val, p), fp_mul(16 % p, b2, p), p),
        p,
    );
    let c1_a4 = fp_neg(fp_mul(8 % p, fp_mul(a, b, p), p), p);
    let c2_a4 = fp_neg(fp_mul(10 % p, a2, p), p);
    let c3_a4 = fp_mul(40 % p, b, p);
    let c4_a4 = fp_mul(10 % p, a, p);
    let a4 = Poly::from_coeffs(vec![c0_a4, c1_a4, c2_a4, c3_a4, c4_a4, 0, 2 % p], p);

    // A_5(x) = (4 f)^2 A_4 - A_3^3
    let f4_sq = f4.mul(&f4, p);
    let a3_sq = a3.mul(&a3, p);
    let a3_cu = a3_sq.mul(&a3, p);
    let a5 = f4_sq.mul(&a4, p).sub(&a3_cu, p);

    // A_7(x) = A_5 * A_3^3 - (4 f)^2 * A_4^3
    let a4_cu = a4.mul(&a4, p).mul(&a4, p);
    let a7 = a5.mul(&a3_cu, p).sub(&f4_sq.mul(&a4_cu, p), p);

    assert_eq!(a3.degree(), Some(4));
    assert_eq!(a5.degree(), Some(12));
    assert_eq!(a7.degree(), Some(24));

    DivisionPolys {
        f,
        f4,
        a3,
        a4,
        a5,
        a7,
    }
}

/// Enumerate all valid `F_p`-rational separable `l`-isogenies leaving `curve` for `l in {2, 3, 5, 7}`
/// (distinct up to kernel polynomial `h(x)`), canonicalizing each target curve to its unique
/// minimal-`|a|` `F_p`-isomorphism representative.
pub fn discover_rational_l_isogenies(
    curve: &CurveFp,
    l: u64,
    weights: FpOpWeights,
    rng: &mut SplitMix64,
) -> Vec<RationalIsogeny> {
    let p = curve.p;
    let divs = build_division_polys(curve);
    match l {
        2 => {
            let irreds = factor_monic(&divs.f, p, rng);
            let mut out = Vec::new();
            for (fac, _) in irreds {
                if fac.degree() == Some(1) {
                    let x0 = fp_neg(fac.coeff(0), p);
                    if let Some(iso) = build_velu_deg2(curve, &divs.f, x0, weights) {
                        out.push(iso);
                    }
                }
            }
            out
        }
        3 | 5 | 7 => {
            let d = ((l - 1) / 2) as usize;
            let psi = match l {
                3 => &divs.a3,
                5 => &divs.a5,
                7 => &divs.a7,
                _ => unreachable!(),
            };
            let irreds = factor_monic(psi, p, rng);
            let mut candidates: Vec<Poly> = Vec::new();
            let mut linear_roots: Vec<u64> = Vec::new();
            for (fac, _) in irreds {
                if fac.degree() == Some(d) {
                    candidates.push(fac.clone());
                }
                if fac.degree() == Some(1) {
                    linear_roots.push(fp_neg(fac.coeff(0), p));
                }
            }
            if d >= 2 && linear_roots.len() >= d {
                for &r1 in &linear_roots {
                    if let Some(h) = build_split_cyclic_kernel(&divs, r1, d, p) {
                        candidates.push(h);
                    }
                }
            }
            candidates.sort();
            candidates.dedup();

            let mut out = Vec::new();
            for h in candidates {
                if let Some(iso) = build_kohel_odd_isogeny(curve, &divs.f, l, &h, weights) {
                    out.push(iso);
                }
            }
            out
        }
        _ => panic!("unsupported prime isogeny degree l={l}"),
    }
}

/// When a prime-`l` (`l in {5, 7}`) rational kernel subgroup has `F_p`-rational `x`-coordinates,
/// `r_1 = x(P) in F_p` uniquely generates `{x(P), x([2]P), ..., x([d]P)}`.
fn build_split_cyclic_kernel(divs: &DivisionPolys, r1: u64, d: usize, p: u64) -> Option<Poly> {
    let f4_r1 = divs.f4.eval(r1, p);
    let inv_f4 = fp_inv(f4_r1, p)?;
    let r2 = fp_sub(r1, fp_mul(divs.a3.eval(r1, p), inv_f4, p), p);
    if r2 == r1 {
        return None;
    }
    let mut roots = vec![r1, r2];
    if d == 3 {
        let a3_r1 = divs.a3.eval(r1, p);
        let inv_a3_sq = fp_inv(fp_sqr(a3_r1, p), p)?;
        let num3 = fp_mul(f4_r1, divs.a4.eval(r1, p), p);
        let r3 = fp_sub(r1, fp_mul(num3, inv_a3_sq, p), p);
        if r3 == r1 || r3 == r2 {
            return None;
        }
        roots.push(r3);
    }
    let mut h = Poly::constant(1, p);
    for r in roots {
        let lin = Poly::from_coeffs(vec![fp_neg(r, p), 1], p);
        h = h.mul(&lin, p);
    }
    Some(h)
}

fn build_velu_deg2(
    curve: &CurveFp,
    f_poly: &Poly,
    x0: u64,
    weights: FpOpWeights,
) -> Option<RationalIsogeny> {
    let p = curve.p;
    if curve.rhs(x0) != 0 {
        return None;
    }
    let t0 = fp_add(fp_mul(3, fp_sqr(x0, p), p), curve.a, p);
    let w0 = fp_mul(x0, t0, p);
    let a_prime = fp_sub(curve.a, fp_mul(5, t0, p), p);
    let b_prime = fp_sub(curve.b, fp_mul(7, w0, p), p);
    let raw_dst = CurveFp::new(p, a_prime, b_prime);
    if !raw_dst.discriminant_nonzero() {
        return None;
    }

    // h(x) = x - x0
    // N(x) = x^2 - x0 x + t0
    // M(x) = (x - x0)^2 - t0 = x^2 - 2 x0 x + (x0^2 - t0)
    let h = Poly::from_coeffs(vec![fp_neg(x0, p), 1], p);
    let num_x = Poly::from_coeffs(vec![t0, fp_neg(x0, p), 1], p);
    let m0 = fp_sub(fp_sqr(x0, p), t0, p);
    let m1 = fp_neg(fp_add(x0, x0, p), p);
    let num_y = Poly::from_coeffs(vec![m0, m1, 1], p);

    if Poly::gcd(&num_x, &h, p).degree() != Some(0) {
        return None;
    }

    // Verify exact Weierstrass morphism polynomial identity:
    // f(x) * M(x)^2 == N(x)^3 * h(x) + A' * N(x) * h(x)^3 + B' * h(x)^4
    let lhs = f_poly.mul(&num_y.mul(&num_y, p), p);
    let h2 = h.mul(&h, p);
    let h3 = h2.mul(&h, p);
    let h4 = h2.mul(&h2, p);
    let nx3_h = num_x.mul(&num_x, p).mul(&num_x, p).mul(&h, p);
    let ap_nx_h3 = num_x.mul(&h3, p).scale(a_prime, p);
    let bp_h4 = h4.scale(b_prime, p);
    let rhs = nx3_h.add(&ap_nx_h3, p).add(&bp_h4, p);
    if lhs != rhs {
        return None;
    }

    let (dst, u) = canonicalize_fp_isomorphism(&raw_dst);
    let iso_c2 = fp_sqr(u, p);
    let iso_c3 = fp_mul(iso_c2, u, p);

    let mut iso = RationalIsogeny {
        degree: 2,
        src: *curve,
        dst,
        kernel_poly: h,
        num_x,
        num_y,
        iso_c2,
        iso_c3,
        single_eval_fp_ops: 0,
        iso1_edge_price: 0,
    };
    finalize_edge_price(&mut iso, weights);
    Some(iso)
}

fn build_kohel_odd_isogeny(
    curve: &CurveFp,
    f_poly: &Poly,
    l: u64,
    h: &Poly,
    weights: FpOpWeights,
) -> Option<RationalIsogeny> {
    let p = curve.p;
    let d = ((l - 1) / 2) as usize;
    if h.degree() != Some(d) || h.leading_coeff() != 1 {
        return None;
    }

    // Elementary symmetric sums of the d roots of h(x) = x^d - s1 x^{d-1} + s2 x^{d-2} - s3 x^{d-3}
    let s1 = fp_neg(h.coeff(d - 1), p);
    let s2 = if d >= 2 { h.coeff(d - 2) } else { 0 };
    let s3 = if d >= 3 { fp_neg(h.coeff(d - 3), p) } else { 0 };

    // Newton power sums p1, p2, p3
    let p1 = s1;
    let p2 = fp_sub(fp_sqr(s1, p), fp_add(s2, s2, p), p);
    let s1_cu = fp_mul(fp_sqr(s1, p), s1, p);
    let three_s1_s2 = fp_mul(3 % p, fp_mul(s1, s2, p), p);
    let three_s3 = fp_mul(3 % p, s3, p);
    let p3 = fp_add(fp_sub(s1_cu, three_s1_s2, p), three_s3, p);

    let d_u64 = (d as u64) % p;
    let v = fp_add(
        fp_mul(6 % p, p2, p),
        fp_mul(fp_mul(2 % p, d_u64, p), curve.a, p),
        p,
    );
    let w = fp_add(
        fp_add(
            fp_mul(10 % p, p3, p),
            fp_mul(fp_mul(6 % p, curve.a, p), p1, p),
            p,
        ),
        fp_mul(fp_mul(4 % p, d_u64, p), curve.b, p),
        p,
    );
    let a_prime = fp_sub(curve.a, fp_mul(5 % p, v, p), p);
    let b_prime = fp_sub(curve.b, fp_mul(7 % p, w, p), p);
    let raw_dst = CurveFp::new(p, a_prime, b_prime);
    if !raw_dst.discriminant_nonzero() {
        return None;
    }

    // N(x) = (l x - 2 s1) h^2 - 2 f'(x) h'(x) h(x) + 4 f(x) (h'(x)^2 - h(x) h''(x))
    let dh = h.deriv(p);
    let d2h = dh.deriv(p);
    let df = f_poly.deriv(p);
    let h2 = h.mul(h, p);
    let lin = Poly::from_coeffs(vec![fp_neg(fp_add(s1, s1, p), p), l % p], p);
    let term1 = lin.mul(&h2, p);
    let term2 = df.mul(&dh, p).mul(h, p).scale(2 % p, p);
    let dh2_minus_h_d2h = dh.mul(&dh, p).sub(&h.mul(&d2h, p), p);
    let term3 = f_poly.mul(&dh2_minus_h_d2h, p).scale(4 % p, p);
    let num_x = term1.sub(&term2, p).add(&term3, p);

    if num_x.degree() != Some(l as usize) || num_x.leading_coeff() != 1 {
        return None;
    }
    if Poly::gcd(&num_x, h, p).degree() != Some(0) {
        return None;
    }

    // M(x) = N'(x) h(x) - 2 N(x) h'(x)
    let dnx = num_x.deriv(p);
    let num_y = dnx.mul(h, p).sub(&num_x.mul(&dh, p).scale(2 % p, p), p);

    // Exact Weierstrass morphism polynomial identity in F_p[X]:
    // f(x) * M(x)^2 == N(x)^3 + A' * N(x) * h(x)^4 + B' * h(x)^6
    let lhs = f_poly.mul(&num_y.mul(&num_y, p), p);
    let h4 = h2.mul(&h2, p);
    let h6 = h4.mul(&h2, p);
    let nx3 = num_x.mul(&num_x, p).mul(&num_x, p);
    let ap_nx_h4 = num_x.mul(&h4, p).scale(a_prime, p);
    let bp_h6 = h6.scale(b_prime, p);
    let rhs = nx3.add(&ap_nx_h4, p).add(&bp_h6, p);
    if lhs != rhs {
        return None;
    }

    let (dst, u) = canonicalize_fp_isomorphism(&raw_dst);
    let iso_c2 = fp_sqr(u, p);
    let iso_c3 = fp_mul(iso_c2, u, p);

    let mut iso = RationalIsogeny {
        degree: l,
        src: *curve,
        dst,
        kernel_poly: h.clone(),
        num_x,
        num_y,
        iso_c2,
        iso_c3,
        single_eval_fp_ops: 0,
        iso1_edge_price: 0,
    };
    finalize_edge_price(&mut iso, weights);
    Some(iso)
}

fn finalize_edge_price(iso: &mut RationalIsogeny, weights: FpOpWeights) {
    // Measure exact F_p operations on one non-kernel affine point of `iso.src`.
    let p = iso.src.p;
    let mut sample_pt = None;
    for x in 1..p {
        if iso.kernel_poly.eval(x, p) == 0 {
            continue;
        }
        let rhs = iso.src.rhs(x);
        if let Some(y) = crate::fp::fp_sqrt(rhs, p)
            && y != 0
        {
            sample_pt = Some(Point::Affine(x, y));
            break;
        }
    }
    let pt = sample_pt.expect("every curve over p >= 65537 has non-kernel F_p points");
    let mut c = FpOpCounter::default();
    let img = iso.eval_point_c(pt, &mut c);
    assert!(iso.dst.is_on_curve(img));
    let eval_ops = c.charged(weights);
    iso.single_eval_fp_ops = eval_ops;
    // Transporting `(G, Q)` evaluates `phi_e` twice plus structural degree term `deg(phi_e)`.
    iso.iso1_edge_price = iso.degree + 2 * eval_ops;
}
