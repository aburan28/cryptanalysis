//! Exact Velu / Kohel isogenies (degrees 2, 3, and odd degree via kernel polynomial),
//! curve isomorphisms, horizontal 3-isogeny crater loops, and explicit a = -3 neighbour routing.

use crate::ec::{Curve, Point};
use crate::fp::{
    add_mod, fourth_root_mod, inv_mod, mul_mod, neg_mod, sqrt_mod, sub_mod, PolyFp, SplitMix64,
};

/// Exact isomorphism E1 -> E2 given by (x, y) -> (u^2 x, u^3 y) with u^4 a1 = a2, u^6 b1 = b2.
#[derive(Clone, Copy, Debug)]
pub struct CurveIso {
    pub p: u64,
    pub u2: u64,
    pub u3: u64,
}

impl CurveIso {
    pub fn find(e1: Curve, e2: Curve) -> Option<Self> {
        let p = e1.p;
        if e1.j_invariant() != e2.j_invariant() {
            return None;
        }
        if e1.a == 0 || e2.a == 0 || e1.b == 0 || e2.b == 0 {
            return None;
        }
        // u^2 = (b2 * a1) / (a2 * b1) mod p
        let num = mul_mod(e2.b, e1.a, p);
        let den = mul_mod(e2.a, e1.b, p);
        let u2 = mul_mod(num, inv_mod(den, p)?, p);
        let u = sqrt_mod(u2, p)?;
        let u3 = mul_mod(u2, u, p);
        let u4 = mul_mod(u2, u2, p);
        let u6 = mul_mod(u3, u3, p);
        if mul_mod(u4, e1.a, p) == e2.a && mul_mod(u6, e1.b, p) == e2.b {
            Some(Self { p, u2, u3 })
        } else {
            None
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                Point::Affine(mul_mod(self.u2, x, self.p), mul_mod(self.u3, y, self.p))
            }
        }
    }
}

/// Degree-2 Velu isogeny from a rational 2-torsion point (x0, 0).
#[derive(Clone, Copy, Debug)]
pub struct Velu2 {
    pub domain: Curve,
    pub codomain: Curve,
    pub x0: u64,
    pub t: u64,
}

impl Velu2 {
    pub fn from_x0(e: Curve, x0: u64) -> Self {
        let p = e.p;
        let t = add_mod(mul_mod(3 % p, mul_mod(x0, x0, p), p), e.a, p);
        let w = mul_mod(x0, t, p);
        let a2 = sub_mod(e.a, mul_mod(5 % p, t, p), p);
        let b2 = sub_mod(e.b, mul_mod(7 % p, w, p), p);
        Self {
            domain: e,
            codomain: Curve::new(p, a2, b2),
            x0,
            t,
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        let p = self.domain.p;
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if x == self.x0 {
                    return Point::Infinity;
                }
                let dx = sub_mod(x, self.x0, p);
                let dx_inv = inv_mod(dx, p).unwrap();
                let dx_inv2 = mul_mod(dx_inv, dx_inv, p);
                let x_new = add_mod(x, mul_mod(self.t, dx_inv, p), p);
                let y_new = sub_mod(y, mul_mod(mul_mod(self.t, y, p), dx_inv2, p), p);
                Point::Affine(x_new, y_new)
            }
        }
    }
}

/// Degree-3 Velu isogeny from a rational kernel abscissa x0 (root of psi_3(x)).
#[derive(Clone, Copy, Debug)]
pub struct Velu3 {
    pub domain: Curve,
    pub codomain: Curve,
    pub x0: u64,
    pub v: u64,
    pub u: u64,
}

impl Velu3 {
    pub fn from_x0(e: Curve, x0: u64) -> Self {
        let p = e.p;
        let gx = add_mod(mul_mod(3 % p, mul_mod(x0, x0, p), p), e.a, p);
        let v = add_mod(gx, gx, p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x0, x0, p), x0, p), mul_mod(e.a, x0, p), p),
            e.b,
            p,
        );
        let u = mul_mod(4 % p, rhs, p);
        let w = add_mod(u, mul_mod(x0, v, p), p);
        let a2 = sub_mod(e.a, mul_mod(5 % p, v, p), p);
        let b2 = sub_mod(e.b, mul_mod(7 % p, w, p), p);
        Self {
            domain: e,
            codomain: Curve::new(p, a2, b2),
            x0,
            v,
            u,
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        let p = self.domain.p;
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if x == self.x0 {
                    return Point::Infinity;
                }
                let dx = sub_mod(x, self.x0, p);
                let inv = inv_mod(dx, p).unwrap();
                let inv2 = mul_mod(inv, inv, p);
                let inv3 = mul_mod(inv2, inv, p);
                let x_new = add_mod(
                    add_mod(x, mul_mod(self.v, inv, p), p),
                    mul_mod(self.u, inv2, p),
                    p,
                );
                // dX/dx = 1 - v/dx^2 - 2u/dx^3
                let dx_dx = sub_mod(
                    sub_mod(1, mul_mod(self.v, inv2, p), p),
                    mul_mod(add_mod(self.u, self.u, p), inv3, p),
                    p,
                );
                let y_new = mul_mod(y, dx_dx, p);
                Point::Affine(x_new, y_new)
            }
        }
    }
}

/// Exact odd-degree Kohel/Velu isogeny from monic kernel polynomial h(x) = x^2 + s1*x + s0 (degree 5).
#[derive(Clone, Debug)]
pub struct VeluOddPoly {
    pub domain: Curve,
    pub codomain: Curve,
    pub h: PolyFp,
    pub num_x: PolyFp,
    pub den_x: PolyFp,
    pub num_dx: PolyFp,
    pub den_dx: PolyFp,
}

impl VeluOddPoly {
    pub fn from_kernel_quad(e: Curve, h_in: &PolyFp) -> Self {
        let p = e.p;
        let h = h_in.make_monic();
        assert_eq!(h.deg(), 2);
        let s0 = h.c[0];
        let s1 = h.c[1];
        // Power sums of roots of x^2 + s1*x + s0
        let p1 = neg_mod(s1, p);
        let p2 = sub_mod(mul_mod(s1, s1, p), add_mod(s0, s0, p), p);
        let p3 = add_mod(
            neg_mod(mul_mod(mul_mod(s1, s1, p), s1, p), p),
            mul_mod(3 % p, mul_mod(s1, s0, p), p),
            p,
        );
        let n = 2u64;
        let v = add_mod(mul_mod(6 % p, p2, p), mul_mod(2 * n % p, e.a, p), p);
        let w = add_mod(
            add_mod(mul_mod(10 % p, p3, p), mul_mod(6 % p, mul_mod(e.a, p1, p), p), p),
            mul_mod((4 * n) % p, e.b, p),
            p,
        );
        let a2 = sub_mod(e.a, mul_mod(5 % p, v, p), p);
        let b2 = sub_mod(e.b, mul_mod(7 % p, w, p), p);
        let codomain = Curve::new(p, a2, b2);

        let f = PolyFp::new(p, vec![e.b, e.a, 0, 1]);
        let df = f.deriv();
        let dh = h.deriv();
        let ddh = dh.deriv();
        let h2 = h.mul(&h);
        // N(x) = ((2n+1)x - 2*p1)*h^2 - 2*f'*h'*h + 4*f*(h'^2 - h*h'')
        let lin = PolyFp::new(p, vec![neg_mod(add_mod(p1, p1, p), p), (2 * n + 1) % p]);
        let t1 = lin.mul(&h2);
        let t2 = df.mul(&dh).mul(&h).scale(2);
        let t3 = f.mul(&dh.mul(&dh).sub(&h.mul(&ddh))).scale(4);
        let num_x = t1.sub(&t2).add(&t3);
        let den_x = h2;
        // dX/dx = (N'*D - N*D') / D^2
        let num_dx = num_x.deriv().mul(&den_x).sub(&num_x.mul(&den_x.deriv()));
        let den_dx = den_x.mul(&den_x);

        Self {
            domain: e,
            codomain,
            h,
            num_x,
            den_x,
            num_dx,
            den_dx,
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        let p = self.domain.p;
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if self.h.eval(x) == 0 {
                    return Point::Infinity;
                }
                let x_new = mul_mod(
                    self.num_x.eval(x),
                    inv_mod(self.den_x.eval(x), p).unwrap(),
                    p,
                );
                let dx_dx = mul_mod(
                    self.num_dx.eval(x),
                    inv_mod(self.den_dx.eval(x), p).unwrap(),
                    p,
                );
                let y_new = mul_mod(y, dx_dx, p);
                Point::Affine(x_new, y_new)
            }
        }
    }
}

/// 3-division polynomial psi_3(x) = 3x^4 + 6a*x^2 + 12b*x - a^2.
pub fn psi3_poly(e: Curve) -> PolyFp {
    let p = e.p;
    let c0 = neg_mod(mul_mod(e.a, e.a, p), p);
    let c1 = mul_mod(12 % p, e.b, p);
    let c2 = mul_mod(6 % p, e.a, p);
    PolyFp::new(p, vec![c0, c1, c2, 0, 3 % p])
}

/// 5-division polynomial psi_5(x) = 16*(x^3 + a*x + b)^2 * psi4_bar - psi3^3.
pub fn psi5_poly(e: Curve) -> PolyFp {
    let p = e.p;
    let f = PolyFp::new(p, vec![e.b, e.a, 0, 1]);
    let f2 = f.mul(&f);
    let a = e.a;
    let b = e.b;
    let a2 = mul_mod(a, a, p);
    let a3 = mul_mod(a2, a, p);
    let b2 = mul_mod(b, b, p);
    // psi4_bar = 2*(x^6 + 5a x^4 + 20b x^3 - 5a^2 x^2 - 4ab x - 8b^2 - a^3)
    let c0 = neg_mod(add_mod(mul_mod(8 % p, b2, p), a3, p), p);
    let c1 = neg_mod(mul_mod(4 % p, mul_mod(a, b, p), p), p);
    let c2 = neg_mod(mul_mod(5 % p, a2, p), p);
    let c3 = mul_mod(20 % p, b, p);
    let c4 = mul_mod(5 % p, a, p);
    let psi4_bar = PolyFp::new(p, vec![c0, c1, c2, c3, c4, 0, 1]).scale(2);
    let term1 = f2.mul(&psi4_bar).scale(16 % p);
    let psi3 = psi3_poly(e);
    let psi3_3 = psi3.mul(&psi3).mul(&psi3);
    term1.sub(&psi3_3)
}

/// Construct an explicit small-CM non-unit endomorphism phi: E -> E for D in {-7, -8, -11, -19},
/// verify phi(P) = [lambda]P and phi(Q) = [lambda]Q, and return (norm, lambda).
pub fn build_small_cm_endomorphism(
    e: Curve,
    disc: i64,
    n: u64,
    gen: Point,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    let p = e.p;
    let q_indep = e.scalar_mul_affine(rng.range(2, n - 1), gen);
    match disc {
        -7 | -8 => {
            // Find roots of x^3 + a*x + b = 0 over F_p
            let f = PolyFp::new(p, vec![e.b, e.a, 0, 1]);
            let roots = f.roots_fp(rng);
            for &x0 in &roots {
                let v2 = Velu2::from_x0(e, x0);
                if let Some(iso) = CurveIso::find(v2.codomain, e) {
                    let img_p = iso.eval(v2.eval(gen));
                    let img_q = iso.eval(v2.eval(q_indep));
                    assert!(e.is_on_curve(img_p));
                    if let Some(lam) = e.bsgs_dlog(gen, img_p, n) {
                        assert_eq!(e.scalar_mul_affine(lam, q_indep), img_q);
                        // Verify exact minimal polynomial mod N:
                        // D=-7: lam^2 ± lam + 2 ≡ 0 mod N; D=-8: lam^2 + 2 ≡ 0 mod N
                        let lam2 = mul_mod(lam, lam, n);
                        let ok = if disc == -7 {
                            add_mod(sub_mod(lam2, lam, n), 2 % n, n) == 0
                                || add_mod(add_mod(lam2, lam, n), 2 % n, n) == 0
                        } else {
                            add_mod(lam2, 2 % n, n) == 0
                        };
                        if ok {
                            return (2, lam);
                        }
                    }
                }
            }
            panic!("failed to construct degree-2 Velu self-isogeny for D={disc}");
        }
        -11 => {
            let roots = psi3_poly(e).roots_fp(rng);
            for &x0 in &roots {
                let v3 = Velu3::from_x0(e, x0);
                if let Some(iso) = CurveIso::find(v3.codomain, e) {
                    let img_p = iso.eval(v3.eval(gen));
                    let img_q = iso.eval(v3.eval(q_indep));
                    assert!(e.is_on_curve(img_p));
                    if let Some(lam) = e.bsgs_dlog(gen, img_p, n) {
                        assert_eq!(e.scalar_mul_affine(lam, q_indep), img_q);
                        let lam2 = mul_mod(lam, lam, n);
                        let ok = add_mod(sub_mod(lam2, lam, n), 3 % n, n) == 0
                            || add_mod(add_mod(lam2, lam, n), 3 % n, n) == 0;
                        if ok {
                            return (3, lam);
                        }
                    }
                }
            }
            panic!("failed to construct degree-3 Velu self-isogeny for D=-11");
        }
        -19 => {
            let psi5 = psi5_poly(e);
            let mut candidates: Vec<PolyFp> = psi5.irreducible_quad_factors(rng);
            let lin_roots = psi5.roots_fp(rng);
            for i in 0..lin_roots.len() {
                for j in (i + 1)..lin_roots.len() {
                    let r1 = lin_roots[i];
                    let r2 = lin_roots[j];
                    let h = PolyFp::new(
                        p,
                        vec![mul_mod(r1, r2, p), neg_mod(add_mod(r1, r2, p), p), 1],
                    );
                    candidates.push(h);
                }
            }
            for h in &candidates {
                let v5 = VeluOddPoly::from_kernel_quad(e, h);
                if let Some(iso) = CurveIso::find(v5.codomain, e) {
                    let img_p = iso.eval(v5.eval(gen));
                    let img_q = iso.eval(v5.eval(q_indep));
                    assert!(e.is_on_curve(img_p));
                    if let Some(lam) = e.bsgs_dlog(gen, img_p, n) {
                        assert_eq!(e.scalar_mul_affine(lam, q_indep), img_q);
                        let lam2 = mul_mod(lam, lam, n);
                        let ok = add_mod(sub_mod(lam2, lam, n), 5 % n, n) == 0
                            || add_mod(add_mod(lam2, lam, n), 5 % n, n) == 0;
                        if ok {
                            return (5, lam);
                        }
                    }
                }
            }
            panic!("failed to construct degree-5 Kohel/Velu self-isogeny for D=-19");
        }
        _ => panic!("unsupported disc"),
    }
}

/// Walk a depth-0 horizontal 5-isogeny crater starting from E0 until returning to j(E0).
/// For prime-order E(F_p) with (p, t) ≡ (2, 2) or (3, 1) mod 5, Frobenius has eigenvalues {-1, 2 or 3}
/// on E[5], so psi_5(x) has exactly 2 linear roots (forming kernel h_1) and 1 irreducible quadratic
/// factor (kernel h_2), giving the exact two horizontal 5-isogenies on every curve of the crater.
/// Returns `Some((loop_len, lambda_loop))` verified on two independent points P, Q.
pub fn walk_horizontal_5_isogeny_loop(
    e0: Curve,
    n: u64,
    gen: Point,
    max_len: usize,
    rng: &mut SplitMix64,
) -> Option<(usize, u64)> {
    let j0 = e0.j_invariant();
    let q_indep = e0.scalar_mul_affine(rng.range(2, n - 1), gen);

    let mut cur_e = e0;
    let mut cur_p = gen;
    let mut cur_q = q_indep;
    let mut prev_j: Option<u64> = None;

    for step in 1..=max_len {
        let psi5 = psi5_poly(cur_e);
        let lin_roots = psi5.roots_fp(rng);
        let quad_factors = psi5.irreducible_quad_factors(rng);
        if lin_roots.len() != 2 || quad_factors.len() != 1 {
            return None;
        }
        let p = cur_e.p;
        let r1 = lin_roots[0];
        let r2 = lin_roots[1];
        let h1 = PolyFp::new(
            p,
            vec![mul_mod(r1, r2, p), neg_mod(add_mod(r1, r2, p), p), 1],
        );
        let kernels = [h1, quad_factors[0].clone()];

        let mut chosen: Option<VeluOddPoly> = None;
        for h in &kernels {
            let v5 = VeluOddPoly::from_kernel_quad(cur_e, h);
            if !v5.codomain.is_nonsingular() {
                continue;
            }
            let j_next = v5.codomain.j_invariant();
            if step == 1 {
                chosen = Some(v5);
                break;
            }
            if Some(j_next) != prev_j {
                chosen = Some(v5);
                break;
            }
        }
        let v5 = chosen?;
        let next_p = v5.eval(cur_p);
        let next_q = v5.eval(cur_q);
        assert!(v5.codomain.is_on_curve(next_p));
        prev_j = Some(cur_e.j_invariant());
        cur_e = v5.codomain;
        cur_p = next_p;
        cur_q = next_q;

        if cur_e.j_invariant() == j0 && step >= 2 {
            let iso = CurveIso::find(cur_e, e0)?;
            let final_p = iso.eval(cur_p);
            let final_q = iso.eval(cur_q);
            assert!(e0.is_on_curve(final_p));
            assert!(e0.is_on_curve(final_q));
            let lam = e0.bsgs_dlog(gen, final_p, n)?;
            assert_eq!(e0.scalar_mul_affine(lam, q_indep), final_q);
            if lam != 1 && lam != n - 1 {
                return Some((step, lam));
            }
            return None;
        }
    }
    None
}

/// Explicit map from a generic curve E to an a = -3 neighbour model E_{-3}
/// (either degree-1 isomorphism or degree-3 Velu isogeny + isomorphism).
#[derive(Clone, Copy, Debug)]
pub enum Am3Map {
    Iso {
        iso: CurveIso,
        target: Curve,
    },
    Velu3Iso {
        v3: Velu3,
        iso: CurveIso,
        target: Curve,
    },
}

impl Am3Map {
    pub fn target_curve(&self) -> Curve {
        match *self {
            Am3Map::Iso { target, .. } | Am3Map::Velu3Iso { target, .. } => target,
        }
    }

    pub fn degree(&self) -> u64 {
        match *self {
            Am3Map::Iso { .. } => 1,
            Am3Map::Velu3Iso { .. } => 3,
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        match *self {
            Am3Map::Iso { iso, .. } => iso.eval(pt),
            Am3Map::Velu3Iso { v3, iso, .. } => iso.eval(v3.eval(pt)),
        }
    }

    /// Cost of transporting one point (in field multiplications/squarings).
    pub fn transport_ms_per_point(&self) -> u64 {
        match *self {
            Am3Map::Iso { .. } => 2,      // u2*x, u3*y
            Am3Map::Velu3Iso { .. } => 14, // 1 inv (~6M equiv) + Velu3 + iso
        }
    }
}

/// Try to find an explicit isomorphism E -> E_{-3} over F_p.
pub fn try_iso_to_am3(e: Curve) -> Option<Am3Map> {
    let p = e.p;
    if e.a == 0 {
        return None;
    }
    let ratio = mul_mod(p - 3, inv_mod(e.a, p)?, p);
    let u = fourth_root_mod(ratio, p)?;
    let u2 = mul_mod(u, u, p);
    let u3 = mul_mod(u2, u, p);
    let u4 = mul_mod(u2, u2, p);
    let u6 = mul_mod(u3, u3, p);
    let a_new = mul_mod(u4, e.a, p);
    if a_new != p - 3 {
        return None;
    }
    let b_new = mul_mod(u6, e.b, p);
    let target = Curve::new(p, a_new, b_new);
    Some(Am3Map::Iso {
        iso: CurveIso { p, u2, u3 },
        target,
    })
}

/// Find an explicit degree-1 or degree-3 map psi: E -> E_{-3} (preferring degree 3 when E is not
/// directly isomorphic to an a = -3 model, so we cover genuine isogenous a = -3 neighbours).
pub fn find_am3_neighbour(e: Curve, rng: &mut SplitMix64) -> Option<Am3Map> {
    if let Some(m) = try_iso_to_am3(e) {
        return Some(m);
    }
    let roots = psi3_poly(e).roots_fp(rng);
    for &x0 in &roots {
        let v3 = Velu3::from_x0(e, x0);
        if !v3.codomain.is_nonsingular() {
            continue;
        }
        if let Some(Am3Map::Iso { iso, target }) = try_iso_to_am3(v3.codomain) {
            return Some(Am3Map::Velu3Iso { v3, iso, target });
        }
    }
    None
}
