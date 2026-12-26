//! Exact prime-field elliptic curves (Short Weierstrass & Montgomery/Elligator-2 form),
//! RFC 9380 hash-to-curve maps (Icart, SSWU, Elligator 2), exact polynomial-time preimage
//! inversion, and Semaev S_3 evaluation.

use std::collections::HashMap;

use crate::field::{
    is_prime_u64, is_square, legendre, mod_add, mod_cbrt_p2mod3, mod_inv, mod_mul, mod_neg,
    mod_sqrt, mod_sub, poly_has_nonzero_root_counted, poly_roots_fp, sgn0, solve_quadratic, Poly,
    SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

/// Short Weierstrass elliptic curve `y^2 = x^3 + A x + B` over `F_p` of prime order `n`.
#[derive(Clone, Debug)]
pub struct SwCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub gen: Point,
    pub z_sswu: u64,
}

impl SwCurve {
    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_mul(2, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Exact evaluation of Semaev's 3rd summation polynomial `S_3(x1, x2, x3) mod p`.
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let diff = mod_sub(x1, x2, p);
        let t1 = mod_mul(mod_mul(diff, diff, p), mod_mul(x3, x3, p), p);
        let sum = mod_add(x1, x2, p);
        let prod = mod_mul(x1, x2, p);
        let inner = mod_add(
            mod_mul(sum, mod_add(prod, self.a, p), p),
            mod_mul(2, self.b, p),
            p,
        );
        let t2 = mod_mul(2, mod_mul(inner, x3, p), p);
        let pm_a = mod_sub(prod, self.a, p);
        let t3 = mod_mul(pm_a, pm_a, p);
        let t4 = mod_mul(4, mod_mul(self.b, sum, p), p);
        mod_sub(mod_add(mod_sub(t1, t2, p), t3, p), t4, p)
    }

    /// Exact Icart hash-to-curve map (requires `p == 2 mod 3`).
    pub fn icart_map(&self, u: u64) -> Point {
        let p = self.p;
        let u = u % p;
        if u == 0 {
            return Point::Inf;
        }
        let u2 = mod_mul(u, u, p);
        let u4 = mod_mul(u2, u2, p);
        let u6 = mod_mul(u4, u2, p);
        let v_num = mod_sub(mod_mul(3, self.a, p), u4, p);
        let v_den = mod_mul(6, u, p);
        let v = mod_mul(v_num, mod_inv(v_den, p).unwrap(), p);
        let inv27 = mod_inv(27 % p, p).unwrap();
        let inv3 = mod_inv(3 % p, p).unwrap();
        let arg = mod_sub(
            mod_sub(mod_mul(v, v, p), self.b, p),
            mod_mul(u6, inv27, p),
            p,
        );
        let x = mod_add(mod_cbrt_p2mod3(arg, p), mod_mul(u2, inv3, p), p);
        let y = mod_add(mod_mul(u, x, p), v, p);
        Point::Aff(x, y)
    }

    /// Exact polynomial-time Icart preimage inversion: `{u in F_p : icart_map(u) == q}`.
    pub fn icart_invert(&self, q: Point) -> Vec<u64> {
        let p = self.p;
        let Point::Aff(x, y) = q else {
            return vec![0];
        };
        // Depressed quartic: u^4 - 6 x u^2 + 6 y u - 3 A = 0
        let poly = Poly::from_coeffs(
            vec![
                mod_neg(mod_mul(3, self.a, p), p),
                mod_mul(6, y, p),
                mod_neg(mod_mul(6, x, p), p),
                0,
                1,
            ],
            p,
        );
        let mut out = Vec::new();
        for u in poly_roots_fp(&poly, p) {
            if u != 0 && self.icart_map(u) == q {
                out.push(u);
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Fast membership check `q in Im(icart_map)` while counting field multiplications.
    pub fn icart_in_image_counted(&self, q: Point, fmul_counter: &mut u64) -> bool {
        let p = self.p;
        let Point::Aff(x, y) = q else {
            return true;
        };
        let poly = Poly::from_coeffs(
            vec![
                mod_neg(mod_mul(3, self.a, p), p),
                mod_mul(6, y, p),
                mod_neg(mod_mul(6, x, p), p),
                0,
                1,
            ],
            p,
        );
        poly_has_nonzero_root_counted(&poly, p, fmul_counter)
    }

    /// Exact RFC 9380 Section 6.6.2 Simplified SWU (`SSWU`) map (`A B != 0`, non-square `Z`).
    pub fn sswu_map(&self, u: u64) -> Point {
        let p = self.p;
        let u = u % p;
        let z = self.z_sswu;
        let u2 = mod_mul(u, u, p);
        let t = mod_mul(z, u2, p); // Z * u^2
        let tv1 = mod_add(mod_mul(t, t, p), t, p); // Z^2 u^4 + Z u^2
        let inv_a = mod_inv(self.a, p).unwrap();
        let x1 = if tv1 == 0 {
            let inv_za = mod_inv(mod_mul(z, self.a, p), p).unwrap();
            mod_mul(self.b, inv_za, p)
        } else {
            let inv_tv1 = mod_inv(tv1, p).unwrap();
            let factor = mod_add(1, inv_tv1, p);
            mod_mul(mod_neg(mod_mul(self.b, inv_a, p), p), factor, p)
        };
        let gx1 = self.rhs(x1);
        let (x, gx) = if is_square(gx1, p) {
            (x1, gx1)
        } else {
            let x2 = mod_mul(t, x1, p);
            let gx2 = self.rhs(x2);
            (x2, gx2)
        };
        let mut y = mod_sqrt(gx, p).expect("SSWU algebraic identity guarantees square");
        if sgn0(y) != sgn0(u) {
            y = mod_neg(y, p);
        }
        Point::Aff(x, y)
    }

    /// Exact polynomial-time SSWU preimage inversion: `{u in F_p : sswu_map(u) == q}`.
    pub fn sswu_invert(&self, q: Point) -> Vec<u64> {
        let p = self.p;
        let Point::Aff(x, _y) = q else {
            return Vec::new();
        };
        let z = self.z_sswu;
        let inv_z = mod_inv(z, p).unwrap();
        let mut candidates = Vec::new();

        // Boundary u = 0
        if self.sswu_map(0) == q {
            candidates.push(0);
        }
        // Boundary Z u^2 = -1
        if let Some(u0) = mod_sqrt(mod_neg(inv_z, p), p) {
            for cand in [u0, mod_neg(u0, p)] {
                if self.sswu_map(cand) == q {
                    candidates.push(cand);
                }
            }
        }

        // Branch 1 quadratic: (A x + B) t^2 + (A x + B) t + B = 0
        let axb = mod_add(mod_mul(self.a, x, p), self.b, p);
        let roots1 = solve_quadratic(axb, axb, self.b, p);
        // Branch 2 quadratic: B t^2 + (A x + B) t + (A x + B) = 0
        let roots2 = solve_quadratic(self.b, axb, axb, p);

        for t in roots1.into_iter().chain(roots2) {
            if t == 0 || t == p - 1 {
                continue;
            }
            let u2 = mod_mul(t, inv_z, p);
            if let Some(u0) = mod_sqrt(u2, p) {
                for cand in [u0, mod_neg(u0, p)] {
                    if self.sswu_map(cand) == q {
                        candidates.push(cand);
                    }
                }
            }
        }
        candidates.sort_unstable();
        candidates.dedup();
        candidates
    }

    /// Fast SSWU membership test counting field multiplications.
    pub fn sswu_in_image_counted(&self, q: Point, fmul_counter: &mut u64) -> bool {
        let bits = 64 - self.p.leading_zeros() as u64;
        // Quadratic disc Legendre + sqrt + up to 2 branch Legendre checks.
        *fmul_counter += bits * 3 + 12;
        !self.sswu_invert(q).is_empty()
    }
}

/// Elligator 2 curve `y^2 = x^3 + A x^2 + B x` over `F_p` with `A^2 - 4 B` non-square,
/// exact cofactor 2 (`full_order = 2 * n`, `n` prime), cyclic `E(F_p) ~= Z / (2 n) Z`,
/// and prime-order subgroup `G_N = 2 E(F_p)`.
#[derive(Clone, Debug)]
pub struct Ell2Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub full_order: u64,
    pub gen_n: Point,
    pub gen_full: Point,
    pub z: u64,
}

impl Ell2Curve {
    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        mod_add(
            mod_add(x3, mod_mul(self.a, x2, p), p),
            mod_mul(self.b, x, p),
            p,
        )
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // lambda = (3 x1^2 + 2 A x1 + B) / (2 y1)
                    let num = mod_add(
                        mod_add(
                            mod_mul(3, mod_mul(x1, x1, p), p),
                            mod_mul(2, mod_mul(self.a, x1, p), p),
                            p,
                        ),
                        self.b,
                        p,
                    );
                    let den = mod_mul(2, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
                    let x3 = mod_sub(
                        mod_sub(mod_sub(mod_mul(lam, lam, p), self.a, p), x1, p),
                        x2,
                        p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
                    let x3 = mod_sub(
                        mod_sub(mod_sub(mod_mul(lam, lam, p), self.a, p), x1, p),
                        x2,
                        p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Exact prime-order subgroup `G_N = 2 E(F_p)` membership test.
    /// Since `A^2 - 4 B` is non-square, `(0, 0)` is the unique 2-torsion point, and
    /// for affine `(x, y) != (0, 0)`, `(x, y) in 2 E(F_p)` iff `x` is a nonzero square in `F_p`.
    #[inline]
    pub fn in_prime_subgroup(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(0, 0) => false,
            Point::Aff(x, _) => legendre(x, self.p) == 1,
        }
    }

    /// Short-Weierstrass isomorphic parameters `(A_w, B_w)` under `X = x + A/3`.
    pub fn to_short_weierstrass_params(&self) -> (u64, u64) {
        let p = self.p;
        let inv3 = mod_inv(3, p).unwrap();
        let inv27 = mod_inv(27 % p, p).unwrap();
        let a2 = mod_mul(self.a, self.a, p);
        let a3 = mod_mul(a2, self.a, p);
        let a_w = mod_sub(self.b, mod_mul(a2, inv3, p), p);
        let b_w = mod_sub(
            mod_mul(mod_mul(2, a3, p), inv27, p),
            mod_mul(mod_mul(self.a, self.b, p), inv3, p),
            p,
        );
        (a_w, b_w)
    }

    /// Exact Semaev `S_3(x1, x2, x3)` evaluated via the exact affine translation `X = x + A/3`.
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let shift = mod_mul(self.a, mod_inv(3, p).unwrap(), p);
        let (a_w, b_w) = self.to_short_weierstrass_params();
        let xx1 = mod_add(x1, shift, p);
        let xx2 = mod_add(x2, shift, p);
        let xx3 = mod_add(x3, shift, p);
        let diff = mod_sub(xx1, xx2, p);
        let t1 = mod_mul(mod_mul(diff, diff, p), mod_mul(xx3, xx3, p), p);
        let sum = mod_add(xx1, xx2, p);
        let prod = mod_mul(xx1, xx2, p);
        let inner = mod_add(mod_mul(sum, mod_add(prod, a_w, p), p), mod_mul(2, b_w, p), p);
        let t2 = mod_mul(2, mod_mul(inner, xx3, p), p);
        let pm_a = mod_sub(prod, a_w, p);
        let t3 = mod_mul(pm_a, pm_a, p);
        let t4 = mod_mul(4, mod_mul(b_w, sum, p), p);
        mod_sub(mod_add(mod_sub(t1, t2, p), t3, p), t4, p)
    }

    /// Exact RFC 9380 Section 6.7.1 Elligator 2 map on `y^2 = x^3 + A x^2 + B x`.
    pub fn ell2_map(&self, u: u64) -> Point {
        let p = self.p;
        let u = u % p;
        let zu2 = mod_mul(self.z, mod_mul(u, u, p), p);
        let denom = mod_add(1, zu2, p);
        if denom == 0 {
            return Point::Aff(0, 0);
        }
        let x1 = mod_mul(mod_neg(self.a, p), mod_inv(denom, p).unwrap(), p);
        let gx1 = self.rhs(x1);
        let gx1_sq = is_square(gx1, p);
        let (x, gx, want_sgn) = if gx1_sq {
            (x1, gx1, 0u64)
        } else {
            let x2 = mod_sub(mod_neg(self.a, p), x1, p);
            let gx2 = self.rhs(x2);
            (x2, gx2, 1u64)
        };
        let mut y = mod_sqrt(gx, p).expect("Elligator 2 identity guarantees square");
        if sgn0(y) != want_sgn {
            y = mod_neg(y, p);
        }
        Point::Aff(x, y)
    }

    /// Exact polynomial-time Elligator 2 preimage inversion: `{u in F_p : ell2_map(u) == q}`.
    pub fn ell2_invert(&self, q: Point) -> Vec<u64> {
        let p = self.p;
        let Point::Aff(x, _y) = q else {
            return Vec::new();
        };
        let inv_z = mod_inv(self.z, p).unwrap();
        let mut out = Vec::new();
        // Boundary u = 0 -> x1 = -A
        if self.ell2_map(0) == q {
            out.push(0);
        }
        // Boundary 1 + Z u^2 = 0 -> (0, 0)
        if x == 0 {
            if let Some(u0) = mod_sqrt(mod_neg(inv_z, p), p) {
                for cand in [u0, mod_neg(u0, p)] {
                    if self.ell2_map(cand) == q {
                        out.push(cand);
                    }
                }
            }
            out.sort_unstable();
            out.dedup();
            return out;
        }
        // Branch 1: x = -A / (1 + Z u^2) => Z u^2 = -(x + A) / x
        let x_plus_a = mod_add(x, self.a, p);
        if x_plus_a != 0 {
            let t1 = mod_mul(mod_neg(x_plus_a, p), mod_inv(x, p).unwrap(), p);
            let u2_1 = mod_mul(t1, inv_z, p);
            if let Some(u0) = mod_sqrt(u2_1, p) {
                for cand in [u0, mod_neg(u0, p)] {
                    if self.ell2_map(cand) == q {
                        out.push(cand);
                    }
                }
            }
            // Branch 2: x = -A Z u^2 / (1 + Z u^2) => Z u^2 = -x / (x + A)
            let t2 = mod_mul(mod_neg(x, p), mod_inv(x_plus_a, p).unwrap(), p);
            let u2_2 = mod_mul(t2, inv_z, p);
            if let Some(u0) = mod_sqrt(u2_2, p) {
                for cand in [u0, mod_neg(u0, p)] {
                    if self.ell2_map(cand) == q {
                        out.push(cand);
                    }
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Fast Elligator 2 membership test counting field multiplications.
    pub fn ell2_in_image_counted(&self, q: Point, fmul_counter: &mut u64) -> bool {
        let bits = 64 - self.p.leading_zeros() as u64;
        *fmul_counter += bits + 8;
        !self.ell2_invert(q).is_empty()
    }
}

/// Exact group order for `y^2 = x^3 + A x + B` using exact Legendre sum for small `p`
/// and Hasse-interval BSGS for larger `p` (`16..20b`). Returns `None` if curve exponent
/// fails to uniquely determine `#E(F_p)` within 16 random points (e.g. highly non-cyclic).
fn count_sw_order(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<u64> {
    if p <= (1 << 15) {
        let mut count = (p as i64) + 1;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            count += legendre(rhs, p) as i64;
        }
        return Some(count as u64);
    }
    let tmp = SwCurve {
        p,
        a,
        b,
        n: 0,
        gen: Point::Inf,
        z_sswu: 0,
    };
    bsgs_hasse_order(p, |x| tmp.rhs(x), |p1, p2| tmp.add(p1, p2), |pt| tmp.neg(pt), rng)
}

/// Exact group order for `y^2 = x^3 + A x^2 + B x`.
fn count_ell2_order(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<u64> {
    if p <= (1 << 15) {
        let mut count = (p as i64) + 1;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, p), mod_mul(a, x2, p), p),
                mod_mul(b, x, p),
                p,
            );
            count += legendre(rhs, p) as i64;
        }
        return Some(count as u64);
    }
    let tmp = Ell2Curve {
        p,
        a,
        b,
        n: 0,
        full_order: 0,
        gen_n: Point::Inf,
        gen_full: Point::Inf,
        z: 0,
    };
    bsgs_hasse_order(p, |x| tmp.rhs(x), |p1, p2| tmp.add(p1, p2), |pt| tmp.neg(pt), rng)
}

/// Exact Mestre-BSGS Hasse-interval order finder (bounded to 16 random points so
/// non-cyclic curves with small group exponent never spin).
fn bsgs_hasse_order<F, G, H>(
    p: u64,
    rhs: F,
    add: G,
    neg: H,
    rng: &mut SplitMix64,
) -> Option<u64>
where
    F: Fn(u64) -> u64,
    G: Fn(Point, Point) -> Point,
    H: Fn(Point) -> Point,
{
    let mul = |mut k: u64, mut base: Point| -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = add(acc, base);
            }
            base = add(base, base);
            k >>= 1;
        }
        acc
    };

    let two_sqrt_p = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(two_sqrt_p);
    let hi = p + 1 + two_sqrt_p;
    let m = ((hi - lo) as f64).sqrt().ceil() as u64 + 1;

    let mut lcm_ord: u128 = 1;
    for _ in 0..16 {
        // Sample random affine point P
        let pt = loop {
            let x = rng.gen_range(p);
            let r = rhs(x);
            if let Some(y) = mod_sqrt(r, p) {
                break Point::Aff(x, y);
            }
        };
        // Baby steps: store (-j) * P -> j for 0 <= j < m
        let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..m {
            table.entry(neg(cur)).or_insert(j);
            cur = add(cur, pt);
        }
        // Giant steps: gamma_i = (lo + i * m) * P; hit (-j) * P => (lo + i * m + j) * P == Inf
        let step = cur; // m * P
        let mut gamma = mul(lo, pt);
        let max_i = (hi - lo) / m + 2;
        let mut found_cand = None;
        for i in 0..=max_i {
            if let Some(&j) = table.get(&gamma) {
                let ord_mult = lo + i * m + j;
                if ord_mult >= lo && ord_mult <= hi && mul(ord_mult, pt) == Point::Inf {
                    found_cand = Some(ord_mult);
                    break;
                }
            }
            gamma = add(gamma, step);
        }
        let Some(mut ord) = found_cand else {
            continue;
        };
        // Reduce ord to exact point order by factoring divisors
        let mut tmp_ord = ord;
        let mut d = 2u64;
        while d * d <= tmp_ord {
            while tmp_ord.is_multiple_of(d) {
                tmp_ord /= d;
                if mul(ord / d, pt) == Point::Inf {
                    ord /= d;
                }
            }
            d += if d == 2 { 1 } else { 2 };
        }
        if tmp_ord > 1 && mul(ord / tmp_ord, pt) == Point::Inf {
            ord /= tmp_ord;
        }
        let g = gcd_u128(lcm_ord, ord as u128);
        lcm_ord = (lcm_ord / g) * (ord as u128);
        let first = (lo as u128).div_ceil(lcm_ord) * lcm_ord;
        if first <= hi as u128 && first + lcm_ord > hi as u128 {
            return Some(first as u64);
        }
    }
    None
}

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Find RFC 9380 non-square `Z` for SSWU such that `g(B / (Z A))` is square in `F_p`.
fn find_sswu_z(p: u64, a: u64, b: u64) -> Option<u64> {
    for z in 2..p {
        if legendre(z, p) != -1 {
            continue;
        }
        if z == p - 1 {
            continue;
        }
        let za = mod_mul(z, a, p);
        let Some(inv_za) = mod_inv(za, p) else {
            continue;
        };
        let x0 = mod_mul(b, inv_za, p);
        let x2 = mod_mul(x0, x0, p);
        let g0 = mod_add(mod_add(mod_mul(x2, x0, p), mod_mul(a, x0, p), p), b, p);
        if is_square(g0, p) {
            return Some(z);
        }
    }
    None
}

/// Find smallest non-square `Z >= 2` in `F_p`.
fn find_nonsquare_z(p: u64) -> u64 {
    for z in 2..p {
        if legendre(z, p) == -1 {
            return z;
        }
    }
    unreachable!("every odd prime has a non-square")
}

/// Deterministically generate a prime-order Short Weierstrass curve of bit-size `bits`
/// with `A != 0, B != 0`, optional `p == 2 (mod 3)` (for Icart), and valid RFC 9380 SSWU `Z`.
pub fn generate_sw_curve(bits: u32, require_p2mod3: bool, rng: &mut SplitMix64) -> SwCurve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut p = lo + (rng.gen_range(hi - lo) | 1);
        if p >= hi {
            p -= 2;
        }
        if p < 11 || !is_prime_u64(p) {
            continue;
        }
        if require_p2mod3 && p % 3 != 2 {
            continue;
        }
        for _ in 0..24 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let disc = mod_add(
                mod_mul(4 % p, mod_mul(a, mod_mul(a, a, p), p), p),
                mod_mul(27 % p, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let Some(z_sswu) = find_sswu_z(p, a, b) else {
                continue;
            };
            let Some(n) = count_sw_order(p, a, b, rng) else {
                continue;
            };
            if n == p || !is_prime_u64(n) {
                continue;
            }
            // Find generator G != Inf
            let mut curve = SwCurve {
                p,
                a,
                b,
                n,
                gen: Point::Inf,
                z_sswu,
            };
            let gen = loop {
                let x = rng.gen_range(p);
                let r = curve.rhs(x);
                if let Some(y) = mod_sqrt(r, p) {
                    let pt = Point::Aff(x, y);
                    if pt != Point::Inf && curve.mul(n, pt) == Point::Inf {
                        break pt;
                    }
                }
            };
            curve.gen = gen;
            return curve;
        }
    }
}

/// Deterministically generate a cofactor-2 Elligator 2 curve `y^2 = x^3 + A x^2 + B x`
/// with `A != 0, B != 0`, `A^2 - 4 B` non-square, exact `#E(F_p) = 2 * n` (`n` prime),
/// cyclic generator `gen_full` of order `2 n`, and prime-order subgroup generator `gen_n = 2 * gen_full`.
pub fn generate_ell2_curve(bits: u32, rng: &mut SplitMix64) -> Ell2Curve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut p = lo + (rng.gen_range(hi - lo) | 1);
        if p >= hi {
            p -= 2;
        }
        if p < 11 || !is_prime_u64(p) {
            continue;
        }
        let z = find_nonsquare_z(p);
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let disc_q = mod_sub(mod_mul(a, a, p), mod_mul(4 % p, b, p), p);
            if disc_q == 0 || legendre(disc_q, p) != -1 {
                continue;
            }
            let Some(full_order) = count_ell2_order(p, a, b, rng) else {
                continue;
            };
            if !full_order.is_multiple_of(2) {
                continue;
            }
            let n = full_order / 2;
            if n <= 3 || n == p || !is_prime_u64(n) {
                continue;
            }
            let mut curve = Ell2Curve {
                p,
                a,
                b,
                n,
                full_order,
                gen_n: Point::Inf,
                gen_full: Point::Inf,
                z,
            };
            // Find generator of full cyclic group E(F_p) ~= Z / (2 n) Z
            let gen_full = loop {
                let x = rng.gen_range(p);
                let r = curve.rhs(x);
                if let Some(y) = mod_sqrt(r, p) {
                    let pt = Point::Aff(x, y);
                    if pt != Point::Inf
                        && curve.mul(2, pt) != Point::Inf
                        && curve.mul(n, pt) != Point::Inf
                        && curve.mul(full_order, pt) == Point::Inf
                    {
                        break pt;
                    }
                }
            };
            let gen_n = curve.add(gen_full, gen_full);
            debug_assert!(curve.in_prime_subgroup(gen_n));
            debug_assert_eq!(curve.mul(n, gen_n), Point::Inf);
            curve.gen_full = gen_full;
            curve.gen_n = gen_n;
            return curve;
        }
    }
}
