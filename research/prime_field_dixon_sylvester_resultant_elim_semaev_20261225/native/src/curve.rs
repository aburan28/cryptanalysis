#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::arith::{
    add_mod, inv_mod, is_prime, mul_mod, neg_mod, sqrt_mod, sub_mod, OpCounter, SplitMix64,
};
use crate::poly::{BiPoly, Poly};
use crate::resultant::sylvester_det_fixed_deg;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

/// Short-Weierstrass elliptic curve `E(F_p): y^2 = x^3 + a*x + b` with prime order `order`.
#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl Curve {
    pub fn is_smooth(a: u64, b: u64, p: u64) -> bool {
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
        disc != 0
    }

    pub fn on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = inv_mod(den, p).expect("2*y1 != 0");
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(mul_mod(lam, lam, p), add_mod(x1, x1, p), p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = inv_mod(den, p).expect("x2 != x1");
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Generate a deterministic strictly prime-order (`h = 1`) curve over prime `p`.
    /// Uses an exact O(p) quadratic-residue lookup table for Legendre evaluation.
    pub fn find_prime_order_curve(p: u64, rng: &mut SplitMix64) -> Self {
        let mut qr_tbl = vec![-1i8; p as usize];
        qr_tbl[0] = 0;
        let half = (p - 1) / 2;
        for x in 1..=half {
            let sq = ((x * x) % p) as usize;
            qr_tbl[sq] = 1;
        }
        loop {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Self::is_smooth(a, b, p) {
                continue;
            }
            let mut acc: i64 = (p as i64) + 1;
            for x in 0..p {
                let x2 = (x * x) % p;
                let x3 = (x2 * x) % p;
                let rhs = (x3 + (a * x) % p + b) % p;
                acc += qr_tbl[rhs as usize] as i64;
            }
            let order = acc as u64;
            if order != p && is_prime(order) {
                // Find a generator (any non-identity point has prime order).
                let mut gen = Point::Inf;
                for _ in 0..200 {
                    let x = rng.gen_range(p);
                    let x2 = mul_mod(x, x, p);
                    let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
                    if let Some(y) = sqrt_mod(rhs, p) {
                        if y != 0 {
                            gen = Point::Affine(x, y);
                            break;
                        }
                    }
                }
                if gen != Point::Inf {
                    let c = Self { p, a, b, order, gen };
                    debug_assert!(c.on_curve(gen));
                    debug_assert_eq!(c.scalar_mul(order, gen), Point::Inf);
                    return c;
                }
            }
        }
    }

    /// Exact Semaev `S_3(x1, x2, x3)` evaluated at field elements `(x1, x2, x3)`.
    /// Formula: `(x1 - x2)^2 x3^2 - 2((x1 + x2)(x1 x2 + A) + 2B) x3 + ((x1 x2 - A)^2 - 4B(x1 + x2))`.
    pub fn s3_eval(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let diff = sub_mod(x1, x2, p);
        let c2 = mul_mod(diff, diff, p);
        let sum = add_mod(x1, x2, p);
        let prod = mul_mod(x1, x2, p);
        let inner = add_mod(mul_mod(sum, add_mod(prod, self.a, p), p), mul_mod(2, self.b, p), p);
        let c1 = neg_mod(mul_mod(2, inner, p), p);
        let pa = sub_mod(prod, self.a, p);
        let c0 = sub_mod(mul_mod(pa, pa, p), mul_mod(mul_mod(4, self.b, p), sum, p), p);
        let t2 = mul_mod(c2, mul_mod(x3, x3, p), p);
        let t1 = mul_mod(c1, x3, p);
        add_mod(add_mod(t2, t1, p), c0, p)
    }

    /// Univariate polynomial `S_3(x1, x2, t)` in variable `t` (`Poly` of degree <= 2).
    pub fn s3_poly_in_t(&self, x1: u64, x2: u64) -> Poly {
        let p = self.p;
        let diff = sub_mod(x1, x2, p);
        let c2 = mul_mod(diff, diff, p);
        let sum = add_mod(x1, x2, p);
        let prod = mul_mod(x1, x2, p);
        let inner = add_mod(mul_mod(sum, add_mod(prod, self.a, p), p), mul_mod(2, self.b, p), p);
        let c1 = neg_mod(mul_mod(2, inner, p), p);
        let pa = sub_mod(prod, self.a, p);
        let c0 = sub_mod(mul_mod(pa, pa, p), mul_mod(mul_mod(4, self.b, p), sum, p), p);
        Poly::new(vec![c0, c1, c2], p)
    }

    /// Bivariate polynomial `f(x, y) = S_3(y, x, x_fixed)` where `y` is the variable to eliminate
    /// and `x` is the surviving variable (symmetry of `S_3` makes `S_3(y, x, x_fixed) = S_3(x, y, x_fixed)`).
    pub fn s3_bipoly_fixed(&self, x_fixed: u64) -> BiPoly {
        let p = self.p;
        let q = x_fixed % p;
        let q2 = mul_mod(q, q, p);
        let two = 2 % p;
        let four = 4 % p;
        let a = self.a;
        let b = self.b;

        // S_3(x, y, q) = (x - q)^2 y^2 - 2((x + q)(x q + A) + 2B) y + ((x q - A)^2 - 4B(x + q))
        // y^2 coeff: x^2 - 2q x + q^2
        let cy2 = Poly::new(vec![q2, neg_mod(mul_mod(two, q, p), p), 1], p);

        // y^1 coeff: -2 * (q x^2 + (q^2 + A) x + (A q + 2B))
        let y1_c2 = neg_mod(mul_mod(two, q, p), p);
        let y1_c1 = neg_mod(mul_mod(two, add_mod(q2, a, p), p), p);
        let y1_c0 = neg_mod(
            mul_mod(two, add_mod(mul_mod(a, q, p), mul_mod(two, b, p), p), p),
            p,
        );
        let cy1 = Poly::new(vec![y1_c0, y1_c1, y1_c2], p);

        // y^0 coeff: (q x - A)^2 - 4B(x + q) = q^2 x^2 - (2 A q + 4B) x + (A^2 - 4 B q)
        let y0_c2 = q2;
        let y0_c1 = neg_mod(
            add_mod(mul_mod(two, mul_mod(a, q, p), p), mul_mod(four, b, p), p),
            p,
        );
        let y0_c0 = sub_mod(mul_mod(a, a, p), mul_mod(four, mul_mod(b, q, p), p), p);
        let cy0 = Poly::new(vec![y0_c0, y0_c1, y0_c2], p);

        BiPoly::new(vec![cy0, cy1, cy2], p)
    }

    /// Bivariate polynomial `f(x, t) = S_3(x, x, t)` (degree 4 in `x`, degree 1 in `t`),
    /// vanishing iff `t = x([2]P)` where `x = x(P)`.
    pub fn s3_double_bipoly(&self) -> BiPoly {
        let p = self.p;
        let a = self.a;
        let b = self.b;
        // S_3(x, x, t) = -4(x^3 + a x + b) t + (x^4 - 2 a x^2 - 8 b x + a^2)
        let ct1 = Poly::new(
            vec![
                neg_mod(mul_mod(4, b, p), p),
                neg_mod(mul_mod(4, a, p), p),
                0,
                neg_mod(4 % p, p),
            ],
            p,
        );
        let ct0 = Poly::new(
            vec![
                mul_mod(a, a, p),
                neg_mod(mul_mod(8, b, p), p),
                neg_mod(mul_mod(2, a, p), p),
                0,
                1,
            ],
            p,
        );
        BiPoly::new(vec![ct0, ct1], p)
    }

    /// Exact Semaev `S_4(x1, x2, x3, x4) = Res_t(S_3(x1, x2, t), S_3(x3, x4, t))`
    /// evaluated via the explicit 4x4 Sylvester determinant.
    pub fn s4_eval_sylvester(&self, x1: u64, x2: u64, x3: u64, x4: u64, ops: &mut OpCounter) -> u64 {
        let p1 = self.s3_poly_in_t(x1, x2);
        let p2 = self.s3_poly_in_t(x3, x4);
        sylvester_det_fixed_deg(&p1, 2, &p2, 2, self.p, ops)
    }

    /// Closed-form 4x4 Sylvester resultant of two quadratics `A1 t^2 + B1 t + C1` and
    /// `A2 t^2 + B2 t + C2`: `(A1 C2 - A2 C1)^2 - (A1 B2 - A2 B1)(B1 C2 - B2 C1)`.
    pub fn s4_eval_formula(&self, x1: u64, x2: u64, x3: u64, x4: u64) -> u64 {
        let p = self.p;
        let p1 = self.s3_poly_in_t(x1, x2);
        let p2 = self.s3_poly_in_t(x3, x4);
        let (c1, b1, a1) = (p1.coeff(0), p1.coeff(1), p1.coeff(2));
        let (c2, b2, a2) = (p2.coeff(0), p2.coeff(1), p2.coeff(2));
        let t_ac = sub_mod(mul_mod(a1, c2, p), mul_mod(a2, c1, p), p);
        let t_ab = sub_mod(mul_mod(a1, b2, p), mul_mod(a2, b1, p), p);
        let t_bc = sub_mod(mul_mod(b1, c2, p), mul_mod(b2, c1, p), p);
        sub_mod(mul_mod(t_ac, t_ac, p), mul_mod(t_ab, t_bc, p), p)
    }

    /// Exact univariate polynomial `S_4(x1, x2, x3, x) in F_p[x]` (degree <= 4) via 4x4 Sylvester
    /// evaluation-interpolation at 5 points.
    pub fn s4_poly_in_x4(&self, x1: u64, x2: u64, x3: u64, ops: &mut OpCounter) -> Poly {
        let mut xs = Vec::with_capacity(5);
        let mut ys = Vec::with_capacity(5);
        for i in 0..5u64 {
            xs.push(i);
            ys.push(self.s4_eval_sylvester(x1, x2, x3, i, ops));
        }
        Poly::interpolate(&xs, &ys, self.p, ops)
    }
}

/// Canonical representative under negation `P ~ -P` (`y <= p - y`).
#[inline]
pub fn canon_point(pt: Point, p: u64) -> (Point, bool) {
    match pt {
        Point::Inf => (Point::Inf, false),
        Point::Affine(x, y) => {
            let ny = neg_mod(y, p);
            if y <= ny {
                (Point::Affine(x, y), false)
            } else {
                (Point::Affine(x, ny), true)
            }
        }
    }
}

/// Result of a cycle-free W=16 negation Pollard rho solve.
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub steps: u64,
    pub ec_adds: u64,
    pub restarts: u64,
    pub ram_bytes: usize,
}

/// Cycle-free Teske `W = 16` negation Pollard rho solver on prime-order `E(F_p) / {+-1}`
/// using Brent cycle detection with short-cycle escape (`O(1)` memory!).
pub fn pollard_rho_negation_w16(curve: &Curve, q: Point, rng: &mut SplitMix64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let p = curve.p;
    let mut total_steps = 0u64;
    let mut total_adds = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut r_a = [0u64; W];
        let mut r_b = [0u64; W];
        let mut r_pt = [Point::Inf; W];
        for i in 0..W {
            let a = 1 + rng.gen_range(n - 1);
            let b = 1 + rng.gen_range(n - 1);
            r_a[i] = a;
            r_b[i] = b;
            r_pt[i] = curve.add(curve.scalar_mul(a, curve.gen), curve.scalar_mul(b, q));
        }

        let hash_idx = |cpt: Point| -> usize {
            match cpt {
                Point::Inf => 0usize,
                Point::Affine(x, _) => {
                    let z = (x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) ^ (x >> 7);
                    ((z.wrapping_mul(0xbf58_476d_1ce4_e5b9)) >> 60) as usize & (W - 1)
                }
            }
        };

        let step = |pt: Point, a: u64, b: u64, adds: &mut u64| -> (Point, u64, u64) {
            let (cpt, flipped) = canon_point(pt, p);
            let (ca, cb) = if flipped {
                (neg_mod(a, n), neg_mod(b, n))
            } else {
                (a, b)
            };
            let base_idx = hash_idx(cpt);
            // Stateless deterministic 1-cycle and fruitless 2-cycle escape on E(F_p)/{+-1}:
            // A 2-cycle occurs iff next = cpt + R_idx flips (canon(next) = -next) AND
            // hash_idx(canon(next)) == idx (which would add R_idx back to -cpt).
            for offset in 0..W {
                let idx = (base_idx + offset) & (W - 1);
                let next_pt = curve.add(cpt, r_pt[idx]);
                *adds += 1;
                let (ncpt, nflipped) = canon_point(next_pt, p);
                if ncpt != cpt && !(nflipped && hash_idx(ncpt) == idx) {
                    let next_a = add_mod(ca, r_a[idx], n);
                    let next_b = add_mod(cb, r_b[idx], n);
                    return (next_pt, next_a, next_b);
                }
            }
            let next_pt = curve.add(cpt, r_pt[base_idx]);
            *adds += 1;
            (
                next_pt,
                add_mod(ca, r_a[base_idx], n),
                add_mod(cb, r_b[base_idx], n),
            )
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let mut tort_p = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, q));
        let mut tort_a = a0;
        let mut tort_b = b0;

        let mut hare_p = tort_p;
        let mut hare_a = tort_a;
        let mut hare_b = tort_b;

        let mut power = 1u64;
        let mut lam = 0u64;
        let max_iter = 20 * ((n as f64).sqrt() as u64 + 32);

        let mut found = None;
        for _ in 0..max_iter {
            if lam == power {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step(hare_p, hare_a, hare_b, &mut total_adds);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            total_steps += 1;
            lam += 1;

            let (ct, ft) = canon_point(tort_p, p);
            let (ch, fh) = canon_point(hare_p, p);
            if ct == ch {
                let ta = if ft { neg_mod(tort_a, n) } else { tort_a };
                let tb = if ft { neg_mod(tort_b, n) } else { tort_b };
                let ha = if fh { neg_mod(hare_a, n) } else { hare_a };
                let hb = if fh { neg_mod(hare_b, n) } else { hare_b };
                let db = sub_mod(tb, hb, n);
                if db != 0 {
                    let da = sub_mod(ha, ta, n);
                    let inv_db = inv_mod(db, n).expect("order prime");
                    let k = mul_mod(da, inv_db, n);
                    if curve.scalar_mul(k, curve.gen) == q {
                        found = Some(k);
                        break;
                    }
                    let nk = neg_mod(k, n);
                    if curve.scalar_mul(nk, curve.gen) == q {
                        found = Some(nk);
                        break;
                    }
                }
                break;
            }
        }

        if let Some(k) = found {
            // O(1) RAM footprint: 16 table entries * (Point + 2*u64) + 2 walk states
            let ram_bytes = W * (std::mem::size_of::<Point>() + 16) + 2 * (std::mem::size_of::<Point>() + 16);
            return RhoResult {
                k_recovered: k,
                verified: curve.scalar_mul(k, curve.gen) == q,
                steps: total_steps,
                ec_adds: total_adds,
                restarts,
                ram_bytes,
            };
        }
        restarts += 1;
    }
}

/// Build an exact hash lookup table of all signed unordered pairs `+- P_i +- P_j` (`0 <= i < j < B`)
/// mapping canonical `x`-coordinate to `(i, j, sign_i, sign_j)` for exact `S_3` relation detection.
pub fn build_s3_pair_table(
    curve: &Curve,
    fb_pts: &[Point],
) -> HashMap<u64, Vec<(usize, usize, i8, i8)>> {
    let mut table: HashMap<u64, Vec<(usize, usize, i8, i8)>> = HashMap::new();
    let b = fb_pts.len();
    for i in 0..b {
        for j in (i + 1)..b {
            // Sum P_i + P_j
            if let Point::Affine(x, _) = curve.add(fb_pts[i], fb_pts[j]) {
                table.entry(x).or_default().push((i, j, 1, 1));
            }
            // Difference P_i - P_j
            if let Point::Affine(x, _) = curve.add(fb_pts[i], curve.neg(fb_pts[j])) {
                table.entry(x).or_default().push((i, j, 1, -1));
            }
        }
    }
    table
}
