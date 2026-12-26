use std::collections::HashMap;

use crate::arith::{
    add_mod, inv_mod, is_prime_u64, mul_mod, poly_div_rem, poly_roots_fp, random_prime_bits,
    sqrt_mod_p, sub_mod,
};
use crate::prng::SplitMix64;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: Point,
    pub bits: u32,
}

pub struct QuarticHalveResult {
    pub rational_deg: usize,
    pub roots: Vec<u64>,
    pub half_point: Option<Point>,
    pub cubic_cofactor: Option<(u64, u64, u64)>,
}

impl Curve {
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mul_mod(x, x, self.p);
                let num = add_mod(mul_mod(3, x2, self.p), self.a, self.p);
                let den = mul_mod(2, y, self.p);
                let lam = mul_mod(num, inv_mod(den, self.p).expect("2y invertible"), self.p);
                let x3 = sub_mod(mul_mod(lam, lam, self.p), mul_mod(2, x, self.p), self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, self.p), self.p), y, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    return self.double(p1);
                }
                let num = sub_mod(y2, y1, self.p);
                let den = sub_mod(x2, x1, self.p);
                let lam = mul_mod(num, inv_mod(den, self.p).expect("x2-x1 invertible"), self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    /// Double-and-add scalar multiplication returning (point, ec_group_ops).
    pub fn scalar_mul_counted(&self, mut k: u64, base: Point) -> (Point, u64) {
        let mut acc = Point::Inf;
        let mut cur = base;
        let mut ops = 0u64;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, cur);
                ops += 1;
            }
            k >>= 1;
            if k > 0 {
                cur = self.double(cur);
                ops += 1;
            }
        }
        (acc, ops)
    }

    pub fn scalar_mul(&self, k: u64, base: Point) -> Point {
        self.scalar_mul_counted(k, base).0
    }

    /// Exact point halving Q |-> [(N+1)/2]Q for odd order N.
    pub fn halve_counted(&self, q: Point) -> (Point, u64) {
        debug_assert!(self.order % 2 == 1);
        let inv2 = self.order.div_ceil(2);
        self.scalar_mul_counted(inv2, q)
    }

    pub fn halve(&self, q: Point) -> Point {
        self.halve_counted(q).0
    }

    /// Monic quartic halving polynomial:
    /// f_Q(x) = phi_2(x) - x_Q * psi_2(x)^2
    ///        = x^4 - 4*x_Q*x^3 - 2*a*x^2 - (8*b + 4*a*x_Q)*x + (a^2 - 4*b*x_Q) (mod p).
    pub fn quartic_halving_poly(&self, xq: u64) -> Vec<u64> {
        let p = self.p;
        let c4 = 1u64;
        let c3 = sub_mod(0, mul_mod(4 % p, xq, p), p);
        let c2 = sub_mod(0, mul_mod(2 % p, self.a, p), p);
        let term1 = add_mod(mul_mod(8 % p, self.b, p), mul_mod(4 % p, mul_mod(self.a, xq, p), p), p);
        let c1 = sub_mod(0, term1, p);
        let c0 = sub_mod(mul_mod(self.a, self.a, p), mul_mod(4 % p, mul_mod(self.b, xq, p), p), p);
        vec![c0, c1, c2, c3, c4]
    }

    /// N-free algebraic quartic halving: finds all F_p-rational roots of f_Q(x) = 0,
    /// and if a unique root exists, lifts it to the unique affine point H with [2]H == Q.
    pub fn quartic_halve_n_free(&self, q: Point, rng: &mut SplitMix64) -> QuarticHalveResult {
        let Point::Affine(xq, _) = q else {
            return QuarticHalveResult {
                rational_deg: 0,
                roots: Vec::new(),
                half_point: Some(Point::Inf),
                cubic_cofactor: None,
            };
        };
        let f = self.quartic_halving_poly(xq);
        let (deg, roots) = poly_roots_fp(&f, self.p, rng);
        if deg == 1 && roots.len() == 1 {
            let xh = roots[0];
            // Compute cubic cofactor f(x) / (x - xh)
            let lin = vec![sub_mod(0, xh, self.p), 1];
            let (cof, rem) = poly_div_rem(&f, &lin, self.p);
            debug_assert!(rem.is_empty() && cof.len() == 4 && cof[3] == 1);
            let cubic = Some((cof[0], cof[1], cof[2]));
            let rhs = add_mod(
                add_mod(mul_mod(mul_mod(xh, xh, self.p), xh, self.p), mul_mod(self.a, xh, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(yh) = sqrt_mod_p(rhs, self.p) {
                let cand1 = Point::Affine(xh, yh);
                if self.double(cand1) == q {
                    return QuarticHalveResult {
                        rational_deg: deg,
                        roots,
                        half_point: Some(cand1),
                        cubic_cofactor: cubic,
                    };
                }
                let cand2 = self.neg(cand1);
                if self.double(cand2) == q {
                    return QuarticHalveResult {
                        rational_deg: deg,
                        roots,
                        half_point: Some(cand2),
                        cubic_cofactor: cubic,
                    };
                }
            }
            return QuarticHalveResult {
                rational_deg: deg,
                roots,
                half_point: None,
                cubic_cofactor: cubic,
            };
        }
        QuarticHalveResult {
            rational_deg: deg,
            roots,
            half_point: None,
            cubic_cofactor: None,
        }
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = add_mod(
                add_mod(mul_mod(mul_mod(x, x, self.p), x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                let pt = if (rng.next_u64() & 1) == 0 {
                    Point::Affine(x, y)
                } else {
                    Point::Affine(x, if y == 0 { 0 } else { self.p - y })
                };
                if pt != Point::Inf {
                    return pt;
                }
            }
        }
    }
}

/// Find a prime order N in the Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]
/// using BSGS on a random point P. Because 4*sqrt(p) < N for p >= 64, if a prime N
/// in the Hasse interval annihilates a nonzero point P, then #E(F_p) == N identically!
pub fn check_prime_order_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Curve> {
    // Non-singular check: 4*a^3 + 27*b^2 != 0 (mod p)
    let disc = add_mod(
        mul_mod(4 % p, mul_mod(mul_mod(a, a, p), a, p), p),
        mul_mod(27 % p, mul_mod(b, b, p), p),
        p,
    );
    if disc == 0 {
        return None;
    }
    let tmp = Curve {
        p,
        a,
        b,
        order: 0,
        generator: Point::Inf,
        bits: 64 - p.leading_zeros(),
    };
    let g = tmp.random_point(rng);
    let two_sqrt = ((p as f64).sqrt().ceil() as u64) * 2 + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    // Baby steps: [j]G for j = 0..m
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = Point::Inf;
    for j in 0..=m {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, g);
    }
    // Giant steps: start at [lo]G, step by [m]G (looking for [lo + i*m]G == -[j]G -> [lo + i*m + j]G == Inf)
    // Equivalently store -[j]G in baby table and check [lo + i*m]G == -[j]G.
    let mut neg_baby: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
    for (pt, j) in baby {
        neg_baby.entry(tmp.neg(pt)).or_insert(j);
    }
    let step = tmp.scalar_mul(m, g);
    let mut giant = tmp.scalar_mul(lo, g);
    let max_i = width / m + 2;
    for i in 0..=max_i {
        if let Some(&j) = neg_baby.get(&giant) {
            let cand = lo + i * m + j;
            if cand >= lo
                && cand <= hi
                && cand != p
                && is_prime_u64(cand)
                && tmp.scalar_mul(cand, g) == Point::Inf
            {
                // Double-check with a second independent point
                let g2 = tmp.random_point(rng);
                if tmp.scalar_mul(cand, g2) == Point::Inf {
                    return Some(Curve {
                        p,
                        a,
                        b,
                        order: cand,
                        generator: g,
                        bits: 64 - cand.leading_zeros(),
                    });
                }
            }
        }
        giant = tmp.add(giant, step);
    }
    None
}

/// Generate a prime-order non-anomalous curve E(F_p) whose prime order N has exact bit-length `bits`.
pub fn generate_prime_order_curve(rng: &mut SplitMix64, bits: u32) -> Curve {
    assert!((10..=28).contains(&bits));
    loop {
        let p = random_prime_bits(rng, bits, false);
        for _ in 0..64 {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            if let Some(c) = check_prime_order_curve(p, a, b, rng) {
                if c.bits == bits && c.order % 2 == 1 {
                    return c;
                }
            }
        }
    }
}

/// Generate a full-2-torsion curve E: y^2 = (x - r1)(x - r2)(x - r3) = x^3 + a*x + b (mod p)
/// with distinct roots r1, r2, r3 summing to 0 mod p (so E(F_p)[2] ~= Z/2 x Z/2, 4 | #E).
pub fn generate_full_2_torsion_curve(rng: &mut SplitMix64, bits: u32) -> Curve {
    loop {
        let p = random_prime_bits(rng, bits, false);
        let r1 = rng.gen_range_inclusive(1, p - 2);
        let r2 = rng.gen_range_inclusive(1, p - 2);
        let r3 = sub_mod(0, add_mod(r1, r2, p), p);
        if r1 == r2 || r1 == r3 || r2 == r3 {
            continue;
        }
        // (x - r1)(x - r2)(x - r3) = x^3 + (r1*r2 + r1*r3 + r2*r3)*x - r1*r2*r3
        let a = add_mod(
            add_mod(mul_mod(r1, r2, p), mul_mod(r1, r3, p), p),
            mul_mod(r2, r3, p),
            p,
        );
        let b = sub_mod(0, mul_mod(mul_mod(r1, r2, p), r3, p), p);
        let tmp = Curve {
            p,
            a,
            b,
            order: 0,
            generator: Point::Inf,
            bits,
        };
        let g = tmp.random_point(rng);
        return Curve {
            p,
            a,
            b,
            order: 0,
            generator: g,
            bits,
        };
    }
}

/// O(1)-RAM W=16 additive-walk Pollard rho with negation-map canonicalization
/// and deterministic 2-cycle avoidance. Returns (recovered_k, total_ec_ops, floyd_steps).
pub fn pollard_rho_w16_neg(
    curve: &Curve,
    q: Point,
    rng: &mut SplitMix64,
) -> Option<(u64, u64, u64)> {
    const W: usize = 16;
    let n = curve.order;
    if q == Point::Inf {
        return Some((0, 0, 0));
    }
    if q == curve.generator {
        return Some((1, 1, 1));
    }
    let half_p = curve.p / 2;
    let mut total_ops = 0u64;
    let mut total_steps = 0u64;

    for _attempt in 0..48 {
        let mut step_pts = [Point::Inf; W];
        let mut step_u = [0u64; W];
        let mut step_v = [0u64; W];
        // Initialize W=16 independent step points in O(log N + W) EC ops via doubling + G/Q perturbation
        let u0 = rng.gen_range_inclusive(1, n - 1);
        let v0 = rng.gen_range_inclusive(1, n - 1);
        let (p1, ops1) = curve.scalar_mul_counted(u0, curve.generator);
        let (p2, ops2) = curve.scalar_mul_counted(v0, q);
        step_pts[0] = curve.add(p1, p2);
        step_u[0] = u0;
        step_v[0] = v0;
        total_ops += ops1 + ops2 + 1;
        for i in 1..W {
            let dbl = curve.double(step_pts[i - 1]);
            let du = add_mod(step_u[i - 1], step_u[i - 1], n);
            let dv = add_mod(step_v[i - 1], step_v[i - 1], n);
            if i % 2 == 1 {
                step_pts[i] = curve.add(dbl, curve.generator);
                step_u[i] = add_mod(du, 1, n);
                step_v[i] = dv;
            } else {
                step_pts[i] = curve.add(dbl, q);
                step_u[i] = du;
                step_v[i] = add_mod(dv, 1, n);
            }
            total_ops += 2;
        }

        let canon = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            match pt {
                Point::Inf => (Point::Inf, a, b),
                Point::Affine(x, y) => {
                    if y > half_p {
                        (
                            Point::Affine(x, curve.p - y),
                            sub_mod(0, a, n),
                            sub_mod(0, b, n),
                        )
                    } else {
                        (pt, a, b)
                    }
                }
            }
        };

        let next_state = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let mut idx = match pt {
                Point::Inf => 0usize,
                Point::Affine(x, _) => (x as usize) & (W - 1),
            };
            // Deterministic 2-cycle guard: if adding S_idx triggers negation AND lands on same branch idx, advance idx.
            for _ in 0..W {
                let raw = curve.add(pt, step_pts[idx]);
                *ops += 1;
                let a2 = add_mod(a, step_u[idx], n);
                let b2 = add_mod(b, step_v[idx], n);
                if let Point::Affine(rx, ry) = raw {
                    if ry > half_p && ((rx as usize) & (W - 1)) == idx {
                        idx = (idx + 1) & (W - 1);
                        continue;
                    }
                }
                return canon(raw, a2, b2);
            }
            let raw = curve.add(pt, step_pts[idx]);
            *ops += 1;
            canon(raw, add_mod(a, step_u[idx], n), add_mod(b, step_v[idx], n))
        };

        let a0 = rng.gen_range_inclusive(1, n - 1);
        let b0 = rng.gen_range_inclusive(1, n - 1);
        let (p_a0, ops_a) = curve.scalar_mul_counted(a0, curve.generator);
        let (p_b0, ops_b) = curve.scalar_mul_counted(b0, q);
        total_ops += ops_a + ops_b + 1;
        let init = canon(curve.add(p_a0, p_b0), a0, b0);

        let mut tort = init;
        let mut hare = init;
        let max_iters = ((n as f64).sqrt() as u64).saturating_mul(32).max(256);

        for _ in 0..max_iters {
            tort = next_state(tort.0, tort.1, tort.2, &mut total_ops);
            hare = next_state(hare.0, hare.1, hare.2, &mut total_ops);
            hare = next_state(hare.0, hare.1, hare.2, &mut total_ops);
            total_steps += 1;

            if tort.0 == hare.0 {
                let db = sub_mod(hare.2, tort.2, n);
                let da = sub_mod(tort.1, hare.1, n);
                if db != 0 {
                    if let Some(inv_db) = inv_mod(db, n) {
                        let k = mul_mod(da, inv_db, n);
                        if curve.scalar_mul(k, curve.generator) == q {
                            return Some((k, total_ops, total_steps));
                        }
                    }
                }
                // Check negated relation in case of boundary equality
                let db_sum = add_mod(hare.2, tort.2, n);
                let da_sum = sub_mod(0, add_mod(tort.1, hare.1, n), n);
                if db_sum != 0 {
                    if let Some(inv_db) = inv_mod(db_sum, n) {
                        let k = mul_mod(da_sum, inv_db, n);
                        if curve.scalar_mul(k, curve.generator) == q {
                            return Some((k, total_ops, total_steps));
                        }
                    }
                }
                break;
            }
        }
    }
    None
}
