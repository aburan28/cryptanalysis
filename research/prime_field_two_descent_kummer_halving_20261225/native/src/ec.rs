//! Short Weierstrass elliptic curves `E/F_p: y^2 = x^3 + A x + B`, exact BSGS point counting,
//! exact `E(F_p)/2E(F_p)` Kummer homomorphism `delta`, and coordinate-only algebraic halving `half(P)`.

use std::collections::HashMap;

use crate::fp::{
    OpCounters, add_mod, inv_mod_c, is_prime, legendre, legendre_c, mul_mod, mul_mod_c, neg_mod,
    sqrt_mod_c, sub_mod,
};
use crate::poly::{monic_quartic_disc_mod, poly_div_rem, poly_root_count_fp, poly_roots_fp};
use crate::prng::SplitMix64;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    #[must_use]
    pub fn is_nonsingular(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        disc != 0
    }

    #[must_use]
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn rhs_c(&self, x: u64, c: &mut OpCounters) -> u64 {
        let x2 = mul_mod_c(x, x, self.p, c);
        let x3 = mul_mod_c(x2, x, self.p, c);
        let ax = mul_mod_c(self.a, x, self.p, c);
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    #[must_use]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
        }
    }

    #[must_use]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, neg_mod(y, self.p)),
        }
    }

    /// Canonical representative of `{P, -P}` with sign `+1` or `-1` such that `pt == sign * canon`.
    #[must_use]
    pub fn canonical_neg(&self, pt: Point) -> (Point, i8) {
        match pt {
            Point::Inf => (Point::Inf, 1),
            Point::Aff(x, y) => {
                let ny = neg_mod(y, self.p);
                if y <= ny {
                    (Point::Aff(x, y), 1)
                } else {
                    (Point::Aff(x, ny), -1)
                }
            }
        }
    }

    pub fn double_c(&self, pt: Point, c: &mut OpCounters) -> Point {
        c.group_ops += 1;
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mul_mod_c(x, x, self.p, c);
                let num = add_mod(add_mod(add_mod(x2, x2, self.p), x2, self.p), self.a, self.p);
                let den = add_mod(y, y, self.p);
                let inv_den = inv_mod_c(den, self.p, c);
                let lam = mul_mod_c(num, inv_den, self.p, c);
                let lam2 = mul_mod_c(lam, lam, self.p, c);
                let two_x = add_mod(x, x, self.p);
                let x3 = sub_mod(lam2, two_x, self.p);
                let y3 = sub_mod(mul_mod_c(lam, sub_mod(x, x3, self.p), self.p, c), y, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn add_c(&self, p1: Point, p2: Point, c: &mut OpCounters) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => {
                c.group_ops += 1;
                q
            }
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        c.group_ops += 1;
                        return Point::Inf;
                    }
                    return self.double_c(p1, c);
                }
                c.group_ops += 1;
                let num = sub_mod(y2, y1, self.p);
                let den = sub_mod(x2, x1, self.p);
                let inv_den = inv_mod_c(den, self.p, c);
                let lam = mul_mod_c(num, inv_den, self.p, c);
                let lam2 = mul_mod_c(lam, lam, self.p, c);
                let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, self.p), self.p, c), y1, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    #[must_use]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut c = OpCounters::default();
        self.add_c(p1, p2, &mut c)
    }

    #[must_use]
    pub fn double(&self, pt: Point) -> Point {
        let mut c = OpCounters::default();
        self.double_c(pt, &mut c)
    }

    pub fn mul_c(&self, pt: Point, mut k: u64, c: &mut OpCounters) -> Point {
        let mut acc = Point::Inf;
        let mut cur = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_c(acc, cur, c);
            }
            k >>= 1;
            if k > 0 {
                cur = self.double_c(cur, c);
            }
        }
        acc
    }

    #[must_use]
    pub fn mul(&self, pt: Point, k: u64) -> Point {
        let mut c = OpCounters::default();
        self.mul_c(pt, k, &mut c)
    }

    /// All `F_p`-roots of `x^3 + A x + B = 0 mod p` (i.e. `x`-coordinates of `E(F_p)[2] \ {O}`).
    pub fn two_torsion_x(&self, rng: &mut SplitMix64) -> Vec<u64> {
        let mut c = OpCounters::default();
        let poly = [self.b, self.a, 0u64, 1u64];
        poly_roots_fp(&poly, self.p, rng, &mut c)
    }

    /// Exact `2`-descent Kummer homomorphism `delta(P) = (x(P) - e_1 | p)` for `T = (e_1, 0)`.
    pub fn kummer_delta_c(&self, e1: u64, pt: Point, c: &mut OpCounters) -> i8 {
        match pt {
            Point::Inf => 1,
            Point::Aff(x, _) => {
                if x == e1 {
                    let e1_sq = mul_mod_c(e1, e1, self.p, c);
                    let fprime = add_mod(
                        add_mod(add_mod(e1_sq, e1_sq, self.p), e1_sq, self.p),
                        self.a,
                        self.p,
                    );
                    legendre_c(fprime, self.p, c)
                } else {
                    legendre_c(sub_mod(x, e1, self.p), self.p, c)
                }
            }
        }
    }

    #[must_use]
    pub fn kummer_delta(&self, e1: u64, pt: Point) -> i8 {
        let mut c = OpCounters::default();
        self.kummer_delta_c(e1, pt, &mut c)
    }

    /// Exact Weierstrass halving quartic `H_P(x) = x^4 - 4 x_P x^3 - 2 A x^2 - (8 B + 4 A x_P) x + (A^2 - 4 B x_P)`.
    #[must_use]
    pub fn halving_quartic(&self, x_p: u64) -> [u64; 5] {
        let p = self.p;
        let a3 = neg_mod(mul_mod(4, x_p, p), p);
        let a2 = neg_mod(mul_mod(2, self.a, p), p);
        let a1 = neg_mod(
            add_mod(
                mul_mod(8, self.b, p),
                mul_mod(mul_mod(4, self.a, p), x_p, p),
                p,
            ),
            p,
        );
        let a0 = sub_mod(
            mul_mod(self.a, self.a, p),
            mul_mod(mul_mod(4, self.b, p), x_p, p),
            p,
        );
        [a0, a1, a2, a3, 1u64]
    }
}

#[derive(Clone, Debug)]
pub struct HalvingResult {
    pub halves: Vec<Point>,
    pub quartic_fp_roots: usize,
    pub rem_cubic_fp_roots: usize,
    pub quartic_disc_leg: i8,
}

/// Strictly coordinate-only algebraic point-halving oracle `half(P)` (NO knowledge of `N` or `k`).
/// Solves `H_P(x) = 0 mod p` via Cantor--Zassenhaus and selects all `R in E(F_p)` with `[2]R == P`.
pub fn halve_point_oracle(
    curve: &Curve,
    pt: Point,
    rng: &mut SplitMix64,
    c: &mut OpCounters,
    compute_extra_invariants: bool,
) -> HalvingResult {
    match pt {
        Point::Inf => {
            let mut halves = vec![Point::Inf];
            for e in curve.two_torsion_x(rng) {
                halves.push(Point::Aff(e, 0));
            }
            HalvingResult {
                halves,
                quartic_fp_roots: 0,
                rem_cubic_fp_roots: 0,
                quartic_disc_leg: 0,
            }
        }
        Point::Aff(x_p, _) => {
            let p = curve.p;
            let q = curve.halving_quartic(x_p);
            // Count the 5 field muls forming the quartic coefficients.
            c.fmul += 5;
            let roots = poly_roots_fp(&q, p, rng, c);
            let mut halves = Vec::new();
            for &xr in &roots {
                let rhs = curve.rhs_c(xr, c);
                if let Some(yr) = sqrt_mod_c(rhs, p, c) {
                    let cand1 = Point::Aff(xr, yr);
                    if curve.double_c(cand1, c) == pt {
                        halves.push(cand1);
                    }
                    let nyr = neg_mod(yr, p);
                    if nyr != yr {
                        let cand2 = Point::Aff(xr, nyr);
                        if curve.double_c(cand2, c) == pt {
                            halves.push(cand2);
                        }
                    }
                }
            }
            let (rem_cubic_fp_roots, quartic_disc_leg) = if compute_extra_invariants {
                let disc = monic_quartic_disc_mod(q[3], q[2], q[1], q[0], p);
                let disc_leg = legendre(disc, p);
                let rem_roots = if let Some(&xr) = roots.first() {
                    let lin = [neg_mod(xr, p), 1u64];
                    let mut dummy = OpCounters::default();
                    let (cubic, rem) = poly_div_rem(&q, &lin, p, &mut dummy);
                    debug_assert!(rem.is_empty());
                    poly_root_count_fp(&cubic, p, &mut dummy)
                } else {
                    0
                };
                (rem_roots, disc_leg)
            } else {
                (0, 0)
            };
            HalvingResult {
                halves,
                quartic_fp_roots: roots.len(),
                rem_cubic_fp_roots,
                quartic_disc_leg,
            }
        }
    }
}

/// Fast single-half convenience wrapper for prime-order `E(F_p)` where `half(P)` is unique.
pub fn halve_unique_prime_order(
    curve: &Curve,
    pt: Point,
    rng: &mut SplitMix64,
    c: &mut OpCounters,
) -> Point {
    let res = halve_point_oracle(curve, pt, rng, c, false);
    assert_eq!(res.halves.len(), 1, "prime-order curve must have unique half");
    res.halves[0]
}

/// Draw a deterministic affine point on `curve`.
pub fn random_point(curve: &Curve, rng: &mut SplitMix64) -> Point {
    let mut c = OpCounters::default();
    loop {
        let x = rng.gen_range(curve.p);
        let rhs = curve.rhs(x);
        if let Some(y) = sqrt_mod_c(rhs, curve.p, &mut c) {
            let pt = if rng.next_u64() & 1 == 0 {
                Point::Aff(x, y)
            } else {
                Point::Aff(x, neg_mod(y, curve.p))
            };
            if pt != Point::Inf {
                return pt;
            }
        }
    }
}

/// Exhaustive Legendre point count (used for unit tests and tiny primes).
#[must_use]
pub fn count_points_exhaustive(curve: &Curve) -> u64 {
    let mut n = 1u64; // point at infinity
    for x in 0..curve.p {
        let rhs = curve.rhs(x);
        if rhs == 0 {
            n += 1;
        } else if legendre(rhs, curve.p) == 1 {
            n += 2;
        }
    }
    n
}

/// Exact BSGS order of a single point inside the Hasse interval `[p+1-2*sqrt(p), p+1+2*sqrt(p)]`.
fn point_order_candidates_in_hasse(curve: &Curve, pt: Point) -> Vec<u64> {
    let p = curve.p;
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(1);

    let mut baby: HashMap<Point, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_default().push(j);
        cur = curve.add(cur, pt);
    }
    let giant_step = cur; // [m]P
    let mut gamma = curve.mul(pt, lo);
    let mut hits = Vec::new();
    let max_i = (span / m) + 2;
    for i in 0..=max_i {
        let neg_gamma = curve.neg(gamma);
        if let Some(js) = baby.get(&neg_gamma) {
            for &j in js {
                let cand = lo + i * m + j;
                if cand >= lo && cand <= hi && curve.mul(pt, cand) == Point::Inf {
                    hits.push(cand);
                }
            }
        }
        gamma = curve.add(gamma, giant_step);
    }
    hits.sort_unstable();
    hits.dedup();
    hits
}

/// Exact curve order `#E(F_p)` using Mestre's twist + BSGS in the Hasse interval (exact for all `p <= 2^26`).
pub fn count_points_exact(curve: &Curve, rng: &mut SplitMix64) -> u64 {
    if curve.p <= 12_000 {
        return count_points_exhaustive(curve);
    }
    // Find smallest quadratic non-residue d for quadratic twist.
    let mut d = 2u64;
    while legendre(d, curve.p) != -1 {
        d += 1;
    }
    let d2 = mul_mod(d, d, curve.p);
    let d3 = mul_mod(d2, d, curve.p);
    let twist = Curve {
        p: curve.p,
        a: mul_mod(curve.a, d2, curve.p),
        b: mul_mod(curve.b, d3, curve.p),
    };

    let mut candidates: Option<Vec<u64>> = None;
    for trial in 0..40 {
        let on_twist = trial % 2 == 1;
        let c = if on_twist { &twist } else { curve };
        let pt = random_point(c, rng);
        let hits = point_order_candidates_in_hasse(c, pt);
        let mapped: Vec<u64> = if on_twist {
            hits.into_iter().map(|m| 2 * curve.p + 2 - m).collect()
        } else {
            hits
        };
        candidates = Some(match candidates {
            None => mapped,
            Some(prev) => prev.into_iter().filter(|x| mapped.contains(x)).collect(),
        });
        if let Some(ref cands) = candidates
            && cands.len() == 1
        {
            return cands[0];
        }
    }
    count_points_exhaustive(curve)
}

/// Trial-division prime factorization for `n <= 2^32`.
#[must_use]
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

/// Find a generator `G` of exact order `order` on `curve` (if cyclic).
pub fn find_generator(curve: &Curve, order: u64, rng: &mut SplitMix64) -> Option<Point> {
    let facs = factor_u64(order);
    for _ in 0..128 {
        let pt = random_point(curve, rng);
        if curve.mul(pt, order) != Point::Inf {
            continue;
        }
        let mut is_gen = true;
        for &(q, _) in &facs {
            if curve.mul(pt, order / q) == Point::Inf {
                is_gen = false;
                break;
            }
        }
        if is_gen {
            return Some(pt);
        }
    }
    None
}

/// Deterministic prime of exact bit-length `bits`.
pub fn next_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let mut cand = (lo + rng.gen_range(hi - lo)) | 1;
    loop {
        if cand >= lo && cand <= hi && cand > 5 && is_prime(cand) {
            return cand;
        }
        cand += 2;
        if cand > hi {
            cand = lo | 1;
        }
    }
}

#[derive(Clone, Debug)]
pub struct GeneratedCurve {
    pub curve: Curve,
    pub order: u64,
    pub generator: Point,
    pub e1_two_torsion: Option<u64>,
    pub two_val: u32,
    pub bits: u32,
}

/// Deterministically construct a prime-order curve `E(F_p)` of bit-length `bits`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> GeneratedCurve {
    loop {
        let p = next_prime_of_bits(bits, rng);
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let curve = Curve { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            if !curve.two_torsion_x(rng).is_empty() {
                continue;
            }
            let order = count_points_exact(&curve, rng);
            if order != p && is_prime(order) {
                let g = find_generator(&curve, order, rng).expect("prime-order cyclic");
                return GeneratedCurve {
                    curve,
                    order,
                    generator: g,
                    e1_two_torsion: None,
                    two_val: 0,
                    bits,
                };
            }
        }
    }
}

/// Deterministically construct a cyclic even-order curve `E(F_p)` with `N = 2^e * r` (`r` odd prime)
/// and unique `F_p`-rational `2`-torsion `(e_1, 0)`.
pub fn generate_even_cyclic_curve(bits: u32, target_e: u32, rng: &mut SplitMix64) -> GeneratedCurve {
    let two_e = 1u64 << target_e;
    loop {
        let p = next_prime_of_bits(bits, rng);
        for _ in 0..96 {
            let e1 = 1 + rng.gen_range(p - 1);
            let a = 1 + rng.gen_range(p - 1);
            // Force e1 to be a root of x^3 + A x + B = 0 => B = -(e1^3 + A e1) mod p
            let e1_3 = mul_mod(mul_mod(e1, e1, p), e1, p);
            let b = neg_mod(add_mod(e1_3, mul_mod(a, e1, p), p), p);
            let curve = Curve { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            let roots = curve.two_torsion_x(rng);
            if roots.len() != 1 {
                continue;
            }
            let order = count_points_exact(&curve, rng);
            if !order.is_multiple_of(two_e) {
                continue;
            }
            let r = order / two_e;
            if r.is_multiple_of(2) || !is_prime(r) {
                continue;
            }
            if let Some(g) = find_generator(&curve, order, rng)
                && curve.kummer_delta(roots[0], g) == -1
            {
                return GeneratedCurve {
                    curve,
                    order,
                    generator: g,
                    e1_two_torsion: Some(roots[0]),
                    two_val: target_e,
                    bits,
                };
            }
        }
    }
}

/// Deterministically construct a curve with full `F_p`-rational `2`-torsion `E(F_p)[2] = Z/2 x Z/2`.
pub fn generate_full_two_torsion_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, u64, [u64; 3]) {
    loop {
        let p = next_prime_of_bits(bits, rng);
        for _ in 0..64 {
            let r1 = 1 + rng.gen_range(p - 1);
            let r2 = 1 + rng.gen_range(p - 1);
            if r1 == r2 {
                continue;
            }
            // Depressed cubic (x - r1)(x - r2)(x - r3) has r1 + r2 + r3 = 0 => r3 = -(r1 + r2).
            let r3 = neg_mod(add_mod(r1, r2, p), p);
            if r3 == r1 || r3 == r2 {
                continue;
            }
            // A = r1 r2 + r2 r3 + r3 r1, B = -r1 r2 r3
            let a = add_mod(
                add_mod(mul_mod(r1, r2, p), mul_mod(r2, r3, p), p),
                mul_mod(r3, r1, p),
                p,
            );
            let b = neg_mod(mul_mod(mul_mod(r1, r2, p), r3, p), p);
            let curve = Curve { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            let roots = curve.two_torsion_x(rng);
            if roots.len() == 3 {
                let order = count_points_exact(&curve, rng);
                return (curve, order, [roots[0], roots[1], roots[2]]);
            }
        }
    }
}
