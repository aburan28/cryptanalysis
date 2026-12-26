#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::fp::{is_prime_u64, Fp, OpCounter};
use crate::poly::Poly;
use crate::prng::SplitMix64;

/// Short-Weierstrass elliptic curve E: y^2 = x^3 + a*x + b over F_p.
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub f: Fp,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

impl Curve {
    pub fn is_smooth(f: Fp, a: u64, b: u64) -> bool {
        let a3 = f.mul(f.mul(a, a), a);
        let b2 = f.mul(b, b);
        let disc = f.add(f.mul(4, a3), f.mul(27, b2));
        disc != 0
    }

    pub fn on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = self.f.mul(y, y);
                let x2 = self.f.mul(x, x);
                let rhs = self.f.add(self.f.add(self.f.mul(x2, x), self.f.mul(self.a, x)), self.b);
                lhs == rhs
            }
        }
    }

    pub fn neg_raw(f: Fp, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, f.neg(y)),
        }
    }

    pub fn add_raw(f: Fp, a: u64, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if f.add(y1, y2) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let num = f.add(f.mul(3, f.mul(x1, x1)), a);
                    let den = f.add(y1, y1);
                    let inv_den = f.inv(den).expect("nonzero 2y");
                    let lam = f.mul(num, inv_den);
                    let x3 = f.sub(f.sub(f.mul(lam, lam), x1), x2);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                    Point::Aff(x3, y3)
                } else {
                    let num = f.sub(y2, y1);
                    let den = f.sub(x2, x1);
                    let inv_den = f.inv(den).expect("distinct x");
                    let lam = f.mul(num, inv_den);
                    let x3 = f.sub(f.sub(f.mul(lam, lam), x1), x2);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        Self::add_raw(self.f, self.a, p1, p2)
    }

    pub fn neg(&self, p: Point) -> Point {
        Self::neg_raw(self.f, p)
    }

    pub fn mul_raw(f: Fp, a: u64, mut base: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = Self::add_raw(f, a, acc, base);
            }
            base = Self::add_raw(f, a, base, base);
            k >>= 1;
        }
        acc
    }

    pub fn mul(&self, base: Point, k: u64) -> Point {
        Self::mul_raw(self.f, self.a, base, k)
    }

    /// Exact symbolic Lattes doubling map L_2(x) = P_2(x) / Q_2(x) with Q_2 monic:
    /// P_2(x) = (1/4)(x^4 - 2*a*x^2 - 8*b*x + a^2), Q_2(x) = x^3 + a*x + b.
    pub fn lattes_l2_polys(&self) -> (Poly, Poly) {
        let f = self.f;
        let a = self.a;
        let b = self.b;
        let inv4 = f.inv(4).expect("p > 3");
        let c0 = f.mul(f.mul(a, a), inv4);
        let c1 = f.mul(f.neg(f.mul(8, b)), inv4);
        let c2 = f.mul(f.neg(f.mul(2, a)), inv4);
        let c3 = 0u64;
        let c4 = inv4;
        let num = Poly::from_coeffs(vec![c0, c1, c2, c3, c4], f);
        let den = Poly::from_coeffs(vec![b, a, 0, 1], f);
        (num, den)
    }

    /// Exact symbolic Lattes tripling map L_3(x) = phi_3(x) / psi_3(x)^2 with monic denominator:
    /// psi_3(x) = 3 x^4 + 6 a x^2 + 12 b x - a^2
    /// phi_3(x) = x * psi_3(x)^2 - 4(x^3 + a x + b) * psi_4_div_2y(x),
    /// where psi_4_div_2y(x) = 2 x^6 + 10 a x^4 + 40 b x^3 - 10 a^2 x^2 - 8 a b x - (2 a^3 + 16 b^2).
    pub fn lattes_l3_polys(&self) -> (Poly, Poly) {
        let f = self.f;
        let a = self.a;
        let b = self.b;
        let a2 = f.mul(a, a);
        let a3 = f.mul(a2, a);
        let b2 = f.mul(b, b);
        let ab = f.mul(a, b);
        let mut ctr = OpCounter::default();

        // psi_3(x) = 3 x^4 + 6 a x^2 + 12 b x - a^2
        let psi3 = Poly::from_coeffs(
            vec![f.neg(a2), f.mul(12, b), f.mul(6, a), 0, 3],
            f,
        );
        let psi3_sq = psi3.mul(&psi3, f, &mut ctr);

        // x * psi_3(x)^2
        let x_poly = Poly::from_coeffs(vec![0, 1], f);
        let x_psi3_sq = x_poly.mul(&psi3_sq, f, &mut ctr);

        // 4(x^3 + a x + b)
        let f4 = Poly::from_coeffs(vec![f.mul(4, b), f.mul(4, a), 0, 4], f);

        // psi_4 / (2y) = 2 x^6 + 10 a x^4 + 40 b x^3 - 10 a^2 x^2 - 8 a b x - (2 a^3 + 16 b^2)
        let c0 = f.neg(f.add(f.mul(2, a3), f.mul(16, b2)));
        let c1 = f.neg(f.mul(8, ab));
        let c2 = f.neg(f.mul(10, a2));
        let c3 = f.mul(40, b);
        let c4 = f.mul(10, a);
        let psi4_hat = Poly::from_coeffs(vec![c0, c1, c2, c3, c4, 0, 2], f);

        let sub_term = f4.mul(&psi4_hat, f, &mut ctr);
        let phi3 = x_psi3_sq.sub(&sub_term, f);

        // Normalize denominator to monic
        let inv_lc = f.inv(psi3_sq.lc()).expect("nonzero psi3_sq lc");
        (
            phi3.scale(inv_lc, f, &mut ctr),
            psi3_sq.scale(inv_lc, f, &mut ctr),
        )
    }
}

/// Fast exact order computation for E(F_p) when p <= 2^20 via BSGS in the Hasse interval.
/// Returns Some(N) only if N is prime (certified by verifying [N]P == O for random P
/// and confirming uniqueness in the Hasse interval [p+1-2sqrt(p), p+1+2sqrt(p)]).
fn check_prime_order_hasse(f: Fp, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    // For small p <= 600, direct exact Legendre sum is instantaneous (< 5 us).
    if f.p <= 600 {
        let mut count: i64 = 1 + (f.p as i64);
        for x in 0..f.p {
            let x2 = f.mul(x, x);
            let rhs = f.add(f.add(f.mul(x2, x), f.mul(a, x)), b);
            count += f.legendre(rhs) as i64;
        }
        let n = count as u64;
        if n <= 3 || !is_prime_u64(n) {
            return None;
        }
        // Pick a non-identity point (every non-identity point is a generator since N is prime)
        loop {
            let x = rng.gen_range(f.p);
            let x2 = f.mul(x, x);
            let rhs = f.add(f.add(f.mul(x2, x), f.mul(a, x)), b);
            if let Some(y) = f.sqrt(rhs) {
                let g = Point::Aff(x, y);
                if Curve::mul_raw(f, a, g, n) == Point::Inf {
                    return Some((n, g));
                }
            }
        }
    }

    // For larger p (up to 2^20), use BSGS on a random point P in Hasse interval
    let p = f.p;
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;

    // Sample a random non-identity point P
    let mut pt = Point::Inf;
    for _ in 0..64 {
        let x = rng.gen_range(p);
        let x2 = f.mul(x, x);
        let rhs = f.add(f.add(f.mul(x2, x), f.mul(a, x)), b);
        if let Some(y) = f.sqrt(rhs) {
            pt = Point::Aff(x, y);
            break;
        }
    }
    if pt == Point::Inf {
        return None;
    }

    let m = ((width as f64).sqrt().ceil() as u64).max(1);
    let mut babies: HashMap<Point, u64> = HashMap::with_capacity((m + 2) as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        babies.entry(cur).or_insert(j);
        cur = Curve::add_raw(f, a, cur, pt);
    }
    let m_pt = Curve::mul_raw(f, a, pt, m);

    let mut base = Curve::mul_raw(f, a, pt, lo);
    let mut candidates = Vec::new();
    let max_i = width / m + 1;
    for i in 0..=max_i {
        let neg_base = Curve::neg_raw(f, base);
        if let Some(&j) = babies.get(&neg_base) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && Curve::mul_raw(f, a, pt, cand) == Point::Inf {
                candidates.push(cand);
            }
        }
        base = Curve::add_raw(f, a, base, m_pt);
    }
    candidates.sort_unstable();
    candidates.dedup();
    // If the order of P is a prime N in the Hasse interval, N is the unique multiple of ord(P)
    // in [lo, hi] whenever N > 4*sqrt(p) (true for all p >= 64).
    if candidates.len() != 1 {
        return None;
    }
    let n = candidates[0];
    if n <= 3 || !is_prime_u64(n) {
        return None;
    }
    // Cross-verify with a second independent random point Q on E(F_p)
    for _ in 0..16 {
        let x = rng.gen_range(p);
        let x2 = f.mul(x, x);
        let rhs = f.add(f.add(f.mul(x2, x), f.mul(a, x)), b);
        if let Some(y) = f.sqrt(rhs) {
            let q = Point::Aff(x, y);
            if Curve::mul_raw(f, a, q, n) != Point::Inf {
                return None;
            }
            break;
        }
    }
    Some((n, pt))
}

/// Sample a deterministic prime-order curve over prime p (not anomalous: N != p).
pub fn sample_prime_order_curve(p: u64, rng: &mut SplitMix64) -> Curve {
    let f = Fp::new(p);
    loop {
        let a = rng.gen_range_inclusive(1, p - 1);
        let b = rng.gen_range_inclusive(1, p - 1);
        if !Curve::is_smooth(f, a, b) {
            continue;
        }
        if let Some((n, gen)) = check_prime_order_hasse(f, a, b, rng) {
            if n != p {
                return Curve {
                    f,
                    a,
                    b,
                    order: n,
                    gen,
                };
            }
        }
    }
}

/// Result of W=16 negation-map Pollard rho solve.
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub ec_steps: u64,
    pub fmuls: u64,
    pub dp_stored: usize,
    pub restarts: u64,
}

/// Canonicalize point under negation map (y <= p - y), flipping (a, b) mod N if negated.
#[inline]
fn canonicalize_neg(c: &Curve, pt: Point, a: u64, b: u64) -> (Point, u64, u64) {
    match pt {
        Point::Inf => (Point::Inf, a, b),
        Point::Aff(x, y) => {
            let neg_y = c.f.neg(y);
            if y <= neg_y {
                (Point::Aff(x, y), a, b)
            } else {
                let na = if a == 0 { 0 } else { c.order - a };
                let nb = if b == 0 { 0 } else { c.order - b };
                (Point::Aff(x, neg_y), na, nb)
            }
        }
    }
}

/// W=16 parallel negation-map Pollard rho with shared distinguished-point table
/// and deterministic 2-cycle escape.
pub fn pollard_rho_w16_neg(curve: &Curve, target: Point, rng: &mut SplitMix64) -> RhoResult {
    const W: usize = 16;
    const R: usize = 16;
    let n = curve.order;
    let fn_field = Fp::new(n);

    // Precompute R r-adding step points S_j = [sa_j]G + [sb_j]Q
    let mut step_pts = [Point::Inf; R];
    let mut step_a = [0u64; R];
    let mut step_b = [0u64; R];
    for j in 0..R {
        let sa = rng.gen_range_inclusive(1, n - 1);
        let sb = rng.gen_range_inclusive(1, n - 1);
        let p1 = curve.mul(curve.gen, sa);
        let p2 = curve.mul(target, sb);
        step_pts[j] = curve.add(p1, p2);
        step_a[j] = sa;
        step_b[j] = sb;
    }

    // Choose DP mask: keep W * 2^dp_bits << sqrt(N) so post-collision DP trail
    // overhead stays small and O(1) memory holds across 12..18b.
    let bits = 64 - n.leading_zeros();
    let dp_bits = (bits / 2).saturating_sub(6).clamp(1, 3);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_walk_len = 32u64 << dp_bits;

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut cur_pt = [Point::Inf; W];
    let mut cur_a = [0u64; W];
    let mut cur_b = [0u64; W];
    let mut prev_x = [u64::MAX; W];
    let mut walk_len = [0u64; W];

    let sample_start = |rng: &mut SplitMix64| -> (Point, u64, u64) {
        let a = rng.gen_range_inclusive(1, n - 1);
        let b = rng.gen_range_inclusive(1, n - 1);
        let raw = curve.add(curve.mul(curve.gen, a), curve.mul(target, b));
        canonicalize_neg(curve, raw, a, b)
    };

    for w in 0..W {
        let (pt, ca, cb) = sample_start(rng);
        cur_pt[w] = pt;
        cur_a[w] = ca;
        cur_b[w] = cb;
    }

    let mut ec_steps = 0u64;
    let mut restarts = 0u64;

    loop {
        for w in 0..W {
            let x_now = match cur_pt[w] {
                Point::Inf => {
                    restarts += 1;
                    let (pt, ca, cb) = sample_start(rng);
                    cur_pt[w] = pt;
                    cur_a[w] = ca;
                    cur_b[w] = cb;
                    prev_x[w] = u64::MAX;
                    walk_len[w] = 0;
                    continue;
                }
                Point::Aff(x, _) => x,
            };

            // Partition index from x
            let h = x_now.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60;
            let mut idx = (h as usize) & (R - 1);

            let mut next_raw = curve.add(cur_pt[w], step_pts[idx]);
            ec_steps += 1;
            let mut na = fn_field.add(cur_a[w], step_a[idx]);
            let mut nb = fn_field.add(cur_b[w], step_b[idx]);

            // 2-cycle escape under negation map
            if let Point::Aff(nx, _) = next_raw {
                if nx == prev_x[w] {
                    idx = (idx + 1) & (R - 1);
                    next_raw = curve.add(cur_pt[w], step_pts[idx]);
                    ec_steps += 1;
                    na = fn_field.add(cur_a[w], step_a[idx]);
                    nb = fn_field.add(cur_b[w], step_b[idx]);
                }
            }

            let (c_pt, c_a, c_b) = canonicalize_neg(curve, next_raw, na, nb);
            prev_x[w] = x_now;
            cur_pt[w] = c_pt;
            cur_a[w] = c_a;
            cur_b[w] = c_b;
            walk_len[w] += 1;

            if let Point::Aff(cx, _) = c_pt {
                if (cx & dp_mask) == 0 {
                    if let Some(&(oa, ob)) = dp_table.get(&cx) {
                        // Try both + and - signs: c_a + c_b*k == ±(oa + ob*k) mod N
                        for sign_flip in [false, true] {
                            let (ta, tb) = if sign_flip {
                                (fn_field.neg(oa), fn_field.neg(ob))
                            } else {
                                (oa, ob)
                            };
                            let db = fn_field.sub(c_b, tb);
                            if db != 0 {
                                let da = fn_field.sub(ta, c_a);
                                if let Some(inv_db) = fn_field.inv(db) {
                                    let k = fn_field.mul(da, inv_db);
                                    if curve.mul(curve.gen, k) == target {
                                        return RhoResult {
                                            k_rec: k,
                                            verified: true,
                                            ec_steps,
                                            fmuls: ec_steps * 3,
                                            dp_stored: dp_table.len(),
                                            restarts,
                                        };
                                    }
                                }
                            }
                        }
                        // Trivial self-collision; restart this walk
                        restarts += 1;
                        let (pt, ca, cb) = sample_start(rng);
                        cur_pt[w] = pt;
                        cur_a[w] = ca;
                        cur_b[w] = cb;
                        prev_x[w] = u64::MAX;
                        walk_len[w] = 0;
                    } else {
                        dp_table.insert(cx, (c_a, c_b));
                    }
                }
            }

            if walk_len[w] > max_walk_len {
                restarts += 1;
                let (pt, ca, cb) = sample_start(rng);
                cur_pt[w] = pt;
                cur_a[w] = ca;
                cur_b[w] = cb;
                prev_x[w] = u64::MAX;
                walk_len[w] = 0;
            }
        }
    }
}
