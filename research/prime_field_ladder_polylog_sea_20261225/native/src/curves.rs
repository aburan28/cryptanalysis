#![forbid(unsafe_code)]

//! Exact short Weierstrass and Montgomery elliptic curve arithmetic over F_p,
//! exact Shanks-Mestre BSGS point counting, and deterministic curve generators.

use std::collections::HashMap;

use crate::field::{
    gcd_u64, is_prime, legendre, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, next_prime, sqrt_mod,
    Rng,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct WeierstrassCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl WeierstrassCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        if disc == 0 {
            return None;
        }
        Some(Self { p, a, b })
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mod_mul(mod_mul(self.a, self.a, p), self.a, p);
        let b2 = mod_mul(self.b, self.b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        let num = mod_mul(1728 % p, mod_mul(4, a3, p), p);
        mod_mul(num, mod_inv(disc, p).expect("nonsingular"), p)
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => mod_mul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_mul(2, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("2y != 0"), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("x2 != x1"), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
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

    pub fn random_point(&self, rng: &mut Rng) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let y_pick = if rng.next_u64() & 1 == 1 {
                    mod_neg(y, self.p)
                } else {
                    y
                };
                return Point::Affine(x, y_pick);
            }
        }
    }

    /// Exact #E(F_p) via direct scan for p <= 20000 and Shanks-Mestre BSGS for larger p.
    pub fn order_exact(&self) -> u64 {
        let p = self.p;
        if p <= 20_000 {
            let mut cnt = 1u64;
            for x in 0..p {
                let leg = legendre(self.rhs(x), p);
                cnt = (cnt as i64 + 1 + leg as i64) as u64;
            }
            return cnt;
        }
        self.order_bsgs()
    }

    fn order_bsgs(&self) -> u64 {
        let p = self.p;
        // Hasse interval [p + 1 - h, p + 1 + h]
        let h = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
        let lo = (p + 1).saturating_sub(h);
        let hi = p + 1 + h;
        let mut rng = Rng::new(p ^ self.a.rotate_left(17) ^ self.b.rotate_left(33) ^ 0xA5A5);

        // Pick non-residue d for quadratic twist if needed
        let mut d = 2u64;
        while legendre(d, p) != -1 {
            d += 1;
        }
        let d2 = mod_mul(d, d, p);
        let d3 = mod_mul(d2, d, p);
        let twist = WeierstrassCurve {
            p,
            a: mod_mul(self.a, d2, p),
            b: mod_mul(self.b, d3, p),
        };

        let mut candidates: Vec<u64> = (lo..=hi).collect();
        for iter in 0..64 {
            let use_twist = iter % 2 == 1;
            let curve = if use_twist { &twist } else { self };
            let pt = curve.random_point(&mut rng);
            let ord = curve.point_order_in_hasse(pt, p, h);
            let mut next_cands = Vec::new();
            for &n in &candidates {
                let target = if use_twist { 2 * (p + 1) - n } else { n };
                if target % ord == 0 {
                    next_cands.push(n);
                }
            }
            candidates = next_cands;
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback direct Legendre sum if rare ambiguity remains
        let mut cnt = 1u64;
        for x in 0..p {
            let leg = legendre(self.rhs(x), p);
            cnt = (cnt as i64 + 1 + leg as i64) as u64;
        }
        cnt
    }

    fn point_order_in_hasse(&self, pt: Point, p: u64, h: u64) -> u64 {
        if pt == Point::Inf {
            return 1;
        }
        let m = ((2.0 * h as f64).sqrt().ceil() as u64).max(2);
        let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..=m {
            table.entry(cur).or_insert(j);
            cur = self.add(cur, pt);
        }
        let giant_step = self.mul(m, pt);
        let neg_giant = self.neg(giant_step);
        let base_pt = self.mul(p + 1, pt);
        let steps = (h / m) + 2;

        let mut found_m: Option<u64> = None;
        let mut up = base_pt;
        let mut down = base_pt;
        for i in 0..=steps {
            if let Some(&j) = table.get(&up) {
                let cand = (p + 1) + i * m - j;
                if cand > 0 && self.mul(cand, pt) == Point::Inf {
                    found_m = Some(cand);
                    break;
                }
            }
            if let Some(&j) = table.get(&self.neg(up)) {
                let cand = (p + 1) + i * m + j;
                if cand > 0 && self.mul(cand, pt) == Point::Inf {
                    found_m = Some(cand);
                    break;
                }
            }
            if i > 0 {
                if let Some(&j) = table.get(&down) {
                    let cand = (p + 1).saturating_sub(i * m + j);
                    if cand > 0 && self.mul(cand, pt) == Point::Inf {
                        found_m = Some(cand);
                        break;
                    }
                }
                if let Some(&j) = table.get(&self.neg(down)) {
                    let cand = (p + 1) + j - i * m;
                    if cand > 0 && self.mul(cand, pt) == Point::Inf {
                        found_m = Some(cand);
                        break;
                    }
                }
            }
            up = self.add(up, giant_step);
            down = self.add(down, neg_giant);
        }
        let mut ord = found_m.expect("BSGS must find multiple of order in Hasse interval");
        // Factor ord and reduce to exact order
        let mut rem = ord;
        let mut d = 2u64;
        while d * d <= rem {
            while rem.is_multiple_of(d) {
                rem /= d;
                if self.mul(ord / d, pt) == Point::Inf {
                    ord /= d;
                }
            }
            d += if d == 2 { 1 } else { 2 };
        }
        if rem > 1 && self.mul(ord / rem, pt) == Point::Inf {
            ord /= rem;
        }
        ord
    }
}

/// Deterministically find `count` prime-order short Weierstrass curves over `bits`-bit primes,
/// all non-anomalous (`N != p`), ordinary (`j != 0, 1728`), and with `gcd(N, 3*5*7*11) = 1`.
pub fn generate_prime_order_curves(
    bits: u32,
    count: usize,
    seed: u64,
) -> Vec<(WeierstrassCurve, u64, Point)> {
    let mut rng = Rng::new(seed);
    let mut out = Vec::with_capacity(count);
    let lo = (1u64 << (bits - 1)) + 1;
    let span = 1u64 << (bits - 1);
    while out.len() < count {
        let p_cand = next_prime(lo + rng.gen_range(span - 32));
        if p_cand < lo || p_cand >= (1u64 << bits) {
            continue;
        }
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p_cand - 1);
            let b = 1 + rng.gen_range(p_cand - 1);
            let Some(curve) = WeierstrassCurve::new(p_cand, a, b) else {
                continue;
            };
            let j = curve.j_invariant();
            if j == 0 || j == 1728 % p_cand {
                continue;
            }
            let n = curve.order_exact();
            if n != p_cand && is_prime(n) && gcd_u64(n, 3 * 5 * 7 * 11) == 1 {
                let g = loop {
                    let pt = curve.random_point(&mut rng);
                    if pt != Point::Inf && curve.mul(n, pt) == Point::Inf {
                        break pt;
                    }
                };
                out.push((curve, n, g));
                break;
            }
        }
    }
    out
}

/// Deterministically find `count` cofactor-`ell` curves with `#E(F_p) = ell * N` (`N` prime,
/// `gcd(ell, N) = 1`, `p != 1 mod ell` so `E(F_p)[ell] ~= Z/ell Z` is cyclic of order `ell`),
/// returning `(curve, ell * N, generator_of_order_ell_N)`.
pub fn generate_cofactor_ell_curves(
    bits: u32,
    ell: u64,
    count: usize,
    seed: u64,
) -> Vec<(WeierstrassCurve, u64, u64, Point)> {
    let mut rng = Rng::new(seed);
    let mut out = Vec::with_capacity(count);
    let lo = (1u64 << (bits - 1)) + 1;
    let span = 1u64 << (bits - 1);
    while out.len() < count {
        let p_cand = next_prime(lo + rng.gen_range(span - 32));
        if p_cand < lo || p_cand >= (1u64 << bits) || p_cand % ell == 1 || p_cand.is_multiple_of(ell) {
            continue;
        }
        for _ in 0..128 {
            let a = 1 + rng.gen_range(p_cand - 1);
            let b = 1 + rng.gen_range(p_cand - 1);
            let Some(curve) = WeierstrassCurve::new(p_cand, a, b) else {
                continue;
            };
            let j = curve.j_invariant();
            if j == 0 || j == 1728 % p_cand {
                continue;
            }
            let ord = curve.order_exact();
            if ord % ell == 0 {
                let n = ord / ell;
                if is_prime(n) && n > ell && gcd_u64(n, ell) == 1 {
                    let g = loop {
                        let pt = curve.random_point(&mut rng);
                        if pt != Point::Inf
                            && curve.mul(n, pt) != Point::Inf
                            && curve.mul(ell, pt) != Point::Inf
                            && curve.mul(ord, pt) == Point::Inf
                        {
                            break pt;
                        }
                    };
                    out.push((curve, ord, n, g));
                    break;
                }
            }
        }
    }
    out
}

/// Montgomery curve `y^2 = x^3 + A x^2 + x` over F_p.
#[derive(Clone, Copy, Debug)]
pub struct MontgomeryCurve {
    pub p: u64,
    pub a: u64,
}

impl MontgomeryCurve {
    pub fn new(p: u64, a: u64) -> Option<Self> {
        let a = a % p;
        let a2 = mod_mul(a, a, p);
        if a2 == 4 % p {
            return None;
        }
        Some(Self { p, a })
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        mod_add(mod_add(x3, mod_mul(self.a, x2, p), p), x, p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => mod_mul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(
                        mod_add(
                            mod_mul(3, mod_mul(x1, x1, p), p),
                            mod_mul(2, mod_mul(self.a, x1, p), p),
                            p,
                        ),
                        1,
                        p,
                    );
                    let den = mod_mul(2, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("2y != 0"), p);
                    let x3 = mod_sub(mod_sub(mod_sub(mod_mul(lam, lam, p), self.a, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("x2 != x1"), p);
                    let x3 = mod_sub(mod_sub(mod_sub(mod_mul(lam, lam, p), self.a, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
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

    /// Affine x-only doubling: x([2]U) = (u^2 - 1)^2 / (4 u (u^2 + A u + 1)).
    pub fn x_dbl(&self, u: u64) -> Option<u64> {
        let p = self.p;
        let u2 = mod_mul(u, u, p);
        let num = mod_sub(u2, 1, p);
        let num = mod_mul(num, num, p);
        let inner = mod_add(mod_add(u2, mod_mul(self.a, u, p), p), 1, p);
        let den = mod_mul(mod_mul(4, u, p), inner, p);
        let inv = mod_inv(den, p)?;
        Some(mod_mul(num, inv, p))
    }

    /// Affine x-only differential addition: x(U+V) = (u*v - 1)^2 / (x_diff * (u - v)^2).
    pub fn x_add(&self, u: u64, v: u64, x_diff: u64) -> Option<u64> {
        let p = self.p;
        let uv1 = mod_sub(mod_mul(u, v, p), 1, p);
        let num = mod_mul(uv1, uv1, p);
        let diff = mod_sub(u, v, p);
        let den = mod_mul(x_diff, mod_mul(diff, diff, p), p);
        let inv = mod_inv(den, p)?;
        Some(mod_mul(num, inv, p))
    }

    /// Exact x-only Montgomery ladder computing x([2^b + delta]P) starting from (x(P), x([2]P)).
    pub fn x_ladder_shifted(&self, x_p: u64, b: usize, delta: u64) -> Option<u64> {
        let mut r0 = x_p;
        let mut r1 = self.x_dbl(x_p)?;
        for step in 0..b {
            let bit = (delta >> (b - 1 - step)) & 1;
            if bit == 0 {
                let nr0 = self.x_dbl(r0)?;
                let nr1 = self.x_add(r0, r1, x_p)?;
                r0 = nr0;
                r1 = nr1;
            } else {
                let nr0 = self.x_add(r0, r1, x_p)?;
                let nr1 = self.x_dbl(r1)?;
                r0 = nr0;
                r1 = nr1;
            }
        }
        Some(r0)
    }

    pub fn order_exact(&self) -> u64 {
        let p = self.p;
        let mut cnt = 1u64;
        for x in 0..p {
            let leg = legendre(self.rhs(x), p);
            cnt = (cnt as i64 + 1 + leg as i64) as u64;
        }
        cnt
    }
}

/// Find a deterministic Montgomery curve over a `bits`-bit prime with `#E(F_p) = 4 * N`
/// (`N` prime, `N > 2^10`) and a base point `P` of exact prime order `N`.
pub fn generate_montgomery_prime_subgroup_curve(
    bits: u32,
    seed: u64,
) -> (MontgomeryCurve, u64, Point) {
    let mut rng = Rng::new(seed);
    let lo = (1u64 << (bits - 1)) + 1;
    let span = 1u64 << (bits - 1);
    loop {
        let p = next_prime(lo + rng.gen_range(span - 32));
        if p < lo || p >= (1u64 << bits) {
            continue;
        }
        for a_try in 3..400u64 {
            let Some(curve) = MontgomeryCurve::new(p, a_try) else {
                continue;
            };
            let ord = curve.order_exact();
            if ord % 4 == 0 {
                let n = ord / 4;
                if is_prime(n) && n > (1u64 << 9) {
                    for x in 2..p {
                        if let Some(y) = sqrt_mod(curve.rhs(x), p) {
                            let pt = curve.mul(4, Point::Affine(x, y));
                            if pt != Point::Inf && curve.mul(n, pt) == Point::Inf {
                                return (curve, n, pt);
                            }
                        }
                    }
                }
            }
        }
    }
}
