//! Short Weierstrass elliptic curves E(F_p): y^2 = x^3 + a*x + b.

use crate::arith::{
    add_mod, factor_u64, gcd_u64, inv_mod, is_prime, mul_mod, neg_mod, pow_mod, sqrt_mod_p,
    sub_mod, SplitMix64,
};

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
    pub n: u64,         // prime subgroup order
    pub group_ord: u64, // full #E(F_p)
    pub cofactor: u64,  // #E(F_p) / n
    pub g: Point,       // generator of order n
    pub bits: u32,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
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
        let mut dummy = 0u64;
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn add_counted(&self, p1: Point, p2: Point, fmuls: &mut u64) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(add_mod(add_mod(x1_sq, x1_sq, self.p), x1_sq, self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x1, self.p);
                    let dx = sub_mod(x1, x3, self.p);
                    let y3 = sub_mod(mul_mod(lam, dx, self.p), y1, self.p);
                    *fmuls += 4;
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let dx = sub_mod(x1, x3, self.p);
                    let y3 = sub_mod(mul_mod(lam, dx, self.p), y1, self.p);
                    *fmuls += 3;
                    Point::Affine(x3, y3)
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

    pub fn mul_counted(&self, mut k: u64, mut base: Point, fmuls: &mut u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, fmuls);
            }
            base = self.add_counted(base, base, fmuls);
            k >>= 1;
        }
        acc
    }

    /// Evaluate the chord/tangent line through p1, p2 at target q in F_p (raw Miller line).
    pub fn raw_miller_line_eval(&self, p1: Point, p2: Point, q: Point) -> u64 {
        match (p1, p2, q) {
            (Point::Affine(x1, y1), Point::Affine(x2, y2), Point::Affine(xq, yq)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return sub_mod(xq, x1, self.p);
                    }
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(add_mod(add_mod(x1_sq, x1_sq, self.p), x1_sq, self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    if let Some(inv) = inv_mod(den, self.p) {
                        let lam = mul_mod(num, inv, self.p);
                        sub_mod(sub_mod(yq, y1, self.p), mul_mod(lam, sub_mod(xq, x1, self.p), self.p), self.p)
                    } else {
                        sub_mod(xq, x1, self.p)
                    }
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    if let Some(inv) = inv_mod(den, self.p) {
                        let lam = mul_mod(num, inv, self.p);
                        sub_mod(sub_mod(yq, y1, self.p), mul_mod(lam, sub_mod(xq, x1, self.p), self.p), self.p)
                    } else {
                        sub_mod(xq, x1, self.p)
                    }
                }
            }
            _ => 0,
        }
    }

    /// Verify gcd(N, p^d - 1) == 1 for all 1 <= d <= max_d.
    pub fn has_no_small_embedding_degree(&self, max_d: u32) -> bool {
        let mut pd = 1u64;
        let p_mod_n = self.p % self.n;
        for _d in 1..=max_d {
            pd = mul_mod(pd, p_mod_n, self.n);
            let diff = sub_mod(pd, 1, self.n);
            if gcd_u64(self.n, diff) != 1 {
                return false;
            }
        }
        true
    }

    /// Exact multiplicative order ord_N(p) (exact embedding degree k_emb).
    pub fn embedding_degree(&self) -> u64 {
        let p_mod_n = self.p % self.n;
        if p_mod_n == 0 {
            return 0;
        }
        let mut ord = self.n - 1;
        for q in factor_u64(self.n - 1) {
            while ord.is_multiple_of(q) && pow_mod(p_mod_n, ord / q, self.n) == 1 {
                ord /= q;
            }
        }
        ord
    }
}

/// Exact quadratic-residue lookup table over F_p: leg[r] = (r | p) in {-1, 0, +1}.
pub fn build_legendre_table(p: u64) -> Vec<i8> {
    let mut tab = vec![-1i8; p as usize];
    tab[0] = 0;
    let half = (p - 1) >> 1;
    for y in 1..=half {
        let sq = mul_mod(y, y, p) as usize;
        tab[sq] = 1;
    }
    tab
}

/// Exact point count #E(F_p) = p + 1 + sum_{x=0}^{p-1} (x^3 + a*x + b | p) using precomputed QR table.
pub fn count_points_with_table(p: u64, a: u64, b: u64, leg: &[i8]) -> u64 {
    let mut sum: i64 = 0;
    let pu = p as u128;
    let au = a as u128;
    let bu = b as u128;
    for x in 0..p {
        let xu = x as u128;
        let x2 = (xu * xu) % pu;
        let rhs = ((x2 * xu + au * xu + bu) % pu) as usize;
        sum += leg[rhs] as i64;
    }
    ((p as i64) + 1 + sum) as u64
}

/// Exact point count #E(F_p) = p + 1 + sum_{x=0}^{p-1} (x^3 + a*x + b | p).
pub fn count_points(p: u64, a: u64, b: u64) -> u64 {
    let leg = build_legendre_table(p);
    count_points_with_table(p, a, b, &leg)
}

pub fn random_prime(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << (bits - 1)) - 1;
    loop {
        let cand = lo | (rng.next_u64() & mask) | 1;
        if cand > 3 && is_prime(cand) {
            return cand;
        }
    }
}

/// Generate a cold prime-order E(F_p) curve with #E(F_p) = N prime, N != p,
/// and optionally requiring no small embedding degree up to min_no_embed_d.
pub fn generate_prime_order_curve(
    bits: u32,
    min_no_embed_d: u32,
    rng: &mut SplitMix64,
) -> Curve {
    loop {
        let p = random_prime(bits, rng);
        let leg = build_legendre_table(p);
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Discriminant 4a^3 + 27b^2 != 0 mod p
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let n = count_points_with_table(p, a, b, &leg);
            if n == p || !is_prime(n) {
                continue;
            }
            // Find generator G != Inf
            let mut g = Point::Inf;
            for x in 0..p {
                let x2 = mul_mod(x, x, p);
                let x3 = mul_mod(x2, x, p);
                let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
                if let Some(y) = sqrt_mod_p(rhs, p) {
                    if y != 0 {
                        g = Point::Affine(x, y);
                        break;
                    }
                }
            }
            if g == Point::Inf {
                continue;
            }
            let curve = Curve {
                p,
                a,
                b,
                n,
                group_ord: n,
                cofactor: 1,
                g,
                bits,
            };
            debug_assert_eq!(curve.mul(n, g), Point::Inf);
            if min_no_embed_d == 0 || curve.has_no_small_embedding_degree(min_no_embed_d) {
                return curve;
            }
        }
    }
}

/// Generate a supersingular k = 2 curve E(F_p): y^2 = x^3 + x with p == 3 (mod 4),
/// #E(F_p) = p + 1 = 4 * c * N, prime subgroup order N of `bits` bits, and generator G of order N.
pub fn generate_supersingular_k2_curve(bits: u32, rng: &mut SplitMix64, used_n: &[u64]) -> Curve {
    loop {
        let n = random_prime(bits, rng);
        if used_n.contains(&n) {
            continue;
        }
        // Try small cofactor multipliers c = 1..=64 so p = 4*c*N - 1 is prime (always == 3 mod 4)
        for c in 1u64..=64 {
            let p_plus_1 = 4u64.saturating_mul(c).saturating_mul(n);
            let p = p_plus_1 - 1;
            if !is_prime(p) {
                continue;
            }
            debug_assert_eq!(p % 4, 3);
            let cofactor = 4 * c;
            // Find point of exact order N on y^2 = x^3 + x
            let tmp_curve = Curve {
                p,
                a: 1,
                b: 0,
                n,
                group_ord: p + 1,
                cofactor,
                g: Point::Inf,
                bits,
            };
            let mut found_g = Point::Inf;
            for offset in 1..200u64 {
                let x = (rng.next_u64().wrapping_add(offset)) % p;
                if x == 0 {
                    continue;
                }
                let rhs = add_mod(mul_mod(mul_mod(x, x, p), x, p), x, p);
                if let Some(y) = sqrt_mod_p(rhs, p) {
                    if y == 0 {
                        continue;
                    }
                    let pt = Point::Affine(x, y);
                    let cand = tmp_curve.mul(cofactor, pt);
                    if cand != Point::Inf && tmp_curve.mul(n, cand) == Point::Inf {
                        found_g = cand;
                        break;
                    }
                }
            }
            if found_g != Point::Inf {
                let mut curve = tmp_curve;
                curve.g = found_g;
                debug_assert_eq!(curve.embedding_degree(), 2);
                return curve;
            }
        }
    }
}
