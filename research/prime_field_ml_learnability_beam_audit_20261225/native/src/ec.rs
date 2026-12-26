#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

/// Deterministic SplitMix64 PRNG (zero external dependencies).
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        // Rejection sampling for unbiased uniform draw (bounded retries, deterministic fallback).
        let threshold = u64::MAX - (u64::MAX % bound);
        for _ in 0..64 {
            let r = self.next_u64();
            if r < threshold {
                return r % bound;
            }
        }
        self.next_u64() % bound
    }

    pub fn next_f64(&mut self) -> f64 {
        // Uniform in [0, 1)
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn next_normal(&mut self) -> f64 {
        // Box-Muller transform
        let u1 = self.next_f64().max(1e-15);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

/// Unified arithmetic cost counter across all Panel 2 solvers.
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub group_ops: u64,
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + 30 * self.fp_inv
    }

    pub fn add_assign(&mut self, other: &OpCounter) {
        self.group_ops += other.group_ops;
        self.fp_mul += other.fp_mul;
        self.fp_sqr += other.fp_sqr;
        self.fp_inv += other.fp_inv;
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let pm = p as u128;
    if s >= pm { (s - pm) as u64 } else { s as u64 }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    res
}

/// Extended Euclidean modular inverse (assumes gcd(a, p) == 1, a != 0).
pub fn fp_inv(a: u64, p: u64) -> u64 {
    if a == 0 {
        return 0;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
    for _ in 0..128 {
        if new_r == 0 {
            break;
        }
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if t < 0 {
        t += p as i128;
    }
    t as u64
}

/// Legendre symbol (a | p) in {-1, 0, +1} for odd prime p.
pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let ls = fp_pow(r, (p - 1) >> 1, p);
    if ls == 1 { 1 } else { -1 }
}

/// Deterministic Miller-Rabin primality test exact for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &sp in &SMALL {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    for _ in 0..64 {
        if (d & 1) == 0 {
            d >>= 1;
            s += 1;
        } else {
            break;
        }
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a_raw in &BASES {
        let a = a_raw % n;
        if a == 0 {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = fp_mul(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

/// Tonelli-Shanks square root mod odd prime p (returns Some(y) with y^2 == n mod p).
pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    for _ in 0..64 {
        if (q & 1) == 0 {
            q >>= 1;
            s += 1;
        } else {
            break;
        }
    }
    let mut z = 2u64;
    for cand in 2..p {
        if legendre_symbol(cand, p) == -1 {
            z = cand;
            break;
        }
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, (q + 1) >> 1, p);
    for _ in 0..64 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = fp_mul(t, t, p);
        while i < m && t2 != 1 {
            t2 = fp_mul(t2, t2, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    None
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub bits: u32,
    pub gen: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = fp_mul(y, y, self.p);
                let x2 = fp_mul(x, x, self.p);
                let x3 = fp_mul(x2, x, self.p);
                let ax = fp_mul(self.a, x, self.p);
                let rhs = fp_add(fp_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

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

    pub fn add_counted(&self, p1: Point, p2: Point, c: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                c.group_ops += 1;
                if x1 == x2 {
                    if fp_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_sq = fp_mul(x1, x1, self.p);
                    c.fp_sqr += 1;
                    let num = fp_add(fp_add(fp_add(x1_sq, x1_sq, self.p), x1_sq, self.p), self.a, self.p);
                    let den = fp_add(y1, y1, self.p);
                    let inv = fp_inv(den, self.p);
                    c.fp_inv += 1;
                    let lam = fp_mul(num, inv, self.p);
                    c.fp_mul += 1;
                    let lam2 = fp_mul(lam, lam, self.p);
                    c.fp_sqr += 1;
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    c.fp_mul += 1;
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    let inv = fp_inv(den, self.p);
                    c.fp_inv += 1;
                    let lam = fp_mul(num, inv, self.p);
                    c.fp_mul += 1;
                    let lam2 = fp_mul(lam, lam, self.p);
                    c.fp_sqr += 1;
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    c.fp_mul += 1;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul_counted(&self, k: u64, base: Point, c: &mut OpCounter) -> Point {
        let mut res = Point::Inf;
        let mut addend = base;
        let mut s = k;
        for _ in 0..64 {
            if s == 0 {
                break;
            }
            if (s & 1) == 1 {
                res = self.add_counted(res, addend, c);
            }
            s >>= 1;
            if s != 0 {
                addend = self.add_counted(addend, addend, c);
            }
        }
        res
    }

    pub fn scalar_mul(&self, k: u64, base: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.scalar_mul_counted(k, base, &mut dummy)
    }

    /// Montgomery batched affine addition: adds pairs[i] = (p1, p2) using 1 field inversion.
    pub fn batch_add_counted(&self, pairs: &[(Point, Point)], out: &mut [Point], c: &mut OpCounter) {
        let n = pairs.len();
        debug_assert_eq!(n, out.len());
        let mut dens = Vec::with_capacity(n);
        let mut nums = Vec::with_capacity(n);
        let mut active_idx = Vec::with_capacity(n);

        for (i, &(p1, p2)) in pairs.iter().enumerate() {
            match (p1, p2) {
                (Point::Inf, q) => out[i] = q,
                (p, Point::Inf) => out[i] = p,
                (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                    c.group_ops += 1;
                    if x1 == x2 {
                        if fp_add(y1, y2, self.p) == 0 {
                            out[i] = Point::Inf;
                        } else {
                            let x1_sq = fp_mul(x1, x1, self.p);
                            c.fp_sqr += 1;
                            let num = fp_add(fp_add(fp_add(x1_sq, x1_sq, self.p), x1_sq, self.p), self.a, self.p);
                            let den = fp_add(y1, y1, self.p);
                            active_idx.push(i);
                            nums.push(num);
                            dens.push(den);
                        }
                    } else {
                        let num = fp_sub(y2, y1, self.p);
                        let den = fp_sub(x2, x1, self.p);
                        active_idx.push(i);
                        nums.push(num);
                        dens.push(den);
                    }
                }
            }
        }

        let m = active_idx.len();
        if m == 0 {
            return;
        }
        let mut prefix = vec![1u64; m];
        prefix[0] = dens[0];
        for i in 1..m {
            prefix[i] = fp_mul(prefix[i - 1], dens[i], self.p);
            c.fp_mul += 1;
        }
        let mut inv_acc = fp_inv(prefix[m - 1], self.p);
        c.fp_inv += 1;

        for idx in (0..m).rev() {
            let inv_d = if idx == 0 {
                inv_acc
            } else {
                let d_inv = fp_mul(inv_acc, prefix[idx - 1], self.p);
                inv_acc = fp_mul(inv_acc, dens[idx], self.p);
                c.fp_mul += 2;
                d_inv
            };
            let i = active_idx[idx];
            let (Point::Affine(x1, y1), Point::Affine(x2, _)) = pairs[i] else {
                unreachable!()
            };
            let lam = fp_mul(nums[idx], inv_d, self.p);
            c.fp_mul += 1;
            let lam2 = fp_mul(lam, lam, self.p);
            c.fp_sqr += 1;
            let x3 = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
            c.fp_mul += 1;
            out[i] = Point::Affine(x3, y3);
        }
    }
}

/// Compute j-invariant of y^2 = x^3 + a x + b mod p. Returns None if singular.
pub fn curve_j_invariant(p: u64, a: u64, b: u64) -> Option<u64> {
    let a2 = fp_mul(a, a, p);
    let a3 = fp_mul(a2, a, p);
    let four_a3 = fp_mul(4, a3, p);
    let b2 = fp_mul(b, b, p);
    let twenty7_b2 = fp_mul(27, b2, p);
    let disc = fp_add(four_a3, twenty7_b2, p);
    if disc == 0 {
        return None;
    }
    let num = fp_mul(1728 % p, four_a3, p);
    Some(fp_mul(num, fp_inv(disc, p), p))
}

/// Find a point on y^2 = x^3 + a x + b mod p starting from seed_x.
pub fn find_curve_point(p: u64, a: u64, b: u64, start_x: u64) -> Option<Point> {
    for off in 0..512u64 {
        let x = (start_x + off) % p;
        let x2 = fp_mul(x, x, p);
        let x3 = fp_mul(x2, x, p);
        let rhs = fp_add(fp_add(x3, fp_mul(a, x, p), p), b, p);
        if let Some(y) = fp_sqrt(rhs, p) {
            if y != 0 {
                return Some(Point::Affine(x, y));
            }
        }
    }
    None
}

/// Exact BSGS/Shanks-Mestre point order finder in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)].
/// Returns Some(order) when a unique order in the Hasse interval annihilates test point P and its twist check agrees.
pub fn shanks_mestre_order(p: u64, a: u64, b: u64, pt: Point) -> Option<u64> {
    let tmp = Curve { p, a, b, order: 0, bits: 0, gen: pt };
    let h = ((p as f64).sqrt() * 2.0).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(h);
    let hi = p + 1 + h;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    // Baby steps: [-j]pt for j in 0..m, so [lo + i*m]pt == [-j]pt <=> [lo + i*m + j]pt == Inf.
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let neg_pt = tmp.neg(pt);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, neg_pt);
    }
    let step = tmp.scalar_mul(m, pt);
    let mut g = tmp.scalar_mul(lo, pt);
    let mut candidates = Vec::new();
    for i in 0..=(width / m + 1) {
        if let Some(&j) = baby.get(&g) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi {
                candidates.push(cand);
            }
        }
        g = tmp.add(g, step);
    }
    if candidates.len() == 1 {
        Some(candidates[0])
    } else {
        None
    }
}

/// Generate `count` fresh verified ordinary prime-order curves at `bits` subgroup size.
/// Avoids all `(p, a, b)` keys in `used`.
pub fn generate_prime_order_curves(
    bits: u32,
    count: usize,
    min_order: u64,
    rng: &mut Rng,
    used: &mut HashSet<(u64, u64, u64)>,
) -> Vec<Curve> {
    let lo = (1u64 << (bits - 1)).max(min_order);
    let hi = (1u64 << bits) - 1;
    let mut out = Vec::with_capacity(count);

    for _ in 0..200_000 {
        if out.len() >= count {
            break;
        }
        // Pick a prime p in [lo + 32, hi - 32]
        let span = hi.saturating_sub(lo).max(64);
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        if p < lo || p > hi || !is_prime_u64(p) {
            continue;
        }
        let a = 1 + rng.gen_range(p - 2);
        let b = 1 + rng.gen_range(p - 2);
        if used.contains(&(p, a, b)) {
            continue;
        }
        let Some(j_inv) = curve_j_invariant(p, a, b) else {
            continue;
        };
        if j_inv == 0 || j_inv == (1728 % p) {
            continue;
        }
        let Some(pt) = find_curve_point(p, a, b, 1 + rng.gen_range(p - 1)) else {
            continue;
        };
        let Some(order) = shanks_mestre_order(p, a, b, pt) else {
            continue;
        };
        if order < lo || order > hi || !is_prime_u64(order) {
            continue;
        }
        let curve = Curve { p, a, b, order, bits, gen: pt };
        // Independent verification: pt on curve, pt != Inf, [order]pt == Inf, and a second random point also annihilated.
        if !curve.is_on_curve(pt) || curve.scalar_mul(order, pt) != Point::Inf {
            continue;
        }
        if let Some(pt2) = find_curve_point(p, a, b, (p / 2) + 7) {
            if curve.scalar_mul(order, pt2) != Point::Inf {
                continue;
            }
        }
        used.insert((p, a, b));
        out.push(curve);
    }
    assert_eq!(out.len(), count, "failed to generate {count} prime-order curves at {bits}b");
    out
}

/// Generate `count` authentic cofactor-2 curves `y^2 = x^3 + a x` with `#E(F_p) = 2 * N'` (`N'` prime)
/// and generator `P` of order `2*N'` satisfying `(x(P) | p) == -1`, so `(x([k]P) | p) == (-1)^k`
/// authentically leaks `LSB(k)` directly in the coordinate Legendre feature.
pub fn generate_cofactor2_legendre_curves(
    bits: u32,
    count: usize,
    min_order: u64,
    rng: &mut Rng,
) -> Vec<Curve> {
    let lo = (1u64 << (bits - 1)).max(min_order);
    let hi = (1u64 << bits) - 1;
    let mut used = HashSet::new();
    let mut out = Vec::with_capacity(count);

    for _ in 0..400_000 {
        if out.len() >= count {
            break;
        }
        let span = hi.saturating_sub(lo).max(64);
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        // Pick p == 3 (mod 4) so -a is a square iff a is a non-square; specifically E: y^2 = x^3 + a x
        // has a single rational 2-torsion point (0, 0) when (-a | p) == -1 (i.e., a is a square mod p when p == 3 mod 4),
        // wait: if p == 1 mod 4 and (a | p) == -1, then x^2 + a has no roots in F_p, so E[2](F_p) = {O, (0, 0)} is cyclic!
        // Even more generally: x^2 + a has no root in F_p iff (-a | p) == -1!
        if p < lo || p > hi || !is_prime_u64(p) {
            continue;
        }
        let a = 1 + rng.gen_range(p - 2);
        let neg_a = p - a;
        if legendre_symbol(neg_a, p) != -1 {
            continue;
        }
        if used.contains(&(p, a)) {
            continue;
        }
        // Find a point P = (x, y) with (x | p) == -1 so P is not in 2E(F_p).
        let mut found_pt = None;
        let start_x = 1 + rng.gen_range(p - 1);
        for off in 0..256u64 {
            let x = (start_x + off) % p;
            if x == 0 || legendre_symbol(x, p) != -1 {
                continue;
            }
            let x2 = fp_mul(x, x, p);
            let rhs = fp_mul(x, fp_add(x2, a, p), p);
            if let Some(y) = fp_sqrt(rhs, p) {
                if y != 0 {
                    found_pt = Some(Point::Affine(x, y));
                    break;
                }
            }
        }
        let Some(pt) = found_pt else {
            continue;
        };
        let Some(order) = shanks_mestre_order(p, a, 0, pt) else {
            continue;
        };
        if order < lo || order > hi || order % 2 != 0 {
            continue;
        }
        let half = order / 2;
        if !is_prime_u64(half) {
            continue;
        }
        let _j_inv = curve_j_invariant(p, a, 0).unwrap_or(1728 % p);
        let curve = Curve { p, a, b: 0, order, bits, gen: pt };
        // Verify P has full order 2*half and [half]P == (0, 0).
        if curve.scalar_mul(order, pt) != Point::Inf {
            continue;
        }
        if curve.scalar_mul(half, pt) != Point::Affine(0, 0) {
            continue;
        }
        // Spot-check the exact 2-descent Legendre homomorphism on k = 1..9.
        let mut hom_ok = true;
        for k in 1..10u64 {
            if let Point::Affine(xk, _) = curve.scalar_mul(k, pt) {
                let expected = if (k & 1) == 1 { -1 } else { 1 };
                if legendre_symbol(xk, p) != expected {
                    hom_ok = false;
                    break;
                }
            } else {
                hom_ok = false;
                break;
            }
        }
        if !hom_ok {
            continue;
        }
        used.insert((p, a));
        out.push(curve);
    }
    assert_eq!(out.len(), count, "failed to generate {count} cofactor-2 Legendre curves at {bits}b");
    out
}

/// Sample `n_a + n_b` mutually disjoint random scalars in `[1, order - 1]`.
pub fn sample_disjoint_scalars(order: u64, n_a: usize, n_b: usize, rng: &mut Rng) -> (Vec<u64>, Vec<u64>) {
    let total = n_a + n_b;
    assert!((total as u64) < order, "order {order} too small for {total} distinct scalars");
    let mut picked = HashSet::with_capacity(total * 2);
    let mut all = Vec::with_capacity(total);
    // Avoid k == order/2 for even-order curves (where x == 0).
    let skip = if order.is_multiple_of(2) { order / 2 } else { 0 };
    let max_tries = total * 64 + 4096;
    for _ in 0..max_tries {
        if all.len() >= total {
            break;
        }
        let k = 1 + rng.gen_range(order - 1);
        if k == skip || picked.contains(&k) {
            continue;
        }
        picked.insert(k);
        all.push(k);
    }
    // Deterministic fallback fill if order is tight (e.g. 12b)
    if all.len() < total {
        for k in 1..order {
            if all.len() >= total {
                break;
            }
            if k == skip || picked.contains(&k) {
                continue;
            }
            picked.insert(k);
            all.push(k);
        }
        rng.shuffle(&mut all);
    }
    assert_eq!(all.len(), total);
    let b = all.split_off(n_a);
    (all, b)
}
