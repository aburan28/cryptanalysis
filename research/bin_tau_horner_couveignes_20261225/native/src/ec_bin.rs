//! Exact elliptic curve arithmetic over GF(2^n) (Koblitz and ordinary curves),
//! subgroup generator selection, Frobenius eigenvalue, and modular linear algebra mod r.

use crate::gf2n::{Gf2n, SplitMix64};
use std::collections::HashMap;

#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum Point {
    Inf,
    Aff(u32, u32),
}

#[derive(Clone, Debug)]
pub struct BinaryCurve {
    pub name: String,
    pub is_koblitz: bool,
    pub field: Gf2n,
    pub a: u32,
    pub b: u32,
    pub group_order: u64,
    pub cofactor: u64,
    pub r: u64,
    pub gen: Point,
    /// On Koblitz curves: tau(G) = [lambda_phi] G; on ordinary curves: [2] G (lambda_phi = 2).
    pub lambda_phi: u64,
}

impl BinaryCurve {
    pub fn is_on_curve(&self, p: Point) -> bool {
        match p {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = self.field.sq(y) ^ self.field.mul(x, y);
                let x2 = self.field.sq(x);
                let x3 = self.field.mul(x2, x);
                let rhs = x3 ^ self.field.mul(self.a, x2) ^ self.b;
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, y ^ x),
        }
    }

    #[inline]
    pub fn double(&self, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Aff(0, _) => Point::Inf,
            Point::Aff(x, y) => {
                let lam = x ^ self.field.mul(y, self.field.inv(x));
                let x3 = self.field.sq(lam) ^ lam ^ self.a;
                let y3 = self.field.sq(x) ^ self.field.mul(lam ^ 1, x3);
                Point::Aff(x3, y3)
            }
        }
    }

    #[inline]
    pub fn add(&self, p: Point, q: Point) -> Point {
        match (p, q) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p);
                    } else {
                        return Point::Inf;
                    }
                }
                let lam = self.field.mul(y1 ^ y2, self.field.inv(x1 ^ x2));
                let x3 = self.field.sq(lam) ^ lam ^ x1 ^ x2 ^ self.a;
                let y3 = self.field.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                Point::Aff(x3, y3)
            }
        }
    }

    #[inline]
    pub fn sub(&self, p: Point, q: Point) -> Point {
        self.add(p, self.neg(q))
    }

    pub fn scalar_mul(&self, p: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        let mut base = p;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    /// Frobenius endomorphism tau(x, y) = (x^2, y^2) (valid on Koblitz curves over F_2).
    #[inline]
    pub fn frobenius(&self, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(self.field.sq(x), self.field.sq(y)),
        }
    }

    /// The Horner map phi: tau on Koblitz curves, doubling [2] on ordinary curves.
    #[inline]
    pub fn horner_step(&self, p: Point) -> Point {
        if self.is_koblitz {
            self.frobenius(p)
        } else {
            self.double(p)
        }
    }

    /// Lift x != 0 to the unique canonical point on the curve with Tr(y/x) == 0, if x is valid.
    /// Since n is odd, Tr(y/x) == 0 commutes with Frobenius tau and picks exactly one of {P, -P}.
    pub fn lift_canonical(&self, x: u32) -> Option<Point> {
        if x == 0 {
            return None;
        }
        let inv_x = self.field.inv(x);
        let inv_x2 = self.field.sq(inv_x);
        let rhs = x ^ self.a ^ self.field.mul(self.b, inv_x2);
        let z = self.field.solve_quad(rhs)?;
        // Choose z or z ^ 1 so that Tr(z) == 0.
        let z_canon = if self.field.trace(z) == 0 { z } else { z ^ 1 };
        let y = self.field.mul(x, z_canon);
        let pt = Point::Aff(x, y);
        debug_assert!(self.is_on_curve(pt));
        Some(pt)
    }

    /// Build Koblitz curve E_a / GF(2^n): y^2 + x y = x^3 + a x^2 + 1.
    pub fn koblitz(n: usize, a: u32) -> Self {
        let field = Gf2n::new(n);
        let order = koblitz_order(n, a);
        let (cofactor, r) = largest_prime_factor_split(order);
        assert!(is_prime(r), "Koblitz subgroup order r={r} must be prime");
        assert!(cofactor == 2 || cofactor == 4, "Unexpected Koblitz cofactor {cofactor}");
        let mut curve = Self {
            name: format!("K{n}_a{a}"),
            is_koblitz: true,
            field,
            a,
            b: 1,
            group_order: order,
            cofactor,
            r,
            gen: Point::Inf,
            lambda_phi: 0,
        };
        // Find deterministic generator G of prime order r.
        for x in 1u32..=curve.field.mask {
            if let Some(p) = curve.lift_canonical(x) {
                let g = curve.scalar_mul(p, cofactor);
                if g != Point::Inf && curve.scalar_mul(g, r) == Point::Inf {
                    curve.gen = g;
                    break;
                }
            }
        }
        assert_ne!(curve.gen, Point::Inf);
        // Compute exact Frobenius eigenvalue lambda_tau mod r:
        // lambda^2 + (-1)^{1-a} * lambda + 2 == 0 (mod r) and [lambda] G == tau(G).
        let tau_g = curve.frobenius(curve.gen);
        let lam = compute_koblitz_lambda(&curve, tau_g);
        assert_eq!(curve.scalar_mul(curve.gen, lam), tau_g);
        assert_eq!(mod_pow(lam, n as u64, r), 1);
        curve.lambda_phi = lam;
        curve
    }

    /// Build a deterministic size-matched ordinary non-Koblitz binary curve over GF(2^n)
    /// with b not in {0, 1}, cofactor in {2, 4}, prime subgroup order r close to target_r.
    pub fn ordinary_matched(n: usize, seed: u64, target_r: u64) -> Self {
        let field = Gf2n::new(n);
        let mut rng = SplitMix64::new(seed ^ ((n as u64) << 32));
        let q = 1u64 << n;
        let hasse_bound = (2.0 * (q as f64).sqrt()).ceil() as u64 + 4;
        for _attempt in 0..20_000 {
            let b = ((rng.next_u64() as u32) & field.mask).max(2);
            if b <= 1 {
                continue;
            }
            let a = (rng.next_u64() & 1) as u32;
            let mut probe = Self {
                name: format!("Ord{n}_b{b:x}"),
                is_koblitz: false,
                field: field.clone(),
                a,
                b,
                group_order: 0,
                cofactor: 1,
                r: 1,
                gen: Point::Inf,
                lambda_phi: 2,
            };
            // Find a point P on the curve.
            let mut p0 = Point::Inf;
            for offset in 1u32..256 {
                let x = ((rng.next_u64() as u32 ^ offset) & field.mask).max(1);
                if let Some(pt) = probe.lift_canonical(x) {
                    p0 = pt;
                    break;
                }
            }
            if p0 == Point::Inf {
                continue;
            }
            // Fast BSGS on Hasse interval to find exact order of P0.
            let Some(order_cand) = bsgs_hasse_order(&probe, p0, q + 1, hasse_bound) else {
                continue;
            };
            // Verify full curve order on a second independent point.
            let (cofactor, r) = largest_prime_factor_split(order_cand);
            if cofactor != 2 && cofactor != 4 {
                continue;
            }
            if !is_prime(r) {
                continue;
            }
            // Size match within 25% of target_r.
            let diff = r.abs_diff(target_r);
            if diff * 4 > target_r {
                continue;
            }
            let g = probe.scalar_mul(p0, cofactor);
            if g == Point::Inf || probe.scalar_mul(g, r) != Point::Inf {
                continue;
            }
            // Cross-check a second point kills order_cand.
            let mut verified_second = false;
            for offset in 1u32..128 {
                let x = (offset.wrapping_mul(131) & field.mask).max(1);
                if let Some(pt) = probe.lift_canonical(x) {
                    if probe.scalar_mul(pt, order_cand) == Point::Inf {
                        verified_second = true;
                    } else {
                        verified_second = false;
                        break;
                    }
                }
            }
            if !verified_second {
                continue;
            }
            probe.group_order = order_cand;
            probe.cofactor = cofactor;
            probe.r = r;
            probe.gen = g;
            probe.lambda_phi = 2 % r;
            return probe;
        }
        panic!("Failed to find ordinary curve over GF(2^{n})");
    }
}

pub fn koblitz_order(n: usize, a: u32) -> u64 {
    let t1: i128 = if a == 0 { -1 } else { 1 };
    let mut t_prev: i128 = 2;
    let mut t_curr: i128 = t1;
    for _ in 2..=n {
        let next = t1 * t_curr - 2 * t_prev;
        t_prev = t_curr;
        t_curr = next;
    }
    ((1i128 << n) + 1 - t_curr) as u64
}

fn bsgs_hasse_order(curve: &BinaryCurve, p: Point, center: u64, bound: u64) -> Option<u64> {
    let m = ((2.0 * (bound as f64)).sqrt().ceil() as u64).max(2);
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, p);
    }
    let step = curve.scalar_mul(p, m);
    let neg_step = curve.neg(step);
    let base = curve.scalar_mul(p, center);
    // Search center + i*m - j and center - i*m + j.
    let mut g_pos = base;
    let mut g_neg = base;
    let max_i = bound / m + 2;
    let mut candidates = Vec::new();
    for i in 0..=max_i {
        if let Some(&j) = baby.get(&g_pos) {
            if let Some(ord) = (center + i * m).checked_sub(j) {
                if ord > 0 && curve.scalar_mul(p, ord) == Point::Inf {
                    candidates.push(ord);
                }
            }
        }
        if let Some(&j) = baby.get(&curve.neg(g_pos)) {
            let ord = center + i * m + j;
            if curve.scalar_mul(p, ord) == Point::Inf {
                candidates.push(ord);
            }
        }
        if i > 0 {
            if let Some(&j) = baby.get(&g_neg) {
                if let Some(ord) = center.checked_sub(i * m + j) {
                    if ord > 0 && curve.scalar_mul(p, ord) == Point::Inf {
                        candidates.push(ord);
                    }
                }
            }
            if let Some(&j) = baby.get(&curve.neg(g_neg)) {
                if let Some(ord) = (center + j).checked_sub(i * m) {
                    if ord > 0 && curve.scalar_mul(p, ord) == Point::Inf {
                        candidates.push(ord);
                    }
                }
            }
        }
        g_pos = curve.add(g_pos, step);
        g_neg = curve.add(g_neg, neg_step);
    }
    // Filter candidates within Hasse interval, prefer largest (full curve order).
    candidates.retain(|&o| o.abs_diff(center) <= bound && (o % 2 == 0));
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() == 1 {
        Some(candidates[0])
    } else {
        candidates.into_iter().rev().find(|&o| {
            let (c, r) = largest_prime_factor_split(o);
            (c == 2 || c == 4) && is_prime(r)
        })
    }
}

fn compute_koblitz_lambda(curve: &BinaryCurve, tau_g: Point) -> u64 {
    let r = curve.r;
    // Solve lam^2 + s*lam + 2 == 0 (mod r), where s = 1 if a==0 else -1.
    // Discriminant D = 1 - 8 = -7 mod r.
    let neg7 = (r - (7 % r)) % r;
    let sqrt_d = mod_sqrt(neg7, r).expect("r must split -7 for Koblitz curve");
    let inv2 = r.div_ceil(2);
    let minus_s = if curve.a == 0 { r - 1 } else { 1 };
    let cand1 = ((minus_s + sqrt_d) % r * inv2) % r;
    let cand2 = ((minus_s + r - sqrt_d) % r * inv2) % r;
    if curve.scalar_mul(curve.gen, cand1) == tau_g {
        cand1
    } else {
        assert_eq!(curve.scalar_mul(curve.gen, cand2), tau_g);
        cand2
    }
}

pub fn largest_prime_factor_split(mut n: u64) -> (u64, u64) {
    let orig = n;
    let mut largest = 1u64;
    let mut d = 2u64;
    while d * d <= n {
        while n.is_multiple_of(d) {
            largest = largest.max(d);
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        largest = largest.max(n);
    }
    (orig / largest, largest)
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u128;
    let mut b = (base as u128) % (m as u128);
    let mm = m as u128;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = (acc * b) % mm;
        }
        b = (b * b) % mm;
        exp >>= 1;
    }
    base = acc as u64;
    base
}

pub fn mod_inv(a: u64, m: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(m));
    mod_pow(a % m, m - 2, m)
}

/// Tonelli-Shanks square root mod odd prime p.
fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = ((t as u128 * t as u128) % p as u128) as u64;
        while tt != 1 {
            tt = ((tt as u128 * tt as u128) % p as u128) as u64;
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % p as u128) as u64;
        t = ((t as u128 * c as u128) % p as u128) as u64;
        r = ((r as u128 * b as u128) % p as u128) as u64;
    }
    Some(r)
}

/// Incremental exact echelon basis modulo prime `r` for relation rows over `ncols` variables
/// plus 2 right-hand-side columns `(a, b)` representing `sum c_j x_j == a + b * k (mod r)`.
/// Whenever a row reduces to zero in the first `ncols` columns with non-zero `b`, we solve `k = -a/b mod r`!
#[derive(Clone, Debug)]
pub struct IncrementalModSolver {
    pub ncols: usize,
    pub r: u64,
    /// pivot_col -> normalized row of length `ncols + 2` (entries in `0..r`).
    pivots: Vec<Option<Vec<u64>>>,
    pub rank: usize,
    pub la_ops: u64,
}

impl IncrementalModSolver {
    pub fn new(ncols: usize, r: u64) -> Self {
        Self {
            ncols,
            r,
            pivots: vec![None; ncols],
            rank: 0,
            la_ops: 0,
        }
    }

    /// Insert a sparse relation `(entries: &[(col, coeff)], a, b)` meaning
    /// `sum coeff * log(P_col) == a + b * log(Q) (mod r)`.
    /// Returns `Some(k)` if a nontrivial linear dependency yields `log(Q) = k (mod r)`,
    /// along with a boolean indicating whether the relation increased matrix rank.
    pub fn insert_relation(
        &mut self,
        entries: &[(usize, u64)],
        a: u64,
        b: u64,
    ) -> (bool, Option<u64>) {
        let r = self.r;
        let mut row = vec![0u64; self.ncols + 2];
        for &(col, c) in entries {
            row[col] = (row[col] + (c % r)) % r;
        }
        row[self.ncols] = a % r;
        row[self.ncols + 1] = b % r;

        for col in 0..self.ncols {
            let coeff = row[col];
            if coeff == 0 {
                continue;
            }
            if let Some(ref piv) = self.pivots[col] {
                for j in col..(self.ncols + 2) {
                    if piv[j] != 0 {
                        let sub = ((coeff as u128 * piv[j] as u128) % r as u128) as u64;
                        row[j] = if row[j] >= sub {
                            row[j] - sub
                        } else {
                            row[j] + r - sub
                        };
                        self.la_ops += 1;
                    }
                }
            } else {
                let inv = mod_inv(coeff, r);
                for v in &mut row[col..(self.ncols + 2)] {
                    if *v != 0 {
                        *v = ((*v as u128 * inv as u128) % r as u128) as u64;
                        self.la_ops += 1;
                    }
                }
                self.pivots[col] = Some(row);
                self.rank += 1;
                return (true, None);
            }
        }
        // All factor-base columns vanished => 0 == a' + b' * k (mod r) => k == -a' / b' mod r.
        let ap = row[self.ncols];
        let bp = row[self.ncols + 1];
        if bp != 0 {
            let neg_ap = if ap == 0 { 0 } else { r - ap };
            let k = ((neg_ap as u128 * mod_inv(bp, r) as u128) % r as u128) as u64;
            return (false, Some(k));
        }
        (false, None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn koblitz_and_ordinary_curves_valid() {
        assert_eq!(koblitz_order(17, 0), 4 * 137 * 239);
        for &(n, a) in &[(17usize, 1u32), (19, 0), (19, 1), (23, 0), (23, 1)] {
            let k = BinaryCurve::koblitz(n, a);
            assert!(k.is_on_curve(k.gen));
            assert_eq!(k.scalar_mul(k.gen, k.r), Point::Inf);
            if a == 1 {
                let ord = BinaryCurve::ordinary_matched(n, 490101, k.r);
                assert!(ord.is_on_curve(ord.gen));
                assert_eq!(ord.scalar_mul(ord.gen, ord.r), Point::Inf);
                assert!(ord.b > 1);
            }
        }
    }
}
