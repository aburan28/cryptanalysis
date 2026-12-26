//! Prime-field E(F_p) and binary Koblitz E_a(F_{2^n}) elliptic curves with exact automorphism quotients.

use std::collections::HashMap;

use crate::arith::{
    add_mod, inv_mod, is_prime_u64, mul_mod, neg_mod, pow_mod, sqrt_mod_p, sub_mod, Gf2n,
};
use crate::rng::{KoblitzSpec, SplitMix64};

/// Generic curve interface used by Panels 2 & 3 so E(F_p) and Koblitz E_a(F_{2^n})
/// share identical 0LP/1LP/2LP, sparse Wiedemann, Pollard rho, and Kuhn-Struik engines.
pub type PoolPair<P> = (Vec<(u64, P)>, Vec<(u64, P)>);

pub trait EllipticGroup: Sync {
    type Point: Copy + Eq + std::fmt::Debug;

    fn id(&self) -> &str;
    fn family(&self) -> &str;
    fn order_r(&self) -> u64;
    fn aut_size(&self) -> u64;
    fn n_orb(&self) -> u64 {
        (self.order_r() - 1) / self.aut_size()
    }
    fn generator(&self) -> Self::Point;
    fn infinity(&self) -> Self::Point;
    fn is_infinity(&self, p: Self::Point) -> bool;
    fn is_on_curve(&self, p: Self::Point) -> bool;
    fn neg(&self, p: Self::Point) -> Self::Point;
    fn add(&self, p: Self::Point, q: Self::Point) -> Self::Point;
    fn double(&self, p: Self::Point) -> Self::Point;
    fn mul(&self, k: u64, p: Self::Point) -> Self::Point {
        let mut res = self.infinity();
        let mut cur = p;
        let mut e = k % self.order_r();
        while e > 0 {
            if (e & 1) != 0 {
                res = self.add(res, cur);
            }
            cur = self.double(cur);
            e >>= 1;
        }
        res
    }

    /// Canonicalize a non-infinity point P modulo Aut:
    /// returns (key, canon_point, coeff_mod_r) such that P == [coeff_mod_r] canon_point.
    /// Equivalently, canon_point == [coeff_mod_r^{-1}] P.
    fn canonicalize(&self, p: Self::Point) -> (u64, Self::Point, u64);

    /// Deterministic scalar-blind factor base B and disjoint large-prime pool L_1
    /// drawn strictly from canonical x-coordinates of points in <G>.
    fn build_canonical_pools(&self, b_len: usize, l_len: usize) -> PoolPair<Self::Point>;
}

// ============================================================================
// Prime-field E(F_p): y^2 = x^3 + a x + b (mod p), prime order r = #E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EpPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct EpCurve {
    pub id: String,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: EpPoint,
    pub bits: u32,
}

impl EpCurve {
    pub fn add_pt(&self, p1: EpPoint, p2: EpPoint) -> EpPoint {
        match (p1, p2) {
            (EpPoint::Inf, q) => q,
            (p, EpPoint::Inf) => p,
            (EpPoint::Affine(x1, y1), EpPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return EpPoint::Inf;
                    }
                    return self.double_pt(p1);
                }
                let num = sub_mod(y2, y1, self.p);
                let den = sub_mod(x2, x1, self.p);
                let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                EpPoint::Affine(x3, y3)
            }
        }
    }

    pub fn double_pt(&self, p1: EpPoint) -> EpPoint {
        match p1 {
            EpPoint::Inf => EpPoint::Inf,
            EpPoint::Affine(x1, y1) => {
                if y1 == 0 {
                    return EpPoint::Inf;
                }
                let x1_sq = mul_mod(x1, x1, self.p);
                let num = add_mod(mul_mod(3, x1_sq, self.p), self.a, self.p);
                let den = add_mod(y1, y1, self.p);
                let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                let x3 = sub_mod(mul_mod(lam, lam, self.p), add_mod(x1, x1, self.p), self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                EpPoint::Affine(x3, y3)
            }
        }
    }

    pub fn neg_pt(&self, pt: EpPoint) -> EpPoint {
        match pt {
            EpPoint::Inf => EpPoint::Inf,
            EpPoint::Affine(x, y) => EpPoint::Affine(x, neg_mod(y, self.p)),
        }
    }

    pub fn mul_pt(&self, mut k: u64, pt: EpPoint) -> EpPoint {
        let mut res = EpPoint::Inf;
        let mut cur = pt;
        while k > 0 {
            if (k & 1) != 0 {
                res = self.add_pt(res, cur);
            }
            cur = self.double_pt(cur);
            k >>= 1;
        }
        res
    }

    pub fn is_on_curve_pt(&self, pt: EpPoint) -> bool {
        match pt {
            EpPoint::Inf => true,
            EpPoint::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let rhs = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, self.p), x, self.p), mul_mod(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    fn random_point(&self, rng: &mut SplitMix64) -> EpPoint {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = add_mod(
                add_mod(mul_mod(mul_mod(x, x, self.p), x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                let y_pick = if (rng.next_u64() & 1) == 0 { y } else { neg_mod(y, self.p) };
                return EpPoint::Affine(x, y_pick);
            }
        }
    }
}

/// Fast O(p^{1/4}) Shanks-Mestre point counting on E(F_p), returning exact #E(F_p)
/// whenever a single prime in the Hasse interval annihilates test points (sufficient for prime-order filtering).
fn shanks_mestre_prime_order(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, EpPoint)> {
    let tmp = EpCurve {
        id: String::new(),
        p,
        a,
        b,
        r: 1,
        g: EpPoint::Inf,
        bits: 64 - p.leading_zeros(),
    };
    let h_bound = ((2.0 * (p as f64).sqrt()).floor() as u64) + 2;
    let lo = (p + 1).saturating_sub(h_bound);
    let hi = p + 1 + h_bound;
    let pt = tmp.random_point(rng);
    let m = ((2.0 * (h_bound as f64)).sqrt().ceil() as u64).max(4);
    let mut baby: HashMap<(u64, u64), u64> = HashMap::with_capacity((m as usize) * 2);
    let mut cur = EpPoint::Inf;
    for j in 0..=m {
        if let EpPoint::Affine(x, y) = cur {
            baby.entry((x, y)).or_insert(j);
        }
        cur = tmp.add_pt(cur, pt);
    }
    let m_pt = tmp.mul_pt(m, pt);
    let neg_m_pt = tmp.neg_pt(m_pt);
    let mut cands = Vec::new();
    let mut giant = tmp.mul_pt(lo, pt);
    let steps = (hi - lo) / m + 2;
    for i in 0..=steps {
        let base_k = lo + i * m;
        if giant == EpPoint::Inf && base_k >= lo && base_k <= hi {
            cands.push(base_k);
        } else if let EpPoint::Affine(gx, gy) = giant {
            // giant = [base_k]P. If giant == -[j]P => [base_k + j]P = O.
            if let Some(&j) = baby.get(&(gx, neg_mod(gy, p))) {
                let k = base_k + j;
                if k >= lo && k <= hi {
                    cands.push(k);
                }
            }
            // If giant == [j]P => [base_k - j]P = O.
            if let Some(&j) = baby.get(&(gx, gy)) {
                if base_k >= j {
                    let k = base_k - j;
                    if k >= lo && k <= hi {
                        cands.push(k);
                    }
                }
            }
        }
        giant = tmp.add_pt(giant, m_pt);
    }
    let _ = neg_m_pt;
    cands.sort_unstable();
    cands.dedup();
    // Filter for a UNIQUE prime candidate in Hasse interval that kills 5 random points
    let mut prime_cands: Vec<u64> = cands
        .into_iter()
        .filter(|&k| k != p && is_prime_u64(k) && tmp.mul_pt(k, pt) == EpPoint::Inf)
        .collect();
    if prime_cands.len() != 1 {
        return None;
    }
    let r = prime_cands.pop().unwrap();
    // Verify with 6 independent random points that [r]Q == Inf (exact order certification)
    for _ in 0..6 {
        let q = tmp.random_point(rng);
        if tmp.mul_pt(r, q) != EpPoint::Inf {
            return None;
        }
    }
    // Check that r is strictly inside Hasse interval and pt != Inf
    if pt == EpPoint::Inf {
        return None;
    }
    Some((r, pt))
}

pub fn generate_prime_order_ep_curve(id: String, bits: u32, rng: &mut SplitMix64) -> EpCurve {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let p = rng.gen_range_inclusive(lo, hi) | 1;
        if !is_prime_u64(p) || (64 - p.leading_zeros()) != bits {
            continue;
        }
        for _ in 0..64 {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            // Discriminant 4 a^3 + 27 b^2 != 0 mod p
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if let Some((r, g)) = shanks_mestre_prime_order(p, a, b, rng) {
                if (64 - r.leading_zeros()) == bits {
                    return EpCurve {
                        id,
                        p,
                        a,
                        b,
                        r,
                        g,
                        bits,
                    };
                }
            }
        }
    }
}

impl EllipticGroup for EpCurve {
    type Point = EpPoint;

    fn id(&self) -> &str {
        &self.id
    }
    fn family(&self) -> &str {
        "E(F_p)"
    }
    fn order_r(&self) -> u64 {
        self.r
    }
    fn aut_size(&self) -> u64 {
        2
    }
    fn generator(&self) -> EpPoint {
        self.g
    }
    fn infinity(&self) -> EpPoint {
        EpPoint::Inf
    }
    fn is_infinity(&self, p: EpPoint) -> bool {
        p == EpPoint::Inf
    }
    fn is_on_curve(&self, p: EpPoint) -> bool {
        self.is_on_curve_pt(p)
    }
    fn neg(&self, p: EpPoint) -> EpPoint {
        self.neg_pt(p)
    }
    fn add(&self, p: EpPoint, q: EpPoint) -> EpPoint {
        self.add_pt(p, q)
    }
    fn double(&self, p: EpPoint) -> EpPoint {
        self.double_pt(p)
    }

    fn canonicalize(&self, pt: EpPoint) -> (u64, EpPoint, u64) {
        match pt {
            EpPoint::Inf => panic!("cannot canonicalize Inf"),
            EpPoint::Affine(x, y) => {
                let ny = neg_mod(y, self.p);
                if y <= ny {
                    (x, EpPoint::Affine(x, y), 1)
                } else {
                    (x, EpPoint::Affine(x, ny), self.r - 1)
                }
            }
        }
    }

    fn build_canonical_pools(&self, b_len: usize, l_len: usize) -> (Vec<(u64, EpPoint)>, Vec<(u64, EpPoint)>) {
        let total = b_len + l_len;
        let mut all = Vec::with_capacity(total);
        for x in 1..self.p {
            let rhs = add_mod(
                add_mod(mul_mod(mul_mod(x, x, self.p), x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                let ny = neg_mod(y, self.p);
                let cy = y.min(ny);
                let pt = EpPoint::Affine(x, cy);
                // Exclude 2-torsion (none since r is odd prime) and generator itself
                if cy > 0 && pt != self.g && self.neg_pt(pt) != self.g {
                    all.push((x, pt));
                    if all.len() == total {
                        break;
                    }
                }
            }
        }
        assert_eq!(all.len(), total, "insufficient canonical points on {}", self.id);
        let l_pool = all.split_off(b_len);
        (all, l_pool)
    }
}

// ============================================================================
// Binary Koblitz Curve E_a(F_{2^n}): y^2 + x y = x^3 + a x^2 + 1, Aut = <-1, tau>
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KobPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct KoblitzCurve {
    pub id: String,
    pub field: Gf2n,
    pub a: u64,
    pub cofactor: u64,
    pub r: u64,
    pub g: KobPoint,
    /// Frobenius eigenvalue lambda_tau mod r: tau(G) == [lambda_tau] G
    pub lambda_tau: u64,
    /// Precomputed lambda_tau^{-j} mod r for j in 0..n
    pub inv_lambda_pows: Vec<u64>,
}

impl KoblitzCurve {
    pub fn from_spec(spec: &KoblitzSpec) -> Self {
        let field = Gf2n::new(spec.n, spec.poly);
        let a = spec.a as u64;
        // Find a generator of the prime-order subgroup of order r
        let mut g = KobPoint::Inf;
        for x in 1..(1u64 << spec.n) {
            // y^2 + x y = x^3 + a x^2 + 1  =>  (y/x)^2 + (y/x) = x + a + 1/x^2
            let x2 = field.sq(x);
            let rhs = field.add(field.add(x, a), field.inv(x2));
            if let Some(z) = field.solve_quadratic(rhs) {
                let y = field.mul(x, z);
                let raw = KobPoint::Affine(x, y);
                let cand = Self::mul_raw(field, a, spec.cofactor, raw);
                if cand != KobPoint::Inf && Self::mul_raw(field, a, spec.r, cand) == KobPoint::Inf {
                    g = cand;
                    break;
                }
            }
        }
        assert_ne!(g, KobPoint::Inf, "failed to find Koblitz generator for {}", spec.id);

        // Find exact Frobenius eigenvalue lambda_tau satisfying lambda^2 - mu*lambda + 2 == 0 mod r
        // where mu = +1 if a == 1 else -1
        let r = spec.r;
        let disc = sub_mod(1, 8 % r, r); // 1 - 8 = -7 mod r
        let sq = sqrt_mod_p(disc, r).expect("-7 must be QR mod r for Koblitz");
        let inv2 = inv_mod(2, r).unwrap();
        let mu = if a == 1 { 1 } else { r - 1 };
        let l1 = mul_mod(add_mod(mu, sq, r), inv2, r);
        let l2 = mul_mod(sub_mod(mu, sq, r), inv2, r);
        let tau_g = Self::frob_raw(field, g);
        let lambda_tau = if Self::mul_raw(field, a, l1, g) == tau_g {
            l1
        } else if Self::mul_raw(field, a, l2, g) == tau_g {
            l2
        } else {
            panic!("Frobenius eigenvalue mismatch on {}", spec.id);
        };
        assert_eq!(pow_mod(lambda_tau, spec.n as u64, r), 1);

        let inv_lam = inv_mod(lambda_tau, r).unwrap();
        let mut inv_lambda_pows = Vec::with_capacity(spec.n as usize);
        let mut cur = 1u64;
        for _ in 0..spec.n {
            inv_lambda_pows.push(cur);
            cur = mul_mod(cur, inv_lam, r);
        }

        Self {
            id: spec.id.clone(),
            field,
            a,
            cofactor: spec.cofactor,
            r,
            g,
            lambda_tau,
            inv_lambda_pows,
        }
    }

    #[inline]
    fn frob_raw(field: Gf2n, pt: KobPoint) -> KobPoint {
        match pt {
            KobPoint::Inf => KobPoint::Inf,
            KobPoint::Affine(x, y) => KobPoint::Affine(field.sq(x), field.sq(y)),
        }
    }

    #[inline]
    fn neg_raw(pt: KobPoint) -> KobPoint {
        match pt {
            KobPoint::Inf => KobPoint::Inf,
            KobPoint::Affine(x, y) => KobPoint::Affine(x, x ^ y),
        }
    }

    #[inline]
    fn double_raw(field: Gf2n, a: u64, pt: KobPoint) -> KobPoint {
        match pt {
            KobPoint::Inf => KobPoint::Inf,
            KobPoint::Affine(x1, y1) => {
                if x1 == 0 {
                    return KobPoint::Inf;
                }
                let lam = x1 ^ field.mul(y1, field.inv(x1));
                let x3 = field.sq(lam) ^ lam ^ a;
                let y3 = field.sq(x1) ^ field.mul(lam ^ 1, x3);
                KobPoint::Affine(x3, y3)
            }
        }
    }

    #[inline]
    fn add_raw(field: Gf2n, a: u64, p1: KobPoint, p2: KobPoint) -> KobPoint {
        match (p1, p2) {
            (KobPoint::Inf, q) => q,
            (p, KobPoint::Inf) => p,
            (KobPoint::Affine(x1, y1), KobPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if (y1 ^ y2) == x1 {
                        return KobPoint::Inf;
                    }
                    return Self::double_raw(field, a, p1);
                }
                let lam = field.mul(y1 ^ y2, field.inv(x1 ^ x2));
                let x3 = field.sq(lam) ^ lam ^ x1 ^ x2 ^ a;
                let y3 = field.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                KobPoint::Affine(x3, y3)
            }
        }
    }

    fn mul_raw(field: Gf2n, a: u64, mut k: u64, pt: KobPoint) -> KobPoint {
        let mut res = KobPoint::Inf;
        let mut cur = pt;
        while k > 0 {
            if (k & 1) != 0 {
                res = Self::add_raw(field, a, res, cur);
            }
            cur = Self::double_raw(field, a, cur);
            k >>= 1;
        }
        res
    }
}

impl EllipticGroup for KoblitzCurve {
    type Point = KobPoint;

    fn id(&self) -> &str {
        &self.id
    }
    fn family(&self) -> &str {
        "E_a(F_{2^n})"
    }
    fn order_r(&self) -> u64 {
        self.r
    }
    fn aut_size(&self) -> u64 {
        2 * (self.field.n as u64)
    }
    fn generator(&self) -> KobPoint {
        self.g
    }
    fn infinity(&self) -> KobPoint {
        KobPoint::Inf
    }
    fn is_infinity(&self, p: KobPoint) -> bool {
        p == KobPoint::Inf
    }
    fn is_on_curve(&self, pt: KobPoint) -> bool {
        match pt {
            KobPoint::Inf => true,
            KobPoint::Affine(x, y) => {
                let lhs = self.field.sq(y) ^ self.field.mul(x, y);
                let x2 = self.field.sq(x);
                let x3 = self.field.mul(x2, x);
                let rhs = x3 ^ (if self.a == 1 { x2 } else { 0 }) ^ 1;
                lhs == rhs
            }
        }
    }
    fn neg(&self, p: KobPoint) -> KobPoint {
        Self::neg_raw(p)
    }
    fn add(&self, p: KobPoint, q: KobPoint) -> KobPoint {
        Self::add_raw(self.field, self.a, p, q)
    }
    fn double(&self, p: KobPoint) -> KobPoint {
        Self::double_raw(self.field, self.a, p)
    }

    /// Canonicalize P modulo <-1, tau>:
    /// Find unique j in 0..n minimizing x^{2^j}, and pick y_c = min(y^{2^j}, x^{2^j} ^ y^{2^j}).
    /// Since tau^j(P) = s * P_canon (s in {+1, -1}), we have P = s * lambda_tau^{-j} * P_canon.
    fn canonicalize(&self, pt: KobPoint) -> (u64, KobPoint, u64) {
        match pt {
            KobPoint::Inf => panic!("cannot canonicalize Inf"),
            KobPoint::Affine(mut x, mut y) => {
                let mut best_x = x;
                let mut best_y = y;
                let mut best_j = 0usize;
                for j in 1..(self.field.n as usize) {
                    x = self.field.sq(x);
                    y = self.field.sq(y);
                    if x < best_x {
                        best_x = x;
                        best_y = y;
                        best_j = j;
                    }
                }
                let ny = best_x ^ best_y;
                let (cy, neg_sign) = if best_y <= ny {
                    (best_y, false)
                } else {
                    (ny, true)
                };
                let base_coeff = self.inv_lambda_pows[best_j];
                let coeff = if neg_sign {
                    neg_mod(base_coeff, self.r)
                } else {
                    base_coeff
                };
                (best_x, KobPoint::Affine(best_x, cy), coeff)
            }
        }
    }

    fn build_canonical_pools(
        &self,
        b_len: usize,
        l_len: usize,
    ) -> (Vec<(u64, KobPoint)>, Vec<(u64, KobPoint)>) {
        let total = b_len + l_len;
        let mut seen = HashMap::with_capacity(total * 2);
        let (g_key, _, _) = self.canonicalize(self.g);
        seen.insert(g_key, ());
        let mut all = Vec::with_capacity(total);
        for x in 1..(1u64 << self.field.n) {
            let x2 = self.field.sq(x);
            let rhs = self.field.add(self.field.add(x, self.a), self.field.inv(x2));
            if let Some(z) = self.field.solve_quadratic(rhs) {
                let y = self.field.mul(x, z);
                let raw = KobPoint::Affine(x, y);
                // Project onto prime-order subgroup <G> via [cofactor]
                let sub = Self::mul_raw(self.field, self.a, self.cofactor, raw);
                if sub == KobPoint::Inf {
                    continue;
                }
                let (key, cpt, _) = self.canonicalize(sub);
                if seen.insert(key, ()).is_none() {
                    all.push((key, cpt));
                    if all.len() == total {
                        break;
                    }
                }
            }
        }
        assert_eq!(all.len(), total, "insufficient canonical orbits on {}", self.id);
        let l_pool = all.split_off(b_len);
        (all, l_pool)
    }
}
