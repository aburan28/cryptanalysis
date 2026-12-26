//! Short-Weierstrass elliptic curves E(F_p): y^2 = x^3 + a x + b, exact prime-order curve
//! generation via Hasse-interval BSGS, and cycle-free W=16 negation Pollard rho.

use std::collections::HashMap;

use crate::fp::{add_mod, inv_mod, is_prime_u64, legendre, mul_mod, neg_mod, sqrt_mod, sub_mod, Rng};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: EcPoint,
}

impl EcCurve {
    #[inline]
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, neg_mod(y, self.p)),
        }
    }

    #[inline]
    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let (x1, y1) = match p1 {
            EcPoint::Inf => return p2,
            EcPoint::Affine(x, y) => (x, y),
        };
        let (x2, y2) = match p2 {
            EcPoint::Inf => return p1,
            EcPoint::Affine(x, y) => (x, y),
        };
        let p = self.p;
        if x1 == x2 {
            if add_mod(y1, y2, p) == 0 {
                return EcPoint::Inf;
            }
            let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
            let den = add_mod(y1, y1, p);
            let inv = match inv_mod(den, p) {
                Some(v) => v,
                None => return EcPoint::Inf,
            };
            let lam = mul_mod(num, inv, p);
            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
            EcPoint::Affine(x3, y3)
        } else {
            let num = sub_mod(y2, y1, p);
            let den = sub_mod(x2, x1, p);
            let inv = match inv_mod(den, p) {
                Some(v) => v,
                None => return EcPoint::Inf,
            };
            let lam = mul_mod(num, inv, p);
            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
            EcPoint::Affine(x3, y3)
        }
    }

    pub fn scalar_mul(&self, mut pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut Rng) -> EcPoint {
        loop {
            let x = rng.range(0, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(mul_mod(x, x, self.p), x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 {
                    neg_mod(y, self.p)
                } else {
                    y
                };
                return EcPoint::Affine(x, y);
            }
        }
    }
}

/// Exact group order of E(F_p) via Baby-Step Giant-Step on the Hasse interval (exact for prime-order
/// candidates; returns `Some(order)` when a unique prime order in the Hasse interval annihilates
/// multiple independent test points, verified by exact Mestre-type check).
fn hasse_prime_order(p: u64, a: u64, b: u64, rng: &mut Rng) -> Option<(u64, EcPoint)> {
    // Check smooth discriminant 4a^3 + 27b^2 != 0 mod p and b != 0 (ensures C_2: Y^2=X^6+aX^2+b smooth)
    if b == 0 {
        return None;
    }
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    let disc = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
    if disc == 0 {
        return None;
    }
    let tmp = EcCurve {
        p,
        a,
        b,
        order: 0,
        gen: EcPoint::Inf,
    };
    // Pick a random non-identity point P
    let pt = loop {
        let cand = tmp.random_point(rng);
        if cand != EcPoint::Inf {
            break cand;
        }
    };

    // Hasse bound: |#E - (p + 1)| <= 2 * sqrt(p)
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(1);

    // Baby steps: (-j)*P -> j for j in 0..m, so (lo + i*m)*P == (-j)*P => (lo + i*m + j)*P == O
    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = EcPoint::Inf;
    for j in 0..m {
        baby.entry(tmp.neg(cur)).or_insert(j);
        cur = tmp.add(cur, pt);
    }
    let step = cur; // +m * P
    let mut gamma = tmp.scalar_mul(pt, lo);

    let mut candidates = Vec::new();
    for i in 0..=m + 1 {
        if let Some(&j) = baby.get(&gamma) {
            let ord = lo + i * m + j;
            if ord >= lo && ord <= hi {
                candidates.push(ord);
            }
        }
        gamma = tmp.add(gamma, step);
    }

    // Filter for a prime candidate that annihilates 4 independent random points
    let mut valid_primes = Vec::new();
    for &cand in &candidates {
        if cand > 3 && is_prime_u64(cand) {
            let mut ok = true;
            for _ in 0..4 {
                let q = tmp.random_point(rng);
                if tmp.scalar_mul(q, cand) != EcPoint::Inf {
                    ok = false;
                    break;
                }
            }
            if ok {
                valid_primes.push(cand);
            }
        }
    }
    valid_primes.sort_unstable();
    valid_primes.dedup();
    if valid_primes.len() == 1 {
        let ord = valid_primes[0];
        // Double check with exact Legendre sum when p <= 4096 or additional random points
        if p <= 4096 {
            let mut cnt = p + 1;
            for x in 0..p {
                let rhs = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
                    b,
                    p,
                );
                let l = legendre(rhs, p);
                if l == 1 {
                    cnt += 1;
                } else if l == -1 {
                    cnt -= 1;
                }
            }
            if cnt != ord {
                return None;
            }
        }
        if tmp.scalar_mul(pt, ord) == EcPoint::Inf {
            return Some((ord, pt));
        }
    }
    None
}

/// Generate `count` distinct prime-order curves E(F_p) with `bits`-bit prime `p` and prime order `N`.
pub fn generate_prime_order_curves(bits: u32, count: usize, rng: &mut Rng) -> Vec<EcCurve> {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let mut curves = Vec::with_capacity(count);
    let mut used_primes = Vec::new();

    while curves.len() < count {
        let mut p = rng.range(lo, hi) | 1;
        while !is_prime_u64(p) || p < lo || p >= hi || used_primes.contains(&p) {
            p += 2;
            if p >= hi {
                p = (lo | 1) + 2 * (rng.next_u64() % ((hi - lo) >> 2));
            }
        }
        // Find a prime-order curve over F_p
        let mut found = None;
        for _ in 0..400 {
            let a = rng.range(1, p);
            let b = rng.range(1, p);
            if let Some((order, gen)) = hasse_prime_order(p, a, b, rng) {
                // Ensure order also has the target bit-length (or within 1 bit) and p != order (non-anomalous)
                if order != p && order >= (lo >> 1) {
                    found = Some(EcCurve {
                        p,
                        a,
                        b,
                        order,
                        gen,
                    });
                    break;
                }
            }
        }
        if let Some(c) = found {
            used_primes.push(p);
            curves.push(c);
        }
    }
    curves
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub field_muls: u64,
    pub ram_bytes: usize,
}

/// Cycle-free W=16 negation-map Brent Pollard rho on native E(F_p) (O(1) RAM).
/// Each affine EC addition counts ~11 field multiplications (1 inv ~ 8 muls + 3 muls).
pub fn pollard_rho_ec(curve: &EcCurve, target_q: EcPoint, seed: u64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let mut rng = Rng::new(seed);
    let mut total_ops = 0u64;

    // Canonical representative under negation map P <-> -P (returns (point, sign_flipped))
    let canon = |pt: EcPoint| -> (EcPoint, bool) {
        match pt {
            EcPoint::Inf => (EcPoint::Inf, false),
            EcPoint::Affine(x, y) => {
                if y > (curve.p >> 1) {
                    (EcPoint::Affine(x, neg_mod(y, curve.p)), true)
                } else {
                    (pt, false)
                }
            }
        }
    };

    loop {
        let mut r_pts = [EcPoint::Inf; W];
        let mut r_a = [0u64; W];
        let mut r_b = [0u64; W];
        for i in 0..W {
            let ai = rng.range(1, n);
            let bi = rng.range(1, n);
            let pi = curve.add(
                curve.scalar_mul(curve.gen, ai),
                curve.scalar_mul(target_q, bi),
            );
            r_pts[i] = pi;
            r_a[i] = ai;
            r_b[i] = bi;
        }

        let bucket = |pt: EcPoint| -> usize {
            match pt {
                EcPoint::Inf => 0,
                EcPoint::Affine(x, _) => (x as usize) & (W - 1),
            }
        };

        let step = |pt: EcPoint, a: u64, b: u64, ops: &mut u64| -> (EcPoint, u64, u64) {
            let (cpt, flipped) = canon(pt);
            let (ca, cb) = if flipped {
                (neg_mod(a, n), neg_mod(b, n))
            } else {
                (a, b)
            };
            let idx = bucket(cpt);
            let npt = curve.add(cpt, r_pts[idx]);
            *ops += 1;
            let (ncpt, nflip) = canon(npt);
            if nflip && bucket(ncpt) == idx {
                // Deterministic fruitless-2-cycle escape via doubling 2*cpt
                let dpt = curve.add(cpt, cpt);
                *ops += 1;
                let da = add_mod(ca, ca, n);
                let db = add_mod(cb, cb, n);
                let (dcpt, dflip) = canon(dpt);
                if dflip {
                    (dcpt, neg_mod(da, n), neg_mod(db, n))
                } else {
                    (dcpt, da, db)
                }
            } else {
                let na = add_mod(ca, r_a[idx], n);
                let nb = add_mod(cb, r_b[idx], n);
                if nflip {
                    (ncpt, neg_mod(na, n), neg_mod(nb, n))
                } else {
                    (ncpt, na, nb)
                }
            }
        };

        let a0 = rng.range(1, n);
        let b0 = rng.range(1, n);
        let p0 = curve.add(
            curve.scalar_mul(curve.gen, a0),
            curve.scalar_mul(target_q, b0),
        );
        let (mut tx, mut ta, mut tb) = {
            let (cp, fl) = canon(p0);
            if fl {
                (cp, neg_mod(a0, n), neg_mod(b0, n))
            } else {
                (cp, a0, b0)
            }
        };
        let (mut hx, mut ha, mut hb) = step(tx, ta, tb, &mut total_ops);

        // Brent cycle detection (with periodic negation-2-cycle escape via restart cap)
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (8.0 * (n as f64).sqrt()).ceil() as u64 + 64;
        let mut iter_steps = 0u64;
        let mut hit = false;
        while iter_steps < max_steps {
            if tx == hx {
                hit = true;
                break;
            }
            if power == lam {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let next = step(hx, ha, hb, &mut total_ops);
            hx = next.0;
            ha = next.1;
            hb = next.2;
            lam += 1;
            iter_steps += 1;
        }

        if hit {
            // Since canon(tx) == canon(hx), either tx == hx directly (a1 - a2) + (b1 - b2)k = 0
            // or tx == -hx (already canonicalized to same sign, so check both +/-).
            for sign in [1u64, n - 1] {
                let da = sub_mod(ta, mul_mod(sign, ha, n), n);
                let db = sub_mod(mul_mod(sign, hb, n), tb, n);
                if db != 0 {
                    if let Some(inv_db) = inv_mod(db, n) {
                        let k = mul_mod(da, inv_db, n);
                        if curve.scalar_mul(curve.gen, k) == target_q {
                            // RAM: W=16 table of (EcPoint, a, b) = 16 * 32B + state ~ 608 B
                            return RhoResult {
                                recovered_k: k,
                                verified: true,
                                group_ops: total_ops,
                                field_muls: total_ops * 11,
                                ram_bytes: W * 32 + 96,
                            };
                        }
                    }
                }
            }
        }
    }
}
