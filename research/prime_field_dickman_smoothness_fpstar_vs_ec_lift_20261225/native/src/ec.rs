#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::arith::{add_mod, inv_mod, is_prime_u64, isqrt_u64, mul_mod, sqrt_mod, sub_mod};
use crate::prng::SplitMix64;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const INF: Point = Point {
        x: 0,
        y: 0,
        inf: true,
    };

    #[inline]
    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let p = self.p;
        let lhs = mul_mod(pt.y, pt.y, p);
        let x2 = mul_mod(pt.x, pt.x, p);
        let x3 = mul_mod(x2, pt.x, p);
        let ax = mul_mod(self.a, pt.x, p);
        let rhs = add_mod(add_mod(x3, ax, p), self.b, p);
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::new(pt.x, self.p - pt.y)
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        let p = self.p;
        let x2 = mul_mod(pt.x, pt.x, p);
        let num = add_mod(add_mod(add_mod(x2, x2, p), x2, p), self.a, p);
        let den = add_mod(pt.y, pt.y, p);
        let Some(inv_den) = inv_mod(den, p) else {
            return Point::INF;
        };
        let lam = mul_mod(num, inv_den, p);
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), pt.x, p), pt.x, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(pt.x, x3, p), p), pt.y, p);
        Point::new(x3, y3)
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double(p1);
            }
            return Point::INF;
        }
        let p = self.p;
        let dy = sub_mod(p2.y, p1.y, p);
        let dx = sub_mod(p2.x, p1.x, p);
        let Some(inv_dx) = inv_mod(dx, p) else {
            return Point::INF;
        };
        let lam = mul_mod(dy, inv_dx, p);
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
        Point::new(x3, y3)
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    /// Montgomery batch affine addition: computes out[i] = a[i] + b[i].
    /// Returns (fmuls, finvs) for exact ops30 accounting.
    pub fn batch_add(&self, a: &[Point], b: &[Point], out: &mut [Point]) -> (u64, u64) {
        let n = a.len();
        debug_assert_eq!(n, b.len());
        debug_assert_eq!(n, out.len());
        let p = self.p;

        let mut dens = Vec::with_capacity(n);
        let mut idxs = Vec::with_capacity(n);
        let mut fmuls = 0u64;
        let mut finvs = 0u64;

        for i in 0..n {
            let pa = a[i];
            let pb = b[i];
            if pa.inf || pb.inf || pa.x == pb.x {
                out[i] = self.add(pa, pb);
                if !pa.inf && !pb.inf && pa.x == pb.x && pa.y == pb.y && pa.y != 0 {
                    fmuls += 4;
                    finvs += 1;
                }
            } else {
                let dx = sub_mod(pb.x, pa.x, p);
                dens.push(dx);
                idxs.push(i);
            }
        }

        let m = dens.len();
        if m == 0 {
            return (fmuls, finvs);
        }
        let mut prefix = vec![0u64; m];
        prefix[0] = dens[0];
        for k in 1..m {
            prefix[k] = mul_mod(prefix[k - 1], dens[k], p);
            fmuls += 1;
        }
        let mut inv_acc = inv_mod(prefix[m - 1], p).expect("nonzero batch denominator");
        finvs += 1;

        for k in (0..m).rev() {
            let inv_dx = if k == 0 {
                inv_acc
            } else {
                let res = mul_mod(inv_acc, prefix[k - 1], p);
                inv_acc = mul_mod(inv_acc, dens[k], p);
                fmuls += 2;
                res
            };
            let i = idxs[k];
            let pa = a[i];
            let pb = b[i];
            let dy = sub_mod(pb.y, pa.y, p);
            let lam = mul_mod(dy, inv_dx, p);
            let lam2 = mul_mod(lam, lam, p);
            let x3 = sub_mod(sub_mod(lam2, pa.x, p), pb.x, p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(pa.x, x3, p), p), pa.y, p);
            fmuls += 3;
            out[i] = Point::new(x3, y3);
        }
        (fmuls, finvs)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        let p = self.p;
        loop {
            let x = rng.gen_range(p);
            let x2 = mul_mod(x, x, p);
            let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(self.a, x, p), p), self.b, p);
            if let Some(y) = sqrt_mod(rhs, p) {
                let y = if (rng.next_u64() & 1) == 1 && y != 0 {
                    p - y
                } else {
                    y
                };
                return Point::new(x, y);
            }
        }
    }
}

/// Fast Hasse-interval BSGS point counting for a curve over prime p <= 2^40.
/// Returns Some(order) when a unique order in [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]
/// annihilates a random point and is prime.
fn find_prime_order_bsgs(curve: &Curve, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let p = curve.p;
    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = (isqrt_u64(width) + 1).max(2);

    let pt = curve.random_point(rng);
    if pt.inf {
        return None;
    }

    // Baby steps: j*pt for j in 0..=m, keyed by x-coordinate
    let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 2);
    let mut cur = Point::INF;
    for j in 0..=m {
        if !cur.inf {
            baby.entry(cur.x).or_default().push((cur.y, j));
        } else {
            baby.entry(u64::MAX).or_default().push((0, j));
        }
        cur = curve.add(cur, pt);
    }

    // Giant steps: center at p+1, step size 2*m covering +/- (two_sqrt)
    let step = curve.mul(2 * m, pt);
    let base_k = p + 1;
    let mut candidates: Vec<u64> = Vec::new();
    let max_i = (two_sqrt / (2 * m)) + 2;

    let base_pt = curve.mul(base_k, pt);
    // Check i = 0 and +/- i
    let mut pos_pt = base_pt;
    let mut neg_pt = base_pt;
    for i in 0..=max_i {
        let checks = if i == 0 {
            vec![(base_k, pos_pt)]
        } else {
            vec![
                (base_k + i * 2 * m, pos_pt),
                (base_k.saturating_sub(i * 2 * m), neg_pt),
            ]
        };
        for (k_center, g_pt) in checks {
            if g_pt.inf {
                if k_center >= lo && k_center <= hi {
                    candidates.push(k_center);
                }
            } else if let Some(list) = baby.get(&g_pt.x) {
                for &(by, j) in list {
                    let cand = if by == g_pt.y {
                        // k_center*pt = j*pt => (k_center - j)*pt = O
                        k_center.saturating_sub(j)
                    } else {
                        // k_center*pt = -j*pt => (k_center + j)*pt = O
                        k_center + j
                    };
                    if cand >= lo && cand <= hi {
                        candidates.push(cand);
                    }
                }
            }
        }
        pos_pt = curve.add(pos_pt, step);
        neg_pt = curve.add(neg_pt, curve.neg(step));
    }

    candidates.sort_unstable();
    candidates.dedup();
    // Filter candidates that actually annihilate pt AND a second independent point pt2,
    // and check primality.
    let pt2 = curve.random_point(rng);
    let mut valid = Vec::new();
    for &n in &candidates {
        if n > 3 && is_prime_u64(n) && curve.mul(n, pt).inf && curve.mul(n, pt2).inf {
            valid.push(n);
        }
    }
    if valid.len() == 1 {
        let n = valid[0];
        let g = loop {
            let cand = curve.random_point(rng);
            if !cand.inf && curve.mul(n, cand).inf {
                break cand;
            }
        };
        return Some((n, g));
    }
    None
}

/// Deterministically finds a certified prime-order short Weierstrass curve E(F_p)
/// over the exact given prime p.
pub fn find_prime_order_curve(p: u64, rng: &mut SplitMix64) -> Curve {
    loop {
        let a = rng.gen_range_inclusive(1, p - 1);
        let b = rng.gen_range_inclusive(1, p - 1);
        // Check non-singular: 4a^3 + 27b^2 != 0 mod p
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
        if disc == 0 {
            continue;
        }
        let tmp = Curve {
            p,
            a,
            b,
            order: 0,
            g: Point::INF,
        };
        if let Some((order, g)) = find_prime_order_bsgs(&tmp, rng) {
            // Confirm order != p (non-anomalous ordinary prime-order curve)
            if order != p {
                return Curve { p, a, b, order, g };
            }
        }
    }
}
