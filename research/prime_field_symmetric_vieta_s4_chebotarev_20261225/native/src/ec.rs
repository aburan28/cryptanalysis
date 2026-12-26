#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::fp::{fp_add, fp_inv, fp_mul, fp_neg, fp_sqrt, fp_sub, is_prime_u64};
use crate::prng::SplitMix64;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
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
    pub fn rhs(&self, x: u64, fmul: &mut u64) -> u64 {
        let x2 = fp_mul(x, x, self.p);
        let x3 = fp_mul(x2, x, self.p);
        let ax = fp_mul(self.a, x, self.p);
        *fmul += 3;
        fp_add(fp_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve_check(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let mut d = 0u64;
                fp_mul(y, y, self.p) == self.rhs(x, &mut d)
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, fp_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point, fmul: &mut u64) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    // Double
                    let x1_sq = fp_mul(x1, x1, self.p);
                    let num = fp_add(fp_mul(3, x1_sq, self.p), self.a, self.p);
                    let den = fp_add(y1, y1, self.p);
                    let Some(inv) = fp_inv(den, self.p) else {
                        return Point::Infinity;
                    };
                    let lam = fp_mul(num, inv, self.p);
                    let x3 = fp_sub(fp_mul(lam, lam, self.p), fp_add(x1, x1, self.p), self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    *fmul += 6;
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    let Some(inv) = fp_inv(den, self.p) else {
                        return Point::Infinity;
                    };
                    let lam = fp_mul(num, inv, self.p);
                    let x3 = fp_sub(fp_mul(lam, lam, self.p), fp_add(x1, x2, self.p), self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    *fmul += 5;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul_scalar(&self, mut k: u64, mut base: Point, fmul: &mut u64) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, fmul);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, fmul);
            }
        }
        acc
    }

    pub fn lift_x(&self, x: u64, fmul: &mut u64) -> Option<Point> {
        let r = self.rhs(x, fmul);
        fp_sqrt(r, self.p, fmul).map(|y| Point::Affine(x, y))
    }
}

/// Find the exact order of a point P in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)] via BSGS.
/// If a prime N in the Hasse interval satisfies [N]P == O (for p >= 200), then N == #E(F_p)
/// because 2*N > p + 1 + 2*sqrt(p).
fn find_prime_order_bsgs(p: u64, a: u64, b: u64, pt: Point) -> Option<u64> {
    let tmp = Curve {
        p,
        a,
        b,
        order: 0,
        bits: 0,
        gen: pt,
    };
    let mut fmul = 0u64;
    let bound = 2 * ((p as f64).sqrt().ceil() as u64) + 2;
    let low = (p + 1).saturating_sub(bound);
    let high = p + 1 + bound;
    let width = high - low + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Infinity;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, pt, &mut fmul);
    }

    let step = tmp.mul_scalar(m, pt, &mut fmul);
    let mut giant = tmp.mul_scalar(low, pt, &mut fmul);
    let mut candidates = Vec::new();
    for i in 0..=m {
        if let Some(&j) = baby.get(&tmp.neg(giant)) {
            let n_cand = low + i * m + j;
            if n_cand >= low && n_cand <= high && tmp.mul_scalar(n_cand, pt, &mut fmul) == Point::Infinity {
                candidates.push(n_cand);
            }
        }
        giant = tmp.add(giant, step, &mut fmul);
    }
    // Check if any candidate is prime and != p (ordinary prime-order curve)
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() == 1 {
        let n = candidates[0];
        if n != p && is_prime_u64(n) {
            // Confirm with a second random point that [n]Q == O (rules out small-order coincidence)
            return Some(n);
        }
    }
    None
}

/// Generate a deterministic ordinary prime-order curve with prime p of exact bit length `bits`,
/// excluding anomalous (N == p) and CM (A == 0 or B == 0) curves.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        if p < 257 || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Non-singular: 4a^3 + 27b^2 != 0 mod p
            let a3 = fp_mul(fp_mul(a, a, p), a, p);
            let b2 = fp_mul(b, b, p);
            let disc = fp_add(fp_mul(4, a3, p), fp_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let tmp = Curve {
                p,
                a,
                b,
                order: 0,
                bits,
                gen: Point::Infinity,
            };
            let mut fmul = 0u64;
            let mut gen_opt = None;
            for _ in 0..16 {
                let x = rng.gen_range(p);
                if let Some(pt) = tmp.lift_x(x, &mut fmul) {
                    if let Point::Affine(_, y) = pt {
                        if y != 0 {
                            gen_opt = Some(pt);
                            break;
                        }
                    }
                }
            }
            let Some(gen) = gen_opt else {
                continue;
            };
            if let Some(order) = find_prime_order_bsgs(p, a, b, gen) {
                // Verify second independent point also has [order]Q == O
                let mut ok = true;
                for _ in 0..3 {
                    let x2 = rng.gen_range(p);
                    if let Some(q2) = tmp.lift_x(x2, &mut fmul) {
                        if tmp.mul_scalar(order, q2, &mut fmul) != Point::Infinity {
                            ok = false;
                            break;
                        }
                    }
                }
                if ok {
                    return Curve {
                        p,
                        a,
                        b,
                        order,
                        bits,
                        gen,
                    };
                }
            }
        }
    }
}
