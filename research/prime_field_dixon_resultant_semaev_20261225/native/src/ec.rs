#![forbid(unsafe_code)]

//! Synthetic prime-order elliptic curves E(F_p) and cycle-free W=16 Pollard rho.

use crate::fp::{FpCtx, SplitMix64};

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
    pub order: u64,
    pub gen: Point,
}

pub fn mod_mul_u64(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul_u64(acc, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul_u64(base, base, m);
        }
    }
    acc
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &q in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul_u64(x, x, n);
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

/// Exact point count |E(F_p)| via Legendre symbol sum (fast for p <= 2^19).
pub fn count_curve_order(p: u64, a: u64, b: u64) -> u64 {
    let half = (p - 1) / 2;
    let mut total = 1u64; // point at infinity
    for x in 0..p {
        let x2 = mod_mul_u64(x, x, p);
        let x3 = mod_mul_u64(x2, x, p);
        let ax = mod_mul_u64(a, x, p);
        let rhs = (x3 + ax + b) % p;
        if rhs == 0 {
            total += 1;
        } else if mod_pow_u64(rhs, half, p) == 1 {
            total += 2;
        }
    }
    total
}

impl Curve {
    pub fn add(&self, p1: Point, p2: Point, ctx: &mut FpCtx) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if ctx.add(y1, y2) == 0 {
                        return Point::Inf;
                    }
                    let x1_sq = ctx.sqr(x1);
                    let three_x1_sq = ctx.mul(3 % self.p, x1_sq);
                    let num = ctx.add(three_x1_sq, self.a);
                    let den = ctx.add(y1, y1);
                    let inv_den = ctx.inv(den);
                    let lam = ctx.mul(num, inv_den);
                    let lam2 = ctx.sqr(lam);
                    let x3 = ctx.sub(ctx.sub(lam2, x1), x2);
                    let dx = ctx.sub(x1, x3);
                    let lam_dx = ctx.mul(lam, dx);
                    let y3 = ctx.sub(lam_dx, y1);
                    Point::Affine(x3, y3)
                } else {
                    let num = ctx.sub(y2, y1);
                    let den = ctx.sub(x2, x1);
                    let inv_den = ctx.inv(den);
                    let lam = ctx.mul(num, inv_den);
                    let lam2 = ctx.sqr(lam);
                    let x3 = ctx.sub(ctx.sub(lam2, x1), x2);
                    let dx = ctx.sub(x1, x3);
                    let lam_dx = ctx.mul(lam, dx);
                    let y3 = ctx.sub(lam_dx, y1);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, p: Point, mut k: u64, ctx: &mut FpCtx) -> Point {
        let mut acc = Point::Inf;
        let mut base = p;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ctx);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ctx);
            }
        }
        acc
    }

    #[cfg(test)]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul_u64(y, y, self.p);
                let x2 = mod_mul_u64(x, x, self.p);
                let x3 = mod_mul_u64(x2, x, self.p);
                let ax = mod_mul_u64(self.a, x, self.p);
                let rhs = (x3 + ax + self.b) % self.p;
                lhs == rhs
            }
        }
    }

    /// Collect `count` distinct points with distinct abscissae x (and y != 0).
    pub fn sample_factor_base(&self, count: usize, rng: &mut SplitMix64) -> Vec<Point> {
        let mut ctx = FpCtx::new(self.p);
        let mut pts = Vec::with_capacity(count);
        let mut used_x = Vec::with_capacity(count);
        for _ in 0..100_000 {
            if pts.len() >= count {
                break;
            }
            let x = rng.gen_range(self.p);
            if used_x.contains(&x) {
                continue;
            }
            let x2 = mod_mul_u64(x, x, self.p);
            let x3 = mod_mul_u64(x2, x, self.p);
            let ax = mod_mul_u64(self.a, x, self.p);
            let rhs = (x3 + ax + self.b) % self.p;
            if rhs == 0 {
                continue;
            }
            if let Some(y) = ctx.sqrt(rhs) {
                used_x.push(x);
                pts.push(Point::Affine(x, y));
            }
        }
        assert_eq!(pts.len(), count, "failed to sample factor base of size {}", count);
        pts
    }
}

/// Generate a deterministic non-anomalous prime-order ordinary curve (j not in {0, 1728}) over F_p.
pub fn generate_prime_order_curve(p: u64, rng: &mut SplitMix64) -> Curve {
    let mut ctx = FpCtx::new(p);
    for _ in 0..50_000 {
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        // Check discriminant 4 a^3 + 27 b^2 != 0 mod p
        let a3 = mod_mul_u64(mod_mul_u64(a, a, p), a, p);
        let b2 = mod_mul_u64(b, b, p);
        let disc = (4 * a3 + 27 * b2) % p;
        if disc == 0 {
            continue;
        }
        let order = count_curve_order(p, a, b);
        if order != p && is_prime_u64(order) {
            // Find generator (any non-identity point since order is prime).
            for x in 1..p {
                let x2 = mod_mul_u64(x, x, p);
                let x3 = mod_mul_u64(x2, x, p);
                let ax = mod_mul_u64(a, x, p);
                let rhs = (x3 + ax + b) % p;
                if rhs != 0 {
                    if let Some(y) = ctx.sqrt(rhs) {
                        let gen = Point::Affine(x, y);
                        let c = Curve { p, a, b, order, gen };
                        assert_eq!(c.mul(gen, order, &mut ctx), Point::Inf);
                        return c;
                    }
                }
            }
        }
    }
    panic!("failed to find prime-order curve over F_{}", p);
}

/// Generate `n_curves` deterministic prime-order curves with `bits`-bit prime p.
pub fn generate_bitlength_curves(bits: u32, n_curves: usize, rng: &mut SplitMix64) -> Vec<Curve> {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    let mut primes = Vec::with_capacity(n_curves);
    let mut curves = Vec::with_capacity(n_curves);
    for _ in 0..100_000 {
        if curves.len() >= n_curves {
            break;
        }
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand <= hi && is_prime_u64(cand) && !primes.contains(&cand) {
            primes.push(cand);
            curves.push(generate_prime_order_curve(cand, rng));
        }
    }
    assert_eq!(curves.len(), n_curves, "failed to generate {} curves at {}b", n_curves, bits);
    curves
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u32,
}

/// Cycle-free W=16 Teske-walk Pollard rho with Brent cycle detection and verification.
pub fn pollard_rho_w16(
    curve: &Curve,
    target_q: Point,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.order;
    let mut ctx = FpCtx::new(curve.p);
    let mut total_ops = 0u64;

    for restart in 0u32..64 {
        let mut step_a = Vec::with_capacity(walk_width);
        let mut step_b = Vec::with_capacity(walk_width);
        let mut step_pts = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let ca = 1 + rng.gen_range(n - 1);
            let cb = 1 + rng.gen_range(n - 1);
            let pa = curve.mul(curve.gen, ca, &mut ctx);
            let pb = curve.mul(target_q, cb, &mut ctx);
            step_a.push(ca);
            step_b.push(cb);
            step_pts.push(curve.add(pa, pb, &mut ctx));
        }

        let step = |pt: Point, a: u64, b: u64, ctx: &mut FpCtx| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (x as usize) % walk_width,
            };
            let next_pt = curve.add(pt, step_pts[idx], ctx);
            let na = (a + step_a[idx]) % n;
            let nb = (b + step_b[idx]) % n;
            (next_pt, na, nb)
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(
            curve.mul(curve.gen, a0, &mut ctx),
            curve.mul(target_q, b0, &mut ctx),
            &mut ctx,
        );

        // Brent's cycle detection (1 step per iteration -> ~1.5x faster than Floyd).
        let mut tort = (p0, a0, b0);
        let mut hare = step(p0, a0, b0, &mut ctx);
        total_ops += 1;
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 40 * ((n as f64).sqrt() as u64 + 32);

        for _ in 0..max_steps {
            if tort.0 == hare.0 {
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, &mut ctx);
            total_ops += 1;
            lam += 1;
        }

        if tort.0 == hare.0 {
            let da = (tort.1 + n - hare.1) % n;
            let db = (hare.2 + n - tort.2) % n;
            if db != 0 {
                // n is prime, so db^(-1) mod n exists.
                let inv_db = mod_pow_u64(db, n - 2, n);
                let k_rec = mod_mul_u64(da, inv_db, n);
                let check = curve.mul(curve.gen, k_rec, &mut ctx);
                if check == target_q {
                    return RhoResult {
                        recovered_k: k_rec,
                        verified: true,
                        group_ops: total_ops,
                        restarts: restart,
                    };
                }
            }
        }
    }

    RhoResult {
        recovered_k: 0,
        verified: false,
        group_ops: total_ops,
        restarts: 64,
    }
}
