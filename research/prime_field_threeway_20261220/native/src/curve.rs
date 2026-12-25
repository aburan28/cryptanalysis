#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::field::{is_prime_u64, mod_inv_raw, FieldCtx, SplitMix64};

/// Affine point on y^2 = x^3 + a*x + b (mod p), or None for point at infinity O.
pub type Point = Option<(u64, u64)>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn discriminant_mod_p(&self) -> u64 {
        let p = self.p as u128;
        let a = self.a as u128;
        let b = self.b as u128;
        let a3 = (((a * a) % p) * a) % p;
        let b2 = (b * b) % p;
        ((4 * a3 + 27 * b2) % p) as u64
    }

    pub fn is_nonsingular(&self) -> bool {
        self.discriminant_mod_p() != 0
    }

    pub fn j_invariant(&self) -> Option<u64> {
        let denom = self.discriminant_mod_p();
        let inv = mod_inv_raw(denom, self.p)? as u128;
        let p = self.p as u128;
        let a = self.a as u128;
        let a3 = (((a * a) % p) * a) % p;
        let num = (1728u128 * 4u128 % p) * a3 % p;
        Some(((num * inv) % p) as u64)
    }

    pub fn eval_rhs(&self, ctx: &mut FieldCtx, x: u64) -> u64 {
        let x2 = ctx.sq(x);
        let x3 = ctx.mul(x2, x);
        let ax = ctx.mul(self.a, x);
        let t = ctx.add(x3, ax);
        ctx.add(t, self.b)
    }

    pub fn is_on_curve(&self, ctx: &mut FieldCtx, pt: Point) -> bool {
        match pt {
            None => true,
            Some((x, y)) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = ctx.sq(y);
                let rhs = self.eval_rhs(ctx, x);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, ctx: &mut FieldCtx, pt: Point) -> Point {
        pt.map(|(x, y)| (x, ctx.neg(y)))
    }

    pub fn double(&self, ctx: &mut FieldCtx, pt: Point) -> Point {
        let (x, y) = pt?;
        if y == 0 {
            return None;
        }
        let x2 = ctx.sq(x);
        let two_x2 = ctx.add(x2, x2);
        let three_x2 = ctx.add(two_x2, x2);
        let num = ctx.add(three_x2, self.a);
        let den = ctx.add(y, y);
        let inv_den = ctx.inv(den)?;
        let lam = ctx.mul(num, inv_den);
        let lam2 = ctx.sq(lam);
        let two_x = ctx.add(x, x);
        let x3 = ctx.sub(lam2, two_x);
        let dx = ctx.sub(x, x3);
        let lam_dx = ctx.mul(lam, dx);
        let y3 = ctx.sub(lam_dx, y);
        Some((x3, y3))
    }

    pub fn add(&self, ctx: &mut FieldCtx, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (None, q) => q,
            (p, None) => p,
            (Some((x1, y1)), Some((x2, y2))) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(ctx, p1);
                    } else {
                        return None;
                    }
                }
                let num = ctx.sub(y2, y1);
                let den = ctx.sub(x2, x1);
                let inv_den = ctx.inv(den)?;
                let lam = ctx.mul(num, inv_den);
                let lam2 = ctx.sq(lam);
                let t = ctx.sub(lam2, x1);
                let x3 = ctx.sub(t, x2);
                let dx = ctx.sub(x1, x3);
                let lam_dx = ctx.mul(lam, dx);
                let y3 = ctx.sub(lam_dx, y1);
                Some((x3, y3))
            }
        }
    }

    pub fn sub(&self, ctx: &mut FieldCtx, p1: Point, p2: Point) -> Point {
        let neg_p2 = self.neg(ctx, p2);
        self.add(ctx, p1, neg_p2)
    }

    pub fn scalar_mul(&self, ctx: &mut FieldCtx, pt: Point, mut k: u64) -> Point {
        let mut acc: Point = None;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(ctx, acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(ctx, base);
            }
        }
        acc
    }

    pub fn smallest_affine_point(&self) -> Option<(u64, u64)> {
        let mut ctx = FieldCtx::new(self.p);
        for x in 0..self.p {
            let rhs = self.eval_rhs(&mut ctx, x);
            if let Some(r) = ctx.sqrt(rhs) {
                let y = r.min((self.p - r) % self.p);
                if y != 0 {
                    return Some((x, y));
                }
            }
        }
        None
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> (u64, u64) {
        let mut ctx = FieldCtx::new(self.p);
        loop {
            let x = rng.next_range(self.p);
            let rhs = self.eval_rhs(&mut ctx, x);
            if let Some(r) = ctx.sqrt(rhs) {
                let y = if rng.next_u64() & 1 == 0 {
                    r
                } else {
                    (self.p - r) % self.p
                };
                if y != 0 {
                    return (x, y);
                }
            }
        }
    }
}

/// Exact curve order #E(F_p) via BSGS in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)].
pub fn compute_curve_order(curve: &Curve) -> u64 {
    let p = curve.p;
    let two_sqrt_p = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let lo = (p + 1).saturating_sub(two_sqrt_p);
    let hi = p + 1 + two_sqrt_p;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt()).ceil() as u64 + 1;

    let mut ctx = FieldCtx::new(p);
    let mut rng = SplitMix64::new(p.wrapping_mul(0x9e3779b97f4a7c15) ^ curve.b ^ (curve.a << 32));

    // Candidate set of orders in [lo, hi] that annihilate all sampled points.
    let mut candidates: Vec<u64> = Vec::new();
    for attempt in 0..32 {
        let pt = Some(curve.random_point(&mut rng));
        if attempt == 0 {
            // Build baby steps -j*P for j = 0..m so (lo + i*m)*P == -j*P <=> (lo + i*m + j)*P == O.
            let mut table: HashMap<Point, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
            let mut cur: Point = None;
            let neg_pt = curve.neg(&mut ctx, pt);
            for j in 0..m {
                table.entry(cur).or_default().push(j);
                cur = curve.add(&mut ctx, cur, neg_pt);
            }
            let giant_step = curve.neg(&mut ctx, cur); // +m*P
            let mut gamma = curve.scalar_mul(&mut ctx, pt, lo);
            for i in 0..=m {
                if let Some(js) = table.get(&gamma) {
                    for &j in js {
                        let cand = lo + i * m + j;
                        if cand >= lo && cand <= hi {
                            candidates.push(cand);
                        }
                    }
                }
                gamma = curve.add(&mut ctx, gamma, giant_step);
            }
            candidates.sort_unstable();
            candidates.dedup();
        } else {
            candidates.retain(|&n| curve.scalar_mul(&mut ctx, pt, n).is_none());
        }
        if candidates.len() == 1 {
            return candidates[0];
        }
    }
    // Fallback for small p (e.g. unit tests): exact Legendre sum.
    if p <= 20000 {
        return count_points_naive(curve);
    }
    assert!(
        candidates.len() == 1,
        "BSGS failed to isolate unique order for p={} a={} b={}: {:?}",
        curve.p,
        curve.a,
        curve.b,
        candidates
    );
    candidates[0]
}

pub fn count_points_naive(curve: &Curve) -> u64 {
    let mut ctx = FieldCtx::new(curve.p);
    let mut count = 1u64; // O
    for x in 0..curve.p {
        let rhs = curve.eval_rhs(&mut ctx, x);
        if rhs == 0 {
            count += 1;
        } else if ctx.pow(rhs, (curve.p - 1) / 2) == 1 {
            count += 2;
        }
    }
    count
}

#[derive(Clone, Debug)]
pub struct FrozenCurveInstance {
    pub id: String,
    pub curve: Curve,
    pub order: u64,
    pub j_inv: u64,
    pub generator: (u64, u64),
    pub target_scalars: Vec<u64>,
    pub targets: Vec<(u64, u64)>,
}

pub fn select_frozen_curves(root_seed: u64, targets_per_curve: usize) -> Vec<FrozenCurveInstance> {
    let specs: [(u64, usize); 3] = [(100003, 4), (131071, 3), (262147, 3)];
    let mut rng = SplitMix64::new(root_seed);
    let mut out = Vec::with_capacity(10);
    let mut idx = 0usize;

    for (p, count) in specs {
        let mut found = 0usize;
        let mut b = 1u64;
        while found < count {
            let curve = Curve::new(p, 3, b);
            if curve.is_nonsingular() {
                if let Some(j) = curve.j_invariant() {
                    if j != 0 && j != (1728 % p) {
                        let n = compute_curve_order(&curve);
                        if n != p && is_prime_u64(n) {
                            let gen = curve.smallest_affine_point().expect("generator exists");
                            let mut ctx = FieldCtx::new(p);
                            assert!(
                                curve.scalar_mul(&mut ctx, Some(gen), n).is_none(),
                                "order check [n]G == O failed"
                            );
                            let mut target_scalars = Vec::with_capacity(targets_per_curve);
                            let mut targets = Vec::with_capacity(targets_per_curve);
                            for _ in 0..targets_per_curve {
                                let k = 2 + rng.next_range(n - 3);
                                let q = curve
                                    .scalar_mul(&mut ctx, Some(gen), k)
                                    .expect("nonzero target");
                                target_scalars.push(k);
                                targets.push(q);
                            }
                            idx += 1;
                            out.push(FrozenCurveInstance {
                                id: format!("C{:02}-p{}-b{}", idx, p, b),
                                curve,
                                order: n,
                                j_inv: j,
                                generator: gen,
                                target_scalars,
                                targets,
                            });
                            found += 1;
                        }
                    }
                }
            }
            b += 1;
        }
    }
    out
}
