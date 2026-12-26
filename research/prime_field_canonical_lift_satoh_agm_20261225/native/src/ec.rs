//! Complete projective short-Weierstrass elliptic curve arithmetic over Z / p^4 Z
//! (Renes-Costello-Batina Algorithm 1), F_p affine arithmetic, formal logarithm,
//! Teichmuller N-torsion lifting, Smart anomalous attack, reduced-form class number,
//! and W=16 negation Pollard rho.

use crate::padic::{mod_inv_u64, sqrt_mod_p, Zp4, Zp4Ctx};

/// Affine point on E(F_p): y^2 = x^3 + a x + b.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FpPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl FpCurve {
    pub fn add(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        let p = self.p;
        match (p1, p2) {
            (FpPoint::Inf, q) | (q, FpPoint::Inf) => q,
            (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if (y1 + y2) % p == 0 {
                        return FpPoint::Inf;
                    }
                    let num = (3 * ((x1 * x1) % p) + self.a) % p;
                    let den = (2 * y1) % p;
                    let inv = mod_inv_u64(den, p).expect("nonzero 2y");
                    let lam = (num * inv) % p;
                    let x3 = (lam * lam + 2 * p - x1 - x2) % p;
                    let y3 = (lam * (p + x1 - x3) + p - y1) % p;
                    FpPoint::Affine(x3, y3)
                } else {
                    let num = (p + y2 - y1) % p;
                    let den = (p + x2 - x1) % p;
                    let inv = mod_inv_u64(den, p).expect("nonzero dx");
                    let lam = (num * inv) % p;
                    let x3 = (lam * lam + 2 * p - x1 - x2) % p;
                    let y3 = (lam * (p + x1 - x3) + p - y1) % p;
                    FpPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: FpPoint) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Find deterministic generator of prime-order subgroup N (multiplying by cofactor).
    pub fn find_subgroup_generator(&self, n_prime: u64, cofactor: u64) -> FpPoint {
        let p = self.p;
        for x in 1..p {
            let rhs = (((x * x) % p) * x + self.a * x + self.b) % p;
            if rhs == 0 {
                continue;
            }
            if let Some(y) = sqrt_mod_p(rhs, p) {
                let pt = self.scalar_mul(cofactor, FpPoint::Affine(x, y));
                if pt != FpPoint::Inf && self.scalar_mul(n_prime, pt) == FpPoint::Inf {
                    return pt;
                }
            }
        }
        panic!("no subgroup generator found for p={}", p);
    }
}

/// Projective point (X : Y : Z) on E(Z / p^4 Z): Y^2 Z = X^3 + a X Z^2 + b Z^3.
#[derive(Clone, Copy, Debug)]
pub struct ProjZp4 {
    pub x: Zp4,
    pub y: Zp4,
    pub z: Zp4,
}

#[derive(Clone, Copy, Debug)]
pub struct CurveZp4 {
    pub ctx: Zp4Ctx,
    pub a: Zp4,
    pub b: Zp4,
    pub b3: Zp4,
}

impl CurveZp4 {
    pub fn new(ctx: Zp4Ctx, a: Zp4, b: Zp4) -> Self {
        let b3 = ctx.mul_small(b, 3);
        Self { ctx, a, b, b3 }
    }

    pub fn inf(&self) -> ProjZp4 {
        ProjZp4 {
            x: self.ctx.zero(),
            y: self.ctx.one(),
            z: self.ctx.zero(),
        }
    }

    pub fn neg(&self, p: ProjZp4) -> ProjZp4 {
        ProjZp4 {
            x: p.x,
            y: self.ctx.neg(p.y),
            z: p.z,
        }
    }

    pub fn on_curve(&self, pt: ProjZp4) -> bool {
        let c = &self.ctx;
        let y2 = c.mul(pt.y, pt.y);
        let lhs = c.mul(y2, pt.z);
        let x2 = c.mul(pt.x, pt.x);
        let x3 = c.mul(x2, pt.x);
        let z2 = c.mul(pt.z, pt.z);
        let z3 = c.mul(z2, pt.z);
        let axz2 = c.mul(self.a, c.mul(pt.x, z2));
        let bz3 = c.mul(self.b, z3);
        let rhs = c.add(c.add(x3, axz2), bz3);
        lhs == rhs
    }

    /// Renes-Costello-Batina (2016) Algorithm 1 complete projective addition over Z / p^4 Z.
    #[inline]
    pub fn add(&self, p1: ProjZp4, p2: ProjZp4) -> ProjZp4 {
        let c = &self.ctx;
        let t0 = c.mul(p1.x, p2.x);
        let t1 = c.mul(p1.y, p2.y);
        let t2 = c.mul(p1.z, p2.z);

        let mut t3 = c.add(p1.x, p1.y);
        let mut t4 = c.add(p2.x, p2.y);
        t3 = c.mul(t3, t4);
        t4 = c.add(t0, t1);
        t3 = c.sub(t3, t4);

        t4 = c.add(p1.x, p1.z);
        let mut t5 = c.add(p2.x, p2.z);
        t4 = c.mul(t4, t5);
        t5 = c.add(t0, t2);
        t4 = c.sub(t4, t5);

        t5 = c.add(p1.y, p1.z);
        let mut x3 = c.add(p2.y, p2.z);
        t5 = c.mul(t5, x3);
        x3 = c.add(t1, t2);
        t5 = c.sub(t5, x3);

        let mut z3 = c.mul(self.a, t4);
        x3 = c.mul(self.b3, t2);
        z3 = c.add(x3, z3);
        x3 = c.sub(t1, z3);
        z3 = c.add(t1, z3);
        let mut y3 = c.mul(x3, z3);

        let mut t1_new = c.add(t0, t0);
        t1_new = c.add(t1_new, t0);
        let t2_new = c.mul(self.a, t2);
        let mut t4_new = c.mul(self.b3, t4);
        t1_new = c.add(t1_new, t2_new);
        let t2_sub = c.mul(self.a, c.sub(t0, t2_new));
        t4_new = c.add(t4_new, t2_sub);

        let t0_y = c.mul(t1_new, t4_new);
        y3 = c.add(y3, t0_y);

        let t0_x = c.mul(t5, t4_new);
        x3 = c.sub(c.mul(t3, x3), t0_x);

        let t0_z = c.mul(t3, t1_new);
        z3 = c.add(c.mul(t5, z3), t0_z);

        ProjZp4 {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// 4-bit windowed scalar multiplication over Z / p^4 Z, returning (result, group_ops).
    pub fn scalar_mul_u128(&self, k: u128, base: ProjZp4) -> (ProjZp4, u64) {
        if k == 0 {
            return (self.inf(), 0);
        }
        let mut tbl = [self.inf(); 16];
        let mut ops = 0u64;
        tbl[1] = base;
        for i in 2..16 {
            tbl[i] = self.add(tbl[i - 1], base);
            ops += 1;
        }
        let top_bit = 127 - k.leading_zeros();
        let top_nib = (top_bit / 4) as i32;
        let mut acc = self.inf();
        let mut started = false;
        for nib_idx in (0..=top_nib).rev() {
            if started {
                for _ in 0..4 {
                    acc = self.add(acc, acc);
                    ops += 1;
                }
            }
            let d = ((k >> (nib_idx * 4)) & 0xF) as usize;
            if d != 0 {
                if started {
                    acc = self.add(acc, tbl[d]);
                    ops += 1;
                } else {
                    acc = tbl[d];
                    started = true;
                }
            }
        }
        (acc, ops)
    }

    /// Hensel-lift affine F_p point (x0, y0) with chosen p-adic x-perturbation (r1, r2, r3).
    pub fn hensel_lift_point(&self, x0: u64, y0: u64, r1: u64, r2: u64, r3: u64) -> ProjZp4 {
        let c = &self.ctx;
        let x = Zp4([x0 % c.p, r1 % c.p, r2 % c.p, r3 % c.p]);
        let x2 = c.mul(x, x);
        let x3 = c.mul(x2, x);
        let rhs = c.add(c.add(x3, c.mul(self.a, x)), self.b);
        let y = c.hensel_sqrt(rhs, y0).expect("valid Hensel square root");
        ProjZp4 { x, y, z: c.one() }
    }

    /// Check if pt lies in formal group kernel E_1(Z / p^4 Z) and return exact formal log -X/Y mod p^4.
    pub fn formal_log_e1(&self, pt: ProjZp4) -> Option<Zp4> {
        let c = &self.ctx;
        if pt.x.0[0] != 0 || pt.z.0[0] != 0 || pt.y.0[0] == 0 {
            return None;
        }
        let inv_y = c.inv(pt.y)?;
        Some(c.neg(c.mul(pt.x, inv_y)))
    }

    /// Exact j-invariant 1728 * 4 a^3 / (4 a^3 + 27 b^2) mod p^4.
    pub fn j_invariant(&self) -> Zp4 {
        let c = &self.ctx;
        let a2 = c.mul(self.a, self.a);
        let a3 = c.mul(a2, self.a);
        let b2 = c.mul(self.b, self.b);
        let four_a3 = c.mul_small(a3, 4);
        let disc = c.add(four_a3, c.mul_small(b2, 27));
        let num = c.mul_small(four_a3, 1728);
        let inv_disc = c.inv(disc).expect("nonsingular curve");
        c.mul(num, inv_disc)
    }
}

/// Construct E^up / (Z / p^4 Z) with exact j-invariant j_up and matching twist s mod p.
pub fn curve_from_j_zp4(ctx: Zp4Ctx, j_up: Zp4, twist_s: u64) -> CurveZp4 {
    let j1728 = ctx.encode_u64(1728);
    let den = ctx.sub(j1728, j_up);
    let c_val = ctx.mul(j_up, ctx.inv(den).expect("j != 1728"));
    let s = ctx.encode_u64(twist_s);
    let s2 = ctx.mul(s, s);
    let s3 = ctx.mul(s2, s);
    let a_up = ctx.mul(ctx.mul_small(c_val, 3), s2);
    let b_up = ctx.mul(ctx.mul_small(c_val, 2), s3);
    CurveZp4::new(ctx, a_up, b_up)
}

/// Exact Smart p-adic formal logarithm psi(P) = (-X([p]P)/Y([p]P)) / p mod p over Z / p^2 Z.
pub fn smart_padic_log_mod_p(curve: &CurveZp4, pt: ProjZp4) -> (u64, u64) {
    let (p_pt, ops) = curve.scalar_mul_u128(curve.ctx.p as u128, pt);
    let log_val = curve
        .formal_log_e1(p_pt)
        .expect("[p]P must lie in formal group E_1 for anomalous curve");
    let log_p2 = curve.ctx.mod_p2(log_val);
    (log_p2.0[1], ops)
}

/// Exact reduced primitive binary quadratic form class number h(D) for D < 0, D == 0 or 1 mod 4.
/// Returns (h(D), sum_{forms} 1/a) where sum(1/a) gives exact Hilbert polynomial coefficient height.
pub fn exact_class_number_and_height(disc_d: i64) -> (u64, f64) {
    assert!(disc_d < 0);
    let abs_d = (-disc_d) as u64;
    let amax = ((abs_d / 3) as f64).sqrt() as u64;
    let mut h = 0u64;
    let mut inv_a_sum = 0.0f64;
    for a in 1..=amax {
        let a_i = a as i64;
        let four_a = 4 * a_i;
        for b in (-a_i + 1)..=a_i {
            let num = b * b - disc_d;
            if num % four_a != 0 {
                continue;
            }
            let c = num / four_a;
            if c < a_i || (c == a_i && b < 0) {
                continue;
            }
            if gcd_u64(a, gcd_u64(b.unsigned_abs(), c as u64)) == 1 {
                h += 1;
                inv_a_sum += 1.0 / (a as f64);
            }
        }
    }
    (h, inv_a_sum)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Copy, Debug)]
pub struct SplitMix64(pub u64);

impl SplitMix64 {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

/// Matched W=16 cycle-free negation Pollard rho over E(F_p) of prime order N.
/// Returns (recovered_k, total_group_ops).
pub fn pollard_rho_w16_neg(
    curve: &FpCurve,
    n_prime: u64,
    g: FpPoint,
    q: FpPoint,
    seed: u64,
) -> (u64, u64) {
    let mut rng = SplitMix64(seed);
    let mut total_ops = 0u64;
    let p = curve.p;
    let mut step_pts = [FpPoint::Inf; 16];
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];

    for attempt in 0..32u64 {
        for j in 0..16 {
            let aj = (rng.next_u64() % (n_prime - 1)) + 1;
            let bj = (rng.next_u64() % (n_prime - 1)) + 1;
            step_a[j] = aj;
            step_b[j] = bj;
            step_pts[j] = curve.add(curve.scalar_mul(aj, g), curve.scalar_mul(bj, q));
        }

        let hash_idx = |pt: FpPoint| -> usize {
            match pt {
                FpPoint::Inf => 0usize,
                FpPoint::Affine(x, _) => {
                    let h = x
                        .wrapping_add(0x9E37_79B9_7F4A_7C15)
                        .wrapping_mul(0xBF58_476D_1CE4_E5B9 ^ attempt.wrapping_mul(0x94D0_49BB_1331_11EB));
                    ((h >> 60) & 15) as usize
                }
            }
        };

        let canon = |pt: FpPoint, a: u64, b: u64| -> (FpPoint, u64, u64, bool) {
            match pt {
                FpPoint::Inf => (pt, a, b, false),
                FpPoint::Affine(x, y) => {
                    let ny = if y == 0 { 0 } else { p - y };
                    if ny < y {
                        (
                            FpPoint::Affine(x, ny),
                            if a == 0 { 0 } else { n_prime - a },
                            if b == 0 { 0 } else { n_prime - b },
                            true,
                        )
                    } else {
                        (pt, a, b, false)
                    }
                }
            }
        };

        // Deterministic fruitless-2-cycle-free negation step (depends solely on canon(pt)).
        let rstep = |pt: FpPoint, a: u64, b: u64, ops: &mut u64| -> (FpPoint, u64, u64) {
            let mut idx = hash_idx(pt);
            for _ in 0..16 {
                *ops += 1;
                let np = curve.add(pt, step_pts[idx]);
                let na = (a + step_a[idx]) % n_prime;
                let nb = (b + step_b[idx]) % n_prime;
                let (cp, ca, cb, flipped) = canon(np, na, nb);
                if flipped && hash_idx(cp) == idx {
                    idx = (idx + 1) & 15;
                    continue;
                }
                return (cp, ca, cb);
            }
            *ops += 1;
            let np = curve.add(pt, step_pts[idx]);
            let (cp, ca, cb, _) = canon(
                np,
                (a + step_a[idx]) % n_prime,
                (b + step_b[idx]) % n_prime,
            );
            (cp, ca, cb)
        };

        let a0 = (rng.next_u64() % (n_prime - 1)) + 1;
        let b0 = (rng.next_u64() % (n_prime - 1)) + 1;
        let p0 = curve.add(curve.scalar_mul(a0, g), curve.scalar_mul(b0, q));
        let (mut tx, mut ta, mut tb, _) = canon(p0, a0, b0);
        let (mut hx, mut ha, mut hb) = (tx, ta, tb);

        let max_steps = 40 * ((n_prime as f64).sqrt() as u64 + 32);
        for _ in 0..max_steps {
            (tx, ta, tb) = rstep(tx, ta, tb, &mut total_ops);
            (hx, ha, hb) = rstep(hx, ha, hb, &mut total_ops);
            (hx, ha, hb) = rstep(hx, ha, hb, &mut total_ops);
            if tx == hx {
                let da = (n_prime + ta - ha) % n_prime;
                let db = (n_prime + hb - tb) % n_prime;
                if db != 0 {
                    if let Some(inv_db) = mod_inv_u64(db, n_prime) {
                        let k_cand = ((da as u128 * inv_db as u128) % (n_prime as u128)) as u64;
                        if curve.scalar_mul(k_cand, g) == q {
                            return (k_cand, total_ops);
                        }
                        let k_neg = (n_prime - k_cand) % n_prime;
                        if curve.scalar_mul(k_neg, g) == q {
                            return (k_neg, total_ops);
                        }
                    }
                }
                break;
            }
        }
    }
    panic!("pollard_rho_w16_neg failed to converge for N={}", n_prime);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_rcb_zp4_teichmuller_and_formal_log() {
        let p = 4099u64;
        let n = 4049u64;
        let fp = FpCurve { p, a: 1, b: 34 };
        let g = fp.find_subgroup_generator(n, 1);
        let FpPoint::Affine(gx, gy) = g else {
            panic!("affine expected")
        };
        let ctx = Zp4Ctx::new(p);
        let c = CurveZp4::new(ctx, ctx.encode_u64(1), ctx.encode_u64(34));
        let p0 = c.hensel_lift_point(gx, gy, 7, 13, 5);
        assert!(c.on_curve(p0));

        let p3 = (p as u128).pow(3);
        let p3_mod_n = (p3 % (n as u128)) as u64;
        let inv_p3 = mod_inv_u64(p3_mod_n, n).unwrap() as u128;
        let u = p3 * inv_p3;
        let (p_up, _) = c.scalar_mul_u128(u, p0);
        assert!(c.on_curve(p_up));
        let (n_p_up, _) = c.scalar_mul_u128(n as u128, p_up);
        assert_eq!(c.formal_log_e1(n_p_up), Some(ctx.zero()));

        // Arbitrary lift decomposition P_0 = P^up + K
        let k_pt = c.add(p0, c.neg(p_up));
        let log_k = c.formal_log_e1(k_pt).expect("K in E_1");
        let (n_p0, _) = c.scalar_mul_u128(n as u128, p0);
        let log_n_p0 = c.formal_log_e1(n_p0).expect("[N]P0 in E_1");
        let inv_n = ctx.inv(ctx.encode_u64(n)).unwrap();
        let log_p0 = ctx.mul(log_n_p0, inv_n);
        assert_eq!(log_p0, log_k);
    }

    #[test]
    fn test_pollard_rho_w16_neg_small() {
        let fp = FpCurve {
            p: 4099,
            a: 1,
            b: 34,
        };
        let n = 4049;
        let g = fp.find_subgroup_generator(n, 1);
        let k_secret = 1777u64;
        let q = fp.scalar_mul(k_secret, g);
        let (k_rec, ops) = pollard_rho_w16_neg(&fp, n, g, q, 42);
        assert_eq!(k_rec, k_secret);
        assert!(ops > 0);
    }
}
