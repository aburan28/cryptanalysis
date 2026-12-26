#![forbid(unsafe_code)]

use crate::arith::{
    add_mod_u128, gcd_u128, inv_mod_u128, is_prime_u64, legendre_symbol, mul_mod_u128, pow_u128,
    sqrt_mod_p, sub_mod_u128, SplitMix64,
};
use std::collections::HashMap;

/// Projective point `(X : Y : Z)` on `E(Z / M Z): Y^2 Z = X^3 + a X Z^2 + b Z^3`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct ProjPoint {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

impl ProjPoint {
    pub const IDENTITY: ProjPoint = ProjPoint { x: 0, y: 1, z: 0 };

    pub fn affine(x: u128, y: u128) -> Self {
        Self { x, y, z: 1 }
    }
}

/// Elliptic curve `Y^2 Z = X^3 + a X Z^2 + b Z^3` over local ring `Z / q^m Z`
/// where `q >= 5` is prime and `E(F_q)` has odd prime order (zero 2-torsion).
#[derive(Clone, Copy, Debug)]
pub struct CurveRing {
    pub a: u128,
    pub b: u128,
    pub b3: u128,
    pub q: u128,
    pub m: u32,
    pub modulus: u128,
}

impl CurveRing {
    pub fn new(a: u128, b: u128, q: u128, m: u32) -> Self {
        let modulus = pow_u128(q, m);
        let a_mod = a % modulus;
        let b_mod = b % modulus;
        let b3 = add_mod_u128(add_mod_u128(b_mod, b_mod, modulus), b_mod, modulus);
        Self {
            a: a_mod,
            b: b_mod,
            b3,
            q,
            m,
            modulus,
        }
    }

    #[inline]
    pub fn is_on_curve(&self, p: ProjPoint) -> bool {
        let m = self.modulus;
        let y2 = mul_mod_u128(p.y, p.y, m);
        let lhs = mul_mod_u128(y2, p.z, m);
        let x2 = mul_mod_u128(p.x, p.x, m);
        let x3 = mul_mod_u128(x2, p.x, m);
        let z2 = mul_mod_u128(p.z, p.z, m);
        let z3 = mul_mod_u128(z2, p.z, m);
        let axz2 = mul_mod_u128(self.a, mul_mod_u128(p.x, z2, m), m);
        let bz3 = mul_mod_u128(self.b, z3, m);
        let rhs = add_mod_u128(add_mod_u128(x3, axz2, m), bz3, m);
        let prim = gcd_u128(gcd_u128(p.x, p.y), gcd_u128(p.z, self.q)) == 1;
        prim && lhs == rhs
    }

    /// Canonical normalization in `P^2(Z / q^m Z)`:
    /// - Affine points (`q \nmid Z`): `(X * Z^{-1}, Y * Z^{-1}, 1)`
    /// - Kernel points (`q | Z`, so `q \nmid Y`): `(X * Y^{-1}, 1, Z * Y^{-1})`
    pub fn normalize(&self, p: ProjPoint) -> ProjPoint {
        let m = self.modulus;
        let x = p.x % m;
        let y = p.y % m;
        let z = p.z % m;
        if let Some(z_inv) = inv_mod_u128(z, m) {
            ProjPoint {
                x: mul_mod_u128(x, z_inv, m),
                y: mul_mod_u128(y, z_inv, m),
                z: 1,
            }
        } else {
            let y_inv = inv_mod_u128(y, m)
                .expect("point in E_1(Z/q^m Z) must have unit Y coordinate");
            ProjPoint {
                x: mul_mod_u128(x, y_inv, m),
                y: 1,
                z: mul_mod_u128(z, y_inv, m),
            }
        }
    }

    #[inline]
    pub fn eq_points(&self, p1: ProjPoint, p2: ProjPoint) -> bool {
        self.normalize(p1) == self.normalize(p2)
    }

    #[inline]
    pub fn is_identity(&self, p: ProjPoint) -> bool {
        let n = self.normalize(p);
        n.x == 0 && n.y == 1 && n.z == 0
    }

    /// True iff `P` reduces to `O = (0 : 1 : 0) mod q`, i.e. `P in E_1(Z / q^m Z)`.
    #[inline]
    pub fn in_formal_kernel(&self, p: ProjPoint) -> bool {
        let n = self.normalize(p);
        n.z.is_multiple_of(self.q) && n.x.is_multiple_of(self.q) && (n.y % self.q) == 1
    }

    /// Formal group parameter `t = -X / Y mod q^m` for `P in E_1(Z / q^m Z)`.
    #[inline]
    pub fn formal_param_t(&self, p: ProjPoint) -> u128 {
        let n = self.normalize(p);
        debug_assert!(self.in_formal_kernel(n));
        sub_mod_u128(0, n.x, self.modulus)
    }

    #[inline]
    pub fn neg(&self, p: ProjPoint) -> ProjPoint {
        ProjPoint {
            x: p.x % self.modulus,
            y: sub_mod_u128(0, p.y, self.modulus),
            z: p.z % self.modulus,
        }
    }

    /// Renes–Costello–Batina (2016) Algorithm 1 complete addition on `E(Z / q^m Z)`.
    /// Exception-free for all pairs `(P, Q)` when `2, 3` are units and `E(F_q)[2] = {O}`.
    #[inline]
    pub fn add(&self, p1: ProjPoint, p2: ProjPoint) -> ProjPoint {
        let m = self.modulus;
        let t0 = mul_mod_u128(p1.x, p2.x, m);
        let t1 = mul_mod_u128(p1.y, p2.y, m);
        let t2 = mul_mod_u128(p1.z, p2.z, m);

        let mut t3 = add_mod_u128(p1.x, p1.y, m);
        let mut t4 = add_mod_u128(p2.x, p2.y, m);
        t3 = mul_mod_u128(t3, t4, m);
        t4 = add_mod_u128(t0, t1, m);
        t3 = sub_mod_u128(t3, t4, m);

        t4 = add_mod_u128(p1.x, p1.z, m);
        let mut t5 = add_mod_u128(p2.x, p2.z, m);
        t4 = mul_mod_u128(t4, t5, m);
        t5 = add_mod_u128(t0, t2, m);
        t4 = sub_mod_u128(t4, t5, m);

        t5 = add_mod_u128(p1.y, p1.z, m);
        let mut x3 = add_mod_u128(p2.y, p2.z, m);
        t5 = mul_mod_u128(t5, x3, m);
        x3 = add_mod_u128(t1, t2, m);
        t5 = sub_mod_u128(t5, x3, m);

        let mut z3 = mul_mod_u128(self.a, t4, m);
        x3 = mul_mod_u128(self.b3, t2, m);
        z3 = add_mod_u128(x3, z3, m);

        x3 = sub_mod_u128(t1, z3, m);
        z3 = add_mod_u128(t1, z3, m);
        let mut y3 = mul_mod_u128(x3, z3, m);

        let mut t1_new = add_mod_u128(t0, t0, m);
        t1_new = add_mod_u128(t1_new, t0, m);
        let t2_a = mul_mod_u128(self.a, t2, m);
        t4 = mul_mod_u128(self.b3, t4, m);
        t1_new = add_mod_u128(t1_new, t2_a, m);
        let t2_diff = sub_mod_u128(t0, t2_a, m);
        let t2_scaled = mul_mod_u128(self.a, t2_diff, m);
        t4 = add_mod_u128(t4, t2_scaled, m);

        let t0_y = mul_mod_u128(t1_new, t4, m);
        y3 = add_mod_u128(y3, t0_y, m);
        let t0_x = mul_mod_u128(t5, t4, m);
        x3 = mul_mod_u128(t3, x3, m);
        x3 = sub_mod_u128(x3, t0_x, m);
        let t0_z = mul_mod_u128(t3, t1_new, m);
        z3 = mul_mod_u128(t5, z3, m);
        z3 = add_mod_u128(z3, t0_z, m);

        ProjPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn scalar_mul_counted(&self, mut k: u128, mut base: ProjPoint) -> (ProjPoint, u64) {
        let mut acc = ProjPoint::IDENTITY;
        let mut ops = 0u64;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
                ops += 1;
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
                ops += 1;
            }
        }
        (acc, ops)
    }

    pub fn scalar_mul(&self, k: u128, base: ProjPoint) -> ProjPoint {
        self.scalar_mul_counted(k, base).0
    }
}

/// Fast affine prime-field elliptic curve `E(F_p): y^2 = x^3 + a x + b`.
#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: (u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum AffPoint {
    Inf,
    Pt(u64, u64),
}

impl CurveFp {
    #[inline]
    pub fn add_mod(&self, x: u64, y: u64) -> u64 {
        let s = x as u128 + y as u128;
        (s % self.p as u128) as u64
    }

    #[inline]
    pub fn sub_mod(&self, x: u64, y: u64) -> u64 {
        if x >= y {
            x - y
        } else {
            self.p - (y - x)
        }
    }

    #[inline]
    pub fn mul_mod(&self, x: u64, y: u64) -> u64 {
        ((x as u128 * y as u128) % self.p as u128) as u64
    }

    #[inline]
    pub fn inv_mod(&self, x: u64) -> Option<u64> {
        inv_mod_u128(x as u128, self.p as u128).map(|v| v as u64)
    }

    #[inline]
    pub fn neg(&self, pt: AffPoint) -> AffPoint {
        match pt {
            AffPoint::Inf => AffPoint::Inf,
            AffPoint::Pt(x, y) => {
                if y == 0 {
                    AffPoint::Pt(x, 0)
                } else {
                    AffPoint::Pt(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: AffPoint, p2: AffPoint) -> AffPoint {
        match (p1, p2) {
            (AffPoint::Inf, q) => q,
            (p, AffPoint::Inf) => p,
            (AffPoint::Pt(x1, y1), AffPoint::Pt(x2, y2)) => {
                if x1 == x2 {
                    if self.add_mod(y1, y2) == 0 {
                        return AffPoint::Inf;
                    }
                    let num = self.add_mod(
                        self.mul_mod(3 % self.p, self.mul_mod(x1, x1)),
                        self.a,
                    );
                    let den = self.add_mod(y1, y1);
                    let lam = self.mul_mod(num, self.inv_mod(den).expect("no 2-torsion"));
                    let x3 = self.sub_mod(self.sub_mod(self.mul_mod(lam, lam), x1), x2);
                    let y3 = self.sub_mod(self.mul_mod(lam, self.sub_mod(x1, x3)), y1);
                    AffPoint::Pt(x3, y3)
                } else {
                    let num = self.sub_mod(y2, y1);
                    let den = self.sub_mod(x2, x1);
                    let lam = self.mul_mod(num, self.inv_mod(den).expect("distinct x"));
                    let x3 = self.sub_mod(self.sub_mod(self.mul_mod(lam, lam), x1), x2);
                    let y3 = self.sub_mod(self.mul_mod(lam, self.sub_mod(x1, x3)), y1);
                    AffPoint::Pt(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: AffPoint) -> AffPoint {
        let mut acc = AffPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    /// Exact Baby-Step Giant-Step on `E(F_p)` returning `(k, group_ops)`.
    pub fn bsgs(&self, g: AffPoint, q: AffPoint) -> (u64, u64) {
        let m = ((self.n as f64).sqrt().ceil() as u64).max(1);
        let mut table: HashMap<AffPoint, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = AffPoint::Inf;
        let mut ops = 0u64;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = self.add(cur, g);
            ops += 1;
        }
        let step = self.neg(cur); // -m * G
        let mut gamma = q;
        for i in 0..=m {
            if let Some(&j) = table.get(&gamma) {
                let k = (i * m + j) % self.n;
                return (k, ops);
            }
            gamma = self.add(gamma, step);
            ops += 1;
        }
        panic!("BSGS failed to find discrete log");
    }

    /// Exact `W = 16` negation-map Pollard rho on prime-order `E(F_p)` (`O(1)` RAM).
    /// Returns `(k_rec, group_ops, restarts)`.
    pub fn pollard_rho_negation_w16(
        &self,
        q: AffPoint,
        walk_width: usize,
        rng: &mut SplitMix64,
    ) -> (u64, u64, u64) {
        let g = AffPoint::Pt(self.g.0, self.g.1);
        let n = self.n;
        let p = self.p;
        let w = walk_width.max(4);
        let mut total_ops = 0u64;
        let mut restarts = 0u64;

        loop {
            let mut r_pts = Vec::with_capacity(w);
            let mut r_a = Vec::with_capacity(w);
            let mut r_b = Vec::with_capacity(w);
            for _ in 0..w {
                let a = 1 + rng.gen_range_u64(n - 1);
                let b = 1 + rng.gen_range_u64(n - 1);
                let pt = self.add(self.scalar_mul(a, g), self.scalar_mul(b, q));
                r_pts.push(pt);
                r_a.push(a);
                r_b.push(b);
            }

            let canon = |pt: AffPoint, a: u64, b: u64| -> (AffPoint, u64, u64) {
                match pt {
                    AffPoint::Inf => (AffPoint::Inf, a, b),
                    AffPoint::Pt(x, y) => {
                        if y > p / 2 {
                            (
                                AffPoint::Pt(x, p - y),
                                if a == 0 { 0 } else { n - a },
                                if b == 0 { 0 } else { n - b },
                            )
                        } else {
                            (AffPoint::Pt(x, y), a, b)
                        }
                    }
                }
            };

            // Deterministic Wiener-Zuccherato cycle-free negation step (eliminates fruitless 2-cycles):
            // if adding R[idx] negates into a point whose own bucket is also `idx` (2-cycle),
            // deterministically advance to (idx + 1) % w.
            let step = |pt: AffPoint, a: u64, b: u64| -> (AffPoint, u64, u64) {
                let (c_pt, c_a, c_b) = canon(pt, a, b);
                let base_idx = match c_pt {
                    AffPoint::Inf => 0,
                    AffPoint::Pt(x, _) => (x as usize) % w,
                };
                let mut idx = base_idx;
                for _ in 0..w {
                    let raw = self.add(c_pt, r_pts[idx]);
                    let was_negated = matches!(raw, AffPoint::Pt(_, y) if y > p / 2);
                    let next_bucket = match raw {
                        AffPoint::Inf => 0,
                        AffPoint::Pt(x, _) => (x as usize) % w,
                    };
                    if was_negated && next_bucket == idx {
                        idx = (idx + 1) % w;
                        continue;
                    }
                    let next_a = ((c_a as u128 + r_a[idx] as u128) % n as u128) as u64;
                    let next_b = ((c_b as u128 + r_b[idx] as u128) % n as u128) as u64;
                    return canon(raw, next_a, next_b);
                }
                let raw = self.add(c_pt, r_pts[base_idx]);
                let next_a = ((c_a as u128 + r_a[base_idx] as u128) % n as u128) as u64;
                let next_b = ((c_b as u128 + r_b[base_idx] as u128) % n as u128) as u64;
                canon(raw, next_a, next_b)
            };

            let start_a = 1 + rng.gen_range_u64(n - 1);
            let start_b = 1 + rng.gen_range_u64(n - 1);
            let start_pt = self.add(self.scalar_mul(start_a, g), self.scalar_mul(start_b, q));

            // Brent's cycle detection (1 step per iteration -> fewer group ops than Floyd!)
            let mut power = 1u64;
            let mut lam = 1u64;
            let mut tort = (start_pt, start_a, start_b);
            let mut hare = step(start_pt, start_a, start_b);
            total_ops += 1;

            let max_steps = (16.0 * (n as f64).sqrt()).max(256.0) as u64;
            let mut steps = 0u64;
            let mut found = false;

            while steps < max_steps {
                if self.same_x_orbit(tort.0, hare.0) {
                    found = true;
                    break;
                }
                if power == lam {
                    tort = hare;
                    power *= 2;
                    lam = 0;
                }
                hare = step(hare.0, hare.1, hare.2);
                total_ops += 1;
                lam += 1;
                steps += 1;
            }

            if found {
                // Canonicalize both signs before solving a1 + b1*k == +/- (a2 + b2*k) mod n
                let same_sign = tort.0 == hare.0;
                let (a2, b2) = if same_sign {
                    (hare.1, hare.2)
                } else {
                    (
                        if hare.1 == 0 { 0 } else { n - hare.1 },
                        if hare.2 == 0 { 0 } else { n - hare.2 },
                    )
                };
                let db = if tort.2 >= b2 {
                    tort.2 - b2
                } else {
                    n - (b2 - tort.2)
                };
                if db != 0 {
                    let da = if a2 >= tort.1 {
                        a2 - tort.1
                    } else {
                        n - (tort.1 - a2)
                    };
                    if let Some(inv_db) = inv_mod_u128(db as u128, n as u128) {
                        let k = ((da as u128 * inv_db) % n as u128) as u64;
                        if self.scalar_mul(k, g) == q {
                            return (k, total_ops, restarts);
                        }
                    }
                }
            }
            restarts += 1;
        }
    }

    #[inline]
    fn same_x_orbit(&self, p1: AffPoint, p2: AffPoint) -> bool {
        match (p1, p2) {
            (AffPoint::Inf, AffPoint::Inf) => true,
            (AffPoint::Pt(x1, _), AffPoint::Pt(x2, _)) => x1 == x2,
            _ => false,
        }
    }
}

/// Exact group order `#E(F_p)` by summing Legendre symbols `p + 1 + sum_{x=0}^{p-1} (x^3+ax+b / p)`.
pub fn count_curve_points_fp(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 0;
    let p128 = p as u128;
    let a128 = a as u128;
    let b128 = b as u128;
    for x in 0..p {
        let x128 = x as u128;
        let rhs = (((x128 * x128) % p128 * x128) % p128 + (a128 * x128) % p128 + b128) % p128;
        sum += legendre_symbol(rhs as u64, p);
    }
    ((p as i64) + 1 + sum) as u64
}

/// Deterministic generation of a prime-order, non-anomalous, `j != 0, 1728` curve `E(F_p)` for given prime `p`.
pub fn find_prime_order_curve_for_prime(p: u64, rng: &mut SplitMix64) -> Option<CurveFp> {
    for _ in 0..4000 {
        let a = 1 + rng.gen_range_u64(p - 1);
        let b = 1 + rng.gen_range_u64(p - 1);
        let p128 = p as u128;
        let a3 = (((a as u128 * a as u128) % p128) * a as u128) % p128;
        let b2 = (b as u128 * b as u128) % p128;
        let disc = (4 * a3 + 27 * b2) % p128;
        if disc == 0 {
            continue;
        }
        let n = count_curve_points_fp(p, a, b);
        if n == p || n < 5 || !is_prime_u64(n) {
            continue;
        }
        // Find a generator G (any non-identity point since N is prime)
        for x in 0..p {
            let x128 = x as u128;
            let rhs = (((x128 * x128) % p128 * x128) % p128 + (a as u128 * x128) % p128 + b as u128) % p128;
            if let Some(y) = sqrt_mod_p(rhs as u64, p) {
                if y != 0 {
                    let c = CurveFp {
                        p,
                        a,
                        b,
                        n,
                        g: (x, y),
                    };
                    if c.scalar_mul(n, AffPoint::Pt(x, y)) == AffPoint::Inf {
                        return Some(c);
                    }
                }
            }
        }
    }
    None
}

/// Deterministic generation of `count` distinct `bits`-bit prime-order non-anomalous curves `E(F_p)`.
pub fn generate_prime_order_curves(bits: u32, count: usize, rng: &mut SplitMix64) -> Vec<CurveFp> {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    let mut curves = Vec::with_capacity(count);
    let mut used_primes = Vec::with_capacity(count);
    while curves.len() < count {
        let cand = (lo + rng.gen_range_u64(span)) | 1;
        if cand <= 13 || !is_prime_u64(cand) || used_primes.contains(&cand) {
            continue;
        }
        if let Some(c) = find_prime_order_curve_for_prime(cand, rng) {
            used_primes.push(cand);
            curves.push(c);
        }
    }
    curves
}
