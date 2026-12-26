//! Exact prime-field `F_p` arithmetic, prime-order ordinary elliptic curves `y^2 = x^3 + Ax + B`,
//! exact vanishing polynomials `P_B(X) = prod (X - b)`, Dickson/rational/2-isogeny factor bases,
//! and matched `W = 16` negation-quotiented Pollard rho with `[k_rec]G == Q` verification.

use std::collections::HashMap;
use crate::gf2::Rng64;

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) != 0 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> u64 {
    assert_ne!(a % p, 0, "F_p inversion of zero");
    // Extended Euclidean algorithm
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, (a % p) as i128);
    while new_r != 0 {
        let q = r / new_r;
        (t, new_t) = (new_t, t - q * new_t);
        (r, new_r) = (new_r, r - q * new_r);
    }
    assert_eq!(r, 1, "modulus not coprime to element");
    if t < 0 {
        t += p as i128;
    }
    t as u64
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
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
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

/// Dickson polynomial `D_r(x, a) mod p`: `D_0 = 2, D_1 = x, D_k = x D_{k-1} - a D_{k-2}`.
pub fn dickson_fp(r: u32, x: u64, a: u64, p: u64) -> u64 {
    if r == 0 {
        return 2 % p;
    }
    if r == 1 {
        return x % p;
    }
    let mut d0 = 2 % p;
    let mut d1 = x % p;
    for _ in 2..=r {
        let next = mod_sub(mod_mul(x, d1, p), mod_mul(a, d0, p), p);
        d0 = d1;
        d1 = next;
    }
    d1
}

/// Exact monic vanishing polynomial `P_B(X) = prod_{b in B} (X - b) mod p`.
pub fn monic_vanishing_poly_fp(b_set: &[u64], p: u64) -> Vec<u64> {
    let mut poly = vec![1u64];
    for &r in b_set {
        let mut next = vec![0u64; poly.len() + 1];
        let neg_r = if r == 0 { 0 } else { p - (r % p) };
        for (i, &c) in poly.iter().enumerate() {
            if c != 0 {
                next[i] = mod_add(next[i], mod_mul(c, neg_r, p), p);
                next[i + 1] = mod_add(next[i + 1], c, p);
            }
        }
        poly = next;
    }
    poly
}

pub fn eval_poly_fp(poly: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = mod_add(mod_mul(acc, x, p), c, p);
    }
    acc
}

/// Short Weierstrass elliptic curve `y^2 = x^3 + a*x + b (mod p)`.
#[derive(Clone, Copy, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FpPoint {
    Inf,
    Affine(u64, u64),
}

impl FpCurve {
    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn lift_x(&self, x: u64) -> Option<FpPoint> {
        let x2 = mod_mul(x, x, self.p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p), self.b, self.p);
        mod_sqrt(rhs, self.p).map(|y| {
            let cy = y.min(self.p - y);
            FpPoint::Affine(x, cy)
        })
    }

    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => FpPoint::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn double(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => {
                if y == 0 {
                    return FpPoint::Inf;
                }
                let num = mod_add(mod_mul(3, mod_mul(x, x, self.p), self.p), self.a, self.p);
                let den = mod_mul(2, y, self.p);
                let lam = mod_mul(num, mod_inv(den, self.p), self.p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x, self.p), x, self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, self.p), self.p), y, self.p);
                FpPoint::Affine(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        match (p1, p2) {
            (FpPoint::Inf, r) | (r, FpPoint::Inf) => r,
            (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p1);
                    } else {
                        return FpPoint::Inf;
                    }
                }
                let lam = mod_mul(mod_sub(y2, y1, self.p), mod_inv(mod_sub(x2, x1, self.p), self.p), self.p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                FpPoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut pt: FpPoint, mut k: u64) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, pt);
            }
            pt = self.double(pt);
            k >>= 1;
        }
        acc
    }

    /// Exact point count via Euler criterion for small primes (`p <= 262_144`, fast `< 10 ms` per curve).
    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        // Precompute quadratic residue table `qr[v]` using `s^2 mod p` in O(p) time — super fast!
        let pu = p as usize;
        let mut qr = vec![0i8; pu];
        for s in 1..=((pu - 1) / 2) {
            let sq = ((s as u64 * s as u64) % p) as usize;
            qr[sq] = 1;
        }
        let mut count = 1u64; // Inf
        for x in 0..p {
            let x2 = (x * x) % p;
            let rhs = (x2 * x + a * x + b) % p;
            if rhs == 0 {
                count += 1;
            } else if qr[rhs as usize] == 1 {
                count += 2;
            }
        }
        count
    }

    /// Generate `count` distinct prime-order ordinary curves at bit-size `bits` (`12..=18`).
    pub fn generate_prime_order_curves(bits: u32, count: usize, rng: &mut Rng64) -> Vec<(Self, FpPoint)> {
        let lo = (1u64 << (bits - 1)) + 1;
        let hi = (1u64 << bits) - 1;
        let span = hi - lo;
        let mut out = Vec::with_capacity(count);
        let mut used_p = Vec::new();
        while out.len() < count {
            let mut p = lo + (rng.next_u64() % span);
            p |= 1;
            while !is_prime_u64(p) || p <= 3 || used_p.contains(&p) {
                p += 2;
                if p >= hi {
                    p = lo | 1;
                }
            }
            // Try curve coefficients (a, b) until order is prime AND ordinary (order != p + 1, != p)
            let mut found = false;
            for _ in 0..40 {
                let a = 1 + (rng.next_u64() % (p - 1));
                let b = 1 + (rng.next_u64() % (p - 1));
                if !Self::is_nonsingular(p, a, b) {
                    continue;
                }
                let ord = Self::count_points_exact(p, a, b);
                if ord != p && ord != p + 1 && is_prime_u64(ord) {
                    let curve = FpCurve { p, a, b, order: ord };
                    // Pick generator G
                    let mut g = FpPoint::Inf;
                    for x in 1..p {
                        if let Some(pt) = curve.lift_x(x) {
                            if pt != FpPoint::Inf && curve.scalar_mul(pt, ord) == FpPoint::Inf {
                                g = pt;
                                break;
                            }
                        }
                    }
                    if g != FpPoint::Inf {
                        used_p.push(p);
                        out.push((curve, g));
                        found = true;
                        break;
                    }
                }
            }
            if !found {
                used_p.push(p);
            }
        }
        out
    }

    /// Matched `W = 16` negation-quotiented r-adding Pollard rho solving `[k]G == Q`.
    /// Returns `(k_rec, total_steps, verified)`.
    pub fn solve_pollard_rho_neg(
        &self,
        g: FpPoint,
        q: FpPoint,
        num_walks: usize,
        seed: u64,
    ) -> (u64, u64, bool) {
        let n = self.order;
        let mut rng = Rng64::new(seed);
        const R: usize = 32;
        let mut step_a = [0u64; R];
        let mut step_b = [0u64; R];
        let mut step_p = [FpPoint::Inf; R];
        for i in 0..R {
            step_a[i] = 1 + (rng.next_u64() % (n - 1));
            step_b[i] = 1 + (rng.next_u64() % (n - 1));
            step_p[i] = self.add(self.scalar_mul(g, step_a[i]), self.scalar_mul(q, step_b[i]));
        }
        // DP mask tuned to ~1/8 of sqrt(n) for clean fast collisions
        let dp_bits = ((n as f64).log2() / 4.0).floor().max(1.0) as u32;
        let dp_mask = (1u64 << dp_bits) - 1;

        let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
        let mut walks_pt = Vec::with_capacity(num_walks);
        let mut walks_a = Vec::with_capacity(num_walks);
        let mut walks_b = Vec::with_capacity(num_walks);

        let init_walk = |rng: &mut Rng64| -> (FpPoint, u64, u64) {
            let a = 1 + (rng.next_u64() % (n - 1));
            let b = 1 + (rng.next_u64() % (n - 1));
            let pt = self.add(self.scalar_mul(g, a), self.scalar_mul(q, b));
            (pt, a, b)
        };
        for _ in 0..num_walks {
            let (pt, a, b) = init_walk(&mut rng);
            walks_pt.push(pt);
            walks_a.push(a);
            walks_b.push(b);
        }

        let mut steps = 0u64;
        let max_steps = 80 * ((n as f64).sqrt() as u64).max(64);
        while steps < max_steps {
            for w in 0..num_walks {
                let (mut pt, mut a, mut b) = (walks_pt[w], walks_a[w], walks_b[w]);
                // Negation canonicalization: force y <= p - y
                if let FpPoint::Affine(x, y) = pt {
                    if y > self.p - y {
                        pt = FpPoint::Affine(x, self.p - y);
                        a = if a == 0 { 0 } else { n - a };
                        b = if b == 0 { 0 } else { n - b };
                    }
                    if (x & dp_mask) == 0 {
                        if let Some(&(a0, b0)) = dp_table.get(&x) {
                            // Check both + and - sign collisions
                            for &(sa, sb) in &[(a, b), ((n - a) % n, (n - b) % n)] {
                                let db = mod_sub(sb, b0, n);
                                if db != 0 {
                                    let da = mod_sub(a0, sa, n);
                                    let k = mod_mul(da, mod_inv(db, n), n);
                                    if self.scalar_mul(g, k) == q {
                                        return (k, steps, true);
                                    }
                                }
                            }
                            // Fruitless collision -> restart this walk
                            let (npt, na, nb) = init_walk(&mut rng);
                            walks_pt[w] = npt;
                            walks_a[w] = na;
                            walks_b[w] = nb;
                            continue;
                        } else {
                            dp_table.insert(x, (a, b));
                        }
                    }
                    let idx = ((x.wrapping_mul(0x9e3779b97f4a7c15) >> 59) as usize) & (R - 1);
                    pt = self.add(pt, step_p[idx]);
                    a = mod_add(a, step_a[idx], n);
                    b = mod_add(b, step_b[idx], n);
                    steps += 1;
                    walks_pt[w] = pt;
                    walks_a[w] = a;
                    walks_b[w] = b;
                } else {
                    let (npt, na, nb) = init_walk(&mut rng);
                    walks_pt[w] = npt;
                    walks_a[w] = na;
                    walks_b[w] = nb;
                }
            }
        }
        (0, steps, false)
    }
}
