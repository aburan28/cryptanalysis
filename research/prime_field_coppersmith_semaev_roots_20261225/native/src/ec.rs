//! Prime-field elliptic curve arithmetic over `F_p`, deterministic Miller-Rabin,
//! Tonelli-Shanks, BSGS prime-order curve generation, and W=16 cycle-free Pollard rho.

use std::collections::HashMap;

use crate::poly_fq::SplitMix64;

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (if s >= p as u128 { s - p as u128 } else { s }) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    // Extended Euclidean algorithm
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += p as i128;
    }
    Some(t as u64)
}

/// Deterministic Miller-Rabin exact for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &BASES {
        let a_mod = a % n;
        if a_mod == 0 {
            continue;
        }
        let mut x = mod_pow(a_mod, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 0..(s - 1) {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

/// Tonelli-Shanks square root mod odd prime `p`. Returns `Some(y)` with `y <= (p-1)/2`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) >> 1, p) != 1 {
        return None;
    }
    let r = if p % 4 == 3 {
        mod_pow(n, (p + 1) >> 2, p)
    } else {
        let mut q = p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while mod_pow(z, (p - 1) >> 1, p) != p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = mod_pow(z, q, p);
        let mut t = mod_pow(n, q, p);
        let mut r = mod_pow(n, (q + 1) >> 1, p);
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = mod_mul(t, t, p);
            while tmp != 1 {
                tmp = mod_mul(tmp, tmp, p);
                i += 1;
            }
            let b = mod_pow(c, 1u64 << (m - i - 1), p);
            m = i;
            c = mod_mul(b, b, p);
            t = mod_mul(t, c, p);
            r = mod_mul(r, b, p);
        }
        r
    };
    let canon = r.min(p - r);
    debug_assert_eq!(mod_mul(canon, canon, p), n);
    Some(canon)
}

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
    pub generator: Point,
    pub family: &'static str,
    pub bits: u32,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let Some(inv) = mod_inv(den, self.p) else {
                        return Point::Inf;
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let Some(inv) = mod_inv(den, self.p) else {
                        return Point::Inf;
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Lift an x-coordinate to its canonical affine point `(x, y)` with `y <= (p-1)/2`.
    pub fn lift_x(&self, x: u64) -> Option<Point> {
        if x >= self.p {
            return None;
        }
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
        mod_sqrt(rhs, self.p).map(|y| Point::Affine(x, y))
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = 1 + rng.next_range(self.p - 1);
            if let Some(pt) = self.lift_x(x) {
                return pt;
            }
        }
    }
}

fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

/// Check whether `E(F_p)` has strictly prime order `N` using BSGS over the Hasse interval.
/// For `p >= 64`, if `[N]P = O` with `N` prime inside `[p+1-2*sqrt(p), p+1+2*sqrt(p)]` and `P != O`,
/// then `ord(P) = N > #E(F_p)/2`, proving `#E(F_p) = N` unconditionally!
fn find_prime_order_bsgs(curve: &Curve, pt: Point) -> Option<u64> {
    if pt == Point::Inf {
        return None;
    }
    let p = curve.p;
    let two_sqrt_p = 2 * isqrt_u64(p) + 2;
    let m = isqrt_u64(two_sqrt_p) + 2;
    let mut table: HashMap<Point, u64> = HashMap::with_capacity((m + 2) as usize);
    let mut cur = Point::Inf;
    for j in 0..=m {
        table.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let step_pt = curve.mul(pt, m);
    let neg_step_pt = curve.neg(step_pt);
    let q0 = curve.mul(pt, p + 1);
    let max_k = two_sqrt_p / m + 2;

    let mut pos_g = q0;
    let mut neg_g = q0;
    for k in 0..=max_k {
        // Check pos_g = Q0 + k*m*P == +-j*P
        if let Some(&j) = table.get(&pos_g) {
            let n1 = (p + 1) as i128 + (k * m) as i128 - (j as i128);
            if n1 > 0 && is_prime_u64(n1 as u64) && curve.mul(pt, n1 as u64) == Point::Inf {
                return Some(n1 as u64);
            }
        }
        if let Some(&j) = table.get(&curve.neg(pos_g)) {
            let n2 = (p + 1) as i128 + (k * m) as i128 + (j as i128);
            if n2 > 0 && is_prime_u64(n2 as u64) && curve.mul(pt, n2 as u64) == Point::Inf {
                return Some(n2 as u64);
            }
        }
        if k > 0 {
            if let Some(&j) = table.get(&neg_g) {
                let n3 = (p + 1) as i128 - (k * m) as i128 - (j as i128);
                if n3 > 0 && is_prime_u64(n3 as u64) && curve.mul(pt, n3 as u64) == Point::Inf {
                    return Some(n3 as u64);
                }
            }
            if let Some(&j) = table.get(&curve.neg(neg_g)) {
                let n4 = (p + 1) as i128 - (k * m) as i128 + (j as i128);
                if n4 > 0 && is_prime_u64(n4 as u64) && curve.mul(pt, n4 as u64) == Point::Inf {
                    return Some(n4 as u64);
                }
            }
        }
        pos_g = curve.add(pos_g, step_pt);
        neg_g = curve.add(neg_g, neg_step_pt);
    }
    None
}

pub fn generate_prime(bits: u32, mod3_eq1: bool, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let mask = lo - 1;
    loop {
        let mut cand = lo | (rng.next_u64() & mask) | 1;
        if mod3_eq1 && cand % 3 != 1 {
            cand += 2;
            if cand >= (1u64 << bits) {
                continue;
            }
        }
        if (!mod3_eq1 || cand % 3 == 1) && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Deterministically generate a strictly prime-order curve `E(F_p)` of `bits` bits.
pub fn generate_prime_order_curve(bits: u32, is_j0: bool, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = generate_prime(bits, is_j0, rng);
        for _attempt in 0..80 {
            let a = if is_j0 {
                0
            } else {
                1 + rng.next_range(p - 1)
            };
            let b = 1 + rng.next_range(p - 1);
            // Discriminant 4 a^3 + 27 b^2 != 0 mod p
            let disc = mod_add(
                mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
                mod_mul(27, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let tmp = Curve {
                p,
                a,
                b,
                order: 0,
                generator: Point::Inf,
                family: if is_j0 { "j0" } else { "generic" },
                bits,
            };
            let pt = tmp.random_point(rng);
            if let Some(ord) = find_prime_order_bsgs(&tmp, pt) {
                // Verify non-anomalous (ord != p) and exact order
                if ord != p && tmp.mul(pt, ord) == Point::Inf {
                    return Curve {
                        p,
                        a,
                        b,
                        order: ord,
                        generator: pt,
                        family: if is_j0 { "j0" } else { "generic" },
                        bits,
                    };
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u32,
    pub s_rho: f64,
}

/// Teske `W = 16`-adding cycle-free Pollard rho with Brent cycle detection and
/// deterministic restart on degenerate collisions (`[k_rec]P == Q` verified).
pub fn pollard_rho_w16(curve: &Curve, q: Point, rng: &mut SplitMix64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let p_gen = curve.generator;
    let mut total_ops = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut m_a = [0u64; W];
        let mut m_b = [0u64; W];
        let mut m_pt = [Point::Inf; W];
        for i in 0..W {
            m_a[i] = 1 + rng.next_range(n - 1);
            m_b[i] = 1 + rng.next_range(n - 1);
            m_pt[i] = curve.add(curve.mul(p_gen, m_a[i]), curve.mul(q, m_b[i]));
        }

        let step = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (x as usize) & (W - 1),
            };
            *ops += 1;
            (
                curve.add(pt, m_pt[idx]),
                mod_add(a, m_a[idx], n),
                mod_add(b, m_b[idx], n),
            )
        };

        let a0 = 1 + rng.next_range(n - 1);
        let b0 = 1 + rng.next_range(n - 1);
        let x0 = curve.add(curve.mul(p_gen, a0), curve.mul(q, b0));

        let (mut tort_pt, mut tort_a, mut tort_b) = (x0, a0, b0);
        let (mut hare_pt, mut hare_a, mut hare_b) = step(x0, a0, b0, &mut total_ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 20 * isqrt_u64(n) + 2000;
        let mut steps = 0u64;

        while tort_pt != hare_pt && steps < max_steps {
            if power == lam {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step(hare_pt, hare_a, hare_b, &mut total_ops);
            hare_pt = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            steps += 1;
        }

        if tort_pt == hare_pt {
            let db = mod_sub(hare_b, tort_b, n);
            if db != 0 {
                let da = mod_sub(tort_a, hare_a, n);
                if let Some(inv_db) = mod_inv(db, n) {
                    let k = mod_mul(da, inv_db, n);
                    let verified = curve.mul(p_gen, k) == q;
                    if verified {
                        return RhoResult {
                            recovered_k: k,
                            verified: true,
                            group_ops: total_ops,
                            restarts,
                            s_rho: (total_ops as f64) / (n as f64).sqrt(),
                        };
                    }
                }
            }
        }
        restarts += 1;
        if restarts > 16 {
            return RhoResult {
                recovered_k: 0,
                verified: false,
                group_ops: total_ops,
                restarts,
                s_rho: (total_ops as f64) / (n as f64).sqrt(),
            };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prime_order_curve_and_pollard_rho() {
        let mut rng = SplitMix64::new(42);
        let curve = generate_prime_order_curve(16, false, &mut rng);
        assert!(is_prime_u64(curve.p));
        assert!(is_prime_u64(curve.order));
        assert_eq!(curve.mul(curve.generator, curve.order), Point::Inf);
        let secret = 12345 % curve.order;
        let q = curve.mul(curve.generator, secret);
        let res = pollard_rho_w16(&curve, q, &mut rng);
        assert!(res.verified);
        assert_eq!(res.recovered_k, secret);
    }
}
