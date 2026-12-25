//! Exact prime-field `F_p`, cubic splitting-field `F_{p^3}`, deterministic Miller-Rabin,
//! Legendre/cubic characters, short-Weierstrass `E(F_p)`, and fast Mestre-BSGS point counting.

use std::collections::HashMap;

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64(u64);

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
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
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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
        t += m as i128;
    }
    Some(t as u64)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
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

/// Legendre symbol `(a / p) in {-1, 0, +1}` for odd prime `p`.
pub fn legendre(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = mod_pow(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Cubic residue character `a^{(p-1)/3} mod p` for prime `p == 1 mod 3`.
pub fn cubic_char(a: u64, p: u64) -> u64 {
    debug_assert_eq!((p - 1) % 3, 0);
    let r = a % p;
    if r == 0 {
        return 0;
    }
    mod_pow(r, (p - 1) / 3, p)
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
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

/// Exact element of `F_{p^3} = F_p[theta] / (theta^3 + a*theta + b)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3 {
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

impl Fp3 {
    pub fn one() -> Self {
        Self {
            c0: 1,
            c1: 0,
            c2: 0,
        }
    }

    /// Multiply two elements modulo `theta^3 = -a*theta - b`.
    pub fn mul(self, o: Self, a: u64, b: u64, p: u64) -> Self {
        let d0 = mod_mul(self.c0, o.c0, p);
        let d1 = mod_add(mod_mul(self.c0, o.c1, p), mod_mul(self.c1, o.c0, p), p);
        let d2 = mod_add(
            mod_add(mod_mul(self.c0, o.c2, p), mod_mul(self.c1, o.c1, p), p),
            mod_mul(self.c2, o.c0, p),
            p,
        );
        let d3 = mod_add(mod_mul(self.c1, o.c2, p), mod_mul(self.c2, o.c1, p), p);
        let d4 = mod_mul(self.c2, o.c2, p);
        // theta^3 = -a*theta - b; theta^4 = -a*theta^2 - b*theta
        let neg_a = mod_sub(0, a % p, p);
        let neg_b = mod_sub(0, b % p, p);
        let c0 = mod_add(d0, mod_mul(d3, neg_b, p), p);
        let c1 = mod_add(
            mod_add(d1, mod_mul(d3, neg_a, p), p),
            mod_mul(d4, neg_b, p),
            p,
        );
        let c2 = mod_add(d2, mod_mul(d4, neg_a, p), p);
        Self { c0, c1, c2 }
    }

    pub fn pow_u128(mut base: Self, mut exp: u128, a: u64, b: u64, p: u64) -> Self {
        let mut acc = Self::one();
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(base, a, b, p);
            }
            base = base.mul(base, a, b, p);
            exp >>= 1;
        }
        acc
    }

    /// Quadratic character `(x - theta)^{(p^3 - 1)/2} in F_{p^3}` for `E: y^2 = x^3 + a x + b`.
    pub fn kummer_delta2_fp3(x: u64, a: u64, b: u64, p: u64) -> Self {
        let elem = Self {
            c0: x % p,
            c1: mod_sub(0, 1, p),
            c2: 0,
        };
        let p128 = p as u128;
        let exp = (p128 * p128 * p128 - 1) / 2;
        Self::pow_u128(elem, exp, a, b, p)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn is_nonsingular(&self) -> bool {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Infinity => PointFp::Infinity,
            PointFp::Affine { x, y } => PointFp::Affine {
                x,
                y: mod_sub(0, y, self.p),
            },
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        match (p1, p2) {
            (PointFp::Infinity, q) => q,
            (q, PointFp::Infinity) => q,
            (PointFp::Affine { x: x1, y: y1 }, PointFp::Affine { x: x2, y: y2 }) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return PointFp::Infinity;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv(den, p).expect("non-zero 2y");
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    PointFp::Affine { x: x3, y: y3 }
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv(den, p).expect("non-zero x2-x1");
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    PointFp::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: PointFp) -> PointFp {
        let mut acc = PointFp::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        for _ in 0..10_000 {
            let x = rng.gen_range(self.p);
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    let y_final = if (rng.next_u64() & 1) == 0 {
                        y
                    } else {
                        mod_sub(0, y, self.p)
                    };
                    return PointFp::Affine { x, y: y_final };
                }
            }
        }
        panic!("failed to sample random point on E(F_p)");
    }

    /// Exact order `#E(F_p)` via Hasse-interval BSGS across random curve & quadratic-twist points.
    pub fn count_points_exact(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        if p <= 2048 {
            // Direct Legendre sum for tiny primes
            let mut cnt = 1u64;
            for x in 0..p {
                let rhs = mod_add(
                    mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(self.a, x, p), p),
                    self.b,
                    p,
                );
                let l = legendre(rhs, p);
                cnt = ((cnt as i64) + 1 + (l as i64)) as u64;
            }
            return cnt;
        }
        let h_bound = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
        let lo = (p + 1).saturating_sub(h_bound);
        let hi = p + 1 + h_bound;

        // Non-residue for quadratic twist
        let mut d_nr = 2u64;
        while legendre(d_nr, p) != -1 {
            d_nr += 1;
        }
        let twist = CurveFp {
            p,
            a: mod_mul(self.a, mod_mul(d_nr, d_nr, p), p),
            b: mod_mul(self.b, mod_mul(mod_mul(d_nr, d_nr, p), d_nr, p), p),
        };

        let mut candidates: Vec<u64> = Vec::new();
        for round in 0..16 {
            let use_twist = (round & 1) == 1;
            let curve = if use_twist { &twist } else { self };
            let pt = curve.random_point(rng);
            let m = ((2.0 * (h_bound as f64)).sqrt().ceil() as u64).max(4);
            let mut table: HashMap<PointFp, Vec<u64>> = HashMap::with_capacity((m as usize) * 2);
            let mut cur = PointFp::Infinity;
            for j in 0..=m {
                table.entry(cur).or_default().push(j);
                cur = curve.add(cur, pt);
            }
            let step = curve.mul(m, pt);
            let neg_step = curve.neg(step);
            let mut g_pt = curve.mul(lo, pt);
            let mut local_cands = Vec::new();
            let max_i = ((hi - lo) / m) + 2;
            for i in 0..=max_i {
                if let Some(js) = table.get(&g_pt) {
                    for &j in js {
                        let ord_curve = lo + i * m + j;
                        if ord_curve >= lo && ord_curve <= hi {
                            let ord_e = if use_twist {
                                2 * (p + 1) - ord_curve
                            } else {
                                ord_curve
                            };
                            if ord_e >= lo && ord_e <= hi && curve.mul(ord_curve, pt) == PointFp::Infinity {
                                local_cands.push(ord_e);
                            }
                        }
                    }
                }
                g_pt = curve.add(g_pt, neg_step);
            }
            local_cands.sort_unstable();
            local_cands.dedup();
            if candidates.is_empty() {
                candidates = local_cands;
            } else {
                candidates.retain(|c| local_cands.binary_search(c).is_ok());
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback exact Legendre count if multiple Hasse-interval candidates survived
        let mut cnt = 1u64;
        for x in 0..p {
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            let l = legendre(rhs, p);
            cnt = ((cnt as i64) + 1 + (l as i64)) as u64;
        }
        cnt
    }

    /// Check if `x^3 + a*x + b` has any root in `F_p` (i.e., `E[2](F_p) != {O}`).
    /// Uses fast Cantor-Zassenhaus / gcd(`x^p - x`, `f(x)`) in `F_p[x]/(f(x))`!
    pub fn has_rational_2_torsion(&self) -> bool {
        // Compute x^p mod (x^3 + a x + b) using Fp3!
        let x_elem = Fp3 { c0: 0, c1: 1, c2: 0 };
        let xp = Fp3::pow_u128(x_elem, self.p as u128, self.a, self.b, self.p);
        // x^p - x == 0 mod f(x) iff f splits completely; gcd(x^p - x, f) != 1 iff at least 1 root
        let g = [
            xp.c0,
            mod_sub(xp.c1, 1, self.p),
            xp.c2,
        ];
        poly_gcd_deg(&[self.b, self.a, 0, 1], &g, self.p) > 0
    }

    /// Check if 3-division polynomial `psi_3(x) = 3 x^4 + 6 a x^2 + 12 b x - a^2` has a root
    /// whose `y^2 = x^3 + a x + b` is a square in `F_p` (equivalently `3 | #E(F_p)`).
    pub fn has_rational_3_torsion_order(&self, group_order: u64) -> bool {
        group_order.is_multiple_of(3)
    }
}

fn poly_trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut d = b.to_vec();
    poly_trim(&mut d);
    if d.is_empty() {
        return r;
    }
    let inv_lead = mod_inv(*d.last().unwrap(), p).unwrap();
    while r.len() >= d.len() {
        let coef = mod_mul(*r.last().unwrap(), inv_lead, p);
        let shift = r.len() - d.len();
        for i in 0..d.len() {
            let sub = mod_mul(coef, d[i], p);
            r[shift + i] = mod_sub(r[shift + i], sub, p);
        }
        poly_trim(&mut r);
    }
    r
}

fn poly_gcd_deg(a: &[u64], b: &[u64], p: u64) -> usize {
    let mut u = a.to_vec();
    let mut v = b.to_vec();
    poly_trim(&mut u);
    poly_trim(&mut v);
    while !v.is_empty() {
        let r = poly_rem(&u, &v, p);
        u = v;
        v = r;
    }
    if u.is_empty() {
        0
    } else {
        u.len() - 1
    }
}

pub fn next_prime_in_bits(bits: u32, start_offset: u64, mod3_eq1: bool) -> u64 {
    let base = (1u64 << (bits - 1)) + (start_offset % (1u64 << (bits - 2)));
    let mut cand = base | 1;
    let limit = 1u64 << bits;
    while cand < limit {
        if (!mod3_eq1 || cand % 3 == 1) && is_prime_u64(cand) {
            return cand;
        }
        cand += 2;
    }
    panic!("no prime found in {bits} bits");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bsgs_matches_exhaustive_count() {
        let mut rng = SplitMix64::new(42);
        for &p in &[1009u64, 4099, 16381] {
            let curve = CurveFp { p, a: 7, b: 13 };
            let bsgs = curve.count_points_exact(&mut rng);
            let mut exact = 1u64;
            for x in 0..p {
                let rhs = mod_add(
                    mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(curve.a, x, p), p),
                    curve.b,
                    p,
                );
                exact = ((exact as i64) + 1 + (legendre(rhs, p) as i64)) as u64;
            }
            assert_eq!(bsgs, exact);
        }
    }

    #[test]
    fn test_fp3_kummer_trivial_on_prime_order() {
        // Find a small prime-order curve and check delta_2^{(F_{p^3})}(P) == 1
        let mut rng = SplitMix64::new(999);
        let p = 1009u64;
        let mut found = false;
        for b in 1..200u64 {
            let c = CurveFp { p, a: 3, b };
            if !c.is_nonsingular() {
                continue;
            }
            let n = c.count_points_exact(&mut rng);
            if is_prime_u64(n) && n > 5 {
                assert!(!c.has_rational_2_torsion());
                let g = c.random_point(&mut rng);
                for k in 1..25u64 {
                    if let PointFp::Affine { x, .. } = c.mul(k, g) {
                        let d = Fp3::kummer_delta2_fp3(x, c.a, c.b, p);
                        assert_eq!(d, Fp3::one());
                    }
                }
                found = true;
                break;
            }
        }
        assert!(found);
    }
}
