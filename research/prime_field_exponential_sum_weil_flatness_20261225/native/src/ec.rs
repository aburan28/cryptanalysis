#![forbid(unsafe_code)]

use crate::prng::SplitMix64;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    #[inline]
    pub fn mul_mod(&mut self, a: u64, b: u64, p: u64) -> u64 {
        self.fmul += 1;
        (((a as u128) * (b as u128)) % (p as u128)) as u64
    }

    #[inline]
    pub fn sq_mod(&mut self, a: u64, p: u64) -> u64 {
        self.fmul += 1;
        (((a as u128) * (a as u128)) % (p as u128)) as u64
    }

    #[inline]
    pub fn inv_mod(&mut self, a: u64, p: u64) -> u64 {
        self.finv += 1;
        inv_mod_u64(a, p)
    }

    pub fn pow_mod(&mut self, mut base: u64, mut exp: u64, p: u64) -> u64 {
        let mut res = 1u64;
        base %= p;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = self.mul_mod(res, base, p);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sq_mod(base, p);
            }
        }
        res
    }

    pub fn legendre(&mut self, a: u64, p: u64) -> i8 {
        let x = a % p;
        if x == 0 {
            return 0;
        }
        let r = self.pow_mod(x, (p - 1) >> 1, p);
        if r == 1 {
            1
        } else {
            -1
        }
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= (p as u128) {
        (s - (p as u128)) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mul_mod_u64(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod_u64(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod_u64(res, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_u64(base, base, p);
        }
    }
    res
}

pub fn inv_mod_u64(a: u64, p: u64) -> u64 {
    assert!(a != 0 && a < p, "cannot invert 0 mod p");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = a as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert!(r == 1, "not invertible mod p");
    if t < 0 {
        t += p as i128;
    }
    t as u64
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn legendre_u64(a: u64, p: u64) -> i8 {
    let x = a % p;
    if x == 0 {
        return 0;
    }
    let r = pow_mod_u64(x, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Deterministic Miller-Rabin primality test valid for all u64.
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
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod_u64(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod_u64(x, x, n);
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

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod_u64(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_u64(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_u64(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_u64(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_u64(z, q, p);
    let mut t = pow_mod_u64(n, q, p);
    let mut r = pow_mod_u64(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mul_mod_u64(t, t, p);
        while tmp != 1 {
            tmp = mul_mod_u64(tmp, tmp, p);
            i += 1;
        }
        let b = pow_mod_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod_u64(b, b, p);
        t = mul_mod_u64(t, c, p);
        r = mul_mod_u64(r, b, p);
    }
    Some(r)
}

/// Montgomery batch inversion mod p. Zero inputs yield 0; nonzero inputs yield exact inverse.
pub fn batch_inv_mod(vals: &[u64], p: u64) -> Vec<u64> {
    let n = vals.len();
    if n == 0 {
        return Vec::new();
    }
    let mut prefix = vec![1u64; n];
    let mut acc = 1u64;
    for i in 0..n {
        prefix[i] = acc;
        if vals[i] != 0 {
            acc = mul_mod_u64(acc, vals[i], p);
        }
    }
    let mut inv_acc = inv_mod_u64(acc, p);
    let mut out = vec![0u64; n];
    for i in (0..n).rev() {
        if vals[i] != 0 {
            out[i] = mul_mod_u64(inv_acc, prefix[i], p);
            inv_acc = mul_mod_u64(inv_acc, vals[i], p);
        }
    }
    out
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const INF: Self = Self {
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
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mul_mod_u64(pt.y, pt.y, self.p);
        let x2 = mul_mod_u64(pt.x, pt.x, self.p);
        let x3 = mul_mod_u64(x2, pt.x, self.p);
        let ax = mul_mod_u64(self.a, pt.x, self.p);
        let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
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

    pub fn add_counted(&self, p1: Point, p2: Point, cnt: &mut FieldCounter) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if p1.y != p2.y || p1.y == 0 {
                return Point::INF;
            }
            let x2 = cnt.sq_mod(p1.x, p);
            let num = add_mod(add_mod(add_mod(x2, x2, p), x2, p), self.a, p);
            let den = add_mod(p1.y, p1.y, p);
            let inv = cnt.inv_mod(den, p);
            let lam = cnt.mul_mod(num, inv, p);
            let lam2 = cnt.sq_mod(lam, p);
            let x3 = sub_mod(sub_mod(lam2, p1.x, p), p1.x, p);
            let y3 = sub_mod(cnt.mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
            return Point::new(x3, y3);
        }
        let num = sub_mod(p2.y, p1.y, p);
        let den = sub_mod(p2.x, p1.x, p);
        let inv = cnt.inv_mod(den, p);
        let lam = cnt.mul_mod(num, inv, p);
        let lam2 = cnt.sq_mod(lam, p);
        let x3 = sub_mod(sub_mod(lam2, p1.x, p), p2.x, p);
        let y3 = sub_mod(cnt.mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
        Point::new(x3, y3)
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = FieldCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: Point, cnt: &mut FieldCounter) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, cnt);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, cnt);
            }
        }
        acc
    }

    pub fn scalar_mul(&self, k: u64, base: Point) -> Point {
        let mut dummy = FieldCounter::default();
        self.scalar_mul_counted(k, base, &mut dummy)
    }

    /// Batch compute x(Q + P_m) for all m using a single Montgomery batch inversion.
    /// Returns Option<u64> (None if sum is INF).
    pub fn batch_add_x(&self, q: Point, shifts: &[Point]) -> Vec<Option<u64>> {
        let m = shifts.len();
        let p = self.p;
        let mut dens = vec![0u64; m];
        let mut nums = vec![0u64; m];
        let mut is_inf = vec![false; m];
        let mut direct_x = vec![None; m];

        for (i, &s) in shifts.iter().enumerate() {
            if q.inf {
                if s.inf {
                    is_inf[i] = true;
                } else {
                    direct_x[i] = Some(s.x);
                }
            } else if s.inf {
                direct_x[i] = Some(q.x);
            } else if q.x == s.x {
                if q.y != s.y || q.y == 0 {
                    is_inf[i] = true;
                } else {
                    let x2 = mul_mod_u64(q.x, q.x, p);
                    nums[i] = add_mod(add_mod(add_mod(x2, x2, p), x2, p), self.a, p);
                    dens[i] = add_mod(q.y, q.y, p);
                }
            } else {
                nums[i] = sub_mod(s.y, q.y, p);
                dens[i] = sub_mod(s.x, q.x, p);
            }
        }

        let invs = batch_inv_mod(&dens, p);
        let mut out = Vec::with_capacity(m);
        for i in 0..m {
            if is_inf[i] {
                out.push(None);
            } else if let Some(dx) = direct_x[i] {
                out.push(Some(dx));
            } else {
                let lam = mul_mod_u64(nums[i], invs[i], p);
                let lam2 = mul_mod_u64(lam, lam, p);
                let x3 = sub_mod(sub_mod(lam2, q.x, p), shifts[i].x, p);
                out.push(Some(x3));
            }
        }
        out
    }
}

pub fn sample_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut cand = rng.next_range(lo, hi) | 1;
        if cand < lo {
            cand += 2;
        }
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Exact order #E(F_p) by Legendre sum (fast for p <= 2^15).
pub fn exact_curve_order_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = mul_mod_u64(x, x, p);
        let x3 = mul_mod_u64(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod_u64(a, x, p), p), b, p);
        sum += legendre_u64(rhs, p) as i64;
    }
    sum as u64
}

fn find_point_on_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Point {
    loop {
        let x = rng.next_range(1, p);
        let x2 = mul_mod_u64(x, x, p);
        let x3 = mul_mod_u64(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod_u64(a, x, p), p), b, p);
        if let Some(y) = sqrt_mod_u64(rhs, p) {
            if y != 0 {
                return Point::new(x, y);
            }
        }
    }
}

/// Find a prime-order non-anomalous cold curve E(F_p) with j != 0, 1728.
/// Uses Hasse-interval BSGS when p > 8192 and exact Legendre counting when p <= 8192.
pub fn sample_cold_prime_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = sample_prime_bits(bits, rng);
        // Try several curves over this prime before resampling p
        for _ in 0..16 {
            let a = rng.next_range(1, p);
            let b = rng.next_range(1, p);
            // Discriminant != 0 and j != 0 (a != 0), j != 1728 (b != 0)
            let a3 = mul_mod_u64(mul_mod_u64(a, a, p), a, p);
            let b2 = mul_mod_u64(b, b, p);
            let disc = add_mod(mul_mod_u64(4, a3, p), mul_mod_u64(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if p <= 8192 {
                let n = exact_curve_order_legendre(p, a, b);
                if n != p && is_prime_u64(n) {
                    let g = find_point_on_curve(p, a, b, rng);
                    let curve = Curve { p, a, b, n, g };
                    debug_assert!(curve.is_on_curve(g));
                    debug_assert!(curve.scalar_mul(n, g).inf);
                    return curve;
                }
            } else {
                // Hasse-interval BSGS on a random point P
                let pt = find_point_on_curve(p, a, b, rng);
                let tmp = Curve {
                    p,
                    a,
                    b,
                    n: 0,
                    g: pt,
                };
                if let Some(n) = hasse_prime_order_bsgs(&tmp, pt) {
                    if n != p && is_prime_u64(n) {
                        let curve = Curve {
                            p,
                            a,
                            b,
                            n,
                            g: pt,
                        };
                        debug_assert!(curve.is_on_curve(pt));
                        debug_assert!(curve.scalar_mul(n, pt).inf);
                        return curve;
                    }
                }
            }
        }
    }
}

/// Search Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)] for a prime order N with [N]P = INF.
/// Since N > 4*sqrt(p) for p > 20, any prime N in the Hasse interval annihilating P != INF
/// is provably the exact group order #E(F_p).
fn hasse_prime_order_bsgs(curve: &Curve, pt: Point) -> Option<u64> {
    let p = curve.p;
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let m = ((bound as f64).sqrt().ceil() as u64).max(2);
    let mut baby: HashMap<u64, u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = Point::INF;
    for j in 0..=m {
        if !cur.inf {
            baby.entry(cur.x).or_insert(j);
        }
        cur = curve.add(cur, pt);
    }
    let step = curve.scalar_mul(m, pt);
    let neg_step = curve.neg(step);
    let base = curve.scalar_mul(p + 1, pt);
    let max_i = bound / m + 2;

    let mut pos_g = base;
    let mut neg_g = base;
    for i in 0..=max_i {
        for &(cand_pt, sign) in &[(pos_g, 1i64), (neg_g, -1i64)] {
            if cand_pt.inf {
                let cand_n = ((p as i64) + 1 + sign * ((i * m) as i64)) as u64;
                if is_prime_u64(cand_n) && curve.scalar_mul(cand_n, pt).inf {
                    return Some(cand_n);
                }
            } else if let Some(&j) = baby.get(&cand_pt.x) {
                for &jsign in &[-1i64, 1i64] {
                    let t = sign * ((i * m) as i64) + jsign * (j as i64);
                    let cand_n = ((p as i64) + 1 + t) as u64;
                    if cand_n > p + 1 - bound
                        && cand_n < p + 1 + bound
                        && is_prime_u64(cand_n)
                        && curve.scalar_mul(cand_n, pt).inf
                    {
                        return Some(cand_n);
                    }
                }
            }
        }
        pos_g = curve.add(pos_g, step);
        neg_g = curve.add(neg_g, neg_step);
    }
    None
}

/// Sample a cyclic composite-order curve E(F_p) of order N = d * r with r prime, gcd(d, r) = 1.
pub fn sample_composite_curve(bits: u32, d: u64, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = sample_prime_bits(bits, rng);
        for _ in 0..16 {
            let a = rng.next_range(1, p);
            let b = rng.next_range(1, p);
            let a3 = mul_mod_u64(mul_mod_u64(a, a, p), a, p);
            let b2 = mul_mod_u64(b, b, p);
            let disc = add_mod(mul_mod_u64(4, a3, p), mul_mod_u64(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let n = exact_curve_order_legendre(p, a, b);
            if !n.is_multiple_of(d) {
                continue;
            }
            let r = n / d;
            if r < 256 || !is_prime_u64(r) || gcd_u64(d, r) != 1 {
                continue;
            }
            let tmp = Curve {
                p,
                a,
                b,
                n,
                g: Point::INF,
            };
            // Find generator G of exact order N = d * r
            for _ in 0..32 {
                let cand = find_point_on_curve(p, a, b, rng);
                if !tmp.scalar_mul(r, cand).inf
                    && !tmp.scalar_mul(d, cand).inf
                    && tmp.scalar_mul(n, cand).inf
                {
                    return Curve {
                        p,
                        a,
                        b,
                        n,
                        g: cand,
                    };
                }
            }
        }
    }
}
