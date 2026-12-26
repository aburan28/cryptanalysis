//! Exact prime-field F_p arithmetic, short-Weierstrass E(F_p) group operations,
//! prime-order curve generation, and O(1)-RAM W=16 negation Pollard rho.

use crate::prng::SplitMix64;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut newt: i128 = 1;
    let mut r: i128 = m as i128;
    let mut newr: i128 = (a % m) as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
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
    while d.is_multiple_of(2) {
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

impl Curve {
    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(
                        mod_mul(3, mod_mul(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_add(y1, y1, self.p);
                    let Some(inv) = mod_inv(den, self.p) else {
                        return Point::Inf;
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(
                        mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let Some(inv) = mod_inv(den, self.p) else {
                        return Point::Inf;
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(
                        mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut pt: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn wrapped_x_dist(&self, pt: Point, xq: u64) -> u64 {
        match pt {
            Point::Inf => self.p,
            Point::Affine(x, _) => {
                let d = x.abs_diff(xq);
                d.min(self.p - d)
            }
        }
    }

    pub fn precompute_pow2_table(&self, max_bits: usize) -> Vec<Point> {
        let mut tbl = Vec::with_capacity(max_bits);
        let mut cur = self.g;
        for _ in 0..max_bits {
            tbl.push(cur);
            cur = self.add(cur, cur);
        }
        tbl
    }
}

/// Fast O(p) Legendre table and point counter for curves with p <= 2^20.
pub fn build_qr_table(p: u64) -> Vec<i8> {
    let mut leg = vec![-1i8; p as usize];
    leg[0] = 0;
    for y in 1..=(p / 2) {
        let sq = ((y as u128 * y as u128) % (p as u128)) as usize;
        leg[sq] = 1;
    }
    leg
}

pub fn count_points_with_qr(p: u64, a: u64, b: u64, leg: &[i8]) -> u64 {
    let mut sum: i64 = 0;
    for x in 0..p {
        let x2 = (x * x) % p;
        let x3 = (x2 * x) % p;
        let rhs = (x3 + (a * x) % p + b) % p;
        sum += leg[rhs as usize] as i64;
    }
    (p as i64 + 1 + sum) as u64
}

pub fn find_prime_order_curve_for_prime(p: u64, rng: &mut SplitMix64) -> Curve {
    let leg = build_qr_table(p);
    loop {
        let a = rng.gen_range_u64(1, p);
        let b = rng.gen_range_u64(1, p);
        // Check non-singular: 4a^3 + 27b^2 != 0 mod p
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        if disc == 0 {
            continue;
        }
        let n = count_points_with_qr(p, a, b, &leg);
        if n == p || !is_prime_u64(n) {
            continue;
        }
        // Find a generator point G != Inf
        let mut g = Point::Inf;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            if leg[rhs as usize] == 1 {
                // Compute sqrt via Tonelli-Shanks / search (p <= 262144 -> Tonelli-Shanks is O(log^2 p))
                if let Some(y) = mod_sqrt(rhs, p) {
                    if y != 0 {
                        g = Point::Affine(x, y);
                        break;
                    }
                }
            }
        }
        if g == Point::Inf {
            continue;
        }
        let curve = Curve { p, a, b, n, g };
        if curve.is_on_curve(g) && curve.mul(n, g) == Point::Inf {
            return curve;
        }
    }
}

pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range_u64(lo, hi) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return find_prime_order_curve_for_prime(cand, rng);
        }
    }
}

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
        q >>= 1;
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
    Some(r)
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
}

/// Strictly O(1)-RAM W=16 negation Pollard rho using Brent's cycle finder
/// with deterministic 2-cycle escape on canonical (x, min(y, p-y)) points.
pub fn pollard_rho_negation_w16(
    curve: &Curve,
    q: Point,
    width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.n;
    let p = curve.p;
    let half_p = p / 2;
    let mask = (width - 1) as u64;

    let canonicalize = |pt: Point, a: u64, b: u64| -> (Point, u64, u64, bool) {
        match pt {
            Point::Inf => (Point::Inf, a, b, false),
            Point::Affine(x, y) => {
                if y > half_p {
                    let na = if a == 0 { 0 } else { n - a };
                    let nb = if b == 0 { 0 } else { n - b };
                    (Point::Affine(x, p - y), na, nb, true)
                } else {
                    (Point::Affine(x, y), a, b, false)
                }
            }
        }
    };

    let mut total_ops = 0u64;
    let mut restarts = 0u64;
    let max_restarts = 32u64;
    let max_steps_per_try = ((n as f64).sqrt() as u64).saturating_mul(16).max(256);

    while restarts < max_restarts {
        let mut steps_pt = Vec::with_capacity(width);
        let mut steps_a = Vec::with_capacity(width);
        let mut steps_b = Vec::with_capacity(width);
        for _ in 0..width {
            let ai = rng.gen_range_u64(1, n);
            let bi = rng.gen_range_u64(1, n);
            let pt = curve.add(curve.mul(ai, curve.g), curve.mul(bi, q));
            steps_pt.push(pt);
            steps_a.push(ai);
            steps_b.push(bi);
        }
        let salt = rng.next_u64() | 1;

        let bucket = |pt: Point| -> usize {
            match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => ((x.wrapping_mul(salt) >> 52) & mask) as usize,
            }
        };

        let step = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let mut cur_pt = pt;
            let mut cur_a = a;
            let mut cur_b = b;
            let mut idx = bucket(cur_pt);
            for esc in 0..4usize {
                *ops += 1;
                let (p1, a1, b1) = if idx < width - 2 {
                    (
                        curve.add(cur_pt, steps_pt[idx]),
                        mod_add(cur_a, steps_a[idx], n),
                        mod_add(cur_b, steps_b[idx], n),
                    )
                } else {
                    // Doubling branch (2 of W=16 buckets): breaks abelian 4-cycles under negation
                    (
                        curve.add(cur_pt, cur_pt),
                        mod_add(cur_a, cur_a, n),
                        mod_add(cur_b, cur_b, n),
                    )
                };
                let (c1, ca1, cb1, flipped) = canonicalize(p1, a1, b1);
                cur_pt = c1;
                cur_a = ca1;
                cur_b = cb1;
                if !(flipped && idx < width - 2 && bucket(cur_pt) == idx) || esc == 3 {
                    break;
                }
                idx = (idx + 1) & (width - 1);
            }
            (cur_pt, cur_a, cur_b)
        };

        let a0 = rng.gen_range_u64(1, n);
        let b0 = rng.gen_range_u64(1, n);
        let p0 = curve.add(curve.mul(a0, curve.g), curve.mul(b0, q));
        let (mut tort, mut ta, mut tb, _) = canonicalize(p0, a0, b0);
        let (mut hare, mut ha, mut hb) = step(tort, ta, tb, &mut total_ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut steps_taken = 0u64;

        while tort != hare && steps_taken < max_steps_per_try {
            if power == lam {
                tort = hare;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let next = step(hare, ha, hb, &mut total_ops);
            hare = next.0;
            ha = next.1;
            hb = next.2;
            lam += 1;
            steps_taken += 1;
        }

        if tort == hare {
            let db = mod_sub(hb, tb, n);
            if db != 0 {
                let da = mod_sub(ta, ha, n);
                if let Some(inv_db) = mod_inv(db, n) {
                    let k_cand = mod_mul(da, inv_db, n);
                    if curve.mul(k_cand, curve.g) == q {
                        return RhoResult {
                            recovered_k: k_cand,
                            verified: true,
                            group_ops: total_ops,
                        };
                    }
                    let k_neg = mod_sub(0, k_cand, n);
                    if curve.mul(k_neg, curve.g) == q {
                        return RhoResult {
                            recovered_k: k_neg,
                            verified: true,
                            group_ops: total_ops,
                        };
                    }
                }
            }
        }
        restarts += 1;
    }

    RhoResult {
        recovered_k: 0,
        verified: false,
        group_ops: total_ops,
    }
}
