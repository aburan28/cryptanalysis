use crate::prng::SplitMix64;
use std::collections::HashMap;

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
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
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

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let v = a % p;
    if v == 0 {
        return 0;
    }
    let r = mod_pow(v, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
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
    while legendre_symbol(z, p) != -1 {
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
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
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
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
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

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut u64) -> Point {
        *ops += 1;
        self.add(p1, p2)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let pt = if (rng.next_u64() & 1) == 0 {
                    Point::Affine(x, y)
                } else {
                    Point::Affine(x, if y == 0 { 0 } else { self.p - y })
                };
                if pt != Point::Inf {
                    return pt;
                }
            }
        }
    }
}

/// Certifies prime curve order N in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
/// using Shanks-Mestre BSGS on a single point P. For p >= 37, if a prime N in the Hasse
/// interval annihilates a non-identity point P, then #E(F_p) = N is provably exact
/// because 2*N > p + 1 + 2*sqrt(p).
fn find_prime_order_bsgs(curve: &Curve, pt: Point) -> Option<u64> {
    let p = curve.p;
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let low = (p + 1).saturating_sub(bound);
    let width = 2 * bound + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(curve.neg(cur)).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let giant_step = cur; // +[m]P, so [low + i*m]P == [-j]P <=> [low + i*m + j]P == Inf
    let mut gamma = curve.scalar_mul(low, pt);
    let mut candidate: Option<u64> = None;
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let n = low + i * m + j;
            if n >= low && n <= p + 1 + bound {
                if candidate.is_some() {
                    // Multiple annihilators in Hasse interval -> small order, reject
                    return None;
                }
                candidate = Some(n);
            }
        }
        gamma = curve.add(gamma, giant_step);
    }
    let n = candidate?;
    if n != p && is_prime_u64(n) && curve.scalar_mul(n, pt) == Point::Inf {
        Some(n)
    } else {
        None
    }
}

pub fn generate_prime_order_curve(
    bits: u32,
    family: &'static str,
    high_msb_floor: bool,
    rng: &mut SplitMix64,
) -> Curve {
    assert!((10..=30).contains(&bits));
    let lo_p = if high_msb_floor {
        ((1u64 << bits) as f64 * 0.88) as u64
    } else {
        (1u64 << (bits - 1)) + 3
    };
    let hi_p = (1u64 << bits) - 1;
    let span = hi_p - lo_p;

    loop {
        let mut p = lo_p + rng.gen_range(span);
        p |= 1;
        if family == "j0" && p % 3 != 1 {
            continue;
        }
        if !is_prime_u64(p) {
            continue;
        }
        let (a, b) = if family == "j0" {
            let b_val = 1 + rng.gen_range(p - 1);
            (0u64, b_val)
        } else {
            let a_val = 1 + rng.gen_range(p - 1);
            let b_val = 1 + rng.gen_range(p - 1);
            let disc = mod_add(
                mod_mul(4, mod_mul(a_val, mod_mul(a_val, a_val, p), p), p),
                mod_mul(27, mod_mul(b_val, b_val, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            (a_val, b_val)
        };
        let mut tmp = Curve {
            p,
            a,
            b,
            order: 0,
            gen: Point::Inf,
            bits,
        };
        let pt = tmp.random_point(rng);
        if let Some(n) = find_prime_order_bsgs(&tmp, pt) {
            let n_bits = 64 - n.leading_zeros();
            if n_bits != bits {
                continue;
            }
            if high_msb_floor && (n as f64) < 0.85 * ((1u64 << bits) as f64) {
                continue;
            }
            tmp.order = n;
            tmp.gen = pt;
            debug_assert!(tmp.is_on_curve(pt));
            debug_assert_eq!(tmp.scalar_mul(n, pt), Point::Inf);
            return tmp;
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    #[allow(dead_code)]
    pub recovered: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: usize,
    pub peak_ram_entries: usize,
}

/// Matched W = 16 Teske r-adding Pollard rho with Brent cycle detection.
pub fn pollard_rho_w16(
    curve: &Curve,
    target: Point,
    walk_width: usize,
    max_restarts: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.order;
    let mut total_ops = 0u64;
    let w = walk_width;

    for restart in 0..=max_restarts {
        let mut step_a = vec![0u64; w];
        let mut step_b = vec![0u64; w];
        let mut step_pt = vec![Point::Inf; w];
        for i in 0..w {
            let ai = 1 + rng.gen_range(n - 1);
            let bi = 1 + rng.gen_range(n - 1);
            step_a[i] = ai;
            step_b[i] = bi;
            // Count precomputation of W table points? Standard rho counts walk ops + W table
            let pa = curve.scalar_mul(ai, curve.gen);
            let pb = curve.scalar_mul(bi, target);
            step_pt[i] = curve.add(pa, pb);
        }

        let step = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(x, y) => {
                    let h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y.wrapping_mul(0xbf58_476d_1ce4_e5b9);
                    ((h ^ (h >> 32)) as usize) % w
                }
            };
            let next_pt = curve.add_counted(pt, step_pt[idx], ops);
            let next_a = mod_add(a, step_a[idx], n);
            let next_b = mod_add(b, step_b[idx], n);
            (next_pt, next_a, next_b)
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, target));

        // Brent's cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (p0, a0, b0);
        let mut hare = step(p0, a0, b0, &mut total_ops);
        let max_steps = ((n as f64).sqrt() * 24.0) as u64 + 1024;
        let mut steps = 0u64;
        while tort.0 != hare.0 && steps < max_steps {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, &mut total_ops);
            lam += 1;
            steps += 1;
        }
        if tort.0 == hare.0 {
            let db = mod_sub(tort.2, hare.2, n);
            if db != 0 {
                let da = mod_sub(hare.1, tort.1, n);
                if let Some(inv_db) = mod_inv(db, n) {
                    let k = mod_mul(da, inv_db, n);
                    let verified = curve.scalar_mul(k, curve.gen) == target;
                    if verified {
                        return RhoResult {
                            recovered: k,
                            verified: true,
                            group_ops: total_ops,
                            restarts: restart,
                            peak_ram_entries: w + 4,
                        };
                    }
                }
            }
        }
    }

    RhoResult {
        recovered: 0,
        verified: false,
        group_ops: total_ops,
        restarts: max_restarts,
        peak_ram_entries: w + 4,
    }
}
