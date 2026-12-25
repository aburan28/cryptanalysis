#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::io::Write;
use std::time::Instant;

const PRIMES: [u64; 3] = [100_003, 131_071, 199_999];
const ROOT_SEED: u64 = 2_026_122_011;
const SEEDS_PER_PRIME: u64 = 10;
const TARGETS_PER_SEED: usize = 4_000;
const NULL_PERMS: usize = 200;

#[derive(Clone, Copy, Debug, Default)]
struct CostCounters {
    fp_muls: u64,
    fp_invs: u64,
    group_adds: u64,
}

#[derive(Clone, Copy, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn gen_range(&mut self, bound: u64) -> u64 {
        self.next_u64() % bound
    }
}

#[inline]
fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
fn fp_mul(a: u64, b: u64, p: u64, c: &mut CostCounters) -> u64 {
    c.fp_muls += 1;
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul_raw(res, base, p);
        }
        base = fp_mul_raw(base, base, p);
        exp >>= 1;
    }
    res
}

fn fp_inv(a: u64, p: u64, c: &mut CostCounters) -> u64 {
    debug_assert!(a != 0 && a < p);
    c.fp_invs += 1;
    // Extended Euclidean algorithm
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
    debug_assert_eq!(r, 1);
    if t < 0 {
        (t + p as i128) as u64
    } else {
        t as u64
    }
}

/// Fast exact Legendre symbol (a | p) for odd prime p, returning -1, 0, or +1.
#[inline]
fn legendre_raw(a: u64, p: u64) -> i8 {
    let mut a = a % p;
    if a == 0 {
        return 0;
    }
    let mut n = p;
    let mut result: i8 = 1;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if tz & 1 == 1 {
            let n_mod8 = n & 7;
            if n_mod8 == 3 || n_mod8 == 5 {
                result = -result;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            result = -result;
        }
        a %= n;
    }
    if n == 1 { result } else { 0 }
}

/// Tonelli-Shanks square root mod odd prime p. Returns Some(r) with r^2 == a (mod p).
fn fp_sqrt_raw(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_raw(a, p) != 1 {
        return None;
    }
    if p & 3 == 3 {
        let r = fp_pow_raw(a, (p + 1) / 4, p);
        debug_assert_eq!(fp_mul_raw(r, r, p), a);
        return Some(r);
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_raw(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow_raw(z, q, p);
    let mut t = fp_pow_raw(a, q, p);
    let mut r = fp_pow_raw(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul_raw(t, t, p);
        while tt != 1 {
            tt = fp_mul_raw(tt, tt, p);
            i += 1;
        }
        let b = fp_pow_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul_raw(b, b, p);
        t = fp_mul_raw(t, c, p);
        r = fp_mul_raw(r, b, p);
    }
    debug_assert_eq!(fp_mul_raw(r, r, p), a);
    Some(r)
}

fn is_prime_u64(n: u64) -> bool {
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = fp_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_mul_raw(x, x, n);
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Point {
    Infinity,
    Affine(u64, u64), // (x_sw, y) on short Weierstrass E1^{sw}
}

#[derive(Clone, Debug)]
struct SplitCurve {
    p: u64,
    s: [u64; 3], // Weierstrass roots sqrt(a_i)
    a: [u64; 3], // a_i = s_i^2 mod p
    shift: u64,  // e1 / 3 mod p, so X_E1 = x_sw + shift
    sw_a: u64,   // A in Y^2 = x_sw^3 + A x_sw + B
    sw_b: u64,   // B in Y^2 = x_sw^3 + A x_sw + B
    j_inv: u64,
    order_e1: u64,
    r_prime: u64,
    order_e2: u64,
    fb_size: usize,
}

impl SplitCurve {
    fn select(p: u64) -> Self {
        let mut dummy = CostCounters::default();
        let inv3 = fp_inv(3, p, &mut dummy);
        let inv27 = fp_inv(27, p, &mut dummy);

        for s3 in 3..p {
            let a3 = fp_mul_raw(s3, s3, p);
            for s2 in 2..s3 {
                let a2 = fp_mul_raw(s2, s2, p);
                if a2 == a3 {
                    continue;
                }
                for s1 in 1..s2 {
                    let a1 = fp_mul_raw(s1, s1, p);
                    if a1 == a2 || a1 == a3 {
                        continue;
                    }
                    // E1: Y^2 = (X - a1)(X - a2)(X - a3) = X^3 - e1 X^2 + e2 X - e3
                    let e1 = fp_add(fp_add(a1, a2, p), a3, p);
                    let e2 = fp_add(
                        fp_add(fp_mul_raw(a1, a2, p), fp_mul_raw(a2, a3, p), p),
                        fp_mul_raw(a3, a1, p),
                        p,
                    );
                    let e3 = fp_mul_raw(fp_mul_raw(a1, a2, p), a3, p);
                    let shift = fp_mul_raw(e1, inv3, p);
                    let e1_sq = fp_mul_raw(e1, e1, p);
                    let e1_cu = fp_mul_raw(e1_sq, e1, p);
                    let sw_a = fp_sub(e2, fp_mul_raw(e1_sq, inv3, p), p);
                    let sw_b = fp_sub(
                        fp_sub(fp_mul_raw(fp_mul_raw(e1, e2, p), inv3, p), e3, p),
                        fp_mul_raw(fp_mul_raw(2, e1_cu, p), inv27, p),
                        p,
                    );
                    let t1 = fp_mul_raw(4, fp_mul_raw(fp_mul_raw(sw_a, sw_a, p), sw_a, p), p);
                    let t2 = fp_mul_raw(27, fp_mul_raw(sw_b, sw_b, p), p);
                    let denom = fp_add(t1, t2, p);
                    if denom == 0 {
                        continue;
                    }
                    let j_inv = fp_mul_raw(1728 % p, fp_mul_raw(t1, fp_inv(denom, p, &mut dummy), p), p);
                    if j_inv == 0 || j_inv == (1728 % p) {
                        continue;
                    }

                    // Exact point count on E1
                    let mut n_e1: i64 = 1; // point at infinity
                    for x in 0..p {
                        let rhs = fp_mul_raw(
                            fp_mul_raw(fp_sub(x, a1, p), fp_sub(x, a2, p), p),
                            fp_sub(x, a3, p),
                            p,
                        );
                        n_e1 += 1 + legendre_raw(rhs, p) as i64;
                    }
                    let order_e1 = n_e1 as u64;
                    if !order_e1.is_multiple_of(4) || order_e1 == p {
                        continue;
                    }
                    let r_prime = order_e1 / 4;
                    if !is_prime_u64(r_prime) {
                        continue;
                    }

                    // Exact point count on E2: Y^2 = X(X - a1)(X - a2)(X - a3)
                    // Projective closure of degree-4 hyperelliptic with monic leading coeff has 2 points at infinity.
                    let mut n_e2: i64 = 2;
                    for x in 0..p {
                        let rhs = fp_mul_raw(
                            x,
                            fp_mul_raw(
                                fp_mul_raw(fp_sub(x, a1, p), fp_sub(x, a2, p), p),
                                fp_sub(x, a3, p),
                                p,
                            ),
                            p,
                        );
                        n_e2 += 1 + legendre_raw(rhs, p) as i64;
                    }
                    let order_e2 = n_e2 as u64;
                    let fb_size = ((6.0 * r_prime as f64).cbrt().ceil()) as usize;

                    return Self {
                        p,
                        s: [s1, s2, s3],
                        a: [a1, a2, a3],
                        shift,
                        sw_a,
                        sw_b,
                        j_inv,
                        order_e1,
                        r_prime,
                        order_e2,
                        fb_size,
                    };
                }
            }
        }
        panic!("No suitable (2,2)-split curve found for p = {p}");
    }

    #[inline]
    fn x_e1_to_sw(&self, x_e1: u64) -> u64 {
        fp_sub(x_e1, self.shift, self.p)
    }

    #[inline]
    fn x_sw_to_e1(&self, x_sw: u64) -> u64 {
        fp_add(x_sw, self.shift, self.p)
    }

    fn is_on_e1_sw(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let lhs = fp_mul_raw(y, y, self.p);
                let x2 = fp_mul_raw(x, x, self.p);
                let rhs = fp_add(
                    fp_add(fp_mul_raw(x2, x, self.p), fp_mul_raw(self.sw_a, x, self.p), self.p),
                    self.sw_b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    fn is_on_e1_factored(&self, x_e1: u64, y: u64) -> bool {
        let lhs = fp_mul_raw(y, y, self.p);
        let rhs = fp_mul_raw(
            fp_mul_raw(fp_sub(x_e1, self.a[0], self.p), fp_sub(x_e1, self.a[1], self.p), self.p),
            fp_sub(x_e1, self.a[2], self.p),
            self.p,
        );
        lhs == rhs
    }

    fn is_on_e2(&self, x_e2: u64, y_e2: u64) -> bool {
        let lhs = fp_mul_raw(y_e2, y_e2, self.p);
        let rhs = fp_mul_raw(
            x_e2,
            fp_mul_raw(
                fp_mul_raw(fp_sub(x_e2, self.a[0], self.p), fp_sub(x_e2, self.a[1], self.p), self.p),
                fp_sub(x_e2, self.a[2], self.p),
                self.p,
            ),
            self.p,
        );
        lhs == rhs
    }

    fn is_on_c(&self, x: u64, y: u64) -> bool {
        let x2 = fp_mul_raw(x, x, self.p);
        self.is_on_e1_factored(x2, y)
    }

    #[inline]
    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, fp_neg(y, self.p)),
        }
    }

    fn add(&self, p1: Point, p2: Point, c: &mut CostCounters) -> Point {
        c.group_adds += 1;
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    // Doubling
                    let num = fp_add(
                        fp_mul(3, fp_mul(x1, x1, self.p, c), self.p, c),
                        self.sw_a,
                        self.p,
                    );
                    let den = fp_add(y1, y1, self.p);
                    let lam = fp_mul(num, fp_inv(den, self.p, c), self.p, c);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, self.p, c), x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p, c), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    let lam = fp_mul(num, fp_inv(den, self.p, c), self.p, c);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, self.p, c), x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p, c), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn mul_scalar(&self, mut pt: Point, mut k: u64, c: &mut CostCounters) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt, c);
            }
            pt = self.add(pt, pt, c);
            k >>= 1;
        }
        acc
    }

    /// 2-descent quadratic-character vector on E1: (chi(X - a1), chi(X - a2), chi(X - a3)).
    fn theta_e1_vec(&self, x_e1: u64) -> [i8; 3] {
        [
            legendre_raw(fp_sub(x_e1, self.a[0], self.p), self.p),
            legendre_raw(fp_sub(x_e1, self.a[1], self.p), self.p),
            legendre_raw(fp_sub(x_e1, self.a[2], self.p), self.p),
        ]
    }

    fn theta_e1_code(&self, x_e1: u64) -> u16 {
        let v = self.theta_e1_vec(x_e1);
        let d0 = (v[0] + 1) as u16;
        let d1 = (v[1] + 1) as u16;
        let d2 = (v[2] + 1) as u16;
        d0 * 9 + d1 * 3 + d2
    }

    /// Paired Mumford divisor u(x) = (x - x_P)(x - x_Q) evaluated at +-s_1, +-s_2, +-s_3.
    fn theta_mumford_code(&self, x_p: u64, x_q: u64, c: &mut CostCounters) -> u16 {
        let mut code = 0u16;
        for &si in &self.s {
            for w in [si, fp_neg(si, self.p)] {
                let val = fp_mul(fp_sub(w, x_p, self.p), fp_sub(w, x_q, self.p), self.p, c);
                let chi = (legendre_raw(val, self.p) + 1) as u16;
                code = code * 3 + chi;
            }
        }
        code
    }

    /// Evaluate psi_3(x_sw) and psi_5(x_sw) on E1^{sw}: Y^2 = x^3 + A x + B.
    fn eval_psi3_psi5(&self, x: u64, c: &mut CostCounters) -> (u64, u64) {
        let p = self.p;
        let a = self.sw_a;
        let b = self.sw_b;

        let x2 = fp_mul(x, x, p, c);
        let x3 = fp_mul(x2, x, p, c);
        let x4 = fp_mul(x2, x2, p, c);
        let x6 = fp_mul(x4, x2, p, c);
        let a2 = fp_mul(a, a, p, c);
        let a3 = fp_mul(a2, a, p, c);
        let b2 = fp_mul(b, b, p, c);

        // psi_3 = 3 x^4 + 6 A x^2 + 12 B x - A^2
        let psi3 = fp_sub(
            fp_add(
                fp_add(
                    fp_mul(3, x4, p, c),
                    fp_mul(fp_mul(6, a, p, c), x2, p, c),
                    p,
                ),
                fp_mul(fp_mul(12, b, p, c), x, p, c),
                p,
            ),
            a2,
            p,
        );

        // f(x) = x^3 + A x + B
        let fx = fp_add(fp_add(x3, fp_mul(a, x, p, c), p), b, p);
        let fx2 = fp_mul(fx, fx, p, c);

        // psi_4 / (2Y) = 2 (x^6 + 5 A x^4 + 20 B x^3 - 5 A^2 x^2 - 4 A B x - 8 B^2 - A^3)
        let inner = fp_sub(
            fp_sub(
                fp_sub(
                    fp_sub(
                        fp_add(
                            fp_add(x6, fp_mul(fp_mul(5, a, p, c), x4, p, c), p),
                            fp_mul(fp_mul(20, b, p, c), x3, p, c),
                            p,
                        ),
                        fp_mul(fp_mul(5, a2, p, c), x2, p, c),
                        p,
                    ),
                    fp_mul(fp_mul(4, fp_mul(a, b, p, c), p, c), x, p, c),
                    p,
                ),
                fp_mul(8, b2, p, c),
                p,
            ),
            a3,
            p,
        );
        let psi4_tilde = fp_add(inner, inner, p);

        // psi_5 = 16 f(x)^2 psi4_tilde - psi_3^3
        let psi3_cu = fp_mul(fp_mul(psi3, psi3, p, c), psi3, p, c);
        let psi5 = fp_sub(
            fp_mul(16, fp_mul(fx2, psi4_tilde, p, c), p, c),
            psi3_cu,
            p,
        );
        (psi3, psi5)
    }

    fn div35_code(&self, x_sw: u64, c: &mut CostCounters) -> (u16, bool, bool) {
        let (psi3, psi5) = self.eval_psi3_psi5(x_sw, c);
        let c3 = (legendre_raw(psi3, self.p) + 1) as u16;
        let c5 = (legendre_raw(psi5, self.p) + 1) as u16;
        // Note: c3 == 1 <-> psi3 == 0, c5 == 1 <-> psi5 == 0, so (c3, c5) encodes
        // (chi(psi_3), chi(psi_5), psi_3 == 0, psi_5 == 0) bijectively in 0..9.
        (c3 * 3 + c5, psi3 == 0, psi5 == 0)
    }

    fn sample_point_on_c(&self, rng: &mut SplitMix64) -> (u64, u64) {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = fp_mul_raw(x, x, self.p);
            let rhs = fp_mul_raw(
                fp_mul_raw(fp_sub(x2, self.a[0], self.p), fp_sub(x2, self.a[1], self.p), self.p),
                fp_sub(x2, self.a[2], self.p),
                self.p,
            );
            if rhs == 0 {
                continue;
            }
            if let Some(y) = fp_sqrt_raw(rhs, self.p) {
                let y = if rng.next_u64() & 1 == 1 {
                    fp_neg(y, self.p)
                } else {
                    y
                };
                return (x, y);
            }
        }
    }

    fn sample_point_on_e1(&self, rng: &mut SplitMix64, subgroup_only: bool) -> Point {
        loop {
            let x_e1 = rng.gen_range(self.p);
            let rhs = fp_mul_raw(
                fp_mul_raw(fp_sub(x_e1, self.a[0], self.p), fp_sub(x_e1, self.a[1], self.p), self.p),
                fp_sub(x_e1, self.a[2], self.p),
                self.p,
            );
            if rhs == 0 {
                continue;
            }
            if subgroup_only && self.theta_e1_vec(x_e1) != [1, 1, 1] {
                continue;
            }
            if let Some(y) = fp_sqrt_raw(rhs, self.p) {
                let y = if rng.next_u64() & 1 == 1 {
                    fp_neg(y, self.p)
                } else {
                    y
                };
                return Point::Affine(self.x_e1_to_sw(x_e1), y);
            }
        }
    }

    fn build_smallx_fb(&self) -> Vec<Point> {
        let mut fb = Vec::with_capacity(self.fb_size);
        for x_e1 in 0..self.p {
            let rhs = fp_mul_raw(
                fp_mul_raw(fp_sub(x_e1, self.a[0], self.p), fp_sub(x_e1, self.a[1], self.p), self.p),
                fp_sub(x_e1, self.a[2], self.p),
                self.p,
            );
            if rhs == 0 {
                continue;
            }
            if let Some(y) = fp_sqrt_raw(rhs, self.p) {
                let y_canon = y.min(fp_neg(y, self.p));
                fb.push(Point::Affine(self.x_e1_to_sw(x_e1), y_canon));
                if fb.len() == self.fb_size {
                    break;
                }
            }
        }
        fb
    }

    fn build_random_fb(&self, rng: &mut SplitMix64, subgroup_only: bool) -> Vec<Point> {
        let mut fb = Vec::with_capacity(self.fb_size);
        while fb.len() < self.fb_size {
            let pt = self.sample_point_on_e1(rng, subgroup_only);
            if !fb.contains(&pt) {
                fb.push(pt);
            }
        }
        fb
    }
}

struct TargetSample {
    r: Point,
    theta_e1: u16,
    theta_mumford: u16,
    div35: u16,
}

fn build_pair_table(curve: &SplitCurve, fb: &[Point], c: &mut CostCounters) -> Vec<Point> {
    let b = fb.len();
    let mut table = Vec::with_capacity(b * (b + 1) / 2);
    for i in 0..b {
        for j in i..b {
            table.push(curve.add(fb[i], fb[j], c));
        }
    }
    table.sort_unstable();
    table.dedup();
    table
}

fn is_in_s3(curve: &SplitCurve, fb: &[Point], pair_table: &[Point], r: Point, c: &mut CostCounters) -> bool {
    for &p in fb {
        let diff = curve.add(r, curve.neg(p), c);
        if pair_table.binary_search(&diff).is_ok() {
            return true;
        }
    }
    false
}

/// Exact discrete mutual information I(Y; F) in bits for binary Y in {0, 1}.
fn compute_mi_bits(labels: &[u8], features: &[u16]) -> f64 {
    let n = labels.len();
    debug_assert_eq!(n, features.len());
    if n == 0 {
        return 0.0;
    }
    let mut c0: HashMap<u16, usize> = HashMap::new();
    let mut c1: HashMap<u16, usize> = HashMap::new();
    let mut n1 = 0usize;
    for (&y, &f) in labels.iter().zip(features.iter()) {
        if y == 0 {
            *c0.entry(f).or_insert(0) += 1;
        } else {
            *c1.entry(f).or_insert(0) += 1;
            n1 += 1;
        }
    }
    let n0 = n - n1;
    if n0 == 0 || n1 == 0 {
        return 0.0;
    }
    let nf = n as f64;
    let p0 = n0 as f64 / nf;
    let p1 = n1 as f64 / nf;

    let mut keys: Vec<u16> = c0.keys().copied().collect();
    for &k in c1.keys() {
        if !c0.contains_key(&k) {
            keys.push(k);
        }
    }

    let mut mi = 0.0f64;
    for k in keys {
        let k0 = *c0.get(&k).unwrap_or(&0);
        let k1 = *c1.get(&k).unwrap_or(&0);
        let pf = (k0 + k1) as f64 / nf;
        if k0 > 0 {
            let p0f = k0 as f64 / nf;
            mi += p0f * (p0f / (p0 * pf)).log2();
        }
        if k1 > 0 {
            let p1f = k1 as f64 / nf;
            mi += p1f * (p1f / (p1 * pf)).log2();
        }
    }
    mi.max(0.0)
}

#[derive(Clone, Copy, Debug)]
struct MiEval {
    mi_raw: f64,
    null_p99: f64,
    mi_unbiased: f64,
    exceeds_p99: bool,
}

#[derive(Clone, Copy, Debug, Default)]
struct FeatureCosts {
    e1: CostCounters,
    mumford: CostCounters,
    div35: CostCounters,
}

fn eval_mi_with_null(labels: &[u8], features: &[u16], rng: &mut SplitMix64) -> MiEval {
    let mi_raw = compute_mi_bits(labels, features);
    let mut perm = labels.to_vec();
    let mut null_mis = Vec::with_capacity(NULL_PERMS);
    let n = perm.len();
    for _ in 0..NULL_PERMS {
        for i in (1..n).rev() {
            let j = rng.gen_range((i + 1) as u64) as usize;
            perm.swap(i, j);
        }
        null_mis.push(compute_mi_bits(&perm, features));
    }
    null_mis.sort_by(|a, b| a.total_cmp(b));
    let null_mean = null_mis.iter().sum::<f64>() / NULL_PERMS as f64;
    // 99th percentile: ceil(0.99 * 200) - 1 = 197
    let null_p99 = null_mis[197];
    let mi_unbiased = (mi_raw - null_mean).max(0.0);
    MiEval {
        mi_raw,
        null_p99,
        mi_unbiased,
        exceeds_p99: mi_raw > null_p99,
    }
}

fn sample_targets(
    curve: &SplitCurve,
    n: usize,
    subgroup_only: bool,
    rng: &mut SplitMix64,
    costs: &mut FeatureCosts,
    exact_violations: &mut u64,
) -> Vec<TargetSample> {
    let mut out = Vec::with_capacity(n);
    let mut check_c = CostCounters::default();
    while out.len() < n {
        let (xp, yp) = curve.sample_point_on_c(rng);
        let (xq, yq) = curve.sample_point_on_c(rng);
        // Exactness checks for C, pi_1, pi_2
        if !curve.is_on_c(xp, yp) || !curve.is_on_c(xq, yq) {
            *exact_violations += 1;
        }
        let xp2 = fp_mul_raw(xp, xp, curve.p);
        let xq2 = fp_mul_raw(xq, xq, curve.p);
        if !curve.is_on_e1_factored(xp2, yp)
            || !curve.is_on_e1_factored(xq2, yq)
            || !curve.is_on_e2(xp2, fp_mul_raw(xp, yp, curve.p))
            || !curve.is_on_e2(xq2, fp_mul_raw(xq, yq, curve.p))
        {
            *exact_violations += 1;
        }
        let p_e1 = Point::Affine(curve.x_e1_to_sw(xp2), yp);
        let q_e1 = Point::Affine(curve.x_e1_to_sw(xq2), yq);
        let r = curve.add(p_e1, q_e1, &mut costs.e1);
        let Point::Affine(xr_sw, yr) = r else {
            continue;
        };
        if yr == 0 {
            continue;
        }
        if !curve.is_on_e1_sw(r) {
            *exact_violations += 1;
        }
        let xr_e1 = curve.x_sw_to_e1(xr_sw);
        if subgroup_only && curve.theta_e1_vec(xr_e1) != [1, 1, 1] {
            continue;
        }
        let theta_e1 = curve.theta_e1_code(xr_e1);
        let theta_mumford = curve.theta_mumford_code(xp, xq, &mut costs.mumford);
        let (div35, psi3_zero, psi5_zero) = curve.div35_code(xr_sw, &mut costs.div35);

        // Spot-check psi_3 / psi_5 exactness on first 100 targets per seed (plus whenever zero)
        if out.len() < 100 || psi3_zero || psi5_zero {
            let r3 = curve.mul_scalar(r, 3, &mut check_c);
            let r5 = curve.mul_scalar(r, 5, &mut check_c);
            if psi3_zero != (r3 == Point::Infinity) || psi5_zero != (r5 == Point::Infinity) {
                *exact_violations += 1;
            }
        }

        out.push(TargetSample {
            r,
            theta_e1,
            theta_mumford,
            div35,
        });
    }
    out
}

fn median(mut vals: Vec<f64>) -> f64 {
    vals.sort_by(|a, b| a.total_cmp(b));
    let m = vals.len();
    if m % 2 == 1 {
        vals[m / 2]
    } else {
        0.5 * (vals[m / 2 - 1] + vals[m / 2])
    }
}

fn run_otto_arm(arm: &str) {
    let seed: u64 = env::var("OTTO_SEED")
        .expect("OTTO_SEED must be set")
        .parse()
        .expect("OTTO_SEED must be an integer");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS must be set");

    // Map seed to one of the 3 primes deterministically:
    // seeds 1..=10 -> p=100003, 11..=20 -> p=131071, 21..=30 -> p=199999
    // (or modulo 3 for disjoint aa seeds 1001..=1030)
    let p_idx = (((seed - 1) / 10) % 3) as usize;
    let p = PRIMES[p_idx];
    let curve = SplitCurve::select(p);

    let mut rng = SplitMix64::new(ROOT_SEED ^ seed.wrapping_mul(0x9e37_79b9_7f4a_7c15));
    let mut costs = FeatureCosts::default();
    let mut violations = 0u64;

    let targets = sample_targets(
        &curve,
        TARGETS_PER_SEED,
        false,
        &mut rng,
        &mut costs,
        &mut violations,
    );
    assert_eq!(violations, 0, "exactness violation in otto arm");

    let planted = arm == "planted";
    let smallx = arm == "smallx_theta_mumford" || arm == "smallx_div35";
    let fb = if smallx {
        curve.build_smallx_fb()
    } else {
        curve.build_random_fb(&mut rng, planted)
    };
    let mut c_s3 = CostCounters::default();
    let pair_table = build_pair_table(&curve, &fb, &mut c_s3);
    let mut labels: Vec<u8> = targets
        .iter()
        .map(|t| u8::from(is_in_s3(&curve, &fb, &pair_table, t.r, &mut c_s3)))
        .collect();

    if arm == "baseline" || arm == "aa" {
        // Shuffle labels to form the exact null baseline / A-A control
        let n = labels.len();
        for i in (1..n).rev() {
            let j = rng.gen_range((i + 1) as u64) as usize;
            labels.swap(i, j);
        }
    }

    let features: Vec<u16> = match arm {
        "baseline" | "aa" | "theta_mumford" | "smallx_theta_mumford" | "planted" => {
            targets.iter().map(|t| t.theta_mumford).collect()
        }
        "theta_e1" => targets.iter().map(|t| t.theta_e1).collect(),
        "div35" | "smallx_div35" => targets.iter().map(|t| t.div35).collect(),
        other => panic!("unknown otto arm: {other}"),
    };

    let mi_raw = compute_mi_bits(&labels, &features);
    // Offset by +10000 micro-bits (0.01 bits) in mi_shifted_ubits so baseline > 0 is well-conditioned
    // for Otto's relative ppm ratio; also emit raw mi_ubits.
    let mi_ubits = (mi_raw * 1_000_000.0).round() as i64;
    let mi_shifted_ubits = 10_000 + mi_ubits;

    let json = format!(
        "{{\"mi_ubits\": {}, \"mi_shifted_ubits\": {}, \"s3_hits\": {}, \"group_adds\": {}, \"fp_muls\": {}, \"fp_invs\": {}}}\n",
        mi_ubits,
        mi_shifted_ubits,
        labels.iter().filter(|&&y| y == 1).count(),
        c_s3.group_adds + costs.e1.group_adds,
        c_s3.fp_muls + costs.e1.fp_muls + costs.mumford.fp_muls + costs.div35.fp_muls,
        c_s3.fp_invs + costs.e1.fp_invs + costs.mumford.fp_invs + costs.div35.fp_invs,
    );
    fs::write(&metrics_path, json).expect("failed to write OTTO_METRICS");
}

fn run_full_experiment(out_json_path: Option<&str>) {
    let t0 = Instant::now();
    let mut total_violations = 0u64;
    let mut falsifier_primes = 0usize;
    let mut p1_all_pass = true;
    let mut p2_all_pass = true;

    let mut json_buf = String::new();
    json_buf.push_str("{\n");
    json_buf.push_str("  \"study_id\": \"L11-SPLIT-JACOBIAN-MI-20261220\",\n");
    json_buf.push_str("  \"standing\": \"unverified [pcc:unverified]\",\n");
    json_buf.push_str(&format!("  \"seeds_per_prime\": {SEEDS_PER_PRIME},\n"));
    json_buf.push_str(&format!("  \"targets_per_seed\": {TARGETS_PER_SEED},\n"));
    json_buf.push_str(&format!("  \"null_permutations\": {NULL_PERMS},\n"));
    json_buf.push_str("  \"primes\": [\n");

    let regimes = ["random", "smallx", "subgroup_rand", "planted_coset"];
    let arms = ["theta_e1", "theta_mumford", "div35"];

    for (p_idx, &p) in PRIMES.iter().enumerate() {
        let curve = SplitCurve::select(p);
        println!(
            "=== p = {} | s = {:?}, a = {:?} | #E1 = 4*{} (r prime), #E2 = {}, j = {}, B = {} ===",
            curve.p, curve.s, curve.a, curve.r_prime, curve.order_e2, curve.j_inv, curve.fb_size
        );

        let mut prime_falsifier = false;

        // Collect per-(regime, arm) seed stats
        let mut raw_map: HashMap<(&str, &str), Vec<f64>> = HashMap::new();
        let mut unbiased_map: HashMap<(&str, &str), Vec<f64>> = HashMap::new();
        let mut p99_map: HashMap<(&str, &str), Vec<f64>> = HashMap::new();
        let mut exceed_cnt: HashMap<(&str, &str), usize> = HashMap::new();
        let mut s3_rate_map: HashMap<&str, Vec<f64>> = HashMap::new();
        let mut aa_unbiased: Vec<f64> = Vec::new();
        let mut total_costs = FeatureCosts::default();
        let mut total_cost_s3 = CostCounters::default();

        for seed_id in 1..=SEEDS_PER_PRIME {
            let mut rng = SplitMix64::new(
                ROOT_SEED
                    ^ (p.wrapping_mul(0x517c_c1b7_2722_0a95))
                    ^ (seed_id.wrapping_mul(0x9e37_79b9_7f4a_7c15)),
            );

            let full_targets = sample_targets(
                &curve,
                TARGETS_PER_SEED,
                false,
                &mut rng,
                &mut total_costs,
                &mut total_violations,
            );
            let sub_targets = sample_targets(
                &curve,
                TARGETS_PER_SEED,
                true,
                &mut rng,
                &mut total_costs,
                &mut total_violations,
            );

            let fb_rand = curve.build_random_fb(&mut rng, false);
            let fb_smallx = curve.build_smallx_fb();
            let fb_sub = curve.build_random_fb(&mut rng, true);

            let regime_data: [(&str, &[TargetSample], &[Point]); 4] = [
                ("random", &full_targets, &fb_rand),
                ("smallx", &full_targets, &fb_smallx),
                ("subgroup_rand", &sub_targets, &fb_sub),
                ("planted_coset", &full_targets, &fb_sub),
            ];

            for (reg_name, targets, fb) in regime_data {
                let pair_table = build_pair_table(&curve, fb, &mut total_cost_s3);
                let labels: Vec<u8> = targets
                    .iter()
                    .map(|t| u8::from(is_in_s3(&curve, fb, &pair_table, t.r, &mut total_cost_s3)))
                    .collect();
                let hit_rate =
                    labels.iter().filter(|&&y| y == 1).count() as f64 / labels.len() as f64;
                s3_rate_map.entry(reg_name).or_default().push(hit_rate);

                let feat_e1: Vec<u16> = targets.iter().map(|t| t.theta_e1).collect();
                let feat_mum: Vec<u16> = targets.iter().map(|t| t.theta_mumford).collect();
                let feat_div: Vec<u16> = targets.iter().map(|t| t.div35).collect();

                for (arm_name, feats) in [
                    ("theta_e1", &feat_e1),
                    ("theta_mumford", &feat_mum),
                    ("div35", &feat_div),
                ] {
                    let ev = eval_mi_with_null(&labels, feats, &mut rng);
                    raw_map
                        .entry((reg_name, arm_name))
                        .or_default()
                        .push(ev.mi_raw);
                    unbiased_map
                        .entry((reg_name, arm_name))
                        .or_default()
                        .push(ev.mi_unbiased);
                    p99_map
                        .entry((reg_name, arm_name))
                        .or_default()
                        .push(ev.null_p99);
                    if ev.exceeds_p99 {
                        *exceed_cnt.entry((reg_name, arm_name)).or_insert(0) += 1;
                    }
                }

                // A/A shuffled control on random + theta_mumford
                if reg_name == "random" {
                    let mut shuf = labels.clone();
                    let n = shuf.len();
                    for i in (1..n).rev() {
                        let j = rng.gen_range((i + 1) as u64) as usize;
                        shuf.swap(i, j);
                    }
                    let ev_aa = eval_mi_with_null(&shuf, &feat_mum, &mut rng);
                    aa_unbiased.push(ev_aa.mi_unbiased);
                }
            }
        }

        if p_idx > 0 {
            json_buf.push_str(",\n");
        }
        json_buf.push_str("    {\n");
        json_buf.push_str(&format!("      \"p\": {},\n", curve.p));
        json_buf.push_str(&format!(
            "      \"s\": [{}, {}, {}],\n",
            curve.s[0], curve.s[1], curve.s[2]
        ));
        json_buf.push_str(&format!(
            "      \"a\": [{}, {}, {}],\n",
            curve.a[0], curve.a[1], curve.a[2]
        ));
        json_buf.push_str(&format!("      \"sw_a\": {},\n", curve.sw_a));
        json_buf.push_str(&format!("      \"sw_b\": {},\n", curve.sw_b));
        json_buf.push_str(&format!("      \"j_inv\": {},\n", curve.j_inv));
        json_buf.push_str(&format!("      \"order_e1\": {},\n", curve.order_e1));
        json_buf.push_str(&format!("      \"r_prime\": {},\n", curve.r_prime));
        json_buf.push_str(&format!("      \"order_e2\": {},\n", curve.order_e2));
        json_buf.push_str(&format!("      \"fb_size\": {},\n", curve.fb_size));
        json_buf.push_str(&format!(
            "      \"aa_median_unbiased_bits\": {:.6},\n",
            median(aa_unbiased.clone())
        ));
        json_buf.push_str(&format!(
            "      \"costs\": {{\"s3_group_adds\": {}, \"s3_fp_muls\": {}, \"s3_fp_invs\": {}, \"e1_group_adds\": {}, \"mumford_fp_muls\": {}, \"div35_fp_muls\": {}}},\n",
            total_cost_s3.group_adds,
            total_cost_s3.fp_muls,
            total_cost_s3.fp_invs,
            total_costs.e1.group_adds,
            total_costs.mumford.fp_muls,
            total_costs.div35.fp_muls
        ));
        json_buf.push_str("      \"regimes\": {\n");

        for (r_idx, &reg) in regimes.iter().enumerate() {
            if r_idx > 0 {
                json_buf.push_str(",\n");
            }
            let med_rate = median(s3_rate_map[reg].clone());
            json_buf.push_str(&format!("        \"{reg}\": {{\n"));
            json_buf.push_str(&format!("          \"median_s3_rate\": {med_rate:.6},\n"));
            json_buf.push_str("          \"arms\": {\n");

            for (a_idx, &arm) in arms.iter().enumerate() {
                if a_idx > 0 {
                    json_buf.push_str(",\n");
                }
                let raws = raw_map[&(reg, arm)].clone();
                let unbs = unbiased_map[&(reg, arm)].clone();
                let p99s = p99_map[&(reg, arm)].clone();
                let med_raw = median(raws.clone());
                let max_raw = raws.iter().copied().fold(0.0f64, f64::max);
                let med_unb = median(unbs.clone());
                let max_unb = unbs.iter().copied().fold(0.0f64, f64::max);
                let med_p99 = median(p99s);
                let n_exc = *exceed_cnt.get(&(reg, arm)).unwrap_or(&0);

                if reg != "planted_coset" {
                    if med_raw > med_p99 || med_unb >= 0.05 {
                        p1_all_pass = false;
                    }
                    if med_unb >= 0.05 && med_raw > med_p99 {
                        prime_falsifier = true;
                    }
                } else if (arm == "theta_e1" || arm == "theta_mumford")
                    && (med_raw <= 0.20 || med_unb <= 0.20)
                {
                    p2_all_pass = false;
                }

                println!(
                    "  [{:<13} | {:<13}] rate={:.4}  med_raw={:.6}  med_p99={:.6}  med_unb={:.6}  max_unb={:.6}  exc={}/10",
                    reg, arm, med_rate, med_raw, med_p99, med_unb, max_unb, n_exc
                );

                json_buf.push_str(&format!(
                    "            \"{arm}\": {{\"median_raw_bits\": {med_raw:.6}, \"max_raw_bits\": {max_raw:.6}, \"median_null_p99_bits\": {med_p99:.6}, \"median_unbiased_bits\": {med_unb:.6}, \"max_unbiased_bits\": {max_unb:.6}, \"seeds_exceeding_p99\": {n_exc}}}"
                ));
            }
            json_buf.push_str("\n          }\n        }");
        }
        json_buf.push_str("\n      }\n    }");

        if prime_falsifier {
            falsifier_primes += 1;
        }
    }

    let elapsed_ms = t0.elapsed().as_millis();
    let falsifier_fired = falsifier_primes >= 2;
    let verdict = if falsifier_fired {
        "OPEN_BREAKTHROUGH_LEAD"
    } else if p1_all_pass && p2_all_pass && total_violations == 0 {
        "CLOSURE_NEGATIVE"
    } else {
        "INCONCLUSIVE_CHECK_CONTROLS"
    };

    json_buf.push_str("\n  ],\n");
    json_buf.push_str(&format!("  \"exact_violations\": {total_violations},\n"));
    json_buf.push_str(&format!("  \"p1_pass\": {p1_all_pass},\n"));
    json_buf.push_str(&format!("  \"p2_pass\": {p2_all_pass},\n"));
    json_buf.push_str(&format!("  \"falsifier_primes\": {falsifier_primes},\n"));
    json_buf.push_str(&format!("  \"falsifier_fired\": {falsifier_fired},\n"));
    json_buf.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
    json_buf.push_str(&format!("  \"elapsed_ms\": {elapsed_ms}\n"));
    json_buf.push_str("}\n");

    println!(
        "\nSUMMARY: verdict={} | p1_pass={} | p2_pass={} | exact_violations={} | falsifier_fired={} | elapsed={} ms",
        verdict, p1_all_pass, p2_all_pass, total_violations, falsifier_fired, elapsed_ms
    );

    if let Some(path) = out_json_path {
        let mut f = fs::File::create(path).expect("failed to create summary JSON");
        f.write_all(json_buf.as_bytes())
            .expect("failed to write summary JSON");
        println!("Wrote summary JSON to {path}");
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() >= 3 && args[1] == "--otto-arm" {
        run_otto_arm(&args[2]);
        return;
    }
    let out_json = if args.len() >= 3 && args[1] == "--out-json" {
        Some(args[2].as_str())
    } else {
        None
    };
    run_full_experiment(out_json);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_legendre_and_sqrt() {
        let p = 100_003u64;
        for x in 1..200u64 {
            let sq = fp_mul_raw(x, x, p);
            assert_eq!(legendre_raw(sq, p), 1);
            let r = fp_sqrt_raw(sq, p).unwrap();
            assert_eq!(fp_mul_raw(r, r, p), sq);
        }
    }

    #[test]
    fn test_bielliptic_morphisms_and_mumford_identity() {
        let curve = SplitCurve::select(100_003);
        assert_eq!(curve.order_e1, 4 * curve.r_prime);
        assert!(is_prime_u64(curve.r_prime));
        assert_ne!(curve.j_inv, 0);
        assert_ne!(curve.j_inv, 1728 % curve.p);

        let mut rng = SplitMix64::new(42);
        let mut c = CostCounters::default();
        for _ in 0..50 {
            let (xp, yp) = curve.sample_point_on_c(&mut rng);
            let (xq, _yq) = curve.sample_point_on_c(&mut rng);
            assert!(curve.is_on_c(xp, yp));
            let xp2 = fp_mul_raw(xp, xp, curve.p);
            let xq2 = fp_mul_raw(xq, xq, curve.p);
            assert!(curve.is_on_e1_factored(xp2, yp));
            assert!(curve.is_on_e2(xp2, fp_mul_raw(xp, yp, curve.p)));

            // Verify Mumford pair product identity: u(s_i) * u(-s_i) == (xp^2 - a_i)(xq^2 - a_i)
            for idx in 0..3 {
                let s = curve.s[idx];
                let a = curve.a[idx];
                let u_pos = fp_mul_raw(fp_sub(s, xp, curve.p), fp_sub(s, xq, curve.p), curve.p);
                let u_neg = fp_mul_raw(
                    fp_sub(fp_neg(s, curve.p), xp, curve.p),
                    fp_sub(fp_neg(s, curve.p), xq, curve.p),
                    curve.p,
                );
                let lhs = fp_mul_raw(u_pos, u_neg, curve.p);
                let rhs = fp_mul_raw(fp_sub(xp2, a, curve.p), fp_sub(xq2, a, curve.p), curve.p);
                assert_eq!(lhs, rhs);
            }

            // Verify group law and order_e1 * P == O
            let p_sw = Point::Affine(curve.x_e1_to_sw(xp2), yp);
            assert!(curve.is_on_e1_sw(p_sw));
            assert_eq!(curve.mul_scalar(p_sw, curve.order_e1, &mut c), Point::Infinity);
        }
    }

    #[test]
    fn test_psi3_psi5_exact_torsion_characterization() {
        // Test on a small curve with known 3-torsion and 5-torsion points over F_p
        let p = 1009u64;
        let curve = SplitCurve::select(p);
        let mut c = CostCounters::default();
        let mut checked = 0usize;
        for x_e1 in 0..p {
            let rhs = fp_mul_raw(
                fp_mul_raw(fp_sub(x_e1, curve.a[0], p), fp_sub(x_e1, curve.a[1], p), p),
                fp_sub(x_e1, curve.a[2], p),
                p,
            );
            if rhs == 0 {
                continue;
            }
            if let Some(y) = fp_sqrt_raw(rhs, p) {
                let x_sw = curve.x_e1_to_sw(x_e1);
                let pt = Point::Affine(x_sw, y);
                let (psi3, psi5) = curve.eval_psi3_psi5(x_sw, &mut c);
                assert_eq!(psi3 == 0, curve.mul_scalar(pt, 3, &mut c) == Point::Infinity);
                assert_eq!(psi5 == 0, curve.mul_scalar(pt, 5, &mut c) == Point::Infinity);
                checked += 1;
            }
        }
        assert!(checked > 400);
    }

    #[test]
    fn test_mi_perfect_and_independent() {
        let labels = [0u8, 0, 0, 0, 1, 1, 1, 1];
        let same = [0u16, 0, 0, 0, 1, 1, 1, 1];
        let indep = [0u16, 1, 0, 1, 0, 1, 0, 1];
        assert!((compute_mi_bits(&labels, &same) - 1.0).abs() < 1e-12);
        assert!(compute_mi_bits(&labels, &indep).abs() < 1e-12);
    }

    #[test]
    fn test_s3_pair_table_matches_brute_force() {
        let curve = SplitCurve::select(1009);
        let mut rng = SplitMix64::new(12345);
        let mut c = CostCounters::default();
        let fb: Vec<Point> = (0..8)
            .map(|_| curve.sample_point_on_e1(&mut rng, false))
            .collect();
        let pt_table = build_pair_table(&curve, &fb, &mut c);

        let mut brute = Vec::new();
        for &a in &fb {
            for &b in &fb {
                for &d in &fb {
                    let s = curve.add(curve.add(a, b, &mut c), d, &mut c);
                    brute.push(s);
                }
            }
        }
        brute.sort_unstable();
        brute.dedup();

        for _ in 0..200 {
            let r = curve.sample_point_on_e1(&mut rng, false);
            let fast = is_in_s3(&curve, &fb, &pt_table, r, &mut c);
            let exact = brute.binary_search(&r).is_ok();
            assert_eq!(fast, exact);
        }
    }
}
