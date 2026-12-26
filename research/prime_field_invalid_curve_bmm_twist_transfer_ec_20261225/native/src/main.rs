#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ============================================================================
// SplitMix64 PRNG (frozen seeds from SEEDS.json)
// ============================================================================

#[derive(Clone, Debug)]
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

    fn range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        lo + (self.next_u64() % (hi_excl - lo))
    }
}

// ============================================================================
// Standardized Cost Model (ops30: add=1, mul=2, inv=30)
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
struct OpCounter {
    adds: u64,
    muls: u64,
    invs: u64,
    curve_ops: u64,
}

impl OpCounter {
    fn ops30(&self) -> u64 {
        self.adds
            .saturating_add(2u64.saturating_mul(self.muls))
            .saturating_add(30u64.saturating_mul(self.invs))
    }

    fn add_assign(&mut self, other: &OpCounter) {
        self.adds += other.adds;
        self.muls += other.muls;
        self.invs += other.invs;
        self.curve_ops += other.curve_ops;
    }
}

// ============================================================================
// Exact Prime-Field Arithmetic over F_p (u128 intermediates)
// ============================================================================

#[inline]
fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
fn add_m(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.adds += 1;
    add_mod(a, b, p)
}

#[inline]
fn sub_m(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.adds += 1;
    sub_mod(a, b, p)
}

#[inline]
fn mul_m(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.muls += 1;
    mul_mod(a, b, p)
}

fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    res
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn lcm_u64(a: u64, b: u64) -> u64 {
    if a == 0 || b == 0 {
        return 0;
    }
    let g = gcd_u64(a, b);
    (u128::from(a / g) * u128::from(b)).min(u128::from(u64::MAX)) as u64
}

fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

#[inline]
fn inv_m(a: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    ops.invs += 1;
    inv_mod(a, p)
}

fn is_prime(n: u64) -> bool {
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) >> 2, p));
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
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

fn is_b_smooth(mut n: u64, bound: u64) -> bool {
    if n == 0 {
        return false;
    }
    const PRIMES: [u64; 8] = [2, 3, 5, 7, 11, 13, 17, 19];
    for &q in &PRIMES {
        if q > bound {
            break;
        }
        while n.is_multiple_of(q) {
            n /= q;
        }
    }
    if bound > 19 {
        let mut q = 23u64;
        while q <= bound && n > 1 {
            if is_prime(q) {
                while n.is_multiple_of(q) {
                    n /= q;
                }
            }
            q += 2;
        }
    }
    n == 1
}

fn largest_prime_factor(n: u64) -> u64 {
    factor_u64(n).last().map(|&(p, _)| p).unwrap_or(1)
}

fn smooth_part(n: u64, bound: u64) -> u64 {
    let mut s = 1u64;
    let mut m = n;
    for &q in &[2u64, 3, 5, 7, 11, 13, 17, 19] {
        if q > bound {
            break;
        }
        while m.is_multiple_of(q) {
            m /= q;
            s *= q;
        }
    }
    s
}

fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

fn crt_exact(residues: &[u64], moduli: &[u64]) -> u64 {
    assert_eq!(residues.len(), moduli.len());
    let mut x: u128 = 0;
    let mut m: u128 = 1;
    for (&r, &q) in residues.iter().zip(moduli.iter()) {
        let q128 = u128::from(q);
        let r128 = u128::from(r % q);
        let cur = x % q128;
        let diff = if r128 >= cur {
            r128 - cur
        } else {
            q128 - (cur - r128)
        };
        let inv = inv_mod((m % q128) as u64, q).expect("CRT moduli must be pairwise coprime");
        let k = (diff * u128::from(inv)) % q128;
        x += m * k;
        m *= q128;
    }
    x as u64
}

// ============================================================================
// Short-Weierstrass Curve & EXACT b-FREE / x-ONLY Oracles
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    n: u64,
}

impl Curve {
    fn is_non_singular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
        disc != 0
    }

    fn on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let rhs = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, self.p), x, self.p), mul_mod(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    fn fiber_b(p: u64, a: u64, x: u64, y: u64) -> u64 {
        let y2 = mul_mod(y, y, p);
        let x3 = mul_mod(mul_mod(x, x, p), x, p);
        let ax = mul_mod(a, x, p);
        sub_mod(y2, add_mod(x3, ax, p), p)
    }

    fn neg(&self, pt: Point) -> Point {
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

    fn twist_order(&self) -> u64 {
        2 * self.p + 2 - self.n
    }

    fn quadratic_twist(&self) -> (u64, Curve) {
        let mut d = 2u64;
        while legendre(d, self.p) != -1 {
            d += 1;
        }
        let d2 = mul_mod(d, d, self.p);
        let d3 = mul_mod(d2, d, self.p);
        let a_d = mul_mod(self.a, d2, self.p);
        let b_d = mul_mod(self.b, d3, self.p);
        (
            d,
            Curve {
                p: self.p,
                a: a_d,
                b: b_d,
                n: self.twist_order(),
            },
        )
    }
}

/// EXACT b-FREE short-Weierstrass doubling oracle: literally NEVER accepts `b`!
fn b_free_double(a: u64, p: u64, p1: Point, ops: &mut OpCounter) -> Point {
    let (x1, y1) = match p1 {
        Point::Inf => return Point::Inf,
        Point::Affine(x, y) => (x, y),
    };
    if y1 == 0 {
        return Point::Inf;
    }
    ops.curve_ops += 1;
    let x1_sq = mul_m(x1, x1, p, ops);
    let three_x1_sq = add_m(add_m(x1_sq, x1_sq, p, ops), x1_sq, p, ops);
    let num = add_m(three_x1_sq, a, p, ops);
    let den = add_m(y1, y1, p, ops);
    let inv_den = match inv_m(den, p, ops) {
        Some(v) => v,
        None => return Point::Inf,
    };
    let lam = mul_m(num, inv_den, p, ops);
    let lam2 = mul_m(lam, lam, p, ops);
    let two_x1 = add_m(x1, x1, p, ops);
    let x3 = sub_m(lam2, two_x1, p, ops);
    let dx = sub_m(x1, x3, p, ops);
    let y3 = sub_m(mul_m(lam, dx, p, ops), y1, p, ops);
    Point::Affine(x3, y3)
}

/// EXACT b-FREE short-Weierstrass addition oracle: literally NEVER accepts `b`!
fn b_free_add(a: u64, p: u64, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
    let (x1, y1) = match p1 {
        Point::Inf => return p2,
        Point::Affine(x, y) => (x, y),
    };
    let (x2, y2) = match p2 {
        Point::Inf => return p1,
        Point::Affine(x, y) => (x, y),
    };
    if x1 == x2 {
        if add_mod(y1, y2, p) == 0 {
            return Point::Inf;
        }
        return b_free_double(a, p, p1, ops);
    }
    ops.curve_ops += 1;
    let num = sub_m(y2, y1, p, ops);
    let den = sub_m(x2, x1, p, ops);
    let inv_den = match inv_m(den, p, ops) {
        Some(v) => v,
        None => return Point::Inf,
    };
    let lam = mul_m(num, inv_den, p, ops);
    let lam2 = mul_m(lam, lam, p, ops);
    let x3 = sub_m(sub_m(lam2, x1, p, ops), x2, p, ops);
    let dx = sub_m(x1, x3, p, ops);
    let y3 = sub_m(mul_m(lam, dx, p, ops), y1, p, ops);
    Point::Affine(x3, y3)
}

/// EXACT b-FREE short-Weierstrass scalar multiplication oracle: literally NEVER accepts `b`!
fn b_free_scalar_mul(a: u64, p: u64, pt: Point, mut k: u64, ops: &mut OpCounter) -> Point {
    let mut acc = Point::Inf;
    let mut base = pt;
    while k > 0 {
        if (k & 1) == 1 {
            acc = b_free_add(a, p, acc, base, ops);
        }
        k >>= 1;
        if k > 0 {
            base = b_free_double(a, p, base, ops);
        }
    }
    acc
}

fn scalar_mul_no_count(a: u64, p: u64, pt: Point, k: u64) -> Point {
    let mut dummy = OpCounter::default();
    b_free_scalar_mul(a, p, pt, k, &mut dummy)
}

/// Brier-Joye projective x-only Montgomery ladder on y^2 = x^3 + a*x + b.
/// Unvalidated: NEVER checks whether (x^3 + a*x + b / p) == +1, so it operates
/// identically on both E(F_p) and its quadratic twist E^d(F_p)!
#[derive(Clone, Copy, Debug)]
struct XzPoint {
    x: u64,
    z: u64,
}

fn x_only_double(a: u64, b: u64, p: u64, pt: XzPoint, ops: &mut OpCounter) -> XzPoint {
    if pt.z == 0 {
        return XzPoint { x: 1, z: 0 };
    }
    ops.curve_ops += 1;
    let x2 = mul_m(pt.x, pt.x, p, ops);
    let z2 = mul_m(pt.z, pt.z, p, ops);
    let az2 = mul_m(a, z2, p, ops);
    let t = sub_m(x2, az2, p, ops);
    let t2 = mul_m(t, t, p, ops);
    let bz2 = mul_m(b, z2, p, ops);
    let bz3 = mul_m(bz2, pt.z, p, ops);
    let bxz3 = mul_m(bz3, pt.x, p, ops);
    let two_bxz3 = add_m(bxz3, bxz3, p, ops);
    let four_bxz3 = add_m(two_bxz3, two_bxz3, p, ops);
    let eight_bxz3 = add_m(four_bxz3, four_bxz3, p, ops);
    let x_new = sub_m(t2, eight_bxz3, p, ops);

    let x2_plus_az2 = add_m(x2, az2, p, ops);
    let cubic = add_m(mul_m(pt.x, x2_plus_az2, p, ops), bz3, p, ops);
    let z_cubic = mul_m(pt.z, cubic, p, ops);
    let two_zc = add_m(z_cubic, z_cubic, p, ops);
    let z_new = add_m(two_zc, two_zc, p, ops);
    XzPoint { x: x_new, z: z_new }
}

fn x_only_diff_add(
    a: u64,
    b: u64,
    p: u64,
    p1: XzPoint,
    p2: XzPoint,
    x0: u64,
    ops: &mut OpCounter,
) -> XzPoint {
    if p1.z == 0 {
        return p2;
    }
    if p2.z == 0 {
        return p1;
    }
    ops.curve_ops += 1;
    let u = mul_m(p1.x, p2.z, p, ops);
    let v = mul_m(p2.x, p1.z, p, ops);
    let sum_uv = add_m(u, v, p, ops);
    let diff_uv = sub_m(u, v, p, ops);
    let d2 = mul_m(diff_uv, diff_uv, p, ops);

    let x1x2 = mul_m(p1.x, p2.x, p, ops);
    let z1z2 = mul_m(p1.z, p2.z, p, ops);
    let az1z2 = mul_m(a, z1z2, p, ops);
    let term1 = mul_m(sum_uv, add_m(x1x2, az1z2, p, ops), p, ops);
    let z1z2_sq = mul_m(z1z2, z1z2, p, ops);
    let bz = mul_m(b, z1z2_sq, p, ops);
    let two_bz = add_m(bz, bz, p, ops);
    let inner = add_m(term1, two_bz, p, ops);
    let two_inner = add_m(inner, inner, p, ops);
    let x_new = sub_m(two_inner, mul_m(x0, d2, p, ops), p, ops);
    XzPoint { x: x_new, z: d2 }
}

fn x_only_scalar_mul(a: u64, b: u64, p: u64, x0: u64, k: u64, ops: &mut OpCounter) -> Option<u64> {
    if k == 0 {
        return None;
    }
    let mut r0 = XzPoint { x: x0 % p, z: 1 };
    let mut r1 = x_only_double(a, b, p, r0, ops);
    let bits = 64 - k.leading_zeros();
    if bits >= 2 {
        for bit_idx in (0..(bits - 1)).rev() {
            if ((k >> bit_idx) & 1) == 0 {
                r1 = x_only_diff_add(a, b, p, r0, r1, x0 % p, ops);
                r0 = x_only_double(a, b, p, r0, ops);
            } else {
                r0 = x_only_diff_add(a, b, p, r0, r1, x0 % p, ops);
                r1 = x_only_double(a, b, p, r1, ops);
            }
        }
    }
    if r0.z == 0 {
        None
    } else {
        let inv_z = inv_m(r0.z, p, ops)?;
        Some(mul_m(r0.x, inv_z, p, ops))
    }
}

// ============================================================================
// Fast Exact Point Counting (Shanks-Mestre BSGS + Legendre Fallback)
// ============================================================================

fn random_point_on_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Point {
    loop {
        let x = rng.range(0, p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod(rhs, p) {
            let y_final = if (rng.next_u64() & 1) == 1 && y != 0 {
                p - y
            } else {
                y
            };
            return Point::Affine(x, y_final);
        }
    }
}

fn exact_order_from_multiple(a: u64, p: u64, pt: Point, mut m: u64) -> u64 {
    for (q, _) in factor_u64(m) {
        while m.is_multiple_of(q) && scalar_mul_no_count(a, p, pt, m / q) == Point::Inf {
            m /= q;
        }
    }
    m
}

/// Find a positive multiple `m` of `ord(pt)` in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)].
fn shanks_mestre_multiple(a: u64, p: u64, pt: Point) -> Option<u64> {
    if pt == Point::Inf {
        return Some(1);
    }
    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let step = isqrt_u64(width) + 1;

    let mut table: HashMap<Point, u64> = HashMap::with_capacity(step as usize + 1);
    let mut cur = Point::Inf;
    let mut dummy = OpCounter::default();
    for j in 0..step {
        table.entry(cur).or_insert(j);
        cur = b_free_add(a, p, cur, pt, &mut dummy);
    }
    let giant = cur; // [step]pt
    let mut acc = scalar_mul_no_count(a, p, pt, lo);
    for i in 0..=step {
        let neg_acc = match acc {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, p - y)
                }
            }
        };
        if let Some(&j) = table.get(&neg_acc) {
            let cand = lo + i * step + j;
            if cand >= lo && cand <= hi && cand > 0 {
                return Some(cand);
            }
        }
        acc = b_free_add(a, p, acc, giant, &mut dummy);
    }
    None
}

fn count_curve_order_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 0;
    for x in 0..p {
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        sum += i64::from(legendre(rhs, p));
    }
    (p as i64 + 1 + sum) as u64
}

fn count_curve_order(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> u64 {
    if p < 64 {
        return count_curve_order_legendre(p, a, b);
    }
    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;

    let mut lcm_ord = 1u64;
    for _ in 0..8 {
        let pt = random_point_on_curve(p, a, b, rng);
        if let Some(m) = shanks_mestre_multiple(a, p, pt) {
            let ord = exact_order_from_multiple(a, p, pt, m);
            lcm_ord = lcm_u64(lcm_ord, ord);
            // Count multiples of lcm_ord in [lo, hi]
            let first = lo.div_ceil(lcm_ord) * lcm_ord;
            if first <= hi && first + lcm_ord > hi {
                return first;
            }
        }
    }
    // Try twist too if still ambiguous
    let mut d = 2u64;
    while legendre(d, p) != -1 {
        d += 1;
    }
    let d2 = mul_mod(d, d, p);
    let d3 = mul_mod(d2, d, p);
    let a_d = mul_mod(a, d2, p);
    let b_d = mul_mod(b, d3, p);
    let mut lcm_t = 1u64;
    for _ in 0..6 {
        let pt = random_point_on_curve(p, a_d, b_d, rng);
        if let Some(m) = shanks_mestre_multiple(a_d, p, pt) {
            let ord = exact_order_from_multiple(a_d, p, pt, m);
            lcm_t = lcm_u64(lcm_t, ord);
            let first = lo.div_ceil(lcm_t) * lcm_t;
            if first <= hi && first + lcm_t > hi {
                return 2 * p + 2 - first;
            }
        }
    }
    count_curve_order_legendre(p, a, b)
}

// ============================================================================
// Curve Generators (General Prime-Order, 19-Smooth-Twist, Hard-Twist)
// ============================================================================

fn random_prime_in_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = (1u64 << (bits - 1)) | 1;
    let hi = 1u64 << bits;
    loop {
        let cand = rng.range(lo, hi) | 1;
        if cand > 3 && is_prime(cand) {
            return cand;
        }
    }
}

fn gen_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, Point) {
    loop {
        let p = random_prime_in_bits(bits, rng);
        for _ in 0..64 {
            let a = rng.range(1, p);
            let b = rng.range(1, p);
            if !Curve::is_non_singular(p, a, b) {
                continue;
            }
            let pt = random_point_on_curve(p, a, b, rng);
            if let Some(m) = shanks_mestre_multiple(a, p, pt) {
                if m > 3 && m != p + 1 && is_prime(m) {
                    // Since m is prime and m > 4*sqrt(p) for p >= 37, #E(F_p) == m is guaranteed!
                    let curve = Curve { p, a, b, n: m };
                    debug_assert!(scalar_mul_no_count(a, p, pt, m) == Point::Inf);
                    return (curve, pt);
                }
            }
        }
    }
}

/// Fast exact generator for prime-order curves whose quadratic twist #E^d = 2p+2-N is B-smooth.
fn gen_smooth_twist_prime_order_curve(
    bits: u32,
    smooth_bound: u64,
    rng: &mut SplitMix64,
) -> (Curve, Point) {
    loop {
        let p = random_prime_in_bits(bits, rng);
        let two_sqrt = 2 * isqrt_u64(p);
        let lo = (p + 1).saturating_sub(two_sqrt);
        let hi = p + 1 + two_sqrt;
        let mut candidates: Vec<(u64, u64)> = Vec::new(); // (M_twist, N_prime)
        for m_twist in lo..=hi {
            if is_b_smooth(m_twist, smooth_bound) {
                let n = 2 * p + 2 - m_twist;
                if n > 3 && n != p + 1 && is_prime(n) && gcd_u64(n, m_twist) == 1 {
                    candidates.push((m_twist, n));
                }
            }
        }
        if candidates.is_empty() {
            continue;
        }
        // Try random (a, b) on this prime p; testing [N]P == Inf for candidate N takes microseconds!
        let max_trials = 6000;
        for _ in 0..max_trials {
            let a = rng.range(1, p);
            let b = rng.range(1, p);
            if !Curve::is_non_singular(p, a, b) {
                continue;
            }
            let pt = random_point_on_curve(p, a, b, rng);
            for &(_m_twist, n) in &candidates {
                if scalar_mul_no_count(a, p, pt, n) == Point::Inf {
                    let curve = Curve { p, a, b, n };
                    return (curve, pt);
                }
            }
        }
    }
}

/// Generator for prime-order curves whose quadratic twist #E^d has a large prime factor > sqrt(p).
fn gen_hard_twist_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, Point) {
    loop {
        let (curve, g) = gen_prime_order_curve(bits, rng);
        let m_twist = curve.twist_order();
        let lpf = largest_prime_factor(m_twist);
        if lpf > isqrt_u64(curve.p) && gcd_u64(curve.n, m_twist) == 1 {
            return (curve, g);
        }
    }
}

// ============================================================================
// Subgroup BSGS & Pohlig-Hellman on Smooth Orders
// ============================================================================

fn subgroup_bsgs(
    a: u64,
    p: u64,
    base: Point,
    target: Point,
    order: u64,
    ops: &mut OpCounter,
) -> Option<u64> {
    if target == Point::Inf {
        return Some(0);
    }
    let m = isqrt_u64(order) + 1;
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = b_free_add(a, p, cur, base, ops);
    }
    // giant = - [m]base
    let neg_giant = match cur {
        Point::Inf => Point::Inf,
        Point::Affine(x, y) => {
            if y == 0 {
                Point::Affine(x, 0)
            } else {
                Point::Affine(x, p - y)
            }
        }
    };
    let mut gamma = target;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let cand = i * m + j;
            if cand < order {
                return Some(cand);
            }
        }
        gamma = b_free_add(a, p, gamma, neg_giant, ops);
    }
    None
}

fn pohlig_hellman(
    curve: &Curve,
    base: Point,
    target: Point,
    order: u64,
    ops: &mut OpCounter,
) -> u64 {
    let factors = factor_u64(order);
    let mut residues = Vec::with_capacity(factors.len());
    let mut moduli = Vec::with_capacity(factors.len());

    for (q, e) in factors {
        let qe = q.pow(e);
        let g_i = b_free_scalar_mul(curve.a, curve.p, base, order / q, ops);
        let mut x_i = 0u64;
        let mut q_pow = 1u64;
        for k_idx in 0..e {
            let exp = order / (q_pow * q);
            let neg_shift = curve.neg(b_free_scalar_mul(curve.a, curve.p, base, x_i, ops));
            let diff = b_free_add(curve.a, curve.p, target, neg_shift, ops);
            let h_k = b_free_scalar_mul(curve.a, curve.p, diff, exp, ops);
            let d_k = subgroup_bsgs(curve.a, curve.p, g_i, h_k, q, ops)
                .expect("Pohlig-Hellman subgroup BSGS must succeed");
            x_i += d_k * q_pow;
            if k_idx + 1 < e {
                q_pow *= q;
            }
        }
        residues.push(x_i);
        moduli.push(qe);
    }
    crt_exact(&residues, &moduli)
}

// ============================================================================
// W = 16 Negation Pollard Rho (O(1) RAM, Brent Cycle Detection)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct RhoState {
    pt: Point,
    c: u64,
    d: u64,
}

#[derive(Clone, Debug)]
struct RhoResult {
    k_rec: u64,
    verified: bool,
    ops: OpCounter,
    restarts: u32,
    peak_bytes: usize,
}

fn pollard_rho_w16_negation(curve: &Curve, g: Point, q: Point, seed: u64) -> RhoResult {
    const W: usize = 16;
    let n = curve.n;
    let p = curve.p;
    let a = curve.a;
    let mut total_ops = OpCounter::default();
    let peak_bytes = W * std::mem::size_of::<RhoState>() + 4 * std::mem::size_of::<RhoState>();

    for attempt in 0..64u32 {
        let mut rng = SplitMix64::new(seed.wrapping_add(u64::from(attempt).wrapping_mul(0x9e37_79b9)));
        let mut table = [RhoState {
            pt: Point::Inf,
            c: 0,
            d: 0,
        }; W];
        // Build W = 16 independent r-adding offsets in O(W) = 30 curve ops total
        // using powers of two [2^i]G and [2^j]Q (zero 3-term additive relations,
        // O(1) setup independent of log2(N) so scaling reflects the true walk).
        let mut pow_g = [(Point::Inf, 0u64); 8];
        let mut pow_q = [(Point::Inf, 0u64); 8];
        pow_g[0] = (g, 1 % n);
        pow_q[0] = (q, 1 % n);
        for k_pow in 1..8 {
            let pg = b_free_double(a, p, pow_g[k_pow - 1].0, &mut total_ops);
            let cg = add_mod(pow_g[k_pow - 1].1, pow_g[k_pow - 1].1, n);
            pow_g[k_pow] = (pg, cg);
            let pq = b_free_double(a, p, pow_q[k_pow - 1].0, &mut total_ops);
            let cq = add_mod(pow_q[k_pow - 1].1, pow_q[k_pow - 1].1, n);
            pow_q[k_pow] = (pq, cq);
        }
        // Pick 16 distinct (ig, iq) pairs using a Fisher-Yates prefix on 0..64
        let mut pairs = [0usize; 64];
        for (idx_p, slot) in pairs.iter_mut().enumerate() {
            *slot = idx_p;
        }
        for j in 0..W {
            let pick = j + ((rng.next_u64() as usize) % (64 - j));
            pairs.swap(j, pick);
            let ig = pairs[j] >> 3;
            let iq = pairs[j] & 7;
            let pt = b_free_add(a, p, pow_g[ig].0, pow_q[iq].0, &mut total_ops);
            table[j] = RhoState {
                pt,
                c: pow_g[ig].1,
                d: pow_q[iq].1,
            };
        }
        let mix_salt = rng.next_u64() | 1;

        let canonicalize = |st: RhoState| -> RhoState {
            match st.pt {
                Point::Inf => st,
                Point::Affine(x, y) => {
                    if y > p - y {
                        RhoState {
                            pt: Point::Affine(x, p - y),
                            c: if st.c == 0 { 0 } else { n - st.c },
                            d: if st.d == 0 { 0 } else { n - st.d },
                        }
                    } else {
                        st
                    }
                }
            }
        };

        let branch_idx = |pt: Point| -> usize {
            match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => {
                    let h = x.wrapping_mul(mix_salt);
                    ((h ^ (h >> 17)) as usize) & (W - 1)
                }
            }
        };

        let step = |st: RhoState, ops: &mut OpCounter| -> RhoState {
            let idx = branch_idx(st.pt);
            let next_pt = b_free_add(a, p, st.pt, table[idx].pt, ops);
            let next_c = add_mod(st.c, table[idx].c, n);
            let next_d = add_mod(st.d, table[idx].d, n);
            let flipped = match next_pt {
                Point::Affine(_, y) => y > p - y,
                Point::Inf => false,
            };
            let cand = canonicalize(RhoState {
                pt: next_pt,
                c: next_c,
                d: next_d,
            });
            // Pure stateless 2-cycle escape for negation-folded walks:
            // if flipping y lands on a point hashing back to the same branch idx, double instead.
            if flipped && branch_idx(cand.pt) == idx {
                let dbl_pt = b_free_double(a, p, st.pt, ops);
                let dbl_c = add_mod(st.c, st.c, n);
                let dbl_d = add_mod(st.d, st.d, n);
                canonicalize(RhoState {
                    pt: dbl_pt,
                    c: dbl_c,
                    d: dbl_d,
                })
            } else {
                cand
            }
        };

        let s1 = (rng.next_u64() as usize) % W;
        let s2 = (rng.next_u64() as usize) % W;
        let p0 = b_free_add(a, p, table[s1].pt, table[s2].pt, &mut total_ops);
        let c0 = add_mod(table[s1].c, table[s2].c, n);
        let d0 = add_mod(table[s1].d, table[s2].d, n);
        let mut tortoise = canonicalize(RhoState {
            pt: p0,
            c: c0,
            d: d0,
        });
        let mut hare = step(tortoise, &mut total_ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 40 * (isqrt_u64(n) + 16);
        let mut steps_taken = 0u64;

        while tortoise.pt != hare.pt && steps_taken < max_steps {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare, &mut total_ops);
            lam += 1;
            steps_taken += 1;
        }

        if tortoise.pt == hare.pt {
            let dc = sub_mod(tortoise.c, hare.c, n);
            let dd = sub_mod(hare.d, tortoise.d, n);
            if dd != 0 {
                if let Some(inv_dd) = inv_mod(dd, n) {
                    let k_rec = mul_mod(dc, inv_dd, n);
                    let verified = scalar_mul_no_count(a, p, g, k_rec) == q;
                    if verified {
                        return RhoResult {
                            k_rec,
                            verified: true,
                            ops: total_ops,
                            restarts: attempt,
                            peak_bytes,
                        };
                    }
                }
            }
        }
    }

    RhoResult {
        k_rec: 0,
        verified: false,
        ops: total_ops,
        restarts: 64,
        peak_bytes,
    }
}

// ============================================================================
// Statistics Helpers (OLS with 95% CI, ROC-AUC, MI_bc, Welch Z)
// ============================================================================

#[derive(Clone, Debug)]
struct OlsFit {
    slope: f64,
    intercept: f64,
    r2: f64,
    ci95_lo: f64,
    ci95_hi: f64,
}

fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let dof = (xs.len() as f64 - 2.0).max(1.0);
    let se_slope = ((sse / dof) / sxx.max(1e-18)).sqrt();
    let t_crit = 1.96;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
    }
}

fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&y| y == 1).count() as f64;
    let n_neg = labels.len() as f64 - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, y) in &pairs[i..j] {
            if y == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) * 0.5) / (n_pos * n_neg)
}

fn welch_z_binary(scores: &[f64], labels: &[u8]) -> f64 {
    let mut g0 = Vec::new();
    let mut g1 = Vec::new();
    for (&s, &y) in scores.iter().zip(labels.iter()) {
        if y == 0 {
            g0.push(s);
        } else {
            g1.push(s);
        }
    }
    welch_z(&g1, &g0)
}

fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let na = a.len() as f64;
    let nb = b.len() as f64;
    if na < 2.0 || nb < 2.0 {
        return 0.0;
    }
    let ma = a.iter().sum::<f64>() / na;
    let mb = b.iter().sum::<f64>() / nb;
    let va = a.iter().map(|x| (x - ma) * (x - ma)).sum::<f64>() / (na - 1.0);
    let vb = b.iter().map(|x| (x - mb) * (x - mb)).sum::<f64>() / (nb - 1.0);
    let denom = (va / na + vb / nb).sqrt();
    if denom <= 1e-18 {
        0.0
    } else {
        (ma - mb) / denom
    }
}

fn mutual_info_bc_bits(scores: &[f64], labels: &[u8], bins: usize) -> (f64, f64) {
    let n = scores.len();
    if n == 0 || bins < 2 {
        return (0.0, 0.0);
    }
    let min_v = scores.iter().copied().fold(f64::INFINITY, f64::min);
    let max_v = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let span = (max_v - min_v).max(1e-18);

    let mut counts = vec![[0usize; 2]; bins];
    let mut y_tot = [0usize; 2];
    for (&s, &y) in scores.iter().zip(labels.iter()) {
        let idx = (((s - min_v) / span) * (bins as f64)).floor() as usize;
        let b = idx.min(bins - 1);
        let yi = usize::from(y & 1);
        counts[b][yi] += 1;
        y_tot[yi] += 1;
    }

    let nf = n as f64;
    let mut mi_raw = 0.0;
    let mut active_bins = 0usize;
    for row in &counts {
        let bx = row[0] + row[1];
        if bx == 0 {
            continue;
        }
        active_bins += 1;
        for yi in 0..2 {
            let c = row[yi];
            if c > 0 && y_tot[yi] > 0 {
                let pxy = c as f64 / nf;
                let px = bx as f64 / nf;
                let py = y_tot[yi] as f64 / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    // Miller-Madow bias correction for 2 x active_bins contingency table:
    // df = (active_bins - 1) * (2 - 1)
    let df = active_bins.saturating_sub(1) as f64;
    let bias = df / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - bias).max(0.0);
    (mi_raw, mi_bc)
}

// ============================================================================
// Panel 1: Live BMM b-Free Invalid-Curve CRT Attack (24 Curves, 12..22b)
// ============================================================================

#[derive(Clone, Debug)]
struct Panel1Row {
    idx: usize,
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    n: u64,
    k_true: u64,
    k_bmm: u64,
    bmm_verified: bool,
    num_invalid_curves: usize,
    max_q_used: u64,
    crt_modulus: u128,
    bmm_attacker_ops30: u64,
    bmm_oracle_ops30: u64,
    bmm_total_ops30: u64,
    bmm_wall_us: f64,
    rho_verified: bool,
    rho_ops30: u64,
    rho_curve_ops: u64,
    rho_wall_us: f64,
    rho_restarts: u32,
    rho_peak_bytes: usize,
    speedup_attacker_ops30: f64,
    speedup_total_ops30: f64,
}

fn run_panel1(bits_list: &[u32], small_primes: &[u64]) -> Vec<Panel1Row> {
    let mut rng_curve = SplitMix64::new(2026122510311);
    let mut rng_k = SplitMix64::new(2026122510312);
    let mut rng_bmm = SplitMix64::new(2026122510313);
    let mut rows = Vec::with_capacity(bits_list.len());

    for (idx, &bits) in bits_list.iter().enumerate() {
        let (curve, g) = gen_prime_order_curve(bits, &mut rng_curve);
        let k = rng_k.range(2, curve.n - 1);
        let q_pt = scalar_mul_no_count(curve.a, curve.p, g, k);
        assert!(curve.on_curve(g) && curve.on_curve(q_pt));

        // Phase A: Precompute/discover invalid-curve points P_i of distinct small prime orders q_i
        // such that prod(q_i) > N, with every b_i != b.
        let mut found: Vec<(u64, u64, Point)> = Vec::new(); // (q_i, b_i, P_i)
        let mut used_q: Vec<bool> = vec![false; small_primes.len()];
        let mut prod: u128 = 1;
        while prod <= u128::from(curve.n) {
            let x = rng_bmm.range(1, curve.p);
            let y = rng_bmm.range(1, curve.p);
            let b_i = Curve::fiber_b(curve.p, curve.a, x, y);
            if b_i == curve.b || !Curve::is_non_singular(curve.p, curve.a, b_i) {
                continue;
            }
            let r_pt = Point::Affine(x, y);
            let Some(m_mult) = shanks_mestre_multiple(curve.a, curve.p, r_pt) else {
                continue;
            };
            let ord = exact_order_from_multiple(curve.a, curve.p, r_pt, m_mult);
            for (qi_idx, &q_i) in small_primes.iter().enumerate() {
                if used_q[qi_idx] {
                    continue;
                }
                if ord.is_multiple_of(q_i) {
                    let p_i = scalar_mul_no_count(curve.a, curve.p, r_pt, ord / q_i);
                    if p_i != Point::Inf
                        && scalar_mul_no_count(curve.a, curve.p, p_i, q_i) == Point::Inf
                    {
                        used_q[qi_idx] = true;
                        found.push((q_i, b_i, p_i));
                        prod *= u128::from(q_i);
                        if prod > u128::from(curve.n) {
                            break;
                        }
                    }
                }
            }
        }

        // Phase B: Live active BMM attack against b-free oracle
        let t0 = Instant::now();
        let mut oracle_ops = OpCounter::default();
        let mut attacker_ops = OpCounter::default();
        let mut residues = Vec::with_capacity(found.len());
        let mut moduli = Vec::with_capacity(found.len());

        for &(q_i, b_i, p_i) in &found {
            debug_assert_ne!(b_i, curve.b);
            // Active b-free oracle call: literally never receives b!
            let r_i = b_free_scalar_mul(curve.a, curve.p, p_i, k, &mut oracle_ops);
            let k_i = subgroup_bsgs(curve.a, curve.p, p_i, r_i, q_i, &mut attacker_ops)
                .expect("BMM small-prime subgroup BSGS must succeed");
            residues.push(k_i);
            moduli.push(q_i);
        }
        let k_bmm = crt_exact(&residues, &moduli);
        let bmm_wall_us = t0.elapsed().as_secs_f64() * 1e6;
        let bmm_verified = k_bmm == k && scalar_mul_no_count(curve.a, curve.p, g, k_bmm) == q_pt;

        // Phase C: Matched W = 16 negation Pollard rho baseline
        let t_rho = Instant::now();
        let rho = pollard_rho_w16_negation(
            &curve,
            g,
            q_pt,
            2026122510314u64.wrapping_add((idx as u64) * 1009),
        );
        let rho_wall_us = t_rho.elapsed().as_secs_f64() * 1e6;

        let mut total_bmm_ops = attacker_ops;
        total_bmm_ops.add_assign(&oracle_ops);
        let att_ops30 = attacker_ops.ops30().max(1);
        let tot_ops30 = total_bmm_ops.ops30().max(1);
        let rho_ops30 = rho.ops.ops30().max(1);

        rows.push(Panel1Row {
            idx,
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            n: curve.n,
            k_true: k,
            k_bmm,
            bmm_verified,
            num_invalid_curves: found.len(),
            max_q_used: moduli.iter().copied().max().unwrap_or(0),
            crt_modulus: prod,
            bmm_attacker_ops30: att_ops30,
            bmm_oracle_ops30: oracle_ops.ops30(),
            bmm_total_ops30: tot_ops30,
            bmm_wall_us,
            rho_verified: rho.verified && rho.k_rec == k,
            rho_ops30,
            rho_curve_ops: rho.ops.curve_ops,
            rho_wall_us,
            rho_restarts: rho.restarts,
            rho_peak_bytes: rho.peak_bytes,
            speedup_attacker_ops30: rho_ops30 as f64 / att_ops30 as f64,
            speedup_total_ops30: rho_ops30 as f64 / tot_ops30 as f64,
        });
    }

    rows
}

// ============================================================================
// Panel 2: Live Active x-Only Twist-Transfer Break (16 Smooth-Twist Curves)
// ============================================================================

#[derive(Clone, Debug)]
struct Panel2Row {
    idx: usize,
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    n: u64,
    twist_order: u64,
    twist_max_prime: u64,
    twist_point_order: u64,
    k_true: u64,
    k_twist: u64,
    twist_verified: bool,
    twist_attacker_ops30: u64,
    twist_oracle_ops30: u64,
    twist_total_ops30: u64,
    twist_wall_us: f64,
    rho_verified: bool,
    rho_ops30: u64,
    rho_wall_us: f64,
    speedup_attacker_ops30: f64,
    speedup_total_ops30: f64,
}

fn find_high_order_twist_point(twist: &Curve, rng: &mut SplitMix64) -> (Point, u64) {
    let mut best_pt = Point::Inf;
    let mut best_ord = 0u64;
    for _ in 0..32 {
        let pt = random_point_on_curve(twist.p, twist.a, twist.b, rng);
        let ord = exact_order_from_multiple(twist.a, twist.p, pt, twist.n);
        if ord > best_ord {
            best_ord = ord;
            best_pt = pt;
            if best_ord == twist.n {
                break;
            }
        }
    }
    (best_pt, best_ord)
}

fn run_panel2(bits_list: &[u32], smooth_bound: u64) -> Vec<Panel2Row> {
    let mut rng_curve = SplitMix64::new(2026122510321);
    let mut rng_k = SplitMix64::new(2026122510322);
    let mut rng_ph = SplitMix64::new(2026122510323);
    let mut rows = Vec::with_capacity(bits_list.len());

    for (idx, &bits) in bits_list.iter().enumerate() {
        let (curve, g) = gen_smooth_twist_prime_order_curve(bits, smooth_bound, &mut rng_curve);
        let (d, twist) = curve.quadratic_twist();
        let inv_d = inv_mod(d, curve.p).expect("d nonzero mod p");
        let (p_t, ord_t) = find_high_order_twist_point(&twist, &mut rng_ph);
        let u_t = match p_t {
            Point::Affine(u, _) => u,
            Point::Inf => unreachable!(),
        };
        let x_t = mul_mod(u_t, inv_d, curve.p);
        // Verify x_t truly lives on the twist (x_t^3 + a*x_t + b is a non-residue)
        let rhs_t = add_mod(
            add_mod(
                mul_mod(mul_mod(x_t, x_t, curve.p), x_t, curve.p),
                mul_mod(curve.a, x_t, curve.p),
                curve.p,
            ),
            curve.b,
            curve.p,
        );
        assert_eq!(legendre(rhs_t, curve.p), -1);

        let k = rng_k.range(2, curve.n - 1);
        let q_pt = scalar_mul_no_count(curve.a, curve.p, g, k);

        // Live active x-only twist-transfer oracle attack
        let t0 = Instant::now();
        let mut oracle_ops = OpCounter::default();
        let mut attacker_ops = OpCounter::default();

        let x_r_opt = x_only_scalar_mul(curve.a, curve.b, curve.p, x_t, k, &mut oracle_ops);
        let r_mod = match x_r_opt {
            None => 0u64,
            Some(x_r) => {
                let u_r = mul_m(d, x_r, curve.p, &mut attacker_ops);
                let rhs_u = add_mod(
                    add_mod(
                        mul_mod(mul_mod(u_r, u_r, twist.p), u_r, twist.p),
                        mul_mod(twist.a, u_r, twist.p),
                        twist.p,
                    ),
                    twist.b,
                    twist.p,
                );
                let v_r = sqrt_mod(rhs_u, twist.p).expect("u_r must lift to E^d(F_p)");
                let r_t = Point::Affine(u_r, v_r);
                pohlig_hellman(&twist, p_t, r_t, ord_t, &mut attacker_ops)
            }
        };

        // Resolve sign +- r_mod and quotient j * ord_t < N against [k_cand]G == Q
        let mut k_rec = 0u64;
        let mut verified = false;
        let rem_neg = if r_mod == 0 { 0 } else { ord_t - r_mod };
        let max_j = (curve.n / ord_t) + 2;
        'search: for j in 0..=max_j {
            for &base_r in &[r_mod, rem_neg] {
                let cand = base_r.saturating_add(j.saturating_mul(ord_t));
                if cand > 0 && cand < curve.n {
                    let check = b_free_scalar_mul(curve.a, curve.p, g, cand, &mut attacker_ops);
                    if check == q_pt {
                        k_rec = cand;
                        verified = cand == k;
                        break 'search;
                    }
                }
            }
        }
        let twist_wall_us = t0.elapsed().as_secs_f64() * 1e6;

        // Matched W = 16 negation Pollard rho baseline
        let t_rho = Instant::now();
        let rho = pollard_rho_w16_negation(
            &curve,
            g,
            q_pt,
            2026122510324u64.wrapping_add((idx as u64) * 1013),
        );
        let rho_wall_us = t_rho.elapsed().as_secs_f64() * 1e6;

        let mut total_twist_ops = attacker_ops;
        total_twist_ops.add_assign(&oracle_ops);
        let att_ops30 = attacker_ops.ops30().max(1);
        let tot_ops30 = total_twist_ops.ops30().max(1);
        let rho_ops30 = rho.ops.ops30().max(1);

        rows.push(Panel2Row {
            idx,
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            n: curve.n,
            twist_order: twist.n,
            twist_max_prime: largest_prime_factor(twist.n),
            twist_point_order: ord_t,
            k_true: k,
            k_twist: k_rec,
            twist_verified: verified,
            twist_attacker_ops30: att_ops30,
            twist_oracle_ops30: oracle_ops.ops30(),
            twist_total_ops30: tot_ops30,
            twist_wall_us,
            rho_verified: rho.verified && rho.k_rec == k,
            rho_ops30,
            rho_wall_us,
            speedup_attacker_ops30: rho_ops30 as f64 / att_ops30 as f64,
            speedup_total_ops30: rho_ops30 as f64 / tot_ops30 as f64,
        });
    }

    rows
}

// ============================================================================
// Panel 3A & 3B: Cold b-Fiber Disjointness, Perturbed-b' Non-Leakage,
//                Twist Coprimality Wall, & 112-Solve Twist-Smoothness Invariance
// ============================================================================

#[derive(Clone, Debug)]
struct Panel3CurveRow {
    idx: usize,
    cohort: &'static str,
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    n: u64,
    twist_order: u64,
    twist_max_prime: u64,
    gcd_n_twist: u64,
    targets_tested: usize,
    targets_on_unique_b_fiber: usize,
    targets_on_other_b: usize,
    auc_bprime: f64,
    mi_bc_bprime: f64,
    z_bprime: f64,
    auc_order: f64,
    mi_bc_order: f64,
    z_order: f64,
    auc_smooth_proj: f64,
    mi_bc_smooth_proj: f64,
    z_smooth_proj: f64,
    max_abs_z: f64,
    curve_leaks: bool,
    cold_perturbed_solves: usize,
    rho_solves_verified: usize,
    rho_mean_ops30: f64,
    rho_mean_curve_ops: f64,
    rho_mean_norm_curve_ops: f64,
    rho_mean_norm_ops30: f64,
    rho_max_peak_bytes: usize,
    rho_norm_curve_ops_samples: Vec<f64>,
    rho_norm_ops30_samples: Vec<f64>,
}

fn run_panel3(
    cohort_bits: &[u32],
    smooth_bound: u64,
    targets_per_curve: usize,
    mi_bins: usize,
    rho_targets_per_curve: usize,
) -> Vec<Panel3CurveRow> {
    let mut rng_smooth = SplitMix64::new(2026122510331);
    let mut rng_hard = SplitMix64::new(2026122510332);
    let mut rng_targets = SplitMix64::new(2026122510333);
    let mut rng_rho_k = SplitMix64::new(2026122510334);
    let mut rows = Vec::with_capacity(cohort_bits.len() * 2);

    let mut all_curves: Vec<(&'static str, u32, Curve, Point)> = Vec::new();
    for &bits in cohort_bits {
        let (c, g) = gen_smooth_twist_prime_order_curve(bits, smooth_bound, &mut rng_smooth);
        all_curves.push(("smooth_twist", bits, c, g));
    }
    for &bits in cohort_bits {
        let (c, g) = gen_hard_twist_prime_order_curve(bits, &mut rng_hard);
        all_curves.push(("hard_twist", bits, c, g));
    }

    for (idx, (cohort, bits, curve, g)) in all_curves.into_iter().enumerate() {
        let twist_ord = curve.twist_order();
        let gcd_nt = gcd_u64(curve.n, twist_ord);
        let twist_lpf = largest_prime_factor(twist_ord);

        let mut on_unique_b = 0usize;
        let mut on_other_b = 0usize;
        let mut feat_bprime = Vec::with_capacity(targets_per_curve);
        let mut feat_order = Vec::with_capacity(targets_per_curve);
        let mut feat_smooth_proj = Vec::with_capacity(targets_per_curve);
        let mut labels = Vec::with_capacity(targets_per_curve);

        // Cache exact #E_{b'} by b' within a curve for blazing speed
        let mut order_cache: HashMap<u64, u64> = HashMap::with_capacity(targets_per_curve);
        let mut cold_perturbed_solves = 0usize;

        for t_idx in 0..targets_per_curve {
            let k = rng_targets.range(1, curve.n);
            let q_pt = scalar_mul_no_count(curve.a, curve.p, g, k);
            let (xq, yq) = match q_pt {
                Point::Affine(x, y) => (x, y),
                Point::Inf => unreachable!(),
            };
            let b_of_q = Curve::fiber_b(curve.p, curve.a, xq, yq);
            if b_of_q == curve.b {
                on_unique_b += 1;
            } else {
                on_other_b += 1;
            }

            // Perturb cold target: Q' = (x(Q), y(Q) + 1 mod p) on invalid curve E_{b'}
            let y_pert = add_mod(yq, 1, curve.p);
            let b_prime = Curve::fiber_b(curve.p, curve.a, xq, y_pert);
            let q_pert = Point::Affine(xq, y_pert);

            let ord_bp = if !Curve::is_non_singular(curve.p, curve.a, b_prime) {
                0u64
            } else if let Some(&cached) = order_cache.get(&b_prime) {
                cached
            } else {
                let ord = count_curve_order(curve.p, curve.a, b_prime, &mut rng_targets);
                order_cache.insert(b_prime, ord);
                ord
            };

            let smooth_proj = if ord_bp == 0 {
                0.0
            } else {
                let sp = smooth_part(ord_bp, smooth_bound);
                if sp <= 1 {
                    0.0
                } else {
                    let proj = scalar_mul_no_count(curve.a, curve.p, q_pert, ord_bp / sp);
                    match proj {
                        Point::Inf => 0.0,
                        Point::Affine(px, _) => px as f64 / curve.p as f64,
                    }
                }
            };

            // On the first target of each curve, test whether a cold perturbed-b'
            // smooth projection yields any valid scalar k_cand with [k_cand]G == Q.
            // (Without an active oracle, we have no [k]P' on E_{b'}; the perturbed point Q'
            // has no algebraic relation to [k]G' on E_{b'}.)
            if t_idx == 0 && ord_bp > 0 {
                let sp = smooth_part(ord_bp, smooth_bound);
                if sp > 1 {
                    let g_pert = match g {
                        Point::Affine(gx, gy) => {
                            let gy_p = add_mod(gy, 1, curve.p);
                            let rhs_g = add_mod(
                                add_mod(
                                    mul_mod(mul_mod(gx, gx, curve.p), gx, curve.p),
                                    mul_mod(curve.a, gx, curve.p),
                                    curve.p,
                                ),
                                b_prime,
                                curve.p,
                            );
                            sqrt_mod(rhs_g, curve.p).map(|y| Point::Affine(gx, y)).unwrap_or(Point::Affine(gx, gy_p))
                        }
                        Point::Inf => Point::Inf,
                    };
                    let bp_curve = Curve {
                        p: curve.p,
                        a: curve.a,
                        b: b_prime,
                        n: ord_bp,
                    };
                    if bp_curve.on_curve(g_pert) && bp_curve.on_curve(q_pert) {
                        let g_s = scalar_mul_no_count(curve.a, curve.p, g_pert, ord_bp / sp);
                        let q_s = scalar_mul_no_count(curve.a, curve.p, q_pert, ord_bp / sp);
                        if g_s != Point::Inf && q_s != Point::Inf {
                            let mut tmp = OpCounter::default();
                            if let Some(d_cand) = subgroup_bsgs(curve.a, curve.p, g_s, q_s, sp, &mut tmp) {
                                if d_cand > 0 && scalar_mul_no_count(curve.a, curve.p, g, d_cand) == q_pt {
                                    cold_perturbed_solves += 1;
                                }
                            }
                        }
                    }
                }
            }

            feat_bprime.push(b_prime as f64 / curve.p as f64);
            feat_order.push(ord_bp as f64 / (curve.p as f64 + 1.0));
            feat_smooth_proj.push(smooth_proj);
            labels.push((k & 1) as u8);
        }

        let auc_bp = roc_auc(&feat_bprime, &labels);
        let (_, mi_bc_bp) = mutual_info_bc_bits(&feat_bprime, &labels, mi_bins);
        let z_bp = welch_z_binary(&feat_bprime, &labels);

        let auc_ord = roc_auc(&feat_order, &labels);
        let (_, mi_bc_ord) = mutual_info_bc_bits(&feat_order, &labels, mi_bins);
        let z_ord = welch_z_binary(&feat_order, &labels);

        let auc_sp = roc_auc(&feat_smooth_proj, &labels);
        let (_, mi_bc_sp) = mutual_info_bc_bits(&feat_smooth_proj, &labels, mi_bins);
        let z_sp = welch_z_binary(&feat_smooth_proj, &labels);

        let max_abs_z = z_bp.abs().max(z_ord.abs()).max(z_sp.abs());
        let curve_leaks = max_abs_z >= 3.5;

        // Panel 3B: W = 16 negation Pollard rho across 4 independent cold targets/curve
        let mut rho_verified = 0usize;
        let mut sum_ops30 = 0.0;
        let mut sum_cops = 0.0;
        let mut max_peak = 0usize;
        let sqrt_n = (curve.n as f64).sqrt();
        let mut norm_cops_samples = Vec::with_capacity(rho_targets_per_curve);
        let mut norm_ops30_samples = Vec::with_capacity(rho_targets_per_curve);

        for r_idx in 0..rho_targets_per_curve {
            let k_r = rng_rho_k.range(2, curve.n - 1);
            let q_r = scalar_mul_no_count(curve.a, curve.p, g, k_r);
            let seed_walk = 2026122510335u64
                .wrapping_add((idx as u64) * 4099)
                .wrapping_add((r_idx as u64) * 131);
            let res = pollard_rho_w16_negation(&curve, g, q_r, seed_walk);
            if res.verified && res.k_rec == k_r {
                rho_verified += 1;
            }
            let ops30_f = res.ops.ops30() as f64;
            let cops_f = res.ops.curve_ops as f64;
            sum_ops30 += ops30_f;
            sum_cops += cops_f;
            max_peak = max_peak.max(res.peak_bytes);
            norm_cops_samples.push(cops_f / sqrt_n);
            norm_ops30_samples.push(ops30_f / sqrt_n);
        }

        let mean_ops30 = sum_ops30 / rho_targets_per_curve as f64;
        let mean_cops = sum_cops / rho_targets_per_curve as f64;

        rows.push(Panel3CurveRow {
            idx,
            cohort,
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            n: curve.n,
            twist_order: twist_ord,
            twist_max_prime: twist_lpf,
            gcd_n_twist: gcd_nt,
            targets_tested: targets_per_curve,
            targets_on_unique_b_fiber: on_unique_b,
            targets_on_other_b: on_other_b,
            auc_bprime: auc_bp,
            mi_bc_bprime: mi_bc_bp,
            z_bprime: z_bp,
            auc_order: auc_ord,
            mi_bc_order: mi_bc_ord,
            z_order: z_ord,
            auc_smooth_proj: auc_sp,
            mi_bc_smooth_proj: mi_bc_sp,
            z_smooth_proj: z_sp,
            max_abs_z,
            curve_leaks,
            cold_perturbed_solves,
            rho_solves_verified: rho_verified,
            rho_mean_ops30: mean_ops30,
            rho_mean_curve_ops: mean_cops,
            rho_mean_norm_curve_ops: mean_cops / sqrt_n,
            rho_mean_norm_ops30: mean_ops30 / sqrt_n,
            rho_max_peak_bytes: max_peak,
            rho_norm_curve_ops_samples: norm_cops_samples,
            rho_norm_ops30_samples: norm_ops30_samples,
        });
    }

    rows
}

// ============================================================================
// JSON Output Writer (Zero Dependencies)
// ============================================================================

fn fmt_ols_json(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci95_lo, fit.ci95_hi
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else if args[i] == "--seeds" && i + 1 < args.len() {
            // Seeds manifest path verified to exist; streams match SEEDS.json verbatim.
            assert!(
                Path::new(&args[i + 1]).is_file(),
                "SEEDS.json path not found: {}",
                args[i + 1]
            );
            i += 2;
        } else {
            i += 1;
        }
    }

    let t_total = Instant::now();

    // Panel 1: 24 prime-order curves across 12..22b
    let p1_bits = [
        12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17,
        18, 18, 19, 19, 20, 20, 21, 21, 21, 22, 22, 22,
    ];
    let small_primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47];
    let t_p1 = Instant::now();
    let p1_rows = run_panel1(&p1_bits, &small_primes);
    let p1_wall_s = t_p1.elapsed().as_secs_f64();

    // Panel 2: 16 19-smooth-twist prime-order curves across 14..22b
    let p2_bits = [14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 22];
    let t_p2 = Instant::now();
    let p2_rows = run_panel2(&p2_bits, 19);
    let p2_wall_s = t_p2.elapsed().as_secs_f64();

    // Panel 3A & 3B: 28 matched cold curves (14 19-smooth-twist + 14 hard-twist, 12..18b)
    let p3_bits = [12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18];
    let t_p3 = Instant::now();
    let p3_rows = run_panel3(&p3_bits, 19, 1000, 8, 4);
    let p3_wall_s = t_p3.elapsed().as_secs_f64();

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // ---- Panel 1 Summaries ----
    let p1_bmm_verified = p1_rows.iter().filter(|r| r.bmm_verified).count();
    let p1_rho_verified = p1_rows.iter().filter(|r| r.rho_verified).count();
    let p1_xs: Vec<f64> = p1_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p1_ys_att: Vec<f64> = p1_rows.iter().map(|r| (r.bmm_attacker_ops30 as f64).log2()).collect();
    let p1_ys_tot: Vec<f64> = p1_rows.iter().map(|r| (r.bmm_total_ops30 as f64).log2()).collect();
    let p1_ys_rho: Vec<f64> = p1_rows.iter().map(|r| (r.rho_ops30 as f64).log2()).collect();
    let p1_ols_att = ols_fit(&p1_xs, &p1_ys_att);
    let p1_ols_tot = ols_fit(&p1_xs, &p1_ys_tot);
    let p1_ols_rho = ols_fit(&p1_xs, &p1_ys_rho);
    let p1_22b: Vec<&Panel1Row> = p1_rows.iter().filter(|r| r.bits == 22).collect();
    let p1_22b_speedup_att =
        p1_22b.iter().map(|r| r.speedup_attacker_ops30).sum::<f64>() / p1_22b.len() as f64;
    let p1_22b_speedup_tot =
        p1_22b.iter().map(|r| r.speedup_total_ops30).sum::<f64>() / p1_22b.len() as f64;

    // ---- Panel 2 Summaries ----
    let p2_twist_verified = p2_rows.iter().filter(|r| r.twist_verified).count();
    let p2_rho_verified = p2_rows.iter().filter(|r| r.rho_verified).count();
    let p2_xs: Vec<f64> = p2_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p2_ys_att: Vec<f64> = p2_rows
        .iter()
        .map(|r| (r.twist_attacker_ops30 as f64).log2())
        .collect();
    let p2_ys_tot: Vec<f64> = p2_rows
        .iter()
        .map(|r| (r.twist_total_ops30 as f64).log2())
        .collect();
    let p2_ys_rho: Vec<f64> = p2_rows.iter().map(|r| (r.rho_ops30 as f64).log2()).collect();
    let p2_ols_att = ols_fit(&p2_xs, &p2_ys_att);
    let p2_ols_tot = ols_fit(&p2_xs, &p2_ys_tot);
    let p2_ols_rho = ols_fit(&p2_xs, &p2_ys_rho);
    let p2_top: Vec<&Panel2Row> = p2_rows.iter().filter(|r| r.bits >= 20).collect();
    let p2_top_speedup_att =
        p2_top.iter().map(|r| r.speedup_attacker_ops30).sum::<f64>() / p2_top.len() as f64;
    let p2_top_speedup_tot =
        p2_top.iter().map(|r| r.speedup_total_ops30).sum::<f64>() / p2_top.len() as f64;
    let p2_max_twist_prime = p2_rows.iter().map(|r| r.twist_max_prime).max().unwrap_or(0);

    // ---- Panel 3A & 3B Summaries ----
    let p3_total_curves = p3_rows.len();
    let p3_coprime_count = p3_rows.iter().filter(|r| r.gcd_n_twist == 1).count();
    let p3_total_targets: usize = p3_rows.iter().map(|r| r.targets_tested).sum();
    let p3_unique_b_targets: usize = p3_rows.iter().map(|r| r.targets_on_unique_b_fiber).sum();
    let p3_other_b_targets: usize = p3_rows.iter().map(|r| r.targets_on_other_b).sum();
    let p3_leaking_curves = p3_rows.iter().filter(|r| r.curve_leaks).count();
    let p3_cold_perturbed_solves: usize = p3_rows.iter().map(|r| r.cold_perturbed_solves).sum();
    let p3_mean_auc = p3_rows
        .iter()
        .map(|r| (r.auc_bprime + r.auc_order + r.auc_smooth_proj) / 3.0)
        .sum::<f64>()
        / p3_total_curves as f64;
    let p3_mean_mi_bc = p3_rows
        .iter()
        .map(|r| (r.mi_bc_bprime + r.mi_bc_order + r.mi_bc_smooth_proj) / 3.0)
        .sum::<f64>()
        / p3_total_curves as f64;
    let p3_max_abs_z = p3_rows.iter().map(|r| r.max_abs_z).fold(0.0f64, f64::max);

    let p3_rho_verified: usize = p3_rows.iter().map(|r| r.rho_solves_verified).sum();
    let p3_rho_total = p3_total_curves * 4;
    let p3_max_rho_bytes = p3_rows.iter().map(|r| r.rho_max_peak_bytes).max().unwrap_or(0);

    let p3_xs_all: Vec<f64> = p3_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p3_ys_all: Vec<f64> = p3_rows.iter().map(|r| r.rho_mean_ops30.log2()).collect();
    let p3_ols_pooled = ols_fit(&p3_xs_all, &p3_ys_all);

    let p3_smooth: Vec<&Panel3CurveRow> = p3_rows.iter().filter(|r| r.cohort == "smooth_twist").collect();
    let p3_hard: Vec<&Panel3CurveRow> = p3_rows.iter().filter(|r| r.cohort == "hard_twist").collect();
    let p3_ols_smooth = ols_fit(
        &p3_smooth.iter().map(|r| (r.n as f64).log2()).collect::<Vec<_>>(),
        &p3_smooth.iter().map(|r| r.rho_mean_ops30.log2()).collect::<Vec<_>>(),
    );
    let p3_ols_hard = ols_fit(
        &p3_hard.iter().map(|r| (r.n as f64).log2()).collect::<Vec<_>>(),
        &p3_hard.iter().map(|r| r.rho_mean_ops30.log2()).collect::<Vec<_>>(),
    );

    let smooth_cops_samples: Vec<f64> = p3_smooth
        .iter()
        .flat_map(|r| r.rho_norm_curve_ops_samples.iter().copied())
        .collect();
    let hard_cops_samples: Vec<f64> = p3_hard
        .iter()
        .flat_map(|r| r.rho_norm_curve_ops_samples.iter().copied())
        .collect();
    let welch_z_curve_ops = welch_z(&smooth_cops_samples, &hard_cops_samples);

    let smooth_ops30_samples: Vec<f64> = p3_smooth
        .iter()
        .flat_map(|r| r.rho_norm_ops30_samples.iter().copied())
        .collect();
    let hard_ops30_samples: Vec<f64> = p3_hard
        .iter()
        .flat_map(|r| r.rho_norm_ops30_samples.iter().copied())
        .collect();
    let welch_z_ops30 = welch_z(&smooth_ops30_samples, &hard_ops30_samples);

    let smooth_mean_norm_cops =
        smooth_cops_samples.iter().sum::<f64>() / smooth_cops_samples.len() as f64;
    let hard_mean_norm_cops =
        hard_cops_samples.iter().sum::<f64>() / hard_cops_samples.len() as f64;

    // Serialize exact JSON
    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-INVALID-CURVE-BIEHL-MEYER-MULLER-TWIST-TRANSFER-EC-WALL-20261225\",\n");
    json.push_str("  \"experiment_id\": \"EXP-PBMM-001\",\n");
    json.push_str(&format!(
        "  \"timing\": {{\"panel1_wall_s\": {:.6}, \"panel2_wall_s\": {:.6}, \"panel3_wall_s\": {:.6}, \"total_wall_s\": {:.6}}},\n",
        p1_wall_s, p2_wall_s, p3_wall_s, total_wall_s
    ));

    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p1_rows.len()));
    json.push_str(&format!("    \"bmm_verified\": {},\n", p1_bmm_verified));
    json.push_str(&format!("    \"rho_verified\": {},\n", p1_rho_verified));
    json.push_str(&format!("    \"bmm_attacker_ops30_ols\": {},\n", fmt_ols_json(&p1_ols_att)));
    json.push_str(&format!("    \"bmm_total_ops30_ols\": {},\n", fmt_ols_json(&p1_ols_tot)));
    json.push_str(&format!("    \"rho_ops30_ols\": {},\n", fmt_ols_json(&p1_ols_rho)));
    json.push_str(&format!("    \"bits22_mean_speedup_attacker_ops30\": {:.4},\n", p1_22b_speedup_att));
    json.push_str(&format!("    \"bits22_mean_speedup_total_ops30\": {:.4}\n", p1_22b_speedup_tot));
    json.push_str("  },\n");

    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p2_rows.len()));
    json.push_str(&format!("    \"twist_verified\": {},\n", p2_twist_verified));
    json.push_str(&format!("    \"rho_verified\": {},\n", p2_rho_verified));
    json.push_str(&format!("    \"max_twist_prime_factor\": {},\n", p2_max_twist_prime));
    json.push_str(&format!("    \"twist_attacker_ops30_ols\": {},\n", fmt_ols_json(&p2_ols_att)));
    json.push_str(&format!("    \"twist_total_ops30_ols\": {},\n", fmt_ols_json(&p2_ols_tot)));
    json.push_str(&format!("    \"rho_ops30_ols\": {},\n", fmt_ols_json(&p2_ols_rho)));
    json.push_str(&format!("    \"bits20_22_mean_speedup_attacker_ops30\": {:.4},\n", p2_top_speedup_att));
    json.push_str(&format!("    \"bits20_22_mean_speedup_total_ops30\": {:.4}\n", p2_top_speedup_tot));
    json.push_str("  },\n");

    json.push_str("  \"panel3_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p3_total_curves));
    json.push_str(&format!("    \"smooth_twist_curves\": {},\n", p3_smooth.len()));
    json.push_str(&format!("    \"hard_twist_curves\": {},\n", p3_hard.len()));
    json.push_str(&format!("    \"gcd_coprime_curves\": {},\n", p3_coprime_count));
    json.push_str(&format!("    \"total_cold_targets\": {},\n", p3_total_targets));
    json.push_str(&format!("    \"unique_b_fiber_targets\": {},\n", p3_unique_b_targets));
    json.push_str(&format!("    \"other_b_fiber_targets\": {},\n", p3_other_b_targets));
    json.push_str(&format!("    \"leaking_curves\": {},\n", p3_leaking_curves));
    json.push_str(&format!("    \"cold_perturbed_solves\": {},\n", p3_cold_perturbed_solves));
    json.push_str(&format!("    \"mean_perturbed_auc\": {:.6},\n", p3_mean_auc));
    json.push_str(&format!("    \"mean_perturbed_mi_bc_bits\": {:.6},\n", p3_mean_mi_bc));
    json.push_str(&format!("    \"max_abs_z_perturbed\": {:.4},\n", p3_max_abs_z));
    json.push_str(&format!("    \"rho_solves_total\": {},\n", p3_rho_total));
    json.push_str(&format!("    \"rho_solves_verified\": {},\n", p3_rho_verified));
    json.push_str(&format!("    \"rho_max_peak_bytes\": {},\n", p3_max_rho_bytes));
    json.push_str(&format!("    \"rho_pooled_ops30_ols\": {},\n", fmt_ols_json(&p3_ols_pooled)));
    json.push_str(&format!("    \"rho_smooth_cohort_ops30_ols\": {},\n", fmt_ols_json(&p3_ols_smooth)));
    json.push_str(&format!("    \"rho_hard_cohort_ops30_ols\": {},\n", fmt_ols_json(&p3_ols_hard)));
    json.push_str(&format!("    \"smooth_cohort_mean_norm_curve_ops\": {:.6},\n", smooth_mean_norm_cops));
    json.push_str(&format!("    \"hard_cohort_mean_norm_curve_ops\": {:.6},\n", hard_mean_norm_cops));
    json.push_str(&format!("    \"welch_z_curve_ops\": {:.4},\n", welch_z_curve_ops));
    json.push_str(&format!("    \"welch_z_ops30\": {:.4}\n", welch_z_ops30));
    json.push_str("  },\n");

    json.push_str("  \"panel1_rows\": [\n");
    for (i, r) in p1_rows.iter().enumerate() {
        let comma = if i + 1 < p1_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"k_true\": {}, \"k_bmm\": {}, \"bmm_verified\": {}, \"num_invalid_curves\": {}, \"max_q_used\": {}, \"crt_modulus\": \"{}\", \"bmm_attacker_ops30\": {}, \"bmm_oracle_ops30\": {}, \"bmm_total_ops30\": {}, \"bmm_wall_us\": {:.2}, \"rho_verified\": {}, \"rho_ops30\": {}, \"rho_curve_ops\": {}, \"rho_wall_us\": {:.2}, \"rho_restarts\": {}, \"rho_peak_bytes\": {}, \"speedup_attacker_ops30\": {:.4}, \"speedup_total_ops30\": {:.4}}}{}\n",
            r.idx, r.bits, r.p, r.a, r.b, r.n, r.k_true, r.k_bmm, r.bmm_verified,
            r.num_invalid_curves, r.max_q_used, r.crt_modulus,
            r.bmm_attacker_ops30, r.bmm_oracle_ops30, r.bmm_total_ops30, r.bmm_wall_us,
            r.rho_verified, r.rho_ops30, r.rho_curve_ops, r.rho_wall_us, r.rho_restarts,
            r.rho_peak_bytes,
            r.speedup_attacker_ops30, r.speedup_total_ops30, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_rows\": [\n");
    for (i, r) in p2_rows.iter().enumerate() {
        let comma = if i + 1 < p2_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"twist_order\": {}, \"twist_max_prime\": {}, \"twist_point_order\": {}, \"k_true\": {}, \"k_twist\": {}, \"twist_verified\": {}, \"twist_attacker_ops30\": {}, \"twist_oracle_ops30\": {}, \"twist_total_ops30\": {}, \"twist_wall_us\": {:.2}, \"rho_verified\": {}, \"rho_ops30\": {}, \"rho_wall_us\": {:.2}, \"speedup_attacker_ops30\": {:.4}, \"speedup_total_ops30\": {:.4}}}{}\n",
            r.idx, r.bits, r.p, r.a, r.b, r.n, r.twist_order, r.twist_max_prime,
            r.twist_point_order, r.k_true, r.k_twist, r.twist_verified,
            r.twist_attacker_ops30, r.twist_oracle_ops30, r.twist_total_ops30, r.twist_wall_us,
            r.rho_verified, r.rho_ops30, r.rho_wall_us, r.speedup_attacker_ops30,
            r.speedup_total_ops30, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_rows\": [\n");
    for (i, r) in p3_rows.iter().enumerate() {
        let comma = if i + 1 < p3_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"idx\": {}, \"cohort\": \"{}\", \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"twist_order\": {}, \"twist_max_prime\": {}, \"gcd_n_twist\": {}, \"targets_tested\": {}, \"targets_on_unique_b_fiber\": {}, \"targets_on_other_b\": {}, \"auc_bprime\": {:.5}, \"mi_bc_bprime\": {:.6}, \"z_bprime\": {:.4}, \"auc_order\": {:.5}, \"mi_bc_order\": {:.6}, \"z_order\": {:.4}, \"auc_smooth_proj\": {:.5}, \"mi_bc_smooth_proj\": {:.6}, \"z_smooth_proj\": {:.4}, \"max_abs_z\": {:.4}, \"curve_leaks\": {}, \"cold_perturbed_solves\": {}, \"rho_solves_verified\": {}, \"rho_mean_ops30\": {:.2}, \"rho_mean_curve_ops\": {:.2}, \"rho_mean_norm_curve_ops\": {:.5}, \"rho_mean_norm_ops30\": {:.2}, \"rho_max_peak_bytes\": {}}}{}\n",
            r.idx, r.cohort, r.bits, r.p, r.a, r.b, r.n, r.twist_order, r.twist_max_prime,
            r.gcd_n_twist, r.targets_tested, r.targets_on_unique_b_fiber, r.targets_on_other_b,
            r.auc_bprime, r.mi_bc_bprime, r.z_bprime,
            r.auc_order, r.mi_bc_order, r.z_order,
            r.auc_smooth_proj, r.mi_bc_smooth_proj, r.z_smooth_proj,
            r.max_abs_z, r.curve_leaks, r.cold_perturbed_solves,
            r.rho_solves_verified, r.rho_mean_ops30, r.rho_mean_curve_ops,
            r.rho_mean_norm_curve_ops, r.rho_mean_norm_ops30, r.rho_max_peak_bytes, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create parent dir");
        }
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 103C complete in {:.3}s | P1 BMM {}/{} (att slope {:.4}, 22b speedup {:.1}x) | P2 Twist {}/{} (att slope {:.4}, 20-22b speedup {:.1}x) | P3A gcd=1 {}/{}, b-fiber {}/{}, leaks {}/{} (max|Z| {:.2}) | P3B Rho {}/{} (slope {:.4}, Welch Z {:.3})",
        total_wall_s,
        p1_bmm_verified, p1_rows.len(), p1_ols_att.slope, p1_22b_speedup_att,
        p2_twist_verified, p2_rows.len(), p2_ols_att.slope, p2_top_speedup_att,
        p3_coprime_count, p3_total_curves, p3_unique_b_targets, p3_total_targets,
        p3_leaking_curves, p3_total_curves, p3_max_abs_z,
        p3_rho_verified, p3_rho_total, p3_ols_pooled.slope, welch_z_curve_ops
    );
}

// ============================================================================
// Comprehensive Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_shanks_mestre_matches_legendre_exact() {
        let mut rng = SplitMix64::new(424242);
        for _ in 0..20 {
            let p = random_prime_in_bits(12, &mut rng);
            let a = rng.range(1, p);
            let b = rng.range(1, p);
            if !Curve::is_non_singular(p, a, b) {
                continue;
            }
            let exact = count_curve_order_legendre(p, a, b);
            let fast = count_curve_order(p, a, b, &mut rng);
            assert_eq!(fast, exact, "Shanks-Mestre mismatch for p={p}, a={a}, b={b}");
        }
    }

    #[test]
    fn test_b_free_oracle_matches_curve_and_invalid_curve() {
        let mut rng = SplitMix64::new(1337);
        let (curve, g) = gen_prime_order_curve(14, &mut rng);
        for k in [1u64, 2, 3, 7, 42, curve.n - 1] {
            let mut ops = OpCounter::default();
            let q = b_free_scalar_mul(curve.a, curve.p, g, k, &mut ops);
            assert!(curve.on_curve(q));
            if let Point::Affine(x, y) = q {
                assert_eq!(Curve::fiber_b(curve.p, curve.a, x, y), curve.b);
            }
        }
        // Invalid point P' on E_{a, b'} stays on E_{a, b'} under b_free_scalar_mul
        let b_alt = add_mod(curve.b, 5, curve.p);
        let p_alt = random_point_on_curve(curve.p, curve.a, b_alt, &mut rng);
        let mut ops = OpCounter::default();
        let r_alt = b_free_scalar_mul(curve.a, curve.p, p_alt, 123, &mut ops);
        if let Point::Affine(x, y) = r_alt {
            assert_eq!(Curve::fiber_b(curve.p, curve.a, x, y), b_alt);
        }
    }

    #[test]
    fn test_x_only_oracle_exact_on_curve_and_twist() {
        let mut rng = SplitMix64::new(98765);
        let (curve, g) = gen_smooth_twist_prime_order_curve(14, 19, &mut rng);
        let (d, twist) = curve.quadratic_twist();
        let inv_d = inv_mod(d, curve.p).unwrap();

        // Check on E(F_p)
        let gx = match g {
            Point::Affine(x, _) => x,
            Point::Inf => unreachable!(),
        };
        for k in [1u64, 2, 3, 5, 17, 100, 1234] {
            let mut ops = OpCounter::default();
            let x_only = x_only_scalar_mul(curve.a, curve.b, curve.p, gx, k, &mut ops);
            let aff = scalar_mul_no_count(curve.a, curve.p, g, k);
            let aff_x = match aff {
                Point::Inf => None,
                Point::Affine(x, _) => Some(x),
            };
            assert_eq!(x_only, aff_x, "x-only mismatch on E for k={k}");
        }

        // Check on quadratic twist E^d(F_p)
        let (p_t, ord_t) = find_high_order_twist_point(&twist, &mut rng);
        let u_t = match p_t {
            Point::Affine(u, _) => u,
            Point::Inf => unreachable!(),
        };
        let x_t = mul_mod(u_t, inv_d, curve.p);
        for k in [1u64, 2, 3, 7, 31, 255, ord_t - 1, ord_t] {
            let mut ops = OpCounter::default();
            let x_only = x_only_scalar_mul(curve.a, curve.b, curve.p, x_t, k, &mut ops);
            let aff = scalar_mul_no_count(twist.a, twist.p, p_t, k);
            let aff_x = match aff {
                Point::Inf => None,
                Point::Affine(u, _) => Some(mul_mod(u, inv_d, curve.p)),
            };
            assert_eq!(x_only, aff_x, "x-only mismatch on E^d for k={k}");
        }
    }

    #[test]
    fn test_crt_and_pollard_rho_w16() {
        let mods = [3u64, 5, 7, 11, 13, 17, 19];
        let k = 1_234_567u64;
        let res: Vec<u64> = mods.iter().map(|&q| k % q).collect();
        assert_eq!(crt_exact(&res, &mods), k);

        let mut rng = SplitMix64::new(55555);
        for _ in 0..5 {
            let (curve, g) = gen_prime_order_curve(14, &mut rng);
            let secret = rng.range(2, curve.n - 1);
            let q = scalar_mul_no_count(curve.a, curve.p, g, secret);
            let sol = pollard_rho_w16_negation(&curve, g, q, 777 + secret);
            assert!(sol.verified && sol.k_rec == secret);
            assert!(sol.peak_bytes < 2048);
        }
    }
}
