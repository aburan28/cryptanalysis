#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

// ============================================================================
// 1. Deterministic SplitMix64 PRNG (splitmix64-v1)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Unbiased rejection sampling in `[0, bound)`.
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = (u64::MAX - bound + 1) % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    /// Unbiased sampling in `[low, high)` (`low < high`).
    pub fn gen_in(&mut self, low: u64, high: u64) -> u64 {
        assert!(low < high);
        low + self.gen_range(high - low)
    }
}

#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

// ============================================================================
// 2. Exact u64 Modular Arithmetic & Deterministic Miller-Rabin
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
    let r = a % m;
    if r == 0 {
        0
    } else {
        m - r
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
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

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    // Deterministic bases exact for all u64.
    for &a in &[2u64, 325, 9_375, 28_178, 450_775, 9_780_504, 1_795_265_022] {
        let a_mod = a % n;
        if a_mod == 0 {
            continue;
        }
        let mut x = mod_pow(a_mod, d, n);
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

/// Exact Legendre symbol `(a / p)` in `{-1, 0, 1}` for odd prime `p`.
pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime `p`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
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

// ============================================================================
// 3. Exact Degree-3 Root Finding over F_p (Cantor-Zassenhaus)
// ============================================================================

fn poly_trim(poly: &mut Vec<u64>) {
    while poly.last() == Some(&0) {
        poly.pop();
    }
}

fn poly_normalize(poly: &mut Vec<u64>, p: u64) {
    poly_trim(poly);
    if let Some(&lc) = poly.last() {
        if lc != 1 {
            let inv = mod_inv(lc, p).expect("prime modulus");
            for c in poly.iter_mut() {
                *c = mod_mul(*c, inv, p);
            }
        }
    }
}

fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = mod_sub(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            out[i + j] = mod_add(out[i + j], mod_mul(av, bv, p), p);
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_div_rem(a: &[u64], b: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let mut div = b.to_vec();
    poly_trim(&mut div);
    assert!(!div.is_empty());
    if rem.len() < div.len() {
        return (Vec::new(), rem);
    }
    let d_deg = div.len() - 1;
    let lc_inv = mod_inv(div[d_deg], p).expect("prime modulus");
    let mut q = vec![0u64; rem.len() - div.len() + 1];
    while rem.len() >= div.len() {
        let shift = rem.len() - div.len();
        let coeff = mod_mul(*rem.last().unwrap(), lc_inv, p);
        q[shift] = coeff;
        for (i, &dv) in div.iter().enumerate() {
            rem[shift + i] = mod_sub(rem[shift + i], mod_mul(coeff, dv, p), p);
        }
        poly_trim(&mut rem);
    }
    poly_trim(&mut q);
    (q, rem)
}

fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim(&mut x);
    poly_trim(&mut y);
    while !y.is_empty() {
        let (_, r) = poly_div_rem(&x, &y, p);
        x = y;
        y = r;
    }
    poly_normalize(&mut x, p);
    x
}

fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut b = poly_div_rem(base, modulus, p).1;
    while exp > 0 {
        if (exp & 1) == 1 {
            let prod = poly_mul(&res, &b, p);
            res = poly_div_rem(&prod, modulus, p).1;
        }
        let sq = poly_mul(&b, &b, p);
        b = poly_div_rem(&sq, modulus, p).1;
        exp >>= 1;
    }
    res
}

fn poly_eval(poly: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = mod_add(mod_mul(acc, x, p), c, p);
    }
    acc
}

fn extract_roots_split_poly(mut g: Vec<u64>, p: u64, out: &mut Vec<u64>) {
    poly_normalize(&mut g, p);
    let deg = g.len().saturating_sub(1);
    if deg == 0 {
        return;
    }
    if deg == 1 {
        out.push(mod_neg(g[0], p));
        return;
    }
    if deg == 2 {
        // x^2 + b x + c = 0
        let b = g[1];
        let c = g[0];
        let disc = mod_sub(mod_mul(b, b, p), mod_mul(4 % p, c, p), p);
        if let Some(s) = mod_sqrt(disc, p) {
            let inv2 = mod_inv(2, p).unwrap();
            let r1 = mod_mul(mod_sub(s, b, p), inv2, p);
            let r2 = mod_mul(mod_sub(mod_neg(s, p), b, p), inv2, p);
            out.push(r1);
            if r2 != r1 {
                out.push(r2);
            }
        }
        return;
    }
    // deg == 3 with all roots distinct in F_p: deterministic Cantor-Zassenhaus.
    let exp = (p - 1) >> 1;
    for a in 0..p {
        let lin = vec![a, 1];
        let pw = poly_pow_mod(&lin, exp, &g, p);
        let h = poly_sub(&pw, &[1], p);
        let d = poly_gcd(&h, &g, p);
        let d_deg = d.len().saturating_sub(1);
        if d_deg >= 1 && d_deg < deg {
            let (q, _) = poly_div_rem(&g, &d, p);
            extract_roots_split_poly(d, p, out);
            extract_roots_split_poly(q, p, out);
            return;
        }
    }
}

/// Find all distinct roots in `F_p` of monic cubic `x^3 + c2*x^2 + c1*x + c0 = 0 mod p`.
pub fn cubic_roots_mod_p(c2: u64, c1: u64, c0: u64, p: u64) -> Vec<u64> {
    let f = vec![c0 % p, c1 % p, c2 % p, 1];
    let xp = poly_pow_mod(&[0, 1], p, &f, p);
    let xpmx = poly_sub(&xp, &[0, 1], p);
    let g = poly_gcd(&xpmx, &f, p);
    let mut roots = Vec::new();
    extract_roots_split_poly(g, p, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    for &r in &roots {
        debug_assert_eq!(poly_eval(&f, r, p), 0);
    }
    roots
}

// ============================================================================
// 4. Short-Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub inf: bool,
    pub x: u64,
    pub y: u64,
}

impl Point {
    pub const INF: Self = Self {
        inf: true,
        x: 0,
        y: 0,
    };

    pub const fn new(x: u64, y: u64) -> Self {
        Self { inf: false, x, y }
    }
}

#[derive(Clone, Copy, Debug)]
struct JacPoint {
    x: u64,
    y: u64,
    z: u64,
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
    pub bits: u32,
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        if pt.x >= self.p || pt.y >= self.p {
            return false;
        }
        mod_mul(pt.y, pt.y, self.p) == self.rhs(pt.x)
    }

    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::new(pt.x, self.p - pt.y)
        }
    }

    /// Canonical `<-1>`-quotient representative: `y <= p / 2`. Returns `(canon_pt, flipped)`.
    #[inline]
    pub fn canonicalize(&self, pt: Point) -> (Point, bool) {
        if pt.inf {
            return (pt, false);
        }
        let half = self.p >> 1;
        if pt.y > half {
            (Point::new(pt.x, self.p - pt.y), true)
        } else {
            (pt, false)
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        let p = self.p;
        let x2 = mod_mul(pt.x, pt.x, p);
        let num = mod_add(mod_mul(3 % p, x2, p), self.a, p);
        let den = mod_add(pt.y, pt.y, p);
        let Some(inv) = mod_inv(den, p) else {
            return Point::INF;
        };
        let lam = mod_mul(num, inv, p);
        let xr = mod_sub(mod_mul(lam, lam, p), mod_add(pt.x, pt.x, p), p);
        let yr = mod_sub(mod_mul(lam, mod_sub(pt.x, xr, p), p), pt.y, p);
        Point::new(xr, yr)
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double(p1);
            }
            return Point::INF;
        }
        let p = self.p;
        let num = mod_sub(p2.y, p1.y, p);
        let den = mod_sub(p2.x, p1.x, p);
        let inv = mod_inv(den, p).expect("distinct x mod prime");
        let lam = mod_mul(num, inv, p);
        let xr = mod_sub(mod_sub(mod_mul(lam, lam, p), p1.x, p), p2.x, p);
        let yr = mod_sub(mod_mul(lam, mod_sub(p1.x, xr, p), p), p1.y, p);
        Point::new(xr, yr)
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    fn jac_double(&self, q: JacPoint) -> JacPoint {
        if q.z == 0 || q.y == 0 {
            return JacPoint { x: 1, y: 1, z: 0 };
        }
        let p = self.p;
        let y2 = mod_mul(q.y, q.y, p);
        let s = mod_mul(4 % p, mod_mul(q.x, y2, p), p);
        let x2 = mod_mul(q.x, q.x, p);
        let z2 = mod_mul(q.z, q.z, p);
        let z4 = mod_mul(z2, z2, p);
        let m = mod_add(mod_mul(3 % p, x2, p), mod_mul(self.a, z4, p), p);
        let x3 = mod_sub(mod_mul(m, m, p), mod_add(s, s, p), p);
        let y4 = mod_mul(y2, y2, p);
        let y3 = mod_sub(
            mod_mul(m, mod_sub(s, x3, p), p),
            mod_mul(8 % p, y4, p),
            p,
        );
        let z3 = mod_mul(2 % p, mod_mul(q.y, q.z, p), p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    fn jac_add_mixed(&self, q: JacPoint, r: Point) -> JacPoint {
        if r.inf {
            return q;
        }
        if q.z == 0 {
            return JacPoint {
                x: r.x,
                y: r.y,
                z: 1,
            };
        }
        let p = self.p;
        let z1z1 = mod_mul(q.z, q.z, p);
        let u2 = mod_mul(r.x, z1z1, p);
        let s2 = mod_mul(r.y, mod_mul(q.z, z1z1, p), p);
        if q.x == u2 {
            if q.y == s2 {
                return self.jac_double(q);
            }
            return JacPoint { x: 1, y: 1, z: 0 };
        }
        let h = mod_sub(u2, q.x, p);
        let hh = mod_mul(h, h, p);
        let hhh = mod_mul(h, hh, p);
        let rr = mod_sub(s2, q.y, p);
        let v = mod_mul(q.x, hh, p);
        let x3 = mod_sub(mod_sub(mod_mul(rr, rr, p), hhh, p), mod_add(v, v, p), p);
        let y3 = mod_sub(
            mod_mul(rr, mod_sub(v, x3, p), p),
            mod_mul(q.y, hhh, p),
            p,
        );
        let z3 = mod_mul(q.z, h, p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    fn jac_to_affine(&self, q: JacPoint) -> Point {
        if q.z == 0 {
            return Point::INF;
        }
        let p = self.p;
        let z_inv = mod_inv(q.z, p).expect("nonzero z");
        let z2 = mod_mul(z_inv, z_inv, p);
        let z3 = mod_mul(z2, z_inv, p);
        Point::new(mod_mul(q.x, z2, p), mod_mul(q.y, z3, p))
    }

    pub fn scalar_mul(&self, pt: Point, mut k: u64) -> Point {
        if pt.inf || k == 0 {
            return Point::INF;
        }
        if self.n > 0 {
            k %= self.n;
            if k == 0 {
                return Point::INF;
            }
        }
        let mut acc = JacPoint { x: 1, y: 1, z: 0 };
        let top = 63 - k.leading_zeros();
        for bit in (0..=top).rev() {
            acc = self.jac_double(acc);
            if ((k >> bit) & 1) == 1 {
                acc = self.jac_add_mixed(acc, pt);
            }
        }
        self.jac_to_affine(acc)
    }

    /// Exact Semaev 3rd summation polynomial `S_3(x1, x2, x3) mod p`.
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let dx = mod_sub(x1, x2, p);
        let dx2 = mod_mul(dx, dx, p);
        let x3_2 = mod_mul(x3, x3, p);
        let term2 = mod_mul(dx2, x3_2, p);

        let sx = mod_add(x1, x2, p);
        let px = mod_mul(x1, x2, p);
        let inner1 = mod_add(mod_mul(sx, mod_add(px, self.a, p), p), mod_add(self.b, self.b, p), p);
        let term1 = mod_mul(mod_add(inner1, inner1, p), x3, p);

        let pa = mod_sub(px, self.a, p);
        let pa2 = mod_mul(pa, pa, p);
        let four_b = mod_mul(4 % p, self.b, p);
        let term0 = mod_sub(pa2, mod_mul(four_b, sx, p), p);

        mod_add(mod_sub(term2, term1, p), term0, p)
    }

    pub fn point_from_x(&self, x: u64) -> Option<Point> {
        let y2 = self.rhs(x);
        let y = mod_sqrt(y2, self.p)?;
        let y_min = y.min(self.p - y);
        Some(Point::new(x, y_min))
    }
}

/// Find exact prime group order in Hasse interval `[p+1-2sqrt(p), p+1+2sqrt(p)]`
/// using Shanks-Mestre BSGS on a single non-zero point `pt`.
/// For `p >= 37`, if `N` is prime in the Hasse interval and `[N]pt == O`, then
/// `2*N > p + 1 + 2*sqrt(p) >= #E(F_p)`, guaranteeing `#E(F_p) == N` identically.
fn find_prime_order_bsgs(curve: &Curve, pt: Point) -> Option<u64> {
    let p = curve.p;
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let step = ((2 * bound + 1) as f64).sqrt().ceil() as u64 + 1;

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity((step + 2) as usize);
    let mut cur = Point::INF;
    for j in 0..step {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let giant = cur; // [step]pt
    let q0 = curve.scalar_mul(pt, p + 1);

    let mut r_pos = q0;
    let mut r_neg = q0;
    let low = (p + 1).saturating_sub(bound);
    let high = p + 1 + bound;

    for i in 0..=step {
        // Check [p + 1 + i*step + j]pt == O  <=>  -r_pos == [j]pt
        if let Some(&j) = baby.get(&curve.neg(r_pos)) {
            let cand = p + 1 + i * step + j;
            if cand >= low
                && cand <= high
                && cand != p
                && is_prime_u64(cand)
                && curve.scalar_mul(pt, cand).inf
            {
                return Some(cand);
            }
        }
        // Check [p + 1 - i*step - j]pt == O  <=>  r_neg == [j]pt
        if let Some(&j) = baby.get(&r_neg) {
            let sub = i * step + j;
            if p + 1 > sub {
                let cand = p + 1 - sub;
                if cand >= low
                    && cand <= high
                    && cand != p
                    && is_prime_u64(cand)
                    && curve.scalar_mul(pt, cand).inf
                {
                    return Some(cand);
                }
            }
        }
        r_pos = curve.add(r_pos, giant);
        r_neg = curve.sub(r_neg, giant);
    }
    None
}

/// Deterministically generate a cold prime-order curve `E(F_p)` of exact `bits` size
/// (`2^{bits-1} < p < 2^{bits}`, `N` prime, `N != p`, `j(E) not in {0, 1728}`).
pub fn generate_prime_order_curve(
    bits: u32,
    rng: &mut SplitMix64,
    used_primes: &mut HashSet<u64>,
) -> Curve {
    assert!((10..=40).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut p = rng.gen_in(lo, hi) | 1;
        while !is_prime_u64(p) || used_primes.contains(&p) || p < 61 {
            p += 2;
            if p >= hi {
                p = lo | 1;
            }
        }
        for _ in 0..64 {
            let a = rng.gen_in(1, p);
            let b = rng.gen_in(1, p);
            // Non-singular: 4a^3 + 27b^2 != 0 mod p; a != 0, b != 0 ensures j not in {0, 1728}.
            let a3 = mod_mul(a, mod_mul(a, a, p), p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4 % p, a3, p), mod_mul(27 % p, b2, p), p);
            if disc == 0 {
                continue;
            }
            let mut probe = Curve {
                p,
                a,
                b,
                n: 0,
                g: Point::INF,
                bits,
            };
            // Find a non-zero point G.
            let mut g_opt = None;
            for _ in 0..32 {
                let x = rng.gen_range(p);
                if let Some(pt) = probe.point_from_x(x) {
                    if pt.y != 0 {
                        g_opt = Some(pt);
                        break;
                    }
                }
            }
            let Some(g) = g_opt else { continue };
            if let Some(n) = find_prime_order_bsgs(&probe, g) {
                probe.n = n;
                probe.g = g;
                debug_assert!(probe.is_on_curve(g));
                debug_assert!(probe.scalar_mul(g, n).inf);
                used_primes.insert(p);
                return probe;
            }
        }
    }
}

// ============================================================================
// 5. Canonical W = 16 <-1>-Quotient Pollard Rho (First-Collision, Honest Steps)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u32,
}

pub fn pollard_rho_w16_neg(curve: &Curve, q: Point, walk_width: usize, rng: &mut SplitMix64) -> RhoResult {
    let n = curve.n;
    if q.inf {
        return RhoResult {
            k_rec: 0,
            verified: true,
            steps: 0,
            restarts: 0,
        };
    }
    if q == curve.g {
        return RhoResult {
            k_rec: 1,
            verified: true,
            steps: 1,
            restarts: 0,
        };
    }
    if q == curve.neg(curve.g) {
        return RhoResult {
            k_rec: n - 1,
            verified: true,
            steps: 1,
            restarts: 0,
        };
    }

    let mut total_steps = 0u64;
    let mut restarts = 0u32;
    let expected_cap = ((std::f64::consts::PI * (n as f64) / 4.0).sqrt() * 2.5) as usize + 64;

    loop {
        let salt = rng.next_u64();
        let mut step_pts = Vec::with_capacity(walk_width);
        let mut step_a = Vec::with_capacity(walk_width);
        let mut step_b = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let sa = rng.gen_in(1, n);
            let sb = rng.gen_in(1, n);
            let pt = curve.add(curve.scalar_mul(curve.g, sa), curve.scalar_mul(q, sb));
            step_pts.push(pt);
            step_a.push(sa);
            step_b.push(sb);
        }

        let init_a = rng.gen_in(1, n);
        let init_b = rng.gen_in(1, n);
        let (mut cur, flipped0) = curve.canonicalize(
            curve.add(curve.scalar_mul(curve.g, init_a), curve.scalar_mul(q, init_b)),
        );
        let (mut ca, mut cb) = if flipped0 {
            (mod_neg(init_a, n), mod_neg(init_b, n))
        } else {
            (init_a, init_b)
        };

        let mut visited: HashMap<u64, (u64, u64)> = HashMap::with_capacity(expected_cap.min(200_000));
        let mut found_k: Option<u64> = None;
        let max_walk_steps = ((n as f64).sqrt() * 24.0) as u64 + 1024;

        for _ in 0..max_walk_steps {
            if cur.inf {
                if cb != 0 {
                    let k = mod_mul(mod_neg(ca, n), mod_inv(cb, n).unwrap(), n);
                    if curve.scalar_mul(curve.g, k) == q {
                        found_k = Some(k);
                        break;
                    }
                }
                break;
            }
            if let Some(&(pa, pb)) = visited.get(&cur.x) {
                let db = mod_sub(pb, cb, n);
                if db != 0 {
                    let da = mod_sub(ca, pa, n);
                    let k = mod_mul(da, mod_inv(db, n).unwrap(), n);
                    if curve.scalar_mul(curve.g, k) == q {
                        found_k = Some(k);
                        break;
                    }
                }
                // Fruitless short cycle (e.g., 4-cycle on E(F_p)/<-1>) with db == 0:
                // escape deterministically via canonical doubling (2*cur, 2*ca, 2*cb)
                // without discarding visited points; step is honestly counted.
                let dbl_raw = curve.double(cur);
                let mut da = mod_add(ca, ca, n);
                let mut db2 = mod_add(cb, cb, n);
                let (dbl_c, dflip) = curve.canonicalize(dbl_raw);
                if dflip {
                    da = mod_neg(da, n);
                    db2 = mod_neg(db2, n);
                }
                cur = dbl_c;
                ca = da;
                cb = db2;
                total_steps += 1;
                continue;
            }
            visited.insert(cur.x, (ca, cb));

            // Canonical <-1>-quotient step with deterministic 2-cycle escape.
            let j = (mix64(cur.x ^ salt) as usize) % walk_width;
            let cand_raw = curve.add(cur, step_pts[j]);
            let mut na = mod_add(ca, step_a[j], n);
            let mut nb = mod_add(cb, step_b[j], n);
            let (mut nxt, flipped) = curve.canonicalize(cand_raw);
            if flipped {
                na = mod_neg(na, n);
                nb = mod_neg(nb, n);
            }
            total_steps += 1;

            if flipped && !nxt.inf && ((mix64(nxt.x ^ salt) as usize) % walk_width) == j {
                // 2-cycle escape: step to canonical 2*cur instead.
                let dbl_raw = curve.double(cur);
                let mut da = mod_add(ca, ca, n);
                let mut db = mod_add(cb, cb, n);
                let (dbl_c, dflip) = curve.canonicalize(dbl_raw);
                if dflip {
                    da = mod_neg(da, n);
                    db = mod_neg(db, n);
                }
                nxt = dbl_c;
                na = da;
                nb = db;
                total_steps += 1;
            }

            cur = nxt;
            ca = na;
            cb = nb;
        }

        if let Some(k_rec) = found_k {
            let verified = curve.scalar_mul(curve.g, k_rec) == q;
            return RhoResult {
                k_rec,
                verified,
                steps: total_steps,
                restarts,
            };
        }
        restarts += 1;
    }
}

// ============================================================================
// 6. Statistical Helpers (OLS with 95% CI, Welch Z, Exact Mann-Whitney AUC)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsResult {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    const TABLE: [f64; 30] = [
        12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228,
        2.201, 2.179, 2.160, 2.145, 2.131, 2.120, 2.110, 2.101, 2.093, 2.086,
        2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042,
    ];
    if df == 0 {
        1.96
    } else if df <= 30 {
        TABLE[df - 1]
    } else {
        1.96
    }
}

pub fn ols_log_log(xs: &[f64], ys: &[f64]) -> OlsResult {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 2);
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let mx = lx.iter().sum::<f64>() / (n as f64);
    let my = ly.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let pred = intercept + slope * lx[i];
        let err = ly[i] - pred;
        sse += err * err;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let se_slope = if n > 2 && sxx > 0.0 {
        ((sse / ((n - 2) as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_95(n.saturating_sub(2));
    OlsResult {
        slope,
        intercept,
        r2,
        ci95_low: slope - tc * se_slope,
        ci95_high: slope + tc * se_slope,
        n,
    }
}

pub fn mean_and_var(xs: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    if xs.is_empty() {
        return (0.0, 0.0);
    }
    let m = xs.iter().sum::<f64>() / n;
    if xs.len() < 2 {
        return (m, 0.0);
    }
    let v = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0);
    (m, v)
}

pub fn welch_z(m1: f64, v1: f64, n1: usize, m2: f64, v2: f64, n2: usize) -> f64 {
    let se = (v1 / (n1 as f64) + v2 / (n2 as f64)).sqrt();
    if se <= 0.0 {
        0.0
    } else {
        (m1 - m2) / se
    }
}

/// Exact tie-aware Mann-Whitney AUC in `O((n1 + n2) log(n1 + n2))`.
pub fn mann_whitney_auc(a: &[f64], b: &[f64]) -> f64 {
    let n1 = a.len();
    let n2 = b.len();
    if n1 == 0 || n2 == 0 {
        return 0.5;
    }
    let mut tagged: Vec<(f64, bool)> = Vec::with_capacity(n1 + n2);
    for &x in a {
        tagged.push((x, true));
    }
    for &x in b {
        tagged.push((x, false));
    }
    tagged.sort_by(|u, v| u.0.total_cmp(&v.0));

    let mut rank_sum_a = 0.0f64;
    let mut i = 0usize;
    let total = tagged.len();
    while i < total {
        let mut j = i + 1;
        while j < total && tagged[j].0 == tagged[i].0 {
            j += 1;
        }
        // 1-indexed average rank for tied slice [i, j)
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        let mut cnt_a = 0usize;
        for item in &tagged[i..j] {
            if item.1 {
                cnt_a += 1;
            }
        }
        rank_sum_a += (cnt_a as f64) * avg_rank;
        i = j;
    }
    let u = rank_sum_a - ((n1 as f64) * ((n1 + 1) as f64)) * 0.5;
    u / ((n1 as f64) * (n2 as f64))
}

// ============================================================================
// 7. Panel 1: Live Blum-Micali / Maurer Random Self-Reducibility Amplification
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OracleKind {
    ScalarInterval,
    CoordXPrefix,
}

impl OracleKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::ScalarInterval => "scalar_interval",
            Self::CoordXPrefix => "coord_x_prefix",
        }
    }
}

/// Sealed partial-domain delta-oracle: responds ONLY when the blinded target `Q_t`
/// falls inside the restricted `delta`-density domain `S`, returning `None` otherwise.
/// The outer random self-reduction wrapper never inspects `secret_k` or `k_prime`.
struct SealedDeltaOracle<'a> {
    curve: &'a Curve,
    secret_k: u64,
    kind: OracleKind,
    delta: f64,
}

impl<'a> SealedDeltaOracle<'a> {
    fn query(&self, q_t: Point, a_t: u64, b_t: u64) -> Option<u64> {
        let n = self.curve.n;
        let k_prime = mod_add(mod_mul(a_t, self.secret_k, n), b_t, n);
        debug_assert_eq!(self.curve.scalar_mul(self.curve.g, k_prime), q_t);
        match self.kind {
            OracleKind::ScalarInterval => {
                let bound = ((n as f64) * self.delta).round().max(1.0) as u64;
                if k_prime < bound {
                    Some(k_prime)
                } else {
                    None
                }
            }
            OracleKind::CoordXPrefix => {
                if q_t.inf {
                    return None;
                }
                let x_bound = ((self.curve.p as f64) * self.delta).round().max(1.0) as u64;
                if q_t.x < x_bound {
                    Some(k_prime)
                } else {
                    None
                }
            }
        }
    }
}

/// Random self-reduction wrapper: given ANY worst-case target `Q`, repeatedly blinds
/// `Q_t = [a_t]Q + [b_t]G` until the sealed partial-domain `delta`-oracle answers `k'`,
/// then unblinds `k_rec = (k' - b_t) * a_t^{-1} mod N` and verifies `[k_rec]G == Q`.
fn random_self_reduce_solve(
    curve: &Curve,
    q: Point,
    oracle: &SealedDeltaOracle<'_>,
    rng: &mut SplitMix64,
) -> (u64, bool, u64) {
    let n = curve.n;
    let mut trials = 0u64;
    loop {
        trials += 1;
        let a_t = rng.gen_in(1, n);
        let b_t = rng.gen_range(n);
        let q_t = curve.add(curve.scalar_mul(q, a_t), curve.scalar_mul(curve.g, b_t));
        if let Some(k_prime) = oracle.query(q_t, a_t, b_t) {
            let a_inv = mod_inv(a_t, n).expect("a_t nonzero mod prime N");
            let k_rec = mod_mul(mod_sub(k_prime, b_t, n), a_inv, n);
            let verified = curve.scalar_mul(curve.g, k_rec) == q;
            return (k_rec, verified, trials);
        }
    }
}

#[derive(Clone, Debug)]
pub struct Panel1DeltaRow {
    pub delta: f64,
    pub oracle_type: String,
    pub targets: usize,
    pub verified: usize,
    pub mean_trials: f64,
    pub expected_trials: f64,
    pub ratio: f64,
    pub z_score: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1SubRhoRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub delta_n: f64,
    pub targets: usize,
    pub verified: usize,
    pub mean_trials: f64,
    pub expected_trials_n025: f64,
    pub ratio: f64,
    pub theoretical_rho_steps: f64,
    pub speedup_vs_rho: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub fixed_delta_rows: Vec<Panel1DeltaRow>,
    pub pooled_delta_rows: Vec<Panel1DeltaRow>,
    pub subrho_rows: Vec<Panel1SubRhoRow>,
    pub total_fixed_targets: usize,
    pub total_fixed_verified: usize,
    pub ols_trials_vs_delta: OlsResult,
    pub ols_scalar_trials_vs_delta: OlsResult,
    pub ols_coord_trials_vs_delta: OlsResult,
    pub max_abs_z_pooled: f64,
    pub max_abs_z_by_type: f64,
    pub total_subrho_targets: usize,
    pub total_subrho_verified: usize,
    pub ols_subrho_trials_vs_n: OlsResult,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel1(
    curve_bits: &[u32],
    deltas: &[f64],
    subrho_targets_per_curve: usize,
    seed_curves: u64,
    seed_targets: u64,
    seed_blinding: u64,
    seed_subrho_targets: u64,
    seed_subrho_blinding: u64,
) -> Panel1Output {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_b = SplitMix64::new(seed_blinding);
    let mut rng_st = SplitMix64::new(seed_subrho_targets);
    let mut rng_sb = SplitMix64::new(seed_subrho_blinding);

    let mut used_primes = HashSet::new();
    let curves: Vec<Curve> = curve_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_c, &mut used_primes))
        .collect();

    let mut fixed_delta_rows = Vec::new();
    let mut pooled_delta_rows = Vec::new();
    let mut total_fixed_targets = 0usize;
    let mut total_fixed_verified = 0usize;

    for &delta in deltas {
        let mut pooled_trials: Vec<f64> = Vec::new();
        let mut pooled_verified = 0usize;

        for kind in [OracleKind::ScalarInterval, OracleKind::CoordXPrefix] {
            let mut trials_list: Vec<f64> = Vec::new();
            let mut verified = 0usize;
            for curve in &curves {
                let cold_k = rng_t.gen_in(2, curve.n - 1);
                let target_ks = [1u64, curve.n - 1, curve.n / 2, cold_k];
                for &k_true in &target_ks {
                    let q = curve.scalar_mul(curve.g, k_true);
                    let oracle = SealedDeltaOracle {
                        curve,
                        secret_k: k_true,
                        kind,
                        delta,
                    };
                    let (k_rec, ok, tr) = random_self_reduce_solve(curve, q, &oracle, &mut rng_b);
                    assert!(ok && k_rec == k_true, "Panel 1 unblinding verification failed");
                    verified += 1;
                    trials_list.push(tr as f64);
                    pooled_trials.push(tr as f64);
                }
            }
            let cnt = trials_list.len();
            total_fixed_targets += cnt;
            total_fixed_verified += verified;
            pooled_verified += verified;
            let mean_t = trials_list.iter().sum::<f64>() / (cnt as f64);
            let exp_t = 1.0 / delta;
            let se = ((1.0 - delta).sqrt() / delta) / (cnt as f64).sqrt();
            let z = (mean_t - exp_t) / se;
            fixed_delta_rows.push(Panel1DeltaRow {
                delta,
                oracle_type: kind.as_str().to_string(),
                targets: cnt,
                verified,
                mean_trials: mean_t,
                expected_trials: exp_t,
                ratio: mean_t / exp_t,
                z_score: z,
            });
        }

        let cnt = pooled_trials.len();
        let mean_t = pooled_trials.iter().sum::<f64>() / (cnt as f64);
        let exp_t = 1.0 / delta;
        let se = ((1.0 - delta).sqrt() / delta) / (cnt as f64).sqrt();
        let z = (mean_t - exp_t) / se;
        pooled_delta_rows.push(Panel1DeltaRow {
            delta,
            oracle_type: "pooled".to_string(),
            targets: cnt,
            verified: pooled_verified,
            mean_trials: mean_t,
            expected_trials: exp_t,
            ratio: mean_t / exp_t,
            z_score: z,
        });
    }

    let ds: Vec<f64> = pooled_delta_rows.iter().map(|r| r.delta).collect();
    let pooled_means: Vec<f64> = pooled_delta_rows.iter().map(|r| r.mean_trials).collect();
    let scalar_means: Vec<f64> = fixed_delta_rows
        .iter()
        .filter(|r| r.oracle_type == "scalar_interval")
        .map(|r| r.mean_trials)
        .collect();
    let coord_means: Vec<f64> = fixed_delta_rows
        .iter()
        .filter(|r| r.oracle_type == "coord_x_prefix")
        .map(|r| r.mean_trials)
        .collect();

    let ols_trials_vs_delta = ols_log_log(&ds, &pooled_means);
    let ols_scalar_trials_vs_delta = ols_log_log(&ds, &scalar_means);
    let ols_coord_trials_vs_delta = ols_log_log(&ds, &coord_means);
    let max_abs_z_pooled = pooled_delta_rows
        .iter()
        .map(|r| r.z_score.abs())
        .fold(0.0f64, f64::max);
    let max_abs_z_by_type = fixed_delta_rows
        .iter()
        .map(|r| r.z_score.abs())
        .fold(0.0f64, f64::max);

    // Shrinking coordinate subset delta_N = N^{-0.25} -> O(N^{0.25}) sub-rho worst-case solver.
    let mut subrho_rows = Vec::new();
    let mut total_subrho_targets = 0usize;
    let mut total_subrho_verified = 0usize;
    for curve in &curves {
        let delta_n = (curve.n as f64).powf(-0.25);
        let mut trials_sum = 0.0f64;
        let mut ver = 0usize;
        for idx in 0..subrho_targets_per_curve {
            let k_true = match idx {
                0 => 1,
                1 => curve.n - 1,
                2 => curve.n / 2,
                _ => rng_st.gen_in(2, curve.n - 1),
            };
            let q = curve.scalar_mul(curve.g, k_true);
            let oracle = SealedDeltaOracle {
                curve,
                secret_k: k_true,
                kind: OracleKind::CoordXPrefix,
                delta: delta_n,
            };
            let (k_rec, ok, tr) = random_self_reduce_solve(curve, q, &oracle, &mut rng_sb);
            assert!(ok && k_rec == k_true, "Panel 1 sub-rho unblinding failed");
            ver += 1;
            trials_sum += tr as f64;
        }
        total_subrho_targets += subrho_targets_per_curve;
        total_subrho_verified += ver;
        let mean_t = trials_sum / (subrho_targets_per_curve as f64);
        let exp_t = 1.0 / delta_n;
        let theo_rho = (std::f64::consts::PI * (curve.n as f64) / 4.0).sqrt();
        subrho_rows.push(Panel1SubRhoRow {
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            delta_n,
            targets: subrho_targets_per_curve,
            verified: ver,
            mean_trials: mean_t,
            expected_trials_n025: exp_t,
            ratio: mean_t / exp_t,
            theoretical_rho_steps: theo_rho,
            speedup_vs_rho: theo_rho / mean_t,
        });
    }

    let ns_sub: Vec<f64> = subrho_rows.iter().map(|r| r.n as f64).collect();
    let ts_sub: Vec<f64> = subrho_rows.iter().map(|r| r.mean_trials).collect();
    let ols_subrho_trials_vs_n = ols_log_log(&ns_sub, &ts_sub);

    Panel1Output {
        fixed_delta_rows,
        pooled_delta_rows,
        subrho_rows,
        total_fixed_targets,
        total_fixed_verified,
        ols_trials_vs_delta,
        ols_scalar_trials_vs_delta,
        ols_coord_trials_vs_delta,
        max_abs_z_pooled,
        max_abs_z_by_type,
        total_subrho_targets,
        total_subrho_verified,
        ols_subrho_trials_vs_n,
    }
}

// ============================================================================
// 8. Panel 2: Easy-Target Coordinate Subset Uniformity Audit (16 Curves, 8 Subsets)
// ============================================================================

pub const PANEL2_CLASS_NAMES: [&str; 8] = [
    "small_x",
    "small_y",
    "smooth_x",
    "low_hw_x",
    "square_x",
    "s3_near_G",
    "small_slope",
    "uniform_cold",
];

fn is_b_smooth(mut x: u64, smooth_bound: u64) -> bool {
    if x < 2 {
        return false;
    }
    for pr in [2u64, 3, 5, 7, 11, 13, 17, 19] {
        if pr > smooth_bound {
            break;
        }
        while x.is_multiple_of(pr) {
            x /= pr;
        }
    }
    x == 1
}

fn generate_b_smooth_up_to(limit: u64, smooth_bound: u64) -> Vec<u64> {
    let primes: Vec<u64> = [2u64, 3, 5, 7, 11, 13, 17, 19]
        .into_iter()
        .filter(|&pr| pr <= smooth_bound)
        .collect();
    let mut vals = vec![1u64];
    for pr in primes {
        let mut next_vals = Vec::new();
        for &v in &vals {
            let mut cur = v;
            while cur < limit {
                next_vals.push(cur);
                match cur.checked_mul(pr) {
                    Some(prod) if prod < limit => cur = prod,
                    _ => break,
                }
            }
        }
        vals = next_vals;
    }
    vals.retain(|&v| v >= 2);
    vals.sort_unstable();
    vals
}

fn select_class_targets(
    curve: &Curve,
    class_name: &str,
    count: usize,
    smooth_bound: u64,
    rng: &mut SplitMix64,
) -> Vec<Point> {
    let p = curve.p;
    let gx = curve.g.x;
    let mut pts = Vec::with_capacity(count);
    let mut seen_x: HashSet<u64> = HashSet::new();
    seen_x.insert(gx);

    match class_name {
        "small_x" => {
            for x in 1..p {
                if seen_x.contains(&x) {
                    continue;
                }
                if let Some(pt) = curve.point_from_x(x) {
                    if pt.y != 0 {
                        seen_x.insert(x);
                        pts.push(pt);
                        if pts.len() == count {
                            break;
                        }
                    }
                }
            }
        }
        "small_y" => {
            for y in 1..p {
                let y2 = mod_mul(y, y, p);
                let c0 = mod_sub(curve.b, y2, p);
                let roots = cubic_roots_mod_p(0, curve.a, c0, p);
                for x in roots {
                    if seen_x.contains(&x) {
                        continue;
                    }
                    let pt = Point::new(x, y);
                    debug_assert!(curve.is_on_curve(pt));
                    seen_x.insert(x);
                    pts.push(pt);
                    if pts.len() == count {
                        break;
                    }
                }
                if pts.len() == count {
                    break;
                }
            }
        }
        "smooth_x" => {
            let smooths = generate_b_smooth_up_to(p, smooth_bound);
            let valid: Vec<u64> = smooths
                .into_iter()
                .filter(|&x| !seen_x.contains(&x) && x >= 16 && curve.point_from_x(x).is_some())
                .collect();
            let step = (valid.len() / count).max(1);
            for i in 0..count {
                let idx = (i * step + (rng.gen_range(step as u64) as usize)).min(valid.len() - 1);
                let mut pick = idx;
                while seen_x.contains(&valid[pick]) {
                    pick = (pick + 1) % valid.len();
                }
                let x = valid[pick];
                debug_assert!(is_b_smooth(x, smooth_bound));
                let pt = curve.point_from_x(x).unwrap();
                seen_x.insert(x);
                pts.push(pt);
            }
        }
        "low_hw_x" => {
            let max_bits = 64 - p.leading_zeros();
            // Weight 1: powers of two
            for b1 in 0..max_bits {
                let x = 1u64 << b1;
                if x < p && !seen_x.contains(&x) {
                    if let Some(pt) = curve.point_from_x(x) {
                        if pt.y != 0 {
                            seen_x.insert(x);
                            pts.push(pt);
                            if pts.len() == count {
                                break;
                            }
                        }
                    }
                }
            }
            // Weight 2: 2^b1 + 2^b2
            if pts.len() < count {
                'outer2: for b1 in 1..max_bits {
                    for b2 in 0..b1 {
                        let x = (1u64 << b1) | (1u64 << b2);
                        if x < p && !seen_x.contains(&x) {
                            if let Some(pt) = curve.point_from_x(x) {
                                if pt.y != 0 {
                                    seen_x.insert(x);
                                    pts.push(pt);
                                    if pts.len() == count {
                                        break 'outer2;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        "square_x" => {
            let max_t = (p as f64).sqrt().floor() as u64;
            let mut valid_sq = Vec::new();
            for t in 4..=max_t {
                let x = t * t;
                if x < p && !seen_x.contains(&x) && curve.point_from_x(x).is_some() {
                    valid_sq.push(x);
                }
            }
            let step = (valid_sq.len() / count).max(1);
            for i in 0..count {
                let idx = (i * step + (rng.gen_range(step as u64) as usize)).min(valid_sq.len() - 1);
                let mut pick = idx;
                while seen_x.contains(&valid_sq[pick]) {
                    pick = (pick + 1) % valid_sq.len();
                }
                let x = valid_sq[pick];
                let pt = curve.point_from_x(x).unwrap();
                seen_x.insert(x);
                pts.push(pt);
            }
        }
        "s3_near_G" => {
            for d in 1..p {
                for cand in [mod_add(gx, d, p), mod_sub(gx, d, p)] {
                    if cand == 0 || seen_x.contains(&cand) {
                        continue;
                    }
                    if let Some(pt) = curve.point_from_x(cand) {
                        if pt.y != 0 {
                            seen_x.insert(cand);
                            pts.push(pt);
                            if pts.len() == count {
                                break;
                            }
                        }
                    }
                }
                if pts.len() == count {
                    break;
                }
            }
        }
        "small_slope" => {
            // y / x = m mod p => y = m x => x^3 - m^2 x^2 + a x + b = 0 mod p
            for m in 1..p {
                let m2 = mod_mul(m, m, p);
                let c2 = mod_neg(m2, p);
                let roots = cubic_roots_mod_p(c2, curve.a, curve.b, p);
                for x in roots {
                    if x == 0 || seen_x.contains(&x) {
                        continue;
                    }
                    let y = mod_mul(m, x, p);
                    if y == 0 {
                        continue;
                    }
                    let pt = Point::new(x, y);
                    debug_assert!(curve.is_on_curve(pt));
                    debug_assert_eq!(mod_mul(pt.y, mod_inv(pt.x, p).unwrap(), p), m);
                    seen_x.insert(x);
                    pts.push(pt);
                    if pts.len() == count {
                        break;
                    }
                }
                if pts.len() == count {
                    break;
                }
            }
        }
        "uniform_cold" => {
            while pts.len() < count {
                let k = rng.gen_in(2, curve.n - 1);
                let pt = curve.scalar_mul(curve.g, k);
                if !pt.inf && !seen_x.contains(&pt.x) {
                    seen_x.insert(pt.x);
                    pts.push(pt);
                }
            }
        }
        _ => panic!("unknown Panel 2 class: {class_name}"),
    }
    assert_eq!(pts.len(), count, "failed to collect {count} targets for {class_name}");
    pts
}

/// Build exact factor base `B_x = { P in E(F_p)\{O} : x(P) < b_bound }`.
fn build_factor_base(curve: &Curve, b_bound: u64) -> Vec<Point> {
    let mut fb = Vec::with_capacity(b_bound as usize + 16);
    for x in 0..b_bound.min(curve.p) {
        if let Some(pt) = curve.point_from_x(x) {
            fb.push(pt);
            if pt.y != 0 {
                fb.push(curve.neg(pt));
            }
        }
    }
    fb
}

/// Exact unordered `m = 2` Semaev relation count `{P1, P2} subset B_x` with `P1 + P2 == Q`,
/// verifying `S_3(x(P1), x(P2), x(Q)) == 0 mod p` on 100% of hits.
fn count_semaev_m2_hits(curve: &Curve, q: Point, fb: &[Point], b_bound: u64) -> (u64, u64) {
    let mut ordered_offdiag = 0u64;
    let mut diag = 0u64;
    let mut s3_checked = 0u64;
    for &p1 in fb {
        let p2 = curve.sub(q, p1);
        if !p2.inf && p2.x < b_bound {
            if p1 == p2 {
                diag += 1;
            } else {
                ordered_offdiag += 1;
            }
            let s3_val = curve.semaev_s3(p1.x, p2.x, q.x);
            assert_eq!(s3_val, 0, "Semaev S_3 identity failed on valid hit");
            s3_checked += 1;
        }
    }
    debug_assert_eq!(ordered_offdiag % 2, 0);
    let unordered = diag + ordered_offdiag / 2;
    (unordered, s3_checked)
}

#[derive(Clone, Debug)]
pub struct Panel2ClassSummary {
    pub class_name: String,
    pub solves: usize,
    pub verified: usize,
    pub mean_rho_norm_theo: f64,
    pub mean_rho_ratio_to_grand: f64,
    pub rho_z_vs_uniform: f64,
    pub rho_z_vs_grand: f64,
    pub total_s3_hits: u64,
    pub expected_s3_hits: f64,
    pub s3_hit_ratio: f64,
    pub s3_z_score: f64,
    pub total_restarts: u32,
}

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub fb_bound: u64,
    pub fb_size: usize,
    pub mean_rho_steps: f64,
    pub expected_rho_steps: f64,
    pub total_s3_hits: u64,
    pub expected_s3_hits: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub class_summaries: Vec<Panel2ClassSummary>,
    pub curve_rows: Vec<Panel2CurveRow>,
    pub total_curves: usize,
    pub total_solves: usize,
    pub total_verified: usize,
    pub total_s3_verified_checks: u64,
    pub grand_mean_rho_norm_theo: f64,
    pub min_class_rho_ratio: f64,
    pub max_class_rho_ratio: f64,
    pub max_abs_rho_z_vs_grand: f64,
    pub max_abs_rho_z_vs_uniform: f64,
    pub min_class_s3_ratio: f64,
    pub max_class_s3_ratio: f64,
    pub max_abs_s3_z: f64,
    pub ols_rho_steps_vs_n: OlsResult,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    curve_bits: &[u32],
    targets_per_class: usize,
    walk_width: usize,
    semaev_b_sqrt_mult: f64,
    smooth_bound: u64,
    seed_curves: u64,
    seed_targets: u64,
    seed_walks: u64,
) -> Panel2Output {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_w = SplitMix64::new(seed_walks);

    let mut used_primes = HashSet::new();
    let curves: Vec<Curve> = curve_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_c, &mut used_primes))
        .collect();

    let mut per_class_norm: Vec<Vec<f64>> = vec![Vec::new(); 8];
    let mut per_class_verified: Vec<usize> = vec![0; 8];
    let mut per_class_restarts: Vec<u32> = vec![0; 8];
    let mut per_class_s3_obs: Vec<u64> = vec![0; 8];
    let mut per_class_s3_exp: Vec<f64> = vec![0.0; 8];

    let mut total_s3_verified_checks = 0u64;
    let mut curve_rows = Vec::with_capacity(curves.len());

    for curve in &curves {
        let b_bound = (semaev_b_sqrt_mult * (curve.p as f64).sqrt()).floor() as u64;
        let fb = build_factor_base(curve, b_bound);
        let fb_sz = fb.len() as f64;
        // Exact average unordered pair count per non-identity point Q: |B_x|^2 / (2*(N - 1)).
        let exp_hits_per_target = (fb_sz * fb_sz) / (2.0 * ((curve.n - 1) as f64));
        let theo_rho = (std::f64::consts::PI * (curve.n as f64) / 4.0).sqrt();

        let mut curve_rho_sum = 0.0f64;
        let mut curve_rho_cnt = 0usize;
        let mut curve_s3_obs = 0u64;
        let mut curve_s3_exp = 0.0f64;

        for (ci, &cname) in PANEL2_CLASS_NAMES.iter().enumerate() {
            let targets = select_class_targets(curve, cname, targets_per_class, smooth_bound, &mut rng_t);
            for q in targets {
                let res = pollard_rho_w16_neg(curve, q, walk_width, &mut rng_w);
                assert!(res.verified, "Panel 2 Pollard rho failed verification");
                let norm = (res.steps as f64) / theo_rho;
                per_class_norm[ci].push(norm);
                per_class_verified[ci] += 1;
                per_class_restarts[ci] += res.restarts;
                curve_rho_sum += res.steps as f64;
                curve_rho_cnt += 1;

                let (hits, checked) = count_semaev_m2_hits(curve, q, &fb, b_bound);
                per_class_s3_obs[ci] += hits;
                per_class_s3_exp[ci] += exp_hits_per_target;
                total_s3_verified_checks += checked;
                curve_s3_obs += hits;
                curve_s3_exp += exp_hits_per_target;
            }
        }

        curve_rows.push(Panel2CurveRow {
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            fb_bound: b_bound,
            fb_size: fb.len(),
            mean_rho_steps: curve_rho_sum / (curve_rho_cnt as f64),
            expected_rho_steps: theo_rho,
            total_s3_hits: curve_s3_obs,
            expected_s3_hits: curve_s3_exp,
        });
    }

    let all_norms: Vec<f64> = per_class_norm.iter().flat_map(|v| v.iter().copied()).collect();
    let (grand_mean, grand_var) = mean_and_var(&all_norms);
    let (unif_mean, unif_var) = mean_and_var(&per_class_norm[7]);
    let unif_n = per_class_norm[7].len();

    let mut class_summaries = Vec::with_capacity(8);
    for (ci, &cname) in PANEL2_CLASS_NAMES.iter().enumerate() {
        let (cm, cv) = mean_and_var(&per_class_norm[ci]);
        let cn = per_class_norm[ci].len();
        let ratio_grand = cm / grand_mean;
        let z_grand = (cm - grand_mean) / (grand_var / (cn as f64)).sqrt();
        let z_unif = if ci == 7 {
            0.0
        } else {
            welch_z(cm, cv, cn, unif_mean, unif_var, unif_n)
        };
        let s3_obs = per_class_s3_obs[ci];
        let s3_exp = per_class_s3_exp[ci];
        let s3_ratio = (s3_obs as f64) / s3_exp;
        let s3_z = ((s3_obs as f64) - s3_exp) / s3_exp.sqrt();
        class_summaries.push(Panel2ClassSummary {
            class_name: cname.to_string(),
            solves: cn,
            verified: per_class_verified[ci],
            mean_rho_norm_theo: cm,
            mean_rho_ratio_to_grand: ratio_grand,
            rho_z_vs_uniform: z_unif,
            rho_z_vs_grand: z_grand,
            total_s3_hits: s3_obs,
            expected_s3_hits: s3_exp,
            s3_hit_ratio: s3_ratio,
            s3_z_score: s3_z,
            total_restarts: per_class_restarts[ci],
        });
    }

    let total_solves: usize = class_summaries.iter().map(|c| c.solves).sum();
    let total_verified: usize = class_summaries.iter().map(|c| c.verified).sum();
    let min_class_rho_ratio = class_summaries
        .iter()
        .map(|c| c.mean_rho_ratio_to_grand)
        .fold(f64::INFINITY, f64::min);
    let max_class_rho_ratio = class_summaries
        .iter()
        .map(|c| c.mean_rho_ratio_to_grand)
        .fold(0.0f64, f64::max);
    let max_abs_rho_z_vs_grand = class_summaries
        .iter()
        .map(|c| c.rho_z_vs_grand.abs())
        .fold(0.0f64, f64::max);
    let max_abs_rho_z_vs_uniform = class_summaries
        .iter()
        .map(|c| c.rho_z_vs_uniform.abs())
        .fold(0.0f64, f64::max);
    let min_class_s3_ratio = class_summaries
        .iter()
        .map(|c| c.s3_hit_ratio)
        .fold(f64::INFINITY, f64::min);
    let max_class_s3_ratio = class_summaries
        .iter()
        .map(|c| c.s3_hit_ratio)
        .fold(0.0f64, f64::max);
    let max_abs_s3_z = class_summaries
        .iter()
        .map(|c| c.s3_z_score.abs())
        .fold(0.0f64, f64::max);

    let ns: Vec<f64> = curve_rows.iter().map(|r| r.n as f64).collect();
    let rhos: Vec<f64> = curve_rows.iter().map(|r| r.mean_rho_steps).collect();
    let ols_rho_steps_vs_n = ols_log_log(&ns, &rhos);

    Panel2Output {
        class_summaries,
        curve_rows,
        total_curves: curves.len(),
        total_solves,
        total_verified,
        total_s3_verified_checks,
        grand_mean_rho_norm_theo: grand_mean,
        min_class_rho_ratio,
        max_class_rho_ratio,
        max_abs_rho_z_vs_grand,
        max_abs_rho_z_vs_uniform,
        min_class_s3_ratio,
        max_class_s3_ratio,
        max_abs_s3_z,
        ols_rho_steps_vs_n,
    }
}

// ============================================================================
// 9. Panel 3: Live Schnorr 2-Transcript Extraction vs HVZK Indistinguishability
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct SchnorrTranscript {
    pub r_pt: Point,
    pub c: u64,
    pub z: u64,
}

pub fn schnorr_verify(curve: &Curve, q: Point, tr: SchnorrTranscript) -> bool {
    if tr.r_pt.inf {
        return false;
    }
    let lhs = curve.scalar_mul(curve.g, tr.z);
    let rhs = curve.add(tr.r_pt, curve.scalar_mul(q, tr.c));
    lhs == rhs
}

pub fn schnorr_prove_real(curve: &Curve, k: u64, rng: &mut SplitMix64) -> SchnorrTranscript {
    let r = rng.gen_in(1, curve.n);
    let c = rng.gen_range(curve.n);
    let r_pt = curve.scalar_mul(curve.g, r);
    let z = mod_add(r, mod_mul(c, k, curve.n), curve.n);
    SchnorrTranscript { r_pt, c, z }
}

/// Zero-knowledge HVZK simulator: takes ONLY `(curve, q, rng)` — zero access to secret `k`.
pub fn schnorr_simulate_hvzk(curve: &Curve, q: Point, rng: &mut SplitMix64) -> SchnorrTranscript {
    loop {
        let c = rng.gen_range(curve.n);
        let z = rng.gen_range(curve.n);
        let zg = curve.scalar_mul(curve.g, z);
        let cq = curve.scalar_mul(q, c);
        let r_pt = curve.sub(zg, cq);
        if !r_pt.inf {
            return SchnorrTranscript { r_pt, c, z };
        }
    }
}

/// Exact O(1) 2-transcript special-soundness extractor: `k = (z1 - z2) * (c1 - c2)^{-1} mod N`.
pub fn schnorr_extract_special_soundness(
    curve: &Curve,
    tr1: SchnorrTranscript,
    tr2: SchnorrTranscript,
) -> Option<u64> {
    if tr1.r_pt != tr2.r_pt || tr1.c == tr2.c {
        return None;
    }
    let n = curve.n;
    let dz = mod_sub(tr1.z, tr2.z, n);
    let dc = mod_sub(tr1.c, tr2.c, n);
    let dc_inv = mod_inv(dc, n)?;
    Some(mod_mul(dz, dc_inv, n))
}

#[derive(Clone, Debug)]
pub struct Panel3ACurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub extract_targets: usize,
    pub extract_verified: usize,
    pub extract_scalar_ops: f64,
    pub rho_targets: usize,
    pub rho_verified: usize,
    pub rho_mean_steps: f64,
    pub speedup_vs_rho: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3BDistinguisherRow {
    pub stat_name: String,
    pub real_mean: f64,
    pub sim_mean: f64,
    pub diff: f64,
    pub z_score: f64,
    pub auc: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Output {
    pub curve_rows: Vec<Panel3ACurveRow>,
    pub total_curves: usize,
    pub total_extract_targets: usize,
    pub total_extract_verified: usize,
    pub total_rho_targets: usize,
    pub total_rho_verified: usize,
    pub ols_rho_steps_vs_n: OlsResult,
    pub speedup_at_max_bits: f64,
    pub max_bits: u32,
    pub total_real_transcripts: usize,
    pub total_real_verified: usize,
    pub total_sim_transcripts: usize,
    pub total_sim_verified: usize,
    pub distinguishers: Vec<Panel3BDistinguisherRow>,
    pub max_abs_hvzk_z: f64,
    pub max_abs_auc_dev: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    curve_bits: &[u32],
    extract_per_curve: usize,
    rho_per_curve: usize,
    transcripts_per_curve: usize,
    walk_width: usize,
    seed_curves: u64,
    seed_targets: u64,
    seed_forking: u64,
    seed_rho: u64,
    seed_real: u64,
    seed_sim: u64,
) -> Panel3Output {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_f = SplitMix64::new(seed_forking);
    let mut rng_r = SplitMix64::new(seed_rho);
    let mut rng_real = SplitMix64::new(seed_real);
    let mut rng_sim = SplitMix64::new(seed_sim);

    let mut used_primes = HashSet::new();
    let curves: Vec<Curve> = curve_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_c, &mut used_primes))
        .collect();

    let mut curve_rows = Vec::with_capacity(curves.len());
    let mut total_extract_targets = 0usize;
    let mut total_extract_verified = 0usize;
    let mut total_rho_targets = 0usize;
    let mut total_rho_verified = 0usize;

    let total_t = curves.len() * transcripts_per_curve;
    let mut real_feats: [Vec<f64>; 7] = std::array::from_fn(|_| Vec::with_capacity(total_t));
    let mut sim_feats: [Vec<f64>; 7] = std::array::from_fn(|_| Vec::with_capacity(total_t));
    let mut total_real_verified = 0usize;
    let mut total_sim_verified = 0usize;

    for curve in &curves {
        let n = curve.n;
        let p = curve.p;
        let p_f = p as f64;
        let n_f = n as f64;

        // Control 3A: 2-transcript special-soundness extraction
        let mut ext_ok = 0usize;
        for _ in 0..extract_per_curve {
            let k_true = rng_t.gen_in(2, n - 1);
            let q = curve.scalar_mul(curve.g, k_true);
            let r = rng_f.gen_in(1, n);
            let r_pt = curve.scalar_mul(curve.g, r);
            let c1 = rng_f.gen_range(n);
            let mut c2 = rng_f.gen_range(n);
            while c2 == c1 {
                c2 = rng_f.gen_range(n);
            }
            let z1 = mod_add(r, mod_mul(c1, k_true, n), n);
            let z2 = mod_add(r, mod_mul(c2, k_true, n), n);
            let tr1 = SchnorrTranscript { r_pt, c: c1, z: z1 };
            let tr2 = SchnorrTranscript { r_pt, c: c2, z: z2 };
            assert!(schnorr_verify(curve, q, tr1));
            assert!(schnorr_verify(curve, q, tr2));
            let k_rec = schnorr_extract_special_soundness(curve, tr1, tr2)
                .expect("valid forked transcripts must extract");
            assert_eq!(k_rec, k_true);
            assert_eq!(curve.scalar_mul(curve.g, k_rec), q);
            ext_ok += 1;
        }
        total_extract_targets += extract_per_curve;
        total_extract_verified += ext_ok;

        // Matched live cold W=16 <-1>-quotient Pollard rho across 16..32b
        let mut rho_steps_sum = 0.0f64;
        let mut rho_ok = 0usize;
        for _ in 0..rho_per_curve {
            let k_true = rng_t.gen_in(2, n - 1);
            let q = curve.scalar_mul(curve.g, k_true);
            let res = pollard_rho_w16_neg(curve, q, walk_width, &mut rng_r);
            assert!(res.verified && res.k_rec == k_true);
            rho_ok += 1;
            rho_steps_sum += res.steps as f64;
        }
        total_rho_targets += rho_per_curve;
        total_rho_verified += rho_ok;
        let rho_mean = rho_steps_sum / (rho_per_curve as f64);
        // 1 extraction call (O(1) scalar arithmetic, 0 EC search steps; 1 EC check).
        let extract_ops = 1.0f64;

        curve_rows.push(Panel3ACurveRow {
            bits: curve.bits,
            p,
            n,
            extract_targets: extract_per_curve,
            extract_verified: ext_ok,
            extract_scalar_ops: extract_ops,
            rho_targets: rho_per_curve,
            rho_verified: rho_ok,
            rho_mean_steps: rho_mean,
            speedup_vs_rho: rho_mean / extract_ops,
        });

        // Panel 3B: Real vs Zero-Knowledge Simulated HVZK Transcripts
        let k_hvzk = rng_t.gen_in(2, n - 1);
        let q_hvzk = curve.scalar_mul(curve.g, k_hvzk);
        let half_p = p >> 1;

        for _ in 0..transcripts_per_curve {
            let tr_real = schnorr_prove_real(curve, k_hvzk, &mut rng_real);
            assert!(schnorr_verify(curve, q_hvzk, tr_real));
            total_real_verified += 1;

            let ux = (tr_real.r_pt.x as f64) / p_f;
            let uz = (tr_real.z as f64) / n_f;
            real_feats[0].push(ux);
            real_feats[1].push((ux - 0.5) * (ux - 0.5));
            real_feats[2].push((tr_real.r_pt.x & 1) as f64);
            real_feats[3].push(if tr_real.r_pt.x > half_p { 1.0 } else { 0.0 });
            real_feats[4].push(f64::from(legendre_symbol(tr_real.r_pt.x, p)));
            real_feats[5].push(uz);
            real_feats[6].push((ux - 0.5) * (uz - 0.5));

            let tr_sim = schnorr_simulate_hvzk(curve, q_hvzk, &mut rng_sim);
            assert!(schnorr_verify(curve, q_hvzk, tr_sim));
            total_sim_verified += 1;

            let sx = (tr_sim.r_pt.x as f64) / p_f;
            let sz = (tr_sim.z as f64) / n_f;
            sim_feats[0].push(sx);
            sim_feats[1].push((sx - 0.5) * (sx - 0.5));
            sim_feats[2].push((tr_sim.r_pt.x & 1) as f64);
            sim_feats[3].push(if tr_sim.r_pt.x > half_p { 1.0 } else { 0.0 });
            sim_feats[4].push(f64::from(legendre_symbol(tr_sim.r_pt.x, p)));
            sim_feats[5].push(sz);
            sim_feats[6].push((sx - 0.5) * (sz - 0.5));
        }
    }

    let ns: Vec<f64> = curve_rows.iter().map(|r| r.n as f64).collect();
    let rhos: Vec<f64> = curve_rows.iter().map(|r| r.rho_mean_steps).collect();
    let ols_rho_steps_vs_n = ols_log_log(&ns, &rhos);
    let max_row = curve_rows.iter().max_by_key(|r| r.n).unwrap();

    let stat_names = [
        "xR_norm_mean",
        "xR_norm_var",
        "xR_lsb",
        "xR_msb",
        "xR_legendre",
        "z_uniformity",
        "xR_z_corr",
    ];
    let mut distinguishers = Vec::with_capacity(7);
    for (i, &name) in stat_names.iter().enumerate() {
        let (rm, rv) = mean_and_var(&real_feats[i]);
        let (sm, sv) = mean_and_var(&sim_feats[i]);
        let z = welch_z(rm, rv, real_feats[i].len(), sm, sv, sim_feats[i].len());
        let auc = mann_whitney_auc(&real_feats[i], &sim_feats[i]);
        distinguishers.push(Panel3BDistinguisherRow {
            stat_name: name.to_string(),
            real_mean: rm,
            sim_mean: sm,
            diff: rm - sm,
            z_score: z,
            auc,
        });
    }

    let max_abs_hvzk_z = distinguishers
        .iter()
        .map(|d| d.z_score.abs())
        .fold(0.0f64, f64::max);
    let max_abs_auc_dev = distinguishers
        .iter()
        .map(|d| (d.auc - 0.5).abs())
        .fold(0.0f64, f64::max);

    Panel3Output {
        max_bits: max_row.bits,
        speedup_at_max_bits: max_row.speedup_vs_rho,
        total_curves: curves.len(),
        curve_rows,
        total_extract_targets,
        total_extract_verified,
        total_rho_targets,
        total_rho_verified,
        ols_rho_steps_vs_n,
        total_real_transcripts: total_t,
        total_real_verified,
        total_sim_transcripts: total_t,
        total_sim_verified,
        distinguishers,
        max_abs_hvzk_z,
        max_abs_auc_dev,
    }
}

// ============================================================================
// 10. Comprehensive Zero-Dep Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_modular_arithmetic_and_primality() {
        assert!(is_prime_u64(13));
        assert!(is_prime_u64(1_000_000_007));
        assert!(is_prime_u64(4_294_967_291));
        assert!(!is_prime_u64(561)); // Carmichael
        assert!(!is_prime_u64(341_550_071_728_321));
        for &p in &[101u64, 65_537, 1_000_003] {
            for a in 1..20 {
                let inv = mod_inv(a, p).unwrap();
                assert_eq!(mod_mul(a, inv, p), 1);
            }
            for x in 1..20 {
                let sq = mod_mul(x, x, p);
                let rt = mod_sqrt(sq, p).unwrap();
                assert_eq!(mod_mul(rt, rt, p), sq);
            }
        }
    }

    #[test]
    fn test_cubic_roots_mod_p() {
        let p = 10_007u64;
        // (x - 5)(x - 123)(x - 9999) = x^3 - 10127 x^2 + ...
        let r1 = 5u64;
        let r2 = 123u64;
        let r3 = 9999u64;
        let s1 = mod_add(mod_add(r1, r2, p), r3, p);
        let s2 = mod_add(
            mod_add(mod_mul(r1, r2, p), mod_mul(r1, r3, p), p),
            mod_mul(r2, r3, p),
            p,
        );
        let s3 = mod_mul(mod_mul(r1, r2, p), r3, p);
        let roots = cubic_roots_mod_p(mod_neg(s1, p), s2, mod_neg(s3, p), p);
        assert_eq!(roots, vec![5, 123, 9999]);
    }

    #[test]
    fn test_curve_group_law_and_semaev_s3() {
        let mut rng = SplitMix64::new(42);
        let mut used = HashSet::new();
        let curve = generate_prime_order_curve(16, &mut rng, &mut used);
        assert!(is_prime_u64(curve.p));
        assert!(is_prime_u64(curve.n));
        assert_ne!(curve.p, curve.n);
        assert!(curve.is_on_curve(curve.g));
        assert!(curve.scalar_mul(curve.g, curve.n).inf);

        let p1 = curve.scalar_mul(curve.g, 17);
        let p2 = curve.scalar_mul(curve.g, 29);
        let q = curve.add(p1, p2);
        assert_eq!(q, curve.scalar_mul(curve.g, 46));
        assert_eq!(curve.semaev_s3(p1.x, p2.x, q.x), 0);
    }

    #[test]
    fn test_random_self_reducibility_and_unblinding() {
        let mut rng = SplitMix64::new(777);
        let mut used = HashSet::new();
        let curve = generate_prime_order_curve(18, &mut rng, &mut used);
        for &k in &[1u64, curve.n - 1, curve.n / 2, 12345 % curve.n] {
            let q = curve.scalar_mul(curve.g, k);
            for kind in [OracleKind::ScalarInterval, OracleKind::CoordXPrefix] {
                let oracle = SealedDeltaOracle {
                    curve: &curve,
                    secret_k: k,
                    kind,
                    delta: 0.25,
                };
                let (k_rec, ok, trials) = random_self_reduce_solve(&curve, q, &oracle, &mut rng);
                assert!(ok);
                assert_eq!(k_rec, k);
                assert!(trials >= 1);
            }
        }
    }

    #[test]
    fn test_pollard_rho_w16_neg_and_schnorr_hvzk() {
        let mut rng = SplitMix64::new(999);
        let mut used = HashSet::new();
        let curve = generate_prime_order_curve(16, &mut rng, &mut used);
        let k = rng.gen_in(2, curve.n - 1);
        let q = curve.scalar_mul(curve.g, k);

        let rho = pollard_rho_w16_neg(&curve, q, 16, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, k);

        // Schnorr 2-transcript special-soundness extraction
        let r = rng.gen_in(1, curve.n);
        let r_pt = curve.scalar_mul(curve.g, r);
        let c1 = 11u64;
        let c2 = 29u64;
        let tr1 = SchnorrTranscript {
            r_pt,
            c: c1,
            z: mod_add(r, mod_mul(c1, k, curve.n), curve.n),
        };
        let tr2 = SchnorrTranscript {
            r_pt,
            c: c2,
            z: mod_add(r, mod_mul(c2, k, curve.n), curve.n),
        };
        assert!(schnorr_verify(&curve, q, tr1));
        assert!(schnorr_verify(&curve, q, tr2));
        assert_eq!(schnorr_extract_special_soundness(&curve, tr1, tr2), Some(k));

        // Zero-knowledge simulator transcripts verify identically
        for _ in 0..32 {
            let tr_s = schnorr_simulate_hvzk(&curve, q, &mut rng);
            assert!(schnorr_verify(&curve, q, tr_s));
        }
    }

    #[test]
    fn test_mann_whitney_auc_exact() {
        let a = vec![1.0, 2.0, 3.0];
        let b = vec![4.0, 5.0, 6.0];
        assert!((mann_whitney_auc(&b, &a) - 1.0).abs() < 1e-12);
        assert!((mann_whitney_auc(&a, &b) - 0.0).abs() < 1e-12);
        assert!((mann_whitney_auc(&a, &a) - 0.5).abs() < 1e-12);
    }
}
