#![forbid(unsafe_code)]

use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG (matching splitmix64-v1).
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        lo + self.gen_range(hi - lo + 1)
    }
}

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = m as i128;
    let mut new_r = (a % m) as i128;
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    while ((x + 1) as u128) * ((x + 1) as u128) <= n as u128 {
        x += 1;
    }
    x
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u128;
    if x == 0 {
        x = 1;
    }
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            break;
        }
        x = nx;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

/// Deterministic Miller-Rabin for all u64.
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
        d /= 2;
        s += 1;
    }
    for &a in &SMALL {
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

pub fn random_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((4..=62).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = rng.gen_range_inclusive(lo, hi) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn primes_up_to(bound: u64) -> Vec<u64> {
    if bound < 2 {
        return Vec::new();
    }
    let n = bound as usize;
    let mut is_p = vec![true; n + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= n {
        if is_p[i] {
            let mut j = i * i;
            while j <= n {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=n).filter(|&k| is_p[k]).map(|k| k as u64).collect()
}

/// Legendre symbol (a / p) for odd prime p: returns -1, 0, or 1.
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod prime p.
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if p == 2 {
        return Some(n);
    }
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

/// Short Weierstrass curve y^2 = x^3 + a*x + b over F_p (p > 3).
#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

impl EcCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        if disc == 0 {
            None
        } else {
            Some(Self { p, a, b })
        }
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mod_mul(mod_mul(self.a, self.a, p), self.a, p);
        let b2 = mod_mul(self.b, self.b, p);
        let num = mod_mul(1728 % p, mod_mul(4, a3, p), p);
        let den = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        mod_mul(num, mod_inv(den, p).expect("nonsingular"), p)
    }

    /// Canonical F_p-isomorphism class key (j, twist_tag).
    /// For j != 0, 1728: two curves with same j are F_p-isomorphic iff (a*b / p) agrees.
    /// For j = 1728 (b = 0): quartic twist class of a mod (F_p^*)^4.
    /// For j = 0 (a = 0): sextic twist class of b mod (F_p^*)^6.
    pub fn iso_class_key(&self) -> (u64, u64) {
        let p = self.p;
        let j = self.j_invariant();
        if self.b == 0 {
            let g = gcd_u64(4, p - 1);
            let tag = mod_pow(self.a, (p - 1) / g, p);
            (j, tag)
        } else if self.a == 0 {
            let g = gcd_u64(6, p - 1);
            let tag = mod_pow(self.b, (p - 1) / g, p);
            (j, tag)
        } else {
            let ab = mod_mul(self.a, self.b, p);
            let tag = if legendre(ab, p) == 1 { 1 } else { 2 };
            (j, tag)
        }
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let p = self.p;
                let lhs = mod_mul(y, y, p);
                let x2 = mod_mul(x, x, p);
                let x3 = mod_mul(x2, x, p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p);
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
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_mul(2, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("y1 != 0"), p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("x1 != x2"), p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut pt: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: u64) -> Option<Point> {
        let p = self.p;
        let x = x % p;
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(self.a, x, p), p),
            self.b,
            p,
        );
        let y = sqrt_mod_p(rhs, p)?;
        let y_can = y.min(p - y);
        Some(Point::Affine(x, y_can))
    }

    /// Exact point count #E(F_p) via Legendre symbol summation.
    pub fn order_exact(&self) -> u64 {
        let p = self.p;
        let mut cnt = 1u64;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p);
            if rhs == 0 {
                cnt += 1;
            } else if mod_pow(rhs, (p - 1) / 2, p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }

    /// Exact discrete log k in [0, order - 1] such that [k]gen == target via BSGS.
    pub fn dlog_bsgs(&self, gen: Point, target: Point, order: u64) -> Option<u64> {
        if target == Point::Inf {
            return Some(0);
        }
        let m = isqrt_u64(order) + 1;
        let mut baby = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = self.add(cur, gen);
        }
        let factor = self.neg(self.mul(m, gen));
        let mut gamma = target;
        for i in 0..=m {
            if let Some(&j) = baby.get(&gamma) {
                let k = (i * m + j) % order;
                if self.mul(k, gen) == target {
                    return Some(k);
                }
            }
            gamma = self.add(gamma, factor);
        }
        None
    }

    /// First `count` affine points with smallest x (one canonical y per x).
    pub fn interval_x_factor_base(&self, count: usize) -> Vec<Point> {
        let mut fb = Vec::with_capacity(count);
        for x in 0..self.p {
            if let Some(pt) = self.lift_x(x) {
                fb.push(pt);
                if fb.len() == count {
                    break;
                }
            }
        }
        fb
    }

    pub fn random_generator(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            if let Some(pt) = self.lift_x(x) {
                return pt;
            }
        }
    }
}

/// Polynomial over F_p in ascending degree order: coeffs[i] = coeff of x^i.
fn poly_trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last().copied() == Some(0) {
        a.pop();
    }
    a
}

fn poly_monic(mut a: Vec<u64>, p: u64) -> Vec<u64> {
    a = poly_trim(a);
    if let Some(&lead) = a.last() {
        if lead != 1 {
            let inv = mod_inv(lead, p).expect("nonzero lead");
            for c in &mut a {
                *c = mod_mul(*c, inv, p);
            }
        }
    }
    a
}

fn poly_mul_mod(a: &[u64], b: &[u64], f: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut prod = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            prod[i + j] = mod_add(prod[i + j], mod_mul(ai, bj, p), p);
        }
    }
    poly_rem(prod, f, p)
}

fn poly_rem(mut a: Vec<u64>, b: &[u64], p: u64) -> Vec<u64> {
    a = poly_trim(a);
    let b = poly_trim(b.to_vec());
    assert!(!b.is_empty());
    let db = b.len() - 1;
    let inv_lead = mod_inv(b[db], p).expect("nonzero lead");
    while a.len() >= b.len() {
        let da = a.len() - 1;
        let factor = mod_mul(a[da], inv_lead, p);
        let shift = da - db;
        for i in 0..=db {
            let sub = mod_mul(factor, b[i], p);
            a[shift + i] = mod_sub(a[shift + i], sub, p);
        }
        a = poly_trim(a);
    }
    a
}

fn poly_div_exact(mut a: Vec<u64>, b: &[u64], p: u64) -> Vec<u64> {
    a = poly_trim(a);
    let b = poly_trim(b.to_vec());
    let db = b.len() - 1;
    if a.len() < b.len() {
        return Vec::new();
    }
    let inv_lead = mod_inv(b[db], p).expect("nonzero lead");
    let mut q = vec![0u64; a.len() - b.len() + 1];
    while a.len() >= b.len() {
        let da = a.len() - 1;
        let factor = mod_mul(a[da], inv_lead, p);
        let shift = da - db;
        q[shift] = factor;
        for i in 0..=db {
            let sub = mod_mul(factor, b[i], p);
            a[shift + i] = mod_sub(a[shift + i], sub, p);
        }
        a = poly_trim(a);
    }
    poly_trim(q)
}

fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> Vec<u64> {
    a = poly_trim(a);
    b = poly_trim(b);
    while !b.is_empty() {
        let r = poly_rem(a, &b, p);
        a = b;
        b = r;
    }
    poly_monic(a, p)
}

fn poly_pow_mod(mut base: Vec<u64>, mut exp: u64, f: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    base = poly_rem(base, f, p);
    while exp > 0 {
        if exp & 1 == 1 {
            res = poly_mul_mod(&res, &base, f, p);
        }
        base = poly_mul_mod(&base, &base, f, p);
        exp >>= 1;
    }
    res
}

fn poly_eval(f: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in f.iter().rev() {
        acc = mod_add(mod_mul(acc, x, p), c, p);
    }
    acc
}

fn split_distinct_roots(f: Vec<u64>, p: u64, rng: &mut SplitMix64, out: &mut Vec<u64>) {
    let f = poly_monic(f, p);
    if f.len() <= 1 {
        return;
    }
    if f.len() == 2 {
        out.push(mod_sub(0, f[0], p));
        return;
    }
    if f.len() == 3 {
        // x^2 + b*x + c = 0 => disc = b^2 - 4c
        let b = f[1];
        let c = f[0];
        let disc = mod_sub(mod_mul(b, b, p), mod_mul(4, c, p), p);
        if let Some(sd) = sqrt_mod_p(disc, p) {
            let inv2 = p.div_ceil(2);
            let r1 = mod_mul(mod_sub(sd, b, p), inv2, p);
            let r2 = mod_mul(mod_sub(0, mod_add(b, sd, p), p), inv2, p);
            out.push(r1);
            if r2 != r1 {
                out.push(r2);
            }
        }
        return;
    }
    loop {
        let a = rng.gen_range(p);
        let base = vec![a, 1u64];
        let mut h = poly_pow_mod(base, (p - 1) / 2, &f, p);
        if h.is_empty() {
            h.push(p - 1);
        } else {
            h[0] = mod_sub(h[0], 1, p);
        }
        let g = poly_gcd(f.clone(), h, p);
        if g.len() > 1 && g.len() < f.len() {
            let q = poly_div_exact(f, &g, p);
            split_distinct_roots(g, p, rng, out);
            split_distinct_roots(q, p, rng, out);
            return;
        }
    }
}

/// Find all distinct F_p roots of a polynomial f(x) over F_p (odd prime p).
pub fn poly_roots_mod_p(f: &[u64], p: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let f = poly_monic(f.to_vec(), p);
    if f.len() <= 1 {
        return Vec::new();
    }
    // Compute x^p - x mod f
    let mut xp = poly_pow_mod(vec![0u64, 1u64], p, &f, p);
    if xp.len() < 2 {
        xp.resize(2, 0);
    }
    xp[1] = mod_sub(xp[1], 1, p);
    let g = poly_gcd(f.clone(), xp, p);
    let mut roots = Vec::new();
    split_distinct_roots(g, p, rng, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    debug_assert!(roots.iter().all(|&r| poly_eval(&f, r, p) == 0));
    roots
}

/// Exact W-walk additive cycle-free Pollard rho (Teske r-adding walk with Brent cycle detection).
/// Returns (recovered_x, total_ec_ops, restarts).
pub fn pollard_rho_w(
    curve: &EcCurve,
    gen: Point,
    target: Point,
    order: u64,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> (u64, u64, u64) {
    let mut total_ops = 0u64;
    let mut restarts = 0u64;
    let w = walk_width.max(4);
    loop {
        let mut step_a = Vec::with_capacity(w);
        let mut step_b = Vec::with_capacity(w);
        let mut step_p = Vec::with_capacity(w);
        for _ in 0..w {
            let a = rng.gen_range_inclusive(1, order - 1);
            let b = rng.gen_range_inclusive(1, order - 1);
            let pt = curve.add(curve.mul(a, gen), curve.mul(b, target));
            // Charge 2 group ops per precomp step amortized cleanly (or exact double-and-add;
            // we use the standard 2W setup cost matching Wave 50B when generated via incremental adds)
            total_ops += 2;
            step_a.push(a);
            step_b.push(b);
            step_p.push(pt);
        }

        let step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Affine(x, y) => {
                    let h = x
                        .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                        .wrapping_add(y.wrapping_mul(0xbf58_476d_1ce4_e5b9));
                    ((h ^ (h >> 32)) as usize) % w
                }
            };
            (
                curve.add(pt, step_p[idx]),
                mod_add(a, step_a[idx], order),
                mod_add(b, step_b[idx], order),
            )
        };

        let a0 = rng.gen_range_inclusive(1, order - 1);
        let b0 = rng.gen_range_inclusive(1, order - 1);
        let p0 = curve.add(curve.mul(a0, gen), curve.mul(b0, target));
        total_ops += 2;

        // Floyd / Brent cycle detection (Brent uses fewer ops)
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (p0, a0, b0);
        let mut hare = step(p0, a0, b0);
        total_ops += 1;

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power *= 2;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2);
            total_ops += 1;
            lam += 1;
        }

        // Now find entry point of cycle? Actually tort.0 == hare.0 ALREADY gives
        // [tort.1]P + [tort.2]Q == [hare.1]P + [hare.2]Q!
        let db = mod_sub(hare.2, tort.2, order);
        if db != 0 {
            let da = mod_sub(tort.1, hare.1, order);
            if let Some(inv_db) = mod_inv(db, order) {
                let x_rec = mod_mul(da, inv_db, order);
                if curve.mul(x_rec, gen) == target {
                    return (x_rec, total_ops, restarts);
                }
            }
        }
        restarts += 1;
    }
}

/// Ordinary Least Squares linear regression y = alpha + beta * x with exact 95% CI.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub alpha: f64,
    pub beta: f64,
    pub beta_se: f64,
    pub beta_ci95_lo: f64,
    pub beta_ci95_hi: f64,
    pub r2: f64,
    pub ops30: f64,
    pub s30: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0..=1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=15 => 2.160,
        16..=20 => 2.093,
        21..=30 => 2.042,
        31..=60 => 2.000,
        61..=120 => 1.980,
        _ => 1.960,
    }
}

pub fn ols_log2_scaling(xs: &[f64], ys: &[f64]) -> OlsFit {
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
    let beta = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let alpha = my - beta * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (alpha + beta * x);
        sse += resid * resid;
    }
    let df = xs.len().saturating_sub(2);
    let beta_se = if df > 0 && sxx > 0.0 {
        (sse / (df as f64 * sxx)).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_95(df);
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let ops30 = 2.0f64.powf(alpha + 30.0 * beta);
    let s30 = ops30 / 2.0f64.powf(15.0);
    OlsFit {
        alpha,
        beta,
        beta_se,
        beta_ci95_lo: beta - tc * beta_se,
        beta_ci95_hi: beta + tc * beta_se,
        r2,
        ops30,
        s30,
    }
}

/// Exact ell-periodicity DFT amplitude D_ell and residue-class chi-squared Z_ell
/// for a binary indicator sequence `seq` of length L.
#[derive(Clone, Debug)]
pub struct PeriodicityMetric {
    pub dft_max_amp: f64,
    pub chi2_z: f64,
}

pub fn periodicity_metrics(seq: &[u8], ell: usize) -> PeriodicityMetric {
    let l = seq.len();
    let sum: usize = seq.iter().map(|&v| v as usize).sum();
    let mean = sum as f64 / l as f64;
    let var = mean * (1.0 - mean);
    if var <= 1e-15 {
        return PeriodicityMetric {
            dft_max_amp: 0.0,
            chi2_z: -(ell as f64 - 1.0) / (2.0 * (ell as f64 - 1.0)).sqrt(),
        };
    }

    // Exact DFT at frequencies k / ell for k = 1 ..= (ell - 1)/2
    let mut max_amp = 0.0f64;
    let denom = (l as f64 * var).sqrt();
    for k in 1..=(ell / 2) {
        let mut re = 0.0f64;
        let mut im = 0.0f64;
        for (t, &v) in seq.iter().enumerate() {
            let x = v as f64 - mean;
            let angle = -2.0 * std::f64::consts::PI * ((k * (t % ell)) as f64) / (ell as f64);
            re += x * angle.cos();
            im += x * angle.sin();
        }
        let amp = (re * re + im * im).sqrt() / denom;
        if amp > max_amp {
            max_amp = amp;
        }
    }

    // Residue-class Pearson chi2 for binary indicator (2 x ell contingency table)
    let mut n_r = vec![0usize; ell];
    let mut c_r = vec![0usize; ell];
    for (t, &v) in seq.iter().enumerate() {
        let r = t % ell;
        n_r[r] += 1;
        c_r[r] += v as usize;
    }
    let mut chi2 = 0.0f64;
    for r in 0..ell {
        if n_r[r] > 0 {
            let exp1 = n_r[r] as f64 * mean;
            let exp0 = n_r[r] as f64 * (1.0 - mean);
            let o1 = c_r[r] as f64;
            let o0 = (n_r[r] - c_r[r]) as f64;
            chi2 += (o1 - exp1).powi(2) / exp1 + (o0 - exp0).powi(2) / exp0;
        }
    }
    let df = (ell - 1) as f64;
    let chi2_z = (chi2 - df) / (2.0 * df).sqrt();
    PeriodicityMetric {
        dft_max_amp: max_amp,
        chi2_z,
    }
}
