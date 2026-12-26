#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

/// Deterministic SplitMix64 PRNG matching SEEDS.json (`splitmix64-v1`).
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
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

// ============================================================================
// Prime-field modular arithmetic & deterministic Miller-Rabin
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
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
    ((a as u128 * b as u128) % p as u128) as u64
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
    if a == 0 || m <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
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

pub fn is_prime(n: u64) -> bool {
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

/// Legendre symbol (a / p) in {-1, 0, +1} for odd prime p.
pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) >> 1, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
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
// Short-Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a*x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: Point,
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mod_mul(x, x, self.p);
                let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
                let den = mod_mul(2, y, self.p);
                let inv = match mod_inv(den, self.p) {
                    Some(v) => v,
                    None => return Point::Inf,
                };
                let lam = mod_mul(num, inv, self.p);
                let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x, self.p), self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, self.p), self.p), y, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    return self.double(p1);
                }
                let num = mod_sub(y2, y1, self.p);
                let den = mod_sub(x2, x1, self.p);
                let inv = match mod_inv(den, self.p) {
                    Some(v) => v,
                    None => return Point::Inf,
                };
                let lam = mod_mul(num, inv, self.p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn mul(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.double(pt);
            k >>= 1;
        }
        acc
    }

    /// Canonical y_sign in {0, 1}: 0 iff y <= p - y, else 1.
    #[inline]
    pub fn y_sign(&self, y: u64) -> u8 {
        if y <= self.p - y {
            0
        } else {
            1
        }
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let pt = if rng.next_u64() & 1 == 0 {
                    Point::Aff(x, y)
                } else {
                    self.neg(Point::Aff(x, y))
                };
                if pt != Point::Inf {
                    return pt;
                }
            }
        }
    }
}

pub fn discriminant_nonzero(p: u64, a: u64, b: u64) -> bool {
    let a3 = mod_mul(mod_mul(a, a, p), a, p);
    let b2 = mod_mul(b, b, p);
    let d = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    d != 0
}

/// Exact point count #E(F_p) by Legendre sum (fast for p <= 2^13).
pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = (p as i64) + 1;
    let c = Curve {
        p,
        a,
        b,
        order: 0,
        generator: Point::Inf,
    };
    for x in 0..p {
        sum += legendre_symbol(c.rhs(x), p) as i64;
    }
    sum as u64
}

/// BSGS inside the Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)] to certify
/// prime-order curves quickly for 12b..18b (and exact check for small curves).
pub fn try_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Curve> {
    if !discriminant_nonzero(p, a, b) {
        return None;
    }
    if p <= 4096 {
        let ord = count_points_exact(p, a, b);
        if !is_prime(ord) {
            return None;
        }
        let mut c = Curve {
            p,
            a,
            b,
            order: ord,
            generator: Point::Inf,
        };
        let g = c.random_point(rng);
        debug_assert_eq!(c.mul(g, ord), Point::Inf);
        c.generator = g;
        return Some(c);
    }

    let c_tmp = Curve {
        p,
        a,
        b,
        order: 0,
        generator: Point::Inf,
    };
    let pt = c_tmp.random_point(rng);
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;

    // Baby steps: j*pt for j in 0..=m
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m + 2) as usize);
    let mut cur = Point::Inf;
    for j in 0..=m {
        baby.entry(cur).or_insert(j);
        cur = c_tmp.add(cur, pt);
    }

    let step = c_tmp.mul(pt, m);
    let neg_step = c_tmp.neg(step);
    let base = c_tmp.mul(pt, p + 1);

    // Check k = (p + 1) + i*m - j and (p + 1) - i*m + j
    let mut cand_orders = Vec::new();
    let max_i = bound / m + 2;
    let mut cur_pos = base;
    let mut cur_neg = base;
    for i in 0..=max_i {
        if let Some(&j) = baby.get(&cur_pos) {
            let ord = (p + 1) + i * m - j;
            if ord >= p + 1 - bound && ord <= p + 1 + bound {
                cand_orders.push(ord);
            }
        }
        let neg_cur_pos = c_tmp.neg(cur_pos);
        if let Some(&j) = baby.get(&neg_cur_pos) {
            let ord = (p + 1) + i * m + j;
            if ord >= p + 1 - bound && ord <= p + 1 + bound {
                cand_orders.push(ord);
            }
        }
        if i > 0 {
            if let Some(&j) = baby.get(&cur_neg) {
                let ord = (p + 1) - i * m - j;
                if ord >= p + 1 - bound && ord <= p + 1 + bound {
                    cand_orders.push(ord);
                }
            }
            let neg_cur_neg = c_tmp.neg(cur_neg);
            if let Some(&j) = baby.get(&neg_cur_neg) {
                let ord = (p + 1) - i * m + j;
                if ord >= p + 1 - bound && ord <= p + 1 + bound {
                    cand_orders.push(ord);
                }
            }
        }
        cur_pos = c_tmp.add(cur_pos, step);
        cur_neg = c_tmp.add(cur_neg, neg_step);
    }

    cand_orders.sort_unstable();
    cand_orders.dedup();
    for ord in cand_orders {
        if ord > 4 * bound && is_prime(ord) && c_tmp.mul(pt, ord) == Point::Inf {
            // Confirm on a second independent random point that [ord]Q == Inf.
            let pt2 = c_tmp.random_point(rng);
            if c_tmp.mul(pt2, ord) == Point::Inf {
                return Some(Curve {
                    p,
                    a,
                    b,
                    order: ord,
                    generator: pt,
                });
            }
        }
    }
    None
}

pub fn random_prime_in_bits(bits: usize, min_val: u64, max_val: u64, rng: &mut SplitMix64) -> u64 {
    let lo = (1u64 << (bits - 1)).max(min_val);
    let hi = ((1u64 << bits) - 1).min(max_val);
    loop {
        let cand = lo + rng.gen_range(hi - lo + 1);
        let cand = cand | 1;
        if cand >= lo && cand <= hi && is_prime(cand) {
            return cand;
        }
    }
}

pub fn generate_prime_order_curve_in_p_range(
    min_p: u64,
    max_p: u64,
    min_n: u64,
    max_n: u64,
    used_primes: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> Curve {
    loop {
        let cand = min_p + rng.gen_range(max_p - min_p + 1);
        let p = cand | 1;
        if p < min_p || p > max_p || !is_prime(p) || used_primes.contains(&p) {
            continue;
        }
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if let Some(c) = try_prime_order_bsgs(p, a, b, rng) {
                if c.order >= min_n && c.order <= max_n {
                    used_primes.insert(p);
                    return c;
                }
            }
        }
    }
}

pub fn generate_prime_order_curve(
    bits: usize,
    min_n: u64,
    max_n: u64,
    used_primes: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> Curve {
    let min_p = (1u64 << (bits - 1)).max(5);
    let max_p = (1u64 << bits) - 1;
    generate_prime_order_curve_in_p_range(min_p, max_p, min_n, max_n, used_primes, rng)
}

/// Even-order curve with explicit rational 2-torsion root r and order 2*N (N odd prime),
/// plus generator G of exact order 2*N with Legendre((x(G) - r) / p) == -1.
#[derive(Clone, Copy, Debug)]
pub struct EvenOrderCurve {
    pub curve: Curve,
    pub root_r: u64,
    pub odd_prime_n: u64,
}

pub fn generate_even_order_curve(
    bits: usize,
    used_primes: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> EvenOrderCurve {
    loop {
        let p = random_prime_in_bits(bits, 5, u64::MAX, rng);
        if used_primes.contains(&p) {
            continue;
        }
        for _ in 0..96 {
            let r = rng.gen_range(p);
            let a = 1 + rng.gen_range(p - 1);
            let r3 = mod_mul(mod_mul(r, r, p), r, p);
            let ar = mod_mul(a, r, p);
            let b = mod_sub(0, mod_add(r3, ar, p), p);
            if !discriminant_nonzero(p, a, b) {
                continue;
            }
            let ord = count_points_exact(p, a, b);
            if !ord.is_multiple_of(2) {
                continue;
            }
            let n = ord / 2;
            if n <= 3 || !is_prime(n) {
                continue;
            }
            let mut c = Curve {
                p,
                a,
                b,
                order: ord,
                generator: Point::Inf,
            };
            // Verify (r, 0) is indeed on curve and has order 2.
            let t2 = Point::Aff(r, 0);
            debug_assert!(c.is_on_curve(t2));
            debug_assert_eq!(c.double(t2), Point::Inf);
            for _ in 0..64 {
                let g = c.random_point(rng);
                if let Point::Aff(xg, _) = g {
                    if xg == r {
                        continue;
                    }
                    if c.mul(g, 2) == Point::Inf || c.mul(g, n) != t2 {
                        continue;
                    }
                    let leg = legendre_symbol(mod_sub(xg, r, p), p);
                    if leg == -1 {
                        c.generator = g;
                        used_primes.insert(p);
                        return EvenOrderCurve {
                            curve: c,
                            root_r: r,
                            odd_prime_n: n,
                        };
                    }
                }
            }
        }
    }
}

// ============================================================================
// Exact F_2 Boolean Toolkit: Mobius ANF, FWHT Nonlinearity, Bit-Packed Annihilator Solver
// ============================================================================

/// Exact in-place F_2 Fast Mobius Transform (truth table <-> ANF coefficients).
pub fn mobius_transform(tt: &[u8], n: usize) -> Vec<u8> {
    assert_eq!(tt.len(), 1usize << n);
    let mut a = tt.to_vec();
    for bit in 0..n {
        let step = 1usize << bit;
        let mut i = 0;
        while i < a.len() {
            for j in 0..step {
                a[i + j + step] ^= a[i + j];
            }
            i += step << 1;
        }
    }
    a
}

pub fn anf_degree(tt: &[u8], n: usize) -> i32 {
    let anf = mobius_transform(tt, n);
    let mut deg = -1i32;
    for (u, &coeff) in anf.iter().enumerate() {
        if coeff & 1 == 1 {
            let w = u.count_ones() as i32;
            if w > deg {
                deg = w;
            }
        }
    }
    deg
}

pub fn verify_mobius_involution(tt: &[u8], n: usize) -> bool {
    let anf = mobius_transform(tt, n);
    let back = mobius_transform(&anf, n);
    back == tt
}

/// Exact in-place i64 Fast Walsh-Hadamard Transform.
pub fn fwht_i64(vals: &mut [i64]) {
    let len = vals.len();
    assert!(len.is_power_of_two());
    let mut step = 1usize;
    while step < len {
        let mut i = 0;
        while i < len {
            for j in 0..step {
                let u = vals[i + j];
                let v = vals[i + j + step];
                vals[i + j] = u + v;
                vals[i + j + step] = u - v;
            }
            i += step << 1;
        }
        step <<= 1;
    }
}

/// Exact full-domain Walsh nonlinearity NL(f) and exact i128 Parseval error.
pub fn walsh_nonlinearity_full(tt: &[u8], n: usize) -> (usize, i128) {
    let size = 1usize << n;
    assert_eq!(tt.len(), size);
    let mut w: Vec<i64> = tt
        .iter()
        .map(|&b| if b & 1 == 0 { 1i64 } else { -1i64 })
        .collect();
    fwht_i64(&mut w);
    let mut max_abs = 0i64;
    let mut energy = 0i128;
    for &v in &w {
        let av = v.abs();
        if av > max_abs {
            max_abs = av;
        }
        energy += (v as i128) * (v as i128);
    }
    let expected = (size as i128) * (size as i128);
    let nl = (size as i64 - max_abs) / 2;
    (nl as usize, (energy - expected).abs())
}

/// Exact support-restricted Walsh nonlinearity NL_S(f) = (|S| - max_a |W_S(a)|) / 2,
/// max_a |W_S(a)|, and exact i128 Parseval error sum_a W_S(a)^2 - 2^n * |S|.
pub fn walsh_nonlinearity_support(xs: &[u32], ys: &[u8], n: usize) -> (f64, i64, i128) {
    let size = 1usize << n;
    let mut w = vec![0i64; size];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        w[x as usize] = if y & 1 == 0 { 1 } else { -1 };
    }
    fwht_i64(&mut w);
    let mut max_abs = 0i64;
    let mut energy = 0i128;
    for &v in &w {
        let av = v.abs();
        if av > max_abs {
            max_abs = av;
        }
        energy += (v as i128) * (v as i128);
    }
    let expected = (size as i128) * (xs.len() as i128);
    let nl_s = (xs.len() as f64 - max_abs as f64) * 0.5;
    (nl_s, max_abs, (energy - expected).abs())
}

/// Exact binomial coefficient C(n, k).
pub fn binom_u128(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut res = 1u128;
    for i in 0..k {
        res = res * ((n - i) as u128) / ((i + 1) as u128);
    }
    res
}

pub fn binom_sum_u128(n: usize, d: usize) -> u128 {
    let d = d.min(n);
    (0..=d).map(|k| binom_u128(n, k)).sum()
}

/// Generate all monomial bitmasks of degree <= d in n variables (n <= 24).
pub fn monomials_up_to(n: usize, d: usize) -> Vec<u32> {
    let mut out = Vec::new();
    let max_k = d.min(n);
    fn rec(start: usize, rem: usize, n: usize, cur: u32, out: &mut Vec<u32>) {
        if rem == 0 {
            out.push(cur);
            return;
        }
        if n - start < rem {
            return;
        }
        for i in start..=(n - rem) {
            rec(i + 1, rem - 1, n, cur | (1u32 << i), out);
        }
    }
    for k in 0..=max_k {
        rec(0, k, n, 0, &mut out);
    }
    out
}

/// Evaluate a degree-<=d F_2 polynomial (represented by coefficient bits over `monos`) at x.
#[inline]
pub fn eval_f2_poly(x: u32, monos: &[u32], coeffs: &[u8]) -> u8 {
    let mut acc = 0u8;
    for (&u, &c) in monos.iter().zip(coeffs.iter()) {
        if c != 0 && (x & u) == u {
            acc ^= 1;
        }
    }
    acc
}

/// Incremental bit-packed F_2 Gaussian elimination over columns `monos` and rows `xs`.
/// Returns `(rank, pivots_row_echelon)` where `pivots[col]` holds the reduced row with
/// leading 1 at `col`.
pub fn f2_incremental_echelon(xs: &[u32], monos: &[u32]) -> (usize, Vec<Option<Vec<u64>>>) {
    let ncols = monos.len();
    let nwords = ncols.div_ceil(64);
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; ncols];
    let mut rank = 0usize;
    let mut row = vec![0u64; nwords];

    for &x in xs {
        if rank == ncols {
            break;
        }
        row.fill(0);
        for (j, &u) in monos.iter().enumerate() {
            if (x & u) == u {
                row[j >> 6] |= 1u64 << (j & 63);
            }
        }
        // Reduce row against existing pivots.
        for w in 0..nwords {
            while row[w] != 0 {
                let tz = row[w].trailing_zeros() as usize;
                let col = (w << 6) + tz;
                if let Some(ref prow) = pivots[col] {
                    for k in w..nwords {
                        row[k] ^= prow[k];
                    }
                } else {
                    pivots[col] = Some(row.clone());
                    rank += 1;
                    // Move to next x.
                    row.fill(0);
                    break;
                }
            }
        }
    }
    (rank, pivots)
}

/// Convert incremental row echelon pivots to full RREF and extract all nullspace basis vectors.
pub fn f2_nullspace_basis(
    ncols: usize,
    mut pivots: Vec<Option<Vec<u64>>>,
    max_vectors: usize,
) -> Vec<Vec<u8>> {
    let nwords = ncols.div_ceil(64);
    // Back-substitute from bottom pivot upward so every pivot column has a single 1.
    for col in (0..ncols).rev() {
        let prow = match pivots[col].clone() {
            Some(r) => r,
            None => continue,
        };
        let cw = col >> 6;
        let cmask = 1u64 << (col & 63);
        for urow in pivots.iter_mut().take(col).flatten() {
            if (urow[cw] & cmask) != 0 {
                for (uk, &pk) in urow[cw..nwords].iter_mut().zip(&prow[cw..nwords]) {
                    *uk ^= pk;
                }
            }
        }
    }

    let mut basis = Vec::new();
    for free_col in 0..ncols {
        if pivots[free_col].is_some() {
            continue;
        }
        let mut vec_c = vec![0u8; ncols];
        vec_c[free_col] = 1;
        let fw = free_col >> 6;
        let fmask = 1u64 << (free_col & 63);
        for (pcol, p_opt) in pivots.iter().enumerate() {
            if let Some(ref prow) = p_opt {
                if (prow[fw] & fmask) != 0 {
                    vec_c[pcol] = 1;
                }
            }
        }
        basis.push(vec_c);
        if basis.len() >= max_vectors {
            break;
        }
    }
    basis
}

#[derive(Clone, Debug)]
pub struct AnnihilatorWitness {
    pub degree: usize,
    pub target_is_complement: bool,
    pub monos: Vec<u32>,
    pub coeffs: Vec<u8>,
    pub verified_all_inputs: bool,
}

#[derive(Clone, Debug)]
pub struct AiResult {
    pub ai: usize,
    pub deg_ranks_s: Vec<usize>,
    pub deg_ranks_1: Vec<usize>,
    pub deg_ranks_0: Vec<usize>,
    pub deg_annihilator_dims: Vec<usize>,
    pub witness: Option<AnnihilatorWitness>,
}

/// Exact Meier-Pasalic-Carlet algebraic immunity on support S subset F_2^n.
/// Quotients out the vanishing ideal I(S) automatically via `rank(A_1) < rank(A_S)`
/// and `rank(A_0) < rank(A_S)`. When S = F_2^n, rank(A_S) == D(n, d) identically.
pub fn algebraic_immunity_on_support(
    xs: &[u32],
    ys: &[u8],
    n: usize,
    max_d: usize,
    extract_witness: bool,
) -> AiResult {
    let mut xs_1 = Vec::with_capacity(xs.len() / 2 + 1);
    let mut xs_0 = Vec::with_capacity(xs.len() / 2 + 1);
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        if y & 1 == 1 {
            xs_1.push(x);
        } else {
            xs_0.push(x);
        }
    }
    if xs_1.is_empty() || xs_0.is_empty() {
        return AiResult {
            ai: 0,
            deg_ranks_s: vec![],
            deg_ranks_1: vec![],
            deg_ranks_0: vec![],
            deg_annihilator_dims: vec![],
            witness: Some(AnnihilatorWitness {
                degree: 0,
                target_is_complement: xs_0.is_empty(),
                monos: vec![0],
                coeffs: vec![1],
                verified_all_inputs: true,
            }),
        };
    }

    let full_domain = xs.len() == (1usize << n);
    let mut deg_ranks_s = Vec::with_capacity(max_d);
    let mut deg_ranks_1 = Vec::with_capacity(max_d);
    let mut deg_ranks_0 = Vec::with_capacity(max_d);
    let mut deg_annihilator_dims = Vec::with_capacity(max_d);
    let mut found_ai: Option<usize> = None;
    let mut found_witness: Option<AnnihilatorWitness> = None;

    for d in 1..=max_d {
        let monos = monomials_up_to(n, d);
        let rank_s = if full_domain {
            monos.len()
        } else {
            f2_incremental_echelon(xs, &monos).0
        };
        let (rank_1, piv_1) = f2_incremental_echelon(&xs_1, &monos);
        let (rank_0, piv_0) = f2_incremental_echelon(&xs_0, &monos);

        let dim_1 = rank_s.saturating_sub(rank_1);
        let dim_0 = rank_s.saturating_sub(rank_0);
        deg_ranks_s.push(rank_s);
        deg_ranks_1.push(rank_1);
        deg_ranks_0.push(rank_0);
        deg_annihilator_dims.push(dim_1 + dim_0);

        if found_ai.is_none() && (dim_1 > 0 || dim_0 > 0) {
            found_ai = Some(d);
            if extract_witness {
                let (target_comp, pivs, other_xs, check_target) = if dim_1 > 0 {
                    (false, piv_1, &xs_0, 1u8)
                } else {
                    (true, piv_0, &xs_1, 0u8)
                };
                // Extract nullspace vectors until we find one nontrivial on `other_xs`.
                let basis = f2_nullspace_basis(monos.len(), pivs, monos.len());
                for coeffs in basis {
                    let nontrivial = other_xs
                        .iter()
                        .any(|&x| eval_f2_poly(x, &monos, &coeffs) == 1);
                    if nontrivial {
                        let verified = xs.iter().zip(ys.iter()).all(|(&x, &y)| {
                            let gx = eval_f2_poly(x, &monos, &coeffs);
                            let fx = if check_target == 1 { y & 1 } else { (y & 1) ^ 1 };
                            (fx & gx) == 0
                        });
                        found_witness = Some(AnnihilatorWitness {
                            degree: d,
                            target_is_complement: target_comp,
                            monos,
                            coeffs,
                            verified_all_inputs: verified,
                        });
                        break;
                    }
                }
            }
            if !extract_witness || found_witness.is_some() {
                // Keep looping if we didn't want to stop? Stop at first AI for speed on high n,
                // OR stop once we have the exact AI.
                break;
            }
        }
    }

    AiResult {
        ai: found_ai.unwrap_or(max_d + 1),
        deg_ranks_s,
        deg_ranks_1,
        deg_ranks_0,
        deg_annihilator_dims,
        witness: found_witness,
    }
}

// ============================================================================
// Linear algebra (Cholesky), ROC AUC, Miller-Madow MI_bc, and OLS
// ============================================================================

/// Solve SPD system A x = b via exact Cholesky decomposition.
pub fn cholesky_solve(a: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = b.len();
    let mut l = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i][j];
            for (&lik, &ljk) in l[i][..j].iter().zip(&l[j][..j]) {
                sum -= lik * ljk;
            }
            if i == j {
                l[i][j] = sum.max(1e-12).sqrt();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    let mut y = vec![0.0f64; n];
    for i in 0..n {
        let mut sum = b[i];
        for k in 0..i {
            sum -= l[i][k] * y[k];
        }
        y[i] = sum / l[i][i];
    }
    let mut x = vec![0.0f64; n];
    for i in (0..n).rev() {
        let mut sum = y[i];
        for k in (i + 1)..n {
            sum -= l[k][i] * x[k];
        }
        x[i] = sum / l[i][i];
    }
    x
}

/// Fit L2-regularized linear model over monomial basis `monos` using {-1, +1} features.
pub fn fit_monomial_ridge(
    train_xs: &[u32],
    train_ys: &[u8],
    monos: &[u32],
    lambda: f64,
) -> Vec<f64> {
    let d = monos.len();
    let mut ata = vec![vec![0.0f64; d]; d];
    let mut aty = vec![0.0f64; d];
    for (i, row) in ata.iter_mut().enumerate() {
        row[i] = lambda;
    }
    let mut phi = vec![0.0f64; d];
    for (&x, &y) in train_xs.iter().zip(train_ys.iter()) {
        for (j, &u) in monos.iter().enumerate() {
            phi[j] = if (x & u) == u { 1.0 } else { -1.0 };
        }
        let target = if y & 1 == 1 { 1.0 } else { -1.0 };
        for i in 0..d {
            let pi = phi[i];
            aty[i] += pi * target;
            for (slot, &pj) in ata[i].iter_mut().zip(&phi) {
                *slot += pi * pj;
            }
        }
    }
    cholesky_solve(&ata, &aty)
}

pub fn score_monomial_ridge(x: u32, monos: &[u32], weights: &[f64]) -> f64 {
    let mut s = 0.0f64;
    for (&u, &w) in monos.iter().zip(weights.iter()) {
        s += if (x & u) == u { w } else { -w };
    }
    s
}

/// Exact ROC AUC (Mann-Whitney U statistic with average tie ranks).
pub fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    let n_pos = pairs.iter().filter(|(_, y)| *y & 1 == 1).count();
    let n_neg = pairs.len() - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &pairs[i..j] {
            if item.1 & 1 == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) * 0.5;
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Binary Miller-Madow bias-corrected mutual information MI_bc in bits.
pub fn mutual_info_bc_bits(preds: &[u8], labels: &[u8]) -> f64 {
    let n = preds.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut counts = [[0usize; 2]; 2];
    for (&p, &y) in preds.iter().zip(labels.iter()) {
        counts[(p & 1) as usize][(y & 1) as usize] += 1;
    }
    let p_pred = [
        (counts[0][0] + counts[0][1]) as f64 / n,
        (counts[1][0] + counts[1][1]) as f64 / n,
    ];
    let p_lbl = [
        (counts[0][0] + counts[1][0]) as f64 / n,
        (counts[0][1] + counts[1][1]) as f64 / n,
    ];
    let mut mi = 0.0f64;
    for (i, row) in counts.iter().enumerate() {
        for (j, &c) in row.iter().enumerate() {
            if c > 0 {
                let pxy = c as f64 / n;
                mi += pxy * (pxy / (p_pred[i] * p_lbl[j])).log2();
            }
        }
    }
    // Miller-Madow correction for 2x2 binary table: (2-1)*(2-1)/(2*N*ln 2).
    let corr = 1.0 / (2.0 * n * std::f64::consts::LN_2);
    (mi - corr).max(0.0)
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        num += dx * (y - my);
        den += dx * dx;
    }
    if den.abs() < 1e-18 {
        0.0
    } else {
        num / den
    }
}

// ============================================================================
// Panel 4: Stateless W=16 Negation-Map Cycle-Free Pollard Rho (O(1) RAM)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u64,
    pub ram_bytes: usize,
}

#[derive(Clone, Copy, Debug)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

pub fn pollard_rho_w16_neg(curve: &Curve, q_pt: Point, seed: u64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let mut total_ops = 0u64;
    let mut restarts = 0u64;
    let mut rng = SplitMix64::new(seed);

    let canonical = |pt: Point, a: u64, b: u64| -> RhoState {
        match pt {
            Point::Inf => RhoState { pt, a, b },
            Point::Aff(x, y) => {
                if y <= curve.p - y {
                    RhoState { pt, a, b }
                } else {
                    RhoState {
                        pt: Point::Aff(x, curve.p - y),
                        a: if a == 0 { 0 } else { n - a },
                        b: if b == 0 { 0 } else { n - b },
                    }
                }
            }
        }
    };

    loop {
        let mut r_pts = [Point::Inf; W];
        let mut r_a = [0u64; W];
        let mut r_b = [0u64; W];
        for i in 0..W {
            let ua = 1 + rng.gen_range(n - 1);
            let vb = 1 + rng.gen_range(n - 1);
            r_a[i] = ua;
            r_b[i] = vb;
            r_pts[i] = curve.add(curve.mul(curve.generator, ua), curve.mul(q_pt, vb));
        }

        // Stateless W=16 negation-map transition with deterministic 2-cycle escape.
        let step_fn = |st: RhoState, ops: &mut u64| -> RhoState {
            let idx = match st.pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize) & 15,
            };
            let cand_pt = curve.add(st.pt, r_pts[idx]);
            *ops += 1;
            let cand_a = mod_add(st.a, r_a[idx], n);
            let cand_b = mod_add(st.b, r_b[idx], n);
            let cand = canonical(cand_pt, cand_a, cand_b);

            // Check if cand would immediately map back to idx (potential 2-cycle under negation).
            let next_idx = match cand.pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize) & 15,
            };
            if next_idx == idx {
                // Stateless deterministic escape: double st.pt instead!
                let dbl_pt = curve.double(st.pt);
                *ops += 1;
                let dbl_a = mod_add(st.a, st.a, n);
                let dbl_b = mod_add(st.b, st.b, n);
                canonical(dbl_pt, dbl_a, dbl_b)
            } else {
                cand
            }
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul(curve.generator, a0), curve.mul(q_pt, b0));
        let mut tort = canonical(p0, a0, b0);
        let mut hare = step_fn(tort, &mut total_ops);
        let mut power = 1u64;
        let mut lam = 1u64;

        let max_steps = (40.0 * (n as f64).sqrt()).ceil() as u64 + 256;
        let mut local_steps = 0u64;
        let mut collided = false;
        while local_steps < max_steps {
            if tort.pt == hare.pt {
                collided = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut total_ops);
            lam += 1;
            local_steps += 1;
        }

        if collided {
            // Check both + and - sign combinations since canonical points identify P and -P.
            let candidates = [
                (mod_sub(tort.a, hare.a, n), mod_sub(hare.b, tort.b, n)),
                (mod_add(tort.a, hare.a, n), mod_sub(0, mod_add(tort.b, hare.b, n), n)),
            ];
            for (num, den) in candidates {
                if den != 0 {
                    if let Some(inv_den) = mod_inv(den, n) {
                        let k = mod_mul(num, inv_den, n);
                        if curve.mul(curve.generator, k) == q_pt {
                            let ram_bytes = std::mem::size_of_val(&r_pts)
                                + std::mem::size_of_val(&r_a)
                                + std::mem::size_of_val(&r_b)
                                + 2 * std::mem::size_of::<RhoState>();
                            return RhoResult {
                                recovered_k: k,
                                verified: true,
                                group_ops: total_ops,
                                restarts,
                                ram_bytes,
                            };
                        }
                    }
                }
            }
        }
        restarts += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mobius_and_walsh_exact() {
        let n = 8usize;
        let size = 1usize << n;
        let mut tt = vec![0u8; size];
        // Affine function f(x) = x_0 ^ x_2 ^ x_5 ^ 1
        for (x, slot) in tt.iter_mut().enumerate() {
            *slot = (((x & 1) ^ ((x >> 2) & 1) ^ ((x >> 5) & 1) ^ 1) & 1) as u8;
        }
        assert!(verify_mobius_involution(&tt, n));
        assert_eq!(anf_degree(&tt, n), 1);
        let (nl, perr) = walsh_nonlinearity_full(&tt, n);
        assert_eq!(nl, 0);
        assert_eq!(perr, 0);
        let xs: Vec<u32> = (0..size as u32).collect();
        let ai = algebraic_immunity_on_support(&xs, &tt, n, 4, true);
        assert_eq!(ai.ai, 1);
        assert!(ai.witness.as_ref().unwrap().verified_all_inputs);
    }

    #[test]
    fn test_majority_optimal_ai() {
        for n in [8usize, 9] {
            let size = 1usize << n;
            let thresh = n.div_ceil(2) as u32;
            let tt: Vec<u8> = (0..size)
                .map(|x| if x.count_ones() >= thresh { 1 } else { 0 })
                .collect();
            let xs: Vec<u32> = (0..size as u32).collect();
            let ai = algebraic_immunity_on_support(&xs, &tt, n, n.div_ceil(2), true);
            assert_eq!(ai.ai, n.div_ceil(2));
            assert!(ai.witness.as_ref().unwrap().verified_all_inputs);
        }
    }

    #[test]
    fn test_even_order_kummer_exact() {
        let mut rng = SplitMix64::new(42);
        let mut used = HashSet::new();
        let ec = generate_even_order_curve(9, &mut used, &mut rng);
        for k in 1..ec.curve.order {
            if k == ec.odd_prime_n {
                continue;
            }
            if let Point::Aff(xq, _) = ec.curve.mul(ec.curve.generator, k) {
                let leg = legendre_symbol(mod_sub(xq, ec.root_r, ec.curve.p), ec.curve.p);
                let pred = if leg == -1 { 1u64 } else { 0u64 };
                assert_eq!(pred, k & 1);
            }
        }
    }

    #[test]
    fn test_pollard_rho_w16_neg_verified() {
        let mut rng = SplitMix64::new(1337);
        let mut used = HashSet::new();
        let c = generate_prime_order_curve(14, 10000, 20000, &mut used, &mut rng);
        let k_true = 1 + rng.gen_range(c.order - 1);
        let q = c.mul(c.generator, k_true);
        let res = pollard_rho_w16_neg(&c, q, 999);
        assert!(res.verified);
        assert_eq!(res.recovered_k, k_true);
    }
}
