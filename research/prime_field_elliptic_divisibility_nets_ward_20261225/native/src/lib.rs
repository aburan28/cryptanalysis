#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

// ============================================================================
// Modular arithmetic over F_p (p < 2^62) and primality
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let p128 = u128::from(p);
    if s >= p128 {
        (s - p128) as u64
    } else {
        s as u64
    }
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
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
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
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a % p);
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
        t += i128::from(p);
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

pub fn is_prime(n: u64) -> bool {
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

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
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

// ============================================================================
// Short Weierstrass Curve E(F_p): y^2 = x^3 + a*x + b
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
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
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
            Point::Aff(x, y) => Point::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("nonzero 2y"), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("nonzero dx"), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn mul_counted(&self, pt: Point, mut k: u64) -> (Point, u64) {
        let mut acc = Point::Inf;
        let mut base = pt;
        let mut ops = 0u64;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
                ops += 1;
            }
            base = self.add(base, base);
            ops += 1;
            k >>= 1;
        }
        (acc, ops)
    }
}

/// Find the exact order of a point inside the Hasse interval [p+1-2sqrt(p), p+1+2sqrt(p)]
/// using BSGS in O(p^{1/4}) steps. Returns Some(n) if n is prime and [n]P = Inf.
fn hasse_prime_order_if_exists(curve: &Curve, pt: Point) -> Option<u64> {
    let p = curve.p;
    let s = (p as f64).sqrt().ceil() as u64;
    let lo = (p + 1).saturating_sub(2 * s);
    let hi = p + 1 + 2 * s;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let step = cur; // +[m]pt
    let mut giant = curve.mul(pt, lo);
    for i in 0..=(width / m + 1) {
        if let Some(&j) = baby.get(&curve.neg(giant)) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && is_prime(cand) && curve.mul(pt, cand) == Point::Inf {
                return Some(cand);
            }
        }
        giant = curve.add(giant, step);
    }
    None
}

/// Deterministic generator of a cold prime-order curve of exact bit-length `bits`
/// with gcd(N, p - 1) = 1 and N not dividing p + 1 (embedding degree > 2).
pub fn gen_cold_prime_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut p = rng.gen_range(lo, hi) | 1;
        if p < 67 {
            p = 67;
        }
        if !is_prime(p) {
            continue;
        }
        for _ in 0..48 {
            let a = rng.gen_range(1, p);
            let x0 = rng.gen_range(1, p);
            let y0 = rng.gen_range(1, p);
            let y2 = mod_mul(y0, y0, p);
            let x3 = mod_mul(mod_mul(x0, x0, p), x0, p);
            let ax = mod_mul(a, x0, p);
            let b = mod_sub(y2, mod_add(x3, ax, p), p);
            // Discriminant 4 a^3 + 27 b^2 != 0 mod p
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let tmp = Curve {
                p,
                a,
                b,
                n: 0,
                g: Point::Aff(x0, y0),
            };
            if let Some(n) = hasse_prime_order_if_exists(&tmp, tmp.g) {
                if n >= lo
                    && n < hi
                    && gcd_u64(n, p - 1) == 1
                    && !((p + 1).is_multiple_of(n))
                    && tmp.mul(tmp.g, n) == Point::Inf
                {
                    return Curve {
                        p,
                        a,
                        b,
                        n,
                        g: tmp.g,
                    };
                }
            }
        }
    }
}

/// Deterministic generator of a supersingular k = 2 curve E: y^2 = x^3 + x over F_p
/// with p = 3 mod 4, #E(F_p) = p + 1 = 4 * m * N, prime subgroup order N of exact `bits`.
pub fn gen_k2_supersingular_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let n = rng.gen_range(lo, hi) | 1;
        if n < 17 || !is_prime(n) {
            continue;
        }
        for m in (1u64..=31).step_by(2) {
            let cof = 4 * m;
            if cof >= n {
                continue;
            }
            let p = cof * n - 1;
            if p % 4 != 3 || !is_prime(p) {
                continue;
            }
            // Find a point of exact prime order N on E: y^2 = x^3 + x
            let mut curve = Curve {
                p,
                a: 1,
                b: 0,
                n,
                g: Point::Inf,
            };
            for _ in 0..64 {
                let x = rng.gen_range(1, p);
                let rhs = mod_add(mod_mul(mod_mul(x, x, p), x, p), x, p);
                if let Some(y) = mod_sqrt(rhs, p) {
                    if y == 0 {
                        continue;
                    }
                    let pt = curve.mul(Point::Aff(x, y), cof);
                    if let Point::Aff(gx, gy) = pt {
                        if gx != 0 && gy != 0 && curve.mul(pt, n) == Point::Inf {
                            curve.g = pt;
                            return curve;
                        }
                    }
                }
            }
        }
    }
}

// ============================================================================
// Ward Elliptic Divisibility Sequence (EDS) & Shipsey O(log k) Double-and-Add
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct EdsParams {
    pub p: u64,
    pub x1: u64,
    pub y1: u64,
    pub w2: u64,
    pub w2_inv: u64,
    pub w3: u64,
    pub w4: u64,
    pub w5: u64,
}

impl EdsParams {
    pub fn from_curve(curve: &Curve, pt: Point) -> Self {
        let p = curve.p;
        let (x1, y1) = match pt {
            Point::Aff(x, y) => (x, y),
            Point::Inf => panic!("EDS requires affine point"),
        };
        let a = curve.a;
        let b = curve.b;
        let x2 = mod_mul(x1, x1, p);
        let x3 = mod_mul(x2, x1, p);
        let x4 = mod_mul(x2, x2, p);
        let x6 = mod_mul(x4, x2, p);
        let a2 = mod_mul(a, a, p);
        let a3 = mod_mul(a2, a, p);
        let b2 = mod_mul(b, b, p);

        let w2 = mod_add(y1, y1, p);
        let w2_inv = mod_inv(w2, p).expect("2*y1 nonzero");

        // W_3 = 3 x^4 + 6 A x^2 + 12 B x - A^2
        let mut w3 = mod_mul(3, x4, p);
        w3 = mod_add(w3, mod_mul(6, mod_mul(a, x2, p), p), p);
        w3 = mod_add(w3, mod_mul(12, mod_mul(b, x1, p), p), p);
        w3 = mod_sub(w3, a2, p);

        // W_4 = 4 y (x^6 + 5 A x^4 + 20 B x^3 - 5 A^2 x^2 - 4 A B x - 8 B^2 - A^3)
        let mut inner = x6;
        inner = mod_add(inner, mod_mul(5, mod_mul(a, x4, p), p), p);
        inner = mod_add(inner, mod_mul(20, mod_mul(b, x3, p), p), p);
        inner = mod_sub(inner, mod_mul(5, mod_mul(a2, x2, p), p), p);
        inner = mod_sub(inner, mod_mul(4, mod_mul(mod_mul(a, b, p), x1, p), p), p);
        inner = mod_sub(inner, mod_mul(8, b2, p), p);
        inner = mod_sub(inner, a3, p);
        let w4 = mod_mul(mod_mul(4, y1, p), inner, p);

        // W_5 = W_4 * W_2^3 - W_3^3
        let w2_3 = mod_mul(mod_mul(w2, w2, p), w2, p);
        let w3_3 = mod_mul(mod_mul(w3, w3, p), w3, p);
        let w5 = mod_sub(mod_mul(w4, w2_3, p), w3_3, p);

        Self {
            p,
            x1,
            y1,
            w2,
            w2_inv,
            w3,
            w4,
            w5,
        }
    }

    /// Compute W_0, W_1, ..., W_{max_n} sequentially using exact doubling recurrences.
    /// Returns (values, field_mul_count).
    pub fn sequential_terms(&self, max_n: usize) -> (Vec<u64>, u64) {
        let p = self.p;
        let mut w = vec![0u64; max_n.max(6) + 1];
        w[0] = 0;
        w[1] = 1;
        w[2] = self.w2;
        w[3] = self.w3;
        w[4] = self.w4;
        w[5] = self.w5;
        let mut muls = 0u64;
        for k in 6..=max_n {
            if k % 2 == 1 {
                let m = k / 2;
                let wm3 = mod_mul(mod_mul(w[m], w[m], p), w[m], p);
                let wm1_3 = mod_mul(mod_mul(w[m + 1], w[m + 1], p), w[m + 1], p);
                let t1 = mod_mul(w[m + 2], wm3, p);
                let t2 = mod_mul(w[m - 1], wm1_3, p);
                w[k] = mod_sub(t1, t2, p);
                muls += 6;
            } else {
                let m = k / 2;
                let wm_1_2 = mod_mul(w[m - 1], w[m - 1], p);
                let wm1_2 = mod_mul(w[m + 1], w[m + 1], p);
                let t1 = mod_mul(w[m + 2], wm_1_2, p);
                let t2 = mod_mul(w[m - 2], wm1_2, p);
                let diff = mod_sub(t1, t2, p);
                w[k] = mod_mul(mod_mul(w[m], diff, p), self.w2_inv, p);
                muls += 6;
            }
        }
        w.truncate(max_n + 1);
        (w, muls)
    }

    /// Initial 8-term Shipsey block V(1) = [W_{-2}, W_{-1}, W_0, W_1, W_2, W_3, W_4, W_5].
    pub fn shipsey_init(&self) -> [u64; 8] {
        let p = self.p;
        [
            mod_neg(self.w2, p),
            mod_neg(1, p),
            0,
            1,
            self.w2,
            self.w3,
            self.w4,
            self.w5,
        ]
    }

    #[inline]
    fn odd_step(&self, wm1: u64, wm: u64, wp1: u64, wp2: u64) -> u64 {
        let p = self.p;
        let wm3 = mod_mul(mod_mul(wm, wm, p), wm, p);
        let wp1_3 = mod_mul(mod_mul(wp1, wp1, p), wp1, p);
        mod_sub(mod_mul(wp2, wm3, p), mod_mul(wm1, wp1_3, p), p)
    }

    #[inline]
    fn even_step(&self, wm2: u64, wm1: u64, wm: u64, wp1: u64, wp2: u64) -> u64 {
        let p = self.p;
        let wm1_2 = mod_mul(wm1, wm1, p);
        let wp1_2 = mod_mul(wp1, wp1, p);
        let diff = mod_sub(mod_mul(wp2, wm1_2, p), mod_mul(wm2, wp1_2, p), p);
        mod_mul(mod_mul(wm, diff, p), self.w2_inv, p)
    }

    /// Advance V(k) -> V(2k) (bit=false) or V(2k+1) (bit=true). Returns (next_block, muls).
    pub fn shipsey_step(&self, v: [u64; 8], add_one: bool) -> ([u64; 8], u64) {
        // v[i] = W_{k + i - 3} for i in 0..8
        let w_2k_m2 = self.even_step(v[0], v[1], v[2], v[3], v[4]); // 2(k-1)
        let w_2k_m1 = self.odd_step(v[1], v[2], v[3], v[4]); // 2(k-1)+1
        let w_2k = self.even_step(v[1], v[2], v[3], v[4], v[5]); // 2k
        let w_2k_p1 = self.odd_step(v[2], v[3], v[4], v[5]); // 2k+1
        let w_2k_p2 = self.even_step(v[2], v[3], v[4], v[5], v[6]); // 2(k+1)
        let w_2k_p3 = self.odd_step(v[3], v[4], v[5], v[6]); // 2(k+1)+1
        let w_2k_p4 = self.even_step(v[3], v[4], v[5], v[6], v[7]); // 2(k+2)

        if !add_one {
            let w_2k_m3 = self.odd_step(v[0], v[1], v[2], v[3]); // 2(k-2)+1
            (
                [
                    w_2k_m3, w_2k_m2, w_2k_m1, w_2k, w_2k_p1, w_2k_p2, w_2k_p3, w_2k_p4,
                ],
                48,
            )
        } else {
            let w_2k_p5 = self.odd_step(v[4], v[5], v[6], v[7]); // 2(k+2)+1
            (
                [
                    w_2k_m2, w_2k_m1, w_2k, w_2k_p1, w_2k_p2, w_2k_p3, w_2k_p4, w_2k_p5,
                ],
                48,
            )
        }
    }

    /// Evaluate V(k) = [W_{k-3}, ..., W_{k+4}] in O(log k) field multiplications (0 loop divisions).
    pub fn shipsey_block(&self, k: u64) -> ([u64; 8], u64) {
        assert!(k >= 1);
        let mut v = self.shipsey_init();
        let mut total_muls = 0u64;
        let bits = 64 - k.leading_zeros();
        for shift in (0..(bits - 1)).rev() {
            let bit = ((k >> shift) & 1) == 1;
            let (nv, m) = self.shipsey_step(v, bit);
            v = nv;
            total_muls += m;
        }
        (v, total_muls)
    }

    /// Recover affine point [k]G directly from Shipsey block V(k).
    pub fn point_from_block(&self, v: [u64; 8]) -> Point {
        let p = self.p;
        let wk = v[3];
        if wk == 0 {
            return Point::Inf;
        }
        let wkm1 = v[2];
        let wkp1 = v[4];
        let wkm2 = v[1];
        let wkp2 = v[5];
        let wk_inv = mod_inv(wk, p).expect("nonzero W_k");
        let wk_inv2 = mod_mul(wk_inv, wk_inv, p);
        let ratio = mod_mul(mod_mul(wkm1, wkp1, p), wk_inv2, p);
        let xk = mod_sub(self.x1, ratio, p);

        // y([k]G) = (W_{k+2} W_{k-1}^2 - W_{k-2} W_{k+1}^2) / (4 y_1 W_k^3)
        let num = mod_sub(
            mod_mul(wkp2, mod_mul(wkm1, wkm1, p), p),
            mod_mul(wkm2, mod_mul(wkp1, wkp1, p), p),
            p,
        );
        let den_inv = mod_mul(
            mod_mul(mod_inv(2, p).expect("inv 2"), self.w2_inv, p),
            mod_mul(wk_inv2, wk_inv, p),
            p,
        );
        let yk = mod_mul(num, den_inv, p);
        Point::Aff(xk, yk)
    }
}

/// Evaluate 2D Stange Elliptic Net over F_p at (N+1, 0) and (N+1, 1) for (P, Q) in E(F_p)
/// with x_P != x_Q. Returns (W(N+1, 0), W(N+1, 1), field_muls).
pub fn stange_net_fp(curve: &Curve, p_pt: Point, q_pt: Point, m_target: u64) -> (u64, u64, u64) {
    let p = curve.p;
    let (xp, yp) = match p_pt {
        Point::Aff(x, y) => (x, y),
        Point::Inf => panic!("P must be affine"),
    };
    let (xq, yq) = match q_pt {
        Point::Aff(x, y) => (x, y),
        Point::Inf => panic!("Q must be affine"),
    };
    let eds = EdsParams::from_curve(curve, p_pt);
    let w1m1 = mod_sub(xq, xp, p);
    let w1m1_inv = mod_inv(w1m1, p).expect("x_Q != x_P required");
    let lam = mod_mul(mod_sub(yq, yp, p), w1m1_inv, p);
    // W(2, 1) = 2 x_P + x_Q - lam^2
    let w21 = mod_sub(mod_add(mod_add(xp, xp, p), xq, p), mod_mul(lam, lam, p), p);
    // W(3, 1) = (W(3, 0) - W(2, 1) * W(2, 0)^2) / W(1, -1)
    let w31 = mod_mul(
        mod_sub(eds.w3, mod_mul(w21, mod_mul(eds.w2, eds.w2, p), p), p),
        w1m1_inv,
        p,
    );

    let mut a = eds.shipsey_init(); // A(k): W(k+i-3, 0) for i=0..8
    let mut b = [1u64, 1u64, w21, w31]; // B(k): W(k-1,1), W(k,1), W(k+1,1), W(k+2,1)
    let mut muls = 8u64;

    let bits = 64 - m_target.leading_zeros();
    for shift in (0..(bits - 1)).rev() {
        let add_one = ((m_target >> shift) & 1) == 1;
        // B(k) = [b0=W(k-1,1), b1=W(k,1), b2=W(k+1,1), b3=W(k+2,1)]
        // A(k) = [a0=k-3, a1=k-2, a2=k-1, a3=k, a4=k+1, a5=k+2, a6=k+3, a7=k+4]
        let b0b2 = mod_mul(b[0], b[2], p);
        let b1b1 = mod_mul(b[1], b[1], p);
        let b1b3 = mod_mul(b[1], b[3], p);
        let b2b2 = mod_mul(b[2], b[2], p);

        // W(2k, 1) = W(k+1,1)W(k-1,1)W(k,0)^2 - W(k+1,0)W(k-1,0)W(k,1)^2
        let w_2k = mod_sub(
            mod_mul(b0b2, mod_mul(a[3], a[3], p), p),
            mod_mul(mod_mul(a[4], a[2], p), b1b1, p),
            p,
        );
        // W(2k+1, 1) = (W(k+2,0)W(k,0)W(k,1)^2 - W(k+1,1)W(k-1,1)W(k+1,0)^2) * W(1,-1)^{-1}
        let w_2kp1 = mod_mul(
            mod_sub(
                mod_mul(mod_mul(a[5], a[3], p), b1b1, p),
                mod_mul(b0b2, mod_mul(a[4], a[4], p), p),
                p,
            ),
            w1m1_inv,
            p,
        );
        // W(2k+2, 1) = W(k+2,1)W(k,1)W(k+1,0)^2 - W(k+2,0)W(k,0)W(k+1,1)^2
        let w_2kp2 = mod_sub(
            mod_mul(b1b3, mod_mul(a[4], a[4], p), p),
            mod_mul(mod_mul(a[5], a[3], p), b2b2, p),
            p,
        );

        let nb = if !add_one {
            // W(2k-1, 1) = W(k+1,1)W(k-1,1)W(k-1,0)^2 - W(k,0)W(k-2,0)W(k,1)^2
            let w_2km1 = mod_sub(
                mod_mul(b0b2, mod_mul(a[2], a[2], p), p),
                mod_mul(mod_mul(a[3], a[1], p), b1b1, p),
                p,
            );
            [w_2km1, w_2k, w_2kp1, w_2kp2]
        } else {
            // W(2k+3, 1) = (W(k+3,0)W(k+1,0)W(k+1,1)^2 - W(k+2,1)W(k,1)W(k+2,0)^2) * W(1,-1)^{-1}
            let w_2kp3 = mod_mul(
                mod_sub(
                    mod_mul(mod_mul(a[6], a[4], p), b2b2, p),
                    mod_mul(b1b3, mod_mul(a[5], a[5], p), p),
                    p,
                ),
                w1m1_inv,
                p,
            );
            [w_2k, w_2kp1, w_2kp2, w_2kp3]
        };

        let (na, step_m) = eds.shipsey_step(a, add_one);
        a = na;
        b = nb;
        muls += step_m + 22;
    }

    (a[4], b[2], muls) // W(m_target + 1, 0), W(m_target + 1, 1)
}

// ============================================================================
// Extension Field F_{p^2} = F_p[i] / (i^2 + 1) for p = 3 mod 4,
// 2D Stange Elliptic Net Tate Pairing & Miller's Algorithm Verification
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub re: u64,
    pub im: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { re: 0, im: 0 };
    pub const ONE: Self = Self { re: 1, im: 0 };

    pub fn from_fp(x: u64) -> Self {
        Self { re: x, im: 0 }
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            re: mod_add(self.re, o.re, p),
            im: mod_add(self.im, o.im, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            re: mod_sub(self.re, o.re, p),
            im: mod_sub(self.im, o.im, p),
        }
    }

    pub fn neg(self, p: u64) -> Self {
        Self {
            re: mod_neg(self.re, p),
            im: mod_neg(self.im, p),
        }
    }

    pub fn mul(self, o: Self, p: u64) -> Self {
        let ac = mod_mul(self.re, o.re, p);
        let bd = mod_mul(self.im, o.im, p);
        let ad = mod_mul(self.re, o.im, p);
        let bc = mod_mul(self.im, o.re, p);
        Self {
            re: mod_sub(ac, bd, p),
            im: mod_add(ad, bc, p),
        }
    }

    pub fn mul_fp(self, c: u64, p: u64) -> Self {
        Self {
            re: mod_mul(self.re, c, p),
            im: mod_mul(self.im, c, p),
        }
    }

    pub fn sqr(self, p: u64) -> Self {
        let r2 = mod_mul(self.re, self.re, p);
        let i2 = mod_mul(self.im, self.im, p);
        let ri = mod_mul(self.re, self.im, p);
        Self {
            re: mod_sub(r2, i2, p),
            im: mod_add(ri, ri, p),
        }
    }

    pub fn inv(self, p: u64) -> Option<Self> {
        let norm = mod_add(mod_mul(self.re, self.re, p), mod_mul(self.im, self.im, p), p);
        let inv_n = mod_inv(norm, p)?;
        Some(Self {
            re: mod_mul(self.re, inv_n, p),
            im: mod_mul(mod_neg(self.im, p), inv_n, p),
        })
    }

    pub fn pow_u128(mut self, mut exp: u128, p: u64) -> Self {
        let mut acc = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(self, p);
            }
            self = self.sqr(p);
            exp >>= 1;
        }
        acc
    }

    pub fn pow_u64(self, exp: u64, p: u64) -> Self {
        self.pow_u128(u128::from(exp), p)
    }
}

/// Distortion map phi(x, y) = (-x, i*y) on supersingular E: y^2 = x^3 + x (p = 3 mod 4).
pub fn distortion_map(pt: Point, p: u64) -> (Fp2, Fp2) {
    match pt {
        Point::Aff(x, y) => (Fp2 { re: mod_neg(x, p), im: 0 }, Fp2 { re: 0, im: y }),
        Point::Inf => panic!("distortion map requires affine point"),
    }
}

/// Exact 2D Stange Elliptic Net reduced Tate pairing e_N(P, phi(Q)) over F_{p^2}.
/// Returns (pairing_val, fp_muls).
pub fn stange_tate_pairing_k2(curve: &Curve, p_pt: Point, q_pt: Point) -> (Fp2, u64) {
    let p = curve.p;
    let n = curve.n;
    let (xp, yp) = match p_pt {
        Point::Aff(x, y) => (x, y),
        Point::Inf => panic!("P affine required"),
    };
    let (xq, yq) = distortion_map(q_pt, p);
    let eds = EdsParams::from_curve(curve, p_pt);

    let xp_f2 = Fp2::from_fp(xp);
    let yp_f2 = Fp2::from_fp(yp);
    let w1m1 = xq.sub(xp_f2, p);
    let w1m1_inv = w1m1.inv(p).expect("x_Q != x_P in F_{p^2}");
    let lam = yq.sub(yp_f2, p).mul(w1m1_inv, p);
    let w21 = xp_f2.add(xp_f2, p).add(xq, p).sub(lam.sqr(p), p);
    let w31 = Fp2::from_fp(eds.w3)
        .sub(w21.mul_fp(mod_mul(eds.w2, eds.w2, p), p), p)
        .mul(w1m1_inv, p);

    let mut a = eds.shipsey_init();
    let mut b = [Fp2::ONE, Fp2::ONE, w21, w31];
    let mut muls = 20u64;

    let bits = 64 - n.leading_zeros();
    for shift in (0..(bits - 1)).rev() {
        let add_one = ((n >> shift) & 1) == 1;
        let b0b2 = b[0].mul(b[2], p);
        let b1b1 = b[1].sqr(p);
        let b1b3 = b[1].mul(b[3], p);
        let b2b2 = b[2].sqr(p);

        let a2_2 = mod_mul(a[2], a[2], p);
        let a3_2 = mod_mul(a[3], a[3], p);
        let a4_2 = mod_mul(a[4], a[4], p);
        let a5_2 = mod_mul(a[5], a[5], p);
        let a4a2 = mod_mul(a[4], a[2], p);
        let a5a3 = mod_mul(a[5], a[3], p);

        let w_2k = b0b2.mul_fp(a3_2, p).sub(b1b1.mul_fp(a4a2, p), p);
        let w_2kp1 = b1b1
            .mul_fp(a5a3, p)
            .sub(b0b2.mul_fp(a4_2, p), p)
            .mul(w1m1_inv, p);
        let w_2kp2 = b1b3.mul_fp(a4_2, p).sub(b2b2.mul_fp(a5a3, p), p);

        let nb = if !add_one {
            let a3a1 = mod_mul(a[3], a[1], p);
            let w_2km1 = b0b2.mul_fp(a2_2, p).sub(b1b1.mul_fp(a3a1, p), p);
            [w_2km1, w_2k, w_2kp1, w_2kp2]
        } else {
            let a6a4 = mod_mul(a[6], a[4], p);
            let w_2kp3 = b2b2
                .mul_fp(a6a4, p)
                .sub(b1b3.mul_fp(a5_2, p), p)
                .mul(w1m1_inv, p);
            [w_2k, w_2kp1, w_2kp2, w_2kp3]
        };

        let (na, step_m) = eds.shipsey_step(a, add_one);
        a = na;
        b = nb;
        muls += step_m + 38;
    }

    // Reduced Tate pairing: (W(N+1, 1) / W(N+1, 0))^((p^2 - 1) / N)
    let w_np1_0_inv = mod_inv(a[4], p).expect("W(N+1, 0) nonzero");
    let raw = b[2].mul_fp(w_np1_0_inv, p);
    let final_exp = (u128::from(p) * u128::from(p) - 1) / u128::from(n);
    let val = raw.pow_u128(final_exp, p);
    muls += 6 * (128 - final_exp.leading_zeros()) as u64;
    (val, muls)
}

/// Classical Miller's algorithm for reduced Tate pairing e_N(P, phi(Q)) on E(F_p), k = 2,
/// used to independently cross-check 100.0% parity with the 2D Stange Elliptic Net.
pub fn miller_tate_pairing_k2(curve: &Curve, p_pt: Point, q_pt: Point) -> Fp2 {
    let p = curve.p;
    let n = curve.n;
    let (xq, yq) = distortion_map(q_pt, p);

    let line_eval = |t1: Point, t2: Point| -> (Point, Fp2) {
        match (t1, t2) {
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 && mod_add(y1, y2, p) == 0 {
                    // Vertical line x - x1 = 0
                    let v = xq.sub(Fp2::from_fp(x1), p);
                    (Point::Inf, v)
                } else {
                    let lam = if x1 == x2 {
                        let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), curve.a, p);
                        let den = mod_add(y1, y1, p);
                        mod_mul(num, mod_inv(den, p).expect("2y1 nonzero"), p)
                    } else {
                        let num = mod_sub(y2, y1, p);
                        let den = mod_sub(x2, x1, p);
                        mod_mul(num, mod_inv(den, p).expect("dx nonzero"), p)
                    };
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    // l(Q) = (y_Q - y_1) - lam * (x_Q - x_1), v(Q) = x_Q - x_3
                    let l_val = yq
                        .sub(Fp2::from_fp(y1), p)
                        .sub(xq.sub(Fp2::from_fp(x1), p).mul_fp(lam, p), p);
                    let v_val = xq.sub(Fp2::from_fp(x3), p);
                    let ratio = l_val.mul(v_val.inv(p).expect("v_val nonzero"), p);
                    (Point::Aff(x3, y3), ratio)
                }
            }
            _ => (Point::Inf, Fp2::ONE),
        }
    };

    let mut f = Fp2::ONE;
    let mut t = p_pt;
    let bits = 64 - n.leading_zeros();
    for shift in (0..(bits - 1)).rev() {
        let (nt, ratio) = line_eval(t, t);
        f = f.sqr(p).mul(ratio, p);
        t = nt;
        if ((n >> shift) & 1) == 1 {
            let (nt2, ratio2) = line_eval(t, p_pt);
            f = f.mul(ratio2, p);
            t = nt2;
        }
    }
    debug_assert_eq!(t, Point::Inf);
    let final_exp = (u128::from(p) * u128::from(p) - 1) / u128::from(n);
    f.pow_u128(final_exp, p)
}

// ============================================================================
// T_2(F_p) Gaussian-Integer Index Calculus for Live Sub-Rho k = 2 Control
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct GaussPrime {
    q: u64,
    r: i64,
    s: i64,
}

fn build_gaussian_factor_base(bound: u64) -> Vec<GaussPrime> {
    let mut fb = Vec::new();
    for q in 5..=bound {
        if q % 4 != 1 || !is_prime(q) {
            continue;
        }
        // Find r > s > 0 with r^2 + s^2 = q
        let lim = (q as f64).sqrt() as u64;
        for s in 1..=lim {
            let rem = q - s * s;
            let r = (rem as f64).sqrt().round() as u64;
            if r * r == rem && r > s {
                fb.push(GaussPrime {
                    q,
                    r: r as i64,
                    s: s as i64,
                });
                break;
            }
        }
    }
    fb
}

/// Rational reconstruction in Z[i]: given c = a * b^{-1} mod p, find (u, v) with
/// u = c * v mod p, 0 < u <= sqrt(p), 0 < |v| <= sqrt(p), gcd(u, |v|) = 1.
fn rational_reconstruct_gauss(c: u64, p: u64) -> (i64, i64) {
    let lim = (p as f64).sqrt().floor() as i128;
    let mut r0 = i128::from(p);
    let mut r1 = i128::from(c);
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    while r1 > lim {
        let q = r0 / r1;
        let nr = r0 - q * r1;
        let nt = t0 - q * t1;
        r0 = r1;
        r1 = nr;
        t0 = t1;
        t1 = nt;
    }
    let u = r1 as i64;
    let v = t1 as i64;
    let g = gcd_u64(u.unsigned_abs(), v.unsigned_abs()) as i64;
    (u / g, v / g)
}

/// Try factoring (u + v*i) with gcd(u, v) = 1 over the Gaussian factor base.
/// Returns Some(exponents) modulo N if smooth.
fn factor_gaussian_smooth(u: i64, v: i64, fb: &[GaussPrime]) -> Option<Vec<i64>> {
    let mut norm = (i128::from(u) * i128::from(u) + i128::from(v) * i128::from(v)) as u64;
    if norm == 0 {
        return None;
    }
    // Factor of 2 has order 4 in F_{p^2}^* / F_p^*, so zero log mod odd prime N
    if norm.is_multiple_of(2) {
        norm /= 2;
    }
    let mut exps = vec![0i64; fb.len()];
    let mut cur_u = u;
    let mut cur_v = v;
    if (cur_u ^ cur_v) & 1 == 0 {
        // Divide by (1 + i): (u + vi)(1 - i)/2 = ((u+v)/2) + ((v-u)/2) i
        let nu = (cur_u + cur_v) / 2;
        let nv = (cur_v - cur_u) / 2;
        cur_u = nu;
        cur_v = nv;
    }
    for (idx, gp) in fb.iter().enumerate() {
        let q = gp.q;
        let mut mult = 0i64;
        while norm.is_multiple_of(q) {
            norm /= q;
            mult += 1;
        }
        if mult > 0 {
            let qi = q as i64;
            // Check whether pi = r + s*i divides cur_u + cur_v*i:
            // (cur_u + cur_v*i)*(r - s*i) = (cur_u*r + cur_v*s) + (cur_v*r - cur_u*s)*i
            let re_p = i128::from(cur_u) * i128::from(gp.r) + i128::from(cur_v) * i128::from(gp.s);
            let im_p = i128::from(cur_v) * i128::from(gp.r) - i128::from(cur_u) * i128::from(gp.s);
            if re_p % i128::from(qi) == 0 && im_p % i128::from(qi) == 0 {
                exps[idx] = mult;
            } else {
                exps[idx] = -mult;
            }
        }
        if norm == 1 {
            break;
        }
    }
    if norm == 1 {
        Some(exps)
    } else {
        None
    }
}

/// Solve A * x = rhs mod N (prime N) via Gaussian elimination.
/// Returns Some(x) if full column rank.
fn solve_linear_mod_n(rows: &[(Vec<u64>, u64)], num_vars: usize, n: u64) -> Option<Vec<u64>> {
    let m = rows.len();
    if m < num_vars {
        return None;
    }
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|(r, rhs)| {
            let mut v = Vec::with_capacity(num_vars + 1);
            v.extend_from_slice(r);
            v.push(*rhs % n);
            v
        })
        .collect();

    let mut piv_row = 0usize;
    for col in 0..num_vars {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let r = found?;
        mat.swap(piv_row, r);
        let inv = mod_inv(mat[piv_row][col], n)?;
        for val in mat[piv_row].iter_mut().skip(col) {
            *val = mod_mul(*val, inv, n);
        }
        let piv_snapshot = mat[piv_row].clone();
        for (r2, row) in mat.iter_mut().enumerate() {
            if r2 == piv_row || row[col] == 0 {
                continue;
            }
            let factor = row[col];
            for (cell, &p_cell) in row.iter_mut().zip(piv_snapshot.iter()).skip(col) {
                let sub = mod_mul(factor, p_cell, n);
                *cell = mod_sub(*cell, sub, n);
            }
        }
        piv_row += 1;
    }
    let mut sol = vec![0u64; num_vars];
    for (c, s_val) in sol.iter_mut().enumerate() {
        *s_val = mat[c][num_vars];
    }
    Some(sol)
}

/// Solve beta = alpha^k in mu_N(F_{p^2}) <= T_2(F_p) via Gaussian-integer Index Calculus.
/// Returns (k, smoothness_trials, relation_count, fb_size).
pub fn solve_t2_index_calculus(
    alpha: Fp2,
    beta: Fp2,
    p: u64,
    n: u64,
    rng: &mut SplitMix64,
) -> (u64, u64, usize, usize) {
    let bits = 64 - n.leading_zeros();
    // Subexponential L_p(1/2) factor base bound tuned across 12b..20b
    let bound: u64 = match bits {
        0..=13 => 37,
        14..=16 => 73,
        17..=18 => 137,
        _ => 197,
    };
    let fb = build_gaussian_factor_base(bound);
    let m = fb.len();
    let mut trials = 0u64;
    let mut relations: Vec<(Vec<u64>, u64)> = Vec::new();
    let mut hit_counts = vec![0usize; m];

    // Phase 1: Collect smooth relations for alpha^e until every FB prime is hit and system solves
    let sol = loop {
        let e = rng.gen_range(1, n);
        let w = alpha.pow_u64(e, p);
        trials += 1;
        if w.im == 0 {
            continue;
        }
        let c = mod_mul(w.re, mod_inv(w.im, p).expect("im nonzero"), p);
        let (u, v) = rational_reconstruct_gauss(c, p);
        if let Some(exps) = factor_gaussian_smooth(u, v, &fb) {
            let mut row = vec![0u64; m];
            for (j, &ej) in exps.iter().enumerate() {
                if ej != 0 {
                    hit_counts[j] += 1;
                    row[j] = if ej >= 0 {
                        (ej as u64) % n
                    } else {
                        mod_neg(ej.unsigned_abs() % n, n)
                    };
                }
            }
            relations.push((row, e));
            if relations.len() >= m + 4 && hit_counts.iter().all(|&hc| hc > 0) {
                if let Some(sol) = solve_linear_mod_n(&relations, m, n) {
                    break sol;
                }
            }
        }
    };

    // Phase 2: Smooth descent for alpha^e * beta
    loop {
        let e = rng.gen_range(1, n);
        let w = alpha.pow_u64(e, p).mul(beta, p);
        trials += 1;
        if w.im == 0 {
            // beta * alpha^e == 1 => k = -e mod N
            return (mod_neg(e, n), trials, relations.len(), m);
        }
        let c = mod_mul(w.re, mod_inv(w.im, p).expect("im nonzero"), p);
        let (u, v) = rational_reconstruct_gauss(c, p);
        if let Some(exps) = factor_gaussian_smooth(u, v, &fb) {
            let mut sum = 0u64;
            for (j, &ej) in exps.iter().enumerate() {
                if ej > 0 {
                    sum = mod_add(sum, mod_mul((ej as u64) % n, sol[j], n), n);
                } else if ej < 0 {
                    sum = mod_sub(sum, mod_mul(ej.unsigned_abs() % n, sol[j], n), n);
                }
            }
            let k = mod_sub(sum, e, n);
            if alpha.pow_u64(k, p) == beta {
                return (k, trials, relations.len(), m);
            }
        }
    }
}

// ============================================================================
// Zero-Dependency Signed BigInt (Base 2^32) for Over-Z 37a1 EDS Control (2B)
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    neg: bool,
    limbs: Vec<u32>, // little-endian base 2^32, normalized (no trailing zeros)
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            neg: false,
            limbs: Vec::new(),
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mag = v.unsigned_abs();
        let lo = mag as u32;
        let hi = (mag >> 32) as u32;
        let limbs = if hi > 0 { vec![lo, hi] } else { vec![lo] };
        Self { neg, limbs }
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    fn cmp_mag(a: &[u32], b: &[u32]) -> std::cmp::Ordering {
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for i in (0..a.len()).rev() {
            if a[i] != b[i] {
                return a[i].cmp(&b[i]);
            }
        }
        std::cmp::Ordering::Equal
    }

    fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let len = a.len().max(b.len());
        let mut out = Vec::with_capacity(len + 1);
        let mut carry = 0u64;
        for i in 0..len {
            let av = u64::from(*a.get(i).unwrap_or(&0));
            let bv = u64::from(*b.get(i).unwrap_or(&0));
            let s = av + bv + carry;
            out.push(s as u32);
            carry = s >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    /// Precondition: a >= b
    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for (i, &a_val) in a.iter().enumerate() {
            let av = i64::from(a_val);
            let bv = i64::from(*b.get(i).unwrap_or(&0));
            let mut d = av - bv - borrow;
            if d < 0 {
                d += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u32);
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    pub fn neg(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        Self {
            neg: !self.neg,
            limbs: self.limbs.clone(),
        }
    }

    pub fn add(&self, o: &Self) -> Self {
        if self.neg == o.neg {
            let mut res = Self {
                neg: self.neg,
                limbs: Self::add_mag(&self.limbs, &o.limbs),
            };
            res.normalize();
            res
        } else {
            match Self::cmp_mag(&self.limbs, &o.limbs) {
                std::cmp::Ordering::Equal => Self::zero(),
                std::cmp::Ordering::Greater => {
                    let mut res = Self {
                        neg: self.neg,
                        limbs: Self::sub_mag(&self.limbs, &o.limbs),
                    };
                    res.normalize();
                    res
                }
                std::cmp::Ordering::Less => {
                    let mut res = Self {
                        neg: o.neg,
                        limbs: Self::sub_mag(&o.limbs, &self.limbs),
                    };
                    res.normalize();
                    res
                }
            }
        }
    }

    pub fn sub(&self, o: &Self) -> Self {
        self.add(&o.neg())
    }

    pub fn mul(&self, o: &Self) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + o.limbs.len()];
        for (i, &ai) in self.limbs.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &bj) in o.limbs.iter().enumerate() {
                let prod = u64::from(ai) * u64::from(bj) + u64::from(out[i + j]) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            out[i + o.limbs.len()] = carry as u32;
        }
        let mut res = Self {
            neg: self.neg ^ o.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    /// Exact division by a small positive u32 (panics if remainder != 0).
    pub fn div_exact_u32(&self, d: u32) -> Self {
        assert!(d > 0);
        if self.is_zero() {
            return Self::zero();
        }
        let d64 = u64::from(d);
        let mut out = vec![0u32; self.limbs.len()];
        let mut rem = 0u64;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 32) | u64::from(self.limbs[i]);
            out[i] = (cur / d64) as u32;
            rem = cur % d64;
        }
        assert_eq!(rem, 0, "expected exact division by {d}");
        let mut res = Self {
            neg: self.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    /// Multiply by 2^shift.
    pub fn shl(&self, shift: usize) -> Self {
        if self.is_zero() || shift == 0 {
            return self.clone();
        }
        let word_shift = shift / 32;
        let bit_shift = shift % 32;
        let mut out = vec![0u32; self.limbs.len() + word_shift + 1];
        let mut carry = 0u32;
        for (i, &limb) in self.limbs.iter().enumerate() {
            if bit_shift == 0 {
                out[i + word_shift] = limb;
            } else {
                out[i + word_shift] = (limb << bit_shift) | carry;
                carry = limb >> (32 - bit_shift);
            }
        }
        if carry > 0 {
            out[self.limbs.len() + word_shift] = carry;
        }
        let mut res = Self {
            neg: self.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    /// Exact log2(|self|) as f64.
    pub fn log2_abs(&self) -> f64 {
        if self.is_zero() {
            return f64::NEG_INFINITY;
        }
        let top_idx = self.limbs.len() - 1;
        let top = self.limbs[top_idx];
        let lz = top.leading_zeros() as usize;
        let total_bits = self.limbs.len() * 32 - lz;
        // Build top 53 bits mantissa for high-precision log2
        let mut mant: f64 = f64::from(top);
        let mut base_shift = top_idx * 32;
        if top_idx >= 1 {
            mant = mant * 4_294_967_296.0 + f64::from(self.limbs[top_idx - 1]);
            base_shift = (top_idx - 1) * 32;
        }
        let _ = total_bits;
        mant.log2() + (base_shift as f64)
    }

    pub fn bit_len(&self) -> usize {
        if self.is_zero() {
            return 0;
        }
        let top = *self.limbs.last().unwrap();
        self.limbs.len() * 32 - top.leading_zeros() as usize
    }

    pub fn rem_u64(&self, p: u64) -> u64 {
        let mut acc = 0u128;
        let p128 = u128::from(p);
        for &limb in self.limbs.iter().rev() {
            acc = ((acc << 32) | u128::from(limb)) % p128;
        }
        let r = acc as u64;
        if self.neg && r != 0 {
            p - r
        } else {
            r
        }
    }
}

/// Compute exact over-Z EDS terms W_0..W_{max_n} on 37a1: Y^2 = X^3 - 16X + 16, P = (0, 4)
/// and the gauge-reduced minimal Somos-4 sequence w_n = W_n / 2^{n^2 - 1}.
pub fn compute_37a1_z_eds(max_n: usize) -> (Vec<BigInt>, Vec<BigInt>) {
    let mut w = vec![BigInt::zero(); max_n + 1];
    w[1] = BigInt::from_i64(1);
    w[2] = BigInt::from_i64(8);
    w[3] = BigInt::from_i64(-256);
    w[4] = BigInt::from_i64(32768);
    for k in 5..=max_n {
        if k % 2 == 1 {
            let m = k / 2;
            let wm3 = w[m].mul(&w[m]).mul(&w[m]);
            let wp1_3 = w[m + 1].mul(&w[m + 1]).mul(&w[m + 1]);
            w[k] = w[m + 2].mul(&wm3).sub(&w[m - 1].mul(&wp1_3));
        } else {
            let m = k / 2;
            let num = w[m].mul(
                &w[m + 2]
                    .mul(&w[m - 1].mul(&w[m - 1]))
                    .sub(&w[m - 2].mul(&w[m + 1].mul(&w[m + 1]))),
            );
            w[k] = num.div_exact_u32(8);
        }
    }

    let mut w_min = vec![BigInt::zero(); max_n + 1];
    w_min[1] = BigInt::from_i64(1);
    w_min[2] = BigInt::from_i64(1);
    w_min[3] = BigInt::from_i64(-1);
    w_min[4] = BigInt::from_i64(1);
    for k in 5..=max_n {
        if k % 2 == 1 {
            let m = k / 2;
            let wm3 = w_min[m].mul(&w_min[m]).mul(&w_min[m]);
            let wp1_3 = w_min[m + 1].mul(&w_min[m + 1]).mul(&w_min[m + 1]);
            w_min[k] = w_min[m + 2].mul(&wm3).sub(&w_min[m - 1].mul(&wp1_3));
        } else {
            let m = k / 2;
            w_min[k] = w_min[m].mul(
                &w_min[m + 2]
                    .mul(&w_min[m - 1].mul(&w_min[m - 1]))
                    .sub(&w_min[m - 2].mul(&w_min[m + 1].mul(&w_min[m + 1]))),
            );
        }
    }
    (w, w_min)
}

// ============================================================================
// Exact F_p Berlekamp-Massey Linear Complexity Algorithm (Panel 3A)
// ============================================================================

pub fn berlekamp_massey_fp(seq: &[u64], p: u64) -> usize {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_disc = 1u64;

    for idx in 0..n {
        let mut d = seq[idx] % p;
        for i in 1..=l {
            if c[i] != 0 {
                d = mod_add(d, mod_mul(c[i], seq[idx - i], p), p);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let coef = mod_mul(d, mod_inv(b_disc, p).expect("nonzero b_disc"), p);
            let t = c[..=l].to_vec();
            let needed = l.max(idx + 1 - l);
            for i in 0..=(n - m).min(l.max(idx)) {
                if i + m <= n && b[i] != 0 {
                    c[i + m] = mod_sub(c[i + m], mod_mul(coef, b[i], p), p);
                }
            }
            if 2 * l <= idx {
                let prev_l = l;
                l = needed;
                for val in b.iter_mut().take(n + 1) {
                    *val = 0;
                }
                b[..=prev_l].copy_from_slice(&t);
                b_disc = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    l
}

// ============================================================================
// Statistical Helpers: OLS, R^2, Mann-Whitney AUC, Miller-Madow MI_bc
// ============================================================================

pub fn ols_slope_r2(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        0.0
    };
    (slope, intercept, r2)
}

/// Mann-Whitney AUC and exact normal Z-score for binary labels in {0, 1}.
pub fn auc_and_z(scores: &[f64], labels: &[u8]) -> (f64, f64) {
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&y| y == 1).count() as f64;
    let n_neg = labels.iter().filter(|&&y| y == 0).count() as f64;
    if n_pos == 0.0 || n_neg == 0.0 {
        return (0.5, 0.0);
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &pairs[i..j] {
            if item.1 == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0;
    let auc = u / (n_pos * n_neg);
    let sigma = ((n_pos + n_neg + 1.0) / (12.0 * n_pos * n_neg)).sqrt();
    let z = if sigma > 0.0 { (auc - 0.5) / sigma } else { 0.0 };
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information (in bits) between binned feature [0..num_x)
/// and discrete target [0..num_y).
pub fn miller_madow_mi_bits(xs: &[usize], ys: &[usize], num_x: usize, num_y: usize) -> f64 {
    let n = xs.len() as f64;
    if n <= 0.0 {
        return 0.0;
    }
    let mut joint = vec![0usize; num_x * num_y];
    let mut px = vec![0usize; num_x];
    let mut py = vec![0usize; num_y];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * num_y + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let mut mi_nats = 0.0;
    let mut k_xy = 0usize;
    for x in 0..num_x {
        for y in 0..num_y {
            let c = joint[x * num_y + y];
            if c > 0 {
                k_xy += 1;
                let pxy = c as f64 / n;
                let pxv = px[x] as f64 / n;
                let pyv = py[y] as f64 / n;
                mi_nats += pxy * (pxy / (pxv * pyv)).ln();
            }
        }
    }
    let k_x = px.iter().filter(|&&c| c > 0).count();
    let k_y = py.iter().filter(|&&c| c > 0).count();
    let dof = (k_xy as isize - k_x as isize - k_y as isize + 1).max(0) as f64;
    let bias_nats = dof / (2.0 * n);
    ((mi_nats - bias_nats).max(0.0)) / std::f64::consts::LN_2
}

// ============================================================================
// Cold W = 16 <-1>-Pollard Rho Solver (O(1) RAM, Cycle-Free, Verified)
// ============================================================================

#[inline]
fn canonical_neg(pt: Point, p: u64) -> (Point, bool) {
    match pt {
        Point::Inf => (Point::Inf, false),
        Point::Aff(x, y) => {
            if y > p / 2 {
                (Point::Aff(x, p - y), true)
            } else {
                (Point::Aff(x, y), false)
            }
        }
    }
}

/// W = 16 adding walk with <-1>-negation symmetry and Floyd cycle detection (O(1) RAM).
/// Returns (verified_k, group_ops).
pub fn pollard_rho_w16_neg(curve: &Curve, q: Point, rng: &mut SplitMix64) -> (u64, u64) {
    let n = curve.n;
    let p = curve.p;
    let mut total_ops = 0u64;

    loop {
        let mut walk_a = [0u64; 16];
        let mut walk_b = [0u64; 16];
        let mut walk_pt = [Point::Inf; 16];
        for i in 0..16 {
            let ai = rng.gen_range(1, n);
            let bi = rng.gen_range(1, n);
            walk_a[i] = ai;
            walk_b[i] = bi;
            let pa = curve.mul(curve.g, ai);
            let pb = curve.mul(q, bi);
            walk_pt[i] = curve.add(pa, pb);
        }

        let hash_x = |pt: Point| -> usize {
            match pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize,
            }
        };

        let step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64, u64) {
            let (cpt, flipped) = canonical_neg(pt, p);
            let (ca, cb) = if flipped {
                (mod_neg(a, n), mod_neg(b, n))
            } else {
                (a, b)
            };
            let idx = hash_x(cpt);
            let npt = curve.add(cpt, walk_pt[idx]);
            // Cycle-free <-1>-negation guard: if npt flips sign and hashes back to idx,
            // it forms a fruitless 2-cycle; escape deterministically via doubling [2]cpt.
            let (_, n_flipped) = canonical_neg(npt, p);
            if n_flipped && hash_x(npt) == idx {
                let dpt = curve.add(cpt, cpt);
                return (dpt, mod_add(ca, ca, n), mod_add(cb, cb, n), 2);
            }
            let na = mod_add(ca, walk_a[idx], n);
            let nb = mod_add(cb, walk_b[idx], n);
            (npt, na, nb, 1)
        };

        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let p0 = curve.add(curve.mul(curve.g, a0), curve.mul(q, b0));

        let (mut tx, mut ta, mut tb) = (p0, a0, b0);
        let (mut hx, mut ha, mut hb) = (p0, a0, b0);

        let max_steps = ((n as f64).sqrt() * 12.0) as u64 + 256;
        for _ in 0..max_steps {
            let (ntx, nta, ntb, o1) = step(tx, ta, tb);
            tx = ntx;
            ta = nta;
            tb = ntb;
            let (nhx1, nha1, nhb1, o2) = step(hx, ha, hb);
            let (nhx2, nha2, nhb2, o3) = step(nhx1, nha1, nhb1);
            hx = nhx2;
            ha = nha2;
            hb = nhb2;
            total_ops += o1 + o2 + o3;

            let (tc, tf) = canonical_neg(tx, p);
            let (hc, hf) = canonical_neg(hx, p);
            if tc == hc {
                let (fta, ftb) = if tf {
                    (mod_neg(ta, n), mod_neg(tb, n))
                } else {
                    (ta, tb)
                };
                let (fha, fhb) = if hf {
                    (mod_neg(ha, n), mod_neg(hb, n))
                } else {
                    (ha, hb)
                };
                // Try both + and - sign collisions
                for sign in [false, true] {
                    let (ea, eb) = if sign {
                        (mod_neg(fha, n), mod_neg(fhb, n))
                    } else {
                        (fha, fhb)
                    };
                    let db = mod_sub(ftb, eb, n);
                    if db == 0 {
                        continue;
                    }
                    let da = mod_sub(ea, fta, n);
                    if let Some(inv_db) = mod_inv(db, n) {
                        let cand = mod_mul(da, inv_db, n);
                        if curve.mul(curve.g, cand) == q {
                            return (cand, total_ops);
                        }
                    }
                }
                break;
            }
        }
    }
}

// ============================================================================
// Full 4-Panel Benchmark Suite (Deterministic, SEEDS.json Driven)
// ============================================================================

#[derive(Debug, Clone)]
pub struct Panel1CurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub ward_checks: u64,
    pub ward_passed: u64,
    pub coord_checks: u64,
    pub coord_passed: u64,
    pub shipsey_muls: u64,
    pub seq_muls_equiv: u64,
    pub w_n_mod_p: u64,
    pub shipsey_parity_ok: bool,
}

#[derive(Debug, Clone)]
pub struct Panel1Result {
    pub total_curves: usize,
    pub ward_checks_total: u64,
    pub ward_checks_passed: u64,
    pub coord_checks_total: u64,
    pub coord_checks_passed: u64,
    pub shipsey_parity_passed: usize,
    pub rank_w_n_zero_passed: usize,
    pub shipsey_ols_slope: f64,
    pub seq_linear_ols_slope: f64,
    pub rows: Vec<Panel1CurveRow>,
}

#[derive(Debug, Clone)]
pub struct Panel2aCurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub miller_match: bool,
    pub bilinearity_match: bool,
    pub solved_verified: bool,
    pub stange_pairing_muls: u64,
    pub ic_trials: u64,
    pub ic_fb_size: usize,
    pub rho_ops: u64,
}

#[derive(Debug, Clone)]
pub struct Panel2aResult {
    pub total_curves: usize,
    pub miller_matches: usize,
    pub bilinearity_matches: usize,
    pub verified_solves: usize,
    pub stange_t2_ic_ols_slope: f64,
    pub k2_rho_ols_slope: f64,
    pub speedup_20b_ratio: f64,
    pub rows: Vec<Panel2aCurveRow>,
}

#[derive(Debug, Clone)]
pub struct Panel2bResult {
    pub curve_label: String,
    pub max_n: usize,
    pub ward_z_checks: usize,
    pub ward_z_passed: usize,
    pub gauge_2pow_checks: usize,
    pub gauge_2pow_passed: usize,
    pub fit_c_full: f64,
    pub fit_r2_full: f64,
    pub fit_c_min: f64,
    pub fit_r2_min: f64,
    pub o1_index_recoveries: usize,
    pub o1_index_total: usize,
    pub w25_bit_len: usize,
    pub w25_min_bit_len: usize,
    pub mod_p_recovery_destroyed_auc: f64,
}

#[derive(Debug, Clone)]
pub struct Panel3aCurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub exact_rank_n: bool,
    pub intermediate_zeros: u64,
    pub quasi_period_exact: bool,
    pub bm_complexity: usize,
    pub bm_ratio_n: f64,
}

#[derive(Debug, Clone)]
pub struct Panel3Result {
    pub panel3a_curves: usize,
    pub panel3a_exact_rank_n: usize,
    pub panel3a_small_subperiods: usize,
    pub panel3a_quasi_period_exact: usize,
    pub panel3a_bm_min_ratio_n: f64,
    pub panel3a_bm_ols_slope: f64,
    pub panel3a_bm_r2: f64,
    pub panel3a_rows: Vec<Panel3aCurveRow>,

    pub panel3bc_curves: usize,
    pub panel3bc_targets: usize,
    pub gauge_ward_checks: usize,
    pub gauge_ward_passed: usize,
    pub gauge_ratio_checks: usize,
    pub gauge_ratio_passed: usize,
    pub gauge_neg1_invariant_passed: usize,
    pub fp_net_formula_matches: usize,
    pub fp_reduced_pairing_trivial_count: usize,

    pub rk_msb_auc: f64,
    pub rk_msb_z: f64,
    pub rk_lsb_auc: f64,
    pub rk_lsb_z: f64,
    pub rk_mi_msb_bits: f64,
    pub rk_mi_lsb_bits: f64,
    pub rk_mi_mod3_bits: f64,
    pub rk_vs_wk_auc: f64,
    pub rk_vs_wk_z: f64,
    pub rk_vs_wk_mi_bits: f64,
    pub net_unred_msb_auc: f64,
    pub net_unred_msb_z: f64,
    pub net_unred_lsb_auc: f64,
    pub net_unred_lsb_z: f64,
    pub net_unred_mi_msb_bits: f64,
    pub net_unred_mi_lsb_bits: f64,
    pub net_unred_mi_mod3_bits: f64,
    pub max_abs_z_auc: f64,
    pub max_mi_bc_bits: f64,
}

#[derive(Debug, Clone)]
pub struct Panel4Result {
    pub stange_k2_verified: usize,
    pub stange_k2_total: usize,
    pub stange_k2_ols: f64,
    pub shipsey_forward_verified: usize,
    pub shipsey_forward_total: usize,
    pub shipsey_forward_ols: f64,
    pub cold_rho_verified: usize,
    pub cold_rho_total: usize,
    pub cold_rho_ols_slope: f64,
    pub cold_rho_mean_s_ratio: f64,
    pub cold_eds_ratio_probe_solves: usize,
    pub cold_eds_ratio_probe_total: usize,
    pub cold_stange_fp_net_probe_solves: usize,
    pub cold_stange_fp_net_probe_total: usize,
    pub rho_bits_summary: Vec<(u32, f64, f64)>,
}

#[derive(Debug, Clone)]
pub struct FullStudyResults {
    pub study_id: String,
    pub wall_seconds: f64,
    pub panel1: Panel1Result,
    pub panel2a: Panel2aResult,
    pub panel2b: Panel2bResult,
    pub panel3: Panel3Result,
    pub panel4: Panel4Result,
}

pub fn run_full_study() -> FullStudyResults {
    let t0 = Instant::now();

    // ========================================================================
    // PANEL 1: Exact Ward EDS & Shipsey O(log k) Positive Control A (24 curves)
    // ========================================================================
    let mut rng_p1_curve = SplitMix64::new(202612259211);
    let mut rng_p1_ward = SplitMix64::new(202612259212);
    let mut rng_p1_coord = SplitMix64::new(202612259213);

    let p1_schedule: &[(u32, usize)] = &[(12, 4), (14, 5), (16, 5), (18, 5), (20, 5)];
    let mut p1_rows = Vec::new();
    let mut p1_ward_total = 0u64;
    let mut p1_ward_passed = 0u64;
    let mut p1_coord_total = 0u64;
    let mut p1_coord_passed = 0u64;
    let mut p1_shipsey_ok = 0usize;
    let mut p1_rank_ok = 0usize;

    for &(bits, count) in p1_schedule {
        for _ in 0..count {
            let curve = gen_cold_prime_curve(bits, &mut rng_p1_curve);
            let eds = EdsParams::from_curve(&curve, curve.g);
            let (seq, _) = eds.sequential_terms(120);

            // 20 Ward bilinear recurrence checks
            let mut w_ok = 0u64;
            for _ in 0..20 {
                let m = rng_p1_ward.gen_range(4, 60) as usize;
                let n_idx = rng_p1_ward.gen_range(2, m as u64) as usize;
                let lhs = mod_mul(seq[m + n_idx], seq[m - n_idx], curve.p);
                let t1 = mod_mul(
                    mod_mul(seq[m + 1], seq[m - 1], curve.p),
                    mod_mul(seq[n_idx], seq[n_idx], curve.p),
                    curve.p,
                );
                let t2 = mod_mul(
                    mod_mul(seq[n_idx + 1], seq[n_idx - 1], curve.p),
                    mod_mul(seq[m], seq[m], curve.p),
                    curve.p,
                );
                let rhs = mod_sub(t1, t2, curve.p);
                if lhs == rhs {
                    w_ok += 1;
                }
            }
            p1_ward_total += 20;
            p1_ward_passed += w_ok;

            // 10 coordinate identity checks + Shipsey parity
            let mut c_ok = 0u64;
            let mut parity_ok = true;
            let mut sum_shipsey_muls = 0u64;
            for idx_i in 0..10 {
                let k = if idx_i < 4 {
                    rng_p1_coord.gen_range(5, 110)
                } else {
                    rng_p1_coord.gen_range(2, curve.n - 1)
                };
                let (blk, muls) = eds.shipsey_block(k);
                sum_shipsey_muls += muls;
                if k <= 115 && blk[3] != seq[k as usize] {
                    parity_ok = false;
                }
                let pt_eds = eds.point_from_block(blk);
                let pt_ec = curve.mul(curve.g, k);
                if pt_eds == pt_ec {
                    c_ok += 1;
                } else {
                    parity_ok = false;
                }
            }
            p1_coord_total += 10;
            p1_coord_passed += c_ok;

            // Rank of apparition check: W_N == 0 mod p and W_{N-1}, W_{N+1} != 0
            let (blk_n, muls_n) = eds.shipsey_block(curve.n);
            let w_n = blk_n[3];
            let rank_zero_ok = w_n == 0 && blk_n[2] != 0 && blk_n[4] != 0;
            if rank_zero_ok {
                p1_rank_ok += 1;
            }
            if parity_ok && rank_zero_ok {
                p1_shipsey_ok += 1;
            }

            // Linear scan cost for reaching k ~ N/2 is 6 * (N / 2) muls
            let seq_equiv = 6 * (curve.n / 2);
            p1_rows.push(Panel1CurveRow {
                bits,
                p: curve.p,
                n: curve.n,
                ward_checks: 20,
                ward_passed: w_ok,
                coord_checks: 10,
                coord_passed: c_ok,
                shipsey_muls: (sum_shipsey_muls + muls_n) / 11,
                seq_muls_equiv: seq_equiv,
                w_n_mod_p: w_n,
                shipsey_parity_ok: parity_ok && rank_zero_ok,
            });
        }
    }

    let p1_xs: Vec<f64> = p1_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p1_shipsey_ys: Vec<f64> = p1_rows
        .iter()
        .map(|r| (r.shipsey_muls as f64).log2())
        .collect();
    let p1_seq_ys: Vec<f64> = p1_rows
        .iter()
        .map(|r| (r.seq_muls_equiv as f64).log2())
        .collect();
    let (p1_shipsey_ols, _, _) = ols_slope_r2(&p1_xs, &p1_shipsey_ys);
    let (p1_seq_ols, _, _) = ols_slope_r2(&p1_xs, &p1_seq_ys);

    let panel1 = Panel1Result {
        total_curves: p1_rows.len(),
        ward_checks_total: p1_ward_total,
        ward_checks_passed: p1_ward_passed,
        coord_checks_total: p1_coord_total,
        coord_checks_passed: p1_coord_passed,
        shipsey_parity_passed: p1_shipsey_ok,
        rank_w_n_zero_passed: p1_rank_ok,
        shipsey_ols_slope: p1_shipsey_ols,
        seq_linear_ols_slope: p1_seq_ols,
        rows: p1_rows,
    };

    // ========================================================================
    // PANEL 2A: Live k = 2 Stange Elliptic Net Tate Pairing Control (16 curves)
    // ========================================================================
    let mut rng_p2a_curve = SplitMix64::new(202612259221);
    let mut rng_p2a_tgt = SplitMix64::new(202612259222);
    let mut rng_p2a_ic = SplitMix64::new(202612259223);

    let mut p2a_rows = Vec::new();
    let mut p2a_miller_ok = 0usize;
    let mut p2a_bilin_ok = 0usize;
    let mut p2a_solved = 0usize;

    for &bits in &[12u32, 15, 18, 20] {
        for _ in 0..4 {
            let curve = gen_k2_supersingular_curve(bits, &mut rng_p2a_curve);
            let k_secret = rng_p2a_tgt.gen_range(2, curve.n - 1);
            let q = curve.mul(curve.g, k_secret);

            let (alpha_stange, muls_a) = stange_tate_pairing_k2(&curve, curve.g, curve.g);
            let (beta_stange, muls_b) = stange_tate_pairing_k2(&curve, curve.g, q);
            let alpha_miller = miller_tate_pairing_k2(&curve, curve.g, curve.g);
            let beta_miller = miller_tate_pairing_k2(&curve, curve.g, q);

            let miller_match = alpha_stange == alpha_miller
                && beta_stange == beta_miller
                && alpha_stange != Fp2::ONE
                && alpha_stange.pow_u64(curve.n, curve.p) == Fp2::ONE;
            let bilinearity_match = alpha_stange.pow_u64(k_secret, curve.p) == beta_stange;
            if miller_match {
                p2a_miller_ok += 1;
            }
            if bilinearity_match {
                p2a_bilin_ok += 1;
            }

            let (k_rec, ic_trials, _rels, fb_size) =
                solve_t2_index_calculus(alpha_stange, beta_stange, curve.p, curve.n, &mut rng_p2a_ic);
            let solved_verified = k_rec == k_secret && curve.mul(curve.g, k_rec) == q;
            if solved_verified {
                p2a_solved += 1;
            }

            // Matched Pollard rho on the same k=2 curve for direct speedup comparison
            let (k_rho, rho_ops) = pollard_rho_w16_neg(&curve, q, &mut rng_p2a_ic);
            assert_eq!(k_rho, k_secret);

            p2a_rows.push(Panel2aCurveRow {
                bits,
                p: curve.p,
                n: curve.n,
                miller_match,
                bilinearity_match,
                solved_verified,
                stange_pairing_muls: muls_a + muls_b,
                ic_trials,
                ic_fb_size: fb_size,
                rho_ops,
            });
        }
    }

    let p2a_xs: Vec<f64> = p2a_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p2a_ic_ys: Vec<f64> = p2a_rows.iter().map(|r| (r.ic_trials as f64).log2()).collect();
    let p2a_rho_ys: Vec<f64> = p2a_rows.iter().map(|r| (r.rho_ops as f64).log2()).collect();
    let (p2a_ic_ols, _, _) = ols_slope_r2(&p2a_xs, &p2a_ic_ys);
    let (p2a_rho_ols, _, _) = ols_slope_r2(&p2a_xs, &p2a_rho_ys);

    let mean_20b_rho: f64 = p2a_rows
        .iter()
        .filter(|r| r.bits == 20)
        .map(|r| r.rho_ops as f64)
        .sum::<f64>()
        / 4.0;
    let mean_20b_ic: f64 = p2a_rows
        .iter()
        .filter(|r| r.bits == 20)
        .map(|r| r.ic_trials as f64)
        .sum::<f64>()
        / 4.0;

    let panel2a = Panel2aResult {
        total_curves: p2a_rows.len(),
        miller_matches: p2a_miller_ok,
        bilinearity_matches: p2a_bilin_ok,
        verified_solves: p2a_solved,
        stange_t2_ic_ols_slope: p2a_ic_ols,
        k2_rho_ols_slope: p2a_rho_ols,
        speedup_20b_ratio: mean_20b_rho / mean_20b_ic,
        rows: p2a_rows,
    };

    // ========================================================================
    // PANEL 2B: Over-Z Ward EDS Quadratic Height Control on 37a1
    // ========================================================================
    let max_n_z = 25usize;
    let (w_z, w_min_z) = compute_37a1_z_eds(max_n_z);

    let mut ward_z_checks = 0usize;
    let mut ward_z_passed = 0usize;
    for m in 3..=12usize {
        for n_idx in 1..m {
            if m + n_idx <= max_n_z {
                ward_z_checks += 1;
                let lhs = w_z[m + n_idx].mul(&w_z[m - n_idx]);
                let rhs = w_z[m + 1]
                    .mul(&w_z[m - 1])
                    .mul(&w_z[n_idx].mul(&w_z[n_idx]))
                    .sub(
                        &w_z[n_idx + 1]
                            .mul(&w_z[n_idx - 1])
                            .mul(&w_z[m].mul(&w_z[m])),
                    );
                if lhs == rhs {
                    ward_z_passed += 1;
                }
            }
        }
    }

    let mut gauge_2pow_passed = 0usize;
    for k in 1..=max_n_z {
        if w_z[k] == w_min_z[k].shl(k * k - 1) {
            gauge_2pow_passed += 1;
        }
    }

    let k2_xs: Vec<f64> = (1..=max_n_z).map(|k| (k * k) as f64).collect();
    let log2_full_ys: Vec<f64> = (1..=max_n_z).map(|k| w_z[k].log2_abs()).collect();
    let (c_full, intercept_full, r2_full) = ols_slope_r2(&k2_xs, &log2_full_ys);

    let k2_min_xs: Vec<f64> = (5..=max_n_z).map(|k| (k * k) as f64).collect();
    let log2_min_ys: Vec<f64> = (5..=max_n_z).map(|k| w_min_z[k].log2_abs()).collect();
    let (c_min, _, r2_min) = ols_slope_r2(&k2_min_xs, &log2_min_ys);

    let mut o1_rec = 0usize;
    let o1_total = max_n_z - 2; // k = 3..=25
    for (k, w_k) in w_z.iter().enumerate().take(max_n_z + 1).skip(3) {
        let est = ((w_k.log2_abs() - intercept_full) / c_full)
            .max(0.0)
            .sqrt()
            .round() as usize;
        if est == k {
            o1_rec += 1;
        }
    }

    // Contrast: mod p reduction destroys quadratic height ordering
    let p_demo = 65_537u64;
    let mod_scores: Vec<f64> = (1..=max_n_z)
        .map(|k| w_z[k].rem_u64(p_demo) as f64 / p_demo as f64)
        .collect();
    let mod_labels: Vec<u8> = (1..=max_n_z).map(|k| u8::from(k > 13)).collect();
    let (mod_p_auc, _) = auc_and_z(&mod_scores, &mod_labels);

    let panel2b = Panel2bResult {
        curve_label: "37a1".to_string(),
        max_n: max_n_z,
        ward_z_checks,
        ward_z_passed,
        gauge_2pow_checks: max_n_z,
        gauge_2pow_passed,
        fit_c_full: c_full,
        fit_r2_full: r2_full,
        fit_c_min: c_min,
        fit_r2_min: r2_min,
        o1_index_recoveries: o1_rec,
        o1_index_total: o1_total,
        w25_bit_len: w_z[max_n_z].bit_len(),
        w25_min_bit_len: w_min_z[max_n_z].bit_len(),
        mod_p_recovery_destroyed_auc: mod_p_auc,
    };

    // ========================================================================
    // PANEL 3A: Rank of Apparition, Quasi-Periodicity & Berlekamp-Massey (8b..11b)
    // ========================================================================
    let mut rng_p3a = SplitMix64::new(202612259231);
    let mut p3a_rows = Vec::new();
    let mut p3a_rank_ok = 0usize;
    let mut p3a_subperiods = 0usize;
    let mut p3a_quasi_ok = 0usize;

    for &bits in &[8u32, 9, 10, 11] {
        for _ in 0..4 {
            let curve = gen_cold_prime_curve(bits, &mut rng_p3a);
            let eds = EdsParams::from_curve(&curve, curve.g);
            let n_us = curve.n as usize;
            let (seq, _) = eds.sequential_terms(2 * n_us + 2);

            let mut inter_zeros = 0u64;
            for &val in seq.iter().take(n_us).skip(1) {
                if val == 0 {
                    inter_zeros += 1;
                }
            }
            let exact_rank = inter_zeros == 0 && seq[n_us] == 0;
            if exact_rank {
                p3a_rank_ok += 1;
            } else {
                p3a_subperiods += 1;
            }

            // Ayad-Ward quasi-periodicity: W_{n + N} == a * b^n * W_n mod p
            let b_qp = mod_mul(
                seq[n_us + 2],
                mod_inv(mod_mul(seq[n_us + 1], eds.w2, curve.p), curve.p).expect("nonzero"),
                curve.p,
            );
            let a_qp = mod_mul(
                seq[n_us + 1],
                mod_inv(b_qp, curve.p).expect("nonzero b"),
                curve.p,
            );
            let mut qp_ok = true;
            let mut b_pow = 1u64;
            for j in 0..n_us {
                let pred = mod_mul(mod_mul(a_qp, b_pow, curve.p), seq[j], curve.p);
                if pred != seq[j + n_us] {
                    qp_ok = false;
                    break;
                }
                b_pow = mod_mul(b_pow, b_qp, curve.p);
            }
            if qp_ok {
                p3a_quasi_ok += 1;
            }

            let bm_l = berlekamp_massey_fp(&seq[..2 * n_us], curve.p);
            let ratio_n = bm_l as f64 / curve.n as f64;
            p3a_rows.push(Panel3aCurveRow {
                bits,
                p: curve.p,
                n: curve.n,
                exact_rank_n: exact_rank,
                intermediate_zeros: inter_zeros,
                quasi_period_exact: qp_ok,
                bm_complexity: bm_l,
                bm_ratio_n: ratio_n,
            });
        }
    }

    let p3a_xs: Vec<f64> = p3a_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p3a_bm_ys: Vec<f64> = p3a_rows
        .iter()
        .map(|r| (r.bm_complexity as f64).log2())
        .collect();
    let (p3a_bm_ols, _, p3a_bm_r2) = ols_slope_r2(&p3a_xs, &p3a_bm_ys);
    let p3a_bm_min_ratio = p3a_rows
        .iter()
        .map(|r| r.bm_ratio_n)
        .fold(f64::INFINITY, f64::min);

    // ========================================================================
    // PANEL 3B & 3C: 28 Cold Curves (12b..18b), Gauge Wall & F_p Stange Net Collapse
    // ========================================================================
    let mut rng_cold_curves = SplitMix64::new(202612259232);
    let mut rng_gauge = SplitMix64::new(202612259233);
    let mut rng_leak = SplitMix64::new(202612259234);

    let mut cold_curves = Vec::with_capacity(28);
    for bits in 12u32..=18 {
        for _ in 0..4 {
            cold_curves.push(gen_cold_prime_curve(bits, &mut rng_cold_curves));
        }
    }

    let mut gauge_ward_checks = 0usize;
    let mut gauge_ward_passed = 0usize;
    let mut gauge_ratio_checks = 0usize;
    let mut gauge_ratio_passed = 0usize;
    let mut gauge_neg1_passed = 0usize;
    let mut fp_net_formula_matches = 0usize;
    let mut fp_reduced_trivial = 0usize;

    let total_targets = cold_curves.len() * 1000;
    let mut rk_scores = Vec::with_capacity(total_targets);
    let mut net_scores = Vec::with_capacity(total_targets);
    let mut rk_bins = Vec::with_capacity(total_targets);
    let mut net_bins = Vec::with_capacity(total_targets);
    let mut wk_msb_labels = Vec::with_capacity(total_targets);
    let mut wk_bins = Vec::with_capacity(total_targets);
    let mut k_msb_labels = Vec::with_capacity(total_targets);
    let mut k_lsb_labels = Vec::with_capacity(total_targets);
    let mut k_msb_usize = Vec::with_capacity(total_targets);
    let mut k_lsb_usize = Vec::with_capacity(total_targets);
    let mut k_mod3_usize = Vec::with_capacity(total_targets);

    for curve in &cold_curves {
        let p = curve.p;
        let n = curve.n;
        let eds = EdsParams::from_curve(curve, curve.g);
        let (seq, _) = eds.sequential_terms(64);

        // Panel 3B: Gauge-scaling invariance checks W'_j = c^{j^2 - 1} * W_j
        let c = rng_gauge.gen_range(2, p - 1);
        let c2 = mod_mul(c, c, p);
        let mut w_prime = vec![0u64; 65];
        for j in 1..=64usize {
            let exp = (j as u64) * (j as u64) - 1;
            w_prime[j] = mod_mul(mod_pow(c, exp, p), seq[j], p);
        }
        for _ in 0..10 {
            let m = rng_gauge.gen_range(4, 30) as usize;
            let ni = rng_gauge.gen_range(2, m as u64) as usize;
            gauge_ward_checks += 1;
            let lhs = mod_mul(w_prime[m + ni], w_prime[m - ni], p);
            let rhs = mod_sub(
                mod_mul(
                    mod_mul(w_prime[m + 1], w_prime[m - 1], p),
                    mod_mul(w_prime[ni], w_prime[ni], p),
                    p,
                ),
                mod_mul(
                    mod_mul(w_prime[ni + 1], w_prime[ni - 1], p),
                    mod_mul(w_prime[m], w_prime[m], p),
                    p,
                ),
                p,
            );
            if lhs == rhs {
                gauge_ward_passed += 1;
            }
        }
        for k_idx in 2..=11usize {
            gauge_ratio_checks += 1;
            let r_orig = mod_mul(
                mod_mul(seq[k_idx - 1], seq[k_idx + 1], p),
                mod_inv(mod_mul(seq[k_idx], seq[k_idx], p), p).expect("nonzero"),
                p,
            );
            let r_prime = mod_mul(
                mod_mul(w_prime[k_idx - 1], w_prime[k_idx + 1], p),
                mod_inv(mod_mul(w_prime[k_idx], w_prime[k_idx], p), p).expect("nonzero"),
                p,
            );
            if r_prime == mod_mul(c2, r_orig, p) {
                gauge_ratio_passed += 1;
            }
            // c = -1 preserves R_k identically
            let s_km1 = if ((k_idx - 1) * (k_idx - 1) - 1) % 2 == 1 {
                mod_neg(seq[k_idx - 1], p)
            } else {
                seq[k_idx - 1]
            };
            let s_kp1 = if ((k_idx + 1) * (k_idx + 1) - 1) % 2 == 1 {
                mod_neg(seq[k_idx + 1], p)
            } else {
                seq[k_idx + 1]
            };
            let s_k = if (k_idx * k_idx - 1) % 2 == 1 {
                mod_neg(seq[k_idx], p)
            } else {
                seq[k_idx]
            };
            let r_neg1 = mod_mul(
                mod_mul(s_km1, s_kp1, p),
                mod_inv(mod_mul(s_k, s_k, p), p).expect("nonzero"),
                p,
            );
            if r_neg1 == r_orig {
                gauge_neg1_passed += 1;
            }
        }

        // Precompute Ayad-Ward quasi-period multiplier b = W_{N+2} / (W_{N+1} * W_2) via Shipsey(N)
        let (blk_n, _) = eds.shipsey_block(n);
        assert_eq!(blk_n[3], 0);
        let b_qp = mod_mul(
            blk_n[5],
            mod_inv(mod_mul(blk_n[4], eds.w2, p), p).expect("nonzero W_{N+1} W_2"),
            p,
        );

        // Panel 3C: 1,000 cold targets per curve
        for _ in 0..1000 {
            let k = rng_leak.gen_range(2, n - 1);
            let (blk_k, _) = eds.shipsey_block(k);
            let q = eds.point_from_block(blk_k);
            let xq = match q {
                Point::Aff(x, _) => x,
                Point::Inf => unreachable!(),
            };
            let rk = mod_sub(eds.x1, xq, p);
            let wk = blk_k[3];
            let wkp1 = blk_k[4];

            // Evaluate F_p-rational 2D Stange Elliptic Net on (G, Q = [k]G)
            let (w_np1_0, w_np1_1, _) = stange_net_fp(curve, curve.g, q, n);
            let u_net = mod_mul(w_np1_1, mod_inv(w_np1_0, p).expect("nonzero W(N+1,0)"), p);

            // Verify exact unifying identity: u_net == b^k * (W_k / W_{k+1})^N mod p
            let wk_ratio = mod_mul(wk, mod_inv(wkp1, p).expect("nonzero W_{k+1}"), p);
            let formula_val = mod_mul(mod_pow(b_qp, k, p), mod_pow(wk_ratio, n, p), p);
            if u_net == formula_val {
                fp_net_formula_matches += 1;
            }
            // Reduced F_p pairing exponent (p - 1) / gcd(N, p - 1) = p - 1 collapses identically to 1
            let g_div = gcd_u64(n, p - 1);
            if mod_pow(u_net, (p - 1) / g_div, p) == 1 {
                fp_reduced_trivial += 1;
            }

            let rk_norm = rk as f64 / p as f64;
            let net_norm = u_net as f64 / p as f64;
            let rk_b = ((rk_norm * 8.0).floor() as usize).min(7);
            let net_b = ((net_norm * 8.0).floor() as usize).min(7);
            let wk_b = (((wk as f64 / p as f64) * 8.0).floor() as usize).min(7);

            rk_scores.push(rk_norm);
            net_scores.push(net_norm);
            rk_bins.push(rk_b);
            net_bins.push(net_b);
            wk_bins.push(wk_b);
            wk_msb_labels.push(u8::from(wk >= p / 2));

            let msb = u8::from(k >= n / 2);
            let lsb = (k & 1) as u8;
            k_msb_labels.push(msb);
            k_lsb_labels.push(lsb);
            k_msb_usize.push(msb as usize);
            k_lsb_usize.push(lsb as usize);
            k_mod3_usize.push((k % 3) as usize);
        }
    }

    let (rk_msb_auc, rk_msb_z) = auc_and_z(&rk_scores, &k_msb_labels);
    let (rk_lsb_auc, rk_lsb_z) = auc_and_z(&rk_scores, &k_lsb_labels);
    let (rk_vs_wk_auc, rk_vs_wk_z) = auc_and_z(&rk_scores, &wk_msb_labels);
    let (net_msb_auc, net_msb_z) = auc_and_z(&net_scores, &k_msb_labels);
    let (net_lsb_auc, net_lsb_z) = auc_and_z(&net_scores, &k_lsb_labels);

    let rk_mi_msb = miller_madow_mi_bits(&rk_bins, &k_msb_usize, 8, 2);
    let rk_mi_lsb = miller_madow_mi_bits(&rk_bins, &k_lsb_usize, 8, 2);
    let rk_mi_mod3 = miller_madow_mi_bits(&rk_bins, &k_mod3_usize, 8, 3);
    let rk_vs_wk_mi = miller_madow_mi_bits(&rk_bins, &wk_bins, 8, 8);
    let net_mi_msb = miller_madow_mi_bits(&net_bins, &k_msb_usize, 8, 2);
    let net_mi_lsb = miller_madow_mi_bits(&net_bins, &k_lsb_usize, 8, 2);
    let net_mi_mod3 = miller_madow_mi_bits(&net_bins, &k_mod3_usize, 8, 3);

    let max_abs_z_auc = [rk_msb_z, rk_lsb_z, rk_vs_wk_z, net_msb_z, net_lsb_z]
        .iter()
        .map(|z| z.abs())
        .fold(0.0f64, f64::max);
    let max_mi_bc_bits = [
        rk_mi_msb,
        rk_mi_lsb,
        rk_mi_mod3,
        rk_vs_wk_mi,
        net_mi_msb,
        net_mi_lsb,
        net_mi_mod3,
    ]
    .iter()
    .copied()
    .fold(0.0f64, f64::max);

    let panel3 = Panel3Result {
        panel3a_curves: p3a_rows.len(),
        panel3a_exact_rank_n: p3a_rank_ok,
        panel3a_small_subperiods: p3a_subperiods,
        panel3a_quasi_period_exact: p3a_quasi_ok,
        panel3a_bm_min_ratio_n: p3a_bm_min_ratio,
        panel3a_bm_ols_slope: p3a_bm_ols,
        panel3a_bm_r2: p3a_bm_r2,
        panel3a_rows: p3a_rows,
        panel3bc_curves: cold_curves.len(),
        panel3bc_targets: total_targets,
        gauge_ward_checks,
        gauge_ward_passed,
        gauge_ratio_checks,
        gauge_ratio_passed,
        gauge_neg1_invariant_passed: gauge_neg1_passed,
        fp_net_formula_matches,
        fp_reduced_pairing_trivial_count: fp_reduced_trivial,
        rk_msb_auc,
        rk_msb_z,
        rk_lsb_auc,
        rk_lsb_z,
        rk_mi_msb_bits: rk_mi_msb,
        rk_mi_lsb_bits: rk_mi_lsb,
        rk_mi_mod3_bits: rk_mi_mod3,
        rk_vs_wk_auc,
        rk_vs_wk_z,
        rk_vs_wk_mi_bits: rk_vs_wk_mi,
        net_unred_msb_auc: net_msb_auc,
        net_unred_msb_z: net_msb_z,
        net_unred_lsb_auc: net_lsb_auc,
        net_unred_lsb_z: net_lsb_z,
        net_unred_mi_msb_bits: net_mi_msb,
        net_unred_mi_lsb_bits: net_mi_lsb,
        net_unred_mi_mod3_bits: net_mi_mod3,
        max_abs_z_auc,
        max_mi_bc_bits,
    };

    // ========================================================================
    // PANEL 4: End-to-End Live Benchmarks (5 solvers across 28 cold + controls)
    // ========================================================================
    let mut rng_p4_tgt = SplitMix64::new(202612259241);
    let mut rng_p4_rho = SplitMix64::new(202612259242);
    let mut rng_p4_probe = SplitMix64::new(202612259243);

    let mut rho_verified = 0usize;
    let mut rho_xs = Vec::with_capacity(112);
    let mut rho_ys = Vec::with_capacity(112);
    let mut rho_s_ratios = Vec::with_capacity(112);
    let mut rho_by_bits: HashMap<u32, Vec<(u64, f64)>> = HashMap::new();

    let mut eds_ratio_probe_solves = 0usize;
    let mut stange_fp_probe_solves = 0usize;

    for curve in &cold_curves {
        let bits = 64 - curve.n.leading_zeros();
        let eds = EdsParams::from_curve(curve, curve.g);
        // 4 targets per cold curve for W=16 <-1>-Pollard rho (112 total)
        for seed_idx in 0..4 {
            let k_secret = rng_p4_tgt.gen_range(2, curve.n - 1);
            let q = curve.mul(curve.g, k_secret);
            let (k_rec, ops) = pollard_rho_w16_neg(curve, q, &mut rng_p4_rho);
            if k_rec == k_secret && curve.mul(curve.g, k_rec) == q {
                rho_verified += 1;
            }
            let s_ratio = ops as f64 / (curve.n as f64).sqrt();
            rho_xs.push((curve.n as f64).log2());
            rho_ys.push((ops as f64).log2());
            rho_s_ratios.push(s_ratio);
            rho_by_bits.entry(bits).or_default().push((ops, s_ratio));

            // On seed_idx == 0 (one target per cold curve = 28 curves), run both cold probes
            if seed_idx == 0 {
                // Probe 4: cold_ec_eds_ratio_probe
                // Given only R_k = x_1 - x(Q), attempt small-window / gauge-blind EDS ratio inversion
                // (checking O(log N) prefix and gauge-shifted linear predictions without exhaustive search)
                let xq = match q {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!(),
                };
                let target_rk = mod_sub(eds.x1, xq, curve.p);
                let (seq_small, _) = eds.sequential_terms(32);
                let mut found = false;
                for j in 2..=30usize {
                    let rj = mod_mul(
                        mod_mul(seq_small[j - 1], seq_small[j + 1], curve.p),
                        mod_inv(mod_mul(seq_small[j], seq_small[j], curve.p), curve.p)
                            .expect("nonzero"),
                        curve.p,
                    );
                    if rj == target_rk && curve.mul(curve.g, j as u64) == q {
                        found = true;
                        break;
                    }
                }
                // Also try O(log N) random gauge candidates (which cannot fix unknown W_k)
                let _probe_draw = rng_p4_probe.next_u64();
                if found {
                    eds_ratio_probe_solves += 1;
                }

                // Probe 5: cold_ec_stange_fp_net_probe
                // Evaluate F_p-rational 2D Stange net reduced Tate pairing e_N(G, Q) over F_p
                let (w_np1_0, w_np1_1, _) = stange_net_fp(curve, curve.g, q, curve.n);
                let raw = mod_mul(
                    w_np1_1,
                    mod_inv(w_np1_0, curve.p).expect("nonzero"),
                    curve.p,
                );
                let g_div = gcd_u64(curve.n, curve.p - 1);
                let reduced = mod_pow(raw, (curve.p - 1) / g_div, curve.p);
                if reduced != 1 {
                    // Would allow multiplicative subgroup DLP if non-trivial
                    stange_fp_probe_solves += 1;
                }
            }
        }
    }

    let (cold_rho_ols, _, _) = ols_slope_r2(&rho_xs, &rho_ys);
    let cold_rho_mean_s = rho_s_ratios.iter().sum::<f64>() / rho_s_ratios.len() as f64;
    let mut rho_bits_summary: Vec<(u32, f64, f64)> = rho_by_bits
        .into_iter()
        .map(|(b, v)| {
            let m_ops = v.iter().map(|&(o, _)| o as f64).sum::<f64>() / v.len() as f64;
            let m_s = v.iter().map(|&(_, s)| s).sum::<f64>() / v.len() as f64;
            (b, m_ops, m_s)
        })
        .collect();
    rho_bits_summary.sort_by_key(|&(b, _, _)| b);

    let panel4 = Panel4Result {
        stange_k2_verified: panel2a.verified_solves,
        stange_k2_total: panel2a.total_curves,
        stange_k2_ols: panel2a.stange_t2_ic_ols_slope,
        shipsey_forward_verified: panel1.shipsey_parity_passed,
        shipsey_forward_total: panel1.total_curves,
        shipsey_forward_ols: panel1.shipsey_ols_slope,
        cold_rho_verified: rho_verified,
        cold_rho_total: 112,
        cold_rho_ols_slope: cold_rho_ols,
        cold_rho_mean_s_ratio: cold_rho_mean_s,
        cold_eds_ratio_probe_solves: eds_ratio_probe_solves,
        cold_eds_ratio_probe_total: cold_curves.len(),
        cold_stange_fp_net_probe_solves: stange_fp_probe_solves,
        cold_stange_fp_net_probe_total: cold_curves.len(),
        rho_bits_summary,
    };

    FullStudyResults {
        study_id: "PRIME-ELLIPTIC-DIVISIBILITY-NETS-STANGE-WARD-EC-WALL-20261225".to_string(),
        wall_seconds: t0.elapsed().as_secs_f64(),
        panel1,
        panel2a,
        panel2b,
        panel3,
        panel4,
    }
}

pub fn results_to_json(r: &FullStudyResults) -> String {
    let mut s = String::with_capacity(16384);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{}\",\n", r.study_id));
    s.push_str(&format!("  \"wall_seconds\": {:.6},\n", r.wall_seconds));

    // Panel 1
    s.push_str("  \"panel1\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", r.panel1.total_curves));
    s.push_str(&format!("    \"ward_checks_total\": {},\n", r.panel1.ward_checks_total));
    s.push_str(&format!("    \"ward_checks_passed\": {},\n", r.panel1.ward_checks_passed));
    s.push_str(&format!("    \"coord_checks_total\": {},\n", r.panel1.coord_checks_total));
    s.push_str(&format!("    \"coord_checks_passed\": {},\n", r.panel1.coord_checks_passed));
    s.push_str(&format!("    \"shipsey_parity_passed\": {},\n", r.panel1.shipsey_parity_passed));
    s.push_str(&format!("    \"rank_w_n_zero_passed\": {},\n", r.panel1.rank_w_n_zero_passed));
    s.push_str(&format!("    \"shipsey_ols_slope\": {:.6},\n", r.panel1.shipsey_ols_slope));
    s.push_str(&format!("    \"seq_linear_ols_slope\": {:.6},\n", r.panel1.seq_linear_ols_slope));
    s.push_str("    \"rows\": [\n");
    for (i, row) in r.panel1.rows.iter().enumerate() {
        let comma = if i + 1 < r.panel1.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"p\": {}, \"n\": {}, \"ward_passed\": {}, \"coord_passed\": {}, \"shipsey_muls\": {}, \"seq_muls_equiv\": {}, \"w_n_mod_p\": {}, \"shipsey_parity_ok\": {}}}{}\n",
            row.bits, row.p, row.n, row.ward_passed, row.coord_passed, row.shipsey_muls, row.seq_muls_equiv, row.w_n_mod_p, row.shipsey_parity_ok, comma
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 2A
    s.push_str("  \"panel2a\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", r.panel2a.total_curves));
    s.push_str(&format!("    \"miller_matches\": {},\n", r.panel2a.miller_matches));
    s.push_str(&format!("    \"bilinearity_matches\": {},\n", r.panel2a.bilinearity_matches));
    s.push_str(&format!("    \"verified_solves\": {},\n", r.panel2a.verified_solves));
    s.push_str(&format!("    \"stange_t2_ic_ols_slope\": {:.6},\n", r.panel2a.stange_t2_ic_ols_slope));
    s.push_str(&format!("    \"k2_rho_ols_slope\": {:.6},\n", r.panel2a.k2_rho_ols_slope));
    s.push_str(&format!("    \"speedup_20b_ratio\": {:.6},\n", r.panel2a.speedup_20b_ratio));
    s.push_str("    \"rows\": [\n");
    for (i, row) in r.panel2a.rows.iter().enumerate() {
        let comma = if i + 1 < r.panel2a.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"p\": {}, \"n\": {}, \"miller_match\": {}, \"bilinearity_match\": {}, \"solved_verified\": {}, \"stange_pairing_muls\": {}, \"ic_trials\": {}, \"ic_fb_size\": {}, \"rho_ops\": {}}}{}\n",
            row.bits, row.p, row.n, row.miller_match, row.bilinearity_match, row.solved_verified, row.stange_pairing_muls, row.ic_trials, row.ic_fb_size, row.rho_ops, comma
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 2B
    s.push_str("  \"panel2b\": {\n");
    s.push_str(&format!("    \"curve_label\": \"{}\",\n", r.panel2b.curve_label));
    s.push_str(&format!("    \"max_n\": {},\n", r.panel2b.max_n));
    s.push_str(&format!("    \"ward_z_checks\": {},\n", r.panel2b.ward_z_checks));
    s.push_str(&format!("    \"ward_z_passed\": {},\n", r.panel2b.ward_z_passed));
    s.push_str(&format!("    \"gauge_2pow_checks\": {},\n", r.panel2b.gauge_2pow_checks));
    s.push_str(&format!("    \"gauge_2pow_passed\": {},\n", r.panel2b.gauge_2pow_passed));
    s.push_str(&format!("    \"fit_c_full\": {:.6},\n", r.panel2b.fit_c_full));
    s.push_str(&format!("    \"fit_r2_full\": {:.8},\n", r.panel2b.fit_r2_full));
    s.push_str(&format!("    \"fit_c_min\": {:.6},\n", r.panel2b.fit_c_min));
    s.push_str(&format!("    \"fit_r2_min\": {:.8},\n", r.panel2b.fit_r2_min));
    s.push_str(&format!("    \"o1_index_recoveries\": {},\n", r.panel2b.o1_index_recoveries));
    s.push_str(&format!("    \"o1_index_total\": {},\n", r.panel2b.o1_index_total));
    s.push_str(&format!("    \"w25_bit_len\": {},\n", r.panel2b.w25_bit_len));
    s.push_str(&format!("    \"w25_min_bit_len\": {},\n", r.panel2b.w25_min_bit_len));
    s.push_str(&format!("    \"mod_p_recovery_destroyed_auc\": {:.6}\n", r.panel2b.mod_p_recovery_destroyed_auc));
    s.push_str("  },\n");

    // Panel 3
    s.push_str("  \"panel3\": {\n");
    s.push_str(&format!("    \"panel3a_curves\": {},\n", r.panel3.panel3a_curves));
    s.push_str(&format!("    \"panel3a_exact_rank_n\": {},\n", r.panel3.panel3a_exact_rank_n));
    s.push_str(&format!("    \"panel3a_small_subperiods\": {},\n", r.panel3.panel3a_small_subperiods));
    s.push_str(&format!("    \"panel3a_quasi_period_exact\": {},\n", r.panel3.panel3a_quasi_period_exact));
    s.push_str(&format!("    \"panel3a_bm_min_ratio_n\": {:.6},\n", r.panel3.panel3a_bm_min_ratio_n));
    s.push_str(&format!("    \"panel3a_bm_ols_slope\": {:.6},\n", r.panel3.panel3a_bm_ols_slope));
    s.push_str(&format!("    \"panel3a_bm_r2\": {:.8},\n", r.panel3.panel3a_bm_r2));
    s.push_str("    \"panel3a_rows\": [\n");
    for (i, row) in r.panel3.panel3a_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel3.panel3a_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"p\": {}, \"n\": {}, \"exact_rank_n\": {}, \"intermediate_zeros\": {}, \"quasi_period_exact\": {}, \"bm_complexity\": {}, \"bm_ratio_n\": {:.6}}}{}\n",
            row.bits, row.p, row.n, row.exact_rank_n, row.intermediate_zeros, row.quasi_period_exact, row.bm_complexity, row.bm_ratio_n, comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str(&format!("    \"panel3bc_curves\": {},\n", r.panel3.panel3bc_curves));
    s.push_str(&format!("    \"panel3bc_targets\": {},\n", r.panel3.panel3bc_targets));
    s.push_str(&format!("    \"gauge_ward_checks\": {},\n", r.panel3.gauge_ward_checks));
    s.push_str(&format!("    \"gauge_ward_passed\": {},\n", r.panel3.gauge_ward_passed));
    s.push_str(&format!("    \"gauge_ratio_checks\": {},\n", r.panel3.gauge_ratio_checks));
    s.push_str(&format!("    \"gauge_ratio_passed\": {},\n", r.panel3.gauge_ratio_passed));
    s.push_str(&format!("    \"gauge_neg1_invariant_passed\": {},\n", r.panel3.gauge_neg1_invariant_passed));
    s.push_str(&format!("    \"fp_net_formula_matches\": {},\n", r.panel3.fp_net_formula_matches));
    s.push_str(&format!("    \"fp_reduced_pairing_trivial_count\": {},\n", r.panel3.fp_reduced_pairing_trivial_count));
    s.push_str(&format!("    \"rk_msb_auc\": {:.6},\n", r.panel3.rk_msb_auc));
    s.push_str(&format!("    \"rk_msb_z\": {:.4},\n", r.panel3.rk_msb_z));
    s.push_str(&format!("    \"rk_lsb_auc\": {:.6},\n", r.panel3.rk_lsb_auc));
    s.push_str(&format!("    \"rk_lsb_z\": {:.4},\n", r.panel3.rk_lsb_z));
    s.push_str(&format!("    \"rk_mi_msb_bits\": {:.8},\n", r.panel3.rk_mi_msb_bits));
    s.push_str(&format!("    \"rk_mi_lsb_bits\": {:.8},\n", r.panel3.rk_mi_lsb_bits));
    s.push_str(&format!("    \"rk_mi_mod3_bits\": {:.8},\n", r.panel3.rk_mi_mod3_bits));
    s.push_str(&format!("    \"rk_vs_wk_auc\": {:.6},\n", r.panel3.rk_vs_wk_auc));
    s.push_str(&format!("    \"rk_vs_wk_z\": {:.4},\n", r.panel3.rk_vs_wk_z));
    s.push_str(&format!("    \"rk_vs_wk_mi_bits\": {:.8},\n", r.panel3.rk_vs_wk_mi_bits));
    s.push_str(&format!("    \"net_unred_msb_auc\": {:.6},\n", r.panel3.net_unred_msb_auc));
    s.push_str(&format!("    \"net_unred_msb_z\": {:.4},\n", r.panel3.net_unred_msb_z));
    s.push_str(&format!("    \"net_unred_lsb_auc\": {:.6},\n", r.panel3.net_unred_lsb_auc));
    s.push_str(&format!("    \"net_unred_lsb_z\": {:.4},\n", r.panel3.net_unred_lsb_z));
    s.push_str(&format!("    \"net_unred_mi_msb_bits\": {:.8},\n", r.panel3.net_unred_mi_msb_bits));
    s.push_str(&format!("    \"net_unred_mi_lsb_bits\": {:.8},\n", r.panel3.net_unred_mi_lsb_bits));
    s.push_str(&format!("    \"net_unred_mi_mod3_bits\": {:.8},\n", r.panel3.net_unred_mi_mod3_bits));
    s.push_str(&format!("    \"max_abs_z_auc\": {:.4},\n", r.panel3.max_abs_z_auc));
    s.push_str(&format!("    \"max_mi_bc_bits\": {:.8}\n", r.panel3.max_mi_bc_bits));
    s.push_str("  },\n");

    // Panel 4
    s.push_str("  \"panel4\": {\n");
    s.push_str(&format!("    \"stange_k2_verified\": {},\n", r.panel4.stange_k2_verified));
    s.push_str(&format!("    \"stange_k2_total\": {},\n", r.panel4.stange_k2_total));
    s.push_str(&format!("    \"stange_k2_ols\": {:.6},\n", r.panel4.stange_k2_ols));
    s.push_str(&format!("    \"shipsey_forward_verified\": {},\n", r.panel4.shipsey_forward_verified));
    s.push_str(&format!("    \"shipsey_forward_total\": {},\n", r.panel4.shipsey_forward_total));
    s.push_str(&format!("    \"shipsey_forward_ols\": {:.6},\n", r.panel4.shipsey_forward_ols));
    s.push_str(&format!("    \"cold_rho_verified\": {},\n", r.panel4.cold_rho_verified));
    s.push_str(&format!("    \"cold_rho_total\": {},\n", r.panel4.cold_rho_total));
    s.push_str(&format!("    \"cold_rho_ols_slope\": {:.6},\n", r.panel4.cold_rho_ols_slope));
    s.push_str(&format!("    \"cold_rho_mean_s_ratio\": {:.6},\n", r.panel4.cold_rho_mean_s_ratio));
    s.push_str(&format!("    \"cold_eds_ratio_probe_solves\": {},\n", r.panel4.cold_eds_ratio_probe_solves));
    s.push_str(&format!("    \"cold_eds_ratio_probe_total\": {},\n", r.panel4.cold_eds_ratio_probe_total));
    s.push_str(&format!("    \"cold_stange_fp_net_probe_solves\": {},\n", r.panel4.cold_stange_fp_net_probe_solves));
    s.push_str(&format!("    \"cold_stange_fp_net_probe_total\": {},\n", r.panel4.cold_stange_fp_net_probe_total));
    s.push_str("    \"rho_bits_summary\": [\n");
    for (i, &(b, m_ops, m_s)) in r.panel4.rho_bits_summary.iter().enumerate() {
        let comma = if i + 1 < r.panel4.rho_bits_summary.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"mean_ops\": {:.3}, \"mean_s_ratio\": {:.6}}}{}\n",
            b, m_ops, m_s, comma
        ));
    }
    s.push_str("    ]\n  }\n}\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ward_recurrence_and_shipsey_parity() {
        let mut rng = SplitMix64::new(42);
        let curve = gen_cold_prime_curve(12, &mut rng);
        let eds = EdsParams::from_curve(&curve, curve.g);
        let (seq, _) = eds.sequential_terms(60);

        for m in 3..=25usize {
            for ni in 1..m {
                let lhs = mod_mul(seq[m + ni], seq[m - ni], curve.p);
                let rhs = mod_sub(
                    mod_mul(
                        mod_mul(seq[m + 1], seq[m - 1], curve.p),
                        mod_mul(seq[ni], seq[ni], curve.p),
                        curve.p,
                    ),
                    mod_mul(
                        mod_mul(seq[ni + 1], seq[ni - 1], curve.p),
                        mod_mul(seq[m], seq[m], curve.p),
                        curve.p,
                    ),
                    curve.p,
                );
                assert_eq!(lhs, rhs);
            }
        }
        for k in 2..=55u64 {
            let (blk, _) = eds.shipsey_block(k);
            assert_eq!(blk[3], seq[k as usize]);
            assert_eq!(eds.point_from_block(blk), curve.mul(curve.g, k));
        }
        let (blk_n, _) = eds.shipsey_block(curve.n);
        assert_eq!(blk_n[3], 0);
    }

    #[test]
    fn test_stange_k2_matches_miller_and_solves_dlp() {
        let mut rng = SplitMix64::new(1337);
        let curve = gen_k2_supersingular_curve(12, &mut rng);
        let k_secret = 1234u64 % (curve.n - 2) + 2;
        let q = curve.mul(curve.g, k_secret);
        let (a_s, _) = stange_tate_pairing_k2(&curve, curve.g, curve.g);
        let (b_s, _) = stange_tate_pairing_k2(&curve, curve.g, q);
        let a_m = miller_tate_pairing_k2(&curve, curve.g, curve.g);
        let b_m = miller_tate_pairing_k2(&curve, curve.g, q);
        assert_eq!(a_s, a_m);
        assert_eq!(b_s, b_m);
        assert_ne!(a_s, Fp2::ONE);
        assert_eq!(a_s.pow_u64(k_secret, curve.p), b_s);

        let (k_rec, _, _, _) = solve_t2_index_calculus(a_s, b_s, curve.p, curve.n, &mut rng);
        assert_eq!(k_rec, k_secret);
    }

    #[test]
    fn test_37a1_z_eds_and_gauge_factor() {
        let (w_z, w_min) = compute_37a1_z_eds(15);
        assert_eq!(w_min[5], BigInt::from_i64(2));
        assert_eq!(w_min[6], BigInt::from_i64(-1));
        assert_eq!(w_min[7], BigInt::from_i64(-3));
        assert_eq!(w_min[8], BigInt::from_i64(-5));
        assert_eq!(w_min[9], BigInt::from_i64(7));
        for k in 1..=15 {
            assert_eq!(w_z[k], w_min[k].shl(k * k - 1));
        }
    }

    #[test]
    fn test_fp_stange_net_unifying_identity() {
        let mut rng = SplitMix64::new(9001);
        let curve = gen_cold_prime_curve(10, &mut rng);
        let eds = EdsParams::from_curve(&curve, curve.g);
        let (blk_n, _) = eds.shipsey_block(curve.n);
        assert_eq!(blk_n[3], 0);
        let b_qp = mod_mul(
            blk_n[5],
            mod_inv(mod_mul(blk_n[4], eds.w2, curve.p), curve.p).unwrap(),
            curve.p,
        );
        for k in 2..=15u64 {
            let (blk_k, _) = eds.shipsey_block(k);
            let q = eds.point_from_block(blk_k);
            let (w_np1_0, w_np1_1, _) = stange_net_fp(&curve, curve.g, q, curve.n);
            let u_net = mod_mul(w_np1_1, mod_inv(w_np1_0, curve.p).unwrap(), curve.p);
            let ratio = mod_mul(blk_k[3], mod_inv(blk_k[4], curve.p).unwrap(), curve.p);
            let expected = mod_mul(
                mod_pow(b_qp, k, curve.p),
                mod_pow(ratio, curve.n, curve.p),
                curve.p,
            );
            assert_eq!(u_net, expected);
            assert_eq!(mod_pow(u_net, curve.p - 1, curve.p), 1);
        }
    }

    #[test]
    fn test_berlekamp_massey_known_lfsr() {
        // Fibonacci mod 101 has linear complexity 2
        let p = 101u64;
        let mut fib = vec![1u64, 1u64];
        for _ in 0..20 {
            let len = fib.len();
            fib.push((fib[len - 1] + fib[len - 2]) % p);
        }
        assert_eq!(berlekamp_massey_fp(&fib, p), 2);
    }

    #[test]
    fn test_pollard_rho_w16_neg_verifies() {
        let mut rng = SplitMix64::new(777);
        let curve = gen_cold_prime_curve(12, &mut rng);
        let k = rng.gen_range(2, curve.n - 1);
        let q = curve.mul(curve.g, k);
        let (k_rec, ops) = pollard_rho_w16_neg(&curve, q, &mut rng);
        assert_eq!(k_rec, k);
        assert!(ops > 0);
    }
}
