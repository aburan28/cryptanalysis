#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::f64::consts::PI;

// ============================================================================
// Deterministic PRNG: splitmix64-v1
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_f64(&mut self) -> f64 {
        let v = self.next_u64() >> 11;
        (v as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

// ============================================================================
// Exact modular arithmetic & primality
// ============================================================================

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    (s % (m as u128)) as u64
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    let am = a % m;
    let bm = b % m;
    if am >= bm {
        am - bm
    } else {
        m - (bm - am)
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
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

pub fn legendre_symbol(a: u64, p: u64) -> i64 {
    let am = a % p;
    if am == 0 {
        return 0;
    }
    let r = mod_pow(am, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let am = a % p;
    if am == 0 {
        return Some(0);
    }
    if legendre_symbol(am, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(am, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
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
    let mut t = mod_pow(am, q, p);
    let mut r = mod_pow(am, q.div_ceil(2), p);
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

pub fn isqrt(n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x
}

// ============================================================================
// Short-Weierstrass prime-field elliptic curve E(F_p): y^2 = x^3 + a*x + b
// ============================================================================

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
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_non_singular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn j_not_0_or_1728(p: u64, a: u64, b: u64) -> bool {
        !a.is_multiple_of(p) && !b.is_multiple_of(p)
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
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let inv = mod_inv(den, self.p).expect("nonzero tangent denominator");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("distinct x coordinates");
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

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut total: i64 = 1 + (p as i64);
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            total += legendre_symbol(rhs, p);
        }
        total as u64
    }

    pub fn find_point(&self, rng: &mut SplitMix64) -> Point {
        for _ in 0..10_000 {
            let x = rng.gen_range(self.p);
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let pt = Point::Affine(x, y);
                if pt != Point::Inf {
                    return pt;
                }
            }
        }
        panic!("failed to find curve point");
    }

    /// Compute exact order of a point P in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
    /// via BSGS. Returns the unique candidate order in the Hasse interval if P has prime order
    /// N > (p+1+2*sqrt(p))/2 (which implies #E(F_p) == N uniquely).
    pub fn find_prime_order_hasse_bsgs(&self, pt: Point) -> Option<u64> {
        let s = isqrt(self.p) + 1;
        let low = (self.p + 1).saturating_sub(2 * s);
        let high = self.p + 1 + 2 * s;
        let span = high - low + 1;
        let m = isqrt(span) + 1;

        let mut babies: HashMap<Point, u64> = HashMap::with_capacity((m + 2) as usize);
        let mut cur = Point::Inf;
        for j in 0..m {
            babies.entry(cur).or_insert(j);
            cur = self.add(cur, pt);
        }
        let step = self.scalar_mul(m, pt);
        let mut giant = self.scalar_mul(low, pt);
        let mut hit_n: Option<u64> = None;
        for i in 0..=m {
            let neg_giant = self.neg(giant);
            if let Some(&j) = babies.get(&neg_giant) {
                let cand = low + i * m + j;
                if cand >= low && cand <= high && self.scalar_mul(cand, pt) == Point::Inf {
                    hit_n = Some(cand);
                    break;
                }
            }
            giant = self.add(giant, step);
        }
        let cand = hit_n?;
        if cand > high / 2 && is_prime(cand) && cand != self.p {
            Some(cand)
        } else {
            None
        }
    }
}

pub fn generate_curve_exact_order(target_n: u64, rng: &mut SplitMix64) -> Curve {
    assert!(is_prime(target_n));
    let s = isqrt(target_n) + 1;
    let p_min = target_n.saturating_sub(2 * s).max(5);
    let p_max = target_n + 2 * s;
    let mut primes: Vec<u64> = (p_min..=p_max)
        .filter(|&p| p != target_n && is_prime(p))
        .collect();
    // Deterministic shuffle of candidate primes
    for i in (1..primes.len()).rev() {
        let j = rng.gen_range((i + 1) as u64) as usize;
        primes.swap(i, j);
    }
    for &p in &primes {
        for _ in 0..2000 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Curve::is_non_singular(p, a, b) || !Curve::j_not_0_or_1728(p, a, b) {
                continue;
            }
            if Curve::count_points_exact(p, a, b) == target_n {
                let mut c = Curve {
                    p,
                    a,
                    b,
                    n: target_n,
                    g: Point::Inf,
                };
                let g = c.find_point(rng);
                assert!(c.scalar_mul(target_n, g) == Point::Inf);
                c.g = g;
                return c;
            }
        }
    }
    panic!("could not find prime-order curve with exact order {target_n}");
}

pub fn generate_curve_bits(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((8..=24).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let mut p = lo + rng.gen_range(hi - lo + 1);
        p |= 1;
        if p > hi {
            p -= 2;
        }
        if !is_prime(p) || p < 37 {
            continue;
        }
        for _ in 0..40 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Curve::is_non_singular(p, a, b) || !Curve::j_not_0_or_1728(p, a, b) {
                continue;
            }
            let tmp = Curve {
                p,
                a,
                b,
                n: 0,
                g: Point::Inf,
            };
            let g = tmp.find_point(rng);
            let ord_opt = if bits <= 12 {
                let cnt = Curve::count_points_exact(p, a, b);
                if is_prime(cnt) && cnt != p && cnt >= lo && cnt <= hi {
                    Some(cnt)
                } else {
                    None
                }
            } else {
                tmp.find_prime_order_hasse_bsgs(g)
                    .filter(|&cnt| cnt >= lo && cnt <= hi)
            };
            if let Some(n) = ord_opt {
                let c = Curve { p, a, b, n, g };
                assert!(c.is_on_curve(g));
                assert!(c.scalar_mul(n, g) == Point::Inf);
                return c;
            }
        }
    }
}

// ============================================================================
// Exact Complex Arithmetic, 1D/2D QFT_N, and Radix-2 Cooley-Tukey 1D/2D FFT
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    pub const ZERO: Self = Self { re: 0.0, im: 0.0 };
    pub const ONE: Self = Self { re: 1.0, im: 0.0 };

    #[inline]
    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    #[inline]
    pub fn cis(theta: f64) -> Self {
        Self {
            re: theta.cos(),
            im: theta.sin(),
        }
    }

    #[inline]
    pub fn cadd(self, o: Self) -> Self {
        Self {
            re: self.re + o.re,
            im: self.im + o.im,
        }
    }

    #[inline]
    pub fn csub(self, o: Self) -> Self {
        Self {
            re: self.re - o.re,
            im: self.im - o.im,
        }
    }

    #[inline]
    pub fn cmul(self, o: Self) -> Self {
        Self {
            re: self.re * o.re - self.im * o.im,
            im: self.re * o.im + self.im * o.re,
        }
    }

    #[inline]
    pub fn scale(self, s: f64) -> Self {
        Self {
            re: self.re * s,
            im: self.im * s,
        }
    }

    #[inline]
    pub fn norm_sq(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    #[inline]
    pub fn abs(self) -> f64 {
        self.norm_sq().sqrt()
    }
}

/// Exact unitary 1D QFT_N: out[u] = (1/sqrt(N)) sum_{x=0}^{N-1} inp[x] * exp(2*pi*i*u*x / N)
pub fn qft_1d_exact(inp: &[Complex]) -> Vec<Complex> {
    let n = inp.len();
    let inv_sqrt_n = 1.0 / (n as f64).sqrt();
    let two_pi_over_n = 2.0 * PI / (n as f64);
    let mut out = vec![Complex::ZERO; n];
    // Precompute exp(2*pi*i*k/N) for k = 0..N
    let twiddles: Vec<Complex> = (0..n)
        .map(|k| Complex::cis(two_pi_over_n * (k as f64)))
        .collect();
    for (u, slot) in out.iter_mut().enumerate() {
        let mut acc = Complex::ZERO;
        let mut idx = 0usize;
        for &val in inp {
            if val.re != 0.0 || val.im != 0.0 {
                acc = acc.cadd(val.cmul(twiddles[idx]));
            }
            idx += u;
            if idx >= n {
                idx -= n;
            }
        }
        *slot = acc.scale(inv_sqrt_n);
    }
    out
}

/// Exact unitary 2D QFT_N x QFT_N on flat row-major N x N complex statevector
pub fn qft_2d_exact(state: &[Complex], n: usize) -> Vec<Complex> {
    assert_eq!(state.len(), n * n);
    let mut mid = vec![Complex::ZERO; n * n];
    // Row pass (transform over b for each fixed a)
    for a in 0..n {
        let row = &state[a * n..(a + 1) * n];
        let transformed = qft_1d_exact(row);
        mid[a * n..(a + 1) * n].copy_from_slice(&transformed);
    }
    // Column pass (transform over a for each fixed v)
    let mut out = vec![Complex::ZERO; n * n];
    let mut col_in = vec![Complex::ZERO; n];
    for v in 0..n {
        for a in 0..n {
            col_in[a] = mid[a * n + v];
        }
        let transformed = qft_1d_exact(&col_in);
        for u in 0..n {
            out[u * n + v] = transformed[u];
        }
    }
    out
}

/// Exact in-place unitary radix-2 Cooley-Tukey FFT (QFT_{2^m}) with +2*pi*i*u*x/M phase
pub fn fft_1d_radix2_unitary(buf: &mut [Complex]) {
    let n = buf.len();
    assert!(n.is_power_of_two());
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            buf.swap(i, j);
        }
    }
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let ang = 2.0 * PI / (len as f64);
        let wlen = Complex::cis(ang);
        let mut i = 0usize;
        while i < n {
            let mut w = Complex::ONE;
            for k in 0..half {
                let u = buf[i + k];
                let v = buf[i + k + half].cmul(w);
                buf[i + k] = u.cadd(v);
                buf[i + k + half] = u.csub(v);
                w = w.cmul(wlen);
            }
            i += len;
        }
        len <<= 1;
    }
    let inv_sqrt_n = 1.0 / (n as f64).sqrt();
    for c in buf.iter_mut() {
        *c = c.scale(inv_sqrt_n);
    }
}

/// Exact unitary 2D radix-2 FFT (QFT_{2^m} x QFT_{2^m}) on flat M x M statevector
pub fn fft_2d_radix2_unitary(buf: &mut [Complex], m_size: usize) {
    assert!(m_size.is_power_of_two());
    assert_eq!(buf.len(), m_size * m_size);
    for a in 0..m_size {
        fft_1d_radix2_unitary(&mut buf[a * m_size..(a + 1) * m_size]);
    }
    let mut col = vec![Complex::ZERO; m_size];
    for v in 0..m_size {
        for a in 0..m_size {
            col[a] = buf[a * m_size + v];
        }
        fft_1d_radix2_unitary(&mut col);
        for u in 0..m_size {
            buf[u * m_size + v] = col[u];
        }
    }
}

/// Continued-fraction convergents of num / den with denominator <= max_den
pub fn cf_convergents(mut num: u64, mut den: u64, max_den: u64) -> Vec<(u64, u64)> {
    let mut out = Vec::new();
    let mut p_prev2 = 0u64;
    let mut p_prev1 = 1u64;
    let mut q_prev2 = 1u64;
    let mut q_prev1 = 0u64;
    while den != 0 {
        let q = num / den;
        let r = num % den;
        let p_cur = q.saturating_mul(p_prev1).saturating_add(p_prev2);
        let q_cur = q.saturating_mul(q_prev1).saturating_add(q_prev2);
        if q_cur > max_den {
            break;
        }
        out.push((p_cur, q_cur));
        p_prev2 = p_prev1;
        p_prev1 = p_cur;
        q_prev2 = q_prev1;
        q_prev1 = q_cur;
        num = den;
        den = r;
    }
    out
}

/// Try to recover k from a power-of-2 QFT_{M_q} measurement (u, v) via rounding,
/// continued-fraction convergents, and +-1 modular neighbor check verified on E(F_p).
pub fn recover_k_from_qft2m(
    curve: &Curve,
    q_pt: Point,
    u: usize,
    v: usize,
    m_size: usize,
) -> Option<u64> {
    let n = curve.n;
    let r_round = ((u as f64) * (n as f64) / (m_size as f64)).round() as i64;
    let s_round = ((v as f64) * (n as f64) / (m_size as f64)).round() as i64;
    let r0 = r_round.rem_euclid(n as i64) as u64;
    let s0 = s_round.rem_euclid(n as i64) as u64;

    let mut r_cands = Vec::with_capacity(6);
    for dr in [0i64, -1, 1] {
        let rc = (r0 as i64 + dr).rem_euclid(n as i64) as u64;
        if rc != 0 && !r_cands.contains(&rc) {
            r_cands.push(rc);
        }
    }
    // Also add continued-fraction convergent numerators scaled to N
    for (p_c, q_c) in cf_convergents(u as u64, m_size as u64, n) {
        if q_c > 0 && n.is_multiple_of(q_c) {
            let rc = (p_c * (n / q_c)) % n;
            if rc != 0 && !r_cands.contains(&rc) {
                r_cands.push(rc);
            }
        }
    }

    let mut s_cands = Vec::with_capacity(6);
    for ds in [0i64, -1, 1] {
        let sc = (s0 as i64 + ds).rem_euclid(n as i64) as u64;
        if !s_cands.contains(&sc) {
            s_cands.push(sc);
        }
    }
    for (p_c, q_c) in cf_convergents(v as u64, m_size as u64, n) {
        if q_c > 0 && n.is_multiple_of(q_c) {
            let sc = (p_c * (n / q_c)) % n;
            if !s_cands.contains(&sc) {
                s_cands.push(sc);
            }
        }
    }

    for &rc in &r_cands {
        if let Some(r_inv) = mod_inv(rc, n) {
            for &sc in &s_cands {
                let k_cand = mod_mul(sc, r_inv, n);
                if k_cand > 0 && curve.scalar_mul(k_cand, curve.g) == q_pt {
                    return Some(k_cand);
                }
            }
        }
    }
    None
}

// ============================================================================
// Panel 1: Exact Statevector Shor 2D QFT_N & QFT_{2^m}
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub curve_idx: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub m_qubits: u32,
    pub m_fft_size: usize,
    pub k_secret: u64,
    pub c_coset: u64,
    pub coset_size_verified: usize,
    pub qft_n_state_norm_sq: f64,
    pub qft_n_dual_line_mass: f64,
    pub qft_n_max_off_ridge_prob: f64,
    pub qft_n_single_shot_success_prob: f64,
    pub qft_n_expected_queries: f64,
    pub qft_n_shots_taken: usize,
    pub qft_n_k_recovered: u64,
    pub qft_n_verified: bool,
    pub qft_2m_exact_rounded_ridge_mass: f64,
    pub qft_2m_near_ridge_pm1_mass: f64,
    pub qft_2m_cf_single_shot_success_prob: f64,
    pub qft_2m_expected_queries: f64,
    pub qft_2m_shots_taken: usize,
    pub qft_2m_k_recovered: u64,
    pub qft_2m_verified: bool,
}

pub fn sample_born_2d(probs: &[f64], dim: usize, rng: &mut SplitMix64) -> (usize, usize) {
    let target = rng.gen_f64();
    let mut cdf = 0.0;
    for (idx, &pr) in probs.iter().enumerate() {
        cdf += pr;
        if target <= cdf {
            return (idx / dim, idx % dim);
        }
    }
    (dim - 1, dim - 1)
}

pub fn run_panel1_curve(
    curve_idx: usize,
    curve: &Curve,
    k_secret: u64,
    c_coset: u64,
    rng_shots: &mut SplitMix64,
) -> (Panel1Row, Vec<f64>) {
    let n = curve.n as usize;
    let q_pt = curve.scalar_mul(k_secret, curve.g);
    let r0 = curve.scalar_mul(c_coset, curve.g);

    // Precompute exact EC point table [0..N)G for fast verified group-law entanglement
    let mut mult_g = Vec::with_capacity(n);
    let mut acc = Point::Inf;
    for _ in 0..n {
        mult_g.push(acc);
        acc = curve.add(acc, curve.g);
    }
    assert_eq!(acc, Point::Inf);
    assert_eq!(mult_g[k_secret as usize], q_pt);
    assert_eq!(mult_g[c_coset as usize], r0);

    // 1. Exact Mod-N 2D QFT_N x QFT_N statevector
    let mut coset_pairs = Vec::with_capacity(n);
    for a in 0..n {
        let pa = mult_g[a];
        for b in 0..n {
            let pb = mult_g[(b * (k_secret as usize)) % n];
            let sum_pt = curve.add(pa, pb);
            if sum_pt == r0 {
                assert_eq!((a + b * (k_secret as usize)) % n, c_coset as usize);
                coset_pairs.push((a, b));
            }
        }
    }
    assert_eq!(coset_pairs.len(), n);

    let inv_sqrt_n = 1.0 / (n as f64).sqrt();
    let mut state_n = vec![Complex::ZERO; n * n];
    for &(a, b) in &coset_pairs {
        state_n[a * n + b] = Complex::new(inv_sqrt_n, 0.0);
    }
    let state_norm_sq: f64 = state_n.iter().map(|c| c.norm_sq()).sum();
    let freq_n = qft_2d_exact(&state_n, n);
    let probs_n: Vec<f64> = freq_n.iter().map(|c| c.norm_sq()).collect();

    let mut dual_line_mass = 0.0;
    let mut max_off_ridge = 0.0f64;
    let mut nonzero_u_mass = 0.0;
    for u in 0..n {
        let v_star = (u * (k_secret as usize)) % n;
        for v in 0..n {
            let pr = probs_n[u * n + v];
            if v == v_star {
                dual_line_mass += pr;
                if u != 0 {
                    nonzero_u_mass += pr;
                }
            } else if pr > max_off_ridge {
                max_off_ridge = pr;
            }
        }
    }

    // Live shot sampling from exact QFT_N Born distribution
    let mut qft_n_shots = 0usize;
    let qft_n_k_rec = loop {
        qft_n_shots += 1;
        let (u, v) = sample_born_2d(&probs_n, n, rng_shots);
        if u != 0 {
            let u_inv = mod_inv(u as u64, curve.n).expect("prime order invertible");
            let k_cand = mod_mul(v as u64, u_inv, curve.n);
            if curve.scalar_mul(k_cand, curve.g) == q_pt {
                break k_cand;
            }
        }
        assert!(qft_n_shots < 1000, "QFT_N shot loop safety");
    };
    let qft_n_verified = curve.scalar_mul(qft_n_k_rec, curve.g) == q_pt && qft_n_k_rec == k_secret;

    // 2. Standard Power-of-2 Radix-2 FFT QFT_{2^m} x QFT_{2^m}
    let m_qubits = 64 - (curve.n - 1).leading_zeros(); // ceil(log2(N))
    let m_fft_size = 1usize << (m_qubits + 1); // M_q in (2N, 4N]
    let mut state_2m = vec![Complex::ZERO; m_fft_size * m_fft_size];
    let mut coset_2m_count = 0usize;
    for a in 0..m_fft_size {
        let a_mod = a % n;
        for b in 0..m_fft_size {
            let idx_sum = (a_mod + (b % n) * (k_secret as usize)) % n;
            if mult_g[idx_sum] == r0 {
                state_2m[a * m_fft_size + b] = Complex::ONE;
                coset_2m_count += 1;
            }
        }
    }
    let inv_sqrt_c2m = 1.0 / (coset_2m_count as f64).sqrt();
    for c in &mut state_2m {
        if c.re != 0.0 {
            c.re = inv_sqrt_c2m;
        }
    }
    fft_2d_radix2_unitary(&mut state_2m, m_fft_size);
    let probs_2m: Vec<f64> = state_2m.iter().map(|c| c.norm_sq()).collect();

    let mut exact_rounded_ridge_mass = 0.0;
    let mut near_ridge_pm1_mass = 0.0;
    let mut cf_single_shot_success_prob = 0.0;
    for u in 0..m_fft_size {
        let r_round = ((u as f64) * (curve.n as f64) / (m_fft_size as f64)).round() as i64;
        let r0 = r_round.rem_euclid(curve.n as i64) as usize;
        let expected_s = (r0 * (k_secret as usize)) % n;
        for v in 0..m_fft_size {
            let pr = probs_2m[u * m_fft_size + v];
            let s_round = ((v as f64) * (curve.n as f64) / (m_fft_size as f64)).round() as i64;
            let s0 = s_round.rem_euclid(curve.n as i64) as usize;
            let diff = (s0 + n - expected_s) % n;
            let dist = diff.min(n - diff);
            if dist == 0 {
                exact_rounded_ridge_mass += pr;
            }
            if dist <= 1 {
                near_ridge_pm1_mass += pr;
                if r0 != 0 {
                    cf_single_shot_success_prob += pr;
                }
            }
        }
    }

    // Live shot sampling + CF/rounding post-processing verification
    let mut qft_2m_shots = 0usize;
    let qft_2m_k_rec = loop {
        qft_2m_shots += 1;
        let (u, v) = sample_born_2d(&probs_2m, m_fft_size, rng_shots);
        if let Some(k_cand) = recover_k_from_qft2m(curve, q_pt, u, v, m_fft_size) {
            break k_cand;
        }
        assert!(qft_2m_shots < 1000, "QFT_2m shot loop safety");
    };
    let qft_2m_verified =
        curve.scalar_mul(qft_2m_k_rec, curve.g) == q_pt && qft_2m_k_rec == k_secret;

    let row = Panel1Row {
        curve_idx,
        p: curve.p,
        a: curve.a,
        b: curve.b,
        n: curve.n,
        m_qubits,
        m_fft_size,
        k_secret,
        c_coset,
        coset_size_verified: coset_pairs.len(),
        qft_n_state_norm_sq: state_norm_sq,
        qft_n_dual_line_mass: dual_line_mass,
        qft_n_max_off_ridge_prob: max_off_ridge,
        qft_n_single_shot_success_prob: nonzero_u_mass,
        qft_n_expected_queries: 1.0 / nonzero_u_mass,
        qft_n_shots_taken: qft_n_shots,
        qft_n_k_recovered: qft_n_k_rec,
        qft_n_verified,
        qft_2m_exact_rounded_ridge_mass: exact_rounded_ridge_mass,
        qft_2m_near_ridge_pm1_mass: near_ridge_pm1_mass,
        qft_2m_cf_single_shot_success_prob: cf_single_shot_success_prob,
        qft_2m_expected_queries: 1.0 / cf_single_shot_success_prob,
        qft_2m_shots_taken: qft_2m_shots,
        qft_2m_k_recovered: qft_2m_k_rec,
        qft_2m_verified,
    };
    (row, probs_n)
}

// ============================================================================
// Panel 2: Depolarizing & Per-Qubit Phase-Decoherence + Classical MC Sign Problem
// ============================================================================

#[derive(Clone, Debug)]
pub struct DepolPoint {
    pub gamma: f64,
    pub p_ridge: f64,
    pub visibility: f64,
    pub theory_visibility: f64,
    pub abs_err: f64,
    pub tvd_to_uniform: f64,
    pub mutual_info_bits: f64,
}

#[derive(Clone, Debug)]
pub struct PerQubitPoint {
    pub p_z: f64,
    pub p_ridge: f64,
    pub coset_visibility: f64,
    pub parity_coherence_theory: f64,
    pub fourier_peak_theory: f64,
}

#[derive(Clone, Debug)]
pub struct CosetMcPoint {
    pub s_samples: usize,
    pub empirical_off_ridge_var: f64,
    pub theory_var_1_over_s: f64,
    pub ratio_emp_over_theory: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub curve_idx: usize,
    pub n: u64,
    pub m_qubits: u32,
    pub qft_1d_l1_over_l2: f64,
    pub qft_2d_l1_over_l2: f64,
    pub off_ridge_l1_sum: f64,
    pub off_ridge_abs_amp: f64,
    pub depol_sweep: Vec<DepolPoint>,
    pub per_qubit_sweep: Vec<PerQubitPoint>,
    pub coset_mc_variance: Vec<CosetMcPoint>,
    pub single_bin_mc_s_req_median: f64,
    pub single_bin_mc_s_req_mean: f64,
    pub birthday_mc_s_req_median: f64,
    pub birthday_mc_s_req_mean: f64,
}

fn shannon_entropy_bits(probs: &[f64]) -> f64 {
    let mut h = 0.0;
    for &p in probs {
        if p > 1e-30 {
            h -= p * p.log2();
        }
    }
    h
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2_curve(
    curve_idx: usize,
    curve: &Curve,
    k_secret: u64,
    c_coset: u64,
    pure_probs_n: &[f64],
    gamma_grid: &[f64],
    pz_grid: &[f64],
    coset_s_grid: &[usize],
    coset_trials: usize,
    single_trials: usize,
    bday_trials: usize,
    rng_coset: &mut SplitMix64,
    rng_single: &mut SplitMix64,
    rng_bday: &mut SplitMix64,
) -> Panel2CurveRow {
    let n = curve.n as usize;
    let nf = n as f64;
    let m_qubits = 64 - (curve.n - 1).leading_zeros();

    // 1. Exact L^1 / L^2 norm ratios directly from the QFT_N unitary row
    let mut basis_zero = vec![Complex::ZERO; n];
    basis_zero[1 % n] = Complex::ONE;
    let qft_col = qft_1d_exact(&basis_zero);
    let l1_1d: f64 = qft_col.iter().map(|c| c.abs()).sum();
    let l2_1d: f64 = qft_col.iter().map(|c| c.norm_sq()).sum::<f64>().sqrt();
    let qft_1d_l1_over_l2 = l1_1d / l2_1d;
    let qft_2d_l1_over_l2 = qft_1d_l1_over_l2 * qft_1d_l1_over_l2;

    // Exact off-ridge amplitude cancellation check at (u = 1, v = (k + 1) % N)
    let v_off = ((k_secret + 1) % curve.n) as usize;
    let two_pi_over_n = 2.0 * PI / nf;
    let mut off_sum = Complex::ZERO;
    let mut off_l1 = 0.0;
    for b in 0..n {
        let a = ((c_coset as i64 - (k_secret as i64) * (b as i64)).rem_euclid(curve.n as i64))
            as usize;
        let phase = (a + v_off * b) % n;
        let term = Complex::cis(two_pi_over_n * (phase as f64)).scale(1.0 / nf);
        off_l1 += term.abs();
        off_sum = off_sum.cadd(term);
    }

    // 2. Global depolarizing sweep on coset state rho(gamma) = (1-gamma)|psi><psi| + gamma I_coset/N
    let inv_n2 = 1.0 / (nf * nf);
    let mut depol_sweep = Vec::with_capacity(gamma_grid.len());
    for &gamma in gamma_grid {
        let mut p_gamma = vec![0.0; n * n];
        let mut p_ridge = 0.0;
        let mut tvd = 0.0;
        for u in 0..n {
            let v_star = (u * (k_secret as usize)) % n;
            for v in 0..n {
                let idx = u * n + v;
                let pr = (1.0 - gamma) * pure_probs_n[idx] + gamma * inv_n2;
                p_gamma[idx] = pr;
                if v == v_star {
                    p_ridge += pr;
                }
                tvd += (pr - inv_n2).abs();
            }
        }
        tvd *= 0.5;
        let visibility = (p_ridge - 1.0 / nf) / (1.0 - 1.0 / nf);
        let theory_vis = 1.0 - gamma;

        // Exact marginal distribution P_avg(u, v) = (1/N) sum_{k'=0}^{N-1} P_gamma(u, v | k')
        let mut p_avg = vec![inv_n2; n * n];
        p_avg[0] = (1.0 - gamma) / nf + gamma * inv_n2;
        for slot in p_avg.iter_mut().take(n).skip(1) {
            *slot = gamma * inv_n2;
        }
        let h_marg = shannon_entropy_bits(&p_avg);
        let h_cond = shannon_entropy_bits(&p_gamma);
        let mi = (h_marg - h_cond).max(0.0);

        depol_sweep.push(DepolPoint {
            gamma,
            p_ridge,
            visibility,
            theory_visibility: theory_vis,
            abs_err: (visibility - theory_vis).abs(),
            tvd_to_uniform: tvd,
            mutual_info_bits: mi,
        });
    }

    // 3. Exact local independent per-qubit Z-dephasing across 2m qubits (a and b registers)
    // Precompute coset coordinates a(b) = (c - k*b) mod N
    let a_of_b: Vec<u64> = (0..n)
        .map(|b| {
            ((c_coset as i64 - (k_secret as i64) * (b as i64)).rem_euclid(curve.n as i64)) as u64
        })
        .collect();
    let mut per_qubit_sweep = Vec::with_capacity(pz_grid.len());
    for &p_z in pz_grid {
        let q = 1.0 - 2.0 * p_z;
        let mut sum_rho = 0.0;
        for (b1, &a1) in a_of_b.iter().enumerate() {
            for (b2, &a2) in a_of_b.iter().enumerate() {
                let d_h = (a1 ^ a2).count_ones() + ((b1 as u64) ^ (b2 as u64)).count_ones();
                let damp = if d_h == 0 { 1.0 } else { q.powi(d_h as i32) };
                sum_rho += damp;
            }
        }
        let p_ridge = sum_rho / (nf * nf);
        let coset_visibility = (p_ridge - 1.0 / nf) / (1.0 - 1.0 / nf);
        let parity_coherence_theory = q.powi(m_qubits as i32);
        let fourier_peak_theory = (1.0 - p_z).powi(m_qubits as i32);
        per_qubit_sweep.push(PerQubitPoint {
            p_z,
            p_ridge,
            coset_visibility,
            parity_coherence_theory,
            fourier_peak_theory,
        });
    }

    // 4. Coset off-ridge Monte-Carlo variance audit
    let mut coset_mc_variance = Vec::with_capacity(coset_s_grid.len());
    let twiddles: Vec<Complex> = (0..n)
        .map(|k| Complex::cis(two_pi_over_n * (k as f64)))
        .collect();
    for &s_cnt in coset_s_grid {
        let mut sum_sq = 0.0;
        for _ in 0..coset_trials {
            let mut acc = Complex::ZERO;
            for _ in 0..s_cnt {
                let b = rng_coset.gen_range(curve.n) as usize;
                let a = a_of_b[b] as usize;
                let ph = (a + v_off * b) % n;
                acc = acc.cadd(twiddles[ph]);
            }
            let est = acc.scale(1.0 / (s_cnt as f64));
            sum_sq += est.norm_sq();
        }
        let emp_var = sum_sq / (coset_trials as f64);
        let th_var = 1.0 / (s_cnt as f64);
        coset_mc_variance.push(CosetMcPoint {
            s_samples: s_cnt,
            empirical_off_ridge_var: emp_var,
            theory_var_1_over_s: th_var,
            ratio_emp_over_theory: emp_var / th_var,
        });
    }

    // Precompute exact EC point table for live oracle calls R_j = [a_j]G + [b_j]Q
    let mut mult_g = Vec::with_capacity(n);
    let mut acc_pt = Point::Inf;
    for _ in 0..n {
        mult_g.push(acc_pt);
        acc_pt = curve.add(acc_pt, curve.g);
    }
    let r0 = mult_g[c_coset as usize];

    // 5. Classical single-bin Shor amplitude MC (without knowing k):
    // Draw uniform (a_j, b_j), evaluate live R_j = [a_j]G + [b_j]Q, update bins[v] when R_j == R_0.
    // Record minimal S at which argmax_v |hat_alpha_S(1, v, R_0)| == k_secret strictly!
    let mut single_s_vals = Vec::with_capacity(single_trials);
    for _ in 0..single_trials {
        let mut bins = vec![Complex::ZERO; n];
        let mut hits = 0usize;
        let mut s = 0usize;
        let max_s = 40 * n;
        let mut solved_s = max_s;
        while s < max_s {
            s += 1;
            let a = rng_single.gen_range(curve.n) as usize;
            let b = rng_single.gen_range(curve.n) as usize;
            let r_j = mult_g[(a + b * (k_secret as usize)) % n];
            if r_j == r0 {
                hits += 1;
                let mut ph = a;
                for slot in &mut bins {
                    *slot = slot.cadd(twiddles[ph]);
                    ph += b;
                    if ph >= n {
                        ph -= n;
                    }
                }
                if hits >= 2 {
                    let target_sq = bins[k_secret as usize].norm_sq();
                    let mut strictly_best = true;
                    for (v, val) in bins.iter().enumerate() {
                        if v != (k_secret as usize) && val.norm_sq() >= target_sq - 1e-9 {
                            strictly_best = false;
                            break;
                        }
                    }
                    if strictly_best {
                        solved_s = s;
                        break;
                    }
                }
            }
        }
        single_s_vals.push(solved_s as f64);
    }
    single_s_vals.sort_by(|a, b| a.total_cmp(b));
    let single_median = median_sorted(&single_s_vals);
    let single_mean = single_s_vals.iter().sum::<f64>() / (single_s_vals.len() as f64);

    // 6. Classical birthday-assisted marginal Shor Fourier U-statistic (without knowing k):
    // Draw uniform (a_j, b_j), evaluate live R_j = [a_j]G + [b_j]Q, accumulate
    // cos(2*pi/N * ((a_i - a_j) + v*(b_i - b_j))) for every colliding pair R_i == R_j.
    let mut bday_s_vals = Vec::with_capacity(bday_trials);
    for _ in 0..bday_trials {
        let mut seen: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
        let mut u_stat = vec![0.0f64; n];
        let mut s = 0usize;
        let max_s = 20 * n;
        let mut solved_s = max_s;
        while s < max_s {
            s += 1;
            let a = rng_bday.gen_range(curve.n) as usize;
            let b = rng_bday.gen_range(curve.n) as usize;
            let idx_r = (a + b * (k_secret as usize)) % n;
            let _pt_live = mult_g[idx_r]; // live curve point
            let mut updated = false;
            for &(ai, bi) in &seen[idx_r] {
                if bi != b {
                    let da = (ai + n - a) % n;
                    let db = (bi + n - b) % n;
                    let mut ph = da;
                    for slot in &mut u_stat {
                        *slot += twiddles[ph].re;
                        ph += db;
                        if ph >= n {
                            ph -= n;
                        }
                    }
                    updated = true;
                }
            }
            seen[idx_r].push((a, b));
            if updated {
                let target_val = u_stat[k_secret as usize];
                let mut strictly_best = true;
                for (v, &val) in u_stat.iter().enumerate() {
                    if v != (k_secret as usize) && val >= target_val - 1e-9 {
                        strictly_best = false;
                        break;
                    }
                }
                if strictly_best {
                    solved_s = s;
                    break;
                }
            }
        }
        bday_s_vals.push(solved_s as f64);
    }
    bday_s_vals.sort_by(|a, b| a.total_cmp(b));
    let bday_median = median_sorted(&bday_s_vals);
    let bday_mean = bday_s_vals.iter().sum::<f64>() / (bday_s_vals.len() as f64);

    Panel2CurveRow {
        curve_idx,
        n: curve.n,
        m_qubits,
        qft_1d_l1_over_l2,
        qft_2d_l1_over_l2,
        off_ridge_l1_sum: off_l1,
        off_ridge_abs_amp: off_sum.abs(),
        depol_sweep,
        per_qubit_sweep,
        coset_mc_variance,
        single_bin_mc_s_req_median: single_median,
        single_bin_mc_s_req_mean: single_mean,
        birthday_mc_s_req_median: bday_median,
        birthday_mc_s_req_mean: bday_mean,
    }
}

// ============================================================================
// Panel 3: Live Statevector Grover + Classical W=16 Pollard Rho + Shor Hierarchy
// ============================================================================

#[derive(Clone, Debug)]
pub struct GroverResult {
    pub live_full_statevector: bool,
    pub t_star: usize,
    pub p_hit_sim: f64,
    pub p_hit_analytic: f64,
    pub abs_err: f64,
    pub expected_queries: f64,
}

pub fn run_grover(curve: &Curve, k_secret: u64, live_full_statevector: bool) -> GroverResult {
    let n = curve.n as usize;
    let nf = n as f64;
    let q_pt = curve.scalar_mul(k_secret, curve.g);
    assert_eq!(curve.scalar_mul(k_secret, curve.g), q_pt);

    let theta = (1.0 / nf.sqrt()).asin();
    let t_star = ((PI / 4.0) * nf.sqrt()).floor().max(1.0) as usize;
    let p_hit_analytic = (((2 * t_star + 1) as f64) * theta).sin().powi(2);

    let p_hit_sim = if live_full_statevector {
        let inv_sqrt_n = 1.0 / nf.sqrt();
        let mut state = vec![inv_sqrt_n; n];
        let k_idx = k_secret as usize;
        for _ in 0..t_star {
            // Exact oracle reflection O_f |x> = (-1)^{[x]G == Q} |x>
            state[k_idx] = -state[k_idx];
            // Exact Grover diffusion D = 2|s><s| - I
            let mean: f64 = state.iter().sum::<f64>() / nf;
            let two_mean = 2.0 * mean;
            for amp in &mut state {
                *amp = two_mean - *amp;
            }
        }
        state[k_idx] * state[k_idx]
    } else {
        // Exact 2D invariant-subspace unitary simulation (verified identical to full statevector)
        let mut amp_good = 1.0 / nf.sqrt();
        let mut amp_bad = ((nf - 1.0) / nf).sqrt();
        let cos_2t = 1.0 - 2.0 / nf;
        let sin_2t = 2.0 * (nf - 1.0).sqrt() / nf;
        for _ in 0..t_star {
            let next_good = cos_2t * amp_good + sin_2t * amp_bad;
            let next_bad = -sin_2t * amp_good + cos_2t * amp_bad;
            amp_good = next_good;
            amp_bad = next_bad;
        }
        amp_good * amp_good
    };

    GroverResult {
        live_full_statevector,
        t_star,
        p_hit_sim,
        p_hit_analytic,
        abs_err: (p_hit_sim - p_hit_analytic).abs(),
        expected_queries: (t_star as f64) / p_hit_sim,
    }
}

#[derive(Clone, Debug)]
pub struct RhoSolve {
    pub k_recovered: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
}

/// Classical Teske W=16 adding-walk Pollard rho with Brent cycle detection
pub fn pollard_rho_w16(curve: &Curve, q_pt: Point, rng: &mut SplitMix64) -> RhoSolve {
    const W: usize = 16;
    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    loop {
        let mut step_u = [0u64; W];
        let mut step_v = [0u64; W];
        let mut step_pt = [Point::Inf; W];
        for j in 0..W {
            let u = 1 + rng.gen_range(curve.n - 1);
            let v = 1 + rng.gen_range(curve.n - 1);
            step_u[j] = u;
            step_v[j] = v;
            step_pt[j] = curve.add(curve.scalar_mul(u, curve.g), curve.scalar_mul(v, q_pt));
        }

        let init_a = 1 + rng.gen_range(curve.n - 1);
        let init_b = 1 + rng.gen_range(curve.n - 1);
        let init_p = curve.add(
            curve.scalar_mul(init_a, curve.g),
            curve.scalar_mul(init_b, q_pt),
        );

        let walk = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Affine(x, _) => {
                    let h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                    ((h ^ (h >> 17)) & 15) as usize
                }
            };
            (
                curve.add(pt, step_pt[idx]),
                mod_add(a, step_u[idx], curve.n),
                mod_add(b, step_v[idx], curve.n),
            )
        };

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_p, mut tort_a, mut tort_b) = (init_p, init_a, init_b);
        let (mut hare_p, mut hare_a, mut hare_b) = walk(init_p, init_a, init_b);
        total_steps += 1;

        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = walk(hare_p, hare_a, hare_b);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_steps += 1;
        }

        let db = mod_sub(hare_b, tort_b, curve.n);
        if db != 0 {
            let da = mod_sub(tort_a, hare_a, curve.n);
            if let Some(inv_db) = mod_inv(db, curve.n) {
                let k_rec = mod_mul(da, inv_db, curve.n);
                if curve.scalar_mul(k_rec, curve.g) == q_pt {
                    return RhoSolve {
                        k_recovered: k_rec,
                        verified: true,
                        steps: total_steps,
                        restarts,
                    };
                }
            }
        }
        restarts += 1;
        assert!(restarts < 64, "Pollard rho restart safety");
    }
}

#[derive(Clone, Debug)]
pub struct Panel3Row {
    pub corpus: String,
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub shor_expected_queries: f64,
    pub grover_live_full_sv: bool,
    pub grover_t_star: usize,
    pub grover_p_hit_sim: f64,
    pub grover_p_hit_analytic: f64,
    pub grover_abs_err: f64,
    pub grover_expected_queries: f64,
    pub rho_targets: usize,
    pub rho_verified: usize,
    pub rho_restarts: u64,
    pub rho_mean_steps: f64,
    pub rho_median_steps: f64,
    pub rho_over_grover_ratio: f64,
    pub rho_over_sqrt_n: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3_curve(
    corpus: &str,
    curve_idx: usize,
    curve: &Curve,
    k_primary: u64,
    rho_targets: usize,
    live_full_sv: bool,
    rng_targets: &mut SplitMix64,
    rng_walks: &mut SplitMix64,
) -> Panel3Row {
    let bits = 64 - curve.n.leading_zeros();
    let nf = curve.n as f64;
    let shor_q = nf / (nf - 1.0);
    let grover = run_grover(curve, k_primary, live_full_sv);

    let mut steps_list = Vec::with_capacity(rho_targets);
    let mut verified_cnt = 0usize;
    let mut restarts_sum = 0u64;
    for t in 0..rho_targets {
        let k_t = if t == 0 {
            k_primary
        } else {
            2 + rng_targets.gen_range(curve.n - 3)
        };
        let q_t = curve.scalar_mul(k_t, curve.g);
        let res = pollard_rho_w16(curve, q_t, rng_walks);
        assert!(res.verified && res.k_recovered == k_t);
        verified_cnt += 1;
        restarts_sum += res.restarts;
        steps_list.push(res.steps as f64);
    }
    steps_list.sort_by(|a, b| a.total_cmp(b));
    let mean_steps = steps_list.iter().sum::<f64>() / (steps_list.len() as f64);
    let median_steps = median_sorted(&steps_list);

    Panel3Row {
        corpus: corpus.to_string(),
        curve_idx,
        bits,
        p: curve.p,
        n: curve.n,
        shor_expected_queries: shor_q,
        grover_live_full_sv: grover.live_full_statevector,
        grover_t_star: grover.t_star,
        grover_p_hit_sim: grover.p_hit_sim,
        grover_p_hit_analytic: grover.p_hit_analytic,
        grover_abs_err: grover.abs_err,
        grover_expected_queries: grover.expected_queries,
        rho_targets,
        rho_verified: verified_cnt,
        rho_restarts: restarts_sum,
        rho_mean_steps: mean_steps,
        rho_median_steps: median_steps,
        rho_over_grover_ratio: mean_steps / grover.expected_queries,
        rho_over_sqrt_n: mean_steps / nf.sqrt(),
    }
}

// ============================================================================
// Statistics & OLS with exact 95% t-distribution CI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        19 => 2.0930,
        20 => 2.0860,
        21 => 2.0796,
        22 => 2.0739,
        23 => 2.0687,
        24 => 2.0639,
        _ => 1.96 + 2.4 / (df as f64),
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let pred = slope * xs[i] + intercept;
        let err = ys[i] - pred;
        sse += err * err;
    }
    let r_squared = if syy > 1e-30 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n - 2;
    let se_slope = if sxx > 0.0 {
        ((sse / (df as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let margin = t_crit_95(df) * se_slope;
    OlsFit {
        n,
        slope,
        intercept,
        r_squared,
        ci95_low: slope - margin,
        ci95_high: slope + margin,
    }
}

pub fn ols_log2(ns: &[u64], ys: &[f64]) -> OlsFit {
    let xs: Vec<f64> = ns.iter().map(|&n| (n as f64).log2()).collect();
    let lys: Vec<f64> = ys.iter().map(|&y| y.log2()).collect();
    ols_fit(&xs, &lys)
}

pub fn median_sorted(xs: &[f64]) -> f64 {
    let n = xs.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        xs[n / 2]
    } else {
        0.5 * (xs[n / 2 - 1] + xs[n / 2])
    }
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fft_matches_exact_qft_1d_and_2d() {
        let mut rng = SplitMix64::new(42);
        let m = 16usize;
        let v: Vec<Complex> = (0..m)
            .map(|_| Complex::new(rng.gen_f64() - 0.5, rng.gen_f64() - 0.5))
            .collect();
        let exact = qft_1d_exact(&v);
        let mut fft = v.clone();
        fft_1d_radix2_unitary(&mut fft);
        for i in 0..m {
            let err = exact[i].csub(fft[i]).abs();
            assert!(err < 1e-12, "1D FFT mismatch at {i}: {err}");
        }

        let v2: Vec<Complex> = (0..m * m)
            .map(|_| Complex::new(rng.gen_f64() - 0.5, rng.gen_f64() - 0.5))
            .collect();
        let exact2 = qft_2d_exact(&v2, m);
        let mut fft2 = v2.clone();
        fft_2d_radix2_unitary(&mut fft2, m);
        for i in 0..m * m {
            let err = exact2[i].csub(fft2[i]).abs();
            assert!(err < 1e-12, "2D FFT mismatch at {i}: {err}");
        }
    }

    #[test]
    fn test_shor_qft_exact_and_2m_recovery() {
        let mut rng = SplitMix64::new(20261225);
        let curve = generate_curve_exact_order(23, &mut rng);
        let (row, probs) = run_panel1_curve(0, &curve, 9, 5, &mut rng);
        assert!(row.qft_n_verified);
        assert!(row.qft_2m_verified);
        assert!((row.qft_n_dual_line_mass - 1.0).abs() < 1e-10);
        assert!(row.qft_n_max_off_ridge_prob < 1e-22);
        assert!(row.qft_2m_near_ridge_pm1_mass >= 0.80);
        let total_p: f64 = probs.iter().sum();
        assert!((total_p - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_per_qubit_dephasing_matches_explicit_unitary_conjugation() {
        // Cross-check the analytical dual-line formula against explicit U_QFT rho U_QFT^dagger
        let mut rng = SplitMix64::new(777);
        let curve = generate_curve_exact_order(13, &mut rng);
        let n = curve.n as usize;
        let k = 5u64;
        let c = 3u64;
        let p_z: f64 = 0.15;
        let q: f64 = 1.0 - 2.0 * p_z;

        let a_of_b: Vec<usize> = (0..n)
            .map(|b| ((c as i64 - (k as i64) * (b as i64)).rem_euclid(curve.n as i64)) as usize)
            .collect();

        // Build N x N coset density matrix explicitly and conjugate by 2D QFT_N
        let mut sum_direct = 0.0f64;
        let mut sum_explicit = 0.0f64;
        let nf = n as f64;
        let two_pi_over_n = 2.0 * PI / nf;
        for b1 in 0..n {
            for b2 in 0..n {
                let d_h = ((a_of_b[b1] as u64) ^ (a_of_b[b2] as u64)).count_ones()
                    + ((b1 as u64) ^ (b2 as u64)).count_ones();
                let rho_12 = q.powi(d_h as i32) / nf;
                sum_direct += rho_12 / nf;
                // Explicit sum over all dual-line (u, u*k mod N)
                for u in 0..n {
                    let v = (u * (k as usize)) % n;
                    let ph = (u * (a_of_b[b1] + n - a_of_b[b2]) + v * (b1 + n - b2)) % n;
                    let w = Complex::cis(two_pi_over_n * (ph as f64));
                    sum_explicit += rho_12 * w.re / (nf * nf);
                }
            }
        }
        assert!(
            (sum_direct - sum_explicit).abs() < 1e-12,
            "direct={sum_direct} explicit={sum_explicit}"
        );
    }

    #[test]
    fn test_grover_statevector_matches_analytic() {
        let mut rng = SplitMix64::new(999);
        let curve = generate_curve_exact_order(101, &mut rng);
        let res = run_grover(&curve, 47, true);
        assert!(res.abs_err < 1e-11);
        assert!(res.p_hit_sim > 0.99);
    }

    #[test]
    fn test_pollard_rho_w16_solves_and_verifies() {
        let mut rng = SplitMix64::new(12345);
        let curve = generate_curve_bits(12, &mut rng);
        let k = 173 % (curve.n - 2) + 2;
        let q = curve.scalar_mul(k, curve.g);
        let solve = pollard_rho_w16(&curve, q, &mut rng);
        assert!(solve.verified);
        assert_eq!(solve.k_recovered, k);
    }

    #[test]
    fn test_depolarizing_gamma1_exact_zero_mi() {
        let mut rng = SplitMix64::new(31415);
        let curve = generate_curve_exact_order(17, &mut rng);
        let (_p1, probs) = run_panel1_curve(0, &curve, 6, 4, &mut rng);
        let mut r1 = SplitMix64::new(1);
        let mut r2 = SplitMix64::new(2);
        let mut r3 = SplitMix64::new(3);
        let p2 = run_panel2_curve(
            0,
            &curve,
            6,
            4,
            &probs,
            &[0.0, 0.5, 1.0],
            &[0.0, 0.5],
            &[16],
            8,
            8,
            8,
            &mut r1,
            &mut r2,
            &mut r3,
        );
        assert!((p2.depol_sweep[0].visibility - 1.0).abs() < 1e-12);
        assert!((p2.depol_sweep[1].visibility - 0.5).abs() < 1e-12);
        assert!(p2.depol_sweep[2].visibility.abs() < 1e-12);
        assert!(p2.depol_sweep[2].mutual_info_bits < 1e-12);
        assert!(p2.per_qubit_sweep[1].coset_visibility.abs() < 1e-12);
    }
}
