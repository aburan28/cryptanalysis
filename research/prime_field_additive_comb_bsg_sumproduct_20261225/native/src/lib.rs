#![forbid(unsafe_code)]

use std::collections::{BTreeMap, HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Minimal SEEDS.json Parser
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

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedManifest {
    pub corpus_curve_gen: u64,
    pub panel1_pos_ctrl: u64,
    pub panel1_bsg_noise: u64,
    pub panel2_ap_stride: u64,
    pub panel2_quad_shift: u64,
    pub panel2_rand_null: u64,
    pub panel2_fp_rand_null: u64,
    pub panel3_target_k: u64,
    pub panel3_rho_walk: u64,
    pub panel3_ic_harvest: u64,
    pub panel3_wiedemann: u64,
}

impl SeedManifest {
    pub fn parse_json(text: &str) -> Result<Self, String> {
        let extract = |key: &str| -> Result<u64, String> {
            let pat = format!("\"{key}\"");
            let pos = text
                .find(&pat)
                .ok_or_else(|| format!("missing key {key} in SEEDS.json"))?;
            let after = &text[pos + pat.len()..];
            let colon = after
                .find(':')
                .ok_or_else(|| format!("missing colon after {key}"))?;
            let rest = after[colon + 1..].trim_start();
            let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
            digits
                .parse::<u64>()
                .map_err(|e| format!("failed to parse u64 for {key}: {e}"))
        };
        Ok(Self {
            corpus_curve_gen: extract("corpus_curve_gen")?,
            panel1_pos_ctrl: extract("panel1_pos_ctrl")?,
            panel1_bsg_noise: extract("panel1_bsg_noise")?,
            panel2_ap_stride: extract("panel2_ap_stride")?,
            panel2_quad_shift: extract("panel2_quad_shift")?,
            panel2_rand_null: extract("panel2_rand_null")?,
            panel2_fp_rand_null: extract("panel2_fp_rand_null")?,
            panel3_target_k: extract("panel3_target_k")?,
            panel3_rho_walk: extract("panel3_rho_walk")?,
            panel3_ic_harvest: extract("panel3_ic_harvest")?,
            panel3_wiedemann: extract("panel3_wiedemann")?,
        })
    }
}

// ============================================================================
// 2. Exact F_p Field Arithmetic & Primality Testing
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub group_ops: u64,
    pub fmul: u64,
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    (s % p as u128) as u64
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
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
pub fn mul_mod_counted(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    mul_mod(a, b, p)
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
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

pub fn inv_mod_counted(a: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    // Charge modular inversion at exact Fermat/EGCD equivalent ~log2(p) fmuls?
    // Keep convention clean and transparent: count actual EGCD division/update steps.
    if a == 0 || p <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, (a % p) as i128);
    while new_r != 0 {
        let q = r / new_r;
        ops.fmul += 1;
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
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let v = a % p;
    if v == 0 {
        return 0;
    }
    let e = pow_mod(v, (p - 1) / 2, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let n = a % p;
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
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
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
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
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

pub fn prime_factors(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push(n);
    }
    out
}

pub fn primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let pf = prime_factors(phi);
    for g in 2..p {
        let ok = pf.iter().all(|&q| pow_mod(g, phi / q, p) != 1);
        if ok {
            return g;
        }
    }
    unreachable!("prime p always has a primitive root")
}

/// Returns the unique multiplicative subgroup H < F_p^* of order d | (p - 1), sorted ascending.
pub fn mult_subgroup(p: u64, d: u64) -> Vec<u64> {
    assert!((p - 1).is_multiple_of(d) && d >= 1);
    let g = primitive_root(p);
    let h = pow_mod(g, (p - 1) / d, p);
    let mut elems = Vec::with_capacity(d as usize);
    let mut cur = 1u64;
    for _ in 0..d {
        elems.push(cur);
        cur = mul_mod(cur, h, p);
    }
    assert_eq!(cur, 1);
    elems.sort_unstable();
    elems.dedup();
    assert_eq!(elems.len(), d as usize);
    elems
}

// ============================================================================
// 3. Elliptic Curve E(F_p): y^2 = x^3 + A*x + B
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: u32,
    pub idx: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
    pub d_lo: u64,
    pub d_hi: u64,
}

impl Curve {
    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                x < self.p && y < self.p && mul_mod(y, y, self.p) == self.rhs(x)
            }
        }
    }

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

    /// Canonical representative with y <= (p - 1) / 2; returns (canon_pt, flipped).
    #[inline]
    pub fn canonical(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Affine(x, y) => {
                if y <= (self.p - 1) / 2 {
                    (Point::Affine(x, y), false)
                } else {
                    (Point::Affine(x, self.p - y), true)
                }
            }
        }
    }

    /// Canonical point for x if x lies on the curve (with y <= (p - 1) / 2).
    pub fn lift_x_canonical(&self, x: u64) -> Option<Point> {
        let y = sqrt_mod(self.rhs(x), self.p)?;
        let y_can = y.min(self.p - y);
        Some(Point::Affine(x, y_can))
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        ops.group_ops += 1;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling: lambda = (3 x1^2 + a) / (2 y1)
                    let x1_sq = mul_mod_counted(x1, x1, self.p, ops);
                    let num = add_mod(
                        add_mod(add_mod(x1_sq, x1_sq, self.p), x1_sq, self.p),
                        self.a,
                        self.p,
                    );
                    let den = add_mod(y1, y1, self.p);
                    let inv = inv_mod_counted(den, self.p, ops).expect("2*y1 != 0 mod p");
                    let lam = mul_mod_counted(num, inv, self.p, ops);
                    let lam_sq = mul_mod_counted(lam, lam, self.p, ops);
                    let x3 = sub_mod(lam_sq, add_mod(x1, x1, self.p), self.p);
                    let dx = sub_mod(x1, x3, self.p);
                    let y3 = sub_mod(mul_mod_counted(lam, dx, self.p, ops), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let dy = sub_mod(y2, y1, self.p);
                    let dx = sub_mod(x2, x1, self.p);
                    let inv = inv_mod_counted(dx, self.p, ops).expect("x2 != x1 mod p");
                    let lam = mul_mod_counted(dy, inv, self.p, ops);
                    let lam_sq = mul_mod_counted(lam, lam, self.p, ops);
                    let x3 = sub_mod(sub_mod(lam_sq, x1, self.p), x2, self.p);
                    let y3 = sub_mod(
                        mul_mod_counted(lam, sub_mod(x1, x3, self.p), self.p, ops),
                        y1,
                        self.p,
                    );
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

    /// Exact Semaev 3rd summation polynomial S_3(x1, x2, x3) mod p.
    pub fn semaev_s3_counted(&self, x1: u64, x2: u64, x3: u64, ops: &mut OpCounter) -> u64 {
        let p = self.p;
        let dx = sub_mod(x1, x2, p);
        let dx2 = mul_mod_counted(dx, dx, p, ops);
        let x3_2 = mul_mod_counted(x3, x3, p, ops);
        let term2 = mul_mod_counted(dx2, x3_2, p, ops);

        let s12 = add_mod(x1, x2, p);
        let p12 = mul_mod_counted(x1, x2, p, ops);
        let p12_plus_a = add_mod(p12, self.a, p);
        let inner = add_mod(
            mul_mod_counted(s12, p12_plus_a, p, ops),
            add_mod(self.b, self.b, p),
            p,
        );
        let two_inner = add_mod(inner, inner, p);
        let term1 = mul_mod_counted(two_inner, x3, p, ops);

        let p12_minus_a = sub_mod(p12, self.a, p);
        let c1 = mul_mod_counted(p12_minus_a, p12_minus_a, p, ops);
        let four_b = mul_mod_counted(4 % p, self.b, p, ops);
        let c2 = mul_mod_counted(four_b, s12, p, ops);
        let term0 = sub_mod(c1, c2, p);

        add_mod(sub_mod(term2, term1, p), term0, p)
    }

    /// Build exact lookup map Point -> k such that [k]G = Point (used ONLY in Panels 1 & 2 verification).
    pub fn build_dlog_map(&self) -> HashMap<Point, u64> {
        let mut map = HashMap::with_capacity(self.n as usize);
        map.insert(Point::Inf, 0);
        let mut cur = self.g;
        for k in 1..self.n {
            map.insert(cur, k);
            cur = self.add(cur, self.g);
        }
        assert_eq!(cur, Point::Inf, "G must have exact order N");
        map
    }
}

/// Fast exact point count #E(F_p) using a precomputed quadratic-residue table for prime p.
pub fn build_qr_table(p: u64) -> Vec<i8> {
    let mut qr = vec![-1i8; p as usize];
    qr[0] = 0;
    for t in 1..=(p - 1) / 2 {
        qr[((t * t) % p) as usize] = 1;
    }
    qr
}

pub fn count_curve_points_with_qr(p: u64, a: u64, b: u64, qr: &[i8]) -> u64 {
    let mut sum: i64 = 0;
    for x in 0..p {
        let x2 = (x * x) % p;
        let x3 = (x2 * x) % p;
        let rhs = (x3 + (a * x) % p + b) % p;
        sum += qr[rhs as usize] as i64;
    }
    (p as i64 + 1 + sum) as u64
}

pub fn count_curve_points(p: u64, a: u64, b: u64) -> u64 {
    let qr = build_qr_table(p);
    count_curve_points_with_qr(p, a, b, &qr)
}

/// Deterministic corpus of 42 prime-order subgroup-friendly curves (6 per b in 12..=18).
pub fn generate_corpus(seed: u64) -> Vec<Curve> {
    let mut rng = SplitMix64::new(seed);
    let mut corpus = Vec::with_capacity(42);
    // Target subgroup orders d_lo ~ 2 * ceil(2^{b/3}) and d_hi = 2 * d_lo so that
    // |{x in H_lo : on E}| ~ ceil(N^{1/3}) and |{x in H_hi : on E}| ~ ceil(N^{0.38}).
    let schedule: &[(u32, u64)] = &[
        (12, 34),
        (13, 42),
        (14, 54),
        (15, 68),
        (16, 84),
        (17, 106),
        (18, 132),
    ];

    for &(bits, d_lo) in schedule {
        let d_hi = 2 * d_lo;
        let p_min = (1u64 << (bits - 1)) + 1;
        let p_max = (1u64 << bits) - 1;
        let mut candidates = Vec::new();
        let mut k = (p_min - 1).div_ceil(d_hi);
        loop {
            let p = k * d_hi + 1;
            if p > p_max {
                break;
            }
            if p >= p_min && is_prime_u64(p) {
                candidates.push(p);
            }
            k += 1;
        }
        assert!(
            candidates.len() >= 6,
            "need >= 6 subgroup-friendly primes for {bits}b (got {})",
            candidates.len()
        );
        // Shuffle candidates deterministically
        for i in (1..candidates.len()).rev() {
            let j = rng.next_range((i + 1) as u64) as usize;
            candidates.swap(i, j);
        }

        let mut found_for_bits = 0usize;
        for &p in &candidates {
            if found_for_bits >= 6 {
                break;
            }
            let h_lo = mult_subgroup(p, d_lo);
            let h_hi = mult_subgroup(p, d_hi);
            let qr = build_qr_table(p);
            // Try random (a, b) until strictly prime order N with good H_lo / H_hi curve counts
            let mut found_curve = None;
            for _ in 0..800 {
                let a = 1 + rng.next_range(p - 1);
                let b = 1 + rng.next_range(p - 1);
                // Non-singular check: 4 a^3 + 27 b^2 != 0 mod p
                let a3 = mul_mod(mul_mod(a, a, p), a, p);
                let b2 = mul_mod(b, b, p);
                let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
                if disc == 0 {
                    continue;
                }
                let n = count_curve_points_with_qr(p, a, b, &qr);
                if n == p || !is_prime_u64(n) {
                    continue;
                }
                // Count canonical points in H_lo and H_hi
                let c_lo = h_lo
                    .iter()
                    .filter(|&&x| {
                        let rhs = add_mod(
                            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
                            b,
                            p,
                        );
                        qr[rhs as usize] == 1
                    })
                    .count();
                let c_hi = h_hi
                    .iter()
                    .filter(|&&x| {
                        let rhs = add_mod(
                            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
                            b,
                            p,
                        );
                        qr[rhs as usize] == 1
                    })
                    .count();
                let target_lo = (n as f64).cbrt().ceil() as usize;
                let target_hi = (n as f64).powf(0.38).ceil() as usize;
                if c_lo >= (target_lo * 3) / 4
                    && c_lo <= (target_lo * 5) / 4
                    && c_hi >= (target_hi * 3) / 4
                    && c_hi <= (target_hi * 5) / 4
                {
                    // Find a generator G (any non-Inf point has prime order N)
                    let mut g = Point::Inf;
                    for x in 1..p {
                        let rhs = add_mod(
                            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
                            b,
                            p,
                        );
                        if let Some(y) = sqrt_mod(rhs, p) {
                            if y != 0 {
                                g = Point::Affine(x, y.min(p - y));
                                break;
                            }
                        }
                    }
                    let c = Curve {
                        bits,
                        idx: found_for_bits,
                        p,
                        a,
                        b,
                        n,
                        g,
                        d_lo,
                        d_hi,
                    };
                    assert!(c.is_on_curve(g));
                    assert_eq!(c.scalar_mul(n, g), Point::Inf);
                    found_curve = Some(c);
                    break;
                }
            }
            if let Some(c) = found_curve {
                corpus.push(c);
                found_for_bits += 1;
            }
        }
        assert_eq!(found_for_bits, 6, "failed to find 6 curves at {bits}b");
    }
    corpus
}

// ============================================================================
// 4. Exact Additive Combinatorics Engine & Analytic Null Expectations
// ============================================================================

/// Exact hypergeometric expectation E[E(B)] for a uniformly random K-subset of an odd-order
/// cyclic group of order N (holds identically for prime-order E(F_p) and (F_p, +)).
pub fn exact_e_rand_odd(k: usize, n: u64) -> f64 {
    let kf = k as f64;
    let nf = n as f64;
    let triv = 2.0 * kf * kf - kf;
    if k <= 2 {
        return triv;
    }
    let nontriv = kf * (kf - 1.0) * (kf - 1.0) * (kf - 2.0) / (nf - 2.0);
    triv + nontriv
}

/// Exact hypergeometric expectation E[E_*(X)] for a uniformly random K-subset of an even-order
/// cyclic group of order M = p - 1 (holds identically for (F_p^*, *)).
pub fn exact_e_rand_even(k: usize, m: u64) -> f64 {
    let kf = k as f64;
    let mf = m as f64;
    let triv = 2.0 * kf * kf - kf;
    if k <= 1 {
        return triv;
    }
    let t_neg = kf * (kf - 1.0) / (mf - 1.0);
    let t_3 = if k >= 3 {
        2.0 * kf * (kf - 1.0) * (kf - 2.0) / (mf - 1.0)
    } else {
        0.0
    };
    let t_4 = if k >= 4 {
        kf * (kf - 1.0) * (kf - 2.0) * (kf - 3.0) * (mf - 2.0) / ((mf - 1.0) * (mf - 3.0))
    } else {
        0.0
    };
    triv + t_neg + t_3 + t_4
}

#[derive(Clone, Debug)]
pub struct SumsetStats {
    pub size: usize,
    pub sumset_size: usize,
    pub doubling: f64,
    pub energy: u64,
    pub energy_nonzero: u64,
    pub r_zero: u64,
    pub max_r_nonzero: u64,
    pub popular_ge4: usize,
    pub threefold_size: usize,
}

/// Exact EC group-law sumset + additive energy, cross-checked against dlog table, plus exact 3-fold sumset.
pub fn compute_ec_sumset_stats(
    curve: &Curve,
    pts: &[Point],
    dlog_map: &HashMap<Point, u64>,
) -> (SumsetStats, bool) {
    let k = pts.len();
    let mut counts: HashMap<Point, u64> = HashMap::with_capacity(k * k / 2 + 8);
    for &p1 in pts {
        for &p2 in pts {
            let s = curve.add(p1, p2);
            *counts.entry(s).or_insert(0) += 1;
        }
    }
    let sumset_size = counts.len();
    let mut energy = 0u64;
    let mut r_zero = 0u64;
    let mut max_r_nonzero = 0u64;
    let mut popular_ge4 = 0usize;
    for (&pt, &r) in &counts {
        energy += r * r;
        if pt == Point::Inf {
            r_zero = r;
        } else {
            if r > max_r_nonzero {
                max_r_nonzero = r;
            }
            if r >= 4 {
                popular_ge4 += 1;
            }
        }
    }

    // Independent cross-check via dlog_map AND exact 3-fold sumset |B + B + B|
    let dlogs: Vec<u64> = pts.iter().map(|pt| dlog_map[pt]).collect();
    let mut dlog_counts: HashMap<u64, u64> = HashMap::with_capacity(sumset_size);
    for &a in &dlogs {
        for &b in &dlogs {
            let s = (a + b) % curve.n;
            *dlog_counts.entry(s).or_insert(0) += 1;
        }
    }
    let dlog_energy: u64 = dlog_counts.values().map(|&r| r * r).sum();
    let parity_ok = dlog_counts.len() == sumset_size && dlog_energy == energy;

    // Exact 3-fold sumset |B + B + B|
    let mut seen3 = vec![false; curve.n as usize];
    let mut threefold_size = 0usize;
    let s2_vals: Vec<u64> = dlog_counts.keys().copied().collect();
    for &s2 in &s2_vals {
        for &c in &dlogs {
            let s3 = ((s2 + c) % curve.n) as usize;
            if !seen3[s3] {
                seen3[s3] = true;
                threefold_size += 1;
            }
        }
    }

    let stats = SumsetStats {
        size: k,
        sumset_size,
        doubling: sumset_size as f64 / k as f64,
        energy,
        energy_nonzero: energy - r_zero * r_zero,
        r_zero,
        max_r_nonzero,
        popular_ge4,
        threefold_size,
    };
    (stats, parity_ok)
}

/// Fast dlog-only sumset stats for the 8 matched random draws (after EC parity is verified).
pub fn compute_dlog_sumset_stats(dlogs: &[u64], n: u64) -> SumsetStats {
    let k = dlogs.len();
    let mut counts: HashMap<u64, u64> = HashMap::with_capacity(k * k / 2 + 8);
    for &a in dlogs {
        for &b in dlogs {
            let s = (a + b) % n;
            *counts.entry(s).or_insert(0) += 1;
        }
    }
    let sumset_size = counts.len();
    let mut energy = 0u64;
    let mut r_zero = 0u64;
    let mut max_r_nonzero = 0u64;
    let mut popular_ge4 = 0usize;
    for (&s, &r) in &counts {
        energy += r * r;
        if s == 0 {
            r_zero = r;
        } else {
            if r > max_r_nonzero {
                max_r_nonzero = r;
            }
            if r >= 4 {
                popular_ge4 += 1;
            }
        }
    }
    let mut seen3 = vec![false; n as usize];
    let mut threefold_size = 0usize;
    let s2_vals: Vec<u64> = counts.keys().copied().collect();
    for &s2 in &s2_vals {
        for &c in dlogs {
            let s3 = ((s2 + c) % n) as usize;
            if !seen3[s3] {
                seen3[s3] = true;
                threefold_size += 1;
            }
        }
    }
    SumsetStats {
        size: k,
        sumset_size,
        doubling: sumset_size as f64 / k as f64,
        energy,
        energy_nonzero: energy - r_zero * r_zero,
        r_zero,
        max_r_nonzero,
        popular_ge4,
        threefold_size,
    }
}

#[derive(Clone, Debug)]
pub struct FieldStats {
    pub size: usize,
    pub set_size: usize,
    pub doubling: f64,
    pub energy: u64,
    pub max_r: u64,
}

pub fn compute_fp_add_stats(xs: &[u64], p: u64) -> FieldStats {
    let k = xs.len();
    let mut counts: HashMap<u64, u64> = HashMap::with_capacity(k * k / 2 + 8);
    for &a in xs {
        for &b in xs {
            *counts.entry(add_mod(a, b, p)).or_insert(0) += 1;
        }
    }
    let energy: u64 = counts.values().map(|&r| r * r).sum();
    let max_r = counts.values().copied().max().unwrap_or(0);
    FieldStats {
        size: k,
        set_size: counts.len(),
        doubling: counts.len() as f64 / k as f64,
        energy,
        max_r,
    }
}

pub fn compute_fp_mul_stats(xs: &[u64], p: u64) -> FieldStats {
    let nz: Vec<u64> = xs.iter().copied().filter(|&x| x != 0).collect();
    let k = nz.len();
    let mut counts: HashMap<u64, u64> = HashMap::with_capacity(k * k / 2 + 8);
    for &a in &nz {
        for &b in &nz {
            *counts.entry(mul_mod(a, b, p)).or_insert(0) += 1;
        }
    }
    let energy: u64 = counts.values().map(|&r| r * r).sum();
    let max_r = counts.values().copied().max().unwrap_or(0);
    FieldStats {
        size: k,
        set_size: counts.len(),
        doubling: counts.len() as f64 / k as f64,
        energy,
        max_r,
    }
}

// ============================================================================
// 5. Coordinate Factor-Base Constructors (4 Families + Random)
// ============================================================================

/// Returns canonical half-lift points (y <= (p-1)/2, distinct x) of exact size K.
pub fn build_fb_interval(curve: &Curve, k: usize) -> Vec<Point> {
    let mut out = Vec::with_capacity(k);
    for x in 1..curve.p {
        if let Some(pt) = curve.lift_x_canonical(x) {
            if let Point::Affine(_, y) = pt {
                if y != 0 {
                    out.push(pt);
                    if out.len() == k {
                        break;
                    }
                }
            }
        }
    }
    assert_eq!(out.len(), k);
    out
}

pub fn build_fb_ap(curve: &Curve, k: usize, rng: &mut SplitMix64) -> Vec<Point> {
    let x0 = 1 + rng.next_range(curve.p - 1);
    let stride = 2 + rng.next_range(curve.p - 3);
    let mut out = Vec::with_capacity(k);
    let mut cur = x0;
    for _ in 0..curve.p {
        if cur != 0 {
            if let Some(pt) = curve.lift_x_canonical(cur) {
                if let Point::Affine(_, y) = pt {
                    if y != 0 {
                        out.push(pt);
                        if out.len() == k {
                            break;
                        }
                    }
                }
            }
        }
        cur = add_mod(cur, stride, curve.p);
    }
    assert_eq!(out.len(), k);
    out
}

pub fn build_fb_mult_subgroup(curve: &Curve, d: u64) -> Vec<Point> {
    let sub = mult_subgroup(curve.p, d);
    let mut out = Vec::new();
    for x in sub {
        if let Some(pt) = curve.lift_x_canonical(x) {
            if let Point::Affine(_, y) = pt {
                if y != 0 {
                    out.push(pt);
                }
            }
        }
    }
    out
}

pub fn build_fb_quad(curve: &Curve, k: usize, rng: &mut SplitMix64) -> Vec<Point> {
    let c = 1 + rng.next_range(curve.p - 1);
    let mut out = Vec::with_capacity(k);
    let mut seen_x = HashSet::with_capacity(k * 2);
    for t in 1..=(curve.p / 2) {
        let x = add_mod(mul_mod(t, t, curve.p), c, curve.p);
        if x == 0 || !seen_x.insert(x) {
            continue;
        }
        if let Some(pt) = curve.lift_x_canonical(x) {
            if let Point::Affine(_, y) = pt {
                if y != 0 {
                    out.push(pt);
                    if out.len() == k {
                        break;
                    }
                }
            }
        }
    }
    assert_eq!(out.len(), k);
    out
}

pub fn build_fb_random_canonical(curve: &Curve, k: usize, rng: &mut SplitMix64) -> Vec<Point> {
    let mut out = Vec::with_capacity(k);
    let mut seen_x = HashSet::with_capacity(k * 2);
    while out.len() < k {
        let x = 1 + rng.next_range(curve.p - 1);
        if !seen_x.insert(x) {
            continue;
        }
        if let Some(pt) = curve.lift_x_canonical(x) {
            if let Point::Affine(_, y) = pt {
                if y != 0 {
                    out.push(pt);
                }
            }
        }
    }
    out
}

pub fn symmetrize(curve: &Curve, half: &[Point]) -> Vec<Point> {
    let mut out = Vec::with_capacity(half.len() * 2);
    for &pt in half {
        out.push(pt);
        out.push(curve.neg(pt));
    }
    out
}

// ============================================================================
// 6. Panel 1: Live Positive Control A (Exact Structured Sets & BSG Collapse)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub k_ap: usize,
    pub d_sub: u64,
    pub ap_sumset: usize,
    pub ap_doubling: f64,
    pub ap_energy: u64,
    pub ap_energy_formula: u64,
    pub ap_energy_over_rand: f64,
    pub ap_max_r: u64,
    pub fp_int_sumset: usize,
    pub fp_int_energy: u64,
    pub fp_int_exact_ok: bool,
    pub fp_sub_prodset: usize,
    pub fp_sub_doubling: f64,
    pub fp_sub_energy: u64,
    pub fp_sub_energy_formula: u64,
    pub fp_sub_energy_over_rand: f64,
    pub bsg_noisy_energy_over_rand: f64,
    pub bsg_core_precision: f64,
    pub bsg_core_recall: f64,
    pub o1_lookup_verified: bool,
    pub bsgs_steps: u64,
    pub bsgs_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub total_curves: usize,
    pub all_exact_identities_ok: bool,
    pub ap_doubling_max: f64,
    pub ap_energy_ratio_min: f64,
    pub ap_energy_ratio_max: f64,
    pub fp_sub_doubling_max: f64,
    pub fp_sub_energy_ratio_min: f64,
    pub fp_sub_energy_ratio_max: f64,
    pub bsg_noisy_energy_ratio_min: f64,
    pub bsg_core_precision_min: f64,
    pub bsg_core_recall_min: f64,
    pub all_collapse_verified: bool,
}

pub fn run_panel1(corpus: &[Curve], seeds: &SeedManifest) -> (Vec<Panel1Row>, Panel1Summary) {
    let mut rng_ctrl = SplitMix64::new(seeds.panel1_pos_ctrl);
    let mut rng_noise = SplitMix64::new(seeds.panel1_bsg_noise);
    let mut rows = Vec::new();
    let mut all_exact_ok = true;
    let mut all_collapse_ok = true;

    // 2 curves per bit length (idx 0 and 1) -> 14 curves across 12..18b
    for curve in corpus.iter().filter(|c| c.idx < 2) {
        let dlog_map = curve.build_dlog_map();
        let k = (curve.n as f64).cbrt().ceil() as usize;

        // 1. E(F_p) Arithmetic Progression B_AP = {[1]G..[K]G}
        let mut b_ap = Vec::with_capacity(k);
        let mut cur = curve.g;
        for _ in 1..=k {
            b_ap.push(cur);
            cur = curve.add(cur, curve.g);
        }
        let (ap_stats, parity_ok) = compute_ec_sumset_stats(curve, &b_ap, &dlog_map);
        let k64 = k as u64;
        let ap_energy_formula = (2 * k64 * k64 * k64 + k64) / 3;
        let ap_e_rand = exact_e_rand_odd(k, curve.n);
        let ap_exact_ok = parity_ok
            && ap_stats.sumset_size == 2 * k - 1
            && ap_stats.energy == ap_energy_formula
            && ap_stats.max_r_nonzero == k64;

        // 2. F_p Interval I = {1..K}
        let interval: Vec<u64> = (1..=k64).collect();
        let fp_int = compute_fp_add_stats(&interval, curve.p);
        let fp_int_exact_ok =
            fp_int.set_size == 2 * k - 1 && fp_int.energy == ap_energy_formula && fp_int.max_r == k64;

        // 3. F_p^* Multiplicative Subgroup H < F_p^* (|H| = d_lo)
        let h_sub = mult_subgroup(curve.p, curve.d_lo);
        let fp_sub = compute_fp_mul_stats(&h_sub, curve.p);
        let d64 = curve.d_lo;
        let fp_sub_formula = d64 * d64 * d64;
        let fp_sub_e_rand = exact_e_rand_even(h_sub.len(), curve.p - 1);
        let fp_sub_exact_ok = fp_sub.set_size == h_sub.len() && fp_sub.energy == fp_sub_formula;

        if !(ap_exact_ok && fp_int_exact_ok && fp_sub_exact_ok) {
            all_exact_ok = false;
        }

        // 4. BSG Noisy-AP Core Recovery: B_noisy = B_AP U (K/4 random points outside B_AP)
        let noise_k = (k / 4).max(3);
        let mut b_ap_set: HashSet<Point> = b_ap.iter().copied().collect();
        let mut b_noisy = b_ap.clone();
        let mut added_noise = 0usize;
        while added_noise < noise_k {
            let rk = (k as u64) + 5 + rng_noise.next_range(curve.n - (k as u64) - 10);
            let rpt = curve.scalar_mul(rk, curve.g);
            if b_ap_set.insert(rpt) {
                b_noisy.push(rpt);
                added_noise += 1;
            }
        }
        let b_ap_true: HashSet<Point> = b_ap.iter().copied().collect();
        // Compute exact pairwise sum multiplicities on B_noisy
        let mut noisy_counts: HashMap<Point, u64> = HashMap::new();
        for &p1 in &b_noisy {
            for &p2 in &b_noisy {
                *noisy_counts.entry(curve.add(p1, p2)).or_insert(0) += 1;
            }
        }
        let noisy_energy: u64 = noisy_counts.values().map(|&r| r * r).sum();
        let noisy_e_rand = exact_e_rand_odd(b_noisy.len(), curve.n);
        let pop_thresh = (k64 / 3).max(4);
        let popular_sums: HashSet<Point> = noisy_counts
            .iter()
            .filter(|&(&pt, &r)| pt != Point::Inf && r >= pop_thresh)
            .map(|(&pt, _)| pt)
            .collect();
        // Recover core elements with high popular-sum degree
        let mut tp = 0usize;
        let mut fp = 0usize;
        for &x in &b_noisy {
            let deg = b_noisy
                .iter()
                .filter(|&&y| popular_sums.contains(&curve.add(x, y)))
                .count();
            let pred_in_core = (deg as u64) >= pop_thresh;
            let is_true = b_ap_true.contains(&x);
            if pred_in_core && is_true {
                tp += 1;
            } else if pred_in_core && !is_true {
                fp += 1;
            }
        }
        let bsg_core_precision = if tp + fp > 0 {
            tp as f64 / (tp + fp) as f64
        } else {
            0.0
        };
        let bsg_core_recall = tp as f64 / k as f64;

        // 5. Verified O(1) sumset-lookup collapse (Q in B_AP + B_AP)
        let k1 = 1 + rng_ctrl.next_range(k64);
        let k2 = 1 + rng_ctrl.next_range(k64);
        let q_o1 = curve.scalar_mul(k1 + k2, curve.g);
        let mut sum_lookup: HashMap<Point, u64> = HashMap::with_capacity(2 * k);
        for (i, &p1) in b_ap.iter().enumerate() {
            for (j, &p2) in b_ap.iter().enumerate() {
                sum_lookup.entry(curve.add(p1, p2)).or_insert((i + j + 2) as u64);
            }
        }
        let o1_lookup_verified = sum_lookup
            .get(&q_o1)
            .is_some_and(|&k_rec| curve.scalar_mul(k_rec, curve.g) == q_o1);

        // 6. Verified O(sqrt(N)) BSGS using E(F_p) arithmetic progression of size M = ceil(sqrt(N))
        let m_bsgs = (curve.n as f64).sqrt().ceil() as u64;
        let target_k = 1 + rng_ctrl.next_range(curve.n - 1);
        let q_bsgs = curve.scalar_mul(target_k, curve.g);
        let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m_bsgs as usize + 1);
        let mut cur_b = Point::Inf;
        for j in 0..m_bsgs {
            baby.insert(cur_b, j);
            cur_b = curve.add(cur_b, curve.g);
        }
        let neg_m_g = curve.neg(cur_b); // - [M]G
        let mut giant = q_bsgs;
        let mut bsgs_steps = 0u64;
        let mut bsgs_k = None;
        for i in 0..=m_bsgs {
            bsgs_steps += 1;
            if let Some(&j) = baby.get(&giant) {
                bsgs_k = Some((i * m_bsgs + j) % curve.n);
                break;
            }
            giant = curve.add(giant, neg_m_g);
        }
        let bsgs_verified = bsgs_k.is_some_and(|kr| curve.scalar_mul(kr, curve.g) == q_bsgs);
        if !(o1_lookup_verified && bsgs_verified) {
            all_collapse_ok = false;
        }

        rows.push(Panel1Row {
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            k_ap: k,
            d_sub: curve.d_lo,
            ap_sumset: ap_stats.sumset_size,
            ap_doubling: ap_stats.doubling,
            ap_energy: ap_stats.energy,
            ap_energy_formula,
            ap_energy_over_rand: ap_stats.energy as f64 / ap_e_rand,
            ap_max_r: ap_stats.max_r_nonzero,
            fp_int_sumset: fp_int.set_size,
            fp_int_energy: fp_int.energy,
            fp_int_exact_ok,
            fp_sub_prodset: fp_sub.set_size,
            fp_sub_doubling: fp_sub.doubling,
            fp_sub_energy: fp_sub.energy,
            fp_sub_energy_formula: fp_sub_formula,
            fp_sub_energy_over_rand: fp_sub.energy as f64 / fp_sub_e_rand,
            bsg_noisy_energy_over_rand: noisy_energy as f64 / noisy_e_rand,
            bsg_core_precision,
            bsg_core_recall,
            o1_lookup_verified,
            bsgs_steps,
            bsgs_verified,
        });
    }

    let summary = Panel1Summary {
        total_curves: rows.len(),
        all_exact_identities_ok: all_exact_ok,
        ap_doubling_max: rows.iter().map(|r| r.ap_doubling).fold(0.0, f64::max),
        ap_energy_ratio_min: rows
            .iter()
            .map(|r| r.ap_energy_over_rand)
            .fold(f64::INFINITY, f64::min),
        ap_energy_ratio_max: rows
            .iter()
            .map(|r| r.ap_energy_over_rand)
            .fold(0.0, f64::max),
        fp_sub_doubling_max: rows.iter().map(|r| r.fp_sub_doubling).fold(0.0, f64::max),
        fp_sub_energy_ratio_min: rows
            .iter()
            .map(|r| r.fp_sub_energy_over_rand)
            .fold(f64::INFINITY, f64::min),
        fp_sub_energy_ratio_max: rows
            .iter()
            .map(|r| r.fp_sub_energy_over_rand)
            .fold(0.0, f64::max),
        bsg_noisy_energy_ratio_min: rows
            .iter()
            .map(|r| r.bsg_noisy_energy_over_rand)
            .fold(f64::INFINITY, f64::min),
        bsg_core_precision_min: rows
            .iter()
            .map(|r| r.bsg_core_precision)
            .fold(f64::INFINITY, f64::min),
        bsg_core_recall_min: rows
            .iter()
            .map(|r| r.bsg_core_recall)
            .fold(f64::INFINITY, f64::min),
        all_collapse_verified: all_collapse_ok,
    };

    (rows, summary)
}

// ============================================================================
// 7. Panel 2: Bidirectional Elliptic Sum-Product Decoupling (42 Curves, 12..18b)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Dir1FamilyAgg {
    pub regime: String,
    pub family: String,
    pub curves: usize,
    pub mean_k: f64,
    pub mean_doubling: f64,
    pub mean_sumset_ratio: f64,
    pub mean_e_over_erand: f64,
    pub mean_e_over_brand: f64,
    pub z_e_over_erand: f64,
    pub z_sumset_ratio: f64,
    pub mean_max_r_nonzero: f64,
    pub rand_mean_max_r_nonzero: f64,
    pub mean_threefold_cov: f64,
    pub mean_threefold_ratio: f64,
    pub sym_mean_sumset_ratio: f64,
    pub sym_mean_e_nonzero_ratio: f64,
    pub sym_mean_max_r_nonzero: f64,
    pub sym_rand_mean_max_r_nonzero: f64,
}

#[derive(Clone, Debug)]
pub struct Dir1ByBitsRow {
    pub bits: u32,
    pub regime: String,
    pub family: String,
    pub mean_k: f64,
    pub mean_doubling: f64,
    pub mean_e_over_erand: f64,
    pub mean_sumset_ratio: f64,
    pub mean_max_r_nonzero: f64,
    pub mean_threefold_cov: f64,
}

#[derive(Clone, Debug)]
pub struct Dir2Agg {
    pub regime: String,
    pub curves: usize,
    pub mean_k: f64,
    pub ec_ap_mean_doubling: f64,
    pub ec_ap_mean_e_over_rand: f64,
    pub fp_add_mean_doubling: f64,
    pub fp_add_sumset_ratio: f64,
    pub fp_add_e_over_erand: f64,
    pub fp_add_z: f64,
    pub fp_mul_mean_doubling: f64,
    pub fp_mul_prodset_ratio: f64,
    pub fp_mul_e_over_erand: f64,
    pub fp_mul_z: f64,
}

#[derive(Clone, Debug)]
pub struct Dir2ByBitsRow {
    pub bits: u32,
    pub regime: String,
    pub mean_k: f64,
    pub ec_ap_doubling: f64,
    pub fp_add_doubling: f64,
    pub fp_add_e_over_erand: f64,
    pub fp_mul_doubling: f64,
    pub fp_mul_e_over_erand: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub total_curves: usize,
    pub total_ec_parity_checks: usize,
    pub total_ec_parity_passed: usize,
    pub dir1_agg: Vec<Dir1FamilyAgg>,
    pub dir1_by_bits: Vec<Dir1ByBitsRow>,
    pub dir2_agg: Vec<Dir2Agg>,
    pub dir2_by_bits: Vec<Dir2ByBitsRow>,
    pub dir1_max_abs_z_energy: f64,
    pub dir1_max_abs_z_sumset: f64,
    pub dir2_max_abs_z: f64,
}

fn mean_and_z_against_one(vals: &[f64]) -> (f64, f64) {
    let n = vals.len() as f64;
    let m = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|&v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0).max(1.0);
    let se = (var / n).sqrt();
    let z = if se > 1e-12 { (m - 1.0) / se } else { 0.0 };
    (m, z)
}

pub fn run_panel2(corpus: &[Curve], seeds: &SeedManifest) -> Panel2Result {
    let mut rng_ap = SplitMix64::new(seeds.panel2_ap_stride);
    let mut rng_quad = SplitMix64::new(seeds.panel2_quad_shift);
    let mut rng_rand = SplitMix64::new(seeds.panel2_rand_null);
    let mut rng_fp_rand = SplitMix64::new(seeds.panel2_fp_rand_null);

    let families = ["fb_interval", "fb_ap", "fb_mult_subgroup", "fb_quad"];
    let regimes = [("n_pow_1_3", false), ("n_pow_0_38", true)];
    let rand_draws = 8usize;

    let mut total_parity_checks = 0usize;
    let mut total_parity_passed = 0usize;

    #[derive(Default)]
    struct Acc1 {
        k: Vec<f64>,
        doub: Vec<f64>,
        sum_ratio: Vec<f64>,
        e_over_erand: Vec<f64>,
        e_over_brand: Vec<f64>,
        max_r: Vec<f64>,
        rand_max_r: Vec<f64>,
        cov3: Vec<f64>,
        cov3_ratio: Vec<f64>,
        sym_sum_ratio: Vec<f64>,
        sym_e_nz_ratio: Vec<f64>,
        sym_max_r: Vec<f64>,
        sym_rand_max_r: Vec<f64>,
    }

    #[derive(Default)]
    struct Acc2 {
        k: Vec<f64>,
        ec_doub: Vec<f64>,
        ec_e_ratio: Vec<f64>,
        add_doub: Vec<f64>,
        add_ratio: Vec<f64>,
        add_e_ratio: Vec<f64>,
        mul_doub: Vec<f64>,
        mul_ratio: Vec<f64>,
        mul_e_ratio: Vec<f64>,
    }

    let mut acc1_all: BTreeMap<(String, String), Acc1> = BTreeMap::new();
    let mut acc1_bits: BTreeMap<(u32, String, String), Acc1> = BTreeMap::new();
    let mut acc2_all: BTreeMap<String, Acc2> = BTreeMap::new();
    let mut acc2_bits: BTreeMap<(u32, String), Acc2> = BTreeMap::new();

    for curve in corpus {
        let dlog_map = curve.build_dlog_map();
        // Collect all canonical x-coordinates on E(F_p) via dlog_map for fast random subset sampling
        let mut all_canon_dlogs: Vec<u64> = Vec::with_capacity((curve.n as usize - 1) / 2);
        for (&pt, &dl) in &dlog_map {
            if let Point::Affine(_, y) = pt {
                if y <= (curve.p - 1) / 2 && y != 0 {
                    all_canon_dlogs.push(dl);
                }
            }
        }
        all_canon_dlogs.sort_unstable();

        for &(reg_name, is_hi) in &regimes {
            let d = if is_hi { curve.d_hi } else { curve.d_lo };
            let fb_sub = build_fb_mult_subgroup(curve, d);
            let k = fb_sub.len();
            let fb_int = build_fb_interval(curve, k);
            let fb_ap = build_fb_ap(curve, k, &mut rng_ap);
            let fb_quad = build_fb_quad(curve, k, &mut rng_quad);

            let e_rand_analytic = exact_e_rand_odd(k, curve.n);

            // 8 matched random draws (canonical B^+ AND symmetric B_sym)
            let mut r_sumset = 0.0;
            let mut r_energy = 0.0;
            let mut r_max_r = 0.0;
            let mut r_cov3 = 0.0;
            let mut r_sym_sumset = 0.0;
            let mut r_sym_e_nz = 0.0;
            let mut r_sym_max_r = 0.0;

            for _ in 0..rand_draws {
                let mut picked = Vec::with_capacity(k);
                let mut used = HashSet::with_capacity(k * 2);
                while picked.len() < k {
                    let idx = rng_rand.next_range(all_canon_dlogs.len() as u64) as usize;
                    if used.insert(idx) {
                        picked.push(all_canon_dlogs[idx]);
                    }
                }
                let st = compute_dlog_sumset_stats(&picked, curve.n);
                r_sumset += st.sumset_size as f64;
                r_energy += st.energy as f64;
                r_max_r += st.max_r_nonzero as f64;
                r_cov3 += st.threefold_size as f64;

                let mut picked_sym = Vec::with_capacity(2 * k);
                for &dl in &picked {
                    picked_sym.push(dl);
                    picked_sym.push(curve.n - dl);
                }
                let st_sym = compute_dlog_sumset_stats(&picked_sym, curve.n);
                r_sym_sumset += st_sym.sumset_size as f64;
                r_sym_e_nz += st_sym.energy_nonzero as f64;
                r_sym_max_r += st_sym.max_r_nonzero as f64;
            }
            let rd = rand_draws as f64;
            r_sumset /= rd;
            r_energy /= rd;
            r_max_r /= rd;
            r_cov3 /= rd;
            r_sym_sumset /= rd;
            r_sym_e_nz /= rd;
            r_sym_max_r /= rd;

            let fbs: [(&str, &[Point]); 4] = [
                ("fb_interval", &fb_int),
                ("fb_ap", &fb_ap),
                ("fb_mult_subgroup", &fb_sub),
                ("fb_quad", &fb_quad),
            ];
            for &(fname, pts) in &fbs {
                let (st, ok) = compute_ec_sumset_stats(curve, pts, &dlog_map);
                total_parity_checks += 1;
                if ok {
                    total_parity_passed += 1;
                }
                let pts_sym = symmetrize(curve, pts);
                let sym_dlogs: Vec<u64> = pts_sym.iter().map(|pt| dlog_map[pt]).collect();
                let st_sym = compute_dlog_sumset_stats(&sym_dlogs, curve.n);
                assert_eq!(st_sym.r_zero, (2 * k) as u64);

                let push_acc = |a: &mut Acc1| {
                    a.k.push(k as f64);
                    a.doub.push(st.doubling);
                    a.sum_ratio.push(st.sumset_size as f64 / r_sumset);
                    a.e_over_erand.push(st.energy as f64 / e_rand_analytic);
                    a.e_over_brand.push(st.energy as f64 / r_energy);
                    a.max_r.push(st.max_r_nonzero as f64);
                    a.rand_max_r.push(r_max_r);
                    a.cov3.push(st.threefold_size as f64 / curve.n as f64);
                    a.cov3_ratio.push(st.threefold_size as f64 / r_cov3);
                    a.sym_sum_ratio.push(st_sym.sumset_size as f64 / r_sym_sumset);
                    a.sym_e_nz_ratio
                        .push(st_sym.energy_nonzero as f64 / r_sym_e_nz);
                    a.sym_max_r.push(st_sym.max_r_nonzero as f64);
                    a.sym_rand_max_r.push(r_sym_max_r);
                };
                push_acc(
                    acc1_all
                        .entry((reg_name.to_string(), fname.to_string()))
                        .or_default(),
                );
                push_acc(
                    acc1_bits
                        .entry((curve.bits, reg_name.to_string(), fname.to_string()))
                        .or_default(),
                );
            }

            // Direction 2: B_AP = {[1]G..[K]G} -> X = x(B_AP) subset F_p
            let mut b_ap_pts = Vec::with_capacity(k);
            let mut xs = Vec::with_capacity(k);
            let mut cur = curve.g;
            for _ in 1..=k {
                b_ap_pts.push(cur);
                if let Point::Affine(x, _) = cur {
                    xs.push(x);
                }
                cur = curve.add(cur, curve.g);
            }
            let (ap_ec_st, ok2) = compute_ec_sumset_stats(curve, &b_ap_pts, &dlog_map);
            total_parity_checks += 1;
            if ok2 {
                total_parity_passed += 1;
            }
            let fp_add = compute_fp_add_stats(&xs, curve.p);
            let fp_mul = compute_fp_mul_stats(&xs, curve.p);
            let e_add_rand = exact_e_rand_odd(xs.len(), curve.p);
            let e_mul_rand = exact_e_rand_even(fp_mul.size, curve.p - 1);

            // 8 matched random F_p^* subsets for sumset/prodset ratios
            let mut r_fp_add_sz = 0.0;
            let mut r_fp_mul_sz = 0.0;
            for _ in 0..rand_draws {
                let mut rx = Vec::with_capacity(k);
                let mut used = HashSet::with_capacity(k * 2);
                while rx.len() < k {
                    let v = 1 + rng_fp_rand.next_range(curve.p - 1);
                    if used.insert(v) {
                        rx.push(v);
                    }
                }
                r_fp_add_sz += compute_fp_add_stats(&rx, curve.p).set_size as f64;
                r_fp_mul_sz += compute_fp_mul_stats(&rx, curve.p).set_size as f64;
            }
            r_fp_add_sz /= rd;
            r_fp_mul_sz /= rd;

            let push_acc2 = |a: &mut Acc2| {
                a.k.push(k as f64);
                a.ec_doub.push(ap_ec_st.doubling);
                a.ec_e_ratio.push(ap_ec_st.energy as f64 / e_rand_analytic);
                a.add_doub.push(fp_add.doubling);
                a.add_ratio.push(fp_add.set_size as f64 / r_fp_add_sz);
                a.add_e_ratio.push(fp_add.energy as f64 / e_add_rand);
                a.mul_doub.push(fp_mul.doubling);
                a.mul_ratio.push(fp_mul.set_size as f64 / r_fp_mul_sz);
                a.mul_e_ratio.push(fp_mul.energy as f64 / e_mul_rand);
            };
            push_acc2(acc2_all.entry(reg_name.to_string()).or_default());
            push_acc2(
                acc2_bits
                    .entry((curve.bits, reg_name.to_string()))
                    .or_default(),
            );
        }
    }

    let mean_of = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
    let mut dir1_agg = Vec::new();
    let mut dir1_max_abs_z_energy = 0.0f64;
    let mut dir1_max_abs_z_sumset = 0.0f64;

    for &(reg_name, _) in &regimes {
        for &fname in &families {
            let a = &acc1_all[&(reg_name.to_string(), fname.to_string())];
            let (m_e, z_e) = mean_and_z_against_one(&a.e_over_erand);
            let (m_s, z_s) = mean_and_z_against_one(&a.sum_ratio);
            dir1_max_abs_z_energy = dir1_max_abs_z_energy.max(z_e.abs());
            dir1_max_abs_z_sumset = dir1_max_abs_z_sumset.max(z_s.abs());
            dir1_agg.push(Dir1FamilyAgg {
                regime: reg_name.to_string(),
                family: fname.to_string(),
                curves: a.k.len(),
                mean_k: mean_of(&a.k),
                mean_doubling: mean_of(&a.doub),
                mean_sumset_ratio: m_s,
                mean_e_over_erand: m_e,
                mean_e_over_brand: mean_of(&a.e_over_brand),
                z_e_over_erand: z_e,
                z_sumset_ratio: z_s,
                mean_max_r_nonzero: mean_of(&a.max_r),
                rand_mean_max_r_nonzero: mean_of(&a.rand_max_r),
                mean_threefold_cov: mean_of(&a.cov3),
                mean_threefold_ratio: mean_of(&a.cov3_ratio),
                sym_mean_sumset_ratio: mean_of(&a.sym_sum_ratio),
                sym_mean_e_nonzero_ratio: mean_of(&a.sym_e_nz_ratio),
                sym_mean_max_r_nonzero: mean_of(&a.sym_max_r),
                sym_rand_mean_max_r_nonzero: mean_of(&a.sym_rand_max_r),
            });
        }
    }

    let mut dir1_by_bits = Vec::new();
    for ((bits, reg, fam), a) in &acc1_bits {
        dir1_by_bits.push(Dir1ByBitsRow {
            bits: *bits,
            regime: reg.clone(),
            family: fam.clone(),
            mean_k: mean_of(&a.k),
            mean_doubling: mean_of(&a.doub),
            mean_e_over_erand: mean_of(&a.e_over_erand),
            mean_sumset_ratio: mean_of(&a.sum_ratio),
            mean_max_r_nonzero: mean_of(&a.max_r),
            mean_threefold_cov: mean_of(&a.cov3),
        });
    }

    let mut dir2_agg = Vec::new();
    let mut dir2_max_abs_z = 0.0f64;
    for &(reg_name, _) in &regimes {
        let a = &acc2_all[reg_name];
        let (m_add_e, z_add) = mean_and_z_against_one(&a.add_e_ratio);
        let (m_mul_e, z_mul) = mean_and_z_against_one(&a.mul_e_ratio);
        dir2_max_abs_z = dir2_max_abs_z.max(z_add.abs()).max(z_mul.abs());
        dir2_agg.push(Dir2Agg {
            regime: reg_name.to_string(),
            curves: a.k.len(),
            mean_k: mean_of(&a.k),
            ec_ap_mean_doubling: mean_of(&a.ec_doub),
            ec_ap_mean_e_over_rand: mean_of(&a.ec_e_ratio),
            fp_add_mean_doubling: mean_of(&a.add_doub),
            fp_add_sumset_ratio: mean_of(&a.add_ratio),
            fp_add_e_over_erand: m_add_e,
            fp_add_z: z_add,
            fp_mul_mean_doubling: mean_of(&a.mul_doub),
            fp_mul_prodset_ratio: mean_of(&a.mul_ratio),
            fp_mul_e_over_erand: m_mul_e,
            fp_mul_z: z_mul,
        });
    }

    let mut dir2_by_bits = Vec::new();
    for ((bits, reg), a) in &acc2_bits {
        dir2_by_bits.push(Dir2ByBitsRow {
            bits: *bits,
            regime: reg.clone(),
            mean_k: mean_of(&a.k),
            ec_ap_doubling: mean_of(&a.ec_doub),
            fp_add_doubling: mean_of(&a.add_doub),
            fp_add_e_over_erand: mean_of(&a.add_e_ratio),
            fp_mul_doubling: mean_of(&a.mul_doub),
            fp_mul_e_over_erand: mean_of(&a.mul_e_ratio),
        });
    }

    Panel2Result {
        total_curves: corpus.len(),
        total_ec_parity_checks: total_parity_checks,
        total_ec_parity_passed: total_parity_passed,
        dir1_agg,
        dir1_by_bits,
        dir2_agg,
        dir2_by_bits,
        dir1_max_abs_z_energy,
        dir1_max_abs_z_sumset,
        dir2_max_abs_z,
    }
}

// ============================================================================
// 8. Panel 3: Cold <-1>-Rho (W=16) vs Live m=2 Semaev S_3 IC (2-Core + Wiedemann)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveMetrics {
    pub solver: String,
    pub verified: bool,
    pub group_ops: u64,
    pub fmul: u64,
    pub wall_ns: u64,
    pub trials: u64,
    pub relations: u64,
    pub s3_checks_passed: u64,
    pub core_rows: usize,
    pub core_cols: usize,
    pub restarts: u64,
}

/// Cold <-1>-rho (W=16) with canonical negation map (y <= (p-1)/2) and 2-cycle escape.
pub fn solve_neg_rho_w16(curve: &Curve, q: Point, rng: &mut SplitMix64) -> SolveMetrics {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let w = 16usize;
    let mut restarts = 0u64;

    loop {
        let mut step_pts = Vec::with_capacity(w);
        let mut step_a = Vec::with_capacity(w);
        let mut step_b = Vec::with_capacity(w);
        for _ in 0..w {
            let a = 1 + rng.next_range(curve.n - 1);
            let b = 1 + rng.next_range(curve.n - 1);
            let pt = curve.add_counted(
                curve.scalar_mul(a, curve.g),
                curve.scalar_mul(b, q),
                &mut ops,
            );
            step_pts.push(pt);
            step_a.push(a);
            step_b.push(b);
        }

        let part = |pt: Point| -> usize {
            match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => ((x.wrapping_mul(0x9e37_79b9)) >> 16) as usize % w,
            }
        };

        let step = |pt: Point, a: u64, b: u64, ops: &mut OpCounter| -> (Point, u64, u64) {
            let mut j = part(pt);
            let raw = curve.add_counted(pt, step_pts[j], ops);
            let (mut can, mut flipped) = curve.canonical(raw);
            // Escape fruitless 2-cycle: if can flipped AND part(can) == j, use (j+1) mod w
            if flipped && part(can) == j {
                j = (j + 1) % w;
                let raw2 = curve.add_counted(pt, step_pts[j], ops);
                let (can2, fl2) = curve.canonical(raw2);
                can = can2;
                flipped = fl2;
            }
            let mut na = add_mod(a, step_a[j], curve.n);
            let mut nb = add_mod(b, step_b[j], curve.n);
            if flipped {
                na = if na == 0 { 0 } else { curve.n - na };
                nb = if nb == 0 { 0 } else { curve.n - nb };
            }
            (can, na, nb)
        };

        let a0 = 1 + rng.next_range(curve.n - 1);
        let b0 = 1 + rng.next_range(curve.n - 1);
        let p0 = curve.add_counted(
            curve.scalar_mul(a0, curve.g),
            curve.scalar_mul(b0, q),
            &mut ops,
        );
        let (mut tort_p, fl0) = curve.canonical(p0);
        let mut tort_a = if fl0 && a0 != 0 { curve.n - a0 } else { a0 };
        let mut tort_b = if fl0 && b0 != 0 { curve.n - b0 } else { b0 };

        // Brent cycle detection
        let (mut hare_p, mut hare_a, mut hare_b) = step(tort_p, tort_a, tort_b, &mut ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 8 * (curve.n as f64).sqrt().ceil() as u64 + 256;
        let mut steps = 0u64;

        while tort_p != hare_p && steps < max_steps {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power *= 2;
                lam = 0;
            }
            let next = step(hare_p, hare_a, hare_b, &mut ops);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            steps += 1;
        }

        if tort_p == hare_p {
            // Either [tort_a]G + [tort_b]Q == [hare_a]G + [hare_b]Q (same sign)
            // Note canonical points are equal so the equation holds with + sign!
            let db = sub_mod(hare_b, tort_b, curve.n);
            if db != 0 {
                let da = sub_mod(tort_a, hare_a, curve.n);
                if let Some(inv_db) = inv_mod(db, curve.n) {
                    let k_rec = mul_mod(da, inv_db, curve.n);
                    if curve.scalar_mul(k_rec, curve.g) == q {
                        return SolveMetrics {
                            solver: "neg_rho_w16".to_string(),
                            verified: true,
                            group_ops: ops.group_ops,
                            fmul: ops.fmul,
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            trials: steps,
                            relations: 1,
                            s3_checks_passed: 0,
                            core_rows: 0,
                            core_cols: 0,
                            restarts,
                        };
                    }
                }
            }
        }
        restarts += 1;
        if restarts > 20 {
            panic!("neg_rho_w16 failed to converge within 20 restarts");
        }
    }
}

/// Sparse 2-weight relation: c1 * x_{i1} + c2 * x_{i2} == a + b * k* (mod N).
#[derive(Clone, Debug)]
pub struct SparseRel {
    pub cols: Vec<(usize, u64)>, // sorted by col index, values in 1..N
    pub a: u64,
    pub b: u64,
}

/// Exact 2-core pruning: iteratively drop any column of degree <= 1 and its incident row.
pub fn prune_two_core(rels: &[SparseRel], num_cols: usize) -> (Vec<SparseRel>, usize) {
    let m = rels.len();
    let mut row_alive = vec![true; m];
    let mut col_deg = vec![0usize; num_cols];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); num_cols];
    for (r_idx, rel) in rels.iter().enumerate() {
        for &(c, _) in &rel.cols {
            col_deg[c] += 1;
            col_rows[c].push(r_idx);
        }
    }
    let mut queue: Vec<usize> = (0..num_cols).filter(|&c| col_deg[c] == 1).collect();
    while let Some(c) = queue.pop() {
        if col_deg[c] != 1 {
            continue;
        }
        if let Some(&r_idx) = col_rows[c].iter().find(|&&ri| row_alive[ri]) {
            row_alive[r_idx] = false;
            for &(cc, _) in &rels[r_idx].cols {
                col_deg[cc] = col_deg[cc].saturating_sub(1);
                if col_deg[cc] == 1 {
                    queue.push(cc);
                }
            }
        }
    }
    // Remap surviving columns tightly to 0..new_cols
    let mut col_remap = vec![usize::MAX; num_cols];
    let mut next_col = 0usize;
    let mut out = Vec::new();
    for (r_idx, rel) in rels.iter().enumerate() {
        if !row_alive[r_idx] {
            continue;
        }
        let mut new_cols = Vec::with_capacity(rel.cols.len());
        for &(c, coeff) in &rel.cols {
            if col_remap[c] == usize::MAX {
                col_remap[c] = next_col;
                next_col += 1;
            }
            new_cols.push((col_remap[c], coeff));
        }
        out.push(SparseRel {
            cols: new_cols,
            a: rel.a,
            b: rel.b,
        });
    }
    (out, next_col)
}

/// Berlekamp-Massey over F_N (prime N). Returns connection polynomial C(x) = sum_{i=0}^L c_i x^i
/// with c_0 = 1 such that sum_{i=0}^L c_i s_{k - i} = 0 for all k >= L.
pub fn berlekamp_massey_mod(seq: &[u64], n: u64, ops: &mut OpCounter) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for (k, &sk) in seq.iter().enumerate() {
        let mut d = sk % n;
        for i in 1..=l {
            d = add_mod(d, mul_mod_counted(c[i], seq[k - i], n, ops), n);
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let inv_bb = inv_mod_counted(bb, n, ops).expect("bb != 0 mod prime N");
            let coef = mul_mod_counted(d, inv_bb, n, ops);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                let term = mul_mod_counted(coef, bi, n, ops);
                c[i + m] = sub_mod(c[i + m], term, n);
            }
            if 2 * l <= k {
                l = k + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.resize(l + 1, 0);
    c
}

/// Sparse Wiedemann left-kernel solver mod prime N for M (m rows x c cols, m > c):
/// Uses implicit sparse operator A = M D M^T (never materialized densely) to find nonzero w
/// with M^T w == 0 mod N.
pub fn sparse_wiedemann_left_kernel(
    rels: &[SparseRel],
    num_cols: usize,
    n: u64,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let m = rels.len();
    assert!(m > num_cols && num_cols > 0);
    // Cap active rows to num_cols + 6 (taking the most recent rows if larger) so
    // dim ker(M^T) >= min(m - num_cols, 6) and every attempt samples a fresh random kernel vector.
    let m_sub = m.min(num_cols + 6);
    let offset = m - m_sub;
    let sub = &rels[offset..];

    for _attempt in 0..16 {
        let diag: Vec<u64> = (0..num_cols).map(|_| 1 + rng.next_range(n - 1)).collect();
        let u: Vec<u64> = (0..m_sub).map(|_| 1 + rng.next_range(n - 1)).collect();
        let v0: Vec<u64> = (0..m_sub).map(|_| 1 + rng.next_range(n - 1)).collect();

        let apply_a = |v: &[u64], ops: &mut OpCounter| -> Vec<u64> {
            // y = M^T v (length num_cols)
            let mut y = vec![0u64; num_cols];
            for (r, rel) in sub.iter().enumerate() {
                let vr = v[r];
                if vr == 0 {
                    continue;
                }
                for &(c, coeff) in &rel.cols {
                    let prod = mul_mod_counted(coeff, vr, n, ops);
                    y[c] = add_mod(y[c], prod, n);
                }
            }
            // y = D y
            for c in 0..num_cols {
                y[c] = mul_mod_counted(y[c], diag[c], n, ops);
            }
            // out = M y (length m_sub)
            let mut out = vec![0u64; m_sub];
            for (r, rel) in sub.iter().enumerate() {
                let mut acc = 0u64;
                for &(c, coeff) in &rel.cols {
                    let prod = mul_mod_counted(coeff, y[c], n, ops);
                    acc = add_mod(acc, prod, n);
                }
                out[r] = acc;
            }
            out
        };

        // Generate Krylov scalar sequence s_t = u^T A^t v0 for t = 0..2*m_sub
        let seq_len = 2 * m_sub;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = v0.clone();
        for _ in 0..seq_len {
            let mut dot = 0u64;
            for i in 0..m_sub {
                dot = add_mod(dot, mul_mod_counted(u[i], cur[i], n, ops), n);
            }
            seq.push(dot);
            cur = apply_a(&cur, ops);
        }

        // Berlekamp-Massey returns C(x) = sum_{i=0}^L c_i x^i; reciprocal polynomial
        // P(x) = x^L C(1/x) = sum_{j=0}^L c_{L-j} x^j satisfies P(A) v0 = 0.
        let c_poly = berlekamp_massey_mod(&seq, n, ops);
        let deg = c_poly.len() - 1;
        let mut p_poly = vec![0u64; deg + 1];
        for j in 0..=deg {
            p_poly[j] = c_poly[deg - j];
        }
        let mut z_pow = 0usize;
        while z_pow <= deg && p_poly[z_pow] == 0 {
            z_pow += 1;
        }
        if z_pow == 0 || z_pow > deg {
            continue;
        }
        // Q(x) = P(x) / x^{z_pow} has Q(0) != 0; compute w0 = Q(A) v0
        let mut w = vec![0u64; m_sub];
        let mut av = v0.clone();
        for &coeff in &p_poly[z_pow..] {
            if coeff != 0 {
                for i in 0..m_sub {
                    w[i] = add_mod(w[i], mul_mod_counted(coeff, av[i], n, ops), n);
                }
            }
            av = apply_a(&av, ops);
        }
        let mut cand = w;
        for _ in 0..z_pow {
            let next_w = apply_a(&cand, ops);
            if next_w.iter().all(|&x| x == 0) {
                break;
            }
            cand = next_w;
        }
        if cand.iter().all(|&x| x == 0) {
            continue;
        }
        // Verify exact left kernel M_sub^T cand == 0 mod N
        let mut mt_w = vec![0u64; num_cols];
        for (r, rel) in sub.iter().enumerate() {
            let wr = cand[r];
            if wr == 0 {
                continue;
            }
            for &(c, coeff) in &rel.cols {
                mt_w[c] = add_mod(mt_w[c], mul_mod_counted(coeff, wr, n, ops), n);
            }
        }
        if mt_w.iter().all(|&x| x == 0) {
            let mut full = vec![0u64; m];
            full[offset..].copy_from_slice(&cand);
            return Some(full);
        }
    }
    None
}

/// Live cold m=2 Semaev S_3 / relation-harvest index calculus (2-core + sparse Wiedemann mod N).
pub fn solve_m2_ic(
    curve: &Curve,
    q: Point,
    fb_name: &str,
    fb: &[Point],
    rng_harvest: &mut SplitMix64,
    rng_wied: &mut SplitMix64,
) -> SolveMetrics {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let k = fb.len();
    let n = curve.n;

    // 1. Build pairwise sum table for B_sym = +-B keyed by canonical x-coordinate.
    // Entry stores (i, s1_pos, j, s2_pos) where (s1 P_i + s2 P_j) has canonical form (x, y_can).
    let mut table: HashMap<u64, (usize, bool, usize, bool)> = HashMap::with_capacity(2 * k * k);
    for i in 0..k {
        let pi = fb[i];
        // 2 * P_i
        let dbl = curve.add_counted(pi, pi, &mut ops);
        if let (Point::Affine(x, _), flipped) = curve.canonical(dbl) {
            // If flipped: -(2 P_i) = canonical point -> s1 = !flipped, s2 = !flipped
            table.entry(x).or_insert((i, !flipped, i, !flipped));
        }
        for (j, &pj) in fb.iter().enumerate().skip(i + 1) {
            // P_i + P_j
            let s_plus = curve.add_counted(pi, pj, &mut ops);
            if let (Point::Affine(x, _), flipped) = curve.canonical(s_plus) {
                table.entry(x).or_insert((i, !flipped, j, !flipped));
            }
            // P_i - P_j
            let s_minus = curve.add_counted(pi, curve.neg(pj), &mut ops);
            if let (Point::Affine(x, _), flipped) = curve.canonical(s_minus) {
                table.entry(x).or_insert((i, !flipped, j, flipped));
            }
        }
    }

    // 2. Cold relation harvest: 16-step random walk R = [a]G + [b]Q (1 group op per trial)
    let mut rels: Vec<SparseRel> = Vec::new();
    let mut seen_exact: HashSet<(usize, usize, bool, bool, u64, u64)> = HashSet::new();
    let mut trials = 0u64;
    let mut s3_checks_passed = 0u64;
    let mut restarts = 0u64;

    let mut cur_a = 1 + rng_harvest.next_range(n - 1);
    let mut cur_b = 1 + rng_harvest.next_range(n - 1);
    let mut cur_r = curve.add_counted(
        curve.scalar_mul(cur_a, curve.g),
        curve.scalar_mul(cur_b, q),
        &mut ops,
    );
    let mut walk_a = Vec::with_capacity(16);
    let mut walk_b = Vec::with_capacity(16);
    let mut walk_pt = Vec::with_capacity(16);
    for _ in 0..16 {
        let sa = 1 + rng_harvest.next_range(n - 1);
        let sb = 1 + rng_harvest.next_range(n - 1);
        let sp = curve.add_counted(
            curve.scalar_mul(sa, curve.g),
            curve.scalar_mul(sb, q),
            &mut ops,
        );
        walk_a.push(sa);
        walk_b.push(sb);
        walk_pt.push(sp);
    }

    let min_excess = 4usize;
    let mut last_core_check = 0usize;

    loop {
        trials += 1;
        assert!(
            trials <= 16 * n + 4096,
            "solve_m2_ic ({fb_name}) exceeded safety trial cap on p={} k={} rels={}",
            curve.p,
            k,
            rels.len()
        );
        let step_idx = (rng_harvest.next_u64() & 15) as usize;
        cur_r = curve.add_counted(cur_r, walk_pt[step_idx], &mut ops);
        cur_a = add_mod(cur_a, walk_a[step_idx], n);
        cur_b = add_mod(cur_b, walk_b[step_idx], n);

        if let (Point::Affine(xr, _), r_flipped) = curve.canonical(cur_r) {
            if let Some(&(i, s1, j, s2)) = table.get(&xr) {
                // Verify exact Semaev S_3(x(P_i), x(P_j), x(R)) == 0 mod p!
                let (Point::Affine(xi, _), Point::Affine(xj, _)) = (fb[i], fb[j]) else {
                    continue;
                };
                let s3_val = curve.semaev_s3_counted(xi, xj, xr, &mut ops);
                assert_eq!(s3_val, 0, "harvested m=2 relation failed S_3 == 0 mod p");
                s3_checks_passed += 1;

                let rhs_a = if r_flipped && cur_a != 0 {
                    n - cur_a
                } else {
                    cur_a
                };
                let rhs_b = if r_flipped && cur_b != 0 {
                    n - cur_b
                } else {
                    cur_b
                };

                if !seen_exact.insert((i, j, s1, s2, rhs_a, rhs_b)) {
                    continue;
                }

                let c1 = if s1 { 1 } else { n - 1 };
                let c2 = if s2 { 1 } else { n - 1 };
                let cols = if i == j {
                    let sum_c = add_mod(c1, c2, n);
                    if sum_c == 0 {
                        continue;
                    }
                    vec![(i, sum_c)]
                } else {
                    vec![(i, c1), (j, c2)]
                };
                rels.push(SparseRel {
                    cols,
                    a: rhs_a,
                    b: rhs_b,
                });

                // Check 2-core once we have enough relations
                if rels.len() >= k / 2 + 4 && rels.len() >= last_core_check + 2 {
                    last_core_check = rels.len();
                    let (core_rels, core_cols) = prune_two_core(&rels, k);
                    if core_cols >= 2 && core_rels.len() >= core_cols + min_excess {
                        for _ in 0..3 {
                            if let Some(w) = sparse_wiedemann_left_kernel(
                                &core_rels,
                                core_cols,
                                n,
                                rng_wied,
                                &mut ops,
                            ) {
                                let mut sum_a = 0u64;
                                let mut sum_b = 0u64;
                                for (r_idx, &wr) in w.iter().enumerate() {
                                    if wr != 0 {
                                        sum_a = add_mod(
                                            sum_a,
                                            mul_mod_counted(wr, core_rels[r_idx].a, n, &mut ops),
                                            n,
                                        );
                                        sum_b = add_mod(
                                            sum_b,
                                            mul_mod_counted(wr, core_rels[r_idx].b, n, &mut ops),
                                            n,
                                        );
                                    }
                                }
                                if sum_b != 0 {
                                    let inv_b = inv_mod(sum_b, n).expect("sum_b != 0");
                                    let neg_a = if sum_a == 0 { 0 } else { n - sum_a };
                                    let k_rec = mul_mod(neg_a, inv_b, n);
                                    if curve.scalar_mul(k_rec, curve.g) == q {
                                        return SolveMetrics {
                                            solver: fb_name.to_string(),
                                            verified: true,
                                            group_ops: ops.group_ops,
                                            fmul: ops.fmul,
                                            wall_ns: t0.elapsed().as_nanos() as u64,
                                            trials,
                                            relations: rels.len() as u64,
                                            s3_checks_passed,
                                            core_rows: core_rels.len(),
                                            core_cols,
                                            restarts,
                                        };
                                    }
                                }
                            }
                            restarts += 1;
                        }
                    }
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct Panel3ByBitsRow {
    pub bits: u32,
    pub mean_n: f64,
    pub mean_k: f64,
    pub solver: String,
    pub curves: usize,
    pub verified: usize,
    pub mean_group_ops: f64,
    pub mean_fmul: f64,
    pub mean_wall_ns: f64,
    pub mean_yield: f64,
    pub mean_relations: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Summary {
    pub total_curves: usize,
    pub total_solves: usize,
    pub total_verified: usize,
    pub total_s3_checks_passed: u64,
    pub rho_wins_group_ops: usize,
    pub rho_wins_fmul: usize,
    pub ols_ops_slopes: BTreeMap<String, f64>,
    pub ols_fmul_slopes: BTreeMap<String, f64>,
    pub ols_wall_slopes: BTreeMap<String, f64>,
    pub yield_ratio_vs_rand: BTreeMap<String, f64>,
    pub ops_ratio_at_18b_vs_rho: BTreeMap<String, f64>,
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let num: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - mx) * (y - my))
        .sum();
    let den: f64 = xs.iter().map(|&x| (x - mx) * (x - mx)).sum();
    num / den
}

pub fn run_panel3(
    corpus: &[Curve],
    seeds: &SeedManifest,
) -> (Vec<Panel3ByBitsRow>, Panel3Summary) {
    let mut rng_k = SplitMix64::new(seeds.panel3_target_k);
    let mut rng_rho = SplitMix64::new(seeds.panel3_rho_walk);
    let mut rng_harv = SplitMix64::new(seeds.panel3_ic_harvest);
    let mut rng_wied = SplitMix64::new(seeds.panel3_wiedemann);
    let mut rng_fb = SplitMix64::new(seeds.panel2_ap_stride ^ 0x55aa_55aa_1234_5678);

    let solvers = [
        "neg_rho_w16",
        "fb_interval",
        "fb_ap",
        "fb_mult_subgroup",
        "fb_quad",
        "fb_rand",
    ];

    #[derive(Default)]
    struct Acc3 {
        n_vals: Vec<f64>,
        k_vals: Vec<f64>,
        verified: usize,
        ops: Vec<f64>,
        fmul: Vec<f64>,
        wall_ns: Vec<f64>,
        yields: Vec<f64>,
        rels: Vec<f64>,
    }

    let mut by_bits: BTreeMap<(u32, String), Acc3> = BTreeMap::new();
    let mut total_curves = 0usize;
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;
    let mut total_s3_checks = 0u64;
    let mut rho_wins_ops = 0usize;
    let mut rho_wins_fmul = 0usize;

    // 3 curves per bit length (idx 0, 1, 2) -> 21 curves x 6 solvers = 126 live solves
    for curve in corpus.iter().filter(|c| c.idx < 3) {
        total_curves += 1;
        let k_secret = 2 + rng_k.next_range(curve.n - 3);
        let q = curve.scalar_mul(k_secret, curve.g);

        let fb_sub = build_fb_mult_subgroup(curve, curve.d_lo);
        let k = fb_sub.len();
        let fb_int = build_fb_interval(curve, k);
        let fb_ap = build_fb_ap(curve, k, &mut rng_fb);
        let fb_quad = build_fb_quad(curve, k, &mut rng_fb);
        let fb_rand = build_fb_random_canonical(curve, k, &mut rng_fb);

        let m_rho = solve_neg_rho_w16(curve, q, &mut rng_rho);
        let m_int = solve_m2_ic(curve, q, "fb_interval", &fb_int, &mut rng_harv, &mut rng_wied);
        let m_ap = solve_m2_ic(curve, q, "fb_ap", &fb_ap, &mut rng_harv, &mut rng_wied);
        let m_sub = solve_m2_ic(
            curve,
            q,
            "fb_mult_subgroup",
            &fb_sub,
            &mut rng_harv,
            &mut rng_wied,
        );
        let m_quad = solve_m2_ic(curve, q, "fb_quad", &fb_quad, &mut rng_harv, &mut rng_wied);
        let m_rand = solve_m2_ic(curve, q, "fb_rand", &fb_rand, &mut rng_harv, &mut rng_wied);

        let ic_all = [&m_int, &m_ap, &m_sub, &m_quad, &m_rand];
        if ic_all.iter().all(|m| m_rho.group_ops < m.group_ops) {
            rho_wins_ops += 1;
        }
        if ic_all.iter().all(|m| m_rho.fmul < m.fmul) {
            rho_wins_fmul += 1;
        }

        for m in [&m_rho, &m_int, &m_ap, &m_sub, &m_quad, &m_rand] {
            total_solves += 1;
            if m.verified {
                total_verified += 1;
            }
            total_s3_checks += m.s3_checks_passed;
            let e = by_bits.entry((curve.bits, m.solver.clone())).or_default();
            e.n_vals.push(curve.n as f64);
            e.k_vals.push(k as f64);
            if m.verified {
                e.verified += 1;
            }
            e.ops.push(m.group_ops as f64);
            e.fmul.push(m.fmul as f64);
            e.wall_ns.push(m.wall_ns as f64);
            let yld = if m.trials > 0 {
                m.relations as f64 / m.trials as f64
            } else {
                0.0
            };
            e.yields.push(yld);
            e.rels.push(m.relations as f64);
        }
    }

    let mean_of = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let mut rows = Vec::new();
    for bits in 12..=18 {
        for &s in &solvers {
            let e = &by_bits[&(bits, s.to_string())];
            rows.push(Panel3ByBitsRow {
                bits,
                mean_n: mean_of(&e.n_vals),
                mean_k: mean_of(&e.k_vals),
                solver: s.to_string(),
                curves: e.ops.len(),
                verified: e.verified,
                mean_group_ops: mean_of(&e.ops),
                mean_fmul: mean_of(&e.fmul),
                mean_wall_ns: mean_of(&e.wall_ns),
                mean_yield: mean_of(&e.yields),
                mean_relations: mean_of(&e.rels),
            });
        }
    }

    let mut ols_ops_slopes = BTreeMap::new();
    let mut ols_fmul_slopes = BTreeMap::new();
    let mut ols_wall_slopes = BTreeMap::new();
    for &s in &solvers {
        let s_rows: Vec<&Panel3ByBitsRow> = rows.iter().filter(|r| r.solver == s).collect();
        let xs: Vec<f64> = s_rows.iter().map(|r| r.mean_n.log2()).collect();
        let ys_ops: Vec<f64> = s_rows.iter().map(|r| r.mean_group_ops.log2()).collect();
        let ys_fmul: Vec<f64> = s_rows.iter().map(|r| r.mean_fmul.log2()).collect();
        let ys_wall: Vec<f64> = s_rows.iter().map(|r| r.mean_wall_ns.max(1.0).log2()).collect();
        ols_ops_slopes.insert(s.to_string(), ols_slope(&xs, &ys_ops));
        ols_fmul_slopes.insert(s.to_string(), ols_slope(&xs, &ys_fmul));
        ols_wall_slopes.insert(s.to_string(), ols_slope(&xs, &ys_wall));
    }

    let mut yield_ratio_vs_rand = BTreeMap::new();
    for &fam in &["fb_interval", "fb_ap", "fb_mult_subgroup", "fb_quad"] {
        let ratios: Vec<f64> = (12..=18)
            .map(|b| {
                let yf = rows
                    .iter()
                    .find(|r| r.bits == b && r.solver == fam)
                    .unwrap()
                    .mean_yield;
                let yr = rows
                    .iter()
                    .find(|r| r.bits == b && r.solver == "fb_rand")
                    .unwrap()
                    .mean_yield;
                yf / yr
            })
            .collect();
        yield_ratio_vs_rand.insert(fam.to_string(), mean_of(&ratios));
    }

    let rho_18 = rows
        .iter()
        .find(|r| r.bits == 18 && r.solver == "neg_rho_w16")
        .unwrap()
        .mean_group_ops;
    let mut ops_ratio_at_18b_vs_rho = BTreeMap::new();
    for &fam in &["fb_interval", "fb_ap", "fb_mult_subgroup", "fb_quad", "fb_rand"] {
        let op18 = rows
            .iter()
            .find(|r| r.bits == 18 && r.solver == fam)
            .unwrap()
            .mean_group_ops;
        ops_ratio_at_18b_vs_rho.insert(fam.to_string(), op18 / rho_18);
    }

    let summary = Panel3Summary {
        total_curves,
        total_solves,
        total_verified,
        total_s3_checks_passed: total_s3_checks,
        rho_wins_group_ops: rho_wins_ops,
        rho_wins_fmul,
        ols_ops_slopes,
        ols_fmul_slopes,
        ols_wall_slopes,
        yield_ratio_vs_rand,
        ops_ratio_at_18b_vs_rho,
    };

    (rows, summary)
}

// ============================================================================
// 9. Unit Tests (Fast, Exhaustive Mathematical Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    fn brute_force_mean_energy_odd(k: usize, n: u64) -> f64 {
        // Enumerate all C(n, k) subsets of Z/nZ and compute exact mean additive energy.
        let mut total_e = 0u64;
        let mut total_sets = 0u64;
        let mut cur = Vec::with_capacity(k);
        fn dfs(
            start: u64,
            k: usize,
            n: u64,
            cur: &mut Vec<u64>,
            total_e: &mut u64,
            total_sets: &mut u64,
        ) {
            if cur.len() == k {
                let mut cnt = vec![0u64; n as usize];
                for &a in cur.iter() {
                    for &b in cur.iter() {
                        cnt[((a + b) % n) as usize] += 1;
                    }
                }
                let e: u64 = cnt.iter().map(|&r| r * r).sum();
                *total_e += e;
                *total_sets += 1;
                return;
            }
            for x in start..n {
                cur.push(x);
                dfs(x + 1, k, n, cur, total_e, total_sets);
                cur.pop();
            }
        }
        dfs(0, k, n, &mut cur, &mut total_e, &mut total_sets);
        total_e as f64 / total_sets as f64
    }

    fn brute_force_mean_energy_even(k: usize, m: u64) -> f64 {
        let mut total_e = 0u64;
        let mut total_sets = 0u64;
        let mut cur = Vec::with_capacity(k);
        fn dfs(
            start: u64,
            k: usize,
            m: u64,
            cur: &mut Vec<u64>,
            total_e: &mut u64,
            total_sets: &mut u64,
        ) {
            if cur.len() == k {
                let mut cnt = vec![0u64; m as usize];
                for &a in cur.iter() {
                    for &b in cur.iter() {
                        cnt[((a + b) % m) as usize] += 1;
                    }
                }
                let e: u64 = cnt.iter().map(|&r| r * r).sum();
                *total_e += e;
                *total_sets += 1;
                return;
            }
            for x in start..m {
                cur.push(x);
                dfs(x + 1, k, m, cur, total_e, total_sets);
                cur.pop();
            }
        }
        dfs(0, k, m, &mut cur, &mut total_e, &mut total_sets);
        total_e as f64 / total_sets as f64
    }

    #[test]
    fn test_exact_hypergeometric_energy_formulas_odd_and_even() {
        for &n in &[7u64, 9, 11] {
            for k in 1..=5 {
                let exact = brute_force_mean_energy_odd(k, n);
                let formula = exact_e_rand_odd(k, n);
                assert!(
                    (exact - formula).abs() < 1e-9,
                    "odd mismatch n={n} k={k}: exact={exact}, formula={formula}"
                );
            }
        }
        for &m in &[6u64, 8, 10] {
            for k in 1..=5 {
                let exact = brute_force_mean_energy_even(k, m);
                let formula = exact_e_rand_even(k, m);
                assert!(
                    (exact - formula).abs() < 1e-9,
                    "even mismatch m={m} k={k}: exact={exact}, formula={formula}"
                );
            }
        }
    }

    #[test]
    fn test_interval_and_subgroup_closed_forms() {
        let p = 4099u64; // p - 1 = 4098 = 2 * 3 * 683
        let interval: Vec<u64> = (1..=32).collect();
        let st = compute_fp_add_stats(&interval, p);
        assert_eq!(st.set_size, 63);
        assert_eq!(st.energy, (2 * 32u64.pow(3) + 32) / 3);
        assert_eq!(st.max_r, 32);

        let p2 = 4093u64; // p2 - 1 = 4092 = 4 * 3 * 11 * 31
        let sub = mult_subgroup(p2, 33);
        let st_m = compute_fp_mul_stats(&sub, p2);
        assert_eq!(st_m.set_size, 33);
        assert_eq!(st_m.energy, 33u64.pow(3));
        assert_eq!(st_m.max_r, 33);
    }

    fn make_test_curve_12b() -> Curve {
        let p = 3945u64; // find a small 12b prime with 68 | (p-1)
        let _ = p;
        let mut p_cand = 2049u64;
        while p_cand < 4096 {
            if (p_cand - 1).is_multiple_of(68) && is_prime_u64(p_cand) {
                let qr = build_qr_table(p_cand);
                for b in 1..200u64 {
                    let a = 3u64;
                    let n = count_curve_points_with_qr(p_cand, a, b, &qr);
                    if n != p_cand && is_prime_u64(n) {
                        for x in 1..p_cand {
                            let rhs = add_mod(
                                add_mod(mul_mod(mul_mod(x, x, p_cand), x, p_cand), mul_mod(a, x, p_cand), p_cand),
                                b,
                                p_cand,
                            );
                            if let Some(y) = sqrt_mod(rhs, p_cand) {
                                if y != 0 {
                                    return Curve {
                                        bits: 12,
                                        idx: 0,
                                        p: p_cand,
                                        a,
                                        b,
                                        n,
                                        g: Point::Affine(x, y.min(p_cand - y)),
                                        d_lo: 34,
                                        d_hi: 68,
                                    };
                                }
                            }
                        }
                    }
                }
            }
            p_cand += 2;
        }
        unreachable!("12b test curve exists")
    }

    #[test]
    fn test_semaev_s3_and_ec_group_law() {
        let c = make_test_curve_12b();
        let mut ops = OpCounter::default();
        for i in 1..=10u64 {
            for j in (i + 1)..=12u64 {
                let p1 = c.scalar_mul(i, c.g);
                let p2 = c.scalar_mul(j, c.g);
                let p3 = c.add(p1, p2);
                if let (Point::Affine(x1, _), Point::Affine(x2, _), Point::Affine(x3, _)) =
                    (p1, p2, p3)
                {
                    assert_eq!(c.semaev_s3_counted(x1, x2, x3, &mut ops), 0);
                }
            }
        }
    }

    #[test]
    fn test_wiedemann_and_e2e_solvers_12b() {
        let c = make_test_curve_12b();
        let mut rng_r = SplitMix64::new(12345);
        let mut rng_h = SplitMix64::new(23456);
        let mut rng_w = SplitMix64::new(34567);
        let k_secret = 1337 % (c.n - 2) + 2;
        let q = c.scalar_mul(k_secret, c.g);

        let rho_m = solve_neg_rho_w16(&c, q, &mut rng_r);
        assert!(rho_m.verified);

        // Quick unit test of sparse_wiedemann_left_kernel on a tiny 4x3 matrix mod 101
        let tiny_rels = vec![
            SparseRel { cols: vec![(0, 1), (1, 1)], a: 0, b: 0 },
            SparseRel { cols: vec![(1, 1), (2, 1)], a: 0, b: 0 },
            SparseRel { cols: vec![(0, 1), (2, 100)], a: 0, b: 0 },
            SparseRel { cols: vec![(0, 2), (1, 3)], a: 0, b: 0 },
        ];
        let mut ops = OpCounter::default();
        let w = sparse_wiedemann_left_kernel(&tiny_rels, 3, 101, &mut rng_w, &mut ops);
        assert!(w.is_some(), "tiny Wiedemann failed!");

        let fb_sub = build_fb_mult_subgroup(&c, c.d_lo);
        let ic_m = solve_m2_ic(&c, q, "fb_mult_subgroup", &fb_sub, &mut rng_h, &mut rng_w);
        assert!(ic_m.verified);
        assert!(ic_m.s3_checks_passed >= ic_m.relations);
        assert!(rho_m.group_ops < ic_m.group_ops);
    }
}
