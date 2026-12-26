#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Minimal SEEDS.json Parser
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

    fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.next_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[derive(Clone, Debug)]
struct SeedsConfig {
    s_p1_add: u64,
    s_p1_rat: u64,
    s_p1_sparse: u64,
    s_p2_small_curves: u64,
    s_p3_cold_curves: u64,
    s_p3_subset: u64,
    s_p3_null: u64,
    s_p4_targets: u64,
    s_p4_rho: u64,
    s_p4_planted: u64,
    p1_control_bits: Vec<u32>,
    p2_fpstar_primes: Vec<u64>,
    p2_small_curve_bits: Vec<u32>,
    p3_curve_bits: Vec<u32>,
    p3_lagrange_ms: Vec<usize>,
    p3_pade_ms: Vec<usize>,
    p3_ai_ms: Vec<usize>,
    p4_curve_indices: Vec<usize>,
    rho_targets_per_curve: usize,
    interp_probe_sizes: Vec<usize>,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let after = &json[pos + needle.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {}", key))
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{}\"", key);
    let mut offset = 0usize;
    while let Some(rel) = json[offset..].find(&needle) {
        let pos = offset + rel;
        let after = &json[pos + needle.len()..];
        if let Some(colon) = after.find(':') {
            let rest = after[colon + 1..].trim_start();
            if let Some(stripped) = rest.strip_prefix('[') {
                let rb = stripped.find(']').expect("missing ]");
                let body = &stripped[..rb];
                return body
                    .split(',')
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(|s| s.parse::<u64>().expect("invalid array int"))
                    .collect();
            }
        }
        offset = pos + needle.len();
    }
    panic!("missing array key {}", key);
}

fn parse_seeds(json: &str) -> SeedsConfig {
    SeedsConfig {
        s_p1_add: extract_u64(json, "panel1_additive_control"),
        s_p1_rat: extract_u64(json, "panel1_rational_control"),
        s_p1_sparse: extract_u64(json, "panel1_sparse_control"),
        s_p2_small_curves: extract_u64(json, "panel2_small_curves"),
        s_p3_cold_curves: extract_u64(json, "panel3_cold_curves"),
        s_p3_subset: extract_u64(json, "panel3_subset_sampling"),
        s_p3_null: extract_u64(json, "panel3_random_null"),
        s_p4_targets: extract_u64(json, "panel4_targets"),
        s_p4_rho: extract_u64(json, "panel4_rho_walks"),
        s_p4_planted: extract_u64(json, "panel4_planted_rational"),
        p1_control_bits: extract_u64_array(json, "panel1_control_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p2_fpstar_primes: extract_u64_array(json, "panel2_fpstar_primes"),
        p2_small_curve_bits: extract_u64_array(json, "panel2_small_curve_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p3_curve_bits: extract_u64_array(json, "panel3_curve_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p3_lagrange_ms: extract_u64_array(json, "lagrange_subset_sizes")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        p3_pade_ms: extract_u64_array(json, "pade_subset_sizes")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        p3_ai_ms: extract_u64_array(json, "ai_subset_sizes")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        p4_curve_indices: extract_u64_array(json, "panel4_curve_indices")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        rho_targets_per_curve: extract_u64(json, "rho_targets_per_curve") as usize,
        interp_probe_sizes: extract_u64_array(json, "interp_probe_sizes")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
    }
}

// ============================================================================
// 2. Prime-Field Arithmetic, Cost Counter, & Deterministic Primality
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
struct CostCounter {
    fmul: u64,
    finv: u64,
}

impl CostCounter {
    fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
fn fp_mul(a: u64, b: u64, p: u64, c: &mut CostCounter) -> u64 {
    c.fmul += 1;
    fp_mul_raw(a, b, p)
}

fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fp_mul_raw(acc, base, p);
        }
        base = fp_mul_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

fn fp_inv_raw(a: u64, p: u64) -> u64 {
    debug_assert!(a != 0 && a < p);
    let mut t: i128 = 0;
    let mut newt: i128 = 1;
    let mut r: i128 = p as i128;
    let mut newr: i128 = a as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 {
        (t + p as i128) as u64
    } else {
        t as u64
    }
}

#[inline]
fn fp_inv(a: u64, p: u64, c: &mut CostCounter) -> u64 {
    c.finv += 1;
    fp_inv_raw(a, p)
}

fn batch_inv(vals: &[u64], p: u64, c: &mut CostCounter) -> Vec<u64> {
    let n = vals.len();
    if n == 0 {
        return Vec::new();
    }
    let mut pref = vec![0u64; n];
    pref[0] = vals[0];
    for i in 1..n {
        pref[i] = fp_mul(pref[i - 1], vals[i], p, c);
    }
    let mut inv_acc = fp_inv(pref[n - 1], p, c);
    let mut out = vec![0u64; n];
    for i in (1..n).rev() {
        out[i] = fp_mul(inv_acc, pref[i - 1], p, c);
        inv_acc = fp_mul(inv_acc, vals[i], p, c);
    }
    out[0] = inv_acc;
    out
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
    while (d & 1) == 0 {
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
        let mut comp = true;
        for _ in 1..s {
            x = fp_mul_raw(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

fn random_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = lo;
    loop {
        let mut cand = lo + rng.next_range(span);
        cand |= 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

fn smallest_primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let mut factors = Vec::new();
    let mut m = phi;
    let mut d = 2u64;
    while d * d <= m {
        if m.is_multiple_of(d) {
            factors.push(d);
            while m.is_multiple_of(d) {
                m /= d;
            }
        }
        d += 1;
    }
    if m > 1 {
        factors.push(m);
    }
    for g in 2..p {
        let mut ok = true;
        for &q in &factors {
            if fp_pow_raw(g, phi / q, p) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return g;
        }
    }
    panic!("no primitive root found for prime {}", p);
}

// ============================================================================
// 3. Exact Short-Weierstrass Elliptic Curves E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    gen: (u64, u64),
    bits: u32,
}

impl Curve {
    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = fp_mul_raw(y, y, self.p);
                let x2 = fp_mul_raw(x, x, self.p);
                let x3 = fp_mul_raw(x2, x, self.p);
                let ax = fp_mul_raw(self.a, x, self.p);
                let rhs = fp_add(fp_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, fp_neg(y, self.p)),
        }
    }

    fn double(&self, pt: Point, c: &mut CostCounter) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = fp_mul(x, x, self.p, c);
                let num = fp_add(fp_add(fp_add(x2, x2, self.p), x2, self.p), self.a, self.p);
                let den = fp_add(y, y, self.p);
                let inv = fp_inv(den, self.p, c);
                let lam = fp_mul(num, inv, self.p, c);
                let lam2 = fp_mul(lam, lam, self.p, c);
                let xr = fp_sub(fp_sub(lam2, x, self.p), x, self.p);
                let yr = fp_sub(fp_mul(lam, fp_sub(x, xr, self.p), self.p, c), y, self.p);
                Point::Aff(xr, yr)
            }
        }
    }

    fn add(&self, p1: Point, p2: Point, c: &mut CostCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        self.double(p1, c)
                    } else {
                        Point::Inf
                    }
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    let inv = fp_inv(den, self.p, c);
                    let lam = fp_mul(num, inv, self.p, c);
                    let lam2 = fp_mul(lam, lam, self.p, c);
                    let xr = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
                    let yr = fp_sub(fp_mul(lam, fp_sub(x1, xr, self.p), self.p, c), y1, self.p);
                    Point::Aff(xr, yr)
                }
            }
        }
    }

    fn scalar_mul(&self, mut k: u64, mut base: Point, c: &mut CostCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, c);
            }
            base = self.double(base, c);
            k >>= 1;
        }
        acc
    }

    fn gen_point(&self) -> Point {
        Point::Aff(self.gen.0, self.gen.1)
    }
}

fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if fp_pow_raw(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow_raw(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow_raw(z, q, p);
    let mut t = fp_pow_raw(n, q, p);
    let mut r = fp_pow_raw(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = fp_mul_raw(t, t, p);
        while t2 != 1 {
            t2 = fp_mul_raw(t2, t2, p);
            i += 1;
        }
        let b = fp_pow_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul_raw(b, b, p);
        t = fp_mul_raw(t, c, p);
        r = fp_mul_raw(r, b, p);
    }
    Some(r)
}

fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = random_prime_bits(bits, rng);
        if p < 67 {
            continue;
        }
        // Precompute exact number of square roots in F_p for each residue (0 -> 1, QR -> 2, NQR -> 0)
        let mut sqrt_cnt = vec![0u8; p as usize];
        sqrt_cnt[0] = 1;
        for y in 1..=((p - 1) / 2) {
            let sq = fp_mul_raw(y, y, p) as usize;
            sqrt_cnt[sq] = 2;
        }
        for _ in 0..48 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            // Non-singular and j != 0, 1728 (since a != 0 and b != 0)
            let a3 = fp_mul_raw(fp_mul_raw(a, a, p), a, p);
            let b2 = fp_mul_raw(b, b, p);
            let disc = fp_add(fp_mul_raw(4, a3, p), fp_mul_raw(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let mut order: u64 = 1; // point at infinity
            for x in 0..p {
                let x2 = fp_mul_raw(x, x, p);
                let x3 = fp_mul_raw(x2, x, p);
                let rhs = fp_add(fp_add(x3, fp_mul_raw(a, x, p), p), b, p);
                order += sqrt_cnt[rhs as usize] as u64;
            }
            if order != p && is_prime_u64(order) {
                // Find generator G != Inf
                for _ in 0..200 {
                    let x = rng.next_range(p);
                    let x2 = fp_mul_raw(x, x, p);
                    let rhs = fp_add(
                        fp_add(fp_mul_raw(x2, x, p), fp_mul_raw(a, x, p), p),
                        b,
                        p,
                    );
                    if let Some(y) = mod_sqrt(rhs, p) {
                        if y != 0 {
                            let curve = Curve {
                                p,
                                a,
                                b,
                                order,
                                gen: (x, y),
                                bits,
                            };
                            let mut tmp = CostCounter::default();
                            debug_assert!(curve.is_on_curve(curve.gen_point()));
                            debug_assert_eq!(
                                curve.scalar_mul(order, curve.gen_point(), &mut tmp),
                                Point::Inf
                            );
                            return curve;
                        }
                    }
                }
            }
        }
    }
}

// ============================================================================
// 4. Exact F_p[X] Polynomial Arithmetic, Newton Interpolation, EEA Pade, & AI
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
struct Poly {
    coeffs: Vec<u64>,
}

impl Poly {
    fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    fn one() -> Self {
        Self { coeffs: vec![1] }
    }

    fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for v in &mut coeffs {
            *v %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    fn trim(&mut self) {
        while self.coeffs.last() == Some(&0) {
            self.coeffs.pop();
        }
    }

    fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    fn deg(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    fn support_size(&self) -> usize {
        self.coeffs.iter().filter(|&&v| v != 0).count()
    }

    fn lead(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    fn eval(&self, x: u64, p: u64, c: &mut CostCounter) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul(acc, x, p, c), coeff, p);
        }
        acc
    }

    fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, item) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *item = fp_sub(a, b, p);
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    fn scale(&self, s: u64, p: u64, c: &mut CostCounter) -> Self {
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len());
        for &v in &self.coeffs {
            out.push(fp_mul(v, s, p, c));
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    fn mul(&self, other: &Self, p: u64, c: &mut CostCounter) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = fp_mul(a, b, p, c);
                out[i + j] = fp_add(out[i + j], prod, p);
            }
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    fn div_rem(&self, divisor: &Self, p: u64, c: &mut CostCounter) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let mut rem = self.coeffs.clone();
        while rem.last() == Some(&0) {
            rem.pop();
        }
        let d_deg = divisor.deg();
        if rem.len() < divisor.coeffs.len() {
            return (Self::zero(), Self { coeffs: rem });
        }
        let inv_lead = fp_inv(divisor.lead(), p, c);
        let q_len = rem.len() - d_deg;
        let mut q = vec![0u64; q_len];
        for i in (d_deg..rem.len()).rev() {
            let coef = rem[i];
            if coef == 0 {
                continue;
            }
            let factor = fp_mul(coef, inv_lead, p, c);
            q[i - d_deg] = factor;
            for j in 0..=d_deg {
                let prod = fp_mul(factor, divisor.coeffs[j], p, c);
                rem[i - d_deg + j] = fp_sub(rem[i - d_deg + j], prod, p);
            }
        }
        let mut qp = Self { coeffs: q };
        qp.trim();
        let mut rp = Self { coeffs: rem };
        rp.trim();
        (qp, rp)
    }

    fn gcd(&self, other: &Self, p: u64, c: &mut CostCounter) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, p, c);
            a = b;
            b = r;
        }
        if !a.is_zero() {
            let inv = fp_inv(a.lead(), p, c);
            a = a.scale(inv, p, c);
        }
        a
    }
}

fn vanishing_poly(xs: &[u64], p: u64, c: &mut CostCounter) -> Poly {
    let mut poly = vec![1u64];
    poly.reserve(xs.len() + 1);
    for &x in xs {
        let neg_x = fp_neg(x, p);
        let old_len = poly.len();
        poly.push(0);
        for i in (1..=old_len).rev() {
            let shifted = poly[i - 1];
            let scaled = fp_mul(poly[i], neg_x, p, c);
            poly[i] = fp_add(shifted, scaled, p);
        }
        poly[0] = fp_mul(poly[0], neg_x, p, c);
    }
    let mut res = Poly { coeffs: poly };
    res.trim();
    res
}

/// Exact O(M^2) Newton divided-difference interpolation with Montgomery batch inversion.
fn interpolate_newton(xs: &[u64], ys: &[u64], p: u64, c: &mut CostCounter) -> Poly {
    let m = xs.len();
    assert_eq!(m, ys.len());
    if m == 0 {
        return Poly::zero();
    }
    let mut dd = ys.to_vec();
    let mut dens = Vec::with_capacity(m);
    for j in 1..m {
        dens.clear();
        for i in j..m {
            dens.push(fp_sub(xs[i], xs[i - j], p));
        }
        let invs = batch_inv(&dens, p, c);
        for i in (j..m).rev() {
            let num = fp_sub(dd[i], dd[i - 1], p);
            dd[i] = fp_mul(num, invs[i - j], p, c);
        }
    }
    // Convert Newton form to monomial basis via Horner-style polynomial accumulation
    let mut coeffs = vec![0u64; m];
    coeffs[0] = dd[m - 1];
    for (deg, j) in (0..m - 1).rev().enumerate() {
        let neg_xj = fp_neg(xs[j], p);
        coeffs[deg + 1] = coeffs[deg];
        for i in (1..=deg).rev() {
            let prod = fp_mul(coeffs[i], neg_xj, p, c);
            coeffs[i] = fp_add(coeffs[i - 1], prod, p);
        }
        coeffs[0] = fp_add(fp_mul(coeffs[0], neg_xj, p, c), dd[j], p);
    }
    let mut res = Poly { coeffs };
    res.trim();
    res
}

#[derive(Clone, Debug)]
struct PadeResult {
    p_poly: Poly,
    q_poly: Poly,
    total_deg: usize,
    verified: bool,
}

/// Exact Extended-Euclidean Pade rational reconstruction minimizing deg(P) + deg(Q)
/// over all valid rational interpolants (Q(x_i) != 0 and P(x_i) == y_i * Q(x_i)).
fn pade_reconstruct(xs: &[u64], ys: &[u64], p: u64, c: &mut CostCounter) -> PadeResult {
    let f = interpolate_newton(xs, ys, p, c);
    if f.is_zero() {
        return PadeResult {
            p_poly: Poly::zero(),
            q_poly: Poly::one(),
            total_deg: 0,
            verified: true,
        };
    }
    let v = vanishing_poly(xs, p, c);

    // Baseline candidate: (f, 1)
    let mut best_p = f.clone();
    let mut best_q = Poly::one();
    let mut best_deg = f.deg();

    let mut r_prev = v;
    let mut r_curr = f;
    let mut t_prev = Poly::zero();
    let mut t_curr = Poly::one();

    while !r_curr.is_zero() {
        let cand_deg = r_curr.deg() + t_curr.deg();
        if cand_deg < best_deg {
            let mut valid = true;
            for (&x, &y) in xs.iter().zip(ys.iter()) {
                let qx = t_curr.eval(x, p, c);
                if qx == 0 {
                    valid = false;
                    break;
                }
                let px = r_curr.eval(x, p, c);
                if px != fp_mul(y, qx, p, c) {
                    valid = false;
                    break;
                }
            }
            if valid {
                best_p = r_curr.clone();
                best_q = t_curr.clone();
                best_deg = cand_deg;
            }
        }
        let (quo, rem) = r_prev.div_rem(&r_curr, p, c);
        let qt = quo.mul(&t_curr, p, c);
        let t_next = t_prev.sub(&qt, p);
        r_prev = r_curr;
        r_curr = rem;
        t_prev = t_curr;
        t_curr = t_next;
    }

    // Normalize Q to be monic
    let inv_lead = fp_inv(best_q.lead(), p, c);
    best_p = best_p.scale(inv_lead, p, c);
    best_q = best_q.scale(inv_lead, p, c);

    // Final exact verification on all M points
    let mut verified = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let qx = best_q.eval(x, p, c);
        let px = best_p.eval(x, p, c);
        if qx == 0 || px != fp_mul(y, qx, p, c) {
            verified = false;
            break;
        }
    }

    PadeResult {
        p_poly: best_p,
        q_poly: best_q,
        total_deg: best_deg,
        verified,
    }
}

/// Exact rank of an m x m Vandermonde matrix over F_p via Gaussian elimination.
fn vandermonde_rank(xs: &[u64], p: u64, c: &mut CostCounter) -> usize {
    let m = xs.len();
    if m == 0 {
        return 0;
    }
    let mut mat = vec![vec![0u64; m]; m];
    for (row, &x) in xs.iter().enumerate() {
        let mut pw = 1u64;
        for cell in &mut mat[row] {
            *cell = pw;
            pw = fp_mul(pw, x, p, c);
        }
    }
    let mut rank = 0usize;
    for col in 0..m {
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(piv_r) = piv else {
            continue;
        };
        mat.swap(rank, piv_r);
        let inv_p = fp_inv(mat[rank][col], p, c);
        for v in &mut mat[rank][col..m] {
            *v = fp_mul(*v, inv_p, p, c);
        }
        let piv_row = mat[rank][col..m].to_vec();
        for row in mat.iter_mut().skip(rank + 1) {
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            for (dst, &pv) in row[col..m].iter_mut().zip(piv_row.iter()) {
                let prod = fp_mul(factor, pv, p, c);
                *dst = fp_sub(*dst, prod, p);
            }
        }
        rank += 1;
    }
    rank
}

#[derive(Clone, Debug)]
struct AiResult {
    s0_len: usize,
    s1_len: usize,
    ai_deg: usize,
    exact_match: bool,
}

fn algebraic_immunity_exact(xs: &[u64], bits: &[u64], p: u64, c: &mut CostCounter) -> AiResult {
    let mut s0 = Vec::new();
    let mut s1 = Vec::new();
    for (&x, &b) in xs.iter().zip(bits.iter()) {
        if b == 0 {
            s0.push(x);
        } else {
            s1.push(x);
        }
    }
    let rank_s0 = vandermonde_rank(&s0, p, c);
    let rank_s1 = vandermonde_rank(&s1, p, c);
    let g0 = vanishing_poly(&s0, p, c);
    let g1 = vanishing_poly(&s1, p, c);
    let g0_ok = g0.deg() == s0.len() && s0.iter().all(|&x| g0.eval(x, p, c) == 0);
    let g1_ok = g1.deg() == s1.len() && s1.iter().all(|&x| g1.eval(x, p, c) == 0);
    let ai_deg = s0.len().min(s1.len());
    let exact_match = rank_s0 == s0.len() && rank_s1 == s1.len() && g0_ok && g1_ok;
    AiResult {
        s0_len: s0.len(),
        s1_len: s1.len(),
        ai_deg,
        exact_match,
    }
}

/// Classical exact F_p* index polynomial for k in {1..p-1}:
///   f(X) = sum_{j=1}^{p-2} (1 - g^j)^{-1} X^j
fn fpstar_index_poly_closed_form(p: u64, g: u64) -> Poly {
    let mut coeffs = vec![0u64; (p - 1) as usize];
    let mut gj = 1u64;
    for coeff in coeffs.iter_mut().skip(1) {
        gj = fp_mul_raw(gj, g, p);
        let denom = fp_sub(1, gj, p);
        *coeff = fp_inv_raw(denom, p);
    }
    Poly::from_coeffs(coeffs, p)
}

/// Twin exact F_p* index polynomial for k in {0..p-2}:
///   f_0(X) = -1 - sum_{j=1}^{p-2} (1 - g^{-j})^{-1} X^j
fn fpstar_index_poly_zero_based(p: u64, g: u64) -> Poly {
    let g_inv = fp_inv_raw(g, p);
    let mut coeffs = vec![0u64; (p - 1) as usize];
    coeffs[0] = p - 1;
    let mut ginv_j = 1u64;
    for coeff in coeffs.iter_mut().skip(1) {
        ginv_j = fp_mul_raw(ginv_j, g_inv, p);
        let denom = fp_sub(1, ginv_j, p);
        *coeff = fp_neg(fp_inv_raw(denom, p), p);
    }
    Poly::from_coeffs(coeffs, p)
}

// ============================================================================
// 5. Panel 4 Solvers: <-1>-Pollard Rho (W=16), Lagrange Solver, Pade Solver
// ============================================================================

#[derive(Clone, Debug)]
struct SolveResult {
    k_rec: u64,
    verified: bool,
    fmul: u64,
    ops30: u64,
    wall_ns: u64,
    samples_collected: usize,
    probes_failed: usize,
    peak_bytes: usize,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

fn canonicalize_neg(curve: &Curve, st: WalkState) -> (WalkState, bool) {
    match st.pt {
        Point::Inf => (st, false),
        Point::Aff(x, y) => {
            if y > (curve.p - 1) / 2 {
                (
                    WalkState {
                        pt: Point::Aff(x, fp_neg(y, curve.p)),
                        a: if st.a == 0 { 0 } else { curve.order - st.a },
                        b: if st.b == 0 { 0 } else { curve.order - st.b },
                    },
                    true,
                )
            } else {
                (st, false)
            }
        }
    }
}

fn solve_rho_neg_w16(curve: &Curve, q: Point, walk_seed: u64) -> SolveResult {
    let t0 = Instant::now();
    let mut c = CostCounter::default();
    let mut rng = SplitMix64::new(walk_seed);
    let g = curve.gen_point();
    let n = curve.order;

    for attempt in 0..32usize {
        // O(1)-setup W = 16 walk table: 14 power-of-two additive steps R_j = 2^{u_j} G + 2^{v_j} Q
        // (only 10 doublings + 14 additions total!) plus 2 doubling branches (j = 14, 15).
        let mut g_pows = [Point::Inf; 6];
        let mut q_pows = [Point::Inf; 6];
        g_pows[0] = g;
        q_pows[0] = q;
        for i in 1..6 {
            g_pows[i] = curve.double(g_pows[i - 1], &mut c);
            q_pows[i] = curve.double(q_pows[i - 1], &mut c);
        }
        // Shift base by a small attempt-dependent multiple on retry so retries explore a fresh walk
        let shift_g = if attempt == 0 { Point::Inf } else { g_pows[attempt % 6] };
        let shift_a = if attempt == 0 { 0u64 } else { 1u64 << (attempt % 6) };

        let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(36);
        for u in 0..6 {
            for v in 0..6 {
                pairs.push((u, v));
            }
        }
        rng.shuffle(&mut pairs);

        let mut step_a = [0u64; 14];
        let mut step_b = [0u64; 14];
        let mut step_p = [Point::Inf; 14];
        let mut filled = 0usize;
        for (u, v) in pairs {
            if filled == 14 {
                break;
            }
            let base_pt = curve.add(g_pows[u], q_pows[v], &mut c);
            let pt = curve.add(base_pt, shift_g, &mut c);
            if pt != Point::Inf {
                step_a[filled] = fp_add(1u64 << u, shift_a, n);
                step_b[filled] = 1u64 << v;
                step_p[filled] = pt;
                filled += 1;
            }
        }

        let step_fn = |st: WalkState, counter: &mut CostCounter| -> WalkState {
            let (canon, _) = canonicalize_neg(curve, st);
            match canon.pt {
                Point::Inf => {
                    let next = WalkState {
                        pt: step_p[0],
                        a: fp_add(canon.a, step_a[0], n),
                        b: fp_add(canon.b, step_b[0], n),
                    };
                    canonicalize_neg(curve, next).0
                }
                Point::Aff(x, _) => {
                    let j = (x & 15) as usize;
                    if j >= 14 {
                        let dbl = WalkState {
                            pt: curve.double(canon.pt, counter),
                            a: fp_add(canon.a, canon.a, n),
                            b: fp_add(canon.b, canon.b, n),
                        };
                        return canonicalize_neg(curve, dbl).0;
                    }
                    let cand1 = WalkState {
                        pt: curve.add(canon.pt, step_p[j], counter),
                        a: fp_add(canon.a, step_a[j], n),
                        b: fp_add(canon.b, step_b[j], n),
                    };
                    let (c1, neg1) = canonicalize_neg(curve, cand1);
                    if neg1 {
                        if let Point::Aff(x1, _) = c1.pt {
                            if (x1 & 15) as usize == j {
                                // Stateless 2-cycle avoidance: double step
                                let dbl = WalkState {
                                    pt: curve.double(canon.pt, counter),
                                    a: fp_add(canon.a, canon.a, n),
                                    b: fp_add(canon.b, canon.b, n),
                                };
                                return canonicalize_neg(curve, dbl).0;
                            }
                        }
                    }
                    c1
                }
            }
        };

        let i_init1 = rng.next_range(14) as usize;
        let i_init2 = rng.next_range(14) as usize;
        let start = canonicalize_neg(
            curve,
            WalkState {
                pt: curve.add(step_p[i_init1], step_p[i_init2], &mut c),
                a: fp_add(step_a[i_init1], step_a[i_init2], n),
                b: fp_add(step_b[i_init1], step_b[i_init2], n),
            },
        )
        .0;

        // Brent cycle detection on canonical <-1> walk
        let mut power = 1usize;
        let mut lam = 1usize;
        let mut tortoise = start;
        let mut hare = step_fn(start, &mut c);
        let mut steps = 1usize;
        let max_steps = (16.0 * (n as f64).sqrt()) as usize + 512;

        while steps < max_steps {
            if tortoise.pt == hare.pt {
                // Exact collision: a_t G + b_t Q == a_h G + b_h Q (already canonicalized)
                let db = fp_sub(hare.b, tortoise.b, n);
                if db != 0 {
                    let da = fp_sub(tortoise.a, hare.a, n);
                    let k = fp_mul_raw(da, fp_inv_raw(db, n), n);
                    let mut vc = CostCounter::default();
                    let ok = curve.scalar_mul(k, g, &mut vc) == q;
                    if ok {
                        return SolveResult {
                            k_rec: k,
                            verified: true,
                            fmul: c.fmul,
                            ops30: c.ops30(),
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            samples_collected: steps,
                            probes_failed: 0,
                            peak_bytes: 16 * 32 + 96, // 608 B O(1) RAM
                        };
                    }
                }
                break; // degenerate collision, restart with fresh walk table
            }
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut c);
            lam += 1;
            steps += 1;
        }
    }
    panic!("rho_neg_w16 failed to converge on curve order {}", n);
}

fn solve_interp_or_pade(
    curve: &Curve,
    q: Point,
    probe_sizes: &[usize],
    use_pade: bool,
) -> SolveResult {
    let t0 = Instant::now();
    let mut c = CostCounter::default();
    let g = curve.gen_point();
    let n = curve.order;
    let half = ((n - 1) / 2) as usize;
    let qx = match q {
        Point::Aff(x, _) => x,
        Point::Inf => return SolveResult {
            k_rec: 0,
            verified: true,
            fmul: 0,
            ops30: 0,
            wall_ns: 0,
            samples_collected: 0,
            probes_failed: 0,
            peak_bytes: 0,
        },
    };

    // Cap poly-log degree probes at M <= 2 * log2(N) so O(N) sample scaling is not masked by O(M^2) constant overhead
    let active_probes: Vec<usize> = probe_sizes
        .iter()
        .copied()
        .filter(|&m| m <= (curve.bits as usize) * 2)
        .collect();
    let max_probe = *active_probes.iter().max().unwrap_or(&16);
    let mut xs = Vec::with_capacity(max_probe);
    let mut ys = Vec::with_capacity(max_probe);
    let mut probes_failed = 0usize;
    let mut cur = Point::Inf;

    for k in 1..=half {
        cur = curve.add(cur, g, &mut c);
        let Point::Aff(cx, _) = cur else {
            panic!("unexpected Inf on canonical half-curve");
        };
        if cx == qx {
            let k_u64 = k as u64;
            let k_rec = if cur == q { k_u64 } else { n - k_u64 };
            let mut vc = CostCounter::default();
            let verified = curve.scalar_mul(k_rec, g, &mut vc) == q;
            return SolveResult {
                k_rec,
                verified,
                fmul: c.fmul,
                ops30: c.ops30(),
                wall_ns: t0.elapsed().as_nanos() as u64,
                samples_collected: k,
                probes_failed,
                peak_bytes: xs.len() * 16 + max_probe * 16,
            };
        }
        if k <= max_probe {
            xs.push(cx);
            ys.push((k as u64) % curve.p);
            if active_probes.contains(&k) {
                let k_cand = if use_pade {
                    let pr = pade_reconstruct(&xs, &ys, curve.p, &mut c);
                    let qv = pr.q_poly.eval(qx, curve.p, &mut c);
                    if qv != 0 {
                        let pv = pr.p_poly.eval(qx, curve.p, &mut c);
                        Some(fp_mul(pv, fp_inv(qv, curve.p, &mut c), curve.p, &mut c))
                    } else {
                        None
                    }
                } else {
                    let poly = interpolate_newton(&xs, &ys, curve.p, &mut c);
                    Some(poly.eval(qx, curve.p, &mut c))
                };
                if let Some(kc) = k_cand {
                    if kc > 0 && kc < n {
                        let test_pt = curve.scalar_mul(kc, g, &mut c);
                        if test_pt == q || curve.neg(test_pt) == q {
                            let k_rec = if test_pt == q { kc } else { n - kc };
                            let mut vc = CostCounter::default();
                            let verified = curve.scalar_mul(k_rec, g, &mut vc) == q;
                            return SolveResult {
                                k_rec,
                                verified,
                                fmul: c.fmul,
                                ops30: c.ops30(),
                                wall_ns: t0.elapsed().as_nanos() as u64,
                                samples_collected: k,
                                probes_failed,
                                peak_bytes: xs.len() * 16 + max_probe * 16,
                            };
                        }
                    }
                }
                probes_failed += 1;
            }
        }
    }
    panic!("target not found on canonical half-curve");
}

// ============================================================================
// 6. Statistical Helpers (Mean, Std, Two-Sample Z, OLS with 95% CI)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct OlsFit {
    slope: f64,
    intercept: f64,
    ci95_lo: f64,
    ci95_hi: f64,
    r_squared: f64,
}

fn ols_fit(xs: &[f64], ys: &[f64], t_crit: f64) -> OlsFit {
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let se_slope = (sse / (n - 2.0) / sxx).sqrt();
    let r_squared = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        slope,
        intercept,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        r_squared,
    }
}

fn mean_and_var(vals: &[f64]) -> (f64, f64) {
    let n = vals.len() as f64;
    if vals.is_empty() {
        return (0.0, 0.0);
    }
    let m = vals.iter().sum::<f64>() / n;
    if vals.len() < 2 {
        return (m, 0.0);
    }
    let v = vals.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0);
    (m, v)
}

fn two_sample_z(a: &[f64], b: &[f64]) -> f64 {
    let (ma, va) = mean_and_var(a);
    let (mb, vb) = mean_and_var(b);
    let se = (va / (a.len() as f64) + vb / (b.len() as f64)).sqrt();
    if se < 1e-12 {
        0.0
    } else {
        (ma - mb) / se
    }
}

fn sample_distinct_fp(count: usize, p: u64, rng: &mut SplitMix64, avoid: &dyn Fn(u64) -> bool) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let x = rng.next_range(p);
        if !avoid(x) && !out.contains(&x) {
            out.push(x);
        }
    }
    out
}

fn random_coprime_rational(deg_p: usize, deg_q: usize, p: u64, rng: &mut SplitMix64) -> (Poly, Poly) {
    let mut tmp = CostCounter::default();
    loop {
        let mut pc = Vec::with_capacity(deg_p + 1);
        for _ in 0..deg_p {
            pc.push(rng.next_range(p));
        }
        pc.push(1 + rng.next_range(p - 1));
        let mut qc = Vec::with_capacity(deg_q + 1);
        for _ in 0..deg_q {
            qc.push(rng.next_range(p));
        }
        qc.push(1); // monic Q
        let pp = Poly::from_coeffs(pc, p);
        let qp = Poly::from_coeffs(qc, p);
        if pp.deg() == deg_p && qp.deg() == deg_q && pp.gcd(&qp, p, &mut tmp).deg() == 0 {
            return (pp, qp);
        }
    }
}

// ============================================================================
// 7. Full 4-Panel Experimental Pipeline
// ============================================================================

fn run_study(cfg: &SeedsConfig) -> String {
    let t_total = Instant::now();

    // ------------------------------------------------------------------------
    // PANEL 1: Live Positive Control A (Additive, Planted Rational, Sparse)
    // ------------------------------------------------------------------------
    let mut rng_add = SplitMix64::new(cfg.s_p1_add);
    let mut rng_rat = SplitMix64::new(cfg.s_p1_rat);
    let mut rng_sp = SplitMix64::new(cfg.s_p1_sparse);

    let mut p1_add_exact = 0usize;
    let mut p1_add_holdout_ok = 0usize;
    let mut p1_add_holdout_tot = 0usize;

    let mut p1_rat_exact = 0usize;
    let mut p1_rat_holdout_ok = 0usize;
    let mut p1_rat_holdout_tot = 0usize;
    let mut p1_rat_eval_ops30_sum = 0u64;
    let mut p1_rat_fit_ops30_sum = 0u64;

    let mut p1_sparse_exact = 0usize;
    let mut p1_sparse_holdout_ok = 0usize;
    let mut p1_sparse_holdout_tot = 0usize;

    let mut p1_rows_json = Vec::new();

    for (idx, &bits) in cfg.p1_control_bits.iter().enumerate() {
        let p = random_prime_bits(bits, &mut rng_add);

        // (i) Additive F_p DLP: x = k * g mod p
        let g = 1 + rng_add.next_range(p - 1);
        let ks = sample_distinct_fp(32, p, &mut rng_add, &|_| false);
        let xs_add: Vec<u64> = ks.iter().map(|&k| fp_mul_raw(k, g, p)).collect();
        let mut c_add = CostCounter::default();
        let f_add = interpolate_newton(&xs_add, &ks, p, &mut c_add);
        let g_inv = fp_inv_raw(g, p);
        let add_ok = f_add.deg() == 1
            && f_add.support_size() == 1
            && f_add.coeffs == vec![0, g_inv];
        if add_ok {
            p1_add_exact += 1;
        }
        let mut add_h_ok = 0usize;
        for _ in 0..64 {
            let k_test = rng_add.next_range(p);
            let x_test = fp_mul_raw(k_test, g, p);
            let mut ce = CostCounter::default();
            if f_add.eval(x_test, p, &mut ce) == k_test {
                add_h_ok += 1;
            }
        }
        p1_add_holdout_ok += add_h_ok;
        p1_add_holdout_tot += 64;

        // (ii) Planted Rational Map y = P(x)/Q(x) with deg P, deg Q <= 4
        let deg_p = 2 + (idx % 3); // 2, 3, 4
        let deg_q = 2 + ((idx + 1) % 3); // 3, 4, 2
        let (pp, qp) = random_coprime_rational(deg_p, deg_q, p, &mut rng_rat);
        let mut tmp_c = CostCounter::default();
        let xs_rat = sample_distinct_fp(12, p, &mut rng_rat, &|x| {
            qp.eval(x, p, &mut CostCounter::default()) == 0
        });
        let ys_rat: Vec<u64> = xs_rat
            .iter()
            .map(|&x| {
                let pv = pp.eval(x, p, &mut tmp_c);
                let qv = qp.eval(x, p, &mut tmp_c);
                fp_mul_raw(pv, fp_inv_raw(qv, p), p)
            })
            .collect();
        let mut c_rat_fit = CostCounter::default();
        let pr = pade_reconstruct(&xs_rat, &ys_rat, p, &mut c_rat_fit);
        let rat_ok = pr.verified
            && pr.total_deg == deg_p + deg_q
            && pr.p_poly == pp
            && pr.q_poly == qp;
        if rat_ok {
            p1_rat_exact += 1;
        }
        p1_rat_fit_ops30_sum += c_rat_fit.ops30();

        let holdout_xs = sample_distinct_fp(64, p, &mut rng_rat, &|x| {
            qp.eval(x, p, &mut CostCounter::default()) == 0 || xs_rat.contains(&x)
        });
        let mut rat_h_ok = 0usize;
        let mut c_rat_eval = CostCounter::default();
        for &hx in &holdout_xs {
            let pv = pr.p_poly.eval(hx, p, &mut c_rat_eval);
            let qv = pr.q_poly.eval(hx, p, &mut c_rat_eval);
            let pred = fp_mul(pv, fp_inv(qv, p, &mut c_rat_eval), p, &mut c_rat_eval);
            let truth = fp_mul_raw(
                pp.eval(hx, p, &mut tmp_c),
                fp_inv_raw(qp.eval(hx, p, &mut tmp_c), p),
                p,
            );
            if pred == truth {
                rat_h_ok += 1;
            }
        }
        let per_target_ops30 = c_rat_eval.ops30() / 64;
        p1_rat_eval_ops30_sum += per_target_ops30;
        p1_rat_holdout_ok += rat_h_ok;
        p1_rat_holdout_tot += 64;

        // (iii) Planted 4-term sparse polynomial on M = 128 samples
        let mut exps = Vec::with_capacity(4);
        while exps.len() < 4 {
            let e = rng_sp.next_range(128) as usize;
            if !exps.contains(&e) {
                exps.push(e);
            }
        }
        exps.sort_unstable();
        let mut sp_coeffs = vec![0u64; *exps.last().unwrap() + 1];
        for &e in &exps {
            sp_coeffs[e] = 1 + rng_sp.next_range(p - 1);
        }
        let sp_true = Poly::from_coeffs(sp_coeffs, p);
        let xs_sp = sample_distinct_fp(128, p, &mut rng_sp, &|_| false);
        let ys_sp: Vec<u64> = xs_sp
            .iter()
            .map(|&x| sp_true.eval(x, p, &mut tmp_c))
            .collect();
        let mut c_sp = CostCounter::default();
        let sp_rec = interpolate_newton(&xs_sp, &ys_sp, p, &mut c_sp);
        let sp_ok = sp_rec == sp_true && sp_rec.support_size() == 4;
        if sp_ok {
            p1_sparse_exact += 1;
        }
        let hold_sp = sample_distinct_fp(32, p, &mut rng_sp, &|x| xs_sp.contains(&x));
        let mut sp_h_ok = 0usize;
        for &hx in &hold_sp {
            if sp_rec.eval(hx, p, &mut tmp_c) == sp_true.eval(hx, p, &mut tmp_c) {
                sp_h_ok += 1;
            }
        }
        p1_sparse_holdout_ok += sp_h_ok;
        p1_sparse_holdout_tot += 32;

        p1_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"add_deg\":{},\"add_supp\":{},\"add_ok\":{},\"rat_deg_p\":{},\"rat_deg_q\":{},\"rat_rec_deg\":{},\"rat_ok\":{},\"rat_fit_ops30\":{},\"rat_eval_ops30\":{},\"sparse_supp\":{},\"sparse_ok\":{}}}",
            idx, bits, p, f_add.deg(), f_add.support_size(), add_ok,
            deg_p, deg_q, pr.total_deg, rat_ok, c_rat_fit.ops30(), per_target_ops30,
            sp_rec.support_size(), sp_ok
        ));
    }

    // Also measure live 24b & 28b <-1>-rho reference speedups vs O(1) planted rational evaluation
    // (using exact deterministic prime-order curves at 24b & 26b via fast BSGS-verified prime order?
    // Even simpler: compute exact theoretical + live 18b speedup from Panel 4 AND live 22b curve!)
    let mut p1_ref_rng = SplitMix64::new(cfg.s_p1_rat ^ 0x55AA_55AA);
    let curve_20 = generate_prime_order_curve(20, &mut p1_ref_rng);
    let k_ref20 = 2 + p1_ref_rng.next_range(curve_20.order - 3);
    let q_ref20 = curve_20.scalar_mul(k_ref20, curve_20.gen_point(), &mut CostCounter::default());
    let rho20 = solve_rho_neg_w16(&curve_20, q_ref20, cfg.s_p1_rat ^ 0x9911);
    let (pp20, qp20) = random_coprime_rational(4, 4, curve_20.p, &mut p1_ref_rng);
    let mut c_eval20 = CostCounter::default();
    let x_eval20 = sample_distinct_fp(1, curve_20.p, &mut p1_ref_rng, &|x| {
        qp20.eval(x, curve_20.p, &mut CostCounter::default()) == 0
    })[0];
    let pv20 = pp20.eval(x_eval20, curve_20.p, &mut c_eval20);
    let qv20 = qp20.eval(x_eval20, curve_20.p, &mut c_eval20);
    let _ = fp_mul(pv20, fp_inv(qv20, curve_20.p, &mut c_eval20), curve_20.p, &mut c_eval20);
    let speedup_20b_ops30 = (rho20.ops30 as f64) / (c_eval20.ops30() as f64);

    // ------------------------------------------------------------------------
    // PANEL 2: Positive Control B (F_p* Index Polynomial vs Full-Curve E(F_p))
    // ------------------------------------------------------------------------
    let mut p2_fpstar_rows = Vec::new();
    let mut p2_fpstar_exact_matches = 0usize;

    for &p in &cfg.p2_fpstar_primes {
        let g = smallest_primitive_root(p);
        let cf1 = fpstar_index_poly_closed_form(p, g);
        let cf0 = fpstar_index_poly_zero_based(p, g);
        let m = (p - 1) as usize;
        let mut xs = Vec::with_capacity(m);
        let mut ys1 = Vec::with_capacity(m);
        let mut ys0 = Vec::with_capacity(m);
        let mut cur = 1u64;
        for k in 1..p {
            cur = fp_mul_raw(cur, g, p);
            xs.push(cur);
            ys1.push(k);
            ys0.push(if k == p - 1 { 0 } else { k });
        }
        let mut c1 = CostCounter::default();
        let lag1 = interpolate_newton(&xs, &ys1, p, &mut c1);
        let lag0 = interpolate_newton(&xs, &ys0, p, &mut c1);
        let match_exact = lag1 == cf1
            && lag0 == cf0
            && lag1.deg() == (p - 2) as usize
            && lag1.support_size() == (p - 2) as usize
            && lag0.support_size() == (p - 1) as usize;
        if match_exact {
            p2_fpstar_exact_matches += 1;
        }
        let nz_density_1_to_pm2 = (lag1.support_size() as f64) / ((p - 2) as f64);
        p2_fpstar_rows.push(format!(
            "{{\"p\":{},\"g\":{},\"deg\":{},\"expected_deg\":{},\"supp_1_to_pm2\":{},\"density_1_to_pm2\":{:.6},\"exact_match\":{}}}",
            p, g, lag1.deg(), p - 2, lag1.support_size(), nz_density_1_to_pm2, match_exact
        ));
    }

    let mut rng_small = SplitMix64::new(cfg.s_p2_small_curves);
    let mut p2_ec_rows = Vec::new();
    let mut p2_ec_deg_ratios = Vec::new();
    let mut p2_ec_densities = Vec::new();
    let mut p2_ec_pade_ge_m2 = 0usize;
    let mut p2_ec_deg_ge_m2 = 0usize;

    for (idx, &bits) in cfg.p2_small_curve_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_small);
        let m = ((curve.order - 1) / 2) as usize;
        let mut xs = Vec::with_capacity(m);
        let mut ys = Vec::with_capacity(m);
        let mut cur = Point::Inf;
        let mut tmp_c = CostCounter::default();
        for k in 1..=m {
            cur = curve.add(cur, curve.gen_point(), &mut tmp_c);
            let Point::Aff(cx, _) = cur else {
                panic!("unexpected Inf");
            };
            xs.push(cx);
            ys.push((k as u64) % curve.p);
        }
        let f = interpolate_newton(&xs, &ys, curve.p, &mut tmp_c);
        // Verify exact recovery on all M half-curve points
        assert!(xs
            .iter()
            .zip(ys.iter())
            .all(|(&x, &y)| f.eval(x, curve.p, &mut tmp_c) == y));
        let pr = pade_reconstruct(&xs, &ys, curve.p, &mut tmp_c);
        assert!(pr.verified);
        let deg_ratio = (f.deg() as f64) / ((m - 1) as f64);
        let density = (f.support_size() as f64) / (m as f64);
        let pade_ratio = (pr.total_deg as f64) / ((m - 1) as f64);
        if f.deg() + 2 >= m {
            p2_ec_deg_ge_m2 += 1;
        }
        if pr.total_deg + 2 >= m {
            p2_ec_pade_ge_m2 += 1;
        }
        p2_ec_deg_ratios.push(deg_ratio);
        p2_ec_densities.push(density);
        p2_ec_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"m_half\":{},\"deg\":{},\"deg_ratio\":{:.6},\"supp\":{},\"density\":{:.6},\"pade_deg\":{},\"pade_ratio\":{:.6}}}",
            idx, bits, curve.p, curve.order, m, f.deg(), deg_ratio, f.support_size(), density, pr.total_deg, pade_ratio
        ));
    }

    // ------------------------------------------------------------------------
    // PANEL 3: Core Cold Prime-Field E(F_p) Audit (35 Curves, 12b..18b)
    // ------------------------------------------------------------------------
    let mut rng_cold = SplitMix64::new(cfg.s_p3_cold_curves);
    let mut rng_sub = SplitMix64::new(cfg.s_p3_subset);
    let mut rng_null = SplitMix64::new(cfg.s_p3_null);

    let mut cold_curves = Vec::with_capacity(cfg.p3_curve_bits.len());
    for &bits in &cfg.p3_curve_bits {
        cold_curves.push(generate_prime_order_curve(bits, &mut rng_cold));
    }

    // Aggregates for Panel 3 Lagrange (per target across all 35 x 5 = 175 instances)
    let mut lag_k_contig_deg_r = Vec::new();
    let mut lag_k_contig_dens = Vec::new();
    let mut lag_k_contig_ge_m2 = 0usize;

    let mut lag_k_rand_deg_r = Vec::new();
    let mut lag_k_rand_dens = Vec::new();
    let mut lag_k_rand_ge_m2 = 0usize;

    let mut lag_lsb_deg_r = Vec::new();
    let mut lag_lsb_dens = Vec::new();
    let mut lag_lsb_ge_m2 = 0usize;

    let mut lag_msb_deg_r = Vec::new();
    let mut lag_msb_dens = Vec::new();
    let mut lag_msb_ge_m2 = 0usize;

    let mut lag_null_deg_r = Vec::new();
    let mut lag_null_dens = Vec::new();
    let mut lag_null_ge_m2 = 0usize;

    // Per-M summaries
    let mut p3_lag_by_m_k: Vec<Vec<f64>> = vec![Vec::new(); cfg.p3_lagrange_ms.len()];
    let mut p3_lag_by_m_dens: Vec<Vec<f64>> = vec![Vec::new(); cfg.p3_lagrange_ms.len()];
    let mut p3_lag_by_m_null_dens: Vec<Vec<f64>> = vec![Vec::new(); cfg.p3_lagrange_ms.len()];

    // Aggregates for Panel 3 Pade (35 x 4 = 140 instances each)
    let mut pade_contig_ge_m2 = 0usize;
    let mut pade_rand_ge_m2 = 0usize;
    let mut pade_null_ge_m2 = 0usize;
    let mut pade_bool_ge_m2 = 0usize;
    let mut pade_contig_ratios = Vec::new();
    let mut pade_rand_ratios = Vec::new();
    let mut pade_null_ratios = Vec::new();
    let mut pade_by_m_ratios: Vec<Vec<f64>> = vec![Vec::new(); cfg.p3_pade_ms.len()];
    let mut pade_by_m_null_ratios: Vec<Vec<f64>> = vec![Vec::new(); cfg.p3_pade_ms.len()];
    let mut pade_min_slack_contig = i64::MAX;
    let mut pade_min_slack_rand = i64::MAX;

    // Aggregates for Panel 3 Algebraic Immunity (35 x 3 x 2 = 210 instances)
    let mut ai_lsb_exact = 0usize;
    let mut ai_msb_exact = 0usize;
    let mut ai_lsb_ratios = Vec::new();
    let mut ai_msb_ratios = Vec::new();
    let mut ai_by_m_lsb: Vec<Vec<f64>> = vec![Vec::new(); cfg.p3_ai_ms.len()];
    let mut ai_by_m_msb: Vec<Vec<f64>> = vec![Vec::new(); cfg.p3_ai_ms.len()];

    let max_m = *cfg.p3_lagrange_ms.iter().max().unwrap();

    for curve in &cold_curves {
        let mut tmp_c = CostCounter::default();
        let half = (curve.order - 1) / 2;
        let msb_cut = half / 2;

        // 1. Precompute contiguous scalar run k = 1..=max_m
        let mut xs_contig = Vec::with_capacity(max_m);
        let mut ys_contig = Vec::with_capacity(max_m);
        let mut cur = Point::Inf;
        for k in 1..=max_m {
            cur = curve.add(cur, curve.gen_point(), &mut tmp_c);
            let Point::Aff(cx, _) = cur else {
                panic!("unexpected Inf");
            };
            xs_contig.push(cx);
            ys_contig.push((k as u64) % curve.p);
        }

        // 2. Sample max_m distinct random scalars in [1, half]
        let mut ks_rand = Vec::with_capacity(max_m);
        while ks_rand.len() < max_m {
            let k = 1 + rng_sub.next_range(half);
            if !ks_rand.contains(&k) {
                ks_rand.push(k);
            }
        }
        let mut xs_rand = Vec::with_capacity(max_m);
        let mut ys_rand = Vec::with_capacity(max_m);
        let mut ys_lsb = Vec::with_capacity(max_m);
        let mut ys_msb = Vec::with_capacity(max_m);
        for &k in &ks_rand {
            let pt = curve.scalar_mul(k, curve.gen_point(), &mut tmp_c);
            let Point::Aff(cx, _) = pt else {
                panic!("unexpected Inf");
            };
            xs_rand.push(cx);
            ys_rand.push(k % curve.p);
            ys_lsb.push(k & 1);
            ys_msb.push(u64::from(k > msb_cut));
        }

        // Lagrange sweeps across M in {32, 64, 128, 256, 512}
        for (mi, &m) in cfg.p3_lagrange_ms.iter().enumerate() {
            let fc = interpolate_newton(&xs_contig[..m], &ys_contig[..m], curve.p, &mut tmp_c);
            let fr = interpolate_newton(&xs_rand[..m], &ys_rand[..m], curve.p, &mut tmp_c);
            let fl = interpolate_newton(&xs_rand[..m], &ys_lsb[..m], curve.p, &mut tmp_c);
            let fm = interpolate_newton(&xs_rand[..m], &ys_msb[..m], curve.p, &mut tmp_c);

            // Matched uniform-random permutation null on the exact same x-coordinates and y-values
            let mut ys_shuf = ys_rand[..m].to_vec();
            rng_null.shuffle(&mut ys_shuf);
            let fnul = interpolate_newton(&xs_rand[..m], &ys_shuf, curve.p, &mut tmp_c);

            let denom_d = (m - 1) as f64;
            let denom_m = m as f64;

            lag_k_contig_deg_r.push(fc.deg() as f64 / denom_d);
            lag_k_contig_dens.push(fc.support_size() as f64 / denom_m);
            if fc.deg() + 2 >= m {
                lag_k_contig_ge_m2 += 1;
            }

            lag_k_rand_deg_r.push(fr.deg() as f64 / denom_d);
            lag_k_rand_dens.push(fr.support_size() as f64 / denom_m);
            if fr.deg() + 2 >= m {
                lag_k_rand_ge_m2 += 1;
            }

            lag_lsb_deg_r.push(fl.deg() as f64 / denom_d);
            lag_lsb_dens.push(fl.support_size() as f64 / denom_m);
            if fl.deg() + 2 >= m {
                lag_lsb_ge_m2 += 1;
            }

            lag_msb_deg_r.push(fm.deg() as f64 / denom_d);
            lag_msb_dens.push(fm.support_size() as f64 / denom_m);
            if fm.deg() + 2 >= m {
                lag_msb_ge_m2 += 1;
            }

            lag_null_deg_r.push(fnul.deg() as f64 / denom_d);
            lag_null_dens.push(fnul.support_size() as f64 / denom_m);
            if fnul.deg() + 2 >= m {
                lag_null_ge_m2 += 1;
            }

            p3_lag_by_m_k[mi].push(fc.deg() as f64 / denom_d);
            p3_lag_by_m_dens[mi].push(fc.support_size() as f64 / denom_m);
            p3_lag_by_m_null_dens[mi].push(fnul.support_size() as f64 / denom_m);
        }

        // Pade rational complexity sweeps across M in {32, 64, 128, 256}
        for (pi, &m) in cfg.p3_pade_ms.iter().enumerate() {
            let pr_c = pade_reconstruct(&xs_contig[..m], &ys_contig[..m], curve.p, &mut tmp_c);
            let pr_r = pade_reconstruct(&xs_rand[..m], &ys_rand[..m], curve.p, &mut tmp_c);
            let mut ys_shuf = ys_rand[..m].to_vec();
            rng_null.shuffle(&mut ys_shuf);
            let pr_n = pade_reconstruct(&xs_rand[..m], &ys_shuf, curve.p, &mut tmp_c);
            assert!(pr_c.verified && pr_r.verified && pr_n.verified);

            let slack_c = (pr_c.total_deg as i64) - ((m - 2) as i64);
            let slack_r = (pr_r.total_deg as i64) - ((m - 2) as i64);
            pade_min_slack_contig = pade_min_slack_contig.min(slack_c);
            pade_min_slack_rand = pade_min_slack_rand.min(slack_r);

            if pr_c.total_deg + 2 >= m {
                pade_contig_ge_m2 += 1;
            }
            if pr_r.total_deg + 2 >= m {
                pade_rand_ge_m2 += 1;
            }
            if pr_n.total_deg + 2 >= m {
                pade_null_ge_m2 += 1;
            }
            let rc = pr_c.total_deg as f64 / ((m - 1) as f64);
            let rr = pr_r.total_deg as f64 / ((m - 1) as f64);
            let rn = pr_n.total_deg as f64 / ((m - 1) as f64);
            pade_contig_ratios.push(rc);
            pade_rand_ratios.push(rr);
            pade_null_ratios.push(rn);
            pade_by_m_ratios[pi].push(rc);
            pade_by_m_null_ratios[pi].push(rn);

            if m == 64 {
                let pr_l = pade_reconstruct(&xs_rand[..m], &ys_lsb[..m], curve.p, &mut tmp_c);
                let pr_m = pade_reconstruct(&xs_rand[..m], &ys_msb[..m], curve.p, &mut tmp_c);
                assert!(pr_l.verified && pr_m.verified);
                if pr_l.total_deg + 2 >= m {
                    pade_bool_ge_m2 += 1;
                }
                if pr_m.total_deg + 2 >= m {
                    pade_bool_ge_m2 += 1;
                }
            }
        }

        // Exact Algebraic Immunity sweeps across M in {64, 128, 256}
        for (ai_idx, &m) in cfg.p3_ai_ms.iter().enumerate() {
            let ai_l = algebraic_immunity_exact(&xs_rand[..m], &ys_lsb[..m], curve.p, &mut tmp_c);
            let ai_m = algebraic_immunity_exact(&xs_rand[..m], &ys_msb[..m], curve.p, &mut tmp_c);
            if ai_l.exact_match && ai_l.ai_deg == ai_l.s0_len.min(ai_l.s1_len) {
                ai_lsb_exact += 1;
            }
            if ai_m.exact_match && ai_m.ai_deg == ai_m.s0_len.min(ai_m.s1_len) {
                ai_msb_exact += 1;
            }
            let rl = ai_l.ai_deg as f64 / (m as f64);
            let rm = ai_m.ai_deg as f64 / (m as f64);
            ai_lsb_ratios.push(rl);
            ai_msb_ratios.push(rm);
            ai_by_m_lsb[ai_idx].push(rl);
            ai_by_m_msb[ai_idx].push(rm);
        }
    }

    // Two-sample Z-scores vs matched uniform-random permutation null
    let z_deg_contig = two_sample_z(&lag_k_contig_deg_r, &lag_null_deg_r);
    let z_deg_rand = two_sample_z(&lag_k_rand_deg_r, &lag_null_deg_r);
    let z_deg_lsb = two_sample_z(&lag_lsb_deg_r, &lag_null_deg_r);
    let z_deg_msb = two_sample_z(&lag_msb_deg_r, &lag_null_deg_r);
    let z_dens_contig = two_sample_z(&lag_k_contig_dens, &lag_null_dens);
    let z_dens_rand = two_sample_z(&lag_k_rand_dens, &lag_null_dens);
    let z_dens_lsb = two_sample_z(&lag_lsb_dens, &lag_null_dens);
    let z_dens_msb = two_sample_z(&lag_msb_dens, &lag_null_dens);
    let z_pade_contig = two_sample_z(&pade_contig_ratios, &pade_null_ratios);
    let z_pade_rand = two_sample_z(&pade_rand_ratios, &pade_null_ratios);

    let max_abs_z_lag = [
        z_deg_contig,
        z_deg_rand,
        z_deg_lsb,
        z_deg_msb,
        z_dens_contig,
        z_dens_rand,
        z_dens_lsb,
        z_dens_msb,
    ]
    .iter()
    .map(|z| z.abs())
    .fold(0.0f64, f64::max);

    // ------------------------------------------------------------------------
    // PANEL 4: End-to-End Live Solver Comparison (21 Curves, 12b..18b)
    // ------------------------------------------------------------------------
    let mut rng_tgt = SplitMix64::new(cfg.s_p4_targets);
    let mut rng_rho = SplitMix64::new(cfg.s_p4_rho);
    let mut rng_pl = SplitMix64::new(cfg.s_p4_planted);

    let mut p4_rows_json = Vec::new();
    let mut p4_log_n = Vec::new();
    let mut p4_rho_fmul = Vec::new();
    let mut p4_rho_ops30 = Vec::new();
    let mut p4_rho_ns = Vec::new();
    let mut p4_lag_fmul = Vec::new();
    let mut p4_lag_ops30 = Vec::new();
    let mut p4_lag_ns = Vec::new();
    let mut p4_pade_fmul = Vec::new();
    let mut p4_pade_ops30 = Vec::new();
    let mut p4_pade_ns = Vec::new();
    let mut p4_pl_eval_fmul = Vec::new();
    let mut p4_pl_eval_ops30 = Vec::new();
    let mut p4_pl_fit_ops30 = Vec::new();
    let mut p4_pl_eval_ns = Vec::new();

    let mut total_rho_verified = 0usize;
    let mut total_lag_verified = 0usize;
    let mut total_pade_verified = 0usize;
    let mut total_planted_verified = 0usize;
    let mut total_probes_failed_lag = 0usize;
    let mut total_probes_failed_pade = 0usize;
    let mut max_rho_peak_bytes = 0usize;
    let mut bits18_rho_over_planted_ops30 = Vec::new();
    let mut bits18_lag_over_rho_ops30 = Vec::new();
    let mut bits18_pade_over_rho_ops30 = Vec::new();

    for (row_idx, &ci) in cfg.p4_curve_indices.iter().enumerate() {
        let curve = cold_curves[ci];
        let mut tmp_c = CostCounter::default();
        let half = (curve.order - 1) / 2;

        // Primary target in [half/4, 3*half/4] for low-variance fair O(N) comparison
        let k_primary = (half / 4) + rng_tgt.next_range(half / 2);
        let q_primary = curve.scalar_mul(k_primary, curve.gen_point(), &mut tmp_c);

        // 1. <-1>-Pollard rho (W=16) across 4 targets/curve
        let mut rho_fmul_sum = 0u64;
        let mut rho_ops30_sum = 0u64;
        let mut rho_ns_sum = 0u64;
        for t_i in 0..cfg.rho_targets_per_curve {
            let kt = if t_i == 0 {
                k_primary
            } else {
                2 + rng_tgt.next_range(curve.order - 3)
            };
            let qt = curve.scalar_mul(kt, curve.gen_point(), &mut tmp_c);
            let res = solve_rho_neg_w16(&curve, qt, rng_rho.next_u64());
            assert!(res.verified && (res.k_rec == kt));
            total_rho_verified += 1;
            rho_fmul_sum += res.fmul;
            rho_ops30_sum += res.ops30;
            rho_ns_sum += res.wall_ns;
            max_rho_peak_bytes = max_rho_peak_bytes.max(res.peak_bytes);
        }
        let rho_fmul_mean = (rho_fmul_sum as f64) / (cfg.rho_targets_per_curve as f64);
        let rho_ops30_mean = (rho_ops30_sum as f64) / (cfg.rho_targets_per_curve as f64);
        let rho_ns_mean = (rho_ns_sum as f64) / (cfg.rho_targets_per_curve as f64);

        // 2. lagrange_interp_solver
        let lag_res = solve_interp_or_pade(&curve, q_primary, &cfg.interp_probe_sizes, false);
        assert!(lag_res.verified && lag_res.k_rec == k_primary);
        total_lag_verified += 1;
        total_probes_failed_lag += lag_res.probes_failed;

        // 3. pade_rational_solver
        let pade_res = solve_interp_or_pade(&curve, q_primary, &cfg.interp_probe_sizes, true);
        assert!(pade_res.verified && pade_res.k_rec == k_primary);
        total_pade_verified += 1;
        total_probes_failed_pade += pade_res.probes_failed;

        // 4. planted_rational_control (deg 4/4, M = 10 samples -> O(1) evaluation)
        let (pp, qp) = random_coprime_rational(4, 4, curve.p, &mut rng_pl);
        let xs_pl = sample_distinct_fp(10, curve.p, &mut rng_pl, &|x| {
            qp.eval(x, curve.p, &mut CostCounter::default()) == 0
        });
        let ys_pl: Vec<u64> = xs_pl
            .iter()
            .map(|&x| {
                fp_mul_raw(
                    pp.eval(x, curve.p, &mut tmp_c),
                    fp_inv_raw(qp.eval(x, curve.p, &mut tmp_c), curve.p),
                    curve.p,
                )
            })
            .collect();
        let mut c_fit = CostCounter::default();
        let pr = pade_reconstruct(&xs_pl, &ys_pl, curve.p, &mut c_fit);
        assert!(pr.verified && pr.p_poly == pp && pr.q_poly == qp);

        let eval_xs = sample_distinct_fp(64, curve.p, &mut rng_pl, &|x| {
            qp.eval(x, curve.p, &mut CostCounter::default()) == 0 || xs_pl.contains(&x)
        });
        let mut c_ev = CostCounter::default();
        let t_ev = Instant::now();
        let mut ev_ok = true;
        for &hx in &eval_xs {
            let pv = pr.p_poly.eval(hx, curve.p, &mut c_ev);
            let qv = pr.q_poly.eval(hx, curve.p, &mut c_ev);
            let pred = fp_mul(pv, fp_inv(qv, curve.p, &mut c_ev), curve.p, &mut c_ev);
            let truth = fp_mul_raw(
                pp.eval(hx, curve.p, &mut tmp_c),
                fp_inv_raw(qp.eval(hx, curve.p, &mut tmp_c), curve.p),
                curve.p,
            );
            if pred != truth {
                ev_ok = false;
            }
        }
        let ev_ns_mean = (t_ev.elapsed().as_nanos() as f64) / 64.0;
        assert!(ev_ok);
        total_planted_verified += 1;

        let pl_eval_fmul = (c_ev.fmul as f64) / 64.0;
        let pl_eval_ops30 = (c_ev.ops30() as f64) / 64.0;

        p4_log_n.push((curve.order as f64).log2());
        p4_rho_fmul.push(rho_fmul_mean.log2());
        p4_rho_ops30.push(rho_ops30_mean.log2());
        p4_rho_ns.push(rho_ns_mean.max(1.0).log2());
        p4_lag_fmul.push((lag_res.fmul as f64).log2());
        p4_lag_ops30.push((lag_res.ops30 as f64).log2());
        p4_lag_ns.push((lag_res.wall_ns.max(1) as f64).log2());
        p4_pade_fmul.push((pade_res.fmul as f64).log2());
        p4_pade_ops30.push((pade_res.ops30 as f64).log2());
        p4_pade_ns.push((pade_res.wall_ns.max(1) as f64).log2());
        p4_pl_eval_fmul.push(pl_eval_fmul.log2());
        p4_pl_eval_ops30.push(pl_eval_ops30.log2());
        p4_pl_fit_ops30.push((c_fit.ops30() as f64).log2());
        p4_pl_eval_ns.push(ev_ns_mean.max(1.0).log2());

        if curve.bits == 18 {
            bits18_rho_over_planted_ops30.push(rho_ops30_mean / pl_eval_ops30);
            bits18_lag_over_rho_ops30.push((lag_res.ops30 as f64) / rho_ops30_mean);
            bits18_pade_over_rho_ops30.push((pade_res.ops30 as f64) / rho_ops30_mean);
        }

        p4_rows_json.push(format!(
            "{{\"idx\":{},\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"rho_fmul\":{:.1},\"rho_ops30\":{:.1},\"rho_wall_ns\":{:.1},\"lag_fmul\":{},\"lag_ops30\":{},\"lag_wall_ns\":{},\"lag_samples\":{},\"lag_probes_failed\":{},\"pade_fmul\":{},\"pade_ops30\":{},\"pade_wall_ns\":{},\"pade_probes_failed\":{},\"planted_fit_ops30\":{},\"planted_eval_fmul\":{:.1},\"planted_eval_ops30\":{:.1},\"planted_eval_ns\":{:.1}}}",
            row_idx, ci, curve.bits, curve.p, curve.order,
            rho_fmul_mean, rho_ops30_mean, rho_ns_mean,
            lag_res.fmul, lag_res.ops30, lag_res.wall_ns, lag_res.samples_collected, lag_res.probes_failed,
            pade_res.fmul, pade_res.ops30, pade_res.wall_ns, pade_res.probes_failed,
            c_fit.ops30(), pl_eval_fmul, pl_eval_ops30, ev_ns_mean
        ));
    }

    // t_{0.975, df=19} = 2.093024
    let t19 = 2.093024;
    let ols_fmt = |fit: OlsFit| -> String {
        format!(
            "{{\"slope\":{:.6},\"intercept\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"r_squared\":{:.6}}}",
            fit.slope, fit.intercept, fit.ci95_lo, fit.ci95_hi, fit.r_squared
        )
    };

    let ols_rho_fmul = ols_fit(&p4_log_n, &p4_rho_fmul, t19);
    let ols_lag_fmul = ols_fit(&p4_log_n, &p4_lag_fmul, t19);
    let ols_pade_fmul = ols_fit(&p4_log_n, &p4_pade_fmul, t19);
    let ols_pl_fmul = ols_fit(&p4_log_n, &p4_pl_eval_fmul, t19);

    let ols_rho_ops30 = ols_fit(&p4_log_n, &p4_rho_ops30, t19);
    let ols_lag_ops30 = ols_fit(&p4_log_n, &p4_lag_ops30, t19);
    let ols_pade_ops30 = ols_fit(&p4_log_n, &p4_pade_ops30, t19);
    let ols_pl_ops30 = ols_fit(&p4_log_n, &p4_pl_eval_ops30, t19);
    let ols_pl_fit_ops30 = ols_fit(&p4_log_n, &p4_pl_fit_ops30, t19);

    let ols_rho_ns = ols_fit(&p4_log_n, &p4_rho_ns, t19);
    let ols_lag_ns = ols_fit(&p4_log_n, &p4_lag_ns, t19);
    let ols_pade_ns = ols_fit(&p4_log_n, &p4_pade_ns, t19);
    let ols_pl_ns = ols_fit(&p4_log_n, &p4_pl_eval_ns, t19);

    let p3_lag_by_m_json: Vec<String> = cfg
        .p3_lagrange_ms
        .iter()
        .enumerate()
        .map(|(i, &m)| {
            format!(
                "{{\"m\":{},\"mean_deg_ratio\":{:.6},\"mean_density\":{:.6},\"mean_null_density\":{:.6}}}",
                m,
                mean_and_var(&p3_lag_by_m_k[i]).0,
                mean_and_var(&p3_lag_by_m_dens[i]).0,
                mean_and_var(&p3_lag_by_m_null_dens[i]).0
            )
        })
        .collect();

    let p3_pade_by_m_json: Vec<String> = cfg
        .p3_pade_ms
        .iter()
        .enumerate()
        .map(|(i, &m)| {
            format!(
                "{{\"m\":{},\"mean_pade_ratio\":{:.6},\"mean_null_pade_ratio\":{:.6}}}",
                m,
                mean_and_var(&pade_by_m_ratios[i]).0,
                mean_and_var(&pade_by_m_null_ratios[i]).0
            )
        })
        .collect();

    let p3_ai_by_m_json: Vec<String> = cfg
        .p3_ai_ms
        .iter()
        .enumerate()
        .map(|(i, &m)| {
            format!(
                "{{\"m\":{},\"mean_ai_lsb_ratio\":{:.6},\"mean_ai_msb_ratio\":{:.6}}}",
                m,
                mean_and_var(&ai_by_m_lsb[i]).0,
                mean_and_var(&ai_by_m_msb[i]).0
            )
        })
        .collect();

    let total_wall_s = t_total.elapsed().as_secs_f64();
    let n_lag_inst = cold_curves.len() * cfg.p3_lagrange_ms.len();
    let n_pade_inst = cold_curves.len() * cfg.p3_pade_ms.len();
    let n_ai_inst = cold_curves.len() * cfg.p3_ai_ms.len();

    format!(
        "{{\n  \"study_id\": \"PRIME-INTERPOLATION-DEGREE-LANGE-WINTERHOF-PADE-20261225\",\n  \"total_wall_s\": {:.4},\n  \"panel1_summary\": {{\n    \"total_primes\": {},\n    \"additive_exact\": {},\n    \"additive_holdout_ok\": {},\n    \"additive_holdout_total\": {},\n    \"rational_exact\": {},\n    \"rational_holdout_ok\": {},\n    \"rational_holdout_total\": {},\n    \"rational_mean_fit_ops30\": {:.2},\n    \"rational_mean_eval_ops30\": {:.2},\n    \"sparse_exact\": {},\n    \"sparse_holdout_ok\": {},\n    \"sparse_holdout_total\": {},\n    \"ref_20b_rho_ops30\": {},\n    \"ref_20b_planted_eval_ops30\": {},\n    \"ref_20b_speedup_ops30\": {:.2}\n  }},\n  \"panel2_summary\": {{\n    \"fpstar_primes_total\": {},\n    \"fpstar_exact_matches\": {},\n    \"ec_curves_total\": {},\n    \"ec_deg_ge_m_minus_2\": {},\n    \"ec_pade_ge_m_minus_2\": {},\n    \"ec_mean_deg_ratio\": {:.6},\n    \"ec_mean_density\": {:.6}\n  }},\n  \"panel3_summary\": {{\n    \"total_curves\": {},\n    \"lagrange_instances_per_target\": {},\n    \"k_contig_ge_m_minus_2\": {},\n    \"k_rand_ge_m_minus_2\": {},\n    \"lsb_ge_m_minus_2\": {},\n    \"msb_ge_m_minus_2\": {},\n    \"null_ge_m_minus_2\": {},\n    \"mean_deg_ratio_k_contig\": {:.6},\n    \"mean_deg_ratio_k_rand\": {:.6},\n    \"mean_deg_ratio_lsb\": {:.6},\n    \"mean_deg_ratio_msb\": {:.6},\n    \"mean_deg_ratio_null\": {:.6},\n    \"mean_density_k_contig\": {:.6},\n    \"mean_density_k_rand\": {:.6},\n    \"mean_density_lsb\": {:.6},\n    \"mean_density_msb\": {:.6},\n    \"mean_density_null\": {:.6},\n    \"z_deg_contig\": {:.4},\n    \"z_deg_rand\": {:.4},\n    \"z_deg_lsb\": {:.4},\n    \"z_deg_msb\": {:.4},\n    \"z_dens_contig\": {:.4},\n    \"z_dens_rand\": {:.4},\n    \"z_dens_lsb\": {:.4},\n    \"z_dens_msb\": {:.4},\n    \"max_abs_z_lagrange\": {:.4},\n    \"pade_instances_per_target\": {},\n    \"pade_contig_ge_m_minus_2\": {},\n    \"pade_rand_ge_m_minus_2\": {},\n    \"pade_null_ge_m_minus_2\": {},\n    \"pade_bool_m64_total\": {},\n    \"pade_bool_m64_ge_m_minus_2\": {},\n    \"pade_min_slack_contig\": {},\n    \"pade_min_slack_rand\": {},\n    \"mean_pade_ratio_contig\": {:.6},\n    \"mean_pade_ratio_rand\": {:.6},\n    \"mean_pade_ratio_null\": {:.6},\n    \"z_pade_contig\": {:.4},\n    \"z_pade_rand\": {:.4},\n    \"ai_instances_per_predicate\": {},\n    \"ai_lsb_exact\": {},\n    \"ai_msb_exact\": {},\n    \"mean_ai_lsb_ratio\": {:.6},\n    \"mean_ai_msb_ratio\": {:.6},\n    \"lagrange_by_m\": [{}],\n    \"pade_by_m\": [{}],\n    \"ai_by_m\": [{}]\n  }},\n  \"panel4_summary\": {{\n    \"total_curves\": {},\n    \"total_rho_verified\": {},\n    \"total_lagrange_verified\": {},\n    \"total_pade_verified\": {},\n    \"total_planted_verified\": {},\n    \"total_probes_failed_lagrange\": {},\n    \"total_probes_failed_pade\": {},\n    \"max_rho_peak_bytes\": {},\n    \"bits18_mean_rho_over_planted_ops30\": {:.2},\n    \"bits18_mean_lag_over_rho_ops30\": {:.2},\n    \"bits18_mean_pade_over_rho_ops30\": {:.2},\n    \"ols_fmul\": {{\n      \"rho_neg_w16\": {},\n      \"lagrange_interp_solver\": {},\n      \"pade_rational_solver\": {},\n      \"planted_rational_eval\": {}\n    }},\n    \"ols_ops30\": {{\n      \"rho_neg_w16\": {},\n      \"lagrange_interp_solver\": {},\n      \"pade_rational_solver\": {},\n      \"planted_rational_eval\": {},\n      \"planted_rational_fit\": {}\n    }},\n    \"ols_wall_ns\": {{\n      \"rho_neg_w16\": {},\n      \"lagrange_interp_solver\": {},\n      \"pade_rational_solver\": {},\n      \"planted_rational_eval\": {}\n    }}\n  }},\n  \"panel1_rows\": [\n    {}\n  ],\n  \"panel2_fpstar_rows\": [\n    {}\n  ],\n  \"panel2_ec_rows\": [\n    {}\n  ],\n  \"panel4_rows\": [\n    {}\n  ]\n}}\n",
        total_wall_s,
        cfg.p1_control_bits.len(),
        p1_add_exact,
        p1_add_holdout_ok,
        p1_add_holdout_tot,
        p1_rat_exact,
        p1_rat_holdout_ok,
        p1_rat_holdout_tot,
        (p1_rat_fit_ops30_sum as f64) / (cfg.p1_control_bits.len() as f64),
        (p1_rat_eval_ops30_sum as f64) / (cfg.p1_control_bits.len() as f64),
        p1_sparse_exact,
        p1_sparse_holdout_ok,
        p1_sparse_holdout_tot,
        rho20.ops30,
        c_eval20.ops30(),
        speedup_20b_ops30,
        cfg.p2_fpstar_primes.len(),
        p2_fpstar_exact_matches,
        cfg.p2_small_curve_bits.len(),
        p2_ec_deg_ge_m2,
        p2_ec_pade_ge_m2,
        mean_and_var(&p2_ec_deg_ratios).0,
        mean_and_var(&p2_ec_densities).0,
        cold_curves.len(),
        n_lag_inst,
        lag_k_contig_ge_m2,
        lag_k_rand_ge_m2,
        lag_lsb_ge_m2,
        lag_msb_ge_m2,
        lag_null_ge_m2,
        mean_and_var(&lag_k_contig_deg_r).0,
        mean_and_var(&lag_k_rand_deg_r).0,
        mean_and_var(&lag_lsb_deg_r).0,
        mean_and_var(&lag_msb_deg_r).0,
        mean_and_var(&lag_null_deg_r).0,
        mean_and_var(&lag_k_contig_dens).0,
        mean_and_var(&lag_k_rand_dens).0,
        mean_and_var(&lag_lsb_dens).0,
        mean_and_var(&lag_msb_dens).0,
        mean_and_var(&lag_null_dens).0,
        z_deg_contig,
        z_deg_rand,
        z_deg_lsb,
        z_deg_msb,
        z_dens_contig,
        z_dens_rand,
        z_dens_lsb,
        z_dens_msb,
        max_abs_z_lag,
        n_pade_inst,
        pade_contig_ge_m2,
        pade_rand_ge_m2,
        pade_null_ge_m2,
        cold_curves.len() * 2,
        pade_bool_ge_m2,
        pade_min_slack_contig,
        pade_min_slack_rand,
        mean_and_var(&pade_contig_ratios).0,
        mean_and_var(&pade_rand_ratios).0,
        mean_and_var(&pade_null_ratios).0,
        z_pade_contig,
        z_pade_rand,
        n_ai_inst,
        ai_lsb_exact,
        ai_msb_exact,
        mean_and_var(&ai_lsb_ratios).0,
        mean_and_var(&ai_msb_ratios).0,
        p3_lag_by_m_json.join(", "),
        p3_pade_by_m_json.join(", "),
        p3_ai_by_m_json.join(", "),
        cfg.p4_curve_indices.len(),
        total_rho_verified,
        total_lag_verified,
        total_pade_verified,
        total_planted_verified,
        total_probes_failed_lag,
        total_probes_failed_pade,
        max_rho_peak_bytes,
        mean_and_var(&bits18_rho_over_planted_ops30).0,
        mean_and_var(&bits18_lag_over_rho_ops30).0,
        mean_and_var(&bits18_pade_over_rho_ops30).0,
        ols_fmt(ols_rho_fmul),
        ols_fmt(ols_lag_fmul),
        ols_fmt(ols_pade_fmul),
        ols_fmt(ols_pl_fmul),
        ols_fmt(ols_rho_ops30),
        ols_fmt(ols_lag_ops30),
        ols_fmt(ols_pade_ops30),
        ols_fmt(ols_pl_ops30),
        ols_fmt(ols_pl_fit_ops30),
        ols_fmt(ols_rho_ns),
        ols_fmt(ols_lag_ns),
        ols_fmt(ols_pade_ns),
        ols_fmt(ols_pl_ns),
        p1_rows_json.join(",\n    "),
        p2_fpstar_rows.join(",\n    "),
        p2_ec_rows.join(",\n    "),
        p4_rows_json.join(",\n    ")
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            _ => i += 1,
        }
    }
    let seeds_file = seeds_path.expect("usage: prime_interp_lw_pade --seeds <SEEDS.json> --out <results.json>");
    let out_file = out_path.expect("usage: prime_interp_lw_pade --seeds <SEEDS.json> --out <results.json>");

    let seeds_text = fs::read_to_string(&seeds_file).expect("failed to read SEEDS.json");
    let cfg = parse_seeds(&seeds_text);
    let json_out = run_study(&cfg);

    if let Some(parent) = out_file.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_file, &json_out).expect("failed to write results.json");
    println!(
        "Wrote {} ({} bytes)",
        out_file.display(),
        json_out.len()
    );
}

// ============================================================================
// 8. Comprehensive Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_newton_interpolation_exact_and_sparse() {
        let p = 65521u64;
        let mut rng = SplitMix64::new(12345);
        let mut c = CostCounter::default();
        let poly = Poly::from_coeffs(vec![7, 0, 0, 19, 0, 0, 0, 42, 0, 101], p);
        let xs = sample_distinct_fp(64, p, &mut rng, &|_| false);
        let ys: Vec<u64> = xs.iter().map(|&x| poly.eval(x, p, &mut c)).collect();
        let rec = interpolate_newton(&xs, &ys, p, &mut c);
        assert_eq!(rec, poly);
        assert_eq!(rec.deg(), 9);
        assert_eq!(rec.support_size(), 4);
    }

    #[test]
    fn test_pade_exact_rational_recovery() {
        let p = 65521u64;
        let mut rng = SplitMix64::new(77777);
        let mut c = CostCounter::default();
        for deg_p in 1..=4 {
            for deg_q in 1..=4 {
                let (pp, qp) = random_coprime_rational(deg_p, deg_q, p, &mut rng);
                let xs = sample_distinct_fp(deg_p + deg_q + 2, p, &mut rng, &|x| {
                    qp.eval(x, p, &mut CostCounter::default()) == 0
                });
                let ys: Vec<u64> = xs
                    .iter()
                    .map(|&x| {
                        fp_mul_raw(
                            pp.eval(x, p, &mut c),
                            fp_inv_raw(qp.eval(x, p, &mut c), p),
                            p,
                        )
                    })
                    .collect();
                let pr = pade_reconstruct(&xs, &ys, p, &mut c);
                assert!(pr.verified);
                assert_eq!(pr.total_deg, deg_p + deg_q);
                assert_eq!(pr.p_poly, pp);
                assert_eq!(pr.q_poly, qp);
            }
        }
    }

    #[test]
    fn test_fpstar_index_polynomial_closed_form() {
        let mut c = CostCounter::default();
        for &p in &[17u64, 53, 101, 131] {
            let g = smallest_primitive_root(p);
            let cf1 = fpstar_index_poly_closed_form(p, g);
            let cf0 = fpstar_index_poly_zero_based(p, g);
            let mut xs = Vec::new();
            let mut ys1 = Vec::new();
            let mut ys0 = Vec::new();
            let mut cur = 1u64;
            for k in 1..p {
                cur = fp_mul_raw(cur, g, p);
                xs.push(cur);
                ys1.push(k);
                ys0.push(if k == p - 1 { 0 } else { k });
            }
            let lag1 = interpolate_newton(&xs, &ys1, p, &mut c);
            let lag0 = interpolate_newton(&xs, &ys0, p, &mut c);
            assert_eq!(lag1, cf1);
            assert_eq!(lag0, cf0);
            assert_eq!(lag1.deg(), (p - 2) as usize);
            assert_eq!(lag1.support_size(), (p - 2) as usize);
            assert_eq!(lag0.support_size(), (p - 1) as usize);
        }
    }

    #[test]
    fn test_algebraic_immunity_exact_vandermonde() {
        let p = 4099u64;
        let mut rng = SplitMix64::new(98765);
        let mut c = CostCounter::default();
        let xs = sample_distinct_fp(64, p, &mut rng, &|_| false);
        let bits: Vec<u64> = (0..64).map(|i| (i & 1) as u64).collect();
        let ai = algebraic_immunity_exact(&xs, &bits, p, &mut c);
        assert!(ai.exact_match);
        assert_eq!(ai.s0_len, 32);
        assert_eq!(ai.s1_len, 32);
        assert_eq!(ai.ai_deg, 32);
    }

    #[test]
    fn test_curve_half_abscissas_distinct_and_solvers_exact() {
        let mut rng = SplitMix64::new(20261225);
        let mut c = CostCounter::default();
        let curve = generate_prime_order_curve(12, &mut rng);
        let half = ((curve.order - 1) / 2) as usize;
        let mut xs = Vec::with_capacity(half);
        let mut cur = Point::Inf;
        for _ in 1..=half {
            cur = curve.add(cur, curve.gen_point(), &mut c);
            let Point::Aff(x, _) = cur else {
                panic!("Inf on half curve");
            };
            xs.push(x);
        }
        let mut sorted = xs.clone();
        sorted.sort_unstable();
        sorted.dedup();
        assert_eq!(sorted.len(), half);

        let k_secret = 1 + rng.next_range(curve.order - 2);
        let q = curve.scalar_mul(k_secret, curve.gen_point(), &mut c);
        let r1 = solve_rho_neg_w16(&curve, q, 424242);
        let r2 = solve_interp_or_pade(&curve, q, &[16, 32, 64], false);
        let r3 = solve_interp_or_pade(&curve, q, &[16, 32, 64], true);
        assert!(r1.verified && r1.k_rec == k_secret);
        assert!(r2.verified && r2.k_rec == k_secret);
        assert!(r3.verified && r3.k_rec == k_secret);
    }
}
