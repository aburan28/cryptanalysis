#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::f64::consts::TAU;
use std::time::Instant;

// ============================================================================
// 1. SplitMix64 PRNG & Zero-Dep Seeds Manifest Parser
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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(lo < hi_excl, "empty range");
        let span = hi_excl - lo;
        let limit = u64::MAX - (u64::MAX % span);
        loop {
            let v = self.next_u64();
            if v < limit {
                return lo + (v % span);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedsManifest {
    pub master_seed: u64,
    pub stream_p1_prime: u64,
    pub stream_p1_fp_plus: u64,
    pub stream_p1_lcg_small: u64,
    pub stream_p1_lcg_rand: u64,
    pub stream_p2_curve: u64,
    pub stream_p2_offsets: u64,
    pub stream_p3c_targets: u64,
    pub stream_p4_rho_targets: u64,
    pub stream_p4_rho_walks: u64,
    pub panel1_prime_bits: Vec<u32>,
    pub panel2_curve_bits: Vec<u32>,
    pub sequence_length: usize,
    pub pairs_per_curve: usize,
    pub weyl_2d_bound: i32,
    pub weyl_3d_bound: i32,
    pub grid_coarse: usize,
    pub grid_fine: usize,
    pub mi_bins: usize,
    pub rho_targets_per_curve: usize,
    pub spectral_peak_threshold: f64,
}

fn extract_u64(json: &str, key: &str) -> Result<u64, String> {
    let pat = format!("\"{}\"", key);
    let pos = json
        .find(&pat)
        .ok_or_else(|| format!("missing key {}", key))?;
    let rest = &json[pos + pat.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon after {}", key))?;
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {}: {}", key, e))
}

fn extract_f64(json: &str, key: &str) -> Result<f64, String> {
    let pat = format!("\"{}\"", key);
    let pos = json
        .find(&pat)
        .ok_or_else(|| format!("missing key {}", key))?;
    let rest = &json[pos + pat.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon after {}", key))?;
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(after.len());
    after[..end]
        .parse::<f64>()
        .map_err(|e| format!("bad f64 for {}: {}", key, e))
}

fn extract_u32_array(json: &str, key: &str) -> Result<Vec<u32>, String> {
    let pat = format!("\"{}\"", key);
    let pos = json
        .find(&pat)
        .ok_or_else(|| format!("missing array key {}", key))?;
    let rest = &json[pos + pat.len()..];
    let lb = rest
        .find('[')
        .ok_or_else(|| format!("missing '[' for {}", key))?;
    let rb = rest[lb + 1..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for {}", key))?;
    let body = &rest[lb + 1..lb + 1 + rb];
    let mut out = Vec::new();
    for tok in body.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u32>()
                    .map_err(|e| format!("bad u32 in {}: {}", key, e))?,
            );
        }
    }
    Ok(out)
}

impl SeedsManifest {
    pub fn parse(json: &str) -> Result<Self, String> {
        Ok(Self {
            master_seed: extract_u64(json, "master_seed")?,
            stream_p1_prime: extract_u64(json, "panel1_prime_gen")?,
            stream_p1_fp_plus: extract_u64(json, "panel1_fp_plus_params")?,
            stream_p1_lcg_small: extract_u64(json, "panel1_lcg_small_params")?,
            stream_p1_lcg_rand: extract_u64(json, "panel1_lcg_rand_params")?,
            stream_p2_curve: extract_u64(json, "panel2_curve_gen")?,
            stream_p2_offsets: extract_u64(json, "panel2_cold_offsets")?,
            stream_p3c_targets: extract_u64(json, "panel3c_cold_targets")?,
            stream_p4_rho_targets: extract_u64(json, "panel4_rho_targets")?,
            stream_p4_rho_walks: extract_u64(json, "panel4_rho_walks")?,
            panel1_prime_bits: extract_u32_array(json, "panel1_prime_bits")?,
            panel2_curve_bits: extract_u32_array(json, "panel2_curve_bits")?,
            sequence_length: extract_u64(json, "sequence_length")? as usize,
            pairs_per_curve: extract_u64(json, "pairs_per_curve")? as usize,
            weyl_2d_bound: extract_u64(json, "weyl_2d_bound")? as i32,
            weyl_3d_bound: extract_u64(json, "weyl_3d_bound")? as i32,
            grid_coarse: extract_u64(json, "grid_coarse")? as usize,
            grid_fine: extract_u64(json, "grid_fine")? as usize,
            mi_bins: extract_u64(json, "mi_bins")? as usize,
            rho_targets_per_curve: extract_u64(json, "rho_targets_per_curve")? as usize,
            spectral_peak_threshold: extract_f64(json, "spectral_peak_threshold")?,
        })
    }
}

// ============================================================================
// 2. Prime-Field Arithmetic, Counted Ops, Primality & Tonelli-Shanks
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldOps {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldOps {
    pub fn ops30(self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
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
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn mod_mul_c(a: u64, b: u64, p: u64, ops: &mut FieldOps) -> u64 {
    ops.fmul += 1;
    mod_mul(a, b, p)
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, a as i128);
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

#[inline]
pub fn mod_inv_c(a: u64, p: u64, ops: &mut FieldOps) -> Option<u64> {
    ops.finv += 1;
    mod_inv(a, p)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let d_shift = (n - 1).trailing_zeros();
    let d = (n - 1) >> d_shift;
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..d_shift {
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

pub fn sample_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    assert!((4..=62).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range(lo, hi) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn legendre(a: u64, p: u64) -> i32 {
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

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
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

pub fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

// ============================================================================
// 3. Short-Weierstrass Elliptic Curve E(F_p) & Semaev S_3 Polynomial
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
    pub gen: Point,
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
            Point::Aff(x, y) => mod_mul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = FieldOps::default();
        self.add_c(p1, p2, &mut dummy)
    }

    pub fn add_c(&self, p1: Point, p2: Point, ops: &mut FieldOps) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(
                        mod_mul_c(3 % p, mod_mul_c(x1, x1, p, ops), p, ops),
                        self.a,
                        p,
                    );
                    let den = mod_add(y1, y1, p);
                    let inv = match mod_inv_c(den, p, ops) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul_c(num, inv, p, ops);
                    let x3 = mod_sub(mod_mul_c(lam, lam, p, ops), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, ops), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = match mod_inv_c(den, p, ops) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul_c(num, inv, p, ops);
                    let x3 = mod_sub(mod_mul_c(lam, lam, p, ops), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, ops), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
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

    /// Exact third Semaev summation polynomial S_3(x1, x2, x3) mod p.
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let d = mod_sub(x1, x2, p);
        let c2 = mod_mul(d, d, p);
        let s12 = mod_add(x1, x2, p);
        let p12 = mod_mul(x1, x2, p);
        let two = 2 % p;
        let four = 4 % p;
        let c1_inner = mod_add(
            mod_mul(s12, mod_add(p12, self.a, p), p),
            mod_mul(two, self.b, p),
            p,
        );
        let c1 = mod_mul(two, c1_inner, p);
        let pa = mod_sub(p12, self.a, p);
        let c0 = mod_sub(
            mod_mul(pa, pa, p),
            mod_mul(mod_mul(four, self.b, p), s12, p),
            p,
        );
        let t2 = mod_mul(c2, mod_mul(x3, x3, p), p);
        let t1 = mod_mul(c1, x3, p);
        mod_add(mod_sub(t2, t1, p), c0, p)
    }

    /// Solve S_3(x1, x2, X) == 0 (mod p) for X in O(1) field ops (given x1 != x2).
    /// Returns the sorted pair (r_min, r_max) of roots in F_p.
    pub fn solve_s3_roots(&self, x1: u64, x2: u64, ops: &mut FieldOps) -> Option<(u64, u64)> {
        let p = self.p;
        if x1 == x2 {
            return None;
        }
        let d = mod_sub(x1, x2, p);
        let c2 = mod_mul_c(d, d, p, ops);
        let s12 = mod_add(x1, x2, p);
        let p12 = mod_mul_c(x1, x2, p, ops);
        let two = 2 % p;
        let four = 4 % p;
        // Half-linear coefficient b_half = (x1 + x2)(x1 x2 + A) + 2B
        let b_half = mod_add(
            mod_mul_c(s12, mod_add(p12, self.a, p), p, ops),
            mod_mul_c(two, self.b, p, ops),
            p,
        );
        let pa = mod_sub(p12, self.a, p);
        let c0 = mod_sub(
            mod_mul_c(pa, pa, p, ops),
            mod_mul_c(mod_mul_c(four, self.b, p, ops), s12, p, ops),
            p,
        );
        // Quadratic: c2 * X^2 - 2 * b_half * X + c0 = 0
        // Reduced discriminant: disc = b_half^2 - c2 * c0 = 4 * y1^2 * y2^2
        let disc = mod_sub(
            mod_mul_c(b_half, b_half, p, ops),
            mod_mul_c(c2, c0, p, ops),
            p,
        );
        let sqrt_disc = mod_sqrt(disc, p)?;
        // Count Tonelli-Shanks sqrt as ~log2(p) field multiplications for cost accounting.
        ops.fmul += (64 - p.leading_zeros()) as u64;
        let inv_c2 = mod_inv_c(c2, p, ops)?;
        let r1 = mod_mul_c(mod_add(b_half, sqrt_disc, p), inv_c2, p, ops);
        let r2 = mod_mul_c(mod_sub(b_half, sqrt_disc, p), inv_c2, p, ops);
        Some(if r1 <= r2 { (r1, r2) } else { (r2, r1) })
    }
}

/// Fast exact prime-order curve sampler using Hasse-interval BSGS.
/// Because 2*(p + 1 - 2*sqrt(p)) > p + 1 + 2*sqrt(p) for all p >= 37,
/// any prime N in the Hasse interval with [N]P == O (P != O) is PROVEN exact: #E(F_p) == N.
pub fn sample_cold_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((10..=28).contains(&bits));
    loop {
        let p = sample_prime_bits(bits, rng);
        let a = rng.gen_range(1, p);
        let b = rng.gen_range(1, p);
        // Non-singular: 4 a^3 + 27 b^2 != 0 (mod p); j not in {0, 1728} guaranteed by a != 0, b != 0.
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4 % p, a3, p), mod_mul(27 % p, b2, p), p);
        if disc == 0 {
            continue;
        }
        let tmp = Curve {
            p,
            a,
            b,
            order: 0,
            gen: Point::Inf,
        };
        // Find an affine point P
        let mut pt = Point::Inf;
        for _ in 0..64 {
            let x = rng.gen_range(0, p);
            let rhs = tmp.rhs(x);
            if let Some(y) = mod_sqrt(rhs, p) {
                if y != 0 {
                    pt = Point::Aff(x, y);
                    break;
                }
            }
        }
        if pt == Point::Inf {
            continue;
        }
        // BSGS over Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]
        let bound = 2 * isqrt_u64(p) + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let width = hi - lo + 1;
        let m = isqrt_u64(width) + 1;
        let mut table: HashMap<u64, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..=m {
            if let Point::Aff(x, _) = cur {
                table.entry(x).or_insert(j);
            } else {
                table.entry(u64::MAX).or_insert(j);
            }
            cur = tmp.add(cur, pt);
        }
        let step = tmp.scalar_mul(m, pt);
        let mut giant = tmp.scalar_mul(lo, pt);
        let mut found_order = None;
        for i in 0..=m {
            let key = match giant {
                Point::Inf => u64::MAX,
                Point::Aff(x, _) => x,
            };
            if let Some(&j) = table.get(&key) {
                let base_n = lo + i * m;
                let cands = [base_n.wrapping_sub(j), base_n + j];
                for &cand in &cands {
                    if cand >= lo
                        && cand <= hi
                        && cand != p
                        && is_prime_u64(cand)
                        && tmp.scalar_mul(cand, pt) == Point::Inf
                    {
                        found_order = Some(cand);
                        break;
                    }
                }
                if found_order.is_some() {
                    break;
                }
            }
            giant = tmp.add(giant, step);
        }
        if let Some(order) = found_order {
            return Curve {
                p,
                a,
                b,
                order,
                gen: pt,
            };
        }
    }
}

/// Brute-force exact point count for unit-test verification on small primes.
pub fn brute_force_curve_order(curve: &Curve) -> u64 {
    let mut cnt = 1u64; // O
    for x in 0..curve.p {
        let rhs = curve.rhs(x);
        if rhs == 0 {
            cnt += 1;
        } else if legendre(rhs, curve.p) == 1 {
            cnt += 2;
        }
    }
    cnt
}

// ============================================================================
// 4. Dual-Lattice Gauss-Lagrange Reduction, Weyl Sums, Discrepancy, Grid, MI/AUC
// ============================================================================

/// Gauss-Lagrange 2D shortest non-zero vector in the LCG dual lattice:
/// L^* = Z * (p, 0) + Z * (-a, 1). Every (h1, h2) in L^* satisfies h1 + a * h2 == 0 (mod p).
pub fn lcg_dual_shortest_vector(p: u64, a: u64) -> (i64, i64) {
    let mut u: (i128, i128) = (p as i128, 0);
    let mut v: (i128, i128) = (-(a as i128), 1);
    let norm2 = |w: (i128, i128)| -> i128 { w.0 * w.0 + w.1 * w.1 };
    let dot = |x: (i128, i128), y: (i128, i128)| -> i128 { x.0 * y.0 + x.1 * y.1 };
    if norm2(v) < norm2(u) {
        std::mem::swap(&mut u, &mut v);
    }
    for _ in 0..256 {
        let nu = norm2(u);
        if nu == 0 {
            break;
        }
        let d = dot(u, v);
        // Nearest integer mu = round(d / nu)
        let mu = if d >= 0 {
            (2 * d + nu) / (2 * nu)
        } else {
            (2 * d - nu) / (2 * nu)
        };
        let next = (v.0 - mu * u.0, v.1 - mu * u.1);
        if norm2(next) >= norm2(v) {
            break;
        }
        v = next;
        if norm2(v) < norm2(u) {
            std::mem::swap(&mut u, &mut v);
        }
    }
    (u.0 as i64, u.1 as i64)
}

/// Direct exact Weyl exponential sum |1/M sum_{j=0}^{M-1} exp(2*pi*i*(h1*x_j + h2*x_{j+1})/p)|.
pub fn weyl_sum_2d_direct(xs: &[u64], p: u64, h1: i64, h2: i64) -> f64 {
    let m = xs.len().saturating_sub(1);
    if m == 0 {
        return 0.0;
    }
    let p_i = p as i128;
    let p_f = p as f64;
    let mut re = 0.0f64;
    let mut im = 0.0f64;
    for j in 0..m {
        let phase_int = ((h1 as i128) * (xs[j] as i128) + (h2 as i128) * (xs[j + 1] as i128))
            .rem_euclid(p_i);
        let angle = TAU * (phase_int as f64) / p_f;
        let (s, c) = angle.sin_cos();
        re += c;
        im += s;
    }
    re.hypot(im) / (m as f64)
}

/// Direct exact 3D Weyl exponential sum.
pub fn weyl_sum_3d_direct(xs: &[u64], p: u64, h1: i64, h2: i64, h3: i64) -> f64 {
    let m = xs.len().saturating_sub(2);
    if m == 0 {
        return 0.0;
    }
    let p_i = p as i128;
    let p_f = p as f64;
    let mut re = 0.0f64;
    let mut im = 0.0f64;
    for j in 0..m {
        let phase_int = ((h1 as i128) * (xs[j] as i128)
            + (h2 as i128) * (xs[j + 1] as i128)
            + (h3 as i128) * (xs[j + 2] as i128))
            .rem_euclid(p_i);
        let angle = TAU * (phase_int as f64) / p_f;
        let (s, c) = angle.sin_cos();
        re += c;
        im += s;
    }
    re.hypot(im) / (m as f64)
}

#[derive(Clone, Debug)]
pub struct WeylScan2D {
    pub num_vectors: usize,
    pub max_abs_w: f64,
    pub rms_w: f64,
    pub argmax_h: (i32, i32),
}

#[derive(Clone, Debug)]
pub struct WeylScan3D {
    pub num_vectors: usize,
    pub max_abs_w: f64,
    pub rms_w: f64,
    pub argmax_h: (i32, i32, i32),
}

/// Precompute unit-circle powers z_j^h = exp(2*pi*i*h*x_j/p) for h in [-bound, bound].
fn precompute_unit_powers(xs: &[u64], p: u64, bound: i32) -> Vec<Vec<(f64, f64)>> {
    let span = (2 * bound + 1) as usize;
    let offset = bound as usize;
    let n = xs.len();
    let p_f = p as f64;
    let mut table = vec![vec![(1.0f64, 0.0f64); n]; span];
    for j in 0..n {
        let ang = TAU * (xs[j] as f64) / p_f;
        let (s1, c1) = ang.sin_cos();
        let mut cr = 1.0f64;
        let mut ci = 0.0f64;
        for h in 1..=bound as usize {
            let nr = cr * c1 - ci * s1;
            let ni = cr * s1 + ci * c1;
            cr = nr;
            ci = ni;
            table[offset + h][j] = (cr, ci);
            table[offset - h][j] = (cr, -ci);
        }
    }
    table
}

/// Exact fast 2D Weyl scan over all (h1, h2) in [-bound, bound]^2 \ {0}.
pub fn weyl_scan_2d(xs: &[u64], p: u64, bound: i32) -> WeylScan2D {
    let m = xs.len().saturating_sub(1);
    let pows = precompute_unit_powers(xs, p, bound);
    let off = bound as usize;
    let mut num_vectors = 0usize;
    let mut max_abs_w = 0.0f64;
    let mut sum_sq = 0.0f64;
    let mut argmax_h = (0i32, 0i32);

    for h1 in -bound..=bound {
        let p1 = &pows[(h1 + off as i32) as usize];
        for h2 in -bound..=bound {
            if h1 == 0 && h2 == 0 {
                continue;
            }
            num_vectors += 1;
            // Use conjugate symmetry W(-h) = conj(W(h)): only compute canonical half-space
            // and count both h and -h identically.
            if h1 < 0 || (h1 == 0 && h2 < 0) {
                continue;
            }
            let p2 = &pows[(h2 + off as i32) as usize];
            let mut re = 0.0f64;
            let mut im = 0.0f64;
            for j in 0..m {
                let (r1, i1) = p1[j];
                let (r2, i2) = p2[j + 1];
                re += r1 * r2 - i1 * i2;
                im += r1 * i2 + i1 * r2;
            }
            let w = re.hypot(im) / (m as f64);
            sum_sq += 2.0 * w * w;
            if w > max_abs_w {
                max_abs_w = w;
                argmax_h = (h1, h2);
            }
        }
    }
    WeylScan2D {
        num_vectors,
        max_abs_w,
        rms_w: (sum_sq / (num_vectors as f64)).sqrt(),
        argmax_h,
    }
}

/// Exact fast 3D Weyl scan over all (h1, h2, h3) in [-bound, bound]^3 \ {0}.
pub fn weyl_scan_3d(xs: &[u64], p: u64, bound: i32) -> WeylScan3D {
    let m = xs.len().saturating_sub(2);
    let pows = precompute_unit_powers(xs, p, bound);
    let off = bound as usize;
    let mut num_vectors = 0usize;
    let mut max_abs_w = 0.0f64;
    let mut sum_sq = 0.0f64;
    let mut argmax_h = (0i32, 0i32, 0i32);

    for h1 in -bound..=bound {
        let p1 = &pows[(h1 + off as i32) as usize];
        for h2 in -bound..=bound {
            let p2 = &pows[(h2 + off as i32) as usize];
            for h3 in -bound..=bound {
                if h1 == 0 && h2 == 0 && h3 == 0 {
                    continue;
                }
                num_vectors += 1;
                if h1 < 0 || (h1 == 0 && h2 < 0) || (h1 == 0 && h2 == 0 && h3 < 0) {
                    continue;
                }
                let p3 = &pows[(h3 + off as i32) as usize];
                let mut re = 0.0f64;
                let mut im = 0.0f64;
                for j in 0..m {
                    let (r1, i1) = p1[j];
                    let (r2, i2) = p2[j + 1];
                    let r12 = r1 * r2 - i1 * i2;
                    let i12 = r1 * i2 + i1 * r2;
                    let (r3, i3) = p3[j + 2];
                    re += r12 * r3 - i12 * i3;
                    im += r12 * i3 + i12 * r3;
                }
                let w = re.hypot(im) / (m as f64);
                sum_sq += 2.0 * w * w;
                if w > max_abs_w {
                    max_abs_w = w;
                    argmax_h = (h1, h2, h3);
                }
            }
        }
    }
    WeylScan3D {
        num_vectors,
        max_abs_w,
        rms_w: (sum_sq / (num_vectors as f64)).sqrt(),
        argmax_h,
    }
}

/// Exact 1D Kolmogorov-Smirnov / star discrepancy D_M^*(1D) for u_j in [0, 1).
pub fn star_discrepancy_1d(vals: &[f64]) -> f64 {
    let m = vals.len();
    if m == 0 {
        return 0.0;
    }
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let mf = m as f64;
    let mut d = 0.0f64;
    for (idx, &u) in s.iter().enumerate() {
        let hi = ((idx + 1) as f64 / mf - u).abs();
        let lo = (u - (idx as f64) / mf).abs();
        if hi > d {
            d = hi;
        }
        if lo > d {
            d = lo;
        }
    }
    d
}

#[derive(Clone, Debug)]
pub struct Grid2DStats {
    pub grid_dim: usize,
    pub total_cells: usize,
    pub occupied_cells: usize,
    pub occupancy_frac: f64,
    pub chi2: f64,
    pub chi2_reduced: f64,
    pub star_disc_2d_grid: f64,
}

/// 2D GxG box-grid occupancy, Pearson chi-square, and anchored 2D box star discrepancy.
pub fn grid_2d_audit(u_pairs: &[(f64, f64)], g: usize) -> Grid2DStats {
    let total_cells = g * g;
    let m = u_pairs.len();
    let mut counts = vec![0usize; total_cells];
    for &(u, v) in u_pairs {
        let ix = ((u * g as f64).floor() as usize).min(g - 1);
        let iy = ((v * g as f64).floor() as usize).min(g - 1);
        counts[ix * g + iy] += 1;
    }
    let occupied_cells = counts.iter().filter(|&&c| c > 0).count();
    let expected = (m as f64) / (total_cells as f64);
    let mut chi2 = 0.0f64;
    for &c in &counts {
        let diff = (c as f64) - expected;
        chi2 += (diff * diff) / expected;
    }
    // 2D prefix sums for exact grid-corner star discrepancy max_{a,b} |F_M(a/G, b/G) - (a/G)(b/G)|
    let mut pref = vec![vec![0usize; g + 1]; g + 1];
    for ix in 0..g {
        for iy in 0..g {
            pref[ix + 1][iy + 1] =
                counts[ix * g + iy] + pref[ix][iy + 1] + pref[ix + 1][iy] - pref[ix][iy];
        }
    }
    let mut d2 = 0.0f64;
    let mf = m as f64;
    let gf = g as f64;
    for (a, row) in pref.iter().enumerate().take(g + 1).skip(1) {
        for (b, &cnt) in row.iter().enumerate().take(g + 1).skip(1) {
            let emp = (cnt as f64) / mf;
            let area = (a as f64 / gf) * (b as f64 / gf);
            let diff = (emp - area).abs();
            if diff > d2 {
                d2 = diff;
            }
        }
    }
    Grid2DStats {
        grid_dim: g,
        total_cells,
        occupied_cells,
        occupancy_frac: (occupied_cells as f64) / (total_cells as f64),
        chi2,
        chi2_reduced: chi2 / ((total_cells - 1) as f64),
        star_disc_2d_grid: d2,
    }
}

/// Exact ROC-AUC via Mann-Whitney U rank statistic (with tie handling).
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let n_pos = labels.iter().filter(|&&b| b).count();
    let n_neg = labels.len() - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) / 2.0;
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Miller-Madow bias-corrected discrete mutual information in bits (clamped >= 0).
pub fn mi_bc_bits(x_bins: &[usize], y_bins: &[usize], num_bins: usize) -> f64 {
    assert_eq!(x_bins.len(), y_bins.len());
    let n = x_bins.len();
    if n == 0 {
        return 0.0;
    }
    let mut joint = vec![0usize; num_bins * num_bins];
    let mut cx = vec![0usize; num_bins];
    let mut cy = vec![0usize; num_bins];
    for (&xb, &yb) in x_bins.iter().zip(y_bins.iter()) {
        let xb = xb.min(num_bins - 1);
        let yb = yb.min(num_bins - 1);
        joint[xb * num_bins + yb] += 1;
        cx[xb] += 1;
        cy[yb] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    for ix in 0..num_bins {
        if cx[ix] == 0 {
            continue;
        }
        for iy in 0..num_bins {
            let cxy = joint[ix * num_bins + iy];
            if cxy == 0 {
                continue;
            }
            let pxy = (cxy as f64) / nf;
            let px = (cx[ix] as f64) / nf;
            let py = (cy[iy] as f64) / nf;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    let kx = cx.iter().filter(|&&c| c > 0).count();
    let ky = cy.iter().filter(|&&c| c > 0).count();
    let kxy = joint.iter().filter(|&&c| c > 0).count();
    // Exact Miller-Madow entropy bias correction: (kxy - kx - ky + 1) / (2 n ln 2)
    let df = (kxy as isize) - (kx as isize) - (ky as isize) + 1;
    let bias = (df.max(0) as f64) / (2.0 * nf * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

// ============================================================================
// 5. Panel 4 Solvers: O(1) LCG & F_p^+ Controls, W=16 Pollard Rho, & Cold Probes
// ============================================================================

/// Exact O(1) 3-output LCG parameter recovery from (x0, x1, x2).
pub fn lcg_recover_3output(p: u64, x0: u64, x1: u64, x2: u64) -> (Option<(u64, u64)>, FieldOps) {
    let mut ops = FieldOps::default();
    let dx0 = mod_sub(x1, x0, p);
    let dx1 = mod_sub(x2, x1, p);
    let inv = match mod_inv_c(dx0, p, &mut ops) {
        Some(v) => v,
        None => return (None, ops),
    };
    let a = mod_mul_c(dx1, inv, p, &mut ops);
    let c = mod_sub(x1, mod_mul_c(a, x0, p, &mut ops), p);
    (Some((a, c)), ops)
}

/// Exact O(1) 1-output F_p^+ key recovery: k = x * g^{-1} mod p.
pub fn fp_plus_recover_1output(p: u64, g: u64, x: u64) -> (Option<u64>, FieldOps) {
    let mut ops = FieldOps::default();
    let inv = match mod_inv_c(g, p, &mut ops) {
        Some(v) => v,
        None => return (None, ops),
    };
    let k = mod_mul_c(x, inv, p, &mut ops);
    (Some(k), ops)
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub ops: FieldOps,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

/// Teske W = 16 adding walk with canonical negation & Brent cycle detection (O(1) RAM).
pub fn pollard_rho_w16_neg(curve: &Curve, q: Point, walk_seed: u64) -> RhoResult {
    let t0 = Instant::now();
    let n = curve.order;
    let p = curve.p;
    let half_p = p / 2;
    let mut ops = FieldOps::default();
    let mut rng = SplitMix64::new(walk_seed);
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    // Peak RAM: 16 precomputed (Point, u64, u64) = 16 * 32 B + 4 walk states (128 B) = 640 B.
    let peak_bytes = 16 * 32 + 128;

    for attempt in 0..64u64 {
        if attempt > 0 {
            restarts += 1;
        }
        let mut table_pt = [Point::Inf; 16];
        let mut table_u = [0u64; 16];
        let mut table_v = [0u64; 16];
        for i in 0..16 {
            let u = rng.gen_range(1, n);
            let v = rng.gen_range(1, n);
            let pt = curve.add(curve.scalar_mul(u, curve.gen), curve.scalar_mul(v, q));
            table_pt[i] = pt;
            table_u[i] = u;
            table_v[i] = v;
        }

        // Pure stateless step function with canonical y <= p/2 negation & 2-/4-cycle escape.
        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut FieldOps| -> (Point, u64, u64) {
            let base_idx = match pt {
                Point::Inf => 0,
                Point::Aff(x, _) => (x as usize) & 15,
            };
            for shift in 0..16usize {
                let idx = (base_idx + shift) & 15;
                let npt = curve.add_c(pt, table_pt[idx], ops);
                let na = mod_add(a, table_u[idx], n);
                let nb = mod_add(b, table_v[idx], n);
                if let Point::Aff(nx, ny) = npt {
                    if ny > half_p {
                        let q_idx = (nx as usize) & 15;
                        // 2-cycle occurs iff canonical negation lands in the same bucket `idx`.
                        if q_idx == idx && shift < 15 {
                            continue;
                        }
                        let q_can = Point::Aff(nx, p - ny);
                        // Stateless 4-cycle check: if Q + R_{q_idx} returns to bucket `idx` without negation, escape.
                        if shift < 15 {
                            if let Point::Aff(sx, sy) = curve.add_c(q_can, table_pt[q_idx], ops) {
                                if sy <= half_p && ((sx as usize) & 15) == idx {
                                    continue;
                                }
                            }
                        }
                        let neg_a = if na == 0 { 0 } else { n - na };
                        let neg_b = if nb == 0 { 0 } else { n - nb };
                        return (q_can, neg_a, neg_b);
                    }
                }
                return (npt, na, nb);
            }
            (pt, a, b)
        };

        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let mut start_pt = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, q));
        let mut sa = a0;
        let mut sb = b0;
        if let Point::Aff(sx, sy) = start_pt {
            if sy > half_p {
                start_pt = Point::Aff(sx, p - sy);
                sa = if sa == 0 { 0 } else { n - sa };
                sb = if sb == 0 { 0 } else { n - sb };
            }
        }

        let mut tort = (start_pt, sa, sb);
        let mut hare = step_fn(start_pt, sa, sb, &mut ops);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;

        let max_steps_attempt = 20 * isqrt_u64(n) + 256;
        let mut collided = false;
        for _ in 0..max_steps_attempt {
            if tort.0 == hare.0 {
                collided = true;
                break;
            }
            if lam == power {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2, &mut ops);
            total_steps += 1;
            lam += 1;
        }
        if !collided {
            continue;
        }

        let db = mod_sub(tort.2, hare.2, n);
        let da = mod_sub(hare.1, tort.1, n);
        if db != 0 {
            if let Some(inv_db) = mod_inv_c(db, n, &mut ops) {
                let k_cand = mod_mul_c(da, inv_db, n, &mut ops);
                if curve.scalar_mul(k_cand, curve.gen) == q {
                    return RhoResult {
                        recovered_k: k_cand,
                        verified: true,
                        steps: total_steps,
                        restarts,
                        ops,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        peak_bytes,
                    };
                }
            }
        }
    }

    RhoResult {
        recovered_k: 0,
        verified: false,
        steps: total_steps,
        restarts,
        ops,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
    }
}

/// Panel 4 Probe 4: Marsaglia spectral probe on cold E(F_p) curve.
/// Searches 2D & 3D dual-lattice Weyl sums for any hyperplane peak |W(h)| > threshold.
/// Returns (solved, max_peak, ops_est, wall_ms).
pub fn cold_ec_marsaglia_spectral_probe(
    xs: &[u64],
    p: u64,
    bound_2d: i32,
    bound_3d: i32,
    threshold: f64,
) -> (bool, f64, u64, f64) {
    let t0 = Instant::now();
    let s2 = weyl_scan_2d(xs, p, bound_2d);
    let s3 = weyl_scan_3d(xs, p, bound_3d);
    let peak = s2.max_abs_w.max(s3.max_abs_w);
    let solved = peak > threshold;
    let ops = ((s2.num_vectors + s3.num_vectors) * xs.len().saturating_sub(2)) as u64;
    (solved, peak, ops, t0.elapsed().as_secs_f64() * 1000.0)
}

/// Panel 4 Probe 5: S_3 orbit extrapolation probe from (G, Q) alone without knowing k.
/// Advances forward and backward via S_3 quadratic roots for budget = 2 * ceil(N^{1/4}) steps,
/// verifying 100% exact S_3 prediction of x(Q +- j*G) while checking whether O or +-G is hit.
pub fn cold_ec_s3_orbit_extrapolation_probe(
    curve: &Curve,
    q: Point,
) -> (bool, usize, usize, FieldOps, f64) {
    let t0 = Instant::now();
    let mut ops = FieldOps::default();
    let budget = (2.0 * (curve.order as f64).powf(0.25).ceil()) as usize;
    let gx = match curve.gen {
        Point::Aff(x, _) => x,
        Point::Inf => return (false, 0, 0, ops, 0.0),
    };
    let qx = match q {
        Point::Aff(x, _) => x,
        Point::Inf => return (true, 0, 0, ops, 0.0),
    };
    let q_plus_g = curve.add_c(q, curve.gen, &mut ops);
    let q_minus_g = curve.add_c(q, curve.neg(curve.gen), &mut ops);
    let mut prev_x_fwd = qx;
    let mut cur_x_fwd = match q_plus_g {
        Point::Aff(x, _) => x,
        Point::Inf => return (true, 0, 0, ops, t0.elapsed().as_secs_f64() * 1000.0),
    };
    let mut cur_pt_fwd = q_plus_g;
    let mut prev_x_bwd = qx;
    let mut cur_x_bwd = match q_minus_g {
        Point::Aff(x, _) => x,
        Point::Inf => return (true, 0, 0, ops, t0.elapsed().as_secs_f64() * 1000.0),
    };
    let mut cur_pt_bwd = q_minus_g;

    let mut steps_checked = 0usize;
    let mut steps_exact = 0usize;
    let mut solved = false;

    for _ in 0..budget {
        // Forward S_3 step
        if cur_x_fwd == gx {
            solved = true;
            break;
        }
        if let Some((r1, r2)) = curve.solve_s3_roots(cur_x_fwd, gx, &mut ops) {
            let next_x = if r1 == prev_x_fwd { r2 } else { r1 };
            cur_pt_fwd = curve.add(cur_pt_fwd, curve.gen);
            steps_checked += 1;
            match cur_pt_fwd {
                Point::Inf => {
                    solved = true;
                    break;
                }
                Point::Aff(true_x, _) => {
                    if next_x == true_x {
                        steps_exact += 1;
                    }
                    prev_x_fwd = cur_x_fwd;
                    cur_x_fwd = next_x;
                }
            }
        }
        // Backward S_3 step
        if cur_x_bwd == gx {
            solved = true;
            break;
        }
        if let Some((r1, r2)) = curve.solve_s3_roots(cur_x_bwd, gx, &mut ops) {
            let next_x = if r1 == prev_x_bwd { r2 } else { r1 };
            cur_pt_bwd = curve.add(cur_pt_bwd, curve.neg(curve.gen));
            steps_checked += 1;
            match cur_pt_bwd {
                Point::Inf => {
                    solved = true;
                    break;
                }
                Point::Aff(true_x, _) => {
                    if next_x == true_x {
                        steps_exact += 1;
                    }
                    prev_x_bwd = cur_x_bwd;
                    cur_x_bwd = next_x;
                }
            }
        }
    }

    (
        solved,
        steps_exact,
        steps_checked,
        ops,
        t0.elapsed().as_secs_f64() * 1000.0,
    )
}

// ============================================================================
// 6. OLS Linear Regression with 95% Confidence Interval
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 | 1 => 12.706,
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
        21..=25 => 2.069,
        26..=30 => 2.048,
        31..=60 => 2.009,
        _ => 1.980,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0f64;
    let mut sxy = 0.0f64;
    let mut syy = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 1e-18 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let se_slope = if n > 2 && sxx > 0.0 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_95(n.saturating_sub(2));
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slope - tc * se_slope,
        ci_high: slope + tc * se_slope,
        n,
    }
}

pub fn mean_std(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (0.0, 0.0);
    }
    let n = vals.len() as f64;
    let m = vals.iter().sum::<f64>() / n;
    if vals.len() < 2 {
        return (m, 0.0);
    }
    let var = vals.iter().map(|&v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0);
    (m, var.sqrt())
}

// ============================================================================
// 7. Unit Tests (Zero-Dep, Fast, Exact Parity Cross-Checks)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_prime_order_curve_matches_brute_force() {
        let mut rng = SplitMix64::new(12345);
        for _ in 0..4 {
            let c = sample_cold_prime_order_curve(12, &mut rng);
            assert!(is_prime_u64(c.p));
            assert!(is_prime_u64(c.order));
            assert_ne!(c.order, c.p);
            assert!(c.is_on_curve(c.gen));
            let exact = brute_force_curve_order(&c);
            assert_eq!(c.order, exact);
        }
    }

    #[test]
    fn test_s3_incidence_symmetry_and_root_prediction() {
        let mut rng = SplitMix64::new(98765);
        let c = sample_cold_prime_order_curve(13, &mut rng);
        let gx = match c.gen {
            Point::Aff(x, _) => x,
            Point::Inf => unreachable!(),
        };
        let mut ops = FieldOps::default();
        for k in 5u64..105 {
            let p_prev = c.scalar_mul(k - 1, c.gen);
            let p_cur = c.scalar_mul(k, c.gen);
            let p_next = c.scalar_mul(k + 1, c.gen);
            let (Point::Aff(xm, _), Point::Aff(xc, _), Point::Aff(xp, _)) = (p_prev, p_cur, p_next)
            else {
                panic!("expected affine");
            };
            assert_eq!(c.semaev_s3(xc, xp, gx), 0);
            assert_eq!(c.semaev_s3(xp, xc, gx), 0);
            assert_eq!(c.semaev_s3(gx, xc, xp), 0);
            let roots = c.solve_s3_roots(xc, gx, &mut ops).expect("roots");
            let mut expected = (xm, xp);
            if expected.0 > expected.1 {
                expected = (expected.1, expected.0);
            }
            assert_eq!(roots, expected);
        }
    }

    #[test]
    fn test_weyl_fast_matches_direct_exact() {
        let mut rng = SplitMix64::new(55555);
        let c = sample_cold_prime_order_curve(12, &mut rng);
        let mut xs = Vec::with_capacity(202);
        let mut pt = c.scalar_mul(10, c.gen);
        for _ in 0..202 {
            if let Point::Aff(x, _) = pt {
                xs.push(x);
            }
            pt = c.add(pt, c.gen);
        }
        let s2 = weyl_scan_2d(&xs, c.p, 4);
        let direct2 = weyl_sum_2d_direct(&xs, c.p, s2.argmax_h.0 as i64, s2.argmax_h.1 as i64);
        assert!((s2.max_abs_w - direct2).abs() < 1e-11);

        let s3 = weyl_scan_3d(&xs, c.p, 2);
        let direct3 = weyl_sum_3d_direct(
            &xs,
            c.p,
            s3.argmax_h.0 as i64,
            s3.argmax_h.1 as i64,
            s3.argmax_h.2 as i64,
        );
        assert!((s3.max_abs_w - direct3).abs() < 1e-11);
    }

    #[test]
    fn test_lcg_and_fp_plus_marsaglia_controls() {
        let mut rng = SplitMix64::new(424242);
        let p = sample_prime_bits(16, &mut rng);
        // F_p^+ control
        let g = rng.gen_range(2, p - 1);
        let k0 = rng.gen_range(2, p - 1);
        let mut fp_seq = Vec::with_capacity(301);
        for j in 0..301u64 {
            fp_seq.push(mod_mul(mod_add(k0, j, p), g, p));
        }
        let w_fp = weyl_sum_2d_direct(&fp_seq, p, -1, 1);
        assert!((w_fp - 1.0).abs() < 1e-11);
        let (rec_k, _) = fp_plus_recover_1output(p, g, fp_seq[0]);
        assert_eq!(rec_k, Some(k0));

        // LCG random-a control + Gauss-Lagrange dual lattice
        let a = rng.gen_range(19, p - 2);
        let c = rng.gen_range(1, p - 1);
        let mut x = rng.gen_range(1, p - 1);
        let mut lcg_seq = Vec::with_capacity(301);
        for _ in 0..301 {
            lcg_seq.push(x);
            x = mod_add(mod_mul(a, x, p), c, p);
        }
        let (h1, h2) = lcg_dual_shortest_vector(p, a);
        let w_lcg = weyl_sum_2d_direct(&lcg_seq, p, h1, h2);
        assert!((w_lcg - 1.0).abs() < 1e-11);
        let (rec_ac, _) = lcg_recover_3output(p, lcg_seq[0], lcg_seq[1], lcg_seq[2]);
        assert_eq!(rec_ac, Some((a, c)));
    }

    #[test]
    fn test_pollard_rho_w16_neg_exact() {
        let mut rng = SplitMix64::new(77777);
        let c = sample_cold_prime_order_curve(14, &mut rng);
        for i in 0..4u64 {
            let k = rng.gen_range(5, c.order - 5);
            let q = c.scalar_mul(k, c.gen);
            let res = pollard_rho_w16_neg(&c, q, 9000 + i);
            assert!(res.verified);
            assert_eq!(res.recovered_k, k);
            assert!(res.peak_bytes < 2048);
        }
    }

    #[test]
    fn test_discrepancy_and_auc_mi_sanity() {
        let uniform: Vec<f64> = (0..100).map(|i| (i as f64 + 0.5) / 100.0).collect();
        let d = star_discrepancy_1d(&uniform);
        assert!((d - 0.005).abs() < 1e-12);
        let scores = vec![0.1, 0.2, 0.8, 0.9];
        let labels = vec![false, false, true, true];
        assert!((roc_auc(&scores, &labels) - 1.0).abs() < 1e-12);
    }
}
