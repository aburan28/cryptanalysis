#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::thread;
use std::time::{Duration, Instant};

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Zero-Dep SEEDS.json Parser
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

    pub fn range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let threshold = (u64::MAX - upper + 1) % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }

    pub fn range_nonzero(&mut self, p: u64) -> u64 {
        assert!(p > 1);
        1 + self.range(p - 1)
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub streams: HashMap<String, u64>,
    pub minrank_prime: u64,
    pub minrank_configs: Vec<(usize, usize, usize, usize)>,
    pub minrank_underdet_config: (usize, usize, usize, usize),
    pub minrank_instances_per_config: usize,
    pub collinear_bit_lengths: Vec<u32>,
    pub collinear_curves_per_bit: usize,
    pub collinear_relations_per_curve: usize,
    pub collinear_nonrelations_per_curve: usize,
    pub panel2_bit_lengths: Vec<u32>,
    pub panel2_curves_per_bit: usize,
    pub m3_curve_points_per_curve: usize,
    pub m3_field_abscissas_per_curve: usize,
    pub m3_exhaustive_max_bits: u32,
    pub s4_pairs_per_curve: usize,
    pub panel3_primes: Vec<u64>,
    pub panel3_fb_sizes: Vec<usize>,
    pub panel3_instances_per_cell: usize,
    pub msolve_timeout_ms: u64,
    pub rho_targets_per_small_curve: usize,
    pub rho_walk_width: usize,
}

fn find_key_value_slice<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let after = &text[pos + needle.len()..];
    let colon = after
        .find(':')
        .ok_or_else(|| format!("missing ':' after {key}"))?;
    Ok(after[colon + 1..].trim_start())
}

fn extract_u64(text: &str, key: &str) -> Result<u64, String> {
    let s = find_key_value_slice(text, key)?;
    let end = s
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(s.len());
    s[..end]
        .parse::<u64>()
        .map_err(|e| format!("parse u64 {key}: {e}"))
}

fn extract_u64_array(text: &str, key: &str) -> Result<Vec<u64>, String> {
    let s = find_key_value_slice(text, key)?;
    if !s.starts_with('[') {
        return Err(format!("expected '[' for {key}"));
    }
    let end = s
        .find(']')
        .ok_or_else(|| format!("unterminated array {key}"))?;
    let mut out = Vec::new();
    for tok in s[1..end].split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(t.parse::<u64>().map_err(|e| format!("array {key}: {e}"))?);
        }
    }
    Ok(out)
}

fn extract_tuple4_array(text: &str, key: &str) -> Result<Vec<(usize, usize, usize, usize)>, String> {
    let s = find_key_value_slice(text, key)?;
    if !s.starts_with('[') {
        return Err(format!("expected '[' for {key}"));
    }
    // Find matching outer ']'
    let mut depth = 0i32;
    let mut end_idx = None;
    for (i, ch) in s.char_indices() {
        if ch == '[' {
            depth += 1;
        } else if ch == ']' {
            depth -= 1;
            if depth == 0 {
                end_idx = Some(i);
                break;
            }
        }
    }
    let inner = &s[1..end_idx.ok_or_else(|| format!("unterminated nested array {key}"))?];
    let mut out = Vec::new();
    let mut cur = inner;
    while let Some(open) = cur.find('[') {
        let rest = &cur[open + 1..];
        let close = rest
            .find(']')
            .ok_or_else(|| format!("unterminated inner tuple in {key}"))?;
        let nums: Vec<usize> = rest[..close]
            .split(',')
            .map(|t| {
                t.trim()
                    .parse::<usize>()
                    .map_err(|e| format!("tuple {key}: {e}"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        if nums.len() != 4 {
            return Err(format!("expected 4-tuple in {key}"));
        }
        out.push((nums[0], nums[1], nums[2], nums[3]));
        cur = &rest[close + 1..];
    }
    Ok(out)
}

impl SeedsConfig {
    pub fn load(path: &str) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
        let mut streams = HashMap::new();
        for name in [
            "panel1a_planted_minrank",
            "panel1b_curve_gen",
            "panel1b_collinear_triples",
            "panel2_curve_gen",
            "panel2_m3_samples",
            "panel2_s4_pairs",
            "panel3_curve_gen",
            "panel3_targets",
            "panel3_rho_walks",
        ] {
            streams.insert(name.to_string(), extract_u64(&text, name)?);
        }
        let ud = extract_u64_array(&text, "minrank_underdet_config")?;
        if ud.len() != 4 {
            return Err("minrank_underdet_config must have length 4".to_string());
        }
        let panel2_sec = text
            .find("\"panel2_params\"")
            .ok_or("missing panel2_params")?;
        let panel2_text = &text[panel2_sec..];
        Ok(Self {
            streams,
            minrank_prime: extract_u64(&text, "minrank_prime")?,
            minrank_configs: extract_tuple4_array(&text, "minrank_configs")?,
            minrank_underdet_config: (
                ud[0] as usize,
                ud[1] as usize,
                ud[2] as usize,
                ud[3] as usize,
            ),
            minrank_instances_per_config: extract_u64(&text, "minrank_instances_per_config")?
                as usize,
            collinear_bit_lengths: extract_u64_array(&text, "collinear_bit_lengths")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            collinear_curves_per_bit: extract_u64(&text, "collinear_curves_per_bit")? as usize,
            collinear_relations_per_curve: extract_u64(&text, "collinear_relations_per_curve")?
                as usize,
            collinear_nonrelations_per_curve: extract_u64(
                &text,
                "collinear_nonrelations_per_curve",
            )? as usize,
            panel2_bit_lengths: extract_u64_array(panel2_text, "bit_lengths")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel2_curves_per_bit: extract_u64(panel2_text, "curves_per_bit")? as usize,
            m3_curve_points_per_curve: extract_u64(panel2_text, "m3_curve_points_per_curve")?
                as usize,
            m3_field_abscissas_per_curve: extract_u64(panel2_text, "m3_field_abscissas_per_curve")?
                as usize,
            m3_exhaustive_max_bits: extract_u64(panel2_text, "m3_exhaustive_max_bits")? as u32,
            s4_pairs_per_curve: extract_u64(panel2_text, "s4_pairs_per_curve")? as usize,
            panel3_primes: extract_u64_array(&text, "primes")?,
            panel3_fb_sizes: extract_u64_array(&text, "fb_sizes")?
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            panel3_instances_per_cell: extract_u64(&text, "instances_per_cell")? as usize,
            msolve_timeout_ms: extract_u64(&text, "msolve_timeout_ms")?,
            rho_targets_per_small_curve: extract_u64(&text, "rho_targets_per_small_curve")?
                as usize,
            rho_walk_width: extract_u64(&text, "rho_walk_width")? as usize,
        })
    }

    pub fn stream(&self, name: &str) -> u64 {
        *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing stream {name}"))
    }
}

// ============================================================================
// 2. Prime-Field Arithmetic & Deterministic Primality
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    let a = a % p;
    let b = b % p;
    if a >= b {
        a - b
    } else {
        a + (p - b)
    }
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    let a = a % p;
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, p: u64) -> u64 {
    let a = a % p;
    assert!(a != 0, "division by zero mod {p}");
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (i128::from(p), i128::from(a));
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "not invertible mod {p}");
    if t < 0 {
        t += i128::from(p);
    }
    t as u64
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for d in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == d {
            return true;
        }
        if n.is_multiple_of(d) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a % n, d, n);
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

pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(a, (p + 1) / 4, p);
        return Some(r.min(p - r));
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
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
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
    Some(r.min(p - r))
}

// ============================================================================
// 3. Elliptic Curves E(F_p) & Matched W=16 Cycle-Free Brent Pollard Rho
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub bits: u32,
    pub is_j0: bool,
    pub gen: EcPoint,
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: u64) -> Option<EcPoint> {
        sqrt_mod(self.rhs(x), self.p).map(|y| EcPoint::Affine(x, y))
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPoint {
        loop {
            let x = rng.range(self.p);
            if let Some(EcPoint::Affine(xx, yy)) = self.lift_x(x) {
                let y = if rng.next_u64() & 1 == 0 {
                    yy
                } else {
                    neg_mod(yy, self.p)
                };
                return EcPoint::Affine(xx, y);
            }
        }
    }
}

pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut sum = 0i64;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        sum += i64::from(legendre(rhs, p));
    }
    (i64::try_from(p).unwrap() + 1 + sum) as u64
}

pub fn find_prime_order_curve_for_p(p: u64, is_j0: bool, rng: &mut SplitMix64) -> Curve {
    loop {
        let a = if is_j0 { 0 } else { rng.range_nonzero(p) };
        let b = rng.range_nonzero(p);
        let disc = add_mod(
            mul_mod(4, pow_mod(a, 3, p), p),
            mul_mod(27, mul_mod(b, b, p), p),
            p,
        );
        if disc == 0 {
            continue;
        }
        let n = count_points_exact(p, a, b);
        if n > 3 && is_prime(n) {
            let mut c = Curve {
                p,
                a,
                b,
                order: n,
                bits: 64 - p.leading_zeros(),
                is_j0,
                gen: EcPoint::Inf,
            };
            let g = c.random_point(rng);
            assert!(c.mul(g, n) == EcPoint::Inf);
            c.gen = g;
            return c;
        }
    }
}

pub fn sample_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    assert!((6..=28).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.range(span)) | 1;
        if cand > 5 && is_prime(cand) {
            return cand;
        }
    }
}

pub fn generate_prime_order_curve(bits: u32, is_j0: bool, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = sample_prime_of_bits(bits, rng);
        if is_j0 && p % 3 != 1 {
            continue;
        }
        for _ in 0..12 {
            let a = if is_j0 { 0 } else { rng.range_nonzero(p) };
            let b = rng.range_nonzero(p);
            let disc = add_mod(
                mul_mod(4, pow_mod(a, 3, p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let n = count_points_exact(p, a, b);
            if n > 5 && is_prime(n) {
                let mut c = Curve {
                    p,
                    a,
                    b,
                    order: n,
                    bits,
                    is_j0,
                    gen: EcPoint::Inf,
                };
                let g = c.random_point(rng);
                assert!(c.mul(g, n) == EcPoint::Inf);
                c.gen = g;
                return c;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub secret_k: u64,
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u64,
    pub s_rho: f64,
    pub wall_us: f64,
}

/// Matched Teske W-adding walk with Brent cycle detection and deterministic restart.
pub fn pollard_rho_w_brent(
    c: &Curve,
    q: EcPoint,
    secret_k: u64,
    width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let t0 = Instant::now();
    let n = c.order;
    let mut group_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut m_a = Vec::with_capacity(width);
        let mut m_b = Vec::with_capacity(width);
        let mut m_pt = Vec::with_capacity(width);
        for _ in 0..width {
            let a = rng.range_nonzero(n);
            let b = rng.range_nonzero(n);
            let pt = c.add(c.mul(c.gen, a), c.mul(q, b));
            m_a.push(a);
            m_b.push(b);
            m_pt.push(pt);
        }

        let step = |pt: EcPoint, a: u64, b: u64, ops: &mut u64| -> (EcPoint, u64, u64) {
            let idx = match pt {
                EcPoint::Inf => 0usize,
                EcPoint::Affine(x, _) => (x as usize) % width,
            };
            *ops += 1;
            (
                c.add(pt, m_pt[idx]),
                add_mod(a, m_a[idx], n),
                add_mod(b, m_b[idx], n),
            )
        };

        let a0 = rng.range_nonzero(n);
        let b0 = rng.range_nonzero(n);
        let p0 = c.add(c.mul(c.gen, a0), c.mul(q, b0));

        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step(p0, a0, b0, &mut group_ops);

        let max_steps = (n as f64).sqrt() as u64 * 40 + 500;
        let mut steps = 0u64;
        let mut collided = false;
        while steps < max_steps {
            if tort_p == hare_p {
                collided = true;
                break;
            }
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step(hare_p, hare_a, hare_b, &mut group_ops);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            steps += 1;
        }

        if collided {
            let db = sub_mod(hare_b, tort_b, n);
            if db != 0 {
                let da = sub_mod(tort_a, hare_a, n);
                let rec = mul_mod(da, inv_mod(db, n), n);
                let verified = c.mul(c.gen, rec) == q && rec == secret_k;
                let wall_us = t0.elapsed().as_secs_f64() * 1e6;
                return RhoResult {
                    secret_k,
                    recovered_k: rec,
                    verified,
                    group_ops,
                    restarts,
                    s_rho: (group_ops as f64) / (n as f64).sqrt(),
                    wall_us,
                };
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 4. Exact F_p Linear Algebra, Support-Minors (SM) & Matrix Rank
// ============================================================================

pub fn det3_mod_p(m: &[[u64; 3]; 3], p: u64) -> u64 {
    let t0 = mul_mod(
        m[0][0],
        sub_mod(mul_mod(m[1][1], m[2][2], p), mul_mod(m[1][2], m[2][1], p), p),
        p,
    );
    let t1 = mul_mod(
        m[0][1],
        sub_mod(mul_mod(m[1][0], m[2][2], p), mul_mod(m[1][2], m[2][0], p), p),
        p,
    );
    let t2 = mul_mod(
        m[0][2],
        sub_mod(mul_mod(m[1][0], m[2][1], p), mul_mod(m[1][1], m[2][0], p), p),
        p,
    );
    add_mod(sub_mod(t0, t1, p), t2, p)
}

pub fn rref_and_nullspace_mod_p(mut mat: Vec<Vec<u64>>, p: u64) -> (usize, Vec<Vec<u64>>) {
    let rows = mat.len();
    if rows == 0 {
        return (0, Vec::new());
    }
    let cols = mat[0].len();
    let mut piv_cols = Vec::new();
    let mut is_piv = vec![false; cols];
    let mut r = 0usize;

    for c in 0..cols {
        if r >= rows {
            break;
        }
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] % p != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(p_idx) = piv else {
            continue;
        };
        mat.swap(r, p_idx);
        let inv = inv_mod(mat[r][c], p);
        for v in &mut mat[r] {
            *v = mul_mod(*v, inv, p);
        }
        for i in 0..rows {
            if i != r && mat[i][c] != 0 {
                let factor = mat[i][c];
                let piv_row = mat[r].clone();
                for (cell, &pv) in mat[i].iter_mut().zip(piv_row.iter()).skip(c) {
                    let sub = mul_mod(factor, pv, p);
                    *cell = sub_mod(*cell, sub, p);
                }
            }
        }
        piv_cols.push(c);
        is_piv[c] = true;
        r += 1;
    }

    let mut basis = Vec::new();
    for fc in 0..cols {
        if !is_piv[fc] {
            let mut v = vec![0u64; cols];
            v[fc] = 1;
            for (row_idx, &pc) in piv_cols.iter().enumerate() {
                v[pc] = neg_mod(mat[row_idx][fc], p);
            }
            basis.push(v);
        }
    }
    (r, basis)
}

pub fn rank_mod_p(mat: Vec<Vec<u64>>, p: u64) -> usize {
    let (r, _) = rref_and_nullspace_mod_p(mat, p);
    r
}

pub fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    let mut cur = Vec::with_capacity(k);
    fn rec(start: usize, n: usize, k: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == k {
            out.push(cur.clone());
            return;
        }
        let rem = k - cur.len();
        for i in start..=(n - rem) {
            cur.push(i);
            rec(i + 1, n, k, cur, out);
            cur.pop();
        }
    }
    if k <= n {
        rec(0, n, k, &mut cur, &mut out);
    }
    out
}

#[derive(Clone, Debug)]
pub struct PlantedMinRankInstance {
    pub m: usize,
    pub n: usize,
    pub r: usize,
    pub k_vars: usize,
    pub p: u64,
    pub x_star: Vec<u64>,
    pub mats: Vec<Vec<Vec<u64>>>, // M_0, M_1, ..., M_K
}

pub fn generate_planted_minrank(
    m: usize,
    n: usize,
    r: usize,
    k_vars: usize,
    p: u64,
    rng: &mut SplitMix64,
) -> PlantedMinRankInstance {
    let x_star: Vec<u64> = (0..k_vars).map(|_| rng.range_nonzero(p)).collect();
    // Plant M* = L * R with R = [I_r | R_right] and exact rank(M*) == r.
    let m_star = loop {
        let mut l_mat = vec![vec![0u64; r]; m];
        for row in &mut l_mat {
            for val in row.iter_mut() {
                *val = rng.range(p);
            }
        }
        let mut r_mat = vec![vec![0u64; n]; r];
        for (t, row) in r_mat.iter_mut().enumerate() {
            row[t] = 1;
            for val in row.iter_mut().skip(r) {
                *val = rng.range(p);
            }
        }
        let mut prod = vec![vec![0u64; n]; m];
        for i in 0..m {
            for j in 0..n {
                let mut acc = 0u64;
                for t in 0..r {
                    acc = add_mod(acc, mul_mod(l_mat[i][t], r_mat[t][j], p), p);
                }
                prod[i][j] = acc;
            }
        }
        if rank_mod_p(prod.clone(), p) == r {
            break prod;
        }
    };

    let mut mats = Vec::with_capacity(k_vars + 1);
    let mut m0 = m_star;
    let mut ms = Vec::with_capacity(k_vars);
    for &xk in &x_star {
        let mut mk = vec![vec![0u64; n]; m];
        for i in 0..m {
            for j in 0..n {
                let v = rng.range(p);
                mk[i][j] = v;
                m0[i][j] = sub_mod(m0[i][j], mul_mod(xk, v, p), p);
            }
        }
        ms.push(mk);
    }
    mats.push(m0);
    mats.extend(ms);
    PlantedMinRankInstance {
        m,
        n,
        r,
        k_vars,
        p,
        x_star,
        mats,
    }
}

pub fn eval_pencil(inst: &PlantedMinRankInstance, x: &[u64]) -> Vec<Vec<u64>> {
    let mut out = inst.mats[0].clone();
    for (k, &xk) in x.iter().enumerate() {
        for (out_row, mk_row) in out.iter_mut().zip(inst.mats[k + 1].iter()) {
            for (cell, &mv) in out_row.iter_mut().zip(mk_row.iter()) {
                *cell = add_mod(*cell, mul_mod(xk, mv, inst.p), inst.p);
            }
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct SmSolveResult {
    pub rows: usize,
    pub cols: usize,
    pub rank: usize,
    pub ker_dim: usize,
    pub recovered_x: Option<Vec<u64>>,
    pub exact_match: bool,
    pub wall_ms: f64,
}

/// Exact Support-Minors (SM) degree b=1 linearization solver over F_p.
pub fn solve_support_minors_b1(inst: &PlantedMinRankInstance) -> SmSolveResult {
    let t0 = Instant::now();
    let ts = combinations(inst.n, inst.r);
    let nc = ts.len();
    let mut t_idx = HashMap::with_capacity(nc);
    for (idx, t) in ts.iter().enumerate() {
        t_idx.insert(t.clone(), idx);
    }
    let js = combinations(inst.n, inst.r + 1);
    let ncols = (inst.k_vars + 1) * nc;
    let mut rows = Vec::with_capacity(inst.m * js.len());

    for i in 0..inst.m {
        for j_set in &js {
            let mut row = vec![0u64; ncols];
            for (pos, &j) in j_set.iter().enumerate() {
                let sign = if pos % 2 == 0 { 1u64 } else { inst.p - 1 };
                let t_sub: Vec<usize> = j_set.iter().copied().filter(|&x| x != j).collect();
                let ti = t_idx[&t_sub];
                for k in 0..=inst.k_vars {
                    let val = mul_mod(sign, inst.mats[k][i][j], inst.p);
                    if val != 0 {
                        let col = k * nc + ti;
                        row[col] = add_mod(row[col], val, inst.p);
                    }
                }
            }
            rows.push(row);
        }
    }

    let n_rows = rows.len();
    let (rk, ker) = rref_and_nullspace_mod_p(rows, inst.p);
    let ker_dim = ker.len();
    let mut recovered_x = None;
    let mut exact_match = false;
    if ker_dim == 1 {
        let v = &ker[0];
        if let Some(nz) = (0..nc).find(|&idx| v[idx] != 0) {
            let inv = inv_mod(v[nz], inst.p);
            let x_rec: Vec<u64> = (0..inst.k_vars)
                .map(|k| mul_mod(v[(k + 1) * nc + nz], inv, inst.p))
                .collect();
            let rank_ok = rank_mod_p(eval_pencil(inst, &x_rec), inst.p) == inst.r;
            exact_match = x_rec == inst.x_star && rank_ok;
            recovered_x = Some(x_rec);
        }
    }
    SmSolveResult {
        rows: n_rows,
        cols: ncols,
        rank: rk,
        ker_dim,
        recovered_x,
        exact_match,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// 5. Semaev S_3 Gram Matrix M_3(x_Q), psi_4_red(x_Q), and S_4 Matrix Slices
// ============================================================================

pub fn s3_eval(a: u64, b: u64, x1: u64, x2: u64, xq: u64, p: u64) -> u64 {
    let diff = sub_mod(x1, x2, p);
    let sum = add_mod(x1, x2, p);
    let prod = mul_mod(x1, x2, p);
    let t1 = mul_mod(mul_mod(xq, xq, p), mul_mod(diff, diff, p), p);
    let inner = add_mod(mul_mod(sum, add_mod(prod, a, p), p), mul_mod(2, b, p), p);
    let t2 = mul_mod(mul_mod(2, xq, p), inner, p);
    let pm = sub_mod(prod, a, p);
    let t3 = mul_mod(pm, pm, p);
    let t4 = mul_mod(mul_mod(4, b, p), sum, p);
    sub_mod(add_mod(sub_mod(t1, t2, p), t3, p), t4, p)
}

pub fn m3_matrix(a: u64, b: u64, xq: u64, p: u64) -> [[u64; 3]; 3] {
    let xq2 = mul_mod(xq, xq, p);
    let m00 = sub_mod(mul_mod(a, a, p), mul_mod(4, mul_mod(b, xq, p), p), p);
    let m01 = neg_mod(
        add_mod(mul_mod(2, mul_mod(a, xq, p), p), mul_mod(4, b, p), p),
        p,
    );
    let m02 = xq2;
    let m11 = neg_mod(add_mod(mul_mod(2, xq2, p), mul_mod(2, a, p), p), p);
    let m12 = neg_mod(mul_mod(2, xq, p), p);
    let m22 = 1 % p;
    [[m00, m01, m02], [m01, m11, m12], [m02, m12, m22]]
}

pub fn m3_quad_eval(m3: &[[u64; 3]; 3], x1: u64, x2: u64, p: u64) -> u64 {
    let v1 = [1u64, x1 % p, mul_mod(x1, x1, p)];
    let v2 = [1u64, x2 % p, mul_mod(x2, x2, p)];
    let mut acc = 0u64;
    for i in 0..3 {
        for j in 0..3 {
            let term = mul_mod(v1[i], mul_mod(m3[i][j], v2[j], p), p);
            acc = add_mod(acc, term, p);
        }
    }
    acc
}

/// Exact closed-form reduced 4-division polynomial:
/// psi_4(x, y) / (2y) = 2 * (x^6 + 5*A*x^4 + 20*B*x^3 - 5*A^2*x^2 - 4*A*B*x - 8*B^2 - A^3).
pub fn psi4_reduced(a: u64, b: u64, x: u64, p: u64) -> u64 {
    let x2 = mul_mod(x, x, p);
    let x3 = mul_mod(x2, x, p);
    let x4 = mul_mod(x2, x2, p);
    let x6 = mul_mod(x3, x3, p);
    let a2 = mul_mod(a, a, p);
    let a3 = mul_mod(a2, a, p);
    let b2 = mul_mod(b, b, p);

    let pos = add_mod(
        add_mod(x6, mul_mod(5, mul_mod(a, x4, p), p), p),
        mul_mod(20, mul_mod(b, x3, p), p),
        p,
    );
    let neg = add_mod(
        add_mod(
            mul_mod(5, mul_mod(a2, x2, p), p),
            mul_mod(4, mul_mod(mul_mod(a, b, p), x, p), p),
            p,
        ),
        add_mod(mul_mod(8, b2, p), a3, p),
        p,
    );
    mul_mod(2, sub_mod(pos, neg, p), p)
}

/// Exact S_4(x1, x2, x3, xQ) via resultant in z of S_3(x1, x2, z) and S_3(x3, xQ, z).
pub fn s4_eval_resultant(a: u64, b: u64, x1: u64, x2: u64, x3: u64, xq: u64, p: u64) -> u64 {
    let c2 = mul_mod(sub_mod(x1, x2, p), sub_mod(x1, x2, p), p);
    let s12 = add_mod(x1, x2, p);
    let p12 = mul_mod(x1, x2, p);
    let c1 = neg_mod(
        mul_mod(
            2,
            add_mod(mul_mod(s12, add_mod(p12, a, p), p), mul_mod(2, b, p), p),
            p,
        ),
        p,
    );
    let c0 = sub_mod(
        mul_mod(sub_mod(p12, a, p), sub_mod(p12, a, p), p),
        mul_mod(4, mul_mod(b, s12, p), p),
        p,
    );

    let d2 = mul_mod(sub_mod(x3, xq, p), sub_mod(x3, xq, p), p);
    let s3q = add_mod(x3, xq, p);
    let p3q = mul_mod(x3, xq, p);
    let d1 = neg_mod(
        mul_mod(
            2,
            add_mod(mul_mod(s3q, add_mod(p3q, a, p), p), mul_mod(2, b, p), p),
            p,
        ),
        p,
    );
    let d0 = sub_mod(
        mul_mod(sub_mod(p3q, a, p), sub_mod(p3q, a, p), p),
        mul_mod(4, mul_mod(b, s3q, p), p),
        p,
    );

    let t1 = sub_mod(mul_mod(c2, d0, p), mul_mod(c0, d2, p), p);
    let t2 = sub_mod(mul_mod(c2, d1, p), mul_mod(c1, d2, p), p);
    let t3 = sub_mod(mul_mod(c1, d0, p), mul_mod(c0, d1, p), p);
    sub_mod(mul_mod(t1, t1, p), mul_mod(t2, t3, p), p)
}

fn poly2d_sub(a: &[[u64; 5]; 5], b: &[[u64; 5]; 5], p: u64) -> [[u64; 5]; 5] {
    let mut out = [[0u64; 5]; 5];
    for i in 0..5 {
        for j in 0..5 {
            out[i][j] = sub_mod(a[i][j], b[i][j], p);
        }
    }
    out
}

fn poly2d_scale(a: &[[u64; 5]; 5], s: u64, p: u64) -> [[u64; 5]; 5] {
    let mut out = [[0u64; 5]; 5];
    for i in 0..5 {
        for j in 0..5 {
            out[i][j] = mul_mod(a[i][j], s, p);
        }
    }
    out
}

fn poly2d_mul_deg2(a: &[[u64; 5]; 5], b: &[[u64; 5]; 5], p: u64) -> [[u64; 5]; 5] {
    let mut out = [[0u64; 5]; 5];
    for i1 in 0..3 {
        for j1 in 0..3 {
            let v1 = a[i1][j1];
            if v1 == 0 {
                continue;
            }
            for i2 in 0..3 {
                for j2 in 0..3 {
                    let v2 = b[i2][j2];
                    if v2 != 0 {
                        out[i1 + i2][j1 + j2] =
                            add_mod(out[i1 + i2][j1 + j2], mul_mod(v1, v2, p), p);
                    }
                }
            }
        }
    }
    out
}

/// Unique 5x5 symmetric bilinear matrix M_4^(5x5)(x3, xQ) in [1..x1^4] x [1..x2^4].
pub fn m4_matrix_5x5(a: u64, b: u64, x3: u64, xq: u64, p: u64) -> [[u64; 5]; 5] {
    let mut c2 = [[0u64; 5]; 5];
    c2[2][0] = 1 % p;
    c2[1][1] = neg_mod(2, p);
    c2[0][2] = 1 % p;

    let mut c1 = [[0u64; 5]; 5];
    c1[2][1] = neg_mod(2, p);
    c1[1][2] = neg_mod(2, p);
    c1[1][0] = neg_mod(mul_mod(2, a, p), p);
    c1[0][1] = neg_mod(mul_mod(2, a, p), p);
    c1[0][0] = neg_mod(mul_mod(4, b, p), p);

    let mut c0 = [[0u64; 5]; 5];
    c0[2][2] = 1 % p;
    c0[1][1] = neg_mod(mul_mod(2, a, p), p);
    c0[0][0] = mul_mod(a, a, p);
    c0[1][0] = neg_mod(mul_mod(4, b, p), p);
    c0[0][1] = neg_mod(mul_mod(4, b, p), p);

    let d2 = mul_mod(sub_mod(x3, xq, p), sub_mod(x3, xq, p), p);
    let s3q = add_mod(x3, xq, p);
    let p3q = mul_mod(x3, xq, p);
    let d1 = neg_mod(
        mul_mod(
            2,
            add_mod(mul_mod(s3q, add_mod(p3q, a, p), p), mul_mod(2, b, p), p),
            p,
        ),
        p,
    );
    let d0 = sub_mod(
        mul_mod(sub_mod(p3q, a, p), sub_mod(p3q, a, p), p),
        mul_mod(4, mul_mod(b, s3q, p), p),
        p,
    );

    let t1 = poly2d_sub(&poly2d_scale(&c2, d0, p), &poly2d_scale(&c0, d2, p), p);
    let t2 = poly2d_sub(&poly2d_scale(&c2, d1, p), &poly2d_scale(&c1, d2, p), p);
    let t3 = poly2d_sub(&poly2d_scale(&c1, d0, p), &poly2d_scale(&c0, d1, p), p);
    poly2d_sub(&poly2d_mul_deg2(&t1, &t1, p), &poly2d_mul_deg2(&t2, &t3, p), p)
}

pub fn m4_5x5_eval(m5: &[[u64; 5]; 5], x1: u64, x2: u64, p: u64) -> u64 {
    let mut v1 = [1u64; 5];
    let mut v2 = [1u64; 5];
    for i in 1..5 {
        v1[i] = mul_mod(v1[i - 1], x1, p);
        v2[i] = mul_mod(v2[i - 1], x2, p);
    }
    let mut acc = 0u64;
    for i in 0..5 {
        for j in 0..5 {
            acc = add_mod(acc, mul_mod(v1[i], mul_mod(m5[i][j], v2[j], p), p), p);
        }
    }
    acc
}

/// Canonical 6x6 symmetric Gram matrix M_4^(6x6)(x3, xQ) in degree<=2 (e1, e2) monomials:
/// basis = [1, e1, e2, e1^2, e1*e2, e2^2] where e1 = x1 + x2, e2 = x1 * x2.
pub fn m4_matrix_6x6_sym(a: u64, b: u64, x3: u64, xq: u64, p: u64) -> [[u64; 6]; 6] {
    let mut c2 = [[0u64; 5]; 5];
    c2[2][0] = 1 % p;
    c2[0][1] = neg_mod(4, p);

    let mut c1 = [[0u64; 5]; 5];
    c1[1][1] = neg_mod(2, p);
    c1[1][0] = neg_mod(mul_mod(2, a, p), p);
    c1[0][0] = neg_mod(mul_mod(4, b, p), p);

    let mut c0 = [[0u64; 5]; 5];
    c0[0][2] = 1 % p;
    c0[0][1] = neg_mod(mul_mod(2, a, p), p);
    c0[0][0] = mul_mod(a, a, p);
    c0[1][0] = neg_mod(mul_mod(4, b, p), p);

    let d2 = mul_mod(sub_mod(x3, xq, p), sub_mod(x3, xq, p), p);
    let s3q = add_mod(x3, xq, p);
    let p3q = mul_mod(x3, xq, p);
    let d1 = neg_mod(
        mul_mod(
            2,
            add_mod(mul_mod(s3q, add_mod(p3q, a, p), p), mul_mod(2, b, p), p),
            p,
        ),
        p,
    );
    let d0 = sub_mod(
        mul_mod(sub_mod(p3q, a, p), sub_mod(p3q, a, p), p),
        mul_mod(4, mul_mod(b, s3q, p), p),
        p,
    );

    let t1 = poly2d_sub(&poly2d_scale(&c2, d0, p), &poly2d_scale(&c0, d2, p), p);
    let t2 = poly2d_sub(&poly2d_scale(&c2, d1, p), &poly2d_scale(&c1, d2, p), p);
    let t3 = poly2d_sub(&poly2d_scale(&c1, d0, p), &poly2d_scale(&c0, d1, p), p);
    let poly = poly2d_sub(&poly2d_mul_deg2(&t1, &t1, p), &poly2d_mul_deg2(&t2, &t3, p), p);

    const BASIS: [(usize, usize); 6] = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)];
    let mut mult = [[0u64; 5]; 5];
    for &(a1, b1) in &BASIS {
        for &(a2, b2) in &BASIS {
            mult[a1 + a2][b1 + b2] += 1;
        }
    }
    let mut m6 = [[0u64; 6]; 6];
    for (i, &(a1, b1)) in BASIS.iter().enumerate() {
        for (j, &(a2, b2)) in BASIS.iter().enumerate() {
            let c = poly[a1 + a2][b1 + b2];
            if c != 0 {
                m6[i][j] = mul_mod(c, inv_mod(mult[a1 + a2][b1 + b2], p), p);
            }
        }
    }
    m6
}

pub fn m4_6x6_eval(m6: &[[u64; 6]; 6], x1: u64, x2: u64, p: u64) -> u64 {
    let e1 = add_mod(x1, x2, p);
    let e2 = mul_mod(x1, x2, p);
    let v = [
        1u64,
        e1,
        e2,
        mul_mod(e1, e1, p),
        mul_mod(e1, e2, p),
        mul_mod(e2, e2, p),
    ];
    let mut acc = 0u64;
    for i in 0..6 {
        for j in 0..6 {
            acc = add_mod(acc, mul_mod(v[i], mul_mod(m6[i][j], v[j], p), p), p);
        }
    }
    acc
}

// ============================================================================
// 6. Sparse Multivariate Polynomials & Live msolve 0.11.0 F4 Interface
// ============================================================================

#[derive(Clone, Debug)]
pub struct MultiPoly {
    pub nvars: usize,
    pub p: u64,
    pub terms: Vec<(Vec<u16>, u64)>,
}

impl MultiPoly {
    pub fn zero(nvars: usize, p: u64) -> Self {
        Self {
            nvars,
            p,
            terms: Vec::new(),
        }
    }

    pub fn constant(nvars: usize, c: u64, p: u64) -> Self {
        let mut mp = Self::zero(nvars, p);
        let c = c % p;
        if c != 0 {
            mp.terms.push((vec![0u16; nvars], c));
        }
        mp
    }

    pub fn add_term(&mut self, exp: Vec<u16>, coeff: u64) {
        let c = coeff % self.p;
        if c == 0 {
            return;
        }
        if let Some(pos) = self.terms.iter().position(|(e, _)| *e == exp) {
            let nc = add_mod(self.terms[pos].1, c, self.p);
            if nc == 0 {
                self.terms.swap_remove(pos);
            } else {
                self.terms[pos].1 = nc;
            }
        } else {
            self.terms.push((exp, c));
        }
    }

    pub fn is_constant_one(&self) -> bool {
        self.terms.len() == 1 && self.terms[0].0.iter().all(|&e| e == 0) && self.terms[0].1 != 0
    }

    pub fn eval(&self, vals: &[u64]) -> u64 {
        let mut acc = 0u64;
        for (exp, coeff) in &self.terms {
            let mut prod = *coeff;
            for (vi, &e) in exp.iter().enumerate() {
                if e > 0 {
                    prod = mul_mod(prod, pow_mod(vals[vi], u64::from(e), self.p), self.p);
                }
            }
            acc = add_mod(acc, prod, self.p);
        }
        acc
    }

    /// If this polynomial is univariate linear `a * v_idx + b = 0`, return `Some((v_idx, -b/a))`.
    pub fn as_linear_var_assignment(&self) -> Option<(usize, u64)> {
        if self.terms.is_empty() || self.terms.len() > 2 {
            return None;
        }
        let mut var_term: Option<(usize, u64)> = None;
        let mut const_term = 0u64;
        for (exp, coeff) in &self.terms {
            let deg: u16 = exp.iter().sum();
            if deg == 0 {
                const_term = add_mod(const_term, *coeff, self.p);
            } else if deg == 1 {
                if var_term.is_some() {
                    return None;
                }
                let vi = exp.iter().position(|&e| e == 1)?;
                var_term = Some((vi, *coeff));
            } else {
                return None;
            }
        }
        let (vi, a) = var_term?;
        Some((vi, mul_mod(neg_mod(const_term, self.p), inv_mod(a, self.p), self.p)))
    }
}

static TMP_SEQ: AtomicU64 = AtomicU64::new(0);

struct TempDirGuard {
    dir: PathBuf,
}

impl TempDirGuard {
    fn create() -> Self {
        let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let pid = std::process::id();
        let dir = std::env::temp_dir().join(format!("minrank-sm-msolve-{pid}-{seq}"));
        fs::create_dir_all(&dir).expect("create temp msolve dir");
        Self { dir }
    }
}

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

#[derive(Clone, Debug)]
pub struct MsolveRun {
    pub censored: bool,
    pub unsat: bool,
    pub max_f4_degree: u32,
    pub peak_rows: u64,
    pub peak_cols: u64,
    pub peak_f4_cells: u64,
    pub total_f4_rows: u64,
    pub f4_rounds: u64,
    pub basis_size: usize,
    pub wall_ms: f64,
    pub basis: Vec<MultiPoly>,
}

fn parse_msolve_telemetry(log: &str) -> (u32, u64, u64, u64, u64, u64) {
    let mut max_deg = 0u32;
    let mut peak_rows = 0u64;
    let mut peak_cols = 0u64;
    let mut peak_cells = 0u64;
    let mut total_rows = 0u64;
    let mut f4_rounds = 0u64;

    for line in log.lines() {
        let tokens: Vec<&str> = line.split_whitespace().collect();
        if tokens.len() >= 7 && tokens[4] == "x" {
            if let (Ok(deg), Ok(rows), Ok(cols)) = (
                tokens[0].parse::<u32>(),
                tokens[3].parse::<u64>(),
                tokens[5].parse::<u64>(),
            ) {
                f4_rounds += 1;
                max_deg = max_deg.max(deg);
                total_rows = total_rows.saturating_add(rows);
                let cells = rows.saturating_mul(cols);
                if cells >= peak_cells {
                    peak_cells = cells;
                    peak_rows = rows;
                    peak_cols = cols;
                }
            }
        }
    }
    (
        max_deg,
        peak_rows,
        peak_cols,
        peak_cells,
        total_rows,
        f4_rounds,
    )
}

pub fn parse_msolve_gb(out_text: &str, var_names: &[String], p: u64) -> (bool, Vec<MultiPoly>) {
    let mut var_map = HashMap::with_capacity(var_names.len());
    for (i, name) in var_names.iter().enumerate() {
        var_map.insert(name.as_str(), i);
    }

    let cleaned: String = out_text
        .lines()
        .filter(|l| !l.trim_start().starts_with('#'))
        .collect::<Vec<&str>>()
        .join("");

    let Some(start) = cleaned.find('[') else {
        return (false, Vec::new());
    };
    let Some(end) = cleaned.rfind(']') else {
        return (false, Vec::new());
    };
    let body = cleaned[start + 1..end].trim();
    if body == "1" || body == "-1" {
        return (true, vec![MultiPoly::constant(var_names.len(), 1, p)]);
    }
    if body.is_empty() {
        return (false, Vec::new());
    }

    let mut basis = Vec::new();
    for raw_poly in body.split(',') {
        let s = raw_poly.trim();
        if s.is_empty() {
            continue;
        }
        let mut mp = MultiPoly::zero(var_names.len(), p);
        let bytes = s.as_bytes();
        let mut pos = 0usize;
        while pos < bytes.len() {
            while pos < bytes.len() && bytes[pos].is_ascii_whitespace() {
                pos += 1;
            }
            if pos >= bytes.len() {
                break;
            }
            let mut negative = false;
            if bytes[pos] == b'+' {
                pos += 1;
            } else if bytes[pos] == b'-' {
                negative = true;
                pos += 1;
            }
            let term_start = pos;
            while pos < bytes.len() && bytes[pos] != b'+' && bytes[pos] != b'-' {
                pos += 1;
            }
            let term_str = s[term_start..pos].trim();
            if term_str.is_empty() {
                continue;
            }
            let mut coeff = 1u64;
            let mut exp = vec![0u16; var_names.len()];
            for factor in term_str.split('*') {
                let f = factor.trim();
                if f.is_empty() {
                    continue;
                }
                if let Ok(num) = f.parse::<u64>() {
                    coeff = mul_mod(coeff, num, p);
                } else if let Some((vname, pow_s)) = f.split_once('^') {
                    let vi = *var_map
                        .get(vname.trim())
                        .unwrap_or_else(|| panic!("unknown variable {vname}"));
                    let e: u16 = pow_s.trim().parse().expect("exponent u16");
                    exp[vi] += e;
                } else {
                    let vi = *var_map
                        .get(f)
                        .unwrap_or_else(|| panic!("unknown variable {f}"));
                    exp[vi] += 1;
                }
            }
            if negative {
                coeff = neg_mod(coeff, p);
            }
            mp.add_term(exp, coeff);
        }
        if mp.is_constant_one() {
            return (true, vec![mp]);
        }
        basis.push(mp);
    }
    (false, basis)
}

/// Invoke `msolve 0.11.0` with canonical deterministic single-threaded DRL F4 flags and strict wall timeout.
pub fn run_msolve_f4(
    var_names: &[String],
    p: u64,
    poly_strings: &[String],
    timeout_ms: u64,
) -> MsolveRun {
    let guard = TempDirGuard::create();
    let inp_path = guard.dir.join("in.ms");
    let out_path = guard.dir.join("out.ms");
    let log_path = guard.dir.join("log.txt");

    let mut content = String::with_capacity(poly_strings.len() * 128);
    content.push_str(&var_names.join(","));
    content.push('\n');
    content.push_str(&p.to_string());
    content.push('\n');
    content.push_str(&poly_strings.join(",\n"));
    content.push('\n');
    fs::write(&inp_path, content).expect("write msolve input");

    let log_file_out = fs::File::create(&log_path).expect("create log");
    let log_file_err = log_file_out.try_clone().expect("clone log");

    let t0 = Instant::now();
    let mut child = Command::new("msolve")
        .args([
            "-g",
            "2",
            "-v",
            "2",
            "-t",
            "1",
            "--signature-f4",
            "0",
            "-f",
        ])
        .arg(&inp_path)
        .arg("-o")
        .arg(&out_path)
        .stdout(Stdio::from(log_file_out))
        .stderr(Stdio::from(log_file_err))
        .spawn()
        .expect("spawn msolve");

    let deadline = Duration::from_millis(timeout_ms);
    let mut censored = false;
    loop {
        if let Some(status) = child.try_wait().expect("try_wait msolve") {
            assert!(status.success(), "msolve failed with status {status}");
            break;
        }
        if t0.elapsed() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            censored = true;
            break;
        }
        thread::sleep(Duration::from_millis(3));
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    if censored {
        return MsolveRun {
            censored: true,
            unsat: false,
            max_f4_degree: 0,
            peak_rows: 0,
            peak_cols: 0,
            peak_f4_cells: 0,
            total_f4_rows: 0,
            f4_rounds: 0,
            basis_size: 0,
            wall_ms,
            basis: Vec::new(),
        };
    }

    let combined = fs::read_to_string(&log_path).unwrap_or_default();
    let (max_f4_degree, peak_rows, peak_cols, peak_f4_cells, total_f4_rows, f4_rounds) =
        parse_msolve_telemetry(&combined);
    let out_text = fs::read_to_string(&out_path).expect("read msolve output");
    let (unsat, basis) = parse_msolve_gb(&out_text, var_names, p);
    let basis_size = basis.len();

    MsolveRun {
        censored: false,
        unsat,
        max_f4_degree,
        peak_rows,
        peak_cols,
        peak_f4_cells,
        total_f4_rows,
        f4_rounds,
        basis_size,
        wall_ms,
        basis,
    }
}

pub fn basis_vanishes_at(run: &MsolveRun, vals: &[u64]) -> bool {
    if run.censored || run.unsat {
        return false;
    }
    run.basis.iter().all(|poly| poly.eval(vals) == 0)
}

/// Build and solve Kipnis-Shamir (KS) system M(x) * [K; I_{n-r}] = 0 via live msolve 0.11.0.
pub fn solve_ks_minrank_msolve(
    inst: &PlantedMinRankInstance,
    timeout_ms: u64,
) -> (MsolveRun, Option<Vec<u64>>, bool) {
    let mut vars = Vec::with_capacity(inst.k_vars + inst.r * (inst.n - inst.r));
    for k in 0..inst.k_vars {
        vars.push(format!("x{}", k + 1));
    }
    for t in 0..inst.r {
        for c in 0..(inst.n - inst.r) {
            vars.push(format!("k{t}_{c}"));
        }
    }

    let mut polys = Vec::with_capacity(inst.m * (inst.n - inst.r));
    for i in 0..inst.m {
        for c in 0..(inst.n - inst.r) {
            let mut terms = Vec::new();
            for t in 0..inst.r {
                let kv = format!("k{t}_{c}");
                let c0 = inst.mats[0][i][t];
                if c0 != 0 {
                    terms.push(format!("{c0}*{kv}"));
                }
                for k in 0..inst.k_vars {
                    let ck = inst.mats[k + 1][i][t];
                    if ck != 0 {
                        terms.push(format!("{ck}*x{}*{kv}", k + 1));
                    }
                }
            }
            let j_id = inst.r + c;
            let c0 = inst.mats[0][i][j_id];
            if c0 != 0 {
                terms.push(format!("{c0}"));
            }
            for k in 0..inst.k_vars {
                let ck = inst.mats[k + 1][i][j_id];
                if ck != 0 {
                    terms.push(format!("{ck}*x{}", k + 1));
                }
            }
            if terms.is_empty() {
                polys.push("0".to_string());
            } else {
                polys.push(terms.join(" + "));
            }
        }
    }

    let run = run_msolve_f4(&vars, inst.p, &polys, timeout_ms);
    if run.censored || run.unsat {
        return (run, None, false);
    }
    let mut rec = vec![None; inst.k_vars];
    for poly in &run.basis {
        if let Some((vi, val)) = poly.as_linear_var_assignment() {
            if vi < inst.k_vars {
                rec[vi] = Some(val);
            }
        }
    }
    if rec.iter().all(Option::is_some) {
        let x_rec: Vec<u64> = rec.into_iter().map(Option::unwrap).collect();
        let ok = x_rec == inst.x_star && rank_mod_p(eval_pencil(inst, &x_rec), inst.p) == inst.r;
        (run, Some(x_rec), ok)
    } else {
        (run, None, false)
    }
}

/// Polynomial formatting helpers for Panel 3.
pub fn poly_coeffs_from_roots(roots: &[u64], p: u64) -> Vec<u64> {
    let mut coeffs = vec![1u64];
    for &r in roots {
        let mut nc = vec![0u64; coeffs.len() + 1];
        for (i, &c) in coeffs.iter().enumerate() {
            nc[i] = sub_mod(nc[i], mul_mod(c, r, p), p);
            nc[i + 1] = add_mod(nc[i + 1], c, p);
        }
        coeffs = nc;
    }
    coeffs
}

pub fn format_univariate(coeffs: &[u64], var: &str, p: u64) -> String {
    let mut terms = Vec::new();
    for (deg, &raw_c) in coeffs.iter().enumerate() {
        let c = raw_c % p;
        if c == 0 {
            continue;
        }
        if deg == 0 {
            terms.push(format!("{c}"));
        } else if deg == 1 {
            terms.push(format!("{c}*{var}"));
        } else {
            terms.push(format!("{c}*{var}^{deg}"));
        }
    }
    if terms.is_empty() {
        "0".to_string()
    } else {
        terms.join(" + ")
    }
}

pub fn format_s3_poly(a: u64, b: u64, xq: u64, p: u64) -> String {
    let m3 = m3_matrix(a, b, xq, p);
    let pairs = [
        (m3[2][2], "x1^2*x2^2"),
        (m3[1][2], "x1^2*x2"),
        (m3[2][1], "x1*x2^2"),
        (m3[0][2], "x1^2"),
        (m3[2][0], "x2^2"),
        (m3[1][1], "x1*x2"),
        (m3[0][1], "x1"),
        (m3[1][0], "x2"),
        (m3[0][0], ""),
    ];
    let mut terms = Vec::new();
    for (c, mon) in pairs {
        if c == 0 {
            continue;
        }
        if mon.is_empty() {
            terms.push(format!("{c}"));
        } else {
            terms.push(format!("{c}*{mon}"));
        }
    }
    terms.join(" + ")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn m3_det_equals_psi4_reduced_and_s3_quad() {
        let p = 307u64;
        let mut rng = SplitMix64::new(12345);
        let c = find_prime_order_curve_for_p(p, false, &mut rng);
        for xq in 0..p {
            let m3 = m3_matrix(c.a, c.b, xq, p);
            assert_eq!(det3_mod_p(&m3, p), psi4_reduced(c.a, c.b, xq, p));
            let x1 = (xq * 7 + 3) % p;
            let x2 = (xq * 13 + 5) % p;
            assert_eq!(
                s3_eval(c.a, c.b, x1, x2, xq, p),
                m3_quad_eval(&m3, x1, x2, p)
            );
            if c.lift_x(xq).is_some() {
                assert_ne!(det3_mod_p(&m3, p), 0, "prime-order curve has no 4-torsion");
            }
        }
    }

    #[test]
    fn s4_5x5_and_6x6_exact_eval_parity() {
        let p = 307u64;
        let mut rng = SplitMix64::new(54321);
        let c = find_prime_order_curve_for_p(p, false, &mut rng);
        for i in 0..24u64 {
            let x1 = (i * 11 + 2) % p;
            let x2 = (i * 19 + 5) % p;
            let x3 = (i * 23 + 7) % p;
            let xq = (i * 29 + 13) % p;
            let direct = s4_eval_resultant(c.a, c.b, x1, x2, x3, xq, p);
            let m5 = m4_matrix_5x5(c.a, c.b, x3, xq, p);
            let m6 = m4_matrix_6x6_sym(c.a, c.b, x3, xq, p);
            assert_eq!(direct, m4_5x5_eval(&m5, x1, x2, p));
            assert_eq!(direct, m4_6x6_eval(&m6, x1, x2, p));
        }
    }

    #[test]
    fn planted_minrank_sm_b1_and_ks_msolve_recover_exact() {
        let mut rng = SplitMix64::new(99999);
        let inst = generate_planted_minrank(5, 5, 2, 4, 1009, &mut rng);
        let sm = solve_support_minors_b1(&inst);
        assert!(sm.exact_match);
        assert_eq!(sm.ker_dim, 1);
        let (ks_run, ks_rec, ks_ok) = solve_ks_minrank_msolve(&inst, 2000);
        assert!(!ks_run.censored);
        assert!(ks_ok);
        assert_eq!(ks_rec.unwrap(), inst.x_star);
    }

    #[test]
    fn collinear_rank2_and_pollard_rho_verify() {
        let mut rng = SplitMix64::new(77777);
        let c = generate_prime_order_curve(12, false, &mut rng);
        let p1 = c.random_point(&mut rng);
        let p2 = c.random_point(&mut rng);
        let q = c.add(p1, p2);
        if let (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2), EcPoint::Affine(xq, yq)) =
            (p1, p2, q)
        {
            if x1 != x2 {
                let mat = vec![
                    vec![1, x1, y1],
                    vec![1, x2, y2],
                    vec![1, xq, neg_mod(yq, c.p)],
                ];
                assert_eq!(rank_mod_p(mat, c.p), 2);
                assert_eq!(s3_eval(c.a, c.b, x1, x2, xq, c.p), 0);
            }
        }
        let k = rng.range_nonzero(c.order);
        let target = c.mul(c.gen, k);
        let res = pollard_rho_w_brent(&c, target, k, 16, &mut rng);
        assert!(res.verified);
    }
}
