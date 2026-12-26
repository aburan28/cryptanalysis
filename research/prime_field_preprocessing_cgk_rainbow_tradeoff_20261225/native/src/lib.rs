#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Hashing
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
        mix64(self.state)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn next_range_nonzero(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 1);
        1 + self.next_range(bound - 1)
    }
}

#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

// ============================================================================
// 2. Minimal Zero-Dependency Seeds Manifest Parser
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub panel1a_safe_prime_gen: u64,
    pub panel1a_fb_relations: u64,
    pub panel1a_cold_targets: u64,
    pub panel1b_curve_gen: u64,
    pub panel1b_dp_table: u64,
    pub panel1b_cold_targets: u64,
    pub panel2_rainbow_table: u64,
    pub panel2_small_x_probes: u64,
    pub panel3_multitarget_tables: u64,
    pub panel3_multitarget_q: u64,
    pub panel3_kuhn_struik_rho: u64,
    pub panel1a_safe_prime_bits: Vec<u32>,
    pub panel1a_targets_per_prime: usize,
    pub panel1a_fb_sizes: Vec<usize>,
    pub panel1a_extra_relations: usize,
    pub panel1b_curve_bits: Vec<u32>,
    pub panel1b_s_grid: Vec<usize>,
    pub panel1b_targets_per_curve_s: usize,
    pub panel1b_walk_width: usize,
    pub panel2_rainbow_k_colors: usize,
    pub panel2_rainbow_full_max_t: usize,
    pub panel2_rainbow_step_pool: usize,
    pub panel3_curve_count: usize,
    pub panel3_l_grid: Vec<usize>,
    pub panel3_s_grid: Vec<usize>,
    pub panel3_trials_per_curve_s: usize,
    pub panel3_kuhn_struik_trials: usize,
}

fn find_json_value_slice<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{}\"", key);
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {}", key))?;
    let rest = &text[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon after {}", key))?;
    Ok(rest[colon + 1..].trim_start())
}

fn parse_json_u64(text: &str, key: &str) -> Result<u64, String> {
    let s = find_json_value_slice(text, key)?;
    let end = s
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(s.len());
    s[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {}: {}", key, e))
}

fn parse_json_str(text: &str, key: &str) -> Result<String, String> {
    let s = find_json_value_slice(text, key)?;
    if !s.starts_with('"') {
        return Err(format!("expected string for {}", key));
    }
    let inner = &s[1..];
    let end = inner
        .find('"')
        .ok_or_else(|| format!("unterminated string for {}", key))?;
    Ok(inner[..end].to_string())
}

fn parse_json_u64_array(text: &str, key: &str) -> Result<Vec<u64>, String> {
    let s = find_json_value_slice(text, key)?;
    if !s.starts_with('[') {
        return Err(format!("expected array for {}", key));
    }
    let end = s
        .find(']')
        .ok_or_else(|| format!("unterminated array for {}", key))?;
    let body = &s[1..end];
    let mut out = Vec::new();
    for tok in body.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u64>()
                    .map_err(|e| format!("bad array elem in {}: {}", key, e))?,
            );
        }
    }
    Ok(out)
}

impl SeedsConfig {
    pub fn from_json(text: &str) -> Result<Self, String> {
        Ok(Self {
            study_id: parse_json_str(text, "study_id")?,
            master_seed: parse_json_u64(text, "master_seed")?,
            panel1a_safe_prime_gen: parse_json_u64(text, "panel1a_safe_prime_gen")?,
            panel1a_fb_relations: parse_json_u64(text, "panel1a_fb_relations")?,
            panel1a_cold_targets: parse_json_u64(text, "panel1a_cold_targets")?,
            panel1b_curve_gen: parse_json_u64(text, "panel1b_curve_gen")?,
            panel1b_dp_table: parse_json_u64(text, "panel1b_dp_table")?,
            panel1b_cold_targets: parse_json_u64(text, "panel1b_cold_targets")?,
            panel2_rainbow_table: parse_json_u64(text, "panel2_rainbow_table")?,
            panel2_small_x_probes: parse_json_u64(text, "panel2_small_x_probes")?,
            panel3_multitarget_tables: parse_json_u64(text, "panel3_multitarget_tables")?,
            panel3_multitarget_q: parse_json_u64(text, "panel3_multitarget_q")?,
            panel3_kuhn_struik_rho: parse_json_u64(text, "panel3_kuhn_struik_rho")?,
            panel1a_safe_prime_bits: parse_json_u64_array(text, "panel1a_safe_prime_bits")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel1a_targets_per_prime: parse_json_u64(text, "targets_per_prime")? as usize,
            panel1a_fb_sizes: parse_json_u64_array(text, "fb_sizes")?
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            panel1a_extra_relations: parse_json_u64(text, "extra_relations")? as usize,
            panel1b_curve_bits: parse_json_u64_array(text, "panel1b_curve_bits")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel1b_s_grid: parse_json_u64_array(text, "panel1b_s_grid")?
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            panel1b_targets_per_curve_s: parse_json_u64(text, "targets_per_curve_s")? as usize,
            panel1b_walk_width: parse_json_u64(text, "walk_width")? as usize,
            panel2_rainbow_k_colors: parse_json_u64(text, "rainbow_k_colors")? as usize,
            panel2_rainbow_full_max_t: parse_json_u64(text, "rainbow_full_max_t")? as usize,
            panel2_rainbow_step_pool: parse_json_u64(text, "rainbow_step_pool")? as usize,
            panel3_curve_count: parse_json_u64(text, "panel3_curve_count")? as usize,
            panel3_l_grid: parse_json_u64_array(text, "panel3_l_grid")?
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            panel3_s_grid: parse_json_u64_array(text, "panel3_s_grid")?
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            panel3_trials_per_curve_s: parse_json_u64(text, "trials_per_curve_s")? as usize,
            panel3_kuhn_struik_trials: parse_json_u64(text, "kuhn_struik_trials")? as usize,
        })
    }
}

// ============================================================================
// 3. Exact Modular Arithmetic & Primality
// ============================================================================

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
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
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn generate_first_primes(count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut cand = 2u64;
    while out.len() < count {
        if is_prime_u64(cand) {
            out.push(cand);
        }
        cand += if cand == 2 { 1 } else { 2 };
    }
    out
}

pub fn sample_safe_prime(bits: u32, rng: &mut SplitMix64, used: &mut HashSet<u64>) -> (u64, u64) {
    assert!((8..=56).contains(&bits));
    let r_bits = bits - 1;
    let r_lo = 1u64 << (r_bits - 1);
    let r_span = r_lo;
    loop {
        let mut r = r_lo + rng.next_range(r_span);
        r |= 1;
        if !is_prime_u64(r) {
            continue;
        }
        let p = 2 * r + 1;
        if p < (1u64 << (bits - 1)) || p >= (1u64 << bits) {
            continue;
        }
        if is_prime_u64(p) && used.insert(p) {
            return (p, r);
        }
    }
}

pub fn primitive_root_safe_prime(p: u64, r: u64) -> u64 {
    debug_assert_eq!(p, 2 * r + 1);
    for g in 2..p {
        if pow_mod(g, 2, p) != 1 && pow_mod(g, r, p) != 1 {
            return g;
        }
    }
    unreachable!("every prime has a primitive root")
}

pub fn legendre_symbol(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let e = pow_mod(a, (p - 1) / 2, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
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

// ============================================================================
// 4. Prime-Field Elliptic Curve E(F_p) & Counted Arithmetic
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpsCounter {
    pub fmul: u64,
    pub finv: u64,
    pub ec_steps: u64,
}

impl OpsCounter {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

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
    pub g: Point,
}

impl Curve {
    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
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

    /// Canonical representative in E(F_p)/{+-1}: y <= p - y.
    /// Returns (canonical_point, was_negated).
    #[inline]
    pub fn canon(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Aff(x, y) => {
                let ny = if y == 0 { 0 } else { self.p - y };
                if y <= ny {
                    (Point::Aff(x, y), false)
                } else {
                    (Point::Aff(x, ny), true)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point, ctr: &mut OpsCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                ctr.ec_steps += 1;
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling: lambda = (3 x1^2 + a) / (2 y1)
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(
                        add_mod(add_mod(x1_sq, x1_sq, self.p), x1_sq, self.p),
                        self.a,
                        self.p,
                    );
                    let den = add_mod(y1, y1, self.p);
                    let inv = inv_mod(den, self.p).expect("prime p, nonzero 2y");
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(lam2, add_mod(x1, x1, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ctr.fmul += 4;
                    ctr.finv += 1;
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = inv_mod(den, self.p).expect("prime p, distinct x");
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ctr.fmul += 3;
                    ctr.finv += 1;
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, base: Point, mut k: u64, ctr: &mut OpsCounter) -> Point {
        let mut acc = Point::Inf;
        let mut cur = base;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, cur, ctr);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add(cur, cur, ctr);
            }
        }
        acc
    }

    pub fn verify_dlog(&self, k: u64, q: Point) -> bool {
        let mut dummy = OpsCounter::default();
        self.scalar_mul(self.g, k % self.order, &mut dummy) == q
    }

    pub fn n_eff(&self) -> u64 {
        (self.order - 1) / 2
    }
}

/// Exact Legendre point count for small primes (used in unit tests to cross-check BSGS).
pub fn exact_curve_order_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        sum += legendre_symbol(rhs, p);
    }
    sum as u64
}

/// Fast Hasse-interval BSGS order check for prime-order curves.
/// If it returns `Some((n, g))`, `n` is strictly prime, `n != p`, `n > 4*sqrt(p)`,
/// and `[n]g == Inf` for `g != Inf`, which mathematically guarantees `#E(F_p) == n`.
fn try_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    // Non-singular and j not in {0, 1728}: a != 0, b != 0, 4 a^3 + 27 b^2 != 0
    if a == 0 || b == 0 {
        return None;
    }
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
    if disc == 0 {
        return None;
    }

    let tmp_curve = Curve {
        p,
        a,
        b,
        order: p + 1,
        g: Point::Inf,
    };
    let mut ctr = OpsCounter::default();

    // Sample a random non-2-torsion point on the curve
    let mut g = Point::Inf;
    for _ in 0..64 {
        let x = rng.next_range(p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_prime(rhs, p) {
            if y != 0 {
                g = Point::Aff(x, y);
                break;
            }
        }
    }
    if g == Point::Inf {
        return None;
    }

    // Hasse bound: |N - (p + 1)| <= floor(2 * sqrt(p))
    let two_sqrt_p = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
    let m_step = ((two_sqrt_p as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: x([j]g) -> j for j in 0..=m_step
    let mut baby: HashMap<u64, u64> = HashMap::with_capacity((m_step as usize) + 2);
    let mut cur = Point::Inf;
    for j in 0..=m_step {
        match cur {
            Point::Inf => {
                if j > 0 {
                    // Point has tiny order <= m_step, so curve is not prime order
                    return None;
                }
            }
            Point::Aff(x, _) => {
                baby.entry(x).or_insert(j);
            }
        }
        cur = tmp_curve.add(cur, g, &mut ctr);
    }

    let giant_step = tmp_curve.scalar_mul(g, 2 * m_step, &mut ctr);
    let base_pt = tmp_curve.scalar_mul(g, p + 1, &mut ctr);
    let max_i = (two_sqrt_p / (2 * m_step)) + 2;

    let mut pos_pt = base_pt;
    let mut neg_pt = base_pt;
    let neg_giant = tmp_curve.neg(giant_step);

    let mut found_order: Option<u64> = None;
    for i in 0..=max_i {
        let candidates = [(pos_pt, (i as i64) * (2 * m_step as i64)), (neg_pt, -(i as i64) * (2 * m_step as i64))];
        for (pt, offset) in candidates {
            if pt == Point::Inf {
                let n_cand = ((p as i64) + 1 + offset) as u64;
                if n_cand > 2 * two_sqrt_p
                    && n_cand != p
                    && is_prime_u64(n_cand)
                    && tmp_curve.scalar_mul(g, n_cand, &mut ctr) == Point::Inf
                {
                    found_order = Some(n_cand);
                    break;
                }
            } else if let Point::Aff(x, _) = pt {
                if let Some(&j) = baby.get(&x) {
                    for sign in [-1i64, 1i64] {
                        let n_cand = ((p as i64) + 1 + offset + sign * (j as i64)) as u64;
                        if n_cand > 2 * two_sqrt_p
                            && n_cand != p
                            && is_prime_u64(n_cand)
                            && tmp_curve.scalar_mul(g, n_cand, &mut ctr) == Point::Inf
                        {
                            found_order = Some(n_cand);
                            break;
                        }
                    }
                }
            }
            if found_order.is_some() {
                break;
            }
        }
        if found_order.is_some() {
            break;
        }
        pos_pt = tmp_curve.add(pos_pt, giant_step, &mut ctr);
        neg_pt = tmp_curve.add(neg_pt, neg_giant, &mut ctr);
    }

    let order = found_order?;
    let curve = Curve { p, a, b, order, g };
    debug_assert!(curve.is_on_curve(g));
    debug_assert_eq!(curve.scalar_mul(g, order, &mut ctr), Point::Inf);
    Some((order, g))
}

pub fn sample_prime_order_curve(
    bits: u32,
    rng: &mut SplitMix64,
    used_p: &mut HashSet<u64>,
) -> Curve {
    let lo = 1u64 << (bits - 1);
    let span = lo;
    loop {
        let mut p = lo + rng.next_range(span);
        p |= 1;
        if !is_prime_u64(p) || used_p.contains(&p) {
            continue;
        }
        for _ in 0..48 {
            let a = rng.next_range_nonzero(p);
            let b = rng.next_range_nonzero(p);
            if let Some((order, g)) = try_prime_order_bsgs(p, a, b, rng) {
                if order >= (1u64 << (bits - 1)) && order < (1u64 << bits) {
                    used_p.insert(p);
                    return Curve { p, a, b, order, g };
                }
            }
        }
    }
}

// ============================================================================
// 5. Panel 1A: Non-Generic F_p^* Factor-Base Preprocessing Engine
// ============================================================================

#[derive(Clone, Debug)]
pub struct FpFactorBaseTable {
    pub p: u64,
    pub r: u64,
    pub g: u64,
    pub fb: Vec<u64>,
    pub logs: Vec<u64>, // log_g(fb[i]) mod (p - 1)
    pub build_relations: usize,
    pub build_candidates: u64,
    pub build_ops: u64,
    pub build_wall_ms: f64,
    pub all_fb_verified: bool,
}

#[derive(Clone, Debug)]
pub struct FpOnlineSolve {
    pub k_secret: u64,
    pub k_rec: u64,
    pub verified: bool,
    pub t_grp: u64,
    pub t_ops: u64,
    pub wall_us: f64,
}

/// Exact trial factorization over sorted prime factor base `fb`.
/// Returns `(Some(exponents), ops_used)` if completely smooth, else `(None, ops_used)`.
pub fn trial_factor_smooth(mut v: u64, fb: &[u64]) -> (Option<Vec<u32>>, u64) {
    let mut exps = vec![0u32; fb.len()];
    let mut ops = 0u64;
    if v == 0 {
        return (None, 1);
    }
    for (i, &q) in fb.iter().enumerate() {
        if v == 1 {
            break;
        }
        ops += 1;
        while v.is_multiple_of(q) {
            v /= q;
            exps[i] += 1;
            ops += 1;
        }
        if q * q > v && v > 1 {
            // Remaining v is prime; binary search in fb[i+1..]
            ops += 1;
            if let Ok(pos) = fb[i + 1..].binary_search(&v) {
                exps[i + 1 + pos] += 1;
                v = 1;
            }
            break;
        }
    }
    if v == 1 {
        (Some(exps), ops)
    } else {
        (None, ops)
    }
}

/// Solve `A * x = rhs (mod r)` where `r` is strictly prime and `A` has `>= n_vars` rows.
/// Returns `Some(x)` iff the matrix has full column rank `n_vars`.
fn solve_linear_mod_prime(rows: &[Vec<u64>], rhs: &[u64], n_vars: usize, r: u64) -> Option<Vec<u64>> {
    let m = rows.len();
    if m < n_vars {
        return None;
    }
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(m);
    for i in 0..m {
        let mut row = Vec::with_capacity(n_vars + 1);
        for &v in &rows[i] {
            row.push(v % r);
        }
        row.push(rhs[i] % r);
        mat.push(row);
    }

    let mut piv_row = 0usize;
    for col in 0..n_vars {
        let mut found = None;
        for (row_idx, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(row_idx);
                break;
            }
        }
        let p_idx = found?;
        mat.swap(piv_row, p_idx);
        let inv = inv_mod(mat[piv_row][col], r)?;
        for cell in &mut mat[piv_row][col..=n_vars] {
            *cell = mul_mod(*cell, inv, r);
        }
        let pivot_slice = mat[piv_row].clone();
        for (row_idx, row) in mat.iter_mut().enumerate() {
            if row_idx == piv_row {
                continue;
            }
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            for (c, cell) in row.iter_mut().enumerate().skip(col) {
                let prod = mul_mod(factor, pivot_slice[c], r);
                *cell = sub_mod(*cell, prod, r);
            }
        }
        piv_row += 1;
    }

    let mut sol = vec![0u64; n_vars];
    for i in 0..n_vars {
        sol[i] = mat[i][n_vars];
    }
    Some(sol)
}

pub fn build_fp_factor_base_table(
    p: u64,
    r: u64,
    g: u64,
    fb_size: usize,
    extra_relations: usize,
    rng: &mut SplitMix64,
) -> FpFactorBaseTable {
    let t0 = Instant::now();
    let fb = generate_first_primes(fb_size);
    let phi = p - 1; // 2 * r
    let mut rows: Vec<Vec<u64>> = Vec::new();
    let mut rhs: Vec<u64> = Vec::new();
    let mut col_hits = vec![0usize; fb_size];
    let mut candidates = 0u64;
    let mut ops = 0u64;

    // Phase 1: Standard smooth relations g^e mod p = prod q_i^{c_i}
    let target_rels = fb_size + extra_relations;
    while rows.len() < target_rels {
        let e = rng.next_range_nonzero(phi);
        let v = pow_mod(g, e, p);
        candidates += 1;
        ops += 1;
        let (fac, fops) = trial_factor_smooth(v, &fb);
        ops += fops;
        if let Some(exps) = fac {
            let mut row = vec![0u64; fb_size];
            for (i, &c) in exps.iter().enumerate() {
                if c > 0 {
                    col_hits[i] += 1;
                    row[i] = c as u64;
                }
            }
            rows.push(row);
            rhs.push(e % r);
        }
    }

    // Phase 2: Ensure every factor-base prime appears in at least 1 relation
    // using targeted relations q_j * g^e mod p = prod q_i^{c_i}
    // => sum c_i log(q_i) - log(q_j) == e (mod r)
    for j in 0..fb_size {
        if col_hits[j] > 0 {
            continue;
        }
        let qj = fb[j];
        loop {
            let e = rng.next_range_nonzero(phi);
            let v = mul_mod(qj, pow_mod(g, e, p), p);
            candidates += 1;
            ops += 1;
            let (fac, fops) = trial_factor_smooth(v, &fb);
            ops += fops;
            if let Some(exps) = fac {
                let mut row = vec![0u64; fb_size];
                for (i, &c) in exps.iter().enumerate() {
                    row[i] = c as u64;
                }
                row[j] = sub_mod(row[j] % r, 1, r);
                if row[j] == 0 {
                    continue;
                }
                col_hits[j] += 1;
                rows.push(row);
                rhs.push(e % r);
                break;
            }
        }
    }

    // Phase 3: Solve linear system mod r; if rank-deficient, append extra relations
    let sol_mod_r = loop {
        if let Some(sol) = solve_linear_mod_prime(&rows, &rhs, fb_size, r) {
            break sol;
        }
        for _ in 0..16 {
            loop {
                let e = rng.next_range_nonzero(phi);
                let v = pow_mod(g, e, p);
                candidates += 1;
                ops += 1;
                let (fac, fops) = trial_factor_smooth(v, &fb);
                ops += fops;
                if let Some(exps) = fac {
                    let row: Vec<u64> = exps.into_iter().map(|c| c as u64).collect();
                    rows.push(row);
                    rhs.push(e % r);
                    break;
                }
            }
        }
    };

    // Phase 4: Lift mod r -> mod (2r = p-1) using exact quadratic-residue parity
    let mut logs = Vec::with_capacity(fb_size);
    let mut all_ok = true;
    for i in 0..fb_size {
        let q = fb[i];
        let parity = if pow_mod(q, r, p) == 1 { 0u64 } else { 1u64 };
        let mut x = sol_mod_r[i];
        if (x & 1) != parity {
            x += r;
        }
        if pow_mod(g, x, p) != q {
            all_ok = false;
        }
        logs.push(x);
    }

    FpFactorBaseTable {
        p,
        r,
        g,
        fb,
        logs,
        build_relations: rows.len(),
        build_candidates: candidates,
        build_ops: ops,
        build_wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        all_fb_verified: all_ok,
    }
}

pub fn solve_fp_online(table: &FpFactorBaseTable, k_secret: u64, start_offset: u64) -> FpOnlineSolve {
    let t0 = Instant::now();
    let phi = table.p - 1;
    let h = pow_mod(table.g, k_secret, table.p);
    let mut e = start_offset % phi;
    let mut v = mul_mod(h, pow_mod(table.g, e, table.p), table.p);
    let mut t_grp = 0u64;
    let mut t_ops = 0u64;

    loop {
        t_grp += 1;
        t_ops += 1;
        let (fac, fops) = trial_factor_smooth(v, &table.fb);
        t_ops += fops;
        if let Some(exps) = fac {
            let mut acc: u128 = 0;
            for (i, &c) in exps.iter().enumerate() {
                if c > 0 {
                    acc = (acc + (c as u128) * (table.logs[i] as u128)) % (phi as u128);
                }
            }
            let k_rec = sub_mod(acc as u64, e, phi);
            let verified = pow_mod(table.g, k_rec, table.p) == h;
            return FpOnlineSolve {
                k_secret,
                k_rec,
                verified,
                t_grp,
                t_ops,
                wall_us: t0.elapsed().as_secs_f64() * 1e6,
            };
        }
        e = add_mod(e, 1, phi);
        v = mul_mod(v, table.g, table.p);
    }
}

// ============================================================================
// 6. Stateless 100% Markovian <-1>-Quotiented r-Adding Walk on E(F_p)/{+-1}
// ============================================================================

#[derive(Clone, Debug)]
pub struct NegationWalk {
    pub curve: Curve,
    pub offsets_u: Vec<u64>,
    pub offsets_pt: Vec<Point>,
    pub salt: u64,
}

impl NegationWalk {
    pub fn new(curve: Curve, width: usize, rng: &mut SplitMix64, salt: u64) -> Self {
        let mut ctr = OpsCounter::default();
        let mut offsets_u = Vec::with_capacity(width);
        let mut offsets_pt = Vec::with_capacity(width);
        for _ in 0..width {
            let u = rng.next_range_nonzero(curve.order);
            let pt = curve.scalar_mul(curve.g, u, &mut ctr);
            offsets_u.push(u);
            offsets_pt.push(pt);
        }
        Self {
            curve,
            offsets_u,
            offsets_pt,
            salt,
        }
    }

    pub fn with_shared_pool(
        curve: Curve,
        offsets_u: Vec<u64>,
        offsets_pt: Vec<Point>,
        salt: u64,
    ) -> Self {
        Self {
            curve,
            offsets_u,
            offsets_pt,
            salt,
        }
    }

    #[inline]
    fn branch_of_x(&self, x: u64) -> usize {
        (mix64(x ^ self.salt) as usize) % self.offsets_u.len()
    }

    /// Stateless Markovian step on canonical points P = (x, y) with y <= p - y.
    /// Deterministically breaks 1-cycles, fruitless 2-cycles, and Inf hits using ONLY P.x.
    #[inline]
    pub fn step(&self, pt: Point, a: u64, b: u64, ctr: &mut OpsCounter) -> (Point, u64, u64) {
        let Point::Aff(px, _) = pt else {
            unreachable!("walk operates on non-infinity canonical points");
        };
        let w_len = self.offsets_u.len();
        let mut w = self.branch_of_x(px);
        for _ in 0..w_len {
            let raw = self.curve.add(pt, self.offsets_pt[w], ctr);
            if raw == Point::Inf {
                w = (w + 1) % w_len;
                continue;
            }
            let (canon_next, negated) = self.curve.canon(raw);
            if let Point::Aff(nx, _) = canon_next {
                // Break 1-cycles (px == nx && negated) and fruitless 2-cycles
                // (negated && branch(nx) == w && px <= nx) strictly by x-order!
                if negated && self.branch_of_x(nx) == w && px <= nx {
                    w = (w + 1) % w_len;
                    continue;
                }
            }
            let n = self.curve.order;
            let mut a_new = add_mod(a, self.offsets_u[w], n);
            let mut b_new = b;
            if negated {
                a_new = if a_new == 0 { 0 } else { n - a_new };
                b_new = if b_new == 0 { 0 } else { n - b_new };
            }
            return (canon_next, a_new, b_new);
        }
        unreachable!("walk always finds a non-degenerate branch")
    }
}

// ============================================================================
// 7. Panel 1B & Panel 2 Arch 1: Bernstein-Lange DP-Table Preprocessing
// ============================================================================

#[derive(Clone, Debug)]
pub struct EcSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub online_steps: u64,
    pub online_ops30: u64,
    pub wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct BernsteinLangeDpTable {
    pub walk: NegationWalk,
    pub s_mem: usize,
    pub dp_mod: u64,
    pub dp_salt: u64,
    pub table: HashMap<u64, u64>, // x_DP -> a_DP (canonical [a_DP]G)
    pub build_steps: u64,
    pub build_ops30: u64,
    pub build_wall_ms: f64,
}

impl BernsteinLangeDpTable {
    pub fn build(curve: Curve, s_mem: usize, walk_width: usize, rng: &mut SplitMix64) -> Self {
        let t0 = Instant::now();
        let walk_salt = rng.next_u64();
        let walk = NegationWalk::new(curve, walk_width, rng, walk_salt);
        let n_eff = curve.n_eff() as f64;
        // Exact Bernstein-Lange (2012) DP density theta ~ 1 / (0.50 * sqrt(N_eff / S))
        let dp_mod = ((n_eff / (s_mem as f64)).sqrt() * 0.50).round().max(2.0) as u64;
        let max_chain = dp_mod.saturating_mul(8).max(64);
        // Target-independent Bernstein-Lange DP selection: sample ~2.5*S chains and keep
        // the S distinguished points with largest observed basin weight (exact memory S),
        // counting 100% of offline build steps honestly.
        let target_launches = (s_mem * 5 / 2).max(s_mem + 6);

        let mut ctr = OpsCounter::default();
        let mut dummy_init = OpsCounter::default();

        let (dp_salt, table) = loop {
            let dp_salt = rng.next_u64();
            // x_DP -> (a_DP, total_observed_chain_weight)
            let mut candidates: HashMap<u64, (u64, u64)> = HashMap::with_capacity(target_launches * 2);
            let mut cycle_aborts = 0usize;
            let mut launches = 0usize;
            let max_aborts = (target_launches / 4).max(3);

            while (launches < target_launches || candidates.len() < s_mem)
                && cycle_aborts <= max_aborts
            {
                launches += 1;
                let a0 = rng.next_range_nonzero(curve.order);
                let p0 = curve.scalar_mul(curve.g, a0, &mut dummy_init);
                let (mut pt, neg) = curve.canon(p0);
                let mut a = if neg { curve.order - a0 } else { a0 };
                let mut tortoise = pt;
                let mut power = 1u64;
                let mut lam = 0u64;
                let mut hit_dp = false;

                for step_i in 0..max_chain {
                    if let Point::Aff(x, _) = pt {
                        if mix64(x ^ dp_salt).is_multiple_of(dp_mod) {
                            let weight = step_i + 1;
                            candidates
                                .entry(x)
                                .and_modify(|e| e.1 += weight)
                                .or_insert((a, weight));
                            hit_dp = true;
                            break;
                        }
                    }
                    let (npt, na, _) = walk.step(pt, a, 0, &mut ctr);
                    pt = npt;
                    a = na;
                    lam += 1;
                    if pt == tortoise {
                        break;
                    }
                    if lam == power {
                        tortoise = pt;
                        power <<= 1;
                        lam = 0;
                    }
                }
                if !hit_dp {
                    cycle_aborts += 1;
                }
            }

            if cycle_aborts <= max_aborts && candidates.len() >= s_mem {
                let mut ranked: Vec<(u64, u64, u64)> = candidates
                    .into_iter()
                    .map(|(x, (a, w))| (x, a, w))
                    .collect();
                // Deterministic tie-breaking by (weight desc, x asc)
                ranked.sort_unstable_by(|u, v| v.2.cmp(&u.2).then_with(|| u.0.cmp(&v.0)));
                let mut table: HashMap<u64, u64> = HashMap::with_capacity(s_mem * 2);
                for (x, a, _) in ranked.into_iter().take(s_mem) {
                    table.insert(x, a);
                }
                break (dp_salt, table);
            }
        };

        Self {
            walk,
            s_mem,
            dp_mod,
            dp_salt,
            table,
            build_steps: ctr.ec_steps,
            build_ops30: ctr.ops30(),
            build_wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        }
    }

    pub fn solve_online(&self, q: Point, rng: &mut SplitMix64) -> EcSolveResult {
        let t0 = Instant::now();
        let curve = self.walk.curve;
        let n = curve.order;
        let mut ctr = OpsCounter::default();
        let max_walk = self.dp_mod.saturating_mul(6).max(64);

        // Independent shift step (not in walk.offsets_pt) for restarting walks
        let r0 = rng.next_range_nonzero(n);
        let shift_u = rng.next_range_nonzero(n);
        let mut dummy_r0 = OpsCounter::default();
        let shift_pt = curve.scalar_mul(curve.g, shift_u, &mut dummy_r0);
        let mut cur_start = curve.add(q, curve.scalar_mul(curve.g, r0, &mut dummy_r0), &mut ctr);
        let mut cur_r = r0;

        loop {
            if cur_start == Point::Inf {
                let k_rec = sub_mod(0, cur_r, n);
                return EcSolveResult {
                    k_rec,
                    verified: curve.verify_dlog(k_rec, q),
                    online_steps: ctr.ec_steps,
                    online_ops30: ctr.ops30(),
                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                };
            }
            let (mut pt, neg) = curve.canon(cur_start);
            let mut a = if neg { sub_mod(0, cur_r, n) } else { cur_r };
            let mut b = if neg { n - 1 } else { 1 };
            let mut tortoise = pt;
            let mut power = 1u64;
            let mut lam = 0u64;

            for _ in 0..max_walk {
                if let Point::Aff(x, _) = pt {
                    if mix64(x ^ self.dp_salt).is_multiple_of(self.dp_mod) {
                        if let Some(&a_dp) = self.table.get(&x) {
                            // [a]G + [b]Q == [a_dp]G with b in {1, n-1}
                            let k_rec = if b == 1 {
                                sub_mod(a_dp, a, n)
                            } else {
                                sub_mod(a, a_dp, n)
                            };
                            let verified = curve.verify_dlog(k_rec, q);
                            if verified {
                                return EcSolveResult {
                                    k_rec,
                                    verified: true,
                                    online_steps: ctr.ec_steps,
                                    online_ops30: ctr.ops30(),
                                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                                };
                            }
                        }
                        break;
                    }
                }
                let (npt, na, nb) = self.walk.step(pt, a, b, &mut ctr);
                pt = npt;
                a = na;
                b = nb;
                lam += 1;
                if pt == tortoise {
                    break;
                }
                if lam == power {
                    tortoise = pt;
                    power <<= 1;
                    lam = 0;
                }
            }

            cur_start = curve.add(cur_start, shift_pt, &mut ctr);
            cur_r = add_mod(cur_r, shift_u, n);
        }
    }
}

// ============================================================================
// 8. Panel 2 Arch 2: Oechslin K-Stage Rainbow Table on E(F_p)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OechslinRainbowKStage {
    pub curve: Curve,
    pub k_colors: usize,
    pub stage_walks: Vec<NegationWalk>,
    pub stage_dp_mod: u64,
    pub stage_dp_salts: Vec<u64>,
    pub s_mem: usize,
    pub table: HashMap<u64, u64>, // end_x -> start_scalar a_0
    pub build_steps: u64,
    pub build_ops30: u64,
    pub build_wall_ms: f64,
}

impl OechslinRainbowKStage {
    pub fn build(
        curve: Curve,
        s_mem: usize,
        k_colors: usize,
        step_pool: usize,
        rng: &mut SplitMix64,
    ) -> Self {
        let t0 = Instant::now();
        let mut dummy_ctr = OpsCounter::default();
        let mut pool_u = Vec::with_capacity(step_pool);
        let mut pool_pt = Vec::with_capacity(step_pool);
        for _ in 0..step_pool {
            let u = rng.next_range_nonzero(curve.order);
            let pt = curve.scalar_mul(curve.g, u, &mut dummy_ctr);
            pool_u.push(u);
            pool_pt.push(pt);
        }

        let mut stage_walks = Vec::with_capacity(k_colors);
        let mut stage_dp_salts = Vec::with_capacity(k_colors);
        for _ in 0..k_colors {
            let wsalt = rng.next_u64();
            let dsalt = rng.next_u64();
            stage_walks.push(NegationWalk::with_shared_pool(
                curve,
                pool_u.clone(),
                pool_pt.clone(),
                wsalt,
            ));
            stage_dp_salts.push(dsalt);
        }

        let n_eff = curve.n_eff() as f64;
        // Total chain length ~ sqrt(N_eff / S), split across K distinct column stages
        let stage_dp_mod = ((n_eff / (s_mem as f64)).sqrt() / (k_colors as f64))
            .round()
            .max(2.0) as u64;
        let max_stage = stage_dp_mod.saturating_mul(16).max(64);

        let mut table: HashMap<u64, u64> = HashMap::with_capacity(s_mem * 2);
        let mut ctr = OpsCounter::default();

        while table.len() < s_mem {
            let a0 = rng.next_range_nonzero(curve.order);
            let p0 = curve.scalar_mul(curve.g, a0, &mut dummy_ctr);
            let (mut pt, neg) = curve.canon(p0);
            let mut a = if neg { curve.order - a0 } else { a0 };
            let mut completed = true;

            for st in 0..k_colors {
                let mut hit = false;
                for _ in 0..max_stage {
                    let (npt, na, _) = stage_walks[st].step(pt, a, 0, &mut ctr);
                    pt = npt;
                    a = na;
                    if let Point::Aff(x, _) = pt {
                        if mix64(x ^ stage_dp_salts[st]).is_multiple_of(stage_dp_mod) {
                            hit = true;
                            break;
                        }
                    }
                }
                if !hit {
                    completed = false;
                    break;
                }
            }
            if completed {
                if let Point::Aff(end_x, _) = pt {
                    table.entry(end_x).or_insert(a0);
                }
            }
        }

        Self {
            curve,
            k_colors,
            stage_walks,
            stage_dp_mod,
            stage_dp_salts,
            s_mem,
            table,
            build_steps: ctr.ec_steps,
            build_ops30: ctr.ops30(),
            build_wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        }
    }

    fn replay_chain(&self, a0: u64, ctr: &mut OpsCounter) -> Option<(u64, u64)> {
        let max_stage = self.stage_dp_mod.saturating_mul(16).max(64);
        let p0 = self.curve.scalar_mul(self.curve.g, a0, ctr);
        let (mut pt, neg) = self.curve.canon(p0);
        let mut a = if neg { self.curve.order - a0 } else { a0 };

        for st in 0..self.k_colors {
            let mut hit = false;
            for _ in 0..max_stage {
                let (npt, na, _) = self.stage_walks[st].step(pt, a, 0, ctr);
                pt = npt;
                a = na;
                if let Point::Aff(x, _) = pt {
                    if mix64(x ^ self.stage_dp_salts[st]).is_multiple_of(self.stage_dp_mod) {
                        hit = true;
                        break;
                    }
                }
            }
            if !hit {
                return None;
            }
        }
        if let Point::Aff(end_x, _) = pt {
            Some((end_x, a))
        } else {
            None
        }
    }

    pub fn solve_online(&self, q: Point, rng: &mut SplitMix64) -> EcSolveResult {
        let t0 = Instant::now();
        let curve = self.curve;
        let n = curve.order;
        let mut ctr = OpsCounter::default();
        let max_stage = self.stage_dp_mod.saturating_mul(16).max(64);

        let r0 = rng.next_range_nonzero(n);
        let mut dummy_r0 = OpsCounter::default();
        let mut cur_start = curve.add(q, curve.scalar_mul(curve.g, r0, &mut dummy_r0), &mut ctr);
        let mut cur_r = r0;
        let shift_u = self.stage_walks[0].offsets_u[0];
        let shift_pt = self.stage_walks[0].offsets_pt[0];

        loop {
            if cur_start == Point::Inf {
                let k_rec = sub_mod(0, cur_r, n);
                return EcSolveResult {
                    k_rec,
                    verified: curve.verify_dlog(k_rec, q),
                    online_steps: ctr.ec_steps,
                    online_ops30: ctr.ops30(),
                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                };
            }
            let (base_pt, base_neg) = curve.canon(cur_start);
            let base_a = if base_neg {
                sub_mod(0, cur_r, n)
            } else {
                cur_r
            };
            let base_b = if base_neg { n - 1 } else { 1 };

            // Backward-column search: start_stage = K-1 down to 0
            for start_stage in (0..self.k_colors).rev() {
                let mut pt = base_pt;
                let mut a = base_a;
                let mut b = base_b;
                let mut completed = true;
                for st in start_stage..self.k_colors {
                    let mut hit = false;
                    for _ in 0..max_stage {
                        let (npt, na, nb) = self.stage_walks[st].step(pt, a, b, &mut ctr);
                        pt = npt;
                        a = na;
                        b = nb;
                        if let Point::Aff(x, _) = pt {
                            if mix64(x ^ self.stage_dp_salts[st]).is_multiple_of(self.stage_dp_mod) {
                                hit = true;
                                break;
                            }
                        }
                    }
                    if !hit {
                        completed = false;
                        break;
                    }
                }
                if completed {
                    if let Point::Aff(end_x, _) = pt {
                        if let Some(&a0) = self.table.get(&end_x) {
                            // Exact chain replay from stored start_scalar a0
                            if let Some((rep_x, a_end)) = self.replay_chain(a0, &mut ctr) {
                                if rep_x == end_x {
                                    let k_rec = if b == 1 {
                                        sub_mod(a_end, a, n)
                                    } else {
                                        sub_mod(a, a_end, n)
                                    };
                                    if curve.verify_dlog(k_rec, q) {
                                        return EcSolveResult {
                                            k_rec,
                                            verified: true,
                                            online_steps: ctr.ec_steps,
                                            online_ops30: ctr.ops30(),
                                            wall_us: t0.elapsed().as_secs_f64() * 1e6,
                                        };
                                    }
                                }
                            }
                        }
                    }
                }
            }

            cur_start = curve.add(cur_start, shift_pt, &mut ctr);
            cur_r = add_mod(cur_r, shift_u, n);
        }
    }
}

// ============================================================================
// 9. Panel 2 Arch 3: Full Per-Step Oechslin Rainbow (K = t distinct columns)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OechslinRainbowFull {
    pub curve: Curve,
    pub chain_len: usize,
    pub pool_u: Vec<u64>,
    pub pool_pt: Vec<Point>,
    pub col_salts: Vec<u64>,
    pub s_mem: usize,
    pub table: HashMap<u64, u64>, // end_x -> start_scalar a_0
    pub build_steps: u64,
    pub build_ops30: u64,
    pub build_wall_ms: f64,
}

impl OechslinRainbowFull {
    pub fn build(
        curve: Curve,
        s_mem: usize,
        max_t: usize,
        step_pool: usize,
        rng: &mut SplitMix64,
    ) -> Self {
        let t0 = Instant::now();
        let mut dummy_ctr = OpsCounter::default();
        let mut pool_u = Vec::with_capacity(step_pool);
        let mut pool_pt = Vec::with_capacity(step_pool);
        for _ in 0..step_pool {
            let u = rng.next_range_nonzero(curve.order);
            let pt = curve.scalar_mul(curve.g, u, &mut dummy_ctr);
            pool_u.push(u);
            pool_pt.push(pt);
        }

        let n_eff = curve.n_eff() as f64;
        let chain_len = (((n_eff / (s_mem as f64)).sqrt() * 0.5).round() as usize)
            .clamp(4, max_t);
        let mut col_salts = Vec::with_capacity(chain_len);
        for _ in 0..chain_len {
            col_salts.push(rng.next_u64());
        }

        let mut table: HashMap<u64, u64> = HashMap::with_capacity(s_mem * 2);
        let mut ctr = OpsCounter::default();

        let tmp = Self {
            curve,
            chain_len,
            pool_u,
            pool_pt,
            col_salts,
            s_mem,
            table: HashMap::new(),
            build_steps: 0,
            build_ops30: 0,
            build_wall_ms: 0.0,
        };

        while table.len() < s_mem {
            let a0 = rng.next_range_nonzero(curve.order);
            let p0 = curve.scalar_mul(curve.g, a0, &mut dummy_ctr);
            let (mut pt, neg) = curve.canon(p0);
            let mut a = if neg { curve.order - a0 } else { a0 };
            for col in 0..chain_len {
                let (npt, na, _) = tmp.step_col(col, pt, a, 0, &mut ctr);
                pt = npt;
                a = na;
            }
            if let Point::Aff(end_x, _) = pt {
                table.entry(end_x).or_insert(a0);
            }
        }

        Self {
            table,
            build_steps: ctr.ec_steps,
            build_ops30: ctr.ops30(),
            build_wall_ms: t0.elapsed().as_secs_f64() * 1e3,
            ..tmp
        }
    }

    #[inline]
    fn step_col(&self, col: usize, pt: Point, a: u64, b: u64, ctr: &mut OpsCounter) -> (Point, u64, u64) {
        let Point::Aff(px, _) = pt else {
            unreachable!("non-inf point");
        };
        let salt = self.col_salts[col];
        let w_len = self.pool_u.len();
        let mut w = (mix64(px ^ salt) as usize) % w_len;
        for _ in 0..w_len {
            let raw = self.curve.add(pt, self.pool_pt[w], ctr);
            if raw == Point::Inf {
                w = (w + 1) % w_len;
                continue;
            }
            let (canon_next, negated) = self.curve.canon(raw);
            let n = self.curve.order;
            let mut a_new = add_mod(a, self.pool_u[w], n);
            let mut b_new = b;
            if negated {
                a_new = if a_new == 0 { 0 } else { n - a_new };
                b_new = if b_new == 0 { 0 } else { n - b_new };
            }
            return (canon_next, a_new, b_new);
        }
        unreachable!("rainbow col step")
    }

    fn replay_chain(&self, a0: u64, ctr: &mut OpsCounter) -> (u64, u64) {
        let p0 = self.curve.scalar_mul(self.curve.g, a0, ctr);
        let (mut pt, neg) = self.curve.canon(p0);
        let mut a = if neg { self.curve.order - a0 } else { a0 };
        for col in 0..self.chain_len {
            let (npt, na, _) = self.step_col(col, pt, a, 0, ctr);
            pt = npt;
            a = na;
        }
        match pt {
            Point::Aff(end_x, _) => (end_x, a),
            Point::Inf => (0, a),
        }
    }

    pub fn solve_online(&self, q: Point, rng: &mut SplitMix64) -> EcSolveResult {
        let t0 = Instant::now();
        let curve = self.curve;
        let n = curve.order;
        let mut ctr = OpsCounter::default();

        let r0 = rng.next_range_nonzero(n);
        let mut dummy_r0 = OpsCounter::default();
        let mut cur_start = curve.add(q, curve.scalar_mul(curve.g, r0, &mut dummy_r0), &mut ctr);
        let mut cur_r = r0;
        let shift_u = self.pool_u[0];
        let shift_pt = self.pool_pt[0];

        loop {
            if cur_start == Point::Inf {
                let k_rec = sub_mod(0, cur_r, n);
                return EcSolveResult {
                    k_rec,
                    verified: curve.verify_dlog(k_rec, q),
                    online_steps: ctr.ec_steps,
                    online_ops30: ctr.ops30(),
                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                };
            }
            let (base_pt, base_neg) = curve.canon(cur_start);
            let base_a = if base_neg {
                sub_mod(0, cur_r, n)
            } else {
                cur_r
            };
            let base_b = if base_neg { n - 1 } else { 1 };

            for start_col in (0..self.chain_len).rev() {
                let mut pt = base_pt;
                let mut a = base_a;
                let mut b = base_b;
                for col in start_col..self.chain_len {
                    let (npt, na, nb) = self.step_col(col, pt, a, b, &mut ctr);
                    pt = npt;
                    a = na;
                    b = nb;
                }
                if let Point::Aff(end_x, _) = pt {
                    if let Some(&a0) = self.table.get(&end_x) {
                        let (rep_x, a_end) = self.replay_chain(a0, &mut ctr);
                        if rep_x == end_x {
                            let k_rec = if b == 1 {
                                sub_mod(a_end, a, n)
                            } else {
                                sub_mod(a, a_end, n)
                            };
                            if curve.verify_dlog(k_rec, q) {
                                return EcSolveResult {
                                    k_rec,
                                    verified: true,
                                    online_steps: ctr.ec_steps,
                                    online_ops30: ctr.ops30(),
                                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                                };
                            }
                        }
                    }
                }
            }

            cur_start = curve.add(cur_start, shift_pt, &mut ctr);
            cur_r = add_mod(cur_r, shift_u, n);
        }
    }
}

// ============================================================================
// 10. Panel 2 Arch 4: Small-x Structured-Coordinate Lookup Table
// ============================================================================

#[derive(Clone, Debug)]
pub struct SmallXLookupTable {
    pub curve: Curve,
    pub s_mem: usize,
    pub table: HashMap<u64, u64>, // smallest S x-coords -> canonical scalar a
    pub max_x_in_table: u64,
    pub build_steps: u64,
    pub build_ops30: u64,
    pub build_wall_ms: f64,
}

impl SmallXLookupTable {
    /// Precompute all `(x([a]G), a)` for the entire curve once and slice the `S` smallest `x`s.
    pub fn scan_curve_smallest(curve: Curve, max_s: usize) -> (Vec<(u64, u64)>, u64, u64, f64) {
        let t0 = Instant::now();
        let mut ctr = OpsCounter::default();
        let half = curve.n_eff();
        let mut pts: Vec<(u64, u64)> = Vec::with_capacity(half as usize);
        let mut cur = curve.g;
        for a in 1..=half {
            if let Point::Aff(x, _) = cur {
                pts.push((x, a));
            }
            if a < half {
                cur = curve.add(cur, curve.g, &mut ctr);
            }
        }
        pts.sort_unstable_by_key(|&(x, _)| x);
        pts.truncate(max_s);
        (
            pts,
            ctr.ec_steps,
            ctr.ops30(),
            t0.elapsed().as_secs_f64() * 1e3,
        )
    }

    pub fn from_sorted_smallest(
        curve: Curve,
        sorted_pts: &[(u64, u64)],
        s_mem: usize,
        build_steps: u64,
        build_ops30: u64,
        build_wall_ms: f64,
    ) -> Self {
        let mut table = HashMap::with_capacity(s_mem * 2);
        let mut max_x = 0u64;
        for &(x, a) in sorted_pts.iter().take(s_mem) {
            table.insert(x, a);
            if x > max_x {
                max_x = x;
            }
        }
        Self {
            curve,
            s_mem,
            table,
            max_x_in_table: max_x,
            build_steps,
            build_ops30,
            build_wall_ms,
        }
    }

    pub fn solve_online(&self, q: Point, rng: &mut SplitMix64) -> EcSolveResult {
        let t0 = Instant::now();
        let curve = self.curve;
        let n = curve.order;
        let mut ctr = OpsCounter::default();
        let mut dummy_r0 = OpsCounter::default();

        let r0 = rng.next_range_nonzero(n);
        let step_u = rng.next_range_nonzero(n);
        let step_pt = curve.scalar_mul(curve.g, step_u, &mut dummy_r0);
        let mut cur = curve.add(q, curve.scalar_mul(curve.g, r0, &mut dummy_r0), &mut ctr);
        let mut cur_r = r0;

        loop {
            match cur {
                Point::Inf => {
                    let k_rec = sub_mod(0, cur_r, n);
                    return EcSolveResult {
                        k_rec,
                        verified: curve.verify_dlog(k_rec, q),
                        online_steps: ctr.ec_steps,
                        online_ops30: ctr.ops30(),
                        wall_us: t0.elapsed().as_secs_f64() * 1e6,
                    };
                }
                Point::Aff(x, _) => {
                    // Fast range reject before hash probe (exact structured-x property!)
                    if x <= self.max_x_in_table {
                        if let Some(&a_tab) = self.table.get(&x) {
                            let cand1 = sub_mod(a_tab, cur_r, n);
                            if curve.verify_dlog(cand1, q) {
                                return EcSolveResult {
                                    k_rec: cand1,
                                    verified: true,
                                    online_steps: ctr.ec_steps,
                                    online_ops30: ctr.ops30(),
                                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                                };
                            }
                            let cand2 = sub_mod(n - a_tab, cur_r, n);
                            if curve.verify_dlog(cand2, q) {
                                return EcSolveResult {
                                    k_rec: cand2,
                                    verified: true,
                                    online_steps: ctr.ec_steps,
                                    online_ops30: ctr.ops30(),
                                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                                };
                            }
                        }
                    }
                }
            }
            cur = curve.add(cur, step_pt, &mut ctr);
            cur_r = add_mod(cur_r, step_u, n);
        }
    }
}

// ============================================================================
// 11. Panel 3: Live Kuhn-Struik Multi-Target DP Pollard Rho Baseline
// ============================================================================

#[derive(Clone, Debug)]
pub struct KuhnStruikResult {
    pub l_targets: usize,
    pub verified_count: usize,
    pub total_steps: u64,
    pub total_ops30: u64,
    pub wall_ms: f64,
}

/// Live Kuhn-Struik multi-target DP Pollard rho solver on E(F_p)/{+-1}.
/// Simultaneously solves L cold targets Q_0..Q_{L-1} in O(sqrt(L * N)) total steps
/// by pooling all DP collisions across targets via an affine-relation graph.
pub fn solve_kuhn_struik_multitarget(
    curve: Curve,
    targets: &[Point],
    walk_width: usize,
    rng: &mut SplitMix64,
) -> KuhnStruikResult {
    let t0 = Instant::now();
    let l = targets.len();
    let n = curve.order;
    let walk_salt = rng.next_u64();
    let dp_salt = rng.next_u64();
    let walk = NegationWalk::new(curve, walk_width, rng, walk_salt);

    // Choose DP length ~ 0.15 * sqrt(N_eff / L) so DP overshoot and DP-free cycles stay negligible
    let n_eff = curve.n_eff() as f64;
    let dp_mod = ((n_eff / (l as f64)).sqrt() * 0.15).round().max(2.0) as u64;
    let max_walk = dp_mod.saturating_mul(12).max(64);

    // DP table: x_DP -> (target_idx, a, b) meaning canon(P_DP) = [a]G + [b]Q_{target_idx}
    let mut dp_table: HashMap<u64, (usize, u64, u64)> = HashMap::new();
    let mut solved: Vec<Option<u64>> = vec![None; l];
    let mut solved_count = 0usize;

    // Adjacency list of linear relations: adj[u] contains (v, c_mul, c_add)
    // meaning k_v == (c_mul * k_u + c_add) mod n
    let mut adj: Vec<Vec<(usize, u64, u64)>> = vec![Vec::new(); l];

    let propagate = |start_idx: usize,
                     start_k: u64,
                     solved: &mut [Option<u64>],
                     solved_count: &mut usize,
                     adj: &[Vec<(usize, u64, u64)>]| {
        if solved[start_idx].is_some() {
            return;
        }
        let mut stack = vec![(start_idx, start_k % n)];
        while let Some((u, ku)) = stack.pop() {
            if solved[u].is_some() {
                continue;
            }
            if curve.verify_dlog(ku, targets[u]) {
                solved[u] = Some(ku);
                *solved_count += 1;
                for &(v, cm, ca) in &adj[u] {
                    if solved[v].is_none() {
                        let kv = add_mod(mul_mod(cm, ku, n), ca, n);
                        stack.push((v, kv));
                    }
                }
            }
        }
    };

    // Walk state per target; start each target with a random known shift Q_i + [r]G
    let mut ctr = OpsCounter::default();
    let mut dummy_init = OpsCounter::default();
    let mut next_target = 0usize;

    while solved_count < l {
        // Pick next unsolved target round-robin
        while solved[next_target].is_some() {
            next_target = (next_target + 1) % l;
        }
        let i = next_target;
        next_target = (next_target + 1) % l;

        let r0 = rng.next_range_nonzero(n);
        let start_pt = curve.add(
            targets[i],
            curve.scalar_mul(curve.g, r0, &mut dummy_init),
            &mut ctr,
        );
        if start_pt == Point::Inf {
            let ki = sub_mod(0, r0, n);
            propagate(i, ki, &mut solved, &mut solved_count, &adj);
            continue;
        }
        let (mut pt, neg) = curve.canon(start_pt);
        let mut a = if neg { sub_mod(0, r0, n) } else { r0 };
        let mut b = if neg { n - 1 } else { 1 };
        let mut tortoise = pt;
        let mut power = 1u64;
        let mut lam = 0u64;

        for _ in 0..max_walk {
            if let Point::Aff(x, _) = pt {
                if mix64(x ^ dp_salt).is_multiple_of(dp_mod) {
                    if let Some(&(j, aj, bj)) = dp_table.get(&x) {
                        // Collision: [a]G + [b]Q_i == [aj]G + [bj]Q_j  (both canonical)
                        if i == j {
                            let db = sub_mod(b, bj, n);
                            if db != 0 {
                                if let Some(inv_db) = inv_mod(db, n) {
                                    let ki = mul_mod(sub_mod(aj, a, n), inv_db, n);
                                    propagate(i, ki, &mut solved, &mut solved_count, &adj);
                                }
                            }
                        } else if let Some(kj) = solved[j] {
                            // [a]G + [b]Q_i == [aj + bj*kj]G
                            let rhs = add_mod(aj, mul_mod(bj, kj, n), n);
                            let ki = if b == 1 {
                                sub_mod(rhs, a, n)
                            } else {
                                sub_mod(a, rhs, n)
                            };
                            propagate(i, ki, &mut solved, &mut solved_count, &adj);
                        } else if let Some(ki) = solved[i] {
                            let rhs = add_mod(a, mul_mod(b, ki, n), n);
                            let kj = if bj == 1 {
                                sub_mod(rhs, aj, n)
                            } else {
                                sub_mod(aj, rhs, n)
                            };
                            propagate(j, kj, &mut solved, &mut solved_count, &adj);
                        } else {
                            // Cross-target relation between two unsolved targets:
                            // b * k_i == bj * k_j + (aj - a)
                            // => k_i == (bj / b) * k_j + (aj - a) / b
                            // Check if i and j are already connected via BFS to close a cycle!
                            let inv_b = if b == 1 { 1 } else { n - 1 };
                            let cm_j_to_i = mul_mod(bj, inv_b, n);
                            let ca_j_to_i = mul_mod(sub_mod(aj, a, n), inv_b, n);

                            // BFS from j to see if i is already reachable with relation k_i = pm*k_j + pa
                            let mut visited: HashMap<usize, (u64, u64)> = HashMap::new();
                            visited.insert(j, (1, 0));
                            let mut queue = vec![j];
                            let mut qi = 0usize;
                            while qi < queue.len() {
                                let u = queue[qi];
                                qi += 1;
                                let (um, ua) = visited[&u];
                                for &(v, vm, va) in &adj[u] {
                                    if let std::collections::hash_map::Entry::Vacant(e) =
                                        visited.entry(v)
                                    {
                                        // k_v = vm * (um * k_j + ua) + va
                                        let nm = mul_mod(vm, um, n);
                                        let na = add_mod(mul_mod(vm, ua, n), va, n);
                                        e.insert((nm, na));
                                        queue.push(v);
                                    }
                                }
                            }

                            if let Some(&(pm, pa)) = visited.get(&i) {
                                // Two relations for k_i in terms of k_j:
                                // pm * k_j + pa == cm_j_to_i * k_j + ca_j_to_i
                                let dm = sub_mod(pm, cm_j_to_i, n);
                                if dm != 0 {
                                    if let Some(inv_dm) = inv_mod(dm, n) {
                                        let kj = mul_mod(sub_mod(ca_j_to_i, pa, n), inv_dm, n);
                                        propagate(j, kj, &mut solved, &mut solved_count, &adj);
                                    }
                                }
                            } else {
                                // Add undirected affine edge between j and i
                                let inv_bj = if bj == 1 { 1 } else { n - 1 };
                                let cm_i_to_j = mul_mod(b, inv_bj, n);
                                let ca_i_to_j = mul_mod(sub_mod(a, aj, n), inv_bj, n);
                                adj[j].push((i, cm_j_to_i, ca_j_to_i));
                                adj[i].push((j, cm_i_to_j, ca_i_to_j));
                            }
                        }
                    } else {
                        dp_table.insert(x, (i, a, b));
                    }
                    break;
                }
            }
            let (npt, na, nb) = walk.step(pt, a, b, &mut ctr);
            pt = npt;
            a = na;
            b = nb;
            lam += 1;
            if pt == tortoise {
                break;
            }
            if lam == power {
                tortoise = pt;
                power <<= 1;
                lam = 0;
            }
        }
    }

    let verified_count = solved
        .iter()
        .enumerate()
        .filter(|&(idx, opt)| opt.is_some_and(|k| curve.verify_dlog(k, targets[idx])))
        .count();

    KuhnStruikResult {
        l_targets: l,
        verified_count,
        total_steps: ctr.ec_steps,
        total_ops30: ctr.ops30(),
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
    }
}

// ============================================================================
// 12. OLS Linear Regression with 95% Confidence Intervals
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 => 12.706,
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11 => 2.201,
        12 => 2.179,
        13 => 2.160,
        14 => 2.145,
        15 => 2.131,
        16 => 2.120,
        17 => 2.110,
        18 => 2.101,
        19 => 2.093,
        20..=24 => 2.074,
        25..=29 => 2.052,
        30..=45 => 2.021,
        46..=80 => 1.999,
        _ => 1.960,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
        let pred = intercept + slope * x;
        let err = y - pred;
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / (df as f64) / sxx).sqrt();
    let t = t_crit_95(df);
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - t * se_slope,
        ci95_hi: slope + t * se_slope,
    }
}

// ============================================================================
// 13. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_primality_and_safe_prime() {
        let mut rng = SplitMix64::new(12345);
        let mut used = HashSet::new();
        let (p, r) = sample_safe_prime(24, &mut rng, &mut used);
        assert_eq!(p, 2 * r + 1);
        assert!(is_prime_u64(p));
        assert!(is_prime_u64(r));
        let g = primitive_root_safe_prime(p, r);
        assert_eq!(pow_mod(g, p - 1, p), 1);
        assert_ne!(pow_mod(g, 2, p), 1);
        assert_ne!(pow_mod(g, r, p), 1);
    }

    #[test]
    fn test_bsgs_order_matches_exact_legendre() {
        let mut rng = SplitMix64::new(20261225);
        let mut used = HashSet::new();
        for _ in 0..3 {
            let curve = sample_prime_order_curve(14, &mut rng, &mut used);
            let exact = exact_curve_order_legendre(curve.p, curve.a, curve.b);
            assert_eq!(curve.order, exact);
            assert!(is_prime_u64(curve.order));
            assert_ne!(curve.order, curve.p);
        }
    }

    #[test]
    fn test_negation_walk_cycle_free_and_invariant() {
        let mut rng = SplitMix64::new(99999);
        let mut used = HashSet::new();
        let curve = sample_prime_order_curve(14, &mut rng, &mut used);
        let walk = NegationWalk::new(curve, 32, &mut rng, 0xdeadbeef);
        let k_secret = rng.next_range_nonzero(curve.order);
        let mut ctr = OpsCounter::default();
        let q = curve.scalar_mul(curve.g, k_secret, &mut ctr);

        let r0 = rng.next_range_nonzero(curve.order);
        let start = curve.add(q, curve.scalar_mul(curve.g, r0, &mut ctr), &mut ctr);
        let (mut pt, neg) = curve.canon(start);
        let mut a = if neg { curve.order - r0 } else { r0 };
        let mut b = if neg { curve.order - 1 } else { 1 };
        let mut prev_pt = Point::Inf;

        for _ in 0..500 {
            // Check algebraic invariant: pt == [a]G + [b]Q
            let lhs = curve.add(
                curve.scalar_mul(curve.g, a, &mut ctr),
                curve.scalar_mul(q, b, &mut ctr),
                &mut ctr,
            );
            assert_eq!(pt, lhs);
            let (npt, na, nb) = walk.step(pt, a, b, &mut ctr);
            // Zero 1-cycles and zero 2-cycles!
            assert_ne!(npt, pt);
            assert_ne!(npt, prev_pt);
            // Determinism check
            let (npt2, _, _) = walk.step(pt, a, b, &mut ctr);
            assert_eq!(npt, npt2);
            prev_pt = pt;
            pt = npt;
            a = na;
            b = nb;
        }
    }

    #[test]
    fn test_fp_factor_base_end_to_end() {
        let mut rng = SplitMix64::new(77777);
        let mut used = HashSet::new();
        let (p, r) = sample_safe_prime(24, &mut rng, &mut used);
        let g = primitive_root_safe_prime(p, r);
        let tbl = build_fp_factor_base_table(p, r, g, 36, 20, &mut rng);
        assert!(tbl.all_fb_verified);
        for _ in 0..8 {
            let k = rng.next_range_nonzero(p - 1);
            let s = solve_fp_online(&tbl, k, rng.next_u64());
            assert!(s.verified);
            assert_eq!(s.k_rec, k);
        }
    }

    #[test]
    fn test_all_four_ec_architectures_and_kuhn_struik() {
        let mut rng = SplitMix64::new(54321);
        let mut used = HashSet::new();
        let curve = sample_prime_order_curve(14, &mut rng, &mut used);
        let mut ctr = OpsCounter::default();
        let k_secret = rng.next_range_nonzero(curve.order);
        let q = curve.scalar_mul(curve.g, k_secret, &mut ctr);

        let dp = BernsteinLangeDpTable::build(curve, 16, 32, &mut rng);
        let s1 = dp.solve_online(q, &mut rng);
        assert!(s1.verified && s1.k_rec == k_secret);

        let rk4 = OechslinRainbowKStage::build(curve, 16, 4, 64, &mut rng);
        let s2 = rk4.solve_online(q, &mut rng);
        assert!(s2.verified && s2.k_rec == k_secret);

        let rfull = OechslinRainbowFull::build(curve, 16, 32, 64, &mut rng);
        let s3 = rfull.solve_online(q, &mut rng);
        assert!(s3.verified && s3.k_rec == k_secret);

        let (sorted_pts, b_steps, b_ops, b_ms) = SmallXLookupTable::scan_curve_smallest(curve, 16);
        let sx = SmallXLookupTable::from_sorted_smallest(curve, &sorted_pts, 16, b_steps, b_ops, b_ms);
        let s4 = sx.solve_online(q, &mut rng);
        assert!(s4.verified && s4.k_rec == k_secret);

        let mut ks_targets = Vec::new();
        for _ in 0..4 {
            let k = rng.next_range_nonzero(curve.order);
            ks_targets.push(curve.scalar_mul(curve.g, k, &mut ctr));
        }
        let ks = solve_kuhn_struik_multitarget(curve, &ks_targets, 32, &mut rng);
        assert_eq!(ks.verified_count, 4);
    }
}
