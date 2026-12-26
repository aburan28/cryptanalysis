#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// Deterministic SplitMix64 PRNG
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

    pub fn next_range(&mut self, lo: u64, hi_exclusive: u64) -> u64 {
        debug_assert!(lo < hi_exclusive);
        let span = hi_exclusive - lo;
        lo + (self.next_u64() % span)
    }
}

// ============================================================================
// Minimal Zero-Dependency Seeds Manifest Parser
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub s_panel1_curves: u64,
    pub s_panel1_targets: u64,
    pub s_panel1_rho_walks: u64,
    pub s_panel2_curves: u64,
    pub s_panel2_pairs: u64,
    pub s_panel2_ec_ops: u64,
    pub s_panel3_cold_curves: u64,
    pub s_panel3a_targets: u64,
    pub s_panel3b_targets: u64,
    pub s_panel4_rho_targets: u64,
    pub s_panel4_rho_walks: u64,
    pub panel1_smooth_bits: Vec<u32>,
    pub panel1_q_max: u64,
    pub panel1_min_distinct_factors: usize,
    pub panel1_rho_walk_width: usize,
    pub panel2_rns_bits: Vec<u32>,
    pub panel2_field_pairs_per_prime: usize,
    pub panel2_ec_ops_per_prime: usize,
    pub panel2_rns_modulus_pool: Vec<u64>,
    pub panel3_cold_bits: Vec<u32>,
    pub panel3a_small_order_primes: Vec<u64>,
    pub panel3a_targets_per_curve: usize,
    pub panel3a_rns_channels: Vec<u64>,
    pub panel3b_lift_moduli: Vec<u64>,
    pub panel3b_targets_per_curve: usize,
    pub panel4_rho_targets_per_curve: usize,
    pub panel4_rho_walk_width: usize,
}

fn find_key_value_slice<'a>(json: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .ok_or_else(|| format!("missing key {key} in SEEDS.json"))?;
    let rest = &json[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    Ok(rest[colon + 1..].trim_start())
}

fn parse_u64_key(json: &str, key: &str) -> Result<u64, String> {
    let s = find_key_value_slice(json, key)?;
    let end = s
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(s.len());
    s[..end]
        .parse::<u64>()
        .map_err(|e| format!("failed parsing u64 for {key}: {e}"))
}

fn parse_string_key(json: &str, key: &str) -> Result<String, String> {
    let s = find_key_value_slice(json, key)?;
    let rest = s
        .strip_prefix('"')
        .ok_or_else(|| format!("expected string for {key}"))?;
    let end = rest
        .find('"')
        .ok_or_else(|| format!("unterminated string for {key}"))?;
    Ok(rest[..end].to_string())
}

fn parse_u64_array_key(json: &str, key: &str) -> Result<Vec<u64>, String> {
    let s = find_key_value_slice(json, key)?;
    let rest = s
        .strip_prefix('[')
        .ok_or_else(|| format!("expected array for {key}"))?;
    let end = rest
        .find(']')
        .ok_or_else(|| format!("unterminated array for {key}"))?;
    let body = &rest[..end];
    let mut out = Vec::new();
    for tok in body.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u64>()
                    .map_err(|e| format!("failed parsing array elem for {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

fn parse_u64_key_in_section(json: &str, section: &str, key: &str) -> Result<u64, String> {
    let sec = find_key_value_slice(json, section)?;
    let end = sec
        .find('}')
        .ok_or_else(|| format!("unterminated section {section}"))?;
    parse_u64_key(&sec[..end], key)
}

impl SeedsConfig {
    pub fn from_json_str(json: &str) -> Result<Self, String> {
        Ok(Self {
            study_id: parse_string_key(json, "study_id")?,
            master_seed: parse_u64_key(json, "master_seed")?,
            s_panel1_curves: parse_u64_key(json, "panel1_smooth_curves")?,
            s_panel1_targets: parse_u64_key(json, "panel1_smooth_targets")?,
            s_panel1_rho_walks: parse_u64_key(json, "panel1_rho_walks")?,
            s_panel2_curves: parse_u64_key(json, "panel2_rns_curves")?,
            s_panel2_pairs: parse_u64_key(json, "panel2_rns_pairs")?,
            s_panel2_ec_ops: parse_u64_key(json, "panel2_rns_ec_ops")?,
            s_panel3_cold_curves: parse_u64_key(json, "panel3_cold_curves")?,
            s_panel3a_targets: parse_u64_key(json, "panel3a_targets")?,
            s_panel3b_targets: parse_u64_key(json, "panel3b_targets")?,
            s_panel4_rho_targets: parse_u64_key(json, "panel4_rho_targets")?,
            s_panel4_rho_walks: parse_u64_key(json, "panel4_rho_walks")?,
            panel1_smooth_bits: parse_u64_array_key(json, "panel1_smooth_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            panel1_q_max: parse_u64_key_in_section(json, "panel1_params", "q_max")?,
            panel1_min_distinct_factors: parse_u64_key_in_section(
                json,
                "panel1_params",
                "min_distinct_prime_factors",
            )? as usize,
            panel1_rho_walk_width: parse_u64_key_in_section(
                json,
                "panel1_params",
                "rho_walk_width",
            )? as usize,
            panel2_rns_bits: parse_u64_array_key(json, "panel2_rns_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            panel2_field_pairs_per_prime: parse_u64_key_in_section(
                json,
                "panel2_params",
                "field_pairs_per_prime",
            )? as usize,
            panel2_ec_ops_per_prime: parse_u64_key_in_section(
                json,
                "panel2_params",
                "ec_ops_per_prime",
            )? as usize,
            panel2_rns_modulus_pool: parse_u64_array_key(json, "rns_modulus_pool")?,
            panel3_cold_bits: parse_u64_array_key(json, "panel3_cold_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            panel3a_small_order_primes: parse_u64_array_key(json, "small_order_primes")?,
            panel3a_targets_per_curve: parse_u64_key_in_section(
                json,
                "panel3a_params",
                "targets_per_curve",
            )? as usize,
            panel3a_rns_channels: parse_u64_array_key(json, "rns_channels")?,
            panel3b_lift_moduli: parse_u64_array_key(json, "lift_moduli")?,
            panel3b_targets_per_curve: parse_u64_key_in_section(
                json,
                "panel3b_params",
                "targets_per_curve",
            )? as usize,
            panel4_rho_targets_per_curve: parse_u64_key_in_section(
                json,
                "panel4_params",
                "rho_targets_per_curve",
            )? as usize,
            panel4_rho_walk_width: parse_u64_key_in_section(
                json,
                "panel4_params",
                "rho_walk_width",
            )? as usize,
        })
    }
}

// ============================================================================
// Exact Modular Arithmetic & Primality
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) + (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res: u64 = 1;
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

pub fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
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
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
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
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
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

pub fn random_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.next_range(lo, hi) | 1;
        if cand >= 5 && is_prime_u64(cand) {
            return cand;
        }
    }
}

// ============================================================================
// Native Short Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl EcCurve {
    pub fn is_non_singular(&self) -> bool {
        if self.p <= 3 {
            return false;
        }
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(
                    mod_add(x3, mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => {
                if y == 0 {
                    Point::Affine { x, y: 0 }
                } else {
                    Point::Affine { x, y: self.p - y }
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    return self.double(p1);
                }
                let num = mod_sub(y2, y1, self.p);
                let den = mod_sub(x2, x1, self.p);
                let inv = mod_inv(den, self.p).expect("prime field inversion");
                let lam = mod_mul(num, inv, self.p);
                let x3 = mod_sub(
                    mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                    x2,
                    self.p,
                );
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                Point::Affine { x: x3, y: y3 }
            }
        }
    }

    #[inline]
    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => {
                if y == 0 {
                    return Point::Infinity;
                }
                let x2 = mod_mul(x, x, self.p);
                let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
                let den = mod_mul(2, y, self.p);
                let inv = mod_inv(den, self.p).expect("prime field inversion");
                let lam = mod_mul(num, inv, self.p);
                let x3 = mod_sub(
                    mod_mul(lam, lam, self.p),
                    mod_mul(2, x, self.p),
                    self.p,
                );
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, self.p), self.p), y, self.p);
                Point::Affine { x: x3, y: y3 }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, pt: Point) -> Point {
        let mut acc = Point::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut k: u64, pt: Point, ops: &mut u64) -> Point {
        let mut acc = Point::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
                *ops += 1;
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
                *ops += 1;
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.next_range(0, self.p);
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(
                mod_add(x3, mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = tonelli_shanks(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return Point::Affine { x, y };
            }
        }
    }

    /// Exact point order via Hasse-interval BSGS + prime-factor reduction.
    /// Returns `Some(ord(pt))` when `ord(pt)` is uniquely pinned in the Hasse interval.
    pub fn point_order_hasse_bsgs(&self, pt: Point) -> Option<u64> {
        if pt == Point::Infinity {
            return Some(1);
        }
        let sqrt_p = (self.p as f64).sqrt().ceil() as u64;
        let hasse_lo = (self.p + 1).saturating_sub(2 * sqrt_p);
        let hasse_hi = self.p + 1 + 2 * sqrt_p;
        let width = hasse_hi - hasse_lo + 1;
        let m = ((width as f64).sqrt().ceil() as u64).max(1);

        let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Infinity;
        for j in 0..m {
            baby.entry(self.neg(cur)).or_insert(j);
            cur = self.add(cur, pt);
        }
        let giant_step = cur; // +[m]pt
        let mut gamma = self.scalar_mul(hasse_lo, pt);
        let steps = (width / m) + 2;
        let mut cand_m = None;
        for i in 0..=steps {
            if let Some(&j) = baby.get(&gamma) {
                let candidate = hasse_lo + i * m + j;
                if candidate >= 1 && self.scalar_mul(candidate, pt) == Point::Infinity {
                    cand_m = Some(candidate);
                    break;
                }
            }
            gamma = self.add(gamma, giant_step);
        }
        let mut ord = cand_m?;
        let factors = factor_u64(ord);
        for (q, e) in factors {
            for _ in 0..e {
                if ord.is_multiple_of(q) && self.scalar_mul(ord / q, pt) == Point::Infinity {
                    ord /= q;
                } else {
                    break;
                }
            }
        }
        Some(ord)
    }

    /// Exact curve order `#E(F_p)` by direct Legendre sum (for small primes / unit tests).
    pub fn exact_order_legendre(&self) -> u64 {
        let mut count: i64 = 1 + (self.p as i64);
        let exp = (self.p - 1) / 2;
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(
                mod_add(x3, mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if rhs != 0 {
                let leg = mod_pow(rhs, exp, self.p);
                if leg == 1 {
                    count += 1;
                } else {
                    count -= 1;
                }
            }
        }
        count as u64
    }
}

// ============================================================================
// Exact Multi-Channel RNS + Garner Mixed-Radix Arithmetic Engine
// ============================================================================

pub const MAX_RNS_CHANNELS: usize = 8;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RnsElem {
    pub r: [u64; MAX_RNS_CHANNELS],
}

#[derive(Clone, Debug)]
pub struct RnsContext {
    pub p: u64,
    pub moduli: Vec<u64>,
    pub dynamic_range: u128,
    pub prefix_products: Vec<u128>,
    pub garner_inv: Vec<u64>,
    pub p_rns: RnsElem,
}

impl RnsContext {
    pub fn new(p: u64, modulus_pool: &[u64]) -> Result<Self, String> {
        let threshold: u128 = 2u128 * (p as u128) * (p as u128);
        let mut moduli = Vec::new();
        let mut prod: u128 = 1;
        for &m in modulus_pool {
            if m <= 1 || gcd(m, p) != 1 {
                continue;
            }
            if moduli.iter().any(|&prev| gcd(prev, m) != 1) {
                continue;
            }
            moduli.push(m);
            prod = prod.checked_mul(m as u128).ok_or("RNS product overflow")?;
            if prod > threshold {
                break;
            }
            if moduli.len() == MAX_RNS_CHANNELS {
                break;
            }
        }
        if prod <= threshold {
            return Err(format!(
                "RNS pool insufficient: prod={prod} <= 2*p^2={threshold}"
            ));
        }
        let k = moduli.len();
        let mut prefix_products = Vec::with_capacity(k);
        let mut cur: u128 = 1;
        for &m in &moduli {
            prefix_products.push(cur);
            cur *= m as u128;
        }
        let mut garner_inv = Vec::with_capacity(k);
        garner_inv.push(1);
        for i in 1..k {
            let mi = moduli[i];
            let pref_mod = (prefix_products[i] % (mi as u128)) as u64;
            let inv = mod_inv(pref_mod, mi).ok_or("Garner inverse failed")?;
            garner_inv.push(inv);
        }
        let mut p_rns_arr = [0u64; MAX_RNS_CHANNELS];
        for (i, &m) in moduli.iter().enumerate() {
            p_rns_arr[i] = p % m;
        }
        Ok(Self {
            p,
            moduli,
            dynamic_range: prod,
            prefix_products,
            garner_inv,
            p_rns: RnsElem { r: p_rns_arr },
        })
    }

    #[inline]
    pub fn num_channels(&self) -> usize {
        self.moduli.len()
    }

    #[inline]
    pub fn encode(&self, a: u64) -> RnsElem {
        let canon = a % self.p;
        let mut r = [0u64; MAX_RNS_CHANNELS];
        for (i, &m) in self.moduli.iter().enumerate() {
            r[i] = canon % m;
        }
        RnsElem { r }
    }

    /// Exact Garner mixed-radix reconstruction in `[0, M)`.
    #[inline]
    pub fn garner_reconstruct_int(&self, elem: &RnsElem) -> u128 {
        let k = self.moduli.len();
        let mut v = [0u64; MAX_RNS_CHANNELS];
        v[0] = elem.r[0] % self.moduli[0];
        for i in 1..k {
            let mi = self.moduli[i];
            // Evaluate x_{i-1} = sum_{j<i} v[j] * prefix_products[j] mod m_i via Horner/prefix
            let mut acc_mod: u128 = 0;
            for (j, &vj) in v.iter().enumerate().take(i) {
                let term =
                    ((vj as u128) * (self.prefix_products[j] % (mi as u128))) % (mi as u128);
                acc_mod = (acc_mod + term) % (mi as u128);
            }
            let diff = mod_sub(elem.r[i] % mi, acc_mod as u64, mi);
            v[i] = mod_mul(diff, self.garner_inv[i], mi);
        }
        let mut val: u128 = 0;
        for (i, &vi) in v.iter().enumerate().take(k) {
            val += (vi as u128) * self.prefix_products[i];
        }
        val
    }

    #[inline]
    pub fn decode_mod_p(&self, elem: &RnsElem) -> u64 {
        (self.garner_reconstruct_int(elem) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn add(&self, a: &RnsElem, b: &RnsElem) -> RnsElem {
        let mut raw = [0u64; MAX_RNS_CHANNELS];
        for (i, &m) in self.moduli.iter().enumerate() {
            let s = a.r[i] + b.r[i];
            raw[i] = if s >= m { s - m } else { s };
        }
        let reduced = self.decode_mod_p(&RnsElem { r: raw });
        self.encode(reduced)
    }

    #[inline]
    pub fn sub(&self, a: &RnsElem, b: &RnsElem) -> RnsElem {
        let mut raw = [0u64; MAX_RNS_CHANNELS];
        for (i, &m) in self.moduli.iter().enumerate() {
            // Exact integer a + p - b in [1, 2p - 1] < M
            let s = a.r[i] + self.p_rns.r[i] + m - b.r[i];
            raw[i] = s % m;
        }
        let reduced = self.decode_mod_p(&RnsElem { r: raw });
        self.encode(reduced)
    }

    #[inline]
    pub fn mul(&self, a: &RnsElem, b: &RnsElem) -> RnsElem {
        let mut raw = [0u64; MAX_RNS_CHANNELS];
        for (i, &m) in self.moduli.iter().enumerate() {
            raw[i] = ((a.r[i] as u128 * b.r[i] as u128) % (m as u128)) as u64;
        }
        let reduced = self.decode_mod_p(&RnsElem { r: raw });
        self.encode(reduced)
    }

    pub fn pow(&self, base: &RnsElem, mut exp: u64) -> RnsElem {
        let mut acc = self.encode(1);
        let mut cur = *base;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(&acc, &cur);
            }
            exp >>= 1;
            if exp > 0 {
                cur = self.mul(&cur, &cur);
            }
        }
        acc
    }

    /// Pure RNS modular inversion via Fermat's Little Theorem `a^{p-2} mod p`.
    pub fn inv(&self, a: &RnsElem) -> Option<RnsElem> {
        if self.decode_mod_p(a) == 0 {
            return None;
        }
        Some(self.pow(a, self.p - 2))
    }

    /// Exact RNS modular inversion counted (returns inverse and number of RNS Garner reductions).
    pub fn inv_counted(&self, a: &RnsElem, rns_ops: &mut u64) -> Option<RnsElem> {
        if self.decode_mod_p(a) == 0 {
            return None;
        }
        let mut exp = self.p - 2;
        let mut acc = self.encode(1);
        let mut cur = *a;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(&acc, &cur);
                *rns_ops += 1;
            }
            exp >>= 1;
            if exp > 0 {
                cur = self.mul(&cur, &cur);
                *rns_ops += 1;
            }
        }
        Some(acc)
    }
}

#[derive(Clone, Copy, Debug)]
pub enum RnsPoint {
    Infinity,
    Affine { x: RnsElem, y: RnsElem },
}

#[derive(Clone, Debug)]
pub struct RnsEcCurve {
    pub ctx: RnsContext,
    pub a_rns: RnsElem,
    pub two_rns: RnsElem,
    pub three_rns: RnsElem,
}

impl RnsEcCurve {
    pub fn new(curve: &EcCurve, modulus_pool: &[u64]) -> Result<Self, String> {
        let ctx = RnsContext::new(curve.p, modulus_pool)?;
        let a_rns = ctx.encode(curve.a);
        let two_rns = ctx.encode(2);
        let three_rns = ctx.encode(3);
        Ok(Self {
            ctx,
            a_rns,
            two_rns,
            three_rns,
        })
    }

    pub fn encode_point(&self, pt: Point) -> RnsPoint {
        match pt {
            Point::Infinity => RnsPoint::Infinity,
            Point::Affine { x, y } => RnsPoint::Affine {
                x: self.ctx.encode(x),
                y: self.ctx.encode(y),
            },
        }
    }

    pub fn decode_point(&self, pt: RnsPoint) -> Point {
        match pt {
            RnsPoint::Infinity => Point::Infinity,
            RnsPoint::Affine { x, y } => Point::Affine {
                x: self.ctx.decode_mod_p(&x),
                y: self.ctx.decode_mod_p(&y),
            },
        }
    }

    pub fn neg(&self, pt: RnsPoint) -> RnsPoint {
        match pt {
            RnsPoint::Infinity => RnsPoint::Infinity,
            RnsPoint::Affine { x, y } => {
                let y_val = self.ctx.decode_mod_p(&y);
                if y_val == 0 {
                    RnsPoint::Affine { x, y }
                } else {
                    RnsPoint::Affine {
                        x,
                        y: self.ctx.encode(self.ctx.p - y_val),
                    }
                }
            }
        }
    }

    pub fn double_counted(&self, pt: RnsPoint, rns_ops: &mut u64) -> RnsPoint {
        match pt {
            RnsPoint::Infinity => RnsPoint::Infinity,
            RnsPoint::Affine { x, y } => {
                if self.ctx.decode_mod_p(&y) == 0 {
                    return RnsPoint::Infinity;
                }
                let x2 = self.ctx.mul(&x, &x);
                let tx2 = self.ctx.mul(&self.three_rns, &x2);
                let num = self.ctx.add(&tx2, &self.a_rns);
                let den = self.ctx.mul(&self.two_rns, &y);
                *rns_ops += 4;
                let inv = self
                    .ctx
                    .inv_counted(&den, rns_ops)
                    .expect("RNS field inversion");
                let lam = self.ctx.mul(&num, &inv);
                let lam2 = self.ctx.mul(&lam, &lam);
                let two_x = self.ctx.mul(&self.two_rns, &x);
                let x3 = self.ctx.sub(&lam2, &two_x);
                let dx = self.ctx.sub(&x, &x3);
                let ldx = self.ctx.mul(&lam, &dx);
                let y3 = self.ctx.sub(&ldx, &y);
                *rns_ops += 7;
                RnsPoint::Affine { x: x3, y: y3 }
            }
        }
    }

    pub fn add_counted(&self, p1: RnsPoint, p2: RnsPoint, rns_ops: &mut u64) -> RnsPoint {
        match (p1, p2) {
            (RnsPoint::Infinity, q) => q,
            (p, RnsPoint::Infinity) => p,
            (RnsPoint::Affine { x: x1, y: y1 }, RnsPoint::Affine { x: x2, y: y2 }) => {
                let x1v = self.ctx.decode_mod_p(&x1);
                let x2v = self.ctx.decode_mod_p(&x2);
                if x1v == x2v {
                    let ysum = self.ctx.add(&y1, &y2);
                    *rns_ops += 1;
                    if self.ctx.decode_mod_p(&ysum) == 0 {
                        return RnsPoint::Infinity;
                    }
                    return self.double_counted(p1, rns_ops);
                }
                let num = self.ctx.sub(&y2, &y1);
                let den = self.ctx.sub(&x2, &x1);
                *rns_ops += 2;
                let inv = self
                    .ctx
                    .inv_counted(&den, rns_ops)
                    .expect("RNS field inversion");
                let lam = self.ctx.mul(&num, &inv);
                let lam2 = self.ctx.mul(&lam, &lam);
                let t1 = self.ctx.sub(&lam2, &x1);
                let x3 = self.ctx.sub(&t1, &x2);
                let dx = self.ctx.sub(&x1, &x3);
                let ldx = self.ctx.mul(&lam, &dx);
                let y3 = self.ctx.sub(&ldx, &y1);
                *rns_ops += 7;
                RnsPoint::Affine { x: x3, y: y3 }
            }
        }
    }

    pub fn add(&self, p1: RnsPoint, p2: RnsPoint) -> RnsPoint {
        let mut dummy = 0u64;
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul(&self, mut k: u64, pt: RnsPoint) -> RnsPoint {
        let mut dummy = 0u64;
        let mut acc = RnsPoint::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, &mut dummy);
            }
            k >>= 1;
            if k > 0 {
                base = self.double_counted(base, &mut dummy);
            }
        }
        acc
    }
}

// ============================================================================
// Exact Garner CRT Reconstruction for Arbitrary Pairwise Coprime Moduli
// ============================================================================

pub fn garner_crt_reconstruct(congruences: &[(u64, u64)]) -> Result<u64, String> {
    if congruences.is_empty() {
        return Ok(0);
    }
    let k = congruences.len();
    let mut prefix: Vec<u128> = Vec::with_capacity(k);
    let mut cur: u128 = 1;
    for &(_, m) in congruences {
        prefix.push(cur);
        cur = cur.checked_mul(m as u128).ok_or("Garner CRT overflow")?;
    }
    let mut v: Vec<u64> = Vec::with_capacity(k);
    v.push(congruences[0].0 % congruences[0].1);
    for i in 1..k {
        let (ri, mi) = congruences[i];
        let mut acc_mod: u128 = 0;
        for j in 0..i {
            let term = ((v[j] as u128) * (prefix[j] % (mi as u128))) % (mi as u128);
            acc_mod = (acc_mod + term) % (mi as u128);
        }
        let diff = mod_sub(ri % mi, acc_mod as u64, mi);
        let pref_mod = (prefix[i] % (mi as u128)) as u64;
        let inv = mod_inv(pref_mod, mi).ok_or("non-coprime Garner CRT moduli")?;
        v.push(mod_mul(diff, inv, mi));
    }
    let mut val: u128 = 0;
    for i in 0..k {
        val += (v[i] as u128) * prefix[i];
    }
    Ok((val % cur) as u64)
}

// ============================================================================
// Exact Pohlig-Hellman + Garner CRT Solver
// ============================================================================

fn bsgs_small_subgroup(
    curve: &EcCurve,
    base: Point,
    target: Point,
    q: u64,
    ops: &mut u64,
) -> Option<u64> {
    let m = ((q as f64).sqrt().ceil() as u64).max(1);
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Infinity;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = curve.add(cur, base);
        *ops += 1;
    }
    let factor = curve.neg(cur); // -[m]base
    let mut gamma = target;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let k = i * m + j;
            if k < q {
                return Some(k);
            }
        }
        gamma = curve.add(gamma, factor);
        *ops += 1;
    }
    None
}

pub fn pohlig_hellman_garner_solve(
    curve: &EcCurve,
    g: Point,
    q_pt: Point,
    order: u64,
    factors: &[(u64, u32)],
) -> Result<(u64, u64), String> {
    let mut ops = 0u64;
    let mut congruences = Vec::with_capacity(factors.len());

    for &(q, e) in factors {
        let qe = q.pow(e);
        let g0 = curve.scalar_mul_counted(order / q, g, &mut ops);
        let mut x_i: u64 = 0;
        let mut q_pow: u64 = 1;
        let mut sub_pt = q_pt;
        let mut g_qpow = g;
        for j in 0..e {
            let next_q_pow = q_pow * q;
            let h_j = curve.scalar_mul_counted(order / next_q_pow, sub_pt, &mut ops);
            let d_j = bsgs_small_subgroup(curve, g0, h_j, q, &mut ops)
                .ok_or_else(|| format!("BSGS failed for q={q}"))?;
            if d_j > 0 {
                let delta = curve.scalar_mul_counted(d_j, g_qpow, &mut ops);
                sub_pt = curve.add(sub_pt, curve.neg(delta));
                ops += 1;
            }
            x_i += d_j * q_pow;
            q_pow = next_q_pow;
            if j + 1 < e {
                g_qpow = curve.scalar_mul_counted(q, g_qpow, &mut ops);
            }
        }
        congruences.push((x_i % qe, qe));
    }

    let k_rec = garner_crt_reconstruct(&congruences)?;
    Ok((k_rec, ops))
}

// ============================================================================
// W = 16 Negation Pollard Rho (Identical Walk for Native & RNS-Backed Modes)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub peak_bytes: usize,
    pub rns_field_ops: u64,
    pub wall_ns: u64,
}

#[derive(Clone, Copy)]
struct NativeWalker {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Copy)]
struct RnsWalker {
    pt: RnsPoint,
    a: u64,
    b: u64,
}

#[allow(clippy::too_many_arguments)]
fn solve_linear_collision(
    a1: u64,
    b1: u64,
    a2: u64,
    b2: u64,
    order: u64,
    curve: &EcCurve,
    g: Point,
    q_pt: Point,
) -> Option<u64> {
    let da = mod_sub(a1, a2, order);
    let db = mod_sub(b2, b1, order);
    if db == 0 {
        return None;
    }
    let d = gcd(db, order);
    if !da.is_multiple_of(d) || d > 256 {
        return None;
    }
    let reduced_order = order / d;
    let inv = mod_inv(db / d, reduced_order)?;
    let k0 = mod_mul(da / d, inv, reduced_order);
    for t in 0..d {
        let cand = k0 + t * reduced_order;
        if curve.scalar_mul(cand, g) == q_pt {
            return Some(cand);
        }
    }
    None
}

#[inline]
fn rho_partition_native(pt: Point, mask: usize) -> usize {
    match pt {
        Point::Infinity => 0,
        Point::Affine { x, .. } => (x as usize) & mask,
    }
}

#[inline]
fn normalize_neg_native(curve: &EcCurve, order: u64, w: &mut NativeWalker) -> bool {
    if let Point::Affine { x, y } = w.pt {
        if y > curve.p - y {
            w.pt = Point::Affine { x, y: curve.p - y };
            w.a = if w.a == 0 { 0 } else { order - w.a };
            w.b = if w.b == 0 { 0 } else { order - w.b };
            return true;
        }
    }
    false
}

#[inline]
fn normalize_neg_rns(rns: &RnsEcCurve, order: u64, w: &mut RnsWalker) -> bool {
    if let RnsPoint::Affine { x, y } = w.pt {
        let yv = rns.ctx.decode_mod_p(&y);
        if yv > rns.ctx.p - yv {
            w.pt = RnsPoint::Affine {
                x,
                y: rns.ctx.encode(rns.ctx.p - yv),
            };
            w.a = if w.a == 0 { 0 } else { order - w.a };
            w.b = if w.b == 0 { 0 } else { order - w.b };
            return true;
        }
    }
    false
}

pub fn pollard_rho_w16_native(
    curve: &EcCurve,
    g: Point,
    q_pt: Point,
    order: u64,
    walk_width: usize,
    walk_seed: u64,
) -> Result<RhoResult, String> {
    debug_assert!(walk_width.is_power_of_two());
    let t0 = Instant::now();
    let mask = walk_width - 1;
    let mut rng = SplitMix64::new(walk_seed);

    let peak_bytes = walk_width * (std::mem::size_of::<Point>() + 16)
        + 2 * std::mem::size_of::<NativeWalker>();

    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let max_restarts = 64u64;

    loop {
        let mut alphas = Vec::with_capacity(walk_width);
        let mut betas = Vec::with_capacity(walk_width);
        let mut step_pts = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let al = rng.next_range(1, order);
            let be = rng.next_range(1, order);
            let pt = curve.add(curve.scalar_mul(al, g), curve.scalar_mul(be, q_pt));
            alphas.push(al);
            betas.push(be);
            step_pts.push(pt);
        }

        let step_fn = |w: &mut NativeWalker| {
            let idx = rho_partition_native(w.pt, mask);
            w.pt = curve.add(w.pt, step_pts[idx]);
            w.a = mod_add(w.a, alphas[idx], order);
            w.b = mod_add(w.b, betas[idx], order);
            let flipped = normalize_neg_native(curve, order, w);
            // Canonical deterministic fruitless 2-cycle escape (pure function of input state)
            if flipped && rho_partition_native(w.pt, mask) == idx {
                w.pt = curve.double(w.pt);
                w.a = mod_add(w.a, w.a, order);
                w.b = mod_add(w.b, w.b, order);
                normalize_neg_native(curve, order, w);
            }
        };

        let a0 = rng.next_range(1, order);
        let b0 = rng.next_range(1, order);
        let mut tortoise = NativeWalker {
            pt: curve.add(curve.scalar_mul(a0, g), curve.scalar_mul(b0, q_pt)),
            a: a0,
            b: b0,
        };
        normalize_neg_native(curve, order, &mut tortoise);
        let mut hare = tortoise;
        step_fn(&mut hare);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_walk_steps = 32 * ((order as f64).sqrt().ceil() as u64 + 64);
        let mut walk_steps = 1u64;

        while tortoise.pt != hare.pt && walk_steps < max_walk_steps {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            step_fn(&mut hare);
            lam += 1;
            walk_steps += 1;
            total_steps += 1;
        }

        if tortoise.pt == hare.pt {
            if let Some(k) = solve_linear_collision(
                tortoise.a, tortoise.b, hare.a, hare.b, order, curve, g, q_pt,
            ) {
                let verified = curve.scalar_mul(k, g) == q_pt;
                return Ok(RhoResult {
                    k_rec: k,
                    verified,
                    steps: total_steps,
                    restarts,
                    peak_bytes,
                    rns_field_ops: 0,
                    wall_ns: t0.elapsed().as_nanos() as u64,
                });
            }
        }
        restarts += 1;
        if restarts > max_restarts {
            return Err(format!(
                "native Pollard rho exceeded max restarts (p={}, order={}, total_steps={})",
                curve.p, order, total_steps
            ));
        }
    }
}

pub fn pollard_rho_w16_rns(
    curve: &EcCurve,
    rns: &RnsEcCurve,
    g: Point,
    q_pt: Point,
    order: u64,
    walk_width: usize,
    walk_seed: u64,
) -> Result<RhoResult, String> {
    debug_assert!(walk_width.is_power_of_two());
    let t0 = Instant::now();
    let mask = walk_width - 1;
    let mut rng = SplitMix64::new(walk_seed);
    let mut rns_field_ops = 0u64;

    let g_rns = rns.encode_point(g);
    let q_rns = rns.encode_point(q_pt);

    // O(1) working memory: compact u16 residues per channel (m_j <= 283)
    let compact_pt_bytes = 2 * rns.ctx.num_channels() * 2;
    let working_bytes = walk_width * (compact_pt_bytes + 16) + 2 * (compact_pt_bytes + 16);

    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let max_restarts = 64u64;

    loop {
        let mut alphas = Vec::with_capacity(walk_width);
        let mut betas = Vec::with_capacity(walk_width);
        let mut step_pts = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let al = rng.next_range(1, order);
            let be = rng.next_range(1, order);
            let pt = rns.add(rns.scalar_mul(al, g_rns), rns.scalar_mul(be, q_rns));
            alphas.push(al);
            betas.push(be);
            step_pts.push(pt);
        }

        let step_fn = |w: &mut RnsWalker, ops: &mut u64| {
            let idx = match w.pt {
                RnsPoint::Infinity => 0,
                RnsPoint::Affine { x, .. } => (rns.ctx.decode_mod_p(&x) as usize) & mask,
            };
            w.pt = rns.add_counted(w.pt, step_pts[idx], ops);
            w.a = mod_add(w.a, alphas[idx], order);
            w.b = mod_add(w.b, betas[idx], order);
            let flipped = normalize_neg_rns(rns, order, w);
            let new_idx = match w.pt {
                RnsPoint::Infinity => 0,
                RnsPoint::Affine { x, .. } => (rns.ctx.decode_mod_p(&x) as usize) & mask,
            };
            if flipped && new_idx == idx {
                w.pt = rns.double_counted(w.pt, ops);
                w.a = mod_add(w.a, w.a, order);
                w.b = mod_add(w.b, w.b, order);
                normalize_neg_rns(rns, order, w);
            }
        };

        let a0 = rng.next_range(1, order);
        let b0 = rng.next_range(1, order);
        let mut tortoise = RnsWalker {
            pt: rns.add(rns.scalar_mul(a0, g_rns), rns.scalar_mul(b0, q_rns)),
            a: a0,
            b: b0,
        };
        normalize_neg_rns(rns, order, &mut tortoise);
        let mut hare = tortoise;
        step_fn(&mut hare, &mut rns_field_ops);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_walk_steps = 32 * ((order as f64).sqrt().ceil() as u64 + 64);
        let mut walk_steps = 1u64;

        while rns.decode_point(tortoise.pt) != rns.decode_point(hare.pt)
            && walk_steps < max_walk_steps
        {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            step_fn(&mut hare, &mut rns_field_ops);
            lam += 1;
            walk_steps += 1;
            total_steps += 1;
        }

        if rns.decode_point(tortoise.pt) == rns.decode_point(hare.pt) {
            if let Some(k) = solve_linear_collision(
                tortoise.a, tortoise.b, hare.a, hare.b, order, curve, g, q_pt,
            ) {
                let verified = rns.decode_point(rns.scalar_mul(k, g_rns)) == q_pt;
                return Ok(RhoResult {
                    k_rec: k,
                    verified,
                    steps: total_steps,
                    restarts,
                    peak_bytes: working_bytes,
                    rns_field_ops,
                    wall_ns: t0.elapsed().as_nanos() as u64,
                });
            }
        }
        restarts += 1;
        if restarts > max_restarts {
            return Err("RNS Pollard rho exceeded max restarts".to_string());
        }
    }
}

// ============================================================================
// Curve Generators (Smooth Composite-Order & Cold Prime-Order)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SmoothCurveInstance {
    pub bits: u32,
    pub curve: EcCurve,
    pub g: Point,
    pub order: u64,
    pub factors: Vec<(u64, u32)>,
    pub q_max: u64,
}

#[derive(Clone, Debug)]
pub struct PrimeCurveInstance {
    pub bits: u32,
    pub curve: EcCurve,
    pub g: Point,
    pub order: u64,
}

pub fn generate_smooth_curve(
    rng: &mut SplitMix64,
    bits: u32,
    q_max: u64,
    min_distinct: usize,
) -> SmoothCurveInstance {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let p = random_prime_bits(rng, bits);
        for _ in 0..24 {
            let a = rng.next_range(1, p);
            let b = rng.next_range(1, p);
            let curve = EcCurve { p, a, b };
            if !curve.is_non_singular() {
                continue;
            }
            let g = curve.random_point(rng);
            if let Some(ord) = curve.point_order_hasse_bsgs(g) {
                if ord < lo || ord >= hi {
                    continue;
                }
                let factors = factor_u64(ord);
                let max_q = factors.iter().map(|&(q, _)| q).max().unwrap_or(0);
                if max_q <= q_max && factors.len() >= min_distinct {
                    return SmoothCurveInstance {
                        bits,
                        curve,
                        g,
                        order: ord,
                        factors,
                        q_max: max_q,
                    };
                }
            }
        }
    }
}

pub fn generate_cold_prime_curve(rng: &mut SplitMix64, bits: u32) -> PrimeCurveInstance {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let p = random_prime_bits(rng, bits);
        for _ in 0..24 {
            // Non-CM (a != 0, b != 0 excludes j=0 and j=1728)
            let a = rng.next_range(1, p);
            let b = rng.next_range(1, p);
            let curve = EcCurve { p, a, b };
            if !curve.is_non_singular() {
                continue;
            }
            let g = curve.random_point(rng);
            if let Some(ord) = curve.point_order_hasse_bsgs(g) {
                if ord >= lo && ord < hi && ord != p && is_prime_u64(ord) {
                    return PrimeCurveInstance {
                        bits,
                        curve,
                        g,
                        order: ord,
                    };
                }
            }
        }
    }
}

// ============================================================================
// Statistics Helpers (OLS Log-Log Fit, Welch Z, ROC-AUC, Miller-Madow MI)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let dof = (n - 2.0).max(1.0);
    let se_slope = if sxx > 0.0 {
        ((sse / dof) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = 1.96;
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slope - t_crit * se_slope,
        ci_high: slope + t_crit * se_slope,
    }
}

pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let na = a.len() as f64;
    let nb = b.len() as f64;
    let ma = a.iter().sum::<f64>() / na;
    let mb = b.iter().sum::<f64>() / nb;
    let va = a.iter().map(|&x| (x - ma).powi(2)).sum::<f64>() / (na - 1.0).max(1.0);
    let vb = b.iter().map(|&x| (x - mb).powi(2)).sum::<f64>() / (nb - 1.0).max(1.0);
    let se = (va / na + vb / nb).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (ma - mb) / se
    }
}

/// Exact tie-aware ROC-AUC and Mann-Whitney Z-score for predicting binary `label` from discrete `score`.
pub fn discrete_roc_auc_z(scores: &[u64], labels: &[u8]) -> (f64, f64) {
    let mut pos: Vec<u64> = Vec::new();
    let mut neg: Vec<u64> = Vec::new();
    for (&s, &l) in scores.iter().zip(labels.iter()) {
        if l == 1 {
            pos.push(s);
        } else {
            neg.push(s);
        }
    }
    let n1 = pos.len() as f64;
    let n0 = neg.len() as f64;
    if n1 == 0.0 || n0 == 0.0 {
        return (0.5, 0.0);
    }
    let mut wins = 0.0;
    let mut ties = 0.0;
    for &sp in &pos {
        for &sn in &neg {
            if sp > sn {
                wins += 1.0;
            } else if sp == sn {
                ties += 1.0;
            }
        }
    }
    let auc = (wins + 0.5 * ties) / (n1 * n0);
    let se = ((n0 + n1 + 1.0) / (12.0 * n0 * n1)).sqrt();
    let z = if se > 0.0 { (auc - 0.5) / se } else { 0.0 };
    (auc, z)
}

/// Contingency-table Miller-Madow bias-corrected MI (bits) and Pearson chi-square Z-score.
pub fn contingency_mi_chi2(xs: &[u64], ks: &[u64], m: usize) -> (f64, f64, f64, f64) {
    let n = xs.len() as f64;
    let mut table = vec![0usize; m * m];
    let mut row_sum = vec![0usize; m];
    let mut col_sum = vec![0usize; m];
    let mut exact_hits = 0usize;
    for (&xv, &kv) in xs.iter().zip(ks.iter()) {
        let r = (xv as usize) % m;
        let c = (kv as usize) % m;
        table[r * m + c] += 1;
        row_sum[r] += 1;
        col_sum[c] += 1;
        if r == c {
            exact_hits += 1;
        }
    }
    let mut mi_raw = 0.0f64;
    let mut chi2 = 0.0f64;
    for r in 0..m {
        for c in 0..m {
            let obs = table[r * m + c] as f64;
            let exp = (row_sum[r] as f64) * (col_sum[c] as f64) / n;
            if exp > 0.0 {
                chi2 += (obs - exp).powi(2) / exp;
            }
            if obs > 0.0 && exp > 0.0 {
                mi_raw += (obs / n) * (obs / exp).log2();
            }
        }
    }
    let df = ((m - 1) * (m - 1)) as f64;
    let mm_bias = df / (2.0 * n * std::f64::consts::LN_2);
    let mi_bc = mi_raw - mm_bias;
    let z_chi2 = if df > 0.0 {
        (chi2 - df) / (2.0 * df).sqrt()
    } else {
        0.0
    };
    let p0 = 1.0 / (m as f64);
    let match_rate = (exact_hits as f64) / n;
    let z_match = (exact_hits as f64 - n * p0) / (n * p0 * (1.0 - p0)).sqrt();
    (match_rate, z_match, mi_bc, z_chi2)
}

// ============================================================================
// Panel Result Data Structures
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub q_max: u64,
    pub distinct_prime_factors: usize,
    pub ph_verified: bool,
    pub rho_verified: bool,
    pub ph_ec_ops: u64,
    pub rho_steps: u64,
    pub speedup_steps: f64,
    pub ph_wall_us: f64,
    pub rho_wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub rns_channels: usize,
    pub dynamic_range_gt_2p2: bool,
    pub field_pairs_tested: usize,
    pub field_add_exact: usize,
    pub field_sub_exact: usize,
    pub field_mul_exact: usize,
    pub ec_ops_tested: usize,
    pub ec_ops_exact: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3aRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub coprime_count: usize,
    pub bijection_verified_count: usize,
    pub mean_roc_auc_x: f64,
    pub mean_roc_auc_y: f64,
    pub mean_mi_bc_x: f64,
    pub mean_mi_bc_y: f64,
    pub max_abs_z_curve: f64,
    pub pooled_z_auc_x: f64,
    pub pooled_z_auc_y: f64,
    pub leaking: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3bRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub nonsingular_moduli: usize,
    pub valid_g_moduli: usize,
    pub total_checks: usize,
    pub off_curve_count: usize,
    pub hom_mismatch_count: usize,
    pub off_curve_rate: f64,
    pub hom_mismatch_rate: f64,
    pub valid_g_checks: usize,
    pub valid_g_mismatch_count: usize,
    pub valid_g_mismatch_rate: f64,
    pub crt_lift_solvable: bool,
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub rns_channels: usize,
    pub targets: usize,
    pub native_verified: usize,
    pub rns_verified: usize,
    pub exact_step_parity_count: usize,
    pub mean_native_steps: f64,
    pub mean_rns_steps: f64,
    pub mean_native_wall_us: f64,
    pub mean_rns_wall_us: f64,
    pub wall_overhead_ratio: f64,
    pub mean_rns_field_ops_per_step: f64,
    pub native_peak_bytes: usize,
    pub rns_peak_bytes: usize,
}

#[derive(Clone, Debug)]
pub struct ModulusBreakdown3a {
    pub m: u64,
    pub expected_match: f64,
    pub observed_match_x: f64,
    pub observed_match_y: f64,
    pub mean_mi_bc_x: f64,
    pub mean_mi_bc_y: f64,
    pub mean_auc_x: f64,
    pub mean_auc_y: f64,
    pub pooled_z_match_x: f64,
    pub pooled_z_auc_x: f64,
}

#[derive(Clone, Debug)]
pub struct ModulusBreakdown3b {
    pub m: u64,
    pub nonsingular_curves: usize,
    pub total_checks: usize,
    pub off_curve_rate: f64,
    pub hom_mismatch_rate: f64,
}

#[derive(Clone, Debug)]
pub struct FullExperimentResults {
    pub study_id: String,
    pub panel1_rows: Vec<Panel1Row>,
    pub p1_total: usize,
    pub p1_ph_verified: usize,
    pub p1_rho_verified: usize,
    pub p1_ph_ols: OlsFit,
    pub p1_rho_ols: OlsFit,
    pub p1_mean_speedup: f64,
    pub p1_speedup_20b: f64,
    pub panel2_rows: Vec<Panel2Row>,
    pub p2_total_primes: usize,
    pub p2_total_field_pairs: usize,
    pub p2_field_add_exact: usize,
    pub p2_field_sub_exact: usize,
    pub p2_field_mul_exact: usize,
    pub p2_total_ec_ops: usize,
    pub p2_ec_ops_exact: usize,
    pub panel3a_rows: Vec<Panel3aRow>,
    pub panel3a_moduli: Vec<ModulusBreakdown3a>,
    pub p3a_total_curves: usize,
    pub p3a_total_pairs: usize,
    pub p3a_coprime_pairs: usize,
    pub p3a_bijection_verified: usize,
    pub p3a_nontrivial_crt_quotients: usize,
    pub p3a_pohlig_hellman_splits: usize,
    pub p3a_total_targets: usize,
    pub p3a_leaking_curves: usize,
    pub p3a_mean_auc_x: f64,
    pub p3a_mean_auc_y: f64,
    pub p3a_mean_mi_bc_x: f64,
    pub p3a_mean_mi_bc_y: f64,
    pub p3a_max_abs_z_pooled: f64,
    pub p3a_max_abs_z_curve_pooled: f64,
    pub panel3b_rows: Vec<Panel3bRow>,
    pub panel3b_moduli: Vec<ModulusBreakdown3b>,
    pub p3b_total_curves: usize,
    pub p3b_total_targets: usize,
    pub p3b_total_checks: usize,
    pub p3b_curves_above_90pct_mismatch: usize,
    pub p3b_crt_lift_solvable_curves: usize,
    pub p3b_mean_off_curve_rate: f64,
    pub p3b_mean_hom_mismatch_rate: f64,
    pub p3b_min_curve_mismatch_rate: f64,
    pub p3b_valid_g_mismatch_rate: f64,
    pub panel4_rows: Vec<Panel4CurveRow>,
    pub p4_total_targets: usize,
    pub p4_native_verified: usize,
    pub p4_rns_verified: usize,
    pub p4_exact_step_parity: usize,
    pub p4_step_ratio: f64,
    pub p4_welch_z: f64,
    pub p4_native_ols: OlsFit,
    pub p4_rns_ols: OlsFit,
    pub p4_mean_s_rho: f64,
    pub p4_native_max_bytes: usize,
    pub p4_rns_max_bytes: usize,
    pub p4_total_native_wall_ms: f64,
    pub p4_total_rns_wall_ms: f64,
    pub p4_wall_overhead_ratio: f64,
    pub p4_mean_rns_field_ops_per_step: f64,
    pub p4_cold_sub_rho_solves: usize,
    pub wall_s: f64,
}

// ============================================================================
// Execute All 4 Empirical Panels (Panels 1, 2, 3A, 3B, 4)
// ============================================================================

pub fn run_all_panels(cfg: &SeedsConfig) -> Result<FullExperimentResults, String> {
    let t_start = Instant::now();

    // ------------------------------------------------------------------------
    // Panel 1: Positive Control A — Smooth-Order Pohlig-Hellman + Garner CRT
    // ------------------------------------------------------------------------
    let mut rng_p1_curves = SplitMix64::new(cfg.s_panel1_curves);
    let mut rng_p1_targets = SplitMix64::new(cfg.s_panel1_targets);
    let mut rng_p1_walks = SplitMix64::new(cfg.s_panel1_rho_walks);

    let mut panel1_rows = Vec::with_capacity(cfg.panel1_smooth_bits.len());
    let mut p1_xs = Vec::new();
    let mut p1_ph_ys = Vec::new();
    let mut p1_rho_ys = Vec::new();

    for (idx, &bits) in cfg.panel1_smooth_bits.iter().enumerate() {
        let inst = generate_smooth_curve(
            &mut rng_p1_curves,
            bits,
            cfg.panel1_q_max,
            cfg.panel1_min_distinct_factors,
        );
        let k_secret = rng_p1_targets.next_range(1, inst.order);
        let q_pt = inst.curve.scalar_mul(k_secret, inst.g);

        let t_ph = Instant::now();
        let (k_ph, ph_ops) = pohlig_hellman_garner_solve(
            &inst.curve,
            inst.g,
            q_pt,
            inst.order,
            &inst.factors,
        )?;
        let ph_wall_us = t_ph.elapsed().as_nanos() as f64 / 1000.0;
        let ph_verified = k_ph == k_secret && inst.curve.scalar_mul(k_ph, inst.g) == q_pt;

        let walk_seed = rng_p1_walks.next_u64();
        let rho = pollard_rho_w16_native(
            &inst.curve,
            inst.g,
            q_pt,
            inst.order,
            cfg.panel1_rho_walk_width,
            walk_seed,
        )?;
        let rho_verified = rho.verified && rho.k_rec == k_secret;

        let speedup = (rho.steps as f64) / (ph_ops.max(1) as f64);
        p1_xs.push((inst.order as f64).log2());
        p1_ph_ys.push((ph_ops.max(1) as f64).log2());
        p1_rho_ys.push((rho.steps.max(1) as f64).log2());

        panel1_rows.push(Panel1Row {
            idx,
            bits,
            p: inst.curve.p,
            order: inst.order,
            q_max: inst.q_max,
            distinct_prime_factors: inst.factors.len(),
            ph_verified,
            rho_verified,
            ph_ec_ops: ph_ops,
            rho_steps: rho.steps,
            speedup_steps: speedup,
            ph_wall_us,
            rho_wall_us: (rho.wall_ns as f64) / 1000.0,
        });
    }

    let p1_total = panel1_rows.len();
    let p1_ph_verified = panel1_rows.iter().filter(|r| r.ph_verified).count();
    let p1_rho_verified = panel1_rows.iter().filter(|r| r.rho_verified).count();
    let p1_ph_ols = ols_fit(&p1_xs, &p1_ph_ys);
    let p1_rho_ols = ols_fit(&p1_xs, &p1_rho_ys);
    let p1_mean_speedup =
        panel1_rows.iter().map(|r| r.speedup_steps).sum::<f64>() / (p1_total as f64);
    let rows_20b: Vec<&Panel1Row> = panel1_rows.iter().filter(|r| r.bits == 20).collect();
    let p1_speedup_20b = if rows_20b.is_empty() {
        p1_mean_speedup
    } else {
        rows_20b.iter().map(|r| r.speedup_steps).sum::<f64>() / (rows_20b.len() as f64)
    };

    // ------------------------------------------------------------------------
    // Panel 2: Positive Control B — Exact Coordinate-Level RNS/Garner Arithmetic
    // ------------------------------------------------------------------------
    let mut rng_p2_curves = SplitMix64::new(cfg.s_panel2_curves);
    let mut rng_p2_pairs = SplitMix64::new(cfg.s_panel2_pairs);
    let mut rng_p2_ec = SplitMix64::new(cfg.s_panel2_ec_ops);

    let mut panel2_rows = Vec::with_capacity(cfg.panel2_rns_bits.len());
    for (idx, &bits) in cfg.panel2_rns_bits.iter().enumerate() {
        let inst = generate_cold_prime_curve(&mut rng_p2_curves, bits);
        let rns_ec = RnsEcCurve::new(&inst.curve, &cfg.panel2_rns_modulus_pool)?;
        let ctx = &rns_ec.ctx;
        let dyn_ok = ctx.dynamic_range > 2u128 * (inst.curve.p as u128) * (inst.curve.p as u128);

        let mut add_ok = 0usize;
        let mut sub_ok = 0usize;
        let mut mul_ok = 0usize;
        for _ in 0..cfg.panel2_field_pairs_per_prime {
            let a = rng_p2_pairs.next_range(0, inst.curve.p);
            let b = rng_p2_pairs.next_range(0, inst.curve.p);
            let ra = ctx.encode(a);
            let rb = ctx.encode(b);
            if ctx.decode_mod_p(&ctx.add(&ra, &rb)) == mod_add(a, b, inst.curve.p) {
                add_ok += 1;
            }
            if ctx.decode_mod_p(&ctx.sub(&ra, &rb)) == mod_sub(a, b, inst.curve.p) {
                sub_ok += 1;
            }
            if ctx.decode_mod_p(&ctx.mul(&ra, &rb)) == mod_mul(a, b, inst.curve.p) {
                mul_ok += 1;
            }
        }

        let mut ec_ok = 0usize;
        let half = cfg.panel2_ec_ops_per_prime / 2;
        for _ in 0..half {
            let k1 = rng_p2_ec.next_range(1, inst.order);
            let k2 = rng_p2_ec.next_range(1, inst.order);
            let p1 = inst.curve.scalar_mul(k1, inst.g);
            let p2 = inst.curve.scalar_mul(k2, inst.g);
            let native_sum = inst.curve.add(p1, p2);
            let rns_sum = rns_ec.decode_point(rns_ec.add(
                rns_ec.encode_point(p1),
                rns_ec.encode_point(p2),
            ));
            if native_sum == rns_sum {
                ec_ok += 1;
            }
        }
        for _ in half..cfg.panel2_ec_ops_per_prime {
            let k = rng_p2_ec.next_range(1, inst.order);
            let native_mul = inst.curve.scalar_mul(k, inst.g);
            let rns_mul = rns_ec.decode_point(rns_ec.scalar_mul(k, rns_ec.encode_point(inst.g)));
            if native_mul == rns_mul {
                ec_ok += 1;
            }
        }

        panel2_rows.push(Panel2Row {
            idx,
            bits,
            p: inst.curve.p,
            rns_channels: ctx.num_channels(),
            dynamic_range_gt_2p2: dyn_ok,
            field_pairs_tested: cfg.panel2_field_pairs_per_prime,
            field_add_exact: add_ok,
            field_sub_exact: sub_ok,
            field_mul_exact: mul_ok,
            ec_ops_tested: cfg.panel2_ec_ops_per_prime,
            ec_ops_exact: ec_ok,
        });
    }

    let p2_total_primes = panel2_rows.len();
    let p2_total_field_pairs: usize = panel2_rows.iter().map(|r| r.field_pairs_tested).sum();
    let p2_field_add_exact: usize = panel2_rows.iter().map(|r| r.field_add_exact).sum();
    let p2_field_sub_exact: usize = panel2_rows.iter().map(|r| r.field_sub_exact).sum();
    let p2_field_mul_exact: usize = panel2_rows.iter().map(|r| r.field_mul_exact).sum();
    let p2_total_ec_ops: usize = panel2_rows.iter().map(|r| r.ec_ops_tested).sum();
    let p2_ec_ops_exact: usize = panel2_rows.iter().map(|r| r.ec_ops_exact).sum();

    // ------------------------------------------------------------------------
    // Generate 28 Cold Prime-Order Curves (Shared by Panels 3A, 3B, and 4)
    // ------------------------------------------------------------------------
    let mut rng_cold_curves = SplitMix64::new(cfg.s_panel3_cold_curves);
    let mut cold_curves = Vec::with_capacity(cfg.panel3_cold_bits.len());
    for &bits in &cfg.panel3_cold_bits {
        cold_curves.push(generate_cold_prime_curve(&mut rng_cold_curves, bits));
    }

    // ------------------------------------------------------------------------
    // Panel 3A: Prime-Order Indivisibility & RNS-Channel Zero-Information Wall
    // ------------------------------------------------------------------------
    let mut rng_p3a_targets = SplitMix64::new(cfg.s_panel3a_targets);
    let mut panel3a_rows = Vec::with_capacity(cold_curves.len());
    let num_ch = cfg.panel3a_rns_channels.len();
    let mut ch_match_x_sum = vec![0.0f64; num_ch];
    let mut ch_match_y_sum = vec![0.0f64; num_ch];
    let mut ch_mi_x_sum = vec![0.0f64; num_ch];
    let mut ch_mi_y_sum = vec![0.0f64; num_ch];
    let mut ch_auc_x_sum = vec![0.0f64; num_ch];
    let mut ch_auc_y_sum = vec![0.0f64; num_ch];
    let mut ch_z_match_x_sum = vec![0.0f64; num_ch];
    let mut ch_z_auc_x_sum = vec![0.0f64; num_ch];
    let mut ch_z_match_y_sum = vec![0.0f64; num_ch];
    let mut ch_z_auc_y_sum = vec![0.0f64; num_ch];
    let mut ch_z_chi2_x_sum = vec![0.0f64; num_ch];
    let mut ch_z_chi2_y_sum = vec![0.0f64; num_ch];

    for (idx, inst) in cold_curves.iter().enumerate() {
        let mut coprime_count = 0usize;
        let mut bij_count = 0usize;
        let witness_pt = inst.curve.scalar_mul(12345 % inst.order, inst.g);
        for &q in &cfg.panel3a_small_order_primes {
            if gcd(inst.order, q) == 1 {
                coprime_count += 1;
                if let Some(q_inv) = mod_inv(q, inst.order) {
                    let round_trip = inst
                        .curve
                        .scalar_mul(q, inst.curve.scalar_mul(q_inv, witness_pt));
                    if round_trip == witness_pt {
                        bij_count += 1;
                    }
                }
            }
        }

        let nt = cfg.panel3a_targets_per_curve;
        let mut seen_k = std::collections::HashSet::with_capacity(nt * 2);
        let mut ks = Vec::with_capacity(nt);
        let mut lsbs = Vec::with_capacity(nt);
        let mut xs = Vec::with_capacity(nt);
        let mut ys = Vec::with_capacity(nt);
        while ks.len() < nt {
            let k = rng_p3a_targets.next_range(1, inst.order);
            if !seen_k.insert(k) {
                continue;
            }
            let q_pt = inst.curve.scalar_mul(k, inst.g);
            if let Point::Affine { x, y } = q_pt {
                ks.push(k);
                lsbs.push((k & 1) as u8);
                xs.push(x);
                ys.push(y);
            }
        }

        let mut auc_x_acc = 0.0f64;
        let mut auc_y_acc = 0.0f64;
        let mut mi_x_acc = 0.0f64;
        let mut mi_y_acc = 0.0f64;
        let mut z_auc_x_acc = 0.0f64;
        let mut z_auc_y_acc = 0.0f64;
        let mut z_match_x_acc = 0.0f64;
        let mut z_match_y_acc = 0.0f64;
        let mut max_abs_z_curve = 0.0f64;

        for (ci, &m) in cfg.panel3a_rns_channels.iter().enumerate() {
            let rx: Vec<u64> = xs.iter().map(|&v| v % m).collect();
            let ry: Vec<u64> = ys.iter().map(|&v| v % m).collect();
            let rk: Vec<u64> = ks.iter().map(|&v| v % m).collect();

            let (mx, zmx, mix, zcx) = contingency_mi_chi2(&rx, &rk, m as usize);
            let (my, zmy, miy, zcy) = contingency_mi_chi2(&ry, &rk, m as usize);
            let (auc_x, z_ax) = discrete_roc_auc_z(&rx, &lsbs);
            let (auc_y, z_ay) = discrete_roc_auc_z(&ry, &lsbs);

            ch_match_x_sum[ci] += mx;
            ch_match_y_sum[ci] += my;
            ch_mi_x_sum[ci] += mix;
            ch_mi_y_sum[ci] += miy;
            ch_auc_x_sum[ci] += auc_x;
            ch_auc_y_sum[ci] += auc_y;
            ch_z_match_x_sum[ci] += zmx;
            ch_z_match_y_sum[ci] += zmy;
            ch_z_auc_x_sum[ci] += z_ax;
            ch_z_auc_y_sum[ci] += z_ay;
            ch_z_chi2_x_sum[ci] += zcx;
            ch_z_chi2_y_sum[ci] += zcy;

            auc_x_acc += auc_x;
            auc_y_acc += auc_y;
            mi_x_acc += mix;
            mi_y_acc += miy;
            z_auc_x_acc += z_ax;
            z_auc_y_acc += z_ay;
            z_match_x_acc += zmx;
            z_match_y_acc += zmy;

            for z in [zmx, zmy, zcx, zcy, z_ax, z_ay] {
                if z.abs() > max_abs_z_curve {
                    max_abs_z_curve = z.abs();
                }
            }
        }

        let inv_ch = 1.0 / (num_ch as f64);
        let sqrt_ch = (num_ch as f64).sqrt();
        let pooled_z_auc_x = z_auc_x_acc / sqrt_ch;
        let pooled_z_auc_y = z_auc_y_acc / sqrt_ch;
        let pooled_z_match_x = z_match_x_acc / sqrt_ch;
        let pooled_z_match_y = z_match_y_acc / sqrt_ch;
        let curve_pooled_max = [
            pooled_z_auc_x.abs(),
            pooled_z_auc_y.abs(),
            pooled_z_match_x.abs(),
            pooled_z_match_y.abs(),
        ]
        .into_iter()
        .fold(0.0f64, f64::max);
        let leaking = curve_pooled_max >= 3.5;

        panel3a_rows.push(Panel3aRow {
            idx,
            bits: inst.bits,
            p: inst.curve.p,
            order: inst.order,
            coprime_count,
            bijection_verified_count: bij_count,
            mean_roc_auc_x: auc_x_acc * inv_ch,
            mean_roc_auc_y: auc_y_acc * inv_ch,
            mean_mi_bc_x: mi_x_acc * inv_ch,
            mean_mi_bc_y: mi_y_acc * inv_ch,
            max_abs_z_curve,
            pooled_z_auc_x,
            pooled_z_auc_y,
            leaking,
        });
    }

    let n_cold = cold_curves.len() as f64;
    let sqrt_cold = n_cold.sqrt();
    let mut panel3a_moduli = Vec::with_capacity(num_ch);
    let mut p3a_max_abs_z_pooled = 0.0f64;
    for (ci, &m) in cfg.panel3a_rns_channels.iter().enumerate() {
        let pz_mx = ch_z_match_x_sum[ci] / sqrt_cold;
        let pz_my = ch_z_match_y_sum[ci] / sqrt_cold;
        let pz_ax = ch_z_auc_x_sum[ci] / sqrt_cold;
        let pz_ay = ch_z_auc_y_sum[ci] / sqrt_cold;
        let pz_cx = ch_z_chi2_x_sum[ci] / sqrt_cold;
        let pz_cy = ch_z_chi2_y_sum[ci] / sqrt_cold;
        for z in [pz_mx, pz_my, pz_ax, pz_ay, pz_cx, pz_cy] {
            if z.abs() > p3a_max_abs_z_pooled {
                p3a_max_abs_z_pooled = z.abs();
            }
        }
        panel3a_moduli.push(ModulusBreakdown3a {
            m,
            expected_match: 1.0 / (m as f64),
            observed_match_x: ch_match_x_sum[ci] / n_cold,
            observed_match_y: ch_match_y_sum[ci] / n_cold,
            mean_mi_bc_x: ch_mi_x_sum[ci] / n_cold,
            mean_mi_bc_y: ch_mi_y_sum[ci] / n_cold,
            mean_auc_x: ch_auc_x_sum[ci] / n_cold,
            mean_auc_y: ch_auc_y_sum[ci] / n_cold,
            pooled_z_match_x: pz_mx,
            pooled_z_auc_x: pz_ax,
        });
    }

    let p3a_total_curves = panel3a_rows.len();
    let p3a_total_pairs = p3a_total_curves * cfg.panel3a_small_order_primes.len();
    let p3a_coprime_pairs: usize = panel3a_rows.iter().map(|r| r.coprime_count).sum();
    let p3a_bijection_verified: usize = panel3a_rows
        .iter()
        .map(|r| r.bijection_verified_count)
        .sum();
    let p3a_nontrivial_crt_quotients = p3a_total_pairs - p3a_coprime_pairs;
    let p3a_pohlig_hellman_splits = panel3a_rows
        .iter()
        .filter(|r| r.coprime_count < cfg.panel3a_small_order_primes.len())
        .count();
    let p3a_total_targets = p3a_total_curves * cfg.panel3a_targets_per_curve;
    let p3a_leaking_curves = panel3a_rows.iter().filter(|r| r.leaking).count();
    let p3a_mean_auc_x =
        panel3a_rows.iter().map(|r| r.mean_roc_auc_x).sum::<f64>() / n_cold;
    let p3a_mean_auc_y =
        panel3a_rows.iter().map(|r| r.mean_roc_auc_y).sum::<f64>() / n_cold;
    let p3a_mean_mi_bc_x =
        panel3a_rows.iter().map(|r| r.mean_mi_bc_x).sum::<f64>() / n_cold;
    let p3a_mean_mi_bc_y =
        panel3a_rows.iter().map(|r| r.mean_mi_bc_y).sum::<f64>() / n_cold;
    let p3a_max_abs_z_curve_pooled = panel3a_rows
        .iter()
        .map(|r| r.pooled_z_auc_x.abs().max(r.pooled_z_auc_y.abs()))
        .fold(0.0f64, f64::max);

    // ------------------------------------------------------------------------
    // Panel 3B: Naive Ring-Lift Coordinate Reduction E(Z/pZ) -/-> E(Z/m_i Z)
    // ------------------------------------------------------------------------
    let mut rng_p3b_targets = SplitMix64::new(cfg.s_panel3b_targets);
    let mut panel3b_rows = Vec::with_capacity(cold_curves.len());
    let num_lm = cfg.panel3b_lift_moduli.len();
    let mut lm_ns_curves = vec![0usize; num_lm];
    let mut lm_checks = vec![0usize; num_lm];
    let mut lm_off_curve = vec![0usize; num_lm];
    let mut lm_hom_mismatch = vec![0usize; num_lm];

    let mut total_valid_g_checks = 0usize;
    let mut total_valid_g_mismatches = 0usize;

    for (idx, inst) in cold_curves.iter().enumerate() {
        let nt = cfg.panel3b_targets_per_curve;
        let mut seen_k = std::collections::HashSet::with_capacity(nt * 2);
        let mut targets = Vec::with_capacity(nt);
        while targets.len() < nt {
            let k = rng_p3b_targets.next_range(1, inst.order);
            if !seen_k.insert(k) {
                continue;
            }
            let q_pt = inst.curve.scalar_mul(k, inst.g);
            targets.push((k, q_pt));
        }

        let (gx, gy) = match inst.g {
            Point::Affine { x, y } => (x, y),
            Point::Infinity => return Err("generator cannot be infinity".to_string()),
        };

        let mut ns_moduli = 0usize;
        let mut valid_g_moduli = 0usize;
        let mut curve_checks = 0usize;
        let mut curve_off_curve = 0usize;
        let mut curve_hom_mismatch = 0usize;
        let mut curve_valid_g_checks = 0usize;
        let mut curve_valid_g_mismatch = 0usize;

        for (mi_idx, &m) in cfg.panel3b_lift_moduli.iter().enumerate() {
            let red_curve = EcCurve {
                p: m,
                a: inst.curve.a % m,
                b: inst.curve.b % m,
            };
            if !red_curve.is_non_singular() {
                continue;
            }
            ns_moduli += 1;
            lm_ns_curves[mi_idx] += 1;

            let g_red = Point::Affine {
                x: gx % m,
                y: gy % m,
            };
            let g_valid = red_curve.is_on_curve(g_red);
            if g_valid {
                valid_g_moduli += 1;
            }

            for &(k, q_pt) in &targets {
                curve_checks += 1;
                lm_checks[mi_idx] += 1;
                let q_red = match q_pt {
                    Point::Infinity => Point::Infinity,
                    Point::Affine { x, y } => Point::Affine { x: x % m, y: y % m },
                };
                let on_c = red_curve.is_on_curve(q_red);
                if !on_c {
                    curve_off_curve += 1;
                    lm_off_curve[mi_idx] += 1;
                }
                if g_valid {
                    curve_valid_g_checks += 1;
                    total_valid_g_checks += 1;
                    let expected_red = red_curve.scalar_mul(k, g_red);
                    if !on_c || q_red != expected_red {
                        curve_hom_mismatch += 1;
                        lm_hom_mismatch[mi_idx] += 1;
                        curve_valid_g_mismatch += 1;
                        total_valid_g_mismatches += 1;
                    }
                } else {
                    // Generator lift itself fails curve equation mod m -> homomorphism fails
                    curve_hom_mismatch += 1;
                    lm_hom_mismatch[mi_idx] += 1;
                }
            }
        }

        let off_rate = (curve_off_curve as f64) / (curve_checks.max(1) as f64);
        let hom_rate = (curve_hom_mismatch as f64) / (curve_checks.max(1) as f64);
        let vg_rate = if curve_valid_g_checks > 0 {
            (curve_valid_g_mismatch as f64) / (curve_valid_g_checks as f64)
        } else {
            1.0
        };

        panel3b_rows.push(Panel3bRow {
            idx,
            bits: inst.bits,
            p: inst.curve.p,
            order: inst.order,
            nonsingular_moduli: ns_moduli,
            valid_g_moduli,
            total_checks: curve_checks,
            off_curve_count: curve_off_curve,
            hom_mismatch_count: curve_hom_mismatch,
            off_curve_rate: off_rate,
            hom_mismatch_rate: hom_rate,
            valid_g_checks: curve_valid_g_checks,
            valid_g_mismatch_count: curve_valid_g_mismatch,
            valid_g_mismatch_rate: vg_rate,
            crt_lift_solvable: curve_hom_mismatch == 0,
        });
    }

    let mut panel3b_moduli = Vec::with_capacity(num_lm);
    for (mi_idx, &m) in cfg.panel3b_lift_moduli.iter().enumerate() {
        let chk = lm_checks[mi_idx].max(1) as f64;
        panel3b_moduli.push(ModulusBreakdown3b {
            m,
            nonsingular_curves: lm_ns_curves[mi_idx],
            total_checks: lm_checks[mi_idx],
            off_curve_rate: (lm_off_curve[mi_idx] as f64) / chk,
            hom_mismatch_rate: (lm_hom_mismatch[mi_idx] as f64) / chk,
        });
    }

    let p3b_total_curves = panel3b_rows.len();
    let p3b_total_targets = p3b_total_curves * cfg.panel3b_targets_per_curve;
    let p3b_total_checks: usize = panel3b_rows.iter().map(|r| r.total_checks).sum();
    let p3b_curves_above_90pct_mismatch = panel3b_rows
        .iter()
        .filter(|r| r.hom_mismatch_rate > 0.90)
        .count();
    let p3b_crt_lift_solvable_curves = panel3b_rows
        .iter()
        .filter(|r| r.crt_lift_solvable)
        .count();
    let p3b_mean_off_curve_rate =
        panel3b_rows.iter().map(|r| r.off_curve_rate).sum::<f64>() / n_cold;
    let p3b_mean_hom_mismatch_rate =
        panel3b_rows.iter().map(|r| r.hom_mismatch_rate).sum::<f64>() / n_cold;
    let p3b_min_curve_mismatch_rate = panel3b_rows
        .iter()
        .map(|r| r.hom_mismatch_rate)
        .fold(1.0f64, f64::min);
    let p3b_valid_g_mismatch_rate = if total_valid_g_checks > 0 {
        (total_valid_g_mismatches as f64) / (total_valid_g_checks as f64)
    } else {
        1.0
    };

    // ------------------------------------------------------------------------
    // Panel 4: E2E Head-to-Head Native vs Exact RNS-Backed W = 16 Pollard Rho
    // ------------------------------------------------------------------------
    let mut rng_p4_targets = SplitMix64::new(cfg.s_panel4_rho_targets);
    let mut rng_p4_walks = SplitMix64::new(cfg.s_panel4_rho_walks);

    let mut panel4_rows = Vec::with_capacity(cold_curves.len());
    let mut all_native_steps = Vec::new();
    let mut all_rns_steps = Vec::new();
    let mut all_log2_n = Vec::new();
    let mut all_log2_native = Vec::new();
    let mut all_log2_rns = Vec::new();
    let mut all_s_rho = Vec::new();
    let mut p4_total_native_ns: u64 = 0;
    let mut p4_total_rns_ns: u64 = 0;
    let mut p4_total_rns_field_ops: u64 = 0;
    let mut p4_total_rns_steps_sum: u64 = 0;
    let mut p4_native_max_bytes = 0usize;
    let mut p4_rns_max_bytes = 0usize;

    for (idx, inst) in cold_curves.iter().enumerate() {
        let rns_ec = RnsEcCurve::new(&inst.curve, &cfg.panel2_rns_modulus_pool)?;
        let nt = cfg.panel4_rho_targets_per_curve;
        let mut nat_ok = 0usize;
        let mut rns_ok = 0usize;
        let mut parity_ok = 0usize;
        let mut nat_steps_acc = 0u64;
        let mut rns_steps_acc = 0u64;
        let mut nat_ns_acc = 0u64;
        let mut rns_ns_acc = 0u64;
        let mut rns_fops_acc = 0u64;
        let mut nat_bytes = 0usize;
        let mut rns_bytes = 0usize;

        for _ in 0..nt {
            let k_secret = rng_p4_targets.next_range(1, inst.order);
            let q_pt = inst.curve.scalar_mul(k_secret, inst.g);
            let walk_seed = rng_p4_walks.next_u64();

            let res_nat = pollard_rho_w16_native(
                &inst.curve,
                inst.g,
                q_pt,
                inst.order,
                cfg.panel4_rho_walk_width,
                walk_seed,
            )?;
            let res_rns = pollard_rho_w16_rns(
                &inst.curve,
                &rns_ec,
                inst.g,
                q_pt,
                inst.order,
                cfg.panel4_rho_walk_width,
                walk_seed,
            )?;

            if res_nat.verified && res_nat.k_rec == k_secret {
                nat_ok += 1;
            }
            if res_rns.verified && res_rns.k_rec == k_secret {
                rns_ok += 1;
            }
            if res_nat.steps == res_rns.steps {
                parity_ok += 1;
            }

            nat_steps_acc += res_nat.steps;
            rns_steps_acc += res_rns.steps;
            nat_ns_acc += res_nat.wall_ns;
            rns_ns_acc += res_rns.wall_ns;
            rns_fops_acc += res_rns.rns_field_ops;
            nat_bytes = nat_bytes.max(res_nat.peak_bytes);
            rns_bytes = rns_bytes.max(res_rns.peak_bytes);

            let sqrt_n = (inst.order as f64).sqrt();
            all_native_steps.push((res_nat.steps as f64) / sqrt_n);
            all_rns_steps.push((res_rns.steps as f64) / sqrt_n);
            all_s_rho.push((res_nat.steps as f64) / sqrt_n);
            all_log2_n.push((inst.order as f64).log2());
            all_log2_native.push((res_nat.steps.max(1) as f64).log2());
            all_log2_rns.push((res_rns.steps.max(1) as f64).log2());
        }

        p4_total_native_ns += nat_ns_acc;
        p4_total_rns_ns += rns_ns_acc;
        p4_total_rns_field_ops += rns_fops_acc;
        p4_total_rns_steps_sum += rns_steps_acc;
        p4_native_max_bytes = p4_native_max_bytes.max(nat_bytes);
        p4_rns_max_bytes = p4_rns_max_bytes.max(rns_bytes);

        let ntf = nt as f64;
        let mean_nat_us = (nat_ns_acc as f64) / (ntf * 1000.0);
        let mean_rns_us = (rns_ns_acc as f64) / (ntf * 1000.0);
        panel4_rows.push(Panel4CurveRow {
            idx,
            bits: inst.bits,
            p: inst.curve.p,
            order: inst.order,
            rns_channels: rns_ec.ctx.num_channels(),
            targets: nt,
            native_verified: nat_ok,
            rns_verified: rns_ok,
            exact_step_parity_count: parity_ok,
            mean_native_steps: (nat_steps_acc as f64) / ntf,
            mean_rns_steps: (rns_steps_acc as f64) / ntf,
            mean_native_wall_us: mean_nat_us,
            mean_rns_wall_us: mean_rns_us,
            wall_overhead_ratio: mean_rns_us / mean_nat_us.max(1e-9),
            mean_rns_field_ops_per_step: (rns_fops_acc as f64) / (rns_steps_acc.max(1) as f64),
            native_peak_bytes: nat_bytes,
            rns_peak_bytes: rns_bytes,
        });
    }

    let p4_total_targets: usize = panel4_rows.iter().map(|r| r.targets).sum();
    let p4_native_verified: usize = panel4_rows.iter().map(|r| r.native_verified).sum();
    let p4_rns_verified: usize = panel4_rows.iter().map(|r| r.rns_verified).sum();
    let p4_exact_step_parity: usize = panel4_rows.iter().map(|r| r.exact_step_parity_count).sum();
    let total_nat_steps_f: f64 = panel4_rows
        .iter()
        .map(|r| r.mean_native_steps * (r.targets as f64))
        .sum();
    let total_rns_steps_f: f64 = panel4_rows
        .iter()
        .map(|r| r.mean_rns_steps * (r.targets as f64))
        .sum();
    let p4_step_ratio = total_rns_steps_f / total_nat_steps_f.max(1.0);
    let p4_welch_z = welch_z(&all_rns_steps, &all_native_steps);
    let p4_native_ols = ols_fit(&all_log2_n, &all_log2_native);
    let p4_rns_ols = ols_fit(&all_log2_n, &all_log2_rns);
    let p4_mean_s_rho = all_s_rho.iter().sum::<f64>() / (all_s_rho.len() as f64);
    let p4_total_native_wall_ms = (p4_total_native_ns as f64) / 1_000_000.0;
    let p4_total_rns_wall_ms = (p4_total_rns_ns as f64) / 1_000_000.0;
    let p4_wall_overhead_ratio = p4_total_rns_wall_ms / p4_total_native_wall_ms.max(1e-9);
    let p4_mean_rns_field_ops_per_step =
        (p4_total_rns_field_ops as f64) / (p4_total_rns_steps_sum.max(1) as f64);

    Ok(FullExperimentResults {
        study_id: cfg.study_id.clone(),
        panel1_rows,
        p1_total,
        p1_ph_verified,
        p1_rho_verified,
        p1_ph_ols,
        p1_rho_ols,
        p1_mean_speedup,
        p1_speedup_20b,
        panel2_rows,
        p2_total_primes,
        p2_total_field_pairs,
        p2_field_add_exact,
        p2_field_sub_exact,
        p2_field_mul_exact,
        p2_total_ec_ops,
        p2_ec_ops_exact,
        panel3a_rows,
        panel3a_moduli,
        p3a_total_curves,
        p3a_total_pairs,
        p3a_coprime_pairs,
        p3a_bijection_verified,
        p3a_nontrivial_crt_quotients,
        p3a_pohlig_hellman_splits,
        p3a_total_targets,
        p3a_leaking_curves,
        p3a_mean_auc_x,
        p3a_mean_auc_y,
        p3a_mean_mi_bc_x,
        p3a_mean_mi_bc_y,
        p3a_max_abs_z_pooled,
        p3a_max_abs_z_curve_pooled,
        panel3b_rows,
        panel3b_moduli,
        p3b_total_curves,
        p3b_total_targets,
        p3b_total_checks,
        p3b_curves_above_90pct_mismatch,
        p3b_crt_lift_solvable_curves,
        p3b_mean_off_curve_rate,
        p3b_mean_hom_mismatch_rate,
        p3b_min_curve_mismatch_rate,
        p3b_valid_g_mismatch_rate,
        panel4_rows,
        p4_total_targets,
        p4_native_verified,
        p4_rns_verified,
        p4_exact_step_parity,
        p4_step_ratio,
        p4_welch_z,
        p4_native_ols,
        p4_rns_ols,
        p4_mean_s_rho,
        p4_native_max_bytes,
        p4_rns_max_bytes,
        p4_total_native_wall_ms,
        p4_total_rns_wall_ms,
        p4_wall_overhead_ratio,
        p4_mean_rns_field_ops_per_step,
        p4_cold_sub_rho_solves: 0,
        wall_s: t_start.elapsed().as_secs_f64(),
    })
}

// ============================================================================
// Zero-Dependency JSON Serialization
// ============================================================================

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}}}",
        f.slope, f.intercept, f.r2, f.ci_low, f.ci_high
    )
}

pub fn results_to_json(r: &FullExperimentResults) -> String {
    let mut s = String::with_capacity(32768);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{}\",\n", r.study_id));
    s.push_str(&format!("  \"wall_s\": {:.6},\n", r.wall_s));

    // Panel 1 summary
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", r.p1_total));
    s.push_str(&format!("    \"ph_verified\": {},\n", r.p1_ph_verified));
    s.push_str(&format!("    \"rho_verified\": {},\n", r.p1_rho_verified));
    s.push_str(&format!("    \"ph_ols_ops\": {},\n", fmt_ols(&r.p1_ph_ols)));
    s.push_str(&format!("    \"rho_ols_steps\": {},\n", fmt_ols(&r.p1_rho_ols)));
    s.push_str(&format!("    \"mean_speedup_steps\": {:.6},\n", r.p1_mean_speedup));
    s.push_str(&format!("    \"speedup_20b_steps\": {:.6}\n", r.p1_speedup_20b));
    s.push_str("  },\n");

    // Panel 1 rows
    s.push_str("  \"panel1_rows\": [\n");
    for (i, row) in r.panel1_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel1_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"q_max\": {}, \"distinct_prime_factors\": {}, \"ph_verified\": {}, \"rho_verified\": {}, \"ph_ec_ops\": {}, \"rho_steps\": {}, \"speedup_steps\": {:.4}, \"ph_wall_us\": {:.3}, \"rho_wall_us\": {:.3}}}{}\n",
            row.idx, row.bits, row.p, row.order, row.q_max, row.distinct_prime_factors,
            row.ph_verified, row.rho_verified, row.ph_ec_ops, row.rho_steps,
            row.speedup_steps, row.ph_wall_us, row.rho_wall_us, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 summary
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_primes\": {},\n", r.p2_total_primes));
    s.push_str(&format!("    \"total_field_pairs\": {},\n", r.p2_total_field_pairs));
    s.push_str(&format!("    \"field_add_exact\": {},\n", r.p2_field_add_exact));
    s.push_str(&format!("    \"field_sub_exact\": {},\n", r.p2_field_sub_exact));
    s.push_str(&format!("    \"field_mul_exact\": {},\n", r.p2_field_mul_exact));
    s.push_str(&format!("    \"total_ec_ops\": {},\n", r.p2_total_ec_ops));
    s.push_str(&format!("    \"ec_ops_exact\": {}\n", r.p2_ec_ops_exact));
    s.push_str("  },\n");

    // Panel 2 rows
    s.push_str("  \"panel2_rows\": [\n");
    for (i, row) in r.panel2_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel2_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"rns_channels\": {}, \"dynamic_range_gt_2p2\": {}, \"field_pairs_tested\": {}, \"field_add_exact\": {}, \"field_sub_exact\": {}, \"field_mul_exact\": {}, \"ec_ops_tested\": {}, \"ec_ops_exact\": {}}}{}\n",
            row.idx, row.bits, row.p, row.rns_channels, row.dynamic_range_gt_2p2,
            row.field_pairs_tested, row.field_add_exact, row.field_sub_exact,
            row.field_mul_exact, row.ec_ops_tested, row.ec_ops_exact, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3A summary
    s.push_str("  \"panel3a_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", r.p3a_total_curves));
    s.push_str(&format!("    \"total_order_pairs\": {},\n", r.p3a_total_pairs));
    s.push_str(&format!("    \"coprime_pairs\": {},\n", r.p3a_coprime_pairs));
    s.push_str(&format!("    \"bijection_verified_pairs\": {},\n", r.p3a_bijection_verified));
    s.push_str(&format!("    \"nontrivial_crt_quotients\": {},\n", r.p3a_nontrivial_crt_quotients));
    s.push_str(&format!("    \"pohlig_hellman_splits\": {},\n", r.p3a_pohlig_hellman_splits));
    s.push_str(&format!("    \"total_targets\": {},\n", r.p3a_total_targets));
    s.push_str(&format!("    \"leaking_curves\": {},\n", r.p3a_leaking_curves));
    s.push_str(&format!("    \"mean_roc_auc_x\": {:.6},\n", r.p3a_mean_auc_x));
    s.push_str(&format!("    \"mean_roc_auc_y\": {:.6},\n", r.p3a_mean_auc_y));
    s.push_str(&format!("    \"mean_mi_bc_x\": {:.6},\n", r.p3a_mean_mi_bc_x));
    s.push_str(&format!("    \"mean_mi_bc_y\": {:.6},\n", r.p3a_mean_mi_bc_y));
    s.push_str(&format!("    \"max_abs_z_pooled\": {:.6},\n", r.p3a_max_abs_z_pooled));
    s.push_str(&format!("    \"max_abs_z_curve_pooled\": {:.6}\n", r.p3a_max_abs_z_curve_pooled));
    s.push_str("  },\n");

    s.push_str("  \"panel3a_moduli\": [\n");
    for (i, row) in r.panel3a_moduli.iter().enumerate() {
        let comma = if i + 1 < r.panel3a_moduli.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"m\": {}, \"expected_match\": {:.6}, \"observed_match_x\": {:.6}, \"observed_match_y\": {:.6}, \"mean_mi_bc_x\": {:.6}, \"mean_mi_bc_y\": {:.6}, \"mean_auc_x\": {:.6}, \"mean_auc_y\": {:.6}, \"pooled_z_match_x\": {:.6}, \"pooled_z_auc_x\": {:.6}}}{}\n",
            row.m, row.expected_match, row.observed_match_x, row.observed_match_y,
            row.mean_mi_bc_x, row.mean_mi_bc_y, row.mean_auc_x, row.mean_auc_y,
            row.pooled_z_match_x, row.pooled_z_auc_x, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3a_rows\": [\n");
    for (i, row) in r.panel3a_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel3a_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"coprime_count\": {}, \"bijection_verified_count\": {}, \"mean_roc_auc_x\": {:.6}, \"mean_roc_auc_y\": {:.6}, \"mean_mi_bc_x\": {:.6}, \"mean_mi_bc_y\": {:.6}, \"max_abs_z_curve\": {:.6}, \"pooled_z_auc_x\": {:.6}, \"pooled_z_auc_y\": {:.6}, \"leaking\": {}}}{}\n",
            row.idx, row.bits, row.p, row.order, row.coprime_count, row.bijection_verified_count,
            row.mean_roc_auc_x, row.mean_roc_auc_y, row.mean_mi_bc_x, row.mean_mi_bc_y,
            row.max_abs_z_curve, row.pooled_z_auc_x, row.pooled_z_auc_y, row.leaking, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3B summary
    s.push_str("  \"panel3b_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", r.p3b_total_curves));
    s.push_str(&format!("    \"total_targets\": {},\n", r.p3b_total_targets));
    s.push_str(&format!("    \"total_checks\": {},\n", r.p3b_total_checks));
    s.push_str(&format!("    \"curves_above_90pct_mismatch\": {},\n", r.p3b_curves_above_90pct_mismatch));
    s.push_str(&format!("    \"crt_lift_solvable_curves\": {},\n", r.p3b_crt_lift_solvable_curves));
    s.push_str(&format!("    \"mean_off_curve_rate\": {:.6},\n", r.p3b_mean_off_curve_rate));
    s.push_str(&format!("    \"mean_hom_mismatch_rate\": {:.6},\n", r.p3b_mean_hom_mismatch_rate));
    s.push_str(&format!("    \"min_curve_mismatch_rate\": {:.6},\n", r.p3b_min_curve_mismatch_rate));
    s.push_str(&format!("    \"valid_g_mismatch_rate\": {:.6}\n", r.p3b_valid_g_mismatch_rate));
    s.push_str("  },\n");

    s.push_str("  \"panel3b_moduli\": [\n");
    for (i, row) in r.panel3b_moduli.iter().enumerate() {
        let comma = if i + 1 < r.panel3b_moduli.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"m\": {}, \"nonsingular_curves\": {}, \"total_checks\": {}, \"off_curve_rate\": {:.6}, \"hom_mismatch_rate\": {:.6}}}{}\n",
            row.m, row.nonsingular_curves, row.total_checks, row.off_curve_rate, row.hom_mismatch_rate, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3b_rows\": [\n");
    for (i, row) in r.panel3b_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel3b_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"nonsingular_moduli\": {}, \"valid_g_moduli\": {}, \"total_checks\": {}, \"off_curve_rate\": {:.6}, \"hom_mismatch_rate\": {:.6}, \"valid_g_mismatch_rate\": {:.6}, \"crt_lift_solvable\": {}}}{}\n",
            row.idx, row.bits, row.p, row.order, row.nonsingular_moduli, row.valid_g_moduli,
            row.total_checks, row.off_curve_rate, row.hom_mismatch_rate, row.valid_g_mismatch_rate,
            row.crt_lift_solvable, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 4 summary
    s.push_str("  \"panel4_summary\": {\n");
    s.push_str(&format!("    \"total_targets\": {},\n", r.p4_total_targets));
    s.push_str(&format!("    \"native_verified\": {},\n", r.p4_native_verified));
    s.push_str(&format!("    \"rns_verified\": {},\n", r.p4_rns_verified));
    s.push_str(&format!("    \"exact_step_parity\": {},\n", r.p4_exact_step_parity));
    s.push_str(&format!("    \"step_ratio\": {:.6},\n", r.p4_step_ratio));
    s.push_str(&format!("    \"welch_z\": {:.6},\n", r.p4_welch_z));
    s.push_str(&format!("    \"native_ols_steps\": {},\n", fmt_ols(&r.p4_native_ols)));
    s.push_str(&format!("    \"rns_ols_steps\": {},\n", fmt_ols(&r.p4_rns_ols)));
    s.push_str(&format!("    \"mean_s_rho\": {:.6},\n", r.p4_mean_s_rho));
    s.push_str(&format!("    \"native_max_bytes\": {},\n", r.p4_native_max_bytes));
    s.push_str(&format!("    \"rns_max_bytes\": {},\n", r.p4_rns_max_bytes));
    s.push_str(&format!("    \"total_native_wall_ms\": {:.4},\n", r.p4_total_native_wall_ms));
    s.push_str(&format!("    \"total_rns_wall_ms\": {:.4},\n", r.p4_total_rns_wall_ms));
    s.push_str(&format!("    \"wall_overhead_ratio\": {:.6},\n", r.p4_wall_overhead_ratio));
    s.push_str(&format!("    \"mean_rns_field_ops_per_step\": {:.4},\n", r.p4_mean_rns_field_ops_per_step));
    s.push_str(&format!("    \"cold_sub_rho_solves\": {}\n", r.p4_cold_sub_rho_solves));
    s.push_str("  },\n");

    s.push_str("  \"panel4_rows\": [\n");
    for (i, row) in r.panel4_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel4_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"rns_channels\": {}, \"targets\": {}, \"native_verified\": {}, \"rns_verified\": {}, \"exact_step_parity_count\": {}, \"mean_native_steps\": {:.4}, \"mean_rns_steps\": {:.4}, \"mean_native_wall_us\": {:.3}, \"mean_rns_wall_us\": {:.3}, \"wall_overhead_ratio\": {:.4}, \"mean_rns_field_ops_per_step\": {:.4}, \"native_peak_bytes\": {}, \"rns_peak_bytes\": {}}}{}\n",
            row.idx, row.bits, row.p, row.order, row.rns_channels, row.targets,
            row.native_verified, row.rns_verified, row.exact_step_parity_count,
            row.mean_native_steps, row.mean_rns_steps, row.mean_native_wall_us,
            row.mean_rns_wall_us, row.wall_overhead_ratio, row.mean_rns_field_ops_per_step,
            row.native_peak_bytes, row.rns_peak_bytes, comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_garner_crt_roundtrip() {
        let moduli = [3u64, 5, 7, 11, 13];
        let prod: u64 = moduli.iter().product();
        for x in [0u64, 1, 42, 999, 12345, prod - 1] {
            let cong: Vec<(u64, u64)> = moduli.iter().map(|&m| (x % m, m)).collect();
            let rec = garner_crt_reconstruct(&cong).expect("Garner CRT");
            assert_eq!(rec, x);
        }
    }

    #[test]
    fn test_rns_field_and_curve_parity() {
        let mut rng = SplitMix64::new(1234567);
        let inst = generate_cold_prime_curve(&mut rng, 14);
        assert_eq!(inst.curve.exact_order_legendre(), inst.order);

        let pool = [251, 257, 263, 269, 271, 277, 281, 283];
        let rns_ec = RnsEcCurve::new(&inst.curve, &pool).expect("RNS ctx");
        assert!(
            rns_ec.ctx.dynamic_range
                > 2u128 * (inst.curve.p as u128) * (inst.curve.p as u128)
        );
        for _ in 0..200 {
            let a = rng.next_range(0, inst.curve.p);
            let b = rng.next_range(0, inst.curve.p);
            let ra = rns_ec.ctx.encode(a);
            let rb = rns_ec.ctx.encode(b);
            assert_eq!(
                rns_ec.ctx.decode_mod_p(&rns_ec.ctx.add(&ra, &rb)),
                mod_add(a, b, inst.curve.p)
            );
            assert_eq!(
                rns_ec.ctx.decode_mod_p(&rns_ec.ctx.sub(&ra, &rb)),
                mod_sub(a, b, inst.curve.p)
            );
            assert_eq!(
                rns_ec.ctx.decode_mod_p(&rns_ec.ctx.mul(&ra, &rb)),
                mod_mul(a, b, inst.curve.p)
            );
            if a != 0 {
                let rinv = rns_ec.ctx.inv(&ra).expect("non-zero inv");
                assert_eq!(
                    rns_ec.ctx.decode_mod_p(&rinv),
                    mod_inv(a, inst.curve.p).unwrap()
                );
            }
        }
        let g_rns = rns_ec.encode_point(inst.g);
        for k in [1u64, 2, 7, 19, 101, inst.order - 1] {
            assert_eq!(
                rns_ec.decode_point(rns_ec.scalar_mul(k, g_rns)),
                inst.curve.scalar_mul(k, inst.g)
            );
        }
        assert_eq!(
            rns_ec.decode_point(rns_ec.scalar_mul(inst.order, g_rns)),
            Point::Infinity
        );
    }

    #[test]
    fn test_pohlig_hellman_garner_exact() {
        let mut rng = SplitMix64::new(777777);
        let inst = generate_smooth_curve(&mut rng, 14, 37, 3);
        let k = rng.next_range(1, inst.order);
        let q_pt = inst.curve.scalar_mul(k, inst.g);
        let (k_rec, ops) =
            pohlig_hellman_garner_solve(&inst.curve, inst.g, q_pt, inst.order, &inst.factors)
                .expect("PH solve");
        assert_eq!(k_rec, k);
        assert!(ops > 0);
        assert_eq!(inst.curve.scalar_mul(k_rec, inst.g), q_pt);
    }

    #[test]
    fn test_pollard_rho_native_vs_rns_exact_step_parity() {
        let mut rng = SplitMix64::new(987654);
        let inst = generate_cold_prime_curve(&mut rng, 13);
        let pool = [251, 257, 263, 269, 271, 277, 281, 283];
        let rns_ec = RnsEcCurve::new(&inst.curve, &pool).expect("RNS ctx");
        let k = rng.next_range(1, inst.order);
        let q_pt = inst.curve.scalar_mul(k, inst.g);
        let walk_seed = 42424242u64;

        let nat = pollard_rho_w16_native(&inst.curve, inst.g, q_pt, inst.order, 16, walk_seed)
            .expect("native rho");
        let rns =
            pollard_rho_w16_rns(&inst.curve, &rns_ec, inst.g, q_pt, inst.order, 16, walk_seed)
                .expect("rns rho");
        assert!(nat.verified && rns.verified);
        assert_eq!(nat.k_rec, k);
        assert_eq!(rns.k_rec, k);
        assert_eq!(nat.steps, rns.steps);
        assert!(nat.peak_bytes < 1024);
        assert!(rns.peak_bytes < 1024);
    }

    #[test]
    fn test_prime_order_indivisibility() {
        let mut rng = SplitMix64::new(555111);
        let inst = generate_cold_prime_curve(&mut rng, 12);
        for q in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47] {
            assert_eq!(gcd(inst.order, q), 1);
            let q_inv = mod_inv(q, inst.order).unwrap();
            let pt = inst.curve.scalar_mul(77, inst.g);
            assert_eq!(
                inst.curve
                    .scalar_mul(q, inst.curve.scalar_mul(q_inv, pt)),
                pt
            );
        }
    }

    #[test]
    fn test_naive_ring_lift_breakdown() {
        let mut rng = SplitMix64::new(314159);
        let inst = generate_cold_prime_curve(&mut rng, 13);
        let mut checks = 0usize;
        let mut mismatches = 0usize;
        let (gx, gy) = match inst.g {
            Point::Affine { x, y } => (x, y),
            Point::Infinity => unreachable!(),
        };
        for m in [5u64, 7, 11, 13, 17] {
            let red = EcCurve {
                p: m,
                a: inst.curve.a % m,
                b: inst.curve.b % m,
            };
            if !red.is_non_singular() {
                continue;
            }
            let g_red = Point::Affine { x: gx % m, y: gy % m };
            let g_ok = red.is_on_curve(g_red);
            for _ in 0..100 {
                let k = rng.next_range(1, inst.order);
                let q = inst.curve.scalar_mul(k, inst.g);
                let q_red = match q {
                    Point::Infinity => Point::Infinity,
                    Point::Affine { x, y } => Point::Affine { x: x % m, y: y % m },
                };
                checks += 1;
                if !g_ok || !red.is_on_curve(q_red) || q_red != red.scalar_mul(k, g_red) {
                    mismatches += 1;
                }
            }
        }
        assert!(checks > 0);
        assert!((mismatches as f64) / (checks as f64) > 0.90);
    }
}
