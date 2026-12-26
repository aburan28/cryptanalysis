#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (SplitMix64) & Minimal Zero-Dep Seed Parsing
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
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

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.next_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub panel1_prime_gen: u64,
    pub panel1_data_rng: u64,
    pub panel1_ml_rng: u64,
    pub panel2_parity_gen: u64,
    pub panel2_data_rng: u64,
    pub panel2_ml_rng: u64,
    pub panel3a_curve_gen: u64,
    pub panel3a_perm_null: u64,
    pub panel3b_curve_gen: u64,
    pub panel3b_data_rng: u64,
    pub panel3b_ml_rng: u64,
    pub panel3b_halving_rng: u64,
    pub panel4_rho_targets: u64,
    pub panel4_rho_rng: u64,
    pub panel1_prime_bits: Vec<u32>,
    pub panel2_parity_dims: Vec<usize>,
    pub panel3a_target_primes: Vec<u64>,
    pub panel3b_curve_bits: Vec<u32>,
    pub train_size: usize,
    pub test_size: usize,
    pub n8_train_size: usize,
    pub n8_test_size: usize,
    pub perm_null_trials: usize,
    pub disk_radius: f64,
    pub halfspace_thresh: f64,
    pub mlp_hidden: usize,
    pub mlp_epochs: usize,
    pub mlp_lr: f64,
    pub mlp_momentum: f64,
    pub mlp_l2: f64,
    pub mlp_batch_size: usize,
    pub rbf_gamma_coord: f64,
    pub rbf_lambda: f64,
    pub knn_k: usize,
    pub bit_feature_scale: f64,
    pub halving_beam_candidates: usize,
    pub targets_per_curve: usize,
    pub rho_walk_width: usize,
}

fn find_json_u64(text: &str, key: &str) -> Result<u64, String> {
    let pat = format!("\"{key}\"");
    let idx = text
        .find(&pat)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[idx + pat.len()..];
    let colon = rest.find(':').ok_or_else(|| format!("missing ':' for {key}"))?;
    let val = rest[colon + 1..].trim_start();
    let end = val
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(val.len());
    val[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn find_json_f64(text: &str, key: &str) -> Result<f64, String> {
    let pat = format!("\"{key}\"");
    let idx = text
        .find(&pat)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[idx + pat.len()..];
    let colon = rest.find(':').ok_or_else(|| format!("missing ':' for {key}"))?;
    let val = rest[colon + 1..].trim_start();
    let end = val
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(val.len());
    val[..end]
        .parse::<f64>()
        .map_err(|e| format!("bad f64 for {key}: {e}"))
}

fn find_json_string(text: &str, key: &str) -> Result<String, String> {
    let pat = format!("\"{key}\"");
    let idx = text
        .find(&pat)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[idx + pat.len()..];
    let colon = rest.find(':').ok_or_else(|| format!("missing ':' for {key}"))?;
    let val = rest[colon + 1..].trim_start();
    if !val.starts_with('"') {
        return Err(format!("expected string for {key}"));
    }
    let inner = &val[1..];
    let end = inner.find('"').ok_or_else(|| format!("unterminated string {key}"))?;
    Ok(inner[..end].to_string())
}

fn find_json_u64_array(text: &str, key: &str) -> Result<Vec<u64>, String> {
    let pat = format!("\"{key}\"");
    let idx = text
        .find(&pat)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[idx + pat.len()..];
    let lb = rest.find('[').ok_or_else(|| format!("missing '[' for {key}"))?;
    let rb = rest[lb..].find(']').ok_or_else(|| format!("missing ']' for {key}"))?;
    let body = &rest[lb + 1..lb + rb];
    let mut out = Vec::new();
    for tok in body.split(',') {
        let s = tok.trim();
        if !s.is_empty() {
            out.push(s.parse::<u64>().map_err(|e| format!("bad array item in {key}: {e}"))?);
        }
    }
    Ok(out)
}

impl SeedConfig {
    pub fn from_json_str(text: &str) -> Result<Self, String> {
        Ok(Self {
            study_id: find_json_string(text, "study_id")?,
            master_seed: find_json_u64(text, "master_seed")?,
            panel1_prime_gen: find_json_u64(text, "panel1_prime_gen")?,
            panel1_data_rng: find_json_u64(text, "panel1_data_rng")?,
            panel1_ml_rng: find_json_u64(text, "panel1_ml_rng")?,
            panel2_parity_gen: find_json_u64(text, "panel2_parity_gen")?,
            panel2_data_rng: find_json_u64(text, "panel2_data_rng")?,
            panel2_ml_rng: find_json_u64(text, "panel2_ml_rng")?,
            panel3a_curve_gen: find_json_u64(text, "panel3a_curve_gen")?,
            panel3a_perm_null: find_json_u64(text, "panel3a_perm_null")?,
            panel3b_curve_gen: find_json_u64(text, "panel3b_curve_gen")?,
            panel3b_data_rng: find_json_u64(text, "panel3b_data_rng")?,
            panel3b_ml_rng: find_json_u64(text, "panel3b_ml_rng")?,
            panel3b_halving_rng: find_json_u64(text, "panel3b_halving_rng")?,
            panel4_rho_targets: find_json_u64(text, "panel4_rho_targets")?,
            panel4_rho_rng: find_json_u64(text, "panel4_rho_rng")?,
            panel1_prime_bits: find_json_u64_array(text, "panel1_prime_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            panel2_parity_dims: find_json_u64_array(text, "panel2_parity_dims")?
                .into_iter()
                .map(|v| v as usize)
                .collect(),
            panel3a_target_primes: find_json_u64_array(text, "panel3a_target_primes")?,
            panel3b_curve_bits: find_json_u64_array(text, "panel3b_curve_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            train_size: find_json_u64(text, "train_size")? as usize,
            test_size: find_json_u64(text, "test_size")? as usize,
            n8_train_size: find_json_u64(text, "n8_train_size")? as usize,
            n8_test_size: find_json_u64(text, "n8_test_size")? as usize,
            perm_null_trials: find_json_u64(text, "perm_null_trials")? as usize,
            disk_radius: find_json_f64(text, "disk_radius")?,
            halfspace_thresh: find_json_f64(text, "halfspace_thresh")?,
            mlp_hidden: find_json_u64(text, "mlp_hidden")? as usize,
            mlp_epochs: find_json_u64(text, "mlp_epochs")? as usize,
            mlp_lr: find_json_f64(text, "mlp_lr")?,
            mlp_momentum: find_json_f64(text, "mlp_momentum")?,
            mlp_l2: find_json_f64(text, "mlp_l2")?,
            mlp_batch_size: find_json_u64(text, "mlp_batch_size")? as usize,
            rbf_gamma_coord: find_json_f64(text, "rbf_gamma_coord")?,
            rbf_lambda: find_json_f64(text, "rbf_lambda")?,
            knn_k: find_json_u64(text, "knn_k")? as usize,
            bit_feature_scale: find_json_f64(text, "bit_feature_scale")?,
            halving_beam_candidates: find_json_u64(text, "halving_beam_candidates")? as usize,
            targets_per_curve: find_json_u64(text, "targets_per_curve")? as usize,
            rho_walk_width: find_json_u64(text, "rho_walk_width")? as usize,
        })
    }
}

// ============================================================================
// 2. Modular Arithmetic, Primality, & Short Weierstrass E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { m - (b - a) }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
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
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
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
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub bits: u32,
    pub gen: EcPoint,
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add_counted(&self, p1: EcPoint, p2: EcPoint, ops: &mut OpCounter) -> EcPoint {
        let p = self.p;
        match (p1, p2) {
            (EcPoint::Infinity, q) | (q, EcPoint::Infinity) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Infinity;
                    }
                    // Point doubling
                    ops.fmul += 2; // x1^2, 3*x1^2 (counting x1^2 and lam*...)
                    let x1_sq = mod_mul(x1, x1, p);
                    let num = mod_add(mod_add(x1_sq, mod_add(x1_sq, x1_sq, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    ops.finv += 1;
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return EcPoint::Infinity,
                    };
                    let lam = mod_mul(num, inv, p);
                    let lam2 = mod_mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x1, p);
                    let dx = mod_sub(x1, x3, p);
                    let y3 = mod_sub(mod_mul(lam, dx, p), y1, p);
                    ops.fmul += 2; // lam^2, lam*dx
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    ops.finv += 1;
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return EcPoint::Infinity,
                    };
                    let lam = mod_mul(num, inv, p);
                    let lam2 = mod_mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let dx = mod_sub(x1, x3, p);
                    let y3 = mod_sub(mod_mul(lam, dx, p), y1, p);
                    ops.fmul += 3; // lam, lam^2, lam*dx
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul_counted(&self, mut k: u64, mut base: EcPoint, ops: &mut OpCounter) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, ops);
            }
            base = self.add_counted(base, base, ops);
            k >>= 1;
        }
        acc
    }

    pub fn mul(&self, k: u64, base: EcPoint) -> EcPoint {
        let mut dummy = OpCounter::default();
        self.mul_counted(k, base, &mut dummy)
    }
}

fn count_curve_order_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 1; // point at infinity
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
        sum += 1 + legendre_symbol(rhs, p);
    }
    sum as u64
}

fn sample_random_point(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> EcPoint {
    loop {
        let x = rng.next_range(p);
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
        if let Some(y) = mod_sqrt(rhs, p) {
            let y_use = if (rng.next_u64() & 1) == 0 || y == 0 {
                y
            } else {
                p - y
            };
            return EcPoint::Affine(x, y_use);
        }
    }
}

fn count_curve_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<u64> {
    if p <= 2000 {
        return Some(count_curve_order_legendre(p, a, b));
    }
    let tmp = CurveFp {
        p,
        a,
        b,
        order: 0,
        bits: 64 - p.leading_zeros(),
        gen: EcPoint::Infinity,
    };
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;

    // Intersect candidate orders across 3 random points
    let mut candidates: Option<Vec<u64>> = None;
    for _ in 0..3 {
        let pt = sample_random_point(p, a, b, rng);
        let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = EcPoint::Infinity;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = tmp.add(cur, pt);
        }
        let step = cur; // +[m]P so g = [lo + i*m]P
        let mut g = tmp.mul(lo, pt);
        let mut found = Vec::new();
        let max_i = (hi - lo) / m + 2;
        for i in 0..=max_i {
            if let Some(&j) = baby.get(&g) {
                if lo + i * m >= j {
                    let ord = lo + i * m - j;
                    if ord >= lo && ord <= hi && tmp.mul(ord, pt) == EcPoint::Infinity {
                        found.push(ord);
                    }
                }
            }
            let neg_g = tmp.neg(g);
            if let Some(&j) = baby.get(&neg_g) {
                let ord = lo + i * m + j;
                if ord >= lo && ord <= hi && tmp.mul(ord, pt) == EcPoint::Infinity {
                    found.push(ord);
                }
            }
            g = tmp.add(g, step);
        }
        found.sort_unstable();
        found.dedup();
        candidates = match candidates {
            None => Some(found),
            Some(prev) => {
                let set: HashSet<u64> = found.into_iter().collect();
                Some(prev.into_iter().filter(|x| set.contains(x)).collect())
            }
        };
        if let Some(ref c) = candidates {
            if c.len() == 1 {
                return Some(c[0]);
            }
            if c.is_empty() {
                return None;
            }
        }
    }
    let c = candidates?;
    if c.len() == 1 {
        Some(c[0])
    } else {
        None
    }
}

pub fn sample_prime_in_bits(bits: u32, min_ratio: f64, rng: &mut SplitMix64) -> u64 {
    let hi = (1u64 << bits) - 1;
    let lo = ((1u64 << bits) as f64 * min_ratio).ceil() as u64;
    loop {
        let cand = lo + rng.next_range(hi - lo + 1);
        let cand = cand | 1;
        if cand <= hi && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn sample_cold_curve_for_prime(p: u64, rng: &mut SplitMix64) -> CurveFp {
    let bits = 64 - p.leading_zeros();
    loop {
        let a = 1 + rng.next_range(p - 1);
        let b = 1 + rng.next_range(p - 1);
        // Non-singular & j != 0, 1728 (since a != 0 and b != 0)
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        if disc == 0 {
            continue;
        }
        if let Some(order) = count_curve_order_bsgs(p, a, b, rng) {
            if order != p && is_prime_u64(order) {
                let gen = sample_random_point(p, a, b, rng);
                let curve = CurveFp {
                    p,
                    a,
                    b,
                    order,
                    bits,
                    gen,
                };
                if gen != EcPoint::Infinity
                    && curve.is_on_curve(gen)
                    && curve.mul(order, gen) == EcPoint::Infinity
                {
                    return curve;
                }
            }
        }
    }
}

pub fn sample_cold_curve_bits(bits: u32, min_ratio: f64, rng: &mut SplitMix64) -> CurveFp {
    let min_ord = ((1u64 << bits) as f64 * min_ratio).ceil() as u64;
    loop {
        let p = sample_prime_in_bits(bits, min_ratio, rng);
        for _ in 0..40 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if let Some(order) = count_curve_order_bsgs(p, a, b, rng) {
                if order != p && order >= min_ord && is_prime_u64(order) {
                    let gen = sample_random_point(p, a, b, rng);
                    let curve = CurveFp {
                        p,
                        a,
                        b,
                        order,
                        bits,
                        gen,
                    };
                    if gen != EcPoint::Infinity
                        && curve.is_on_curve(gen)
                        && curve.mul(order, gen) == EcPoint::Infinity
                    {
                        return curve;
                    }
                }
            }
        }
    }
}

// ============================================================================
// 3. Zero-Dep ML Engine: 2-Layer MLP, Exact Cholesky RBF Ridge, & k-NN
// ============================================================================

pub fn build_coord_features(x: u64, y: u64, p: u64, bits: u32, bit_scale: f64) -> [f64; 6] {
    let pf = p as f64;
    let u1 = 2.0 * (x as f64 / pf) - 1.0;
    let u2 = 2.0 * (y as f64 / pf) - 1.0;
    // Normalize the 4-bit block so binary bits inform MLP/RBF without fragmenting k-NN geometry
    let bs = 0.25 * bit_scale;
    let b0 = if (x & 1) == 1 { bs } else { -bs };
    let b1 = if ((x >> 1) & 1) == 1 { bs } else { -bs };
    let hi1 = if ((x >> (bits.saturating_sub(2))) & 1) == 1 {
        bs
    } else {
        -bs
    };
    let hi0 = if ((x >> (bits.saturating_sub(1))) & 1) == 1 {
        bs
    } else {
        -bs
    };
    [u1, u2, b0, b1, hi1, hi0]
}

#[derive(Clone, Debug)]
pub struct Mlp2Layer {
    pub d_in: usize,
    pub hidden: usize,
    pub w1: Vec<f64>, // hidden * d_in
    pub b1: Vec<f64>, // hidden
    pub w2: Vec<f64>, // hidden
    pub b2: f64,
}

impl Mlp2Layer {
    /// Full-batch Statistical-Query (SQ) SGD with momentum: each step evaluates the exact
    /// unnormalized empirical expectation (1/N) sum_i grad_i over the training distribution
    /// (without adaptive 1/|g| noise amplification).
    #[allow(clippy::too_many_arguments)]
    pub fn train(
        xs: &[Vec<f64>],
        ys: &[u8],
        hidden: usize,
        epochs: usize,
        lr: f64,
        momentum: f64,
        l2: f64,
        _batch_size: usize,
        rng: &mut SplitMix64,
    ) -> Self {
        let n = xs.len();
        let d_in = xs[0].len();
        let scale1 = (1.0 / (d_in as f64)).sqrt();
        let scale2 = (1.0 / (hidden as f64)).sqrt();

        let mut w1 = vec![0.0; hidden * d_in];
        for v in &mut w1 {
            *v = (rng.next_f64() * 2.0 - 1.0) * scale1;
        }
        let mut b1 = vec![0.0; hidden];
        for v in &mut b1 {
            *v = (rng.next_f64() * 2.0 - 1.0) * 0.5;
        }
        let mut w2 = vec![0.0; hidden];
        for v in &mut w2 {
            *v = (rng.next_f64() * 2.0 - 1.0) * scale2;
        }
        let mut b2 = 0.0;

        let mut vw1 = vec![0.0; hidden * d_in];
        let mut vb1 = vec![0.0; hidden];
        let mut vw2 = vec![0.0; hidden];
        let mut vb2 = 0.0;

        let mut gw1 = vec![0.0; hidden * d_in];
        let mut gb1 = vec![0.0; hidden];
        let mut gw2 = vec![0.0; hidden];
        let mut h_act = vec![0.0; hidden];

        let inv_n = 1.0 / (n as f64);
        let fb_lr = lr * 1.5;

        for _epoch in 0..epochs {
            gw1.fill(0.0);
            gb1.fill(0.0);
            gw2.fill(0.0);
            let mut gb2 = 0.0;

            for (x, &y) in xs.iter().zip(ys.iter()) {
                let target = y as f64;
                let mut z2 = b2;
                for j in 0..hidden {
                    let row = j * d_in;
                    let mut z1 = b1[j];
                    for (k, &xk) in x.iter().enumerate() {
                        z1 += w1[row + k] * xk;
                    }
                    let a1 = if z1 > 0.0 { z1 } else { 0.0 };
                    h_act[j] = a1;
                    z2 += w2[j] * a1;
                }
                let prob = 1.0 / (1.0 + (-z2.clamp(-30.0, 30.0)).exp());
                let dz2 = prob - target;
                gb2 += dz2;
                for j in 0..hidden {
                    let a1 = h_act[j];
                    if a1 > 0.0 {
                        gw2[j] += dz2 * a1;
                        let dz1 = dz2 * w2[j];
                        gb1[j] += dz1;
                        let row = j * d_in;
                        for (k, &xk) in x.iter().enumerate() {
                            gw1[row + k] += dz1 * xk;
                        }
                    }
                }
            }

            for idx in 0..w1.len() {
                let g = gw1[idx] * inv_n + l2 * w1[idx];
                vw1[idx] = momentum * vw1[idx] - fb_lr * g;
                w1[idx] += vw1[idx];
            }
            for j in 0..hidden {
                let g1 = gb1[j] * inv_n;
                vb1[j] = momentum * vb1[j] - fb_lr * g1;
                b1[j] += vb1[j];

                let g2 = gw2[j] * inv_n + l2 * w2[j];
                vw2[j] = momentum * vw2[j] - fb_lr * g2;
                w2[j] += vw2[j];
            }
            vb2 = momentum * vb2 - fb_lr * (gb2 * inv_n);
            b2 += vb2;
        }

        Self {
            d_in,
            hidden,
            w1,
            b1,
            w2,
            b2,
        }
    }

    pub fn predict_prob(&self, x: &[f64]) -> f64 {
        let mut z2 = self.b2;
        for j in 0..self.hidden {
            let row = j * self.d_in;
            let mut z1 = self.b1[j];
            for (k, &xk) in x.iter().enumerate().take(self.d_in) {
                z1 += self.w1[row + k] * xk;
            }
            if z1 > 0.0 {
                z2 += self.w2[j] * z1;
            }
        }
        1.0 / (1.0 + (-z2.clamp(-30.0, 30.0)).exp())
    }

    pub fn predict_batch(&self, xs: &[Vec<f64>]) -> Vec<f64> {
        xs.iter().map(|x| self.predict_prob(x)).collect()
    }
}

/// Pre-factored RBF Kernel Gram Cholesky L (so multiple targets reuse O(n^3) factorization).
#[derive(Clone, Debug)]
pub struct RbfCholesky {
    pub n: usize,
    pub gamma: f64,
    pub l_mat: Vec<f64>, // row-major n x n lower-triangular
    pub x_train: Vec<Vec<f64>>,
}

impl RbfCholesky {
    pub fn build(x_train: &[Vec<f64>], gamma: f64, lambda: f64) -> Self {
        let n = x_train.len();
        let d = x_train[0].len();
        let mut l_mat = vec![0.0f64; n * n];

        for i in 0..n {
            let xi = &x_train[i];
            let row_i = i * n;
            for j in 0..=i {
                let xj = &x_train[j];
                let mut sq = 0.0;
                for k in 0..d {
                    let diff = xi[k] - xj[k];
                    sq += diff * diff;
                }
                let mut val = (-gamma * sq).exp();
                if i == j {
                    val += lambda;
                }
                l_mat[row_i + j] = val;
            }
        }

        // Exact Cholesky L L^T = K + lambda I (4-way unrolled dot product to break FP latency chain)
        for i in 0..n {
            let row_i = i * n;
            for j in 0..=i {
                let row_j = j * n;
                let (s1, s2) = l_mat.split_at(row_i);
                let mut s0 = 0.0;
                let mut s1a = 0.0;
                let mut s2a = 0.0;
                let mut s3a = 0.0;
                let chunks = j / 4;
                if i == j {
                    let si = &s2[..j];
                    for c in 0..chunks {
                        let base = c * 4;
                        s0 += si[base] * si[base];
                        s1a += si[base + 1] * si[base + 1];
                        s2a += si[base + 2] * si[base + 2];
                        s3a += si[base + 3] * si[base + 3];
                    }
                    let mut rem = 0.0;
                    for &v in &si[chunks * 4..j] {
                        rem += v * v;
                    }
                    let sum = l_mat[row_i + j] - ((s0 + s1a) + (s2a + s3a) + rem);
                    l_mat[row_i + j] = sum.max(1e-12).sqrt();
                } else {
                    let sj = &s1[row_j..row_j + j];
                    let si = &s2[..j];
                    for c in 0..chunks {
                        let base = c * 4;
                        s0 += si[base] * sj[base];
                        s1a += si[base + 1] * sj[base + 1];
                        s2a += si[base + 2] * sj[base + 2];
                        s3a += si[base + 3] * sj[base + 3];
                    }
                    let mut rem = 0.0;
                    for (&a, &b) in si[chunks * 4..j].iter().zip(sj[chunks * 4..j].iter()) {
                        rem += a * b;
                    }
                    let sum = l_mat[row_i + j] - ((s0 + s1a) + (s2a + s3a) + rem);
                    l_mat[row_i + j] = sum / l_mat[row_j + j];
                }
            }
        }

        Self {
            n,
            gamma,
            l_mat,
            x_train: x_train.to_vec(),
        }
    }

    pub fn solve_alpha(&self, ys: &[u8]) -> Vec<f64> {
        let n = self.n;
        let mut y_vec = vec![0.0; n];
        // Forward substitution L z = t (where t in {-1, +1})
        for i in 0..n {
            let row_i = i * n;
            let mut sum = if ys[i] == 1 { 1.0 } else { -1.0 };
            for (k, &yk) in y_vec.iter().enumerate().take(i) {
                sum -= self.l_mat[row_i + k] * yk;
            }
            y_vec[i] = sum / self.l_mat[row_i + i];
        }
        // Backward substitution L^T alpha = z
        let mut alpha = vec![0.0; n];
        for i in (0..n).rev() {
            let mut sum = y_vec[i];
            for (k, &ak) in alpha.iter().enumerate().take(n).skip(i + 1) {
                sum -= self.l_mat[k * n + i] * ak;
            }
            alpha[i] = sum / self.l_mat[i * n + i];
        }
        alpha
    }

    pub fn predict_score(&self, alpha: &[f64], x: &[f64]) -> f64 {
        let d = x.len();
        let mut s = 0.0;
        for (i, xi) in self.x_train.iter().enumerate() {
            let mut sq = 0.0;
            for k in 0..d {
                let diff = x[k] - xi[k];
                sq += diff * diff;
            }
            s += alpha[i] * (-self.gamma * sq).exp();
        }
        s
    }

    pub fn predict_batch(&self, alpha: &[f64], x_test: &[Vec<f64>]) -> Vec<f64> {
        x_test
            .iter()
            .map(|x| self.predict_score(alpha, x))
            .collect()
    }
}

pub fn knn_predict_batch(
    x_train: &[Vec<f64>],
    y_train: &[u8],
    x_test: &[Vec<f64>],
    k_neighbors: usize,
) -> Vec<f64> {
    let d = x_train[0].len();
    let mut scores = Vec::with_capacity(x_test.len());
    let mut best: Vec<(f64, u8)> = Vec::with_capacity(k_neighbors + 1);
    for xt in x_test {
        best.clear();
        for (i, xi) in x_train.iter().enumerate() {
            let mut sq = 0.0;
            for j in 0..d {
                let diff = xt[j] - xi[j];
                sq += diff * diff;
            }
            if best.len() < k_neighbors {
                best.push((sq, y_train[i]));
                if best.len() == k_neighbors {
                    best.sort_by(|a, b| a.0.total_cmp(&b.0));
                }
            } else if sq < best[k_neighbors - 1].0 {
                best[k_neighbors - 1] = (sq, y_train[i]);
                let mut pos = k_neighbors - 1;
                while pos > 0 && best[pos].0 < best[pos - 1].0 {
                    best.swap(pos, pos - 1);
                    pos -= 1;
                }
            }
        }
        let mut w_pos = 0.0;
        let mut w_tot = 0.0;
        for &(sq, y) in &best {
            let w = 1.0 / (sq + 1e-4);
            w_tot += w;
            if y == 1 {
                w_pos += w;
            }
        }
        scores.push(w_pos / w_tot);
    }
    scores
}

#[derive(Clone, Copy, Debug)]
pub struct EvalMetrics {
    pub accuracy: f64,
    pub roc_auc: f64,
    pub z_score: f64,
    pub mi_bc: f64,
    pub learned: bool,
}

pub fn evaluate_predictions(scores: &[f64], y_true: &[u8], threshold: f64) -> EvalMetrics {
    let n = scores.len();
    let mut correct = 0usize;
    let mut c00 = 0usize;
    let mut c01 = 0usize;
    let mut c10 = 0usize;
    let mut c11 = 0usize;

    let mut pos_scores = Vec::new();
    let mut neg_scores = Vec::new();
    for (&s, &y) in scores.iter().zip(y_true.iter()) {
        let pred = if s >= threshold { 1u8 } else { 0u8 };
        if pred == y {
            correct += 1;
        }
        match (pred, y) {
            (0, 0) => c00 += 1,
            (0, 1) => c01 += 1,
            (1, 0) => c10 += 1,
            _ => c11 += 1,
        }
        if y == 1 {
            pos_scores.push(s);
        } else {
            neg_scores.push(s);
        }
    }

    let accuracy = correct as f64 / n as f64;
    let z_score = (correct as f64 - 0.5 * n as f64) / (0.25 * n as f64).sqrt();

    // Exact Mann-Whitney U ROC-AUC with tie credit 0.5
    let roc_auc = if pos_scores.is_empty() || neg_scores.is_empty() {
        0.5
    } else {
        let mut wins = 0.0;
        for &ps in &pos_scores {
            for &ns in &neg_scores {
                if ps > ns {
                    wins += 1.0;
                } else if (ps - ns).abs() <= 1e-15 {
                    wins += 0.5;
                }
            }
        }
        wins / ((pos_scores.len() * neg_scores.len()) as f64)
    };

    // Miller-Madow bias-corrected binary mutual information (in bits)
    let nf = n as f64;
    let px = [(c00 + c01) as f64 / nf, (c10 + c11) as f64 / nf];
    let py = [(c00 + c10) as f64 / nf, (c01 + c11) as f64 / nf];
    let cells = [
        (c00 as f64 / nf, px[0], py[0]),
        (c01 as f64 / nf, px[0], py[1]),
        (c10 as f64 / nf, px[1], py[0]),
        (c11 as f64 / nf, px[1], py[1]),
    ];
    let mut mi_raw = 0.0;
    for (pxy, p_x, p_y) in cells {
        if pxy > 0.0 && p_x > 0.0 && p_y > 0.0 {
            mi_raw += pxy * (pxy / (p_x * p_y)).log2();
        }
    }
    let mm_bias = 1.0 / (2.0 * nf * 2.0f64.ln());
    let mi_bc = (mi_raw - mm_bias).max(0.0);

    let learned = accuracy >= 0.60 && roc_auc >= 0.60 && z_score >= 3.0;
    EvalMetrics {
        accuracy,
        roc_auc,
        z_score,
        mi_bc,
        learned,
    }
}

// ============================================================================
// 4. OLS Regression Helper & Exact FWHT / GF(2) Gaussian Elimination / DFT
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = if sxx > 0.0 && df > 0.0 {
        (sse / (df * sxx)).sqrt()
    } else {
        0.0
    };
    // Approximate t_{0.975, df} (exact for df>=14 is ~2.14, 2.05 for df=26)
    let t_crit = if n <= 16 { 2.145 } else { 2.056 };
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
        r2,
        n,
    }
}

pub fn fwht_int(buf: &mut [i64]) {
    let n = buf.len();
    assert!(n.is_power_of_two());
    let mut len = 1;
    while len < n {
        let step = len * 2;
        let mut i = 0;
        while i < n {
            for j in 0..len {
                let u = buf[i + j];
                let v = buf[i + j + len];
                buf[i + j] = u + v;
                buf[i + j + len] = u - v;
            }
            i += step;
        }
        len = step;
    }
}

pub fn gf2_solve_parity(n: usize, xs: &[u32], ys: &[u8]) -> Option<(u32, u64)> {
    let mut basis = vec![0u64; n]; // bit n stores RHS y
    let mut bit_ops = 0u64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let mut row = (x as u64) | ((y as u64) << n);
        for col in (0..n).rev() {
            if ((row >> col) & 1) == 1 {
                if basis[col] != 0 {
                    row ^= basis[col];
                    bit_ops += n as u64 + 1;
                } else {
                    basis[col] = row;
                    break;
                }
            }
        }
    }
    // Check full rank
    for &b in &basis {
        if b == 0 {
            return None;
        }
    }
    // Back-substitution
    let mut s = 0u32;
    for (col, &b_row) in basis.iter().enumerate().take(n) {
        let mut rhs = ((b_row >> n) & 1) as u32;
        for lower in 0..col {
            if ((b_row >> lower) & 1) == 1 {
                rhs ^= (s >> lower) & 1;
                bit_ops += 1;
            }
        }
        s |= rhs << col;
    }
    Some((s, bit_ops))
}

#[derive(Clone, Copy, Debug)]
pub struct DftStats {
    pub m_len: usize,
    pub parseval_sum: f64,
    pub parseval_err: f64,
    pub tau_max: f64,
    pub m_sq: f64,
    pub heavy_char_detected: bool,
}

/// Exact full-length normalized DFT of a +-1 sequence f[0..M] using precomputed
/// twiddle tables for exact <1e-13 Parseval accuracy and fast null-permutation sweeps.
pub fn exact_dft_stats_with_table(signal: &[i8], cos_tbl: &[f64], sin_tbl: &[f64]) -> DftStats {
    let m = signal.len();
    let mf = m as f64;
    let inv_m = 1.0 / mf;

    let mut parseval_sum = 0.0;
    let mut tau_max = 0.0f64;

    // For real signal, |hat{f}(w)| == |hat{f}(M - w)|, so we only compute w = 0..=M/2!
    let half = m / 2;
    for w in 0..=half {
        let mut re = 0.0f64;
        let mut im = 0.0f64;
        let mut ang_idx = 0usize;
        for &fv in signal {
            if fv > 0 {
                re += cos_tbl[ang_idx];
                im -= sin_tbl[ang_idx];
            } else {
                re -= cos_tbl[ang_idx];
                im += sin_tbl[ang_idx];
            }
            ang_idx += w;
            if ang_idx >= m {
                ang_idx -= m;
            }
        }
        let re_n = re * inv_m;
        let im_n = im * inv_m;
        let pwr = re_n * re_n + im_n * im_n;
        let mult = if w == 0 || (m.is_multiple_of(2) && w == half) {
            1.0
        } else {
            2.0
        };
        parseval_sum += mult * pwr;
        let mag = pwr.sqrt();
        if mag > tau_max {
            tau_max = mag;
        }
    }

    let parseval_err = (parseval_sum - 1.0).abs();
    let m_sq = 1.0 / (tau_max * tau_max);
    let heavy_thresh = 4.0 * (mf.ln() / mf).sqrt();
    let heavy_char_detected = tau_max >= heavy_thresh;
    DftStats {
        m_len: m,
        parseval_sum,
        parseval_err,
        tau_max,
        m_sq,
        heavy_char_detected,
    }
}

pub fn build_dft_twiddles(m: usize) -> (Vec<f64>, Vec<f64>) {
    let two_pi_over_m = 2.0 * PI / (m as f64);
    let mut cos_tbl = Vec::with_capacity(m);
    let mut sin_tbl = Vec::with_capacity(m);
    for k in 0..m {
        let (s, c) = (two_pi_over_m * (k as f64)).sin_cos();
        cos_tbl.push(c);
        sin_tbl.push(s);
    }
    (cos_tbl, sin_tbl)
}

pub fn exact_dft_stats(signal: &[i8]) -> DftStats {
    let (cos_tbl, sin_tbl) = build_dft_twiddles(signal.len());
    exact_dft_stats_with_table(signal, &cos_tbl, &sin_tbl)
}

// ============================================================================
// 5. Live W=16 Negation-Quotiented Pollard Rho (O(1) RAM) & Halving Solver
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub k_true: u64,
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops30: u64,
    pub fmul: u64,
    pub finv: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
    pub restarts: u32,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: EcPoint,
    a: u64,
    b: u64,
}

fn canonicalize_neg(curve: &CurveFp, st: &mut WalkState) {
    if let EcPoint::Affine(x, y) = st.pt {
        if y > curve.p / 2 {
            st.pt = EcPoint::Affine(x, curve.p - y);
            st.a = if st.a == 0 { 0 } else { curve.order - st.a };
            st.b = if st.b == 0 { 0 } else { curve.order - st.b };
        }
    }
}

pub fn solve_pollard_rho_neg_w16(
    curve: &CurveFp,
    q_pt: EcPoint,
    k_true: u64,
    rng: &mut SplitMix64,
) -> RhoResult {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let n = curve.order;
    const W: usize = 16;

    // Precompute W=16 pseudorandom full-range sparse-bit steps R_i = [u_i]G + [v_i]Q
    // in a single pass over 2^j G and 2^j Q: 2*(b-1) doublings + 4*W additions, ZERO extra array RAM!
    let mut step_pts = [EcPoint::Infinity; W];
    let mut step_u = [0u64; W];
    let mut step_v = [0u64; W];
    let n_bits = (64 - n.leading_zeros()).saturating_sub(1).max(2) as usize;
    let build_steps = |rng: &mut SplitMix64,
                       step_pts: &mut [EcPoint; W],
                       step_u: &mut [u64; W],
                       step_v: &mut [u64; W],
                       ops: &mut OpCounter| {
        step_pts.fill(EcPoint::Infinity);
        for i in 0..W {
            let b1 = rng.next_range(n_bits as u64) as u32;
            let b2 = rng.next_range(n_bits as u64) as u32;
            let b3 = rng.next_range(n_bits as u64) as u32;
            let b4 = rng.next_range(n_bits as u64) as u32;
            step_u[i] = ((1u64 << b1) + (1u64 << b2)) % n;
            step_v[i] = ((1u64 << b3) + (1u64 << b4)) % n;
            if step_u[i] == 0 {
                step_u[i] = 1;
            }
            if step_v[i] == 0 {
                step_v[i] = 1;
            }
        }
        let mut pg = curve.gen;
        let mut pq = q_pt;
        for bit in 0..=n_bits {
            let mask = 1u64 << bit;
            for i in 0..W {
                if (step_u[i] & mask) != 0 {
                    step_pts[i] = curve.add_counted(step_pts[i], pg, ops);
                }
                if (step_v[i] & mask) != 0 {
                    step_pts[i] = curve.add_counted(step_pts[i], pq, ops);
                }
            }
            if bit < n_bits {
                pg = curve.add_counted(pg, pg, ops);
                pq = curve.add_counted(pq, pq, ops);
            }
        }
    };
    build_steps(rng, &mut step_pts, &mut step_u, &mut step_v, &mut ops);

    // Exact working memory footprint: 16 steps + 2 walk states + loop locals (< 1 KiB)
    let peak_bytes = std::mem::size_of_val(&step_pts)
        + std::mem::size_of_val(&step_u)
        + std::mem::size_of_val(&step_v)
        + 2 * std::mem::size_of::<WalkState>()
        + 64;

    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    let hash_pt = |pt: EcPoint| -> usize {
        match pt {
            EcPoint::Infinity => 0usize,
            EcPoint::Affine(x, _) => (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize,
        }
    };

    loop {
        if restarts > 0 && restarts.is_multiple_of(3) {
            build_steps(rng, &mut step_pts, &mut step_u, &mut step_v, &mut ops);
        }
        // Check if any step_pt hit Infinity directly (u_i + v_i*k == 0 mod n)
        for i in 0..W {
            if step_pts[i] == EcPoint::Infinity && step_v[i] != 0 {
                if let Some(inv_v) = mod_inv(step_v[i], n) {
                    let cand = mod_mul(mod_sub(0, step_u[i], n), inv_v, n);
                    if curve.mul(cand, curve.gen) == q_pt {
                        return RhoResult {
                            k_true,
                            k_rec: cand,
                            verified: cand == k_true,
                            steps: total_steps.max(1),
                            ops30: ops.ops30(),
                            fmul: ops.fmul,
                            finv: ops.finv,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            peak_bytes,
                            restarts,
                        };
                    }
                }
            }
        }

        // Stateless deterministic step on E/<-1> with fruitless 2-cycle escape
        let step_fn = |st: &mut WalkState,
                       step_pts: &[EcPoint; W],
                       step_u: &[u64; W],
                       step_v: &[u64; W],
                       ops: &mut OpCounter| {
            let mut idx = hash_pt(st.pt);
            for _ in 0..W {
                let next_pt = curve.add_counted(st.pt, step_pts[idx], ops);
                let is_two_cycle = match next_pt {
                    EcPoint::Affine(_, y) if y > curve.p / 2 => hash_pt(next_pt) == idx,
                    _ => false,
                };
                if !is_two_cycle {
                    st.pt = next_pt;
                    st.a = mod_add(st.a, step_u[idx], n);
                    st.b = mod_add(st.b, step_v[idx], n);
                    canonicalize_neg(curve, st);
                    return;
                }
                idx = (idx + 1) & (W - 1);
            }
            st.pt = curve.add_counted(st.pt, step_pts[idx], ops);
            st.a = mod_add(st.a, step_u[idx], n);
            st.b = mod_add(st.b, step_v[idx], n);
            canonicalize_neg(curve, st);
        };

        let a0 = 1 + rng.next_range(n - 1);
        let b0 = 1 + rng.next_range(n - 1);
        let mut hare = WalkState {
            pt: curve.add_counted(
                curve.mul_counted(a0, curve.gen, &mut ops),
                curve.mul_counted(b0, q_pt, &mut ops),
                &mut ops,
            ),
            a: a0,
            b: b0,
        };
        canonicalize_neg(curve, &mut hare);

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = hare;
        step_fn(&mut hare, &step_pts, &step_u, &step_v, &mut ops);
        total_steps += 1;

        while tortoise.pt != hare.pt {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            step_fn(&mut hare, &step_pts, &step_u, &step_v, &mut ops);
            total_steps += 1;
            lam += 1;
        }

        // Collision: tortoise.pt == hare.pt
        let db = mod_sub(tortoise.b, hare.b, n);
        if db != 0 {
            let da = mod_sub(hare.a, tortoise.a, n);
            if let Some(inv_db) = mod_inv(db, n) {
                let cand = mod_mul(da, inv_db, n);
                if curve.mul(cand, curve.gen) == q_pt {
                    return RhoResult {
                        k_true,
                        k_rec: cand,
                        verified: cand == k_true,
                        steps: total_steps,
                        ops30: ops.ops30(),
                        fmul: ops.fmul,
                        finv: ops.finv,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        peak_bytes,
                        restarts,
                    };
                }
            }
        }
        restarts += 1;
    }
}

/// Iterative scalar halving solver using any LSB predictor returning (pred_bit, confidence).
/// Performs greedy decode plus top-K single/pair-bit confidence flips up to `beam_candidates`.
pub fn halving_solve_with_lsb<F>(
    curve: &CurveFp,
    q_pt: EcPoint,
    beam_candidates: usize,
    mut predict_lsb: F,
) -> Option<u64>
where
    F: FnMut(EcPoint) -> (u8, f64),
{
    let n = curve.order;
    let inv2 = mod_inv(2, n)?;
    let bits = (64 - n.leading_zeros()) as usize;
    let neg_g = curve.neg(curve.gen);

    // Genuine iterative halving: greedy pass + branch re-halving from lowest-confidence bit
    let mut states = vec![EcPoint::Infinity; bits];
    let mut cur = q_pt;
    let mut pred_bits = vec![0u8; bits];
    let mut margins = vec![0.0f64; bits];
    for j in 0..bits {
        states[j] = cur;
        let (b, conf) = predict_lsb(cur);
        pred_bits[j] = b & 1;
        margins[j] = conf;
        let next = if (b & 1) == 1 {
            curve.add(cur, neg_g)
        } else {
            cur
        };
        cur = curve.mul(inv2, next);
    }

    let decode_bits = |bs: &[u8]| -> u64 {
        let mut k = 0u64;
        for (j, &b) in bs.iter().enumerate() {
            if b == 1 {
                k |= 1u64 << j;
            }
        }
        k % n
    };

    let k0 = decode_bits(&pred_bits);
    if curve.mul(k0, curve.gen) == q_pt {
        return Some(k0);
    }

    // Genuine halving-tree branching at lowest-confidence bit positions (recomputing R_{j+1..})
    let mut order: Vec<usize> = (0..bits).collect();
    order.sort_by(|&a, &b| margins[a].total_cmp(&margins[b]));
    for (tested, &branch_j) in (1usize..).zip(order.iter()) {
        if tested >= beam_candidates {
            break;
        }
        let mut alt = pred_bits.clone();
        let flipped = alt[branch_j] ^ 1;
        alt[branch_j] = flipped;
        let mut r = states[branch_j];
        let next = if flipped == 1 { curve.add(r, neg_g) } else { r };
        r = curve.mul(inv2, next);
        for slot in alt.iter_mut().take(bits).skip(branch_j + 1) {
            let (b, _) = predict_lsb(r);
            *slot = b & 1;
            let nxt = if (b & 1) == 1 { curve.add(r, neg_g) } else { r };
            r = curve.mul(inv2, nxt);
        }
        let ka = decode_bits(&alt);
        if curve.mul(ka, curve.gen) == q_pt {
            return Some(ka);
        }
    }
    None
}

// ============================================================================
// 6. Five-Panel Experiment Execution & Results Structures
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1PrimeRecord {
    pub prime: u64,
    pub bits: u32,
    pub disk_mlp: EvalMetrics,
    pub disk_rbf: EvalMetrics,
    pub disk_knn: EvalMetrics,
    pub mod_mlp: EvalMetrics,
    pub mod_rbf: EvalMetrics,
    pub mod_knn: EvalMetrics,
    pub all_pass: bool,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub total_primes: usize,
    pub passed_primes: usize,
    pub total_learner_tasks: usize,
    pub passed_learner_tasks: usize,
    pub min_acc_overall: f64,
    pub min_auc_overall: f64,
    pub mean_acc_disk_mlp: f64,
    pub mean_acc_disk_rbf: f64,
    pub mean_acc_disk_knn: f64,
    pub mean_auc_disk_mlp: f64,
    pub mean_auc_disk_rbf: f64,
    pub mean_auc_disk_knn: f64,
    pub mean_acc_mod_mlp: f64,
    pub mean_acc_mod_rbf: f64,
    pub mean_acc_mod_knn: f64,
    pub mean_auc_mod_mlp: f64,
    pub mean_auc_mod_rbf: f64,
    pub mean_auc_mod_knn: f64,
    pub records: Vec<Panel1PrimeRecord>,
}

#[derive(Clone, Debug)]
pub struct Panel2ParityRecord {
    pub n_dim: usize,
    pub secret_s: u32,
    pub weight: u32,
    pub fwht_ortho_exact: bool,
    pub fwht_zero_offdiag: usize,
    pub gf2_recovered: bool,
    pub gf2_test_acc: f64,
    pub gf2_bit_ops: u64,
    pub mlp: EvalMetrics,
    pub rbf: EvalMetrics,
    pub knn: EvalMetrics,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub total_parities: usize,
    pub fwht_ortho_exact_count: usize,
    pub gf2_recovered_count: usize,
    pub mlp_learned_count: usize,
    pub rbf_learned_count: usize,
    pub knn_learned_count: usize,
    pub mean_acc_mlp: f64,
    pub mean_acc_rbf: f64,
    pub mean_acc_knn: f64,
    pub mean_auc_mlp: f64,
    pub mean_auc_rbf: f64,
    pub mean_auc_knn: f64,
    pub records: Vec<Panel2ParityRecord>,
}

#[derive(Clone, Debug)]
pub struct Panel3ACurveRecord {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub m_x: usize,
    pub lsb_dft: DftStats,
    pub msb_dft: DftStats,
    pub full_lsb_parseval_err: f64,
    pub full_msb_parseval_err: f64,
    pub null_lsb_tau_mean: f64,
    pub null_lsb_tau_sd: f64,
    pub z_lsb_tau: f64,
    pub null_msb_tau_mean: f64,
    pub null_msb_tau_sd: f64,
    pub z_msb_tau: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3ASummary {
    pub total_curves: usize,
    pub parseval_exact_count: usize,
    pub max_parseval_err: f64,
    pub heavy_char_count: usize,
    pub pooled_z_lsb_tau: f64,
    pub pooled_z_msb_tau: f64,
    pub max_abs_pooled_z: f64,
    pub mean_c_emp_lsb: f64,
    pub mean_c_emp_msb: f64,
    pub ols_msq_lsb: OlsFit,
    pub ols_msq_msb: OlsFit,
    pub records: Vec<Panel3ACurveRecord>,
}

#[derive(Clone, Debug)]
pub struct Panel3BCurveRecord {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub bits: u32,
    pub lsb_mlp: EvalMetrics,
    pub lsb_rbf: EvalMetrics,
    pub lsb_knn: EvalMetrics,
    pub msb_mlp: EvalMetrics,
    pub msb_rbf: EvalMetrics,
    pub msb_knn: EvalMetrics,
    pub oracle_halving_solved: bool,
    pub mlp_halving_solved: bool,
    pub rbf_halving_solved: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3BSummary {
    pub total_curves: usize,
    pub total_targets: usize,
    pub learned_curves_any: usize,
    pub oracle_halving_solved: usize,
    pub mlp_halving_solved: usize,
    pub rbf_halving_solved: usize,
    pub max_abs_z_all: f64,
    pub mean_acc_lsb_mlp: f64,
    pub mean_acc_lsb_rbf: f64,
    pub mean_acc_lsb_knn: f64,
    pub mean_auc_lsb_mlp: f64,
    pub mean_auc_lsb_rbf: f64,
    pub mean_auc_lsb_knn: f64,
    pub mean_mi_lsb_mlp: f64,
    pub mean_mi_lsb_rbf: f64,
    pub mean_mi_lsb_knn: f64,
    pub mean_acc_msb_mlp: f64,
    pub mean_acc_msb_rbf: f64,
    pub mean_acc_msb_knn: f64,
    pub mean_auc_msb_mlp: f64,
    pub mean_auc_msb_rbf: f64,
    pub mean_auc_msb_knn: f64,
    pub mean_mi_msb_mlp: f64,
    pub mean_mi_msb_rbf: f64,
    pub mean_mi_msb_knn: f64,
    pub records: Vec<Panel3BCurveRecord>,
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRecord {
    pub p: u64,
    pub order: u64,
    pub bits: u32,
    pub rho_verified: usize,
    pub rho_total: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ms: f64,
    pub rho_peak_bytes: usize,
    pub sq_sample_bound: f64,
    pub sq_to_rho_steps_ratio: f64,
    pub exact_12b_m_sq: Option<f64>,
    pub ml_beats_rho: bool,
}

#[derive(Clone, Debug)]
pub struct Panel4Summary {
    pub total_curves: usize,
    pub total_rho_solves: usize,
    pub verified_rho_solves: usize,
    pub max_rho_peak_bytes: usize,
    pub ml_cold_solves: usize,
    pub ml_beats_rho_count: usize,
    pub ols_rho_steps: OlsFit,
    pub ols_rho_ops30: OlsFit,
    pub ols_sq_sample_bound: OlsFit,
    pub bits_18_mean_rho_steps: f64,
    pub bits_18_mean_sq_samples: f64,
    pub bits_18_sq_vs_rho_ratio: f64,
    pub records: Vec<Panel4CurveRecord>,
}

#[derive(Clone, Debug)]
pub struct FullStudyResult {
    pub study_id: String,
    pub total_wall_s: f64,
    pub panel1: Panel1Summary,
    pub panel2: Panel2Summary,
    pub panel3a: Panel3ASummary,
    pub panel3b: Panel3BSummary,
    pub panel4: Panel4Summary,
}

pub fn run_panel1(cfg: &SeedConfig) -> Panel1Summary {
    let mut p_rng = SplitMix64::new(cfg.panel1_prime_gen);
    let mut d_rng = SplitMix64::new(cfg.panel1_data_rng);
    let mut m_rng = SplitMix64::new(cfg.panel1_ml_rng);

    let mut used_primes = HashSet::new();
    let mut records = Vec::with_capacity(cfg.panel1_prime_bits.len());
    let total_pts = cfg.train_size + cfg.test_size;
    let r2 = cfg.disk_radius * cfg.disk_radius;

    for &bits in &cfg.panel1_prime_bits {
        let p = loop {
            let cand = sample_prime_in_bits(bits, 0.75, &mut p_rng);
            if used_primes.insert(cand) {
                break cand;
            }
        };

        let mut seen = HashSet::with_capacity(total_pts * 2);
        let mut xs = Vec::with_capacity(total_pts);
        let mut y_disk = Vec::with_capacity(total_pts);
        let mut y_mod = Vec::with_capacity(total_pts);
        let pf = p as f64;

        while xs.len() < total_pts {
            let x = d_rng.next_range(p);
            let y = d_rng.next_range(p);
            if !seen.insert((x, y)) {
                continue;
            }
            let f = build_coord_features(x, y, p, bits, cfg.bit_feature_scale);
            xs.push(f.to_vec());
            let ux = x as f64 / pf;
            let uy = y as f64 / pf;
            let dx = ux - 0.5;
            let dy = uy - 0.5;
            y_disk.push(if dx * dx + dy * dy < r2 { 1 } else { 0 });
            let lsb = (x & 1) as f64;
            y_mod.push(if ux + 0.65 * uy + 0.25 * lsb > cfg.halfspace_thresh {
                1
            } else {
                0
            });
        }

        let x_tr = &xs[..cfg.train_size];
        let x_te = &xs[cfg.train_size..];

        // Factor RBF Cholesky once per prime
        let rbf = RbfCholesky::build(x_tr, cfg.rbf_gamma_coord, cfg.rbf_lambda);

        // Task 1A: Disk
        let yd_tr = &y_disk[..cfg.train_size];
        let yd_te = &y_disk[cfg.train_size..];
        let mlp_d = Mlp2Layer::train(
            x_tr,
            yd_tr,
            cfg.mlp_hidden,
            cfg.mlp_epochs,
            cfg.mlp_lr,
            cfg.mlp_momentum,
            cfg.mlp_l2,
            cfg.mlp_batch_size,
            &mut m_rng,
        );
        let disk_mlp = evaluate_predictions(&mlp_d.predict_batch(x_te), yd_te, 0.5);
        let alpha_d = rbf.solve_alpha(yd_tr);
        let disk_rbf = evaluate_predictions(&rbf.predict_batch(&alpha_d, x_te), yd_te, 0.0);
        let disk_knn =
            evaluate_predictions(&knn_predict_batch(x_tr, yd_tr, x_te, cfg.knn_k), yd_te, 0.5);

        // Task 1B: Modular linear + LSB half-space
        let ym_tr = &y_mod[..cfg.train_size];
        let ym_te = &y_mod[cfg.train_size..];
        let mlp_m = Mlp2Layer::train(
            x_tr,
            ym_tr,
            cfg.mlp_hidden,
            cfg.mlp_epochs,
            cfg.mlp_lr,
            cfg.mlp_momentum,
            cfg.mlp_l2,
            cfg.mlp_batch_size,
            &mut m_rng,
        );
        let mod_mlp = evaluate_predictions(&mlp_m.predict_batch(x_te), ym_te, 0.5);
        let alpha_m = rbf.solve_alpha(ym_tr);
        let mod_rbf = evaluate_predictions(&rbf.predict_batch(&alpha_m, x_te), ym_te, 0.0);
        let mod_knn =
            evaluate_predictions(&knn_predict_batch(x_tr, ym_tr, x_te, cfg.knn_k), ym_te, 0.5);

        let all_evals = [disk_mlp, disk_rbf, disk_knn, mod_mlp, mod_rbf, mod_knn];
        let all_pass = all_evals
            .iter()
            .all(|e| e.accuracy >= 0.92 && e.roc_auc >= 0.96);

        records.push(Panel1PrimeRecord {
            prime: p,
            bits,
            disk_mlp,
            disk_rbf,
            disk_knn,
            mod_mlp,
            mod_rbf,
            mod_knn,
            all_pass,
        });
    }

    let m = records.len();
    let mf = m as f64;
    let mut passed_tasks = 0usize;
    let mut min_acc = 1.0f64;
    let mut min_auc = 1.0f64;
    for r in &records {
        for e in [
            r.disk_mlp, r.disk_rbf, r.disk_knn, r.mod_mlp, r.mod_rbf, r.mod_knn,
        ] {
            if e.accuracy >= 0.92 && e.roc_auc >= 0.96 {
                passed_tasks += 1;
            }
            min_acc = min_acc.min(e.accuracy);
            min_auc = min_auc.min(e.roc_auc);
        }
    }

    Panel1Summary {
        total_primes: m,
        passed_primes: records.iter().filter(|r| r.all_pass).count(),
        total_learner_tasks: m * 6,
        passed_learner_tasks: passed_tasks,
        min_acc_overall: min_acc,
        min_auc_overall: min_auc,
        mean_acc_disk_mlp: records.iter().map(|r| r.disk_mlp.accuracy).sum::<f64>() / mf,
        mean_acc_disk_rbf: records.iter().map(|r| r.disk_rbf.accuracy).sum::<f64>() / mf,
        mean_acc_disk_knn: records.iter().map(|r| r.disk_knn.accuracy).sum::<f64>() / mf,
        mean_auc_disk_mlp: records.iter().map(|r| r.disk_mlp.roc_auc).sum::<f64>() / mf,
        mean_auc_disk_rbf: records.iter().map(|r| r.disk_rbf.roc_auc).sum::<f64>() / mf,
        mean_auc_disk_knn: records.iter().map(|r| r.disk_knn.roc_auc).sum::<f64>() / mf,
        mean_acc_mod_mlp: records.iter().map(|r| r.mod_mlp.accuracy).sum::<f64>() / mf,
        mean_acc_mod_rbf: records.iter().map(|r| r.mod_rbf.accuracy).sum::<f64>() / mf,
        mean_acc_mod_knn: records.iter().map(|r| r.mod_knn.accuracy).sum::<f64>() / mf,
        mean_auc_mod_mlp: records.iter().map(|r| r.mod_mlp.roc_auc).sum::<f64>() / mf,
        mean_auc_mod_rbf: records.iter().map(|r| r.mod_rbf.roc_auc).sum::<f64>() / mf,
        mean_auc_mod_knn: records.iter().map(|r| r.mod_knn.roc_auc).sum::<f64>() / mf,
        records,
    }
}

pub fn run_panel2(cfg: &SeedConfig) -> Panel2Summary {
    let mut s_rng = SplitMix64::new(cfg.panel2_parity_gen);
    let mut d_rng = SplitMix64::new(cfg.panel2_data_rng);
    let mut m_rng = SplitMix64::new(cfg.panel2_ml_rng);

    let mut records = Vec::with_capacity(cfg.panel2_parity_dims.len());
    let mut used_secrets: HashSet<(usize, u32)> = HashSet::new();

    for &n in &cfg.panel2_parity_dims {
        let domain = 1usize << n;
        // Balanced high-weight parity |s| = n / 2 (satisfies |s| >= n/2 with zero Hamming-1 bias)
        let target_weight = (n / 2) as u32;
        let secret_s = loop {
            let mut bits_idx: Vec<usize> = (0..n).collect();
            s_rng.shuffle(&mut bits_idx);
            let mut s = 0u32;
            for &b in bits_idx.iter().take(target_weight as usize) {
                s |= 1u32 << b;
            }
            if used_secrets.insert((n, s)) {
                break s;
            }
        };

        // 1. Exact FWHT Walsh-Hadamard orthogonality check over all 2^n inputs
        let mut chi = vec![0i64; domain];
        for (x, slot) in chi.iter_mut().enumerate() {
            let par = ((x as u32) & secret_s).count_ones() & 1;
            *slot = if par == 0 { 1 } else { -1 };
        }
        fwht_int(&mut chi);
        let mut zero_offdiag = 0usize;
        let mut diag_ok = false;
        for (t, &val) in chi.iter().enumerate() {
            if t == secret_s as usize {
                diag_ok = val == domain as i64;
            } else if val == 0 {
                zero_offdiag += 1;
            }
        }
        let fwht_ortho_exact = diag_ok && (zero_offdiag == domain - 1);

        // 2. Strictly disjoint train/test split
        let (n_tr, n_te) = if n == 8 {
            (cfg.n8_train_size, cfg.n8_test_size)
        } else {
            (cfg.train_size, cfg.test_size)
        };
        let mut all_x: Vec<u32> = (0..domain as u32).collect();
        d_rng.shuffle(&mut all_x);
        let x_tr_u32 = &all_x[..n_tr];
        let x_te_u32 = &all_x[n_tr..n_tr + n_te];

        let y_tr: Vec<u8> = x_tr_u32
            .iter()
            .map(|&x| ((x & secret_s).count_ones() & 1) as u8)
            .collect();
        let y_te: Vec<u8> = x_te_u32
            .iter()
            .map(|&x| ((x & secret_s).count_ones() & 1) as u8)
            .collect();

        // 3. Exact GF(2) Gaussian elimination in O(n^3)
        let (gf2_recovered, gf2_test_acc, gf2_bit_ops) =
            match gf2_solve_parity(n, x_tr_u32, &y_tr) {
                Some((s_rec, bops)) => {
                    let exact = s_rec == secret_s;
                    let corr = x_te_u32
                        .iter()
                        .zip(y_te.iter())
                        .filter(|&(&x, &y)| (((x & s_rec).count_ones() & 1) as u8) == y)
                        .count();
                    (exact, corr as f64 / n_te as f64, bops)
                }
                None => (false, 0.0, 0),
            };

        // 4. Live ML learners on unit-norm hypercube { -1/sqrt(n), +1/sqrt(n) }^n
        // (matching the O(1) L2 norm of coordinate features in Panels 1 and 3B)
        let inv_sqrt_n = 1.0 / (n as f64).sqrt();
        let to_vec = |xs_u: &[u32]| -> Vec<Vec<f64>> {
            xs_u.iter()
                .map(|&x| {
                    (0..n)
                        .map(|j| {
                            if ((x >> j) & 1) == 1 {
                                inv_sqrt_n
                            } else {
                                -inv_sqrt_n
                            }
                        })
                        .collect()
                })
                .collect()
        };
        let x_tr_f = to_vec(x_tr_u32);
        let x_te_f = to_vec(x_te_u32);

        let mlp_model = Mlp2Layer::train(
            &x_tr_f,
            &y_tr,
            cfg.mlp_hidden,
            cfg.mlp_epochs,
            cfg.mlp_lr,
            cfg.mlp_momentum,
            cfg.mlp_l2,
            cfg.mlp_batch_size,
            &mut m_rng,
        );
        let mlp = evaluate_predictions(&mlp_model.predict_batch(&x_te_f), &y_te, 0.5);

        let rbf_chol = RbfCholesky::build(&x_tr_f, 1.0, cfg.rbf_lambda);
        let alpha = rbf_chol.solve_alpha(&y_tr);
        let rbf = evaluate_predictions(&rbf_chol.predict_batch(&alpha, &x_te_f), &y_te, 0.0);

        let knn = evaluate_predictions(
            &knn_predict_batch(&x_tr_f, &y_tr, &x_te_f, cfg.knn_k),
            &y_te,
            0.5,
        );

        records.push(Panel2ParityRecord {
            n_dim: n,
            secret_s,
            weight: secret_s.count_ones(),
            fwht_ortho_exact,
            fwht_zero_offdiag: zero_offdiag,
            gf2_recovered,
            gf2_test_acc,
            gf2_bit_ops,
            mlp,
            rbf,
            knn,
        });
    }

    let m = records.len();
    let mf = m as f64;
    Panel2Summary {
        total_parities: m,
        fwht_ortho_exact_count: records.iter().filter(|r| r.fwht_ortho_exact).count(),
        gf2_recovered_count: records.iter().filter(|r| r.gf2_recovered).count(),
        mlp_learned_count: records.iter().filter(|r| r.mlp.learned).count(),
        rbf_learned_count: records.iter().filter(|r| r.rbf.learned).count(),
        knn_learned_count: records.iter().filter(|r| r.knn.learned).count(),
        mean_acc_mlp: records.iter().map(|r| r.mlp.accuracy).sum::<f64>() / mf,
        mean_acc_rbf: records.iter().map(|r| r.rbf.accuracy).sum::<f64>() / mf,
        mean_acc_knn: records.iter().map(|r| r.knn.accuracy).sum::<f64>() / mf,
        mean_auc_mlp: records.iter().map(|r| r.mlp.roc_auc).sum::<f64>() / mf,
        mean_auc_rbf: records.iter().map(|r| r.rbf.roc_auc).sum::<f64>() / mf,
        mean_auc_knn: records.iter().map(|r| r.knn.roc_auc).sum::<f64>() / mf,
        records,
    }
}

pub fn run_panel3a(cfg: &SeedConfig) -> Panel3ASummary {
    let mut c_rng = SplitMix64::new(cfg.panel3a_curve_gen);
    let mut p_rng = SplitMix64::new(cfg.panel3a_perm_null);

    let mut records = Vec::with_capacity(cfg.panel3a_target_primes.len());

    for &p in &cfg.panel3a_target_primes {
        let curve = sample_cold_curve_for_prime(p, &mut c_rng);
        let n = curve.order;
        let half_n = (n - 1) / 2;

        // Enumerate every affine point [k]G for k = 1..N-1
        let mut all_pts: Vec<(u64, u64, u64)> = Vec::with_capacity((n - 1) as usize);
        let mut cur = curve.gen;
        for k in 1..n {
            if let EcPoint::Affine(x, y) = cur {
                all_pts.push((x, y, k));
            }
            cur = curve.add(cur, curve.gen);
        }
        all_pts.sort_unstable_by_key(|&(x, y, _)| (x, y));

        // Full N-1 sequence (secondary Parseval verification)
        let full_lsb: Vec<i8> = all_pts
            .iter()
            .map(|&(_, _, k)| if (k & 1) == 1 { -1 } else { 1 })
            .collect();
        let full_msb: Vec<i8> = all_pts
            .iter()
            .map(|&(_, _, k)| if k > half_n { -1 } else { 1 })
            .collect();
        let full_lsb_dft = exact_dft_stats(&full_lsb);
        let full_msb_dft = exact_dft_stats(&full_msb);

        // Primary canonical-x sequence: one representative per x (y < p/2) ordered by x ascending
        let mut canon_lsb = Vec::with_capacity(half_n as usize);
        let mut canon_msb = Vec::with_capacity(half_n as usize);
        for &(x, y, k) in &all_pts {
            let _ = x;
            if y < p / 2 {
                canon_lsb.push(if (k & 1) == 1 { -1 } else { 1 });
                canon_msb.push(if k > half_n { -1 } else { 1 });
            }
        }
        let (cos_c, sin_c) = build_dft_twiddles(canon_lsb.len());
        let lsb_dft = exact_dft_stats_with_table(&canon_lsb, &cos_c, &sin_c);
        let msb_dft = exact_dft_stats_with_table(&canon_msb, &cos_c, &sin_c);

        // Matched random-permutation null (64 trials)
        let mut null_lsb_taus = Vec::with_capacity(cfg.perm_null_trials);
        let mut null_msb_taus = Vec::with_capacity(cfg.perm_null_trials);
        let mut perm_l = canon_lsb.clone();
        let mut perm_m = canon_msb.clone();
        for _ in 0..cfg.perm_null_trials {
            p_rng.shuffle(&mut perm_l);
            null_lsb_taus.push(exact_dft_stats_with_table(&perm_l, &cos_c, &sin_c).tau_max);
            p_rng.shuffle(&mut perm_m);
            null_msb_taus.push(exact_dft_stats_with_table(&perm_m, &cos_c, &sin_c).tau_max);
        }

        let mean_sd = |vals: &[f64]| -> (f64, f64) {
            let m = vals.iter().sum::<f64>() / vals.len() as f64;
            let var = vals.iter().map(|&v| (v - m) * (v - m)).sum::<f64>()
                / (vals.len() as f64 - 1.0);
            (m, var.sqrt().max(1e-12))
        };
        let (nl_m, nl_s) = mean_sd(&null_lsb_taus);
        let (nm_m, nm_s) = mean_sd(&null_msb_taus);
        let z_lsb_tau = (lsb_dft.tau_max - nl_m) / nl_s;
        let z_msb_tau = (msb_dft.tau_max - nm_m) / nm_s;

        records.push(Panel3ACurveRecord {
            p,
            a: curve.a,
            b: curve.b,
            order: n,
            m_x: canon_lsb.len(),
            lsb_dft,
            msb_dft,
            full_lsb_parseval_err: full_lsb_dft.parseval_err,
            full_msb_parseval_err: full_msb_dft.parseval_err,
            null_lsb_tau_mean: nl_m,
            null_lsb_tau_sd: nl_s,
            z_lsb_tau,
            null_msb_tau_mean: nm_m,
            null_msb_tau_sd: nm_s,
            z_msb_tau,
        });
    }

    let k = records.len();
    let kf = k as f64;
    let parseval_exact_count = records
        .iter()
        .filter(|r| {
            r.lsb_dft.parseval_err < 1e-10
                && r.msb_dft.parseval_err < 1e-10
                && r.full_lsb_parseval_err < 1e-10
                && r.full_msb_parseval_err < 1e-10
        })
        .count();
    let max_parseval_err = records
        .iter()
        .flat_map(|r| {
            [
                r.lsb_dft.parseval_err,
                r.msb_dft.parseval_err,
                r.full_lsb_parseval_err,
                r.full_msb_parseval_err,
            ]
        })
        .fold(0.0f64, f64::max);
    let heavy_char_count = records
        .iter()
        .filter(|r| r.lsb_dft.heavy_char_detected || r.msb_dft.heavy_char_detected)
        .count();

    let pooled_z_lsb_tau = records.iter().map(|r| r.z_lsb_tau).sum::<f64>() / kf.sqrt();
    let pooled_z_msb_tau = records.iter().map(|r| r.z_msb_tau).sum::<f64>() / kf.sqrt();
    let max_abs_pooled_z = pooled_z_lsb_tau.abs().max(pooled_z_msb_tau.abs());

    let log_n: Vec<f64> = records.iter().map(|r| (r.order as f64).log2()).collect();
    let log_msq_l: Vec<f64> = records.iter().map(|r| r.lsb_dft.m_sq.log2()).collect();
    let log_msq_m: Vec<f64> = records.iter().map(|r| r.msb_dft.m_sq.log2()).collect();
    let ols_msq_lsb = ols_fit(&log_n, &log_msq_l);
    let ols_msq_msb = ols_fit(&log_n, &log_msq_m);

    let mean_c_emp_lsb = records
        .iter()
        .map(|r| {
            let nf = r.order as f64;
            (r.lsb_dft.tau_max * r.lsb_dft.tau_max) * nf / nf.ln()
        })
        .sum::<f64>()
        / kf;
    let mean_c_emp_msb = records
        .iter()
        .map(|r| {
            let nf = r.order as f64;
            (r.msb_dft.tau_max * r.msb_dft.tau_max) * nf / nf.ln()
        })
        .sum::<f64>()
        / kf;

    Panel3ASummary {
        total_curves: k,
        parseval_exact_count,
        max_parseval_err,
        heavy_char_count,
        pooled_z_lsb_tau,
        pooled_z_msb_tau,
        max_abs_pooled_z,
        mean_c_emp_lsb,
        mean_c_emp_msb,
        ols_msq_lsb,
        ols_msq_msb,
        records,
    }
}

pub fn run_panel3b_and_4(
    cfg: &SeedConfig,
    c_emp_avg: f64,
) -> (Panel3BSummary, Panel4Summary) {
    let mut c_rng = SplitMix64::new(cfg.panel3b_curve_gen);
    let mut d_rng = SplitMix64::new(cfg.panel3b_data_rng);
    let mut m_rng = SplitMix64::new(cfg.panel3b_ml_rng);
    let mut h_rng = SplitMix64::new(cfg.panel3b_halving_rng);
    let mut rt_rng = SplitMix64::new(cfg.panel4_rho_targets);
    let mut r_rng = SplitMix64::new(cfg.panel4_rho_rng);

    let total_pts = cfg.train_size + cfg.test_size;
    let mut used_primes = HashSet::new();
    let mut p3b_records = Vec::with_capacity(cfg.panel3b_curve_bits.len());
    let mut p4_records = Vec::with_capacity(cfg.panel3b_curve_bits.len());

    let mut total_rho_solves = 0usize;
    let mut verified_rho_solves = 0usize;
    let mut max_rho_peak_bytes = 0usize;

    for &bits in &cfg.panel3b_curve_bits {
        let curve = loop {
            let c = sample_cold_curve_bits(bits, 0.75, &mut c_rng);
            if used_primes.insert(c.p) {
                break c;
            }
        };
        let n = curve.order;
        let half_n = (n - 1) / 2;

        // Sample 1,000 points with pairwise disjoint x-coordinates (disjoint {k, N-k})
        let mut used_pair = HashSet::with_capacity(total_pts * 2);
        let mut xs = Vec::with_capacity(total_pts);
        let mut y_lsb = Vec::with_capacity(total_pts);
        let mut y_msb = Vec::with_capacity(total_pts);

        while xs.len() < total_pts {
            let k = 1 + d_rng.next_range(n - 1);
            let canon_k = k.min(n - k);
            if !used_pair.insert(canon_k) {
                continue;
            }
            if let EcPoint::Affine(x, y) = curve.mul(k, curve.gen) {
                xs.push(build_coord_features(x, y, curve.p, bits, cfg.bit_feature_scale).to_vec());
                y_lsb.push((k & 1) as u8);
                y_msb.push(if k > half_n { 1 } else { 0 });
            }
        }

        let x_tr = &xs[..cfg.train_size];
        let x_te = &xs[cfg.train_size..];

        // Factor RBF Cholesky once per curve
        let rbf = RbfCholesky::build(x_tr, cfg.rbf_gamma_coord, cfg.rbf_lambda);

        // Predict LSB(k)
        let yl_tr = &y_lsb[..cfg.train_size];
        let yl_te = &y_lsb[cfg.train_size..];
        let mlp_l = Mlp2Layer::train(
            x_tr,
            yl_tr,
            cfg.mlp_hidden,
            cfg.mlp_epochs,
            cfg.mlp_lr,
            cfg.mlp_momentum,
            cfg.mlp_l2,
            cfg.mlp_batch_size,
            &mut m_rng,
        );
        let lsb_mlp = evaluate_predictions(&mlp_l.predict_batch(x_te), yl_te, 0.5);
        let alpha_l = rbf.solve_alpha(yl_tr);
        let lsb_rbf = evaluate_predictions(&rbf.predict_batch(&alpha_l, x_te), yl_te, 0.0);
        let lsb_knn =
            evaluate_predictions(&knn_predict_batch(x_tr, yl_tr, x_te, cfg.knn_k), yl_te, 0.5);

        // Predict MSB(k)
        let ym_tr = &y_msb[..cfg.train_size];
        let ym_te = &y_msb[cfg.train_size..];
        let mlp_m = Mlp2Layer::train(
            x_tr,
            ym_tr,
            cfg.mlp_hidden,
            cfg.mlp_epochs,
            cfg.mlp_lr,
            cfg.mlp_momentum,
            cfg.mlp_l2,
            cfg.mlp_batch_size,
            &mut m_rng,
        );
        let msb_mlp = evaluate_predictions(&mlp_m.predict_batch(x_te), ym_te, 0.5);
        let alpha_m = rbf.solve_alpha(ym_tr);
        let msb_rbf = evaluate_predictions(&rbf.predict_batch(&alpha_m, x_te), ym_te, 0.0);
        let msb_knn =
            evaluate_predictions(&knn_predict_batch(x_tr, ym_tr, x_te, cfg.knn_k), ym_te, 0.5);

        // Live ML-guided halving solver on a fresh cold target Q* = [k*]G
        let k_star = 2 + h_rng.next_range(n - 3);
        let q_star = curve.mul(k_star, curve.gen);

        // Noiseless oracle sanity check
        let mut oracle_k = k_star;
        let oracle_halving_solved = halving_solve_with_lsb(&curve, q_star, 1, |_pt| {
            let bit = (oracle_k & 1) as u8;
            oracle_k >>= 1;
            (bit, 1.0)
        }) == Some(k_star);

        // MLP-guided halving solver
        let mlp_halving_solved = halving_solve_with_lsb(
            &curve,
            q_star,
            cfg.halving_beam_candidates,
            |pt| match pt {
                EcPoint::Infinity => (0, 1.0),
                EcPoint::Affine(x, y) => {
                    let feat = build_coord_features(x, y, curve.p, bits, cfg.bit_feature_scale);
                    let prob = mlp_l.predict_prob(&feat);
                    (if prob >= 0.5 { 1 } else { 0 }, (prob - 0.5).abs())
                }
            },
        ) == Some(k_star);

        // RBF Kernel-guided halving solver
        let rbf_halving_solved = halving_solve_with_lsb(
            &curve,
            q_star,
            cfg.halving_beam_candidates,
            |pt| match pt {
                EcPoint::Infinity => (0, 1.0),
                EcPoint::Affine(x, y) => {
                    let feat = build_coord_features(x, y, curve.p, bits, cfg.bit_feature_scale);
                    let sc = rbf.predict_score(&alpha_l, &feat);
                    (if sc >= 0.0 { 1 } else { 0 }, sc.abs())
                }
            },
        ) == Some(k_star);

        p3b_records.push(Panel3BCurveRecord {
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order: n,
            bits,
            lsb_mlp,
            lsb_rbf,
            lsb_knn,
            msb_mlp,
            msb_rbf,
            msb_knn,
            oracle_halving_solved,
            mlp_halving_solved,
            rbf_halving_solved,
        });

        // Panel 4: Live W=16 negation Pollard rho (4 targets/curve)
        let mut steps_sum = 0.0;
        let mut ops_sum = 0.0;
        let mut wall_sum = 0.0;
        let mut curve_ver = 0usize;
        let mut curve_peak = 0usize;
        for _ in 0..cfg.targets_per_curve {
            let kt = 2 + rt_rng.next_range(n - 3);
            let qt = curve.mul(kt, curve.gen);
            let res = solve_pollard_rho_neg_w16(&curve, qt, kt, &mut r_rng);
            total_rho_solves += 1;
            if res.verified {
                verified_rho_solves += 1;
                curve_ver += 1;
            }
            steps_sum += res.steps as f64;
            ops_sum += res.ops30 as f64;
            wall_sum += res.wall_ms;
            curve_peak = curve_peak.max(res.peak_bytes);
            max_rho_peak_bytes = max_rho_peak_bytes.max(res.peak_bytes);
        }

        // Cross-check exact full-curve canonical-x DFT on 12b curves!
        let exact_12b_m_sq = if bits == 12 {
            let mut pts = Vec::with_capacity((n - 1) as usize);
            let mut cur = curve.gen;
            for k in 1..n {
                if let EcPoint::Affine(x, y) = cur {
                    if y < curve.p / 2 {
                        pts.push((x, if (k & 1) == 1 { -1i8 } else { 1i8 }));
                    }
                }
                cur = curve.add(cur, curve.gen);
            }
            pts.sort_unstable_by_key(|&(x, _)| x);
            let sig: Vec<i8> = pts.into_iter().map(|(_, v)| v).collect();
            Some(exact_dft_stats(&sig).m_sq)
        } else {
            None
        };

        let nf = n as f64;
        let sq_sample_bound = nf / (c_emp_avg * nf.ln());
        let mean_steps = steps_sum / cfg.targets_per_curve as f64;
        let ml_beats_rho = (mlp_halving_solved || rbf_halving_solved)
            && sq_sample_bound < mean_steps;

        p4_records.push(Panel4CurveRecord {
            p: curve.p,
            order: n,
            bits,
            rho_verified: curve_ver,
            rho_total: cfg.targets_per_curve,
            rho_mean_steps: mean_steps,
            rho_mean_ops30: ops_sum / cfg.targets_per_curve as f64,
            rho_mean_wall_ms: wall_sum / cfg.targets_per_curve as f64,
            rho_peak_bytes: curve_peak,
            sq_sample_bound,
            sq_to_rho_steps_ratio: sq_sample_bound / mean_steps,
            exact_12b_m_sq,
            ml_beats_rho,
        });
    }

    let k = p3b_records.len();
    let kf = k as f64;
    let learned_curves_any = p3b_records
        .iter()
        .filter(|r| {
            r.lsb_mlp.learned
                || r.lsb_rbf.learned
                || r.lsb_knn.learned
                || r.msb_mlp.learned
                || r.msb_rbf.learned
                || r.msb_knn.learned
        })
        .count();
    let max_abs_z_all = p3b_records
        .iter()
        .flat_map(|r| {
            [
                r.lsb_mlp.z_score.abs(),
                r.lsb_rbf.z_score.abs(),
                r.lsb_knn.z_score.abs(),
                r.msb_mlp.z_score.abs(),
                r.msb_rbf.z_score.abs(),
                r.msb_knn.z_score.abs(),
            ]
        })
        .fold(0.0f64, f64::max);

    let p3b_summary = Panel3BSummary {
        total_curves: k,
        total_targets: k * total_pts,
        learned_curves_any,
        oracle_halving_solved: p3b_records
            .iter()
            .filter(|r| r.oracle_halving_solved)
            .count(),
        mlp_halving_solved: p3b_records
            .iter()
            .filter(|r| r.mlp_halving_solved)
            .count(),
        rbf_halving_solved: p3b_records
            .iter()
            .filter(|r| r.rbf_halving_solved)
            .count(),
        max_abs_z_all,
        mean_acc_lsb_mlp: p3b_records.iter().map(|r| r.lsb_mlp.accuracy).sum::<f64>() / kf,
        mean_acc_lsb_rbf: p3b_records.iter().map(|r| r.lsb_rbf.accuracy).sum::<f64>() / kf,
        mean_acc_lsb_knn: p3b_records.iter().map(|r| r.lsb_knn.accuracy).sum::<f64>() / kf,
        mean_auc_lsb_mlp: p3b_records.iter().map(|r| r.lsb_mlp.roc_auc).sum::<f64>() / kf,
        mean_auc_lsb_rbf: p3b_records.iter().map(|r| r.lsb_rbf.roc_auc).sum::<f64>() / kf,
        mean_auc_lsb_knn: p3b_records.iter().map(|r| r.lsb_knn.roc_auc).sum::<f64>() / kf,
        mean_mi_lsb_mlp: p3b_records.iter().map(|r| r.lsb_mlp.mi_bc).sum::<f64>() / kf,
        mean_mi_lsb_rbf: p3b_records.iter().map(|r| r.lsb_rbf.mi_bc).sum::<f64>() / kf,
        mean_mi_lsb_knn: p3b_records.iter().map(|r| r.lsb_knn.mi_bc).sum::<f64>() / kf,
        mean_acc_msb_mlp: p3b_records.iter().map(|r| r.msb_mlp.accuracy).sum::<f64>() / kf,
        mean_acc_msb_rbf: p3b_records.iter().map(|r| r.msb_rbf.accuracy).sum::<f64>() / kf,
        mean_acc_msb_knn: p3b_records.iter().map(|r| r.msb_knn.accuracy).sum::<f64>() / kf,
        mean_auc_msb_mlp: p3b_records.iter().map(|r| r.msb_mlp.roc_auc).sum::<f64>() / kf,
        mean_auc_msb_rbf: p3b_records.iter().map(|r| r.msb_rbf.roc_auc).sum::<f64>() / kf,
        mean_auc_msb_knn: p3b_records.iter().map(|r| r.msb_knn.roc_auc).sum::<f64>() / kf,
        mean_mi_msb_mlp: p3b_records.iter().map(|r| r.msb_mlp.mi_bc).sum::<f64>() / kf,
        mean_mi_msb_rbf: p3b_records.iter().map(|r| r.msb_rbf.mi_bc).sum::<f64>() / kf,
        mean_mi_msb_knn: p3b_records.iter().map(|r| r.msb_knn.mi_bc).sum::<f64>() / kf,
        records: p3b_records,
    };

    let log_n: Vec<f64> = p4_records.iter().map(|r| (r.order as f64).log2()).collect();
    let log_steps: Vec<f64> = p4_records.iter().map(|r| r.rho_mean_steps.log2()).collect();
    let log_ops: Vec<f64> = p4_records.iter().map(|r| r.rho_mean_ops30.log2()).collect();
    let log_sq: Vec<f64> = p4_records.iter().map(|r| r.sq_sample_bound.log2()).collect();

    let b18: Vec<&Panel4CurveRecord> = p4_records.iter().filter(|r| r.bits == 18).collect();
    let b18_steps = b18.iter().map(|r| r.rho_mean_steps).sum::<f64>() / b18.len() as f64;
    let b18_sq = b18.iter().map(|r| r.sq_sample_bound).sum::<f64>() / b18.len() as f64;

    let p4_summary = Panel4Summary {
        total_curves: p4_records.len(),
        total_rho_solves,
        verified_rho_solves,
        max_rho_peak_bytes,
        ml_cold_solves: p3b_summary.mlp_halving_solved + p3b_summary.rbf_halving_solved,
        ml_beats_rho_count: p4_records.iter().filter(|r| r.ml_beats_rho).count(),
        ols_rho_steps: ols_fit(&log_n, &log_steps),
        ols_rho_ops30: ols_fit(&log_n, &log_ops),
        ols_sq_sample_bound: ols_fit(&log_n, &log_sq),
        bits_18_mean_rho_steps: b18_steps,
        bits_18_mean_sq_samples: b18_sq,
        bits_18_sq_vs_rho_ratio: b18_sq / b18_steps,
        records: p4_records,
    };

    (p3b_summary, p4_summary)
}

pub fn run_full_study(cfg: &SeedConfig) -> FullStudyResult {
    let t0 = Instant::now();
    let panel1 = run_panel1(cfg);
    let panel2 = run_panel2(cfg);
    let panel3a = run_panel3a(cfg);
    let c_emp_avg = 0.5 * (panel3a.mean_c_emp_lsb + panel3a.mean_c_emp_msb);
    let (panel3b, panel4) = run_panel3b_and_4(cfg, c_emp_avg);
    FullStudyResult {
        study_id: cfg.study_id.clone(),
        total_wall_s: t0.elapsed().as_secs_f64(),
        panel1,
        panel2,
        panel3a,
        panel3b,
        panel4,
    }
}

// ============================================================================
// 7. Zero-Dep Clean JSON Emitter
// ============================================================================

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"r2\": {:.6}, \"n\": {}}}",
        o.slope, o.intercept, o.ci95_low, o.ci95_high, o.r2, o.n
    )
}

fn fmt_eval(e: &EvalMetrics) -> String {
    format!(
        "{{\"acc\": {:.6}, \"auc\": {:.6}, \"z\": {:.4}, \"mi_bc\": {:.6}, \"learned\": {}}}",
        e.accuracy, e.roc_auc, e.z_score, e.mi_bc, e.learned
    )
}

pub fn render_results_json(res: &FullStudyResult) -> String {
    let mut s = String::with_capacity(65_536);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{}\",\n", res.study_id));
    s.push_str(&format!("  \"total_wall_s\": {:.6},\n", res.total_wall_s));

    // Panel 1 summary
    let p1 = &res.panel1;
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_primes\": {},\n", p1.total_primes));
    s.push_str(&format!("    \"passed_primes\": {},\n", p1.passed_primes));
    s.push_str(&format!("    \"total_learner_tasks\": {},\n", p1.total_learner_tasks));
    s.push_str(&format!("    \"passed_learner_tasks\": {},\n", p1.passed_learner_tasks));
    s.push_str(&format!("    \"min_acc_overall\": {:.6},\n", p1.min_acc_overall));
    s.push_str(&format!("    \"min_auc_overall\": {:.6},\n", p1.min_auc_overall));
    s.push_str(&format!("    \"mean_acc_disk_mlp\": {:.6},\n", p1.mean_acc_disk_mlp));
    s.push_str(&format!("    \"mean_acc_disk_rbf\": {:.6},\n", p1.mean_acc_disk_rbf));
    s.push_str(&format!("    \"mean_acc_disk_knn\": {:.6},\n", p1.mean_acc_disk_knn));
    s.push_str(&format!("    \"mean_auc_disk_mlp\": {:.6},\n", p1.mean_auc_disk_mlp));
    s.push_str(&format!("    \"mean_auc_disk_rbf\": {:.6},\n", p1.mean_auc_disk_rbf));
    s.push_str(&format!("    \"mean_auc_disk_knn\": {:.6},\n", p1.mean_auc_disk_knn));
    s.push_str(&format!("    \"mean_acc_mod_mlp\": {:.6},\n", p1.mean_acc_mod_mlp));
    s.push_str(&format!("    \"mean_acc_mod_rbf\": {:.6},\n", p1.mean_acc_mod_rbf));
    s.push_str(&format!("    \"mean_acc_mod_knn\": {:.6},\n", p1.mean_acc_mod_knn));
    s.push_str(&format!("    \"mean_auc_mod_mlp\": {:.6},\n", p1.mean_auc_mod_mlp));
    s.push_str(&format!("    \"mean_auc_mod_rbf\": {:.6},\n", p1.mean_auc_mod_rbf));
    s.push_str(&format!("    \"mean_auc_mod_knn\": {:.6}\n", p1.mean_auc_mod_knn));
    s.push_str("  },\n");

    // Panel 1 records
    s.push_str("  \"panel1_records\": [\n");
    for (i, r) in p1.records.iter().enumerate() {
        let comma = if i + 1 < p1.records.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"prime\": {}, \"bits\": {}, \"all_pass\": {}, \"disk_mlp\": {}, \"disk_rbf\": {}, \"disk_knn\": {}, \"mod_mlp\": {}, \"mod_rbf\": {}, \"mod_knn\": {}}}{}\n",
            r.prime,
            r.bits,
            r.all_pass,
            fmt_eval(&r.disk_mlp),
            fmt_eval(&r.disk_rbf),
            fmt_eval(&r.disk_knn),
            fmt_eval(&r.mod_mlp),
            fmt_eval(&r.mod_rbf),
            fmt_eval(&r.mod_knn),
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 summary
    let p2 = &res.panel2;
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_parities\": {},\n", p2.total_parities));
    s.push_str(&format!("    \"fwht_ortho_exact_count\": {},\n", p2.fwht_ortho_exact_count));
    s.push_str(&format!("    \"gf2_recovered_count\": {},\n", p2.gf2_recovered_count));
    s.push_str(&format!("    \"mlp_learned_count\": {},\n", p2.mlp_learned_count));
    s.push_str(&format!("    \"rbf_learned_count\": {},\n", p2.rbf_learned_count));
    s.push_str(&format!("    \"knn_learned_count\": {},\n", p2.knn_learned_count));
    s.push_str(&format!("    \"mean_acc_mlp\": {:.6},\n", p2.mean_acc_mlp));
    s.push_str(&format!("    \"mean_acc_rbf\": {:.6},\n", p2.mean_acc_rbf));
    s.push_str(&format!("    \"mean_acc_knn\": {:.6},\n", p2.mean_acc_knn));
    s.push_str(&format!("    \"mean_auc_mlp\": {:.6},\n", p2.mean_auc_mlp));
    s.push_str(&format!("    \"mean_auc_rbf\": {:.6},\n", p2.mean_auc_rbf));
    s.push_str(&format!("    \"mean_auc_knn\": {:.6}\n", p2.mean_auc_knn));
    s.push_str("  },\n");

    s.push_str("  \"panel2_records\": [\n");
    for (i, r) in p2.records.iter().enumerate() {
        let comma = if i + 1 < p2.records.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"n_dim\": {}, \"secret_s\": {}, \"weight\": {}, \"fwht_ortho_exact\": {}, \"fwht_zero_offdiag\": {}, \"gf2_recovered\": {}, \"gf2_test_acc\": {:.6}, \"gf2_bit_ops\": {}, \"mlp\": {}, \"rbf\": {}, \"knn\": {}}}{}\n",
            r.n_dim,
            r.secret_s,
            r.weight,
            r.fwht_ortho_exact,
            r.fwht_zero_offdiag,
            r.gf2_recovered,
            r.gf2_test_acc,
            r.gf2_bit_ops,
            fmt_eval(&r.mlp),
            fmt_eval(&r.rbf),
            fmt_eval(&r.knn),
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3A summary
    let p3a = &res.panel3a;
    s.push_str("  \"panel3a_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3a.total_curves));
    s.push_str(&format!("    \"parseval_exact_count\": {},\n", p3a.parseval_exact_count));
    s.push_str(&format!("    \"max_parseval_err\": {:.3e},\n", p3a.max_parseval_err));
    s.push_str(&format!("    \"heavy_char_count\": {},\n", p3a.heavy_char_count));
    s.push_str(&format!("    \"pooled_z_lsb_tau\": {:.6},\n", p3a.pooled_z_lsb_tau));
    s.push_str(&format!("    \"pooled_z_msb_tau\": {:.6},\n", p3a.pooled_z_msb_tau));
    s.push_str(&format!("    \"max_abs_pooled_z\": {:.6},\n", p3a.max_abs_pooled_z));
    s.push_str(&format!("    \"mean_c_emp_lsb\": {:.6},\n", p3a.mean_c_emp_lsb));
    s.push_str(&format!("    \"mean_c_emp_msb\": {:.6},\n", p3a.mean_c_emp_msb));
    s.push_str(&format!("    \"ols_msq_lsb\": {},\n", fmt_ols(&p3a.ols_msq_lsb)));
    s.push_str(&format!("    \"ols_msq_msb\": {}\n", fmt_ols(&p3a.ols_msq_msb)));
    s.push_str("  },\n");

    s.push_str("  \"panel3a_records\": [\n");
    for (i, r) in p3a.records.iter().enumerate() {
        let comma = if i + 1 < p3a.records.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"m_x\": {}, \"lsb_parseval\": {:.12}, \"msb_parseval\": {:.12}, \"lsb_tau_max\": {:.6}, \"msb_tau_max\": {:.6}, \"lsb_m_sq\": {:.4}, \"msb_m_sq\": {:.4}, \"null_lsb_tau_mean\": {:.6}, \"z_lsb_tau\": {:.4}, \"null_msb_tau_mean\": {:.6}, \"z_msb_tau\": {:.4}}}{}\n",
            r.p,
            r.a,
            r.b,
            r.order,
            r.m_x,
            r.lsb_dft.parseval_sum,
            r.msb_dft.parseval_sum,
            r.lsb_dft.tau_max,
            r.msb_dft.tau_max,
            r.lsb_dft.m_sq,
            r.msb_dft.m_sq,
            r.null_lsb_tau_mean,
            r.z_lsb_tau,
            r.null_msb_tau_mean,
            r.z_msb_tau,
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3B summary
    let p3b = &res.panel3b;
    s.push_str("  \"panel3b_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3b.total_curves));
    s.push_str(&format!("    \"total_targets\": {},\n", p3b.total_targets));
    s.push_str(&format!("    \"learned_curves_any\": {},\n", p3b.learned_curves_any));
    s.push_str(&format!("    \"oracle_halving_solved\": {},\n", p3b.oracle_halving_solved));
    s.push_str(&format!("    \"mlp_halving_solved\": {},\n", p3b.mlp_halving_solved));
    s.push_str(&format!("    \"rbf_halving_solved\": {},\n", p3b.rbf_halving_solved));
    s.push_str(&format!("    \"max_abs_z_all\": {:.6},\n", p3b.max_abs_z_all));
    s.push_str(&format!("    \"mean_acc_lsb_mlp\": {:.6},\n", p3b.mean_acc_lsb_mlp));
    s.push_str(&format!("    \"mean_acc_lsb_rbf\": {:.6},\n", p3b.mean_acc_lsb_rbf));
    s.push_str(&format!("    \"mean_acc_lsb_knn\": {:.6},\n", p3b.mean_acc_lsb_knn));
    s.push_str(&format!("    \"mean_auc_lsb_mlp\": {:.6},\n", p3b.mean_auc_lsb_mlp));
    s.push_str(&format!("    \"mean_auc_lsb_rbf\": {:.6},\n", p3b.mean_auc_lsb_rbf));
    s.push_str(&format!("    \"mean_auc_lsb_knn\": {:.6},\n", p3b.mean_auc_lsb_knn));
    s.push_str(&format!("    \"mean_mi_lsb_mlp\": {:.6},\n", p3b.mean_mi_lsb_mlp));
    s.push_str(&format!("    \"mean_mi_lsb_rbf\": {:.6},\n", p3b.mean_mi_lsb_rbf));
    s.push_str(&format!("    \"mean_mi_lsb_knn\": {:.6},\n", p3b.mean_mi_lsb_knn));
    s.push_str(&format!("    \"mean_acc_msb_mlp\": {:.6},\n", p3b.mean_acc_msb_mlp));
    s.push_str(&format!("    \"mean_acc_msb_rbf\": {:.6},\n", p3b.mean_acc_msb_rbf));
    s.push_str(&format!("    \"mean_acc_msb_knn\": {:.6},\n", p3b.mean_acc_msb_knn));
    s.push_str(&format!("    \"mean_auc_msb_mlp\": {:.6},\n", p3b.mean_auc_msb_mlp));
    s.push_str(&format!("    \"mean_auc_msb_rbf\": {:.6},\n", p3b.mean_auc_msb_rbf));
    s.push_str(&format!("    \"mean_auc_msb_knn\": {:.6},\n", p3b.mean_auc_msb_knn));
    s.push_str(&format!("    \"mean_mi_msb_mlp\": {:.6},\n", p3b.mean_mi_msb_mlp));
    s.push_str(&format!("    \"mean_mi_msb_rbf\": {:.6},\n", p3b.mean_mi_msb_rbf));
    s.push_str(&format!("    \"mean_mi_msb_knn\": {:.6}\n", p3b.mean_mi_msb_knn));
    s.push_str("  },\n");

    s.push_str("  \"panel3b_records\": [\n");
    for (i, r) in p3b.records.iter().enumerate() {
        let comma = if i + 1 < p3b.records.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"bits\": {}, \"oracle_halving_solved\": {}, \"mlp_halving_solved\": {}, \"rbf_halving_solved\": {}, \"lsb_mlp\": {}, \"lsb_rbf\": {}, \"lsb_knn\": {}, \"msb_mlp\": {}, \"msb_rbf\": {}, \"msb_knn\": {}}}{}\n",
            r.p,
            r.a,
            r.b,
            r.order,
            r.bits,
            r.oracle_halving_solved,
            r.mlp_halving_solved,
            r.rbf_halving_solved,
            fmt_eval(&r.lsb_mlp),
            fmt_eval(&r.lsb_rbf),
            fmt_eval(&r.lsb_knn),
            fmt_eval(&r.msb_mlp),
            fmt_eval(&r.msb_rbf),
            fmt_eval(&r.msb_knn),
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 4 summary
    let p4 = &res.panel4;
    s.push_str("  \"panel4_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p4.total_curves));
    s.push_str(&format!("    \"total_rho_solves\": {},\n", p4.total_rho_solves));
    s.push_str(&format!("    \"verified_rho_solves\": {},\n", p4.verified_rho_solves));
    s.push_str(&format!("    \"max_rho_peak_bytes\": {},\n", p4.max_rho_peak_bytes));
    s.push_str(&format!("    \"ml_cold_solves\": {},\n", p4.ml_cold_solves));
    s.push_str(&format!("    \"ml_beats_rho_count\": {},\n", p4.ml_beats_rho_count));
    s.push_str(&format!("    \"ols_rho_steps\": {},\n", fmt_ols(&p4.ols_rho_steps)));
    s.push_str(&format!("    \"ols_rho_ops30\": {},\n", fmt_ols(&p4.ols_rho_ops30)));
    s.push_str(&format!("    \"ols_sq_sample_bound\": {},\n", fmt_ols(&p4.ols_sq_sample_bound)));
    s.push_str(&format!("    \"bits_18_mean_rho_steps\": {:.4},\n", p4.bits_18_mean_rho_steps));
    s.push_str(&format!("    \"bits_18_mean_sq_samples\": {:.4},\n", p4.bits_18_mean_sq_samples));
    s.push_str(&format!("    \"bits_18_sq_vs_rho_ratio\": {:.4}\n", p4.bits_18_sq_vs_rho_ratio));
    s.push_str("  },\n");

    s.push_str("  \"panel4_records\": [\n");
    for (i, r) in p4.records.iter().enumerate() {
        let comma = if i + 1 < p4.records.len() { "," } else { "" };
        let exact12 = match r.exact_12b_m_sq {
            Some(v) => format!("{v:.4}"),
            None => "null".to_string(),
        };
        s.push_str(&format!(
            "    {{\"p\": {}, \"order\": {}, \"bits\": {}, \"rho_verified\": {}, \"rho_total\": {}, \"rho_mean_steps\": {:.4}, \"rho_mean_ops30\": {:.2}, \"rho_mean_wall_ms\": {:.4}, \"rho_peak_bytes\": {}, \"sq_sample_bound\": {:.4}, \"sq_to_rho_steps_ratio\": {:.4}, \"exact_12b_m_sq\": {}, \"ml_beats_rho\": {}}}{}\n",
            r.p,
            r.order,
            r.bits,
            r.rho_verified,
            r.rho_total,
            r.rho_mean_steps,
            r.rho_mean_ops30,
            r.rho_mean_wall_ms,
            r.rho_peak_bytes,
            r.sq_sample_bound,
            r.sq_to_rho_steps_ratio,
            exact12,
            r.ml_beats_rho,
            comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

// ============================================================================
// 8. Release Unit Tests (< 1 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fwht_exact_orthogonality_and_gf2_solve() {
        let n = 10usize;
        let domain = 1usize << n;
        let s: u32 = 0b1010101100;
        let mut chi = vec![0i64; domain];
        for (x, slot) in chi.iter_mut().enumerate() {
            *slot = if (((x as u32) & s).count_ones() & 1) == 0 { 1 } else { -1 };
        }
        fwht_int(&mut chi);
        for (t, &v) in chi.iter().enumerate() {
            if t == s as usize {
                assert_eq!(v, domain as i64);
            } else {
                assert_eq!(v, 0);
            }
        }
        let mut rng = SplitMix64::new(42);
        let mut xs: Vec<u32> = (0..domain as u32).collect();
        rng.shuffle(&mut xs);
        let tr = &xs[..64];
        let ys: Vec<u8> = tr.iter().map(|&x| ((x & s).count_ones() & 1) as u8).collect();
        let (s_rec, _) = gf2_solve_parity(n, tr, &ys).expect("full rank");
        assert_eq!(s_rec, s);
    }

    #[test]
    fn test_dft_parseval_exact_conservation() {
        let mut rng = SplitMix64::new(777);
        let sig: Vec<i8> = (0..137)
            .map(|_| if (rng.next_u64() & 1) == 0 { 1 } else { -1 })
            .collect();
        let st = exact_dft_stats(&sig);
        assert!(st.parseval_err < 1e-12, "parseval_err = {}", st.parseval_err);
        assert!(st.tau_max > 0.0 && st.tau_max <= 1.0);
    }

    #[test]
    fn test_ml_learners_positive_control_disk() {
        let mut rng = SplitMix64::new(12345);
        let p = 4093u64;
        let bits = 12u32;
        let mut xs = Vec::with_capacity(500);
        let mut ys = Vec::with_capacity(500);
        for _ in 0..500 {
            let x = rng.next_range(p);
            let y = rng.next_range(p);
            xs.push(build_coord_features(x, y, p, bits, 0.35).to_vec());
            let dx = x as f64 / p as f64 - 0.5;
            let dy = y as f64 / p as f64 - 0.5;
            ys.push(if dx * dx + dy * dy < 0.39894 * 0.39894 { 1 } else { 0 });
        }
        let x_tr = &xs[..350];
        let y_tr = &ys[..350];
        let x_te = &xs[350..];
        let y_te = &ys[350..];

        let mlp = Mlp2Layer::train(x_tr, y_tr, 24, 140, 0.08, 0.9, 1e-4, 32, &mut rng);
        let em = evaluate_predictions(&mlp.predict_batch(x_te), y_te, 0.5);
        assert!(em.accuracy >= 0.90 && em.roc_auc >= 0.95, "mlp={em:?}");

        let rbf = RbfCholesky::build(x_tr, 1.5, 0.05);
        let alpha = rbf.solve_alpha(y_tr);
        let er = evaluate_predictions(&rbf.predict_batch(&alpha, x_te), y_te, 0.0);
        assert!(er.accuracy >= 0.90 && er.roc_auc >= 0.95, "rbf={er:?}");

        let ek = evaluate_predictions(&knn_predict_batch(x_tr, y_tr, x_te, 7), y_te, 0.5);
        assert!(ek.accuracy >= 0.90 && ek.roc_auc >= 0.95, "knn={ek:?}");
    }

    #[test]
    fn test_curve_group_law_halving_and_rho() {
        let mut rng = SplitMix64::new(9999);
        let curve = sample_cold_curve_bits(12, 0.75, &mut rng);
        assert!(is_prime_u64(curve.p));
        assert!(is_prime_u64(curve.order));
        assert_ne!(curve.p, curve.order);
        assert_eq!(curve.mul(curve.order, curve.gen), EcPoint::Infinity);

        let k_true = 1337 % (curve.order - 2) + 2;
        let q = curve.mul(k_true, curve.gen);

        let mut ok_k = k_true;
        let rec = halving_solve_with_lsb(&curve, q, 1, |_| {
            let b = (ok_k & 1) as u8;
            ok_k >>= 1;
            (b, 1.0)
        });
        assert_eq!(rec, Some(k_true));

        let rho = solve_pollard_rho_neg_w16(&curve, q, k_true, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, k_true);
        assert!(rho.peak_bytes < 1024);
    }

    #[test]
    fn test_ols_fit_exact_line() {
        let xs = vec![10.0, 12.0, 14.0, 16.0, 18.0];
        let ys: Vec<f64> = xs.iter().map(|&x| 0.5 * x + 1.25).collect();
        let fit = ols_fit(&xs, &ys);
        assert!((fit.slope - 0.5).abs() < 1e-12);
        assert!((fit.intercept - 1.25).abs() < 1e-12);
        assert!((fit.r2 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_seed_config_parses_manifest() {
        let manifest = include_str!("../../SEEDS.json");
        let cfg = SeedConfig::from_json_str(manifest).expect("valid SEEDS.json");
        assert_eq!(cfg.panel1_prime_bits.len(), 24);
        assert_eq!(cfg.panel2_parity_dims.len(), 16);
        assert_eq!(cfg.panel3a_target_primes.len(), 16);
        assert_eq!(cfg.panel3b_curve_bits.len(), 28);
    }
}
