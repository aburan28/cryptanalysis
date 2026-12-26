#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Hash Mixing
// ============================================================================

#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline(always)]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        mix64(self.state)
    }

    #[inline(always)]
    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[inline(always)]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

// ============================================================================
// 2. Minimal Zero-Dependency SEEDS.json Parser
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub stream_p1_curve_gen: u64,
    pub stream_p1_starts: u64,
    pub stream_p1_walk_tables: u64,
    pub stream_p2_curve_gen: u64,
    pub stream_p2_targets: u64,
    pub stream_p2_walk_tables: u64,
    pub stream_p3_vow_tuned: u64,
    pub stream_p3_vow_sparse: u64,
    pub stream_p3_golden_contrast: u64,
    pub walk_branches_r: usize,
    pub p1_curve_bits: Vec<u32>,
    pub p1_starts_per_curve: usize,
    pub p1_nivasch_ks: Vec<usize>,
    pub p1_dp_target_ratio: f64,
    pub p2_curve_bits: Vec<u32>,
    pub p2_targets_per_curve: usize,
    pub p2_nivasch_ks: Vec<usize>,
    pub p2_dp_target_ratio: f64,
    pub p3_processors_m: Vec<usize>,
    pub p3_tuned_targets_per_curve: usize,
    pub p3_tuned_dp_tail_budget: f64,
    pub p3_sparse_curve_indices: Vec<usize>,
    pub p3_sparse_targets_per_curve: usize,
    pub p3_sparse_dp_bits: u32,
    pub p3_golden_domain_bits: Vec<u32>,
    pub p3_golden_trials_per_bit: usize,
}

fn find_json_value<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .ok_or_else(|| format!("missing JSON key {key}"))?;
    let after = &text[pos + pat.len()..];
    let colon = after
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    Ok(after[colon + 1..].trim_start())
}

fn parse_json_str(text: &str, key: &str) -> Result<String, String> {
    let rest = find_json_value(text, key)?;
    let rest = rest
        .strip_prefix('"')
        .ok_or_else(|| format!("expected string for {key}"))?;
    let end = rest
        .find('"')
        .ok_or_else(|| format!("unterminated string for {key}"))?;
    Ok(rest[..end].to_string())
}

fn parse_json_u64(text: &str, key: &str) -> Result<u64, String> {
    let rest = find_json_value(text, key)?;
    let tok: String = rest
        .chars()
        .take_while(|c| c.is_ascii_digit())
        .collect();
    tok.parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn parse_json_f64(text: &str, key: &str) -> Result<f64, String> {
    let rest = find_json_value(text, key)?;
    let tok: String = rest
        .chars()
        .take_while(|c| c.is_ascii_digit() || *c == '.' || *c == '-' || *c == 'e' || *c == 'E')
        .collect();
    tok.parse::<f64>()
        .map_err(|e| format!("bad f64 for {key}: {e}"))
}

fn parse_json_u64_array(text: &str, key: &str) -> Result<Vec<u64>, String> {
    let rest = find_json_value(text, key)?;
    let rest = rest
        .strip_prefix('[')
        .ok_or_else(|| format!("expected '[' for {key}"))?;
    let end = rest
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
    let inner = &rest[..end];
    let mut out = Vec::new();
    for part in inner.split(',') {
        let s = part.trim();
        if !s.is_empty() {
            out.push(
                s.parse::<u64>()
                    .map_err(|e| format!("bad array element in {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

fn slice_object<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let rest = find_json_value(text, key)?;
    let rest = rest
        .strip_prefix('{')
        .ok_or_else(|| format!("expected '{{' for {key}"))?;
    let mut depth = 1usize;
    for (i, ch) in rest.char_indices() {
        match ch {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    return Ok(&rest[..i]);
                }
            }
            _ => {}
        }
    }
    Err(format!("unclosed object {key}"))
}

impl SeedsConfig {
    pub fn parse(text: &str) -> Result<Self, String> {
        let streams = slice_object(text, "streams")?;
        let p1 = slice_object(text, "panel1_params")?;
        let p2 = slice_object(text, "panel2_params")?;
        let p3 = slice_object(text, "panel3_params")?;

        Ok(Self {
            study_id: parse_json_str(text, "study_id")?,
            master_seed: parse_json_u64(text, "master_seed")?,
            stream_p1_curve_gen: parse_json_u64(streams, "panel1_curve_gen")?,
            stream_p1_starts: parse_json_u64(streams, "panel1_starts")?,
            stream_p1_walk_tables: parse_json_u64(streams, "panel1_walk_tables")?,
            stream_p2_curve_gen: parse_json_u64(streams, "panel2_curve_gen")?,
            stream_p2_targets: parse_json_u64(streams, "panel2_targets")?,
            stream_p2_walk_tables: parse_json_u64(streams, "panel2_walk_tables")?,
            stream_p3_vow_tuned: parse_json_u64(streams, "panel3_vow_tuned")?,
            stream_p3_vow_sparse: parse_json_u64(streams, "panel3_vow_sparse")?,
            stream_p3_golden_contrast: parse_json_u64(streams, "panel3_golden_contrast")?,
            walk_branches_r: parse_json_u64(text, "walk_branches_r")? as usize,
            p1_curve_bits: parse_json_u64_array(text, "panel1_curve_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p1_starts_per_curve: parse_json_u64(p1, "starts_per_curve")? as usize,
            p1_nivasch_ks: parse_json_u64_array(p1, "nivasch_ks")?
                .into_iter()
                .map(|v| v as usize)
                .collect(),
            p1_dp_target_ratio: parse_json_f64(p1, "dp_target_ratio")?,
            p2_curve_bits: parse_json_u64_array(text, "panel2_curve_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p2_targets_per_curve: parse_json_u64(p2, "targets_per_curve")? as usize,
            p2_nivasch_ks: parse_json_u64_array(p2, "nivasch_ks")?
                .into_iter()
                .map(|v| v as usize)
                .collect(),
            p2_dp_target_ratio: parse_json_f64(p2, "dp_target_ratio")?,
            p3_processors_m: parse_json_u64_array(p3, "processors_m")?
                .into_iter()
                .map(|v| v as usize)
                .collect(),
            p3_tuned_targets_per_curve: parse_json_u64(p3, "tuned_targets_per_curve")? as usize,
            p3_tuned_dp_tail_budget: parse_json_f64(p3, "tuned_dp_tail_budget")?,
            p3_sparse_curve_indices: parse_json_u64_array(p3, "sparse_curve_indices")?
                .into_iter()
                .map(|v| v as usize)
                .collect(),
            p3_sparse_targets_per_curve: parse_json_u64(p3, "sparse_targets_per_curve")? as usize,
            p3_sparse_dp_bits: parse_json_u64(p3, "sparse_dp_bits")? as u32,
            p3_golden_domain_bits: parse_json_u64_array(p3, "golden_domain_bits")?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            p3_golden_trials_per_bit: parse_json_u64(p3, "golden_trials_per_bit")? as usize,
        })
    }
}

// ============================================================================
// 3. Exact Prime-Field & Modular Arithmetic
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    #[inline(always)]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline(always)]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline(always)]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline(always)]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

/// Exact modular inverse via extended Euclidean algorithm. Returns None if gcd(a, m) != 1.
#[inline]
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

/// Deterministic Miller-Rabin primality test exact for all u64.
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    let bases = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &bases {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

/// Tonelli-Shanks modular square root mod odd prime p.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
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

// ============================================================================
// 4. Short-Weierstrass Prime-Order Elliptic Curve E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Pt {
    pub x: u32,
    pub y: u32,
    pub inf: bool,
}

impl Pt {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };

    #[inline(always)]
    pub fn new(x: u32, y: u32) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Pt,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Pt) -> bool {
        if pt.inf {
            return true;
        }
        let x = pt.x as u64;
        let y = pt.y as u64;
        let lhs = mul_mod(y, y, self.p);
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    #[inline(always)]
    pub fn neg(&self, pt: Pt) -> Pt {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Pt::new(pt.x, (self.p - pt.y as u64) as u32)
        }
    }

    /// Canonical <-1>-quotient representative: y <= p / 2. Returns (canon_pt, flipped).
    #[inline(always)]
    pub fn canon(&self, pt: Pt) -> (Pt, bool) {
        if pt.inf || (pt.y as u64) <= self.p / 2 {
            (pt, false)
        } else {
            (Pt::new(pt.x, (self.p - pt.y as u64) as u32), true)
        }
    }

    #[inline]
    pub fn double_counted(&self, pt: Pt, ops: &mut OpCounter) -> Pt {
        if pt.inf || pt.y == 0 {
            return Pt::INF;
        }
        let p = self.p;
        let x = pt.x as u64;
        let y = pt.y as u64;
        let x2 = mul_mod(x, x, p);
        let num = add_mod(add_mod(add_mod(x2, x2, p), x2, p), self.a, p);
        let den = add_mod(y, y, p);
        let Some(inv) = inv_mod(den, p) else {
            return Pt::INF;
        };
        let lam = mul_mod(num, inv, p);
        let lam2 = mul_mod(lam, lam, p);
        let x3 = sub_mod(sub_mod(lam2, x, p), x, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, p), p), y, p);
        ops.fmul += 4;
        ops.finv += 1;
        Pt::new(x3 as u32, y3 as u32)
    }

    #[inline]
    pub fn add_counted(&self, p1: Pt, p2: Pt, ops: &mut OpCounter) -> Pt {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double_counted(p1, ops);
            }
            return Pt::INF;
        }
        let p = self.p;
        let x1 = p1.x as u64;
        let y1 = p1.y as u64;
        let x2 = p2.x as u64;
        let y2 = p2.y as u64;
        let dx = sub_mod(x2, x1, p);
        let dy = sub_mod(y2, y1, p);
        let Some(inv) = inv_mod(dx, p) else {
            return Pt::INF;
        };
        let lam = mul_mod(dy, inv, p);
        let lam2 = mul_mod(lam, lam, p);
        let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
        ops.fmul += 3;
        ops.finv += 1;
        Pt::new(x3 as u32, y3 as u32)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Pt) -> Pt {
        let mut acc = Pt::INF;
        let mut dummy = OpCounter::default();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, &mut dummy);
            }
            k >>= 1;
            if k > 0 {
                base = self.double_counted(base, &mut dummy);
            }
        }
        acc
    }

    pub fn quotient_size(&self) -> u64 {
        (self.order - 1) / 2 + 1
    }
}

/// Find exact prime order N = #E(F_p) inside the Hasse interval via BSGS.
fn find_prime_order_hasse(p: u64, a: u64, b: u64, g: Pt) -> Option<u64> {
    let tmp = Curve {
        bits: 64 - p.leading_zeros(),
        p,
        a,
        b,
        order: 0,
        g,
    };
    let two_sqrt_p = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(two_sqrt_p).max(2);
    let hi = p + 1 + two_sqrt_p;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    let mut baby: HashMap<u32, Vec<(u32, u64)>> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Pt::INF;
    let mut dummy = OpCounter::default();
    for j in 0..=m {
        if cur.inf {
            baby.entry(u32::MAX).or_default().push((u32::MAX, j));
        } else {
            baby.entry(cur.x).or_default().push((cur.y, j));
        }
        cur = tmp.add_counted(cur, g, &mut dummy);
    }

    // Giant steps: [lo + i*m]G == -[j]G  =>  [lo + i*m + j]G == O
    let step_m = tmp.scalar_mul(m, g);
    let mut giant = tmp.scalar_mul(lo, g);
    let steps = (width / m) + 2;
    let mut candidates = Vec::new();
    for i in 0..=steps {
        let neg_g = tmp.neg(giant);
        let key = if neg_g.inf { u32::MAX } else { neg_g.x };
        let val_y = if neg_g.inf { u32::MAX } else { neg_g.y };
        if let Some(entries) = baby.get(&key) {
            for &(by, j) in entries {
                if by == val_y {
                    let n_cand = lo + i * m + j;
                    if n_cand >= lo && n_cand <= hi {
                        candidates.push(n_cand);
                    }
                }
            }
        }
        giant = tmp.add_counted(giant, step_m, &mut dummy);
    }
    candidates.sort_unstable();
    candidates.dedup();

    // Hasse uniqueness: if N is prime, N in [lo, hi], N > hi / 2, and [N]G == O with G != O,
    // then N divides #E(F_p) and 2*N > hi >= #E(F_p), so #E(F_p) == N identically!
    candidates.into_iter().find(|&n_cand| {
        n_cand > hi / 2 && is_prime_u64(n_cand) && n_cand != p && tmp.scalar_mul(n_cand, g).inf
    })
}

pub fn generate_prime_order_curve(bits: u32, rng: &mut Rng64) -> Curve {
    let lo_p = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let mut p = lo_p + rng.next_range(span);
        p |= 1;
        if p < 41 || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..128 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            // Find a non-identity point G on E(F_p)
            let mut g_opt = None;
            for _ in 0..32 {
                let x = rng.next_range(p);
                let rhs = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
                    b,
                    p,
                );
                if let Some(y) = sqrt_mod(rhs, p) {
                    if y != 0 {
                        g_opt = Some(Pt::new(x as u32, y as u32));
                        break;
                    }
                }
            }
            let Some(g) = g_opt else {
                continue;
            };
            if let Some(order) = find_prime_order_hasse(p, a, b, g) {
                let c = Curve {
                    bits,
                    p,
                    a,
                    b,
                    order,
                    g,
                };
                debug_assert!(c.is_on_curve(g));
                debug_assert!(c.scalar_mul(order, g).inf);
                return c;
            }
        }
    }
}

// ============================================================================
// 5. Shared r=32 <-1>-Quotiented Walk Engine with Canonical escape_full
// ============================================================================

#[derive(Clone, Debug)]
pub struct WalkSpec<'a> {
    pub curve: &'a Curve,
    pub q_pt: Pt,
    pub add_pts: [Pt; 32],
    pub add_a: [u64; 32],
    pub add_b: [u64; 32],
    pub branch_salt: u64,
}

impl<'a> WalkSpec<'a> {
    pub fn build(curve: &'a Curve, q_pt: Pt, seed: u64) -> Self {
        let mut rng = Rng64::new(seed);
        let mut add_pts = [Pt::INF; 32];
        let mut add_a = [0u64; 32];
        let mut add_b = [0u64; 32];
        for i in 0..32 {
            loop {
                let ua = 1 + rng.next_range(curve.order - 1);
                let vb = 1 + rng.next_range(curve.order - 1);
                let mut dummy = OpCounter::default();
                let pt = curve.add_counted(
                    curve.scalar_mul(ua, curve.g),
                    curve.scalar_mul(vb, q_pt),
                    &mut dummy,
                );
                if !pt.inf {
                    add_pts[i] = pt;
                    add_a[i] = ua;
                    add_b[i] = vb;
                    break;
                }
            }
        }
        let branch_salt = rng.next_u64();
        Self {
            curve,
            q_pt,
            add_pts,
            add_a,
            add_b,
            branch_salt,
        }
    }

    #[inline(always)]
    pub fn branch_idx(&self, x: u32) -> usize {
        (mix64((x as u64) ^ self.branch_salt) & 31) as usize
    }

    pub fn make_start(&self, a0: u64, b0: u64) -> WalkState {
        let mut dummy = OpCounter::default();
        let raw = self.curve.add_counted(
            self.curve.scalar_mul(a0, self.curve.g),
            self.curve.scalar_mul(b0, self.q_pt),
            &mut dummy,
        );
        let (pt, flipped) = self.curve.canon(raw);
        let a = if flipped && a0 != 0 {
            self.curve.order - a0
        } else {
            a0
        };
        let b = if flipped && b0 != 0 {
            self.curve.order - b0
        } else {
            b0
        };
        WalkState::from_point(pt, a, b)
    }

    pub fn random_start(&self, rng: &mut Rng64) -> WalkState {
        loop {
            let a0 = 1 + rng.next_range(self.curve.order - 1);
            let b0 = 1 + rng.next_range(self.curve.order - 1);
            let st = self.make_start(a0, b0);
            if !st.pt.inf {
                return st;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct WalkState {
    pub pt: Pt,
    pub a: u64,
    pub b: u64,
    ring_x: [u32; 16],
    ring_b: [u64; 16],
    ring_pos: usize,
    ring_len: usize,
    escape_min_x: Option<u32>,
}

impl WalkState {
    pub fn from_point(pt: Pt, a: u64, b: u64) -> Self {
        let mut ring_x = [0u32; 16];
        let mut ring_b = [0u64; 16];
        ring_x[0] = pt.x;
        ring_b[0] = b;
        Self {
            pt,
            a,
            b,
            ring_x,
            ring_b,
            ring_pos: 1,
            ring_len: 1,
            escape_min_x: None,
        }
    }

    #[inline(always)]
    fn push_ring(&mut self, x: u32, b: u64) {
        self.ring_x[self.ring_pos] = x;
        self.ring_b[self.ring_pos] = b;
        self.ring_pos = (self.ring_pos + 1) & 15;
        if self.ring_len < 16 {
            self.ring_len += 1;
        }
    }

    /// Apply one deterministic `F_32` step with canonical `escape_full`.
    /// Returns `true` if an escape doubling/alt-step was invoked.
    #[inline]
    pub fn step(&mut self, spec: &WalkSpec<'_>, ops: &mut OpCounter) -> bool {
        let curve = spec.curve;
        let ord = curve.order;

        // If walking along a detected fruitless short cycle to its canonical minimum-x vertex:
        if let Some(target_x) = self.escape_min_x {
            if self.pt.x == target_x {
                self.escape_min_x = None;
                self.ring_pos = 0;
                self.ring_len = 0;
                self.do_escape_double(spec, ops);
                self.push_ring(self.pt.x, self.b);
                return true;
            }
            // Advance one stateless step along the short cycle without re-triggering ring scan.
            let b_idx = spec.branch_idx(self.pt.x);
            let raw = curve.add_counted(self.pt, spec.add_pts[b_idx], ops);
            let mut na = add_mod(self.a, spec.add_a[b_idx], ord);
            let mut nb = add_mod(self.b, spec.add_b[b_idx], ord);
            let (cp, flipped) = curve.canon(raw);
            if flipped {
                na = if na == 0 { 0 } else { ord - na };
                nb = if nb == 0 { 0 } else { ord - nb };
            }
            if (flipped && spec.branch_idx(cp.x) == b_idx) || cp.inf || cp.x == self.pt.x {
                self.escape_min_x = None;
                self.ring_pos = 0;
                self.ring_len = 0;
                self.do_escape_double(spec, ops);
                self.push_ring(self.pt.x, self.b);
                return true;
            }
            self.pt = cp;
            self.a = na;
            self.b = nb;
            return false;
        }

        // Standard step: P + R_b -> canon
        let b_idx = spec.branch_idx(self.pt.x);
        let raw = curve.add_counted(self.pt, spec.add_pts[b_idx], ops);
        let mut na = add_mod(self.a, spec.add_a[b_idx], ord);
        let mut nb = add_mod(self.b, spec.add_b[b_idx], ord);
        let (cp, flipped) = curve.canon(raw);
        if flipped {
            na = if na == 0 { 0 } else { ord - na };
            nb = if nb == 0 { 0 } else { ord - nb };
        }

        // Stateless 2-cycle escape (100% deterministic function of P alone).
        if (flipped && spec.branch_idx(cp.x) == b_idx) || cp.inf || cp.x == self.pt.x {
            self.do_escape_double(spec, ops);
            self.push_ring(self.pt.x, self.b);
            return true;
        }

        // Fruitless short-cycle check (3..16-cycle with db == 0 mod N):
        // Escape deterministically at the canonical minimum-x vertex of the cycle.
        let mut short_cycle_dist = None;
        for dist in 1..=self.ring_len {
            let idx = (self.ring_pos + 16 - dist) & 15;
            if self.ring_x[idx] == cp.x && self.ring_b[idx] == nb {
                short_cycle_dist = Some(dist);
                break;
            }
        }
        if let Some(dist) = short_cycle_dist {
            let mut min_x = cp.x;
            for k in 1..=dist {
                let idx = (self.ring_pos + 16 - k) & 15;
                if self.ring_x[idx] < min_x {
                    min_x = self.ring_x[idx];
                }
            }
            self.pt = cp;
            self.a = na;
            self.b = nb;
            self.escape_min_x = Some(min_x);
            return false;
        }

        self.pt = cp;
        self.a = na;
        self.b = nb;
        self.push_ring(cp.x, nb);
        false
    }

    #[inline]
    fn do_escape_double(&mut self, spec: &WalkSpec<'_>, ops: &mut OpCounter) {
        let curve = spec.curve;
        let ord = curve.order;
        let d_raw = curve.double_counted(self.pt, ops);
        let mut na = add_mod(self.a, self.a, ord);
        let mut nb = add_mod(self.b, self.b, ord);
        let (cd, dflip) = curve.canon(d_raw);
        if dflip {
            na = if na == 0 { 0 } else { ord - na };
            nb = if nb == 0 { 0 } else { ord - nb };
        }
        if !cd.inf {
            self.pt = cd;
            self.a = na;
            self.b = nb;
            return;
        }
        // Fallback when 2*P == O: add next branch deterministically.
        let alt_idx = (spec.branch_idx(self.pt.x) + 1) & 31;
        let alt_raw = curve.add_counted(self.pt, spec.add_pts[alt_idx], ops);
        let mut aa = add_mod(self.a, spec.add_a[alt_idx], ord);
        let mut ab = add_mod(self.b, spec.add_b[alt_idx], ord);
        let (ca, aflip) = curve.canon(alt_raw);
        if aflip {
            aa = if aa == 0 { 0 } else { ord - aa };
            ab = if ab == 0 { 0 } else { ord - ab };
        }
        self.pt = ca;
        self.a = aa;
        self.b = ab;
    }
}

/// Cryptographically verify a candidate collision (a1, b1) vs (a2, b2) at identical canonical point.
#[inline]
pub fn recover_and_verify_key(
    curve: &Curve,
    q_pt: Pt,
    a1: u64,
    b1: u64,
    a2: u64,
    b2: u64,
) -> Option<u64> {
    let ord = curve.order;
    let db = sub_mod(b2, b1, ord);
    if db == 0 {
        return None;
    }
    let da = sub_mod(a1, a2, ord);
    let inv_db = inv_mod(db, ord)?;
    let k_rec = mul_mod(da, inv_db, ord);
    if curve.scalar_mul(k_rec, curve.g) == q_pt {
        Some(k_rec)
    } else {
        None
    }
}

// ============================================================================
// 6. All Five Classical Cycle-Finding & Parallel Collision-Search Engines
// ============================================================================

#[derive(Clone, Debug)]
pub struct OracleResult {
    pub lambda: u64,
    pub mu: u64,
    pub rho: u64,
    pub escape_steps: u64,
    pub ops30: u64,
    pub k_rec: u64,
    pub verified: bool,
}

pub fn solve_oracle(spec: &WalkSpec<'_>, start: &WalkState) -> Option<OracleResult> {
    let mut cur = start.clone();
    let mut ops = OpCounter::default();
    let mut seen: HashMap<u32, (u64, u64, u64)> = HashMap::with_capacity(256);
    seen.insert(cur.pt.x, (0, cur.a, cur.b));
    let cap = (spec.curve.order * 4).max(10_000);
    let mut esc = 0u64;
    for step in 1..=cap {
        if cur.step(spec, &mut ops) {
            esc += 1;
        }
        if let Some(&(s0, a0, b0)) = seen.get(&cur.pt.x) {
            if let Some(k_rec) = recover_and_verify_key(spec.curve, spec.q_pt, a0, b0, cur.a, cur.b)
            {
                return Some(OracleResult {
                    lambda: s0,
                    mu: step - s0,
                    rho: step,
                    escape_steps: esc,
                    ops30: ops.ops30(),
                    k_rec,
                    verified: true,
                });
            }
            // Degenerate transient repeat inside escaped short cycle: update latest coordinates.
            seen.insert(cur.pt.x, (step, cur.a, cur.b));
        } else {
            seen.insert(cur.pt.x, (step, cur.a, cur.b));
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct SingleSolveResult {
    pub steps: u64,
    pub ops30: u64,
    pub escape_steps: u64,
    pub wall_ns: u64,
    pub peak_bytes: usize,
    pub peak_entries: usize,
    pub restarts: u64,
    pub same_cycle: bool,
    pub k_rec: u64,
    pub verified: bool,
}

/// Floyd's Tortoise-and-Hare (3 evaluations of F per iteration, O(1) RAM).
pub fn solve_floyd(
    spec: &WalkSpec<'_>,
    start: &WalkState,
    restart_rng: &mut Rng64,
) -> SingleSolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut total_steps = 0u64;
    let mut escape_steps = 0u64;
    let mut restarts = 0u64;
    let mut cur_start = start.clone();
    let max_iters = ((spec.curve.order as f64).sqrt() * 24.0) as u64 + 10_000;

    loop {
        let mut tortoise = cur_start.clone();
        let mut hare = cur_start.clone();
        for _ in 0..max_iters {
            if tortoise.step(spec, &mut ops) {
                escape_steps += 1;
            }
            if hare.step(spec, &mut ops) {
                escape_steps += 1;
            }
            if hare.step(spec, &mut ops) {
                escape_steps += 1;
            }
            total_steps += 3;
            if tortoise.pt.x == hare.pt.x {
                if let Some(k_rec) = recover_and_verify_key(
                    spec.curve,
                    spec.q_pt,
                    tortoise.a,
                    tortoise.b,
                    hare.a,
                    hare.b,
                ) {
                    return SingleSolveResult {
                        steps: total_steps,
                        ops30: ops.ops30(),
                        escape_steps,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                        peak_bytes: 2 * 32,
                        peak_entries: 2,
                        restarts,
                        same_cycle: restarts == 0,
                        k_rec,
                        verified: true,
                    };
                }
            }
        }
        restarts += 1;
        cur_start = spec.random_start(restart_rng);
    }
}

/// Brent's Power-of-Two Tortoise Jump (1 evaluation of F per step, O(1) RAM).
pub fn solve_brent(
    spec: &WalkSpec<'_>,
    start: &WalkState,
    restart_rng: &mut Rng64,
) -> SingleSolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut total_steps = 0u64;
    let mut escape_steps = 0u64;
    let mut restarts = 0u64;
    let mut cur_start = start.clone();
    let max_steps = ((spec.curve.order as f64).sqrt() * 32.0) as u64 + 10_000;

    loop {
        let mut tortoise = cur_start.clone();
        let mut hare = cur_start.clone();
        let mut power = 1u64;
        let mut lam = 0u64;
        for _ in 0..max_steps {
            if lam == power {
                tortoise = hare.clone();
                power <<= 1;
                lam = 0;
            }
            if hare.step(spec, &mut ops) {
                escape_steps += 1;
            }
            total_steps += 1;
            lam += 1;
            if hare.pt.x == tortoise.pt.x {
                if let Some(k_rec) = recover_and_verify_key(
                    spec.curve,
                    spec.q_pt,
                    tortoise.a,
                    tortoise.b,
                    hare.a,
                    hare.b,
                ) {
                    return SingleSolveResult {
                        steps: total_steps,
                        ops30: ops.ops30(),
                        escape_steps,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                        peak_bytes: 2 * 32,
                        peak_entries: 2,
                        restarts,
                        same_cycle: restarts == 0,
                        k_rec,
                        verified: true,
                    };
                }
            }
        }
        restarts += 1;
        cur_start = spec.random_start(restart_rng);
    }
}

/// Nivasch's k-Stack Monotonic Stack Cycle Detection (1 eval/step, O(k ln N) RAM).
pub fn solve_nivasch(
    spec: &WalkSpec<'_>,
    start: &WalkState,
    k_stacks: usize,
    stack_seed: u64,
    restart_rng: &mut Rng64,
) -> SingleSolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut total_steps = 0u64;
    let mut escape_steps = 0u64;
    let mut restarts = 0u64;
    let mut cur_start = start.clone();
    let max_steps = ((spec.curve.order as f64).sqrt() * 32.0) as u64 + 10_000;

    let mut salts = Vec::with_capacity(k_stacks);
    let mut salt_rng = Rng64::new(stack_seed ^ (k_stacks as u64).wrapping_mul(0x517c_c1b7_2722_0a95));
    for _ in 0..k_stacks {
        salts.push(salt_rng.next_u64());
    }

    let mut peak_entries = 0usize;

    loop {
        let mut cur = cur_start.clone();
        // Each stack stores (hash_key, x, a, b), strictly increasing in hash_key bottom->top.
        let mut stacks: Vec<Vec<(u64, u32, u64, u64)>> = (0..k_stacks)
            .map(|s| {
                let mut v = Vec::with_capacity(32);
                let hk = mix64((cur.pt.x as u64) ^ salts[s]);
                v.push((hk, cur.pt.x, cur.a, cur.b));
                v
            })
            .collect();
        peak_entries = peak_entries.max(k_stacks);

        for _ in 0..max_steps {
            if cur.step(spec, &mut ops) {
                escape_steps += 1;
            }
            total_steps += 1;
            let cx = cur.pt.x;
            let mut cur_entries = 0usize;
            for (s, st) in stacks.iter_mut().enumerate() {
                let hk = mix64((cx as u64) ^ salts[s]);
                while let Some(&(top_k, _, _, _)) = st.last() {
                    if top_k > hk {
                        st.pop();
                    } else {
                        break;
                    }
                }
                if let Some(&mut (top_k, top_x, ref mut top_a, ref mut top_b)) = st.last_mut() {
                    if top_k == hk && top_x == cx {
                        if let Some(k_rec) = recover_and_verify_key(
                            spec.curve,
                            spec.q_pt,
                            *top_a,
                            *top_b,
                            cur.a,
                            cur.b,
                        ) {
                            let final_entries =
                                peak_entries.max(stacks.iter().map(Vec::len).sum());
                            return SingleSolveResult {
                                steps: total_steps,
                                ops30: ops.ops30(),
                                escape_steps,
                                wall_ns: t0.elapsed().as_nanos() as u64,
                                peak_bytes: final_entries * 32,
                                peak_entries: final_entries,
                                restarts,
                                same_cycle: restarts == 0,
                                k_rec,
                                verified: true,
                            };
                        }
                        // Degenerate transient repeat inside escaped short cycle: refresh.
                        *top_a = cur.a;
                        *top_b = cur.b;
                    } else {
                        st.push((hk, cx, cur.a, cur.b));
                    }
                } else {
                    st.push((hk, cx, cur.a, cur.b));
                }
                cur_entries += st.len();
            }
            if cur_entries > peak_entries {
                peak_entries = cur_entries;
            }
        }
        restarts += 1;
        cur_start = spec.random_start(restart_rng);
    }
}

/// Choose DP bit-width d (theta = 2^{-d}) so 1/theta <= sqrt(M_eff) / target_ratio.
pub fn choose_dp_bits_single(curve: &Curve, target_ratio: f64) -> u32 {
    let sqrt_m = (curve.quotient_size() as f64).sqrt();
    let max_period = (sqrt_m / target_ratio).max(1.0);
    let d = max_period.log2().floor() as i32;
    d.clamp(0, 20) as u32
}

/// Choose DP bit-width d (theta = 2^{-d}) for M-processor vOW so M / theta <= budget * sqrt(pi*N/4).
pub fn choose_dp_bits_vow(curve: &Curve, m_procs: usize, tail_budget: f64) -> u32 {
    let w_birthday = (std::f64::consts::PI * (curve.order as f64) / 4.0).sqrt();
    let max_period = (tail_budget * w_birthday / (m_procs as f64)).max(2.0);
    let d = max_period.log2().floor() as i32;
    d.clamp(1, 20) as u32
}

/// Single-Walk Distinguished-Point cycle detection (continues walking through DPs,
/// restarting only if a DP-less cycle exceeds trail cap 20 / theta).
pub fn solve_dp_single(
    spec: &WalkSpec<'_>,
    start: &WalkState,
    dp_bits: u32,
    dp_salt: u64,
    restart_rng: &mut Rng64,
) -> SingleSolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut total_steps = 0u64;
    let mut escape_steps = 0u64;
    let mut restarts = 0u64;
    let dp_mask = if dp_bits == 0 {
        0u64
    } else {
        (1u64 << dp_bits) - 1
    };
    let max_no_dp = (20u64 << dp_bits).max(64);
    let mut dp_table: HashMap<u32, (u64, u64)> = HashMap::with_capacity(128);
    let mut cur = start.clone();
    let mut since_dp = 0u64;

    // Check initial start point if DP.
    if (mix64((cur.pt.x as u64) ^ dp_salt) & dp_mask) == 0 {
        dp_table.insert(cur.pt.x, (cur.a, cur.b));
    }

    loop {
        if cur.step(spec, &mut ops) {
            escape_steps += 1;
        }
        total_steps += 1;
        since_dp += 1;

        if (mix64((cur.pt.x as u64) ^ dp_salt) & dp_mask) == 0 {
            since_dp = 0;
            if let Some(&(oa, ob)) = dp_table.get(&cur.pt.x) {
                if let Some(k_rec) =
                    recover_and_verify_key(spec.curve, spec.q_pt, oa, ob, cur.a, cur.b)
                {
                    let entries = dp_table.len();
                    return SingleSolveResult {
                        steps: total_steps,
                        ops30: ops.ops30(),
                        escape_steps,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                        peak_bytes: entries * 24,
                        peak_entries: entries,
                        restarts,
                        same_cycle: restarts == 0,
                        k_rec,
                        verified: true,
                    };
                }
                // Degenerate DP hit (db == 0): restart cleanly to break degenerate cycle.
                restarts += 1;
                cur = spec.random_start(restart_rng);
                since_dp = 0;
                continue;
            }
            dp_table.insert(cur.pt.x, (cur.a, cur.b));
        } else if since_dp >= max_no_dp {
            // DP-less cycle detected by trail cap: restart cleanly from fresh start.
            restarts += 1;
            cur = spec.random_start(restart_rng);
            since_dp = 0;
        }
    }
}

#[derive(Clone, Debug)]
pub struct VowParallelResult {
    pub m_procs: usize,
    pub dp_bits: u32,
    pub wall_rounds: u64,
    pub total_work: u64,
    pub exact_steps: u64,
    pub ops30: u64,
    pub escape_steps: u64,
    pub dp_table_entries: usize,
    pub peak_bytes: usize,
    pub dp_restarts: u64,
    pub cap_restarts: u64,
    pub wall_ns: u64,
    pub k_rec: u64,
    pub verified: bool,
}

/// Synchronized M-processor van Oorschot-Wiener (vOW) Parallel Distinguished-Point Engine.
/// Every round steps or restarts each of the M independent processors (1 visited curve state
/// per processor per round, zero uncounted free states); hitting a DP checks the central table
/// and schedules a fresh random restart on the next round.
pub fn solve_vow_parallel(
    spec: &WalkSpec<'_>,
    m_procs: usize,
    dp_bits: u32,
    dp_salt: u64,
    seed: u64,
) -> VowParallelResult {
    let t0 = Instant::now();
    let mut rng = Rng64::new(seed);
    let mut ops = OpCounter::default();
    let dp_mask = if dp_bits == 0 {
        0u64
    } else {
        (1u64 << dp_bits) - 1
    };
    let max_trail = (20u64 << dp_bits).max(64);
    let mut dp_table: HashMap<u32, (u64, u64)> = HashMap::with_capacity(256);

    let mut procs: Vec<WalkState> = vec![WalkState::from_point(Pt::INF, 0, 0); m_procs];
    let mut needs_restart = vec![true; m_procs];
    let mut trail_len = vec![0u64; m_procs];
    let mut rounds = 0u64;
    let mut exact_steps = 0u64;
    let mut escape_steps = 0u64;
    let mut dp_restarts = 0u64;
    let mut cap_restarts = 0u64;
    let max_rounds = ((spec.curve.order as f64).sqrt() * 64.0) as u64 + 50_000;

    loop {
        rounds += 1;
        assert!(rounds <= max_rounds, "solve_vow_parallel exceeded safety round cap");
        for i in 0..m_procs {
            if needs_restart[i] {
                procs[i] = spec.random_start(&mut rng);
                needs_restart[i] = false;
                trail_len[i] = 1;
                exact_steps += 1;
                ops.fmul += 3;
                ops.finv += 1;
            } else {
                if procs[i].step(spec, &mut ops) {
                    escape_steps += 1;
                }
                exact_steps += 1;
                trail_len[i] += 1;
            }

            let cx = procs[i].pt.x;
            if (mix64((cx as u64) ^ dp_salt) & dp_mask) == 0 {
                if let Some(&(oa, ob)) = dp_table.get(&cx) {
                    if let Some(k_rec) = recover_and_verify_key(
                        spec.curve,
                        spec.q_pt,
                        oa,
                        ob,
                        procs[i].a,
                        procs[i].b,
                    ) {
                        let entries = dp_table.len();
                        return VowParallelResult {
                            m_procs,
                            dp_bits,
                            wall_rounds: rounds,
                            total_work: (m_procs as u64) * rounds,
                            exact_steps,
                            ops30: ops.ops30(),
                            escape_steps,
                            dp_table_entries: entries,
                            peak_bytes: entries * 24,
                            dp_restarts,
                            cap_restarts,
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            k_rec,
                            verified: true,
                        };
                    }
                    // Degenerate same-trail hit: replace and schedule restart on next round.
                    dp_table.insert(cx, (procs[i].a, procs[i].b));
                } else {
                    dp_table.insert(cx, (procs[i].a, procs[i].b));
                }
                dp_restarts += 1;
                needs_restart[i] = true;
                trail_len[i] = 0;
            } else if trail_len[i] >= max_trail {
                cap_restarts += 1;
                needs_restart[i] = true;
                trail_len[i] = 0;
            }
        }
    }
}

// ============================================================================
// 7. Panel 3c: Golden-Collision vs Any-Collision Contrast (vOW Hash Model)
// ============================================================================

#[derive(Clone, Debug)]
pub struct GoldenContrastRow {
    pub bits: u32,
    pub domain_n: u64,
    pub dp_table_w: usize,
    pub trials: usize,
    pub any_verified: usize,
    pub golden_verified: usize,
    pub any_mean_steps: f64,
    pub golden_mean_steps: f64,
    pub golden_over_any_ratio: f64,
    pub golden_mean_versions: f64,
}

#[inline(always)]
fn eval_planted_hash(x: u64, mask: u64, salt: u64, g1: u64, g2: u64) -> u64 {
    let eff = if x == g2 { g1 } else { x };
    mix64(eff ^ salt) & mask
}

#[inline(always)]
fn eval_versioned_step(x: u64, mask: u64, salt: u64, version: u64, g1: u64, g2: u64) -> u64 {
    let h = eval_planted_hash(x, mask, salt, g1, g2);
    mix64(h ^ version.wrapping_mul(0x9e37_79b9_7f4a_7c15)) & mask
}

/// Trace two colliding DP trails back to locate their exact collision preimages (u, v)
/// where eval_planted_hash(u) == eval_planted_hash(v) and u != v.
#[allow(clippy::too_many_arguments)]
fn locate_collision_pair(
    s1: u64,
    len1: u64,
    s2: u64,
    len2: u64,
    mask: u64,
    salt: u64,
    version: u64,
    g1: u64,
    g2: u64,
) -> (Option<(u64, u64)>, u64) {
    let mut x1 = s1;
    let mut x2 = s2;
    let mut steps = 0u64;
    let mut rem1 = len1;
    let mut rem2 = len2;
    while rem1 > rem2 {
        x1 = eval_versioned_step(x1, mask, salt, version, g1, g2);
        rem1 -= 1;
        steps += 1;
    }
    while rem2 > rem1 {
        x2 = eval_versioned_step(x2, mask, salt, version, g1, g2);
        rem2 -= 1;
        steps += 1;
    }
    if x1 == x2 {
        return (None, steps);
    }
    for _ in 0..rem1 {
        let nx1 = eval_versioned_step(x1, mask, salt, version, g1, g2);
        let nx2 = eval_versioned_step(x2, mask, salt, version, g1, g2);
        steps += 2;
        if nx1 == nx2 {
            let h1 = eval_planted_hash(x1, mask, salt, g1, g2);
            let h2 = eval_planted_hash(x2, mask, salt, g1, g2);
            if x1 != x2 && h1 == h2 {
                return (Some((x1, x2)), steps);
            }
            return (None, steps);
        }
        x1 = nx1;
        x2 = nx2;
    }
    (None, steps)
}

pub fn run_golden_vs_any_contrast(
    domain_bits: &[u32],
    trials_per_bit: usize,
    seed: u64,
) -> Vec<GoldenContrastRow> {
    let mut rng = Rng64::new(seed);
    let mut rows = Vec::with_capacity(domain_bits.len());

    for &b in domain_bits {
        let n = 1u64 << b;
        let mask = n - 1;
        let w = (((n as f64).sqrt() / 4.0).round() as usize).max(4);
        // Classic vOW theta ~ 2.25 * sqrt(w / N) => 1 / theta ~ sqrt(N / w) / 2.25
        let target_period = ((n as f64 / w as f64).sqrt() / 2.25).max(1.0);
        let dp_bits = (target_period.log2().round() as i32).clamp(0, 12) as u32;
        let dp_mask = if dp_bits == 0 {
            0u64
        } else {
            (1u64 << dp_bits) - 1
        };
        let max_trail = (20u64 << dp_bits).max(32);

        let mut any_steps_sum = 0.0f64;
        let mut golden_steps_sum = 0.0f64;
        let mut golden_vers_sum = 0.0f64;
        let mut any_verified = 0usize;
        let mut golden_verified = 0usize;

        for _ in 0..trials_per_bit {
            let salt = rng.next_u64();
            let g1 = rng.next_range(n);
            let mut g2 = rng.next_range(n);
            while g2 == g1 {
                g2 = rng.next_range(n);
            }

            // 1. Any-collision search (ECDLP-analogous: stops on FIRST distinct colliding pair).
            let mut any_table: HashMap<u64, u64> = HashMap::with_capacity(w * 4);
            let mut any_steps = 0u64;
            let mut found_any = false;
            while !found_any {
                let x = rng.next_range(n);
                let h = eval_planted_hash(x, mask, salt, g1, g2);
                any_steps += 1;
                if let Some(&prev_x) = any_table.get(&h) {
                    if prev_x != x
                        && eval_planted_hash(prev_x, mask, salt, g1, g2)
                            == eval_planted_hash(x, mask, salt, g1, g2)
                    {
                        found_any = true;
                        any_verified += 1;
                    }
                } else {
                    any_table.insert(h, x);
                }
            }
            any_steps_sum += any_steps as f64;

            // 2. Planted golden-collision search using versioned vOW with bounded memory w slots.
            let mut g_steps = 0u64;
            let mut version = 1u64;
            let mut found_golden = false;
            let dps_per_version = 10 * w;
            let mut slots: Vec<Option<(u64, u64, u64)>> = vec![None; w];

            while !found_golden {
                slots.fill(None);
                let dp_salt = mix64(salt ^ version.wrapping_mul(0x517c_c1b7_2722_0a95));
                for _ in 0..dps_per_version {
                    let s0 = rng.next_range(n);
                    let mut cur = s0;
                    let mut tlen = 0u64;
                    let mut hit_dp = false;
                    while tlen < max_trail {
                        cur = eval_versioned_step(cur, mask, salt, version, g1, g2);
                        tlen += 1;
                        g_steps += 1;
                        if (mix64(cur ^ dp_salt) & dp_mask) == 0 {
                            hit_dp = true;
                            break;
                        }
                    }
                    if !hit_dp {
                        continue;
                    }
                    let slot = (mix64(cur ^ 0x1234_5678_9abc_def0) as usize) % w;
                    if let Some((old_dp, old_s, old_len)) = slots[slot] {
                        if old_dp == cur {
                            let (pair, loc_steps) = locate_collision_pair(
                                old_s, old_len, s0, tlen, mask, salt, version, g1, g2,
                            );
                            g_steps += loc_steps;
                            if let Some((u, v)) = pair {
                                if (u == g1 && v == g2) || (u == g2 && v == g1) {
                                    found_golden = true;
                                    golden_verified += 1;
                                    break;
                                }
                            }
                        }
                    }
                    slots[slot] = Some((cur, s0, tlen));
                }
                if !found_golden {
                    version += 1;
                }
            }
            golden_steps_sum += g_steps as f64;
            golden_vers_sum += version as f64;
        }

        let any_mean = any_steps_sum / (trials_per_bit as f64);
        let gold_mean = golden_steps_sum / (trials_per_bit as f64);
        rows.push(GoldenContrastRow {
            bits: b,
            domain_n: n,
            dp_table_w: w,
            trials: trials_per_bit,
            any_verified,
            golden_verified,
            any_mean_steps: any_mean,
            golden_mean_steps: gold_mean,
            golden_over_any_ratio: gold_mean / any_mean,
            golden_mean_versions: golden_vers_sum / (trials_per_bit as f64),
        });
    }
    rows
}

// ============================================================================
// 8. Exact OLS Linear Regression with 95% t-Confidence Intervals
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
        12 => 2.1788,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        18 => 2.1009,
        20 => 2.0860,
        30 => 2.0423,
        _ if df < 60 => 2.00 + 2.5 / (df as f64),
        _ => 1.96,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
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
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t = t_crit_95(df.max(1));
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
// 9. Unit Tests (Zero Mocks, Fast < 2s Release Suite)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_prime_order_curve_and_group_law() {
        let mut rng = Rng64::new(0x1234_5678_9abc_def0);
        for bits in [10u32, 14, 18, 22] {
            let c = generate_prime_order_curve(bits, &mut rng);
            assert!(is_prime_u64(c.p));
            assert!(is_prime_u64(c.order));
            assert!(c.is_on_curve(c.g));
            assert!(c.scalar_mul(c.order, c.g).inf);
            let k1 = 1 + rng.next_range(c.order - 2);
            let k2 = 1 + rng.next_range(c.order - 2);
            let p1 = c.scalar_mul(k1, c.g);
            let p2 = c.scalar_mul(k2, c.g);
            let mut ops = OpCounter::default();
            let sum = c.add_counted(p1, p2, &mut ops);
            let expected = c.scalar_mul((k1 + k2) % c.order, c.g);
            assert_eq!(sum, expected);
        }
    }

    #[test]
    fn test_walk_state_maintains_linear_invariant() {
        let mut rng = Rng64::new(0xdead_beef_cafe_0001);
        let curve = generate_prime_order_curve(14, &mut rng);
        let k_sec = 1 + rng.next_range(curve.order - 2);
        let q_pt = curve.scalar_mul(k_sec, curve.g);
        let spec = WalkSpec::build(&curve, q_pt, 0xaaaa_bbbb_cccc_dddd);
        let mut st = spec.random_start(&mut rng);
        let mut ops = OpCounter::default();

        for _ in 0..256 {
            let lhs = st.pt;
            let rhs = curve.scalar_mul(
                add_mod(st.a, mul_mod(st.b, k_sec, curve.order), curve.order),
                curve.g,
            );
            assert_eq!(lhs, rhs, "linear invariant P == [a]G + [b]Q broke");
            assert!(lhs.inf || (lhs.y as u64) <= curve.p / 2);
            st.step(&spec, &mut ops);
        }
    }

    #[test]
    fn test_all_five_algorithms_verify_exact_key_recovery() {
        let mut rng = Rng64::new(0xfeed_face_0000_0042);
        let curve = generate_prime_order_curve(14, &mut rng);
        let k_sec = 2 + rng.next_range(curve.order - 3);
        let q_pt = curve.scalar_mul(k_sec, curve.g);
        let spec = WalkSpec::build(&curve, q_pt, 0x1111_2222_3333_4444);
        let start = spec.random_start(&mut rng);

        let oracle = solve_oracle(&spec, &start).expect("oracle must solve");
        assert!(oracle.verified);
        assert_eq!(oracle.k_rec, k_sec);

        let floyd = solve_floyd(&spec, &start, &mut rng);
        assert!(floyd.verified && floyd.k_rec == k_sec);

        let brent = solve_brent(&spec, &start, &mut rng);
        assert!(brent.verified && brent.k_rec == k_sec);

        for k_st in [1usize, 4, 16] {
            let niv = solve_nivasch(&spec, &start, k_st, 0x7777_8888, &mut rng);
            assert!(niv.verified && niv.k_rec == k_sec);
        }

        let dp_bits = choose_dp_bits_single(&curve, 16.0);
        let dp = solve_dp_single(&spec, &start, dp_bits, 0x9999_aaaa, &mut rng);
        assert!(dp.verified && dp.k_rec == k_sec);

        for m in [1usize, 4, 16] {
            let v_bits = choose_dp_bits_vow(&curve, m, 0.10);
            let vow = solve_vow_parallel(&spec, m, v_bits, 0xbbbb_cccc, 0xdddd_eeee ^ (m as u64));
            assert!(vow.verified && vow.k_rec == k_sec);
            assert_eq!(vow.total_work, (m as u64) * vow.wall_rounds);
        }
    }

    #[test]
    fn test_floyd_brent_nivasch_deterministic_step_bounds() {
        let mut rng = Rng64::new(0x2026_1225_6601);
        let curve = generate_prime_order_curve(12, &mut rng);
        let k_sec = 2 + rng.next_range(curve.order - 3);
        let q_pt = curve.scalar_mul(k_sec, curve.g);
        let spec = WalkSpec::build(&curve, q_pt, 0x5555_6666_7777_8888);

        for _ in 0..16 {
            let start = spec.random_start(&mut rng);
            let oracle = solve_oracle(&spec, &start).unwrap();
            let floyd = solve_floyd(&spec, &start, &mut rng);
            let brent = solve_brent(&spec, &start, &mut rng);
            let niv1 = solve_nivasch(&spec, &start, 1, 0x1234, &mut rng);
            assert_eq!(floyd.k_rec, k_sec);
            assert_eq!(brent.k_rec, k_sec);
            assert_eq!(niv1.k_rec, k_sec);
            if floyd.same_cycle {
                // On <-1>-quotiented cycles with odd sign-flip parity (T^2 = id),
                // an even lap count q = ceil(lambda/mu) yields db == 0 at k = q*mu,
                // so Floyd advances one extra cycle to (q + 1)*mu <= rho + mu.
                assert!(floyd.steps <= 3 * (oracle.rho + oracle.mu) + 3);
            }
            if brent.same_cycle {
                assert!(brent.steps <= 2 * oracle.lambda.max(oracle.mu) + oracle.mu + 2);
            }
            if niv1.same_cycle {
                assert!(niv1.steps <= oracle.lambda + 2 * oracle.mu + 1);
            }
        }
    }

    #[test]
    fn test_golden_contrast_sanity() {
        let rows = run_golden_vs_any_contrast(&[8, 10], 4, 0x4242_4242);
        assert_eq!(rows.len(), 2);
        for r in &rows {
            assert_eq!(r.any_verified, 4);
            assert_eq!(r.golden_verified, 4);
            assert!(r.golden_mean_steps > r.any_mean_steps);
        }
    }
}
