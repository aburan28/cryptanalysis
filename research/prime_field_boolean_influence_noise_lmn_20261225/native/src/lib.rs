#![forbid(unsafe_code)]

//! Wave 64D (`PRIME-BOOLEAN-INFLUENCE-NOISE-LMN-20261225`):
//! Zero-dependency exact `2^b` Boolean Fourier analysis (`FWHT`), variable influences `Inf_i`,
//! noise stability `Stab_rho`, low-degree Fourier weight `W^{<= d}`, live `LMN` degree-2 learner,
//! Goldreich-Levin heavy-character extraction, live anomalous `#E(F_p) = p` Smart `p`-adic lift,
//! and matched `W = 16` Pollard rho on prime-order elliptic curves `E(F_p)`.

use std::collections::HashMap;
use std::f64::consts::PI;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }
}

/// Seed manifest parsed from `SEEDS.json` without external dependencies.
#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub panel1_ltf_weights: u64,
    pub panel1_anomalous_gen: u64,
    pub panel1_lmn_split: u64,
    pub panel2_curve_gen: u64,
    pub panel2_random_null: u64,
    pub panel3_lmn_split: u64,
    pub panel3_gl_queries: u64,
    pub panel3_rho_targets: u64,
    pub panel3_rho_walks: u64,
    pub bit_lengths: Vec<usize>,
    pub mod_linear_multiplier: u64,
    pub lmn_degree: usize,
    pub lmn_train_mult_b2: usize,
    pub lmn_train_mult_sqrt: usize,
    pub lmn_test_cap: usize,
    pub panel2_curves_per_b: usize,
    pub panel2_nulls_per_curve: usize,
    pub panel3_curves_per_b: usize,
    pub gl_tau_coeff: f64,
    pub rho_walk_width: usize,
    pub rho_targets_per_curve: usize,
    pub rhos: Vec<f64>,
    pub degrees: Vec<usize>,
}

fn extract_u64(src: &str, key: &str) -> Result<u64, String> {
    let needle = format!("\"{key}\"");
    let pos = src
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &src[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon for {key}"))?;
    let tail = rest[colon + 1..].trim_start();
    let end = tail
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(tail.len());
    tail[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn extract_f64(src: &str, key: &str) -> Result<f64, String> {
    let needle = format!("\"{key}\"");
    let pos = src
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &src[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon for {key}"))?;
    let tail = rest[colon + 1..].trim_start();
    let end = tail
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(tail.len());
    tail[..end]
        .parse::<f64>()
        .map_err(|e| format!("bad f64 for {key}: {e}"))
}

fn extract_section<'a>(src: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{key}\"");
    let pos = src
        .find(&needle)
        .ok_or_else(|| format!("missing section {key}"))?;
    let rest = &src[pos + needle.len()..];
    let brace = rest
        .find('{')
        .ok_or_else(|| format!("missing '{{' for {key}"))?;
    let slice = &rest[brace..];
    let mut depth = 0usize;
    for (i, ch) in slice.char_indices() {
        if ch == '{' {
            depth += 1;
        } else if ch == '}' {
            depth -= 1;
            if depth == 0 {
                return Ok(&slice[..=i]);
            }
        }
    }
    Err(format!("unclosed section {key}"))
}

fn extract_string(src: &str, key: &str) -> Result<String, String> {
    let needle = format!("\"{key}\"");
    let pos = src
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &src[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon for {key}"))?;
    let tail = rest[colon + 1..].trim_start();
    let q1 = tail
        .find('"')
        .ok_or_else(|| format!("missing opening quote for {key}"))?;
    let after = &tail[q1 + 1..];
    let q2 = after
        .find('"')
        .ok_or_else(|| format!("missing closing quote for {key}"))?;
    Ok(after[..q2].to_string())
}

fn extract_num_array<T: std::str::FromStr>(src: &str, key: &str) -> Result<Vec<T>, String> {
    let needle = format!("\"{key}\"");
    let pos = src
        .find(&needle)
        .ok_or_else(|| format!("missing array {key}"))?;
    let rest = &src[pos + needle.len()..];
    let open = rest
        .find('[')
        .ok_or_else(|| format!("missing '[' for {key}"))?;
    let close = rest[open..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
    let inner = &rest[open + 1..open + close];
    let mut out = Vec::new();
    for part in inner.split(',') {
        let t = part.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<T>()
                    .map_err(|_| format!("bad array element '{t}' for {key}"))?,
            );
        }
    }
    Ok(out)
}

impl SeedsConfig {
    pub fn parse_json(src: &str) -> Result<Self, String> {
        let streams = extract_section(src, "streams")?;
        let p1 = extract_section(src, "panel1_params")?;
        let p2 = extract_section(src, "panel2_params")?;
        let p3 = extract_section(src, "panel3_params")?;
        Ok(Self {
            study_id: extract_string(src, "study_id")?,
            master_seed: extract_u64(src, "master_seed")?,
            panel1_ltf_weights: extract_u64(streams, "panel1_ltf_weights")?,
            panel1_anomalous_gen: extract_u64(streams, "panel1_anomalous_gen")?,
            panel1_lmn_split: extract_u64(streams, "panel1_lmn_split")?,
            panel2_curve_gen: extract_u64(streams, "panel2_curve_gen")?,
            panel2_random_null: extract_u64(streams, "panel2_random_null")?,
            panel3_lmn_split: extract_u64(streams, "panel3_lmn_split")?,
            panel3_gl_queries: extract_u64(streams, "panel3_gl_queries")?,
            panel3_rho_targets: extract_u64(streams, "panel3_rho_targets")?,
            panel3_rho_walks: extract_u64(streams, "panel3_rho_walks")?,
            bit_lengths: extract_num_array::<usize>(src, "bit_lengths")?,
            mod_linear_multiplier: extract_u64(p1, "mod_linear_multiplier")?,
            lmn_degree: extract_u64(p1, "lmn_degree")? as usize,
            lmn_train_mult_b2: extract_u64(p3, "lmn_train_mult_b2")? as usize,
            lmn_train_mult_sqrt: extract_u64(p3, "lmn_train_mult_sqrt")? as usize,
            lmn_test_cap: extract_u64(p3, "lmn_test_cap")? as usize,
            panel2_curves_per_b: extract_u64(p2, "curves_per_b")? as usize,
            panel2_nulls_per_curve: extract_u64(p2, "nulls_per_curve")? as usize,
            panel3_curves_per_b: extract_u64(p3, "curves_per_b")? as usize,
            gl_tau_coeff: extract_f64(p3, "gl_tau_coeff")?,
            rho_walk_width: extract_u64(p3, "rho_walk_width")? as usize,
            rho_targets_per_curve: extract_u64(p3, "rho_targets_per_curve")? as usize,
            rhos: extract_num_array::<f64>(p2, "rhos")?,
            degrees: extract_num_array::<usize>(p2, "degrees")?,
        })
    }
}

// ============================================================================
// Modular arithmetic & Elliptic Curves over F_p and Z/p^2Z
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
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
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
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

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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

/// Legendre symbol (a | p) in {-1, 0, +1} for odd prime p.
pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = mod_pow(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Precomputed Legendre symbol table over F_p for O(1) point counting.
pub fn build_legendre_table(p: u64) -> Vec<i8> {
    let pu = p as usize;
    let mut tab = vec![-1i8; pu];
    tab[0] = 0;
    for x in 1..=((p - 1) / 2) {
        let sq = mod_mul(x, x, p) as usize;
        tab[sq] = 1;
    }
    tab
}

/// Short Weierstrass elliptic curve E(F_p): y^2 = x^3 + a*x + b.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointFp {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct JacPoint {
    x: u64,
    y: u64,
    z: u64,
}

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

impl CurveFp {
    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn is_generic_j(p: u64, a: u64, b: u64) -> bool {
        // j != 0 (a != 0) and j != 1728 (b != 0)
        !a.is_multiple_of(p) && !b.is_multiple_of(p)
    }

    pub fn count_points(p: u64, a: u64, b: u64, leg_tab: &[i8]) -> u64 {
        let mut total = (p as i64) + 1;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let ax = mod_mul(a, x, p);
            let rhs = mod_add(mod_add(x3, ax, p), b, p);
            total += leg_tab[rhs as usize] as i64;
        }
        total as u64
    }

    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Affine(x, y) => PointFp::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add_counted(&self, p1: PointFp, p2: PointFp, ctr: &mut OpCounter) -> PointFp {
        let p = self.p;
        match (p1, p2) {
            (PointFp::Inf, q) => q,
            (q, PointFp::Inf) => q,
            (PointFp::Affine(x1, y1), PointFp::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return PointFp::Inf;
                    }
                    // Point doubling
                    let x1_sq = mod_mul(x1, x1, p);
                    let num = mod_add(mod_mul(3, x1_sq, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    ctr.fmul += 2;
                    ctr.finv += 1;
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return PointFp::Inf,
                    };
                    let lam = mod_mul(num, inv, p);
                    let lam2 = mod_mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x1, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    ctr.fmul += 3;
                    PointFp::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    ctr.finv += 1;
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return PointFp::Inf,
                    };
                    let lam = mod_mul(num, inv, p);
                    let lam2 = mod_mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    ctr.fmul += 3;
                    PointFp::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: PointFp) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Mixed Jacobian + Affine addition (for blazing-fast incremental `+G` sweep).
    fn jac_add_mixed(&self, j: JacPoint, gx: u64, gy: u64) -> JacPoint {
        let p = self.p;
        if j.z == 0 {
            return JacPoint { x: gx, y: gy, z: 1 };
        }
        let z1z1 = mod_mul(j.z, j.z, p);
        let u2 = mod_mul(gx, z1z1, p);
        let s2 = mod_mul(gy, mod_mul(j.z, z1z1, p), p);
        if j.x == u2 {
            if j.y == s2 {
                // Double (gx, gy, 1)
                let xx = mod_mul(gx, gx, p);
                let yy = mod_mul(gy, gy, p);
                let yyyy = mod_mul(yy, yy, p);
                let s = mod_mul(4, mod_mul(gx, yy, p), p);
                let m = mod_add(mod_mul(3, xx, p), self.a, p);
                let x3 = mod_sub(mod_mul(m, m, p), mod_add(s, s, p), p);
                let y3 = mod_sub(mod_mul(m, mod_sub(s, x3, p), p), mod_mul(8, yyyy, p), p);
                let z3 = mod_add(gy, gy, p);
                return JacPoint { x: x3, y: y3, z: z3 };
            }
            return JacPoint { x: 1, y: 1, z: 0 };
        }
        let h = mod_sub(u2, j.x, p);
        let hh = mod_mul(h, h, p);
        let hhh = mod_mul(h, hh, p);
        let r = mod_sub(s2, j.y, p);
        let v = mod_mul(j.x, hh, p);
        let x3 = mod_sub(mod_sub(mod_mul(r, r, p), hhh, p), mod_add(v, v, p), p);
        let y3 = mod_sub(mod_mul(r, mod_sub(v, x3, p), p), mod_mul(j.y, hhh, p), p);
        let z3 = mod_mul(j.z, h, p);
        JacPoint { x: x3, y: y3, z: z3 }
    }

    /// Compute affine x-coordinates of `[k + 1]G` for `k = 0 .. count - 1` via
    /// incremental mixed Jacobian `+G` and Montgomery batch inversion.
    pub fn sweep_x_coords_shifted(&self, g: PointFp, count: usize) -> Vec<u64> {
        let (gx, gy) = match g {
            PointFp::Affine(x, y) => (x, y),
            PointFp::Inf => panic!("generator cannot be Inf"),
        };
        let p = self.p;
        let mut xs = Vec::with_capacity(count);
        let mut jac = Vec::with_capacity(count);
        let mut cur = JacPoint { x: gx, y: gy, z: 1 };
        for i in 0..count {
            jac.push(cur);
            if i + 1 < count {
                cur = self.jac_add_mixed(cur, gx, gy);
            }
        }
        // Montgomery batch inversion on Z values
        let mut prefix = Vec::with_capacity(count);
        let mut prod = 1u64;
        for pt in &jac {
            assert_ne!(pt.z, 0, "unexpected Inf in shifted sweep");
            prod = mod_mul(prod, pt.z, p);
            prefix.push(prod);
        }
        let mut inv_all = mod_inv(prod, p).expect("Z product must be invertible");
        let mut inv_z = vec![0u64; count];
        for i in (0..count).rev() {
            let prev = if i == 0 { 1 } else { prefix[i - 1] };
            inv_z[i] = mod_mul(inv_all, prev, p);
            inv_all = mod_mul(inv_all, jac[i].z, p);
        }
        for i in 0..count {
            let iz2 = mod_mul(inv_z[i], inv_z[i], p);
            xs.push(mod_mul(jac[i].x, iz2, p));
        }
        xs
    }

    /// Compute full affine points `[k]G` for `k = 0 .. count - 1` via incremental `+G`.
    pub fn sweep_points_from_zero(&self, g: PointFp, count: usize) -> Vec<PointFp> {
        let (gx, gy) = match g {
            PointFp::Affine(x, y) => (x, y),
            PointFp::Inf => panic!("generator cannot be Inf"),
        };
        let mut out = Vec::with_capacity(count);
        out.push(PointFp::Inf);
        if count <= 1 {
            return out;
        }
        let p = self.p;
        let n = count - 1;
        let mut jac = Vec::with_capacity(n);
        let mut cur = JacPoint { x: gx, y: gy, z: 1 };
        for i in 0..n {
            jac.push(cur);
            if i + 1 < n {
                cur = self.jac_add_mixed(cur, gx, gy);
            }
        }
        let mut prefix = Vec::with_capacity(n);
        let mut prod = 1u64;
        for pt in &jac {
            assert_ne!(pt.z, 0, "unexpected Inf in sweep_points_from_zero");
            prod = mod_mul(prod, pt.z, p);
            prefix.push(prod);
        }
        let mut inv_all = mod_inv(prod, p).expect("Z product invertible");
        let mut inv_z = vec![0u64; n];
        for i in (0..n).rev() {
            let prev = if i == 0 { 1 } else { prefix[i - 1] };
            inv_z[i] = mod_mul(inv_all, prev, p);
            inv_all = mod_mul(inv_all, jac[i].z, p);
        }
        for i in 0..n {
            let iz = inv_z[i];
            let iz2 = mod_mul(iz, iz, p);
            let iz3 = mod_mul(iz2, iz, p);
            out.push(PointFp::Affine(
                mod_mul(jac[i].x, iz2, p),
                mod_mul(jac[i].y, iz3, p),
            ));
        }
        out
    }

    /// Find a deterministic affine generator G of prime-order curve E(F_p).
    pub fn find_generator(&self, rng: &mut SplitMix64) -> PointFp {
        let p = self.p;
        loop {
            let x = rng.gen_range(p);
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p);
            if rhs == 0 {
                continue;
            }
            if legendre_symbol(rhs, p) == 1 {
                if let Some(y) = mod_sqrt_tonelli(rhs, p) {
                    let pt = PointFp::Affine(x, y);
                    if self.is_on_curve(pt) && self.scalar_mul(self.order, pt) == PointFp::Inf {
                        return pt;
                    }
                }
            }
        }
    }
}

/// Tonelli-Shanks modular square root mod odd prime p.
pub fn mod_sqrt_tonelli(n: u64, p: u64) -> Option<u64> {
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
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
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
// Live Anomalous `#E(F_p) = p` Smart p-adic Lift (Z / p^2 Z, Renes-Costello-Batina)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct ProjP2 {
    x: u64,
    y: u64,
    z: u64,
}

/// Complete projective addition (Renes-Costello-Batina 2016, Algorithm 1) over Z / p^2 Z.
fn rcb_add_mod_p2(p1: ProjP2, p2: ProjP2, a: u64, b3: u64, p2mod: u64) -> ProjP2 {
    let add = |u: u64, v: u64| mod_add(u, v, p2mod);
    let sub = |u: u64, v: u64| mod_sub(u, v, p2mod);
    let mul = |u: u64, v: u64| mod_mul(u, v, p2mod);

    let t0 = mul(p1.x, p2.x);
    let t1 = mul(p1.y, p2.y);
    let t2 = mul(p1.z, p2.z);
    let t3 = sub(sub(mul(add(p1.x, p1.y), add(p2.x, p2.y)), t0), t1);
    let t4 = sub(sub(mul(add(p1.x, p1.z), add(p2.x, p2.z)), t0), t2);
    let t5 = sub(sub(mul(add(p1.y, p1.z), add(p2.y, p2.z)), t1), t2);

    let x3_a = mul(a, t4);
    let z3_b = mul(b3, t2);
    let z3_0 = add(x3_a, z3_b);
    let x3_1 = sub(t1, z3_0);
    let z3_1 = add(t1, z3_0);
    let y3_0 = mul(x3_1, z3_1);

    let t1_3 = add(add(t0, t0), t0);
    let t2_a = mul(a, t2);
    let t4_b = mul(b3, t4);
    let t1_4 = add(t1_3, t2_a);
    let t2_d = mul(a, sub(t0, t2_a));
    let t4_2 = add(t4_b, t2_d);
    let y3 = add(y3_0, mul(t1_4, t4_2));

    let x3 = sub(mul(t3, x3_1), mul(t5, t4_2));
    let z3 = add(mul(t5, z3_1), mul(t3, t1_4));
    ProjP2 { x: x3, y: y3, z: z3 }
}

fn rcb_scalar_mul_mod_p2(mut k: u64, mut base: ProjP2, a: u64, b3: u64, p2mod: u64) -> ProjP2 {
    let mut acc = ProjP2 { x: 0, y: 1, z: 0 };
    while k > 0 {
        if (k & 1) == 1 {
            acc = rcb_add_mod_p2(acc, base, a, b3, p2mod);
        }
        base = rcb_add_mod_p2(base, base, a, b3, p2mod);
        k >>= 1;
    }
    acc
}

/// Hensel-lift an affine point `(x, y)` on `E(F_p)` to `E_tilde(Z / p^2 Z)`.
fn hensel_lift_point(x: u64, y: u64, a_lift: u64, b_lift: u64, p: u64, p2mod: u64) -> ProjP2 {
    let x2 = mod_mul(x, x, p2mod);
    let x3 = mod_mul(x2, x, p2mod);
    let rhs = mod_add(mod_add(x3, mod_mul(a_lift, x, p2mod), p2mod), b_lift, p2mod);
    let y2 = mod_mul(y, y, p2mod);
    let diff = mod_sub(rhs, y2, p2mod);
    assert_eq!(diff % p, 0, "point not on curve mod p");
    let r1 = diff / p;
    let inv2y = mod_inv(mod_add(y, y, p), p).expect("2y invertible mod p for odd-order curve");
    let dy = mod_mul(r1, inv2y, p);
    let y_lift = mod_add(y, dy * p, p2mod);
    debug_assert_eq!(mod_mul(y_lift, y_lift, p2mod), rhs);
    ProjP2 {
        x,
        y: y_lift,
        z: 1,
    }
}

/// Compute Smart's p-adic elliptic logarithm `phi_E(P) in F_p` via `[p]P_tilde in E_1(Z/p^2Z)`.
pub fn smart_elliptic_log(
    pt: PointFp,
    a_lift: u64,
    b_lift: u64,
    p: u64,
    p2mod: u64,
) -> u64 {
    match pt {
        PointFp::Inf => 0,
        PointFp::Affine(x, y) => {
            let lifted = hensel_lift_point(x, y, a_lift, b_lift, p, p2mod);
            let b3 = mod_mul(3, b_lift, p2mod);
            let p_pt = rcb_scalar_mul_mod_p2(p, lifted, a_lift, b3, p2mod);
            assert_eq!(p_pt.x % p, 0, "[p]P_tilde must lie in E_1");
            assert_eq!(p_pt.z % p, 0, "[p]P_tilde must lie in E_1");
            let y_mod = p_pt.y % p;
            assert_ne!(y_mod, 0, "Y coordinate must be a unit mod p");
            let x1 = (p_pt.x / p) % p;
            let inv_y = mod_inv(y_mod, p).expect("Y invertible mod p");
            let neg_x1 = if x1 == 0 { 0 } else { p - x1 };
            mod_mul(neg_x1, inv_y, p)
        }
    }
}

/// Anomalous curve `#E(F_p) = p` with verified non-canonical lift for Smart's attack.
#[derive(Clone, Debug)]
pub struct AnomalousCurve {
    pub b_bits: usize,
    pub curve: CurveFp,
    pub g: PointFp,
    pub a_lift: u64,
    pub b_lift: u64,
    pub phi_g_inv: u64,
}

/// Construct a genuine anomalous elliptic curve `#E(F_p) = p` with `2^b < p < 2^{b+1}`
/// using class-number-1 CM discriminants `D in {-7, -11, -19, -43, -67, -163}` and
/// exact point counting.
pub fn construct_anomalous_curve(b_bits: usize, rng: &mut SplitMix64) -> AnomalousCurve {
    // Class-number-1 CM discriminants (|D|, j-invariant mod Z)
    let cm_table: &[(u64, i128)] = &[
        (7, -3375),
        (11, -32768),
        (19, -884736),
        (43, -884736000),
        (67, -147197952000),
        (163, -262537412640768000),
    ];
    let lo = (1u64 << b_bits) + 1;
    let hi = (1u64 << (b_bits + 1)) - 1;

    for &(abs_d, j_int) in cm_table {
        let mut v = 1u64;
        loop {
            let num = (abs_d as u128) * (v as u128) * (v as u128) + 1;
            let p_cand = (num / 4) as u64;
            if p_cand > hi {
                break;
            }
            if num.is_multiple_of(4) && p_cand >= lo && p_cand > 163 && is_prime_u64(p_cand) {
                let p = p_cand;
                let j_mod = (((j_int % (p as i128)) + (p as i128)) % (p as i128)) as u64;
                let denom = mod_sub(1728 % p, j_mod, p);
                if j_mod != 0 && denom != 0 {
                    if let Some(inv_d) = mod_inv(denom, p) {
                        let c = mod_mul(j_mod, inv_d, p);
                        let a0 = mod_mul(3, c, p);
                        let b0 = mod_mul(2, c, p);
                        let leg_tab = build_legendre_table(p);
                        // Find a non-residue d for quadratic twist
                        let mut qnr = 2u64;
                        while leg_tab[qnr as usize] != -1 {
                            qnr += 1;
                        }
                        let candidates = [
                            (a0, b0),
                            (
                                mod_mul(a0, mod_mul(qnr, qnr, p), p),
                                mod_mul(b0, mod_mul(qnr, mod_mul(qnr, qnr, p), p), p),
                            ),
                        ];
                        for (a, b_c) in candidates {
                            if CurveFp::is_nonsingular(p, a, b_c)
                                && CurveFp::count_points(p, a, b_c, &leg_tab) == p
                            {
                                let curve = CurveFp {
                                    p,
                                    a,
                                    b: b_c,
                                    order: p,
                                };
                                let g = curve.find_generator(rng);
                                let p2mod = p * p;
                                // Choose a non-canonical lift so phi_E(G) != 0
                                let mut b_lift = b_c;
                                let mut phi_g = smart_elliptic_log(g, a, b_lift, p, p2mod);
                                while phi_g == 0 {
                                    b_lift = mod_add(b_lift, p, p2mod);
                                    phi_g = smart_elliptic_log(g, a, b_lift, p, p2mod);
                                }
                                let phi_g_inv =
                                    mod_inv(phi_g, p).expect("phi_E(G) invertible mod p");
                                return AnomalousCurve {
                                    b_bits,
                                    curve,
                                    g,
                                    a_lift: a,
                                    b_lift,
                                    phi_g_inv,
                                };
                            }
                        }
                    }
                }
            }
            v += 2;
        }
    }
    panic!("failed to construct anomalous curve for b={b_bits}");
}

// ============================================================================
// Prime-Order Non-Anomalous Curve Corpus Generation (`24` Curves)
// ============================================================================

#[derive(Clone, Debug)]
pub struct PrimeCurveInstance {
    pub curve_id: usize,
    pub b_bits: usize,
    pub curve: CurveFp,
    pub g: PointFp,
}

/// Generate `curves_per_b` strictly prime-order non-anomalous curves `E(F_p)` per `b`.
/// Prime `p` lies in `[2^{b+2} - 2^{b-3}, 2^{b+2} - 1]` so that:
/// 1. `N = #E(F_p) > 2^{b+1}`, guaranteeing all `2^b` points `[k+1]G` have strictly distinct
///    x-coordinates (zero `P / -P` negation collision).
/// 2. `p` is within `1.5%` of `2^{b+2}`, so literal `MSB(x)` (`bit_{b+1}(x)`) is balanced.
pub fn generate_prime_curve_corpus(
    bit_lengths: &[usize],
    curves_per_b: usize,
    rng: &mut SplitMix64,
) -> Vec<PrimeCurveInstance> {
    let mut corpus = Vec::new();
    let mut cid = 0usize;
    for &b_bits in bit_lengths {
        let upper = (1u64 << (b_bits + 2)) - 1;
        let window = 1u64 << (b_bits - 3);
        let lower = upper - window + 1;
        // Select pseudo-Mersenne primes closest to 2^{b+2} (descending from 2^{b+2}-1)
        // so that literal MSB(x) = bit_{b+1}(x) has negligible prime-padding bias ((2^{b+2}-p)/p)^2 << 2^{-b}.
        let primes: Vec<u64> = (lower..=upper)
            .rev()
            .filter(|&cand| cand % 2 == 1 && is_prime_u64(cand))
            .collect();
        let mut found_for_b = 0usize;
        for &p in &primes {
            if found_for_b >= curves_per_b {
                break;
            }
            let leg_tab = build_legendre_table(p);
            for _attempt in 0..256 {
                let a = 1 + rng.gen_range(p - 1);
                let b_c = 1 + rng.gen_range(p - 1);
                if !CurveFp::is_nonsingular(p, a, b_c) || !CurveFp::is_generic_j(p, a, b_c) {
                    continue;
                }
                let order = CurveFp::count_points(p, a, b_c, &leg_tab);
                if order != p && order > (1u64 << (b_bits + 1)) && is_prime_u64(order) {
                    let curve = CurveFp {
                        p,
                        a,
                        b: b_c,
                        order,
                    };
                    let g = curve.find_generator(rng);
                    corpus.push(PrimeCurveInstance {
                        curve_id: cid,
                        b_bits,
                        curve,
                        g,
                    });
                    cid += 1;
                    found_for_b += 1;
                    break;
                }
            }
        }
        assert_eq!(
            found_for_b, curves_per_b,
            "failed to find {curves_per_b} prime-order curves for b={b_bits}"
        );
    }
    corpus
}

/// Evaluate all 5 balanced coordinate predicates on `x_k = x([k+1]G)`.
pub fn eval_ec_predicate(pred_name: &str, xs: &[u64], p: u64, b_bits: usize) -> Vec<i8> {
    let half_p = p / 2;
    let msb_shift = b_bits + 1;
    match pred_name {
        "lsb_x" => xs
            .iter()
            .map(|&x| if (x & 1) == 0 { 1i8 } else { -1i8 })
            .collect(),
        "msb_x" => xs
            .iter()
            .map(|&x| if ((x >> msb_shift) & 1) == 0 { 1i8 } else { -1i8 })
            .collect(),
        "legendre_x" => {
            let leg_tab = build_legendre_table(p);
            xs.iter()
                .map(|&x| {
                    let v = leg_tab[x as usize];
                    if v == 0 {
                        1i8
                    } else {
                        v
                    }
                })
                .collect()
        }
        "half_p" => xs
            .iter()
            .map(|&x| if x < half_p { 1i8 } else { -1i8 })
            .collect(),
        "popcount_parity_x" => xs
            .iter()
            .map(|&x| {
                if x.count_ones().is_multiple_of(2) {
                    1i8
                } else {
                    -1i8
                }
            })
            .collect(),
        _ => panic!("unknown predicate {pred_name}"),
    }
}

// ============================================================================
// Positive Control 1A Boolean Functions
// ============================================================================

pub fn make_control_1a(
    name: &str,
    b_bits: usize,
    mod_mult: u64,
    ltf_weights: &[i64],
) -> Vec<i8> {
    let n = 1usize << b_bits;
    match name {
        "junta3_mux" => (0..n)
            .map(|x| {
                let bit = if (x & 1) == 0 { (x >> 1) & 1 } else { (x >> 2) & 1 };
                if bit == 0 {
                    1i8
                } else {
                    -1i8
                }
            })
            .collect(),
        "majority" => (0..n)
            .map(|x| {
                let ones = x.count_ones() as usize;
                if ones * 2 > b_bits {
                    -1i8
                } else if ones * 2 < b_bits || (x & 1) == 0 {
                    1i8
                } else {
                    -1i8
                }
            })
            .collect(),
        "ltf_weighted" => (0..n)
            .map(|x| {
                let mut s = 0i64;
                for (i, &w) in ltf_weights.iter().enumerate().take(b_bits) {
                    let sign = if ((x >> i) & 1) == 0 { 1i64 } else { -1i64 };
                    s += w * sign;
                }
                if s >= 0 {
                    1i8
                } else {
                    -1i8
                }
            })
            .collect(),
        "mod_linear_msb" => {
            // (b+1)-bit prime near (7/4)*2^b so (3*k mod p) undergoes genuine modular
            // wraparound across non-dyadic boundaries while remaining nearly balanced.
            let mut p = (7u64 << (b_bits - 2)) + 1;
            while !is_prime_u64(p) {
                p += 2;
            }
            let half = p / 2;
            (0..n)
                .map(|k| {
                    let v = ((k as u64) * mod_mult) % p;
                    if v < half {
                        1i8
                    } else {
                        -1i8
                    }
                })
                .collect()
        }
        _ => panic!("unknown control 1A {name}"),
    }
}

pub fn sample_ltf_weights(b_bits: usize, rng: &mut SplitMix64) -> Vec<i64> {
    // Strictly decreasing odd weights so total sum is odd (no zero ties) and balanced
    let mut w = Vec::with_capacity(b_bits);
    for i in 0..b_bits {
        let base = ((b_bits - i) as i64) * 4 + 1;
        let jitter = (rng.gen_range(2) as i64) * 2;
        w.push(base + jitter);
    }
    // Ensure sum of weights is odd so sign(sum w_i x_i) never hits 0 for any +/-1 assignment
    let sum_w: i64 = w.iter().sum();
    if sum_w % 2 == 0 {
        w[0] += 1;
    }
    w
}

// ============================================================================
// Exact Integer FWHT & Complete Boolean Fourier Spectral Analyzer
// ============================================================================

/// Exact integer Fast Walsh-Hadamard Transform (`F[S] = sum_x f[x] (-1)^{popcount(S & x)}`).
pub fn fwht_int(f: &[i8]) -> Vec<i64> {
    let n = f.len();
    assert!(n.is_power_of_two());
    let mut a: Vec<i64> = f.iter().map(|&v| v as i64).collect();
    let mut half = 1usize;
    while half < n {
        let step = half << 1;
        for chunk in a.chunks_exact_mut(step) {
            let (lo, hi) = chunk.split_at_mut(half);
            for i in 0..half {
                let u = lo[i];
                let v = hi[i];
                lo[i] = u + v;
                hi[i] = u - v;
            }
        }
        half = step;
    }
    a
}

#[derive(Clone, Debug)]
pub struct SpectrumStats {
    pub b_bits: usize,
    pub mean_f: f64,
    pub parseval_sum: f64,
    pub parseval_err: f64,
    pub parseval_exact_int: bool,
    pub inf_by_bit: Vec<f64>,
    pub max_inf_discrepancy: f64,
    pub total_influence: f64,
    pub total_influence_ratio: f64,
    pub stab_rho: Vec<f64>,
    pub noise_energy_rho: Vec<f64>,
    pub stab_distinct_rho: Vec<f64>,
    pub weight_le_d: Vec<f64>,
    pub max_abs_coeff: f64,
    pub argmax_mask: usize,
    pub heavy_count_exact: usize,
    pub tau: f64,
}

pub fn analyze_spectrum(
    f: &[i8],
    b_bits: usize,
    rhos: &[f64],
    degrees: &[usize],
    gl_tau_coeff: f64,
) -> SpectrumStats {
    let n = 1usize << b_bits;
    assert_eq!(f.len(), n);
    let nf = n as f64;
    let f_int = fwht_int(f);

    // Exact integer Parseval check: sum_S F[S]^2 == 2^{2b}
    let sum_sq_int: i128 = f_int.iter().map(|&v| (v as i128) * (v as i128)).sum();
    let expected_int: i128 = 1i128 << (2 * b_bits);
    let parseval_exact_int = sum_sq_int == expected_int;

    let tau = gl_tau_coeff * ((b_bits as f64) / nf).sqrt();
    let mut parseval_sum = 0.0f64;
    let mut level_weight = vec![0.0f64; b_bits + 1];
    let mut inf_fourier = vec![0.0f64; b_bits];
    let mut max_abs_coeff = 0.0f64;
    let mut argmax_mask = 0usize;
    let mut heavy_count_exact = 0usize;

    for (s, &val_i) in f_int.iter().enumerate() {
        let coeff = (val_i as f64) / nf;
        let ac = coeff.abs();
        if ac > max_abs_coeff {
            max_abs_coeff = ac;
            argmax_mask = s;
        }
        if ac >= tau {
            heavy_count_exact += 1;
        }
        let sq = coeff * coeff;
        parseval_sum += sq;
        let deg = s.count_ones() as usize;
        level_weight[deg] += sq;
        let mut mask = s;
        while mask != 0 {
            let bit = mask.trailing_zeros() as usize;
            inf_fourier[bit] += sq;
            mask &= mask - 1;
        }
    }

    // Cross-check direct bit-flip influences against Fourier influences
    let mut max_inf_discrepancy = 0.0f64;
    for (bit, &inf_f) in inf_fourier.iter().enumerate().take(b_bits) {
        let toggle = 1usize << bit;
        let mut diffs = 0usize;
        for x in 0..n {
            if f[x] != f[x ^ toggle] {
                diffs += 1;
            }
        }
        let inf_dir = (diffs as f64) / nf;
        let err = (inf_f - inf_dir).abs();
        if err > max_inf_discrepancy {
            max_inf_discrepancy = err;
        }
    }

    let total_influence: f64 = inf_fourier.iter().sum();
    let total_influence_ratio = total_influence / (0.5 * (b_bits as f64));

    let mut stab_rho = Vec::with_capacity(rhos.len());
    let mut noise_energy_rho = Vec::with_capacity(rhos.len());
    let mut stab_distinct_rho = Vec::with_capacity(rhos.len());
    for &rho in rhos {
        let mut st = 0.0f64;
        let mut en = 0.0f64;
        let mut r_pow = 1.0f64;
        let mut r2_pow = 1.0f64;
        let rho2 = rho * rho;
        for &lw in &level_weight {
            st += r_pow * lw;
            en += r2_pow * lw;
            r_pow *= rho;
            r2_pow *= rho2;
        }
        let diag_floor = (0.5 * (1.0 + rho)).powi(b_bits as i32);
        let distinct = (st - diag_floor) / (1.0 - diag_floor);
        stab_rho.push(st);
        noise_energy_rho.push(en);
        stab_distinct_rho.push(distinct);
    }

    let mut weight_le_d = Vec::with_capacity(degrees.len());
    for &d in degrees {
        let w: f64 = level_weight.iter().take(d + 1).sum();
        weight_le_d.push(w);
    }

    SpectrumStats {
        b_bits,
        mean_f: (f_int[0] as f64) / nf,
        parseval_sum,
        parseval_err: (parseval_sum - 1.0).abs(),
        parseval_exact_int,
        inf_by_bit: inf_fourier,
        max_inf_discrepancy,
        total_influence,
        total_influence_ratio,
        stab_rho,
        noise_energy_rho,
        stab_distinct_rho,
        weight_le_d,
        max_abs_coeff,
        argmax_mask,
        heavy_count_exact,
        tau,
    }
}

/// Analytical random-function expectation of `W^{<= d}[f] = sum_{j <= d} binom(b, j) / 2^b`.
pub fn binomial_low_weight_expected(b: usize, d: usize) -> f64 {
    let mut sum = 0u64;
    let mut c = 1u64;
    for j in 0..=d.min(b) {
        if j > 0 {
            c = c * ((b - j + 1) as u64) / (j as u64);
        }
        sum += c;
    }
    (sum as f64) / ((1u64 << b) as f64)
}

// ============================================================================
// Live Degree-2 LMN Fourier Learner & Live Goldreich-Levin Heavy-Character Finder
// ============================================================================

pub fn enumerate_masks_le_deg(b_bits: usize, max_deg: usize) -> Vec<usize> {
    let mut masks = vec![0usize];
    if max_deg >= 1 {
        for i in 0..b_bits {
            masks.push(1usize << i);
        }
    }
    if max_deg >= 2 {
        for i in 0..b_bits {
            for j in (i + 1)..b_bits {
                masks.push((1usize << i) | (1usize << j));
            }
        }
    }
    masks
}

#[derive(Clone, Debug)]
pub struct LmnResult {
    pub train_size: usize,
    pub test_size: usize,
    pub num_features: usize,
    pub accuracy: f64,
    pub z_vs_coin: f64,
}

/// Live degree-`d` LMN Fourier learner evaluated on strictly disjoint held-out scalars.
pub fn run_lmn_learner(
    f: &[i8],
    b_bits: usize,
    max_deg: usize,
    train_size_req: usize,
    test_cap: usize,
    rng: &mut SplitMix64,
) -> LmnResult {
    let n = 1usize << b_bits;
    assert_eq!(f.len(), n);
    let train_size = train_size_req.min(n / 2);
    let test_size = (n - train_size).min(test_cap);

    // Partial Fisher-Yates shuffle to sample disjoint train and test indices
    let mut idx: Vec<usize> = (0..n).collect();
    let need = train_size + test_size;
    for i in 0..need {
        let j = i + (rng.gen_range((n - i) as u64) as usize);
        idx.swap(i, j);
    }
    let train_idx = &idx[..train_size];
    let test_idx = &idx[train_size..need];

    let masks = enumerate_masks_le_deg(b_bits, max_deg);
    let mut est_coeffs = Vec::with_capacity(masks.len());
    let inv_m = 1.0 / (train_size as f64);

    for &mask in &masks {
        let mut acc = 0i64;
        for &x in train_idx {
            let chi = if (x & mask).count_ones().is_multiple_of(2) {
                1i64
            } else {
                -1i64
            };
            acc += (f[x] as i64) * chi;
        }
        est_coeffs.push((acc as f64) * inv_m);
    }

    // Standard LMN significance threshold: keep degree-<=d Fourier modes exceeding
    // 2.2 / sqrt(M_train) to suppress finite-sample noise across all O(b^2) modes;
    // if no mode exceeds the threshold (as on pseudorandom functions), fall back to
    // the full degree-<=d empirical Fourier polynomial rather than a constant.
    let theta = 2.2 / (train_size as f64).sqrt();
    let kept: Vec<(usize, f64)> = masks
        .iter()
        .zip(est_coeffs.iter())
        .filter(|(_, &c)| c.abs() >= theta)
        .map(|(&m, &c)| (m, c))
        .collect();
    let active: Vec<(usize, f64)> = if kept.is_empty() {
        masks
            .iter()
            .zip(est_coeffs.iter())
            .map(|(&m, &c)| (m, c))
            .collect()
    } else {
        kept
    };

    let mut correct = 0usize;
    for &x in test_idx {
        let mut pred_val = 0.0f64;
        for &(mask, c) in &active {
            let chi = if (x & mask).count_ones().is_multiple_of(2) {
                1.0f64
            } else {
                -1.0f64
            };
            pred_val += c * chi;
        }
        let pred = if pred_val >= 0.0 { 1i8 } else { -1i8 };
        if pred == f[x] {
            correct += 1;
        }
    }

    let accuracy = (correct as f64) / (test_size as f64);
    let se = (0.25 / (test_size as f64)).sqrt();
    let z_vs_coin = (accuracy - 0.5) / se;
    LmnResult {
        train_size,
        test_size,
        num_features: masks.len(),
        accuracy,
        z_vs_coin,
    }
}

#[derive(Clone, Debug)]
pub struct GlTreeResult {
    pub heavy_masks: Vec<(usize, f64)>,
    pub nodes_visited: usize,
    pub tau: f64,
}

/// Live Goldreich-Levin recursive prefix-bucket heavy-character extraction.
/// At depth `t`, prefix `alpha` on the lowest `t` bits represents all masks `S` whose
/// lowest `t` bits equal `alpha`. Its exact Fourier bucket weight is:
/// `W(alpha) = E_{z in {0,1}^{b-t}}[ (E_{y in {0,1}^t} f(y + 2^t z) * chi_alpha(y))^2 ]`.
/// Branches with `W(alpha) < tau^2 - 1e-12` are pruned immediately.
pub fn run_goldreich_levin_tree(f: &[i8], b_bits: usize, tau: f64) -> GlTreeResult {
    let n = 1usize << b_bits;
    assert_eq!(f.len(), n);
    let tau_sq = tau * tau - 1e-12;
    let mut nodes_visited = 0usize;

    // Represent active bucket projections as (prefix_mask, vector of E_y[f(y, z) chi_alpha(y)] for z in 0..2^{b-t})
    let init_vec: Vec<f64> = f.iter().map(|&v| v as f64).collect();
    let mut active: Vec<(usize, Vec<f64>)> = vec![(0usize, init_vec)];

    for depth in 0..b_bits {
        let mut next_active = Vec::new();
        let bit_mask = 1usize << depth;
        for (prefix, vals) in active {
            let half = vals.len() / 2;
            let mut v0 = Vec::with_capacity(half);
            let mut v1 = Vec::with_capacity(half);
            let mut e0 = 0.0f64;
            let mut e1 = 0.0f64;
            // Pairing even/odd indices corresponds to splitting on the next lowest bit
            for z in 0..half {
                let a = vals[2 * z];
                let b = vals[2 * z + 1];
                let s0 = 0.5 * (a + b);
                let s1 = 0.5 * (a - b);
                e0 += s0 * s0;
                e1 += s1 * s1;
                v0.push(s0);
                v1.push(s1);
            }
            let norm = 1.0 / (half as f64);
            nodes_visited += 2;
            if e0 * norm >= tau_sq {
                next_active.push((prefix, v0));
            }
            if e1 * norm >= tau_sq {
                next_active.push((prefix | bit_mask, v1));
            }
        }
        active = next_active;
        if active.is_empty() {
            break;
        }
    }

    let mut heavy_masks: Vec<(usize, f64)> = active
        .into_iter()
        .filter_map(|(mask, vals)| {
            let coeff = vals[0];
            if coeff.abs() >= tau - 1e-12 {
                Some((mask, coeff))
            } else {
                None
            }
        })
        .collect();
    heavy_masks.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
    GlTreeResult {
        heavy_masks,
        nodes_visited,
        tau,
    }
}

// ============================================================================
// Matched W = 16 Teske Pollard Rho Solver (Brent Cycle Detection)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub curve_id: usize,
    pub b_bits: usize,
    pub target_idx: usize,
    pub order_n: u64,
    pub k_true: u64,
    pub k_recovered: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u32,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub s_rho: f64,
}

pub struct RhoTask<'a> {
    pub curve: &'a CurveFp,
    pub g: PointFp,
    pub q: PointFp,
    pub k_true: u64,
    pub curve_id: usize,
    pub b_bits: usize,
    pub target_idx: usize,
    pub width: usize,
}

pub fn solve_pollard_rho_w16(task: &RhoTask<'_>, rng: &mut SplitMix64) -> RhoSolveResult {
    let curve = task.curve;
    let g = task.g;
    let q = task.q;
    let k_true = task.k_true;
    let curve_id = task.curve_id;
    let b_bits = task.b_bits;
    let target_idx = task.target_idx;
    let width = task.width;
    let n = curve.order;
    let mut ctr = OpCounter::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut table = Vec::with_capacity(width);
        for _ in 0..width {
            let a_j = 1 + rng.gen_range(n - 1);
            let b_j = 1 + rng.gen_range(n - 1);
            let r_j = curve.add(curve.scalar_mul(a_j, g), curve.scalar_mul(b_j, q));
            table.push((r_j, a_j, b_j));
        }

        let step_fn = |pt: PointFp, a: u64, b: u64, c: &mut OpCounter| -> (PointFp, u64, u64) {
            let idx = match pt {
                PointFp::Inf => 0usize,
                PointFp::Affine(x, _) => (x as usize) % width,
            };
            let (rj, aj, bj) = table[idx];
            let next_pt = curve.add_counted(pt, rj, c);
            (next_pt, mod_add(a, aj, n), mod_add(b, bj, n))
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let x0 = curve.add(curve.scalar_mul(a0, g), curve.scalar_mul(b0, q));

        // Brent cycle detection
        let (mut tort_p, mut tort_a, mut tort_b) = (x0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(x0, a0, b0, &mut ctr);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;

        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let nxt = step_fn(hare_p, hare_a, hare_b, &mut ctr);
            hare_p = nxt.0;
            hare_a = nxt.1;
            hare_b = nxt.2;
            total_steps += 1;
            lam += 1;
        }

        let da = mod_sub(tort_a, hare_a, n);
        let db = mod_sub(hare_b, tort_b, n);
        if db != 0 {
            if let Some(inv_db) = mod_inv(db, n) {
                let k_rec = mod_mul(da, inv_db, n);
                let verified = curve.scalar_mul(k_rec, g) == q;
                if verified {
                    let s_rho = (total_steps as f64) / (n as f64).sqrt();
                    return RhoSolveResult {
                        curve_id,
                        b_bits,
                        target_idx,
                        order_n: n,
                        k_true,
                        k_recovered: k_rec,
                        verified,
                        steps: total_steps,
                        restarts,
                        fmul: ctr.fmul,
                        finv: ctr.finv,
                        ops30: ctr.ops30(),
                        s_rho,
                    };
                }
            }
        }
        restarts += 1;
        assert!(restarts < 64, "too many Pollard rho restarts");
    }
}

// ============================================================================
// Statistics Helpers (Mean, SD, Pooled Z-Score, OLS Slope with 95% CI)
// ============================================================================

pub fn mean_and_sd(xs: &[f64]) -> (f64, f64) {
    if xs.is_empty() {
        return (0.0, 0.0);
    }
    let n = xs.len() as f64;
    let m = xs.iter().sum::<f64>() / n;
    if xs.len() < 2 {
        return (m, 0.0);
    }
    let var = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0);
    (m, var.sqrt())
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
}

pub fn ols_log2_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let sxx: f64 = xs.iter().map(|&x| (x - mx) * (x - mx)).sum();
    let sxy: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - mx) * (y - my))
        .sum();
    let syy: f64 = ys.iter().map(|&y| (y - my) * (y - my)).sum();
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let sse: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| {
            let r = y - (intercept + slope * x);
            r * r
        })
        .sum();
    let df = (xs.len().saturating_sub(2)).max(1) as f64;
    let se_slope = ((sse / df) / sxx).sqrt();
    // Critical t value (~2.00 for large df, 2.14 for df=14)
    let t_crit = if xs.len() <= 16 { 2.1448 } else { 2.00 };
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
        r2,
    }
}

/// Theoretical asymptotic Majority total influence `sqrt(2*b/pi)` for reference.
pub fn majority_asymp_influence(b_bits: usize) -> f64 {
    (2.0 * (b_bits as f64) / PI).sqrt()
}

/// Summary of random-function null statistics for a single bit-length `b`.
#[derive(Clone, Debug)]
pub struct NullSummaryB {
    pub b_bits: usize,
    pub num_nulls: usize,
    pub inf_ratio_mean: f64,
    pub inf_ratio_sd: f64,
    pub per_bit_inf_mean: f64,
    pub per_bit_inf_sd: f64,
    pub stab_mean: Vec<f64>,
    pub stab_sd: Vec<f64>,
    pub energy_mean: Vec<f64>,
    pub energy_sd: Vec<f64>,
    pub distinct_mean: Vec<f64>,
    pub distinct_sd: Vec<f64>,
    pub wle_mean: Vec<f64>,
    pub wle_sd: Vec<f64>,
    pub max_coeff_mean: f64,
    pub max_coeff_sd: f64,
    pub max_parseval_err: f64,
    pub heavy_count_total: usize,
}

pub fn run_random_null_batch(
    b_bits: usize,
    num_nulls: usize,
    rhos: &[f64],
    degrees: &[usize],
    gl_tau_coeff: f64,
    rng: &mut SplitMix64,
) -> NullSummaryB {
    let n = 1usize << b_bits;
    let mut f = vec![0i8; n];
    let mut inf_ratios = Vec::with_capacity(num_nulls);
    let mut bit_infs = Vec::with_capacity(num_nulls * b_bits);
    let mut stabs = vec![Vec::with_capacity(num_nulls); rhos.len()];
    let mut energies = vec![Vec::with_capacity(num_nulls); rhos.len()];
    let mut distincts = vec![Vec::with_capacity(num_nulls); rhos.len()];
    let mut wles = vec![Vec::with_capacity(num_nulls); degrees.len()];
    let mut max_coeffs = Vec::with_capacity(num_nulls);
    let mut max_parseval_err = 0.0f64;
    let mut heavy_count_total = 0usize;

    for _ in 0..num_nulls {
        // Fill 64 bits per SplitMix64 draw
        let mut i = 0usize;
        while i < n {
            let mut word = rng.next_u64();
            let end = (i + 64).min(n);
            for slot in &mut f[i..end] {
                *slot = if (word & 1) == 0 { 1i8 } else { -1i8 };
                word >>= 1;
            }
            i = end;
        }
        let st = analyze_spectrum(&f, b_bits, rhos, degrees, gl_tau_coeff);
        assert!(st.parseval_exact_int);
        assert!(st.parseval_err < 1e-12);
        if st.parseval_err > max_parseval_err {
            max_parseval_err = st.parseval_err;
        }
        heavy_count_total += st.heavy_count_exact;
        inf_ratios.push(st.total_influence_ratio);
        bit_infs.extend_from_slice(&st.inf_by_bit);
        for (k, &v) in st.stab_rho.iter().enumerate() {
            stabs[k].push(v);
        }
        for (k, &v) in st.noise_energy_rho.iter().enumerate() {
            energies[k].push(v);
        }
        for (k, &v) in st.stab_distinct_rho.iter().enumerate() {
            distincts[k].push(v);
        }
        for (k, &v) in st.weight_le_d.iter().enumerate() {
            wles[k].push(v);
        }
        max_coeffs.push(st.max_abs_coeff);
    }

    let (inf_ratio_mean, inf_ratio_sd) = mean_and_sd(&inf_ratios);
    let (per_bit_inf_mean, per_bit_inf_sd) = mean_and_sd(&bit_infs);
    let (max_coeff_mean, max_coeff_sd) = mean_and_sd(&max_coeffs);
    let mut stab_mean = Vec::new();
    let mut stab_sd = Vec::new();
    let mut energy_mean = Vec::new();
    let mut energy_sd = Vec::new();
    let mut distinct_mean = Vec::new();
    let mut distinct_sd = Vec::new();
    for k in 0..rhos.len() {
        let (m, s) = mean_and_sd(&stabs[k]);
        stab_mean.push(m);
        stab_sd.push(s);
        let (em, es) = mean_and_sd(&energies[k]);
        energy_mean.push(em);
        energy_sd.push(es);
        let (dm, ds) = mean_and_sd(&distincts[k]);
        distinct_mean.push(dm);
        distinct_sd.push(ds);
    }
    let mut wle_mean = Vec::new();
    let mut wle_sd = Vec::new();
    for vals in &wles {
        let (m, s) = mean_and_sd(vals);
        wle_mean.push(m);
        wle_sd.push(s);
    }

    NullSummaryB {
        b_bits,
        num_nulls,
        inf_ratio_mean,
        inf_ratio_sd,
        per_bit_inf_mean,
        per_bit_inf_sd,
        stab_mean,
        stab_sd,
        energy_mean,
        energy_sd,
        distinct_mean,
        distinct_sd,
        wle_mean,
        wle_sd,
        max_coeff_mean,
        max_coeff_sd,
        max_parseval_err,
        heavy_count_total,
    }
}

/// Compute pooled Z-score of standardized curve residuals `(val - mu_null) / sd_null`.
pub fn pooled_z_from_residuals(z_list: &[f64]) -> f64 {
    if z_list.is_empty() {
        return 0.0;
    }
    z_list.iter().sum::<f64>() / (z_list.len() as f64).sqrt()
}

/// Group curves by bit-length for convenient lookup.
pub fn index_nulls(nulls: &[NullSummaryB]) -> HashMap<usize, usize> {
    nulls
        .iter()
        .enumerate()
        .map(|(i, ns)| (ns.b_bits, i))
        .collect()
}

// ============================================================================
// Unit Tests (< 2 s in `--release`)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fwht_parseval_and_influence_exact() {
        let rhos = [0.5, 0.8, 0.9, 0.95];
        let degs = [1, 2, 3, 4];
        // 3-junta Mux3 on b = 10: exact I[f] = 1.5, Stab_0.9 = 0.855, W^{<=2} = 1.0
        let f = make_control_1a("junta3_mux", 10, 3, &[]);
        let st = analyze_spectrum(&f, 10, &rhos, &degs, 4.0);
        assert!(st.parseval_exact_int);
        assert!(st.parseval_err < 1e-12);
        assert!(st.max_inf_discrepancy < 1e-12);
        assert!((st.total_influence - 1.5).abs() < 1e-12);
        assert!((st.stab_rho[2] - 0.855).abs() < 1e-12);
        assert!((st.weight_le_d[1] - 1.0).abs() < 1e-12);

        // Verify FWHT involution: FWHT(FWHT(f)) = 2^b * f
        let hat = fwht_int(&f);
        let mut back = hat.clone();
        let n = f.len();
        let mut half = 1usize;
        while half < n {
            let step = half << 1;
            for chunk in back.chunks_exact_mut(step) {
                let (lo, hi) = chunk.split_at_mut(half);
                for i in 0..half {
                    let u = lo[i];
                    let v = hi[i];
                    lo[i] = u + v;
                    hi[i] = u - v;
                }
            }
            half = step;
        }
        for (i, &fv) in f.iter().enumerate() {
            assert_eq!(back[i], (n as i64) * (fv as i64));
        }
    }

    #[test]
    fn test_controls_1a_lmn_and_gl() {
        let rhos = [0.5, 0.8, 0.9, 0.95];
        let degs = [1, 2, 3, 4];
        let mut rng = SplitMix64::new(42);
        let w = sample_ltf_weights(12, &mut rng);
        for name in ["junta3_mux", "majority", "ltf_weighted", "mod_linear_msb"] {
            let f = make_control_1a(name, 12, 3, &w);
            let st = analyze_spectrum(&f, 12, &rhos, &degs, 4.0);
            assert!(st.parseval_err < 1e-12);
            assert!(st.max_inf_discrepancy < 1e-12);
            assert!(st.total_influence < 4.5, "{name} I={}", st.total_influence);
            assert!(st.stab_rho[2] > 0.70, "{name} stab0.9={}", st.stab_rho[2]);
            assert!(st.weight_le_d[1] > 0.60, "{name} W<=2={}", st.weight_le_d[1]);
            let lmn = run_lmn_learner(&f, 12, 2, 316, 2048, &mut rng);
            assert!(
                lmn.accuracy >= 0.85,
                "{name} LMN acc={} < 0.85",
                lmn.accuracy
            );
            let gl = run_goldreich_levin_tree(&f, 12, st.tau);
            assert_eq!(gl.heavy_masks.len(), st.heavy_count_exact);
            assert!(!gl.heavy_masks.is_empty(), "{name} should have GL heavy char");
        }
    }

    #[test]
    fn test_anomalous_smart_lift_exact_1_junta() {
        let mut rng = SplitMix64::new(202612256412);
        let rhos = [0.5, 0.8, 0.9, 0.95];
        let degs = [1, 2, 3, 4];
        for b in [10usize, 12] {
            let ac = construct_anomalous_curve(b, &mut rng);
            assert_eq!(ac.curve.order, ac.curve.p);
            let n = 1usize << b;
            let pts = ac.curve.sweep_points_from_zero(ac.g, n);
            let p2mod = ac.curve.p * ac.curve.p;
            let mut f = Vec::with_capacity(n);
            for (k, &pt) in pts.iter().enumerate() {
                let phi = smart_elliptic_log(pt, ac.a_lift, ac.b_lift, ac.curve.p, p2mod);
                let k_smart = mod_mul(phi, ac.phi_g_inv, ac.curve.p);
                assert_eq!(k_smart, k as u64, "Smart lift mismatch at b={b}, k={k}");
                let bit = (k_smart >> (b - 1)) & 1;
                f.push(if bit == 0 { 1i8 } else { -1i8 });
            }
            let st = analyze_spectrum(&f, b, &rhos, &degs, 4.0);
            assert!((st.inf_by_bit[b - 1] - 1.0).abs() < 1e-12);
            assert!((st.total_influence - 1.0).abs() < 1e-12);
            assert!((st.stab_rho[2] - 0.9).abs() < 1e-12);
            assert!((st.weight_le_d[0] - 1.0).abs() < 1e-12);
            let lmn = run_lmn_learner(&f, b, 2, 4 * (1 + b + b * (b - 1) / 2), 2048, &mut rng);
            assert!((lmn.accuracy - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn test_jacobian_sweep_matches_scalar_mul_and_rho() {
        let mut rng = SplitMix64::new(999);
        let corpus = generate_prime_curve_corpus(&[10], 2, &mut rng);
        for inst in &corpus {
            let xs = inst.curve.sweep_x_coords_shifted(inst.g, 128);
            for (k, &xk) in xs.iter().enumerate() {
                let pt = inst.curve.scalar_mul((k + 1) as u64, inst.g);
                match pt {
                    PointFp::Affine(x_ref, _) => assert_eq!(xk, x_ref),
                    PointFp::Inf => panic!("unexpected Inf"),
                }
            }
            let k_true = 1 + rng.gen_range(inst.curve.order - 1);
            let q = inst.curve.scalar_mul(k_true, inst.g);
            let res = solve_pollard_rho_w16(
                &RhoTask {
                    curve: &inst.curve,
                    g: inst.g,
                    q,
                    k_true,
                    curve_id: inst.curve_id,
                    b_bits: inst.b_bits,
                    target_idx: 0,
                    width: 16,
                },
                &mut rng,
            );
            assert!(res.verified);
            assert_eq!(res.k_recovered, k_true);
        }
    }

    #[test]
    fn test_gl_tree_exact_parity_with_fwht_on_random() {
        let mut rng = SplitMix64::new(777);
        let b = 10usize;
        let n = 1usize << b;
        let f: Vec<i8> = (0..n)
            .map(|_| if (rng.next_u64() & 1) == 0 { 1 } else { -1 })
            .collect();
        // Low threshold so multiple random coefficients exceed it
        let tau = 0.08;
        let st = analyze_spectrum(&f, b, &[0.5], &[1], tau / ((b as f64) / (n as f64)).sqrt());
        let gl = run_goldreich_levin_tree(&f, b, tau);
        assert_eq!(gl.heavy_masks.len(), st.heavy_count_exact);
        assert!(!gl.heavy_masks.is_empty());
    }
}
