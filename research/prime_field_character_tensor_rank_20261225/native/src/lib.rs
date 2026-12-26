#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;

// ============================================================================
// 1. Deterministic PRNG (SplitMix64-v1) & Minimal Seed-Manifest Reader
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedManifest {
    pub panel1_curve_gen_j0: u64,
    pub panel1_curve_gen_j1728: u64,
    pub panel1_curve_gen_generic: u64,
    pub panel1_kloosterman_freqs: u64,
    pub panel1_dlog_shift_a: u64,
    pub panel1_perm_null: u64,
    pub panel1_mul_pos_control: u64,
    pub panel2_curve_gen: u64,
    pub panel2_random_fb: u64,
    pub panel2_target_q: u64,
    pub panel2_strassen_probes: u64,
    pub panel2_sparse_null: u64,
    pub panel2_rho_targets: u64,
    pub panel2_rho_walks: u64,
    pub panel1_j0_bits: Vec<u32>,
    pub panel1_j1728_bits: Vec<u32>,
    pub panel1_generic_bits: Vec<u32>,
    pub panel2_generic_bits: Vec<u32>,
    pub panel2_j0_bits: Vec<u32>,
    pub factor_base_sizes: Vec<usize>,
    pub kloosterman_x_only: usize,
    pub kloosterman_y_only: usize,
    pub kloosterman_mixed: usize,
    pub dlog_additive_shifts_per_curve: usize,
    pub perm_null_replicates: usize,
    pub fft_direct_crosscheck_freqs: usize,
    pub strassen_probe_triples: usize,
    pub slice_comb_probes: usize,
    pub sparse_null_replicates: usize,
    pub rho_walk_width: usize,
    pub rho_targets_per_curve: usize,
}

fn extract_u64_key(json: &str, key: &str) -> Result<u64, String> {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let after = &json[pos + needle.len()..];
    let colon = after
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn extract_u32_array_in_block(json: &str, block: &str, key: &str) -> Result<Vec<u32>, String> {
    let bpos = json
        .find(&format!("\"{block}\""))
        .ok_or_else(|| format!("missing block {block}"))?;
    let sub = &json[bpos..];
    let kpos = sub
        .find(&format!("\"{key}\""))
        .ok_or_else(|| format!("missing key {key} in {block}"))?;
    let after = &sub[kpos..];
    let open = after
        .find('[')
        .ok_or_else(|| format!("missing '[' for {key}"))?;
    let close = after[open..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
    let inner = &after[open + 1..open + close];
    let mut out = Vec::new();
    for tok in inner.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u32>()
                    .map_err(|e| format!("bad int in {block}.{key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

impl SeedManifest {
    pub fn parse_json(json: &str) -> Result<Self, String> {
        Ok(Self {
            panel1_curve_gen_j0: extract_u64_key(json, "panel1_curve_gen_j0")?,
            panel1_curve_gen_j1728: extract_u64_key(json, "panel1_curve_gen_j1728")?,
            panel1_curve_gen_generic: extract_u64_key(json, "panel1_curve_gen_generic")?,
            panel1_kloosterman_freqs: extract_u64_key(json, "panel1_kloosterman_freqs")?,
            panel1_dlog_shift_a: extract_u64_key(json, "panel1_dlog_shift_a")?,
            panel1_perm_null: extract_u64_key(json, "panel1_perm_null")?,
            panel1_mul_pos_control: extract_u64_key(json, "panel1_mul_pos_control")?,
            panel2_curve_gen: extract_u64_key(json, "panel2_curve_gen")?,
            panel2_random_fb: extract_u64_key(json, "panel2_random_fb")?,
            panel2_target_q: extract_u64_key(json, "panel2_target_q")?,
            panel2_strassen_probes: extract_u64_key(json, "panel2_strassen_probes")?,
            panel2_sparse_null: extract_u64_key(json, "panel2_sparse_null")?,
            panel2_rho_targets: extract_u64_key(json, "panel2_rho_targets")?,
            panel2_rho_walks: extract_u64_key(json, "panel2_rho_walks")?,
            panel1_j0_bits: extract_u32_array_in_block(json, "panel1_bit_schedule", "j0")?,
            panel1_j1728_bits: extract_u32_array_in_block(json, "panel1_bit_schedule", "j1728")?,
            panel1_generic_bits: extract_u32_array_in_block(
                json,
                "panel1_bit_schedule",
                "generic",
            )?,
            panel2_generic_bits: extract_u32_array_in_block(
                json,
                "panel2_bit_schedule",
                "generic",
            )?,
            panel2_j0_bits: extract_u32_array_in_block(json, "panel2_bit_schedule", "j0")?,
            factor_base_sizes: extract_u32_array_in_block(
                json,
                "panel2_params",
                "factor_base_sizes",
            )?
            .into_iter()
            .map(|x| x as usize)
            .collect(),
            kloosterman_x_only: extract_u64_key(json, "kloosterman_x_only")? as usize,
            kloosterman_y_only: extract_u64_key(json, "kloosterman_y_only")? as usize,
            kloosterman_mixed: extract_u64_key(json, "kloosterman_mixed")? as usize,
            dlog_additive_shifts_per_curve: extract_u64_key(
                json,
                "dlog_additive_shifts_per_curve",
            )? as usize,
            perm_null_replicates: extract_u64_key(json, "perm_null_replicates")? as usize,
            fft_direct_crosscheck_freqs: extract_u64_key(json, "fft_direct_crosscheck_freqs")?
                as usize,
            strassen_probe_triples: extract_u64_key(json, "strassen_probe_triples")? as usize,
            slice_comb_probes: extract_u64_key(json, "slice_comb_probes")? as usize,
            sparse_null_replicates: extract_u64_key(json, "sparse_null_replicates")? as usize,
            rho_walk_width: extract_u64_key(json, "rho_walk_width")? as usize,
            rho_targets_per_curve: extract_u64_key(json, "rho_targets_per_curve")? as usize,
        })
    }
}

// ============================================================================
// 2. Prime-Field Arithmetic (F_p)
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
    let mut res = 1u64;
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

pub fn is_prime(n: u64) -> bool {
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
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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

#[inline]
pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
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
        return Some(mod_pow(n, (p + 1) / 4, p));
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

pub fn prime_factors(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    if n.is_multiple_of(2) {
        out.push(2);
        while n.is_multiple_of(2) {
            n /= 2;
        }
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 2;
    }
    if n > 1 {
        out.push(n);
    }
    out
}

pub fn smallest_primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let factors = prime_factors(phi);
    for g in 2..p {
        let mut ok = true;
        for &q in &factors {
            if mod_pow(g, phi / q, p) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return g;
        }
    }
    unreachable!("prime p > 2 always has a primitive root")
}

// ============================================================================
// 3. Elliptic Curves E(F_p) & Matched W=16 Cycle-Free Pollard Rho
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub id: String,
    pub family: String,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub full_order: u64,
    pub cofactor: u64,
    pub subgroup_order: u64,
    pub generator: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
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
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("distinct x mod prime p");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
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

    /// Enumerate all affine points of E(F_p) in ascending x order (O(p)).
    pub fn enumerate_affine(&self) -> Vec<(u64, u64)> {
        let mut pts = Vec::with_capacity((self.full_order as usize).saturating_sub(1));
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if rhs == 0 {
                pts.push((x, 0));
            } else if let Some(r) = sqrt_mod_p(rhs, self.p) {
                let y_lo = r.min(self.p - r);
                let y_hi = self.p - y_lo;
                pts.push((x, y_lo));
                pts.push((x, y_hi));
            }
        }
        pts
    }
}

/// Fast O(p) point count using precomputed Euler quadratic-residue table.
pub fn count_curve_points(p: u64, a: u64, b: u64, qr_table: &[i8]) -> u64 {
    let mut cnt = 1u64; // O
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        cnt = (cnt as i64 + 1 + (qr_table[rhs as usize] as i64)) as u64;
    }
    cnt
}

pub fn build_qr_table(p: u64) -> Vec<i8> {
    let mut tab = vec![-1i8; p as usize];
    tab[0] = 0;
    for x in 1..=(p - 1) / 2 {
        let sq = mod_mul(x, x, p) as usize;
        tab[sq] = 1;
    }
    tab
}

pub fn find_curve(
    bits: u32,
    family: &str,
    idx: usize,
    rng: &mut SplitMix64,
    used_primes: &mut HashSet<u64>,
) -> Curve {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;

    loop {
        let mut p = lo + rng.gen_range(span);
        if p.is_multiple_of(2) {
            p += 1;
        }
        if p > hi || used_primes.contains(&p) || !is_prime(p) {
            continue;
        }
        match family {
            "j0" if p % 3 != 1 => continue,
            "j1728" if p % 4 != 1 => continue,
            _ => {}
        }
        let qr = build_qr_table(p);
        for _attempt in 0..64 {
            let (a, b) = match family {
                "j0" => (0u64, 1 + rng.gen_range(p - 1)),
                "j1728" => (1 + rng.gen_range(p - 1), 0u64),
                _ => (1 + rng.gen_range(p - 1), 1 + rng.gen_range(p - 1)),
            };
            // Check non-singular: 4 a^3 + 27 b^2 != 0 mod p
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let full_order = count_curve_points(p, a, b, &qr);
            let (cofactor, subgroup_order) = match family {
                "j1728" => {
                    if !full_order.is_multiple_of(2) {
                        continue;
                    }
                    let r = full_order / 2;
                    if !is_prime(r) || r < (1u64 << (bits - 2)) {
                        continue;
                    }
                    (2u64, r)
                }
                _ => {
                    if !is_prime(full_order) {
                        continue;
                    }
                    (1u64, full_order)
                }
            };
            // Build temporary curve and find generator of exact order subgroup_order
            let mut curve = Curve {
                id: format!("{family}_{bits}b_{idx:02}"),
                family: family.to_string(),
                bits,
                p,
                a,
                b,
                full_order,
                cofactor,
                subgroup_order,
                generator: Point::Inf,
            };
            let mut gen = Point::Inf;
            for x in 1..p {
                let x2 = mod_mul(x, x, p);
                let x3 = mod_mul(x2, x, p);
                let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
                if rhs != 0 && qr[rhs as usize] == 1 {
                    if let Some(y) = sqrt_mod_p(rhs, p) {
                        let cand = curve.mul(cofactor, Point::Affine(x, y.min(p - y)));
                        if cand != Point::Inf && curve.mul(subgroup_order, cand) == Point::Inf {
                            gen = cand;
                            break;
                        }
                    }
                }
            }
            if gen != Point::Inf {
                curve.generator = gen;
                used_primes.insert(p);
                return curve;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub recovered_d: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u64,
}

/// Matched W=16 cycle-free Teske r-adding Pollard rho (scalar-blind: only Q coordinates used).
pub fn pollard_rho_w16(curve: &Curve, q: Point, width: usize, rng: &mut SplitMix64) -> RhoSolveResult {
    let n = curve.subgroup_order;
    let p_gen = curve.generator;
    if q == Point::Inf {
        return RhoSolveResult {
            recovered_d: 0,
            verified: true,
            group_ops: 0,
            restarts: 0,
        };
    }

    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        // Precompute W = 16 step multipliers (u_w, v_w) and steps S_w = [u_w]P + [v_w]Q
        let mut step_u = Vec::with_capacity(width);
        let mut step_v = Vec::with_capacity(width);
        let mut step_pt = Vec::with_capacity(width);
        for _ in 0..width {
            let u = 1 + rng.gen_range(n - 1);
            let v = 1 + rng.gen_range(n - 1);
            let pt = curve.add(curve.mul(u, p_gen), curve.mul(v, q));
            total_ops += 2;
            step_u.push(u);
            step_v.push(v);
            step_pt.push(pt);
        }

        let start_a = 1 + rng.gen_range(n - 1);
        let start_b = 1 + rng.gen_range(n - 1);
        let start_pt = curve.add(curve.mul(start_a, p_gen), curve.mul(start_b, q));
        total_ops += 2;

        let step = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (x as usize) % width,
            };
            *ops += 1;
            let next_pt = curve.add(pt, step_pt[idx]);
            let next_a = mod_add(a, step_u[idx], n);
            let next_b = mod_add(b, step_v[idx], n);
            (next_pt, next_a, next_b)
        };

        // Brent's cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_pt, mut tort_a, mut tort_b) = (start_pt, start_a, start_b);
        let (mut hare_pt, mut hare_a, mut hare_b) = step(start_pt, start_a, start_b, &mut total_ops);
        let cap = (24.0 * (n as f64).sqrt()) as u64 + 500;
        let mut steps_this_walk = 0u64;

        while tort_pt != hare_pt && steps_this_walk < cap {
            if power == lam {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power *= 2;
                lam = 0;
            }
            let nxt = step(hare_pt, hare_a, hare_b, &mut total_ops);
            hare_pt = nxt.0;
            hare_a = nxt.1;
            hare_b = nxt.2;
            lam += 1;
            steps_this_walk += 1;
        }

        if tort_pt == hare_pt {
            let db = mod_sub(hare_b, tort_b, n);
            if db != 0 {
                let da = mod_sub(tort_a, hare_a, n);
                if let Some(inv_db) = mod_inv(db, n) {
                    let cand = mod_mul(da, inv_db, n);
                    let ok = curve.mul(cand, p_gen) == q;
                    if ok {
                        return RhoSolveResult {
                            recovered_d: cand,
                            verified: true,
                            group_ops: total_ops,
                            restarts,
                        };
                    }
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 4. Exact Complex Arithmetic, Radix-2 FFT & Bluestein Chirp-Z DFT
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct C64 {
    pub re: f64,
    pub im: f64,
}

impl C64 {
    #[inline]
    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    #[inline]
    pub fn cis(angle: f64) -> Self {
        let (s, c) = angle.sin_cos();
        Self { re: c, im: s }
    }

    #[inline]
    pub fn cadd(self, o: Self) -> Self {
        Self::new(self.re + o.re, self.im + o.im)
    }

    #[inline]
    pub fn csub(self, o: Self) -> Self {
        Self::new(self.re - o.re, self.im - o.im)
    }

    #[inline]
    pub fn cmul(self, o: Self) -> Self {
        Self::new(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )
    }

    #[inline]
    pub fn conj(self) -> Self {
        Self::new(self.re, -self.im)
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

/// In-place radix-2 Cooley-Tukey FFT. `inverse == false` computes sum_k x_k exp(-2pi i k j / M).
pub fn fft_radix2(buf: &mut [C64], inverse: bool) {
    let n = buf.len();
    debug_assert!(n.is_power_of_two());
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
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let ang = sign * 2.0 * PI / (len as f64);
        let wlen = C64::cis(ang);
        let half = len >> 1;
        for chunk in buf.chunks_exact_mut(len) {
            let mut w = C64::new(1.0, 0.0);
            for k in 0..half {
                let u = chunk[k];
                let v = chunk[k + half].cmul(w);
                chunk[k] = u.cadd(v);
                chunk[k + half] = u.csub(v);
                w = w.cmul(wlen);
            }
        }
        len <<= 1;
    }
    if inverse {
        let inv_n = 1.0 / (n as f64);
        for x in buf.iter_mut() {
            x.re *= inv_n;
            x.im *= inv_n;
        }
    }
}

/// Exact arbitrary-length DFT via Bluestein's Chirp-Z algorithm:
/// `out[u] = sum_{k=0}^{N-1} input[k] * exp(+2 pi i * u * k / N)`.
pub fn dft_bluestein_pos(input: &[C64]) -> Vec<C64> {
    let n = input.len();
    if n <= 1 {
        return input.to_vec();
    }
    let m = (2 * n - 1).next_power_of_two();
    let two_n = 2 * (n as u128);
    let mut chirp = Vec::with_capacity(n);
    for k in 0..n {
        let k2 = ((k as u128) * (k as u128)) % two_n;
        let angle = PI * (k2 as f64) / (n as f64);
        chirp.push(C64::cis(angle));
    }

    let mut a = vec![C64::default(); m];
    let mut b = vec![C64::default(); m];
    for k in 0..n {
        a[k] = input[k].cmul(chirp[k]);
        b[k] = chirp[k].conj();
    }
    for k in 1..n {
        b[m - k] = chirp[k].conj();
    }

    fft_radix2(&mut a, false);
    fft_radix2(&mut b, false);
    for i in 0..m {
        a[i] = a[i].cmul(b[i]);
    }
    fft_radix2(&mut a, true);

    let mut out = Vec::with_capacity(n);
    for u in 0..n {
        out.push(a[u].cmul(chirp[u]));
    }
    out
}

/// Direct O(N) single-frequency DFT for exact Bluestein cross-checking.
pub fn dft_direct_pos_single(input: &[C64], u: usize) -> C64 {
    let n = input.len();
    let mut acc = C64::default();
    for (k, &val) in input.iter().enumerate() {
        let prod = ((u as u128) * (k as u128)) % (n as u128);
        let ang = 2.0 * PI * (prod as f64) / (n as f64);
        acc = acc.cadd(val.cmul(C64::cis(ang)));
    }
    acc
}

// ============================================================================
// 5. Panel 1: Twisted Elliptic Kloosterman & Full-Spectrum Character Sums
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1CurveRow {
    pub curve_id: String,
    pub family: String,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub full_order: u64,
    pub cofactor: u64,
    pub subgroup_order: u64,
    pub kloosterman_max_norm: f64,
    pub kloosterman_mean_norm: f64,
    pub kloosterman_x_max_norm: f64,
    pub kloosterman_y_max_norm: f64,
    pub kloosterman_mixed_max_norm: f64,
    pub c_max_norm: f64,
    pub c_null_mean_norm: f64,
    pub c_ratio_to_null: f64,
    pub c_parseval_rel_err: f64,
    pub c_fft_crosscheck_max_err: f64,
    pub d_max_norm: f64,
    pub d_null_mean_norm: f64,
    pub d_ratio_to_null: f64,
    pub d_parseval_rel_err: f64,
    pub mul_primitive_root: u64,
    pub mul_peak_freq: usize,
    pub mul_expected_freq: usize,
    pub mul_full_abs: f64,
    pub mul_full_coherence_ratio: f64,
    pub mul_punctured_abs: f64,
    pub mul_punctured_norm: f64,
    pub mul_null_mean_norm: f64,
    pub mul_z_score: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub rows: Vec<Panel1CurveRow>,
    pub total_curves: usize,
    pub total_kloosterman_sums: usize,
    pub max_kloosterman_norm: f64,
    pub kloosterman_slope_loglog: f64,
    pub c_geom_mean_ratio: f64,
    pub d_geom_mean_ratio: f64,
    pub c_max_over_sqrt_ln_n: f64,
    pub d_max_over_sqrt_ln_n: f64,
    pub max_fft_crosscheck_err: f64,
    pub max_parseval_rel_err: f64,
    pub min_mul_coherence_ratio: f64,
    pub max_mul_coherence_err: f64,
    pub min_mul_z_score: f64,
}

pub fn generate_panel1_curves(seeds: &SeedManifest) -> Vec<Curve> {
    let mut curves = Vec::new();
    let mut used_primes = HashSet::new();
    let mut rng_j0 = SplitMix64::new(seeds.panel1_curve_gen_j0);
    let mut rng_j1728 = SplitMix64::new(seeds.panel1_curve_gen_j1728);
    let mut rng_gen = SplitMix64::new(seeds.panel1_curve_gen_generic);

    for (i, &b) in seeds.panel1_j0_bits.iter().enumerate() {
        curves.push(find_curve(b, "j0", i, &mut rng_j0, &mut used_primes));
    }
    for (i, &b) in seeds.panel1_j1728_bits.iter().enumerate() {
        curves.push(find_curve(b, "j1728", i, &mut rng_j1728, &mut used_primes));
    }
    for (i, &b) in seeds.panel1_generic_bits.iter().enumerate() {
        curves.push(find_curve(b, "generic", i, &mut rng_gen, &mut used_primes));
    }
    curves
}

pub fn run_panel1(seeds: &SeedManifest, curves: &[Curve]) -> Panel1Summary {
    let mut rng_kl = SplitMix64::new(seeds.panel1_kloosterman_freqs);
    let mut rng_shift = SplitMix64::new(seeds.panel1_dlog_shift_a);
    let mut rng_null = SplitMix64::new(seeds.panel1_perm_null);
    let mut rng_mul = SplitMix64::new(seeds.panel1_mul_pos_control);

    let mut rows = Vec::with_capacity(curves.len());
    let mut max_kl_all = 0.0f64;
    let mut max_fft_err_all = 0.0f64;
    let mut max_parseval_err_all = 0.0f64;
    let mut min_mul_coh = 1.0f64;
    let mut max_mul_coh_err = 0.0f64;

    // Collect raw null maxima across curves to also estimate empirical null std for mul Z-score
    let mut mul_null_norms_all = Vec::new();

    for curve in curves {
        let p = curve.p;
        let n = curve.subgroup_order as usize;
        let sqrt_p = (p as f64).sqrt();
        let sqrt_n = (n as f64).sqrt();

        // Precompute Legendre table and exp(2pi i t / p) table
        let qr = build_qr_table(p);
        let mut exp_p = Vec::with_capacity(p as usize);
        let inv_p = 2.0 * PI / (p as f64);
        for t in 0..p {
            exp_p.push(C64::cis(inv_p * (t as f64)));
        }

        // (a) Twisted Elliptic Kloosterman Sums over full E(F_p)\{O}
        let affine_pts = curve.enumerate_affine();
        let mut kl_x_max = 0.0f64;
        let mut kl_y_max = 0.0f64;
        let mut kl_m_max = 0.0f64;
        let mut kl_sum_norm = 0.0f64;
        let total_kl_pairs =
            seeds.kloosterman_x_only + seeds.kloosterman_y_only + seeds.kloosterman_mixed;

        let eval_kl = |aa: u64, bb: u64| -> f64 {
            let mut acc = C64::default();
            for &(x, y) in &affine_pts {
                let chi = qr[x as usize];
                if chi == 0 {
                    continue;
                }
                let phase = ((aa * x + bb * y) % p) as usize;
                let e = exp_p[phase];
                if chi > 0 {
                    acc.re += e.re;
                    acc.im += e.im;
                } else {
                    acc.re -= e.re;
                    acc.im -= e.im;
                }
            }
            acc.abs() / sqrt_p
        };

        for _ in 0..seeds.kloosterman_x_only {
            let aa = 1 + rng_kl.gen_range(p - 1);
            let v = eval_kl(aa, 0);
            kl_x_max = kl_x_max.max(v);
            kl_sum_norm += v;
        }
        for _ in 0..seeds.kloosterman_y_only {
            let bb = 1 + rng_kl.gen_range(p - 1);
            let v = eval_kl(0, bb);
            kl_y_max = kl_y_max.max(v);
            kl_sum_norm += v;
        }
        for _ in 0..seeds.kloosterman_mixed {
            let aa = 1 + rng_kl.gen_range(p - 1);
            let bb = 1 + rng_kl.gen_range(p - 1);
            let v = eval_kl(aa, bb);
            kl_m_max = kl_m_max.max(v);
            kl_sum_norm += v;
        }
        let kl_max = kl_x_max.max(kl_y_max).max(kl_m_max);
        let kl_mean = kl_sum_norm / (total_kl_pairs as f64);
        max_kl_all = max_kl_all.max(kl_max);

        // Build exact discrete-log sequence [k]P for k = 1..N-1
        let mut x_seq = vec![0u64; n];
        let mut chi_seq = vec![0i8; n];
        let mut cur = curve.generator;
        for k in 1..n {
            if let Point::Affine(x, _) = cur {
                x_seq[k] = x;
                chi_seq[k] = qr[x as usize];
            }
            cur = curve.add(cur, curve.generator);
        }
        debug_assert_eq!(cur, Point::Inf);

        // (b1) Full-spectrum C_E(u) = sum_{k=1}^{N-1} exp(2pi i u k / N) * chi_2(x([k]P))
        let mut c_in = vec![C64::default(); n];
        let mut c_l2 = 0.0f64;
        for k in 1..n {
            let v = chi_seq[k] as f64;
            c_in[k] = C64::new(v, 0.0);
            c_l2 += v * v;
        }
        let c_hat = dft_bluestein_pos(&c_in);
        let c_parseval_lhs: f64 = c_hat.iter().map(|z| z.norm_sq()).sum();
        let c_parseval_rhs = (n as f64) * c_l2;
        let c_parseval_err = (c_parseval_lhs - c_parseval_rhs).abs() / c_parseval_rhs.max(1.0);
        max_parseval_err_all = max_parseval_err_all.max(c_parseval_err);

        // Direct O(N) cross-check on deterministic frequencies
        let mut fft_err = 0.0f64;
        for j in 0..seeds.fft_direct_crosscheck_freqs {
            let u = 1 + ((j * (n - 1) / seeds.fft_direct_crosscheck_freqs.max(1)) % (n - 1));
            let direct = dft_direct_pos_single(&c_in, u);
            let err = c_hat[u].csub(direct).abs();
            fft_err = fft_err.max(err);
        }
        max_fft_err_all = max_fft_err_all.max(fft_err);

        let c_max_norm = c_hat[1..n]
            .iter()
            .map(|z| z.abs())
            .fold(0.0f64, f64::max)
            / sqrt_n;

        // Matched random_permutation_null for C_E
        let mut perm_chi: Vec<i8> = chi_seq[1..n].to_vec();
        let mut c_null_acc = 0.0f64;
        for _ in 0..seeds.perm_null_replicates {
            rng_null.shuffle(&mut perm_chi);
            let mut in_null = vec![C64::default(); n];
            for k in 1..n {
                in_null[k] = C64::new(perm_chi[k - 1] as f64, 0.0);
            }
            let hat_null = dft_bluestein_pos(&in_null);
            let mx = hat_null[1..n]
                .iter()
                .map(|z| z.abs())
                .fold(0.0f64, f64::max)
                / sqrt_n;
            c_null_acc += mx;
        }
        let c_null_mean = c_null_acc / (seeds.perm_null_replicates as f64);

        // (b2) Full-spectrum D_E(u, a) across 4 deterministic shifts a in F_p^*
        let mut d_max_norm = 0.0f64;
        let mut d_parseval_err = 0.0f64;
        let mut shifts = Vec::with_capacity(seeds.dlog_additive_shifts_per_curve);
        for _ in 0..seeds.dlog_additive_shifts_per_curve {
            shifts.push(1 + rng_shift.gen_range(p - 1));
        }
        for &aa in &shifts {
            let mut d_in = vec![C64::default(); n];
            for k in 1..n {
                let ph = ((aa * x_seq[k]) % p) as usize;
                d_in[k] = exp_p[ph];
            }
            let d_hat = dft_bluestein_pos(&d_in);
            let lhs: f64 = d_hat.iter().map(|z| z.norm_sq()).sum();
            let rhs = (n as f64) * ((n - 1) as f64);
            let perr = (lhs - rhs).abs() / rhs.max(1.0);
            d_parseval_err = d_parseval_err.max(perr);
            max_parseval_err_all = max_parseval_err_all.max(perr);
            let mx = d_hat[1..n]
                .iter()
                .map(|z| z.abs())
                .fold(0.0f64, f64::max)
                / sqrt_n;
            d_max_norm = d_max_norm.max(mx);
        }

        // Matched random_permutation_null for D_E (same number of shifts, permuted x_seq)
        let mut perm_x: Vec<u64> = x_seq[1..n].to_vec();
        let mut d_null_acc = 0.0f64;
        for _ in 0..seeds.perm_null_replicates {
            rng_null.shuffle(&mut perm_x);
            let mut rep_max = 0.0f64;
            for &aa in &shifts {
                let mut d_in = vec![C64::default(); n];
                for k in 1..n {
                    let ph = ((aa * perm_x[k - 1]) % p) as usize;
                    d_in[k] = exp_p[ph];
                }
                let d_hat = dft_bluestein_pos(&d_in);
                let mx = d_hat[1..n]
                    .iter()
                    .map(|z| z.abs())
                    .fold(0.0f64, f64::max)
                    / sqrt_n;
                rep_max = rep_max.max(mx);
            }
            d_null_acc += rep_max;
        }
        let d_null_mean = d_null_acc / (seeds.perm_null_replicates as f64);

        // (c) Positive Control: F_p^* Multiplicative Group
        let g = smallest_primitive_root(p);
        let m_ord = (p - 1) as usize;
        let sqrt_m = (m_ord as f64).sqrt();
        let mut mul_full_in = vec![C64::default(); m_ord];
        let mut mul_punc_in = vec![C64::default(); m_ord];
        let mut gk = 1u64;
        let mut mul_chi = Vec::with_capacity(m_ord);
        for k in 0..m_ord {
            let ch = qr[gk as usize];
            mul_chi.push(ch);
            mul_full_in[k] = C64::new(ch as f64, 0.0);
            if k >= 1 {
                mul_punc_in[k] = C64::new(ch as f64, 0.0);
            }
            gk = mod_mul(gk, g, p);
        }
        let mul_full_hat = dft_bluestein_pos(&mul_full_in);
        let mul_punc_hat = dft_bluestein_pos(&mul_punc_in);

        let expected_u = m_ord / 2;
        let mut peak_u = 1usize;
        let mut peak_val = 0.0f64;
        for (u, z) in mul_punc_hat.iter().enumerate().skip(1) {
            let v = z.abs();
            if v > peak_val {
                peak_val = v;
                peak_u = u;
            }
        }
        let mul_full_abs = mul_full_hat[expected_u].abs();
        let mul_coh_ratio = mul_full_abs / (m_ord as f64);
        let mul_coh_err = (mul_full_abs - (m_ord as f64)).abs();
        min_mul_coh = min_mul_coh.min(mul_coh_ratio);
        max_mul_coh_err = max_mul_coh_err.max(mul_coh_err);

        // Permutation null on F_p^* chi sequence
        let mut perm_mul = mul_chi[1..m_ord].to_vec();
        let mut mul_null_vals = Vec::with_capacity(seeds.perm_null_replicates);
        for _ in 0..seeds.perm_null_replicates {
            rng_mul.shuffle(&mut perm_mul);
            let mut in_null = vec![C64::default(); m_ord];
            for k in 1..m_ord {
                in_null[k] = C64::new(perm_mul[k - 1] as f64, 0.0);
            }
            let hat = dft_bluestein_pos(&in_null);
            let mx = hat[1..m_ord]
                .iter()
                .map(|z| z.abs())
                .fold(0.0f64, f64::max)
                / sqrt_m;
            mul_null_vals.push(mx);
            mul_null_norms_all.push(mx);
        }
        let mul_null_mean: f64 =
            mul_null_vals.iter().sum::<f64>() / (mul_null_vals.len() as f64);
        let mul_punc_norm = peak_val / sqrt_m;

        rows.push(Panel1CurveRow {
            curve_id: curve.id.clone(),
            family: curve.family.clone(),
            bits: curve.bits,
            p,
            a: curve.a,
            b: curve.b,
            full_order: curve.full_order,
            cofactor: curve.cofactor,
            subgroup_order: curve.subgroup_order,
            kloosterman_max_norm: kl_max,
            kloosterman_mean_norm: kl_mean,
            kloosterman_x_max_norm: kl_x_max,
            kloosterman_y_max_norm: kl_y_max,
            kloosterman_mixed_max_norm: kl_m_max,
            c_max_norm,
            c_null_mean_norm: c_null_mean,
            c_ratio_to_null: c_max_norm / c_null_mean.max(1e-12),
            c_parseval_rel_err: c_parseval_err,
            c_fft_crosscheck_max_err: fft_err,
            d_max_norm,
            d_null_mean_norm: d_null_mean,
            d_ratio_to_null: d_max_norm / d_null_mean.max(1e-12),
            d_parseval_rel_err: d_parseval_err,
            mul_primitive_root: g,
            mul_peak_freq: peak_u,
            mul_expected_freq: expected_u,
            mul_full_abs,
            mul_full_coherence_ratio: mul_coh_ratio,
            mul_punctured_abs: peak_val,
            mul_punctured_norm: mul_punc_norm,
            mul_null_mean_norm: mul_null_mean,
            mul_z_score: 0.0, // populated with pooled null std below
        });
    }

    // Pooled null standard deviation for extreme-value Z-score (and conservative floor 0.35)
    let mean_null_all =
        mul_null_norms_all.iter().sum::<f64>() / (mul_null_norms_all.len().max(1) as f64);
    let var_null_all = mul_null_norms_all
        .iter()
        .map(|&v| (v - mean_null_all) * (v - mean_null_all))
        .sum::<f64>()
        / (mul_null_norms_all.len().saturating_sub(1).max(1) as f64);
    let pooled_std = var_null_all.sqrt().max(0.35);

    let mut min_mul_z = f64::INFINITY;
    let mut sum_log_c_ratio = 0.0f64;
    let mut sum_log_d_ratio = 0.0f64;
    let mut max_c_over_sqrt_ln = 0.0f64;
    let mut max_d_over_sqrt_ln = 0.0f64;

    // Fit log-log slope of kloosterman_max_norm vs p
    let mut xs = Vec::with_capacity(rows.len());
    let mut ys = Vec::with_capacity(rows.len());

    for row in &mut rows {
        row.mul_z_score = (row.mul_punctured_norm - row.mul_null_mean_norm) / pooled_std;
        min_mul_z = min_mul_z.min(row.mul_z_score);
        sum_log_c_ratio += row.c_ratio_to_null.ln();
        sum_log_d_ratio += row.d_ratio_to_null.ln();
        let s_ln = (row.subgroup_order as f64).ln().sqrt();
        max_c_over_sqrt_ln = max_c_over_sqrt_ln.max(row.c_max_norm / s_ln);
        max_d_over_sqrt_ln = max_d_over_sqrt_ln.max(row.d_max_norm / s_ln);
        xs.push((row.p as f64).ln());
        ys.push(row.kloosterman_max_norm.ln());
    }
    let nf = rows.len() as f64;
    let xm = xs.iter().sum::<f64>() / nf;
    let ym = ys.iter().sum::<f64>() / nf;
    let num: f64 = xs
        .iter()
        .zip(&ys)
        .map(|(&x, &y)| (x - xm) * (y - ym))
        .sum();
    let den: f64 = xs.iter().map(|&x| (x - xm) * (x - xm)).sum();
    let kl_slope = if den > 1e-12 { num / den } else { 0.0 };

    let total_kl_pairs =
        seeds.kloosterman_x_only + seeds.kloosterman_y_only + seeds.kloosterman_mixed;
    Panel1Summary {
        total_curves: rows.len(),
        total_kloosterman_sums: rows.len() * total_kl_pairs,
        max_kloosterman_norm: max_kl_all,
        kloosterman_slope_loglog: kl_slope,
        c_geom_mean_ratio: (sum_log_c_ratio / nf).exp(),
        d_geom_mean_ratio: (sum_log_d_ratio / nf).exp(),
        c_max_over_sqrt_ln_n: max_c_over_sqrt_ln,
        d_max_over_sqrt_ln_n: max_d_over_sqrt_ln,
        max_fft_crosscheck_err: max_fft_err_all,
        max_parseval_rel_err: max_parseval_err_all,
        min_mul_coherence_ratio: min_mul_coh,
        max_mul_coherence_err: max_mul_coh_err,
        min_mul_z_score: min_mul_z,
        rows,
    }
}

// ============================================================================
// 6. Panel 2: Exact Modular Linear Algebra, Strassen Commutator & Gram SVD
// ============================================================================

/// Exact rank over F_p of an `nrows x ncols` dense row-major matrix.
pub fn rank_mod_p(mut mat: Vec<Vec<u64>>, p: u64) -> usize {
    if mat.is_empty() || mat[0].is_empty() {
        return 0;
    }
    let nrows = mat.len();
    let ncols = mat[0].len();
    let mut r = 0usize;
    for c in 0..ncols {
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let piv = match piv {
            Some(i) => i,
            None => continue,
        };
        mat.swap(r, piv);
        let inv = mod_inv(mat[r][c], p).expect("nonzero mod prime");
        let piv_row = mat[r].clone();
        for row in mat.iter_mut().skip(r + 1) {
            if row[c] != 0 {
                let factor = mod_mul(row[c], inv, p);
                for j in c..ncols {
                    let sub = mod_mul(factor, piv_row[j], p);
                    row[j] = mod_sub(row[j], sub, p);
                }
            }
        }
        r += 1;
        if r == nrows {
            break;
        }
    }
    r
}

/// Exact rank over F_2 of a binary matrix given as row-wise list of active column indices.
pub fn rank_mod_2_sparse(nrows: usize, ncols: usize, entries: &[(usize, usize)]) -> usize {
    if entries.is_empty() || nrows == 0 || ncols == 0 {
        return 0;
    }
    let words = ncols.div_ceil(64);
    let mut rows = vec![vec![0u64; words]; nrows];
    for &(r, c) in entries {
        rows[r][c / 64] ^= 1u64 << (c % 64);
    }
    let mut rank = 0usize;
    for c in 0..ncols {
        let w = c / 64;
        let bit = 1u64 << (c % 64);
        let mut piv = None;
        for (i, row) in rows.iter().enumerate().skip(rank) {
            if row[w] & bit != 0 {
                piv = Some(i);
                break;
            }
        }
        let piv = match piv {
            Some(i) => i,
            None => continue,
        };
        rows.swap(rank, piv);
        let piv_row = rows[rank].clone();
        for row in rows.iter_mut().skip(rank + 1) {
            if row[w] & bit != 0 {
                for j in w..words {
                    row[j] ^= piv_row[j];
                }
            }
        }
        rank += 1;
        if rank == nrows {
            break;
        }
    }
    rank
}

/// Select a maximal invertible `r x r` pivot submatrix `(pivot_rows, pivot_cols)` of `a` mod `p`.
pub fn maximal_invertible_submatrix(a: &[Vec<u64>], p: u64) -> (Vec<usize>, Vec<usize>) {
    let n = a.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let mut work = a.to_vec();
    let mut row_perm: Vec<usize> = (0..n).collect();
    let mut piv_rows = Vec::new();
    let mut piv_cols = Vec::new();
    let mut r = 0usize;

    for c in 0..n {
        let mut piv = None;
        for (i, row) in work.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let piv = match piv {
            Some(i) => i,
            None => continue,
        };
        work.swap(r, piv);
        row_perm.swap(r, piv);
        piv_rows.push(row_perm[r]);
        piv_cols.push(c);
        let inv = mod_inv(work[r][c], p).expect("nonzero pivot");
        let piv_row = work[r].clone();
        for row in work.iter_mut().skip(r + 1) {
            if row[c] != 0 {
                let factor = mod_mul(row[c], inv, p);
                for j in c..n {
                    let sub = mod_mul(factor, piv_row[j], p);
                    row[j] = mod_sub(row[j], sub, p);
                }
            }
        }
        r += 1;
        if r == n {
            break;
        }
    }
    (piv_rows, piv_cols)
}

pub fn extract_submatrix(m: &[Vec<u64>], rows: &[usize], cols: &[usize]) -> Vec<Vec<u64>> {
    rows.iter()
        .map(|&r| cols.iter().map(|&c| m[r][c]).collect())
        .collect()
}

pub fn invert_matrix_mod_p(a: &[Vec<u64>], p: u64) -> Option<Vec<Vec<u64>>> {
    let n = a.len();
    if n == 0 {
        return Some(Vec::new());
    }
    let mut aug = vec![vec![0u64; 2 * n]; n];
    for i in 0..n {
        for j in 0..n {
            aug[i][j] = a[i][j] % p;
        }
        aug[i][n + i] = 1;
    }
    for i in 0..n {
        let mut piv = None;
        for (r, row) in aug.iter().enumerate().skip(i) {
            if row[i] != 0 {
                piv = Some(r);
                break;
            }
        }
        let piv = piv?;
        aug.swap(i, piv);
        let inv = mod_inv(aug[i][i], p)?;
        for val in aug[i].iter_mut().skip(i) {
            *val = mod_mul(*val, inv, p);
        }
        let piv_row = aug[i].clone();
        for (r, row) in aug.iter_mut().enumerate() {
            if r != i && row[i] != 0 {
                let factor = row[i];
                for j in i..(2 * n) {
                    let sub = mod_mul(factor, piv_row[j], p);
                    row[j] = mod_sub(row[j], sub, p);
                }
            }
        }
    }
    Some(aug.into_iter().map(|row| row[n..].to_vec()).collect())
}

pub fn matmul_mod_p(a: &[Vec<u64>], b: &[Vec<u64>], p: u64) -> Vec<Vec<u64>> {
    let n = a.len();
    let mut out = vec![vec![0u64; n]; n];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i][k];
            if aik == 0 {
                continue;
            }
            for j in 0..n {
                let bkj = b[k][j];
                if bkj != 0 {
                    out[i][j] = mod_add(out[i][j], mod_mul(aik, bkj, p), p);
                }
            }
        }
    }
    out
}

/// Cyclic Jacobi eigendecomposition of an `n x n` real symmetric PSD matrix.
/// Returns sorted descending eigenvalues (clamped to >= 0).
#[allow(clippy::needless_range_loop)]
pub fn symmetric_eigenvalues_jacobi(mut g: Vec<Vec<f64>>) -> Vec<f64> {
    let n = g.len();
    if n == 0 {
        return Vec::new();
    }
    for _sweep in 0..64 {
        let mut max_off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = g[p][q];
                let abs_apq = apq.abs();
                if abs_apq > max_off {
                    max_off = abs_apq;
                }
                if abs_apq <= 1e-13 {
                    continue;
                }
                let app = g[p][p];
                let aqq = g[q][q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                g[p][p] = app - t * apq;
                g[q][q] = aqq + t * apq;
                g[p][q] = 0.0;
                g[q][p] = 0.0;
                for k in 0..n {
                    if k != p && k != q {
                        let gkp = g[k][p];
                        let gkq = g[k][q];
                        let np = c * gkp - s * gkq;
                        let nq = s * gkp + c * gkq;
                        g[k][p] = np;
                        g[p][k] = np;
                        g[k][q] = nq;
                        g[q][k] = nq;
                    }
                }
            }
        }
        if max_off <= 1e-12 {
            break;
        }
    }
    let mut eigs: Vec<f64> = (0..n).map(|i| g[i][i].max(0.0)).collect();
    eigs.sort_by(|a, b| b.total_cmp(a));
    eigs
}

#[derive(Clone, Debug)]
pub struct TensorMetrics {
    pub nnz: usize,
    pub rank_fp_m1: usize,
    pub rank_fp_m2: usize,
    pub rank_fp_m3: usize,
    pub rank_f2_m1: usize,
    pub rank_f2_m2: usize,
    pub rank_f2_m3: usize,
    pub max_single_slice_rank_fp: usize,
    pub slice_injectivity_exact: bool,
    pub max_comb_slice_rank_fp: usize,
    pub strassen_best_r: usize,
    pub strassen_best_comm_rank: usize,
    pub strassen_lower_bound: usize,
    pub gram_num_rank: usize,
    pub gram_top1_energy: f64,
    pub gram_eff_rank: f64,
}

/// Evaluate exact flattening ranks (F_p, F_2), slice ranks, Strassen commutator bound,
/// and real Gram SVD spectrum on a sparse `{0, 1}^{B x B x B}` tensor.
pub fn analyze_sparse_tensor(
    b_dim: usize,
    p: u64,
    triples: &[(usize, usize, usize)],
    slice_comb_probes: usize,
    strassen_probe_triples: usize,
    rng: &mut SplitMix64,
) -> TensorMetrics {
    let nnz = triples.len();
    if nnz == 0 {
        return TensorMetrics {
            nnz: 0,
            rank_fp_m1: 0,
            rank_fp_m2: 0,
            rank_fp_m3: 0,
            rank_f2_m1: 0,
            rank_f2_m2: 0,
            rank_f2_m3: 0,
            max_single_slice_rank_fp: 0,
            slice_injectivity_exact: true,
            max_comb_slice_rank_fp: 0,
            strassen_best_r: 0,
            strassen_best_comm_rank: 0,
            strassen_lower_bound: 0,
            gram_num_rank: 0,
            gram_top1_energy: 0.0,
            gram_eff_rank: 0.0,
        };
    }

    // Helper for mode unfolding ranks over F_p and F_2 using compressed active columns
    let unfolding_ranks = |mode: usize| -> (usize, usize) {
        let mut col_map: HashMap<usize, usize> = HashMap::new();
        let mut pairs = Vec::with_capacity(nnz);
        for &(i, j, k) in triples {
            let (row, raw_col) = match mode {
                1 => (i, j * b_dim + k),
                2 => (j, i * b_dim + k),
                _ => (k, i * b_dim + j),
            };
            let next_id = col_map.len();
            let col = *col_map.entry(raw_col).or_insert(next_id);
            pairs.push((row, col));
        }
        let ncols = col_map.len();
        let mut mat_fp = vec![vec![0u64; ncols]; b_dim];
        for &(r, c) in &pairs {
            mat_fp[r][c] = mod_add(mat_fp[r][c], 1, p);
        }
        let r_fp = rank_mod_p(mat_fp, p);
        let r_f2 = rank_mod_2_sparse(b_dim, ncols, &pairs);
        (r_fp, r_f2)
    };

    let (rank_fp_m1, rank_f2_m1) = unfolding_ranks(1);
    let (rank_fp_m2, rank_f2_m2) = unfolding_ranks(2);
    let (rank_fp_m3, rank_f2_m3) = unfolding_ranks(3);

    // Group triples by slice i
    let mut slices: Vec<Vec<(usize, usize)>> = vec![Vec::new(); b_dim];
    for &(i, j, k) in triples {
        slices[i].push((j, k));
    }

    // Individual slice ranks & exact partial-permutation injectivity check
    let mut max_single_slice_rank = 0usize;
    let mut slice_inj_ok = true;
    for sl in &slices {
        if sl.is_empty() {
            continue;
        }
        let mut seen_r = HashSet::new();
        let mut seen_c = HashSet::new();
        let mut partial_perm = true;
        for &(r, c) in sl {
            if !seen_r.insert(r) || !seen_c.insert(c) {
                partial_perm = false;
            }
        }
        let r_sl = if partial_perm {
            sl.len()
        } else {
            let mut m = vec![vec![0u64; b_dim]; b_dim];
            for &(r, c) in sl {
                m[r][c] = mod_add(m[r][c], 1, p);
            }
            rank_mod_p(m, p)
        };
        if partial_perm && r_sl != sl.len() {
            slice_inj_ok = false;
        }
        if !partial_perm {
            slice_inj_ok = false;
        }
        max_single_slice_rank = max_single_slice_rank.max(r_sl);
    }

    // Helper to build M(u) = sum_i u_i S_i mod p
    let build_comb = |u: &[u64]| -> Vec<Vec<u64>> {
        let mut m = vec![vec![0u64; b_dim]; b_dim];
        for (i, sl) in slices.iter().enumerate() {
            let ui = u[i];
            if ui == 0 {
                continue;
            }
            for &(j, k) in sl {
                m[j][k] = mod_add(m[j][k], ui, p);
            }
        }
        m
    };

    // Linear-combination slice rank probes
    let mut max_comb_rank = max_single_slice_rank;
    for _ in 0..slice_comb_probes {
        let u: Vec<u64> = (0..b_dim).map(|_| 1 + rng.gen_range(p - 1)).collect();
        let r = rank_mod_p(build_comb(&u), p);
        max_comb_rank = max_comb_rank.max(r);
    }

    // Strassen 1983 commutator lower bound: R(T) >= r + ceil(rank(B_sub A_sub^-1 C_sub - C_sub A_sub^-1 B_sub) / 2)
    let mut best_strassen = rank_fp_m1
        .max(rank_fp_m2)
        .max(rank_fp_m3)
        .max(max_comb_rank);
    let mut best_r = 0usize;
    let mut best_comm = 0usize;

    for _ in 0..strassen_probe_triples {
        let u: Vec<u64> = (0..b_dim).map(|_| 1 + rng.gen_range(p - 1)).collect();
        let v: Vec<u64> = (0..b_dim).map(|_| 1 + rng.gen_range(p - 1)).collect();
        let w: Vec<u64> = (0..b_dim).map(|_| 1 + rng.gen_range(p - 1)).collect();
        let a_mat = build_comb(&u);
        let (pr, pc) = maximal_invertible_submatrix(&a_mat, p);
        let r = pr.len();
        if r == 0 {
            continue;
        }
        let b_mat = build_comb(&v);
        let c_mat = build_comb(&w);
        let a_sub = extract_submatrix(&a_mat, &pr, &pc);
        let b_sub = extract_submatrix(&b_mat, &pr, &pc);
        let c_sub = extract_submatrix(&c_mat, &pr, &pc);
        if let Some(a_inv) = invert_matrix_mod_p(&a_sub, p) {
            let ba = matmul_mod_p(&b_sub, &a_inv, p);
            let ca = matmul_mod_p(&c_sub, &a_inv, p);
            let bac = matmul_mod_p(&ba, &c_sub, p);
            let cab = matmul_mod_p(&ca, &b_sub, p);
            let mut comm = vec![vec![0u64; r]; r];
            for i in 0..r {
                for j in 0..r {
                    comm[i][j] = mod_sub(bac[i][j], cab[i][j], p);
                }
            }
            let c_rank = rank_mod_p(comm, p);
            let bound = r + c_rank.div_ceil(2);
            if bound > best_strassen || (bound == best_strassen && c_rank > best_comm) {
                best_strassen = bound;
                best_r = r;
                best_comm = c_rank;
            }
        }
    }

    // Real B x B Gram matrix G = T_(1) T_(1)^T: G[i1][i2] = |{(j,k) : T(i1,j,k)=1 and T(i2,j,k)=1}|
    let mut by_jk: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for &(i, j, k) in triples {
        by_jk.entry((j, k)).or_default().push(i);
    }
    let mut gram = vec![vec![0.0f64; b_dim]; b_dim];
    for idxs in by_jk.values() {
        for &i1 in idxs {
            for &i2 in idxs {
                gram[i1][i2] += 1.0;
            }
        }
    }
    let eigs = symmetric_eigenvalues_jacobi(gram);
    let total_energy: f64 = eigs.iter().sum();
    let top1 = if total_energy > 0.0 {
        eigs[0] / total_energy
    } else {
        0.0
    };
    let thresh = eigs.first().copied().unwrap_or(0.0) * 1e-9;
    let num_rank = eigs.iter().filter(|&&v| v > thresh && v > 1e-12).count();
    let mut entropy = 0.0f64;
    if total_energy > 0.0 {
        for &v in &eigs {
            let pr = v / total_energy;
            if pr > 1e-15 {
                entropy -= pr * pr.ln();
            }
        }
    }
    let eff_rank = if total_energy > 0.0 {
        entropy.exp()
    } else {
        0.0
    };

    TensorMetrics {
        nnz,
        rank_fp_m1,
        rank_fp_m2,
        rank_fp_m3,
        rank_f2_m1,
        rank_f2_m2,
        rank_f2_m3,
        max_single_slice_rank_fp: max_single_slice_rank,
        slice_injectivity_exact: slice_inj_ok,
        max_comb_slice_rank_fp: max_comb_rank,
        strassen_best_r: best_r,
        strassen_best_comm_rank: best_comm,
        strassen_lower_bound: best_strassen,
        gram_num_rank: num_rank,
        gram_top1_energy: top1,
        gram_eff_rank: eff_rank,
    }
}

pub fn build_factor_base(
    curve: &Curve,
    b_dim: usize,
    family: &str,
    rng: &mut SplitMix64,
) -> Vec<Point> {
    if family == "planted_group_ap" {
        let mut pts = Vec::with_capacity(b_dim);
        let mut cur = curve.generator;
        for _ in 0..b_dim {
            pts.push(cur);
            cur = curve.add(cur, curve.generator);
        }
        return pts;
    }

    let qr = build_qr_table(curve.p);
    let half_p = (curve.p - 1) / 2;
    let mut canon = Vec::new();
    for x in 0..curve.p {
        let x2 = mod_mul(x, x, curve.p);
        let x3 = mod_mul(x2, x, curve.p);
        let rhs = mod_add(
            mod_add(x3, mod_mul(curve.a, x, curve.p), curve.p),
            curve.b,
            curve.p,
        );
        if rhs == 0 {
            continue;
        }
        if qr[rhs as usize] == 1 {
            if let Some(y) = sqrt_mod_p(rhs, curve.p) {
                let yc = y.min(curve.p - y);
                if yc <= half_p {
                    if family == "qr_coset_x" && qr[x as usize] != 1 {
                        continue;
                    }
                    canon.push(Point::Affine(x, yc));
                    if (family == "interval_x" || family == "qr_coset_x") && canon.len() == b_dim {
                        return canon;
                    }
                }
            }
        }
    }
    if family == "random_x" {
        rng.shuffle(&mut canon);
        canon.truncate(b_dim);
    }
    canon
}

/// Build homogeneous `P_i + P_j = P_k` relation triples.
pub fn build_homogeneous_tensor(curve: &Curve, fb: &[Point]) -> Vec<(usize, usize, usize)> {
    let mut idx_map: HashMap<Point, usize> = HashMap::with_capacity(fb.len() * 2);
    for (k, &pt) in fb.iter().enumerate() {
        idx_map.insert(pt, k);
    }
    let mut triples = Vec::new();
    for (i, &pi) in fb.iter().enumerate() {
        for (j, &pj) in fb.iter().enumerate() {
            let sum = curve.add(pi, pj);
            if let Some(&k) = idx_map.get(&sum) {
                triples.push((i, j, k));
            }
        }
    }
    triples
}

/// Build scalar-blind target-shifted `P_i + P_j + P_k = Q` relation triples.
pub fn build_target_tensor(curve: &Curve, fb: &[Point], q: Point) -> Vec<(usize, usize, usize)> {
    let mut rhs_map: HashMap<Point, usize> = HashMap::with_capacity(fb.len() * 2);
    for (k, &pk) in fb.iter().enumerate() {
        let q_minus_pk = curve.add(q, curve.neg(pk));
        rhs_map.insert(q_minus_pk, k);
    }
    let mut triples = Vec::new();
    for (i, &pi) in fb.iter().enumerate() {
        for (j, &pj) in fb.iter().enumerate() {
            let sum = curve.add(pi, pj);
            if let Some(&k) = rhs_map.get(&sum) {
                triples.push((i, j, k));
            }
        }
    }
    triples
}

pub fn sample_random_sparse_tensor(
    b_dim: usize,
    nnz: usize,
    rng: &mut SplitMix64,
) -> Vec<(usize, usize, usize)> {
    let total = (b_dim * b_dim * b_dim) as u64;
    let mut seen = HashSet::with_capacity(nnz * 2);
    let mut out = Vec::with_capacity(nnz);
    while out.len() < nnz {
        let flat = rng.gen_range(total) as usize;
        if seen.insert(flat) {
            let i = flat / (b_dim * b_dim);
            let rem = flat % (b_dim * b_dim);
            let j = rem / b_dim;
            let k = rem % b_dim;
            out.push((i, j, k));
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct Panel2CellRow {
    pub curve_id: String,
    pub curve_family: String,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub b_dim: usize,
    pub fb_family: String,
    pub tensor_kind: String, // "homogeneous" or "target_q"
    pub expected_nnz: f64,
    pub metrics: TensorMetrics,
    pub null_mean_rank_fp_m1: f64,
    pub null_mean_strassen_lb: f64,
    pub null_mean_comm_rank: f64,
    pub null_mean_gram_top1: f64,
    pub null_mean_gram_eff_rank: f64,
}

#[derive(Clone, Debug)]
pub struct RhoBitSummary {
    pub bits: u32,
    pub solves: usize,
    pub verified: usize,
    pub mean_ops: f64,
    pub mean_s_rho: f64,
    pub mean_restarts: f64,
    pub b_target_n_third: f64,
    pub mitm_s_tensor_n_sixth: f64,
    pub homog_b_sqrt_n: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub cells: Vec<Panel2CellRow>,
    pub rho_by_bits: Vec<RhoBitSummary>,
    pub total_rho_solves: usize,
    pub total_rho_verified: usize,
    pub overall_mean_s_rho: f64,
    pub planted_ap_cells: usize,
    pub planted_ap_max_comm_rank: usize,
    pub planted_ap_all_flatten_eq_b_minus_1: bool,
    pub elliptic_homog_all_slice_injective: bool,
    pub dense_natural_mean_strassen_over_flat: f64,
    pub dense_natural_mean_strassen_over_null: f64,
    pub dense_natural_mean_nnz_over_expected: f64,
    pub dense_ap_vs_random_top1_ratio: f64,
}

pub fn generate_panel2_curves(seeds: &SeedManifest) -> Vec<Curve> {
    let mut curves = Vec::new();
    let mut used = HashSet::new();
    let mut rng = SplitMix64::new(seeds.panel2_curve_gen);
    for (i, &b) in seeds.panel2_generic_bits.iter().enumerate() {
        curves.push(find_curve(b, "generic", i, &mut rng, &mut used));
    }
    for (i, &b) in seeds.panel2_j0_bits.iter().enumerate() {
        curves.push(find_curve(b, "j0", i, &mut rng, &mut used));
    }
    curves
}

pub fn run_panel2(
    seeds: &SeedManifest,
    p2_curves: &[Curve],
    p1_curves: &[Curve],
) -> Panel2Summary {
    let mut rng_fb = SplitMix64::new(seeds.panel2_random_fb);
    let mut rng_q = SplitMix64::new(seeds.panel2_target_q);
    let mut rng_probe = SplitMix64::new(seeds.panel2_strassen_probes);
    let mut rng_null = SplitMix64::new(seeds.panel2_sparse_null);

    let mut cells = Vec::new();
    let mut planted_ap_cells = 0usize;
    let mut planted_ap_max_comm = 0usize;
    let mut planted_ap_all_flat_ok = true;
    let mut elliptic_homog_inj_ok = true;

    let mut dense_strassen_over_flat = Vec::new();
    let mut dense_strassen_over_null = Vec::new();
    let mut dense_nnz_over_exp = Vec::new();
    let mut dense_ap_top1 = Vec::new();
    let mut dense_rand_top1 = Vec::new();

    for curve in p2_curves {
        let d_target = 1 + rng_q.gen_range(curve.subgroup_order - 1);
        let q_pt = curve.mul(d_target, curve.generator);
        let n_f = curve.subgroup_order as f64;

        for &b_dim in &seeds.factor_base_sizes {
            let exp_nnz = ((b_dim * b_dim * b_dim) as f64) / n_f;

            // 1. Positive control: planted_group_ap (homogeneous)
            let fb_ap = build_factor_base(curve, b_dim, "planted_group_ap", &mut rng_fb);
            let t_ap = build_homogeneous_tensor(curve, &fb_ap);
            let m_ap = analyze_sparse_tensor(
                b_dim,
                curve.p,
                &t_ap,
                seeds.slice_comb_probes,
                seeds.strassen_probe_triples,
                &mut rng_probe,
            );
            planted_ap_cells += 1;
            planted_ap_max_comm = planted_ap_max_comm.max(m_ap.strassen_best_comm_rank);
            if m_ap.rank_fp_m1 != b_dim - 1
                || m_ap.rank_fp_m2 != b_dim - 1
                || m_ap.rank_fp_m3 != b_dim - 1
            {
                planted_ap_all_flat_ok = false;
            }
            if !m_ap.slice_injectivity_exact {
                elliptic_homog_inj_ok = false;
            }
            if curve.bits <= 11 && b_dim == 64 {
                dense_ap_top1.push(m_ap.gram_top1_energy);
            }
            cells.push(Panel2CellRow {
                curve_id: curve.id.clone(),
                curve_family: curve.family.clone(),
                bits: curve.bits,
                p: curve.p,
                n: curve.subgroup_order,
                b_dim,
                fb_family: "planted_group_ap".to_string(),
                tensor_kind: "homogeneous".to_string(),
                expected_nnz: (b_dim * (b_dim - 1) / 2) as f64,
                metrics: m_ap,
                null_mean_rank_fp_m1: 0.0,
                null_mean_strassen_lb: 0.0,
                null_mean_comm_rank: 0.0,
                null_mean_gram_top1: 0.0,
                null_mean_gram_eff_rank: 0.0,
            });

            // 2. Natural families: interval_x, qr_coset_x, random_x (homogeneous & target_q)
            for &fam in &["interval_x", "qr_coset_x", "random_x"] {
                let fb = build_factor_base(curve, b_dim, fam, &mut rng_fb);
                if fb.len() < b_dim {
                    continue;
                }
                for &(kind, is_homog) in &[("homogeneous", true), ("target_q", false)] {
                    let triples = if is_homog {
                        build_homogeneous_tensor(curve, &fb)
                    } else {
                        build_target_tensor(curve, &fb, q_pt)
                    };
                    let met = analyze_sparse_tensor(
                        b_dim,
                        curve.p,
                        &triples,
                        seeds.slice_comb_probes,
                        seeds.strassen_probe_triples,
                        &mut rng_probe,
                    );
                    if is_homog && !met.slice_injectivity_exact {
                        elliptic_homog_inj_ok = false;
                    }

                    // Exact-nnz random_sparse_tensor_null replicates
                    let mut n_r1 = 0.0f64;
                    let mut n_slb = 0.0f64;
                    let mut n_comm = 0.0f64;
                    let mut n_top1 = 0.0f64;
                    let mut n_eff = 0.0f64;
                    let reps = seeds.sparse_null_replicates;
                    for _ in 0..reps {
                        let null_t = sample_random_sparse_tensor(b_dim, met.nnz, &mut rng_null);
                        let nm = analyze_sparse_tensor(
                            b_dim,
                            curve.p,
                            &null_t,
                            seeds.slice_comb_probes,
                            seeds.strassen_probe_triples,
                            &mut rng_probe,
                        );
                        n_r1 += nm.rank_fp_m1 as f64;
                        n_slb += nm.strassen_lower_bound as f64;
                        n_comm += nm.strassen_best_comm_rank as f64;
                        n_top1 += nm.gram_top1_energy;
                        n_eff += nm.gram_eff_rank;
                    }
                    let rf = reps as f64;
                    n_r1 /= rf;
                    n_slb /= rf;
                    n_comm /= rf;
                    n_top1 /= rf;
                    n_eff /= rf;

                    if curve.bits <= 11 && b_dim >= 48 {
                        if met.rank_fp_m1 > 0 {
                            dense_strassen_over_flat
                                .push((met.strassen_lower_bound as f64) / (met.rank_fp_m1 as f64));
                        }
                        if n_slb > 0.0 {
                            dense_strassen_over_null.push((met.strassen_lower_bound as f64) / n_slb);
                        }
                    }
                    if exp_nnz >= 20.0 {
                        dense_nnz_over_exp.push((met.nnz as f64) / exp_nnz);
                    }
                    if curve.bits <= 11 && b_dim == 64 && fam == "random_x" && is_homog {
                        dense_rand_top1.push(met.gram_top1_energy);
                    }

                    cells.push(Panel2CellRow {
                        curve_id: curve.id.clone(),
                        curve_family: curve.family.clone(),
                        bits: curve.bits,
                        p: curve.p,
                        n: curve.subgroup_order,
                        b_dim,
                        fb_family: fam.to_string(),
                        tensor_kind: kind.to_string(),
                        expected_nnz: exp_nnz,
                        metrics: met,
                        null_mean_rank_fp_m1: n_r1,
                        null_mean_strassen_lb: n_slb,
                        null_mean_comm_rank: n_comm,
                        null_mean_gram_top1: n_top1,
                        null_mean_gram_eff_rank: n_eff,
                    });
                }
            }
        }
    }

    // 3. Matched W=16 cycle-free Pollard rho baseline across all 48 Panel-1 curves (12..18b)
    let mut rng_rt = SplitMix64::new(seeds.panel2_rho_targets);
    let mut rng_rw = SplitMix64::new(seeds.panel2_rho_walks);
    let mut by_bits: HashMap<u32, (usize, usize, f64, f64, f64, f64)> = HashMap::new();
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut sum_s_rho_all = 0.0f64;

    for curve in p1_curves {
        let n = curve.subgroup_order;
        let sqrt_n = (n as f64).sqrt();
        for _ in 0..seeds.rho_targets_per_curve {
            let d = 1 + rng_rt.gen_range(n - 1);
            let q_pt = curve.mul(d, curve.generator);
            let res = pollard_rho_w16(curve, q_pt, seeds.rho_walk_width, &mut rng_rw);
            let ok = res.verified && res.recovered_d == d;
            total_rho_solves += 1;
            if ok {
                total_rho_verified += 1;
            }
            let s_val = (res.group_ops as f64) / sqrt_n;
            sum_s_rho_all += s_val;
            let entry = by_bits.entry(curve.bits).or_insert((0, 0, 0.0, 0.0, 0.0, 0.0));
            entry.0 += 1;
            if ok {
                entry.1 += 1;
            }
            entry.2 += res.group_ops as f64;
            entry.3 += s_val;
            entry.4 += res.restarts as f64;
            entry.5 += n as f64;
        }
    }

    let mut bit_keys: Vec<u32> = by_bits.keys().copied().collect();
    bit_keys.sort_unstable();
    let mut rho_by_bits = Vec::with_capacity(bit_keys.len());
    for b in bit_keys {
        let (cnt, ver, ops_sum, s_sum, rest_sum, n_sum) = by_bits[&b];
        let cf = cnt as f64;
        let mean_n = n_sum / cf;
        let b_third = mean_n.cbrt();
        let mitm_s = (b_third * b_third) / mean_n.sqrt(); // N^(1/6)
        rho_by_bits.push(RhoBitSummary {
            bits: b,
            solves: cnt,
            verified: ver,
            mean_ops: ops_sum / cf,
            mean_s_rho: s_sum / cf,
            mean_restarts: rest_sum / cf,
            b_target_n_third: b_third,
            mitm_s_tensor_n_sixth: mitm_s,
            homog_b_sqrt_n: mean_n.sqrt(),
        });
    }

    let avg = |v: &[f64]| -> f64 {
        if v.is_empty() {
            0.0
        } else {
            v.iter().sum::<f64>() / (v.len() as f64)
        }
    };
    let ap_t1 = avg(&dense_ap_top1);
    let rand_t1 = avg(&dense_rand_top1);

    Panel2Summary {
        cells,
        rho_by_bits,
        total_rho_solves,
        total_rho_verified,
        overall_mean_s_rho: sum_s_rho_all / (total_rho_solves.max(1) as f64),
        planted_ap_cells,
        planted_ap_max_comm_rank: planted_ap_max_comm,
        planted_ap_all_flatten_eq_b_minus_1: planted_ap_all_flat_ok,
        elliptic_homog_all_slice_injective: elliptic_homog_inj_ok,
        dense_natural_mean_strassen_over_flat: avg(&dense_strassen_over_flat),
        dense_natural_mean_strassen_over_null: avg(&dense_strassen_over_null),
        dense_natural_mean_nnz_over_expected: avg(&dense_nnz_over_exp),
        dense_ap_vs_random_top1_ratio: if rand_t1 > 0.0 { ap_t1 / rand_t1 } else { 0.0 },
    }
}

// ============================================================================
// 7. Unit Tests (Zero-Dep, Fast Release Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_field_primality_legendre_tonelli_primroot() {
        assert!(is_prime(1009));
        assert!(!is_prime(1005));
        assert!(is_prime(65537));
        let p = 1009u64;
        for x in 1..100 {
            let sq = mod_mul(x, x, p);
            assert_eq!(legendre_symbol(sq, p), 1);
            let r = sqrt_mod_p(sq, p).unwrap();
            assert_eq!(mod_mul(r, r, p), sq);
        }
        let g = smallest_primitive_root(p);
        assert_eq!(mod_pow(g, p - 1, p), 1);
        assert_ne!(mod_pow(g, (p - 1) / 2, p), 1);
    }

    #[test]
    fn test_bluestein_matches_direct_and_parseval() {
        let mut rng = SplitMix64::new(12345);
        for &n in &[17usize, 31, 64, 101, 257] {
            let input: Vec<C64> = (0..n)
                .map(|_| C64::new((rng.gen_range(3) as f64) - 1.0, (rng.gen_range(3) as f64) - 1.0))
                .collect();
            let hat = dft_bluestein_pos(&input);
            for (u, &z) in hat.iter().enumerate() {
                let d = dft_direct_pos_single(&input, u);
                assert!(z.csub(d).abs() < 1e-9, "n={n} u={u} err={}", z.csub(d).abs());
            }
            let lhs: f64 = hat.iter().map(|z| z.norm_sq()).sum();
            let rhs: f64 = (n as f64) * input.iter().map(|z| z.norm_sq()).sum::<f64>();
            assert!((lhs - rhs).abs() < 1e-7);
        }
    }

    #[test]
    fn test_multiplicative_positive_control_exact_coherence() {
        let p = 1009u64;
        let g = smallest_primitive_root(p);
        let m = (p - 1) as usize;
        let qr = build_qr_table(p);
        let mut full = vec![C64::default(); m];
        let mut punc = vec![C64::default(); m];
        let mut gk = 1u64;
        for k in 0..m {
            let ch = qr[gk as usize] as f64;
            full[k] = C64::new(ch, 0.0);
            if k >= 1 {
                punc[k] = C64::new(ch, 0.0);
            }
            gk = mod_mul(gk, g, p);
        }
        let hat_full = dft_bluestein_pos(&full);
        let hat_punc = dft_bluestein_pos(&punc);
        assert!((hat_full[m / 2].abs() - (m as f64)).abs() < 1e-8);
        assert!((hat_punc[m / 2].abs() - ((m - 1) as f64)).abs() < 1e-8);
        // Every non-peak frequency vanishes on full cycle
        for (u, z) in hat_full.iter().enumerate() {
            if u != m / 2 {
                assert!(z.abs() < 1e-8, "unexpected spectral leak at u={u}");
            }
        }
    }

    #[test]
    fn test_planted_ap_zero_commutator_and_slice_injectivity() {
        let mut rng = SplitMix64::new(999);
        let mut used = HashSet::new();
        let curve = find_curve(11, "generic", 0, &mut rng, &mut used);
        let b_dim = 24usize;
        let fb_ap = build_factor_base(&curve, b_dim, "planted_group_ap", &mut rng);
        let t_ap = build_homogeneous_tensor(&curve, &fb_ap);
        assert_eq!(t_ap.len(), b_dim * (b_dim - 1) / 2);
        let m_ap = analyze_sparse_tensor(b_dim, curve.p, &t_ap, 8, 8, &mut rng);
        assert_eq!(m_ap.rank_fp_m1, b_dim - 1);
        assert_eq!(m_ap.rank_fp_m2, b_dim - 1);
        assert_eq!(m_ap.rank_fp_m3, b_dim - 1);
        assert_eq!(m_ap.strassen_best_comm_rank, 0);
        assert!(m_ap.slice_injectivity_exact);
    }

    #[test]
    fn test_elliptic_homog_slice_injectivity_and_pollard_rho() {
        let mut rng = SplitMix64::new(777);
        let mut used = HashSet::new();
        let curve = find_curve(12, "generic", 0, &mut rng, &mut used);
        assert!(curve.is_on_curve(curve.generator));
        assert_eq!(curve.mul(curve.subgroup_order, curve.generator), Point::Inf);
        let fb = build_factor_base(&curve, 32, "interval_x", &mut rng);
        let t = build_homogeneous_tensor(&curve, &fb);
        let m = analyze_sparse_tensor(32, curve.p, &t, 6, 6, &mut rng);
        assert!(m.slice_injectivity_exact);

        for _ in 0..8 {
            let d = 1 + rng.gen_range(curve.subgroup_order - 1);
            let q = curve.mul(d, curve.generator);
            let res = pollard_rho_w16(&curve, q, 16, &mut rng);
            assert!(res.verified);
            assert_eq!(res.recovered_d, d);
        }
    }

    #[test]
    fn test_j1728_cofactor2_prime_subgroup() {
        let mut rng = SplitMix64::new(4242);
        let mut used = HashSet::new();
        let curve = find_curve(12, "j1728", 0, &mut rng, &mut used);
        assert_eq!(curve.b, 0);
        assert_eq!(curve.cofactor, 2);
        assert_eq!(curve.p % 4, 1);
        assert!(is_prime(curve.subgroup_order));
        assert_eq!(curve.mul(curve.subgroup_order, curve.generator), Point::Inf);
        assert!(curve.is_on_curve(Point::Affine(0, 0)));
    }
}
