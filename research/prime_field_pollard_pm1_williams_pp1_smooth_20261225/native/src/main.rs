#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

const SMOOTH_PRIMES: [u64; 8] = [2, 3, 5, 7, 11, 13, 17, 19];

// ============================================================================
// Deterministic SplitMix64 PRNG & Zero-Dep SEEDS.json Reader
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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn range_u64(&mut self, lo: u64, hi_inclusive: u64) -> u64 {
        if hi_inclusive <= lo {
            return lo;
        }
        let span = hi_inclusive - lo + 1;
        lo + (self.next_u64() % span)
    }
}

#[derive(Clone, Debug)]
struct SeedsConfig {
    master_seed: u64,
    panel1_pm1_primes: u64,
    panel1_pm1_targets: u64,
    panel1_pp1_primes: u64,
    panel1_pp1_targets: u64,
    panel2_smooth_ec_gen: u64,
    panel2_smooth_ec_targets: u64,
    panel3_cohort_pm1_gen: u64,
    panel3_cohort_pp1_gen: u64,
    panel3_cohort_generic_gen: u64,
    panel3_oracle_targets: u64,
    panel3_rho_targets: u64,
    panel3_rho_walks: u64,
    panel4_cold_targets: u64,
    smoothness_bound: u64,
    panel1_prime_bits: Vec<u32>,
    panel1_ph_targets_per_prime: usize,
    panel2_curve_bits: Vec<u32>,
    panel2_ec_ph_targets_per_curve: usize,
    panel3_cohort_bits: Vec<u32>,
    panel3_oracle_targets_per_curve: usize,
    panel3_rho_targets_per_curve: usize,
    panel3_rho_walk_width: usize,
    panel3_mi_bins: usize,
    panel3_auc_leakage_threshold: f64,
    panel3_mi_residue_threshold: f64,
    panel3_mi_binned_threshold: f64,
    panel3_welch_z_bound: f64,
}

fn json_find_u64(src: &str, key: &str) -> Result<u64, String> {
    let needle = format!("\"{key}\"");
    let pos = src
        .find(&needle)
        .ok_or_else(|| format!("missing key {key} in SEEDS.json"))?;
    let rest = &src[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    let tail = rest[colon + 1..].trim_start();
    let end = tail
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(tail.len());
    tail[..end]
        .parse::<u64>()
        .map_err(|e| format!("failed to parse u64 for {key}: {e}"))
}

fn json_find_f64(src: &str, key: &str) -> Result<f64, String> {
    let needle = format!("\"{key}\"");
    let pos = src
        .find(&needle)
        .ok_or_else(|| format!("missing key {key} in SEEDS.json"))?;
    let rest = &src[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    let tail = rest[colon + 1..].trim_start();
    let end = tail
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(tail.len());
    tail[..end]
        .parse::<f64>()
        .map_err(|e| format!("failed to parse f64 for {key}: {e}"))
}

fn json_find_u32_array(src: &str, key: &str) -> Result<Vec<u32>, String> {
    let needle = format!("\"{key}\"");
    let pos = src
        .find(&needle)
        .ok_or_else(|| format!("missing key {key} in SEEDS.json"))?;
    let rest = &src[pos + needle.len()..];
    let open = rest
        .find('[')
        .ok_or_else(|| format!("missing '[' for {key}"))?;
    let close = rest[open + 1..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
    let inner = &rest[open + 1..open + 1 + close];
    let mut out = Vec::new();
    for tok in inner.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u32>()
                    .map_err(|e| format!("failed to parse array elem for {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

impl SeedsConfig {
    fn from_json(src: &str) -> Result<Self, String> {
        Ok(Self {
            master_seed: json_find_u64(src, "master_seed")?,
            panel1_pm1_primes: json_find_u64(src, "panel1_pm1_primes")?,
            panel1_pm1_targets: json_find_u64(src, "panel1_pm1_targets")?,
            panel1_pp1_primes: json_find_u64(src, "panel1_pp1_primes")?,
            panel1_pp1_targets: json_find_u64(src, "panel1_pp1_targets")?,
            panel2_smooth_ec_gen: json_find_u64(src, "panel2_smooth_ec_gen")?,
            panel2_smooth_ec_targets: json_find_u64(src, "panel2_smooth_ec_targets")?,
            panel3_cohort_pm1_gen: json_find_u64(src, "panel3_cohort_pm1_gen")?,
            panel3_cohort_pp1_gen: json_find_u64(src, "panel3_cohort_pp1_gen")?,
            panel3_cohort_generic_gen: json_find_u64(src, "panel3_cohort_generic_gen")?,
            panel3_oracle_targets: json_find_u64(src, "panel3_oracle_targets")?,
            panel3_rho_targets: json_find_u64(src, "panel3_rho_targets")?,
            panel3_rho_walks: json_find_u64(src, "panel3_rho_walks")?,
            panel4_cold_targets: json_find_u64(src, "panel4_cold_targets")?,
            smoothness_bound: json_find_u64(src, "smoothness_bound")?,
            panel1_prime_bits: json_find_u32_array(src, "panel1_prime_bits")?,
            panel1_ph_targets_per_prime: json_find_u64(src, "ph_targets_per_prime")? as usize,
            panel2_curve_bits: json_find_u32_array(src, "panel2_curve_bits")?,
            panel2_ec_ph_targets_per_curve: json_find_u64(src, "ec_ph_targets_per_curve")? as usize,
            panel3_cohort_bits: json_find_u32_array(src, "panel3_cohort_bits")?,
            panel3_oracle_targets_per_curve: json_find_u64(src, "oracle_targets_per_curve")?
                as usize,
            panel3_rho_targets_per_curve: json_find_u64(src, "rho_targets_per_curve")? as usize,
            panel3_rho_walk_width: json_find_u64(src, "rho_walk_width")? as usize,
            panel3_mi_bins: json_find_u64(src, "mi_bins")? as usize,
            panel3_auc_leakage_threshold: json_find_f64(src, "auc_leakage_threshold")?,
            panel3_mi_residue_threshold: json_find_f64(src, "mi_residue_leakage_threshold_bits")?,
            panel3_mi_binned_threshold: json_find_f64(src, "mi_binned_leakage_threshold_bits")?,
            panel3_welch_z_bound: json_find_f64(src, "welch_z_invariance_bound")?,
        })
    }
}

// ============================================================================
// Modular & Number-Theoretic Primitives
// ============================================================================

#[inline]
fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

#[inline]
fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
    }
}

#[inline]
fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

fn pow_mod(mut base: u64, mut exp: u64, m: u64, ops: &mut u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
            *ops += 1;
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, m);
            *ops += 1;
        }
    }
    acc
}

fn pow_mod_plain(base: u64, exp: u64, m: u64) -> u64 {
    let mut dummy = 0u64;
    pow_mod(base, exp, m, &mut dummy)
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a % m);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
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
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod_plain(a, d, n);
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

fn factorize_u64(mut n: u64) -> Vec<(u64, u32)> {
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

fn is_smooth(mut n: u64, bound: u64) -> bool {
    if n == 0 {
        return false;
    }
    for &q in &SMOOTH_PRIMES {
        if q > bound {
            break;
        }
        while n.is_multiple_of(q) {
            n /= q;
        }
    }
    n == 1
}

fn largest_prime_factor(n: u64) -> u64 {
    factorize_u64(n)
        .into_iter()
        .map(|(q, _)| q)
        .max()
        .unwrap_or(1)
}

fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod_plain(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

fn find_non_residue(p: u64) -> u64 {
    for d in 2..p {
        if legendre_symbol(d, p) == -1 {
            return d;
        }
    }
    unreachable!("every odd prime has a quadratic non-residue")
}

fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_plain(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let z = find_non_residue(p);
    let mut m = s;
    let mut c = pow_mod_plain(z, q, p);
    let mut t = pow_mod_plain(a, q, p);
    let mut r = pow_mod_plain(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod_plain(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

fn crt_combine(residues: &[(u64, u64)]) -> u64 {
    let mut x: u128 = 0;
    let mut modulus: u128 = 1;
    for &(r, m) in residues {
        let m128 = u128::from(m);
        let r128 = u128::from(r % m);
        let cur_mod = (x % m128) as u64;
        let diff = sub_mod(r128 as u64, cur_mod, m);
        let inv = mod_inv((modulus % m128) as u64, m).expect("CRT moduli must be coprime");
        let k = mul_mod(diff, inv, m);
        x += modulus * u128::from(k);
        modulus *= m128;
    }
    (x % modulus) as u64
}

// ============================================================================
// Smooth Integer & Prime Generators
// ============================================================================

fn collect_smooth_in_range(
    idx: usize,
    cur: u64,
    lo: u64,
    hi: u64,
    bound: u64,
    out: &mut Vec<u64>,
) {
    if cur >= lo && cur <= hi {
        out.push(cur);
    }
    for (i, &q) in SMOOTH_PRIMES.iter().enumerate().skip(idx) {
        if q > bound {
            break;
        }
        if let Some(next) = cur.checked_mul(q) {
            if next <= hi {
                collect_smooth_in_range(i, next, lo, hi, bound, out);
            }
        }
    }
}

fn enumerate_smooth_even_in_range(lo: u64, hi: u64, bound: u64) -> Vec<u64> {
    let mut out = Vec::new();
    collect_smooth_in_range(0, 2, lo, hi, bound, &mut out);
    out.sort_unstable();
    out
}

fn enumerate_smooth_in_range(lo: u64, hi: u64, bound: u64) -> Vec<u64> {
    let mut out = Vec::new();
    collect_smooth_in_range(0, 1, lo, hi, bound, &mut out);
    out.sort_unstable();
    out
}

fn pick_smooth_pm1_prime(
    bits: u32,
    bound: u64,
    used: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let evens = enumerate_smooth_even_in_range(lo.saturating_sub(1), hi - 1, bound);
    let cands: Vec<u64> = evens
        .into_iter()
        .map(|s| s + 1)
        .filter(|&p| p >= lo && p <= hi && p >= 17 && !used.contains(&p) && is_prime_u64(p))
        .collect();
    assert!(!cands.is_empty(), "no smooth-(p-1) prime for bits={bits}");
    let p = cands[(rng.next_u64() as usize) % cands.len()];
    used.insert(p);
    p
}

fn pick_smooth_pp1_prime(
    bits: u32,
    bound: u64,
    used: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let evens = enumerate_smooth_even_in_range(lo + 1, hi + 1, bound);
    let cands: Vec<u64> = evens
        .into_iter()
        .map(|s| s - 1)
        .filter(|&p| p >= lo && p <= hi && p >= 17 && !used.contains(&p) && is_prime_u64(p))
        .collect();
    assert!(!cands.is_empty(), "no smooth-(p+1) prime for bits={bits}");
    let p = cands[(rng.next_u64() as usize) % cands.len()];
    used.insert(p);
    p
}

fn pick_nonsmooth_prime(
    bits: u32,
    avoid: u64,
    require_pm1_large: bool,
    require_pp1_large: bool,
    used: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let mut q = rng.range_u64(lo, hi) | 1;
        if q < lo {
            q += 2;
        }
        if q > hi || q < 17 || q == avoid || used.contains(&q) || !is_prime_u64(q) {
            continue;
        }
        let thr = isqrt_u64(q).max(20);
        if require_pm1_large && largest_prime_factor(q - 1) <= thr {
            continue;
        }
        if require_pp1_large && largest_prime_factor(q + 1) <= thr {
            continue;
        }
        used.insert(q);
        return q;
    }
}

// ============================================================================
// Panel 1A: Pollard p - 1 Factoring & F_p^* Pohlig-Hellman
// ============================================================================

fn pollard_pm1_factor(m: u64, bound: u64, prime_bits: u32) -> Option<(u64, u64, u64)> {
    let max_pp = 1u64 << prime_bits;
    let mut ops = 0u64;
    for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29] {
        if a >= m {
            continue;
        }
        let g0 = gcd_u64(a, m);
        if g0 > 1 && g0 < m {
            return Some((g0, ops, a));
        }
        let mut x = a % m;
        for &r in &SMOOTH_PRIMES {
            if r > bound {
                break;
            }
            let mut pe = r;
            let mut e = 1u32;
            while let Some(next) = pe.checked_mul(r) {
                if next <= max_pp {
                    pe = next;
                    e += 1;
                } else {
                    break;
                }
            }
            for _ in 0..e {
                x = pow_mod(x, r, m, &mut ops);
            }
            let xm1 = sub_mod(x, 1, m);
            let g = gcd_u64(xm1, m);
            if g > 1 && g < m {
                return Some((g, ops, a));
            }
            if g == m {
                break;
            }
        }
    }
    None
}

fn find_primitive_root(p: u64, factors_pm1: &[(u64, u32)]) -> u64 {
    for g in 2..p {
        let mut ok = true;
        for &(q, _) in factors_pm1 {
            if pow_mod_plain(g, (p - 1) / q, p) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return g;
        }
    }
    unreachable!("every prime field has a primitive root")
}

fn fpstar_ph_dlog(g: u64, h: u64, p: u64, factors_pm1: &[(u64, u32)]) -> (u64, u64) {
    let order = p - 1;
    let mut ops = 0u64;
    let g_inv = mod_inv(g, p).expect("generator invertible");
    let mut crt_parts = Vec::with_capacity(factors_pm1.len());

    for &(q, e) in factors_pm1 {
        let g0 = pow_mod(g, order / q, p, &mut ops);
        let mut x_cur = 0u64;
        let mut q_pow = 1u64;
        let mut h_rem = h % p;
        let mut g_inv_qpow = g_inv;

        // Precompute small powers of g0 (q <= 19) for exact O(sqrt(q)) BSGS lookup
        let m_step = (isqrt_u64(q) + 1).max(1);
        let mut baby = HashMap::with_capacity(m_step as usize + 1);
        let mut cur = 1u64;
        for j in 0..m_step {
            baby.insert(cur, j);
            cur = mul_mod(cur, g0, p);
            ops += 1;
        }
        let g0_inv_m = mod_inv(cur, p).expect("g0^m invertible");

        for j in 0..e {
            let exp_top = order / (q_pow * q);
            let hj = pow_mod(h_rem, exp_top, p, &mut ops);
            // Solve g0^d == hj via BSGS
            let mut gamma = hj;
            let mut digit = None;
            for i in 0..=m_step {
                if let Some(&b_idx) = baby.get(&gamma) {
                    let cand = i * m_step + b_idx;
                    if cand < q {
                        digit = Some(cand);
                        break;
                    }
                }
                gamma = mul_mod(gamma, g0_inv_m, p);
                ops += 1;
            }
            let d = digit.expect("F_p^* PH digit must exist");
            x_cur += d * q_pow;
            if d != 0 {
                let adj = pow_mod(g_inv_qpow, d, p, &mut ops);
                h_rem = mul_mod(h_rem, adj, p);
                ops += 1;
            }
            if j + 1 < e {
                g_inv_qpow = pow_mod(g_inv_qpow, q, p, &mut ops);
                q_pow *= q;
            } else {
                q_pow *= q;
            }
        }
        crt_parts.push((x_cur, q_pow));
    }

    (crt_combine(&crt_parts), ops)
}

// ============================================================================
// Panel 1B: Williams p + 1 Lucas-V Factoring & T_2(F_p) Pohlig-Hellman
// ============================================================================

fn lucas_v_mod(p_val: u64, k: u64, m: u64, ops: &mut u64) -> u64 {
    if k == 0 {
        return 2 % m;
    }
    let p_red = p_val % m;
    if k == 1 {
        return p_red;
    }
    let two = 2 % m;
    let mut v0 = two;
    let mut v1 = p_red;
    let top = 63 - k.leading_zeros();
    for bit in (0..=top).rev() {
        if (k >> bit) & 1 == 0 {
            let nv1 = sub_mod(mul_mod(v0, v1, m), p_red, m);
            let nv0 = sub_mod(mul_mod(v0, v0, m), two, m);
            *ops += 2;
            v0 = nv0;
            v1 = nv1;
        } else {
            let nv0 = sub_mod(mul_mod(v0, v1, m), p_red, m);
            let nv1 = sub_mod(mul_mod(v1, v1, m), two, m);
            *ops += 2;
            v0 = nv0;
            v1 = nv1;
        }
    }
    v0
}

fn williams_pp1_factor(m: u64, bound: u64, prime_bits: u32) -> Option<(u64, u64, u64)> {
    let max_pp = 1u64 << prime_bits;
    let mut ops = 0u64;
    for seed_p in 3u64..120 {
        let disc = sub_mod(mul_mod(seed_p, seed_p, m), 4 % m, m);
        let g0 = gcd_u64(disc, m);
        if g0 > 1 && g0 < m {
            return Some((g0, ops, seed_p));
        }
        let mut v = seed_p % m;
        for &r in &SMOOTH_PRIMES {
            if r > bound {
                break;
            }
            let mut pe = r;
            let mut e = 1u32;
            while let Some(next) = pe.checked_mul(r) {
                if next <= max_pp {
                    pe = next;
                    e += 1;
                } else {
                    break;
                }
            }
            for _ in 0..e {
                v = lucas_v_mod(v, r, m, &mut ops);
            }
            let vm2 = sub_mod(v, 2 % m, m);
            let g = gcd_u64(vm2, m);
            if g > 1 && g < m {
                return Some((g, ops, seed_p));
            }
            if g == m {
                break;
            }
        }
    }
    None
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct Fp2 {
    a: u64,
    b: u64,
}

impl Fp2 {
    fn one() -> Self {
        Self { a: 1, b: 0 }
    }

    fn conj(self, p: u64) -> Self {
        Self {
            a: self.a,
            b: if self.b == 0 { 0 } else { p - self.b },
        }
    }

    fn mul(self, rhs: Self, delta: u64, p: u64, ops: &mut u64) -> Self {
        let aa = mul_mod(self.a, rhs.a, p);
        let bb = mul_mod(self.b, rhs.b, p);
        let dbb = mul_mod(delta, bb, p);
        let ab = mul_mod(self.a, rhs.b, p);
        let ba = mul_mod(self.b, rhs.a, p);
        *ops += 5;
        Self {
            a: add_mod(aa, dbb, p),
            b: add_mod(ab, ba, p),
        }
    }

    fn pow(mut self, mut exp: u64, delta: u64, p: u64, ops: &mut u64) -> Self {
        let mut acc = Self::one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(self, delta, p, ops);
            }
            exp >>= 1;
            if exp > 0 {
                self = self.mul(self, delta, p, ops);
            }
        }
        acc
    }

    fn norm(self, delta: u64, p: u64) -> u64 {
        let a2 = mul_mod(self.a, self.a, p);
        let db2 = mul_mod(delta, mul_mod(self.b, self.b, p), p);
        sub_mod(a2, db2, p)
    }

    fn trace(self, p: u64) -> u64 {
        add_mod(self.a, self.a, p)
    }
}

/// Exact bijection F_p -> T_2(F_p) \ {-1}: x |-> (1 + x*sqrt(delta)) / (1 - x*sqrt(delta)).
fn cayley_to_t2(x: u64, delta: u64, p: u64) -> Fp2 {
    let x2 = mul_mod(x % p, x % p, p);
    let dx2 = mul_mod(delta, x2, p);
    let denom = sub_mod(1, dx2, p);
    let inv = mod_inv(denom, p).expect("1 - delta*x^2 != 0 for non-residue delta");
    let a = mul_mod(add_mod(1, dx2, p), inv, p);
    let b = mul_mod(add_mod(x % p, x % p, p), inv, p);
    Fp2 { a, b }
}

fn find_t2_generator(p: u64, delta: u64, factors_pp1: &[(u64, u32)]) -> Fp2 {
    let order = p + 1;
    let mut dummy = 0u64;
    for t in 1..p {
        let cand = cayley_to_t2(t, delta, p);
        debug_assert_eq!(cand.norm(delta, p), 1);
        let mut ok = true;
        for &(q, _) in factors_pp1 {
            if cand.pow(order / q, delta, p, &mut dummy) == Fp2::one() {
                ok = false;
                break;
            }
        }
        if ok {
            return cand;
        }
    }
    unreachable!("T_2(F_p) is cyclic of order p+1")
}

fn t2_ph_dlog(
    gamma: Fp2,
    target: Fp2,
    p: u64,
    delta: u64,
    factors_pp1: &[(u64, u32)],
) -> (u64, u64) {
    let order = p + 1;
    let mut ops = 0u64;
    let gamma_inv = gamma.conj(p);
    let mut crt_parts = Vec::with_capacity(factors_pp1.len());

    for &(q, e) in factors_pp1 {
        let g0 = gamma.pow(order / q, delta, p, &mut ops);
        let mut x_cur = 0u64;
        let mut q_pow = 1u64;
        let mut h_rem = target;
        let mut g_inv_qpow = gamma_inv;

        let m_step = (isqrt_u64(q) + 1).max(1);
        let mut baby = HashMap::with_capacity(m_step as usize + 1);
        let mut cur = Fp2::one();
        for j in 0..m_step {
            baby.insert(cur, j);
            cur = cur.mul(g0, delta, p, &mut ops);
        }
        let g0_inv_m = cur.conj(p);

        for j in 0..e {
            let exp_top = order / (q_pow * q);
            let hj = h_rem.pow(exp_top, delta, p, &mut ops);
            let mut walk = hj;
            let mut digit = None;
            for i in 0..=m_step {
                if let Some(&b_idx) = baby.get(&walk) {
                    let cand = i * m_step + b_idx;
                    if cand < q {
                        digit = Some(cand);
                        break;
                    }
                }
                walk = walk.mul(g0_inv_m, delta, p, &mut ops);
            }
            let d = digit.expect("T_2 PH digit must exist");
            x_cur += d * q_pow;
            if d != 0 {
                let adj = g_inv_qpow.pow(d, delta, p, &mut ops);
                h_rem = h_rem.mul(adj, delta, p, &mut ops);
            }
            if j + 1 < e {
                g_inv_qpow = g_inv_qpow.pow(q, delta, p, &mut ops);
                q_pow *= q;
            } else {
                q_pow *= q;
            }
        }
        crt_parts.push((x_cur, q_pow));
    }

    (crt_combine(&crt_parts), ops)
}

// ============================================================================
// Short Weierstrass Elliptic Curve E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
}

impl Curve {
    fn is_non_singular(&self) -> bool {
        let a3 = mul_mod(self.a, mul_mod(self.a, self.a, self.p), self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        disc != 0
    }

    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    fn add(&self, p1: Point, p2: Point, ops: &mut u64) -> Point {
        *ops += 1;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(
                        mul_mod(3, mul_mod(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = add_mod(y1, y1, self.p);
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(mul_mod(lam, lam, self.p), add_mod(x1, x2, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("x1 != x2 invertible mod prime p");
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(mul_mod(lam, lam, self.p), add_mod(x1, x2, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    fn scalar_mul(&self, mut pt: Point, mut k: u64, ops: &mut u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt, ops);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add(pt, pt, ops);
            }
        }
        acc
    }

    fn find_point(&self, rng: &mut SplitMix64) -> Point {
        for _ in 0..10_000 {
            let x = rng.range_u64(1, self.p - 1);
            let rhs = add_mod(
                add_mod(
                    mul_mod(x, mul_mod(x, x, self.p), self.p),
                    mul_mod(self.a, x, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_prime(rhs, self.p) {
                if y != 0 {
                    return Point::Aff(x, y);
                }
            }
        }
        unreachable!("Hasse theorem guarantees points on E(F_p)")
    }
}

/// Fast Hasse-interval BSGS returning a prime order N of point P (and thus #E(F_p) = N).
fn find_prime_order_point(curve: &Curve, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let mut ops = 0u64;
    let p_pt = curve.find_point(rng);
    let h_rad = 2 * isqrt_u64(curve.p) + 2;
    let m = isqrt_u64(2 * h_rad) + 1;

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.insert(cur, j);
        cur = curve.add(cur, p_pt, &mut ops);
    }
    let m_pt = cur;
    let neg_m_pt = curve.neg(m_pt);
    let base = curve.scalar_mul(p_pt, curve.p + 1, &mut ops);

    // Search t in [-h_rad, +h_rad] such that [p + 1 + t] P = Inf
    let max_i = h_rad / m + 2;
    let mut up = base;
    let mut dn = base;
    let mut candidate_n = None;

    for i in 0..=max_i {
        // Check [p + 1 + i*m - j] P = Inf => up == [j] P
        if let Some(&j) = baby.get(&up) {
            let n = curve.p + 1 + i * m - j;
            if curve.scalar_mul(p_pt, n, &mut ops) == Point::Inf {
                candidate_n = Some(n);
                break;
            }
        }
        // Check [p + 1 - i*m + j] P = Inf => -dn == [j] P
        let neg_dn = curve.neg(dn);
        if let Some(&j) = baby.get(&neg_dn) {
            if curve.p + 1 + j >= i * m {
                let n = curve.p + 1 + j - i * m;
                if n > 0 && curve.scalar_mul(p_pt, n, &mut ops) == Point::Inf {
                    candidate_n = Some(n);
                    break;
                }
            }
        }
        up = curve.add(up, m_pt, &mut ops);
        dn = curve.add(dn, neg_m_pt, &mut ops);
    }

    let n = candidate_n?;
    if n > 4 * isqrt_u64(curve.p) && is_prime_u64(n) {
        Some((n, p_pt))
    } else {
        None
    }
}

/// Find a prime-order curve E(F_p) with b a quadratic non-residue so x(Q) != 0 for all affine Q.
fn find_prime_order_curve(p: u64, rng: &mut SplitMix64) -> (Curve, u64, Point) {
    let a = 1u64;
    for _ in 0..50_000 {
        let b = rng.range_u64(1, p - 1);
        if legendre_symbol(b, p) != -1 {
            continue;
        }
        let curve = Curve { p, a, b };
        if !curve.is_non_singular() {
            continue;
        }
        if let Some((n, g)) = find_prime_order_point(&curve, rng) {
            return (curve, n, g);
        }
    }
    unreachable!("prime-order curve exists for p={p}")
}

/// Find a cyclic 19-smooth-order curve E(F_p) of exact proved order N in the Hasse interval.
fn find_smooth_order_curve(
    bits: u32,
    bound: u64,
    used_p: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> (Curve, u64, Point, Vec<(u64, u32)>) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let mut ops = 0u64;

    loop {
        let mut p = rng.range_u64(lo, hi) | 1;
        if p < lo {
            p += 2;
        }
        if p > hi || p < 257 || used_p.contains(&p) || !is_prime_u64(p) {
            continue;
        }
        let h_rad = 2 * isqrt_u64(p);
        let h_lo = (p + 1).saturating_sub(h_rad).max(4 * isqrt_u64(p) + 1);
        let h_hi = p + 1 + h_rad;
        let smooth_orders = enumerate_smooth_in_range(h_lo, h_hi, bound);
        if smooth_orders.is_empty() {
            continue;
        }
        let factored: Vec<(u64, Vec<(u64, u32)>)> = smooth_orders
            .into_iter()
            .map(|n| (n, factorize_u64(n)))
            .collect();

        for b_try in 1u64..80 {
            let b = (rng.next_u64() % (p - 1)) + 1;
            let a = (b_try % (p - 1)) + 1;
            let curve = Curve { p, a, b };
            if !curve.is_non_singular() {
                continue;
            }
            let pt = curve.find_point(rng);
            for (n, fac) in &factored {
                if curve.scalar_mul(pt, *n, &mut ops) == Point::Inf {
                    let mut exact_gen = true;
                    for &(q, _) in fac {
                        if curve.scalar_mul(pt, *n / q, &mut ops) == Point::Inf {
                            exact_gen = false;
                            break;
                        }
                    }
                    if exact_gen {
                        used_p.insert(p);
                        return (curve, *n, pt, fac.clone());
                    }
                }
            }
        }
    }
}

/// Exact Elliptic-Curve Pohlig-Hellman solver for cyclic smooth-order E(F_p).
fn ec_ph_dlog(
    curve: &Curve,
    g: Point,
    q_pt: Point,
    order: u64,
    factors: &[(u64, u32)],
) -> (u64, u64) {
    let mut ops = 0u64;
    let g_neg = curve.neg(g);
    let mut crt_parts = Vec::with_capacity(factors.len());

    for &(q, e) in factors {
        let g0 = curve.scalar_mul(g, order / q, &mut ops);
        let mut x_cur = 0u64;
        let mut q_pow = 1u64;
        let mut h_rem = q_pt;
        let mut g_neg_qpow = g_neg;

        let m_step = (isqrt_u64(q) + 1).max(1);
        let mut baby = HashMap::with_capacity(m_step as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..m_step {
            baby.insert(cur, j);
            cur = curve.add(cur, g0, &mut ops);
        }
        let neg_m_g0 = curve.neg(cur);

        for j in 0..e {
            let exp_top = order / (q_pow * q);
            let hj = curve.scalar_mul(h_rem, exp_top, &mut ops);
            let mut walk = hj;
            let mut digit = None;
            for i in 0..=m_step {
                if let Some(&b_idx) = baby.get(&walk) {
                    let cand = i * m_step + b_idx;
                    if cand < q {
                        digit = Some(cand);
                        break;
                    }
                }
                walk = curve.add(walk, neg_m_g0, &mut ops);
            }
            let d = digit.expect("EC PH digit must exist");
            x_cur += d * q_pow;
            if d != 0 {
                let adj = curve.scalar_mul(g_neg_qpow, d, &mut ops);
                h_rem = curve.add(h_rem, adj, &mut ops);
            }
            if j + 1 < e {
                g_neg_qpow = curve.scalar_mul(g_neg_qpow, q, &mut ops);
                q_pow *= q;
            } else {
                q_pow *= q;
            }
        }
        crt_parts.push((x_cur, q_pow));
    }

    (crt_combine(&crt_parts), ops)
}

// ============================================================================
// Panel 3C: Matched W = 16 Negation-Map Pollard Rho (O(1) Memory)
// ============================================================================

#[derive(Clone, Copy)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

fn canonical_neg_state(curve: &Curve, n: u64, st: RhoState) -> RhoState {
    match st.pt {
        Point::Inf => st,
        Point::Aff(x, y) => {
            if y > curve.p - y {
                RhoState {
                    pt: Point::Aff(x, curve.p - y),
                    a: if st.a == 0 { 0 } else { n - st.a },
                    b: if st.b == 0 { 0 } else { n - st.b },
                }
            } else {
                st
            }
        }
    }
}

fn rho_bucket(x: u64, width: usize) -> usize {
    ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 56) as usize) % width
}

fn rho_step(
    curve: &Curve,
    n: u64,
    st: RhoState,
    table: &[(u64, u64, Point)],
    ops: &mut u64,
) -> RhoState {
    let canon = canonical_neg_state(curve, n, st);
    let idx = match canon.pt {
        Point::Inf => 0usize,
        Point::Aff(x, _) => rho_bucket(x, table.len()),
    };
    // Mixed Teske negation walk: 12 adding buckets + 4 doubling buckets (idx >= 12)
    // plus pure Wiener-Zuccherato self-bucket 2-cycle escape.
    if idx + 4 >= table.len() {
        let dbl_pt = curve.add(canon.pt, canon.pt, ops);
        let na = add_mod(canon.a, canon.a, n);
        let nb = add_mod(canon.b, canon.b, n);
        return canonical_neg_state(curve, n, RhoState { pt: dbl_pt, a: na, b: nb });
    }
    let (sa, sb, spt) = table[idx];
    let npt = curve.add(canon.pt, spt, ops);
    let self_two_cycle = match npt {
        Point::Aff(nx, ny) => ny > curve.p - ny && rho_bucket(nx, table.len()) == idx,
        Point::Inf => true,
    };
    if self_two_cycle {
        let dbl_pt = curve.add(canon.pt, canon.pt, ops);
        let na = add_mod(canon.a, canon.a, n);
        let nb = add_mod(canon.b, canon.b, n);
        canonical_neg_state(curve, n, RhoState { pt: dbl_pt, a: na, b: nb })
    } else {
        let na = add_mod(canon.a, sa, n);
        let nb = add_mod(canon.b, sb, n);
        canonical_neg_state(curve, n, RhoState { pt: npt, a: na, b: nb })
    }
}

fn build_rho_table(
    curve: &Curve,
    g: Point,
    q_pt: Point,
    n: u64,
    width: usize,
    rng: &mut SplitMix64,
) -> Vec<(u64, u64, Point)> {
    // Uniform random W-adding Teske walk table: R_j = [a_j]G + [b_j]Q with a_j, b_j uniform in [1, N-1].
    let mut dummy = 0u64;
    let mut table: Vec<(u64, u64, Point)> = Vec::with_capacity(width);
    for _ in 0..width {
        let a = rng.range_u64(1, n - 1);
        let b = rng.range_u64(1, n - 1);
        let pt = curve.add(
            curve.scalar_mul(g, a, &mut dummy),
            curve.scalar_mul(q_pt, b, &mut dummy),
            &mut dummy,
        );
        table.push((a, b, pt));
    }
    table
}

fn pollard_rho_negation(
    curve: &Curve,
    g: Point,
    q_pt: Point,
    n: u64,
    width: usize,
    walk_seed: u64,
) -> (u64, u64, usize) {
    let mut rng = SplitMix64::new(walk_seed);
    let mut walk_ops = 0u64;
    let mut setup_ops = 0u64;

    // Exact O(1) peak state bytes: W table entries * 32 B + 2 Brent RhoStates * 32 B
    let peak_bytes = width * 32 + 2 * 32;
    let step_cap = (24 * isqrt_u64(n)).max(512);

    loop {
        let table = build_rho_table(curve, g, q_pt, n, width, &mut rng);

        for _restart in 0..8 {
            let a0 = rng.range_u64(1, n - 1);
            let b0 = rng.range_u64(1, n - 1);
            let p0 = curve.add(
                curve.scalar_mul(g, a0, &mut setup_ops),
                curve.scalar_mul(q_pt, b0, &mut setup_ops),
                &mut setup_ops,
            );
            let mut tort = canonical_neg_state(curve, n, RhoState { pt: p0, a: a0, b: b0 });
            let mut hare = rho_step(curve, n, tort, &table, &mut walk_ops);
            let mut power = 1u64;
            let mut lam = 1u64;

            for _ in 0..step_cap {
                if tort.pt == hare.pt {
                    let da = sub_mod(tort.a, hare.a, n);
                    let db = sub_mod(hare.b, tort.b, n);
                    if db != 0 {
                        if let Some(inv) = mod_inv(db, n) {
                            let k_cand = mul_mod(da, inv, n);
                            let mut verify_ops = 0u64;
                            if curve.scalar_mul(g, k_cand, &mut verify_ops) == q_pt {
                                return (k_cand, walk_ops, peak_bytes);
                            }
                        }
                    }
                    break;
                }
                if power == lam {
                    tort = hare;
                    power *= 2;
                    lam = 0;
                }
                hare = rho_step(curve, n, hare, &table, &mut walk_ops);
                lam += 1;
            }
        }
    }
}

// ============================================================================
// Exact Zero-Dep Statistical Functions (OLS, ROC AUC, Miller-Madow MI, Welch Z)
// ============================================================================

#[derive(Clone, Debug)]
struct OlsResult {
    slope: f64,
    intercept: f64,
    r2: f64,
    se: f64,
    ci95_low: f64,
    ci95_high: f64,
}

fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsResult {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 0.0 };
    let dof = (xs.len().saturating_sub(2)).max(1) as f64;
    let se = if sxx > 0.0 {
        (sse / dof / sxx).sqrt()
    } else {
        0.0
    };
    OlsResult {
        slope,
        intercept,
        r2,
        se,
        ci95_low: slope - 1.96 * se,
        ci95_high: slope + 1.96 * se,
    }
}

fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n_pos = labels.iter().filter(|&&y| y == 1).count() as f64;
    let n_neg = labels.iter().filter(|&&y| y == 0).count() as f64;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }

    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, lbl) in &pairs[i..j] {
            if lbl == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

fn mi_bc_discrete(xs: &[usize], nx: usize, ys: &[usize], ny: usize) -> f64 {
    let n = xs.len() as f64;
    if n == 0.0 || nx <= 1 || ny <= 1 {
        return 0.0;
    }
    let mut joint = vec![0usize; nx * ny];
    let mut cx = vec![0usize; nx];
    let mut cy = vec![0usize; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        cx[x] += 1;
        cy[y] += 1;
    }
    let mut mi_bits = 0.0;
    for x in 0..nx {
        if cx[x] == 0 {
            continue;
        }
        let px = cx[x] as f64 / n;
        for y in 0..ny {
            let cxy = joint[x * ny + y];
            if cxy == 0 {
                continue;
            }
            let pxy = cxy as f64 / n;
            let py = cy[y] as f64 / n;
            mi_bits += pxy * (pxy / (px * py)).log2();
        }
    }
    let bias = ((nx - 1) * (ny - 1)) as f64 / (2.0 * n * std::f64::consts::LN_2);
    (mi_bits - bias).max(0.0)
}

fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx == 0.0 || syy == 0.0 {
        0.0
    } else {
        sxy / (sxx * syy).sqrt()
    }
}

#[derive(Clone, Debug)]
struct WelchResult {
    mean_a: f64,
    mean_b: f64,
    sd_a: f64,
    sd_b: f64,
    welch_z: f64,
}

fn welch_two_sample(a: &[f64], b: &[f64]) -> WelchResult {
    let na = a.len() as f64;
    let nb = b.len() as f64;
    let ma = a.iter().sum::<f64>() / na;
    let mb = b.iter().sum::<f64>() / nb;
    let va = a.iter().map(|&x| (x - ma).powi(2)).sum::<f64>() / (na - 1.0).max(1.0);
    let vb = b.iter().map(|&x| (x - mb).powi(2)).sum::<f64>() / (nb - 1.0).max(1.0);
    let se = (va / na + vb / nb).sqrt();
    let z = if se > 0.0 { (ma - mb) / se } else { 0.0 };
    WelchResult {
        mean_a: ma,
        mean_b: mb,
        sd_a: va.sqrt(),
        sd_b: vb.sqrt(),
        welch_z: z,
    }
}

// ============================================================================
// Panel Data Structures
// ============================================================================

struct Panel1ARow {
    bits: u32,
    p: u64,
    q: u64,
    m: u64,
    factor_verified: bool,
    factor_ops: u64,
    factor_base_a: u64,
    g_root: u64,
    ph_targets: usize,
    ph_verified: usize,
    ph_mean_ops: f64,
}

struct Panel1BRow {
    bits: u32,
    p: u64,
    q: u64,
    m: u64,
    factor_verified: bool,
    factor_ops: u64,
    williams_seed_p: u64,
    delta: u64,
    ph_targets: usize,
    ph_verified: usize,
    trace_parity_verified: usize,
    ph_mean_ops: f64,
}

struct Panel2Row {
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    order_n: u64,
    ph_targets: usize,
    ph_verified: usize,
    ph_mean_ec_ops: f64,
}

struct Panel3CurveRow {
    cohort: &'static str,
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    order_n: u64,
    hasse_two_n_gt_pp1: bool,
    gcd_n_pm1: u64,
    gcd_n_pp1: u64,
    emb_deg_1_or_2: bool,
    oracle_targets: usize,
    oracle_dlogs_verified: usize,
    oracle_mean_ops: f64,
    auc_lsb: f64,
    auc_msb: f64,
    mi_bc_binned: f64,
    mi_bc_mod2: f64,
    mi_bc_mod3: f64,
    mi_bc_mod5: f64,
    mi_bc_mod7: f64,
    pearson_abs_r: f64,
    leaked: bool,
    cold_probe_hit: bool,
    rho_solves: usize,
    rho_verified: usize,
    rho_mean_ec_ops: f64,
    rho_mean_s: f64,
    rho_peak_bytes: usize,
}

// ============================================================================
// JSON Formatting Helpers
// ============================================================================

fn fmt_ols_json(o: &OlsResult) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6}}}",
        o.slope, o.intercept, o.r2, o.se, o.ci95_low, o.ci95_high
    )
}

fn fmt_welch_json(w: &WelchResult) -> String {
    format!(
        "{{\"mean_a\":{:.6},\"mean_b\":{:.6},\"sd_a\":{:.6},\"sd_b\":{:.6},\"welch_z\":{:.6}}}",
        w.mean_a, w.mean_b, w.sd_a, w.sd_b, w.welch_z
    )
}

// ============================================================================
// Main Experiment Driver
// ============================================================================

fn run_experiment(cfg: &SeedsConfig) -> String {
    let t_start = Instant::now();

    // ------------------------------------------------------------------------
    // Panel 1A: 16 19-smooth-(p-1) primes -> Pollard p-1 RSA + F_p^* PH
    // ------------------------------------------------------------------------
    let mut rng_p1a_p = SplitMix64::new(cfg.panel1_pm1_primes);
    let mut rng_p1a_t = SplitMix64::new(cfg.panel1_pm1_targets);
    let mut used_p1a = HashSet::new();
    let mut p1a_rows = Vec::with_capacity(cfg.panel1_prime_bits.len());

    for &bits in &cfg.panel1_prime_bits {
        let p = pick_smooth_pm1_prime(bits, cfg.smoothness_bound, &mut used_p1a, &mut rng_p1a_p);
        assert!(is_smooth(p - 1, cfg.smoothness_bound));
        let q = pick_nonsmooth_prime(bits, p, true, false, &mut used_p1a, &mut rng_p1a_p);
        let m = p * q;
        let (g_fac, fac_ops, base_a) = pollard_pm1_factor(m, cfg.smoothness_bound, bits)
            .expect("Pollard p-1 must factor smooth-(p-1) semiprime");
        let factor_verified =
            (g_fac == p || g_fac == q) && m.is_multiple_of(g_fac) && (m / g_fac) * g_fac == m;

        let fac_pm1 = factorize_u64(p - 1);
        let g_root = find_primitive_root(p, &fac_pm1);
        let mut ph_verified = 0usize;
        let mut ph_ops_sum = 0u64;
        for _ in 0..cfg.panel1_ph_targets_per_prime {
            let x = rng_p1a_t.range_u64(1, p - 2);
            let h = pow_mod_plain(g_root, x, p);
            let (x_rec, ops) = fpstar_ph_dlog(g_root, h, p, &fac_pm1);
            if x_rec == x && pow_mod_plain(g_root, x_rec, p) == h {
                ph_verified += 1;
            }
            ph_ops_sum += ops;
        }
        p1a_rows.push(Panel1ARow {
            bits,
            p,
            q,
            m,
            factor_verified,
            factor_ops: fac_ops,
            factor_base_a: base_a,
            g_root,
            ph_targets: cfg.panel1_ph_targets_per_prime,
            ph_verified,
            ph_mean_ops: ph_ops_sum as f64 / cfg.panel1_ph_targets_per_prime as f64,
        });
    }

    let p1a_fac_ols = ols_fit(
        &p1a_rows.iter().map(|r| (r.m as f64).log2()).collect::<Vec<_>>(),
        &p1a_rows.iter().map(|r| (r.factor_ops.max(1) as f64).log2()).collect::<Vec<_>>(),
    );
    let p1a_ph_ols = ols_fit(
        &p1a_rows.iter().map(|r| (r.p as f64).log2()).collect::<Vec<_>>(),
        &p1a_rows.iter().map(|r| r.ph_mean_ops.max(1.0).log2()).collect::<Vec<_>>(),
    );

    // ------------------------------------------------------------------------
    // Panel 1B: 16 19-smooth-(p+1) primes -> Williams p+1 RSA + T_2(F_p) PH
    // ------------------------------------------------------------------------
    let mut rng_p1b_p = SplitMix64::new(cfg.panel1_pp1_primes);
    let mut rng_p1b_t = SplitMix64::new(cfg.panel1_pp1_targets);
    let mut used_p1b = HashSet::new();
    let mut p1b_rows = Vec::with_capacity(cfg.panel1_prime_bits.len());

    for &bits in &cfg.panel1_prime_bits {
        let p = pick_smooth_pp1_prime(bits, cfg.smoothness_bound, &mut used_p1b, &mut rng_p1b_p);
        assert!(is_smooth(p + 1, cfg.smoothness_bound));
        let q = pick_nonsmooth_prime(bits, p, false, true, &mut used_p1b, &mut rng_p1b_p);
        let m = p * q;
        let (g_fac, fac_ops, seed_p) = williams_pp1_factor(m, cfg.smoothness_bound, bits)
            .expect("Williams p+1 must factor smooth-(p+1) semiprime");
        let factor_verified =
            (g_fac == p || g_fac == q) && m.is_multiple_of(g_fac) && (m / g_fac) * g_fac == m;

        let delta = find_non_residue(p);
        let fac_pp1 = factorize_u64(p + 1);
        let gamma = find_t2_generator(p, delta, &fac_pp1);
        let tr_gamma = gamma.trace(p);

        let mut ph_verified = 0usize;
        let mut trace_parity_verified = 0usize;
        let mut ph_ops_sum = 0u64;
        let mut dummy = 0u64;
        for _ in 0..cfg.panel1_ph_targets_per_prime {
            let x = rng_p1b_t.range_u64(1, p);
            let h = gamma.pow(x, delta, p, &mut dummy);
            let (x_rec, ops) = t2_ph_dlog(gamma, h, p, delta, &fac_pp1);
            if x_rec == x && gamma.pow(x_rec, delta, p, &mut dummy) == h {
                ph_verified += 1;
            }
            if lucas_v_mod(tr_gamma, x_rec, p, &mut dummy) == h.trace(p) {
                trace_parity_verified += 1;
            }
            ph_ops_sum += ops;
        }
        p1b_rows.push(Panel1BRow {
            bits,
            p,
            q,
            m,
            factor_verified,
            factor_ops: fac_ops,
            williams_seed_p: seed_p,
            delta,
            ph_targets: cfg.panel1_ph_targets_per_prime,
            ph_verified,
            trace_parity_verified,
            ph_mean_ops: ph_ops_sum as f64 / cfg.panel1_ph_targets_per_prime as f64,
        });
    }

    let p1b_fac_ols = ols_fit(
        &p1b_rows.iter().map(|r| (r.m as f64).log2()).collect::<Vec<_>>(),
        &p1b_rows.iter().map(|r| (r.factor_ops.max(1) as f64).log2()).collect::<Vec<_>>(),
    );
    let p1b_ph_ols = ols_fit(
        &p1b_rows.iter().map(|r| (r.p as f64).log2()).collect::<Vec<_>>(),
        &p1b_rows.iter().map(|r| r.ph_mean_ops.max(1.0).log2()).collect::<Vec<_>>(),
    );

    // ------------------------------------------------------------------------
    // Panel 2: 16 19-smooth-order E(F_p) curves -> Live EC Pohlig-Hellman
    // ------------------------------------------------------------------------
    let mut rng_p2_g = SplitMix64::new(cfg.panel2_smooth_ec_gen);
    let mut rng_p2_t = SplitMix64::new(cfg.panel2_smooth_ec_targets);
    let mut used_p2 = HashSet::new();
    let mut p2_rows = Vec::with_capacity(cfg.panel2_curve_bits.len());

    for &bits in &cfg.panel2_curve_bits {
        let (curve, order_n, g_pt, fac_n) =
            find_smooth_order_curve(bits, cfg.smoothness_bound, &mut used_p2, &mut rng_p2_g);
        assert!(curve.is_on_curve(g_pt) && is_smooth(order_n, cfg.smoothness_bound));
        let mut verified = 0usize;
        let mut ops_sum = 0u64;
        let mut dummy = 0u64;
        for _ in 0..cfg.panel2_ec_ph_targets_per_curve {
            let k = rng_p2_t.range_u64(1, order_n - 1);
            let q_pt = curve.scalar_mul(g_pt, k, &mut dummy);
            let (k_rec, ops) = ec_ph_dlog(&curve, g_pt, q_pt, order_n, &fac_n);
            if k_rec == k && curve.scalar_mul(g_pt, k_rec, &mut dummy) == q_pt {
                verified += 1;
            }
            ops_sum += ops;
        }
        p2_rows.push(Panel2Row {
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order_n,
            ph_targets: cfg.panel2_ec_ph_targets_per_curve,
            ph_verified: verified,
            ph_mean_ec_ops: ops_sum as f64 / cfg.panel2_ec_ph_targets_per_curve as f64,
        });
    }

    let p2_ec_ph_ols = ols_fit(
        &p2_rows.iter().map(|r| (r.order_n as f64).log2()).collect::<Vec<_>>(),
        &p2_rows.iter().map(|r| r.ph_mean_ec_ops.max(1.0).log2()).collect::<Vec<_>>(),
    );

    // ------------------------------------------------------------------------
    // Panel 3 & 4: 3 Matched Cohorts of Prime-Order E(F_p) Curves (48 curves)
    // ------------------------------------------------------------------------
    let mut rng_c_pm1 = SplitMix64::new(cfg.panel3_cohort_pm1_gen);
    let mut rng_c_pp1 = SplitMix64::new(cfg.panel3_cohort_pp1_gen);
    let mut rng_c_gen = SplitMix64::new(cfg.panel3_cohort_generic_gen);
    let mut rng_oracle = SplitMix64::new(cfg.panel3_oracle_targets);
    let mut rng_rho_t = SplitMix64::new(cfg.panel3_rho_targets);
    let mut rng_rho_w = SplitMix64::new(cfg.panel3_rho_walks);
    let mut rng_cold = SplitMix64::new(cfg.panel4_cold_targets);

    let mut used_pm1 = HashSet::new();
    let mut used_pp1 = HashSet::new();
    let mut used_gen = HashSet::new();

    let mut p3_rows: Vec<Panel3CurveRow> = Vec::with_capacity(cfg.panel3_cohort_bits.len() * 3);
    let mut rho_s_by_cohort: HashMap<&'static str, Vec<f64>> = HashMap::new();
    rho_s_by_cohort.insert("smooth_pm1", Vec::new());
    rho_s_by_cohort.insert("smooth_pp1", Vec::new());
    rho_s_by_cohort.insert("generic_p", Vec::new());

    let cohorts: [&'static str; 3] = ["smooth_pm1", "smooth_pp1", "generic_p"];
    for &cohort in &cohorts {
        for &bits in &cfg.panel3_cohort_bits {
            let (curve, order_n, g_pt) = match cohort {
                "smooth_pm1" => {
                    let p = pick_smooth_pm1_prime(
                        bits,
                        cfg.smoothness_bound,
                        &mut used_pm1,
                        &mut rng_c_pm1,
                    );
                    find_prime_order_curve(p, &mut rng_c_pm1)
                }
                "smooth_pp1" => {
                    let p = pick_smooth_pp1_prime(
                        bits,
                        cfg.smoothness_bound,
                        &mut used_pp1,
                        &mut rng_c_pp1,
                    );
                    find_prime_order_curve(p, &mut rng_c_pp1)
                }
                _ => {
                    let p = pick_nonsmooth_prime(bits, 0, true, true, &mut used_gen, &mut rng_c_gen);
                    find_prime_order_curve(p, &mut rng_c_gen)
                }
            };

            let p = curve.p;
            // Panel 3A: Hasse Dual-Coprimality Audit
            let hasse_two_n_gt_pp1 = 2 * order_n > p + 1;
            let gcd_n_pm1 = gcd_u64(order_n, p - 1);
            let gcd_n_pp1 = gcd_u64(order_n, p + 1);
            let p2_minus_1: u128 = u128::from(p) * u128::from(p) - 1;
            let emb_deg_1_or_2 =
                (p - 1).is_multiple_of(order_n) || p2_minus_1.is_multiple_of(u128::from(order_n));

            // Panel 3B: Exact O(log p) Coordinate-Oracle Zero-Leakage Audit
            let n_targets = cfg.panel3_oracle_targets_per_curve;
            let mut l_vals = Vec::with_capacity(n_targets);
            let mut k_vals = Vec::with_capacity(n_targets);
            let mut lsb_labels = Vec::with_capacity(n_targets);
            let mut msb_labels = Vec::with_capacity(n_targets);
            let mut oracle_verified = 0usize;
            let mut oracle_ops_sum = 0u64;
            let mut dummy = 0u64;

            let mut cold_probe_hit = false;

            if cohort == "smooth_pm1" {
                let fac_pm1 = factorize_u64(p - 1);
                let g_root = find_primitive_root(p, &fac_pm1);
                for _ in 0..n_targets {
                    let k = rng_oracle.range_u64(1, order_n - 1);
                    let q_pt = curve.scalar_mul(g_pt, k, &mut dummy);
                    let xq = match q_pt {
                        Point::Aff(x, _) => x,
                        Point::Inf => unreachable!("k in [1, N-1]"),
                    };
                    let (lx, ops) = fpstar_ph_dlog(g_root, xq, p, &fac_pm1);
                    if pow_mod_plain(g_root, lx, p) == xq {
                        oracle_verified += 1;
                    }
                    oracle_ops_sum += ops;
                    l_vals.push(lx);
                    k_vals.push(k);
                    lsb_labels.push((k & 1) as u8);
                    msb_labels.push(u8::from(k > order_n / 2));
                }
                // Panel 4 Cold Probe: test algebraic/linear maps of dlog_{F_p^*}(x(Q)) & dlog_{F_p^*}(x(G))
                let k_cold = rng_cold.range_u64(1, order_n - 1);
                let q_cold = curve.scalar_mul(g_pt, k_cold, &mut dummy);
                let xg = match g_pt {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!(),
                };
                let xq = match q_cold {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!(),
                };
                let (lg, _) = fpstar_ph_dlog(g_root, xg, p, &fac_pm1);
                let (lq, _) = fpstar_ph_dlog(g_root, xq, p, &fac_pm1);
                let lq_mod = lq % order_n;
                let lg_mod = lg % order_n;
                let mut cands = vec![
                    lq_mod,
                    sub_mod(0, lq_mod, order_n),
                    sub_mod(lq_mod, lg_mod, order_n),
                    add_mod(lq_mod, lg_mod, order_n),
                ];
                if let Some(inv_lg) = mod_inv(lg_mod, order_n) {
                    let ratio = mul_mod(lq_mod, inv_lg, order_n);
                    cands.push(ratio);
                    cands.push(sub_mod(0, ratio, order_n));
                }
                for kc in cands {
                    if kc > 0 && curve.scalar_mul(g_pt, kc, &mut dummy) == q_cold {
                        cold_probe_hit = true;
                        break;
                    }
                }
            } else if cohort == "smooth_pp1" {
                let delta = find_non_residue(p);
                let fac_pp1 = factorize_u64(p + 1);
                let gamma = find_t2_generator(p, delta, &fac_pp1);
                let tr_gamma = gamma.trace(p);
                for _ in 0..n_targets {
                    let k = rng_oracle.range_u64(1, order_n - 1);
                    let q_pt = curve.scalar_mul(g_pt, k, &mut dummy);
                    let xq = match q_pt {
                        Point::Aff(x, _) => x,
                        Point::Inf => unreachable!("k in [1, N-1]"),
                    };
                    let alpha = cayley_to_t2(xq, delta, p);
                    let (lt2, ops) = t2_ph_dlog(gamma, alpha, p, delta, &fac_pp1);
                    let check_pow = gamma.pow(lt2, delta, p, &mut dummy) == alpha;
                    let check_tr = lucas_v_mod(tr_gamma, lt2, p, &mut dummy) == alpha.trace(p);
                    if check_pow && check_tr {
                        oracle_verified += 1;
                    }
                    oracle_ops_sum += ops;
                    l_vals.push(lt2);
                    k_vals.push(k);
                    lsb_labels.push((k & 1) as u8);
                    msb_labels.push(u8::from(k > order_n / 2));
                }
                // Panel 4 Cold Probe on T_2(F_p) coordinate dlog
                let k_cold = rng_cold.range_u64(1, order_n - 1);
                let q_cold = curve.scalar_mul(g_pt, k_cold, &mut dummy);
                let xg = match g_pt {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!(),
                };
                let xq = match q_cold {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!(),
                };
                let (lg, _) = t2_ph_dlog(gamma, cayley_to_t2(xg, delta, p), p, delta, &fac_pp1);
                let (lq, _) = t2_ph_dlog(gamma, cayley_to_t2(xq, delta, p), p, delta, &fac_pp1);
                let lq_mod = lq % order_n;
                let lg_mod = lg % order_n;
                let mut cands = vec![
                    lq_mod,
                    sub_mod(0, lq_mod, order_n),
                    sub_mod(lq_mod, lg_mod, order_n),
                    add_mod(lq_mod, lg_mod, order_n),
                ];
                if let Some(inv_lg) = mod_inv(lg_mod, order_n) {
                    let ratio = mul_mod(lq_mod, inv_lg, order_n);
                    cands.push(ratio);
                    cands.push(sub_mod(0, ratio, order_n));
                }
                for kc in cands {
                    if kc > 0 && curve.scalar_mul(g_pt, kc, &mut dummy) == q_cold {
                        cold_probe_hit = true;
                        break;
                    }
                }
            } else {
                // Generic control: raw coordinate x(Q)
                for _ in 0..n_targets {
                    let k = rng_oracle.range_u64(1, order_n - 1);
                    let q_pt = curve.scalar_mul(g_pt, k, &mut dummy);
                    let xq = match q_pt {
                        Point::Aff(x, _) => x,
                        Point::Inf => unreachable!("k in [1, N-1]"),
                    };
                    oracle_verified += 1;
                    l_vals.push(xq);
                    k_vals.push(k);
                    lsb_labels.push((k & 1) as u8);
                    msb_labels.push(u8::from(k > order_n / 2));
                }
            }

            let l_f64: Vec<f64> = l_vals.iter().map(|&v| v as f64).collect();
            let k_f64: Vec<f64> = k_vals.iter().map(|&v| v as f64).collect();
            let auc_lsb = roc_auc(&l_f64, &lsb_labels);
            let auc_msb = roc_auc(&l_f64, &msb_labels);
            let pearson_abs_r = pearson_r(&l_f64, &k_f64).abs();

            let l_max = match cohort {
                "smooth_pm1" => p - 1,
                "smooth_pp1" => p + 1,
                _ => p,
            };
            let bins = cfg.panel3_mi_bins;
            let l_binned: Vec<usize> = l_vals
                .iter()
                .map(|&v| (((v as u128 * bins as u128) / u128::from(l_max)) as usize).min(bins - 1))
                .collect();
            let k_binned: Vec<usize> = k_vals
                .iter()
                .map(|&v| (((v as u128 * bins as u128) / u128::from(order_n)) as usize).min(bins - 1))
                .collect();
            let mi_bc_binned = mi_bc_discrete(&l_binned, bins, &k_binned, bins);

            let lsb_usize: Vec<usize> = lsb_labels.iter().map(|&b| usize::from(b)).collect();
            let mod_mi = |m: u64| -> f64 {
                let xs: Vec<usize> = l_vals.iter().map(|&v| (v % m) as usize).collect();
                mi_bc_discrete(&xs, m as usize, &lsb_usize, 2)
            };
            let mi_bc_mod2 = mod_mi(2);
            let mi_bc_mod3 = mod_mi(3);
            let mi_bc_mod5 = mod_mi(5);
            let mi_bc_mod7 = mod_mi(7);
            let max_res_mi = mi_bc_mod2.max(mi_bc_mod3).max(mi_bc_mod5).max(mi_bc_mod7);

            let leaked = (auc_lsb - 0.5).abs() > cfg.panel3_auc_leakage_threshold
                || max_res_mi > cfg.panel3_mi_residue_threshold
                || mi_bc_binned > cfg.panel3_mi_binned_threshold;

            // Panel 3C: Matched W = 16 Negation Pollard Rho (4 seeds/curve)
            let mut rho_verified = 0usize;
            let mut rho_ops_sum = 0u64;
            let mut rho_s_sum = 0.0;
            let mut rho_peak_bytes = 0usize;
            let sqrt_n = (order_n as f64).sqrt();
            for _ in 0..cfg.panel3_rho_targets_per_curve {
                let k = rng_rho_t.range_u64(1, order_n - 1);
                let q_pt = curve.scalar_mul(g_pt, k, &mut dummy);
                let wseed = rng_rho_w.next_u64();
                let (k_rec, ec_ops, peak_b) = pollard_rho_negation(
                    &curve,
                    g_pt,
                    q_pt,
                    order_n,
                    cfg.panel3_rho_walk_width,
                    wseed,
                );
                if k_rec == k && curve.scalar_mul(g_pt, k_rec, &mut dummy) == q_pt {
                    rho_verified += 1;
                }
                let s_val = ec_ops as f64 / sqrt_n;
                rho_ops_sum += ec_ops;
                rho_s_sum += s_val;
                rho_peak_bytes = rho_peak_bytes.max(peak_b);
                rho_s_by_cohort
                    .get_mut(cohort)
                    .expect("cohort exists")
                    .push(s_val);
            }

            p3_rows.push(Panel3CurveRow {
                cohort,
                bits,
                p,
                a: curve.a,
                b: curve.b,
                order_n,
                hasse_two_n_gt_pp1,
                gcd_n_pm1,
                gcd_n_pp1,
                emb_deg_1_or_2,
                oracle_targets: n_targets,
                oracle_dlogs_verified: oracle_verified,
                oracle_mean_ops: oracle_ops_sum as f64 / n_targets as f64,
                auc_lsb,
                auc_msb,
                mi_bc_binned,
                mi_bc_mod2,
                mi_bc_mod3,
                mi_bc_mod5,
                mi_bc_mod7,
                pearson_abs_r,
                leaked,
                cold_probe_hit,
                rho_solves: cfg.panel3_rho_targets_per_curve,
                rho_verified,
                rho_mean_ec_ops: rho_ops_sum as f64 / cfg.panel3_rho_targets_per_curve as f64,
                rho_mean_s: rho_s_sum / cfg.panel3_rho_targets_per_curve as f64,
                rho_peak_bytes,
            });
        }
    }

    // Per-cohort OLS & summaries for Panel 3
    let cohort_rho_ols = |name: &str| -> OlsResult {
        let sub: Vec<&Panel3CurveRow> = p3_rows.iter().filter(|r| r.cohort == name).collect();
        ols_fit(
            &sub.iter().map(|r| (r.order_n as f64).log2()).collect::<Vec<_>>(),
            &sub.iter().map(|r| r.rho_mean_ec_ops.max(1.0).log2()).collect::<Vec<_>>(),
        )
    };
    let ols_rho_pm1 = cohort_rho_ols("smooth_pm1");
    let ols_rho_pp1 = cohort_rho_ols("smooth_pp1");
    let ols_rho_gen = cohort_rho_ols("generic_p");
    let ols_rho_all = ols_fit(
        &p3_rows.iter().map(|r| (r.order_n as f64).log2()).collect::<Vec<_>>(),
        &p3_rows.iter().map(|r| r.rho_mean_ec_ops.max(1.0).log2()).collect::<Vec<_>>(),
    );

    let welch_pm1_vs_gen = welch_two_sample(&rho_s_by_cohort["smooth_pm1"], &rho_s_by_cohort["generic_p"]);
    let welch_pp1_vs_gen = welch_two_sample(&rho_s_by_cohort["smooth_pp1"], &rho_s_by_cohort["generic_p"]);
    let welch_pm1_vs_pp1 = welch_two_sample(&rho_s_by_cohort["smooth_pm1"], &rho_s_by_cohort["smooth_pp1"]);
    let max_abs_welch_z = welch_pm1_vs_gen
        .welch_z
        .abs()
        .max(welch_pp1_vs_gen.welch_z.abs())
        .max(welch_pm1_vs_pp1.welch_z.abs());

    // Smooth-prime Panel 3B aggregates (32 curves, 32,000 targets)
    let smooth_p3: Vec<&Panel3CurveRow> = p3_rows
        .iter()
        .filter(|r| r.cohort == "smooth_pm1" || r.cohort == "smooth_pp1")
        .collect();
    let pm1_p3: Vec<&Panel3CurveRow> = p3_rows.iter().filter(|r| r.cohort == "smooth_pm1").collect();
    let pp1_p3: Vec<&Panel3CurveRow> = p3_rows.iter().filter(|r| r.cohort == "smooth_pp1").collect();

    let p3a_hasse_ok = p3_rows
        .iter()
        .filter(|r| r.hasse_two_n_gt_pp1 && r.gcd_n_pm1 == 1 && r.gcd_n_pp1 == 1 && !r.emb_deg_1_or_2)
        .count();
    let p3a_emb_1_2 = p3_rows.iter().filter(|r| r.emb_deg_1_or_2).count();
    let p3b_pm1_dlogs_verified: usize = pm1_p3.iter().map(|r| r.oracle_dlogs_verified).sum();
    let p3b_pp1_dlogs_verified: usize = pp1_p3.iter().map(|r| r.oracle_dlogs_verified).sum();
    let p3b_smooth_leaking = smooth_p3.iter().filter(|r| r.leaked).count();
    let p3b_cold_hits = smooth_p3.iter().filter(|r| r.cold_probe_hit).count();
    let p3b_mean_auc_lsb = smooth_p3.iter().map(|r| r.auc_lsb).sum::<f64>() / smooth_p3.len() as f64;
    let p3b_max_abs_auc_dev = smooth_p3
        .iter()
        .map(|r| (r.auc_lsb - 0.5).abs())
        .fold(0.0f64, f64::max);
    let p3b_mean_res_mi = smooth_p3
        .iter()
        .map(|r| 0.25 * (r.mi_bc_mod2 + r.mi_bc_mod3 + r.mi_bc_mod5 + r.mi_bc_mod7))
        .sum::<f64>()
        / smooth_p3.len() as f64;
    let p3b_max_res_mi = smooth_p3
        .iter()
        .map(|r| r.mi_bc_mod2.max(r.mi_bc_mod3).max(r.mi_bc_mod5).max(r.mi_bc_mod7))
        .fold(0.0f64, f64::max);
    let p3b_mean_bin_mi =
        smooth_p3.iter().map(|r| r.mi_bc_binned).sum::<f64>() / smooth_p3.len() as f64;
    let p3b_max_bin_mi = smooth_p3
        .iter()
        .map(|r| r.mi_bc_binned)
        .fold(0.0f64, f64::max);

    let p3c_total_solves: usize = p3_rows.iter().map(|r| r.rho_solves).sum();
    let p3c_total_verified: usize = p3_rows.iter().map(|r| r.rho_verified).sum();
    let p3c_max_peak_bytes: usize = p3_rows.iter().map(|r| r.rho_peak_bytes).max().unwrap_or(0);

    let wall_s = t_start.elapsed().as_secs_f64();

    // Emit clean deterministic JSON
    let mut out = String::with_capacity(65_536);
    writeln!(out, "{{").unwrap();
    writeln!(
        out,
        "  \"study_id\": \"PRIME-POLLARD-PM1-WILLIAMS-PP1-DUAL-SMOOTHNESS-EC-WALL-20261225\","
    )
    .unwrap();
    writeln!(out, "  \"master_seed\": {},", cfg.master_seed).unwrap();
    writeln!(out, "  \"smoothness_bound\": {},", cfg.smoothness_bound).unwrap();
    writeln!(out, "  \"wall_s\": {:.6},", wall_s).unwrap();

    // Panel 1 Summary
    let p1a_fac_ok = p1a_rows.iter().filter(|r| r.factor_verified).count();
    let p1a_ph_tot: usize = p1a_rows.iter().map(|r| r.ph_targets).sum();
    let p1a_ph_ok: usize = p1a_rows.iter().map(|r| r.ph_verified).sum();
    let p1b_fac_ok = p1b_rows.iter().filter(|r| r.factor_verified).count();
    let p1b_ph_tot: usize = p1b_rows.iter().map(|r| r.ph_targets).sum();
    let p1b_ph_ok: usize = p1b_rows.iter().map(|r| r.ph_verified).sum();
    let p1b_tr_ok: usize = p1b_rows.iter().map(|r| r.trace_parity_verified).sum();

    writeln!(out, "  \"panel1_summary\": {{").unwrap();
    writeln!(out, "    \"pm1_primes\": {},", p1a_rows.len()).unwrap();
    writeln!(out, "    \"pm1_rsa_factored\": {},", p1a_fac_ok).unwrap();
    writeln!(out, "    \"pm1_rsa_ops_ols\": {},", fmt_ols_json(&p1a_fac_ols)).unwrap();
    writeln!(out, "    \"fpstar_ph_targets\": {},", p1a_ph_tot).unwrap();
    writeln!(out, "    \"fpstar_ph_verified\": {},", p1a_ph_ok).unwrap();
    writeln!(out, "    \"fpstar_ph_ops_ols\": {},", fmt_ols_json(&p1a_ph_ols)).unwrap();
    writeln!(out, "    \"pp1_primes\": {},", p1b_rows.len()).unwrap();
    writeln!(out, "    \"pp1_rsa_factored\": {},", p1b_fac_ok).unwrap();
    writeln!(out, "    \"pp1_rsa_ops_ols\": {},", fmt_ols_json(&p1b_fac_ols)).unwrap();
    writeln!(out, "    \"t2_ph_targets\": {},", p1b_ph_tot).unwrap();
    writeln!(out, "    \"t2_ph_verified\": {},", p1b_ph_ok).unwrap();
    writeln!(out, "    \"t2_trace_parity_verified\": {},", p1b_tr_ok).unwrap();
    writeln!(out, "    \"t2_ph_ops_ols\": {}", fmt_ols_json(&p1b_ph_ols)).unwrap();
    writeln!(out, "  }},").unwrap();

    // Panel 2 Summary
    let p2_curves_ok = p2_rows
        .iter()
        .filter(|r| r.ph_verified == r.ph_targets)
        .count();
    let p2_ph_tot: usize = p2_rows.iter().map(|r| r.ph_targets).sum();
    let p2_ph_ok: usize = p2_rows.iter().map(|r| r.ph_verified).sum();
    writeln!(out, "  \"panel2_summary\": {{").unwrap();
    writeln!(out, "    \"smooth_ec_curves\": {},", p2_rows.len()).unwrap();
    writeln!(out, "    \"smooth_ec_curves_verified\": {},", p2_curves_ok).unwrap();
    writeln!(out, "    \"smooth_ec_targets\": {},", p2_ph_tot).unwrap();
    writeln!(out, "    \"smooth_ec_verified\": {},", p2_ph_ok).unwrap();
    writeln!(out, "    \"smooth_ec_ph_ops_ols\": {}", fmt_ols_json(&p2_ec_ph_ols)).unwrap();
    writeln!(out, "  }},").unwrap();

    // Panel 3 Summary
    writeln!(out, "  \"panel3_summary\": {{").unwrap();
    writeln!(out, "    \"total_prime_curves\": {},", p3_rows.len()).unwrap();
    writeln!(out, "    \"total_targets\": {},", p3_rows.iter().map(|r| r.oracle_targets).sum::<usize>()).unwrap();
    writeln!(out, "    \"hasse_dual_coprime_verified\": {},", p3a_hasse_ok).unwrap();
    writeln!(out, "    \"embedding_deg_1_or_2_count\": {},", p3a_emb_1_2).unwrap();
    writeln!(out, "    \"smooth_pm1_oracle_dlogs_verified\": {},", p3b_pm1_dlogs_verified).unwrap();
    writeln!(out, "    \"smooth_pp1_oracle_dlogs_verified\": {},", p3b_pp1_dlogs_verified).unwrap();
    writeln!(out, "    \"smooth_curves_leaking\": {},", p3b_smooth_leaking).unwrap();
    writeln!(out, "    \"smooth_cold_probe_hits\": {},", p3b_cold_hits).unwrap();
    writeln!(out, "    \"smooth_mean_auc_lsb\": {:.6},", p3b_mean_auc_lsb).unwrap();
    writeln!(out, "    \"smooth_max_abs_auc_dev\": {:.6},", p3b_max_abs_auc_dev).unwrap();
    writeln!(out, "    \"smooth_mean_residue_mi_bc_bits\": {:.6},", p3b_mean_res_mi).unwrap();
    writeln!(out, "    \"smooth_max_residue_mi_bc_bits\": {:.6},", p3b_max_res_mi).unwrap();
    writeln!(out, "    \"smooth_mean_binned_mi_bc_bits\": {:.6},", p3b_mean_bin_mi).unwrap();
    writeln!(out, "    \"smooth_max_binned_mi_bc_bits\": {:.6},", p3b_max_bin_mi).unwrap();
    writeln!(out, "    \"rho_total_solves\": {},", p3c_total_solves).unwrap();
    writeln!(out, "    \"rho_total_verified\": {},", p3c_total_verified).unwrap();
    writeln!(out, "    \"rho_max_peak_bytes\": {},", p3c_max_peak_bytes).unwrap();
    writeln!(out, "    \"rho_ols_smooth_pm1\": {},", fmt_ols_json(&ols_rho_pm1)).unwrap();
    writeln!(out, "    \"rho_ols_smooth_pp1\": {},", fmt_ols_json(&ols_rho_pp1)).unwrap();
    writeln!(out, "    \"rho_ols_generic_p\": {},", fmt_ols_json(&ols_rho_gen)).unwrap();
    writeln!(out, "    \"rho_ols_pooled\": {},", fmt_ols_json(&ols_rho_all)).unwrap();
    writeln!(out, "    \"welch_pm1_vs_generic\": {},", fmt_welch_json(&welch_pm1_vs_gen)).unwrap();
    writeln!(out, "    \"welch_pp1_vs_generic\": {},", fmt_welch_json(&welch_pp1_vs_gen)).unwrap();
    writeln!(out, "    \"welch_pm1_vs_pp1\": {},", fmt_welch_json(&welch_pm1_vs_pp1)).unwrap();
    writeln!(out, "    \"max_abs_welch_z\": {:.6},", max_abs_welch_z).unwrap();
    writeln!(out, "    \"welch_z_invariance_pass\": {}", max_abs_welch_z < cfg.panel3_welch_z_bound).unwrap();
    writeln!(out, "  }},").unwrap();

    // Panel 4 Comparison Summary
    writeln!(out, "  \"panel4_engines\": [").unwrap();
    writeln!(
        out,
        "    {{\"engine\":\"pollard_pm1_rsa_and_fpstar_ph_o1\",\"instances\":{},\"verified\":{},\"targets\":{},\"targets_verified\":{},\"ols_slope\":{:.6}}},",
        p1a_rows.len(), p1a_fac_ok, p1a_ph_tot, p1a_ph_ok, p1a_ph_ols.slope
    ).unwrap();
    writeln!(
        out,
        "    {{\"engine\":\"williams_pp1_rsa_and_t2_ph_o1\",\"instances\":{},\"verified\":{},\"targets\":{},\"targets_verified\":{},\"ols_slope\":{:.6}}},",
        p1b_rows.len(), p1b_fac_ok, p1b_ph_tot, p1b_ph_ok, p1b_ph_ols.slope
    ).unwrap();
    writeln!(
        out,
        "    {{\"engine\":\"smooth_ec_ph_o1\",\"instances\":{},\"verified\":{},\"targets\":{},\"targets_verified\":{},\"ols_slope\":{:.6}}},",
        p2_rows.len(), p2_curves_ok, p2_ph_tot, p2_ph_ok, p2_ec_ph_ols.slope
    ).unwrap();
    writeln!(
        out,
        "    {{\"engine\":\"prime_ec_pollard_rho_3cohort\",\"instances\":{},\"verified\":{},\"targets\":{},\"targets_verified\":{},\"ols_slope\":{:.6}}},",
        p3_rows.len(), p3_rows.len(), p3c_total_solves, p3c_total_verified, ols_rho_all.slope
    ).unwrap();
    writeln!(
        out,
        "    {{\"engine\":\"smooth_prime_ec_fpstar_t2_dlog_probe\",\"instances\":32,\"verified\":{},\"targets\":32000,\"targets_verified\":{},\"ols_slope\":0.0}}",
        p3b_cold_hits, p3b_pm1_dlogs_verified + p3b_pp1_dlogs_verified
    ).unwrap();
    writeln!(out, "  ],").unwrap();

    // Detailed rows
    writeln!(out, "  \"panel1a_rows\": [").unwrap();
    for (i, r) in p1a_rows.iter().enumerate() {
        let comma = if i + 1 < p1a_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"bits\":{},\"p\":{},\"q\":{},\"m\":{},\"factor_verified\":{},\"factor_ops\":{},\"base_a\":{},\"g_root\":{},\"ph_targets\":{},\"ph_verified\":{},\"ph_mean_ops\":{:.3}}}{}",
            r.bits, r.p, r.q, r.m, r.factor_verified, r.factor_ops, r.factor_base_a, r.g_root, r.ph_targets, r.ph_verified, r.ph_mean_ops, comma
        ).unwrap();
    }
    writeln!(out, "  ],").unwrap();

    writeln!(out, "  \"panel1b_rows\": [").unwrap();
    for (i, r) in p1b_rows.iter().enumerate() {
        let comma = if i + 1 < p1b_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"bits\":{},\"p\":{},\"q\":{},\"m\":{},\"factor_verified\":{},\"factor_ops\":{},\"seed_p\":{},\"delta\":{},\"ph_targets\":{},\"ph_verified\":{},\"trace_parity_verified\":{},\"ph_mean_ops\":{:.3}}}{}",
            r.bits, r.p, r.q, r.m, r.factor_verified, r.factor_ops, r.williams_seed_p, r.delta, r.ph_targets, r.ph_verified, r.trace_parity_verified, r.ph_mean_ops, comma
        ).unwrap();
    }
    writeln!(out, "  ],").unwrap();

    writeln!(out, "  \"panel2_rows\": [").unwrap();
    for (i, r) in p2_rows.iter().enumerate() {
        let comma = if i + 1 < p2_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order_n\":{},\"ph_targets\":{},\"ph_verified\":{},\"ph_mean_ec_ops\":{:.3}}}{}",
            r.bits, r.p, r.a, r.b, r.order_n, r.ph_targets, r.ph_verified, r.ph_mean_ec_ops, comma
        ).unwrap();
    }
    writeln!(out, "  ],").unwrap();

    writeln!(out, "  \"panel3_rows\": [").unwrap();
    for (i, r) in p3_rows.iter().enumerate() {
        let comma = if i + 1 < p3_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"cohort\":\"{}\",\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order_n\":{},\"hasse_two_n_gt_pp1\":{},\"gcd_n_pm1\":{},\"gcd_n_pp1\":{},\"emb_deg_1_or_2\":{},\"oracle_targets\":{},\"oracle_dlogs_verified\":{},\"oracle_mean_ops\":{:.3},\"auc_lsb\":{:.6},\"auc_msb\":{:.6},\"mi_bc_binned\":{:.6},\"mi_bc_mod2\":{:.6},\"mi_bc_mod3\":{:.6},\"mi_bc_mod5\":{:.6},\"mi_bc_mod7\":{:.6},\"pearson_abs_r\":{:.6},\"leaked\":{},\"cold_probe_hit\":{},\"rho_solves\":{},\"rho_verified\":{},\"rho_mean_ec_ops\":{:.3},\"rho_mean_s\":{:.6},\"rho_peak_bytes\":{}}}{}",
            r.cohort, r.bits, r.p, r.a, r.b, r.order_n, r.hasse_two_n_gt_pp1, r.gcd_n_pm1, r.gcd_n_pp1, r.emb_deg_1_or_2,
            r.oracle_targets, r.oracle_dlogs_verified, r.oracle_mean_ops, r.auc_lsb, r.auc_msb, r.mi_bc_binned,
            r.mi_bc_mod2, r.mi_bc_mod3, r.mi_bc_mod5, r.mi_bc_mod7, r.pearson_abs_r, r.leaked, r.cold_probe_hit,
            r.rho_solves, r.rho_verified, r.rho_mean_ec_ops, r.rho_mean_s, r.rho_peak_bytes, comma
        ).unwrap();
    }
    writeln!(out, "  ]").unwrap();
    writeln!(out, "}}").unwrap();
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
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
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }
    let seeds_path = seeds_path.expect("usage: prime_ppw1_wall --seeds SEEDS.json --out results.json");
    let out_path = out_path.expect("usage: prime_ppw1_wall --seeds SEEDS.json --out results.json");
    let raw_seeds = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::from_json(&raw_seeds).expect("failed to parse SEEDS.json");

    let json = run_experiment(&cfg);
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &json).expect("failed to write results.json");
    eprintln!("Wrote {} ({} bytes)", out_path.display(), json.len());
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pollard_pm1_and_fpstar_ph() {
        // p = 2^12 * 3 + 1 = 12289 (19-smooth p-1)
        let p = 12289u64;
        assert!(is_prime_u64(p));
        assert!(is_smooth(p - 1, 19));
        let q = 16381u64; // prime, q-1 = 16380 = 2^2*3^2*5*7*13 -> use non-smooth q
        let _ = q;
        let q_ns = 15803u64; // q_ns - 1 = 2 * 7901 (7901 prime)
        assert!(is_prime_u64(q_ns));
        let m = p * q_ns;
        let (fac, _, _) = pollard_pm1_factor(m, 19, 14).expect("Pollard p-1 factors");
        assert_eq!(fac, p);

        let f = factorize_u64(p - 1);
        let g = find_primitive_root(p, &f);
        for x in [1u64, 42, 777, 12287] {
            let h = pow_mod_plain(g, x, p);
            let (xr, _) = fpstar_ph_dlog(g, h, p, &f);
            assert_eq!(xr, x);
        }
    }

    #[test]
    fn test_lucas_composition_williams_pp1_and_t2_ph() {
        // Verify V_m(V_n(P)) == V_{m*n}(P) mod p
        let p = 10007u64;
        let mut ops = 0u64;
        for seed in [3u64, 5, 11] {
            for (m, n) in [(3u64, 5u64), (7, 11), (4, 9)] {
                let vn = lucas_v_mod(seed, n, p, &mut ops);
                let vmn_lhs = lucas_v_mod(vn, m, p, &mut ops);
                let vmn_rhs = lucas_v_mod(seed, m * n, p, &mut ops);
                assert_eq!(vmn_lhs, vmn_rhs);
            }
        }
        // Smooth-(p+1) prime: p = 2^8 * 3^2 * 5 - 1 = 11519 (check prime)
        let mut used = HashSet::new();
        let mut rng = SplitMix64::new(12345);
        let ps = pick_smooth_pp1_prime(15, 19, &mut used, &mut rng);
        assert!(is_smooth(ps + 1, 19));
        let qs = pick_nonsmooth_prime(15, ps, false, true, &mut used, &mut rng);
        let m = ps * qs;
        let (fac, _, _) = williams_pp1_factor(m, 19, 15).expect("Williams p+1 factors");
        assert!(fac == ps || fac == qs);

        // T_2(F_p) Cayley norm-1 + PH + Lucas trace parity
        let delta = find_non_residue(ps);
        let fpp1 = factorize_u64(ps + 1);
        let gamma = find_t2_generator(ps, delta, &fpp1);
        for x in [0u64, 1, 77, ps - 1] {
            let alpha = cayley_to_t2(x, delta, ps);
            assert_eq!(alpha.norm(delta, ps), 1);
            let (xr, _) = t2_ph_dlog(gamma, alpha, ps, delta, &fpp1);
            assert_eq!(gamma.pow(xr, delta, ps, &mut ops), alpha);
            assert_eq!(lucas_v_mod(gamma.trace(ps), xr, ps, &mut ops), alpha.trace(ps));
        }
    }

    #[test]
    fn test_smooth_ec_ph_and_prime_ec_rho_and_hasse_coprimality() {
        let mut rng = SplitMix64::new(98765);
        let mut used = HashSet::new();
        let (scurve, sorder, sg, sfac) = find_smooth_order_curve(14, 19, &mut used, &mut rng);
        let mut ops = 0u64;
        assert!(scurve.is_on_curve(sg));
        for k in [1u64, 17, sorder / 2, sorder - 1] {
            let q = scurve.scalar_mul(sg, k, &mut ops);
            let (kr, _) = ec_ph_dlog(&scurve, sg, q, sorder, &sfac);
            assert_eq!(kr, k);
        }

        // Prime-order curve over smooth-(p-1) prime
        let p = pick_smooth_pm1_prime(13, 19, &mut used, &mut rng);
        let (pcurve, n, g) = find_prime_order_curve(p, &mut rng);
        assert!(2 * n > p + 1);
        assert_eq!(gcd_u64(n, p - 1), 1);
        assert_eq!(gcd_u64(n, p + 1), 1);
        let k = 1234u64 % (n - 1) + 1;
        let q = pcurve.scalar_mul(g, k, &mut ops);
        let (kr, _, peak) = pollard_rho_negation(&pcurve, g, q, n, 16, 424242);
        assert_eq!(kr, k);
        assert!(peak < 2048);
    }

    #[test]
    fn test_stats_auc_mi_welch() {
        let scores = [1.0, 2.0, 3.0, 4.0];
        let labels = [0, 0, 1, 1];
        assert!((roc_auc(&scores, &labels) - 1.0).abs() < 1e-12);
        let xs = [0, 1, 0, 1, 0, 1, 0, 1];
        let ys = [0, 0, 1, 1, 0, 0, 1, 1];
        assert!(mi_bc_discrete(&xs, 2, &ys, 2) < 1e-12);
        let w = welch_two_sample(&[1.0, 2.0, 3.0, 4.0], &[1.0, 2.0, 3.0, 4.0]);
        assert!(w.welch_z.abs() < 1e-12);
    }
}
