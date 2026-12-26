#![forbid(unsafe_code)]

//! Wave 73B (`PRIME-TRACE-ZERO-VARIETY-G3-G5-ORTHOGONALITY-20261225`):
//! Exact zero-dependency arithmetic for prime-field elliptic curves `E(F_p)` and
//! Frey-Lange trace-zero varieties `G_3(E) subset E(F_{p^3})` and `G_5(E) subset E(F_{p^5})`.

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Simple JSON Reader for SEEDS.json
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let thresh = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= thresh {
                return r % bound;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub streams: HashMap<String, u64>,
    pub panel1_curve_bits: Vec<u32>,
    pub panel1_fp3_points: usize,
    pub panel1_fp5_points: usize,
    pub panel1_g3_s3_outer_cap: usize,
    pub panel1_g3_s3_inner_cap: usize,
    pub panel2_cold_curve_bits: Vec<u32>,
    pub panel2_fp3_base_points: usize,
    pub panel2_fp5_base_points: usize,
    pub panel2_mixing_trials: usize,
    pub panel2_mixing_arity: usize,
    pub panel3_fp_curve_bits: Vec<u32>,
    pub panel3_g3_curve_bits: Vec<u32>,
    pub panel3_rho_walk_width: usize,
    pub panel3_rho_targets: usize,
    pub panel3_g3_min_subgroup_ratio: f64,
}

fn find_json_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing JSON key {key}"));
    let after = &text[pos + needle.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("bad u64 for {key}: {e}"))
}

fn find_json_f64(text: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing JSON key {key}"));
    let after = &text[pos + needle.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<f64>()
        .unwrap_or_else(|e| panic!("bad f64 for {key}: {e}"))
}

fn find_json_u32_array(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing JSON array key {key}"));
    let after = &text[pos + needle.len()..];
    let lb = after.find('[').expect("missing [");
    let rb = after[lb..].find(']').expect("missing ]");
    let inner = &after[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("bad u32 in array"))
            }
        })
        .collect()
}

impl SeedsConfig {
    pub fn from_json_str(text: &str) -> Self {
        let stream_names = [
            "panel1_curve_gen",
            "panel1_fp3_points",
            "panel1_fp5_points",
            "panel1_g3_s3_scan",
            "panel2_cold_curves",
            "panel2_fp3_proj",
            "panel2_fp5_proj",
            "panel2_mixing_null",
            "panel3_fp_curves",
            "panel3_fp_targets",
            "panel3_fp_walks",
            "panel3_g3_curves",
            "panel3_g3_targets",
            "panel3_g3_walks",
        ];
        let mut streams = HashMap::new();
        for name in stream_names {
            streams.insert(name.to_string(), find_json_u64(text, name));
        }
        Self {
            master_seed: find_json_u64(text, "master_seed"),
            streams,
            panel1_curve_bits: find_json_u32_array(text, "panel1_curve_bits"),
            panel1_fp3_points: find_json_u64(text, "fp3_points_per_curve") as usize,
            panel1_fp5_points: find_json_u64(text, "fp5_points_per_curve") as usize,
            panel1_g3_s3_outer_cap: find_json_u64(text, "g3_s3_pair_outer_cap") as usize,
            panel1_g3_s3_inner_cap: find_json_u64(text, "g3_s3_pair_inner_cap") as usize,
            panel2_cold_curve_bits: find_json_u32_array(text, "panel2_cold_curve_bits"),
            panel2_fp3_base_points: find_json_u64(text, "fp3_base_points_per_curve") as usize,
            panel2_fp5_base_points: find_json_u64(text, "fp5_base_points_per_curve") as usize,
            panel2_mixing_trials: find_json_u64(text, "mixing_trials_per_curve") as usize,
            panel2_mixing_arity: find_json_u64(text, "mixing_relation_arity") as usize,
            panel3_fp_curve_bits: find_json_u32_array(text, "panel3_fp_curve_bits"),
            panel3_g3_curve_bits: find_json_u32_array(text, "panel3_g3_curve_bits"),
            panel3_rho_walk_width: find_json_u64(text, "rho_walk_width") as usize,
            panel3_rho_targets: find_json_u64(text, "rho_targets_per_curve") as usize,
            panel3_g3_min_subgroup_ratio: find_json_f64(text, "g3_min_subgroup_ratio"),
        }
    }

    pub fn stream(&self, name: &str) -> SplitMix64 {
        SplitMix64::new(*self.streams.get(name).expect("missing stream"))
    }
}

// ============================================================================
// 2. Exact Prime-Field F_p Arithmetic & Number Theory
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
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
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a.is_multiple_of(p) {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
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
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &a in &witnesses {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn largest_prime_factor_u64(mut n: u64) -> u64 {
    let mut best = 1u64;
    let mut d = 2u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) {
            best = d;
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > best {
        best = n;
    }
    best
}

pub fn tonelli_shanks_fp(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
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
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while tmp != 1 {
            tmp = mod_mul(tmp, tmp, p);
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

/// Exact cube roots of `a` in `F_p` for `p == 1 (mod 3)` via Adleman-Manders-Miller.
/// Returns all 3 distinct cube roots if `a` is a nonzero cube, or `vec![0]` if `a == 0`.
pub fn cube_roots_fp(a: u64, p: u64) -> Vec<u64> {
    let a = a % p;
    if a == 0 {
        return vec![0];
    }
    assert_eq!((p - 1) % 3, 0, "cube_roots_fp requires p == 1 (mod 3)");
    if mod_pow(a, (p - 1) / 3, p) != 1 {
        return Vec::new();
    }
    // Find primitive 3-Sylow generator from smallest cubic non-residue.
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 3, p) == 1 {
        z += 1;
    }
    let zeta = mod_pow(z, (p - 1) / 3, p);
    let zeta2 = mod_mul(zeta, zeta, p);

    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(3) {
        q /= 3;
        s += 1;
    }
    // Find r0 such that r0^3 / a has 3-power order.
    let (mut r, mut t) = if q % 3 == 1 {
        // r0 = a^((2*q + 1)/3) => r0^3 = a^(2q+1), so t = a^q has (r0 / ...)^3 = a^(2q+1)
        // Simpler: r = a^((q + 2)/3) if q == 1 mod 3? No, (q+2)/3 is integer!
        // Then r^3 = a^(q+2) => (a^-1 * r^3) = a^(q+1)? Wait:
        // If q == 1 (mod 3): 3 | (2q + 1), set k = (2q + 1)/3 => 3k = 2q + 1 => r = a^k => r^3 = a^(2q+1) => r^3 * a^(-1) = a^(2q), invert!
        // Even cleaner: set inv_r = a^((q - 1)/3) => r = a^((2q + 1)/3)? Check:
        // Wait: if q == 1 mod 3, let e = (q - 1) / 3. Set r = a * a^e? No: (a^e)^3 = a^(q-1).
        // Set x = a^((q + 2)/3)? (q+2) is div by 3! x^3 = a^(q+2).
        // Better: we want x^3 = a * t where t^(3^(s-1)) = 1.
        // If q == 1 mod 3: let k = (2*q + 1) / 3 => 3k = 2q + 1 => (a^k)^3 = a * (a^q)^2, so t = a^(2q), and we want x^3 / t = a!
        // Wait: let r = a^((q + 2)/3) doesn't give a*t; let r = a^((2*q + 1)/3): r^3 = a * a^(2q), so (r / g)^3 = a if g^3 = a^(2q).
        // To keep standard AMM sign: let r = a^((q + 1)/3) when q == 2 mod 3 => r^3 = a * a^q => want c_corr^3 = a^q, then (r / c_corr)^3 = a.
        // When q == 1 mod 3: let r = a^((2*q + 1)/3) => r^3 = a * a^(2q) => want c_corr^3 = a^(2q), then (r / c_corr)^3 = a.
        let k = (2 * q + 1) / 3;
        let r0 = mod_pow(a, k, p);
        let aq = mod_pow(a, q, p);
        let t0 = mod_mul(aq, aq, p);
        (r0, t0)
    } else {
        // q == 2 (mod 3)
        let k = (q + 1) / 3;
        let r0 = mod_pow(a, k, p);
        let t0 = mod_pow(a, q, p);
        (r0, t0)
    };

    let mut c = mod_pow(z, q, p);
    let mut m = s;
    let c_order_pow = |val: u64, k_pow: u32| -> u64 {
        let mut cur = val;
        for _ in 0..k_pow {
            let cur2 = mod_mul(cur, cur, p);
            cur = mod_mul(cur2, cur, p);
        }
        cur
    };

    // Invariant: r^3 == a * t (mod p), order(t) | 3^(m-1), order(c) = 3^m.
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = c_order_pow(t, 1);
        while tmp != 1 {
            tmp = c_order_pow(tmp, 1);
            i += 1;
        }
        // b = c^(3^(m - i - 1)), so b^3 = c^(3^(m - i)) has order 3^i.
        let b = c_order_pow(c, m - i - 1);
        let b3 = c_order_pow(b, 1);
        // Either t / b3 or t / b3^2 has strictly smaller order < 3^i!
        let b3_inv = mod_inv(b3, p).expect("nonzero b3");
        let b_inv = mod_inv(b, p).expect("nonzero b");
        let t1 = mod_mul(t, b3_inv, p);
        if c_order_pow(t1, i - 1) == 1 {
            r = mod_mul(r, b_inv, p);
            t = t1;
        } else {
            let b_inv2 = mod_mul(b_inv, b_inv, p);
            let b3_inv2 = mod_mul(b3_inv, b3_inv, p);
            r = mod_mul(r, b_inv2, p);
            t = mod_mul(t, b3_inv2, p);
        }
        c = b3;
        m = i;
    }

    let r1 = mod_mul(r, zeta, p);
    let r2 = mod_mul(r, zeta2, p);
    debug_assert_eq!(mod_mul(mod_mul(r, r, p), r, p), a);
    debug_assert_eq!(mod_mul(mod_mul(r1, r1, p), r1, p), a);
    debug_assert_eq!(mod_mul(mod_mul(r2, r2, p), r2, p), a);
    let mut roots = vec![r, r1, r2];
    roots.sort_unstable();
    roots
}

// ============================================================================
// 3. Exact Trace-Zero Order Identities (u128 / i128, zero overflow for p < 2^24)
// ============================================================================

pub fn trace_t3(p: u64, t: i64) -> i128 {
    let p = p as i128;
    let t = t as i128;
    t * t * t - 3 * p * t
}

pub fn trace_t5(p: u64, t: i64) -> i128 {
    let p = p as i128;
    let t = t as i128;
    let t2 = t * t;
    let t3 = t2 * t;
    let t5 = t3 * t2;
    t5 - 5 * p * t3 + 5 * p * p * t
}

pub fn ord_e1(p: u64, t: i64) -> u64 {
    (p as i64 + 1 - t) as u64
}

pub fn ord_g3(p: u64, t: i64) -> u128 {
    let p = p as i128;
    let t = t as i128;
    let val = p * p + p * t - p + t * t + t + 1;
    assert!(val > 0);
    val as u128
}

pub fn ord_e3(p: u64, t: i64) -> u128 {
    let p = p as i128;
    let val = p * p * p + 1 - trace_t3(p as u64, t);
    assert!(val > 0);
    val as u128
}

pub fn ord_g5(p: u64, t: i64) -> u128 {
    let p = p as i128;
    let t = t as i128;
    let p2 = p * p;
    let p3 = p2 * p;
    let p4 = p2 * p2;
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t2 * t2;
    let val = p4
        + p3 * t
        - p3
        + p2 * t2
        - 2 * p2 * t
        + p2
        + p * t3
        - 3 * p * t2
        - 2 * p * t
        - p
        + t4
        + t3
        + t2
        + t
        + 1;
    assert!(val > 0);
    val as u128
}

pub fn ord_e5(p: u64, t: i64) -> u128 {
    let p = p as i128;
    let p2 = p * p;
    let p5 = p2 * p2 * p;
    let val = p5 + 1 - trace_t5(p as u64, t);
    assert!(val > 0);
    val as u128
}

pub fn phi3_mod(p: u64, m: u64) -> u64 {
    let pm = p % m;
    let p2 = mod_mul(pm, pm, m);
    mod_add(mod_add(p2, pm, m), 1 % m, m)
}

pub fn phi5_mod(p: u64, m: u64) -> u64 {
    let pm = p % m;
    let p2 = mod_mul(pm, pm, m);
    let p3 = mod_mul(p2, pm, m);
    let p4 = mod_mul(p2, p2, m);
    mod_add(
        mod_add(mod_add(p4, p3, m), mod_add(p2, pm, m), m),
        1 % m,
        m,
    )
}

// ============================================================================
// 4. Univariate Polynomial Utilities over F_p (for Rabin Irreducibility & Inv)
// ============================================================================

fn poly_trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = mod_sub(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

fn poly_mul(a: &[u64], b: &[u64], p: u64, mul_counter: &mut u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            *mul_counter += 1;
            out[i + j] = mod_add(out[i + j], mod_mul(ai, bj, p), p);
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_div_rem(a: &[u64], b: &[u64], p: u64, mul_counter: &mut u64) -> (Vec<u64>, Vec<u64>) {
    assert!(!b.is_empty());
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let deg_b = b.len() - 1;
    let lc_b_inv = mod_inv(b[deg_b], p).expect("invertible leading coeff");
    *mul_counter += 1;
    if r.len() < b.len() {
        return (Vec::new(), r);
    }
    let mut q = vec![0u64; r.len() - b.len() + 1];
    while r.len() >= b.len() {
        let shift = r.len() - b.len();
        let coeff = mod_mul(r[r.len() - 1], lc_b_inv, p);
        *mul_counter += 1;
        q[shift] = coeff;
        for j in 0..b.len() {
            if b[j] != 0 {
                *mul_counter += 1;
                let prod = mod_mul(coeff, b[j], p);
                r[shift + j] = mod_sub(r[shift + j], prod, p);
            }
        }
        poly_trim(&mut r);
    }
    poly_trim(&mut q);
    (q, r)
}

fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r0 = a.to_vec();
    let mut r1 = b.to_vec();
    poly_trim(&mut r0);
    poly_trim(&mut r1);
    let mut dummy = 0u64;
    while !r1.is_empty() {
        let (_, rem) = poly_div_rem(&r0, &r1, p, &mut dummy);
        r0 = r1;
        r1 = rem;
    }
    if let Some(&lc) = r0.last() {
        let inv = mod_inv(lc, p).unwrap();
        for c in &mut r0 {
            *c = mod_mul(*c, inv, p);
        }
    }
    r0
}

fn poly_inv_mod(a: &[u64], modulus: &[u64], p: u64, mul_counter: &mut u64) -> Option<Vec<u64>> {
    let mut old_r = modulus.to_vec();
    let mut r = a.to_vec();
    poly_trim(&mut old_r);
    poly_trim(&mut r);
    if r.is_empty() {
        return None;
    }
    let mut old_t: Vec<u64> = Vec::new();
    let mut t: Vec<u64> = vec![1];
    while !r.is_empty() {
        let (q, rem) = poly_div_rem(&old_r, &r, p, mul_counter);
        let qt = poly_mul(&q, &t, p, mul_counter);
        let next_t = poly_sub(&old_t, &qt, p);
        old_r = r;
        r = rem;
        old_t = t;
        t = next_t;
    }
    if old_r.len() != 1 {
        return None;
    }
    let inv_lc = mod_inv(old_r[0], p)?;
    *mul_counter += 1;
    for c in &mut old_t {
        *c = mod_mul(*c, inv_lc, p);
        *mul_counter += 1;
    }
    poly_trim(&mut old_t);
    Some(old_t)
}

fn poly_pow_mod(base: &[u64], mut exp: u128, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut b = base.to_vec();
    let mut dummy = 0u64;
    while exp > 0 {
        if (exp & 1) == 1 {
            let prod = poly_mul(&res, &b, p, &mut dummy);
            let (_, rem) = poly_div_rem(&prod, modulus, p, &mut dummy);
            res = rem;
        }
        let sq = poly_mul(&b, &b, p, &mut dummy);
        let (_, rem) = poly_div_rem(&sq, modulus, p, &mut dummy);
        b = rem;
        exp >>= 1;
    }
    res
}

// ============================================================================
// 5. Exact F_{p^3} = F_p[u] / (u^3 - c1*u - c0) Arithmetic
// ============================================================================

pub type Fp3 = [u64; 3];

#[derive(Clone, Debug)]
pub struct Fp3Ctx {
    pub p: u64,
    pub c0: u64,
    pub c1: u64,
    pub is_binomial: bool,
    pub zeta: Option<u64>,
    pub modulus: Vec<u64>,
    pub frob_u: Fp3,
    pub frob_u2: Fp3,
    pub non_residue: Fp3,
}

impl Fp3Ctx {
    pub fn new(p: u64) -> Self {
        assert!(p > 5 && is_prime_u64(p));
        let (c0, c1, is_binomial, zeta) = if (p - 1).is_multiple_of(3) {
            let mut c = 2u64;
            while mod_pow(c, (p - 1) / 3, p) == 1 {
                c += 1;
            }
            let z = mod_pow(c, (p - 1) / 3, p);
            (c, 0u64, true, Some(z))
        } else {
            // Find irreducible u^3 - c1*u - c0 via Rabin test: gcd(u^p - u, f) == 1.
            let mut found = None;
            'outer: for cand_c1 in 1..p {
                for cand_c0 in 1..p {
                    let f = vec![mod_neg(cand_c0, p), mod_neg(cand_c1, p), 0, 1];
                    let xp = poly_pow_mod(&[0, 1], p as u128, &f, p);
                    let diff = poly_sub(&xp, &[0, 1], p);
                    if poly_gcd(&diff, &f, p) == vec![1] {
                        found = Some((cand_c0, cand_c1));
                        break 'outer;
                    }
                }
            }
            let (c0, c1) = found.expect("irreducible cubic over F_p must exist");
            (c0, c1, false, None)
        };
        let modulus = vec![mod_neg(c0, p), mod_neg(c1, p), 0, 1];

        let mut ctx = Self {
            p,
            c0,
            c1,
            is_binomial,
            zeta,
            modulus,
            frob_u: [0, 1, 0],
            frob_u2: [0, 0, 1],
            non_residue: [1, 0, 0],
        };
        ctx.frob_u = ctx.pow([0, 1, 0], p as u128);
        ctx.frob_u2 = ctx.mul(ctx.frob_u, ctx.frob_u);

        // Deterministic quadratic non-residue in F_{p^3} for Tonelli-Shanks.
        let p3 = (p as u128) * (p as u128) * (p as u128);
        let half = (p3 - 1) / 2;
        let mut nr = None;
        for a1 in 0..p {
            for a0 in 1..p {
                let cand = [a0, a1, 0];
                if ctx.pow(cand, half) == [p - 1, 0, 0] {
                    nr = Some(cand);
                    break;
                }
            }
            if nr.is_some() {
                break;
            }
        }
        ctx.non_residue = nr.expect("QNR in F_{p^3} must exist");
        ctx
    }

    #[inline]
    pub fn zero(&self) -> Fp3 {
        [0, 0, 0]
    }

    #[inline]
    pub fn one(&self) -> Fp3 {
        [1, 0, 0]
    }

    #[inline]
    pub fn from_fp(&self, x: u64) -> Fp3 {
        [x % self.p, 0, 0]
    }

    #[inline]
    pub fn is_in_fp(&self, a: Fp3) -> bool {
        a[1] == 0 && a[2] == 0
    }

    #[inline]
    pub fn add(&self, a: Fp3, b: Fp3) -> Fp3 {
        [
            mod_add(a[0], b[0], self.p),
            mod_add(a[1], b[1], self.p),
            mod_add(a[2], b[2], self.p),
        ]
    }

    #[inline]
    pub fn sub(&self, a: Fp3, b: Fp3) -> Fp3 {
        [
            mod_sub(a[0], b[0], self.p),
            mod_sub(a[1], b[1], self.p),
            mod_sub(a[2], b[2], self.p),
        ]
    }

    #[inline]
    pub fn neg(&self, a: Fp3) -> Fp3 {
        [
            mod_neg(a[0], self.p),
            mod_neg(a[1], self.p),
            mod_neg(a[2], self.p),
        ]
    }

    #[inline]
    pub fn mul_scalar(&self, a: Fp3, s: u64) -> Fp3 {
        [
            mod_mul(a[0], s, self.p),
            mod_mul(a[1], s, self.p),
            mod_mul(a[2], s, self.p),
        ]
    }

    /// Karatsuba multiplication in F_{p^3} = F_p[u]/(u^3 - c1*u - c0) with exact F_p-mul counting.
    #[inline]
    pub fn mul_counted(&self, a: Fp3, b: Fp3, fp_muls: &mut u64) -> Fp3 {
        let p = self.p;
        // 6 Karatsuba base multiplications:
        let v0 = mod_mul(a[0], b[0], p);
        let v1 = mod_mul(a[1], b[1], p);
        let v2 = mod_mul(a[2], b[2], p);
        let t01 = mod_mul(mod_add(a[0], a[1], p), mod_add(b[0], b[1], p), p);
        let t02 = mod_mul(mod_add(a[0], a[2], p), mod_add(b[0], b[2], p), p);
        let t12 = mod_mul(mod_add(a[1], a[2], p), mod_add(b[1], b[2], p), p);
        *fp_muls += 6;

        let d0 = v0;
        let d1 = mod_sub(mod_sub(t01, v0, p), v1, p);
        let d2 = mod_add(mod_sub(mod_sub(t02, v0, p), v2, p), v1, p);
        let d3 = mod_sub(mod_sub(t12, v1, p), v2, p);
        let d4 = v2;

        // Reduce u^3 = c1*u + c0 and u^4 = c1*u^2 + c0*u.
        if self.c1 == 0 {
            *fp_muls += 2;
            let r0 = mod_add(d0, mod_mul(d3, self.c0, p), p);
            let r1 = mod_add(d1, mod_mul(d4, self.c0, p), p);
            [r0, r1, d2]
        } else {
            *fp_muls += 4;
            let r0 = mod_add(d0, mod_mul(d3, self.c0, p), p);
            let r1 = mod_add(
                mod_add(d1, mod_mul(d3, self.c1, p), p),
                mod_mul(d4, self.c0, p),
                p,
            );
            let r2 = mod_add(d2, mod_mul(d4, self.c1, p), p);
            [r0, r1, r2]
        }
    }

    /// Schoolbook F_{p^3} multiplication (9 base muls) for unit-test cross-checking.
    pub fn mul_schoolbook(&self, a: Fp3, b: Fp3) -> Fp3 {
        let p = self.p;
        let mut d = [0u64; 5];
        for i in 0..3 {
            for j in 0..3 {
                d[i + j] = mod_add(d[i + j], mod_mul(a[i], b[j], p), p);
            }
        }
        let r0 = mod_add(d[0], mod_mul(d[3], self.c0, p), p);
        let r1 = mod_add(
            mod_add(d[1], mod_mul(d[3], self.c1, p), p),
            mod_mul(d[4], self.c0, p),
            p,
        );
        let r2 = mod_add(d[2], mod_mul(d[4], self.c1, p), p);
        [r0, r1, r2]
    }

    #[inline]
    pub fn mul(&self, a: Fp3, b: Fp3) -> Fp3 {
        let mut dummy = 0u64;
        self.mul_counted(a, b, &mut dummy)
    }

    pub fn inv_counted(&self, a: Fp3, fp_muls: &mut u64) -> Option<Fp3> {
        if a == [0, 0, 0] {
            return None;
        }
        let inv_poly = poly_inv_mod(&a, &self.modulus, self.p, fp_muls)?;
        let mut out = [0u64; 3];
        for (i, &c) in inv_poly.iter().enumerate() {
            out[i] = c;
        }
        Some(out)
    }

    pub fn inv(&self, a: Fp3) -> Option<Fp3> {
        let mut dummy = 0u64;
        self.inv_counted(a, &mut dummy)
    }

    pub fn pow(&self, mut base: Fp3, mut exp: u128) -> Fp3 {
        let mut res = self.one();
        while exp > 0 {
            if (exp & 1) == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    #[inline]
    pub fn frob(&self, a: Fp3) -> Fp3 {
        let t0 = [a[0], 0, 0];
        let t1 = self.mul_scalar(self.frob_u, a[1]);
        let t2 = self.mul_scalar(self.frob_u2, a[2]);
        self.add(self.add(t0, t1), t2)
    }

    pub fn sqrt(&self, a: Fp3) -> Option<Fp3> {
        if a == [0, 0, 0] {
            return Some([0, 0, 0]);
        }
        let p3 = (self.p as u128) * (self.p as u128) * (self.p as u128);
        if self.pow(a, (p3 - 1) / 2) != self.one() {
            return None;
        }
        if p3 % 4 == 3 {
            return Some(self.pow(a, (p3 + 1) / 4));
        }
        let mut q = p3 - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut m = s;
        let mut c = self.pow(self.non_residue, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != self.one() {
            let mut i = 1u32;
            let mut tmp = self.mul(t, t);
            while tmp != self.one() {
                tmp = self.mul(tmp, tmp);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

// ============================================================================
// 6. Exact F_{p^5} = F_p[w] / (w^5 - d1*w - d0) Arithmetic
// ============================================================================

pub type Fp5 = [u64; 5];

#[derive(Clone, Debug)]
pub struct Fp5Ctx {
    pub p: u64,
    pub d0: u64,
    pub d1: u64,
    pub is_binomial: bool,
    pub modulus: Vec<u64>,
    pub frob_pow: [Fp5; 5],
    pub non_residue: Fp5,
}

impl Fp5Ctx {
    pub fn new(p: u64) -> Self {
        assert!(p > 5 && is_prime_u64(p));
        let (d0, d1, is_binomial) = if (p - 1).is_multiple_of(5) {
            let mut d = 2u64;
            while mod_pow(d, (p - 1) / 5, p) == 1 {
                d += 1;
            }
            (d, 0u64, true)
        } else {
            // Rabin irreducibility test for degree 5: gcd(w^p - w, f) == 1 and gcd(w^(p^2) - w, f) == 1.
            let mut found = None;
            let p2 = (p as u128) * (p as u128);
            'outer: for cand_d1 in 1..p {
                for cand_d0 in 1..p {
                    let f = vec![mod_neg(cand_d0, p), mod_neg(cand_d1, p), 0, 0, 0, 1];
                    let xp = poly_pow_mod(&[0, 1], p as u128, &f, p);
                    let diff1 = poly_sub(&xp, &[0, 1], p);
                    if poly_gcd(&diff1, &f, p) != vec![1] {
                        continue;
                    }
                    let xp2 = poly_pow_mod(&[0, 1], p2, &f, p);
                    let diff2 = poly_sub(&xp2, &[0, 1], p);
                    if poly_gcd(&diff2, &f, p) == vec![1] {
                        found = Some((cand_d0, cand_d1));
                        break 'outer;
                    }
                }
            }
            let (d0, d1) = found.expect("irreducible quintic over F_p must exist");
            (d0, d1, false)
        };
        let modulus = vec![mod_neg(d0, p), mod_neg(d1, p), 0, 0, 0, 1];
        let mut ctx = Self {
            p,
            d0,
            d1,
            is_binomial,
            modulus,
            frob_pow: [[0; 5]; 5],
            non_residue: [1, 0, 0, 0, 0],
        };
        ctx.frob_pow[0] = [1, 0, 0, 0, 0];
        ctx.frob_pow[1] = ctx.pow([0, 1, 0, 0, 0], p as u128);
        for k in 2..5 {
            ctx.frob_pow[k] = ctx.mul(ctx.frob_pow[k - 1], ctx.frob_pow[1]);
        }

        let p2 = (p as u128) * (p as u128);
        let p5 = p2 * p2 * (p as u128);
        let half = (p5 - 1) / 2;
        let mut nr = None;
        for a1 in 0..p {
            for a0 in 1..p {
                let cand = [a0, a1, 0, 0, 0];
                if ctx.pow(cand, half) == [p - 1, 0, 0, 0, 0] {
                    nr = Some(cand);
                    break;
                }
            }
            if nr.is_some() {
                break;
            }
        }
        ctx.non_residue = nr.expect("QNR in F_{p^5} must exist");
        ctx
    }

    #[inline]
    pub fn zero(&self) -> Fp5 {
        [0; 5]
    }

    #[inline]
    pub fn one(&self) -> Fp5 {
        [1, 0, 0, 0, 0]
    }

    #[inline]
    pub fn from_fp(&self, x: u64) -> Fp5 {
        [x % self.p, 0, 0, 0, 0]
    }

    #[inline]
    pub fn is_in_fp(&self, a: Fp5) -> bool {
        a[1] == 0 && a[2] == 0 && a[3] == 0 && a[4] == 0
    }

    #[inline]
    pub fn add(&self, a: Fp5, b: Fp5) -> Fp5 {
        let mut out = [0u64; 5];
        for i in 0..5 {
            out[i] = mod_add(a[i], b[i], self.p);
        }
        out
    }

    #[inline]
    pub fn sub(&self, a: Fp5, b: Fp5) -> Fp5 {
        let mut out = [0u64; 5];
        for i in 0..5 {
            out[i] = mod_sub(a[i], b[i], self.p);
        }
        out
    }

    #[inline]
    pub fn neg(&self, a: Fp5) -> Fp5 {
        let mut out = [0u64; 5];
        for i in 0..5 {
            out[i] = mod_neg(a[i], self.p);
        }
        out
    }

    #[inline]
    pub fn mul_scalar(&self, a: Fp5, s: u64) -> Fp5 {
        let mut out = [0u64; 5];
        for i in 0..5 {
            out[i] = mod_mul(a[i], s, self.p);
        }
        out
    }

    pub fn mul(&self, a: Fp5, b: Fp5) -> Fp5 {
        let p = self.p;
        let mut d = [0u64; 9];
        for i in 0..5 {
            if a[i] == 0 {
                continue;
            }
            for j in 0..5 {
                if b[j] == 0 {
                    continue;
                }
                d[i + j] = mod_add(d[i + j], mod_mul(a[i], b[j], p), p);
            }
        }
        // Reduce w^(5+k) = d1 * w^(1+k) + d0 * w^k for k = 3, 2, 1, 0.
        for k in (0..4).rev() {
            let hi = d[5 + k];
            if hi != 0 {
                d[k] = mod_add(d[k], mod_mul(hi, self.d0, p), p);
                if self.d1 != 0 {
                    d[k + 1] = mod_add(d[k + 1], mod_mul(hi, self.d1, p), p);
                }
            }
        }
        [d[0], d[1], d[2], d[3], d[4]]
    }

    pub fn inv(&self, a: Fp5) -> Option<Fp5> {
        if a == [0; 5] {
            return None;
        }
        let mut dummy = 0u64;
        let inv_poly = poly_inv_mod(&a, &self.modulus, self.p, &mut dummy)?;
        let mut out = [0u64; 5];
        for (i, &c) in inv_poly.iter().enumerate() {
            out[i] = c;
        }
        Some(out)
    }

    pub fn pow(&self, mut base: Fp5, mut exp: u128) -> Fp5 {
        let mut res = self.one();
        while exp > 0 {
            if (exp & 1) == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    pub fn frob(&self, a: Fp5) -> Fp5 {
        let mut out = [a[0], 0, 0, 0, 0];
        for (k, &ak) in a.iter().enumerate().skip(1) {
            if ak != 0 {
                let term = self.mul_scalar(self.frob_pow[k], ak);
                out = self.add(out, term);
            }
        }
        out
    }

    pub fn sqrt(&self, a: Fp5) -> Option<Fp5> {
        if a == [0; 5] {
            return Some([0; 5]);
        }
        let p2 = (self.p as u128) * (self.p as u128);
        let p5 = p2 * p2 * (self.p as u128);
        if self.pow(a, (p5 - 1) / 2) != self.one() {
            return None;
        }
        if p5 % 4 == 3 {
            return Some(self.pow(a, (p5 + 1) / 4));
        }
        let mut q = p5 - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut m = s;
        let mut c = self.pow(self.non_residue, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != self.one() {
            let mut i = 1u32;
            let mut tmp = self.mul(t, t);
            while tmp != self.one() {
                tmp = self.mul(tmp, tmp);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

// ============================================================================
// 7. Short-Weierstrass Elliptic Curves over F_p, F_{p^3}, and F_{p^5}
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
    pub gen: PtFp,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp5 {
    Inf,
    Aff(Fp5, Fp5),
}

impl CurveFp {
    pub fn disc_nonzero(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let d = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        d != 0
    }

    pub fn is_on_fp(&self, pt: PtFp) -> bool {
        match pt {
            PtFp::Inf => true,
            PtFp::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg_fp(&self, pt: PtFp) -> PtFp {
        match pt {
            PtFp::Inf => PtFp::Inf,
            PtFp::Aff(x, y) => PtFp::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add_fp_counted(&self, p1: PtFp, p2: PtFp, fp_muls: &mut u64) -> PtFp {
        let p = self.p;
        match (p1, p2) {
            (PtFp::Inf, q) | (q, PtFp::Inf) => q,
            (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return PtFp::Inf;
                    }
                    let x1_sq = mod_mul(x1, x1, p);
                    let num = mod_add(mod_mul(3, x1_sq, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv(den, p).expect("nonzero 2*y");
                    let lam = mod_mul(num, inv, p);
                    let lam2 = mod_mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    // Exact F_p multiplications: x1^2, 3*x1^2, lam=num*inv, lam^2, lam*(x1-x3), plus inversion (counted as 1 inv-mul; we count 1 mul per mod_inv step or standard affine 3M+1S+1I=4M+1I; here count exact non-trivial field muls + 1 for inv).
                    *fp_muls += 6;
                    PtFp::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv(den, p).expect("nonzero dx");
                    let lam = mod_mul(num, inv, p);
                    let lam2 = mod_mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    *fp_muls += 4;
                    PtFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add_fp(&self, p1: PtFp, p2: PtFp) -> PtFp {
        let mut dummy = 0u64;
        self.add_fp_counted(p1, p2, &mut dummy)
    }

    pub fn mul_fp(&self, mut base: PtFp, mut k: u64) -> PtFp {
        let mut acc = PtFp::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_fp(acc, base);
            }
            base = self.add_fp(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn embed_fp3(&self, pt: PtFp, ctx: &Fp3Ctx) -> PtFp3 {
        match pt {
            PtFp::Inf => PtFp3::Inf,
            PtFp::Aff(x, y) => PtFp3::Aff(ctx.from_fp(x), ctx.from_fp(y)),
        }
    }

    pub fn embed_fp5(&self, pt: PtFp, ctx: &Fp5Ctx) -> PtFp5 {
        match pt {
            PtFp::Inf => PtFp5::Inf,
            PtFp::Aff(x, y) => PtFp5::Aff(ctx.from_fp(x), ctx.from_fp(y)),
        }
    }

    // ---- E(F_{p^3}) ----

    pub fn is_on_fp3(&self, pt: PtFp3, ctx: &Fp3Ctx) -> bool {
        match pt {
            PtFp3::Inf => true,
            PtFp3::Aff(x, y) => {
                let lhs = ctx.mul(y, y);
                let x2 = ctx.mul(x, x);
                let x3 = ctx.mul(x2, x);
                let ax = ctx.mul_scalar(x, self.a);
                let rhs = ctx.add(ctx.add(x3, ax), ctx.from_fp(self.b));
                lhs == rhs
            }
        }
    }

    pub fn neg_fp3(&self, pt: PtFp3, ctx: &Fp3Ctx) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(x, ctx.neg(y)),
        }
    }

    pub fn add_fp3_counted(&self, p1: PtFp3, p2: PtFp3, ctx: &Fp3Ctx, fp_muls: &mut u64) -> PtFp3 {
        match (p1, p2) {
            (PtFp3::Inf, q) | (q, PtFp3::Inf) => q,
            (PtFp3::Aff(x1, y1), PtFp3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if ctx.add(y1, y2) == ctx.zero() {
                        return PtFp3::Inf;
                    }
                    let x1_sq = ctx.mul_counted(x1, x1, fp_muls);
                    let three_x1_sq = ctx.add(ctx.add(x1_sq, x1_sq), x1_sq);
                    let num = ctx.add(three_x1_sq, ctx.from_fp(self.a));
                    let den = ctx.add(y1, y1);
                    let inv = ctx.inv_counted(den, fp_muls).expect("nonzero 2*y in Fp3");
                    let lam = ctx.mul_counted(num, inv, fp_muls);
                    let lam2 = ctx.mul_counted(lam, lam, fp_muls);
                    let x3 = ctx.sub(ctx.sub(lam2, x1), x2);
                    let y3 = ctx.sub(ctx.mul_counted(lam, ctx.sub(x1, x3), fp_muls), y1);
                    PtFp3::Aff(x3, y3)
                } else {
                    let num = ctx.sub(y2, y1);
                    let den = ctx.sub(x2, x1);
                    let inv = ctx.inv_counted(den, fp_muls).expect("nonzero dx in Fp3");
                    let lam = ctx.mul_counted(num, inv, fp_muls);
                    let lam2 = ctx.mul_counted(lam, lam, fp_muls);
                    let x3 = ctx.sub(ctx.sub(lam2, x1), x2);
                    let y3 = ctx.sub(ctx.mul_counted(lam, ctx.sub(x1, x3), fp_muls), y1);
                    PtFp3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add_fp3(&self, p1: PtFp3, p2: PtFp3, ctx: &Fp3Ctx) -> PtFp3 {
        let mut dummy = 0u64;
        self.add_fp3_counted(p1, p2, ctx, &mut dummy)
    }

    pub fn mul_fp3(&self, mut base: PtFp3, mut k: u128, ctx: &Fp3Ctx) -> PtFp3 {
        let mut acc = PtFp3::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_fp3(acc, base, ctx);
            }
            base = self.add_fp3(base, base, ctx);
            k >>= 1;
        }
        acc
    }

    pub fn frob_fp3(&self, pt: PtFp3, ctx: &Fp3Ctx) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(ctx.frob(x), ctx.frob(y)),
        }
    }

    pub fn tr3(&self, pt: PtFp3, ctx: &Fp3Ctx) -> PtFp3 {
        let p1 = self.frob_fp3(pt, ctx);
        let p2 = self.frob_fp3(p1, ctx);
        self.add_fp3(self.add_fp3(pt, p1, ctx), p2, ctx)
    }

    pub fn pi_g3(&self, pt: PtFp3, ctx: &Fp3Ctx) -> PtFp3 {
        let three_p = self.mul_fp3(pt, 3, ctx);
        let tr = self.tr3(pt, ctx);
        self.add_fp3(three_p, self.neg_fp3(tr, ctx), ctx)
    }

    pub fn eval_semaev_s3_fp3(&self, x1: Fp3, x2: Fp3, x3: Fp3, ctx: &Fp3Ctx) -> Fp3 {
        let a = ctx.from_fp(self.a);
        let b = ctx.from_fp(self.b);
        let two = ctx.from_fp(2);
        let four = ctx.from_fp(4);

        let dx = ctx.sub(x1, x2);
        let dx2 = ctx.mul(dx, dx);
        let x3_2 = ctx.mul(x3, x3);
        let term1 = ctx.mul(dx2, x3_2);

        let sum12 = ctx.add(x1, x2);
        let prod12 = ctx.mul(x1, x2);
        let inner = ctx.add(ctx.mul(sum12, ctx.add(prod12, a)), ctx.mul(two, b));
        let term2 = ctx.mul(ctx.mul(two, inner), x3);

        let diff_a = ctx.sub(prod12, a);
        let term3 = ctx.sub(ctx.mul(diff_a, diff_a), ctx.mul(ctx.mul(four, b), sum12));

        ctx.add(ctx.sub(term1, term2), term3)
    }

    // ---- E(F_{p^5}) ----

    pub fn is_on_fp5(&self, pt: PtFp5, ctx: &Fp5Ctx) -> bool {
        match pt {
            PtFp5::Inf => true,
            PtFp5::Aff(x, y) => {
                let lhs = ctx.mul(y, y);
                let x2 = ctx.mul(x, x);
                let x3 = ctx.mul(x2, x);
                let ax = ctx.mul_scalar(x, self.a);
                let rhs = ctx.add(ctx.add(x3, ax), ctx.from_fp(self.b));
                lhs == rhs
            }
        }
    }

    pub fn neg_fp5(&self, pt: PtFp5, ctx: &Fp5Ctx) -> PtFp5 {
        match pt {
            PtFp5::Inf => PtFp5::Inf,
            PtFp5::Aff(x, y) => PtFp5::Aff(x, ctx.neg(y)),
        }
    }

    pub fn add_fp5(&self, p1: PtFp5, p2: PtFp5, ctx: &Fp5Ctx) -> PtFp5 {
        match (p1, p2) {
            (PtFp5::Inf, q) | (q, PtFp5::Inf) => q,
            (PtFp5::Aff(x1, y1), PtFp5::Aff(x2, y2)) => {
                if x1 == x2 {
                    if ctx.add(y1, y2) == ctx.zero() {
                        return PtFp5::Inf;
                    }
                    let x1_sq = ctx.mul(x1, x1);
                    let num = ctx.add(ctx.add(ctx.add(x1_sq, x1_sq), x1_sq), ctx.from_fp(self.a));
                    let den = ctx.add(y1, y1);
                    let inv = ctx.inv(den).expect("nonzero 2*y in Fp5");
                    let lam = ctx.mul(num, inv);
                    let lam2 = ctx.mul(lam, lam);
                    let x3 = ctx.sub(ctx.sub(lam2, x1), x2);
                    let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x1, x3)), y1);
                    PtFp5::Aff(x3, y3)
                } else {
                    let num = ctx.sub(y2, y1);
                    let den = ctx.sub(x2, x1);
                    let inv = ctx.inv(den).expect("nonzero dx in Fp5");
                    let lam = ctx.mul(num, inv);
                    let lam2 = ctx.mul(lam, lam);
                    let x3 = ctx.sub(ctx.sub(lam2, x1), x2);
                    let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x1, x3)), y1);
                    PtFp5::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_fp5(&self, mut base: PtFp5, mut k: u128, ctx: &Fp5Ctx) -> PtFp5 {
        let mut acc = PtFp5::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_fp5(acc, base, ctx);
            }
            base = self.add_fp5(base, base, ctx);
            k >>= 1;
        }
        acc
    }

    pub fn frob_fp5(&self, pt: PtFp5, ctx: &Fp5Ctx) -> PtFp5 {
        match pt {
            PtFp5::Inf => PtFp5::Inf,
            PtFp5::Aff(x, y) => PtFp5::Aff(ctx.frob(x), ctx.frob(y)),
        }
    }

    pub fn tr5(&self, pt: PtFp5, ctx: &Fp5Ctx) -> PtFp5 {
        let p1 = self.frob_fp5(pt, ctx);
        let p2 = self.frob_fp5(p1, ctx);
        let p3 = self.frob_fp5(p2, ctx);
        let p4 = self.frob_fp5(p3, ctx);
        let s1 = self.add_fp5(pt, p1, ctx);
        let s2 = self.add_fp5(p2, p3, ctx);
        self.add_fp5(self.add_fp5(s1, s2, ctx), p4, ctx)
    }

    pub fn pi_g5(&self, pt: PtFp5, ctx: &Fp5Ctx) -> PtFp5 {
        let five_p = self.mul_fp5(pt, 5, ctx);
        let tr = self.tr5(pt, ctx);
        self.add_fp5(five_p, self.neg_fp5(tr, ctx), ctx)
    }

    pub fn sample_point_fp3(&self, ctx: &Fp3Ctx, rng: &mut SplitMix64) -> PtFp3 {
        loop {
            let x = [
                rng.gen_range(self.p),
                rng.gen_range(self.p),
                rng.gen_range(self.p),
            ];
            let x2 = ctx.mul(x, x);
            let rhs = ctx.add(
                ctx.add(ctx.mul(x2, x), ctx.mul_scalar(x, self.a)),
                ctx.from_fp(self.b),
            );
            if let Some(y) = ctx.sqrt(rhs) {
                let y = if (rng.next_u64() & 1) == 1 {
                    ctx.neg(y)
                } else {
                    y
                };
                return PtFp3::Aff(x, y);
            }
        }
    }

    pub fn sample_point_fp5(&self, ctx: &Fp5Ctx, rng: &mut SplitMix64) -> PtFp5 {
        loop {
            let x = [
                rng.gen_range(self.p),
                rng.gen_range(self.p),
                rng.gen_range(self.p),
                rng.gen_range(self.p),
                rng.gen_range(self.p),
            ];
            let x2 = ctx.mul(x, x);
            let rhs = ctx.add(
                ctx.add(ctx.mul(x2, x), ctx.mul_scalar(x, self.a)),
                ctx.from_fp(self.b),
            );
            if let Some(y) = ctx.sqrt(rhs) {
                let y = if (rng.next_u64() & 1) == 1 {
                    ctx.neg(y)
                } else {
                    y
                };
                return PtFp5::Aff(x, y);
            }
        }
    }
}

// ============================================================================
// 8. Exact Point Counting & Deterministic Prime-Order Curve Generation
// ============================================================================

/// Exact `#E(F_p)` via direct Legendre sum for small `p <= 2^15`, or BSGS on Hasse interval.
pub fn count_curve_order(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> u64 {
    if p <= 32768 {
        let mut cnt = 1u64;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            if rhs == 0 {
                cnt += 1;
            } else if mod_pow(rhs, (p - 1) / 2, p) == 1 {
                cnt += 2;
            }
        }
        return cnt;
    }

    // Mestre-style BSGS on E and twist E^d across the Hasse interval.
    let tmp = CurveFp {
        p,
        a,
        b,
        order: 0,
        trace: 0,
        gen: PtFp::Inf,
    };
    let bound = (2.0 * (p as f64).sqrt()).ceil() as i64 + 2;
    let m = (((2 * bound) as f64).sqrt().ceil() as u64).max(4);
    let mut candidates: Vec<u64> = Vec::new();
    for _ in 0..8 {
        // Sample random point on E(F_p)
        let pt = loop {
            let x = rng.gen_range(p);
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            if let Some(y) = tonelli_shanks_fp(rhs, p) {
                if y != 0 {
                    break PtFp::Aff(x, y);
                }
            }
        };
        let mut baby: HashMap<PtFp, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = PtFp::Inf;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = tmp.add_fp(cur, pt);
        }
        let step = cur; // [m]P
        let lo = (p as i64 + 1 - bound).max(1) as u64;
        let hi = (p as i64 + 1 + bound) as u64;
        let mut found = Vec::new();
        let mut cur_g = tmp.mul_fp(pt, lo);
        let mut base = lo;
        while base <= hi + m {
            let neg_g = tmp.neg_fp(cur_g);
            if let Some(&j) = baby.get(&neg_g) {
                let ord_cand = base + j;
                if ord_cand >= lo && ord_cand <= hi {
                    found.push(ord_cand);
                }
            }
            cur_g = tmp.add_fp(cur_g, step);
            base += m;
        }
        if candidates.is_empty() {
            candidates = found;
        } else {
            candidates.retain(|c| found.contains(c));
        }
        if candidates.len() == 1 {
            return candidates[0];
        }
    }
    // Fallback exact Legendre count if multiple candidates survive (very rare).
    let mut cnt = 1u64;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
        if rhs == 0 {
            cnt += 1;
        } else if mod_pow(rhs, (p - 1) / 2, p) == 1 {
            cnt += 2;
        }
    }
    cnt
}

pub fn generate_prime_curve(
    bits: u32,
    require_p_mod_15_eq_1: bool,
    rng: &mut SplitMix64,
    used_primes: &mut Vec<u64>,
) -> CurveFp {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    loop {
        let cand = lo + rng.gen_range(span);
        let p = cand | 1;
        if p <= 7 || p > hi || !is_prime_u64(p) {
            continue;
        }
        if require_p_mod_15_eq_1 && p % 15 != 1 {
            continue;
        }
        if used_primes.contains(&p) {
            continue;
        }
        for _ in 0..24 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !CurveFp::disc_nonzero(p, a, b) {
                continue;
            }
            let n = count_curve_order(p, a, b, rng);
            if n <= 5 || !is_prime_u64(n) || n == p {
                continue;
            }
            let trace = (p as i64) + 1 - (n as i64);
            // Find generator on E(F_p)
            let mut gen = PtFp::Inf;
            for x in 0..p {
                let x2 = mod_mul(x, x, p);
                let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
                if let Some(y) = tonelli_shanks_fp(rhs, p) {
                    if y != 0 {
                        gen = PtFp::Aff(x, y);
                        break;
                    }
                }
            }
            let curve = CurveFp {
                p,
                a,
                b,
                order: n,
                trace,
                gen,
            };
            if curve.mul_fp(gen, n) == PtFp::Inf && gen != PtFp::Inf {
                used_primes.push(p);
                return curve;
            }
        }
    }
}

pub fn generate_g3_prime_subgroup_curve(
    bits: u32,
    min_ratio: f64,
    rng: &mut SplitMix64,
    used_primes: &mut Vec<u64>,
) -> (CurveFp, u64, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    loop {
        let p = (lo + rng.gen_range(span)) | 1;
        if p <= 11 || p > hi || !is_prime_u64(p) || used_primes.contains(&p) {
            continue;
        }
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !CurveFp::disc_nonzero(p, a, b) {
                continue;
            }
            let n = count_curve_order(p, a, b, rng);
            if n <= 5 || !is_prime_u64(n) || n == p {
                continue;
            }
            let trace = (p as i64) + 1 - (n as i64);
            let g3 = ord_g3(p, trace) as u64;
            if gcd_u64(n, g3) != 1 {
                continue;
            }
            let r3 = largest_prime_factor_u64(g3);
            if (r3 as f64) < min_ratio * (g3 as f64) || r3 < 1000 {
                continue;
            }
            // Find generator on E(F_p)
            let mut gen = PtFp::Inf;
            for x in 0..p {
                let x2 = mod_mul(x, x, p);
                let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
                if let Some(y) = tonelli_shanks_fp(rhs, p) {
                    if y != 0 {
                        gen = PtFp::Aff(x, y);
                        break;
                    }
                }
            }
            let curve = CurveFp {
                p,
                a,
                b,
                order: n,
                trace,
                gen,
            };
            if curve.mul_fp(gen, n) == PtFp::Inf {
                used_primes.push(p);
                return (curve, g3, r3);
            }
        }
    }
}

// ============================================================================
// 9. W = 16 Brent-Cycle Pollard Rho (Native E(F_p), Embedded E(F_{p^3}), G_3(E))
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub k_true: u64,
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub fp_muls: u64,
    pub wall_ms: f64,
    pub restarts: u64,
}

#[inline]
fn partition_fp(pt: PtFp, width: usize) -> usize {
    match pt {
        PtFp::Inf => 0,
        PtFp::Aff(x, _) => (x as usize) % width,
    }
}

#[inline]
fn partition_fp3_embedded(pt: PtFp3, width: usize) -> usize {
    match pt {
        PtFp3::Inf => 0,
        PtFp3::Aff(x, _) => (x[0] as usize) % width,
    }
}

#[inline]
fn partition_g3(pt: PtFp3, width: usize) -> usize {
    match pt {
        PtFp3::Inf => 0,
        PtFp3::Aff(x, _) => {
            let h = x[0]
                .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                .wrapping_add(x[1].wrapping_mul(0xbf58_476d_1ce4_e5b9))
                .wrapping_add(x[2].wrapping_mul(0x94d0_49bb_1331_11eb));
            ((h >> 32) as usize) % width
        }
    }
}

pub fn pollard_rho_w16_fp(
    curve: &CurveFp,
    target_k: u64,
    width: usize,
    walk_seed: u64,
) -> RhoResult {
    let n = curve.order;
    let g = curve.gen;
    let q = curve.mul_fp(g, target_k);
    let t0 = Instant::now();
    let mut group_ops = 0u64;
    let mut fp_muls = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut rng = SplitMix64::new(walk_seed.wrapping_add(restarts.wrapping_mul(0x517c_c1b7)));
        let mut step_a = vec![0u64; width];
        let mut step_b = vec![0u64; width];
        let mut step_p = vec![PtFp::Inf; width];
        for j in 0..width {
            let aj = 1 + rng.gen_range(n - 1);
            let bj = 1 + rng.gen_range(n - 1);
            step_a[j] = aj;
            step_b[j] = bj;
            step_p[j] = curve.add_fp(curve.mul_fp(g, aj), curve.mul_fp(q, bj));
        }

        let mut x_a = 1 + rng.gen_range(n - 1);
        let mut x_b = 1 + rng.gen_range(n - 1);
        let mut x_p = curve.add_fp(curve.mul_fp(g, x_a), curve.mul_fp(q, x_b));

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort_p = x_p;
        let mut tort_a = x_a;
        let mut tort_b = x_b;

        let step_once = |pt: PtFp, a: u64, b: u64, ops: &mut u64, fm: &mut u64| {
            let idx = partition_fp(pt, width);
            let np = curve.add_fp_counted(pt, step_p[idx], fm);
            *ops += 1;
            let na = mod_add(a, step_a[idx], n);
            let nb = mod_add(b, step_b[idx], n);
            (np, na, nb)
        };

        let (nx, na, nb) = step_once(x_p, x_a, x_b, &mut group_ops, &mut fp_muls);
        x_p = nx;
        x_a = na;
        x_b = nb;

        while x_p != tort_p {
            if power == lam {
                tort_p = x_p;
                tort_a = x_a;
                tort_b = x_b;
                power <<= 1;
                lam = 0;
            }
            let (nx, na, nb) = step_once(x_p, x_a, x_b, &mut group_ops, &mut fp_muls);
            x_p = nx;
            x_a = na;
            x_b = nb;
            lam += 1;
        }

        let da = mod_sub(tort_a, x_a, n);
        let db = mod_sub(x_b, tort_b, n);
        if let Some(inv_db) = mod_inv(db, n) {
            let k_rec = mod_mul(da, inv_db, n);
            let verified = curve.mul_fp(g, k_rec) == q;
            return RhoResult {
                k_true: target_k,
                k_rec,
                verified,
                group_ops,
                fp_muls,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                restarts,
            };
        }
        restarts += 1;
    }
}

pub fn pollard_rho_w16_fp3_embedded(
    curve: &CurveFp,
    ctx3: &Fp3Ctx,
    target_k: u64,
    width: usize,
    walk_seed: u64,
) -> RhoResult {
    let n = curve.order;
    let g = curve.embed_fp3(curve.gen, ctx3);
    let q = curve.mul_fp3(g, target_k as u128, ctx3);
    let t0 = Instant::now();
    let mut group_ops = 0u64;
    let mut fp_muls = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut rng = SplitMix64::new(walk_seed.wrapping_add(restarts.wrapping_mul(0x517c_c1b7)));
        let mut step_a = vec![0u64; width];
        let mut step_b = vec![0u64; width];
        let mut step_p = vec![PtFp3::Inf; width];
        for j in 0..width {
            let aj = 1 + rng.gen_range(n - 1);
            let bj = 1 + rng.gen_range(n - 1);
            step_a[j] = aj;
            step_b[j] = bj;
            step_p[j] = curve.add_fp3(
                curve.mul_fp3(g, aj as u128, ctx3),
                curve.mul_fp3(q, bj as u128, ctx3),
                ctx3,
            );
        }

        let mut x_a = 1 + rng.gen_range(n - 1);
        let mut x_b = 1 + rng.gen_range(n - 1);
        let mut x_p = curve.add_fp3(
            curve.mul_fp3(g, x_a as u128, ctx3),
            curve.mul_fp3(q, x_b as u128, ctx3),
            ctx3,
        );

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort_p = x_p;
        let mut tort_a = x_a;
        let mut tort_b = x_b;

        let step_once = |pt: PtFp3, a: u64, b: u64, ops: &mut u64, fm: &mut u64| {
            let idx = partition_fp3_embedded(pt, width);
            let np = curve.add_fp3_counted(pt, step_p[idx], ctx3, fm);
            *ops += 1;
            let na = mod_add(a, step_a[idx], n);
            let nb = mod_add(b, step_b[idx], n);
            (np, na, nb)
        };

        let (nx, na, nb) = step_once(x_p, x_a, x_b, &mut group_ops, &mut fp_muls);
        x_p = nx;
        x_a = na;
        x_b = nb;

        while x_p != tort_p {
            if power == lam {
                tort_p = x_p;
                tort_a = x_a;
                tort_b = x_b;
                power <<= 1;
                lam = 0;
            }
            let (nx, na, nb) = step_once(x_p, x_a, x_b, &mut group_ops, &mut fp_muls);
            x_p = nx;
            x_a = na;
            x_b = nb;
            lam += 1;
        }

        let da = mod_sub(tort_a, x_a, n);
        let db = mod_sub(x_b, tort_b, n);
        if let Some(inv_db) = mod_inv(db, n) {
            let k_rec = mod_mul(da, inv_db, n);
            let verified = curve.mul_fp3(g, k_rec as u128, ctx3) == q;
            return RhoResult {
                k_true: target_k,
                k_rec,
                verified,
                group_ops,
                fp_muls,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                restarts,
            };
        }
        restarts += 1;
    }
}

pub fn pollard_rho_w16_g3(
    curve: &CurveFp,
    ctx3: &Fp3Ctx,
    gen_g3: PtFp3,
    r3: u64,
    target_k: u64,
    width: usize,
    walk_seed: u64,
) -> RhoResult {
    let q = curve.mul_fp3(gen_g3, target_k as u128, ctx3);
    assert_eq!(curve.tr3(gen_g3, ctx3), PtFp3::Inf);
    assert_eq!(curve.tr3(q, ctx3), PtFp3::Inf);
    let t0 = Instant::now();
    let mut group_ops = 0u64;
    let mut fp_muls = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut rng = SplitMix64::new(walk_seed.wrapping_add(restarts.wrapping_mul(0x517c_c1b7)));
        let mut step_a = vec![0u64; width];
        let mut step_b = vec![0u64; width];
        let mut step_p = vec![PtFp3::Inf; width];
        for j in 0..width {
            let aj = 1 + rng.gen_range(r3 - 1);
            let bj = 1 + rng.gen_range(r3 - 1);
            step_a[j] = aj;
            step_b[j] = bj;
            step_p[j] = curve.add_fp3(
                curve.mul_fp3(gen_g3, aj as u128, ctx3),
                curve.mul_fp3(q, bj as u128, ctx3),
                ctx3,
            );
        }

        let mut x_a = 1 + rng.gen_range(r3 - 1);
        let mut x_b = 1 + rng.gen_range(r3 - 1);
        let mut x_p = curve.add_fp3(
            curve.mul_fp3(gen_g3, x_a as u128, ctx3),
            curve.mul_fp3(q, x_b as u128, ctx3),
            ctx3,
        );

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort_p = x_p;
        let mut tort_a = x_a;
        let mut tort_b = x_b;

        let step_once = |pt: PtFp3, a: u64, b: u64, ops: &mut u64, fm: &mut u64| {
            let idx = partition_g3(pt, width);
            let np = curve.add_fp3_counted(pt, step_p[idx], ctx3, fm);
            *ops += 1;
            let na = mod_add(a, step_a[idx], r3);
            let nb = mod_add(b, step_b[idx], r3);
            (np, na, nb)
        };

        let (nx, na, nb) = step_once(x_p, x_a, x_b, &mut group_ops, &mut fp_muls);
        x_p = nx;
        x_a = na;
        x_b = nb;

        while x_p != tort_p {
            if power == lam {
                tort_p = x_p;
                tort_a = x_a;
                tort_b = x_b;
                power <<= 1;
                lam = 0;
            }
            let (nx, na, nb) = step_once(x_p, x_a, x_b, &mut group_ops, &mut fp_muls);
            x_p = nx;
            x_a = na;
            x_b = nb;
            lam += 1;
        }

        let da = mod_sub(tort_a, x_a, r3);
        let db = mod_sub(x_b, tort_b, r3);
        if let Some(inv_db) = mod_inv(db, r3) {
            let k_rec = mod_mul(da, inv_db, r3);
            let verified = curve.mul_fp3(gen_g3, k_rec as u128, ctx3) == q
                && curve.tr3(q, ctx3) == PtFp3::Inf;
            return RhoResult {
                k_true: target_k,
                k_rec,
                verified,
                group_ops,
                fp_muls,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                restarts,
            };
        }
        restarts += 1;
    }
}

// ============================================================================
// 10. OLS Linear Regression Utility
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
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
        15..=17 => 2.120,
        18..=22 => 2.086,
        23..=30 => 2.048,
        _ => 1.980,
    }
}

pub fn fit_ols(xs: &[f64], ys: &[f64]) -> OlsFit {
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
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / (df as f64) / sxx).sqrt();
    let half = t_crit_95(df) * se_slope;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - half,
        ci95_high: slope + half,
        n,
    }
}

// ============================================================================
// 11. Panel 1, Panel 2, and Panel 3 Experiment Engines
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1CurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub ord_e1: u64,
    pub trace: i64,
    pub ord_g3: u128,
    pub ord_e3: u128,
    pub ord_g5: u128,
    pub ord_e5: u128,
    pub order_id_g3_ok: bool,
    pub order_id_g5_ok: bool,
    pub fp3_tested: usize,
    pub fp3_tr_in_fp_ok: usize,
    pub fp3_proj_tr_zero_ok: usize,
    pub fp3_proj_ord_annih_ok: usize,
    pub fp5_tested: usize,
    pub fp5_tr_in_fp_ok: usize,
    pub fp5_proj_tr_zero_ok: usize,
    pub fp5_proj_ord_annih_ok: usize,
    pub g3_fb_signed_size: usize,
    pub g3_fb_ratio_to_p: f64,
    pub g3_fb_tr_zero_ok: usize,
    pub g3_s3_relations_verified: usize,
    pub g5_rho_log2_cost: f64,
    pub g5_gaudry_log2_cost: f64,
    pub g5_gttd_log2_cost: f64,
    pub fp_rho_log2_cost: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub ord_e1: u64,
    pub trace: i64,
    pub fp3_binomial: bool,
    pub fp5_binomial: bool,
    pub ord_g3: u128,
    pub ord_g5: u128,
    pub g3_cyclotomic_mod_ok: bool,
    pub g5_cyclotomic_mod_ok: bool,
    pub gcd_n_g3: u128,
    pub gcd_n_g5: u128,
    pub fp3_base_tested: usize,
    pub fp3_frob_fixed_ok: usize,
    pub fp3_tr_eq_3p_ok: usize,
    pub fp3_proj_zero_ok: usize,
    pub fp5_base_tested: usize,
    pub fp5_frob_fixed_ok: usize,
    pub fp5_tr_eq_5p_ok: usize,
    pub fp5_proj_zero_ok: usize,
    pub mixing_trials: usize,
    pub mixing_tr_recovery_ok: usize,
    pub mixing_pure_g3_induced_fp_rels: usize,
    pub mixing_full_decoupled_ok: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3FpRow {
    pub bits: u32,
    pub p: u64,
    pub ord_e1: u64,
    pub targets: usize,
    pub native_verified: usize,
    pub fp3_verified: usize,
    pub native_mean_ops: f64,
    pub fp3_mean_ops: f64,
    pub ops_parity_ratio: f64,
    pub native_mean_fmuls: f64,
    pub fp3_mean_fmuls: f64,
    pub fmul_overhead_ratio: f64,
    pub native_mean_ms: f64,
    pub fp3_mean_ms: f64,
    pub wall_overhead_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3G3Row {
    pub bits: u32,
    pub p: u64,
    pub ord_e1: u64,
    pub ord_g3: u64,
    pub r3_prime: u64,
    pub targets: usize,
    pub verified: usize,
    pub mean_ops: f64,
    pub mean_fmuls: f64,
    pub mean_ms: f64,
}

pub fn build_g3_diem_scholten_fb(
    curve: &CurveFp,
    ctx3: &Fp3Ctx,
    max_orbits: Option<usize>,
) -> (Vec<PtFp3>, usize, usize) {
    assert!(ctx3.is_binomial, "psi_3 closed form requires binomial u^3 - c");
    let p = curve.p;
    let c = ctx3.c0;
    let a = curve.a;
    let b = curve.b;
    let a2 = mod_mul(a, a, p);

    let mut fb_pos: Vec<PtFp3> = Vec::new();
    let mut tr_ok = 0usize;
    let mut total_signed = 0usize;

    for a0 in 1..p {
        let a0_2 = mod_mul(a0, a0, p);
        let a0_4 = mod_mul(a0_2, a0_2, p);
        // psi_3(a0) = 3*a0^4 + 6*a*a0^2 + 12*b*a0 - a^2
        let t1 = mod_mul(3, a0_4, p);
        let t2 = mod_mul(mod_mul(6, a, p), a0_2, p);
        let t3 = mod_mul(mod_mul(12, b, p), a0, p);
        let psi3 = mod_sub(mod_add(mod_add(t1, t2, p), t3, p), a2, p);
        let denom = mod_mul(mod_mul(12, c, p), a0, p);
        if denom == 0 {
            continue;
        }
        let rhs = mod_mul(mod_neg(psi3, p), mod_inv(denom, p).unwrap(), p);
        if rhs == 0 {
            continue;
        }
        let roots = cube_roots_fp(rhs, p);
        if roots.is_empty() {
            continue;
        }
        // Check y^2 = x^3 + a*x + b for one root first; if square, all 3 Frobenius conjugates are squares.
        let x0 = [a0, roots[0], 0];
        let x0_2 = ctx3.mul(x0, x0);
        let y2_0 = ctx3.add(
            ctx3.add(ctx3.mul(x0_2, x0), ctx3.mul_scalar(x0, a)),
            ctx3.from_fp(b),
        );
        if let Some(y0) = ctx3.sqrt(y2_0) {
            let p0 = PtFp3::Aff(x0, y0);
            let p1 = curve.frob_fp3(p0, ctx3);
            let p2 = curve.frob_fp3(p1, ctx3);
            for pt in [p0, p1, p2] {
                if curve.tr3(pt, ctx3) == PtFp3::Inf {
                    tr_ok += 1;
                    total_signed += 2; // +-pt
                    if max_orbits.is_none_or(|cap| fb_pos.len() < cap) {
                        fb_pos.push(pt);
                    }
                }
            }
        }
    }
    (fb_pos, total_signed, tr_ok)
}

pub fn run_panel1(cfg: &SeedsConfig) -> Vec<Panel1CurveRow> {
    let mut rng_curve = cfg.stream("panel1_curve_gen");
    let mut rng_fp3 = cfg.stream("panel1_fp3_points");
    let mut rng_fp5 = cfg.stream("panel1_fp5_points");
    let mut used = Vec::new();
    let mut rows = Vec::with_capacity(cfg.panel1_curve_bits.len());

    for &bits in &cfg.panel1_curve_bits {
        let curve = generate_prime_curve(bits, true, &mut rng_curve, &mut used);
        let ctx3 = Fp3Ctx::new(curve.p);
        let ctx5 = Fp5Ctx::new(curve.p);

        let g3 = ord_g3(curve.p, curve.trace);
        let e3 = ord_e3(curve.p, curve.trace);
        let g5 = ord_g5(curve.p, curve.trace);
        let e5 = ord_e5(curve.p, curve.trace);

        let order_id_g3_ok = e3 == (curve.order as u128) * g3;
        let order_id_g5_ok = e5 == (curve.order as u128) * g5;

        // 1. Test E(F_{p^3}) trace & projection onto G_3(E)
        let mut fp3_tr_in_fp_ok = 0usize;
        let mut fp3_proj_tr_zero_ok = 0usize;
        let mut fp3_proj_ord_annih_ok = 0usize;
        for _ in 0..cfg.panel1_fp3_points {
            let pt = curve.sample_point_fp3(&ctx3, &mut rng_fp3);
            let tr = curve.tr3(pt, &ctx3);
            let tr_in_fp = match tr {
                PtFp3::Inf => true,
                PtFp3::Aff(x, y) => ctx3.is_in_fp(x) && ctx3.is_in_fp(y),
            };
            if tr_in_fp && curve.mul_fp3(tr, curve.order as u128, &ctx3) == PtFp3::Inf {
                fp3_tr_in_fp_ok += 1;
            }
            let q = curve.pi_g3(pt, &ctx3);
            if curve.tr3(q, &ctx3) == PtFp3::Inf {
                fp3_proj_tr_zero_ok += 1;
            }
            if curve.mul_fp3(q, g3, &ctx3) == PtFp3::Inf {
                fp3_proj_ord_annih_ok += 1;
            }
        }

        // 2. Test E(F_{p^5}) trace & projection onto G_5(E)
        let mut fp5_tr_in_fp_ok = 0usize;
        let mut fp5_proj_tr_zero_ok = 0usize;
        let mut fp5_proj_ord_annih_ok = 0usize;
        for _ in 0..cfg.panel1_fp5_points {
            let pt = curve.sample_point_fp5(&ctx5, &mut rng_fp5);
            let tr = curve.tr5(pt, &ctx5);
            let tr_in_fp = match tr {
                PtFp5::Inf => true,
                PtFp5::Aff(x, y) => ctx5.is_in_fp(x) && ctx5.is_in_fp(y),
            };
            if tr_in_fp && curve.mul_fp5(tr, curve.order as u128, &ctx5) == PtFp5::Inf {
                fp5_tr_in_fp_ok += 1;
            }
            let q = curve.pi_g5(pt, &ctx5);
            if curve.tr5(q, &ctx5) == PtFp5::Inf {
                fp5_proj_tr_zero_ok += 1;
            }
            if curve.mul_fp5(q, g5, &ctx5) == PtFp5::Inf {
                fp5_proj_ord_annih_ok += 1;
            }
        }

        // 3. Exact Diem-Scholten G_3(E) linear factor base (a_2 == 0) & verified S_3 relations
        let (fb, total_signed, fb_tr_ok) = build_g3_diem_scholten_fb(
            &curve,
            &ctx3,
            Some(cfg.panel1_g3_s3_inner_cap.max(cfg.panel1_g3_s3_outer_cap)),
        );
        let mut s3_rels_verified = 0usize;
        let outer = fb.len().min(cfg.panel1_g3_s3_outer_cap);
        let inner = fb.len().min(cfg.panel1_g3_s3_inner_cap);
        for i in 0..outer {
            let p1 = fb[i];
            let x1 = match p1 {
                PtFp3::Aff(x, _) => x,
                PtFp3::Inf => continue,
            };
            for &p2 in fb.iter().take(inner).skip(i + 1) {
                let x2 = match p2 {
                    PtFp3::Aff(x, _) => x,
                    PtFp3::Inf => continue,
                };
                if x1[0] == x2[0] {
                    continue; // skip same Frobenius orbit
                }
                let sum = curve.add_fp3(p1, p2, &ctx3);
                if let PtFp3::Aff(x3, _) = sum {
                    if x3[2] == 0 && x3[1] != 0 && x3[0] != x1[0] && x3[0] != x2[0] {
                        let p3 = curve.neg_fp3(sum, &ctx3);
                        let sum_all = curve.add_fp3(curve.add_fp3(p1, p2, &ctx3), p3, &ctx3);
                        let tr3_ok = curve.tr3(p3, &ctx3) == PtFp3::Inf;
                        let s3_val = curve.eval_semaev_s3_fp3(x1, x2, x3, &ctx3);
                        if sum_all == PtFp3::Inf && tr3_ok && s3_val == ctx3.zero() {
                            s3_rels_verified += 1;
                        }
                    }
                }
            }
        }

        // 4. Exact G_5(E) Weil-restriction exponent audit (d = 4):
        //    G_5 Pollard rho: sqrt(#G_5) ~ p^2 (exponent 2.00)
        //    Plain Gaudry (2009): #G_5^(2/(d+1)) ~ p^(8/5) (exponent 1.60)
        //    GTTD / Diem-Scholten (double large prime): p^(2 - 2/d) = p^(3/2) (exponent 1.50)
        //    Native E(F_p) Pollard rho: sqrt(#E(F_p)) ~ p^(1/2) (exponent 0.50)
        let log2_p = (curve.p as f64).log2();
        let g5_rho_log2 = 0.5 * (g5 as f64).log2();
        let g5_gaudry_log2 = (8.0 / 5.0) * log2_p;
        let g5_gttd_log2 = 1.5 * log2_p;
        let fp_rho_log2 = 0.5 * (curve.order as f64).log2();

        rows.push(Panel1CurveRow {
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            ord_e1: curve.order,
            trace: curve.trace,
            ord_g3: g3,
            ord_e3: e3,
            ord_g5: g5,
            ord_e5: e5,
            order_id_g3_ok,
            order_id_g5_ok,
            fp3_tested: cfg.panel1_fp3_points,
            fp3_tr_in_fp_ok,
            fp3_proj_tr_zero_ok,
            fp3_proj_ord_annih_ok,
            fp5_tested: cfg.panel1_fp5_points,
            fp5_tr_in_fp_ok,
            fp5_proj_tr_zero_ok,
            fp5_proj_ord_annih_ok,
            g3_fb_signed_size: total_signed,
            g3_fb_ratio_to_p: (total_signed as f64) / (curve.p as f64),
            g3_fb_tr_zero_ok: fb_tr_ok * 2,
            g3_s3_relations_verified: s3_rels_verified,
            g5_rho_log2_cost: g5_rho_log2,
            g5_gaudry_log2_cost: g5_gaudry_log2,
            g5_gttd_log2_cost: g5_gttd_log2,
            fp_rho_log2_cost: fp_rho_log2,
        });
    }
    rows
}

pub fn run_panel2(cfg: &SeedsConfig) -> Vec<Panel2CurveRow> {
    let mut rng_curve = cfg.stream("panel2_cold_curves");
    let mut rng_p3 = cfg.stream("panel2_fp3_proj");
    let mut rng_p5 = cfg.stream("panel2_fp5_proj");
    let mut rng_mix = cfg.stream("panel2_mixing_null");
    let mut used = Vec::new();
    let mut rows = Vec::with_capacity(cfg.panel2_cold_curve_bits.len());

    for &bits in &cfg.panel2_cold_curve_bits {
        let curve = generate_prime_curve(bits, false, &mut rng_curve, &mut used);
        let ctx3 = Fp3Ctx::new(curve.p);
        let ctx5 = Fp5Ctx::new(curve.p);

        let n = curve.order;
        let g3 = ord_g3(curve.p, curve.trace);
        let g5 = ord_g5(curve.p, curve.trace);

        let expected_g3_mod = mod_mul(3, phi3_mod(curve.p, n), n);
        let expected_g5_mod = mod_mul(5, phi5_mod(curve.p, n), n);
        let g3_cyclotomic_mod_ok = (g3 % (n as u128)) as u64 == expected_g3_mod;
        let g5_cyclotomic_mod_ok = (g5 % (n as u128)) as u64 == expected_g5_mod;
        let gcd_n_g3 = gcd_u128(n as u128, g3);
        let gcd_n_g5 = gcd_u128(n as u128, g5);

        // 1. E(F_p) subset E(F_{p^3}) trace-projection annihilation
        let g_fp3 = curve.embed_fp3(curve.gen, &ctx3);
        let mut fp3_frob_fixed_ok = 0usize;
        let mut fp3_tr_eq_3p_ok = 0usize;
        let mut fp3_proj_zero_ok = 0usize;
        for _ in 0..cfg.panel2_fp3_base_points {
            let k = 1 + rng_p3.gen_range(n - 1);
            let pt = curve.mul_fp3(g_fp3, k as u128, &ctx3);
            if curve.frob_fp3(pt, &ctx3) == pt {
                fp3_frob_fixed_ok += 1;
            }
            if curve.tr3(pt, &ctx3) == curve.mul_fp3(pt, 3, &ctx3) {
                fp3_tr_eq_3p_ok += 1;
            }
            if curve.pi_g3(pt, &ctx3) == PtFp3::Inf {
                fp3_proj_zero_ok += 1;
            }
        }

        // 2. E(F_p) subset E(F_{p^5}) trace-projection annihilation
        let g_fp5 = curve.embed_fp5(curve.gen, &ctx5);
        let mut fp5_frob_fixed_ok = 0usize;
        let mut fp5_tr_eq_5p_ok = 0usize;
        let mut fp5_proj_zero_ok = 0usize;
        for _ in 0..cfg.panel2_fp5_base_points {
            let k = 1 + rng_p5.gen_range(n - 1);
            let pt = curve.mul_fp5(g_fp5, k as u128, &ctx5);
            if curve.frob_fp5(pt, &ctx5) == pt {
                fp5_frob_fixed_ok += 1;
            }
            if curve.tr5(pt, &ctx5) == curve.mul_fp5(pt, 5, &ctx5) {
                fp5_tr_eq_5p_ok += 1;
            }
            if curve.pi_g5(pt, &ctx5) == PtFp5::Inf {
                fp5_proj_zero_ok += 1;
            }
        }

        // 3. Base-change mixing null: P_i' = [k_i]G + T_i with T_i in G_3(E)
        let mut mixing_tr_recovery_ok = 0usize;
        let mut mixing_pure_g3_induced_fp_rels = 0usize;
        let mut mixing_full_decoupled_ok = 0usize;
        let arity = cfg.panel2_mixing_arity;

        // Pre-sample a pool of non-trivial G_3(E) points for fast mixing trials.
        let mut t_pool = Vec::with_capacity(16);
        while t_pool.len() < 16 {
            let rpt = curve.sample_point_fp3(&ctx3, &mut rng_mix);
            let tpt = curve.pi_g3(rpt, &ctx3);
            if tpt != PtFp3::Inf {
                t_pool.push(tpt);
            }
        }

        for _ in 0..cfg.panel2_mixing_trials {
            let k0 = 1 + rng_mix.gen_range(n - 1);
            let t0 = t_pool[rng_mix.gen_range(t_pool.len() as u64) as usize];
            let p0 = curve.mul_fp3(g_fp3, k0 as u128, &ctx3);
            let mixed0 = curve.add_fp3(p0, t0, &ctx3);
            if curve.tr3(mixed0, &ctx3) == curve.mul_fp3(g_fp3, (3 * (k0 as u128)) % (n as u128), &ctx3) {
                mixing_tr_recovery_ok += 1;
            }

            // (a) Pure G_3(E) relation sum_{i=0}^{arity-1} c_i T_i == O paired with random k_i
            // Pick T_0..T_{arity-2}, c_0..c_{arity-2}, set T_{last} = -sum c_i T_i with c_{last} = 1.
            let mut cs = vec![0u64; arity];
            let mut ks = vec![0u64; arity];
            let mut ts = vec![PtFp3::Inf; arity];
            let mut acc_t = PtFp3::Inf;
            for i in 0..arity - 1 {
                cs[i] = 1 + rng_mix.gen_range(7);
                ks[i] = 1 + rng_mix.gen_range(n - 1);
                ts[i] = t_pool[rng_mix.gen_range(t_pool.len() as u64) as usize];
                acc_t = curve.add_fp3(acc_t, curve.mul_fp3(ts[i], cs[i] as u128, &ctx3), &ctx3);
            }
            cs[arity - 1] = 1;
            ks[arity - 1] = 1 + rng_mix.gen_range(n - 1);
            ts[arity - 1] = curve.neg_fp3(acc_t, &ctx3);

            // Verify pure G_3 sum == O and check if E(F_p) sum happens to vanish.
            let mut sum_fp_scalar = 0u64;
            let mut sum_g3 = PtFp3::Inf;
            for i in 0..arity {
                sum_fp_scalar = mod_add(sum_fp_scalar, mod_mul(cs[i], ks[i], n), n);
                sum_g3 = curve.add_fp3(sum_g3, curve.mul_fp3(ts[i], cs[i] as u128, &ctx3), &ctx3);
            }
            assert_eq!(sum_g3, PtFp3::Inf);
            if sum_fp_scalar == 0 {
                mixing_pure_g3_induced_fp_rels += 1;
            }

            // (b) Full E(F_{p^3}) relation sum c_i ([k_i]G + T_i) == O:
            // Adjust k_{last} so sum c_i k_i == 0 (mod N) while keeping sum c_i T_i == O.
            let mut partial_k = 0u64;
            for i in 0..arity - 1 {
                partial_k = mod_add(partial_k, mod_mul(cs[i], ks[i], n), n);
            }
            ks[arity - 1] = mod_neg(partial_k, n);
            let mut sum_full = PtFp3::Inf;
            let mut sum_base = PtFp3::Inf;
            let mut sum_tz = PtFp3::Inf;
            for i in 0..arity {
                let bp = curve.mul_fp3(g_fp3, ks[i] as u128, &ctx3);
                let mp = curve.add_fp3(bp, ts[i], &ctx3);
                sum_full = curve.add_fp3(sum_full, curve.mul_fp3(mp, cs[i] as u128, &ctx3), &ctx3);
                sum_base = curve.add_fp3(sum_base, curve.mul_fp3(bp, cs[i] as u128, &ctx3), &ctx3);
                sum_tz = curve.add_fp3(sum_tz, curve.mul_fp3(ts[i], cs[i] as u128, &ctx3), &ctx3);
            }
            if sum_full == PtFp3::Inf && sum_base == PtFp3::Inf && sum_tz == PtFp3::Inf {
                mixing_full_decoupled_ok += 1;
            }
        }

        rows.push(Panel2CurveRow {
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            ord_e1: n,
            trace: curve.trace,
            fp3_binomial: ctx3.is_binomial,
            fp5_binomial: ctx5.is_binomial,
            ord_g3: g3,
            ord_g5: g5,
            g3_cyclotomic_mod_ok,
            g5_cyclotomic_mod_ok,
            gcd_n_g3,
            gcd_n_g5,
            fp3_base_tested: cfg.panel2_fp3_base_points,
            fp3_frob_fixed_ok,
            fp3_tr_eq_3p_ok,
            fp3_proj_zero_ok,
            fp5_base_tested: cfg.panel2_fp5_base_points,
            fp5_frob_fixed_ok,
            fp5_tr_eq_5p_ok,
            fp5_proj_zero_ok,
            mixing_trials: cfg.panel2_mixing_trials,
            mixing_tr_recovery_ok,
            mixing_pure_g3_induced_fp_rels,
            mixing_full_decoupled_ok,
        });
    }
    rows
}

pub fn run_panel3(cfg: &SeedsConfig) -> (Vec<Panel3FpRow>, Vec<Panel3G3Row>) {
    // Part 3A: Native E(F_p) vs Embedded E(F_p) subset E(F_{p^3})
    let mut rng_fp_curve = cfg.stream("panel3_fp_curves");
    let mut rng_fp_tgt = cfg.stream("panel3_fp_targets");
    let mut rng_fp_walk = cfg.stream("panel3_fp_walks");
    let mut used_fp = Vec::new();
    let mut fp_rows = Vec::with_capacity(cfg.panel3_fp_curve_bits.len());

    for &bits in &cfg.panel3_fp_curve_bits {
        let curve = generate_prime_curve(bits, false, &mut rng_fp_curve, &mut used_fp);
        let ctx3 = Fp3Ctx::new(curve.p);

        let mut nat_ok = 0usize;
        let mut fp3_ok = 0usize;
        let mut nat_ops = 0u64;
        let mut fp3_ops = 0u64;
        let mut nat_fmuls = 0u64;
        let mut fp3_fmuls = 0u64;
        let mut nat_ms = 0.0;
        let mut fp3_ms = 0.0;

        for _ in 0..cfg.panel3_rho_targets {
            let k = 1 + rng_fp_tgt.gen_range(curve.order - 1);
            let wseed = rng_fp_walk.next_u64();
            let r_nat = pollard_rho_w16_fp(&curve, k, cfg.panel3_rho_walk_width, wseed);
            let r_ext = pollard_rho_w16_fp3_embedded(&curve, &ctx3, k, cfg.panel3_rho_walk_width, wseed);
            if r_nat.verified {
                nat_ok += 1;
            }
            if r_ext.verified {
                fp3_ok += 1;
            }
            nat_ops += r_nat.group_ops;
            fp3_ops += r_ext.group_ops;
            nat_fmuls += r_nat.fp_muls;
            fp3_fmuls += r_ext.fp_muls;
            nat_ms += r_nat.wall_ms;
            fp3_ms += r_ext.wall_ms;
        }
        let t = cfg.panel3_rho_targets as f64;
        fp_rows.push(Panel3FpRow {
            bits,
            p: curve.p,
            ord_e1: curve.order,
            targets: cfg.panel3_rho_targets,
            native_verified: nat_ok,
            fp3_verified: fp3_ok,
            native_mean_ops: nat_ops as f64 / t,
            fp3_mean_ops: fp3_ops as f64 / t,
            ops_parity_ratio: fp3_ops as f64 / nat_ops as f64,
            native_mean_fmuls: nat_fmuls as f64 / t,
            fp3_mean_fmuls: fp3_fmuls as f64 / t,
            fmul_overhead_ratio: fp3_fmuls as f64 / nat_fmuls as f64,
            native_mean_ms: nat_ms / t,
            fp3_mean_ms: fp3_ms / t,
            wall_overhead_ratio: fp3_ms / nat_ms.max(1e-9),
        });
    }

    // Part 3B: Live G_3(E) W = 16 Pollard rho (8..12b primes, r_3 ~ p^2)
    let mut rng_g3_curve = cfg.stream("panel3_g3_curves");
    let mut rng_g3_tgt = cfg.stream("panel3_g3_targets");
    let mut rng_g3_walk = cfg.stream("panel3_g3_walks");
    let mut used_g3 = Vec::new();
    let mut g3_rows = Vec::with_capacity(cfg.panel3_g3_curve_bits.len());

    for &bits in &cfg.panel3_g3_curve_bits {
        let (curve, g3_ord, r3) = generate_g3_prime_subgroup_curve(
            bits,
            cfg.panel3_g3_min_subgroup_ratio,
            &mut rng_g3_curve,
            &mut used_g3,
        );
        let ctx3 = Fp3Ctx::new(curve.p);
        let cof = g3_ord / r3;
        let gen_g3 = loop {
            let rpt = curve.sample_point_fp3(&ctx3, &mut rng_g3_curve);
            let tz = curve.pi_g3(rpt, &ctx3);
            let sub = curve.mul_fp3(tz, cof as u128, &ctx3);
            if sub != PtFp3::Inf
                && curve.tr3(sub, &ctx3) == PtFp3::Inf
                && curve.mul_fp3(sub, r3 as u128, &ctx3) == PtFp3::Inf
            {
                break sub;
            }
        };

        let mut ok = 0usize;
        let mut ops = 0u64;
        let mut fmuls = 0u64;
        let mut ms = 0.0;
        for _ in 0..cfg.panel3_rho_targets {
            let k = 1 + rng_g3_tgt.gen_range(r3 - 1);
            let wseed = rng_g3_walk.next_u64();
            let res = pollard_rho_w16_g3(&curve, &ctx3, gen_g3, r3, k, cfg.panel3_rho_walk_width, wseed);
            if res.verified {
                ok += 1;
            }
            ops += res.group_ops;
            fmuls += res.fp_muls;
            ms += res.wall_ms;
        }
        let t = cfg.panel3_rho_targets as f64;
        g3_rows.push(Panel3G3Row {
            bits,
            p: curve.p,
            ord_e1: curve.order,
            ord_g3: g3_ord,
            r3_prime: r3,
            targets: cfg.panel3_rho_targets,
            verified: ok,
            mean_ops: ops as f64 / t,
            mean_fmuls: fmuls as f64 / t,
            mean_ms: ms / t,
        });
    }

    (fp_rows, g3_rows)
}

// ============================================================================
// 12. Comprehensive Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fp3_binomial_and_trinomial_arithmetic_and_frobenius() {
        // Test both p == 1 (mod 3) binomial (p=1051) and p == 2 (mod 3) trinomial (p=1019).
        for p in [1051u64, 1019u64] {
            let ctx = Fp3Ctx::new(p);
            assert_eq!(ctx.is_binomial, p % 3 == 1);
            let mut rng = SplitMix64::new(p ^ 0x1234_5678);
            for _ in 0..100 {
                let a = [rng.gen_range(p), rng.gen_range(p), rng.gen_range(p)];
                let b = [rng.gen_range(p), rng.gen_range(p), rng.gen_range(p)];
                // Karatsuba vs schoolbook exact parity
                assert_eq!(ctx.mul(a, b), ctx.mul_schoolbook(a, b));
                // Inversion check
                if a != [0, 0, 0] {
                    let inv = ctx.inv(a).expect("nonzero element invertible");
                    assert_eq!(ctx.mul(a, inv), ctx.one());
                }
                // Frobenius linear map vs direct x^p
                assert_eq!(ctx.frob(a), ctx.pow(a, p as u128));
                // Frobenius^3 == id
                assert_eq!(ctx.frob(ctx.frob(ctx.frob(a))), a);
            }
            // Square root check
            for _ in 0..30 {
                let a = [rng.gen_range(p), rng.gen_range(p), rng.gen_range(p)];
                let sq = ctx.mul(a, a);
                let rt = ctx.sqrt(sq).expect("square must have sqrt");
                assert_eq!(ctx.mul(rt, rt), sq);
            }
        }
    }

    #[test]
    fn test_fp5_binomial_and_trinomial_arithmetic_and_frobenius() {
        // Test both p == 1 (mod 5) binomial (p=1051) and p != 1 (mod 5) trinomial (p=1019).
        for p in [1051u64, 1019u64] {
            let ctx = Fp5Ctx::new(p);
            assert_eq!(ctx.is_binomial, p % 5 == 1);
            let mut rng = SplitMix64::new(p ^ 0x9999_1111);
            for _ in 0..40 {
                let a = [
                    rng.gen_range(p),
                    rng.gen_range(p),
                    rng.gen_range(p),
                    rng.gen_range(p),
                    rng.gen_range(p),
                ];
                let b = [
                    rng.gen_range(p),
                    rng.gen_range(p),
                    rng.gen_range(p),
                    rng.gen_range(p),
                    rng.gen_range(p),
                ];
                assert_eq!(ctx.mul(a, b), ctx.mul(b, a));
                if a != [0; 5] {
                    let inv = ctx.inv(a).expect("invertible");
                    assert_eq!(ctx.mul(a, inv), ctx.one());
                }
                assert_eq!(ctx.frob(a), ctx.pow(a, p as u128));
                let mut cur = a;
                for _ in 0..5 {
                    cur = ctx.frob(cur);
                }
                assert_eq!(cur, a);
            }
            let a = [7, 13, 29, 3, 19];
            let sq = ctx.mul(a, a);
            let rt = ctx.sqrt(sq).expect("square in Fp5");
            assert_eq!(ctx.mul(rt, rt), sq);
        }
    }

    #[test]
    fn test_cube_roots_amm_exact_vs_bruteforce() {
        // Test p = 1051 (3 | p-1, 9 nmid p-1), p = 1063 (9 | p-1), p = 109 (27 | p-1).
        for p in [109u64, 1051u64, 1063u64] {
            let mut table: HashMap<u64, Vec<u64>> = HashMap::new();
            for x in 1..p {
                let c = mod_mul(mod_mul(x, x, p), x, p);
                table.entry(c).or_default().push(x);
            }
            for a in 1..p {
                let got = cube_roots_fp(a, p);
                if let Some(expected) = table.get(&a) {
                    let mut exp = expected.clone();
                    exp.sort_unstable();
                    assert_eq!(got, exp, "cube root mismatch at p={p}, a={a}");
                } else {
                    assert!(got.is_empty());
                }
            }
        }
    }

    #[test]
    fn test_universal_cyclotomic_congruence_and_k3_edge_case() {
        // Explicit MOV k=3 pairing-friendly edge case: p = 11, t = 5 => N = 7, Phi_3(11) = 133 = 7*19.
        let p = 11u64;
        let t = 5i64;
        let n = ord_e1(p, t);
        assert_eq!(n, 7);
        let g3 = ord_g3(p, t);
        assert_eq!(g3, 196);
        assert_eq!(g3 % (n as u128), mod_mul(3, phi3_mod(p, n), n) as u128);
        assert_eq!(gcd_u128(n as u128, g3), 7); // k = 3 pairing-friendly!
        // Find actual curve over F_11 with order 7 and verify E(F_11) \cap G_3(E) = {O} and pi_G3(E(F_11)) = {O}!
        let mut rng = SplitMix64::new(42);
        let mut found = None;
        'search: for a in 0..p {
            for b in 0..p {
                if CurveFp::disc_nonzero(p, a, b) && count_curve_order(p, a, b, &mut rng) == 7 {
                    found = Some((a, b));
                    break 'search;
                }
            }
        }
        let (a, b) = found.expect("curve of order 7 over F_11 exists");
        let gen = (0..p)
            .find_map(|x| {
                let rhs = mod_add(mod_add(mod_pow(x, 3, p), mod_mul(a, x, p), p), b, p);
                tonelli_shanks_fp(rhs, p).map(|y| PtFp::Aff(x, y))
            })
            .unwrap();
        let curve = CurveFp { p, a, b, order: 7, trace: 5, gen };
        let ctx3 = Fp3Ctx::new(p);
        let g_ext = curve.embed_fp3(gen, &ctx3);
        for k in 1..7 {
            let pt = curve.mul_fp3(g_ext, k, &ctx3);
            assert_eq!(curve.pi_g3(pt, &ctx3), PtFp3::Inf);
            assert_ne!(curve.tr3(pt, &ctx3), PtFp3::Inf); // never in G_3(E)!
        }
    }

    #[test]
    fn test_diem_scholten_g3_fb_and_s3_relations() {
        let mut rng = SplitMix64::new(20261225);
        let mut used = Vec::new();
        let curve = generate_prime_curve(10, true, &mut rng, &mut used);
        let ctx3 = Fp3Ctx::new(curve.p);
        let (fb, signed_sz, tr_ok) = build_g3_diem_scholten_fb(&curve, &ctx3, None);
        assert!(signed_sz > 200);
        assert_eq!(tr_ok * 2, signed_sz);
        let mut rels = 0usize;
        for i in 0..fb.len().min(60) {
            let x1 = match fb[i] { PtFp3::Aff(x, _) => x, PtFp3::Inf => continue };
            for &p2 in fb.iter().skip(i + 1) {
                let x2 = match p2 { PtFp3::Aff(x, _) => x, PtFp3::Inf => continue };
                if x1[0] == x2[0] { continue; }
                let s = curve.add_fp3(fb[i], p2, &ctx3);
                if let PtFp3::Aff(x3, _) = s {
                    if x3[2] == 0 && x3[1] != 0 && x3[0] != x1[0] && x3[0] != x2[0] {
                        assert_eq!(curve.eval_semaev_s3_fp3(x1, x2, x3, &ctx3), ctx3.zero());
                        rels += 1;
                    }
                }
            }
        }
        assert!(rels >= 10, "expected >= 10 verified G_3 S_3 relations, got {rels}");
    }

    #[test]
    fn test_rho_parity_and_g3_solve() {
        let mut rng = SplitMix64::new(777);
        let mut used = Vec::new();
        let curve = generate_prime_curve(12, false, &mut rng, &mut used);
        let ctx3 = Fp3Ctx::new(curve.p);
        let k = 1 + rng.gen_range(curve.order - 1);
        let r_nat = pollard_rho_w16_fp(&curve, k, 16, 12345);
        let r_ext = pollard_rho_w16_fp3_embedded(&curve, &ctx3, k, 16, 12345);
        assert!(r_nat.verified && r_ext.verified);
        assert_eq!(r_nat.k_rec, k);
        assert_eq!(r_ext.k_rec, k);
        assert_eq!(r_nat.group_ops, r_ext.group_ops);
        assert!(r_ext.fp_muls > 5 * r_nat.fp_muls);

        // G_3 live solve
        let mut used2 = Vec::new();
        let (c2, g3_ord, r3) = generate_g3_prime_subgroup_curve(8, 0.25, &mut rng, &mut used2);
        let ctx2 = Fp3Ctx::new(c2.p);
        let cof = g3_ord / r3;
        let gen_g3 = loop {
            let p = c2.pi_g3(c2.sample_point_fp3(&ctx2, &mut rng), &ctx2);
            let s = c2.mul_fp3(p, cof as u128, &ctx2);
            if s != PtFp3::Inf {
                break s;
            }
        };
        let kg = 1 + rng.gen_range(r3 - 1);
        let rg = pollard_rho_w16_g3(&c2, &ctx2, gen_g3, r3, kg, 16, 54321);
        assert!(rg.verified && rg.k_rec == kg);
    }
}
