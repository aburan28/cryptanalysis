#![forbid(unsafe_code)]

use std::collections::{BTreeMap, HashMap};
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG, OLS Statistics, and Minimal JSON Parser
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

    pub fn next_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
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
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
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
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let r = ys[i] - (intercept + slope * xs[i]);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = if sxx > 0.0 && df > 0.0 {
        (sse / (df * sxx)).sqrt()
    } else {
        0.0
    };
    let t_crit = match n - 2 {
        1..=5 => 2.571,
        6..=10 => 2.262,
        11..=15 => 2.179,
        16..=25 => 2.086,
        _ => 2.032,
    };
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        se_slope,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
    }
}

#[derive(Clone, Debug)]
pub struct JouxFieldSpec {
    pub q: u32,
    pub n: usize,
    pub ell: u64,
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub stream_panel_a_targets: u64,
    pub stream_panel_a_rho: u64,
    pub stream_panel_b_quads: u64,
    pub stream_panel_c_curves: u64,
    pub stream_panel_c_frob: u64,
    pub stream_panel_c_sparsity: u64,
    pub stream_panel_c_pgl2: u64,
    pub stream_panel_d_targets: u64,
    pub stream_panel_d_rho: u64,
    pub stream_panel_d_s3: u64,
    pub panel_a_fields: Vec<JouxFieldSpec>,
    pub panel_a_extra_q5: JouxFieldSpec,
    pub panel_a_targets_per_field: usize,
    pub panel_a_rho_width: usize,
    pub panel_b_quadratics_per_field: usize,
    pub panel_c_curve_bits: Vec<u32>,
    pub panel_c_frob_probes: usize,
    pub panel_c_binomial_primes: Vec<u32>,
    pub panel_c_vanishing_sizes: Vec<usize>,
    pub panel_c_pgl2_probes: usize,
    pub panel_c_s3_targets: usize,
    pub panel_d_rho_targets: usize,
    pub panel_d_rho_width: usize,
    pub panel_d_s3_targets: usize,
}

fn extract_u64_field(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("invalid u64")
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    rest[lb + 1..lb + rb]
        .split(',')
        .filter_map(|tok| {
            let s = tok.trim();
            if s.is_empty() {
                None
            } else {
                Some(s.parse::<u32>().expect("invalid u32 in array"))
            }
        })
        .collect()
}

fn extract_joux_fields(text: &str) -> Vec<JouxFieldSpec> {
    let needle = "\"panel_a_joux_fields\"";
    let pos = text.find(needle).expect("missing panel_a_joux_fields");
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let body = &rest[lb + 1..lb + rb];
    let mut out = Vec::new();
    let mut cur = body;
    while let Some(o) = cur.find('{') {
        let c = cur[o..].find('}').expect("missing }");
        let obj = &cur[o..o + c + 1];
        out.push(JouxFieldSpec {
            q: extract_u64_field(obj, "q") as u32,
            n: extract_u64_field(obj, "n") as usize,
            ell: extract_u64_field(obj, "ell"),
        });
        cur = &cur[o + c + 1..];
    }
    out
}

pub fn parse_seeds_json(text: &str) -> SeedsConfig {
    let extra_pos = text
        .find("\"panel_a_extra_control_q5\"")
        .expect("missing extra control");
    let extra_rest = &text[extra_pos..];
    let eo = extra_rest.find('{').expect("missing {");
    let ec = extra_rest[eo..].find('}').expect("missing }");
    let extra_obj = &extra_rest[eo..eo + ec + 1];
    let extra_q5 = JouxFieldSpec {
        q: extract_u64_field(extra_obj, "q") as u32,
        n: extract_u64_field(extra_obj, "n") as usize,
        ell: extract_u64_field(extra_obj, "ell"),
    };
    SeedsConfig {
        master_seed: extract_u64_field(text, "master_seed"),
        stream_panel_a_targets: extract_u64_field(text, "panel_a_joux_targets"),
        stream_panel_a_rho: extract_u64_field(text, "panel_a_rho_walks"),
        stream_panel_b_quads: extract_u64_field(text, "panel_b_bgjt_quadratics"),
        stream_panel_c_curves: extract_u64_field(text, "panel_c_curve_gen"),
        stream_panel_c_frob: extract_u64_field(text, "panel_c_frobenius_probes"),
        stream_panel_c_sparsity: extract_u64_field(text, "panel_c_sparsity_subsets"),
        stream_panel_c_pgl2: extract_u64_field(text, "panel_c_pgl2_pinning"),
        stream_panel_d_targets: extract_u64_field(text, "panel_d_ec_targets"),
        stream_panel_d_rho: extract_u64_field(text, "panel_d_ec_rho_walks"),
        stream_panel_d_s3: extract_u64_field(text, "panel_d_ec_s3_ic"),
        panel_a_fields: extract_joux_fields(text),
        panel_a_extra_q5: extra_q5,
        panel_a_targets_per_field: extract_u64_field(text, "targets_per_field") as usize,
        panel_a_rho_width: extract_u64_field(text, "rho_walk_width") as usize,
        panel_b_quadratics_per_field: extract_u64_field(text, "quadratics_per_field") as usize,
        panel_c_curve_bits: extract_u32_array(text, "panel_c_curve_bits"),
        panel_c_frob_probes: extract_u64_field(text, "frobenius_probes_per_curve") as usize,
        panel_c_binomial_primes: extract_u32_array(text, "binomial_collapse_primes"),
        panel_c_vanishing_sizes: extract_u32_array(text, "vanishing_poly_sizes")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        panel_c_pgl2_probes: extract_u64_field(text, "pgl2_probes_per_curve") as usize,
        panel_c_s3_targets: extract_u64_field(text, "s3_pinning_targets_per_curve") as usize,
        panel_d_rho_targets: extract_u64_field(text, "ec_rho_targets_per_curve") as usize,
        panel_d_rho_width: extract_u64_field(text, "ec_rho_walk_width") as usize,
        panel_d_s3_targets: extract_u64_field(text, "ec_s3_ic_targets_per_curve") as usize,
    }
}

// ============================================================================
// 2. Basic Number Theory Utilities (u64 / u128)
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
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

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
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
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 0..s - 1 {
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

pub fn legendre_u64(a: u64, p: u64) -> i32 {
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

pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_u64(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_u64(z, p) != -1 {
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
// 3. Quadratic Extension Field F_{q^2} and Polynomials over F_{q^2}
// ============================================================================

#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fq2Elem(pub u32, pub u32);

#[derive(Clone, Debug)]
pub struct Fq2 {
    pub q: u32,
    pub nr: u32,
    pub inv_table: Vec<u32>,
    pub sqrt_table: Vec<Option<u32>>,
}

impl Fq2 {
    pub fn new(q: u32) -> Self {
        let mut nr = 2u32;
        while pow_mod(nr as u64, ((q - 1) / 2) as u64, q as u64) != (q - 1) as u64 {
            nr += 1;
        }
        let mut inv_table = vec![0u32; q as usize];
        for a in 1..q {
            inv_table[a as usize] = inv_mod(a as u64, q as u64).unwrap() as u32;
        }
        let mut sqrt_table = vec![None; q as usize];
        for a in 0..q {
            let sq = ((a * a) % q) as usize;
            if sqrt_table[sq].is_none() {
                sqrt_table[sq] = Some(a);
            }
        }
        Self {
            q,
            nr,
            inv_table,
            sqrt_table,
        }
    }

    #[inline]
    pub fn zero(&self) -> Fq2Elem {
        Fq2Elem(0, 0)
    }

    #[inline]
    pub fn one(&self) -> Fq2Elem {
        Fq2Elem(1, 0)
    }

    #[inline]
    pub fn size(&self) -> usize {
        (self.q as usize) * (self.q as usize)
    }

    #[inline]
    pub fn idx(&self, e: Fq2Elem) -> usize {
        (e.0 as usize) * (self.q as usize) + (e.1 as usize)
    }

    #[inline]
    pub fn from_idx(&self, idx: usize) -> Fq2Elem {
        Fq2Elem((idx / self.q as usize) as u32, (idx % self.q as usize) as u32)
    }

    #[inline]
    pub fn add(&self, a: Fq2Elem, b: Fq2Elem) -> Fq2Elem {
        let mut x = a.0 + b.0;
        if x >= self.q {
            x -= self.q;
        }
        let mut y = a.1 + b.1;
        if y >= self.q {
            y -= self.q;
        }
        Fq2Elem(x, y)
    }

    #[inline]
    pub fn sub(&self, a: Fq2Elem, b: Fq2Elem) -> Fq2Elem {
        let x = if a.0 >= b.0 { a.0 - b.0 } else { a.0 + self.q - b.0 };
        let y = if a.1 >= b.1 { a.1 - b.1 } else { a.1 + self.q - b.1 };
        Fq2Elem(x, y)
    }

    #[inline]
    pub fn neg(&self, a: Fq2Elem) -> Fq2Elem {
        let x = if a.0 == 0 { 0 } else { self.q - a.0 };
        let y = if a.1 == 0 { 0 } else { self.q - a.1 };
        Fq2Elem(x, y)
    }

    #[inline]
    pub fn frob(&self, a: Fq2Elem) -> Fq2Elem {
        Fq2Elem(a.0, if a.1 == 0 { 0 } else { self.q - a.1 })
    }

    #[inline]
    pub fn mul(&self, a: Fq2Elem, b: Fq2Elem) -> Fq2Elem {
        let q = self.q as u64;
        let nr = self.nr as u64;
        let x = ((a.0 as u64) * (b.0 as u64) + nr * (a.1 as u64) * (b.1 as u64)) % q;
        let y = ((a.0 as u64) * (b.1 as u64) + (a.1 as u64) * (b.0 as u64)) % q;
        Fq2Elem(x as u32, y as u32)
    }

    #[inline]
    pub fn mul_c(&self, a: Fq2Elem, b: Fq2Elem, ops: &mut u64) -> Fq2Elem {
        *ops += 1;
        self.mul(a, b)
    }

    #[inline]
    pub fn inv(&self, a: Fq2Elem) -> Fq2Elem {
        let q = self.q as u64;
        let nr = self.nr as u64;
        let a0 = a.0 as u64;
        let a1 = a.1 as u64;
        let norm = (a0 * a0 + q * q - (nr * a1 * a1) % q) % q;
        let ni = self.inv_table[norm as usize] as u64;
        let x = (a0 * ni) % q;
        let y = ((q - a1) * ni) % q;
        Fq2Elem(x as u32, y as u32)
    }

    pub fn sqrt(&self, a: Fq2Elem, ops: &mut u64) -> Option<Fq2Elem> {
        *ops += 2;
        if a == self.zero() {
            return Some(self.zero());
        }
        let q = self.q as u64;
        let nr = self.nr as u64;
        if a.1 == 0 {
            if let Some(r) = self.sqrt_table[a.0 as usize] {
                return Some(Fq2Elem(r, 0));
            }
            let ratio = ((a.0 as u64) * (self.inv_table[self.nr as usize] as u64)) % q;
            let r = self.sqrt_table[ratio as usize]?;
            return Some(Fq2Elem(0, r));
        }
        let norm = ((a.0 as u64) * (a.0 as u64) + q * q - (nr * (a.1 as u64) * (a.1 as u64)) % q) % q;
        let s = self.sqrt_table[norm as usize]? as u64;
        let inv2 = self.inv_table[2] as u64;
        let t1 = (((a.0 as u64) + s) * inv2) % q;
        let t2 = (((a.0 as u64) + q - s) * inv2) % q;
        if let Some(x) = self.sqrt_table[t1 as usize] {
            if x != 0 {
                let y = ((a.1 as u64) * (self.inv_table[((2 * x) % self.q) as usize] as u64)) % q;
                return Some(Fq2Elem(x, y as u32));
            }
        }
        if let Some(x) = self.sqrt_table[t2 as usize] {
            if x != 0 {
                let y = ((a.1 as u64) * (self.inv_table[((2 * x) % self.q) as usize] as u64)) % q;
                return Some(Fq2Elem(x, y as u32));
            }
        }
        None
    }

    pub fn elems(&self) -> Vec<Fq2Elem> {
        let mut v = Vec::with_capacity(self.size());
        for a in 0..self.q {
            for b in 0..self.q {
                v.push(Fq2Elem(a, b));
            }
        }
        v
    }
}

pub type PolyFq2 = Vec<Fq2Elem>;

pub fn p_trim(f: &Fq2, p: &mut PolyFq2) {
    let z = f.zero();
    while p.last() == Some(&z) {
        p.pop();
    }
}

pub fn p_add(f: &Fq2, a: &[Fq2Elem], b: &[Fq2Elem]) -> PolyFq2 {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let x = if i < a.len() { a[i] } else { f.zero() };
        let y = if i < b.len() { b[i] } else { f.zero() };
        out.push(f.add(x, y));
    }
    p_trim(f, &mut out);
    out
}

pub fn p_sub(f: &Fq2, a: &[Fq2Elem], b: &[Fq2Elem]) -> PolyFq2 {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let x = if i < a.len() { a[i] } else { f.zero() };
        let y = if i < b.len() { b[i] } else { f.zero() };
        out.push(f.sub(x, y));
    }
    p_trim(f, &mut out);
    out
}

pub fn p_scale(f: &Fq2, a: &[Fq2Elem], s: Fq2Elem, ops: &mut u64) -> PolyFq2 {
    if s == f.zero() || a.is_empty() {
        return Vec::new();
    }
    let mut out: PolyFq2 = a.iter().map(|&c| f.mul_c(c, s, ops)).collect();
    p_trim(f, &mut out);
    out
}

pub fn p_monic(f: &Fq2, a: &[Fq2Elem], ops: &mut u64) -> PolyFq2 {
    if a.is_empty() {
        return Vec::new();
    }
    let inv_l = f.inv(*a.last().unwrap());
    p_scale(f, a, inv_l, ops)
}

pub fn p_mul(f: &Fq2, a: &[Fq2Elem], b: &[Fq2Elem], ops: &mut u64) -> PolyFq2 {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![f.zero(); a.len() + b.len() - 1];
    let z = f.zero();
    for (i, &x) in a.iter().enumerate() {
        if x == z {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            if y == z {
                continue;
            }
            let prod = f.mul_c(x, y, ops);
            out[i + j] = f.add(out[i + j], prod);
        }
    }
    p_trim(f, &mut out);
    out
}

pub fn p_divmod(f: &Fq2, a: &[Fq2Elem], b: &[Fq2Elem], ops: &mut u64) -> (PolyFq2, PolyFq2) {
    assert!(!b.is_empty());
    let mut rem = a.to_vec();
    p_trim(f, &mut rem);
    let db = b.len() - 1;
    if rem.len() <= db {
        return (Vec::new(), rem);
    }
    let inv_lb = f.inv(*b.last().unwrap());
    let mut q = vec![f.zero(); rem.len() - db];
    while rem.len() > db {
        let shift = rem.len() - 1 - db;
        let c = f.mul_c(*rem.last().unwrap(), inv_lb, ops);
        q[shift] = c;
        for (i, &bi) in b.iter().enumerate() {
            if bi != f.zero() {
                let prod = f.mul_c(c, bi, ops);
                rem[shift + i] = f.sub(rem[shift + i], prod);
            }
        }
        p_trim(f, &mut rem);
    }
    p_trim(f, &mut q);
    (q, rem)
}

pub fn p_rem(f: &Fq2, a: &[Fq2Elem], b: &[Fq2Elem], ops: &mut u64) -> PolyFq2 {
    p_divmod(f, a, b, ops).1
}

pub fn p_mul_mod(f: &Fq2, a: &[Fq2Elem], b: &[Fq2Elem], modulus: &[Fq2Elem], ops: &mut u64) -> PolyFq2 {
    let prod = p_mul(f, a, b, ops);
    p_rem(f, &prod, modulus, ops)
}

pub fn p_gcd(f: &Fq2, a: &[Fq2Elem], b: &[Fq2Elem], ops: &mut u64) -> PolyFq2 {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    p_trim(f, &mut x);
    p_trim(f, &mut y);
    while !y.is_empty() {
        let r = p_rem(f, &x, &y, ops);
        x = y;
        y = r;
    }
    p_monic(f, &x, ops)
}

pub fn p_pow_mod_u128(
    f: &Fq2,
    base: &[Fq2Elem],
    mut exp: u128,
    modulus: &[Fq2Elem],
    ops: &mut u64,
) -> PolyFq2 {
    let mut res = vec![f.one()];
    let mut b = p_rem(f, base, modulus, ops);
    while exp > 0 {
        if exp & 1 == 1 {
            res = p_mul_mod(f, &res, &b, modulus, ops);
        }
        exp >>= 1;
        if exp > 0 {
            b = p_mul_mod(f, &b, &b, modulus, ops);
        }
    }
    res
}

pub fn p_is_irreducible(f: &Fq2, poly: &[Fq2Elem], ops: &mut u64) -> bool {
    if poly.len() <= 1 {
        return false;
    }
    let deg = poly.len() - 1;
    let q2 = (f.q as u128) * (f.q as u128);
    let x = vec![f.zero(), f.one()];
    let mut cur = x.clone();
    for _ in 1..=(deg / 2) {
        cur = p_pow_mod_u128(f, &cur, q2, poly, ops);
        let diff = p_sub(f, &cur, &x);
        let g = p_gcd(f, &diff, poly, ops);
        if g.len() > 1 {
            return false;
        }
    }
    true
}

pub fn p_eval(f: &Fq2, poly: &[Fq2Elem], x: Fq2Elem, ops: &mut u64) -> Fq2Elem {
    let mut acc = f.zero();
    for &c in poly.iter().rev() {
        acc = f.add(f.mul_c(acc, x, ops), c);
    }
    acc
}

/// Fast exact linear factorization of deg <= 2 polynomials over F_{q^2}.
/// Returns Some(roots_u) where poly == lead * prod (X + u) if completely split,
/// or None if irreducible quadratic.
pub fn factor_deg2_linear(f: &Fq2, poly: &[Fq2Elem], ops: &mut u64) -> Option<Vec<Fq2Elem>> {
    if poly.is_empty() {
        return None;
    }
    let d = poly.len() - 1;
    if d == 0 {
        return Some(Vec::new());
    }
    if d == 1 {
        let u = f.mul_c(poly[0], f.inv(poly[1]), ops);
        return Some(vec![u]);
    }
    assert_eq!(d, 2);
    // Monic X^2 + b X + c -> roots r = (-b +- sqrt(b^2 - 4c))/2 -> factors (X - r) = (X + (-r))
    let inv_a = f.inv(poly[2]);
    let b = f.mul_c(poly[1], inv_a, ops);
    let c = f.mul_c(poly[0], inv_a, ops);
    let four = Fq2Elem(4 % f.q, 0);
    let disc = f.sub(f.mul_c(b, b, ops), f.mul_c(four, c, ops));
    let s = f.sqrt(disc, ops)?;
    let inv2 = Fq2Elem(f.inv_table[2], 0);
    // (X + u1)(X + u2) = X^2 + b X + c => u1 = (b + s)/2, u2 = (b - s)/2
    let u1 = f.mul_c(f.add(b, s), inv2, ops);
    let u2 = f.mul_c(f.sub(b, s), inv2, ops);
    Some(vec![u1, u2])
}

/// Split a squarefree product of degree-d irreducibles over F_{q^2} using deterministic Cantor-Zassenhaus.
fn cz_split_equal_degree(
    f: &Fq2,
    poly: &[Fq2Elem],
    d: usize,
    rng: &mut SplitMix64,
    ops: &mut u64,
) -> Vec<PolyFq2> {
    let deg = poly.len() - 1;
    if deg == d {
        return vec![p_monic(f, poly, ops)];
    }
    let q2 = (f.q as u128) * (f.q as u128);
    let mut exp = 1u128;
    for _ in 0..d {
        exp *= q2;
    }
    let half_exp = (exp - 1) / 2;
    let one = vec![f.one()];
    loop {
        let mut a = Vec::with_capacity(deg);
        for _ in 0..deg {
            let r0 = rng.next_range(f.q as u64) as u32;
            let r1 = rng.next_range(f.q as u64) as u32;
            a.push(Fq2Elem(r0, r1));
        }
        p_trim(f, &mut a);
        if a.len() <= 1 {
            continue;
        }
        let g1 = p_gcd(f, &a, poly, ops);
        if g1.len() > 1 && g1.len() < poly.len() {
            let (q_part, _) = p_divmod(f, poly, &g1, ops);
            let mut out = cz_split_equal_degree(f, &g1, d, rng, ops);
            out.extend(cz_split_equal_degree(f, &q_part, d, rng, ops));
            return out;
        }
        let pw = p_pow_mod_u128(f, &a, half_exp, poly, ops);
        let diff = p_sub(f, &pw, &one);
        let g = p_gcd(f, &diff, poly, ops);
        if g.len() > 1 && g.len() < poly.len() {
            let (q_part, _) = p_divmod(f, poly, &g, ops);
            let mut out = cz_split_equal_degree(f, &g, d, rng, ops);
            out.extend(cz_split_equal_degree(f, &q_part, d, rng, ops));
            return out;
        }
    }
}

pub type SmoothFactors = (Vec<Fq2Elem>, Vec<(Fq2Elem, Fq2Elem)>);

/// Factor a polynomial into linear factors (in FB_1) and irreducible quadratics (in fb2_bgjt).
/// Returns Some((fb1_u_list, fb2_keys)) if completely smooth over FB_1 U fb2_bgjt, else None.
pub fn factor_into_fb1_fb2(
    f: &Fq2,
    poly: &[Fq2Elem],
    fb2_bgjt: &HashMap<(Fq2Elem, Fq2Elem), BgjtQuadEntry>,
    rng: &mut SplitMix64,
    ops: &mut u64,
) -> Option<SmoothFactors> {
    if poly.is_empty() {
        return None;
    }
    let mut rem = p_monic(f, poly, ops);
    let mut fb1 = Vec::new();
    let mut fb2 = Vec::new();
    let q2 = (f.q as u128) * (f.q as u128);
    let x = vec![f.zero(), f.one()];

    // Repeatedly strip linear factors (handles multiplicities cleanly)
    while rem.len() > 1 {
        if rem.len() - 1 <= 2 {
            if let Some(us) = factor_deg2_linear(f, &rem, ops) {
                fb1.extend(us);
                rem = vec![f.one()];
                break;
            } else {
                let key = (rem[0], rem[1]);
                if fb2_bgjt.contains_key(&key) {
                    fb2.push(key);
                    rem = vec![f.one()];
                    break;
                } else {
                    return None;
                }
            }
        }
        let xq2 = p_pow_mod_u128(f, &x, q2, &rem, ops);
        let g1 = p_gcd(f, &p_sub(f, &xq2, &x), &rem, ops);
        if g1.len() <= 1 {
            break;
        }
        let lin_factors = cz_split_equal_degree(f, &g1, 1, rng, ops);
        for lf in lin_factors {
            let u = lf[0];
            while rem.len() > 1 {
                let (q_p, r_p) = p_divmod(f, &rem, &lf, ops);
                if r_p.is_empty() {
                    fb1.push(u);
                    rem = q_p;
                } else {
                    break;
                }
            }
        }
    }

    if rem.len() == 1 {
        return Some((fb1, fb2));
    }
    let d_rem = rem.len() - 1;
    if !d_rem.is_multiple_of(2) {
        return None;
    }
    if d_rem == 2 {
        let key = (rem[0], rem[1]);
        if fb2_bgjt.contains_key(&key) {
            fb2.push(key);
            return Some((fb1, fb2));
        }
        return None;
    }
    // Check if rem splits completely into irreducible quadratics: X^{Q^2} == X mod rem (handling multiplicities)
    while rem.len() > 1 {
        if rem.len() - 1 == 2 {
            let key = (rem[0], rem[1]);
            if fb2_bgjt.contains_key(&key) {
                fb2.push(key);
                return Some((fb1, fb2));
            }
            return None;
        }
        let xq4 = p_pow_mod_u128(f, &x, q2 * q2, &rem, ops);
        let g2 = p_gcd(f, &p_sub(f, &xq4, &x), &rem, ops);
        if g2.len() <= 1 || !(g2.len() - 1).is_multiple_of(2) {
            return None;
        }
        let quad_factors = cz_split_equal_degree(f, &g2, 2, rng, ops);
        for qf in quad_factors {
            let key = (qf[0], qf[1]);
            if !fb2_bgjt.contains_key(&key) {
                return None;
            }
            while rem.len() > 1 {
                let (q_p, r_p) = p_divmod(f, &rem, &qf, ops);
                if r_p.is_empty() {
                    fb2.push(key);
                    rem = q_p;
                } else {
                    break;
                }
            }
        }
    }
    Some((fb1, fb2))
}

// ============================================================================
// 4. Panel A & B: Joux (2013) PGL_2 Pinning + BGJT (2014) Bilinear Descent
// ============================================================================

#[derive(Clone, Debug)]
pub struct JouxFieldRep {
    pub q: u32,
    pub n: usize,
    pub ell: u64,
    pub fq2: Fq2,
    pub h0: PolyFq2,
    pub h1: PolyFq2,
    pub h1_roots: Vec<Fq2Elem>,
    pub modulus: PolyFq2,
    pub cofactor: u128,
    pub generator: PolyFq2,
}

#[derive(Clone, Debug)]
pub struct JouxCoset {
    pub m1: Fq2Elem,
    pub m2: Fq2Elem,
    pub m3: Fq2Elem,
    pub m4: Fq2Elem,
    pub a: Fq2Elem,
    pub b: Fq2Elem,
    pub c: Fq2Elem,
    pub d: Fq2Elem,
}

#[derive(Clone, Debug)]
pub struct BgjtQuadEntry {
    pub quad: PolyFq2,
    pub coset: JouxCoset,
    pub linear_exps: Vec<(usize, u64)>, // (fb1_idx, exponent)
}

pub fn find_joux_field_rep(spec: &JouxFieldSpec) -> JouxFieldRep {
    let f = Fq2::new(spec.q);
    let q = spec.q as usize;
    let n = spec.n;
    assert!(n <= q + 1, "n <= q + 1 required for deg h0, h1 <= 1");
    let mut ops = 0u64;
    let mut xq = vec![f.zero(); q + 1];
    xq[q] = f.one();

    let h1_candidates: Vec<(PolyFq2, Vec<Fq2Elem>)> = vec![
        (vec![f.zero(), f.one()], vec![f.zero()]),
        (vec![f.one(), f.one()], vec![f.one()]),
        (vec![f.one()], Vec::new()),
    ];

    let q2 = (spec.q as u128) * (spec.q as u128);
    let elems = f.elems();
    let mut found = None;
    // Phase 1: try up to 64 deg<=1 candidates (fast deg N_m <= 2 when Möbius order divides q+-1 or q+1),
    // Phase 2: try deg h0 == 2 (general degree-2 rational map, hits every degree n within ~20 candidates!).
    let c2_cands: Vec<Fq2Elem> = {
        let mut v = vec![f.zero(), f.one()];
        for &e in elems.iter().take(6) {
            if e != f.zero() && e != f.one() {
                v.push(e);
            }
        }
        v
    };
    'search: for &c2 in &c2_cands {
        let max_c1 = if c2 == f.zero() { 8usize } else { elems.len() };
        let max_c0 = if c2 == f.zero() { 16usize } else { elems.len() };
        for (h1, h1_roots) in &h1_candidates {
            for &c1 in elems.iter().take(max_c1) {
                for &c0 in elems.iter().take(max_c0) {
                    let mut h0 = vec![c0, c1, c2];
                    p_trim(&f, &mut h0);
                    if h0.is_empty() {
                        continue;
                    }
                    let p_poly = p_sub(&f, &p_mul(&f, h1, &xq, &mut ops), &h0);
                    if p_poly.len() - 1 < n {
                        continue;
                    }
                    let candidate = if p_poly.len() - 1 == n {
                        let mon = p_monic(&f, &p_poly, &mut ops);
                        if p_is_irreducible(&f, &mon, &mut ops) {
                            Some(mon)
                        } else {
                            None
                        }
                    } else {
                        // Distinct-degree factorization up to degree n
                        let mut rem = p_monic(&f, &p_poly, &mut ops);
                        let x = vec![f.zero(), f.one()];
                        let mut cur = x.clone();
                        let mut got_n = None;
                        for d in 1..=n {
                            if rem.len() - 1 < n {
                                break;
                            }
                            cur = p_pow_mod_u128(&f, &cur, q2, &rem, &mut ops);
                            let mut g = p_gcd(&f, &p_sub(&f, &cur, &x), &rem, &mut ops);
                            if g.len() > 1 {
                                if d == 1 {
                                    // Reject P(X) with linear roots in F_{q^2}: any root -u of h_1 X^q - h_0
                                    // cancels identically from every PGL_2 relation (Joux 2013 Sec. 3.2)!
                                    break;
                                }
                                if d == n {
                                    // Require a UNIQUE irreducible factor of degree n:
                                    // if P(X) = h_1 X^q - h_0 has k >= 2 degree-n factors, every Joux relation
                                    // holds modulo all k factors simultaneously, inflating nullity to >= k!
                                    if g.len() - 1 == n && p_is_irreducible(&f, &g, &mut ops) {
                                        got_n = Some(g);
                                    }
                                    break;
                                }
                                // Strip all multiplicities of factors of degree d < n!
                                while g.len() > 1 {
                                    let (q_p, _) = p_divmod(&f, &rem, &g, &mut ops);
                                    rem = q_p;
                                    if rem.len() <= 1 {
                                        break;
                                    }
                                    g = p_gcd(&f, &rem, &g, &mut ops);
                                }
                                if rem.len() > 1 {
                                    cur = p_rem(&f, &cur, &rem, &mut ops);
                                }
                            }
                        }
                        got_n
                    };
                    if let Some(irred) = candidate {
                        // Verify gcd(h1, irred) == 1
                        if p_gcd(&f, h1, &irred, &mut ops).len() == 1 {
                            found = Some((h0, h1.clone(), h1_roots.clone(), irred));
                            break 'search;
                        }
                    }
                }
            }
        }
    }
    let (h0, h1, h1_roots, modulus) = found
        .unwrap_or_else(|| panic!("failed to construct Joux Frobenius polynomial I(X) for q={}, n={}", spec.q, spec.n));

    // Exact algebraic verification: h1(X) * X^q == h0(X) mod I(X)
    let x = vec![f.zero(), f.one()];
    let xq_mod = p_pow_mod_u128(&f, &x, spec.q as u128, &modulus, &mut ops);
    let lhs = p_mul_mod(&f, &h1, &xq_mod, &modulus, &mut ops);
    let rhs = p_rem(&f, &h0, &modulus, &mut ops);
    assert_eq!(lhs, rhs, "Frobenius representation h1*X^q == h0 mod I failed");

    // Compute exact cofactor = (q^{2n} - 1) / ell in u128
    let mut order_field = 1u128;
    for _ in 0..(2 * n) {
        order_field *= spec.q as u128;
    }
    let group_order = order_field - 1;
    assert_eq!(group_order % (spec.ell as u128), 0);
    let cofactor = group_order / (spec.ell as u128);

    // Find deterministic generic generator g of exact prime order ell (not in FB_1)
    let mut rng = SplitMix64::new(0x4a4f_5558u64 ^ ((spec.q as u64) << 16) ^ (n as u64));
    let one = vec![f.one()];
    let generator = loop {
        let mut cand = Vec::with_capacity(n);
        for _ in 0..n {
            let r0 = rng.next_range(spec.q as u64) as u32;
            let r1 = rng.next_range(spec.q as u64) as u32;
            cand.push(Fq2Elem(r0, r1));
        }
        p_trim(&f, &mut cand);
        if cand.len() <= 2 {
            continue;
        }
        let g = p_pow_mod_u128(&f, &cand, cofactor, &modulus, &mut ops);
        if g != one && g.len() > 2 {
            assert_eq!(p_pow_mod_u128(&f, &g, spec.ell as u128, &modulus, &mut ops), one);
            break g;
        }
    };

    JouxFieldRep {
        q: spec.q,
        n,
        ell: spec.ell,
        fq2: f,
        h0,
        h1,
        h1_roots,
        modulus,
        cofactor,
        generator,
    }
}

/// Recover explicit (a, b, c, d) in PGL_2(F_{q^2}) from projective coset (mu1, u0, u1, mu4).
pub fn recover_pgl2_from_coset(
    f: &Fq2,
    mu1: u32,
    u0: u32,
    u1: u32,
    mu4: u32,
    ops: &mut u64,
) -> Option<JouxCoset> {
    let q = f.q;
    let nr = f.nr;
    let det = ((mu1 as u64 * mu4 as u64 * nr as u64)
        + (u0 as u64 * u0 as u64)
        + (q as u64) * (q as u64)
        - ((nr as u64 * u1 as u64 * u1 as u64) % (q as u64)))
        % (q as u64);
    if det == 0 {
        return None;
    }
    let m1 = Fq2Elem(0, mu1);
    let m2 = Fq2Elem(u0, u1);
    let m3 = f.neg(f.frob(m2));
    let m4 = Fq2Elem(0, mu4);
    let inv2 = f.inv_table[2];

    if mu1 == 0 {
        let c = f.zero();
        let d = f.one();
        let a = f.frob(m2);
        let b1 = ((q - mu4) % q * inv2) % q;
        let b = Fq2Elem(0, b1);
        return Some(JouxCoset {
            m1,
            m2,
            m3,
            m4,
            a,
            b,
            c,
            d,
        });
    }
    // mu1 != 0: normalize by dividing by mu1 or directly solve m1 r^{q+1} + m2 r^q + m3 r + m4 = 0
    // r = r0 + r1*w => r^{q+1} = r0^2 - nr*r1^2.
    // Im(m1 r^{q+1} + m2 r^q + m3 r + m4) = mu1*(r0^2 - nr*r1^2) + 2*(u1*r0 - u0*r1) + mu4 = 0 mod q!
    let mu1_inv = f.inv_table[mu1 as usize] as u64;
    let mut r_sol = None;
    'find_r: for r0 in 0..q {
        for r1 in 0..q {
            let norm_r = ((r0 as u64) * (r0 as u64) + (q as u64) * (q as u64)
                - ((nr as u64) * (r1 as u64) * (r1 as u64)) % (q as u64))
                % (q as u64);
            let lin = (2u64 * ((u1 as u64 * r0 as u64) + (q as u64) * (q as u64)
                - ((u0 as u64 * r1 as u64) % (q as u64))))
                % (q as u64);
            let val = ((mu1 as u64) * norm_r + lin + (mu4 as u64)) % (q as u64);
            if val == 0 {
                r_sol = Some(Fq2Elem(r0, r1));
                break 'find_r;
            }
        }
    }
    let r = r_sol?;
    let c = f.one();
    let d = f.neg(r);
    // Need a^q - a = m1 = (0, mu1) => a = (0, (-mu1/2) mod q)
    let a1 = (((q - mu1) % q) as u64 * (inv2 as u64)) % (q as u64);
    let a = Fq2Elem(0, a1 as u32);
    let _ = mu1_inv;
    let b = f.sub(f.mul_c(f.frob(a), d, ops), m2);
    Some(JouxCoset {
        m1,
        m2,
        m3,
        m4,
        a,
        b,
        c,
        d,
    })
}

/// Verify exact multiplicative equality in F_{q^{2n}}^* for a Joux pinning coset:
/// h_1(X) * (cX + d) * prod_{t=0}^{q-1} ((a + t*c)X + (b + t*d)) == N_m(X) mod I(X)
pub fn verify_joux_pinning_identity(rep: &JouxFieldRep, coset: &JouxCoset, n_poly: &[Fq2Elem]) -> bool {
    let f = &rep.fq2;
    let mut ops = 0u64;
    let mut cxd = vec![coset.d, coset.c];
    p_trim(f, &mut cxd);
    let mut prod = p_mul_mod(f, &rep.h1, &cxd, &rep.modulus, &mut ops);
    for t in 0..rep.q {
        let tf = Fq2Elem(t, 0);
        let lc = f.add(coset.a, f.mul(tf, coset.c));
        let cc = f.add(coset.b, f.mul(tf, coset.d));
        let mut lin = vec![cc, lc];
        p_trim(f, &mut lin);
        prod = p_mul_mod(f, &prod, &lin, &rep.modulus, &mut ops);
    }
    let rhs = p_rem(f, n_poly, &rep.modulus, &mut ops);
    prod == rhs
}

/// Compute linear factor-base exponents on the LHS of a Joux pinning coset:
/// h1(X) * (cX + d) * prod_{t in F_q} ((a+tc)X + (b+td))
fn lhs_linear_exponents(rep: &JouxFieldRep, coset: &JouxCoset, ops: &mut u64) -> BTreeMap<usize, u64> {
    let f = &rep.fq2;
    let mut map: BTreeMap<usize, u64> = BTreeMap::new();
    for &u in &rep.h1_roots {
        *map.entry(f.idx(u)).or_insert(0) += 1;
    }
    if coset.c != f.zero() {
        let u = f.mul_c(coset.d, f.inv(coset.c), ops);
        *map.entry(f.idx(u)).or_insert(0) += 1;
    }
    for t in 0..rep.q {
        let tf = Fq2Elem(t, 0);
        let lc = f.add(coset.a, f.mul_c(tf, coset.c, ops));
        let cc = f.add(coset.b, f.mul_c(tf, coset.d, ops));
        if lc != f.zero() {
            let u = f.mul_c(cc, f.inv(lc), ops);
            *map.entry(f.idx(u)).or_insert(0) += 1;
        }
    }
    map
}

/// Sparse Gaussian elimination mod prime `ell` for homogeneous system A * v == 0 mod ell.
/// Returns (rank, nullspace_vec_if_rank_eq_ncols_minus_1, la_ops).
pub fn solve_homogeneous_sparse_mod(
    rows: &[Vec<(usize, u64)>],
    ncols: usize,
    ell: u64,
) -> (usize, Option<Vec<u64>>, u64) {
    let mut ops = 0u64;
    let mut mat: Vec<BTreeMap<usize, u64>> = rows
        .iter()
        .map(|r| {
            let mut m = BTreeMap::new();
            for &(c, v) in r {
                let vm = v % ell;
                if vm != 0 {
                    m.insert(c, vm);
                }
            }
            m
        })
        .filter(|m| !m.is_empty())
        .collect();

    let mut pivot_rows: Vec<(usize, BTreeMap<usize, u64>)> = Vec::new();
    let mut used_cols = vec![false; ncols];

    while !mat.is_empty() && pivot_rows.len() < ncols {
        // Pick minimum-weight non-empty row (Markowitz greedy sparse pivot)
        let mut best_i = None;
        let mut best_len = usize::MAX;
        for (i, row) in mat.iter().enumerate() {
            if !row.is_empty() && row.len() < best_len {
                best_len = row.len();
                best_i = Some(i);
                if best_len <= 2 {
                    break;
                }
            }
        }
        let Some(bi) = best_i else { break };
        let mut piv_row = mat.swap_remove(bi);
        let (&piv_col, &piv_val) = piv_row.iter().next().unwrap();
        let inv_p = inv_mod(piv_val, ell).unwrap();
        for v in piv_row.values_mut() {
            *v = mul_mod(*v, inv_p, ell);
            ops += 1;
        }
        used_cols[piv_col] = true;

        // Eliminate piv_col from remaining active rows
        let mut i = 0;
        while i < mat.len() {
            if let Some(factor) = mat[i].remove(&piv_col) {
                for (&c, &pv) in &piv_row {
                    if c == piv_col {
                        continue;
                    }
                    let delta = mul_mod(factor, pv, ell);
                    ops += 1;
                    let entry = mat[i].entry(c).or_insert(0);
                    *entry = sub_mod(*entry, delta, ell);
                    if *entry == 0 {
                        mat[i].remove(&c);
                    }
                }
                if mat[i].is_empty() {
                    mat.swap_remove(i);
                    continue;
                }
            }
            i += 1;
        }
        pivot_rows.push((piv_col, piv_row));
    }

    let rank = pivot_rows.len();
    if rank + 1 != ncols {
        return (rank, None, ops);
    }
    let free_col = used_cols.iter().position(|&u| !u).unwrap();
    let mut sol = vec![0u64; ncols];
    sol[free_col] = 1;
    // Back-substitute in reverse pivot order
    for (pcol, prow) in pivot_rows.iter().rev() {
        let mut acc = 0u64;
        for (&c, &v) in prow {
            if c == *pcol {
                continue;
            }
            acc = add_mod(acc, mul_mod(v, sol[c], ell), ell);
            ops += 1;
        }
        sol[*pcol] = sub_mod(0, acc, ell);
    }
    (rank, Some(sol), ops)
}

#[derive(Clone, Debug)]
pub struct JouxRelationDatabase {
    pub total_cosets: usize,
    pub smooth_relations: usize,
    pub verified_identities: usize,
    pub rank: usize,
    pub full_rank: bool,
    pub fb1_logs: Vec<u64>, // scaled by unknown nonzero constant mod ell until normalized by g
    pub fb2_bgjt: HashMap<(Fq2Elem, Fq2Elem), BgjtQuadEntry>,
    pub relgen_fq2_muls: u64,
    pub la_mod_ops: u64,
    pub setup_wall_us: u64,
}

pub fn build_joux_database(rep: &JouxFieldRep) -> JouxRelationDatabase {
    let t0 = Instant::now();
    let f = &rep.fq2;
    let q = rep.q;
    let q_sq = f.size();
    let mut fq2_muls = 0u64;

    let mut total_cosets = 0usize;
    let mut smooth_rows: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut to_verify: Vec<(JouxCoset, PolyFq2)> = Vec::new();
    let mut direct_to_verify: Vec<(Fq2Elem, PolyFq2)> = Vec::new();
    let mut fb2_bgjt: HashMap<(Fq2Elem, Fq2Elem), BgjtQuadEntry> = HashMap::new();

    // Enumerate exact projective cosets [(mu1, u0, u1, mu4)] in P^3(F_q) \ Q
    let mut u_proj = Vec::with_capacity((q + 1) as usize);
    for u1 in 0..q {
        u_proj.push((1u32, u1));
    }
    u_proj.push((0u32, 1u32));

    let mut cz_rng = SplitMix64::new(0x4247_4a54u64 ^ (q as u64));
    let q2 = (q as u128) * (q as u128);
    let x_poly = vec![f.zero(), f.one()];

    // Only compute explicit (a,b,c,d) AFTER N_m(X) is known to split linearly or form an irred quadratic!
    // And cap smooth_rows fed to LA at q_sq + 20 (still harvesting all fb2_bgjt quadratics and verifying 100% of LA rows).
    let max_la_rows = q_sq + 20;
    let nr_u64 = f.nr as u64;
    let q_u64 = q as u64;

    let mut process_coset = |mu1: u32, u0: u32, u1: u32, mu4: u32| {
        let det = ((mu1 as u64 * mu4 as u64 * nr_u64)
            + (u0 as u64 * u0 as u64)
            + q_u64 * q_u64
            - ((nr_u64 * u1 as u64 * u1 as u64) % q_u64))
            % q_u64;
        if det == 0 {
            return;
        }
        total_cosets += 1;
        let m1 = Fq2Elem(0, mu1);
        let m2 = Fq2Elem(u0, u1);
        let m3 = f.neg(f.frob(m2));
        let m4 = Fq2Elem(0, mu4);
        let m_h0 = p_mul(f, &[m2, m1], &rep.h0, &mut fq2_muls);
        let m_h1 = p_mul(f, &[m4, m3], &rep.h1, &mut fq2_muls);
        let n_poly = p_add(f, &m_h0, &m_h1);
        if n_poly.is_empty() {
            return;
        }
        let deg_n = n_poly.len() - 1;

        // Classify N_m(X) (deg <= 3) into: (a) completely linear split, or (b) (irred quad) * (deg <= 1 linear)
        let mut linear_split: Option<Vec<Fq2Elem>> = None;
        let mut quad_split: Option<(PolyFq2, Vec<Fq2Elem>)> = None;

        if deg_n <= 2 {
            if let Some(roots) = factor_deg2_linear(f, &n_poly, &mut fq2_muls) {
                linear_split = Some(roots);
            } else if deg_n == 2 {
                quad_split = Some((p_monic(f, &n_poly, &mut fq2_muls), Vec::new()));
            }
        } else if deg_n == 3 {
            let mon = p_monic(f, &n_poly, &mut fq2_muls);
            let xq2 = p_pow_mod_u128(f, &x_poly, q2, &mon, &mut fq2_muls);
            let g1 = p_gcd(f, &p_sub(f, &xq2, &x_poly), &mon, &mut fq2_muls);
            if g1.len() > 1 {
                let lin_facs = cz_split_equal_degree(f, &g1, 1, &mut cz_rng, &mut fq2_muls);
                let mut rem = mon;
                let mut roots = Vec::new();
                for lf in lin_facs {
                    let u = lf[0];
                    while rem.len() > 1 {
                        let (qp, rp) = p_divmod(f, &rem, &lf, &mut fq2_muls);
                        if rp.is_empty() {
                            roots.push(u);
                            rem = qp;
                        } else {
                            break;
                        }
                    }
                }
                if rem.len() == 1 {
                    linear_split = Some(roots);
                } else if rem.len() == 3 {
                    quad_split = Some((p_monic(f, &rem, &mut fq2_muls), roots));
                }
            }
        }

        if let Some(n_roots) = linear_split {
            if smooth_rows.len() < max_la_rows {
                let coset = recover_pgl2_from_coset(f, mu1, u0, u1, mu4, &mut fq2_muls).unwrap();
                let lhs_map = lhs_linear_exponents(rep, &coset, &mut fq2_muls);
                to_verify.push((coset, n_poly));
                let mut row_map = lhs_map;
                for u in n_roots {
                    let id = f.idx(u);
                    let cur = *row_map.get(&id).unwrap_or(&0);
                    let nv = sub_mod(cur % rep.ell, 1, rep.ell);
                    if nv == 0 {
                        row_map.remove(&id);
                    } else {
                        row_map.insert(id, nv);
                    }
                }
                let row: Vec<(usize, u64)> = row_map
                    .into_iter()
                    .map(|(k, v)| (k, v % rep.ell))
                    .filter(|&(_, v)| v != 0)
                    .collect();
                if !row.is_empty() {
                    smooth_rows.push(row);
                }
            }
        } else if let Some((monic_q, lin_cofactors)) = quad_split {
            let key = (monic_q[0], monic_q[1]);
            fb2_bgjt.entry(key).or_insert_with(|| {
                let coset = recover_pgl2_from_coset(f, mu1, u0, u1, mu4, &mut fq2_muls).unwrap();
                let mut q_map = lhs_linear_exponents(rep, &coset, &mut fq2_muls);
                for u in lin_cofactors {
                    let id = f.idx(u);
                    let cur = *q_map.get(&id).unwrap_or(&0);
                    let nv = sub_mod(cur % rep.ell, 1, rep.ell);
                    if nv == 0 {
                        q_map.remove(&id);
                    } else {
                        q_map.insert(id, nv);
                    }
                }
                let exps: Vec<(usize, u64)> = q_map
                    .into_iter()
                    .map(|(k, v)| (k, v % rep.ell))
                    .filter(|&(_, v)| v != 0)
                    .collect();
                BgjtQuadEntry {
                    quad: monic_q,
                    coset,
                    linear_exps: exps,
                }
            });
        }
    };

    // Class 1: mu1 = 0
    for &(u0, u1) in &u_proj {
        for mu4 in 0..q {
            process_coset(0, u0, u1, mu4);
        }
    }
    // Class 2: mu1 = 1
    for u0 in 0..q {
        for u1 in 0..q {
            for mu4 in 0..q {
                process_coset(1, u0, u1, mu4);
            }
        }
    }

    assert_eq!(total_cosets, (q as usize) * (q_sq + 1));

    // Also harvest exact direct Frobenius-representation relations for every u in F_{q^2}:
    // h_1(X) * (X + u)^q == h_0(X) + u^q * h_1(X) mod I(X) (degree <= 2 -> ~50% linear split!)
    for u in f.elems() {
        let uq = f.frob(u);
        let rhs_poly = p_add(f, &rep.h0, &p_scale(f, &rep.h1, uq, &mut fq2_muls));
        if rhs_poly.is_empty() || rhs_poly.len() > 3 {
            continue;
        }
        if let Some(roots) = factor_deg2_linear(f, &rhs_poly, &mut fq2_muls) {
            direct_to_verify.push((u, rhs_poly));

            let mut row_map: BTreeMap<usize, u64> = BTreeMap::new();
            for &hr in &rep.h1_roots {
                let id = f.idx(hr);
                *row_map.entry(id).or_insert(0) = add_mod(*row_map.get(&id).unwrap_or(&0), 1, rep.ell);
            }
            let uid = f.idx(u);
            *row_map.entry(uid).or_insert(0) =
                add_mod(*row_map.get(&uid).unwrap_or(&0), (rep.q as u64) % rep.ell, rep.ell);
            for r_u in roots {
                let id = f.idx(r_u);
                let cur = *row_map.get(&id).unwrap_or(&0);
                let nv = sub_mod(cur, 1, rep.ell);
                if nv == 0 {
                    row_map.remove(&id);
                } else {
                    row_map.insert(id, nv);
                }
            }
            let row: Vec<(usize, u64)> = row_map.into_iter().filter(|&(_, v)| v != 0).collect();
            if !row.is_empty() {
                smooth_rows.push(row);
            }
        }
    }

    let (rank, sol_opt, la_mod_ops) = solve_homogeneous_sparse_mod(&smooth_rows, q_sq, rep.ell);
    let setup_wall_us = t0.elapsed().as_micros() as u64;
    let full_rank = rank + 1 == q_sq;
    let fb1_logs = sol_opt.unwrap_or_else(|| vec![0u64; q_sq]);

    // Post-timing 100% exact algebraic verification of every harvested relation and nullspace solution!
    let mut verified_identities = 0usize;
    for (coset, n_poly) in &to_verify {
        assert!(
            verify_joux_pinning_identity(rep, coset, n_poly),
            "Joux pinning product identity mismatch!"
        );
        verified_identities += 1;
    }
    let mut v_ops = 0u64;
    for (u, rhs_poly) in &direct_to_verify {
        let xu_q = p_pow_mod_u128(f, &[*u, f.one()], rep.q as u128, &rep.modulus, &mut v_ops);
        let lhs_v = p_mul_mod(f, &rep.h1, &xu_q, &rep.modulus, &mut v_ops);
        let rhs_v = p_rem(f, rhs_poly, &rep.modulus, &mut v_ops);
        assert_eq!(lhs_v, rhs_v, "Direct Frobenius relation identity mismatch!");
        verified_identities += 1;
    }
    if full_rank {
        // Verify A * v == 0 mod ell on 100% of smooth relations
        for row in &smooth_rows {
            let mut acc = 0u64;
            for &(c, v) in row {
                acc = add_mod(acc, mul_mod(v, fb1_logs[c], rep.ell), rep.ell);
            }
            assert_eq!(acc, 0, "Joux LA nullspace check failed");
        }
    }

    JouxRelationDatabase {
        total_cosets,
        smooth_relations: smooth_rows.len(),
        verified_identities,
        rank,
        full_rank,
        fb1_logs,
        fb2_bgjt,
        relgen_fq2_muls: fq2_muls,
        la_mod_ops,
        setup_wall_us,
    }
}

/// Descend an element `z` in F_{q^{2n}}^* into FB_1 U FB_2^BGJT using extended-Euclidean
/// rational reconstruction on `z * g^s == a(X)/b(X) mod I(X)`.
/// Returns (unnormalized_log_of_z, trials, fq2_muls, used_bgjt_quads).
fn descend_target_joux_bgjt(
    rep: &JouxFieldRep,
    db: &JouxRelationDatabase,
    z: &[Fq2Elem],
    g_log_opt: Option<u64>,
    rng: &mut SplitMix64,
) -> (u64, usize, u64, usize) {
    let f = &rep.fq2;
    let mut ops = 0u64;
    let mut cur = z.to_vec();
    let max_half = (rep.n / 2) + 1;

    for s in 1u64..=200_000 {
        cur = p_mul_mod(f, &cur, &rep.generator, &rep.modulus, &mut ops);
        // Extended Euclidean Algorithm on (I(X), cur(X)) to inspect all midpoint convergents
        let mut r0 = rep.modulus.clone();
        let mut r1 = cur.clone();
        let mut t0: PolyFq2 = Vec::new();
        let mut t1: PolyFq2 = vec![f.one()];
        while !r1.is_empty() {
            let deg_a = r1.len().saturating_sub(1);
            let deg_b = t1.len().saturating_sub(1);
            if deg_a <= max_half && deg_b <= max_half && !t1.is_empty() {
                if let Some((a_fb1, a_fb2)) =
                    factor_into_fb1_fb2(f, &r1, &db.fb2_bgjt, rng, &mut ops)
                {
                    if let Some((b_fb1, b_fb2)) =
                        factor_into_fb1_fb2(f, &t1, &db.fb2_bgjt, rng, &mut ops)
                    {
                        let eval_log = |fb1: &[Fq2Elem], fb2: &[(Fq2Elem, Fq2Elem)]| -> u64 {
                            let mut acc = 0u64;
                            for &u in fb1 {
                                acc = add_mod(acc, db.fb1_logs[f.idx(u)], rep.ell);
                            }
                            for key in fb2 {
                                let entry = &db.fb2_bgjt[key];
                                for &(idx, e) in &entry.linear_exps {
                                    acc = add_mod(acc, mul_mod(e % rep.ell, db.fb1_logs[idx], rep.ell), rep.ell);
                                }
                            }
                            acc
                        };
                        let log_a = eval_log(&a_fb1, &a_fb2);
                        let log_b = eval_log(&b_fb1, &b_fb2);
                        // cur == a / b mod I => log(z) + s * log(g) == log(a) - log(b) mod ell
                        let diff = sub_mod(log_a, log_b, rep.ell);
                        let bgjt_used = a_fb2.len() + b_fb2.len();
                        let log_z = match g_log_opt {
                            None => {
                                // z == g, so (s + 1) * log(g) == diff mod ell
                                let s1 = (s + 1) % rep.ell;
                                if s1 == 0 || diff == 0 {
                                    // retry if unlucky
                                    let (q_p, r2) = p_divmod(f, &r0, &r1, &mut ops);
                                    let t2 = p_sub(f, &t0, &p_mul(f, &q_p, &t1, &mut ops));
                                    r0 = r1;
                                    r1 = r2;
                                    t0 = t1;
                                    t1 = t2;
                                    continue;
                                }
                                mul_mod(diff, inv_mod(s1, rep.ell).unwrap(), rep.ell)
                            }
                            Some(g_log) => {
                                let sg = mul_mod(s % rep.ell, g_log, rep.ell);
                                sub_mod(diff, sg, rep.ell)
                            }
                        };
                        return (log_z, s as usize, ops, bgjt_used);
                    }
                }
            }
            let (q_p, r2) = p_divmod(f, &r0, &r1, &mut ops);
            let t2 = p_sub(f, &t0, &p_mul(f, &q_p, &t1, &mut ops));
            r0 = r1;
            r1 = r2;
            t0 = t1;
            t1 = t2;
        }
    }
    panic!("descend_target_joux_bgjt exceeded trial budget");
}

/// Matched W=16 Pollard rho in F_{q^{2n}}^* subgroup of prime order ell.
pub fn pollard_rho_fq2n(
    rep: &JouxFieldRep,
    target: &[Fq2Elem],
    width: usize,
    seed: u64,
) -> (u64, u64, u64) {
    let t0 = Instant::now();
    let f = &rep.fq2;
    let ell = rep.ell;
    let mut rng = SplitMix64::new(seed);
    let mut ext_muls = 0u64;
    let mut dummy_ops = 0u64;

    for _restart in 0..32 {
        let mut steps_a = Vec::with_capacity(width);
        let mut steps_b = Vec::with_capacity(width);
        let mut steps_p = Vec::with_capacity(width);
        for _ in 0..width {
            let a = rng.next_range(ell);
            let b = rng.next_range(ell);
            let ga = p_pow_mod_u128(f, &rep.generator, a as u128, &rep.modulus, &mut dummy_ops);
            let hb = p_pow_mod_u128(f, target, b as u128, &rep.modulus, &mut dummy_ops);
            let s = p_mul_mod(f, &ga, &hb, &rep.modulus, &mut dummy_ops);
            steps_a.push(a);
            steps_b.push(b);
            steps_p.push(s);
        }

        let pick_idx = |elem: &[Fq2Elem]| -> usize {
            let mut h = 0x517c_c1b7_2722_0a95u64;
            for &c in elem {
                h = h.wrapping_mul(0x1000_0000_01b3) ^ ((c.0 as u64) << 16 | c.1 as u64);
            }
            ((h ^ (h >> 32)) as usize) % width
        };

        let a0 = rng.next_range(ell);
        let b0 = rng.next_range(ell);
        let ga0 = p_pow_mod_u128(f, &rep.generator, a0 as u128, &rep.modulus, &mut dummy_ops);
        let hb0 = p_pow_mod_u128(f, target, b0 as u128, &rep.modulus, &mut dummy_ops);
        let start = p_mul_mod(f, &ga0, &hb0, &rep.modulus, &mut dummy_ops);

        let mut x = start.clone();
        let mut xa = a0;
        let mut xb = b0;
        let mut y = start;
        let mut ya = a0;
        let mut yb = b0;

        let mut power = 1u64;
        let mut lam = 1u64;
        // Brent cycle detection (saves ~25% steps vs Floyd!)
        loop {
            if power == lam {
                x = y.clone();
                xa = ya;
                xb = yb;
                power <<= 1;
                lam = 0;
            }
            let idx = pick_idx(&y);
            y = p_mul_mod(f, &y, &steps_p[idx], &rep.modulus, &mut dummy_ops);
            ya = add_mod(ya, steps_a[idx], ell);
            yb = add_mod(yb, steps_b[idx], ell);
            ext_muls += 1;
            lam += 1;
            if x == y {
                let db = sub_mod(yb, xb, ell);
                if db != 0 {
                    let da = sub_mod(xa, ya, ell);
                    let k = mul_mod(da, inv_mod(db, ell).unwrap(), ell);
                    return (k, ext_muls, t0.elapsed().as_micros() as u64);
                }
                break;
            }
        }
    }
    panic!("pollard_rho_fq2n failed to converge");
}

#[derive(Clone, Debug)]
pub struct PanelAFieldResult {
    pub q: u32,
    pub n: usize,
    pub fb1_size: usize,
    pub ell: u64,
    pub ell_bits: u32,
    pub total_cosets: usize,
    pub smooth_relations: usize,
    pub verified_identities: usize,
    pub rank: usize,
    pub full_rank: bool,
    pub fb2_bgjt_size: usize,
    pub joux_solves: usize,
    pub joux_verified: usize,
    pub rho_solves: usize,
    pub rho_verified: usize,
    pub joux_cold_ext_mul_equiv: f64,
    pub joux_per_target_ext_mul_equiv: f64,
    pub rho_mean_ext_muls: f64,
    pub joux_cold_wall_us: f64,
    pub rho_mean_wall_us: f64,
    pub ops_speedup_vs_rho: f64,
    pub wall_speedup_vs_rho: f64,
    pub bgjt_quads_used_in_descent: usize,
}

pub fn run_panel_a_field_glog(
    rep: &JouxFieldRep,
    db: &JouxRelationDatabase,
    rng: &mut SplitMix64,
) -> (u64, usize, u64, usize) {
    descend_target_joux_bgjt(rep, db, &rep.generator, None, rng)
}

pub fn run_panel_a_field(
    spec: &JouxFieldSpec,
    targets_per_field: usize,
    rho_width: usize,
    target_rng: &mut SplitMix64,
    rho_rng: &mut SplitMix64,
) -> (JouxFieldRep, JouxRelationDatabase, PanelAFieldResult) {
    let rep = find_joux_field_rep(spec);
    let db = build_joux_database(&rep);
    assert!(db.full_rank, "Joux database not full rank for q={}, n={}", spec.q, spec.n);

    let t_g = Instant::now();
    let (g_log, _g_trials, g_ops, g_bgjt) =
        descend_target_joux_bgjt(&rep, &db, &rep.generator, None, target_rng);
    let g_wall_us = t_g.elapsed().as_micros() as u64;
    let inv_g_log = inv_mod(g_log, rep.ell).unwrap();

    let mut joux_verified = 0usize;
    let mut rho_verified = 0usize;
    let mut target_ops_sum = 0u64;
    let mut target_wall_sum = 0u64;
    let mut rho_ops_sum = 0u64;
    let mut rho_wall_sum = 0u64;
    let mut bgjt_quads_total = g_bgjt;
    let mut dummy_ops = 0u64;

    for _ in 0..targets_per_field {
        let k_true = 1 + target_rng.next_range(rep.ell - 1);
        let h = p_pow_mod_u128(&rep.fq2, &rep.generator, k_true as u128, &rep.modulus, &mut dummy_ops);

        let tj = Instant::now();
        let (h_log, _trials, h_ops, h_bgjt) =
            descend_target_joux_bgjt(&rep, &db, &h, Some(g_log), target_rng);
        let k_rec = mul_mod(h_log, inv_g_log, rep.ell);
        let j_us = tj.elapsed().as_micros() as u64;
        let check = p_pow_mod_u128(&rep.fq2, &rep.generator, k_rec as u128, &rep.modulus, &mut dummy_ops);
        assert_eq!(check, h, "Joux+BGJT DLP verification failed!");
        assert_eq!(k_rec, k_true);
        joux_verified += 1;
        target_ops_sum += h_ops;
        target_wall_sum += j_us;
        bgjt_quads_total += h_bgjt;

        let rho_seed = rho_rng.next_u64();
        let (k_rho, r_ops, r_us) = pollard_rho_fq2n(&rep, &h, rho_width, rho_seed);
        let r_check =
            p_pow_mod_u128(&rep.fq2, &rep.generator, k_rho as u128, &rep.modulus, &mut dummy_ops);
        assert_eq!(r_check, h, "Pollard rho F_q2n verification failed!");
        assert_eq!(k_rho, k_true);
        rho_verified += 1;
        rho_ops_sum += r_ops;
        rho_wall_sum += r_us;
    }

    let n2 = (rep.n * rep.n) as f64;
    let mean_target_fq2_ops = (target_ops_sum as f64) / (targets_per_field as f64);
    let setup_equiv = (db.relgen_fq2_muls as f64 + db.la_mod_ops as f64 + g_ops as f64) / n2;
    let per_target_equiv = mean_target_fq2_ops / n2;
    let cold_equiv = setup_equiv + per_target_equiv;
    let rho_mean_ops = (rho_ops_sum as f64) / (targets_per_field as f64);
    let joux_cold_wall_us = (db.setup_wall_us + g_wall_us) as f64
        + (target_wall_sum as f64) / (targets_per_field as f64);
    let rho_mean_wall_us = (rho_wall_sum as f64) / (targets_per_field as f64);

    let res = PanelAFieldResult {
        q: rep.q,
        n: rep.n,
        fb1_size: rep.fq2.size(),
        ell: rep.ell,
        ell_bits: 64 - rep.ell.leading_zeros(),
        total_cosets: db.total_cosets,
        smooth_relations: db.smooth_relations,
        verified_identities: db.verified_identities,
        rank: db.rank,
        full_rank: db.full_rank,
        fb2_bgjt_size: db.fb2_bgjt.len(),
        joux_solves: targets_per_field,
        joux_verified,
        rho_solves: targets_per_field,
        rho_verified,
        joux_cold_ext_mul_equiv: cold_equiv,
        joux_per_target_ext_mul_equiv: per_target_equiv,
        rho_mean_ext_muls: rho_mean_ops,
        joux_cold_wall_us,
        rho_mean_wall_us,
        ops_speedup_vs_rho: rho_mean_ops / cold_equiv.max(1e-9),
        wall_speedup_vs_rho: rho_mean_wall_us / joux_cold_wall_us.max(1e-9),
        bgjt_quads_used_in_descent: bgjt_quads_total,
    };
    (rep, db, res)
}

#[derive(Clone, Debug)]
pub struct PanelBFieldResult {
    pub q: u32,
    pub n: usize,
    pub ell: u64,
    pub quadratics_tested: usize,
    pub linear_system_solved: usize,
    pub mult_identity_verified: usize,
    pub dlog_consistency_verified: usize,
}

/// Independent 4x4 F_q linear-system BGJT degree-2 -> degree-1 descent solver & verifier.
pub fn run_panel_b_field(
    rep: &JouxFieldRep,
    db: &JouxRelationDatabase,
    g_log: u64,
    quadratics_per_field: usize,
    rng: &mut SplitMix64,
) -> PanelBFieldResult {
    let f = &rep.fq2;
    let q = rep.q;
    let q_u64 = q as u64;
    let inv_g_log = inv_mod(g_log, rep.ell).unwrap();
    let mut keys: Vec<(Fq2Elem, Fq2Elem)> = db.fb2_bgjt.keys().copied().collect();
    keys.sort();
    // Deterministic Fisher-Yates shuffle
    for i in (1..keys.len()).rev() {
        let j = rng.next_range((i + 1) as u64) as usize;
        keys.swap(i, j);
    }
    let take_n = quadratics_per_field.min(keys.len());

    // 4 basis vectors for (mu1, u0, u1, mu4) over F_q:
    let basis_m = [
        (Fq2Elem(0, 1), Fq2Elem(0, 0), Fq2Elem(0, 0), Fq2Elem(0, 0)),
        (Fq2Elem(0, 0), Fq2Elem(1, 0), Fq2Elem(q - 1, 0), Fq2Elem(0, 0)),
        (Fq2Elem(0, 0), Fq2Elem(0, 1), Fq2Elem(0, 1), Fq2Elem(0, 0)),
        (Fq2Elem(0, 0), Fq2Elem(0, 0), Fq2Elem(0, 0), Fq2Elem(0, 1)),
    ];
    let mut dummy_ops = 0u64;
    let basis_polys: Vec<PolyFq2> = basis_m
        .iter()
        .map(|&(m1, m2, m3, m4)| {
            let a = p_mul(f, &[m2, m1], &rep.h0, &mut dummy_ops);
            let b = p_mul(f, &[m4, m3], &rep.h1, &mut dummy_ops);
            p_add(f, &a, &b)
        })
        .collect();

    let mut linear_system_solved = 0usize;
    let mut mult_identity_verified = 0usize;
    let mut dlog_consistency_verified = 0usize;

    for &key in keys.iter().take(take_n) {
        let q_poly = vec![key.0, key.1, f.one()];
        // Build 4x4 matrix over F_q for N_m(X) == 0 mod Q(X)
        let mut mat = [[0u64; 4]; 4];
        for col in 0..4 {
            let rem = p_rem(f, &basis_polys[col], &q_poly, &mut dummy_ops);
            let r0 = if !rem.is_empty() { rem[0] } else { f.zero() };
            let r1 = if rem.len() > 1 { rem[1] } else { f.zero() };
            mat[0][col] = r0.0 as u64;
            mat[1][col] = r0.1 as u64;
            mat[2][col] = r1.0 as u64;
            mat[3][col] = r1.1 as u64;
        }
        // RREF over F_q
        let mut pivs = Vec::new();
        let mut r = 0usize;
        for col in 0..4 {
            let mut piv = None;
            for (i, row) in mat.iter().enumerate().skip(r) {
                if row[col] != 0 {
                    piv = Some(i);
                    break;
                }
            }
            let Some(p_i) = piv else { continue };
            mat.swap(r, p_i);
            let inv_p = f.inv_table[mat[r][col] as usize] as u64;
            for v in &mut mat[r] {
                *v = (*v * inv_p) % q_u64;
            }
            let piv_row = mat[r];
            for (i, row) in mat.iter_mut().enumerate() {
                if i != r && row[col] != 0 {
                    let fac = row[col];
                    for (cell, &pv) in row.iter_mut().zip(piv_row.iter()) {
                        let sub = (fac * pv) % q_u64;
                        *cell = (*cell + q_u64 - sub) % q_u64;
                    }
                }
            }
            pivs.push(col);
            r += 1;
        }
        let free: Vec<usize> = (0..4).filter(|c| !pivs.contains(c)).collect();
        let mut solved_coset = None;
        for &fv in &free {
            let mut vec4 = [0u64; 4];
            vec4[fv] = 1;
            for (ri, &pc) in pivs.iter().enumerate() {
                vec4[pc] = (q_u64 - mat[ri][fv]) % q_u64;
            }
            if let Some(coset) = recover_pgl2_from_coset(
                f,
                vec4[0] as u32,
                vec4[1] as u32,
                vec4[2] as u32,
                vec4[3] as u32,
                &mut dummy_ops,
            ) {
                solved_coset = Some(coset);
                break;
            }
        }
        let coset = solved_coset.expect("BGJT 4x4 F_q linear system failed on BGJT-image quadratic");
        linear_system_solved += 1;

        let n_poly = p_add(
            f,
            &p_mul(f, &[coset.m2, coset.m1], &rep.h0, &mut dummy_ops),
            &p_mul(f, &[coset.m4, coset.m3], &rep.h1, &mut dummy_ops),
        );
        let (quot, rem) = p_divmod(f, &n_poly, &q_poly, &mut dummy_ops);
        assert!(rem.is_empty() && !quot.is_empty() && quot.len() <= 2, "N_m/Q must have degree <= 1");
        assert!(verify_joux_pinning_identity(rep, &coset, &n_poly));
        mult_identity_verified += 1;

        // Independent cryptographic dlog check: Q(X)^{cofactor} == g^{cofactor * (raw_log / g_log)} in F_{q^{2n}}^*
        let mut lhs_exps = lhs_linear_exponents(rep, &coset, &mut dummy_ops);
        if quot.len() == 2 {
            // Subtract linear cofactor (X + u) where quot = lc * (X + u)
            let u = f.mul(quot[0], f.inv(quot[1]));
            let id = f.idx(u);
            let cur = *lhs_exps.get(&id).unwrap_or(&0);
            let nv = sub_mod(cur % rep.ell, 1, rep.ell);
            if nv == 0 {
                lhs_exps.remove(&id);
            } else {
                lhs_exps.insert(id, nv);
            }
        }
        let mut raw_log = 0u64;
        for (idx, e) in lhs_exps {
            raw_log = add_mod(raw_log, mul_mod(e % rep.ell, db.fb1_logs[idx], rep.ell), rep.ell);
        }
        let cof_mod = (rep.cofactor % (rep.ell as u128)) as u64;
        let k_q = mul_mod(mul_mod(raw_log, inv_g_log, rep.ell), cof_mod, rep.ell);
        let q_proj = p_pow_mod_u128(f, &q_poly, rep.cofactor, &rep.modulus, &mut dummy_ops);
        let g_kq = p_pow_mod_u128(f, &rep.generator, k_q as u128, &rep.modulus, &mut dummy_ops);
        assert_eq!(q_proj, g_kq, "BGJT discrete-log consistency check failed!");
        dlog_consistency_verified += 1;
    }

    PanelBFieldResult {
        q: rep.q,
        n: rep.n,
        ell: rep.ell,
        quadratics_tested: take_n,
        linear_system_solved,
        mult_identity_verified,
        dlog_consistency_verified,
    }
}

// ============================================================================
// 5. Prime-Field Elliptic Curves E(F_p), Shanks-Mestre Point Counting, S_3
// ============================================================================

#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub bits: u32,
    pub trace: i64,
    pub generator: EcPoint,
}

impl EcCurve {
    pub fn on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let rhs = self.rhs(x);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    #[inline]
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => {
                if y == 0 {
                    EcPoint::Aff(x, 0)
                } else {
                    EcPoint::Aff(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (p, EcPoint::Inf) => p,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Exact Semaev S_3(x1, x2, x3) mod p.
    #[inline]
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let dx = sub_mod(x1, x2, p);
        let c2 = mul_mod(dx, dx, p);
        let s12 = add_mod(x1, x2, p);
        let p12 = mul_mod(x1, x2, p);
        let b2 = add_mod(self.b, self.b, p);
        let c1_inner = add_mod(mul_mod(s12, add_mod(p12, self.a, p), p), b2, p);
        let c1 = sub_mod(0, add_mod(c1_inner, c1_inner, p), p);
        let pma = sub_mod(p12, self.a, p);
        let b4 = add_mod(b2, b2, p);
        let c0 = sub_mod(mul_mod(pma, pma, p), mul_mod(b4, s12, p), p);
        let x3_2 = mul_mod(x3, x3, p);
        add_mod(add_mod(mul_mod(c2, x3_2, p), mul_mod(c1, x3, p), p), c0, p)
    }
}

/// Fast Shanks-Mestre BSGS point order finder for E(F_p) on prime p (12..24b).
/// Returns Some(r) if #E(F_p) = r is prime and r != p (non-anomalous).
fn check_prime_order_shanks_mestre(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, EcPoint)> {
    let tmp = EcCurve {
        p,
        a,
        b,
        order: 0,
        bits: 64 - p.leading_zeros(),
        trace: 0,
        generator: EcPoint::Inf,
    };
    let h_bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(h_bound);
    let hi = p + 1 + h_bound;
    let m = ((2 * h_bound) as f64).sqrt().ceil() as u64 + 1;

    // Pick a random point P on E(F_p)
    let pt = loop {
        let x = rng.next_range(p);
        let r = tmp.rhs(x);
        if let Some(y) = sqrt_mod_p(r, p) {
            if y != 0 {
                break EcPoint::Aff(x, y);
            }
        }
    };

    // Baby steps: j*P for j in 0..=m (store x-coordinate -> j)
    let mut table: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity((m as usize) + 2);
    let mut cur = EcPoint::Inf;
    for j in 0..=m {
        match cur {
            EcPoint::Inf => {}
            EcPoint::Aff(x, y) => {
                table.entry(x).or_default().push((y, j));
            }
        }
        cur = tmp.add(cur, pt);
    }

    let step = tmp.scalar_mul(m, pt);
    let mut candidates = Vec::new();
    let k_max = (2 * h_bound) / m + 2;
    let mut base = tmp.scalar_mul(lo, pt);
    for k in 0..=k_max {
        match base {
            EcPoint::Inf => {
                let n = lo + k * m;
                if n >= lo && n <= hi {
                    candidates.push(n);
                }
            }
            EcPoint::Aff(x, y) => {
                if let Some(list) = table.get(&x) {
                    for &(jy, j) in list {
                        if jy == y {
                            let n = (lo + k * m).saturating_sub(j);
                            if n >= lo && n <= hi && tmp.scalar_mul(n, pt) == EcPoint::Inf {
                                candidates.push(n);
                            }
                        } else if add_mod(jy, y, p) == 0 {
                            let n = lo + k * m + j;
                            if n >= lo && n <= hi && tmp.scalar_mul(n, pt) == EcPoint::Inf {
                                candidates.push(n);
                            }
                        }
                    }
                }
            }
        }
        base = tmp.add(base, step);
    }
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() != 1 {
        return None;
    }
    let order = candidates[0];
    if order == p || !is_prime_u64(order) {
        return None;
    }
    // Double-check with a second independent random point Q
    for _ in 0..2 {
        let q_pt = loop {
            let x = rng.next_range(p);
            if let Some(y) = sqrt_mod_p(tmp.rhs(x), p) {
                if y != 0 {
                    break EcPoint::Aff(x, y);
                }
            }
        };
        if tmp.scalar_mul(order, q_pt) != EcPoint::Inf {
            return None;
        }
    }
    Some((order, pt))
}

pub fn generate_cold_prime_order_curves(bits_list: &[u32], seed: u64) -> Vec<EcCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut curves = Vec::with_capacity(bits_list.len());
    for &bits in bits_list {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let curve = 'find_curve: loop {
            let p = (lo + rng.next_range(hi - lo + 1)) | 1;
            if !is_prime_u64(p) {
                continue;
            }
            for _ in 0..8 {
                let a = 1 + rng.next_range(p - 1);
                let b = 1 + rng.next_range(p - 1);
                let disc = add_mod(
                    mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p),
                    mul_mod(27, mul_mod(b, b, p), p),
                    p,
                );
                if disc == 0 {
                    continue;
                }
                if let Some((order, g)) = check_prime_order_shanks_mestre(p, a, b, &mut rng) {
                    let trace = (p as i64) + 1 - (order as i64);
                    break 'find_curve EcCurve {
                        p,
                        a,
                        b,
                        order,
                        bits,
                        trace,
                        generator: g,
                    };
                }
            }
        };
        curves.push(curve);
    }
    curves
}

// ============================================================================
// 6. Panel C: Prime-Field n=1 Frobenius, Binomial vs Dense P_B(x), PGL_2 Null
// ============================================================================

#[derive(Clone, Debug)]
pub struct BinomialCollapseRow {
    pub q: u32,
    pub nonzero_monomials: usize,
    pub total_possible_monomials: usize,
    pub support_density: f64,
    pub exact_xq_minus_x: bool,
}

#[derive(Clone, Debug)]
pub struct PanelCCurveResult {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
    pub frob_probes: usize,
    pub frob_fixed_count: usize,
    pub mean_pb_density_contiguous: f64,
    pub mean_pb_density_random: f64,
    pub pb_density_128: f64,
    pub pgl2_probes: usize,
    pub pgl2_systematic_relations: usize,
    pub pgl2_cardinality_preserved: usize,
    pub pgl2_fb_hits: usize,
    pub pgl2_fb_expected: f64,
    pub pgl2_fb_z: f64,
    pub s3_base_hits: usize,
    pub s3_pinned_hits: usize,
    pub s3_yield_ratio: f64,
    pub s3_verified_roots: usize,
}

#[derive(Clone, Debug)]
pub struct PanelCResult {
    pub binomial_rows: Vec<BinomialCollapseRow>,
    pub curves: Vec<PanelCCurveResult>,
    pub total_frob_probes: usize,
    pub total_frob_fixed: usize,
    pub mean_pb_density_all: f64,
    pub mean_pb_density_128: f64,
    pub total_pgl2_probes: usize,
    pub total_pgl2_systematic_relations: usize,
    pub total_pgl2_cardinality_preserved: usize,
    pub pooled_pgl2_fb_hits: usize,
    pub pooled_pgl2_fb_expected: f64,
    pub pooled_pgl2_fb_z: f64,
    pub max_band_pgl2_fb_abs_z: f64,
    pub total_s3_base_hits: usize,
    pub total_s3_pinned_hits: usize,
    pub pooled_s3_yield_ratio: f64,
    pub total_s3_verified_roots: usize,
}

fn poly_mul_linear_mod_p(roots: &[u64], p: u64) -> Vec<u64> {
    // Expand prod_{b in roots} (X - b) mod p
    let mut poly = vec![1u64];
    for &b in roots {
        let neg_b = sub_mod(0, b % p, p);
        let mut next = vec![0u64; poly.len() + 1];
        for (i, &c) in poly.iter().enumerate() {
            next[i] = add_mod(next[i], mul_mod(c, neg_b, p), p);
            next[i + 1] = add_mod(next[i + 1], c, p);
        }
        poly = next;
    }
    poly
}

pub fn run_panel_c(cfg: &SeedsConfig, curves: &[EcCurve]) -> PanelCResult {
    // 1. Exact binomial collapse prod_{t in F_q} (X + t) == X^q - X over F_q
    let mut binomial_rows = Vec::new();
    for &q in &cfg.panel_c_binomial_primes {
        let roots: Vec<u64> = (0..q as u64).collect();
        let poly = poly_mul_linear_mod_p(&roots, q as u64);
        let nz = poly.iter().filter(|&&c| c != 0).count();
        let exact = poly.len() == (q as usize + 1)
            && poly[q as usize] == 1
            && poly[1] == (q as u64 - 1)
            && nz == 2;
        assert!(exact, "Binomial collapse X^q - X failed for q={q}");
        binomial_rows.push(BinomialCollapseRow {
            q,
            nonzero_monomials: nz,
            total_possible_monomials: q as usize + 1,
            support_density: (nz as f64) / ((q as usize + 1) as f64),
            exact_xq_minus_x: exact,
        });
    }

    let mut frob_rng = SplitMix64::new(cfg.stream_panel_c_frob);
    let mut sp_rng = SplitMix64::new(cfg.stream_panel_c_sparsity);
    let mut pgl_rng = SplitMix64::new(cfg.stream_panel_c_pgl2);

    let mut curve_rows = Vec::with_capacity(curves.len());
    let mut total_frob_probes = 0usize;
    let mut total_frob_fixed = 0usize;
    let mut all_pb_densities = Vec::new();
    let mut pb_densities_128 = Vec::new();

    let mut total_pgl2_probes = 0usize;
    let mut total_pgl2_sys = 0usize;
    let mut total_pgl2_card = 0usize;
    let mut pooled_hits = 0usize;
    let mut pooled_exp = 0.0f64;
    let mut pooled_var = 0.0f64;
    let mut band_stats: BTreeMap<u32, (usize, f64, f64)> = BTreeMap::new();

    let mut total_s3_base = 0usize;
    let mut total_s3_pin = 0usize;
    let mut total_s3_roots = 0usize;

    for curve in curves {
        let p = curve.p;
        // C1: n=1 Frobenius triviality Frob_p(x) == x mod p
        let mut fixed = 0usize;
        for _ in 0..cfg.panel_c_frob_probes {
            let x = frob_rng.next_range(p);
            if pow_mod(x, p, p) == x {
                fixed += 1;
            }
        }
        assert_eq!(fixed, cfg.panel_c_frob_probes);
        let hasse = (2.0 * (p as f64).sqrt()).floor() as i64;
        assert!(curve.trace.abs() <= hasse && curve.order != p);
        total_frob_probes += cfg.panel_c_frob_probes;
        total_frob_fixed += fixed;

        // Collect valid EC x-coordinates (contiguous from x=0 upward)
        let max_need = ((curve.order as f64).sqrt().floor() as usize).max(160);
        let mut contig_xs = Vec::with_capacity(max_need);
        let mut contig_pts = Vec::with_capacity(max_need);
        let mut x_scan = 0u64;
        while contig_xs.len() < max_need && x_scan < p {
            if let Some(y) = sqrt_mod_p(curve.rhs(x_scan), p) {
                contig_xs.push(x_scan);
                contig_pts.push(EcPoint::Aff(x_scan, y));
            }
            x_scan += 1;
        }
        let mut rand_xs = Vec::with_capacity(128);
        let mut rand_seen = std::collections::HashSet::new();
        while rand_xs.len() < 128 {
            let x = sp_rng.next_range(p);
            if !rand_seen.contains(&x) && sqrt_mod_p(curve.rhs(x), p).is_some() {
                rand_seen.insert(x);
                rand_xs.push(x);
            }
        }

        // C2: Dense vanishing polynomial P_B(x) = prod_{b in B} (x - b)
        let mut contig_d = Vec::new();
        let mut rand_d = Vec::new();
        let mut d_128 = 0.0f64;
        for &sz in &cfg.panel_c_vanishing_sizes {
            let pc = poly_mul_linear_mod_p(&contig_xs[..sz], p);
            let dc = (pc.iter().filter(|&&c| c != 0).count() as f64) / ((sz + 1) as f64);
            contig_d.push(dc);
            all_pb_densities.push(dc);

            let pr = poly_mul_linear_mod_p(&rand_xs[..sz], p);
            let dr = (pr.iter().filter(|&&c| c != 0).count() as f64) / ((sz + 1) as f64);
            rand_d.push(dr);
            all_pb_densities.push(dr);

            if sz == 128 {
                d_128 = 0.5 * (dc + dr);
                pb_densities_128.push(d_128);
            }
        }
        let mean_contig = contig_d.iter().sum::<f64>() / (contig_d.len() as f64);
        let mean_rand = rand_d.iter().sum::<f64>() / (rand_d.len() as f64);

        // C3a: PGL_2(F_p) Möbius pinning probes: cardinality preservation, zero systematic group relations, uniform FB hit rate
        let fb_len = (curve.order as f64).sqrt().floor() as usize;
        let fb_set: std::collections::HashSet<u64> = contig_xs[..fb_len].iter().copied().collect();
        let mut card_ok = 0usize;
        let mut sys_rels = 0usize;
        let mut fb_hits = 0usize;
        let mut non_pole_trials = 0usize;

        let mobius_sample = &contig_xs[..16];
        for _ in 0..cfg.panel_c_pgl2_probes {
            let (ma, mb, mc, md) = loop {
                let a = pgl_rng.next_range(p);
                let b = pgl_rng.next_range(p);
                let c = pgl_rng.next_range(p);
                let d = pgl_rng.next_range(p);
                if sub_mod(mul_mod(a, d, p), mul_mod(b, c, p), p) != 0 {
                    break (a, b, c, d);
                }
            };
            // Verify injectivity / cardinality preservation on non-pole sample
            let mut img = std::collections::HashSet::with_capacity(16);
            let mut non_poles = 0usize;
            for &x in mobius_sample {
                let den = add_mod(mul_mod(mc, x, p), md, p);
                if den != 0 {
                    non_poles += 1;
                    let num = add_mod(mul_mod(ma, x, p), mb, p);
                    img.insert(mul_mod(num, inv_mod(den, p).unwrap(), p));
                }
            }
            if img.len() == non_poles {
                card_ok += 1;
            }
            // Check whether phi induces a systematic EC group relation: all 16 Mobius images stay on-curve
            // AND their canonical lifts sum to the identity O (in F_{q^{2n}}^*, PGL_2 pinning maps every
            // translate X+t into an exact multiplicative group identity!).
            if img.len() == 16 {
                let mut sum_pt = EcPoint::Inf;
                let mut all_ok = true;
                for &xi in &img {
                    if let Some(yi) = sqrt_mod_p(curve.rhs(xi), p) {
                        let y_can = yi.min(p - yi);
                        sum_pt = curve.add(sum_pt, EcPoint::Aff(xi, y_can));
                    } else {
                        all_ok = false;
                        break;
                    }
                }
                if all_ok && sum_pt == EcPoint::Inf {
                    sys_rels += 1;
                }
            }

            // Uniform factor-base hit test for phi(x(Q))
            let k_q = 1 + pgl_rng.next_range(curve.order - 1);
            if let EcPoint::Aff(xq, _) = curve.scalar_mul(k_q, curve.generator) {
                let den = add_mod(mul_mod(mc, xq, p), md, p);
                if den != 0 {
                    non_pole_trials += 1;
                    let num = add_mod(mul_mod(ma, xq, p), mb, p);
                    let y_img = mul_mod(num, inv_mod(den, p).unwrap(), p);
                    if fb_set.contains(&y_img) {
                        fb_hits += 1;
                    }
                }
            }
        }
        let prob_hit = (fb_len as f64) / (p as f64);
        let exp_hits = (non_pole_trials as f64) * prob_hit;
        let var_hits = exp_hits * (1.0 - prob_hit);
        let z_curve = if var_hits > 0.0 {
            (fb_hits as f64 - exp_hits) / var_hits.sqrt()
        } else {
            0.0
        };
        pooled_hits += fb_hits;
        pooled_exp += exp_hits;
        pooled_var += var_hits;
        let bs = band_stats.entry(curve.bits).or_insert((0, 0.0, 0.0));
        bs.0 += fb_hits;
        bs.1 += exp_hits;
        bs.2 += var_hits;

        total_pgl2_probes += cfg.panel_c_pgl2_probes;
        total_pgl2_sys += sys_rels;
        total_pgl2_card += card_ok;

        // C3b: S_3 2-split yield over original factor base B_s vs PGL_2(F_p)-pinned factor base phi(B_s)
        let bs_len = (((curve.order as f64) / 4.0).sqrt().floor() as usize)
            .max(12)
            .min(contig_pts.len());
        let base_pts = &contig_pts[..bs_len];
        // Pick a fresh PGL_2(F_p) map and form equal-cardinality pinned curve base phi(B) \cap E(F_p)
        let (pa, pb, pc, pd) = loop {
            let a = pgl_rng.next_range(p);
            let b = pgl_rng.next_range(p);
            let c = pgl_rng.next_range(p);
            let d = pgl_rng.next_range(p);
            if sub_mod(mul_mod(a, d, p), mul_mod(b, c, p), p) != 0 {
                break (a, b, c, d);
            }
        };
        let mut pinned_pts = Vec::with_capacity(bs_len);
        let mut pinned_seen = std::collections::HashSet::with_capacity(bs_len);
        let mut x_raw = 0u64;
        while pinned_pts.len() < bs_len && x_raw < p {
            let den = add_mod(mul_mod(pc, x_raw, p), pd, p);
            if den != 0 {
                let xi = mul_mod(add_mod(mul_mod(pa, x_raw, p), pb, p), inv_mod(den, p).unwrap(), p);
                if !pinned_seen.contains(&xi) {
                    if let Some(yi) = sqrt_mod_p(curve.rhs(xi), p) {
                        pinned_seen.insert(xi);
                        pinned_pts.push(EcPoint::Aff(xi, yi));
                    }
                }
            }
            x_raw += 1;
        }
        // Build exact B+B lookup tables for base_pts and pinned_pts
        let build_pair_set = |pts: &[EcPoint]| -> HashMap<u64, (u64, u64)> {
            let mut map = HashMap::with_capacity(pts.len() * pts.len());
            for i in 0..pts.len() {
                let EcPoint::Aff(xi, _) = pts[i] else { continue };
                for j in i..pts.len() {
                    let EcPoint::Aff(xj, _) = pts[j] else { continue };
                    if let EcPoint::Aff(xs, _) = curve.add(pts[i], pts[j]) {
                        map.entry(xs).or_insert((xi, xj));
                    }
                    if i != j {
                        if let EcPoint::Aff(xd, _) = curve.add(pts[i], curve.neg(pts[j])) {
                            map.entry(xd).or_insert((xi, xj));
                        }
                    }
                }
            }
            map
        };
        let base_map = build_pair_set(base_pts);
        let pinned_map = build_pair_set(&pinned_pts);

        let mut base_hits = 0usize;
        let mut pin_hits = 0usize;
        let mut s3_verified = 0usize;
        for _ in 0..cfg.panel_c_s3_targets {
            let k_q = 1 + pgl_rng.next_range(curve.order - 1);
            if let EcPoint::Aff(xq, _) = curve.scalar_mul(k_q, curve.generator) {
                if let Some(&(x1, x2)) = base_map.get(&xq) {
                    assert_eq!(curve.semaev_s3(x1, x2, xq), 0, "S_3 root verification failed!");
                    base_hits += 1;
                    s3_verified += 1;
                }
                if let Some(&(x1, x2)) = pinned_map.get(&xq) {
                    assert_eq!(curve.semaev_s3(x1, x2, xq), 0, "Pinned S_3 root verification failed!");
                    pin_hits += 1;
                    s3_verified += 1;
                }
            }
        }
        total_s3_base += base_hits;
        total_s3_pin += pin_hits;
        total_s3_roots += s3_verified;

        curve_rows.push(PanelCCurveResult {
            bits: curve.bits,
            p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            trace: curve.trace,
            frob_probes: cfg.panel_c_frob_probes,
            frob_fixed_count: fixed,
            mean_pb_density_contiguous: mean_contig,
            mean_pb_density_random: mean_rand,
            pb_density_128: d_128,
            pgl2_probes: cfg.panel_c_pgl2_probes,
            pgl2_systematic_relations: sys_rels,
            pgl2_cardinality_preserved: card_ok,
            pgl2_fb_hits: fb_hits,
            pgl2_fb_expected: exp_hits,
            pgl2_fb_z: z_curve,
            s3_base_hits: base_hits,
            s3_pinned_hits: pin_hits,
            s3_yield_ratio: (pin_hits as f64) / (base_hits.max(1) as f64),
            s3_verified_roots: s3_verified,
        });
    }

    let pooled_z = (pooled_hits as f64 - pooled_exp) / pooled_var.sqrt();
    let max_band_abs_z = band_stats
        .values()
        .map(|&(h, e, v)| ((h as f64 - e) / v.sqrt()).abs())
        .fold(0.0f64, f64::max);

    PanelCResult {
        binomial_rows,
        curves: curve_rows,
        total_frob_probes,
        total_frob_fixed,
        mean_pb_density_all: all_pb_densities.iter().sum::<f64>() / (all_pb_densities.len() as f64),
        mean_pb_density_128: pb_densities_128.iter().sum::<f64>() / (pb_densities_128.len() as f64),
        total_pgl2_probes,
        total_pgl2_systematic_relations: total_pgl2_sys,
        total_pgl2_cardinality_preserved: total_pgl2_card,
        pooled_pgl2_fb_hits: pooled_hits,
        pooled_pgl2_fb_expected: pooled_exp,
        pooled_pgl2_fb_z: pooled_z,
        max_band_pgl2_fb_abs_z: max_band_abs_z,
        total_s3_base_hits: total_s3_base,
        total_s3_pinned_hits: total_s3_pin,
        pooled_s3_yield_ratio: (total_s3_pin as f64) / (total_s3_base.max(1) as f64),
        total_s3_verified_roots: total_s3_roots,
    }
}

// ============================================================================
// 7. Panel D: Cold Prime-Order E(F_p) W=16 <-1>-Pollard Rho vs m=2 S_3 IC
// ============================================================================

/// W=16 <-1>-negation-map Pollard rho on prime-order E(F_p) with Brent cycle detection.
pub fn pollard_rho_ec_negmap(
    curve: &EcCurve,
    target: EcPoint,
    width: usize,
    seed: u64,
) -> (u64, u64, u64) {
    let t0 = Instant::now();
    let r = curve.order;
    let p = curve.p;
    let mut rng = SplitMix64::new(seed);
    let mut group_ops = 0u64;

    let canonicalize = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64, bool) {
        match pt {
            EcPoint::Inf => (EcPoint::Inf, a, b, false),
            EcPoint::Aff(x, y) => {
                if y > p - y {
                    (EcPoint::Aff(x, p - y), sub_mod(0, a, r), sub_mod(0, b, r), true)
                } else {
                    (EcPoint::Aff(x, y), a, b, false)
                }
            }
        }
    };

    for _restart in 0..64 {
        let mut sa = Vec::with_capacity(width);
        let mut sb = Vec::with_capacity(width);
        let mut sp = Vec::with_capacity(width);
        for _ in 0..width {
            let a = rng.next_range(r);
            let b = rng.next_range(r);
            let pt = curve.add(curve.scalar_mul(a, curve.generator), curve.scalar_mul(b, target));
            sa.push(a);
            sb.push(b);
            sp.push(pt);
        }

        let pick = |pt: EcPoint| -> usize {
            match pt {
                EcPoint::Inf => 0,
                EcPoint::Aff(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 48) as usize) % width,
            }
        };

        let a0 = rng.next_range(r);
        let b0 = rng.next_range(r);
        let p0 = curve.add(curve.scalar_mul(a0, curve.generator), curve.scalar_mul(b0, target));
        let (mut x, mut xa, mut xb, _) = canonicalize(p0, a0, b0);
        let (mut y, mut ya, mut yb) = (x, xa, xb);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (16.0 * (r as f64).sqrt()).ceil() as u64 + 256;
        let mut local_steps = 0u64;
        while local_steps < max_steps {
            if power == lam {
                x = y;
                xa = ya;
                xb = yb;
                power <<= 1;
                lam = 0;
            }
            let idx = pick(y);
            let ny = curve.add(y, sp[idx]);
            let nya = add_mod(ya, sa[idx], r);
            let nyb = add_mod(yb, sb[idx], r);
            let (cy, cya, cyb, flipped) = canonicalize(ny, nya, nyb);
            group_ops += 1;
            if flipped && pick(cy) == idx {
                // Memoryless Wiener-Zuccherato / GLV fruitless 2-cycle escape: F(P) = canon(2*P)
                let dbl = curve.add(y, y);
                let (dy, dya, dyb, _) = canonicalize(dbl, add_mod(ya, ya, r), add_mod(yb, yb, r));
                y = dy;
                ya = dya;
                yb = dyb;
                group_ops += 1;
            } else {
                y = cy;
                ya = cya;
                yb = cyb;
            }
            local_steps += 1;
            lam += 1;
            if x == y {
                let db = sub_mod(yb, xb, r);
                if db != 0 {
                    let da = sub_mod(xa, ya, r);
                    let k = mul_mod(da, inv_mod(db, r).unwrap(), r);
                    if curve.scalar_mul(k, curve.generator) == target {
                        return (k, group_ops, t0.elapsed().as_micros() as u64);
                    }
                }
                break;
            }
        }
    }
    panic!("pollard_rho_ec_negmap failed to converge on p={}", curve.p);
}

/// Cold optimal m=2 Semaev S_3 Index Calculus on prime-order E(F_p).
/// Factor base B of size ceil(r^{1/3}) (unknown logs!), B+B pair table, S_3(x1,x2,xR)==0 verification,
/// and exact sparse Gaussian elimination mod r to recover k.
pub fn semaev_s3_m2_ic(
    curve: &EcCurve,
    target: EcPoint,
    seed: u64,
) -> (u64, u64, u64, u64, usize) {
    let t0 = Instant::now();
    let p = curve.p;
    let r = curve.order;
    let mut rng = SplitMix64::new(seed);
    let fb_size = ((r as f64).cbrt().ceil() as usize).max(12);

    // Cold factor base: smallest valid x-coordinates on E(F_p)
    let mut fb_pts = Vec::with_capacity(fb_size);
    let mut x_scan = 0u64;
    while fb_pts.len() < fb_size && x_scan < p {
        if let Some(y) = sqrt_mod_p(curve.rhs(x_scan), p) {
            if y != 0 {
                fb_pts.push(EcPoint::Aff(x_scan, y));
            }
        }
        x_scan += 1;
    }
    let b_len = fb_pts.len();

    // Precompute B + B pair table: x -> (i, j, is_sub)
    let mut table: HashMap<u64, (usize, usize, bool)> = HashMap::with_capacity(b_len * b_len);
    let mut group_ops = 0u64;
    for i in 0..b_len {
        for j in i..b_len {
            let s = curve.add(fb_pts[i], fb_pts[j]);
            group_ops += 1;
            if let EcPoint::Aff(xs, _) = s {
                table.entry(xs).or_insert((i, j, false));
            }
            if i != j {
                let d = curve.add(fb_pts[i], curve.neg(fb_pts[j]));
                group_ops += 1;
                if let EcPoint::Aff(xd, _) = d {
                    table.entry(xd).or_insert((i, j, true));
                }
            }
        }
    }

    // Collect b_len + 3 relations (just above b_len + 1 rank threshold) by random walk R = [a]G + [b]Q
    let target_rels = b_len + 3;
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(target_rels);
    let mut s3_verified = 0usize;

    // Fast additive step walk (1 EC add per trial!)
    let mut a = 1 + rng.next_range(r - 1);
    let mut b = 1 + rng.next_range(r - 1);
    let mut cur = curve.add(curve.scalar_mul(a, curve.generator), curve.scalar_mul(b, target));
    let da = 1 + rng.next_range(r - 1);
    let db = 1 + rng.next_range(r - 1);
    let step_pt = curve.add(curve.scalar_mul(da, curve.generator), curve.scalar_mul(db, target));

    while rows.len() < target_rels {
        cur = curve.add(cur, step_pt);
        a = add_mod(a, da, r);
        b = add_mod(b, db, r);
        group_ops += 1;
        if let EcPoint::Aff(xr, _) = cur {
            if let Some(&(i, j, is_sub)) = table.get(&xr) {
                let EcPoint::Aff(xi, _) = fb_pts[i] else { continue };
                let EcPoint::Aff(xj, _) = fb_pts[j] else { continue };
                // Verify exact algebraic S_3(x_i, x_j, x_R) == 0 mod p!
                assert_eq!(curve.semaev_s3(xi, xj, xr), 0, "Panel D S_3 relation failed!");
                s3_verified += 1;

                let rhs_pt = if is_sub {
                    curve.add(fb_pts[i], curve.neg(fb_pts[j]))
                } else {
                    curve.add(fb_pts[i], fb_pts[j])
                };
                let sign = if rhs_pt == cur {
                    1u64
                } else {
                    assert_eq!(curve.neg(rhs_pt), cur);
                    r - 1
                };
                // Equation: sign * (log P_i +- log P_j) - b * k - a * 1 == 0 mod r
                // Unknowns: [log P_0 .. log P_{b_len-1}, k, const_1] (ncols = b_len + 2)
                let mut m: BTreeMap<usize, u64> = BTreeMap::new();
                *m.entry(i).or_insert(0) = add_mod(*m.get(&i).unwrap_or(&0), sign, r);
                let c_j = if is_sub { sub_mod(0, sign, r) } else { sign };
                *m.entry(j).or_insert(0) = add_mod(*m.get(&j).unwrap_or(&0), c_j, r);
                m.insert(b_len, sub_mod(0, b, r));
                m.insert(b_len + 1, sub_mod(0, a, r));
                let row: Vec<(usize, u64)> = m.into_iter().filter(|&(_, v)| v != 0).collect();
                rows.push(row);
            }
        }
    }

    // Solve homogeneous system of size (b_len + 10) x (b_len + 2) mod r; if rank < b_len + 1, add more rels
    let ncols = b_len + 2;
    let mut total_la_ops = 0u64;
    loop {
        let (rank, sol_opt, la_ops) = solve_homogeneous_sparse_mod(&rows, ncols, r);
        total_la_ops += la_ops;
        if rank + 1 == ncols {
            let sol = sol_opt.unwrap();
            let c1 = sol[b_len + 1];
            if c1 != 0 {
                let k_rec = mul_mod(sol[b_len], inv_mod(c1, r).unwrap(), r);
                assert_eq!(
                    curve.scalar_mul(k_rec, curve.generator),
                    target,
                    "Panel D m=2 S_3 IC verification failed!"
                );
                return (
                    k_rec,
                    group_ops,
                    total_la_ops,
                    t0.elapsed().as_micros() as u64,
                    s3_verified,
                );
            }
        }
        // Add 8 more relations if rank was deficient (rare!)
        let want = rows.len() + 8;
        while rows.len() < want {
            cur = curve.add(cur, step_pt);
            a = add_mod(a, da, r);
            b = add_mod(b, db, r);
            group_ops += 1;
            if let EcPoint::Aff(xr, _) = cur {
                if let Some(&(i, j, is_sub)) = table.get(&xr) {
                    let EcPoint::Aff(xi, _) = fb_pts[i] else { continue };
                    let EcPoint::Aff(xj, _) = fb_pts[j] else { continue };
                    assert_eq!(curve.semaev_s3(xi, xj, xr), 0);
                    s3_verified += 1;
                    let rhs_pt = if is_sub {
                        curve.add(fb_pts[i], curve.neg(fb_pts[j]))
                    } else {
                        curve.add(fb_pts[i], fb_pts[j])
                    };
                    let sign = if rhs_pt == cur { 1u64 } else { r - 1 };
                    let mut m: BTreeMap<usize, u64> = BTreeMap::new();
                    *m.entry(i).or_insert(0) = add_mod(*m.get(&i).unwrap_or(&0), sign, r);
                    let c_j = if is_sub { sub_mod(0, sign, r) } else { sign };
                    *m.entry(j).or_insert(0) = add_mod(*m.get(&j).unwrap_or(&0), c_j, r);
                    m.insert(b_len, sub_mod(0, b, r));
                    m.insert(b_len + 1, sub_mod(0, a, r));
                    let row: Vec<(usize, u64)> = m.into_iter().filter(|&(_, v)| v != 0).collect();
                    rows.push(row);
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct PanelDCurveResult {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub rho_solves: usize,
    pub rho_verified: usize,
    pub rho_mean_ops: f64,
    pub rho_mean_wall_us: f64,
    pub s3_ic_solves: usize,
    pub s3_ic_verified: usize,
    pub s3_ic_group_ops: f64,
    pub s3_ic_la_ops: f64,
    pub s3_ic_wall_us: f64,
    pub s3_ic_verified_roots: usize,
    pub s3_loss_factor_vs_rho: f64,
}

pub fn run_panel_d(cfg: &SeedsConfig, curves: &[EcCurve]) -> Vec<PanelDCurveResult> {
    let mut tgt_rng = SplitMix64::new(cfg.stream_panel_d_targets);
    let mut rho_rng = SplitMix64::new(cfg.stream_panel_d_rho);
    let mut s3_rng = SplitMix64::new(cfg.stream_panel_d_s3);

    let mut out = Vec::with_capacity(curves.len());
    for curve in curves {
        let mut rho_ops = 0u64;
        let mut rho_wall = 0u64;
        let mut rho_ver = 0usize;
        for _ in 0..cfg.panel_d_rho_targets {
            let k_true = 1 + tgt_rng.next_range(curve.order - 1);
            let q_pt = curve.scalar_mul(k_true, curve.generator);
            let (k_rec, ops, wall) =
                pollard_rho_ec_negmap(curve, q_pt, cfg.panel_d_rho_width, rho_rng.next_u64());
            assert_eq!(k_rec, k_true);
            assert_eq!(curve.scalar_mul(k_rec, curve.generator), q_pt);
            rho_ops += ops;
            rho_wall += wall;
            rho_ver += 1;
        }

        let mut s3_gops = 0u64;
        let mut s3_laops = 0u64;
        let mut s3_wall = 0u64;
        let mut s3_ver = 0usize;
        let mut s3_roots = 0usize;
        for _ in 0..cfg.panel_d_s3_targets {
            let k_true = 1 + tgt_rng.next_range(curve.order - 1);
            let q_pt = curve.scalar_mul(k_true, curve.generator);
            let (k_rec, gops, laops, wall, roots) =
                semaev_s3_m2_ic(curve, q_pt, s3_rng.next_u64());
            assert_eq!(k_rec, k_true);
            assert_eq!(curve.scalar_mul(k_rec, curve.generator), q_pt);
            s3_gops += gops;
            s3_laops += laops;
            s3_wall += wall;
            s3_ver += 1;
            s3_roots += roots;
        }

        let rho_mean_ops = (rho_ops as f64) / (cfg.panel_d_rho_targets as f64);
        let s3_mean_gops = (s3_gops as f64) / (cfg.panel_d_s3_targets as f64);
        out.push(PanelDCurveResult {
            bits: curve.bits,
            p: curve.p,
            order: curve.order,
            rho_solves: cfg.panel_d_rho_targets,
            rho_verified: rho_ver,
            rho_mean_ops,
            rho_mean_wall_us: (rho_wall as f64) / (cfg.panel_d_rho_targets as f64),
            s3_ic_solves: cfg.panel_d_s3_targets,
            s3_ic_verified: s3_ver,
            s3_ic_group_ops: s3_mean_gops,
            s3_ic_la_ops: (s3_laops as f64) / (cfg.panel_d_s3_targets as f64),
            s3_ic_wall_us: (s3_wall as f64) / (cfg.panel_d_s3_targets as f64),
            s3_ic_verified_roots: s3_roots,
            s3_loss_factor_vs_rho: s3_mean_gops / rho_mean_ops.max(1e-9),
        });
    }
    out
}

// ============================================================================
// 8. Unit Tests (fast & exact, < 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fq2_arithmetic_and_sqrt() {
        for &q in &[5u32, 7, 11, 13, 17, 19] {
            let f = Fq2::new(q);
            let mut ops = 0u64;
            for e in f.elems() {
                if e != f.zero() {
                    let inv = f.inv(e);
                    assert_eq!(f.mul(e, inv), f.one());
                }
                let sq = f.mul(e, e);
                let rt = f.sqrt(sq, &mut ops).expect("square must have sqrt");
                assert_eq!(f.mul(rt, rt), sq);
                // Frobenius is involution on F_{q^2}
                assert_eq!(f.frob(f.frob(e)), e);
            }
        }
    }

    #[test]
    fn test_binomial_collapse_exact_xq_minus_x() {
        for &q in &[5u32, 7, 11, 13, 17, 19] {
            let roots: Vec<u64> = (0..q as u64).collect();
            let poly = poly_mul_linear_mod_p(&roots, q as u64);
            assert_eq!(poly.len(), q as usize + 1);
            assert_eq!(poly[q as usize], 1);
            assert_eq!(poly[1], q as u64 - 1);
            assert_eq!(poly.iter().filter(|&&c| c != 0).count(), 2);
        }
    }

    #[test]
    fn test_joux_pinning_and_bgjt_descent_q7_n8() {
        let spec = JouxFieldSpec {
            q: 7,
            n: 8,
            ell: 169553,
        };
        let mut trng = SplitMix64::new(12345);
        let mut rrng = SplitMix64::new(67890);
        let (rep, db, res) = run_panel_a_field(&spec, 2, 16, &mut trng, &mut rrng);
        assert!(res.full_rank);
        assert_eq!(res.joux_verified, 2);
        assert_eq!(res.rho_verified, 2);
        assert_eq!(res.total_cosets, 7 * (49 + 1));

        let (g_log, _, _, _) = descend_target_joux_bgjt(&rep, &db, &rep.generator, None, &mut trng);
        let pb = run_panel_b_field(&rep, &db, g_log, 10, &mut trng);
        assert_eq!(pb.linear_system_solved, 10);
        assert_eq!(pb.mult_identity_verified, 10);
        assert_eq!(pb.dlog_consistency_verified, 10);
    }

    #[test]
    fn test_cold_ec_curve_semaev_s3_and_solvers() {
        let curves = generate_cold_prime_order_curves(&[12, 14], 2026122599);
        assert_eq!(curves.len(), 2);
        for c in &curves {
            assert!(is_prime_u64(c.order));
            assert_ne!(c.order, c.p);
            assert_eq!(c.scalar_mul(c.order, c.generator), EcPoint::Inf);
            let p1 = c.scalar_mul(17, c.generator);
            let p2 = c.scalar_mul(43, c.generator);
            let p3 = c.add(p1, p2);
            if let (EcPoint::Aff(x1, _), EcPoint::Aff(x2, _), EcPoint::Aff(x3, _)) = (p1, p2, p3) {
                assert_eq!(c.semaev_s3(x1, x2, x3), 0);
            }
            let target = c.scalar_mul(311 % c.order, c.generator);
            let (k_rho, _, _) = pollard_rho_ec_negmap(c, target, 16, 42);
            assert_eq!(c.scalar_mul(k_rho, c.generator), target);
            let (k_s3, _, _, _, roots) = semaev_s3_m2_ic(c, target, 99);
            assert_eq!(c.scalar_mul(k_s3, c.generator), target);
            assert!(roots > 0);
        }
    }
}
