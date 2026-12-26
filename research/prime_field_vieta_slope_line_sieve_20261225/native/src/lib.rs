#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Minimal JSON Seed Loader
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
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub streams: BTreeMap<String, u64>,
    pub panel1a_curve_bits: Vec<u32>,
    pub panel1a_m2_targets_per_curve: usize,
    pub panel1a_m2_l_sqrt_factor: f64,
    pub panel1a_m3_max_bits: u32,
    pub panel1a_m3_max_l: u64,
    pub panel1a_m3_l_factor: f64,
    pub panel1b_safe_prime_bits: Vec<u32>,
    pub panel1b_rho_walk_width: usize,
    pub panel2_curve_bits: Vec<u32>,
    pub panel2_m2_targets_per_curve: usize,
    pub panel2_m2_l_sqrt_factor: f64,
    pub panel2_m3_max_l: u64,
    pub panel2_m3_l_cbrt_factor: f64,
    pub panel2_hist_bins: usize,
    pub panel2_small_mb_m_max: u64,
    pub panel2_small_mb_b_max: i64,
    pub panel3_curve_bits: Vec<u32>,
    pub panel3_ic_l_sqrt_factor: f64,
    pub panel3_rho_walk_width: usize,
    pub panel3_rho_targets_per_curve: usize,
}

#[derive(Clone, Debug)]
enum JsonVal {
    Str(String),
    Num(f64),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
    Bool,
    Null,
}

struct JsonParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> JsonParser<'a> {
    fn new(s: &'a str) -> Self {
        Self {
            bytes: s.as_bytes(),
            pos: 0,
        }
    }

    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn parse_val(&mut self) -> Result<JsonVal, String> {
        self.skip_ws();
        if self.pos >= self.bytes.len() {
            return Err("unexpected EOF".into());
        }
        match self.bytes[self.pos] {
            b'"' => self.parse_str().map(JsonVal::Str),
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b't' => {
                self.expect_lit(b"true")?;
                Ok(JsonVal::Bool)
            }
            b'f' => {
                self.expect_lit(b"false")?;
                Ok(JsonVal::Bool)
            }
            b'n' => {
                self.expect_lit(b"null")?;
                Ok(JsonVal::Null)
            }
            _ => self.parse_num(),
        }
    }

    fn expect_lit(&mut self, lit: &[u8]) -> Result<(), String> {
        if self.bytes[self.pos..].starts_with(lit) {
            self.pos += lit.len();
            Ok(())
        } else {
            Err("invalid JSON literal".into())
        }
    }

    fn parse_str(&mut self) -> Result<String, String> {
        if self.bytes[self.pos] != b'"' {
            return Err("expected '\"'".into());
        }
        self.pos += 1;
        let mut out = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            self.pos += 1;
            if b == b'"' {
                return Ok(out);
            }
            if b == b'\\' && self.pos < self.bytes.len() {
                let esc = self.bytes[self.pos];
                self.pos += 1;
                match esc {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'n' => out.push('\n'),
                    b't' => out.push('\t'),
                    _ => out.push(esc as char),
                }
            } else {
                out.push(b as char);
            }
        }
        Err("unterminated string".into())
    }

    fn parse_num(&mut self) -> Result<JsonVal, String> {
        let start = self.pos;
        if self.pos < self.bytes.len() && self.bytes[self.pos] == b'-' {
            self.pos += 1;
        }
        while self.pos < self.bytes.len()
            && (self.bytes[self.pos].is_ascii_digit()
                || self.bytes[self.pos] == b'.'
                || self.bytes[self.pos] == b'e'
                || self.bytes[self.pos] == b'E'
                || self.bytes[self.pos] == b'+'
                || self.bytes[self.pos] == b'-')
        {
            self.pos += 1;
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos])
            .map_err(|_| "invalid utf8 in number")?;
        let v = s.parse::<f64>().map_err(|e| format!("bad number {s}: {e}"))?;
        Ok(JsonVal::Num(v))
    }

    fn parse_arr(&mut self) -> Result<JsonVal, String> {
        self.pos += 1;
        let mut arr = Vec::new();
        loop {
            self.skip_ws();
            if self.pos >= self.bytes.len() {
                return Err("unterminated array".into());
            }
            if self.bytes[self.pos] == b']' {
                self.pos += 1;
                return Ok(JsonVal::Arr(arr));
            }
            arr.push(self.parse_val()?);
            self.skip_ws();
            if self.pos < self.bytes.len() && self.bytes[self.pos] == b',' {
                self.pos += 1;
            } else if self.pos < self.bytes.len() && self.bytes[self.pos] == b']' {
                self.pos += 1;
                return Ok(JsonVal::Arr(arr));
            } else {
                return Err("expected ',' or ']'".into());
            }
        }
    }

    fn parse_obj(&mut self) -> Result<JsonVal, String> {
        self.pos += 1;
        let mut map = BTreeMap::new();
        loop {
            self.skip_ws();
            if self.pos >= self.bytes.len() {
                return Err("unterminated object".into());
            }
            if self.bytes[self.pos] == b'}' {
                self.pos += 1;
                return Ok(JsonVal::Obj(map));
            }
            let key = self.parse_str()?;
            self.skip_ws();
            if self.pos >= self.bytes.len() || self.bytes[self.pos] != b':' {
                return Err("expected ':'".into());
            }
            self.pos += 1;
            let val = self.parse_val()?;
            map.insert(key, val);
            self.skip_ws();
            if self.pos < self.bytes.len() && self.bytes[self.pos] == b',' {
                self.pos += 1;
            } else if self.pos < self.bytes.len() && self.bytes[self.pos] == b'}' {
                self.pos += 1;
                return Ok(JsonVal::Obj(map));
            } else {
                return Err("expected ',' or '}'".into());
            }
        }
    }
}

fn j_obj(v: &JsonVal) -> Result<&BTreeMap<String, JsonVal>, String> {
    match v {
        JsonVal::Obj(m) => Ok(m),
        _ => Err("expected object".into()),
    }
}

fn j_str(m: &BTreeMap<String, JsonVal>, k: &str) -> Result<String, String> {
    match m.get(k) {
        Some(JsonVal::Str(s)) => Ok(s.clone()),
        _ => Err(format!("missing string key {k}")),
    }
}

fn j_f64(m: &BTreeMap<String, JsonVal>, k: &str) -> Result<f64, String> {
    match m.get(k) {
        Some(JsonVal::Num(x)) => Ok(*x),
        _ => Err(format!("missing numeric key {k}")),
    }
}

fn j_u64(m: &BTreeMap<String, JsonVal>, k: &str) -> Result<u64, String> {
    Ok(j_f64(m, k)?.round() as u64)
}

fn j_u32_vec(m: &BTreeMap<String, JsonVal>, k: &str) -> Result<Vec<u32>, String> {
    match m.get(k) {
        Some(JsonVal::Arr(a)) => a
            .iter()
            .map(|x| match x {
                JsonVal::Num(v) => Ok(v.round() as u32),
                _ => Err(format!("non-number in {k}")),
            })
            .collect(),
        _ => Err(format!("missing array key {k}")),
    }
}

impl SeedConfig {
    pub fn from_json_str(text: &str) -> Result<Self, String> {
        let mut p = JsonParser::new(text);
        let root_val = p.parse_val()?;
        let root = j_obj(&root_val)?;
        let streams_obj = j_obj(root.get("streams").ok_or("missing streams")?)?;
        let mut streams = BTreeMap::new();
        for (k, v) in streams_obj {
            if let JsonVal::Num(x) = v {
                streams.insert(k.clone(), x.round() as u64);
            }
        }
        let p1a = j_obj(root.get("panel1a_params").ok_or("missing panel1a_params")?)?;
        let p1b = j_obj(root.get("panel1b_params").ok_or("missing panel1b_params")?)?;
        let p2 = j_obj(root.get("panel2_params").ok_or("missing panel2_params")?)?;
        let p3 = j_obj(root.get("panel3_params").ok_or("missing panel3_params")?)?;
        Ok(Self {
            study_id: j_str(root, "study_id")?,
            master_seed: j_u64(root, "master_seed")?,
            streams,
            panel1a_curve_bits: j_u32_vec(root, "panel1a_curve_bits")?,
            panel1a_m2_targets_per_curve: j_u64(p1a, "m2_targets_per_curve")? as usize,
            panel1a_m2_l_sqrt_factor: j_f64(p1a, "m2_l_sqrt_factor")?,
            panel1a_m3_max_bits: j_u64(p1a, "m3_max_bits")? as u32,
            panel1a_m3_max_l: j_u64(p1a, "m3_max_l")?,
            panel1a_m3_l_factor: j_f64(p1a, "m3_l_factor")?,
            panel1b_safe_prime_bits: j_u32_vec(root, "panel1b_safe_prime_bits")?,
            panel1b_rho_walk_width: j_u64(p1b, "rho_walk_width")? as usize,
            panel2_curve_bits: j_u32_vec(root, "panel2_curve_bits")?,
            panel2_m2_targets_per_curve: j_u64(p2, "m2_targets_per_curve")? as usize,
            panel2_m2_l_sqrt_factor: j_f64(p2, "m2_l_sqrt_factor")?,
            panel2_m3_max_l: j_u64(p2, "m3_max_l")?,
            panel2_m3_l_cbrt_factor: j_f64(p2, "m3_l_cbrt_factor")?,
            panel2_hist_bins: j_u64(p2, "hist_bins")? as usize,
            panel2_small_mb_m_max: j_u64(p2, "small_mb_m_max")?,
            panel2_small_mb_b_max: j_f64(p2, "small_mb_b_max")?.round() as i64,
            panel3_curve_bits: j_u32_vec(root, "panel3_curve_bits")?,
            panel3_ic_l_sqrt_factor: j_f64(p3, "ic_l_sqrt_factor")?,
            panel3_rho_walk_width: j_u64(p3, "rho_walk_width")? as usize,
            panel3_rho_targets_per_curve: j_u64(p3, "rho_targets_per_curve")? as usize,
        })
    }

    pub fn stream(&self, name: &str) -> u64 {
        *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing seed stream {name}"))
    }
}

// ============================================================================
// 2. Exact Prime-Field Arithmetic, Operation Counter & Primality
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
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn mul_mod_c(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.fmul += 1;
    mul_mod(a, b, p)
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

pub fn pow_mod_c(mut base: u64, mut exp: u64, p: u64, c: &mut OpCounter) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod_c(res, base, p, c);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_c(base, base, p, c);
        }
    }
    res
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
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

#[inline]
pub fn inv_mod_c(a: u64, p: u64, c: &mut OpCounter) -> Option<u64> {
    c.finv += 1;
    inv_mod(a, p)
}

/// Montgomery batch inversion: replaces `n` inversions with `1` inversion and `3*(n-1)` multiplications.
pub fn batch_inv_c(vals: &[u64], p: u64, c: &mut OpCounter) -> Vec<u64> {
    let n = vals.len();
    if n == 0 {
        return Vec::new();
    }
    let mut prefix = vec![0u64; n];
    let mut acc = 1u64;
    for i in 0..n {
        prefix[i] = acc;
        if vals[i] != 0 {
            acc = mul_mod_c(acc, vals[i], p, c);
        }
    }
    let mut inv_acc = inv_mod_c(acc, p, c).expect("batch_inv nonzero product");
    let mut out = vec![0u64; n];
    for i in (0..n).rev() {
        if vals[i] != 0 {
            out[i] = mul_mod_c(inv_acc, prefix[i], p, c);
            inv_acc = mul_mod_c(inv_acc, vals[i], p, c);
        }
    }
    out
}

/// Fast binary Jacobi symbol (a / n) for odd n > 1.
pub fn jacobi(mut a: u64, mut n: u64) -> i32 {
    a %= n;
    let mut res = 1i32;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if tz & 1 == 1 {
            let n8 = n & 7;
            if n8 == 3 || n8 == 5 {
                res = -res;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            res = -res;
        }
        a %= n;
    }
    if n == 1 {
        res
    } else {
        0
    }
}

/// Exact Tonelli-Shanks square root mod odd prime p, counting every field multiplication.
pub fn sqrt_mod_c(n: u64, p: u64, c: &mut OpCounter) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if p & 3 == 3 {
        let r = pow_mod_c(n, (p + 1) >> 2, p, c);
        if mul_mod_c(r, r, p, c) == n {
            return Some(r);
        } else {
            return None;
        }
    }
    // Check Euler criterion
    let leg = pow_mod_c(n, (p - 1) >> 1, p, c);
    if leg != 1 {
        return None;
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    // Find deterministic quadratic non-residue z (not counted per-call in real impl,
    // wait: in real Tonelli-Shanks z is a curve constant; precompute via Jacobi so we only count TS work!)
    let mut z = 2u64;
    while jacobi(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c_val = pow_mod_c(z, q, p, c);
    let mut t = pow_mod_c(n, q, p, c);
    let mut r = pow_mod_c(n, (q + 1) >> 1, p, c);
    while t != 1 {
        let mut i = 1u32;
        let mut t2i = mul_mod_c(t, t, p, c);
        while t2i != 1 {
            t2i = mul_mod_c(t2i, t2i, p, c);
            i += 1;
        }
        let mut b = c_val;
        for _ in 0..(m - i - 1) {
            b = mul_mod_c(b, b, p, c);
        }
        m = i;
        c_val = mul_mod_c(b, b, p, c);
        t = mul_mod_c(t, c_val, p, c);
        r = mul_mod_c(r, b, p, c);
    }
    Some(r)
}

pub fn sqrt_mod_fast(n: u64, p: u64) -> Option<u64> {
    let mut dummy = OpCounter::default();
    sqrt_mod_c(n, p, &mut dummy)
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

// ============================================================================
// 3. Short-Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + A x + B
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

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

    pub fn add_c(&self, p1: Point, p2: Point, c: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let x1_2 = mul_mod_c(x1, x1, p, c);
                    let num = add_mod(add_mod(add_mod(x1_2, x1_2, p), x1_2, p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = inv_mod_c(den, p, c).expect("2y != 0");
                    let lam = mul_mod_c(num, inv, p, c);
                    let lam2 = mul_mod_c(lam, lam, p, c);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, c), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = inv_mod_c(den, p, c).expect("x2 != x1");
                    let lam = mul_mod_c(num, inv, p, c);
                    let lam2 = mul_mod_c(lam, lam, p, c);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, c), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut c = OpCounter::default();
        self.add_c(p1, p2, &mut c)
    }

    pub fn mul_scalar_c(&self, mut k: u64, mut base: Point, c: &mut OpCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_c(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_c(base, base, c);
            }
        }
        acc
    }

    pub fn mul_scalar(&self, k: u64, base: Point) -> Point {
        let mut c = OpCounter::default();
        self.mul_scalar_c(k, base, &mut c)
    }

    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut total = 1i64; // point at infinity
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let ax = mul_mod(a, x, p);
            let rhs = add_mod(add_mod(x3, ax, p), b, p);
            let j = if rhs == 0 { 0 } else { jacobi(rhs, p) };
            total += 1 + (j as i64);
        }
        total as u64
    }

    /// Generate a deterministic synthetic prime-order curve of exact bit-length `bits`
    /// with generic nonzero A, B (j != 0, 1728) and verified generator G.
    pub fn generate_prime_order(bits: u32, rng: &mut SplitMix64) -> Self {
        let lo = 1u64 << (bits - 1);
        let hi = 1u64 << bits;
        let span = hi - lo;
        loop {
            let mut p = lo + rng.gen_range(span);
            p |= 1;
            if p < 11 || !is_prime_u64(p) {
                continue;
            }
            for _ in 0..24 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                let a3 = mul_mod(mul_mod(a, a, p), a, p);
                let b2 = mul_mod(b, b, p);
                let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
                if disc == 0 {
                    continue;
                }
                let n = Self::count_points_exact(p, a, b);
                if n <= 3 || n == p || !is_prime_u64(n) {
                    continue;
                }
                // Find generator G
                let mut g = Point::Inf;
                for x in 1..p {
                    let x2 = mul_mod(x, x, p);
                    let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
                    if rhs != 0 && jacobi(rhs, p) == 1 {
                        if let Some(y) = sqrt_mod_fast(rhs, p) {
                            g = Point::Aff(x, y);
                            break;
                        }
                    }
                }
                if g == Point::Inf {
                    continue;
                }
                let curve = Self {
                    bits,
                    p,
                    a,
                    b,
                    n,
                    g,
                };
                assert!(curve.is_on_curve(g));
                assert_eq!(curve.mul_scalar(n, g), Point::Inf);
                return curve;
            }
        }
    }

    pub fn build_small_x_factor_base(&self, l_bound: u64) -> Vec<Point> {
        let mut pts = Vec::new();
        for x in 0..l_bound.min(self.p) {
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if rhs == 0 {
                pts.push(Point::Aff(x, 0));
            } else if jacobi(rhs, self.p) == 1 {
                if let Some(y) = sqrt_mod_fast(rhs, self.p) {
                    let y_lo = y.min(self.p - y);
                    let y_hi = self.p - y_lo;
                    pts.push(Point::Aff(x, y_lo));
                    if y_hi != y_lo {
                        pts.push(Point::Aff(x, y_hi));
                    }
                }
            }
        }
        pts
    }
}

// ============================================================================
// 4. Univariate Degree-<=3 Polynomial Splitting over F_p (for Panel 2C)
// ============================================================================

#[derive(Clone, Debug)]
struct Poly3 {
    c: [u64; 3], // c[0] + c[1] x + c[2] x^2 (mod monic cubic f)
}

fn poly3_mul_mod(a: &Poly3, b: &Poly3, f: [u64; 3], p: u64) -> Poly3 {
    // f(x) = x^3 + f[2] x^2 + f[1] x + f[0], so x^3 = -(f[2] x^2 + f[1] x + f[0])
    let mut prod = [0u64; 5];
    for i in 0..3 {
        if a.c[i] == 0 {
            continue;
        }
        for j in 0..3 {
            if b.c[j] == 0 {
                continue;
            }
            prod[i + j] = add_mod(prod[i + j], mul_mod(a.c[i], b.c[j], p), p);
        }
    }
    // Reduce deg 4 then deg 3
    for d in (3..=4).rev() {
        let coef = prod[d];
        if coef != 0 {
            prod[d] = 0;
            for k in 0..3 {
                let sub = mul_mod(coef, f[k], p);
                prod[d - 3 + k] = sub_mod(prod[d - 3 + k], sub, p);
            }
        }
    }
    Poly3 {
        c: [prod[0], prod[1], prod[2]],
    }
}

fn poly3_pow_mod(mut base: Poly3, mut exp: u64, f: [u64; 3], p: u64) -> Poly3 {
    let mut acc = Poly3 { c: [1, 0, 0] };
    while exp > 0 {
        if exp & 1 == 1 {
            acc = poly3_mul_mod(&acc, &base, f, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = poly3_mul_mod(&base, &base, f, p);
        }
    }
    acc
}

fn poly_trim(v: &mut Vec<u64>) {
    while v.len() > 1 && *v.last().unwrap() == 0 {
        v.pop();
    }
}

fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> Vec<u64> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !(b.len() == 1 && b[0] == 0) {
        let deg_b = b.len() - 1;
        let inv_lc = inv_mod(b[deg_b], p).unwrap();
        while a.len() >= b.len() && !(a.len() == 1 && a[0] == 0) {
            let deg_a = a.len() - 1;
            let shift = deg_a - deg_b;
            let factor = mul_mod(a[deg_a], inv_lc, p);
            for i in 0..=deg_b {
                let sub = mul_mod(factor, b[i], p);
                a[shift + i] = sub_mod(a[shift + i], sub, p);
            }
            poly_trim(&mut a);
        }
        std::mem::swap(&mut a, &mut b);
    }
    if a.len() == 1 && a[0] == 0 {
        return a;
    }
    let inv_lc = inv_mod(*a.last().unwrap(), p).unwrap();
    for x in &mut a {
        *x = mul_mod(*x, inv_lc, p);
    }
    a
}

/// If monic cubic x^3 + f2 x^2 + f1 x + f0 splits completely into 3 roots in F_p (counted with multiplicity),
/// return Some([r1, r2, r3]) sorted ascending.
pub fn split_cubic_roots_fp(f2: u64, f1: u64, f0: u64, p: u64) -> Option<[u64; 3]> {
    let f_vec = vec![f0, f1, f2, 1];
    // Derivative 3x^2 + 2 f2 x + f1
    let fp_vec = vec![f1, add_mod(f2, f2, p), 3 % p];
    let g_deriv = poly_gcd(f_vec.clone(), fp_vec, p);
    if g_deriv.len() == 3 {
        // Triple root: (x - r)^3 = x^3 - 3r x^2 + ... => r = -f2 / 3
        let inv3 = inv_mod(3, p)?;
        let r = mul_mod(sub_mod(0, f2, p), inv3, p);
        let eval = add_mod(
            add_mod(
                mul_mod(mul_mod(r, r, p), r, p),
                mul_mod(f2, mul_mod(r, r, p), p),
                p,
            ),
            add_mod(mul_mod(f1, r, p), f0, p),
            p,
        );
        if eval == 0 {
            return Some([r, r, r]);
        }
        return None;
    } else if g_deriv.len() == 2 {
        // Double root r1 = -g_deriv[0], remaining root r2 = -f2 - 2 r1
        let r1 = sub_mod(0, g_deriv[0], p);
        let r2 = sub_mod(sub_mod(0, f2, p), add_mod(r1, r1, p), p);
        let mut out = [r1, r1, r2];
        out.sort_unstable();
        return Some(out);
    }
    // Square-free: splits completely iff x^p == x mod f
    let f_arr = [f0, f1, f2];
    let xp = poly3_pow_mod(Poly3 { c: [0, 1, 0] }, p, f_arr, p);
    if xp.c != [0, 1, 0] {
        return None;
    }
    // Extract 1 linear root via Cantor-Zassenhaus on (x + c)^((p-1)/2) - 1
    let half = (p - 1) >> 1;
    let mut r1_opt = None;
    for shift in 0..64u64 {
        let base = Poly3 {
            c: [shift % p, 1, 0],
        };
        let mut pw = poly3_pow_mod(base, half, f_arr, p);
        pw.c[0] = sub_mod(pw.c[0], 1, p);
        let g = poly_gcd(f_vec.clone(), vec![pw.c[0], pw.c[1], pw.c[2]], p);
        if g.len() == 2 {
            r1_opt = Some(sub_mod(0, g[0], p));
            break;
        } else if g.len() == 3 {
            // f / g is linear: root is -(f2 - g[1])
            r1_opt = Some(sub_mod(g[1], f2, p));
            break;
        }
    }
    let r1 = r1_opt?;
    // Deflate x^3 + f2 x^2 + f1 x + f0 by (x - r1) => x^2 + q1 x + q0
    let q1 = add_mod(f2, r1, p);
    let q0 = add_mod(f1, mul_mod(q1, r1, p), p);
    let disc = sub_mod(mul_mod(q1, q1, p), mul_mod(4, q0, p), p);
    let sd = sqrt_mod_fast(disc, p)?;
    let inv2 = (p + 1) >> 1;
    let neg_q1 = sub_mod(0, q1, p);
    let r2 = mul_mod(add_mod(neg_q1, sd, p), inv2, p);
    let r3 = mul_mod(sub_mod(neg_q1, sd, p), inv2, p);
    let mut out = [r1, r2, r3];
    out.sort_unstable();
    Some(out)
}

// ============================================================================
// 5. Core O(1)-RAM Vieta Slope Sieves (m = 2 and m = 3)
// ============================================================================

/// Exact O(1)-RAM Vieta m = 2 slope sieve: finds ALL unordered pairs {P1, P2} in B
/// with x(P1), x(P2) in [0, l_bound) and P1 + P2 + Q = O.
/// Returns (canonical sorted pairs, candidate_slopes_tested).
pub fn vieta_m2_sieve_c(
    curve: &Curve,
    q: Point,
    l_bound: u64,
    c: &mut OpCounter,
) -> (Vec<(Point, Point)>, u64) {
    let (xq, yq) = match q {
        Point::Aff(x, y) => (x, y),
        Point::Inf => return (Vec::new(), 0),
    };
    let p = curve.p;
    let max_s = if l_bound == 0 { 0 } else { 2 * l_bound - 2 };
    let max_e2 = (l_bound - 1) * (l_bound - 1);
    let use_e2_filter = (max_e2 as u128) < (p as u128);
    let xq2_plus_a = add_mod(mul_mod_c(xq, xq, p, c), curve.a, p);
    let two_yq = add_mod(yq, yq, p);
    let inv2 = (p + 1) >> 1;

    let mut found = BTreeSet::new();
    let mut slopes_tested = 0u64;

    for s in 0..=max_s {
        let r = add_mod(s, xq, p);
        let root_opt = sqrt_mod_c(r, p, c);
        let m0 = match root_opt {
            Some(v) => v,
            None => continue,
        };
        let rxq = mul_mod_c(r, xq, p, c);
        let base_e2 = add_mod(xq2_plus_a, rxq, p);
        let ms: [Option<u64>; 2] = if m0 == 0 {
            [Some(0), None]
        } else {
            [Some(m0), Some(p - m0)]
        };
        for m_opt in ms {
            let m = match m_opt {
                Some(v) => v,
                None => continue,
            };
            slopes_tested += 1;
            let two_m_yq = mul_mod_c(m, two_yq, p, c);
            let e2 = sub_mod(base_e2, two_m_yq, p);
            if use_e2_filter && e2 > max_e2 {
                continue;
            }
            // Solve x^2 - s x + e2 = 0 mod p
            let s2 = mul_mod_c(s, s, p, c);
            let four_e2 = mul_mod_c(4 % p, e2, p, c);
            let disc = sub_mod(s2, four_e2, p);
            let sd = match sqrt_mod_c(disc, p, c) {
                Some(v) => v,
                None => continue,
            };
            let x1 = mul_mod_c(add_mod(s, sd, p), inv2, p, c);
            let x2 = mul_mod_c(sub_mod(s, sd, p), inv2, p, c);
            if x1 < l_bound && x2 < l_bound {
                let y1 = add_mod(yq, mul_mod_c(m, sub_mod(x1, xq, p), p, c), p);
                let y2 = add_mod(yq, mul_mod_c(m, sub_mod(x2, xq, p), p, c), p);
                let p1 = Point::Aff(x1, y1);
                let p2 = Point::Aff(x2, y2);
                // Guard against degenerate vertical/self cases if any
                if curve.is_on_curve(p1)
                    && curve.is_on_curve(p2)
                    && curve.add(curve.add(p1, p2), q) == Point::Inf
                {
                    let pair = if p1 <= p2 { (p1, p2) } else { (p2, p1) };
                    found.insert(pair);
                }
            }
        }
    }
    (found.into_iter().collect(), slopes_tested)
}

/// Exact O(1)-RAM Vieta m = 3 line sieve: finds ALL unordered triples {P1, P2, P3} in B
/// with x_i in [0, l_bound) and P1 + P2 + P3 = O (requires 3*(l_bound-1)^2 < p).
/// Returns (canonical sorted triples, full_box_lines_tested).
pub fn vieta_m3_sieve(curve: &Curve, l_bound: u64) -> (Vec<(Point, Point, Point)>, u64) {
    let p = curve.p;
    assert!(
        3 * (l_bound - 1) * (l_bound - 1) < p,
        "m=3 Vieta box requires 3*(L-1)^2 < p"
    );
    let max_s = 3 * (l_bound - 1);
    let max_e2 = 3 * (l_bound - 1) * (l_bound - 1);
    let mut found = BTreeSet::new();
    let mut full_box_lines = 0u64;

    // Handle s = 0 (m = 0, horizontal line y = b => x1=x2=x3=0 => A=0, b^2=B)
    if curve.a == 0 {
        if let Some(b0) = sqrt_mod_fast(curve.b, p) {
            for b in [b0, sub_mod(0, b0, p)] {
                let pt = Point::Aff(0, b);
                if curve.is_on_curve(pt) && curve.add(curve.add(pt, pt), pt) == Point::Inf {
                    found.insert((pt, pt, pt));
                }
            }
        }
    }

    for s in 1..=max_s {
        if jacobi(s, p) != 1 {
            continue;
        }
        let m = sqrt_mod_fast(s, p).unwrap();
        let inv_2m = inv_mod(add_mod(m, m, p), p).unwrap();
        full_box_lines += 2 * (max_e2 + 1);
        let e2_cap = max_e2.min((s * s) / 3);
        let x1_max = (l_bound - 1).min(s / 3);
        for e2 in 0..=e2_cap {
            let b = mul_mod(sub_mod(curve.a, e2 % p, p), inv_2m, p);
            let e3 = sub_mod(mul_mod(b, b, p), curve.b, p);
            // Search smallest root x1 in [0, x1_max]: x1^3 - s x1^2 + e2 x1 = e3 mod p
            for x1 in 0..=x1_max {
                let x1_2 = x1 * x1;
                // Compute (x1^3 - s x1^2 + e2 x1) mod p carefully without underflow
                let pos = (x1_2 * x1 + e2 * x1) % p;
                let neg = (s * x1_2) % p;
                let lhs = sub_mod(pos, neg, p);
                if lhs != e3 {
                    continue;
                }
                // Remaining quadratic over EXACT Z: x^2 - s23 x + p23 = 0
                let s23 = s - x1;
                let x1_s23 = x1 * s23;
                if e2 < x1_s23 {
                    continue;
                }
                let p23 = e2 - x1_s23;
                let s23_sq = s23 * s23;
                let four_p23 = 4 * p23;
                if s23_sq < four_p23 {
                    continue;
                }
                let disc = s23_sq - four_p23;
                let sd = isqrt_u64(disc);
                if sd * sd != disc {
                    continue;
                }
                if (s23 + sd) & 1 != 0 || s23 < sd {
                    continue;
                }
                let x2 = (s23 - sd) / 2;
                let x3 = (s23 + sd) / 2;
                if x1 <= x2 && x2 <= x3 && x3 < l_bound {
                    let prod_mod = ((x1 as u128 * x2 as u128 * x3 as u128) % (p as u128)) as u64;
                    if prod_mod != e3 {
                        continue;
                    }
                    // Recover both (+m, +b) and (-m, -b) point triples!
                    for (mm, bb) in [(m, b), (p - m, sub_mod(0, b, p))] {
                        let y1 = add_mod(mul_mod(mm, x1, p), bb, p);
                        let y2 = add_mod(mul_mod(mm, x2, p), bb, p);
                        let y3 = add_mod(mul_mod(mm, x3, p), bb, p);
                        let p1 = Point::Aff(x1, y1);
                        let p2 = Point::Aff(x2, y2);
                        let p3 = Point::Aff(x3, y3);
                        if curve.is_on_curve(p1)
                            && curve.is_on_curve(p2)
                            && curve.is_on_curve(p3)
                            && curve.add(curve.add(p1, p2), p3) == Point::Inf
                        {
                            let mut arr = [p1, p2, p3];
                            arr.sort();
                            found.insert((arr[0], arr[1], arr[2]));
                        }
                    }
                }
            }
        }
    }
    (found.into_iter().collect(), full_box_lines)
}

// ============================================================================
// 6. Statistical Helpers (OLS, Chi-Squared p-value, Exact KS p-value)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn t_crit_95(df: usize) -> f64 {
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
        16 => 2.1199,
        18 => 2.1009,
        20 => 2.0860,
        22 => 2.0739,
        _ => 1.96 + 2.37 / (df.max(1) as f64),
    }
}

pub fn fit_ols(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let mx = xs.iter().sum::<f64>() / (n as f64);
    let my = ys.iter().sum::<f64>() / (n as f64);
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let r = ys[i] - (intercept + slope * xs[i]);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / (df as f64) / sxx).sqrt();
    let t = t_crit_95(df);
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t * se_slope,
        ci95_hi: slope + t * se_slope,
        n,
    }
}

fn ln_gamma(z: f64) -> f64 {
    // Lanczos approximation (g = 7, 9 coeffs)
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.5203681218851,
        -1259.1392167224028,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507343278686905,
        -0.13857109526572012,
        9.984_369_578_019_572e-6,
        1.5056327351493116e-7,
    ];
    let z = z - 1.0;
    let mut x = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        x += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
}

/// Regularized upper incomplete gamma Q(a, x) = chi-squared upper tail p-value for a = df/2, x = chi2/2.
pub fn chi2_p_value(chi2: f64, df: usize) -> f64 {
    if chi2 <= 0.0 {
        return 1.0;
    }
    let a = 0.5 * (df as f64);
    let x = 0.5 * chi2;
    let lga = ln_gamma(a);
    if x < a + 1.0 {
        // Series representation for P(a, x), return 1 - P
        let mut ap = a;
        let mut sum = 1.0 / a;
        let mut del = sum;
        for _ in 0..400 {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if del.abs() < sum.abs() * 1e-14 {
                break;
            }
        }
        let p = sum * (-x + a * x.ln() - lga).exp();
        (1.0 - p).clamp(0.0, 1.0)
    } else {
        // Lentz continued fraction for Q(a, x)
        let mut b = x + 1.0 - a;
        let mut c = 1e30;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..400 {
            let an = -(i as f64) * ((i as f64) - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < 1e-30 {
                d = 1e-30;
            }
            c = b + an / c;
            if c.abs() < 1e-30 {
                c = 1e-30;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-14 {
                break;
            }
        }
        (h * (-x + a * x.ln() - lga).exp()).clamp(0.0, 1.0)
    }
}

/// Exact 1-sample Kolmogorov-Smirnov test vs Uniform[0, 1) with asymptotic Kolmogorov p-value.
pub fn ks_uniform_test(samples: &mut [f64]) -> (f64, f64) {
    let n = samples.len();
    if n == 0 {
        return (0.0, 1.0);
    }
    samples.sort_unstable_by(|a, b| a.total_cmp(b));
    let nf = n as f64;
    let mut d = 0.0f64;
    for (i, &u) in samples.iter().enumerate() {
        let f_hi = ((i + 1) as f64) / nf;
        let f_lo = (i as f64) / nf;
        let d1 = (f_hi - u).abs();
        let d2 = (u - f_lo).abs();
        if d1 > d {
            d = d1;
        }
        if d2 > d {
            d = d2;
        }
    }
    let en = nf.sqrt();
    let lam = (en + 0.12 + 0.11 / en) * d;
    let mut p = 0.0;
    for k in 1..=100 {
        let sign = if k % 2 == 1 { 1.0 } else { -1.0 };
        let term = sign * (-2.0 * (k as f64) * (k as f64) * lam * lam).exp();
        p += term;
        if term.abs() < 1e-14 {
            break;
        }
    }
    (d, (2.0 * p).clamp(0.0, 1.0))
}

// ============================================================================
// 7. Panel 1A: Exact Vieta Completeness & Compression (24 Curves, 10..16b)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1aRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub a: u64,
    pub b: u64,
    pub l2: u64,
    pub fb2_size: usize,
    pub m2_targets: usize,
    pub m2_truth_rels: usize,
    pub m2_vieta_rels: usize,
    pub m2_false_neg: usize,
    pub m2_false_pos: usize,
    pub m2_mean_slopes_tested: f64,
    pub m2_compression_ratio: f64,
    pub m3_tested: bool,
    pub l3: u64,
    pub fb3_size: usize,
    pub m3_truth_triples: usize,
    pub m3_vieta_triples: usize,
    pub m3_false_neg: usize,
    pub m3_false_pos: usize,
    pub m3_full_box_lines: u64,
    pub m3_compression_p2_over_9l3: f64,
    pub m3_compression_exact: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1aResults {
    pub rows: Vec<Panel1aRow>,
    pub total_curves: usize,
    pub total_m2_targets: usize,
    pub total_m2_truth_rels: usize,
    pub total_m2_vieta_rels: usize,
    pub total_m2_false_neg: usize,
    pub total_m2_false_pos: usize,
    pub min_m2_compression: f64,
    pub max_m2_compression: f64,
    pub m3_curves_tested: usize,
    pub total_m3_truth_triples: usize,
    pub total_m3_vieta_triples: usize,
    pub total_m3_false_neg: usize,
    pub total_m3_false_pos: usize,
    pub min_m3_compression_9l3: f64,
    pub max_m3_compression_9l3: f64,
}

pub fn run_panel1a(cfg: &SeedConfig) -> Panel1aResults {
    let mut rng_curve = SplitMix64::new(cfg.stream("panel1a_curve_gen"));
    let mut rng_tgt = SplitMix64::new(cfg.stream("panel1a_m2_targets"));

    let mut rows = Vec::new();
    let mut total_m2_targets = 0usize;
    let mut total_m2_truth_rels = 0usize;
    let mut total_m2_vieta_rels = 0usize;
    let mut total_m2_fn = 0usize;
    let mut total_m2_fp = 0usize;
    let mut min_m2_comp = f64::INFINITY;
    let mut max_m2_comp = 0.0f64;

    let mut m3_curves = 0usize;
    let mut total_m3_truth = 0usize;
    let mut total_m3_vieta = 0usize;
    let mut total_m3_fn = 0usize;
    let mut total_m3_fp = 0usize;
    let mut min_m3_comp = f64::INFINITY;
    let mut max_m3_comp = 0.0f64;

    for (idx, &bits) in cfg.panel1a_curve_bits.iter().enumerate() {
        let curve = Curve::generate_prime_order(bits, &mut rng_curve);
        let l2 = (((curve.p as f64).sqrt() * cfg.panel1a_m2_l_sqrt_factor).floor() as u64).max(6);
        let fb2 = curve.build_small_x_factor_base(l2);

        // Exhaustive B^2 ground truth map: -(P_i + P_j) -> Vec<(P_i, P_j)>
        let mut truth_map: HashMap<Point, Vec<(Point, Point)>> = HashMap::new();
        for i in 0..fb2.len() {
            for j in i..fb2.len() {
                let sum = curve.add(fb2[i], fb2[j]);
                if sum == Point::Inf {
                    continue;
                }
                let neg_sum = curve.neg(sum);
                let pair = if fb2[i] <= fb2[j] {
                    (fb2[i], fb2[j])
                } else {
                    (fb2[j], fb2[i])
                };
                truth_map.entry(neg_sum).or_default().push(pair);
            }
        }
        for v in truth_map.values_mut() {
            v.sort();
            v.dedup();
        }

        let mut c_truth = 0usize;
        let mut c_vieta = 0usize;
        let mut c_fn = 0usize;
        let mut c_fp = 0usize;
        let mut total_slopes = 0u64;
        let mut dummy_ops = OpCounter::default();

        for _ in 0..cfg.panel1a_m2_targets_per_curve {
            let kq = 2 + rng_tgt.gen_range(curve.n - 3);
            let q = curve.mul_scalar(kq, curve.g);
            let truth_vec = truth_map.get(&q).cloned().unwrap_or_default();
            let (vieta_vec, slopes_tested) = vieta_m2_sieve_c(&curve, q, l2, &mut dummy_ops);
            total_slopes += slopes_tested;

            let truth_set: BTreeSet<(Point, Point)> = truth_vec.into_iter().collect();
            let vieta_set: BTreeSet<(Point, Point)> = vieta_vec.into_iter().collect();
            c_truth += truth_set.len();
            c_vieta += vieta_set.len();
            c_fn += truth_set.difference(&vieta_set).count();
            c_fp += vieta_set.difference(&truth_set).count();
        }

        let mean_slopes = (total_slopes as f64) / (cfg.panel1a_m2_targets_per_curve as f64);
        let m2_comp = (curve.p as f64) / ((2 * l2 - 1) as f64);
        min_m2_comp = min_m2_comp.min(m2_comp);
        max_m2_comp = max_m2_comp.max(m2_comp);
        total_m2_targets += cfg.panel1a_m2_targets_per_curve;
        total_m2_truth_rels += c_truth;
        total_m2_vieta_rels += c_vieta;
        total_m2_fn += c_fn;
        total_m2_fp += c_fp;

        // m = 3 exhaustive vs Vieta on bits <= panel1a_m3_max_bits
        let mut m3_tested = false;
        let mut l3 = 0u64;
        let mut fb3_size = 0usize;
        let mut m3_truth_triples = 0usize;
        let mut m3_vieta_triples = 0usize;
        let mut m3_fn = 0usize;
        let mut m3_fp = 0usize;
        let mut m3_full_box_lines = 0u64;
        let mut m3_comp_9l3 = 0.0;
        let mut m3_comp_exact = 0.0;

        if bits <= cfg.panel1a_m3_max_bits {
            m3_tested = true;
            m3_curves += 1;
            let lim = (((((curve.p - 1) as f64) / 3.0).sqrt() * cfg.panel1a_m3_l_factor).floor()
                as u64)
                .min(cfg.panel1a_m3_max_l)
                .max(6);
            l3 = lim;
            let fb3 = curve.build_small_x_factor_base(l3);
            fb3_size = fb3.len();

            // Exhaustive B^3 ground truth
            let mut truth_triples = BTreeSet::new();
            let mut fb3_idx: HashMap<Point, usize> = HashMap::new();
            for (i, &pt) in fb3.iter().enumerate() {
                fb3_idx.insert(pt, i);
            }
            for i in 0..fb3.len() {
                for j in i..fb3.len() {
                    let s12 = curve.add(fb3[i], fb3[j]);
                    if s12 == Point::Inf {
                        continue;
                    }
                    let need = curve.neg(s12);
                    if let Some(&k) = fb3_idx.get(&need) {
                        if k >= j {
                            let mut arr = [fb3[i], fb3[j], fb3[k]];
                            arr.sort();
                            truth_triples.insert((arr[0], arr[1], arr[2]));
                        }
                    }
                }
            }
            let (vieta_triples_vec, box_lines) = vieta_m3_sieve(&curve, l3);
            let vieta_triples: BTreeSet<(Point, Point, Point)> =
                vieta_triples_vec.into_iter().collect();

            m3_truth_triples = truth_triples.len();
            m3_vieta_triples = vieta_triples.len();
            m3_fn = truth_triples.difference(&vieta_triples).count();
            m3_fp = vieta_triples.difference(&truth_triples).count();
            m3_full_box_lines = box_lines;
            let p2_f = (curve.p as f64) * (curve.p as f64);
            m3_comp_9l3 = p2_f / (9.0 * (l3 as f64).powi(3));
            m3_comp_exact = p2_f / (box_lines.max(1) as f64);

            total_m3_truth += m3_truth_triples;
            total_m3_vieta += m3_vieta_triples;
            total_m3_fn += m3_fn;
            total_m3_fp += m3_fp;
            min_m3_comp = min_m3_comp.min(m3_comp_9l3);
            max_m3_comp = max_m3_comp.max(m3_comp_9l3);
        }

        rows.push(Panel1aRow {
            idx,
            bits,
            p: curve.p,
            n: curve.n,
            a: curve.a,
            b: curve.b,
            l2,
            fb2_size: fb2.len(),
            m2_targets: cfg.panel1a_m2_targets_per_curve,
            m2_truth_rels: c_truth,
            m2_vieta_rels: c_vieta,
            m2_false_neg: c_fn,
            m2_false_pos: c_fp,
            m2_mean_slopes_tested: mean_slopes,
            m2_compression_ratio: m2_comp,
            m3_tested,
            l3,
            fb3_size,
            m3_truth_triples,
            m3_vieta_triples,
            m3_false_neg: m3_fn,
            m3_false_pos: m3_fp,
            m3_full_box_lines,
            m3_compression_p2_over_9l3: m3_comp_9l3,
            m3_compression_exact: m3_comp_exact,
        });
    }

    Panel1aResults {
        total_curves: rows.len(),
        rows,
        total_m2_targets,
        total_m2_truth_rels,
        total_m2_vieta_rels,
        total_m2_false_neg: total_m2_fn,
        total_m2_false_pos: total_m2_fp,
        min_m2_compression: min_m2_comp,
        max_m2_compression: max_m2_comp,
        m3_curves_tested: m3_curves,
        total_m3_truth_triples: total_m3_truth,
        total_m3_vieta_triples: total_m3_vieta,
        total_m3_false_neg: total_m3_fn,
        total_m3_false_pos: total_m3_fp,
        min_m3_compression_9l3: min_m3_comp,
        max_m3_compression_9l3: max_m3_comp,
    }
}

// ============================================================================
// 8. Panel 1B: Live 2D Line Sieving in F_p^* (10 Safe Primes, 24..32b)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1bRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub q: u64,
    pub g: u64,
    pub h: u64,
    pub m_floor_sqrt: u64,
    pub fb_bound: u64,
    pub fb_primes: usize,
    pub relations_found: usize,
    pub lines_sieved: u64,
    pub line_sieve_mod_muls: u64,
    pub line_sieve_total_ops: u64,
    pub line_sieve_wall_ms: f64,
    pub line_sieve_verified: bool,
    pub rho_ops: u64,
    pub rho_wall_ms: f64,
    pub rho_verified: bool,
    pub ops_speedup_rho_over_sieve: f64,
    pub modmul_speedup_rho_over_sieve: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1bResults {
    pub rows: Vec<Panel1bRow>,
    pub total_primes: usize,
    pub sieve_verified: usize,
    pub rho_verified: usize,
    pub sieve_total_ops_ols: OlsFit,
    pub sieve_modmul_ols: OlsFit,
    pub rho_ops_ols: OlsFit,
    pub bits_30_32_mean_ops_speedup: f64,
    pub bits_30_32_mean_modmul_speedup: f64,
}

fn generate_safe_prime(bits: u32, rng: &mut SplitMix64) -> (u64, u64) {
    let lo_q = 1u64 << (bits - 2);
    let hi_q = 1u64 << (bits - 1);
    let span = hi_q - lo_q;
    loop {
        let mut q = lo_q + rng.gen_range(span);
        q |= 1;
        // For safe prime p = 2q + 1 > 7, q == 5 mod 6
        let rem = q % 6;
        if rem != 5 {
            q += (11 - rem) % 6;
        }
        if q >= hi_q || q < lo_q {
            continue;
        }
        if is_prime_u64(q) {
            let p = 2 * q + 1;
            if p >= (1u64 << (bits - 1)) && p < (1u64 << bits) && is_prime_u64(p) {
                return (p, q);
            }
        }
    }
}

fn primes_up_to(bound: u64) -> Vec<u64> {
    let mut is_p = vec![true; (bound + 1) as usize];
    is_p[0] = false;
    if bound >= 1 {
        is_p[1] = false;
    }
    let mut i = 2usize;
    while i * i <= bound as usize {
        if is_p[i] {
            let mut j = i * i;
            while j <= bound as usize {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=bound).filter(|&x| is_p[x as usize]).collect()
}

fn factor_over_fb(mut val: u64, fb: &[u64], ops: &mut u64) -> Option<Vec<i32>> {
    if val == 0 {
        return None;
    }
    let mut exps = vec![0i32; fb.len()];
    for (idx, &pr) in fb.iter().enumerate() {
        while val.is_multiple_of(pr) {
            val /= pr;
            exps[idx] += 1;
            *ops += 1;
        }
        *ops += 1;
        if val == 1 {
            return Some(exps);
        }
    }
    None
}

/// Solve homogeneous system M * x = 0 mod q with x[0] = val_0 (where fb[0] = 2),
/// using sparse minimum-weight (Markowitz) row pivoting for low mod-mul count.
fn solve_linear_system_mod_q(
    rows: &[Vec<i32>],
    n_vars: usize,
    q: u64,
    x0_val: u64,
    mod_muls: &mut u64,
) -> Option<Vec<u64>> {
    let unk = n_vars - 1;
    if rows.len() < unk {
        return None;
    }
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(rows.len());
    for r in rows {
        let mut row = vec![0u64; unk + 1];
        for j in 0..unk {
            let v = r[j + 1] as i64;
            row[j] = v.rem_euclid(q as i64) as u64;
        }
        let c0 = (r[0] as i64).rem_euclid(q as i64) as u64;
        let rhs = sub_mod(0, mul_mod(c0, x0_val, q), q);
        *mod_muls += 1;
        row[unk] = rhs;
        mat.push(row);
    }

    let m_rows = mat.len();
    let mut piv_row = 0usize;
    for col in 0..unk {
        // Choose sparse pivot row with fewest nonzeros
        let mut best: Option<(usize, usize)> = None;
        for (r_idx, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                let wt = row[col..unk].iter().filter(|&&v| v != 0).count();
                if best.is_none_or(|(_, bw)| wt < bw) {
                    best = Some((r_idx, wt));
                }
            }
        }
        let (r_idx, _) = best?;
        mat.swap(piv_row, r_idx);
        let inv = inv_mod(mat[piv_row][col], q)?;
        *mod_muls += 1;
        for cell in mat[piv_row].iter_mut().take(unk + 1).skip(col) {
            if *cell != 0 {
                *cell = mul_mod(*cell, inv, q);
                *mod_muls += 1;
            }
        }
        let piv_nz: Vec<(usize, u64)> = mat[piv_row]
            .iter()
            .enumerate()
            .skip(col)
            .filter(|&(_, &v)| v != 0)
            .map(|(idx, &v)| (idx, v))
            .collect();
        for row2 in mat.iter_mut().take(m_rows).skip(piv_row + 1) {
            let factor = row2[col];
            if factor == 0 {
                continue;
            }
            for &(c_idx, pv) in &piv_nz {
                let prod = mul_mod(factor, pv, q);
                *mod_muls += 1;
                row2[c_idx] = sub_mod(row2[c_idx], prod, q);
            }
        }
        piv_row += 1;
    }
    // Back-substitution (upper triangular -> O(nnz) mod muls!)
    let mut sol_unk = vec![0u64; unk];
    for col in (0..unk).rev() {
        let mut acc = mat[col][unk];
        for (j, &sj) in sol_unk.iter().enumerate().skip(col + 1) {
            let coeff = mat[col][j];
            if coeff != 0 && sj != 0 {
                acc = sub_mod(acc, mul_mod(coeff, sj, q), q);
                *mod_muls += 1;
            }
        }
        sol_unk[col] = acc;
    }
    let mut sol = vec![0u64; n_vars];
    sol[0] = x0_val;
    sol[1..].copy_from_slice(&sol_unk);
    Some(sol)
}

/// Half-Euclidean rational reconstruction: find (u, v) with |u|, |v| <= sqrt(p) and u == v * target mod p.
fn rational_reconstruct(target: u64, p: u64) -> (i128, i128) {
    let bound = isqrt_u64(p) as i128;
    let mut r0 = p as i128;
    let mut r1 = (target % p) as i128;
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    while r1 > bound {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
    }
    (r1, t1)
}

/// Live 2D line sieve in F_p^* using m = floor(sqrt(p)), r = p - m^2:
/// sieves lines b = 1, 2, ..., |a| <= A via the exact O(sqrt(p)) non-wraparound congruence
/// `m * (a + b * m) == a * m - b * (p - m^2) mod p`.
fn solve_fp_star_2d_line_sieve(
    bits: u32,
    p: u64,
    q: u64,
    g: u64,
    h: u64,
) -> (u64, usize, usize, u64, u64, u64, f64, bool) {
    let t0 = Instant::now();
    let (fb_bound, a_lim): (u64, i64) = match bits {
        0..=24 => (89, 80),
        25..=26 => (113, 100),
        27..=28 => (151, 130),
        29..=30 => (199, 170),
        _ => (251, 220),
    };
    let fb = primes_up_to(fb_bound);
    let m = isqrt_u64(p);
    let r = p - m * m; // 0 < r < 2*sqrt(p); m^2 == -r mod p
    let mut total_ops = 0u64;
    let mut mod_muls = 0u64;

    let log_w: Vec<u16> = fb
        .iter()
        .map(|&pr| ((pr as f64).log2() * 64.0).round() as u16)
        .collect();

    let width = (2 * a_lim + 1) as usize;
    let mut sieve_u = vec![0u16; width];
    let mut sieve_w = vec![0u16; width];

    // Columns: 0..fb.len() are factor base primes, col fb.len() is `m`.
    let n_cols_all = fb.len() + 1;
    let m_col = fb.len();
    let mut relations: Vec<Vec<i32>> = Vec::new();
    let mut b: u64 = 1;
    let mut lines_sieved = 0u64;
    let x0_val = (q + 1) >> 1; // g = 4 = 2^2 => 2*L(2) = 1 mod q
    let mut active_fb: Vec<u64> = Vec::new();
    let mut logs_opt: Option<Vec<u64>> = None;

    let slack: u16 = 448; // 7 bits slack for prime powers

    while logs_opt.is_none() {
        let target_rels = if relations.is_empty() {
            fb.len() + 14
        } else {
            relations.len() + 14
        };
        while relations.len() < target_rels {
            lines_sieved += 1;
            sieve_u.fill(0);
            sieve_w.fill(0);

            let bm = (b as i128) * (m as i128);
            let br = (b as i128) * (r as i128);

            // Sieve BOTH O(sqrt(p)) linear forms along line b:
            //   U(a) = a + b * m
            //   W(a) = a * m - b * r
            for (i, &pr) in fb.iter().enumerate() {
                let w = log_w[i];
                let pr_i = pr as i64;
                let pr_u = pr as usize;

                // U(a) = a + b*m == 0 mod pr <=> a == -b*m mod pr
                let rem_u = ((-(bm % (pr as i128))) as i64).rem_euclid(pr_i);
                let start_u = (rem_u - (-a_lim)).rem_euclid(pr_i) as usize;
                let mut pos = start_u;
                while pos < width {
                    sieve_u[pos] = sieve_u[pos].saturating_add(w);
                    total_ops += 1;
                    pos += pr_u;
                }

                // W(a) = a*m - b*r == 0 mod pr
                let m_mod = m % pr;
                if m_mod == 0 {
                    if br % (pr as i128) == 0 {
                        for cell in &mut sieve_w {
                            *cell = cell.saturating_add(w);
                        }
                        total_ops += width as u64;
                    }
                } else if let Some(inv_m) = inv_mod(m_mod, pr) {
                    let br_mod = (br % (pr as i128)) as u64;
                    let a0 = mul_mod(br_mod, inv_m, pr) as i64;
                    let start_w = (a0 - (-a_lim)).rem_euclid(pr_i) as usize;
                    pos = start_w;
                    while pos < width {
                        sieve_w[pos] = sieve_w[pos].saturating_add(w);
                        total_ops += 1;
                        pos += pr_u;
                    }
                }
            }

            let thresh_u = (((bm as f64).log2() * 64.0) as u16).saturating_sub(slack);
            let w_scale = ((a_lim as f64) * (m as f64)).max(br as f64);
            let thresh_w = ((w_scale.log2() * 64.0) as u16).saturating_sub(slack + 192);

            for idx_a in 0..width {
                if sieve_u[idx_a] < thresh_u || sieve_w[idx_a] < thresh_w {
                    continue;
                }
                let a = (idx_a as i64) - a_lim;
                if a == 0 || gcd_u64(a.unsigned_abs(), b) != 1 {
                    continue;
                }
                let u_signed = (a as i128) + bm;
                let w_signed = (a as i128) * (m as i128) - br;
                if u_signed == 0 || w_signed == 0 {
                    continue;
                }
                let u_val = u_signed.unsigned_abs() as u64;
                let w_val = w_signed.unsigned_abs() as u64;
                let mut td_ops = 0u64;
                let eu = match factor_over_fb(u_val, &fb, &mut td_ops) {
                    Some(e) => e,
                    None => {
                        total_ops += td_ops;
                        continue;
                    }
                };
                let ew = match factor_over_fb(w_val, &fb, &mut td_ops) {
                    Some(e) => e,
                    None => {
                        total_ops += td_ops;
                        continue;
                    }
                };
                total_ops += td_ops;
                // Verify exact congruence (m * u)^2 == w^2 mod p
                let lhs = mul_mod(m, u_val % p, p);
                let rhs = w_val % p;
                assert!(
                    lhs == rhs || add_mod(lhs, rhs, p) == 0,
                    "2D linear line sieve congruence mismatch"
                );
                let mut rel = vec![0i32; n_cols_all];
                for k in 0..fb.len() {
                    rel[k] = eu[k] - ew[k];
                }
                rel[m_col] = 1; // +1 * L(m) + sum(eu - ew) * L(pr) == 0 mod q
                relations.push(rel);
                if relations.len() >= target_rels {
                    break;
                }
            }
            b += 1;
        }

        // Singleton-prune inactive prime columns (keep col 0 = prime 2 and m_col)
        let mut alive_rows: Vec<usize> = (0..relations.len()).collect();
        let mut col_used = vec![true; n_cols_all];
        loop {
            let mut deg = vec![0usize; n_cols_all];
            for &ri in &alive_rows {
                for (ci, &val) in relations[ri].iter().enumerate() {
                    if col_used[ci] && val != 0 {
                        deg[ci] += 1;
                    }
                }
            }
            let mut changed = false;
            for ci in 1..fb.len() {
                if col_used[ci] && deg[ci] <= 1 {
                    col_used[ci] = false;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
            alive_rows.retain(|&ri| {
                relations[ri]
                    .iter()
                    .enumerate()
                    .all(|(ci, &v)| v == 0 || col_used[ci])
            });
        }
        let mut active_cols: Vec<usize> = vec![0];
        for (ci, &used) in col_used.iter().enumerate().skip(1) {
            if used {
                active_cols.push(ci);
            }
        }
        if active_cols.len() >= 12 && alive_rows.len() >= active_cols.len() {
            let sub_rows: Vec<Vec<i32>> = alive_rows
                .iter()
                .map(|&ri| active_cols.iter().map(|&ci| relations[ri][ci]).collect())
                .collect();
            if let Some(sol) =
                solve_linear_system_mod_q(&sub_rows, active_cols.len(), q, x0_val, &mut mod_muls)
            {
                // Keep only the prime columns (excluding m_col at the end) for descent
                let prime_count = active_cols.len() - 1;
                let log_m = sol[prime_count];
                assert_eq!(
                    mul_mod(m % p, m % p, p),
                    pow_mod(g, (2 * log_m) % q, p),
                    "L(m) log verification failed"
                );
                active_fb = active_cols[..prime_count].iter().map(|&ci| fb[ci]).collect();
                logs_opt = Some(sol[..prime_count].to_vec());
            }
        }
    }

    let logs = logs_opt.expect("linear system solved");
    // Verify EVERY active factor-base prime log: pr^2 == g^(2*L(pr)) mod p
    for (i, &pr) in active_fb.iter().enumerate() {
        let lhs = mul_mod(pr, pr, p);
        let rhs = pow_mod(g, (2 * logs[i]) % q, p);
        assert_eq!(lhs, rhs, "factor base log mismatch for prime {pr}");
    }

    // Individual target descent via rational reconstruction on h_t = h * g^t mod p
    let mut ht = h;
    let mut k_rec = 0u64;
    let mut verified = false;
    for t in 0..100_000u64 {
        let (u_s, v_s) = rational_reconstruct(ht, p);
        let u_abs = u_s.unsigned_abs() as u64;
        let v_abs = v_s.unsigned_abs() as u64;
        let mut td_ops = 0u64;
        if u_abs > 0 && v_abs > 0 {
            if let Some(eu) = factor_over_fb(u_abs, &active_fb, &mut td_ops) {
                if let Some(ev) = factor_over_fb(v_abs, &active_fb, &mut td_ops) {
                    total_ops += td_ops;
                    // u == v * ht mod p => L(|u|) - L(|v|) == L(ht) = k + t mod q
                    let mut acc = 0u64;
                    for i in 0..active_fb.len() {
                        let diff = (eu[i] - ev[i]) as i64;
                        let dm = diff.rem_euclid(q as i64) as u64;
                        acc = add_mod(acc, mul_mod(dm, logs[i], q), q);
                        mod_muls += 1;
                    }
                    k_rec = sub_mod(acc, t % q, q);
                    if pow_mod(g, k_rec, p) == h {
                        verified = true;
                        break;
                    }
                }
            }
        }
        total_ops += td_ops;
        ht = mul_mod(ht, g, p);
        mod_muls += 1;
        total_ops += 1;
    }
    let _ = k_rec;
    total_ops += mod_muls;
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    (
        fb_bound,
        active_fb.len(),
        relations.len(),
        lines_sieved,
        mod_muls,
        total_ops,
        wall_ms,
        verified,
    )
}

/// Matched W = 16 Teske Pollard rho in order-q subgroup <g> of F_p^*.
fn solve_fp_star_pollard_rho(
    p: u64,
    q: u64,
    g: u64,
    h: u64,
    width: usize,
    rng: &mut SplitMix64,
) -> (u64, f64, bool) {
    let t0 = Instant::now();
    const R: usize = 32;
    let mut step_val = [0u64; R];
    let mut step_a = [0u64; R];
    let mut step_b = [0u64; R];
    for j in 0..R {
        let a = 1 + rng.gen_range(q - 1);
        let b = 1 + rng.gen_range(q - 1);
        step_a[j] = a;
        step_b[j] = b;
        step_val[j] = mul_mod(pow_mod(g, a, p), pow_mod(h, b, p), p);
    }

    let dp_bits = (((q as f64).log2() * 0.5).floor() as u32)
        .saturating_sub(5)
        .clamp(4, 12);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut xs = vec![0u64; width];
    let mut as_ = vec![0u64; width];
    let mut bs = vec![0u64; width];
    for w in 0..width {
        let a = 1 + rng.gen_range(q - 1);
        let b = 1 + rng.gen_range(q - 1);
        as_[w] = a;
        bs[w] = b;
        xs[w] = mul_mod(pow_mod(g, a, p), pow_mod(h, b, p), p);
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut ops = 0u64;

    loop {
        for w in 0..width {
            let j = (xs[w] as usize) & (R - 1);
            xs[w] = mul_mod(xs[w], step_val[j], p);
            as_[w] = add_mod(as_[w], step_a[j], q);
            bs[w] = add_mod(bs[w], step_b[j], q);
            ops += 1;
            if (xs[w] & dp_mask) == 0 {
                if let Some(&(a0, b0)) = dp_table.get(&xs[w]) {
                    let db = sub_mod(bs[w], b0, q);
                    if db != 0 {
                        let da = sub_mod(a0, as_[w], q);
                        let k_rec = mul_mod(da, inv_mod(db, q).unwrap(), q);
                        let ok = pow_mod(g, k_rec, p) == h;
                        let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                        return (ops, wall_ms, ok);
                    } else {
                        // Degenerate collision: reseed walk
                        let a = 1 + rng.gen_range(q - 1);
                        let b = 1 + rng.gen_range(q - 1);
                        as_[w] = a;
                        bs[w] = b;
                        xs[w] = mul_mod(pow_mod(g, a, p), pow_mod(h, b, p), p);
                    }
                } else {
                    dp_table.insert(xs[w], (as_[w], bs[w]));
                }
            }
        }
    }
}

pub fn run_panel1b(cfg: &SeedConfig) -> Panel1bResults {
    let mut rng_p = SplitMix64::new(cfg.stream("panel1b_safe_prime_gen"));
    let mut rng_t = SplitMix64::new(cfg.stream("panel1b_dlog_targets"));
    let mut rng_rho = SplitMix64::new(cfg.stream("panel1b_rho_walks"));

    let mut rows = Vec::new();
    let mut xs = Vec::new();
    let mut ys_tot = Vec::new();
    let mut ys_mm = Vec::new();
    let mut ys_rho = Vec::new();
    let mut sp_tot_3032 = Vec::new();
    let mut sp_mm_3032 = Vec::new();

    for (idx, &bits) in cfg.panel1b_safe_prime_bits.iter().enumerate() {
        let (p, q) = generate_safe_prime(bits, &mut rng_p);
        let g = 4u64;
        let k_secret = 2 + rng_t.gen_range(q - 3);
        let h = pow_mod(g, k_secret, p);

        let (fb_bound, fb_primes, rels, lines_sieved, mod_muls, total_ops, sieve_ms, sieve_ok) =
            solve_fp_star_2d_line_sieve(bits, p, q, g, h);
        // Average matched Pollard rho across 4 deterministic targets (40 verified solves total)
        // for low-variance O(sqrt(q)) scaling calibration
        let mut rho_ops_sum = 0u64;
        let mut rho_ms_sum = 0.0f64;
        let mut rho_ok = true;
        for t_idx in 0..4usize {
            let ht = if t_idx == 0 {
                h
            } else {
                let kt = 2 + rng_t.gen_range(q - 3);
                pow_mod(g, kt, p)
            };
            let (ro, rm, ok) =
                solve_fp_star_pollard_rho(p, q, g, ht, cfg.panel1b_rho_walk_width, &mut rng_rho);
            rho_ops_sum += ro;
            rho_ms_sum += rm;
            rho_ok &= ok;
        }
        let rho_ops = rho_ops_sum / 4;
        let rho_ms = rho_ms_sum / 4.0;

        let sp_tot = (rho_ops as f64) / (total_ops.max(1) as f64);
        let sp_mm = (rho_ops as f64) / (mod_muls.max(1) as f64);

        xs.push((q as f64).log2());
        ys_tot.push((total_ops as f64).log2());
        ys_mm.push((mod_muls as f64).log2());
        ys_rho.push((rho_ops as f64).log2());
        if bits >= 30 {
            sp_tot_3032.push(sp_tot);
            sp_mm_3032.push(sp_mm);
        }

        rows.push(Panel1bRow {
            idx,
            bits,
            p,
            q,
            g,
            h,
            m_floor_sqrt: isqrt_u64(p),
            fb_bound,
            fb_primes,
            relations_found: rels,
            lines_sieved,
            line_sieve_mod_muls: mod_muls,
            line_sieve_total_ops: total_ops,
            line_sieve_wall_ms: sieve_ms,
            line_sieve_verified: sieve_ok,
            rho_ops,
            rho_wall_ms: rho_ms,
            rho_verified: rho_ok,
            ops_speedup_rho_over_sieve: sp_tot,
            modmul_speedup_rho_over_sieve: sp_mm,
        });
    }

    let sieve_verified = rows.iter().filter(|r| r.line_sieve_verified).count();
    let rho_verified = rows.iter().filter(|r| r.rho_verified).count();
    let mean_3032_tot = sp_tot_3032.iter().sum::<f64>() / (sp_tot_3032.len().max(1) as f64);
    let mean_3032_mm = sp_mm_3032.iter().sum::<f64>() / (sp_mm_3032.len().max(1) as f64);

    Panel1bResults {
        total_primes: rows.len(),
        rows,
        sieve_verified,
        rho_verified,
        sieve_total_ops_ols: fit_ols(&xs, &ys_tot),
        sieve_modmul_ols: fit_ols(&xs, &ys_mm),
        rho_ops_ols: fit_ols(&xs, &ys_rho),
        bits_30_32_mean_ops_speedup: mean_3032_tot,
        bits_30_32_mean_modmul_speedup: mean_3032_mm,
    }
}

// ============================================================================
// 9. Panel 2: Last-Coefficient Wraparound & Exact Hit-Rate Conservation
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub l2: u64,
    pub fb2_size: usize,
    pub m2_slopes: u64,
    pub m2_e2_in_box: u64,
    pub m2_e2_box_expected: f64,
    pub m2_rels: u64,
    pub m2_rels_expected: f64,
    pub m2_sqrt_ops_per_rel: f64,
    pub m2_theory_p_over_l: f64,
    pub l3: u64,
    pub m3_indep_pairs: u64,
    pub m3_signed_lines: u64,
    pub m3_e3_in_box: u64,
    pub m3_e3_box_expected: f64,
    pub m3_abscissa_hits: u64,
    pub m3_abscissa_expected: f64,
    pub small_mb_lines: u64,
    pub small_mb_half_hits: u64,
    pub rand_null_half_hits: u64,
    pub small_mb_fb_hits: u64,
    pub rand_null_fb_hits: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Results {
    pub rows: Vec<Panel2CurveRow>,
    pub total_curves: usize,
    // m = 2 pooled
    pub m2_total_slopes: u64,
    pub m2_hist_bins: Vec<u64>,
    pub m2_chi2: f64,
    pub m2_chi2_p: f64,
    pub m2_ks_d: f64,
    pub m2_ks_p: f64,
    pub m2_e2_in_box_obs: u64,
    pub m2_e2_in_box_exp: f64,
    pub m2_e2_box_ratio: f64,
    pub m2_e2_box_z: f64,
    pub m2_rels_obs: u64,
    pub m2_rels_exp_exact: f64,
    pub m2_rels_exp_fb2: f64,
    pub m2_rels_ratio: f64,
    pub m2_rels_z: f64,
    // m = 3 pooled
    pub m3_total_indep_pairs: u64,
    pub m3_total_signed_lines: u64,
    pub m3_hist_bins: Vec<u64>,
    pub m3_chi2: f64,
    pub m3_chi2_p: f64,
    pub m3_ks_d: f64,
    pub m3_ks_p: f64,
    pub m3_e3_in_box_obs: u64,
    pub m3_e3_in_box_exp: f64,
    pub m3_e3_box_ratio: f64,
    pub m3_e3_box_z: f64,
    pub m3_generic_a_curves: usize,
    pub m3_generic_a_pairs: u64,
    pub m3_generic_a_chi2: f64,
    pub m3_generic_a_chi2_p: f64,
    pub m3_generic_a_ks_d: f64,
    pub m3_generic_a_ks_p: f64,
    pub m3_generic_a_box_ratio: f64,
    pub m3_generic_a_box_z: f64,
    pub m3_abscissa_hits_obs: u64,
    pub m3_abscissa_hits_exp: f64,
    pub m3_hits_z: f64,
    pub m3_mean_candidates_per_rel: f64,
    // Small-(m,b) direct box vs random-line null
    pub small_mb_total_lines: u64,
    pub small_mb_max_m2: u64,
    pub small_mb_e2_mean_norm: f64,
    pub small_mb_e3_mean_norm: f64,
    pub small_mb_half_hits: u64,
    pub rand_null_half_hits: u64,
    pub small_mb_enrichment_ratio: f64,
    pub small_mb_enrichment_z: f64,
    pub small_mb_fb_hits: u64,
    pub rand_null_fb_hits: u64,
}

pub fn run_panel2(cfg: &SeedConfig) -> Panel2Results {
    let mut rng_curve = SplitMix64::new(cfg.stream("panel2_curve_gen"));
    let mut rng_tgt = SplitMix64::new(cfg.stream("panel2_m2_targets"));
    let mut rng_null = SplitMix64::new(cfg.stream("panel2_small_mb_null"));

    let n_bins = cfg.panel2_hist_bins;
    let mut m2_hist = vec![0u64; n_bins];
    let mut m2_u_samples: Vec<f64> = Vec::with_capacity(400_000);
    let mut m2_total_slopes = 0u64;
    let mut m2_box_obs = 0u64;
    let mut m2_box_exp = 0.0f64;
    let mut m2_box_var = 0.0f64;
    let mut m2_rels_obs = 0u64;
    let mut m2_rels_exp = 0.0f64;
    let mut m2_rels_exp_fb2 = 0.0f64;
    let mut m2_rels_var = 0.0f64;

    let mut m3_hist = vec![0u64; n_bins];
    let mut m3_u_samples: Vec<f64> = Vec::with_capacity(500_000);
    let mut m3_total_indep = 0u64;
    let mut m3_total_signed = 0u64;
    let mut m3_box_obs = 0u64;
    let mut m3_box_exp = 0.0f64;
    let mut m3_box_var = 0.0f64;
    let mut m3_ga_curves = 0usize;
    let mut m3_ga_pairs = 0u64;
    let mut m3_ga_hist = vec![0u64; n_bins];
    let mut m3_ga_samples: Vec<f64> = Vec::with_capacity(450_000);
    let mut m3_ga_box_obs = 0u64;
    let mut m3_ga_box_exp = 0.0f64;
    let mut m3_ga_box_var = 0.0f64;
    let mut m3_hits_obs = 0u64;
    let mut m3_hits_exp = 0.0f64;

    let mut sm_total_lines = 0u64;
    let mut sm_max_m2 = 0u64;
    let mut sm_e2_sum = 0.0f64;
    let mut sm_e3_sum = 0.0f64;
    let mut sm_half_hits = 0u64;
    let mut rn_half_hits = 0u64;
    let mut sm_fb_hits = 0u64;
    let mut rn_fb_hits = 0u64;

    let mut rows = Vec::new();

    for (idx, &bits) in cfg.panel2_curve_bits.iter().enumerate() {
        let curve = Curve::generate_prime_order(bits, &mut rng_curve);
        let p = curve.p;
        let pf = p as f64;

        // ----- Part 2A: m = 2 -----
        let l2 = ((pf.sqrt() * cfg.panel2_m2_l_sqrt_factor).floor() as u64).max(8);
        let l2_sq = l2 * l2;
        let fb2 = curve.build_small_x_factor_base(l2);
        let fb2_len = fb2.len();
        let inv2 = (p + 1) >> 1;

        let mut c_m2_slopes = 0u64;
        let mut c_m2_box = 0u64;
        let mut c_m2_rels = 0u64;
        let n_tgts = cfg.panel2_m2_targets_per_curve;

        for _ in 0..n_tgts {
            let kq = 2 + rng_tgt.gen_range(curve.n - 3);
            let q = curve.mul_scalar(kq, curve.g);
            let (xq, yq) = match q {
                Point::Aff(x, y) => (x, y),
                Point::Inf => continue,
            };
            let xq2_plus_a = add_mod(mul_mod(xq, xq, p), curve.a, p);
            let two_yq = add_mod(yq, yq, p);
            let max_s = 2 * l2 - 2;
            for s in 0..=max_s {
                let r = add_mod(s, xq, p);
                if r != 0 && jacobi(r, p) != 1 {
                    continue;
                }
                let m0 = sqrt_mod_fast(r, p).unwrap();
                let rxq = mul_mod(r, xq, p);
                let base_e2 = add_mod(xq2_plus_a, rxq, p);
                let ms: [Option<u64>; 2] = if m0 == 0 {
                    [Some(0), None]
                } else {
                    [Some(m0), Some(p - m0)]
                };
                for m_opt in ms {
                    let m = match m_opt {
                        Some(v) => v,
                        None => continue,
                    };
                    c_m2_slopes += 1;
                    let e2 = sub_mod(base_e2, mul_mod(m, two_yq, p), p);
                    let u = (e2 as f64) / pf;
                    let bin = ((u * (n_bins as f64)) as usize).min(n_bins - 1);
                    m2_hist[bin] += 1;
                    m2_u_samples.push(u);
                    if e2 < l2_sq {
                        c_m2_box += 1;
                    }
                    if e2 <= (l2 - 1) * (l2 - 1) {
                        let disc = sub_mod(mul_mod(s, s, p), mul_mod(4, e2, p), p);
                        if disc == 0 || jacobi(disc, p) == 1 {
                            let sd = sqrt_mod_fast(disc, p).unwrap();
                            let x1 = mul_mod(add_mod(s, sd, p), inv2, p);
                            let x2 = mul_mod(sub_mod(s, sd, p), inv2, p);
                            if x1 < l2 && x2 < l2 {
                                let y1 = add_mod(yq, mul_mod(m, sub_mod(x1, xq, p), p), p);
                                let y2 = add_mod(yq, mul_mod(m, sub_mod(x2, xq, p), p), p);
                                let p1 = Point::Aff(x1, y1);
                                let p2 = Point::Aff(x2, y2);
                                assert!(curve.is_on_curve(p1) && curve.is_on_curve(p2));
                                assert_eq!(curve.add(curve.add(p1, p2), q), Point::Inf);
                                c_m2_rels += 1;
                            }
                        }
                    }
                }
            }
        }

        let p_box2 = (l2_sq as f64) / pf;
        let c_m2_box_exp = (c_m2_slopes as f64) * p_box2;
        let c_m2_rels_exp = (n_tgts as f64) * ((l2 * (l2 + 1)) as f64) / (2.0 * pf);
        let c_m2_rels_exp_fb = (n_tgts as f64) * ((fb2_len * fb2_len) as f64) / (2.0 * (curve.n as f64));
        m2_total_slopes += c_m2_slopes;
        m2_box_obs += c_m2_box;
        m2_box_exp += c_m2_box_exp;
        m2_box_var += (c_m2_slopes as f64) * p_box2 * (1.0 - p_box2);
        m2_rels_obs += c_m2_rels;
        m2_rels_exp += c_m2_rels_exp;
        m2_rels_exp_fb2 += c_m2_rels_exp_fb;
        // Poisson/Binomial variance across slopes
        let p_rel2 = ((l2 * (l2 + 1)) as f64) / (2.0 * pf * ((2 * l2 - 1) as f64));
        m2_rels_var += (c_m2_slopes as f64) * p_rel2 * (1.0 - p_rel2);

        // ----- Part 2B: m = 3 -----
        let l3 = ((pf.cbrt() * cfg.panel2_m3_l_cbrt_factor).floor() as u64)
            .min(cfg.panel2_m3_max_l)
            .max(8);
        let l3_cube = l3 * l3 * l3;
        let max_s3 = 3 * (l3 - 1);
        let max_e2_3 = 3 * (l3 - 1) * (l3 - 1);
        // Check if curve coefficient A avoids small-denominator Farey collision with [0, max_e2_3]
        // (i.e. 2*A and A are away from [0, max_e2_3] mod p; probability -> 1 as p -> infinity)
        let is_generic_a = {
            let mut ok = true;
            for k in 1..=2u64 {
                let ka = mul_mod(k, curve.a, p);
                if ka <= max_e2_3 * 2 || p - ka <= max_e2_3 * 2 {
                    ok = false;
                }
            }
            ok
        };
        if is_generic_a {
            m3_ga_curves += 1;
        }
        let mut c_m3_indep = 0u64;
        let mut c_m3_signed = 0u64;
        let mut c_m3_box = 0u64;
        let mut c_m3_hits = 0u64;

        for s in 1..=max_s3 {
            if jacobi(s, p) != 1 {
                continue;
            }
            let m = sqrt_mod_fast(s, p).unwrap();
            let inv_2m = inv_mod(add_mod(m, m, p), p).unwrap();
            let e2_valid_cap = max_e2_3.min((s * s) / 3);
            let x1_max = (l3 - 1).min(s / 3);

            for e2 in 0..=max_e2_3 {
                let b = mul_mod(sub_mod(curve.a, e2 % p, p), inv_2m, p);
                let e3 = sub_mod(mul_mod(b, b, p), curve.b, p);
                c_m3_indep += 1;
                c_m3_signed += 2;
                let u = (e3 as f64) / pf;
                let bin = ((u * (n_bins as f64)) as usize).min(n_bins - 1);
                m3_hist[bin] += 1;
                m3_u_samples.push(u);
                if is_generic_a {
                    m3_ga_pairs += 1;
                    m3_ga_hist[bin] += 1;
                    m3_ga_samples.push(u);
                }
                if e3 < l3_cube {
                    c_m3_box += 1;
                    if is_generic_a {
                        m3_ga_box_obs += 1;
                    }
                    // Check if genuine m=3 collinear triple with all 3 roots in [0, l3)
                    if e2 <= e2_valid_cap {
                        for x1 in 0..=x1_max {
                            let x1_2 = x1 * x1;
                            let pos = (x1_2 * x1 + e2 * x1) % p;
                            let neg = (s * x1_2) % p;
                            if sub_mod(pos, neg, p) != e3 {
                                continue;
                            }
                            let s23 = s - x1;
                            let x1_s23 = x1 * s23;
                            if e2 < x1_s23 {
                                continue;
                            }
                            let p23 = e2 - x1_s23;
                            let s23_sq = s23 * s23;
                            let four_p23 = 4 * p23;
                            if s23_sq < four_p23 {
                                continue;
                            }
                            let disc = s23_sq - four_p23;
                            let sd = isqrt_u64(disc);
                            if sd * sd == disc && ((s23 + sd) & 1) == 0 && s23 >= sd {
                                let x2 = (s23 - sd) / 2;
                                let x3 = (s23 + sd) / 2;
                                if x1 <= x2 && x2 <= x3 && x3 < l3 && x1 * x2 * x3 == e3 {
                                    let p1 = Point::Aff(x1, add_mod(mul_mod(m, x1, p), b, p));
                                    let p2 = Point::Aff(x2, add_mod(mul_mod(m, x2, p), b, p));
                                    let p3 = Point::Aff(x3, add_mod(mul_mod(m, x3, p), b, p));
                                    assert!(
                                        curve.is_on_curve(p1)
                                            && curve.is_on_curve(p2)
                                            && curve.is_on_curve(p3)
                                    );
                                    assert_eq!(curve.add(curve.add(p1, p2), p3), Point::Inf);
                                    c_m3_hits += 1;
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }

        let p_box3 = (l3_cube as f64) / pf;
        let c_m3_box_exp = (c_m3_indep as f64) * p_box3;
        let binom_l3 = ((l3 * (l3 + 1) * (l3 + 2)) as f64) / 6.0;
        let c_m3_hits_exp = binom_l3 / (2.0 * pf);
        m3_total_indep += c_m3_indep;
        m3_total_signed += c_m3_signed;
        m3_box_obs += c_m3_box;
        m3_box_exp += c_m3_box_exp;
        m3_box_var += (c_m3_indep as f64) * p_box3 * (1.0 - p_box3);
        if is_generic_a {
            m3_ga_box_exp += c_m3_box_exp;
            m3_ga_box_var += (c_m3_indep as f64) * p_box3 * (1.0 - p_box3);
        }
        m3_hits_obs += c_m3_hits;
        m3_hits_exp += c_m3_hits_exp;

        // ----- Part 2C: Direct Small-(m, b) Box vs Random-Line Null -----
        let half_p = p / 2;
        let mut c_sm_lines = 0u64;
        let mut c_sm_half = 0u64;
        let mut c_rn_half = 0u64;
        let mut c_sm_fb = 0u64;
        let mut c_rn_fb = 0u64;

        for m in 1..=cfg.panel2_small_mb_m_max {
            let m2 = mul_mod(m, m, p);
            sm_max_m2 = sm_max_m2.max(m2);
            for b_signed in -cfg.panel2_small_mb_b_max..=cfg.panel2_small_mb_b_max {
                let b_fp = b_signed.rem_euclid(p as i64) as u64;
                c_sm_lines += 1;
                let e2 = sub_mod(curve.a, mul_mod(add_mod(m, m, p), b_fp, p), p);
                let e3 = sub_mod(mul_mod(b_fp, b_fp, p), curve.b, p);
                sm_e2_sum += (e2 as f64) / pf;
                sm_e3_sum += (e3 as f64) / pf;
                // Cubic x^3 - m^2 x^2 + e2 x - e3 = 0
                let f2 = sub_mod(0, m2, p);
                let f0 = sub_mod(0, e3, p);
                if let Some(roots) = split_cubic_roots_fp(f2, e2, f0, p) {
                    if roots[2] < half_p {
                        c_sm_half += 1;
                    }
                    if roots[2] < l2 {
                        c_sm_fb += 1;
                    }
                }
                // Matched random (m_r, b_r) line
                let mr = 1 + rng_null.gen_range(p - 1);
                let br = rng_null.gen_range(p);
                let mr2 = mul_mod(mr, mr, p);
                let e2r = sub_mod(curve.a, mul_mod(add_mod(mr, mr, p), br, p), p);
                let e3r = sub_mod(mul_mod(br, br, p), curve.b, p);
                if let Some(roots) =
                    split_cubic_roots_fp(sub_mod(0, mr2, p), e2r, sub_mod(0, e3r, p), p)
                {
                    if roots[2] < half_p {
                        c_rn_half += 1;
                    }
                    if roots[2] < l2 {
                        c_rn_fb += 1;
                    }
                }
            }
        }

        sm_total_lines += c_sm_lines;
        sm_half_hits += c_sm_half;
        rn_half_hits += c_rn_half;
        sm_fb_hits += c_sm_fb;
        rn_fb_hits += c_rn_fb;

        let sqrt_ops_per_rel = if c_m2_rels > 0 {
            (c_m2_slopes as f64) / (c_m2_rels as f64)
        } else {
            f64::NAN
        };

        rows.push(Panel2CurveRow {
            idx,
            bits,
            p,
            n: curve.n,
            l2,
            fb2_size: fb2_len,
            m2_slopes: c_m2_slopes,
            m2_e2_in_box: c_m2_box,
            m2_e2_box_expected: c_m2_box_exp,
            m2_rels: c_m2_rels,
            m2_rels_expected: c_m2_rels_exp,
            m2_sqrt_ops_per_rel: sqrt_ops_per_rel,
            m2_theory_p_over_l: (2.0 * pf) / (l2 as f64),
            l3,
            m3_indep_pairs: c_m3_indep,
            m3_signed_lines: c_m3_signed,
            m3_e3_in_box: c_m3_box,
            m3_e3_box_expected: c_m3_box_exp,
            m3_abscissa_hits: c_m3_hits,
            m3_abscissa_expected: c_m3_hits_exp,
            small_mb_lines: c_sm_lines,
            small_mb_half_hits: c_sm_half,
            rand_null_half_hits: c_rn_half,
            small_mb_fb_hits: c_sm_fb,
            rand_null_fb_hits: c_rn_fb,
        });
    }

    // Chi-squared + KS for m = 2
    let exp_bin2 = (m2_total_slopes as f64) / (n_bins as f64);
    let m2_chi2: f64 = m2_hist
        .iter()
        .map(|&c| {
            let d = (c as f64) - exp_bin2;
            d * d / exp_bin2
        })
        .sum();
    let m2_chi2_p = chi2_p_value(m2_chi2, n_bins - 1);
    let (m2_ks_d, m2_ks_p) = ks_uniform_test(&mut m2_u_samples);
    let m2_box_z = ((m2_box_obs as f64) - m2_box_exp) / m2_box_var.sqrt();
    let m2_rels_z = ((m2_rels_obs as f64) - m2_rels_exp) / m2_rels_var.sqrt();

    // Chi-squared + KS for m = 3
    let exp_bin3 = (m3_total_indep as f64) / (n_bins as f64);
    let m3_chi2: f64 = m3_hist
        .iter()
        .map(|&c| {
            let d = (c as f64) - exp_bin3;
            d * d / exp_bin3
        })
        .sum();
    let m3_chi2_p = chi2_p_value(m3_chi2, n_bins - 1);
    let (m3_ks_d, m3_ks_p) = ks_uniform_test(&mut m3_u_samples);
    let m3_box_z = ((m3_box_obs as f64) - m3_box_exp) / m3_box_var.sqrt();
    let exp_bin3_ga = (m3_ga_pairs.max(1) as f64) / (n_bins as f64);
    let m3_ga_chi2: f64 = m3_ga_hist
        .iter()
        .map(|&c| {
            let d = (c as f64) - exp_bin3_ga;
            d * d / exp_bin3_ga
        })
        .sum();
    let m3_ga_chi2_p = chi2_p_value(m3_ga_chi2, n_bins - 1);
    let (m3_ga_ks_d, m3_ga_ks_p) = ks_uniform_test(&mut m3_ga_samples);
    let m3_ga_box_z = ((m3_ga_box_obs as f64) - m3_ga_box_exp) / m3_ga_box_var.max(1.0).sqrt();
    let m3_hits_z = ((m3_hits_obs as f64) - m3_hits_exp) / m3_hits_exp.max(1.0).sqrt();
    let m3_mean_cand_per_rel = (m3_total_indep as f64) / (m3_hits_obs.max(1) as f64);

    // Small-(m,b) enrichment Z (two-proportion z-test)
    let p_pool = ((sm_half_hits + rn_half_hits) as f64) / ((2 * sm_total_lines) as f64);
    let se_pool = (2.0 * p_pool * (1.0 - p_pool) / (sm_total_lines as f64)).sqrt();
    let p_sm = (sm_half_hits as f64) / (sm_total_lines as f64);
    let p_rn = (rn_half_hits as f64) / (sm_total_lines as f64);
    let sm_z = if se_pool > 0.0 {
        (p_sm - p_rn) / se_pool
    } else {
        0.0
    };
    let sm_ratio = (sm_half_hits as f64) / (rn_half_hits.max(1) as f64);

    Panel2Results {
        total_curves: rows.len(),
        rows,
        m2_total_slopes,
        m2_hist_bins: m2_hist,
        m2_chi2,
        m2_chi2_p,
        m2_ks_d,
        m2_ks_p,
        m2_e2_in_box_obs: m2_box_obs,
        m2_e2_in_box_exp: m2_box_exp,
        m2_e2_box_ratio: (m2_box_obs as f64) / m2_box_exp,
        m2_e2_box_z: m2_box_z,
        m2_rels_obs,
        m2_rels_exp_exact: m2_rels_exp,
        m2_rels_exp_fb2,
        m2_rels_ratio: (m2_rels_obs as f64) / m2_rels_exp,
        m2_rels_z,
        m3_total_indep_pairs: m3_total_indep,
        m3_total_signed_lines: m3_total_signed,
        m3_hist_bins: m3_hist,
        m3_chi2,
        m3_chi2_p,
        m3_ks_d,
        m3_ks_p,
        m3_e3_in_box_obs: m3_box_obs,
        m3_e3_in_box_exp: m3_box_exp,
        m3_e3_box_ratio: (m3_box_obs as f64) / m3_box_exp,
        m3_e3_box_z: m3_box_z,
        m3_generic_a_curves: m3_ga_curves,
        m3_generic_a_pairs: m3_ga_pairs,
        m3_generic_a_chi2: m3_ga_chi2,
        m3_generic_a_chi2_p: m3_ga_chi2_p,
        m3_generic_a_ks_d: m3_ga_ks_d,
        m3_generic_a_ks_p: m3_ga_ks_p,
        m3_generic_a_box_ratio: (m3_ga_box_obs as f64) / m3_ga_box_exp.max(1.0),
        m3_generic_a_box_z: m3_ga_box_z,
        m3_abscissa_hits_obs: m3_hits_obs,
        m3_abscissa_hits_exp: m3_hits_exp,
        m3_hits_z,
        m3_mean_candidates_per_rel: m3_mean_cand_per_rel,
        small_mb_total_lines: sm_total_lines,
        small_mb_max_m2: sm_max_m2,
        small_mb_e2_mean_norm: sm_e2_sum / (sm_total_lines as f64),
        small_mb_e3_mean_norm: sm_e3_sum / (sm_total_lines as f64),
        small_mb_half_hits: sm_half_hits,
        rand_null_half_hits: rn_half_hits,
        small_mb_enrichment_ratio: sm_ratio,
        small_mb_enrichment_z: sm_z,
        small_mb_fb_hits: sm_fb_hits,
        rand_null_fb_hits: rn_fb_hits,
    }
}

// ============================================================================
// 10. Panel 3: Matched Cold ECDLP Shootout (16 Curves, 12..18b, 64/64 Verified)
// ============================================================================

/// Exact signed-graph sparse linear algebra solver over F_N for m = 2 relations:
/// `a * G + b * Q = s1 * P_{u} + s2 * P_{v}` (or 1-point `a * G + b * Q = s1 * P_u`).
/// Maintains P_i = sign_i * P_{root(i)} + alpha_i * G + beta_i * Q (sign_i in {+1, -1}),
/// plus optional exact solution P_root = ka * G + kb * Q when an odd cycle or 1-point
/// relation pins the root.
struct SignedDsuSolver {
    n: u64,
    parent: Vec<usize>,
    sign: Vec<i8>, // +1 or -1
    alpha: Vec<u64>,
    beta: Vec<u64>,
    root_known: Vec<Option<(u64, u64)>>, // P_root = ka * G + kb * Q
}

impl SignedDsuSolver {
    fn new(num_verts: usize, n: u64) -> Self {
        Self {
            n,
            parent: (0..num_verts).collect(),
            sign: vec![1i8; num_verts],
            alpha: vec![0u64; num_verts],
            beta: vec![0u64; num_verts],
            root_known: vec![None; num_verts],
        }
    }

    fn find(&mut self, v: usize) -> (usize, i8, u64, u64) {
        if self.parent[v] == v {
            return (v, 1, 0, 0);
        }
        let p = self.parent[v];
        let (r, ps, pa, pb) = self.find(p);
        // P_v = sign[v] * (ps * P_r + pa G + pb Q) + alpha[v] G + beta[v] Q
        let ns = self.sign[v] * ps;
        let (na, nb) = if self.sign[v] == 1 {
            (
                add_mod(pa, self.alpha[v], self.n),
                add_mod(pb, self.beta[v], self.n),
            )
        } else {
            (
                sub_mod(self.alpha[v], pa, self.n),
                sub_mod(self.beta[v], pb, self.n),
            )
        };
        self.parent[v] = r;
        self.sign[v] = ns;
        self.alpha[v] = na;
        self.beta[v] = nb;
        (r, ns, na, nb)
    }

    fn try_solve_eq(&self, a: u64, b: u64) -> Option<u64> {
        // a * G + b * Q = O => k = -a / b mod N
        if b == 0 {
            return None;
        }
        let neg_a = sub_mod(0, a, self.n);
        let inv_b = inv_mod(b, self.n)?;
        Some(mul_mod(neg_a, inv_b, self.n))
    }

    fn set_root_known(&mut self, r: usize, ka: u64, kb: u64) -> Option<u64> {
        if let Some((ka0, kb0)) = self.root_known[r] {
            // (ka - ka0) G + (kb - kb0) Q = O
            let da = sub_mod(ka, ka0, self.n);
            let db = sub_mod(kb, kb0, self.n);
            self.try_solve_eq(da, db)
        } else {
            self.root_known[r] = Some((ka, kb));
            None
        }
    }

    /// Add 1-point relation: a*G + b*Q = s1 * P_u
    fn add_unary(&mut self, a: u64, b: u64, u: usize, s1: i8) -> Option<u64> {
        let (ru, su, au, bu) = self.find(u);
        // s1 * (su P_ru + au G + bu Q) = a G + b Q
        // => (s1*su) P_ru = (a - s1*au) G + (b - s1*bu) Q
        let eff = s1 * su;
        let (ra, rb) = if s1 == 1 {
            (sub_mod(a, au, self.n), sub_mod(b, bu, self.n))
        } else {
            (add_mod(a, au, self.n), add_mod(b, bu, self.n))
        };
        let (ka, kb) = if eff == 1 {
            (ra, rb)
        } else {
            (sub_mod(0, ra, self.n), sub_mod(0, rb, self.n))
        };
        self.set_root_known(ru, ka, kb)
    }

    /// Add 2-point relation: a*G + b*Q = s1 * P_u + s2 * P_v
    fn add_edge(&mut self, a: u64, b: u64, u: usize, s1: i8, v: usize, s2: i8) -> Option<u64> {
        let (ru, su, au, bu) = self.find(u);
        let (rv, sv, av, bv) = self.find(v);
        let c1 = s1 * su;
        let c2 = s2 * sv;
        // Move s1*(au, bu) + s2*(av, bv) to LHS:
        // rhs_a * G + rhs_b * Q = c1 * P_ru + c2 * P_rv
        let mut rhs_a = a;
        let mut rhs_b = b;
        if s1 == 1 {
            rhs_a = sub_mod(rhs_a, au, self.n);
            rhs_b = sub_mod(rhs_b, bu, self.n);
        } else {
            rhs_a = add_mod(rhs_a, au, self.n);
            rhs_b = add_mod(rhs_b, bu, self.n);
        }
        if s2 == 1 {
            rhs_a = sub_mod(rhs_a, av, self.n);
            rhs_b = sub_mod(rhs_b, bv, self.n);
        } else {
            rhs_a = add_mod(rhs_a, av, self.n);
            rhs_b = add_mod(rhs_b, bv, self.n);
        }

        if ru == rv {
            let coef = c1 + c2; // -2, 0, or +2
            if coef == 0 {
                return self.try_solve_eq(rhs_a, rhs_b);
            } else {
                // coef * P_ru = rhs_a G + rhs_b Q
                let inv2 = (self.n + 1) >> 1;
                let (ka, kb) = if coef == 2 {
                    (mul_mod(rhs_a, inv2, self.n), mul_mod(rhs_b, inv2, self.n))
                } else {
                    (
                        mul_mod(sub_mod(0, rhs_a, self.n), inv2, self.n),
                        mul_mod(sub_mod(0, rhs_b, self.n), inv2, self.n),
                    )
                };
                return self.set_root_known(ru, ka, kb);
            }
        }

        // Different roots: express P_ru = (-c1*c2) P_rv + (c1*rhs_a) G + (c1*rhs_b) Q
        let link_sign = -c1 * c2;
        let (la, lb) = if c1 == 1 {
            (rhs_a, rhs_b)
        } else {
            (sub_mod(0, rhs_a, self.n), sub_mod(0, rhs_b, self.n))
        };

        // Propagate known root info before/during merge
        let known_u = self.root_known[ru];
        let known_v = self.root_known[rv];
        self.parent[ru] = rv;
        self.sign[ru] = link_sign;
        self.alpha[ru] = la;
        self.beta[ru] = lb;

        if let Some((kau, kbu)) = known_u {
            // kau G + kbu Q = link_sign * P_rv + la G + lb Q
            // => link_sign * P_rv = (kau - la) G + (kbu - lb) Q
            let da = sub_mod(kau, la, self.n);
            let db = sub_mod(kbu, lb, self.n);
            let (kav, kbv) = if link_sign == 1 {
                (da, db)
            } else {
                (sub_mod(0, da, self.n), sub_mod(0, db, self.n))
            };
            if let Some(k) = self.set_root_known(rv, kav, kbv) {
                return Some(k);
            }
        }
        let _ = known_v;
        None
    }
}

#[derive(Clone, Debug)]
pub struct Panel3SolverMetrics {
    pub ops30: u64,
    pub fmul: u64,
    pub finv: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
    pub relations_used: usize,
    pub targets_scanned: usize,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub l_bound: u64,
    pub fb_x_count: usize,
    pub vieta_m2: Panel3SolverMetrics,
    pub mitm_m2: Panel3SolverMetrics,
    pub rho_w16_mean_ops30: f64,
    pub rho_w16_mean_fmul: f64,
    pub rho_w16_mean_wall_ms: f64,
    pub rho_w16_peak_bytes: usize,
    pub rho_w16_verified: usize,
    pub rho_w16_targets: usize,
    pub vieta_over_mitm_ops30: f64,
    pub vieta_over_rho_ops30: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Results {
    pub rows: Vec<Panel3CurveRow>,
    pub total_curves: usize,
    pub total_solves: usize,
    pub total_verified: usize,
    pub vieta_slower_than_mitm: usize,
    pub vieta_slower_than_rho: usize,
    pub vieta_ops30_ols: OlsFit,
    pub mitm_ops30_ols: OlsFit,
    pub rho_ops30_ols: OlsFit,
    pub vieta_fmul_ols: OlsFit,
    pub mitm_fmul_ols: OlsFit,
    pub rho_fmul_ols: OlsFit,
    pub vieta_wall_ols: OlsFit,
    pub mitm_wall_ols: OlsFit,
    pub rho_wall_ols: OlsFit,
    pub bits_18_vieta_over_mitm_ops30: f64,
    pub bits_18_vieta_over_rho_ops30: f64,
    pub max_rho_peak_bytes: usize,
}

fn canonical_sign_for_point(pt: Point, p: u64) -> (u64, i8) {
    match pt {
        Point::Aff(x, y) => {
            if y <= p - y {
                (x, 1)
            } else {
                (x, -1)
            }
        }
        Point::Inf => unreachable!(),
    }
}

/// Solver 1: O(1)-RAM Vieta square-root slope sieve m = 2 IC + exact signed-graph DSU LA.
fn solve_vieta_m2_ic(
    curve: &Curve,
    q: Point,
    l_bound: u64,
    stream_seed: u64,
) -> Panel3SolverMetrics {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(stream_seed);
    let mut dsu = SignedDsuSolver::new(l_bound as usize, curve.n);

    // Random walk step for O(1) target generation: T_{t+1} = T_t + Step
    let a0 = 1 + rng.gen_range(curve.n - 1);
    let b0 = 1 + rng.gen_range(curve.n - 1);
    let da = 1 + rng.gen_range(curve.n - 1);
    let db = 1 + rng.gen_range(curve.n - 1);
    let step_pt = curve.add_c(
        curve.mul_scalar_c(da, curve.g, &mut ops),
        curve.mul_scalar_c(db, q, &mut ops),
        &mut ops,
    );
    let mut cur_a = a0;
    let mut cur_b = b0;
    let mut cur_t = curve.add_c(
        curve.mul_scalar_c(a0, curve.g, &mut ops),
        curve.mul_scalar_c(b0, q, &mut ops),
        &mut ops,
    );

    let mut rels_used = 0usize;
    let mut targets_scanned = 0usize;

    loop {
        targets_scanned += 1;
        if let Point::Aff(xt, _) = cur_t {
            if xt < l_bound {
                let (u, s1) = canonical_sign_for_point(cur_t, curve.p);
                rels_used += 1;
                if let Some(k_rec) = dsu.add_unary(cur_a, cur_b, u as usize, s1) {
                    let ok = curve.mul_scalar(k_rec, curve.g) == q;
                    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                    // O(1)-RAM relation finder working set (just local scalars, ~128 B)
                    return Panel3SolverMetrics {
                        ops30: ops.ops30(),
                        fmul: ops.fmul,
                        finv: ops.finv,
                        wall_ms,
                        peak_bytes: 128,
                        relations_used: rels_used,
                        targets_scanned,
                        verified: ok,
                    };
                }
            } else {
                // O(1)-RAM Vieta slope sieve finds P1 + P2 + cur_t = O => (-cur_a)G + (-cur_b)Q = P1 + P2
                let (pairs, _) = vieta_m2_sieve_c(curve, cur_t, l_bound, &mut ops);
                let neg_a = sub_mod(0, cur_a, curve.n);
                let neg_b = sub_mod(0, cur_b, curve.n);
                for (p1, p2) in pairs {
                    let (u, s1) = canonical_sign_for_point(p1, curve.p);
                    let (v, s2) = canonical_sign_for_point(p2, curve.p);
                    rels_used += 1;
                    if let Some(k_rec) =
                        dsu.add_edge(neg_a, neg_b, u as usize, s1, v as usize, s2)
                    {
                        let ok = curve.mul_scalar(k_rec, curve.g) == q;
                        let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                        return Panel3SolverMetrics {
                            ops30: ops.ops30(),
                            fmul: ops.fmul,
                            finv: ops.finv,
                            wall_ms,
                            peak_bytes: 128,
                            relations_used: rels_used,
                            targets_scanned,
                            verified: ok,
                        };
                    }
                }
            }
        }
        cur_t = curve.add_c(cur_t, step_pt, &mut ops);
        cur_a = add_mod(cur_a, da, curve.n);
        cur_b = add_mod(cur_b, db, curve.n);
    }
}

/// Solver 2: O(L)-RAM hash-table m = 2 IC with Montgomery-batched affine additions,
/// using the EXACT SAME target stream and DSU sparse linear solver as Vieta m = 2.
fn solve_mitm_hash_m2_ic(
    curve: &Curve,
    q: Point,
    l_bound: u64,
    stream_seed: u64,
) -> Panel3SolverMetrics {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let p = curve.p;

    // Build canonical factor base B_x = { (x, y_lo) : x < L } (counted honestly!)
    let mut fb_pts: Vec<(u64, u64)> = Vec::new();
    let mut x_in_fb = vec![false; l_bound as usize];
    let mut x_ylo = vec![0u64; l_bound as usize];
    for x in 0..l_bound {
        let x2 = mul_mod_c(x, x, p, &mut ops);
        let x3 = mul_mod_c(x2, x, p, &mut ops);
        let ax = mul_mod_c(curve.a, x, p, &mut ops);
        let rhs = add_mod(add_mod(x3, ax, p), curve.b, p);
        if let Some(y) = sqrt_mod_c(rhs, p, &mut ops) {
            let y_lo = y.min(p - y);
            fb_pts.push((x, y_lo));
            x_in_fb[x as usize] = true;
            x_ylo[x as usize] = y_lo;
        }
    }
    let fb_n = fb_pts.len();
    let peak_bytes = fb_n * 16 + (l_bound as usize) * 9;

    let mut rng = SplitMix64::new(stream_seed);
    let mut dsu = SignedDsuSolver::new(l_bound as usize, curve.n);

    let a0 = 1 + rng.gen_range(curve.n - 1);
    let b0 = 1 + rng.gen_range(curve.n - 1);
    let da = 1 + rng.gen_range(curve.n - 1);
    let db = 1 + rng.gen_range(curve.n - 1);
    let step_pt = curve.add_c(
        curve.mul_scalar_c(da, curve.g, &mut ops),
        curve.mul_scalar_c(db, q, &mut ops),
        &mut ops,
    );
    let mut cur_a = a0;
    let mut cur_b = b0;
    let mut cur_t = curve.add_c(
        curve.mul_scalar_c(a0, curve.g, &mut ops),
        curve.mul_scalar_c(b0, q, &mut ops),
        &mut ops,
    );

    let mut dens = vec![0u64; fb_n];
    let mut rels_used = 0usize;
    let mut targets_scanned = 0usize;

    loop {
        targets_scanned += 1;
        if let Point::Aff(xt, yt) = cur_t {
            if xt < l_bound {
                let (u, s1) = canonical_sign_for_point(cur_t, p);
                rels_used += 1;
                if let Some(k_rec) = dsu.add_unary(cur_a, cur_b, u as usize, s1) {
                    let ok = curve.mul_scalar(k_rec, curve.g) == q;
                    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                    return Panel3SolverMetrics {
                        ops30: ops.ops30(),
                        fmul: ops.fmul,
                        finv: ops.finv,
                        wall_ms,
                        peak_bytes,
                        relations_used: rels_used,
                        targets_scanned,
                        verified: ok,
                    };
                }
            } else {
                // Montgomery-batched T_t + P_i and T_t - P_i for all P_i in B_x!
                // If T_t + s1 * P_i = -s2 * P_j (i.e. T_t + s1*P_i + s2*P_j = O),
                // then (-cur_a)G + (-cur_b)Q = s1*P_i + s2*P_j!
                for i in 0..fb_n {
                    dens[i] = sub_mod(fb_pts[i].0, xt, p);
                }
                let invs = batch_inv_c(&dens, p, &mut ops);
                let neg_a = sub_mod(0, cur_a, curve.n);
                let neg_b = sub_mod(0, cur_b, curve.n);
                let mut seen_pairs: BTreeSet<(u64, i8, u64, i8)> = BTreeSet::new();

                for i in 0..fb_n {
                    let (xi, yi) = fb_pts[i];
                    let inv_dx = invs[i];
                    // s1 = +1: compute T_t + P_i
                    let lam_p = mul_mod_c(sub_mod(yi, yt, p), inv_dx, p, &mut ops);
                    let x_sum_p = sub_mod(sub_mod(mul_mod_c(lam_p, lam_p, p, &mut ops), xt, p), xi, p);
                    if x_sum_p < l_bound && x_in_fb[x_sum_p as usize] {
                        let y_sum_p = sub_mod(
                            mul_mod_c(lam_p, sub_mod(xt, x_sum_p, p), p, &mut ops),
                            yt,
                            p,
                        );
                        // T_t + P_i = (x_sum_p, y_sum_p) => T_t + P_i + (x_sum_p, -y_sum_p) = O
                        let p2 = curve.neg(Point::Aff(x_sum_p, y_sum_p));
                        let (v, s2) = canonical_sign_for_point(p2, p);
                        let key = if xi < v || (xi == v && 1 <= s2) {
                            (xi, 1i8, v, s2)
                        } else {
                            (v, s2, xi, 1i8)
                        };
                        if seen_pairs.insert(key) {
                            rels_used += 1;
                            if let Some(k_rec) =
                                dsu.add_edge(neg_a, neg_b, xi as usize, 1, v as usize, s2)
                            {
                                let ok = curve.mul_scalar(k_rec, curve.g) == q;
                                let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                                return Panel3SolverMetrics {
                                    ops30: ops.ops30(),
                                    fmul: ops.fmul,
                                    finv: ops.finv,
                                    wall_ms,
                                    peak_bytes,
                                    relations_used: rels_used,
                                    targets_scanned,
                                    verified: ok,
                                };
                            }
                        }
                    }

                    // s1 = -1: compute T_t + (-P_i) = T_t + (xi, p - yi)
                    let neg_yi = if yi == 0 { 0 } else { p - yi };
                    let lam_m = mul_mod_c(sub_mod(neg_yi, yt, p), inv_dx, p, &mut ops);
                    let x_sum_m = sub_mod(sub_mod(mul_mod_c(lam_m, lam_m, p, &mut ops), xt, p), xi, p);
                    if x_sum_m < l_bound && x_in_fb[x_sum_m as usize] {
                        let y_sum_m = sub_mod(
                            mul_mod_c(lam_m, sub_mod(xt, x_sum_m, p), p, &mut ops),
                            yt,
                            p,
                        );
                        let p2 = curve.neg(Point::Aff(x_sum_m, y_sum_m));
                        let (v, s2) = canonical_sign_for_point(p2, p);
                        let key = if xi < v || (xi == v && -1 <= s2) {
                            (xi, -1i8, v, s2)
                        } else {
                            (v, s2, xi, -1i8)
                        };
                        if seen_pairs.insert(key) {
                            rels_used += 1;
                            if let Some(k_rec) =
                                dsu.add_edge(neg_a, neg_b, xi as usize, -1, v as usize, s2)
                            {
                                let ok = curve.mul_scalar(k_rec, curve.g) == q;
                                let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                                return Panel3SolverMetrics {
                                    ops30: ops.ops30(),
                                    fmul: ops.fmul,
                                    finv: ops.finv,
                                    wall_ms,
                                    peak_bytes,
                                    relations_used: rels_used,
                                    targets_scanned,
                                    verified: ok,
                                };
                            }
                        }
                    }
                }
            }
        }
        cur_t = curve.add_c(cur_t, step_pt, &mut ops);
        cur_a = add_mod(cur_a, da, curve.n);
        cur_b = add_mod(cur_b, db, curve.n);
    }
}

/// Solver 3: Matched W = 16 negation-map Montgomery-batched Pollard rho on E(F_p).
pub fn solve_ec_pollard_rho_w16(
    curve: &Curve,
    q: Point,
    width: usize,
    rng: &mut SplitMix64,
) -> (u64, u64, u64, f64, usize, bool) {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let p = curve.p;
    let n = curve.n;
    const R: usize = 32;

    // Build 2^k G and 2^k Q in parallel using 1 batch inversion per bit (only `nbits` inversions total!)
    let nbits = (64 - n.leading_zeros()) as usize;
    let mut g_pow = vec![Point::Inf; nbits];
    let mut q_pow = vec![Point::Inf; nbits];
    g_pow[0] = curve.g;
    q_pow[0] = q;
    for k in 1..nbits {
        // Batch-double g_pow[k-1] and q_pow[k-1] together with 1 inversion
        let mut dens2 = [1u64; 2];
        let mut ok2 = [false; 2];
        if let Point::Aff(_, y) = g_pow[k - 1] {
            if y != 0 {
                dens2[0] = add_mod(y, y, p);
                ok2[0] = true;
            }
        }
        if let Point::Aff(_, y) = q_pow[k - 1] {
            if y != 0 {
                dens2[1] = add_mod(y, y, p);
                ok2[1] = true;
            }
        }
        let inv2 = batch_inv_c(&dens2, p, &mut ops);
        g_pow[k] = if ok2[0] {
            if let Point::Aff(x, y) = g_pow[k - 1] {
                let x2 = mul_mod_c(x, x, p, &mut ops);
                let num = add_mod(add_mod(add_mod(x2, x2, p), x2, p), curve.a, p);
                let lam = mul_mod_c(num, inv2[0], p, &mut ops);
                let x3 = sub_mod(sub_mod(mul_mod_c(lam, lam, p, &mut ops), x, p), x, p);
                let y3 = sub_mod(mul_mod_c(lam, sub_mod(x, x3, p), p, &mut ops), y, p);
                Point::Aff(x3, y3)
            } else {
                unreachable!()
            }
        } else {
            curve.add_c(g_pow[k - 1], g_pow[k - 1], &mut ops)
        };
        q_pow[k] = if ok2[1] {
            if let Point::Aff(x, y) = q_pow[k - 1] {
                let x2 = mul_mod_c(x, x, p, &mut ops);
                let num = add_mod(add_mod(add_mod(x2, x2, p), x2, p), curve.a, p);
                let lam = mul_mod_c(num, inv2[1], p, &mut ops);
                let x3 = sub_mod(sub_mod(mul_mod_c(lam, lam, p, &mut ops), x, p), x, p);
                let y3 = sub_mod(mul_mod_c(lam, sub_mod(x, x3, p), p, &mut ops), y, p);
                Point::Aff(x3, y3)
            } else {
                unreachable!()
            }
        } else {
            curve.add_c(q_pow[k - 1], q_pow[k - 1], &mut ops)
        };
    }

    // Build R = 32 independent random-exponent step points S_j = 2^{i_j} G + 2^{l_j} Q in 1 batch inversion!
    let mut step_pts = [Point::Inf; R];
    let mut step_a = [0u64; R];
    let mut step_b = [0u64; R];
    let mut g_idx = [0usize; R];
    let mut q_idx = [0usize; R];
    let mut s_dx = [1u64; R];
    let mut s_fb = [true; R];
    for j in 0..R {
        let gi = (rng.next_u64() as usize) % nbits;
        let qi = (rng.next_u64() as usize) % nbits;
        g_idx[j] = gi;
        q_idx[j] = qi;
        step_a[j] = (1u64 << gi) % n;
        step_b[j] = (1u64 << qi) % n;
        if let (Point::Aff(x1, _), Point::Aff(x2, _)) = (g_pow[gi], q_pow[qi]) {
            if x1 != x2 {
                s_dx[j] = sub_mod(x2, x1, p);
                s_fb[j] = false;
            }
        }
    }
    let s_invs = batch_inv_c(&s_dx, p, &mut ops);
    for j in 0..R {
        step_pts[j] = if s_fb[j] {
            curve.add_c(g_pow[g_idx[j]], q_pow[q_idx[j]], &mut ops)
        } else if let (Point::Aff(x1, y1), Point::Aff(x2, y2)) = (g_pow[g_idx[j]], q_pow[q_idx[j]])
        {
            let lam = mul_mod_c(sub_mod(y2, y1, p), s_invs[j], p, &mut ops);
            let x3 = sub_mod(sub_mod(mul_mod_c(lam, lam, p, &mut ops), x1, p), x2, p);
            let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, &mut ops), y1, p);
            Point::Aff(x3, y3)
        } else {
            unreachable!()
        };
    }

    let dp_bits = (((n as f64).log2() * 0.5).floor() as u32)
        .saturating_sub(5)
        .clamp(1, 4);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 16 * (dp_mask + 1);

    let mut pts = vec![Point::Inf; width];
    let mut as_ = vec![0u64; width];
    let mut bs = vec![0u64; width];
    let mut trail = vec![0u64; width];
    let mut prev_x = vec![u64::MAX; width];

    // Initialize W walks as distinct sums of step pairs using 1 batch inversion
    let mut w_i1 = vec![0usize; width];
    let mut w_i2 = vec![0usize; width];
    let mut w_dx = vec![1u64; width];
    let mut w_fb = vec![true; width];
    for w in 0..width {
        let j1 = (rng.next_u64() as usize) & (R - 1);
        let j2 = (rng.next_u64() as usize) & (R - 1);
        w_i1[w] = j1;
        w_i2[w] = j2;
        if let (Point::Aff(x1, _), Point::Aff(x2, _)) = (step_pts[j1], step_pts[j2]) {
            if x1 != x2 {
                w_dx[w] = sub_mod(x2, x1, p);
                w_fb[w] = false;
            }
        }
    }
    let w_invs = batch_inv_c(&w_dx, p, &mut ops);
    for w in 0..width {
        let (j1, j2) = (w_i1[w], w_i2[w]);
        let pt = if w_fb[w] {
            curve.add_c(step_pts[j1], step_pts[j2], &mut ops)
        } else if let (Point::Aff(x1, y1), Point::Aff(x2, y2)) = (step_pts[j1], step_pts[j2]) {
            let lam = mul_mod_c(sub_mod(y2, y1, p), w_invs[w], p, &mut ops);
            let x3 = sub_mod(sub_mod(mul_mod_c(lam, lam, p, &mut ops), x1, p), x2, p);
            let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, &mut ops), y1, p);
            Point::Aff(x3, y3)
        } else {
            unreachable!()
        };
        let a = add_mod(step_a[j1], step_a[j2], n);
        let b = add_mod(step_b[j1], step_b[j2], n);
        if let Point::Aff(x, y) = pt {
            if y > p - y {
                pts[w] = Point::Aff(x, p - y);
                as_[w] = sub_mod(0, a, n);
                bs[w] = sub_mod(0, b, n);
            } else {
                pts[w] = pt;
                as_[w] = a;
                bs[w] = b;
            }
        }
    }

    let mut anchor_pt = step_pts[0];
    let mut anchor_a = step_a[0];
    let mut anchor_b = step_b[0];

    let reseed_walk = |w: usize,
                       pts: &mut [Point],
                       as_: &mut [u64],
                       bs: &mut [u64],
                       trail: &mut [u64],
                       prev_x: &mut [u64],
                       anchor_pt: &mut Point,
                       anchor_a: &mut u64,
                       anchor_b: &mut u64,
                       ops: &mut OpCounter,
                       rng: &mut SplitMix64| {
        loop {
            let j1 = (rng.next_u64() as usize) & (R - 1);
            let pt = curve.add_c(*anchor_pt, step_pts[j1], ops);
            let a = add_mod(*anchor_a, step_a[j1], n);
            let b = add_mod(*anchor_b, step_b[j1], n);
            *anchor_pt = pt;
            *anchor_a = a;
            *anchor_b = b;
            if let Point::Aff(x, y) = pt {
                if y > p - y {
                    pts[w] = Point::Aff(x, p - y);
                    as_[w] = sub_mod(0, a, n);
                    bs[w] = sub_mod(0, b, n);
                } else {
                    pts[w] = pt;
                    as_[w] = a;
                    bs[w] = b;
                }
                trail[w] = 0;
                prev_x[w] = u64::MAX;
                break;
            }
        }
    };

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut dens = vec![0u64; width];
    let mut step_idx = vec![0usize; width];
    let mut fallbacks = vec![false; width];

    loop {
        for w in 0..width {
            if let Point::Aff(xw, _) = pts[w] {
                let mut j = (xw as usize) & (R - 1);
                if let Point::Aff(sx, _) = step_pts[j] {
                    if sx == xw {
                        j = (j + 1) & (R - 1);
                    }
                }
                step_idx[w] = j;
                if let Point::Aff(sx, _) = step_pts[j] {
                    if sx != xw {
                        dens[w] = sub_mod(sx, xw, p);
                        fallbacks[w] = false;
                    } else {
                        dens[w] = 1;
                        fallbacks[w] = true;
                    }
                } else {
                    dens[w] = 1;
                    fallbacks[w] = true;
                }
            } else {
                dens[w] = 1;
                fallbacks[w] = true;
            }
        }

        let invs = batch_inv_c(&dens, p, &mut ops);

        for w in 0..width {
            let j = step_idx[w];
            let next_pt = if fallbacks[w] {
                curve.add_c(pts[w], step_pts[j], &mut ops)
            } else {
                match (pts[w], step_pts[j]) {
                    (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                        let lam = mul_mod_c(sub_mod(y2, y1, p), invs[w], p, &mut ops);
                        let x3 = sub_mod(sub_mod(mul_mod_c(lam, lam, p, &mut ops), x1, p), x2, p);
                        let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, &mut ops), y1, p);
                        Point::Aff(x3, y3)
                    }
                    _ => unreachable!(),
                }
            };
            let na = add_mod(as_[w], step_a[j], n);
            let nb = add_mod(bs[w], step_b[j], n);

            match next_pt {
                Point::Inf => {
                    if nb != 0 {
                        let k_rec = mul_mod(sub_mod(0, na, n), inv_mod(nb, n).unwrap(), n);
                        let ok = curve.mul_scalar(k_rec, curve.g) == q;
                        let peak_bytes = width * 40 + dp_table.len() * 24;
                        return (
                            ops.ops30(),
                            ops.fmul,
                            ops.finv,
                            t0.elapsed().as_secs_f64() * 1000.0,
                            peak_bytes,
                            ok,
                        );
                    }
                    reseed_walk(
                        w,
                        &mut pts,
                        &mut as_,
                        &mut bs,
                        &mut trail,
                        &mut prev_x,
                        &mut anchor_pt,
                        &mut anchor_a,
                        &mut anchor_b,
                        &mut ops,
                        rng,
                    );
                }
                Point::Aff(xn, yn) => {
                    let old_x = match pts[w] {
                        Point::Aff(x, _) => x,
                        Point::Inf => u64::MAX,
                    };
                    // Canonicalize via negation map y_canon = min(y, p - y)
                    let (yc, ac, bc) = if yn > p - yn {
                        (p - yn, sub_mod(0, na, n), sub_mod(0, nb, n))
                    } else {
                        (yn, na, nb)
                    };
                    pts[w] = Point::Aff(xn, yc);
                    as_[w] = ac;
                    bs[w] = bc;
                    trail[w] += 1;

                    // Negation 2-cycle or fruitless-loop guard
                    if xn == prev_x[w] || trail[w] > max_trail {
                        reseed_walk(
                            w,
                            &mut pts,
                            &mut as_,
                            &mut bs,
                            &mut trail,
                            &mut prev_x,
                            &mut anchor_pt,
                            &mut anchor_a,
                            &mut anchor_b,
                            &mut ops,
                            rng,
                        );
                        continue;
                    }
                    prev_x[w] = old_x;

                    if (xn & dp_mask) == 0 {
                        trail[w] = 0;
                        if let Some(&(a0, b0)) = dp_table.get(&xn) {
                            // Since both points share canonical (xn, yc), a0*G + b0*Q == ac*G + bc*Q
                            let db = sub_mod(bc, b0, n);
                            if db != 0 {
                                let da = sub_mod(a0, ac, n);
                                let k_rec = mul_mod(da, inv_mod(db, n).unwrap(), n);
                                let ok = curve.mul_scalar(k_rec, curve.g) == q;
                                if ok {
                                    let peak_bytes = width * 40 + dp_table.len() * 24;
                                    return (
                                        ops.ops30(),
                                        ops.fmul,
                                        ops.finv,
                                        t0.elapsed().as_secs_f64() * 1000.0,
                                        peak_bytes,
                                        true,
                                    );
                                }
                            }
                            reseed_walk(
                                w,
                                &mut pts,
                                &mut as_,
                                &mut bs,
                                &mut trail,
                                &mut prev_x,
                                &mut anchor_pt,
                                &mut anchor_a,
                                &mut anchor_b,
                                &mut ops,
                                rng,
                            );
                        } else {
                            dp_table.insert(xn, (ac, bc));
                        }
                    }
                }
            }
        }
    }
}

pub fn run_panel3(cfg: &SeedConfig) -> Panel3Results {
    let mut rng_curve = SplitMix64::new(cfg.stream("panel3_curve_gen"));
    let mut rng_tgt = SplitMix64::new(cfg.stream("panel3_ecdlp_targets"));
    let mut rng_ic = SplitMix64::new(cfg.stream("panel3_ic_streams"));
    let mut rng_rho = SplitMix64::new(cfg.stream("panel3_rho_walks"));

    let mut rows = Vec::new();
    let mut xs = Vec::new();
    let mut v_ops = Vec::new();
    let mut m_ops = Vec::new();
    let mut r_ops = Vec::new();
    let mut v_fm = Vec::new();
    let mut m_fm = Vec::new();
    let mut r_fm = Vec::new();
    let mut v_wt = Vec::new();
    let mut m_wt = Vec::new();
    let mut r_wt = Vec::new();

    let mut total_solves = 0usize;
    let mut total_verified = 0usize;
    let mut slower_mitm = 0usize;
    let mut slower_rho = 0usize;
    let mut max_rho_bytes = 0usize;

    for (idx, &bits) in cfg.panel3_curve_bits.iter().enumerate() {
        let curve = Curve::generate_prime_order(bits, &mut rng_curve);
        let l_bound = (((curve.p as f64).sqrt() * cfg.panel3_ic_l_sqrt_factor).floor() as u64).max(8);
        let fb_x_count = curve.build_small_x_factor_base(l_bound).len() / 2;

        // Primary target Q0 + secondary rho targets
        let mut q_targets = Vec::new();
        for _ in 0..cfg.panel3_rho_targets_per_curve {
            let k_sec = 2 + rng_tgt.gen_range(curve.n - 3);
            q_targets.push(curve.mul_scalar(k_sec, curve.g));
        }
        let q0 = q_targets[0];
        let stream_seed = rng_ic.next_u64();

        let vieta = solve_vieta_m2_ic(&curve, q0, l_bound, stream_seed);
        let mitm = solve_mitm_hash_m2_ic(&curve, q0, l_bound, stream_seed);

        total_solves += 2;
        if vieta.verified {
            total_verified += 1;
        }
        if mitm.verified {
            total_verified += 1;
        }

        let mut rho_ops_sum = 0.0f64;
        let mut rho_fm_sum = 0.0f64;
        let mut rho_wt_sum = 0.0f64;
        let mut rho_peak = 0usize;
        let mut rho_ver = 0usize;
        for &qt in &q_targets {
            let (ro, rf, _ri, rw, rpk, ok) =
                solve_ec_pollard_rho_w16(&curve, qt, cfg.panel3_rho_walk_width, &mut rng_rho);
            total_solves += 1;
            if ok {
                total_verified += 1;
                rho_ver += 1;
            }
            rho_ops_sum += ro as f64;
            rho_fm_sum += rf as f64;
            rho_wt_sum += rw;
            rho_peak = rho_peak.max(rpk);
        }
        let nt = q_targets.len() as f64;
        let rho_mean_ops = rho_ops_sum / nt;
        let rho_mean_fm = rho_fm_sum / nt;
        let rho_mean_wt = rho_wt_sum / nt;
        max_rho_bytes = max_rho_bytes.max(rho_peak);

        if vieta.ops30 > mitm.ops30 {
            slower_mitm += 1;
        }
        if (vieta.ops30 as f64) > rho_mean_ops {
            slower_rho += 1;
        }

        xs.push((curve.n as f64).log2());
        v_ops.push((vieta.ops30 as f64).log2());
        m_ops.push((mitm.ops30 as f64).log2());
        r_ops.push(rho_mean_ops.log2());
        v_fm.push((vieta.fmul as f64).log2());
        m_fm.push((mitm.fmul as f64).log2());
        r_fm.push(rho_mean_fm.log2());
        v_wt.push(vieta.wall_ms.max(1e-5).log2());
        m_wt.push(mitm.wall_ms.max(1e-5).log2());
        r_wt.push(rho_mean_wt.max(1e-5).log2());

        rows.push(Panel3CurveRow {
            idx,
            bits,
            p: curve.p,
            n: curve.n,
            l_bound,
            fb_x_count,
            vieta_over_mitm_ops30: (vieta.ops30 as f64) / (mitm.ops30.max(1) as f64),
            vieta_over_rho_ops30: (vieta.ops30 as f64) / rho_mean_ops.max(1.0),
            vieta_m2: vieta,
            mitm_m2: mitm,
            rho_w16_mean_ops30: rho_mean_ops,
            rho_w16_mean_fmul: rho_mean_fm,
            rho_w16_mean_wall_ms: rho_mean_wt,
            rho_w16_peak_bytes: rho_peak,
            rho_w16_verified: rho_ver,
            rho_w16_targets: q_targets.len(),
        });
    }

    let r18: Vec<&Panel3CurveRow> = rows.iter().filter(|r| r.bits == 18).collect();
    let b18_vm = r18.iter().map(|r| r.vieta_over_mitm_ops30).sum::<f64>() / (r18.len().max(1) as f64);
    let b18_vr = r18.iter().map(|r| r.vieta_over_rho_ops30).sum::<f64>() / (r18.len().max(1) as f64);

    Panel3Results {
        total_curves: rows.len(),
        rows,
        total_solves,
        total_verified,
        vieta_slower_than_mitm: slower_mitm,
        vieta_slower_than_rho: slower_rho,
        vieta_ops30_ols: fit_ols(&xs, &v_ops),
        mitm_ops30_ols: fit_ols(&xs, &m_ops),
        rho_ops30_ols: fit_ols(&xs, &r_ops),
        vieta_fmul_ols: fit_ols(&xs, &v_fm),
        mitm_fmul_ols: fit_ols(&xs, &m_fm),
        rho_fmul_ols: fit_ols(&xs, &r_fm),
        vieta_wall_ols: fit_ols(&xs, &v_wt),
        mitm_wall_ols: fit_ols(&xs, &m_wt),
        rho_wall_ols: fit_ols(&xs, &r_wt),
        bits_18_vieta_over_mitm_ops30: b18_vm,
        bits_18_vieta_over_rho_ops30: b18_vr,
        max_rho_peak_bytes: max_rho_bytes,
    }
}

// ============================================================================
// 11. Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_tonelli_shanks_and_batch_inv() {
        let mut rng = SplitMix64::new(42);
        let primes = [1009u64, 4099, 65537, 131071];
        for &p in &primes {
            let mut c = OpCounter::default();
            let mut vals = Vec::new();
            for _ in 0..32 {
                let x = 1 + rng.gen_range(p - 1);
                vals.push(x);
                let sq = mul_mod(x, x, p);
                let r = sqrt_mod_c(sq, p, &mut c).expect("square must have root");
                assert_eq!(mul_mod(r, r, p), sq);
            }
            let invs = batch_inv_c(&vals, p, &mut c);
            for (x, inv) in vals.iter().zip(invs.iter()) {
                assert_eq!(mul_mod(*x, *inv, p), 1);
            }
        }
    }

    #[test]
    fn test_vieta_m2_exact_match_exhaustive() {
        let mut rng = SplitMix64::new(1337);
        let curve = Curve::generate_prime_order(11, &mut rng);
        let l2 = (((curve.p as f64).sqrt() * 0.80).floor() as u64).max(8);
        let fb = curve.build_small_x_factor_base(l2);
        let mut truth: HashMap<Point, BTreeSet<(Point, Point)>> = HashMap::new();
        for i in 0..fb.len() {
            for j in i..fb.len() {
                let s = curve.add(fb[i], fb[j]);
                if s != Point::Inf {
                    let pair = if fb[i] <= fb[j] {
                        (fb[i], fb[j])
                    } else {
                        (fb[j], fb[i])
                    };
                    truth.entry(curve.neg(s)).or_default().insert(pair);
                }
            }
        }
        let mut c = OpCounter::default();
        for k in 2..32u64 {
            let q = curve.mul_scalar(k, curve.g);
            let (found, _) = vieta_m2_sieve_c(&curve, q, l2, &mut c);
            let got: BTreeSet<(Point, Point)> = found.into_iter().collect();
            let exp = truth.get(&q).cloned().unwrap_or_default();
            assert_eq!(got, exp);
        }
    }

    #[test]
    fn test_vieta_m3_exact_match_exhaustive() {
        let mut rng = SplitMix64::new(2026);
        let curve = Curve::generate_prime_order(10, &mut rng);
        let l3 = ((((curve.p - 1) as f64 / 3.0).sqrt() * 0.90).floor() as u64).min(18);
        let fb = curve.build_small_x_factor_base(l3);
        let mut idx_map = HashMap::new();
        for (i, &pt) in fb.iter().enumerate() {
            idx_map.insert(pt, i);
        }
        let mut exp = BTreeSet::new();
        for i in 0..fb.len() {
            for j in i..fb.len() {
                let s = curve.add(fb[i], fb[j]);
                if s != Point::Inf {
                    if let Some(&k) = idx_map.get(&curve.neg(s)) {
                        if k >= j {
                            let mut arr = [fb[i], fb[j], fb[k]];
                            arr.sort();
                            exp.insert((arr[0], arr[1], arr[2]));
                        }
                    }
                }
            }
        }
        let (got_vec, _) = vieta_m3_sieve(&curve, l3);
        let got: BTreeSet<(Point, Point, Point)> = got_vec.into_iter().collect();
        assert_eq!(got, exp);
    }

    #[test]
    fn test_fp_star_2d_line_sieve_verified() {
        let mut rng = SplitMix64::new(999);
        let (p, q) = generate_safe_prime(24, &mut rng);
        let g = 4u64;
        let k = 2 + rng.gen_range(q - 3);
        let h = pow_mod(g, k, p);
        let (_, _, _, _, _, _, _, ok) = solve_fp_star_2d_line_sieve(24, p, q, g, h);
        assert!(ok);
        let (_, _, ok_rho) = solve_fp_star_pollard_rho(p, q, g, h, 16, &mut rng);
        assert!(ok_rho);
    }

    #[test]
    fn test_cubic_splitter_and_cold_ecdlp_solvers() {
        let mut rng = SplitMix64::new(777);
        let curve = Curve::generate_prime_order(12, &mut rng);
        // Check cubic splitter on known roots
        let p = curve.p;
        let (r1, r2, r3) = (7u64, 19u64, 103u64);
        let f2 = sub_mod(0, (r1 + r2 + r3) % p, p);
        let f1 = (r1 * r2 + r1 * r3 + r2 * r3) % p;
        let f0 = sub_mod(0, (r1 * r2 * r3) % p, p);
        assert_eq!(split_cubic_roots_fp(f2, f1, f0, p), Some([r1, r2, r3]));

        // Check all 3 cold ECDLP solvers on same target
        let k = 2 + rng.gen_range(curve.n - 3);
        let q = curve.mul_scalar(k, curve.g);
        let l = ((p as f64).sqrt() * 0.80).floor() as u64;
        let mv = solve_vieta_m2_ic(&curve, q, l, 12345);
        let mm = solve_mitm_hash_m2_ic(&curve, q, l, 12345);
        let (_, _, _, _, _, ok_r) = solve_ec_pollard_rho_w16(&curve, q, 16, &mut rng);
        assert!(mv.verified);
        assert!(mm.verified);
        assert!(ok_r);
        assert!(mv.ops30 > mm.ops30);
    }
}
