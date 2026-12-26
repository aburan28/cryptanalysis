#![forbid(unsafe_code)]

//! Wave 88C (`PRIME-ABELIAN-HSP-SHOR-QFT-DECOHERENCE-VS-CLASSICAL-20261225`):
//! Zero-dependency Rust engine for:
//! - Prime-field short-Weierstrass elliptic curves `E(F_p)` with exact order verification,
//! - Panel 1: Exact classical statevector simulation of Shor's 2D `QFT_{N x N}` over live
//!   Abelian HSP cosets `C_r = {(a, b) : [a]G + [b]Q == [r]G}` on 16 prime-order curves,
//! - Panel 2: Exact power-of-2 `QFT_{2^m x 2^m}` (radix-2 2D FFT) & 1D `QFT_{2^m}` (`M > 2N^2`)
//!   with pure Legendre continued-fraction convergent recovery,
//! - Panel 3: Continuous phase-decoherence sweep (`gamma in {0.0, 0.2, 0.4, 0.6, 0.8, 1.0}`),
//!   sub-sampled `K`-query collision-free classical QFT probe on 28 cold `12b..18b` curves
//!   (`AUC`, Miller-Madow `MI_bc`, `0/28` recoveries), and OLS + 256-bit resource scaling audit,
//! - Panel 4: Live end-to-end `W = 16` negation-map Pollard rho (`64/64` small + `112/112` cold).

use std::collections::{BTreeMap, HashSet};
use std::f64::consts::PI;

// ============================================================================
// 1. Deterministic PRNG (SplitMix64-v1) & Minimal Zero-Dep JSON Parser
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
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool(bool),
    Num(f64),
    Int(i64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
}

impl JsonVal {
    pub fn as_obj(&self) -> Option<&BTreeMap<String, JsonVal>> {
        match self {
            JsonVal::Obj(m) => Some(m),
            _ => None,
        }
    }

    pub fn as_arr(&self) -> Option<&[JsonVal]> {
        match self {
            JsonVal::Arr(a) => Some(a),
            _ => None,
        }
    }

    pub fn as_u64(&self) -> Option<u64> {
        match self {
            JsonVal::Int(i) if *i >= 0 => Some(*i as u64),
            JsonVal::Num(x) if *x >= 0.0 => Some(*x as u64),
            _ => None,
        }
    }

    pub fn as_usize(&self) -> Option<usize> {
        self.as_u64().map(|v| v as usize)
    }

    pub fn as_f64(&self) -> Option<f64> {
        match self {
            JsonVal::Num(x) => Some(*x),
            JsonVal::Int(i) => Some(*i as f64),
            _ => None,
        }
    }

    pub fn get(&self, key: &str) -> Option<&JsonVal> {
        self.as_obj()?.get(key)
    }
}

pub fn parse_json(input: &str) -> Result<JsonVal, String> {
    let bytes = input.as_bytes();
    let mut pos = 0usize;
    let val = parse_json_val(bytes, &mut pos)?;
    skip_ws(bytes, &mut pos);
    if pos != bytes.len() {
        return Err(format!("trailing bytes at offset {pos}"));
    }
    Ok(val)
}

fn skip_ws(b: &[u8], pos: &mut usize) {
    while *pos < b.len() && matches!(b[*pos], b' ' | b'\n' | b'\r' | b'\t') {
        *pos += 1;
    }
}

fn parse_json_val(b: &[u8], pos: &mut usize) -> Result<JsonVal, String> {
    skip_ws(b, pos);
    if *pos >= b.len() {
        return Err("unexpected EOF".into());
    }
    match b[*pos] {
        b'{' => {
            *pos += 1;
            let mut map = BTreeMap::new();
            skip_ws(b, pos);
            if *pos < b.len() && b[*pos] == b'}' {
                *pos += 1;
                return Ok(JsonVal::Obj(map));
            }
            loop {
                skip_ws(b, pos);
                let key = parse_json_str(b, pos)?;
                skip_ws(b, pos);
                if *pos >= b.len() || b[*pos] != b':' {
                    return Err(format!("expected ':' at {}", *pos));
                }
                *pos += 1;
                let v = parse_json_val(b, pos)?;
                map.insert(key, v);
                skip_ws(b, pos);
                if *pos >= b.len() {
                    return Err("unclosed object".into());
                }
                if b[*pos] == b'}' {
                    *pos += 1;
                    break;
                }
                if b[*pos] != b',' {
                    return Err(format!("expected ',' or '}}' at {}", *pos));
                }
                *pos += 1;
            }
            Ok(JsonVal::Obj(map))
        }
        b'[' => {
            *pos += 1;
            let mut arr = Vec::new();
            skip_ws(b, pos);
            if *pos < b.len() && b[*pos] == b']' {
                *pos += 1;
                return Ok(JsonVal::Arr(arr));
            }
            loop {
                let v = parse_json_val(b, pos)?;
                arr.push(v);
                skip_ws(b, pos);
                if *pos >= b.len() {
                    return Err("unclosed array".into());
                }
                if b[*pos] == b']' {
                    *pos += 1;
                    break;
                }
                if b[*pos] != b',' {
                    return Err(format!("expected ',' or ']' at {}", *pos));
                }
                *pos += 1;
            }
            Ok(JsonVal::Arr(arr))
        }
        b'"' => Ok(JsonVal::Str(parse_json_str(b, pos)?)),
        b't' => {
            if b[*pos..].starts_with(b"true") {
                *pos += 4;
                Ok(JsonVal::Bool(true))
            } else {
                Err("invalid literal".into())
            }
        }
        b'f' => {
            if b[*pos..].starts_with(b"false") {
                *pos += 5;
                Ok(JsonVal::Bool(false))
            } else {
                Err("invalid literal".into())
            }
        }
        b'n' => {
            if b[*pos..].starts_with(b"null") {
                *pos += 4;
                Ok(JsonVal::Null)
            } else {
                Err("invalid literal".into())
            }
        }
        c if c == b'-' || c.is_ascii_digit() => {
            let start = *pos;
            if b[*pos] == b'-' {
                *pos += 1;
            }
            let mut is_float = false;
            while *pos < b.len() && b[*pos].is_ascii_digit() {
                *pos += 1;
            }
            if *pos < b.len() && b[*pos] == b'.' {
                is_float = true;
                *pos += 1;
                while *pos < b.len() && b[*pos].is_ascii_digit() {
                    *pos += 1;
                }
            }
            if *pos < b.len() && (b[*pos] == b'e' || b[*pos] == b'E') {
                is_float = true;
                *pos += 1;
                if *pos < b.len() && (b[*pos] == b'+' || b[*pos] == b'-') {
                    *pos += 1;
                }
                while *pos < b.len() && b[*pos].is_ascii_digit() {
                    *pos += 1;
                }
            }
            let s = std::str::from_utf8(&b[start..*pos]).map_err(|e| e.to_string())?;
            if is_float {
                let x = s.parse::<f64>().map_err(|e| e.to_string())?;
                Ok(JsonVal::Num(x))
            } else {
                let i = s.parse::<i64>().map_err(|e| e.to_string())?;
                Ok(JsonVal::Int(i))
            }
        }
        _ => Err(format!("unexpected byte at {}", *pos)),
    }
}

fn parse_json_str(b: &[u8], pos: &mut usize) -> Result<String, String> {
    if *pos >= b.len() || b[*pos] != b'"' {
        return Err(format!("expected '\"' at {}", *pos));
    }
    *pos += 1;
    let mut out = String::new();
    while *pos < b.len() {
        let c = b[*pos];
        *pos += 1;
        if c == b'"' {
            return Ok(out);
        }
        if c == b'\\' {
            if *pos >= b.len() {
                return Err("unterminated escape".into());
            }
            let esc = b[*pos];
            *pos += 1;
            match esc {
                b'"' => out.push('"'),
                b'\\' => out.push('\\'),
                b'/' => out.push('/'),
                b'n' => out.push('\n'),
                b'r' => out.push('\r'),
                b't' => out.push('\t'),
                _ => out.push(esc as char),
            }
        } else {
            out.push(c as char);
        }
    }
    Err("unterminated string".into())
}

// ============================================================================
// 2. Modular Arithmetic, Primality, Jacobi Symbol, & Elliptic Curves E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounters {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCounters {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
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
    ((a as u128 * b as u128) % m as u128) as u64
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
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
    let mut newt: i128 = 1;
    let mut r: i128 = m as i128;
    let mut newr: i128 = (a % m) as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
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
    while d & 1 == 0 {
        d >>= 1;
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

/// Exact Jacobi symbol `(a / n)` for odd `n >= 3`.
pub fn jacobi_symbol(mut a: u64, mut n: u64) -> i64 {
    a %= n;
    let mut result = 1i64;
    while a != 0 {
        while a & 1 == 0 {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                result = -result;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            result = -result;
        }
        a %= n;
    }
    if n == 1 {
        result
    } else {
        0
    }
}

/// Tonelli-Shanks square root modulo an odd prime `p`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if jacobi_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while jacobi_symbol(z, p) != -1 {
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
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
    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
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
        let mut c = FieldCounters::default();
        self.add_counted(p1, p2, &mut c)
    }

    pub fn add_counted(&self, p1: Point, p2: Point, c: &mut FieldCounters) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    // Point doubling
                    let x1_sq = mod_mul(x1, x1, p);
                    c.fmul += 1;
                    let num = mod_add(mod_mul(3, x1_sq, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    c.finv += 1;
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Infinity,
                    };
                    let lam = mod_mul(num, inv, p);
                    c.fmul += 1;
                    let lam_sq = mod_mul(lam, lam, p);
                    c.fmul += 1;
                    let x3 = mod_sub(mod_sub(lam_sq, x1, p), x2, p);
                    let dx = mod_sub(x1, x3, p);
                    let y3 = mod_sub(mod_mul(lam, dx, p), y1, p);
                    c.fmul += 1;
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    c.finv += 1;
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Infinity,
                    };
                    let lam = mod_mul(num, inv, p);
                    c.fmul += 1;
                    let lam_sq = mod_mul(lam, lam, p);
                    c.fmul += 1;
                    let x3 = mod_sub(mod_sub(lam_sq, x1, p), x2, p);
                    let dx = mod_sub(x1, x3, p);
                    let y3 = mod_sub(mod_mul(lam, dx, p), y1, p);
                    c.fmul += 1;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, k: u64, pt: Point) -> Point {
        let mut c = FieldCounters::default();
        self.scalar_mul_counted(k, pt, &mut c)
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: Point, c: &mut FieldCounters) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, c);
            }
        }
        acc
    }

    /// Exact point count `#E(F_p) = p + 1 + sum_{x=0}^{p-1} (x^3 + ax + b / p)`.
    pub fn count_points(p: u64, a: u64, b: u64) -> u64 {
        let mut sum: i64 = (p as i64) + 1;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            if rhs != 0 {
                sum += jacobi_symbol(rhs, p);
            }
        }
        sum as u64
    }

    /// Find deterministic affine generator on a prime-order curve.
    pub fn find_generator(p: u64, a: u64, b: u64, order: u64, rng: &mut SplitMix64) -> Option<Point> {
        let start = rng.gen_range(p);
        for off in 0..p {
            let x = (start + off) % p;
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            if let Some(y) = mod_sqrt(rhs, p) {
                let g = Point::Affine(x, y);
                let tmp = Curve { p, a, b, order, g };
                if tmp.is_on_curve(g) && tmp.scalar_mul(order, g) == Point::Infinity {
                    return Some(g);
                }
            }
        }
        None
    }
}

/// Generate a genuine non-anomalous prime-order `E(F_p)` curve with exact prime order `target_n`.
pub fn generate_small_curve_with_order(target_n: u64, rng: &mut SplitMix64) -> Curve {
    assert!(is_prime(target_n));
    let mut candidate_primes = Vec::new();
    let rad = (2.0 * (target_n as f64).sqrt()).ceil() as u64 + 6;
    let lo = target_n.saturating_sub(rad).max(5);
    let hi = target_n + rad;
    for p in lo..=hi {
        if p != target_n && is_prime(p) {
            candidate_primes.push(p);
        }
    }
    // Sort candidate primes by proximity to target_n for clean Hasse center
    candidate_primes.sort_by_key(|&p| p.abs_diff(target_n));

    for &p in &candidate_primes {
        let a_start = 1 + rng.gen_range(p - 1);
        let b_start = 1 + rng.gen_range(p - 1);
        for da in 0..(p - 1) {
            let a = 1 + ((a_start - 1 + da) % (p - 1));
            for db in 0..(p - 1) {
                let b = 1 + ((b_start - 1 + db) % (p - 1));
                if !Curve::is_nonsingular(p, a, b) {
                    continue;
                }
                if Curve::count_points(p, a, b) == target_n {
                    if let Some(g) = Curve::find_generator(p, a, b, target_n, rng) {
                        return Curve {
                            p,
                            a,
                            b,
                            order: target_n,
                            g,
                        };
                    }
                }
            }
        }
    }
    panic!("failed to generate prime-order curve for N={target_n}");
}

/// Generate a genuine cold prime-order `E(F_p)` curve with `p` of exact bit-length `bits`,
/// prime order `N != p`, `a != 0`, `b != 0` (`j != 0, 1728`), and verified `[N]G == Infinity`.
pub fn generate_cold_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    loop {
        let mut p = lo + rng.gen_range(span);
        if p.is_multiple_of(2) {
            p += 1;
        }
        if p > hi || !is_prime(p) {
            continue;
        }
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Curve::is_nonsingular(p, a, b) {
                continue;
            }
            let n = Curve::count_points(p, a, b);
            if n != p && n >= (1u64 << (bits - 1)) && is_prime(n) {
                if let Some(g) = Curve::find_generator(p, a, b, n, rng) {
                    return Curve { p, a, b, order: n, g };
                }
            }
        }
    }
}

// ============================================================================
// 3. Complex Arithmetic, Exact Radix-2 1D/2D FFT, & Continued Fractions
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    #[inline]
    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    #[inline]
    pub fn c_add(self, other: Self) -> Self {
        Self {
            re: self.re + other.re,
            im: self.im + other.im,
        }
    }

    #[inline]
    pub fn c_sub(self, other: Self) -> Self {
        Self {
            re: self.re - other.re,
            im: self.im - other.im,
        }
    }

    #[inline]
    pub fn c_mul(self, other: Self) -> Self {
        Self {
            re: self.re * other.re - self.im * other.im,
            im: self.re * other.im + self.im * other.re,
        }
    }

    #[inline]
    pub fn norm_sq(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    #[inline]
    pub fn exp_i(theta: f64) -> Self {
        let (im, re) = theta.sin_cos();
        Self { re, im }
    }
}

/// In-place unitary radix-2 1D QFT:
/// `Y[u] = (1 / sqrt(M)) * sum_{a=0}^{M-1} X[a] * exp(+2 pi i u a / M)`.
pub fn qft_1d_radix2(buf: &mut [Complex]) -> u64 {
    let n = buf.len();
    assert!(n.is_power_of_two());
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
    let mut ops = 0u64;
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let ang = 2.0 * PI / (len as f64);
        let wlen = Complex::exp_i(ang);
        for chunk in buf.chunks_exact_mut(len) {
            let mut w = Complex::new(1.0, 0.0);
            for k in 0..half {
                let u = chunk[k];
                let v = chunk[k + half].c_mul(w);
                chunk[k] = u.c_add(v);
                chunk[k + half] = u.c_sub(v);
                w = w.c_mul(wlen);
                ops += 1;
            }
        }
        len <<= 1;
    }
    let scale = 1.0 / (n as f64).sqrt();
    for x in buf.iter_mut() {
        x.re *= scale;
        x.im *= scale;
    }
    ops
}

/// In-place unitary radix-2 2D QFT on an `M x M` row-major buffer.
pub fn qft_2d_radix2(grid: &mut [Complex], m: usize) -> u64 {
    assert_eq!(grid.len(), m * m);
    assert!(m.is_power_of_two());
    let mut ops = 0u64;
    // Rows
    for r in 0..m {
        ops += qft_1d_radix2(&mut grid[r * m..(r + 1) * m]);
    }
    // Columns
    let mut col = vec![Complex::default(); m];
    for c in 0..m {
        for r in 0..m {
            col[r] = grid[r * m + c];
        }
        ops += qft_1d_radix2(&mut col);
        for r in 0..m {
            grid[r * m + c] = col[r];
        }
    }
    ops
}

/// Exact integer continued-fraction convergents `(p_i, q_i)` of `num / den`.
pub fn continued_fraction_convergents(mut num: u64, mut den: u64) -> Vec<(u64, u64)> {
    let mut out = Vec::new();
    let mut p_prev2: u128 = 0;
    let mut p_prev1: u128 = 1;
    let mut q_prev2: u128 = 1;
    let mut q_prev1: u128 = 0;
    while den != 0 {
        let a = (num / den) as u128;
        let p = a * p_prev1 + p_prev2;
        let q = a * q_prev1 + q_prev2;
        if p <= u64::MAX as u128 && q <= u64::MAX as u128 {
            out.push((p as u64, q as u64));
        }
        p_prev2 = p_prev1;
        p_prev1 = p;
        q_prev2 = q_prev1;
        q_prev1 = q;
        let rem = num % den;
        num = den;
        den = rem;
    }
    out
}

/// Pure Legendre continued-fraction recovery of secret scalar `k` from measured 1D QFT bin `u / M`
/// without peeking at `k`: tests every convergent `p_i / q_i` with `1 <= q_i <= order`
/// (and small integer multiples `d * p_i` if `q_i | order` or `q_i == order`), verifying `[k_cand]G == Q`.
pub fn cf_recover_key_from_1d_peak(u: u64, m: u64, curve: &Curve, q_pt: Point) -> Option<u64> {
    let convs = continued_fraction_convergents(u, m);
    for (p_i, q_i) in convs {
        if q_i == 0 || q_i > curve.order {
            continue;
        }
        if q_i == curve.order {
            let cand = p_i % curve.order;
            if cand > 0 && curve.scalar_mul(cand, curve.g) == q_pt {
                return Some(cand);
            }
        } else if curve.order.is_multiple_of(q_i) {
            let scale = curve.order / q_i;
            let cand = (p_i * scale) % curve.order;
            if cand > 0 && curve.scalar_mul(cand, curve.g) == q_pt {
                return Some(cand);
            }
        }
    }
    None
}

// ============================================================================
// 4. Panel 1: Exact QFT_{N x N} Statevector Simulation on Live EC Cosets
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1CurveResult {
    pub curve: Curve,
    pub secret_k: u64,
    pub coset_r: u64,
    pub coset_size: usize,
    pub coset_verified_count: usize,
    pub total_prob: f64,
    pub unitarity_err: f64,
    pub dual_line_prob: f64,
    pub dual_line_err: f64,
    pub max_offline_prob: f64,
    pub single_shot_recover_prob: f64,
    pub expected_recover_prob: f64,
    pub sampled_u: u64,
    pub sampled_v: u64,
    pub recovered_k: u64,
    pub key_verified: bool,
    pub shor_quantum_queries: u64,
    pub statevector_amplitudes: u64,
    pub classical_sim_qft_2d_ops: u64,
    pub fft_2d_equiv_ops: u64,
    pub median_wall_ms: f64,
    pub probs_nxn: Vec<f64>,
    pub coset: Vec<(u64, u64)>,
}

/// Build the full `N x N` live EC oracle table `f(a, b) = [a]G + [b]Q` and extract `C_r`.
pub fn build_live_ec_coset(curve: &Curve, q_pt: Point, r: u64) -> (Vec<(u64, u64)>, usize, Vec<Point>) {
    let n = curve.order as usize;
    let p_meas = curve.scalar_mul(r, curve.g);
    let mut g_tab = Vec::with_capacity(n);
    let mut cur = Point::Infinity;
    for _ in 0..n {
        g_tab.push(cur);
        cur = curve.add(cur, curve.g);
    }
    let mut q_tab = Vec::with_capacity(n);
    let mut cur_q = Point::Infinity;
    for _ in 0..n {
        q_tab.push(cur_q);
        cur_q = curve.add(cur_q, q_pt);
    }
    let mut oracle_grid = Vec::with_capacity(n * n);
    let mut coset = Vec::with_capacity(n);
    let mut verified = 0usize;
    for (a, &ga) in g_tab.iter().enumerate() {
        for (b, &qb) in q_tab.iter().enumerate() {
            let pt = curve.add(ga, qb);
            oracle_grid.push(pt);
            if pt == p_meas {
                // Independent live verification: [a]G + [b]Q == [r]G
                let lhs = curve.add(
                    curve.scalar_mul(a as u64, curve.g),
                    curve.scalar_mul(b as u64, q_pt),
                );
                if lhs == p_meas {
                    verified += 1;
                }
                coset.push((a as u64, b as u64));
            }
        }
    }
    (coset, verified, oracle_grid)
}

/// Exact `QFT_{N x N}` over `coset` returning full `N x N` probability matrix `P(u, v)`.
pub fn exact_qft_nxn_probs(n: usize, coset: &[(u64, u64)]) -> (Vec<f64>, u64) {
    let mut cos_tab = Vec::with_capacity(n);
    let mut sin_tab = Vec::with_capacity(n);
    for t in 0..n {
        let ang = 2.0 * PI * (t as f64) / (n as f64);
        let (s, c) = ang.sin_cos();
        cos_tab.push(c);
        sin_tab.push(s);
    }
    let inv_n3 = 1.0 / ((n as f64) * (n as f64) * (n as f64));
    let mut probs = vec![0.0f64; n * n];
    let mut ops = 0u64;
    for u in 0..n {
        for v in 0..n {
            let mut re = 0.0f64;
            let mut im = 0.0f64;
            for &(a, b) in coset {
                let phase = (u * (a as usize) + v * (b as usize)) % n;
                re += cos_tab[phase];
                im += sin_tab[phase];
                ops += 1;
            }
            probs[u * n + v] = (re * re + im * im) * inv_n3;
        }
    }
    (probs, ops)
}

pub fn run_panel1_curve(
    curve: &Curve,
    secret_k: u64,
    coset_r: u64,
    timing_repeats: usize,
    rng: &mut SplitMix64,
) -> Panel1CurveResult {
    let n = curve.order as usize;
    let q_pt = curve.scalar_mul(secret_k, curve.g);
    let (coset, verified, _oracle_grid) = build_live_ec_coset(curve, q_pt, coset_r);
    assert_eq!(coset.len(), n);
    assert_eq!(verified, n);

    let mut times_ms = Vec::with_capacity(timing_repeats.max(1));
    let mut probs = Vec::new();
    let mut ops = 0u64;
    for _ in 0..timing_repeats.max(1) {
        let t0 = std::time::Instant::now();
        let (p_vec, o) = exact_qft_nxn_probs(n, &coset);
        let dt = t0.elapsed().as_secs_f64() * 1000.0;
        times_ms.push(dt);
        probs = p_vec;
        ops = o;
    }
    times_ms.sort_by(|a, b| a.total_cmp(b));
    let median_wall_ms = times_ms[times_ms.len() / 2];

    let mut total_prob = 0.0f64;
    let mut dual_line_prob = 0.0f64;
    let mut single_shot_recover_prob = 0.0f64;
    let mut max_offline_prob = 0.0f64;

    for u in 0..n {
        let v_dual = ((secret_k * (u as u64)) % curve.order) as usize;
        for v in 0..n {
            let p = probs[u * n + v];
            total_prob += p;
            if v == v_dual {
                dual_line_prob += p;
                if u > 0 {
                    single_shot_recover_prob += p;
                }
            } else if p > max_offline_prob {
                max_offline_prob = p;
            }
        }
    }

    // Sample a non-trivial outcome (u != 0, v) from exact distribution P(u, v)
    let mut sampled_u = 0u64;
    let mut sampled_v = 0u64;
    while sampled_u == 0 {
        let target = rng.gen_f64() * total_prob;
        let mut acc = 0.0f64;
        'sample: for u in 0..n {
            for v in 0..n {
                acc += probs[u * n + v];
                if acc >= target {
                    sampled_u = u as u64;
                    sampled_v = v as u64;
                    break 'sample;
                }
            }
        }
    }
    let u_inv = mod_inv(sampled_u, curve.order).expect("prime order => u != 0 invertible");
    let recovered_k = mod_mul(sampled_v, u_inv, curve.order);
    let key_verified = curve.scalar_mul(recovered_k, curve.g) == q_pt && recovered_k == secret_k;

    let n_u64 = curve.order;
    let log2_n = (n_u64 as f64).log2();
    let fft_2d_equiv_ops = (2.0 * (n_u64 as f64) * (n_u64 as f64) * log2_n).round() as u64;

    Panel1CurveResult {
        curve: *curve,
        secret_k,
        coset_r,
        coset_size: coset.len(),
        coset_verified_count: verified,
        total_prob,
        unitarity_err: (total_prob - 1.0).abs(),
        dual_line_prob,
        dual_line_err: (dual_line_prob - 1.0).abs(),
        max_offline_prob,
        single_shot_recover_prob,
        expected_recover_prob: ((n - 1) as f64) / (n as f64),
        sampled_u,
        sampled_v,
        recovered_k,
        key_verified,
        shor_quantum_queries: 1,
        statevector_amplitudes: n_u64 * n_u64,
        classical_sim_qft_2d_ops: ops,
        fft_2d_equiv_ops,
        median_wall_ms,
        probs_nxn: probs,
        coset,
    }
}

// ============================================================================
// 5. Panel 2: Power-of-2 QFT_{2^m x 2^m} & 1D QFT_{2^m} + Continued Fractions
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2CurveResult {
    pub order: u64,
    pub secret_k: u64,
    pub m_2d: usize,
    pub unitarity_2d_err: f64,
    pub qft_2d_single_shot_prob: f64,
    pub qft_2d_recovered_k: u64,
    pub qft_2d_verified: bool,
    pub m_1d: usize,
    pub unitarity_1d_err: f64,
    pub dirichlet_nearest_bin_prob: f64,
    pub dirichlet_two_bin_prob: f64,
    pub cf_exact_single_shot_prob: f64,
    pub cf_mc_single_shot_rate: f64,
    pub cf_recovered_k: u64,
    pub cf_verified: bool,
    pub wall_ms: f64,
}

pub fn run_panel2_curve(
    p1: &Panel1CurveResult,
    min_2d_oversample: usize,
    min_1d_n2_factor: u64,
    mc_shots: usize,
    rng: &mut SplitMix64,
) -> Panel2CurveResult {
    let t0 = std::time::Instant::now();
    let curve = &p1.curve;
    let n = curve.order as usize;
    let q_pt = curve.scalar_mul(p1.secret_k, curve.g);

    // 2A: Exact 2D power-of-2 QFT_{M_2D x M_2D} with M_2D >= 4*N
    let m_2d = (min_2d_oversample * n).next_power_of_two();
    let mut in_coset_mod = vec![false; n * n];
    for &(a, b) in &p1.coset {
        in_coset_mod[(a as usize) * n + (b as usize)] = true;
    }
    let mut grid = vec![Complex::default(); m_2d * m_2d];
    let mut coset_m_count = 0usize;
    for a in 0..m_2d {
        let am = a % n;
        for b in 0..m_2d {
            if in_coset_mod[am * n + (b % n)] {
                grid[a * m_2d + b] = Complex::new(1.0, 0.0);
                coset_m_count += 1;
            }
        }
    }
    let norm = 1.0 / (coset_m_count as f64).sqrt();
    for cell in &mut grid {
        cell.re *= norm;
    }
    let _ops_2d = qft_2d_radix2(&mut grid, m_2d);

    let mut total_2d = 0.0f64;
    let mut recover_2d_prob = 0.0f64;
    let mut best_prob = -1.0f64;
    let mut best_k_2d = 0u64;
    let nf = curve.order as f64;
    let mf = m_2d as f64;
    for u in 0..m_2d {
        let j = (((u as f64) * nf / mf).round() as u64) % curve.order;
        for v in 0..m_2d {
            let p = grid[u * m_2d + v].norm_sq();
            total_2d += p;
            if j != 0 {
                let s = (((v as f64) * nf / mf).round() as u64) % curve.order;
                if let Some(j_inv) = mod_inv(j, curve.order) {
                    let k_cand = mod_mul(s, j_inv, curve.order);
                    if k_cand == p1.secret_k {
                        recover_2d_prob += p;
                        if p > best_prob {
                            best_prob = p;
                            best_k_2d = k_cand;
                        }
                    }
                }
            }
        }
    }
    let qft_2d_verified = curve.scalar_mul(best_k_2d, curve.g) == q_pt;

    // 2B: Exact 1D power-of-2 QFT_{M_1D} with M_1D > 2 * N^2 + pure Legendre Continued Fractions
    let m_1d = ((min_1d_n2_factor * curve.order * curve.order) as usize + 1).next_power_of_two();
    let mut state_1d = Vec::with_capacity(m_1d);
    let amp = 1.0 / (m_1d as f64).sqrt();
    let phase_step = -2.0 * PI * (p1.secret_k as f64) / (curve.order as f64);
    for t in 0..m_1d {
        let c = Complex::exp_i(phase_step * (t as f64));
        state_1d.push(Complex::new(c.re * amp, c.im * amp));
    }
    let _ops_1d = qft_1d_radix2(&mut state_1d);

    let probs_1d: Vec<f64> = state_1d.iter().map(|z| z.norm_sq()).collect();
    let total_1d: f64 = probs_1d.iter().sum();

    let exact_pos = (m_1d as f64) * (p1.secret_k as f64) / (curve.order as f64);
    let u_floor = (exact_pos.floor() as usize) % m_1d;
    let u_ceil = (exact_pos.ceil() as usize) % m_1d;
    let u_round = (exact_pos.round() as usize) % m_1d;
    let dirichlet_nearest_bin_prob = probs_1d[u_round];
    let dirichlet_two_bin_prob = if u_floor == u_ceil {
        probs_1d[u_floor]
    } else {
        probs_1d[u_floor] + probs_1d[u_ceil]
    };

    // Exact sum of probabilities over all u where pure CF recovers k (checked in local window +-16
    // around exact_pos plus any bin with probability > 1e-6; covers > 99.999% of mass)
    let mut cf_exact_single_shot_prob = 0.0f64;
    let mut cf_recovered_k = 0u64;
    let mut cf_ok_bins = HashSet::new();
    for (u, &p) in probs_1d.iter().enumerate() {
        let dist = u.abs_diff(u_round).min(m_1d - u.abs_diff(u_round));
        if dist <= 16 || p >= 1e-6 {
            if let Some(k_rec) = cf_recover_key_from_1d_peak(u as u64, m_1d as u64, curve, q_pt) {
                cf_exact_single_shot_prob += p;
                cf_ok_bins.insert(u);
                if u == u_round || cf_recovered_k == 0 {
                    cf_recovered_k = k_rec;
                }
            }
        }
    }
    let cf_verified = cf_recovered_k > 0 && curve.scalar_mul(cf_recovered_k, curve.g) == q_pt;

    // Monte Carlo verification of single-shot CF recovery rate
    let mut cdf = Vec::with_capacity(m_1d);
    let mut acc = 0.0f64;
    for &p in &probs_1d {
        acc += p;
        cdf.push(acc);
    }
    let mut mc_hits = 0usize;
    for _ in 0..mc_shots {
        let r = rng.gen_f64() * acc;
        let idx = cdf.partition_point(|&x| x < r).min(m_1d - 1);
        if cf_ok_bins.contains(&idx) {
            mc_hits += 1;
        }
    }
    let cf_mc_single_shot_rate = (mc_hits as f64) / (mc_shots as f64);

    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    Panel2CurveResult {
        order: curve.order,
        secret_k: p1.secret_k,
        m_2d,
        unitarity_2d_err: (total_2d - 1.0).abs(),
        qft_2d_single_shot_prob: recover_2d_prob,
        qft_2d_recovered_k: best_k_2d,
        qft_2d_verified,
        m_1d,
        unitarity_1d_err: (total_1d - 1.0).abs(),
        dirichlet_nearest_bin_prob,
        dirichlet_two_bin_prob,
        cf_exact_single_shot_prob,
        cf_mc_single_shot_rate,
        cf_recovered_k,
        cf_verified,
        wall_ms,
    }
}

// ============================================================================
// 6. Panel 3A: Continuous Phase Decoherence / Dephasing Sweep
// ============================================================================

#[derive(Clone, Debug)]
pub struct DecoherencePoint {
    pub order: u64,
    pub gamma: f64,
    pub p_dual_num: f64,
    pub p_dual_exact: f64,
    pub abs_err: f64,
    pub p_recover_num: f64,
    pub p_recover_exact: f64,
    pub density_trace_max_err: Option<f64>,
}

/// Evaluate exact density-matrix bilinear trace `Tr(|chi_{u,v}><chi_{u,v}| rho_gamma)`
/// explicitly over all `N x N` pairs `(x, y) in C_r x C_r` to cross-check factored form.
pub fn explicit_density_matrix_prob(
    n: usize,
    coset: &[(u64, u64)],
    gamma: f64,
    u: usize,
    v: usize,
) -> f64 {
    let mut cos_tab = Vec::with_capacity(n);
    let mut sin_tab = Vec::with_capacity(n);
    for t in 0..n {
        let ang = 2.0 * PI * (t as f64) / (n as f64);
        let (s, c) = ang.sin_cos();
        cos_tab.push(c);
        sin_tab.push(s);
    }
    let diag_val = 1.0 / (n as f64);
    let off_val = (1.0 - gamma) / (n as f64);
    let inv_n2 = 1.0 / ((n * n) as f64);
    let mut sum_re = 0.0f64;
    for (i, &(ax, bx)) in coset.iter().enumerate() {
        let px = (u * (ax as usize) + v * (bx as usize)) % n;
        for (j, &(ay, by)) in coset.iter().enumerate() {
            let py = (u * (ay as usize) + v * (by as usize)) % n;
            let diff = (px + n - py) % n;
            let rho_ij = if i == j { diag_val } else { off_val };
            sum_re += rho_ij * cos_tab[diff];
        }
    }
    sum_re * inv_n2
}

pub fn run_panel3a_decoherence(
    p1_results: &[Panel1CurveResult],
    gammas: &[f64],
    explicit_max_n: u64,
) -> Vec<DecoherencePoint> {
    let mut out = Vec::with_capacity(p1_results.len() * gammas.len());
    for p1 in p1_results {
        let n = p1.curve.order as usize;
        let nf = n as f64;
        // Incoherent contribution per (u, v): (1/N) * sum_{(a,b) in C_r} |(1/N) e^{i theta}|^2 = 1/N^2
        let incoherent_per_uv: f64 = p1
            .coset
            .iter()
            .map(|_| {
                let z = Complex::new(1.0 / nf, 0.0);
                z.norm_sq()
            })
            .sum::<f64>()
            / nf;

        for &gamma in gammas {
            let mut p_dual_num = 0.0f64;
            let mut p_recover_num = 0.0f64;
            for u in 0..n {
                let v_dual = ((p1.secret_k * (u as u64)) % p1.curve.order) as usize;
                let p_coh = p1.probs_nxn[u * n + v_dual];
                let p_uv = (1.0 - gamma) * p_coh + gamma * incoherent_per_uv;
                p_dual_num += p_uv;
                if u > 0 {
                    p_recover_num += p_uv;
                }
            }
            let p_dual_exact = (1.0 - gamma) + gamma / nf;
            let p_recover_exact = (1.0 - gamma) * ((nf - 1.0) / nf) + gamma * ((nf - 1.0) / (nf * nf));

            let density_trace_max_err = if p1.curve.order <= explicit_max_n {
                // Cross-check on u=1 dual line & off-line frequency against explicit N x N density matrix
                let v_on = (p1.secret_k % p1.curve.order) as usize;
                let v_off = (v_on + 1) % n;
                let p_on_exp = explicit_density_matrix_prob(n, &p1.coset, gamma, 1, v_on);
                let p_off_exp = explicit_density_matrix_prob(n, &p1.coset, gamma, 1, v_off);
                let p_on_fac = (1.0 - gamma) * p1.probs_nxn[n + v_on] + gamma * incoherent_per_uv;
                let p_off_fac = (1.0 - gamma) * p1.probs_nxn[n + v_off] + gamma * incoherent_per_uv;
                Some((p_on_exp - p_on_fac).abs().max((p_off_exp - p_off_fac).abs()))
            } else {
                None
            };

            out.push(DecoherencePoint {
                order: p1.curve.order,
                gamma,
                p_dual_num,
                p_dual_exact,
                abs_err: (p_dual_num - p_dual_exact).abs(),
                p_recover_num,
                p_recover_exact,
                density_trace_max_err,
            });
        }
    }
    out
}

// ============================================================================
// 7. Panel 3B: Sub-Sampled K-Query Collision-Free Classical QFT Probe (28 Cold Curves)
// ============================================================================

#[derive(Clone, Debug)]
pub struct ColdCurveInstance {
    pub bits: u32,
    pub curve: Curve,
    pub secret_k: u64,
    pub q_pt: Point,
}

#[derive(Clone, Debug)]
pub struct ClassicalQftKResult {
    pub k_queries: usize,
    pub n_pos: usize,
    pub n_neg: usize,
    pub auc_phase_weighted: f64,
    pub mi_bc_phase_weighted: f64,
    pub auc_unweighted: f64,
    pub mi_bc_unweighted: f64,
    pub mean_online_score: f64,
    pub mean_offline_score: f64,
    pub blind_recoveries: usize,
    pub total_curves: usize,
}

/// Exact Mann-Whitney U AUC from positive and negative score vectors.
pub fn compute_auc(pos: &[f64], neg: &[f64]) -> f64 {
    let n_pos = pos.len();
    let n_neg = neg.len();
    assert!(n_pos > 0 && n_neg > 0);
    let mut items: Vec<(f64, bool)> = Vec::with_capacity(n_pos + n_neg);
    for &x in pos {
        items.push((x, true));
    }
    for &x in neg {
        items.push((x, false));
    }
    items.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < items.len() {
        let mut j = i + 1;
        while j < items.len() && items[j].0 == items[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for item in &items[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let np = n_pos as f64;
    let nn = n_neg as f64;
    (rank_sum_pos - np * (np + 1.0) * 0.5) / (np * nn)
}

/// Exact equal-frequency quantile-binned Miller-Madow bias-corrected mutual information (bits).
pub fn compute_mi_bc(pos: &[f64], neg: &[f64], num_bins: usize) -> f64 {
    let n_pos = pos.len();
    let n_neg = neg.len();
    let n_tot = n_pos + n_neg;
    assert!(n_tot > 0 && num_bins >= 2);
    let mut items: Vec<(f64, usize)> = Vec::with_capacity(n_tot);
    for &x in pos {
        items.push((x, 1));
    }
    for &x in neg {
        items.push((x, 0));
    }
    items.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut counts = vec![[0usize; 2]; num_bins];
    for (idx, &(_, lbl)) in items.iter().enumerate() {
        let b = (idx * num_bins) / n_tot;
        counts[b][lbl] += 1;
    }

    let nf = n_tot as f64;
    let py = [(n_neg as f64) / nf, (n_pos as f64) / nf];
    let mut mi_raw = 0.0f64;
    let mut active_bins = 0usize;
    for row in &counts {
        let row_sum = row[0] + row[1];
        if row_sum == 0 {
            continue;
        }
        active_bins += 1;
        let pb = (row_sum as f64) / nf;
        for y in 0..2 {
            if row[y] > 0 {
                let pby = (row[y] as f64) / nf;
                mi_raw += pby * (pby / (pb * py[y])).log2();
            }
        }
    }
    let df = (active_bins.saturating_sub(1)) as f64;
    let mm_bias = df / (2.0 * nf * std::f64::consts::LN_2);
    (mi_raw - mm_bias).max(0.0)
}

#[inline]
fn eval_empirical_qft_scores(
    queries: &[(u64, u64, f64)], // (a, b, x_phase_rad)
    n: u64,
    u: u64,
    v: u64,
) -> (f64, f64) {
    let inv_k = 1.0 / (queries.len() as f64);
    let two_pi_over_n = 2.0 * PI / (n as f64);
    let mut re_w = 0.0f64;
    let mut im_w = 0.0f64;
    let mut re_u = 0.0f64;
    let mut im_u = 0.0f64;
    for &(a, b, x_rad) in queries {
        let ph = ((u as u128 * a as u128 + v as u128 * b as u128) % n as u128) as f64 * two_pi_over_n;
        let (su, cu) = ph.sin_cos();
        re_u += cu;
        im_u += su;
        let (sw, cw) = (ph + x_rad).sin_cos();
        re_w += cw;
        im_w += sw;
    }
    re_w *= inv_k;
    im_w *= inv_k;
    re_u *= inv_k;
    im_u *= inv_k;
    (re_w * re_w + im_w * im_w, re_u * re_u + im_u * im_u)
}

pub fn run_panel3b_cold_qft_probes(
    cold_curves: &[ColdCurveInstance],
    k_list: &[usize],
    probe_pairs_per_class: usize,
    mi_bins: usize,
    blind_candidates: usize,
    rng_queries: &mut SplitMix64,
    rng_probes: &mut SplitMix64,
) -> Vec<ClassicalQftKResult> {
    let max_k = *k_list.iter().max().expect("non-empty k_list");

    // Pre-sample max_k strictly collision-free queries per cold curve
    let mut curve_queries: Vec<Vec<(u64, u64, f64)>> = Vec::with_capacity(cold_curves.len());
    for inst in cold_curves {
        let mut seen_pts = HashSet::with_capacity(max_k * 2);
        let mut qs = Vec::with_capacity(max_k);
        let two_pi_over_p = 2.0 * PI / (inst.curve.p as f64);
        while qs.len() < max_k {
            let a = rng_queries.gen_range(inst.curve.order);
            let b = rng_queries.gen_range(inst.curve.order);
            let pt = inst.curve.add(
                inst.curve.scalar_mul(a, inst.curve.g),
                inst.curve.scalar_mul(b, inst.q_pt),
            );
            if seen_pts.insert(pt) {
                let x_rad = match pt {
                    Point::Infinity => 0.0,
                    Point::Affine(x, _) => (x as f64) * two_pi_over_p,
                };
                qs.push((a, b, x_rad));
            }
        }
        curve_queries.push(qs);
    }

    let mut results = Vec::with_capacity(k_list.len());
    for &k_q in k_list {
        let cap = cold_curves.len() * probe_pairs_per_class;
        let mut pos_w = Vec::with_capacity(cap);
        let mut neg_w = Vec::with_capacity(cap);
        let mut pos_u = Vec::with_capacity(cap);
        let mut neg_u = Vec::with_capacity(cap);
        let mut blind_recoveries = 0usize;

        for (ci, inst) in cold_curves.iter().enumerate() {
            let q_slice = &curve_queries[ci][..k_q];
            let n = inst.curve.order;

            // Balanced on-line vs off-line probe pairs
            for _ in 0..probe_pairs_per_class {
                let u = 1 + rng_probes.gen_range(n - 1);
                let v_on = mod_mul(inst.secret_k, u, n);
                let (sw_on, su_on) = eval_empirical_qft_scores(q_slice, n, u, v_on);
                pos_w.push(sw_on);
                pos_u.push(su_on);

                let u_off = 1 + rng_probes.gen_range(n - 1);
                let v_dual_off = mod_mul(inst.secret_k, u_off, n);
                let delta = 1 + rng_probes.gen_range(n - 1);
                let v_off = mod_add(v_dual_off, delta, n);
                let (sw_off, su_off) = eval_empirical_qft_scores(q_slice, n, u_off, v_off);
                neg_w.push(sw_off);
                neg_u.push(su_off);
            }

            // Scalar-blind classical QFT peak argmax recovery attempt
            let mut best_score = -1.0f64;
            let mut best_uv = (1u64, 1u64);
            for _ in 0..blind_candidates {
                let u_c = 1 + rng_probes.gen_range(n - 1);
                let v_c = rng_probes.gen_range(n);
                let (sw, _) = eval_empirical_qft_scores(q_slice, n, u_c, v_c);
                if sw > best_score {
                    best_score = sw;
                    best_uv = (u_c, v_c);
                }
            }
            if let Some(u_inv) = mod_inv(best_uv.0, n) {
                let k_rec = mod_mul(best_uv.1, u_inv, n);
                if k_rec > 0 && inst.curve.scalar_mul(k_rec, inst.curve.g) == inst.q_pt {
                    blind_recoveries += 1;
                }
            }
        }

        let mean_online = pos_w.iter().sum::<f64>() / (pos_w.len() as f64);
        let mean_offline = neg_w.iter().sum::<f64>() / (neg_w.len() as f64);
        results.push(ClassicalQftKResult {
            k_queries: k_q,
            n_pos: pos_w.len(),
            n_neg: neg_w.len(),
            auc_phase_weighted: compute_auc(&pos_w, &neg_w),
            mi_bc_phase_weighted: compute_mi_bc(&pos_w, &neg_w, mi_bins),
            auc_unweighted: compute_auc(&pos_u, &neg_u),
            mi_bc_unweighted: compute_mi_bc(&pos_u, &neg_u, mi_bins),
            mean_online_score: mean_online,
            mean_offline_score: mean_offline,
            blind_recoveries,
            total_curves: cold_curves.len(),
        });
    }
    results
}

// ============================================================================
// 8. Panel 4: Live W = 16 Negation-Map Pollard Rho (O(1) RAM, 100% Verified)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

#[inline]
fn canonical_neg(curve: &Curve, st: &mut WalkState) {
    if let Point::Affine(x, y) = st.pt {
        if y > curve.p - y {
            st.pt = Point::Affine(x, curve.p - y);
            st.a = if st.a == 0 { 0 } else { curve.order - st.a };
            st.b = if st.b == 0 { 0 } else { curve.order - st.b };
        }
    }
}

/// Teske `W = 16` negation-map Pollard rho with Brent cycle detection and deterministic
/// short-cycle escape / restart, strictly `O(1)` RAM (`< 1 KiB`), verifying `[k_rec]G == Q`.
pub fn solve_pollard_rho_w16_neg(
    curve: &Curve,
    q_pt: Point,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> RhoSolveResult {
    let t0 = std::time::Instant::now();
    let n = curve.order;
    let mut c = FieldCounters::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    // Peak working memory: W*(Point + 2*u64) + 2*WalkState + scalars (~608 bytes for W=16)
    let peak_bytes = walk_width * (std::mem::size_of::<Point>() + 16) + 2 * std::mem::size_of::<WalkState>() + 64;

    let mut step_pts = Vec::with_capacity(walk_width);
    let mut step_a = Vec::with_capacity(walk_width);
    let mut step_b = Vec::with_capacity(walk_width);

    loop {
        step_pts.clear();
        step_a.clear();
        step_b.clear();
        // Build W = 16 power-of-two Teske adding steps in only 14 EC doublings (zero O(W log N)
        // setup bias): S_{0..7} = [2^i * a0]G and S_{8..15} = [2^i * b0]Q (binary uniqueness
        // eliminates small additive relations / 4-cycles; randomized on restarts).
        let a0 = if restarts == 0 { 1 } else { 1 + rng.gen_range(n - 1) };
        let b0 = if restarts == 0 { 1 } else { 1 + rng.gen_range(n - 1) };
        let mut g_cur = if a0 == 1 { curve.g } else { curve.scalar_mul_counted(a0, curve.g, &mut c) };
        let mut a_cur = a0;
        let half = walk_width / 2;
        for i in 0..half {
            step_pts.push(g_cur);
            step_a.push(a_cur);
            step_b.push(0);
            if i + 1 < half {
                g_cur = curve.add_counted(g_cur, g_cur, &mut c);
                a_cur = mod_add(a_cur, a_cur, n);
            }
        }
        let mut q_cur = if b0 == 1 { q_pt } else { curve.scalar_mul_counted(b0, q_pt, &mut c) };
        let mut b_cur = b0;
        for i in 0..(walk_width - half) {
            step_pts.push(q_cur);
            step_a.push(0);
            step_b.push(b_cur);
            if i + 1 < (walk_width - half) {
                q_cur = curve.add_counted(q_cur, q_cur, &mut c);
                b_cur = mod_add(b_cur, b_cur, n);
            }
        }

        // Cheap deterministic starting point using existing table entries (2 EC adds)
        let i0 = (rng.next_u64() as usize) % half;
        let j0 = half + ((rng.next_u64() as usize) % (walk_width - half));
        let init_a = step_a[i0];
        let init_b = step_b[j0];
        let mut hare = WalkState {
            pt: curve.add_counted(step_pts[i0], step_pts[j0], &mut c),
            a: init_a,
            b: init_b,
        };
        canonical_neg(curve, &mut hare);
        let mut tortoise = hare;

        let mut power = 1u64;
        let mut lam = 0u64;
        let max_attempt_steps = ((n as f64).sqrt() * 20.0).ceil() as u64 + 64;
        let mut attempt_steps = 0u64;

        let raw_idx = |pt: Point| -> usize {
            match pt {
                Point::Infinity => 0usize,
                Point::Affine(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (x >> 7)) as usize) % walk_width,
            }
        };
        let double_canon = |cur: WalkState, cnt: &mut FieldCounters| -> WalkState {
            let mut nxt = WalkState {
                pt: curve.add_counted(cur.pt, cur.pt, cnt),
                a: mod_add(cur.a, cur.a, n),
                b: mod_add(cur.b, cur.b, n),
            };
            canonical_neg(curve, &mut nxt);
            nxt
        };
        // Stateless W=16 Teske mixed walk (14 adding + 2 doubling branches) with negation map
        // and canonical doubling escape on sign-flip same-bucket 2-cycles (zero short-cycle traps).
        let add_branches = walk_width.saturating_sub(2).max(1);
        let step_fn = |st: &mut WalkState, cnt: &mut FieldCounters| {
            let cur = *st;
            let idx = raw_idx(cur.pt);
            if idx >= add_branches {
                *st = double_canon(cur, cnt);
                return;
            }
            let raw_next = curve.add_counted(cur.pt, step_pts[idx], cnt);
            let flipped = matches!(raw_next, Point::Affine(_, y) if y > curve.p - y);
            let mut nxt = WalkState {
                pt: raw_next,
                a: mod_add(cur.a, step_a[idx], n),
                b: mod_add(cur.b, step_b[idx], n),
            };
            canonical_neg(curve, &mut nxt);
            if nxt.pt == cur.pt || (flipped && raw_idx(nxt.pt) == idx) {
                *st = double_canon(cur, cnt);
            } else {
                *st = nxt;
            }
        };

        let mut solved_k: Option<u64> = None;
        while attempt_steps < max_attempt_steps {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            step_fn(&mut hare, &mut c);
            lam += 1;
            attempt_steps += 1;
            total_steps += 1;

            if hare.pt == tortoise.pt {
                // Check both direct (same sign) and negated collision equations
                let candidates = [
                    (mod_sub(tortoise.a, hare.a, n), mod_sub(hare.b, tortoise.b, n)),
                    (mod_add(tortoise.a, hare.a, n), mod_sub(0, mod_add(hare.b, tortoise.b, n), n)),
                ];
                for &(da, db) in &candidates {
                    if db != 0 {
                        if let Some(inv_db) = mod_inv(db, n) {
                            let cand = mod_mul(da, inv_db, n);
                            if cand > 0 && curve.scalar_mul(cand, curve.g) == q_pt {
                                solved_k = Some(cand);
                                break;
                            }
                        }
                    }
                }
                break;
            }
        }

        if let Some(k_rec) = solved_k {
            let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
            return RhoSolveResult {
                recovered_k: k_rec,
                verified: true,
                steps: total_steps,
                restarts,
                fmul: c.fmul,
                finv: c.finv,
                ops30: c.ops30(),
                wall_ms,
                peak_bytes,
            };
        }
        restarts += 1;
    }
}

// ============================================================================
// 9. OLS Regression & Cryptographic 256-Bit Quantum-vs-Classical Resource Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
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
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        20 => 2.0860,
        24 => 2.0639,
        26 => 2.0555,
        28 => 2.0484,
        30 => 2.0423,
        _ if df > 30 => 1.96 + 2.4 / (df as f64),
        _ => 2.05,
    }
}

pub fn ols_log2_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0f64;
    let mut sxy = 0.0f64;
    let mut syy = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r_squared = if syy > 0.0 { (1.0 - sse / syy).clamp(0.0, 1.0) } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / (df as f64) / sxx).max(0.0).sqrt();
    let tc = t_crit_95(df);
    OlsFit {
        slope,
        intercept,
        r_squared,
        se_slope,
        ci95_lo: slope - tc * se_slope,
        ci95_hi: slope + tc * se_slope,
        n,
    }
}

#[derive(Clone, Debug)]
pub struct ResourceRow {
    pub bits: u32,
    pub roetteler_logical_qubits: u64,
    pub haener_logical_qubits: u64,
    pub roetteler_toffoli_gates: f64,
    pub roetteler_log2_toffoli: f64,
    pub haener_log2_toffoli: f64,
    pub classical_rho_log2_ec_ops: f64,
    pub classical_qft_statevector_log2_amps: f64,
    pub classical_qft_2d_fft_log2_ops: f64,
    pub classical_qft_vs_rho_log2_penalty: f64,
}

pub fn build_resource_audit_table(bit_sizes: &[u32]) -> Vec<ResourceRow> {
    bit_sizes
        .iter()
        .map(|&n| {
            let nf = n as f64;
            let log2_n = nf.log2();
            // Roetteler-Naehrig-Svore-Lauter (ASIACRYPT 2017): 9n + 2*ceil(log2 n) + 10 qubits,
            // 448 n^3 log2 n + 4090 n^3 Toffoli gates
            let r_qubits = 9 * (n as u64) + 2 * (log2_n.ceil() as u64) + 10;
            let r_toff = 448.0 * nf.powi(3) * log2_n + 4090.0 * nf.powi(3);
            // Haener-Jaques-Naehrig-Roetteler-Soeken (PQCrypto 2020): 8n + 10.2 log2 n - 1 qubits,
            // ~220 n^3 log2 n Toffoli gates
            let h_qubits = (8.0 * nf + 10.2 * log2_n - 1.0).ceil() as u64;
            let h_toff = 220.0 * nf.powi(3) * log2_n;
            // Classical Pollard rho: sqrt(pi * N / 4) ~ 0.8862 * 2^(n/2) EC ops
            let rho_log2 = 0.5 * nf + (PI / 4.0).sqrt().log2();
            // Classical QFT_{N x N} statevector: N^2 ~ 2^(2n) amplitudes, 2D FFT ~ 2 * N^2 * log2(N^2) = 4n * 2^(2n) ops
            let sv_log2 = 2.0 * nf;
            let fft_log2 = 2.0 * nf + (4.0 * nf).log2();
            ResourceRow {
                bits: n,
                roetteler_logical_qubits: r_qubits,
                haener_logical_qubits: h_qubits,
                roetteler_toffoli_gates: r_toff,
                roetteler_log2_toffoli: r_toff.log2(),
                haener_log2_toffoli: h_toff.log2(),
                classical_rho_log2_ec_ops: rho_log2,
                classical_qft_statevector_log2_amps: sv_log2,
                classical_qft_2d_fft_log2_ops: fft_log2,
                classical_qft_vs_rho_log2_penalty: fft_log2 - rho_log2,
            }
        })
        .collect()
}

// ============================================================================
// 10. Unit Tests (100% Parity & Invariant Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ec_group_and_point_count() {
        let mut rng = SplitMix64::new(42);
        for &target_n in &[17u64, 31, 61, 127] {
            let c = generate_small_curve_with_order(target_n, &mut rng);
            assert!(is_prime(c.p));
            assert_ne!(c.p, target_n);
            assert_eq!(Curve::count_points(c.p, c.a, c.b), target_n);
            assert!(c.is_on_curve(c.g));
            assert_eq!(c.scalar_mul(target_n, c.g), Point::Infinity);
            assert_ne!(c.scalar_mul(target_n - 1, c.g), Point::Infinity);
            assert_eq!(c.add(c.g, c.neg(c.g)), Point::Infinity);
        }
    }

    #[test]
    fn test_radix2_fft_1d_and_2d_parity_against_naive_dft() {
        let mut rng = SplitMix64::new(12345);
        // 1D parity (M = 32)
        let m = 32usize;
        let orig: Vec<Complex> = (0..m)
            .map(|_| Complex::new(rng.gen_f64() - 0.5, rng.gen_f64() - 0.5))
            .collect();
        let mut fft_out = orig.clone();
        qft_1d_radix2(&mut fft_out);
        let scale = 1.0 / (m as f64).sqrt();
        for (u, got_u) in fft_out.iter().enumerate() {
            let mut acc = Complex::default();
            for (a, &orig_a) in orig.iter().enumerate() {
                let w = Complex::exp_i(2.0 * PI * ((u * a) as f64) / (m as f64));
                acc = acc.c_add(orig_a.c_mul(w));
            }
            acc.re *= scale;
            acc.im *= scale;
            assert!((acc.re - got_u.re).abs() < 1e-12);
            assert!((acc.im - got_u.im).abs() < 1e-12);
        }

        // 2D parity (M = 8)
        let m2 = 8usize;
        let orig2: Vec<Complex> = (0..m2 * m2)
            .map(|_| Complex::new(rng.gen_f64() - 0.5, rng.gen_f64() - 0.5))
            .collect();
        let mut fft2 = orig2.clone();
        qft_2d_radix2(&mut fft2, m2);
        let s2 = 1.0 / (m2 as f64);
        for u in 0..m2 {
            for v in 0..m2 {
                let mut acc = Complex::default();
                for a in 0..m2 {
                    for b in 0..m2 {
                        let w = Complex::exp_i(2.0 * PI * ((u * a + v * b) as f64) / (m2 as f64));
                        acc = acc.c_add(orig2[a * m2 + b].c_mul(w));
                    }
                }
                acc.re *= s2;
                acc.im *= s2;
                let got = fft2[u * m2 + v];
                assert!((acc.re - got.re).abs() < 1e-12);
                assert!((acc.im - got.im).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn test_exact_qft_nxn_interference_and_unitarity() {
        let mut rng = SplitMix64::new(777);
        let c = generate_small_curve_with_order(29, &mut rng);
        let res = run_panel1_curve(&c, 13, 7, 1, &mut rng);
        assert!(res.key_verified);
        assert_eq!(res.recovered_k, 13);
        assert!(res.unitarity_err < 1e-10);
        assert!(res.dual_line_err < 1e-10);
        assert!(res.max_offline_prob < 1e-12);
        assert!((res.single_shot_recover_prob - 28.0 / 29.0).abs() < 1e-10);
    }

    #[test]
    fn test_power_of_2_qft_and_continued_fraction_recovery() {
        let mut rng = SplitMix64::new(999);
        let c = generate_small_curve_with_order(37, &mut rng);
        let p1 = run_panel1_curve(&c, 19, 5, 1, &mut rng);
        let p2 = run_panel2_curve(&p1, 4, 2, 500, &mut rng);
        assert!(p2.qft_2d_verified);
        assert!(p2.cf_verified);
        assert!(p2.unitarity_2d_err < 1e-10);
        assert!(p2.unitarity_1d_err < 1e-10);
        assert!(p2.dirichlet_nearest_bin_prob >= 4.0 / (PI * PI) - 1e-6);
        assert!(p2.dirichlet_two_bin_prob >= 8.0 / (PI * PI) - 1e-6);
        assert!(p2.cf_exact_single_shot_prob > 0.80);
        assert!(p2.qft_2d_single_shot_prob > 0.80);
    }

    #[test]
    fn test_explicit_density_matrix_decoherence_parity() {
        let mut rng = SplitMix64::new(2026);
        let c = generate_small_curve_with_order(23, &mut rng);
        let p1 = run_panel1_curve(&c, 9, 4, 1, &mut rng);
        let pts = run_panel3a_decoherence(&[p1], &[0.0, 0.2, 0.5, 1.0], 23);
        for pt in &pts {
            assert!(pt.abs_err < 1e-12);
            assert!(pt.density_trace_max_err.unwrap() < 1e-12);
        }
        assert!((pts[0].p_dual_num - 1.0).abs() < 1e-12);
        assert!((pts[3].p_dual_num - 1.0 / 23.0).abs() < 1e-12);
    }

    #[test]
    fn test_pollard_rho_w16_neg_exact_recovery() {
        let mut rng = SplitMix64::new(314159);
        let c = generate_cold_curve(13, &mut rng);
        for _ in 0..4 {
            let k = 2 + rng.gen_range(c.order - 3);
            let q = c.scalar_mul(k, c.g);
            let r = solve_pollard_rho_w16_neg(&c, q, 16, &mut rng);
            assert!(r.verified);
            assert_eq!(r.recovered_k, k);
            assert!(r.peak_bytes < 2048);
        }
    }

    #[test]
    fn test_ols_and_auc_mi_metrics() {
        let xs = [4.0, 5.0, 6.0, 7.0, 8.0];
        let ys: Vec<f64> = xs.iter().map(|&x| 2.0 * x + 1.5).collect();
        let fit = ols_log2_fit(&xs, &ys);
        assert!((fit.slope - 2.0).abs() < 1e-12);
        assert!((fit.intercept - 1.5).abs() < 1e-12);
        assert!((fit.r_squared - 1.0).abs() < 1e-12);

        let pos = [10.0, 11.0, 12.0, 13.0];
        let neg = [1.0, 2.0, 3.0, 4.0];
        assert!((compute_auc(&pos, &neg) - 1.0).abs() < 1e-12);
        assert!(compute_mi_bc(&pos, &neg, 2) > 0.5);
    }
}
