#![forbid(unsafe_code)]

use std::f64::consts::PI;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG (splitmix64-v1)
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
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

// ============================================================================
// 2. Minimal Zero-Dep JSON Parser for SEEDS.json
// ============================================================================

#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool(bool),
    Num(f64),
    Int(i64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(Vec<(String, JsonVal)>),
}

impl JsonVal {
    pub fn get(&self, key: &str) -> Option<&JsonVal> {
        if let JsonVal::Obj(entries) = self {
            for (k, v) in entries {
                if k == key {
                    return Some(v);
                }
            }
        }
        None
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Int(i) => *i as u64,
            JsonVal::Num(f) => *f as u64,
            _ => panic!("expected u64"),
        }
    }

    pub fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }

    pub fn as_f64(&self) -> f64 {
        match self {
            JsonVal::Num(f) => *f,
            JsonVal::Int(i) => *i as f64,
            _ => panic!("expected f64"),
        }
    }

    pub fn as_vec_u32(&self) -> Vec<u32> {
        match self {
            JsonVal::Arr(a) => a.iter().map(|v| v.as_u64() as u32).collect(),
            _ => panic!("expected array"),
        }
    }

    pub fn as_vec_usize(&self) -> Vec<usize> {
        match self {
            JsonVal::Arr(a) => a.iter().map(JsonVal::as_usize).collect(),
            _ => panic!("expected array"),
        }
    }

    pub fn as_vec_f64(&self) -> Vec<f64> {
        match self {
            JsonVal::Arr(a) => a.iter().map(JsonVal::as_f64).collect(),
            _ => panic!("expected array"),
        }
    }
}

pub fn parse_json(src: &str) -> Result<JsonVal, String> {
    let bytes = src.as_bytes();
    let mut pos = 0usize;
    let v = parse_value(bytes, &mut pos)?;
    skip_ws(bytes, &mut pos);
    if pos != bytes.len() {
        return Err(format!("trailing bytes at {pos}"));
    }
    Ok(v)
}

fn skip_ws(b: &[u8], pos: &mut usize) {
    while *pos < b.len() && matches!(b[*pos], b' ' | b'\n' | b'\r' | b'\t') {
        *pos += 1;
    }
}

fn parse_value(b: &[u8], pos: &mut usize) -> Result<JsonVal, String> {
    skip_ws(b, pos);
    if *pos >= b.len() {
        return Err("unexpected EOF".into());
    }
    match b[*pos] {
        b'{' => parse_obj(b, pos),
        b'[' => parse_arr(b, pos),
        b'"' => parse_str(b, pos).map(JsonVal::Str),
        b't' => {
            if b[*pos..].starts_with(b"true") {
                *pos += 4;
                Ok(JsonVal::Bool(true))
            } else {
                Err("invalid token".into())
            }
        }
        b'f' => {
            if b[*pos..].starts_with(b"false") {
                *pos += 5;
                Ok(JsonVal::Bool(false))
            } else {
                Err("invalid token".into())
            }
        }
        b'n' => {
            if b[*pos..].starts_with(b"null") {
                *pos += 4;
                Ok(JsonVal::Null)
            } else {
                Err("invalid token".into())
            }
        }
        b'-' | b'0'..=b'9' => parse_num(b, pos),
        c => Err(format!("unexpected byte {}", c as char)),
    }
}

fn parse_str(b: &[u8], pos: &mut usize) -> Result<String, String> {
    if b[*pos] != b'"' {
        return Err("expected quote".into());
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
            let e = b[*pos];
            *pos += 1;
            match e {
                b'"' => out.push('"'),
                b'\\' => out.push('\\'),
                b'/' => out.push('/'),
                b'n' => out.push('\n'),
                b'r' => out.push('\r'),
                b't' => out.push('\t'),
                _ => out.push(e as char),
            }
        } else {
            out.push(c as char);
        }
    }
    Err("unterminated string".into())
}

fn parse_num(b: &[u8], pos: &mut usize) -> Result<JsonVal, String> {
    let start = *pos;
    let mut is_float = false;
    if b[*pos] == b'-' {
        *pos += 1;
    }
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
    if *pos < b.len() && matches!(b[*pos], b'e' | b'E') {
        is_float = true;
        *pos += 1;
        if *pos < b.len() && matches!(b[*pos], b'+' | b'-') {
            *pos += 1;
        }
        while *pos < b.len() && b[*pos].is_ascii_digit() {
            *pos += 1;
        }
    }
    let s = std::str::from_utf8(&b[start..*pos]).map_err(|e| e.to_string())?;
    if is_float {
        s.parse::<f64>()
            .map(JsonVal::Num)
            .map_err(|e| e.to_string())
    } else {
        s.parse::<i64>()
            .map(JsonVal::Int)
            .map_err(|e| e.to_string())
    }
}

fn parse_arr(b: &[u8], pos: &mut usize) -> Result<JsonVal, String> {
    *pos += 1;
    let mut out = Vec::new();
    skip_ws(b, pos);
    if *pos < b.len() && b[*pos] == b']' {
        *pos += 1;
        return Ok(JsonVal::Arr(out));
    }
    loop {
        out.push(parse_value(b, pos)?);
        skip_ws(b, pos);
        if *pos >= b.len() {
            return Err("unterminated array".into());
        }
        match b[*pos] {
            b',' => *pos += 1,
            b']' => {
                *pos += 1;
                return Ok(JsonVal::Arr(out));
            }
            c => return Err(format!("expected , or ], got {}", c as char)),
        }
    }
}

fn parse_obj(b: &[u8], pos: &mut usize) -> Result<JsonVal, String> {
    *pos += 1;
    let mut out = Vec::new();
    skip_ws(b, pos);
    if *pos < b.len() && b[*pos] == b'}' {
        *pos += 1;
        return Ok(JsonVal::Obj(out));
    }
    loop {
        skip_ws(b, pos);
        let k = parse_str(b, pos)?;
        skip_ws(b, pos);
        if *pos >= b.len() || b[*pos] != b':' {
            return Err("expected :".into());
        }
        *pos += 1;
        let v = parse_value(b, pos)?;
        out.push((k, v));
        skip_ws(b, pos);
        if *pos >= b.len() {
            return Err("unterminated object".into());
        }
        match b[*pos] {
            b',' => *pos += 1,
            b'}' => {
                *pos += 1;
                return Ok(JsonVal::Obj(out));
            }
            c => return Err(format!("expected , or }}, got {}", c as char)),
        }
    }
}

// ============================================================================
// 3. Finite Field Arithmetic, Primality & Elliptic Curves over F_p
// ============================================================================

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

pub fn mod_inv_u128(a: u128, m: u128) -> Option<u128> {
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
    Some(t as u128)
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
        let mut x = mod_pow(a % n, d, n);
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

pub fn factor_distinct_primes(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push(n);
    }
    out
}

pub fn primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let factors = factor_distinct_primes(phi);
    for g in 2..p {
        let mut ok = true;
        for &f in &factors {
            if mod_pow(g, phi / f, p) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return g;
        }
    }
    unreachable!("prime p > 2 always has a primitive root");
}

pub fn random_prime_bits(rng: &mut SplitMix64, bits: u32, mod_m: u64, rem_r: u64, used: &[u64]) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let mut cand = lo + rng.gen_range(hi - lo + 1);
        cand |= 1;
        if mod_m > 1 {
            let cur = cand % mod_m;
            let diff = (rem_r + mod_m - cur) % mod_m;
            cand += diff;
            if cand > hi {
                continue;
            }
        }
        if is_prime_u64(cand) && !used.contains(&cand) {
            return cand;
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_smooth(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let num = mod_mul(1728 % self.p, mod_mul(4, a3, self.p), self.p);
        let den = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        mod_mul(num, mod_inv(den, self.p).unwrap(), self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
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
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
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

    pub fn find_point(&self, start_x: u64) -> Point {
        for dx in 0..self.p {
            let x = (start_x + dx) % self.p;
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, self.p), x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    return Point::Aff(x, y);
                }
            }
        }
        unreachable!("curve always has non-2-torsion affine point")
    }
}

pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut sum = 0i64;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        sum += legendre_symbol(rhs, p);
    }
    ((p as i64) + 1 + sum) as u64
}

/// Fast BSGS Hasse-interval point counting for larger primes (16..22b) when searching for prime-order curves.
pub fn find_prime_order_bsgs(p: u64, a: u64, b: u64) -> Option<(u64, Point)> {
    if !Curve::is_smooth(p, a, b) {
        return None;
    }
    if p <= (1u64 << 15) {
        let n = count_points_exact(p, a, b);
        if !is_prime_u64(n) {
            return None;
        }
        let dummy = Curve { p, a, b, n, g: Point::Inf };
        let g = dummy.find_point(1);
        return Some((n, g));
    }
    let dummy = Curve { p, a, b, n: 0, g: Point::Inf };
    let pt = dummy.find_point(1);
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
    let lo = p + 1 - bound;
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64) + 1;

    // Baby steps: j*pt for j = 0..m
    let mut baby: Vec<(u64, u64, u64)> = Vec::with_capacity(m as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        match cur {
            Point::Inf => baby.push((u64::MAX, u64::MAX, j)),
            Point::Aff(x, y) => baby.push((x, y, j)),
        }
        cur = dummy.add(cur, pt);
    }
    baby.sort_unstable();

    let step = dummy.mul(m, pt);
    let mut candidates = Vec::new();
    let mut cur_g = dummy.mul(lo, pt);
    for i in 0..=m {
        // Check if -cur_g is in baby => cur_g + j*pt = O => (lo + i*m + j)*pt = O
        let neg_g = dummy.neg(cur_g);
        let key = match neg_g {
            Point::Inf => (u64::MAX, u64::MAX),
            Point::Aff(x, y) => (x, y),
        };
        if let Ok(idx) = baby.binary_search_by_key(&key, |&(x, y, _)| (x, y)) {
            let j = baby[idx].2;
            let ord = lo + i * m + j;
            if ord >= lo && ord <= hi && is_prime_u64(ord) {
                candidates.push(ord);
            }
        }
        cur_g = dummy.add(cur_g, step);
    }
    if candidates.len() != 1 {
        return None;
    }
    let n = candidates[0];
    // Confirm on a second independent point!
    let pt2 = dummy.find_point(p / 3 + 7);
    if dummy.mul(n, pt2) == Point::Inf {
        Some((n, pt))
    } else {
        None
    }
}

pub fn generate_cold_prime_curve(rng: &mut SplitMix64, bits: u32, used_p: &mut Vec<u64>) -> Curve {
    loop {
        let p = random_prime_bits(rng, bits, 1, 0, used_p);
        for _ in 0..200 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Curve::is_smooth(p, a, b) {
                continue;
            }
            if let Some((n, g)) = find_prime_order_bsgs(p, a, b) {
                if n == p {
                    continue; // exclude anomalous
                }
                let c = Curve { p, a, b, n, g };
                let j = c.j_invariant();
                if j == 0 || j == 1728 % p {
                    continue; // exclude j=0, 1728 CM curves
                }
                assert!(c.is_on_curve(g));
                assert_eq!(c.mul(n, g), Point::Inf);
                used_p.push(p);
                return c;
            }
        }
    }
}

pub fn generate_anomalous_curve(rng: &mut SplitMix64, bits: u32, used_p: &mut Vec<u64>) -> Curve {
    loop {
        let p = random_prime_bits(rng, bits, 1, 0, used_p);
        for _ in 0..800 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Curve::is_smooth(p, a, b) {
                continue;
            }
            let n = count_points_exact(p, a, b);
            if n == p {
                let dummy = Curve { p, a, b, n, g: Point::Inf };
                let g = dummy.find_point(1);
                let c = Curve { p, a, b, n, g };
                // Verify naive lift (a, b) mod p^2 is non-canonical (psi(G) != 0)
                if let Some(psi_g) = smart_padic_log(&c, g) {
                    if psi_g != 0 {
                        used_p.push(p);
                        return c;
                    }
                }
            }
        }
    }
}

// ============================================================================
// 4. Live Smart p-Adic Hensel Lift over Z / p^2 Z (Exact u128 Arithmetic)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct PadicPoint {
    x: u128,
    y: u128,
}

fn padic_add(p1: PadicPoint, p2: PadicPoint, a: u128, p2_mod: u128) -> Option<PadicPoint> {
    let lam = if p1.x == p2.x && p1.y == p2.y {
        let num = (3u128 * ((p1.x * p1.x) % p2_mod) + a) % p2_mod;
        let den = (2u128 * p1.y) % p2_mod;
        (num * mod_inv_u128(den, p2_mod)?) % p2_mod
    } else {
        let num = (p2.y + p2_mod - p1.y) % p2_mod;
        let den = (p2.x + p2_mod - p1.x) % p2_mod;
        (num * mod_inv_u128(den, p2_mod)?) % p2_mod
    };
    let x3 = ((lam * lam) % p2_mod + 2 * p2_mod - p1.x - p2.x) % p2_mod;
    let y3 = ((lam * ((p1.x + p2_mod - x3) % p2_mod)) % p2_mod + p2_mod - p1.y) % p2_mod;
    Some(PadicPoint { x: x3, y: y3 })
}

fn padic_mul(mut k: u64, mut base: PadicPoint, a: u128, p2_mod: u128) -> Option<PadicPoint> {
    assert!(k > 0);
    let mut acc: Option<PadicPoint> = None;
    while k > 0 {
        if k & 1 == 1 {
            acc = match acc {
                None => Some(base),
                Some(cur) => Some(padic_add(cur, base, a, p2_mod)?),
            };
        }
        k >>= 1;
        if k > 0 {
            base = padic_add(base, base, a, p2_mod)?;
        }
    }
    acc
}

/// Evaluates the Smart formal-group p-adic logarithm psi(P) = (-(x([p]P~)/y([p]P~))/p) mod p.
/// Uses Q1 = [(p-1)/2]P~ and Q2 = Q1 + P~ = [(p+1)/2]P~ so Q1 + Q2 = [p]P~ without dividing by p.
pub fn smart_padic_log(curve: &Curve, pt: Point) -> Option<u64> {
    let (x0, y0) = match pt {
        Point::Inf => return Some(0),
        Point::Aff(x, y) => (x as u128, y as u128),
    };
    let p = curve.p as u128;
    let p2_mod = p * p;
    let a = curve.a as u128;
    let b = curve.b as u128;

    // Hensel lift (x0, y0) to (x0, y_lift) satisfying y_lift^2 == x0^3 + a*x0 + b (mod p^2)
    let rhs = (((x0 * x0) % p2_mod) * x0 + a * x0 + b) % p2_mod;
    let lhs0 = (y0 * y0) % p2_mod;
    let diff = (rhs + p2_mod - lhs0) % p2_mod;
    if !diff.is_multiple_of(p) {
        return None;
    }
    let q_quot = (diff / p) as u64;
    let inv_2y = mod_inv((2 * y0 % p) as u64, curve.p)?;
    let t = mod_mul(q_quot, inv_2y, curve.p) as u128;
    let y_lift = (y0 + t * p) % p2_mod;
    debug_assert_eq!((y_lift * y_lift) % p2_mod, rhs);

    let p_tilde = PadicPoint { x: x0, y: y_lift };
    let half = (curve.p - 1) / 2;
    let q1 = padic_mul(half, p_tilde, a, p2_mod)?;
    let q2 = padic_add(q1, p_tilde, a, p2_mod)?;

    // Exact mod p^2 identity: t(Q1 + Q2) = -x3/y3 == (x2 - x1) / (y2 - y1) (mod p^2)
    let dx = (q2.x + p2_mod - q1.x) % p2_mod;
    if !dx.is_multiple_of(p) {
        return None;
    }
    let u = (dx / p) as u64;
    let dy_mod_p = ((q2.y + p2_mod - q1.y) % p) as u64;
    let inv_dy = mod_inv(dy_mod_p, curve.p)?;
    Some(mod_mul(u, inv_dy, curve.p))
}

// ============================================================================
// 5. Panel 1 — Exact CM Jacobi/Gauss Sums, Linear/Smart 2D Weyl Spikes, Weil-Bombieri
// ============================================================================

#[derive(Clone, Debug)]
pub struct CmJacobiRow {
    pub kind: &'static str,
    pub p: u64,
    pub bits: u32,
    pub param: u64,
    pub direct_order: u64,
    pub direct_trace: i64,
    pub jacobi_trace: i64,
    pub trace_exact: bool,
    pub jacobi_norm_sq: u64,
    pub norm_exact: bool,
    pub gauss_jacobi_err: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1aResult {
    pub rows: Vec<CmJacobiRow>,
    pub total: usize,
    pub exact_traces: usize,
    pub exact_norms: usize,
    pub max_gauss_jacobi_err: f64,
}

pub fn run_panel1a(rng: &mut SplitMix64, bits_list: &[u32]) -> Panel1aResult {
    let mut rows = Vec::new();
    let mut used_p = Vec::new();

    // 12 primes p == 1 mod 4 for j = 1728: y^2 = x^3 - D*x
    for &bits in bits_list {
        let p = random_prime_bits(rng, bits, 4, 1, &used_p);
        used_p.push(p);
        let d_param = 1 + rng.gen_range(p - 1);
        let a_coeff = (p - d_param) % p;
        let order = count_points_exact(p, a_coeff, 0);
        let direct_trace = (p as i64) + 1 - (order as i64);

        let g = primitive_root(p);
        let mut dlog = vec![0u64; p as usize];
        let mut cur = 1u64;
        for k in 0..(p - 1) {
            dlog[cur as usize] = k;
            cur = mod_mul(cur, g, p);
        }

        // Quartic character chi4(g^k) = i^(k mod 4), Legendre rho(g^k) = (-1)^k
        // Exact Z[i] Jacobi sum J(chi4, rho) = sum_{v=2}^{p-1} chi4(v) * rho(1 - v)
        let mut j_re = 0i64;
        let mut j_im = 0i64;
        for v in 2..p {
            let k_v = dlog[v as usize];
            let k_1mv = dlog[(p + 1 - v) as usize];
            let rho_val = if k_1mv.is_multiple_of(2) { 1i64 } else { -1i64 };
            match k_v % 4 {
                0 => j_re += rho_val,
                1 => j_im += rho_val,
                2 => j_re -= rho_val,
                3 => j_im -= rho_val,
                _ => unreachable!(),
            }
        }
        let norm_sq = (j_re * j_re + j_im * j_im) as u64;
        // conj(chi4(D)) = (-i)^(dlog[D] mod 4)
        let kd = dlog[d_param as usize] % 4;
        let prod_re = match kd {
            0 => j_re,
            1 => j_im,   // (-i)*(a + bi) = b - ai
            2 => -j_re,  // (-1)*(a + bi) = -a - bi
            3 => -j_im,  // (+i)*(a + bi) = -b + ai
            _ => unreachable!(),
        };
        let jacobi_trace = -2 * prod_re;

        // Verify complex Gauss-sum product: g(chi4)*g(rho)/g(chi4*rho) == J(chi4, rho)
        let two_pi_over_p = 2.0 * PI / (p as f64);
        let (mut g4_re, mut g4_im) = (0.0f64, 0.0f64);
        let (mut g2_re, mut g2_im) = (0.0f64, 0.0f64);
        let (mut g42_re, mut g42_im) = (0.0f64, 0.0f64);
        for x in 1..p {
            let ang = two_pi_over_p * (x as f64);
            let (s, c) = ang.sin_cos();
            let kx = dlog[x as usize];
            let r = if kx.is_multiple_of(2) { 1.0 } else { -1.0 };
            g2_re += r * c;
            g2_im += r * s;
            let (c4_re, c4_im) = match kx % 4 {
                0 => (1.0, 0.0),
                1 => (0.0, 1.0),
                2 => (-1.0, 0.0),
                3 => (0.0, -1.0),
                _ => unreachable!(),
            };
            g4_re += c4_re * c - c4_im * s;
            g4_im += c4_re * s + c4_im * c;
            // chi4 * rho = chi4^3 = conj(chi4)
            let (c42_re, c42_im) = (c4_re, -c4_im);
            g42_re += c42_re * c - c42_im * s;
            g42_im += c42_re * s + c42_im * c;
        }
        let num_re = g4_re * g2_re - g4_im * g2_im;
        let num_im = g4_re * g2_im + g4_im * g2_re;
        let den = g42_re * g42_re + g42_im * g42_im;
        let q_re = (num_re * g42_re + num_im * g42_im) / den;
        let q_im = (num_im * g42_re - num_re * g42_im) / den;
        let err = ((q_re - j_re as f64).powi(2) + (q_im - j_im as f64).powi(2)).sqrt();

        rows.push(CmJacobiRow {
            kind: "j=1728",
            p,
            bits,
            param: d_param,
            direct_order: order,
            direct_trace,
            jacobi_trace,
            trace_exact: direct_trace == jacobi_trace,
            jacobi_norm_sq: norm_sq,
            norm_exact: norm_sq == p,
            gauss_jacobi_err: err,
        });
    }

    // 12 primes p == 1 mod 3 for j = 0: y^2 = x^3 + B
    for &bits in bits_list {
        let p = random_prime_bits(rng, bits, 6, 1, &used_p);
        used_p.push(p);
        let b_param = 1 + rng.gen_range(p - 1);
        let order = count_points_exact(p, 0, b_param);
        let direct_trace = (p as i64) + 1 - (order as i64);

        let g = primitive_root(p);
        let mut dlog = vec![0u64; p as usize];
        let mut cur = 1u64;
        for k in 0..(p - 1) {
            dlog[cur as usize] = k;
            cur = mod_mul(cur, g, p);
        }

        // Exact Z[zeta_6] arithmetic: a + b*zeta_6 with zeta_6^2 = zeta_6 - 1
        // zeta_6^0 = (1, 0), ^1 = (0, 1), ^2 = (-1, 1), ^3 = (-1, 0), ^4 = (0, -1), ^5 = (1, -1)
        // chi3(g^k) = zeta_6^(2k mod 6)
        let z6_pow = [(1i64, 0i64), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)];
        let mut ja = 0i64;
        let mut jb = 0i64;
        for v in 2..p {
            let k_v = dlog[v as usize];
            let k_1mv = dlog[(p + 1 - v) as usize];
            let rho_val = if k_1mv.is_multiple_of(2) { 1i64 } else { -1i64 };
            let (za, zb) = z6_pow[((2 * k_v) % 6) as usize];
            ja += rho_val * za;
            jb += rho_val * zb;
        }
        // Norm in Z[zeta_6]: |a + b*zeta_6|^2 = a^2 + a*b + b^2
        let norm_sq = (ja * ja + ja * jb + jb * jb) as u64;
        // Multiply J = (ja, jb) by conj(chi6(B)) = zeta_6^((-dlog[B]) mod 6)
        let kb = (6 - (dlog[b_param as usize] % 6)) % 6;
        let (ca, cb) = z6_pow[kb as usize];
        // (ca + cb*z)(ja + jb*z) = (ca*ja - cb*jb) + (ca*jb + cb*ja + cb*jb)*z
        let pa = ca * ja - cb * jb;
        let pb = ca * jb + cb * ja + cb * jb;
        // 2 * Re(pa + pb*zeta_6) = 2*pa + pb
        let jacobi_trace = -(2 * pa + pb);

        // Verify complex Gauss-sum product: g(chi3)*g(rho)/g(chi3*rho) == J(chi3, rho)
        let two_pi_over_p = 2.0 * PI / (p as f64);
        let z6_cpx: [(f64, f64); 6] = [
            (1.0, 0.0),
            (0.5, 3.0f64.sqrt() / 2.0),
            (-0.5, 3.0f64.sqrt() / 2.0),
            (-1.0, 0.0),
            (-0.5, -3.0f64.sqrt() / 2.0),
            (0.5, -3.0f64.sqrt() / 2.0),
        ];
        let (mut g3_re, mut g3_im) = (0.0f64, 0.0f64);
        let (mut g2_re, mut g2_im) = (0.0f64, 0.0f64);
        let (mut g6_re, mut g6_im) = (0.0f64, 0.0f64);
        for x in 1..p {
            let ang = two_pi_over_p * (x as f64);
            let (s, c) = ang.sin_cos();
            let kx = dlog[x as usize];
            let r = if kx.is_multiple_of(2) { 1.0 } else { -1.0 };
            g2_re += r * c;
            g2_im += r * s;
            let (c3_re, c3_im) = z6_cpx[((2 * kx) % 6) as usize];
            g3_re += c3_re * c - c3_im * s;
            g3_im += c3_re * s + c3_im * c;
            // chi3 * rho = zeta_6^(2k + 3k) = zeta_6^(5k)
            let (c6_re, c6_im) = z6_cpx[((5 * kx) % 6) as usize];
            g6_re += c6_re * c - c6_im * s;
            g6_im += c6_re * s + c6_im * c;
        }
        let num_re = g3_re * g2_re - g3_im * g2_im;
        let num_im = g3_re * g2_im + g3_im * g2_re;
        let den = g6_re * g6_re + g6_im * g6_im;
        let q_re = (num_re * g6_re + num_im * g6_im) / den;
        let q_im = (num_im * g6_re - num_re * g6_im) / den;
        let j_cpx_re = (ja as f64) + 0.5 * (jb as f64);
        let j_cpx_im = (3.0f64.sqrt() / 2.0) * (jb as f64);
        let err = ((q_re - j_cpx_re).powi(2) + (q_im - j_cpx_im).powi(2)).sqrt();

        rows.push(CmJacobiRow {
            kind: "j=0",
            p,
            bits,
            param: b_param,
            direct_order: order,
            direct_trace,
            jacobi_trace,
            trace_exact: direct_trace == jacobi_trace,
            jacobi_norm_sq: norm_sq,
            norm_exact: norm_sq == p,
            gauss_jacobi_err: err,
        });
    }

    let total = rows.len();
    let exact_traces = rows.iter().filter(|r| r.trace_exact).count();
    let exact_norms = rows.iter().filter(|r| r.norm_exact).count();
    let max_gauss_jacobi_err = rows
        .iter()
        .map(|r| r.gauss_jacobi_err)
        .fold(0.0f64, f64::max);

    Panel1aResult {
        rows,
        total,
        exact_traces,
        exact_norms,
        max_gauss_jacobi_err,
    }
}

// --- 2D Weyl & Discrepancy Helpers ---

#[derive(Clone, Debug)]
pub struct WeylSpectrumStats {
    pub mean_norm: f64,
    pub l2_energy: f64,
    pub max_norm: f64,
    pub max_over_sqrt_p: f64,
    pub exceed_3_sqrt_p: usize,
    pub peak_over_sqrt_n_ln: f64,
    pub max_raw_ratio_n_minus_1: f64,
    pub etk_proxy: f64,
    pub peak_u: usize,
    pub peak_v: usize,
}

/// Computes exact 2D Weyl sums W(u, v) = sum_{k=1}^{N-1} e_p(u * xs[k-1]) * e_N(v * k)
/// for u in 1..=u_max, v in 1..=v_max.
pub fn compute_weyl_2d(
    xs: &[u64],
    p: u64,
    n: u64,
    u_max: usize,
    v_max: usize,
) -> WeylSpectrumStats {
    let m = xs.len();
    assert_eq!(m as u64, n - 1);
    let sqrt_m = (m as f64).sqrt();
    let two_pi_p = 2.0 * PI / (p as f64);
    let two_pi_n = 2.0 * PI / (n as f64);

    // Precompute E_v[v][k] = (cos(2*pi*v*(k+1)/N), sin(2*pi*v*(k+1)/N))
    let mut cv = vec![0.0f64; v_max * m];
    let mut sv = vec![0.0f64; v_max * m];
    for v in 1..=v_max {
        let base = (v - 1) * m;
        let step = two_pi_n * (v as f64);
        for k in 0..m {
            let (s, c) = (step * ((k + 1) as f64)).sin_cos();
            cv[base + k] = c;
            sv[base + k] = s;
        }
    }

    let mut cu = vec![0.0f64; m];
    let mut su = vec![0.0f64; m];

    let mut sum_norm = 0.0f64;
    let mut sum_sq = 0.0f64;
    let mut max_abs = 0.0f64;
    let mut etk_sum = 0.0f64;
    let mut peak_u = 1usize;
    let mut peak_v = 1usize;
    let sqrt_p = (p as f64).sqrt();
    let mut exceed_3_sqrt_p = 0usize;

    for u in 1..=u_max {
        let coeff = two_pi_p * (u as f64);
        for (k, &x) in xs.iter().enumerate() {
            let (s, c) = (coeff * (x as f64)).sin_cos();
            cu[k] = c;
            su[k] = s;
        }
        for v in 1..=v_max {
            let base = (v - 1) * m;
            let cv_row = &cv[base..base + m];
            let sv_row = &sv[base..base + m];
            let mut re = 0.0f64;
            let mut im = 0.0f64;
            for k in 0..m {
                let c1 = cu[k];
                let s1 = su[k];
                let c2 = cv_row[k];
                let s2 = sv_row[k];
                re += c1 * c2 - s1 * s2;
                im += c1 * s2 + s1 * c2;
            }
            let mag = (re * re + im * im).sqrt();
            if mag > 3.0 * sqrt_p + 1e-9 {
                exceed_3_sqrt_p += 1;
            }
            let norm = mag / sqrt_m;
            sum_norm += norm;
            sum_sq += norm * norm;
            etk_sum += (mag / (m as f64)) / ((u as f64) * (v as f64));
            if mag > max_abs {
                max_abs = mag;
                peak_u = u;
                peak_v = v;
            }
        }
    }

    let count = (u_max * v_max) as f64;
    let max_norm = max_abs / sqrt_m;
    WeylSpectrumStats {
        mean_norm: sum_norm / count,
        l2_energy: sum_sq / count,
        max_norm,
        max_over_sqrt_p: max_abs / sqrt_p,
        exceed_3_sqrt_p,
        peak_over_sqrt_n_ln: max_abs / ((m as f64) * count.ln()).sqrt(),
        max_raw_ratio_n_minus_1: max_abs / (m as f64),
        etk_proxy: etk_sum,
        peak_u,
        peak_v,
    }
}

#[derive(Clone, Debug)]
pub struct BoxDiscrepancyStats {
    pub k: usize,
    pub chi2: f64,
    pub linf: f64,
}

pub fn compute_box_discrepancy(xs: &[u64], p: u64, k_grid: usize) -> BoxDiscrepancyStats {
    let m = xs.len();
    let mut counts = vec![0usize; k_grid * k_grid];
    let mf = m as f64;
    let pf = p as f64;
    let kf = k_grid as f64;
    for (idx, &x) in xs.iter().enumerate() {
        let u = ((idx as f64) + 0.5) / mf;
        let v = (x as f64) / pf;
        let c = ((u * kf).floor() as usize).min(k_grid - 1);
        let r = ((v * kf).floor() as usize).min(k_grid - 1);
        counts[c * k_grid + r] += 1;
    }
    let expected = mf / ((k_grid * k_grid) as f64);
    let expected_prob = 1.0 / ((k_grid * k_grid) as f64);
    let mut chi2 = 0.0f64;
    let mut linf = 0.0f64;
    for &cnt in &counts {
        let diff = (cnt as f64) - expected;
        chi2 += diff * diff / expected;
        let p_diff = ((cnt as f64) / mf - expected_prob).abs();
        if p_diff > linf {
            linf = p_diff;
        }
    }
    BoxDiscrepancyStats {
        k: k_grid,
        chi2,
        linf,
    }
}

/// Anchored 2D star discrepancy on a G x G anchor grid (G = 32):
/// sup_{a,b in {1/G..1}} |#{u_i < a, v_i < b}/M - a*b|
pub fn compute_star_discrepancy_grid(xs: &[u64], p: u64, g: usize) -> f64 {
    let m = xs.len();
    let mf = m as f64;
    let pf = p as f64;
    let gf = g as f64;
    let mut cell = vec![0usize; g * g];
    for (idx, &x) in xs.iter().enumerate() {
        let u = ((idx as f64) + 0.5) / mf;
        let v = (x as f64) / pf;
        let c = ((u * gf).floor() as usize).min(g - 1);
        let r = ((v * gf).floor() as usize).min(g - 1);
        cell[c * g + r] += 1;
    }
    let mut pref = vec![0usize; (g + 1) * (g + 1)];
    let mut d_star = 0.0f64;
    for c in 1..=g {
        for r in 1..=g {
            let val = cell[(c - 1) * g + (r - 1)]
                + pref[(c - 1) * (g + 1) + r]
                + pref[c * (g + 1) + (r - 1)]
                - pref[(c - 1) * (g + 1) + (r - 1)];
            pref[c * (g + 1) + r] = val;
            let area = ((c as f64) / gf) * ((r as f64) / gf);
            let disc = ((val as f64) / mf - area).abs();
            if disc > d_star {
                d_star = disc;
            }
        }
    }
    d_star
}

/// Exact toroidal 2D nearest-neighbor spacing mean(sqrt(M) * d_NN) on [0, 1)^2
/// using spatial hashing (exact O(M) for well-spread points, fallback check across rings).
pub fn compute_toroidal_nn_spacing(xs: &[u64], p: u64) -> f64 {
    let m = xs.len();
    let mf = m as f64;
    let pf = p as f64;
    let pts: Vec<(f64, f64)> = xs
        .iter()
        .enumerate()
        .map(|(i, &x)| (((i as f64) + 0.5) / mf, (x as f64) / pf))
        .collect();

    let grid = ((m as f64).sqrt().floor() as usize).max(4);
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); grid * grid];
    for (i, &(u, v)) in pts.iter().enumerate() {
        let c = ((u * (grid as f64)).floor() as usize).min(grid - 1);
        let r = ((v * (grid as f64)).floor() as usize).min(grid - 1);
        buckets[c * grid + r].push(i);
    }

    let mut sum_nn = 0.0f64;
    let cell_w = 1.0 / (grid as f64);
    for (i, &(u1, v1)) in pts.iter().enumerate() {
        let c0 = ((u1 * (grid as f64)).floor() as usize).min(grid - 1);
        let r0 = ((v1 * (grid as f64)).floor() as usize).min(grid - 1);
        let mut best_sq = f64::INFINITY;
        let mut radius = 1isize;
        loop {
            for dc in -radius..=radius {
                for dr in -radius..=radius {
                    if radius > 1 && dc.abs() < radius && dr.abs() < radius {
                        continue;
                    }
                    let cc = ((c0 as isize + dc).rem_euclid(grid as isize)) as usize;
                    let rr = ((r0 as isize + dr).rem_euclid(grid as isize)) as usize;
                    for &j in &buckets[cc * grid + rr] {
                        if j == i {
                            continue;
                        }
                        let (u2, v2) = pts[j];
                        let mut du = (u1 - u2).abs();
                        if du > 0.5 {
                            du = 1.0 - du;
                        }
                        let mut dv = (v1 - v2).abs();
                        if dv > 0.5 {
                            dv = 1.0 - dv;
                        }
                        let d2 = du * du + dv * dv;
                        if d2 < best_sq {
                            best_sq = d2;
                        }
                    }
                }
            }
            let safe_r = (radius as f64) * cell_w;
            if best_sq <= safe_r * safe_r || radius >= (grid as isize / 2 + 1) {
                break;
            }
            radius += 1;
        }
        sum_nn += best_sq.sqrt();
    }
    (sum_nn / mf) * mf.sqrt()
}

// --- Panel 1B: Linear & Smart Anomalous Controls ---

#[derive(Clone, Debug)]
pub struct Control1bRow {
    pub kind: &'static str,
    pub p: u64,
    pub bits: u32,
    pub smart_all_exact: bool,
    pub peak_ratio_n_minus_1: f64,
    pub peak_sigma_above_sqrt: f64,
    pub box8_linf: f64,
    pub box8_chi2: f64,
    pub box16_linf: f64,
    pub box16_chi2: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1bResult {
    pub rows: Vec<Control1bRow>,
    pub total: usize,
    pub exact_resonance_count: usize,
    pub smart_exact_lift_count: usize,
    pub min_peak_ratio: f64,
    pub min_sigma_12b: f64,
    pub mean_box8_linf: f64,
    pub mean_box8_chi2: f64,
}

pub fn run_panel1b(
    rng: &mut SplitMix64,
    bits_list: &[u32],
    u_max: usize,
    v_max: usize,
) -> Panel1bResult {
    let mut rows = Vec::new();
    let mut used_p = Vec::new();

    // 8 Linear controls f(k) = ((p - 1) * k + b) mod p (resonance at v = u inside 1..32!)
    for &bits in bits_list {
        let p = random_prime_bits(rng, bits, 1, 0, &used_p);
        used_p.push(p);
        let a_lin = p - 1;
        let b_lin = rng.gen_range(p);
        let xs: Vec<u64> = (1..p)
            .map(|k| mod_add(mod_mul(a_lin, k, p), b_lin, p))
            .collect();
        let w = compute_weyl_2d(&xs, p, p, u_max, v_max);
        let b8 = compute_box_discrepancy(&xs, p, 8);
        let b16 = compute_box_discrepancy(&xs, p, 16);
        let sqrt_m = ((p - 1) as f64).sqrt();
        let sigma = (w.max_norm - 0.886_226_9) / 0.463_251_4;
        let _ = sqrt_m;
        rows.push(Control1bRow {
            kind: "linear",
            p,
            bits,
            smart_all_exact: true,
            peak_ratio_n_minus_1: w.max_raw_ratio_n_minus_1,
            peak_sigma_above_sqrt: sigma,
            box8_linf: b8.linf,
            box8_chi2: b8.chi2,
            box16_linf: b16.linf,
            box16_chi2: b16.chi2,
        });
    }

    // 8 Live Smart anomalous curves (#E(F_p) = p) via Hensel p-adic lift
    for &bits in bits_list {
        let curve = generate_anomalous_curve(rng, bits, &mut used_p);
        let p = curve.p;
        let psi_g = smart_padic_log(&curve, curve.g).unwrap();
        let inv_psi_g = mod_inv(psi_g, p).unwrap();
        let mut xs = Vec::with_capacity((p - 1) as usize);
        let mut cur = Point::Inf;
        let mut all_exact = true;
        for k in 1..p {
            cur = curve.add(cur, curve.g);
            let psi_p = smart_padic_log(&curve, cur).unwrap();
            let k_rec = mod_mul(psi_p, inv_psi_g, p);
            if k_rec != k {
                all_exact = false;
            }
            // Negate so resonant frequency v = +u lands directly inside {1..32} x {1..32}
            xs.push((p - k_rec) % p);
        }
        let w = compute_weyl_2d(&xs, p, p, u_max, v_max);
        let b8 = compute_box_discrepancy(&xs, p, 8);
        let b16 = compute_box_discrepancy(&xs, p, 16);
        let sigma = (w.max_norm - 0.886_226_9) / 0.463_251_4;
        rows.push(Control1bRow {
            kind: "smart_anomalous",
            p,
            bits,
            smart_all_exact: all_exact,
            peak_ratio_n_minus_1: w.max_raw_ratio_n_minus_1,
            peak_sigma_above_sqrt: sigma,
            box8_linf: b8.linf,
            box8_chi2: b8.chi2,
            box16_linf: b16.linf,
            box16_chi2: b16.chi2,
        });
    }

    let total = rows.len();
    let exact_resonance_count = rows
        .iter()
        .filter(|r| (r.peak_ratio_n_minus_1 - 1.0).abs() < 1e-9)
        .count();
    let smart_exact_lift_count = rows
        .iter()
        .filter(|r| r.kind == "smart_anomalous" && r.smart_all_exact)
        .count();
    let min_peak_ratio = rows
        .iter()
        .map(|r| r.peak_ratio_n_minus_1)
        .fold(f64::INFINITY, f64::min);
    let min_sigma_12b = rows
        .iter()
        .filter(|r| r.bits == 12)
        .map(|r| r.peak_sigma_above_sqrt)
        .fold(f64::INFINITY, f64::min);
    let mean_box8_linf = rows.iter().map(|r| r.box8_linf).sum::<f64>() / (total as f64);
    let mean_box8_chi2 = rows.iter().map(|r| r.box8_chi2).sum::<f64>() / (total as f64);

    Panel1bResult {
        rows,
        total,
        exact_resonance_count,
        smart_exact_lift_count,
        min_peak_ratio,
        min_sigma_12b,
        mean_box8_linf,
        mean_box8_chi2,
    }
}

// --- Panel 1C: Weil-Bombieri Complete Exponential Sums ---

#[derive(Clone, Debug)]
pub struct WeilCompleteRow {
    pub p: u64,
    pub n: u64,
    pub bits: u32,
    pub abs_trace_over_sqrt_p: f64,
    pub max_sx_over_sqrt_p: f64,
    pub rms_sx_over_sqrt_p: f64,
    pub sx_exceeding_2: usize,
    pub sx_exceeding_3: usize,
    pub max_sy_over_sqrt_p: f64,
    pub rms_sy_over_sqrt_p: f64,
    pub sy_exceeding_3: usize,
    pub sy_exceeding_4: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1cResult {
    pub rows: Vec<WeilCompleteRow>,
    pub total_curves: usize,
    pub total_x_sums: usize,
    pub total_y_sums: usize,
    pub hasse_compliant: usize,
    pub sx_sharp_3_compliant: usize,
    pub sy_sharp_4_compliant: usize,
    pub sx_in_2_to_3: usize,
    pub sy_in_3_to_4: usize,
    pub global_max_sx_over_sqrt_p: f64,
    pub global_max_sy_over_sqrt_p: f64,
    pub mean_rms_sx: f64,
    pub mean_rms_sy: f64,
}

pub fn run_panel1c(
    rng: &mut SplitMix64,
    bits_list: &[u32],
    freqs_per_curve: usize,
) -> Panel1cResult {
    let mut rows = Vec::new();
    let mut used_p = Vec::new();

    for &bits in bits_list {
        let curve = generate_cold_prime_curve(rng, bits, &mut used_p);
        let p = curve.p;
        let sqrt_p = (p as f64).sqrt();
        let trace = (p as i64) + 1 - (curve.n as i64);
        let abs_trace_over_sqrt_p = (trace.abs() as f64) / sqrt_p;

        // Enumerate all affine points on E(F_p)
        let mut pts_x = Vec::with_capacity((curve.n - 1) as usize);
        let mut pts_y = Vec::with_capacity((curve.n - 1) as usize);
        let mut cur = Point::Inf;
        for _ in 1..curve.n {
            cur = curve.add(cur, curve.g);
            if let Point::Aff(x, y) = cur {
                pts_x.push(x);
                pts_y.push(y);
            }
        }
        assert_eq!(pts_x.len() as u64, curve.n - 1);

        let two_pi_p = 2.0 * PI / (p as f64);
        let mut max_sx = 0.0f64;
        let mut sum_sq_sx = 0.0f64;
        let mut sx_gt2 = 0usize;
        let mut sx_gt3 = 0usize;

        let mut max_sy = 0.0f64;
        let mut sum_sq_sy = 0.0f64;
        let mut sy_gt3 = 0usize;
        let mut sy_gt4 = 0usize;

        for f in 1..=freqs_per_curve {
            let coeff = two_pi_p * (f as f64);
            let (mut rx, mut ix) = (0.0f64, 0.0f64);
            let (mut ry, mut iy) = (0.0f64, 0.0f64);
            for idx in 0..pts_x.len() {
                let (sx, cx) = (coeff * (pts_x[idx] as f64)).sin_cos();
                rx += cx;
                ix += sx;
                let (sy, cy) = (coeff * (pts_y[idx] as f64)).sin_cos();
                ry += cy;
                iy += sy;
            }
            let nx = (rx * rx + ix * ix).sqrt() / sqrt_p;
            let ny = (ry * ry + iy * iy).sqrt() / sqrt_p;
            if nx > max_sx {
                max_sx = nx;
            }
            if ny > max_sy {
                max_sy = ny;
            }
            sum_sq_sx += nx * nx;
            sum_sq_sy += ny * ny;
            if nx > 2.0 + 1e-9 {
                sx_gt2 += 1;
            }
            if nx > 3.0 + 1e-9 {
                sx_gt3 += 1;
            }
            if ny > 3.0 + 1e-9 {
                sy_gt3 += 1;
            }
            if ny > 4.0 + 1e-9 {
                sy_gt4 += 1;
            }
        }

        rows.push(WeilCompleteRow {
            p,
            n: curve.n,
            bits,
            abs_trace_over_sqrt_p,
            max_sx_over_sqrt_p: max_sx,
            rms_sx_over_sqrt_p: (sum_sq_sx / (freqs_per_curve as f64)).sqrt(),
            sx_exceeding_2: sx_gt2,
            sx_exceeding_3: sx_gt3,
            max_sy_over_sqrt_p: max_sy,
            rms_sy_over_sqrt_p: (sum_sq_sy / (freqs_per_curve as f64)).sqrt(),
            sy_exceeding_3: sy_gt3,
            sy_exceeding_4: sy_gt4,
        });
    }

    let total_curves = rows.len();
    let total_x_sums = total_curves * freqs_per_curve;
    let total_y_sums = total_curves * freqs_per_curve;
    let hasse_compliant = rows
        .iter()
        .filter(|r| r.abs_trace_over_sqrt_p <= 2.0 + 1e-9)
        .count();
    let sx_sharp_3_compliant = total_x_sums - rows.iter().map(|r| r.sx_exceeding_3).sum::<usize>();
    let sy_sharp_4_compliant = total_y_sums - rows.iter().map(|r| r.sy_exceeding_4).sum::<usize>();
    let sx_in_2_to_3 = rows.iter().map(|r| r.sx_exceeding_2 - r.sx_exceeding_3).sum();
    let sy_in_3_to_4 = rows.iter().map(|r| r.sy_exceeding_3 - r.sy_exceeding_4).sum();
    let global_max_sx_over_sqrt_p = rows
        .iter()
        .map(|r| r.max_sx_over_sqrt_p)
        .fold(0.0f64, f64::max);
    let global_max_sy_over_sqrt_p = rows
        .iter()
        .map(|r| r.max_sy_over_sqrt_p)
        .fold(0.0f64, f64::max);
    let mean_rms_sx = rows.iter().map(|r| r.rms_sx_over_sqrt_p).sum::<f64>() / (total_curves as f64);
    let mean_rms_sy = rows.iter().map(|r| r.rms_sy_over_sqrt_p).sum::<f64>() / (total_curves as f64);

    Panel1cResult {
        rows,
        total_curves,
        total_x_sums,
        total_y_sums,
        hasse_compliant,
        sx_sharp_3_compliant,
        sy_sharp_4_compliant,
        sx_in_2_to_3,
        sy_in_3_to_4,
        global_max_sx_over_sqrt_p,
        global_max_sy_over_sqrt_p,
        mean_rms_sx,
        mean_rms_sy,
    }
}

// ============================================================================
// 6. Panel 2 — 16 Cold Prime-Order Curves: 2D Weyl, Box/Star Discrepancy,
//    Toroidal NN Spacing, & Kohel-Shparlinski Incomplete Additive/Legendre Sums
// ============================================================================

#[derive(Clone, Debug)]
pub struct IncompleteScaleStats {
    pub add_mean_norm: f64,
    pub add_l2: f64,
    pub leg_mean_norm: f64,
    pub leg_l2: f64,
}

pub fn compute_incomplete_sums(
    xs: &[u64],
    p: u64,
    m_len: usize,
    n_add_freqs: usize,
    n_leg_shifts: usize,
) -> IncompleteScaleStats {
    let slice = &xs[..m_len];
    let mf = m_len as f64;
    let sqrt_m = mf.sqrt();
    let two_pi_p = 2.0 * PI / (p as f64);

    let mut add_sum = 0.0f64;
    let mut add_sq = 0.0f64;
    for a in 1..=n_add_freqs {
        let coeff = two_pi_p * (a as f64);
        let (mut re, mut im) = (0.0f64, 0.0f64);
        for &x in slice {
            let (s, c) = (coeff * (x as f64)).sin_cos();
            re += c;
            im += s;
        }
        let mag = (re * re + im * im).sqrt() / sqrt_m;
        add_sum += mag;
        add_sq += mag * mag;
    }

    let mut leg_sum = 0.0f64;
    let mut leg_sq = 0.0f64;
    for c_shift in 0..n_leg_shifts {
        let c_u64 = (c_shift as u64) % p;
        let mut s = 0i64;
        for &x in slice {
            let diff = mod_sub(x, c_u64, p);
            s += legendre_symbol(diff, p);
        }
        let mag = (s.abs() as f64) / sqrt_m;
        leg_sum += mag;
        leg_sq += mag * mag;
    }

    IncompleteScaleStats {
        add_mean_norm: add_sum / (n_add_freqs as f64),
        add_l2: add_sq / (n_add_freqs as f64),
        leg_mean_norm: leg_sum / (n_leg_shifts as f64),
        leg_l2: leg_sq / (n_leg_shifts as f64),
    }
}

#[derive(Clone, Debug)]
pub struct MetricSummary {
    pub name: &'static str,
    pub ec_mean: f64,
    pub null_mean: f64,
    pub null_sd_curve: f64,
    pub stouffer_z: f64,
    pub max_curve_abs_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub p: u64,
    pub n: u64,
    pub bits: u32,
    pub weyl_mean_norm: f64,
    pub weyl_l2: f64,
    pub weyl_peak_sqrt_n_ln: f64,
    pub weyl_max_raw_ratio: f64,
    pub null_weyl_mean_norm: f64,
    pub null_weyl_l2: f64,
    pub null_weyl_peak_sqrt_n_ln: f64,
    pub full_box8_chi2: f64,
    pub full_box8_linf: f64,
    pub half_box8_chi2: f64,
    pub half_box8_linf: f64,
    pub half_star_disc: f64,
    pub half_nn_spacing: f64,
    pub null_half_nn_spacing: f64,
    pub inc_m25_add: f64,
    pub inc_m50_add: f64,
    pub inc_m75_add: f64,
    pub inc_m25_leg: f64,
    pub inc_m50_leg: f64,
    pub inc_m75_leg: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Config<'a> {
    pub bits_list: &'a [u32],
    pub u_max: usize,
    pub v_max: usize,
    pub box_ks: &'a [usize],
    pub n_null: usize,
    pub inc_exps: &'a [f64],
    pub n_add_freqs: usize,
    pub n_leg_shifts: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub rows: Vec<Panel2CurveRow>,
    pub metrics: Vec<MetricSummary>,
    pub total_curves: usize,
    pub total_weyl_sums: usize,
    pub total_incomplete_add_sums: usize,
    pub total_incomplete_leg_sums: usize,
    pub null_perms_per_curve: usize,
    pub max_abs_pooled_z: f64,
    pub max_abs_spatial_incomplete_z: f64,
    pub weyl_resonance_spikes: usize,
    pub ec_weyl_exceeding_3sqrt_p: usize,
    pub null_weyl_exceeding_3sqrt_p: usize,
    pub ec_global_max_weyl_over_sqrt_p: f64,
    pub null_global_max_weyl_over_sqrt_p: f64,
}

fn mean_sd(vals: &[f64]) -> (f64, f64) {
    let n = vals.len() as f64;
    let m = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0).max(1.0);
    (m, var.sqrt())
}

pub fn run_panel2(
    rng_curves: &mut SplitMix64,
    rng_perms: &mut SplitMix64,
    cfg: &Panel2Config<'_>,
) -> Panel2Result {
    let bits_list = cfg.bits_list;
    let u_max = cfg.u_max;
    let v_max = cfg.v_max;
    let box_ks = cfg.box_ks;
    let n_null = cfg.n_null;
    let inc_exps = cfg.inc_exps;
    let n_add_freqs = cfg.n_add_freqs;
    let n_leg_shifts = cfg.n_leg_shifts;
    // Track 18 standardized metrics across all 16 curves
    let metric_names: [&'static str; 18] = [
        "weyl_mean_norm",
        "weyl_l2_energy",
        "weyl_peak_sqrt_n_ln",
        "weyl_etk_proxy",
        "full_box4_chi2",
        "full_box8_chi2",
        "full_box16_chi2",
        "full_box8_linf",
        "half_box4_chi2",
        "half_box8_chi2",
        "half_box16_chi2",
        "half_box8_linf",
        "half_star_disc",
        "half_toroidal_nn",
        "inc_m25_add_mean",
        "inc_m50_add_mean",
        "inc_m75_add_mean",
        "inc_m50_leg_mean",
    ];
    let n_metrics = metric_names.len();
    let mut ec_vals: Vec<Vec<f64>> = vec![Vec::new(); n_metrics];
    let mut null_means: Vec<Vec<f64>> = vec![Vec::new(); n_metrics];
    let mut null_sds: Vec<Vec<f64>> = vec![Vec::new(); n_metrics];
    let mut curve_zs: Vec<Vec<f64>> = vec![Vec::new(); n_metrics];

    // Also track the other 2 Legendre scales (m25, m75) cleanly!
    let extra_names: [&'static str; 2] = ["inc_m25_leg_mean", "inc_m75_leg_mean"];
    let mut all_names: Vec<&'static str> = metric_names.to_vec();
    all_names.extend_from_slice(&extra_names);
    let total_m = all_names.len();
    ec_vals.resize(total_m, Vec::new());
    null_means.resize(total_m, Vec::new());
    null_sds.resize(total_m, Vec::new());
    curve_zs.resize(total_m, Vec::new());

    let mut rows = Vec::new();
    let mut used_p = Vec::new();
    let mut weyl_resonance_spikes = 0usize;
    let mut ec_weyl_exceeding_3sqrt_p = 0usize;
    let mut null_weyl_exceeding_3sqrt_p = 0usize;
    let mut ec_global_max_weyl_over_sqrt_p = 0.0f64;
    let mut null_global_max_weyl_over_sqrt_p = 0.0f64;

    for &bits in bits_list {
        let curve = generate_cold_prime_curve(rng_curves, bits, &mut used_p);
        let p = curve.p;
        let n = curve.n;
        let half_len = ((n - 1) / 2) as usize;

        // Exhaustive enumeration of x([k]G) for k = 1..N-1
        let mut xs = Vec::with_capacity((n - 1) as usize);
        let mut cur = Point::Inf;
        for _ in 1..n {
            cur = curve.add(cur, curve.g);
            if let Point::Aff(x, _) = cur {
                xs.push(x);
            }
        }
        assert_eq!(xs.len() as u64, n - 1);
        // Verify exact Weierstrass negation symmetry x([k]G) == x([N-k]G)
        for k in 0..half_len {
            assert_eq!(xs[k], xs[xs.len() - 1 - k]);
        }
        let half_xs: Vec<u64> = xs[..half_len].to_vec();

        let m_lens: Vec<usize> = inc_exps
            .iter()
            .map(|&e| ((n as f64).powf(e).floor() as usize).clamp(4, half_len))
            .collect();

        let eval_sample = |full_arr: &[u64], half_arr: &[u64]| -> (WeylSpectrumStats, [f64; 20]) {
            let w = compute_weyl_2d(full_arr, p, n, u_max, v_max);
            let fb4 = compute_box_discrepancy(full_arr, p, box_ks[0]);
            let fb8 = compute_box_discrepancy(full_arr, p, box_ks[1]);
            let fb16 = compute_box_discrepancy(full_arr, p, box_ks[2]);
            let hb4 = compute_box_discrepancy(half_arr, p, box_ks[0]);
            let hb8 = compute_box_discrepancy(half_arr, p, box_ks[1]);
            let hb16 = compute_box_discrepancy(half_arr, p, box_ks[2]);
            let hstar = compute_star_discrepancy_grid(half_arr, p, 32);
            let hnn = compute_toroidal_nn_spacing(half_arr, p);
            let inc0 = compute_incomplete_sums(full_arr, p, m_lens[0], n_add_freqs, n_leg_shifts);
            let inc1 = compute_incomplete_sums(full_arr, p, m_lens[1], n_add_freqs, n_leg_shifts);
            let inc2 = compute_incomplete_sums(full_arr, p, m_lens[2], n_add_freqs, n_leg_shifts);
            let arr = [
                w.mean_norm,
                w.l2_energy,
                w.peak_over_sqrt_n_ln,
                w.etk_proxy,
                fb4.chi2,
                fb8.chi2,
                fb16.chi2,
                fb8.linf,
                hb4.chi2,
                hb8.chi2,
                hb16.chi2,
                hb8.linf,
                hstar,
                hnn,
                inc0.add_mean_norm,
                inc1.add_mean_norm,
                inc2.add_mean_norm,
                inc1.leg_mean_norm,
                inc0.leg_mean_norm,
                inc2.leg_mean_norm,
            ];
            (w, arr)
        };

        let (ec_w, ec_arr) = eval_sample(&xs, &half_xs);
        // A true resonance spike violating square-root cancellation would exceed 3 * sqrt(p)
        ec_weyl_exceeding_3sqrt_p += ec_w.exceed_3_sqrt_p;
        if ec_w.max_over_sqrt_p > ec_global_max_weyl_over_sqrt_p {
            ec_global_max_weyl_over_sqrt_p = ec_w.max_over_sqrt_p;
        }
        if ec_w.peak_over_sqrt_n_ln > 2.5 {
            weyl_resonance_spikes += 1;
        }

        // R = n_null matched random permutations preserving negation symmetry on full orbit
        // and uniform bijection on half orbit
        let mut null_samples: Vec<Vec<f64>> = vec![Vec::with_capacity(n_null); total_m];
        let mut perm_half = half_xs.clone();
        let mut perm_full = vec![0u64; xs.len()];
        for _ in 0..n_null {
            rng_perms.shuffle(&mut perm_half);
            for k in 0..half_len {
                perm_full[k] = perm_half[k];
                perm_full[xs.len() - 1 - k] = perm_half[k];
            }
            let (nw, narr) = eval_sample(&perm_full, &perm_half);
            null_weyl_exceeding_3sqrt_p += nw.exceed_3_sqrt_p;
            if nw.max_over_sqrt_p > null_global_max_weyl_over_sqrt_p {
                null_global_max_weyl_over_sqrt_p = nw.max_over_sqrt_p;
            }
            for m_idx in 0..total_m {
                null_samples[m_idx].push(narr[m_idx]);
            }
        }

        for m_idx in 0..total_m {
            let (nm, nsd) = mean_sd(&null_samples[m_idx]);
            let z = if nsd > 1e-12 {
                (ec_arr[m_idx] - nm) / nsd
            } else {
                0.0
            };
            ec_vals[m_idx].push(ec_arr[m_idx]);
            null_means[m_idx].push(nm);
            null_sds[m_idx].push(nsd);
            curve_zs[m_idx].push(z);
        }

        rows.push(Panel2CurveRow {
            p,
            n,
            bits,
            weyl_mean_norm: ec_arr[0],
            weyl_l2: ec_arr[1],
            weyl_peak_sqrt_n_ln: ec_arr[2],
            weyl_max_raw_ratio: ec_w.max_raw_ratio_n_minus_1,
            null_weyl_mean_norm: *null_means[0].last().unwrap(),
            null_weyl_l2: *null_means[1].last().unwrap(),
            null_weyl_peak_sqrt_n_ln: *null_means[2].last().unwrap(),
            full_box8_chi2: ec_arr[5],
            full_box8_linf: ec_arr[7],
            half_box8_chi2: ec_arr[9],
            half_box8_linf: ec_arr[11],
            half_star_disc: ec_arr[12],
            half_nn_spacing: ec_arr[13],
            null_half_nn_spacing: *null_means[13].last().unwrap(),
            inc_m25_add: ec_arr[14],
            inc_m50_add: ec_arr[15],
            inc_m75_add: ec_arr[16],
            inc_m25_leg: ec_arr[18],
            inc_m50_leg: ec_arr[17],
            inc_m75_leg: ec_arr[19],
        });
    }

    let k_curves = rows.len() as f64;
    let mut metrics = Vec::with_capacity(total_m);
    let mut max_abs_pooled_z = 0.0f64;
    let mut max_abs_spatial_incomplete_z = 0.0f64;
    for m_idx in 0..total_m {
        let ec_m = ec_vals[m_idx].iter().sum::<f64>() / k_curves;
        let nm = null_means[m_idx].iter().sum::<f64>() / k_curves;
        let nsd = null_sds[m_idx].iter().sum::<f64>() / k_curves;
        // Stouffer Z with small-sample t-variance correction (df = n_null - 1 => var(z) = (R-1)/(R-3))
        let df_scale = (((n_null as f64) - 3.0) / ((n_null as f64) - 1.0)).sqrt();
        let stouffer_z = (curve_zs[m_idx].iter().sum::<f64>() / k_curves.sqrt()) * df_scale;
        let max_c = curve_zs[m_idx]
            .iter()
            .map(|z| z.abs())
            .fold(0.0f64, f64::max);
        if stouffer_z.abs() > max_abs_pooled_z {
            max_abs_pooled_z = stouffer_z.abs();
        }
        // Spatial discrepancy & incomplete sum metrics (indices >= 3)
        if m_idx >= 3 && stouffer_z.abs() > max_abs_spatial_incomplete_z {
            max_abs_spatial_incomplete_z = stouffer_z.abs();
        }
        metrics.push(MetricSummary {
            name: all_names[m_idx],
            ec_mean: ec_m,
            null_mean: nm,
            null_sd_curve: nsd,
            stouffer_z,
            max_curve_abs_z: max_c,
        });
    }

    let total_curves = rows.len();
    Panel2Result {
        rows,
        metrics,
        total_curves,
        total_weyl_sums: total_curves * u_max * v_max,
        total_incomplete_add_sums: total_curves * inc_exps.len() * n_add_freqs,
        total_incomplete_leg_sums: total_curves * inc_exps.len() * n_leg_shifts,
        null_perms_per_curve: n_null,
        max_abs_pooled_z,
        max_abs_spatial_incomplete_z,
        weyl_resonance_spikes,
        ec_weyl_exceeding_3sqrt_p,
        null_weyl_exceeding_3sqrt_p,
        ec_global_max_weyl_over_sqrt_p,
        null_global_max_weyl_over_sqrt_p,
    }
}

// ============================================================================
// 7. Panel 3 — Character-Sum Peak-Search SNR Floor vs Cold W = 16 Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct PeakAttackRow {
    pub p: u64,
    pub n: u64,
    pub bits: u32,
    pub peak_w_norm: f64,
    pub required_samples_m_req: f64,
    pub m_req_over_n: f64,
    pub snr_m25: f64,
    pub snr_m50: f64,
    pub snr_m75: f64,
    pub ec_recovered_m25: usize,
    pub ec_recovered_m50: usize,
    pub ec_recovered_m75: usize,
    pub ctrl_linear_recovered_m4: usize,
}

#[derive(Clone, Debug)]
pub struct RhoCurveRow {
    pub p: u64,
    pub n: u64,
    pub bits: u32,
    pub targets: usize,
    pub verified: usize,
    pub mean_steps: f64,
    pub mean_s_rho: f64,
    pub peak_bytes: usize,
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub peak_rows: Vec<PeakAttackRow>,
    pub rho_rows: Vec<RhoCurveRow>,
    pub total_peak_targets: usize,
    pub total_ec_rec_m25: usize,
    pub total_ec_rec_m50: usize,
    pub total_ec_rec_m75: usize,
    pub total_ctrl_rec_m4: usize,
    pub mean_snr_m25: f64,
    pub mean_snr_m50: f64,
    pub mean_snr_m75: f64,
    pub mean_m_req_over_n: f64,
    pub total_rho_solves: usize,
    pub total_rho_verified: usize,
    pub rho_ols_steps: OlsFit,
    pub rho_mean_s: f64,
    pub rho_max_peak_bytes: usize,
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0f64;
    let mut sxy = 0.0f64;
    let mut syy = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
        syy += (y - my) * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = ((sse / (n - 2.0).max(1.0)) / sxx).sqrt();
    // 95% t-critical approx 2.0 for df >= 14 (2.145 at df=14, 1.999 at df=62)
    let t_crit = if xs.len() > 30 { 2.0 } else { 2.145 };
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slope - t_crit * se_slope,
        ci_high: slope + t_crit * se_slope,
    }
}

/// Cold W = 16 Teske additive Pollard rho with Brent cycle detection and O(1) memory.
pub fn solve_pollard_rho_w16(
    curve: &Curve,
    q: Point,
    rng: &mut SplitMix64,
) -> (u64, u64, usize) {
    const W: usize = 16;
    let n = curve.n;
    let mut total_steps = 0u64;
    let peak_bytes = W * std::mem::size_of::<(u64, u64, Point)>() + 128;

    loop {
        let mut r_a = [0u64; W];
        let mut r_b = [0u64; W];
        let mut r_pts = [Point::Inf; W];
        for j in 0..W {
            r_a[j] = 1 + rng.gen_range(n - 1);
            r_b[j] = 1 + rng.gen_range(n - 1);
            r_pts[j] = curve.add(curve.mul(r_a[j], curve.g), curve.mul(r_b[j], q));
        }

        let step_fn = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize) & (W - 1),
            };
            (
                curve.add(pt, r_pts[idx]),
                mod_add(a, r_a[idx], n),
                mod_add(b, r_b[idx], n),
            )
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul(a0, curve.g), curve.mul(b0, q));

        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(p0, a0, b0);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 20 * ((n as f64).sqrt() as u64 + 64);
        let mut steps_this_walk = 1u64;

        while tort_p != hare_p && steps_this_walk < max_steps {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hare_p, hare_a, hare_b);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_steps += 1;
            steps_this_walk += 1;
        }

        if tort_p == hare_p {
            let db = mod_sub(tort_b, hare_b, n);
            if db != 0 {
                let da = mod_sub(hare_a, tort_a, n);
                let k = mod_mul(da, mod_inv(db, n).unwrap(), n);
                if curve.mul(k, curve.g) == q {
                    return (k, total_steps, peak_bytes);
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct Panel3Config<'a> {
    pub peak_bits: &'a [u32],
    pub rho_bits: &'a [u32],
    pub peak_targets_per_curve: usize,
    pub peak_exps: &'a [f64],
    pub peak_freqs: usize,
    pub rho_targets_per_curve: usize,
}

pub fn run_panel3(
    rng_peak: &mut SplitMix64,
    rng_rho_curves: &mut SplitMix64,
    rng_rho_targets: &mut SplitMix64,
    rng_rho_walks: &mut SplitMix64,
    cfg: &Panel3Config<'_>,
) -> Panel3Result {
    let peak_bits = cfg.peak_bits;
    let rho_bits = cfg.rho_bits;
    let peak_targets_per_curve = cfg.peak_targets_per_curve;
    let peak_exps = cfg.peak_exps;
    let peak_freqs = cfg.peak_freqs;
    let rho_targets_per_curve = cfg.rho_targets_per_curve;
    // Part 3A: Character-Sum / 2D-Weyl Peak-Search Phase Correlator vs Linear Control
    let mut peak_rows = Vec::new();
    let mut used_p = Vec::new();

    for &bits in peak_bits {
        let curve = generate_cold_prime_curve(rng_peak, bits, &mut used_p);
        let p = curve.p;
        let n = curve.n;
        let mut xs = Vec::with_capacity((n - 1) as usize);
        let mut cur = Point::Inf;
        for _ in 1..n {
            cur = curve.add(cur, curve.g);
            if let Point::Aff(x, _) = cur {
                xs.push(x);
            }
        }

        // Adversary precomputes full 2D Weyl spectrum on 1..=peak_freqs and picks strongest mode (u*, v*)
        let w = compute_weyl_2d(&xs, p, n, peak_freqs, peak_freqs);
        let u_star = w.peak_u;
        let v_star = w.peak_v;
        // Exact complex W(u*, v*)
        let two_pi_p = 2.0 * PI / (p as f64);
        let two_pi_n = 2.0 * PI / (n as f64);
        let (mut w_re, mut w_im) = (0.0f64, 0.0f64);
        for (idx, &x) in xs.iter().enumerate() {
            let k = (idx + 1) as f64;
            let ang = two_pi_p * (u_star as f64) * (x as f64) + two_pi_n * (v_star as f64) * k;
            let (s, c) = ang.sin_cos();
            w_re += c;
            w_im += s;
        }
        let w_mag = (w_re * w_re + w_im * w_im).sqrt();
        let w_phase = w_im.atan2(w_re);
        let m_req = ((n as f64) * (n as f64)) / (w_mag * w_mag);

        let m_lens: Vec<usize> = peak_exps
            .iter()
            .map(|&e| ((n as f64).powf(e).floor() as usize).clamp(4, (n - 2) as usize))
            .collect();

        let snr_for = |m_len: usize| -> f64 {
            ((m_len as f64) / (n as f64)).sqrt() * (w_mag / (n as f64).sqrt())
        };

        let mut rec_counts = [0usize; 3];
        let mut ctrl_rec = 0usize;

        for _ in 0..peak_targets_per_curve {
            let k_star = 1 + rng_peak.gen_range(n - 1);

            // Live EC 2D-Weyl phase-correlator attack at M in {N^0.25, N^0.50, N^0.75}
            for (s_idx, &m_len) in m_lens.iter().enumerate() {
                let (mut s_re, mut s_im) = (0.0f64, 0.0f64);
                for j in 0..m_len {
                    let idx_k = (k_star + (j as u64)) % n;
                    if idx_k == 0 {
                        continue;
                    }
                    let x = xs[(idx_k - 1) as usize];
                    let ang = two_pi_p * (u_star as f64) * (x as f64)
                        + two_pi_n * (v_star as f64) * (j as f64);
                    let (s, c) = ang.sin_cos();
                    s_re += c;
                    s_im += s;
                }
                // Expected phase of S_hat is w_phase - 2*pi*v_star*k_star / N
                let diff_phase = (w_phase - s_im.atan2(s_re)).rem_euclid(2.0 * PI);
                let vk_est = (diff_phase * (n as f64) / (2.0 * PI)).round() as u64 % n;
                let k_hat = mod_mul(vk_est, mod_inv(v_star as u64, n).unwrap(), n);
                if k_hat == k_star {
                    rec_counts[s_idx] += 1;
                }
            }

            // Matched Linear/Smart positive control at M = 4 samples (u=1, a=p-1, v=1)
            let k_ctrl = 1 + rng_peak.gen_range(p - 1);
            let a_lin = p - 1;
            let b_lin = 7u64 % p;
            let (mut c_re, mut c_im) = (0.0f64, 0.0f64);
            for j in 0..4u64 {
                let fk = mod_add(mod_mul(a_lin, (k_ctrl + j) % p, p), b_lin, p);
                // Multiply by e_p(1 * fk + 1 * j) = e_p(b_lin - k_ctrl)
                let ang = two_pi_p * ((fk + j) as f64);
                let (s, c) = ang.sin_cos();
                c_re += c;
                c_im += s;
            }
            let b_phase = two_pi_p * (b_lin as f64);
            let diff_c = (b_phase - c_im.atan2(c_re)).rem_euclid(2.0 * PI);
            let k_ctrl_hat = (diff_c * (p as f64) / (2.0 * PI)).round() as u64 % p;
            if k_ctrl_hat == k_ctrl {
                ctrl_rec += 1;
            }
        }

        peak_rows.push(PeakAttackRow {
            p,
            n,
            bits,
            peak_w_norm: w.max_norm,
            required_samples_m_req: m_req,
            m_req_over_n: m_req / (n as f64),
            snr_m25: snr_for(m_lens[0]),
            snr_m50: snr_for(m_lens[1]),
            snr_m75: snr_for(m_lens[2]),
            ec_recovered_m25: rec_counts[0],
            ec_recovered_m50: rec_counts[1],
            ec_recovered_m75: rec_counts[2],
            ctrl_linear_recovered_m4: ctrl_rec,
        });
    }

    // Part 3B: Cold W = 16 Pollard Rho (12..20b, 16 curves x 4 targets = 64/64 verified)
    let mut rho_rows = Vec::new();
    let mut used_rho_p = Vec::new();
    let mut log_n_all = Vec::new();
    let mut log_steps_all = Vec::new();
    let mut all_s_rho = Vec::new();
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut max_peak_bytes = 0usize;

    for &bits in rho_bits {
        let curve = generate_cold_prime_curve(rng_rho_curves, bits, &mut used_rho_p);
        let sqrt_n = (curve.n as f64).sqrt();
        let mut steps_sum = 0.0f64;
        let mut s_sum = 0.0f64;
        let mut ver = 0usize;
        let mut pb = 0usize;

        for _ in 0..rho_targets_per_curve {
            let k_true = 1 + rng_rho_targets.gen_range(curve.n - 1);
            let q = curve.mul(k_true, curve.g);
            let (k_rec, steps, bytes) = solve_pollard_rho_w16(&curve, q, rng_rho_walks);
            total_rho_solves += 1;
            if k_rec == k_true && curve.mul(k_rec, curve.g) == q {
                ver += 1;
                total_rho_verified += 1;
            }
            steps_sum += steps as f64;
            let s_val = (steps as f64) / sqrt_n;
            s_sum += s_val;
            all_s_rho.push(s_val);
            log_n_all.push((curve.n as f64).log2());
            log_steps_all.push((steps as f64).log2());
            if bytes > pb {
                pb = bytes;
            }
            if bytes > max_peak_bytes {
                max_peak_bytes = bytes;
            }
        }

        rho_rows.push(RhoCurveRow {
            p: curve.p,
            n: curve.n,
            bits,
            targets: rho_targets_per_curve,
            verified: ver,
            mean_steps: steps_sum / (rho_targets_per_curve as f64),
            mean_s_rho: s_sum / (rho_targets_per_curve as f64),
            peak_bytes: pb,
        });
    }

    let rho_ols_steps = ols_log2(&log_n_all, &log_steps_all);
    let rho_mean_s = all_s_rho.iter().sum::<f64>() / (all_s_rho.len() as f64);

    let pc = peak_rows.len() as f64;
    let total_peak_targets = peak_rows.len() * peak_targets_per_curve;
    let total_ec_rec_m25 = peak_rows.iter().map(|r| r.ec_recovered_m25).sum();
    let total_ec_rec_m50 = peak_rows.iter().map(|r| r.ec_recovered_m50).sum();
    let total_ec_rec_m75 = peak_rows.iter().map(|r| r.ec_recovered_m75).sum();
    let total_ctrl_rec_m4 = peak_rows.iter().map(|r| r.ctrl_linear_recovered_m4).sum();
    let mean_snr_m25 = peak_rows.iter().map(|r| r.snr_m25).sum::<f64>() / pc;
    let mean_snr_m50 = peak_rows.iter().map(|r| r.snr_m50).sum::<f64>() / pc;
    let mean_snr_m75 = peak_rows.iter().map(|r| r.snr_m75).sum::<f64>() / pc;
    let mean_m_req_over_n = peak_rows.iter().map(|r| r.m_req_over_n).sum::<f64>() / pc;

    Panel3Result {
        peak_rows,
        rho_rows,
        total_peak_targets,
        total_ec_rec_m25,
        total_ec_rec_m50,
        total_ec_rec_m75,
        total_ctrl_rec_m4,
        mean_snr_m25,
        mean_snr_m50,
        mean_snr_m75,
        mean_m_req_over_n,
        total_rho_solves,
        total_rho_verified,
        rho_ols_steps,
        rho_mean_s,
        rho_max_peak_bytes: max_peak_bytes,
    }
}

// ============================================================================
// 8. Unit Tests (Zero-Dep, Fast, Exact Algebraic Cross-Checks)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cm_jacobi_small_exact() {
        let mut rng = SplitMix64::new(42);
        let res = run_panel1a(&mut rng, &[8, 9]);
        assert_eq!(res.total, 4);
        assert_eq!(res.exact_traces, 4);
        assert_eq!(res.exact_norms, 4);
        assert!(res.max_gauss_jacobi_err < 1e-9);
    }

    #[test]
    fn test_smart_anomalous_lift_and_weyl_spike() {
        let mut rng = SplitMix64::new(1337);
        let mut used = Vec::new();
        let curve = generate_anomalous_curve(&mut rng, 9, &mut used);
        let psi_g = smart_padic_log(&curve, curve.g).unwrap();
        let inv_g = mod_inv(psi_g, curve.p).unwrap();
        let mut cur = Point::Inf;
        let mut xs = Vec::new();
        for k in 1..curve.p {
            cur = curve.add(cur, curve.g);
            let psi_p = smart_padic_log(&curve, cur).unwrap();
            let k_rec = mod_mul(psi_p, inv_g, curve.p);
            assert_eq!(k_rec, k);
            xs.push((curve.p - k_rec) % curve.p);
        }
        let w = compute_weyl_2d(&xs, curve.p, curve.p, 8, 8);
        assert!((w.max_raw_ratio_n_minus_1 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_2d_parseval_exact_small() {
        // Exact Parseval: sum_{u=0}^{p-1} sum_{v=0}^{N-1} |W_full(u, v)|^2 == p * N^2
        let p = 11u64;
        let n = 13u64;
        let f: Vec<u64> = (0..n).map(|k| (k * k * 3 + 2 * k + 1) % p).collect();
        let two_pi_p = 2.0 * PI / (p as f64);
        let two_pi_n = 2.0 * PI / (n as f64);
        let mut total_e = 0.0f64;
        for u in 0..p {
            for v in 0..n {
                let (mut re, mut im) = (0.0f64, 0.0f64);
                for (k, &fk) in f.iter().enumerate() {
                    let ang = two_pi_p * (u as f64) * (fk as f64)
                        + two_pi_n * (v as f64) * (k as f64);
                    let (s, c) = ang.sin_cos();
                    re += c;
                    im += s;
                }
                total_e += re * re + im * im;
            }
        }
        let expected = (p as f64) * (n as f64) * (n as f64);
        assert!((total_e - expected).abs() < 1e-8);
    }

    #[test]
    fn test_weil_bombieri_complete_sums() {
        let mut rng = SplitMix64::new(99);
        let res = run_panel1c(&mut rng, &[9, 10], 32);
        assert_eq!(res.hasse_compliant, 2);
        assert_eq!(res.sx_sharp_3_compliant, 64);
        assert_eq!(res.sy_sharp_4_compliant, 64);
    }

    #[test]
    fn test_pollard_rho_w16_verification() {
        let mut rng = SplitMix64::new(2026);
        let mut used = Vec::new();
        let curve = generate_cold_prime_curve(&mut rng, 14, &mut used);
        for _ in 0..4 {
            let k_true = 1 + rng.gen_range(curve.n - 1);
            let q = curve.mul(k_true, curve.g);
            let (k_rec, steps, pb) = solve_pollard_rho_w16(&curve, q, &mut rng);
            assert_eq!(k_rec, k_true);
            assert!(steps > 0);
            assert!(pb < 2048);
        }
    }

    #[test]
    fn test_bsgs_point_count_matches_exact() {
        let mut rng = SplitMix64::new(777);
        let mut used = Vec::new();
        let curve = generate_cold_prime_curve(&mut rng, 16, &mut used);
        let exact = count_points_exact(curve.p, curve.a, curve.b);
        assert_eq!(curve.n, exact);
        assert!(is_prime_u64(curve.n));
    }
}
