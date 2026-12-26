#![forbid(unsafe_code)]

use std::collections::HashMap;

// ============================================================================
// Deterministic SplitMix64 PRNG (splitmix64-v1)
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

    pub fn next_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let threshold = upper.wrapping_neg() % upper;
        for _ in 0..1024 {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
        self.next_u64() % upper
    }

    pub fn random_bijection(&mut self, n: usize) -> Vec<u32> {
        let mut perm: Vec<u32> = (0..n as u32).collect();
        for i in (1..n).rev() {
            let j = self.next_range((i + 1) as u64) as usize;
            perm.swap(i, j);
        }
        perm
    }
}

// ============================================================================
// Minimal Zero-Dependency JSON Reader for SEEDS.json
// ============================================================================

#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool(bool),
    Num(f64),
    Int(u64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(HashMap<String, JsonVal>),
}

impl JsonVal {
    pub fn as_obj(&self) -> Option<&HashMap<String, JsonVal>> {
        match self {
            JsonVal::Obj(m) => Some(m),
            _ => None,
        }
    }

    pub fn as_arr(&self) -> Option<&[JsonVal]> {
        match self {
            JsonVal::Arr(v) => Some(v),
            _ => None,
        }
    }

    pub fn as_u64(&self) -> Option<u64> {
        match self {
            JsonVal::Int(v) => Some(*v),
            JsonVal::Num(v) if *v >= 0.0 => Some(*v as u64),
            _ => None,
        }
    }

    pub fn as_f64(&self) -> Option<f64> {
        match self {
            JsonVal::Num(v) => Some(*v),
            JsonVal::Int(v) => Some(*v as f64),
            _ => None,
        }
    }

    pub fn as_str(&self) -> Option<&str> {
        match self {
            JsonVal::Str(s) => Some(s.as_str()),
            _ => None,
        }
    }

    pub fn get(&self, key: &str) -> Option<&JsonVal> {
        self.as_obj()?.get(key)
    }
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
        while self.pos < self.bytes.len() {
            match self.bytes[self.pos] {
                b' ' | b'\n' | b'\r' | b'\t' => self.pos += 1,
                _ => break,
            }
        }
    }

    fn parse_val(&mut self) -> Result<JsonVal, String> {
        self.skip_ws();
        if self.pos >= self.bytes.len() {
            return Err("unexpected EOF".to_string());
        }
        match self.bytes[self.pos] {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => self.parse_str().map(JsonVal::Str),
            b't' => {
                if self.bytes[self.pos..].starts_with(b"true") {
                    self.pos += 4;
                    Ok(JsonVal::Bool(true))
                } else {
                    Err("invalid token".to_string())
                }
            }
            b'f' => {
                if self.bytes[self.pos..].starts_with(b"false") {
                    self.pos += 5;
                    Ok(JsonVal::Bool(false))
                } else {
                    Err("invalid token".to_string())
                }
            }
            b'n' => {
                if self.bytes[self.pos..].starts_with(b"null") {
                    self.pos += 4;
                    Ok(JsonVal::Null)
                } else {
                    Err("invalid token".to_string())
                }
            }
            b'-' | b'0'..=b'9' => self.parse_num(),
            ch => Err(format!("unexpected char {}", ch as char)),
        }
    }

    fn parse_str(&mut self) -> Result<String, String> {
        if self.bytes[self.pos] != b'"' {
            return Err("expected quote".to_string());
        }
        self.pos += 1;
        let mut out = String::new();
        while self.pos < self.bytes.len() {
            let c = self.bytes[self.pos];
            self.pos += 1;
            if c == b'"' {
                return Ok(out);
            }
            if c == b'\\' && self.pos < self.bytes.len() {
                let esc = self.bytes[self.pos];
                self.pos += 1;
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
        Err("unterminated string".to_string())
    }

    fn parse_num(&mut self) -> Result<JsonVal, String> {
        let start = self.pos;
        let mut is_float = false;
        if self.bytes[self.pos] == b'-' {
            is_float = true;
            self.pos += 1;
        }
        while self.pos < self.bytes.len() {
            match self.bytes[self.pos] {
                b'0'..=b'9' => self.pos += 1,
                b'.' | b'e' | b'E' | b'+' | b'-' => {
                    is_float = true;
                    self.pos += 1;
                }
                _ => break,
            }
        }
        let slice = std::str::from_utf8(&self.bytes[start..self.pos])
            .map_err(|_| "invalid utf8 in number".to_string())?;
        if !is_float {
            if let Ok(v) = slice.parse::<u64>() {
                return Ok(JsonVal::Int(v));
            }
        }
        let v = slice
            .parse::<f64>()
            .map_err(|_| format!("invalid number {slice}"))?;
        Ok(JsonVal::Num(v))
    }

    fn parse_arr(&mut self) -> Result<JsonVal, String> {
        self.pos += 1; // '['
        let mut items = Vec::new();
        self.skip_ws();
        if self.pos < self.bytes.len() && self.bytes[self.pos] == b']' {
            self.pos += 1;
            return Ok(JsonVal::Arr(items));
        }
        loop {
            items.push(self.parse_val()?);
            self.skip_ws();
            if self.pos >= self.bytes.len() {
                return Err("unterminated array".to_string());
            }
            match self.bytes[self.pos] {
                b',' => self.pos += 1,
                b']' => {
                    self.pos += 1;
                    return Ok(JsonVal::Arr(items));
                }
                _ => return Err("expected , or ]".to_string()),
            }
        }
    }

    fn parse_obj(&mut self) -> Result<JsonVal, String> {
        self.pos += 1; // '{'
        let mut map = HashMap::new();
        self.skip_ws();
        if self.pos < self.bytes.len() && self.bytes[self.pos] == b'}' {
            self.pos += 1;
            return Ok(JsonVal::Obj(map));
        }
        loop {
            self.skip_ws();
            let key = self.parse_str()?;
            self.skip_ws();
            if self.pos >= self.bytes.len() || self.bytes[self.pos] != b':' {
                return Err("expected :".to_string());
            }
            self.pos += 1;
            let val = self.parse_val()?;
            map.insert(key, val);
            self.skip_ws();
            if self.pos >= self.bytes.len() {
                return Err("unterminated object".to_string());
            }
            match self.bytes[self.pos] {
                b',' => self.pos += 1,
                b'}' => {
                    self.pos += 1;
                    return Ok(JsonVal::Obj(map));
                }
                _ => return Err("expected , or }".to_string()),
            }
        }
    }
}

pub fn parse_json(s: &str) -> Result<JsonVal, String> {
    let mut p = JsonParser::new(s);
    p.parse_val()
}

// ============================================================================
// Seed Manifest
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub panel1_curve_gen: u64,
    pub panel1_anomalous_gen: u64,
    pub panel1_coset_keys: u64,
    pub panel1_perm_null: u64,
    pub panel1_pow2_shift: u64,
    pub panel2_curve_gen: u64,
    pub panel2_rho_targets: u64,
    pub panel2_rho_walks: u64,
    pub panel2_perm_null: u64,
    pub panel1_bit_schedule: Vec<usize>,
    pub panel1_curves_per_bit: usize,
    pub anomalous_curves_per_bit: usize,
    pub anomalous_small_mult: u64,
    pub coset_small_k: u64,
    pub perm_null_replicates: usize,
    pub truncation_chis: Vec<usize>,
    pub panel1_jacobi_max_sweeps: usize,
    pub panel1_jacobi_tol: f64,
    pub panel1_sv_rank_tol: f64,
    pub panel2_bit_schedule: Vec<usize>,
    pub panel2_curves_per_bit: usize,
    pub rho_walk_width: usize,
    pub rho_targets_per_curve: usize,
    pub rho_max_steps_factor: u64,
    pub panel2_null_replicates_per_bit: usize,
    pub target_fidelity: f64,
    pub panel2_jacobi_max_sweeps: usize,
    pub panel2_jacobi_tol: f64,
    pub panel2_sv_rank_tol: f64,
}

impl SeedsConfig {
    pub fn from_json_str(s: &str) -> Result<Self, String> {
        let v = parse_json(s)?;
        let streams = v.get("streams").ok_or("missing streams")?;
        let p1p = v.get("panel1_params").ok_or("missing panel1_params")?;
        let p2p = v.get("panel2_params").ok_or("missing panel2_params")?;

        let u64_f = |obj: &JsonVal, k: &str| -> Result<u64, String> {
            obj.get(k)
                .and_then(JsonVal::as_u64)
                .ok_or_else(|| format!("missing u64 {k}"))
        };
        let f64_f = |obj: &JsonVal, k: &str| -> Result<f64, String> {
            obj.get(k)
                .and_then(JsonVal::as_f64)
                .ok_or_else(|| format!("missing f64 {k}"))
        };
        let arr_usize = |obj: &JsonVal, k: &str| -> Result<Vec<usize>, String> {
            let a = obj
                .get(k)
                .and_then(JsonVal::as_arr)
                .ok_or_else(|| format!("missing arr {k}"))?;
            a.iter()
                .map(|x| x.as_u64().map(|u| u as usize).ok_or_else(|| format!("bad elem in {k}")))
                .collect()
        };

        Ok(Self {
            study_id: v
                .get("study_id")
                .and_then(JsonVal::as_str)
                .ok_or("missing study_id")?
                .to_string(),
            master_seed: u64_f(&v, "master_seed")?,
            panel1_curve_gen: u64_f(streams, "panel1_curve_gen")?,
            panel1_anomalous_gen: u64_f(streams, "panel1_anomalous_gen")?,
            panel1_coset_keys: u64_f(streams, "panel1_coset_keys")?,
            panel1_perm_null: u64_f(streams, "panel1_perm_null")?,
            panel1_pow2_shift: u64_f(streams, "panel1_pow2_shift")?,
            panel2_curve_gen: u64_f(streams, "panel2_curve_gen")?,
            panel2_rho_targets: u64_f(streams, "panel2_rho_targets")?,
            panel2_rho_walks: u64_f(streams, "panel2_rho_walks")?,
            panel2_perm_null: u64_f(streams, "panel2_perm_null")?,
            panel1_bit_schedule: arr_usize(&v, "panel1_bit_schedule")?,
            panel1_curves_per_bit: u64_f(&v, "panel1_curves_per_bit")? as usize,
            anomalous_curves_per_bit: u64_f(p1p, "anomalous_curves_per_bit")? as usize,
            anomalous_small_mult: u64_f(p1p, "anomalous_small_mult")?,
            coset_small_k: u64_f(p1p, "coset_small_k")?,
            perm_null_replicates: u64_f(p1p, "perm_null_replicates")? as usize,
            truncation_chis: arr_usize(p1p, "truncation_chis")?,
            panel1_jacobi_max_sweeps: u64_f(p1p, "jacobi_max_sweeps")? as usize,
            panel1_jacobi_tol: f64_f(p1p, "jacobi_tol")?,
            panel1_sv_rank_tol: f64_f(p1p, "sv_rank_tol")?,
            panel2_bit_schedule: arr_usize(&v, "panel2_bit_schedule")?,
            panel2_curves_per_bit: u64_f(&v, "panel2_curves_per_bit")? as usize,
            rho_walk_width: u64_f(p2p, "rho_walk_width")? as usize,
            rho_targets_per_curve: u64_f(p2p, "rho_targets_per_curve")? as usize,
            rho_max_steps_factor: u64_f(p2p, "rho_max_steps_factor")?,
            panel2_null_replicates_per_bit: u64_f(p2p, "null_replicates_per_bit")? as usize,
            target_fidelity: f64_f(p2p, "target_fidelity")?,
            panel2_jacobi_max_sweeps: u64_f(p2p, "jacobi_max_sweeps")? as usize,
            panel2_jacobi_tol: f64_f(p2p, "jacobi_tol")?,
            panel2_sv_rank_tol: f64_f(p2p, "sv_rank_tol")?,
        })
    }
}

// ============================================================================
// Modular Arithmetic & Primality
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
    if m <= 1 {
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
        let mut witness = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

// ============================================================================
// Short Weierstrass Prime-Field Elliptic Curves E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl Curve {
    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn on_curve(&self, pt: Point) -> bool {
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

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = match mod_inv(den, p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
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

    /// Table of encoded x([a]G) for a in 0..order, with x(Inf) = p.
    pub fn abscissa_table(&self) -> Vec<u32> {
        let n = self.order as usize;
        let mut xs = Vec::with_capacity(n);
        let mut cur = Point::Inf;
        for _ in 0..n {
            match cur {
                Point::Inf => xs.push(self.p as u32),
                Point::Aff(x, _) => xs.push(x as u32),
            }
            cur = self.add(cur, self.gen);
        }
        assert_eq!(cur, Point::Inf, "generator order verification failed");
        xs
    }
}

fn legendre_table(p: u64) -> Vec<i8> {
    let pu = p as usize;
    let mut tab = vec![-1i8; pu];
    tab[0] = 0;
    for y in 1..pu {
        let sq = ((y as u64) * (y as u64) % p) as usize;
        tab[sq] = 1;
    }
    tab
}

fn count_curve_order(p: u64, a: u64, b: u64, leg: &[i8]) -> u64 {
    let mut count = 1i64; // point at infinity
    let pu = p as usize;
    for x in 0..pu {
        let xu = x as u64;
        let rhs = ((xu * xu % p) * xu + a * xu + b) % p;
        count += 1 + (leg[rhs as usize] as i64);
    }
    count as u64
}

fn find_first_point(p: u64, a: u64, b: u64, leg: &[i8]) -> Option<Point> {
    let pu = p as usize;
    for x in 0..pu {
        let xu = x as u64;
        let rhs = ((xu * xu % p) * xu + a * xu + b) % p;
        if leg[rhs as usize] == 0 {
            return Some(Point::Aff(xu, 0));
        }
        if leg[rhs as usize] == 1 {
            // Find sqrt mod p (p <= 2^18 so Tonelli-Shanks or direct scan works; use Tonelli-Shanks).
            if let Some(y) = mod_sqrt(rhs, p) {
                return Some(Point::Aff(xu, y));
            }
        }
    }
    None
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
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
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    for _ in 0..128 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 && i < m {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        if i >= m {
            return None;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    None
}

/// Generate `count` distinct prime-order curves with both `p < 2^bits` and `2^(bits-1) < N < 2^bits`, `N != p`.
pub fn generate_prime_order_curves(
    bits: usize,
    count: usize,
    rng: &mut SplitMix64,
    require_anomalous: bool,
) -> Vec<Curve> {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let mut curves = Vec::with_capacity(count);
    let mut used_primes: Vec<u64> = Vec::new();

    // Pick primes p strictly inside (lo, hi) with room for Hasse interval if possible.
    let margin = if bits >= 7 {
        (2.0 * (hi as f64).sqrt()).ceil() as u64
    } else {
        4
    };
    let p_lo = (lo + margin).min(hi - 4);
    let p_hi = (hi - margin).max(p_lo + 2);

    let mut outer_tries = 0usize;
    while curves.len() < count && outer_tries < 50_000 {
        outer_tries += 1;
        let span = p_hi - p_lo;
        let cand_p = (p_lo + rng.next_range(span)) | 1;
        if cand_p <= 5 || cand_p >= hi || !is_prime(cand_p) || used_primes.contains(&cand_p) {
            continue;
        }
        let leg = legendre_table(cand_p);
        let max_curve_tries = if require_anomalous { 4096 } else { 512 };
        for _ in 0..max_curve_tries {
            let a = rng.next_range(cand_p);
            let b = 1 + rng.next_range(cand_p - 1);
            if !Curve::is_nonsingular(cand_p, a, b) {
                continue;
            }
            let ord = count_curve_order(cand_p, a, b, &leg);
            let ok = if require_anomalous {
                ord == cand_p
            } else {
                ord > lo && ord < hi && ord != cand_p && is_prime(ord)
            };
            if !ok {
                continue;
            }
            if let Some(gen) = find_first_point(cand_p, a, b, &leg) {
                let curve = Curve {
                    bits,
                    p: cand_p,
                    a,
                    b,
                    order: ord,
                    gen,
                };
                if curve.on_curve(gen) && curve.scalar_mul(ord, gen) == Point::Inf {
                    used_primes.push(cand_p);
                    curves.push(curve);
                    break;
                }
            }
        }
    }
    assert_eq!(
        curves.len(),
        count,
        "failed to generate {count} curves at {bits}b (anomalous={require_anomalous})"
    );
    curves
}

// ============================================================================
// Exact Real Symmetric & Complex Hermitian Jacobi Eigendecomposition
// ============================================================================

#[derive(Clone, Debug)]
pub struct EigenResult {
    pub eigenvalues: Vec<f64>,
    pub max_offdiag: f64,
    pub sweeps: usize,
}

/// Exact cyclic threshold Jacobi eigendecomposition of an `n x n` real symmetric matrix.
pub fn jacobi_symmetric_eigenvalues(
    mat: &mut [f64],
    n: usize,
    max_sweeps: usize,
    tol: f64,
) -> EigenResult {
    if n == 0 {
        return EigenResult {
            eigenvalues: Vec::new(),
            max_offdiag: 0.0,
            sweeps: 0,
        };
    }
    if n == 1 {
        return EigenResult {
            eigenvalues: vec![mat[0].max(0.0)],
            max_offdiag: 0.0,
            sweeps: 0,
        };
    }
    if n == 2 {
        let a = mat[0];
        let b = mat[1];
        let d = mat[3];
        let tr = 0.5 * (a + d);
        let diff = 0.5 * (a - d);
        let rad = (diff * diff + b * b).sqrt();
        let mut eigs = vec![(tr + rad).max(0.0), (tr - rad).max(0.0)];
        eigs.sort_by(|x, y| y.total_cmp(x));
        return EigenResult {
            eigenvalues: eigs,
            max_offdiag: 0.0,
            sweeps: 1,
        };
    }

    let mut sweeps_used = 0usize;

    for sweep in 0..max_sweeps {
        sweeps_used = sweep + 1;
        let mut max_off = 0.0f64;
        for p in 0..n {
            let row_p = p * n;
            for q in (p + 1)..n {
                let v = mat[row_p + q].abs();
                if v > max_off {
                    max_off = v;
                }
            }
        }
        if max_off <= tol {
            break;
        }
        let thresh = if sweep < 2 {
            0.20 * max_off
        } else if sweep < 4 {
            0.05 * max_off
        } else {
            tol * 0.1
        };

        for p in 0..n {
            let row_p = p * n;
            for q in (p + 1)..n {
                let apq = mat[row_p + q];
                let abs_apq = apq.abs();
                if abs_apq <= thresh {
                    continue;
                }
                let app = mat[row_p + p];
                let row_q = q * n;
                let aqq = mat[row_q + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                mat[row_p + p] = app - t * apq;
                mat[row_q + q] = aqq + t * apq;
                mat[row_p + q] = 0.0;
                mat[row_q + p] = 0.0;

                // Contiguous reads from row_p and row_q, symmetric mirror writes
                for k in 0..n {
                    if k == p || k == q {
                        continue;
                    }
                    let apk = mat[row_p + k];
                    let aqk = mat[row_q + k];
                    let npk = c * apk - s * aqk;
                    let nqk = s * apk + c * aqk;
                    mat[row_p + k] = npk;
                    mat[k * n + p] = npk;
                    mat[row_q + k] = nqk;
                    mat[k * n + q] = nqk;
                }
            }
        }
    }

    // Recompute exact residual after final sweep
    let mut rem_off = 0.0f64;
    for p in 0..n {
        let row_p = p * n;
        for q in (p + 1)..n {
            let v = mat[row_p + q].abs();
            if v > rem_off {
                rem_off = v;
            }
        }
    }

    let mut eigs: Vec<f64> = (0..n).map(|i| mat[i * n + i]).collect();
    eigs.sort_by(|x, y| y.total_cmp(x));
    EigenResult {
        eigenvalues: eigs,
        max_offdiag: rem_off,
        sweeps: sweeps_used,
    }
}

/// Exact cyclic threshold Hermitian Jacobi eigendecomposition of an `n x n` Hermitian matrix
/// stored as separate real (`gr`) and imaginary (`gi`) row-major arrays.
pub fn jacobi_hermitian_eigenvalues(
    gr: &mut [f64],
    gi: &mut [f64],
    n: usize,
    max_sweeps: usize,
    tol: f64,
) -> EigenResult {
    if n == 0 {
        return EigenResult {
            eigenvalues: Vec::new(),
            max_offdiag: 0.0,
            sweeps: 0,
        };
    }
    if n == 1 {
        return EigenResult {
            eigenvalues: vec![gr[0].max(0.0)],
            max_offdiag: 0.0,
            sweeps: 0,
        };
    }
    if n == 2 {
        let a = gr[0];
        let d = gr[3];
        let br = gr[1];
        let bi = gi[1];
        let tr = 0.5 * (a + d);
        let diff = 0.5 * (a - d);
        let rad = (diff * diff + br * br + bi * bi).sqrt();
        let mut eigs = vec![(tr + rad).max(0.0), (tr - rad).max(0.0)];
        eigs.sort_by(|x, y| y.total_cmp(x));
        return EigenResult {
            eigenvalues: eigs,
            max_offdiag: 0.0,
            sweeps: 1,
        };
    }

    let mut sweeps_used = 0usize;
    let tol2 = tol * tol;

    for sweep in 0..max_sweeps {
        sweeps_used = sweep + 1;
        let mut max_off2 = 0.0f64;
        for p in 0..n {
            let rp = p * n;
            for q in (p + 1)..n {
                let zr = gr[rp + q];
                let zi = gi[rp + q];
                let mag2 = zr * zr + zi * zi;
                if mag2 > max_off2 {
                    max_off2 = mag2;
                }
            }
        }
        if max_off2 <= tol2 {
            break;
        }
        let max_off = max_off2.sqrt();
        let thresh = if sweep < 2 {
            0.20 * max_off
        } else if sweep < 4 {
            0.05 * max_off
        } else {
            tol * 0.1
        };
        let thresh2 = thresh * thresh;

        for p in 0..n {
            let rp = p * n;
            for q in (p + 1)..n {
                let zr = gr[rp + q];
                let zi = gi[rp + q];
                let mag2 = zr * zr + zi * zi;
                if mag2 <= thresh2 {
                    continue;
                }
                let mag = mag2.sqrt();
                let ur = zr / mag;
                let ui = zi / mag;
                let app = gr[rp + p];
                let rq = q * n;
                let aqq = gr[rq + q];
                let tau = (aqq - app) / (2.0 * mag);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                let sur = s * ur;
                let sui = s * ui;

                gr[rp + p] = app - t * mag;
                gi[rp + p] = 0.0;
                gr[rq + q] = aqq + t * mag;
                gi[rq + q] = 0.0;
                gr[rp + q] = 0.0;
                gi[rp + q] = 0.0;
                gr[rq + p] = 0.0;
                gi[rq + p] = 0.0;

                // Contiguous reads from row rp and row rq (since G[k,p] = conj(G[p,k])).
                for k in 0..n {
                    if k == p || k == q {
                        continue;
                    }
                    let xr = gr[rp + k];
                    let xi = -gi[rp + k];
                    let yr = gr[rq + k];
                    let yi = -gi[rq + k];

                    let nxr = c * xr - (sur * yr + sui * yi);
                    let nxi = c * xi - (sur * yi - sui * yr);
                    let nyr = (sur * xr - sui * xi) + c * yr;
                    let nyi = (sur * xi + sui * xr) + c * yi;

                    gr[rp + k] = nxr;
                    gi[rp + k] = -nxi;
                    gr[rq + k] = nyr;
                    gi[rq + k] = -nyi;

                    let rk = k * n;
                    gr[rk + p] = nxr;
                    gi[rk + p] = nxi;
                    gr[rk + q] = nyr;
                    gi[rk + q] = nyi;
                }
            }
        }
    }

    let mut rem_off = 0.0f64;
    for p in 0..n {
        let rp = p * n;
        for q in (p + 1)..n {
            let zr = gr[rp + q];
            let zi = gi[rp + q];
            let mag = (zr * zr + zi * zi).sqrt();
            if mag > rem_off {
                rem_off = mag;
            }
        }
    }

    let mut eigs: Vec<f64> = (0..n).map(|i| gr[i * n + i]).collect();
    eigs.sort_by(|x, y| y.total_cmp(x));
    EigenResult {
        eigenvalues: eigs,
        max_offdiag: rem_off,
        sweeps: sweeps_used,
    }
}

// ============================================================================
// Exact Connected-Component Bipartite SVD & Entanglement Spectrum Summary
// ============================================================================

#[derive(Clone, Debug)]
pub struct SpectrumStats {
    pub schmidt_rank: usize,
    pub norm_sum: f64,
    pub norm_err: f64,
    pub max_offdiag: f64,
    pub s1_vn: f64,
    pub s2_renyi2: f64,
    pub fidelities: Vec<f64>,
    pub chi_50: usize,
    pub chi_99: usize,
    pub top1_sq: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct SpectralOpts<'a> {
    pub max_sweeps: usize,
    pub tol: f64,
    pub sv_rank_tol: f64,
    pub truncation_chis: &'a [usize],
}

pub fn summarize_spectrum(
    mut eigvals: Vec<f64>,
    max_offdiag: f64,
    sv_rank_tol: f64,
    truncation_chis: &[usize],
) -> SpectrumStats {
    eigvals.sort_by(|a, b| b.total_cmp(a));
    // Gram eigenvalues lambda_i = sigma_i^2 in f64 have numerical-zero floor ~1e-14;
    // clamp lambda threshold at 1e-12 to reject floating-point zeros cleanly.
    let lam_tol = (sv_rank_tol * sv_rank_tol).max(1e-12);
    let mut norm_sum = 0.0f64;
    let mut purity = 0.0f64;
    let mut s1 = 0.0f64;
    let mut rank = 0usize;

    for &lam_raw in &eigvals {
        let lam = if lam_raw > 0.0 { lam_raw } else { 0.0 };
        norm_sum += lam;
        if lam > lam_tol {
            rank += 1;
        }
        if lam > 1e-15 {
            s1 -= lam * lam.log2();
            purity += lam * lam;
        }
    }
    let s2 = if purity > 1e-30 { -purity.log2() } else { 0.0 };

    let mut fidelities = Vec::with_capacity(truncation_chis.len());
    for &chi in truncation_chis {
        let take = chi.min(eigvals.len());
        let f: f64 = eigvals[..take]
            .iter()
            .map(|&v| if v > 0.0 { v } else { 0.0 })
            .sum();
        fidelities.push(f.min(1.0));
    }

    let mut cum = 0.0f64;
    let mut chi_50 = rank;
    let mut chi_99 = rank;
    let mut found_50 = false;
    for (idx, &lam_raw) in eigvals.iter().enumerate() {
        cum += if lam_raw > 0.0 { lam_raw } else { 0.0 };
        if !found_50 && cum >= 0.50 - 1e-12 {
            chi_50 = idx + 1;
            found_50 = true;
        }
        if cum >= 0.99 - 1e-12 {
            chi_99 = idx + 1;
            break;
        }
    }

    SpectrumStats {
        schmidt_rank: rank,
        norm_sum,
        norm_err: (norm_sum - 1.0).abs(),
        max_offdiag,
        s1_vn: s1.max(0.0),
        s2_renyi2: s2.max(0.0),
        fidelities,
        chi_50,
        chi_99,
        top1_sq: eigvals.first().copied().unwrap_or(0.0).max(0.0),
    }
}

/// Exact singular-value-squared spectrum of a sparse real bipartite amplitude matrix
/// via exact connected-component block decomposition + symmetric Jacobi on each block's
/// smaller Gram matrix (`M_k M_k^T` or `M_k^T M_k`).
pub fn sparse_bipartite_spectrum(
    entries: &[(usize, usize, f64)],
    max_sweeps: usize,
    tol: f64,
    sv_rank_tol: f64,
    truncation_chis: &[usize],
) -> SpectrumStats {
    if entries.is_empty() {
        return summarize_spectrum(Vec::new(), 0.0, sv_rank_tol, truncation_chis);
    }

    // Compress occupied row and col indices
    let mut row_map: HashMap<usize, usize> = HashMap::new();
    let mut col_map: HashMap<usize, usize> = HashMap::new();
    let mut comp_entries: Vec<(usize, usize, f64)> = Vec::with_capacity(entries.len());

    for &(r, c, v) in entries {
        let nr = row_map.len();
        let ri = *row_map.entry(r).or_insert(nr);
        let nc = col_map.len();
        let ci = *col_map.entry(c).or_insert(nc);
        comp_entries.push((ri, ci, v));
    }

    let num_rows = row_map.len();
    let num_cols = col_map.len();

    let mut row_adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); num_rows];
    let mut col_adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); num_cols];
    for &(ri, ci, v) in &comp_entries {
        row_adj[ri].push((ci, v));
        col_adj[ci].push((ri, v));
    }

    let mut row_vis = vec![false; num_rows];
    let mut col_vis = vec![false; num_cols];
    let mut all_eigs: Vec<f64> = Vec::with_capacity(num_rows.min(num_cols));
    let mut max_off = 0.0f64;

    let mut r_local = vec![usize::MAX; num_rows];
    let mut c_local = vec![usize::MAX; num_cols];

    for r0 in 0..num_rows {
        if row_vis[r0] {
            continue;
        }
        let mut comp_rows = Vec::new();
        let mut comp_cols = Vec::new();
        row_vis[r0] = true;
        comp_rows.push(r0);
        let mut r_head = 0usize;
        let mut c_head = 0usize;

        while r_head < comp_rows.len() || c_head < comp_cols.len() {
            while r_head < comp_rows.len() {
                let r = comp_rows[r_head];
                r_head += 1;
                for &(c, _) in &row_adj[r] {
                    if !col_vis[c] {
                        col_vis[c] = true;
                        comp_cols.push(c);
                    }
                }
            }
            while c_head < comp_cols.len() {
                let c = comp_cols[c_head];
                c_head += 1;
                for &(r, _) in &col_adj[c] {
                    if !row_vis[r] {
                        row_vis[r] = true;
                        comp_rows.push(r);
                    }
                }
            }
        }

        let nr = comp_rows.len();
        let nc = comp_cols.len();
        if nr == 1 {
            let r = comp_rows[0];
            let s2: f64 = row_adj[r].iter().map(|&(_, v)| v * v).sum();
            all_eigs.push(s2);
            continue;
        }
        if nc == 1 {
            let c = comp_cols[0];
            let s2: f64 = col_adj[c].iter().map(|&(_, v)| v * v).sum();
            all_eigs.push(s2);
            continue;
        }

        for (i, &r) in comp_rows.iter().enumerate() {
            r_local[r] = i;
        }
        for (j, &c) in comp_cols.iter().enumerate() {
            c_local[c] = j;
        }

        if nr <= nc {
            // Form G = M_k M_k^T (nr x nr)
            let mut g = vec![0.0f64; nr * nr];
            for &c in &comp_cols {
                let adj = &col_adj[c];
                for &(r1, v1) in adj {
                    let i1 = r_local[r1];
                    let row_i1 = i1 * nr;
                    for &(r2, v2) in adj {
                        let i2 = r_local[r2];
                        g[row_i1 + i2] += v1 * v2;
                    }
                }
            }
            let eig = jacobi_symmetric_eigenvalues(&mut g, nr, max_sweeps, tol);
            if eig.max_offdiag > max_off {
                max_off = eig.max_offdiag;
            }
            all_eigs.extend(eig.eigenvalues);
        } else {
            // Form G = M_k^T M_k (nc x nc)
            let mut g = vec![0.0f64; nc * nc];
            for &r in &comp_rows {
                let adj = &row_adj[r];
                for &(c1, v1) in adj {
                    let j1 = c_local[c1];
                    let row_j1 = j1 * nc;
                    for &(c2, v2) in adj {
                        let j2 = c_local[c2];
                        g[row_j1 + j2] += v1 * v2;
                    }
                }
            }
            let eig = jacobi_symmetric_eigenvalues(&mut g, nc, max_sweeps, tol);
            if eig.max_offdiag > max_off {
                max_off = eig.max_offdiag;
            }
            all_eigs.extend(eig.eigenvalues);
        }

        for &r in &comp_rows {
            r_local[r] = usize::MAX;
        }
        for &c in &comp_cols {
            c_local[c] = usize::MAX;
        }
    }

    summarize_spectrum(all_eigs, max_off, sv_rank_tol, truncation_chis)
}

/// Build the interleaved cut-`c` amplitude entries for `|psi> = (1/sqrt(N)) sum_{a=0}^{N-1} |a>|f(a)>`.
/// Left = `(a mod 2^c, f(a) mod 2^c)` (2c qubits), Right = `(a >> c, f(a) >> c)` (2(b-c) qubits).
pub fn interleaved_cut_spectrum(
    f_vals: &[u32],
    bits: usize,
    cut: usize,
    max_sweeps: usize,
    tol: f64,
    sv_rank_tol: f64,
    truncation_chis: &[usize],
) -> SpectrumStats {
    let n = f_vals.len();
    let inv = 1.0 / (n as f64).sqrt();
    let mask = (1usize << cut) - 1;
    let hi_shift = bits - cut;
    let mut entries = Vec::with_capacity(n);
    for (a, &y_u32) in f_vals.iter().enumerate() {
        let y = y_u32 as usize;
        let left = ((a & mask) << cut) | (y & mask);
        let right = ((a >> cut) << hi_shift) | (y >> cut);
        entries.push((left, right, inv));
    }
    sparse_bipartite_spectrum(&entries, max_sweeps, tol, sv_rank_tol, truncation_chis)
}

/// Build the full input|output register cut `A | B` spectrum for `|psi> = (1/sqrt(N)) sum |a>|f(a)>`.
pub fn register_ab_cut_spectrum(
    f_vals: &[u32],
    max_sweeps: usize,
    tol: f64,
    sv_rank_tol: f64,
    truncation_chis: &[usize],
) -> SpectrumStats {
    let n = f_vals.len();
    let inv = 1.0 / (n as f64).sqrt();
    let mut entries = Vec::with_capacity(n);
    for (a, &y) in f_vals.iter().enumerate() {
        entries.push((a, y as usize, inv));
    }
    sparse_bipartite_spectrum(&entries, max_sweeps, tol, sv_rank_tol, truncation_chis)
}

/// Exact midpoint (or cut-`c`) Schmidt spectrum of the `b`-qubit phase-oracle state
/// `|phi> = (1/sqrt(N)) sum_{a=0}^{N-1} exp(2*pi*i * f(a) / phase_mod) |a>`
/// via exact Hermitian Jacobi on the smaller Gram matrix (`D_min x D_min`, `D_min = min(2^c, 2^(b-c))`).
pub fn phase_oracle_cut_spectrum(
    f_vals: &[u32],
    phase_mod: u64,
    bits: usize,
    cut: usize,
    opts: SpectralOpts<'_>,
) -> SpectrumStats {
    let max_sweeps = opts.max_sweeps;
    let tol = opts.tol;
    let sv_rank_tol = opts.sv_rank_tol;
    let truncation_chis = opts.truncation_chis;
    let n = f_vals.len();
    let d_l = 1usize << cut;
    let d_r = 1usize << (bits - cut);
    let mask = d_l - 1;
    let scale = std::f64::consts::TAU / (phase_mod as f64);
    let inv_n = 1.0 / (n as f64);

    // Precompute cos/sin amplitudes for all a < N
    let mut cr = vec![0.0f64; n];
    let mut ci = vec![0.0f64; n];
    for (a, &y) in f_vals.iter().enumerate() {
        let ang = (y as f64) * scale;
        let (s, c) = ang.sin_cos();
        cr[a] = c;
        ci[a] = s;
    }

    if d_l <= d_r {
        // Form G = M M^dagger (d_l x d_l)
        let mut gr = vec![0.0f64; d_l * d_l];
        let mut gi = vec![0.0f64; d_l * d_l];
        for r1 in 0..d_l {
            let row = r1 * d_l;
            for r2 in r1..d_l {
                let mut sr = 0.0f64;
                let mut si = 0.0f64;
                let mut a1 = r1;
                let mut a2 = r2;
                while a1 < n && a2 < n {
                    // (cr[a1] + i*ci[a1]) * (cr[a2] - i*ci[a2])
                    let c1r = cr[a1];
                    let c1i = ci[a1];
                    let c2r = cr[a2];
                    let c2i = ci[a2];
                    sr += c1r * c2r + c1i * c2i;
                    si += c1i * c2r - c1r * c2i;
                    a1 += d_l;
                    a2 += d_l;
                }
                sr *= inv_n;
                si *= inv_n;
                gr[row + r2] = sr;
                gi[row + r2] = si;
                if r1 != r2 {
                    gr[r2 * d_l + r1] = sr;
                    gi[r2 * d_l + r1] = -si;
                } else {
                    gi[row + r1] = 0.0;
                }
            }
        }
        let eig = jacobi_hermitian_eigenvalues(&mut gr, &mut gi, d_l, max_sweeps, tol);
        summarize_spectrum(eig.eigenvalues, eig.max_offdiag, sv_rank_tol, truncation_chis)
    } else {
        // Form G = M^T conj(M) (d_r x d_r)
        let mut gr = vec![0.0f64; d_r * d_r];
        let mut gi = vec![0.0f64; d_r * d_r];
        for c1 in 0..d_r {
            let base1 = c1 << cut;
            let row = c1 * d_r;
            for c2 in c1..d_r {
                let base2 = c2 << cut;
                let mut sr = 0.0f64;
                let mut si = 0.0f64;
                for r in 0..=mask {
                    let a1 = base1 | r;
                    let a2 = base2 | r;
                    if a1 >= n || a2 >= n {
                        break;
                    }
                    let c1r = cr[a1];
                    let c1i = ci[a1];
                    let c2r = cr[a2];
                    let c2i = ci[a2];
                    sr += c1r * c2r + c1i * c2i;
                    si += c1i * c2r - c1r * c2i;
                }
                sr *= inv_n;
                si *= inv_n;
                gr[row + c2] = sr;
                gi[row + c2] = si;
                if c1 != c2 {
                    gr[c2 * d_r + c1] = sr;
                    gi[c2 * d_r + c1] = -si;
                } else {
                    gi[row + c1] = 0.0;
                }
            }
        }
        let eig = jacobi_hermitian_eigenvalues(&mut gr, &mut gi, d_r, max_sweeps, tol);
        summarize_spectrum(eig.eigenvalues, eig.max_offdiag, sv_rank_tol, truncation_chis)
    }
}

// ============================================================================
// Matched W = 16 Cycle-Free Pollard Rho Solver
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub solved: bool,
    pub verified: bool,
    pub recovered_k: u64,
    pub true_k: u64,
    pub group_ops: u64,
    pub restarts: u32,
    pub s_rho: f64,
}

/// Cycle-free W-adding walk Pollard rho using exact visited-point collision detection
/// (1 group addition per step, strict bounded loop cap, exact verification `[k_rec]G == Q`).
pub fn solve_pollard_rho(
    curve: &Curve,
    q: Point,
    true_k: u64,
    walk_width: usize,
    max_steps_factor: u64,
    rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.order;
    let sqrt_n = (n as f64).sqrt();
    let max_steps = max_steps_factor * (sqrt_n.ceil() as u64) + 1000;
    let mask = walk_width - 1;
    assert!(walk_width.is_power_of_two(), "walk_width must be power of two");

    // Precompute W = 16 random-walk steps M_j = [u_j]G + [v_j]Q
    let mut step_pts = Vec::with_capacity(walk_width);
    let mut step_u = Vec::with_capacity(walk_width);
    let mut step_v = Vec::with_capacity(walk_width);
    for _ in 0..walk_width {
        let u = 1 + rng.next_range(n - 1);
        let v = 1 + rng.next_range(n - 1);
        let pt = curve.add(curve.scalar_mul(u, curve.gen), curve.scalar_mul(v, q));
        step_pts.push(pt);
        step_u.push(u);
        step_v.push(v);
    }

    let mut total_ops = 0u64;
    let mut restarts = 0u32;

    for attempt in 0..8u32 {
        if attempt > 0 {
            restarts += 1;
        }
        let mut a = 1 + rng.next_range(n - 1);
        let mut b = 1 + rng.next_range(n - 1);
        let mut cur = curve.add(curve.scalar_mul(a, curve.gen), curve.scalar_mul(b, q));
        let mut visited: HashMap<Point, (u64, u64)> = HashMap::new();
        visited.insert(cur, (a, b));

        for _ in 0..max_steps {
            let idx = match cur {
                Point::Inf => 0,
                Point::Aff(x, _) => (x as usize) & mask,
            };
            cur = curve.add(cur, step_pts[idx]);
            a = mod_add(a, step_u[idx], n);
            b = mod_add(b, step_v[idx], n);
            total_ops += 1;

            if let Some(&(prev_a, prev_b)) = visited.get(&cur) {
                let da = mod_sub(a, prev_a, n);
                let db = mod_sub(prev_b, b, n);
                if db != 0 {
                    if let Some(inv_db) = mod_inv(db, n) {
                        let k_rec = mod_mul(da, inv_db, n);
                        let check = curve.scalar_mul(k_rec, curve.gen) == q;
                        return RhoResult {
                            solved: true,
                            verified: check && k_rec == true_k,
                            recovered_k: k_rec,
                            true_k,
                            group_ops: total_ops,
                            restarts,
                            s_rho: (total_ops as f64) / sqrt_n,
                        };
                    }
                }
                // Degenerate collision (db == 0): restart with fresh starting point
                break;
            }
            visited.insert(cur, (a, b));
        }
    }

    RhoResult {
        solved: false,
        verified: false,
        recovered_k: 0,
        true_k,
        group_ops: total_ops,
        restarts,
        s_rho: (total_ops as f64) / sqrt_n,
    }
}

// ============================================================================
// Statistics Helpers
// ============================================================================

pub fn mean(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        return 0.0;
    }
    xs.iter().sum::<f64>() / (xs.len() as f64)
}

pub fn std_dev(xs: &[f64]) -> f64 {
    if xs.len() < 2 {
        return 0.0;
    }
    let m = mean(xs);
    let var = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / ((xs.len() - 1) as f64);
    var.sqrt()
}

/// Ordinary least squares slope `dy / dx` and intercept.
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    if xs.len() < 2 {
        return (0.0, 0.0);
    }
    let mx = mean(xs);
    let my = mean(ys);
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        num += dx * (y - my);
        den += dx * dx;
    }
    if den.abs() < 1e-18 {
        return (0.0, my);
    }
    let slope = num / den;
    let intercept = my - slope * mx;
    (slope, intercept)
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_symmetric_jacobi_invariants() {
        let n = 12;
        let mut rng = SplitMix64::new(12345);
        let mut a = vec![0.0f64; n * n];
        for i in 0..n {
            for j in i..n {
                let v = ((rng.next_u64() % 1000) as f64) / 500.0 - 1.0;
                a[i * n + j] = v;
                a[j * n + i] = v;
            }
        }
        // Make positive semidefinite M^T M
        let mut g = vec![0.0f64; n * n];
        for i in 0..n {
            for j in 0..n {
                let mut s = 0.0;
                for k in 0..n {
                    s += a[i * n + k] * a[j * n + k];
                }
                g[i * n + j] = s;
            }
        }
        let tr: f64 = (0..n).map(|i| g[i * n + i]).sum();
        let frob2: f64 = g.iter().map(|&x| x * x).sum();

        let res = jacobi_symmetric_eigenvalues(&mut g, n, 64, 1e-13);
        let eig_sum: f64 = res.eigenvalues.iter().sum();
        let eig_sq_sum: f64 = res.eigenvalues.iter().map(|&x| x * x).sum();
        assert!(res.max_offdiag < 1e-12);
        assert!((eig_sum - tr).abs() < 1e-10);
        assert!((eig_sq_sum - frob2).abs() < 1e-9);
    }

    #[test]
    fn test_hermitian_jacobi_matches_real_block_embedding() {
        let n = 8;
        let mut rng = SplitMix64::new(98765);
        let mut mr = vec![0.0f64; n * n];
        let mut mi = vec![0.0f64; n * n];
        for k in 0..(n * n) {
            mr[k] = ((rng.next_u64() % 2000) as f64) / 1000.0 - 1.0;
            mi[k] = ((rng.next_u64() % 2000) as f64) / 1000.0 - 1.0;
        }
        // G = M M^dagger
        let mut gr = vec![0.0f64; n * n];
        let mut gi = vec![0.0f64; n * n];
        for i in 0..n {
            for j in 0..n {
                let mut sr = 0.0;
                let mut si = 0.0;
                for k in 0..n {
                    let ar = mr[i * n + k];
                    let ai = mi[i * n + k];
                    let br = mr[j * n + k];
                    let bi = mi[j * n + k];
                    sr += ar * br + ai * bi;
                    si += ai * br - ar * bi;
                }
                gr[i * n + j] = sr;
                gi[i * n + j] = si;
            }
        }
        // Build 2n x 2n real symmetric embedding [[Re G, -Im G], [Im G, Re G]]
        let n2 = 2 * n;
        let mut real_blk = vec![0.0f64; n2 * n2];
        for i in 0..n {
            for j in 0..n {
                real_blk[i * n2 + j] = gr[i * n + j];
                real_blk[i * n2 + (n + j)] = -gi[i * n + j];
                real_blk[(n + i) * n2 + j] = gi[i * n + j];
                real_blk[(n + i) * n2 + (n + j)] = gr[i * n + j];
            }
        }
        let h_res = jacobi_hermitian_eigenvalues(&mut gr, &mut gi, n, 64, 1e-13);
        let r_res = jacobi_symmetric_eigenvalues(&mut real_blk, n2, 64, 1e-13);
        assert!(h_res.max_offdiag < 1e-12);
        assert!(r_res.max_offdiag < 1e-12);
        // Each Hermitian eigenvalue appears twice in real block matrix
        for i in 0..n {
            assert!((h_res.eigenvalues[i] - r_res.eigenvalues[2 * i]).abs() < 1e-11);
            assert!((h_res.eigenvalues[i] - r_res.eigenvalues[2 * i + 1]).abs() < 1e-11);
        }
    }

    #[test]
    fn test_sparse_component_svd_matches_dense_gram() {
        let mut rng = SplitMix64::new(4242);
        let n = 47usize;
        let perm = rng.random_bijection(n);
        let inv = 1.0 / (n as f64).sqrt();
        let bits = 6usize;
        let cut = 3usize;
        let mask = (1usize << cut) - 1;
        let mut entries = Vec::with_capacity(n);
        let dim = 1usize << (2 * cut);
        let mut m_dense = vec![0.0f64; dim * dim];
        for (a, &y_u32) in perm.iter().enumerate() {
            let y = y_u32 as usize;
            let l = ((a & mask) << cut) | (y & mask);
            let r = ((a >> cut) << (bits - cut)) | (y >> cut);
            entries.push((l, r, inv));
            m_dense[l * dim + r] += inv;
        }
        let sparse_stats =
            sparse_bipartite_spectrum(&entries, 64, 1e-13, 1e-10, &[2, 4, 8, 16, 32]);
        // Dense G = M M^T (64 x 64)
        let mut g = vec![0.0f64; dim * dim];
        for i in 0..dim {
            for j in 0..dim {
                let mut s = 0.0;
                for k in 0..dim {
                    s += m_dense[i * dim + k] * m_dense[j * dim + k];
                }
                g[i * dim + j] = s;
            }
        }
        let d_eig = jacobi_symmetric_eigenvalues(&mut g, dim, 64, 1e-13);
        let dense_stats = summarize_spectrum(
            d_eig.eigenvalues,
            d_eig.max_offdiag,
            1e-10,
            &[2, 4, 8, 16, 32],
        );
        assert_eq!(sparse_stats.schmidt_rank, dense_stats.schmidt_rank);
        assert!((sparse_stats.s1_vn - dense_stats.s1_vn).abs() < 1e-11);
        assert!((sparse_stats.s2_renyi2 - dense_stats.s2_renyi2).abs() < 1e-11);
        assert!(sparse_stats.norm_err < 1e-12);
    }

    #[test]
    fn test_pow2_addition_control_exact_rank_two() {
        let chis = [2, 4, 8, 16, 32];
        for bits in 6..=9 {
            let n = 1usize << bits;
            let s = (1usize << (bits - 1)) + 5; // odd, non-zero in every low bit block
            let f_vals: Vec<u32> = (0..n).map(|a| ((a + s) & (n - 1)) as u32).collect();
            for cut in 1..bits {
                let st = interleaved_cut_spectrum(&f_vals, bits, cut, 64, 1e-13, 1e-10, &chis);
                assert_eq!(st.schmidt_rank, 2, "expected exact chi=2 at bits={bits} cut={cut}");
                assert!(st.s1_vn <= 1.0 + 1e-12);
                assert!((st.fidelities[0] - 1.0).abs() < 1e-11);
                assert!(st.norm_err < 1e-11);
            }
            let opts = SpectralOpts {
                max_sweeps: 64,
                tol: 1e-13,
                sv_rank_tol: 1e-10,
                truncation_chis: &chis,
            };
            // Linear phase state is exact product state (chi == 1, S_1 == 0)
            let ph = phase_oracle_cut_spectrum(&f_vals, n as u64, bits, bits / 2, opts);
            assert_eq!(ph.schmidt_rank, 1);
            assert!(ph.s1_vn < 1e-11);
        }
    }

    #[test]
    fn test_elliptic_ab_cut_and_pollard_rho() {
        let mut rng = SplitMix64::new(77777);
        let curves = generate_prime_order_curves(8, 2, &mut rng, false);
        let chis = [2, 4, 8, 16, 32];
        for curve in &curves {
            let xs = curve.abscissa_table();
            let ab = register_ab_cut_spectrum(&xs, 64, 1e-13, 1e-10, &chis);
            let n = curve.order as f64;
            let expected_rank = curve.order.div_ceil(2) as usize;
            let expected_s1 = n.log2() - (n - 1.0) / n;
            assert_eq!(ab.schmidt_rank, expected_rank);
            assert!((ab.s1_vn - expected_s1).abs() < 1e-10);
            assert!(ab.norm_err < 1e-11);

            let k = 1 + rng.next_range(curve.order - 1);
            let q = curve.scalar_mul(k, curve.gen);
            let rho = solve_pollard_rho(curve, q, k, 16, 40, &mut rng);
            assert!(rho.solved && rho.verified);
        }
    }

    #[test]
    fn test_anomalous_curve_generation_and_linear_lift() {
        let mut rng = SplitMix64::new(88888);
        let curves = generate_prime_order_curves(7, 2, &mut rng, true);
        let chis = [2, 4, 8, 16, 32];
        for c in &curves {
            assert_eq!(c.order, c.p);
            // On prime domain a < p < 2^b, y = a splits into full rows + 1 partial boundary row -> exact rank 2!
            let lin1: Vec<u32> = (0..c.p).map(|a| a as u32).collect();
            let st1 = interleaved_cut_spectrum(&lin1, 7, 3, 64, 1e-13, 1e-10, &chis);
            assert_eq!(st1.schmidt_rank, 2);
            assert!((st1.fidelities[0] - 1.0).abs() < 1e-11);
            // On power-of-two domain a < 2^b, y = a has exact rank 1 (product state).
            let lin_pow2: Vec<u32> = (0..(1u32 << 7)).collect();
            let st_p2 = interleaved_cut_spectrum(&lin_pow2, 7, 3, 64, 1e-13, 1e-10, &chis);
            assert_eq!(st_p2.schmidt_rank, 1);
            assert!(st_p2.s1_vn < 1e-11);
        }
    }
}
