#![forbid(unsafe_code)]

use std::collections::{BTreeMap, HashSet};
use std::f64::consts::PI;
use std::thread;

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

    pub fn gen_range_u64(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_range_usize(&mut self, bound: usize) -> usize {
        self.gen_range_u64(bound as u64) as usize
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range_usize(i + 1);
            slice.swap(i, j);
        }
    }

    pub fn sample_distinct_indices(&mut self, n: usize, k: usize) -> Vec<usize> {
        assert!(k <= n);
        let mut pool: Vec<usize> = (0..n).collect();
        for i in 0..k {
            let j = i + self.gen_range_usize(n - i);
            pool.swap(i, j);
        }
        pool.truncate(k);
        pool
    }
}

// ============================================================================
// Minimal Zero-Dependency JSON Parser for SEEDS.json
// ============================================================================

#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool(bool),
    Num(f64),
    Int(u64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
}

impl JsonVal {
    pub fn as_obj(&self) -> &BTreeMap<String, JsonVal> {
        match self {
            JsonVal::Obj(m) => m,
            _ => panic!("expected JSON object"),
        }
    }

    pub fn get(&self, key: &str) -> &JsonVal {
        self.as_obj()
            .get(key)
            .unwrap_or_else(|| panic!("missing JSON key: {key}"))
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Int(v) => *v,
            JsonVal::Num(v) => *v as u64,
            _ => panic!("expected JSON u64"),
        }
    }

    pub fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }

    pub fn as_f64(&self) -> f64 {
        match self {
            JsonVal::Num(v) => *v,
            JsonVal::Int(v) => *v as f64,
            _ => panic!("expected JSON f64"),
        }
    }

    pub fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s.as_str(),
            _ => panic!("expected JSON string"),
        }
    }

    pub fn as_u32_vec(&self) -> Vec<u32> {
        match self {
            JsonVal::Arr(a) => a.iter().map(|v| v.as_u64() as u32).collect(),
            _ => panic!("expected JSON array"),
        }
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
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn peek(&mut self) -> Option<u8> {
        self.skip_ws();
        self.bytes.get(self.pos).copied()
    }

    fn expect(&mut self, ch: u8) {
        self.skip_ws();
        assert!(
            self.pos < self.bytes.len() && self.bytes[self.pos] == ch,
            "JSON parse error: expected '{}' at {}",
            ch as char,
            self.pos
        );
        self.pos += 1;
    }

    fn parse_val(&mut self) -> JsonVal {
        match self.peek().expect("unexpected EOF") {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => JsonVal::Str(self.parse_str()),
            b't' => {
                self.pos += 4;
                JsonVal::Bool(true)
            }
            b'f' => {
                self.pos += 5;
                JsonVal::Bool(false)
            }
            b'n' => {
                self.pos += 4;
                JsonVal::Null
            }
            _ => self.parse_num(),
        }
    }

    fn parse_str(&mut self) -> String {
        self.expect(b'"');
        let mut out = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            self.pos += 1;
            if b == b'"' {
                return out;
            }
            if b == b'\\' {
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
        panic!("unterminated JSON string");
    }

    fn parse_num(&mut self) -> JsonVal {
        self.skip_ws();
        let start = self.pos;
        let mut is_float = false;
        if self.pos < self.bytes.len() && self.bytes[self.pos] == b'-' {
            is_float = true;
            self.pos += 1;
        }
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b.is_ascii_digit() {
                self.pos += 1;
            } else if b == b'.' || b == b'e' || b == b'E' || b == b'+' || b == b'-' {
                is_float = true;
                self.pos += 1;
            } else {
                break;
            }
        }
        let tok = std::str::from_utf8(&self.bytes[start..self.pos]).expect("utf8 num");
        if !is_float {
            if let Ok(v) = tok.parse::<u64>() {
                return JsonVal::Int(v);
            }
        }
        JsonVal::Num(tok.parse::<f64>().expect("f64 num"))
    }

    fn parse_arr(&mut self) -> JsonVal {
        self.expect(b'[');
        let mut arr = Vec::new();
        if self.peek() == Some(b']') {
            self.pos += 1;
            return JsonVal::Arr(arr);
        }
        loop {
            arr.push(self.parse_val());
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b']') => {
                    self.pos += 1;
                    return JsonVal::Arr(arr);
                }
                _ => panic!("expected ',' or ']' in JSON array"),
            }
        }
    }

    fn parse_obj(&mut self) -> JsonVal {
        self.expect(b'{');
        let mut map = BTreeMap::new();
        if self.peek() == Some(b'}') {
            self.pos += 1;
            return JsonVal::Obj(map);
        }
        loop {
            let k = self.parse_str();
            self.expect(b':');
            let v = self.parse_val();
            map.insert(k, v);
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b'}') => {
                    self.pos += 1;
                    return JsonVal::Obj(map);
                }
                _ => panic!("expected ',' or '}}' in JSON object"),
            }
        }
    }
}

pub fn parse_json(s: &str) -> JsonVal {
    let mut p = JsonParser::new(s);
    p.parse_val()
}

// ============================================================================
// Seed Manifest Struct
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedManifest {
    pub study_id: String,
    pub master_seed: u64,
    pub s_p1_1a_primes: u64,
    pub s_p1_1a_nulls: u64,
    pub s_p1_1b_primes: u64,
    pub s_p1_1b_quad: u64,
    pub s_p1_1b_nulls: u64,
    pub s_p1_1c_primes: u64,
    pub s_p1_1c_nulls: u64,
    pub s_p2_curves: u64,
    pub s_p2_ap: u64,
    pub s_p2_nulls: u64,
    pub s_p3_curves: u64,
    pub s_p3_ap: u64,
    pub s_p3_nulls: u64,
    pub p1_1a_bits: Vec<u32>,
    pub p1_1b_bits: Vec<u32>,
    pub p1_1c_bits: Vec<u32>,
    pub ctrl1a_interval_frac: f64,
    pub ctrl1a_null_draws: usize,
    pub ctrl1b_interval_frac: f64,
    pub ctrl1b_null_draws: usize,
    pub ctrl1c_base_sqrt_factor: f64,
    pub ctrl1c_null_draws: usize,
    pub p2_curve_bits: Vec<u32>,
    pub p2_null_draws: usize,
    pub p2_min_sub_ratio: f64,
    pub p2_max_sub_ratio: f64,
    pub p3_curve_bits: Vec<u32>,
    pub p3_base_sqrt_factor: f64,
    pub p3_min_sub_ratio: f64,
    pub p3_max_sub_ratio: f64,
    pub p3_null_draws: usize,
}

impl SeedManifest {
    pub fn from_json_str(s: &str) -> Self {
        let root = parse_json(s);
        let streams = root.get("streams");
        let p1 = root.get("panel1_params");
        let p2 = root.get("panel2_params");
        let p3 = root.get("panel3_params");
        Self {
            study_id: root.get("study_id").as_str().to_string(),
            master_seed: root.get("master_seed").as_u64(),
            s_p1_1a_primes: streams.get("panel1_ctrl1a_primes").as_u64(),
            s_p1_1a_nulls: streams.get("panel1_ctrl1a_nulls").as_u64(),
            s_p1_1b_primes: streams.get("panel1_ctrl1b_primes").as_u64(),
            s_p1_1b_quad: streams.get("panel1_ctrl1b_quad_params").as_u64(),
            s_p1_1b_nulls: streams.get("panel1_ctrl1b_nulls").as_u64(),
            s_p1_1c_primes: streams.get("panel1_ctrl1c_primes").as_u64(),
            s_p1_1c_nulls: streams.get("panel1_ctrl1c_nulls").as_u64(),
            s_p2_curves: streams.get("panel2_curve_gen").as_u64(),
            s_p2_ap: streams.get("panel2_ap_params").as_u64(),
            s_p2_nulls: streams.get("panel2_null_perms").as_u64(),
            s_p3_curves: streams.get("panel3_curve_gen").as_u64(),
            s_p3_ap: streams.get("panel3_ap_params").as_u64(),
            s_p3_nulls: streams.get("panel3_null_subsets").as_u64(),
            p1_1a_bits: root.get("panel1_ctrl1a_bits").as_u32_vec(),
            p1_1b_bits: root.get("panel1_ctrl1b_bits").as_u32_vec(),
            p1_1c_bits: root.get("panel1_ctrl1c_bits").as_u32_vec(),
            ctrl1a_interval_frac: p1.get("ctrl1a_interval_frac").as_f64(),
            ctrl1a_null_draws: p1.get("ctrl1a_null_draws").as_usize(),
            ctrl1b_interval_frac: p1.get("ctrl1b_interval_frac").as_f64(),
            ctrl1b_null_draws: p1.get("ctrl1b_null_draws").as_usize(),
            ctrl1c_base_sqrt_factor: p1.get("ctrl1c_base_sqrt_factor").as_f64(),
            ctrl1c_null_draws: p1.get("ctrl1c_null_draws").as_usize(),
            p2_curve_bits: root.get("panel2_curve_bits").as_u32_vec(),
            p2_null_draws: p2.get("null_draws").as_usize(),
            p2_min_sub_ratio: p2.get("min_subgroup_sqrt_ratio").as_f64(),
            p2_max_sub_ratio: p2.get("max_subgroup_sqrt_ratio").as_f64(),
            p3_curve_bits: root.get("panel3_curve_bits").as_u32_vec(),
            p3_base_sqrt_factor: p3.get("base_sqrt_factor").as_f64(),
            p3_min_sub_ratio: p3.get("min_subgroup_sqrt_ratio").as_f64(),
            p3_max_sub_ratio: p3.get("max_subgroup_sqrt_ratio").as_f64(),
            p3_null_draws: p3.get("null_draws").as_usize(),
        }
    }
}

// ============================================================================
// Number Theory & Modular Arithmetic
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    (s % m as u128) as u64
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

pub fn prime_factors_distinct(mut n: u64) -> Vec<u64> {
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

pub fn all_divisors(n: u64) -> Vec<u64> {
    let mut divs = Vec::new();
    let mut d = 1u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            divs.push(d);
            if d * d != n {
                divs.push(n / d);
            }
        }
        d += 1;
    }
    divs.sort_unstable();
    divs
}

pub fn primitive_root_mod_p(p: u64) -> u64 {
    let phi = p - 1;
    let pfs = prime_factors_distinct(phi);
    for g in 2..p {
        if pfs.iter().all(|&q| mod_pow(g, phi / q, p) != 1) {
            return g;
        }
    }
    panic!("no primitive root for prime {p}");
}

pub fn legendre_symbol(a: u64, p: u64) -> i64 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    if mod_pow(r, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let n = a % p;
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

pub fn sample_prime_bits(bits: u32, rng: &mut SplitMix64, used: &mut HashSet<u64>) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    loop {
        let cand = (lo + rng.gen_range_u64(span)) | 1;
        if cand >= lo && cand <= hi && is_prime_u64(cand) && !used.contains(&cand) {
            used.insert(cand);
            return cand;
        }
    }
}

pub fn find_subgroup_order_in_band(p: u64, min_ratio: f64, max_ratio: f64) -> Option<u64> {
    let sq = (p as f64).sqrt();
    let target = 0.5 * sq;
    let lo = (min_ratio * sq).ceil().max(6.0) as u64;
    let hi = (max_ratio * sq).floor().min((p - 1) as f64 / 2.0) as u64;
    let mut best: Option<(f64, u64)> = None;
    for d in all_divisors(p - 1) {
        if d >= lo && d <= hi && d < p - 1 {
            let dist = ((d as f64) - target).abs();
            if best.is_none_or(|(bd, _)| dist < bd) {
                best = Some((dist, d));
            }
        }
    }
    best.map(|(_, d)| d)
}

pub fn multiplicative_subgroup(p: u64, order_d: u64) -> Vec<u64> {
    assert!((p - 1).is_multiple_of(order_d));
    let g = primitive_root_mod_p(p);
    let gen = mod_pow(g, (p - 1) / order_d, p);
    let mut h = Vec::with_capacity(order_d as usize);
    let mut cur = 1u64;
    for _ in 0..order_d {
        h.push(cur);
        cur = mod_mul(cur, gen, p);
    }
    assert_eq!(cur, 1);
    h.sort_unstable();
    h.dedup();
    assert_eq!(h.len(), order_d as usize);
    h
}

// ============================================================================
// Short-Weierstrass Elliptic Curve E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: Point,
    pub subgroup_order: u64,
}

impl Curve {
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
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("nonzero 2y"), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("nonzero dx"), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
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

    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut n = 1i64; // point at infinity
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            n += 1 + legendre_symbol(rhs, p);
        }
        n as u64
    }

    pub fn find_generator(p: u64, a: u64, b: u64, order: u64, rng: &mut SplitMix64) -> Point {
        let tmp = Curve {
            p,
            a,
            b,
            order,
            generator: Point::Inf,
            subgroup_order: 1,
        };
        loop {
            let x = rng.gen_range_u64(p);
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            if let Some(y) = mod_sqrt(rhs, p) {
                let pt = Point::Aff(x, y);
                if pt != Point::Inf && tmp.scalar_mul(order, pt) == Point::Inf {
                    return pt;
                }
            }
        }
    }

    pub fn build_dlog_tables(&self) -> DlogTables {
        let n = self.order as usize;
        let mut x_by_k = vec![0u64; n];
        let mut pts = vec![Point::Inf; n];
        let mut ks_by_x: Vec<[u32; 2]> = vec![[0, 0]; self.p as usize];
        let mut count_by_x: Vec<u8> = vec![0; self.p as usize];

        let mut cur = Point::Inf;
        for k in 0..n {
            pts[k] = cur;
            if let Point::Aff(x, _y) = cur {
                x_by_k[k] = x;
                let xi = x as usize;
                let c = count_by_x[xi] as usize;
                assert!(c < 2, "more than 2 points with same x");
                ks_by_x[xi][c] = k as u32;
                count_by_x[xi] += 1;
            }
            cur = self.add(cur, self.generator);
        }
        assert_eq!(cur, Point::Inf, "[N]P must equal O");
        for k in 1..n {
            assert_eq!(x_by_k[k], x_by_k[n - k], "negation symmetry violated");
        }
        DlogTables {
            x_by_k,
            pts,
            ks_by_x,
            count_by_x,
        }
    }
}

pub struct DlogTables {
    pub x_by_k: Vec<u64>,
    pub pts: Vec<Point>,
    pub ks_by_x: Vec<[u32; 2]>,
    pub count_by_x: Vec<u8>,
}

pub fn sample_prime_order_curve(
    bits: u32,
    min_sub_ratio: f64,
    max_sub_ratio: f64,
    rng: &mut SplitMix64,
    used_primes: &mut HashSet<u64>,
) -> Curve {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    loop {
        let p = (lo + rng.gen_range_u64(span)) | 1;
        if p < lo || p > hi || p < 11 || !is_prime_u64(p) || used_primes.contains(&p) {
            continue;
        }
        let Some(sub_d) = find_subgroup_order_in_band(p, min_sub_ratio, max_sub_ratio) else {
            continue;
        };
        for _ in 0..80 {
            let a = 1 + rng.gen_range_u64(p - 1);
            let b = 1 + rng.gen_range_u64(p - 1);
            // Non-singular and j != 0, 1728 (guaranteed by a != 0, b != 0, disc != 0)
            let a3 = mod_mul(a, mod_mul(a, a, p), p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let order = Curve::count_points_exact(p, a, b);
            // Require strictly prime order, ordinary (order != p), and same bit range or prime
            if order != p && is_prime_u64(order) && order >= 11 {
                let g = Curve::find_generator(p, a, b, order, rng);
                used_primes.insert(p);
                return Curve {
                    p,
                    a,
                    b,
                    order,
                    generator: g,
                    subgroup_order: sub_d,
                };
            }
        }
    }
}

// ============================================================================
// Exact Complex Arithmetic, Radix-2 FFT & Bluestein Chirp-Z DFT + Gowers U2/U3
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
    pub fn cadd(self, o: Self) -> Self {
        Self {
            re: self.re + o.re,
            im: self.im + o.im,
        }
    }

    #[inline]
    pub fn csub(self, o: Self) -> Self {
        Self {
            re: self.re - o.re,
            im: self.im - o.im,
        }
    }

    #[inline]
    pub fn cmul(self, o: Self) -> Self {
        Self {
            re: self.re * o.re - self.im * o.im,
            im: self.re * o.im + self.im * o.re,
        }
    }

    #[inline]
    pub fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }

    #[inline]
    pub fn norm_sq(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
}

pub struct BluesteinPlan {
    pub n: usize,
    pub m: usize,
    pub bit_rev: Vec<usize>,
    pub twiddles_fwd: Vec<Vec<Complex>>,
    pub twiddles_inv: Vec<Vec<Complex>>,
    pub chirp: Vec<Complex>,
    pub fft_b: Vec<Complex>,
}

impl BluesteinPlan {
    pub fn new(n: usize) -> Self {
        assert!(n >= 2);
        let m = (2 * n - 1).next_power_of_two();
        let log_m = m.trailing_zeros() as usize;

        let mut bit_rev = vec![0usize; m];
        for (i, slot) in bit_rev.iter_mut().enumerate() {
            let mut rev = 0usize;
            let mut x = i;
            for _ in 0..log_m {
                rev = (rev << 1) | (x & 1);
                x >>= 1;
            }
            *slot = rev;
        }

        let mut twiddles_fwd = Vec::with_capacity(log_m);
        let mut twiddles_inv = Vec::with_capacity(log_m);
        let mut len = 2usize;
        while len <= m {
            let half = len / 2;
            let mut wf = Vec::with_capacity(half);
            let mut wi = Vec::with_capacity(half);
            for j in 0..half {
                let ang = -2.0 * PI * (j as f64) / (len as f64);
                let (s, c) = ang.sin_cos();
                wf.push(Complex::new(c, s));
                wi.push(Complex::new(c, -s));
            }
            twiddles_fwd.push(wf);
            twiddles_inv.push(wi);
            len <<= 1;
        }

        let two_n = 2 * (n as u64);
        let mut chirp = Vec::with_capacity(n);
        for k in 0..n {
            let k2_mod = ((k as u64) * (k as u64)) % two_n;
            let ang = -PI * (k2_mod as f64) / (n as f64);
            let (s, c) = ang.sin_cos();
            chirp.push(Complex::new(c, s));
        }

        let mut b = vec![Complex::default(); m];
        b[0] = chirp[0].conj();
        for k in 1..n {
            let w = chirp[k].conj();
            b[k] = w;
            b[m - k] = w;
        }

        let mut plan = Self {
            n,
            m,
            bit_rev,
            twiddles_fwd,
            twiddles_inv,
            chirp,
            fft_b: Vec::new(),
        };
        plan.fft_in_place(&mut b, false);
        plan.fft_b = b;
        plan
    }

    #[inline]
    fn fft_in_place(&self, a: &mut [Complex], inverse: bool) {
        let m = self.m;
        for i in 0..m {
            let j = self.bit_rev[i];
            if i < j {
                a.swap(i, j);
            }
        }
        let twiddles = if inverse {
            &self.twiddles_inv
        } else {
            &self.twiddles_fwd
        };
        let mut len = 2usize;
        for stage_tw in twiddles {
            let half = len / 2;
            let mut i = 0usize;
            while i < m {
                for j in 0..half {
                    let u = a[i + j];
                    let v = a[i + j + half].cmul(stage_tw[j]);
                    a[i + j] = u.cadd(v);
                    a[i + j + half] = u.csub(v);
                }
                i += len;
            }
            len <<= 1;
        }
        if inverse {
            let inv_m = 1.0 / (m as f64);
            for x in a.iter_mut() {
                x.re *= inv_m;
                x.im *= inv_m;
            }
        }
    }

    pub fn dft_normalized(&self, f: &[f64], buf: &mut [Complex]) -> Vec<Complex> {
        self.dft_into_buf(f, buf);
        let inv_n = 1.0 / (self.n as f64);
        let mut out = Vec::with_capacity(self.n);
        for (xi, &z) in buf.iter().enumerate().take(self.n) {
            let c = z.cmul(self.chirp[xi]);
            out.push(Complex::new(c.re * inv_n, c.im * inv_n));
        }
        out
    }

    #[inline]
    fn dft_into_buf(&self, f: &[f64], buf: &mut [Complex]) {
        debug_assert_eq!(f.len(), self.n);
        debug_assert_eq!(buf.len(), self.m);
        for k in 0..self.n {
            let ch = self.chirp[k];
            let fk = f[k];
            buf[k] = Complex::new(fk * ch.re, fk * ch.im);
        }
        for slot in &mut buf[self.n..self.m] {
            *slot = Complex::default();
        }
        self.fft_in_place(buf, false);
        for (z, &fb) in buf.iter_mut().zip(self.fft_b.iter()) {
            *z = z.cmul(fb);
        }
        self.fft_in_place(buf, true);
    }

    /// Exact ||f||_{U^2}^4 = sum_{xi=0}^{N-1} |f_hat(xi)|^4.
    /// Note |buf[xi] * chirp[xi]| == |buf[xi]| since |chirp[xi]| == 1!
    #[inline]
    pub fn u2_fourth(&self, f: &[f64], buf: &mut [Complex]) -> f64 {
        self.dft_into_buf(f, buf);
        let mut acc = 0.0f64;
        for z in &buf[..self.n] {
            let n2 = z.norm_sq();
            acc += n2 * n2;
        }
        let inv_n = 1.0 / (self.n as f64);
        let inv_n4 = inv_n * inv_n * inv_n * inv_n;
        acc * inv_n4
    }

    /// Exact ||f||_{U^3}^8 = (1/N) sum_{h=0}^{N-1} ||Delta_h f||_{U^2}^4
    /// Uses exact symmetry ||Delta_{N-h} f||_{U^2}^4 == ||Delta_h f||_{U^2}^4 for real f.
    pub fn u3_eighth(&self, f: &[f64], buf: &mut [Complex], df: &mut [f64]) -> f64 {
        let n = self.n;
        // h = 0
        for x in 0..n {
            df[x] = f[x] * f[x];
        }
        let mut total = self.u2_fourth(df, buf);

        let half = (n - 1) / 2;
        for h in 1..=half {
            let split = n - h;
            for x in 0..split {
                df[x] = f[x] * f[x + h];
            }
            for x in split..n {
                df[x] = f[x] * f[x - split];
            }
            total += 2.0 * self.u2_fourth(df, buf);
        }
        if n.is_multiple_of(2) {
            let h = n / 2;
            for x in 0..h {
                df[x] = f[x] * f[x + h];
            }
            for x in h..n {
                df[x] = f[x] * f[x - h];
            }
            total += self.u2_fourth(df, buf);
        }
        total / (n as f64)
    }

    pub fn u2_and_u3(&self, f: &[f64], buf: &mut [Complex], df: &mut [f64]) -> (f64, f64, f64, f64) {
        let u2_4 = self.u2_fourth(f, buf);
        let u3_8 = self.u3_eighth(f, buf, df);
        (u2_4.powf(0.25), u3_8.powf(0.125), u2_4, u3_8)
    }
}

pub fn dft_naive(f: &[f64]) -> Vec<Complex> {
    let n = f.len();
    let inv_n = 1.0 / (n as f64);
    let mut out = vec![Complex::default(); n];
    for (xi, slot) in out.iter_mut().enumerate() {
        let mut re = 0.0;
        let mut im = 0.0;
        for (k, &fk) in f.iter().enumerate() {
            let ang = -2.0 * PI * (((k * xi) % n) as f64) / (n as f64);
            let (s, c) = ang.sin_cos();
            re += fk * c;
            im += fk * s;
        }
        *slot = Complex::new(re * inv_n, im * inv_n);
    }
    out
}

pub fn u3_eighth_cube_direct(f: &[f64]) -> f64 {
    let n = f.len();
    let mut acc = 0.0f64;
    for x in 0..n {
        for h1 in 0..n {
            let x1 = (x + h1) % n;
            for h2 in 0..n {
                let x2 = (x + h2) % n;
                let x12 = (x1 + h2) % n;
                let p1 = f[x] * f[x1] * f[x2] * f[x12];
                for h3 in 0..n {
                    let x3 = (x + h3) % n;
                    let x13 = (x1 + h3) % n;
                    let x23 = (x2 + h3) % n;
                    let x123 = (x12 + h3) % n;
                    acc += p1 * f[x3] * f[x13] * f[x23] * f[x123];
                }
            }
        }
    }
    let nf = n as f64;
    acc / (nf * nf * nf * nf)
}

// ============================================================================
// Exact Sumset, Doubling & Additive Energy Helpers
// ============================================================================

/// Returns (|B + B| in Z/N Z, E_+(B) = sum_s r_{B+B}(s)^2)
pub fn sumset_and_energy_mod_n(elems: &[usize], n: usize) -> (usize, u64) {
    let mut counts = vec![0u32; n];
    for &a in elems {
        for &b in elems {
            let s = a + b;
            let idx = if s >= n { s - n } else { s };
            counts[idx] += 1;
        }
    }
    let mut sumset_sz = 0usize;
    let mut energy = 0u64;
    for &c in &counts {
        if c > 0 {
            sumset_sz += 1;
            let cu = c as u64;
            energy += cu * cu;
        }
    }
    (sumset_sz, energy)
}

pub fn fp_additive_doubling(xs: &[u64], p: u64) -> (usize, f64) {
    let mut seen = vec![false; p as usize];
    let mut count = 0usize;
    for &a in xs {
        for &b in xs {
            let s = mod_add(a, b, p) as usize;
            if !seen[s] {
                seen[s] = true;
                count += 1;
            }
        }
    }
    (count, (count as f64) / (xs.len().max(1) as f64))
}

pub fn fp_multiplicative_product_size(xs: &[u64], p: u64) -> (usize, f64) {
    let mut seen = vec![false; p as usize];
    let mut count = 0usize;
    for &a in xs {
        for &b in xs {
            let prod = mod_mul(a, b, p) as usize;
            if !seen[prod] {
                seen[prod] = true;
                count += 1;
            }
        }
    }
    (count, (count as f64) / (xs.len().max(1) as f64))
}

pub fn birthday_neg_sym_expectation(m: usize, n: u64) -> f64 {
    let nf = n as f64;
    let pairs = (m as f64) * (m as f64) / 4.0;
    let base = 1.0 - 2.0 / (nf - 1.0);
    1.0 + (nf - 1.0) * (1.0 - base.powf(pairs))
}

pub fn trivial_neg_sym_energy(m: usize) -> u64 {
    let mu = m as u64;
    3 * mu * mu - 3 * mu
}

// ============================================================================
// Statistics Helpers
// ============================================================================

pub fn mean_std(vals: &[f64]) -> (f64, f64) {
    let n = vals.len() as f64;
    let mean = vals.iter().sum::<f64>() / n;
    if vals.len() <= 1 {
        return (mean, 0.0);
    }
    let var = vals.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0);
    (mean, var.sqrt())
}

pub fn z_score(obs: f64, null_vals: &[f64]) -> (f64, f64, f64) {
    let (mu, sd) = mean_std(null_vals);
    let z = if sd > 1e-18 { (obs - mu) / sd } else { 0.0 };
    (mu, sd, z)
}

pub fn stouffer_z(zs: &[f64]) -> f64 {
    if zs.is_empty() {
        return 0.0;
    }
    zs.iter().sum::<f64>() / (zs.len() as f64).sqrt()
}

pub fn centered_indicator(elems: &[usize], n: usize) -> Vec<f64> {
    let delta = (elems.len() as f64) / (n as f64);
    let mut f = vec![-delta; n];
    for &k in elems {
        f[k] = 1.0 - delta;
    }
    f
}

/// Negation-symmetric permutation of a function f on Z/NZ (keeps k=0 fixed, permutes pairs {k, N-k}).
pub fn permute_neg_sym(f: &[f64], rng: &mut SplitMix64, out: &mut [f64]) {
    let n = f.len();
    let half = (n - 1) / 2;
    let mut perm: Vec<usize> = (1..=half).collect();
    rng.shuffle(&mut perm);
    out[0] = f[0];
    for (idx, &src) in perm.iter().enumerate() {
        let dst = idx + 1;
        let v = f[src];
        out[dst] = v;
        out[n - dst] = v;
    }
}

/// Negation-symmetric subset of exact even size m in Z/N Z \ {0}.
pub fn sample_neg_sym_subset(n: usize, m: usize, rng: &mut SplitMix64) -> Vec<usize> {
    assert!(m.is_multiple_of(2));
    let half_n = (n - 1) / 2;
    let half_m = m / 2;
    let chosen = rng.sample_distinct_indices(half_n, half_m);
    let mut out = Vec::with_capacity(m);
    for c in chosen {
        let k = c + 1;
        out.push(k);
        out.push(n - k);
    }
    out
}

// ============================================================================
// Result Structures
// ============================================================================

#[derive(Clone, Debug)]
pub struct Ctrl1ARow {
    pub bits: u32,
    pub n: u64,
    pub l: usize,
    pub doubling: f64,
    pub expected_doubling: f64,
    pub energy_norm: f64,
    pub expected_energy_norm: f64,
    pub u2: f64,
    pub u2_null_mean: f64,
    pub u2_ratio: f64,
    pub z_u2: f64,
    pub u3: f64,
    pub u3_null_mean: f64,
    pub u3_ratio: f64,
    pub u3_8_ratio: f64,
    pub z_u3: f64,
}

#[derive(Clone, Debug)]
pub struct Ctrl1BRow {
    pub bits: u32,
    pub n: u64,
    pub a: u64,
    pub b: u64,
    pub l: usize,
    pub set_size: usize,
    pub u2: f64,
    pub u2_null_mean: f64,
    pub u2_ratio: f64,
    pub z_u2: f64,
    pub u3: f64,
    pub u3_null_mean: f64,
    pub u3_ratio: f64,
    pub u3_8_ratio: f64,
    pub z_u3: f64,
}

#[derive(Clone, Debug)]
pub struct Ctrl1CRow {
    pub bits: u32,
    pub p: u64,
    pub l: usize,
    pub prime_base_size: usize,
    pub add_doubling_b: f64,
    pub add_doubling_rand_mean: f64,
    pub mul_table_b: usize,
    pub mul_table_rand_mean: f64,
    pub mul_table_compression: f64,
    pub smooth_count: usize,
    pub smooth_rate: f64,
    pub rand_m2_density: f64,
    pub smooth_over_rand_m2: f64,
}

#[derive(Clone, Debug)]
pub struct SignalGowersMetrics {
    pub support_size: usize,
    pub u2: f64,
    pub u2_null_mean: f64,
    pub u2_ratio: f64,
    pub z_u2: f64,
    pub u3: f64,
    pub u3_null_mean: f64,
    pub u3_ratio: f64,
    pub u3_8_ratio: f64,
    pub z_u3: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub subgroup_order: u64,
    pub s_int: SignalGowersMetrics,
    pub s_ap: SignalGowersMetrics,
    pub s_mul: SignalGowersMetrics,
    pub cont_x: SignalGowersMetrics,
}

#[derive(Clone, Debug)]
pub struct BaseDoublingMetrics {
    pub set_size_fp: usize,
    pub b_size: usize,
    pub fp_add_doubling_set: f64,
    pub fp_add_doubling_x: f64,
    pub fp_mul_doubling_set: f64,
    pub ell_sumset_size: usize,
    pub e_birthday: f64,
    pub sumset_over_birthday: f64,
    pub sumset_null_mean: f64,
    pub z_sumset: f64,
    pub ell_energy: u64,
    pub e_trivial: u64,
    pub energy_null_mean: f64,
    pub collision_excess_ratio: f64,
    pub z_energy: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Row {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub subgroup_order: u64,
    pub affine_spot_checks_passed: usize,
    pub s_int: BaseDoublingMetrics,
    pub s_ap: BaseDoublingMetrics,
    pub s_mul: BaseDoublingMetrics,
}

#[derive(Clone, Debug)]
pub struct StudyResults {
    pub study_id: String,
    pub ctrl1a_rows: Vec<Ctrl1ARow>,
    pub ctrl1b_rows: Vec<Ctrl1BRow>,
    pub ctrl1c_rows: Vec<Ctrl1CRow>,
    pub panel2_rows: Vec<Panel2Row>,
    pub panel3_rows: Vec<Panel3Row>,
    pub wall_s: f64,
}

// ============================================================================
// Panel 1 Implementation
// ============================================================================

fn run_ctrl1a(manifest: &SeedManifest) -> Vec<Ctrl1ARow> {
    let mut rng_p = SplitMix64::new(manifest.s_p1_1a_primes);
    let mut used = HashSet::new();
    let primes: Vec<(u32, u64)> = manifest
        .p1_1a_bits
        .iter()
        .map(|&b| (b, sample_prime_bits(b, &mut rng_p, &mut used)))
        .collect();

    let n_threads = thread::available_parallelism()
        .map(|v| v.get())
        .unwrap_or(4)
        .min(8)
        .min(primes.len().max(1));

    let mut indexed: Vec<(usize, Ctrl1ARow)> = Vec::new();
    thread::scope(|sc| {
        let mut handles = Vec::new();
        for tid in 0..n_threads {
            let primes_ref = &primes;
            handles.push(sc.spawn(move || {
                let mut local = Vec::new();
                let mut idx = tid;
                while idx < primes_ref.len() {
                    let (bits, n_u64) = primes_ref[idx];
                    let n = n_u64 as usize;
                    let l = ((n as f64) * manifest.ctrl1a_interval_frac).floor() as usize;
                    let elems: Vec<usize> = (0..l).collect();
                    let (sumset_sz, energy) = sumset_and_energy_mod_n(&elems, n);
                    let doubling = (sumset_sz as f64) / (l as f64);
                    let expected_doubling = ((2 * l - 1) as f64) / (l as f64);
                    let lf = l as f64;
                    let energy_norm = (energy as f64) / (lf * lf * lf);
                    let expected_energy_norm = (2.0 * lf * lf * lf + lf) / (3.0 * lf * lf * lf);

                    let plan = BluesteinPlan::new(n);
                    let mut buf = vec![Complex::default(); plan.m];
                    let mut df = vec![0.0f64; n];
                    let f = centered_indicator(&elems, n);
                    let (u2, u3, _u2_4, u3_8) = plan.u2_and_u3(&f, &mut buf, &mut df);

                    let mut rng_null = SplitMix64::new(
                        manifest
                            .s_p1_1a_nulls
                            .wrapping_add((idx as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)),
                    );
                    let mut nu2 = Vec::with_capacity(manifest.ctrl1a_null_draws);
                    let mut nu3 = Vec::with_capacity(manifest.ctrl1a_null_draws);
                    let mut nu3_8 = Vec::with_capacity(manifest.ctrl1a_null_draws);
                    for _ in 0..manifest.ctrl1a_null_draws {
                        let r_elems = rng_null.sample_distinct_indices(n, l);
                        let rf = centered_indicator(&r_elems, n);
                        let (a2, a3, _, a3_8) = plan.u2_and_u3(&rf, &mut buf, &mut df);
                        nu2.push(a2);
                        nu3.push(a3);
                        nu3_8.push(a3_8);
                    }
                    let (u2_null_mean, _, z_u2) = z_score(u2, &nu2);
                    let (u3_null_mean, _, z_u3) = z_score(u3, &nu3);
                    let (u3_8_null_mean, _) = mean_std(&nu3_8);

                    local.push((
                        idx,
                        Ctrl1ARow {
                            bits,
                            n: n_u64,
                            l,
                            doubling,
                            expected_doubling,
                            energy_norm,
                            expected_energy_norm,
                            u2,
                            u2_null_mean,
                            u2_ratio: u2 / u2_null_mean,
                            z_u2,
                            u3,
                            u3_null_mean,
                            u3_ratio: u3 / u3_null_mean,
                            u3_8_ratio: u3_8 / u3_8_null_mean,
                            z_u3,
                        },
                    ));
                    idx += n_threads;
                }
                local
            }));
        }
        for h in handles {
            indexed.extend(h.join().expect("ctrl1a worker"));
        }
    });
    indexed.sort_by_key(|(i, _)| *i);
    indexed.into_iter().map(|(_, r)| r).collect()
}

fn run_ctrl1b(manifest: &SeedManifest) -> Vec<Ctrl1BRow> {
    let mut rng_p = SplitMix64::new(manifest.s_p1_1b_primes);
    let mut rng_q = SplitMix64::new(manifest.s_p1_1b_quad);
    let mut used = HashSet::new();
    let specs: Vec<(u32, u64, u64, u64)> = manifest
        .p1_1b_bits
        .iter()
        .map(|&bits| {
            let n = sample_prime_bits(bits, &mut rng_p, &mut used);
            let a = 1 + rng_q.gen_range_u64(n - 1);
            let b = 1 + rng_q.gen_range_u64(n - 1);
            (bits, n, a, b)
        })
        .collect();

    let n_threads = thread::available_parallelism()
        .map(|v| v.get())
        .unwrap_or(4)
        .min(16)
        .min(specs.len().max(1));

    let mut indexed: Vec<(usize, Ctrl1BRow)> = Vec::new();
    thread::scope(|sc| {
        let mut handles = Vec::new();
        for tid in 0..n_threads {
            let specs_ref = &specs;
            handles.push(sc.spawn(move || {
                let mut local = Vec::new();
                let mut idx = tid;
                while idx < specs_ref.len() {
                    let (bits, n_u64, a, b) = specs_ref[idx];
                    let n = n_u64 as usize;
                    let l = ((n as f64) * manifest.ctrl1b_interval_frac).floor() as usize;
                    let mut elems = Vec::new();
                    for k in 0..n_u64 {
                        let qv = mod_add(mod_mul(a, mod_mul(k, k, n_u64), n_u64), mod_mul(b, k, n_u64), n_u64);
                        if (qv as usize) < l {
                            elems.push(k as usize);
                        }
                    }
                    let m = elems.len();
                    let plan = BluesteinPlan::new(n);
                    let mut buf = vec![Complex::default(); plan.m];
                    let mut df = vec![0.0f64; n];
                    let f = centered_indicator(&elems, n);
                    let (u2, u3, _, u3_8) = plan.u2_and_u3(&f, &mut buf, &mut df);

                    let mut rng_null = SplitMix64::new(
                        manifest
                            .s_p1_1b_nulls
                            .wrapping_add((idx as u64 + 1).wrapping_mul(0xbf58_476d_1ce4_e5b9)),
                    );
                    let mut nu2 = Vec::with_capacity(manifest.ctrl1b_null_draws);
                    let mut nu3 = Vec::with_capacity(manifest.ctrl1b_null_draws);
                    let mut nu3_8 = Vec::with_capacity(manifest.ctrl1b_null_draws);
                    for _ in 0..manifest.ctrl1b_null_draws {
                        let r_elems = rng_null.sample_distinct_indices(n, m);
                        let rf = centered_indicator(&r_elems, n);
                        let (a2, a3, _, a3_8) = plan.u2_and_u3(&rf, &mut buf, &mut df);
                        nu2.push(a2);
                        nu3.push(a3);
                        nu3_8.push(a3_8);
                    }
                    let (u2_null_mean, _, z_u2) = z_score(u2, &nu2);
                    let (u3_null_mean, _, z_u3) = z_score(u3, &nu3);
                    let (u3_8_null_mean, _) = mean_std(&nu3_8);

                    local.push((
                        idx,
                        Ctrl1BRow {
                            bits,
                            n: n_u64,
                            a,
                            b,
                            l,
                            set_size: m,
                            u2,
                            u2_null_mean,
                            u2_ratio: u2 / u2_null_mean,
                            z_u2,
                            u3,
                            u3_null_mean,
                            u3_ratio: u3 / u3_null_mean,
                            u3_8_ratio: u3_8 / u3_8_null_mean,
                            z_u3,
                        },
                    ));
                    idx += n_threads;
                }
                local
            }));
        }
        for h in handles {
            indexed.extend(h.join().expect("ctrl1b worker"));
        }
    });
    indexed.sort_by_key(|(i, _)| *i);
    indexed.into_iter().map(|(_, r)| r).collect()
}

fn is_smooth_over(mut x: u64, primes: &[u64]) -> bool {
    for &q in primes {
        while x.is_multiple_of(q) {
            x /= q;
        }
        if x == 1 {
            return true;
        }
    }
    x == 1
}

fn run_ctrl1c(manifest: &SeedManifest) -> Vec<Ctrl1CRow> {
    let mut rng_p = SplitMix64::new(manifest.s_p1_1c_primes);
    let mut rng_n = SplitMix64::new(manifest.s_p1_1c_nulls);
    let mut used = HashSet::new();
    let mut rows = Vec::with_capacity(manifest.p1_1c_bits.len());

    for &bits in &manifest.p1_1c_bits {
        let p = sample_prime_bits(bits, &mut rng_p, &mut used);
        let l = (manifest.ctrl1c_base_sqrt_factor * (p as f64).sqrt()).floor() as usize;
        let b_elems: Vec<u64> = (1..=l as u64).collect();
        let (_, add_doubling_b) = fp_additive_doubling(&b_elems, p);
        let (mul_table_b, _) = fp_multiplicative_product_size(&b_elems, p);

        let mut rand_add_k = Vec::with_capacity(manifest.ctrl1c_null_draws);
        let mut rand_mul_sz = Vec::with_capacity(manifest.ctrl1c_null_draws);
        for _ in 0..manifest.ctrl1c_null_draws {
            let idxs = rng_n.sample_distinct_indices((p - 1) as usize, l);
            let r_elems: Vec<u64> = idxs.into_iter().map(|v| (v as u64) + 1).collect();
            let (_, rk) = fp_additive_doubling(&r_elems, p);
            let (rm, _) = fp_multiplicative_product_size(&r_elems, p);
            rand_add_k.push(rk);
            rand_mul_sz.push(rm as f64);
        }
        let (add_doubling_rand_mean, _) = mean_std(&rand_add_k);
        let (mul_table_rand_mean, _) = mean_std(&rand_mul_sz);

        // Prime factor base P_L = {primes q <= L}
        let prime_base: Vec<u64> = (2..=l as u64).filter(|&q| is_prime_u64(q)).collect();
        let pb_sz = prime_base.len();
        let mut smooth_count = 0usize;
        for x in 1..p {
            if is_smooth_over(x, &prime_base) {
                smooth_count += 1;
            }
        }
        let smooth_rate = (smooth_count as f64) / ((p - 1) as f64);

        // Compare against random subsets of size |P_L| using m=2 multiplicative products in F_p^*
        let mut rand_m2_rates = Vec::with_capacity(manifest.ctrl1c_null_draws);
        for _ in 0..manifest.ctrl1c_null_draws {
            let idxs = rng_n.sample_distinct_indices((p - 1) as usize, pb_sz);
            let r_pb: Vec<u64> = idxs.into_iter().map(|v| (v as u64) + 1).collect();
            let (cov, _) = fp_multiplicative_product_size(&r_pb, p);
            rand_m2_rates.push((cov as f64) / ((p - 1) as f64));
        }
        let (rand_m2_density, _) = mean_std(&rand_m2_rates);

        rows.push(Ctrl1CRow {
            bits,
            p,
            l,
            prime_base_size: pb_sz,
            add_doubling_b,
            add_doubling_rand_mean,
            mul_table_b,
            mul_table_rand_mean,
            mul_table_compression: (mul_table_b as f64) / mul_table_rand_mean,
            smooth_count,
            smooth_rate,
            rand_m2_density,
            smooth_over_rand_m2: smooth_rate / rand_m2_density,
        });
    }
    rows
}

// ============================================================================
// Panel 2: Exact Gowers U^2 & U^3 on 24 Prime-Order E(F_p) Curves (8..11b)
// ============================================================================

struct GowersScratch {
    buf: Vec<Complex>,
    df: Vec<f64>,
    perm: Vec<f64>,
}

fn eval_signal_vs_neg_sym_null(
    plan: &BluesteinPlan,
    f: &[f64],
    support_size: usize,
    null_draws: usize,
    seed: u64,
    scratch: &mut GowersScratch,
) -> SignalGowersMetrics {
    let (u2, u3, _, u3_8) = plan.u2_and_u3(f, &mut scratch.buf, &mut scratch.df);
    let mut rng = SplitMix64::new(seed);
    let mut nu2 = Vec::with_capacity(null_draws);
    let mut nu3 = Vec::with_capacity(null_draws);
    let mut nu3_8 = Vec::with_capacity(null_draws);
    for _ in 0..null_draws {
        permute_neg_sym(f, &mut rng, &mut scratch.perm);
        let (a2, a3, _, a3_8) = plan.u2_and_u3(&scratch.perm, &mut scratch.buf, &mut scratch.df);
        nu2.push(a2);
        nu3.push(a3);
        nu3_8.push(a3_8);
    }
    let (u2_null_mean, _, z_u2) = z_score(u2, &nu2);
    let (u3_null_mean, _, z_u3) = z_score(u3, &nu3);
    let (u3_8_null_mean, _) = mean_std(&nu3_8);
    SignalGowersMetrics {
        support_size,
        u2,
        u2_null_mean,
        u2_ratio: u2 / u2_null_mean,
        z_u2,
        u3,
        u3_null_mean,
        u3_ratio: u3 / u3_null_mean,
        u3_8_ratio: u3_8 / u3_8_null_mean,
        z_u3,
    }
}

fn collect_curve_indices_from_x_set(tables: &DlogTables, xs: &[u64]) -> Vec<usize> {
    let mut ks = Vec::new();
    for &x in xs {
        let xi = x as usize;
        let c = tables.count_by_x[xi] as usize;
        for j in 0..c {
            ks.push(tables.ks_by_x[xi][j] as usize);
        }
    }
    ks.sort_unstable();
    ks.dedup();
    ks
}

fn run_panel2(manifest: &SeedManifest) -> Vec<Panel2Row> {
    let mut rng_c = SplitMix64::new(manifest.s_p2_curves);
    let mut rng_ap = SplitMix64::new(manifest.s_p2_ap);
    let mut used = HashSet::new();

    let curve_specs: Vec<(usize, u32, Curve, u64, u64)> = manifest
        .p2_curve_bits
        .iter()
        .enumerate()
        .map(|(idx, &bits)| {
            let curve = sample_prime_order_curve(
                bits,
                manifest.p2_min_sub_ratio,
                manifest.p2_max_sub_ratio,
                &mut rng_c,
                &mut used,
            );
            let x0 = rng_ap.gen_range_u64(curve.p);
            let delta = 2 + rng_ap.gen_range_u64(curve.p - 3);
            (idx, bits, curve, x0, delta)
        })
        .collect();

    let n_threads = thread::available_parallelism()
        .map(|v| v.get())
        .unwrap_or(4)
        .min(24)
        .min(curve_specs.len().max(1));

    let mut rows: Vec<Panel2Row> = Vec::with_capacity(curve_specs.len());
    thread::scope(|sc| {
        let mut handles = Vec::new();
        for tid in 0..n_threads {
            let specs_ref = &curve_specs;
            handles.push(sc.spawn(move || {
                let mut local = Vec::new();
                let mut i = tid;
                while i < specs_ref.len() {
                    let (idx, bits, ref curve, x0, delta) = specs_ref[i];
                    let tables = curve.build_dlog_tables();
                    let n = curve.order as usize;
                    let l_fp = (curve.p as f64).sqrt().floor() as u64;

                    let xs_int: Vec<u64> = (0..l_fp).collect();
                    let xs_ap: Vec<u64> = (0..l_fp)
                        .map(|t| mod_add(x0, mod_mul(t, delta, curve.p), curve.p))
                        .collect();
                    let xs_mul = multiplicative_subgroup(curve.p, curve.subgroup_order);

                    let ks_int = collect_curve_indices_from_x_set(&tables, &xs_int);
                    let ks_ap = collect_curve_indices_from_x_set(&tables, &xs_ap);
                    let ks_mul = collect_curve_indices_from_x_set(&tables, &xs_mul);

                    let f_int = centered_indicator(&ks_int, n);
                    let f_ap = centered_indicator(&ks_ap, n);
                    let f_mul = centered_indicator(&ks_mul, n);

                    // Continuous centered x-coordinate signal g(k) = (x([k]P) - mean) / p, with g(0)=0 before centering
                    let mut g_raw = vec![0.0f64; n];
                    let pf = curve.p as f64;
                    let mut sum_nz = 0.0f64;
                    for (slot, &xk) in g_raw[1..n].iter_mut().zip(&tables.x_by_k[1..n]) {
                        let v = (xk as f64) / pf;
                        *slot = v;
                        sum_nz += v;
                    }
                    let mean_nz = sum_nz / ((n - 1) as f64);
                    // Keep g(0) = 0.0 and shift k=1..n-1 by mean_nz so sum_{k=0}^{n-1} g(k) == 0 AND g(N-k) == g(k)
                    g_raw[0] = 0.0;
                    for v in &mut g_raw[1..n] {
                        *v -= mean_nz;
                    }

                    let plan = BluesteinPlan::new(n);
                    let mut scratch = GowersScratch {
                        buf: vec![Complex::default(); plan.m],
                        df: vec![0.0f64; n],
                        perm: vec![0.0f64; n],
                    };
                    let base_seed = manifest
                        .s_p2_nulls
                        .wrapping_add((idx as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15));

                    let m_int = eval_signal_vs_neg_sym_null(
                        &plan,
                        &f_int,
                        ks_int.len(),
                        manifest.p2_null_draws,
                        base_seed ^ 0x1111_1111,
                        &mut scratch,
                    );
                    let m_ap = eval_signal_vs_neg_sym_null(
                        &plan,
                        &f_ap,
                        ks_ap.len(),
                        manifest.p2_null_draws,
                        base_seed ^ 0x2222_2222,
                        &mut scratch,
                    );
                    let m_mul = eval_signal_vs_neg_sym_null(
                        &plan,
                        &f_mul,
                        ks_mul.len(),
                        manifest.p2_null_draws,
                        base_seed ^ 0x3333_3333,
                        &mut scratch,
                    );
                    let m_cont = eval_signal_vs_neg_sym_null(
                        &plan,
                        &g_raw,
                        n - 1,
                        manifest.p2_null_draws,
                        base_seed ^ 0x4444_4444,
                        &mut scratch,
                    );

                    local.push(Panel2Row {
                        idx,
                        bits,
                        p: curve.p,
                        a: curve.a,
                        b: curve.b,
                        order: curve.order,
                        subgroup_order: curve.subgroup_order,
                        s_int: m_int,
                        s_ap: m_ap,
                        s_mul: m_mul,
                        cont_x: m_cont,
                    });
                    i += n_threads;
                }
                local
            }));
        }
        for h in handles {
            rows.extend(h.join().expect("panel2 worker"));
        }
    });
    rows.sort_by_key(|r| r.idx);
    rows
}

// ============================================================================
// Panel 3: Exact Elliptic Doubling |B +_E B|, Additive Energy E_E(B) & Sum-Product Decoupling (12..16b)
// ============================================================================

fn eval_base_doubling(
    xs_set: &[u64],
    tables: &DlogTables,
    curve: &Curve,
    null_draws: usize,
    seed: u64,
) -> BaseDoublingMetrics {
    let n = curve.order as usize;
    let ks = collect_curve_indices_from_x_set(tables, xs_set);
    let m = ks.len();
    assert!(m >= 4 && m.is_multiple_of(2), "negation-symmetric B must have even size >= 4");

    let mut xs_on_curve: Vec<u64> = ks.iter().map(|&k| tables.x_by_k[k]).collect();
    xs_on_curve.sort_unstable();
    xs_on_curve.dedup();

    let (_, fp_add_doubling_set) = fp_additive_doubling(xs_set, curve.p);
    let (_, fp_add_doubling_x) = fp_additive_doubling(&xs_on_curve, curve.p);
    let (_, fp_mul_doubling_set) = fp_multiplicative_product_size(xs_set, curve.p);

    let (ell_sumset_size, ell_energy) = sumset_and_energy_mod_n(&ks, n);
    let e_birthday = birthday_neg_sym_expectation(m, curve.order);
    let e_trivial = trivial_neg_sym_energy(m);

    let mut rng = SplitMix64::new(seed);
    let mut null_sumsets = Vec::with_capacity(null_draws);
    let mut null_energies = Vec::with_capacity(null_draws);
    for _ in 0..null_draws {
        let r_ks = sample_neg_sym_subset(n, m, &mut rng);
        let (rsz, re) = sumset_and_energy_mod_n(&r_ks, n);
        null_sumsets.push(rsz as f64);
        null_energies.push(re as f64);
    }
    let (sumset_null_mean, _, z_sumset) = z_score(ell_sumset_size as f64, &null_sumsets);
    let (energy_null_mean, _, z_energy) = z_score(ell_energy as f64, &null_energies);
    let e_random = (energy_null_mean - (e_trivial as f64)).max(1.0);
    let collision_excess_ratio = ((ell_energy as f64) - (e_trivial as f64)) / e_random;

    BaseDoublingMetrics {
        set_size_fp: xs_set.len(),
        b_size: m,
        fp_add_doubling_set,
        fp_add_doubling_x,
        fp_mul_doubling_set,
        ell_sumset_size,
        e_birthday,
        sumset_over_birthday: (ell_sumset_size as f64) / e_birthday,
        sumset_null_mean,
        z_sumset,
        ell_energy,
        e_trivial,
        energy_null_mean,
        collision_excess_ratio,
        z_energy,
    }
}

fn run_panel3(manifest: &SeedManifest) -> Vec<Panel3Row> {
    let mut rng_c = SplitMix64::new(manifest.s_p3_curves);
    let mut rng_ap = SplitMix64::new(manifest.s_p3_ap);
    let mut used = HashSet::new();

    let curve_specs: Vec<(usize, u32, Curve, u64, u64)> = manifest
        .p3_curve_bits
        .iter()
        .enumerate()
        .map(|(idx, &bits)| {
            let curve = sample_prime_order_curve(
                bits,
                manifest.p3_min_sub_ratio,
                manifest.p3_max_sub_ratio,
                &mut rng_c,
                &mut used,
            );
            let x0 = rng_ap.gen_range_u64(curve.p);
            let delta = 2 + rng_ap.gen_range_u64(curve.p - 3);
            (idx, bits, curve, x0, delta)
        })
        .collect();

    let n_threads = thread::available_parallelism()
        .map(|v| v.get())
        .unwrap_or(4)
        .min(24)
        .min(curve_specs.len().max(1));

    let mut rows: Vec<Panel3Row> = Vec::with_capacity(curve_specs.len());
    thread::scope(|sc| {
        let mut handles = Vec::new();
        for tid in 0..n_threads {
            let specs_ref = &curve_specs;
            handles.push(sc.spawn(move || {
                let mut local = Vec::new();
                let mut i = tid;
                while i < specs_ref.len() {
                    let (idx, bits, ref curve, x0, delta) = specs_ref[i];
                    let tables = curve.build_dlog_tables();

                    // Direct affine group-law spot checks verifying tables.pts[k1] +_E tables.pts[k2] == tables.pts[(k1+k2)%N]
                    let mut spot_rng = SplitMix64::new(
                        manifest
                            .s_p3_nulls
                            .wrapping_add((idx as u64 + 1).wrapping_mul(0x517c_c1b7_2722_0a95)),
                    );
                    let mut passed = 0usize;
                    let n = curve.order as usize;
                    for _ in 0..32 {
                        let k1 = spot_rng.gen_range_usize(n);
                        let k2 = spot_rng.gen_range_usize(n);
                        let sum_pt = curve.add(tables.pts[k1], tables.pts[k2]);
                        assert_eq!(sum_pt, tables.pts[(k1 + k2) % n]);
                        passed += 1;
                    }

                    let l_fp = (manifest.p3_base_sqrt_factor * (curve.p as f64).sqrt()).floor().max(8.0) as u64;
                    let xs_int: Vec<u64> = (0..l_fp).collect();
                    let xs_ap: Vec<u64> = (0..l_fp)
                        .map(|t| mod_add(x0, mod_mul(t, delta, curve.p), curve.p))
                        .collect();
                    let xs_mul = multiplicative_subgroup(curve.p, curve.subgroup_order);

                    let base_seed = manifest
                        .s_p3_nulls
                        .wrapping_add((idx as u64 + 1).wrapping_mul(0x94d0_49bb_1331_11eb));
                    let s_int = eval_base_doubling(
                        &xs_int,
                        &tables,
                        curve,
                        manifest.p3_null_draws,
                        base_seed ^ 0xaaaa_1111,
                    );
                    let s_ap = eval_base_doubling(
                        &xs_ap,
                        &tables,
                        curve,
                        manifest.p3_null_draws,
                        base_seed ^ 0xbbbb_2222,
                    );
                    let s_mul = eval_base_doubling(
                        &xs_mul,
                        &tables,
                        curve,
                        manifest.p3_null_draws,
                        base_seed ^ 0xcccc_3333,
                    );

                    local.push(Panel3Row {
                        idx,
                        bits,
                        p: curve.p,
                        a: curve.a,
                        b: curve.b,
                        order: curve.order,
                        subgroup_order: curve.subgroup_order,
                        affine_spot_checks_passed: passed,
                        s_int,
                        s_ap,
                        s_mul,
                    });
                    i += n_threads;
                }
                local
            }));
        }
        for h in handles {
            rows.extend(h.join().expect("panel3 worker"));
        }
    });
    rows.sort_by_key(|r| r.idx);
    rows
}

pub fn run_all_panels(manifest: &SeedManifest) -> StudyResults {
    let t0 = std::time::Instant::now();
    let ctrl1a_rows = run_ctrl1a(manifest);
    let ctrl1b_rows = run_ctrl1b(manifest);
    let ctrl1c_rows = run_ctrl1c(manifest);
    let panel2_rows = run_panel2(manifest);
    let panel3_rows = run_panel3(manifest);
    let wall_s = t0.elapsed().as_secs_f64();
    StudyResults {
        study_id: manifest.study_id.clone(),
        ctrl1a_rows,
        ctrl1b_rows,
        ctrl1c_rows,
        panel2_rows,
        panel3_rows,
        wall_s,
    }
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bluestein_matches_naive_dft() {
        let mut rng = SplitMix64::new(12345);
        for &n in &[17usize, 31, 61, 127, 257] {
            let f: Vec<f64> = (0..n)
                .map(|_| ((rng.next_u64() % 1000) as f64) / 500.0 - 1.0)
                .collect();
            let naive = dft_naive(&f);
            let plan = BluesteinPlan::new(n);
            let mut buf = vec![Complex::default(); plan.m];
            let fast = plan.dft_normalized(&f, &mut buf);
            let mut max_err = 0.0f64;
            for (a, b) in naive.iter().zip(fast.iter()) {
                let err = ((a.re - b.re).powi(2) + (a.im - b.im).powi(2)).sqrt();
                if err > max_err {
                    max_err = err;
                }
            }
            assert!(max_err < 1e-12, "Bluestein error {max_err} for N={n}");
        }
    }

    #[test]
    fn test_u3_halved_matches_full_and_8point_cube() {
        let mut rng = SplitMix64::new(67890);
        for &n in &[11usize, 17, 23] {
            let mut f: Vec<f64> = (0..n)
                .map(|_| ((rng.next_u64() % 1000) as f64) / 500.0 - 1.0)
                .collect();
            let mean = f.iter().sum::<f64>() / (n as f64);
            for v in &mut f {
                *v -= mean;
            }
            let plan = BluesteinPlan::new(n);
            let mut buf = vec![Complex::default(); plan.m];
            let mut df = vec![0.0f64; n];

            let u3_8_halved = plan.u3_eighth(&f, &mut buf, &mut df);

            // Full h=0..n-1 loop
            let mut u3_8_full = 0.0f64;
            for h in 0..n {
                for x in 0..n {
                    df[x] = f[x] * f[(x + h) % n];
                }
                u3_8_full += plan.u2_fourth(&df, &mut buf);
            }
            u3_8_full /= n as f64;

            // Direct O(N^4) 8-point cube definition
            let u3_8_direct = u3_eighth_cube_direct(&f);

            assert!(
                (u3_8_halved - u3_8_full).abs() < 1e-12,
                "halved vs full mismatch for N={n}: {u3_8_halved} vs {u3_8_full}"
            );
            assert!(
                (u3_8_halved - u3_8_direct).abs() < 1e-11,
                "halved vs 8-point cube mismatch for N={n}: {u3_8_halved} vs {u3_8_direct}"
            );
        }
    }

    #[test]
    fn test_freiman_interval_exact_identities() {
        let n = 257usize;
        for l in [1usize, 5, 16, 40, 64] {
            let elems: Vec<usize> = (0..l).collect();
            let (sz, en) = sumset_and_energy_mod_n(&elems, n);
            assert_eq!(sz, 2 * l - 1);
            let lu = l as u64;
            assert_eq!(3 * en, 2 * lu * lu * lu + lu);
        }
    }

    #[test]
    fn test_quadratic_phase_u2_blind_u3_detected() {
        let n = 257usize;
        let a = 37u64;
        let b = 13u64;
        let l = n / 2;
        let mut elems = Vec::new();
        for k in 0..n as u64 {
            let qv = mod_add(mod_mul(a, mod_mul(k, k, n as u64), n as u64), mod_mul(b, k, n as u64), n as u64);
            if (qv as usize) < l {
                elems.push(k as usize);
            }
        }
        let plan = BluesteinPlan::new(n);
        let mut buf = vec![Complex::default(); plan.m];
        let mut df = vec![0.0f64; n];
        let f = centered_indicator(&elems, n);
        let (u2, u3, _, u3_8) = plan.u2_and_u3(&f, &mut buf, &mut df);

        let mut rng = SplitMix64::new(999);
        let mut nu2 = Vec::new();
        let mut nu3 = Vec::new();
        let mut nu3_8 = Vec::new();
        for _ in 0..12 {
            let r = rng.sample_distinct_indices(n, elems.len());
            let rf = centered_indicator(&r, n);
            let (a2, a3, _, a3_8) = plan.u2_and_u3(&rf, &mut buf, &mut df);
            nu2.push(a2);
            nu3.push(a3);
            nu3_8.push(a3_8);
        }
        let (m2, _, z2) = z_score(u2, &nu2);
        let (_, _, z3) = z_score(u3, &nu3);
        let (m3_8, _) = mean_std(&nu3_8);
        assert!((u2 / m2 - 1.0).abs() < 0.06, "expected U2-blind, got ratio {}", u2 / m2);
        assert!(z2.abs() < 3.0, "expected |Z_U2| < 3, got {z2}");
        assert!(u3_8 / m3_8 > 3.5, "expected U3^8 explosion, got {}", u3_8 / m3_8);
        assert!(z3 > 50.0, "expected Z_U3 > 50, got {z3}");
    }

    #[test]
    fn test_negation_symmetric_trivial_energy_and_sidon_ceiling() {
        // Choose a genuine negation-symmetric Sidon set (powers of 5 in Z/16381Z)
        let n = 16381usize;
        let pairs = [1usize, 5, 25, 125, 625, 3125];
        let mut elems = Vec::new();
        for &k in &pairs {
            elems.push(k);
            elems.push(n - k);
        }
        let m = elems.len();
        let (sz, en) = sumset_and_energy_mod_n(&elems, n);
        assert_eq!(sz, m * m / 2 + 1);
        assert_eq!(en, trivial_neg_sym_energy(m));
    }

    #[test]
    fn test_ec_dlog_bijection_and_affine_sumset_parity() {
        let mut rng = SplitMix64::new(424242);
        let mut used = HashSet::new();
        let curve = sample_prime_order_curve(9, 0.5, 2.0, &mut rng, &mut used);
        let tables = curve.build_dlog_tables();
        let l = 20u64;
        let xs: Vec<u64> = (0..l).collect();
        let ks = collect_curve_indices_from_x_set(&tables, &xs);
        let (sz_dlog, en_dlog) = sumset_and_energy_mod_n(&ks, curve.order as usize);

        // Compute identical sumset & energy using direct affine Weierstrass point addition!
        let mut counts: std::collections::HashMap<Point, u64> = std::collections::HashMap::new();
        for &k1 in &ks {
            let p1 = tables.pts[k1];
            assert!(curve.is_on_curve(p1));
            for &k2 in &ks {
                let sum_pt = curve.add(p1, tables.pts[k2]);
                *counts.entry(sum_pt).or_insert(0) += 1;
            }
        }
        let sz_aff = counts.len();
        let en_aff: u64 = counts.values().map(|&c| c * c).sum();
        assert_eq!(sz_dlog, sz_aff);
        assert_eq!(en_dlog, en_aff);
    }

    #[test]
    fn test_neg_sym_permutation_preserves_invariants() {
        let n = 101usize;
        let mut f = vec![0.0f64; n];
        for k in 1..=(n - 1) / 2 {
            let v = (k as f64) * 0.125;
            f[k] = v;
            f[n - k] = v;
        }
        let mut rng = SplitMix64::new(777);
        let mut out = vec![0.0f64; n];
        permute_neg_sym(&f, &mut rng, &mut out);
        assert_eq!(out[0], f[0]);
        for k in 1..n {
            assert_eq!(out[k], out[n - k]);
        }
        let s1: f64 = f.iter().sum();
        let s2: f64 = out.iter().sum();
        assert!((s1 - s2).abs() < 1e-12);
    }
}
