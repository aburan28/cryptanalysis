#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

/// Deterministic SplitMix64 PRNG (matching `SEEDS.json` `splitmix64-v1`).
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
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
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

// ---------------- Minimal Zero-Dependency JSON Parser for SEEDS.json ----------------

#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool(bool),
    Int(i64),
    Float(f64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(Vec<(String, JsonVal)>),
}

impl JsonVal {
    pub fn get(&self, key: &str) -> Option<&JsonVal> {
        match self {
            JsonVal::Obj(entries) => entries.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Int(v) => *v as u64,
            _ => panic!("expected u64 in JSON"),
        }
    }

    pub fn as_i64(&self) -> i64 {
        match self {
            JsonVal::Int(v) => *v,
            _ => panic!("expected i64 in JSON"),
        }
    }

    pub fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s.as_str(),
            _ => panic!("expected str in JSON"),
        }
    }

    pub fn as_u64_vec(&self) -> Vec<u64> {
        match self {
            JsonVal::Arr(xs) => xs.iter().map(JsonVal::as_u64).collect(),
            _ => panic!("expected u64 array in JSON"),
        }
    }

    pub fn as_i64_vec(&self) -> Vec<i64> {
        match self {
            JsonVal::Arr(xs) => xs.iter().map(JsonVal::as_i64).collect(),
            _ => panic!("expected i64 array in JSON"),
        }
    }
}

struct JsonParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> JsonParser<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn parse_val(&mut self) -> JsonVal {
        self.skip_ws();
        let b = self.bytes[self.pos];
        match b {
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
        assert_eq!(self.bytes[self.pos], b'"');
        self.pos += 1;
        let mut out = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            self.pos += 1;
            if b == b'"' {
                break;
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
        out
    }

    fn parse_num(&mut self) -> JsonVal {
        let start = self.pos;
        let mut is_float = false;
        if self.pos < self.bytes.len() && self.bytes[self.pos] == b'-' {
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
        let s = std::str::from_utf8(&self.bytes[start..self.pos]).unwrap();
        if is_float {
            JsonVal::Float(s.parse::<f64>().unwrap())
        } else {
            JsonVal::Int(s.parse::<i64>().unwrap())
        }
    }

    fn parse_arr(&mut self) -> JsonVal {
        assert_eq!(self.bytes[self.pos], b'[');
        self.pos += 1;
        let mut items = Vec::new();
        self.skip_ws();
        if self.bytes[self.pos] == b']' {
            self.pos += 1;
            return JsonVal::Arr(items);
        }
        loop {
            items.push(self.parse_val());
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            } else {
                assert_eq!(self.bytes[self.pos], b']');
                self.pos += 1;
                break;
            }
        }
        JsonVal::Arr(items)
    }

    fn parse_obj(&mut self) -> JsonVal {
        assert_eq!(self.bytes[self.pos], b'{');
        self.pos += 1;
        let mut entries = Vec::new();
        self.skip_ws();
        if self.bytes[self.pos] == b'}' {
            self.pos += 1;
            return JsonVal::Obj(entries);
        }
        loop {
            self.skip_ws();
            let key = self.parse_str();
            self.skip_ws();
            assert_eq!(self.bytes[self.pos], b':');
            self.pos += 1;
            let val = self.parse_val();
            entries.push((key, val));
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            } else {
                assert_eq!(self.bytes[self.pos], b'}');
                self.pos += 1;
                break;
            }
        }
        JsonVal::Obj(entries)
    }
}

pub fn parse_json(text: &str) -> JsonVal {
    let mut p = JsonParser {
        bytes: text.as_bytes(),
        pos: 0,
    };
    p.parse_val()
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub s_p1a_legendre: u64,
    pub s_p1b_dwork: u64,
    pub s_p1c_gen: u64,
    pub s_p1c_targets: u64,
    pub s_p2_gen: u64,
    pub s_p3_nw_gen: u64,
    pub s_p3_gen_gen: u64,
    pub s_p3_m2: u64,
    pub s_p3_perm: u64,
    pub s_p3_rho_targets: u64,
    pub s_p3_rho_walks: u64,
    pub panel1a_primes: Vec<u64>,
    pub panel1a_max_curves_per_prime: usize,
    pub panel1b_primes: Vec<u64>,
    pub panel1b_curves_per_prime: usize,
    pub panel1c_bits_per_class: Vec<u32>,
    pub panel2_traces: Vec<i64>,
    pub panel2_bits_per_trace: Vec<u32>,
    pub panel3_subfamily_bits: Vec<u32>,
    pub m2_trials_per_curve: usize,
    pub m2_box_divisor: u64,
    pub coord_window_len: usize,
    pub mi_bins: usize,
    pub perm_null_iters: usize,
    pub rho_walk_width: usize,
    pub rho_targets_per_curve: usize,
    pub near_j_max_delta: u64,
}

impl SeedsConfig {
    pub fn from_json_str(text: &str) -> Self {
        let j = parse_json(text);
        let st = j.get("streams").unwrap();
        let p3 = j.get("panel3_params").unwrap();
        Self {
            study_id: j.get("study_id").unwrap().as_str().to_string(),
            master_seed: j.get("master_seed").unwrap().as_u64(),
            s_p1a_legendre: st.get("panel1a_legendre_sample").unwrap().as_u64(),
            s_p1b_dwork: st.get("panel1b_dwork_sample").unwrap().as_u64(),
            s_p1c_gen: st.get("panel1c_weak_trio_gen").unwrap().as_u64(),
            s_p1c_targets: st.get("panel1c_weak_trio_targets").unwrap().as_u64(),
            s_p2_gen: st.get("panel2_cliff_curve_gen").unwrap().as_u64(),
            s_p3_nw_gen: st.get("panel3_nearweak_curve_gen").unwrap().as_u64(),
            s_p3_gen_gen: st.get("panel3_generic_curve_gen").unwrap().as_u64(),
            s_p3_m2: st.get("panel3_m2_yield_trials").unwrap().as_u64(),
            s_p3_perm: st.get("panel3_perm_null").unwrap().as_u64(),
            s_p3_rho_targets: st.get("panel3_rho_targets").unwrap().as_u64(),
            s_p3_rho_walks: st.get("panel3_rho_walks").unwrap().as_u64(),
            panel1a_primes: j.get("panel1a_primes").unwrap().as_u64_vec(),
            panel1a_max_curves_per_prime: j
                .get("panel1a_max_curves_per_prime")
                .unwrap()
                .as_u64() as usize,
            panel1b_primes: j.get("panel1b_primes").unwrap().as_u64_vec(),
            panel1b_curves_per_prime: j.get("panel1b_curves_per_prime").unwrap().as_u64() as usize,
            panel1c_bits_per_class: j
                .get("panel1c_bits_per_class")
                .unwrap()
                .as_u64_vec()
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel2_traces: j.get("panel2_traces").unwrap().as_i64_vec(),
            panel2_bits_per_trace: j
                .get("panel2_bits_per_trace")
                .unwrap()
                .as_u64_vec()
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel3_subfamily_bits: j
                .get("panel3_subfamily_bits")
                .unwrap()
                .as_u64_vec()
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            m2_trials_per_curve: p3.get("m2_trials_per_curve").unwrap().as_u64() as usize,
            m2_box_divisor: p3.get("m2_box_divisor").unwrap().as_u64(),
            coord_window_len: p3.get("coord_window_len").unwrap().as_u64() as usize,
            mi_bins: p3.get("mi_bins").unwrap().as_u64() as usize,
            perm_null_iters: p3.get("perm_null_iters").unwrap().as_u64() as usize,
            rho_walk_width: p3.get("rho_walk_width").unwrap().as_u64() as usize,
            rho_targets_per_curve: p3.get("rho_targets_per_curve").unwrap().as_u64() as usize,
            near_j_max_delta: p3.get("near_j_max_delta").unwrap().as_u64(),
        }
    }
}

// ---------------- Exact Modular Arithmetic & Number Theory ----------------

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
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
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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

pub fn mod_signed(v: i128, m: u64) -> u64 {
    let mm = m as i128;
    let r = v % mm;
    if r < 0 {
        (r + mm) as u64
    } else {
        r as u64
    }
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn lcm_u64(a: u64, b: u64) -> u64 {
    if a == 0 || b == 0 {
        0
    } else {
        (a / gcd_u64(a, b)).saturating_mul(b)
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &d in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == d {
            return true;
        }
        if n.is_multiple_of(d) {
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
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 0..(s - 1) {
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

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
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

pub fn mult_order_mod_prime(base: u64, r: u64) -> u64 {
    let a = base % r;
    assert_ne!(a, 0, "base must be coprime to prime r");
    let mut ord = r - 1;
    for (q, _) in factor_u64(r - 1) {
        while ord.is_multiple_of(q) && mod_pow(a, ord / q, r) == 1 {
            ord /= q;
        }
    }
    ord
}

pub fn legendre(a: u64, p: u64) -> i32 {
    let v = a % p;
    if v == 0 {
        return 0;
    }
    let r = mod_pow(v, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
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

pub fn first_qnr(p: u64) -> u64 {
    let mut d = 2u64;
    while legendre(d, p) != -1 {
        d += 1;
    }
    d
}

pub fn bit_len(n: u64) -> u32 {
    64 - n.leading_zeros()
}

// ---------------- Elliptic Curve over F_p ----------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn is_nonsingular(&self) -> bool {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let num = mod_mul(1728 % self.p, mod_mul(4, a3, self.p), self.p);
        let den = mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p);
        mod_mul(num, mod_inv(den, self.p).unwrap(), self.p)
    }

    pub fn from_j_invariant(p: u64, j: u64) -> Self {
        let j = j % p;
        assert!(j != 0 && j != 1728 % p);
        let den = mod_sub(1728 % p, j, p);
        let k = mod_mul(j, mod_inv(den, p).unwrap(), p);
        Self {
            p,
            a: mod_mul(3, k, p),
            b: mod_mul(2, k, p),
        }
    }

    pub fn quadratic_twist(&self, d: u64) -> Self {
        let d2 = mod_mul(d, d, self.p);
        let d3 = mod_mul(d2, d, self.p);
        Self {
            p: self.p,
            a: mod_mul(self.a, d2, self.p),
            b: mod_mul(self.b, d3, self.p),
        }
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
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
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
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

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    let y_out = if rng.next_u64() & 1 == 0 { y } else { self.p - y };
                    return Point::Affine(x, y_out);
                }
            }
        }
    }

    pub fn first_point(&self) -> Point {
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    return Point::Affine(x, y);
                }
            }
        }
        Point::Inf
    }

    /// Exact point count via Hasse-interval BSGS + point-order LCM (fast and 100% exact for 14..22b).
    pub fn count_points_bsgs(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        if p <= 2000 {
            let mut cnt = 1u64;
            for x in 0..p {
                let x2 = mod_mul(x, x, p);
                let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p), self.b, p);
                let leg = legendre(rhs, p);
                cnt = (cnt as i64 + 1 + leg as i64) as u64;
            }
            return cnt;
        }
        let h_rad = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
        let lo = (p + 1).saturating_sub(h_rad);
        let hi = p + 1 + h_rad;
        let m = ((2.0 * (h_rad as f64)).sqrt().ceil() as u64).max(4);

        let mut known_lcm = 1u64;
        for _attempt in 0..40 {
            let pt = self.random_point(rng);
            // Baby steps: j*pt for j in 0..=m
            let mut table: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
            let mut cur = Point::Inf;
            for j in 0..=m {
                table.entry(cur).or_insert(j);
                cur = self.add(cur, pt);
            }
            let step = self.mul(m, pt);
            let base = self.mul(lo, pt);
            let mut giant = base;
            let mut cand_m = None;
            let max_i = (hi - lo) / m + 2;
            for i in 0..=max_i {
                let neg_giant = self.neg(giant);
                if let Some(&j) = table.get(&neg_giant) {
                    let n_cand = lo + i * m + j;
                    if n_cand >= lo && n_cand <= hi && self.mul(n_cand, pt) == Point::Inf {
                        cand_m = Some(n_cand);
                        break;
                    }
                }
                giant = self.add(giant, step);
            }
            if let Some(mut ord) = cand_m {
                for (q, _) in factor_u64(ord) {
                    while ord.is_multiple_of(q) && self.mul(ord / q, pt) == Point::Inf {
                        ord /= q;
                    }
                }
                known_lcm = lcm_u64(known_lcm, ord);
                // Count how many multiples of known_lcm lie in [lo, hi]
                let first = lo.div_ceil(known_lcm) * known_lcm;
                if first <= hi && first + known_lcm > hi {
                    return first;
                }
            }
        }
        // Fallback: check twist too (Mestre's theorem guarantees unique order between E and E^d)
        let d = first_qnr(p);
        let tw = self.quadratic_twist(d);
        let mut tw_lcm = 1u64;
        for _ in 0..20 {
            let pt = tw.random_point(rng);
            let mut table: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
            let mut cur = Point::Inf;
            for j in 0..=m {
                table.entry(cur).or_insert(j);
                cur = tw.add(cur, pt);
            }
            let step = tw.mul(m, pt);
            let mut giant = tw.mul(lo, pt);
            let max_i = (hi - lo) / m + 2;
            for i in 0..=max_i {
                if let Some(&j) = table.get(&tw.neg(giant)) {
                    let mut ord = lo + i * m + j;
                    if ord >= lo && ord <= hi && tw.mul(ord, pt) == Point::Inf {
                        for (q, _) in factor_u64(ord) {
                            while ord.is_multiple_of(q) && tw.mul(ord / q, pt) == Point::Inf {
                                ord /= q;
                            }
                        }
                        tw_lcm = lcm_u64(tw_lcm, ord);
                        let first = lo.div_ceil(tw_lcm) * tw_lcm;
                        if first <= hi && first + tw_lcm > hi {
                            return 2 * p + 2 - first;
                        }
                        break;
                    }
                }
                giant = tw.add(giant, step);
            }
        }
        // Direct fallback (never hit for 14..22b)
        lo.div_ceil(known_lcm) * known_lcm
    }

    /// Fast exact check that `#E(F_p) = h * r` with prime `r > 4*sqrt(p)` and `h in {1, 2}`.
    pub fn has_exact_order_hr(&self, h: u64, r: u64, rng: &mut SplitMix64) -> Option<Point> {
        let p = self.p;
        let n_tot = h * r;
        let diff = (p as i128 + 1 - n_tot as i128).unsigned_abs();
        let h_rad = (2.0 * (p as f64).sqrt()).floor() as u128;
        if diff > h_rad {
            return None;
        }
        assert!(r as u128 > 4 * h_rad, "Hasse uniqueness requires r > 4*sqrt(p)");
        for _ in 0..4 {
            let p0 = self.random_point(rng);
            let g = self.mul(h, p0);
            if g != Point::Inf && self.mul(r, g) == Point::Inf {
                // By Hasse uniqueness, r | #E(F_p) and r > 4*sqrt(p) uniquely forces #E(F_p) = h*r!
                // Double check 2 more random points satisfy [h*r]P == Inf.
                let p1 = self.random_point(rng);
                let p2 = self.random_point(rng);
                if self.mul(n_tot, p1) == Point::Inf && self.mul(n_tot, p2) == Point::Inf {
                    return Some(g);
                }
                return None;
            }
        }
        None
    }
}

// ---------------- Quadratic Extension F_{p^2} = F_p[i]/(i^2 + 1) (p == 3 mod 4) ----------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Fp2 = Fp2 { c0: 0, c1: 0 };
    pub const ONE: Fp2 = Fp2 { c0: 1, c1: 0 };

    pub fn add(self, o: Fp2, p: u64) -> Fp2 {
        Fp2 {
            c0: mod_add(self.c0, o.c0, p),
            c1: mod_add(self.c1, o.c1, p),
        }
    }

    pub fn sub(self, o: Fp2, p: u64) -> Fp2 {
        Fp2 {
            c0: mod_sub(self.c0, o.c0, p),
            c1: mod_sub(self.c1, o.c1, p),
        }
    }

    pub fn mul(self, o: Fp2, p: u64) -> Fp2 {
        let a = mod_mul(self.c0, o.c0, p);
        let b = mod_mul(self.c1, o.c1, p);
        let c = mod_mul(self.c0, o.c1, p);
        let d = mod_mul(self.c1, o.c0, p);
        Fp2 {
            c0: mod_sub(a, b, p),
            c1: mod_add(c, d, p),
        }
    }

    pub fn sqr(self, p: u64) -> Fp2 {
        self.mul(self, p)
    }

    pub fn inv(self, p: u64) -> Option<Fp2> {
        let norm = mod_add(mod_mul(self.c0, self.c0, p), mod_mul(self.c1, self.c1, p), p);
        let inv_n = mod_inv(norm, p)?;
        Some(Fp2 {
            c0: mod_mul(self.c0, inv_n, p),
            c1: mod_mul(if self.c1 == 0 { 0 } else { p - self.c1 }, inv_n, p),
        })
    }

    pub fn pow(mut self, mut exp: u64, p: u64) -> Fp2 {
        let mut res = Fp2::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(self, p);
            }
            self = self.sqr(p);
            exp >>= 1;
        }
        res
    }
}

// ---------------- Pairings (MOV F_{p^2}* for t=0 and Direct F_p* Tate for t=2) ----------------

fn eval_line_fp2(p1: Point, p2: Point, xr: Fp2, yr: Fp2, curve: &Curve) -> Fp2 {
    let p = curve.p;
    match (p1, p2) {
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            if x1 == x2 && mod_add(y1, y2, p) == 0 {
                return xr.sub(Fp2 { c0: x1, c1: 0 }, p);
            }
            let lam = if x1 == x2 {
                let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), curve.a, p);
                let den = mod_add(y1, y1, p);
                mod_mul(num, mod_inv(den, p).unwrap(), p)
            } else {
                let num = mod_sub(y2, y1, p);
                let den = mod_sub(x2, x1, p);
                mod_mul(num, mod_inv(den, p).unwrap(), p)
            };
            // yR - y1 - lam * (xR - x1)
            let dx = xr.sub(Fp2 { c0: x1, c1: 0 }, p);
            let dy = yr.sub(Fp2 { c0: y1, c1: 0 }, p);
            dy.sub(dx.mul(Fp2 { c0: lam, c1: 0 }, p), p)
        }
        _ => Fp2::ONE,
    }
}

/// Modified Tate pairing `e_hat_r(U, phi(V))` in `mu_r subset F_{p^2}*` for `E: y^2 = x^3 + x`, `p == 3 mod 4`.
pub fn modified_tate_fp2(u: Point, v: Point, r: u64, curve: &Curve) -> Option<Fp2> {
    let p = curve.p;
    let (xv, yv) = match v {
        Point::Affine(x, y) => (x, y),
        Point::Inf => return None,
    };
    // Distortion map phi(x, y) = (-x, i*y)
    let xr = Fp2 {
        c0: if xv == 0 { 0 } else { p - xv },
        c1: 0,
    };
    let yr = Fp2 { c0: 0, c1: yv };

    let mut t = u;
    let mut f = Fp2::ONE;
    let nb = bit_len(r);
    for bit_idx in (0..(nb - 1)).rev() {
        let l = eval_line_fp2(t, t, xr, yr, curve);
        let t2 = curve.add(t, t);
        let v_val = match t2 {
            Point::Inf => Fp2::ONE,
            Point::Affine(xt2, _) => xr.sub(Fp2 { c0: xt2, c1: 0 }, p),
        };
        let inv_v = v_val.inv(p)?;
        f = f.sqr(p).mul(l, p).mul(inv_v, p);
        t = t2;
        if (r >> bit_idx) & 1 == 1 {
            let l2 = eval_line_fp2(t, u, xr, yr, curve);
            let tu = curve.add(t, u);
            let v2 = match tu {
                Point::Inf => Fp2::ONE,
                Point::Affine(xtu, _) => xr.sub(Fp2 { c0: xtu, c1: 0 }, p),
            };
            let inv_v2 = v2.inv(p)?;
            f = f.mul(l2, p).mul(inv_v2, p);
            t = tu;
        }
    }
    if f == Fp2::ZERO {
        return None;
    }
    let exp = ((p as u128 * p as u128 - 1) / r as u128) as u64;
    Some(f.pow(exp, p))
}

fn eval_line_fp(p1: Point, p2: Point, xr: u64, yr: u64, curve: &Curve) -> u64 {
    let p = curve.p;
    match (p1, p2) {
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            if x1 == x2 && mod_add(y1, y2, p) == 0 {
                return mod_sub(xr, x1, p);
            }
            let lam = if x1 == x2 {
                let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), curve.a, p);
                let den = mod_add(y1, y1, p);
                mod_mul(num, mod_inv(den, p).unwrap(), p)
            } else {
                let num = mod_sub(y2, y1, p);
                let den = mod_sub(x2, x1, p);
                mod_mul(num, mod_inv(den, p).unwrap(), p)
            };
            let dx = mod_sub(xr, x1, p);
            let dy = mod_sub(yr, y1, p);
            mod_sub(dy, mod_mul(lam, dx, p), p)
        }
        _ => 1,
    }
}

fn miller_fp(u: Point, r: u64, pt: Point, curve: &Curve) -> Option<u64> {
    let p = curve.p;
    let (xr, yr) = match pt {
        Point::Affine(x, y) => (x, y),
        Point::Inf => return None,
    };
    let mut t = u;
    let mut f = 1u64;
    let nb = bit_len(r);
    for bit_idx in (0..(nb - 1)).rev() {
        let l = eval_line_fp(t, t, xr, yr, curve);
        let t2 = curve.add(t, t);
        let v = match t2 {
            Point::Inf => 1,
            Point::Affine(xt2, _) => mod_sub(xr, xt2, p),
        };
        let inv_v = mod_inv(v, p)?;
        f = mod_mul(mod_mul(mod_mul(f, f, p), l, p), inv_v, p);
        t = t2;
        if (r >> bit_idx) & 1 == 1 {
            let l2 = eval_line_fp(t, u, xr, yr, curve);
            let tu = curve.add(t, u);
            let v2 = match tu {
                Point::Inf => 1,
                Point::Affine(xtu, _) => mod_sub(xr, xtu, p),
            };
            let inv_v2 = mod_inv(v2, p)?;
            f = mod_mul(mod_mul(f, l2, p), inv_v2, p);
            t = tu;
        }
    }
    if f == 0 {
        None
    } else {
        Some(f)
    }
}

/// Reduced Tate pairing `e_r(U, R)` DIRECTLY in `mu_r subset F_p*` (`k = 1`, `r | p - 1`).
pub fn reduced_tate_fp(u: Point, r_pt: Point, r: u64, curve: &Curve, rng: &mut SplitMix64) -> Option<u64> {
    let p = curve.p;
    let exp = (p - 1) / r;
    for _ in 0..64 {
        let s_pt = curve.random_point(rng);
        let rs = curve.add(r_pt, s_pt);
        if rs == Point::Inf || rs == u || s_pt == u {
            continue;
        }
        if let (Some(num), Some(den)) = (miller_fp(u, r, rs, curve), miller_fp(u, r, s_pt, curve)) {
            if let Some(inv_d) = mod_inv(den, p) {
                let ratio = mod_mul(num, inv_d, p);
                return Some(mod_pow(ratio, exp, p));
            }
        }
    }
    None
}

/// Solve `alpha^s == beta` in `mu_r subset F_{p^2}*` via BSGS (`O(sqrt(r))`).
pub fn bsgs_fp2(alpha: Fp2, beta: Fp2, r: u64, p: u64) -> Option<u64> {
    let m = (r as f64).sqrt().ceil() as u64 + 1;
    let mut table: HashMap<Fp2, u64> = HashMap::with_capacity(m as usize);
    let mut cur = Fp2::ONE;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = cur.mul(alpha, p);
    }
    let alpha_inv_m = alpha.inv(p)?.pow(m, p);
    let mut gamma = beta;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let s = i * m + j;
            if s < r && alpha.pow(s, p) == beta {
                return Some(s);
            }
        }
        gamma = gamma.mul(alpha_inv_m, p);
    }
    None
}

/// Solve `alpha^s == beta` in `mu_r subset F_p*` via BSGS (`O(sqrt(r))`).
pub fn bsgs_fp(alpha: u64, beta: u64, r: u64, p: u64) -> Option<u64> {
    let m = (r as f64).sqrt().ceil() as u64 + 1;
    let mut table: HashMap<u64, u64> = HashMap::with_capacity(m as usize);
    let mut cur = 1u64;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = mod_mul(cur, alpha, p);
    }
    let alpha_inv_m = mod_pow(mod_inv(alpha, p)?, m, p);
    let mut gamma = beta;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let s = i * m + j;
            if s < r && mod_pow(alpha, s, p) == beta {
                return Some(s);
            }
        }
        gamma = mod_mul(gamma, alpha_inv_m, p);
    }
    None
}

// ---------------- Smart Z/p^2 Z Anomalous Attack (Complete RCB Projective Addition) ----------------

#[derive(Clone, Copy, Debug)]
struct ProjMod {
    x: u64,
    y: u64,
    z: u64,
}

/// Renes-Costello-Batina (2015) Algorithm 1 complete projective addition over `Z/mZ` (`m = p^2`).
fn rcb_add_mod(p1: ProjMod, p2: ProjMod, a: u64, b3: u64, m: u64) -> ProjMod {
    let t0 = mod_mul(p1.x, p2.x, m);
    let t1 = mod_mul(p1.y, p2.y, m);
    let t2 = mod_mul(p1.z, p2.z, m);
    let t3 = mod_sub(
        mod_sub(
            mod_mul(mod_add(p1.x, p1.y, m), mod_add(p2.x, p2.y, m), m),
            t0,
            m,
        ),
        t1,
        m,
    );
    let t4 = mod_sub(
        mod_sub(
            mod_mul(mod_add(p1.x, p1.z, m), mod_add(p2.x, p2.z, m), m),
            t0,
            m,
        ),
        t2,
        m,
    );
    let t5 = mod_sub(
        mod_sub(
            mod_mul(mod_add(p1.y, p1.z, m), mod_add(p2.y, p2.z, m), m),
            t1,
            m,
        ),
        t2,
        m,
    );
    let z3_a = mod_mul(a, t4, m);
    let x3_a = mod_mul(b3, t2, m);
    let z3_b = mod_add(x3_a, z3_a, m);
    let x3_b = mod_sub(t1, z3_b, m);
    let z3_c = mod_add(t1, z3_b, m);
    let mut y3 = mod_mul(x3_b, z3_c, m);

    let t1_2 = mod_add(mod_mul(3, t0, m), mod_mul(a, t2, m), m);
    let t2_2 = mod_mul(a, mod_sub(t0, mod_mul(a, t2, m), m), m);
    let t4_2 = mod_add(mod_mul(b3, t4, m), t2_2, m);
    y3 = mod_add(y3, mod_mul(t1_2, t4_2, m), m);

    let x3 = mod_sub(mod_mul(t3, x3_b, m), mod_mul(t5, t4_2, m), m);
    let z3 = mod_add(mod_mul(t5, z3_c, m), mod_mul(t3, t1_2, m), m);
    ProjMod { x: x3, y: y3, z: z3 }
}

fn rcb_mul_mod(mut k: u64, mut base: ProjMod, a: u64, b3: u64, m: u64) -> (ProjMod, u64) {
    let mut acc = ProjMod { x: 0, y: 1, z: 0 };
    let mut ops = 0u64;
    while k > 0 {
        if k & 1 == 1 {
            acc = rcb_add_mod(acc, base, a, b3, m);
            ops += 1;
        }
        base = rcb_add_mod(base, base, a, b3, m);
        ops += 1;
        k >>= 1;
    }
    (acc, ops)
}

fn hensel_lift_point(pt: Point, a_tilde: u64, b_tilde: u64, p: u64) -> ProjMod {
    let p2 = p * p;
    let (x, y) = match pt {
        Point::Affine(x, y) => (x, y),
        Point::Inf => return ProjMod { x: 0, y: 1, z: 0 },
    };
    let x2 = mod_mul(x, x, p2);
    let rhs = mod_add(mod_add(mod_mul(x2, x, p2), mod_mul(a_tilde, x, p2), p2), b_tilde, p2);
    let y2 = mod_mul(y, y, p2);
    let diff = mod_sub(rhs, y2, p2);
    assert_eq!(diff % p, 0);
    let k = (diff / p) % p;
    let inv2y = mod_inv(mod_add(y, y, p), p).unwrap();
    let delta = mod_mul(k, inv2y, p);
    let y_tilde = mod_add(y, delta * p, p2);
    assert_eq!(mod_mul(y_tilde, y_tilde, p2), rhs);
    ProjMod {
        x,
        y: y_tilde,
        z: 1,
    }
}

/// Live Smart `Z/p^2 Z` O(log p) attack on anomalous curve `#E(F_p) = p`.
pub fn smart_anomalous_solve(curve: &Curve, g: Point, q: Point) -> Option<(u64, u64)> {
    let p = curve.p;
    let p2 = p * p;
    for da in 0..8u64 {
        let a_t = curve.a + da * p;
        let b_t = curve.b + ((da + 1) % 7) * p;
        let b3 = mod_mul(3, b_t, p2);
        let g_t = hensel_lift_point(g, a_t, b_t, p);
        let q_t = hensel_lift_point(q, a_t, b_t, p);
        let (pg, ops1) = rcb_mul_mod(p, g_t, a_t, b3, p2);
        let (pq, ops2) = rcb_mul_mod(p, q_t, a_t, b3, p2);
        assert_eq!(pg.x % p, 0);
        assert_eq!(pq.x % p, 0);
        if pg.y % p == 0 || pq.y % p == 0 {
            continue;
        }
        let lg = mod_mul(pg.x / p, mod_inv(pg.y % p, p)?, p);
        if lg == 0 {
            continue; // canonical lift hit, try next lift
        }
        let lq = mod_mul(pq.x / p, mod_inv(pq.y % p, p)?, p);
        let s = mod_mul(lq, mod_inv(lg, p)?, p);
        if curve.mul(s, g) == q {
            return Some((s, ops1 + ops2));
        }
    }
    None
}

// ---------------- Panel 1A: Deuring-Igusa H_p(lambda) & Picard-Fuchs ODE ----------------

#[derive(Clone, Debug)]
pub struct Panel1APrimeRow {
    pub p: u64,
    pub deg_m: usize,
    pub pf_ode_exact_zero: bool,
    pub pf_max_residual: u64,
    pub curves_checked: usize,
    pub congruence_matches: usize,
    pub ss_roots_found: usize,
    pub ss_exact_matches: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1AResult {
    pub rows: Vec<Panel1APrimeRow>,
    pub total_primes: usize,
    pub pf_ode_exact_primes: usize,
    pub total_curves_checked: usize,
    pub total_congruence_matches: usize,
    pub total_ss_roots: usize,
    pub total_ss_exact_matches: usize,
}

pub fn hasse_poly_mod_p(p: u64) -> Vec<u64> {
    let m = ((p - 1) / 2) as usize;
    let mut fact = vec![1u64; m + 1];
    for i in 1..=m {
        fact[i] = mod_mul(fact[i - 1], i as u64, p);
    }
    let mut inv_fact = vec![1u64; m + 1];
    inv_fact[m] = mod_inv(fact[m], p).unwrap();
    for i in (1..=m).rev() {
        inv_fact[i - 1] = mod_mul(inv_fact[i], i as u64, p);
    }
    let mut c = vec![0u64; m + 1];
    for i in 0..=m {
        let binom = mod_mul(fact[m], mod_mul(inv_fact[i], inv_fact[m - i], p), p);
        c[i] = mod_mul(binom, binom, p);
    }
    c
}

/// Evaluate exact Picard-Fuchs differential operator on `H(lam)` in `F_p[lam]`:
/// `R(lam) = lam*(1 - lam)*H''(lam) + (1 - 2*lam)*H'(lam) - (1/4)*H(lam) mod p`.
pub fn picard_fuchs_residual_mod_p(h: &[u64], p: u64) -> Vec<u64> {
    let deg = h.len() - 1;
    let mut h1 = vec![0u64; deg + 1];
    let mut h2 = vec![0u64; deg + 1];
    for i in 1..=deg {
        h1[i - 1] = mod_mul(i as u64, h[i], p);
    }
    for i in 2..=deg {
        h2[i - 2] = mod_mul((i * (i - 1)) as u64, h[i], p);
    }
    let inv4 = mod_inv(4, p).unwrap();
    let mut res = vec![0u64; deg + 2];
    for i in 0..=deg {
        // + lam * H''(lam) -> shifts h2[i] to i+1
        if i + 1 < res.len() {
            res[i + 1] = mod_add(res[i + 1], h2[i], p);
        }
        // - lam^2 * H''(lam) -> shifts h2[i] to i+2
        if i + 2 < res.len() {
            res[i + 2] = mod_sub(res[i + 2], h2[i], p);
        }
        // + 1 * H'(lam)
        res[i] = mod_add(res[i], h1[i], p);
        // - 2*lam * H'(lam) -> shifts 2*h1[i] to i+1
        if i + 1 < res.len() {
            res[i + 1] = mod_sub(res[i + 1], mod_mul(2, h1[i], p), p);
        }
        // - (1/4) * H(lam)
        res[i] = mod_sub(res[i], mod_mul(inv4, h[i], p), p);
    }
    res
}

pub fn eval_poly_mod(coeffs: &[u64], x: u64, m: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = mod_add(mod_mul(acc, x, m), c, m);
    }
    acc
}

/// Exact trace `t(E_lambda)` for Legendre curve `y^2 = x(x - 1)(x - lambda)` over `F_p`.
pub fn legendre_trace(lam: u64, p: u64) -> i64 {
    let mut pts = 1i64; // infinity
    for x in 0..p {
        let f = mod_mul(mod_mul(x, mod_sub(x, 1, p), p), mod_sub(x, lam, p), p);
        pts += 1 + legendre(f, p) as i64;
    }
    (p as i64) + 1 - pts
}

pub fn run_panel1a(cfg: &SeedsConfig) -> Panel1AResult {
    let mut rng = SplitMix64::new(cfg.s_p1a_legendre);
    let mut rows = Vec::new();
    let mut pf_ok = 0usize;
    let mut tot_curves = 0usize;
    let mut tot_cong = 0usize;
    let mut tot_ss_roots = 0usize;
    let mut tot_ss_matches = 0usize;

    for &p in &cfg.panel1a_primes {
        let m = ((p - 1) / 2) as usize;
        let hp = hasse_poly_mod_p(p);
        let resid = picard_fuchs_residual_mod_p(&hp, p);
        let max_res = resid.iter().copied().max().unwrap_or(0);
        let pf_exact = max_res == 0;
        if pf_exact {
            pf_ok += 1;
        }
        // Find all supersingular roots in F_p \ {0, 1}
        let mut ss_lams = Vec::new();
        let mut ord_lams = Vec::new();
        for lam in 2..p {
            if eval_poly_mod(&hp, lam, p) == 0 {
                ss_lams.push(lam);
            } else {
                ord_lams.push(lam);
            }
        }
        rng.shuffle(&mut ord_lams);
        let mut sample: Vec<u64> = ss_lams.clone();
        let target_n = (p as usize - 2).min(cfg.panel1a_max_curves_per_prime);
        for &lam in &ord_lams {
            if sample.len() >= target_n {
                break;
            }
            sample.push(lam);
        }
        let sign: i128 = if m.is_multiple_of(2) { 1 } else { -1 };
        let mut cong_ok = 0usize;
        let mut ss_match = 0usize;
        for &lam in &sample {
            let h_val = eval_poly_mod(&hp, lam, p);
            let t = legendre_trace(lam, p);
            let rhs = mod_signed(sign * (t as i128), p);
            if h_val == rhs {
                cong_ok += 1;
            }
            if (h_val == 0) == (t == 0) {
                ss_match += 1;
            }
        }
        tot_curves += sample.len();
        tot_cong += cong_ok;
        tot_ss_roots += ss_lams.len();
        tot_ss_matches += ss_match;
        rows.push(Panel1APrimeRow {
            p,
            deg_m: m,
            pf_ode_exact_zero: pf_exact,
            pf_max_residual: max_res,
            curves_checked: sample.len(),
            congruence_matches: cong_ok,
            ss_roots_found: ss_lams.len(),
            ss_exact_matches: ss_match,
        });
    }

    Panel1AResult {
        total_primes: rows.len(),
        pf_ode_exact_primes: pf_ok,
        total_curves_checked: tot_curves,
        total_congruence_matches: tot_cong,
        total_ss_roots: tot_ss_roots,
        total_ss_exact_matches: tot_ss_matches,
        rows,
    }
}

// ---------------- Panel 1B: Dwork p-Adic Hypergeometric Unit-Root Formula ----------------

#[derive(Clone, Debug)]
pub struct Panel1BPrimeRow {
    pub p: u64,
    pub curves_checked: usize,
    pub exact_mod_p2_matches: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1BResult {
    pub rows: Vec<Panel1BPrimeRow>,
    pub total_primes: usize,
    pub total_curves: usize,
    pub total_exact_mod_p2: usize,
}

/// Exact Dwork unit root `u_p(lambda) = (-1)^((p-1)/2) * F_2(lam_hat) / F_1(lam_hat^p) mod p^2`.
pub fn run_panel1b(cfg: &SeedsConfig) -> Panel1BResult {
    let mut rng = SplitMix64::new(cfg.s_p1b_dwork);
    let mut rows = Vec::new();
    let mut tot_curves = 0usize;
    let mut tot_ok = 0usize;

    for &p in &cfg.panel1b_primes {
        let p2 = p * p;
        let m = ((p - 1) / 2) as usize;
        let hp = hasse_poly_mod_p(p);

        // Precompute p-stripped factorial units mod p^2 up to 2*(m + m*p) = p^2 - 1
        let max_n = (p2 - 1) as usize;
        let mut fact_unit = vec![1u64; max_n + 1];
        for n in 1..=max_n {
            let mut v = n as u64;
            while v.is_multiple_of(p) {
                v /= p;
            }
            fact_unit[n] = mod_mul(fact_unit[n - 1], v, p2);
        }
        let inv16 = mod_inv(16, p2).unwrap();
        let mut inv16_pow = vec![1u64; (m + m * (p as usize)) + 1];
        for k in 1..inv16_pow.len() {
            inv16_pow[k] = mod_mul(inv16_pow[k - 1], inv16, p2);
        }

        // Precompute a_grid[i1 * (m+1) + i0] = (binom(2i, i)/4^i)^2 mod p^2 for 0 <= i0, i1 <= m
        let stride = m + 1;
        let mut a_grid = vec![0u64; stride * stride];
        for i1 in 0..=m {
            for i0 in 0..=m {
                let i = i0 + i1 * (p as usize);
                // By Kummer's theorem, v_p(binom(2i, i)) == 0 for 0 <= i0, i1 <= (p-1)/2
                let fi = fact_unit[i];
                let f2i = fact_unit[2 * i];
                let denom = mod_mul(fi, fi, p2);
                let binom = mod_mul(f2i, mod_inv(denom, p2).unwrap(), p2);
                let b2 = mod_mul(binom, binom, p2);
                a_grid[i1 * stride + i0] = mod_mul(b2, inv16_pow[i], p2);
            }
        }

        // Sample ordinary lambdas
        let mut ord_lams = Vec::new();
        for lam in 2..p {
            if eval_poly_mod(&hp, lam, p) != 0 {
                ord_lams.push(lam);
            }
        }
        rng.shuffle(&mut ord_lams);
        let take_n = ord_lams.len().min(cfg.panel1b_curves_per_prime);
        let sign = if m.is_multiple_of(2) { 1u64 } else { p2 - 1 };
        let mut ok = 0usize;

        for &lam in &ord_lams[..take_n] {
            let t = legendre_trace(lam, p);
            let lt = mod_pow(lam, p, p2); // Teichmuller lift mod p^2
            let lt_p = mod_pow(lt, p, p2); // == lt mod p^2

            // F_1(lt^p) mod p^2
            let mut f1 = 0u64;
            let mut pw = 1u64;
            for &a_val in a_grid.iter().take(m + 1) {
                f1 = mod_add(f1, mod_mul(a_val, pw, p2), p2);
                pw = mod_mul(pw, lt_p, p2);
            }
            // F_2(lt) mod p^2
            let mut f2 = 0u64;
            let mut pw1 = 1u64;
            for i1 in 0..=m {
                let mut inner = 0u64;
                let mut pw0 = 1u64;
                for i0 in 0..=m {
                    inner = mod_add(inner, mod_mul(a_grid[i1 * stride + i0], pw0, p2), p2);
                    pw0 = mod_mul(pw0, lt, p2);
                }
                f2 = mod_add(f2, mod_mul(inner, pw1, p2), p2);
                pw1 = mod_mul(pw1, lt_p, p2);
            }

            let u_p = mod_mul(mod_mul(sign, f2, p2), mod_inv(f1, p2).unwrap(), p2);
            let t_rec = mod_add(u_p, mod_mul(p, mod_inv(u_p, p2).unwrap(), p2), p2);
            let t_mod = mod_signed(t as i128, p2);
            if t_rec == t_mod {
                ok += 1;
            }
        }
        tot_curves += take_n;
        tot_ok += ok;
        rows.push(Panel1BPrimeRow {
            p,
            curves_checked: take_n,
            exact_mod_p2_matches: ok,
        });
    }

    Panel1BResult {
        total_primes: rows.len(),
        total_curves: tot_curves,
        total_exact_mod_p2: tot_ok,
        rows,
    }
}

// ---------------- Panel 1C: Weak Trace Trio t_E in {0, 1, 2} Live Solves ----------------

#[derive(Clone, Debug)]
pub struct WeakTrioRow {
    pub class_name: String,
    pub trace: i64,
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub cofactor: u64,
    pub embedding_k: u64,
    pub verified: bool,
    pub wall_ms: f64,
    pub detail_ops: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1CResult {
    pub rows: Vec<WeakTrioRow>,
    pub t0_total: usize,
    pub t0_verified: usize,
    pub t1_total: usize,
    pub t1_verified: usize,
    pub t2_total: usize,
    pub t2_verified: usize,
}

pub fn run_panel1c(cfg: &SeedsConfig) -> Panel1CResult {
    let mut rng_gen = SplitMix64::new(cfg.s_p1c_gen);
    let mut rng_tgt = SplitMix64::new(cfg.s_p1c_targets);
    let mut rows = Vec::new();

    // 1. t_E = 0 (Supersingular, k = 2, MOV in F_{p^2}*)
    let mut used_p0 = Vec::new();
    let mut t0_ok = 0usize;
    for &b in &cfg.panel1c_bits_per_class {
        let lo = 1u64 << (b - 1);
        let hi = (1u64 << b) - 1;
        let (p, r) = loop {
            let cand_r = lo + (rng_gen.gen_range((hi - lo) / 2) * 2) + 1;
            if is_prime(cand_r) {
                let cand_p = 4 * cand_r - 1;
                if cand_p % 4 == 3 && is_prime(cand_p) && !used_p0.contains(&cand_p) {
                    used_p0.push(cand_p);
                    break (cand_p, cand_r);
                }
            }
        };
        let curve = Curve { p, a: 1, b: 0 }; // y^2 = x^3 + x, j = 1728, #E = p + 1 = 4*r
        let k_emb = mult_order_mod_prime(p, r);
        assert_eq!(k_emb, 2);
        let g = loop {
            let p0 = curve.random_point(&mut rng_gen);
            let g0 = curve.mul(4, p0);
            if g0 != Point::Inf && curve.mul(r, g0) == Point::Inf {
                break g0;
            }
        };
        let secret = 2 + rng_tgt.gen_range(r - 3);
        let q = curve.mul(secret, g);

        let t_start = Instant::now();
        let mut solved = false;
        for u_shift in 1..20u64 {
            let v_pt = curve.mul(u_shift, g);
            if let (Some(alpha), Some(beta)) = (
                modified_tate_fp2(g, v_pt, r, &curve),
                modified_tate_fp2(q, v_pt, r, &curve),
            ) {
                if alpha != Fp2::ONE && alpha.pow(r, p) == Fp2::ONE && alpha.pow(secret, p) == beta {
                    if let Some(s_rec) = bsgs_fp2(alpha, beta, r, p) {
                        if s_rec == secret && curve.mul(s_rec, g) == q {
                            solved = true;
                            break;
                        }
                    }
                }
            }
        }
        let wall_ms = t_start.elapsed().as_secs_f64() * 1000.0;
        if solved {
            t0_ok += 1;
        }
        rows.push(WeakTrioRow {
            class_name: "t0_supersingular_mov_fp2".to_string(),
            trace: 0,
            bits: b,
            p,
            r,
            cofactor: 4,
            embedding_k: k_emb,
            verified: solved,
            wall_ms,
            detail_ops: (r as f64).sqrt().ceil() as u64,
        });
    }

    // 2. t_E = 1 (Anomalous, #E(F_p) = p prime, Smart Z/p^2 Z O(log p) attack)
    // Class-number-1 CM discriminants: D in {-11, -19, -43, -67}
    let cm_table: [(u64, i128); 4] = [
        (11, -32768),
        (19, -884736),
        (43, -884736000),
        (67, -147197952000),
    ];
    let mut used_p1 = Vec::new();
    let mut t1_ok = 0usize;
    for (idx, &b) in cfg.panel1c_bits_per_class.iter().enumerate() {
        let lo = 1u64 << (b - 1);
        let hi = (1u64 << b) - 1;
        let mut found_anom = None;
        'find_anom: for rot in 0..cm_table.len() {
            let (d_abs, j_signed) = cm_table[(idx + rot) % cm_table.len()];
            let v_lo = (((4.0 * lo as f64 - 1.0) / d_abs as f64).sqrt().ceil() as u64) | 1;
            let v_hi = (((4.0 * hi as f64 - 1.0) / d_abs as f64).sqrt().floor() as u64).max(v_lo + 2);
            let mut v = v_lo;
            while v <= v_hi {
                let cand_p = (1 + d_abs * v * v) / 4;
                if cand_p >= lo
                    && cand_p <= hi
                    && is_prime(cand_p)
                    && !used_p1.contains(&cand_p)
                {
                    let j_mod = mod_signed(j_signed, cand_p);
                    if j_mod != 0 && j_mod != 1728 % cand_p {
                        let c0 = Curve::from_j_invariant(cand_p, j_mod);
                        let qnr = first_qnr(cand_p);
                        let c1 = c0.quadratic_twist(qnr);
                        for c in [c0, c1] {
                            let pt = c.random_point(&mut rng_gen);
                            if c.mul(cand_p, pt) == Point::Inf {
                                used_p1.push(cand_p);
                                found_anom = Some((cand_p, c));
                                break 'find_anom;
                            }
                        }
                    }
                }
                v += 2;
            }
        }
        let (p, curve) = found_anom.unwrap_or_else(|| panic!("could not find anomalous curve for {}b", b));
        let g = curve.random_point(&mut rng_gen);
        let secret = 2 + rng_tgt.gen_range(p - 3);
        let q = curve.mul(secret, g);
        let t_start = Instant::now();
        let res = smart_anomalous_solve(&curve, g, q);
        let wall_ms = t_start.elapsed().as_secs_f64() * 1000.0;
        let (solved, ops) = match res {
            Some((s_rec, ops)) if s_rec == secret && curve.mul(s_rec, g) == q => (true, ops),
            _ => (false, 0),
        };
        if solved {
            t1_ok += 1;
        }
        rows.push(WeakTrioRow {
            class_name: "t1_anomalous_smart_zp2".to_string(),
            trace: 1,
            bits: b,
            p,
            r: p,
            cofactor: 1,
            embedding_k: 0, // additive group (Z/pZ,+), p | N
            verified: solved,
            wall_ms,
            detail_ops: ops,
        });
    }

    // 3. t_E = 2 (k = 1, p = 2r + 1 safe prime, direct reduced Tate pairing in F_p*)
    let mut used_p2 = Vec::new();
    let mut t2_ok = 0usize;
    for &b in &cfg.panel1c_bits_per_class {
        let lo = 1u64 << (b - 1);
        let hi = (1u64 << b) - 1;
        let (p, r) = loop {
            let cand_r = lo + (rng_gen.gen_range((hi - lo) / 2) * 2) + 1;
            if is_prime(cand_r) {
                let cand_p = 2 * cand_r + 1;
                if is_prime(cand_p) && !used_p2.contains(&cand_p) {
                    used_p2.push(cand_p);
                    break (cand_p, cand_r);
                }
            }
        };
        let qnr = first_qnr(p);
        let (curve, g) = 'find_t2: loop {
            let a = 1 + rng_gen.gen_range(p - 1);
            let b_c = 1 + rng_gen.gen_range(p - 1);
            let c0 = Curve { p, a, b: b_c };
            if !c0.is_nonsingular() {
                continue;
            }
            for c in [c0, c0.quadratic_twist(qnr)] {
                if let Some(g0) = c.has_exact_order_hr(2, r, &mut rng_gen) {
                    break 'find_t2 (c, g0);
                }
            }
        };
        let k_emb = mult_order_mod_prime(p, r);
        assert_eq!(k_emb, 1);
        let secret = 2 + rng_tgt.gen_range(r - 3);
        let q = curve.mul(secret, g);

        let t_start = Instant::now();
        let mut solved = false;
        for _ in 0..16 {
            let r_pt = curve.random_point(&mut rng_tgt);
            if curve.mul(2, r_pt) == Point::Inf {
                continue;
            }
            if let (Some(alpha), Some(beta)) = (
                reduced_tate_fp(g, r_pt, r, &curve, &mut rng_tgt),
                reduced_tate_fp(q, r_pt, r, &curve, &mut rng_tgt),
            ) {
                if alpha != 1 && mod_pow(alpha, r, p) == 1 && mod_pow(alpha, secret, p) == beta {
                    if let Some(s_rec) = bsgs_fp(alpha, beta, r, p) {
                        if s_rec == secret && curve.mul(s_rec, g) == q {
                            solved = true;
                            break;
                        }
                    }
                }
            }
        }
        let wall_ms = t_start.elapsed().as_secs_f64() * 1000.0;
        if solved {
            t2_ok += 1;
        }
        rows.push(WeakTrioRow {
            class_name: "t2_k1_tate_fp".to_string(),
            trace: 2,
            bits: b,
            p,
            r,
            cofactor: 2,
            embedding_k: k_emb,
            verified: solved,
            wall_ms,
            detail_ops: (r as f64).sqrt().ceil() as u64,
        });
    }

    let n_cls = cfg.panel1c_bits_per_class.len();
    Panel1CResult {
        rows,
        t0_total: n_cls,
        t0_verified: t0_ok,
        t1_total: n_cls,
        t1_verified: t1_ok,
        t2_total: n_cls,
        t2_verified: t2_ok,
    }
}

// ---------------- Panel 2: Exact Trace Cliff t_E in {-4,-3,-2,-1,3,4,5,6} ----------------

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub trace: i64,
    pub c_abs: u64,
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub cofactor: u64,
    pub a: u64,
    pub b: u64,
    pub k_emb: u64,
    pub k_lower_bound: u64,
    pub bound_holds: bool,
    pub k_over_r_minus_1: f64,
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub r2: f64,
    pub n: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2TraceSummary {
    pub trace: i64,
    pub c_abs: u64,
    pub cofactor: u64,
    pub count: usize,
    pub bound_holds_count: usize,
    pub median_k_ratio: f64,
    pub min_k: u64,
    pub max_k: u64,
    pub k_le_20_above_16b: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub rows: Vec<Panel2Row>,
    pub per_trace: Vec<Panel2TraceSummary>,
    pub total_curves: usize,
    pub bound_holds_total: usize,
    pub k_le_20_above_16b_total: usize,
    pub curves_above_16b_total: usize,
    pub median_k_ratio: f64,
    pub ols_log2k_vs_log2r: OlsFit,
}

pub fn median_f64(xs: &[f64]) -> f64 {
    let mut v = xs.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let e = ys[i] - (slope * xs[i] + intercept);
        sse += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = if n > 2 {
        (sse / ((n - 2) as f64 * sxx)).sqrt()
    } else {
        0.0
    };
    let t_crit = if n > 60 { 1.98 } else { 2.04 };
    OlsFit {
        slope,
        intercept,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        r2,
        n,
    }
}

/// Deterministic curve generator with exact trace `t_e`, subgroup prime `r` of exact bit-length `b`,
/// and parity-minimal cofactor `h = 1` (odd `t_e`) or `h = 2` (even `t_e`).
pub fn find_curve_with_trace(
    trace: i64,
    bits: u32,
    used_r: &mut Vec<u64>,
    rng: &mut SplitMix64,
) -> (Curve, u64, u64, Point) {
    let h: u64 = if trace.rem_euclid(2) == 1 { 1 } else { 2 };
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let (p, r) = loop {
        let cand_r = lo + (rng.gen_range((hi - lo) / 2) * 2) + 1;
        if is_prime(cand_r) && !used_r.contains(&cand_r) {
            let cand_p_i = (h as i64) * (cand_r as i64) + trace - 1;
            if cand_p_i > 11 && is_prime(cand_p_i as u64) {
                used_r.push(cand_r);
                break (cand_p_i as u64, cand_r);
            }
        }
    };
    let qnr = first_qnr(p);
    loop {
        let a = 1 + rng.gen_range(p - 1);
        let b_c = 1 + rng.gen_range(p - 1);
        let c0 = Curve { p, a, b: b_c };
        if !c0.is_nonsingular() {
            continue;
        }
        for c in [c0, c0.quadratic_twist(qnr)] {
            if let Some(g) = c.has_exact_order_hr(h, r, rng) {
                return (c, r, h, g);
            }
        }
    }
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Result {
    let mut rng = SplitMix64::new(cfg.s_p2_gen);
    let mut rows = Vec::new();
    let mut per_trace = Vec::new();
    let mut used_r = Vec::new();

    for &t in &cfg.panel2_traces {
        let c_abs = (t - 1).unsigned_abs();
        assert!(c_abs >= 2);
        let h: u64 = if t.rem_euclid(2) == 1 { 1 } else { 2 };
        let mut ratios = Vec::new();
        let mut min_k = u64::MAX;
        let mut max_k = 0u64;
        let mut bound_ok = 0usize;
        let mut small_above_16 = 0usize;

        for &b in &cfg.panel2_bits_per_trace {
            let (curve, r, cof, _g) = find_curve_with_trace(t, b, &mut used_r, &mut rng);
            assert_eq!(cof, h);
            let p_mod_r = curve.p % r;
            let tm1_mod_r = mod_signed((t - 1) as i128, r);
            assert_eq!(p_mod_r, tm1_mod_r);

            let k_emb = mult_order_mod_prime(curve.p, r);
            assert_eq!(k_emb, mult_order_mod_prime(tm1_mod_r, r));

            // Deterministic lower bound: k >= ceil(log_c(r - 1))
            let k_lb = ((r - 1) as f64).log(c_abs as f64).ceil() as u64;
            let holds = k_emb >= k_lb;
            if holds {
                bound_ok += 1;
            }
            if b > 16 && k_emb <= 20 {
                small_above_16 += 1;
            }
            min_k = min_k.min(k_emb);
            max_k = max_k.max(k_emb);
            let ratio = k_emb as f64 / (r - 1) as f64;
            ratios.push(ratio);
            rows.push(Panel2Row {
                trace: t,
                c_abs,
                bits: b,
                p: curve.p,
                r,
                cofactor: cof,
                a: curve.a,
                b: curve.b,
                k_emb,
                k_lower_bound: k_lb,
                bound_holds: holds,
                k_over_r_minus_1: ratio,
            });
        }
        per_trace.push(Panel2TraceSummary {
            trace: t,
            c_abs,
            cofactor: h,
            count: cfg.panel2_bits_per_trace.len(),
            bound_holds_count: bound_ok,
            median_k_ratio: median_f64(&ratios),
            min_k,
            max_k,
            k_le_20_above_16b: small_above_16,
        });
    }

    let all_ratios: Vec<f64> = rows.iter().map(|r| r.k_over_r_minus_1).collect();
    let xs: Vec<f64> = rows.iter().map(|r| (r.r as f64).log2()).collect();
    let ys: Vec<f64> = rows.iter().map(|r| (r.k_emb as f64).log2()).collect();
    let bound_holds_total = rows.iter().filter(|r| r.bound_holds).count();
    let curves_above_16b_total = rows.iter().filter(|r| r.bits > 16).count();
    let k_le_20_above_16b_total = rows.iter().filter(|r| r.bits > 16 && r.k_emb <= 20).count();

    Panel2Result {
        total_curves: rows.len(),
        bound_holds_total,
        k_le_20_above_16b_total,
        curves_above_16b_total,
        median_k_ratio: median_f64(&all_ratios),
        ols_log2k_vs_log2r: ols_fit(&xs, &ys),
        per_trace,
        rows,
    }
}

// ---------------- Panel 3: Near-Weak vs Generic Parity ----------------

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub group: String, // "near_weak" or "generic"
    pub subfamily: String,
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub cofactor: u64,
    pub trace: i64,
    pub j_inv: u64,
    pub j_dist_1728: u64,
    pub abs_t_over_sqrt_p: f64,
    pub m2_hits: usize,
    pub m2_trials: usize,
    pub m2_yield: f64,
    pub m2_expected: f64,
    pub pearson_kx: f64,
    pub mi_bits: f64,
    pub mi_null_mean: f64,
    pub mi_z: f64,
    pub fwht_max_norm: f64,
    pub fwht_null_mean: f64,
    pub fwht_z: f64,
    pub rho_verified: usize,
    pub rho_targets: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_norm: f64,
}

#[derive(Clone, Debug)]
pub struct WelchStat {
    pub metric: String,
    pub near_weak_mean: f64,
    pub near_weak_sd: f64,
    pub generic_mean: f64,
    pub generic_sd: f64,
    pub ratio_nw_over_gen: f64,
    pub welch_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub rows: Vec<Panel3CurveRow>,
    pub near_weak_curves: usize,
    pub generic_curves: usize,
    pub total_rho_solves: usize,
    pub total_rho_verified: usize,
    pub welch_stats: Vec<WelchStat>,
    pub max_abs_z: f64,
    pub rho_ratio_nw_over_gen: f64,
    pub m2_ratio_nw_over_gen: f64,
    pub near_j_median_abs_t_over_sqrt_p: f64,
}

fn mean_sd(xs: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let m = xs.iter().sum::<f64>() / n;
    let var = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0).max(1.0);
    (m, var.sqrt())
}

fn welch_compare(metric: &str, a: &[f64], b: &[f64]) -> WelchStat {
    let (ma, sa) = mean_sd(a);
    let (mb, sb) = mean_sd(b);
    let se = ((sa * sa) / a.len() as f64 + (sb * sb) / b.len() as f64).sqrt();
    let z = if se > 1e-12 { (ma - mb) / se } else { 0.0 };
    let ratio = if mb.abs() > 1e-12 { ma / mb } else { 1.0 };
    WelchStat {
        metric: metric.to_string(),
        near_weak_mean: ma,
        near_weak_sd: sa,
        generic_mean: mb,
        generic_sd: sb,
        ratio_nw_over_gen: ratio,
        welch_z: z,
    }
}

fn pearson_corr_kx(xs: &[u64]) -> f64 {
    let n = xs.len() as f64;
    let mk = 0.5 * (n + 1.0);
    let mx = xs.iter().map(|&v| v as f64).sum::<f64>() / n;
    let mut num = 0.0;
    let mut dk2 = 0.0;
    let mut dx2 = 0.0;
    for (i, &xv) in xs.iter().enumerate() {
        let dk = (i + 1) as f64 - mk;
        let dx = xv as f64 - mx;
        num += dk * dx;
        dk2 += dk * dk;
        dx2 += dx * dx;
    }
    if dk2 > 0.0 && dx2 > 0.0 {
        num / (dk2 * dx2).sqrt()
    } else {
        0.0
    }
}

fn mutual_info_binned(k_bins: &[usize], x_bins: &[usize], n_bins: usize) -> f64 {
    let n = k_bins.len();
    let mut joint = vec![0u32; n_bins * n_bins];
    let mut mk = vec![0u32; n_bins];
    let mut mx = vec![0u32; n_bins];
    for i in 0..n {
        let kb = k_bins[i];
        let xb = x_bins[i];
        joint[kb * n_bins + xb] += 1;
        mk[kb] += 1;
        mx[xb] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0;
    for kb in 0..n_bins {
        if mk[kb] == 0 {
            continue;
        }
        for xb in 0..n_bins {
            let c = joint[kb * n_bins + xb];
            if c == 0 {
                continue;
            }
            let p_kx = c as f64 / nf;
            let p_k = mk[kb] as f64 / nf;
            let p_x = mx[xb] as f64 / nf;
            mi += p_kx * (p_kx / (p_k * p_x)).log2();
        }
    }
    mi
}

fn fwht_max_nonconst_norm(bits: &[i32]) -> f64 {
    let n = bits.len();
    assert!(n.is_power_of_two());
    let mut a = bits.to_vec();
    let mut len = 1usize;
    while len < n {
        let step = len * 2;
        let mut i = 0;
        while i < n {
            for j in 0..len {
                let u = a[i + j];
                let v = a[i + j + len];
                a[i + j] = u + v;
                a[i + j + len] = u - v;
            }
            i += step;
        }
        len = step;
    }
    let max_abs = a[1..].iter().map(|&v| v.unsigned_abs()).max().unwrap_or(0);
    max_abs as f64 / (n as f64).sqrt()
}

/// Teske `W = 16` adding walk Pollard rho with Brent cycle detection, verifying `[k_rec]G == Q`.
pub fn pollard_rho_w16_brent(
    curve: &Curve,
    r: u64,
    g: Point,
    q: Point,
    width: usize,
    rng: &mut SplitMix64,
) -> (u64, u64, bool) {
    let mut total_steps = 0u64;
    for _restart in 0..16 {
        let mut step_pts = Vec::with_capacity(width);
        let mut step_a = Vec::with_capacity(width);
        let mut step_b = Vec::with_capacity(width);
        for _ in 0..width {
            let a = 1 + rng.gen_range(r - 1);
            let b = 1 + rng.gen_range(r - 1);
            let pt = curve.add(curve.mul(a, g), curve.mul(b, q));
            step_pts.push(pt);
            step_a.push(a);
            step_b.push(b);
        }

        let start_a = 1 + rng.gen_range(r - 1);
        let start_b = 1 + rng.gen_range(r - 1);
        let start_pt = curve.add(curve.mul(start_a, g), curve.mul(start_b, q));

        let step_fn = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (x as usize) % width,
            };
            (
                curve.add(pt, step_pts[idx]),
                mod_add(a, step_a[idx], r),
                mod_add(b, step_b[idx], r),
            )
        };

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (start_pt, start_a, start_b);
        let mut hare = step_fn(start_pt, start_a, start_b);
        total_steps += 1;

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power *= 2;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2);
            total_steps += 1;
            lam += 1;
        }

        // Check collision coefficients
        let da = mod_sub(tort.1, hare.1, r);
        let db = mod_sub(hare.2, tort.2, r);
        if db != 0 {
            if let Some(inv_db) = mod_inv(db, r) {
                let k_rec = mod_mul(da, inv_db, r);
                if curve.mul(k_rec, g) == q {
                    return (k_rec, total_steps, true);
                }
            }
        }
    }
    (0, total_steps, false)
}

fn find_near_j1728_curve(
    bits: u32,
    max_delta: u64,
    used_p: &mut Vec<u64>,
    rng: &mut SplitMix64,
) -> (Curve, u64, i64, u64, Point) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let mut cand_p = lo + (rng.gen_range((hi - lo) / 4) * 4);
        while cand_p % 4 != 3 {
            cand_p += 1;
        }
        if cand_p < lo || cand_p > hi || !is_prime(cand_p) || used_p.contains(&cand_p) {
            continue;
        }
        let qnr = first_qnr(cand_p);
        for delta in 1..=max_delta {
            let j_cand = mod_add(1728 % cand_p, delta, cand_p);
            if j_cand == 0 || j_cand == 1728 % cand_p {
                continue;
            }
            let c0 = Curve::from_j_invariant(cand_p, j_cand);
            for c in [c0, c0.quadratic_twist(qnr)] {
                let n = c.count_points_bsgs(rng);
                if is_prime(n) && bit_len(n) == bits {
                    let t = (cand_p as i64) + 1 - (n as i64);
                    // Exclude trivial weak traces {0, 1, 2}
                    if t != 0 && t != 1 && t != 2 {
                        let g = c.random_point(rng);
                        assert_eq!(c.mul(n, g), Point::Inf);
                        used_p.push(cand_p);
                        return (c, n, t, delta, g);
                    }
                }
            }
        }
    }
}

fn find_generic_mid_hasse_curve(
    bits: u32,
    used_p: &mut Vec<u64>,
    rng: &mut SplitMix64,
) -> (Curve, u64, i64, Point) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand_p = lo + (rng.gen_range((hi - lo) / 2) * 2) + 1;
        if !is_prime(cand_p) || used_p.contains(&cand_p) {
            continue;
        }
        let thresh = (cand_p as f64).sqrt() * 0.5;
        for _ in 0..32 {
            let a = 1 + rng.gen_range(cand_p - 1);
            let b_c = 1 + rng.gen_range(cand_p - 1);
            let c = Curve { p: cand_p, a, b: b_c };
            if !c.is_nonsingular() {
                continue;
            }
            let j = c.j_invariant();
            if j == 0 || j == 1728 % cand_p {
                continue;
            }
            let n = c.count_points_bsgs(rng);
            let t = (cand_p as i64) + 1 - (n as i64);
            if is_prime(n) && bit_len(n) == bits && (t.unsigned_abs() as f64) > thresh {
                let g = c.random_point(rng);
                assert_eq!(c.mul(n, g), Point::Inf);
                used_p.push(cand_p);
                return (c, n, t, g);
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn evaluate_panel3_curve(
    group: &str,
    subfamily: &str,
    bits: u32,
    curve: Curve,
    r: u64,
    cofactor: u64,
    trace: i64,
    j_dist_override: Option<u64>,
    g: Point,
    cfg: &SeedsConfig,
    rng_m2: &mut SplitMix64,
    rng_perm: &mut SplitMix64,
    rng_tgt: &mut SplitMix64,
    rng_rho: &mut SplitMix64,
) -> Panel3CurveRow {
    let p = curve.p;
    let j_inv = curve.j_invariant();
    let j_dist_1728 = j_dist_override.unwrap_or_else(|| {
        let d1 = mod_sub(j_inv, 1728 % p, p);
        let d2 = mod_sub(1728 % p, j_inv, p);
        d1.min(d2)
    });
    let abs_t_over_sqrt_p = trace.unsigned_abs() as f64 / (p as f64).sqrt();

    // 1. m = 2 small-x relation yield (16,384 random pairs in F x F where x(P) < floor(p/16))
    let bx = (p / cfg.m2_box_divisor).max(4);
    let mut fb = Vec::new();
    for x in 0..bx {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(curve.a, x, p), p), curve.b, p);
        if let Some(y) = mod_sqrt(rhs, p) {
            if y != 0 {
                let p1 = Point::Affine(x, y);
                if cofactor == 1 || curve.mul(r, p1) == Point::Inf {
                    fb.push(p1);
                    fb.push(Point::Affine(x, p - y));
                }
            }
        }
    }
    let mut m2_hits = 0usize;
    let fb_len = fb.len() as u64;
    for _ in 0..cfg.m2_trials_per_curve {
        let i1 = rng_m2.gen_range(fb_len) as usize;
        let i2 = rng_m2.gen_range(fb_len) as usize;
        let sum = curve.add(fb[i1], fb[i2]);
        if let Point::Affine(xs, _) = sum {
            if xs < bx {
                m2_hits += 1;
            }
        }
    }
    let m2_yield = m2_hits as f64 / cfg.m2_trials_per_curve as f64;
    let m2_expected = bx as f64 / p as f64;

    // 2. Coordinate pseudorandomness over k = 1..L (Pearson, MI vs 200-perm null, FWHT vs 200-perm null)
    let l_win = cfg.coord_window_len;
    let mut x_vals = Vec::with_capacity(l_win);
    let mut cur = g;
    for _ in 0..l_win {
        let xv = match cur {
            Point::Affine(x, _) => x,
            Point::Inf => 0,
        };
        x_vals.push(xv);
        cur = curve.add(cur, g);
    }
    let pearson_kx = pearson_corr_kx(&x_vals);

    let n_bins = cfg.mi_bins;
    let k_bins: Vec<usize> = (0..l_win).map(|i| (i * n_bins) / l_win).collect();
    let x_bins: Vec<usize> = x_vals
        .iter()
        .map(|&x| (((x as u128 * n_bins as u128) / p as u128) as usize).min(n_bins - 1))
        .collect();
    let mi_bits = mutual_info_binned(&k_bins, &x_bins, n_bins);

    let half_p = p / 2;
    let msb_bits: Vec<i32> = x_vals
        .iter()
        .map(|&x| if x >= half_p { 1 } else { -1 })
        .collect();
    let fwht_max_norm = fwht_max_nonconst_norm(&msb_bits);

    let mut perm_xb = x_bins.clone();
    let mut perm_msb = msb_bits.clone();
    let mut mi_null = Vec::with_capacity(cfg.perm_null_iters);
    let mut fwht_null = Vec::with_capacity(cfg.perm_null_iters);
    for _ in 0..cfg.perm_null_iters {
        rng_perm.shuffle(&mut perm_xb);
        mi_null.push(mutual_info_binned(&k_bins, &perm_xb, n_bins));
        rng_perm.shuffle(&mut perm_msb);
        fwht_null.push(fwht_max_nonconst_norm(&perm_msb));
    }
    let (mi_nm, mi_ns) = mean_sd(&mi_null);
    let mi_z = if mi_ns > 1e-12 {
        (mi_bits - mi_nm) / mi_ns
    } else {
        0.0
    };
    let (fw_nm, fw_ns) = mean_sd(&fwht_null);
    let fwht_z = if fw_ns > 1e-12 {
        (fwht_max_norm - fw_nm) / fw_ns
    } else {
        0.0
    };

    // 3. Cold W = 16 Pollard rho (2 targets/curve)
    let mut rho_ok = 0usize;
    let mut steps_sum = 0.0;
    let scale = (std::f64::consts::PI * r as f64 / 4.0).sqrt();
    for _ in 0..cfg.rho_targets_per_curve {
        let secret = 2 + rng_tgt.gen_range(r - 3);
        let q = curve.mul(secret, g);
        let (k_rec, steps, ok) = pollard_rho_w16_brent(&curve, r, g, q, cfg.rho_walk_width, rng_rho);
        if ok && k_rec == secret {
            rho_ok += 1;
        }
        steps_sum += steps as f64;
    }
    let rho_mean_steps = steps_sum / cfg.rho_targets_per_curve as f64;
    let rho_mean_norm = rho_mean_steps / scale;

    Panel3CurveRow {
        group: group.to_string(),
        subfamily: subfamily.to_string(),
        bits,
        p,
        r,
        cofactor,
        trace,
        j_inv,
        j_dist_1728,
        abs_t_over_sqrt_p,
        m2_hits,
        m2_trials: cfg.m2_trials_per_curve,
        m2_yield,
        m2_expected,
        pearson_kx,
        mi_bits,
        mi_null_mean: mi_nm,
        mi_z,
        fwht_max_norm,
        fwht_null_mean: fw_nm,
        fwht_z,
        rho_verified: rho_ok,
        rho_targets: cfg.rho_targets_per_curve,
        rho_mean_steps,
        rho_mean_norm,
    }
}

pub fn run_panel3(cfg: &SeedsConfig) -> Panel3Result {
    let mut rng_nw = SplitMix64::new(cfg.s_p3_nw_gen);
    let mut rng_gen = SplitMix64::new(cfg.s_p3_gen_gen);
    let mut rng_m2 = SplitMix64::new(cfg.s_p3_m2);
    let mut rng_perm = SplitMix64::new(cfg.s_p3_perm);
    let mut rng_tgt = SplitMix64::new(cfg.s_p3_rho_targets);
    let mut rng_rho = SplitMix64::new(cfg.s_p3_rho_walks);

    let mut rows = Vec::new();
    let mut used_r_nw = Vec::new();
    let mut used_p_j = Vec::new();
    let mut used_p_gen = Vec::new();

    // 4 near-weak subfamilies x 8 curves = 32 near-weak curves
    let trace_fams: [(&str, i64); 3] = [("trace_m1", -1), ("trace_p3", 3), ("trace_p4", 4)];
    for &(name, tr) in &trace_fams {
        for &b in &cfg.panel3_subfamily_bits {
            let (curve, r, cof, g) = find_curve_with_trace(tr, b, &mut used_r_nw, &mut rng_nw);
            rows.push(evaluate_panel3_curve(
                "near_weak",
                name,
                b,
                curve,
                r,
                cof,
                tr,
                None,
                g,
                cfg,
                &mut rng_m2,
                &mut rng_perm,
                &mut rng_tgt,
                &mut rng_rho,
            ));
        }
    }
    let mut near_j_ratios = Vec::new();
    for &b in &cfg.panel3_subfamily_bits {
        let (curve, r, tr, delta, g) =
            find_near_j1728_curve(b, cfg.near_j_max_delta, &mut used_p_j, &mut rng_nw);
        let row = evaluate_panel3_curve(
            "near_weak",
            "near_j_1728",
            b,
            curve,
            r,
            1,
            tr,
            Some(delta),
            g,
            cfg,
            &mut rng_m2,
            &mut rng_perm,
            &mut rng_tgt,
            &mut rng_rho,
        );
        near_j_ratios.push(row.abs_t_over_sqrt_p);
        rows.push(row);
    }

    // 32 matched generic mid-Hasse prime-order curves
    for _rep in 0..4 {
        for &b in &cfg.panel3_subfamily_bits {
            let (curve, r, tr, g) = find_generic_mid_hasse_curve(b, &mut used_p_gen, &mut rng_gen);
            rows.push(evaluate_panel3_curve(
                "generic",
                "generic_mid_hasse",
                b,
                curve,
                r,
                1,
                tr,
                None,
                g,
                cfg,
                &mut rng_m2,
                &mut rng_perm,
                &mut rng_tgt,
                &mut rng_rho,
            ));
        }
    }

    let nw: Vec<&Panel3CurveRow> = rows.iter().filter(|r| r.group == "near_weak").collect();
    let gn: Vec<&Panel3CurveRow> = rows.iter().filter(|r| r.group == "generic").collect();

    let w_m2 = welch_compare(
        "m2_yield",
        &nw.iter().map(|r| r.m2_yield).collect::<Vec<_>>(),
        &gn.iter().map(|r| r.m2_yield).collect::<Vec<_>>(),
    );
    let w_pear = welch_compare(
        "pearson_abs",
        &nw.iter().map(|r| r.pearson_kx.abs()).collect::<Vec<_>>(),
        &gn.iter().map(|r| r.pearson_kx.abs()).collect::<Vec<_>>(),
    );
    let w_mi = welch_compare(
        "mi_z",
        &nw.iter().map(|r| r.mi_z).collect::<Vec<_>>(),
        &gn.iter().map(|r| r.mi_z).collect::<Vec<_>>(),
    );
    let w_fwht = welch_compare(
        "fwht_z",
        &nw.iter().map(|r| r.fwht_z).collect::<Vec<_>>(),
        &gn.iter().map(|r| r.fwht_z).collect::<Vec<_>>(),
    );
    let w_rho = welch_compare(
        "rho_norm",
        &nw.iter().map(|r| r.rho_mean_norm).collect::<Vec<_>>(),
        &gn.iter().map(|r| r.rho_mean_norm).collect::<Vec<_>>(),
    );

    let m2_ratio = w_m2.ratio_nw_over_gen;
    let rho_ratio = w_rho.ratio_nw_over_gen;
    let welch_stats = vec![w_m2, w_pear, w_mi, w_fwht, w_rho];
    let max_abs_z = welch_stats
        .iter()
        .map(|w| w.welch_z.abs())
        .fold(0.0f64, f64::max);
    let total_rho_solves = rows.iter().map(|r| r.rho_targets).sum();
    let total_rho_verified = rows.iter().map(|r| r.rho_verified).sum();

    Panel3Result {
        near_weak_curves: nw.len(),
        generic_curves: gn.len(),
        total_rho_solves,
        total_rho_verified,
        welch_stats,
        max_abs_z,
        rho_ratio_nw_over_gen: rho_ratio,
        m2_ratio_nw_over_gen: m2_ratio,
        near_j_median_abs_t_over_sqrt_p: median_f64(&near_j_ratios),
        rows,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hasse_poly_and_picard_fuchs_small_primes() {
        for &p in &[5u64, 7, 11, 13, 17, 29, 37, 97, 251] {
            let hp = hasse_poly_mod_p(p);
            let resid = picard_fuchs_residual_mod_p(&hp, p);
            assert!(resid.iter().all(|&c| c == 0), "PF ODE failed for p={}", p);
            let m = (p - 1) / 2;
            let sign: i128 = if m.is_multiple_of(2) { 1 } else { -1 };
            for lam in 2..p.min(40) {
                let h_val = eval_poly_mod(&hp, lam, p);
                let t = legendre_trace(lam, p);
                assert_eq!(h_val, mod_signed(sign * t as i128, p));
                assert_eq!(h_val == 0, t == 0);
            }
        }
    }

    #[test]
    fn test_dwork_unit_root_mod_p2() {
        let mut cfg = SeedsConfig {
            study_id: "test".to_string(),
            master_seed: 1,
            s_p1a_legendre: 1,
            s_p1b_dwork: 42,
            s_p1c_gen: 1,
            s_p1c_targets: 1,
            s_p2_gen: 1,
            s_p3_nw_gen: 1,
            s_p3_gen_gen: 1,
            s_p3_m2: 1,
            s_p3_perm: 1,
            s_p3_rho_targets: 1,
            s_p3_rho_walks: 1,
            panel1a_primes: vec![29],
            panel1a_max_curves_per_prime: 20,
            panel1b_primes: vec![7, 11, 13, 29, 37],
            panel1b_curves_per_prime: 10,
            panel1c_bits_per_class: vec![14],
            panel2_traces: vec![3],
            panel2_bits_per_trace: vec![14],
            panel3_subfamily_bits: vec![14],
            m2_trials_per_curve: 64,
            m2_box_divisor: 16,
            coord_window_len: 64,
            mi_bins: 8,
            perm_null_iters: 10,
            rho_walk_width: 16,
            rho_targets_per_curve: 1,
            near_j_max_delta: 32,
        };
        let res = run_panel1b(&cfg);
        assert!(res.total_curves >= 30);
        assert_eq!(res.total_curves, res.total_exact_mod_p2);
        cfg.panel1c_bits_per_class = vec![14, 15];
        let res1c = run_panel1c(&cfg);
        assert_eq!(res1c.t0_verified, 2);
        assert_eq!(res1c.t1_verified, 2);
        assert_eq!(res1c.t2_verified, 2);
    }

    #[test]
    fn test_rcb_complete_addition_matches_affine() {
        let p = 1009u64;
        let curve = Curve { p, a: 7, b: 19 };
        let mut rng = SplitMix64::new(999);
        let g = curve.random_point(&mut rng);
        let q = curve.random_point(&mut rng);
        let aff = curve.add(g, q);
        let (x1, y1) = match g {
            Point::Affine(x, y) => (x, y),
            _ => unreachable!(),
        };
        let (x2, y2) = match q {
            Point::Affine(x, y) => (x, y),
            _ => unreachable!(),
        };
        let res = rcb_add_mod(
            ProjMod { x: x1, y: y1, z: 1 },
            ProjMod { x: x2, y: y2, z: 1 },
            curve.a,
            mod_mul(3, curve.b, p),
            p,
        );
        let inv_z = mod_inv(res.z, p).unwrap();
        let proj_aff = Point::Affine(mod_mul(res.x, inv_z, p), mod_mul(res.y, inv_z, p));
        assert_eq!(aff, proj_aff);
    }

    #[test]
    fn test_trace_cliff_lower_bound_and_rho() {
        let mut rng = SplitMix64::new(777);
        let mut used = Vec::new();
        for &tr in &[-4i64, -1, 3, 6] {
            let (curve, r, cof, g) = find_curve_with_trace(tr, 14, &mut used, &mut rng);
            assert_eq!(curve.mul(r, g), Point::Inf);
            let k = mult_order_mod_prime(curve.p, r);
            let c = (tr - 1).unsigned_abs();
            let lb = ((r - 1) as f64).log(c as f64).ceil() as u64;
            assert!(k >= lb);
            if cof == 1 {
                let s = 1234 % (r - 2) + 1;
                let q = curve.mul(s, g);
                let (k_rec, _, ok) = pollard_rho_w16_brent(&curve, r, g, q, 16, &mut rng);
                assert!(ok && k_rec == s);
            }
        }
    }

    #[test]
    fn test_bsgs_point_counter_matches_exact_small() {
        let mut rng = SplitMix64::new(12345);
        for &p in &[251u64, 509, 1009, 2003] {
            let c = Curve { p, a: 3, b: 17 };
            let mut exact = 1u64;
            for x in 0..p {
                let rhs = mod_add(mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(3, x, p), p), 17, p);
                exact = (exact as i64 + 1 + legendre(rhs, p) as i64) as u64;
            }
            assert_eq!(c.count_points_bsgs(&mut rng), exact);
        }
    }

    #[test]
    fn test_fwht_parseval_and_constant() {
        let v = vec![1i32; 64];
        assert!((fwht_max_nonconst_norm(&v) - 0.0).abs() < 1e-12);
        let mut alt = Vec::with_capacity(64);
        for i in 0..64 {
            alt.push(if i % 2 == 0 { 1 } else { -1 });
        }
        assert!((fwht_max_nonconst_norm(&alt) - 8.0).abs() < 1e-12);
    }
}
