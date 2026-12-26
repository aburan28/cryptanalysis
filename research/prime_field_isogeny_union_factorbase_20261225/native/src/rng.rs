#![forbid(unsafe_code)]

use std::collections::BTreeMap;

/// Deterministic SplitMix64 PRNG matching SEEDS.json (`splitmix64-v1`).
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
    pub fn gen_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        if upper == 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }

    #[inline]
    pub fn gen_nonzero(&mut self, modulus: u64) -> u64 {
        debug_assert!(modulus > 1);
        1 + self.gen_range(modulus - 1)
    }
}

/// Minimal zero-dependency JSON AST for parsing `SEEDS.json`.
#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool(bool),
    Num(i64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
}

impl JsonVal {
    pub fn parse(src: &str) -> Result<Self, String> {
        let mut p = Parser {
            bytes: src.as_bytes(),
            pos: 0,
        };
        let val = p.parse_val()?;
        p.skip_ws();
        if p.pos != p.bytes.len() {
            return Err(format!("trailing bytes at {}", p.pos));
        }
        Ok(val)
    }

    pub fn get(&self, key: &str) -> Result<&JsonVal, String> {
        match self {
            JsonVal::Obj(m) => m
                .get(key)
                .ok_or_else(|| format!("missing JSON key '{key}'")),
            _ => Err(format!("expected object when accessing '{key}'")),
        }
    }

    pub fn as_u64(&self) -> Result<u64, String> {
        match self {
            JsonVal::Num(n) if *n >= 0 => Ok(*n as u64),
            _ => Err("expected non-negative integer".to_string()),
        }
    }

    pub fn as_usize(&self) -> Result<usize, String> {
        self.as_u64().map(|v| v as usize)
    }

    pub fn as_u64_vec(&self) -> Result<Vec<u64>, String> {
        match self {
            JsonVal::Arr(a) => a.iter().map(JsonVal::as_u64).collect(),
            _ => Err("expected array of u64".to_string()),
        }
    }

    pub fn as_usize_vec(&self) -> Result<Vec<usize>, String> {
        match self {
            JsonVal::Arr(a) => a.iter().map(JsonVal::as_usize).collect(),
            _ => Err("expected array of usize".to_string()),
        }
    }

    pub fn as_u32_vec(&self) -> Result<Vec<u32>, String> {
        match self {
            JsonVal::Arr(a) => a.iter().map(|v| v.as_u64().map(|x| x as u32)).collect(),
            _ => Err("expected array of u32".to_string()),
        }
    }

    pub fn as_obj(&self) -> Result<&BTreeMap<String, JsonVal>, String> {
        match self {
            JsonVal::Obj(m) => Ok(m),
            _ => Err("expected JSON object".to_string()),
        }
    }
}

struct Parser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> Parser<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.pos).copied()
    }

    fn parse_val(&mut self) -> Result<JsonVal, String> {
        self.skip_ws();
        match self.peek() {
            Some(b'{') => self.parse_obj(),
            Some(b'[') => self.parse_arr(),
            Some(b'"') => self.parse_str().map(JsonVal::Str),
            Some(b't') => {
                self.expect_bytes(b"true")?;
                Ok(JsonVal::Bool(true))
            }
            Some(b'f') => {
                self.expect_bytes(b"false")?;
                Ok(JsonVal::Bool(false))
            }
            Some(b'n') => {
                self.expect_bytes(b"null")?;
                Ok(JsonVal::Null)
            }
            Some(c) if c == b'-' || c.is_ascii_digit() => self.parse_int(),
            other => Err(format!("unexpected token {:?} at {}", other, self.pos)),
        }
    }

    fn expect_bytes(&mut self, lit: &[u8]) -> Result<(), String> {
        if self.bytes[self.pos..].starts_with(lit) {
            self.pos += lit.len();
            Ok(())
        } else {
            Err(format!("expected literal at {}", self.pos))
        }
    }

    fn parse_str(&mut self) -> Result<String, String> {
        self.expect_bytes(b"\"")?;
        let mut out = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            self.pos += 1;
            if b == b'"' {
                return Ok(out);
            }
            if b == b'\\' {
                if self.pos >= self.bytes.len() {
                    return Err("unterminated escape".to_string());
                }
                let esc = self.bytes[self.pos];
                self.pos += 1;
                match esc {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'n' => out.push('\n'),
                    b't' => out.push('\t'),
                    b'r' => out.push('\r'),
                    other => out.push(other as char),
                }
            } else {
                out.push(b as char);
            }
        }
        Err("unterminated string".to_string())
    }

    fn parse_int(&mut self) -> Result<JsonVal, String> {
        let start = self.pos;
        if self.peek() == Some(b'-') {
            self.pos += 1;
        }
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos])
            .map_err(|e| format!("utf8 err: {e}"))?;
        let n = s
            .parse::<i64>()
            .map_err(|e| format!("int parse err '{s}': {e}"))?;
        Ok(JsonVal::Num(n))
    }

    fn parse_arr(&mut self) -> Result<JsonVal, String> {
        self.expect_bytes(b"[")?;
        let mut out = Vec::new();
        self.skip_ws();
        if self.peek() == Some(b']') {
            self.pos += 1;
            return Ok(JsonVal::Arr(out));
        }
        loop {
            out.push(self.parse_val()?);
            self.skip_ws();
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b']') => {
                    self.pos += 1;
                    return Ok(JsonVal::Arr(out));
                }
                other => return Err(format!("expected , or ] in array, got {:?}", other)),
            }
        }
    }

    fn parse_obj(&mut self) -> Result<JsonVal, String> {
        self.expect_bytes(b"{")?;
        let mut map = BTreeMap::new();
        self.skip_ws();
        if self.peek() == Some(b'}') {
            self.pos += 1;
            return Ok(JsonVal::Obj(map));
        }
        loop {
            self.skip_ws();
            let k = self.parse_str()?;
            self.skip_ws();
            self.expect_bytes(b":")?;
            let v = self.parse_val()?;
            map.insert(k, v);
            self.skip_ws();
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b'}') => {
                    self.pos += 1;
                    return Ok(JsonVal::Obj(map));
                }
                other => return Err(format!("expected , or }} in object, got {:?}", other)),
            }
        }
    }
}

/// Parsed immutable experiment configuration from `SEEDS.json`.
#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub stream_curve_gen: u64,
    pub stream_panel1_hom: u64,
    pub stream_panel1b_planted: u64,
    pub stream_panel2a_overlap: u64,
    pub stream_panel2b_pushforward: u64,
    pub stream_panel2c_targets: u64,
    pub stream_panel2c_ic: u64,
    pub stream_panel2c_rho: u64,
    pub stream_panel3_curves: u64,
    pub stream_panel3_targets: u64,
    pub curve_bits: Vec<u32>,
    pub required_split_primes: Vec<u64>,
    pub k_max: usize,
    pub k_values: Vec<usize>,
    pub panel1_degrees: Vec<u64>,
    pub panel1_pairs_per_curve_deg: usize,
    pub panel1b_planted_per_curve: usize,
    pub panel1b_weak_base_pairs: usize,
    pub fb_pairs_by_bits: BTreeMap<u32, usize>,
    pub pushforward_trials_per_curve: usize,
    pub targets_per_curve: usize,
    pub rho_walk_width: usize,
    pub relation_margin: usize,
    pub inv_weight_ops30: u64,
    pub panel3_primes: Vec<u64>,
    pub panel3_degrees: Vec<u64>,
    pub panel3_fb_size: usize,
    pub panel3_targets_per_pair: usize,
    pub panel3_timeout_s: u64,
}

impl SeedsConfig {
    pub fn from_json_str(src: &str) -> Result<Self, String> {
        let root = JsonVal::parse(src)?;
        let streams = root.get("streams")?;
        let ladder = root.get("curve_ladder")?;
        let p1 = root.get("panel1_params")?;
        let p2 = root.get("panel2_params")?;
        let p3 = root.get("panel3_params")?;

        let mut fb_pairs_by_bits = BTreeMap::new();
        for (k, v) in p2.get("fb_pairs_by_bits")?.as_obj()? {
            let b: u32 = k.parse().map_err(|e| format!("bad bit key {k}: {e}"))?;
            fb_pairs_by_bits.insert(b, v.as_usize()?);
        }

        Ok(Self {
            master_seed: root.get("master_seed")?.as_u64()?,
            stream_curve_gen: streams.get("curve_generation")?.as_u64()?,
            stream_panel1_hom: streams.get("panel1_homomorphism_pairs")?.as_u64()?,
            stream_panel1b_planted: streams.get("panel1b_planted_weak")?.as_u64()?,
            stream_panel2a_overlap: streams.get("panel2a_overlap")?.as_u64()?,
            stream_panel2b_pushforward: streams.get("panel2b_pushforward")?.as_u64()?,
            stream_panel2c_targets: streams.get("panel2c_targets")?.as_u64()?,
            stream_panel2c_ic: streams.get("panel2c_ic_walks")?.as_u64()?,
            stream_panel2c_rho: streams.get("panel2c_rho_walks")?.as_u64()?,
            stream_panel3_curves: streams.get("panel3_curves")?.as_u64()?,
            stream_panel3_targets: streams.get("panel3_targets")?.as_u64()?,
            curve_bits: ladder.get("bits")?.as_u32_vec()?,
            required_split_primes: ladder.get("required_split_primes")?.as_u64_vec()?,
            k_max: ladder.get("neighbor_count_k_max")?.as_usize()?,
            k_values: ladder.get("k_values")?.as_usize_vec()?,
            panel1_degrees: p1.get("degrees")?.as_u64_vec()?,
            panel1_pairs_per_curve_deg: p1.get("pairs_per_curve_degree")?.as_usize()?,
            panel1b_planted_per_curve: p1.get("planted_hits_per_curve")?.as_usize()?,
            panel1b_weak_base_pairs: p1.get("planted_weak_base_pairs")?.as_usize()?,
            fb_pairs_by_bits,
            pushforward_trials_per_curve: p2.get("pushforward_trials_per_curve")?.as_usize()?,
            targets_per_curve: p2.get("targets_per_curve")?.as_usize()?,
            rho_walk_width: p2.get("rho_walk_width")?.as_usize()?,
            relation_margin: p2.get("relation_margin")?.as_usize()?,
            inv_weight_ops30: p2.get("inversion_weight_ops30")?.as_u64()?,
            panel3_primes: p3.get("primes")?.as_u64_vec()?,
            panel3_degrees: p3.get("degrees")?.as_u64_vec()?,
            panel3_fb_size: p3.get("fb_size")?.as_usize()?,
            panel3_targets_per_pair: p3.get("targets_per_pair")?.as_usize()?,
            panel3_timeout_s: p3.get("msolve_timeout_s")?.as_u64()?,
        })
    }
}
