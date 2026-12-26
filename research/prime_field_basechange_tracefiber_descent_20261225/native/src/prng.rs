#![forbid(unsafe_code)]

use std::collections::BTreeMap;

/// Deterministic splitmix64-v1 PRNG matching SEEDS.json.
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
    pub fn next_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        for _ in 0..1024 {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
        self.next_u64() % bound
    }
}

/// Minimal zero-dependency JSON value for parsing SEEDS.json.
#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool,
    Num(f64),
    Int(i64),
    Str,
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
}

impl JsonVal {
    pub fn parse(input: &str) -> Result<Self, String> {
        let mut p = JsonParser {
            bytes: input.as_bytes(),
            pos: 0,
        };
        let v = p.parse_val()?;
        p.skip_ws();
        if p.pos != p.bytes.len() {
            return Err(format!("trailing JSON bytes at {}", p.pos));
        }
        Ok(v)
    }

    pub fn get(&self, key: &str) -> Result<&JsonVal, String> {
        match self {
            JsonVal::Obj(m) => m
                .get(key)
                .ok_or_else(|| format!("missing JSON key '{key}'")),
            _ => Err(format!("expected JSON object for key '{key}'")),
        }
    }

    pub fn as_u64(&self) -> Result<u64, String> {
        match self {
            JsonVal::Int(i) if *i >= 0 => Ok(*i as u64),
            JsonVal::Num(f) if *f >= 0.0 => Ok(*f as u64),
            _ => Err(format!("expected u64, got {self:?}")),
        }
    }

    pub fn as_usize(&self) -> Result<usize, String> {
        self.as_u64().map(|v| v as usize)
    }

    pub fn as_f64(&self) -> Result<f64, String> {
        match self {
            JsonVal::Int(i) => Ok(*i as f64),
            JsonVal::Num(f) => Ok(*f),
            _ => Err(format!("expected f64, got {self:?}")),
        }
    }

    pub fn as_u64_vec(&self) -> Result<Vec<u64>, String> {
        match self {
            JsonVal::Arr(xs) => xs.iter().map(JsonVal::as_u64).collect(),
            _ => Err(format!("expected JSON array, got {self:?}")),
        }
    }

    pub fn as_usize_vec(&self) -> Result<Vec<usize>, String> {
        match self {
            JsonVal::Arr(xs) => xs.iter().map(JsonVal::as_usize).collect(),
            _ => Err(format!("expected JSON array, got {self:?}")),
        }
    }

    pub fn as_obj(&self) -> Result<&BTreeMap<String, JsonVal>, String> {
        match self {
            JsonVal::Obj(m) => Ok(m),
            _ => Err(format!("expected JSON object, got {self:?}")),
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

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.pos).copied()
    }

    fn parse_val(&mut self) -> Result<JsonVal, String> {
        self.skip_ws();
        match self.peek() {
            Some(b'{') => self.parse_obj(),
            Some(b'[') => self.parse_arr(),
            Some(b'"') => {
                let _ = self.parse_str()?;
                Ok(JsonVal::Str)
            }
            Some(b't') => {
                self.expect_lit(b"true")?;
                Ok(JsonVal::Bool)
            }
            Some(b'f') => {
                self.expect_lit(b"false")?;
                Ok(JsonVal::Bool)
            }
            Some(b'n') => {
                self.expect_lit(b"null")?;
                Ok(JsonVal::Null)
            }
            Some(c) if c == b'-' || c.is_ascii_digit() => self.parse_num(),
            other => Err(format!("unexpected byte {other:?} at {}", self.pos)),
        }
    }

    fn expect_lit(&mut self, lit: &[u8]) -> Result<(), String> {
        if self.bytes[self.pos..].starts_with(lit) {
            self.pos += lit.len();
            Ok(())
        } else {
            Err(format!("expected literal at {}", self.pos))
        }
    }

    fn parse_str(&mut self) -> Result<String, String> {
        if self.peek() != Some(b'"') {
            return Err(format!("expected '\"' at {}", self.pos));
        }
        self.pos += 1;
        let mut s = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            self.pos += 1;
            if b == b'"' {
                return Ok(s);
            } else if b == b'\\' {
                if self.pos >= self.bytes.len() {
                    return Err("unterminated escape".to_string());
                }
                let e = self.bytes[self.pos];
                self.pos += 1;
                match e {
                    b'"' => s.push('"'),
                    b'\\' => s.push('\\'),
                    b'/' => s.push('/'),
                    b'n' => s.push('\n'),
                    b'r' => s.push('\r'),
                    b't' => s.push('\t'),
                    _ => return Err(format!("unsupported escape \\{}", e as char)),
                }
            } else {
                s.push(b as char);
            }
        }
        Err("unterminated string".to_string())
    }

    fn parse_num(&mut self) -> Result<JsonVal, String> {
        let start = self.pos;
        if self.peek() == Some(b'-') {
            self.pos += 1;
        }
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        let mut is_float = false;
        if self.peek() == Some(b'.') {
            is_float = true;
            self.pos += 1;
            while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_digit() {
                self.pos += 1;
            }
        }
        if matches!(self.peek(), Some(b'e' | b'E')) {
            is_float = true;
            self.pos += 1;
            if matches!(self.peek(), Some(b'+' | b'-')) {
                self.pos += 1;
            }
            while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_digit() {
                self.pos += 1;
            }
        }
        let slice = std::str::from_utf8(&self.bytes[start..self.pos])
            .map_err(|e| e.to_string())?;
        if is_float {
            slice
                .parse::<f64>()
                .map(JsonVal::Num)
                .map_err(|e| e.to_string())
        } else {
            slice
                .parse::<i64>()
                .map(JsonVal::Int)
                .map_err(|e| e.to_string())
        }
    }

    fn parse_arr(&mut self) -> Result<JsonVal, String> {
        self.pos += 1; // '['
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
                other => return Err(format!("expected ',' or ']', got {other:?}")),
            }
        }
    }

    fn parse_obj(&mut self) -> Result<JsonVal, String> {
        self.pos += 1; // '{'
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
            if self.peek() != Some(b':') {
                return Err(format!("expected ':' at {}", self.pos));
            }
            self.pos += 1;
            let v = self.parse_val()?;
            map.insert(k, v);
            self.skip_ws();
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b'}') => {
                    self.pos += 1;
                    return Ok(JsonVal::Obj(map));
                }
                other => return Err(format!("expected ',' or '}}', got {other:?}")),
            }
        }
    }
}

/// Parsed SEEDS.json manifest for Wave 56C.
#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub stream_curve_gen_generic: u64,
    pub stream_curve_gen_j0: u64,
    pub stream_trace_id_points: u64,
    pub stream_conservation_line_fb: u64,
    pub stream_conservation_triples: u64,
    pub stream_conservation_targets: u64,
    pub stream_yield_random_fb: u64,
    pub stream_yield_targets: u64,
    pub stream_pos_control_curves: u64,
    pub stream_pos_control_targets: u64,
    pub stream_basechange_curves: u64,
    pub stream_basechange_targets: u64,
    pub stream_e2e_targets: u64,
    pub stream_e2e_walks: u64,

    pub schedule_generic: Vec<u32>,
    pub schedule_j0: Vec<u32>,

    pub trace_id_random_points_per_curve: usize,
    pub conservation_fb_size: usize,
    pub conservation_m3_triples_per_curve: usize,
    pub conservation_planted_targets: usize,
    pub conservation_random_targets: usize,
    pub yield_fb_size_small: usize,
    pub yield_fb_size_large: usize,
    pub yield_targets_per_curve: usize,

    pub pos_control_primes: Vec<u64>,
    pub pos_control_targets_per_prime: usize,
    pub basechange_msolve_primes: Vec<u64>,
    pub basechange_msolve_fb_sizes: Vec<usize>,
    pub e2e_curves_per_bit: BTreeMap<u32, usize>,
    pub e2e_rho_walk_width: usize,
    pub e2e_ic_fb_scale: f64,
    pub e2e_ic_extra_relations: usize,
}

impl SeedsConfig {
    pub fn from_json_str(s: &str) -> Result<Self, String> {
        let root = JsonVal::parse(s)?;
        let st = root.get("streams")?;
        let sched = root.get("panel1_bit_schedule")?;
        let p1 = root.get("panel1_params")?;
        let p2 = root.get("panel2_params")?;
        let mut e2e_map = BTreeMap::new();
        for (k, v) in p2.get("e2e_curves_per_bit")?.as_obj()? {
            let bits: u32 = k.parse().map_err(|e| format!("bad bit key {k}: {e}"))?;
            e2e_map.insert(bits, v.as_usize()?);
        }
        Ok(Self {
            stream_curve_gen_generic: st.get("panel1_curve_gen_generic")?.as_u64()?,
            stream_curve_gen_j0: st.get("panel1_curve_gen_j0")?.as_u64()?,
            stream_trace_id_points: st.get("panel1_trace_id_points")?.as_u64()?,
            stream_conservation_line_fb: st.get("panel1_conservation_line_fb")?.as_u64()?,
            stream_conservation_triples: st.get("panel1_conservation_triples")?.as_u64()?,
            stream_conservation_targets: st.get("panel1_conservation_targets")?.as_u64()?,
            stream_yield_random_fb: st.get("panel1_yield_random_fb")?.as_u64()?,
            stream_yield_targets: st.get("panel1_yield_targets")?.as_u64()?,
            stream_pos_control_curves: st.get("panel2_pos_control_curves")?.as_u64()?,
            stream_pos_control_targets: st.get("panel2_pos_control_targets")?.as_u64()?,
            stream_basechange_curves: st.get("panel2_basechange_curves")?.as_u64()?,
            stream_basechange_targets: st.get("panel2_basechange_targets")?.as_u64()?,
            stream_e2e_targets: st.get("panel2_e2e_targets")?.as_u64()?,
            stream_e2e_walks: st.get("panel2_e2e_walks")?.as_u64()?,
            schedule_generic: sched
                .get("generic")?
                .as_u64_vec()?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            schedule_j0: sched
                .get("j0")?
                .as_u64_vec()?
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            trace_id_random_points_per_curve: p1
                .get("trace_id_random_points_per_curve")?
                .as_usize()?,
            conservation_fb_size: p1.get("conservation_fb_size")?.as_usize()?,
            conservation_m3_triples_per_curve: p1
                .get("conservation_m3_triples_per_curve")?
                .as_usize()?,
            conservation_planted_targets: p1.get("conservation_planted_targets")?.as_usize()?,
            conservation_random_targets: p1.get("conservation_random_targets")?.as_usize()?,
            yield_fb_size_small: p1.get("yield_fb_size_small")?.as_usize()?,
            yield_fb_size_large: p1.get("yield_fb_size_large")?.as_usize()?,
            yield_targets_per_curve: p1.get("yield_targets_per_curve")?.as_usize()?,
            pos_control_primes: p2.get("pos_control_primes")?.as_u64_vec()?,
            pos_control_targets_per_prime: p2.get("pos_control_targets_per_prime")?.as_usize()?,
            basechange_msolve_primes: p2.get("basechange_msolve_primes")?.as_u64_vec()?,
            basechange_msolve_fb_sizes: p2.get("basechange_msolve_fb_sizes")?.as_usize_vec()?,
            e2e_curves_per_bit: e2e_map,
            e2e_rho_walk_width: p2.get("e2e_rho_walk_width")?.as_usize()?,
            e2e_ic_fb_scale: p2.get("e2e_ic_fb_scale")?.as_f64()?,
            e2e_ic_extra_relations: p2.get("e2e_ic_extra_relations")?.as_usize()?,
        })
    }
}
