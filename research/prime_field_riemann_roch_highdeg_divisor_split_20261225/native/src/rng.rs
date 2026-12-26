#![forbid(unsafe_code)]

use std::collections::BTreeMap;

/// Deterministic SplitMix64 PRNG (zero external dependencies).
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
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
        // Rejection sampling for exact uniformity.
        let threshold = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < threshold {
                return v % bound;
            }
        }
    }

    pub fn gen_usize(&mut self, bound: usize) -> usize {
        self.gen_range(bound as u64) as usize
    }
}

/// Minimal zero-dependency JSON AST for parsing frozen `SEEDS.json`.
#[derive(Clone, Debug)]
pub enum JsonVal {
    Num(f64),
    Str,
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
    Bool,
    Null,
}

impl JsonVal {
    pub fn parse(src: &str) -> Result<Self, String> {
        let bytes = src.as_bytes();
        let mut pos = 0;
        let val = parse_val(bytes, &mut pos)?;
        skip_ws(bytes, &mut pos);
        if pos != bytes.len() {
            return Err(format!("trailing bytes at {pos}"));
        }
        Ok(val)
    }

    pub fn get(&self, key: &str) -> &JsonVal {
        match self {
            JsonVal::Obj(m) => m.get(key).unwrap_or_else(|| panic!("missing key {key}")),
            _ => panic!("expected object when accessing {key}"),
        }
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Num(x) => *x as u64,
            _ => panic!("expected number"),
        }
    }

    pub fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }

    pub fn as_f64(&self) -> f64 {
        match self {
            JsonVal::Num(x) => *x,
            _ => panic!("expected f64"),
        }
    }

    pub fn as_u64_vec(&self) -> Vec<u64> {
        match self {
            JsonVal::Arr(v) => v.iter().map(JsonVal::as_u64).collect(),
            _ => panic!("expected array"),
        }
    }

    pub fn as_usize_vec(&self) -> Vec<usize> {
        match self {
            JsonVal::Arr(v) => v.iter().map(JsonVal::as_usize).collect(),
            _ => panic!("expected array"),
        }
    }
}

fn skip_ws(b: &[u8], pos: &mut usize) {
    while *pos < b.len() && matches!(b[*pos], b' ' | b'\n' | b'\r' | b'\t') {
        *pos += 1;
    }
}

fn parse_val(b: &[u8], pos: &mut usize) -> Result<JsonVal, String> {
    skip_ws(b, pos);
    if *pos >= b.len() {
        return Err("unexpected EOF".into());
    }
    match b[*pos] {
        b'{' => parse_obj(b, pos),
        b'[' => parse_arr(b, pos),
        b'"' => parse_str(b, pos).map(|_| JsonVal::Str),
        b't' => {
            *pos += 4;
            Ok(JsonVal::Bool)
        }
        b'f' => {
            *pos += 5;
            Ok(JsonVal::Bool)
        }
        b'n' => {
            *pos += 4;
            Ok(JsonVal::Null)
        }
        _ => parse_num(b, pos),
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
        if c == b'\\' && *pos < b.len() {
            let esc = b[*pos];
            *pos += 1;
            out.push(esc as char);
        } else {
            out.push(c as char);
        }
    }
    Err("unterminated string".into())
}

fn parse_num(b: &[u8], pos: &mut usize) -> Result<JsonVal, String> {
    let start = *pos;
    while *pos < b.len()
        && matches!(
            b[*pos],
            b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E'
        )
    {
        *pos += 1;
    }
    let s = std::str::from_utf8(&b[start..*pos]).map_err(|e| e.to_string())?;
    let v = s.parse::<f64>().map_err(|e| e.to_string())?;
    Ok(JsonVal::Num(v))
}

fn parse_arr(b: &[u8], pos: &mut usize) -> Result<JsonVal, String> {
    *pos += 1;
    let mut arr = Vec::new();
    skip_ws(b, pos);
    if *pos < b.len() && b[*pos] == b']' {
        *pos += 1;
        return Ok(JsonVal::Arr(arr));
    }
    loop {
        arr.push(parse_val(b, pos)?);
        skip_ws(b, pos);
        if *pos < b.len() && b[*pos] == b',' {
            *pos += 1;
        } else if *pos < b.len() && b[*pos] == b']' {
            *pos += 1;
            return Ok(JsonVal::Arr(arr));
        } else {
            return Err("expected ',' or ']'".into());
        }
    }
}

fn parse_obj(b: &[u8], pos: &mut usize) -> Result<JsonVal, String> {
    *pos += 1;
    let mut map = BTreeMap::new();
    skip_ws(b, pos);
    if *pos < b.len() && b[*pos] == b'}' {
        *pos += 1;
        return Ok(JsonVal::Obj(map));
    }
    loop {
        skip_ws(b, pos);
        let key = parse_str(b, pos)?;
        skip_ws(b, pos);
        if *pos >= b.len() || b[*pos] != b':' {
            return Err("expected ':'".into());
        }
        *pos += 1;
        let val = parse_val(b, pos)?;
        map.insert(key, val);
        skip_ws(b, pos);
        if *pos < b.len() && b[*pos] == b',' {
            *pos += 1;
        } else if *pos < b.len() && b[*pos] == b'}' {
            *pos += 1;
            return Ok(JsonVal::Obj(map));
        } else {
            return Err("expected ',' or '}'".into());
        }
    }
}
