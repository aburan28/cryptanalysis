#![forbid(unsafe_code)]

pub mod fp_ec;
pub mod gf2n;
pub mod la;
pub mod panels;
pub mod sat;

use std::collections::BTreeMap;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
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
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }

    pub fn next_usize(&mut self, upper: usize) -> usize {
        self.next_range(upper as u64) as usize
    }
}

/// Minimal zero-dependency JSON value & recursive-descent parser (for `SEEDS.json`).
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
    pub fn as_obj(&self) -> &BTreeMap<String, JsonVal> {
        match self {
            JsonVal::Obj(m) => m,
            _ => panic!("expected JSON object"),
        }
    }

    pub fn as_arr(&self) -> &[JsonVal] {
        match self {
            JsonVal::Arr(v) => v,
            _ => panic!("expected JSON array"),
        }
    }

    pub fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s,
            _ => panic!("expected JSON string"),
        }
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Int(i) => *i as u64,
            JsonVal::Num(f) => *f as u64,
            _ => panic!("expected JSON integer"),
        }
    }

    pub fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }

    pub fn as_bool(&self) -> bool {
        match self {
            JsonVal::Bool(b) => *b,
            _ => panic!("expected JSON bool"),
        }
    }

    pub fn get(&self, key: &str) -> &JsonVal {
        self.as_obj()
            .get(key)
            .unwrap_or_else(|| panic!("missing key '{key}'"))
    }
}

pub fn parse_json(src: &str) -> JsonVal {
    let bytes = src.as_bytes();
    let mut pos = 0usize;
    let val = parse_value(bytes, &mut pos);
    skip_ws(bytes, &mut pos);
    assert_eq!(pos, bytes.len(), "trailing bytes in JSON");
    val
}

fn skip_ws(b: &[u8], pos: &mut usize) {
    while *pos < b.len() && matches!(b[*pos], b' ' | b'\n' | b'\r' | b'\t') {
        *pos += 1;
    }
}

fn parse_value(b: &[u8], pos: &mut usize) -> JsonVal {
    skip_ws(b, pos);
    assert!(*pos < b.len(), "unexpected EOF in JSON");
    match b[*pos] {
        b'{' => {
            *pos += 1;
            let mut map = BTreeMap::new();
            skip_ws(b, pos);
            if *pos < b.len() && b[*pos] == b'}' {
                *pos += 1;
                return JsonVal::Obj(map);
            }
            loop {
                skip_ws(b, pos);
                let k = parse_string(b, pos);
                skip_ws(b, pos);
                assert_eq!(b[*pos], b':', "expected ':'");
                *pos += 1;
                let v = parse_value(b, pos);
                map.insert(k, v);
                skip_ws(b, pos);
                if b[*pos] == b',' {
                    *pos += 1;
                } else {
                    assert_eq!(b[*pos], b'}', "expected '}}'");
                    *pos += 1;
                    break;
                }
            }
            JsonVal::Obj(map)
        }
        b'[' => {
            *pos += 1;
            let mut arr = Vec::new();
            skip_ws(b, pos);
            if *pos < b.len() && b[*pos] == b']' {
                *pos += 1;
                return JsonVal::Arr(arr);
            }
            loop {
                let v = parse_value(b, pos);
                arr.push(v);
                skip_ws(b, pos);
                if b[*pos] == b',' {
                    *pos += 1;
                } else {
                    assert_eq!(b[*pos], b']', "expected ']'");
                    *pos += 1;
                    break;
                }
            }
            JsonVal::Arr(arr)
        }
        b'"' => JsonVal::Str(parse_string(b, pos)),
        b't' => {
            assert_eq!(&b[*pos..*pos + 4], b"true");
            *pos += 4;
            JsonVal::Bool(true)
        }
        b'f' => {
            assert_eq!(&b[*pos..*pos + 5], b"false");
            *pos += 5;
            JsonVal::Bool(false)
        }
        b'n' => {
            assert_eq!(&b[*pos..*pos + 4], b"null");
            *pos += 4;
            JsonVal::Null
        }
        _ => parse_number(b, pos),
    }
}

fn parse_string(b: &[u8], pos: &mut usize) -> String {
    assert_eq!(b[*pos], b'"');
    *pos += 1;
    let mut out = String::new();
    while *pos < b.len() {
        let c = b[*pos];
        *pos += 1;
        if c == b'"' {
            return out;
        }
        if c == b'\\' {
            let esc = b[*pos];
            *pos += 1;
            match esc {
                b'"' => out.push('"'),
                b'\\' => out.push('\\'),
                b'/' => out.push('/'),
                b'n' => out.push('\n'),
                b'r' => out.push('\r'),
                b't' => out.push('\t'),
                _ => panic!("unsupported JSON escape"),
            }
        } else {
            out.push(c as char);
        }
    }
    panic!("unterminated JSON string");
}

fn parse_number(b: &[u8], pos: &mut usize) -> JsonVal {
    let start = *pos;
    let mut is_float = false;
    if b[*pos] == b'-' {
        *pos += 1;
    }
    while *pos < b.len() {
        match b[*pos] {
            b'0'..=b'9' => *pos += 1,
            b'.' | b'e' | b'E' | b'+' | b'-' => {
                is_float = true;
                *pos += 1;
            }
            _ => break,
        }
    }
    let s = std::str::from_utf8(&b[start..*pos]).expect("utf8 number");
    if is_float {
        JsonVal::Num(s.parse::<f64>().expect("f64"))
    } else {
        JsonVal::Int(s.parse::<i64>().expect("i64"))
    }
}

pub fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

pub fn mean_std(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (0.0, 0.0);
    }
    let n = vals.len() as f64;
    let m = vals.iter().sum::<f64>() / n;
    if vals.len() < 2 {
        return (m, 0.0);
    }
    let var = vals.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0);
    (m, var.sqrt())
}

pub fn z_score(obs: f64, null_vals: &[f64]) -> f64 {
    let (m, s) = mean_std(null_vals);
    if s > 1e-12 {
        (obs - m) / s
    } else if (obs - m).abs() < 1e-12 {
        0.0
    } else {
        let se = m.max(1.0).sqrt();
        (obs - m) / se
    }
}
