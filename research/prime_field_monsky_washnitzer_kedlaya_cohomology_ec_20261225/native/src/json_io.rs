//! Minimal zero-dependency JSON parser for frozen `SEEDS.json`.

use std::collections::BTreeMap;

#[derive(Debug, Clone)]
pub enum JsonVal {
    Null,
    Bool,
    Num(i64),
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

    pub fn as_i64(&self) -> i64 {
        match self {
            JsonVal::Num(n) => *n,
            _ => panic!("expected JSON integer"),
        }
    }

    pub fn as_u64(&self) -> u64 {
        let v = self.as_i64();
        assert!(v >= 0, "expected non-negative integer, got {v}");
        v as u64
    }

    pub fn get(&self, key: &str) -> &JsonVal {
        self.as_obj()
            .get(key)
            .unwrap_or_else(|| panic!("missing JSON key `{key}`"))
    }
}

pub fn parse_json(input: &str) -> JsonVal {
    let bytes = input.as_bytes();
    let mut pos = 0usize;
    let val = parse_val(bytes, &mut pos);
    skip_ws(bytes, &mut pos);
    assert_eq!(pos, bytes.len(), "trailing bytes in JSON");
    val
}

fn skip_ws(b: &[u8], pos: &mut usize) {
    while *pos < b.len() && matches!(b[*pos], b' ' | b'\t' | b'\n' | b'\r') {
        *pos += 1;
    }
}

fn parse_val(b: &[u8], pos: &mut usize) -> JsonVal {
    skip_ws(b, pos);
    assert!(*pos < b.len(), "unexpected EOF in JSON");
    match b[*pos] {
        b'{' => parse_obj(b, pos),
        b'[' => parse_arr(b, pos),
        b'"' => JsonVal::Str(parse_str(b, pos)),
        b't' => {
            assert!(b[*pos..].starts_with(b"true"));
            *pos += 4;
            JsonVal::Bool
        }
        b'f' => {
            assert!(b[*pos..].starts_with(b"false"));
            *pos += 5;
            JsonVal::Bool
        }
        b'n' => {
            assert!(b[*pos..].starts_with(b"null"));
            *pos += 4;
            JsonVal::Null
        }
        b'-' | b'0'..=b'9' => JsonVal::Num(parse_int(b, pos)),
        ch => panic!("unexpected JSON char `{}` at {}", ch as char, *pos),
    }
}

fn parse_obj(b: &[u8], pos: &mut usize) -> JsonVal {
    *pos += 1; // '{'
    let mut map = BTreeMap::new();
    skip_ws(b, pos);
    if *pos < b.len() && b[*pos] == b'}' {
        *pos += 1;
        return JsonVal::Obj(map);
    }
    loop {
        skip_ws(b, pos);
        let key = parse_str(b, pos);
        skip_ws(b, pos);
        assert_eq!(b[*pos], b':');
        *pos += 1;
        let val = parse_val(b, pos);
        map.insert(key, val);
        skip_ws(b, pos);
        match b[*pos] {
            b',' => *pos += 1,
            b'}' => {
                *pos += 1;
                break;
            }
            ch => panic!("expected `,` or `}}`, got `{}`", ch as char),
        }
    }
    JsonVal::Obj(map)
}

fn parse_arr(b: &[u8], pos: &mut usize) -> JsonVal {
    *pos += 1; // '['
    let mut out = Vec::new();
    skip_ws(b, pos);
    if *pos < b.len() && b[*pos] == b']' {
        *pos += 1;
        return JsonVal::Arr(out);
    }
    loop {
        let val = parse_val(b, pos);
        out.push(val);
        skip_ws(b, pos);
        match b[*pos] {
            b',' => *pos += 1,
            b']' => {
                *pos += 1;
                break;
            }
            ch => panic!("expected `,` or `]`, got `{}`", ch as char),
        }
    }
    JsonVal::Arr(out)
}

fn parse_str(b: &[u8], pos: &mut usize) -> String {
    assert_eq!(b[*pos], b'"');
    *pos += 1;
    let mut out = String::new();
    while *pos < b.len() {
        let ch = b[*pos];
        *pos += 1;
        if ch == b'"' {
            return out;
        }
        if ch == b'\\' {
            let esc = b[*pos];
            *pos += 1;
            match esc {
                b'"' => out.push('"'),
                b'\\' => out.push('\\'),
                b'/' => out.push('/'),
                b'n' => out.push('\n'),
                b'r' => out.push('\r'),
                b't' => out.push('\t'),
                other => panic!("unsupported escape \\{}", other as char),
            }
        } else {
            out.push(ch as char);
        }
    }
    panic!("unterminated JSON string");
}

fn parse_int(b: &[u8], pos: &mut usize) -> i64 {
    let start = *pos;
    if b[*pos] == b'-' {
        *pos += 1;
    }
    while *pos < b.len() && b[*pos].is_ascii_digit() {
        *pos += 1;
    }
    let s = std::str::from_utf8(&b[start..*pos]).expect("valid ascii");
    s.parse::<i64>().expect("valid i64")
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
