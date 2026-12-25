/// Minimal zero-dependency JSON parser and deterministic JSON serializer.
use std::collections::BTreeMap;

#[derive(Clone, Debug, PartialEq)]
pub enum JsonVal {
    Null,
    Bool(bool),
    Int(i64),
    Float(f64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
}

impl JsonVal {
    pub fn as_obj(&self) -> Option<&BTreeMap<String, JsonVal>> {
        match self {
            Self::Obj(m) => Some(m),
            _ => None,
        }
    }

    pub fn as_arr(&self) -> Option<&[JsonVal]> {
        match self {
            Self::Arr(a) => Some(a),
            _ => None,
        }
    }

    pub fn as_i64(&self) -> Option<i64> {
        match self {
            Self::Int(v) => Some(*v),
            _ => None,
        }
    }

    pub fn as_u64(&self) -> Option<u64> {
        self.as_i64().and_then(|v| u64::try_from(v).ok())
    }

    pub fn as_str(&self) -> Option<&str> {
        match self {
            Self::Str(s) => Some(s),
            _ => None,
        }
    }

    pub fn get(&self, key: &str) -> &JsonVal {
        self.as_obj()
            .and_then(|m| m.get(key))
            .unwrap_or_else(|| panic!("missing JSON key `{key}`"))
    }

    pub fn to_pretty_string(&self) -> String {
        let mut buf = String::new();
        self.fmt_indent(&mut buf, 0);
        buf.push('\n');
        buf
    }

    fn fmt_indent(&self, out: &mut String, indent: usize) {
        let pad = "  ".repeat(indent);
        let pad_in = "  ".repeat(indent + 1);
        match self {
            Self::Null => out.push_str("null"),
            Self::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
            Self::Int(v) => out.push_str(&v.to_string()),
            Self::Float(f) => {
                if f.is_finite() {
                    out.push_str(&format!("{f:.6}"));
                } else {
                    out.push_str("null");
                }
            }
            Self::Str(s) => {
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
            }
            Self::Arr(items) => {
                if items.is_empty() {
                    out.push_str("[]");
                    return;
                }
                let all_scalar = items.iter().all(|x| {
                    matches!(x, Self::Int(_) | Self::Bool(_) | Self::Float(_) | Self::Null)
                }) && items.len() <= 12;
                if all_scalar {
                    out.push('[');
                    for (i, it) in items.iter().enumerate() {
                        if i > 0 {
                            out.push_str(", ");
                        }
                        it.fmt_indent(out, 0);
                    }
                    out.push(']');
                    return;
                }
                out.push_str("[\n");
                for (i, it) in items.iter().enumerate() {
                    out.push_str(&pad_in);
                    it.fmt_indent(out, indent + 1);
                    if i + 1 < items.len() {
                        out.push(',');
                    }
                    out.push('\n');
                }
                out.push_str(&pad);
                out.push(']');
            }
            Self::Obj(map) => {
                if map.is_empty() {
                    out.push_str("{}");
                    return;
                }
                out.push_str("{\n");
                let len = map.len();
                for (i, (k, v)) in map.iter().enumerate() {
                    out.push_str(&pad_in);
                    Self::Str(k.clone()).fmt_indent(out, 0);
                    out.push_str(": ");
                    v.fmt_indent(out, indent + 1);
                    if i + 1 < len {
                        out.push(',');
                    }
                    out.push('\n');
                }
                out.push_str(&pad);
                out.push('}');
            }
        }
    }
}

pub fn parse_json(src: &str) -> Result<JsonVal, String> {
    let bytes = src.as_bytes();
    let mut idx = 0usize;
    let val = parse_val(bytes, &mut idx)?;
    skip_ws(bytes, &mut idx);
    if idx != bytes.len() {
        return Err(format!("trailing bytes at {idx}"));
    }
    Ok(val)
}

fn skip_ws(b: &[u8], i: &mut usize) {
    while *i < b.len() && matches!(b[*i], b' ' | b'\n' | b'\r' | b'\t') {
        *i += 1;
    }
}

fn parse_val(b: &[u8], i: &mut usize) -> Result<JsonVal, String> {
    skip_ws(b, i);
    if *i >= b.len() {
        return Err("unexpected EOF".to_string());
    }
    match b[*i] {
        b'{' => parse_obj(b, i),
        b'[' => parse_arr(b, i),
        b'"' => Ok(JsonVal::Str(parse_str(b, i)?)),
        b't' => {
            if b.get(*i..*i + 4) == Some(b"true") {
                *i += 4;
                Ok(JsonVal::Bool(true))
            } else {
                Err("invalid literal".to_string())
            }
        }
        b'f' => {
            if b.get(*i..*i + 5) == Some(b"false") {
                *i += 5;
                Ok(JsonVal::Bool(false))
            } else {
                Err("invalid literal".to_string())
            }
        }
        b'n' => {
            if b.get(*i..*i + 4) == Some(b"null") {
                *i += 4;
                Ok(JsonVal::Null)
            } else {
                Err("invalid literal".to_string())
            }
        }
        b'-' | b'0'..=b'9' => parse_num(b, i),
        c => Err(format!("unexpected char `{}` at {}", c as char, *i)),
    }
}

fn parse_str(b: &[u8], i: &mut usize) -> Result<String, String> {
    assert_eq!(b[*i], b'"');
    *i += 1;
    let mut s = String::new();
    while *i < b.len() {
        let c = b[*i];
        *i += 1;
        if c == b'"' {
            return Ok(s);
        }
        if c == b'\\' {
            if *i >= b.len() {
                return Err("unterminated escape".to_string());
            }
            let e = b[*i];
            *i += 1;
            match e {
                b'"' => s.push('"'),
                b'\\' => s.push('\\'),
                b'/' => s.push('/'),
                b'n' => s.push('\n'),
                b'r' => s.push('\r'),
                b't' => s.push('\t'),
                _ => return Err(format!("unsupported escape `\\{}`", e as char)),
            }
        } else {
            s.push(c as char);
        }
    }
    Err("unterminated string".to_string())
}

fn parse_num(b: &[u8], i: &mut usize) -> Result<JsonVal, String> {
    let start = *i;
    if b[*i] == b'-' {
        *i += 1;
    }
    while *i < b.len() && b[*i].is_ascii_digit() {
        *i += 1;
    }
    let mut is_float = false;
    if *i < b.len() && b[*i] == b'.' {
        is_float = true;
        *i += 1;
        while *i < b.len() && b[*i].is_ascii_digit() {
            *i += 1;
        }
    }
    if *i < b.len() && matches!(b[*i], b'e' | b'E') {
        is_float = true;
        *i += 1;
        if *i < b.len() && matches!(b[*i], b'+' | b'-') {
            *i += 1;
        }
        while *i < b.len() && b[*i].is_ascii_digit() {
            *i += 1;
        }
    }
    let token = std::str::from_utf8(&b[start..*i]).map_err(|e| e.to_string())?;
    if is_float {
        let fv: f64 = token.parse().map_err(|e: std::num::ParseFloatError| e.to_string())?;
        Ok(JsonVal::Float(fv))
    } else {
        let iv: i64 = token.parse().map_err(|e: std::num::ParseIntError| e.to_string())?;
        Ok(JsonVal::Int(iv))
    }
}

fn parse_arr(b: &[u8], i: &mut usize) -> Result<JsonVal, String> {
    *i += 1;
    let mut out = Vec::new();
    skip_ws(b, i);
    if *i < b.len() && b[*i] == b']' {
        *i += 1;
        return Ok(JsonVal::Arr(out));
    }
    loop {
        out.push(parse_val(b, i)?);
        skip_ws(b, i);
        if *i >= b.len() {
            return Err("unterminated array".to_string());
        }
        match b[*i] {
            b',' => *i += 1,
            b']' => {
                *i += 1;
                return Ok(JsonVal::Arr(out));
            }
            _ => return Err(format!("expected `,` or `]` at {}", *i)),
        }
    }
}

fn parse_obj(b: &[u8], i: &mut usize) -> Result<JsonVal, String> {
    *i += 1;
    let mut out = BTreeMap::new();
    skip_ws(b, i);
    if *i < b.len() && b[*i] == b'}' {
        *i += 1;
        return Ok(JsonVal::Obj(out));
    }
    loop {
        skip_ws(b, i);
        if *i >= b.len() || b[*i] != b'"' {
            return Err(format!("expected string key at {}", *i));
        }
        let k = parse_str(b, i)?;
        skip_ws(b, i);
        if *i >= b.len() || b[*i] != b':' {
            return Err(format!("expected `:` at {}", *i));
        }
        *i += 1;
        let v = parse_val(b, i)?;
        out.insert(k, v);
        skip_ws(b, i);
        if *i >= b.len() {
            return Err("unterminated object".to_string());
        }
        match b[*i] {
            b',' => *i += 1,
            b'}' => {
                *i += 1;
                return Ok(JsonVal::Obj(out));
            }
            _ => return Err(format!("expected `,` or `}}` at {}", *i)),
        }
    }
}
