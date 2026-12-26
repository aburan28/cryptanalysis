//! Zero-dependency statistics (OLS regression, geometric mean, median) and minimal JSON parser/writer.

use std::collections::BTreeMap;

/// Simple OLS linear fit y = slope * x + intercept.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub slope_se: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n < 2 {
        return OlsFit {
            n,
            slope: 0.0,
            intercept: 0.0,
            r2: 0.0,
            slope_se: 0.0,
            ci95_lo: 0.0,
            ci95_hi: 0.0,
        };
    }
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 1e-15 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (slope * x + intercept);
        sse += r * r;
    }
    let r2 = if syy > 1e-15 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let slope_se = if n > 2 && sxx > 1e-15 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    // Approximate 95% CI using 1.96 * SE (reported alongside exact n and SE).
    let half = 1.96 * slope_se;
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        slope_se,
        ci95_lo: slope - half,
        ci95_hi: slope + half,
    }
}

pub fn mean(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

pub fn geomean(xs: &[f64]) -> f64 {
    let pos: Vec<f64> = xs.iter().copied().filter(|&v| v > 0.0).collect();
    if pos.is_empty() {
        0.0
    } else {
        let avg_ln = pos.iter().map(|v| v.ln()).sum::<f64>() / (pos.len() as f64);
        avg_ln.exp()
    }
}

pub fn median(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        return 0.0;
    }
    let mut v = xs.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    let m = v.len();
    if m % 2 == 1 {
        v[m / 2]
    } else {
        0.5 * (v[m / 2 - 1] + v[m / 2])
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
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Minimal zero-dependency JSON value for parsing immutable `SEEDS.json`.
#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
}

impl JsonVal {
    pub fn get(&self, key: &str) -> &JsonVal {
        match self {
            JsonVal::Obj(m) => m.get(key).unwrap_or_else(|| panic!("missing JSON key {key}")),
            _ => panic!("expected JSON object for key {key}"),
        }
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Num(v) => *v as u64,
            _ => panic!("expected JSON number"),
        }
    }

    pub fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }

    pub fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s.as_str(),
            _ => panic!("expected JSON string"),
        }
    }

    pub fn as_arr(&self) -> &[JsonVal] {
        match self {
            JsonVal::Arr(a) => a.as_slice(),
            _ => panic!("expected JSON array"),
        }
    }
}

pub fn parse_json(src: &str) -> JsonVal {
    let bytes = src.as_bytes();
    let mut pos = 0usize;
    let val = parse_val(bytes, &mut pos);
    skip_ws(bytes, &mut pos);
    assert_eq!(pos, bytes.len(), "trailing bytes in JSON");
    val
}

fn skip_ws(b: &[u8], pos: &mut usize) {
    while *pos < b.len() && b[*pos].is_ascii_whitespace() {
        *pos += 1;
    }
}

fn parse_val(b: &[u8], pos: &mut usize) -> JsonVal {
    skip_ws(b, pos);
    match b[*pos] {
        b'{' => {
            *pos += 1;
            let mut m = BTreeMap::new();
            skip_ws(b, pos);
            if b[*pos] == b'}' {
                *pos += 1;
                return JsonVal::Obj(m);
            }
            loop {
                skip_ws(b, pos);
                let k = parse_str(b, pos);
                skip_ws(b, pos);
                assert_eq!(b[*pos], b':');
                *pos += 1;
                let v = parse_val(b, pos);
                m.insert(k, v);
                skip_ws(b, pos);
                if b[*pos] == b',' {
                    *pos += 1;
                } else {
                    assert_eq!(b[*pos], b'}');
                    *pos += 1;
                    break;
                }
            }
            JsonVal::Obj(m)
        }
        b'[' => {
            *pos += 1;
            let mut arr = Vec::new();
            skip_ws(b, pos);
            if b[*pos] == b']' {
                *pos += 1;
                return JsonVal::Arr(arr);
            }
            loop {
                arr.push(parse_val(b, pos));
                skip_ws(b, pos);
                if b[*pos] == b',' {
                    *pos += 1;
                } else {
                    assert_eq!(b[*pos], b']');
                    *pos += 1;
                    break;
                }
            }
            JsonVal::Arr(arr)
        }
        b'"' => JsonVal::Str(parse_str(b, pos)),
        b't' => {
            *pos += 4;
            JsonVal::Bool(true)
        }
        b'f' => {
            *pos += 5;
            JsonVal::Bool(false)
        }
        b'n' => {
            *pos += 4;
            JsonVal::Null
        }
        _ => {
            let start = *pos;
            while *pos < b.len()
                && (b[*pos].is_ascii_digit()
                    || matches!(b[*pos], b'-' | b'+' | b'.' | b'e' | b'E'))
            {
                *pos += 1;
            }
            let s = std::str::from_utf8(&b[start..*pos]).expect("utf8 num");
            JsonVal::Num(s.parse::<f64>().expect("valid f64"))
        }
    }
}

fn parse_str(b: &[u8], pos: &mut usize) -> String {
    assert_eq!(b[*pos], b'"');
    *pos += 1;
    let mut s = String::new();
    while b[*pos] != b'"' {
        if b[*pos] == b'\\' {
            *pos += 1;
            match b[*pos] {
                b'"' => s.push('"'),
                b'\\' => s.push('\\'),
                b'n' => s.push('\n'),
                b'r' => s.push('\r'),
                b't' => s.push('\t'),
                other => s.push(other as char),
            }
        } else {
            s.push(b[*pos] as char);
        }
        *pos += 1;
    }
    *pos += 1;
    s
}
