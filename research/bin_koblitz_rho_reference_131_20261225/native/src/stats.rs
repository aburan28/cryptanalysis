//! Deterministic PRNG, statistics (bootstrap CI, OLS regression), and minimal zero-dep JSON helpers.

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
    pub fn next_u128(&mut self) -> u128 {
        let lo = self.next_u64() as u128;
        let hi = self.next_u64() as u128;
        (hi << 64) | lo
    }

    pub fn gen_range_u64(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn gen_range_u128(&mut self, bound: u128) -> u128 {
        assert!(bound > 0);
        let zone = u128::MAX - (u128::MAX % bound);
        loop {
            let v = self.next_u128();
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SummaryStats {
    pub n: usize,
    pub mean: f64,
    pub median: f64,
    pub std: f64,
    pub cv: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn summarize(vals: &[f64], resamples: usize, seed: u64) -> SummaryStats {
    assert!(!vals.is_empty());
    let n = vals.len();
    let mean = vals.iter().sum::<f64>() / (n as f64);
    let mut sorted = vals.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let median = if n % 2 == 1 {
        sorted[n / 2]
    } else {
        0.5 * (sorted[n / 2 - 1] + sorted[n / 2])
    };
    let var = if n > 1 {
        vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / ((n - 1) as f64)
    } else {
        0.0
    };
    let std = var.sqrt();
    let cv = if mean.abs() > 1e-18 { std / mean } else { 0.0 };

    let mut rng = SplitMix64::new(seed);
    let mut boot = Vec::with_capacity(resamples);
    for _ in 0..resamples {
        let mut s = 0.0;
        for _ in 0..n {
            let idx = (rng.next_u64() as usize) % n;
            s += vals[idx];
        }
        boot.push(s / (n as f64));
    }
    boot.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples - 1);
    SummaryStats {
        n,
        mean,
        median,
        std,
        cv,
        ci95_low: boot[lo_idx],
        ci95_high: boot[hi_idx],
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub slope_se: f64,
    pub intercept: f64,
    pub r2: f64,
}

pub fn ols_log_log(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 2);
    let lx: Vec<f64> = xs.iter().map(|v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.log2()).collect();
    let mx = lx.iter().sum::<f64>() / (n as f64);
    let my = ly.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let pred = intercept + slope * lx[i];
        let e = ly[i] - pred;
        sse += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let slope_se = if n > 2 {
        ((sse / ((n - 2) as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    OlsFit {
        slope,
        slope_se,
        intercept,
        r2,
    }
}

pub fn parse_hex_u64(s: &str) -> u64 {
    let clean = s
        .trim()
        .trim_start_matches("0x")
        .trim_start_matches("0X")
        .replace('_', "");
    u64::from_str_radix(&clean, 16).expect("valid hex u64")
}

pub fn parse_hex_u128(s: &str) -> u128 {
    let clean = s
        .trim()
        .trim_start_matches("0x")
        .trim_start_matches("0X")
        .replace('_', "");
    u128::from_str_radix(&clean, 16).expect("valid hex u128")
}

/// Parse a 131-bit hex string into `(lo: u128, hi: u8)` where bits 0..127 are in `lo`
/// and bits 128..130 are in `hi & 7`.
pub fn parse_hex_131(s: &str) -> (u128, u8) {
    let clean = s
        .trim()
        .trim_start_matches("0x")
        .trim_start_matches("0X")
        .replace('_', "");
    let mut lo: u128 = 0;
    let mut hi: u8 = 0;
    for ch in clean.chars() {
        let d = ch.to_digit(16).expect("valid hex digit") as u128;
        let carry = (lo >> 124) as u8;
        hi = (hi << 4) | carry;
        lo = (lo << 4) | d;
    }
    assert!(hi < 8, "131-bit value overflow: hi={hi}");
    (lo, hi)
}

pub fn format_hex_131(lo: u128, hi: u8) -> String {
    if hi == 0 {
        format!("0x{lo:x}")
    } else {
        format!("0x{hi:x}{lo:032x}")
    }
}

pub fn escape_json(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            _ => out.push(c),
        }
    }
    out
}

/// Minimal recursive-descent JSON parser (zero external dependencies) for reading SEEDS.json.
#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(Vec<(String, JsonVal)>),
}

impl JsonVal {
    pub fn get(&self, key: &str) -> &JsonVal {
        match self {
            JsonVal::Obj(entries) => entries
                .iter()
                .find(|(k, _)| k == key)
                .map(|(_, v)| v)
                .unwrap_or_else(|| panic!("missing JSON key `{key}`")),
            _ => panic!("expected JSON object for key `{key}`"),
        }
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Num(x) => *x as u64,
            JsonVal::Str(s) => parse_hex_u64(s),
            _ => panic!("expected u64 JSON value"),
        }
    }

    pub fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }

    pub fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s.as_str(),
            _ => panic!("expected string JSON value"),
        }
    }

    pub fn as_arr(&self) -> &[JsonVal] {
        match self {
            JsonVal::Arr(v) => v.as_slice(),
            _ => panic!("expected array JSON value"),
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
    while *pos < b.len() && matches!(b[*pos], b' ' | b'\n' | b'\r' | b'\t') {
        *pos += 1;
    }
}

fn parse_val(b: &[u8], pos: &mut usize) -> JsonVal {
    skip_ws(b, pos);
    assert!(*pos < b.len(), "unexpected EOF in JSON");
    match b[*pos] {
        b'{' => {
            *pos += 1;
            let mut entries = Vec::new();
            skip_ws(b, pos);
            if b[*pos] == b'}' {
                *pos += 1;
                return JsonVal::Obj(entries);
            }
            loop {
                skip_ws(b, pos);
                let key = parse_str(b, pos);
                skip_ws(b, pos);
                assert_eq!(b[*pos], b':');
                *pos += 1;
                let val = parse_val(b, pos);
                entries.push((key, val));
                skip_ws(b, pos);
                if b[*pos] == b',' {
                    *pos += 1;
                } else {
                    assert_eq!(b[*pos], b'}');
                    *pos += 1;
                    break;
                }
            }
            JsonVal::Obj(entries)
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
        _ => {
            let start = *pos;
            while *pos < b.len()
                && matches!(
                    b[*pos],
                    b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E'
                )
            {
                *pos += 1;
            }
            let s = std::str::from_utf8(&b[start..*pos]).expect("utf8 number");
            JsonVal::Num(s.parse::<f64>().expect("valid f64"))
        }
    }
}

fn parse_str(b: &[u8], pos: &mut usize) -> String {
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
