//! Deterministic SplitMix64 PRNG and zero-dependency SEEDS.json reader.

use std::collections::BTreeMap;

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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range_u64(&mut self, upper: u64) -> u64 {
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
    pub fn gen_range_usize(&mut self, upper: usize) -> usize {
        self.gen_range_u64(upper as u64) as usize
    }

    #[allow(dead_code)]
    pub fn gen_range_u128(&mut self, upper: u128) -> u128 {
        debug_assert!(upper > 0);
        if upper <= u64::MAX as u128 {
            return self.gen_range_u64(upper as u64) as u128;
        }
        let hi = self.next_u64() as u128;
        let lo = self.next_u64() as u128;
        ((hi << 64) | lo) % upper
    }
}

/// Minimal zero-dependency JSON value parser sufficient for SEEDS.json.
#[allow(dead_code)]
#[derive(Clone, Debug)]
pub enum JsonVal {
    Num(f64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
    Bool(bool),
    Null,
}

impl JsonVal {
    pub fn parse(src: &str) -> Result<Self, String> {
        let mut p = Parser {
            b: src.as_bytes(),
            i: 0,
        };
        let v = p.parse_val()?;
        p.skip_ws();
        if p.i != p.b.len() {
            return Err("trailing tokens in JSON".into());
        }
        Ok(v)
    }

    pub fn as_obj(&self) -> Result<&BTreeMap<String, JsonVal>, String> {
        match self {
            JsonVal::Obj(m) => Ok(m),
            _ => Err("expected JSON object".into()),
        }
    }

    pub fn as_arr(&self) -> Result<&[JsonVal], String> {
        match self {
            JsonVal::Arr(a) => Ok(a),
            _ => Err("expected JSON array".into()),
        }
    }

    pub fn as_u64(&self) -> Result<u64, String> {
        match self {
            JsonVal::Num(x) => Ok(*x as u64),
            _ => Err("expected JSON number".into()),
        }
    }

    pub fn as_usize(&self) -> Result<usize, String> {
        Ok(self.as_u64()? as usize)
    }

    pub fn as_f64(&self) -> Result<f64, String> {
        match self {
            JsonVal::Num(x) => Ok(*x),
            _ => Err("expected JSON number".into()),
        }
    }

    pub fn get(&self, key: &str) -> Result<&JsonVal, String> {
        self.as_obj()?
            .get(key)
            .ok_or_else(|| format!("missing key '{key}'"))
    }
}

struct Parser<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> Parser<'a> {
    fn skip_ws(&mut self) {
        while self.i < self.b.len() && self.b[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }

    fn peek(&mut self) -> Option<u8> {
        self.skip_ws();
        self.b.get(self.i).copied()
    }

    fn expect(&mut self, ch: u8) -> Result<(), String> {
        self.skip_ws();
        if self.b.get(self.i) == Some(&ch) {
            self.i += 1;
            Ok(())
        } else {
            Err(format!("expected '{}' at byte {}", ch as char, self.i))
        }
    }

    fn parse_val(&mut self) -> Result<JsonVal, String> {
        match self.peek().ok_or("unexpected EOF")? {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => Ok(JsonVal::Str(self.parse_str()?)),
            b't' => {
                if self.b[self.i..].starts_with(b"true") {
                    self.i += 4;
                    Ok(JsonVal::Bool(true))
                } else {
                    Err("invalid literal".into())
                }
            }
            b'f' => {
                if self.b[self.i..].starts_with(b"false") {
                    self.i += 5;
                    Ok(JsonVal::Bool(false))
                } else {
                    Err("invalid literal".into())
                }
            }
            b'n' => {
                if self.b[self.i..].starts_with(b"null") {
                    self.i += 4;
                    Ok(JsonVal::Null)
                } else {
                    Err("invalid literal".into())
                }
            }
            b'-' | b'0'..=b'9' => self.parse_num(),
            c => Err(format!("unexpected byte '{}'", c as char)),
        }
    }

    fn parse_obj(&mut self) -> Result<JsonVal, String> {
        self.expect(b'{')?;
        let mut m = BTreeMap::new();
        if self.peek() == Some(b'}') {
            self.i += 1;
            return Ok(JsonVal::Obj(m));
        }
        loop {
            let k = self.parse_str()?;
            self.expect(b':')?;
            let v = self.parse_val()?;
            m.insert(k, v);
            match self.peek() {
                Some(b',') => self.i += 1,
                Some(b'}') => {
                    self.i += 1;
                    break;
                }
                _ => return Err("expected ',' or '}'".into()),
            }
        }
        Ok(JsonVal::Obj(m))
    }

    fn parse_arr(&mut self) -> Result<JsonVal, String> {
        self.expect(b'[')?;
        let mut a = Vec::new();
        if self.peek() == Some(b']') {
            self.i += 1;
            return Ok(JsonVal::Arr(a));
        }
        loop {
            a.push(self.parse_val()?);
            match self.peek() {
                Some(b',') => self.i += 1,
                Some(b']') => {
                    self.i += 1;
                    break;
                }
                _ => return Err("expected ',' or ']'".into()),
            }
        }
        Ok(JsonVal::Arr(a))
    }

    fn parse_str(&mut self) -> Result<String, String> {
        self.expect(b'"')?;
        let mut s = String::new();
        while self.i < self.b.len() {
            let c = self.b[self.i];
            self.i += 1;
            if c == b'"' {
                return Ok(s);
            }
            if c == b'\\' && self.i < self.b.len() {
                let e = self.b[self.i];
                self.i += 1;
                match e {
                    b'"' => s.push('"'),
                    b'\\' => s.push('\\'),
                    b'n' => s.push('\n'),
                    b't' => s.push('\t'),
                    _ => s.push(e as char),
                }
            } else {
                s.push(c as char);
            }
        }
        Err("unterminated string".into())
    }

    fn parse_num(&mut self) -> Result<JsonVal, String> {
        self.skip_ws();
        let start = self.i;
        while self.i < self.b.len()
            && matches!(
                self.b[self.i],
                b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9'
            )
        {
            self.i += 1;
        }
        let slice = std::str::from_utf8(&self.b[start..self.i]).map_err(|e| e.to_string())?;
        let n = slice.parse::<f64>().map_err(|e| e.to_string())?;
        Ok(JsonVal::Num(n))
    }
}
