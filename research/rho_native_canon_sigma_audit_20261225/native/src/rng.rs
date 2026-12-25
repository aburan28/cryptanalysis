//! Deterministic SplitMix64 PRNG and zero-dependency JSON parser for `SEEDS.json`.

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
        debug_assert!(bound > 0);
        // Rejection sampling for exact uniformity.
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[allow(dead_code)]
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
            JsonVal::Obj(entries) => {
                for (k, v) in entries {
                    if k == key {
                        return v;
                    }
                }
                panic!("missing JSON key: {key}");
            }
            _ => panic!("expected JSON object when accessing key {key}"),
        }
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Num(x) => *x as u64,
            _ => panic!("expected JSON number"),
        }
    }

    pub fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }

    pub fn as_f64(&self) -> f64 {
        match self {
            JsonVal::Num(x) => *x,
            _ => panic!("expected JSON number"),
        }
    }

    pub fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s.as_str(),
            _ => panic!("expected JSON string"),
        }
    }

    pub fn as_hex_u64(&self) -> u64 {
        let s = self.as_str();
        let trimmed = s.strip_prefix("0x").or_else(|| s.strip_prefix("0X")).unwrap_or(s);
        u64::from_str_radix(trimmed, 16).expect("valid hex u64")
    }

    pub fn as_arr(&self) -> &[JsonVal] {
        match self {
            JsonVal::Arr(v) => v.as_slice(),
            _ => panic!("expected JSON array"),
        }
    }
}

struct Parser<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> Parser<'a> {
    fn skip_ws(&mut self) {
        while self.i < self.b.len() {
            match self.b[self.i] {
                b' ' | b'\t' | b'\r' | b'\n' => self.i += 1,
                _ => break,
            }
        }
    }

    fn peek(&mut self) -> u8 {
        self.skip_ws();
        *self.b.get(self.i).expect("unexpected EOF in JSON")
    }

    fn parse_val(&mut self) -> JsonVal {
        match self.peek() {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => JsonVal::Str(self.parse_str()),
            b't' => {
                assert!(self.b[self.i..].starts_with(b"true"));
                self.i += 4;
                JsonVal::Bool(true)
            }
            b'f' => {
                assert!(self.b[self.i..].starts_with(b"false"));
                self.i += 5;
                JsonVal::Bool(false)
            }
            b'n' => {
                assert!(self.b[self.i..].starts_with(b"null"));
                self.i += 4;
                JsonVal::Null
            }
            _ => self.parse_num(),
        }
    }

    fn parse_str(&mut self) -> String {
        self.skip_ws();
        assert_eq!(self.b[self.i], b'"');
        self.i += 1;
        let mut out = String::new();
        while self.i < self.b.len() {
            let c = self.b[self.i];
            self.i += 1;
            if c == b'"' {
                return out;
            }
            if c == b'\\' {
                let esc = self.b[self.i];
                self.i += 1;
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

    fn parse_num(&mut self) -> JsonVal {
        self.skip_ws();
        let start = self.i;
        while self.i < self.b.len() {
            let c = self.b[self.i];
            if c.is_ascii_digit() || matches!(c, b'-' | b'+' | b'.' | b'e' | b'E') {
                self.i += 1;
            } else {
                break;
            }
        }
        let s = std::str::from_utf8(&self.b[start..self.i]).expect("utf8 num");
        JsonVal::Num(s.parse::<f64>().expect("valid JSON number"))
    }

    fn parse_arr(&mut self) -> JsonVal {
        self.skip_ws();
        assert_eq!(self.b[self.i], b'[');
        self.i += 1;
        let mut arr = Vec::new();
        if self.peek() == b']' {
            self.i += 1;
            return JsonVal::Arr(arr);
        }
        loop {
            arr.push(self.parse_val());
            match self.peek() {
                b',' => self.i += 1,
                b']' => {
                    self.i += 1;
                    return JsonVal::Arr(arr);
                }
                c => panic!("unexpected byte {} in JSON array", c as char),
            }
        }
    }

    fn parse_obj(&mut self) -> JsonVal {
        self.skip_ws();
        assert_eq!(self.b[self.i], b'{');
        self.i += 1;
        let mut entries = Vec::new();
        if self.peek() == b'}' {
            self.i += 1;
            return JsonVal::Obj(entries);
        }
        loop {
            let k = self.parse_str();
            assert_eq!(self.peek(), b':');
            self.i += 1;
            let v = self.parse_val();
            entries.push((k, v));
            match self.peek() {
                b',' => self.i += 1,
                b'}' => {
                    self.i += 1;
                    return JsonVal::Obj(entries);
                }
                c => panic!("unexpected byte {} in JSON object", c as char),
            }
        }
    }
}

pub fn parse_json(text: &str) -> JsonVal {
    let mut p = Parser {
        b: text.as_bytes(),
        i: 0,
    };
    p.parse_val()
}
