//! Minimal zero-dependency JSON parser for SEEDS.json.

#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool,
    Num(i64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(Vec<(String, JsonVal)>),
}

impl JsonVal {
    pub fn get(&self, key: &str) -> Option<&JsonVal> {
        match self {
            JsonVal::Obj(entries) => entries.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Num(n) => *n as u64,
            _ => panic!("expected number"),
        }
    }

    pub fn as_i64(&self) -> i64 {
        match self {
            JsonVal::Num(n) => *n,
            _ => panic!("expected signed number"),
        }
    }

    pub fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s.as_str(),
            _ => panic!("expected string"),
        }
    }

    pub fn as_arr(&self) -> &[JsonVal] {
        match self {
            JsonVal::Arr(v) => v.as_slice(),
            _ => panic!("expected array"),
        }
    }
}

struct Parser<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> Parser<'a> {
    fn skip_ws(&mut self) {
        while self.i < self.b.len() && matches!(self.b[self.i], b' ' | b'\n' | b'\r' | b'\t') {
            self.i += 1;
        }
    }

    fn parse_val(&mut self) -> JsonVal {
        self.skip_ws();
        match self.b[self.i] {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => JsonVal::Str(self.parse_str()),
            b't' => {
                self.i += 4;
                JsonVal::Bool
            }
            b'f' => {
                self.i += 5;
                JsonVal::Bool
            }
            b'n' => {
                self.i += 4;
                JsonVal::Null
            }
            _ => JsonVal::Num(self.parse_num()),
        }
    }

    fn parse_str(&mut self) -> String {
        assert_eq!(self.b[self.i], b'"');
        self.i += 1;
        let mut s = String::new();
        while self.i < self.b.len() {
            let c = self.b[self.i];
            self.i += 1;
            if c == b'"' {
                return s;
            }
            if c == b'\\' {
                let esc = self.b[self.i];
                self.i += 1;
                match esc {
                    b'"' => s.push('"'),
                    b'\\' => s.push('\\'),
                    b'n' => s.push('\n'),
                    b't' => s.push('\t'),
                    other => s.push(other as char),
                }
            } else {
                s.push(c as char);
            }
        }
        panic!("unterminated string");
    }

    fn parse_num(&mut self) -> i64 {
        let start = self.i;
        if self.b[self.i] == b'-' {
            self.i += 1;
        }
        while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
            self.i += 1;
        }
        std::str::from_utf8(&self.b[start..self.i])
            .unwrap()
            .parse::<i64>()
            .unwrap()
    }

    fn parse_arr(&mut self) -> JsonVal {
        assert_eq!(self.b[self.i], b'[');
        self.i += 1;
        let mut out = Vec::new();
        self.skip_ws();
        if self.b[self.i] == b']' {
            self.i += 1;
            return JsonVal::Arr(out);
        }
        loop {
            out.push(self.parse_val());
            self.skip_ws();
            if self.b[self.i] == b',' {
                self.i += 1;
            } else {
                assert_eq!(self.b[self.i], b']');
                self.i += 1;
                break;
            }
        }
        JsonVal::Arr(out)
    }

    fn parse_obj(&mut self) -> JsonVal {
        assert_eq!(self.b[self.i], b'{');
        self.i += 1;
        let mut out = Vec::new();
        self.skip_ws();
        if self.b[self.i] == b'}' {
            self.i += 1;
            return JsonVal::Obj(out);
        }
        loop {
            self.skip_ws();
            let k = self.parse_str();
            self.skip_ws();
            assert_eq!(self.b[self.i], b':');
            self.i += 1;
            let v = self.parse_val();
            out.push((k, v));
            self.skip_ws();
            if self.b[self.i] == b',' {
                self.i += 1;
            } else {
                assert_eq!(self.b[self.i], b'}');
                self.i += 1;
                break;
            }
        }
        JsonVal::Obj(out)
    }
}

pub fn parse_json(text: &str) -> JsonVal {
    let mut p = Parser {
        b: text.as_bytes(),
        i: 0,
    };
    p.parse_val()
}
