#![forbid(unsafe_code)]

/// Deterministic Xoshiro256** PRNG seeded via SplitMix64.
#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
}

fn splitmix64(x: &mut u64) -> u64 {
    *x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *x;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

impl Rng {
    pub fn new(mut seed: u64) -> Self {
        let s = [
            splitmix64(&mut seed),
            splitmix64(&mut seed),
            splitmix64(&mut seed),
            splitmix64(&mut seed),
        ];
        Self { s }
    }

    pub fn next_u64(&mut self) -> u64 {
        let res = (self.s[1].wrapping_mul(5)).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        res
    }

    /// Uniform integer in `[0, bound)`.
    pub fn range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    /// Uniform integer in `[lo, hi]` inclusive.
    pub fn range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        lo + self.range(hi - lo + 1)
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

/// Minimal zero-dependency JSON parser for `SEEDS.json`.
#[derive(Clone, Debug)]
pub enum JsonVal {
    Num(i64),
    #[allow(dead_code)]
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(Vec<(String, JsonVal)>),
    #[allow(dead_code)]
    Bool(bool),
    Null,
}

impl JsonVal {
    pub fn get(&self, key: &str) -> &JsonVal {
        match self {
            JsonVal::Obj(entries) => entries
                .iter()
                .find(|(k, _)| k == key)
                .map(|(_, v)| v)
                .unwrap_or_else(|| panic!("missing JSON key: {key}")),
            _ => panic!("expected JSON object for key {key}"),
        }
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Num(n) => u64::try_from(*n).expect("negative u64"),
            _ => panic!("expected JSON number"),
        }
    }

    pub fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }

    pub fn as_u32(&self) -> u32 {
        self.as_u64() as u32
    }

    pub fn as_arr(&self) -> &[JsonVal] {
        match self {
            JsonVal::Arr(a) => a,
            _ => panic!("expected JSON array"),
        }
    }

    pub fn as_vec_u32(&self) -> Vec<u32> {
        self.as_arr().iter().map(JsonVal::as_u32).collect()
    }

    pub fn as_vec_usize(&self) -> Vec<usize> {
        self.as_arr().iter().map(JsonVal::as_usize).collect()
    }

    pub fn as_pairs_usize(&self) -> Vec<(usize, usize)> {
        self.as_arr()
            .iter()
            .map(|item| {
                let a = item.as_arr();
                (a[0].as_usize(), a[1].as_usize())
            })
            .collect()
    }
}

pub fn parse_json(src: &str) -> JsonVal {
    let bytes = src.as_bytes();
    let mut pos = 0;
    parse_val(bytes, &mut pos)
}

fn skip_ws(b: &[u8], pos: &mut usize) {
    while *pos < b.len() && b[*pos].is_ascii_whitespace() {
        *pos += 1;
    }
}

fn parse_str(b: &[u8], pos: &mut usize) -> String {
    skip_ws(b, pos);
    assert_eq!(b[*pos], b'"');
    *pos += 1;
    let mut out = String::new();
    while *pos < b.len() && b[*pos] != b'"' {
        if b[*pos] == b'\\' {
            *pos += 1;
            out.push(b[*pos] as char);
        } else {
            out.push(b[*pos] as char);
        }
        *pos += 1;
    }
    assert_eq!(b[*pos], b'"');
    *pos += 1;
    out
}

fn parse_val(b: &[u8], pos: &mut usize) -> JsonVal {
    skip_ws(b, pos);
    match b[*pos] {
        b'"' => JsonVal::Str(parse_str(b, pos)),
        b'[' => {
            *pos += 1;
            let mut arr = Vec::new();
            loop {
                skip_ws(b, pos);
                if b[*pos] == b']' {
                    *pos += 1;
                    break;
                }
                arr.push(parse_val(b, pos));
                skip_ws(b, pos);
                if b[*pos] == b',' {
                    *pos += 1;
                }
            }
            JsonVal::Arr(arr)
        }
        b'{' => {
            *pos += 1;
            let mut entries = Vec::new();
            loop {
                skip_ws(b, pos);
                if b[*pos] == b'}' {
                    *pos += 1;
                    break;
                }
                let k = parse_str(b, pos);
                skip_ws(b, pos);
                assert_eq!(b[*pos], b':');
                *pos += 1;
                let v = parse_val(b, pos);
                entries.push((k, v));
                skip_ws(b, pos);
                if b[*pos] == b',' {
                    *pos += 1;
                }
            }
            JsonVal::Obj(entries)
        }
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
            if b[*pos] == b'-' {
                *pos += 1;
            }
            while *pos < b.len() && (b[*pos].is_ascii_digit() || b[*pos] == b'.') {
                *pos += 1;
            }
            let s = std::str::from_utf8(&b[start..*pos]).expect("utf8 num");
            let n = s.parse::<i64>().expect("i64 num");
            JsonVal::Num(n)
        }
    }
}
