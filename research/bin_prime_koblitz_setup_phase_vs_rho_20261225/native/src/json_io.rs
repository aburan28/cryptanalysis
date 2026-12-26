//! Minimal zero-dependency JSON parser for SEEDS.json.

#[derive(Clone, Debug)]
pub struct KoblitzSeed {
    pub id: String,
    pub n: u32,
    pub a: u32,
    pub mu: i64,
    pub poly: u32,
    pub cofactor: u64,
    pub r: u64,
    pub gx: u32,
    pub gy: u32,
    pub lambda_tau: u64,
    pub n_orbits: u64,
    pub k_orb: usize,
    pub seed: u64,
}

#[derive(Clone, Debug)]
pub struct FpSeed {
    pub id: String,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub gx: u64,
    pub gy: u64,
    pub k_orb: usize,
    pub seed: u64,
}

#[derive(Clone, Debug)]
pub struct ExtrapSeed {
    pub id: String,
    pub n: u32,
    pub log2_r: f64,
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub koblitz_targets_per_curve: usize,
    pub fp_targets_per_curve: usize,
    pub frobenius_check_samples_per_curve: usize,
    pub k_retune_multipliers: Vec<f64>,
    pub koblitz_curves: Vec<KoblitzSeed>,
    pub fp_curves: Vec<FpSeed>,
    pub extrapolation_curves: Vec<ExtrapSeed>,
}

#[derive(Clone, Debug)]
enum JVal {
    Null,
    Bool,
    Num(f64),
    Str(String),
    Arr(Vec<JVal>),
    Obj(Vec<(String, JVal)>),
}

impl JVal {
    fn get(&self, key: &str) -> &JVal {
        match self {
            JVal::Obj(entries) => entries
                .iter()
                .find(|(k, _)| k == key)
                .map(|(_, v)| v)
                .unwrap_or_else(|| panic!("missing JSON key: {key}")),
            _ => panic!("expected JSON object when accessing {key}"),
        }
    }

    fn as_f64(&self) -> f64 {
        match self {
            JVal::Num(v) => *v,
            _ => panic!("expected JSON number"),
        }
    }

    fn as_u64(&self) -> u64 {
        self.as_f64() as u64
    }

    fn as_i64(&self) -> i64 {
        self.as_f64() as i64
    }

    fn as_str(&self) -> &str {
        match self {
            JVal::Str(s) => s,
            _ => panic!("expected JSON string"),
        }
    }

    fn as_arr(&self) -> &[JVal] {
        match self {
            JVal::Arr(a) => a,
            _ => panic!("expected JSON array"),
        }
    }
}

struct Parser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> Parser<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn parse_val(&mut self) -> JVal {
        self.skip_ws();
        match self.bytes[self.pos] {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => JVal::Str(self.parse_str()),
            b't' => {
                self.pos += 4;
                JVal::Bool
            }
            b'f' => {
                self.pos += 5;
                JVal::Bool
            }
            b'n' => {
                self.pos += 4;
                JVal::Null
            }
            _ => JVal::Num(self.parse_num()),
        }
    }

    fn parse_obj(&mut self) -> JVal {
        self.pos += 1; // '{'
        let mut out = Vec::new();
        loop {
            self.skip_ws();
            if self.bytes[self.pos] == b'}' {
                self.pos += 1;
                break;
            }
            let k = self.parse_str();
            self.skip_ws();
            assert_eq!(self.bytes[self.pos], b':');
            self.pos += 1;
            let v = self.parse_val();
            out.push((k, v));
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
        JVal::Obj(out)
    }

    fn parse_arr(&mut self) -> JVal {
        self.pos += 1; // '['
        let mut out = Vec::new();
        loop {
            self.skip_ws();
            if self.bytes[self.pos] == b']' {
                self.pos += 1;
                break;
            }
            out.push(self.parse_val());
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
        JVal::Arr(out)
    }

    fn parse_str(&mut self) -> String {
        assert_eq!(self.bytes[self.pos], b'"');
        self.pos += 1;
        let mut s = String::new();
        while self.bytes[self.pos] != b'"' {
            if self.bytes[self.pos] == b'\\' {
                self.pos += 1;
            }
            s.push(self.bytes[self.pos] as char);
            self.pos += 1;
        }
        self.pos += 1;
        s
    }

    fn parse_num(&mut self) -> f64 {
        let start = self.pos;
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b.is_ascii_digit() || b == b'-' || b == b'+' || b == b'.' || b == b'e' || b == b'E' {
                self.pos += 1;
            } else {
                break;
            }
        }
        let slice = core::str::from_utf8(&self.bytes[start..self.pos]).unwrap();
        slice.parse::<f64>().unwrap()
    }
}

pub fn parse_seeds_json(text: &str) -> SeedsConfig {
    let mut p = Parser {
        bytes: text.as_bytes(),
        pos: 0,
    };
    let root = p.parse_val();
    let k_retune_multipliers = root
        .get("k_retune_multipliers")
        .as_arr()
        .iter()
        .map(JVal::as_f64)
        .collect();
    let koblitz_curves = root
        .get("koblitz_curves")
        .as_arr()
        .iter()
        .map(|v| KoblitzSeed {
            id: v.get("id").as_str().to_string(),
            n: v.get("n").as_u64() as u32,
            a: v.get("a").as_u64() as u32,
            mu: v.get("mu").as_i64(),
            poly: v.get("poly").as_u64() as u32,
            cofactor: v.get("cofactor").as_u64(),
            r: v.get("r").as_u64(),
            gx: v.get("gx").as_u64() as u32,
            gy: v.get("gy").as_u64() as u32,
            lambda_tau: v.get("lambda_tau").as_u64(),
            n_orbits: v.get("n_orbits").as_u64(),
            k_orb: v.get("k_orb").as_u64() as usize,
            seed: v.get("seed").as_u64(),
        })
        .collect();
    let fp_curves = root
        .get("fp_curves")
        .as_arr()
        .iter()
        .map(|v| FpSeed {
            id: v.get("id").as_str().to_string(),
            bits: v.get("bits").as_u64() as u32,
            p: v.get("p").as_u64(),
            a: v.get("a").as_u64(),
            b: v.get("b").as_u64(),
            r: v.get("r").as_u64(),
            gx: v.get("gx").as_u64(),
            gy: v.get("gy").as_u64(),
            k_orb: v.get("k_orb").as_u64() as usize,
            seed: v.get("seed").as_u64(),
        })
        .collect();
    let extrapolation_curves = root
        .get("extrapolation_curves")
        .as_arr()
        .iter()
        .map(|v| ExtrapSeed {
            id: v.get("id").as_str().to_string(),
            n: v.get("n").as_u64() as u32,
            log2_r: v.get("log2_r").as_f64(),
        })
        .collect();
    SeedsConfig {
        koblitz_targets_per_curve: root.get("koblitz_targets_per_curve").as_u64() as usize,
        fp_targets_per_curve: root.get("fp_targets_per_curve").as_u64() as usize,
        frobenius_check_samples_per_curve: root.get("frobenius_check_samples_per_curve").as_u64()
            as usize,
        k_retune_multipliers,
        koblitz_curves,
        fp_curves,
        extrapolation_curves,
    }
}
