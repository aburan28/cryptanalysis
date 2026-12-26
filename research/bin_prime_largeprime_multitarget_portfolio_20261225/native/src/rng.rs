//! Deterministic SplitMix64 PRNG, lightweight SEEDS.json parser, and OLS statistics.

use std::collections::HashMap;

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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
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

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        lo + self.gen_range(hi - lo + 1)
    }
}

/// Ordinary least squares linear regression: y = intercept + slope * x.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub slope_se: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n < 2 {
        return OlsFit {
            slope: 0.0,
            intercept: 0.0,
            r2: 0.0,
            slope_se: 0.0,
            ci95_lo: 0.0,
            ci95_hi: 0.0,
            n,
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        rss += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - rss / syy } else { 1.0 };
    let slope_se = if n > 2 && sxx > 0.0 {
        ((rss / (nf - 2.0)) / sxx).sqrt()
    } else {
        0.0
    };
    // Conservative t_{0.975} approx for small n (exact 2.0..2.26 for df >= 10)
    let t_mult = if n <= 4 {
        4.303
    } else if n <= 8 {
        2.447
    } else if n <= 14 {
        2.179
    } else {
        1.96
    };
    OlsFit {
        slope,
        intercept,
        r2,
        slope_se,
        ci95_lo: slope - t_mult * slope_se,
        ci95_hi: slope + t_mult * slope_se,
        n,
    }
}

pub fn mean(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

/// Minimal zero-dep JSON reader tailored for SEEDS.json.
#[derive(Clone, Debug)]
pub struct KoblitzSpec {
    pub id: String,
    pub n: u32,
    pub a: u32,
    pub poly: u64,
    pub cofactor: u64,
    pub r: u64,
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub streams: HashMap<String, u64>,
    pub p1_bit_sizes: Vec<u32>,
    pub p1_primes_per_bit: usize,
    pub p1_targets_per_prime: usize,
    pub p1_rho_replicates: usize,
    pub p2_ep_bit_sizes: Vec<u32>,
    pub p2_ep_curves_per_bit: usize,
    pub p2_targets_per_curve: usize,
    pub p2_rho_replicates: usize,
    pub p2_rho_walks: usize,
    pub p2_koblitz: Vec<KoblitzSpec>,
    pub p3_ep_bit_sizes: Vec<u32>,
    pub p3_ep_curves_per_bit: usize,
    pub p3_batch_sizes: Vec<usize>,
    pub p3_rho_replicates_l1: usize,
    pub p3_rho_replicates_batch: usize,
    pub p3_p_ic_grid: Vec<f64>,
    pub p3_seq_cutoffs: Vec<f64>,
    pub nwue_low: f64,
    pub nwue_high: f64,
    pub nwue_p_low: f64,
    pub nwue_t_ic: f64,
    pub nwue_cutoff: f64,
}

impl SeedsConfig {
    pub fn stream(&self, name: &str) -> u64 {
        *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing stream {name} in SEEDS.json"))
    }
}

#[derive(Clone, Debug)]
enum JVal {
    Str(String),
    Num(f64),
    Arr(Vec<JVal>),
    Obj(Vec<(String, JVal)>),
}

impl JVal {
    fn as_obj(&self) -> &[(String, JVal)] {
        match self {
            JVal::Obj(v) => v,
            _ => panic!("expected JSON object"),
        }
    }
    fn get(&self, key: &str) -> &JVal {
        self.as_obj()
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v)
            .unwrap_or_else(|| panic!("missing key {key}"))
    }
    fn as_str(&self) -> String {
        match self {
            JVal::Str(s) => s.clone(),
            _ => panic!("expected JSON string"),
        }
    }
    fn as_u64(&self) -> u64 {
        match self {
            JVal::Num(x) => *x as u64,
            _ => panic!("expected JSON number"),
        }
    }
    fn as_f64(&self) -> f64 {
        match self {
            JVal::Num(x) => *x,
            _ => panic!("expected JSON number"),
        }
    }
    fn as_arr(&self) -> &[JVal] {
        match self {
            JVal::Arr(v) => v,
            _ => panic!("expected JSON array"),
        }
    }
}

struct JParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> JParser<'a> {
    fn new(s: &'a str) -> Self {
        Self {
            bytes: s.as_bytes(),
            pos: 0,
        }
    }
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }
    fn peek(&mut self) -> u8 {
        self.skip_ws();
        self.bytes[self.pos]
    }
    fn parse_val(&mut self) -> JVal {
        match self.peek() {
            b'"' => JVal::Str(self.parse_str()),
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            _ => JVal::Num(self.parse_num()),
        }
    }
    fn parse_str(&mut self) -> String {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], b'"');
        self.pos += 1;
        let mut out = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            self.pos += 1;
            if b == b'"' {
                return out;
            }
            if b == b'\\' {
                let esc = self.bytes[self.pos];
                self.pos += 1;
                out.push(esc as char);
            } else {
                out.push(b as char);
            }
        }
        panic!("unterminated JSON string");
    }
    fn parse_num(&mut self) -> f64 {
        self.skip_ws();
        let start = self.pos;
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b.is_ascii_digit() || b == b'-' || b == b'+' || b == b'.' || b == b'e' || b == b'E' {
                self.pos += 1;
            } else {
                break;
            }
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos]).unwrap();
        s.parse::<f64>().unwrap()
    }
    fn parse_arr(&mut self) -> JVal {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], b'[');
        self.pos += 1;
        let mut items = Vec::new();
        if self.peek() == b']' {
            self.pos += 1;
            return JVal::Arr(items);
        }
        loop {
            items.push(self.parse_val());
            match self.peek() {
                b',' => self.pos += 1,
                b']' => {
                    self.pos += 1;
                    return JVal::Arr(items);
                }
                c => panic!("unexpected char {} in array", c as char),
            }
        }
    }
    fn parse_obj(&mut self) -> JVal {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], b'{');
        self.pos += 1;
        let mut pairs = Vec::new();
        if self.peek() == b'}' {
            self.pos += 1;
            return JVal::Obj(pairs);
        }
        loop {
            let k = self.parse_str();
            self.skip_ws();
            assert_eq!(self.bytes[self.pos], b':');
            self.pos += 1;
            let v = self.parse_val();
            pairs.push((k, v));
            match self.peek() {
                b',' => self.pos += 1,
                b'}' => {
                    self.pos += 1;
                    return JVal::Obj(pairs);
                }
                c => panic!("unexpected char {} in object", c as char),
            }
        }
    }
}

pub fn parse_seeds_json(src: &str) -> SeedsConfig {
    let root = JParser::new(src).parse_val();
    let mut streams = HashMap::new();
    for (k, v) in root.get("streams").as_obj() {
        streams.insert(k.clone(), v.as_u64());
    }
    let p1 = root.get("panel1_fp_star");
    let p2_ep = root.get("panel2_ep_curves");
    let p2_kob = root.get("panel2_koblitz_curves");
    let p3 = root.get("panel3_multi_target");
    let nwue = p3.get("nwue_control");

    let mut koblitz = Vec::new();
    for item in p2_kob.as_arr() {
        let hex_s = item.get("poly_hex").as_str();
        let poly = u64::from_str_radix(hex_s.trim_start_matches("0x"), 16).unwrap();
        koblitz.push(KoblitzSpec {
            id: item.get("id").as_str(),
            n: item.get("n").as_u64() as u32,
            a: item.get("a").as_u64() as u32,
            poly,
            cofactor: item.get("cofactor").as_u64(),
            r: item.get("r").as_u64(),
        });
    }

    SeedsConfig {
        study_id: root.get("study_id").as_str(),
        master_seed: root.get("master_seed").as_u64(),
        streams,
        p1_bit_sizes: p1
            .get("bit_sizes")
            .as_arr()
            .iter()
            .map(|v| v.as_u64() as u32)
            .collect(),
        p1_primes_per_bit: p1.get("primes_per_bit_size").as_u64() as usize,
        p1_targets_per_prime: p1.get("targets_per_prime").as_u64() as usize,
        p1_rho_replicates: p1.get("rho_replicates").as_u64() as usize,
        p2_ep_bit_sizes: p2_ep
            .get("bit_sizes")
            .as_arr()
            .iter()
            .map(|v| v.as_u64() as u32)
            .collect(),
        p2_ep_curves_per_bit: p2_ep.get("curves_per_bit_size").as_u64() as usize,
        p2_targets_per_curve: p2_ep.get("targets_per_curve").as_u64() as usize,
        p2_rho_replicates: p2_ep.get("rho_replicates").as_u64() as usize,
        p2_rho_walks: p2_ep.get("rho_walks").as_u64() as usize,
        p2_koblitz: koblitz,
        p3_ep_bit_sizes: p3
            .get("ep_bit_sizes")
            .as_arr()
            .iter()
            .map(|v| v.as_u64() as u32)
            .collect(),
        p3_ep_curves_per_bit: p3.get("ep_curves_per_bit_size").as_u64() as usize,
        p3_batch_sizes: p3
            .get("batch_sizes")
            .as_arr()
            .iter()
            .map(|v| v.as_u64() as usize)
            .collect(),
        p3_rho_replicates_l1: p3.get("rho_replicates_l1").as_u64() as usize,
        p3_rho_replicates_batch: p3.get("rho_replicates_batch").as_u64() as usize,
        p3_p_ic_grid: p3
            .get("portfolio_p_ic_grid")
            .as_arr()
            .iter()
            .map(JVal::as_f64)
            .collect(),
        p3_seq_cutoffs: p3
            .get("portfolio_seq_cutoffs")
            .as_arr()
            .iter()
            .map(JVal::as_f64)
            .collect(),
        nwue_low: nwue.get("low_val").as_f64(),
        nwue_high: nwue.get("high_val").as_f64(),
        nwue_p_low: nwue.get("p_low").as_f64(),
        nwue_t_ic: nwue.get("t_ic").as_f64(),
        nwue_cutoff: nwue.get("cutoff_t0").as_f64(),
    }
}
