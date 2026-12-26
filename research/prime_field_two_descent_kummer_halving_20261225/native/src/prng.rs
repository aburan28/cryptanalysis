//! Deterministic `splitmix64-v1` PRNG and minimal zero-dep JSON reader for `SEEDS.json`.

use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    #[must_use]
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0, "bound must be > 0");
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn gen_range_1(&mut self, upper_exclusive: u64) -> u64 {
        assert!(upper_exclusive > 1);
        1 + self.gen_range(upper_exclusive - 1)
    }
}

#[derive(Clone, Debug)]
pub struct EvenSpec {
    pub e: u32,
    pub bits: u32,
}

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub streams: HashMap<String, u64>,
    pub panel1_even_schedule: Vec<EvenSpec>,
    pub panel1_full2tor_bits: Vec<u32>,
    pub hom_pairs_per_curve: usize,
    pub lsb_targets_per_curve: usize,
    pub halving_mult_queries_per_curve: usize,
    pub ph_targets_per_curve: usize,
    pub num_char0_curves: usize,
    pub good_reduction_prime_bits: Vec<u32>,
    pub panel3_prime_bit_schedule: Vec<u32>,
    pub halving_oracle_queries_per_curve: usize,
    pub chain_targets_per_curve: usize,
    pub chain_depth: usize,
    pub benchmark_bits: Vec<u32>,
    pub curves_per_bit: usize,
    pub targets_per_curve: usize,
    pub rho_walk_width: usize,
    pub halving_rho_half_partitions: usize,
}

impl SeedConfig {
    pub fn stream(&self, name: &str) -> u64 {
        *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing stream {name}"))
    }
}

#[derive(Clone, Debug)]
enum JVal {
    Str(String),
    Num(u64),
    Arr(Vec<JVal>),
    Obj(HashMap<String, JVal>),
}

struct Parser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> Parser<'a> {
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

    fn expect(&mut self, ch: u8) {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], ch, "unexpected json byte at {}", self.pos);
        self.pos += 1;
    }

    fn parse_str(&mut self) -> String {
        self.expect(b'"');
        let start = self.pos;
        while self.bytes[self.pos] != b'"' {
            self.pos += 1;
        }
        let s = String::from_utf8(self.bytes[start..self.pos].to_vec()).expect("utf8");
        self.pos += 1;
        s
    }

    fn parse_num(&mut self) -> u64 {
        self.skip_ws();
        let start = self.pos;
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos]).expect("utf8");
        s.parse::<u64>().expect("u64")
    }

    fn parse_val(&mut self) -> JVal {
        match self.peek() {
            b'"' => JVal::Str(self.parse_str()),
            b'{' => {
                self.expect(b'{');
                let mut map = HashMap::new();
                if self.peek() != b'}' {
                    loop {
                        let k = self.parse_str();
                        self.expect(b':');
                        let v = self.parse_val();
                        map.insert(k, v);
                        if self.peek() == b',' {
                            self.pos += 1;
                        } else {
                            break;
                        }
                    }
                }
                self.expect(b'}');
                JVal::Obj(map)
            }
            b'[' => {
                self.expect(b'[');
                let mut arr = Vec::new();
                if self.peek() != b']' {
                    loop {
                        arr.push(self.parse_val());
                        if self.peek() == b',' {
                            self.pos += 1;
                        } else {
                            break;
                        }
                    }
                }
                self.expect(b']');
                JVal::Arr(arr)
            }
            c if c.is_ascii_digit() => JVal::Num(self.parse_num()),
            other => panic!("unexpected json char {} at {}", other as char, self.pos),
        }
    }
}

fn as_obj(v: &JVal) -> &HashMap<String, JVal> {
    match v {
        JVal::Obj(m) => m,
        _ => panic!("expected object"),
    }
}

fn as_arr(v: &JVal) -> &[JVal] {
    match v {
        JVal::Arr(a) => a,
        _ => panic!("expected array"),
    }
}

fn as_u64(v: &JVal) -> u64 {
    match v {
        JVal::Num(n) => *n,
        _ => panic!("expected number"),
    }
}

fn as_str(v: &JVal) -> String {
    match v {
        JVal::Str(s) => s.clone(),
        _ => panic!("expected string"),
    }
}

pub fn load_seeds(path: &str) -> SeedConfig {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("read {path}: {e}"));
    let root = Parser::new(&text).parse_val();
    let obj = as_obj(&root);

    let study_id = as_str(&obj["study_id"]);
    let master_seed = as_u64(&obj["master_seed"]);
    let mut streams = HashMap::new();
    for (k, v) in as_obj(&obj["streams"]) {
        streams.insert(k.clone(), as_u64(v));
    }

    let mut panel1_even_schedule = Vec::new();
    for item in as_arr(&obj["panel1_even_schedule"]) {
        let m = as_obj(item);
        panel1_even_schedule.push(EvenSpec {
            e: as_u64(&m["e"]) as u32,
            bits: as_u64(&m["bits"]) as u32,
        });
    }
    let panel1_full2tor_bits: Vec<u32> = as_arr(&obj["panel1_full2tor_bits"])
        .iter()
        .map(|v| as_u64(v) as u32)
        .collect();
    let p1 = as_obj(&obj["panel1_params"]);
    let p2 = as_obj(&obj["panel2_params"]);
    let p3 = as_obj(&obj["panel3_params"]);
    let p4 = as_obj(&obj["panel4_params"]);

    let good_reduction_prime_bits: Vec<u32> = as_arr(&p2["good_reduction_prime_bits"])
        .iter()
        .map(|v| as_u64(v) as u32)
        .collect();
    let panel3_prime_bit_schedule: Vec<u32> = as_arr(&obj["panel3_prime_bit_schedule"])
        .iter()
        .map(|v| as_u64(v) as u32)
        .collect();
    let benchmark_bits: Vec<u32> = as_arr(&p4["benchmark_bits"])
        .iter()
        .map(|v| as_u64(v) as u32)
        .collect();

    SeedConfig {
        study_id,
        master_seed,
        streams,
        panel1_even_schedule,
        panel1_full2tor_bits,
        hom_pairs_per_curve: as_u64(&p1["hom_pairs_per_curve"]) as usize,
        lsb_targets_per_curve: as_u64(&p1["lsb_targets_per_curve"]) as usize,
        halving_mult_queries_per_curve: as_u64(&p1["halving_mult_queries_per_curve"]) as usize,
        ph_targets_per_curve: as_u64(&p1["ph_targets_per_curve"]) as usize,
        num_char0_curves: as_u64(&p2["num_char0_curves"]) as usize,
        good_reduction_prime_bits,
        panel3_prime_bit_schedule,
        halving_oracle_queries_per_curve: as_u64(&p3["halving_oracle_queries_per_curve"]) as usize,
        chain_targets_per_curve: as_u64(&p3["chain_targets_per_curve"]) as usize,
        chain_depth: as_u64(&p3["chain_depth"]) as usize,
        benchmark_bits,
        curves_per_bit: as_u64(&p4["curves_per_bit"]) as usize,
        targets_per_curve: as_u64(&p4["targets_per_curve"]) as usize,
        rho_walk_width: as_u64(&p4["rho_walk_width"]) as usize,
        halving_rho_half_partitions: as_u64(&p4["halving_rho_half_partitions"]) as usize,
    }
}
