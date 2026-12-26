use std::collections::BTreeMap;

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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn gen_nonzero(&mut self, bound: u64) -> u64 {
        assert!(bound > 1);
        1 + self.gen_range(bound - 1)
    }
}

#[derive(Clone, Debug)]
pub struct SeedManifest {
    pub master_seed: u64,
    pub streams: BTreeMap<String, u64>,
    pub composite_curve_bit_schedule: Vec<u32>,
    pub prime_curve_bit_schedule: Vec<u32>,
    pub dep_q_grid: Vec<usize>,
    pub panel2_q_grid: Vec<usize>,
    pub trials_per_curve_3a: usize,
    pub pool_size_3a: usize,
    pub mi_bins_3a: usize,
    pub known_key_pool_size_3b: usize,
    pub rho_seeds_per_curve: usize,
    pub omdl_q: usize,
}

impl SeedManifest {
    pub fn stream(&self, name: &str) -> u64 {
        *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing stream {name} in SEEDS.json"))
    }
}

fn find_key_pos(text: &str, key: &str) -> usize {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let after = &text[pos + needle.len()..];
    let colon = after
        .find(':')
        .unwrap_or_else(|| panic!("missing ':' after key {key}"));
    pos + needle.len() + colon + 1
}

fn parse_u64_at(text: &str, key: &str) -> u64 {
    let start = find_key_pos(text, key);
    let s = text[start..].trim_start();
    let end = s
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(s.len());
    s[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("failed parsing u64 for {key}: {e}"))
}

fn parse_u32_array(text: &str, key: &str) -> Vec<u32> {
    let start = find_key_pos(text, key);
    let s = text[start..].trim_start();
    assert!(s.starts_with('['), "expected array for {key}");
    let close = s
        .find(']')
        .unwrap_or_else(|| panic!("unclosed array for {key}"));
    let inner = &s[1..close];
    inner
        .split(',')
        .map(str::trim)
        .filter(|tok| !tok.is_empty())
        .map(|tok| {
            tok.parse::<u32>()
                .unwrap_or_else(|e| panic!("failed parsing array element {tok} for {key}: {e}"))
        })
        .collect()
}

fn parse_streams(text: &str) -> BTreeMap<String, u64> {
    let start = find_key_pos(text, "streams");
    let s = text[start..].trim_start();
    assert!(s.starts_with('{'), "expected object for streams");
    let close = s.find('}').expect("unclosed streams object");
    let inner = &s[1..close];
    let mut map = BTreeMap::new();
    for part in inner.split(',') {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        let colon = p.find(':').expect("expected ':' in streams entry");
        let k = p[..colon].trim().trim_matches('"').to_string();
        let v = p[colon + 1..]
            .trim()
            .parse::<u64>()
            .unwrap_or_else(|e| panic!("bad u64 for stream {k}: {e}"));
        map.insert(k, v);
    }
    map
}

pub fn parse_seeds_json(text: &str) -> SeedManifest {
    SeedManifest {
        master_seed: parse_u64_at(text, "master_seed"),
        streams: parse_streams(text),
        composite_curve_bit_schedule: parse_u32_array(text, "composite_curve_bit_schedule"),
        prime_curve_bit_schedule: parse_u32_array(text, "prime_curve_bit_schedule"),
        dep_q_grid: parse_u32_array(text, "dep_q_grid")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        panel2_q_grid: parse_u32_array(text, "q_grid")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        trials_per_curve_3a: parse_u64_at(text, "trials_per_curve_3a") as usize,
        pool_size_3a: parse_u64_at(text, "pool_size_3a") as usize,
        mi_bins_3a: parse_u64_at(text, "mi_bins_3a") as usize,
        known_key_pool_size_3b: parse_u64_at(text, "known_key_pool_size_3b") as usize,
        rho_seeds_per_curve: parse_u64_at(text, "rho_seeds_per_curve") as usize,
        omdl_q: parse_u64_at(text, "omdl_q") as usize,
    }
}
