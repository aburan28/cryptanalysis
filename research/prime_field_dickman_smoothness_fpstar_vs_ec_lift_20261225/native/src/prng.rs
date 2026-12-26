#![forbid(unsafe_code)]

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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    #[inline]
    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo <= hi);
        lo + self.gen_range(hi - lo + 1)
    }
}

#[derive(Clone, Debug)]
#[allow(dead_code)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub se_slope: f64,
    pub r2: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n == ys.len() && n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let r = ys[i] - (intercept + slope * xs[i]);
        sse += r * r;
    }
    let se_slope = if n > 2 && sxx > 0.0 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    OlsFit {
        slope,
        intercept,
        se_slope,
        r2,
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub streams: BTreeMap<String, u64>,
    pub panel1_bits: Vec<u32>,
    pub panel1_targets: usize,
    pub panel2_bits: Vec<u32>,
    pub panel2_u_grid: Vec<u32>,
    pub panel2_smooth_samples: usize,
    pub panel2_hom_triples: usize,
    pub panel2_ec_m2_u2: usize,
    pub panel2_ec_m2_u34: usize,
    pub panel3_bits: Vec<u32>,
    pub panel3_ec_m2_max_bits: u32,
    pub panel3_targets: usize,
}

impl SeedsConfig {
    pub fn stream(&self, name: &str) -> u64 {
        *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing stream seed: {name}"))
    }
}

fn find_key_value<'a>(text: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    rest[colon + 1..].trim_start()
}

fn parse_u64_field(text: &str, key: &str) -> u64 {
    let s = find_key_value(text, key);
    let end = s
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(s.len());
    s[..end].parse::<u64>().expect("parse u64 field")
}

fn parse_u32_array(text: &str, key: &str) -> Vec<u32> {
    let s = find_key_value(text, key);
    let open = s.find('[').expect("missing [");
    let close = s[open..].find(']').expect("missing ]") + open;
    s[open + 1..close]
        .split(',')
        .filter(|x| !x.trim().is_empty())
        .map(|x| x.trim().parse::<u32>().expect("parse u32 element"))
        .collect()
}

fn parse_object_slice<'a>(text: &'a str, key: &str) -> &'a str {
    let s = find_key_value(text, key);
    let open = s.find('{').expect("missing {");
    let mut depth = 0usize;
    for (idx, ch) in s[open..].char_indices() {
        match ch {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    return &s[open..=open + idx];
                }
            }
            _ => {}
        }
    }
    panic!("unclosed object for {key}");
}

pub fn load_seeds_config(path: &str) -> SeedsConfig {
    let raw = std::fs::read_to_string(path).expect("read SEEDS.json");
    let streams_obj = parse_object_slice(&raw, "streams");
    let mut streams = BTreeMap::new();
    for line in streams_obj.lines() {
        let t = line.trim();
        if let Some(rest) = t.strip_prefix('"')
            && let Some(q_end) = rest.find('"')
        {
            let k = &rest[..q_end];
            if let Some(colon) = rest[q_end + 1..].find(':') {
                let vpart = rest[q_end + 1 + colon + 1..].trim();
                let digits_end = vpart
                    .find(|c: char| !c.is_ascii_digit())
                    .unwrap_or(vpart.len());
                if digits_end > 0 {
                    let v = vpart[..digits_end].parse::<u64>().expect("stream seed u64");
                    streams.insert(k.to_string(), v);
                }
            }
        }
    }
    let p1 = parse_object_slice(&raw, "panel1_params");
    let p2 = parse_object_slice(&raw, "panel2_params");
    let p3 = parse_object_slice(&raw, "panel3_params");

    SeedsConfig {
        streams,
        panel1_bits: parse_u32_array(p1, "bit_schedule"),
        panel1_targets: parse_u64_field(p1, "targets_per_bit") as usize,
        panel2_bits: parse_u32_array(p2, "bit_schedule"),
        panel2_u_grid: parse_u32_array(p2, "u_grid"),
        panel2_smooth_samples: parse_u64_field(p2, "smooth_samples_per_bit") as usize,
        panel2_hom_triples: parse_u64_field(p2, "homomorphism_triples_per_bit") as usize,
        panel2_ec_m2_u2: parse_u64_field(p2, "ec_m2_existential_samples_u2") as usize,
        panel2_ec_m2_u34: parse_u64_field(p2, "ec_m2_existential_samples_u34") as usize,
        panel3_bits: parse_u32_array(p3, "bit_schedule"),
        panel3_ec_m2_max_bits: parse_u64_field(p3, "ec_m2_max_bits") as u32,
        panel3_targets: parse_u64_field(p3, "targets_per_bit") as usize,
    }
}
