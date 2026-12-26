//! Deterministic SplitMix64 PRNG and zero-dependency SEEDS.json parser.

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

    pub fn gen_nonzero_mod(&mut self, m: u64) -> u64 {
        assert!(m > 1);
        1 + self.gen_range(m - 1)
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub streams: HashMap<String, u64>,
    pub panel1_bits: Vec<u32>,
    pub panel1_batches: Vec<usize>,
    pub panel1_step_table: usize,
    pub panel2_bits: Vec<u32>,
    pub panel2_batches: Vec<usize>,
    pub panel3a_bits: Vec<u32>,
    pub panel3a_targets_per_curve: usize,
    pub panel3a_shifts: Vec<usize>,
    pub panel3a_step_table: usize,
    pub panel3b_targets_per_curve: usize,
    pub panel3b_mi_bins: usize,
    pub panel4_rho_width: usize,
    pub panel4_targets_per_curve: usize,
}

fn find_key_value_slice<'a>(text: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{key}\"");
    let idx = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let after = &text[idx + needle.len()..];
    let colon = after
        .find(':')
        .unwrap_or_else(|| panic!("missing colon after {key}"));
    after[colon + 1..].trim_start()
}

fn parse_u64_after(text: &str, key: &str) -> u64 {
    let s = find_key_value_slice(text, key);
    let end = s
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(s.len());
    s[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for key {key}"))
}

fn parse_usize_vec_after(text: &str, key: &str) -> Vec<usize> {
    let s = find_key_value_slice(text, key);
    assert!(s.starts_with('['), "expected array for {key}");
    let close = s
        .find(']')
        .unwrap_or_else(|| panic!("unterminated array for {key}"));
    s[1..close]
        .split(',')
        .map(|tok| tok.trim())
        .filter(|tok| !tok.is_empty())
        .map(|tok| {
            tok.parse::<usize>()
                .unwrap_or_else(|_| panic!("invalid usize {tok} in {key}"))
        })
        .collect()
}

fn parse_u32_vec_after(text: &str, key: &str) -> Vec<u32> {
    parse_usize_vec_after(text, key)
        .into_iter()
        .map(|v| v as u32)
        .collect()
}

fn extract_object<'a>(text: &'a str, key: &str) -> &'a str {
    let s = find_key_value_slice(text, key);
    assert!(s.starts_with('{'), "expected object for {key}");
    let mut depth = 0usize;
    for (i, ch) in s.char_indices() {
        if ch == '{' {
            depth += 1;
        } else if ch == '}' {
            depth -= 1;
            if depth == 0 {
                return &s[..=i];
            }
        }
    }
    panic!("unterminated object for {key}");
}

impl SeedsConfig {
    pub fn parse(json_text: &str) -> Self {
        let streams_obj = extract_object(json_text, "streams");
        let mut streams = HashMap::new();
        for name in [
            "panel1_curves",
            "panel1_targets",
            "panel1_walks",
            "panel2_curves",
            "panel2_targets",
            "panel3a_curves",
            "panel3a_targets",
            "panel3a_shifts",
            "panel3a_walks",
            "panel3b_targets",
            "panel3b_controls",
            "panel4_rho_walks",
        ] {
            streams.insert(name.to_string(), parse_u64_after(streams_obj, name));
        }

        let p1 = extract_object(json_text, "panel1_params");
        let p2 = extract_object(json_text, "panel2_params");
        let p3a = extract_object(json_text, "panel3a_params");
        let p3b = extract_object(json_text, "panel3b_params");
        let p4 = extract_object(json_text, "panel4_params");

        Self {
            streams,
            panel1_bits: parse_u32_vec_after(p1, "bit_schedule"),
            panel1_batches: parse_usize_vec_after(p1, "batch_sizes"),
            panel1_step_table: parse_u64_after(p1, "step_table_size") as usize,
            panel2_bits: parse_u32_vec_after(p2, "bit_schedule"),
            panel2_batches: parse_usize_vec_after(p2, "batch_sizes"),
            panel3a_bits: parse_u32_vec_after(p3a, "bit_schedule"),
            panel3a_targets_per_curve: parse_u64_after(p3a, "targets_per_curve") as usize,
            panel3a_shifts: parse_usize_vec_after(p3a, "shift_counts"),
            panel3a_step_table: parse_u64_after(p3a, "step_table_size") as usize,
            panel3b_targets_per_curve: parse_u64_after(p3b, "targets_per_curve") as usize,
            panel3b_mi_bins: parse_u64_after(p3b, "mi_bins") as usize,
            panel4_rho_width: parse_u64_after(p4, "rho_walk_width") as usize,
            panel4_targets_per_curve: parse_u64_after(p4, "targets_per_curve") as usize,
        }
    }

    pub fn stream(&self, name: &str) -> u64 {
        *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing stream {name}"))
    }
}
