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
        assert!(bound > 0, "bound must be > 0");
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub streams: BTreeMap<String, u64>,
    pub panel1_n: Vec<usize>,
    pub panel1_codes_per_n: usize,
    pub panel1_w: Vec<usize>,
    pub panel1_stern_p: usize,
    pub panel1_max_prange_iters: usize,
    pub panel1_max_stern_iters: usize,
    pub panel2_curve_bits: Vec<u32>,
    pub panel2_targets_per_curve: usize,
    pub panel2_target_weight: usize,
    pub panel2_max_stern_partitions: usize,
    pub panel2_rho_walk_width: usize,
    pub panel2_rho_max_restarts: usize,
    pub panel3_curve_bits: Vec<u32>,
    pub panel3_generic_per_bit: usize,
    pub panel3_j0_per_bit: usize,
    pub panel3_nonlin_pairs_per_curve: usize,
    pub panel3_coord_prange_infosets_per_curve: usize,
    pub panel3_cold_keys_per_curve: usize,
    pub panel3_mi_bins: usize,
    pub panel4_rho_targets_per_curve: usize,
    pub panel4_weight_oracle_targets_per_curve: usize,
    pub panel4_rho_walk_width: usize,
    pub panel4_rho_max_restarts: usize,
    pub panel4_max_weight_oracle_partitions: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let idx = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[idx + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("bad u64 for {key}: {e}"))
}

fn extract_str(text: &str, key: &str) -> String {
    let pat = format!("\"{key}\"");
    let idx = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[idx + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    assert!(after.starts_with('"'), "expected string for {key}");
    let body = &after[1..];
    let end = body.find('"').expect("unterminated string");
    body[..end].to_string()
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{key}\"");
    let idx = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[idx + pat.len()..];
    let lbr = rest.find('[').expect("missing [");
    let rbr = rest[lbr + 1..].find(']').expect("missing ]");
    let inside = &rest[lbr + 1..lbr + 1 + rbr];
    inside
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("bad int in array"))
        .collect()
}

fn extract_block<'a>(text: &'a str, key: &str) -> &'a str {
    let pat = format!("\"{key}\"");
    let idx = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing block {key}"));
    let rest = &text[idx + pat.len()..];
    let lb = rest.find('{').expect("missing {");
    let mut depth = 0usize;
    for (offset, ch) in rest[lb..].char_indices() {
        match ch {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    return &rest[lb..=lb + offset];
                }
            }
            _ => {}
        }
    }
    panic!("unbalanced braces in block {key}");
}

impl SeedsConfig {
    pub fn parse(text: &str) -> Self {
        let streams_blk = extract_block(text, "streams");
        let stream_keys = [
            "panel1_f2_codes",
            "panel1_prange_trials",
            "panel1_stern_trials",
            "panel2_curves",
            "panel2_w4_targets",
            "panel2_stern_partitions",
            "panel2_rho_walks",
            "panel3_cold_curves",
            "panel3_nonlin_pairs",
            "panel3_prange_probes",
            "panel3_cold_keys",
            "panel4_rho_targets",
            "panel4_rho_walks",
            "panel4_weight_oracle_targets",
            "panel4_weight_oracle_partitions",
        ];
        let mut streams = BTreeMap::new();
        for k in stream_keys {
            streams.insert(k.to_string(), extract_u64(streams_blk, k));
        }

        let p1 = extract_block(text, "panel1_params");
        let p2 = extract_block(text, "panel2_params");
        let p3 = extract_block(text, "panel3_params");
        let p4 = extract_block(text, "panel4_params");

        Self {
            study_id: extract_str(text, "study_id"),
            master_seed: extract_u64(text, "master_seed"),
            streams,
            panel1_n: extract_u64_array(p1, "code_lengths_n")
                .into_iter()
                .map(|v| v as usize)
                .collect(),
            panel1_codes_per_n: extract_u64(p1, "codes_per_n") as usize,
            panel1_w: extract_u64_array(p1, "weights_w")
                .into_iter()
                .map(|v| v as usize)
                .collect(),
            panel1_stern_p: extract_u64(p1, "stern_p") as usize,
            panel1_max_prange_iters: extract_u64(p1, "max_prange_iters") as usize,
            panel1_max_stern_iters: extract_u64(p1, "max_stern_iters") as usize,
            panel2_curve_bits: extract_u64_array(p2, "curve_bits")
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            panel2_targets_per_curve: extract_u64(p2, "targets_per_curve") as usize,
            panel2_target_weight: extract_u64(p2, "target_hamming_weight") as usize,
            panel2_max_stern_partitions: extract_u64(p2, "max_stern_partitions") as usize,
            panel2_rho_walk_width: extract_u64(p2, "rho_walk_width") as usize,
            panel2_rho_max_restarts: extract_u64(p2, "rho_max_restarts") as usize,
            panel3_curve_bits: extract_u64_array(p3, "curve_bits")
                .into_iter()
                .map(|v| v as u32)
                .collect(),
            panel3_generic_per_bit: extract_u64(p3, "generic_per_bit") as usize,
            panel3_j0_per_bit: extract_u64(p3, "j0_per_bit") as usize,
            panel3_nonlin_pairs_per_curve: extract_u64(p3, "nonlin_pairs_per_curve") as usize,
            panel3_coord_prange_infosets_per_curve: extract_u64(
                p3,
                "coord_prange_infosets_per_curve",
            ) as usize,
            panel3_cold_keys_per_curve: extract_u64(p3, "cold_keys_per_curve") as usize,
            panel3_mi_bins: extract_u64(p3, "mi_bins") as usize,
            panel4_rho_targets_per_curve: extract_u64(p4, "rho_targets_per_curve") as usize,
            panel4_weight_oracle_targets_per_curve: extract_u64(
                p4,
                "weight_oracle_targets_per_curve",
            ) as usize,
            panel4_rho_walk_width: extract_u64(p4, "rho_walk_width") as usize,
            panel4_rho_max_restarts: extract_u64(p4, "rho_max_restarts") as usize,
            panel4_max_weight_oracle_partitions: extract_u64(p4, "max_weight_oracle_partitions")
                as usize,
        }
    }

    pub fn stream(&self, name: &str) -> SplitMix64 {
        let seed = *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("unknown stream {name}"));
        SplitMix64::new(seed)
    }
}
