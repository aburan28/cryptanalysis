//! Deterministic SplitMix64 PRNG and zero-dep SEEDS.json loader.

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

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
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
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.next_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedManifest {
    pub study_id: String,
    pub master_seed: u64,
    pub streams: HashMap<String, u64>,
}

impl SeedManifest {
    pub fn parse_json(text: &str) -> Result<Self, String> {
        let study_id = extract_json_string(text, "study_id")
            .ok_or_else(|| "missing study_id in SEEDS.json".to_string())?;
        let master_seed = extract_json_u64(text, "master_seed")
            .ok_or_else(|| "missing master_seed in SEEDS.json".to_string())?;
        let stream_keys = [
            "panel1_monomial_ai1",
            "panel1_planted_ai2",
            "panel2_primes_gen",
            "panel2_linear_predicates",
            "panel2_quadratic_predicates",
            "panel3a_small_curves",
            "panel3b_curves",
            "panel3b_targets",
            "panel4_rho_targets",
            "panel4_rho_walks",
        ];
        let mut streams = HashMap::new();
        for key in stream_keys {
            let val = extract_json_u64(text, key)
                .ok_or_else(|| format!("missing stream seed '{key}' in SEEDS.json"))?;
            streams.insert(key.to_string(), val);
        }
        Ok(Self {
            study_id,
            master_seed,
            streams,
        })
    }

    pub fn rng(&self, stream: &str) -> SplitMix64 {
        let seed = *self
            .streams
            .get(stream)
            .unwrap_or_else(|| panic!("unknown stream {stream}"));
        SplitMix64::new(seed)
    }
}

fn extract_json_string(text: &str, key: &str) -> Option<String> {
    let needle = format!("\"{key}\"");
    let pos = text.find(&needle)?;
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':')?;
    let after = rest[colon + 1..].trim_start();
    let stripped = after.strip_prefix('"')?;
    let end = stripped.find('"')?;
    Some(stripped[..end].to_string())
}

fn extract_json_u64(text: &str, key: &str) -> Option<u64> {
    let needle = format!("\"{key}\"");
    let pos = text.find(&needle)?;
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':')?;
    let after = rest[colon + 1..].trim_start();
    let digits: String = after.chars().take_while(|c| c.is_ascii_digit()).collect();
    if digits.is_empty() {
        return None;
    }
    digits.parse::<u64>().ok()
}
