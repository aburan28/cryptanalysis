#![forbid(unsafe_code)]

use std::collections::BTreeMap;

/// Deterministic SplitMix64 PRNG (matching seeds.manifest/v1 `splitmix64-v1`).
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
    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        // Rejection sampling for exact uniformity
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

/// Minimal zero-dependency parser to extract integer seed values from SEEDS.json.
pub fn parse_seed_streams(json_text: &str) -> BTreeMap<String, u64> {
    let mut map = BTreeMap::new();
    for line in json_text.lines() {
        let trimmed = line.trim().trim_end_matches(',');
        if let Some((lhs, rhs)) = trimmed.split_once(':') {
            let key = lhs.trim().trim_matches('"');
            let val_str = rhs.trim();
            if let Ok(v) = val_str.parse::<u64>() {
                map.insert(key.to_string(), v);
            }
        }
    }
    map
}
