//! Deterministic SplitMix64 PRNG and minimal zero-dep seed manifest reader.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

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

    /// Uniform integer in `[0, bound)` using rejection sampling (no modulo bias).
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0, "gen_range bound must be positive");
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    /// Uniform integer in `[1, bound)` for `bound >= 2`.
    pub fn gen_nonzero(&mut self, bound: u64) -> u64 {
        assert!(bound >= 2, "gen_nonzero bound must be >= 2");
        1 + self.gen_range(bound - 1)
    }
}

#[derive(Clone, Debug)]
pub struct SeedStreams {
    pub map: BTreeMap<String, u64>,
}

impl SeedStreams {
    pub fn from_file(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("failed to read seeds file {}: {}", path.display(), e))?;
        Self::parse_json_u64_fields(&text)
    }

    pub fn parse_json_u64_fields(text: &str) -> Result<Self, String> {
        let mut map = BTreeMap::new();
        for raw_line in text.lines() {
            let line = raw_line.trim().trim_end_matches(',');
            if let Some((k_part, v_part)) = line.split_once(':') {
                let k = k_part.trim().trim_matches('"');
                let v = v_part.trim().trim_end_matches(',');
                if !k.is_empty() && v.chars().all(|c| c.is_ascii_digit()) && !v.is_empty() {
                    if let Ok(num) = v.parse::<u64>() {
                        map.insert(k.to_string(), num);
                    }
                }
            }
        }
        if map.is_empty() {
            return Err("no numeric seed streams found in manifest".to_string());
        }
        Ok(Self { map })
    }

    pub fn get(&self, key: &str) -> u64 {
        *self
            .map
            .get(key)
            .unwrap_or_else(|| panic!("missing seed stream key: {key}"))
    }
}
