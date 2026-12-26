#![forbid(unsafe_code)]

use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG (matching SEEDS.json `splitmix64-v1`).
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
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_in(&mut self, lo: u64, hi_excl: u64) -> u64 {
        lo + self.gen_range(hi_excl - lo)
    }
}

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub streams: HashMap<String, u64>,
}

impl SeedConfig {
    /// Zero-dep parser for SEEDS.json reading `study_id`, `master_seed`, and `streams`.
    pub fn parse_json(text: &str) -> Result<Self, String> {
        let study_id = extract_string_field(text, "study_id")
            .ok_or_else(|| "missing study_id in SEEDS.json".to_string())?;
        let master_seed = extract_u64_field(text, "master_seed")
            .ok_or_else(|| "missing master_seed in SEEDS.json".to_string())?;
        let mut streams = HashMap::new();
        let streams_pos = text
            .find("\"streams\"")
            .ok_or_else(|| "missing streams in SEEDS.json".to_string())?;
        let rest = &text[streams_pos..];
        let open = rest
            .find('{')
            .ok_or_else(|| "malformed streams object".to_string())?;
        let close = rest[open..]
            .find('}')
            .ok_or_else(|| "unclosed streams object".to_string())?;
        let block = &rest[open + 1..open + close];
        for line in block.split(',') {
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if let Some(colon) = trimmed.find(':') {
                let key = trimmed[..colon].trim().trim_matches('"').to_string();
                let val_str = trimmed[colon + 1..].trim();
                let val: u64 = val_str
                    .parse()
                    .map_err(|_| format!("bad u64 for stream {key}: {val_str}"))?;
                streams.insert(key, val);
            }
        }
        Ok(Self {
            study_id,
            master_seed,
            streams,
        })
    }

    pub fn stream(&self, name: &str) -> SplitMix64 {
        let s = self
            .streams
            .get(name)
            .copied()
            .unwrap_or_else(|| self.master_seed.wrapping_add(1));
        SplitMix64::new(s)
    }
}

fn extract_string_field(text: &str, field: &str) -> Option<String> {
    let needle = format!("\"{field}\"");
    let pos = text.find(&needle)?;
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':')?;
    let after = rest[colon + 1..].trim_start();
    let q1 = after.find('"')?;
    let tail = &after[q1 + 1..];
    let q2 = tail.find('"')?;
    Some(tail[..q2].to_string())
}

fn extract_u64_field(text: &str, field: &str) -> Option<u64> {
    let needle = format!("\"{field}\"");
    let pos = text.find(&needle)?;
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':')?;
    let after = rest[colon + 1..].trim_start();
    let digits: String = after
        .chars()
        .take_while(|c| c.is_ascii_digit())
        .collect();
    digits.parse().ok()
}
