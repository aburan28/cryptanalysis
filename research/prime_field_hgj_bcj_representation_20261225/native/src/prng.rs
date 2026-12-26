#![forbid(unsafe_code)]

use std::collections::BTreeMap;

/// Deterministic splitmix64-v1 PRNG matching SEEDS.json.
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

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

/// Deterministic splitmix64 hash of a single u64 value (for hash_prefix_x filter).
pub fn splitmix64_hash(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Parse named u64 stream seeds from SEEDS.json (zero dependencies).
pub fn load_stream_seeds(json_text: &str) -> Result<BTreeMap<String, u64>, String> {
    let mut out = BTreeMap::new();
    let idx = json_text
        .find("\"streams\"")
        .ok_or_else(|| "SEEDS.json missing \"streams\" object".to_string())?;
    let rest = &json_text[idx..];
    let open = rest
        .find('{')
        .ok_or_else(|| "SEEDS.json malformed streams block".to_string())?;
    let body = &rest[open + 1..];
    let close = body
        .find('}')
        .ok_or_else(|| "SEEDS.json unclosed streams block".to_string())?;
    for line in body[..close].split(',') {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.splitn(2, ':');
        let k = parts
            .next()
            .ok_or_else(|| "missing stream key".to_string())?
            .trim()
            .trim_matches('"');
        let v_str = parts
            .next()
            .ok_or_else(|| format!("missing stream value for {k}"))?
            .trim();
        let v: u64 = v_str
            .parse()
            .map_err(|e| format!("invalid u64 for stream {k}: {e}"))?;
        out.insert(k.to_string(), v);
    }
    Ok(out)
}
