use std::collections::HashMap;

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
        let threshold = (u64::MAX - bound + 1) % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    #[inline]
    pub fn gen_nonzero_mod(&mut self, m: u64) -> u64 {
        debug_assert!(m > 1);
        1 + self.gen_range(m - 1)
    }
}

/// Deterministic Fiat-Shamir transcript sponge built on SplitMix64 mixing.
#[derive(Clone, Debug)]
pub struct FsTranscript {
    s0: u64,
    s1: u64,
    counter: u64,
}

impl FsTranscript {
    pub fn new(domain_tag: u64) -> Self {
        let mut t = Self {
            s0: 0x243f_6a88_85a3_08d3 ^ domain_tag,
            s1: 0x1319_8a2e_0370_7344 ^ domain_tag.rotate_left(17),
            counter: 0,
        };
        t.permute();
        t
    }

    #[inline]
    fn mix64(mut z: u64) -> u64 {
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    fn permute(&mut self) {
        self.counter = self.counter.wrapping_add(1);
        let a = Self::mix64(self.s0.wrapping_add(self.counter.wrapping_mul(0x9e37_79b9_7f4a_7c15)));
        let b = Self::mix64(self.s1 ^ a.rotate_left(29));
        self.s0 = a ^ b.rotate_left(13);
        self.s1 = b.wrapping_add(a);
    }

    #[inline]
    pub fn absorb_u64(&mut self, v: u64) {
        self.s0 ^= v;
        self.s1 = self.s1.wrapping_add(v.rotate_left(23));
        self.permute();
    }

    /// Derive a deterministic nonzero challenge scalar in `1..order`.
    pub fn challenge_nonzero(&mut self, order: u64) -> u64 {
        debug_assert!(order > 2);
        let span = order - 1;
        let threshold = (u64::MAX - span + 1) % span;
        loop {
            self.permute();
            let r = self.s0 ^ self.s1.rotate_left(7);
            if r >= threshold {
                return 1 + (r % span);
            }
        }
    }
}

/// Minimal zero-dependency parser for `SEEDS.json`.
#[derive(Clone, Debug)]
pub struct SeedsManifest {
    pub study_id: String,
    pub experiment_id: String,
    pub master_seed: u64,
    pub streams: HashMap<String, u64>,
    pub panel1_curve_bit_schedule: Vec<u32>,
    pub cold_curve_bit_schedule: Vec<u32>,
}

impl SeedsManifest {
    pub fn parse(src: &str) -> Result<Self, String> {
        let study_id = extract_json_string(src, "study_id")?;
        let experiment_id = extract_json_string(src, "experiment_id")?;
        let master_seed = extract_json_u64(src, "master_seed")?;
        let streams = extract_json_u64_map(src, "streams")?;
        let panel1_curve_bit_schedule = extract_json_u32_array(src, "panel1_curve_bit_schedule")?;
        let cold_curve_bit_schedule = extract_json_u32_array(src, "cold_curve_bit_schedule")?;
        Ok(Self {
            study_id,
            experiment_id,
            master_seed,
            streams,
            panel1_curve_bit_schedule,
            cold_curve_bit_schedule,
        })
    }

    pub fn stream(&self, key: &str) -> u64 {
        *self
            .streams
            .get(key)
            .unwrap_or_else(|| panic!("missing stream key in SEEDS.json: {key}"))
    }
}

fn find_key_value_start<'a>(src: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{key}\"");
    let pos = src
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let after = &src[pos + needle.len()..];
    let colon = after
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    Ok(after[colon + 1..].trim_start())
}

fn extract_json_string(src: &str, key: &str) -> Result<String, String> {
    let rest = find_key_value_start(src, key)?;
    if !rest.starts_with('"') {
        return Err(format!("expected string for {key}"));
    }
    let body = &rest[1..];
    let end = body
        .find('"')
        .ok_or_else(|| format!("unterminated string for {key}"))?;
    Ok(body[..end].to_string())
}

fn extract_json_u64(src: &str, key: &str) -> Result<u64, String> {
    let rest = find_key_value_start(src, key)?;
    let num_str: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
    num_str
        .parse::<u64>()
        .map_err(|e| format!("failed to parse u64 for {key}: {e}"))
}

fn extract_json_u64_map(src: &str, key: &str) -> Result<HashMap<String, u64>, String> {
    let rest = find_key_value_start(src, key)?;
    if !rest.starts_with('{') {
        return Err(format!("expected object for {key}"));
    }
    let end = rest
        .find('}')
        .ok_or_else(|| format!("unterminated object for {key}"))?;
    let body = &rest[1..end];
    let mut map = HashMap::new();
    for part in body.split(',') {
        let trimmed = part.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut kv = trimmed.splitn(2, ':');
        let k = kv
            .next()
            .ok_or_else(|| "missing map key".to_string())?
            .trim()
            .trim_matches('"')
            .to_string();
        let v_str = kv
            .next()
            .ok_or_else(|| "missing map value".to_string())?
            .trim();
        let v = v_str
            .parse::<u64>()
            .map_err(|e| format!("invalid u64 in {key}.{k}: {e}"))?;
        map.insert(k, v);
    }
    Ok(map)
}

fn extract_json_u32_array(src: &str, key: &str) -> Result<Vec<u32>, String> {
    let rest = find_key_value_start(src, key)?;
    if !rest.starts_with('[') {
        return Err(format!("expected array for {key}"));
    }
    let end = rest
        .find(']')
        .ok_or_else(|| format!("unterminated array for {key}"))?;
    let body = &rest[1..end];
    let mut out = Vec::new();
    for tok in body.split(',') {
        let t = tok.trim();
        if t.is_empty() {
            continue;
        }
        let v = t
            .parse::<u32>()
            .map_err(|e| format!("invalid u32 in {key}: {e}"))?;
        out.push(v);
    }
    Ok(out)
}
