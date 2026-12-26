//! Deterministic SplitMix64 PRNG and zero-dependency `SEEDS.json` manifest loader.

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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

#[derive(Clone, Debug)]
pub struct SeedsManifest {
    pub study_id: String,
    pub master_seed: u64,
    pub streams: BTreeMap<String, u64>,
    pub k2_bits: Vec<u32>,
    pub k3_bits: Vec<u32>,
    pub k4_bits: Vec<u32>,
    pub k6_bits: Vec<u32>,
    pub bilinearity_pairs_per_curve: usize,
    pub mov_targets_per_curve: usize,
    pub bn_bits: Vec<u32>,
    pub bls12_bits: Vec<u32>,
    pub cliff_log2p_grid: Vec<u32>,
    pub cliff_k_grid: Vec<u32>,
    pub p3_bits: Vec<u32>,
    pub p3_curves_per_bit: usize,
    pub p3_rho_targets_per_bit: usize,
    pub p3_rho_walk_width: usize,
    pub p3_rho_table_size: usize,
}

impl SeedsManifest {
    pub fn stream(&self, name: &str) -> u64 {
        *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing stream {name} in SEEDS.json"))
    }

    pub fn parse(raw: &str) -> Result<Self, String> {
        let study_id = extract_json_string(raw, "study_id")?;
        let master_seed = extract_json_u64(raw, "master_seed")?;
        let streams_block = extract_json_object(raw, "streams")?;
        let mut streams = BTreeMap::new();
        for line in streams_block.lines() {
            let trimmed = line.trim().trim_end_matches(',');
            if trimmed.is_empty() || trimmed == "{" || trimmed == "}" {
                continue;
            }
            if let Some((k, v)) = trimmed.split_once(':') {
                let key = k.trim().trim_matches('"').to_string();
                let val: u64 = v
                    .trim()
                    .parse()
                    .map_err(|e| format!("bad stream u64 for {key}: {e}"))?;
                streams.insert(key, val);
            }
        }
        let p1 = extract_json_object(raw, "panel1_params")?;
        let p2 = extract_json_object(raw, "panel2_params")?;
        let p3 = extract_json_object(raw, "panel3_params")?;
        Ok(Self {
            study_id,
            master_seed,
            streams,
            k2_bits: extract_json_u32_array(&p1, "k2_bit_schedule")?,
            k3_bits: extract_json_u32_array(&p1, "k3_bit_schedule")?,
            k4_bits: extract_json_u32_array(&p1, "k4_bit_schedule")?,
            k6_bits: extract_json_u32_array(&p1, "k6_bit_schedule")?,
            bilinearity_pairs_per_curve: extract_json_u64(&p1, "bilinearity_pairs_per_curve")?
                as usize,
            mov_targets_per_curve: extract_json_u64(&p1, "mov_targets_per_curve")? as usize,
            bn_bits: extract_json_u32_array(&p2, "bn_bit_schedule")?,
            bls12_bits: extract_json_u32_array(&p2, "bls12_bit_schedule")?,
            cliff_log2p_grid: extract_json_u32_array(&p2, "cliff_log2p_grid")?,
            cliff_k_grid: extract_json_u32_array(&p2, "cliff_k_grid")?,
            p3_bits: extract_json_u32_array(&p3, "bit_schedule")?,
            p3_curves_per_bit: extract_json_u64(&p3, "curves_per_bit")? as usize,
            p3_rho_targets_per_bit: extract_json_u64(&p3, "rho_targets_per_bit")? as usize,
            p3_rho_walk_width: extract_json_u64(&p3, "rho_walk_width")? as usize,
            p3_rho_table_size: extract_json_u64(&p3, "rho_table_size")? as usize,
        })
    }
}

fn find_key_pos(raw: &str, key: &str) -> Result<usize, String> {
    let needle = format!("\"{key}\"");
    let pos = raw
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let after = &raw[pos + needle.len()..];
    let colon = after
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    Ok(pos + needle.len() + colon + 1)
}

fn extract_json_string(raw: &str, key: &str) -> Result<String, String> {
    let start = find_key_pos(raw, key)?;
    let s = raw[start..].trim_start();
    if !s.starts_with('"') {
        return Err(format!("expected string for {key}"));
    }
    let rest = &s[1..];
    let end = rest
        .find('"')
        .ok_or_else(|| format!("unterminated string for {key}"))?;
    Ok(rest[..end].to_string())
}

fn extract_json_u64(raw: &str, key: &str) -> Result<u64, String> {
    let start = find_key_pos(raw, key)?;
    let s = raw[start..].trim_start();
    let tok: String = s.chars().take_while(|c| c.is_ascii_digit()).collect();
    tok.parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn extract_json_object(raw: &str, key: &str) -> Result<String, String> {
    let start = find_key_pos(raw, key)?;
    let s = &raw[start..];
    let open = s
        .find('{')
        .ok_or_else(|| format!("missing '{{' for {key}"))?;
    let mut depth = 0usize;
    for (i, ch) in s[open..].char_indices() {
        match ch {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    return Ok(s[open..=open + i].to_string());
                }
            }
            _ => {}
        }
    }
    Err(format!("unterminated object for {key}"))
}

fn extract_json_u32_array(raw: &str, key: &str) -> Result<Vec<u32>, String> {
    let start = find_key_pos(raw, key)?;
    let s = &raw[start..];
    let open = s
        .find('[')
        .ok_or_else(|| format!("missing '[' for {key}"))?;
    let close = s[open..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
    let inner = &s[open + 1..open + close];
    let mut out = Vec::new();
    for part in inner.split(',') {
        let t = part.trim();
        if t.is_empty() {
            continue;
        }
        let v: u32 = t
            .parse()
            .map_err(|e| format!("bad u32 in {key}: {t}: {e}"))?;
        out.push(v);
    }
    Ok(out)
}
