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

    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        let bits = self.next_u64() >> 11;
        (bits as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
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
    pub streams: BTreeMap<String, u64>,
    pub j0_bits: Vec<u32>,
    pub j1728_bits: Vec<u32>,
    pub generic_bits: Vec<u32>,
    pub null_replicates: usize,
    pub planted_eps_grid: Vec<f64>,
    pub direct_fwht_crosscheck_masks: usize,
    pub p2a_bits: Vec<u32>,
    pub p2a_betas: Vec<f64>,
    pub p2a_trials: usize,
    pub p2a_hnp_rows: usize,
    pub p2a_hnp_bits_per_row: u32,
    pub p2a_rho_width: usize,
    pub p2a_rho_targets: usize,
    pub p2a_dp_bits: u32,
    pub p2a_dp_beta: f64,
    pub p2b_advice_bits: Vec<u32>,
    pub p2b_advice_thetas: Vec<f64>,
    pub p2b_dp_bits: Vec<u32>,
    pub p2b_dp_strides: Vec<usize>,
    pub p2b_dp_targets: usize,
    pub p2b_secp_log2_s: Vec<u32>,
}

impl SeedManifest {
    pub fn parse(text: &str) -> Result<Self, String> {
        let study_id = extract_string(text, "study_id")?;
        let master_seed = extract_u64(text, "master_seed")?;
        let stream_keys = [
            "panel1_curve_gen_j0",
            "panel1_curve_gen_j1728",
            "panel1_curve_gen_generic",
            "panel1_boolean_null",
            "panel1_planted_linear",
            "panel1_planted_quad",
            "panel2a_curve_gen",
            "panel2a_targets",
            "panel2a_hnp_samples",
            "panel2a_majority_samples",
            "panel2a_rho_walks",
            "panel2b_advice_curves",
            "panel2b_advice_nulls",
            "panel2b_dp_curves",
            "panel2b_dp_walks",
        ];
        let mut streams = BTreeMap::new();
        for k in stream_keys {
            streams.insert(k.to_string(), extract_u64(text, k)?);
        }
        Ok(Self {
            study_id,
            master_seed,
            streams,
            j0_bits: extract_u32_array(text, "j0")?,
            j1728_bits: extract_u32_array(text, "j1728")?,
            generic_bits: extract_u32_array(text, "generic")?,
            null_replicates: extract_u64(text, "null_replicates")? as usize,
            planted_eps_grid: extract_f64_array(text, "planted_eps_grid")?,
            direct_fwht_crosscheck_masks: extract_u64(text, "direct_fwht_crosscheck_masks")?
                as usize,
            p2a_bits: extract_u32_array(text, "bit_schedule")?,
            p2a_betas: extract_f64_array(text, "beta_grid")?,
            p2a_trials: extract_u64(text, "trials_per_cell")? as usize,
            p2a_hnp_rows: extract_u64(text, "hnp_rows")? as usize,
            p2a_hnp_bits_per_row: extract_u64(text, "hnp_bits_per_row")? as u32,
            p2a_rho_width: extract_u64(text, "rho_walk_width")? as usize,
            p2a_rho_targets: extract_u64(text, "rho_targets_per_bit")? as usize,
            p2a_dp_bits: extract_u64(text, "distinct_preimage_bits")? as u32,
            p2a_dp_beta: extract_f64(text, "distinct_preimage_beta")?,
            p2b_advice_bits: extract_u32_array(text, "advice_bits")?,
            p2b_advice_thetas: extract_f64_array(text, "advice_thetas")?,
            p2b_dp_bits: extract_u32_array(text, "dp_e2e_bits")?,
            p2b_dp_strides: extract_u32_array(text, "dp_strides")?
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            p2b_dp_targets: extract_u64(text, "dp_targets_per_cell")? as usize,
            p2b_secp_log2_s: extract_u32_array(text, "secp256k1_log2_s_grid")?,
        })
    }

    pub fn stream(&self, name: &str) -> SplitMix64 {
        let seed = *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing seed stream {name}"));
        SplitMix64::new(seed)
    }
}

fn find_key_value<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    Ok(rest[colon + 1..].trim_start())
}

fn extract_string(text: &str, key: &str) -> Result<String, String> {
    let v = find_key_value(text, key)?;
    let rest = v
        .strip_prefix('"')
        .ok_or_else(|| format!("expected string for {key}"))?;
    let end = rest
        .find('"')
        .ok_or_else(|| format!("unterminated string for {key}"))?;
    Ok(rest[..end].to_string())
}

fn extract_u64(text: &str, key: &str) -> Result<u64, String> {
    let v = find_key_value(text, key)?;
    let end = v
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(v.len());
    v[..end]
        .parse::<u64>()
        .map_err(|e| format!("failed to parse u64 for {key}: {e}"))
}

fn extract_f64(text: &str, key: &str) -> Result<f64, String> {
    let v = find_key_value(text, key)?;
    let end = v
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E' || c == '+'))
        .unwrap_or(v.len());
    v[..end]
        .parse::<f64>()
        .map_err(|e| format!("failed to parse f64 for {key}: {e}"))
}

fn extract_u32_array(text: &str, key: &str) -> Result<Vec<u32>, String> {
    let v = find_key_value(text, key)?;
    let rest = v
        .strip_prefix('[')
        .ok_or_else(|| format!("expected array for {key}"))?;
    let end = rest
        .find(']')
        .ok_or_else(|| format!("unterminated array for {key}"))?;
    let mut out = Vec::new();
    for tok in rest[..end].split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u32>()
                    .map_err(|e| format!("bad u32 in {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

fn extract_f64_array(text: &str, key: &str) -> Result<Vec<f64>, String> {
    let v = find_key_value(text, key)?;
    let rest = v
        .strip_prefix('[')
        .ok_or_else(|| format!("expected array for {key}"))?;
    let end = rest
        .find(']')
        .ok_or_else(|| format!("unterminated array for {key}"))?;
    let mut out = Vec::new();
    for tok in rest[..end].split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<f64>()
                    .map_err(|e| format!("bad f64 in {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}
