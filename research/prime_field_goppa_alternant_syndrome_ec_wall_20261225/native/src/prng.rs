//! Deterministic SplitMix64 PRNG and minimal zero-dep JSON seed reader.

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn range_u64(&mut self, lo: u64, hi_exclusive: u64) -> u64 {
        debug_assert!(lo < hi_exclusive);
        let span = hi_exclusive - lo;
        let zone = u64::MAX - (u64::MAX % span);
        loop {
            let v = self.next_u64();
            if v < zone {
                return lo + (v % span);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    #[allow(dead_code)]
    pub master_seed: u64,
    pub panel1_primes: u64,
    pub panel1_rs_codes: u64,
    pub panel2_ag_curves: u64,
    pub panel2_ag_errors: u64,
    pub panel3_cold_curves: u64,
    pub panel3a_nonlin_pairs: u64,
    pub panel3a_targets: u64,
    pub panel3b_null_syndromes: u64,
    pub panel4_rho_targets: u64,
    pub panel4_rho_walks: u64,
    pub panel1_bits: Vec<u32>,
    pub panel1_n: usize,
    pub panel1_t_grid: Vec<usize>,
    pub panel2_bits: Vec<u32>,
    pub panel2_n: usize,
    pub panel2_m: usize,
    pub panel2_t_grid: Vec<usize>,
    pub panel3_bits: Vec<u32>,
    pub panel3_targets_per_curve: usize,
    pub panel3_nonlin_pairs: usize,
    pub panel3_affine_pairs: usize,
    pub panel3_syndrome_t_grid: Vec<usize>,
    pub panel3_chien_eval_points: usize,
    pub panel3_mi_bins: usize,
    pub panel4_rho_width: usize,
    pub panel4_rho_targets_per_curve: usize,
}

fn find_key_value<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{}\"", key);
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key} in SEEDS.json"))?;
    let rest = &text[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing ':' after key {key}"))?;
    Ok(rest[colon + 1..].trim_start())
}

fn parse_u64_key(text: &str, key: &str) -> Result<u64, String> {
    let v = find_key_value(text, key)?;
    let digits: String = v.chars().take_while(|c| c.is_ascii_digit()).collect();
    digits
        .parse::<u64>()
        .map_err(|e| format!("failed parsing u64 for {key}: {e}"))
}

fn parse_usize_vec_key(text: &str, key: &str) -> Result<Vec<usize>, String> {
    let v = find_key_value(text, key)?;
    if !v.starts_with('[') {
        return Err(format!("expected '[' for {key}"));
    }
    let end = v
        .find(']')
        .ok_or_else(|| format!("unterminated array for {key}"))?;
    let inner = &v[1..end];
    let mut out = Vec::new();
    for part in inner.split(',') {
        let s = part.trim();
        if !s.is_empty() {
            let n = s
                .parse::<usize>()
                .map_err(|e| format!("failed parsing array element for {key}: {e}"))?;
            out.push(n);
        }
    }
    Ok(out)
}

fn find_section<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let v = find_key_value(text, key)?;
    if !v.starts_with('{') {
        return Err(format!("expected object for {key}"));
    }
    let mut depth = 0usize;
    for (idx, ch) in v.char_indices() {
        match ch {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    return Ok(&v[..=idx]);
                }
            }
            _ => {}
        }
    }
    Err(format!("unterminated object for {key}"))
}

impl SeedsConfig {
    pub fn parse(text: &str) -> Result<Self, String> {
        let streams = find_section(text, "streams")?;
        let p1 = find_section(text, "panel1_rs_alternant")?;
        let p2 = find_section(text, "panel2_elliptic_ag")?;
        let p3 = find_section(text, "panel3_cold_ecdlp")?;
        let p4 = find_section(text, "panel4_e2e_rho")?;

        Ok(Self {
            master_seed: parse_u64_key(text, "master_seed")?,
            panel1_primes: parse_u64_key(streams, "panel1_primes")?,
            panel1_rs_codes: parse_u64_key(streams, "panel1_rs_codes")?,
            panel2_ag_curves: parse_u64_key(streams, "panel2_ag_curves")?,
            panel2_ag_errors: parse_u64_key(streams, "panel2_ag_errors")?,
            panel3_cold_curves: parse_u64_key(streams, "panel3_cold_curves")?,
            panel3a_nonlin_pairs: parse_u64_key(streams, "panel3a_nonlin_pairs")?,
            panel3a_targets: parse_u64_key(streams, "panel3a_targets")?,
            panel3b_null_syndromes: parse_u64_key(streams, "panel3b_null_syndromes")?,
            panel4_rho_targets: parse_u64_key(streams, "panel4_rho_targets")?,
            panel4_rho_walks: parse_u64_key(streams, "panel4_rho_walks")?,
            panel1_bits: parse_usize_vec_key(p1, "bit_schedule")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel1_n: parse_u64_key(p1, "code_length_n")? as usize,
            panel1_t_grid: parse_usize_vec_key(p1, "error_weights_t")?,
            panel2_bits: parse_usize_vec_key(p2, "bit_schedule")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel2_n: parse_u64_key(p2, "code_length_n")? as usize,
            panel2_m: parse_u64_key(p2, "pole_order_m")? as usize,
            panel2_t_grid: parse_usize_vec_key(p2, "error_weights_t")?,
            panel3_bits: parse_usize_vec_key(p3, "bit_schedule")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel3_targets_per_curve: parse_u64_key(p3, "targets_per_curve")? as usize,
            panel3_nonlin_pairs: parse_u64_key(p3, "nonlin_pairs_per_curve")? as usize,
            panel3_affine_pairs: parse_u64_key(p3, "affine_hom_test_pairs")? as usize,
            panel3_syndrome_t_grid: parse_usize_vec_key(p3, "syndrome_t_grid")?,
            panel3_chien_eval_points: parse_u64_key(p3, "chien_eval_points")? as usize,
            panel3_mi_bins: parse_u64_key(p3, "mi_bins")? as usize,
            panel4_rho_width: parse_u64_key(p4, "rho_walk_width")? as usize,
            panel4_rho_targets_per_curve: parse_u64_key(p4, "rho_targets_per_curve")? as usize,
        })
    }
}
