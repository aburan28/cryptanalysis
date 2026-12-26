#![forbid(unsafe_code)]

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

    pub fn next_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(lo < hi_excl, "invalid range");
        let span = hi_excl - lo;
        let threshold = u64::MAX - (u64::MAX % span);
        loop {
            let v = self.next_u64();
            if v < threshold {
                return lo + (v % span);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct CompositeSpec {
    pub bits: u32,
    pub d: u64,
}

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub panel1_kloosterman: u64,
    pub panel1_fp_additive: u64,
    pub panel2_composite_curves: u64,
    pub panel2_composite_targets: u64,
    pub panel3a_cold_curves: u64,
    pub panel3a_multipliers: u64,
    pub panel3b_cold_curves: u64,
    pub panel3b_targets: u64,
    pub panel3b_mc_shifts: u64,
    pub panel4_rho_targets: u64,
    pub panel4_rho_walks: u64,
    pub panel4_scan_targets: u64,
    pub panel1_gauss_primes: Vec<u64>,
    pub panel1_kloosterman_pairs_per_prime: usize,
    pub panel1_fp_additive_bits: Vec<u32>,
    pub panel2_composite_spec: Vec<CompositeSpec>,
    pub panel2_auc_targets_per_curve: usize,
    pub panel3a_curve_bits: Vec<u32>,
    pub panel3a_multipliers_per_curve: usize,
    pub panel3a_direct_crosscheck_k: usize,
    pub panel3b_curve_bits: Vec<u32>,
    pub panel3b_targets_per_curve: usize,
    pub panel3b_mc_samples_m: usize,
    pub panel4_rho_seeds_per_curve: usize,
    pub panel4_rho_walk_width: usize,
}

fn find_key_value<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{key}\"");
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
    let rest = find_key_value(text, key)?;
    let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
    digits
        .parse::<u64>()
        .map_err(|e| format!("failed to parse u64 for {key}: {e}"))
}

fn parse_u64_array(text: &str, key: &str) -> Result<Vec<u64>, String> {
    let rest = find_key_value(text, key)?;
    let start = rest
        .find('[')
        .ok_or_else(|| format!("missing '[' for array {key}"))?;
    let end = rest[start..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for array {key}"))?;
    let inner = &rest[start + 1..start + end];
    let mut out = Vec::new();
    for tok in inner.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u64>()
                    .map_err(|e| format!("bad integer {t} in {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

fn parse_composite_specs(text: &str) -> Result<Vec<CompositeSpec>, String> {
    let rest = find_key_value(text, "panel2_composite_spec")?;
    let start = rest
        .find('[')
        .ok_or_else(|| "missing '[' for panel2_composite_spec".to_string())?;
    let end = rest[start..]
        .find(']')
        .ok_or_else(|| "missing ']' for panel2_composite_spec".to_string())?;
    let mut inner = &rest[start + 1..start + end];
    let mut out = Vec::new();
    while let Some(o_start) = inner.find('{') {
        let o_end = inner[o_start..]
            .find('}')
            .ok_or_else(|| "unclosed '{' in panel2_composite_spec".to_string())?;
        let obj = &inner[o_start + 1..o_start + o_end];
        let bits = parse_u64_key(obj, "bits")? as u32;
        let d = parse_u64_key(obj, "d")?;
        out.push(CompositeSpec { bits, d });
        inner = &inner[o_start + o_end + 1..];
    }
    Ok(out)
}

impl SeedConfig {
    pub fn from_json(text: &str) -> Result<Self, String> {
        Ok(Self {
            panel1_kloosterman: parse_u64_key(text, "panel1_kloosterman")?,
            panel1_fp_additive: parse_u64_key(text, "panel1_fp_additive")?,
            panel2_composite_curves: parse_u64_key(text, "panel2_composite_curves")?,
            panel2_composite_targets: parse_u64_key(text, "panel2_composite_targets")?,
            panel3a_cold_curves: parse_u64_key(text, "panel3a_cold_curves")?,
            panel3a_multipliers: parse_u64_key(text, "panel3a_multipliers")?,
            panel3b_cold_curves: parse_u64_key(text, "panel3b_cold_curves")?,
            panel3b_targets: parse_u64_key(text, "panel3b_targets")?,
            panel3b_mc_shifts: parse_u64_key(text, "panel3b_mc_shifts")?,
            panel4_rho_targets: parse_u64_key(text, "panel4_rho_targets")?,
            panel4_rho_walks: parse_u64_key(text, "panel4_rho_walks")?,
            panel4_scan_targets: parse_u64_key(text, "panel4_scan_targets")?,
            panel1_gauss_primes: parse_u64_array(text, "panel1_gauss_primes")?,
            panel1_kloosterman_pairs_per_prime: parse_u64_key(
                text,
                "panel1_kloosterman_pairs_per_prime",
            )? as usize,
            panel1_fp_additive_bits: parse_u64_array(text, "panel1_fp_additive_bits")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel2_composite_spec: parse_composite_specs(text)?,
            panel2_auc_targets_per_curve: parse_u64_key(text, "panel2_auc_targets_per_curve")?
                as usize,
            panel3a_curve_bits: parse_u64_array(text, "panel3a_curve_bits")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel3a_multipliers_per_curve: parse_u64_key(text, "panel3a_multipliers_per_curve")?
                as usize,
            panel3a_direct_crosscheck_k: parse_u64_key(text, "panel3a_direct_crosscheck_k")?
                as usize,
            panel3b_curve_bits: parse_u64_array(text, "panel3b_curve_bits")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel3b_targets_per_curve: parse_u64_key(text, "panel3b_targets_per_curve")? as usize,
            panel3b_mc_samples_m: parse_u64_key(text, "panel3b_mc_samples_m")? as usize,
            panel4_rho_seeds_per_curve: parse_u64_key(text, "panel4_rho_seeds_per_curve")? as usize,
            panel4_rho_walk_width: parse_u64_key(text, "panel4_rho_walk_width")? as usize,
        })
    }
}
