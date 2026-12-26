//! Deterministic SplitMix64 PRNG, minimal SEEDS.json parser, and statistical helpers.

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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = (u64::MAX - bound + 1) % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        lo + self.gen_range(hi - lo + 1)
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub experiment_id: String,
    pub master_seed: u64,
    pub streams: BTreeMap<String, u64>,
    pub panel1_bits: Vec<u32>,
    pub panel1_inputs_per_curve: usize,
    pub panel2_pedersen_trials: usize,
    pub panel3a_bits: Vec<u32>,
    pub panel3a_targets_per_curve: usize,
    pub panel3a_mi_bins: usize,
    pub panel3a_leakage_z_gate: f64,
    pub panel3b_small_curve_count: usize,
    pub panel3b_small_p_min: u64,
    pub panel3b_small_p_max: u64,
    pub panel3b_two_call_mult: usize,
    pub panel3b_cold_probes: usize,
    pub panel4_rho_targets: usize,
    pub panel4_rho_width: usize,
}

fn find_json_value_slice<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let needle = format!("\"{}\"", key);
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key} in SEEDS.json"))?;
    let after = &text[pos + needle.len()..];
    let colon = after
        .find(':')
        .ok_or_else(|| format!("missing ':' after {key}"))?;
    Ok(after[colon + 1..].trim_start())
}

fn parse_string_field(text: &str, key: &str) -> Result<String, String> {
    let s = find_json_value_slice(text, key)?;
    let rest = s
        .strip_prefix('"')
        .ok_or_else(|| format!("expected string for {key}"))?;
    let end = rest
        .find('"')
        .ok_or_else(|| format!("unterminated string for {key}"))?;
    Ok(rest[..end].to_string())
}

fn parse_u64_field(text: &str, key: &str) -> Result<u64, String> {
    let s = find_json_value_slice(text, key)?;
    let num: String = s.chars().take_while(|c| c.is_ascii_digit()).collect();
    num.parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn parse_f64_field(text: &str, key: &str) -> Result<f64, String> {
    let s = find_json_value_slice(text, key)?;
    let num: String = s
        .chars()
        .take_while(|c| c.is_ascii_digit() || *c == '.' || *c == '-' || *c == 'e' || *c == 'E')
        .collect();
    num.parse::<f64>()
        .map_err(|e| format!("bad f64 for {key}: {e}"))
}

fn parse_u32_array_in(section: &str, key: &str) -> Result<Vec<u32>, String> {
    let s = find_json_value_slice(section, key)?;
    let rest = s
        .strip_prefix('[')
        .ok_or_else(|| format!("expected '[' for {key}"))?;
    let end = rest
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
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

fn extract_object<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let s = find_json_value_slice(text, key)?;
    if !s.starts_with('{') {
        return Err(format!("expected '{{' for {key}"));
    }
    let mut depth = 0usize;
    for (idx, ch) in s.char_indices() {
        match ch {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    return Ok(&s[..=idx]);
                }
            }
            _ => {}
        }
    }
    Err(format!("unclosed object for {key}"))
}

impl SeedsConfig {
    pub fn parse(text: &str) -> Result<Self, String> {
        let streams_obj = extract_object(text, "streams")?;
        let mut streams = BTreeMap::new();
        for name in [
            "panel1_curve_gen",
            "panel1_inputs",
            "panel2_trapdoor_params",
            "panel2_pedersen_openings",
            "panel3a_cold_curves",
            "panel3a_cold_targets",
            "panel3b_small_curves",
            "panel3b_two_call_samples",
            "panel3b_cold_probes",
            "panel4_rho_targets",
            "panel4_rho_walks",
        ] {
            streams.insert(name.to_string(), parse_u64_field(streams_obj, name)?);
        }
        let p1 = extract_object(text, "panel1_params")?;
        let p2 = extract_object(text, "panel2_params")?;
        let p3a = extract_object(text, "panel3a_params")?;
        let p3b = extract_object(text, "panel3b_params")?;
        let p4 = extract_object(text, "panel4_params")?;

        Ok(Self {
            study_id: parse_string_field(text, "study_id")?,
            experiment_id: parse_string_field(text, "experiment_id")?,
            master_seed: parse_u64_field(text, "master_seed")?,
            streams,
            panel1_bits: parse_u32_array_in(p1, "bit_schedule")?,
            panel1_inputs_per_curve: parse_u64_field(p1, "inputs_per_curve")? as usize,
            panel2_pedersen_trials: parse_u64_field(p2, "pedersen_trials_per_curve")? as usize,
            panel3a_bits: parse_u32_array_in(p3a, "bit_schedule")?,
            panel3a_targets_per_curve: parse_u64_field(p3a, "targets_per_curve")? as usize,
            panel3a_mi_bins: parse_u64_field(p3a, "mi_bins")? as usize,
            panel3a_leakage_z_gate: parse_f64_field(p3a, "leakage_z_gate")?,
            panel3b_small_curve_count: parse_u64_field(p3b, "small_curve_count")? as usize,
            panel3b_small_p_min: parse_u64_field(p3b, "small_p_min")?,
            panel3b_small_p_max: parse_u64_field(p3b, "small_p_max")?,
            panel3b_two_call_mult: parse_u64_field(p3b, "two_call_sample_multiplier")? as usize,
            panel3b_cold_probes: parse_u64_field(p3b, "cold_relation_probes_per_curve")? as usize,
            panel4_rho_targets: parse_u64_field(p4, "rho_targets_per_curve")? as usize,
            panel4_rho_width: parse_u64_field(p4, "rho_walk_width")? as usize,
        })
    }

    pub fn stream(&self, name: &str) -> SplitMix64 {
        SplitMix64::new(*self.streams.get(name).expect("known stream"))
    }
}

/// Ordinary least squares slope of `y` on `x`.
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        num += dx * (y - my);
        den += dx * dx;
    }
    if den.abs() < 1e-18 {
        0.0
    } else {
        num / den
    }
}

/// Pearson correlation `r` and exact normal-approximation Z-score `|r| * sqrt(n - 1)`.
pub fn pearson_r_and_z(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n < 3.0 {
        return (0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    let denom = (dx2 * dy2).sqrt();
    if denom < 1e-18 {
        return (0.0, 0.0);
    }
    let r = (num / denom).clamp(-1.0, 1.0);
    let z = r.abs() * (n - 1.0).sqrt();
    (r, z)
}

/// Exact tie-adjusted Mann–Whitney AUC and Z-score for predicting binary `labels` from `scores`.
pub fn roc_auc_and_z(scores: &[f64], labels: &[u8]) -> (f64, f64) {
    assert_eq!(scores.len(), labels.len());
    let n = scores.len();
    let n1 = labels.iter().filter(|&&b| b == 1).count();
    let n0 = n - n1;
    if n0 == 0 || n1 == 0 {
        return (0.5, 0.0);
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| scores[a].total_cmp(&scores[b]));
    let mut sum_ranks_1 = 0.0;
    let mut tie_term = 0.0;
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && scores[order[j]].total_cmp(&scores[order[i]]).is_eq() {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let t = (j - i) as f64;
        if t > 1.0 {
            tie_term += t * (t * t - 1.0);
        }
        for &idx in &order[i..j] {
            if labels[idx] == 1 {
                sum_ranks_1 += avg_rank;
            }
        }
        i = j;
    }
    let n0f = n0 as f64;
    let n1f = n1 as f64;
    let nf = n as f64;
    let u = sum_ranks_1 - n1f * (n1f + 1.0) * 0.5;
    let auc = u / (n0f * n1f);
    let mu = 0.5 * n0f * n1f;
    let var = (n0f * n1f / 12.0) * ((nf + 1.0) - tie_term / (nf * (nf - 1.0)));
    let z = if var > 1e-18 {
        (u - mu).abs() / var.sqrt()
    } else {
        0.0
    };
    (auc, z)
}

/// Miller–Madow bias-corrected mutual information (in bits) between discrete bins `x_bins` and `y_bins`.
pub fn miller_madow_mi_bits(x_bins: &[usize], y_bins: &[usize], nx: usize, ny: usize) -> f64 {
    assert_eq!(x_bins.len(), y_bins.len());
    let n = x_bins.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut joint = vec![0usize; nx * ny];
    let mut cx = vec![0usize; nx];
    let mut cy = vec![0usize; ny];
    for (&xb, &yb) in x_bins.iter().zip(y_bins.iter()) {
        joint[xb * ny + yb] += 1;
        cx[xb] += 1;
        cy[yb] += 1;
    }
    let mut mi = 0.0;
    let mut k_xy = 0usize;
    for x in 0..nx {
        if cx[x] == 0 {
            continue;
        }
        let px = cx[x] as f64 / n;
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c == 0 {
                continue;
            }
            k_xy += 1;
            let pxy = c as f64 / n;
            let py = cy[y] as f64 / n;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    let k_x = cx.iter().filter(|&&c| c > 0).count();
    let k_y = cy.iter().filter(|&&c| c > 0).count();
    let dof = (k_xy as isize - k_x as isize - k_y as isize + 1).max(0) as f64;
    let mm_bias = dof / (2.0 * n * std::f64::consts::LN_2);
    (mi - mm_bias).max(0.0)
}
