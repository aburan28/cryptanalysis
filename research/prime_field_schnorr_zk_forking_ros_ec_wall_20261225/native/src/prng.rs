//! Deterministic SplitMix64 PRNG, minimal SEEDS.json parser, and exact
//! statistical routines (Mann-Whitney AUC/Z, Miller-Madow MI_bc, OLS slope).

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

    /// Rejection-sampled uniform integer in `0..bound`.
    pub fn range_u64(&mut self, bound: u64) -> u64 {
        assert!(bound > 0, "bound must be > 0");
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    /// Rejection-sampled uniform integer in `lo..hi`.
    pub fn range_in(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(hi > lo, "hi must be > lo");
        lo + self.range_u64(hi - lo)
    }
}

/// Deterministic 64-bit domain-separated hash (SplitMix64 finalizer cascade)
/// used as the Schnorr / ROS challenge hash `H(R, m) mod N`.
pub fn hash_challenge(n: u64, domain: u64, rx: u64, ry: u64, msg: u64) -> u64 {
    let mut s = SplitMix64::new(
        domain
            ^ rx.wrapping_mul(0x9e37_79b9_7f4a_7c15)
            ^ ry.wrapping_mul(0xbf58_476d_1ce4_e5b9)
            ^ msg.wrapping_mul(0x94d0_49bb_1331_11eb),
    );
    let h1 = s.next_u64();
    let h2 = s.next_u64();
    let mixed = ((h1 as u128) << 64) | (h2 as u128);
    (mixed % (n as u128)) as u64
}

/// Parsed configuration from `SEEDS.json`.
#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub experiment_id: String,
    pub master_seed: u64,
    pub streams: BTreeMap<String, u64>,
    pub p1_bits: Vec<u32>,
    pub p1_forking_trials: usize,
    pub p2_bits: Vec<u32>,
    pub p2_leaked_msb_bits: u32,
    pub p2_hnp_d: usize,
    pub p2_rho_targets: usize,
    pub p2_rho_width: usize,
    pub p3a_bits: Vec<u32>,
    pub p3a_transcripts: usize,
    pub p3a_mi_bins: usize,
    pub p3a_distinguish_z_gate: f64,
    pub p3a_leakage_z_gate: f64,
    pub p3b_unbiased_hnp_d: usize,
    pub p3b_passive_transcripts: usize,
    pub p4_rho_targets: usize,
    pub p4_rho_width: usize,
}

fn extract_str(json: &str, key: &str) -> String {
    let pat = format!("\"{}\"", key);
    let idx = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[idx + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    assert!(after.starts_with('"'), "expected string for {key}");
    let end = after[1..].find('"').expect("unterminated string");
    after[1..1 + end].to_string()
}

fn extract_num_in(section: &str, key: &str) -> f64 {
    let pat = format!("\"{}\"", key);
    let idx = section
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &section[idx + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit() && c != '.' && c != '-' && c != '+' && c != 'e' && c != 'E')
        .unwrap_or(after.len());
    after[..end]
        .parse::<f64>()
        .unwrap_or_else(|e| panic!("bad number for {key}: {e}"))
}

fn extract_u64_in(section: &str, key: &str) -> u64 {
    extract_num_in(section, key) as u64
}

fn extract_object<'a>(json: &'a str, key: &str) -> &'a str {
    let pat = format!("\"{}\"", key);
    let idx = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing object {key}"));
    let rest = &json[idx + pat.len()..];
    let open = rest.find('{').expect("missing {");
    let bytes = rest.as_bytes();
    let mut depth = 0usize;
    for (i, &b) in bytes[open..].iter().enumerate() {
        if b == b'{' {
            depth += 1;
        } else if b == b'}' {
            depth -= 1;
            if depth == 0 {
                return &rest[open..=open + i];
            }
        }
    }
    panic!("unclosed object {key}");
}

fn extract_u32_array(section: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{}\"", key);
    let idx = section
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &section[idx + pat.len()..];
    let open = rest.find('[').expect("missing [");
    let close = rest[open..].find(']').expect("missing ]");
    let inner = &rest[open + 1..open + close];
    inner
        .split(',')
        .filter(|s| !s.trim().is_empty())
        .map(|s| s.trim().parse::<u32>().expect("bad u32"))
        .collect()
}

pub fn parse_seeds_json(text: &str) -> SeedsConfig {
    let streams_obj = extract_object(text, "streams");
    let mut streams = BTreeMap::new();
    for line in streams_obj.lines() {
        let t = line.trim();
        if !t.starts_with('"') {
            continue;
        }
        let end_q = t[1..].find('"').expect("key quote");
        let k = t[1..1 + end_q].to_string();
        let colon = t.find(':').expect("stream colon");
        let val_str = t[colon + 1..].trim().trim_end_matches(',');
        let v = val_str.parse::<u64>().expect("stream seed u64");
        streams.insert(k, v);
    }

    let p1 = extract_object(text, "panel1_params");
    let p2 = extract_object(text, "panel2_params");
    let p3a = extract_object(text, "panel3a_params");
    let p3b = extract_object(text, "panel3b_params");
    let p4 = extract_object(text, "panel4_params");

    SeedsConfig {
        study_id: extract_str(text, "study_id"),
        experiment_id: extract_str(text, "experiment_id"),
        master_seed: extract_u64_in(text, "master_seed"),
        streams,
        p1_bits: extract_u32_array(p1, "bit_schedule"),
        p1_forking_trials: extract_u64_in(p1, "forking_trials_per_curve") as usize,
        p2_bits: extract_u32_array(p2, "bit_schedule"),
        p2_leaked_msb_bits: extract_u64_in(p2, "leaked_msb_bits") as u32,
        p2_hnp_d: extract_u64_in(p2, "hnp_signatures_d") as usize,
        p2_rho_targets: extract_u64_in(p2, "matched_rho_targets_per_curve") as usize,
        p2_rho_width: extract_u64_in(p2, "rho_walk_width") as usize,
        p3a_bits: extract_u32_array(p3a, "bit_schedule"),
        p3a_transcripts: extract_u64_in(p3a, "transcripts_per_curve") as usize,
        p3a_mi_bins: extract_u64_in(p3a, "mi_bins") as usize,
        p3a_distinguish_z_gate: extract_num_in(p3a, "distinguish_z_gate"),
        p3a_leakage_z_gate: extract_num_in(p3a, "leakage_z_gate"),
        p3b_unbiased_hnp_d: extract_u64_in(p3b, "unbiased_hnp_signatures_d") as usize,
        p3b_passive_transcripts: extract_u64_in(p3b, "passive_transcripts_per_curve") as usize,
        p4_rho_targets: extract_u64_in(p4, "rho_targets_per_curve") as usize,
        p4_rho_width: extract_u64_in(p4, "rho_walk_width") as usize,
    }
}

/// Exact two-sample Mann-Whitney U AUC and normal-approximation Z-score
/// comparing sample `xs` (class 1) vs `ys` (class 0).
pub fn mann_whitney_auc_z(xs: &[u64], ys: &[u64]) -> (f64, f64) {
    let n1 = xs.len();
    let n0 = ys.len();
    if n1 == 0 || n0 == 0 {
        return (0.5, 0.0);
    }
    let mut combined: Vec<(u64, u8)> = Vec::with_capacity(n1 + n0);
    for &x in xs {
        combined.push((x, 1));
    }
    for &y in ys {
        combined.push((y, 0));
    }
    combined.sort_unstable_by_key(|&(v, _)| v);

    let mut rank_sum_1 = 0.0f64;
    let mut tie_term = 0.0f64;
    let mut i = 0usize;
    let total = combined.len();
    while i < total {
        let mut j = i + 1;
        while j < total && combined[j].0 == combined[i].0 {
            j += 1;
        }
        let count = (j - i) as f64;
        if count > 1.0 {
            tie_term += count * count * count - count;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let mut c1 = 0usize;
        for &(_, cls) in &combined[i..j] {
            if cls == 1 {
                c1 += 1;
            }
        }
        rank_sum_1 += (c1 as f64) * avg_rank;
        i = j;
    }

    let n1f = n1 as f64;
    let n0f = n0 as f64;
    let nf = (n1 + n0) as f64;
    let u1 = rank_sum_1 - n1f * (n1f + 1.0) * 0.5;
    let auc = u1 / (n1f * n0f);
    let mu = 0.5 * n1f * n0f;
    let var = (n1f * n0f / 12.0) * ((nf + 1.0) - tie_term / (nf * (nf - 1.0)));
    let z = if var > 0.0 { (u1 - mu) / var.sqrt() } else { 0.0 };
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information `MI_bc(X; Y)` in bits on
/// `bins x bins` uniform quantile bins over `[0, x_mod)` and `[0, y_mod)`.
pub fn miller_madow_mi_bits(xs: &[u64], x_mod: u64, ys: &[u64], y_mod: u64, bins: usize) -> f64 {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n == 0 || bins <= 1 {
        return 0.0;
    }
    let mut joint = vec![0usize; bins * bins];
    let mut mx = vec![0usize; bins];
    let mut my = vec![0usize; bins];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let bx = (((x as u128) * (bins as u128)) / (x_mod as u128)) as usize;
        let by = (((y as u128) * (bins as u128)) / (y_mod as u128)) as usize;
        let bx = bx.min(bins - 1);
        let by = by.min(bins - 1);
        joint[bx * bins + by] += 1;
        mx[bx] += 1;
        my[by] += 1;
    }
    let nf = n as f64;
    let mut mi_nats = 0.0f64;
    let mut nz_joint = 0usize;
    for bx in 0..bins {
        for by in 0..bins {
            let c = joint[bx * bins + by];
            if c > 0 {
                nz_joint += 1;
                let pxy = (c as f64) / nf;
                let px = (mx[bx] as f64) / nf;
                let py = (my[by] as f64) / nf;
                mi_nats += pxy * (pxy / (px * py)).ln();
            }
        }
    }
    let nz_x = mx.iter().filter(|&&c| c > 0).count();
    let nz_y = my.iter().filter(|&&c| c > 0).count();
    // Miller-Madow bias correction for MI: (df_joint - df_x - df_y) / (2N)
    let df_corr = (nz_joint as isize - 1) - (nz_x as isize - 1) - (nz_y as isize - 1);
    let bias_nats = (df_corr as f64) / (2.0 * nf);
    let corrected_nats = mi_nats - bias_nats;
    corrected_nats / std::f64::consts::LN_2
}

/// Ordinary least squares slope of `ys` on `xs`, returning `(slope, ci95_low, ci95_high)`.
pub fn ols_slope_ci95(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n < 2 {
        return (0.0, 0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / (n as f64);
    let my = ys.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        sxx += dx * dx;
        sxy += dx * (y - my);
    }
    if sxx <= 0.0 {
        return (0.0, 0.0, 0.0);
    }
    let slope = sxy / sxx;
    let slope = if slope == 0.0 { 0.0 } else { slope };
    let intercept = my - slope * mx;
    if n <= 2 {
        return (slope, slope, slope);
    }
    let rss: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| {
            let r = y - (intercept + slope * x);
            r * r
        })
        .sum();
    let se = (rss / ((n - 2) as f64) / sxx).sqrt();
    let t_approx = 1.96;
    (slope, slope - t_approx * se, slope + t_approx * se)
}
