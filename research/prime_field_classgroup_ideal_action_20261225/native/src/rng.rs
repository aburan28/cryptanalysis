//! Deterministic SplitMix64 PRNG, SEEDS.json parser, and OLS statistics.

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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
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

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub streams: BTreeMap<String, u64>,
    pub panel1_disc_bits: Vec<u32>,
    pub panel1_group_law_triples: usize,
    pub panel1_targets_per_disc: usize,
    pub panel1_rho_width: usize,
    pub panel1_min_h: u64,
    pub panel2_b1_bits: Vec<u32>,
    pub panel2_b1_points: usize,
    pub panel2_b1_endo_pairs: usize,
    pub panel2_b2_bits: Vec<u32>,
    pub panel2_b2_primes: Vec<u64>,
    pub panel2_b2_walks: usize,
    pub panel2_b2_walk_steps: usize,
    pub panel2_b2_targets: usize,
    pub panel2_b2_mi_scalars: usize,
    pub panel2_b2_mi_bins: usize,
    pub panel2_b2_mi_null_reps: usize,
    pub panel2_b2_fb_size: usize,
    pub panel2_b2_loop_bfs_max: usize,
    pub panel2_b3_targets: usize,
    pub panel2_b3_planted_smooth: usize,
    pub panel2_b3_rho_width: usize,
}

impl SeedConfig {
    pub fn stream(&self, name: &str) -> u64 {
        *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing stream in SEEDS.json: {name}"))
    }

    pub fn parse(json_text: &str) -> Self {
        let mut streams = BTreeMap::new();
        let stream_keys = [
            "panel1_discriminant_gen",
            "panel1_group_law_triples",
            "panel1_ic_walk",
            "panel1_ic_targets",
            "panel1_rho_walks",
            "panel2_b1_curves",
            "panel2_b1_points",
            "panel2_b1_endos",
            "panel2_b2_curves",
            "panel2_b2_walks",
            "panel2_b2_targets",
            "panel2_b2_mi_scalars",
            "panel2_b2_mi_perm_null",
            "panel2_b2_fb",
            "panel2_b3_targets",
            "panel2_b3_planted_smooth",
            "panel2_b3_rho_walks",
        ];
        for key in stream_keys {
            let val = extract_u64(json_text, key);
            streams.insert(key.to_string(), val);
        }

        let p1_block = extract_object(json_text, "panel1_params");
        let b1_block = extract_object(json_text, "panel2_b1_params");
        let b2_block = extract_object(json_text, "panel2_b2_params");
        let b3_block = extract_object(json_text, "panel2_b3_params");

        Self {
            streams,
            panel1_disc_bits: extract_u32_array(p1_block, "discriminant_bits"),
            panel1_group_law_triples: extract_u64(p1_block, "group_law_triples_per_disc") as usize,
            panel1_targets_per_disc: extract_u64(p1_block, "targets_per_disc") as usize,
            panel1_rho_width: extract_u64(p1_block, "rho_walk_width") as usize,
            panel1_min_h: extract_u64(p1_block, "min_class_number"),
            panel2_b1_bits: extract_u32_array(b1_block, "curve_bits"),
            panel2_b1_points: extract_u64(b1_block, "points_per_curve") as usize,
            panel2_b1_endo_pairs: extract_u64(b1_block, "endo_pairs_per_point") as usize,
            panel2_b2_bits: extract_u32_array(b2_block, "curve_bits"),
            panel2_b2_primes: extract_u64_array(b2_block, "allowed_isogeny_primes"),
            panel2_b2_walks: extract_u64(b2_block, "walks_per_curve") as usize,
            panel2_b2_walk_steps: extract_u64(b2_block, "walk_steps") as usize,
            panel2_b2_targets: extract_u64(b2_block, "targets_per_curve") as usize,
            panel2_b2_mi_scalars: extract_u64(b2_block, "mi_scalars_per_curve") as usize,
            panel2_b2_mi_bins: extract_u64(b2_block, "mi_bins") as usize,
            panel2_b2_mi_null_reps: extract_u64(b2_block, "mi_perm_null_replicates") as usize,
            panel2_b2_fb_size: extract_u64(b2_block, "fb_size") as usize,
            panel2_b2_loop_bfs_max: extract_u64(b2_block, "loop_bfs_max_nodes") as usize,
            panel2_b3_targets: extract_u64(b3_block, "targets_per_curve") as usize,
            panel2_b3_planted_smooth: extract_u64(b3_block, "planted_smooth_per_curve") as usize,
            panel2_b3_rho_width: extract_u64(b3_block, "rho_walk_width") as usize,
        }
    }
}

fn extract_object<'a>(text: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing object key: {key}"));
    let rest = &text[pos + needle.len()..];
    let start = rest.find('{').expect("missing '{'") + 1;
    let mut depth = 1usize;
    let bytes = rest.as_bytes();
    for (idx, &b) in bytes.iter().enumerate().skip(start) {
        if b == b'{' {
            depth += 1;
        } else if b == b'}' {
            depth -= 1;
            if depth == 0 {
                return &rest[start..idx];
            }
        }
    }
    panic!("unclosed object for {key}");
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key: {key}"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing ':'") + 1;
    let digits: String = rest[colon..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit())
        .collect();
    digits
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("failed to parse u64 for {key}"))
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key: {key}"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing '['") + 1;
    let rb = rest[lb..].find(']').expect("missing ']'") + lb;
    rest[lb..rb]
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("bad array int"))
        .collect()
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    extract_u64_array(text, key)
        .into_iter()
        .map(|v| v as u32)
        .collect()
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    const TABLE: &[(usize, f64)] = &[
        (1, 12.706),
        (2, 4.303),
        (3, 3.182),
        (4, 2.776),
        (5, 2.571),
        (6, 2.447),
        (7, 2.365),
        (8, 2.306),
        (9, 2.262),
        (10, 2.228),
        (12, 2.179),
        (14, 2.145),
        (16, 2.120),
        (20, 2.086),
        (24, 2.064),
        (30, 2.042),
        (40, 2.021),
        (60, 2.000),
        (120, 1.980),
    ];
    for &(k, v) in TABLE {
        if df <= k {
            return v;
        }
    }
    1.960
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (intercept + slope * x);
        sse += resid * resid;
    }
    let df = n - 2;
    let se_slope = if sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_95(df);
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - tc * se_slope,
        ci95_high: slope + tc * se_slope,
        r2,
        n,
    }
}

pub fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}
