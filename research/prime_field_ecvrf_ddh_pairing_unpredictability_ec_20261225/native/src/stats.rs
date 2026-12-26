//! Statistical estimators (exact ROC-AUC, Mann-Whitney Z, Miller-Madow MI_bc, OLS with 95% CI)
//! and minimal zero-dep SEEDS.json parser.

#[derive(Clone, Debug)]
pub struct ChannelStats {
    pub roc_auc: f64,
    pub z_score: f64,
    pub mi_raw_bits: f64,
    pub mi_bc_bits: f64,
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r_squared: f64,
    pub n: usize,
}

/// Exact tie-adjusted ROC-AUC and Mann-Whitney Z score for binary labels.
pub fn exact_roc_auc_and_z(scores: &[f64], labels: &[bool]) -> (f64, f64) {
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = pairs.iter().filter(|x| x.1).count() as f64;
    let n_neg = (pairs.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return (0.5, 0.0);
    }
    let mut rank_sum_pos = 0.0;
    let mut tie_term = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let t = (j - i) as f64;
        if t > 1.0 {
            tie_term += t * t * t - t;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_group = pairs[i..j].iter().filter(|x| x.1).count() as f64;
        rank_sum_pos += pos_in_group * avg_rank;
        i = j;
    }
    let n_tot = n_pos + n_neg;
    let u = rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0;
    let auc = u / (n_pos * n_neg);
    let var_u = (n_pos * n_neg / 12.0) * ((n_tot + 1.0) - tie_term / (n_tot * (n_tot - 1.0)));
    let se_auc = (var_u.max(1e-18)).sqrt() / (n_pos * n_neg);
    let z = (auc - 0.5) / se_auc;
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information (in bits) between binned scores in [0, 1] and binary labels.
/// Uses exact occupied-support degrees of freedom: df = max(0, k_xy - k_x - k_y + 1), which equals
/// (K_x - 1)(K_y - 1) on full contingency tables and 0 on deterministic bijections (e.g., perfect pairing break).
pub fn binned_mi_bits(scores: &[f64], labels: &[bool], n_bins: usize) -> (f64, f64) {
    let n = scores.len();
    if n == 0 || n_bins < 2 {
        return (0.0, 0.0);
    }
    let mut counts = vec![0usize; n_bins * 2];
    let mut cx = vec![0usize; n_bins];
    let mut cy = [0usize; 2];
    for (&s, &lbl) in scores.iter().zip(labels.iter()) {
        let clamped = s.clamp(0.0, 1.0);
        let bx = ((clamped * n_bins as f64).floor() as usize).min(n_bins - 1);
        let by = usize::from(lbl);
        counts[bx * 2 + by] += 1;
        cx[bx] += 1;
        cy[by] += 1;
    }
    let nf = n as f64;
    let mut mi_nats = 0.0;
    let mut k_xy = 0usize;
    let mut k_x = 0usize;
    let k_y = usize::from(cy[0] > 0) + usize::from(cy[1] > 0);
    for bx in 0..n_bins {
        if cx[bx] == 0 {
            continue;
        }
        k_x += 1;
        let px = cx[bx] as f64 / nf;
        for (by, &cy_val) in cy.iter().enumerate() {
            let c = counts[bx * 2 + by];
            if c == 0 {
                continue;
            }
            k_xy += 1;
            let py = cy_val as f64 / nf;
            let pxy = c as f64 / nf;
            mi_nats += pxy * (pxy / (px * py)).ln();
        }
    }
    let ln2 = std::f64::consts::LN_2;
    let mi_raw = (mi_nats / ln2).max(0.0);
    let df_signed = (k_xy as isize) - (k_x as isize) - (k_y as isize) + 1;
    let df = df_signed.max(0) as f64;
    let mm_bias = df / (2.0 * nf * ln2);
    let mi_bc = (mi_raw - mm_bias).max(0.0);
    (mi_raw, mi_bc)
}

pub fn eval_channel(scores: &[f64], labels: &[bool], n_bins: usize) -> ChannelStats {
    let (roc_auc, z_score) = exact_roc_auc_and_z(scores, labels);
    let (mi_raw_bits, mi_bc_bits) = binned_mi_bits(scores, labels, n_bins);
    ChannelStats {
        roc_auc,
        z_score,
        mi_raw_bits,
        mi_bc_bits,
    }
}

/// Student-t 97.5% quantile (two-sided 95% CI) for df >= 1.
fn t_crit_95(df: usize) -> f64 {
    match df {
        0 | 1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=15 => 2.160,
        16..=20 => 2.093,
        21..=30 => 2.056,
        31..=60 => 2.009,
        _ => 1.960,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len().min(ys.len());
    if n < 3 {
        return OlsFit {
            slope: 0.0,
            intercept: 0.0,
            ci95_low: 0.0,
            ci95_high: 0.0,
            r_squared: 0.0,
            n,
        };
    }
    let nf = n as f64;
    let mx = xs[..n].iter().sum::<f64>() / nf;
    let my = ys[..n].iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let r = ys[i] - (intercept + slope * xs[i]);
        sse += r * r;
    }
    let df = n - 2;
    let se_slope = if sxx > 0.0 {
        ((sse / df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_95(df);
    let r_squared = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        0.0
    };
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - tc * se_slope,
        ci95_high: slope + tc * se_slope,
        r_squared,
        n,
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub stream_p1a_curves: u64,
    pub stream_p1a_msgs: u64,
    pub stream_p1b_curves: u64,
    pub stream_p1b_tuples: u64,
    pub stream_p2_curves: u64,
    pub stream_p2_pairs: u64,
    pub stream_p3_curves: u64,
    pub stream_p3a_ddh: u64,
    pub stream_p3a_lsb: u64,
    pub stream_p3b_hvzk: u64,
    pub stream_p3b_lsb: u64,
    pub stream_p4_targets: u64,
    pub stream_p4_walks: u64,
    pub p1a_curve_bits: Vec<u32>,
    pub p1a_msgs_per_curve: usize,
    pub p1b_curve_bits: Vec<u32>,
    pub p1b_pairs_per_curve: usize,
    pub p2_curve_bits: Vec<u32>,
    pub p2_pairs_per_curve: usize,
    pub p3_cold_curve_bits: Vec<u32>,
    pub max_small_d: u32,
    pub ddh_real_per_curve: usize,
    pub ddh_random_per_curve: usize,
    pub lsb_fresh_keys_per_curve: usize,
    pub hvzk_real_per_curve: usize,
    pub hvzk_sim_per_curve: usize,
    pub mi_bins: usize,
    pub rho_targets_per_curve: usize,
}

fn find_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("bad integer for {key}"))
}

fn find_u32_array(text: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]") + lb;
    rest[lb + 1..rb]
        .split(',')
        .filter(|s| !s.trim().is_empty())
        .map(|s| s.trim().parse::<u32>().expect("bad array element"))
        .collect()
}

pub fn parse_seeds_json(text: &str) -> SeedsConfig {
    SeedsConfig {
        stream_p1a_curves: find_u64(text, "panel1a_ecvrf_curves"),
        stream_p1a_msgs: find_u64(text, "panel1a_ecvrf_messages"),
        stream_p1b_curves: find_u64(text, "panel1b_k2_pairing_curves"),
        stream_p1b_tuples: find_u64(text, "panel1b_k2_pairing_tuples"),
        stream_p2_curves: find_u64(text, "panel2_nonce_reuse_curves"),
        stream_p2_pairs: find_u64(text, "panel2_nonce_reuse_pairs"),
        stream_p3_curves: find_u64(text, "panel3_cold_curves"),
        stream_p3a_ddh: find_u64(text, "panel3a_ddh_tuples"),
        stream_p3a_lsb: find_u64(text, "panel3a_lsb_keys"),
        stream_p3b_hvzk: find_u64(text, "panel3b_hvzk_transcripts"),
        stream_p3b_lsb: find_u64(text, "panel3b_lsb_transcripts"),
        stream_p4_targets: find_u64(text, "panel4_rho_targets"),
        stream_p4_walks: find_u64(text, "panel4_rho_walks"),
        p1a_curve_bits: find_u32_array(text, "ecvrf_curve_bits"),
        p1a_msgs_per_curve: find_u64(text, "ecvrf_messages_per_curve") as usize,
        p1b_curve_bits: find_u32_array(text, "k2_curve_bits"),
        p1b_pairs_per_curve: find_u64(text, "k2_pairs_per_curve") as usize,
        p2_curve_bits: find_u32_array(text, "nonce_reuse_curve_bits"),
        p2_pairs_per_curve: find_u64(text, "pairs_per_curve") as usize,
        p3_cold_curve_bits: find_u32_array(text, "cold_curve_bits"),
        max_small_d: find_u64(text, "max_small_embedding_degree_check") as u32,
        ddh_real_per_curve: find_u64(text, "ddh_real_per_curve") as usize,
        ddh_random_per_curve: find_u64(text, "ddh_random_per_curve") as usize,
        lsb_fresh_keys_per_curve: find_u64(text, "lsb_fresh_keys_per_curve") as usize,
        hvzk_real_per_curve: find_u64(text, "hvzk_real_per_curve") as usize,
        hvzk_sim_per_curve: find_u64(text, "hvzk_sim_per_curve") as usize,
        mi_bins: find_u64(text, "mi_bins") as usize,
        rho_targets_per_curve: find_u64(text, "rho_targets_per_curve") as usize,
    }
}
