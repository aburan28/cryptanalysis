#![forbid(unsafe_code)]

pub mod bigint;
pub mod ec;
pub mod lll;

use std::collections::{BTreeSet, HashMap};
use std::time::Instant;

use bigint::BigInt;
use ec::{
    add_mod, det_mod_p, inv_mod, mul_mod, rank_mod_p, right_kernel_mod_p, sample_prime_bits,
    sample_prime_order_curve, solve_linear_mod_p, sub_mod, Curve, FieldOps, Point, SplitMix64,
};
use lll::{build_mod_orth_basis, center_mod, cohen_lll, is_orth_mod, vec_l2_norm};

#[derive(Clone, Debug)]
pub struct HsspConfig {
    pub n: usize,
    pub m: usize,
    pub bits: Vec<u32>,
}

#[derive(Clone, Debug)]
pub struct SeedsManifest {
    pub study_id: String,
    pub master_seed: u64,
    pub stream_panel1_hssp: u64,
    pub stream_panel1_hnp: u64,
    pub stream_panel1_collinear: u64,
    pub stream_panel2_curve_gen: u64,
    pub stream_panel2_orth_trials: u64,
    pub stream_panel2_subset_sum: u64,
    pub stream_panel3_curve_gen: u64,
    pub stream_panel3_veronese_rr: u64,
    pub stream_panel3_veronese_lll: u64,
    pub stream_panel3_solver_targets: u64,
    pub stream_panel3_solver_walks: u64,
    pub panel1_hssp_configs: Vec<HsspConfig>,
    pub panel1_hnp_bits: Vec<u32>,
    pub panel1_hnp_msbs: Vec<u32>,
    pub panel1_hnp_total: usize,
    pub panel1_hnp_samples: usize,
    pub panel1_collinear_trials_per_curve: usize,
    pub panel1_collinear_points: usize,
    pub panel2_curve_bits: Vec<u32>,
    pub panel2_m_values: Vec<usize>,
    pub panel2_trials_per_cell: usize,
    pub panel2_smooth_denom: u64,
    pub panel2_chi2_bins: usize,
    pub lll_delta_num: u64,
    pub lll_delta_den: u64,
    pub panel2_mitm_pool: usize,
    pub panel2_mitm_targets_per_curve: usize,
    pub panel2_mitm_max_hits: usize,
    pub panel2_lll_ss_trials_per_curve: usize,
    pub panel2_lll_ss_pool: usize,
    pub panel3_curve_bits: Vec<u32>,
    pub panel3_planted_per_curve: usize,
    pub panel3_random_per_curve: usize,
    pub panel3_orth_trials_per_curve: usize,
    pub panel3_m_deg2: usize,
    pub panel3_m_deg3: usize,
    pub panel3_smooth_denom: u64,
    pub panel3_targets_per_curve: usize,
    pub panel3_rho_width: usize,
    pub panel3_ic_fb_denom: u64,
    pub panel3_lll_ic_dim: usize,
}

/// Minimal zero-dependency parser for the frozen `SEEDS.json` manifest.
pub fn parse_seeds_json(text: &str) -> SeedsManifest {
    fn find_u64(text: &str, key: &str) -> u64 {
        let pat = format!("\"{}\":", key);
        let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {}", key)) + pat.len();
        let rest = text[idx..].trim_start();
        let end = rest
            .find(|c: char| !c.is_ascii_digit())
            .unwrap_or(rest.len());
        rest[..end].parse::<u64>().unwrap()
    }

    fn find_str(text: &str, key: &str) -> String {
        let pat = format!("\"{}\":", key);
        let idx = text.find(&pat).unwrap() + pat.len();
        let rest = text[idx..].trim_start();
        assert!(rest.starts_with('"'));
        let inner = &rest[1..];
        let end = inner.find('"').unwrap();
        inner[..end].to_string()
    }

    fn find_u64_array(text: &str, key: &str) -> Vec<u64> {
        let pat = format!("\"{}\":", key);
        let idx = text.find(&pat).unwrap_or_else(|| panic!("missing array {}", key)) + pat.len();
        let rest = text[idx..].trim_start();
        assert!(rest.starts_with('['));
        let end = rest.find(']').unwrap();
        rest[1..end]
            .split(',')
            .map(|s| s.trim())
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<u64>().unwrap())
            .collect()
    }

    fn parse_hssp_configs(text: &str) -> Vec<HsspConfig> {
        let pat = "\"panel1_hssp_configs\":";
        let idx = text.find(pat).unwrap() + pat.len();
        let rest = text[idx..].trim_start();
        assert!(rest.starts_with('['));
        let mut out = Vec::new();
        let mut cur = &rest[1..];
        while let Some(obj_start) = cur.find('{') {
            let close_arr = cur.find(']').unwrap_or(usize::MAX);
            if close_arr < obj_start {
                break;
            }
            let obj_end = cur[obj_start..].find('}').unwrap() + obj_start;
            let obj = &cur[obj_start..=obj_end];
            let n = find_u64(obj, "n") as usize;
            let m = find_u64(obj, "m") as usize;
            let bits = find_u64_array(obj, "bits")
                .into_iter()
                .map(|v| v as u32)
                .collect();
            out.push(HsspConfig { n, m, bits });
            cur = &cur[obj_end + 1..];
        }
        out
    }

    fn slice_block<'a>(text: &'a str, key: &str) -> &'a str {
        let pat = format!("\"{}\":", key);
        let idx = text.find(&pat).unwrap() + pat.len();
        let rest = text[idx..].trim_start();
        assert!(rest.starts_with('{'));
        let end = rest.find('}').unwrap();
        &rest[..=end]
    }

    let streams = slice_block(text, "streams");
    let hnp = slice_block(text, "panel1_hnp_params");
    let coll = slice_block(text, "panel1_collinear_params");
    let p2o = slice_block(text, "panel2_orth_params");
    let p2s = slice_block(text, "panel2_subset_sum_params");
    let p3v = slice_block(text, "panel3_veronese_params");
    let p3s = slice_block(text, "panel3_solver_params");

    SeedsManifest {
        study_id: find_str(text, "study_id"),
        master_seed: find_u64(text, "master_seed"),
        stream_panel1_hssp: find_u64(streams, "panel1_hssp"),
        stream_panel1_hnp: find_u64(streams, "panel1_hnp"),
        stream_panel1_collinear: find_u64(streams, "panel1_collinear"),
        stream_panel2_curve_gen: find_u64(streams, "panel2_curve_gen"),
        stream_panel2_orth_trials: find_u64(streams, "panel2_orth_trials"),
        stream_panel2_subset_sum: find_u64(streams, "panel2_subset_sum"),
        stream_panel3_curve_gen: find_u64(streams, "panel3_curve_gen"),
        stream_panel3_veronese_rr: find_u64(streams, "panel3_veronese_rr"),
        stream_panel3_veronese_lll: find_u64(streams, "panel3_veronese_lll"),
        stream_panel3_solver_targets: find_u64(streams, "panel3_solver_targets"),
        stream_panel3_solver_walks: find_u64(streams, "panel3_solver_walks"),
        panel1_hssp_configs: parse_hssp_configs(text),
        panel1_hnp_bits: find_u64_array(hnp, "bits").into_iter().map(|v| v as u32).collect(),
        panel1_hnp_msbs: find_u64_array(hnp, "known_msbs")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel1_hnp_total: find_u64(hnp, "total_instances") as usize,
        panel1_hnp_samples: find_u64(hnp, "samples_per_instance") as usize,
        panel1_collinear_trials_per_curve: find_u64(coll, "trials_per_curve") as usize,
        panel1_collinear_points: find_u64(coll, "points_per_trial") as usize,
        panel2_curve_bits: find_u64_array(text, "panel2_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel2_m_values: find_u64_array(p2o, "m_values")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        panel2_trials_per_cell: find_u64(p2o, "trials_per_cell") as usize,
        panel2_smooth_denom: find_u64(p2o, "smooth_x_denom"),
        panel2_chi2_bins: find_u64(p2o, "chi2_bins") as usize,
        lll_delta_num: find_u64(p2o, "lll_delta_num"),
        lll_delta_den: find_u64(p2o, "lll_delta_den"),
        panel2_mitm_pool: find_u64(p2s, "mitm_pool_size") as usize,
        panel2_mitm_targets_per_curve: find_u64(p2s, "targets_per_curve") as usize,
        panel2_mitm_max_hits: find_u64(p2s, "max_hits_per_target") as usize,
        panel2_lll_ss_trials_per_curve: find_u64(p2s, "lll_trials_per_curve") as usize,
        panel2_lll_ss_pool: find_u64(p2s, "lll_pool_size") as usize,
        panel3_curve_bits: find_u64_array(text, "panel3_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel3_planted_per_curve: find_u64(p3v, "planted_per_curve") as usize,
        panel3_random_per_curve: find_u64(p3v, "random_per_curve") as usize,
        panel3_orth_trials_per_curve: find_u64(p3v, "orth_trials_per_curve") as usize,
        panel3_m_deg2: find_u64(p3v, "m_deg2") as usize,
        panel3_m_deg3: find_u64(p3v, "m_deg3") as usize,
        panel3_smooth_denom: find_u64(p3v, "smooth_x_denom"),
        panel3_targets_per_curve: find_u64(p3s, "targets_per_curve") as usize,
        panel3_rho_width: find_u64(p3s, "rho_walk_width") as usize,
        panel3_ic_fb_denom: find_u64(p3s, "ic_fb_denom"),
        panel3_lll_ic_dim: find_u64(p3s, "lll_ic_dim") as usize,
    }
}

// ============================================================================
// Statistics Helpers
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = (sse / ((n - 2) as f64) / sxx).sqrt();
    // Student-t 97.5% quantile approximation (exact for df=14 -> 2.1448, df=62 -> 1.9990)
    let df = (n - 2) as f64;
    let t975 = if n == 16 {
        2.1448
    } else if n == 64 {
        1.9990
    } else {
        1.96 + 2.37 / df + 2.8 / (df * df)
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t975 * se_slope,
        ci95_hi: slope + t975 * se_slope,
        n,
    }
}

pub fn two_prop_z(k1: u64, n1: u64, k2: u64, n2: u64) -> f64 {
    let p1 = (k1 as f64) / (n1 as f64);
    let p2 = (k2 as f64) / (n2 as f64);
    let p_pool = ((k1 + k2) as f64) / ((n1 + n2) as f64);
    let se = (p_pool * (1.0 - p_pool) * (1.0 / (n1 as f64) + 1.0 / (n2 as f64))).sqrt();
    if se == 0.0 { 0.0 } else { (p1 - p2) / se }
}

pub fn one_prop_z(k: u64, n: u64, p0: f64) -> f64 {
    let phat = (k as f64) / (n as f64);
    let se = (p0 * (1.0 - p0) / (n as f64)).sqrt();
    if se == 0.0 { 0.0 } else { (phat - p0) / se }
}

/// Wilson-Hilferty normal Z transform of chi-squared(df) statistic.
pub fn chi2_wilson_hilferty_z(chi2: f64, df: usize) -> f64 {
    let k = df as f64;
    let ratio = (chi2 / k).cbrt();
    let num = ratio - (1.0 - 2.0 / (9.0 * k));
    let den = (2.0 / (9.0 * k)).sqrt();
    num / den
}

/// One-sample Kolmogorov-Smirnov test against Uniform[0, 1).
/// Returns `(D_ks, sqrt_n_d, approx_p_value)`.
pub fn ks_uniform_test(samples: &[f64]) -> (f64, f64, f64) {
    let n = samples.len();
    if n == 0 {
        return (0.0, 0.0, 1.0);
    }
    let mut s = samples.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let nf = n as f64;
    let mut d_max = 0.0_f64;
    for (i, &u) in s.iter().enumerate() {
        let d_plus = ((i + 1) as f64) / nf - u;
        let d_minus = u - (i as f64) / nf;
        d_max = d_max.max(d_plus).max(d_minus);
    }
    let lam = (nf.sqrt() + 0.12 + 0.11 / nf.sqrt()) * d_max;
    // Kolmogorov survival series: 2 * sum_{j=1}^infty (-1)^{j-1} exp(-2 j^2 lam^2)
    let mut p = 0.0_f64;
    for j in 1..=20 {
        let jf = j as f64;
        let term = (-2.0 * jf * jf * lam * lam).exp();
        if j % 2 == 1 {
            p += 2.0 * term;
        } else {
            p -= 2.0 * term;
        }
    }
    (d_max, nf.sqrt() * d_max, p.clamp(0.0, 1.0))
}

// ============================================================================
// Panel 1: Positive Controls (HSSP, Kannan HNP, Collinear Riemann-Roch)
// ============================================================================

#[derive(Clone, Debug)]
pub struct HsspTrialResult {
    pub n: usize,
    pub m: usize,
    pub bits: u32,
    pub modulus: u64,
    pub stage1_exact_z_orth: bool,
    pub stage2_exact_recovery: bool,
    pub spectral_gap_ratio: f64,
    pub wall_ms: f64,
}

fn sample_identifiable_binary_matrix(rng: &mut SplitMix64, m: usize, n: usize, p: u64) -> Vec<Vec<u8>> {
    loop {
        let mut cols: Vec<Vec<u8>> = Vec::with_capacity(n);
        for _ in 0..n {
            let mut col = vec![0u8; m];
            for v in &mut col {
                *v = (rng.next_u64() & 1) as u8;
            }
            cols.push(col);
        }
        // Require each column weight in [2, m-2], no column support subset of another,
        // and full rank over F_p.
        let mut ok = true;
        for c in &cols {
            let w: usize = c.iter().map(|&b| b as usize).sum();
            if w < 2 || w > m - 2 {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        for i in 0..n {
            for j in 0..n {
                if i == j {
                    continue;
                }
                // Reject if cols[i] <= cols[j] entrywise (ambiguous reparametrization)
                let subset = (0..m).all(|r| cols[i][r] <= cols[j][r]);
                if subset {
                    ok = false;
                    break;
                }
            }
            if !ok {
                break;
            }
        }
        if !ok {
            continue;
        }
        let mat_u64: Vec<Vec<u64>> = (0..m)
            .map(|r| (0..n).map(|c| cols[c][r] as u64).collect())
            .collect();
        if rank_mod_p(&mat_u64, p) != n {
            continue;
        }
        // Check information-theoretic uniqueness: no non-trivial signed combination
        // u in {-1, 0, 1}^n \ {0, e_j} yields a minimal binary vector in {0,1}^m.
        let mut unique = true;
        let total_ternary = 3usize.pow(n as u32);
        for code in 1..total_ternary {
            let mut coeffs = vec![0i32; n];
            let mut tmp = code;
            let mut nnz = 0usize;
            let mut has_neg = false;
            for c in &mut coeffs {
                let d = tmp % 3;
                tmp /= 3;
                *c = match d {
                    0 => 0,
                    1 => {
                        nnz += 1;
                        1
                    }
                    _ => {
                        nnz += 1;
                        has_neg = true;
                        -1
                    }
                };
            }
            if nnz <= 1 || !has_neg {
                continue;
            }
            let is_bin = (0..m).all(|r| {
                let mut s = 0i32;
                for (j, &cj) in coeffs.iter().enumerate() {
                    s += cj * (cols[j][r] as i32);
                }
                s == 0 || s == 1
            });
            if is_bin {
                unique = false;
                break;
            }
        }
        if unique {
            return cols;
        }
    }
}

pub fn run_single_hssp_blind(
    rng: &mut SplitMix64,
    n: usize,
    m: usize,
    bits: u32,
    delta_num: u64,
    delta_den: u64,
) -> HsspTrialResult {
    let modulus = sample_prime_bits(rng, bits);
    let cols = sample_identifiable_binary_matrix(rng, m, n, modulus);
    let mut x_secret = Vec::with_capacity(n);
    for _ in 0..n {
        x_secret.push(1 + rng.gen_range(modulus - 1));
    }
    let mut a = vec![0u64; m];
    for r in 0..m {
        let mut s = 0u64;
        for c in 0..n {
            if cols[c][r] == 1 {
                s = add_mod(s, x_secret[c], modulus);
            }
        }
        a[r] = s;
    }

    let t0 = Instant::now();
    // Blind Stage 1: build exact L^perp(a) mod modulus and run exact Cohen LLL
    let mut basis = build_mod_orth_basis(&[a.clone()], modulus).expect("nonzero a");
    let _stats = cohen_lll(&mut basis, delta_num, delta_den);
    basis.sort_by(|u, v| vec_l2_norm(u).total_cmp(&vec_l2_norm(v)));

    let k_orth = m - n;
    let short_vecs = &basis[..k_orth];
    let norm_last_short = vec_l2_norm(&basis[k_orth - 1]);
    let norm_first_long = vec_l2_norm(&basis[k_orth]);
    let spectral_gap_ratio = if norm_last_short > 0.0 {
        norm_first_long / norm_last_short
    } else {
        0.0
    };

    // Check Stage 1 exact integer orthogonality V * C == 0 over Z (not just mod M!)
    let mut stage1_ok = true;
    for v in short_vecs {
        for col in &cols {
            let mut dot_z = BigInt::zero();
            let mut dummy_ops = 0u64;
            for (vi, &ci) in v.iter().zip(col.iter()) {
                if ci == 1 {
                    dot_z = dot_z.add_ops(vi, &mut dummy_ops);
                }
            }
            if !dot_z.is_zero() {
                stage1_ok = false;
                break;
            }
        }
    }

    // Blind Stage 2: compute right kernel of V mod modulus, enumerate binary vectors in ker(V)
    let v_mod: Vec<Vec<u64>> = short_vecs
        .iter()
        .map(|v| v.iter().map(|x| x.rem_u64_euclid(modulus)).collect())
        .collect();
    let (kern, _free_cols) = right_kernel_mod_p(&v_mod, modulus);
    let mut stage2_ok = false;
    if !kern.is_empty() && kern[0].len() == n {
        let mut bin_vecs: Vec<Vec<u8>> = Vec::new();
        for mask in 1usize..(1usize << n) {
            let mut cand = vec![0u8; m];
            let mut all_bin = true;
            for (r, cand_entry) in cand.iter_mut().enumerate().take(m) {
                let mut acc = 0u64;
                for (j, &kval) in kern[r].iter().enumerate().take(n) {
                    if ((mask >> j) & 1) == 1 {
                        acc = add_mod(acc, kval, modulus);
                    }
                }
                if acc == 0 || acc == 1 {
                    *cand_entry = acc as u8;
                } else {
                    all_bin = false;
                    break;
                }
            }
            if all_bin {
                bin_vecs.push(cand);
            }
        }
        // Keep minimal (indecomposable) binary vectors: remove any c == a + b
        let mut minimal: Vec<Vec<u8>> = Vec::new();
        for (idx, c) in bin_vecs.iter().enumerate() {
            let mut is_sum = false;
            for (i, a_v) in bin_vecs.iter().enumerate() {
                if i == idx {
                    continue;
                }
                for (j, b_v) in bin_vecs.iter().enumerate().skip(i + 1) {
                    if j == idx {
                        continue;
                    }
                    if (0..m).all(|r| a_v[r] + b_v[r] == c[r]) {
                        is_sum = true;
                        break;
                    }
                }
                if is_sum {
                    break;
                }
            }
            if !is_sum {
                minimal.push(c.clone());
            }
        }
        if minimal.len() == n {
            let c_mat: Vec<Vec<u64>> = (0..m)
                .map(|r| (0..n).map(|j| minimal[j][r] as u64).collect())
                .collect();
            if let Some(x_rec) = solve_linear_mod_p(&c_mat, &a, modulus) {
                let true_set: BTreeSet<(Vec<u8>, u64)> = cols
                    .iter()
                    .cloned()
                    .zip(x_secret.iter().copied())
                    .collect();
                let rec_set: BTreeSet<(Vec<u8>, u64)> = minimal
                    .into_iter()
                    .zip(x_rec)
                    .collect();
                stage2_ok = true_set == rec_set;
            }
        }
    }

    HsspTrialResult {
        n,
        m,
        bits,
        modulus,
        stage1_exact_z_orth: stage1_ok,
        stage2_exact_recovery: stage2_ok,
        spectral_gap_ratio,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

#[derive(Clone, Debug)]
pub struct HnpTrialResult {
    pub bits: u32,
    pub known_msbs: u32,
    pub order_n: u64,
    pub recovered: bool,
    pub wall_ms: f64,
}

pub fn run_single_kannan_hnp(
    rng: &mut SplitMix64,
    bits: u32,
    known_msbs: u32,
    samples: usize,
    delta_num: u64,
    delta_den: u64,
) -> HnpTrialResult {
    let n = sample_prime_bits(rng, bits);
    let d_secret = 1 + rng.gen_range(n - 1);
    let scale = 1u64 << known_msbs;
    let bound_b = (n / scale).max(2);
    let half_b = bound_b / 2;

    let mut ts = Vec::with_capacity(samples);
    let mut us_centered = Vec::with_capacity(samples);
    for _ in 0..samples {
        let k_i = rng.gen_range(bound_b); // top `known_msbs` bits are 0
        let t_i = 1 + rng.gen_range(n - 1);
        // k_i == t_i * d_secret - u_i mod n => u_i = (t_i * d_secret - k_i) mod n
        let u_i = sub_mod(mul_mod(t_i, d_secret, n), k_i, n);
        // Center k_i' = k_i - half_b => k_i' == t_i * d_secret - (u_i + half_b) mod n
        let u_prime = add_mod(u_i, half_b % n, n);
        ts.push(t_i);
        us_centered.push(u_prime);
    }

    let t0 = Instant::now();
    let dim = samples + 2;
    let mut basis = vec![vec![BigInt::zero(); dim]; dim];
    let scale_n = BigInt::from_i128((scale as i128) * (n as i128));
    for (i, row) in basis.iter_mut().enumerate().take(samples) {
        row[i] = scale_n.clone();
    }
    for i in 0..samples {
        basis[samples][i] = BigInt::from_i128((scale as i128) * (ts[i] as i128));
    }
    basis[samples][samples] = BigInt::one();

    let embed_w = n / 2;
    for i in 0..samples {
        basis[samples + 1][i] = BigInt::from_i128(-((scale as i128) * (us_centered[i] as i128)));
    }
    basis[samples + 1][samples + 1] = BigInt::from_u64(embed_w);

    let _stats = cohen_lll(&mut basis, delta_num, delta_den);

    let mut recovered = false;
    let target_w = BigInt::from_u64(embed_w);
    let neg_target_w = target_w.neg();
    for row in &basis {
        let last = &row[samples + 1];
        if *last == target_w || *last == neg_target_w {
            let cand_raw = if *last == target_w {
                row[samples].rem_u64_euclid(n)
            } else {
                row[samples].neg().rem_u64_euclid(n)
            };
            if cand_raw == d_secret {
                recovered = true;
                break;
            }
        }
    }

    HnpTrialResult {
        bits,
        known_msbs,
        order_n: n,
        recovered,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub hssp_total: usize,
    pub hssp_stage1_exact_z: usize,
    pub hssp_stage2_recovered: usize,
    pub hssp_mean_gap: f64,
    pub hssp_mean_ms: f64,
    pub hnp_total: usize,
    pub hnp_recovered: usize,
    pub hnp_mean_ms: f64,
    pub collinear_total: usize,
    pub collinear_detected: usize,
    pub collinear_false_positives: usize,
    pub hssp_by_regime: Vec<(usize, usize, usize, usize, f64, f64)>,
}

pub fn run_panel1(manifest: &SeedsManifest, curves: &[Curve]) -> Panel1Summary {
    let mut rng_hssp = SplitMix64::new(manifest.stream_panel1_hssp);
    let mut hssp_results = Vec::new();
    let mut hssp_by_regime = Vec::new();
    for cfg in &manifest.panel1_hssp_configs {
        let mut s1 = 0usize;
        let mut s2 = 0usize;
        let mut sum_gap = 0.0;
        let mut sum_ms = 0.0;
        for &b in &cfg.bits {
            let res = run_single_hssp_blind(
                &mut rng_hssp,
                cfg.n,
                cfg.m,
                b,
                manifest.lll_delta_num,
                manifest.lll_delta_den,
            );
            if res.stage1_exact_z_orth {
                s1 += 1;
            }
            if res.stage2_exact_recovery {
                s2 += 1;
            }
            sum_gap += res.spectral_gap_ratio;
            sum_ms += res.wall_ms;
            hssp_results.push(res);
        }
        let cnt = cfg.bits.len() as f64;
        hssp_by_regime.push((cfg.n, cfg.m, s1, s2, sum_gap / cnt, sum_ms / cnt));
    }

    let mut rng_hnp = SplitMix64::new(manifest.stream_panel1_hnp);
    let mut hnp_recovered = 0usize;
    let mut hnp_sum_ms = 0.0;
    for idx in 0..manifest.panel1_hnp_total {
        let bits = manifest.panel1_hnp_bits[idx % manifest.panel1_hnp_bits.len()];
        let msbs = manifest.panel1_hnp_msbs[(idx / manifest.panel1_hnp_bits.len()) % manifest.panel1_hnp_msbs.len()];
        let res = run_single_kannan_hnp(
            &mut rng_hnp,
            bits,
            msbs,
            manifest.panel1_hnp_samples,
            manifest.lll_delta_num,
            manifest.lll_delta_den,
        );
        if res.recovered {
            hnp_recovered += 1;
        }
        hnp_sum_ms += res.wall_ms;
    }

    // Control 1C: Planted E(F_p) collinear triples via exact 3x3 Veronese (1, x, y) determinant
    let mut rng_coll = SplitMix64::new(manifest.stream_panel1_collinear);
    let mut coll_total = 0usize;
    let mut coll_detected = 0usize;
    let mut coll_fp = 0usize;
    let m_pts = manifest.panel1_collinear_points;
    for curve in curves {
        for _ in 0..manifest.panel1_collinear_trials_per_curve {
            coll_total += 1;
            // Plant 3 distinct points P_a + P_b + P_c == O
            let (pa, pb, pc) = loop {
                let s1 = 1 + rng_coll.gen_range(curve.order - 1);
                let s2 = 1 + rng_coll.gen_range(curve.order - 1);
                let s3 = (curve.order - ((s1 + s2) % curve.order)) % curve.order;
                if s3 == 0 || s1 == s2 || s1 == s3 || s2 == s3 {
                    continue;
                }
                let p1 = curve.mul(s1, curve.g);
                let p2 = curve.mul(s2, curve.g);
                let p3 = curve.mul(s3, curve.g);
                if let (Point::Aff(x1, _), Point::Aff(x2, _), Point::Aff(x3, _)) = (p1, p2, p3) {
                    if x1 != x2 && x1 != x3 && x2 != x3 {
                        break (p1, p2, p3);
                    }
                }
            };
            let mut pts = vec![pa, pb, pc];
            while pts.len() < m_pts {
                let s = 1 + rng_coll.gen_range(curve.order - 1);
                let p = curve.mul(s, curve.g);
                if p != Point::Inf && !pts.contains(&p) {
                    pts.push(p);
                }
            }
            let planted_set = [pa, pb, pc];
            rng_coll.shuffle(&mut pts);

            // Blindly check all C(m, 3) triples via 3x3 Veronese (1, x, y) det mod p
            let mut found_planted = false;
            for i in 0..m_pts {
                for j in (i + 1)..m_pts {
                    for k in (j + 1)..m_pts {
                        let (Point::Aff(x1, y1), Point::Aff(x2, y2), Point::Aff(x3, y3)) =
                            (pts[i], pts[j], pts[k])
                        else {
                            continue;
                        };
                        let mat = vec![vec![1, x1, y1], vec![1, x2, y2], vec![1, x3, y3]];
                        let d = det_mod_p(&mat, curve.p);
                        if d == 0 {
                            let sum_pt = curve.add(curve.add(pts[i], pts[j]), pts[k]);
                            if sum_pt != Point::Inf {
                                coll_fp += 1;
                            }
                            if planted_set.contains(&pts[i])
                                && planted_set.contains(&pts[j])
                                && planted_set.contains(&pts[k])
                            {
                                found_planted = true;
                            }
                        }
                    }
                }
            }
            if found_planted {
                coll_detected += 1;
            }
        }
    }

    let hssp_total = hssp_results.len();
    let hssp_s1 = hssp_results.iter().filter(|r| r.stage1_exact_z_orth).count();
    let hssp_s2 = hssp_results.iter().filter(|r| r.stage2_exact_recovery).count();
    let hssp_mean_gap =
        hssp_results.iter().map(|r| r.spectral_gap_ratio).sum::<f64>() / (hssp_total as f64);
    let hssp_mean_ms = hssp_results.iter().map(|r| r.wall_ms).sum::<f64>() / (hssp_total as f64);

    Panel1Summary {
        hssp_total,
        hssp_stage1_exact_z: hssp_s1,
        hssp_stage2_recovered: hssp_s2,
        hssp_mean_gap,
        hssp_mean_ms,
        hnp_total: manifest.panel1_hnp_total,
        hnp_recovered,
        hnp_mean_ms: hnp_sum_ms / (manifest.panel1_hnp_total as f64),
        collinear_total: coll_total,
        collinear_detected: coll_detected,
        collinear_false_positives: coll_fp,
        hssp_by_regime,
    }
}

// ============================================================================
// Panel 2: Prime-Order E(F_p) Orthogonal-Lattice & Subset-Sum Decoupling
// ============================================================================

#[derive(Clone, Debug)]
pub struct LatticeArmStats {
    pub label: String,
    pub total_vectors: u64,
    pub orth_verified: u64,
    pub parity_verified: u64,
    pub zero_hits_orth: u64,
    pub zero_hits_rand: u64,
    pub smooth_hits_orth: u64,
    pub smooth_hits_rand: u64,
    pub smooth_z_vs_rand: f64,
    pub smooth_z_vs_null: f64,
    pub chi2_stat: f64,
    pub chi2_z: f64,
    pub ks_d: f64,
    pub ks_p: f64,
    pub mean_norm_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2DimRow {
    pub m: usize,
    pub vectors_per_arm: u64,
    pub x_mean_norm_ratio: f64,
    pub xy_mean_norm_ratio: f64,
    pub x_smooth_rate: f64,
    pub xy_smooth_rate: f64,
    pub rand_smooth_rate: f64,
    pub x_zero_hits: u64,
    pub xy_zero_hits: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub num_curves: usize,
    pub total_orth_vectors: u64,
    pub total_orth_verified: u64,
    pub total_parity_verified: u64,
    pub x_arm: LatticeArmStats,
    pub xy_arm: LatticeArmStats,
    pub by_dim: Vec<Panel2DimRow>,
    pub mitm_targets_tested: u64,
    pub mitm_ternary_x_hits: u64,
    pub mitm_group_transfers: u64,
    pub lll_ss_trials: u64,
    pub lll_ss_x_hits: u64,
    pub lll_ss_ternary_hits: u64,
    pub lll_ss_group_transfers: u64,
}

struct ArmAccumulator {
    total: u64,
    orth_ok: u64,
    parity_ok: u64,
    zero_orth: u64,
    zero_rand: u64,
    smooth_orth: u64,
    smooth_rand: u64,
    norm_ratio_sum: f64,
    bins: Vec<u64>,
    u_samples: Vec<f64>,
}

impl ArmAccumulator {
    fn new(n_bins: usize) -> Self {
        Self {
            total: 0,
            orth_ok: 0,
            parity_ok: 0,
            zero_orth: 0,
            zero_rand: 0,
            smooth_orth: 0,
            smooth_rand: 0,
            norm_ratio_sum: 0.0,
            bins: vec![0u64; n_bins],
            u_samples: Vec::new(),
        }
    }

    fn finalize(self, label: &str, smooth_denom: u64) -> LatticeArmStats {
        let p0 = 1.0 / (smooth_denom as f64);
        let smooth_z_vs_rand = two_prop_z(self.smooth_orth, self.total, self.smooth_rand, self.total);
        let smooth_z_vs_null = one_prop_z(self.smooth_orth, self.total, p0);
        let nb = self.bins.len();
        let expected = (self.total as f64) / (nb as f64);
        let chi2: f64 = self
            .bins
            .iter()
            .map(|&c| {
                let d = (c as f64) - expected;
                d * d / expected
            })
            .sum();
        let chi2_z = chi2_wilson_hilferty_z(chi2, nb - 1);
        let (ks_d, _ks_lam, ks_p) = ks_uniform_test(&self.u_samples);
        LatticeArmStats {
            label: label.to_string(),
            total_vectors: self.total,
            orth_verified: self.orth_ok,
            parity_verified: self.parity_ok,
            zero_hits_orth: self.zero_orth,
            zero_hits_rand: self.zero_rand,
            smooth_hits_orth: self.smooth_orth,
            smooth_hits_rand: self.smooth_rand,
            smooth_z_vs_rand,
            smooth_z_vs_null,
            chi2_stat: chi2,
            chi2_z,
            ks_d,
            ks_p,
            mean_norm_ratio: self.norm_ratio_sum / (self.total as f64),
        }
    }
}

fn eval_comb_and_scalar(
    curve: &Curve,
    v: &[BigInt],
    pts: &[Point],
    scalars: &[u64],
) -> (Point, u64, bool) {
    let mut r_pt = Point::Inf;
    let mut s_acc = 0u64;
    let mut dummy = FieldOps::default();
    for ((vi, &pt), &ci) in v.iter().zip(pts.iter()).zip(scalars.iter()) {
        let v_mod_n = vi.rem_u64_euclid(curve.order);
        if v_mod_n != 0 {
            let term = curve.mul_counted(v_mod_n, pt, &mut dummy);
            r_pt = curve.add_counted(r_pt, term, &mut dummy);
            s_acc = add_mod(s_acc, mul_mod(v_mod_n, ci, curve.order), curve.order);
        }
    }
    let check_pt = curve.mul(s_acc, curve.g);
    (r_pt, s_acc, check_pt == r_pt)
}

fn make_norm_identical_random(v: &[BigInt], rng: &mut SplitMix64) -> Vec<BigInt> {
    let mut out = v.to_vec();
    rng.shuffle(&mut out);
    for entry in &mut out {
        if (rng.next_u64() & 1) == 1 {
            *entry = entry.neg();
        }
    }
    out
}

pub fn run_panel2(manifest: &SeedsManifest, curves: &[Curve]) -> Panel2Summary {
    let mut rng = SplitMix64::new(manifest.stream_panel2_orth_trials);
    let mut x_acc = ArmAccumulator::new(manifest.panel2_chi2_bins);
    let mut xy_acc = ArmAccumulator::new(manifest.panel2_chi2_bins);
    let mut by_dim = Vec::new();

    for &m in &manifest.panel2_m_values {
        let mut dim_vecs = 0u64;
        let mut dim_x_nr = 0.0;
        let mut dim_xy_nr = 0.0;
        let mut dim_x_sm = 0u64;
        let mut dim_xy_sm = 0u64;
        let mut dim_rand_sm = 0u64;
        let mut dim_x_zero = 0u64;
        let mut dim_xy_zero = 0u64;

        for curve in curves {
            let smooth_thresh = curve.p / manifest.panel2_smooth_denom;
            let scale_x = (curve.p as f64).powf(1.0 / (m as f64));
            let scale_xy = (curve.p as f64).powf(2.0 / (m as f64));

            for _ in 0..manifest.panel2_trials_per_cell {
                // Sample m points P_i = [c_i]G with distinct x and full-rank (x, y)
                let (pts, scalars, xs, ys) = loop {
                    let mut pts = Vec::with_capacity(m);
                    let mut scalars = Vec::with_capacity(m);
                    let mut xs = Vec::with_capacity(m);
                    let mut ys = Vec::with_capacity(m);
                    while pts.len() < m {
                        let c = 1 + rng.gen_range(curve.order - 1);
                        let p = curve.mul(c, curve.g);
                        if let Point::Aff(x, y) = p {
                            if !xs.contains(&x) && x != 0 {
                                pts.push(p);
                                scalars.push(c);
                                xs.push(x);
                                ys.push(y);
                            }
                        }
                    }
                    if rank_mod_p(&[xs.clone(), ys.clone()], curve.p) == 2 {
                        break (pts, scalars, xs, ys);
                    }
                };

                // Arm 1: x-only orthogonal lattice L^perp(x) mod p
                let rows_x = vec![xs.clone()];
                let mut basis_x = build_mod_orth_basis(&rows_x, curve.p).expect("x orth basis");
                let _ = cohen_lll(&mut basis_x, manifest.lll_delta_num, manifest.lll_delta_den);

                for v in &basis_x {
                    dim_vecs += 1;
                    x_acc.total += 1;
                    if is_orth_mod(v, &rows_x, curve.p) {
                        x_acc.orth_ok += 1;
                    }
                    let nr = vec_l2_norm(v) / scale_x;
                    x_acc.norm_ratio_sum += nr;
                    dim_x_nr += nr;

                    let (r_pt, s_v, par_ok) = eval_comb_and_scalar(curve, v, &pts, &scalars);
                    if par_ok {
                        x_acc.parity_ok += 1;
                    }
                    match r_pt {
                        Point::Inf => {
                            x_acc.zero_orth += 1;
                            dim_x_zero += 1;
                        }
                        Point::Aff(rx, _) => {
                            if rx < smooth_thresh {
                                x_acc.smooth_orth += 1;
                                dim_x_sm += 1;
                            }
                        }
                    }
                    let u = (s_v as f64) / (curve.order as f64);
                    let b_idx = ((u * (manifest.panel2_chi2_bins as f64)) as usize)
                        .min(manifest.panel2_chi2_bins - 1);
                    x_acc.bins[b_idx] += 1;
                    x_acc.u_samples.push(u);

                    let v_rand = make_norm_identical_random(v, &mut rng);
                    let (r_rand, _, _) = eval_comb_and_scalar(curve, &v_rand, &pts, &scalars);
                    match r_rand {
                        Point::Inf => x_acc.zero_rand += 1,
                        Point::Aff(rx, _) => {
                            if rx < smooth_thresh {
                                x_acc.smooth_rand += 1;
                                dim_rand_sm += 1;
                            }
                        }
                    }
                }

                // Arm 2: joint (x, y) orthogonal lattice L^perp(x, y) mod p
                let rows_xy = vec![xs, ys];
                let mut basis_xy =
                    build_mod_orth_basis(&rows_xy, curve.p).expect("xy orth basis");
                let _ = cohen_lll(&mut basis_xy, manifest.lll_delta_num, manifest.lll_delta_den);

                for v in &basis_xy {
                    xy_acc.total += 1;
                    if is_orth_mod(v, &rows_xy, curve.p) {
                        xy_acc.orth_ok += 1;
                    }
                    let nr = vec_l2_norm(v) / scale_xy;
                    xy_acc.norm_ratio_sum += nr;
                    dim_xy_nr += nr;

                    let (r_pt, s_v, par_ok) = eval_comb_and_scalar(curve, v, &pts, &scalars);
                    if par_ok {
                        xy_acc.parity_ok += 1;
                    }
                    match r_pt {
                        Point::Inf => {
                            xy_acc.zero_orth += 1;
                            dim_xy_zero += 1;
                        }
                        Point::Aff(rx, _) => {
                            if rx < smooth_thresh {
                                xy_acc.smooth_orth += 1;
                                dim_xy_sm += 1;
                            }
                        }
                    }
                    let u = (s_v as f64) / (curve.order as f64);
                    let b_idx = ((u * (manifest.panel2_chi2_bins as f64)) as usize)
                        .min(manifest.panel2_chi2_bins - 1);
                    xy_acc.bins[b_idx] += 1;
                    xy_acc.u_samples.push(u);

                    let v_rand = make_norm_identical_random(v, &mut rng);
                    let (r_rand, _, _) = eval_comb_and_scalar(curve, &v_rand, &pts, &scalars);
                    match r_rand {
                        Point::Inf => xy_acc.zero_rand += 1,
                        Point::Aff(rx, _) => {
                            if rx < smooth_thresh {
                                xy_acc.smooth_rand += 1;
                            }
                        }
                    }
                }
            }
        }

        by_dim.push(Panel2DimRow {
            m,
            vectors_per_arm: dim_vecs,
            x_mean_norm_ratio: dim_x_nr / (dim_vecs as f64),
            xy_mean_norm_ratio: dim_xy_nr / (dim_vecs as f64),
            x_smooth_rate: (dim_x_sm as f64) / (dim_vecs as f64),
            xy_smooth_rate: (dim_xy_sm as f64) / (dim_vecs as f64),
            rand_smooth_rate: (dim_rand_sm as f64) / (dim_vecs as f64),
            x_zero_hits: dim_x_zero,
            xy_zero_hits: dim_xy_zero,
        });
    }

    // Sub-experiment 2B: Exact MITM ternary x-coordinate subset-sum hits + LLL Kannan subset-sum
    let mut rng_ss = SplitMix64::new(manifest.stream_panel2_subset_sum);
    let half = manifest.panel2_mitm_pool / 2; // 8 -> 3^8 = 6561
    let mut mitm_targets_tested = 0u64;
    let mut mitm_ternary_x_hits = 0u64;
    let mut mitm_group_transfers = 0u64;
    let mut lll_ss_trials = 0u64;
    let mut lll_ss_x_hits = 0u64;
    let mut lll_ss_ternary_hits = 0u64;
    let mut lll_ss_group_transfers = 0u64;

    for curve in curves {
        // Sample pool of 16 points
        let mut pool_pts = Vec::with_capacity(manifest.panel2_mitm_pool);
        let mut pool_xs = Vec::with_capacity(manifest.panel2_mitm_pool);
        let mut pool_cs = Vec::with_capacity(manifest.panel2_mitm_pool);
        while pool_pts.len() < manifest.panel2_mitm_pool {
            let c = 1 + rng_ss.gen_range(curve.order - 1);
            let pt = curve.mul(c, curve.g);
            if let Point::Aff(x, _) = pt {
                if !pool_xs.contains(&x) && x != 0 {
                    pool_pts.push(pt);
                    pool_xs.push(x);
                    pool_cs.push(c);
                }
            }
        }

        // Precompute left half sums (3^half)
        let n_half = 3usize.pow(half as u32);
        let mut left_map: HashMap<u64, u32> = HashMap::with_capacity(n_half);
        for code in 0..n_half {
            let mut tmp = code;
            let mut s = 0u64;
            for &lx in &pool_xs[..half] {
                let d = tmp % 3;
                tmp /= 3;
                if d == 1 {
                    s = add_mod(s, lx, curve.p);
                } else if d == 2 {
                    s = sub_mod(s, lx, curve.p);
                }
            }
            left_map.entry(s).or_insert(code as u32);
        }

        // Test targets against MITM table
        for _ in 0..manifest.panel2_mitm_targets_per_curve {
            let k_q = 1 + rng_ss.gen_range(curve.order - 1);
            let q_pt = curve.mul(k_q, curve.g);
            let Point::Aff(xq, _) = q_pt else {
                continue;
            };
            mitm_targets_tested += 1;
            let mut hits_this_target = 0usize;

            for rcode in 0..n_half {
                let mut tmp = rcode;
                let mut rs = 0u64;
                for &rx in &pool_xs[half..] {
                    let d = tmp % 3;
                    tmp /= 3;
                    if d == 1 {
                        rs = add_mod(rs, rx, curve.p);
                    } else if d == 2 {
                        rs = sub_mod(rs, rx, curve.p);
                    }
                }
                let need = sub_mod(xq, rs, curve.p);
                if let Some(&lcode) = left_map.get(&need) {
                    // Verify exact ternary x-coordinate sum == xq mod p and check group sum
                    let mut x_check = 0u64;
                    let mut s_comb = 0u64;
                    let mut lt = lcode as usize;
                    for i in 0..half {
                        let d = lt % 3;
                        lt /= 3;
                        if d == 1 {
                            x_check = add_mod(x_check, pool_xs[i], curve.p);
                            s_comb = add_mod(s_comb, pool_cs[i], curve.order);
                        } else if d == 2 {
                            x_check = sub_mod(x_check, pool_xs[i], curve.p);
                            s_comb = sub_mod(s_comb, pool_cs[i], curve.order);
                        }
                    }
                    let mut rt = rcode;
                    for i in half..manifest.panel2_mitm_pool {
                        let d = rt % 3;
                        rt /= 3;
                        if d == 1 {
                            x_check = add_mod(x_check, pool_xs[i], curve.p);
                            s_comb = add_mod(s_comb, pool_cs[i], curve.order);
                        } else if d == 2 {
                            x_check = sub_mod(x_check, pool_xs[i], curve.p);
                            s_comb = sub_mod(s_comb, pool_cs[i], curve.order);
                        }
                    }
                    assert_eq!(x_check, xq);
                    mitm_ternary_x_hits += 1;
                    let neg_kq = (curve.order - k_q) % curve.order;
                    if s_comb == k_q || s_comb == neg_kq {
                        mitm_group_transfers += 1;
                    }
                    hits_this_target += 1;
                    if hits_this_target >= manifest.panel2_mitm_max_hits {
                        break;
                    }
                }
            }
        }

        // LLL Lagarias-Odlyzko / Kannan subset-sum trials
        let m_lll = manifest.panel2_lll_ss_pool;
        for _ in 0..manifest.panel2_lll_ss_trials_per_curve {
            lll_ss_trials += 1;
            let k_q = 1 + rng_ss.gen_range(curve.order - 1);
            let q_pt = curve.mul(k_q, curve.g);
            let Point::Aff(xq, _) = q_pt else {
                continue;
            };
            // Build orthogonal lattice for [x_1, ..., x_m, -x_Q] mod p
            let mut row = pool_xs[..m_lll].to_vec();
            row.push(if xq == 0 { 0 } else { curve.p - xq });
            let mut basis = build_mod_orth_basis(&[row.clone()], curve.p).expect("ss orth");
            let _ = cohen_lll(&mut basis, manifest.lll_delta_num, manifest.lll_delta_den);
            let one = BigInt::one();
            let neg_one = one.neg();
            for v in &basis {
                if v[m_lll] == one || v[m_lll] == neg_one {
                    let sign = if v[m_lll] == one { 1i128 } else { -1i128 };
                    let mut x_check = 0u64;
                    let mut s_comb = 0u64;
                    let mut is_ternary = true;
                    for i in 0..m_lll {
                        let vi_s = if sign == 1 { v[i].clone() } else { v[i].neg() };
                        if vi_s.cmp_abs(&one) == std::cmp::Ordering::Greater {
                            is_ternary = false;
                        }
                        let vr_p = vi_s.rem_u64_euclid(curve.p);
                        x_check = add_mod(x_check, mul_mod(vr_p, pool_xs[i], curve.p), curve.p);
                        let vr_n = vi_s.rem_u64_euclid(curve.order);
                        s_comb = add_mod(
                            s_comb,
                            mul_mod(vr_n, pool_cs[i], curve.order),
                            curve.order,
                        );
                    }
                    assert_eq!(x_check, xq);
                    lll_ss_x_hits += 1;
                    if is_ternary {
                        lll_ss_ternary_hits += 1;
                    }
                    let neg_kq = (curve.order - k_q) % curve.order;
                    if s_comb == k_q || s_comb == neg_kq {
                        lll_ss_group_transfers += 1;
                    }
                }
            }
        }
    }

    let x_arm = x_acc.finalize("L^perp(x)", manifest.panel2_smooth_denom);
    let xy_arm = xy_acc.finalize("L^perp(x,y)", manifest.panel2_smooth_denom);

    Panel2Summary {
        num_curves: curves.len(),
        total_orth_vectors: x_arm.total_vectors + xy_arm.total_vectors,
        total_orth_verified: x_arm.orth_verified + xy_arm.orth_verified,
        total_parity_verified: x_arm.parity_verified + xy_arm.parity_verified,
        x_arm,
        xy_arm,
        by_dim,
        mitm_targets_tested,
        mitm_ternary_x_hits,
        mitm_group_transfers,
        lll_ss_trials,
        lll_ss_x_hits,
        lll_ss_ternary_hits,
        lll_ss_group_transfers,
    }
}

// ============================================================================
// Panel 3: Veronese Riemann-Roch Embeddings & 64/64 Cold Solver Comparison
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolverMetric {
    pub verified: bool,
    pub ec_ops30: u64,
    pub lll_ops: u64,
    pub total_ops30: u64,
    pub wall_ms: f64,
    pub fb_hits: u64,
    pub lll_calls: u64,
}

#[derive(Clone, Debug)]
pub struct TargetBenchRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub order: u64,
    pub rho: SolverMetric,
    pub direct_ic: SolverMetric,
    pub lll_ic: SolverMetric,
}

#[derive(Clone, Debug)]
pub struct Panel3Summary {
    pub num_curves: usize,
    pub rr_deg2_planted_total: u64,
    pub rr_deg2_planted_zero_det: u64,
    pub rr_deg2_random_total: u64,
    pub rr_deg2_random_zero_det: u64,
    pub rr_deg3_planted_total: u64,
    pub rr_deg3_planted_zero_det: u64,
    pub rr_deg3_random_total: u64,
    pub rr_deg3_random_zero_det: u64,
    pub veronese_deg2_arm: LatticeArmStats,
    pub veronese_deg3_arm: LatticeArmStats,
    pub total_targets: usize,
    pub rho_verified: usize,
    pub direct_ic_verified: usize,
    pub lll_ic_verified: usize,
    pub lll_slower_ops_both: usize,
    pub lll_slower_wall_both: usize,
    pub lll_slower_ops_curves: usize,
    pub lll_slower_wall_curves: usize,
    pub ols_rho_ops30: OlsFit,
    pub ols_direct_ic_ops30: OlsFit,
    pub ols_lll_ic_ops30: OlsFit,
    pub bits18_mean_rho_ops30: f64,
    pub bits18_mean_direct_ops30: f64,
    pub bits18_mean_lll_ops30: f64,
    pub bits18_mean_rho_ms: f64,
    pub bits18_mean_direct_ms: f64,
    pub bits18_mean_lll_ms: f64,
    pub target_rows: Vec<TargetBenchRow>,
}

fn veronese2_row(x: u64, y: u64, p: u64) -> Vec<u64> {
    let x2 = mul_mod(x, x, p);
    vec![1, x, y, x2]
}

fn veronese3_row(x: u64, y: u64, p: u64) -> Vec<u64> {
    let x2 = mul_mod(x, x, p);
    let xy = mul_mod(x, y, p);
    let x3 = mul_mod(x2, x, p);
    vec![1, x, y, x2, xy, x3]
}

/// Exact W=16 Teske adding-walk Pollard rho with Brent cycle detection.
pub fn solve_pollard_rho_w16(
    curve: &Curve,
    q: Point,
    k_secret: u64,
    width: usize,
    rng: &mut SplitMix64,
) -> SolverMetric {
    let t0 = Instant::now();
    let mut ops = FieldOps::default();
    let n = curve.order;

    for _restart in 0..64 {
        // Lightweight O(W) addition-chain step table (only W EC additions, no O(W log N) overhead)
        let mut step_pts = Vec::with_capacity(width);
        let mut step_a = Vec::with_capacity(width);
        let mut step_b = Vec::with_capacity(width);
        step_pts.push(curve.g);
        step_a.push(1u64);
        step_b.push(0u64);
        step_pts.push(q);
        step_a.push(0u64);
        step_b.push(1u64);
        for j in 2..width {
            let u = rng.gen_range(j as u64) as usize;
            let v = rng.gen_range(j as u64) as usize;
            let pt = curve.add_counted(step_pts[u], step_pts[v], &mut ops);
            step_pts.push(pt);
            step_a.push(add_mod(step_a[u], step_a[v], n));
            step_b.push(add_mod(step_b[u], step_b[v], n));
        }

        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut FieldOps| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => (x as usize) % width,
            };
            let npt = curve.add_counted(pt, step_pts[idx], ops);
            let na = add_mod(a, step_a[idx], n);
            let nb = add_mod(b, step_b[idx], n);
            (npt, na, nb)
        };

        let mut tort = Point::Inf;
        let (mut ta, mut tb) = (0u64, 0u64);
        for _ in 0..8 {
            let idx = rng.gen_range(width as u64) as usize;
            tort = curve.add_counted(tort, step_pts[idx], &mut ops);
            ta = add_mod(ta, step_a[idx], n);
            tb = add_mod(tb, step_b[idx], n);
        }
        let (mut hare, mut ha, mut hb) = step_fn(tort, ta, tb, &mut ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        while tort != hare {
            if power == lam {
                tort = hare;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let (nh, nha, nhb) = step_fn(hare, ha, hb, &mut ops);
            hare = nh;
            ha = nha;
            hb = nhb;
            lam += 1;
        }

        let db = sub_mod(hb, tb, n);
        if db != 0 {
            let da = sub_mod(ta, ha, n);
            if let Some(inv_db) = inv_mod(db, n) {
                let k_rec = mul_mod(da, inv_db, n);
                if curve.mul(k_rec, curve.g) == q && k_rec == k_secret {
                    let ec30 = ops.ops30();
                    return SolverMetric {
                        verified: true,
                        ec_ops30: ec30,
                        lll_ops: 0,
                        total_ops30: ec30,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        fb_hits: 0,
                        lll_calls: 0,
                    };
                }
            }
        }
    }

    let ec30 = ops.ops30();
    SolverMetric {
        verified: false,
        ec_ops30: ec30,
        lll_ops: 0,
        total_ops30: ec30,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        fb_hits: 0,
        lll_calls: 0,
    }
}

/// Resolve a factor-base collision on shared x-coordinate: `R1 = +- R2`.
fn resolve_x_collision(
    curve: &Curve,
    q: Point,
    a1: u64,
    b1: u64,
    a2: u64,
    b2: u64,
) -> Option<u64> {
    let n = curve.order;
    // Try R1 == R2: (a1 - a2) G == (b2 - b1) Q
    let db_same = sub_mod(b2, b1, n);
    if db_same != 0 {
        if let Some(inv) = inv_mod(db_same, n) {
            let k = mul_mod(sub_mod(a1, a2, n), inv, n);
            if curve.mul(k, curve.g) == q {
                return Some(k);
            }
        }
    }
    // Try R1 == -R2: (a1 + a2) G == -(b1 + b2) Q
    let db_opp = add_mod(b1, b2, n);
    if db_opp != 0 {
        if let Some(inv) = inv_mod(db_opp, n) {
            let neg_a = (n - add_mod(a1, a2, n)) % n;
            let k = mul_mod(neg_a, inv, n);
            if curve.mul(k, curve.g) == q {
                return Some(k);
            }
        }
    }
    None
}

/// Direct small-x factor-base (`x < p / fb_denom`) collision IC without LLL filtering.
pub fn solve_direct_ic(
    curve: &Curve,
    q: Point,
    k_secret: u64,
    fb_denom: u64,
    rng: &mut SplitMix64,
) -> SolverMetric {
    let t0 = Instant::now();
    let mut ops = FieldOps::default();
    let n = curve.order;
    let fb_thresh = (curve.p / fb_denom).max(1);

    let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut fb_hits = 0u64;

    // Lightweight 16-addition step table so each new candidate costs 1 EC addition
    let mut steps: Vec<(Point, u64, u64)> = Vec::with_capacity(16);
    steps.push((curve.g, 1, 0));
    steps.push((q, 0, 1));
    for j in 2..16 {
        let u = rng.gen_range(j as u64) as usize;
        let v = rng.gen_range(j as u64) as usize;
        let spt = curve.add_counted(steps[u].0, steps[v].0, &mut ops);
        steps.push((spt, add_mod(steps[u].1, steps[v].1, n), add_mod(steps[u].2, steps[v].2, n)));
    }

    let mut a = 0u64;
    let mut b = 0u64;
    let mut pt = Point::Inf;
    for _ in 0..8 {
        let idx = (rng.next_u64() as usize) & 15;
        let (spt, sa, sb) = steps[idx];
        pt = curve.add_counted(pt, spt, &mut ops);
        a = add_mod(a, sa, n);
        b = add_mod(b, sb, n);
    }

    loop {
        if let Point::Aff(x, _) = pt {
            if x < fb_thresh {
                fb_hits += 1;
                if let Some(&(a0, b0)) = table.get(&x) {
                    if let Some(k_rec) = resolve_x_collision(curve, q, a, b, a0, b0) {
                        let ec30 = ops.ops30();
                        return SolverMetric {
                            verified: k_rec == k_secret,
                            ec_ops30: ec30,
                            lll_ops: 0,
                            total_ops30: ec30,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            fb_hits,
                            lll_calls: 0,
                        };
                    }
                } else {
                    table.insert(x, (a, b));
                }
            }
        }
        let idx = (rng.next_u64() as usize) & 15;
        let (spt, sa, sb) = steps[idx];
        pt = curve.add_counted(pt, spt, &mut ops);
        a = add_mod(a, sa, n);
        b = add_mod(b, sb, n);
    }
}

/// LLL-filtered small-x factor-base (`x < p / fb_denom`) collision IC:
/// generates every batch of `dim` candidates from exact Cohen LLL reduction of
/// `L^perp(x(P_1), ..., x(P_dim)) mod p`.
#[allow(clippy::too_many_arguments)]
pub fn solve_lll_filtered_ic(
    curve: &Curve,
    q: Point,
    k_secret: u64,
    fb_denom: u64,
    dim: usize,
    delta_num: u64,
    delta_den: u64,
    rng: &mut SplitMix64,
) -> SolverMetric {
    let t0 = Instant::now();
    let mut ops = FieldOps::default();
    let mut lll_ops = 0u64;
    let mut lll_calls = 0u64;
    let mut fb_hits = 0u64;
    let n = curve.order;
    let fb_thresh = (curve.p / fb_denom).max(1);
    let mut table: HashMap<u64, (u64, u64)> = HashMap::new();

    // Lightweight 16-addition step table (matching direct_ic)
    let mut steps: Vec<(Point, u64, u64)> = Vec::with_capacity(16);
    steps.push((curve.g, 1, 0));
    steps.push((q, 0, 1));
    for j in 2..16 {
        let u = rng.gen_range(j as u64) as usize;
        let v = rng.gen_range(j as u64) as usize;
        let spt = curve.add_counted(steps[u].0, steps[v].0, &mut ops);
        steps.push((spt, add_mod(steps[u].1, steps[v].1, n), add_mod(steps[u].2, steps[v].2, n)));
    }

    let mut cur_pts = Vec::with_capacity(dim);
    let mut cur_a = Vec::with_capacity(dim);
    let mut cur_b = Vec::with_capacity(dim);
    for _ in 0..dim {
        let mut a = 0u64;
        let mut b = 0u64;
        let mut pt = Point::Inf;
        for _ in 0..6 {
            let idx = (rng.next_u64() as usize) & 15;
            let (spt, sa, sb) = steps[idx];
            pt = curve.add_counted(pt, spt, &mut ops);
            a = add_mod(a, sa, n);
            b = add_mod(b, sb, n);
        }
        cur_pts.push(pt);
        cur_a.push(a);
        cur_b.push(b);
    }

    loop {
        // Refresh pool points by 1 EC add each
        let mut xs = Vec::with_capacity(dim);
        for i in 0..dim {
            loop {
                let idx = (rng.next_u64() as usize) & 15;
                let (spt, sa, sb) = steps[idx];
                cur_pts[i] = curve.add_counted(cur_pts[i], spt, &mut ops);
                cur_a[i] = add_mod(cur_a[i], sa, n);
                cur_b[i] = add_mod(cur_b[i], sb, n);
                if let Point::Aff(x, _) = cur_pts[i] {
                    if x != 0 && !xs.contains(&x) {
                        xs.push(x);
                        break;
                    }
                }
            }
        }

        let Some(mut basis) = build_mod_orth_basis(&[xs], curve.p) else {
            continue;
        };
        let stats = cohen_lll(&mut basis, delta_num, delta_den);
        lll_ops += stats.ops;
        lll_calls += 1;

        for v in &basis {
            // Compute R_v = sum v_i P_i and exact (a_v, b_v)
            let mut r_pt = Point::Inf;
            let mut av = 0u64;
            let mut bv = 0u64;
            for i in 0..dim {
                let vi_i128 = v[i].to_i128().unwrap_or_else(|| {
                    center_mod(v[i].rem_u64_euclid(n), n) as i128
                });
                if vi_i128 != 0 {
                    let term = curve.mul_signed_counted(vi_i128, cur_pts[i], &mut ops);
                    r_pt = curve.add_counted(r_pt, term, &mut ops);
                    let vr = v[i].rem_u64_euclid(n);
                    av = add_mod(av, mul_mod(vr, cur_a[i], n), n);
                    bv = add_mod(bv, mul_mod(vr, cur_b[i], n), n);
                }
            }
            if let Point::Aff(rx, _) = r_pt {
                if rx < fb_thresh {
                    fb_hits += 1;
                    if let Some(&(a0, b0)) = table.get(&rx) {
                        if let Some(k_rec) = resolve_x_collision(curve, q, av, bv, a0, b0) {
                            let ec30 = ops.ops30();
                            return SolverMetric {
                                verified: k_rec == k_secret,
                                ec_ops30: ec30,
                                lll_ops,
                                total_ops30: ec30 + lll_ops,
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                fb_hits,
                                lll_calls,
                            };
                        }
                    } else {
                        table.insert(rx, (av, bv));
                    }
                }
            }
        }
    }
}

pub fn run_panel3(manifest: &SeedsManifest) -> Panel3Summary {
    let mut rng_c = SplitMix64::new(manifest.stream_panel3_curve_gen);
    let curves: Vec<Curve> = manifest
        .panel3_curve_bits
        .iter()
        .map(|&b| sample_prime_order_curve(&mut rng_c, b))
        .collect();

    // Sub-panel 3A: Planted vs random Veronese Riemann-Roch determinants L(4O) and L(6O)
    let mut rng_rr = SplitMix64::new(manifest.stream_panel3_veronese_rr);
    let mut d2_pl_tot = 0u64;
    let mut d2_pl_zero = 0u64;
    let mut d2_rd_tot = 0u64;
    let mut d2_rd_zero = 0u64;
    let mut d3_pl_tot = 0u64;
    let mut d3_pl_zero = 0u64;
    let mut d3_rd_tot = 0u64;
    let mut d3_rd_zero = 0u64;

    let sample_tuple = |curve: &Curve, k: usize, zero_sum: bool, rng: &mut SplitMix64| -> Vec<Point> {
        loop {
            let mut scalars = Vec::with_capacity(k);
            let mut sum = 0u64;
            for _ in 0..(k - 1) {
                let s = 1 + rng.gen_range(curve.order - 1);
                scalars.push(s);
                sum = add_mod(sum, s, curve.order);
            }
            let last = if zero_sum {
                (curve.order - sum) % curve.order
            } else {
                let s = 1 + rng.gen_range(curve.order - 1);
                if add_mod(sum, s, curve.order) == 0 {
                    continue;
                }
                s
            };
            if last == 0 {
                continue;
            }
            scalars.push(last);
            // Require k distinct points (no two equal or opposite-x collision ambiguity for clean L(kO))
            let mut pts = Vec::with_capacity(k);
            let mut xs = Vec::with_capacity(k);
            let mut ok = true;
            for &s in &scalars {
                let pt = curve.mul(s, curve.g);
                if let Point::Aff(x, _) = pt {
                    if xs.contains(&x) {
                        ok = false;
                        break;
                    }
                    xs.push(x);
                    pts.push(pt);
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                return pts;
            }
        }
    };

    for curve in &curves {
        for _ in 0..manifest.panel3_planted_per_curve {
            let pts4 = sample_tuple(curve, 4, true, &mut rng_rr);
            let m4: Vec<Vec<u64>> = pts4
                .iter()
                .map(|&pt| {
                    let Point::Aff(x, y) = pt else { unreachable!() };
                    veronese2_row(x, y, curve.p)
                })
                .collect();
            d2_pl_tot += 1;
            if det_mod_p(&m4, curve.p) == 0 {
                d2_pl_zero += 1;
            }

            let pts6 = sample_tuple(curve, 6, true, &mut rng_rr);
            let m6: Vec<Vec<u64>> = pts6
                .iter()
                .map(|&pt| {
                    let Point::Aff(x, y) = pt else { unreachable!() };
                    veronese3_row(x, y, curve.p)
                })
                .collect();
            d3_pl_tot += 1;
            if det_mod_p(&m6, curve.p) == 0 {
                d3_pl_zero += 1;
            }
        }

        for _ in 0..manifest.panel3_random_per_curve {
            let pts4 = sample_tuple(curve, 4, false, &mut rng_rr);
            let m4: Vec<Vec<u64>> = pts4
                .iter()
                .map(|&pt| {
                    let Point::Aff(x, y) = pt else { unreachable!() };
                    veronese2_row(x, y, curve.p)
                })
                .collect();
            d2_rd_tot += 1;
            if det_mod_p(&m4, curve.p) == 0 {
                d2_rd_zero += 1;
            }

            let pts6 = sample_tuple(curve, 6, false, &mut rng_rr);
            let m6: Vec<Vec<u64>> = pts6
                .iter()
                .map(|&pt| {
                    let Point::Aff(x, y) = pt else { unreachable!() };
                    veronese3_row(x, y, curve.p)
                })
                .collect();
            d3_rd_tot += 1;
            if det_mod_p(&m6, curve.p) == 0 {
                d3_rd_zero += 1;
            }
        }
    }

    // Sub-panel 3B: Veronese orthogonal-lattice LLL on random m-tuples
    let mut rng_vlll = SplitMix64::new(manifest.stream_panel3_veronese_lll);
    let mut v2_acc = ArmAccumulator::new(16);
    let mut v3_acc = ArmAccumulator::new(16);

    for curve in &curves {
        let smooth_thresh = (curve.p / manifest.panel3_smooth_denom).max(1);
        for _ in 0..manifest.panel3_orth_trials_per_curve {
            // Degree-2 Veronese L(4O): 4 rows x m_deg2 cols
            let m2 = manifest.panel3_m_deg2;
            let (pts2, sc2, rows2) = loop {
                let mut pts = Vec::with_capacity(m2);
                let mut sc = Vec::with_capacity(m2);
                let mut xs = Vec::with_capacity(m2);
                let mut rows = vec![vec![0u64; m2]; 4];
                while pts.len() < m2 {
                    let c = 1 + rng_vlll.gen_range(curve.order - 1);
                    let pt = curve.mul(c, curve.g);
                    if let Point::Aff(x, y) = pt {
                        if !xs.contains(&x) && x != 0 {
                            let col = pts.len();
                            let vr = veronese2_row(x, y, curve.p);
                            for r in 0..4 {
                                rows[r][col] = vr[r];
                            }
                            xs.push(x);
                            pts.push(pt);
                            sc.push(c);
                        }
                    }
                }
                if rank_mod_p(&rows, curve.p) == 4 {
                    break (pts, sc, rows);
                }
            };
            let mut b2 = build_mod_orth_basis(&rows2, curve.p).expect("veronese2 orth");
            let _ = cohen_lll(&mut b2, manifest.lll_delta_num, manifest.lll_delta_den);
            let scale2 = (curve.p as f64).powf(4.0 / (m2 as f64));
            for v in &b2 {
                v2_acc.total += 1;
                if is_orth_mod(v, &rows2, curve.p) {
                    v2_acc.orth_ok += 1;
                }
                v2_acc.norm_ratio_sum += vec_l2_norm(v) / scale2;
                let (rpt, sv, pok) = eval_comb_and_scalar(curve, v, &pts2, &sc2);
                if pok {
                    v2_acc.parity_ok += 1;
                }
                match rpt {
                    Point::Inf => v2_acc.zero_orth += 1,
                    Point::Aff(rx, _) => {
                        if rx < smooth_thresh {
                            v2_acc.smooth_orth += 1;
                        }
                    }
                }
                let u = (sv as f64) / (curve.order as f64);
                let bi = ((u * 16.0) as usize).min(15);
                v2_acc.bins[bi] += 1;
                v2_acc.u_samples.push(u);

                let vr = make_norm_identical_random(v, &mut rng_vlll);
                let (rr, _, _) = eval_comb_and_scalar(curve, &vr, &pts2, &sc2);
                match rr {
                    Point::Inf => v2_acc.zero_rand += 1,
                    Point::Aff(rx, _) => {
                        if rx < smooth_thresh {
                            v2_acc.smooth_rand += 1;
                        }
                    }
                }
            }

            // Degree-3 Veronese L(6O): 6 rows x m_deg3 cols
            let m3 = manifest.panel3_m_deg3;
            let (pts3, sc3, rows3) = loop {
                let mut pts = Vec::with_capacity(m3);
                let mut sc = Vec::with_capacity(m3);
                let mut xs = Vec::with_capacity(m3);
                let mut rows = vec![vec![0u64; m3]; 6];
                while pts.len() < m3 {
                    let c = 1 + rng_vlll.gen_range(curve.order - 1);
                    let pt = curve.mul(c, curve.g);
                    if let Point::Aff(x, y) = pt {
                        if !xs.contains(&x) && x != 0 {
                            let col = pts.len();
                            let vr = veronese3_row(x, y, curve.p);
                            for r in 0..6 {
                                rows[r][col] = vr[r];
                            }
                            xs.push(x);
                            pts.push(pt);
                            sc.push(c);
                        }
                    }
                }
                if rank_mod_p(&rows, curve.p) == 6 {
                    break (pts, sc, rows);
                }
            };
            let mut b3 = build_mod_orth_basis(&rows3, curve.p).expect("veronese3 orth");
            let _ = cohen_lll(&mut b3, manifest.lll_delta_num, manifest.lll_delta_den);
            let scale3 = (curve.p as f64).powf(6.0 / (m3 as f64));
            for v in &b3 {
                v3_acc.total += 1;
                if is_orth_mod(v, &rows3, curve.p) {
                    v3_acc.orth_ok += 1;
                }
                v3_acc.norm_ratio_sum += vec_l2_norm(v) / scale3;
                let (rpt, sv, pok) = eval_comb_and_scalar(curve, v, &pts3, &sc3);
                if pok {
                    v3_acc.parity_ok += 1;
                }
                match rpt {
                    Point::Inf => v3_acc.zero_orth += 1,
                    Point::Aff(rx, _) => {
                        if rx < smooth_thresh {
                            v3_acc.smooth_orth += 1;
                        }
                    }
                }
                let u = (sv as f64) / (curve.order as f64);
                let bi = ((u * 16.0) as usize).min(15);
                v3_acc.bins[bi] += 1;
                v3_acc.u_samples.push(u);

                let vr = make_norm_identical_random(v, &mut rng_vlll);
                let (rr, _, _) = eval_comb_and_scalar(curve, &vr, &pts3, &sc3);
                match rr {
                    Point::Inf => v3_acc.zero_rand += 1,
                    Point::Aff(rx, _) => {
                        if rx < smooth_thresh {
                            v3_acc.smooth_rand += 1;
                        }
                    }
                }
            }
        }
    }

    // Sub-panel 3C: 64/64 matched cold ECDLP solves (W=16 Pollard rho vs Direct IC vs LLL-filtered IC)
    let mut rng_tgt = SplitMix64::new(manifest.stream_panel3_solver_targets);
    let mut rng_wlk = SplitMix64::new(manifest.stream_panel3_solver_walks);
    let mut target_rows = Vec::with_capacity(curves.len() * manifest.panel3_targets_per_curve);

    for (ci, curve) in curves.iter().enumerate() {
        for _ in 0..manifest.panel3_targets_per_curve {
            let k_secret = 2 + rng_tgt.gen_range(curve.order - 3);
            let q = curve.mul(k_secret, curve.g);
            let rho = solve_pollard_rho_w16(
                curve,
                q,
                k_secret,
                manifest.panel3_rho_width,
                &mut rng_wlk,
            );
            let direct_ic = solve_direct_ic(
                curve,
                q,
                k_secret,
                manifest.panel3_ic_fb_denom,
                &mut rng_wlk,
            );
            let lll_ic = solve_lll_filtered_ic(
                curve,
                q,
                k_secret,
                manifest.panel3_ic_fb_denom,
                manifest.panel3_lll_ic_dim,
                manifest.lll_delta_num,
                manifest.lll_delta_den,
                &mut rng_wlk,
            );
            target_rows.push(TargetBenchRow {
                curve_idx: ci,
                bits: curve.bits,
                order: curve.order,
                rho,
                direct_ic,
                lll_ic,
            });
        }
    }

    let log_n: Vec<f64> = target_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let log_rho: Vec<f64> = target_rows
        .iter()
        .map(|r| (r.rho.total_ops30 as f64).log2())
        .collect();
    let log_dir: Vec<f64> = target_rows
        .iter()
        .map(|r| (r.direct_ic.total_ops30 as f64).log2())
        .collect();
    let log_lll: Vec<f64> = target_rows
        .iter()
        .map(|r| (r.lll_ic.total_ops30 as f64).log2())
        .collect();

    let b18: Vec<&TargetBenchRow> = target_rows.iter().filter(|r| r.bits == 18).collect();
    let b18_cnt = b18.len() as f64;

    let mut lll_slower_ops_curves = 0usize;
    let mut lll_slower_wall_curves = 0usize;
    for ci in 0..curves.len() {
        let cr: Vec<&TargetBenchRow> = target_rows.iter().filter(|r| r.curve_idx == ci).collect();
        let rho_ops: f64 = cr.iter().map(|r| r.rho.total_ops30 as f64).sum();
        let dir_ops: f64 = cr.iter().map(|r| r.direct_ic.total_ops30 as f64).sum();
        let lll_ops: f64 = cr.iter().map(|r| r.lll_ic.total_ops30 as f64).sum();
        let rho_ms: f64 = cr.iter().map(|r| r.rho.wall_ms).sum();
        let dir_ms: f64 = cr.iter().map(|r| r.direct_ic.wall_ms).sum();
        let lll_ms: f64 = cr.iter().map(|r| r.lll_ic.wall_ms).sum();
        if lll_ops > rho_ops && lll_ops > dir_ops {
            lll_slower_ops_curves += 1;
        }
        if lll_ms > rho_ms && lll_ms > dir_ms {
            lll_slower_wall_curves += 1;
        }
    }

    Panel3Summary {
        num_curves: curves.len(),
        rr_deg2_planted_total: d2_pl_tot,
        rr_deg2_planted_zero_det: d2_pl_zero,
        rr_deg2_random_total: d2_rd_tot,
        rr_deg2_random_zero_det: d2_rd_zero,
        rr_deg3_planted_total: d3_pl_tot,
        rr_deg3_planted_zero_det: d3_pl_zero,
        rr_deg3_random_total: d3_rd_tot,
        rr_deg3_random_zero_det: d3_rd_zero,
        veronese_deg2_arm: v2_acc.finalize("L^perp(Phi_2)", manifest.panel3_smooth_denom),
        veronese_deg3_arm: v3_acc.finalize("L^perp(Phi_3)", manifest.panel3_smooth_denom),
        total_targets: target_rows.len(),
        rho_verified: target_rows.iter().filter(|r| r.rho.verified).count(),
        direct_ic_verified: target_rows.iter().filter(|r| r.direct_ic.verified).count(),
        lll_ic_verified: target_rows.iter().filter(|r| r.lll_ic.verified).count(),
        lll_slower_ops_both: target_rows
            .iter()
            .filter(|r| {
                r.lll_ic.total_ops30 > r.direct_ic.total_ops30
                    && r.lll_ic.total_ops30 > r.rho.total_ops30
            })
            .count(),
        lll_slower_wall_both: target_rows
            .iter()
            .filter(|r| {
                r.lll_ic.wall_ms > r.direct_ic.wall_ms && r.lll_ic.wall_ms > r.rho.wall_ms
            })
            .count(),
        lll_slower_ops_curves,
        lll_slower_wall_curves,
        ols_rho_ops30: ols_fit(&log_n, &log_rho),
        ols_direct_ic_ops30: ols_fit(&log_n, &log_dir),
        ols_lll_ic_ops30: ols_fit(&log_n, &log_lll),
        bits18_mean_rho_ops30: b18.iter().map(|r| r.rho.total_ops30 as f64).sum::<f64>() / b18_cnt,
        bits18_mean_direct_ops30: b18
            .iter()
            .map(|r| r.direct_ic.total_ops30 as f64)
            .sum::<f64>()
            / b18_cnt,
        bits18_mean_lll_ops30: b18
            .iter()
            .map(|r| r.lll_ic.total_ops30 as f64)
            .sum::<f64>()
            / b18_cnt,
        bits18_mean_rho_ms: b18.iter().map(|r| r.rho.wall_ms).sum::<f64>() / b18_cnt,
        bits18_mean_direct_ms: b18.iter().map(|r| r.direct_ic.wall_ms).sum::<f64>() / b18_cnt,
        bits18_mean_lll_ms: b18.iter().map(|r| r.lll_ic.wall_ms).sum::<f64>() / b18_cnt,
        target_rows,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lll::verify_lll_reduced;

    #[test]
    fn test_bigint_arithmetic_and_div() {
        let mut ops = 0u64;
        let a = BigInt::from_i128(123_456_789_012_345_678_901_234_567_890_i128);
        let b = BigInt::from_i128(-98_765_432_109_876_543_210_i128);
        let prod = a.mul_ops(&b, &mut ops);
        let (q, r) = prod.div_rem_ops(&b, &mut ops);
        assert_eq!(q, a);
        assert!(r.is_zero());
        let sum = a.add_ops(&b, &mut ops);
        assert_eq!(sum.sub_ops(&b, &mut ops), a);
        assert_eq!(
            BigInt::round_div_ops(&BigInt::from_i64(7), &BigInt::from_i64(4), &mut ops),
            BigInt::from_i64(2)
        );
        assert_eq!(
            BigInt::round_div_ops(&BigInt::from_i64(-7), &BigInt::from_i64(4), &mut ops),
            BigInt::from_i64(-2)
        );
    }

    #[test]
    fn test_cohen_lll_exact_invariants() {
        let mut rng = SplitMix64::new(42);
        let p = sample_prime_bits(&mut rng, 30);
        let a: Vec<u64> = (0..10).map(|_| 1 + rng.gen_range(p - 1)).collect();
        let mut basis = build_mod_orth_basis(std::slice::from_ref(&a), p).unwrap();
        let stats = cohen_lll(&mut basis, 99, 100);
        assert!(stats.ops > 0);
        assert!(verify_lll_reduced(&basis, 99, 100));
        for v in &basis {
            assert!(is_orth_mod(v, std::slice::from_ref(&a), p));
        }
    }

    #[test]
    fn test_nguyen_stern_hssp_blind_recovery() {
        let mut rng = SplitMix64::new(1001);
        for &(n, m, b) in &[(2, 10, 28), (3, 12, 32), (4, 16, 36)] {
            let res = run_single_hssp_blind(&mut rng, n, m, b, 99, 100);
            assert!(res.stage1_exact_z_orth, "Stage 1 failed for n={n}, m={m}");
            assert!(res.stage2_exact_recovery, "Stage 2 failed for n={n}, m={m}");
            assert!(res.spectral_gap_ratio > 5.0);
        }
    }

    #[test]
    fn test_kannan_hnp_blind_recovery() {
        let mut rng = SplitMix64::new(2002);
        for &(bits, msbs) in &[(24, 8), (28, 10), (32, 8)] {
            let res = run_single_kannan_hnp(&mut rng, bits, msbs, 10, 99, 100);
            assert!(res.recovered, "HNP failed for bits={bits}, msbs={msbs}");
        }
    }

    #[test]
    fn test_veronese_rr_planted_vs_random() {
        let mut rng = SplitMix64::new(3003);
        let curve = sample_prime_order_curve(&mut rng, 16);
        // 4-point zero-sum => det(1, x, y, x^2) == 0
        let s1 = 10u64;
        let s2 = 25u64;
        let s3 = 77u64;
        let s4 = (curve.order - ((s1 + s2 + s3) % curve.order)) % curve.order;
        let mat4: Vec<Vec<u64>> = [s1, s2, s3, s4]
            .iter()
            .map(|&s| {
                let Point::Aff(x, y) = curve.mul(s, curve.g) else {
                    panic!("inf")
                };
                veronese2_row(x, y, curve.p)
            })
            .collect();
        assert_eq!(det_mod_p(&mat4, curve.p), 0);

        // 6-point zero-sum => det(1, x, y, x^2, xy, x^3) == 0
        let sc6 = [3u64, 11, 29, 47, 83];
        let sum5: u64 = sc6.iter().sum::<u64>() % curve.order;
        let s6 = (curve.order - sum5) % curve.order;
        let mat6: Vec<Vec<u64>> = [3u64, 11, 29, 47, 83, s6]
            .iter()
            .map(|&s| {
                let Point::Aff(x, y) = curve.mul(s, curve.g) else {
                    panic!("inf")
                };
                veronese3_row(x, y, curve.p)
            })
            .collect();
        assert_eq!(det_mod_p(&mat6, curve.p), 0);
    }

    #[test]
    fn test_ec_solvers_all_verify() {
        let mut rng = SplitMix64::new(4004);
        let curve = sample_prime_order_curve(&mut rng, 12);
        let k = 123 % (curve.order - 2) + 2;
        let q = curve.mul(k, curve.g);
        let r = solve_pollard_rho_w16(&curve, q, k, 16, &mut rng);
        let d = solve_direct_ic(&curve, q, k, 4, &mut rng);
        let l = solve_lll_filtered_ic(&curve, q, k, 4, 8, 99, 100, &mut rng);
        assert!(r.verified);
        assert!(d.verified);
        assert!(l.verified);
        assert!(l.total_ops30 > d.total_ops30);
    }
}
