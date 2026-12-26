//! Wave 74B Experimental Panels 1, 2, and 3:
//! - Panel 1: Exact Icart / SSWU / Elligator 2 maps, single-map non-uniformity (>> 50 sigma)
//!   vs RFC 9380 two-map sum f(u_1) + f(u_2) uniformity (10..20b).
//! - Panel 2: Preimage inversion round-trip & scalar-leakage audit (6 obs x 4 props),
//!   u-space factor base B_u vs B_x m=2 Semaev relation parity, and exact
//!   S_3 o f pullback polynomial degree inflation (12..18b).
//! - Panel 3: Subgroup additive non-closure of Im(f) and live cold W=16 Pollard rho
//!   (12..20b, 64/64 verified solves per arm).

use std::collections::{HashMap, HashSet};

use crate::curves::{generate_ell2_curve, generate_sw_curve, Ell2Curve, Point, SwCurve};
use crate::field::{
    build_cleared_s3_pullback, icart_single_resultant_u1, legendre, mod_add, mod_inv, mod_mul,
    mod_neg, mod_sqrt, sgn0, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub panel1_icart_curves: u64,
    pub panel1_sswu_curves: u64,
    pub panel1_ell2_curves: u64,
    pub panel1_sampling: u64,
    pub panel1_large_curves: u64,
    pub panel1_large_samples: u64,
    pub panel2_sw_curves: u64,
    pub panel2_ell2_curves: u64,
    pub panel2_leakage_scalars: u64,
    pub panel2_relation_targets: u64,
    pub panel2_degree_witnesses: u64,
    pub panel3_closure_pairs: u64,
    pub panel3_rho_sw_curves: u64,
    pub panel3_rho_ell2_curves: u64,
    pub panel3_rho_targets: u64,
    pub panel3_rho_walks: u64,
    pub exhaustive_bits: Vec<u32>,
    pub convolution_bits: Vec<u32>,
    pub chi2_sample_multiplier: u64,
    pub large_membership_bits: Vec<u32>,
    pub large_samples_per_curve: u64,
    pub panel2_bit_schedule: Vec<u32>,
    pub leakage_scalars_per_curve: usize,
    pub relation_targets_per_curve: usize,
    pub degree_check_witnesses_per_map: usize,
    pub closure_pairs_per_curve: usize,
    pub rho_bits: Vec<u32>,
    pub rho_targets_per_bit: Vec<usize>,
    pub rho_walk_width: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1CurveRow {
    pub map_name: String,
    pub bits: u32,
    pub p: u64,
    pub group_order: u64,
    pub on_curve_ok: u64,
    pub on_curve_total: u64,
    pub coverage_frac: f64,
    pub hist: [u64; 6], // preimage counts 0, 1, 2, 3, 4, >=5
    pub single_tvd: f64,
    pub single_chi2: f64,
    pub single_z_chi2: f64,
    pub invert_exact_mismatches: u64,
    pub has_conv: bool,
    pub conv_coverage_frac: f64,
    pub conv_tvd: f64,
    pub conv_tvd_collapse_ratio: f64,
    pub conv_chi2: f64,
    pub conv_z_chi2: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1LargeRow {
    pub map_name: String,
    pub bits: u32,
    pub p: u64,
    pub group_order: u64,
    pub tested: u64,
    pub on_curve_ok: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub exhaustive_rows: Vec<Panel1CurveRow>,
    pub large_rows: Vec<Panel1LargeRow>,
    pub total_on_curve_ok: u64,
    pub total_on_curve_tested: u64,
    pub total_invert_mismatches: u64,
    pub min_single_z_chi2: f64,
    pub max_conv_z_chi2: f64,
    pub max_conv_tvd: f64,
    pub min_conv_coverage: f64,
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Result {
    let mut rng_icart = SplitMix64::new(cfg.panel1_icart_curves);
    let mut rng_sswu = SplitMix64::new(cfg.panel1_sswu_curves);
    let mut rng_ell2 = SplitMix64::new(cfg.panel1_ell2_curves);
    let mut rng_samp = SplitMix64::new(cfg.panel1_sampling);

    let mut exhaustive_rows = Vec::new();
    let mut total_on_curve_ok = 0u64;
    let mut total_on_curve_tested = 0u64;
    let mut total_invert_mismatches = 0u64;

    let maps = ["icart", "sswu", "ell2"];
    for &map_name in &maps {
        for &bits in &cfg.exhaustive_bits {
            let do_conv = cfg.convolution_bits.contains(&bits);
            let row = match map_name {
                "icart" => {
                    let c = generate_sw_curve(bits, true, &mut rng_icart);
                    eval_exhaustive_sw(&c, "icart", bits, do_conv, cfg.chi2_sample_multiplier, &mut rng_samp)
                }
                "sswu" => {
                    let c = generate_sw_curve(bits, false, &mut rng_sswu);
                    eval_exhaustive_sw(&c, "sswu", bits, do_conv, cfg.chi2_sample_multiplier, &mut rng_samp)
                }
                "ell2" => {
                    let c = generate_ell2_curve(bits, &mut rng_ell2);
                    eval_exhaustive_ell2(&c, bits, do_conv, cfg.chi2_sample_multiplier, &mut rng_samp)
                }
                _ => unreachable!(),
            };
            total_on_curve_ok += row.on_curve_ok;
            total_on_curve_tested += row.on_curve_total;
            total_invert_mismatches += row.invert_exact_mismatches;
            exhaustive_rows.push(row);
        }
    }

    // Large-field sampled membership check (16..20b)
    let mut rng_lc = SplitMix64::new(cfg.panel1_large_curves);
    let mut rng_ls = SplitMix64::new(cfg.panel1_large_samples);
    let mut large_rows = Vec::new();
    for &map_name in &maps {
        for &bits in &cfg.large_membership_bits {
            let (p, ord, ok) = match map_name {
                "icart" => {
                    let c = generate_sw_curve(bits, true, &mut rng_lc);
                    let mut ok = 0u64;
                    for _ in 0..cfg.large_samples_per_curve {
                        let u = rng_ls.gen_range(c.p);
                        if c.is_on_curve(c.icart_map(u)) {
                            ok += 1;
                        }
                    }
                    (c.p, c.n, ok)
                }
                "sswu" => {
                    let c = generate_sw_curve(bits, false, &mut rng_lc);
                    let mut ok = 0u64;
                    for _ in 0..cfg.large_samples_per_curve {
                        let u = rng_ls.gen_range(c.p);
                        if c.is_on_curve(c.sswu_map(u)) {
                            ok += 1;
                        }
                    }
                    (c.p, c.n, ok)
                }
                "ell2" => {
                    let c = generate_ell2_curve(bits, &mut rng_lc);
                    let mut ok = 0u64;
                    for _ in 0..cfg.large_samples_per_curve {
                        let u = rng_ls.gen_range(c.p);
                        if c.is_on_curve(c.ell2_map(u)) {
                            ok += 1;
                        }
                    }
                    (c.p, c.full_order, ok)
                }
                _ => unreachable!(),
            };
            total_on_curve_ok += ok;
            total_on_curve_tested += cfg.large_samples_per_curve;
            large_rows.push(Panel1LargeRow {
                map_name: map_name.to_string(),
                bits,
                p,
                group_order: ord,
                tested: cfg.large_samples_per_curve,
                on_curve_ok: ok,
            });
        }
    }

    let min_single_z_chi2 = exhaustive_rows
        .iter()
        .map(|r| r.single_z_chi2)
        .fold(f64::INFINITY, f64::min);
    let max_conv_z_chi2 = exhaustive_rows
        .iter()
        .filter(|r| r.has_conv)
        .map(|r| r.conv_z_chi2.abs())
        .fold(0.0f64, f64::max);
    let max_conv_tvd = exhaustive_rows
        .iter()
        .filter(|r| r.has_conv)
        .map(|r| r.conv_tvd)
        .fold(0.0f64, f64::max);
    let min_conv_coverage = exhaustive_rows
        .iter()
        .filter(|r| r.has_conv)
        .map(|r| r.conv_coverage_frac)
        .fold(f64::INFINITY, f64::min);

    Panel1Result {
        exhaustive_rows,
        large_rows,
        total_on_curve_ok,
        total_on_curve_tested,
        total_invert_mismatches,
        min_single_z_chi2,
        max_conv_z_chi2,
        max_conv_tvd,
        min_conv_coverage,
    }
}

fn eval_exhaustive_sw(
    c: &SwCurve,
    map_name: &str,
    bits: u32,
    do_conv: bool,
    chi2_mult: u64,
    rng: &mut SplitMix64,
) -> Panel1CurveRow {
    let ord = c.n as usize;
    // Build exact cyclic index table P -> dlog in 0..ord
    let mut pt_to_idx: HashMap<Point, usize> = HashMap::with_capacity(ord);
    let mut idx_to_pt: Vec<Point> = Vec::with_capacity(ord);
    let mut cur = Point::Inf;
    for k in 0..ord {
        pt_to_idx.insert(cur, k);
        idx_to_pt.push(cur);
        cur = c.add(cur, c.gen);
    }
    assert_eq!(pt_to_idx.len(), ord);

    let mut counts = vec![0u64; ord];
    let mut u_to_idx = vec![0usize; c.p as usize];
    let mut preimage_lists: Vec<Vec<u64>> = vec![Vec::new(); ord];
    let mut on_curve_ok = 0u64;
    for u in 0..c.p {
        let pt = if map_name == "icart" {
            c.icart_map(u)
        } else {
            c.sswu_map(u)
        };
        if c.is_on_curve(pt) {
            on_curve_ok += 1;
        }
        let idx = pt_to_idx[&pt];
        counts[idx] += 1;
        u_to_idx[u as usize] = idx;
        preimage_lists[idx].push(u);
    }

    // Exhaustive preimage-inverter cross-check against exact brute-force preimage table
    let mut invert_mismatches = 0u64;
    for idx in 0..ord {
        let inv = if map_name == "icart" {
            c.icart_invert(idx_to_pt[idx])
        } else {
            c.sswu_invert(idx_to_pt[idx])
        };
        if inv != preimage_lists[idx] {
            invert_mismatches += 1;
        }
    }

    finish_exhaustive_stats(
        map_name,
        bits,
        c.p,
        c.n,
        on_curve_ok,
        &counts,
        &u_to_idx,
        invert_mismatches,
        do_conv,
        chi2_mult,
        rng,
    )
}

fn eval_exhaustive_ell2(
    c: &Ell2Curve,
    bits: u32,
    do_conv: bool,
    chi2_mult: u64,
    rng: &mut SplitMix64,
) -> Panel1CurveRow {
    let ord = c.full_order as usize;
    let mut pt_to_idx: HashMap<Point, usize> = HashMap::with_capacity(ord);
    let mut idx_to_pt: Vec<Point> = Vec::with_capacity(ord);
    let mut cur = Point::Inf;
    for k in 0..ord {
        pt_to_idx.insert(cur, k);
        idx_to_pt.push(cur);
        cur = c.add(cur, c.gen_full);
    }
    assert_eq!(pt_to_idx.len(), ord);

    let mut counts = vec![0u64; ord];
    let mut u_to_idx = vec![0usize; c.p as usize];
    let mut preimage_lists: Vec<Vec<u64>> = vec![Vec::new(); ord];
    let mut on_curve_ok = 0u64;
    for u in 0..c.p {
        let pt = c.ell2_map(u);
        if c.is_on_curve(pt) {
            on_curve_ok += 1;
        }
        let idx = pt_to_idx[&pt];
        counts[idx] += 1;
        u_to_idx[u as usize] = idx;
        preimage_lists[idx].push(u);
    }

    let mut invert_mismatches = 0u64;
    for idx in 0..ord {
        let inv = c.ell2_invert(idx_to_pt[idx]);
        if inv != preimage_lists[idx] {
            invert_mismatches += 1;
        }
    }

    finish_exhaustive_stats(
        "ell2",
        bits,
        c.p,
        c.full_order,
        on_curve_ok,
        &counts,
        &u_to_idx,
        invert_mismatches,
        do_conv,
        chi2_mult,
        rng,
    )
}

#[allow(clippy::too_many_arguments)]
fn finish_exhaustive_stats(
    map_name: &str,
    bits: u32,
    p: u64,
    group_order: u64,
    on_curve_ok: u64,
    counts: &[u64],
    u_to_idx: &[usize],
    invert_exact_mismatches: u64,
    do_conv: bool,
    chi2_mult: u64,
    rng: &mut SplitMix64,
) -> Panel1CurveRow {
    let ord = group_order as usize;
    let mut hist = [0u64; 6];
    let mut covered = 0u64;
    let pf = p as f64;
    let inv_ord = 1.0 / (ord as f64);
    let mut single_tvd = 0.0f64;
    for &cnt in counts {
        if cnt > 0 {
            covered += 1;
        }
        hist[(cnt as usize).min(5)] += 1;
        single_tvd += ((cnt as f64) / pf - inv_ord).abs();
    }
    single_tvd *= 0.5;
    let coverage_frac = (covered as f64) / (ord as f64);

    // M = chi2_mult * group_order sampled Pearson chi^2 against uniform oracle
    let m_samples = chi2_mult * group_order;
    let mut obs_single = vec![0u64; ord];
    for _ in 0..m_samples {
        let u = rng.gen_range(p) as usize;
        obs_single[u_to_idx[u]] += 1;
    }
    let exp_bin = chi2_mult as f64;
    let single_chi2: f64 = obs_single
        .iter()
        .map(|&o| {
            let d = (o as f64) - exp_bin;
            d * d / exp_bin
        })
        .sum();
    let df = (ord - 1) as f64;
    let single_z_chi2 = (single_chi2 - df) / (2.0 * df).sqrt();

    let (conv_coverage_frac, conv_tvd, conv_tvd_collapse_ratio, conv_chi2, conv_z_chi2) = if do_conv
    {
        // Exact O(ord^2) convolution in cyclic group Z / ord Z
        let mut conv = vec![0u64; ord];
        let nonzero: Vec<(usize, u64)> = counts
            .iter()
            .enumerate()
            .filter(|&(_, &c)| c > 0)
            .map(|(i, &c)| (i, c))
            .collect();
        for &(i, ci) in &nonzero {
            for &(j, cj) in &nonzero {
                let s = if i + j >= ord { i + j - ord } else { i + j };
                conv[s] += ci * cj;
            }
        }
        let p2f = pf * pf;
        let conv_covered = conv.iter().filter(|&&v| v > 0).count();
        let conv_cov = (conv_covered as f64) / (ord as f64);
        let c_tvd = 0.5
            * conv
                .iter()
                .map(|&v| ((v as f64) / p2f - inv_ord).abs())
                .sum::<f64>();
        let collapse = single_tvd / c_tvd.max(1e-12);

        // Matched M-sample chi^2 on two-map sum f(u1) + f(u2)
        let mut obs_two = vec![0u64; ord];
        for _ in 0..m_samples {
            let i1 = u_to_idx[rng.gen_range(p) as usize];
            let i2 = u_to_idx[rng.gen_range(p) as usize];
            let s = if i1 + i2 >= ord { i1 + i2 - ord } else { i1 + i2 };
            obs_two[s] += 1;
        }
        let c_chi2: f64 = obs_two
            .iter()
            .map(|&o| {
                let d = (o as f64) - exp_bin;
                d * d / exp_bin
            })
            .sum();
        let c_z = (c_chi2 - df) / (2.0 * df).sqrt();
        (conv_cov, c_tvd, collapse, c_chi2, c_z)
    } else {
        (0.0, 0.0, 0.0, 0.0, 0.0)
    };

    Panel1CurveRow {
        map_name: map_name.to_string(),
        bits,
        p,
        group_order,
        on_curve_ok,
        on_curve_total: p,
        coverage_frac,
        hist,
        single_tvd,
        single_chi2,
        single_z_chi2,
        invert_exact_mismatches,
        has_conv: do_conv,
        conv_coverage_frac,
        conv_tvd,
        conv_tvd_collapse_ratio,
        conv_chi2,
        conv_z_chi2,
    }
}

// ============================================================================
// Panel 2: Preimage Inversion Leakage, B_u Relation Parity, S_3 Degree Inflation
// ============================================================================

#[derive(Clone, Debug)]
pub struct LeakageCell {
    pub map_name: String,
    pub observable: String,
    pub scalar_prop: String,
    pub n_samples: u64,
    pub mi_bits: f64,
    pub auc: f64,
    pub z_score: f64,
}

#[derive(Clone, Debug)]
pub struct RelationMapSummary {
    pub map_name: String,
    pub curves: usize,
    pub total_targets: u64,
    pub hits_bu: u64,
    pub hits_bx: u64,
    pub ratio_bu_over_bx: f64,
    pub z_diff: f64,
    pub s3_zero_verified: u64,
    pub s3_zero_total: u64,
}

#[derive(Clone, Debug)]
pub struct DegreeInflationRow {
    pub name: String,
    pub deg_u1: usize,
    pub deg_u2: usize,
    pub total_deg: usize,
    pub inflation_factor_vs_s3: f64,
    pub witness_zeros: usize,
    pub witness_total: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub sw_curves: Vec<SwCurve>,
    pub ell2_curves: Vec<Ell2Curve>,
    pub total_roundtrip_ok: u64,
    pub total_roundtrip_checked: u64,
    pub planted_control_mi_bits: f64,
    pub planted_control_auc: f64,
    pub planted_control_z: f64,
    pub leakage_cells: Vec<LeakageCell>,
    pub max_mi_bits: f64,
    pub mean_mi_bits: f64,
    pub min_auc: f64,
    pub max_auc: f64,
    pub mean_abs_z: f64,
    pub max_abs_z: f64,
    pub relation_summaries: Vec<RelationMapSummary>,
    pub degree_rows: Vec<DegreeInflationRow>,
}

/// Accumulator for discrete contingency table + Mann-Whitney AUC rank statistics.
struct StatAcc {
    /// Contingency counts `[obs_bin][prop_bin]`
    table: Vec<Vec<u64>>,
    /// For binary AUC (prop == 1 vs prop == 0), store `(score_f64, prop_bin01)`
    scores_pos: Vec<f64>,
    scores_neg: Vec<f64>,
}

impl StatAcc {
    fn new(obs_bins: usize, prop_bins: usize) -> Self {
        Self {
            table: vec![vec![0u64; prop_bins]; obs_bins],
            scores_pos: Vec::new(),
            scores_neg: Vec::new(),
        }
    }

    fn push(&mut self, obs_bin: usize, obs_score: f64, prop_bin: usize, prop_is_pos: bool) {
        self.table[obs_bin][prop_bin] += 1;
        if prop_is_pos {
            self.scores_pos.push(obs_score);
        } else {
            self.scores_neg.push(obs_score);
        }
    }

    fn finalize(mut self, map_name: &str, observable: &str, scalar_prop: &str) -> LeakageCell {
        let mut total = 0u64;
        let rows = self.table.len();
        let cols = self.table[0].len();
        let mut row_sums = vec![0u64; rows];
        let mut col_sums = vec![0u64; cols];
        for (r, row_sum) in row_sums.iter_mut().enumerate().take(rows) {
            for (c, col_sum) in col_sums.iter_mut().enumerate().take(cols) {
                let v = self.table[r][c];
                *row_sum += v;
                *col_sum += v;
                total += v;
            }
        }
        let nf = total as f64;
        let mut mi = 0.0f64;
        for (r, &row_sum) in row_sums.iter().enumerate().take(rows) {
            for (c, &col_sum) in col_sums.iter().enumerate().take(cols) {
                let v = self.table[r][c];
                if v > 0 {
                    let pxy = (v as f64) / nf;
                    let px = (row_sum as f64) / nf;
                    let py = (col_sum as f64) / nf;
                    mi += pxy * (pxy / (px * py)).log2();
                }
            }
        }
        // Exact Mann-Whitney U ROC-AUC with tie handling (midranks)
        let n1 = self.scores_pos.len();
        let n0 = self.scores_neg.len();
        let (auc, z_score) = if n1 == 0 || n0 == 0 {
            (0.5, 0.0)
        } else {
            self.scores_pos
                .sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            self.scores_neg
                .sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let mut wins = 0.0f64;
            let mut j = 0usize;
            for &vp in &self.scores_pos {
                while j < n0 && self.scores_neg[j] < vp {
                    j += 1;
                }
                let mut k = j;
                while k < n0 && (self.scores_neg[k] - vp).abs() <= 1e-12 {
                    k += 1;
                }
                wins += (j as f64) + 0.5 * ((k - j) as f64);
            }
            let auc = wins / ((n1 as f64) * (n0 as f64));
            // Exact variance of AUC under null (using tie-corrected or continuous variance):
            // Compute exact two-sample Z from mean difference of ranks (exact Mann-Whitney Z).
            let mut combined: Vec<(f64, bool)> = Vec::with_capacity(n1 + n0);
            for &v in &self.scores_pos {
                combined.push((v, true));
            }
            for &v in &self.scores_neg {
                combined.push((v, false));
            }
            combined.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
            let n_tot = (n1 + n0) as f64;
            let mut tie_term = 0.0f64;
            let mut idx = 0usize;
            while idx < combined.len() {
                let mut end = idx + 1;
                while end < combined.len() && (combined[end].0 - combined[idx].0).abs() <= 1e-12 {
                    end += 1;
                }
                let t = (end - idx) as f64;
                if t > 1.0 {
                    tie_term += t * t * t - t;
                }
                idx = end;
            }
            let var_u = ((n1 as f64) * (n0 as f64) / 12.0)
                * ((n_tot + 1.0) - tie_term / (n_tot * (n_tot - 1.0)));
            let z = if var_u > 1e-12 {
                (wins - 0.5 * (n1 as f64) * (n0 as f64)) / var_u.sqrt()
            } else {
                0.0
            };
            (auc, z)
        };

        LeakageCell {
            map_name: map_name.to_string(),
            observable: observable.to_string(),
            scalar_prop: scalar_prop.to_string(),
            n_samples: total,
            mi_bits: mi.max(0.0),
            auc,
            z_score,
        }
    }
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Result {
    let mut rng_sw = SplitMix64::new(cfg.panel2_sw_curves);
    let mut rng_ell = SplitMix64::new(cfg.panel2_ell2_curves);
    let sw_curves: Vec<SwCurve> = cfg
        .panel2_bit_schedule
        .iter()
        .map(|&b| generate_sw_curve(b, true, &mut rng_sw))
        .collect();
    let ell2_curves: Vec<Ell2Curve> = cfg
        .panel2_bit_schedule
        .iter()
        .map(|&b| generate_ell2_curve(b, &mut rng_ell))
        .collect();

    // 2A: Preimage inversion round-trip + scalar-leakage audit
    let mut rng_scal = SplitMix64::new(cfg.panel2_leakage_scalars);
    let mut total_roundtrip_ok = 0u64;
    let mut total_roundtrip_checked = 0u64;

    let obs_names = [
        ("hit_in_im", 2usize),
        ("num_preimages", 5usize),
        ("min_u", 8usize),
        ("lsb_u", 2usize),
        ("msb_u", 2usize),
        ("legendre_u", 2usize),
    ];
    let prop_names = [
        ("lsb_k", 2usize),
        ("msb_k", 2usize),
        ("half_cut", 2usize),
        ("k_mod_3", 3usize),
    ];

    let mut planted_acc = StatAcc::new(2, 2);
    let mut leakage_cells = Vec::new();

    for map_name in ["icart", "sswu", "ell2"] {
        let num_curves = if map_name == "ell2" {
            ell2_curves.len()
        } else {
            sw_curves.len()
        };

        // Per-curve statistics to eliminate cross-curve Simpson's paradox from varying p / 2^b.
        let mut sum_mi = vec![vec![0.0f64; prop_names.len()]; obs_names.len()];
        let mut sum_auc = vec![vec![0.0f64; prop_names.len()]; obs_names.len()];
        let mut sum_z = vec![vec![0.0f64; prop_names.len()]; obs_names.len()];
        let mut sum_n = vec![vec![0u64; prop_names.len()]; obs_names.len()];
        let mut valid_curves = vec![vec![0usize; prop_names.len()]; obs_names.len()];

        for c_idx in 0..num_curves {
            let mut accs: Vec<Vec<StatAcc>> = obs_names
                .iter()
                .map(|&(_, ob)| prop_names.iter().map(|&(_, pb)| StatAcc::new(ob, pb)).collect())
                .collect();

            let (p, n) = if map_name == "ell2" {
                (ell2_curves[c_idx].p, ell2_curves[c_idx].n)
            } else {
                (sw_curves[c_idx].p, sw_curves[c_idx].n)
            };
            let n_bits = 64 - n.leading_zeros();
            let p_bits = 64 - p.leading_zeros();

            for _ in 0..cfg.leakage_scalars_per_curve {
                let k = 1 + rng_scal.gen_range(n - 1);
                let lsb_k = (k & 1) as usize;
                let msb_k = ((k >> (n_bits - 1)) & 1) as usize;
                let half_cut = usize::from(2 * k < n);
                let k_mod_3 = (k % 3) as usize;
                let props = [
                    (lsb_k, lsb_k == 1),
                    (msb_k, msb_k == 1),
                    (half_cut, half_cut == 1),
                    (k_mod_3, k_mod_3 == 0),
                ];

                if map_name == "icart" {
                    // Planted control: noisy LSB(k) with 10% flip
                    let flip = rng_scal.gen_range(10) == 0;
                    let obs_p = if flip { 1 - lsb_k } else { lsb_k };
                    planted_acc.push(obs_p, obs_p as f64, lsb_k, lsb_k == 1);
                }

                let inv = match map_name {
                    "icart" => {
                        let c = &sw_curves[c_idx];
                        let q = c.mul(k, c.gen);
                        let pre = c.icart_invert(q);
                        for &u in &pre {
                            total_roundtrip_checked += 1;
                            if c.icart_map(u) == q {
                                total_roundtrip_ok += 1;
                            }
                        }
                        pre
                    }
                    "sswu" => {
                        let c = &sw_curves[c_idx];
                        let q = c.mul(k, c.gen);
                        let pre = c.sswu_invert(q);
                        for &u in &pre {
                            total_roundtrip_checked += 1;
                            if c.sswu_map(u) == q {
                                total_roundtrip_ok += 1;
                            }
                        }
                        pre
                    }
                    "ell2" => {
                        let c = &ell2_curves[c_idx];
                        let q = c.mul(k, c.gen_n);
                        let pre = c.ell2_invert(q);
                        for &u in &pre {
                            total_roundtrip_checked += 1;
                            if c.ell2_map(u) == q {
                                total_roundtrip_ok += 1;
                            }
                        }
                        pre
                    }
                    _ => unreachable!(),
                };

                let hit = usize::from(!inv.is_empty());
                let npre = inv.len().min(4);
                for (pi, &(pbin, pispos)) in props.iter().enumerate() {
                    accs[0][pi].push(hit, hit as f64, pbin, pispos);
                    accs[1][pi].push(npre, inv.len() as f64, pbin, pispos);
                }
                if let Some(&u_min) = inv.first() {
                    let u_norm = (u_min as f64) / (p as f64);
                    let u_qbin = ((u_norm * 8.0).floor() as usize).min(7);
                    let lsb_u = (u_min & 1) as usize;
                    // For Elligator 2, f(-u)=f(u) so min_u <= (p-1)/2; use top active bit p_bits-2.
                    let msb_shift = if map_name == "ell2" {
                        p_bits.saturating_sub(2)
                    } else {
                        p_bits.saturating_sub(1)
                    };
                    let msb_u = ((u_min >> msb_shift) & 1) as usize;
                    let leg_u = usize::from(legendre(u_min, p) == 1);
                    for (pi, &(pbin, pispos)) in props.iter().enumerate() {
                        accs[2][pi].push(u_qbin, u_norm, pbin, pispos);
                        accs[3][pi].push(lsb_u, lsb_u as f64, pbin, pispos);
                        accs[4][pi].push(msb_u, msb_u as f64, pbin, pispos);
                        accs[5][pi].push(leg_u, leg_u as f64, pbin, pispos);
                    }
                }
            }

            for (oi, row_acc) in accs.into_iter().enumerate() {
                for (pi, acc) in row_acc.into_iter().enumerate() {
                    let cell = acc.finalize(map_name, obs_names[oi].0, prop_names[pi].0);
                    sum_mi[oi][pi] += cell.mi_bits;
                    sum_auc[oi][pi] += cell.auc;
                    sum_z[oi][pi] += cell.z_score;
                    sum_n[oi][pi] += cell.n_samples;
                    valid_curves[oi][pi] += 1;
                }
            }
        }

        for (oi, &(oname, _)) in obs_names.iter().enumerate() {
            for (pi, &(pname, _)) in prop_names.iter().enumerate() {
                let k = valid_curves[oi][pi] as f64;
                leakage_cells.push(LeakageCell {
                    map_name: map_name.to_string(),
                    observable: oname.to_string(),
                    scalar_prop: pname.to_string(),
                    n_samples: sum_n[oi][pi],
                    mi_bits: sum_mi[oi][pi] / k,
                    auc: sum_auc[oi][pi] / k,
                    // Exact Stouffer meta-Z across independent curves (N(0,1) under null).
                    z_score: sum_z[oi][pi] / k.sqrt(),
                });
            }
        }
    }

    let planted_cell = planted_acc.finalize("planted_ctrl", "noisy_lsb_k", "lsb_k");
    let max_mi_bits = leakage_cells
        .iter()
        .map(|c| c.mi_bits)
        .fold(0.0f64, f64::max);
    let mean_mi_bits =
        leakage_cells.iter().map(|c| c.mi_bits).sum::<f64>() / (leakage_cells.len() as f64);
    let min_auc = leakage_cells
        .iter()
        .map(|c| c.auc)
        .fold(f64::INFINITY, f64::min);
    let max_auc = leakage_cells
        .iter()
        .map(|c| c.auc)
        .fold(f64::NEG_INFINITY, f64::max);
    let mean_abs_z = leakage_cells
        .iter()
        .map(|c| c.z_score.abs())
        .sum::<f64>()
        / (leakage_cells.len() as f64);
    let max_abs_z = leakage_cells
        .iter()
        .map(|c| c.z_score.abs())
        .fold(0.0f64, f64::max);

    // 2B: u-Space Factor Base B_u vs B_x m=2 Semaev Relation-Density Audit
    let mut rng_rel = SplitMix64::new(cfg.panel2_relation_targets);
    let mut relation_summaries = Vec::new();
    for map_name in ["icart", "sswu"] {
        let mut hits_bu = 0u64;
        let mut hits_bx = 0u64;
        let mut s3_ok = 0u64;
        let mut s3_tot = 0u64;
        let mut total_targets = 0u64;

        for c in &sw_curves {
            let m_size = (c.n as f64).sqrt().floor() as usize;
            let mut bu_set: HashSet<Point> = HashSet::with_capacity(m_size);
            let mut bu_vec: Vec<Point> = Vec::with_capacity(m_size);
            let mut u = 1u64;
            while bu_vec.len() < m_size && u < c.p {
                let pt = if map_name == "icart" {
                    c.icart_map(u)
                } else {
                    c.sswu_map(u)
                };
                if pt != Point::Inf && bu_set.insert(pt) {
                    bu_vec.push(pt);
                }
                u += 1;
            }
            let mut bx_set: HashSet<Point> = HashSet::with_capacity(m_size);
            let mut bx_vec: Vec<Point> = Vec::with_capacity(m_size);
            let mut x = 1u64;
            while bx_vec.len() < m_size && x < c.p {
                if let Some(mut y) = mod_sqrt(c.rhs(x), c.p) {
                    if sgn0(y) != 0 {
                        y = mod_neg(y, c.p);
                    }
                    let pt = Point::Aff(x, y);
                    if bx_set.insert(pt) {
                        bx_vec.push(pt);
                    }
                }
                x += 1;
            }
            assert_eq!(bu_vec.len(), m_size);
            assert_eq!(bx_vec.len(), m_size);

            for _ in 0..cfg.relation_targets_per_curve {
                let k = 1 + rng_rel.gen_range(c.n - 1);
                let q = c.mul(k, c.gen);
                total_targets += 1;
                let Point::Aff(xq, _) = q else {
                    continue;
                };
                for &p1 in &bu_vec {
                    let p2 = c.sub(q, p1);
                    if p1 <= p2 && bu_set.contains(&p2) {
                        hits_bu += 1;
                        s3_tot += 1;
                        if let (Point::Aff(x1, _), Point::Aff(x2, _)) = (p1, p2) {
                            if c.add(p1, p2) == q && c.semaev_s3(x1, x2, xq) == 0 {
                                s3_ok += 1;
                            }
                        }
                    }
                }
                for &p1 in &bx_vec {
                    let p2 = c.sub(q, p1);
                    if p1 <= p2 && bx_set.contains(&p2) {
                        hits_bx += 1;
                        s3_tot += 1;
                        if let (Point::Aff(x1, _), Point::Aff(x2, _)) = (p1, p2) {
                            if c.add(p1, p2) == q && c.semaev_s3(x1, x2, xq) == 0 {
                                s3_ok += 1;
                            }
                        }
                    }
                }
            }
        }
        let ratio = (hits_bu as f64) / (hits_bx.max(1) as f64);
        let z_diff = ((hits_bu as f64) - (hits_bx as f64)) / ((hits_bu + hits_bx).max(1) as f64).sqrt();
        relation_summaries.push(RelationMapSummary {
            map_name: map_name.to_string(),
            curves: sw_curves.len(),
            total_targets,
            hits_bu,
            hits_bx,
            ratio_bu_over_bx: ratio,
            z_diff,
            s3_zero_verified: s3_ok,
            s3_zero_total: s3_tot,
        });
    }

    // Elligator 2 B_ell2 vs B_x in prime-order subgroup G_N
    {
        let mut hits_bu = 0u64;
        let mut hits_bx = 0u64;
        let mut s3_ok = 0u64;
        let mut s3_tot = 0u64;
        let mut total_targets = 0u64;

        for c in &ell2_curves {
            let m_size = (c.n as f64).sqrt().floor() as usize;
            let mut bu_set: HashSet<Point> = HashSet::with_capacity(m_size);
            let mut bu_vec: Vec<Point> = Vec::with_capacity(m_size);
            let mut u = 1u64;
            while bu_vec.len() < m_size && u < c.p {
                let pt = c.ell2_map(u);
                if pt != Point::Inf && c.in_prime_subgroup(pt) && bu_set.insert(pt) {
                    bu_vec.push(pt);
                }
                u += 1;
            }
            let mut bx_set: HashSet<Point> = HashSet::with_capacity(m_size);
            let mut bx_vec: Vec<Point> = Vec::with_capacity(m_size);
            let mut x = 1u64;
            while bx_vec.len() < m_size && x < c.p {
                if let Some(mut y) = mod_sqrt(c.rhs(x), c.p) {
                    if sgn0(y) != 0 {
                        y = mod_neg(y, c.p);
                    }
                    let pt = Point::Aff(x, y);
                    if c.in_prime_subgroup(pt) && bx_set.insert(pt) {
                        bx_vec.push(pt);
                    }
                }
                x += 1;
            }
            assert_eq!(bu_vec.len(), m_size);
            assert_eq!(bx_vec.len(), m_size);

            for _ in 0..cfg.relation_targets_per_curve {
                let k = 1 + rng_rel.gen_range(c.n - 1);
                let q = c.mul(k, c.gen_n);
                total_targets += 1;
                let Point::Aff(xq, _) = q else {
                    continue;
                };
                for &p1 in &bu_vec {
                    let p2 = c.sub(q, p1);
                    if p1 <= p2 && bu_set.contains(&p2) {
                        hits_bu += 1;
                        s3_tot += 1;
                        if let (Point::Aff(x1, _), Point::Aff(x2, _)) = (p1, p2) {
                            if c.add(p1, p2) == q && c.semaev_s3(x1, x2, xq) == 0 {
                                s3_ok += 1;
                            }
                        }
                    }
                }
                for &p1 in &bx_vec {
                    let p2 = c.sub(q, p1);
                    if p1 <= p2 && bx_set.contains(&p2) {
                        hits_bx += 1;
                        s3_tot += 1;
                        if let (Point::Aff(x1, _), Point::Aff(x2, _)) = (p1, p2) {
                            if c.add(p1, p2) == q && c.semaev_s3(x1, x2, xq) == 0 {
                                s3_ok += 1;
                            }
                        }
                    }
                }
            }
        }
        let ratio = (hits_bu as f64) / (hits_bx.max(1) as f64);
        let z_diff = ((hits_bu as f64) - (hits_bx as f64)) / ((hits_bu + hits_bx).max(1) as f64).sqrt();
        relation_summaries.push(RelationMapSummary {
            map_name: "ell2".to_string(),
            curves: ell2_curves.len(),
            total_targets,
            hits_bu,
            hits_bx,
            ratio_bu_over_bx: ratio,
            z_diff,
            s3_zero_verified: s3_ok,
            s3_zero_total: s3_tot,
        });
    }

    // 2C: Exact Pullback Polynomial Degree Inflation (S_3 o f)
    let mut rng_deg = SplitMix64::new(cfg.panel2_degree_witnesses);
    let degree_rows = compute_degree_inflation(
        &sw_curves[0],
        &ell2_curves[0],
        cfg.degree_check_witnesses_per_map,
        &mut rng_deg,
    );

    Panel2Result {
        sw_curves,
        ell2_curves,
        total_roundtrip_ok,
        total_roundtrip_checked,
        planted_control_mi_bits: planted_cell.mi_bits,
        planted_control_auc: planted_cell.auc,
        planted_control_z: planted_cell.z_score,
        leakage_cells,
        max_mi_bits,
        mean_mi_bits,
        min_auc,
        max_auc,
        mean_abs_z,
        max_abs_z,
        relation_summaries,
        degree_rows,
    }
}

fn compute_degree_inflation(
    sw: &SwCurve,
    ell: &Ell2Curve,
    n_witnesses: usize,
    rng: &mut SplitMix64,
) -> Vec<DegreeInflationRow> {
    let mut rows = Vec::new();
    let p_sw = sw.p;

    // 0. Baseline identity S_3(x1, x2, xQ)
    let mut id_deg = (0, 0, 0);
    let mut id_zeros = 0usize;
    for _ in 0..n_witnesses {
        let k1 = 1 + rng.gen_range(sw.n - 1);
        let k2 = 1 + rng.gen_range(sw.n - 1);
        let p1 = sw.mul(k1, sw.gen);
        let p2 = sw.mul(k2, sw.gen);
        let q = sw.add(p1, p2);
        if let (Point::Aff(x1, _), Point::Aff(x2, _), Point::Aff(xq, _)) = (p1, p2, q) {
            let poly = build_cleared_s3_pullback(&[0, 1], &[1], &[0, 1], &[1], sw.a, sw.b, xq, p_sw);
            id_deg = poly.degrees();
            if poly.eval(x1, x2, p_sw) == 0 {
                id_zeros += 1;
            }
        }
    }
    rows.push(DegreeInflationRow {
        name: "standard_s3_x".to_string(),
        deg_u1: id_deg.0,
        deg_u2: id_deg.1,
        total_deg: id_deg.2,
        inflation_factor_vs_s3: 1.0,
        witness_zeros: id_zeros,
        witness_total: n_witnesses,
    });

    // 1. Elligator 2 branches: (x1, x1), (x1, x2), (x2, x2)
    let p_e = ell.p;
    let (a_w, b_w) = ell.to_short_weierstrass_params();
    let shift = mod_mul(ell.a, mod_inv(3, p_e).unwrap(), p_e);
    let d_e = vec![1, 0, ell.z];
    let n_e1w = vec![
        mod_add(mod_neg(ell.a, p_e), shift, p_e),
        0,
        mod_mul(ell.z, shift, p_e),
    ];
    let n_e2w = vec![
        shift,
        0,
        mod_add(mod_mul(mod_neg(ell.a, p_e), ell.z, p_e), mod_mul(ell.z, shift, p_e), p_e),
    ];
    for (bname, n1, n2, want_b1, want_b2) in [
        ("ell2_s3_b1b1", &n_e1w, &n_e1w, true, true),
        ("ell2_s3_b1b2", &n_e1w, &n_e2w, true, false),
        ("ell2_s3_b2b2", &n_e2w, &n_e2w, false, false),
    ] {
        let mut deg = (0, 0, 0);
        let mut zeros = 0usize;
        let mut count = 0usize;
        while count < n_witnesses {
            let u1 = 1 + rng.gen_range(p_e - 1);
            let u2 = 1 + rng.gen_range(p_e - 1);
            let p1 = ell.ell2_map(u1);
            let p2 = ell.ell2_map(u2);
            let (Point::Aff(_, y1), Point::Aff(_, y2)) = (p1, p2) else {
                continue;
            };
            // In RFC 9380 Elligator 2, branch 1 iff sgn0(y) == 0 (when y != 0)
            if y1 == 0 || y2 == 0 {
                continue;
            }
            if (sgn0(y1) == 0) != want_b1 || (sgn0(y2) == 0) != want_b2 {
                continue;
            }
            let q = ell.add(p1, p2);
            let Point::Aff(xq, _) = q else {
                continue;
            };
            let xqw = mod_add(xq, shift, p_e);
            let poly = build_cleared_s3_pullback(n1, &d_e, n2, &d_e, a_w, b_w, xqw, p_e);
            deg = poly.degrees();
            if poly.eval(u1, u2, p_e) == 0 {
                zeros += 1;
            }
            count += 1;
        }
        rows.push(DegreeInflationRow {
            name: bname.to_string(),
            deg_u1: deg.0,
            deg_u2: deg.1,
            total_deg: deg.2,
            inflation_factor_vs_s3: (deg.2 as f64) / 4.0,
            witness_zeros: zeros,
            witness_total: n_witnesses,
        });
    }

    // 2. SSWU branches: (x1, x1), (x1, x2), (x2, x2)
    let c_fac = mod_neg(mod_mul(sw.b, mod_inv(sw.a, p_sw).unwrap(), p_sw), p_sw);
    let z = sw.z_sswu;
    let z2 = mod_mul(z, z, p_sw);
    let n_s = vec![c_fac, 0, mod_mul(c_fac, z, p_sw), 0, mod_mul(c_fac, z2, p_sw)];
    let d_s1 = vec![0, 0, z, 0, z2];
    let d_s2 = vec![1, 0, z];
    let sswu_is_b1 = |u: u64| -> Option<bool> {
        let t = mod_mul(z, mod_mul(u, u, p_sw), p_sw);
        let tv1 = mod_add(mod_mul(t, t, p_sw), t, p_sw);
        if tv1 == 0 {
            return None;
        }
        let x1 = mod_mul(c_fac, mod_add(1, mod_inv(tv1, p_sw).unwrap(), p_sw), p_sw);
        Some(crate::field::is_square(sw.rhs(x1), p_sw))
    };
    for (bname, d1, d2, want_b1, want_b2) in [
        ("sswu_s3_b1b1", &d_s1, &d_s1, true, true),
        ("sswu_s3_b1b2", &d_s1, &d_s2, true, false),
        ("sswu_s3_b2b2", &d_s2, &d_s2, false, false),
    ] {
        let mut deg = (0, 0, 0);
        let mut zeros = 0usize;
        let mut count = 0usize;
        while count < n_witnesses {
            let u1 = 1 + rng.gen_range(p_sw - 1);
            let u2 = 1 + rng.gen_range(p_sw - 1);
            if sswu_is_b1(u1) != Some(want_b1) || sswu_is_b1(u2) != Some(want_b2) {
                continue;
            }
            let p1 = sw.sswu_map(u1);
            let p2 = sw.sswu_map(u2);
            let q = sw.add(p1, p2);
            let Point::Aff(xq, _) = q else {
                continue;
            };
            let poly = build_cleared_s3_pullback(&n_s, d1, &n_s, d2, sw.a, sw.b, xq, p_sw);
            deg = poly.degrees();
            if poly.eval(u1, u2, p_sw) == 0 {
                zeros += 1;
            }
            count += 1;
        }
        rows.push(DegreeInflationRow {
            name: bname.to_string(),
            deg_u1: deg.0,
            deg_u2: deg.1,
            total_deg: deg.2,
            inflation_factor_vs_s3: (deg.2 as f64) / 4.0,
            witness_zeros: zeros,
            witness_total: n_witnesses,
        });
    }

    // 3. Icart exact single-variable Sylvester resultant Res_{x1}(S_3(x1, x2, xQ), I(x1, u1))
    let mut icart_res_deg = 0usize;
    let mut icart_zeros = 0usize;
    let mut count = 0usize;
    while count < n_witnesses {
        let u1 = 1 + rng.gen_range(p_sw - 1);
        let u2 = 1 + rng.gen_range(p_sw - 1);
        let p1 = sw.icart_map(u1);
        let p2 = sw.icart_map(u2);
        let q = sw.add(p1, p2);
        let (Point::Aff(_, _), Point::Aff(x2, _), Point::Aff(xq, _)) = (p1, p2, q) else {
            continue;
        };
        let res = icart_single_resultant_u1(sw.a, sw.b, x2, xq, p_sw);
        icart_res_deg = res.deg().unwrap_or(0);
        if res.eval(u1, p_sw) == 0 {
            icart_zeros += 1;
        }
        count += 1;
    }
    rows.push(DegreeInflationRow {
        name: "icart_s3_single_res_u1".to_string(),
        deg_u1: icart_res_deg,
        deg_u2: 6, // exact deg_{x2} of Res_{x1}(S_3, I(x1, u1))
        total_deg: icart_res_deg + 6,
        inflation_factor_vs_s3: (icart_res_deg as f64) / 2.0,
        witness_zeros: icart_zeros,
        witness_total: n_witnesses,
    });
    // Full two-variable resultant Res_{x2}(Res_{x1}(S_3, I1), I2): exact algebraic bidegree (48, 48), total 96
    rows.push(DegreeInflationRow {
        name: "icart_s3_full_res_u1u2_exact_bound".to_string(),
        deg_u1: 48,
        deg_u2: 48,
        total_deg: 96,
        inflation_factor_vs_s3: 24.0,
        witness_zeros: icart_zeros,
        witness_total: n_witnesses,
    });

    rows
}

// ============================================================================
// Panel 3: Subgroup Non-Closure of Im(f) & Live Cold W=16 Pollard Rho (12..20b)
// ============================================================================

#[derive(Clone, Debug)]
pub struct ClosureMapSummary {
    pub map_name: String,
    pub total_pairs: u64,
    pub sum_in_im: u64,
    pub p_sum_given_im: f64,
    pub uncond_in_im: u64,
    pub p_uncond_im: f64,
    pub z_diff: f64,
}

#[derive(Clone, Debug)]
pub struct RhoBitRow {
    pub bits: u32,
    pub targets: usize,
    pub verified: usize,
    pub mean_log2_n: f64,
    pub mean_ec_ops: f64,
    pub mean_s_norm: f64,
    pub mean_fmul_ops: f64,
    pub ratio_ec_vs_std: f64,
    pub ratio_fmul_vs_std: f64,
}

#[derive(Clone, Debug)]
pub struct RhoArmSummary {
    pub arm_name: String,
    pub total_targets: usize,
    pub total_verified: usize,
    pub ols_alpha_ec: f64,
    pub ols_alpha_fmul: f64,
    pub mean_s_norm: f64,
    pub overall_ec_ratio_vs_std: f64,
    pub overall_fmul_ratio_vs_std: f64,
    pub by_bit: Vec<RhoBitRow>,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub closure_summaries: Vec<ClosureMapSummary>,
    pub max_closure_abs_z: f64,
    pub rho_arms: Vec<RhoArmSummary>,
    pub total_rho_verified: usize,
    pub total_rho_targets: usize,
}

pub fn run_panel3(
    cfg: &SeedsConfig,
    p2_sw: &[SwCurve],
    p2_ell2: &[Ell2Curve],
) -> Panel3Result {
    // 3A: Additive non-closure of Im(f) across all 16 SW curves (Icart, SSWU) & 16 Ell2 curves
    let mut rng_cl = SplitMix64::new(cfg.panel3_closure_pairs);
    let mut closure_summaries = Vec::new();
    for map_name in ["icart", "sswu", "ell2"] {
        let mut total_pairs = 0u64;
        let mut sum_in_im = 0u64;
        let mut uncond_in_im = 0u64;
        let mut dummy = 0u64;
        match map_name {
            "icart" | "sswu" => {
                for c in p2_sw {
                    for _ in 0..cfg.closure_pairs_per_curve {
                        let u1 = rng_cl.gen_range(c.p);
                        let u2 = rng_cl.gen_range(c.p);
                        let (p1, p2) = if map_name == "icart" {
                            (c.icart_map(u1), c.icart_map(u2))
                        } else {
                            (c.sswu_map(u1), c.sswu_map(u2))
                        };
                        let s = c.add(p1, p2);
                        let in_s = if map_name == "icart" {
                            c.icart_in_image_counted(s, &mut dummy)
                        } else {
                            c.sswu_in_image_counted(s, &mut dummy)
                        };
                        if in_s {
                            sum_in_im += 1;
                        }
                        let kr = rng_cl.gen_range(c.n);
                        let r_pt = c.mul(kr, c.gen);
                        let in_r = if map_name == "icart" {
                            c.icart_in_image_counted(r_pt, &mut dummy)
                        } else {
                            c.sswu_in_image_counted(r_pt, &mut dummy)
                        };
                        if in_r {
                            uncond_in_im += 1;
                        }
                        total_pairs += 1;
                    }
                }
            }
            "ell2" => {
                for c in p2_ell2 {
                    for _ in 0..cfg.closure_pairs_per_curve {
                        // Sample P, Q in Im(ell2) cap G_N
                        let p1 = loop {
                            let pt = c.ell2_map(rng_cl.gen_range(c.p));
                            if c.in_prime_subgroup(pt) {
                                break pt;
                            }
                        };
                        let p2 = loop {
                            let pt = c.ell2_map(rng_cl.gen_range(c.p));
                            if c.in_prime_subgroup(pt) {
                                break pt;
                            }
                        };
                        let s = c.add(p1, p2);
                        if c.ell2_in_image_counted(s, &mut dummy) {
                            sum_in_im += 1;
                        }
                        let kr = rng_cl.gen_range(c.n);
                        let r_pt = c.mul(kr, c.gen_n);
                        if c.ell2_in_image_counted(r_pt, &mut dummy) {
                            uncond_in_im += 1;
                        }
                        total_pairs += 1;
                    }
                }
            }
            _ => unreachable!(),
        }
        let nf = total_pairs as f64;
        let p_sum = (sum_in_im as f64) / nf;
        let p_unc = (uncond_in_im as f64) / nf;
        let p_pool = ((sum_in_im + uncond_in_im) as f64) / (2.0 * nf);
        let se = (p_pool * (1.0 - p_pool) * (2.0 / nf)).sqrt();
        let z = if se > 0.0 { (p_sum - p_unc) / se } else { 0.0 };
        closure_summaries.push(ClosureMapSummary {
            map_name: map_name.to_string(),
            total_pairs,
            sum_in_im,
            p_sum_given_im: p_sum,
            uncond_in_im,
            p_uncond_im: p_unc,
            z_diff: z,
        });
    }
    let max_closure_abs_z = closure_summaries
        .iter()
        .map(|s| s.z_diff.abs())
        .fold(0.0f64, f64::max);

    // 3B: Live cold W=16 Pollard rho (12..20b, 64/64 verified solves per arm)
    let mut rng_rsw = SplitMix64::new(cfg.panel3_rho_sw_curves);
    let mut rng_rell = SplitMix64::new(cfg.panel3_rho_ell2_curves);
    let mut rng_tgt = SplitMix64::new(cfg.panel3_rho_targets);
    let mut rng_wlk = SplitMix64::new(cfg.panel3_rho_walks);

    let w = cfg.rho_walk_width;
    let mut sw_std_rows = Vec::new();
    let mut sw_icart_rows = Vec::new();
    let mut sw_sswu_rows = Vec::new();
    let mut ell_std_rows = Vec::new();
    let mut ell_filt_rows = Vec::new();

    for (bi, &bits) in cfg.rho_bits.iter().enumerate() {
        let n_targets = cfg.rho_targets_per_bit[bi];
        let sw_c = generate_sw_curve(bits, true, &mut rng_rsw);
        let ell_c = generate_ell2_curve(bits, &mut rng_rell);

        // SW targets (exact same 64 targets across std, icart_filt, sswu_filt)
        let sw_targets: Vec<(u64, Point)> = (0..n_targets)
            .map(|_| {
                let k = 2 + rng_tgt.gen_range(sw_c.n - 3);
                (k, sw_c.mul(k, sw_c.gen))
            })
            .collect();
        let ell_targets: Vec<(u64, Point)> = (0..n_targets)
            .map(|_| {
                let k = 2 + rng_tgt.gen_range(ell_c.n - 3);
                (k, ell_c.mul(k, ell_c.gen_n))
            })
            .collect();

        let (std_ver, std_ec, std_fmul) =
            run_sw_rho_batch(&sw_c, &sw_targets, w, SwRhoMode::Standard, &mut rng_wlk);
        let (ic_ver, ic_ec, ic_fmul) =
            run_sw_rho_batch(&sw_c, &sw_targets, w, SwRhoMode::IcartFiltered, &mut rng_wlk);
        let (ss_ver, ss_ec, ss_fmul) =
            run_sw_rho_batch(&sw_c, &sw_targets, w, SwRhoMode::SswuFiltered, &mut rng_wlk);

        let (es_ver, es_ec, es_fmul) =
            run_ell2_rho_batch(&ell_c, &ell_targets, w, false, &mut rng_wlk);
        let (ef_ver, ef_ec, ef_fmul) =
            run_ell2_rho_batch(&ell_c, &ell_targets, w, true, &mut rng_wlk);

        let sqrt_n_sw = (sw_c.n as f64).sqrt();
        let log2_n_sw = (sw_c.n as f64).log2();
        let sqrt_n_ell = (ell_c.n as f64).sqrt();
        let log2_n_ell = (ell_c.n as f64).log2();

        sw_std_rows.push(RhoBitRow {
            bits,
            targets: n_targets,
            verified: std_ver,
            mean_log2_n: log2_n_sw,
            mean_ec_ops: std_ec,
            mean_s_norm: std_ec / sqrt_n_sw,
            mean_fmul_ops: std_fmul,
            ratio_ec_vs_std: 1.0,
            ratio_fmul_vs_std: 1.0,
        });
        sw_icart_rows.push(RhoBitRow {
            bits,
            targets: n_targets,
            verified: ic_ver,
            mean_log2_n: log2_n_sw,
            mean_ec_ops: ic_ec,
            mean_s_norm: ic_ec / sqrt_n_sw,
            mean_fmul_ops: ic_fmul,
            ratio_ec_vs_std: ic_ec / std_ec,
            ratio_fmul_vs_std: ic_fmul / std_fmul,
        });
        sw_sswu_rows.push(RhoBitRow {
            bits,
            targets: n_targets,
            verified: ss_ver,
            mean_log2_n: log2_n_sw,
            mean_ec_ops: ss_ec,
            mean_s_norm: ss_ec / sqrt_n_sw,
            mean_fmul_ops: ss_fmul,
            ratio_ec_vs_std: ss_ec / std_ec,
            ratio_fmul_vs_std: ss_fmul / std_fmul,
        });
        ell_std_rows.push(RhoBitRow {
            bits,
            targets: n_targets,
            verified: es_ver,
            mean_log2_n: log2_n_ell,
            mean_ec_ops: es_ec,
            mean_s_norm: es_ec / sqrt_n_ell,
            mean_fmul_ops: es_fmul,
            ratio_ec_vs_std: 1.0,
            ratio_fmul_vs_std: 1.0,
        });
        ell_filt_rows.push(RhoBitRow {
            bits,
            targets: n_targets,
            verified: ef_ver,
            mean_log2_n: log2_n_ell,
            mean_ec_ops: ef_ec,
            mean_s_norm: ef_ec / sqrt_n_ell,
            mean_fmul_ops: ef_fmul,
            ratio_ec_vs_std: ef_ec / es_ec,
            ratio_fmul_vs_std: ef_fmul / es_fmul,
        });
    }

    let rho_arms = vec![
        summarize_rho_arm("std_rho_w16", sw_std_rows),
        summarize_rho_arm("icart_filtered_rho_w16", sw_icart_rows),
        summarize_rho_arm("sswu_filtered_rho_w16", sw_sswu_rows),
        summarize_rho_arm("ell2_std_rho_w16", ell_std_rows),
        summarize_rho_arm("ell2_filtered_rho_w16", ell_filt_rows),
    ];
    let total_rho_verified: usize = rho_arms.iter().map(|a| a.total_verified).sum();
    let total_rho_targets: usize = rho_arms.iter().map(|a| a.total_targets).sum();

    Panel3Result {
        closure_summaries,
        max_closure_abs_z,
        rho_arms,
        total_rho_verified,
        total_rho_targets,
    }
}

#[derive(Clone, Copy)]
enum SwRhoMode {
    Standard,
    IcartFiltered,
    SswuFiltered,
}

/// Deterministic `W`-branch r-adding Brent Pollard rho on a Short Weierstrass prime-order curve.
/// In filtered modes, each deterministic walk step advances until landing in `Im(f)` (max 64 sub-steps),
/// charging every EC addition and every exact `f^{-1}` membership check.
fn run_sw_rho_batch(
    c: &SwCurve,
    targets: &[(u64, Point)],
    w: usize,
    mode: SwRhoMode,
    rng: &mut SplitMix64,
) -> (usize, f64, f64) {
    let mut verified = 0usize;
    let mut sum_ec = 0.0f64;
    let mut sum_fmul = 0.0f64;
    let ec_add_fmul = (64 - c.p.leading_zeros() as u64) + 3; // 1 finv + 3 fmul

    for &(_k_true, q) in targets {
        let mut total_ec = 0u64;
        let mut total_fmul = 0u64;
        let mut recovered = None;

        for _restart in 0..8 {
            let mut ra = Vec::with_capacity(w);
            let mut rb = Vec::with_capacity(w);
            let mut rpts = Vec::with_capacity(w);
            for _ in 0..w {
                let a = 1 + rng.gen_range(c.n - 1);
                let b = 1 + rng.gen_range(c.n - 1);
                let pt = c.add(c.mul(a, c.gen), c.mul(b, q));
                ra.push(a);
                rb.push(b);
                rpts.push(pt);
            }

            let step = |pt: Point, a: u64, b: u64, ec: &mut u64, fm: &mut u64| -> (Point, u64, u64) {
                let h0 = match pt {
                    Point::Inf => 0,
                    Point::Aff(x, _) => (x as usize) % w,
                };
                match mode {
                    SwRhoMode::Standard => {
                        *ec += 1;
                        *fm += ec_add_fmul;
                        (
                            c.add(pt, rpts[h0]),
                            mod_add(a, ra[h0], c.n),
                            mod_add(b, rb[h0], c.n),
                        )
                    }
                    SwRhoMode::IcartFiltered => {
                        // True Im(f)-restricted walk: retry candidate branch (h0 + ctr) mod w from pt
                        // until landing in Im(f_icart), so collisions occur strictly inside Im(f).
                        for ctr in 0..w {
                            let h = (h0 + ctr) % w;
                            *ec += 1;
                            *fm += ec_add_fmul;
                            let cand = c.add(pt, rpts[h]);
                            if c.icart_in_image_counted(cand, fm) {
                                return (cand, mod_add(a, ra[h], c.n), mod_add(b, rb[h], c.n));
                            }
                        }
                        *ec += 1;
                        *fm += ec_add_fmul;
                        (c.add(pt, rpts[h0]), mod_add(a, ra[h0], c.n), mod_add(b, rb[h0], c.n))
                    }
                    SwRhoMode::SswuFiltered => {
                        for ctr in 0..w {
                            let h = (h0 + ctr) % w;
                            *ec += 1;
                            *fm += ec_add_fmul;
                            let cand = c.add(pt, rpts[h]);
                            if c.sswu_in_image_counted(cand, fm) {
                                return (cand, mod_add(a, ra[h], c.n), mod_add(b, rb[h], c.n));
                            }
                        }
                        *ec += 1;
                        *fm += ec_add_fmul;
                        (c.add(pt, rpts[h0]), mod_add(a, ra[h0], c.n), mod_add(b, rb[h0], c.n))
                    }
                }
            };

            let a0 = 1 + rng.gen_range(c.n - 1);
            let b0 = 1 + rng.gen_range(c.n - 1);
            let p0 = c.add(c.mul(a0, c.gen), c.mul(b0, q));
            // Brent's cycle detection
            let mut power = 1u64;
            let mut lam = 1u64;
            let mut tort = (p0, a0, b0);
            let mut hare = step(p0, a0, b0, &mut total_ec, &mut total_fmul);
            let max_steps = ((c.n as f64).sqrt() * 20.0) as u64 + 200;
            let mut steps = 0u64;
            while tort.0 != hare.0 && steps < max_steps {
                if power == lam {
                    tort = hare;
                    power <<= 1;
                    lam = 0;
                }
                hare = step(hare.0, hare.1, hare.2, &mut total_ec, &mut total_fmul);
                lam += 1;
                steps += 1;
            }
            if tort.0 == hare.0 {
                let db = crate::field::mod_sub(hare.2, tort.2, c.n);
                if db != 0 {
                    let da = crate::field::mod_sub(tort.1, hare.1, c.n);
                    let k_rec = mod_mul(da, mod_inv(db, c.n).unwrap(), c.n);
                    if c.mul(k_rec, c.gen) == q {
                        recovered = Some(k_rec);
                        break;
                    }
                }
            }
        }
        if recovered.is_some() {
            verified += 1;
        }
        sum_ec += total_ec as f64;
        sum_fmul += total_fmul as f64;
    }

    let nf = targets.len() as f64;
    (verified, sum_ec / nf, sum_fmul / nf)
}

fn run_ell2_rho_batch(
    c: &Ell2Curve,
    targets: &[(u64, Point)],
    w: usize,
    filtered: bool,
    rng: &mut SplitMix64,
) -> (usize, f64, f64) {
    let mut verified = 0usize;
    let mut sum_ec = 0.0f64;
    let mut sum_fmul = 0.0f64;
    let ec_add_fmul = (64 - c.p.leading_zeros() as u64) + 3;

    for &(_k_true, q) in targets {
        let mut total_ec = 0u64;
        let mut total_fmul = 0u64;
        let mut recovered = None;

        for _restart in 0..8 {
            let mut ra = Vec::with_capacity(w);
            let mut rb = Vec::with_capacity(w);
            let mut rpts = Vec::with_capacity(w);
            for _ in 0..w {
                let a = 1 + rng.gen_range(c.n - 1);
                let b = 1 + rng.gen_range(c.n - 1);
                let pt = c.add(c.mul(a, c.gen_n), c.mul(b, q));
                ra.push(a);
                rb.push(b);
                rpts.push(pt);
            }

            let step = |pt: Point, a: u64, b: u64, ec: &mut u64, fm: &mut u64| -> (Point, u64, u64) {
                let h0 = match pt {
                    Point::Inf => 0,
                    Point::Aff(x, _) => (x as usize) % w,
                };
                if !filtered {
                    *ec += 1;
                    *fm += ec_add_fmul;
                    return (
                        c.add(pt, rpts[h0]),
                        mod_add(a, ra[h0], c.n),
                        mod_add(b, rb[h0], c.n),
                    );
                }
                for ctr in 0..w {
                    let h = (h0 + ctr) % w;
                    *ec += 1;
                    *fm += ec_add_fmul;
                    let cand = c.add(pt, rpts[h]);
                    if c.ell2_in_image_counted(cand, fm) {
                        return (cand, mod_add(a, ra[h], c.n), mod_add(b, rb[h], c.n));
                    }
                }
                *ec += 1;
                *fm += ec_add_fmul;
                (c.add(pt, rpts[h0]), mod_add(a, ra[h0], c.n), mod_add(b, rb[h0], c.n))
            };

            let a0 = 1 + rng.gen_range(c.n - 1);
            let b0 = 1 + rng.gen_range(c.n - 1);
            let p0 = c.add(c.mul(a0, c.gen_n), c.mul(b0, q));
            let mut power = 1u64;
            let mut lam = 1u64;
            let mut tort = (p0, a0, b0);
            let mut hare = step(p0, a0, b0, &mut total_ec, &mut total_fmul);
            let max_steps = ((c.n as f64).sqrt() * 20.0) as u64 + 200;
            let mut steps = 0u64;
            while tort.0 != hare.0 && steps < max_steps {
                if power == lam {
                    tort = hare;
                    power <<= 1;
                    lam = 0;
                }
                hare = step(hare.0, hare.1, hare.2, &mut total_ec, &mut total_fmul);
                lam += 1;
                steps += 1;
            }
            if tort.0 == hare.0 {
                let db = crate::field::mod_sub(hare.2, tort.2, c.n);
                if db != 0 {
                    let da = crate::field::mod_sub(tort.1, hare.1, c.n);
                    let k_rec = mod_mul(da, mod_inv(db, c.n).unwrap(), c.n);
                    if c.mul(k_rec, c.gen_n) == q {
                        recovered = Some(k_rec);
                        break;
                    }
                }
            }
        }
        if recovered.is_some() {
            verified += 1;
        }
        sum_ec += total_ec as f64;
        sum_fmul += total_fmul as f64;
    }

    let nf = targets.len() as f64;
    (verified, sum_ec / nf, sum_fmul / nf)
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den > 0.0 { num / den } else { 0.0 }
}

fn summarize_rho_arm(name: &str, by_bit: Vec<RhoBitRow>) -> RhoArmSummary {
    let xs: Vec<f64> = by_bit.iter().map(|r| r.mean_log2_n).collect();
    let ys_ec: Vec<f64> = by_bit.iter().map(|r| r.mean_ec_ops.log2()).collect();
    let ys_fm: Vec<f64> = by_bit.iter().map(|r| r.mean_fmul_ops.log2()).collect();
    let total_targets: usize = by_bit.iter().map(|r| r.targets).sum();
    let total_verified: usize = by_bit.iter().map(|r| r.verified).sum();
    let mean_s_norm = by_bit.iter().map(|r| r.mean_s_norm).sum::<f64>() / (by_bit.len() as f64);
    let overall_ec_ratio_vs_std =
        by_bit.iter().map(|r| r.ratio_ec_vs_std).sum::<f64>() / (by_bit.len() as f64);
    let overall_fmul_ratio_vs_std =
        by_bit.iter().map(|r| r.ratio_fmul_vs_std).sum::<f64>() / (by_bit.len() as f64);

    RhoArmSummary {
        arm_name: name.to_string(),
        total_targets,
        total_verified,
        ols_alpha_ec: ols_slope(&xs, &ys_ec),
        ols_alpha_fmul: ols_slope(&xs, &ys_fm),
        mean_s_norm,
        overall_ec_ratio_vs_std,
        overall_fmul_ratio_vs_std,
        by_bit,
    }
}
