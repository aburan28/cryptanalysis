//! Panel 1:
//! - Panel 1a: Exact `16 x 16` mutual information, `chi^2` z-score, point-relabelling permutation
//!   null `z_perm`, transition operator `sigma_2(M^{(L)})`, and Markov power TV contraction
//!   `||(M^{(1)})^L - 1 pi^T||_TV` across all `6 x 6 = 36` self and disjoint projection pairs,
//!   `b in {16, 18, 20, 22, 24}` bits, `L in {1, 2, 3, 4, 6}`, and `Stream A` + `Stream A'`.
//! - Panel 1b: Controlled 4-arm ablation diagnosing the 2026-11-10 `16`-bit `max z = 16.91`
//!   one-step doubling anomaly (`legacy_with_replacement_ec_dbl`,
//!   `with_replacement_random_bijection_ctrl`, `kummer_dedup_point_relabel_ec_dbl`, and
//!   `zn_bounded_wrap_pos_ctrl`, plus exact `p = 39119` 2026-11-10 replay).

use crate::fp_ec::{
    batch_invert_fast, ec_double_batch_with_inv2y, eval_projections_with_inv2y, fp_add, fp_inv,
    fp_pow, sample_distinct_1_to, AffinePoint, ByteWindowTable, CurveSpec, SplitMix64, CURVES,
    PROJECTION_NAMES,
};

pub const DOUBLING_STEPS_L: [usize; 5] = [1, 2, 3, 4, 6];
pub const PANEL1A_SAMPLES: usize = 32_768;
pub const PANEL1A_PERMS: usize = 32;
pub const PANEL1B_SAMPLES: usize = 40_000;

#[derive(Clone, Debug)]
pub struct ContingencyResult {
    pub mi_nats: f64,
    pub mi_bits: f64,
    pub chi2: f64,
    pub df: usize,
    pub z_chi2: f64,
    pub null_mean_bits: f64,
    pub null_sd_bits: f64,
    pub z_perm: f64,
    pub sigma2: f64,
}

/// Fast mutual information (in bits) on `K x K` bins (`K <= 16`).
#[inline]
pub fn mi_bits_fast(us: &[u8], vs: &[u8], k_bins: usize) -> f64 {
    debug_assert_eq!(us.len(), vs.len());
    debug_assert!(k_bins <= 16);
    let n = us.len() as f64;
    let mut ca = [0u32; 16];
    let mut cb = [0u32; 16];
    let mut cab = [[0u32; 16]; 16];
    for (&u, &v) in us.iter().zip(vs.iter()) {
        let ui = u as usize;
        let vi = v as usize;
        ca[ui] += 1;
        cb[vi] += 1;
        cab[ui][vi] += 1;
    }
    let mut mi_nats = 0.0f64;
    for u in 0..k_bins {
        let cu = ca[u] as f64;
        if cu == 0.0 {
            continue;
        }
        for v in 0..k_bins {
            let c = cab[u][v] as f64;
            if c > 0.0 {
                let cv = cb[v] as f64;
                mi_nats += (c / n) * ((c * n) / (cu * cv)).ln();
            }
        }
    }
    mi_nats / core::f64::consts::LN_2
}

/// Full `K x K` contingency analysis including exact `chi^2`, `sigma_2` of the canonical centered
/// contingency operator `T[u,v] = (p_{u,v} - p_u p_v)/sqrt(p_u p_v)`, and `n_perm`-shuffle permutation null.
pub fn analyze_contingency(
    us: &[u8],
    vs: &[u8],
    k_bins: usize,
    n_perm: usize,
    rng: &mut SplitMix64,
) -> ContingencyResult {
    assert_eq!(us.len(), vs.len());
    assert!(k_bins <= 16);
    let n = us.len() as f64;
    let mut ca = [0u32; 16];
    let mut cb = [0u32; 16];
    let mut cab = [[0u32; 16]; 16];
    for (&u, &v) in us.iter().zip(vs.iter()) {
        let ui = u as usize;
        let vi = v as usize;
        ca[ui] += 1;
        cb[vi] += 1;
        cab[ui][vi] += 1;
    }

    let active_u = (0..k_bins).filter(|&u| ca[u] > 0).count();
    let active_v = (0..k_bins).filter(|&v| cb[v] > 0).count();
    let df = active_u.saturating_sub(1).saturating_mul(active_v.saturating_sub(1)).max(1);

    let mut mi_nats = 0.0f64;
    let mut chi2 = 0.0f64;
    let mut t_mat = [[0.0f64; 16]; 16];

    for u in 0..k_bins {
        let cu = ca[u] as f64;
        if cu == 0.0 {
            continue;
        }
        let pu = cu / n;
        for v in 0..k_bins {
            let cv = cb[v] as f64;
            if cv == 0.0 {
                continue;
            }
            let pv = cv / n;
            let exp = cu * cv / n;
            let c = cab[u][v] as f64;
            let diff = c - exp;
            chi2 += (diff * diff) / exp;
            if c > 0.0 {
                mi_nats += (c / n) * ((c * n) / (cu * cv)).ln();
            }
            let puv = c / n;
            t_mat[u][v] = (puv - pu * pv) / (pu * pv).sqrt();
        }
    }

    let mi_bits = mi_nats / core::f64::consts::LN_2;
    let z_chi2 = (chi2 - (df as f64)) / (2.0 * (df as f64)).sqrt();

    // Compute largest singular value of `t_mat` (= second singular value `sigma_2` of the Markov transition kernel)
    // via symmetric power iteration on `G = T^T T` (`16 x 16`).
    let mut gram = [[0.0f64; 16]; 16];
    for i in 0..k_bins {
        for j in 0..k_bins {
            let mut s = 0.0;
            for row in t_mat.iter().take(k_bins) {
                s += row[i] * row[j];
            }
            gram[i][j] = s;
        }
    }
    let sigma2 = largest_sym_eigenvalue_sqrt(&gram, k_bins);

    // Permutation null
    let mut vs_perm = vs.to_vec();
    let mut null_vals = Vec::with_capacity(n_perm);
    for _ in 0..n_perm {
        rng.shuffle(&mut vs_perm);
        null_vals.push(mi_bits_fast(us, &vs_perm, k_bins));
    }
    let null_mean = null_vals.iter().sum::<f64>() / (n_perm as f64);
    let var = null_vals
        .iter()
        .map(|&x| {
            let d = x - null_mean;
            d * d
        })
        .sum::<f64>()
        / ((n_perm.saturating_sub(1)).max(1) as f64);
    let null_sd = var.sqrt().max(1e-12);
    let z_perm = (mi_bits - null_mean) / null_sd;

    ContingencyResult {
        mi_nats,
        mi_bits,
        chi2,
        df,
        z_chi2,
        null_mean_bits: null_mean,
        null_sd_bits: null_sd,
        z_perm,
        sigma2,
    }
}

fn largest_sym_eigenvalue_sqrt(gram: &[[f64; 16]; 16], k_bins: usize) -> f64 {
    // Check multiple starting basis vectors so we never land in an orthogonal subspace
    let mut best_eig = 0.0f64;
    for start in 0..k_bins.min(4) {
        let mut vec = [0.0f64; 16];
        for (i, slot) in vec.iter_mut().enumerate().take(k_bins) {
            *slot = if i == start { 1.0 } else { 0.13 * ((i + 1) as f64) };
        }
        let mut norm = vec[..k_bins].iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm == 0.0 {
            continue;
        }
        for slot in vec.iter_mut().take(k_bins) {
            *slot /= norm;
        }
        for _ in 0..40 {
            let mut nxt = [0.0f64; 16];
            for i in 0..k_bins {
                let mut s = 0.0;
                for j in 0..k_bins {
                    s += gram[i][j] * vec[j];
                }
                nxt[i] = s;
            }
            norm = nxt[..k_bins].iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm < 1e-18 {
                break;
            }
            for i in 0..k_bins {
                vec[i] = nxt[i] / norm;
            }
        }
        let mut rq = 0.0;
        for i in 0..k_bins {
            for j in 0..k_bins {
                rq += vec[i] * gram[i][j] * vec[j];
            }
        }
        if rq > best_eig {
            best_eig = rq;
        }
    }
    best_eig.max(0.0).sqrt()
}

/// Compute `max_u (1/2) sum_v |(M^{(1)})^L[u, v] - pi[v]|` for a one-step empirical transition table
/// `(us, vs)` over active states, verifying exponential Markov belief contraction across `L` steps.
pub fn markov_power_max_tv(us: &[u8], vs: &[u8], l_steps: usize) -> f64 {
    let mut ca = [0u32; 16];
    let mut cab = [[0u32; 16]; 16];
    for (&u, &v) in us.iter().zip(vs.iter()) {
        ca[u as usize] += 1;
        cab[u as usize][v as usize] += 1;
    }
    let active: Vec<usize> = (0..16).filter(|&u| ca[u] > 0).collect();
    let m = active.len();
    if m <= 1 {
        return 0.0;
    }
    // Build row-stochastic matrix M over active indices with tiny Dirichlet smoothing `1e-9`
    let mut mat = vec![vec![0.0f64; m]; m];
    for (ri, &u) in active.iter().enumerate() {
        let row_tot: f64 = active.iter().map(|&v| cab[u][v] as f64 + 1e-9).sum();
        for (ci, &v) in active.iter().enumerate() {
            mat[ri][ci] = (cab[u][v] as f64 + 1e-9) / row_tot;
        }
    }
    // Matrix power `mat^l_steps`
    let mut cur = mat.clone();
    for _ in 1..l_steps {
        let mut nxt = vec![vec![0.0f64; m]; m];
        for i in 0..m {
            for k in 0..m {
                let aik = cur[i][k];
                for j in 0..m {
                    nxt[i][j] += aik * mat[k][j];
                }
            }
        }
        cur = nxt;
    }
    // Estimate stationary vector `pi` via `mat^64` row average
    let mut st = cur.clone();
    for _ in 0..10 {
        let mut nxt = vec![vec![0.0f64; m]; m];
        for i in 0..m {
            for (k, st_row_k) in st.iter().enumerate().take(m) {
                let aik = st[i][k];
                for (j, &st_kj) in st_row_k.iter().enumerate().take(m) {
                    nxt[i][j] += aik * st_kj;
                }
            }
        }
        st = nxt;
    }
    let mut pi = vec![0.0f64; m];
    for j in 0..m {
        pi[j] = (0..m).map(|i| st[i][j]).sum::<f64>() / (m as f64);
    }
    let mut max_tv = 0.0f64;
    for row in &cur {
        let tv = 0.5
            * row
                .iter()
                .zip(pi.iter())
                .map(|(a, b)| (a - b).abs())
                .sum::<f64>();
        if tv > max_tv {
            max_tv = tv;
        }
    }
    max_tv
}

#[derive(Clone, Debug)]
pub struct Panel1aPooledPairCell {
    pub bits: u32,
    pub p: u64,
    pub step_l: usize,
    pub proj_src: &'static str,
    pub proj_dst: &'static str,
    pub is_self_pair: bool,
    pub stream_a_z_perm: f64,
    pub stream_a_prime_z_perm: f64,
    pub pooled_mi_bits: f64,
    pub pooled_z_chi2: f64,
    pub pooled_z_perm: f64,
    pub pooled_sigma2: f64,
    pub markov_propagated_tv: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1aStepSummary {
    pub bits: u32,
    pub p: u64,
    pub step_l: usize,
    pub self_z_perm_by_proj: [f64; 6],
    pub self_mi_bits_by_proj: [f64; 6],
    pub self_sigma2_by_proj: [f64; 6],
    pub self_markov_tv_by_proj: [f64; 6],
    pub max_self_z_perm: f64,
    pub max_disjoint_z_perm: f64,
    pub max_disjoint_pair: (&'static str, &'static str),
    pub max_all36_z_perm: f64,
    pub max_all36_z_chi2: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1bAblationCell {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub stream: &'static str,
    pub m_eff_kummer: u64,
    pub oversample_ratio_n_over_meff: f64,
    pub legacy_with_rep_x_msb4_z_perm: f64,
    pub legacy_with_rep_max6_z_perm: f64,
    pub random_bijection_with_rep_z_perm: f64,
    pub kummer_dedup_x_msb4_z_perm: f64,
    pub kummer_dedup_max6_z_perm: f64,
    pub zn_pos_ctrl_mi_bits_l1_to_6: [f64; 5],
    pub zn_pos_ctrl_z_perm_l1_to_6: [f64; 5],
}

#[derive(Clone, Debug)]
pub struct Legacy20261110Replay {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub distinct_canonical_pts: usize,
    pub n_samples: usize,
    pub with_rep_top3x_mi_bits: f64,
    pub with_rep_top3x_z_perm: f64,
    pub with_rep_random_bij_z_perm: f64,
    pub dedup_top3x_mi_bits: f64,
    pub dedup_top3x_z_perm: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub step_summaries: Vec<Panel1aStepSummary>,
    pub all_pooled_pairs: Vec<Panel1aPooledPairCell>,
    pub ablation_cells: Vec<Panel1bAblationCell>,
    pub legacy_p39119_replay: Legacy20261110Replay,
    pub joint_22_24b_l4_6_exceed_3_5_pairs: usize,
    pub max_22b_l4_6_z_perm: f64,
    pub max_24b_l4_6_z_perm: f64,
}

/// Generate `count` distinct Kummer-orbit point chains `(P, [2]P, [4]P, [8]P, [16]P, [64]P)`
/// and evaluate all 6 projections at each level (`0` = `P`, `1..=5` = `L in {1, 2, 3, 4, 6}`).
fn build_kummer_chains(
    curve: &CurveSpec,
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<[[u8; 6]; 6]> {
    let half_n = (curve.n - 1) / 2;
    let scalars = sample_distinct_1_to(half_n, count, rng);
    let win = ByteWindowTable::new(curve);

    // Build initial points P_m = [s_m]G
    let mut cur_pts: Vec<AffinePoint> = scalars.iter().map(|&s| win.mul(s)).collect();
    let mut nxt_pts = vec![AffinePoint::INFINITY; count];
    let mut inv2y = vec![0u64; count];

    // Levels stored: index 0 -> P (step 0), 1 -> [2]P (L=1), 2 -> [4]P (L=2),
    // 3 -> [8]P (L=3), 4 -> [16]P (L=4), 5 -> [64]P (L=6).
    let mut tags = vec![[[0u8; 6]; 6]; count];

    // Doubling steps 0..6:
    // At d=0: cur_pts is P (record slot 0), out_dbl is [2]P
    // At d=1: cur_pts is [2]P (record slot 1), out_dbl is [4]P
    // At d=2: cur_pts is [4]P (record slot 2), out_dbl is [8]P
    // At d=3: cur_pts is [8]P (record slot 3), out_dbl is [16]P
    // At d=4: cur_pts is [16]P (record slot 4), out_dbl is [32]P
    // At d=5: cur_pts is [32]P (not recorded), out_dbl is [64]P
    // At d=6: cur_pts is [64]P (record slot 5)
    for d in 0..=6usize {
        ec_double_batch_with_inv2y(&cur_pts, &mut nxt_pts, &mut inv2y, curve.a, curve.p);
        let slot_opt = match d {
            0 => Some(0),
            1 => Some(1),
            2 => Some(2),
            3 => Some(3),
            4 => Some(4),
            5 => None,
            6 => Some(5),
            _ => None,
        };
        if let Some(slot) = slot_opt {
            for i in 0..count {
                tags[i][slot] =
                    eval_projections_with_inv2y(cur_pts[i], inv2y[i], curve.a, curve.p);
            }
        }
        if d < 6 {
            core::mem::swap(&mut cur_pts, &mut nxt_pts);
        }
    }
    tags
}

pub fn run_panel1() -> Panel1Output {
    let mut step_summaries = Vec::with_capacity(CURVES.len() * DOUBLING_STEPS_L.len());
    let mut all_pooled_pairs =
        Vec::with_capacity(CURVES.len() * DOUBLING_STEPS_L.len() * 36);

    for (c_idx, curve) in CURVES.iter().enumerate() {
        let mut rng_a = SplitMix64::new(0x1111_DB01_2026_1223 ^ ((c_idx as u64) * 0x9E37_79B9));
        let mut rng_ap = SplitMix64::new(0x2222_DB01_2026_1223 ^ ((c_idx as u64) * 0x9E37_79B9));

        let chains_a = build_kummer_chains(curve, PANEL1A_SAMPLES, &mut rng_a);
        let chains_ap = build_kummer_chains(curve, PANEL1A_SAMPLES, &mut rng_ap);

        // Precompute 1-step `L = 1` arrays per stream for Markov matrix-power TV contraction `(M^{(1)})^L`
        let mut src_a_p = vec![vec![0u8; PANEL1A_SAMPLES]; 6];
        let mut l1_a_p = vec![vec![0u8; PANEL1A_SAMPLES]; 6];
        let mut src_ap_p = vec![vec![0u8; PANEL1A_SAMPLES]; 6];
        let mut l1_ap_p = vec![vec![0u8; PANEL1A_SAMPLES]; 6];
        for p_idx in 0..6 {
            for i in 0..PANEL1A_SAMPLES {
                src_a_p[p_idx][i] = chains_a[i][0][p_idx];
                l1_a_p[p_idx][i] = chains_a[i][1][p_idx];
                src_ap_p[p_idx][i] = chains_ap[i][0][p_idx];
                l1_ap_p[p_idx][i] = chains_ap[i][1][p_idx];
            }
        }

        let inv_sqrt2 = core::f64::consts::FRAC_1_SQRT_2;

        for (l_idx, &step_l) in DOUBLING_STEPS_L.iter().enumerate() {
            let slot = l_idx + 1;
            let mut self_z_perm = [0.0f64; 6];
            let mut self_mi = [0.0f64; 6];
            let mut self_sig2 = [0.0f64; 6];
            let mut self_mtv = [0.0f64; 6];
            let mut max_self_z = f64::NEG_INFINITY;
            let mut max_disj_z = f64::NEG_INFINITY;
            let mut max_disj_pair = (PROJECTION_NAMES[0], PROJECTION_NAMES[1]);
            let mut max_all_z = f64::NEG_INFINITY;
            let mut max_all_chi2_z = f64::NEG_INFINITY;

            for src_i in 0..6 {
                let us_a: Vec<u8> = chains_a.iter().map(|c| c[0][src_i]).collect();
                let us_ap: Vec<u8> = chains_ap.iter().map(|c| c[0][src_i]).collect();

                for dst_j in 0..6 {
                    let vs_a: Vec<u8> = chains_a.iter().map(|c| c[slot][dst_j]).collect();
                    let vs_ap: Vec<u8> = chains_ap.iter().map(|c| c[slot][dst_j]).collect();

                    let res_a = analyze_contingency(&us_a, &vs_a, 16, PANEL1A_PERMS, &mut rng_a);
                    let res_ap =
                        analyze_contingency(&us_ap, &vs_ap, 16, PANEL1A_PERMS, &mut rng_ap);

                    // Pool the two Kummer-deduplicated replicate streams via Stouffer's z-combination
                    // `(z_A + z_{A'}) / sqrt(2)` so cross-stream point overlap never re-introduces
                    // duplicate-orbit inflation at 16 or 18 bits.
                    let pooled_mi_bits = 0.5 * (res_a.mi_bits + res_ap.mi_bits);
                    let pooled_z_perm = (res_a.z_perm + res_ap.z_perm) * inv_sqrt2;
                    let pooled_z_chi2 = (res_a.z_chi2 + res_ap.z_chi2) * inv_sqrt2;
                    let pooled_sigma2 = 0.5 * (res_a.sigma2 + res_ap.sigma2);

                    let mtv = if src_i == dst_j {
                        0.5 * (markov_power_max_tv(&src_a_p[src_i], &l1_a_p[src_i], step_l)
                            + markov_power_max_tv(&src_ap_p[src_i], &l1_ap_p[src_i], step_l))
                    } else {
                        0.5 * (markov_power_max_tv(&us_a, &vs_a, 1)
                            + markov_power_max_tv(&us_ap, &vs_ap, 1))
                    };

                    if src_i == dst_j {
                        self_z_perm[src_i] = pooled_z_perm;
                        self_mi[src_i] = pooled_mi_bits;
                        self_sig2[src_i] = pooled_sigma2;
                        self_mtv[src_i] = mtv;
                        if pooled_z_perm > max_self_z {
                            max_self_z = pooled_z_perm;
                        }
                    } else if pooled_z_perm > max_disj_z {
                        max_disj_z = pooled_z_perm;
                        max_disj_pair = (PROJECTION_NAMES[src_i], PROJECTION_NAMES[dst_j]);
                    }
                    if pooled_z_perm > max_all_z {
                        max_all_z = pooled_z_perm;
                    }
                    if pooled_z_chi2 > max_all_chi2_z {
                        max_all_chi2_z = pooled_z_chi2;
                    }

                    all_pooled_pairs.push(Panel1aPooledPairCell {
                        bits: curve.bits,
                        p: curve.p,
                        step_l,
                        proj_src: PROJECTION_NAMES[src_i],
                        proj_dst: PROJECTION_NAMES[dst_j],
                        is_self_pair: src_i == dst_j,
                        stream_a_z_perm: res_a.z_perm,
                        stream_a_prime_z_perm: res_ap.z_perm,
                        pooled_mi_bits,
                        pooled_z_chi2,
                        pooled_z_perm,
                        pooled_sigma2,
                        markov_propagated_tv: mtv,
                    });
                }
            }

            step_summaries.push(Panel1aStepSummary {
                bits: curve.bits,
                p: curve.p,
                step_l,
                self_z_perm_by_proj: self_z_perm,
                self_mi_bits_by_proj: self_mi,
                self_sigma2_by_proj: self_sig2,
                self_markov_tv_by_proj: self_mtv,
                max_self_z_perm: max_self_z,
                max_disjoint_z_perm: max_disj_z,
                max_disjoint_pair: max_disj_pair,
                max_all36_z_perm: max_all_z,
                max_all36_z_chi2: max_all_chi2_z,
            });
        }
    }

    // Evaluate joint 22b AND 24b falsifier for L in {4, 6}
    let mut joint_exceed = 0usize;
    let mut max_22b_l4_6 = f64::NEG_INFINITY;
    let mut max_24b_l4_6 = f64::NEG_INFINITY;
    for &step_l in &[4usize, 6usize] {
        for src_p in PROJECTION_NAMES {
            for dst_p in PROJECTION_NAMES {
                let c22 = all_pooled_pairs
                    .iter()
                    .find(|c| {
                        c.bits == 22
                            && c.step_l == step_l
                            && c.proj_src == src_p
                            && c.proj_dst == dst_p
                    })
                    .unwrap();
                let c24 = all_pooled_pairs
                    .iter()
                    .find(|c| {
                        c.bits == 24
                            && c.step_l == step_l
                            && c.proj_src == src_p
                            && c.proj_dst == dst_p
                    })
                    .unwrap();
                if c22.pooled_z_perm > max_22b_l4_6 {
                    max_22b_l4_6 = c22.pooled_z_perm;
                }
                if c24.pooled_z_perm > max_24b_l4_6 {
                    max_24b_l4_6 = c24.pooled_z_perm;
                }
                let exceed_22 = c22.pooled_z_perm > 3.5 || c22.pooled_z_chi2 > 3.5;
                let exceed_24 = c24.pooled_z_perm > 3.5 || c24.pooled_z_chi2 > 3.5;
                if exceed_22 && exceed_24 {
                    joint_exceed += 1;
                }
            }
        }
    }

    // Panel 1b: 4-arm ablation across 16..24 bits + exact p = 39119 replay
    let mut ablation_cells = Vec::with_capacity(CURVES.len() * 2);
    for (c_idx, curve) in CURVES.iter().enumerate() {
        for (stream_name, base_seed) in [
            ("A", 0x3333_DB01_2026_1223u64),
            ("A_prime", 0x4444_DB01_2026_1223u64),
        ] {
            let mut rng = SplitMix64::new(base_seed ^ ((c_idx as u64) * 0x517C_C1B7_2722_0A95));
            ablation_cells.push(run_ablation_cell(curve, stream_name, &mut rng));
        }
    }
    let legacy_p39119_replay = run_legacy_p39119_replay();

    Panel1Output {
        step_summaries,
        all_pooled_pairs,
        ablation_cells,
        legacy_p39119_replay,
        joint_22_24b_l4_6_exceed_3_5_pairs: joint_exceed,
        max_22b_l4_6_z_perm: max_22b_l4_6,
        max_24b_l4_6_z_perm: max_24b_l4_6,
    }
}

fn run_ablation_cell(
    curve: &CurveSpec,
    stream: &'static str,
    rng: &mut SplitMix64,
) -> Panel1bAblationCell {
    let p = curve.p;
    let m_eff = (curve.n - 1) / 2;
    let win = ByteWindowTable::new(curve);

    // Arm 1: Legacy with-replacement canonical-y sampling (`N = 40,000`) vs row-shuffle null.
    // Note: Drawing uniform `s in 1..=m_eff` with replacement is exact canonical-Kummer sampling
    // of the `m_eff = (n - 1) / 2` distinct `x`-coordinates on prime-order `E(F_p)`!
    let mut rep_pts = Vec::with_capacity(PANEL1B_SAMPLES);
    let mut rep_idx = Vec::with_capacity(PANEL1B_SAMPLES);
    for _ in 0..PANEL1B_SAMPLES {
        let s = rng.next_range_inclusive(1, m_eff);
        let pt = win.mul(s);
        // Canonical y representative (`y <= p/2`, unique per x-orbit)
        let cy = if pt.y > p / 2 { p - pt.y } else { pt.y };
        rep_pts.push(AffinePoint::new(pt.x, cy));
        rep_idx.push(s);
    }
    let mut rep_dbl = vec![AffinePoint::INFINITY; PANEL1B_SAMPLES];
    let mut rep_inv2y = vec![0u64; PANEL1B_SAMPLES];
    ec_double_batch_with_inv2y(&rep_pts, &mut rep_dbl, &mut rep_inv2y, curve.a, p);
    let mut rep_dbl_two_y = vec![0u64; PANEL1B_SAMPLES];
    let mut rep_dbl_inv2y = vec![0u64; PANEL1B_SAMPLES];
    for i in 0..PANEL1B_SAMPLES {
        rep_dbl_two_y[i] = fp_add(rep_dbl[i].y, rep_dbl[i].y, p);
    }
    batch_invert_fast(&rep_dbl_two_y, &mut rep_dbl_inv2y, p);

    let mut legacy_max6_z = f64::NEG_INFINITY;
    let mut legacy_x_msb4_z = 0.0;
    for proj_i in 0..6 {
        let us: Vec<u8> = (0..PANEL1B_SAMPLES)
            .map(|i| eval_projections_with_inv2y(rep_pts[i], rep_inv2y[i], curve.a, p)[proj_i])
            .collect();
        let vs: Vec<u8> = (0..PANEL1B_SAMPLES)
            .map(|i| eval_projections_with_inv2y(rep_dbl[i], rep_dbl_inv2y[i], curve.a, p)[proj_i])
            .collect();
        let res = analyze_contingency(&us, &vs, 16, PANEL1A_PERMS, rng);
        if proj_i == 0 {
            legacy_x_msb4_z = res.z_perm;
        }
        if res.z_perm > legacy_max6_z {
            legacy_max6_z = res.z_perm;
        }
    }

    // Arm 2: Pure random deterministic map / bijection `pi` on the SAME `m_eff` items sampled with
    // the EXACT SAME with-replacement multiplicities `rep_idx`!
    // Use a keyed 64-bit bijective Feistel/SplitMix tag on `s in 1..=m_eff` -> deterministic 4-bit bin.
    let salt_bij = rng.next_u64() | 1;
    let us_bij: Vec<u8> = rep_pts.iter().map(|pt| ((16 * pt.x) / p) as u8).collect();
    let vs_bij: Vec<u8> = rep_idx
        .iter()
        .map(|&s| {
            let mut h = s.wrapping_add(salt_bij);
            h = (h ^ (h >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            h = (h ^ (h >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            ((h ^ (h >> 31)) & 15) as u8
        })
        .collect();
    let bij_res = analyze_contingency(&us_bij, &vs_bij, 16, PANEL1A_PERMS, rng);

    // Arm 3: Distinct Kummer-deduplicated points (`min(40_000, m_eff)`) vs point-relabelling null.
    let dedup_count = PANEL1B_SAMPLES.min(m_eff as usize);
    let dedup_scalars = sample_distinct_1_to(m_eff, dedup_count, rng);
    let dedup_pts: Vec<AffinePoint> = dedup_scalars.iter().map(|&s| win.mul(s)).collect();
    let mut dedup_dbl = vec![AffinePoint::INFINITY; dedup_count];
    let mut dedup_inv2y = vec![0u64; dedup_count];
    ec_double_batch_with_inv2y(&dedup_pts, &mut dedup_dbl, &mut dedup_inv2y, curve.a, p);
    let mut dedup_dbl_two_y = vec![0u64; dedup_count];
    let mut dedup_dbl_inv2y = vec![0u64; dedup_count];
    for i in 0..dedup_count {
        dedup_dbl_two_y[i] = fp_add(dedup_dbl[i].y, dedup_dbl[i].y, p);
    }
    batch_invert_fast(&dedup_dbl_two_y, &mut dedup_dbl_inv2y, p);

    let mut dedup_max6_z = f64::NEG_INFINITY;
    let mut dedup_x_msb4_z = 0.0;
    for proj_i in 0..6 {
        let us: Vec<u8> = (0..dedup_count)
            .map(|i| eval_projections_with_inv2y(dedup_pts[i], dedup_inv2y[i], curve.a, p)[proj_i])
            .collect();
        let vs: Vec<u8> = (0..dedup_count)
            .map(|i| {
                eval_projections_with_inv2y(dedup_dbl[i], dedup_dbl_inv2y[i], curve.a, p)[proj_i]
            })
            .collect();
        let res = analyze_contingency(&us, &vs, 16, PANEL1A_PERMS, rng);
        if proj_i == 0 {
            dedup_x_msb4_z = res.z_perm;
        }
        if res.z_perm > dedup_max6_z {
            dedup_max6_z = res.z_perm;
        }
    }

    // Arm 4: Z/nZ bounded-wrap positive control `msb4(k)` vs `msb4(2^L k mod n)` across L in {1, 2, 3, 4, 6}
    // on distinct `k` (`dedup_count` distinct elements of `1..=n-1`).
    let zn_ks = sample_distinct_1_to(curve.n - 1, dedup_count, rng);
    let zn_us: Vec<u8> = zn_ks.iter().map(|&k| ((16 * k) / curve.n) as u8).collect();
    let mut zn_mi = [0.0f64; 5];
    let mut zn_z = [0.0f64; 5];
    for (li, &step_l) in DOUBLING_STEPS_L.iter().enumerate() {
        let mult = (1u64 << step_l) % curve.n;
        let zn_vs: Vec<u8> = zn_ks
            .iter()
            .map(|&k| ((16 * ((k * mult) % curve.n)) / curve.n) as u8)
            .collect();
        let res = analyze_contingency(&zn_us, &zn_vs, 16, PANEL1A_PERMS, rng);
        zn_mi[li] = res.mi_bits;
        zn_z[li] = res.z_perm;
    }

    Panel1bAblationCell {
        bits: curve.bits,
        p,
        n: curve.n,
        stream,
        m_eff_kummer: m_eff,
        oversample_ratio_n_over_meff: (PANEL1B_SAMPLES as f64) / (m_eff as f64),
        legacy_with_rep_x_msb4_z_perm: legacy_x_msb4_z,
        legacy_with_rep_max6_z_perm: legacy_max6_z,
        random_bijection_with_rep_z_perm: bij_res.z_perm,
        kummer_dedup_x_msb4_z_perm: dedup_x_msb4_z,
        kummer_dedup_max6_z_perm: dedup_max6_z,
        zn_pos_ctrl_mi_bits_l1_to_6: zn_mi,
        zn_pos_ctrl_z_perm_l1_to_6: zn_z,
    }
}

/// Replay the exact 16-bit `p = 39119` (`p % 4 == 3`) canonical-y `top3x` (`8` bins, `N = 40,000`)
/// structure from `lead_sweep_20261110` (`LEAD-EXO-lossy-object-propagation`), comparing with-replacement
/// vs random bijection vs deduplicated distinct points.
fn run_legacy_p39119_replay() -> Legacy20261110Replay {
    let p = 39_119u64;
    let a = 1u64;
    let b = 7u64; // non-singular: 4 + 27*49 = 1327 != 0 mod 39119
    let mut distinct = Vec::with_capacity(20_000);
    for x in 0..p {
        let r = (((x * x) % p) * x + a * x + b) % p;
        if r == 0 {
            continue;
        }
        let y = fp_pow(r, (p + 1) / 4, p);
        if (y * y) % p == r && y != 0 {
            let lam = (((3 * ((x * x) % p) + a) % p) * fp_inv((2 * y) % p, p)) % p;
            let x2 = (lam * lam + 2 * p - ((2 * x) % p)) % p;
            distinct.push((x, x2));
        }
    }
    let m_pts = distinct.len();
    let mut rng = SplitMix64::new(20_261_110);
    let n_samp = 40_000usize;
    let mut samp_idx = Vec::with_capacity(n_samp);
    for _ in 0..n_samp {
        samp_idx.push(rng.next_bounded(m_pts as u64) as usize);
    }

    let us_rep: Vec<u8> = samp_idx
        .iter()
        .map(|&idx| ((8 * distinct[idx].0) / p) as u8)
        .collect();
    let vs_rep: Vec<u8> = samp_idx
        .iter()
        .map(|&idx| ((8 * distinct[idx].1) / p) as u8)
        .collect();
    let res_rep = analyze_contingency(&us_rep, &vs_rep, 8, 64, &mut rng);

    let mut bij_perm: Vec<usize> = (0..m_pts).collect();
    rng.shuffle(&mut bij_perm);
    let vs_bij: Vec<u8> = samp_idx
        .iter()
        .map(|&idx| ((8 * distinct[bij_perm[idx]].0) / p) as u8)
        .collect();
    let res_bij = analyze_contingency(&us_rep, &vs_bij, 8, 64, &mut rng);

    let us_dedup: Vec<u8> = distinct.iter().map(|&(x, _)| ((8 * x) / p) as u8).collect();
    let vs_dedup: Vec<u8> = distinct
        .iter()
        .map(|&(_, x2)| ((8 * x2) / p) as u8)
        .collect();
    let res_dedup = analyze_contingency(&us_dedup, &vs_dedup, 8, 64, &mut rng);

    Legacy20261110Replay {
        p,
        a,
        b,
        distinct_canonical_pts: m_pts,
        n_samples: n_samp,
        with_rep_top3x_mi_bits: res_rep.mi_bits,
        with_rep_top3x_z_perm: res_rep.z_perm,
        with_rep_random_bij_z_perm: res_bij.z_perm,
        dedup_top3x_mi_bits: res_dedup.mi_bits,
        dedup_top3x_z_perm: res_dedup.z_perm,
    }
}
