#![forbid(unsafe_code)]

use std::time::Instant;

use crate::ec::{generate_curve, Curve};
use crate::lll::{gaussian_heuristic_from_log_det, solve_hnp_kannan_and_babai};
use crate::prng::{center_mod, compute_auc, compute_mi_bc_bits, mod_add, mod_mul, mod_sub, SplitMix64};

#[derive(Clone, Debug)]
pub struct EncodingMetrics {
    pub mean_r_unif: f64,
    pub mean_err_over_gh: f64,
    pub frac_above_gh: f64,
    pub auc: f64,
    pub mi_bc_bits: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub family: &'static str,
    pub p: u64,
    pub order: u64,
    pub targets_3a: usize,
    pub enc1_linear_x: EncodingMetrics,
    pub enc2_mult_lwe: EncodingMetrics,
    pub enc3_add_defect: EncodingMetrics,
    pub trials_3b: usize,
    pub solved_3b: usize,
    pub mean_v1_over_gh_3b: f64,
    pub mean_usvp_gap_3b: f64,
    pub mean_lll_swaps_3b: f64,
    pub mean_wall_us_3b: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Output {
    pub curves: Vec<Curve>,
    pub rows: Vec<Panel3CurveRow>,
    pub total_curves: usize,
    pub total_targets_3a: usize,
    pub enc1_overall: EncodingMetrics,
    pub enc2_overall: EncodingMetrics,
    pub enc3_overall: EncodingMetrics,
    pub enc1_above_gh_count: usize,
    pub enc2_above_gh_count: usize,
    pub enc3_above_gh_count: usize,
    pub total_trials_3b: usize,
    pub total_solved_3b: usize,
    pub curves_solved_3b: usize,
    pub mean_v1_over_gh_3b: f64,
    pub mean_usvp_gap_3b: f64,
    pub mean_gh_over_err_cold: f64,
    pub mem_bytes: usize,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    seed_j0: u64,
    seed_j1728: u64,
    seed_generic: u64,
    seed_3a: u64,
    seed_3b: u64,
    bits_j0: &[u32],
    bits_j1728: &[u32],
    bits_generic: &[u32],
    m_coords: usize,
    targets_per_curve_3a: usize,
    trials_per_curve_3b: usize,
    mi_bins: usize,
) -> Panel3Output {
    let mut rng_j0 = SplitMix64::new(seed_j0);
    let mut rng_j1728 = SplitMix64::new(seed_j1728);
    let mut rng_gen = SplitMix64::new(seed_generic);
    let mut rng_3a = SplitMix64::new(seed_3a);
    let mut rng_3b = SplitMix64::new(seed_3b);

    let mut curves = Vec::with_capacity(bits_j0.len() + bits_j1728.len() + bits_generic.len());
    for &b in bits_j0 {
        curves.push(generate_curve(&mut rng_j0, b, "j0"));
    }
    for &b in bits_j1728 {
        curves.push(generate_curve(&mut rng_j1728, b, "j1728"));
    }
    for &b in bits_generic {
        curves.push(generate_curve(&mut rng_gen, b, "generic"));
    }
    // Sort by (bits, family) for clean tabular reporting.
    curves.sort_by_key(|c| (c.bits, c.family, c.p));

    let mut rows = Vec::with_capacity(curves.len());
    let mf = m_coords as f64;
    let sqrt_m_over_12 = (mf / 12.0).sqrt();

    let mut g_enc1_r = 0.0f64;
    let mut g_enc1_gh = 0.0f64;
    let mut g_enc1_above = 0usize;
    let mut g_enc1_auc_all: Vec<(f64, bool)> = Vec::with_capacity(curves.len() * targets_per_curve_3a);
    let mut g_enc1_mi_all: Vec<(usize, usize)> = Vec::with_capacity(curves.len() * targets_per_curve_3a);

    let mut g_enc2_r = 0.0f64;
    let mut g_enc2_gh = 0.0f64;
    let mut g_enc2_above = 0usize;
    let mut g_enc2_auc_all: Vec<(f64, bool)> = Vec::with_capacity(curves.len() * targets_per_curve_3a);
    let mut g_enc2_mi_all: Vec<(usize, usize)> = Vec::with_capacity(curves.len() * targets_per_curve_3a);

    let mut g_enc3_r = 0.0f64;
    let mut g_enc3_gh = 0.0f64;
    let mut g_enc3_above = 0usize;
    let mut g_enc3_auc_all: Vec<(f64, bool)> = Vec::with_capacity(curves.len() * targets_per_curve_3a);
    let mut g_enc3_mi_all: Vec<(usize, usize)> = Vec::with_capacity(curves.len() * targets_per_curve_3a);

    let mut total_trials_3b = 0usize;
    let mut total_solved_3b = 0usize;
    let mut curves_solved_3b = 0usize;
    let mut sum_v1_gh_3b = 0.0f64;
    let mut sum_gap_3b = 0.0f64;
    let mut sum_gh_over_err_cold = 0.0f64;

    for (idx, curve) in curves.iter().enumerate() {
        let p = curve.p;
        let n = curve.order;
        let pf = p as f64;
        let nf = n as f64;

        // Precompute [i]G for i = 1..=m_coords.
        let mut ig_pts = Vec::with_capacity(m_coords);
        let mut cur = curve.g;
        for _ in 0..m_coords {
            ig_pts.push(cur);
            cur = curve.add(cur, curve.g);
        }
        let x_ig: Vec<u64> = ig_pts.iter().map(|&pt| Curve::x_coord(pt)).collect();

        // Gaussian heuristic of the m-dimensional unscaled rank-1 congruence lattice mod M:
        // det(L) = M^{m-1} => GH(L) = sqrt(m / (2*pi*e)) * M^{(m-1)/m}.
        let gh_n = gaussian_heuristic_from_log_det(m_coords, ((m_coords - 1) as f64) * nf.ln());
        let gh_p = gaussian_heuristic_from_log_det(m_coords, ((m_coords - 1) as f64) * pf.ln());
        let unif_rms_n = sqrt_m_over_12 * nf;
        let unif_rms_p = sqrt_m_over_12 * pf;

        let mut e1_r_sum = 0.0f64;
        let mut e1_gh_sum = 0.0f64;
        let mut e1_above = 0usize;
        let mut e1_auc_vec = Vec::with_capacity(targets_per_curve_3a);
        let mut e1_mi_vec = Vec::with_capacity(targets_per_curve_3a);

        let mut e2_r_sum = 0.0f64;
        let mut e2_gh_sum = 0.0f64;
        let mut e2_above = 0usize;
        let mut e2_auc_vec = Vec::with_capacity(targets_per_curve_3a);
        let mut e2_mi_vec = Vec::with_capacity(targets_per_curve_3a);

        let mut e3_r_sum = 0.0f64;
        let mut e3_gh_sum = 0.0f64;
        let mut e3_above = 0usize;
        let mut e3_auc_vec = Vec::with_capacity(targets_per_curve_3a);
        let mut e3_mi_vec = Vec::with_capacity(targets_per_curve_3a);

        for _ in 0..targets_per_curve_3a {
            let k = rng_3a.next_inclusive(2, n - 2);
            let q_pt = curve.scalar_mul(k, curve.g);
            let xq = Curve::x_coord(q_pt);
            let label = (2 * k) >= n;
            let k_bin = (((k as u128) * (mi_bins as u128)) / (n as u128)) as usize;

            // Compute Q + [i]G for i = 1..m_coords iteratively by adding G!
            let mut sq1 = 0.0f64;
            let mut sq3 = 0.0f64;
            let mut shift_pt = q_pt;
            let mut e1_first = 0u64;
            let mut e3_first = 0u64;
            for (i, &xi_g) in x_ig.iter().enumerate() {
                shift_pt = curve.add(shift_pt, curve.g);
                let x_ki = Curve::x_coord(shift_pt);

                // Encoding 1: x([k+i]G) - a_i * k mod N, a_i = x([i]G) mod N.
                let ai = xi_g % n;
                let prod = mod_mul(ai, k, n);
                let diff1 = mod_sub(x_ki % n, prod, n);
                let c1 = center_mod(diff1, n) as f64;
                sq1 += c1 * c1;
                if i == 0 {
                    e1_first = diff1;
                }

                // Encoding 3: x([k]G) + x([i]G) - x([k+i]G) mod p.
                let sum_x = mod_add(xq, xi_g, p);
                let diff3 = mod_sub(sum_x, x_ki, p);
                let c3 = center_mod(diff3, p) as f64;
                sq3 += c3 * c3;
                if i == 0 {
                    e3_first = diff3;
                }
            }

            // Encoding 2: x([(i+2)]Q) - (i+2)*x(Q) mod p for i = 0..m_coords (multiples 2Q..7Q).
            let mut sq2 = 0.0f64;
            let mut mult_q = q_pt;
            let mut e2_first = 0u64;
            for i in 0..m_coords {
                mult_q = curve.add(mult_q, q_pt);
                let mult_idx = (i + 2) as u64;
                let x_mq = Curve::x_coord(mult_q);
                let lin = mod_mul(mult_idx, xq, p);
                let diff2 = mod_sub(x_mq, lin, p);
                let c2 = center_mod(diff2, p) as f64;
                sq2 += c2 * c2;
                if i == 0 {
                    e2_first = diff2;
                }
            }

            let norm1 = sq1.sqrt();
            let norm2 = sq2.sqrt();
            let norm3 = sq3.sqrt();

            let r1 = norm1 / unif_rms_n;
            let g1 = norm1 / gh_n;
            e1_r_sum += r1;
            e1_gh_sum += g1;
            sum_gh_over_err_cold += gh_n / norm1.max(1.0);
            if norm1 > gh_n {
                e1_above += 1;
            }
            let b1 = (((e1_first as u128) * (mi_bins as u128)) / (n as u128)) as usize;
            e1_auc_vec.push((r1, label));
            e1_mi_vec.push((b1, k_bin));
            g_enc1_auc_all.push((r1, label));
            g_enc1_mi_all.push((b1, k_bin));

            let r2 = norm2 / unif_rms_p;
            let g2 = norm2 / gh_p;
            e2_r_sum += r2;
            e2_gh_sum += g2;
            if norm2 > gh_p {
                e2_above += 1;
            }
            let b2 = (((e2_first as u128) * (mi_bins as u128)) / (p as u128)) as usize;
            e2_auc_vec.push((r2, label));
            e2_mi_vec.push((b2, k_bin));
            g_enc2_auc_all.push((r2, label));
            g_enc2_mi_all.push((b2, k_bin));

            let r3 = norm3 / unif_rms_p;
            let g3 = norm3 / gh_p;
            e3_r_sum += r3;
            e3_gh_sum += g3;
            if norm3 > gh_p {
                e3_above += 1;
            }
            let b3 = (((e3_first as u128) * (mi_bins as u128)) / (p as u128)) as usize;
            e3_auc_vec.push((r3, label));
            e3_mi_vec.push((b3, k_bin));
            g_enc3_auc_all.push((r3, label));
            g_enc3_mi_all.push((b3, k_bin));
        }

        let tf = targets_per_curve_3a as f64;
        g_enc1_r += e1_r_sum;
        g_enc1_gh += e1_gh_sum;
        g_enc1_above += e1_above;
        g_enc2_r += e2_r_sum;
        g_enc2_gh += e2_gh_sum;
        g_enc2_above += e2_above;
        g_enc3_r += e3_r_sum;
        g_enc3_gh += e3_gh_sum;
        g_enc3_above += e3_above;

        let enc1_m = EncodingMetrics {
            mean_r_unif: e1_r_sum / tf,
            mean_err_over_gh: e1_gh_sum / tf,
            frac_above_gh: (e1_above as f64) / tf,
            auc: compute_auc(&e1_auc_vec),
            mi_bc_bits: compute_mi_bc_bits(&e1_mi_vec, mi_bins),
        };
        let enc2_m = EncodingMetrics {
            mean_r_unif: e2_r_sum / tf,
            mean_err_over_gh: e2_gh_sum / tf,
            frac_above_gh: (e2_above as f64) / tf,
            auc: compute_auc(&e2_auc_vec),
            mi_bc_bits: compute_mi_bc_bits(&e2_mi_vec, mi_bins),
        };
        let enc3_m = EncodingMetrics {
            mean_r_unif: e3_r_sum / tf,
            mean_err_over_gh: e3_gh_sum / tf,
            frac_above_gh: (e3_above as f64) / tf,
            auc: compute_auc(&e3_auc_vec),
            mi_bc_bits: compute_mi_bc_bits(&e3_mi_vec, mi_bins),
        };

        // Panel 3B: Live Kannan-LLL & Babai CVP Cold-Lattice Audit (10 targets/curve = 280 trials).
        let mut solved_c = 0usize;
        let mut v1_gh_c = 0.0f64;
        let mut gap_c = 0.0f64;
        let mut swaps_c = 0u64;
        let mut wall_c = 0.0f64;

        for _ in 0..trials_per_curve_3b {
            let k = rng_3b.next_inclusive(2, n - 2);
            let q_pt = curve.scalar_mul(k, curve.g);
            let mut lattice_rows = Vec::with_capacity(m_coords);
            let mut shift_pt = q_pt;
            for &xi_g in &x_ig {
                shift_pt = curve.add(shift_pt, curve.g);
                let x_ki = Curve::x_coord(shift_pt);
                lattice_rows.push((xi_g % n, x_ki % n));
            }
            let t0 = Instant::now();
            let out = solve_hnp_kannan_and_babai(curve, q_pt, &lattice_rows, 1);
            wall_c += t0.elapsed().as_secs_f64() * 1e6;
            total_trials_3b += 1;
            if out.verified {
                solved_c += 1;
                total_solved_3b += 1;
            }
            let r_v1 = out.v1_norm / out.gh_lattice;
            v1_gh_c += r_v1;
            gap_c += out.usvp_gap;
            swaps_c += out.kannan_swaps;
            sum_v1_gh_3b += r_v1;
            sum_gap_3b += out.usvp_gap;
        }
        if solved_c > 0 {
            curves_solved_3b += 1;
        }
        let trf = trials_per_curve_3b as f64;
        rows.push(Panel3CurveRow {
            curve_idx: idx,
            bits: curve.bits,
            family: curve.family,
            p,
            order: n,
            targets_3a: targets_per_curve_3a,
            enc1_linear_x: enc1_m,
            enc2_mult_lwe: enc2_m,
            enc3_add_defect: enc3_m,
            trials_3b: trials_per_curve_3b,
            solved_3b: solved_c,
            mean_v1_over_gh_3b: v1_gh_c / trf,
            mean_usvp_gap_3b: gap_c / trf,
            mean_lll_swaps_3b: (swaps_c as f64) / trf,
            mean_wall_us_3b: wall_c / trf,
        });
    }

    let total_curves = curves.len();
    let total_targets_3a = total_curves * targets_per_curve_3a;
    let tot_f = total_targets_3a as f64;
    let enc1_overall = EncodingMetrics {
        mean_r_unif: g_enc1_r / tot_f,
        mean_err_over_gh: g_enc1_gh / tot_f,
        frac_above_gh: (g_enc1_above as f64) / tot_f,
        auc: compute_auc(&g_enc1_auc_all),
        mi_bc_bits: compute_mi_bc_bits(&g_enc1_mi_all, mi_bins),
    };
    let enc2_overall = EncodingMetrics {
        mean_r_unif: g_enc2_r / tot_f,
        mean_err_over_gh: g_enc2_gh / tot_f,
        frac_above_gh: (g_enc2_above as f64) / tot_f,
        auc: compute_auc(&g_enc2_auc_all),
        mi_bc_bits: compute_mi_bc_bits(&g_enc2_mi_all, mi_bins),
    };
    let enc3_overall = EncodingMetrics {
        mean_r_unif: g_enc3_r / tot_f,
        mean_err_over_gh: g_enc3_gh / tot_f,
        frac_above_gh: (g_enc3_above as f64) / tot_f,
        auc: compute_auc(&g_enc3_auc_all),
        mi_bc_bits: compute_mi_bc_bits(&g_enc3_mi_all, mi_bins),
    };

    let dim = m_coords + 2;
    let mem_bytes = dim * dim * (16 + 16);

    Panel3Output {
        curves,
        rows,
        total_curves,
        total_targets_3a,
        enc1_overall,
        enc2_overall,
        enc3_overall,
        enc1_above_gh_count: g_enc1_above,
        enc2_above_gh_count: g_enc2_above,
        enc3_above_gh_count: g_enc3_above,
        total_trials_3b,
        total_solved_3b,
        curves_solved_3b,
        mean_v1_over_gh_3b: sum_v1_gh_3b / (total_trials_3b as f64),
        mean_usvp_gap_3b: sum_gap_3b / (total_trials_3b as f64),
        mean_gh_over_err_cold: sum_gh_over_err_cold / tot_f,
        mem_bytes,
    }
}
