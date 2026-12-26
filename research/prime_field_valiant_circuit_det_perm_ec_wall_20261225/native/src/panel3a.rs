//! Panel 3A: Exact forward-depth-vs-symbolic-degree explosion (deg([k]P) = k^2 via
//! division polynomials psi_k, phi_k for k=1..16) & exhaustive inverse interpolation /
//! Hankel rank wall on 16 small prime-order curves p in [101, 509].

use crate::ec::{generate_small_prime_order_curves, Point};
use crate::fp::{add_mod, inv_mod, mul_mod, rank_fp, SplitMix64};
use crate::poly::{division_poly_rational_maps, interpolate_fp};
use crate::stats::{ols_fit, OlsFit};

#[derive(Clone, Debug)]
pub struct Panel3ACurveRow {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub m_distinct_x: usize,
    pub div_poly_pairs: usize,
    pub div_poly_deg_exact: usize,
    pub div_poly_gcd_one: usize,
    pub div_poly_eval_exact: usize,
    pub lattes_doubling_degs: Vec<usize>,
    pub interp_exact_points: usize,
    pub interp_degree: usize,
    pub interp_deg_ratio: f64,
    pub hankel_dim: usize,
    pub hankel_inv_rank: usize,
    pub hankel_seq_rank: usize,
    pub hankel_linear_ctrl_rank: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3AOutput {
    pub rows: Vec<Panel3ACurveRow>,
    pub curves_count: usize,
    pub total_div_poly_pairs: usize,
    pub total_div_poly_deg_exact: usize,
    pub total_div_poly_gcd_one: usize,
    pub total_div_poly_eval_exact: usize,
    pub curves_full_interp_deg_ge_m_minus_2: usize,
    pub curves_low_rank_hankel: usize,
    pub curves_full_rank_hankel_inv: usize,
    pub curves_full_rank_hankel_seq: usize,
    pub min_hankel_inv_ratio: f64,
    pub min_hankel_seq_ratio: f64,
    pub max_ctrl_hankel_rank: usize,
    pub interp_deg_ols: OlsFit,
}

fn build_hankel(seq: &[u64], dim: usize) -> Vec<Vec<u64>> {
    let mut mat = vec![vec![0u64; dim]; dim];
    for (i, row) in mat.iter_mut().enumerate().take(dim) {
        row[..dim].copy_from_slice(&seq[i..(i + dim)]);
    }
    mat
}

pub fn run_panel3a(
    p_min: u64,
    p_max: u64,
    num_curves: usize,
    max_k: usize,
    seed: u64,
) -> Panel3AOutput {
    let mut rng = SplitMix64::new(seed);
    let curves = generate_small_prime_order_curves(p_min, p_max, num_curves, &mut rng);

    let mut rows = Vec::with_capacity(curves.len());
    let mut total_pairs = 0usize;
    let mut total_deg_exact = 0usize;
    let mut total_gcd_one = 0usize;
    let mut total_eval_exact = 0usize;
    let mut full_interp_count = 0usize;
    let mut low_rank_count = 0usize;
    let mut full_rank_inv_count = 0usize;
    let mut full_rank_seq_count = 0usize;
    let mut min_inv_ratio = 1.0f64;
    let mut min_seq_ratio = 1.0f64;
    let mut max_ctrl_rank = 0usize;

    for curve in &curves {
        let p = curve.p;
        let Point::Affine { x: xg, .. } = curve.gen else {
            unreachable!()
        };

        // 1. Exact division polynomials phi_k(x) / den_k(x) for k = 1..=max_k
        let maps = division_poly_rational_maps(curve, max_k);
        let mut deg_ok = 0usize;
        let mut gcd_ok = 0usize;
        let mut eval_ok = 0usize;
        let mut lattes_degs = Vec::new();

        for (k, phi_k, den_k) in &maps {
            let dp = phi_k.degree().unwrap_or(0);
            let dd = den_k.degree().unwrap_or(0);
            if dp == k * k && dd == k * k - 1 {
                deg_ok += 1;
            }
            if *k == 1 || *k == 2 || *k == 4 || *k == 8 || *k == 16 {
                lattes_degs.push(dp);
            }
            let g = phi_k.gcd(den_k);
            if g.degree() == Some(0) && g.lead() == 1 {
                gcd_ok += 1;
            }
            let num_val = phi_k.eval(xg);
            let den_val = den_k.eval(xg);
            let inv_den = inv_mod(den_val, p).expect("G has prime order > max_k");
            let x_from_poly = mul_mod(num_val, inv_den, p);
            if let Point::Affine { x: x_ec, .. } = curve.scalar_mul(*k as u64, curve.gen) {
                if x_from_poly == x_ec {
                    eval_ok += 1;
                }
            }
        }

        total_pairs += maps.len();
        total_deg_exact += deg_ok;
        total_gcd_one += gcd_ok;
        total_eval_exact += eval_ok;

        // 2. Exhaustive inverse interpolation DLP_G: x([k]G) |-> k for k = 1..=M, M = (N-1)/2
        let m = ((curve.order - 1) / 2) as usize;
        let mut pairs: Vec<(u64, u64)> = Vec::with_capacity(m);
        let mut forward_x_seq: Vec<u64> = Vec::with_capacity(m);
        let mut cur = curve.gen;
        for k in 1..=m {
            let Point::Affine { x, .. } = cur else {
                unreachable!()
            };
            pairs.push((x, (k as u64) % p));
            forward_x_seq.push(x);
            cur = curve.add(cur, curve.gen);
        }
        // Sort by x for canonical x-ordered inverse map
        pairs.sort_by_key(|&(x, _)| x);
        let xs: Vec<u64> = pairs.iter().map(|&(x, _)| x).collect();
        let ys: Vec<u64> = pairs.iter().map(|&(_, y)| y).collect();

        let inv_poly = interpolate_fp(&xs, &ys, p);
        let interp_deg = inv_poly.degree().unwrap_or(0);
        let mut exact_pts = 0usize;
        for (&x, &y) in xs.iter().zip(ys.iter()) {
            if inv_poly.eval(x) == y {
                exact_pts += 1;
            }
        }
        if interp_deg + 2 >= m {
            full_interp_count += 1;
        }

        // 3. Exact Hankel matrix ranks (L x L, L = floor(M/2))
        let h_dim = m / 2;
        let h_inv_mat = build_hankel(&ys, h_dim);
        let h_inv_rank = rank_fp(&h_inv_mat, p);

        let h_seq_mat = build_hankel(&forward_x_seq, h_dim);
        let h_seq_rank = rank_fp(&h_seq_mat, p);

        // Positive control: additive F_p^+ linear sequence s_t = (a*t + b) mod p has Hankel rank == 2
        let ctrl_seq: Vec<u64> = (0..m)
            .map(|t| add_mod(mul_mod(curve.a, t as u64, p), curve.b, p))
            .collect();
        let h_ctrl_mat = build_hankel(&ctrl_seq, h_dim);
        let h_ctrl_rank = rank_fp(&h_ctrl_mat, p);

        let inv_ratio = (h_inv_rank as f64) / (h_dim as f64);
        let seq_ratio = (h_seq_rank as f64) / (h_dim as f64);
        min_inv_ratio = min_inv_ratio.min(inv_ratio);
        min_seq_ratio = min_seq_ratio.min(seq_ratio);
        max_ctrl_rank = max_ctrl_rank.max(h_ctrl_rank);

        if h_inv_rank == h_dim {
            full_rank_inv_count += 1;
        }
        if h_seq_rank == h_dim {
            full_rank_seq_count += 1;
        }
        if inv_ratio < 0.8 || seq_ratio < 0.8 {
            low_rank_count += 1;
        }

        rows.push(Panel3ACurveRow {
            p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            m_distinct_x: m,
            div_poly_pairs: maps.len(),
            div_poly_deg_exact: deg_ok,
            div_poly_gcd_one: gcd_ok,
            div_poly_eval_exact: eval_ok,
            lattes_doubling_degs: lattes_degs,
            interp_exact_points: exact_pts,
            interp_degree: interp_deg,
            interp_deg_ratio: (interp_deg as f64) / ((m - 1) as f64),
            hankel_dim: h_dim,
            hankel_inv_rank: h_inv_rank,
            hankel_seq_rank: h_seq_rank,
            hankel_linear_ctrl_rank: h_ctrl_rank,
        });
    }

    let log_m: Vec<f64> = rows.iter().map(|r| (r.m_distinct_x as f64).log2()).collect();
    let log_deg: Vec<f64> = rows.iter().map(|r| (r.interp_degree as f64).log2()).collect();

    Panel3AOutput {
        curves_count: rows.len(),
        rows,
        total_div_poly_pairs: total_pairs,
        total_div_poly_deg_exact: total_deg_exact,
        total_div_poly_gcd_one: total_gcd_one,
        total_div_poly_eval_exact: total_eval_exact,
        curves_full_interp_deg_ge_m_minus_2: full_interp_count,
        curves_low_rank_hankel: low_rank_count,
        curves_full_rank_hankel_inv: full_rank_inv_count,
        curves_full_rank_hankel_seq: full_rank_seq_count,
        min_hankel_inv_ratio: min_inv_ratio,
        min_hankel_seq_ratio: min_seq_ratio,
        max_ctrl_hankel_rank: max_ctrl_rank,
        interp_deg_ols: ols_fit(&log_m, &log_deg),
    }
}
