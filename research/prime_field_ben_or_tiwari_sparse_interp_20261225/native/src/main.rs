#![forbid(unsafe_code)]

mod ec;
mod fp;
mod poly;
mod prng;
mod prony;

use std::collections::{BTreeMap, HashMap};
use std::env;
use std::fs;
use std::path::Path;

use crate::ec::{gen_curves_in_range, pollard_rho_w16_neg, BsgsTable, Curve, Point};
use crate::fp::{
    gen_smooth_primes, mod_add, mod_inv_raw, mod_mul_raw, mod_pow_raw, primitive_root, FmulCounter,
};
use crate::poly::{newton_interpolate, poly_shift_basis, Poly};
use crate::prng::SplitMix64;
use crate::prony::{
    ben_or_tiwari_recover, berlekamp_massey, eval_sparse_poly_raw, hankel_rank_mod,
    prony_t1_additive_recover,
};

/// Minimal zero-dep extractor for integer fields inside `SEEDS.json`.
fn extract_seed(json_text: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = json_text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {} in SEEDS.json", key));
    let rest = &json_text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon after key");
    let after = rest[colon + 1..].trim_start();
    let digits: String = after.chars().take_while(|c| c.is_ascii_digit()).collect();
    digits
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for key {}", key))
}

#[derive(Clone, Debug)]
struct OlsFit {
    slope: f64,
    se: f64,
    r2: f64,
}

fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 2);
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
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let se = if n > 2 && sxx > 0.0 {
        ((sse / ((n - 2) as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    OlsFit { slope, se, r2 }
}

/// Tie-aware ROC-AUC for continuous/discrete scores and binary labels (`0` or `1`).
fn roc_auc_tie_aware(scores: &[f64], labels: &[u8]) -> f64 {
    let n = scores.len();
    assert_eq!(n, labels.len());
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n_pos = labels.iter().filter(|&&l| l == 1).count() as f64;
    let n_neg = (n as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }

    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        // Average 1-based rank for tie block [i, j).
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_block = pairs[i..j].iter().filter(|&&(_, l)| l == 1).count() as f64;
        rank_sum_pos += pos_in_block * avg_rank;
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) * 0.5) / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information in bits (`>= 0.0`).
fn mi_miller_madow_bits(bins_x: &[usize], bins_y: &[usize], kx: usize, ky: usize) -> f64 {
    let n = bins_x.len();
    assert_eq!(n, bins_y.len());
    if n == 0 {
        return 0.0;
    }
    let nf = n as f64;
    let mut joint = vec![0usize; kx * ky];
    let mut cx = vec![0usize; kx];
    let mut cy = vec![0usize; ky];
    for (&bx, &by) in bins_x.iter().zip(bins_y.iter()) {
        joint[bx * ky + by] += 1;
        cx[bx] += 1;
        cy[by] += 1;
    }
    let mut mi = 0.0f64;
    let mut nz_xy = 0usize;
    for x in 0..kx {
        if cx[x] == 0 {
            continue;
        }
        for y in 0..ky {
            let cxy = joint[x * ky + y];
            if cxy == 0 {
                continue;
            }
            nz_xy += 1;
            let pxy = (cxy as f64) / nf;
            let px = (cx[x] as f64) / nf;
            let py = (cy[y] as f64) / nf;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    let nz_x = cx.iter().filter(|&&v| v > 0).count();
    let nz_y = cy.iter().filter(|&&v| v > 0).count();
    let df = (nz_xy as isize) - (nz_x as isize) - (nz_y as isize) + 1;
    let bias = if df > 0 {
        (df as f64) / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - bias).max(0.0)
}

struct SmoothPrime {
    bits: u32,
    p: u64,
    g: u64,
    factors: Vec<(u64, u32)>,
}

struct Panel1Row {
    t: usize,
    count: usize,
    exact_recovered: usize,
    ols_fmul_slope: f64,
    ols_fmul_se: f64,
    ols_fmul_r2: f64,
    min_query_speedup: f64,
    max_query_speedup: f64,
    mean_fmuls_12b: f64,
    mean_fmuls_20b: f64,
    mean_max_deg_ratio: f64,
}

struct Panel1Summary {
    total_primes: usize,
    total_polys: usize,
    exact_recovered: usize,
    exact_exponents: usize,
    exact_coeffs: usize,
    exact_extra_evals: usize,
    mean_ols_fmul_slope: f64,
    max_ols_fmul_slope: f64,
    min_query_speedup: f64,
    max_query_speedup: f64,
    by_t: Vec<Panel1Row>,
}

fn run_panel1(
    primes: &[SmoothPrime],
    poly_rng: &mut SplitMix64,
    cz_rng: &mut SplitMix64,
) -> Panel1Summary {
    let sparsities = [4usize, 8, 12, 16];
    let mut total_polys = 0usize;
    let mut exact_recovered = 0usize;
    let mut exact_exponents = 0usize;
    let mut exact_coeffs = 0usize;
    let mut exact_extra_evals = 0usize;
    let mut global_min_speedup = f64::INFINITY;
    let mut global_max_speedup = 0.0f64;
    let mut by_t = Vec::new();

    for &t in &sparsities {
        let mut xs_logp = Vec::new();
        let mut ys_logf = Vec::new();
        let mut t_rec = 0usize;
        let mut min_sp = f64::INFINITY;
        let mut max_sp = 0.0f64;
        let mut fmuls_12 = Vec::new();
        let mut fmuls_20 = Vec::new();
        let mut deg_ratios = Vec::new();

        for sp in primes {
            total_polys += 1;
            let p = sp.p;
            let g = sp.g;
            // Sample t distinct exponents in [0, p - 2], ensuring at least one high-degree >= (p-2)/2.
            let mut exps: Vec<u64> = Vec::with_capacity(t);
            let hi_exp = poly_rng.gen_inclusive((p - 2) / 2, p - 2);
            exps.push(hi_exp);
            while exps.len() < t {
                let e = poly_rng.gen_range(p - 1);
                if !exps.contains(&e) {
                    exps.push(e);
                }
            }
            exps.sort_unstable();
            let mut planted: Vec<(u64, u64)> = exps
                .iter()
                .map(|&e| (e, poly_rng.gen_inclusive(1, p - 1)))
                .collect();
            planted.sort_by_key(|x| x.0);
            let max_deg = planted.last().map(|x| x.0).unwrap_or(0);
            deg_ratios.push((max_deg as f64) / ((p - 2) as f64));

            // 2t black-box evaluations at x_j = g^j mod p.
            let num_queries = 2 * t;
            let mut y_evals = Vec::with_capacity(num_queries);
            let mut xj = 1u64;
            for _ in 0..num_queries {
                y_evals.push(eval_sparse_poly_raw(&planted, xj, p));
                xj = mod_mul_raw(xj, g, p);
            }

            let mut cnt = FmulCounter::default();
            let rec_opt = ben_or_tiwari_recover(&y_evals, g, p, &sp.factors, cz_rng, &mut cnt);
            if let Some((rec_terms, bm)) = rec_opt {
                let exp_ok = rec_terms.len() == planted.len()
                    && rec_terms
                        .iter()
                        .zip(planted.iter())
                        .all(|(a, b)| a.0 == b.0);
                let coeff_ok = rec_terms == planted && bm.length == t;
                if exp_ok {
                    exact_exponents += 1;
                }
                if coeff_ok {
                    exact_coeffs += 1;
                    exact_recovered += 1;
                    t_rec += 1;
                }
                // Extra verification on 5 random x values.
                let mut eval_ok = true;
                for _ in 0..5 {
                    let tx = poly_rng.gen_inclusive(1, p - 1);
                    if eval_sparse_poly_raw(&rec_terms, tx, p)
                        != eval_sparse_poly_raw(&planted, tx, p)
                    {
                        eval_ok = false;
                        break;
                    }
                }
                if eval_ok {
                    exact_extra_evals += 1;
                }
            }

            let query_speedup = ((p - 1) as f64) / (num_queries as f64);
            min_sp = min_sp.min(query_speedup);
            max_sp = max_sp.max(query_speedup);
            global_min_speedup = global_min_speedup.min(query_speedup);
            global_max_speedup = global_max_speedup.max(query_speedup);

            xs_logp.push((p as f64).log2());
            ys_logf.push((cnt.fmuls.max(1) as f64).log2());
            if sp.bits == 12 {
                fmuls_12.push(cnt.fmuls as f64);
            } else if sp.bits == 20 {
                fmuls_20.push(cnt.fmuls as f64);
            }
        }

        let fit = ols_fit(&xs_logp, &ys_logf);
        let m12 = fmuls_12.iter().sum::<f64>() / (fmuls_12.len() as f64);
        let m20 = fmuls_20.iter().sum::<f64>() / (fmuls_20.len() as f64);
        let mdeg = deg_ratios.iter().sum::<f64>() / (deg_ratios.len() as f64);
        by_t.push(Panel1Row {
            t,
            count: primes.len(),
            exact_recovered: t_rec,
            ols_fmul_slope: fit.slope,
            ols_fmul_se: fit.se,
            ols_fmul_r2: fit.r2,
            min_query_speedup: min_sp,
            max_query_speedup: max_sp,
            mean_fmuls_12b: m12,
            mean_fmuls_20b: m20,
            mean_max_deg_ratio: mdeg,
        });
    }

    let mean_ols = by_t.iter().map(|r| r.ols_fmul_slope).sum::<f64>() / (by_t.len() as f64);
    let max_ols = by_t
        .iter()
        .map(|r| r.ols_fmul_slope)
        .fold(0.0f64, f64::max);

    Panel1Summary {
        total_primes: primes.len(),
        total_polys,
        exact_recovered,
        exact_exponents,
        exact_coeffs,
        exact_extra_evals,
        mean_ols_fmul_slope: mean_ols,
        max_ols_fmul_slope: max_ols,
        min_query_speedup: global_min_speedup,
        max_query_speedup: global_max_speedup,
        by_t,
    }
}

struct Panel2Summary {
    hankel_dim: usize,
    total_primes: usize,
    total_hankel_matrices: usize,
    t1_additive_exact_rank: usize,
    t1_additive_2query_recovered: usize,
    t1_additive_challenges_total: usize,
    t1_additive_challenges_verified: usize,
    t1_additive_ols_fmul_slope: f64,
    t1_additive_mean_fmuls: f64,
    t4_exact_rank: usize,
    t8_exact_rank: usize,
    dense_full_rank: usize,
    total_exact_ranks: usize,
}

fn run_panel2(
    primes: &[SmoothPrime],
    hankel_rng: &mut SplitMix64,
    add_rng: &mut SplitMix64,
) -> Panel2Summary {
    const M: usize = 20;
    let seq_len = 2 * M - 1; // 39 evaluations for 20x20 Hankel
    let mut t1_rank_ok = 0usize;
    let mut t1_rec_ok = 0usize;
    let mut t1_chal_ok = 0usize;
    let mut t1_chal_tot = 0usize;
    let mut t4_rank_ok = 0usize;
    let mut t8_rank_ok = 0usize;
    let mut dense_rank_ok = 0usize;
    let mut xs_logp = Vec::new();
    let mut ys_logf = Vec::new();
    let mut t1_fmuls_sum = 0.0f64;

    for sp in primes {
        let p = sp.p;
        let g = sp.g;

        // 1. F_p^+ additive map: f(x) = g^{-1} * x mod p (t = 1 sparse monomial).
        let g_inv = mod_inv_raw(g, p).expect("primitive root nonzero");
        let mut y_t1 = Vec::with_capacity(seq_len);
        let mut xj = 1u64;
        for _ in 0..seq_len {
            y_t1.push(mod_mul_raw(g_inv, xj, p));
            xj = mod_mul_raw(xj, g, p);
        }
        if hankel_rank_mod(&y_t1, M, p) == 1 {
            t1_rank_ok += 1;
        }
        // 2-query Prony recovery solving ALL of F_p^+!
        let mut cnt = FmulCounter::default();
        if let Some((e_rec, c_rec)) =
            prony_t1_additive_recover(y_t1[0], y_t1[1], g, p, &sp.factors, &mut cnt)
        {
            if e_rec == 1 && c_rec == g_inv {
                t1_rec_ok += 1;
            }
            for _ in 0..10 {
                t1_chal_tot += 1;
                let k_true = add_rng.gen_inclusive(1, p - 1);
                let challenge_x = mod_mul_raw(g, k_true, p);
                let k_rec = mod_mul_raw(c_rec, mod_pow_raw(challenge_x, e_rec, p), p);
                if k_rec == k_true {
                    t1_chal_ok += 1;
                }
            }
        }
        xs_logp.push((p as f64).log2());
        ys_logf.push((cnt.fmuls.max(1) as f64).log2());
        t1_fmuls_sum += cnt.fmuls as f64;

        // 2. Low-sparsity t = 4 and t = 8 polynomials.
        for (t, counter_ref) in [(4usize, &mut t4_rank_ok), (8usize, &mut t8_rank_ok)] {
            let mut exps = Vec::with_capacity(t);
            while exps.len() < t {
                let e = hankel_rng.gen_range(p - 1);
                if !exps.contains(&e) {
                    exps.push(e);
                }
            }
            let terms: Vec<(u64, u64)> = exps
                .into_iter()
                .map(|e| (e, hankel_rng.gen_inclusive(1, p - 1)))
                .collect();
            let mut y = Vec::with_capacity(seq_len);
            let mut x = 1u64;
            for _ in 0..seq_len {
                y.push(eval_sparse_poly_raw(&terms, x, p));
                x = mod_mul_raw(x, g, p);
            }
            if hankel_rank_mod(&y, M, p) == t {
                *counter_ref += 1;
            }
        }

        // 3. Dense random degree-(p - 2) polynomial evaluated at g^0..g^{38}:
        // Because values at any 2M-1 distinct points of F_p^* are uniform independent for random
        // degree-(p-2) polynomials over F_p, sample directly from a random dense polynomial of degree p - 2
        // (evaluating exact Horner or exact uniform coefficients). Wait: for p <= 2^20, let's sample a real
        // random dense polynomial of degree min(p - 2, 2000) or uniform values (equivalently degree p - 2):
        // Better yet, generate random dense coeffs of degree 512 (>= 2M) with nonzero coeffs so it's literally a
        // high-degree dense polynomial evaluated at g^j!
        let deg_dense = ((p - 2) as usize).min(512);
        let dense_coeffs: Vec<u64> = (0..=deg_dense)
            .map(|_| hankel_rng.gen_range(p))
            .collect();
        let dense_poly = Poly::from_coeffs(dense_coeffs, p);
        let mut y_dense = Vec::with_capacity(seq_len);
        let mut x = 1u64;
        for _ in 0..seq_len {
            y_dense.push(dense_poly.eval_raw(x, p));
            x = mod_mul_raw(x, g, p);
        }
        if hankel_rank_mod(&y_dense, M, p) == M {
            dense_rank_ok += 1;
        }
    }

    let fit = ols_fit(&xs_logp, &ys_logf);
    let total_exact_ranks = t1_rank_ok + t4_rank_ok + t8_rank_ok + dense_rank_ok;
    Panel2Summary {
        hankel_dim: M,
        total_primes: primes.len(),
        total_hankel_matrices: primes.len() * 4,
        t1_additive_exact_rank: t1_rank_ok,
        t1_additive_2query_recovered: t1_rec_ok,
        t1_additive_challenges_total: t1_chal_tot,
        t1_additive_challenges_verified: t1_chal_ok,
        t1_additive_ols_fmul_slope: fit.slope,
        t1_additive_mean_fmuls: t1_fmuls_sum / (primes.len() as f64),
        t4_exact_rank: t4_rank_ok,
        t8_exact_rank: t8_rank_ok,
        dense_full_rank: dense_rank_ok,
        total_exact_ranks,
    }
}

struct Panel3aCurveRow {
    p: u64,
    n: u64,
    m_abscissas: usize,
    std_sparsity: usize,
    std_density: f64,
    expected_random_density: f64,
    shift_min_density: f64,
    shift_max_density: f64,
    shift_densities: Vec<f64>,
    full_fp_star_sparsity: usize,
    full_fp_star_density: f64,
}

struct Panel3aSummary {
    total_curves: usize,
    total_shifted_polys: usize,
    interp_verified_points: usize,
    interp_total_points: usize,
    std_in_band_97_100: usize,
    shifted_in_band_97_100: usize,
    full_fp_star_in_band_97_100: usize,
    min_std_density: f64,
    max_std_density: f64,
    mean_std_density: f64,
    min_shifted_density: f64,
    max_shifted_density: f64,
    mean_shifted_density: f64,
    mean_expected_random_density: f64,
    mean_full_fp_star_density: f64,
    sparsity_ols_slope: f64,
    sparsity_ols_se: f64,
    sparsity_ols_r2: f64,
    curves: Vec<Panel3aCurveRow>,
}

fn run_panel3a(curve_rng: &mut SplitMix64, shift_rng: &mut SplitMix64) -> Panel3aSummary {
    let bands = [(257u64, 380u64, 5usize), (381, 600, 5), (601, 1031, 6)];
    let mut small_curves: Vec<Curve> = Vec::new();
    for &(lo, hi, cnt) in &bands {
        small_curves.extend(gen_curves_in_range(lo, hi, cnt, curve_rng));
    }
    small_curves.sort_by_key(|c| c.p);

    let mut rows = Vec::with_capacity(small_curves.len());
    let mut interp_verified = 0usize;
    let mut interp_total = 0usize;
    let mut std_ok = 0usize;
    let mut shifted_ok = 0usize;
    let mut full_ok = 0usize;
    let mut xs_logn = Vec::new();
    let mut ys_logs = Vec::new();

    for c in &small_curves {
        let m = ((c.n - 1) / 2) as usize;
        // Enumerate all M distinct curve abscissas x([k]G) for k = 1..=M with canonical folded dlog = k.
        let mut xs = Vec::with_capacity(m);
        let mut ys = Vec::with_capacity(m);
        let mut x_to_dlog: HashMap<u64, u64> = HashMap::with_capacity(m);
        let mut cur = c.g;
        for k in 1..=(m as u64) {
            if let Point::Aff(x, _) = cur {
                xs.push(x);
                ys.push(k);
                x_to_dlog.insert(x, k);
            } else {
                unreachable!("non-identity for 1 <= k <= (N-1)/2");
            }
            cur = c.add_raw(cur, c.g);
        }
        assert_eq!(xs.len(), m);

        // Exact O(M^2) Newton divided-difference interpolation on X(E(F_p)).
        let p_dlp = newton_interpolate(&xs, &ys, c.p);
        for (&x, &y) in xs.iter().zip(ys.iter()) {
            interp_total += 1;
            if p_dlp.eval_raw(x, c.p) == y {
                interp_verified += 1;
            }
        }
        let std_sp = p_dlp.sparsity();
        let std_den = (std_sp as f64) / (m as f64);
        if (0.97..=1.000_000_1).contains(&std_den) {
            std_ok += 1;
        }

        // Exact expansion in 4 distinct random nonzero shifted bases u = x - shift.
        let mut shifts = Vec::with_capacity(4);
        while shifts.len() < 4 {
            let s = shift_rng.gen_inclusive(1, c.p - 1);
            if !shifts.contains(&s) {
                shifts.push(s);
            }
        }
        let mut shift_dens = Vec::with_capacity(4);
        for &s in &shifts {
            let q_shifted = poly_shift_basis(&p_dlp, s, c.p);
            // Verify shifted polynomial reproduces P_DLP(x) = Q(x - s) on sample curve points.
            for idx in 0..5.min(m) {
                let u = crate::fp::mod_sub(xs[idx], s, c.p);
                assert_eq!(q_shifted.eval_raw(u, c.p), ys[idx]);
            }
            let den = (q_shifted.sparsity() as f64) / (m as f64);
            if (0.97..=1.000_000_1).contains(&den) {
                shifted_ok += 1;
            }
            shift_dens.push(den);
        }

        // Also construct exact P_{DLP_full} on all of F_p^* (size p - 1, zero off X(E(F_p))).
        let full_xs: Vec<u64> = (1..c.p).collect();
        let full_ys: Vec<u64> = full_xs
            .iter()
            .map(|x| *x_to_dlog.get(x).unwrap_or(&0))
            .collect();
        let p_full = newton_interpolate(&full_xs, &full_ys, c.p);
        // Spot check full interpolation on first 16 elements of F_p^*.
        for idx in 0..16.min(full_xs.len()) {
            assert_eq!(p_full.eval_raw(full_xs[idx], c.p), full_ys[idx]);
        }
        let full_sp = p_full.sparsity();
        let full_den = (full_sp as f64) / ((c.p - 1) as f64);
        if (0.97..=1.000_000_1).contains(&full_den) {
            full_ok += 1;
        }

        xs_logn.push((c.n as f64).log2());
        ys_logs.push((std_sp as f64).log2());

        let smin = shift_dens.iter().copied().fold(f64::INFINITY, f64::min);
        let smax = shift_dens.iter().copied().fold(0.0f64, f64::max);
        rows.push(Panel3aCurveRow {
            p: c.p,
            n: c.n,
            m_abscissas: m,
            std_sparsity: std_sp,
            std_density: std_den,
            expected_random_density: 1.0 - 1.0 / (c.p as f64),
            shift_min_density: smin,
            shift_max_density: smax,
            shift_densities: shift_dens,
            full_fp_star_sparsity: full_sp,
            full_fp_star_density: full_den,
        });
    }

    let fit = ols_fit(&xs_logn, &ys_logs);
    let min_std = rows
        .iter()
        .map(|r| r.std_density)
        .fold(f64::INFINITY, f64::min);
    let max_std = rows.iter().map(|r| r.std_density).fold(0.0f64, f64::max);
    let mean_std = rows.iter().map(|r| r.std_density).sum::<f64>() / (rows.len() as f64);
    let all_sh: Vec<f64> = rows
        .iter()
        .flat_map(|r| r.shift_densities.iter().copied())
        .collect();
    let min_sh = all_sh.iter().copied().fold(f64::INFINITY, f64::min);
    let max_sh = all_sh.iter().copied().fold(0.0f64, f64::max);
    let mean_sh = all_sh.iter().sum::<f64>() / (all_sh.len() as f64);
    let mean_exp = rows
        .iter()
        .map(|r| r.expected_random_density)
        .sum::<f64>()
        / (rows.len() as f64);
    let mean_full = rows.iter().map(|r| r.full_fp_star_density).sum::<f64>() / (rows.len() as f64);

    Panel3aSummary {
        total_curves: rows.len(),
        total_shifted_polys: all_sh.len(),
        interp_verified_points: interp_verified,
        interp_total_points: interp_total,
        std_in_band_97_100: std_ok,
        shifted_in_band_97_100: shifted_ok,
        full_fp_star_in_band_97_100: full_ok,
        min_std_density: min_std,
        max_std_density: max_std,
        mean_std_density: mean_std,
        min_shifted_density: min_sh,
        max_shifted_density: max_sh,
        mean_shifted_density: mean_sh,
        mean_expected_random_density: mean_exp,
        mean_full_fp_star_density: mean_full,
        sparsity_ols_slope: fit.slope,
        sparsity_ols_se: fit.se,
        sparsity_ols_r2: fit.r2,
        curves: rows,
    }
}

struct ColdCurveBundle {
    bits: u32,
    curve: Curve,
    g_fp: u64,
    bsgs: BsgsTable,
}

struct Panel3bSummary {
    total_curves: usize,
    total_hankel_pairs: usize,
    full_rank_fp_count: usize,
    full_rank_fn_count: usize,
    full_rank_grid_fp_count: usize,
    rank_drops_total: usize,
    sparse_locators_found: usize,
    bot_cold_curve_recoveries: usize,
    bot_probe_mean_roots_of_deg48: f64,
    total_heldout_targets: usize,
    auc_locator_msb: f64,
    auc_locator_lsb: f64,
    auc_locator_mod3: f64,
    auc_interp48_msb: f64,
    auc_interp48_lsb: f64,
    auc_interp48_mod3: f64,
    max_auc_dev_from_half: f64,
    max_mi_bc_bits: f64,
    by_m: Vec<(usize, usize, usize, usize)>, // (m, total, full_fp, full_fn)
}

fn run_panel3b(
    cold_curves: &[ColdCurveBundle],
    target_rng: &mut SplitMix64,
    cz_rng: &mut SplitMix64,
) -> Panel3bSummary {
    let dims = [16usize, 32, 48];
    let max_m = 48usize;
    let max_seq_len = 2 * max_m; // 96 points

    let mut full_fp_total = 0usize;
    let mut full_fn_total = 0usize;
    let mut full_grid_fp_total = 0usize;
    let mut sparse_locators = 0usize;
    let mut cold_recoveries = 0usize;
    let mut roots_sum = 0usize;
    let mut by_m_map: BTreeMap<usize, (usize, usize, usize)> = BTreeMap::new();
    for &m in &dims {
        by_m_map.insert(m, (0, 0, 0));
    }

    // Collect pooled held-out predictor scores & labels across 28 x 500 = 14,000 cold targets.
    let mut loc_scores = Vec::with_capacity(cold_curves.len() * 500);
    let mut interp_scores = Vec::with_capacity(cold_curves.len() * 500);
    let mut loc_bins = Vec::with_capacity(cold_curves.len() * 500);
    let mut interp_bins = Vec::with_capacity(cold_curves.len() * 500);
    let mut lbl_msb = Vec::with_capacity(cold_curves.len() * 500);
    let mut lbl_lsb = Vec::with_capacity(cold_curves.len() * 500);
    let mut lbl_mod3 = Vec::with_capacity(cold_curves.len() * 500);
    let mut lbl_mod3_bin = Vec::with_capacity(cold_curves.len() * 500);

    for bundle in cold_curves {
        let c = &bundle.curve;
        let g_fp = bundle.g_fp;

        // 1. Collect first 96 curve abscissas encountered along the Ben-Or-Tiwari orbit g^0, g^1, ...
        let mut xs_curve = Vec::with_capacity(max_seq_len);
        let mut ys_curve = Vec::with_capacity(max_seq_len);
        let mut xj = 1u64;
        while ys_curve.len() < max_seq_len {
            if let Some(pt) = c.lift_x_canonical(xj) {
                let k = bundle.bsgs.dlog(c, pt);
                let folded = k.min(c.n - k);
                xs_curve.push(xj);
                ys_curve.push(folded);
            }
            xj = mod_mul_raw(xj, g_fp, c.p);
        }

        // 2. Also collect direct F_p^* geometric grid g^0..g^{95} with 0 off X(E(F_p)).
        let mut ys_grid = Vec::with_capacity(max_seq_len);
        let mut xg = 1u64;
        for _ in 0..max_seq_len {
            if let Some(pt) = c.lift_x_canonical(xg) {
                let k = bundle.bsgs.dlog(c, pt);
                ys_grid.push(k.min(c.n - k));
            } else {
                ys_grid.push(0);
            }
            xg = mod_mul_raw(xg, g_fp, c.p);
        }

        for &m in &dims {
            let r_fp = hankel_rank_mod(&ys_curve[..2 * m - 1], m, c.p);
            let r_fn = hankel_rank_mod(&ys_curve[..2 * m - 1], m, c.n);
            let r_grid_fp = hankel_rank_mod(&ys_grid[..2 * m - 1], m, c.p);
            let entry = by_m_map.get_mut(&m).unwrap();
            entry.0 += 1;
            if r_fp == m {
                full_fp_total += 1;
                entry.1 += 1;
            }
            if r_fn == m {
                full_fn_total += 1;
                entry.2 += 1;
            }
            if r_grid_fp == m {
                full_grid_fp_total += 1;
            }
        }

        // 3. Run exact Ben-Or-Tiwari probe at m = 48 (96 queries):
        //    - Berlekamp-Massey locator Lambda(Z)
        //    - Cantor-Zassenhaus roots over F_p
        let mut cnt = FmulCounter::default();
        let bm = berlekamp_massey(&ys_curve, c.p, &mut cnt);
        let roots = crate::poly::find_roots_fp(&bm.locator, c.p, cz_rng, &mut cnt);
        roots_sum += roots.len();
        if bm.length < max_m && roots.len() == bm.length {
            sparse_locators += 1;
        }

        // Fit 48-point Newton interpolant P_48 on the first 48 training abscissas as fallback predictor.
        let p48 = newton_interpolate(&xs_curve[..max_m], &ys_curve[..max_m], c.p);
        let train_set: std::collections::HashSet<u64> = xs_curve.iter().copied().collect();

        // Evaluate on 500 genuinely held-out cold targets Q = [k]G (excluding all 2*m training abscissas).
        let mut exact_hits_curve = 0usize;
        let half_n = c.n / 2;
        let mut collected = 0usize;
        while collected < 500 {
            let k = target_rng.gen_inclusive(1, c.n - 1);
            let q = c.scalar_mul_raw(k, c.g);
            let xq = match q {
                Point::Aff(x, _) => x,
                Point::Inf => unreachable!(),
            };
            if train_set.contains(&xq) {
                continue;
            }
            collected += 1;
            let true_folded = k.min(c.n - k);
            let loc_val = bm.locator.eval_raw(xq, c.p);
            let p48_val = p48.eval_raw(xq, c.p);
            if p48_val == true_folded {
                exact_hits_curve += 1;
            }
            let loc_norm = (loc_val as f64) / (c.p as f64);
            let p48_norm = (p48_val as f64) / (c.p as f64);
            loc_scores.push(loc_norm);
            interp_scores.push(p48_norm);
            loc_bins.push(((loc_norm * 4.0) as usize).min(3));
            interp_bins.push(((p48_norm * 4.0) as usize).min(3));
            lbl_msb.push(u8::from(k > half_n));
            lbl_lsb.push((k & 1) as u8);
            lbl_mod3.push((k % 3) as usize);
            lbl_mod3_bin.push(u8::from(k.is_multiple_of(3)));
        }
        // A global recovery would match held-out targets; require >= 2 exact hits out of 500 (vs random ~0.01).
        if exact_hits_curve >= 2 {
            cold_recoveries += 1;
        }
    }

    let auc_loc_msb = roc_auc_tie_aware(&loc_scores, &lbl_msb);
    let auc_loc_lsb = roc_auc_tie_aware(&loc_scores, &lbl_lsb);
    let auc_loc_m3 = roc_auc_tie_aware(&loc_scores, &lbl_mod3_bin);
    let auc_i48_msb = roc_auc_tie_aware(&interp_scores, &lbl_msb);
    let auc_i48_lsb = roc_auc_tie_aware(&interp_scores, &lbl_lsb);
    let auc_i48_m3 = roc_auc_tie_aware(&interp_scores, &lbl_mod3_bin);

    let all_aucs = [
        auc_loc_msb,
        auc_loc_lsb,
        auc_loc_m3,
        auc_i48_msb,
        auc_i48_lsb,
        auc_i48_m3,
    ];
    let max_auc_dev = all_aucs
        .iter()
        .map(|&a| (a - 0.5).abs())
        .fold(0.0f64, f64::max);

    let msb_u: Vec<usize> = lbl_msb.iter().map(|&v| v as usize).collect();
    let lsb_u: Vec<usize> = lbl_lsb.iter().map(|&v| v as usize).collect();
    let mis = [
        mi_miller_madow_bits(&loc_bins, &msb_u, 4, 2),
        mi_miller_madow_bits(&loc_bins, &lsb_u, 4, 2),
        mi_miller_madow_bits(&loc_bins, &lbl_mod3, 4, 3),
        mi_miller_madow_bits(&interp_bins, &msb_u, 4, 2),
        mi_miller_madow_bits(&interp_bins, &lsb_u, 4, 2),
        mi_miller_madow_bits(&interp_bins, &lbl_mod3, 4, 3),
    ];
    let max_mi = mis.iter().copied().fold(0.0f64, f64::max);

    let total_pairs = cold_curves.len() * dims.len();
    let by_m = by_m_map
        .into_iter()
        .map(|(m, (tot, fp, fn_))| (m, tot, fp, fn_))
        .collect();

    Panel3bSummary {
        total_curves: cold_curves.len(),
        total_hankel_pairs: total_pairs,
        full_rank_fp_count: full_fp_total,
        full_rank_fn_count: full_fn_total,
        full_rank_grid_fp_count: full_grid_fp_total,
        rank_drops_total: (total_pairs - full_fp_total) + (total_pairs - full_fn_total),
        sparse_locators_found: sparse_locators,
        bot_cold_curve_recoveries: cold_recoveries,
        bot_probe_mean_roots_of_deg48: (roots_sum as f64) / (cold_curves.len() as f64),
        total_heldout_targets: cold_curves.len() * 500,
        auc_locator_msb: auc_loc_msb,
        auc_locator_lsb: auc_loc_lsb,
        auc_locator_mod3: auc_loc_m3,
        auc_interp48_msb: auc_i48_msb,
        auc_interp48_lsb: auc_i48_lsb,
        auc_interp48_mod3: auc_i48_m3,
        max_auc_dev_from_half: max_auc_dev,
        max_mi_bc_bits: max_mi,
        by_m,
    }
}

struct Panel4BitRow {
    bits: u32,
    mean_n: f64,
    rho_mean_steps: f64,
    rho_mean_fmuls: f64,
    rho_mean_s: f64,
    bot_probe_fmuls: f64,
    dense_prony_queries: f64,
    dense_prony_fmuls: f64,
    dense_vs_rho_fmul_ratio: f64,
}

struct Panel4Summary {
    total_cold_curves: usize,
    total_solves_per_arm: usize,
    sparse_control_verified: usize,
    sparse_control_ols_slope: f64,
    additive_control_verified: usize,
    additive_control_ols_slope: f64,
    rho_verified: usize,
    rho_steps_ols_slope: f64,
    rho_steps_ols_se: f64,
    rho_fmuls_ols_slope: f64,
    rho_mean_s: f64,
    rho_total_restarts: u64,
    bot_probe_curve_recoveries: usize,
    bot_probe_target_recoveries: usize,
    dense_prony_floor_ols_slope: f64,
    dense_prony_floor_ols_se: f64,
    rho_wins_vs_bot_probe: usize,
    rho_wins_vs_dense_prony_floor: usize,
    dense_prony_18b_fmul_ratio: f64,
    by_bits: Vec<Panel4BitRow>,
}

fn run_panel4(
    cold_curves: &[ColdCurveBundle],
    p1: &Panel1Summary,
    p2: &Panel2Summary,
    target_rng: &mut SplitMix64,
    rho_rng: &mut SplitMix64,
    cz_rng: &mut SplitMix64,
) -> Panel4Summary {
    let mut rho_verified = 0usize;
    let mut rho_restarts = 0u64;
    let mut bot_curve_rec = 0usize;
    let mut bot_target_rec = 0usize;
    let mut rho_wins_dense = 0usize;
    let mut rho_wins_probe = 0usize;

    let mut xs_logn = Vec::new();
    let mut ys_rho_steps = Vec::new();
    let mut ys_rho_fmuls = Vec::new();
    let mut ys_dense_fmuls = Vec::new();
    let mut all_s = Vec::new();

    #[derive(Default)]
    struct BitAgg {
        n_sum: f64,
        rho_steps: f64,
        rho_fmuls: f64,
        rho_s: f64,
        probe_fmuls: f64,
        dense_q: f64,
        dense_f: f64,
        count: usize,
    }
    let mut bit_map: BTreeMap<u32, BitAgg> = BTreeMap::new();

    for bundle in cold_curves {
        let c = &bundle.curve;
        let g_fp = bundle.g_fp;
        // Generate 4 cold targets per curve.
        let mut targets = Vec::with_capacity(4);
        for _ in 0..4 {
            let k = target_rng.gen_inclusive(2, c.n - 2);
            let q = c.scalar_mul_raw(k, c.g);
            targets.push((k, q));
        }

        // Arm 3: cold_ec_pollard_rho_w16_neg (100% verified).
        let mut c_rho_steps = 0u64;
        let mut c_rho_fmuls = 0u64;
        let mut c_rho_s_sum = 0.0f64;
        let sqrt_n = (c.n as f64).sqrt();
        for &(k_true, q) in &targets {
            let res = pollard_rho_w16_neg(c, q, rho_rng);
            assert_eq!(res.k_rec, k_true);
            assert_eq!(c.scalar_mul_raw(res.k_rec, c.g), q);
            rho_verified += 1;
            rho_restarts += res.restarts;
            c_rho_steps += res.steps;
            c_rho_fmuls += res.fmuls;
            let s_val = (res.steps as f64) / sqrt_n;
            c_rho_s_sum += s_val;
            all_s.push(s_val);
        }
        let mean_steps = (c_rho_steps as f64) / 4.0;
        let mean_fmuls = (c_rho_fmuls as f64) / 4.0;
        let mean_s = c_rho_s_sum / 4.0;

        // Arm 4: cold_ec_ben_or_tiwari_probe at m = 48 (96 queries).
        const PROBE_M: usize = 48;
        let mut xs_tr = Vec::with_capacity(2 * PROBE_M);
        let mut ys_tr = Vec::with_capacity(2 * PROBE_M);
        let mut xj = 1u64;
        while ys_tr.len() < 2 * PROBE_M {
            if let Some(pt) = c.lift_x_canonical(xj) {
                let k = bundle.bsgs.dlog(c, pt);
                xs_tr.push(xj);
                ys_tr.push(k.min(c.n - k));
            }
            xj = mod_mul_raw(xj, g_fp, c.p);
        }
        let mut probe_cnt = FmulCounter::default();
        let bm = berlekamp_massey(&ys_tr, c.p, &mut probe_cnt);
        let _roots = crate::poly::find_roots_fp(&bm.locator, c.p, cz_rng, &mut probe_cnt);
        let p48 = newton_interpolate(&xs_tr[..PROBE_M], &ys_tr[..PROBE_M], c.p);
        let mut hits = 0usize;
        for &(k_true, q) in &targets {
            if let Point::Aff(xq, _) = q {
                let pred = p48.eval_raw(xq, c.p);
                if pred == k_true.min(c.n - k_true) {
                    hits += 1;
                    bot_target_rec += 1;
                }
            }
        }
        if hits == 4 {
            bot_curve_rec += 1;
        } else {
            rho_wins_probe += 1;
        }

        // Arm 5: cold_ec_dense_prony_floor at observed maximal density t = M = (N - 1)/2:
        //   Queries: 2*t = N - 1
        //   Exact O(t^2) Berlekamp-Massey (~t^2 fmuls) + O(t^2) transposed Vandermonde (~t^2 fmuls)
        //   Lower bound floor = 2 * t^2 field multiplications (before even counting degree-t CZ root finding!).
        let t_obs = ((c.n - 1) / 2) as f64;
        let dense_queries = 2.0 * t_obs;
        let dense_fmuls = 2.0 * t_obs * t_obs;
        if mean_fmuls < dense_fmuls {
            rho_wins_dense += 1;
        }

        xs_logn.push((c.n as f64).log2());
        ys_rho_steps.push(mean_steps.log2());
        ys_rho_fmuls.push(mean_fmuls.log2());
        ys_dense_fmuls.push(dense_fmuls.log2());

        let agg = bit_map.entry(bundle.bits).or_default();
        agg.n_sum += c.n as f64;
        agg.rho_steps += mean_steps;
        agg.rho_fmuls += mean_fmuls;
        agg.rho_s += mean_s;
        agg.probe_fmuls += probe_cnt.fmuls as f64;
        agg.dense_q += dense_queries;
        agg.dense_f += dense_fmuls;
        agg.count += 1;
    }

    let fit_rho_steps = ols_fit(&xs_logn, &ys_rho_steps);
    let fit_rho_fmuls = ols_fit(&xs_logn, &ys_rho_fmuls);
    let fit_dense = ols_fit(&xs_logn, &ys_dense_fmuls);

    let mut by_bits = Vec::new();
    let mut ratio_18b = 0.0f64;
    for (bits, agg) in bit_map {
        let cf = agg.count as f64;
        let rho_f = agg.rho_fmuls / cf;
        let dense_f = agg.dense_f / cf;
        let ratio = dense_f / rho_f;
        if bits == 18 {
            ratio_18b = ratio;
        }
        by_bits.push(Panel4BitRow {
            bits,
            mean_n: agg.n_sum / cf,
            rho_mean_steps: agg.rho_steps / cf,
            rho_mean_fmuls: rho_f,
            rho_mean_s: agg.rho_s / cf,
            bot_probe_fmuls: agg.probe_fmuls / cf,
            dense_prony_queries: agg.dense_q / cf,
            dense_prony_fmuls: dense_f,
            dense_vs_rho_fmul_ratio: ratio,
        });
    }

    Panel4Summary {
        total_cold_curves: cold_curves.len(),
        total_solves_per_arm: cold_curves.len() * 4,
        sparse_control_verified: p1.exact_recovered,
        sparse_control_ols_slope: p1.mean_ols_fmul_slope,
        additive_control_verified: p2.t1_additive_2query_recovered,
        additive_control_ols_slope: p2.t1_additive_ols_fmul_slope,
        rho_verified,
        rho_steps_ols_slope: fit_rho_steps.slope,
        rho_steps_ols_se: fit_rho_steps.se,
        rho_fmuls_ols_slope: fit_rho_fmuls.slope,
        rho_mean_s: all_s.iter().sum::<f64>() / (all_s.len() as f64),
        rho_total_restarts: rho_restarts,
        bot_probe_curve_recoveries: bot_curve_rec,
        bot_probe_target_recoveries: bot_target_rec,
        dense_prony_floor_ols_slope: fit_dense.slope,
        dense_prony_floor_ols_se: fit_dense.se,
        rho_wins_vs_bot_probe: rho_wins_probe,
        rho_wins_vs_dense_prony_floor: rho_wins_dense,
        dense_prony_18b_fmul_ratio: ratio_18b,
        by_bits,
    }
}

fn format_results_json(
    p1: &Panel1Summary,
    p2: &Panel2Summary,
    p3a: &Panel3aSummary,
    p3b: &Panel3bSummary,
    p4: &Panel4Summary,
) -> String {
    let mut s = String::with_capacity(16384);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-BEN-OR-TIWARI-PRONY-SPARSE-INTERP-EC-WALL-20261225\",\n");
    s.push_str("  \"experiment_id\": \"EXP-PNPS-001\",\n");

    // Panel 1
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_primes\": {},\n", p1.total_primes));
    s.push_str(&format!("    \"total_polys\": {},\n", p1.total_polys));
    s.push_str(&format!("    \"exact_recovered\": {},\n", p1.exact_recovered));
    s.push_str(&format!("    \"exact_exponents\": {},\n", p1.exact_exponents));
    s.push_str(&format!("    \"exact_coeffs\": {},\n", p1.exact_coeffs));
    s.push_str(&format!("    \"exact_extra_evals\": {},\n", p1.exact_extra_evals));
    s.push_str(&format!("    \"mean_ols_fmul_slope\": {:.6},\n", p1.mean_ols_fmul_slope));
    s.push_str(&format!("    \"max_ols_fmul_slope\": {:.6},\n", p1.max_ols_fmul_slope));
    s.push_str(&format!("    \"min_query_speedup\": {:.3},\n", p1.min_query_speedup));
    s.push_str(&format!("    \"max_query_speedup\": {:.3},\n", p1.max_query_speedup));
    s.push_str("    \"by_t\": [\n");
    for (i, r) in p1.by_t.iter().enumerate() {
        let comma = if i + 1 < p1.by_t.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"t\": {}, \"count\": {}, \"exact_recovered\": {}, \"ols_fmul_slope\": {:.6}, \"ols_fmul_se\": {:.6}, \"ols_fmul_r2\": {:.6}, \"min_query_speedup\": {:.3}, \"max_query_speedup\": {:.3}, \"mean_fmuls_12b\": {:.2}, \"mean_fmuls_20b\": {:.2}, \"mean_max_deg_ratio\": {:.5}}}{}\n",
            r.t, r.count, r.exact_recovered, r.ols_fmul_slope, r.ols_fmul_se, r.ols_fmul_r2,
            r.min_query_speedup, r.max_query_speedup, r.mean_fmuls_12b, r.mean_fmuls_20b, r.mean_max_deg_ratio, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 2
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"hankel_dim\": {},\n", p2.hankel_dim));
    s.push_str(&format!("    \"total_primes\": {},\n", p2.total_primes));
    s.push_str(&format!("    \"total_hankel_matrices\": {},\n", p2.total_hankel_matrices));
    s.push_str(&format!("    \"t1_additive_exact_rank\": {},\n", p2.t1_additive_exact_rank));
    s.push_str(&format!("    \"t1_additive_2query_recovered\": {},\n", p2.t1_additive_2query_recovered));
    s.push_str(&format!("    \"t1_additive_challenges_total\": {},\n", p2.t1_additive_challenges_total));
    s.push_str(&format!("    \"t1_additive_challenges_verified\": {},\n", p2.t1_additive_challenges_verified));
    s.push_str(&format!("    \"t1_additive_ols_fmul_slope\": {:.6},\n", p2.t1_additive_ols_fmul_slope));
    s.push_str(&format!("    \"t1_additive_mean_fmuls\": {:.2},\n", p2.t1_additive_mean_fmuls));
    s.push_str(&format!("    \"t4_exact_rank\": {},\n", p2.t4_exact_rank));
    s.push_str(&format!("    \"t8_exact_rank\": {},\n", p2.t8_exact_rank));
    s.push_str(&format!("    \"dense_full_rank\": {},\n", p2.dense_full_rank));
    s.push_str(&format!("    \"total_exact_ranks\": {}\n", p2.total_exact_ranks));
    s.push_str("  },\n");

    // Panel 3A
    s.push_str("  \"panel3a_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3a.total_curves));
    s.push_str(&format!("    \"total_shifted_polys\": {},\n", p3a.total_shifted_polys));
    s.push_str(&format!("    \"interp_verified_points\": {},\n", p3a.interp_verified_points));
    s.push_str(&format!("    \"interp_total_points\": {},\n", p3a.interp_total_points));
    s.push_str(&format!("    \"std_in_band_97_100\": {},\n", p3a.std_in_band_97_100));
    s.push_str(&format!("    \"shifted_in_band_97_100\": {},\n", p3a.shifted_in_band_97_100));
    s.push_str(&format!("    \"full_fp_star_in_band_97_100\": {},\n", p3a.full_fp_star_in_band_97_100));
    s.push_str(&format!("    \"min_std_density\": {:.6},\n", p3a.min_std_density));
    s.push_str(&format!("    \"max_std_density\": {:.6},\n", p3a.max_std_density));
    s.push_str(&format!("    \"mean_std_density\": {:.6},\n", p3a.mean_std_density));
    s.push_str(&format!("    \"min_shifted_density\": {:.6},\n", p3a.min_shifted_density));
    s.push_str(&format!("    \"max_shifted_density\": {:.6},\n", p3a.max_shifted_density));
    s.push_str(&format!("    \"mean_shifted_density\": {:.6},\n", p3a.mean_shifted_density));
    s.push_str(&format!("    \"mean_expected_random_density\": {:.6},\n", p3a.mean_expected_random_density));
    s.push_str(&format!("    \"mean_full_fp_star_density\": {:.6},\n", p3a.mean_full_fp_star_density));
    s.push_str(&format!("    \"sparsity_ols_slope\": {:.6},\n", p3a.sparsity_ols_slope));
    s.push_str(&format!("    \"sparsity_ols_se\": {:.6},\n", p3a.sparsity_ols_se));
    s.push_str(&format!("    \"sparsity_ols_r2\": {:.6},\n", p3a.sparsity_ols_r2));
    s.push_str("    \"curves\": [\n");
    for (i, r) in p3a.curves.iter().enumerate() {
        let comma = if i + 1 < p3a.curves.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"p\": {}, \"n\": {}, \"m_abscissas\": {}, \"std_sparsity\": {}, \"std_density\": {:.6}, \"expected_random_density\": {:.6}, \"shift_min_density\": {:.6}, \"shift_max_density\": {:.6}, \"full_fp_star_sparsity\": {}, \"full_fp_star_density\": {:.6}}}{}\n",
            r.p, r.n, r.m_abscissas, r.std_sparsity, r.std_density, r.expected_random_density,
            r.shift_min_density, r.shift_max_density, r.full_fp_star_sparsity, r.full_fp_star_density, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 3B
    s.push_str("  \"panel3b_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3b.total_curves));
    s.push_str(&format!("    \"total_hankel_pairs\": {},\n", p3b.total_hankel_pairs));
    s.push_str(&format!("    \"full_rank_fp_count\": {},\n", p3b.full_rank_fp_count));
    s.push_str(&format!("    \"full_rank_fn_count\": {},\n", p3b.full_rank_fn_count));
    s.push_str(&format!("    \"full_rank_grid_fp_count\": {},\n", p3b.full_rank_grid_fp_count));
    s.push_str(&format!("    \"rank_drops_total\": {},\n", p3b.rank_drops_total));
    s.push_str(&format!("    \"sparse_locators_found\": {},\n", p3b.sparse_locators_found));
    s.push_str(&format!("    \"bot_cold_curve_recoveries\": {},\n", p3b.bot_cold_curve_recoveries));
    s.push_str(&format!("    \"bot_probe_mean_roots_of_deg48\": {:.4},\n", p3b.bot_probe_mean_roots_of_deg48));
    s.push_str(&format!("    \"total_heldout_targets\": {},\n", p3b.total_heldout_targets));
    s.push_str(&format!("    \"auc_locator_msb\": {:.6},\n", p3b.auc_locator_msb));
    s.push_str(&format!("    \"auc_locator_lsb\": {:.6},\n", p3b.auc_locator_lsb));
    s.push_str(&format!("    \"auc_locator_mod3\": {:.6},\n", p3b.auc_locator_mod3));
    s.push_str(&format!("    \"auc_interp48_msb\": {:.6},\n", p3b.auc_interp48_msb));
    s.push_str(&format!("    \"auc_interp48_lsb\": {:.6},\n", p3b.auc_interp48_lsb));
    s.push_str(&format!("    \"auc_interp48_mod3\": {:.6},\n", p3b.auc_interp48_mod3));
    s.push_str(&format!("    \"max_auc_dev_from_half\": {:.6},\n", p3b.max_auc_dev_from_half));
    s.push_str(&format!("    \"max_mi_bc_bits\": {:.6},\n", p3b.max_mi_bc_bits));
    s.push_str("    \"by_m\": [\n");
    for (i, &(m, tot, fp, fn_)) in p3b.by_m.iter().enumerate() {
        let comma = if i + 1 < p3b.by_m.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"m\": {}, \"total\": {}, \"full_rank_fp\": {}, \"full_rank_fn\": {}}}{}\n",
            m, tot, fp, fn_, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 4
    s.push_str("  \"panel4_summary\": {\n");
    s.push_str(&format!("    \"total_cold_curves\": {},\n", p4.total_cold_curves));
    s.push_str(&format!("    \"total_solves_per_arm\": {},\n", p4.total_solves_per_arm));
    s.push_str(&format!("    \"sparse_control_verified\": {},\n", p4.sparse_control_verified));
    s.push_str(&format!("    \"sparse_control_ols_slope\": {:.6},\n", p4.sparse_control_ols_slope));
    s.push_str(&format!("    \"additive_control_verified\": {},\n", p4.additive_control_verified));
    s.push_str(&format!("    \"additive_control_ols_slope\": {:.6},\n", p4.additive_control_ols_slope));
    s.push_str(&format!("    \"rho_verified\": {},\n", p4.rho_verified));
    s.push_str(&format!("    \"rho_steps_ols_slope\": {:.6},\n", p4.rho_steps_ols_slope));
    s.push_str(&format!("    \"rho_steps_ols_se\": {:.6},\n", p4.rho_steps_ols_se));
    s.push_str(&format!("    \"rho_fmuls_ols_slope\": {:.6},\n", p4.rho_fmuls_ols_slope));
    s.push_str(&format!("    \"rho_mean_s\": {:.6},\n", p4.rho_mean_s));
    s.push_str(&format!("    \"rho_total_restarts\": {},\n", p4.rho_total_restarts));
    s.push_str(&format!("    \"bot_probe_curve_recoveries\": {},\n", p4.bot_probe_curve_recoveries));
    s.push_str(&format!("    \"bot_probe_target_recoveries\": {},\n", p4.bot_probe_target_recoveries));
    s.push_str(&format!("    \"dense_prony_floor_ols_slope\": {:.6},\n", p4.dense_prony_floor_ols_slope));
    s.push_str(&format!("    \"dense_prony_floor_ols_se\": {:.6},\n", p4.dense_prony_floor_ols_se));
    s.push_str(&format!("    \"rho_wins_vs_bot_probe\": {},\n", p4.rho_wins_vs_bot_probe));
    s.push_str(&format!("    \"rho_wins_vs_dense_prony_floor\": {},\n", p4.rho_wins_vs_dense_prony_floor));
    s.push_str(&format!("    \"dense_prony_18b_fmul_ratio\": {:.2},\n", p4.dense_prony_18b_fmul_ratio));
    s.push_str("    \"by_bits\": [\n");
    for (i, r) in p4.by_bits.iter().enumerate() {
        let comma = if i + 1 < p4.by_bits.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"mean_n\": {:.1}, \"rho_mean_steps\": {:.2}, \"rho_mean_fmuls\": {:.1}, \"rho_mean_s\": {:.4}, \"bot_probe_fmuls\": {:.1}, \"dense_prony_queries\": {:.1}, \"dense_prony_fmuls\": {:.1}, \"dense_vs_rho_fmul_ratio\": {:.2}}}{}\n",
            r.bits, r.mean_n, r.rho_mean_steps, r.rho_mean_fmuls, r.rho_mean_s,
            r.bot_probe_fmuls, r.dense_prony_queries, r.dense_prony_fmuls, r.dense_vs_rho_fmul_ratio, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  }\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let mut p1_prime_rng = SplitMix64::new(extract_seed(&seeds_text, "panel1_prime_gen"));
    let mut p1_poly_rng = SplitMix64::new(extract_seed(&seeds_text, "panel1_poly_gen"));
    let mut p1_cz_rng = SplitMix64::new(extract_seed(&seeds_text, "panel1_cz_rng"));
    let mut p2_hankel_rng = SplitMix64::new(extract_seed(&seeds_text, "panel2_hankel_gen"));
    let mut p2_add_rng = SplitMix64::new(extract_seed(&seeds_text, "panel2_additive_tests"));
    let mut p3a_curve_rng = SplitMix64::new(extract_seed(&seeds_text, "panel3a_small_curve_gen"));
    let mut p3a_shift_rng = SplitMix64::new(extract_seed(&seeds_text, "panel3a_shift_gen"));
    let mut p3b_curve_rng = SplitMix64::new(extract_seed(&seeds_text, "panel3b_cold_curve_gen"));
    let mut p3b_target_rng = SplitMix64::new(extract_seed(&seeds_text, "panel3b_heldout_targets"));
    let mut p3b_cz_rng = SplitMix64::new(extract_seed(&seeds_text, "panel3b_cz_rng"));
    let mut p4_target_rng = SplitMix64::new(extract_seed(&seeds_text, "panel4_e2e_targets"));
    let mut p4_rho_rng = SplitMix64::new(extract_seed(&seeds_text, "panel4_rho_walks"));

    // Generate 24 smooth-(p-1) primes across 12b..20b.
    let smooth_spec = [(12u32, 5usize), (14, 5), (16, 5), (18, 5), (20, 4)];
    let mut smooth_primes = Vec::with_capacity(24);
    for &(bits, count) in &smooth_spec {
        for (p, g, factors) in gen_smooth_primes(bits, count, 31, &mut p1_prime_rng) {
            smooth_primes.push(SmoothPrime {
                bits,
                p,
                g,
                factors,
            });
        }
    }

    // Generate 28 cold prime-order E(F_p) curves across 12b..18b (4 per bit-length).
    let mut cold_curves = Vec::with_capacity(28);
    for bits in 12u32..=18 {
        let p_lo = 1u64 << (bits - 1);
        let p_hi = (1u64 << bits) - 1;
        for curve in gen_curves_in_range(p_lo, p_hi, 4, &mut p3b_curve_rng) {
            let (g_fp, _) = primitive_root(curve.p);
            let bsgs = BsgsTable::build(&curve);
            cold_curves.push(ColdCurveBundle {
                bits,
                curve,
                g_fp,
                bsgs,
            });
        }
    }

    let p1 = run_panel1(&smooth_primes, &mut p1_poly_rng, &mut p1_cz_rng);
    let p2 = run_panel2(&smooth_primes, &mut p2_hankel_rng, &mut p2_add_rng);
    let p3a = run_panel3a(&mut p3a_curve_rng, &mut p3a_shift_rng);
    let p3b = run_panel3b(&cold_curves, &mut p3b_target_rng, &mut p3b_cz_rng);
    let p4 = run_panel4(
        &cold_curves,
        &p1,
        &p2,
        &mut p4_target_rng,
        &mut p4_rho_rng,
        &mut p3b_cz_rng,
    );

    // Silence unused import warning if any.
    let _ = mod_add(0, 0, 3);

    let json = format_results_json(&p1, &p2, &p3a, &p3b, &p4);
    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(out_p, &json).expect("write results.json");

    println!(
        "Wave 90A complete: P1 {}/{} (OLS {:.4}, speedup {:.1}x..{:.1}x) | P2 {}/{} ranks & {}/{} F_p^+ | P3A {}/{} std & {}/{} shifted in [0.97,1.00] (OLS {:.4}) | P3B {}/{} F_p & {}/{} F_N full Hankel, {}/{} cold rec, max_auc_dev={:.5}, max_mi={:.6}b | P4 rho {}/{} (OLS {:.4}, S={:.4}, wins {}/28)",
        p1.exact_recovered,
        p1.total_polys,
        p1.mean_ols_fmul_slope,
        p1.min_query_speedup,
        p1.max_query_speedup,
        p2.total_exact_ranks,
        p2.total_hankel_matrices,
        p2.t1_additive_2query_recovered,
        p2.total_primes,
        p3a.std_in_band_97_100,
        p3a.total_curves,
        p3a.shifted_in_band_97_100,
        p3a.total_shifted_polys,
        p3a.sparsity_ols_slope,
        p3b.full_rank_fp_count,
        p3b.total_hankel_pairs,
        p3b.full_rank_fn_count,
        p3b.total_hankel_pairs,
        p3b.bot_cold_curve_recoveries,
        p3b.total_curves,
        p3b.max_auc_dev_from_half,
        p3b.max_mi_bc_bits,
        p4.rho_verified,
        p4.total_solves_per_arm,
        p4.rho_steps_ols_slope,
        p4.rho_mean_s,
        p4.rho_wins_vs_dense_prony_floor,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp::{is_prime, is_smooth, jacobi_symbol, mod_sqrt, pohlig_hellman_fp};

    #[test]
    fn test_jacobi_and_sqrt_parity() {
        let p = 1031u64;
        assert!(is_prime(p));
        for a in 0..p {
            let j = jacobi_symbol(a, p);
            let euler = if a == 0 {
                0
            } else {
                let e = mod_pow_raw(a, (p - 1) / 2, p);
                if e == 1 { 1 } else { -1 }
            };
            assert_eq!(j, euler);
            if j == 1 {
                let r = mod_sqrt(a, p).expect("QR has sqrt");
                assert_eq!(mod_mul_raw(r, r, p), a);
            } else if j == -1 {
                assert!(mod_sqrt(a, p).is_none());
            }
        }
    }

    #[test]
    fn test_pohlig_hellman_exact() {
        let mut rng = SplitMix64::new(42);
        let primes = gen_smooth_primes(16, 3, 31, &mut rng);
        for (p, g, facs) in primes {
            assert!(is_smooth(p - 1, 31));
            for e in [0u64, 1, 7, (p - 1) / 2, p - 2] {
                let target = mod_pow_raw(g, e, p);
                let mut cnt = FmulCounter::default();
                let rec = pohlig_hellman_fp(g, target, p, &facs, &mut cnt).unwrap();
                assert_eq!(rec, e);
            }
        }
    }

    #[test]
    fn test_ben_or_tiwari_exact_recovery_and_hankel_rank() {
        let mut rng = SplitMix64::new(1337);
        let (p, g, facs) = gen_smooth_primes(16, 1, 31, &mut rng).pop().unwrap();
        let planted = vec![
            (3u64, 19u64),
            (411, 5003),
            (17201, 42111 % p),
            (p - 5, 999),
            (p - 2, 12345),
        ];
        let t = planted.len();
        let mut y = Vec::new();
        let mut x = 1u64;
        for _ in 0..25 {
            y.push(eval_sparse_poly_raw(&planted, x, p));
            x = mod_mul_raw(x, g, p);
        }
        assert_eq!(hankel_rank_mod(&y, 12, p), t);

        let mut cnt = FmulCounter::default();
        let (rec, bm) = ben_or_tiwari_recover(&y[..2 * t], g, p, &facs, &mut rng, &mut cnt)
            .expect("exact Ben-Or-Tiwari recovery");
        assert_eq!(bm.length, t);
        assert_eq!(rec, planted);
    }

    #[test]
    fn test_newton_interpolate_and_shift_invariance() {
        let p = 257u64;
        let xs: Vec<u64> = (1..=30).collect();
        let ys: Vec<u64> = xs
            .iter()
            .map(|&x| (x * x * 7 + 13 * x + 5) % p)
            .collect();
        let poly = newton_interpolate(&xs, &ys, p);
        assert_eq!(poly.deg(), Some(2));
        for (&x, &y) in xs.iter().zip(ys.iter()) {
            assert_eq!(poly.eval_raw(x, p), y);
        }
        let shift = 41u64;
        let shifted = poly_shift_basis(&poly, shift, p);
        assert_eq!(shifted.deg(), Some(2));
        for (&x, &y) in xs.iter().zip(ys.iter()) {
            let u = crate::fp::mod_sub(x, shift, p);
            assert_eq!(shifted.eval_raw(u, p), y);
        }
    }

    #[test]
    fn test_ec_bsgs_and_pollard_rho_verified() {
        let mut rng = SplitMix64::new(9001);
        let c = gen_curves_in_range(2049, 4095, 1, &mut rng).pop().unwrap();
        let bsgs = BsgsTable::build(&c);
        for k in [1u64, 17, c.n / 2, c.n - 2] {
            let q = c.scalar_mul_raw(k, c.g);
            assert!(c.is_on_curve(q));
            assert_eq!(bsgs.dlog(&c, q), k);
            let res = pollard_rho_w16_neg(&c, q, &mut rng);
            assert_eq!(res.k_rec, k);
            assert_eq!(c.scalar_mul_raw(res.k_rec, c.g), q);
        }
    }

    #[test]
    fn test_roc_auc_and_mi_null() {
        let scores = vec![0.1, 0.2, 0.3, 0.4];
        let labels = vec![0, 0, 1, 1];
        assert!((roc_auc_tie_aware(&scores, &labels) - 1.0).abs() < 1e-12);
        let const_scores = vec![0.5, 0.5, 0.5, 0.5];
        assert!((roc_auc_tie_aware(&const_scores, &labels) - 0.5).abs() < 1e-12);
        let mi = mi_miller_madow_bits(&[0, 0, 0, 0], &[0, 0, 1, 1], 4, 2);
        assert!(mi.abs() < 1e-12);
    }
}
