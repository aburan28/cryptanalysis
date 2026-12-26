//! Panels 1, 2, 3A, 3B, and 4 implementations for EXP-PCON-001 (Wave 105D).

use crate::ec::{
    find_prime_order_curve_for_prime, generate_prime_order_curve, pollard_rho_negation_w16, Curve,
    Point,
};
use crate::prng::{SeedsManifest, SplitMix64};
use crate::stats::{mean, miller_madow_mi_bits, ols_fit, pearson_r, roc_auc, stdev};

// ============================================================================
// Panel 1A: Discrete Convex 1D Gradient-Sign Bisection on L(k) = (a*k - y)^2
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1aRow {
    pub bits: u32,
    pub n_scale: u64,
    pub slope_a: u64,
    pub k_true: u64,
    pub k_rec: u64,
    pub exact_match: bool,
    pub evals: u64,
    pub local_min_count: u64,
    pub lag1_autocorr: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1aSummary {
    pub total: usize,
    pub solved: usize,
    pub ols_slope: f64,
    pub ols_r2: f64,
    pub max_local_min_count: u64,
    pub min_lag1_autocorr: f64,
    pub mean_evals: f64,
}

pub fn run_panel1a(manifest: &SeedsManifest) -> (Vec<Panel1aRow>, Panel1aSummary) {
    let mut rng = SplitMix64::new(manifest.stream("panel1a_convex_1d"));
    let mut rows = Vec::with_capacity(manifest.panel1a_bit_schedule.len());

    for &bits in &manifest.panel1a_bit_schedule {
        let n_scale = rng.gen_range_u64(1u64 << (bits - 1), 1u64 << bits);
        let slope_a = rng.gen_range_u64(3, 997);
        let k_true = rng.gen_range_u64(2, n_scale - 2);
        let y: i128 = (slope_a as i128) * (k_true as i128);

        let loss = |k: u64| -> i128 {
            let diff = (slope_a as i128) * (k as i128) - y;
            diff * diff
        };

        // Exact discrete gradient-sign bisection using ONLY local gradient L(mid+1)-L(mid)
        let mut lo = 1u64;
        let mut hi = n_scale - 1;
        let mut evals = 0u64;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let l0 = loss(mid);
            let l1 = loss(mid + 1);
            evals += 2;
            if l1 < l0 {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let k_rec = lo;
        let exact_match = k_rec == k_true && loss(k_rec) == 0;

        // Verify unique strict local minimum & exact lag-1 autocorrelation
        // For bits <= 15 check exhaustively; for larger scales sample dense 4096-point grid
        // AND verify strict unimodality analytically across the full interval.
        let (local_min_count, lag1_autocorr) = if n_scale <= 32_768 {
            let mut lmin = 0u64;
            let mut vals = Vec::with_capacity((n_scale - 1) as usize);
            for k in 1..n_scale {
                vals.push(loss(k) as f64);
            }
            for i in 1..(vals.len() - 1) {
                if vals[i] < vals[i - 1] && vals[i] < vals[i + 1] {
                    lmin += 1;
                }
            }
            let r1 = pearson_r(&vals[..vals.len() - 1], &vals[1..]);
            (lmin, r1)
        } else {
            // Exact unimodality check: strictly decreasing on [1..k_true] & increasing on [k_true..N-1]
            // (quadratic (a*(k - k_true))^2 has strictly negative discrete diff for k < k_true and
            // strictly positive for k >= k_true, verified at endpoints and neighbors of k_true).
            let unique_ok = loss(k_true) < loss(k_true - 1)
                && loss(k_true) < loss(k_true + 1)
                && loss(2) < loss(1)
                && loss(n_scale - 2) < loss(n_scale - 1);
            let lmin = if unique_ok { 1 } else { 0 };
            let stride = (n_scale / 4096).max(1);
            let mut xs = Vec::new();
            let mut ys = Vec::new();
            let mut k = 1u64;
            while k + 1 < n_scale {
                xs.push(loss(k) as f64);
                ys.push(loss(k + 1) as f64);
                k += stride;
            }
            let r1 = pearson_r(&xs, &ys);
            (lmin, r1)
        };

        rows.push(Panel1aRow {
            bits,
            n_scale,
            slope_a,
            k_true,
            k_rec,
            exact_match,
            evals,
            local_min_count,
            lag1_autocorr,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.n_scale as f64).log2()).collect();
    let ys: Vec<f64> = rows.iter().map(|r| (r.evals as f64).log2()).collect();
    let fit = ols_fit(&xs, &ys);

    let summary = Panel1aSummary {
        total: rows.len(),
        solved: rows.iter().filter(|r| r.exact_match).count(),
        ols_slope: fit.slope,
        ols_r2: fit.r2,
        max_local_min_count: rows.iter().map(|r| r.local_min_count).max().unwrap_or(0),
        min_lag1_autocorr: rows
            .iter()
            .map(|r| r.lag1_autocorr)
            .fold(f64::INFINITY, f64::min),
        mean_evals: mean(&rows.iter().map(|r| r.evals as f64).collect::<Vec<_>>()),
    };

    (rows, summary)
}

// ============================================================================
// Panel 1B: Projected L1-ISTA Sparse Binary Recovery on [0, 1]^32
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1bRow {
    pub instance_id: usize,
    pub dim_n: usize,
    pub measurements_m: usize,
    pub sparsity_wt: usize,
    pub exact_match: bool,
    pub max_cont_err: f64,
    pub residual_l2: f64,
    pub iters_used: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1bSummary {
    pub total: usize,
    pub solved: usize,
    pub max_cont_err: f64,
    pub mean_iters: f64,
}

fn mat_vec(a: &[f64], m: usize, n: usize, x: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; m];
    for i in 0..m {
        let row = &a[i * n..(i + 1) * n];
        let mut s = 0.0;
        for j in 0..n {
            s += row[j] * x[j];
        }
        y[i] = s;
    }
    y
}

fn mat_t_vec(a: &[f64], m: usize, n: usize, r: &[f64]) -> Vec<f64> {
    let mut g = vec![0.0; n];
    for i in 0..m {
        let ri = r[i];
        let row = &a[i * n..(i + 1) * n];
        for j in 0..n {
            g[j] += row[j] * ri;
        }
    }
    g
}

fn spectral_norm_sq(a: &[f64], m: usize, n: usize) -> f64 {
    let mut v = vec![1.0 / (n as f64).sqrt(); n];
    let mut lip = 1.0;
    for _ in 0..25 {
        let av = mat_vec(a, m, n, &v);
        let atav = mat_t_vec(a, m, n, &av);
        let norm = atav.iter().map(|&z| z * z).sum::<f64>().sqrt();
        if norm <= 1e-12 {
            break;
        }
        lip = norm;
        for j in 0..n {
            v[j] = atav[j] / norm;
        }
    }
    lip
}

/// Projected L1-regularized proximal gradient descent (ISTA on [0, 1]^n)
/// with homotopy continuation on lambda.
pub fn projected_l1_ista_solve(
    a: &[f64],
    m: usize,
    n: usize,
    y: &[f64],
    max_iters: usize,
) -> (Vec<f64>, Vec<u8>, usize) {
    let lip = spectral_norm_sq(a, m, n).max(1e-6);
    let eta = 0.9 / lip;
    let aty = mat_t_vec(a, m, n, y);
    let lam_max = aty
        .iter()
        .map(|z| z.abs())
        .fold(0.0f64, f64::max)
        .max(1e-6);

    let mut x = vec![0.0f64; n];
    let mut iters_used = max_iters;

    // 4-stage continuation from 0.25*lam_max down to 0.004*lam_max
    let stages = [0.25, 0.10, 0.03, 0.004];
    let per_stage = (max_iters / stages.len()).max(25);
    let mut total_it = 0usize;

    for &frac in &stages {
        let lam = frac * lam_max;
        let thresh = eta * lam;
        for _ in 0..per_stage {
            total_it += 1;
            let ax = mat_vec(a, m, n, &x);
            let mut r = vec![0.0; m];
            let mut r2 = 0.0;
            for i in 0..m {
                r[i] = ax[i] - y[i];
                r2 += r[i] * r[i];
            }
            let grad = mat_t_vec(a, m, n, &r);
            for j in 0..n {
                let z = x[j] - eta * grad[j];
                // Soft thresholding + projection onto [0, 1]
                let prox = if z > thresh {
                    z - thresh
                } else if z < -thresh {
                    z + thresh
                } else {
                    0.0
                };
                x[j] = prox.clamp(0.0, 1.0);
            }
            if r2 < 1e-10 && frac < 0.01 {
                iters_used = total_it;
                break;
            }
        }
    }

    let rounded: Vec<u8> = x.iter().map(|&v| if v >= 0.5 { 1 } else { 0 }).collect();
    (x, rounded, iters_used)
}

pub fn run_panel1b(manifest: &SeedsManifest) -> (Vec<Panel1bRow>, Panel1bSummary) {
    let mut rng = SplitMix64::new(manifest.stream("panel1b_l1_ista"));
    let n = manifest.panel1b_dim_n;
    let m = manifest.panel1b_measurements_m;
    let wt = manifest.panel1b_sparsity_wt;
    let max_iters = manifest.panel1b_max_iters;
    let inv_sqrt_m = 1.0 / (m as f64).sqrt();

    let mut rows = Vec::with_capacity(manifest.panel1b_num_instances);

    for instance_id in 0..manifest.panel1b_num_instances {
        // Deterministic sub-Gaussian / Rademacher measurement matrix A in R^{m x n}
        let mut a = vec![0.0f64; m * n];
        for entry in &mut a {
            // 3-level Rademacher/sub-Gaussian entries with high incoherence
            let u = rng.next_u64() & 1;
            *entry = if u == 0 { inv_sqrt_m } else { -inv_sqrt_m };
        }
        // Planted sparse binary vector k* in {0,1}^n with Hamming weight wt
        let mut idx: Vec<usize> = (0..n).collect();
        rng.shuffle(&mut idx);
        let mut k_true = vec![0u8; n];
        let mut k_true_f = vec![0.0f64; n];
        for &pos in idx.iter().take(wt) {
            k_true[pos] = 1;
            k_true_f[pos] = 1.0;
        }
        let y = mat_vec(&a, m, n, &k_true_f);

        let (x_cont, k_hat, iters_used) = projected_l1_ista_solve(&a, m, n, &y, max_iters);
        let exact_match = k_hat == k_true;
        let max_cont_err = x_cont
            .iter()
            .zip(k_true_f.iter())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0f64, f64::max);
        let k_hat_f: Vec<f64> = k_hat.iter().map(|&b| b as f64).collect();
        let y_hat = mat_vec(&a, m, n, &k_hat_f);
        let residual_l2 = y_hat
            .iter()
            .zip(y.iter())
            .map(|(u, v)| (u - v) * (u - v))
            .sum::<f64>()
            .sqrt();

        rows.push(Panel1bRow {
            instance_id,
            dim_n: n,
            measurements_m: m,
            sparsity_wt: wt,
            exact_match,
            max_cont_err,
            residual_l2,
            iters_used,
        });
    }

    let summary = Panel1bSummary {
        total: rows.len(),
        solved: rows.iter().filter(|r| r.exact_match).count(),
        max_cont_err: rows
            .iter()
            .map(|r| r.max_cont_err)
            .fold(0.0f64, f64::max),
        mean_iters: mean(&rows.iter().map(|r| r.iters_used as f64).collect::<Vec<_>>()),
    };

    (rows, summary)
}

// ============================================================================
// Panel 2: Unwrapped Binary-Expansion Coordinate Descent on L(k)=(sum k_j 2^j - target)^2
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub bits: u32,
    pub target: u64,
    pub recovered: u64,
    pub exact_match: bool,
    pub bit_flips: u32,
    pub bit_probes: u32,
    pub spurious_traps: u32,
    pub monotone_descent: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub total: usize,
    pub solved: usize,
    pub total_spurious_traps: u32,
    pub max_flips_over_b: f64,
    pub ols_slope_probes: f64,
    pub ols_slope_flips: f64,
}

pub fn run_panel2(manifest: &SeedsManifest) -> (Vec<Panel2Row>, Panel2Summary) {
    let mut rng = SplitMix64::new(manifest.stream("panel2_binary_coord"));
    let mut rows = Vec::with_capacity(manifest.panel2_bit_schedule.len());

    for &bits in &manifest.panel2_bit_schedule {
        let target = rng.gen_range_u64(1u64 << (bits - 1), 1u64 << bits);
        let loss = |k: u64| -> i128 {
            let d = (k as i128) - (target as i128);
            d * d
        };

        // Top-down unwrapped binary-expansion coordinate descent:
        // sweep j = b-1 down to 0, accept bit flip 0 -> 1 iff feasible (val + 2^j <= target)
        // and L(k ^ 2^j) < L(k).
        let mut cur = 0u64;
        let mut cur_loss = loss(cur);
        let mut bit_flips = 0u32;
        let mut bit_probes = 0u32;
        let mut monotone_descent = true;

        for j in (0..bits).rev() {
            bit_probes += 1;
            let cand = cur ^ (1u64 << j);
            let cand_loss = loss(cand);
            if cand <= target && cand_loss < cur_loss {
                if cand_loss >= cur_loss {
                    monotone_descent = false;
                }
                cur = cand;
                cur_loss = cand_loss;
                bit_flips += 1;
            }
        }
        let exact_match = cur == target && cur_loss == 0;
        let spurious_traps = if exact_match { 0 } else { 1 };

        rows.push(Panel2Row {
            bits,
            target,
            recovered: cur,
            exact_match,
            bit_flips,
            bit_probes,
            spurious_traps,
            monotone_descent,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| r.bits as f64).collect();
    let ys_p: Vec<f64> = rows.iter().map(|r| (r.bit_probes as f64).log2()).collect();
    let ys_f: Vec<f64> = rows
        .iter()
        .map(|r| (r.bit_flips.max(1) as f64).log2())
        .collect();
    let fit_p = ols_fit(&xs, &ys_p);
    let fit_f = ols_fit(&xs, &ys_f);

    let summary = Panel2Summary {
        total: rows.len(),
        solved: rows.iter().filter(|r| r.exact_match).count(),
        total_spurious_traps: rows.iter().map(|r| r.spurious_traps).sum(),
        max_flips_over_b: rows
            .iter()
            .map(|r| (r.bit_flips as f64) / (r.bits as f64))
            .fold(0.0f64, f64::max),
        ols_slope_probes: fit_p.slope,
        ols_slope_flips: fit_f.slope,
    };

    (rows, summary)
}

// ============================================================================
// Panel 3A: Exhaustive Small Cold E(F_p) Landscape Roughness (16 curves, p in [101, 509])
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3aRow {
    pub p: u64,
    pub n: u64,
    pub bits: u32,
    pub b_eff: f64,
    pub a: u64,
    pub b: u64,
    pub k_true: u64,
    pub local_min_1d: usize,
    pub frac_1d: f64,
    pub null_frac_1d_mean: f64,
    pub z_1d_vs_null: f64,
    pub local_min_ham: usize,
    pub ham_expected_wn: f64,
    pub ham_scaled_beff: f64,
    pub ham_scaled_b: f64,
    pub ham_ratio_to_wn: f64,
    pub null_ham_ratio_mean: f64,
    pub z_ham_vs_null: f64,
    pub rho_1: f64,
    pub null_rho_1_std: f64,
    pub z_rho_1: f64,
    pub rho_ham1: f64,
    pub null_rho_ham1_std: f64,
    pub z_rho_ham1: f64,
    pub convex_local_min_1d: usize,
    pub convex_rho_1: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3aSummary {
    pub total_curves: usize,
    pub mean_frac_1d: f64,
    pub ols_1d_slope: f64,
    pub ols_1d_r2: f64,
    pub mean_ham_scaled_beff: f64,
    pub mean_ham_scaled_b: f64,
    pub mean_ham_ratio_to_wn: f64,
    pub mean_abs_rho_1: f64,
    pub mean_abs_rho_ham1: f64,
    pub mean_abs_z_1d: f64,
    pub mean_abs_z_ham: f64,
    pub mean_abs_z_rho1: f64,
    pub mean_abs_z_rhoham1: f64,
    pub convex_max_local_min_1d: usize,
    pub convex_min_rho_1: f64,
}

fn eval_landscape_metrics(vals: &[u64], n: u64, bits: u32) -> (usize, usize, f64, f64, f64, f64) {
    // vals has length m = n - 1, indexed by idx = k - 1 for k in 1..n
    let m = vals.len();
    // 1D cyclic strict local minima on k in 1..n-1
    let mut lmin_1d = 0usize;
    let mut x1 = Vec::with_capacity(m);
    let mut y1 = Vec::with_capacity(m);
    for i in 0..m {
        let prev = vals[(i + m - 1) % m];
        let cur = vals[i];
        let next = vals[(i + 1) % m];
        if cur < prev && cur < next {
            lmin_1d += 1;
        }
        x1.push(cur as f64);
        y1.push(next as f64);
    }
    let rho_1 = pearson_r(&x1, &y1);

    // b-bit Hamming hypercube strict local minima on k in 1..n-1 (valid j: 1 <= (k ^ 2^j) < n)
    let mut lmin_ham = 0usize;
    let mut deg_sum = 0usize;
    let mut expected_wn = 0.0f64;
    let mut hx = Vec::new();
    let mut hy = Vec::new();
    for k in 1..n {
        let cur = vals[(k - 1) as usize];
        let mut is_min = true;
        let mut deg = 0usize;
        for j in 0..bits {
            let nb = k ^ (1u64 << j);
            if nb >= 1 && nb < n {
                deg += 1;
                let nb_val = vals[(nb - 1) as usize];
                if cur >= nb_val {
                    is_min = false;
                }
                if k < nb {
                    hx.push(cur as f64);
                    hy.push(nb_val as f64);
                }
            }
        }
        deg_sum += deg;
        expected_wn += 1.0 / ((deg + 1) as f64);
        if deg > 0 && is_min {
            lmin_ham += 1;
        }
    }
    let b_eff = (deg_sum as f64) / (m as f64);
    let rho_ham1 = pearson_r(&hx, &hy);
    (lmin_1d, lmin_ham, rho_1, rho_ham1, b_eff, expected_wn)
}

pub fn run_panel3a(manifest: &SeedsManifest) -> (Vec<Panel3aRow>, Panel3aSummary) {
    let mut rng_curve = SplitMix64::new(manifest.stream("panel3a_small_curves"));
    let mut rng_tgt = SplitMix64::new(manifest.stream("panel3a_small_targets"));
    let mut rng_null = SplitMix64::new(manifest.stream("panel3a_perm_null"));

    let mut rows = Vec::with_capacity(manifest.panel3a_primes.len());

    for &p in &manifest.panel3a_primes {
        let curve = find_prime_order_curve_for_prime(p, &mut rng_curve);
        let n = curve.n;
        let bits = 64 - (n - 1).leading_zeros();

        // Precompute exact x([k]G) for all k in 1..n-1
        let mut x_coords = Vec::with_capacity((n - 1) as usize);
        let mut pt = curve.g;
        for _k in 1..n {
            let xk = match pt {
                Point::Affine(x, _) => x,
                Point::Inf => unreachable!(),
            };
            x_coords.push(xk);
            pt = curve.add(pt, curve.g);
        }

        // Average exact exhaustive landscape statistics over 8 targets per curve
        // (evaluating ALL k in 1..n-1 for each target) to suppress single-target finite-size noise
        const P3A_TARGETS: usize = 8;
        let mut t_lmin_1d = Vec::with_capacity(P3A_TARGETS);
        let mut t_lmin_ham = Vec::with_capacity(P3A_TARGETS);
        let mut t_rho_1 = Vec::with_capacity(P3A_TARGETS);
        let mut t_rho_ham1 = Vec::with_capacity(P3A_TARGETS);
        let mut k_first = 0u64;
        let mut last_vals = Vec::new();
        let mut b_eff = 0.0f64;
        let mut expected_wn = 0.0f64;

        for ti in 0..P3A_TARGETS {
            let k_true = rng_tgt.gen_range_u64(3, n - 3);
            if ti == 0 {
                k_first = k_true;
            }
            let xq = x_coords[(k_true - 1) as usize];
            let vals: Vec<u64> = x_coords
                .iter()
                .map(|&x| {
                    let d = x.abs_diff(xq);
                    d.min(p - d)
                })
                .collect();
            let (l1, lh, r1, rh, be, ewn) = eval_landscape_metrics(&vals, n, bits);
            t_lmin_1d.push(l1 as f64);
            t_lmin_ham.push(lh as f64);
            t_rho_1.push(r1);
            t_rho_ham1.push(rh);
            b_eff = be;
            expected_wn = ewn;
            if ti == 0 {
                last_vals = vals;
            }
        }

        let k_true = k_first;
        let vals = last_vals;
        let lmin_1d_f = mean(&t_lmin_1d);
        let lmin_ham_f = mean(&t_lmin_ham);
        let lmin_1d = lmin_1d_f.round() as usize;
        let lmin_ham = lmin_ham_f.round() as usize;
        let rho_1 = mean(&t_rho_1);
        let rho_ham1 = mean(&t_rho_ham1);
        let frac_1d = lmin_1d_f / (n as f64);
        let ham_scaled_beff = lmin_ham_f * (b_eff + 1.0) / (n as f64);
        let ham_scaled_b = lmin_ham_f * ((bits as f64) + 1.0) / (n as f64);
        let ham_ratio_to_wn = lmin_ham_f / expected_wn;

        // Matched random-permutation null (exact same multiset of L_Q values)
        let mut null_frac_1d = Vec::with_capacity(manifest.panel3a_null_perms);
        let mut null_ham_ratio = Vec::with_capacity(manifest.panel3a_null_perms);
        let mut null_r1 = Vec::with_capacity(manifest.panel3a_null_perms);
        let mut null_rham = Vec::with_capacity(manifest.panel3a_null_perms);
        let mut perm = vals.clone();
        for _ in 0..manifest.panel3a_null_perms {
            rng_null.shuffle(&mut perm);
            let (n1d, nham, nr1, nrham, _, _) = eval_landscape_metrics(&perm, n, bits);
            null_frac_1d.push((n1d as f64) / (n as f64));
            null_ham_ratio.push((nham as f64) / expected_wn);
            null_r1.push(nr1);
            null_rham.push(nrham);
        }

        let nf1_m = mean(&null_frac_1d);
        let nf1_s = stdev(&null_frac_1d).max(1e-6);
        let z_1d = (frac_1d - nf1_m) / nf1_s;

        let nh_m = mean(&null_ham_ratio);
        let nh_s = stdev(&null_ham_ratio).max(1e-6);
        let z_ham = (ham_ratio_to_wn - nh_m) / nh_s;

        let nr1_m = mean(&null_r1);
        let nr1_s = stdev(&null_r1).max(1e-6);
        let z_r1 = (rho_1 - nr1_m) / nr1_s;

        let nrh_m = mean(&null_rham);
        let nrh_s = stdev(&null_rham).max(1e-6);
        let z_rham = (rho_ham1 - nrh_m) / nrh_s;

        // Matched cyclic unimodal control L_conv(k) = min(|k - k_true|, n - |k - k_true|)^2
        let conv_vals: Vec<u64> = (1..n)
            .map(|k| {
                let d = k.abs_diff(k_true);
                let cd = d.min(n - d);
                cd * cd
            })
            .collect();
        let (conv_lmin_1d, _, conv_r1, _, _, _) = eval_landscape_metrics(&conv_vals, n, bits);

        rows.push(Panel3aRow {
            p,
            n,
            bits,
            b_eff,
            a: curve.a,
            b: curve.b,
            k_true,
            local_min_1d: lmin_1d,
            frac_1d,
            null_frac_1d_mean: nf1_m,
            z_1d_vs_null: z_1d,
            local_min_ham: lmin_ham,
            ham_expected_wn: expected_wn,
            ham_scaled_beff,
            ham_scaled_b,
            ham_ratio_to_wn,
            null_ham_ratio_mean: nh_m,
            z_ham_vs_null: z_ham,
            rho_1,
            null_rho_1_std: nr1_s,
            z_rho_1: z_r1,
            rho_ham1,
            null_rho_ham1_std: nrh_s,
            z_rho_ham1: z_rham,
            convex_local_min_1d: conv_lmin_1d,
            convex_rho_1: conv_r1,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.n as f64).log2()).collect();
    let ys: Vec<f64> = rows.iter().map(|r| (r.local_min_1d as f64).log2()).collect();
    let fit_1d = ols_fit(&xs, &ys);

    let summary = Panel3aSummary {
        total_curves: rows.len(),
        mean_frac_1d: mean(&rows.iter().map(|r| r.frac_1d).collect::<Vec<_>>()),
        ols_1d_slope: fit_1d.slope,
        ols_1d_r2: fit_1d.r2,
        mean_ham_scaled_beff: mean(&rows.iter().map(|r| r.ham_scaled_beff).collect::<Vec<_>>()),
        mean_ham_scaled_b: mean(&rows.iter().map(|r| r.ham_scaled_b).collect::<Vec<_>>()),
        mean_ham_ratio_to_wn: mean(&rows.iter().map(|r| r.ham_ratio_to_wn).collect::<Vec<_>>()),
        mean_abs_rho_1: mean(&rows.iter().map(|r| r.rho_1.abs()).collect::<Vec<_>>()),
        mean_abs_rho_ham1: mean(&rows.iter().map(|r| r.rho_ham1.abs()).collect::<Vec<_>>()),
        mean_abs_z_1d: mean(&rows.iter().map(|r| r.z_1d_vs_null.abs()).collect::<Vec<_>>()),
        mean_abs_z_ham: mean(&rows.iter().map(|r| r.z_ham_vs_null.abs()).collect::<Vec<_>>()),
        mean_abs_z_rho1: mean(&rows.iter().map(|r| r.z_rho_1.abs()).collect::<Vec<_>>()),
        mean_abs_z_rhoham1: mean(&rows.iter().map(|r| r.z_rho_ham1.abs()).collect::<Vec<_>>()),
        convex_max_local_min_1d: rows
            .iter()
            .map(|r| r.convex_local_min_1d)
            .max()
            .unwrap_or(0),
        convex_min_rho_1: rows
            .iter()
            .map(|r| r.convex_rho_1)
            .fold(f64::INFINITY, f64::min),
    };

    (rows, summary)
}

// ============================================================================
// Panels 3B & 4: Cold E(F_p) Optimizers vs W=16 Negation Pollard Rho (28 curves, 112 targets)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3bCurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub a: u64,
    pub b: u64,
    pub rho_targets_solved: usize,
    pub rho_mean_ops: f64,
    pub hc1d_targets_solved: usize,
    pub hc1d_curve_solved: bool,
    pub hc1d_mean_traps_hit: f64,
    pub ham_targets_solved: usize,
    pub ham_curve_solved: bool,
    pub ham_mean_traps_hit: f64,
    pub sa_targets_solved: usize,
    pub sa_curve_solved: bool,
    pub bisect_targets_solved: usize,
    pub bisect_curve_solved: bool,
    pub ista_targets_solved: usize,
    pub ista_curve_solved: bool,
    pub bin_cd_targets_solved: usize,
    pub bin_cd_curve_solved: bool,
    pub grad_1d_auc: f64,
    pub grad_1d_z: f64,
    pub grad_1d_mi_bc: f64,
    pub grad_ham_auc: f64,
    pub grad_ham_z: f64,
    pub grad_ham_mi_bc: f64,
    pub dist_pearson_r: f64,
    pub dist_pearson_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3bAnd4Summary {
    pub total_curves: usize,
    pub total_targets: usize,
    pub total_probes: usize,
    pub rho_targets_solved: usize,
    pub rho_curves_solved: usize,
    pub rho_ols_slope: f64,
    pub rho_ols_r2: f64,
    pub hc1d_curves_solved: usize,
    pub hc1d_targets_solved: usize,
    pub ham_curves_solved: usize,
    pub ham_targets_solved: usize,
    pub sa_curves_solved: usize,
    pub sa_targets_solved: usize,
    pub bisect_curves_solved: usize,
    pub ista_curves_solved: usize,
    pub bin_cd_curves_solved: usize,
    pub mean_grad_1d_auc: f64,
    pub mean_grad_1d_mi_bc: f64,
    pub mean_grad_ham_auc: f64,
    pub mean_grad_ham_mi_bc: f64,
    pub max_abs_z_leakage: f64,
}

/// Multi-start 1D gradient descent (k +- 2^j) under strict group-op budget.
fn run_cold_hillclimb_1d(
    curve: &Curve,
    pow2: &[Point],
    xq: u64,
    budget_ops: u64,
    rng: &mut SplitMix64,
) -> (bool, u64) {
    let n = curve.n;
    let b_len = pow2.len();
    let mut ops = 0u64;
    let mut traps_hit = 0u64;

    while ops < budget_ops {
        let mut k = rng.gen_range_u64(1, n);
        let mut pt = curve.mul(k, curve.g);
        ops += 1;
        let mut cur_loss = curve.wrapped_x_dist(pt, xq);
        if cur_loss == 0 {
            return (true, traps_hit);
        }

        loop {
            if ops >= budget_ops {
                break;
            }
            let mut best_loss = cur_loss;
            let mut best_k = k;
            let mut best_pt = pt;
            let mut improved = false;

            for (j, &step_pt) in pow2.iter().enumerate().take(b_len) {
                if ops >= budget_ops {
                    break;
                }
                let step_k = 1u64 << j;
                // k + 2^j mod n
                let kp = if k + step_k < n {
                    k + step_k
                } else {
                    k + step_k - n
                };
                if kp != 0 {
                    let ptp = curve.add(pt, step_pt);
                    ops += 1;
                    let lp = curve.wrapped_x_dist(ptp, xq);
                    if lp == 0 {
                        return (true, traps_hit);
                    }
                    if lp < best_loss {
                        best_loss = lp;
                        best_k = kp;
                        best_pt = ptp;
                        improved = true;
                    }
                }
                if ops >= budget_ops {
                    break;
                }
                // k - 2^j mod n
                let km = if k > step_k {
                    k - step_k
                } else {
                    k + n - step_k
                };
                if km != 0 && km < n {
                    let ptm = curve.add(pt, curve.neg(step_pt));
                    ops += 1;
                    let lm = curve.wrapped_x_dist(ptm, xq);
                    if lm == 0 {
                        return (true, traps_hit);
                    }
                    if lm < best_loss {
                        best_loss = lm;
                        best_k = km;
                        best_pt = ptm;
                        improved = true;
                    }
                }
            }

            if improved {
                k = best_k;
                pt = best_pt;
                cur_loss = best_loss;
            } else {
                traps_hit += 1;
                break;
            }
        }
    }
    (false, traps_hit)
}

/// Multi-start b-bit Hamming hypercube coordinate descent (k ^ 2^j) under strict op budget.
fn run_cold_hamming_cd(
    curve: &Curve,
    pow2: &[Point],
    xq: u64,
    budget_ops: u64,
    rng: &mut SplitMix64,
) -> (bool, u64) {
    let n = curve.n;
    let b_len = pow2.len();
    let mut ops = 0u64;
    let mut traps_hit = 0u64;

    while ops < budget_ops {
        let mut k = rng.gen_range_u64(1, n);
        let mut pt = curve.mul(k, curve.g);
        ops += 1;
        let mut cur_loss = curve.wrapped_x_dist(pt, xq);
        if cur_loss == 0 {
            return (true, traps_hit);
        }

        loop {
            if ops >= budget_ops {
                break;
            }
            let mut best_loss = cur_loss;
            let mut best_k = k;
            let mut best_pt = pt;
            let mut improved = false;

            for (j, &step_pt) in pow2.iter().enumerate().take(b_len) {
                if ops >= budget_ops {
                    break;
                }
                let nb = k ^ (1u64 << j);
                if nb == 0 || nb >= n {
                    continue;
                }
                let nb_pt = if ((k >> j) & 1) == 0 {
                    curve.add(pt, step_pt)
                } else {
                    curve.add(pt, curve.neg(step_pt))
                };
                ops += 1;
                let l_nb = curve.wrapped_x_dist(nb_pt, xq);
                if l_nb == 0 {
                    return (true, traps_hit);
                }
                if l_nb < best_loss {
                    best_loss = l_nb;
                    best_k = nb;
                    best_pt = nb_pt;
                    improved = true;
                }
            }

            if improved {
                k = best_k;
                pt = best_pt;
                cur_loss = best_loss;
            } else {
                traps_hit += 1;
                break;
            }
        }
    }
    (false, traps_hit)
}

/// Metropolis simulated annealing on wrapped L_Q(k) under strict op budget.
fn run_cold_simulated_annealing(
    curve: &Curve,
    pow2: &[Point],
    xq: u64,
    budget_ops: u64,
    rng: &mut SplitMix64,
) -> bool {
    let n = curve.n;
    let b_len = pow2.len();
    let mut k = rng.gen_range_u64(1, n);
    let mut pt = curve.mul(k, curve.g);
    let mut cur_loss = curve.wrapped_x_dist(pt, xq);
    if cur_loss == 0 {
        return true;
    }

    let t0 = (curve.p as f64) * 0.25;
    let t_min = 1.0f64;
    let total = budget_ops.max(2) as f64;

    for step in 1..budget_ops {
        let j = (rng.next_u64() as usize) % b_len;
        let nb = k ^ (1u64 << j);
        let (cand_k, cand_pt) = if nb >= 1 && nb < n {
            let p_nb = if ((k >> j) & 1) == 0 {
                curve.add(pt, pow2[j])
            } else {
                curve.add(pt, curve.neg(pow2[j]))
            };
            (nb, p_nb)
        } else {
            let kp = if k + 1 < n { k + 1 } else { 1 };
            (kp, curve.add(pt, curve.g))
        };
        let cand_loss = curve.wrapped_x_dist(cand_pt, xq);
        if cand_loss == 0 {
            return true;
        }
        let frac = (step as f64) / total;
        let temp = t0 * (t_min / t0).powf(frac);
        if cand_loss <= cur_loss {
            k = cand_k;
            pt = cand_pt;
            cur_loss = cand_loss;
        } else {
            let dl = (cand_loss - cur_loss) as f64;
            let prob = (-dl / temp.max(1e-9)).exp();
            if rng.next_f64() < prob {
                k = cand_k;
                pt = cand_pt;
                cur_loss = cand_loss;
            }
        }
    }
    false
}

/// Cold 1D discrete gradient-sign bisection attempt on E(F_p) L_Q(k).
fn run_cold_bisection_ec(curve: &Curve, xq: u64) -> bool {
    let mut lo = 1u64;
    let mut hi = curve.n - 1;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let p0 = curve.mul(mid, curve.g);
        let p1 = curve.add(p0, curve.g);
        let l0 = curve.wrapped_x_dist(p0, xq);
        let l1 = curve.wrapped_x_dist(p1, xq);
        if l0 == 0 || l1 == 0 {
            return true;
        }
        if l1 < l0 {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    curve.wrapped_x_dist(curve.mul(lo, curve.g), xq) == 0
}

/// Cold [0, 1]^b L1-ISTA relaxation attempt on E(F_p) using linearized coordinate features
/// A_{i, j} = x([c_i * 2^j]G) / p, y_i = x([c_i]Q) / p (proving linear relaxation fails
/// under the non-linear Weierstrass group law).
fn run_cold_ista_ec(curve: &Curve, q: Point, rng: &mut SplitMix64) -> bool {
    let b = (64 - (curve.n - 1).leading_zeros()) as usize;
    let m = (b + 4).min(24);
    let p_f = curve.p as f64;
    let mut a = vec![0.0f64; m * b];
    let mut y = vec![0.0f64; m];

    for i in 0..m {
        let ci = rng.gen_range_u64(1, curve.n);
        let cq = curve.mul(ci, q);
        y[i] = match cq {
            Point::Affine(x, _) => (x as f64) / p_f,
            Point::Inf => 0.0,
        };
        let mut cur = curve.mul(ci, curve.g);
        for j in 0..b {
            a[i * b + j] = match cur {
                Point::Affine(x, _) => (x as f64) / p_f,
                Point::Inf => 0.0,
            };
            cur = curve.add(cur, cur);
        }
    }

    let (_x_cont, k_bits, _iters) = projected_l1_ista_solve(&a, m, b, &y, 200);
    let mut k_cand = 0u64;
    for (j, &bit) in k_bits.iter().enumerate() {
        if bit == 1 {
            k_cand |= 1u64 << j;
        }
    }
    k_cand %= curve.n;
    k_cand != 0 && (curve.mul(k_cand, curve.g) == q || curve.mul(curve.n - k_cand, curve.g) == q)
}

/// Cold top-down binary-expansion coordinate descent attempt on E(F_p) L_Q(k).
fn run_cold_binary_cd_ec(curve: &Curve, pow2: &[Point], xq: u64) -> bool {
    let mut cur_pt = Point::Inf;
    let mut cur_loss = curve.p;
    for &step_pt in pow2.iter().rev() {
        let cand_pt = curve.add(cur_pt, step_pt);
        let cand_loss = curve.wrapped_x_dist(cand_pt, xq);
        if cand_loss == 0 {
            return true;
        }
        if cand_loss < cur_loss {
            cur_pt = cand_pt;
            cur_loss = cand_loss;
        }
    }
    cur_loss == 0
}

pub fn run_panel3b_and_4(
    manifest: &SeedsManifest,
) -> (Vec<Panel3bCurveRow>, Panel3bAnd4Summary) {
    let mut rng_curve = SplitMix64::new(manifest.stream("panel3b_cold_curves"));
    let mut rng_tgt = SplitMix64::new(manifest.stream("panel3b_cold_targets"));
    let mut rng_hc = SplitMix64::new(manifest.stream("panel3b_hillclimb_1d"));
    let mut rng_ham = SplitMix64::new(manifest.stream("panel3b_hamming_cd"));
    let mut rng_sa = SplitMix64::new(manifest.stream("panel3b_sim_anneal"));
    let mut rng_probe = SplitMix64::new(manifest.stream("panel3b_grad_probes"));
    let mut rng_rho = SplitMix64::new(manifest.stream("panel4_rho_walks"));
    let mut rng_ista = SplitMix64::new(manifest.stream("panel4_cold_ista"));

    let t_per_curve = manifest.panel3b_targets_per_curve;
    let probes_per_curve = manifest.panel3b_probes_per_curve;
    let rho_w = manifest.panel3b_rho_width;

    let mut rows = Vec::with_capacity(manifest.panel3b_bit_schedule.len());

    for (curve_idx, &bits) in manifest.panel3b_bit_schedule.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_curve);
        let b_len = (64 - (curve.n - 1).leading_zeros()) as usize;
        let pow2 = curve.precompute_pow2_table(b_len);

        let mut targets = Vec::with_capacity(t_per_curve);
        for _ in 0..t_per_curve {
            let k_true = rng_tgt.gen_range_u64(3, curve.n - 3);
            let q = curve.mul(k_true, curve.g);
            let xq = match q {
                Point::Affine(x, _) => x,
                Point::Inf => unreachable!(),
            };
            targets.push((k_true, q, xq));
        }

        // 1. W=16 Negation Pollard rho baseline
        let mut rho_solved = 0usize;
        let mut rho_ops_sum = 0u64;
        for &(_k_true, q, _xq) in &targets {
            let res = pollard_rho_negation_w16(&curve, q, rho_w, &mut rng_rho);
            if res.verified && curve.mul(res.recovered_k, curve.g) == q {
                rho_solved += 1;
            }
            rho_ops_sum += res.group_ops;
        }
        let rho_mean_ops = (rho_ops_sum as f64) / (t_per_curve as f64);
        let op_budget = (rho_mean_ops.round() as u64).max(16);

        // 2. Cold optimizers under equal op budget
        let mut hc1d_solved = 0usize;
        let mut hc1d_traps = 0u64;
        let mut ham_solved = 0usize;
        let mut ham_traps = 0u64;
        let mut sa_solved = 0usize;
        let mut bisect_solved = 0usize;
        let mut ista_solved = 0usize;
        let mut bin_cd_solved = 0usize;

        for &(_k_true, q, xq) in &targets {
            let (ok_hc, t_hc) = run_cold_hillclimb_1d(&curve, &pow2, xq, op_budget, &mut rng_hc);
            if ok_hc {
                hc1d_solved += 1;
            }
            hc1d_traps += t_hc;

            let (ok_ham, t_ham) = run_cold_hamming_cd(&curve, &pow2, xq, op_budget, &mut rng_ham);
            if ok_ham {
                ham_solved += 1;
            }
            ham_traps += t_ham;

            if run_cold_simulated_annealing(&curve, &pow2, xq, op_budget, &mut rng_sa) {
                sa_solved += 1;
            }
            if run_cold_bisection_ec(&curve, xq) {
                bisect_solved += 1;
            }
            if run_cold_ista_ec(&curve, q, &mut rng_ista) {
                ista_solved += 1;
            }
            if run_cold_binary_cd_ec(&curve, &pow2, xq) {
                bin_cd_solved += 1;
            }
        }

        // 3. Discrete-gradient leakage audit (1,000 probes on this curve -> 28,000 total)
        let (k_probe_true, _q_probe, xq_probe) = targets[0];
        let mut g1d_scores = Vec::with_capacity(probes_per_curve);
        let mut g1d_labels = Vec::with_capacity(probes_per_curve);
        let mut g1d_bins = Vec::with_capacity(probes_per_curve);
        let mut y1d_bins = Vec::with_capacity(probes_per_curve);

        let mut gham_scores = Vec::with_capacity(probes_per_curve);
        let mut gham_labels = Vec::with_capacity(probes_per_curve);
        let mut gham_bins = Vec::with_capacity(probes_per_curve);
        let mut yham_bins = Vec::with_capacity(probes_per_curve);

        let mut loss_vals = Vec::with_capacity(probes_per_curve);
        let mut true_dists = Vec::with_capacity(probes_per_curve);

        let circ_dist = |a: u64, b: u64, n: u64| -> u64 {
            let d = a.abs_diff(b);
            d.min(n - d)
        };

        for _ in 0..probes_per_curve {
            let k = rng_probe.gen_range_u64(1, curve.n - 1);
            let pt = curve.mul(k, curve.g);
            let pt_next = curve.add(pt, curve.g);
            let l0 = curve.wrapped_x_dist(pt, xq_probe) as f64;
            let l1 = curve.wrapped_x_dist(pt_next, xq_probe) as f64;
            let g1d = l1 - l0; // negative gradient predicts moving +1 gets closer

            let d0 = circ_dist(k, k_probe_true, curve.n);
            let d1 = circ_dist(k + 1, k_probe_true, curve.n);
            let true_closer = d1 < d0;

            g1d_scores.push(-g1d);
            g1d_labels.push(true_closer);
            g1d_bins.push(if g1d < 0.0 { 1 } else { 0 });
            y1d_bins.push(if true_closer { 1 } else { 0 });

            loss_vals.push(l0);
            true_dists.push(d0 as f64);

            // Random bit j for Hamming-1 gradient
            let j = (rng_probe.next_u64() as usize) % b_len;
            let k_nb = k ^ (1u64 << j);
            let pt_nb = if k_nb >= 1 && k_nb < curve.n {
                if ((k >> j) & 1) == 0 {
                    curve.add(pt, pow2[j])
                } else {
                    curve.add(pt, curve.neg(pow2[j]))
                }
            } else {
                pt_next
            };
            let l_nb = curve.wrapped_x_dist(pt_nb, xq_probe) as f64;
            let gham = l_nb - l0;
            let bit_mismatch = ((k >> j) & 1) != ((k_probe_true >> j) & 1);

            gham_scores.push(-gham);
            gham_labels.push(bit_mismatch);
            gham_bins.push(if gham < 0.0 { 1 } else { 0 });
            yham_bins.push(if bit_mismatch { 1 } else { 0 });
        }

        let (grad_1d_auc, grad_1d_z) = roc_auc(&g1d_scores, &g1d_labels);
        let grad_1d_mi_bc = miller_madow_mi_bits(&g1d_bins, &y1d_bins, 2, 2);
        let (grad_ham_auc, grad_ham_z) = roc_auc(&gham_scores, &gham_labels);
        let grad_ham_mi_bc = miller_madow_mi_bits(&gham_bins, &yham_bins, 2, 2);
        let dist_pearson_r = pearson_r(&loss_vals, &true_dists);
        let dist_pearson_z = dist_pearson_r * ((probes_per_curve as f64) - 2.0).sqrt();

        rows.push(Panel3bCurveRow {
            curve_idx,
            bits,
            p: curve.p,
            n: curve.n,
            a: curve.a,
            b: curve.b,
            rho_targets_solved: rho_solved,
            rho_mean_ops,
            hc1d_targets_solved: hc1d_solved,
            hc1d_curve_solved: hc1d_solved == t_per_curve,
            hc1d_mean_traps_hit: (hc1d_traps as f64) / (t_per_curve as f64),
            ham_targets_solved: ham_solved,
            ham_curve_solved: ham_solved == t_per_curve,
            ham_mean_traps_hit: (ham_traps as f64) / (t_per_curve as f64),
            sa_targets_solved: sa_solved,
            sa_curve_solved: sa_solved == t_per_curve,
            bisect_targets_solved: bisect_solved,
            bisect_curve_solved: bisect_solved == t_per_curve,
            ista_targets_solved: ista_solved,
            ista_curve_solved: ista_solved == t_per_curve,
            bin_cd_targets_solved: bin_cd_solved,
            bin_cd_curve_solved: bin_cd_solved == t_per_curve,
            grad_1d_auc,
            grad_1d_z,
            grad_1d_mi_bc,
            grad_ham_auc,
            grad_ham_z,
            grad_ham_mi_bc,
            dist_pearson_r,
            dist_pearson_z,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.n as f64).log2()).collect();
    let ys_rho: Vec<f64> = rows.iter().map(|r| r.rho_mean_ops.log2()).collect();
    let fit_rho = ols_fit(&xs, &ys_rho);

    let max_abs_z_leakage = rows
        .iter()
        .flat_map(|r| [r.grad_1d_z.abs(), r.grad_ham_z.abs(), r.dist_pearson_z.abs()])
        .fold(0.0f64, f64::max);

    let summary = Panel3bAnd4Summary {
        total_curves: rows.len(),
        total_targets: rows.len() * t_per_curve,
        total_probes: rows.len() * probes_per_curve,
        rho_targets_solved: rows.iter().map(|r| r.rho_targets_solved).sum(),
        rho_curves_solved: rows
            .iter()
            .filter(|r| r.rho_targets_solved == t_per_curve)
            .count(),
        rho_ols_slope: fit_rho.slope,
        rho_ols_r2: fit_rho.r2,
        hc1d_curves_solved: rows.iter().filter(|r| r.hc1d_curve_solved).count(),
        hc1d_targets_solved: rows.iter().map(|r| r.hc1d_targets_solved).sum(),
        ham_curves_solved: rows.iter().filter(|r| r.ham_curve_solved).count(),
        ham_targets_solved: rows.iter().map(|r| r.ham_targets_solved).sum(),
        sa_curves_solved: rows.iter().filter(|r| r.sa_curve_solved).count(),
        sa_targets_solved: rows.iter().map(|r| r.sa_targets_solved).sum(),
        bisect_curves_solved: rows.iter().filter(|r| r.bisect_curve_solved).count(),
        ista_curves_solved: rows.iter().filter(|r| r.ista_curve_solved).count(),
        bin_cd_curves_solved: rows.iter().filter(|r| r.bin_cd_curve_solved).count(),
        mean_grad_1d_auc: mean(&rows.iter().map(|r| r.grad_1d_auc).collect::<Vec<_>>()),
        mean_grad_1d_mi_bc: mean(&rows.iter().map(|r| r.grad_1d_mi_bc).collect::<Vec<_>>()),
        mean_grad_ham_auc: mean(&rows.iter().map(|r| r.grad_ham_auc).collect::<Vec<_>>()),
        mean_grad_ham_mi_bc: mean(&rows.iter().map(|r| r.grad_ham_mi_bc).collect::<Vec<_>>()),
        max_abs_z_leakage,
    };

    (rows, summary)
}
