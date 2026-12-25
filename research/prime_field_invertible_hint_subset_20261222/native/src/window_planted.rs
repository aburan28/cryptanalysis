//! Planted `alpha = 0.65` algebraic-hint positive control (blind Guruswami-Sudan
//! recovery + sub-`sqrt(n)` synthetic DLP random self-reduction) and Panel 2
//! recognizable small-`x` window hint tests (`D_alpha = {P : x(P) < ceil(p^alpha)}`).

use crate::census::{exact_bivariate_a1_batch, exact_univariate_ax2_batch};
#[cfg(test)]
use crate::census::{exact_bivariate_a1, exact_univariate_ax2};
use crate::curve::OrdinaryCurve;
use crate::fp::{FpTables, SplitMix64};
use crate::gs_list_decode::{eval_poly_fp, guruswami_sudan_list_decode};

#[derive(Clone, Debug)]
pub struct PlantedControlOutcome {
    pub prime_p: u16,
    pub order_n: u32,
    pub stream: &'static str,
    pub degree_d: usize,
    pub target_planted_size: usize,
    pub actual_planted_size: usize,
    pub window_x_max: u16,
    pub gs_certified_threshold: usize,
    pub blind_recovered_exact_poly: bool,
    pub recovered_agreement: usize,
}

#[derive(Clone, Debug)]
pub struct PlantedDlpSolveStats {
    pub prime_p: u16,
    pub order_n: u32,
    pub stream: &'static str,
    pub planted_size: usize,
    pub n_trials: usize,
    pub verified_solves: usize,
    pub mean_group_ops: f64,
    pub median_group_ops: f64,
    pub sqrt_n: f64,
    pub ratio_vs_sqrt_n: f64,
}

/// Build planted `alpha = 0.65` coordinate-encoding bijection `phi_plant : {1..n-1} -> E(F_p)*`,
/// run blind Guruswami-Sudan list-decoding to recover `f_plant`, and (for `d == 2`) execute
/// `dlp_trials` blind synthetic DLP solves via random self-reduction `[r_i]G_plant + Q in D_plant`.
pub fn run_planted_alpha065_control(
    fp: &FpTables,
    curve: &OrdinaryCurve,
    stream_name: &'static str,
    d: usize,
    alpha: f64,
    dlp_trials: usize,
    seed: u64,
) -> (PlantedControlOutcome, Option<PlantedDlpSolveStats>) {
    let p = fp.p;
    let n = curve.order_n;
    let m = (n - 1) as usize;
    let target_size = ((n as f64).powf(alpha).ceil() as usize).min(m / 2);

    let mut rng = SplitMix64::new(seed);

    // Collect distinct-x canonical half-branch points (y <= (p - 1) / 2), sorted by ascending x(P).
    let half_y = (p - 1) / 2;
    let mut branch_indices: Vec<usize> = (0..m)
        .filter(|&idx| curve.pts_y[idx] <= half_y)
        .collect();
    branch_indices.sort_by_key(|&idx| curve.pts_x[idx]);

    // Pick a secret degree-d polynomial f_plant(X) with leading coeff != 0 that plants >= target_size
    // distinct valid scalars k in 1..n across small-x branch points.
    let (f_plant, planted_logs, actual_planted, window_x_max, scalar_to_pt_idx) = loop {
        let mut coeffs = vec![0u16; d + 1];
        for c in coeffs.iter_mut().take(d) {
            *c = rng.gen_range(p as usize) as u16;
        }
        coeffs[d] = (rng.gen_range((p - 1) as usize) + 1) as u16;

        let mut used_scalar = vec![false; n as usize];
        let mut assigned_log = vec![0u32; m];
        let mut scalar_to_pt = vec![usize::MAX; n as usize];
        let mut count = 0usize;
        let mut x_max = 0u16;

        for &pt_idx in &branch_indices {
            let x = curve.pts_x[pt_idx];
            let k_cand = eval_poly_fp(fp, &coeffs, x) as u32;
            if k_cand >= 1 && k_cand < n && !used_scalar[k_cand as usize] {
                used_scalar[k_cand as usize] = true;
                assigned_log[pt_idx] = k_cand;
                scalar_to_pt[k_cand as usize] = pt_idx;
                x_max = x;
                count += 1;
                if count == target_size {
                    break;
                }
            }
        }

        if count == target_size {
            // Assign remaining unassigned scalars uniformly at random to the remaining m - count points
            let mut rem_scalars: Vec<u32> = (1..n)
                .filter(|&s| !used_scalar[s as usize])
                .collect();
            rng.shuffle(&mut rem_scalars);
            let mut ptr = 0usize;
            for (pt_idx, slot) in assigned_log.iter_mut().enumerate() {
                if *slot == 0 {
                    let s = rem_scalars[ptr];
                    ptr += 1;
                    *slot = s;
                    scalar_to_pt[s as usize] = pt_idx;
                }
            }
            assert_eq!(ptr, rem_scalars.len());
            break (coeffs, assigned_log, count, x_max, scalar_to_pt);
        }
    };

    // Stage 1: Blind Guruswami-Sudan list-decoding on the full unlabelled graph (pts_x, planted_logs)
    let gs = guruswami_sudan_list_decode(fp, &curve.pts_x, &planted_logs, d);
    let mut recovered_exact = false;
    let mut recovered_agree = 0usize;
    let mut recovered_poly = Vec::new();
    for (cand_poly, agree) in &gs.decoded_polys {
        let mut padded = cand_poly.clone();
        padded.resize(d + 1, 0);
        if padded == f_plant {
            recovered_exact = true;
            recovered_agree = *agree;
            recovered_poly = padded;
            break;
        }
    }
    if !recovered_exact && !gs.decoded_polys.is_empty() {
        recovered_agree = gs.decoded_polys[0].1;
    }

    let outcome = PlantedControlOutcome {
        prime_p: p,
        order_n: n,
        stream: stream_name,
        degree_d: d,
        target_planted_size: target_size,
        actual_planted_size: actual_planted,
        window_x_max,
        gs_certified_threshold: gs.certified_threshold,
        blind_recovered_exact_poly: recovered_exact,
        recovered_agreement: recovered_agree,
    };

    if d != 2 || !recovered_exact {
        return (outcome, None);
    }

    // Stage 2: Blind synthetic DLP random self-reduction in G_plant using ONLY the blind-recovered
    // hint polynomial `recovered_poly` and the coordinate recognizer `x(R) <= window_x_max && y(R) <= half_y`!
    // Each probe step computes `R_i = [r_i]G_plant + Q` (1 group step in the generic group oracle;
    // implemented as an incremental random walk / shift `R_i` with charged group op = 1 per probe,
    // plus 1 certification scalar-mul op only when the coordinate recognizer triggers!).
    let mut ops_per_solve = Vec::with_capacity(dlp_trials);
    let mut verified_solves = 0usize;

    for _trial in 0..dlp_trials {
        let secret_k = (rng.gen_range(m) + 1) as u32;
        let target_pt_idx = scalar_to_pt_idx[secret_k as usize];
        assert_eq!(planted_logs[target_pt_idx], secret_k);

        let mut charged_group_ops = 0u64;
        let recovered_k = loop {
            let r_shift = rng.gen_range(n as usize) as u32;
            // Group oracle query: R = [r_shift]G_plant + Q (1 group operation)
            charged_group_ops += 1;
            let r_scalar = ((secret_k as u64 + r_shift as u64) % (n as u64)) as u32;
            if r_scalar == 0 {
                // Hit identity O -> log_G(Q) == -r_shift mod n directly!
                break (n - (r_shift % n)) % n;
            }
            let r_pt_idx = scalar_to_pt_idx[r_scalar as usize];
            let rx = curve.pts_x[r_pt_idx];
            let ry = curve.pts_y[r_pt_idx];

            // Cheap O(1) coordinate recognizer chi(R): small-x half-branch window!
            if rx <= window_x_max && ry <= half_y {
                let k_hat = eval_poly_fp(fp, &recovered_poly, rx) as u32;
                if k_hat >= 1 && k_hat < n {
                    // Self-certifying check [k_hat]G_plant == R (Lemma V: 1 oracle check)
                    charged_group_ops += 1;
                    if scalar_to_pt_idx[k_hat as usize] == r_pt_idx {
                        let k_rec = (k_hat + n - (r_shift % n)) % n;
                        break k_rec;
                    }
                }
            }
        };

        // Independent end-to-end verification: [recovered_k]G_plant == Q
        if recovered_k >= 1
            && recovered_k < n
            && scalar_to_pt_idx[recovered_k as usize] == target_pt_idx
        {
            verified_solves += 1;
        }
        ops_per_solve.push(charged_group_ops);
    }

    ops_per_solve.sort_unstable();
    let mean_group_ops =
        (ops_per_solve.iter().sum::<u64>() as f64) / (ops_per_solve.len() as f64);
    let mid = ops_per_solve.len() / 2;
    let median_group_ops = if ops_per_solve.len().is_multiple_of(2) {
        (ops_per_solve[mid - 1] + ops_per_solve[mid]) as f64 / 2.0
    } else {
        ops_per_solve[mid] as f64
    };
    let sqrt_n = (n as f64).sqrt();

    let stats = PlantedDlpSolveStats {
        prime_p: p,
        order_n: n,
        stream: stream_name,
        planted_size: actual_planted,
        n_trials: dlp_trials,
        verified_solves,
        mean_group_ops,
        median_group_ops,
        sqrt_n,
        ratio_vs_sqrt_n: mean_group_ops / sqrt_n,
    };
    (outcome, Some(stats))
}

#[derive(Clone, Debug)]
pub struct WindowMetrics {
    pub subset_size_full: usize,
    pub subset_size_half: usize,
    pub x_cutoff: u16,
    pub a_win_lin: u16,
    pub a_win_quad_x: u16,
    pub a_win_mod_n_lin: u16,
    pub bit_walsh_max_z: f64,
    pub fourier_weyl_max: f64,
}

/// Exact `mod n` affine linear agreement on `D_alpha`:
/// `max_{(a, b) in (Z/nZ)^2} |{P in D_alpha : log_G(P) == a * x(P) + b (mod n)}|`.
fn exact_mod_n_linear_agreement(order_n: u32, xs: &[u16], logs: &[u32]) -> u16 {
    let nu = order_n as usize;
    let m = xs.len();
    if m == 0 {
        return 0;
    }
    let mut rem: Vec<u32> = logs.iter().map(|&k| k % order_n).collect();
    let mut hist = vec![0u16; nu];
    let mut best = 0u16;

    for _a in 0..nu {
        hist.fill(0);
        for i in 0..m {
            let r = rem[i] as usize;
            let cnt = hist[r] + 1;
            hist[r] = cnt;
            if cnt > best {
                best = cnt;
            }
            let xi = (xs[i] as u32) % order_n;
            rem[i] = if rem[i] >= xi {
                rem[i] - xi
            } else {
                rem[i] + order_n - xi
            };
        }
    }
    best
}

/// Exhaustive Walsh-Hadamard `F_2`-linear bit correlation peak on `D_alpha^+`:
/// `max_{0 <= b < L, 0 <= u < 2^L} |#{P : parity(u & x(P)) == bit_b(k)} - M/2| / sqrt(M / 4)`.
fn walsh_linear_bit_peak(order_n: u32, xs_half: &[u16], logs_half: &[u32]) -> f64 {
    let m = xs_half.len();
    if m == 0 {
        return 0.0;
    }
    let bits_l = (32 - (order_n - 1).leading_zeros()).min(12) as usize;
    let mask_cap = 1usize << bits_l;
    let denom = ((m as f64) * 0.25).sqrt();

    // Aggregate +/-1 weights by x value first (`w_b[x] in {-1, 0, +1}`) so FWHT runs in O(L * 2^L)!
    let mut max_abs = 0.0f64;
    let mut f = vec![0i32; mask_cap];

    for b in 0..bits_l {
        f.fill(0);
        for (&x, &k) in xs_half.iter().zip(logs_half.iter()) {
            let x_idx = (x as usize) & (mask_cap - 1);
            let kb = ((k >> b) & 1) as i32;
            // (-1)^{bit_b(k)}: +1 when kb == 0, -1 when kb == 1
            f[x_idx] += if kb == 0 { 1 } else { -1 };
        }
        // In-place Fast Walsh-Hadamard Transform: F[u] = sum_x (-1)^{popcnt(u & x)} f[x]
        // Note: sum_{P} [parity(u & x) == kb] - M/2 == 0.5 * sum_{P} (-1)^{parity(u & x) ^ kb} == 0.5 * F[u]!
        let mut len = 1usize;
        while len < mask_cap {
            let step = len << 1;
            for base in (0..mask_cap).step_by(step) {
                for j in 0..len {
                    let u_val = f[base + j];
                    let v_val = f[base + j + len];
                    f[base + j] = u_val + v_val;
                    f[base + j + len] = u_val - v_val;
                }
            }
            len = step;
        }
        for &fu in &f {
            let z = (0.5 * (fu.abs() as f64)) / denom;
            if z > max_abs {
                max_abs = z;
            }
        }
    }
    max_abs
}

/// Peak normalized Weyl exponential sum `max_{1 <= h <= min(64, (n-1)/2)} |sum exp(2 pi i h k / n)| / sqrt(|D^+|)`.
fn fourier_weyl_peak(order_n: u32, logs_half: &[u32]) -> f64 {
    let m = logs_half.len();
    if m == 0 {
        return 0.0;
    }
    let h_max = (((order_n - 1) / 2) as usize).min(64);
    let inv_n_tau = std::f64::consts::TAU / (order_n as f64);
    let norm = (m as f64).sqrt();
    let mut peak = 0.0f64;

    for h in 1..=h_max {
        let freq = (h as f64) * inv_n_tau;
        let mut re = 0.0f64;
        let mut im = 0.0f64;
        for &k in logs_half {
            let (s, c) = (freq * (k as f64)).sin_cos();
            re += c;
            im += s;
        }
        let mag = (re * re + im * im).sqrt() / norm;
        if mag > peak {
            peak = mag;
        }
    }
    peak
}

/// Evaluate all Panel 2 small-`x` window statistics for `D_alpha = {P : x(P) < ceil(p^alpha)}`.
#[cfg(test)]
pub fn evaluate_small_x_window(
    fp: &FpTables,
    order_n: u32,
    pts_x: &[u16],
    pts_y: &[u16],
    logs: &[u32],
    alpha: f64,
) -> WindowMetrics {
    let p = fp.p;
    let x_cutoff = ((p as f64).powf(alpha).ceil() as u16).min(p);
    let half_y = (p - 1) / 2;

    let mut win_x = Vec::new();
    let mut win_y = Vec::new();
    let mut win_k = Vec::new();

    let mut half_x = Vec::new();
    let mut half_k = Vec::new();

    for i in 0..pts_x.len() {
        if pts_x[i] < x_cutoff {
            win_x.push(pts_x[i]);
            win_y.push(pts_y[i]);
            win_k.push(logs[i]);
            if pts_y[i] <= half_y {
                half_x.push(pts_x[i]);
                half_k.push(logs[i]);
            }
        }
    }

    let a_win_lin = exact_bivariate_a1(fp, &win_x, &win_y, &win_k, false).0;
    let a_win_quad_x = exact_univariate_ax2(fp, &win_x, &win_k, false);
    let a_win_mod_n_lin = exact_mod_n_linear_agreement(order_n, &win_x, &win_k);
    let bit_walsh_max_z = walsh_linear_bit_peak(order_n, &half_x, &half_k);
    let fourier_weyl_max = fourier_weyl_peak(order_n, &half_k);

    WindowMetrics {
        subset_size_full: win_x.len(),
        subset_size_half: half_x.len(),
        x_cutoff,
        a_win_lin,
        a_win_quad_x,
        a_win_mod_n_lin,
        bit_walsh_max_z,
        fourier_weyl_max,
    }
}

/// Batch evaluate Panel 2 small-`x` window statistics across `[Gamma_E, Gamma_perm_0..R-1]`
/// on 64 workers (`~30x` faster at `p = 2053`!).
pub fn evaluate_small_x_window_batch(
    fp: &FpTables,
    order_n: u32,
    pts_x: &[u16],
    pts_y: &[u16],
    logs_batch: &[&[u32]],
    alpha: f64,
) -> Vec<WindowMetrics> {
    let p = fp.p;
    let x_cutoff = ((p as f64).powf(alpha).ceil() as u16).min(p);
    let half_y = (p - 1) / 2;

    let mut win_indices = Vec::new();
    let mut half_indices = Vec::new();
    let mut win_x = Vec::new();
    let mut win_y = Vec::new();
    let mut half_x = Vec::new();

    for i in 0..pts_x.len() {
        if pts_x[i] < x_cutoff {
            win_indices.push(i);
            win_x.push(pts_x[i]);
            win_y.push(pts_y[i]);
            if pts_y[i] <= half_y {
                half_indices.push(i);
                half_x.push(pts_x[i]);
            }
        }
    }

    let win_ks: Vec<Vec<u32>> = logs_batch
        .iter()
        .map(|&logs| win_indices.iter().map(|&idx| logs[idx]).collect())
        .collect();
    let win_k_refs: Vec<&[u32]> = win_ks.iter().map(|v| v.as_slice()).collect();

    let (lin_batch, _) = exact_bivariate_a1_batch(fp, &win_x, &win_y, &win_k_refs);
    let quad_batch = exact_univariate_ax2_batch(fp, &win_x, &win_k_refs);

    let half_ks: Vec<Vec<u32>> = logs_batch
        .iter()
        .map(|&logs| half_indices.iter().map(|&idx| logs[idx]).collect())
        .collect();

    std::thread::scope(|s| {
        let win_x_ref = &win_x;
        let half_x_ref = &half_x;
        let handles: Vec<_> = (0..logs_batch.len())
            .map(|g_idx| {
                let wk = &win_ks[g_idx];
                let hk = &half_ks[g_idx];
                let a_lin = lin_batch[g_idx];
                let a_quad = quad_batch[g_idx];
                s.spawn(move || {
                    let a_win_mod_n_lin = exact_mod_n_linear_agreement(order_n, win_x_ref, wk);
                    let bit_walsh_max_z = walsh_linear_bit_peak(order_n, half_x_ref, hk);
                    let fourier_weyl_max = fourier_weyl_peak(order_n, hk);
                    WindowMetrics {
                        subset_size_full: win_x_ref.len(),
                        subset_size_half: half_x_ref.len(),
                        x_cutoff,
                        a_win_lin: a_lin,
                        a_win_quad_x: a_quad,
                        a_win_mod_n_lin,
                        bit_walsh_max_z,
                        fourier_weyl_max,
                    }
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().expect("win batch")).collect()
    })
}
