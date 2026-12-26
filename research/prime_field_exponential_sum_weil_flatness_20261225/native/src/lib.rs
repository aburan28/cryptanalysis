#![forbid(unsafe_code)]

pub mod ec;
pub mod fft;
pub mod prng;
pub mod stats;

use ec::{
    add_mod, inv_mod_u64, legendre_u64, mul_mod_u64, sample_cold_prime_curve,
    sample_composite_curve, sample_prime_bits, sub_mod, Curve, FieldCounter, Point,
};
use fft::{dft_bluestein, dft_direct_subset, Complex};
use prng::{SeedConfig, SplitMix64};
use stats::{mi_bc_bits, ols_fit, quantile_bins, roc_auc, OlsResult};
use std::f64::consts::PI;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Panel 1: Exact Gauss Sums, Kloosterman Weil Bound, & F_p^+ Additive Dirac
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct GaussRow {
    pub p: u64,
    pub mod4: u64,
    pub re: f64,
    pub im: f64,
    pub norm_sq: f64,
    pub abs_err: f64,
    pub phase_err: f64,
    pub passed: bool,
}

#[derive(Clone, Debug)]
pub struct KloostermanSummary {
    pub total_triples: usize,
    pub weil_passed: usize,
    pub weil_violations: usize,
    pub max_abs_im: f64,
    pub max_ratio_2sqrtp: f64,
    pub symmetry_checked: usize,
    pub symmetry_max_err: f64,
    pub scaling_checked: usize,
    pub scaling_max_err: f64,
    pub st_mean: f64,
    pub st_var: f64,
    pub st_m4: f64,
    pub st_hist_10: Vec<f64>,
    pub st_theory_10: Vec<f64>,
    pub st_ks_stat: f64,
}

#[derive(Clone, Debug)]
pub struct FpAdditiveRow {
    pub bits: u32,
    pub p: u64,
    pub g: u64,
    pub k_secret: u64,
    pub k_rec: u64,
    pub verified: bool,
    pub peak_freq: u64,
    pub norm_amp: f64,
    pub peak_over_sqrtp: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub gauss_rows: Vec<GaussRow>,
    pub gauss_passed: usize,
    pub gauss_max_abs_err: f64,
    pub kloosterman: KloostermanSummary,
    pub fp_additive_rows: Vec<FpAdditiveRow>,
    pub fp_additive_verified: usize,
    pub fp_min_norm_amp: f64,
    pub fp_max_norm_amp_err: f64,
    pub fp_min_peak_over_sqrtp: f64,
    pub fp_max_peak_over_sqrtp: f64,
    pub fp_min_z_rayleigh: f64,
}

pub fn quadratic_gauss_sum(p: u64) -> Complex {
    let pf = p as f64;
    let mut acc = Complex::ZERO;
    for x in 1..p {
        let leg = legendre_u64(x, p) as f64;
        let ang = 2.0 * PI * (x as f64) / pf;
        acc = acc.cadd(Complex::cis(ang).scale(leg));
    }
    acc
}

pub fn kloosterman_sum(a: u64, b: u64, p: u64) -> Complex {
    let pf = p as f64;
    let a = a % p;
    let b = b % p;
    let mut acc = Complex::ZERO;
    for x in 1..p {
        let x_inv = inv_mod_u64(x, p);
        let arg = add_mod(mul_mod_u64(a, x, p), mul_mod_u64(b, x_inv, p), p);
        let ang = 2.0 * PI * (arg as f64) / pf;
        acc = acc.cadd(Complex::cis(ang));
    }
    acc
}

/// Sato-Tate semicircular CDF F(t) = 0.5 + (t*sqrt(1-t^2) + asin(t)) / pi on [-1, 1].
fn sato_tate_cdf(t: f64) -> f64 {
    let t = t.clamp(-1.0, 1.0);
    0.5 + (t * (1.0 - t * t).max(0.0).sqrt() + t.asin()) / PI
}

pub fn run_panel1(cfg: &SeedConfig) -> Panel1Result {
    // 1A. Exact quadratic Gauss sums across 24 odd primes
    let mut gauss_rows = Vec::with_capacity(cfg.panel1_gauss_primes.len());
    let mut gauss_passed = 0usize;
    let mut gauss_max_abs_err = 0.0f64;
    for &p in &cfg.panel1_gauss_primes {
        let g = quadratic_gauss_sum(p);
        let nsq = g.norm_sq();
        let abs_err = (nsq - (p as f64)).abs();
        let mod4 = p % 4;
        let phase_err = if mod4 == 1 { g.im.abs() } else { g.re.abs() };
        let passed = abs_err < 1e-9 && phase_err < 1e-9;
        if passed {
            gauss_passed += 1;
        }
        gauss_max_abs_err = gauss_max_abs_err.max(abs_err);
        gauss_rows.push(GaussRow {
            p,
            mod4,
            re: g.re,
            im: g.im,
            norm_sq: nsq,
            abs_err,
            phase_err,
            passed,
        });
    }

    // 1B. Exact Kloosterman sums across 2,400 (a, b, p) triples
    let mut rng_kl = SplitMix64::new(cfg.panel1_kloosterman);
    let mut total_triples = 0usize;
    let mut weil_passed = 0usize;
    let mut weil_violations = 0usize;
    let mut max_abs_im = 0.0f64;
    let mut max_ratio_2sqrtp = 0.0f64;
    let mut sym_checked = 0usize;
    let mut sym_max_err = 0.0f64;
    let mut scale_checked = 0usize;
    let mut scale_max_err = 0.0f64;
    let mut norm_vals = Vec::with_capacity(
        cfg.panel1_gauss_primes.len() * cfg.panel1_kloosterman_pairs_per_prime,
    );

    for &p in &cfg.panel1_gauss_primes {
        let bound = 2.0 * (p as f64).sqrt();
        for idx in 0..cfg.panel1_kloosterman_pairs_per_prime {
            let a = rng_kl.next_range(1, p);
            let b = rng_kl.next_range(1, p);
            let kl = kloosterman_sum(a, b, p);
            let mag = kl.abs();
            total_triples += 1;
            max_abs_im = max_abs_im.max(kl.im.abs());
            let ratio = mag / bound;
            max_ratio_2sqrtp = max_ratio_2sqrtp.max(ratio);
            if mag <= bound + 1e-11 {
                weil_passed += 1;
            } else {
                weil_violations += 1;
            }
            norm_vals.push(kl.re / bound);

            // Cross-check Kloosterman symmetry & scaling invariance on first 10 pairs per prime
            if idx < 10 {
                let kl_sym = kloosterman_sum(b, a, p);
                sym_max_err = sym_max_err.max((kl.re - kl_sym.re).abs());
                sym_checked += 1;
                let c = rng_kl.next_range(1, p);
                let c_inv = inv_mod_u64(c, p);
                let kl_sc = kloosterman_sum(mul_mod_u64(a, c, p), mul_mod_u64(b, c_inv, p), p);
                scale_max_err = scale_max_err.max((kl.re - kl_sc.re).abs());
                scale_checked += 1;
            }
        }
    }

    let nf = norm_vals.len() as f64;
    let st_mean = norm_vals.iter().sum::<f64>() / nf;
    let st_var = norm_vals
        .iter()
        .map(|&v| (v - st_mean) * (v - st_mean))
        .sum::<f64>()
        / nf;
    let st_m4 = norm_vals.iter().map(|&v| v.powi(4)).sum::<f64>() / nf;

    let mut hist_counts = [0usize; 10];
    for &v in &norm_vals {
        let bin = (((v + 1.0) * 5.0).floor() as isize).clamp(0, 9) as usize;
        hist_counts[bin] += 1;
    }
    let st_hist_10: Vec<f64> = hist_counts.iter().map(|&c| (c as f64) / nf).collect();
    let st_theory_10: Vec<f64> = (0..10)
        .map(|i| {
            let lo = -1.0 + 0.2 * (i as f64);
            let hi = lo + 0.2;
            sato_tate_cdf(hi) - sato_tate_cdf(lo)
        })
        .collect();

    let mut sorted_t = norm_vals.clone();
    sorted_t.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mut st_ks_stat = 0.0f64;
    for (i, &t) in sorted_t.iter().enumerate() {
        let f_th = sato_tate_cdf(t);
        let f_emp_hi = ((i + 1) as f64) / nf;
        let f_emp_lo = (i as f64) / nf;
        st_ks_stat = st_ks_stat
            .max((f_emp_hi - f_th).abs())
            .max((f_emp_lo - f_th).abs());
    }

    let kloosterman = KloostermanSummary {
        total_triples,
        weil_passed,
        weil_violations,
        max_abs_im,
        max_ratio_2sqrtp,
        symmetry_checked: sym_checked,
        symmetry_max_err: sym_max_err,
        scaling_checked: scale_checked,
        scaling_max_err: scale_max_err,
        st_mean,
        st_var,
        st_m4,
        st_hist_10,
        st_theory_10,
        st_ks_stat,
    };

    // 1C. Exact F_p^+ Additive Fourier Dirac Spike (20 instances, 10b..14b)
    let mut rng_fp = SplitMix64::new(cfg.panel1_fp_additive);
    let mut fp_rows = Vec::with_capacity(cfg.panel1_fp_additive_bits.len());
    let mut fp_verified = 0usize;
    let mut fp_min_norm_amp = f64::INFINITY;
    let mut fp_max_norm_amp_err = 0.0f64;
    let mut fp_min_peak_over_sqrtp = f64::INFINITY;
    let mut fp_max_peak_over_sqrtp = 0.0f64;

    for &bits in &cfg.panel1_fp_additive_bits {
        let p = sample_prime_bits(bits, &mut rng_fp);
        let g = rng_fp.next_range(2, p - 1);
        let k_secret = rng_fp.next_range(2, p - 1);
        let q_val = mul_mod_u64(k_secret, g, p);

        let t0 = Instant::now();
        let pf = p as f64;
        let mut seq = Vec::with_capacity(p as usize);
        let mut xk = 0u64;
        for _ in 0..p {
            let ang = 2.0 * PI * (xk as f64) / pf;
            seq.push(Complex::cis(ang));
            xk = add_mod(xk, g, p);
        }
        let spec = dft_bluestein(&seq, -1.0);
        let mut best_c = 0usize;
        let mut best_mag = -1.0f64;
        for (c, v) in spec.iter().enumerate() {
            let m = v.abs();
            if m > best_mag {
                best_mag = m;
                best_c = c;
            }
        }
        let c_star = best_c as u64;
        let k_rec = if c_star > 0 {
            mul_mod_u64(q_val, inv_mod_u64(c_star, p), p)
        } else {
            0
        };
        let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
        let verified = k_rec == k_secret && mul_mod_u64(k_rec, g, p) == q_val;
        if verified {
            fp_verified += 1;
        }
        let norm_amp = best_mag / pf;
        let peak_over_sqrtp = best_mag / pf.sqrt();
        fp_min_norm_amp = fp_min_norm_amp.min(norm_amp);
        fp_max_norm_amp_err = fp_max_norm_amp_err.max((norm_amp - 1.0).abs());
        fp_min_peak_over_sqrtp = fp_min_peak_over_sqrtp.min(peak_over_sqrtp);
        fp_max_peak_over_sqrtp = fp_max_peak_over_sqrtp.max(peak_over_sqrtp);

        fp_rows.push(FpAdditiveRow {
            bits,
            p,
            g,
            k_secret,
            k_rec,
            verified,
            peak_freq: c_star,
            norm_amp,
            peak_over_sqrtp,
            wall_ms,
        });
    }

    let ray_mean = (PI / 4.0).sqrt();
    let ray_std = (1.0 - PI / 4.0).sqrt();
    let fp_min_z_rayleigh = (fp_min_peak_over_sqrtp - ray_mean) / ray_std;

    Panel1Result {
        gauss_rows,
        gauss_passed,
        gauss_max_abs_err,
        kloosterman,
        fp_additive_rows: fp_rows,
        fp_additive_verified: fp_verified,
        fp_min_norm_amp,
        fp_max_norm_amp_err,
        fp_min_peak_over_sqrtp,
        fp_max_peak_over_sqrtp,
        fp_min_z_rayleigh,
    }
}

// ---------------------------------------------------------------------------
// Panel 2: Composite-Order Subgroup d | #E(F_p) Periodic Fourier Spikes
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub d: u64,
    pub r: u64,
    pub k_secret: u64,
    pub k_mod_d_true: u64,
    pub k_mod_d_rec: u64,
    pub exact_rec: bool,
    pub fx_peak_freq: u64,
    pub fx_peak_is_harmonic: bool,
    pub fx_peak_over_sqrtn: f64,
    pub fx_peak_z_rayleigh: f64,
    pub coset_peak_mag: f64,
    pub coset_peak_z_rayleigh: f64,
    pub auc: f64,
    pub auc_targets: usize,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub rows: Vec<Panel2Row>,
    pub exact_rec_count: usize,
    pub harmonic_peak_count: usize,
    pub min_fx_z_rayleigh: f64,
    pub min_coset_z_rayleigh: f64,
    pub min_auc: f64,
    pub mean_auc: f64,
    pub total_auc_targets: usize,
}

pub fn run_panel2(cfg: &SeedConfig) -> Panel2Result {
    let mut rng_c = SplitMix64::new(cfg.panel2_composite_curves);
    let mut rng_t = SplitMix64::new(cfg.panel2_composite_targets);
    let mut rows = Vec::with_capacity(cfg.panel2_composite_spec.len());
    let mut exact_rec_count = 0usize;
    let mut harmonic_peak_count = 0usize;
    let mut min_fx_z = f64::INFINITY;
    let mut min_coset_z = f64::INFINITY;
    let mut min_auc = f64::INFINITY;
    let mut sum_auc = 0.0f64;
    let mut total_auc_targets = 0usize;

    // Rayleigh flat-null mean and std for |F(c)| / sqrt(N)
    let ray_mean = (PI / 4.0).sqrt(); // 0.8862269
    let ray_std = (1.0 - PI / 4.0).sqrt(); // 0.4632514

    for spec in &cfg.panel2_composite_spec {
        let curve = sample_composite_curve(spec.bits, spec.d, &mut rng_c);
        let n = curve.n;
        let d = spec.d;
        let r = n / d;
        let k_secret = rng_t.next_range(2, n - 1);
        let q = curve.scalar_mul(k_secret, curve.g);

        let t0 = Instant::now();
        // Subgroup generator H = [r]G of exact order d, and projected target [r]Q = [k mod d]H
        let h_gen = curve.scalar_mul(r, curve.g);
        let rq = curve.scalar_mul(r, q);

        // Precompute the d projected subgroup points [u]H for u = 0..d-1
        let mut sub_pts = Vec::with_capacity(d as usize);
        let mut cur = Point::INF;
        for _ in 0..d {
            sub_pts.push(cur);
            cur = curve.add(cur, h_gen);
        }

        // 1. Exact Z/NZ DFT of x-coordinate additive character restricted to the d-periodic subgroup
        let pf = curve.p as f64;
        let mut fx_seq = Vec::with_capacity(n as usize);
        let mut coset_seq = Vec::with_capacity(n as usize);
        for k in 0..(n as usize) {
            let pt = sub_pts[k % (d as usize)];
            let fx_val = if pt.inf {
                Complex::ONE
            } else {
                Complex::cis(2.0 * PI * (pt.x as f64) / pf)
            };
            fx_seq.push(fx_val);
            coset_seq.push(if pt == rq { Complex::ONE } else { Complex::ZERO });
        }
        let fx_spec = dft_bluestein(&fx_seq, -1.0);
        let coset_spec = dft_bluestein(&coset_seq, -1.0);

        // Find maximum non-DC spike of fx_spec
        let mut best_c = 1usize;
        let mut best_mag = -1.0f64;
        for (c, v) in fx_spec.iter().enumerate().skip(1) {
            let m = v.abs();
            if m > best_mag {
                best_mag = m;
                best_c = c;
            }
        }
        let fx_peak_is_harmonic = (best_c as u64).is_multiple_of(r);
        let sqrtn = (n as f64).sqrt();
        let fx_peak_over_sqrtn = best_mag / sqrtn;
        let fx_peak_z = (fx_peak_over_sqrtn - ray_mean) / ray_std;

        // Recover k mod d directly from the phase of the first harmonic c = r of coset_spec
        let h1 = coset_spec[r as usize];
        let coset_peak_mag = h1.abs();
        // Flat Parseval energy of coset indicator has sum |F|^2 = N * r, so flat scale is sqrt(r)
        let coset_peak_z = (coset_peak_mag / (r as f64).sqrt() - ray_mean) / ray_std;
        let mut phase = -h1.arg() * (d as f64) / (2.0 * PI);
        while phase < -0.5 {
            phase += d as f64;
        }
        let k_mod_d_rec = (phase.round() as i64).rem_euclid(d as i64) as u64;
        let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

        let k_mod_d_true = k_secret % d;
        let exact_rec = k_mod_d_rec == k_mod_d_true;
        if exact_rec {
            exact_rec_count += 1;
        }
        if fx_peak_is_harmonic {
            harmonic_peak_count += 1;
        }
        min_fx_z = min_fx_z.min(fx_peak_z);
        min_coset_z = min_coset_z.min(coset_peak_z);

        // Evaluate coset-discrimination AUC across 200 targets on binary label (k mod d < d/2)
        let mut scores = Vec::with_capacity(cfg.panel2_auc_targets_per_curve);
        let mut labels = Vec::with_capacity(cfg.panel2_auc_targets_per_curve);
        let half_d = d / 2;
        for _ in 0..cfg.panel2_auc_targets_per_curve {
            let kt = rng_t.next_range(1, n);
            let qt = curve.scalar_mul(kt, curve.g);
            let rqt = curve.scalar_mul(r, qt);
            // Match via harmonic phase projection sum_{u=0}^{d-1} 1_{[u]H = [r]Qt} * e_d(-u)
            let mut h_val = Complex::ZERO;
            for (u, &sp) in sub_pts.iter().enumerate() {
                if sp == rqt {
                    h_val = Complex::cis(-2.0 * PI * (u as f64) / (d as f64));
                    break;
                }
            }
            let mut ph = -h_val.arg() * (d as f64) / (2.0 * PI);
            while ph < -0.5 {
                ph += d as f64;
            }
            let u_rec = (ph.round() as i64).rem_euclid(d as i64) as u64;
            // Higher score for u_rec <= half_d (matching binary label)
            scores.push(if u_rec <= half_d { 1.0 } else { 0.0 });
            labels.push((kt % d) <= half_d);
        }
        let auc = roc_auc(&scores, &labels);
        min_auc = min_auc.min(auc);
        sum_auc += auc;
        total_auc_targets += cfg.panel2_auc_targets_per_curve;

        rows.push(Panel2Row {
            bits: spec.bits,
            p: curve.p,
            n,
            d,
            r,
            k_secret,
            k_mod_d_true,
            k_mod_d_rec,
            exact_rec,
            fx_peak_freq: best_c as u64,
            fx_peak_is_harmonic,
            fx_peak_over_sqrtn,
            fx_peak_z_rayleigh: fx_peak_z,
            coset_peak_mag,
            coset_peak_z_rayleigh: coset_peak_z,
            auc,
            auc_targets: cfg.panel2_auc_targets_per_curve,
            wall_ms,
        });
    }

    let mean_auc = sum_auc / (rows.len() as f64);
    Panel2Result {
        rows,
        exact_rec_count,
        harmonic_peak_count,
        min_fx_z_rayleigh: min_fx_z,
        min_coset_z_rayleigh: min_coset_z,
        min_auc,
        mean_auc,
        total_auc_targets,
    }
}

// ---------------------------------------------------------------------------
// Panel 3A: Cold Prime-Order E(F_p) Exhaustive Parseval & Kohel-Shparlinski
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel3aRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub parseval_max_rel_err: f64,
    pub bluestein_vs_direct_max_err: f64,
    pub max_s_over_sqrtn: f64,
    pub mean_mult_max_s_over_sqrtn: f64,
    pub max_s_over_n: f64,
    pub mean_s_over_n: f64,
    pub max_l_over_sqrtn: f64,
    pub max_l_over_n: f64,
    pub gumbel_pred_over_sqrtn: f64,
    pub macroscopic_spikes_gt5: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3aResult {
    pub rows: Vec<Panel3aRow>,
    pub total_additive_spectra: usize,
    pub total_legendre_spectra: usize,
    pub parseval_passed: usize,
    pub max_parseval_rel_err: f64,
    pub max_bluestein_direct_err: f64,
    pub min_max_s_over_sqrtn: f64,
    pub max_max_s_over_sqrtn: f64,
    pub min_max_l_over_sqrtn: f64,
    pub max_max_l_over_sqrtn: f64,
    pub total_macroscopic_spikes_gt5: usize,
    pub ols_max_s_over_n: OlsResult,
    pub ols_mean_s_over_n: OlsResult,
    pub ols_max_l_over_n: OlsResult,
}

pub fn run_panel3a(cfg: &SeedConfig) -> Panel3aResult {
    let mut rng_c = SplitMix64::new(cfg.panel3a_cold_curves);
    let mut rng_m = SplitMix64::new(cfg.panel3a_multipliers);
    let mut rows = Vec::with_capacity(cfg.panel3a_curve_bits.len());

    let mut total_add_spec = 0usize;
    let mut total_leg_spec = 0usize;
    let mut parseval_passed = 0usize;
    let mut global_max_parseval_err = 0.0f64;
    let mut global_max_direct_err = 0.0f64;
    let mut min_max_s = f64::INFINITY;
    let mut max_max_s = 0.0f64;
    let mut min_max_l = f64::INFINITY;
    let mut max_max_l = 0.0f64;
    let mut total_spikes_gt5 = 0usize;

    let mut xs_log2n = Vec::new();
    let mut ys_max_s_n = Vec::new();
    let mut ys_mean_s_n = Vec::new();
    let mut ys_max_l_n = Vec::new();

    for &bits in &cfg.panel3a_curve_bits {
        let curve = sample_cold_prime_curve(bits, &mut rng_c);
        let n = curve.n as usize;
        let nf = n as f64;
        let sqrtn = nf.sqrt();
        let pf = curve.p as f64;

        // Enumerate x([k]G) for k = 1..N-1
        let mut xs_coord = vec![0u64; n];
        let mut cur = curve.g;
        for slot in xs_coord.iter_mut().skip(1) {
            debug_assert!(!cur.inf);
            *slot = cur.x;
            cur = curve.add(cur, curve.g);
        }
        debug_assert!(cur.inf);

        // Multiplicative Legendre sum L(c) = sum_{k=1}^{N-1} (x([k]G)/p) e_N(c*k)
        let mut leg_seq = vec![Complex::ZERO; n];
        let mut nz_x_count = 0usize;
        for k in 1..n {
            let leg = legendre_u64(xs_coord[k], curve.p);
            if leg != 0 {
                nz_x_count += 1;
            }
            leg_seq[k] = Complex::new(leg as f64, 0.0);
        }
        let leg_spec = dft_bluestein(&leg_seq, 1.0);
        total_leg_spec += 1;
        let leg_parseval: f64 = leg_spec.iter().map(|v| v.norm_sq()).sum();
        let leg_expected = nf * (nz_x_count as f64);
        let mut curve_parseval_err = (leg_parseval - leg_expected).abs() / leg_expected;
        let max_l = leg_spec.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
        let max_l_over_sqrtn = max_l / sqrtn;
        let max_l_over_n = max_l / nf;
        min_max_l = min_max_l.min(max_l_over_sqrtn);
        max_max_l = max_max_l.max(max_l_over_sqrtn);

        // Additive exponential sums S(a, c) for K_mult multipliers a in F_p^*
        let mut curve_max_s_over_sqrtn = 0.0f64;
        let mut sum_mult_max_s = 0.0f64;
        let mut sum_mean_s_n = 0.0f64;
        let mut curve_direct_err = 0.0f64;
        let mut curve_spikes = 0usize;

        for m_idx in 0..cfg.panel3a_multipliers_per_curve {
            let a_mult = if m_idx == 0 {
                1u64
            } else {
                rng_m.next_range(2, curve.p)
            };
            let mut seq = vec![Complex::ZERO; n];
            for k in 1..n {
                let ax = mul_mod_u64(a_mult, xs_coord[k], curve.p);
                seq[k] = Complex::cis(2.0 * PI * (ax as f64) / pf);
            }
            let spec = dft_bluestein(&seq, 1.0);
            total_add_spec += 1;

            // Cross-check Bluestein vs direct O(N * K) DFT on first multiplier
            if m_idx == 0 {
                let k_check = cfg.panel3a_direct_crosscheck_k.min(n);
                let freqs: Vec<usize> = (0..k_check).map(|i| (i * n) / k_check).collect();
                let direct = dft_direct_subset(&seq, &freqs, 1.0);
                for (&c, &dval) in freqs.iter().zip(direct.iter()) {
                    let diff = spec[c].csub(dval).abs();
                    curve_direct_err = curve_direct_err.max(diff);
                }
            }

            let parseval: f64 = spec.iter().map(|v| v.norm_sq()).sum();
            let expected = nf * ((n - 1) as f64);
            let rel_err = (parseval - expected).abs() / expected;
            curve_parseval_err = curve_parseval_err.max(rel_err);
            if rel_err < 1e-7 {
                parseval_passed += 1;
            }

            let mut max_s = 0.0f64;
            let mut sum_abs = 0.0f64;
            for v in &spec {
                let mag = v.abs();
                if mag > max_s {
                    max_s = mag;
                }
                if mag / sqrtn > 5.0 {
                    curve_spikes += 1;
                }
                sum_abs += mag;
            }
            let r_sqrtn = max_s / sqrtn;
            curve_max_s_over_sqrtn = curve_max_s_over_sqrtn.max(r_sqrtn);
            sum_mult_max_s += r_sqrtn;
            sum_mean_s_n += (sum_abs / nf) / nf;
        }

        let mean_mult_max = sum_mult_max_s / (cfg.panel3a_multipliers_per_curve as f64);
        let mean_s_over_n = sum_mean_s_n / (cfg.panel3a_multipliers_per_curve as f64);
        let max_s_over_n = curve_max_s_over_sqrtn / sqrtn;
        global_max_parseval_err = global_max_parseval_err.max(curve_parseval_err);
        global_max_direct_err = global_max_direct_err.max(curve_direct_err);
        min_max_s = min_max_s.min(curve_max_s_over_sqrtn);
        max_max_s = max_max_s.max(curve_max_s_over_sqrtn);
        total_spikes_gt5 += curve_spikes;

        // Rayleigh/Gumbel extreme value over (N-1)/2 independent symmetric frequencies: sqrt(ln(N/2) + gamma)
        let gumbel_pred = ((nf / 2.0).ln() + 0.5772156649).sqrt();

        xs_log2n.push(nf.log2());
        ys_max_s_n.push(max_s_over_n.log2());
        ys_mean_s_n.push(mean_s_over_n.log2());
        ys_max_l_n.push(max_l_over_n.log2());

        rows.push(Panel3aRow {
            bits,
            p: curve.p,
            n: curve.n,
            parseval_max_rel_err: curve_parseval_err,
            bluestein_vs_direct_max_err: curve_direct_err,
            max_s_over_sqrtn: curve_max_s_over_sqrtn,
            mean_mult_max_s_over_sqrtn: mean_mult_max,
            max_s_over_n,
            mean_s_over_n,
            max_l_over_sqrtn,
            max_l_over_n,
            gumbel_pred_over_sqrtn: gumbel_pred,
            macroscopic_spikes_gt5: curve_spikes,
        });
    }

    Panel3aResult {
        rows,
        total_additive_spectra: total_add_spec,
        total_legendre_spectra: total_leg_spec,
        parseval_passed,
        max_parseval_rel_err: global_max_parseval_err,
        max_bluestein_direct_err: global_max_direct_err,
        min_max_s_over_sqrtn: min_max_s,
        max_max_s_over_sqrtn: max_max_s,
        min_max_l_over_sqrtn: min_max_l,
        max_max_l_over_sqrtn: max_max_l,
        total_macroscopic_spikes_gt5: total_spikes_gt5,
        ols_max_s_over_n: ols_fit(&xs_log2n, &ys_max_s_n),
        ols_mean_s_over_n: ols_fit(&xs_log2n, &ys_mean_s_n),
        ols_max_l_over_n: ols_fit(&xs_log2n, &ys_max_l_n),
    }
}

// ---------------------------------------------------------------------------
// Panel 3B: 28 Cold Curves (12b..18b), 28,000 Targets, MI_bc & M=128 SNR
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel3bCurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub mc_emp_var: f64,
    pub theory_inv_m: f64,
    pub theory_inv_n: f64,
    pub emp_snr: f64,
    pub auc_leg_parity: f64,
    pub auc_kloo_parity: f64,
    pub auc_walsh_parity: f64,
    pub auc_mc_parity: f64,
}

#[derive(Clone, Debug)]
pub struct ObservableStat {
    pub observable: String,
    pub target: String,
    pub auc: f64,
    pub mi_raw_bits: f64,
    pub mi_bc_bits: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3bResult {
    pub curves: Vec<Curve>,
    pub curve_rows: Vec<Panel3bCurveRow>,
    pub observables: Vec<ObservableStat>,
    pub total_targets: usize,
    pub mc_samples_m: usize,
    pub min_auc: f64,
    pub max_auc: f64,
    pub max_mi_bc_bits: f64,
    pub mean_mc_emp_var: f64,
    pub inv_m_theory: f64,
    pub ols_snr_vs_log2n: OlsResult,
}

pub fn run_panel3b(cfg: &SeedConfig) -> Panel3bResult {
    let mut rng_c = SplitMix64::new(cfg.panel3b_cold_curves);
    let mut rng_t = SplitMix64::new(cfg.panel3b_targets);
    let mut rng_s = SplitMix64::new(cfg.panel3b_mc_shifts);

    let m_samples = cfg.panel3b_mc_samples_m;
    let n_per_curve = cfg.panel3b_targets_per_curve;
    let total_targets = cfg.panel3b_curve_bits.len() * n_per_curve;

    let mut curves = Vec::with_capacity(cfg.panel3b_curve_bits.len());
    let mut curve_rows = Vec::with_capacity(cfg.panel3b_curve_bits.len());

    // Pooled observable vectors across all 28,000 targets
    let mut leg_scores = Vec::with_capacity(total_targets);
    let mut leg_cats = Vec::with_capacity(total_targets);
    let mut kloo_scores = Vec::with_capacity(total_targets);
    let mut walsh_scores = Vec::with_capacity(total_targets);
    let mut walsh_cats = Vec::with_capacity(total_targets);
    let mut mc_scores = Vec::with_capacity(total_targets);

    let mut lab_parity_b = Vec::with_capacity(total_targets);
    let mut lab_parity_u = Vec::with_capacity(total_targets);
    let mut lab_msb_b = Vec::with_capacity(total_targets);
    let mut lab_msb_u = Vec::with_capacity(total_targets);
    let mut lab_mod3_b = Vec::with_capacity(total_targets);
    let mut lab_mod3_u = Vec::with_capacity(total_targets);

    let mut xs_log2n = Vec::with_capacity(cfg.panel3b_curve_bits.len());
    let mut ys_log2_snr = Vec::with_capacity(cfg.panel3b_curve_bits.len());
    let mut sum_mc_var = 0.0f64;

    for &bits in &cfg.panel3b_curve_bits {
        let curve = sample_cold_prime_curve(bits, &mut rng_c);
        let p = curve.p;
        let pf = p as f64;
        let n = curve.n;
        let nf = n as f64;

        // Sample M = 128 deterministic shifts s_m and precompute P_m = [s_m]G and phases e_N(c * s_m)
        let c_freq = rng_s.next_range(1, n);
        let mut shifts_pts = Vec::with_capacity(m_samples);
        let mut shift_phases = Vec::with_capacity(m_samples);
        for _ in 0..m_samples {
            let sm = rng_s.next_range(1, n);
            shifts_pts.push(curve.scalar_mul(sm, curve.g));
            let cs = mul_mod_u64(c_freq, sm, n);
            shift_phases.push(Complex::cis(2.0 * PI * (cs as f64) / nf));
        }

        let mut c_leg = Vec::with_capacity(n_per_curve);
        let mut c_kloo = Vec::with_capacity(n_per_curve);
        let mut c_walsh = Vec::with_capacity(n_per_curve);
        let mut c_mc_re = Vec::with_capacity(n_per_curve);
        let mut c_mc_im = Vec::with_capacity(n_per_curve);
        let mut c_par = Vec::with_capacity(n_per_curve);

        for _ in 0..n_per_curve {
            let k = rng_t.next_range(1, n);
            let q = curve.scalar_mul(k, curve.g);
            let xq = q.x;

            // 1. Legendre symbol (x(Q)/p)
            let leg = legendre_u64(xq, p);
            let leg_f = leg as f64;
            let leg_cat = if leg > 0 { 1usize } else { 0usize };

            // 2. Kloosterman observable cos(2*pi*(x + x^{-1})/p)
            let kloo_f = if xq == 0 {
                0.0
            } else {
                let x_inv = inv_mod_u64(xq, p);
                let sum_x = add_mod(xq, x_inv, p);
                (2.0 * PI * (sum_x as f64) / pf).cos()
            };

            // 3. Walsh parity (-1)^popcount(x(Q))
            let pop_odd = (xq.count_ones() & 1) as usize;
            let walsh_f = if pop_odd == 0 { 1.0 } else { -1.0 };

            // 4. M=128 Monte-Carlo Fourier correlator C_M(Q; c) via Montgomery batch inversion
            let shifted_xs = curve.batch_add_x(q, &shifts_pts);
            let mut acc = Complex::ZERO;
            for (sx_opt, &ph) in shifted_xs.iter().zip(shift_phases.iter()) {
                if let Some(sx) = sx_opt {
                    let e_x = Complex::cis(2.0 * PI * (*sx as f64) / pf);
                    acc = acc.cadd(e_x.cmul(ph));
                }
            }
            let c_est = acc.scale(1.0 / (m_samples as f64));

            let par = (k & 1) == 1;
            let msb = k >= (n >> 1);
            let m3 = (k % 3) as usize;

            c_leg.push(leg_f);
            c_kloo.push(kloo_f);
            c_walsh.push(walsh_f);
            c_mc_re.push(c_est.re);
            c_mc_im.push(c_est.im);
            c_par.push(par);

            leg_scores.push(leg_f);
            leg_cats.push(leg_cat);
            kloo_scores.push(kloo_f);
            walsh_scores.push(walsh_f);
            walsh_cats.push(pop_odd);
            mc_scores.push(c_est.re);

            lab_parity_b.push(par);
            lab_parity_u.push(if par { 1 } else { 0 });
            lab_msb_b.push(msb);
            lab_msb_u.push(if msb { 1 } else { 0 });
            lab_mod3_b.push(m3 == 0);
            lab_mod3_u.push(m3);
        }

        // Empirical complex variance E[|C_M - E[C_M]|^2] across the 1,000 targets
        let mean_re = c_mc_re.iter().sum::<f64>() / (n_per_curve as f64);
        let mean_im = c_mc_im.iter().sum::<f64>() / (n_per_curve as f64);
        let emp_var = c_mc_re
            .iter()
            .zip(c_mc_im.iter())
            .map(|(&r, &im)| (r - mean_re).powi(2) + (im - mean_im).powi(2))
            .sum::<f64>()
            / (n_per_curve as f64);
        let theory_inv_m = 1.0 / (m_samples as f64);
        let theory_inv_n = 1.0 / nf;
        let emp_snr = theory_inv_n / emp_var;
        sum_mc_var += emp_var;

        xs_log2n.push(nf.log2());
        ys_log2_snr.push(emp_snr.log2());

        curve_rows.push(Panel3bCurveRow {
            bits,
            p,
            n,
            mc_emp_var: emp_var,
            theory_inv_m,
            theory_inv_n,
            emp_snr,
            auc_leg_parity: roc_auc(&c_leg, &c_par),
            auc_kloo_parity: roc_auc(&c_kloo, &c_par),
            auc_walsh_parity: roc_auc(&c_walsh, &c_par),
            auc_mc_parity: roc_auc(&c_mc_re, &c_par),
        });
        curves.push(curve);
    }

    // Quartile bins (4 bins) for continuous observables to ensure sharp Miller-Madow variance
    let kloo_bins = quantile_bins(&kloo_scores, 4);
    let mc_bins = quantile_bins(&mc_scores, 4);

    let obs_defs: Vec<(&str, &[f64], &[usize], usize)> = vec![
        ("legendre", &leg_scores, &leg_cats, 2),
        ("kloosterman", &kloo_scores, &kloo_bins, 4),
        ("walsh_parity", &walsh_scores, &walsh_cats, 2),
        ("mc_fourier_m128", &mc_scores, &mc_bins, 4),
    ];
    let target_defs: Vec<(&str, &[bool], &[usize], usize)> = vec![
        ("k_parity", &lab_parity_b, &lab_parity_u, 2),
        ("k_msb", &lab_msb_b, &lab_msb_u, 2),
        ("k_mod3", &lab_mod3_b, &lab_mod3_u, 3),
    ];

    let mut observables = Vec::with_capacity(obs_defs.len() * target_defs.len());
    let mut min_auc = f64::INFINITY;
    let mut max_auc = f64::NEG_INFINITY;
    let mut max_mi_bc = 0.0f64;

    for &(oname, oscores, ocats, onx) in &obs_defs {
        for &(tname, tb, tu, tny) in &target_defs {
            let auc = roc_auc(oscores, tb);
            let (mi_raw, mi_bc) = mi_bc_bits(ocats, onx, tu, tny);
            min_auc = min_auc.min(auc);
            max_auc = max_auc.max(auc);
            max_mi_bc = max_mi_bc.max(mi_bc);
            observables.push(ObservableStat {
                observable: oname.to_string(),
                target: tname.to_string(),
                auc,
                mi_raw_bits: mi_raw,
                mi_bc_bits: mi_bc,
            });
        }
    }

    let mean_mc_emp_var = sum_mc_var / (curve_rows.len() as f64);
    Panel3bResult {
        curves,
        curve_rows,
        observables,
        total_targets,
        mc_samples_m: m_samples,
        min_auc,
        max_auc,
        max_mi_bc_bits: max_mi_bc,
        mean_mc_emp_var,
        inv_m_theory: 1.0 / (m_samples as f64),
        ols_snr_vs_log2n: ols_fit(&xs_log2n, &ys_log2_snr),
    }
}

// ---------------------------------------------------------------------------
// Panel 4: Live Verified Benchmarks on 28 Cold Curves (12b..18b)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug)]
pub struct SolveMetrics {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

#[inline]
fn canonicalize_neg(curve: &Curve, st: RhoState) -> (RhoState, bool) {
    if st.pt.inf || st.pt.y <= (curve.p >> 1) {
        (st, false)
    } else {
        let neg_a = if st.a == 0 { 0 } else { curve.n - st.a };
        let neg_b = if st.b == 0 { 0 } else { curve.n - st.b };
        (
            RhoState {
                pt: curve.neg(st.pt),
                a: neg_a,
                b: neg_b,
            },
            true,
        )
    }
}

#[inline]
fn partition_standard(x: u64) -> usize {
    (x as usize) & 15
}

/// Character-driven <-1>-invariant partition using Legendre (x/p) + Kloosterman sign of (x + x^{-1}).
fn partition_character(x: u64, p: u64, cnt: &mut FieldCounter) -> usize {
    if x == 0 {
        return 0;
    }
    let b0 = if cnt.legendre(x, p) > 0 { 1usize } else { 0usize };
    let x_inv = cnt.inv_mod(x, p);
    let s = add_mod(x, x_inv, p);
    let b1 = if s > (p >> 1) { 1usize } else { 0usize };
    let b23 = ((x >> 1) as usize) & 3;
    b0 | (b1 << 1) | (b23 << 2)
}

/// Strictly Markovian 2-cycle-free W=16 <-1>-quotient Pollard rho with Brent cycle detection.
pub fn solve_pollard_rho_w16_neg(
    curve: &Curve,
    q: Point,
    use_char_partition: bool,
    seed: u64,
) -> SolveMetrics {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut cnt = FieldCounter::default();
    let mut total_steps = 0u64;
    let w = 16usize;
    let n = curve.n;

    // Peak working-set memory: 16 step table entries (32 B each) + state variables (~640 B)
    let peak_bytes = w * std::mem::size_of::<RhoState>() + 4 * std::mem::size_of::<RhoState>();

    for _attempt in 0..32 {
        // Build W=16 random adding steps R_i = [u_i]G + [v_i]Q
        let mut table = Vec::with_capacity(w);
        for _ in 0..w {
            let u = rng.next_range(1, n);
            let v = rng.next_range(1, n);
            let pt = curve.add(curve.scalar_mul(u, curve.g), curve.scalar_mul(v, q));
            table.push(RhoState { pt, a: u, b: v });
        }

        let step_fn = |st: RhoState, cnt: &mut FieldCounter| -> RhoState {
            if st.pt.inf {
                let r0 = table[0];
                let (c, _) = canonicalize_neg(
                    curve,
                    RhoState {
                        pt: r0.pt,
                        a: add_mod(st.a, r0.a, n),
                        b: add_mod(st.b, r0.b, n),
                    },
                );
                return c;
            }
            let h = if use_char_partition {
                partition_character(st.pt.x, curve.p, cnt)
            } else {
                partition_standard(st.pt.x)
            };
            let r = table[h];
            let raw = RhoState {
                pt: curve.add_counted(st.pt, r.pt, cnt),
                a: add_mod(st.a, r.a, n),
                b: add_mod(st.b, r.b, n),
            };
            let (cand, negated) = canonicalize_neg(curve, raw);
            if negated && !cand.pt.inf {
                let h_next = if use_char_partition {
                    partition_character(cand.pt.x, curve.p, cnt)
                } else {
                    partition_standard(cand.pt.x)
                };
                if h_next == h {
                    // Deterministic Markovian 2-cycle escape: double instead
                    let dbl = RhoState {
                        pt: curve.add_counted(st.pt, st.pt, cnt),
                        a: add_mod(st.a, st.a, n),
                        b: add_mod(st.b, st.b, n),
                    };
                    return canonicalize_neg(curve, dbl).0;
                }
            }
            cand
        };

        let a0 = rng.next_range(1, n);
        let b0 = rng.next_range(1, n);
        let p0 = curve.add(curve.scalar_mul(a0, curve.g), curve.scalar_mul(b0, q));
        let (start, _) = canonicalize_neg(curve, RhoState { pt: p0, a: a0, b: b0 });

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = start;
        let mut hare = step_fn(start, &mut cnt);
        total_steps += 1;

        let max_steps_attempt = 30 * ((n as f64).sqrt() as u64 + 64);
        let mut steps_here = 1u64;
        while tort.pt != hare.pt && steps_here < max_steps_attempt {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut cnt);
            lam += 1;
            total_steps += 1;
            steps_here += 1;
        }

        if tort.pt == hare.pt {
            // Try both + and - equations (since canonicalization identifies P and -P)
            for &sign in &[1i8, -1i8] {
                let (da, db) = if sign == 1 {
                    (sub_mod(tort.a, hare.a, n), sub_mod(hare.b, tort.b, n))
                } else {
                    (add_mod(tort.a, hare.a, n), sub_mod(0, add_mod(tort.b, hare.b, n), n))
                };
                if db == 0 {
                    continue;
                }
                let k_rec = mul_mod_u64(da, inv_mod_u64(db, n), n);
                if curve.scalar_mul(k_rec, curve.g) == q {
                    return SolveMetrics {
                        k_rec,
                        verified: true,
                        steps: total_steps,
                        fmul: cnt.fmul,
                        finv: cnt.finv,
                        ops30: cnt.ops30(),
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        peak_bytes,
                    };
                }
            }
        }
    }

    SolveMetrics {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        fmul: cnt.fmul,
        finv: cnt.finv,
        ops30: cnt.ops30(),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
    }
}

/// Exact full-domain matched-filter spectral correlator scan over k = 1..(N-1)/2.
/// Evaluates Re(e_p(x([k]G) - x(Q))) across the entire x-distinct domain to locate the
/// unique Dirac correlation peak (= 1.0 at k = +-k_secret), then verifies [k_rec]G == Q.
pub fn solve_spectral_correlator_scan(curve: &Curve, q: Point) -> SolveMetrics {
    let t0 = Instant::now();
    let mut cnt = FieldCounter::default();
    let half_n = (curve.n - 1) / 2;
    let pf = curve.p as f64;
    let xq = q.x;

    let mut cur = curve.g;
    let mut best_k = 1u64;
    let mut best_corr = -2.0f64;

    for k in 1..=half_n {
        let diff = sub_mod(cur.x, xq, curve.p);
        let corr = (2.0 * PI * (diff as f64) / pf).cos();
        if corr > best_corr {
            best_corr = corr;
            best_k = k;
        }
        if k < half_n {
            cur = curve.add_counted(cur, curve.g, &mut cnt);
        }
    }

    let k_rec = if curve.scalar_mul(best_k, curve.g) == q {
        best_k
    } else {
        curve.n - best_k
    };
    let verified = curve.scalar_mul(k_rec, curve.g) == q;
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    SolveMetrics {
        k_rec,
        verified,
        steps: half_n,
        fmul: cnt.fmul,
        finv: cnt.finv,
        ops30: cnt.ops30(),
        wall_ms,
        peak_bytes: 128,
    }
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub rho_mean_steps: f64,
    pub rho_mean_fmul: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ms: f64,
    pub rho_peak_bytes: usize,
    pub char_rho_mean_steps: f64,
    pub char_rho_mean_fmul: f64,
    pub char_rho_mean_ops30: f64,
    pub char_rho_mean_wall_ms: f64,
    pub char_rho_fmul_overhead: f64,
    pub scan_steps: u64,
    pub scan_fmul: u64,
    pub scan_ops30: u64,
    pub scan_wall_ms: f64,
    pub scan_vs_rho_ops30_ratio: f64,
    pub scan_vs_rho_steps_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4Result {
    pub curve_rows: Vec<Panel4CurveRow>,
    pub rho_total_solves: usize,
    pub rho_verified: usize,
    pub char_rho_total_solves: usize,
    pub char_rho_verified: usize,
    pub scan_total_solves: usize,
    pub scan_verified: usize,
    pub rho_max_peak_bytes: usize,
    pub mean_char_rho_fmul_overhead: f64,
    pub min_char_rho_fmul_overhead: f64,
    pub scan_loses_to_rho_count: usize,
    pub bits18_scan_vs_rho_ops30_ratio: f64,
    pub bits18_scan_vs_rho_steps_ratio: f64,
    pub bits18_char_rho_fmul_overhead: f64,
    pub ols_rho_ops30: OlsResult,
    pub ols_rho_fmul: OlsResult,
    pub ols_rho_steps: OlsResult,
    pub ols_char_rho_ops30: OlsResult,
    pub ols_char_rho_fmul: OlsResult,
    pub ols_char_rho_steps: OlsResult,
    pub ols_scan_ops30: OlsResult,
    pub ols_scan_fmul: OlsResult,
    pub ols_scan_steps: OlsResult,
}

pub fn run_panel4(cfg: &SeedConfig, curves: &[Curve]) -> Panel4Result {
    let mut rng_t = SplitMix64::new(cfg.panel4_rho_targets);
    let mut rng_w = SplitMix64::new(cfg.panel4_rho_walks);
    let mut rng_s = SplitMix64::new(cfg.panel4_scan_targets);

    let seeds_per_curve = cfg.panel4_rho_seeds_per_curve;
    let mut curve_rows = Vec::with_capacity(curves.len());

    let mut rho_total = 0usize;
    let mut rho_ver = 0usize;
    let mut char_total = 0usize;
    let mut char_ver = 0usize;
    let mut scan_total = 0usize;
    let mut scan_ver = 0usize;
    let mut rho_max_bytes = 0usize;
    let mut sum_overhead = 0.0f64;
    let mut min_overhead = f64::INFINITY;
    let mut scan_loses = 0usize;

    let mut b18_scan_ops_sum = 0.0f64;
    let mut b18_scan_steps_sum = 0.0f64;
    let mut b18_char_ov_sum = 0.0f64;
    let mut b18_cnt = 0usize;

    let mut xs_log2n = Vec::with_capacity(curves.len());
    let mut ys_rho_ops = Vec::with_capacity(curves.len());
    let mut ys_rho_fmul = Vec::with_capacity(curves.len());
    let mut ys_rho_steps = Vec::with_capacity(curves.len());
    let mut ys_char_ops = Vec::with_capacity(curves.len());
    let mut ys_char_fmul = Vec::with_capacity(curves.len());
    let mut ys_char_steps = Vec::with_capacity(curves.len());
    let mut ys_scan_ops = Vec::with_capacity(curves.len());
    let mut ys_scan_fmul = Vec::with_capacity(curves.len());
    let mut ys_scan_steps = Vec::with_capacity(curves.len());

    for (idx, curve) in curves.iter().enumerate() {
        let bits = cfg.panel3b_curve_bits[idx];
        let mut r_steps = 0.0;
        let mut r_fmul = 0.0;
        let mut r_ops = 0.0;
        let mut r_ms = 0.0;
        let mut c_steps = 0.0;
        let mut c_fmul = 0.0;
        let mut c_ops = 0.0;
        let mut c_ms = 0.0;
        let mut r_bytes = 0usize;

        for _ in 0..seeds_per_curve {
            let kt = rng_t.next_range(2, curve.n - 1);
            let q = curve.scalar_mul(kt, curve.g);
            let wseed = rng_w.next_u64();

            let m_rho = solve_pollard_rho_w16_neg(curve, q, false, wseed);
            rho_total += 1;
            if m_rho.verified {
                rho_ver += 1;
            }
            r_steps += m_rho.steps as f64;
            r_fmul += m_rho.fmul as f64;
            r_ops += m_rho.ops30 as f64;
            r_ms += m_rho.wall_ms;
            r_bytes = r_bytes.max(m_rho.peak_bytes);

            let m_char = solve_pollard_rho_w16_neg(curve, q, true, wseed);
            char_total += 1;
            if m_char.verified {
                char_ver += 1;
            }
            c_steps += m_char.steps as f64;
            c_fmul += m_char.fmul as f64;
            c_ops += m_char.ops30 as f64;
            c_ms += m_char.wall_ms;
        }

        let sf = seeds_per_curve as f64;
        r_steps /= sf;
        r_fmul /= sf;
        r_ops /= sf;
        r_ms /= sf;
        c_steps /= sf;
        c_fmul /= sf;
        c_ops /= sf;
        c_ms /= sf;
        rho_max_bytes = rho_max_bytes.max(r_bytes);

        let overhead = c_fmul / r_fmul;
        sum_overhead += overhead;
        min_overhead = min_overhead.min(overhead);

        let ks = rng_s.next_range(2, curve.n - 1);
        let qs = curve.scalar_mul(ks, curve.g);
        let m_scan = solve_spectral_correlator_scan(curve, qs);
        scan_total += 1;
        if m_scan.verified {
            scan_ver += 1;
        }
        let scan_vs_rho_ops = (m_scan.ops30 as f64) / r_ops;
        let scan_vs_rho_steps = (m_scan.steps as f64) / r_steps;
        if (m_scan.ops30 as f64) > r_ops {
            scan_loses += 1;
        }

        if bits == 18 {
            b18_scan_ops_sum += scan_vs_rho_ops;
            b18_scan_steps_sum += scan_vs_rho_steps;
            b18_char_ov_sum += overhead;
            b18_cnt += 1;
        }

        xs_log2n.push((curve.n as f64).log2());
        ys_rho_ops.push(r_ops.log2());
        ys_rho_fmul.push(r_fmul.log2());
        ys_rho_steps.push(r_steps.log2());
        ys_char_ops.push(c_ops.log2());
        ys_char_fmul.push(c_fmul.log2());
        ys_char_steps.push(c_steps.log2());
        ys_scan_ops.push((m_scan.ops30 as f64).log2());
        ys_scan_fmul.push((m_scan.fmul as f64).log2());
        ys_scan_steps.push((m_scan.steps as f64).log2());

        curve_rows.push(Panel4CurveRow {
            bits,
            p: curve.p,
            n: curve.n,
            rho_mean_steps: r_steps,
            rho_mean_fmul: r_fmul,
            rho_mean_ops30: r_ops,
            rho_mean_wall_ms: r_ms,
            rho_peak_bytes: r_bytes,
            char_rho_mean_steps: c_steps,
            char_rho_mean_fmul: c_fmul,
            char_rho_mean_ops30: c_ops,
            char_rho_mean_wall_ms: c_ms,
            char_rho_fmul_overhead: overhead,
            scan_steps: m_scan.steps,
            scan_fmul: m_scan.fmul,
            scan_ops30: m_scan.ops30,
            scan_wall_ms: m_scan.wall_ms,
            scan_vs_rho_ops30_ratio: scan_vs_rho_ops,
            scan_vs_rho_steps_ratio: scan_vs_rho_steps,
        });
    }

    let b18f = b18_cnt.max(1) as f64;
    Panel4Result {
        curve_rows,
        rho_total_solves: rho_total,
        rho_verified: rho_ver,
        char_rho_total_solves: char_total,
        char_rho_verified: char_ver,
        scan_total_solves: scan_total,
        scan_verified: scan_ver,
        rho_max_peak_bytes: rho_max_bytes,
        mean_char_rho_fmul_overhead: sum_overhead / (curves.len() as f64),
        min_char_rho_fmul_overhead: min_overhead,
        scan_loses_to_rho_count: scan_loses,
        bits18_scan_vs_rho_ops30_ratio: b18_scan_ops_sum / b18f,
        bits18_scan_vs_rho_steps_ratio: b18_scan_steps_sum / b18f,
        bits18_char_rho_fmul_overhead: b18_char_ov_sum / b18f,
        ols_rho_ops30: ols_fit(&xs_log2n, &ys_rho_ops),
        ols_rho_fmul: ols_fit(&xs_log2n, &ys_rho_fmul),
        ols_rho_steps: ols_fit(&xs_log2n, &ys_rho_steps),
        ols_char_rho_ops30: ols_fit(&xs_log2n, &ys_char_ops),
        ols_char_rho_fmul: ols_fit(&xs_log2n, &ys_char_fmul),
        ols_char_rho_steps: ols_fit(&xs_log2n, &ys_char_steps),
        ols_scan_ops30: ols_fit(&xs_log2n, &ys_scan_ops),
        ols_scan_fmul: ols_fit(&xs_log2n, &ys_scan_fmul),
        ols_scan_steps: ols_fit(&xs_log2n, &ys_scan_steps),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::batch_inv_mod;

    #[test]
    fn test_bluestein_matches_direct_dft_on_primes() {
        let mut rng = SplitMix64::new(1234567);
        for &n in &[11usize, 37, 101, 257] {
            let input: Vec<Complex> = (0..n)
                .map(|_| {
                    let ang = 2.0 * PI * ((rng.next_u64() % 10000) as f64) / 10000.0;
                    Complex::cis(ang)
                })
                .collect();
            let freqs: Vec<usize> = (0..n).collect();
            for &sign in &[-1.0, 1.0] {
                let fast = dft_bluestein(&input, sign);
                let direct = dft_direct_subset(&input, &freqs, sign);
                let mut max_err = 0.0f64;
                for (a, b) in fast.iter().zip(direct.iter()) {
                    max_err = max_err.max(a.csub(*b).abs());
                }
                assert!(max_err < 1e-10, "Bluestein mismatch on n={n}: {max_err}");
            }
        }
    }

    #[test]
    fn test_gauss_and_kloosterman_invariants() {
        for &p in &[11u64, 13, 29, 53, 97, 257] {
            let g = quadratic_gauss_sum(p);
            assert!((g.norm_sq() - (p as f64)).abs() < 1e-10);
            let kl1 = kloosterman_sum(3, 7, p);
            let kl2 = kloosterman_sum(7, 3, p);
            assert!((kl1.re - kl2.re).abs() < 1e-10);
            assert!(kl1.im.abs() < 1e-10);
            assert!(kl1.abs() <= 2.0 * (p as f64).sqrt() + 1e-11);
            let c = 5u64;
            let c_inv = inv_mod_u64(c, p);
            let kl3 = kloosterman_sum(mul_mod_u64(3, c, p), mul_mod_u64(7, c_inv, p), p);
            assert!((kl1.re - kl3.re).abs() < 1e-10);
        }
    }

    #[test]
    fn test_ec_batch_inv_and_order() {
        let mut rng = SplitMix64::new(98765);
        let curve = sample_cold_prime_curve(11, &mut rng);
        assert!(curve.is_on_curve(curve.g));
        assert!(curve.scalar_mul(curve.n, curve.g).inf);
        assert_ne!(curve.n, curve.p);

        let vals: Vec<u64> = (0..64).map(|i| (i * 17) % curve.p).collect();
        let invs = batch_inv_mod(&vals, curve.p);
        for (&v, &iv) in vals.iter().zip(invs.iter()) {
            if v == 0 {
                assert_eq!(iv, 0);
            } else {
                assert_eq!(mul_mod_u64(v, iv, curve.p), 1);
            }
        }

        let shifts: Vec<Point> = (1..=32).map(|i| curve.scalar_mul(i * 3, curve.g)).collect();
        let q = curve.scalar_mul(123, curve.g);
        let bx = curve.batch_add_x(q, &shifts);
        for (i, &s) in shifts.iter().enumerate() {
            let exact = curve.add(q, s);
            if exact.inf {
                assert!(bx[i].is_none());
            } else {
                assert_eq!(bx[i], Some(exact.x));
            }
        }
    }

    #[test]
    fn test_rho_and_scan_solvers_exact() {
        let mut rng = SplitMix64::new(424242);
        let curve = sample_cold_prime_curve(12, &mut rng);
        let k = rng.next_range(2, curve.n - 1);
        let q = curve.scalar_mul(k, curve.g);

        let m_rho = solve_pollard_rho_w16_neg(&curve, q, false, 777);
        assert!(m_rho.verified && m_rho.k_rec == k);
        let m_char = solve_pollard_rho_w16_neg(&curve, q, true, 777);
        assert!(m_char.verified && m_char.k_rec == k);
        assert!(m_char.fmul > m_rho.fmul);
        let m_scan = solve_spectral_correlator_scan(&curve, q);
        assert!(m_scan.verified && m_scan.k_rec == k);
    }

    #[test]
    fn test_stats_auc_and_mi() {
        let scores = vec![0.1, 0.2, 0.8, 0.9];
        let labels = vec![false, false, true, true];
        assert!((roc_auc(&scores, &labels) - 1.0).abs() < 1e-12);
        let xs = vec![0, 0, 1, 1];
        let ys = vec![0, 0, 1, 1];
        let (raw, _bc) = mi_bc_bits(&xs, 2, &ys, 2);
        assert!((raw - 1.0).abs() < 1e-12);
    }
}
