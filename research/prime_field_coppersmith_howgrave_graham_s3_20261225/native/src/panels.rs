use std::collections::HashMap;
use std::time::Instant;

use crate::coppersmith::{
    BivarS3Result, RsaE3Result, RsaPartialPResult, run_bivar_s3_coppersmith,
    solve_rsa_e3_coppersmith, solve_rsa_partial_p_coppersmith,
};
use crate::ec::{
    Curve, Point, SplitMix64, add_mod, is_prime_u64, pollard_rho_w16_neg,
    sample_prime_order_curve, solve_dlog_from_relations,
};

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0..=1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6..=10 => 2.262,
        11..=15 => 2.145,
        16..=20 => 2.093,
        21..=25 => 2.069,
        26..=30 => 2.052,
        _ => 1.984,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len().min(ys.len());
    if n < 2 {
        return OlsFit {
            n,
            slope: 0.0,
            intercept: 0.0,
            r2: 0.0,
            ci95_low: 0.0,
            ci95_high: 0.0,
        };
    }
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
    let slope = if sxx > 1e-18 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (slope * x + intercept);
        sse += err * err;
    }
    let r2 = if syy > 1e-18 { (1.0 - sse / syy).clamp(0.0, 1.0) } else { 1.0 };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 1e-18 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let half = t_crit_95(df) * se_slope;
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci95_low: slope - half,
        ci95_high: slope + half,
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub panel1_semiprime_gen: u64,
    pub panel1_rsa_e3_instances: u64,
    pub panel1_partial_p_instances: u64,
    pub panel2_planted_curve_gen: u64,
    pub panel2_planted_pairs: u64,
    pub panel3_cold_curve_gen: u64,
    pub panel3_cold_targets: u64,
    pub panel4_rho_targets: u64,
    pub panel4_rho_walks: u64,
    pub panel4_ic_shifts: u64,
    pub panel1_bits: Vec<u32>,
    pub panel2_bits: Vec<u32>,
    pub panel3_bits: Vec<u32>,
    pub cold_targets_per_curve: usize,
    pub rho_targets_per_curve: usize,
}

fn sample_balanced_semiprime(rng: &mut SplitMix64, bits: u32) -> (u64, u64, u64) {
    let lo_m = 1u64 << (bits - 1);
    let hi_m = 1u64 << bits;
    let half = bits / 2;
    loop {
        let q_lo = (1u64 << (half - 1)).max(5);
        let q_hi = 1u64 << half;
        let q = rng.gen_range(q_lo, q_hi) | 1;
        if !is_prime_u64(q) {
            continue;
        }
        let p_min = (lo_m as u128).div_ceil(q as u128) as u64;
        let p_max = ((hi_m as u128 - 1) / q as u128) as u64;
        let p_lo = p_min.max((q as f64 * 1.05).ceil() as u64);
        let p_hi = p_max.min((q as f64 * 1.65).floor() as u64);
        if p_hi <= p_lo + 4 {
            continue;
        }
        for _ in 0..64 {
            let p = rng.gen_range(p_lo, p_hi) | 1;
            if p > q && is_prime_u64(p) {
                let m = p * q;
                if m >= lo_m && m < hi_m {
                    let ratio = (p as f64) / (m as f64).sqrt();
                    if (1.02..=1.35).contains(&ratio) {
                        return (m, p, q);
                    }
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct Panel1Out {
    pub a1_rows: Vec<RsaE3Result>,
    pub a2_rows: Vec<RsaPartialPResult>,
    pub a1_ols_vec_ops: OlsFit,
    pub a1_ols_wall_us: OlsFit,
    pub a2_ols_vec_ops: OlsFit,
    pub a2_ols_wall_us: OlsFit,
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Out {
    let mut rng_sp = SplitMix64::new(cfg.panel1_semiprime_gen);
    let mut rng_a1 = SplitMix64::new(cfg.panel1_rsa_e3_instances);
    let mut rng_a2 = SplitMix64::new(cfg.panel1_partial_p_instances);

    let mut a1_rows = Vec::with_capacity(cfg.panel1_bits.len());
    let mut a2_rows = Vec::with_capacity(cfg.panel1_bits.len());

    for &bits in &cfg.panel1_bits {
        let (m, p, q) = sample_balanced_semiprime(&mut rng_sp, bits);

        // A1: e=3 RSA stereotyped message, |x0| < X = floor(M^0.22) < M^0.25 < M^(1/3)
        let x1 = ((m as f64).powf(0.22).floor() as u64).max(8);
        let x0_a1 = rng_a1.gen_range((x1 / 3).max(2), x1);
        let m0 = rng_a1.gen_range(m / 5, m / 2) & !((1u64 << (64 - x1.leading_zeros())) - 1);
        let msg = add_mod(m0, x0_a1, m);
        let c_ct = crate::ec::pow_mod(msg, 3, m);
        let res_a1 = solve_rsa_e3_coppersmith(m, m0, c_ct, x1, x0_a1, 3, 2, 0.99, 20_000);
        a1_rows.push(res_a1);

        // A2: Partial-Key RSA Factoring, ~60% MSBs of p known -> |x0| < X = floor(M^0.20) < M^(1/4)
        let x2 = ((m as f64).powf(0.20).floor() as u64).max(6);
        let mut x0_a2 = p % x2;
        if x0_a2 == 0 {
            x0_a2 = x2 / 2;
        }
        let p0 = p - x0_a2;
        let _ = rng_a2.next_u64();
        let res_a2 = solve_rsa_partial_p_coppersmith(m, p, q, p0, x2, 6, 6, 0.99, 20_000);
        a2_rows.push(res_a2);
    }

    let xs: Vec<f64> = a1_rows.iter().map(|r| (r.modulus as f64).log2()).collect();
    let a1_y_ops: Vec<f64> = a1_rows.iter().map(|r| (r.lll.vec_ops.max(1) as f64).log2()).collect();
    let a1_y_us: Vec<f64> = a1_rows.iter().map(|r| r.wall_us.max(0.1).log2()).collect();
    let a2_y_ops: Vec<f64> = a2_rows.iter().map(|r| (r.lll.vec_ops.max(1) as f64).log2()).collect();
    let a2_y_us: Vec<f64> = a2_rows.iter().map(|r| r.wall_us.max(0.1).log2()).collect();

    Panel1Out {
        a1_rows,
        a2_rows,
        a1_ols_vec_ops: ols_log2(&xs, &a1_y_ops),
        a1_ols_wall_us: ols_log2(&xs, &a1_y_us),
        a2_ols_vec_ops: ols_log2(&xs, &a2_y_ops),
        a2_ols_wall_us: ols_log2(&xs, &a2_y_us),
    }
}

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub x_bound: u64,
    pub x1: u64,
    pub x2: u64,
    pub res: BivarS3Result,
}

#[derive(Clone, Debug)]
pub struct Panel2Out {
    pub curves: Vec<Curve>,
    pub rows: Vec<Panel2Row>,
    pub ols_vec_ops: OlsFit,
    pub ols_wall_us: OlsFit,
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Out {
    let mut rng_c = SplitMix64::new(cfg.panel2_planted_curve_gen);
    let mut rng_p = SplitMix64::new(cfg.panel2_planted_pairs);

    let mut curves = Vec::with_capacity(cfg.panel2_bits.len());
    let mut rows = Vec::with_capacity(cfg.panel2_bits.len());

    for &bits in &cfg.panel2_bits {
        // Ensure >= 2 distinct small points exist inside X = floor(p^0.10)
        let x_est = ((1u64 << (bits - 1)) as f64).powf(0.10).floor() as u64;
        let curve = sample_prime_order_curve(&mut rng_c, bits, Some((x_est.max(6), 2)));
        let x_bound = ((curve.p as f64).powf(0.10).floor() as u64).max(5);
        let mut small_pts = Vec::new();
        for x in 1..x_bound {
            if let Some(pt) = curve.lift_x(x) {
                small_pts.push((x, pt));
            }
        }
        let idx1 = (rng_p.next_u64() as usize) % small_pts.len();
        let mut idx2 = (rng_p.next_u64() as usize) % (small_pts.len() - 1);
        if idx2 >= idx1 {
            idx2 += 1;
        }
        let (x1, p1) = small_pts[idx1.min(idx2)];
        let (x2, p2) = small_pts[idx1.max(idx2)];
        let q_pt = curve.add(p1, p2);
        assert!(q_pt != Point::Inf);
        let xq = match q_pt {
            Point::Affine(x, _) => x,
            Point::Inf => unreachable!(),
        };
        assert_eq!(curve.eval_s3_raw_mod_p(x1, x2, xq), 0);
        let e1 = add_mod(x1, x2, curve.p);
        let e2 = crate::ec::mul_mod(x1, x2, curve.p);
        assert_eq!(curve.eval_s3_sym_mod_p(e1, e2, xq), 0);

        let res = run_bivar_s3_coppersmith(
            &curve,
            q_pt,
            x_bound,
            Some((x1, x2)),
            true,
            0.99,
            20_000,
        );
        curves.push(curve);
        rows.push(Panel2Row {
            bits,
            p: curve.p,
            n: curve.n,
            x_bound,
            x1,
            x2,
            res,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.p as f64).log2()).collect();
    let y_ops: Vec<f64> = rows.iter().map(|r| (r.res.lll.vec_ops.max(1) as f64).log2()).collect();
    let y_us: Vec<f64> = rows.iter().map(|r| r.res.wall_us.max(0.1).log2()).collect();

    Panel2Out {
        curves,
        rows,
        ols_vec_ops: ols_log2(&xs, &y_ops),
        ols_wall_us: ols_log2(&xs, &y_us),
    }
}

#[derive(Clone, Debug)]
pub struct BetaSweepSummary {
    pub beta: f64,
    pub n_curves: usize,
    pub hg_cert_1_count: usize,
    pub hg_cert_2_count: usize,
    pub cold_recoveries: usize,
    pub mean_r_hg_1: f64,
    pub mean_r_hg_2: f64,
    pub median_r_hg_1: f64,
    pub max_r_hg_1: f64,
}

#[derive(Clone, Debug)]
pub struct DensityCurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub fb_sizes: Vec<usize>,
    pub hits: Vec<usize>,
    pub targets: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3Out {
    pub cold_curves: Vec<Curve>,
    pub sweep_large_28_40b: Vec<BetaSweepSummary>,
    pub sweep_cold_12_18b: Vec<BetaSweepSummary>,
    pub density_betas: Vec<f64>,
    pub density_rows: Vec<DensityCurveRow>,
    pub density_ols: Vec<OlsFit>,
    pub total_cold_targets: usize,
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.total_cmp(b));
    if v.is_empty() {
        return 0.0;
    }
    let m = v.len() / 2;
    if v.len() % 2 == 1 {
        v[m]
    } else {
        0.5 * (v[m - 1] + v[m])
    }
}

fn sweep_beta_set(curves: &[Curve], betas: &[f64], seed: u64) -> Vec<BetaSweepSummary> {
    let mut rng = SplitMix64::new(seed);
    // One cold scalar-blind target per curve
    let targets: Vec<Point> = curves
        .iter()
        .map(|c| {
            let k = rng.gen_range(2, c.n - 1);
            c.mul_scalar(c.g, k)
        })
        .collect();

    let mut out = Vec::with_capacity(betas.len());
    for &beta in betas {
        let mut r1s = Vec::with_capacity(curves.len());
        let mut r2s = Vec::with_capacity(curves.len());
        let mut c1 = 0usize;
        let mut c2 = 0usize;
        let mut rec = 0usize;

        for (curve, &q_pt) in curves.iter().zip(targets.iter()) {
            let x_bound = ((curve.p as f64).powf(beta).ceil() as u64).max(2);
            // Extract roots only if hg_cert_1 or beta >= 0.35 (testing cold beta=0.35, 0.50 probes!)
            let res = run_bivar_s3_coppersmith(curve, q_pt, x_bound, None, true, 0.99, 20_000);
            if res.hg_cert_1 {
                c1 += 1;
            }
            if res.hg_cert_2 {
                c2 += 1;
            }
            if res.verified_ec {
                rec += 1;
            }
            r1s.push(res.r_hg_1);
            r2s.push(res.r_hg_2);
        }
        let mean_r1 = r1s.iter().sum::<f64>() / (r1s.len() as f64);
        let mean_r2 = r2s.iter().sum::<f64>() / (r2s.len() as f64);
        let max_r1 = r1s.iter().copied().fold(0.0f64, f64::max);
        out.push(BetaSweepSummary {
            beta,
            n_curves: curves.len(),
            hg_cert_1_count: c1,
            hg_cert_2_count: c2,
            cold_recoveries: rec,
            mean_r_hg_1: mean_r1,
            mean_r_hg_2: mean_r2,
            median_r_hg_1: median(r1s),
            max_r_hg_1: max_r1,
        });
    }
    out
}

pub fn run_panel3(cfg: &SeedsConfig, large_curves: &[Curve]) -> Panel3Out {
    let mut rng_c = SplitMix64::new(cfg.panel3_cold_curve_gen);
    let mut cold_curves = Vec::with_capacity(cfg.panel3_bits.len());

    for &bits in &cfg.panel3_bits {
        // Ensure at least 2 curve points exist in x < ceil(p^0.20) so tiny-box FB is non-empty
        let x20_min = ((1u64 << (bits - 1)) as f64).powf(0.20).ceil() as u64;
        let curve = sample_prime_order_curve(&mut rng_c, bits, Some((x20_min.max(4), 2)));
        cold_curves.push(curve);
    }

    let large_betas = [0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.35, 0.50];
    let cold_betas = [0.15, 0.20, 0.25, 0.35, 0.50];

    let sweep_large_28_40b = sweep_beta_set(large_curves, &large_betas, cfg.panel3_cold_targets ^ 0x1111);
    let sweep_cold_12_18b = sweep_beta_set(&cold_curves, &cold_betas, cfg.panel3_cold_targets ^ 0x2222);

    // Panel 3B: Exact cold tiny-box decomposition density across 28,000 cold targets
    let density_betas = vec![1.0 / 6.0, 0.20, 0.25, 0.50];
    let mut rng_t = SplitMix64::new(cfg.panel3_cold_targets);
    let mut density_rows = Vec::with_capacity(cold_curves.len());

    for (c_idx, curve) in cold_curves.iter().enumerate() {
        let bits = cfg.panel3_bits[c_idx];
        let mut target_xs = Vec::with_capacity(cfg.cold_targets_per_curve);
        for _ in 0..cfg.cold_targets_per_curve {
            let k = rng_t.gen_range(2, curve.n - 1);
            if let Point::Affine(xq, _) = curve.mul_scalar(curve.g, k) {
                target_xs.push(xq);
            }
        }

        // Precompute all curve points with x < ceil(p^0.50) once!
        let x_max = ((curve.p as f64).powf(0.50).ceil() as u64).min(curve.p);
        let mut all_small_pts = Vec::new();
        for x in 0..x_max {
            if let Some(pt) = curve.lift_x(x) {
                all_small_pts.push((x, pt));
            }
        }

        let mut fb_sizes = Vec::with_capacity(density_betas.len());
        let mut hits = Vec::with_capacity(density_betas.len());

        for &beta in &density_betas {
            let xb = ((curve.p as f64).powf(beta).ceil() as u64).max(2);
            let fb: Vec<Point> = all_small_pts
                .iter()
                .take_while(|&&(x, _)| x < xb)
                .map(|&(_, pt)| pt)
                .collect();
            fb_sizes.push(fb.len());

            // Exact lookup set of x-coordinates of all ±P_i ± P_j (i <= j)
            let mut sum_xs = std::collections::HashSet::with_capacity(fb.len() * fb.len() * 2 + 4);
            for i in 0..fb.len() {
                for j in i..fb.len() {
                    if let Point::Affine(x, _) = curve.add(fb[i], fb[j]) {
                        sum_xs.insert(x);
                    }
                    if i != j {
                        if let Point::Affine(x, _) = curve.add(fb[i], curve.neg(fb[j])) {
                            sum_xs.insert(x);
                        }
                    }
                }
            }

            let h = target_xs.iter().filter(|x| sum_xs.contains(x)).count();
            hits.push(h);
        }

        density_rows.push(DensityCurveRow {
            bits,
            p: curve.p,
            n: curve.n,
            fb_sizes,
            hits,
            targets: target_xs.len(),
        });
    }

    // Group by bit-length (aggregating 4 curves * 1000 = 4000 targets per bit-length so zero-hit noise is minimized!)
    let mut density_ols = Vec::with_capacity(density_betas.len());
    for b_idx in 0..density_betas.len() {
        let mut by_bits: std::collections::BTreeMap<u32, (f64, usize, usize)> = std::collections::BTreeMap::new();
        for r in &density_rows {
            let e = by_bits.entry(r.bits).or_insert((0.0, 0, 0));
            e.0 += (r.p as f64).log2();
            e.1 += r.hits[b_idx];
            e.2 += r.targets;
        }
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for (_bits, (sum_logp, h, tot)) in by_bits {
            if h > 0 {
                xs.push(sum_logp / 4.0);
                ys.push(((h as f64) / (tot as f64)).log2());
            }
        }
        density_ols.push(ols_log2(&xs, &ys));
    }

    let total_cold_targets: usize = density_rows.iter().map(|r| r.targets).sum();

    Panel3Out {
        cold_curves,
        sweep_large_28_40b,
        sweep_cold_12_18b,
        density_betas,
        density_rows,
        density_ols,
        total_cold_targets,
    }
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub rho_verified: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_us: f64,
    pub rho_peak_bytes: usize,
    pub cold_beta50_recovered: bool,
    pub ic_fb_size: usize,
    pub ic_relations_needed: usize,
    pub ic_harvest_trials: u64,
    pub ic_ops30: u64,
    pub ic_wall_us: f64,
    pub ic_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel4Out {
    pub rows: Vec<Panel4CurveRow>,
    pub total_rho_solves: usize,
    pub total_rho_verified: usize,
    pub total_ic_solves: usize,
    pub total_ic_verified: usize,
    pub rho_wins_vs_ic: usize,
    pub cold_beta50_recoveries: usize,
    pub rho_ols_steps: OlsFit,
    pub rho_ols_ops30: OlsFit,
    pub ic_ols_trials: OlsFit,
    pub ic_ols_ops30: OlsFit,
}

pub fn run_panel4(cfg: &SeedsConfig, cold_curves: &[Curve]) -> Panel4Out {
    let mut rng_t = SplitMix64::new(cfg.panel4_rho_targets);
    let mut rng_w = SplitMix64::new(cfg.panel4_rho_walks);
    let mut rng_ic = SplitMix64::new(cfg.panel4_ic_shifts);

    let mut rows = Vec::with_capacity(cold_curves.len());
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_ic_solves = 0usize;
    let mut total_ic_verified = 0usize;
    let mut rho_wins_vs_ic = 0usize;
    let mut cold_beta50_recoveries = 0usize;

    for (idx, curve) in cold_curves.iter().enumerate() {
        let bits = cfg.panel3_bits[idx];

        // Arm 4: W=16 <-1> Pollard rho across 4 independent scalar-blind targets/curve
        let mut rho_ver = 0usize;
        let mut sum_steps = 0u64;
        let mut sum_ops30 = 0u64;
        let mut sum_us = 0.0f64;
        let mut peak_bytes = 0usize;
        let mut primary_q = Point::Inf;

        for t_i in 0..cfg.rho_targets_per_curve {
            let k_sec = rng_t.gen_range(2, curve.n - 1);
            let q = curve.mul_scalar(curve.g, k_sec);
            if t_i == 0 {
                primary_q = q;
            }
            let wseed = rng_w.next_u64();
            let t0 = Instant::now();
            let rr = pollard_rho_w16_neg(curve, q, wseed);
            let dt = t0.elapsed().as_secs_f64() * 1e6;
            total_rho_solves += 1;
            if rr.verified && rr.k_rec == k_sec {
                rho_ver += 1;
                total_rho_verified += 1;
            }
            sum_steps += rr.steps;
            sum_ops30 += rr.ops30;
            sum_us += dt;
            peak_bytes = peak_bytes.max(rr.peak_bytes);
        }

        let r_cnt = cfg.rho_targets_per_curve as f64;
        let rho_mean_steps = (sum_steps as f64) / r_cnt;
        let rho_mean_ops30 = (sum_ops30 as f64) / r_cnt;
        let rho_mean_wall_us = sum_us / r_cnt;

        // Arm 5: Cold beta=0.50 bivariate Coppersmith probe on primary_q
        let x50 = ((curve.p as f64).powf(0.50).ceil() as u64).max(2);
        let b50 = run_bivar_s3_coppersmith(curve, primary_q, x50, None, true, 0.99, 20_000);
        if b50.verified_ec {
            cold_beta50_recoveries += 1;
        }

        // Arm 6: Cold tiny-box beta=0.20 relation-harvest IC with idealized 1-op tiny-box oracle
        // (strict lower bound on ANY Coppersmith tiny-box IC!) + exact GF(N) Gaussian elimination.
        let t_ic = Instant::now();
        let x20 = ((curve.p as f64).powf(0.20).ceil() as u64).max(4);
        let mut fb = Vec::new();
        for x in 0..x20 {
            if let Some(pt) = curve.lift_x(x) {
                fb.push(pt);
            }
        }
        let fb_sz = fb.len();
        // Exact oracle lookup table: x -> (i, j, sign_i, sign_j) such that sign_i*B_i + sign_j*B_j == (x, y_canon)
        let mut oracle: HashMap<u64, (usize, usize, i8, i8, u64)> = HashMap::new();
        for i in 0..fb_sz {
            for j in i..fb_sz {
                if let Point::Affine(x, y) = curve.add(fb[i], fb[j]) {
                    oracle.entry(x).or_insert((i, j, 1, 1, y));
                }
                if i != j {
                    if let Point::Affine(x, y) = curve.add(fb[i], curve.neg(fb[j])) {
                        oracle.entry(x).or_insert((i, j, 1, -1, y));
                    }
                }
            }
        }

        let needed = fb_sz + 3;
        let mut relations: Vec<(Vec<u64>, u64, u64)> = Vec::with_capacity(needed + 4);
        let mut ic_trials = 0u64;
        let mut ic_ops = crate::ec::FieldOps::default();
        let mut ic_verified = false;

        // Walk randomized shifts Q_t = [a_t]G + [b_t]Q by incrementing by random stride (1 EC add/trial!)
        let stride_a = rng_ic.gen_range(1, curve.n);
        let stride_b = rng_ic.gen_range(1, curve.n);
        let stride_pt = curve.add(
            curve.mul_scalar(curve.g, stride_a),
            curve.mul_scalar(primary_q, stride_b),
        );
        let mut cur_a = rng_ic.gen_range(1, curve.n);
        let mut cur_b = rng_ic.gen_range(1, curve.n);
        let mut cur_pt = curve.add(
            curve.mul_scalar(curve.g, cur_a),
            curve.mul_scalar(primary_q, cur_b),
        );

        let mut solved_k = None;
        while solved_k.is_none() {
            ic_trials += 1;
            cur_pt = curve.add_counted(cur_pt, stride_pt, &mut ic_ops);
            cur_a = add_mod(cur_a, stride_a, curve.n);
            cur_b = add_mod(cur_b, stride_b, curve.n);

            if let Point::Affine(x, y) = cur_pt {
                if let Some(&(i, j, si, sj, y_sum)) = oracle.get(&x) {
                    // Check exact sign: if y == y_sum then si*B_i + sj*B_j = cur_a*G + cur_b*Q,
                    // else -(si*B_i + sj*B_j) = cur_a*G + cur_b*Q
                    let flip: i8 = if y == y_sum { 1 } else { -1 };
                    let mut row = vec![0u64; fb_sz];
                    let add_coeff = |slot: &mut u64, sgn: i8| {
                        if sgn > 0 {
                            *slot = add_mod(*slot, 1, curve.n);
                        } else {
                            *slot = add_mod(*slot, curve.n - 1, curve.n);
                        }
                    };
                    add_coeff(&mut row[i], si * flip);
                    add_coeff(&mut row[j], sj * flip);
                    relations.push((row, cur_a, cur_b));

                    if relations.len() >= needed {
                        if let Some(k_cand) = solve_dlog_from_relations(fb_sz, &relations, curve.n) {
                            if curve.mul_scalar(curve.g, k_cand) == primary_q {
                                solved_k = Some(k_cand);
                                ic_verified = true;
                            }
                        }
                    }
                }
            }
            if ic_trials > 5_000_000 {
                break;
            }
        }
        let ic_wall_us = t_ic.elapsed().as_secs_f64() * 1e6;
        let ic_ops30 = ic_ops.ops30();
        total_ic_solves += 1;
        if ic_verified {
            total_ic_verified += 1;
        }
        if rho_mean_ops30 < (ic_ops30 as f64) {
            rho_wins_vs_ic += 1;
        }

        rows.push(Panel4CurveRow {
            bits,
            p: curve.p,
            n: curve.n,
            rho_verified: rho_ver,
            rho_mean_steps,
            rho_mean_ops30,
            rho_mean_wall_us,
            rho_peak_bytes: peak_bytes,
            cold_beta50_recovered: b50.verified_ec,
            ic_fb_size: fb_sz,
            ic_relations_needed: relations.len(),
            ic_harvest_trials: ic_trials,
            ic_ops30,
            ic_wall_us,
            ic_verified,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.n as f64).log2()).collect();
    let rho_steps_y: Vec<f64> = rows.iter().map(|r| r.rho_mean_steps.log2()).collect();
    let rho_ops_y: Vec<f64> = rows.iter().map(|r| r.rho_mean_ops30.log2()).collect();
    let ic_trials_y: Vec<f64> = rows.iter().map(|r| (r.ic_harvest_trials as f64).log2()).collect();
    let ic_ops_y: Vec<f64> = rows.iter().map(|r| (r.ic_ops30 as f64).log2()).collect();

    Panel4Out {
        rows,
        total_rho_solves,
        total_rho_verified,
        total_ic_solves,
        total_ic_verified,
        rho_wins_vs_ic,
        cold_beta50_recoveries,
        rho_ols_steps: ols_log2(&xs, &rho_steps_y),
        rho_ols_ops30: ols_log2(&xs, &rho_ops_y),
        ic_ols_trials: ols_log2(&xs, &ic_trials_y),
        ic_ols_ops30: ols_log2(&xs, &ic_ops_y),
    }
}
