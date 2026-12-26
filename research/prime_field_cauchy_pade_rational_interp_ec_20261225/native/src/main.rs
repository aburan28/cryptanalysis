#![forbid(unsafe_code)]

mod ec;
mod fp;
mod poly;
mod prng;

use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use ec::{pollard_rho_w16_neg, sample_prime_order_curve, Curve, Point};
use fp::{is_prime_u64, sample_prime_bits, Fp, OpCounter};
use poly::{
    cauchy_pade_full_trace, cauchy_pade_reconstruct, eval_rational, newton_interpolate, Poly,
};
use prng::{parse_seed_u64, SplitMix64};

/// Ordinary least squares regression returning (slope, intercept, r_squared).
fn ols_regression(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
    if sxx == 0.0 {
        return (0.0, my, 0.0);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let r2 = if syy == 0.0 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (slope, intercept, r2)
}

/// Binary ROC-AUC for predicting true_bit from pred_score (both in {0, 1} or u64).
fn binary_auc(preds: &[u64], truths: &[u8]) -> f64 {
    let mut pairs: Vec<(u64, u8)> = preds.iter().copied().zip(truths.iter().copied()).collect();
    pairs.sort_by_key(|&(s, _)| s);
    let n_pos = truths.iter().filter(|&&t| t == 1).count() as f64;
    let n_neg = truths.iter().filter(|&&t| t == 0).count() as f64;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    // Average-rank Mann-Whitney U
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        let pos_in_tie = pairs[i..j].iter().filter(|&&(_, t)| t == 1).count() as f64;
        rank_sum_pos += pos_in_tie * avg_rank;
        i = j;
    }
    let u = rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0;
    u / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information (in bits) between two K-bin discrete arrays.
fn miller_madow_mi_bits(a: &[usize], b: &[usize], k_bins: usize) -> f64 {
    let n = a.len();
    if n == 0 {
        return 0.0;
    }
    let nf = n as f64;
    let mut joint = vec![0usize; k_bins * k_bins];
    let mut ma = vec![0usize; k_bins];
    let mut mb = vec![0usize; k_bins];
    for (&x, &y) in a.iter().zip(b.iter()) {
        let xi = x % k_bins;
        let yi = y % k_bins;
        joint[xi * k_bins + yi] += 1;
        ma[xi] += 1;
        mb[yi] += 1;
    }
    let mut mi_raw = 0.0;
    let mut nz_joint = 0usize;
    for xi in 0..k_bins {
        if ma[xi] == 0 {
            continue;
        }
        for yi in 0..k_bins {
            let c = joint[xi * k_bins + yi];
            if c > 0 {
                nz_joint += 1;
                let pxy = (c as f64) / nf;
                let px = (ma[xi] as f64) / nf;
                let py = (mb[yi] as f64) / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let nz_a = ma.iter().filter(|&&c| c > 0).count();
    let nz_b = mb.iter().filter(|&&c| c > 0).count();
    let df = (nz_joint as isize) - (nz_a as isize) - (nz_b as isize) + 1;
    let bias = if df > 0 {
        (df as f64) / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi_raw - bias).max(0.0)
}

/// Sample a random degree-d polynomial over F_p (monic if `monic == true`).
fn sample_poly_exact_deg(d: usize, monic: bool, f: Fp, rng: &mut SplitMix64) -> Poly {
    let mut coeffs = Vec::with_capacity(d + 1);
    for _ in 0..d {
        coeffs.push(rng.gen_range(f.p));
    }
    let lead = if monic {
        1
    } else {
        rng.gen_range_inclusive(1, f.p - 1)
    };
    coeffs.push(lead);
    Poly::from_coeffs(coeffs, f)
}

/// Sample a random coprime pair (P, Q) with deg(P) == d, deg(Q) == d, Q monic.
fn sample_coprime_rational(d: usize, f: Fp, rng: &mut SplitMix64) -> (Poly, Poly) {
    let mut aux = OpCounter::default();
    loop {
        let p_poly = sample_poly_exact_deg(d, false, f, rng);
        let q_poly = sample_poly_exact_deg(d, true, f, rng);
        let g = p_poly.gcd(&q_poly, f, &mut aux);
        if g.deg() == Some(0) {
            return (p_poly, q_poly);
        }
    }
}

/// Sample `count` distinct x values in F_p where den(x) != 0 (and not in `forbidden`).
fn sample_nonpole_xs(
    count: usize,
    den: &Poly,
    f: Fp,
    rng: &mut SplitMix64,
    forbidden: &HashSet<u64>,
) -> Vec<u64> {
    let mut chosen = HashSet::with_capacity(count * 2);
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let x = rng.gen_range(f.p);
        if !forbidden.contains(&x) && !chosen.contains(&x) && den.eval(x, f) != 0 {
            chosen.insert(x);
            out.push(x);
        }
    }
    out
}

/// Extract x-coordinate of an affine point.
#[inline]
fn x_of(pt: Point) -> u64 {
    match pt {
        Point::Aff(x, _) => x,
        Point::Inf => panic!("expected affine point"),
    }
}

struct Panel1Row {
    prime: u64,
    bits: u32,
    deg: usize,
    exact_poly: bool,
    heldout_hits: usize,
    heldout_total: usize,
    fmuls: u64,
    finvs: u64,
    train_interp_deg: usize,
}

struct Panel2Row {
    prime: u64,
    bits: u32,
    order: u64,
    l2_exact: bool,
    l2_heldout_hits: usize,
    l2_fmuls: u64,
    l3_exact: bool,
    l3_heldout_hits: usize,
    l3_fmuls: u64,
}

struct Panel3ARow {
    prime: u64,
    order: u64,
    m_nodes: usize,
    interp_verified: usize,
    interp_deg: usize,
    valid_convergents: usize,
    min_max_deg: usize,
    min_sum_deg: usize,
    max_q_deg: usize,
    eea_fmuls: u64,
    null_min_max_deg: usize,
    null_min_sum_deg: usize,
    l2_min_sum_deg: usize,
}

struct Panel3BFitStats {
    exact_hits: usize,
    total_targets: usize,
    auc: f64,
    mi_bc_bits: f64,
    pole_evals: usize,
}

struct Panel4CurveRow {
    prime: u64,
    bits: u32,
    order: u64,
    m_domain: u64,
    rho_verified: usize,
    rho_mean_steps: f64,
    rho_mean_fmuls: f64,
    rho_s_ratio: f64,
    rho_max_dp_stored: usize,
    dlp_probe_solved: usize,
    dlp_probe_fmuls: u64,
    sqdh_probe_solved: usize,
    sqdh_probe_fmuls: u64,
    full_eea_floor_fmuls: f64,
}

fn run_all(seeds_path: &Path, out_path: &Path) {
    let t_start = Instant::now();
    let seeds_text = fs::read_to_string(seeds_path).expect("read SEEDS.json");
    let get_seed = |k: &str, fallback: u64| parse_seed_u64(&seeds_text, k).unwrap_or(fallback);

    // =========================================================================
    // PANEL 1: Live Cauchy-Pade EEA Random Rational Reconstruction Positive Control A
    // =========================================================================
    let mut rng_p1_primes = SplitMix64::new(get_seed("panel1_prime_gen", 202612259711));
    let mut rng_p1_rat = SplitMix64::new(get_seed("panel1_rational_gen", 202612259712));
    let mut rng_p1_nodes = SplitMix64::new(get_seed("panel1_eval_nodes", 202612259713));

    let p1_bits = [12u32, 14, 16, 18, 20];
    let p1_counts = [5usize, 5, 5, 5, 4];
    let p1_degrees = [2usize, 4, 6, 8];
    let p1_heldout_per = 100usize;

    let mut p1_primes: Vec<(u64, u32)> = Vec::new();
    let mut seen_p1: Vec<u64> = Vec::new();
    for (&b, &cnt) in p1_bits.iter().zip(p1_counts.iter()) {
        for _ in 0..cnt {
            let p = sample_prime_bits(&mut rng_p1_primes, b, &seen_p1);
            seen_p1.push(p);
            p1_primes.push((p, b));
        }
    }

    let mut p1_rows: Vec<Panel1Row> = Vec::with_capacity(96);
    for &(p, bits) in &p1_primes {
        let f = Fp::new(p);
        for &d in &p1_degrees {
            let (p_true, q_true) = sample_coprime_rational(d, f, &mut rng_p1_rat);
            let n_train = 2 * d + 2;
            let empty = HashSet::new();
            let xs_train = sample_nonpole_xs(n_train, &q_true, f, &mut rng_p1_nodes, &empty);
            let ys_train: Vec<u64> = xs_train
                .iter()
                .map(|&x| eval_rational(&p_true, &q_true, x, f).expect("nonpole train"))
                .collect();
            let train_set: HashSet<u64> = xs_train.iter().copied().collect();
            let xs_test =
                sample_nonpole_xs(p1_heldout_per, &q_true, f, &mut rng_p1_nodes, &train_set);

            // Check training polynomial degree (> d)
            let mut aux = OpCounter::default();
            let h_check = newton_interpolate(&xs_train, &ys_train, f, &mut aux);
            let train_interp_deg = h_check.deg().unwrap_or(0);

            let mut ctr = OpCounter::default();
            let rec = cauchy_pade_reconstruct(&xs_train, &ys_train, d, f, &mut ctr);
            let exact_poly =
                rec.num == p_true && rec.den == q_true && rec.coprime && rec.pole_free_on_train;

            let mut heldout_hits = 0usize;
            for &x in &xs_test {
                let y_true = eval_rational(&p_true, &q_true, x, f).expect("nonpole test");
                if eval_rational(&rec.num, &rec.den, x, f) == Some(y_true) {
                    heldout_hits += 1;
                }
            }

            p1_rows.push(Panel1Row {
                prime: p,
                bits,
                deg: d,
                exact_poly,
                heldout_hits,
                heldout_total: p1_heldout_per,
                fmuls: ctr.fmuls,
                finvs: ctr.finvs,
                train_interp_deg,
            });
        }
    }

    // Small-prime dense polynomial expansion degree verification for 1/(x - r) and deg-(2,2) rationals:
    // Confirms explicitly that low-degree rational functions expand to degree ~ p - 2 as polynomials!
    let mut dense_poly_spot_checked = 0usize;
    let mut dense_poly_max_deg_matches = 0usize;
    let mut dense_poly_min_ratio = 1.0f64;
    for p in [101u64, 103, 107, 109, 113, 127, 131, 137] {
        let f = Fp::new(p);
        let (p_true, q_true) = sample_coprime_rational(2, f, &mut rng_p1_rat);
        let mut xs_all = Vec::new();
        let mut ys_all = Vec::new();
        for x in 0..p {
            if let Some(y) = eval_rational(&p_true, &q_true, x, f) {
                xs_all.push(x);
                ys_all.push(y);
            }
        }
        let mut aux = OpCounter::default();
        let h_dense = newton_interpolate(&xs_all, &ys_all, f, &mut aux);
        let d_dense = h_dense.deg().unwrap_or(0);
        let dom = xs_all.len();
        let ratio = (d_dense as f64) / ((dom - 1) as f64);
        if ratio < dense_poly_min_ratio {
            dense_poly_min_ratio = ratio;
        }
        if d_dense >= dom - 3 {
            dense_poly_max_deg_matches += 1;
        }
        dense_poly_spot_checked += 1;
    }

    // Panel 1 OLS fmul slope in log2(p) per fixed degree d, then mean across d
    let mut p1_ols_slopes = Vec::new();
    for &d in &p1_degrees {
        let xs: Vec<f64> = p1_rows
            .iter()
            .filter(|r| r.deg == d)
            .map(|r| (r.prime as f64).log2())
            .collect();
        let ys: Vec<f64> = p1_rows
            .iter()
            .filter(|r| r.deg == d)
            .map(|r| (r.fmuls as f64).log2())
            .collect();
        let (sl, _, _) = ols_regression(&xs, &ys);
        p1_ols_slopes.push(sl);
    }
    let p1_mean_ols_slope = p1_ols_slopes.iter().sum::<f64>() / (p1_ols_slopes.len() as f64);
    let p1_exact_count = p1_rows.iter().filter(|r| r.exact_poly).count();
    let p1_heldout_hits: usize = p1_rows.iter().map(|r| r.heldout_hits).sum();
    let p1_heldout_total: usize = p1_rows.iter().map(|r| r.heldout_total).sum();
    let p1_train_deg_exceeds_d = p1_rows.iter().filter(|r| r.train_interp_deg > r.deg).count();
    let p1_mean_fmuls_d8 = p1_rows
        .iter()
        .filter(|r| r.deg == 8)
        .map(|r| r.fmuls as f64)
        .sum::<f64>()
        / 24.0;

    // =========================================================================
    // PANEL 2: Live Black-Box Lattes L_2(x) & L_3(x) Positive Control B
    // =========================================================================
    let mut rng_p2_curves = SplitMix64::new(get_seed("panel2_curve_gen", 202612259721));
    let mut rng_p2_eval = SplitMix64::new(get_seed("panel2_lattes_eval", 202612259722));

    let p2_bits = [12u32, 14, 16, 18];
    let p2_per_bit = 6usize;
    let p2_heldout = 100usize;
    let mut seen_p2: Vec<u64> = Vec::new();
    let mut p2_rows: Vec<Panel2Row> = Vec::with_capacity(24);

    for &b in &p2_bits {
        for _ in 0..p2_per_bit {
            let p = sample_prime_bits(&mut rng_p2_curves, b, &seen_p2);
            seen_p2.push(p);
            let curve = sample_prime_order_curve(p, &mut rng_p2_curves);
            let f = curve.f;
            let (l2_num_true, l2_den_true) = curve.lattes_l2_polys();
            let (l3_num_true, l3_den_true) = curve.lattes_l3_polys();

            // Sample 20 distinct-x points for training (first 10 for L_2, all 20 for L_3)
            // and 100 disjoint held-out points
            let m_half = (curve.order - 1) / 2;
            let mut used_k: HashSet<u64> = HashSet::new();
            let mut train_pts = Vec::with_capacity(20);
            while train_pts.len() < 20 {
                let k = rng_p2_eval.gen_range_inclusive(1, m_half);
                if used_k.insert(k) {
                    train_pts.push(curve.mul(curve.gen, k));
                }
            }
            let mut test_pts = Vec::with_capacity(p2_heldout);
            while test_pts.len() < p2_heldout {
                let k = rng_p2_eval.gen_range_inclusive(1, m_half);
                if used_k.insert(k) {
                    test_pts.push(curve.mul(curve.gen, k));
                }
            }

            // L_2 black-box pairs (10 pairs)
            let l2_xs: Vec<u64> = train_pts[..10].iter().map(|&pt| x_of(pt)).collect();
            let l2_ys: Vec<u64> = train_pts[..10]
                .iter()
                .map(|&pt| x_of(curve.mul(pt, 2)))
                .collect();
            let mut ctr_l2 = OpCounter::default();
            let rec_l2 = cauchy_pade_reconstruct(&l2_xs, &l2_ys, 4, f, &mut ctr_l2);
            let l2_exact = rec_l2.num == l2_num_true
                && rec_l2.den == l2_den_true
                && rec_l2.num.deg() == Some(4)
                && rec_l2.den.deg() == Some(3);
            let mut l2_hits = 0usize;
            for &pt in &test_pts {
                let x = x_of(pt);
                let y_true = x_of(curve.mul(pt, 2));
                if eval_rational(&rec_l2.num, &rec_l2.den, x, f) == Some(y_true) {
                    l2_hits += 1;
                }
            }

            // L_3 black-box pairs (20 pairs)
            let l3_xs: Vec<u64> = train_pts.iter().map(|&pt| x_of(pt)).collect();
            let l3_ys: Vec<u64> = train_pts
                .iter()
                .map(|&pt| x_of(curve.mul(pt, 3)))
                .collect();
            let mut ctr_l3 = OpCounter::default();
            let rec_l3 = cauchy_pade_reconstruct(&l3_xs, &l3_ys, 9, f, &mut ctr_l3);
            let l3_exact = rec_l3.num == l3_num_true
                && rec_l3.den == l3_den_true
                && rec_l3.num.deg() == Some(9)
                && rec_l3.den.deg() == Some(8);
            let mut l3_hits = 0usize;
            for &pt in &test_pts {
                let x = x_of(pt);
                let y_true = x_of(curve.mul(pt, 3));
                if eval_rational(&rec_l3.num, &rec_l3.den, x, f) == Some(y_true) {
                    l3_hits += 1;
                }
            }

            p2_rows.push(Panel2Row {
                prime: p,
                bits: b,
                order: curve.order,
                l2_exact,
                l2_heldout_hits: l2_hits,
                l2_fmuls: ctr_l2.fmuls,
                l3_exact,
                l3_heldout_hits: l3_hits,
                l3_fmuls: ctr_l3.fmuls,
            });
        }
    }

    let p2_l2_exact = p2_rows.iter().filter(|r| r.l2_exact).count();
    let p2_l3_exact = p2_rows.iter().filter(|r| r.l3_exact).count();
    let p2_l2_heldout: usize = p2_rows.iter().map(|r| r.l2_heldout_hits).sum();
    let p2_l3_heldout: usize = p2_rows.iter().map(|r| r.l3_heldout_hits).sum();
    let p2_xs_logp: Vec<f64> = p2_rows.iter().map(|r| (r.prime as f64).log2()).collect();
    let p2_l2_logf: Vec<f64> = p2_rows.iter().map(|r| (r.l2_fmuls as f64).log2()).collect();
    let p2_l3_logf: Vec<f64> = p2_rows.iter().map(|r| (r.l3_fmuls as f64).log2()).collect();
    let (p2_l2_ols, _, _) = ols_regression(&p2_xs_logp, &p2_l2_logf);
    let (p2_l3_ols, _, _) = ols_regression(&p2_xs_logp, &p2_l3_logf);
    let p2_l2_mean_fmuls =
        p2_rows.iter().map(|r| r.l2_fmuls as f64).sum::<f64>() / (p2_rows.len() as f64);
    let p2_l3_mean_fmuls =
        p2_rows.iter().map(|r| r.l3_fmuls as f64).sum::<f64>() / (p2_rows.len() as f64);

    // =========================================================================
    // PANEL 3A: Exhaustive Minimal Rational Degree rdeg(DLP_G) on 16 Curves p in [151, 509]
    // =========================================================================
    let mut rng_p3a_curves = SplitMix64::new(get_seed("panel3a_small_curve_gen", 202612259731));
    let mut rng_p3a_null = SplitMix64::new(get_seed("panel3a_null_map_gen", 202612259732));

    let p3a_bands = [(151u64, 250u64, 5usize), (251, 380, 5), (381, 509, 6)];
    let mut seen_p3a: Vec<u64> = Vec::new();
    let mut p3a_rows: Vec<Panel3ARow> = Vec::with_capacity(16);

    for &(lo, hi, cnt) in &p3a_bands {
        let primes_in_band: Vec<u64> = (lo..=hi)
            .filter(|&x| is_prime_u64(x) && !seen_p3a.contains(&x))
            .collect();
        let mut band_picked = 0usize;
        while band_picked < cnt {
            let idx = rng_p3a_curves.gen_range(primes_in_band.len() as u64) as usize;
            let p = primes_in_band[idx];
            if seen_p3a.contains(&p) {
                continue;
            }
            seen_p3a.push(p);
            let curve = sample_prime_order_curve(p, &mut rng_p3a_curves);
            let f = curve.f;
            let m = ((curve.order - 1) / 2) as usize;

            // Enumerate all x([k]G) for k = 1..=M
            let mut xs = Vec::with_capacity(m);
            let mut ys_dlp = Vec::with_capacity(m);
            let mut ys_l2 = Vec::with_capacity(m);
            let mut cur = curve.gen;
            for k in 1..=m {
                let x = x_of(cur);
                xs.push(x);
                ys_dlp.push((k as u64) % p);
                ys_l2.push(x_of(curve.mul(cur, 2)));
                cur = curve.add(cur, curve.gen);
            }

            // Full-trace EEA on DLP_G
            let tr_dlp = cauchy_pade_full_trace(&xs, &ys_dlp, f);

            // Matched random-permutation null control on the exact same x-nodes
            let mut ys_null = ys_dlp.clone();
            for i in (1..m).rev() {
                let j = rng_p3a_null.gen_range((i + 1) as u64) as usize;
                ys_null.swap(i, j);
            }
            let tr_null = cauchy_pade_full_trace(&xs, &ys_null, f);

            // Matched L_2(x) control on the exact same M x-nodes
            let tr_l2 = cauchy_pade_full_trace(&xs, &ys_l2, f);

            p3a_rows.push(Panel3ARow {
                prime: p,
                order: curve.order,
                m_nodes: m,
                interp_verified: tr_dlp.interp_verified,
                interp_deg: tr_dlp.interp_deg,
                valid_convergents: tr_dlp.valid_convergents,
                min_max_deg: tr_dlp.min_max_deg,
                min_sum_deg: tr_dlp.min_sum_deg,
                max_q_deg: tr_dlp.max_quotient_deg,
                eea_fmuls: tr_dlp.eea_fmuls,
                null_min_max_deg: tr_null.min_max_deg,
                null_min_sum_deg: tr_null.min_sum_deg,
                l2_min_sum_deg: tr_l2.min_sum_deg,
            });
            band_picked += 1;
        }
    }
    p3a_rows.sort_by_key(|r| r.prime);

    let p3a_total_interp_pts: usize = p3a_rows.iter().map(|r| r.m_nodes).sum();
    let p3a_verified_interp_pts: usize = p3a_rows.iter().map(|r| r.interp_verified).sum();
    let p3a_saturated_sum_m2 = p3a_rows
        .iter()
        .filter(|r| r.min_sum_deg + 2 >= r.m_nodes)
        .count();
    let p3a_saturated_rdeg = p3a_rows
        .iter()
        .filter(|r| r.min_max_deg + 1 >= r.m_nodes / 2)
        .count();
    let p3a_l2_all_deg7 = p3a_rows.iter().filter(|r| r.l2_min_sum_deg == 7).count();
    let p3a_log_m: Vec<f64> = p3a_rows.iter().map(|r| (r.m_nodes as f64).log2()).collect();
    let p3a_log_rdeg: Vec<f64> = p3a_rows
        .iter()
        .map(|r| (r.min_max_deg as f64).log2())
        .collect();
    let p3a_log_sum: Vec<f64> = p3a_rows
        .iter()
        .map(|r| (r.min_sum_deg as f64).log2())
        .collect();
    let (p3a_rdeg_ols, _, p3a_rdeg_r2) = ols_regression(&p3a_log_m, &p3a_log_rdeg);
    let (p3a_sum_ols, _, p3a_sum_r2) = ols_regression(&p3a_log_m, &p3a_log_sum);
    let p3a_mean_sum_ratio = p3a_rows
        .iter()
        .map(|r| (r.min_sum_deg as f64) / (r.m_nodes as f64))
        .sum::<f64>()
        / (p3a_rows.len() as f64);
    let p3a_null_mean_sum_ratio = p3a_rows
        .iter()
        .map(|r| (r.null_min_sum_deg as f64) / (r.m_nodes as f64))
        .sum::<f64>()
        / (p3a_rows.len() as f64);
    let p3a_min_sum_deficit = p3a_rows
        .iter()
        .map(|r| r.m_nodes.saturating_sub(r.min_sum_deg))
        .max()
        .unwrap_or(0);

    // =========================================================================
    // PANEL 3B: Cold Generalization Audit on 28 Cold Curves (12b..18b)
    // =========================================================================
    let mut rng_p3b_curves = SplitMix64::new(get_seed("panel3b_cold_curve_gen", 202612259733));
    let mut rng_p3b_train = SplitMix64::new(get_seed("panel3b_train_nodes", 202612259734));
    let mut rng_p3b_test = SplitMix64::new(get_seed("panel3b_heldout_targets", 202612259735));

    let p3b_bits = [12u32, 13, 14, 15, 16, 17, 18];
    let p3b_per_bit = 4usize;
    let p3b_heldout_per_curve = 1000usize;
    let dlp_degrees = [4usize, 8, 16, 24];
    let sqdh_degrees = [4usize, 8, 16];

    let mut seen_p3b: Vec<u64> = Vec::new();
    let mut cold_curves: Vec<(Curve, u32)> = Vec::with_capacity(28);
    for &b in &p3b_bits {
        for _ in 0..p3b_per_bit {
            let p = sample_prime_bits(&mut rng_p3b_curves, b, &seen_p3b);
            seen_p3b.push(p);
            let curve = sample_prime_order_curve(p, &mut rng_p3b_curves);
            cold_curves.push((curve, b));
        }
    }

    let mut dlp_fit_stats: Vec<Panel3BFitStats> = Vec::with_capacity(112);
    let mut sqdh_fit_stats: Vec<Panel3BFitStats> = Vec::with_capacity(84);
    // Pooled across all 28 curves (28,000 targets per degree) for high-power MI_bc & AUC
    let mut dlp_pool_pred_lsb: [Vec<u64>; 4] = Default::default();
    let mut dlp_pool_true_lsb: [Vec<u8>; 4] = Default::default();
    let mut dlp_pool_pred_bin: [Vec<usize>; 4] = Default::default();
    let mut dlp_pool_true_bin: [Vec<usize>; 4] = Default::default();
    let mut sqdh_pool_pred_lsb: [Vec<u64>; 3] = Default::default();
    let mut sqdh_pool_true_lsb: [Vec<u8>; 3] = Default::default();
    let mut sqdh_pool_pred_bin: [Vec<usize>; 3] = Default::default();
    let mut sqdh_pool_true_bin: [Vec<usize>; 3] = Default::default();
    let mut dlp_curve_generalized = 0usize;
    let mut sqdh_curve_generalized = 0usize;

    // Also save d=24 DLP fit and d=16 SQDH fit per curve for Panel 4 E2E probe
    let mut p4_dlp_fits: Vec<(Poly, Poly, u64)> = Vec::with_capacity(28);
    let mut p4_sqdh_fits: Vec<(Poly, Poly, u64)> = Vec::with_capacity(28);

    for &(curve, _bits) in &cold_curves {
        let f = curve.f;
        let m_half = (curve.order - 1) / 2;

        // Sample 1,000 fresh held-out targets (k_i, x([k_i]G), x([k_i^2 mod N]G))
        let mut test_ks = Vec::with_capacity(p3b_heldout_per_curve);
        let mut test_xs = Vec::with_capacity(p3b_heldout_per_curve);
        let mut test_sq_xs = Vec::with_capacity(p3b_heldout_per_curve);
        let mut test_set = HashSet::with_capacity(p3b_heldout_per_curve * 2);
        while test_ks.len() < p3b_heldout_per_curve {
            let k = rng_p3b_test.gen_range_inclusive(1, m_half);
            if test_set.insert(k) {
                let pt = curve.mul(curve.gen, k);
                let k2 = (((k as u128) * (k as u128)) % (curve.order as u128)) as u64;
                if k2 == 0 {
                    continue;
                }
                let pt2 = curve.mul(curve.gen, k2);
                test_ks.push(k);
                test_xs.push(x_of(pt));
                test_sq_xs.push(x_of(pt2));
            }
        }

        // Sample 50 disjoint training points (distinct from held-out targets)
        let mut train_ks = Vec::with_capacity(50);
        let mut train_xs = Vec::with_capacity(50);
        let mut train_sq_xs = Vec::with_capacity(50);
        let mut used_train = test_set.clone();
        while train_ks.len() < 50 {
            let k = rng_p3b_train.gen_range_inclusive(1, m_half);
            if used_train.insert(k) {
                let k2 = (((k as u128) * (k as u128)) % (curve.order as u128)) as u64;
                if k2 == 0 {
                    continue;
                }
                train_ks.push(k);
                train_xs.push(x_of(curve.mul(curve.gen, k)));
                train_sq_xs.push(x_of(curve.mul(curve.gen, k2)));
            }
        }

        let mut this_curve_dlp_gen = false;
        for (di, &d) in dlp_degrees.iter().enumerate() {
            let n_tr = 2 * d + 2;
            let xs_tr = &train_xs[..n_tr];
            let ys_tr: Vec<u64> = train_ks[..n_tr].iter().map(|&k| k % f.p).collect();
            let mut ctr = OpCounter::default();
            let rec = cauchy_pade_reconstruct(xs_tr, &ys_tr, d, f, &mut ctr);
            if d == 24 {
                p4_dlp_fits.push((rec.num.clone(), rec.den.clone(), ctr.fmuls));
            }

            let mut exact_hits = 0usize;
            let mut pole_evals = 0usize;
            let mut pred_lsbs = Vec::with_capacity(test_ks.len());
            let mut true_lsbs = Vec::with_capacity(test_ks.len());
            let mut pred_bins = Vec::with_capacity(test_ks.len());
            let mut true_bins = Vec::with_capacity(test_ks.len());

            for (&x, &k_true) in test_xs.iter().zip(test_ks.iter()) {
                let y_hat = match eval_rational(&rec.num, &rec.den, x, f) {
                    Some(v) => v,
                    None => {
                        pole_evals += 1;
                        0
                    }
                };
                if y_hat == (k_true % f.p) {
                    exact_hits += 1;
                }
                pred_lsbs.push(y_hat & 1);
                true_lsbs.push((k_true & 1) as u8);
                pred_bins.push((y_hat & 7) as usize);
                true_bins.push((k_true & 7) as usize);
            }
            dlp_pool_pred_lsb[di].extend_from_slice(&pred_lsbs);
            dlp_pool_true_lsb[di].extend_from_slice(&true_lsbs);
            dlp_pool_pred_bin[di].extend_from_slice(&pred_bins);
            dlp_pool_true_bin[di].extend_from_slice(&true_bins);
            let auc = binary_auc(&pred_lsbs, &true_lsbs);
            let mi_bc_bits = miller_madow_mi_bits(&pred_bins, &true_bins, 8);
            let acc = (exact_hits as f64) / (test_ks.len() as f64);
            if acc > 5.0 / (f.p as f64) + 0.01 {
                this_curve_dlp_gen = true;
            }
            dlp_fit_stats.push(Panel3BFitStats {
                exact_hits,
                total_targets: test_ks.len(),
                auc,
                mi_bc_bits,
                pole_evals,
            });
        }
        if this_curve_dlp_gen {
            dlp_curve_generalized += 1;
        }

        let mut this_curve_sqdh_gen = false;
        for (di, &d) in sqdh_degrees.iter().enumerate() {
            let n_tr = 2 * d + 2;
            let xs_tr = &train_xs[..n_tr];
            let ys_tr = &train_sq_xs[..n_tr];
            let mut ctr = OpCounter::default();
            let rec = cauchy_pade_reconstruct(xs_tr, ys_tr, d, f, &mut ctr);
            if d == 16 {
                p4_sqdh_fits.push((rec.num.clone(), rec.den.clone(), ctr.fmuls));
            }

            let mut exact_hits = 0usize;
            let mut pole_evals = 0usize;
            let mut pred_lsbs = Vec::with_capacity(test_ks.len());
            let mut true_lsbs = Vec::with_capacity(test_ks.len());
            let mut pred_bins = Vec::with_capacity(test_ks.len());
            let mut true_bins = Vec::with_capacity(test_ks.len());

            for (&x, &y_true) in test_xs.iter().zip(test_sq_xs.iter()) {
                let y_hat = match eval_rational(&rec.num, &rec.den, x, f) {
                    Some(v) => v,
                    None => {
                        pole_evals += 1;
                        0
                    }
                };
                if y_hat == y_true {
                    exact_hits += 1;
                }
                pred_lsbs.push(y_hat & 1);
                true_lsbs.push((y_true & 1) as u8);
                pred_bins.push((y_hat & 7) as usize);
                true_bins.push((y_true & 7) as usize);
            }
            sqdh_pool_pred_lsb[di].extend_from_slice(&pred_lsbs);
            sqdh_pool_true_lsb[di].extend_from_slice(&true_lsbs);
            sqdh_pool_pred_bin[di].extend_from_slice(&pred_bins);
            sqdh_pool_true_bin[di].extend_from_slice(&true_bins);
            let auc = binary_auc(&pred_lsbs, &true_lsbs);
            let mi_bc_bits = miller_madow_mi_bits(&pred_bins, &true_bins, 8);
            let acc = (exact_hits as f64) / (test_ks.len() as f64);
            if acc > 5.0 / (f.p as f64) + 0.01 {
                this_curve_sqdh_gen = true;
            }
            sqdh_fit_stats.push(Panel3BFitStats {
                exact_hits,
                total_targets: test_ks.len(),
                auc,
                mi_bc_bits,
                pole_evals,
            });
        }
        if this_curve_sqdh_gen {
            sqdh_curve_generalized += 1;
        }
    }

    let dlp_pooled_aucs: Vec<f64> = (0..4)
        .map(|di| binary_auc(&dlp_pool_pred_lsb[di], &dlp_pool_true_lsb[di]))
        .collect();
    let dlp_pooled_mis: Vec<f64> = (0..4)
        .map(|di| miller_madow_mi_bits(&dlp_pool_pred_bin[di], &dlp_pool_true_bin[di], 8))
        .collect();
    let dlp_max_pooled_mi_bc = dlp_pooled_mis.iter().copied().fold(0.0f64, f64::max);
    let dlp_max_pooled_auc_dev = dlp_pooled_aucs
        .iter()
        .map(|&a| (a - 0.5).abs())
        .fold(0.0f64, f64::max);

    let sqdh_pooled_aucs: Vec<f64> = (0..3)
        .map(|di| binary_auc(&sqdh_pool_pred_lsb[di], &sqdh_pool_true_lsb[di]))
        .collect();
    let sqdh_pooled_mis: Vec<f64> = (0..3)
        .map(|di| miller_madow_mi_bits(&sqdh_pool_pred_bin[di], &sqdh_pool_true_bin[di], 8))
        .collect();
    let sqdh_max_pooled_mi_bc = sqdh_pooled_mis.iter().copied().fold(0.0f64, f64::max);
    let sqdh_max_pooled_auc_dev = sqdh_pooled_aucs
        .iter()
        .map(|&a| (a - 0.5).abs())
        .fold(0.0f64, f64::max);

    let dlp_total_hits: usize = dlp_fit_stats.iter().map(|s| s.exact_hits).sum();
    let dlp_total_evals: usize = dlp_fit_stats.iter().map(|s| s.total_targets).sum();
    let dlp_mean_acc = (dlp_total_hits as f64) / (dlp_total_evals as f64);
    let dlp_mean_auc =
        dlp_fit_stats.iter().map(|s| s.auc).sum::<f64>() / (dlp_fit_stats.len() as f64);
    let dlp_mean_mi_bc =
        dlp_fit_stats.iter().map(|s| s.mi_bc_bits).sum::<f64>() / (dlp_fit_stats.len() as f64);
    let dlp_pole_evals: usize = dlp_fit_stats.iter().map(|s| s.pole_evals).sum();

    let sqdh_total_hits: usize = sqdh_fit_stats.iter().map(|s| s.exact_hits).sum();
    let sqdh_total_evals: usize = sqdh_fit_stats.iter().map(|s| s.total_targets).sum();
    let sqdh_mean_acc = (sqdh_total_hits as f64) / (sqdh_total_evals as f64);
    let sqdh_mean_auc =
        sqdh_fit_stats.iter().map(|s| s.auc).sum::<f64>() / (sqdh_fit_stats.len() as f64);
    let sqdh_mean_mi_bc =
        sqdh_fit_stats.iter().map(|s| s.mi_bc_bits).sum::<f64>() / (sqdh_fit_stats.len() as f64);

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (28 Cold Curves x 4 Seeds = 112 Solves)
    // =========================================================================
    let mut rng_p4_targets = SplitMix64::new(get_seed("panel4_e2e_targets", 202612259741));
    let mut rng_p4_rho = SplitMix64::new(get_seed("panel4_rho_walks", 202612259742));
    let seeds_per_curve = 4usize;

    let mut p4_rows: Vec<Panel4CurveRow> = Vec::with_capacity(28);
    let mut total_rho_verified = 0usize;
    let mut total_rho_restarts = 0u64;
    let mut total_dlp_probe_solved = 0usize;
    let mut total_sqdh_probe_solved = 0usize;
    let mut dlp_probe_curves_solved = 0usize;
    let mut sqdh_probe_curves_solved = 0usize;

    for (ci, &(curve, bits)) in cold_curves.iter().enumerate() {
        let m_domain = (curve.order - 1) / 2;
        let (ref p_dlp, ref q_dlp, dlp_fit_fmuls) = p4_dlp_fits[ci];
        let (ref p_sqdh, ref q_sqdh, sqdh_fit_fmuls) = p4_sqdh_fits[ci];

        let mut rho_ver = 0usize;
        let mut rho_steps_sum = 0u64;
        let mut rho_fmuls_sum = 0u64;
        let mut rho_max_dp = 0usize;
        let mut dlp_solved = 0usize;
        let mut sqdh_solved = 0usize;

        for _ in 0..seeds_per_curve {
            let k_secret = rng_p4_targets.gen_range_inclusive(2, m_domain);
            let q_target = curve.mul(curve.gen, k_secret);

            // Arm 3: W=16 negation Pollard rho
            assert!(curve.on_curve(q_target));
            let rr = pollard_rho_w16_neg(&curve, q_target, &mut rng_p4_rho);
            if rr.verified && curve.mul(curve.gen, rr.k_rec) == q_target {
                rho_ver += 1;
            }
            rho_steps_sum += rr.ec_steps;
            rho_fmuls_sum += rr.fmuls;
            total_rho_restarts += rr.restarts;
            if rr.dp_stored > rho_max_dp {
                rho_max_dp = rr.dp_stored;
            }

            // Arm 4: Cold Cauchy-Pade DLP_G probe (d=24)
            let xq = x_of(q_target);
            if let Some(k_hat) = eval_rational(p_dlp, q_dlp, xq, curve.f) {
                if k_hat > 0 && k_hat < curve.order {
                    let pt_hat = curve.mul(curve.gen, k_hat);
                    if pt_hat == q_target || curve.neg(pt_hat) == q_target {
                        dlp_solved += 1;
                    }
                }
            }

            // Arm 5: Cold Cauchy-Pade SQDH probe (d=16)
            let k2 = (((k_secret as u128) * (k_secret as u128)) % (curve.order as u128)) as u64;
            let x_sq_true = x_of(curve.mul(curve.gen, k2));
            if eval_rational(p_sqdh, q_sqdh, xq, curve.f) == Some(x_sq_true) {
                sqdh_solved += 1;
            }
        }

        total_rho_verified += rho_ver;
        total_dlp_probe_solved += dlp_solved;
        total_sqdh_probe_solved += sqdh_solved;
        if dlp_solved > 0 {
            dlp_probe_curves_solved += 1;
        }
        if sqdh_solved > 0 {
            sqdh_probe_curves_solved += 1;
        }

        let mean_steps = (rho_steps_sum as f64) / (seeds_per_curve as f64);
        let mean_fmuls = (rho_fmuls_sum as f64) / (seeds_per_curve as f64);
        let s_ratio = mean_steps / (curve.order as f64).sqrt();
        // Exact quadratic full-domain Newton + EEA fmul floor: 2.5 * M^2 (calibrated from Panel 3A)
        let full_eea_floor_fmuls = 2.5 * (m_domain as f64) * (m_domain as f64);

        p4_rows.push(Panel4CurveRow {
            prime: curve.f.p,
            bits,
            order: curve.order,
            m_domain,
            rho_verified: rho_ver,
            rho_mean_steps: mean_steps,
            rho_mean_fmuls: mean_fmuls,
            rho_s_ratio: s_ratio,
            rho_max_dp_stored: rho_max_dp,
            dlp_probe_solved: dlp_solved,
            dlp_probe_fmuls: dlp_fit_fmuls,
            sqdh_probe_solved: sqdh_solved,
            sqdh_probe_fmuls: sqdh_fit_fmuls,
            full_eea_floor_fmuls,
        });
    }

    let p4_log_n: Vec<f64> = p4_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let p4_log_rho_steps: Vec<f64> = p4_rows.iter().map(|r| r.rho_mean_steps.log2()).collect();
    let p4_log_rho_fmuls: Vec<f64> = p4_rows.iter().map(|r| r.rho_mean_fmuls.log2()).collect();
    let p4_log_eea_floor: Vec<f64> = p4_rows
        .iter()
        .map(|r| r.full_eea_floor_fmuls.log2())
        .collect();
    let (p4_rho_steps_ols, _, p4_rho_steps_r2) = ols_regression(&p4_log_n, &p4_log_rho_steps);
    let (p4_rho_fmuls_ols, _, _) = ols_regression(&p4_log_n, &p4_log_rho_fmuls);
    let (p4_eea_floor_ols, _, _) = ols_regression(&p4_log_n, &p4_log_eea_floor);
    let p4_rho_mean_s =
        p4_rows.iter().map(|r| r.rho_s_ratio).sum::<f64>() / (p4_rows.len() as f64);
    let p4_rho_max_dp = p4_rows
        .iter()
        .map(|r| r.rho_max_dp_stored)
        .max()
        .unwrap_or(0);
    let p4_18b_rho_fmuls = p4_rows
        .iter()
        .filter(|r| r.bits == 18)
        .map(|r| r.rho_mean_fmuls)
        .sum::<f64>()
        / 4.0;
    let p4_18b_eea_floor_fmuls = p4_rows
        .iter()
        .filter(|r| r.bits == 18)
        .map(|r| r.full_eea_floor_fmuls)
        .sum::<f64>()
        / 4.0;
    let p4_18b_eea_to_rho_ratio = p4_18b_eea_floor_fmuls / p4_18b_rho_fmuls;
    let p4_rho_wins_vs_dlp_probe = p4_rows
        .iter()
        .filter(|r| r.rho_verified == seeds_per_curve && r.dlp_probe_solved == 0)
        .count();
    let p4_rho_wins_vs_sqdh_probe = p4_rows
        .iter()
        .filter(|r| r.rho_verified == seeds_per_curve && r.sqdh_probe_solved == 0)
        .count();
    let p4_rho_wins_vs_full_eea = p4_rows
        .iter()
        .filter(|r| r.rho_mean_fmuls < r.full_eea_floor_fmuls)
        .count();

    let elapsed_s = t_start.elapsed().as_secs_f64();

    // =========================================================================
    // Emit exact JSON results
    // =========================================================================
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }

    let mut json = String::with_capacity(32768);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-CAUCHY-PADE-RATIONAL-INTERPOLATION-EC-WALL-20261225\",\n");
    json.push_str("  \"experiment_id\": \"EXP-PPAD-001\",\n");
    json.push_str(&format!("  \"wall_s\": {elapsed_s:.6},\n"));

    // Panel 1 summary
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"total_primes\": {},\n", p1_primes.len()));
    json.push_str(&format!("    \"total_instances\": {},\n", p1_rows.len()));
    json.push_str(&format!("    \"exact_recovered\": {p1_exact_count},\n"));
    json.push_str(&format!("    \"heldout_hits\": {p1_heldout_hits},\n"));
    json.push_str(&format!("    \"heldout_total\": {p1_heldout_total},\n"));
    json.push_str(&format!(
        "    \"train_interp_deg_exceeds_d\": {p1_train_deg_exceeds_d},\n"
    ));
    json.push_str(&format!(
        "    \"dense_poly_spot_checked\": {dense_poly_spot_checked},\n"
    ));
    json.push_str(&format!(
        "    \"dense_poly_max_deg_matches\": {dense_poly_max_deg_matches},\n"
    ));
    json.push_str(&format!(
        "    \"dense_poly_min_deg_ratio\": {dense_poly_min_ratio:.6},\n"
    ));
    json.push_str(&format!(
        "    \"mean_ols_fmul_slope\": {p1_mean_ols_slope:.6},\n"
    ));
    json.push_str(&format!(
        "    \"mean_fmuls_d8\": {p1_mean_fmuls_d8:.2},\n"
    ));
    json.push_str(&format!(
        "    \"ols_slopes_by_deg\": [{:.6}, {:.6}, {:.6}, {:.6}]\n",
        p1_ols_slopes[0], p1_ols_slopes[1], p1_ols_slopes[2], p1_ols_slopes[3]
    ));
    json.push_str("  },\n");

    // Panel 2 summary
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p2_rows.len()));
    json.push_str(&format!("    \"l2_exact_recovered\": {p2_l2_exact},\n"));
    json.push_str(&format!("    \"l3_exact_recovered\": {p2_l3_exact},\n"));
    json.push_str(&format!(
        "    \"total_maps_recovered\": {},\n",
        p2_l2_exact + p2_l3_exact
    ));
    json.push_str(&format!("    \"l2_heldout_hits\": {p2_l2_heldout},\n"));
    json.push_str(&format!("    \"l3_heldout_hits\": {p2_l3_heldout},\n"));
    json.push_str(&format!(
        "    \"total_heldout_hits\": {},\n",
        p2_l2_heldout + p2_l3_heldout
    ));
    json.push_str("    \"total_heldout_checks\": 4800,\n");
    json.push_str(&format!("    \"l2_ols_fmul_slope\": {p2_l2_ols:.6},\n"));
    json.push_str(&format!("    \"l3_ols_fmul_slope\": {p2_l3_ols:.6},\n"));
    json.push_str(&format!(
        "    \"l2_mean_fmuls\": {p2_l2_mean_fmuls:.2},\n"
    ));
    json.push_str(&format!(
        "    \"l3_mean_fmuls\": {p2_l3_mean_fmuls:.2}\n"
    ));
    json.push_str("  },\n");

    // Panel 3A summary
    json.push_str("  \"panel3a_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p3a_rows.len()));
    json.push_str(&format!(
        "    \"interp_verified_points\": {p3a_verified_interp_pts},\n"
    ));
    json.push_str(&format!(
        "    \"interp_total_points\": {p3a_total_interp_pts},\n"
    ));
    json.push_str(&format!(
        "    \"saturated_sum_ge_m_minus_2\": {p3a_saturated_sum_m2},\n"
    ));
    json.push_str(&format!(
        "    \"saturated_rdeg_ge_half_m_minus_1\": {p3a_saturated_rdeg},\n"
    ));
    json.push_str(&format!(
        "    \"max_sum_deficit_below_m\": {p3a_min_sum_deficit},\n"
    ));
    json.push_str(&format!("    \"l2_control_deg7_count\": {p3a_l2_all_deg7},\n"));
    json.push_str(&format!("    \"rdeg_ols_slope\": {p3a_rdeg_ols:.6},\n"));
    json.push_str(&format!("    \"rdeg_ols_r2\": {p3a_rdeg_r2:.6},\n"));
    json.push_str(&format!("    \"sum_deg_ols_slope\": {p3a_sum_ols:.6},\n"));
    json.push_str(&format!("    \"sum_deg_ols_r2\": {p3a_sum_r2:.6},\n"));
    json.push_str(&format!(
        "    \"mean_sum_to_m_ratio\": {p3a_mean_sum_ratio:.6},\n"
    ));
    json.push_str(&format!(
        "    \"null_mean_sum_to_m_ratio\": {p3a_null_mean_sum_ratio:.6}\n"
    ));
    json.push_str("  },\n");

    // Panel 3A per-curve rows
    json.push_str("  \"panel3a_curves\": [\n");
    for (i, r) in p3a_rows.iter().enumerate() {
        let comma = if i + 1 < p3a_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\": {}, \"N\": {}, \"M\": {}, \"interp_deg\": {}, \"valid_conv\": {}, \"min_max_deg\": {}, \"min_sum_deg\": {}, \"max_q_deg\": {}, \"eea_fmuls\": {}, \"null_min_max_deg\": {}, \"null_min_sum_deg\": {}, \"l2_min_sum_deg\": {}}}{}\n",
            r.prime, r.order, r.m_nodes, r.interp_deg, r.valid_convergents, r.min_max_deg,
            r.min_sum_deg, r.max_q_deg, r.eea_fmuls, r.null_min_max_deg, r.null_min_sum_deg,
            r.l2_min_sum_deg, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3B summary
    json.push_str("  \"panel3b_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", cold_curves.len()));
    json.push_str(&format!(
        "    \"heldout_targets_total\": {},\n",
        cold_curves.len() * p3b_heldout_per_curve
    ));
    json.push_str(&format!("    \"dlp_fits_total\": {},\n", dlp_fit_stats.len()));
    json.push_str(&format!(
        "    \"dlp_curves_generalized\": {dlp_curve_generalized},\n"
    ));
    json.push_str(&format!("    \"dlp_exact_hits\": {dlp_total_hits},\n"));
    json.push_str(&format!("    \"dlp_total_evals\": {dlp_total_evals},\n"));
    json.push_str(&format!("    \"dlp_mean_acc\": {dlp_mean_acc:.8},\n"));
    json.push_str(&format!("    \"dlp_mean_auc\": {dlp_mean_auc:.6},\n"));
    json.push_str(&format!(
        "    \"dlp_max_pooled_auc_dev\": {dlp_max_pooled_auc_dev:.6},\n"
    ));
    json.push_str(&format!(
        "    \"dlp_pooled_aucs\": [{:.6}, {:.6}, {:.6}, {:.6}],\n",
        dlp_pooled_aucs[0], dlp_pooled_aucs[1], dlp_pooled_aucs[2], dlp_pooled_aucs[3]
    ));
    json.push_str(&format!(
        "    \"dlp_max_pooled_mi_bc_bits\": {dlp_max_pooled_mi_bc:.6},\n"
    ));
    json.push_str(&format!(
        "    \"dlp_pooled_mi_bc_bits\": [{:.6}, {:.6}, {:.6}, {:.6}],\n",
        dlp_pooled_mis[0], dlp_pooled_mis[1], dlp_pooled_mis[2], dlp_pooled_mis[3]
    ));
    json.push_str(&format!("    \"dlp_per_fit_mean_mi_bc_bits\": {dlp_mean_mi_bc:.6},\n"));
    json.push_str(&format!("    \"dlp_pole_evals\": {dlp_pole_evals},\n"));
    json.push_str(&format!("    \"sqdh_fits_total\": {},\n", sqdh_fit_stats.len()));
    json.push_str(&format!(
        "    \"sqdh_curves_generalized\": {sqdh_curve_generalized},\n"
    ));
    json.push_str(&format!("    \"sqdh_exact_hits\": {sqdh_total_hits},\n"));
    json.push_str(&format!("    \"sqdh_total_evals\": {sqdh_total_evals},\n"));
    json.push_str(&format!("    \"sqdh_mean_acc\": {sqdh_mean_acc:.8},\n"));
    json.push_str(&format!("    \"sqdh_mean_auc\": {sqdh_mean_auc:.6},\n"));
    json.push_str(&format!(
        "    \"sqdh_max_pooled_auc_dev\": {sqdh_max_pooled_auc_dev:.6},\n"
    ));
    json.push_str(&format!(
        "    \"sqdh_pooled_aucs\": [{:.6}, {:.6}, {:.6}],\n",
        sqdh_pooled_aucs[0], sqdh_pooled_aucs[1], sqdh_pooled_aucs[2]
    ));
    json.push_str(&format!(
        "    \"sqdh_max_pooled_mi_bc_bits\": {sqdh_max_pooled_mi_bc:.6},\n"
    ));
    json.push_str(&format!(
        "    \"sqdh_pooled_mi_bc_bits\": [{:.6}, {:.6}, {:.6}],\n",
        sqdh_pooled_mis[0], sqdh_pooled_mis[1], sqdh_pooled_mis[2]
    ));
    json.push_str(&format!(
        "    \"sqdh_per_fit_mean_mi_bc_bits\": {sqdh_mean_mi_bc:.6}\n"
    ));
    json.push_str("  },\n");

    // Panel 4 summary
    json.push_str("  \"panel4_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p4_rows.len()));
    json.push_str(&format!(
        "    \"total_solves_per_arm\": {},\n",
        p4_rows.len() * seeds_per_curve
    ));
    json.push_str(&format!("    \"p1_random_rat_recovered\": {p1_exact_count},\n"));
    json.push_str(&format!(
        "    \"p2_lattes_recovered\": {},\n",
        p2_l2_exact + p2_l3_exact
    ));
    json.push_str(&format!("    \"rho_verified\": {total_rho_verified},\n"));
    json.push_str(&format!("    \"rho_mean_s\": {p4_rho_mean_s:.6},\n"));
    json.push_str(&format!(
        "    \"rho_steps_ols_slope\": {p4_rho_steps_ols:.6},\n"
    ));
    json.push_str(&format!("    \"rho_steps_ols_r2\": {p4_rho_steps_r2:.6},\n"));
    json.push_str(&format!(
        "    \"rho_fmuls_ols_slope\": {p4_rho_fmuls_ols:.6},\n"
    ));
    json.push_str(&format!("    \"rho_max_dp_stored\": {p4_rho_max_dp},\n"));
    json.push_str(&format!(
        "    \"rho_total_restarts\": {total_rho_restarts},\n"
    ));
    json.push_str(&format!(
        "    \"dlp_probe_curves_solved\": {dlp_probe_curves_solved},\n"
    ));
    json.push_str(&format!(
        "    \"dlp_probe_targets_solved\": {total_dlp_probe_solved},\n"
    ));
    json.push_str(&format!(
        "    \"sqdh_probe_curves_solved\": {sqdh_probe_curves_solved},\n"
    ));
    json.push_str(&format!(
        "    \"sqdh_probe_targets_solved\": {total_sqdh_probe_solved},\n"
    ));
    json.push_str(&format!(
        "    \"full_eea_floor_ols_slope\": {p4_eea_floor_ols:.6},\n"
    ));
    json.push_str(&format!(
        "    \"full_eea_18b_to_rho_ratio\": {p4_18b_eea_to_rho_ratio:.2},\n"
    ));
    json.push_str(&format!(
        "    \"rho_wins_vs_dlp_probe\": {p4_rho_wins_vs_dlp_probe},\n"
    ));
    json.push_str(&format!(
        "    \"rho_wins_vs_sqdh_probe\": {p4_rho_wins_vs_sqdh_probe},\n"
    ));
    json.push_str(&format!(
        "    \"rho_wins_vs_full_eea\": {p4_rho_wins_vs_full_eea}\n"
    ));
    json.push_str("  },\n");

    // Panel 4 per-curve rows
    json.push_str("  \"panel4_curves\": [\n");
    for (i, r) in p4_rows.iter().enumerate() {
        let comma = if i + 1 < p4_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\": {}, \"bits\": {}, \"N\": {}, \"M\": {}, \"rho_ver\": {}, \"rho_steps\": {:.2}, \"rho_fmuls\": {:.2}, \"rho_s\": {:.4}, \"rho_dp\": {}, \"dlp_solved\": {}, \"dlp_fmuls\": {}, \"sqdh_solved\": {}, \"sqdh_fmuls\": {}, \"full_eea_fmuls\": {:.1}}}{}\n",
            r.prime, r.bits, r.order, r.m_domain, r.rho_verified, r.rho_mean_steps,
            r.rho_mean_fmuls, r.rho_s_ratio, r.rho_max_dp_stored, r.dlp_probe_solved,
            r.dlp_probe_fmuls, r.sqdh_probe_solved, r.sqdh_probe_fmuls, r.full_eea_floor_fmuls,
            comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 1 & Panel 2 bit-band rows for plotting
    json.push_str("  \"panel1_rows\": [\n");
    for (i, r) in p1_rows.iter().enumerate() {
        let comma = if i + 1 < p1_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\": {}, \"bits\": {}, \"deg\": {}, \"exact\": {}, \"heldout\": {}, \"fmuls\": {}, \"finvs\": {}}}{}\n",
            r.prime, r.bits, r.deg, r.exact_poly, r.heldout_hits, r.fmuls, r.finvs, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_rows\": [\n");
    for (i, r) in p2_rows.iter().enumerate() {
        let comma = if i + 1 < p2_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\": {}, \"bits\": {}, \"N\": {}, \"l2_exact\": {}, \"l2_hits\": {}, \"l2_fmuls\": {}, \"l3_exact\": {}, \"l3_hits\": {}, \"l3_fmuls\": {}}}{}\n",
            r.prime, r.bits, r.order, r.l2_exact, r.l2_heldout_hits, r.l2_fmuls,
            r.l3_exact, r.l3_heldout_hits, r.l3_fmuls, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    fs::write(out_path, json).expect("write results.json");

    println!(
        "Wave 97B (EXP-PPAD-001) complete in {:.3}s | P1: {}/96 ({}/{}) OLS={:.4} | P2: L2 {}/24 L3 {}/24 ({}/4800) OLS=({:.4},{:.4}) | P3A: {}/16 sum>=M-2, {}/16 rdeg>=M/2-1, OLS={:.4} R2={:.5} (L2 deg7: {}/16) | P3B: DLP {}/28 (acc={:.6} AUC={:.4} MI={:.6}b) SQDH {}/28 (acc={:.6} AUC={:.4} MI={:.6}b) | P4: rho {}/112 (S={:.4} OLS={:.4}) DLP-probe {}/28 SQDH-probe {}/28",
        elapsed_s,
        p1_exact_count,
        p1_heldout_hits,
        p1_heldout_total,
        p1_mean_ols_slope,
        p2_l2_exact,
        p2_l3_exact,
        p2_l2_heldout + p2_l3_heldout,
        p2_l2_ols,
        p2_l3_ols,
        p3a_saturated_sum_m2,
        p3a_saturated_rdeg,
        p3a_rdeg_ols,
        p3a_rdeg_r2,
        p3a_l2_all_deg7,
        dlp_curve_generalized,
        dlp_mean_acc,
        dlp_mean_auc,
        dlp_max_pooled_mi_bc,
        sqdh_curve_generalized,
        sqdh_mean_acc,
        sqdh_mean_auc,
        sqdh_max_pooled_mi_bc,
        total_rho_verified,
        p4_rho_mean_s,
        p4_rho_steps_ols,
        dlp_probe_curves_solved,
        sqdh_probe_curves_solved
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::from("SEEDS.json");
    let mut out_path = String::from("results.json");
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown argument: {other}"),
        }
    }
    run_all(Path::new(&seeds_path), Path::new(&out_path));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fp_arithmetic_and_sqrt() {
        let f = Fp::new(10007);
        for a in [1u64, 2, 17, 5003, 10006] {
            let inv = f.inv(a).unwrap();
            assert_eq!(f.mul(a, inv), 1);
            let sq = f.mul(a, a);
            let r = f.sqrt(sq).unwrap();
            assert_eq!(f.mul(r, r), sq);
        }
    }

    #[test]
    fn test_poly_div_rem_and_gcd() {
        let f = Fp::new(257);
        let mut ctr = OpCounter::default();
        let a = Poly::from_coeffs(vec![3, 5, 7, 11, 2], f);
        let b = Poly::from_coeffs(vec![2, 1, 4], f);
        let (q, r) = a.div_rem(&b, f, &mut ctr);
        let recon = q.mul(&b, f, &mut ctr).add(&r, f);
        assert_eq!(recon, a);
        assert!(r.deg().unwrap_or(0) < b.deg().unwrap());

        let g = a.mul(&b, f, &mut ctr).gcd(&b, f, &mut ctr);
        assert_eq!(g, b.make_monic(f, &mut ctr));
    }

    #[test]
    fn test_cauchy_pade_random_rational_exact() {
        let f = Fp::new(65537);
        let mut rng = SplitMix64::new(42);
        for d in [2usize, 4, 6] {
            let (p_true, q_true) = sample_coprime_rational(d, f, &mut rng);
            let empty = HashSet::new();
            let xs = sample_nonpole_xs(2 * d + 2, &q_true, f, &mut rng, &empty);
            let ys: Vec<u64> = xs
                .iter()
                .map(|&x| eval_rational(&p_true, &q_true, x, f).unwrap())
                .collect();
            let mut ctr = OpCounter::default();
            let rec = cauchy_pade_reconstruct(&xs, &ys, d, f, &mut ctr);
            assert_eq!(rec.num, p_true);
            assert_eq!(rec.den, q_true);
            assert!(rec.coprime && rec.pole_free_on_train);
        }
    }

    #[test]
    fn test_lattes_l2_l3_symbolic_and_blackbox() {
        let mut rng = SplitMix64::new(1337);
        let curve = sample_prime_order_curve(4099, &mut rng);
        let f = curve.f;
        let (p2, q2) = curve.lattes_l2_polys();
        let (p3, q3) = curve.lattes_l3_polys();
        assert_eq!(p2.deg(), Some(4));
        assert_eq!(q2.deg(), Some(3));
        assert_eq!(p3.deg(), Some(9));
        assert_eq!(q3.deg(), Some(8));

        let mut xs = Vec::new();
        let mut y2 = Vec::new();
        let mut y3 = Vec::new();
        for k in 1u64..=20 {
            let pt = curve.mul(curve.gen, k);
            let x = x_of(pt);
            let x2 = x_of(curve.mul(pt, 2));
            let x3 = x_of(curve.mul(pt, 3));
            assert_eq!(eval_rational(&p2, &q2, x, f), Some(x2));
            assert_eq!(eval_rational(&p3, &q3, x, f), Some(x3));
            xs.push(x);
            y2.push(x2);
            y3.push(x3);
        }
        let mut ctr = OpCounter::default();
        let r2 = cauchy_pade_reconstruct(&xs[..10], &y2[..10], 4, f, &mut ctr);
        assert_eq!(r2.num, p2);
        assert_eq!(r2.den, q2);
        let r3 = cauchy_pade_reconstruct(&xs, &y3, 9, f, &mut ctr);
        assert_eq!(r3.num, p3);
        assert_eq!(r3.den, q3);
    }

    #[test]
    fn test_full_trace_eea_finds_exact_l2_and_saturates_dlp() {
        let mut rng = SplitMix64::new(9001);
        let curve = sample_prime_order_curve(151, &mut rng);
        let f = curve.f;
        let m = ((curve.order - 1) / 2) as usize;
        let mut xs = Vec::with_capacity(m);
        let mut ys_dlp = Vec::with_capacity(m);
        let mut ys_l2 = Vec::with_capacity(m);
        for k in 1..=m {
            let pt = curve.mul(curve.gen, k as u64);
            xs.push(x_of(pt));
            ys_dlp.push((k as u64) % f.p);
            ys_l2.push(x_of(curve.mul(pt, 2)));
        }
        let tr_l2 = cauchy_pade_full_trace(&xs, &ys_l2, f);
        assert_eq!(tr_l2.interp_verified, m);
        assert_eq!(tr_l2.min_sum_deg, 7);
        assert_eq!(tr_l2.min_max_deg, 4);

        let tr_dlp = cauchy_pade_full_trace(&xs, &ys_dlp, f);
        assert_eq!(tr_dlp.interp_verified, m);
        assert!(tr_dlp.min_sum_deg + 2 >= m);
    }

    #[test]
    fn test_pollard_rho_w16_neg_verifies() {
        let mut rng = SplitMix64::new(777);
        let curve = sample_prime_order_curve(4099, &mut rng);
        let secret = 1234u64 % (curve.order - 1) + 1;
        let target = curve.mul(curve.gen, secret);
        let res = pollard_rho_w16_neg(&curve, target, &mut rng);
        assert!(res.verified);
        assert_eq!(res.k_rec, secret);
    }
}
