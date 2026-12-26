#![forbid(unsafe_code)]

mod ec;
mod fp;
mod prng;
mod semaev;
mod solvers;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use ec::{generate_prime_order_curve, Curve, Point};
use fp::{classify_monic_cubic, fp_legendre, fp_neg, poly_distinct_roots, CubicSplit, Poly};
use prng::{parse_seed_field, SplitMix64};
use semaev::{elem_sym3, s4_sylvester_resultant, s4_sym_eval, s4_sym_quartic_in_e3};
use solvers::{idealized_free_s4_oracle_lb, solve_rho_neg_w16, solve_s3_m2_ic, solve_vieta_s4_sym_ic};

const PERMS4: [[usize; 4]; 24] = [
    [0, 1, 2, 3], [0, 1, 3, 2], [0, 2, 1, 3], [0, 2, 3, 1], [0, 3, 1, 2], [0, 3, 2, 1],
    [1, 0, 2, 3], [1, 0, 3, 2], [1, 2, 0, 3], [1, 2, 3, 0], [1, 3, 0, 2], [1, 3, 2, 0],
    [2, 0, 1, 3], [2, 0, 3, 1], [2, 1, 0, 3], [2, 1, 3, 0], [2, 3, 0, 1], [2, 3, 1, 0],
    [3, 0, 1, 2], [3, 0, 2, 1], [3, 1, 0, 2], [3, 1, 2, 0], [3, 2, 0, 1], [3, 2, 1, 0],
];

fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    (slope, intercept)
}

/// Wilson-Hilferty normal Z-score for a chi-square statistic with `df` degrees of freedom.
fn chi2_zscore(chi2: f64, df: usize) -> f64 {
    let k = df as f64;
    if chi2 <= 0.0 || k <= 0.0 {
        return 0.0;
    }
    let a = 2.0 / (9.0 * k);
    ((chi2 / k).cbrt() - (1.0 - a)) / a.sqrt()
}

fn chi2_uniform_bins(bins: &[u64]) -> (f64, f64) {
    let total: u64 = bins.iter().sum();
    if total == 0 || bins.len() < 2 {
        return (0.0, 0.0);
    }
    let exp = total as f64 / bins.len() as f64;
    let chi2: f64 = bins
        .iter()
        .map(|&c| {
            let d = c as f64 - exp;
            d * d / exp
        })
        .sum();
    (chi2, chi2_zscore(chi2, bins.len() - 1))
}

fn binomial_z(obs: u64, n: u64, prob: f64) -> f64 {
    if n == 0 || prob <= 0.0 || prob >= 1.0 {
        return 0.0;
    }
    let nf = n as f64;
    let mean = nf * prob;
    let sd = (nf * prob * (1.0 - prob)).sqrt();
    if sd == 0.0 {
        0.0
    } else {
        (obs as f64 - mean) / sd
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::from("SEEDS.json");
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1;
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path)
        .unwrap_or_else(|e| panic!("failed to read {seeds_path}: {e}"));

    let mut rng_p1_curves = SplitMix64::new(parse_seed_field(&seeds_text, "panel1_curve_gen"));
    let mut rng_p1_id = SplitMix64::new(parse_seed_field(&seeds_text, "panel1_s4_identity"));
    let mut rng_p1_perm = SplitMix64::new(parse_seed_field(&seeds_text, "panel1_s4_perms"));
    let mut rng_p1_box = SplitMix64::new(parse_seed_field(&seeds_text, "panel1_archimedean_box"));
    let mut rng_p1_cheb = SplitMix64::new(parse_seed_field(&seeds_text, "panel1_chebotarev_cubics"));

    let mut rng_p2_wrap = SplitMix64::new(parse_seed_field(&seeds_text, "panel2_wrap_sweep"));
    let mut rng_p2_unif = SplitMix64::new(parse_seed_field(&seeds_text, "panel2_vieta_uniform"));
    let mut rng_p2_sbox = SplitMix64::new(parse_seed_field(&seeds_text, "panel2_vieta_smallbox"));

    let mut rng_p3_curves = SplitMix64::new(parse_seed_field(&seeds_text, "panel3_curve_gen"));
    let mut rng_p3_targets = SplitMix64::new(parse_seed_field(&seeds_text, "panel3_targets"));
    let mut rng_p3_rho = SplitMix64::new(parse_seed_field(&seeds_text, "panel3_rho_walks"));
    let mut rng_p3_vieta = SplitMix64::new(parse_seed_field(&seeds_text, "panel3_vieta_ic"));
    let mut rng_p3_s3 = SplitMix64::new(parse_seed_field(&seeds_text, "panel3_s3_m2_ic"));

    // Generate 32 cold prime-order curves for Panels 1 & 2 (12b..20b)
    let panel2_bits: [u32; 32] = [
        12, 12, 12, 12, 12, 12, 12, 12,
        14, 14, 14, 14, 14, 14, 14, 14,
        16, 16, 16, 16, 16, 16,
        18, 18, 18, 18, 18, 18,
        20, 20, 20, 20,
    ];
    let curves32: Vec<Curve> = panel2_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p1_curves))
        .collect();

    // =========================================================================
    // PANEL 1: Live Positive Controls
    // =========================================================================
    let mut p1_id_total = 0u64;
    let mut p1_id_passed = 0u64;
    let mut p1_ec_vanish_total = 0u64;
    let mut p1_ec_vanish_passed = 0u64;
    let mut p1_box_total = 0u64;
    let mut p1_box_passed = 0u64;
    let mut p1_box_wraps = 0u64;
    let mut dummy_fmul = 0u64;

    for c in &curves32 {
        assert!(c.bits >= 12 && c.is_on_curve_check(c.gen));
        // 750 random triples + 750 genuine EC 4-tuples per curve = 24,000 each
        for _ in 0..750 {
            let x1 = rng_p1_id.gen_range(c.p);
            let x2 = rng_p1_id.gen_range(c.p);
            let x3 = rng_p1_id.gen_range(c.p);
            let x4 = rng_p1_id.gen_range(c.p);
            let (e1, e2, e3) = elem_sym3(x1, x2, x3, c.p, &mut dummy_fmul);
            let v_sym = s4_sym_eval(c, e1, e2, e3, x4, &mut dummy_fmul);
            let v_res = s4_sylvester_resultant(c, x1, x2, x3, x4, &mut dummy_fmul);
            let qpoly = s4_sym_quartic_in_e3(c, e1, e2, x4, &mut dummy_fmul);
            let v_q = Poly::new(qpoly.to_vec(), c.p).eval(e3, c.p, &mut dummy_fmul);
            p1_id_total += 1;
            if v_sym == v_res && v_sym == v_q {
                p1_id_passed += 1;
            }
        }
        // Genuine EC 4-tuples P1 + P2 + P3 = Q => S_4^{sym}(e1, e2, e3, x_Q) == 0
        for _ in 0..750 {
            let k1 = 1 + rng_p1_id.gen_range(c.order - 1);
            let k2 = 1 + rng_p1_id.gen_range(c.order - 1);
            let k3 = 1 + rng_p1_id.gen_range(c.order - 1);
            let p1 = c.mul_scalar(k1, c.gen, &mut dummy_fmul);
            let p2 = c.mul_scalar(k2, c.gen, &mut dummy_fmul);
            let p3 = c.mul_scalar(k3, c.gen, &mut dummy_fmul);
            let q = c.add(c.add(p1, p2, &mut dummy_fmul), p3, &mut dummy_fmul);
            if let (
                Point::Affine(x1, _),
                Point::Affine(x2, _),
                Point::Affine(x3, _),
                Point::Affine(xq, _),
            ) = (p1, p2, p3, q)
            {
                let (e1, e2, e3) = elem_sym3(x1, x2, x3, c.p, &mut dummy_fmul);
                p1_ec_vanish_total += 1;
                if s4_sym_eval(c, e1, e2, e3, xq, &mut dummy_fmul) == 0 {
                    p1_ec_vanish_passed += 1;
                }
            }
        }
        // Archimedean Cauchy box over Z when B < p^{1/3} (exact B^3 < p)
        let mut b_arch = (c.p as f64).cbrt().floor() as u64;
        while b_arch > 4 && b_arch.saturating_mul(b_arch).saturating_mul(b_arch) >= c.p {
            b_arch -= 1;
        }
        for _ in 0..750 {
            let a = rng_p1_box.gen_range(b_arch - 2);
            let b = a + 1 + rng_p1_box.gen_range(b_arch - 1 - (a + 1));
            let d = b + 1 + rng_p1_box.gen_range(b_arch - (b + 1));
            let e1_z = a + b + d;
            let e2_z = a * b + a * d + b * d;
            let e3_z = a * b * d;
            let e3_mod = e3_z % c.p;
            let ok = e1_z < 3 * b_arch
                && e2_z < 3 * b_arch * b_arch
                && e3_z < b_arch * b_arch * b_arch
                && d <= e1_z
                && e3_mod == e3_z;
            p1_box_total += 1;
            if ok {
                p1_box_passed += 1;
            }
            if e3_z >= c.p {
                p1_box_wraps += 1;
            }
        }
    }

    // Exact S_4 permutation invariance across 1,000 tuples x 24 perms = 24,000 evaluations
    let mut p1_perm_total = 0u64;
    let mut p1_perm_passed = 0u64;
    for t in 0..1000usize {
        let c = &curves32[t % curves32.len()];
        let xs = [
            rng_p1_perm.gen_range(c.p),
            rng_p1_perm.gen_range(c.p),
            rng_p1_perm.gen_range(c.p),
            rng_p1_perm.gen_range(c.p),
        ];
        let (e1_0, e2_0, e3_0) = elem_sym3(xs[0], xs[1], xs[2], c.p, &mut dummy_fmul);
        let ref_val = s4_sym_eval(c, e1_0, e2_0, e3_0, xs[3], &mut dummy_fmul);
        for perm in &PERMS4 {
            let a = xs[perm[0]];
            let b = xs[perm[1]];
            let d = xs[perm[2]];
            let f = xs[perm[3]];
            let (e1, e2, e3) = elem_sym3(a, b, d, c.p, &mut dummy_fmul);
            let v = s4_sym_eval(c, e1, e2, e3, f, &mut dummy_fmul);
            p1_perm_total += 1;
            if v == ref_val {
                p1_perm_passed += 1;
            }
        }
    }

    // Random cubic Chebotarev calibration: 120,000 random monic cubics across primes
    let mut cheb_total = 0u64;
    let mut cheb_111 = 0u64;
    let mut cheb_21 = 0u64;
    let mut cheb_3 = 0u64;
    let mut cheb_rep = 0u64;
    for idx in 0..120_000usize {
        let c = &curves32[idx % curves32.len()];
        let c0 = rng_p1_cheb.gen_range(c.p);
        let c1 = rng_p1_cheb.gen_range(c.p);
        let c2 = rng_p1_cheb.gen_range(c.p);
        let (sp, _) = classify_monic_cubic(c0, c1, c2, c.p, &mut rng_p1_cheb, &mut dummy_fmul);
        cheb_total += 1;
        match sp {
            CubicSplit::ThreeLinear => cheb_111 += 1,
            CubicSplit::LinearQuadratic => cheb_21 += 1,
            CubicSplit::Irreducible => cheb_3 += 1,
            CubicSplit::Repeated => cheb_rep += 1,
        }
    }
    let cheb_nonrep = cheb_total - cheb_rep;
    let cheb_z_111 = binomial_z(cheb_111, cheb_nonrep, 1.0 / 6.0);
    let cheb_z_21 = binomial_z(cheb_21, cheb_nonrep, 0.5);
    let cheb_z_3 = binomial_z(cheb_3, cheb_nonrep, 1.0 / 3.0);
    let cheb_max_abs_z = cheb_z_111.abs().max(cheb_z_21.abs()).max(cheb_z_3.abs());

    // =========================================================================
    // PANEL 2A: Vieta Box Wrap-Around Phase Transition (32 curves x 7 alphas)
    // =========================================================================
    let wrap_alphas: [f64; 7] = [0.20, 0.25, 0.30, 0.33, 0.36, 0.40, 0.45];
    struct WrapSummary {
        alpha: f64,
        total_triples: u64,
        wrap_e3_rate: f64,
        box_contain_modp_rate: f64,
        e3_mean_norm: f64,
        e3_chi2_16: f64,
        e3_chi2_z: f64,
    }
    let mut wrap_rows = Vec::new();
    for &alpha in &wrap_alphas {
        let mut total = 0u64;
        let mut wrapped = 0u64;
        let mut contained = 0u64;
        let mut sum_norm = 0.0f64;
        let mut bins = [0u64; 16];
        for c in &curves32 {
            let b = ((c.p as f64).powf(alpha).floor() as u64).max(4).min(c.p - 1);
            let b2 = u128::from(b) * u128::from(b);
            let b3 = b2 * u128::from(b);
            for _ in 0..1000 {
                let x1 = rng_p2_wrap.gen_range(b - 2);
                let x2 = x1 + 1 + rng_p2_wrap.gen_range(b - 1 - (x1 + 1));
                let x3 = x2 + 1 + rng_p2_wrap.gen_range(b - (x2 + 1));
                let e1_z = u128::from(x1) + u128::from(x2) + u128::from(x3);
                let e2_z = u128::from(x1) * u128::from(x2)
                    + u128::from(x1) * u128::from(x3)
                    + u128::from(x2) * u128::from(x3);
                let e3_z = u128::from(x1) * u128::from(x2) * u128::from(x3);
                let p128 = u128::from(c.p);
                let e1_m = e1_z % p128;
                let e2_m = e2_z % p128;
                let e3_m = e3_z % p128;
                total += 1;
                if e3_z >= p128 {
                    wrapped += 1;
                }
                if e1_m < 3 * u128::from(b) && e2_m < 3 * b2 && e3_m < b3 {
                    contained += 1;
                }
                let norm = e3_m as f64 / c.p as f64;
                sum_norm += norm;
                let bi = ((norm * 16.0) as usize).min(15);
                bins[bi] += 1;
            }
        }
        let (chi2, z) = chi2_uniform_bins(&bins);
        wrap_rows.push(WrapSummary {
            alpha,
            total_triples: total,
            wrap_e3_rate: wrapped as f64 / total as f64,
            box_contain_modp_rate: contained as f64 / total as f64,
            e3_mean_norm: sum_norm / total as f64,
            e3_chi2_16: chi2,
            e3_chi2_z: z,
        });
    }

    // =========================================================================
    // PANEL 2B: Direct S_4^{sym}(e1, e2, e3, x_Q) = 0 Vieta-Space Solver Test
    // =========================================================================
    struct VietaRegimeStats {
        queries: u64,
        total_e3_roots: u64,
        e3_bins: [u64; 16],
        e3_sum_norm: f64,
        split_111: u64,
        split_21: u64,
        split_3: u64,
        split_rep: u64,
        lift_on_curve: u64,
        lift_on_twist: u64,
        lift_two_torsion: u64,
        hit_25pct: u64,
        exp_hit_25pct: f64,
        hit_15pct: u64,
        exp_hit_15pct: f64,
        hit_small_p33: u64,
        exp_hit_small_p33: f64,
        exp_split_111: f64,
    }

    let run_vieta_regime = |small_box: bool, rng: &mut SplitMix64| -> VietaRegimeStats {
        let mut st = VietaRegimeStats {
            queries: 0,
            total_e3_roots: 0,
            e3_bins: [0u64; 16],
            e3_sum_norm: 0.0,
            split_111: 0,
            split_21: 0,
            split_3: 0,
            split_rep: 0,
            lift_on_curve: 0,
            lift_on_twist: 0,
            lift_two_torsion: 0,
            hit_25pct: 0,
            exp_hit_25pct: 0.0,
            hit_15pct: 0,
            exp_hit_15pct: 0.0,
            hit_small_p33: 0,
            exp_hit_small_p33: 0.0,
            exp_split_111: 0.0,
        };
        let mut fm = 0u64;
        for c in &curves32 {
            // Fixed cold target Q on E(F_p)
            let k_q = 2 + rng.gen_range(c.order - 3);
            let Point::Affine(xq, _) = c.mul_scalar(k_q, c.gen, &mut fm) else {
                continue;
            };
            let b_box = ((c.p as f64).powf(0.25).floor() as u64).max(3);
            let e1_lim = (3 * b_box).min(c.p);
            let e2_lim = (3 * b_box * b_box).min(c.p);
            let b25 = (c.p / 4).max(1);
            let b15 = ((c.p as f64 * 0.15).floor() as u64).max(1);
            let b33 = ((c.p as f64).cbrt().floor() as u64).max(1);

            // Exact Hasse-corrected splitting probability (N/p)^2 / 6 and exact interval hit probabilities
            let np_ratio = c.order as f64 / c.p as f64;
            let p_split_curve = (np_ratio * np_ratio) / 6.0;
            let p_hit25_curve = (b25 as f64 / c.p as f64).powi(3) / 6.0;
            let p_hit15_curve = (b15 as f64 / c.p as f64).powi(3) / 6.0;
            let p_hit33_curve = (b33 as f64 / c.p as f64).powi(3) / 6.0;

            for _ in 0..2000 {
                let (e1, e2) = if small_box {
                    (rng.gen_range(e1_lim), rng.gen_range(e2_lim))
                } else {
                    (rng.gen_range(c.p), rng.gen_range(c.p))
                };
                st.queries += 1;
                let qcoeffs = s4_sym_quartic_in_e3(c, e1, e2, xq, &mut fm);
                let qpoly = Poly::new(qcoeffs.to_vec(), c.p);
                let roots_e3 = poly_distinct_roots(&qpoly, c.p, rng, &mut fm);
                for e3 in roots_e3 {
                    st.total_e3_roots += 1;
                    let norm = e3 as f64 / c.p as f64;
                    st.e3_sum_norm += norm;
                    st.e3_bins[((norm * 16.0) as usize).min(15)] += 1;
                    st.exp_split_111 += p_split_curve;
                    st.exp_hit_25pct += p_hit25_curve;
                    st.exp_hit_15pct += p_hit15_curve;
                    st.exp_hit_small_p33 += p_hit33_curve;

                    let (sp, r_cub) = classify_monic_cubic(
                        fp_neg(e3, c.p),
                        e2,
                        fp_neg(e1, c.p),
                        c.p,
                        rng,
                        &mut fm,
                    );
                    match sp {
                        CubicSplit::ThreeLinear => {
                            st.split_111 += 1;
                            let legs: Vec<i8> = r_cub
                                .iter()
                                .map(|&r| fp_legendre(c.rhs(r, &mut fm), c.p))
                                .collect();
                            if legs.iter().all(|&l| l == 1) {
                                st.lift_on_curve += 1;
                            } else if legs.iter().all(|&l| l == -1) {
                                st.lift_on_twist += 1;
                            } else {
                                st.lift_two_torsion += 1;
                            }
                            if r_cub.iter().all(|&r| r < b25) {
                                st.hit_25pct += 1;
                            }
                            if r_cub.iter().all(|&r| r < b15) {
                                st.hit_15pct += 1;
                            }
                            if r_cub.iter().all(|&r| r < b33) {
                                st.hit_small_p33 += 1;
                            }
                        }
                        CubicSplit::LinearQuadratic => st.split_21 += 1,
                        CubicSplit::Irreducible => st.split_3 += 1,
                        CubicSplit::Repeated => st.split_rep += 1,
                    }
                }
            }
        }
        st
    };

    let p2_unif = run_vieta_regime(false, &mut rng_p2_unif);
    let p2_sbox = run_vieta_regime(true, &mut rng_p2_sbox);

    let (unif_chi2, unif_e3_z) = chi2_uniform_bins(&p2_unif.e3_bins);
    let (sbox_chi2, sbox_e3_z) = chi2_uniform_bins(&p2_sbox.e3_bins);

    let unif_split_z = binomial_z(
        p2_unif.split_111,
        p2_unif.total_e3_roots,
        p2_unif.exp_split_111 / p2_unif.total_e3_roots as f64,
    );
    let sbox_split_z = binomial_z(
        p2_sbox.split_111,
        p2_sbox.total_e3_roots,
        p2_sbox.exp_split_111 / p2_sbox.total_e3_roots as f64,
    );
    let unif_hit25_z = binomial_z(
        p2_unif.hit_25pct,
        p2_unif.total_e3_roots,
        p2_unif.exp_hit_25pct / p2_unif.total_e3_roots as f64,
    );
    let sbox_hit25_z = binomial_z(
        p2_sbox.hit_25pct,
        p2_sbox.total_e3_roots,
        p2_sbox.exp_hit_25pct / p2_sbox.total_e3_roots as f64,
    );
    let unif_hit15_z = binomial_z(
        p2_unif.hit_15pct,
        p2_unif.total_e3_roots,
        p2_unif.exp_hit_15pct / p2_unif.total_e3_roots as f64,
    );
    let sbox_hit15_z = binomial_z(
        p2_sbox.hit_15pct,
        p2_sbox.total_e3_roots,
        p2_sbox.exp_hit_15pct / p2_sbox.total_e3_roots as f64,
    );

    // =========================================================================
    // PANEL 3: Live End-to-End ECDLP Solvers (24 Cold Prime-Order Curves, 12..18b)
    // =========================================================================
    let panel3_bits: [u32; 24] = [
        12, 12, 12, 12, 12, 12,
        14, 14, 14, 14, 14, 14,
        16, 16, 16, 16, 16, 16,
        18, 18, 18, 18, 18, 18,
    ];
    struct E2eRow {
        bits: u32,
        p: u64,
        order: u64,
        rho_steps: u64,
        rho_fmul: u64,
        rho_verified: bool,
        vieta_fb_u: usize,
        vieta_fb_s: usize,
        vieta_rels: usize,
        vieta_pruned: usize,
        vieta_trials: u64,
        vieta_trials_per_rel: f64,
        vieta_exp_trials_per_rel: f64,
        vieta_fmul: u64,
        vieta_verified: bool,
        vieta_vs_rho_fmul: f64,
        free_oracle_amgm_lb: f64,
        free_oracle_best_b: u64,
        free_oracle_vs_std_rho: f64,
        free_oracle_vs_live_rho_steps: f64,
        s3_fb_u: usize,
        s3_trials: u64,
        s3_fmul: u64,
        s3_verified: bool,
    }

    let mut e2e_rows = Vec::with_capacity(24);
    let mut xs_logn = Vec::with_capacity(24);
    let mut ys_rho_steps = Vec::with_capacity(24);
    let mut ys_rho_fmul = Vec::with_capacity(24);
    let mut ys_vieta_fmul = Vec::with_capacity(24);
    let mut ys_vieta_trials = Vec::with_capacity(24);
    let mut ys_s3_fmul = Vec::with_capacity(24);

    let mut p3_vieta_wins = 0usize;
    let mut p3_all_verified = 0usize;
    let mut p3_s4_rel_checks = 0u64;
    let mut p3_cubic_rel_checks = 0u64;
    let mut p3_s3_rel_checks = 0u64;

    for &b in &panel3_bits {
        let c = generate_prime_order_curve(b, &mut rng_p3_curves);
        let k_secret = 2 + rng_p3_targets.gen_range(c.order - 3);
        let mut fm = 0u64;
        let q = c.mul_scalar(k_secret, c.gen, &mut fm);

        let rho = solve_rho_neg_w16(&c, q, &mut rng_p3_rho);
        let vieta = solve_vieta_s4_sym_ic(&c, q, 10, &mut rng_p3_vieta);
        let s3m2 = solve_s3_m2_ic(&c, q, 10, &mut rng_p3_s3);
        let (amgm_lb, best_b, _best_int) = idealized_free_s4_oracle_lb(c.order);

        assert!(rho.verified && rho.recovered_k == k_secret);
        assert!(vieta.verified && vieta.recovered_k == k_secret);
        assert!(s3m2.verified && s3m2.recovered_k == k_secret);
        assert_eq!(vieta.harvest_fmul + vieta.vieta_verify_fmul + vieta.linalg_ops, vieta.total_fmul);
        assert!(rho.retries < 64 && s3m2.fb_signed == 2 * s3m2.fb_unsigned && s3m2.relations_collected >= s3m2.fb_unsigned);

        p3_all_verified += 1;
        p3_s4_rel_checks += vieta.s4_checks_passed;
        p3_cubic_rel_checks += vieta.vieta_cubic_checks_passed;
        p3_s3_rel_checks += s3m2.s3_checks_passed;
        if vieta.total_fmul < rho.fmul {
            p3_vieta_wins += 1;
        }

        let std_rho_steps = (std::f64::consts::PI * c.order as f64 / 2.0).sqrt();
        let row = E2eRow {
            bits: b,
            p: c.p,
            order: c.order,
            rho_steps: rho.steps,
            rho_fmul: rho.fmul,
            rho_verified: rho.verified,
            vieta_fb_u: vieta.fb_unsigned,
            vieta_fb_s: vieta.fb_signed,
            vieta_rels: vieta.relations_collected,
            vieta_pruned: vieta.pruned_relations,
            vieta_trials: vieta.target_trials,
            vieta_trials_per_rel: vieta.trials_per_rel,
            vieta_exp_trials_per_rel: vieta.expected_trials_per_rel,
            vieta_fmul: vieta.total_fmul,
            vieta_verified: vieta.verified,
            vieta_vs_rho_fmul: vieta.total_fmul as f64 / rho.fmul as f64,
            free_oracle_amgm_lb: amgm_lb,
            free_oracle_best_b: best_b,
            free_oracle_vs_std_rho: amgm_lb / std_rho_steps,
            free_oracle_vs_live_rho_steps: amgm_lb / rho.steps as f64,
            s3_fb_u: s3m2.fb_unsigned,
            s3_trials: s3m2.target_trials,
            s3_fmul: s3m2.total_fmul,
            s3_verified: s3m2.verified,
        };
        xs_logn.push((c.order as f64).log2());
        ys_rho_steps.push((rho.steps as f64).log2());
        ys_rho_fmul.push((rho.fmul as f64).log2());
        ys_vieta_fmul.push((vieta.total_fmul as f64).log2());
        ys_vieta_trials.push((vieta.target_trials as f64).log2());
        ys_s3_fmul.push((s3m2.total_fmul as f64).log2());
        e2e_rows.push(row);
    }

    let (rho_steps_slope, _) = ols_slope(&xs_logn, &ys_rho_steps);
    let (rho_fmul_slope, _) = ols_slope(&xs_logn, &ys_rho_fmul);
    let (vieta_fmul_slope, _) = ols_slope(&xs_logn, &ys_vieta_fmul);
    let (vieta_trials_slope, _) = ols_slope(&xs_logn, &ys_vieta_trials);
    let (s3_m2_fmul_slope, _) = ols_slope(&xs_logn, &ys_s3_fmul);

    let geomean_vieta_vs_rho = (e2e_rows
        .iter()
        .map(|r| r.vieta_vs_rho_fmul.ln())
        .sum::<f64>()
        / e2e_rows.len() as f64)
        .exp();
    let min_vieta_vs_rho = e2e_rows
        .iter()
        .map(|r| r.vieta_vs_rho_fmul)
        .fold(f64::INFINITY, f64::min);
    let max_vieta_vs_rho = e2e_rows
        .iter()
        .map(|r| r.vieta_vs_rho_fmul)
        .fold(0.0f64, f64::max);
    let mean_18b_vieta_vs_rho = e2e_rows
        .iter()
        .filter(|r| r.bits == 18)
        .map(|r| r.vieta_vs_rho_fmul)
        .sum::<f64>()
        / 6.0;
    let min_free_oracle_vs_std_rho = e2e_rows
        .iter()
        .map(|r| r.free_oracle_vs_std_rho)
        .fold(f64::INFINITY, f64::min);
    let geomean_free_oracle_vs_live_rho = (e2e_rows
        .iter()
        .map(|r| r.free_oracle_vs_live_rho_steps.ln())
        .sum::<f64>()
        / e2e_rows.len() as f64)
        .exp();
    let mean_trials_ratio = e2e_rows
        .iter()
        .map(|r| r.vieta_trials_per_rel / r.vieta_exp_trials_per_rel)
        .sum::<f64>()
        / e2e_rows.len() as f64;

    let elapsed_s = t0.elapsed().as_secs_f64();

    let falsifier_triggered = sbox_e3_z.abs() >= 3.0
        || sbox_split_z.abs() >= 3.0
        || sbox_hit25_z >= 3.0
        || unif_hit25_z >= 3.0
        || p3_vieta_wins >= 3;

    // Emit structured JSON (zero-dep manual formatting)
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-SYMMETRIC-VIETA-S4-CHEBOTAREV-BOX-WRAP-20261225\",\n");
    json.push_str(&format!("  \"elapsed_s\": {elapsed_s:.6},\n"));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    json.push_str("  \"symbolic_compression\": {\n");
    json.push_str("    \"s4_raw_total_degree\": 12,\n");
    json.push_str("    \"s4_raw_monomials\": 540,\n");
    json.push_str("    \"s4_elem_sym_total_degree\": 4,\n");
    json.push_str("    \"s4_elem_sym_monomials\": 51,\n");
    json.push_str("    \"s4_sym_degree_in_e3\": 4,\n");
    json.push_str("    \"s4_sym_monic_in_e3\": true\n");
    json.push_str("  },\n");

    json.push_str(&format!("  \"panel1_curves_total\": {},\n", curves32.len()));
    json.push_str(&format!("  \"panel1_s4_identity_total\": {p1_id_total},\n"));
    json.push_str(&format!("  \"panel1_s4_identity_passed\": {p1_id_passed},\n"));
    json.push_str(&format!("  \"panel1_s4_perm_total\": {p1_perm_total},\n"));
    json.push_str(&format!("  \"panel1_s4_perm_passed\": {p1_perm_passed},\n"));
    json.push_str(&format!("  \"panel1_ec_vanish_total\": {p1_ec_vanish_total},\n"));
    json.push_str(&format!("  \"panel1_ec_vanish_passed\": {p1_ec_vanish_passed},\n"));
    json.push_str(&format!("  \"panel1_archimedean_box_total\": {p1_box_total},\n"));
    json.push_str(&format!("  \"panel1_archimedean_box_passed\": {p1_box_passed},\n"));
    json.push_str(&format!("  \"panel1_archimedean_box_wraps\": {p1_box_wraps},\n"));
    json.push_str(&format!("  \"panel1_cheb_total\": {cheb_total},\n"));
    json.push_str(&format!("  \"panel1_cheb_nonrep\": {cheb_nonrep},\n"));
    json.push_str(&format!("  \"panel1_cheb_111_rate\": {:.6},\n", cheb_111 as f64 / cheb_nonrep as f64));
    json.push_str(&format!("  \"panel1_cheb_21_rate\": {:.6},\n", cheb_21 as f64 / cheb_nonrep as f64));
    json.push_str(&format!("  \"panel1_cheb_3_rate\": {:.6},\n", cheb_3 as f64 / cheb_nonrep as f64));
    json.push_str(&format!("  \"panel1_cheb_z_111\": {cheb_z_111:.4},\n"));
    json.push_str(&format!("  \"panel1_cheb_z_21\": {cheb_z_21:.4},\n"));
    json.push_str(&format!("  \"panel1_cheb_z_3\": {cheb_z_3:.4},\n"));
    json.push_str(&format!("  \"panel1_cheb_max_abs_z\": {cheb_max_abs_z:.4},\n"));

    json.push_str("  \"panel2a_wrap_sweep\": [\n");
    for (idx, w) in wrap_rows.iter().enumerate() {
        let comma = if idx + 1 < wrap_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"alpha\": {:.2}, \"triples\": {}, \"wrap_e3_rate\": {:.6}, \"box_contain_modp_rate\": {:.6}, \"e3_mean_norm\": {:.6}, \"e3_chi2_16\": {:.4}, \"e3_chi2_z\": {:.4}}}{comma}\n",
            w.alpha, w.total_triples, w.wrap_e3_rate, w.box_contain_modp_rate, w.e3_mean_norm, w.e3_chi2_16, w.e3_chi2_z
        ));
    }
    json.push_str("  ],\n");

    let write_regime = |buf: &mut String, name: &str, st: &VietaRegimeStats, chi2: f64, e3z: f64, spz: f64, h25z: f64, h15z: f64| {
        buf.push_str(&format!("  \"{name}\": {{\n"));
        buf.push_str(&format!("    \"queries\": {},\n", st.queries));
        buf.push_str(&format!("    \"total_e3_roots\": {},\n", st.total_e3_roots));
        buf.push_str(&format!("    \"avg_roots_per_query\": {:.6},\n", st.total_e3_roots as f64 / st.queries as f64));
        buf.push_str(&format!("    \"e3_mean_norm\": {:.6},\n", st.e3_sum_norm / st.total_e3_roots as f64));
        buf.push_str(&format!("    \"e3_chi2_16\": {chi2:.4},\n"));
        buf.push_str(&format!("    \"e3_chi2_z\": {e3z:.4},\n"));
        buf.push_str(&format!("    \"split_111\": {},\n", st.split_111));
        buf.push_str(&format!("    \"split_111_rate\": {:.6},\n", st.split_111 as f64 / st.total_e3_roots as f64));
        buf.push_str(&format!("    \"split_111_expected_rate\": {:.6},\n", st.exp_split_111 / st.total_e3_roots as f64));
        buf.push_str(&format!("    \"split_111_z\": {spz:.4},\n"));
        buf.push_str(&format!("    \"split_21_rate\": {:.6},\n", st.split_21 as f64 / st.total_e3_roots as f64));
        buf.push_str(&format!("    \"split_3_rate\": {:.6},\n", st.split_3 as f64 / st.total_e3_roots as f64));
        buf.push_str(&format!("    \"split_rep\": {},\n", st.split_rep));
        buf.push_str(&format!("    \"lift_on_curve\": {},\n", st.lift_on_curve));
        buf.push_str(&format!("    \"lift_on_twist\": {},\n", st.lift_on_twist));
        buf.push_str(&format!("    \"lift_two_torsion\": {},\n", st.lift_two_torsion));
        buf.push_str(&format!("    \"hit_25pct\": {},\n", st.hit_25pct));
        buf.push_str(&format!("    \"exp_hit_25pct\": {:.4},\n", st.exp_hit_25pct));
        buf.push_str(&format!("    \"hit_25pct_z\": {h25z:.4},\n", ));
        buf.push_str(&format!("    \"hit_15pct\": {},\n", st.hit_15pct));
        buf.push_str(&format!("    \"exp_hit_15pct\": {:.4},\n", st.exp_hit_15pct));
        buf.push_str(&format!("    \"hit_15pct_z\": {h15z:.4},\n", ));
        buf.push_str(&format!("    \"hit_small_p33\": {},\n", st.hit_small_p33));
        buf.push_str(&format!("    \"exp_hit_small_p33\": {:.4}\n", st.exp_hit_small_p33));
        buf.push_str("  },\n");
    };
    write_regime(&mut json, "panel2b_uniform", &p2_unif, unif_chi2, unif_e3_z, unif_split_z, unif_hit25_z, unif_hit15_z);
    write_regime(&mut json, "panel2b_smallbox", &p2_sbox, sbox_chi2, sbox_e3_z, sbox_split_z, sbox_hit25_z, sbox_hit15_z);

    json.push_str(&format!("  \"panel3_curves_total\": {},\n", e2e_rows.len()));
    json.push_str(&format!("  \"panel3_all_verified\": {p3_all_verified},\n"));
    json.push_str(&format!("  \"panel3_vieta_fmul_wins\": {p3_vieta_wins},\n"));
    json.push_str(&format!("  \"panel3_s4_rel_checks\": {p3_s4_rel_checks},\n"));
    json.push_str(&format!("  \"panel3_cubic_rel_checks\": {p3_cubic_rel_checks},\n"));
    json.push_str(&format!("  \"panel3_s3_rel_checks\": {p3_s3_rel_checks},\n"));
    json.push_str(&format!("  \"panel3_rho_steps_ols_slope\": {rho_steps_slope:.6},\n"));
    json.push_str(&format!("  \"panel3_rho_fmul_ols_slope\": {rho_fmul_slope:.6},\n"));
    json.push_str(&format!("  \"panel3_vieta_fmul_ols_slope\": {vieta_fmul_slope:.6},\n"));
    json.push_str(&format!("  \"panel3_vieta_trials_ols_slope\": {vieta_trials_slope:.6},\n"));
    json.push_str(&format!("  \"panel3_s3_m2_fmul_ols_slope\": {s3_m2_fmul_slope:.6},\n"));
    json.push_str(&format!("  \"panel3_geomean_vieta_vs_rho_fmul\": {geomean_vieta_vs_rho:.4},\n"));
    json.push_str(&format!("  \"panel3_min_vieta_vs_rho_fmul\": {min_vieta_vs_rho:.4},\n"));
    json.push_str(&format!("  \"panel3_max_vieta_vs_rho_fmul\": {max_vieta_vs_rho:.4},\n"));
    json.push_str(&format!("  \"panel3_mean_18b_vieta_vs_rho_fmul\": {mean_18b_vieta_vs_rho:.4},\n"));
    json.push_str(&format!("  \"panel3_min_free_oracle_vs_std_rho\": {min_free_oracle_vs_std_rho:.4},\n"));
    json.push_str(&format!("  \"panel3_geomean_free_oracle_vs_live_rho_steps\": {geomean_free_oracle_vs_live_rho:.4},\n"));
    json.push_str(&format!("  \"panel3_mean_vieta_trials_ratio_vs_6n_over_b3\": {mean_trials_ratio:.4},\n"));

    json.push_str("  \"panel3_curves\": [\n");
    for (idx, r) in e2e_rows.iter().enumerate() {
        let comma = if idx + 1 < e2e_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"rho_steps\": {}, \"rho_fmul\": {}, \"rho_verified\": {}, \"vieta_fb_u\": {}, \"vieta_fb_s\": {}, \"vieta_rels\": {}, \"vieta_pruned\": {}, \"vieta_trials\": {}, \"vieta_trials_per_rel\": {:.4}, \"vieta_exp_trials_per_rel\": {:.4}, \"vieta_fmul\": {}, \"vieta_verified\": {}, \"vieta_vs_rho_fmul\": {:.4}, \"free_oracle_amgm_lb\": {:.4}, \"free_oracle_best_b\": {}, \"free_oracle_vs_std_rho\": {:.4}, \"free_oracle_vs_live_rho_steps\": {:.4}, \"s3_fb_u\": {}, \"s3_trials\": {}, \"s3_fmul\": {}, \"s3_verified\": {}}}{comma}\n",
            r.bits, r.p, r.order, r.rho_steps, r.rho_fmul, r.rho_verified,
            r.vieta_fb_u, r.vieta_fb_s, r.vieta_rels, r.vieta_pruned, r.vieta_trials,
            r.vieta_trials_per_rel, r.vieta_exp_trials_per_rel, r.vieta_fmul, r.vieta_verified,
            r.vieta_vs_rho_fmul, r.free_oracle_amgm_lb, r.free_oracle_best_b,
            r.free_oracle_vs_std_rho, r.free_oracle_vs_live_rho_steps,
            r.s3_fb_u, r.s3_trials, r.s3_fmul, r.s3_verified
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, &json).unwrap_or_else(|e| panic!("failed to write {out_path}: {e}"));

    println!(
        "DONE PRIME-SYMMETRIC-VIETA-S4 elapsed={elapsed_s:.3}s P1_id={p1_id_passed}/{p1_id_total} P1_perm={p1_perm_passed}/{p1_perm_total} P1_ec={p1_ec_vanish_passed}/{p1_ec_vanish_total} P1_box={p1_box_passed}/{p1_box_total} P1_cheb_maxZ={cheb_max_abs_z:.3}"
    );
    println!(
        "P2B_unif: roots={} e3Z={unif_e3_z:.3} split111={:.4} (Z={unif_split_z:.3}) hit25Z={unif_hit25_z:.3} liftE={}/{}",
        p2_unif.total_e3_roots,
        p2_unif.split_111 as f64 / p2_unif.total_e3_roots as f64,
        p2_unif.lift_on_curve,
        p2_unif.split_111
    );
    println!(
        "P2B_sbox: roots={} e3Z={sbox_e3_z:.3} split111={:.4} (Z={sbox_split_z:.3}) hit25Z={sbox_hit25_z:.3} liftE={}/{}",
        p2_sbox.total_e3_roots,
        p2_sbox.split_111 as f64 / p2_sbox.total_e3_roots as f64,
        p2_sbox.lift_on_curve,
        p2_sbox.split_111
    );
    println!(
        "P3_E2E: verified={p3_all_verified}/24 vieta_wins={p3_vieta_wins}/24 rho_slope={rho_steps_slope:.4} vieta_fmul_slope={vieta_fmul_slope:.4} s3_m2_slope={s3_m2_fmul_slope:.4} vieta_vs_rho_fmul=[{min_vieta_vs_rho:.1}x..{max_vieta_vs_rho:.1}x, gm={geomean_vieta_vs_rho:.1}x, 18b={mean_18b_vieta_vs_rho:.1}x] free_oracle_vs_std_rho>={min_free_oracle_vs_std_rho:.2}x falsifier={falsifier_triggered}"
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use fp::{fp_add, fp_inv, fp_mul, fp_sqrt, fp_sub};
    use semaev::s3_sym;

    #[test]
    fn test_s3_and_s4_exact_identities() {
        let mut rng = SplitMix64::new(12345);
        let c = generate_prime_order_curve(12, &mut rng);
        let mut fm = 0u64;
        for _ in 0..200 {
            let x1 = rng.gen_range(c.p);
            let x2 = rng.gen_range(c.p);
            let x3 = rng.gen_range(c.p);
            let x4 = rng.gen_range(c.p);
            let (e1, e2, e3) = elem_sym3(x1, x2, x3, c.p, &mut fm);
            let r_sym = s4_sym_eval(&c, e1, e2, e3, x4, &mut fm);
            let r_res = s4_sylvester_resultant(&c, x1, x2, x3, x4, &mut fm);
            assert_eq!(r_sym, r_res);
            let q = s4_sym_quartic_in_e3(&c, e1, e2, x4, &mut fm);
            assert_eq!(q[4], 1);
            let r_q = Poly::new(q.to_vec(), c.p).eval(e3, c.p, &mut fm);
            assert_eq!(r_sym, r_q);
        }
    }

    #[test]
    fn test_s4_full_24_permutation_invariance() {
        let mut rng = SplitMix64::new(23456);
        let c = generate_prime_order_curve(13, &mut rng);
        let mut fm = 0u64;
        let xs = [11, 29, 47, 83];
        let (e1, e2, e3) = elem_sym3(xs[0], xs[1], xs[2], c.p, &mut fm);
        let base = s4_sym_eval(&c, e1, e2, e3, xs[3], &mut fm);
        for perm in &PERMS4 {
            let (pe1, pe2, pe3) = elem_sym3(xs[perm[0]], xs[perm[1]], xs[perm[2]], c.p, &mut fm);
            assert_eq!(s4_sym_eval(&c, pe1, pe2, pe3, xs[perm[3]], &mut fm), base);
        }
    }

    #[test]
    fn test_s3_and_s4_vanish_on_ec_group_law() {
        let mut rng = SplitMix64::new(34567);
        let c = generate_prime_order_curve(12, &mut rng);
        let mut fm = 0u64;
        for _ in 0..50 {
            let p1 = c.mul_scalar(1 + rng.gen_range(c.order - 1), c.gen, &mut fm);
            let p2 = c.mul_scalar(1 + rng.gen_range(c.order - 1), c.gen, &mut fm);
            let p3 = c.mul_scalar(1 + rng.gen_range(c.order - 1), c.gen, &mut fm);
            let sum2 = c.add(p1, p2, &mut fm);
            let sum3 = c.add(sum2, p3, &mut fm);
            if let (Point::Affine(x1, _), Point::Affine(x2, _), Point::Affine(xs2, _)) =
                (p1, p2, sum2)
            {
                let (e1, e2, e3) = elem_sym3(x1, x2, xs2, c.p, &mut fm);
                assert_eq!(s3_sym(&c, e1, e2, e3, &mut fm), 0);
            }
            if let (
                Point::Affine(x1, _),
                Point::Affine(x2, _),
                Point::Affine(x3, _),
                Point::Affine(xs3, _),
            ) = (p1, p2, p3, sum3)
            {
                let (e1, e2, e3) = elem_sym3(x1, x2, x3, c.p, &mut fm);
                assert_eq!(s4_sym_eval(&c, e1, e2, e3, xs3, &mut fm), 0);
            }
        }
    }

    #[test]
    fn test_fp_arithmetic_and_poly_roots() {
        let p = 1009u64;
        let mut fm = 0u64;
        let mut rng = SplitMix64::new(45678);
        for x in 1..50 {
            let inv = fp_inv(x, p).unwrap();
            assert_eq!(fp_mul(x, inv, p), 1);
            let sq = fp_mul(x, x, p);
            let r = fp_sqrt(sq, p, &mut fm).unwrap();
            assert_eq!(fp_mul(r, r, p), sq);
        }
        // Build (t - 7)(t - 19)(t - 103) mod 1009
        let (e1, e2, e3) = elem_sym3(7, 19, 103, p, &mut fm);
        let (sp, roots) =
            classify_monic_cubic(fp_neg(e3, p), e2, fp_neg(e1, p), p, &mut rng, &mut fm);
        assert_eq!(sp, CubicSplit::ThreeLinear);
        assert_eq!(roots, vec![7, 19, 103]);
        // Build quartic (t - 2)(t - 5)(t - 11)(t - 17)
        let f1 = Poly::new(vec![fp_sub(0, 2, p), 1], p);
        let f2 = Poly::new(vec![fp_sub(0, 5, p), 1], p);
        let f3 = Poly::new(vec![fp_sub(0, 11, p), 1], p);
        let f4 = Poly::new(vec![fp_sub(0, 17, p), 1], p);
        let prod = f1
            .mul(&f2, p, &mut fm)
            .mul(&f3, p, &mut fm)
            .mul(&f4, p, &mut fm);
        assert_eq!(poly_distinct_roots(&prod, p, &mut rng, &mut fm), vec![2, 5, 11, 17]);
        assert_eq!(fp_add(1000, 20, p), 11);
    }

    #[test]
    fn test_e2e_solvers_all_match_secret() {
        let mut rng = SplitMix64::new(56789);
        let c = generate_prime_order_curve(12, &mut rng);
        let k = 137 % (c.order - 2) + 2;
        let mut fm = 0u64;
        let q = c.mul_scalar(k, c.gen, &mut fm);
        assert!(c.is_on_curve_check(q));
        let r_rho = solve_rho_neg_w16(&c, q, &mut rng);
        assert!(r_rho.verified && r_rho.recovered_k == k);
        let r_vieta = solve_vieta_s4_sym_ic(&c, q, 10, &mut rng);
        assert!(r_vieta.verified && r_vieta.recovered_k == k);
        let r_s3 = solve_s3_m2_ic(&c, q, 10, &mut rng);
        assert!(r_s3.verified && r_s3.recovered_k == k);
        let (lb, _, best) = idealized_free_s4_oracle_lb(c.order);
        assert!(best >= lb - 1e-9);
    }

    #[test]
    fn test_big_elem_sym_consistency() {
        let mut rng = SplitMix64::new(67890);
        let c = generate_prime_order_curve(12, &mut rng);
        let mut fm = 0u64;
        let (x1, x2, x3, x4) = (5, 17, 41, 97);
        let (e1, e2, e3) = elem_sym3(x1, x2, x3, c.p, &mut fm);
        let big_e1 = fp_add(e1, x4, c.p);
        let big_e2 = fp_add(e2, fp_mul(e1, x4, c.p), c.p);
        let big_e3 = fp_add(e3, fp_mul(e2, x4, c.p), c.p);
        let big_e4 = fp_mul(e3, x4, c.p);
        assert_eq!(
            semaev::s4_from_big_elem_sym(&c, big_e1, big_e2, big_e3, big_e4, &mut fm),
            s4_sylvester_resultant(&c, x1, x2, x3, x4, &mut fm)
        );
    }
}
