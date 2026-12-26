//! Full Wave 81D experimental runner:
//! - Panel 1A & 1B: Exact Weil Zeta-function extension towers & cofactor blowup
//! - Panel 2: Live native non-subfield E(F_{p^3}) Gaudry-Diem S_4 sub-rho win vs E(F_{p^3}) rho
//! - Panel 3: Cold prime-field base-change subfield factor-base collapse & exponent inversion

use std::fmt::Write as FmtWrite;
use std::time::Instant;

use crate::curve::{
    gen_prime_order_curve_bits, gen_prime_order_curve_for_p, weil_zeta_tower, CurveFp, CurveFp2,
    CurveFp3, CurveFp4, PtFp, PtFp2, PtFp3, PtFp4,
};
use crate::field::{
    gcd_u128, legendre, sqrt_mod, Fp2, Fp2Ctx, Fp3, Fp3Ctx, Fp4, Fp4Ctx, SplitMix64,
};
use crate::gaudry_s4::{solve_gaudry_s4_fp3, MacaulayPlan};
use crate::solvers::{pollard_rho_w16_fp, pollard_rho_w16_fp2, pollard_rho_w16_fp3, solve_s3_ic_fp};

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub stream_p1a_small: u64,
    pub stream_p1b_cold: u64,
    pub stream_p1b_ext_pts: u64,
    pub stream_p2_native_curves: u64,
    pub stream_p2_native_targets: u64,
    pub stream_p2_gaudry_walks: u64,
    pub stream_p2_rho_walks: u64,
    pub stream_p3_abscissa: u64,
    pub stream_p3_e2e_targets: u64,
    pub stream_p3_e2e_walks: u64,
    pub p1a_small_primes: Vec<u64>,
    pub p1b_cold_bits: Vec<u32>,
    pub p2_native_primes: Vec<u64>,
    pub p2_rho_targets_per_curve: usize,
    pub p2_gaudry_extra_rels: usize,
    pub p3_abscissa_samples: usize,
    pub p3_e2e_max_bits: u32,
    pub p3_rho_targets_per_curve: usize,
}

/// Minimal zero-dependency parser for our immutable SEEDS.json manifest.
pub fn parse_seeds_json(text: &str) -> SeedsConfig {
    let get_u64 = |key: &str| -> u64 {
        let pat = format!("\"{key}\"");
        let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
        let rest = &text[idx + pat.len()..];
        let colon = rest.find(':').unwrap();
        let after = rest[colon + 1..].trim_start();
        let end = after
            .find(|c: char| !c.is_ascii_digit())
            .unwrap_or(after.len());
        after[..end].parse::<u64>().unwrap()
    };
    let get_vec_u64 = |key: &str| -> Vec<u64> {
        let pat = format!("\"{key}\"");
        let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
        let rest = &text[idx + pat.len()..];
        let lbr = rest.find('[').unwrap();
        let rbr = rest[lbr..].find(']').unwrap() + lbr;
        rest[lbr + 1..rbr]
            .split(',')
            .filter_map(|s| {
                let t = s.trim();
                if t.is_empty() {
                    None
                } else {
                    Some(t.parse::<u64>().unwrap())
                }
            })
            .collect()
    };

    SeedsConfig {
        stream_p1a_small: get_u64("panel1a_small_curves"),
        stream_p1b_cold: get_u64("panel1b_cold_curves"),
        stream_p1b_ext_pts: get_u64("panel1b_ext_points"),
        stream_p2_native_curves: get_u64("panel2_native_fp3_curves"),
        stream_p2_native_targets: get_u64("panel2_native_targets"),
        stream_p2_gaudry_walks: get_u64("panel2_gaudry_s4_walks"),
        stream_p2_rho_walks: get_u64("panel2_rho_walks"),
        stream_p3_abscissa: get_u64("panel3_abscissa_samples"),
        stream_p3_e2e_targets: get_u64("panel3_e2e_targets"),
        stream_p3_e2e_walks: get_u64("panel3_e2e_walks"),
        p1a_small_primes: get_vec_u64("panel1a_small_primes"),
        p1b_cold_bits: get_vec_u64("panel1b_cold_curve_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p2_native_primes: get_vec_u64("panel2_native_fp3_primes"),
        p2_rho_targets_per_curve: get_u64("rho_targets_per_curve") as usize,
        p2_gaudry_extra_rels: get_u64("gaudry_extra_relations") as usize,
        p3_abscissa_samples: get_u64("abscissa_lift_samples_per_parity") as usize,
        p3_e2e_max_bits: get_u64("e2e_max_bits") as u32,
        p3_rho_targets_per_curve: 4,
    }
}

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub r2: f64,
    pub se: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    assert_eq!(xs.len(), ys.len());
    assert!(xs.len() >= 3);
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        rss += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - rss / syy } else { 1.0 };
    let s2 = rss / (n - 2.0);
    let se = (s2 / sxx).sqrt();
    // 95% CI using t-multiplier approximation (df >= 10 => ~2.228 for df=10, 2.06 for df=24)
    let df = xs.len() - 2;
    let t_crit = match df {
        1..=5 => 2.571,
        6..=9 => 2.306,
        10..=14 => 2.228,
        15..=20 => 2.110,
        _ => 2.064,
    };
    OlsFit {
        slope,
        intercept,
        ci_low: slope - t_crit * se,
        ci_high: slope + t_crit * se,
        r2,
        se,
    }
}

fn fmt_ols_json(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"r2\":{:.6},\"se\":{:.6}}}",
        fit.slope, fit.intercept, fit.ci_low, fit.ci_high, fit.r2, fit.se
    )
}

/// Run all three panels and return complete structured JSON results.
pub fn run_all_panels(cfg: &SeedsConfig) -> (String, SummaryBanner) {
    let t_total = Instant::now();

    // =========================================================================
    // PANEL 1A: Exhaustive Weil Zeta verification on 24 small prime-order curves (p in [11, 251])
    // =========================================================================
    let mut rng_p1a = SplitMix64::new(cfg.stream_p1a_small);
    let mut p1a_rows = Vec::new();
    let mut p1a_fp2_exact = 0usize;
    let mut p1a_fp3_exact = 0usize;
    let mut p1a_div_exact = 0usize;
    let mut p1a_div_total = 0usize;

    for &p in &cfg.p1a_small_primes {
        let curve = gen_prime_order_curve_for_p(p, &mut rng_p1a);
        let tower = weil_zeta_tower(p, curve.trace, 6);
        let ctx2 = Fp2Ctx::new(p);
        let ctx3 = Fp3Ctx::new(p);
        let c2 = CurveFp2::base_change(&curve, ctx2);
        let c3 = CurveFp3::base_change(&curve, ctx3);

        let obs2 = c2.count_points_exhaustive();
        let obs3 = c3.count_points_exhaustive();
        let pred2 = tower[2].1 as u64;
        let pred3 = tower[3].1 as u64;
        let ok2 = obs2 == pred2;
        let ok3 = obs3 == pred3;
        if ok2 {
            p1a_fp2_exact += 1;
        }
        if ok3 {
            p1a_fp3_exact += 1;
        }
        let mut all_div = true;
        for &(_, mn) in tower.iter().skip(1) {
            p1a_div_total += 1;
            if mn % (curve.order as i128) == 0 {
                p1a_div_exact += 1;
            } else {
                all_div = false;
            }
        }
        p1a_rows.push(format!(
            "{{\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"trace\":{},\"pred_fp2\":{},\"obs_fp2\":{},\"pred_fp3\":{},\"obs_fp3\":{},\"exact_fp2\":{},\"exact_fp3\":{},\"all_n1_6_divisible\":{}}}",
            p, curve.a, curve.b, curve.order, curve.trace, pred2, obs2, pred3, obs3, ok2, ok3, all_div
        ));
    }

    // =========================================================================
    // PANEL 1B: 32 Cold 12b..20b Prime-Order Curves — Lucas Towers, Cofactors, Explicit [M_n]P == O
    // =========================================================================
    let mut rng_p1b = SplitMix64::new(cfg.stream_p1b_cold);
    let mut rng_ext = SplitMix64::new(cfg.stream_p1b_ext_pts);
    let mut cold_curves: Vec<CurveFp> = Vec::with_capacity(cfg.p1b_cold_bits.len());
    for &bits in &cfg.p1b_cold_bits {
        cold_curves.push(gen_prime_order_curve_bits(bits, &mut rng_p1b));
    }

    let mut p1b_div_exact = 0usize;
    let mut p1b_div_total = 0usize;
    let mut p1b_gcd_hits = 0usize;
    let mut p1b_gcd_total = 0usize;
    let mut p1b_ext_checks_ok = 0usize;
    let mut p1b_ext_checks_total = 0usize;
    let mut cofactor_ratio_sums = [0.0f64; 7];
    let mut cofactor_ratio_20b_sums = [0.0f64; 7];
    let mut count_20b = 0usize;
    let mut p1b_rows = Vec::new();

    // Store Fp2/Fp3/Fp4 contexts for reuse in Panel 3 Test 1!
    let mut ctx2_list: Vec<Fp2Ctx> = Vec::with_capacity(cold_curves.len());
    let mut ctx3_list: Vec<Fp3Ctx> = Vec::with_capacity(cold_curves.len());
    let mut ctx4_list: Vec<Fp4Ctx> = Vec::with_capacity(cold_curves.len());

    for (idx, curve) in cold_curves.iter().enumerate() {
        let bits = cfg.p1b_cold_bits[idx];
        let tower = weil_zeta_tower(curve.p, curve.trace, 6);
        let log2_p = (curve.p as f64).log2();
        let n128 = curve.order as i128;

        let mut ratios = [0.0f64; 7];
        for n in 1..=6usize {
            let mn = tower[n].1;
            p1b_div_total += 1;
            if mn % n128 == 0 {
                p1b_div_exact += 1;
            }
            let cn = (mn / n128) as u128;
            if n >= 2 {
                p1b_gcd_total += 1;
                if gcd_u128(curve.order as u128, cn) > 1 {
                    p1b_gcd_hits += 1;
                }
                let r = (cn as f64).log2() / log2_p;
                ratios[n] = r;
                cofactor_ratio_sums[n] += r;
                if bits == 20 {
                    cofactor_ratio_20b_sums[n] += r;
                }
            }
        }
        if bits == 20 {
            count_20b += 1;
        }

        // Construct explicit F_{p^2}, F_{p^3}, F_{p^4} extensions and test [M_n]P == O & [N]P != O
        let ctx2 = Fp2Ctx::new(curve.p);
        let ctx3 = Fp3Ctx::new(curve.p);
        let ctx4 = Fp4Ctx::new(curve.p);
        let c2 = CurveFp2::base_change(curve, ctx2);
        let c3 = CurveFp3::base_change(curve, ctx3);
        let c4 = CurveFp4::base_change(curve, ctx4);

        let m2 = tower[2].1 as u128;
        let m3 = tower[3].1 as u128;
        let m4 = tower[4].1 as u128;

        // 4 genuine extension points in E(F_{p^2}) \ E(F_p)
        for _ in 0..4 {
            let pt = loop {
                let x = Fp2 {
                    c0: rng_ext.gen_range(curve.p),
                    c1: rng_ext.gen_range(curve.p - 1) + 1,
                };
                if let Some(y) = ctx2.sqrt(c2.rhs(x)) {
                    break PtFp2::Aff(x, y);
                }
            };
            p1b_ext_checks_total += 1;
            if c2.on_curve(pt)
                && c2.scalar_mul(pt, m2) == PtFp2::Inf
                && c2.scalar_mul(pt, curve.order as u128) != PtFp2::Inf
            {
                p1b_ext_checks_ok += 1;
            }
        }

        // 4 genuine extension points in E(F_{p^3}) \ E(F_p)
        for _ in 0..4 {
            let pt = loop {
                let x = Fp3 {
                    c: [
                        rng_ext.gen_range(curve.p),
                        rng_ext.gen_range(curve.p - 1) + 1,
                        rng_ext.gen_range(curve.p),
                    ],
                };
                if let Some(y) = ctx3.sqrt(c3.rhs(x)) {
                    break PtFp3::Aff(x, y);
                }
            };
            p1b_ext_checks_total += 1;
            if c3.on_curve(pt)
                && c3.scalar_mul(pt, m3) == PtFp3::Inf
                && c3.scalar_mul(pt, curve.order as u128) != PtFp3::Inf
            {
                p1b_ext_checks_ok += 1;
            }
        }

        // 4 genuine extension points in E(F_{p^4}) \ E(F_{p^2})
        for _ in 0..4 {
            let pt = loop {
                let x = Fp4 {
                    d0: Fp2 {
                        c0: rng_ext.gen_range(curve.p),
                        c1: rng_ext.gen_range(curve.p),
                    },
                    d1: Fp2 {
                        c0: rng_ext.gen_range(curve.p - 1) + 1,
                        c1: rng_ext.gen_range(curve.p),
                    },
                };
                if let Some(y) = ctx4.sqrt(c4.rhs(x)) {
                    break PtFp4::Aff(x, y);
                }
            };
            p1b_ext_checks_total += 1;
            if c4.on_curve(pt)
                && c4.scalar_mul(pt, m4) == PtFp4::Inf
                && c4.scalar_mul(pt, curve.order as u128) != PtFp4::Inf
            {
                p1b_ext_checks_ok += 1;
            }
        }

        ctx2_list.push(ctx2);
        ctx3_list.push(ctx3);
        ctx4_list.push(ctx4);

        p1b_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"trace\":{},\"log2_c2_over_p\":{:.5},\"log2_c3_over_p\":{:.5},\"log2_c4_over_p\":{:.5},\"log2_c5_over_p\":{:.5},\"log2_c6_over_p\":{:.5}}}",
            idx, bits, curve.p, curve.order, curve.trace, ratios[2], ratios[3], ratios[4], ratios[5], ratios[6]
        ));
    }

    // =========================================================================
    // PANEL 2: Live Positive Control B — Native Non-Subfield E(F_{p^3}) (j not in F_p)
    //          Gaudry-Diem S_4 Weil-Descent Sub-Rho Win vs Matched E(F_{p^3}) W=16 Pollard Rho
    // =========================================================================
    let plan = MacaulayPlan::new();
    let mut rng_p2_curves = SplitMix64::new(cfg.stream_p2_native_curves);
    let mut rng_p2_targets = SplitMix64::new(cfg.stream_p2_native_targets);
    let mut rng_p2_gd = SplitMix64::new(cfg.stream_p2_gaudry_walks);

    let mut p2_rows = Vec::new();
    let mut p2_log2_q = Vec::new();
    let mut p2_log2_gd_muls = Vec::new();
    let mut p2_log2_gd_trials = Vec::new();
    let mut p2_log2_gd_wall = Vec::new();
    let mut p2_log2_rho_muls = Vec::new();
    let mut p2_log2_rho_gops = Vec::new();

    let mut p2_gd_verified = 0usize;
    let mut p2_rho_verified = 0usize;
    let mut p2_rho_total = 0usize;
    let mut p2_total_fb_pts = 0usize;
    let mut p2_total_frob_fixed = 0usize;
    let mut p2_total_frob_on_curve = 0usize;
    let mut p2_all_j_non_fp = true;

    for (c_idx, &p) in cfg.p2_native_primes.iter().enumerate() {
        let (curve, order) = CurveFp3::gen_native_prime_order(p, &mut rng_p2_curves);
        let j_inv = curve.j_invariant().unwrap();
        let j_not_in_fp = !curve.ctx.is_in_fp(j_inv);
        if !j_not_in_fp {
            p2_all_j_non_fp = false;
        }
        // Pick deterministic generator G in E(F_{p^3}) \ {O}
        let g_pt = loop {
            let x = Fp3 {
                c: [
                    rng_p2_targets.gen_range(p),
                    rng_p2_targets.gen_range(p),
                    rng_p2_targets.gen_range(p),
                ],
            };
            let rhs = curve.rhs(x);
            if rhs.c != [0, 0, 0] {
                if let Some(y) = curve.ctx.sqrt(rhs) {
                    break PtFp3::Aff(x, y);
                }
            }
        };
        let k_secret = rng_p2_targets.gen_range(order - 2) + 2;
        let q_pt = curve.scalar_mul(g_pt, k_secret as u128);

        let gd = solve_gaudry_s4_fp3(
            &curve,
            order,
            g_pt,
            q_pt,
            cfg.p2_gaudry_extra_rels,
            &plan,
            &mut rng_p2_gd,
        );
        if gd.verified {
            p2_gd_verified += 1;
        }
        p2_total_fb_pts += gd.fb_size;
        p2_total_frob_fixed += gd.frob_fixed_count;
        p2_total_frob_on_curve += gd.frob_on_curve_count;

        // Matched E(F_{p^3}) W=16 Pollard rho across 4 targets/curve for low-variance slope
        let mut rho_gops_sum = 0u64;
        let mut rho_muls_sum = 0u64;
        let mut rho_wall_sum = 0u64;
        for t_i in 0..cfg.p2_rho_targets_per_curve {
            let kt = if t_i == 0 {
                k_secret
            } else {
                rng_p2_targets.gen_range(order - 2) + 2
            };
            let qt = curve.scalar_mul(g_pt, kt as u128);
            let rseed = cfg.stream_p2_rho_walks
                ^ ((c_idx as u64).wrapping_mul(0x9e37_79b9))
                ^ ((t_i as u64).wrapping_mul(0xbf58_476d));
            let rr = pollard_rho_w16_fp3(&curve, order, g_pt, qt, rseed);
            p2_rho_total += 1;
            if rr.verified {
                p2_rho_verified += 1;
            }
            rho_gops_sum += rr.group_ops;
            rho_muls_sum += rr.fp_muls;
            rho_wall_sum += rr.wall_us;
        }
        let nt = cfg.p2_rho_targets_per_curve as f64;
        let rho_gops_mean = rho_gops_sum as f64 / nt;
        let rho_muls_mean = rho_muls_sum as f64 / nt;
        let rho_wall_mean = rho_wall_sum as f64 / nt;

        let q_bits = ((p as f64).powi(3)).log2();
        p2_log2_q.push(q_bits);
        p2_log2_gd_muls.push((gd.fp_muls as f64).log2());
        p2_log2_gd_trials.push((gd.trials as f64).log2());
        p2_log2_gd_wall.push(((gd.wall_us.max(1)) as f64).log2());
        p2_log2_rho_muls.push(rho_muls_mean.log2());
        p2_log2_rho_gops.push(rho_gops_mean.log2());

        p2_rows.push(format!(
            "{{\"p\":{},\"q_bits\":{:.4},\"order\":{},\"j_not_in_fp\":{},\"fb_size\":{},\"frob_fixed\":{},\"frob_on_curve\":{},\"gd_verified\":{},\"gd_trials\":{},\"gd_relations\":{},\"gd_fp_muls\":{},\"gd_la_muls\":{},\"gd_wall_us\":{},\"rho_mean_gops\":{:.2},\"rho_mean_fp_muls\":{:.2},\"rho_mean_wall_us\":{:.2}}}",
            p, q_bits, order, j_not_in_fp, gd.fb_size, gd.frob_fixed_count, gd.frob_on_curve_count,
            gd.verified, gd.trials, gd.relations, gd.fp_muls, gd.la_muls, gd.wall_us,
            rho_gops_mean, rho_muls_mean, rho_wall_mean
        ));
    }

    let p2_gd_muls_ols = ols_fit(&p2_log2_q, &p2_log2_gd_muls);
    let p2_gd_trials_ols = ols_fit(&p2_log2_q, &p2_log2_gd_trials);
    let p2_gd_wall_ols = ols_fit(&p2_log2_q, &p2_log2_gd_wall);
    let p2_rho_muls_ols = ols_fit(&p2_log2_q, &p2_log2_rho_muls);
    let p2_rho_gops_ols = ols_fit(&p2_log2_q, &p2_log2_rho_gops);

    // =========================================================================
    // PANEL 3 TEST 1: Exact F_p-Abscissa Subfield Degeneration on 32 Cold Curves (n = 2, 3, 4)
    // =========================================================================
    let mut rng_p3_abs = SplitMix64::new(cfg.stream_p3_abscissa);
    let mut p3_exhaustive_curves_exact = 0usize;
    let mut p3_total_x_classified = 0u64;

    let mut p3_n3_qr_tested = 0usize;
    let mut p3_n3_qr_frob_plus = 0usize;
    let mut p3_n3_qnr_tested = 0usize;
    let mut p3_n3_qnr_no_point = 0usize;

    let mut p3_n2_qr_tested = 0usize;
    let mut p3_n2_qr_frob_plus = 0usize;
    let mut p3_n2_qnr_tested = 0usize;
    let mut p3_n2_qnr_frob_minus = 0usize;
    let mut p3_n2_qnr_trace_zero = 0usize;
    let mut p3_n2_qnr_twist_order_ok = 0usize;

    let mut p3_n4_qr_tested = 0usize;
    let mut p3_n4_qr_frob_plus = 0usize;
    let mut p3_n4_qnr_tested = 0usize;
    let mut p3_n4_qnr_frob_minus = 0usize;
    let mut p3_n4_qnr_trace_zero = 0usize;
    let mut p3_n4_qnr_twist_order_ok = 0usize;

    for (idx, curve) in cold_curves.iter().enumerate() {
        let p = curve.p;
        let twist_order = ((p as i64) + 1 + curve.trace) as u64;
        let mut qr_cnt = 0u64;
        let mut qnr_cnt = 0u64;
        let mut zero_cnt = 0u64;
        for x in 0..p {
            let rhs = curve.rhs(x);
            match legendre(rhs, p) {
                1 => qr_cnt += 1,
                -1 => qnr_cnt += 1,
                _ => zero_cnt += 1,
            }
        }
        p3_total_x_classified += p;
        if 2 * qr_cnt + zero_cnt + 1 == curve.order && 2 * qnr_cnt + zero_cnt + 1 == twist_order {
            p3_exhaustive_curves_exact += 1;
        }

        let ctx2 = ctx2_list[idx];
        let ctx3 = ctx3_list[idx];
        let ctx4 = ctx4_list[idx];
        let c2 = CurveFp2::base_change(curve, ctx2);
        let c3 = CurveFp3::base_change(curve, ctx3);
        let c4 = CurveFp4::base_change(curve, ctx4);

        // Sample 64 QR abscissas and 64 QNR abscissas per curve and lift explicitly into n = 2, 3, 4.
        let mut qr_xs = Vec::with_capacity(cfg.p3_abscissa_samples);
        let mut qnr_xs = Vec::with_capacity(cfg.p3_abscissa_samples);
        while qr_xs.len() < cfg.p3_abscissa_samples || qnr_xs.len() < cfg.p3_abscissa_samples {
            let x = rng_p3_abs.gen_range(p);
            let leg = legendre(curve.rhs(x), p);
            if leg == 1 && qr_xs.len() < cfg.p3_abscissa_samples {
                qr_xs.push(x);
            } else if leg == -1 && qnr_xs.len() < cfg.p3_abscissa_samples {
                qnr_xs.push(x);
            }
        }

        for &x in &qr_xs {
            let y_fp = sqrt_mod(curve.rhs(x), p).unwrap();
            // n = 2
            let pt2 = PtFp2::Aff(ctx2.from_fp(x), ctx2.from_fp(y_fp));
            p3_n2_qr_tested += 1;
            if c2.on_curve(pt2) && c2.frob(pt2) == pt2 {
                p3_n2_qr_frob_plus += 1;
            }
            // n = 3
            let pt3 = PtFp3::Aff(ctx3.from_fp(x), ctx3.from_fp(y_fp));
            p3_n3_qr_tested += 1;
            if c3.on_curve(pt3) && c3.frob(pt3) == pt3 {
                p3_n3_qr_frob_plus += 1;
            }
            // n = 4
            let pt4 = PtFp4::Aff(ctx4.from_fp(x), ctx4.from_fp(y_fp));
            p3_n4_qr_tested += 1;
            if c4.on_curve(pt4) && c4.frob(pt4) == pt4 {
                p3_n4_qr_frob_plus += 1;
            }
        }

        for &x in &qnr_xs {
            // n = 3 (ODD): MUST have NO square root in F_{p^3}!
            p3_n3_qnr_tested += 1;
            if !ctx3.is_square(c3.rhs(ctx3.from_fp(x))) {
                p3_n3_qnr_no_point += 1;
            }

            // n = 2 (EVEN): MUST lift strictly to quadratic twist E'(F_p) with Frob(P) == -P, Tr(P) == O!
            p3_n2_qnr_tested += 1;
            if let Some(y2) = ctx2.sqrt(c2.rhs(ctx2.from_fp(x))) {
                let pt2 = PtFp2::Aff(ctx2.from_fp(x), y2);
                let f2 = c2.frob(pt2);
                if c2.on_curve(pt2) && f2 == c2.neg(pt2) {
                    p3_n2_qnr_frob_minus += 1;
                }
                if c2.add(pt2, f2) == PtFp2::Inf {
                    p3_n2_qnr_trace_zero += 1;
                }
                if c2.scalar_mul(pt2, twist_order as u128) == PtFp2::Inf
                    && c2.scalar_mul(pt2, curve.order as u128) != PtFp2::Inf
                {
                    p3_n2_qnr_twist_order_ok += 1;
                }
            }

            // n = 4 (EVEN): MUST lift strictly to quadratic twist E'(F_p) inside F_{p^2} <= F_{p^4}!
            p3_n4_qnr_tested += 1;
            if let Some(y4) = ctx4.sqrt(c4.rhs(ctx4.from_fp(x))) {
                let pt4 = PtFp4::Aff(ctx4.from_fp(x), y4);
                let f4 = c4.frob(pt4);
                if c4.on_curve(pt4) && f4 == c4.neg(pt4) {
                    p3_n4_qnr_frob_minus += 1;
                }
                if c4.add(pt4, f4) == PtFp4::Inf {
                    p3_n4_qnr_trace_zero += 1;
                }
                if c4.scalar_mul(pt4, twist_order as u128) == PtFp4::Inf
                    && c4.scalar_mul(pt4, curve.order as u128) != PtFp4::Inf
                {
                    p3_n4_qnr_twist_order_ok += 1;
                }
            }
        }
    }

    let total_collapse_checks = p3_n2_qr_tested
        + p3_n2_qnr_tested
        + p3_n3_qr_tested
        + p3_n3_qnr_tested
        + p3_n4_qr_tested
        + p3_n4_qnr_tested;
    let passed_collapse_checks = p3_n2_qr_frob_plus
        + p3_n2_qnr_frob_minus
        + p3_n3_qr_frob_plus
        + p3_n3_qnr_no_point
        + p3_n4_qr_frob_plus
        + p3_n4_qnr_frob_minus;

    // =========================================================================
    // PANEL 3 TEST 2: Live E2E Benchmarks on 12b..18b Cold Curves
    //   Native E(F_p) rho vs Base-Changed E(F_{p^2}) rho vs Base-Changed E(F_{p^3}) rho vs m=2 S_3 IC
    // =========================================================================
    let mut rng_e2e = SplitMix64::new(cfg.stream_p3_e2e_targets);
    let mut e2e_rows = Vec::new();
    let mut e2e_log2_n = Vec::new();
    let mut e2e_log2_rho1_muls = Vec::new();
    let mut e2e_log2_rho2_muls = Vec::new();
    let mut e2e_log2_rho3_muls = Vec::new();
    let mut e2e_log2_s3_muls = Vec::new();

    let mut e2e_rho1_verified = 0usize;
    let mut e2e_rho2_verified = 0usize;
    let mut e2e_rho3_verified = 0usize;
    let mut e2e_rho_total = 0usize;
    let mut e2e_gops_parity_exact = 0usize;
    let mut e2e_s3_verified = 0usize;
    let mut e2e_s3_total = 0usize;
    let mut e2e_s3_rels_total = 0usize;
    let mut e2e_s3_rels_zero = 0usize;

    let mut penalty_fp2_sum = 0.0f64;
    let mut penalty_fp3_sum = 0.0f64;
    let mut penalty_fp2_min = f64::INFINITY;
    let mut penalty_fp2_max = 0.0f64;
    let mut penalty_fp3_min = f64::INFINITY;
    let mut penalty_fp3_max = 0.0f64;
    let mut e2e_curve_cnt = 0usize;

    for (idx, curve) in cold_curves.iter().enumerate() {
        let bits = cfg.p1b_cold_bits[idx];
        if bits > cfg.p3_e2e_max_bits {
            continue;
        }
        e2e_curve_cnt += 1;
        let g1 = curve.generator();
        let ctx2 = ctx2_list[idx];
        let ctx3 = ctx3_list[idx];
        let c2 = CurveFp2::base_change(curve, ctx2);
        let c3 = CurveFp3::base_change(curve, ctx3);

        let embed2 = |pt: PtFp| match pt {
            PtFp::Inf => PtFp2::Inf,
            PtFp::Aff(x, y) => PtFp2::Aff(ctx2.from_fp(x), ctx2.from_fp(y)),
        };
        let embed3 = |pt: PtFp| match pt {
            PtFp::Inf => PtFp3::Inf,
            PtFp::Aff(x, y) => PtFp3::Aff(ctx3.from_fp(x), ctx3.from_fp(y)),
        };

        let g2 = embed2(g1);
        let g3 = embed3(g1);

        let mut r1_gops_sum = 0u64;
        let mut r1_muls_sum = 0u64;
        let mut r2_muls_sum = 0u64;
        let mut r3_muls_sum = 0u64;
        let mut r1_wall_sum = 0u64;
        let mut r2_wall_sum = 0u64;
        let mut r3_wall_sum = 0u64;

        for t_i in 0..cfg.p3_rho_targets_per_curve {
            let k_sec = rng_e2e.gen_range(curve.order - 2) + 2;
            let q1 = curve.scalar_mul(g1, k_sec as u128);
            let q2 = embed2(q1);
            let q3 = embed3(q1);
            let wseed = cfg.stream_p3_e2e_walks
                ^ ((idx as u64).wrapping_mul(0x9e37_79b9))
                ^ ((t_i as u64).wrapping_mul(0x94d0_49bb));

            let rr1 = pollard_rho_w16_fp(curve, g1, q1, wseed);
            let rr2 = pollard_rho_w16_fp2(&c2, curve.order, g2, q2, wseed);
            let rr3 = pollard_rho_w16_fp3(&c3, curve.order, g3, q3, wseed);

            e2e_rho_total += 1;
            if rr1.verified {
                e2e_rho1_verified += 1;
            }
            if rr2.verified {
                e2e_rho2_verified += 1;
            }
            if rr3.verified {
                e2e_rho3_verified += 1;
            }
            if rr1.group_ops == rr2.group_ops && rr1.group_ops == rr3.group_ops {
                e2e_gops_parity_exact += 1;
            }
            r1_gops_sum += rr1.group_ops;
            r1_muls_sum += rr1.fp_muls;
            r2_muls_sum += rr2.fp_muls;
            r3_muls_sum += rr3.fp_muls;
            r1_wall_sum += rr1.wall_us;
            r2_wall_sum += rr2.wall_us;
            r3_wall_sum += rr3.wall_us;
        }

        // Native E(F_p) m = 2 S_3 IC (1 target/curve)
        let k_s3 = rng_e2e.gen_range(curve.order - 2) + 2;
        let q_s3 = curve.scalar_mul(g1, k_s3 as u128);
        let s3_seed = cfg.stream_p3_e2e_walks ^ ((idx as u64).wrapping_mul(0xbf58_476d));
        let s3 = solve_s3_ic_fp(curve, g1, q_s3, s3_seed);
        e2e_s3_total += 1;
        if s3.verified {
            e2e_s3_verified += 1;
        }
        e2e_s3_rels_total += s3.relations;
        e2e_s3_rels_zero += s3.s3_zero_verified;

        let nt = cfg.p3_rho_targets_per_curve as f64;
        let r1_muls_mean = r1_muls_sum as f64 / nt;
        let r2_muls_mean = r2_muls_sum as f64 / nt;
        let r3_muls_mean = r3_muls_sum as f64 / nt;
        let r1_gops_mean = r1_gops_sum as f64 / nt;
        let pen2 = r2_muls_mean / r1_muls_mean;
        let pen3 = r3_muls_mean / r1_muls_mean;

        penalty_fp2_sum += pen2;
        penalty_fp3_sum += pen3;
        penalty_fp2_min = penalty_fp2_min.min(pen2);
        penalty_fp2_max = penalty_fp2_max.max(pen2);
        penalty_fp3_min = penalty_fp3_min.min(pen3);
        penalty_fp3_max = penalty_fp3_max.max(pen3);

        let log2_n = (curve.order as f64).log2();
        e2e_log2_n.push(log2_n);
        e2e_log2_rho1_muls.push(r1_muls_mean.log2());
        e2e_log2_rho2_muls.push(r2_muls_mean.log2());
        e2e_log2_rho3_muls.push(r3_muls_mean.log2());
        e2e_log2_s3_muls.push((s3.fp_muls as f64).log2());

        e2e_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"log2_n\":{:.4},\"rho1_gops\":{:.2},\"rho1_muls\":{:.2},\"rho2_muls\":{:.2},\"rho3_muls\":{:.2},\"fp2_penalty\":{:.4},\"fp3_penalty\":{:.4},\"rho1_wall_us\":{:.2},\"rho2_wall_us\":{:.2},\"rho3_wall_us\":{:.2},\"s3_verified\":{},\"s3_fb\":{},\"s3_gops\":{},\"s3_muls\":{},\"s3_wall_us\":{}}}",
            idx, bits, curve.p, curve.order, log2_n, r1_gops_mean, r1_muls_mean, r2_muls_mean, r3_muls_mean,
            pen2, pen3, r1_wall_sum as f64 / nt, r2_wall_sum as f64 / nt, r3_wall_sum as f64 / nt,
            s3.verified, s3.fb_size, s3.group_ops, s3.fp_muls, s3.wall_us
        ));
    }

    let e2e_rho1_ols = ols_fit(&e2e_log2_n, &e2e_log2_rho1_muls);
    let e2e_rho2_ols = ols_fit(&e2e_log2_n, &e2e_log2_rho2_muls);
    let e2e_rho3_ols = ols_fit(&e2e_log2_n, &e2e_log2_rho3_muls);
    let e2e_s3_ols = ols_fit(&e2e_log2_n, &e2e_log2_s3_muls);

    // Theoretical/calibrated Gaudry-Diem exponent inversion table (n = 2..8, 256-bit prime target)
    let mut inv_rows = Vec::new();
    for n in 2..=8usize {
        let nf = n as f64;
        let alpha_native = (2.0 - 2.0 / nf) / nf;
        let alpha_basechange = 2.0 - 2.0 / nf;
        let bits_256_gd = 256.0 * alpha_basechange;
        let bits_256_rho = 128.0;
        let deficit_256 = bits_256_gd - bits_256_rho;
        inv_rows.push(format!(
            "{{\"n\":{},\"native_exp_in_q\":{:.6},\"basechange_exp_in_p\":{:.6},\"rho_exp_in_p\":0.500000,\"bits_256_basechange\":{:.2},\"bits_256_rho\":{:.2},\"deficit_256_bits\":{:.2}}}",
            n, alpha_native, alpha_basechange, bits_256_gd, bits_256_rho, deficit_256
        ));
    }

    let elapsed_s = t_total.elapsed().as_secs_f64();
    let p1a_total = cfg.p1a_small_primes.len();
    let exhaustive_exact_rate =
        (p1a_fp2_exact + p1a_fp3_exact) as f64 / (2 * p1a_total) as f64;
    let collapse_rate = passed_collapse_checks as f64 / total_collapse_checks as f64;
    let mean_pen2 = penalty_fp2_sum / (e2e_curve_cnt as f64);
    let mean_pen3 = penalty_fp3_sum / (e2e_curve_cnt as f64);

    let mut json = String::with_capacity(32_768);
    let _ = writeln!(json, "{{");
    let _ = writeln!(
        json,
        "  \"study_id\": \"PRIME-ZETA-BASECHANGE-GAUDRY-DIEM-SUBFIELD-COLLAPSE-20261225\","
    );
    let _ = writeln!(json, "  \"elapsed_s\": {:.4},", elapsed_s);

    // Panel 1 Summary
    let _ = writeln!(json, "  \"panel1_summary\": {{");
    let _ = writeln!(json, "    \"small_curves_total\": {},", p1a_total);
    let _ = writeln!(json, "    \"small_fp2_exact\": {},", p1a_fp2_exact);
    let _ = writeln!(json, "    \"small_fp3_exact\": {},", p1a_fp3_exact);
    let _ = writeln!(
        json,
        "    \"exhaustive_exact_rate\": {:.6},",
        exhaustive_exact_rate
    );
    let _ = writeln!(json, "    \"small_div_exact\": {},", p1a_div_exact);
    let _ = writeln!(json, "    \"small_div_total\": {},", p1a_div_total);
    let _ = writeln!(json, "    \"cold_curves_total\": {},", cold_curves.len());
    let _ = writeln!(json, "    \"cold_div_exact\": {},", p1b_div_exact);
    let _ = writeln!(json, "    \"cold_div_total\": {},", p1b_div_total);
    let _ = writeln!(json, "    \"cold_gcd_gt1_hits\": {},", p1b_gcd_hits);
    let _ = writeln!(json, "    \"cold_gcd_pairs_total\": {},", p1b_gcd_total);
    let _ = writeln!(
        json,
        "    \"cold_ext_scalar_mul_ok\": {},",
        p1b_ext_checks_ok
    );
    let _ = writeln!(
        json,
        "    \"cold_ext_scalar_mul_total\": {},",
        p1b_ext_checks_total
    );
    let _ = writeln!(
        json,
        "    \"mean_cofactor_log2_ratio_n2_to_n6\": [{:.5}, {:.5}, {:.5}, {:.5}, {:.5}],",
        cofactor_ratio_sums[2] / cold_curves.len() as f64,
        cofactor_ratio_sums[3] / cold_curves.len() as f64,
        cofactor_ratio_sums[4] / cold_curves.len() as f64,
        cofactor_ratio_sums[5] / cold_curves.len() as f64,
        cofactor_ratio_sums[6] / cold_curves.len() as f64,
    );
    let _ = writeln!(
        json,
        "    \"mean_cofactor_log2_ratio_20b_n2_to_n6\": [{:.5}, {:.5}, {:.5}, {:.5}, {:.5}]",
        cofactor_ratio_20b_sums[2] / count_20b.max(1) as f64,
        cofactor_ratio_20b_sums[3] / count_20b.max(1) as f64,
        cofactor_ratio_20b_sums[4] / count_20b.max(1) as f64,
        cofactor_ratio_20b_sums[5] / count_20b.max(1) as f64,
        cofactor_ratio_20b_sums[6] / count_20b.max(1) as f64,
    );
    let _ = writeln!(json, "  }},");

    // Panel 2 Summary
    let _ = writeln!(json, "  \"panel2_summary\": {{");
    let _ = writeln!(
        json,
        "    \"native_curves_total\": {},",
        cfg.p2_native_primes.len()
    );
    let _ = writeln!(json, "    \"all_j_not_in_fp\": {},", p2_all_j_non_fp);
    let _ = writeln!(json, "    \"gaudry_s4_verified\": {},", p2_gd_verified);
    let _ = writeln!(json, "    \"rho_fp3_verified\": {},", p2_rho_verified);
    let _ = writeln!(json, "    \"rho_fp3_total\": {},", p2_rho_total);
    let _ = writeln!(json, "    \"total_fb_points\": {},", p2_total_fb_pts);
    let _ = writeln!(json, "    \"total_frob_fixed\": {},", p2_total_frob_fixed);
    let _ = writeln!(
        json,
        "    \"total_frob_on_curve\": {},",
        p2_total_frob_on_curve
    );
    let _ = writeln!(
        json,
        "    \"gaudry_fp_muls_ols\": {},",
        fmt_ols_json(&p2_gd_muls_ols)
    );
    let _ = writeln!(
        json,
        "    \"gaudry_trials_ols\": {},",
        fmt_ols_json(&p2_gd_trials_ols)
    );
    let _ = writeln!(
        json,
        "    \"gaudry_wall_ols\": {},",
        fmt_ols_json(&p2_gd_wall_ols)
    );
    let _ = writeln!(
        json,
        "    \"rho_fp_muls_ols\": {},",
        fmt_ols_json(&p2_rho_muls_ols)
    );
    let _ = writeln!(
        json,
        "    \"rho_gops_ols\": {}",
        fmt_ols_json(&p2_rho_gops_ols)
    );
    let _ = writeln!(json, "  }},");

    // Panel 3 Summary
    let _ = writeln!(json, "  \"panel3_summary\": {{");
    let _ = writeln!(
        json,
        "    \"exhaustive_curves_exact\": {},",
        p3_exhaustive_curves_exact
    );
    let _ = writeln!(
        json,
        "    \"total_x_classified\": {},",
        p3_total_x_classified
    );
    let _ = writeln!(json, "    \"n3_qr_tested\": {},", p3_n3_qr_tested);
    let _ = writeln!(json, "    \"n3_qr_frob_plus\": {},", p3_n3_qr_frob_plus);
    let _ = writeln!(json, "    \"n3_qnr_tested\": {},", p3_n3_qnr_tested);
    let _ = writeln!(json, "    \"n3_qnr_no_point\": {},", p3_n3_qnr_no_point);
    let _ = writeln!(json, "    \"n2_qr_tested\": {},", p3_n2_qr_tested);
    let _ = writeln!(json, "    \"n2_qr_frob_plus\": {},", p3_n2_qr_frob_plus);
    let _ = writeln!(json, "    \"n2_qnr_tested\": {},", p3_n2_qnr_tested);
    let _ = writeln!(json, "    \"n2_qnr_frob_minus\": {},", p3_n2_qnr_frob_minus);
    let _ = writeln!(json, "    \"n2_qnr_trace_zero\": {},", p3_n2_qnr_trace_zero);
    let _ = writeln!(
        json,
        "    \"n2_qnr_twist_order_ok\": {},",
        p3_n2_qnr_twist_order_ok
    );
    let _ = writeln!(json, "    \"n4_qr_tested\": {},", p3_n4_qr_tested);
    let _ = writeln!(json, "    \"n4_qr_frob_plus\": {},", p3_n4_qr_frob_plus);
    let _ = writeln!(json, "    \"n4_qnr_tested\": {},", p3_n4_qnr_tested);
    let _ = writeln!(json, "    \"n4_qnr_frob_minus\": {},", p3_n4_qnr_frob_minus);
    let _ = writeln!(json, "    \"n4_qnr_trace_zero\": {},", p3_n4_qnr_trace_zero);
    let _ = writeln!(
        json,
        "    \"n4_qnr_twist_order_ok\": {},",
        p3_n4_qnr_twist_order_ok
    );
    let _ = writeln!(
        json,
        "    \"abscissa_collapse_exact_rate\": {:.6},",
        collapse_rate
    );
    let _ = writeln!(json, "    \"e2e_curves\": {},", e2e_curve_cnt);
    let _ = writeln!(json, "    \"e2e_rho_total_per_arm\": {},", e2e_rho_total);
    let _ = writeln!(json, "    \"e2e_rho1_verified\": {},", e2e_rho1_verified);
    let _ = writeln!(json, "    \"e2e_rho2_verified\": {},", e2e_rho2_verified);
    let _ = writeln!(json, "    \"e2e_rho3_verified\": {},", e2e_rho3_verified);
    let _ = writeln!(
        json,
        "    \"e2e_gops_parity_exact\": {},",
        e2e_gops_parity_exact
    );
    let _ = writeln!(json, "    \"e2e_s3_total\": {},", e2e_s3_total);
    let _ = writeln!(json, "    \"e2e_s3_verified\": {},", e2e_s3_verified);
    let _ = writeln!(json, "    \"e2e_s3_rels_total\": {},", e2e_s3_rels_total);
    let _ = writeln!(json, "    \"e2e_s3_rels_zero\": {},", e2e_s3_rels_zero);
    let _ = writeln!(json, "    \"fp2_mul_penalty_mean\": {:.4},", mean_pen2);
    let _ = writeln!(
        json,
        "    \"fp2_mul_penalty_range\": [{:.4}, {:.4}],",
        penalty_fp2_min, penalty_fp2_max
    );
    let _ = writeln!(json, "    \"fp3_mul_penalty_mean\": {:.4},", mean_pen3);
    let _ = writeln!(
        json,
        "    \"fp3_mul_penalty_range\": [{:.4}, {:.4}],",
        penalty_fp3_min, penalty_fp3_max
    );
    let _ = writeln!(
        json,
        "    \"e2e_rho1_ols\": {},",
        fmt_ols_json(&e2e_rho1_ols)
    );
    let _ = writeln!(
        json,
        "    \"e2e_rho2_ols\": {},",
        fmt_ols_json(&e2e_rho2_ols)
    );
    let _ = writeln!(
        json,
        "    \"e2e_rho3_ols\": {},",
        fmt_ols_json(&e2e_rho3_ols)
    );
    let _ = writeln!(json, "    \"e2e_s3_ols\": {}", fmt_ols_json(&e2e_s3_ols));
    let _ = writeln!(json, "  }},");

    // Detailed tables
    let _ = writeln!(json, "  \"panel1a_rows\": [{}],", p1a_rows.join(","));
    let _ = writeln!(json, "  \"panel1b_rows\": [{}],", p1b_rows.join(","));
    let _ = writeln!(json, "  \"panel2_rows\": [{}],", p2_rows.join(","));
    let _ = writeln!(json, "  \"panel3_e2e_rows\": [{}],", e2e_rows.join(","));
    let _ = writeln!(
        json,
        "  \"exponent_inversion_table\": [{}]",
        inv_rows.join(",")
    );
    let _ = writeln!(json, "}}");

    let banner = SummaryBanner {
        elapsed_s,
        p1a_fp2_exact,
        p1a_fp3_exact,
        p1a_total,
        p1b_div_exact,
        p1b_div_total,
        p1b_gcd_hits,
        p1b_gcd_total,
        p1b_ext_checks_ok,
        p1b_ext_checks_total,
        p2_gd_verified,
        p2_curves: cfg.p2_native_primes.len(),
        p2_gd_slope: p2_gd_muls_ols.slope,
        p2_rho_slope: p2_rho_muls_ols.slope,
        p3_collapse_rate: collapse_rate,
        p3_pen2: mean_pen2,
        p3_pen3: mean_pen3,
        p3_rho1_slope: e2e_rho1_ols.slope,
        p3_s3_slope: e2e_s3_ols.slope,
    };

    (json, banner)
}

#[derive(Clone, Debug)]
pub struct SummaryBanner {
    pub elapsed_s: f64,
    pub p1a_fp2_exact: usize,
    pub p1a_fp3_exact: usize,
    pub p1a_total: usize,
    pub p1b_div_exact: usize,
    pub p1b_div_total: usize,
    pub p1b_gcd_hits: usize,
    pub p1b_gcd_total: usize,
    pub p1b_ext_checks_ok: usize,
    pub p1b_ext_checks_total: usize,
    pub p2_gd_verified: usize,
    pub p2_curves: usize,
    pub p2_gd_slope: f64,
    pub p2_rho_slope: f64,
    pub p3_collapse_rate: f64,
    pub p3_pen2: f64,
    pub p3_pen3: f64,
    pub p3_rho1_slope: f64,
    pub p3_s3_slope: f64,
}
