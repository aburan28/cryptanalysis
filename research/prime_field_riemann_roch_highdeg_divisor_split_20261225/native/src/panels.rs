#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use crate::curve::{
    generate_planted_conic_subgroup, generate_planted_subgroup_curve, generate_prime_order_curve,
    Curve, Point,
};
use crate::field::{matrix_rank_mod_p, CostCounter, Fp};
use crate::rng::{JsonVal, Rng};
use crate::rr::{
    combine_funcs, conic_rr_split_r1, extract_residual_divisor, rr_basis, rr_kernel,
};
use crate::solvers::{
    solve_ecdlp_pollard_rho_w16, solve_ecdlp_rr_r1, solve_ecdlp_rr_r2_pencil,
};
use crate::stats::{asymp_splitting_null, binomial_z, exact_splitting_null, ols_log2, OlsFit};

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r_squared\":{:.6},\"se_slope\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"log2_ops30\":{:.6},\"ops30_extrap\":{:.2}}}",
        fit.n,
        fit.slope,
        fit.intercept,
        fit.r_squared,
        fit.se_slope,
        fit.ci95_low,
        fit.ci95_high,
        fit.log2_ops30,
        fit.ops30_extrap
    )
}

/// Samples a random nonzero weight vector in `F_p^k` with leading nonzero entry `1`
/// (uniform over `P^{k-1}(F_p)`).
fn sample_projective_weights(k: usize, p: u64, rng: &mut Rng) -> Vec<u64> {
    assert!(k >= 1);
    if k == 1 {
        return vec![1];
    }
    // Uniform over P^{k-1}(F_p): choose first nonzero index j with probability p^{k-1-j} / sum.
    // Simpler exact rejection: sample non-zero vector in F_p^k uniformly (prob 1 - p^{-k} > 0.999).
    loop {
        let mut v = vec![0u64; k];
        let mut any = false;
        for slot in &mut v {
            let x = rng.gen_range(p);
            if x != 0 {
                any = true;
            }
            *slot = x;
        }
        if any {
            return v;
        }
    }
}

/// Samples `count` points with distinct `x`-coordinates from `canon_pts`, with random signs.
fn sample_distinct_signed_points(
    curve: &Curve,
    canon_pts: &[Point],
    count: usize,
    rng: &mut Rng,
) -> Vec<(Point, usize)> {
    let mut idxs = Vec::with_capacity(count);
    while idxs.len() < count {
        let idx = rng.gen_usize(canon_pts.len());
        if !idxs.contains(&idx) {
            idxs.push(idx);
        }
    }
    idxs.into_iter()
        .map(|i| {
            let pt = if rng.next_u64() & 1 == 0 {
                canon_pts[i]
            } else {
                curve.neg(canon_pts[i])
            };
            (pt, 1usize)
        })
        .collect()
}

pub fn run_all_panels(seeds: &JsonVal) -> String {
    let t_total = Instant::now();

    // =========================================================================
    // PANEL 1: Positive Controls — Exact L(d*O) Conservation & Subgroup Controls
    // =========================================================================
    let p1 = seeds.get("panel1_controls");
    let p1_degrees = p1.get("degrees").as_usize_vec();
    let p1_residuals = p1.get("residuals").as_usize_vec();
    let p1_bits = p1.get("curve_bits").as_u64_vec();
    let p1_curves_per_rung = p1.get("curves_per_rung").as_usize();
    let p1_divs_per_deg = p1.get("divisors_per_curve_per_deg").as_usize();
    let p1_osc_orders = p1.get("osculating_orders").as_usize_vec();
    let p1_osc_trials = p1.get("osculating_trials_per_deg").as_usize();
    let p1_sub_bits = p1.get("subgroup_control_bits").as_u64_vec();
    let p1_sub_trials = p1.get("subgroup_control_trials_per_deg").as_usize();
    let p1_conic_bits = p1.get("conic_control_bits").as_u64_vec();
    let p1_conic_trials = p1.get("conic_control_trials_per_deg").as_usize();
    let mut rng1 = Rng::new(p1.get("seed").as_u64());

    let mut p1_curves = Vec::new();
    for &b in &p1_bits {
        for _ in 0..p1_curves_per_rung {
            p1_curves.push(generate_prime_order_curve(b as u32, &mut rng1));
        }
    }

    let mut total_divisors_checked = 0u64;
    let mut total_rem_zero = 0u64;
    let mut total_f_zero = 0u64;
    let mut total_abel_jacobi_ok = 0u64;
    let mut total_osc_checked = 0u64;
    let mut total_osc_ok = 0u64;

    let mut deg_ctrl_json = Vec::new();
    for &d in &p1_degrees {
        let basis_len = rr_basis(d).len();
        assert_eq!(basis_len, d);
        let mut d_checked = 0u64;
        let mut d_rem_ok = 0u64;
        let mut d_f_ok = 0u64;
        let mut d_aj_ok = 0u64;
        let mut d_osc_checked = 0u64;
        let mut d_osc_ok = 0u64;
        let mut c_dummy = CostCounter::default();

        for curve in &p1_curves {
            let canon = curve.list_canonical_points();
            // Distinct-point divisors across valid residuals r in {1, 2, 3, 4} with d - r >= 1.
            let valid_rs: Vec<usize> = p1_residuals
                .iter()
                .copied()
                .filter(|&r| r < d)
                .collect();
            for trial in 0..p1_divs_per_deg {
                let r = valid_rs[trial % valid_rs.len()];
                let prescribed = sample_distinct_signed_points(curve, &canon, d - r, &mut rng1);
                let ker = rr_kernel(curve, d, &prescribed, &[], &mut c_dummy);
                if ker.is_empty() {
                    continue;
                }
                let weights = sample_projective_weights(ker.len(), curve.f.p, &mut rng1);
                let func = combine_funcs(d, &ker, &weights, curve.f, &mut c_dummy);
                let ext = extract_residual_divisor(curve, &func, &prescribed, &mut rng1, &mut c_dummy);
                if ext.splits_completely {
                    d_checked += 1;
                    if ext.rem_is_zero {
                        d_rem_ok += 1;
                    }
                    if ext.all_f_zero {
                        d_f_ok += 1;
                    }
                    if ext.abel_jacobi_ok {
                        d_aj_ok += 1;
                    }
                }
            }

            // Osculating-jet tangency divisors (ord_P(f) >= m, m in {2, 3, 4} with m <= d - 1).
            let valid_ms: Vec<usize> = p1_osc_orders
                .iter()
                .copied()
                .filter(|&m| m < d)
                .collect();
            for trial in 0..p1_osc_trials {
                let m_ord = valid_ms[trial % valid_ms.len()];
                let remaining = (d - 1) - m_ord;
                let mut pts = sample_distinct_signed_points(curve, &canon, remaining + 1, &mut rng1);
                pts[0].1 = m_ord; // impose ord_{P_0}(f) >= m_ord!
                let ker = rr_kernel(curve, d, &pts, &[], &mut c_dummy);
                if ker.is_empty() {
                    continue;
                }
                let ext = extract_residual_divisor(curve, &ker[0], &pts, &mut rng1, &mut c_dummy);
                if ext.splits_completely {
                    d_osc_checked += 1;
                    if ext.rem_is_zero && ext.all_f_zero && ext.abel_jacobi_ok {
                        d_osc_ok += 1;
                    }
                }
            }
        }
        total_divisors_checked += d_checked + d_osc_checked;
        total_rem_zero += d_rem_ok + d_osc_ok;
        total_f_zero += d_f_ok + d_osc_ok;
        total_abel_jacobi_ok += d_aj_ok + d_osc_ok;
        total_osc_checked += d_osc_checked;
        total_osc_ok += d_osc_ok;

        deg_ctrl_json.push(format!(
            "{{\"d\":{},\"basis_dim\":{},\"distinct_checked\":{},\"distinct_aj_ok\":{},\"osculating_checked\":{},\"osculating_aj_ok\":{}}}",
            d, basis_len, d_checked, d_aj_ok, d_osc_checked, d_osc_ok
        ));
    }

    // Control 1B: Planted elliptic subgroup H control (4 curves)
    let mut sub_ctrl_json = Vec::new();
    let mut sub_total_trials = 0u64;
    let mut sub_total_hits = 0u64;
    let mut sub_min_enrichment = f64::INFINITY;
    let mut sub_min_z = f64::INFINITY;
    for &b in &p1_sub_bits {
        let (curve, sub_pts, sub_ord) = generate_planted_subgroup_curve(b as u32, &mut rng1);
        let sub_set: HashSet<Point> = sub_pts.iter().copied().collect();
        let p_rand = (sub_ord as f64) / (curve.order as f64);
        let mut c_trials = 0u64;
        let mut c_hits = 0u64;
        let mut c_dummy = CostCounter::default();
        for &d in &p1_degrees {
            for _ in 0..p1_sub_trials {
                // Choose d - 1 points from H \ {O} with distinct x-coordinates.
                let mut chosen = Vec::with_capacity(d - 1);
                let mut used_x = HashSet::with_capacity(d);
                while chosen.len() < d - 1 {
                    let pt = sub_pts[rng1.gen_usize(sub_pts.len())];
                    if let Point::Aff(x, _) = pt {
                        if used_x.insert(x) {
                            chosen.push((pt, 1usize));
                        }
                    }
                }
                let ker = rr_kernel(&curve, d, &chosen, &[], &mut c_dummy);
                if ker.is_empty() {
                    continue;
                }
                let ext = extract_residual_divisor(&curve, &ker[0], &chosen, &mut rng1, &mut c_dummy);
                if ext.splits_completely {
                    c_trials += 1;
                    // Residual point is either in H \ {O} (residual_points.len()==1) or O (deg drop, still in H!).
                    let in_h = if ext.residual_points.is_empty() {
                        true
                    } else {
                        sub_set.contains(&ext.residual_points[0])
                    };
                    if in_h {
                        c_hits += 1;
                    }
                }
            }
        }
        let obs_rate = (c_hits as f64) / (c_trials as f64);
        let enrichment = obs_rate / p_rand;
        let z = binomial_z(c_hits, c_trials, p_rand);
        sub_min_enrichment = sub_min_enrichment.min(enrichment);
        sub_min_z = sub_min_z.min(z);
        sub_total_trials += c_trials;
        sub_total_hits += c_hits;
        sub_ctrl_json.push(format!(
            "{{\"bits\":{},\"p\":{},\"order\":{},\"subgroup_order\":{},\"cofactor\":{},\"trials\":{},\"in_subgroup_hits\":{},\"rate\":{:.6},\"random_null\":{:.6},\"enrichment\":{:.2},\"z_score\":{:.2}}}",
            b, curve.f.p, curve.order, sub_ord, curve.order / sub_ord, c_trials, c_hits, obs_rate, p_rand, enrichment, z
        ));
    }

    // Control 1C: Genus-0 Pell conic subgroup control (4 curves)
    let mut conic_ctrl_json = Vec::new();
    let mut conic_total_trials = 0u64;
    let mut conic_total_hits = 0u64;
    let mut conic_min_enrichment = f64::INFINITY;
    let mut conic_min_z = f64::INFINITY;
    for &b in &p1_conic_bits {
        let (conic, sub_pts, sub_ord) = generate_planted_conic_subgroup(b as u32, &mut rng1);
        let sub_set: HashSet<(u64, u64)> = sub_pts.iter().copied().collect();
        let p_rand = (sub_ord as f64) / (conic.order as f64);
        let mut c_trials = 0u64;
        let mut c_hits = 0u64;
        let mut c_dummy = CostCounter::default();
        for &d in &p1_degrees {
            for _ in 0..p1_conic_trials {
                let mut chosen = Vec::with_capacity(d - 1);
                let mut used = HashSet::with_capacity(d);
                while chosen.len() < d - 1 {
                    let pt = sub_pts[rng1.gen_usize(sub_pts.len())];
                    if used.insert(pt) {
                        chosen.push(pt);
                    }
                }
                if let Some(q_res) = conic_rr_split_r1(&conic, d, &chosen, &mut c_dummy) {
                    c_trials += 1;
                    if q_res == (1, 0) || sub_set.contains(&q_res) {
                        c_hits += 1;
                    }
                }
            }
        }
        let obs_rate = (c_hits as f64) / (c_trials as f64);
        let enrichment = obs_rate / p_rand;
        let z = binomial_z(c_hits, c_trials, p_rand);
        conic_min_enrichment = conic_min_enrichment.min(enrichment);
        conic_min_z = conic_min_z.min(z);
        conic_total_trials += c_trials;
        conic_total_hits += c_hits;
        conic_ctrl_json.push(format!(
            "{{\"bits\":{},\"p\":{},\"order\":{},\"subgroup_order\":{},\"cofactor\":{},\"trials\":{},\"in_subgroup_hits\":{},\"rate\":{:.6},\"random_null\":{:.6},\"enrichment\":{:.2},\"z_score\":{:.2}}}",
            b, conic.f.p, conic.order, sub_ord, conic.order / sub_ord, c_trials, c_hits, obs_rate, p_rand, enrichment, z
        ));
    }

    // =========================================================================
    // PANEL 2: High-Degree d & Residual-Degree r Audit on 16 Cold Curves (10..16b)
    // =========================================================================
    let p2 = seeds.get("panel2_splitting");
    let p2_bits = p2.get("rungs_bits").as_u64_vec();
    let p2_curves_per_rung = p2.get("curves_per_rung").as_usize();
    let mut rng_c2 = Rng::new(p2.get("curve_gen_seed").as_u64());
    let mut p2_curves = Vec::new();
    let mut p2_canons = Vec::new();
    for &b in &p2_bits {
        for _ in 0..p2_curves_per_rung {
            let curve = generate_prime_order_curve(b as u32, &mut rng_c2);
            let canon = curve.list_canonical_points();
            p2_curves.push((b, curve));
            p2_canons.push(canon);
        }
    }

    // Panel 2A: r = 1 sweep across d in {3, 4, 5, 6, 8, 12}
    let r1_degrees = p2.get("r1_degrees").as_usize_vec();
    let r1_frac = p2.get("r1_fb_fraction").as_f64();
    let r1_trials = p2.get("r1_trials_per_curve").as_usize();
    let mut rng_r1 = Rng::new(p2.get("r1_seed").as_u64());

    let mut r1_json = Vec::new();
    let mut r1_max_abs_z = 0.0f64;
    let mut r1_ops_by_d = Vec::new();

    for &d in &r1_degrees {
        let mut total_trials = 0u64;
        let mut total_hits = 0u64;
        let mut expected_hits = 0.0f64;
        let mut sum_var = 0.0f64;
        let mut total_ops30 = 0u64;

        for ((_, curve), canon) in p2_curves.iter().zip(p2_canons.iter()) {
            let fb_half = ((r1_frac * (curve.order as f64)) / 2.0).round().max(12.0) as usize;
            let fb_half = fb_half.min(canon.len());
            let fb_signed = (2 * fb_half) as u64;
            let fb_pts = &canon[..fb_half];
            let fb_x: HashSet<u64> = fb_pts
                .iter()
                .filter_map(|&pt| match pt {
                    Point::Aff(x, _) => Some(x),
                    Point::Inf => None,
                })
                .collect();
            let p_null = (fb_signed as f64) / (curve.order as f64);

            let mut c_cost = CostCounter::default();
            let mut curve_trials = 0u64;
            let mut curve_hits = 0u64;
            for _ in 0..r1_trials {
                let prescribed = sample_distinct_signed_points(curve, fb_pts, d - 1, &mut rng_r1);
                let ker = rr_kernel(curve, d, &prescribed, &[], &mut c_cost);
                if ker.is_empty() {
                    continue;
                }
                let ext = extract_residual_divisor(curve, &ker[0], &prescribed, &mut rng_r1, &mut c_cost);
                if ext.splits_completely {
                    curve_trials += 1;
                    if ext.residual_points.len() == 1 {
                        if let Point::Aff(xq, _) = ext.residual_points[0] {
                            if fb_x.contains(&xq) {
                                curve_hits += 1;
                            }
                        }
                    }
                }
            }
            total_trials += curve_trials;
            total_hits += curve_hits;
            expected_hits += (curve_trials as f64) * p_null;
            sum_var += (curve_trials as f64) * p_null * (1.0 - p_null);
            total_ops30 += c_cost.ops30();
        }
        let obs_rate = (total_hits as f64) / (total_trials as f64);
        let null_rate = expected_hits / (total_trials as f64);
        let ratio = obs_rate / null_rate;
        let z = ((total_hits as f64) - expected_hits) / sum_var.sqrt();
        r1_max_abs_z = r1_max_abs_z.max(z.abs());
        let mean_ops30 = (total_ops30 as f64) / (total_trials as f64);
        r1_ops_by_d.push((d, mean_ops30));
        r1_json.push(format!(
            "{{\"d\":{},\"r\":1,\"trials\":{},\"hits\":{},\"obs_rate\":{:.6},\"null_rate\":{:.6},\"ratio\":{:.4},\"z_score\":{:.3},\"mean_ops30_per_solve\":{:.2},\"relation_weight\":{}}}",
            d, total_trials, total_hits, obs_rate, null_rate, ratio, z, mean_ops30, d
        ));
    }

    // Panel 2B: r in {2, 3, 4} across d in {4, 6, 8, 12} with d - r >= 2,
    // across 3 modes: random_pencil, osculating_jet, special_coeff_zero (+ top-pole drop check).
    let rm_degrees = p2.get("r_multi_degrees").as_usize_vec();
    let rm_residuals = p2.get("r_multi_residuals").as_usize_vec();
    let rm_fracs = p2.get("r_multi_fb_fractions");
    let rm_trials_map = p2.get("r_multi_trials_per_curve");
    let spec_trials = p2.get("special_coeff_trials_per_curve").as_usize();
    let osc_split_trials = p2.get("osculating_split_trials_per_curve").as_usize();
    let mut rng_rm = Rng::new(p2.get("r_multi_seed").as_u64());

    let mut rm_json = Vec::new();
    let mut rm_max_abs_z = 0.0f64;

    for &r in &rm_residuals {
        let r_key = r.to_string();
        let fb_frac = rm_fracs.get(&r_key).as_f64();
        let n_trials_base = rm_trials_map.get(&r_key).as_usize();

        for &d in &rm_degrees {
            if d < r + 2 {
                continue;
            }
            // Mode 1: random_pencil; Mode 2: osculating_jet (ord >= 2 or 3); Mode 3: special_coeff_zero (a0 = 0).
            for mode in ["random_pencil", "osculating_jet", "special_coeff_zero"] {
                let n_trials = match mode {
                    "random_pencil" => n_trials_base,
                    "osculating_jet" => osc_split_trials,
                    "special_coeff_zero" => spec_trials,
                    _ => unreachable!(),
                };
                let mut total_trials = 0u64;
                let mut total_hits = 0u64;
                let mut expected_exact = 0.0f64;
                let mut expected_asymp = 0.0f64;
                let mut sum_var = 0.0f64;
                let mut c_cost = CostCounter::default();

                for ((_, curve), canon) in p2_curves.iter().zip(p2_canons.iter()) {
                    let fb_half = ((fb_frac * (curve.order as f64)) / 2.0)
                        .round()
                        .max((d + 4) as f64) as usize;
                    let fb_half = fb_half.min(canon.len());
                    let fb_signed = (2 * fb_half) as u64;
                    let fb_pts = &canon[..fb_half];
                    let fb_x: HashSet<u64> = fb_pts
                        .iter()
                        .filter_map(|&pt| match pt {
                            Point::Aff(x, _) => Some(x),
                            Point::Inf => None,
                        })
                        .collect();

                    // Note: for special_coeff_zero (a_0 = 0), we impose 1 extra linear condition,
                    // so we fix (d - r) points -> dim ker = r - 1 (for r >= 2), still residual deg r!
                    let p_ex = exact_splitting_null(curve.f.p, curve.order, fb_signed, r);
                    let p_as = asymp_splitting_null(curve.order, fb_signed, r);

                    let mut curve_trials = 0u64;
                    let mut curve_hits = 0u64;
                    // For special_coeff_zero, impose vanishing linear x-coefficient (a_1 = 0, basis index 1)
                    // which keeps residual degree r without degenerating on x = 0 points; also filter
                    // non-primitive vertical-line factors gcd(A, B) != 1.
                    let extra_a1 = if mode == "special_coeff_zero" {
                        let mut row = vec![0u64; d];
                        row[1] = 1; // a_1 = 0 (vanishing linear x-coefficient, non-leading!)
                        vec![row]
                    } else {
                        Vec::new()
                    };

                    // Amortize kernel solves by drawing 4 independent functions per prescribed tuple.
                    let funcs_per_tuple = if mode == "special_coeff_zero" && r == 2 {
                        1usize // ker dim is 1 when r=2 and a1=0
                    } else {
                        4usize
                    };
                    let n_tuples = n_trials.div_ceil(funcs_per_tuple);

                    for _ in 0..n_tuples {
                        let prescribed = if mode == "osculating_jet" {
                            let m_ord = if d - r >= 3 { 3usize } else { 2usize };
                            let rem_pts = (d - r) - m_ord;
                            let mut pts = sample_distinct_signed_points(
                                curve,
                                fb_pts,
                                rem_pts + 1,
                                &mut rng_rm,
                            );
                            pts[0].1 = m_ord;
                            pts
                        } else {
                            sample_distinct_signed_points(curve, fb_pts, d - r, &mut rng_rm)
                        };

                        let ker = rr_kernel(curve, d, &prescribed, &extra_a1, &mut c_cost);
                        if ker.is_empty() {
                            continue;
                        }
                        for _ in 0..funcs_per_tuple {
                            if curve_trials as usize >= n_trials {
                                break;
                            }
                            let weights = sample_projective_weights(ker.len(), curve.f.p, &mut rng_rm);
                            let func = combine_funcs(d, &ker, &weights, curve.f, &mut c_cost);
                            let ext = extract_residual_divisor(
                                curve,
                                &func,
                                &prescribed,
                                &mut rng_rm,
                                &mut c_cost,
                            );
                            if !ext.is_primitive {
                                continue;
                            }
                            curve_trials += 1;
                            if ext.splits_completely && ext.residual_points.len() == r {
                                let all_in_fb = ext.residual_points.iter().all(|pt| match pt {
                                    Point::Aff(xq, _) => fb_x.contains(xq),
                                    Point::Inf => false,
                                });
                                if all_in_fb {
                                    curve_hits += 1;
                                }
                            }
                        }
                    }
                    total_trials += curve_trials;
                    total_hits += curve_hits;
                    expected_exact += (curve_trials as f64) * p_ex;
                    expected_asymp += (curve_trials as f64) * p_as;
                    sum_var += (curve_trials as f64) * p_ex * (1.0 - p_ex);
                }

                let obs_rate = (total_hits as f64) / (total_trials as f64);
                let null_exact = expected_exact / (total_trials as f64);
                let null_asymp = expected_asymp / (total_trials as f64);
                let ratio_exact = obs_rate / null_exact;
                let ratio_asymp = obs_rate / null_asymp;
                let z = ((total_hits as f64) - expected_exact) / sum_var.sqrt();
                rm_max_abs_z = rm_max_abs_z.max(z.abs());

                rm_json.push(format!(
                    "{{\"d\":{},\"r\":{},\"mode\":\"{}\",\"trials\":{},\"hits\":{},\"obs_rate\":{:.6},\"null_exact\":{:.6},\"null_asymp\":{:.6},\"ratio_exact\":{:.4},\"ratio_asymp\":{:.4},\"z_score\":{:.3}}}",
                    d, r, mode, total_trials, total_hits, obs_rate, null_exact, null_asymp, ratio_exact, ratio_asymp, z
                ));
            }
        }
    }

    // Explicit top-pole-vanishing control: setting top coefficient c_{d-1} = 0 on (d=6, r=2)
    // drops degree 6 -> 5 and residual 2 -> 1, matching exact r=1 null |B|/N (0 enrichment!).
    let mut top_pole_trials = 0u64;
    let mut top_pole_hits = 0u64;
    let mut top_pole_exp = 0.0f64;
    let mut top_pole_var = 0.0f64;
    let mut top_pole_deg5_count = 0u64;
    {
        let mut c_cost = CostCounter::default();
        let mut top_zero_row = vec![0u64; 6];
        top_zero_row[5] = 1; // kill x^3 (top pole order 6)
        for ((_, curve), canon) in p2_curves.iter().zip(p2_canons.iter()) {
            let fb_half = ((0.10 * (curve.order as f64)) / 2.0).round().max(12.0) as usize;
            let fb_half = fb_half.min(canon.len());
            let fb_signed = (2 * fb_half) as u64;
            let fb_pts = &canon[..fb_half];
            let fb_x: HashSet<u64> = fb_pts
                .iter()
                .filter_map(|&pt| match pt {
                    Point::Aff(x, _) => Some(x),
                    Point::Inf => None,
                })
                .collect();
            let p_r1 = (fb_signed as f64) / (curve.order as f64);
            let mut ct = 0u64;
            let mut ch = 0u64;
            for _ in 0..400 {
                let prescribed = sample_distinct_signed_points(curve, fb_pts, 4, &mut rng_rm);
                let ker = rr_kernel(curve, 6, &prescribed, std::slice::from_ref(&top_zero_row), &mut c_cost);
                if ker.is_empty() {
                    continue;
                }
                let ext = extract_residual_divisor(curve, &ker[0], &prescribed, &mut rng_rm, &mut c_cost);
                if ext.splits_completely {
                    ct += 1;
                    if ext.norm_deg <= 5 && ext.residual_deg <= 1 {
                        top_pole_deg5_count += 1;
                    }
                    if ext.residual_points.len() == 1 {
                        if let Point::Aff(xq, _) = ext.residual_points[0] {
                            if fb_x.contains(&xq) {
                                ch += 1;
                            }
                        }
                    }
                }
            }
            top_pole_trials += ct;
            top_pole_hits += ch;
            top_pole_exp += (ct as f64) * p_r1;
            top_pole_var += (ct as f64) * p_r1 * (1.0 - p_r1);
        }
    }
    let top_pole_ratio = (top_pole_hits as f64) / top_pole_exp;
    let top_pole_z = ((top_pole_hits as f64) - top_pole_exp) / top_pole_var.sqrt();

    // Panel 2C: Exact Relation Independence, Telescopic Decomposition & mod-N Matrix-Rank Audit
    let rank_curves_n = p2.get("rank_audit_curves").as_usize();
    let rank_degrees = p2.get("rank_audit_degrees").as_usize_vec();
    let mut rng_rk = Rng::new(p2.get("rank_audit_seed").as_u64());

    let mut rank_json = Vec::new();
    let mut total_telescopic_checked = 0u64;
    let mut total_telescopic_ok = 0u64;
    let mut total_extra_rank = 0usize;

    for idx in 0..rank_curves_n.min(p2_curves.len()) {
        let (bits, curve) = p2_curves[idx];
        let canon = &p2_canons[idx];
        let fb_m = ((2.0 * (curve.order as f64).sqrt()).ceil() as usize).min(canon.len());
        let fb_pts = &canon[..fb_m];
        let fb_x: HashMap<u64, (usize, u64)> = fb_pts
            .iter()
            .enumerate()
            .filter_map(|(i, &pt)| match pt {
                Point::Aff(x, y) => Some((x, (i, y))),
                Point::Inf => None,
            })
            .collect();
        let fn_field = Fp::new(curve.order);
        let mut c_cost = CostCounter::default();

        // Collect dense relation rows mod N for each d in {3, 4, 6, 8}.
        // For d = 3, collect until R_3 saturates exact full rank `fb_m - 1`, then verify
        // that adding high-degree R_d (`d in {4, 6, 8}`) yields ZERO additional rank.
        let mut mat_by_d: HashMap<usize, Vec<Vec<u64>>> = HashMap::new();
        for &d in &rank_degrees {
            let mut rows = Vec::new();
            let mut seen_rows: HashSet<Vec<u64>> = HashSet::new();
            let mut target = if d == 3 { 2 * fb_m + 30 } else { fb_m + 20 };
            loop {
                while rows.len() < target {
                    let prescribed = sample_distinct_signed_points(&curve, fb_pts, d - 1, &mut rng_rk);
                    let ker = rr_kernel(&curve, d, &prescribed, &[], &mut c_cost);
                    if ker.is_empty() {
                        continue;
                    }
                    let ext = extract_residual_divisor(&curve, &ker[0], &prescribed, &mut rng_rk, &mut c_cost);
                    if ext.splits_completely && ext.residual_points.len() == 1 {
                        let q_pt = ext.residual_points[0];
                        if let Point::Aff(xq, yq) = q_pt {
                            if let Some(&(q_col, q_cy)) = fb_x.get(&xq) {
                                // Verify telescopic decomposition into d - 2 chord-and-tangent 3-term relations:
                                let mut pts_all: Vec<Point> =
                                    prescribed.iter().map(|&(p, _)| p).collect();
                                pts_all.push(q_pt);
                                let mut s_cur = pts_all[0];
                                let mut tele_ok = true;
                                for &pk in &pts_all[1..(d - 1)] {
                                    let s_next = curve.add_raw(s_cur, pk);
                                    if curve.sum_points_raw(&[s_cur, pk, curve.neg(s_next)]) != Point::Inf
                                    {
                                        tele_ok = false;
                                    }
                                    s_cur = s_next;
                                }
                                if curve.add_raw(s_cur, pts_all[d - 1]) != Point::Inf {
                                    tele_ok = false;
                                }
                                total_telescopic_checked += 1;
                                if tele_ok {
                                    total_telescopic_ok += 1;
                                }

                                let mut row = vec![0u64; fb_m];
                                for &(pt, _) in &prescribed {
                                    if let Point::Aff(xp, yp) = pt {
                                        let &(col, cy) = fb_x.get(&xp).expect("prescribed in fb");
                                        if yp == cy {
                                            row[col] = fn_field.add(row[col], 1);
                                        } else {
                                            row[col] = fn_field.sub(row[col], 1);
                                        }
                                    }
                                }
                                if yq == q_cy {
                                    row[q_col] = fn_field.add(row[q_col], 1);
                                } else {
                                    row[q_col] = fn_field.sub(row[q_col], 1);
                                }
                                if row.iter().any(|&x| x != 0) && seen_rows.insert(row.clone()) {
                                    rows.push(row);
                                }
                            }
                        }
                    }
                }
                if d != 3 {
                    break;
                }
                let rk = matrix_rank_mod_p(rows.clone(), fb_m, fn_field, &mut c_cost);
                if rk == fb_m - 1 || rows.len() >= 5 * fb_m {
                    break;
                }
                target += fb_m / 2;
            }
            mat_by_d.insert(d, rows);
        }

        let r3_rows = mat_by_d.get(&3).expect("d=3");
        let rank_r3 = matrix_rank_mod_p(r3_rows.clone(), fb_m, fn_field, &mut c_cost);
        let mut union_ranks = Vec::new();
        for &d in &rank_degrees {
            if d == 3 {
                continue;
            }
            let mut combined = r3_rows.clone();
            combined.extend(mat_by_d.get(&d).unwrap().iter().cloned());
            let rk_comb = matrix_rank_mod_p(combined, fb_m, fn_field, &mut c_cost);
            let extra = rk_comb.saturating_sub(rank_r3);
            total_extra_rank += extra;
            union_ranks.push(format!("\"rank_r3_union_d{}\":{}", d, rk_comb));
        }
        rank_json.push(format!(
            "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"fb_m\":{},\"rank_r3\":{},{}}}",
            idx,
            bits,
            curve.f.p,
            curve.order,
            fb_m,
            rank_r3,
            union_ranks.join(",")
        ));
    }

    // =========================================================================
    // PANEL 3: Live End-to-End ECDLP Solvers vs Cold W = 16 Pollard Rho (10..15b)
    // =========================================================================
    let p3 = seeds.get("panel3_e2e_ecdlp");
    let p3_bits = p3.get("rungs_bits").as_u64_vec();
    let p3_curves_per_rung = p3.get("curves_per_rung").as_usize();
    let p3_r1_degs = p3.get("rr_r1_degrees").as_usize_vec();
    let p3_r2_deg = p3.get("rr_r2_degree").as_usize();
    let p3_rho_walks = p3.get("rho_walks").as_usize();

    let mut rng_c3 = Rng::new(p3.get("curve_gen_seed").as_u64());
    let mut rng_k3 = Rng::new(p3.get("target_scalar_seed").as_u64());
    let mut rng_rr = Rng::new(p3.get("rr_solver_seed").as_u64());
    let mut rng_rho = Rng::new(p3.get("rho_w16_seed").as_u64());
    let mut rng_rho_aa = Rng::new(p3.get("rho_w16_aa_seed").as_u64());

    let mut total_e2e_solves = 0u64;
    let mut total_e2e_verified = 0u64;

    // Collect log2(N) and log2(ops30) per solver arm for OLS.
    let mut arm_names: Vec<String> = Vec::new();
    for &d in &p3_r1_degs {
        arm_names.push(format!("rr_d{d}_r1"));
    }
    arm_names.push(format!("rr_d{p3_r2_deg}_r2"));
    arm_names.push("pollard_rho_w16".to_string());
    arm_names.push("pollard_rho_w16_aa".to_string());

    let mut ols_xs: HashMap<String, Vec<f64>> = HashMap::new();
    let mut ols_ys: HashMap<String, Vec<f64>> = HashMap::new();
    for name in &arm_names {
        ols_xs.insert(name.clone(), Vec::new());
        ols_ys.insert(name.clone(), Vec::new());
    }

    let mut p3_rungs_json = Vec::new();
    let mut monotone_r1_all_rungs_ops = true;
    let mut monotone_r1_all_rungs_wall = true;
    let mut r15_summary: HashMap<String, (f64, f64)> = HashMap::new();

    for &b in &p3_bits {
        let mut arm_ops: HashMap<String, Vec<f64>> = HashMap::new();
        let mut arm_wall: HashMap<String, Vec<f64>> = HashMap::new();
        let mut arm_trials: HashMap<String, Vec<f64>> = HashMap::new();
        for name in &arm_names {
            arm_ops.insert(name.clone(), Vec::new());
            arm_wall.insert(name.clone(), Vec::new());
            arm_trials.insert(name.clone(), Vec::new());
        }

        for _ in 0..p3_curves_per_rung {
            let curve = generate_prime_order_curve(b as u32, &mut rng_c3);
            let k_true = 2 + rng_k3.gen_range(curve.order - 3);
            let target_q = curve.scalar_mul_raw(k_true, curve.gen);
            let log2_n = (curve.order as f64).log2();

            // Balanced factor base sizes:
            // r=1: |B_half| = max(32, ceil(1.85 * N^{1/2})) so 3-point relation graph is well above full-rank threshold
            let fb_r1 = ((1.85 * (curve.order as f64).sqrt()).ceil() as usize).max(32);
            // r=2: |B_half| = max(40, ceil(0.45 * N^{2/3}))
            let fb_r2 = ((0.45 * (curve.order as f64).powf(2.0 / 3.0)).ceil() as usize).max(40);

            for &d in &p3_r1_degs {
                let res = solve_ecdlp_rr_r1(&curve, target_q, d, fb_r1, &mut rng_rr);
                assert!(res.verified && res.k_rec == k_true, "rr_d{d}_r1 verify failed");
                total_e2e_solves += 1;
                total_e2e_verified += 1;
                let key = format!("rr_d{d}_r1");
                arm_ops.get_mut(&key).unwrap().push(res.ops30_total as f64);
                arm_wall.get_mut(&key).unwrap().push(res.wall_us as f64);
                arm_trials.get_mut(&key).unwrap().push(res.trials as f64);
                ols_xs.get_mut(&key).unwrap().push(log2_n);
                ols_ys.get_mut(&key).unwrap().push((res.ops30_total as f64).log2());
            }

            {
                let res = solve_ecdlp_rr_r2_pencil(&curve, target_q, p3_r2_deg, fb_r2, &mut rng_rr);
                assert!(res.verified && res.k_rec == k_true, "rr_d6_r2 verify failed");
                total_e2e_solves += 1;
                total_e2e_verified += 1;
                let key = format!("rr_d{p3_r2_deg}_r2");
                arm_ops.get_mut(&key).unwrap().push(res.ops30_total as f64);
                arm_wall.get_mut(&key).unwrap().push(res.wall_us as f64);
                arm_trials.get_mut(&key).unwrap().push(res.trials as f64);
                ols_xs.get_mut(&key).unwrap().push(log2_n);
                ols_ys.get_mut(&key).unwrap().push((res.ops30_total as f64).log2());
            }

            {
                let res = solve_ecdlp_pollard_rho_w16(&curve, target_q, p3_rho_walks, &mut rng_rho);
                assert!(res.verified && res.k_rec == k_true, "rho verify failed");
                total_e2e_solves += 1;
                total_e2e_verified += 1;
                let key = "pollard_rho_w16".to_string();
                arm_ops.get_mut(&key).unwrap().push(res.ops30_total as f64);
                arm_wall.get_mut(&key).unwrap().push(res.wall_us as f64);
                arm_trials.get_mut(&key).unwrap().push(res.trials as f64);
                ols_xs.get_mut(&key).unwrap().push(log2_n);
                ols_ys.get_mut(&key).unwrap().push((res.ops30_total as f64).log2());
            }

            {
                let res =
                    solve_ecdlp_pollard_rho_w16(&curve, target_q, p3_rho_walks, &mut rng_rho_aa);
                assert!(res.verified && res.k_rec == k_true, "rho_aa verify failed");
                total_e2e_solves += 1;
                total_e2e_verified += 1;
                let key = "pollard_rho_w16_aa".to_string();
                arm_ops.get_mut(&key).unwrap().push(res.ops30_total as f64);
                arm_wall.get_mut(&key).unwrap().push(res.wall_us as f64);
                arm_trials.get_mut(&key).unwrap().push(res.trials as f64);
                ols_xs.get_mut(&key).unwrap().push(log2_n);
                ols_ys.get_mut(&key).unwrap().push((res.ops30_total as f64).log2());
            }
        }

        let mean = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
        let ops_d3 = mean(&arm_ops["rr_d3_r1"]);
        let ops_d4 = mean(&arm_ops["rr_d4_r1"]);
        let ops_d6 = mean(&arm_ops["rr_d6_r1"]);
        let ops_d8 = mean(&arm_ops["rr_d8_r1"]);
        let ops_r2 = mean(&arm_ops[&format!("rr_d{p3_r2_deg}_r2")]);
        let ops_rho = mean(&arm_ops["pollard_rho_w16"]);
        let ops_rho_aa = mean(&arm_ops["pollard_rho_w16_aa"]);

        let wall_d3 = mean(&arm_wall["rr_d3_r1"]);
        let wall_d4 = mean(&arm_wall["rr_d4_r1"]);
        let wall_d6 = mean(&arm_wall["rr_d6_r1"]);
        let wall_d8 = mean(&arm_wall["rr_d8_r1"]);
        let wall_r2 = mean(&arm_wall[&format!("rr_d{p3_r2_deg}_r2")]);
        let wall_rho = mean(&arm_wall["pollard_rho_w16"]);
        let wall_rho_aa = mean(&arm_wall["pollard_rho_w16_aa"]);

        if !(ops_d3 < ops_d4 && ops_d4 < ops_d6 && ops_d6 < ops_d8) {
            monotone_r1_all_rungs_ops = false;
        }
        if !(wall_d3 < wall_d4 && wall_d4 < wall_d6 && wall_d6 < wall_d8) {
            monotone_r1_all_rungs_wall = false;
        }

        if b == *p3_bits.last().unwrap() {
            for name in &arm_names {
                r15_summary.insert(name.clone(), (mean(&arm_ops[name]), mean(&arm_wall[name])));
            }
        }

        p3_rungs_json.push(format!(
            "{{\"bits\":{},\"curves\":{},\"mean_ops30\":{{\"rr_d3_r1\":{:.1},\"rr_d4_r1\":{:.1},\"rr_d6_r1\":{:.1},\"rr_d8_r1\":{:.1},\"rr_d6_r2\":{:.1},\"pollard_rho_w16\":{:.1},\"pollard_rho_w16_aa\":{:.1}}},\"mean_wall_us\":{{\"rr_d3_r1\":{:.1},\"rr_d4_r1\":{:.1},\"rr_d6_r1\":{:.1},\"rr_d8_r1\":{:.1},\"rr_d6_r2\":{:.1},\"pollard_rho_w16\":{:.1},\"pollard_rho_w16_aa\":{:.1}}},\"ratios_vs_rho\":{{\"rr_d3_r1\":{:.2},\"rr_d4_r1\":{:.2},\"rr_d6_r1\":{:.2},\"rr_d8_r1\":{:.2},\"rr_d6_r2\":{:.2},\"rho_aa\":{:.3}}}}}",
            b,
            p3_curves_per_rung,
            ops_d3, ops_d4, ops_d6, ops_d8, ops_r2, ops_rho, ops_rho_aa,
            wall_d3, wall_d4, wall_d6, wall_d8, wall_r2, wall_rho, wall_rho_aa,
            ops_d3 / ops_rho, ops_d4 / ops_rho, ops_d6 / ops_rho, ops_d8 / ops_rho, ops_r2 / ops_rho, ops_rho_aa / ops_rho
        ));
    }

    let mut ols_entries = Vec::new();
    let mut ols_map: HashMap<String, OlsFit> = HashMap::new();
    for name in &arm_names {
        let fit = ols_log2(&ols_xs[name], &ols_ys[name]);
        ols_entries.push(format!("\"{}\":{}", name, fmt_ols(&fit)));
        ols_map.insert(name.clone(), fit);
    }

    let r15_rho = r15_summary["pollard_rho_w16"].0;
    let r15_d3 = r15_summary["rr_d3_r1"].0;
    let r15_d8 = r15_summary["rr_d8_r1"].0;
    let r15_r2 = r15_summary[&format!("rr_d{p3_r2_deg}_r2")].0;

    // Check falsifiers
    let falsifier_triggered = r1_max_abs_z > 4.0
        || rm_max_abs_z > 4.0
        || total_extra_rank > 0
        || !monotone_r1_all_rungs_ops
        || ols_map["rr_d3_r1"].slope < 0.55
        || r15_d3 < r15_rho;

    let total_wall_ms = t_total.elapsed().as_millis() as u64;

    format!(
        "{{\n  \"study_id\": \"EXP-PRRH-001\",\n  \"wave\": \"Wave 69B\",\n  \"slug\": \"PRIME-RIEMANN-ROCH-HIGHDEG-DIVISOR-SPLIT-20261225\",\n  \"total_wall_ms\": {},\n  \"falsifier_triggered\": {},\n  \"verdict\": \"{}\",\n  \"panel1_controls\": {{\n    \"total_divisors_checked\": {},\n    \"total_rem_zero\": {},\n    \"total_f_zero\": {},\n    \"total_abel_jacobi_ok\": {},\n    \"abel_jacobi_rate\": {:.6},\n    \"osculating_checked\": {},\n    \"osculating_ok\": {},\n    \"by_degree\": [{}],\n    \"elliptic_subgroup_total_trials\": {},\n    \"elliptic_subgroup_total_hits\": {},\n    \"elliptic_subgroup_rate\": {:.6},\n    \"elliptic_subgroup_min_enrichment\": {:.2},\n    \"elliptic_subgroup_min_z\": {:.2},\n    \"elliptic_subgroup_curves\": [{}],\n    \"conic_subgroup_total_trials\": {},\n    \"conic_subgroup_total_hits\": {},\n    \"conic_subgroup_rate\": {:.6},\n    \"conic_subgroup_min_enrichment\": {:.2},\n    \"conic_subgroup_min_z\": {:.2},\n    \"conic_subgroup_curves\": [{}]\n  }},\n  \"panel2_splitting\": {{\n    \"curves_count\": {},\n    \"r1_max_abs_z\": {:.3},\n    \"r1_sweep\": [{}],\n    \"r_multi_max_abs_z\": {:.3},\n    \"r_multi_sweep\": [{}],\n    \"top_pole_drop_control\": {{\"trials\":{},\"hits\":{},\"deg_dropped_count\":{},\"ratio_vs_r1\":{:.4},\"z_score\":{:.3}}},\n    \"rank_audit\": {{\n      \"telescopic_checked\": {},\n      \"telescopic_ok\": {},\n      \"total_extra_rank\": {},\n      \"curves\": [{}]\n    }}\n  }},\n  \"panel3_e2e_ecdlp\": {{\n    \"total_solves\": {},\n    \"total_verified\": {},\n    \"monotone_r1_all_rungs_ops\": {},\n    \"monotone_r1_all_rungs_wall\": {},\n    \"r15_d3_over_rho_ops30\": {:.2},\n    \"r15_d8_over_rho_ops30\": {:.2},\n    \"r15_d6r2_over_rho_ops30\": {:.2},\n    \"r15_d6r2_over_d3_ops30\": {:.2},\n    \"rungs\": [{}],\n    \"ols\": {{{}}}\n  }}\n}}\n",
        total_wall_ms,
        falsifier_triggered,
        if falsifier_triggered { "FALSIFIER_TRIGGERED" } else { "CLOSED_OBSTRUCTED" },
        total_divisors_checked,
        total_rem_zero,
        total_f_zero,
        total_abel_jacobi_ok,
        (total_abel_jacobi_ok as f64) / (total_divisors_checked as f64),
        total_osc_checked,
        total_osc_ok,
        deg_ctrl_json.join(","),
        sub_total_trials,
        sub_total_hits,
        (sub_total_hits as f64) / (sub_total_trials as f64),
        sub_min_enrichment,
        sub_min_z,
        sub_ctrl_json.join(","),
        conic_total_trials,
        conic_total_hits,
        (conic_total_hits as f64) / (conic_total_trials as f64),
        conic_min_enrichment,
        conic_min_z,
        conic_ctrl_json.join(","),
        p2_curves.len(),
        r1_max_abs_z,
        r1_json.join(","),
        rm_max_abs_z,
        rm_json.join(","),
        top_pole_trials,
        top_pole_hits,
        top_pole_deg5_count,
        top_pole_ratio,
        top_pole_z,
        total_telescopic_checked,
        total_telescopic_ok,
        total_extra_rank,
        rank_json.join(","),
        total_e2e_solves,
        total_e2e_verified,
        monotone_r1_all_rungs_ops,
        monotone_r1_all_rungs_wall,
        r15_d3 / r15_rho,
        r15_d8 / r15_rho,
        r15_r2 / r15_rho,
        r15_r2 / r15_d3,
        p3_rungs_json.join(","),
        ols_entries.join(",")
    )
}
