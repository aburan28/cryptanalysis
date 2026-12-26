#![forbid(unsafe_code)]

use prime_isogeny_union_factorbase::ec::{gen_prime_order_curve_splitting, Curve, Point};
use prime_isogeny_union_factorbase::msolve_panel::{run_panel3_msolve, Panel3Record};
use prime_isogeny_union_factorbase::rng::{SeedsConfig, SplitMix64};
use prime_isogeny_union_factorbase::solvers::{
    k_curve_union_ic_solve, ols_log2_slope, pollard_rho_w16_brent, UnionFactorBase,
};
use prime_isogeny_union_factorbase::velu::{
    build_isogeny_neighborhood, find_dual_isogeny, find_velu_isogenies, VeluChain,
};
use std::collections::{BTreeMap, HashSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct CurveFixture {
    idx: usize,
    bits: u32,
    e0: Curve,
    g0: Point,
    e0_canon_pts: Vec<Point>,
    neighbors: Vec<VeluChain>,
    sorted_neighbor_xs: Vec<Vec<(u64, usize)>>,
}

fn fmt_f64(v: f64) -> String {
    if v.is_nan() || v.is_infinite() {
        "null".to_string()
    } else {
        format!("{v:.6}")
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("--seeds PATH required");
    let out_path = out_path.expect("--out PATH required");

    let t_start = Instant::now();
    let seeds_src = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::from_json_str(&seeds_src).expect("failed to parse SEEDS.json");

    let mut rng_curves = SplitMix64::new(cfg.stream_curve_gen);
    let mut rng_p1 = SplitMix64::new(cfg.stream_panel1_hom);
    let mut rng_p1b = SplitMix64::new(cfg.stream_panel1b_planted);
    let mut rng_p2b = SplitMix64::new(cfg.stream_panel2b_pushforward);
    let mut rng_p2c_tgt = SplitMix64::new(cfg.stream_panel2c_targets);
    let mut rng_p2c_ic = SplitMix64::new(cfg.stream_panel2c_ic);
    let mut rng_p2c_rho = SplitMix64::new(cfg.stream_panel2c_rho);
    let mut rng_p3_c = SplitMix64::new(cfg.stream_panel3_curves);
    let mut rng_p3_t = SplitMix64::new(cfg.stream_panel3_targets);

    // -------------------------------------------------------------------------
    // Build 24 deterministic prime-order curve fixtures with K=8 distinct j-invariants
    // -------------------------------------------------------------------------
    let mut fixtures: Vec<CurveFixture> = Vec::with_capacity(cfg.curve_bits.len());
    for (idx, &bits) in cfg.curve_bits.iter().enumerate() {
        loop {
            let e0 = gen_prime_order_curve_splitting(bits, &cfg.required_split_primes, &mut rng_curves);
            let has_all_deg = cfg
                .panel1_degrees
                .iter()
                .all(|&ell| !find_velu_isogenies(&e0, ell, &mut rng_curves).is_empty());
            if !has_all_deg {
                continue;
            }
            let g0 = e0.find_generator();
            if let Some(neighbors) = build_isogeny_neighborhood(
                e0,
                g0,
                cfg.k_max,
                &cfg.required_split_primes,
                &mut rng_curves,
            ) {
                let e0_canon_pts = e0.enumerate_canonical_pairs();
                let sorted_neighbor_xs: Vec<Vec<(u64, usize)>> = neighbors
                    .iter()
                    .map(|ch| {
                        let mut xs: Vec<(u64, usize)> = e0_canon_pts
                            .iter()
                            .enumerate()
                            .map(|(pidx, &pt)| {
                                let x_img = if ch.steps.is_empty() {
                                    pt.x
                                } else {
                                    let mut x_cur = pt.x;
                                    for st in &ch.steps {
                                        let hx = st.h.eval(x_cur);
                                        let inv_h = prime_isogeny_union_factorbase::fp::fp_inv(hx, e0.p);
                                        let inv_h2 = prime_isogeny_union_factorbase::fp::fp_sqr(inv_h, e0.p);
                                        x_cur = prime_isogeny_union_factorbase::fp::fp_mul(st.num_x.eval(x_cur), inv_h2, e0.p);
                                    }
                                    x_cur
                                };
                                (x_img, pidx)
                            })
                            .collect();
                        xs.sort_unstable_by_key(|&(x, _)| x);
                        xs
                    })
                    .collect();
                fixtures.push(CurveFixture {
                    idx,
                    bits,
                    e0,
                    g0,
                    e0_canon_pts,
                    neighbors,
                    sorted_neighbor_xs,
                });
                break;
            }
        }
    }

    // -------------------------------------------------------------------------
    // Panel 1A: Exact Velu Isomorphism & Dual Verification (deg = 3, 5, 7)
    // -------------------------------------------------------------------------
    let mut p1a_isogenies_tested = 0u64;
    let mut p1a_pairs_tested = 0u64;
    let mut p1a_on_curve_pass = 0u64;
    let mut p1a_hom_pass = 0u64;
    let mut p1a_dual_pass = 0u64;
    let mut p1a_by_deg: BTreeMap<u64, (u64, u64, u64)> = BTreeMap::new();

    for fx in &fixtures {
        for &ell in &cfg.panel1_degrees {
            let isos = find_velu_isogenies(&fx.e0, ell, &mut rng_p1);
            assert!(
                !isos.is_empty(),
                "curve {} missing {ell}-isogeny",
                fx.idx
            );
            let st = &isos[0];
            let dual = find_dual_isogeny(st, fx.g0, &mut rng_p1);
            p1a_isogenies_tested += 1;

            let entry = p1a_by_deg.entry(ell).or_insert((0, 0, 0));
            for _ in 0..cfg.panel1_pairs_per_curve_deg {
                let k1 = rng_p1.gen_nonzero(fx.e0.n);
                let k2 = rng_p1.gen_nonzero(fx.e0.n);
                let p1 = fx.e0.scalar_mul(k1, fx.g0);
                let p2 = fx.e0.scalar_mul(k2, fx.g0);
                let q1 = st.eval(p1);
                let q2 = st.eval(p2);
                let q_sum = st.eval(fx.e0.add(p1, p2));
                let on_c = st.codomain.is_on_curve(q1)
                    && st.codomain.is_on_curve(q2)
                    && st.codomain.is_on_curve(q_sum);
                let hom_ok = q_sum == st.codomain.add(q1, q2);
                let dual_ok = dual.eval(q1) == fx.e0.scalar_mul(ell, p1);

                p1a_pairs_tested += 1;
                if on_c {
                    p1a_on_curve_pass += 1;
                }
                if hom_ok {
                    p1a_hom_pass += 1;
                    entry.1 += 1;
                }
                if dual_ok {
                    p1a_dual_pass += 1;
                    entry.2 += 1;
                }
                entry.0 += 1;
            }
        }
    }
    assert_eq!(p1a_on_curve_pass, p1a_pairs_tested);
    assert_eq!(p1a_hom_pass, p1a_pairs_tested);
    assert_eq!(p1a_dual_pass, p1a_pairs_tested);

    // -------------------------------------------------------------------------
    // Panel 1B: Control 1B — Planted Weak-Representation Neighbor Transport
    // -------------------------------------------------------------------------
    let mut p1b_total_planted = 0u64;
    let mut p1b_weak_recovered = 0u64;
    let mut p1b_direct_e0_hits = 0u64;

    for fx in &fixtures {
        let weak_ch = &fx.neighbors[1]; // non-trivial isogenous neighbor E_weak
        let weak_m = cfg.panel1b_weak_base_pairs;

        // Build matched small-x bases on E_0 and E_weak of exact size `weak_m` pairs
        let e0_small: Vec<Point> = fx.e0_canon_pts[..weak_m].to_vec();
        let e0_small_x: HashSet<u64> = e0_small.iter().map(|p| p.x).collect();

        let weak_pts_all = weak_ch.codomain.enumerate_canonical_pairs();
        let weak_small: Vec<Point> = weak_pts_all[..weak_m].to_vec();
        let weak_small_x: HashSet<u64> = weak_small.iter().map(|p| p.x).collect();

        for _ in 0..cfg.panel1b_planted_per_curve {
            let i1 = rng_p1b.gen_range(weak_m as u64) as usize;
            let i2 = rng_p1b.gen_range(weak_m as u64) as usize;
            let w1 = weak_small[i1];
            let w2 = weak_small[i2];
            // Pull back planted relation R = psi_1^{-1}(w1) + psi_1^{-1}(w2) onto E_0
            let r_e0 = fx.e0.add(weak_ch.eval_inverse(w1), weak_ch.eval_inverse(w2));
            p1b_total_planted += 1;

            // Test recovery on E_weak via explicit transport psi_1(R)
            let r_weak = weak_ch.eval(r_e0);
            let mut found_weak = false;
            for &wp in &weak_small {
                let d1 = weak_ch.codomain.sub(r_weak, wp);
                let d2 = weak_ch.codomain.add(r_weak, wp);
                if (!d1.inf && weak_small_x.contains(&d1.x))
                    || (!d2.inf && weak_small_x.contains(&d2.x))
                {
                    found_weak = true;
                    break;
                }
            }
            if found_weak {
                p1b_weak_recovered += 1;
            }

            // Test naive direct detection on E_0 (matched size weak_m)
            let mut found_e0 = false;
            for &ep in &e0_small {
                let d1 = fx.e0.sub(r_e0, ep);
                let d2 = fx.e0.add(r_e0, ep);
                if (!d1.inf && e0_small_x.contains(&d1.x))
                    || (!d2.inf && e0_small_x.contains(&d2.x))
                {
                    found_e0 = true;
                    break;
                }
            }
            if found_e0 {
                p1b_direct_e0_hits += 1;
            }
        }
    }
    assert_eq!(p1b_weak_recovered, p1b_total_planted);

    // -------------------------------------------------------------------------
    // Panel 2A: Hypergeometric Pairwise Overlap Audit (24 curves x C(8,2) = 672 pairs)
    // -------------------------------------------------------------------------
    let mut p2a_total_pairs = 0u64;
    let mut p2a_obs_sum = 0.0f64;
    let mut p2a_exp_sum = 0.0f64;
    let mut p2a_var_sum = 0.0f64;
    let mut p2a_max_abs_z = 0.0f64;
    let mut p2a_pair_z_sq_sum = 0.0f64;
    let mut p2a_full_obs_sum = 0.0f64;
    let mut p2a_full_exp_sum = 0.0f64;
    let mut p2a_full_var_sum = 0.0f64;
    let mut p2a_curve_summaries: Vec<(usize, u32, u64, usize, f64, f64, f64)> = Vec::new();

    for fx in &fixtures {
        let m_tot = fx.e0_canon_pts.len(); // exact (N-1)/2 +/- pairs
        let m_budget = cfg.fb_pairs_by_bits[&fx.bits];
        let l_each = m_budget / cfg.k_max;

        // Pullback subsets U_i of size l_each = M/8 (primary) and M (high-power check)
        let pullbacks: Vec<HashSet<usize>> = fx
            .sorted_neighbor_xs
            .iter()
            .map(|xs| xs.iter().take(l_each).map(|&(_, idx)| idx).collect())
            .collect();
        let pullbacks_full: Vec<HashSet<usize>> = fx
            .sorted_neighbor_xs
            .iter()
            .map(|xs| xs.iter().take(m_budget).map(|&(_, idx)| idx).collect())
            .collect();

        let mf = m_tot as f64;
        let lf = l_each as f64;
        let mu = (lf * lf) / mf;
        let var = (lf * lf * (mf - lf) * (mf - lf)) / (mf * mf * (mf - 1.0));
        let sd = var.sqrt();

        let bf = m_budget as f64;
        let mu_f = (bf * bf) / mf;
        let var_f = (bf * bf * (mf - bf) * (mf - bf)) / (mf * mf * (mf - 1.0));

        let mut c_obs = 0.0;
        let mut c_exp = 0.0;
        let mut c_var = 0.0;
        for a in 0..cfg.k_max {
            for b in (a + 1)..cfg.k_max {
                let ov = pullbacks[a].intersection(&pullbacks[b]).count() as f64;
                let z = (ov - mu) / sd;
                if z.abs() > p2a_max_abs_z {
                    p2a_max_abs_z = z.abs();
                }
                p2a_pair_z_sq_sum += z * z;
                p2a_total_pairs += 1;
                p2a_obs_sum += ov;
                p2a_exp_sum += mu;
                p2a_var_sum += var;
                c_obs += ov;
                c_exp += mu;
                c_var += var;

                let ov_f = pullbacks_full[a].intersection(&pullbacks_full[b]).count() as f64;
                p2a_full_obs_sum += ov_f;
                p2a_full_exp_sum += mu_f;
                p2a_full_var_sum += var_f;
            }
        }
        let c_z = (c_obs - c_exp) / c_var.sqrt();
        p2a_curve_summaries.push((fx.idx, fx.bits, fx.e0.n, l_each, c_obs, c_exp, c_z));
    }
    let p2a_pooled_z = (p2a_obs_sum - p2a_exp_sum) / p2a_var_sum.sqrt();
    let p2a_ratio = p2a_obs_sum / p2a_exp_sum;
    let p2a_mean_z_sq = p2a_pair_z_sq_sum / (p2a_total_pairs as f64);
    let p2a_full_pooled_z = (p2a_full_obs_sum - p2a_full_exp_sum) / p2a_full_var_sum.sqrt();
    let p2a_full_ratio = p2a_full_obs_sum / p2a_full_exp_sum;

    // -------------------------------------------------------------------------
    // Panel 2B: Same-Base Pushforward Tautology (>= 50,000 trials x 7 neighbors)
    // -------------------------------------------------------------------------
    let mut p2b_trials = 0u64;
    let mut p2b_curve_checks = 0u64;
    let mut p2b_e0_hits = 0u64;
    let mut p2b_push_hits = 0u64;
    let mut p2b_discrepancies = 0u64;

    let build_signed_sumset_x = |c: &Curve, base: &[Point]| -> HashSet<u64> {
        let mut set = HashSet::with_capacity(base.len() * base.len());
        for (i, &p1) in base.iter().enumerate() {
            for &p2 in &base[i..] {
                let s1 = c.add(p1, p2);
                if !s1.inf {
                    set.insert(s1.x);
                }
                let s2 = c.sub(p1, p2);
                if !s2.inf {
                    set.insert(s2.x);
                }
            }
        }
        set
    };

    for fx in &fixtures {
        let m_budget = cfg.fb_pairs_by_bits[&fx.bits];
        let b0_pts: Vec<Point> = fx.e0_canon_pts[..m_budget].to_vec();
        let e0_sumset_x = build_signed_sumset_x(&fx.e0, &b0_pts);

        // Push forward B_0 to each non-trivial neighbor E_i (i = 1..K-1) and compute exact psi_i(B_0) + psi_i(B_0)
        let mut pushed_sumsets: Vec<HashSet<u64>> = Vec::with_capacity(cfg.k_max - 1);
        for ch in &fx.neighbors[1..] {
            let pts_i: Vec<Point> = b0_pts.iter().map(|&p| ch.eval(p)).collect();
            pushed_sumsets.push(build_signed_sumset_x(&ch.codomain, &pts_i));
        }

        for _ in 0..cfg.pushforward_trials_per_curve {
            let kr = rng_p2b.gen_nonzero(fx.e0.n);
            let r = fx.e0.scalar_mul(kr, fx.g0);
            p2b_trials += 1;

            let in_e0 = !r.inf && e0_sumset_x.contains(&r.x);
            if in_e0 {
                p2b_e0_hits += 1;
            }

            // Check on EVERY non-trivial neighbor E_1..E_{K-1}
            for (ni, ch) in fx.neighbors[1..].iter().enumerate() {
                let ri = ch.eval(r);
                let in_ei = !ri.inf && pushed_sumsets[ni].contains(&ri.x);
                p2b_curve_checks += 1;
                if in_ei {
                    p2b_push_hits += 1;
                }
                if in_ei != in_e0 {
                    p2b_discrepancies += 1;
                }
            }
        }
    }
    assert_eq!(p2b_discrepancies, 0);

    // -------------------------------------------------------------------------
    // Panel 2C: Live Scalar-Blind ECDLP Solves (K in {1,2,4,8} IC + W=16 Rho)
    // -------------------------------------------------------------------------
    #[derive(Clone, Copy)]
    struct IcArmMetrics {
        k: usize,
        union_pairs: usize,
        trials: u64,
        relations: u64,
        fmul_unb: u64,
        ops30_unb: u64,
        fmul_bat: u64,
        ops30_bat: u64,
    }

    #[derive(Clone)]
    struct TargetRow {
        curve_idx: usize,
        bits: u32,
        n: u64,
        m_budget: usize,
        target_idx: usize,
        rho_steps: u64,
        rho_fmul: u64,
        rho_ops30: u64,
        ic_by_k: Vec<IcArmMetrics>,
    }

    let mut target_rows: Vec<TargetRow> = Vec::new();
    let mut total_verified_solves = 0u64;
    let inv_w = cfg.inv_weight_ops30;

    for fx in &fixtures {
        let m_budget = cfg.fb_pairs_by_bits[&fx.bits];
        let fbs: Vec<UnionFactorBase> = cfg
            .k_values
            .iter()
            .map(|&k| {
                UnionFactorBase::build_from_sorted(
                    &fx.e0_canon_pts,
                    &fx.sorted_neighbor_xs,
                    k,
                    m_budget / k,
                )
            })
            .collect();

        for t_idx in 0..cfg.targets_per_curve {
            let k_secret = rng_p2c_tgt.gen_nonzero(fx.e0.n);
            let q = fx.e0.scalar_mul(k_secret, fx.g0);

            let rho = pollard_rho_w16_brent(
                &fx.e0,
                fx.g0,
                q,
                cfg.rho_walk_width,
                &mut rng_p2c_rho,
            );
            assert!(rho.verified && rho.k_recovered == k_secret);
            total_verified_solves += 1;

            let mut ic_by_k = Vec::with_capacity(cfg.k_values.len());
            for fb in &fbs {
                let res = k_curve_union_ic_solve(
                    &fx.e0,
                    &fx.neighbors,
                    fb,
                    fx.g0,
                    q,
                    cfg.relation_margin,
                    &mut rng_p2c_ic,
                );
                assert!(res.verified && res.k_recovered == k_secret);
                total_verified_solves += 1;
                ic_by_k.push(IcArmMetrics {
                    k: res.k,
                    union_pairs: res.union_pairs,
                    trials: res.trials,
                    relations: res.relations,
                    fmul_unb: res.cost_unbatched.fmul,
                    ops30_unb: res.cost_unbatched.ops30(inv_w),
                    fmul_bat: res.cost_batched.fmul,
                    ops30_bat: res.cost_batched.ops30(inv_w),
                });
            }

            target_rows.push(TargetRow {
                curve_idx: fx.idx,
                bits: fx.bits,
                n: fx.e0.n,
                m_budget,
                target_idx: t_idx,
                rho_steps: rho.steps,
                rho_fmul: rho.cost.fmul,
                rho_ops30: rho.cost.ops30(inv_w),
                ic_by_k,
            });
        }
    }

    // Aggregate Panel 2C metrics per K and scaling slopes vs N
    let ns_f64: Vec<f64> = target_rows.iter().map(|r| r.n as f64).collect();
    let rho_ops_vec: Vec<f64> = target_rows.iter().map(|r| r.rho_ops30 as f64).collect();
    let (rho_slope, rho_ci_lo, rho_ci_hi) = ols_log2_slope(&ns_f64, &rho_ops_vec);

    struct KSummary {
        k: usize,
        mean_union_frac: f64,
        yield_ratio_vs_k1: f64,
        fmul_unb_ratio_vs_k1: f64,
        ops30_unb_ratio_vs_k1: f64,
        fmul_bat_ratio_vs_k1: f64,
        ops30_bat_ratio_vs_k1: f64,
        ops30_unb_ratio_vs_rho_18b: f64,
        ops30_bat_ratio_vs_rho_18b: f64,
        slope_unb: f64,
        ci_lo_unb: f64,
        ci_hi_unb: f64,
        slope_bat: f64,
        ci_lo_bat: f64,
        ci_hi_bat: f64,
    }

    let mut k_summaries = Vec::new();
    for (ki, &k) in cfg.k_values.iter().enumerate() {
        let mut union_frac_sum = 0.0;
        let mut yield_ratio_sum = 0.0;
        let mut fmul_unb_r_sum = 0.0;
        let mut ops30_unb_r_sum = 0.0;
        let mut fmul_bat_r_sum = 0.0;
        let mut ops30_bat_r_sum = 0.0;
        let mut ops_unb_vec = Vec::with_capacity(target_rows.len());
        let mut ops_bat_vec = Vec::with_capacity(target_rows.len());
        let mut r18_unb_sum = 0.0;
        let mut r18_bat_sum = 0.0;
        let mut r18_cnt = 0usize;

        for row in &target_rows {
            let k1 = row.ic_by_k[0];
            let kk = row.ic_by_k[ki];
            let y1 = (k1.relations as f64) / (k1.trials as f64);
            let yk = (kk.relations as f64) / (kk.trials as f64);
            union_frac_sum += (kk.union_pairs as f64) / (row.m_budget as f64);
            yield_ratio_sum += yk / y1;
            fmul_unb_r_sum += (kk.fmul_unb as f64) / (k1.fmul_unb as f64);
            ops30_unb_r_sum += (kk.ops30_unb as f64) / (k1.ops30_unb as f64);
            fmul_bat_r_sum += (kk.fmul_bat as f64) / (k1.fmul_bat as f64);
            ops30_bat_r_sum += (kk.ops30_bat as f64) / (k1.ops30_bat as f64);
            ops_unb_vec.push(kk.ops30_unb as f64);
            ops_bat_vec.push(kk.ops30_bat as f64);
            if row.bits == 18 {
                r18_unb_sum += (kk.ops30_unb as f64) / (row.rho_ops30 as f64);
                r18_bat_sum += (kk.ops30_bat as f64) / (row.rho_ops30 as f64);
                r18_cnt += 1;
            }
        }
        let m = target_rows.len() as f64;
        let (su, clo_u, chi_u) = ols_log2_slope(&ns_f64, &ops_unb_vec);
        let (sb, clo_b, chi_b) = ols_log2_slope(&ns_f64, &ops_bat_vec);
        k_summaries.push(KSummary {
            k,
            mean_union_frac: union_frac_sum / m,
            yield_ratio_vs_k1: yield_ratio_sum / m,
            fmul_unb_ratio_vs_k1: fmul_unb_r_sum / m,
            ops30_unb_ratio_vs_k1: ops30_unb_r_sum / m,
            fmul_bat_ratio_vs_k1: fmul_bat_r_sum / m,
            ops30_bat_ratio_vs_k1: ops30_bat_r_sum / m,
            ops30_unb_ratio_vs_rho_18b: r18_unb_sum / (r18_cnt as f64),
            ops30_bat_ratio_vs_rho_18b: r18_bat_sum / (r18_cnt as f64),
            slope_unb: su,
            ci_lo_unb: clo_u,
            ci_hi_unb: chi_u,
            slope_bat: sb,
            ci_lo_bat: clo_b,
            ci_hi_bat: chi_b,
        });
    }

    // -------------------------------------------------------------------------
    // Panel 3: Live msolve 0.11.0 Cross-Curve S_3 Coupling
    // -------------------------------------------------------------------------
    let p3_records: Vec<Panel3Record> = run_panel3_msolve(
        &cfg.panel3_primes,
        &cfg.panel3_degrees,
        cfg.panel3_fb_size,
        cfg.panel3_targets_per_pair,
        cfg.panel3_timeout_s,
        &mut rng_p3_c,
        &mut rng_p3_t,
    );
    let p3_total = p3_records.len();
    let p3_parity_pass = p3_records
        .iter()
        .filter(|r| r.solution_set_exact_parity)
        .count();
    let p3_gb_proj_pass = p3_records
        .iter()
        .filter(|r| r.x_projection_gb_identical)
        .count();
    let p3_planted_pass = p3_records.iter().filter(|r| r.planted_root_found).count();
    assert_eq!(p3_parity_pass, p3_total);
    assert_eq!(p3_planted_pass, p3_total);

    let mean_blowup_deg3: f64 = {
        let v: Vec<f64> = p3_records
            .iter()
            .filter(|r| r.ell == 3)
            .map(|r| r.cell_blowup_ratio)
            .collect();
        v.iter().sum::<f64>() / (v.len() as f64)
    };
    let mean_blowup_deg5: f64 = {
        let v: Vec<f64> = p3_records
            .iter()
            .filter(|r| r.ell == 5)
            .map(|r| r.cell_blowup_ratio)
            .collect();
        v.iter().sum::<f64>() / (v.len() as f64)
    };
    let min_blowup_all = p3_records
        .iter()
        .map(|r| r.cell_blowup_ratio)
        .fold(f64::INFINITY, f64::min);
    let max_blowup_all = p3_records
        .iter()
        .map(|r| r.cell_blowup_ratio)
        .fold(0.0f64, f64::max);

    let total_wall_s = t_start.elapsed().as_secs_f64();

    // -------------------------------------------------------------------------
    // Emit structured JSON results
    // -------------------------------------------------------------------------
    let mut js = String::with_capacity(1 << 16);
    js.push_str("{\n");
    js.push_str("  \"study_id\": \"PRIME-ISOGENY-UNION-FACTORBASE-20261225\",\n");
    js.push_str(&format!("  \"master_seed\": {},\n", cfg.master_seed));
    js.push_str(&format!("  \"wall_s\": {},\n", fmt_f64(total_wall_s)));
    js.push_str(&format!("  \"curve_count\": {},\n", fixtures.len()));

    // Panel 1
    js.push_str("  \"panel1_summary\": {\n");
    js.push_str(&format!("    \"isogenies_tested\": {p1a_isogenies_tested},\n"));
    js.push_str(&format!("    \"pairs_tested\": {p1a_pairs_tested},\n"));
    js.push_str(&format!("    \"on_curve_pass\": {p1a_on_curve_pass},\n"));
    js.push_str(&format!("    \"homomorphism_pass\": {p1a_hom_pass},\n"));
    js.push_str(&format!("    \"dual_isogeny_pass\": {p1a_dual_pass},\n"));
    js.push_str(&format!(
        "    \"exact_isomorphism_rate\": {},\n",
        fmt_f64((p1a_hom_pass as f64) / (p1a_pairs_tested as f64))
    ));
    js.push_str("    \"by_degree\": {\n");
    for (idx, (&ell, &(tot, hom, dual))) in p1a_by_deg.iter().enumerate() {
        let comma = if idx + 1 < p1a_by_deg.len() { "," } else { "" };
        js.push_str(&format!(
            "      \"{ell}\": {{\"pairs\": {tot}, \"hom_pass\": {hom}, \"dual_pass\": {dual}}}{comma}\n"
        ));
    }
    js.push_str("    },\n");
    js.push_str(&format!("    \"control1b_planted_total\": {p1b_total_planted},\n"));
    js.push_str(&format!("    \"control1b_weak_recovered\": {p1b_weak_recovered},\n"));
    js.push_str(&format!(
        "    \"control1b_weak_recovery_rate\": {},\n",
        fmt_f64((p1b_weak_recovered as f64) / (p1b_total_planted as f64))
    ));
    js.push_str(&format!("    \"control1b_direct_e0_hits\": {p1b_direct_e0_hits},\n"));
    js.push_str(&format!(
        "    \"control1b_direct_e0_rate\": {}\n",
        fmt_f64((p1b_direct_e0_hits as f64) / (p1b_total_planted as f64))
    ));
    js.push_str("  },\n");

    // Panel 2A
    js.push_str("  \"panel2a_overlap\": {\n");
    js.push_str(&format!("    \"total_unordered_pairs\": {p2a_total_pairs},\n"));
    js.push_str(&format!("    \"observed_overlap_sum\": {},\n", fmt_f64(p2a_obs_sum)));
    js.push_str(&format!("    \"expected_hypergeom_sum\": {},\n", fmt_f64(p2a_exp_sum)));
    js.push_str(&format!("    \"obs_over_exp_ratio\": {},\n", fmt_f64(p2a_ratio)));
    js.push_str(&format!("    \"pooled_z\": {},\n", fmt_f64(p2a_pooled_z)));
    js.push_str(&format!("    \"max_abs_pair_z\": {},\n", fmt_f64(p2a_max_abs_z)));
    js.push_str(&format!("    \"mean_z_squared\": {},\n", fmt_f64(p2a_mean_z_sq)));
    js.push_str(&format!("    \"full_m_observed_overlap_sum\": {},\n", fmt_f64(p2a_full_obs_sum)));
    js.push_str(&format!("    \"full_m_expected_hypergeom_sum\": {},\n", fmt_f64(p2a_full_exp_sum)));
    js.push_str(&format!("    \"full_m_obs_over_exp_ratio\": {},\n", fmt_f64(p2a_full_ratio)));
    js.push_str(&format!("    \"full_m_pooled_z\": {},\n", fmt_f64(p2a_full_pooled_z)));
    js.push_str("    \"per_curve\": [\n");
    for (idx, &(cidx, bits, n, l_each, obs, exp, cz)) in p2a_curve_summaries.iter().enumerate() {
        let comma = if idx + 1 < p2a_curve_summaries.len() { "," } else { "" };
        js.push_str(&format!(
            "      {{\"curve_idx\": {cidx}, \"bits\": {bits}, \"n\": {n}, \"l_each\": {l_each}, \"obs\": {}, \"exp\": {}, \"z\": {}}}{comma}\n",
            fmt_f64(obs), fmt_f64(exp), fmt_f64(cz)
        ));
    }
    js.push_str("    ]\n");
    js.push_str("  },\n");

    // Panel 2B
    js.push_str("  \"panel2b_pushforward\": {\n");
    js.push_str(&format!("    \"trials\": {p2b_trials},\n"));
    js.push_str(&format!("    \"curve_point_checks\": {p2b_curve_checks},\n"));
    js.push_str(&format!("    \"e0_relation_hits\": {p2b_e0_hits},\n"));
    js.push_str(&format!("    \"pushed_relation_hits\": {p2b_push_hits},\n"));
    js.push_str(&format!("    \"discrepancies\": {p2b_discrepancies},\n"));
    js.push_str(&format!(
        "    \"exact_parity_rate\": {}\n",
        fmt_f64(1.0 - (p2b_discrepancies as f64) / (p2b_curve_checks as f64))
    ));
    js.push_str("  },\n");

    // Panel 2C
    js.push_str("  \"panel2c_ic_vs_rho\": {\n");
    js.push_str(&format!("    \"targets_total\": {},\n", target_rows.len()));
    js.push_str(&format!("    \"verified_solves_total\": {total_verified_solves},\n"));
    js.push_str(&format!("    \"rho_ops30_slope\": {},\n", fmt_f64(rho_slope)));
    js.push_str(&format!("    \"rho_ops30_ci95_lo\": {},\n", fmt_f64(rho_ci_lo)));
    js.push_str(&format!("    \"rho_ops30_ci95_hi\": {},\n", fmt_f64(rho_ci_hi)));
    js.push_str("    \"k_summaries\": [\n");
    for (idx, ks) in k_summaries.iter().enumerate() {
        let comma = if idx + 1 < k_summaries.len() { "," } else { "" };
        js.push_str(&format!(
            "      {{\"k\": {}, \"mean_union_frac\": {}, \"yield_ratio_vs_k1\": {}, \"fmul_unb_ratio_vs_k1\": {}, \"ops30_unb_ratio_vs_k1\": {}, \"fmul_bat_ratio_vs_k1\": {}, \"ops30_bat_ratio_vs_k1\": {}, \"ops30_unb_ratio_vs_rho_18b\": {}, \"ops30_bat_ratio_vs_rho_18b\": {}, \"slope_unb\": {}, \"ci95_lo_unb\": {}, \"ci95_hi_unb\": {}, \"slope_bat\": {}, \"ci95_lo_bat\": {}, \"ci95_hi_bat\": {}}}{comma}\n",
            ks.k,
            fmt_f64(ks.mean_union_frac),
            fmt_f64(ks.yield_ratio_vs_k1),
            fmt_f64(ks.fmul_unb_ratio_vs_k1),
            fmt_f64(ks.ops30_unb_ratio_vs_k1),
            fmt_f64(ks.fmul_bat_ratio_vs_k1),
            fmt_f64(ks.ops30_bat_ratio_vs_k1),
            fmt_f64(ks.ops30_unb_ratio_vs_rho_18b),
            fmt_f64(ks.ops30_bat_ratio_vs_rho_18b),
            fmt_f64(ks.slope_unb),
            fmt_f64(ks.ci_lo_unb),
            fmt_f64(ks.ci_hi_unb),
            fmt_f64(ks.slope_bat),
            fmt_f64(ks.ci_lo_bat),
            fmt_f64(ks.ci_hi_bat),
        ));
    }
    js.push_str("    ],\n");
    js.push_str("    \"records\": [\n");
    for (idx, r) in target_rows.iter().enumerate() {
        let comma = if idx + 1 < target_rows.len() { "," } else { "" };
        let k_arr: Vec<String> = r
            .ic_by_k
            .iter()
            .map(|a| {
                format!("{{\"k\": {}, \"union_pairs\": {}, \"trials\": {}, \"relations\": {}, \"fmul_unb\": {}, \"ops30_unb\": {}, \"fmul_bat\": {}, \"ops30_bat\": {}}}", a.k, a.union_pairs, a.trials, a.relations, a.fmul_unb, a.ops30_unb, a.fmul_bat, a.ops30_bat)
            })
            .collect();
        js.push_str(&format!(
            "      {{\"curve_idx\": {}, \"bits\": {}, \"n\": {}, \"m_budget\": {}, \"target_idx\": {}, \"rho_steps\": {}, \"rho_fmul\": {}, \"rho_ops30\": {}, \"arms\": [{}]}}{comma}\n",
            r.curve_idx, r.bits, r.n, r.m_budget, r.target_idx, r.rho_steps, r.rho_fmul, r.rho_ops30,
            k_arr.join(", ")
        ));
    }
    js.push_str("    ]\n");
    js.push_str("  },\n");

    // Panel 3
    js.push_str("  \"panel3_msolve\": {\n");
    js.push_str(&format!("    \"instances_total\": {p3_total},\n"));
    js.push_str(&format!("    \"solution_set_parity_pass\": {p3_parity_pass},\n"));
    js.push_str(&format!("    \"x_projection_gb_identical_pass\": {p3_gb_proj_pass},\n"));
    js.push_str(&format!("    \"planted_root_found_pass\": {p3_planted_pass},\n"));
    js.push_str(&format!("    \"mean_cell_blowup_deg3\": {},\n", fmt_f64(mean_blowup_deg3)));
    js.push_str(&format!("    \"mean_cell_blowup_deg5\": {},\n", fmt_f64(mean_blowup_deg5)));
    js.push_str(&format!("    \"min_cell_blowup\": {},\n", fmt_f64(min_blowup_all)));
    js.push_str(&format!("    \"max_cell_blowup\": {},\n", fmt_f64(max_blowup_all)));
    js.push_str("    \"records\": [\n");
    for (idx, r) in p3_records.iter().enumerate() {
        let comma = if idx + 1 < p3_records.len() { "," } else { "" };
        js.push_str(&format!(
            "      {{\"p\": {}, \"n\": {}, \"ell\": {}, \"target_idx\": {}, \"a0\": {}, \"b0\": {}, \"a1\": {}, \"b1\": {}, \"x_q0\": {}, \"x_q1\": {}, \"fb_size\": {}, \"direct_roots\": {}, \"coupled_roots\": {}, \"exact_parity\": {}, \"x_proj_gb_identical\": {}, \"planted_found\": {}, \"direct_rows\": {}, \"direct_cols\": {}, \"direct_cells\": {}, \"direct_rows_reduced\": {}, \"direct_wall_s\": {}, \"coupled_rows\": {}, \"coupled_cols\": {}, \"coupled_cells\": {}, \"coupled_rows_reduced\": {}, \"coupled_wall_s\": {}, \"cell_blowup_ratio\": {}, \"rows_reduced_ratio\": {}}}{comma}\n",
            r.p, r.n, r.ell, r.target_idx, r.a0, r.b0, r.a1, r.b1, r.x_q0, r.x_q1, r.fb_size,
            r.direct_roots_count, r.coupled_roots_count,
            r.solution_set_exact_parity, r.x_projection_gb_identical, r.planted_root_found,
            r.direct.max_rows, r.direct.max_cols, r.direct.max_cells, r.direct.rows_reduced, fmt_f64(r.direct.wall_s),
            r.coupled.max_rows, r.coupled.max_cols, r.coupled.max_cells, r.coupled.rows_reduced, fmt_f64(r.coupled.wall_s),
            fmt_f64(r.cell_blowup_ratio), fmt_f64(r.rows_reduced_ratio)
        ));
    }
    js.push_str("    ]\n");
    js.push_str("  }\n");
    js.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed creating output dir");
    }
    fs::write(&out_path, js).expect("failed writing results JSON");

    println!(
        "Wave 58D complete in {:.3}s: P1A={}/{} P1B={}/{} (E0={}) P2A_Z={:+.3} P2B_disc={} P2C_solves={} P3_parity={}/{} (deg3={:.2}x deg5={:.2}x)",
        total_wall_s,
        p1a_hom_pass, p1a_pairs_tested,
        p1b_weak_recovered, p1b_total_planted, p1b_direct_e0_hits,
        p2a_pooled_z,
        p2b_discrepancies,
        total_verified_solves,
        p3_parity_pass, p3_total,
        mean_blowup_deg3, mean_blowup_deg5
    );
}
