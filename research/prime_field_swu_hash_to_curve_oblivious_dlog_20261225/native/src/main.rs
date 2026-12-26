#![forbid(unsafe_code)]

mod ec;
mod panels;
mod prng;
mod swu;

use panels::{
    run_panel1_and_panel2, run_panel3a, run_panel3b, run_panel4, Panel1Report, Panel2Report,
    Panel3AReport, Panel3BReport, Panel4Report,
};
use prng::SeedsConfig;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_json_results(
    cfg: &SeedsConfig,
    p1: &Panel1Report,
    p2: &Panel2Report,
    p3a: &Panel3AReport,
    p3b: &Panel3BReport,
    p4: &Panel4Report,
    total_wall_ms: f64,
) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{}\",\n", cfg.study_id));
    s.push_str(&format!("  \"experiment_id\": \"{}\",\n", cfg.experiment_id));
    s.push_str(&format!("  \"master_seed\": {},\n", cfg.master_seed));
    s.push_str(&format!("  \"total_wall_ms\": {:.3},\n", total_wall_ms));

    // Panel 1 summary
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p1.curves.len()));
    s.push_str(&format!("    \"total_evals\": {},\n", p1.total_evals));
    s.push_str(&format!("    \"total_on_curve_ok\": {},\n", p1.total_on_curve_ok));
    s.push_str(&format!("    \"total_roundtrip_ok\": {},\n", p1.total_roundtrip_ok));
    s.push_str(&format!("    \"total_rec_sound_ok\": {},\n", p1.total_rec_sound_ok));
    s.push_str(&format!("    \"max_fiber_global\": {},\n", p1.max_fiber_global));
    s.push_str(&format!("    \"total_fibers_gt4\": {},\n", p1.total_fibers_gt4));
    s.push_str(&format!("    \"fwd_ops_ols\": {:.6},\n", p1.fwd_ops_ols));
    s.push_str(&format!("    \"inv_ops_ols\": {:.6},\n", p1.inv_ops_ols));
    s.push_str(&format!("    \"wall_ms\": {:.3}\n", p1.wall_ms));
    s.push_str("  },\n");

    // Panel 1 curves
    s.push_str("  \"panel1_curves\": [\n");
    for (i, c) in p1.curves.iter().enumerate() {
        let comma = if i + 1 < p1.curves.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"z\": {}, \"evals\": {}, \"on_curve_ok\": {}, \"roundtrip_ok\": {}, \"all_rec_sound_ok\": {}, \"max_fiber\": {}, \"fibers_gt4\": {}, \"mean_fwd_ops\": {:.4}, \"mean_inv_ops\": {:.4}, \"mean_fiber\": {:.4}}}{}\n",
            c.idx, c.bits, c.p, c.a, c.b, c.n, c.z, c.evals, c.on_curve_ok, c.roundtrip_ok,
            c.all_rec_sound_ok, c.max_fiber, c.fibers_gt4, c.mean_fwd_ops, c.mean_inv_ops, c.mean_fiber, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 summary
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p2.total_curves));
    s.push_str(&format!("    \"total_dlog_recovered\": {},\n", p2.total_dlog_recovered));
    s.push_str(&format!("    \"trapdoor_ops_ols\": {:.6},\n", p2.trapdoor_ops_ols));
    s.push_str(&format!("    \"total_pedersen_trials\": {},\n", p2.total_pedersen_trials));
    s.push_str(&format!(
        "    \"total_pedersen_equivocations_ok\": {},\n",
        p2.total_pedersen_equivocations_ok
    ));
    s.push_str(&format!(
        "    \"total_pedersen_extractions_ok\": {},\n",
        p2.total_pedersen_extractions_ok
    ));
    s.push_str(&format!("    \"wall_ms\": {:.3}\n", p2.wall_ms));
    s.push_str("  },\n");

    s.push_str("  \"panel2_curves\": [\n");
    for (i, c) in p2.curves.iter().enumerate() {
        let comma = if i + 1 < p2.curves.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"dlog_recovered\": {}, \"trapdoor_scalar_ops\": {}, \"pedersen_trials\": {}, \"pedersen_equivocations_ok\": {}, \"pedersen_extractions_ok\": {}}}{}\n",
            c.idx, c.bits, c.p, c.n, c.dlog_recovered, c.trapdoor_scalar_ops, c.pedersen_trials,
            c.pedersen_equivocations_ok, c.pedersen_extractions_ok, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3A summary
    s.push_str("  \"panel3a_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3a.total_curves));
    s.push_str(&format!("    \"total_targets\": {},\n", p3a.total_targets));
    s.push_str(&format!("    \"curves_leaked\": {},\n", p3a.curves_leaked));
    s.push_str(&format!("    \"leakage_z_gate\": {:.4},\n", p3a.leakage_z_gate));
    s.push_str(&format!("    \"pooled_mean_auc\": {:.6},\n", p3a.pooled_mean_auc));
    s.push_str(&format!("    \"pooled_mean_mi_bc\": {:.6},\n", p3a.pooled_mean_mi_bc));
    s.push_str(&format!("    \"pooled_mean_abs_r\": {:.6},\n", p3a.pooled_mean_abs_r));
    s.push_str(&format!("    \"global_max_abs_z\": {:.6},\n", p3a.global_max_abs_z));
    s.push_str(&format!("    \"mean_hit_rate\": {:.6},\n", p3a.mean_hit_rate));
    s.push_str(&format!("    \"mean_shift_c\": {:.6},\n", p3a.mean_shift_c));
    s.push_str(&format!("    \"wall_ms\": {:.3}\n", p3a.wall_ms));
    s.push_str("  },\n");

    s.push_str("  \"panel3a_curves\": [\n");
    for (i, c) in p3a.curves.iter().enumerate() {
        let comma = if i + 1 < p3a.curves.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"z\": {}, \"targets\": {}, \"hit_rate\": {:.6}, \"mean_shift_c\": {:.4}, \"max_abs_z\": {:.4}, \"leaked\": {}, \"invariants\": [",
            c.idx, c.bits, c.p, c.n, c.z, c.targets, c.hit_rate, c.mean_shift_c, c.max_abs_z, c.leaked
        ));
        for (j, inv) in c.invariants.iter().enumerate() {
            let ic = if j + 1 < c.invariants.len() { ", " } else { "" };
            s.push_str(&format!(
                "{{\"name\": \"{}\", \"auc_lsb\": {:.5}, \"auc_msb\": {:.5}, \"mi_bc_bits\": {:.6}, \"pearson_r\": {:.5}, \"z_pearson\": {:.4}, \"max_abs_z\": {:.4}}}{}",
                inv.name, inv.auc_lsb, inv.auc_msb, inv.mi_bc_bits, inv.pearson_r, inv.z_pearson, inv.max_abs_z, ic
            ));
        }
        s.push_str(&format!("]}}{}\n", comma));
    }
    s.push_str("  ],\n");

    // Panel 3B summary
    s.push_str("  \"panel3b_summary\": {\n");
    s.push_str(&format!("    \"total_small_curves\": {},\n", p3b.small_curves.len()));
    s.push_str(&format!("    \"total_small_fibers_gt4\": {},\n", p3b.total_small_fibers_gt4));
    s.push_str(&format!("    \"small_all_inv_match\": {},\n", p3b.small_all_inv_match));
    s.push_str(&format!("    \"mean_image_coverage\": {:.6},\n", p3b.mean_image_coverage));
    s.push_str(&format!("    \"min_image_coverage\": {:.6},\n", p3b.min_image_coverage));
    s.push_str(&format!("    \"max_image_coverage\": {:.6},\n", p3b.max_image_coverage));
    s.push_str(&format!("    \"mean_two_call_coverage\": {:.6},\n", p3b.mean_two_call_coverage));
    s.push_str(&format!("    \"mean_two_call_tvd\": {:.6},\n", p3b.mean_two_call_tvd));
    s.push_str(&format!(
        "    \"mean_two_call_tvd_sqrt_p\": {:.6},\n",
        p3b.mean_two_call_tvd_sqrt_p
    ));
    s.push_str(&format!(
        "    \"mean_two_call_1n_chi2_red\": {:.6},\n",
        p3b.mean_two_call_1n_chi2_red
    ));
    s.push_str(&format!(
        "    \"mean_two_call_sample_chi2_red\": {:.6},\n",
        p3b.mean_two_call_sample_chi2_red
    ));
    s.push_str(&format!("    \"mean_add_hom_rate\": {:.6},\n", p3b.mean_add_hom_rate));
    s.push_str(&format!("    \"mean_mul_hom_rate\": {:.6},\n", p3b.mean_mul_hom_rate));
    s.push_str(&format!("    \"total_cold_curves\": {},\n", p3b.cold_curves.len()));
    s.push_str(&format!("    \"cold_dlog_breaks\": {},\n", p3b.cold_dlog_breaks));
    s.push_str(&format!("    \"cold_pedersen_breaks\": {},\n", p3b.cold_pedersen_breaks));
    s.push_str(&format!("    \"wall_ms\": {:.3}\n", p3b.wall_ms));
    s.push_str("  },\n");

    s.push_str("  \"panel3b_small_curves\": [\n");
    for (i, c) in p3b.small_curves.iter().enumerate() {
        let comma = if i + 1 < p3b.small_curves.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"p\": {}, \"n\": {}, \"z\": {}, \"fiber_hist\": [{}, {}, {}, {}, {}], \"fibers_gt4\": {}, \"inv_match_all\": {}, \"image_coverage\": {:.6}, \"two_call_exact_coverage\": {:.6}, \"two_call_exact_tvd\": {:.6}, \"two_call_exact_chi2_red\": {:.4}, \"two_call_1n_chi2_red\": {:.4}, \"two_call_sample_chi2_red\": {:.4}, \"add_hom_rate\": {:.6}, \"mul_hom_rate\": {:.6}}}{}\n",
            c.idx, c.p, c.n, c.z, c.fiber_hist[0], c.fiber_hist[1], c.fiber_hist[2], c.fiber_hist[3], c.fiber_hist[4],
            c.fibers_gt4, c.inv_match_all, c.image_coverage, c.two_call_exact_coverage, c.two_call_exact_tvd,
            c.two_call_exact_chi2_red, c.two_call_1n_chi2_red, c.two_call_sample_chi2_red, c.add_hom_rate, c.mul_hom_rate, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3b_cold_curves\": [\n");
    for (i, c) in p3b.cold_curves.iter().enumerate() {
        let comma = if i + 1 < p3b.cold_curves.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"probes\": {}, \"dlog_broken\": {}, \"pedersen_broken\": {}}}{}\n",
            c.idx, c.bits, c.p, c.n, c.probes, c.dlog_broken, c.pedersen_broken, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 4 summary
    s.push_str("  \"panel4_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p4.curves.len()));
    s.push_str(&format!("    \"total_rho_targets\": {},\n", p4.total_rho_targets));
    s.push_str(&format!("    \"total_rho_verified\": {},\n", p4.total_rho_verified));
    s.push_str(&format!("    \"rho_ops_ols\": {:.6},\n", p4.rho_ops_ols));
    s.push_str(&format!("    \"rho_walk_width\": {},\n", p4.rho_walk_width));
    s.push_str(&format!("    \"trapdoor_control_solves\": {},\n", p4.trapdoor_control_solves));
    s.push_str(&format!("    \"trapdoor_cold_solves\": {},\n", p4.trapdoor_cold_solves));
    s.push_str(&format!("    \"swu_inv_cold_solves\": {},\n", p4.swu_inv_cold_solves));
    s.push_str(&format!("    \"wall_ms\": {:.3}\n", p4.wall_ms));
    s.push_str("  },\n");

    s.push_str("  \"panel4_curves\": [\n");
    for (i, c) in p4.curves.iter().enumerate() {
        let comma = if i + 1 < p4.curves.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"rho_targets\": {}, \"rho_verified\": {}, \"rho_mean_ops\": {:.4}, \"rho_mean_restarts\": {:.4}, \"trapdoor_cold_solves\": {}, \"swu_inv_cold_solves\": {}}}{}\n",
            c.idx, c.bits, c.p, c.n, c.rho_targets, c.rho_verified, c.rho_mean_ops, c.rho_mean_restarts,
            c.trapdoor_cold_solves, c.swu_inv_cold_solves, comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned().unwrap_or_default();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned().unwrap_or_default();
            }
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("usage: prime_swu_oblivious_dlog --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let t_all = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = SeedsConfig::parse(&seeds_txt).expect("parse SEEDS.json");

    let (_p1_curves, p1, p2) = run_panel1_and_panel2(&cfg);
    let (cold_curves, p3a) = run_panel3a(&cfg);
    let p3b = run_panel3b(&cfg, &cold_curves);
    let p4 = run_panel4(&cfg, &cold_curves, p2.total_dlog_recovered, p3b.cold_dlog_breaks);

    let total_wall_ms = t_all.elapsed().as_secs_f64() * 1000.0;
    let json = fmt_json_results(&cfg, &p1, &p2, &p3a, &p3b, &p4, total_wall_ms);

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, &json).expect("write results.json");

    println!(
        "EXP-PHRO-001 complete in {:.1} ms | P1: {}/{} on-curve, {}/{} round-trip, max_fiber={}, fwd_ols={:.4}, inv_ols={:.4}",
        total_wall_ms, p1.total_on_curve_ok, p1.total_evals, p1.total_roundtrip_ok, p1.total_evals,
        p1.max_fiber_global, p1.fwd_ops_ols, p1.inv_ops_ols
    );
    println!(
        "  P2: {}/{} trapdoor O(1) (ols={:.4}), {}/{} Pedersen equiv, {}/{} extractions",
        p2.total_dlog_recovered, p2.total_curves, p2.trapdoor_ops_ols,
        p2.total_pedersen_equivocations_ok, p2.total_pedersen_trials,
        p2.total_pedersen_extractions_ok, p2.total_pedersen_trials
    );
    println!(
        "  P3A: {}/{} cold leaked (max|Z|={:.3}, mean_AUC={:.4}, mean_MI={:.5} bits, mean_|r|={:.4})",
        p3a.curves_leaked, p3a.total_curves, p3a.global_max_abs_z,
        p3a.pooled_mean_auc, p3a.pooled_mean_mi_bc, p3a.pooled_mean_abs_r
    );
    println!(
        "  P3B: 16 small curves cov={:.4} (gt4={}), 2-call cov={:.4}, TVD={:.4} (TVD*sqrt(p)={:.3}), chi2_1N={:.3}, chi2_16N={:.3}, cold breaks={}/{} dlog, {}/{} Ped",
        p3b.mean_image_coverage, p3b.total_small_fibers_gt4, p3b.mean_two_call_coverage,
        p3b.mean_two_call_tvd, p3b.mean_two_call_tvd_sqrt_p, p3b.mean_two_call_1n_chi2_red,
        p3b.mean_two_call_sample_chi2_red,
        p3b.cold_dlog_breaks, p3b.cold_curves.len(), p3b.cold_pedersen_breaks, p3b.cold_curves.len()
    );
    println!(
        "  P4: W={} rho {}/{} verified (ols={:.4}) | trapdoor cold={}/{} | SWU^-1 cold={}/{}",
        p4.rho_walk_width, p4.total_rho_verified, p4.total_rho_targets, p4.rho_ops_ols,
        p4.trapdoor_cold_solves, p4.curves.len(), p4.swu_inv_cold_solves, p4.curves.len()
    );
}

#[cfg(test)]
mod tests {
    use crate::ec::{
        add_mod, generate_prime_order_curve, generate_small_prime_order_curves, inv_mod, mul_mod,
        negation_pollard_rho, sub_mod, Point,
    };
    use crate::prng::SplitMix64;
    use crate::swu::{swu_inv, swu_map};

    #[test]
    fn test_swu_forward_inverse_exhaustive_small_curves() {
        let mut rng = SplitMix64::new(424242);
        let curves = generate_small_prime_order_curves(4, 151, 271, &mut rng);
        for curve in curves {
            for u in 0..curve.p {
                let ev = swu_map(&curve, u);
                assert!(curve.is_on_curve(ev.point), "SWU(u) must lie on E(F_p)");
                // Check odd symmetry SWU(-u) == -SWU(u) for u != 0
                if u != 0 {
                    let ev_neg = swu_map(&curve, curve.p - u);
                    assert_eq!(ev_neg.point, curve.neg(ev.point), "SWU(-u) == -SWU(u)");
                }
                let inv = swu_inv(&curve, ev.point);
                assert!(inv.preimages.contains(&u), "u must be in SWU^-1(SWU(u))");
                assert!(inv.preimages.len() <= 4, "fiber must be <= 4");
                for &ur in &inv.preimages {
                    assert_eq!(swu_map(&curve, ur).point, ev.point);
                }
            }
        }
    }

    #[test]
    fn test_swu_polynomial_identity_direct() {
        let mut rng = SplitMix64::new(1337);
        let curve = generate_prime_order_curve(14, &mut rng);
        let a_inv = inv_mod(curve.a, curve.p).unwrap();
        let neg_b_a = mul_mod(curve.p - curve.b, a_inv, curve.p);
        for u in 1..200u64 {
            let t = mul_mod(curve.z, mul_mod(u, u, curve.p), curve.p);
            let tv2 = add_mod(mul_mod(t, t, curve.p), t, curve.p);
            if tv2 == 0 {
                continue;
            }
            let x1 = mul_mod(neg_b_a, add_mod(1, inv_mod(tv2, curve.p).unwrap(), curve.p), curve.p);
            let x2 = mul_mod(t, x1, curve.p);
            let gx1 = curve.eval_g(x1);
            let gx2 = curve.eval_g(x2);
            let t3 = mul_mod(mul_mod(t, t, curve.p), t, curve.p);
            assert_eq!(gx2, mul_mod(t3, gx1, curve.p), "g(x2) == (Z*u^2)^3 * g(x1)");
        }
    }

    #[test]
    fn test_pedersen_equivocation_and_extraction() {
        let mut rng = SplitMix64::new(990011);
        let curve = generate_prime_order_curve(14, &mut rng);
        let t = rng.gen_range_inclusive(1, curve.n - 1);
        let h = curve.scalar_mul(t, curve.g);
        let m1 = 123 % curve.n;
        let r1 = 456 % curve.n;
        let m2 = 789 % curve.n;
        let t_inv = inv_mod(t, curve.n).unwrap();
        let r2 = add_mod(r1, mul_mod(sub_mod(m1, m2, curve.n), t_inv, curve.n), curve.n);
        let c1 = curve.add(curve.scalar_mul(m1, curve.g), curve.scalar_mul(r1, h));
        let c2 = curve.add(curve.scalar_mul(m2, curve.g), curve.scalar_mul(r2, h));
        assert_eq!(c1, c2);
        let t_ext = mul_mod(
            sub_mod(m1, m2, curve.n),
            inv_mod(sub_mod(r2, r1, curve.n), curve.n).unwrap(),
            curve.n,
        );
        assert_eq!(t_ext, t);
    }

    #[test]
    fn test_negation_pollard_rho_cold_swu_target() {
        let mut rng = SplitMix64::new(777888);
        let curve = generate_prime_order_curve(14, &mut rng);
        let target = swu_map(&curve, 42).point;
        assert_ne!(target, Point::Inf);
        let res = negation_pollard_rho(&curve, target, 16, &mut rng);
        assert!(res.verified);
        assert_eq!(curve.scalar_mul(res.recovered_k, curve.g), target);
    }
}
