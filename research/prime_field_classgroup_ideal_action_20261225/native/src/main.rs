#![forbid(unsafe_code)]

mod bridges;
mod ec;
mod isogeny;
mod qform;
mod rng;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use bridges::{generate_b2_curves, run_bridge_b1, run_bridge_b2, run_bridge_b3};
use qform::run_panel1;
use rng::{fmt_f64, OlsFit, SeedConfig};

fn ols_json(f: &OlsFit) -> String {
    format!(
        "{{\"slope\":{},\"intercept\":{},\"ci95_low\":{},\"ci95_high\":{},\"r2\":{},\"n\":{}}}",
        fmt_f64(f.slope),
        fmt_f64(f.intercept),
        fmt_f64(f.ci95_low),
        fmt_f64(f.ci95_high),
        fmt_f64(f.r2),
        f.n
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds <path>");
    assert!(!out_path.is_empty(), "missing --out <path>");

    let total_t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedConfig::parse(&seeds_text);

    let t1 = Instant::now();
    let p1 = run_panel1(&cfg);
    let p1_ms = t1.elapsed().as_millis();

    let t_b1 = Instant::now();
    let b1 = run_bridge_b1(&cfg);
    let b1_ms = t_b1.elapsed().as_millis();

    let t_b2 = Instant::now();
    let b2_curves = generate_b2_curves(&cfg);
    let b2 = run_bridge_b2(&cfg, &b2_curves);
    let b2_ms = t_b2.elapsed().as_millis();

    let t_b3 = Instant::now();
    let b3 = run_bridge_b3(&cfg, &b2_curves);
    let b3_ms = t_b3.elapsed().as_millis();

    let total_ms = total_t0.elapsed().as_millis();

    // Serialize exact JSON output
    let mut json = String::with_capacity(65_536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-CLASSGROUP-IDEAL-ACTION-20261225\",\n");
    json.push_str("  \"expspec_id\": \"EXP-PCGIA-001\",\n");
    json.push_str(&format!("  \"total_wall_ms\": {total_ms},\n"));
    json.push_str(&format!(
        "  \"stage_wall_ms\": {{\"panel1\": {p1_ms}, \"bridge_b1\": {b1_ms}, \"bridge_b2\": {b2_ms}, \"bridge_b3\": {b3_ms}}},\n"
    ));

    // Panel 1 summary
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!(
        "    \"total_discriminants\": {},\n",
        p1.total_discriminants
    ));
    json.push_str(&format!(
        "    \"group_law_triples_ok\": {},\n",
        p1.total_group_law_triples_ok
    ));
    json.push_str(&format!(
        "    \"group_law_triples_total\": {},\n",
        p1.total_group_law_triples
    ));
    json.push_str(&format!(
        "    \"relations_collected\": {},\n",
        p1.total_relations_collected
    ));
    json.push_str(&format!(
        "    \"relations_verified\": {},\n",
        p1.total_relations_verified
    ));
    json.push_str(&format!(
        "    \"ic_solves_verified\": {},\n",
        p1.total_ic_solves_verified
    ));
    json.push_str(&format!("    \"ic_solves_total\": {},\n", p1.total_ic_solves));
    json.push_str(&format!(
        "    \"rho_solves_verified\": {},\n",
        p1.total_rho_solves_verified
    ));
    json.push_str(&format!(
        "    \"rho_solves_total\": {},\n",
        p1.total_rho_solves
    ));
    json.push_str(&format!(
        "    \"ic_ops_ols_vs_h\": {},\n",
        ols_json(&p1.ic_ops_ols_vs_h)
    ));
    json.push_str(&format!(
        "    \"ic_indiv_ols_vs_h\": {},\n",
        ols_json(&p1.ic_indiv_ols_vs_h)
    ));
    json.push_str(&format!(
        "    \"rho_ops_ols_vs_h\": {},\n",
        ols_json(&p1.rho_ops_ols_vs_h)
    ));
    json.push_str(&format!(
        "    \"upper_24_28b_ic_beats_rho_count\": {},\n",
        p1.upper_24_28b_ic_beats_rho_count
    ));
    json.push_str(&format!(
        "    \"upper_24_28b_total\": {}\n",
        p1.upper_24_28b_total
    ));
    json.push_str("  },\n");

    json.push_str("  \"panel1_records\": [\n");
    for (idx, r) in p1.records.iter().enumerate() {
        let comma = if idx + 1 < p1.records.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"disc\":{},\"h\":{},\"group_law_triples_ok\":{},\"group_law_triples_total\":{},\"smoothness_b\":{},\"fb_size\":{},\"relations_collected\":{},\"relations_verified\":{},\"walk_steps_for_rels\":{},\"smooth_yield_rate\":{},\"fb_logs_verified\":{},\"ic_targets_verified\":{},\"ic_total_group_ops\":{},\"ic_indiv_log_ops\":{},\"ic_trial_divs\":{},\"ic_linalg_ops\":{},\"ic_wall_us\":{},\"rho_targets_verified\":{},\"rho_mean_group_ops\":{},\"rho_wall_us\":{},\"ic_vs_rho_ratio\":{}}}{comma}\n",
            r.bits,
            r.disc,
            r.h,
            r.group_law_triples_ok,
            r.group_law_triples_total,
            r.smoothness_b,
            r.fb_size,
            r.relations_collected,
            r.relations_verified,
            r.walk_steps_for_rels,
            fmt_f64(r.smooth_yield_rate),
            r.fb_logs_verified,
            r.ic_targets_verified,
            r.ic_total_group_ops,
            r.ic_indiv_log_ops,
            r.ic_trial_divs,
            r.ic_linalg_ops,
            r.ic_wall_us,
            r.rho_targets_verified,
            fmt_f64(r.rho_mean_group_ops),
            r.rho_wall_us,
            fmt_f64(r.ic_vs_rho_ratio)
        ));
    }
    json.push_str("  ],\n");

    // Bridge B1 summary & records
    json.push_str("  \"bridge_b1_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", b1.total_curves));
    json.push_str(&format!(
        "    \"maximal_v1_curves\": {},\n",
        b1.maximal_v1_curves
    ));
    json.push_str(&format!(
        "    \"nonmax_v_gt1_curves\": {},\n",
        b1.nonmax_v_gt1_curves
    ));
    json.push_str(&format!(
        "    \"total_points_checked\": {},\n",
        b1.total_points_checked
    ));
    json.push_str(&format!(
        "    \"total_frob_fixed_ok\": {},\n",
        b1.total_frob_fixed_ok
    ));
    json.push_str(&format!(
        "    \"total_char_poly_ok\": {},\n",
        b1.total_char_poly_ok
    ));
    json.push_str(&format!(
        "    \"total_endo_evals_checked\": {},\n",
        b1.total_endo_evals_checked
    ));
    json.push_str(&format!(
        "    \"total_endo_scalar_collapse_ok\": {},\n",
        b1.total_endo_scalar_collapse_ok
    ));
    json.push_str(&format!(
        "    \"non_scalar_deviations\": {},\n",
        b1.non_scalar_deviations
    ));
    json.push_str(&format!(
        "    \"nonmax_gen_collapse_all_ok\": {}\n",
        b1.nonmax_gen_collapse_all_ok
    ));
    json.push_str("  },\n");

    json.push_str("  \"bridge_b1_records\": [\n");
    for (idx, r) in b1.records.iter().enumerate() {
        let comma = if idx + 1 < b1.records.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"trace_t\":{},\"delta_pi\":{},\"delta_k\":{},\"conductor_v\":{},\"points_checked\":{},\"frob_fixed_ok\":{},\"char_poly_ok\":{},\"endo_evals_checked\":{},\"endo_scalar_collapse_ok\":{},\"nonmax_gen_collapse_ok\":{}}}{comma}\n",
            r.bits,
            r.p,
            r.order,
            r.trace_t,
            r.delta_pi,
            r.delta_k,
            r.conductor_v,
            r.points_checked,
            r.frob_fixed_ok,
            r.char_poly_ok,
            r.endo_evals_checked,
            r.endo_scalar_collapse_ok,
            r.nonmax_gen_collapse_ok
        ));
    }
    json.push_str("  ],\n");

    // Bridge B2 summary & records
    json.push_str("  \"bridge_b2_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", b2.total_curves));
    json.push_str(&format!(
        "    \"total_walk_steps_checked\": {},\n",
        b2.total_walk_steps_checked
    ));
    json.push_str(&format!(
        "    \"total_equivariance_ok\": {},\n",
        b2.total_equivariance_ok
    ));
    json.push_str(&format!(
        "    \"total_walks_dual_checked\": {},\n",
        b2.total_walks_dual_checked
    ));
    json.push_str(&format!(
        "    \"total_walks_dual_ok\": {},\n",
        b2.total_walks_dual_ok
    ));
    json.push_str(&format!(
        "    \"mean_orbit_mi_bits\": {},\n",
        fmt_f64(b2.mean_orbit_mi_bits)
    ));
    json.push_str(&format!(
        "    \"mean_orbit_mi_null_bits\": {},\n",
        fmt_f64(b2.mean_orbit_mi_null_bits)
    ));
    json.push_str(&format!(
        "    \"max_orbit_mi_z_abs\": {},\n",
        fmt_f64(b2.max_orbit_mi_z_abs)
    ));
    json.push_str(&format!(
        "    \"transported_homog_ratio\": {},\n",
        fmt_f64(b2.transported_homog_ratio)
    ));
    json.push_str(&format!(
        "    \"transported_shifted_ratio\": {},\n",
        fmt_f64(b2.transported_shifted_ratio)
    ));
    json.push_str(&format!(
        "    \"fresh_vs_base_homog_ratio\": {},\n",
        fmt_f64(b2.fresh_vs_base_homog_ratio)
    ));
    json.push_str(&format!("    \"loops_found\": {},\n", b2.loops_found));
    json.push_str(&format!(
        "    \"total_loop_targets_checked\": {},\n",
        b2.total_loop_targets_checked
    ));
    json.push_str(&format!(
        "    \"total_loop_k_independent_ok\": {},\n",
        b2.total_loop_k_independent_ok
    ));
    json.push_str(&format!(
        "    \"max_loop_bits_leaked\": {}\n",
        fmt_f64(b2.max_loop_bits_leaked)
    ));
    json.push_str("  },\n");

    json.push_str("  \"bridge_b2_records\": [\n");
    for (idx, r) in b2.records.iter().enumerate() {
        let comma = if idx + 1 < b2.records.len() { "," } else { "" };
        let sp_str = r
            .split_primes
            .iter()
            .map(|v| v.to_string())
            .collect::<Vec<_>>()
            .join(",");
        json.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"delta_pi\":{},\"split_primes\":[{}],\"walk_steps_checked\":{},\"equivariance_ok\":{},\"dual_norm_ok\":{},\"walks_total\":{},\"orbit_mi_bits\":{},\"orbit_mi_null_mean\":{},\"orbit_mi_z_abs\":{},\"base_homog_rels\":{},\"transported_homog_rels\":{},\"base_shifted_rels\":{},\"transported_shifted_rels\":{},\"fresh_iso_homog_rels\":{},\"loop_found\":{},\"loop_degree\":{},\"loop_bfs_nodes\":{},\"loop_eigenvalue_c\":{},\"loop_targets_checked\":{},\"loop_k_independent_ok\":{},\"loop_bits_leaked\":{}}}{comma}\n",
            r.bits,
            r.p,
            r.order,
            r.delta_pi,
            sp_str,
            r.walk_steps_checked,
            r.equivariance_ok,
            r.dual_norm_ok,
            r.walks_total,
            fmt_f64(r.orbit_mi_bits),
            fmt_f64(r.orbit_mi_null_mean),
            fmt_f64(r.orbit_mi_z_abs),
            r.base_homog_rels,
            r.transported_homog_rels,
            r.base_shifted_rels,
            r.transported_shifted_rels,
            r.fresh_iso_homog_rels,
            r.loop_found,
            r.loop_degree,
            r.loop_bfs_nodes,
            r.loop_eigenvalue_c,
            r.loop_targets_checked,
            r.loop_k_independent_ok,
            fmt_f64(r.loop_bits_leaked)
        ));
    }
    json.push_str("  ],\n");

    // Bridge B3 summary & records
    json.push_str("  \"bridge_b3_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", b3.total_curves));
    json.push_str(&format!(
        "    \"total_arbitrary_targets\": {},\n",
        b3.total_arbitrary_targets
    ));
    json.push_str(&format!(
        "    \"total_rho_verified\": {},\n",
        b3.total_rho_verified
    ));
    json.push_str(&format!(
        "    \"total_single_verified\": {},\n",
        b3.total_single_verified
    ));
    json.push_str(&format!(
        "    \"total_mitm_verified\": {},\n",
        b3.total_mitm_verified
    ));
    json.push_str(&format!(
        "    \"total_planted_smooth\": {},\n",
        b3.total_planted_smooth
    ));
    json.push_str(&format!(
        "    \"total_planted_smooth_verified\": {},\n",
        b3.total_planted_smooth_verified
    ));
    json.push_str(&format!(
        "    \"planted_mean_probe_fraction_of_n\": {},\n",
        fmt_f64(b3.planted_mean_probe_fraction_of_n)
    ));
    json.push_str(&format!("    \"rho_ops_ols\": {},\n", ols_json(&b3.rho_ops_ols)));
    json.push_str(&format!(
        "    \"single_probes_ols\": {},\n",
        ols_json(&b3.single_probes_ols)
    ));
    json.push_str(&format!(
        "    \"single_ops_ols\": {},\n",
        ols_json(&b3.single_ops_ols)
    ));
    json.push_str(&format!(
        "    \"mitm_steps_ols\": {},\n",
        ols_json(&b3.mitm_steps_ols)
    ));
    json.push_str(&format!(
        "    \"mitm_ops_ols\": {},\n",
        ols_json(&b3.mitm_ops_ols)
    ));
    json.push_str(&format!(
        "    \"mean_rho_s_factor\": {},\n",
        fmt_f64(b3.mean_rho_s_factor)
    ));
    json.push_str(&format!(
        "    \"mean_mitm_steps_over_sqrt_n\": {},\n",
        fmt_f64(b3.mean_mitm_steps_over_sqrt_n)
    ));
    json.push_str(&format!(
        "    \"mean_mitm_ops_vs_rho_ratio\": {},\n",
        fmt_f64(b3.mean_mitm_ops_vs_rho_ratio)
    ));
    json.push_str(&format!(
        "    \"mean_single_ops_vs_rho_ratio\": {},\n",
        fmt_f64(b3.mean_single_ops_vs_rho_ratio)
    ));
    json.push_str(&format!(
        "    \"rho_beats_mitm_all_curves\": {},\n",
        b3.rho_beats_mitm_all_curves
    ));
    json.push_str(&format!(
        "    \"rho_beats_single_all_curves\": {}\n",
        b3.rho_beats_single_all_curves
    ));
    json.push_str("  },\n");

    json.push_str("  \"bridge_b3_records\": [\n");
    for (idx, r) in b3.records.iter().enumerate() {
        let comma = if idx + 1 < b3.records.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"planted_smooth_k\":{},\"planted_smooth_probes\":{},\"planted_smooth_verified\":{},\"targets_verified\":{},\"rho_mean_ops\":{},\"rho_s_factor\":{},\"rho_wall_us\":{},\"single_mean_probes\":{},\"single_mean_ops\":{},\"single_wall_us\":{},\"mitm_mean_steps\":{},\"mitm_steps_over_sqrt_n\":{},\"mitm_mean_ops\":{},\"mitm_wall_us\":{},\"mitm_ops_vs_rho_ratio\":{},\"single_ops_vs_rho_ratio\":{}}}{comma}\n",
            r.bits,
            r.p,
            r.order,
            r.planted_smooth_k,
            r.planted_smooth_probes,
            r.planted_smooth_verified,
            r.targets_verified,
            fmt_f64(r.rho_mean_ops),
            fmt_f64(r.rho_s_factor),
            r.rho_wall_us,
            fmt_f64(r.single_mean_probes),
            fmt_f64(r.single_mean_ops),
            r.single_wall_us,
            fmt_f64(r.mitm_mean_steps),
            fmt_f64(r.mitm_steps_over_sqrt_n),
            fmt_f64(r.mitm_mean_ops),
            r.mitm_wall_us,
            fmt_f64(r.mitm_ops_vs_rho_ratio),
            fmt_f64(r.single_ops_vs_rho_ratio)
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    println!(
        "Wave 52A complete in {total_ms} ms (P1={p1_ms}ms, B1={b1_ms}ms, B2={b2_ms}ms, B3={b3_ms}ms)"
    );
    println!(
        "  P1 Cl(Delta): {}/{} triples, {}/{} IC solves, IC slope={:.4} [{:.4},{:.4}] vs Rho slope={:.4} [{:.4},{:.4}], 24..28b IC beats Rho={}/{}",
        p1.total_group_law_triples_ok,
        p1.total_group_law_triples,
        p1.total_ic_solves_verified,
        p1.total_ic_solves,
        p1.ic_ops_ols_vs_h.slope,
        p1.ic_ops_ols_vs_h.ci95_low,
        p1.ic_ops_ols_vs_h.ci95_high,
        p1.rho_ops_ols_vs_h.slope,
        p1.rho_ops_ols_vs_h.ci95_low,
        p1.rho_ops_ols_vs_h.ci95_high,
        p1.upper_24_28b_ic_beats_rho_count,
        p1.upper_24_28b_total
    );
    println!(
        "  B1 Frobenius: {} curves (v=1:{}, v>1:{}), {}/{} fixed, {}/{} endo collapse, {} deviations",
        b1.total_curves,
        b1.maximal_v1_curves,
        b1.nonmax_v_gt1_curves,
        b1.total_frob_fixed_ok,
        b1.total_points_checked,
        b1.total_endo_scalar_collapse_ok,
        b1.total_endo_evals_checked,
        b1.non_scalar_deviations
    );
    println!(
        "  B2 Ell_O(F_p): {}/{} equivariance, {}/{} duals, max|Z|={:.3}, trans_ratio={:.6}, loops={}/{}, loop_k_ok={}/{}, max_leak={:.6} bits",
        b2.total_equivariance_ok,
        b2.total_walk_steps_checked,
        b2.total_walks_dual_ok,
        b2.total_walks_dual_checked,
        b2.max_orbit_mi_z_abs,
        b2.transported_homog_ratio,
        b2.loops_found,
        b2.total_curves,
        b2.total_loop_k_independent_ok,
        b2.total_loop_targets_checked,
        b2.max_loop_bits_leaked
    );
    println!(
        "  B3 Smooth vs Rho: {}/{} verified, rho_slope={:.4}, single_probes_slope={:.4}, mitm_steps_slope={:.4}, mitm_ops/rho={:.2}x, single_ops/rho={:.2}x",
        b3.total_rho_verified,
        b3.total_arbitrary_targets,
        b3.rho_ops_ols.slope,
        b3.single_probes_ols.slope,
        b3.mitm_steps_ols.slope,
        b3.mean_mitm_ops_vs_rho_ratio,
        b3.mean_single_ops_vs_rho_ratio
    );
}

#[cfg(test)]
mod tests {
    use super::ec::{fundamental_disc_and_conductor, mod_inv, mod_mul, Curve, Point};
    use super::isogeny::{
        division_polys, find_closed_classgroup_loop, frobenius_kernel_poly, labeled_velu_step,
        mult_by_m_polys, split_frobenius_eigenvalues, VeluIsogeny,
    };
    use super::qform::{exact_class_number, prime_ideal_form, QForm};

    #[test]
    fn test_qform_class_numbers_and_group_laws() {
        // Known exact class numbers: h(-23)=3, h(-47)=5, h(-71)=7, h(-167)=11, h(-199)=9, h(-479)=25
        assert_eq!(exact_class_number(-23), 3);
        assert_eq!(exact_class_number(-47), 5);
        assert_eq!(exact_class_number(-71), 7);
        assert_eq!(exact_class_number(-167), 11);
        assert_eq!(exact_class_number(-199), 9);
        assert_eq!(exact_class_number(-479), 25);

        let d = -167i64;
        let id = QForm::identity(d);
        let (f2, _) = prime_ideal_form(d, 2).unwrap();
        let (f3, _) = prime_ideal_form(d, 3).unwrap();
        assert_eq!(f2.pow(11, d), id);
        assert_eq!(f3.pow(11, d), id);
        assert_eq!(f2.compose(&f3, d), f3.compose(&f2, d));
        assert_eq!(
            f2.compose(&f3, d).compose(&f2, d),
            f2.compose(&f3.compose(&f2, d), d)
        );
        assert_eq!(f2.compose(&f2.inverse(), d), id);
    }

    #[test]
    fn test_division_polys_and_mult_by_m() {
        let c = Curve::new(1009, 7, 13).unwrap();
        let psi = division_polys(&c, 11);
        let p = c.find_point_from(2);
        for m in 1..=5usize {
            let (nx, dx, ny, dy) = mult_by_m_polys(&c, m, &psi);
            let expected = c.mul(p, m as u64);
            if let (Point::Affine(x, y), Point::Affine(ex, ey)) = (p, expected) {
                let gx = mod_mul(nx.eval(x), mod_inv(dx.eval(x), c.p).unwrap(), c.p);
                let gy = mod_mul(
                    y,
                    mod_mul(ny.eval(x), mod_inv(dy.eval(x), c.p).unwrap(), c.p),
                    c.p,
                );
                assert_eq!((gx, gy), (ex, ey), "mult_by_m mismatch at m={m}");
            }
        }
    }

    #[test]
    fn test_kohel_velu_and_dual_and_loop() {
        // Find a small prime-order ordinary curve with split primes in {3, 5, 7, 11}
        let mut tested = 0;
        for a in 1..40u64 {
            for b in 1..40u64 {
                let Some(c) = Curve::new(1009, a, b) else {
                    continue;
                };
                let j = c.j_invariant();
                if j == 0 || j == 1728 % 1009 {
                    continue;
                }
                let n = c.order_exact_legendre();
                assert_eq!(n, c.order_bsgs());
                if !super::ec::is_prime_u64(n) {
                    continue;
                }
                let t = 1009i64 + 1 - (n as i64);
                let mut splits = Vec::new();
                for l in [3u64, 5, 7, 11] {
                    if let Some((l1, l2)) = split_frobenius_eigenvalues(1009, t, l) {
                        let h1 = frobenius_kernel_poly(&c, l, l1).unwrap();
                        let h2 = frobenius_kernel_poly(&c, l, l2).unwrap();
                        assert_ne!(h1, h2);
                        let iso1 = VeluIsogeny::from_kernel(c, l, h1);
                        let g = c.find_point_from(1);
                        let g2 = c.mul(g, 17);
                        let pg = iso1.eval(g);
                        let pg2 = iso1.eval(g2);
                        assert!(iso1.codomain.is_on_curve(pg));
                        assert_eq!(iso1.codomain.mul(pg, 17), pg2);
                        assert_eq!(
                            iso1.eval(c.add(g, g2)),
                            iso1.codomain.add(pg, pg2)
                        );
                        // Verify dual step
                        let dual = labeled_velu_step(iso1.codomain, t, l, 1).unwrap();
                        let u = dual.codomain.isomorphism_to(&c).unwrap();
                        let back = dual.codomain.apply_iso(dual.eval(pg), u);
                        let lg = c.mul(g, l);
                        assert!(back == lg || c.neg(back) == lg);
                        splits.push(l);
                    }
                }
                if splits.len() >= 2 {
                    let g = c.find_point_from(1);
                    let cl_loop = find_closed_classgroup_loop(c, t, &splits, 256).unwrap();
                    let img_p = cl_loop.eval(g);
                    assert!(c.is_on_curve(img_p));
                    let q1 = c.mul(g, 29);
                    let q2 = c.mul(g, 131);
                    let img_q1 = cl_loop.eval(q1);
                    let img_q2 = cl_loop.eval(q2);
                    assert_eq!(img_q1, c.mul(img_p, 29));
                    assert_eq!(img_q2, c.mul(img_p, 131));
                    tested += 1;
                    if tested >= 2 {
                        return;
                    }
                }
            }
        }
        assert!(tested >= 2);
    }

    #[test]
    fn test_fundamental_disc_conductor() {
        assert_eq!(fundamental_disc_and_conductor(-23), (-23, 1));
        assert_eq!(fundamental_disc_and_conductor(-4 * 23), (-23, 2));
        assert_eq!(fundamental_disc_and_conductor(-9 * 7), (-7, 3));
        assert_eq!(fundamental_disc_and_conductor(-12), (-3, 2));
        assert_eq!(fundamental_disc_and_conductor(-16), (-4, 2));
    }
}
