#![forbid(unsafe_code)]

//! CLI entry point for Wave 77C (`PRIME-TWO-DESCENT-KUMMER-HALVING-TREE-20261225`).

use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_two_descent_kummer_halving::prng::load_seeds;
use prime_two_descent_kummer_halving::stats::OlsFit;
use prime_two_descent_kummer_halving::{ArmReport, FullStudyReport, run_full_study};

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"r2\": {:.6}, \"n\": {}}}",
        o.slope, o.intercept, o.ci95_low, o.ci95_high, o.r2, o.n
    )
}

fn fmt_arm(arm: &ArmReport) -> String {
    let mut s = String::new();
    let _ = write!(
        s,
        "{{\"name\": \"{}\", \"total_solves\": {}, \"total_verified\": {}, \"ols_gops\": {}, \"ols_fmul\": {}, \"ols_fmul_eq\": {}, \"by_bit\": [",
        arm.name,
        arm.total_solves,
        arm.total_verified,
        fmt_ols(&arm.ols_gops),
        fmt_ols(&arm.ols_fmul),
        fmt_ols(&arm.ols_fmul_eq)
    );
    for (i, b) in arm.by_bit.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        let _ = write!(
            s,
            "{{\"bits\": {}, \"solves\": {}, \"verified\": {}, \"mean_gops\": {:.3}, \"mean_fmul\": {:.3}, \"mean_finv\": {:.3}, \"mean_fmul_eq\": {:.3}, \"mean_wall_ns\": {:.1}, \"mean_table_entries\": {:.2}, \"mean_halving_steps\": {:.2}}}",
            b.bits,
            b.solves,
            b.verified,
            b.mean_gops,
            b.mean_fmul,
            b.mean_finv,
            b.mean_fmul_eq,
            b.mean_wall_ns,
            b.mean_table_entries,
            b.mean_halving_steps
        );
    }
    s.push_str("]}");
    s
}

fn serialize_report(rep: &FullStudyReport, wall_s: f64) -> String {
    let mut out = String::with_capacity(65536);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"study_id\": \"{}\",", rep.study_id);
    let _ = writeln!(out, "  \"wall_s\": {:.6},", wall_s);

    // Panel 1
    let p1 = &rep.panel1;
    let _ = writeln!(out, "  \"panel1_summary\": {{");
    let _ = writeln!(out, "    \"even_curves\": {},", p1.curves.len());
    let _ = writeln!(out, "    \"total_hom_pass\": {},", p1.total_hom_pass);
    let _ = writeln!(out, "    \"total_hom_total\": {},", p1.total_hom_total);
    let _ = writeln!(out, "    \"total_lsb_pass\": {},", p1.total_lsb_pass);
    let _ = writeln!(out, "    \"total_lsb_total\": {},", p1.total_lsb_total);
    let _ = writeln!(out, "    \"pooled_lsb_mi_bits\": {:.6},", p1.pooled_lsb_mi_bits);
    let _ = writeln!(out, "    \"pooled_lsb_auc\": {:.6},", p1.pooled_lsb_auc);
    let _ = writeln!(out, "    \"total_mult_queries\": {},", p1.total_mult_queries);
    let _ = writeln!(out, "    \"total_mult_zero\": {},", p1.total_mult_zero);
    let _ = writeln!(out, "    \"total_mult_two\": {},", p1.total_mult_two);
    let _ = writeln!(out, "    \"total_mult_mismatch\": {},", p1.total_mult_mismatch);
    let _ = writeln!(out, "    \"full2tor_queries\": {},", p1.full2tor_queries);
    let _ = writeln!(out, "    \"full2tor_zero_halves\": {},", p1.full2tor_zero_halves);
    let _ = writeln!(out, "    \"full2tor_four_halves\": {},", p1.full2tor_four_halves);
    let _ = writeln!(out, "    \"full2tor_other_halves\": {},", p1.full2tor_other_halves);
    let _ = writeln!(out, "    \"total_ph_verified\": {},", p1.total_ph_verified);
    let _ = writeln!(out, "    \"total_ph_k0_exact\": {},", p1.total_ph_k0_exact);
    let _ = writeln!(out, "    \"total_rho_verified\": {},", p1.total_rho_verified);
    let _ = writeln!(out, "    \"total_solves_per_arm\": {},", p1.total_solves_per_arm);
    let _ = write!(out, "    \"speedup_by_e\": [");
    for (i, &(e, sp, th)) in p1.speedup_by_e.iter().enumerate() {
        if i > 0 {
            out.push_str(", ");
        }
        let _ = write!(
            out,
            "{{\"e\": {}, \"gops_speedup\": {:.4}, \"theory_2_pow_e_over_2\": {:.4}}}",
            e, sp, th
        );
    }
    let _ = writeln!(out, "]");
    let _ = writeln!(out, "  }},");

    let _ = writeln!(out, "  \"panel1_curves\": [");
    for (i, c) in p1.curves.iter().enumerate() {
        let comma = if i + 1 < p1.curves.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"e\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"e1\": {}, \"hom_pass\": {}, \"hom_total\": {}, \"lsb_pass\": {}, \"lsb_total\": {}, \"lsb_mi_bits\": {:.6}, \"mult_zero\": {}, \"mult_two\": {}, \"mult_mismatch\": {}, \"ph_verified\": {}, \"ph_k0_exact\": {}, \"rho_verified\": {}, \"ph_mean_gops\": {:.3}, \"rho_mean_gops\": {:.3}, \"ph_mean_fmul\": {:.3}, \"rho_mean_fmul\": {:.3}, \"ph_mean_fmul_eq\": {:.3}, \"rho_mean_fmul_eq\": {:.3}, \"ph_mean_wall_ns\": {:.1}, \"rho_mean_wall_ns\": {:.1}, \"gops_speedup\": {:.4}}}{}",
            c.e, c.bits, c.p, c.a, c.b, c.order, c.e1, c.hom_pass, c.hom_total, c.lsb_pass,
            c.lsb_total, c.lsb_mi_bits, c.mult_zero_count, c.mult_two_count, c.mult_mismatch,
            c.ph_verified, c.ph_k0_exact, c.rho_verified, c.ph_mean_gops, c.rho_mean_gops,
            c.ph_mean_fmul, c.rho_mean_fmul, c.ph_mean_fmul_eq, c.rho_mean_fmul_eq,
            c.ph_mean_wall_ns, c.rho_mean_wall_ns, c.gops_speedup, comma
        );
    }
    let _ = writeln!(out, "  ],");

    // Panel 2
    let p2 = &rep.panel2;
    let _ = writeln!(out, "  \"panel2_summary\": {{");
    let _ = writeln!(out, "    \"num_curves\": {},", p2.instances.len());
    let _ = writeln!(out, "    \"all_pi_d_ok\": {},", p2.all_pi_d_ok);
    let _ = writeln!(out, "    \"all_phi_ok\": {},", p2.all_phi_ok);
    let _ = writeln!(out, "    \"all_double_ok\": {},", p2.all_double_ok);
    let _ = writeln!(out, "    \"mean_ratio_p_over_u\": {:.4},", p2.mean_ratio_p_over_u);
    let _ = writeln!(out, "    \"mean_ratio_phi_over_u\": {:.4},", p2.mean_ratio_phi_over_u);
    let _ = writeln!(out, "    \"mean_ratio_2p_over_p\": {:.4},", p2.mean_ratio_2p_over_p);
    let _ = writeln!(out, "    \"mean_mod_p_bit_ratio\": {:.4}", p2.mean_mod_p_bit_ratio);
    let _ = writeln!(out, "  }},");

    let _ = writeln!(out, "  \"panel2_instances\": [");
    for (i, inst) in p2.instances.iter().enumerate() {
        let comma = if i + 1 < p2.instances.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"idx\": {}, \"d\": {}, \"a\": {}, \"c\": {}, \"b\": {}, \"u_num\": {}, \"u_den\": {}, \"w_num\": {}, \"pi_d_ok\": {}, \"phi_ok\": {}, \"double_ok\": {}, \"h_u\": {:.4}, \"h_x_p\": {:.4}, \"h_x_phi\": {:.4}, \"h_x_2p\": {:.4}, \"ratio_p_over_u\": {:.4}, \"ratio_phi_over_u\": {:.4}, \"ratio_2p_over_p\": {:.4}, \"mod_p\": {}, \"mod_p_bit_ratio\": {:.4}}}{}",
            inst.idx, inst.d, inst.a, inst.c, inst.b, inst.u_num, inst.u_den, inst.w_num,
            inst.pi_d_ok, inst.phi_ok, inst.double_ok, inst.h_u, inst.h_x_p, inst.h_x_phi,
            inst.h_x_2p, inst.ratio_p_over_u, inst.ratio_phi_over_u, inst.ratio_2p_over_p,
            inst.mod_p, inst.mod_p_bit_ratio, comma
        );
    }
    let _ = writeln!(out, "  ],");

    // Panel 3
    let p3 = &rep.panel3;
    let _ = writeln!(out, "  \"panel3_summary\": {{");
    let _ = writeln!(out, "    \"total_curves\": {},", p3.total_curves);
    let _ = writeln!(out, "    \"curves_with_two_torsion\": {},", p3.curves_with_two_torsion);
    let _ = writeln!(out, "    \"total_oracle_queries\": {},", p3.total_oracle_queries);
    let _ = writeln!(out, "    \"total_oracle_pass\": {},", p3.total_oracle_pass);
    let _ = writeln!(out, "    \"total_oracle_unique\": {},", p3.total_oracle_unique);
    let _ = writeln!(
        out,
        "    \"total_oracle_rem_cubic_roots\": {},",
        p3.total_oracle_rem_cubic_roots
    );
    let _ = writeln!(out, "    \"total_oracle_disc_qr\": {},", p3.total_oracle_disc_qr);
    let _ = writeln!(out, "    \"total_chain_targets\": {},", p3.total_chain_targets);
    let _ = writeln!(
        out,
        "    \"total_chain_steps_verified\": {},",
        p3.total_chain_steps_verified
    );
    let _ = writeln!(out, "    \"per_step_lsb_max_abs_z\": {:.4},", p3.per_step_lsb_max_abs_z);
    let _ = writeln!(out, "    \"max_mi_bc_bits\": {:.6},", p3.max_mi_bc_bits);
    let _ = writeln!(out, "    \"min_auc\": {:.6},", p3.min_auc);
    let _ = writeln!(out, "    \"max_auc\": {:.6},", p3.max_auc);
    let _ = writeln!(out, "    \"max_abs_z\": {:.4}", p3.max_abs_z);
    let _ = writeln!(out, "  }},");

    let _ = writeln!(out, "  \"panel3_leakage_cells\": [");
    for (i, cell) in p3.leakage_cells.iter().enumerate() {
        let comma = if i + 1 < p3.leakage_cells.len() { "," } else { "" };
        let auc_str = match cell.metric.auc {
            Some(v) => format!("{v:.6}"),
            None => "null".to_string(),
        };
        let _ = writeln!(
            out,
            "    {{\"observable\": \"{}\", \"target\": \"{}\", \"mi_raw_bits\": {:.6}, \"mi_bc_bits\": {:.6}, \"auc\": {}, \"z_score\": {:.4}, \"n\": {}, \"obs_states\": {}, \"tgt_states\": {}}}{}",
            cell.observable,
            cell.target,
            cell.metric.mi_raw_bits,
            cell.metric.mi_bc_bits,
            auc_str,
            cell.metric.z_score,
            cell.metric.n,
            cell.metric.obs_states,
            cell.metric.tgt_states,
            comma
        );
    }
    let _ = writeln!(out, "  ],");

    let _ = writeln!(out, "  \"panel3_curves\": [");
    for (i, c) in p3.curves.iter().enumerate() {
        let comma = if i + 1 < p3.curves.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"two_torsion_roots\": {}, \"oracle_queries\": {}, \"oracle_exact_pass\": {}, \"oracle_unique_half\": {}, \"oracle_rem_cubic_roots\": {}, \"oracle_disc_qr\": {}, \"chain_targets\": {}, \"chain_steps_verified\": {}}}{}",
            c.bits, c.p, c.a, c.b, c.order, c.two_torsion_roots, c.oracle_queries,
            c.oracle_exact_pass, c.oracle_unique_half, c.oracle_rem_cubic_roots,
            c.oracle_disc_qr_count, c.chain_targets, c.chain_steps_verified, comma
        );
    }
    let _ = writeln!(out, "  ],");

    // Panel 4
    let p4 = &rep.panel4;
    let _ = writeln!(out, "  \"panel4_summary\": {{");
    let _ = writeln!(out, "    \"neg_rho_w16\": {},", fmt_arm(&p4.neg_rho_w16));
    let _ = writeln!(out, "    \"halving_step_rho\": {},", fmt_arm(&p4.halving_step_rho));
    let _ = writeln!(out, "    \"halving_chain_bsgs\": {},", fmt_arm(&p4.halving_chain_bsgs));
    let _ = writeln!(
        out,
        "    \"fmul_ratio_halving_rho_vs_neg_rho\": {:.4},",
        p4.fmul_ratio_halving_rho_vs_neg_rho
    );
    let _ = writeln!(
        out,
        "    \"fmul_eq_ratio_halving_rho_vs_neg_rho\": {:.4},",
        p4.fmul_eq_ratio_halving_rho_vs_neg_rho
    );
    let _ = writeln!(
        out,
        "    \"wall_ratio_halving_rho_vs_neg_rho\": {:.4},",
        p4.wall_ratio_halving_rho_vs_neg_rho
    );
    let _ = writeln!(
        out,
        "    \"fmul_ratio_halving_bsgs_vs_neg_rho\": {:.4},",
        p4.fmul_ratio_halving_bsgs_vs_neg_rho
    );
    let _ = writeln!(
        out,
        "    \"fmul_eq_ratio_halving_bsgs_vs_neg_rho\": {:.4},",
        p4.fmul_eq_ratio_halving_bsgs_vs_neg_rho
    );
    let _ = writeln!(
        out,
        "    \"total_all_verified_solves\": {},",
        p4.total_all_verified_solves
    );
    let _ = writeln!(out, "    \"total_all_solves\": {}", p4.total_all_solves);
    let _ = writeln!(out, "  }}");
    let _ = writeln!(out, "}}");
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let cfg = load_seeds(&seeds_path);
    let t0 = Instant::now();
    let report = run_full_study(&cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = serialize_report(&report, wall_s);
    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        fs::create_dir_all(parent).expect("create_dir_all");
    }
    fs::write(out_p, json).expect("write results.json");

    println!(
        "Wave 77C complete in {:.3}s: P1 hom {}/{}, lsb {}/{} (MI={:.6}b), PH {}/{}; P2 char0 {}/12 (p/u={:.2}x, phi/u={:.2}x, modp={:.2}x); P3 {}/36 2-tor=0, oracle {}/{}, chain {} steps, max_MI_bc={:.6}b, AUC=[{:.4},{:.4}], max|Z|={:.3}; P4 {}/{} verified, hrho/rho fmul={:.2}x fmul_eq={:.2}x wall={:.2}x",
        wall_s,
        report.panel1.total_hom_pass,
        report.panel1.total_hom_total,
        report.panel1.total_lsb_pass,
        report.panel1.total_lsb_total,
        report.panel1.pooled_lsb_mi_bits,
        report.panel1.total_ph_verified,
        report.panel1.total_solves_per_arm,
        report.panel2.all_pi_d_ok,
        report.panel2.mean_ratio_p_over_u,
        report.panel2.mean_ratio_phi_over_u,
        report.panel2.mean_mod_p_bit_ratio,
        report.panel3.total_curves - report.panel3.curves_with_two_torsion,
        report.panel3.total_oracle_pass,
        report.panel3.total_oracle_queries,
        report.panel3.total_chain_steps_verified,
        report.panel3.max_mi_bc_bits,
        report.panel3.min_auc,
        report.panel3.max_auc,
        report.panel3.max_abs_z,
        report.panel4.total_all_verified_solves,
        report.panel4.total_all_solves,
        report.panel4.fmul_ratio_halving_rho_vs_neg_rho,
        report.panel4.fmul_eq_ratio_halving_rho_vs_neg_rho,
        report.panel4.wall_ratio_halving_rho_vs_neg_rho,
    );
}
