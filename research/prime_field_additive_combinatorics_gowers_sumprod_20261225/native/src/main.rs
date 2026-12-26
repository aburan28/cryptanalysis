#![forbid(unsafe_code)]

use prime_gowers_sumprod::{
    mean_std, run_all_panels, stouffer_z, BaseDoublingMetrics, SeedManifest, SignalGowersMetrics,
    StudyResults,
};
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;

fn fmt_signal_json(s: &SignalGowersMetrics) -> String {
    format!(
        "{{\"support_size\":{},\"u2\":{:.8},\"u2_null_mean\":{:.8},\"u2_ratio\":{:.6},\"z_u2\":{:.4},\"u3\":{:.8},\"u3_null_mean\":{:.8},\"u3_ratio\":{:.6},\"u3_8_ratio\":{:.6},\"z_u3\":{:.4}}}",
        s.support_size,
        s.u2,
        s.u2_null_mean,
        s.u2_ratio,
        s.z_u2,
        s.u3,
        s.u3_null_mean,
        s.u3_ratio,
        s.u3_8_ratio,
        s.z_u3
    )
}

fn fmt_base_json(b: &BaseDoublingMetrics) -> String {
    format!(
        "{{\"set_size_fp\":{},\"b_size\":{},\"fp_add_doubling_set\":{:.6},\"fp_add_doubling_x\":{:.6},\"fp_mul_doubling_set\":{:.6},\"ell_sumset_size\":{},\"e_birthday\":{:.4},\"sumset_over_birthday\":{:.6},\"sumset_null_mean\":{:.4},\"z_sumset\":{:.4},\"ell_energy\":{},\"e_trivial\":{},\"energy_null_mean\":{:.4},\"collision_excess_ratio\":{:.6},\"z_energy\":{:.4}}}",
        b.set_size_fp,
        b.b_size,
        b.fp_add_doubling_set,
        b.fp_add_doubling_x,
        b.fp_mul_doubling_set,
        b.ell_sumset_size,
        b.e_birthday,
        b.sumset_over_birthday,
        b.sumset_null_mean,
        b.z_sumset,
        b.ell_energy,
        b.e_trivial,
        b.energy_null_mean,
        b.collision_excess_ratio,
        b.z_energy
    )
}

fn summarize_signal(rows: &[&SignalGowersMetrics]) -> String {
    let u2_ratios: Vec<f64> = rows.iter().map(|r| r.u2_ratio).collect();
    let u3_ratios: Vec<f64> = rows.iter().map(|r| r.u3_ratio).collect();
    let u3_8_ratios: Vec<f64> = rows.iter().map(|r| r.u3_8_ratio).collect();
    let z2s: Vec<f64> = rows.iter().map(|r| r.z_u2).collect();
    let z3s: Vec<f64> = rows.iter().map(|r| r.z_u3).collect();
    let (m_u2, sd_u2) = mean_std(&u2_ratios);
    let (m_u3, sd_u3) = mean_std(&u3_ratios);
    let (m_u3_8, _) = mean_std(&u3_8_ratios);
    let pz2 = stouffer_z(&z2s);
    let pz3 = stouffer_z(&z3s);
    let max_abs_z2 = z2s.iter().map(|z| z.abs()).fold(0.0f64, f64::max);
    let max_abs_z3 = z3s.iter().map(|z| z.abs()).fold(0.0f64, f64::max);
    format!(
        "{{\"mean_u2_ratio\":{:.6},\"std_u2_ratio\":{:.6},\"pooled_z_u2\":{:.4},\"max_abs_z_u2\":{:.4},\"mean_u3_ratio\":{:.6},\"std_u3_ratio\":{:.6},\"mean_u3_8_ratio\":{:.6},\"pooled_z_u3\":{:.4},\"max_abs_z_u3\":{:.4}}}",
        m_u2, sd_u2, pz2, max_abs_z2, m_u3, sd_u3, m_u3_8, pz3, max_abs_z3
    )
}

fn summarize_base(rows: &[&BaseDoublingMetrics]) -> String {
    let k_fp_set: Vec<f64> = rows.iter().map(|r| r.fp_add_doubling_set).collect();
    let k_fp_x: Vec<f64> = rows.iter().map(|r| r.fp_add_doubling_x).collect();
    let k_mul_set: Vec<f64> = rows.iter().map(|r| r.fp_mul_doubling_set).collect();
    let bday_ratios: Vec<f64> = rows.iter().map(|r| r.sumset_over_birthday).collect();
    let ell_doublings: Vec<f64> = rows
        .iter()
        .map(|r| (r.ell_sumset_size as f64) / (r.b_size as f64))
        .collect();
    let col_excess: Vec<f64> = rows.iter().map(|r| r.collision_excess_ratio).collect();
    let zs_sum: Vec<f64> = rows.iter().map(|r| r.z_sumset).collect();
    let zs_en: Vec<f64> = rows.iter().map(|r| r.z_energy).collect();

    let (m_k_set, _) = mean_std(&k_fp_set);
    let (m_k_x, _) = mean_std(&k_fp_x);
    let (m_k_mul, _) = mean_std(&k_mul_set);
    let (m_bday, sd_bday) = mean_std(&bday_ratios);
    let (m_ell_k, _) = mean_std(&ell_doublings);
    let (m_col, sd_col) = mean_std(&col_excess);
    let pz_sum = stouffer_z(&zs_sum);
    let pz_en = stouffer_z(&zs_en);

    format!(
        "{{\"mean_fp_add_doubling_set\":{:.6},\"mean_fp_add_doubling_x\":{:.6},\"mean_fp_mul_doubling_set\":{:.6},\"mean_ell_doubling\":{:.4},\"mean_sumset_over_birthday\":{:.6},\"std_sumset_over_birthday\":{:.6},\"pooled_z_sumset\":{:.4},\"mean_collision_excess\":{:.6},\"std_collision_excess\":{:.6},\"pooled_z_energy\":{:.4}}}",
        m_k_set, m_k_x, m_k_mul, m_ell_k, m_bday, sd_bday, pz_sum, m_col, sd_col, pz_en
    )
}

fn results_to_json(res: &StudyResults) -> String {
    let mut s = String::with_capacity(65536);
    writeln!(s, "{{").unwrap();
    writeln!(s, "  \"study_id\": \"{}\",", res.study_id).unwrap();
    writeln!(s, "  \"wall_s\": {:.6},", res.wall_s).unwrap();

    // Panel 1A Summary
    let p1a_k: Vec<f64> = res.ctrl1a_rows.iter().map(|r| r.doubling).collect();
    let p1a_en: Vec<f64> = res.ctrl1a_rows.iter().map(|r| r.energy_norm).collect();
    let p1a_max_k_err = res
        .ctrl1a_rows
        .iter()
        .map(|r| (r.doubling - r.expected_doubling).abs())
        .fold(0.0f64, f64::max);
    let p1a_max_en_err = res
        .ctrl1a_rows
        .iter()
        .map(|r| (r.energy_norm - r.expected_energy_norm).abs())
        .fold(0.0f64, f64::max);
    let p1a_min_z2 = res
        .ctrl1a_rows
        .iter()
        .map(|r| r.z_u2)
        .fold(f64::INFINITY, f64::min);
    let p1a_min_z3 = res
        .ctrl1a_rows
        .iter()
        .map(|r| r.z_u3)
        .fold(f64::INFINITY, f64::min);
    let p1a_mean_u2_ratio = mean_std(&res.ctrl1a_rows.iter().map(|r| r.u2_ratio).collect::<Vec<_>>()).0;
    let p1a_mean_u3_ratio = mean_std(&res.ctrl1a_rows.iter().map(|r| r.u3_ratio).collect::<Vec<_>>()).0;

    // Panel 1B Summary
    let p1b_u2_ratios: Vec<f64> = res.ctrl1b_rows.iter().map(|r| r.u2_ratio).collect();
    let p1b_z2s: Vec<f64> = res.ctrl1b_rows.iter().map(|r| r.z_u2).collect();
    let p1b_u3_ratios: Vec<f64> = res.ctrl1b_rows.iter().map(|r| r.u3_ratio).collect();
    let p1b_u3_8_ratios: Vec<f64> = res.ctrl1b_rows.iter().map(|r| r.u3_8_ratio).collect();
    let p1b_z3s: Vec<f64> = res.ctrl1b_rows.iter().map(|r| r.z_u3).collect();
    let (p1b_mean_u2_ratio, _) = mean_std(&p1b_u2_ratios);
    let p1b_pooled_z2 = stouffer_z(&p1b_z2s);
    let p1b_max_abs_z2 = p1b_z2s.iter().map(|z| z.abs()).fold(0.0f64, f64::max);
    let (p1b_mean_u3_ratio, _) = mean_std(&p1b_u3_ratios);
    let (p1b_mean_u3_8_ratio, _) = mean_std(&p1b_u3_8_ratios);
    let p1b_min_z3 = p1b_z3s.iter().copied().fold(f64::INFINITY, f64::min);
    let p1b_max_z3 = p1b_z3s.iter().copied().fold(0.0f64, f64::max);
    let p1b_pooled_z3 = stouffer_z(&p1b_z3s);
    let p1b_8b_u3_8 = mean_std(
        &res.ctrl1b_rows
            .iter()
            .filter(|r| r.bits == 8)
            .map(|r| r.u3_8_ratio)
            .collect::<Vec<_>>(),
    )
    .0;
    let p1b_11b_u3_8 = mean_std(
        &res.ctrl1b_rows
            .iter()
            .filter(|r| r.bits == 11)
            .map(|r| r.u3_8_ratio)
            .collect::<Vec<_>>(),
    )
    .0;

    // Panel 1C Summary
    let p1c_mean_k_b = mean_std(&res.ctrl1c_rows.iter().map(|r| r.add_doubling_b).collect::<Vec<_>>()).0;
    let p1c_mean_k_rand =
        mean_std(&res.ctrl1c_rows.iter().map(|r| r.add_doubling_rand_mean).collect::<Vec<_>>()).0;
    let p1c_mean_mul_comp =
        mean_std(&res.ctrl1c_rows.iter().map(|r| r.mul_table_compression).collect::<Vec<_>>()).0;
    let p1c_mean_smooth = mean_std(&res.ctrl1c_rows.iter().map(|r| r.smooth_rate).collect::<Vec<_>>()).0;
    let p1c_min_smooth = res
        .ctrl1c_rows
        .iter()
        .map(|r| r.smooth_rate)
        .fold(f64::INFINITY, f64::min);
    let p1c_mean_gain =
        mean_std(&res.ctrl1c_rows.iter().map(|r| r.smooth_over_rand_m2).collect::<Vec<_>>()).0;
    let p1c_16b_gain = mean_std(
        &res.ctrl1c_rows
            .iter()
            .filter(|r| r.bits == 16)
            .map(|r| r.smooth_over_rand_m2)
            .collect::<Vec<_>>(),
    )
    .0;

    writeln!(s, "  \"panel1_summary\": {{").unwrap();
    writeln!(
        s,
        "    \"ctrl1a\": {{\"count\":{},\"mean_doubling\":{:.6},\"mean_energy_norm\":{:.6},\"max_doubling_formula_err\":{:.3e},\"max_energy_formula_err\":{:.3e},\"mean_u2_ratio\":{:.4},\"mean_u3_ratio\":{:.4},\"min_z_u2\":{:.2},\"min_z_u3\":{:.2}}},",
        res.ctrl1a_rows.len(),
        mean_std(&p1a_k).0,
        mean_std(&p1a_en).0,
        p1a_max_k_err,
        p1a_max_en_err,
        p1a_mean_u2_ratio,
        p1a_mean_u3_ratio,
        p1a_min_z2,
        p1a_min_z3
    )
    .unwrap();
    writeln!(
        s,
        "    \"ctrl1b\": {{\"count\":{},\"mean_u2_ratio\":{:.6},\"pooled_z_u2\":{:.4},\"max_abs_z_u2\":{:.4},\"mean_u3_ratio\":{:.6},\"mean_u3_8_ratio\":{:.4},\"bits_8_mean_u3_8_ratio\":{:.4},\"bits_11_mean_u3_8_ratio\":{:.4},\"min_z_u3\":{:.2},\"max_z_u3\":{:.2},\"pooled_z_u3\":{:.2}}},",
        res.ctrl1b_rows.len(),
        p1b_mean_u2_ratio,
        p1b_pooled_z2,
        p1b_max_abs_z2,
        p1b_mean_u3_ratio,
        p1b_mean_u3_8_ratio,
        p1b_8b_u3_8,
        p1b_11b_u3_8,
        p1b_min_z3,
        p1b_max_z3,
        p1b_pooled_z3
    )
    .unwrap();
    writeln!(
        s,
        "    \"ctrl1c\": {{\"count\":{},\"mean_add_doubling_b\":{:.6},\"mean_add_doubling_rand\":{:.4},\"mean_mul_table_compression\":{:.6},\"mean_smooth_rate\":{:.6},\"min_smooth_rate\":{:.6},\"mean_smooth_over_rand_m2\":{:.4},\"bits_16_smooth_over_rand_m2\":{:.4}}}",
        res.ctrl1c_rows.len(),
        p1c_mean_k_b,
        p1c_mean_k_rand,
        p1c_mean_mul_comp,
        p1c_mean_smooth,
        p1c_min_smooth,
        p1c_mean_gain,
        p1c_16b_gain
    )
    .unwrap();
    writeln!(s, "  }},").unwrap();

    // Panel 2 Summary
    let p2_int: Vec<&SignalGowersMetrics> = res.panel2_rows.iter().map(|r| &r.s_int).collect();
    let p2_ap: Vec<&SignalGowersMetrics> = res.panel2_rows.iter().map(|r| &r.s_ap).collect();
    let p2_mul: Vec<&SignalGowersMetrics> = res.panel2_rows.iter().map(|r| &r.s_mul).collect();
    let p2_cont: Vec<&SignalGowersMetrics> = res.panel2_rows.iter().map(|r| &r.cont_x).collect();
    let all_pooled_z_p2 = [
        stouffer_z(&p2_int.iter().map(|r| r.z_u2).collect::<Vec<_>>()).abs(),
        stouffer_z(&p2_int.iter().map(|r| r.z_u3).collect::<Vec<_>>()).abs(),
        stouffer_z(&p2_ap.iter().map(|r| r.z_u2).collect::<Vec<_>>()).abs(),
        stouffer_z(&p2_ap.iter().map(|r| r.z_u3).collect::<Vec<_>>()).abs(),
        stouffer_z(&p2_mul.iter().map(|r| r.z_u2).collect::<Vec<_>>()).abs(),
        stouffer_z(&p2_mul.iter().map(|r| r.z_u3).collect::<Vec<_>>()).abs(),
        stouffer_z(&p2_cont.iter().map(|r| r.z_u2).collect::<Vec<_>>()).abs(),
        stouffer_z(&p2_cont.iter().map(|r| r.z_u3).collect::<Vec<_>>()).abs(),
    ];
    let max_abs_pooled_z_p2 = all_pooled_z_p2.iter().copied().fold(0.0f64, f64::max);

    writeln!(s, "  \"panel2_summary\": {{").unwrap();
    writeln!(s, "    \"total_curves\": {},", res.panel2_rows.len()).unwrap();
    writeln!(s, "    \"max_abs_pooled_z\": {:.4},", max_abs_pooled_z_p2).unwrap();
    writeln!(s, "    \"s_int\": {},", summarize_signal(&p2_int)).unwrap();
    writeln!(s, "    \"s_ap\": {},", summarize_signal(&p2_ap)).unwrap();
    writeln!(s, "    \"s_mul\": {},", summarize_signal(&p2_mul)).unwrap();
    writeln!(s, "    \"cont_x\": {}", summarize_signal(&p2_cont)).unwrap();
    writeln!(s, "  }},").unwrap();

    // Panel 3 Summary
    let p3_int: Vec<&BaseDoublingMetrics> = res.panel3_rows.iter().map(|r| &r.s_int).collect();
    let p3_ap: Vec<&BaseDoublingMetrics> = res.panel3_rows.iter().map(|r| &r.s_ap).collect();
    let p3_mul: Vec<&BaseDoublingMetrics> = res.panel3_rows.iter().map(|r| &r.s_mul).collect();
    let total_spot_checks: usize = res
        .panel3_rows
        .iter()
        .map(|r| r.affine_spot_checks_passed)
        .sum();
    let max_abs_pooled_z_energy_p3 = [
        stouffer_z(&p3_int.iter().map(|r| r.z_energy).collect::<Vec<_>>()).abs(),
        stouffer_z(&p3_ap.iter().map(|r| r.z_energy).collect::<Vec<_>>()).abs(),
        stouffer_z(&p3_mul.iter().map(|r| r.z_energy).collect::<Vec<_>>()).abs(),
    ]
    .iter()
    .copied()
    .fold(0.0f64, f64::max);

    writeln!(s, "  \"panel3_summary\": {{").unwrap();
    writeln!(s, "    \"total_curves\": {},", res.panel3_rows.len()).unwrap();
    writeln!(s, "    \"total_affine_spot_checks\": {},", total_spot_checks).unwrap();
    writeln!(
        s,
        "    \"max_abs_pooled_z_energy\": {:.4},",
        max_abs_pooled_z_energy_p3
    )
    .unwrap();
    writeln!(s, "    \"s_int\": {},", summarize_base(&p3_int)).unwrap();
    writeln!(s, "    \"s_ap\": {},", summarize_base(&p3_ap)).unwrap();
    writeln!(s, "    \"s_mul\": {}", summarize_base(&p3_mul)).unwrap();
    writeln!(s, "  }},").unwrap();

    // Detailed rows
    writeln!(s, "  \"ctrl1a_rows\": [").unwrap();
    for (i, r) in res.ctrl1a_rows.iter().enumerate() {
        let comma = if i + 1 < res.ctrl1a_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"bits\":{},\"n\":{},\"l\":{},\"doubling\":{:.6},\"expected_doubling\":{:.6},\"energy_norm\":{:.6},\"expected_energy_norm\":{:.6},\"u2\":{:.8},\"u2_null_mean\":{:.8},\"u2_ratio\":{:.4},\"z_u2\":{:.2},\"u3\":{:.8},\"u3_null_mean\":{:.8},\"u3_ratio\":{:.4},\"u3_8_ratio\":{:.2},\"z_u3\":{:.2}}}{}",
            r.bits, r.n, r.l, r.doubling, r.expected_doubling, r.energy_norm, r.expected_energy_norm, r.u2, r.u2_null_mean, r.u2_ratio, r.z_u2, r.u3, r.u3_null_mean, r.u3_ratio, r.u3_8_ratio, r.z_u3, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"ctrl1b_rows\": [").unwrap();
    for (i, r) in res.ctrl1b_rows.iter().enumerate() {
        let comma = if i + 1 < res.ctrl1b_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"bits\":{},\"n\":{},\"a\":{},\"b\":{},\"l\":{},\"set_size\":{},\"u2\":{:.8},\"u2_null_mean\":{:.8},\"u2_ratio\":{:.6},\"z_u2\":{:.4},\"u3\":{:.8},\"u3_null_mean\":{:.8},\"u3_ratio\":{:.6},\"u3_8_ratio\":{:.4},\"z_u3\":{:.2}}}{}",
            r.bits, r.n, r.a, r.b, r.l, r.set_size, r.u2, r.u2_null_mean, r.u2_ratio, r.z_u2, r.u3, r.u3_null_mean, r.u3_ratio, r.u3_8_ratio, r.z_u3, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"ctrl1c_rows\": [").unwrap();
    for (i, r) in res.ctrl1c_rows.iter().enumerate() {
        let comma = if i + 1 < res.ctrl1c_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"bits\":{},\"p\":{},\"l\":{},\"prime_base_size\":{},\"add_doubling_b\":{:.6},\"add_doubling_rand_mean\":{:.4},\"mul_table_b\":{},\"mul_table_rand_mean\":{:.2},\"mul_table_compression\":{:.6},\"smooth_count\":{},\"smooth_rate\":{:.6},\"rand_m2_density\":{:.6},\"smooth_over_rand_m2\":{:.4}}}{}",
            r.bits, r.p, r.l, r.prime_base_size, r.add_doubling_b, r.add_doubling_rand_mean, r.mul_table_b, r.mul_table_rand_mean, r.mul_table_compression, r.smooth_count, r.smooth_rate, r.rand_m2_density, r.smooth_over_rand_m2, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel2_rows\": [").unwrap();
    for (i, r) in res.panel2_rows.iter().enumerate() {
        let comma = if i + 1 < res.panel2_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"subgroup_order\":{},\"s_int\":{},\"s_ap\":{},\"s_mul\":{},\"cont_x\":{}}}{}",
            r.idx,
            r.bits,
            r.p,
            r.a,
            r.b,
            r.order,
            r.subgroup_order,
            fmt_signal_json(&r.s_int),
            fmt_signal_json(&r.s_ap),
            fmt_signal_json(&r.s_mul),
            fmt_signal_json(&r.cont_x),
            comma
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel3_rows\": [").unwrap();
    for (i, r) in res.panel3_rows.iter().enumerate() {
        let comma = if i + 1 < res.panel3_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"subgroup_order\":{},\"affine_spot_checks_passed\":{},\"s_int\":{},\"s_ap\":{},\"s_mul\":{}}}{}",
            r.idx,
            r.bits,
            r.p,
            r.a,
            r.b,
            r.order,
            r.subgroup_order,
            r.affine_spot_checks_passed,
            fmt_base_json(&r.s_int),
            fmt_base_json(&r.s_ap),
            fmt_base_json(&r.s_mul),
            comma
        )
        .unwrap();
    }
    writeln!(s, "  ]").unwrap();
    writeln!(s, "}}").unwrap();
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--out" => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            other => panic!("unknown argument: {other}"),
        }
    }
    let seeds_path = seeds_path.expect("--seeds <SEEDS.json> required");
    let out_path = out_path.expect("--out <results.json> required");
    let raw = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let manifest = SeedManifest::from_json_str(&raw);

    let res = run_all_panels(&manifest);
    let json = results_to_json(&res);

    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        fs::create_dir_all(parent).expect("create out parent dir");
    }
    fs::write(out_p, json).expect("write results.json");

    eprintln!(
        "Wave 61B completed in {:.3}s | P1A={} P1B={} P1C={} P2={} P3={}",
        res.wall_s,
        res.ctrl1a_rows.len(),
        res.ctrl1b_rows.len(),
        res.ctrl1c_rows.len(),
        res.panel2_rows.len(),
        res.panel3_rows.len()
    );
}
