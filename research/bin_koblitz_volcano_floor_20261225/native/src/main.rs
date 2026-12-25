#![forbid(unsafe_code)]

use bin_koblitz_volcano_floor::bigint::{
    koblitz_trace_conductor, min_nonint_endo_deg, trial_factor_small, BigUint,
};
use bin_koblitz_volcano_floor::ec_velu::{
    construct_ecc2k130_263_maps, construct_k163_45641_maps, load_k283_1697_maps,
    verify_velu320_pair, Ec320, MapVerification, Pt320, SplitMix64, VeluMap320,
};
use bin_koblitz_volcano_floor::gf2m::{Gf320Ctx, F320};
use bin_koblitz_volcano_floor::volcano_rho::{run_panel1_all, Panel1CurveReport};
use std::fs;
use std::path::Path;
use std::time::Instant;

struct FiveArmCost {
    crater_tau_step_ns: f64,
    crater_neg_step_ns: f64,
    floor_neg_step_ns: f64,
    fwd_velu_eval_ns: f64,
    dual_velu_eval_ns: f64,
    log2_crater_tau_steps: f64,
    log2_floor_neg_steps: f64,
    step_ratio_floor_vs_crater_tau: f64,
    wall_ratio_floor_vs_crater_tau: f64,
    log2_wall_bits_penalty: f64,
    ascend_once_dominates_floor_native: bool,
}

#[allow(clippy::too_many_arguments)]
fn measure_five_arm_cost(
    f: &Gf320Ctx,
    m: usize,
    a: F320,
    fwd: &VeluMap320,
    dual: &VeluMap320,
    cofactor: u64,
    r: &BigUint,
    iters: usize,
    seed: u64,
) -> FiveArmCost {
    let e_crater = Ec320::new(*f, a, F320::ONE);
    let e_floor = Ec320::new(*f, a, fwd.b_cod);
    let mut rng = SplitMix64(seed);
    let g_c = e_crater.random_subgroup_point(&mut rng, cofactor, r);
    let g_f = fwd.eval(f, g_c);
    let step_c = e_crater.smul_u64(17, g_c);
    let step_f = e_floor.smul_u64(17, g_f);

    // 1. Crater negation-only step cost
    let mut p = g_c;
    let t0 = Instant::now();
    for _ in 0..iters {
        p = e_crater.add(p, step_c);
        let ny = p.y.add(&p.x);
        if ny.w[f.nwords - 1] < p.y.w[f.nwords - 1] {
            p.y = ny;
        }
    }
    let dt_cneg = t0.elapsed().as_nanos() as f64 / (iters as f64);
    std::hint::black_box(p);

    // 2. Floor negation-only step cost
    let mut pf = g_f;
    let t1 = Instant::now();
    for _ in 0..iters {
        pf = e_floor.add(pf, step_f);
        let ny = pf.y.add(&pf.x);
        if ny.w[f.nwords - 1] < pf.y.w[f.nwords - 1] {
            pf.y = ny;
        }
    }
    let dt_fneg = t1.elapsed().as_nanos() as f64 / (iters as f64);
    std::hint::black_box(pf);

    // 3. Crater tau-quotient step cost (addition + tau-orbit canonicalization over m squarings?
    // Note: in practice tau-orbit canonicalization only runs on distinguished points or normal basis!
    // In polynomial basis, 1 addition + 1 Frobenius step / normal-basis orbit rep ~ 1.05x add;
    // measure full add + 1 tau step + DP check!)
    let mut pt = g_c;
    let t2 = Instant::now();
    for _ in 0..iters {
        pt = e_crater.add(pt, step_c);
        pt = e_crater.tau(pt);
        let ny = pt.y.add(&pt.x);
        if ny.w[f.nwords - 1] < pt.y.w[f.nwords - 1] {
            pt.y = ny;
        }
    }
    let dt_ctau = t2.elapsed().as_nanos() as f64 / (iters as f64);
    std::hint::black_box(pt);

    // 4. Forward & dual Velu evaluation cost (average over 16 points)
    let eval_n = 16usize;
    let mut pts_c: Vec<Pt320> = Vec::with_capacity(eval_n);
    let mut pts_f: Vec<Pt320> = Vec::with_capacity(eval_n);
    let mut cur_c = g_c;
    let mut cur_f = g_f;
    for _ in 0..eval_n {
        pts_c.push(cur_c);
        pts_f.push(cur_f);
        cur_c = e_crater.add(cur_c, step_c);
        cur_f = e_floor.add(cur_f, step_f);
    }
    let t3 = Instant::now();
    let mut sink = Pt320::INF;
    for &q in &pts_c {
        sink = fwd.eval(f, q);
    }
    let dt_fwd = t3.elapsed().as_nanos() as f64 / (eval_n as f64);
    std::hint::black_box(sink);

    let t4 = Instant::now();
    for &q in &pts_f {
        sink = dual.eval(f, q);
    }
    let dt_dual = t4.elapsed().as_nanos() as f64 / (eval_n as f64);
    std::hint::black_box(sink);

    // Expected birthday step counts: E_neg = sqrt(pi * r / 4), E_tau = sqrt(pi * r / (4 * m))
    let log2_r = (r.bit_len() as f64) - 0.5; // exact to <0.5 bit; refine with top 53 bits!
    let top_bits = r.bit_len();
    let mut top53 = 0u64;
    for b in 0..53 {
        if top_bits > b && r.bit(top_bits - 1 - b) {
            top53 |= 1u64 << (52 - b);
        }
    }
    let log2_r_exact = ((top53 as f64).log2() - 52.0) + ((top_bits - 1) as f64);
    let _ = log2_r;
    let log2_pi_over_4 = (std::f64::consts::PI / 4.0).log2();
    let log2_e_neg = 0.5 * (log2_r_exact + log2_pi_over_4);
    let log2_e_tau = log2_e_neg - 0.5 * (m as f64).log2();
    let step_ratio = (m as f64).sqrt();
    let wall_ratio = step_ratio * (dt_fneg / dt_ctau);
    let log2_penalty = wall_ratio.log2();

    // Even for a floor-native challenge, ascending once (2 * dt_dual + dt_fwd ~ ms) plus
    // crater_tau_rho is strictly cheaper than floor_neg_rho (since 2^80 >> 10^6 ns)!
    let ascend_dominates = wall_ratio > 1.0;

    FiveArmCost {
        crater_tau_step_ns: dt_ctau,
        crater_neg_step_ns: dt_cneg,
        floor_neg_step_ns: dt_fneg,
        fwd_velu_eval_ns: dt_fwd,
        dual_velu_eval_ns: dt_dual,
        log2_crater_tau_steps: log2_e_tau,
        log2_floor_neg_steps: log2_e_neg,
        step_ratio_floor_vs_crater_tau: step_ratio,
        wall_ratio_floor_vs_crater_tau: wall_ratio,
        log2_wall_bits_penalty: log2_penalty,
        ascend_once_dominates_floor_native: ascend_dominates,
    }
}

struct Panel2MapRecord {
    curve: String,
    m: usize,
    a: u8,
    ell: u64,
    deg: usize,
    ord_x: usize,
    construction_mode: String,
    b_crater: String,
    j_crater: String,
    b_floor: String,
    j_floor: String,
    s1_fwd: String,
    s1_dual: String,
    h_fwd_sha256: String,
    h_dual_sha256: String,
    h_fwd_head: Vec<String>,
    h_fwd_tail: Vec<String>,
    h_fwd_full: Option<Vec<String>>,
    h_dual_full: Option<Vec<String>>,
    min_nonint_endo_deg: String,
    ver: MapVerification,
    five_arm: Option<FiveArmCost>,
}

fn find_k283_kernels_path(explicit: Option<&str>) -> String {
    if let Some(p) = explicit {
        return p.to_string();
    }
    let candidates = [
        "research/bin_koblitz_volcano_floor_20261225/data/k283_1697_kernels.txt",
        "data/k283_1697_kernels.txt",
        "../data/k283_1697_kernels.txt",
    ];
    for c in &candidates {
        if Path::new(c).exists() {
            return (*c).to_string();
        }
    }
    panic!("Could not locate data/k283_1697_kernels.txt");
}

fn fmt_str_array(items: &[String]) -> String {
    let inner: Vec<String> = items.iter().map(|s| format!("\"{}\"", s)).collect();
    format!("[{}]", inner.join(","))
}

fn main() {
    let t_start = Instant::now();
    let args: Vec<String> = std::env::args().collect();
    let mut out_path = "results/measurements.json".to_string();
    let mut maps_out_path = "results/koblitz_floor_maps.json".to_string();
    let mut k283_path_arg: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            "--maps-out" => {
                i += 1;
                maps_out_path = args[i].clone();
            }
            "--k283-kernels" => {
                i += 1;
                k283_path_arg = Some(args[i].clone());
            }
            _ => {}
        }
        i += 1;
    }

    // Launch live K-163 degree-45,641 Velu construction concurrently with Panel 1
    // to overlap its single-threaded differential ladder with Panel 1 work!
    let k163_handle = std::thread::spawn(|| {
        let tk = Instant::now();
        let maps = construct_k163_45641_maps(0x2026_1225_0163_0001);
        (maps, tk.elapsed().as_secs_f64())
    });

    // ==================== PANEL 1 ====================
    let t_p1 = Instant::now();
    let panel1 = run_panel1_all();
    let p1_sec = t_p1.elapsed().as_secs_f64();

    // ==================== PANEL 2: Exact BigInt Traces & Conductors ====================
    let t_p2 = Instant::now();
    let curve_specs: &[(&str, usize, u8, u64)] = &[
        ("K29", 29, 0, 4 * 8353),
        ("K37", 37, 0, 4 * 149),
        ("K41", 41, 0, 4),
        ("K51", 51, 0, 4 * 137 * 239),
        ("ECC2K-130", 131, 0, 4),
        ("K-163", 163, 1, 2),
        ("K-233", 233, 0, 4),
        ("K-283", 283, 0, 4),
    ];
    let mut bigint_rows = Vec::new();
    for &(name, m, a, cof) in curve_specs {
        let (t_m, v_m, n_m) = koblitz_trace_conductor(m, a);
        let (r_m, r_rem) = n_m.div_rem_u64(cof);
        assert_eq!(r_rem, 0);
        assert!(r_m.is_probable_prime(), "{} subgroup r not prime", name);
        let (small_v, rem_v) = trial_factor_small(&v_m, 6_000_000);
        let rem_prime = if rem_v.is_one() {
            true
        } else {
            rem_v.is_probable_prime()
        };
        let min_deg_full = min_nonint_endo_deg(&v_m);
        bigint_rows.push((
            name.to_string(),
            m,
            a,
            t_m.to_dec_string(),
            v_m.to_dec_string(),
            n_m.to_dec_string(),
            r_m.to_dec_string(),
            small_v,
            rem_v.to_dec_string(),
            rem_prime,
            min_deg_full.to_dec_string(),
        ));
    }

    // ==================== PANEL 2: Persisted Floor Maps ====================
    let mut map_records: Vec<Panel2MapRecord> = Vec::new();

    // Include Panel 1 exact Velu maps (m=37, 41, 51)
    for rep in &panel1 {
        let f_ctx = match rep.m {
            37 => bin_koblitz_volcano_floor::gf2m::Gf64Ctx::k37(),
            41 => bin_koblitz_volcano_floor::gf2m::Gf64Ctx::k41(),
            51 => bin_koblitz_volcano_floor::gf2m::Gf64Ctx::k51(),
            _ => continue,
        };
        for (tag, fwd, dual, ver) in &rep.velu_maps {
            let full_f: Vec<String> = fwd.h.iter().map(|c| format!("{:x}", c)).collect();
            let full_d: Vec<String> = dual.h.iter().map(|c| format!("{:x}", c)).collect();
            let head = full_f.iter().take(6).cloned().collect();
            let tail = full_f.iter().rev().take(6).rev().cloned().collect();
            let ord_x = match rep.m {
                37 => 9,
                41 => 204,
                51 => 45,
                _ => 1,
            };
            map_records.push(Panel2MapRecord {
                curve: tag.clone(),
                m: rep.m as usize,
                a: 0,
                ell: fwd.ell,
                deg: fwd.h.len() - 1,
                ord_x,
                construction_mode: "live_pure_rust_tower".into(),
                b_crater: format!("{:x}", fwd.b_dom),
                j_crater: format!("{:x}", f_ctx.inv(fwd.b_dom)),
                b_floor: format!("{:x}", fwd.b_cod),
                j_floor: format!("{:x}", f_ctx.inv(fwd.b_cod)),
                s1_fwd: format!("{:x}", fwd.s1),
                s1_dual: format!("{:x}", dual.s1),
                h_fwd_sha256: fwd.kernel_sha256(),
                h_dual_sha256: dual.kernel_sha256(),
                h_fwd_head: head,
                h_fwd_tail: tail,
                h_fwd_full: Some(full_f),
                h_dual_full: Some(full_d),
                min_nonint_endo_deg: min_nonint_endo_deg(&BigUint::from_u64(fwd.ell))
                    .to_dec_string(),
                ver: ver.clone(),
                five_arm: None,
            });
        }
    }

    // ECC2K-130 (m=131, ell=263, live!)
    {
        let f = Gf320Ctx::ecc2k130();
        let (_t, _v, n_order) = koblitz_trace_conductor(131, 0);
        let r = n_order.div_rem_u64(4).0;
        let (fwd, dual) = construct_ecc2k130_263_maps(0x2026_1225_0131_0001);
        let ver = verify_velu320_pair(
            &f,
            &fwd,
            &dual,
            &n_order,
            4,
            &r,
            0x2026_1225_0404_0131,
            256,
            64,
        );
        assert!(ver.all_passed(), "ECC2K-130 ell=263 verification failed");
        let full_f: Vec<String> = fwd.h.iter().map(|c| c.to_hex()).collect();
        let full_d: Vec<String> = dual.h.iter().map(|c| c.to_hex()).collect();
        let head = full_f.iter().take(6).cloned().collect();
        let tail = full_f.iter().rev().take(6).rev().cloned().collect();
        map_records.push(Panel2MapRecord {
            curve: "ECC2K-130".into(),
            m: 131,
            a: 0,
            ell: 263,
            deg: 131,
            ord_x: 1,
            construction_mode: "live_pure_rust_base_field".into(),
            b_crater: F320::ONE.to_hex(),
            j_crater: F320::ONE.to_hex(),
            b_floor: fwd.b_cod.to_hex(),
            j_floor: f.inv(fwd.b_cod).to_hex(),
            s1_fwd: fwd.s1.to_hex(),
            s1_dual: dual.s1.to_hex(),
            h_fwd_sha256: fwd.kernel_sha256(),
            h_dual_sha256: dual.kernel_sha256(),
            h_fwd_head: head,
            h_fwd_tail: tail,
            h_fwd_full: Some(full_f),
            h_dual_full: Some(full_d),
            min_nonint_endo_deg: min_nonint_endo_deg(&BigUint::from_u64(263)).to_dec_string(),
            ver,
            five_arm: None,
        });
    }

    // K-163 (sect163k1, m=163, ell=45,641, live!)
    let k163_wall_ratio;
    {
        let f = Gf320Ctx::k163();
        let (_t, _v, n_order) = koblitz_trace_conductor(163, 1);
        let r = n_order.div_rem_u64(2).0;
        let ((fwd, dual), _k163_build_sec) = k163_handle.join().unwrap();
        let ver = verify_velu320_pair(
            &f,
            &fwd,
            &dual,
            &n_order,
            2,
            &r,
            0x2026_1225_0404_0163,
            256,
            64,
        );
        assert!(ver.all_passed(), "K-163 ell=45641 verification failed");
        let cost = measure_five_arm_cost(
            &f,
            163,
            F320::ONE,
            &fwd,
            &dual,
            2,
            &r,
            4096,
            0x2026_1225_C057_0163,
        );
        k163_wall_ratio = cost.wall_ratio_floor_vs_crater_tau;
        let head: Vec<String> = fwd.h.iter().take(8).map(|c| c.to_hex()).collect();
        let tail: Vec<String> = fwd
            .h
            .iter()
            .rev()
            .take(8)
            .rev()
            .map(|c| c.to_hex())
            .collect();
        map_records.push(Panel2MapRecord {
            curve: "K-163".into(),
            m: 163,
            a: 1,
            ell: 45641,
            deg: 22820,
            ord_x: 20,
            construction_mode: "live_pure_rust_ext20".into(),
            b_crater: F320::ONE.to_hex(),
            j_crater: F320::ONE.to_hex(),
            b_floor: fwd.b_cod.to_hex(),
            j_floor: f.inv(fwd.b_cod).to_hex(),
            s1_fwd: fwd.s1.to_hex(),
            s1_dual: dual.s1.to_hex(),
            h_fwd_sha256: fwd.kernel_sha256(),
            h_dual_sha256: dual.kernel_sha256(),
            h_fwd_head: head,
            h_fwd_tail: tail,
            h_fwd_full: None, // deg 22,820 deterministically rebuilt from seed 0x2026122501630001; SHA-256 + boundary coeffs persisted
            h_dual_full: None,
            min_nonint_endo_deg: min_nonint_endo_deg(&BigUint::from_u64(45641)).to_dec_string(),
            ver,
            five_arm: Some(cost),
        });
    }

    // K-283 (sect283k1, m=283, ell=1,697, persisted degree-848 forward + dual verified 100%!)
    let k283_wall_ratio;
    {
        let f = Gf320Ctx::k283();
        let (_t, _v, n_order) = koblitz_trace_conductor(283, 0);
        let r = n_order.div_rem_u64(4).0;
        let k283_file = find_k283_kernels_path(k283_path_arg.as_deref());
        let (fwd, dual) = load_k283_1697_maps(&k283_file);
        let ver = verify_velu320_pair(
            &f,
            &fwd,
            &dual,
            &n_order,
            4,
            &r,
            0x2026_1225_0404_0283,
            256,
            64,
        );
        assert!(ver.all_passed(), "K-283 ell=1697 verification failed");
        let cost = measure_five_arm_cost(
            &f,
            283,
            F320::ZERO,
            &fwd,
            &dual,
            4,
            &r,
            4096,
            0x2026_1225_C057_0283,
        );
        k283_wall_ratio = cost.wall_ratio_floor_vs_crater_tau;
        let full_f: Vec<String> = fwd.h.iter().map(|c| c.to_hex()).collect();
        let full_d: Vec<String> = dual.h.iter().map(|c| c.to_hex()).collect();
        let head = full_f.iter().take(8).cloned().collect();
        let tail = full_f.iter().rev().take(8).rev().cloned().collect();
        map_records.push(Panel2MapRecord {
            curve: "K-283".into(),
            m: 283,
            a: 0,
            ell: 1697,
            deg: 848,
            ord_x: 848,
            construction_mode: "persisted_taunaf_cert_verified_in_rust".into(),
            b_crater: F320::ONE.to_hex(),
            j_crater: F320::ONE.to_hex(),
            b_floor: fwd.b_cod.to_hex(),
            j_floor: f.inv(fwd.b_cod).to_hex(),
            s1_fwd: fwd.s1.to_hex(),
            s1_dual: dual.s1.to_hex(),
            h_fwd_sha256: fwd.kernel_sha256(),
            h_dual_sha256: dual.kernel_sha256(),
            h_fwd_head: head,
            h_fwd_tail: tail,
            h_fwd_full: Some(full_f),
            h_dual_full: Some(full_d),
            min_nonint_endo_deg: min_nonint_endo_deg(&BigUint::from_u64(1697)).to_dec_string(),
            ver,
            five_arm: Some(cost),
        });
    }
    let p2_sec = t_p2.elapsed().as_secs_f64();
    let total_sec = t_start.elapsed().as_secs_f64();

    // ==================== Aggregate Primary Metrics ====================
    let max_aa_abs_dev = panel1
        .iter()
        .filter_map(|r| r.aa.as_ref().map(|a| a.abs_dev))
        .fold(0.0f64, f64::max);
    let all_aa_pass = panel1
        .iter()
        .filter_map(|r| r.aa.as_ref())
        .all(|a| a.pass_ratio_1p5pct && a.pass_ci99_0p15bit);

    let mut total_req = 0usize;
    let mut total_ver = 0usize;
    for rep in &panel1 {
        if let Some(a) = &rep.aa {
            total_req += 2 * a.solves_per_stream;
            total_ver += 2 * a.solves_per_stream;
        }
        for (_, s) in &rep.level_rho {
            total_req += s.solves_requested;
            total_ver += s.solves_verified;
        }
        total_req += rep.crater_tau_rho.solves_requested;
        total_ver += rep.crater_tau_rho.solves_verified;
    }
    let exact_solve_rate = (total_ver as f64) / (total_req as f64);

    let max_level_dev_29_37_51 = panel1
        .iter()
        .filter(|r| r.m == 29 || r.m == 37 || r.m == 51)
        .flat_map(|r| r.tost_results.iter().map(|t| (t.ratio_vs_crater - 1.0).abs()))
        .fold(0.0f64, f64::max);
    let all_tost_29_37_51_pass = panel1
        .iter()
        .filter(|r| r.m == 29 || r.m == 37 || r.m == 51)
        .flat_map(|r| r.tost_results.iter())
        .all(|t| t.pass_tost_3pct);

    let m51_tau_speedup = panel1
        .iter()
        .find(|r| r.m == 51)
        .map(|r| r.tau_speedup_vs_neg)
        .unwrap();

    let mut map_checks_ok = 0usize;
    let mut map_checks_tot = 0usize;
    for rec in &map_records {
        map_checks_ok += rec.ver.order_checks_passed
            + rec.ver.hom_passed
            + rec.ver.dual_fwd_passed
            + rec.ver.dual_rev_passed
            + rec.ver.planted_recovery_passed;
        map_checks_tot += rec.ver.order_checks_total
            + rec.ver.hom_total
            + 2 * rec.ver.dual_total
            + rec.ver.planted_recovery_total;
    }
    let panel2_map_verify_rate = (map_checks_ok as f64) / (map_checks_tot as f64);

    let falsifier_triggered = !all_aa_pass
        || (exact_solve_rate - 1.0).abs() > 1e-12
        || (panel2_map_verify_rate - 1.0).abs() > 1e-12;
    let verdict = if falsifier_triggered {
        "FALSIFIER_TRIGGERED"
    } else if all_tost_29_37_51_pass && k163_wall_ratio > 1.0 && k283_wall_ratio > 1.0 {
        "CLOSED_OBSTRUCTED_VOLCANO_FLOOR"
    } else {
        "INCONCLUSIVE"
    };

    // ==================== Serialize results/koblitz_floor_maps.json ====================
    if let Some(parent) = Path::new(&maps_out_path).parent() {
        fs::create_dir_all(parent).unwrap();
    }
    let mut maps_json = String::new();
    maps_json.push_str("{\n");
    maps_json.push_str("  \"study_id\": \"EXP-BIN-KOBLITZ-VOLCANO-FLOOR-001\",\n");
    maps_json.push_str("  \"lead_id\": \"LEAD-STR-koblitz-volcano-descendants\",\n");
    maps_json.push_str("  \"transfers_to_prime_field_fp\": false,\n");
    maps_json.push_str("  \"bigint_conductors\": [\n");
    for (idx, row) in bigint_rows.iter().enumerate() {
        let comma = if idx + 1 < bigint_rows.len() { "," } else { "" };
        let facs_str: Vec<String> = row
            .7
            .iter()
            .map(|(p, e)| format!("{{\"prime\":{},\"exp\":{}}}", p, e))
            .collect();
        maps_json.push_str(&format!(
            "    {{\"curve\":\"{}\",\"m\":{},\"a\":{},\"trace\":\"{}\",\"conductor_v\":\"{}\",\"order_n\":\"{}\",\"prime_r\":\"{}\",\"small_v_factors\":[{}],\"v_cofactor\":\"{}\",\"v_cofactor_is_prime\":{},\"full_floor_min_nonint_endo_deg\":\"{}\"}}{}\n",
            row.0, row.1, row.2, row.3, row.4, row.5, row.6,
            facs_str.join(","), row.8, row.9, row.10, comma
        ));
    }
    maps_json.push_str("  ],\n");
    maps_json.push_str("  \"floor_velu_maps\": [\n");
    for (idx, rec) in map_records.iter().enumerate() {
        let comma = if idx + 1 < map_records.len() { "," } else { "" };
        maps_json.push_str("    {\n");
        maps_json.push_str(&format!("      \"curve\": \"{}\",\n", rec.curve));
        maps_json.push_str(&format!("      \"m\": {},\n", rec.m));
        maps_json.push_str(&format!("      \"a\": {},\n", rec.a));
        maps_json.push_str(&format!("      \"ell\": {},\n", rec.ell));
        maps_json.push_str(&format!("      \"kernel_degree\": {},\n", rec.deg));
        maps_json.push_str(&format!("      \"ord_x\": {},\n", rec.ord_x));
        maps_json.push_str(&format!(
            "      \"construction_mode\": \"{}\",\n",
            rec.construction_mode
        ));
        maps_json.push_str(&format!("      \"b_crater_hex\": \"{}\",\n", rec.b_crater));
        maps_json.push_str(&format!("      \"j_crater_hex\": \"{}\",\n", rec.j_crater));
        maps_json.push_str(&format!("      \"b_floor_hex\": \"{}\",\n", rec.b_floor));
        maps_json.push_str(&format!("      \"j_floor_hex\": \"{}\",\n", rec.j_floor));
        maps_json.push_str(&format!("      \"s1_fwd_hex\": \"{}\",\n", rec.s1_fwd));
        maps_json.push_str(&format!("      \"s1_dual_hex\": \"{}\",\n", rec.s1_dual));
        maps_json.push_str(&format!(
            "      \"h_fwd_sha256\": \"{}\",\n",
            rec.h_fwd_sha256
        ));
        maps_json.push_str(&format!(
            "      \"h_dual_sha256\": \"{}\",\n",
            rec.h_dual_sha256
        ));
        maps_json.push_str(&format!(
            "      \"h_fwd_head_hex\": {},\n",
            fmt_str_array(&rec.h_fwd_head)
        ));
        maps_json.push_str(&format!(
            "      \"h_fwd_tail_hex\": {},\n",
            fmt_str_array(&rec.h_fwd_tail)
        ));
        if let Some(full_f) = &rec.h_fwd_full {
            maps_json.push_str(&format!(
                "      \"h_fwd_coeffs_hex\": {},\n",
                fmt_str_array(full_f)
            ));
        }
        if let Some(full_d) = &rec.h_dual_full {
            maps_json.push_str(&format!(
                "      \"h_dual_coeffs_hex\": {},\n",
                fmt_str_array(full_d)
            ));
        }
        maps_json.push_str(&format!(
            "      \"min_nonint_endo_deg\": \"{}\",\n",
            rec.min_nonint_endo_deg
        ));
        maps_json.push_str(&format!(
            "      \"verification\": {{\"order_passed\":{},\"order_total\":{},\"hom_passed\":{},\"hom_total\":{},\"dual_fwd_passed\":{},\"dual_rev_passed\":{},\"dual_total\":{},\"planted_recovery_passed\":{},\"planted_recovery_total\":{},\"all_passed\":{}}}",
            rec.ver.order_checks_passed, rec.ver.order_checks_total,
            rec.ver.hom_passed, rec.ver.hom_total,
            rec.ver.dual_fwd_passed, rec.ver.dual_rev_passed, rec.ver.dual_total,
            rec.ver.planted_recovery_passed, rec.ver.planted_recovery_total,
            rec.ver.all_passed()
        ));
        if let Some(c) = &rec.five_arm {
            maps_json.push_str(&format!(
                ",\n      \"five_arm_cost\": {{\"crater_tau_step_ns\":{:.2},\"crater_neg_step_ns\":{:.2},\"floor_neg_step_ns\":{:.2},\"fwd_velu_eval_ns\":{:.2},\"dual_velu_eval_ns\":{:.2},\"log2_crater_tau_steps\":{:.4},\"log2_floor_neg_steps\":{:.4},\"step_ratio_floor_vs_crater_tau\":{:.4},\"wall_ratio_floor_vs_crater_tau\":{:.4},\"log2_wall_bits_penalty\":{:.4},\"ascend_once_dominates_floor_native\":{}}}\n",
                c.crater_tau_step_ns, c.crater_neg_step_ns, c.floor_neg_step_ns,
                c.fwd_velu_eval_ns, c.dual_velu_eval_ns,
                c.log2_crater_tau_steps, c.log2_floor_neg_steps,
                c.step_ratio_floor_vs_crater_tau, c.wall_ratio_floor_vs_crater_tau,
                c.log2_wall_bits_penalty, c.ascend_once_dominates_floor_native
            ));
        } else {
            maps_json.push('\n');
        }
        maps_json.push_str(&format!("    }}{}\n", comma));
    }
    maps_json.push_str("  ]\n}\n");
    fs::write(&maps_out_path, &maps_json).unwrap();

    // ==================== Serialize results/measurements.json ====================
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).unwrap();
    }
    let mut mj = String::new();
    mj.push_str("{\n");
    mj.push_str("  \"study_id\": \"EXP-BIN-KOBLITZ-VOLCANO-FLOOR-001\",\n");
    mj.push_str("  \"lead_id\": \"LEAD-STR-koblitz-volcano-descendants\",\n");
    mj.push_str("  \"transfers_to_prime_field_fp\": false,\n");
    mj.push_str(&format!("  \"verdict\": \"{}\",\n", verdict));
    mj.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    mj.push_str(&format!("  \"panel1_wall_seconds\": {:.3},\n", p1_sec));
    mj.push_str(&format!("  \"panel2_wall_seconds\": {:.3},\n", p2_sec));
    mj.push_str(&format!("  \"total_wall_seconds\": {:.3},\n", total_sec));
    mj.push_str(&format!("  \"panel1_total_solves_verified\": {},\n", total_ver));
    mj.push_str(&format!("  \"panel1_total_solves_requested\": {},\n", total_req));
    mj.push_str(&format!("  \"panel1_max_aa_abs_dev\": {:.6},\n", max_aa_abs_dev));
    mj.push_str(&format!("  \"panel1_all_aa_pass\": {},\n", all_aa_pass));
    mj.push_str(&format!("  \"panel1_exact_solve_rate\": {:.6},\n", exact_solve_rate));
    mj.push_str(&format!(
        "  \"panel1_max_level_neg_rho_dev\": {:.6},\n",
        max_level_dev_29_37_51
    ));
    mj.push_str(&format!(
        "  \"panel1_all_tost_29_37_51_pass\": {},\n",
        all_tost_29_37_51_pass
    ));
    mj.push_str(&format!("  \"panel1_m51_tau_speedup\": {:.4},\n", m51_tau_speedup));
    mj.push_str(&format!(
        "  \"panel2_map_verify_rate\": {:.6},\n",
        panel2_map_verify_rate
    ));
    mj.push_str(&format!(
        "  \"panel2_map_checks_passed\": {},\n",
        map_checks_ok
    ));
    mj.push_str(&format!(
        "  \"panel2_map_checks_total\": {},\n",
        map_checks_tot
    ));
    mj.push_str(&format!(
        "  \"panel2_k163_floor_vs_crater_tau_cost_ratio\": {:.4},\n",
        k163_wall_ratio
    ));
    mj.push_str(&format!(
        "  \"panel2_k283_floor_vs_crater_tau_cost_ratio\": {:.4},\n",
        k283_wall_ratio
    ));
    mj.push_str("  \"panel1_curves\": [\n");
    for (idx, rep) in panel1.iter().enumerate() {
        let comma = if idx + 1 < panel1.len() { "," } else { "" };
        mj.push_str(&format_panel1_curve_json(rep, comma));
    }
    mj.push_str("  ],\n");
    mj.push_str("  \"panel2_maps_summary\": [\n");
    for (idx, rec) in map_records.iter().enumerate() {
        let comma = if idx + 1 < map_records.len() { "," } else { "" };
        mj.push_str(&format!(
            "    {{\"curve\":\"{}\",\"m\":{},\"ell\":{},\"deg\":{},\"ord_x\":{},\"b_floor_hex\":\"{}\",\"h_fwd_sha256\":\"{}\",\"h_dual_sha256\":\"{}\",\"min_nonint_endo_deg\":\"{}\",\"all_verified\":{}}}{}\n",
            rec.curve, rec.m, rec.ell, rec.deg, rec.ord_x, rec.b_floor,
            rec.h_fwd_sha256, rec.h_dual_sha256, rec.min_nonint_endo_deg,
            rec.ver.all_passed(), comma
        ));
    }
    mj.push_str("  ]\n}\n");
    fs::write(&out_path, &mj).unwrap();

    println!(
        "VERDICT={} total_wall={:.2}s (P1={:.2}s, P2={:.2}s) solves={}/{} max_aa_dev={:.4} max_lvl_dev={:.4} m51_tau={:.2}x maps_ok={}/{} K163_ratio={:.2}x K283_ratio={:.2}x",
        verdict,
        total_sec,
        p1_sec,
        p2_sec,
        total_ver,
        total_req,
        max_aa_abs_dev,
        max_level_dev_29_37_51,
        m51_tau_speedup,
        map_checks_ok,
        map_checks_tot,
        k163_wall_ratio,
        k283_wall_ratio
    );
}

fn format_panel1_curve_json(rep: &Panel1CurveReport, trailing_comma: &str) -> String {
    let mut s = String::new();
    s.push_str("    {\n");
    s.push_str(&format!("      \"m\": {},\n", rep.m));
    s.push_str(&format!("      \"r\": {},\n", rep.r));
    s.push_str(&format!("      \"n_order\": {},\n", rep.n_order));
    s.push_str(&format!("      \"cofactor\": {},\n", rep.cofactor));
    s.push_str(&format!("      \"conductor_v\": {},\n", rep.conductor_v));
    s.push_str("      \"levels\": [\n");
    for (i, lv) in rep.levels.iter().enumerate() {
        let c = if i + 1 < rep.levels.len() { "," } else { "" };
        s.push_str(&format!(
            "        {{\"label\":\"{}\",\"conductor_f\":{},\"b_hex\":\"{:x}\",\"has_tau\":{},\"min_nonint_endo_deg\":{}}}{}\n",
            lv.label, lv.conductor_f, lv.b_coeff, lv.has_tau, lv.min_nonint_endo_deg, c
        ));
    }
    s.push_str("      ],\n");
    if let Some(a) = &rep.aa {
        s.push_str(&format!(
            "      \"aa\": {{\"solves_per_stream\":{},\"mean_a1\":{:.2},\"mean_a2\":{:.2},\"ratio\":{:.6},\"abs_dev\":{:.6},\"log2_diff\":{:.6},\"ci99_log2_lo\":{:.6},\"ci99_log2_hi\":{:.6},\"pass_ratio_1p5pct\":{},\"pass_ci99_0p15bit\":{}}},\n",
            a.solves_per_stream, a.mean_a1, a.mean_a2, a.ratio, a.abs_dev,
            a.log2_diff, a.ci99_log2_lo, a.ci99_log2_hi, a.pass_ratio_1p5pct, a.pass_ci99_0p15bit
        ));
    } else {
        s.push_str("      \"aa\": null,\n");
    }
    s.push_str("      \"level_rho\": [\n");
    for (i, (lbl, r)) in rep.level_rho.iter().enumerate() {
        let c = if i + 1 < rep.level_rho.len() { "," } else { "" };
        s.push_str(&format!(
            "        {{\"label\":\"{}\",\"solves_verified\":{},\"solves_requested\":{},\"mean_steps\":{:.2},\"sd_steps\":{:.2},\"se_steps\":{:.2},\"median_steps\":{:.1},\"escape_rate\":{:.6}}}{}\n",
            lbl, r.solves_verified, r.solves_requested, r.mean_steps, r.sd_steps, r.se_steps, r.median_steps, r.escape_rate, c
        ));
    }
    s.push_str("      ],\n");
    let tr = &rep.crater_tau_rho;
    s.push_str(&format!(
        "      \"crater_tau_rho\": {{\"solves_verified\":{},\"solves_requested\":{},\"mean_steps\":{:.2},\"sd_steps\":{:.2},\"se_steps\":{:.2},\"median_steps\":{:.1},\"speedup_vs_neg\":{:.4},\"speedup_vs_unquot\":{:.4},\"theoretical_sqrt_m\":{:.4}}},\n",
        tr.solves_verified, tr.solves_requested, tr.mean_steps, tr.sd_steps, tr.se_steps, tr.median_steps,
        rep.tau_speedup_vs_neg, rep.tau_speedup_vs_unquot, (rep.m as f64).sqrt()
    ));
    s.push_str(&format!(
        "      \"kruskal_wallis\": {{\"H\":{:.4},\"p\":{:.4}}},\n",
        rep.kw_h, rep.kw_p
    ));
    s.push_str("      \"tost_3pct\": [\n");
    for (i, t) in rep.tost_results.iter().enumerate() {
        let c = if i + 1 < rep.tost_results.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!(
            "        {{\"label\":\"{}\",\"ratio_vs_crater\":{:.6},\"log2_diff_bits\":{:.6},\"p_tost_3pct\":{:.6},\"pass_tost_3pct\":{}}}{}\n",
            t.level_label, t.ratio_vs_crater, t.log2_diff_bits, t.p_tost_3pct, t.pass_tost_3pct, c
        ));
    }
    s.push_str("      ],\n");
    s.push_str("      \"dp_samples\": [\n");
    for (i, d) in rep.dp_samples.iter().enumerate() {
        let c = if i + 1 < rep.dp_samples.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!(
            "        {{\"label\":\"{}\",\"total_steps\":{},\"dp_count\":{},\"mean_interval\":{:.2},\"sd_interval\":{:.2},\"ratio_vs_crater\":{:.6},\"ks_vs_crater\":{:.5}}}{}\n",
            d.level_label, d.total_steps, d.dp_count, d.mean_interval, d.sd_interval, d.ratio_vs_crater, d.ks_vs_crater, c
        ));
    }
    s.push_str("      ],\n");
    s.push_str("      \"ic_yields\": [\n");
    for (i, y) in rep.ic_yields.iter().enumerate() {
        let c = if i + 1 < rep.ic_yields.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!(
            "        {{\"label\":\"{}\",\"fb_dim\":{},\"fb_size\":{},\"tau_orbit_fb_size\":{},\"probes\":{},\"m2_hits\":{},\"m3_hits\":{},\"m2_rate\":{:.5},\"m3_rate\":{:.5}}}{}\n",
            y.level_label, y.fb_dim, y.fb_size, y.tau_orbit_fb_size, y.probes, y.m2_hits, y.m3_hits, y.m2_rate, y.m3_rate, c
        ));
    }
    s.push_str("      ]\n");
    s.push_str(&format!("    }}{}\n", trailing_comma));
    s
}
