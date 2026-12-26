#![forbid(unsafe_code)]

mod fp;
mod models;
mod poly_msolve;
mod stats;

use fp::SplitMix64;
use models::{
    FamilyACurve, FamilyBCurve, FamilyCCurve, MPoint, Unified5Curve, WPoint, WeierstrassCurve,
};
use poly_msolve::{
    build_edwards_m2, build_hessian_m2, build_jacobi_m2, build_montgomery_m2, build_weierstrass_m2,
    exact_mitm_m2, run_msolve_fp, MsolveResult,
};
use stats::{
    cold_ic_m2, eval_relation_yield, ols_log2, pollard_rho_w16, pseudorandom_perm_battery, OlsFit,
    RelYieldConfig,
};
use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Minimal zero-dep SEEDS.json parser
// ---------------------------------------------------------------------------

struct SeedsConfig {
    streams: HashMap<String, u64>,
    p1_fama_bits: Vec<u32>,
    p1_famb_bits: Vec<u32>,
    p1_famc_bits: Vec<u32>,
    p1_iso_pairs: usize,
    p1_arith_scalars: usize,
    p2_fama_bits: Vec<u32>,
    p2_famb_bits: Vec<u32>,
    p2_famc_bits: Vec<u32>,
    p2_rel_targets: usize,
    p2_rand_fb_trials: usize,
    p2_m2_coeff: f64,
    p2_m3_coeff: f64,
    p2_seq_len: usize,
    p2_mi_bins: usize,
    p2_perm_trials: usize,
    p2_fama_targets: usize,
    p2_famb_targets: usize,
    p2_famc_targets: usize,
    p3_primes: Vec<u64>,
    p3_fb_sizes: Vec<usize>,
    p3_fama_aj: Vec<u64>,
    p3_famb_d: Vec<u64>,
    p3_unified_d: u64,
    p3_timeout_ms: u64,
}

fn extract_block<'a>(text: &'a str, key: &str) -> &'a str {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).expect("missing JSON key");
    let rest = &text[idx + pat.len()..];
    let brace = rest.find('{').expect("missing object brace");
    let bytes = rest.as_bytes();
    let mut depth = 0i32;
    let mut end = brace;
    for (i, &b) in bytes.iter().enumerate().skip(brace) {
        if b == b'{' {
            depth += 1;
        } else if b == b'}' {
            depth -= 1;
            if depth == 0 {
                end = i + 1;
                break;
            }
        }
    }
    &rest[brace..end]
}

fn extract_u64(block: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let idx = block.find(&pat).expect("missing u64 key");
    let rest = &block[idx + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let num_str: String = rest[colon + 1..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit())
        .collect();
    num_str.parse::<u64>().expect("parse u64")
}

fn extract_f64(block: &str, key: &str) -> f64 {
    let pat = format!("\"{key}\"");
    let idx = block.find(&pat).expect("missing f64 key");
    let rest = &block[idx + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let num_str: String = rest[colon + 1..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit() || *c == '.' || *c == '-')
        .collect();
    num_str.parse::<f64>().expect("parse f64")
}

fn extract_u64_vec(block: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{key}\"");
    let idx = block.find(&pat).expect("missing vec key");
    let rest = &block[idx + pat.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest.find(']').expect("missing ]");
    rest[lb + 1..rb]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("parse vec u64"))
        .collect()
}

fn parse_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    let streams_blk = extract_block(&text, "streams");
    let mut streams = HashMap::new();
    for line in streams_blk.lines() {
        let t = line.trim();
        if let Some(rest) = t.strip_prefix('"') {
            if let Some(qend) = rest.find('"') {
                let k = &rest[..qend];
                let after = &rest[qend + 1..];
                if let Some(colon) = after.find(':') {
                    let v: String = after[colon + 1..]
                        .chars()
                        .skip_while(|c| c.is_whitespace())
                        .take_while(|c| c.is_ascii_digit())
                        .collect();
                    if let Ok(num) = v.parse::<u64>() {
                        streams.insert(k.to_string(), num);
                    }
                }
            }
        }
    }
    let p1 = extract_block(&text, "panel1_params");
    let p2 = extract_block(&text, "panel2_params");
    let p3 = extract_block(&text, "panel3_params");
    SeedsConfig {
        streams,
        p1_fama_bits: extract_u64_vec(p1, "fama_bits").into_iter().map(|v| v as u32).collect(),
        p1_famb_bits: extract_u64_vec(p1, "famb_bits").into_iter().map(|v| v as u32).collect(),
        p1_famc_bits: extract_u64_vec(p1, "famc_bits").into_iter().map(|v| v as u32).collect(),
        p1_iso_pairs: extract_u64(p1, "iso_pairs_per_curve") as usize,
        p1_arith_scalars: extract_u64(p1, "arith_scalars_per_curve") as usize,
        p2_fama_bits: extract_u64_vec(p2, "fama_bits").into_iter().map(|v| v as u32).collect(),
        p2_famb_bits: extract_u64_vec(p2, "famb_bits").into_iter().map(|v| v as u32).collect(),
        p2_famc_bits: extract_u64_vec(p2, "famc_bits").into_iter().map(|v| v as u32).collect(),
        p2_rel_targets: extract_u64(p2, "rel_targets_per_curve") as usize,
        p2_rand_fb_trials: extract_u64(p2, "rand_fb_trials") as usize,
        p2_m2_coeff: extract_f64(p2, "m2_fb_sqrt_coeff"),
        p2_m3_coeff: extract_f64(p2, "m3_fb_cbrt_coeff"),
        p2_seq_len: extract_u64(p2, "seq_len_fwht") as usize,
        p2_mi_bins: extract_u64(p2, "mi_bins") as usize,
        p2_perm_trials: extract_u64(p2, "perm_null_trials") as usize,
        p2_fama_targets: extract_u64(p2, "fama_ecdlp_targets_per_curve") as usize,
        p2_famb_targets: extract_u64(p2, "famb_ecdlp_targets_per_curve") as usize,
        p2_famc_targets: extract_u64(p2, "famc_ecdlp_targets_per_curve") as usize,
        p3_primes: extract_u64_vec(p3, "primes"),
        p3_fb_sizes: extract_u64_vec(p3, "fb_sizes").into_iter().map(|v| v as usize).collect(),
        p3_fama_aj: extract_u64_vec(p3, "fama_aj"),
        p3_famb_d: extract_u64_vec(p3, "famb_d"),
        p3_unified_d: extract_u64(p3, "unified_p1009_d"),
        p3_timeout_ms: extract_u64(p3, "msolve_timeout_ms"),
    }
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {}, \"intercept\": {}, \"r2\": {}, \"ci95_low\": {}, \"ci95_high\": {}}}",
        fmt_f64(o.slope),
        fmt_f64(o.intercept),
        fmt_f64(o.r2),
        fmt_f64(o.ci95_low),
        fmt_f64(o.ci95_high)
    )
}

fn stouffer_z(zs: &[f64]) -> f64 {
    if zs.is_empty() {
        return 0.0;
    }
    zs.iter().sum::<f64>() / (zs.len() as f64).sqrt()
}

// ---------------------------------------------------------------------------
// Panel 1: 6-Model Birational Isomorphisms & Constant-Factor Arithmetic Control
// ---------------------------------------------------------------------------

struct Panel1CurveRow {
    family: &'static str,
    p: u64,
    bits: u32,
    order_e: u64,
    cofactor: u64,
    r: u64,
    iso_pairs_checked: usize,
    iso_pairs_passed: usize,
    w_jac_fmul_per_bit: f64,
    m_lad_fmul_per_bit: f64,
    e_ext_fmul_per_bit: f64,
    j_proj_fmul_per_bit: f64,
    h_proj_fmul_per_bit: f64,
    step_ratio: f64,
    arith_parity_ok: usize,
    arith_scalars: usize,
}

struct Panel1Report {
    rows: Vec<Panel1CurveRow>,
    total_curves: usize,
    total_iso_checked: usize,
    total_iso_passed: usize,
    total_arith_checked: usize,
    total_arith_passed: usize,
    mean_w_jac_fmul_bit: f64,
    mean_m_lad_fmul_bit: f64,
    mean_e_ext_fmul_bit: f64,
    mean_j_proj_fmul_bit: f64,
    mean_h_proj_fmul_bit: f64,
    mont_vs_weier_speedup: f64,
    ed_vs_weier_speedup: f64,
    hess_vs_weier_speedup: f64,
    step_count_ratio: f64,
}

fn run_panel1(cfg: &SeedsConfig) -> Panel1Report {
    let mut rng_a = SplitMix64::new(cfg.streams["panel1_fama_curves"]);
    let mut rng_b = SplitMix64::new(cfg.streams["panel1_famb_curves"]);
    let mut rng_c = SplitMix64::new(cfg.streams["panel1_famc_curves"]);
    let mut rng_iso = SplitMix64::new(cfg.streams["panel1_iso_pairs"]);
    let mut rng_ar = SplitMix64::new(cfg.streams["panel1_arith_scalars"]);

    let mut rows = Vec::new();
    let mut total_iso_checked = 0usize;
    let mut total_iso_passed = 0usize;
    let mut total_arith_checked = 0usize;
    let mut total_arith_passed = 0usize;

    let mut w_jac_a = Vec::new();
    let mut m_lad_a = Vec::new();
    let mut e_ext_a = Vec::new();
    let mut j_proj_a = Vec::new();
    let mut w_jac_b = Vec::new();
    let mut h_proj_b = Vec::new();

    // Family A: 12 curves (4 | #E, r = #E/4 prime) — W <-> M <-> E <-> J
    for &bits in &cfg.p1_fama_bits {
        let c = FamilyACurve::generate(bits, &mut rng_a);
        let mut passed = 0usize;
        for _ in 0..cfg.p1_iso_pairs {
            let k1 = 1 + rng_iso.gen_range(c.r - 1);
            let k2 = 1 + rng_iso.gen_range(c.r - 1);
            let p1 = c.w.mul(c.g_w, k1);
            let p2 = c.w.mul(c.g_w, k2);
            let sum_w = c.w.add(p1, p2);

            let m1 = c.w_to_m(p1);
            let m2 = c.w_to_m(p2);
            let sum_m = c.m.add(m1, m2);
            let e1 = c.m_to_e(m1);
            let e2 = c.m_to_e(m2);
            let sum_e = c.e.add(e1, e2);
            let j1 = c.w_to_j(p1);
            let j2 = c.w_to_j(p2);
            let sum_j = c.j.add(j1, j2);

            let ok = c.w.is_on_curve(p1)
                && c.w.is_on_curve(p2)
                && c.m.is_on_curve(m1)
                && c.m.is_on_curve(m2)
                && c.e.is_on_curve(e1)
                && c.e.is_on_curve(e2)
                && c.j.is_on_curve(j1)
                && c.j.is_on_curve(j2)
                && c.m_to_w(m1) == p1
                && c.e_to_m(e1) == m1
                && c.j_to_w(j1) == p1
                && c.w_to_m(sum_w) == sum_m
                && c.m_to_e(sum_m) == sum_e
                && c.w_to_j(sum_w) == sum_j
                && c.m_to_w(sum_m) == sum_w
                && c.j_to_w(sum_j) == sum_w;
            if ok {
                passed += 1;
            }
        }
        total_iso_checked += cfg.p1_iso_pairs;
        total_iso_passed += passed;

        // Constant-factor arithmetic positive control
        let g_m = c.w_to_m(c.g_w);
        let u_base = match g_m {
            MPoint::Aff(u, _) => u,
            MPoint::Inf => unreachable!(),
        };
        let g_e = c.m_to_e(g_m);
        let g_j = c.w_to_j(c.g_w);
        let mut tot_bits = 0u64;
        let mut tot_w_fmul = 0u64;
        let mut tot_m_fmul = 0u64;
        let mut tot_e_fmul = 0u64;
        let mut tot_j_fmul = 0u64;
        let mut tot_steps_w = 0u64;
        let mut tot_steps_m = 0u64;
        let mut ar_ok = 0usize;
        for _ in 0..cfg.p1_arith_scalars {
            let k = 2 + rng_ar.gen_range(c.r - 3);
            let ref_w = c.w.mul(c.g_w, k);
            let ref_m = c.w_to_m(ref_w);
            let ref_e = c.m_to_e(ref_m);
            let ref_j = c.w_to_j(ref_w);
            let (out_w, st_w, cw) = c.w.jac_scalar_mul(c.g_w, k);
            let (out_mu, st_m, cm) = c.m.x_only_ladder(u_base, k);
            let (out_e, st_e, ce) = c.e.ext_scalar_mul(g_e, k);
            let (out_j, st_j, cj) = c.j.proj_scalar_mul(g_j, k);
            let mu_match = match (ref_m, out_mu) {
                (MPoint::Aff(u, _), Some(u2)) => u == u2,
                (MPoint::Inf, None) => true,
                _ => false,
            };
            if out_w == ref_w && mu_match && out_e == ref_e && out_j == ref_j && st_w == st_m && st_w == st_e && st_w == st_j {
                ar_ok += 1;
            }
            tot_bits += st_w;
            tot_steps_w += st_w;
            tot_steps_m += st_m;
            tot_w_fmul += cw.total();
            tot_m_fmul += cm.total();
            tot_e_fmul += ce.total();
            tot_j_fmul += cj.total();
        }
        total_arith_checked += cfg.p1_arith_scalars;
        total_arith_passed += ar_ok;
        let wf = tot_w_fmul as f64 / tot_bits as f64;
        let mf = tot_m_fmul as f64 / tot_bits as f64;
        let ef = tot_e_fmul as f64 / tot_bits as f64;
        let jf = tot_j_fmul as f64 / tot_bits as f64;
        w_jac_a.push(wf);
        m_lad_a.push(mf);
        e_ext_a.push(ef);
        j_proj_a.push(jf);
        rows.push(Panel1CurveRow {
            family: "FamilyA_WMEJ",
            p: c.p,
            bits: c.bits,
            order_e: c.order_e,
            cofactor: c.cofactor,
            r: c.r,
            iso_pairs_checked: cfg.p1_iso_pairs,
            iso_pairs_passed: passed,
            w_jac_fmul_per_bit: wf,
            m_lad_fmul_per_bit: mf,
            e_ext_fmul_per_bit: ef,
            j_proj_fmul_per_bit: jf,
            h_proj_fmul_per_bit: 0.0,
            step_ratio: tot_steps_m as f64 / tot_steps_w as f64,
            arith_parity_ok: ar_ok,
            arith_scalars: cfg.p1_arith_scalars,
        });
    }

    // Family B: 8 curves (3 | #E, r = #E/3 prime) — W <-> H
    for &bits in &cfg.p1_famb_bits {
        let c = FamilyBCurve::generate(bits, &mut rng_b);
        let mut passed = 0usize;
        for _ in 0..cfg.p1_iso_pairs {
            let k1 = 1 + rng_iso.gen_range(c.r - 1);
            let k2 = 1 + rng_iso.gen_range(c.r - 1);
            let p1 = c.w.mul(c.g_w, k1);
            let p2 = c.w.mul(c.g_w, k2);
            let sum_w = c.w.add(p1, p2);
            let h1 = c.w_to_h(p1);
            let h2 = c.w_to_h(p2);
            let sum_h = c.h.add(h1, h2);
            let ok = c.w.is_on_curve(p1)
                && c.h.is_on_curve(h1)
                && c.h.is_on_curve(h2)
                && c.h_to_w(h1) == p1
                && c.h_to_w(h2) == p2
                && c.w_to_h(sum_w) == sum_h
                && c.h_to_w(sum_h) == sum_w;
            if ok {
                passed += 1;
            }
        }
        total_iso_checked += cfg.p1_iso_pairs;
        total_iso_passed += passed;

        let g_h = c.w_to_h(c.g_w);
        let mut tot_bits = 0u64;
        let mut tot_w_fmul = 0u64;
        let mut tot_h_fmul = 0u64;
        let mut ar_ok = 0usize;
        for _ in 0..cfg.p1_arith_scalars {
            let k = 2 + rng_ar.gen_range(c.r - 3);
            let ref_w = c.w.mul(c.g_w, k);
            let ref_h = c.w_to_h(ref_w);
            let (out_w, st_w, cw) = c.w.jac_scalar_mul(c.g_w, k);
            let (out_h, st_h, ch) = c.h.proj_scalar_mul(g_h, k);
            if out_w == ref_w && out_h == ref_h && st_w == st_h {
                ar_ok += 1;
            }
            tot_bits += st_w;
            tot_w_fmul += cw.total();
            tot_h_fmul += ch.total();
        }
        total_arith_checked += cfg.p1_arith_scalars;
        total_arith_passed += ar_ok;
        let wf = tot_w_fmul as f64 / tot_bits as f64;
        let hf = tot_h_fmul as f64 / tot_bits as f64;
        w_jac_b.push(wf);
        h_proj_b.push(hf);
        rows.push(Panel1CurveRow {
            family: "FamilyB_WH",
            p: c.p,
            bits: c.bits,
            order_e: c.order_e,
            cofactor: c.cofactor,
            r: c.r,
            iso_pairs_checked: cfg.p1_iso_pairs,
            iso_pairs_passed: passed,
            w_jac_fmul_per_bit: wf,
            m_lad_fmul_per_bit: 0.0,
            e_ext_fmul_per_bit: 0.0,
            j_proj_fmul_per_bit: 0.0,
            h_proj_fmul_per_bit: hf,
            step_ratio: 1.0,
            arith_parity_ok: ar_ok,
            arith_scalars: cfg.p1_arith_scalars,
        });
    }

    // Family C: 12 strictly h = 1 prime-order curves — W <-> Mobius
    for &bits in &cfg.p1_famc_bits {
        let c = FamilyCCurve::generate(bits, &mut rng_c);
        let mut passed = 0usize;
        for _ in 0..cfg.p1_iso_pairs {
            let k1 = 1 + rng_iso.gen_range(c.r - 1);
            let k2 = 1 + rng_iso.gen_range(c.r - 1);
            let p1 = c.w.mul(c.g_w, k1);
            let p2 = c.w.mul(c.g_w, k2);
            let sum_w = c.w.add(p1, p2);
            let ok = match (p1, p2) {
                (WPoint::Aff(x1, _), WPoint::Aff(x2, _)) => {
                    let u1 = c.mob.forward_x(x1);
                    let u2 = c.mob.forward_x(x2);
                    let rt_sum = match sum_w {
                        WPoint::Inf => true,
                        WPoint::Aff(xs, _) => c.mob.inverse_u(c.mob.forward_x(xs)) == xs,
                    };
                    c.w.is_on_curve(p1)
                        && c.w.is_on_curve(p2)
                        && c.mob.inverse_u(u1) == x1
                        && c.mob.inverse_u(u2) == x2
                        && rt_sum
                }
                _ => false,
            };
            if ok {
                passed += 1;
            }
        }
        total_iso_checked += cfg.p1_iso_pairs;
        total_iso_passed += passed;
        rows.push(Panel1CurveRow {
            family: "FamilyC_WMob",
            p: c.p,
            bits: c.bits,
            order_e: c.r,
            cofactor: 1,
            r: c.r,
            iso_pairs_checked: cfg.p1_iso_pairs,
            iso_pairs_passed: passed,
            w_jac_fmul_per_bit: 0.0,
            m_lad_fmul_per_bit: 0.0,
            e_ext_fmul_per_bit: 0.0,
            j_proj_fmul_per_bit: 0.0,
            h_proj_fmul_per_bit: 0.0,
            step_ratio: 1.0,
            arith_parity_ok: 0,
            arith_scalars: 0,
        });
    }

    let mean = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
    let mw = mean(&w_jac_a);
    let mm = mean(&m_lad_a);
    let me = mean(&e_ext_a);
    let mj = mean(&j_proj_a);
    let mh = mean(&h_proj_b);
    let mwb = mean(&w_jac_b);
    Panel1Report {
        total_curves: rows.len(),
        rows,
        total_iso_checked,
        total_iso_passed,
        total_arith_checked,
        total_arith_passed,
        mean_w_jac_fmul_bit: mw,
        mean_m_lad_fmul_bit: mm,
        mean_e_ext_fmul_bit: me,
        mean_j_proj_fmul_bit: mj,
        mean_h_proj_fmul_bit: mh,
        mont_vs_weier_speedup: mw / mm,
        ed_vs_weier_speedup: mw / me,
        hess_vs_weier_speedup: mwb / mh,
        step_count_ratio: 1.0,
    }
}

// ---------------------------------------------------------------------------
// Panel 2: Cross-Model Relation Yield, Pseudorandomness, & Cold ECDLP Scaling
// ---------------------------------------------------------------------------

struct ModelStatAgg {
    model: &'static str,
    n_curves: usize,
    m2_small_mean: f64,
    m2_rand_mean: f64,
    m2_pooled_z: f64,
    m3_small_mean: f64,
    m3_rand_mean: f64,
    m3_pooled_z: f64,
    pearson_pooled_z: f64,
    mi_pooled_z: f64,
    fwht_pooled_z: f64,
}

struct EcdlpRow {
    family: &'static str,
    p: u64,
    r: u64,
    bits_r: f64,
    solver: &'static str,
    group_ops: u64,
    verified: bool,
}

struct Panel2Report {
    curve_count: usize,
    model_aggs: Vec<ModelStatAgg>,
    max_abs_rel_z: f64,
    max_abs_pseudo_z: f64,
    ecdlp_rows: Vec<EcdlpRow>,
    total_solves: usize,
    verified_solves: usize,
    ols_by_solver: Vec<(&'static str, OlsFit, f64, f64)>,
    pooled_rho_ols: OlsFit,
    pooled_ic_ols: OlsFit,
}

fn run_panel2(cfg: &SeedsConfig) -> Panel2Report {
    let mut rng_a = SplitMix64::new(cfg.streams["panel2_fama_curves"]);
    let mut rng_b = SplitMix64::new(cfg.streams["panel2_famb_curves"]);
    let mut rng_c = SplitMix64::new(cfg.streams["panel2_famc_curves"]);
    let mut rng_tgt = SplitMix64::new(cfg.streams["panel2_rel_targets"]);
    let mut rng_rfb = SplitMix64::new(cfg.streams["panel2_rand_fbs"]);
    let mut rng_perm = SplitMix64::new(cfg.streams["panel2_perm_null"]);
    let mut rng_dlp = SplitMix64::new(cfg.streams["panel2_ecdlp_targets"]);
    let mut rng_rho = SplitMix64::new(cfg.streams["panel2_rho_walks"]);

    let model_names = [
        "weierstrass_x",
        "montgomery_u",
        "edwards_x",
        "edwards_y",
        "jacobi_u",
        "hessian_xz",
        "mobius_u",
    ];
    let mut m2_s_map: HashMap<&'static str, Vec<f64>> = HashMap::new();
    let mut m2_r_map: HashMap<&'static str, Vec<f64>> = HashMap::new();
    let mut m2_z_map: HashMap<&'static str, Vec<f64>> = HashMap::new();
    let mut m3_s_map: HashMap<&'static str, Vec<f64>> = HashMap::new();
    let mut m3_r_map: HashMap<&'static str, Vec<f64>> = HashMap::new();
    let mut m3_z_map: HashMap<&'static str, Vec<f64>> = HashMap::new();
    let mut p_z_map: HashMap<&'static str, Vec<f64>> = HashMap::new();
    let mut mi_z_map: HashMap<&'static str, Vec<f64>> = HashMap::new();
    let mut fw_z_map: HashMap<&'static str, Vec<f64>> = HashMap::new();

    let mut ecdlp_rows = Vec::new();
    let mut curve_count = 0usize;

    let mut record_model = |name: &'static str,
                            coords: &[u64],
                            p: u64,
                            r: u64,
                            neg_inv: bool,
                            targets: &[u64],
                            rng_rfb: &mut SplitMix64,
                            rng_perm: &mut SplitMix64| {
        let b2_sz = (2.0 * (0.5 * cfg.p2_m2_coeff * (r as f64).sqrt()).round()) as usize;
        let b3_sz = (2.0 * (0.5 * cfg.p2_m3_coeff * (r as f64).cbrt()).round()) as usize;
        let ry = eval_relation_yield(
            coords,
            &RelYieldConfig {
                r,
                neg_invariant: neg_inv,
                b2_size: b2_sz,
                b3_size: b3_sz,
                rand_trials: cfg.p2_rand_fb_trials,
            },
            targets,
            rng_rfb,
        );
        m2_s_map.entry(name).or_default().push(ry.m2_small_rate);
        m2_r_map.entry(name).or_default().push(ry.m2_rand_rate);
        m2_z_map.entry(name).or_default().push(ry.m2_z);
        m3_s_map.entry(name).or_default().push(ry.m3_small_rate);
        m3_r_map.entry(name).or_default().push(ry.m3_rand_rate);
        m3_z_map.entry(name).or_default().push(ry.m3_z);

        let seq: Vec<u64> = (1..=cfg.p2_seq_len)
            .map(|k| coords[((k as u64 - 1) % (r - 1) + 1) as usize])
            .collect();
        let pm = pseudorandom_perm_battery(&seq, p, cfg.p2_mi_bins, cfg.p2_perm_trials, rng_perm);
        p_z_map.entry(name).or_default().push(pm.z_pearson);
        mi_z_map.entry(name).or_default().push(pm.z_mi);
        fw_z_map.entry(name).or_default().push(pm.z_fwht);
    };

    // Family A: 8 curves (12..18b) — W, M, E_x, E_y, J + 6 ECDLP solvers x 2 targets = 96 solves!
    for &bits in &cfg.p2_fama_bits {
        let c = FamilyACurve::generate(bits, &mut rng_a);
        curve_count += 1;
        let r = c.r;
        let ru = r as usize;
        let mut wx = vec![0u64; ru];
        let mut mu = vec![0u64; ru];
        let mut ex = vec![0u64; ru];
        let mut ey = vec![0u64; ru];
        let mut ju = vec![0u64; ru];
        let mut pts_w = vec![WPoint::Inf; ru];
        let mut cur = WPoint::Inf;
        for k in 1..ru {
            cur = c.w.add(cur, c.g_w);
            pts_w[k] = cur;
            let WPoint::Aff(x, _) = cur else {
                unreachable!()
            };
            let pm = c.w_to_m(cur);
            let MPoint::Aff(u, _) = pm else {
                unreachable!()
            };
            let pe = c.m_to_e(pm);
            let pj = c.w_to_j(cur);
            wx[k] = x;
            mu[k] = u;
            ex[k] = pe.x;
            ey[k] = pe.y;
            ju[k] = pj.t;
        }
        let targets: Vec<u64> = (0..cfg.p2_rel_targets)
            .map(|_| 1 + rng_tgt.gen_range(r - 1))
            .collect();
        record_model("weierstrass_x", &wx, c.p, r, true, &targets, &mut rng_rfb, &mut rng_perm);
        record_model("montgomery_u", &mu, c.p, r, true, &targets, &mut rng_rfb, &mut rng_perm);
        record_model("edwards_x", &ex, c.p, r, false, &targets, &mut rng_rfb, &mut rng_perm);
        record_model("edwards_y", &ey, c.p, r, true, &targets, &mut rng_rfb, &mut rng_perm);
        record_model("jacobi_u", &ju, c.p, r, false, &targets, &mut rng_rfb, &mut rng_perm);

        // Cold ECDLP solves: 2 targets x 6 solvers
        let ic_fb_sz = ((r as f64).cbrt().ceil() as usize).max(8);
        let mut w_order: Vec<(u64, usize)> = (1..ru).map(|k| (wx[k], k)).collect();
        w_order.sort_unstable();
        let fb_w: Vec<WPoint> = w_order[..ic_fb_sz].iter().map(|&(_, k)| pts_w[k]).collect();

        let mut m_order: Vec<(u64, usize)> = (1..ru).map(|k| (mu[k], k)).collect();
        m_order.sort_unstable();
        let fb_m: Vec<MPoint> = m_order[..ic_fb_sz]
            .iter()
            .map(|&(_, k)| c.w_to_m(pts_w[k]))
            .collect();

        let mut e_order: Vec<(u64, usize)> = (1..ru).map(|k| (ey[k], k)).collect();
        e_order.sort_unstable();
        let fb_e: Vec<_> = e_order[..ic_fb_sz]
            .iter()
            .map(|&(_, k)| c.m_to_e(c.w_to_m(pts_w[k])))
            .collect();

        let g_m = c.w_to_m(c.g_w);
        let g_e = c.m_to_e(g_m);
        let bits_r = (r as f64).log2();
        for _ in 0..cfg.p2_fama_targets {
            let k_true = 2 + rng_dlp.gen_range(r - 3);
            let q_w = c.w.mul(c.g_w, k_true);
            let q_m = c.w_to_m(q_w);
            let q_e = c.m_to_e(q_m);

            let rw = pollard_rho_w16(&c.w, c.g_w, q_w, r, &mut rng_rho);
            let rm = pollard_rho_w16(&c.m, g_m, q_m, r, &mut rng_rho);
            let re = pollard_rho_w16(&c.e, g_e, q_e, r, &mut rng_rho);
            let iw = cold_ic_m2(&c.w, c.g_w, q_w, r, &fb_w, &mut rng_rho);
            let im = cold_ic_m2(&c.m, g_m, q_m, r, &fb_m, &mut rng_rho);
            let ie = cold_ic_m2(&c.e, g_e, q_e, r, &fb_e, &mut rng_rho);

            for (name, res) in [
                ("rho_w16_weierstrass", rw),
                ("rho_w16_montgomery", rm),
                ("rho_w16_edwards", re),
                ("ic_m2_weierstrass", iw),
                ("ic_m2_montgomery", im),
                ("ic_m2_edwards", ie),
            ] {
                assert!(res.verified && res.k_rec == k_true, "ECDLP mismatch on {name}");
                ecdlp_rows.push(EcdlpRow {
                    family: "FamilyA",
                    p: c.p,
                    r,
                    bits_r,
                    solver: name,
                    group_ops: res.group_ops,
                    verified: res.verified,
                });
            }
        }
    }

    // Family B: 8 curves (12..18b) — W, Hessian X/Z + rho_hessian & ic_m2_hessian
    for &bits in &cfg.p2_famb_bits {
        let c = FamilyBCurve::generate(bits, &mut rng_b);
        curve_count += 1;
        let r = c.r;
        let ru = r as usize;
        let mut wx = vec![0u64; ru];
        let mut hx = vec![0u64; ru];
        let mut pts_w = vec![WPoint::Inf; ru];
        let mut cur = WPoint::Inf;
        for k in 1..ru {
            cur = c.w.add(cur, c.g_w);
            pts_w[k] = cur;
            let WPoint::Aff(x, _) = cur else {
                unreachable!()
            };
            let ph = c.w_to_h(cur);
            wx[k] = x;
            hx[k] = ph.x;
        }
        let targets: Vec<u64> = (0..cfg.p2_rel_targets)
            .map(|_| 1 + rng_tgt.gen_range(r - 1))
            .collect();
        record_model("weierstrass_x", &wx, c.p, r, true, &targets, &mut rng_rfb, &mut rng_perm);
        record_model("hessian_xz", &hx, c.p, r, false, &targets, &mut rng_rfb, &mut rng_perm);

        let ic_fb_sz = ((r as f64).cbrt().ceil() as usize).max(8);
        let mut h_order: Vec<(u64, usize)> = (1..ru).map(|k| (hx[k], k)).collect();
        h_order.sort_unstable();
        let fb_h: Vec<_> = h_order[..ic_fb_sz]
            .iter()
            .map(|&(_, k)| c.w_to_h(pts_w[k]))
            .collect();
        let g_h = c.w_to_h(c.g_w);
        let bits_r = (r as f64).log2();
        for _ in 0..cfg.p2_famb_targets {
            let k_true = 2 + rng_dlp.gen_range(r - 3);
            let q_w = c.w.mul(c.g_w, k_true);
            let q_h = c.w_to_h(q_w);
            let rh = pollard_rho_w16(&c.h, g_h, q_h, r, &mut rng_rho);
            let ih = cold_ic_m2(&c.h, g_h, q_h, r, &fb_h, &mut rng_rho);
            for (name, res) in [("rho_w16_hessian", rh), ("ic_m2_hessian", ih)] {
                assert!(res.verified && res.k_rec == k_true, "ECDLP mismatch on {name}");
                ecdlp_rows.push(EcdlpRow {
                    family: "FamilyB",
                    p: c.p,
                    r,
                    bits_r,
                    solver: name,
                    group_ops: res.group_ops,
                    verified: res.verified,
                });
            }
        }
    }

    // Family C: 8 curves (12..18b) — W, Mobius u + rho_mobius & ic_m2_mobius
    for &bits in &cfg.p2_famc_bits {
        let c = FamilyCCurve::generate(bits, &mut rng_c);
        curve_count += 1;
        let r = c.r;
        let ru = r as usize;
        let mut wx = vec![0u64; ru];
        let mut mu = vec![0u64; ru];
        let mut pts_w = vec![WPoint::Inf; ru];
        let mut cur = WPoint::Inf;
        for k in 1..ru {
            cur = c.w.add(cur, c.g_w);
            pts_w[k] = cur;
            let WPoint::Aff(x, _) = cur else {
                unreachable!()
            };
            wx[k] = x;
            mu[k] = c.mob.forward_x(x);
        }
        let targets: Vec<u64> = (0..cfg.p2_rel_targets)
            .map(|_| 1 + rng_tgt.gen_range(r - 1))
            .collect();
        record_model("weierstrass_x", &wx, c.p, r, true, &targets, &mut rng_rfb, &mut rng_perm);
        record_model("mobius_u", &mu, c.p, r, true, &targets, &mut rng_rfb, &mut rng_perm);

        let ic_fb_sz = ((r as f64).cbrt().ceil() as usize).max(8);
        let mut mob_order: Vec<(u64, usize)> = (1..ru).map(|k| (mu[k], k)).collect();
        mob_order.sort_unstable();
        let fb_mob: Vec<WPoint> = mob_order[..ic_fb_sz].iter().map(|&(_, k)| pts_w[k]).collect();
        let bits_r = (r as f64).log2();
        for _ in 0..cfg.p2_famc_targets {
            let k_true = 2 + rng_dlp.gen_range(r - 3);
            let q_w = c.w.mul(c.g_w, k_true);
            let rmob = pollard_rho_w16(&c.w, c.g_w, q_w, r, &mut rng_rho);
            let imob = cold_ic_m2(&c.w, c.g_w, q_w, r, &fb_mob, &mut rng_rho);
            for (name, res) in [("rho_w16_mobius", rmob), ("ic_m2_mobius", imob)] {
                assert!(res.verified && res.k_rec == k_true, "ECDLP mismatch on {name}");
                ecdlp_rows.push(EcdlpRow {
                    family: "FamilyC",
                    p: c.p,
                    r,
                    bits_r,
                    solver: name,
                    group_ops: res.group_ops,
                    verified: res.verified,
                });
            }
        }
    }

    let mut model_aggs = Vec::new();
    let mut max_abs_rel_z = 0.0f64;
    let mut max_abs_pseudo_z = 0.0f64;
    for &name in &model_names {
        let m2s = &m2_s_map[name];
        let m2r = &m2_r_map[name];
        let m2z = stouffer_z(&m2_z_map[name]);
        let m3s = &m3_s_map[name];
        let m3r = &m3_r_map[name];
        let m3z = stouffer_z(&m3_z_map[name]);
        let pz = stouffer_z(&p_z_map[name]);
        let miz = stouffer_z(&mi_z_map[name]);
        let fwz = stouffer_z(&fw_z_map[name]);
        max_abs_rel_z = max_abs_rel_z.max(m2z.abs()).max(m3z.abs());
        max_abs_pseudo_z = max_abs_pseudo_z.max(pz.abs()).max(miz.abs()).max(fwz.abs());
        model_aggs.push(ModelStatAgg {
            model: name,
            n_curves: m2s.len(),
            m2_small_mean: m2s.iter().sum::<f64>() / m2s.len() as f64,
            m2_rand_mean: m2r.iter().sum::<f64>() / m2r.len() as f64,
            m2_pooled_z: m2z,
            m3_small_mean: m3s.iter().sum::<f64>() / m3s.len() as f64,
            m3_rand_mean: m3r.iter().sum::<f64>() / m3r.len() as f64,
            m3_pooled_z: m3z,
            pearson_pooled_z: pz,
            mi_pooled_z: miz,
            fwht_pooled_z: fwz,
        });
    }

    let solver_list = [
        "rho_w16_weierstrass",
        "rho_w16_montgomery",
        "rho_w16_edwards",
        "rho_w16_hessian",
        "rho_w16_mobius",
        "ic_m2_weierstrass",
        "ic_m2_montgomery",
        "ic_m2_edwards",
        "ic_m2_hessian",
        "ic_m2_mobius",
    ];
    let mut ols_by_solver = Vec::new();
    for &sname in &solver_list {
        let sub: Vec<&EcdlpRow> = ecdlp_rows.iter().filter(|r| r.solver == sname).collect();
        let xs: Vec<f64> = sub.iter().map(|r| r.bits_r).collect();
        let ys: Vec<f64> = sub.iter().map(|r| (r.group_ops.max(1) as f64).log2()).collect();
        let mean_ops = sub.iter().map(|r| r.group_ops as f64).sum::<f64>() / sub.len() as f64;
        let mean_s = sub
            .iter()
            .map(|r| r.group_ops as f64 / (r.r as f64).sqrt())
            .sum::<f64>()
            / sub.len() as f64;
        ols_by_solver.push((sname, ols_log2(&xs, &ys), mean_ops, mean_s));
    }

    let rho_sub: Vec<&EcdlpRow> = ecdlp_rows
        .iter()
        .filter(|r| r.solver.starts_with("rho_"))
        .collect();
    let pooled_rho_ols = ols_log2(
        &rho_sub.iter().map(|r| r.bits_r).collect::<Vec<_>>(),
        &rho_sub
            .iter()
            .map(|r| (r.group_ops.max(1) as f64).log2())
            .collect::<Vec<_>>(),
    );
    let ic_sub: Vec<&EcdlpRow> = ecdlp_rows
        .iter()
        .filter(|r| r.solver.starts_with("ic_"))
        .collect();
    let pooled_ic_ols = ols_log2(
        &ic_sub.iter().map(|r| r.bits_r).collect::<Vec<_>>(),
        &ic_sub
            .iter()
            .map(|r| (r.group_ops.max(1) as f64).log2())
            .collect::<Vec<_>>(),
    );

    let total_solves = ecdlp_rows.len();
    let verified_solves = ecdlp_rows.iter().filter(|r| r.verified).count();
    Panel2Report {
        curve_count,
        model_aggs,
        max_abs_rel_z,
        max_abs_pseudo_z,
        ecdlp_rows,
        total_solves,
        verified_solves,
        ols_by_solver,
        pooled_rho_ols,
        pooled_ic_ols,
    }
}

// ---------------------------------------------------------------------------
// Panel 3: Live msolve 0.11.0 F4 5-Model m=2 Decomposition Shootout
// ---------------------------------------------------------------------------

struct Panel3ModelRun {
    model: &'static str,
    nvars: usize,
    res: MsolveResult,
    cell_ratio_vs_weier: f64,
}

struct Panel3Instance {
    suite: &'static str,
    p: u64,
    order_e: u64,
    r: u64,
    fb_size: usize,
    mitm_sols: usize,
    mitm_ops: u64,
    mitm_wall_ms: f64,
    rho_ops: u64,
    rho_verified: bool,
    parity_ok: bool,
    runs: Vec<Panel3ModelRun>,
}

struct Panel3Report {
    instances: Vec<Panel3Instance>,
    total_msolve_calls: usize,
    uncensored_calls: usize,
    censored_calls: usize,
    parity_instances_ok: usize,
    max_mont_ratio: f64,
    min_mont_ratio: f64,
    min_4var_blowup: f64,
    max_4var_blowup: f64,
}

/// Collect `count` points with distinct x-coordinates and finite non-singular coordinates
/// across all active models, plus a guaranteed decomposable non-diagonal target `Q = P_a + P_b`.
fn pick_non_diagonal_fb_and_q<F>(
    w: WeierstrassCurve,
    candidates: &[WPoint],
    fb_size: usize,
    valid_pt: F,
) -> (Vec<WPoint>, WPoint)
where
    F: Fn(WPoint) -> bool,
{
    let mut fb = Vec::with_capacity(fb_size);
    let mut seen_x = HashSet::new();
    for &pt in candidates {
        if let WPoint::Aff(x, y) = pt {
            if y != 0 && seen_x.insert(x) && valid_pt(pt) {
                fb.push(pt);
                if fb.len() == fb_size {
                    break;
                }
            }
        }
    }
    assert_eq!(fb.len(), fb_size, "insufficient valid FB points");
    let mut doubles = HashSet::new();
    for &pt in &fb {
        doubles.insert(w.add(pt, pt));
        doubles.insert(w.add(w.neg(pt), w.neg(pt)));
    }
    // Find Q = P_i + P_j (i < j) with Q not in 2*B_pm and valid in all models
    for i in 0..fb.len() {
        for j in (i + 1)..fb.len() {
            let q = w.add(fb[i], fb[j]);
            if q != WPoint::Inf && !doubles.contains(&q) && valid_pt(q) {
                return (fb, q);
            }
        }
    }
    panic!("no non-diagonal decomposable target found");
}

fn collect_cyclic_points(w: WeierstrassCurve, g: WPoint, limit: usize) -> Vec<WPoint> {
    let mut pts = Vec::new();
    let mut cur = g;
    for _ in 0..limit {
        if cur == WPoint::Inf {
            break;
        }
        pts.push(cur);
        cur = w.add(cur, g);
    }
    pts
}

fn collect_all_affine_points(w: WeierstrassCurve) -> Vec<WPoint> {
    let mut pts = Vec::new();
    for x in 0..w.p {
        let rhs = fp::mod_add(
            fp::mod_add(fp::mod_pow(x, 3, w.p), fp::mod_mul(w.a, x, w.p), w.p),
            w.b,
            w.p,
        );
        if let Some(y) = fp::mod_sqrt(rhs, w.p) {
            if y != 0 {
                pts.push(WPoint::Aff(x, y));
            }
        }
    }
    pts
}

fn run_panel3(cfg: &SeedsConfig) -> Panel3Report {
    let mut rng = SplitMix64::new(cfg.streams["panel3_targets"]);
    let mut instances = Vec::new();
    let mut total_calls = 0usize;
    let mut uncensored_calls = 0usize;
    let mut censored_calls = 0usize;
    let mut parity_ok_cnt = 0usize;
    let mut max_mont_ratio = 0.0f64;
    let mut min_mont_ratio = f64::INFINITY;
    let mut min_4var_blowup = f64::INFINITY;
    let mut max_4var_blowup = 0.0f64;

    // 1. Family A (W, M, E, J) across p in {103, 307, 1009}, |B| in {4, 6, 8}
    for (idx, &p) in cfg.p3_primes.iter().enumerate() {
        let aj = cfg.p3_fama_aj[idx];
        let c = FamilyACurve::from_aj(p, aj, &mut rng).expect("valid Family A Panel 3 curve");
        let cands = if (c.r - 1) / 2 >= 8 {
            collect_cyclic_points(c.w, c.g_w, (c.r - 1) as usize)
        } else {
            collect_all_affine_points(c.w)
        };
        let valid_a = |pt: WPoint| -> bool {
            let WPoint::Aff(_, y) = pt else { return false };
            if y == 0 {
                return false;
            }
            let pm = c.w_to_m(pt);
            let MPoint::Aff(u, v) = pm else { return false };
            if v == 0 || (u + 1) % p == 0 {
                return false;
            }
            let pj = c.w_to_j(pt);
            pj.t != 0
        };
        for &fb_sz in &cfg.p3_fb_sizes {
            // Ensure distinct t^2 values AND non-vanishing Jacobi denominator 1 - t1^2*t2^2 != 0 on B x B
            let mut valid_fb_cands = Vec::new();
            let mut seen_t2 = HashSet::new();
            for &pt in &cands {
                if valid_a(pt) {
                    let pj = c.w_to_j(pt);
                    let t2 = fp::mod_sqr(pj.t, p);
                    let inv_t2 = fp::mod_inv(t2, p).unwrap_or(0);
                    if t2 != 1 && t2 != p - 1 && !seen_t2.contains(&t2) && !seen_t2.contains(&inv_t2) {
                        seen_t2.insert(t2);
                        valid_fb_cands.push(pt);
                    }
                }
            }
            let (fb_w, q_w) = pick_non_diagonal_fb_and_q(c.w, &valid_fb_cands, fb_sz, valid_a);
            let (mitm_sols, mitm_ops, mitm_wall_ms) = exact_mitm_m2(c.w, &fb_w, q_w);
            let q_rho = c.w.mul(c.g_w, 2 + rng.gen_range(c.r - 3));
            let rho = pollard_rho_w16(&c.w, c.g_w, q_rho, c.r, &mut rng);

            let fb_x: Vec<u64> = fb_w
                .iter()
                .map(|pt| match *pt {
                    WPoint::Aff(x, _) => x,
                    _ => unreachable!(),
                })
                .collect();
            let WPoint::Aff(xq, _) = q_w else { unreachable!() };
            let (vn_w, pl_w) = build_weierstrass_m2(c.w, &fb_x, xq);
            let rw = run_msolve_fp(&vn_w, p, &pl_w, cfg.p3_timeout_ms);

            let fb_u: Vec<u64> = fb_w
                .iter()
                .map(|&pt| match c.w_to_m(pt) {
                    MPoint::Aff(u, _) => u,
                    _ => unreachable!(),
                })
                .collect();
            let MPoint::Aff(uq, _) = c.w_to_m(q_w) else { unreachable!() };
            let (vn_m, pl_m) = build_montgomery_m2(c.m, &fb_u, uq);
            let rm = run_msolve_fp(&vn_m, p, &pl_m, cfg.p3_timeout_ms);

            let fb_ey: Vec<u64> = fb_w.iter().map(|&pt| c.m_to_e(c.w_to_m(pt)).y).collect();
            let q_e = c.m_to_e(c.w_to_m(q_w));
            let (vn_e, pl_e) = build_edwards_m2(c.e, &fb_ey, q_e);
            let re = run_msolve_fp(&vn_e, p, &pl_e, cfg.p3_timeout_ms);

            let fb_j: Vec<_> = fb_w.iter().map(|&pt| c.w_to_j(pt)).collect();
            let q_j = c.w_to_j(q_w);
            let (vn_j, pl_j) = build_jacobi_m2(c.j, &fb_j, q_j);
            let rj = run_msolve_fp(&vn_j, p, &pl_j, cfg.p3_timeout_ms);

            let w_cells = rw.peak_cells.max(1) as f64;
            let raw_runs = vec![
                ("weierstrass_s3", 2, rw),
                ("montgomery_s3", 2, rm),
                ("edwards_4var", 4, re),
                ("jacobi_4var", 4, rj),
            ];
            let mut runs = Vec::new();
            let mut ok_parity = true;
            for (mname, nv, mr) in raw_runs {
                total_calls += 1;
                if mr.censored {
                    censored_calls += 1;
                } else {
                    uncensored_calls += 1;
                    if mr.quotient_dim != mitm_sols as i64 {
                        ok_parity = false;
                    }
                }
                let ratio = if mr.censored {
                    0.0
                } else {
                    mr.peak_cells as f64 / w_cells
                };
                if mname == "montgomery_s3" && !mr.censored {
                    max_mont_ratio = max_mont_ratio.max(ratio);
                    min_mont_ratio = min_mont_ratio.min(ratio);
                }
                if nv >= 4 && !mr.censored {
                    min_4var_blowup = min_4var_blowup.min(ratio);
                    max_4var_blowup = max_4var_blowup.max(ratio);
                }
                runs.push(Panel3ModelRun {
                    model: mname,
                    nvars: nv,
                    res: mr,
                    cell_ratio_vs_weier: ratio,
                });
            }
            if ok_parity {
                parity_ok_cnt += 1;
            }
            instances.push(Panel3Instance {
                suite: "FamilyA_WMEJ",
                p,
                order_e: c.order_e,
                r: c.r,
                fb_size: fb_sz,
                mitm_sols,
                mitm_ops,
                mitm_wall_ms,
                rho_ops: rho.group_ops,
                rho_verified: rho.verified,
                parity_ok: ok_parity,
                runs,
            });
        }
    }

    // 2. Family B (W, H) across p in {103, 307, 1009}, |B| in {4, 6, 8}
    for (idx, &p) in cfg.p3_primes.iter().enumerate() {
        let d = cfg.p3_famb_d[idx];
        let c = FamilyBCurve::from_d(p, d, &mut rng).expect("valid Family B Panel 3 curve");
        let cands = if (c.r - 1) / 2 >= 8 {
            collect_cyclic_points(c.w, c.g_w, (c.r - 1) as usize)
        } else {
            collect_all_affine_points(c.w)
        };
        let valid_b = |pt: WPoint| -> bool {
            let WPoint::Aff(_, y) = pt else { return false };
            if y == 0 {
                return false;
            }
            let ph = c.w_to_h(pt);
            ph.z != 0
        };
        for &fb_sz in &cfg.p3_fb_sizes {
            let mut seen_sum = HashSet::new();
            let mut valid_cands = Vec::new();
            for &pt in &cands {
                if valid_b(pt) {
                    let ph = c.w_to_h(pt);
                    if seen_sum.insert(fp::mod_add(ph.x, ph.y, p)) {
                        valid_cands.push(pt);
                    }
                }
            }
            let (fb_w, q_w) = pick_non_diagonal_fb_and_q(c.w, &valid_cands, fb_sz, valid_b);
            let (mitm_sols, mitm_ops, mitm_wall_ms) = exact_mitm_m2(c.w, &fb_w, q_w);
            let q_rho = c.w.mul(c.g_w, 2 + rng.gen_range(c.r - 3));
            let rho = pollard_rho_w16(&c.w, c.g_w, q_rho, c.r, &mut rng);

            let fb_x: Vec<u64> = fb_w
                .iter()
                .map(|pt| match *pt {
                    WPoint::Aff(x, _) => x,
                    _ => unreachable!(),
                })
                .collect();
            let WPoint::Aff(xq, _) = q_w else { unreachable!() };
            let (vn_w, pl_w) = build_weierstrass_m2(c.w, &fb_x, xq);
            let rw = run_msolve_fp(&vn_w, p, &pl_w, cfg.p3_timeout_ms);

            let fb_h: Vec<_> = fb_w.iter().map(|&pt| c.w_to_h(pt)).collect();
            let q_h = c.w_to_h(q_w);
            let (vn_h, pl_h) = build_hessian_m2(c.h, &fb_h, q_h);
            let rh = run_msolve_fp(&vn_h, p, &pl_h, cfg.p3_timeout_ms);

            let w_cells = rw.peak_cells.max(1) as f64;
            let mut runs = Vec::new();
            let mut ok_parity = true;
            for (mname, nv, mr) in [("weierstrass_s3", 2, rw), ("hessian_5var", 5, rh)] {
                total_calls += 1;
                if mr.censored {
                    censored_calls += 1;
                } else {
                    uncensored_calls += 1;
                    if mr.quotient_dim != mitm_sols as i64 {
                        ok_parity = false;
                    }
                }
                let ratio = if mr.censored {
                    0.0
                } else {
                    mr.peak_cells as f64 / w_cells
                };
                if nv >= 4 && !mr.censored {
                    min_4var_blowup = min_4var_blowup.min(ratio);
                    max_4var_blowup = max_4var_blowup.max(ratio);
                }
                runs.push(Panel3ModelRun {
                    model: mname,
                    nvars: nv,
                    res: mr,
                    cell_ratio_vs_weier: ratio,
                });
            }
            if ok_parity {
                parity_ok_cnt += 1;
            }
            instances.push(Panel3Instance {
                suite: "FamilyB_WH",
                p,
                order_e: c.order_e,
                r: c.r,
                fb_size: fb_sz,
                mitm_sols,
                mitm_ops,
                mitm_wall_ms,
                rho_ops: rho.group_ops,
                rho_verified: rho.verified,
                parity_ok: ok_parity,
                runs,
            });
        }
    }

    // 3. Unified 5-Model Curve at p = 1009 (d = 14, #E = 1044 = 36*29, r = 29 prime)
    let u5 = Unified5Curve::from_hessian_d(1009, cfg.p3_unified_d, &mut rng)
        .expect("valid unified 5-model curve at p=1009");
    let cands_u = collect_cyclic_points(u5.fam_b.w, u5.g_w_b, (u5.r - 1) as usize);
    let valid_u = |pt_b: WPoint| -> bool {
        let WPoint::Aff(_, y) = pt_b else { return false };
        if y == 0 {
            return false;
        }
        let ph = u5.fam_b.w_to_h(pt_b);
        if ph.z == 0 {
            return false;
        }
        let pt_a = u5.wb_to_wa(pt_b);
        let pm = u5.fam_a.w_to_m(pt_a);
        let MPoint::Aff(u, v) = pm else { return false };
        if v == 0 || (u + 1) % u5.p == 0 {
            return false;
        }
        u5.fam_a.w_to_j(pt_a).t != 0
    };
    for &fb_sz in &cfg.p3_fb_sizes {
        let mut seen_t2 = HashSet::new();
        let mut seen_hsum = HashSet::new();
        let mut vcands = Vec::new();
        for &pt in &cands_u {
            if valid_u(pt) {
                let pt_a = u5.wb_to_wa(pt);
                let t2 = fp::mod_sqr(u5.fam_a.w_to_j(pt_a).t, u5.p);
                let ph = u5.fam_b.w_to_h(pt);
                let hsum = fp::mod_add(ph.x, ph.y, u5.p);
                if seen_t2.insert(t2) && seen_hsum.insert(hsum) {
                    vcands.push(pt);
                }
            }
        }
        let (fb_wb, q_wb) = pick_non_diagonal_fb_and_q(u5.fam_b.w, &vcands, fb_sz, valid_u);
        let (mitm_sols, mitm_ops, mitm_wall_ms) = exact_mitm_m2(u5.fam_b.w, &fb_wb, q_wb);
        let q_rho = u5.fam_b.w.mul(u5.g_w_b, 2 + rng.gen_range(u5.r - 3));
        let rho = pollard_rho_w16(&u5.fam_b.w, u5.g_w_b, q_rho, u5.r, &mut rng);

        let fb_wa: Vec<WPoint> = fb_wb.iter().map(|&pt| u5.wb_to_wa(pt)).collect();
        let q_wa = u5.wb_to_wa(q_wb);

        let fb_x: Vec<u64> = fb_wa
            .iter()
            .map(|pt| match *pt {
                WPoint::Aff(x, _) => x,
                _ => unreachable!(),
            })
            .collect();
        let WPoint::Aff(xq, _) = q_wa else { unreachable!() };
        let (vn_w, pl_w) = build_weierstrass_m2(u5.fam_a.w, &fb_x, xq);
        let rw = run_msolve_fp(&vn_w, u5.p, &pl_w, cfg.p3_timeout_ms);

        let fb_u: Vec<u64> = fb_wa
            .iter()
            .map(|&pt| match u5.fam_a.w_to_m(pt) {
                MPoint::Aff(u, _) => u,
                _ => unreachable!(),
            })
            .collect();
        let MPoint::Aff(uq, _) = u5.fam_a.w_to_m(q_wa) else { unreachable!() };
        let (vn_m, pl_m) = build_montgomery_m2(u5.fam_a.m, &fb_u, uq);
        let rm = run_msolve_fp(&vn_m, u5.p, &pl_m, cfg.p3_timeout_ms);

        let fb_ey: Vec<u64> = fb_wa
            .iter()
            .map(|&pt| u5.fam_a.m_to_e(u5.fam_a.w_to_m(pt)).y)
            .collect();
        let q_e = u5.fam_a.m_to_e(u5.fam_a.w_to_m(q_wa));
        let (vn_e, pl_e) = build_edwards_m2(u5.fam_a.e, &fb_ey, q_e);
        let re = run_msolve_fp(&vn_e, u5.p, &pl_e, cfg.p3_timeout_ms);

        let fb_j: Vec<_> = fb_wa.iter().map(|&pt| u5.fam_a.w_to_j(pt)).collect();
        let q_j = u5.fam_a.w_to_j(q_wa);
        let (vn_j, pl_j) = build_jacobi_m2(u5.fam_a.j, &fb_j, q_j);
        let rj = run_msolve_fp(&vn_j, u5.p, &pl_j, cfg.p3_timeout_ms);

        let fb_h: Vec<_> = fb_wb.iter().map(|&pt| u5.fam_b.w_to_h(pt)).collect();
        let q_h = u5.fam_b.w_to_h(q_wb);
        let (vn_h, pl_h) = build_hessian_m2(u5.fam_b.h, &fb_h, q_h);
        let rh = run_msolve_fp(&vn_h, u5.p, &pl_h, cfg.p3_timeout_ms);

        let w_cells = rw.peak_cells.max(1) as f64;
        let mut runs = Vec::new();
        let mut ok_parity = true;
        for (mname, nv, mr) in [
            ("weierstrass_s3", 2, rw),
            ("montgomery_s3", 2, rm),
            ("edwards_4var", 4, re),
            ("jacobi_4var", 4, rj),
            ("hessian_5var", 5, rh),
        ] {
            total_calls += 1;
            if mr.censored {
                censored_calls += 1;
            } else {
                uncensored_calls += 1;
                if mr.quotient_dim != mitm_sols as i64 {
                    ok_parity = false;
                }
            }
            let ratio = if mr.censored {
                0.0
            } else {
                mr.peak_cells as f64 / w_cells
            };
            if mname == "montgomery_s3" && !mr.censored {
                max_mont_ratio = max_mont_ratio.max(ratio);
                min_mont_ratio = min_mont_ratio.min(ratio);
            }
            if nv >= 4 && !mr.censored {
                min_4var_blowup = min_4var_blowup.min(ratio);
                max_4var_blowup = max_4var_blowup.max(ratio);
            }
            runs.push(Panel3ModelRun {
                model: mname,
                nvars: nv,
                res: mr,
                cell_ratio_vs_weier: ratio,
            });
        }
        if ok_parity {
            parity_ok_cnt += 1;
        }
        instances.push(Panel3Instance {
            suite: "Unified5_WMEJH",
            p: u5.p,
            order_e: u5.order_e,
            r: u5.r,
            fb_size: fb_sz,
            mitm_sols,
            mitm_ops,
            mitm_wall_ms,
            rho_ops: rho.group_ops,
            rho_verified: rho.verified,
            parity_ok: ok_parity,
            runs,
        });
    }

    Panel3Report {
        instances,
        total_msolve_calls: total_calls,
        uncensored_calls,
        censored_calls,
        parity_instances_ok: parity_ok_cnt,
        max_mont_ratio,
        min_mont_ratio,
        min_4var_blowup,
        max_4var_blowup,
    }
}

fn emit_json(p1: &Panel1Report, p2: &Panel2Report, p3: &Panel3Report, wall_s: f64) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-MULTI-MODEL-BIRATIONAL-INVARIANCE-20261225\",\n");
    s.push_str(&format!("  \"total_wall_s\": {},\n", fmt_f64(wall_s)));

    // Panel 1
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p1.total_curves));
    s.push_str(&format!("    \"total_iso_checked\": {},\n", p1.total_iso_checked));
    s.push_str(&format!("    \"total_iso_passed\": {},\n", p1.total_iso_passed));
    s.push_str(&format!("    \"total_arith_checked\": {},\n", p1.total_arith_checked));
    s.push_str(&format!("    \"total_arith_passed\": {},\n", p1.total_arith_passed));
    s.push_str(&format!("    \"mean_w_jac_fmul_bit\": {},\n", fmt_f64(p1.mean_w_jac_fmul_bit)));
    s.push_str(&format!("    \"mean_m_lad_fmul_bit\": {},\n", fmt_f64(p1.mean_m_lad_fmul_bit)));
    s.push_str(&format!("    \"mean_e_ext_fmul_bit\": {},\n", fmt_f64(p1.mean_e_ext_fmul_bit)));
    s.push_str(&format!("    \"mean_j_proj_fmul_bit\": {},\n", fmt_f64(p1.mean_j_proj_fmul_bit)));
    s.push_str(&format!("    \"mean_h_proj_fmul_bit\": {},\n", fmt_f64(p1.mean_h_proj_fmul_bit)));
    s.push_str(&format!("    \"mont_vs_weier_speedup\": {},\n", fmt_f64(p1.mont_vs_weier_speedup)));
    s.push_str(&format!("    \"ed_vs_weier_speedup\": {},\n", fmt_f64(p1.ed_vs_weier_speedup)));
    s.push_str(&format!("    \"hess_vs_weier_speedup\": {},\n", fmt_f64(p1.hess_vs_weier_speedup)));
    s.push_str(&format!("    \"step_count_ratio\": {}\n", fmt_f64(p1.step_count_ratio)));
    s.push_str("  },\n");
    s.push_str("  \"panel1_rows\": [\n");
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"family\": \"{}\", \"p\": {}, \"bits\": {}, \"order_e\": {}, \"cofactor\": {}, \"r\": {}, \"iso_checked\": {}, \"iso_passed\": {}, \"w_jac_fmul_bit\": {}, \"m_lad_fmul_bit\": {}, \"e_ext_fmul_bit\": {}, \"j_proj_fmul_bit\": {}, \"h_proj_fmul_bit\": {}, \"step_ratio\": {}, \"arith_ok\": {}, \"arith_n\": {}}}{comma}\n",
            r.family, r.p, r.bits, r.order_e, r.cofactor, r.r, r.iso_pairs_checked, r.iso_pairs_passed,
            fmt_f64(r.w_jac_fmul_per_bit), fmt_f64(r.m_lad_fmul_per_bit), fmt_f64(r.e_ext_fmul_per_bit),
            fmt_f64(r.j_proj_fmul_per_bit), fmt_f64(r.h_proj_fmul_per_bit), fmt_f64(r.step_ratio),
            r.arith_parity_ok, r.arith_scalars
        ));
    }
    s.push_str("  ],\n");

    // Panel 2
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p2.curve_count));
    s.push_str(&format!("    \"max_abs_rel_z\": {},\n", fmt_f64(p2.max_abs_rel_z)));
    s.push_str(&format!("    \"max_abs_pseudo_z\": {},\n", fmt_f64(p2.max_abs_pseudo_z)));
    s.push_str(&format!("    \"total_ecdlp_solves\": {},\n", p2.total_solves));
    s.push_str(&format!("    \"verified_ecdlp_solves\": {},\n", p2.verified_solves));
    s.push_str(&format!("    \"pooled_rho_ols\": {},\n", fmt_ols(&p2.pooled_rho_ols)));
    s.push_str(&format!("    \"pooled_ic_ols\": {},\n", fmt_ols(&p2.pooled_ic_ols)));
    s.push_str("    \"ols_by_solver\": {\n");
    for (i, (sname, fit, mean_ops, mean_s)) in p2.ols_by_solver.iter().enumerate() {
        let comma = if i + 1 < p2.ols_by_solver.len() { "," } else { "" };
        s.push_str(&format!(
            "      \"{sname}\": {{\"ols\": {}, \"mean_ops\": {}, \"mean_s_sqrt_r\": {}}}{comma}\n",
            fmt_ols(fit),
            fmt_f64(*mean_ops),
            fmt_f64(*mean_s)
        ));
    }
    s.push_str("    }\n");
    s.push_str("  },\n");
    s.push_str("  \"panel2_models\": [\n");
    for (i, m) in p2.model_aggs.iter().enumerate() {
        let comma = if i + 1 < p2.model_aggs.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"model\": \"{}\", \"n_curves\": {}, \"m2_small_mean\": {}, \"m2_rand_mean\": {}, \"m2_pooled_z\": {}, \"m3_small_mean\": {}, \"m3_rand_mean\": {}, \"m3_pooled_z\": {}, \"pearson_pooled_z\": {}, \"mi_pooled_z\": {}, \"fwht_pooled_z\": {}}}{comma}\n",
            m.model, m.n_curves, fmt_f64(m.m2_small_mean), fmt_f64(m.m2_rand_mean), fmt_f64(m.m2_pooled_z),
            fmt_f64(m.m3_small_mean), fmt_f64(m.m3_rand_mean), fmt_f64(m.m3_pooled_z),
            fmt_f64(m.pearson_pooled_z), fmt_f64(m.mi_pooled_z), fmt_f64(m.fwht_pooled_z)
        ));
    }
    s.push_str("  ],\n");
    s.push_str("  \"panel2_ecdlp_rows\": [\n");
    for (i, r) in p2.ecdlp_rows.iter().enumerate() {
        let comma = if i + 1 < p2.ecdlp_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"family\": \"{}\", \"p\": {}, \"r\": {}, \"bits_r\": {}, \"solver\": \"{}\", \"group_ops\": {}, \"verified\": {}}}{comma}\n",
            r.family, r.p, r.r, fmt_f64(r.bits_r), r.solver, r.group_ops, r.verified
        ));
    }
    s.push_str("  ],\n");

    // Panel 3
    s.push_str("  \"panel3_summary\": {\n");
    s.push_str(&format!("    \"total_instances\": {},\n", p3.instances.len()));
    s.push_str(&format!("    \"parity_instances_ok\": {},\n", p3.parity_instances_ok));
    s.push_str(&format!("    \"total_msolve_calls\": {},\n", p3.total_msolve_calls));
    s.push_str(&format!("    \"uncensored_calls\": {},\n", p3.uncensored_calls));
    s.push_str(&format!("    \"censored_calls\": {},\n", p3.censored_calls));
    s.push_str(&format!("    \"min_mont_cell_ratio\": {},\n", fmt_f64(p3.min_mont_ratio)));
    s.push_str(&format!("    \"max_mont_cell_ratio\": {},\n", fmt_f64(p3.max_mont_ratio)));
    s.push_str(&format!("    \"min_4var_cell_blowup\": {},\n", fmt_f64(p3.min_4var_blowup)));
    s.push_str(&format!("    \"max_4var_cell_blowup\": {}\n", fmt_f64(p3.max_4var_blowup)));
    s.push_str("  },\n");
    s.push_str("  \"panel3_instances\": [\n");
    for (i, inst) in p3.instances.iter().enumerate() {
        let comma = if i + 1 < p3.instances.len() { "," } else { "" };
        s.push_str("    {\n");
        s.push_str(&format!(
            "      \"suite\": \"{}\", \"p\": {}, \"order_e\": {}, \"r\": {}, \"fb_size\": {}, \"mitm_sols\": {}, \"mitm_ops\": {}, \"mitm_wall_ms\": {}, \"rho_ops\": {}, \"rho_verified\": {}, \"parity_ok\": {},\n",
            inst.suite, inst.p, inst.order_e, inst.r, inst.fb_size, inst.mitm_sols, inst.mitm_ops,
            fmt_f64(inst.mitm_wall_ms), inst.rho_ops, inst.rho_verified, inst.parity_ok
        ));
        s.push_str("      \"models\": [\n");
        for (j, mr) in inst.runs.iter().enumerate() {
            let mcomma = if j + 1 < inst.runs.len() { "," } else { "" };
            s.push_str(&format!(
                "        {{\"model\": \"{}\", \"nvars\": {}, \"censored\": {}, \"sat\": {}, \"quotient_dim\": {}, \"d_f4\": {}, \"peak_rows\": {}, \"peak_cols\": {}, \"peak_cells\": {}, \"f4_rounds\": {}, \"wall_ms\": {}, \"cell_ratio_vs_weier\": {}}}{mcomma}\n",
                mr.model, mr.nvars, mr.res.censored, mr.res.sat, mr.res.quotient_dim, mr.res.d_f4,
                mr.res.peak_rows, mr.res.peak_cols, mr.res.peak_cells, mr.res.f4_rounds,
                fmt_f64(mr.res.wall_ms), fmt_f64(mr.cell_ratio_vs_weier)
            ));
        }
        s.push_str("      ]\n");
        s.push_str(&format!("    }}{comma}\n"));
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
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t0 = Instant::now();
    let cfg = parse_seeds(&seeds_path);
    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    let json = emit_json(&p1, &p2, &p3, wall_s);
    fs::write(&out_path, json).expect("write results.json");

    println!(
        "Wave 62C complete in {:.3}s | P1 iso {}/{} ({:.2}x Mont, {:.2}x Ed fmul/bit) | P2 max|rel Z|={:.3}, max|pseudo Z|={:.3}, ECDLP {}/{} | P3 msolve {}/{} uncensored, parity {}/{}, Mont [{:.3}x..{:.3}x], 4var+ [{:.1}x..{:.1}x]",
        wall_s,
        p1.total_iso_passed,
        p1.total_iso_checked,
        p1.mont_vs_weier_speedup,
        p1.ed_vs_weier_speedup,
        p2.max_abs_rel_z,
        p2.max_abs_pseudo_z,
        p2.verified_solves,
        p2.total_solves,
        p3.uncensored_calls,
        p3.total_msolve_calls,
        p3.parity_instances_ok,
        p3.instances.len(),
        p3.min_mont_ratio,
        p3.max_mont_ratio,
        p3.min_4var_blowup,
        p3.max_4var_blowup
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp::{is_prime, mod_inv, mod_mul, mod_sqrt};
    use crate::poly_msolve::verify_s3_montgomery_identity;

    #[test]
    fn test_fp_arithmetic_and_tonelli_shanks() {
        for &p in &[103u64, 307, 1009, 65537] {
            assert!(is_prime(p));
            for a in 1..20 {
                let inv = mod_inv(a, p).unwrap();
                assert_eq!(mod_mul(a, inv, p), 1);
                let sq = mod_mul(a, a, p);
                let r = mod_sqrt(sq, p).unwrap();
                assert_eq!(mod_mul(r, r, p), sq);
            }
        }
    }

    #[test]
    fn test_family_a_four_model_isomorphisms_and_arithmetic() {
        let mut rng = SplitMix64::new(42);
        let c = FamilyACurve::generate(14, &mut rng);
        assert_eq!(c.cofactor, 4);
        assert!(is_prime(c.r));
        let p1 = c.w.mul(c.g_w, 17);
        let p2 = c.w.mul(c.g_w, 53);
        let sum_w = c.w.add(p1, p2);
        let m1 = c.w_to_m(p1);
        let m2 = c.w_to_m(p2);
        let sum_m = c.m.add(m1, m2);
        assert_eq!(c.m_to_w(sum_m), sum_w);
        assert!(verify_s3_montgomery_identity(c.m, m1, m2, sum_m));
        let e1 = c.m_to_e(m1);
        let e2 = c.m_to_e(m2);
        assert_eq!(c.m_to_e(sum_m), c.e.add(e1, e2));
        let j1 = c.w_to_j(p1);
        let j2 = c.w_to_j(p2);
        assert_eq!(c.w_to_j(sum_w), c.j.add(j1, j2));
        assert_eq!(c.j_to_w(c.j.add(j1, j2)), sum_w);

        let (jw, _, cw) = c.w.jac_scalar_mul(c.g_w, 123);
        let MPoint::Aff(ub, _) = c.w_to_m(c.g_w) else { panic!() };
        let (mu, _, cm) = c.m.x_only_ladder(ub, 123);
        let (je, _, ce) = c.e.ext_scalar_mul(c.m_to_e(c.w_to_m(c.g_w)), 123);
        let (jj, _, _) = c.j.proj_scalar_mul(c.w_to_j(c.g_w), 123);
        let ref_w = c.w.mul(c.g_w, 123);
        assert_eq!(jw, ref_w);
        assert_eq!(Some(match c.w_to_m(ref_w) { MPoint::Aff(u, _) => u, _ => 0 }), mu);
        assert_eq!(je, c.m_to_e(c.w_to_m(ref_w)));
        assert_eq!(jj, c.w_to_j(ref_w));
        assert!(cm.total() < cw.total());
        assert!(ce.total() < cw.total());
    }

    #[test]
    fn test_family_b_hessian_and_family_c_mobius() {
        let mut rng = SplitMix64::new(99);
        let cb = FamilyBCurve::generate(14, &mut rng);
        assert_eq!(cb.cofactor, 3);
        let p1 = cb.w.mul(cb.g_w, 19);
        let p2 = cb.w.mul(cb.g_w, 41);
        let h1 = cb.w_to_h(p1);
        let h2 = cb.w_to_h(p2);
        assert_eq!(cb.h_to_w(cb.h.add(h1, h2)), cb.w.add(p1, p2));
        let (hp, _, _) = cb.h.proj_scalar_mul(cb.w_to_h(cb.g_w), 77);
        assert_eq!(cb.h_to_w(hp), cb.w.mul(cb.g_w, 77));

        let cc = FamilyCCurve::generate(14, &mut rng);
        assert!(is_prime(cc.r));
        let WPoint::Aff(x, _) = cc.w.mul(cc.g_w, 33) else { panic!() };
        assert_eq!(cc.mob.inverse_u(cc.mob.forward_x(x)), x);
    }

    #[test]
    fn test_unified_5_model_curve_p1009() {
        let mut rng = SplitMix64::new(1009);
        let u5 = Unified5Curve::from_hessian_d(1009, 14, &mut rng).unwrap();
        assert_eq!(u5.order_e, 1044);
        assert_eq!(u5.r, 29);
        let p1 = u5.fam_b.w.mul(u5.g_w_b, 5);
        let p2 = u5.fam_b.w.mul(u5.g_w_b, 11);
        let sum_b = u5.fam_b.w.add(p1, p2);
        assert_eq!(u5.wa_to_wb(u5.fam_a.w.add(u5.wb_to_wa(p1), u5.wb_to_wa(p2))), sum_b);
        assert_eq!(
            u5.fam_b.h_to_w(u5.fam_b.h.add(u5.fam_b.w_to_h(p1), u5.fam_b.w_to_h(p2))),
            sum_b
        );
    }

    #[test]
    fn test_cold_pollard_rho_and_ic_m2_verification() {
        let mut rng = SplitMix64::new(777);
        let c = FamilyACurve::generate(12, &mut rng);
        let k_true = 137 % (c.r - 2) + 1;
        let q_w = c.w.mul(c.g_w, k_true);
        let rw = pollard_rho_w16(&c.w, c.g_w, q_w, c.r, &mut rng);
        assert!(rw.verified && rw.k_rec == k_true);
        let fb: Vec<WPoint> = (1..=16).map(|i| c.w.mul(c.g_w, i)).collect();
        let iw = cold_ic_m2(&c.w, c.g_w, q_w, c.r, &fb, &mut rng);
        assert!(iw.verified && iw.k_rec == k_true);
    }
}
