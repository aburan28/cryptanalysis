#![forbid(unsafe_code)]

use prime_samefield_prym_cantor::{
    binomial_z, gttd_cantor_index_calculus, is_prime_u64, legendre, mod_add, mod_mul, mod_sub,
    ols_fit, pollard_rho_ec, pollard_rho_jac, sample_prime_bits, split_linear_roots_c,
    BiellipticCoverG3, Divisor, EcPoint, EllipticCurve, HyperCurve, KuhnCoverG2, OlsFit, OpCost,
    Poly, SplitMix64,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;

// ============================================================================
// Minimal Zero-Dependency Seeds Manifest Parser
// ============================================================================

struct SeedsConfig {
    streams: HashMap<String, u64>,
    panel1_primes: Vec<u64>,
    p1_axiom_pairs: usize,
    p1_targets: usize,
    p1_rho_width: usize,
    p1_ic_fb_scale: f64,
    p1_ic_oversample: usize,
    panel2_bits: Vec<u32>,
    p2_hom_pairs: usize,
    p2_smooth_trials: usize,
    p2_audit_fb_frac: f64,
    p2_targets: usize,
    p2_rho_width: usize,
    p2_ic_fb_scale: f64,
    p2_ic_oversample: usize,
    p2_ic_live_targets: usize,
    panel3_bits: Vec<u32>,
    p3_hom_pairs: usize,
    p3_smooth_trials: usize,
    p3_audit_fb_frac: f64,
    p3_targets: usize,
    p3_rho_width: usize,
    p3_ic_fb_scale: f64,
    p3_ic_oversample: usize,
}

fn find_json_section<'a>(text: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    &text[pos + needle.len()..]
}

fn parse_u64_after(section: &str, key: &str) -> u64 {
    let s = find_json_section(section, key);
    let colon = s.find(':').expect("colon");
    let rest = s[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("u64")
}

fn parse_f64_after(section: &str, key: &str) -> f64 {
    let s = find_json_section(section, key);
    let colon = s.find(':').expect("colon");
    let rest = s[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().expect("f64")
}

fn parse_u64_array(text: &str, key: &str) -> Vec<u64> {
    let s = find_json_section(text, key);
    let lb = s.find('[').expect("[");
    let rb = s[lb..].find(']').expect("]");
    s[lb + 1..lb + rb]
        .split(',')
        .map(|tok| tok.trim())
        .filter(|tok| !tok.is_empty())
        .map(|tok| tok.parse::<u64>().expect("array int"))
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    let stream_keys = [
        "panel1_curve_gen",
        "panel1_axiom_audit",
        "panel1_dlp_targets",
        "panel1_ic_walk",
        "panel1_rho_walk",
        "panel2_curve_gen",
        "panel2_hom_audit",
        "panel2_smooth_audit",
        "panel2_dlp_targets",
        "panel2_solver_walks",
        "panel3_curve_gen",
        "panel3_hom_audit",
        "panel3_smooth_audit",
        "panel3_dlp_targets",
        "panel3_solver_walks",
    ];
    let streams_sec = find_json_section(&text, "streams");
    let mut streams = HashMap::new();
    for &k in &stream_keys {
        streams.insert(k.to_string(), parse_u64_after(streams_sec, k));
    }

    let p1_sec = find_json_section(&text, "panel1_params");
    let p2_sec = find_json_section(&text, "panel2_params");
    let p3_sec = find_json_section(&text, "panel3_params");

    SeedsConfig {
        streams,
        panel1_primes: parse_u64_array(&text, "panel1_primes"),
        p1_axiom_pairs: parse_u64_after(p1_sec, "axiom_pairs_per_curve") as usize,
        p1_targets: parse_u64_after(p1_sec, "targets_per_curve") as usize,
        p1_rho_width: parse_u64_after(p1_sec, "rho_walk_width") as usize,
        p1_ic_fb_scale: parse_f64_after(p1_sec, "ic_fb_scale"),
        p1_ic_oversample: parse_u64_after(p1_sec, "ic_oversample") as usize,
        panel2_bits: parse_u64_array(&text, "panel2_curve_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p2_hom_pairs: parse_u64_after(p2_sec, "hom_pairs_per_curve") as usize,
        p2_smooth_trials: parse_u64_after(p2_sec, "smooth_trials_per_curve") as usize,
        p2_audit_fb_frac: parse_f64_after(p2_sec, "audit_fb_fraction"),
        p2_targets: parse_u64_after(p2_sec, "targets_per_curve") as usize,
        p2_rho_width: parse_u64_after(p2_sec, "rho_walk_width") as usize,
        p2_ic_fb_scale: parse_f64_after(p2_sec, "ic_fb_scale"),
        p2_ic_oversample: parse_u64_after(p2_sec, "ic_oversample") as usize,
        p2_ic_live_targets: parse_u64_after(p2_sec, "ic_live_targets_per_curve") as usize,
        panel3_bits: parse_u64_array(&text, "panel3_curve_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p3_hom_pairs: parse_u64_after(p3_sec, "hom_pairs_per_curve") as usize,
        p3_smooth_trials: parse_u64_after(p3_sec, "smooth_trials_per_curve") as usize,
        p3_audit_fb_frac: parse_f64_after(p3_sec, "audit_fb_fraction"),
        p3_targets: parse_u64_after(p3_sec, "targets_per_curve") as usize,
        p3_rho_width: parse_u64_after(p3_sec, "rho_walk_width") as usize,
        p3_ic_fb_scale: parse_f64_after(p3_sec, "ic_fb_scale"),
        p3_ic_oversample: parse_u64_after(p3_sec, "ic_oversample") as usize,
    }
}

fn fmt_ols(ols: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"n\": {}}}",
        ols.slope, ols.intercept, ols.r2, ols.se_slope, ols.ci95_low, ols.ci95_high, ols.n
    )
}

// ============================================================================
// Panel 1: Positive Control — Live g = 3 Jac(C_3)(F_p) IC vs Jac(C_3) Rho
// ============================================================================

struct Panel1Row {
    p: u64,
    p_bits: u32,
    jac_order: u64,
    jac_bits: f64,
    axioms_tested: usize,
    axioms_passed: usize,
    targets: usize,
    ic_verified: usize,
    rho_verified: usize,
    ic_mean_cantor_ops: f64,
    rho_mean_cantor_ops: f64,
    ic_mean_ops30: f64,
    rho_mean_ops30: f64,
    ic_mean_la_fmul: f64,
    ic_mean_wall_ms: f64,
    rho_mean_wall_ms: f64,
    fb_size: usize,
}

fn run_panel1(cfg: &SeedsConfig) -> (Vec<Panel1Row>, String) {
    let mut rng_curve = SplitMix64::new(cfg.streams["panel1_curve_gen"]);
    let mut rng_axiom = SplitMix64::new(cfg.streams["panel1_axiom_audit"]);
    let mut rng_targ = SplitMix64::new(cfg.streams["panel1_dlp_targets"]);
    let mut rng_ic = SplitMix64::new(cfg.streams["panel1_ic_walk"]);
    let mut rng_rho = SplitMix64::new(cfg.streams["panel1_rho_walk"]);

    let mut rows = Vec::new();
    let mut total_axioms = 0usize;
    let mut passed_axioms = 0usize;
    let mut total_solves = 0usize;
    let mut ic_verified_all = 0usize;
    let mut rho_verified_all = 0usize;

    for &p in &cfg.panel1_primes {
        // Deterministically find irreducible monic deg-7 f_7 with strictly prime #Jac(C_3)(F_p)
        let (hc, jac_order) = loop {
            let mut cs = [0u64; 8];
            for c in cs.iter_mut().take(7) {
                *c = rng_curve.next_range(p);
            }
            cs[7] = 1;
            let cand = Poly::from_slice(&cs, p);
            if !cand.is_irreducible(p) {
                continue;
            }
            let hc = HyperCurve::new(p, 3, cand);
            if let Some(ord) = hc.exact_jacobian_order_g3(&mut rng_curve) {
                if ord > p && is_prime_u64(ord) {
                    break (hc, ord);
                }
            }
        };

        // Group axiom audit
        let mut ax_ok = 0usize;
        let mut dummy_cost = OpCost::default();
        for _ in 0..cfg.p1_axiom_pairs {
            let a = hc.random_divisor(&mut rng_axiom);
            let b = hc.random_divisor(&mut rng_axiom);
            let c = hc.random_divisor(&mut rng_axiom);
            let ab = hc.add_c(&a, &b, &mut dummy_cost);
            let ba = hc.add_c(&b, &a, &mut dummy_cost);
            let ab_c = hc.add_c(&ab, &c, &mut dummy_cost);
            let bc = hc.add_c(&b, &c, &mut dummy_cost);
            let a_bc = hc.add_c(&a, &bc, &mut dummy_cost);
            let inv = a.neg(p);
            let k1 = 1 + rng_axiom.next_range(19);
            let k2 = 1 + rng_axiom.next_range(19);
            let ok = hc.is_valid_reduced(&a)
                && hc.is_valid_reduced(&ab)
                && ab == ba
                && ab_c == a_bc
                && hc.add_c(&a, &inv, &mut dummy_cost).is_zero()
                && hc.add_c(&a, &Divisor::zero(), &mut dummy_cost) == a
                && hc.mul(k1 + k2, &a) == hc.add_c(&hc.mul(k1, &a), &hc.mul(k2, &a), &mut dummy_cost);
            if ok {
                ax_ok += 1;
            }
        }
        total_axioms += cfg.p1_axiom_pairs;
        passed_axioms += ax_ok;

        let d1 = loop {
            let d = hc.random_divisor(&mut rng_targ);
            if !d.is_zero() {
                break d;
            }
        };

        let fb_target = ((cfg.p1_ic_fb_scale * (p as f64).powf(2.0 / 3.0)).ceil() as usize).max(8);
        let mut ic_cops = 0.0;
        let mut rho_cops = 0.0;
        let mut ic_o30 = 0.0;
        let mut rho_o30 = 0.0;
        let mut ic_la = 0.0;
        let mut ic_ms = 0.0;
        let mut rho_ms = 0.0;
        let mut ic_v = 0usize;
        let mut rho_v = 0usize;
        let mut fb_actual = 0usize;

        for _ in 0..cfg.p1_targets {
            let secret = 2 + rng_targ.next_range(jac_order - 3);
            let d2 = hc.mul(secret, &d1);

            let res_ic = gttd_cantor_index_calculus(
                &hc,
                jac_order,
                &d1,
                &d2,
                None,
                fb_target,
                cfg.p1_ic_oversample,
                &mut rng_ic,
                |k| hc.mul(k, &d1) == d2,
            );
            assert!(res_ic.verified && res_ic.k_rec == secret);
            fb_actual = res_ic.fb_size;
            ic_v += 1;
            ic_cops += res_ic.cost.group_ops as f64;
            ic_o30 += res_ic.cost.ops30() as f64;
            ic_la += res_ic.la_fmul as f64;
            ic_ms += res_ic.wall_ms;

            let res_rho = pollard_rho_jac(&hc, jac_order, &d1, &d2, cfg.p1_rho_width, &mut rng_rho);
            assert!(res_rho.verified && res_rho.k_rec == secret);
            rho_v += 1;
            rho_cops += res_rho.cost.group_ops as f64;
            rho_o30 += res_rho.cost.ops30() as f64;
            rho_ms += res_rho.wall_ms;
        }

        total_solves += cfg.p1_targets;
        ic_verified_all += ic_v;
        rho_verified_all += rho_v;

        let tf = cfg.p1_targets as f64;
        rows.push(Panel1Row {
            p,
            p_bits: 64 - p.leading_zeros(),
            jac_order,
            jac_bits: (jac_order as f64).log2(),
            axioms_tested: cfg.p1_axiom_pairs,
            axioms_passed: ax_ok,
            targets: cfg.p1_targets,
            ic_verified: ic_v,
            rho_verified: rho_v,
            ic_mean_cantor_ops: ic_cops / tf,
            rho_mean_cantor_ops: rho_cops / tf,
            ic_mean_ops30: ic_o30 / tf,
            rho_mean_ops30: rho_o30 / tf,
            ic_mean_la_fmul: ic_la / tf,
            ic_mean_wall_ms: ic_ms / tf,
            rho_mean_wall_ms: rho_ms / tf,
            fb_size: fb_actual,
        });
    }

    let xs_jac: Vec<f64> = rows.iter().map(|r| r.jac_bits).collect();
    let xs_p: Vec<f64> = rows.iter().map(|r| (r.p as f64).log2()).collect();
    let ys_ic_cops: Vec<f64> = rows.iter().map(|r| r.ic_mean_cantor_ops.log2()).collect();
    let ys_rho_cops: Vec<f64> = rows.iter().map(|r| r.rho_mean_cantor_ops.log2()).collect();
    let ys_ic_o30: Vec<f64> = rows.iter().map(|r| r.ic_mean_ops30.log2()).collect();
    let ys_rho_o30: Vec<f64> = rows.iter().map(|r| r.rho_mean_ops30.log2()).collect();

    let ols_ic_cops_jac = ols_fit(&xs_jac, &ys_ic_cops);
    let ols_rho_cops_jac = ols_fit(&xs_jac, &ys_rho_cops);
    let ols_ic_o30_jac = ols_fit(&xs_jac, &ys_ic_o30);
    let ols_rho_o30_jac = ols_fit(&xs_jac, &ys_rho_o30);
    let ols_ic_cops_p = ols_fit(&xs_p, &ys_ic_cops);
    let ols_rho_cops_p = ols_fit(&xs_p, &ys_rho_cops);

    let last = rows.last().expect("panel1 rows");
    let largest_speedup_cops = last.rho_mean_cantor_ops / last.ic_mean_cantor_ops;
    let largest_speedup_o30 = last.rho_mean_ops30 / last.ic_mean_ops30;
    let beat_ge_179 = rows
        .iter()
        .filter(|r| r.p >= 179 && r.ic_mean_cantor_ops < r.rho_mean_cantor_ops)
        .count();
    let count_ge_179 = rows.iter().filter(|r| r.p >= 179).count();

    let summary = format!(
        concat!(
            "{{\n",
            "    \"total_curves\": {},\n",
            "    \"axioms_tested\": {},\n",
            "    \"axioms_passed\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"ic_verified\": {},\n",
            "    \"rho_verified\": {},\n",
            "    \"ols_ic_cantor_ops_vs_jac\": {},\n",
            "    \"ols_rho_cantor_ops_vs_jac\": {},\n",
            "    \"ols_ic_ops30_vs_jac\": {},\n",
            "    \"ols_rho_ops30_vs_jac\": {},\n",
            "    \"ols_ic_cantor_ops_vs_p\": {},\n",
            "    \"ols_rho_cantor_ops_vs_p\": {},\n",
            "    \"ic_beats_rho_p_ge_179\": {},\n",
            "    \"curves_p_ge_179\": {},\n",
            "    \"largest_p_speedup_cantor_ops\": {:.6},\n",
            "    \"largest_p_speedup_ops30\": {:.6}\n",
            "  }}"
        ),
        rows.len(),
        total_axioms,
        passed_axioms,
        total_solves,
        ic_verified_all,
        rho_verified_all,
        fmt_ols(&ols_ic_cops_jac),
        fmt_ols(&ols_rho_cops_jac),
        fmt_ols(&ols_ic_o30_jac),
        fmt_ols(&ols_rho_o30_jac),
        fmt_ols(&ols_ic_cops_p),
        fmt_ols(&ols_rho_cops_p),
        beat_ge_179,
        count_ge_179,
        largest_speedup_cops,
        largest_speedup_o30
    );

    (rows, summary)
}

// ============================================================================
// Panel 2: Same-Field F_p Bielliptic g = 3 Cover pi_2 : C_3 -> E (16 Curves)
// ============================================================================

struct Panel2Row {
    bits: u32,
    p: u64,
    order_e: u64,
    a: u64,
    b: u64,
    d_param: u64,
    hom_tested: usize,
    hom_passed: usize,
    smooth_trials: usize,
    audit_fb_abs: usize,
    generic_full_hits: u64,
    generic_fb_hits: u64,
    pure_full_hits: u64,
    pure_nontaut_rels: u64,
    prym_full_hits: u64,
    prym_fb_hits: u64,
    expected_fb_prob: f64,
    generic_fb_z: f64,
    prym_fb_z: f64,
    rho_e_verified: usize,
    rho_pull_verified: usize,
    ic_verified: usize,
    rho_e_mean_ops: f64,
    rho_e_mean_ops30: f64,
    rho_e_mean_ms: f64,
    rho_pull_mean_ops: f64,
    rho_pull_mean_ops30: f64,
    ic_mean_cantor_ops: f64,
    ic_mean_ops30: f64,
    ic_mean_ms: f64,
    ic_vs_rho_e_ops30_ratio: f64,
}

fn build_audit_fb_set(hc: &HyperCurve, target_abs: usize) -> (Vec<bool>, usize) {
    let p = hc.p;
    let mut is_fb = vec![false; p as usize];
    let mut cnt = 0usize;
    for x in 0..p {
        if cnt >= target_abs {
            break;
        }
        let val = hc.f.eval(x, p);
        if val != 0 && legendre(val, p) == 1 {
            is_fb[x as usize] = true;
            cnt += 1;
        }
    }
    (is_fb, cnt)
}

fn check_g3_smoothness(
    d: &Divisor,
    p: u64,
    is_fb: &[bool],
    rng: &mut SplitMix64,
) -> (bool, bool) {
    if d.u.deg() != 3 {
        return (false, false);
    }
    let mut cost = OpCost::default();
    if let Some(roots) = split_linear_roots_c(&d.u, p, rng, &mut cost) {
        let mut all_fb = true;
        for &(r, mult) in &roots {
            if mult > 0 && !is_fb[r as usize] {
                all_fb = false;
                break;
            }
        }
        (true, all_fb)
    } else {
        (false, false)
    }
}

fn run_panel2(cfg: &SeedsConfig) -> (Vec<Panel2Row>, String) {
    let mut rng_curve = SplitMix64::new(cfg.streams["panel2_curve_gen"]);
    let mut rng_hom = SplitMix64::new(cfg.streams["panel2_hom_audit"]);
    let mut rng_smooth = SplitMix64::new(cfg.streams["panel2_smooth_audit"]);
    let mut rng_targ = SplitMix64::new(cfg.streams["panel2_dlp_targets"]);
    let mut rng_walk = SplitMix64::new(cfg.streams["panel2_solver_walks"]);

    let mut rows = Vec::new();
    let mut total_hom = 0usize;
    let mut passed_hom = 0usize;
    let mut total_trials = 0u64;
    let mut sum_gen_full = 0u64;
    let mut sum_gen_fb = 0u64;
    let mut sum_pure_full = 0u64;
    let mut sum_pure_nontaut = 0u64;
    let mut sum_prym_full = 0u64;
    let mut sum_prym_fb = 0u64;
    let mut sum_exp_fb_hits = 0.0f64;
    let mut sum_exp_fb_var = 0.0f64;

    let mut total_rho_e_v = 0usize;
    let mut total_rho_pull_v = 0usize;
    let mut total_ic_v = 0usize;
    let mut ic_loses_count = 0usize;

    for &bits in &cfg.panel2_bits {
        // Sample prime p of exact bit-length `bits` and prime-order E: Y^2 = X^3 + A X + B
        let (cov, a_val, b_val) = loop {
            let p = sample_prime_bits(&mut rng_curve, bits);
            let mut found = None;
            for _ in 0..80 {
                let a = 1 + rng_curve.next_range(p - 1);
                let b = 1 + rng_curve.next_range(p - 1);
                let disc = mod_add(
                    mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
                    mod_mul(27, mod_mul(b, b, p), p),
                    p,
                );
                if disc == 0 {
                    continue;
                }
                let ec = EllipticCurve::short_weierstrass(p, a, b);
                let ord = ec.count_points();
                if ord > 3 && ord != p && is_prime_u64(ord) {
                    if let Some(c) = BiellipticCoverG3::build(ec, ord) {
                        found = Some((c, a, b));
                        break;
                    }
                }
            }
            if let Some(res) = found {
                break res;
            }
        };

        let p = cov.p();
        let ord = cov.order_e;

        // 1. Pullback homomorphism audit (256 pairs/curve -> 4,096 total)
        let mut hom_ok = 0usize;
        let mut dummy_cost = OpCost::default();
        for _ in 0..cfg.p2_hom_pairs {
            let p1 = cov.ec.random_point(&mut rng_hom);
            let p2 = cov.ec.random_point(&mut rng_hom);
            let lhs = cov.pullback(cov.ec.add_c(p1, p2, &mut dummy_cost));
            let rhs = cov
                .c3
                .add_c(&cov.pullback(p1), &cov.pullback(p2), &mut dummy_cost);
            if lhs == rhs && cov.c3.is_valid_reduced(&lhs) {
                hom_ok += 1;
            }
        }
        total_hom += cfg.p2_hom_pairs;
        passed_hom += hom_ok;

        // 2. Smoothness audit (4,096 trials/curve -> 65,536 total)
        let target_fb_abs = ((cfg.p2_audit_fb_frac * (p as f64)) / 2.0).floor() as usize;
        let (is_fb, actual_fb_abs) = build_audit_fb_set(&cov.c3, target_fb_abs);
        // Exact smooth deg-3 count over actual_fb_abs conjugate pairs:
        // 8 * C(B, 3) + 4 * B * (B - 1) + 2 * B (with 3-root distinct + double+single + triple)
        let bf = actual_fb_abs as f64;
        let pf = p as f64;
        let exact_smooth_cnt = 8.0 * bf * (bf - 1.0) * (bf - 2.0) / 6.0
            + 4.0 * bf * (bf - 1.0)
            + 2.0 * bf;
        let exp_fb_prob = exact_smooth_cnt / (pf * pf * pf);

        // Precompute 16 random generic step divisors and 16 Prym step divisors for fast uniform mixing
        let gen_steps: Vec<Divisor> = (0..16)
            .map(|_| cov.c3.random_divisor(&mut rng_smooth))
            .collect();
        let prym_steps: Vec<Divisor> = (0..16)
            .map(|_| cov.random_prym_divisor(&mut rng_smooth))
            .collect();
        let g_gen = cov.ec.random_point(&mut rng_smooth);
        let mut cur_gen = cov.c3.random_divisor(&mut rng_smooth);
        let mut cur_prym = cov.random_prym_divisor(&mut rng_smooth);
        let mut cur_pt = g_gen;

        let mut gen_full = 0u64;
        let mut gen_fb = 0u64;
        let mut pure_full = 0u64;
        let mut pure_nontaut = 0u64;
        let mut prym_full = 0u64;
        let mut prym_fb = 0u64;

        for _ in 0..cfg.p2_smooth_trials {
            let ig = (rng_smooth.next_u64() as usize) & 15;
            cur_gen = cov.c3.add_c(&cur_gen, &gen_steps[ig], &mut dummy_cost);
            let (gf, gfb) = check_g3_smoothness(&cur_gen, p, &is_fb, &mut rng_smooth);
            if gf {
                gen_full += 1;
            }
            if gfb {
                gen_fb += 1;
            }

            // Advance E(F_p) point and check pure pi_2^*(P)
            cur_pt = cov.ec.add_c(cur_pt, g_gen, &mut dummy_cost);
            if let EcPoint::Aff(x0, _) = cur_pt {
                let disc = mod_sub(mod_mul(x0, x0, p), mod_mul(4, cov.d_param, p), p);
                if legendre(disc, p) >= 0 {
                    pure_full += 1;
                    // Verify tautology: u(x) = x(x^2 - x0 x + d), so non-zero roots ALWAYS satisfy r1*r2 == d and r1+r2 == x0
                    let pb = cov.pullback(cur_pt);
                    if let Some(roots) = split_linear_roots_c(&pb.u, p, &mut rng_smooth, &mut dummy_cost) {
                        let nz: Vec<u64> = roots
                            .iter()
                            .flat_map(|&(r, m)| std::iter::repeat_n(r, m as usize))
                            .filter(|&r| r != 0)
                            .collect();
                        if nz.len() != 2
                            || mod_mul(nz[0], nz[1], p) != cov.d_param
                            || mod_add(nz[0], nz[1], p) != x0
                        {
                            pure_nontaut += 1;
                        }
                    }
                }
            }

            // Randomized pi_2^*(P) + D_Prym
            let ip = (rng_smooth.next_u64() as usize) & 15;
            cur_prym = cov.c3.add_c(&cur_prym, &prym_steps[ip], &mut dummy_cost);
            let pb = cov.pullback(cur_pt);
            let mixed = cov.c3.add_c(&pb, &cur_prym, &mut dummy_cost);
            let (pf_hit, pfb_hit) = check_g3_smoothness(&mixed, p, &is_fb, &mut rng_smooth);
            if pf_hit {
                prym_full += 1;
            }
            if pfb_hit {
                prym_fb += 1;
            }
        }

        let trials_u64 = cfg.p2_smooth_trials as u64;
        let gen_z = binomial_z(gen_fb, trials_u64, exp_fb_prob);
        let prym_z = binomial_z(prym_fb, trials_u64, exp_fb_prob);

        total_trials += trials_u64;
        sum_gen_full += gen_full;
        sum_gen_fb += gen_fb;
        sum_pure_full += pure_full;
        sum_pure_nontaut += pure_nontaut;
        sum_prym_full += prym_full;
        sum_prym_fb += prym_fb;
        sum_exp_fb_hits += (trials_u64 as f64) * exp_fb_prob;
        sum_exp_fb_var += (trials_u64 as f64) * exp_fb_prob * (1.0 - exp_fb_prob);

        // 3. End-to-end verified solves: Direct E(F_p) rho (3), pi_2^*(E) rho (3), Live GTTD g=3 IC (1)
        let g_pt = cov.ec.random_point(&mut rng_targ);
        let d_g = cov.pullback(g_pt);
        let d_prym_aux = cov.random_prym_divisor(&mut rng_targ);

        let mut rho_e_ops = 0.0;
        let mut rho_e_o30 = 0.0;
        let mut rho_e_ms = 0.0;
        let mut rho_p_ops = 0.0;
        let mut rho_p_o30 = 0.0;
        let mut ic_cops = 0.0;
        let mut ic_o30 = 0.0;
        let mut ic_ms = 0.0;
        let mut rho_e_v = 0usize;
        let mut rho_p_v = 0usize;
        let mut ic_v = 0usize;

        let fb_ic_target =
            ((cfg.p2_ic_fb_scale * (p as f64).powf(2.0 / 3.0)).ceil() as usize).max(16);

        for t_idx in 0..cfg.p2_targets {
            let secret = 2 + rng_targ.next_range(ord - 3);
            let q_pt = cov.ec.mul(secret, g_pt);
            let d_q = cov.pullback(q_pt);

            let res_e = pollard_rho_ec(&cov.ec, ord, g_pt, q_pt, cfg.p2_rho_width, &mut rng_walk);
            assert!(res_e.verified && res_e.k_rec == secret);
            rho_e_v += 1;
            rho_e_ops += res_e.cost.group_ops as f64;
            rho_e_o30 += res_e.cost.ops30() as f64;
            rho_e_ms += res_e.wall_ms;

            let res_p = pollard_rho_jac(&cov.c3, ord, &d_g, &d_q, cfg.p2_rho_width, &mut rng_walk);
            assert!(res_p.verified && res_p.k_rec == secret);
            rho_p_v += 1;
            rho_p_ops += res_p.cost.group_ops as f64;
            rho_p_o30 += res_p.cost.ops30() as f64;

            if t_idx < cfg.p2_ic_live_targets {
                let res_ic = gttd_cantor_index_calculus(
                    &cov.c3,
                    ord,
                    &d_g,
                    &d_q,
                    Some(&d_prym_aux),
                    fb_ic_target,
                    cfg.p2_ic_oversample,
                    &mut rng_walk,
                    |k| cov.ec.mul(k, g_pt) == q_pt,
                );
                assert!(res_ic.verified && res_ic.k_rec == secret);
                ic_v += 1;
                ic_cops += res_ic.cost.group_ops as f64;
                ic_o30 += res_ic.cost.ops30() as f64;
                ic_ms += res_ic.wall_ms;
            }
        }

        total_rho_e_v += rho_e_v;
        total_rho_pull_v += rho_p_v;
        total_ic_v += ic_v;

        let tf = cfg.p2_targets as f64;
        let ic_tf = cfg.p2_ic_live_targets as f64;
        let mean_rho_e_o30 = rho_e_o30 / tf;
        let mean_ic_o30 = ic_o30 / ic_tf;
        if mean_ic_o30 > mean_rho_e_o30 {
            ic_loses_count += 1;
        }

        rows.push(Panel2Row {
            bits,
            p,
            order_e: ord,
            a: a_val,
            b: b_val,
            d_param: cov.d_param,
            hom_tested: cfg.p2_hom_pairs,
            hom_passed: hom_ok,
            smooth_trials: cfg.p2_smooth_trials,
            audit_fb_abs: actual_fb_abs,
            generic_full_hits: gen_full,
            generic_fb_hits: gen_fb,
            pure_full_hits: pure_full,
            pure_nontaut_rels: pure_nontaut,
            prym_full_hits: prym_full,
            prym_fb_hits: prym_fb,
            expected_fb_prob: exp_fb_prob,
            generic_fb_z: gen_z,
            prym_fb_z: prym_z,
            rho_e_verified: rho_e_v,
            rho_pull_verified: rho_p_v,
            ic_verified: ic_v,
            rho_e_mean_ops: rho_e_ops / tf,
            rho_e_mean_ops30: mean_rho_e_o30,
            rho_e_mean_ms: rho_e_ms / tf,
            rho_pull_mean_ops: rho_p_ops / tf,
            rho_pull_mean_ops30: rho_p_o30 / tf,
            ic_mean_cantor_ops: ic_cops / ic_tf,
            ic_mean_ops30: mean_ic_o30,
            ic_mean_ms: ic_ms / ic_tf,
            ic_vs_rho_e_ops30_ratio: mean_ic_o30 / mean_rho_e_o30,
        });
    }

    let pooled_gen_z = (sum_gen_fb as f64 - sum_exp_fb_hits) / sum_exp_fb_var.sqrt();
    let pooled_prym_z = (sum_prym_fb as f64 - sum_exp_fb_hits) / sum_exp_fb_var.sqrt();

    let xs_p: Vec<f64> = rows.iter().map(|r| (r.p as f64).log2()).collect();
    let ys_rho_e_o30: Vec<f64> = rows.iter().map(|r| r.rho_e_mean_ops30.log2()).collect();
    let ys_rho_p_o30: Vec<f64> = rows.iter().map(|r| r.rho_pull_mean_ops30.log2()).collect();
    let ys_ic_cops: Vec<f64> = rows.iter().map(|r| r.ic_mean_cantor_ops.log2()).collect();
    let ys_ic_o30: Vec<f64> = rows.iter().map(|r| r.ic_mean_ops30.log2()).collect();
    let ys_ratio: Vec<f64> = rows
        .iter()
        .map(|r| r.ic_vs_rho_e_ops30_ratio.log2())
        .collect();

    let ols_rho_e = ols_fit(&xs_p, &ys_rho_e_o30);
    let ols_rho_pull = ols_fit(&xs_p, &ys_rho_p_o30);
    let ols_ic_cops = ols_fit(&xs_p, &ys_ic_cops);
    let ols_ic_o30 = ols_fit(&xs_p, &ys_ic_o30);
    let ols_div = ols_fit(&xs_p, &ys_ratio);

    let b16_rows: Vec<&Panel2Row> = rows.iter().filter(|r| r.bits == 16).collect();
    let b16_ratio_mean = b16_rows
        .iter()
        .map(|r| r.ic_vs_rho_e_ops30_ratio)
        .sum::<f64>()
        / (b16_rows.len() as f64);

    let summary = format!(
        concat!(
            "{{\n",
            "    \"total_curves\": {},\n",
            "    \"hom_tested\": {},\n",
            "    \"hom_passed\": {},\n",
            "    \"smooth_trials_total\": {},\n",
            "    \"generic_full_rate\": {:.6},\n",
            "    \"generic_fb_rate\": {:.6},\n",
            "    \"pure_full_rate\": {:.6},\n",
            "    \"pure_nontaut_rels\": {},\n",
            "    \"prym_full_rate\": {:.6},\n",
            "    \"prym_fb_rate\": {:.6},\n",
            "    \"expected_fb_rate_mean\": {:.6},\n",
            "    \"pooled_generic_fb_z\": {:.4},\n",
            "    \"pooled_prym_fb_z\": {:.4},\n",
            "    \"rho_e_verified\": {},\n",
            "    \"rho_pull_verified\": {},\n",
            "    \"ic_verified\": {},\n",
            "    \"ic_loses_to_rho_e_curves\": {},\n",
            "    \"ols_rho_e_ops30_vs_p\": {},\n",
            "    \"ols_rho_pull_ops30_vs_p\": {},\n",
            "    \"ols_ic_cantor_ops_vs_p\": {},\n",
            "    \"ols_ic_ops30_vs_p\": {},\n",
            "    \"ols_divergence_ic_over_rho_e\": {},\n",
            "    \"bits16_mean_ic_over_rho_e_ops30\": {:.2}\n",
            "  }}"
        ),
        rows.len(),
        total_hom,
        passed_hom,
        total_trials,
        (sum_gen_full as f64) / (total_trials as f64),
        (sum_gen_fb as f64) / (total_trials as f64),
        (sum_pure_full as f64) / (total_trials as f64),
        sum_pure_nontaut,
        (sum_prym_full as f64) / (total_trials as f64),
        (sum_prym_fb as f64) / (total_trials as f64),
        sum_exp_fb_hits / (total_trials as f64),
        pooled_gen_z,
        pooled_prym_z,
        total_rho_e_v,
        total_rho_pull_v,
        total_ic_v,
        ic_loses_count,
        fmt_ols(&ols_rho_e),
        fmt_ols(&ols_rho_pull),
        fmt_ols(&ols_ic_cops),
        fmt_ols(&ols_ic_o30),
        fmt_ols(&ols_div),
        b16_ratio_mean
    );

    (rows, summary)
}

// ============================================================================
// Panel 3: Same-Field F_p (3, 3)-Split g = 2 Kuhn Cover pi_3 : C_2 -> E
// ============================================================================

struct Panel3Row {
    bits: u32,
    p: u64,
    order_e: u64,
    order_ep: u64,
    alpha: u64,
    beta: u64,
    gamma: u64,
    hom_tested: usize,
    hom_passed: usize,
    order_annihilated: bool,
    smooth_trials: usize,
    audit_fb_abs: usize,
    generic_full_hits: u64,
    generic_fb_hits: u64,
    mixed_full_hits: u64,
    mixed_fb_hits: u64,
    expected_fb_prob: f64,
    generic_fb_z: f64,
    mixed_fb_z: f64,
    rho_e_verified: usize,
    rho_pull_verified: usize,
    ic_verified: usize,
    rho_e_mean_ops: f64,
    rho_e_mean_ops30: f64,
    rho_e_mean_ms: f64,
    rho_pull_mean_ops: f64,
    rho_pull_mean_ops30: f64,
    ic_mean_cantor_ops: f64,
    ic_mean_ops30: f64,
    ic_mean_ms: f64,
    ic_vs_rho_e_ops30_ratio: f64,
}

fn check_g2_smoothness(
    d: &Divisor,
    p: u64,
    is_fb: &[bool],
    rng: &mut SplitMix64,
) -> (bool, bool) {
    if d.u.deg() != 2 {
        return (false, false);
    }
    let mut cost = OpCost::default();
    if let Some(roots) = split_linear_roots_c(&d.u, p, rng, &mut cost) {
        let mut all_fb = true;
        for &(r, mult) in &roots {
            if mult > 0 && !is_fb[r as usize] {
                all_fb = false;
                break;
            }
        }
        (true, all_fb)
    } else {
        (false, false)
    }
}

fn run_panel3(cfg: &SeedsConfig) -> (Vec<Panel3Row>, String) {
    let mut rng_curve = SplitMix64::new(cfg.streams["panel3_curve_gen"]);
    let mut rng_hom = SplitMix64::new(cfg.streams["panel3_hom_audit"]);
    let mut rng_smooth = SplitMix64::new(cfg.streams["panel3_smooth_audit"]);
    let mut rng_targ = SplitMix64::new(cfg.streams["panel3_dlp_targets"]);
    let mut rng_walk = SplitMix64::new(cfg.streams["panel3_solver_walks"]);

    let mut rows = Vec::new();
    let mut total_hom = 0usize;
    let mut passed_hom = 0usize;
    let mut order_annihilated_all = 0usize;
    let mut total_trials = 0u64;
    let mut sum_gen_full = 0u64;
    let mut sum_gen_fb = 0u64;
    let mut sum_mix_full = 0u64;
    let mut sum_mix_fb = 0u64;
    let mut sum_exp_fb_hits = 0.0f64;
    let mut sum_exp_fb_var = 0.0f64;

    let mut total_rho_e_v = 0usize;
    let mut total_rho_pull_v = 0usize;
    let mut total_ic_v = 0usize;
    let mut ic_loses_solves = 0usize;
    let mut total_solves = 0usize;

    for &bits in &cfg.panel3_bits {
        let cov = loop {
            let p = sample_prime_bits(&mut rng_curve, bits);
            let mut found = None;
            for _ in 0..80 {
                let a = 1 + rng_curve.next_range(p - 1);
                let b = rng_curve.next_range(p);
                let g = 1 + rng_curve.next_range(p - 1);
                if let Some(c) = KuhnCoverG2::try_build(p, a, b, g) {
                    if c.order_e != p {
                        found = Some(c);
                        break;
                    }
                }
            }
            if let Some(res) = found {
                break res;
            }
        };

        let p = cov.p;
        let ord = cov.order_e;

        // 1. Homomorphism & split-Jacobian order check (256 pairs/curve -> 4,096 total)
        let mut hom_ok = 0usize;
        let mut dummy_cost = OpCost::default();
        for _ in 0..cfg.p3_hom_pairs {
            let p1 = cov.ec.random_point(&mut rng_hom);
            let p2 = cov.ec.random_point(&mut rng_hom);
            let lhs = cov.pullback(cov.ec.add_c(p1, p2, &mut dummy_cost));
            let rhs = cov
                .c2
                .add_c(&cov.pullback(p1), &cov.pullback(p2), &mut dummy_cost);
            if lhs == rhs && cov.c2.is_valid_reduced(&lhs) {
                hom_ok += 1;
            }
        }
        let d_check = cov.c2.random_divisor(&mut rng_hom);
        let ann_ok = cov.c2.mul(cov.order_e * cov.order_ep, &d_check).is_zero();
        if ann_ok {
            order_annihilated_all += 1;
        }
        total_hom += cfg.p3_hom_pairs;
        passed_hom += hom_ok;

        // 2. Smoothness audit (4,096 trials/curve -> 65,536 total)
        let target_fb_abs = ((cfg.p3_audit_fb_frac * (p as f64)) / 2.0).floor() as usize;
        let (is_fb, actual_fb_abs) = build_audit_fb_set(&cov.c2, target_fb_abs);
        // Exact deg-2 smooth count over actual_fb_abs conjugate pairs: 4*C(B,2) + 2*B = 2*B^2
        let bf = actual_fb_abs as f64;
        let jac_size = (cov.order_e as f64) * (cov.order_ep as f64);
        let exp_fb_prob = (2.0 * bf * bf) / jac_size;

        let gen_steps: Vec<Divisor> = (0..16)
            .map(|_| cov.c2.random_divisor(&mut rng_smooth))
            .collect();
        let ep_steps: Vec<Divisor> = (0..16)
            .map(|_| cov.random_ep_divisor(&mut rng_smooth))
            .collect();
        let g_gen = cov.ec.random_point(&mut rng_smooth);
        let mut cur_gen = cov.c2.random_divisor(&mut rng_smooth);
        let mut cur_ep = cov.random_ep_divisor(&mut rng_smooth);
        let mut cur_pt = g_gen;

        let mut gen_full = 0u64;
        let mut gen_fb = 0u64;
        let mut mix_full = 0u64;
        let mut mix_fb = 0u64;

        for _ in 0..cfg.p3_smooth_trials {
            let ig = (rng_smooth.next_u64() as usize) & 15;
            cur_gen = cov.c2.add_c(&cur_gen, &gen_steps[ig], &mut dummy_cost);
            let (gf, gfb) = check_g2_smoothness(&cur_gen, p, &is_fb, &mut rng_smooth);
            if gf {
                gen_full += 1;
            }
            if gfb {
                gen_fb += 1;
            }

            cur_pt = cov.ec.add_c(cur_pt, g_gen, &mut dummy_cost);
            let ie = (rng_smooth.next_u64() as usize) & 15;
            cur_ep = cov.c2.add_c(&cur_ep, &ep_steps[ie], &mut dummy_cost);
            let pb = cov.pullback(cur_pt);
            let mixed = cov.c2.add_c(&pb, &cur_ep, &mut dummy_cost);
            let (mf, mfb) = check_g2_smoothness(&mixed, p, &is_fb, &mut rng_smooth);
            if mf {
                mix_full += 1;
            }
            if mfb {
                mix_fb += 1;
            }
        }

        let trials_u64 = cfg.p3_smooth_trials as u64;
        let gen_z = binomial_z(gen_fb, trials_u64, exp_fb_prob);
        let mix_z = binomial_z(mix_fb, trials_u64, exp_fb_prob);

        total_trials += trials_u64;
        sum_gen_full += gen_full;
        sum_gen_fb += gen_fb;
        sum_mix_full += mix_full;
        sum_mix_fb += mix_fb;
        sum_exp_fb_hits += (trials_u64 as f64) * exp_fb_prob;
        sum_exp_fb_var += (trials_u64 as f64) * exp_fb_prob * (1.0 - exp_fb_prob);

        // 3. End-to-end verified solves (48/48 for direct E rho, pi_3^*(E) rho, AND live g=2 GTTD IC!)
        let g_pt = cov.ec.random_point(&mut rng_targ);
        let d_g = cov.pullback(g_pt);
        let d_ep_aux = cov.random_ep_divisor(&mut rng_targ);

        let mut rho_e_ops = 0.0;
        let mut rho_e_o30 = 0.0;
        let mut rho_e_ms = 0.0;
        let mut rho_p_ops = 0.0;
        let mut rho_p_o30 = 0.0;
        let mut ic_cops = 0.0;
        let mut ic_o30 = 0.0;
        let mut ic_ms = 0.0;
        let mut rho_e_v = 0usize;
        let mut rho_p_v = 0usize;
        let mut ic_v = 0usize;

        let fb_ic_target = ((cfg.p3_ic_fb_scale * (p as f64).sqrt()).ceil() as usize).max(16);

        for _ in 0..cfg.p3_targets {
            let secret = 2 + rng_targ.next_range(ord - 3);
            let q_pt = cov.ec.mul(secret, g_pt);
            let d_q = cov.pullback(q_pt);

            let res_e = pollard_rho_ec(&cov.ec, ord, g_pt, q_pt, cfg.p3_rho_width, &mut rng_walk);
            assert!(res_e.verified && res_e.k_rec == secret);
            rho_e_v += 1;
            rho_e_ops += res_e.cost.group_ops as f64;
            rho_e_o30 += res_e.cost.ops30() as f64;
            rho_e_ms += res_e.wall_ms;

            let res_p = pollard_rho_jac(&cov.c2, ord, &d_g, &d_q, cfg.p3_rho_width, &mut rng_walk);
            assert!(res_p.verified && res_p.k_rec == secret);
            rho_p_v += 1;
            rho_p_ops += res_p.cost.group_ops as f64;
            rho_p_o30 += res_p.cost.ops30() as f64;

            let res_ic = gttd_cantor_index_calculus(
                &cov.c2,
                ord,
                &d_g,
                &d_q,
                Some(&d_ep_aux),
                fb_ic_target,
                cfg.p3_ic_oversample,
                &mut rng_walk,
                |k| cov.ec.mul(k, g_pt) == q_pt,
            );
            assert!(res_ic.verified && res_ic.k_rec == secret);
            ic_v += 1;
            ic_cops += res_ic.cost.group_ops as f64;
            ic_o30 += res_ic.cost.ops30() as f64;
            ic_ms += res_ic.wall_ms;

            total_solves += 1;
            if res_ic.cost.ops30() > res_e.cost.ops30() {
                ic_loses_solves += 1;
            }
        }

        total_rho_e_v += rho_e_v;
        total_rho_pull_v += rho_p_v;
        total_ic_v += ic_v;

        let tf = cfg.p3_targets as f64;
        let mean_rho_e_o30 = rho_e_o30 / tf;
        let mean_ic_o30 = ic_o30 / tf;

        rows.push(Panel3Row {
            bits,
            p,
            order_e: ord,
            order_ep: cov.order_ep,
            alpha: cov.alpha,
            beta: cov.beta,
            gamma: cov.gamma,
            hom_tested: cfg.p3_hom_pairs,
            hom_passed: hom_ok,
            order_annihilated: ann_ok,
            smooth_trials: cfg.p3_smooth_trials,
            audit_fb_abs: actual_fb_abs,
            generic_full_hits: gen_full,
            generic_fb_hits: gen_fb,
            mixed_full_hits: mix_full,
            mixed_fb_hits: mix_fb,
            expected_fb_prob: exp_fb_prob,
            generic_fb_z: gen_z,
            mixed_fb_z: mix_z,
            rho_e_verified: rho_e_v,
            rho_pull_verified: rho_p_v,
            ic_verified: ic_v,
            rho_e_mean_ops: rho_e_ops / tf,
            rho_e_mean_ops30: mean_rho_e_o30,
            rho_e_mean_ms: rho_e_ms / tf,
            rho_pull_mean_ops: rho_p_ops / tf,
            rho_pull_mean_ops30: rho_p_o30 / tf,
            ic_mean_cantor_ops: ic_cops / tf,
            ic_mean_ops30: mean_ic_o30,
            ic_mean_ms: ic_ms / tf,
            ic_vs_rho_e_ops30_ratio: mean_ic_o30 / mean_rho_e_o30,
        });
    }

    let pooled_gen_z = (sum_gen_fb as f64 - sum_exp_fb_hits) / sum_exp_fb_var.sqrt();
    let pooled_mix_z = (sum_mix_fb as f64 - sum_exp_fb_hits) / sum_exp_fb_var.sqrt();

    let xs_p: Vec<f64> = rows.iter().map(|r| (r.p as f64).log2()).collect();
    let ys_rho_e_o30: Vec<f64> = rows.iter().map(|r| r.rho_e_mean_ops30.log2()).collect();
    let ys_rho_p_o30: Vec<f64> = rows.iter().map(|r| r.rho_pull_mean_ops30.log2()).collect();
    let ys_ic_cops: Vec<f64> = rows.iter().map(|r| r.ic_mean_cantor_ops.log2()).collect();
    let ys_ic_o30: Vec<f64> = rows.iter().map(|r| r.ic_mean_ops30.log2()).collect();
    let ys_ratio: Vec<f64> = rows
        .iter()
        .map(|r| r.ic_vs_rho_e_ops30_ratio.log2())
        .collect();

    let ols_rho_e = ols_fit(&xs_p, &ys_rho_e_o30);
    let ols_rho_pull = ols_fit(&xs_p, &ys_rho_p_o30);
    let ols_ic_cops = ols_fit(&xs_p, &ys_ic_cops);
    let ols_ic_o30 = ols_fit(&xs_p, &ys_ic_o30);
    let ols_div = ols_fit(&xs_p, &ys_ratio);

    let b16_rows: Vec<&Panel3Row> = rows.iter().filter(|r| r.bits == 16).collect();
    let b16_ratio_mean = b16_rows
        .iter()
        .map(|r| r.ic_vs_rho_e_ops30_ratio)
        .sum::<f64>()
        / (b16_rows.len() as f64);

    let summary = format!(
        concat!(
            "{{\n",
            "    \"total_curves\": {},\n",
            "    \"hom_tested\": {},\n",
            "    \"hom_passed\": {},\n",
            "    \"order_annihilated_curves\": {},\n",
            "    \"smooth_trials_total\": {},\n",
            "    \"generic_full_rate\": {:.6},\n",
            "    \"generic_fb_rate\": {:.6},\n",
            "    \"mixed_full_rate\": {:.6},\n",
            "    \"mixed_fb_rate\": {:.6},\n",
            "    \"expected_fb_rate_mean\": {:.6},\n",
            "    \"pooled_generic_fb_z\": {:.4},\n",
            "    \"pooled_mixed_fb_z\": {:.4},\n",
            "    \"rho_e_verified\": {},\n",
            "    \"rho_pull_verified\": {},\n",
            "    \"ic_verified\": {},\n",
            "    \"total_solves\": {},\n",
            "    \"ic_loses_to_rho_e_solves\": {},\n",
            "    \"ols_rho_e_ops30_vs_p\": {},\n",
            "    \"ols_rho_pull_ops30_vs_p\": {},\n",
            "    \"ols_ic_cantor_ops_vs_p\": {},\n",
            "    \"ols_ic_ops30_vs_p\": {},\n",
            "    \"ols_divergence_ic_over_rho_e\": {},\n",
            "    \"bits16_mean_ic_over_rho_e_ops30\": {:.2}\n",
            "  }}"
        ),
        rows.len(),
        total_hom,
        passed_hom,
        order_annihilated_all,
        total_trials,
        (sum_gen_full as f64) / (total_trials as f64),
        (sum_gen_fb as f64) / (total_trials as f64),
        (sum_mix_full as f64) / (total_trials as f64),
        (sum_mix_fb as f64) / (total_trials as f64),
        sum_exp_fb_hits / (total_trials as f64),
        pooled_gen_z,
        pooled_mix_z,
        total_rho_e_v,
        total_rho_pull_v,
        total_ic_v,
        total_solves,
        ic_loses_solves,
        fmt_ols(&ols_rho_e),
        fmt_ols(&ols_rho_pull),
        fmt_ols(&ols_ic_cops),
        fmt_ols(&ols_ic_o30),
        fmt_ols(&ols_div),
        b16_ratio_mean
    );

    (rows, summary)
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
            other => panic!("unknown flag: {other}"),
        }
    }
    let seeds_path = seeds_path.expect("--seeds required");
    let out_path = out_path.expect("--out required");

    let cfg = load_seeds(Path::new(&seeds_path));
    let t_total = std::time::Instant::now();

    let t1 = std::time::Instant::now();
    let (p1_rows, p1_sum) = run_panel1(&cfg);
    let p1_s = t1.elapsed().as_secs_f64();

    let t2 = std::time::Instant::now();
    let (p2_rows, p2_sum) = run_panel2(&cfg);
    let p2_s = t2.elapsed().as_secs_f64();

    let t3 = std::time::Instant::now();
    let (p3_rows, p3_sum) = run_panel3(&cfg);
    let p3_s = t3.elapsed().as_secs_f64();

    let total_s = t_total.elapsed().as_secs_f64();

    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-SAMEFIELD-HIGHERGENUS-PRYM-CANTOR-20261225\",\n");
    json.push_str(&format!("  \"wall_s_total\": {:.4},\n", total_s));
    json.push_str(&format!("  \"wall_s_panel1\": {:.4},\n", p1_s));
    json.push_str(&format!("  \"wall_s_panel2\": {:.4},\n", p2_s));
    json.push_str(&format!("  \"wall_s_panel3\": {:.4},\n", p3_s));

    json.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\": {}, \"p_bits\": {}, \"jac_order\": {}, \"jac_bits\": {:.4}, \"axioms_tested\": {}, \"axioms_passed\": {}, \"targets\": {}, \"ic_verified\": {}, \"rho_verified\": {}, \"fb_size\": {}, \"ic_mean_cantor_ops\": {:.2}, \"rho_mean_cantor_ops\": {:.2}, \"ic_mean_ops30\": {:.2}, \"rho_mean_ops30\": {:.2}, \"ic_mean_la_fmul\": {:.2}, \"ic_mean_wall_ms\": {:.4}, \"rho_mean_wall_ms\": {:.4}}}{}\n",
            r.p, r.p_bits, r.jac_order, r.jac_bits, r.axioms_tested, r.axioms_passed,
            r.targets, r.ic_verified, r.rho_verified, r.fb_size,
            r.ic_mean_cantor_ops, r.rho_mean_cantor_ops, r.ic_mean_ops30, r.rho_mean_ops30,
            r.ic_mean_la_fmul, r.ic_mean_wall_ms, r.rho_mean_wall_ms, comma
        ));
    }
    json.push_str("  ],\n");
    json.push_str(&format!("  \"panel1_summary\": {},\n", p1_sum));

    json.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order_e\": {}, \"a\": {}, \"b\": {}, \"d_param\": {}, \"hom_tested\": {}, \"hom_passed\": {}, \"smooth_trials\": {}, \"audit_fb_abs\": {}, \"generic_full_hits\": {}, \"generic_fb_hits\": {}, \"pure_full_hits\": {}, \"pure_nontaut_rels\": {}, \"prym_full_hits\": {}, \"prym_fb_hits\": {}, \"expected_fb_prob\": {:.6}, \"generic_fb_z\": {:.4}, \"prym_fb_z\": {:.4}, \"rho_e_verified\": {}, \"rho_pull_verified\": {}, \"ic_verified\": {}, \"rho_e_mean_ops\": {:.2}, \"rho_e_mean_ops30\": {:.2}, \"rho_e_mean_ms\": {:.4}, \"rho_pull_mean_ops\": {:.2}, \"rho_pull_mean_ops30\": {:.2}, \"ic_mean_cantor_ops\": {:.2}, \"ic_mean_ops30\": {:.2}, \"ic_mean_ms\": {:.4}, \"ic_vs_rho_e_ops30_ratio\": {:.2}}}{}\n",
            r.bits, r.p, r.order_e, r.a, r.b, r.d_param, r.hom_tested, r.hom_passed,
            r.smooth_trials, r.audit_fb_abs, r.generic_full_hits, r.generic_fb_hits,
            r.pure_full_hits, r.pure_nontaut_rels, r.prym_full_hits, r.prym_fb_hits,
            r.expected_fb_prob, r.generic_fb_z, r.prym_fb_z,
            r.rho_e_verified, r.rho_pull_verified, r.ic_verified,
            r.rho_e_mean_ops, r.rho_e_mean_ops30, r.rho_e_mean_ms,
            r.rho_pull_mean_ops, r.rho_pull_mean_ops30,
            r.ic_mean_cantor_ops, r.ic_mean_ops30, r.ic_mean_ms,
            r.ic_vs_rho_e_ops30_ratio, comma
        ));
    }
    json.push_str("  ],\n");
    json.push_str(&format!("  \"panel2_summary\": {},\n", p2_sum));

    json.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order_e\": {}, \"order_ep\": {}, \"alpha\": {}, \"beta\": {}, \"gamma\": {}, \"hom_tested\": {}, \"hom_passed\": {}, \"order_annihilated\": {}, \"smooth_trials\": {}, \"audit_fb_abs\": {}, \"generic_full_hits\": {}, \"generic_fb_hits\": {}, \"mixed_full_hits\": {}, \"mixed_fb_hits\": {}, \"expected_fb_prob\": {:.6}, \"generic_fb_z\": {:.4}, \"mixed_fb_z\": {:.4}, \"rho_e_verified\": {}, \"rho_pull_verified\": {}, \"ic_verified\": {}, \"rho_e_mean_ops\": {:.2}, \"rho_e_mean_ops30\": {:.2}, \"rho_e_mean_ms\": {:.4}, \"rho_pull_mean_ops\": {:.2}, \"rho_pull_mean_ops30\": {:.2}, \"ic_mean_cantor_ops\": {:.2}, \"ic_mean_ops30\": {:.2}, \"ic_mean_ms\": {:.4}, \"ic_vs_rho_e_ops30_ratio\": {:.2}}}{}\n",
            r.bits, r.p, r.order_e, r.order_ep, r.alpha, r.beta, r.gamma,
            r.hom_tested, r.hom_passed, r.order_annihilated, r.smooth_trials, r.audit_fb_abs,
            r.generic_full_hits, r.generic_fb_hits, r.mixed_full_hits, r.mixed_fb_hits,
            r.expected_fb_prob, r.generic_fb_z, r.mixed_fb_z,
            r.rho_e_verified, r.rho_pull_verified, r.ic_verified,
            r.rho_e_mean_ops, r.rho_e_mean_ops30, r.rho_e_mean_ms,
            r.rho_pull_mean_ops, r.rho_pull_mean_ops30,
            r.ic_mean_cantor_ops, r.ic_mean_ops30, r.ic_mean_ms,
            r.ic_vs_rho_e_ops30_ratio, comma
        ));
    }
    json.push_str("  ],\n");
    json.push_str(&format!("  \"panel3_summary\": {}\n", p3_sum));
    json.push_str("}\n");

    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(out_p, json).expect("write results json");
    eprintln!(
        "Wave 66C complete in {:.3}s (P1: {:.3}s, P2: {:.3}s, P3: {:.3}s)",
        total_s, p1_s, p2_s, p3_s
    );
}
