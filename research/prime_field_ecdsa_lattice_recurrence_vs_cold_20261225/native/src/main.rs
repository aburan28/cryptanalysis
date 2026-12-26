#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_ecdsa_lattice_vs_cold::{
    ecdsa_sign, ecdsa_verify, generate_prime_order_curve, hnp_sig_count, mod_add, mod_inv,
    mod_mul, montgomery_batch_inv, ols_log2, pollard_rho_montgomery_batch, pollard_rho_single_w16,
    recover_ecdsa_recurrence_known_ab, recover_ecdsa_recurrence_unknown_ab, run_multitarget_trial,
    solve_hnp_instance, Curve, EcdsaSig, OlsFit, OpCounter, SplitMix64,
};

struct SeedsConfig {
    stream_p1a_curves: u64,
    stream_p1a_keys: u64,
    stream_p1a_rho: u64,
    stream_p1b_curves: u64,
    stream_p1b_inst: u64,
    stream_p2a_inst: u64,
    stream_p2b_curves: u64,
    stream_p2b_trials: u64,
    stream_p3_curves: u64,
    stream_p3_targets: u64,
    stream_p3_xcheck: u64,
    p1a_bits: Vec<u32>,
    p1a_targets_per_curve: usize,
    p1a_rho_targets_per_curve: usize,
    p1b_2a_bits: Vec<u32>,
    p1b_2a_inst_per_curve: usize,
    p1b_control_leakages: Vec<u32>,
    p2a_cliff_leakages: Vec<u32>,
    hnp_lll_delta: f64,
    hnp_sig_margin_bits: u32,
    hnp_sig_extra_rows: usize,
    p2b_bits: Vec<u32>,
    p2b_target_counts: Vec<usize>,
    p2b_trials_per_curve: usize,
    p3_bits: Vec<u32>,
    p3_batch_sizes: Vec<usize>,
    p3_targets_per_curve: usize,
    p3_timing_repeats: usize,
    p3_xcheck_per_curve: usize,
}

fn find_json_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &text[pos + pat.len()..];
    let colon = after.find(':').unwrap();
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().unwrap()
}

fn find_json_f64(text: &str, key: &str) -> f64 {
    let pat = format!("\"{key}\"");
    let pos = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &text[pos + pat.len()..];
    let colon = after.find(':').unwrap();
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().unwrap()
}

fn find_json_u32_array(text: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let pos = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &text[pos + pat.len()..];
    let lb = after.find('[').unwrap();
    let rb = after[lb..].find(']').unwrap();
    let inside = &after[lb + 1..lb + rb];
    inside
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().unwrap())
            }
        })
        .collect()
}

fn parse_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    SeedsConfig {
        stream_p1a_curves: find_json_u64(&text, "panel1a_curve_gen"),
        stream_p1a_keys: find_json_u64(&text, "panel1a_recurrence_keys"),
        stream_p1a_rho: find_json_u64(&text, "panel1a_matched_rho"),
        stream_p1b_curves: find_json_u64(&text, "panel1b_hnp_curve_gen"),
        stream_p1b_inst: find_json_u64(&text, "panel1b_hnp_instances"),
        stream_p2a_inst: find_json_u64(&text, "panel2a_cliff_instances"),
        stream_p2b_curves: find_json_u64(&text, "panel2b_curve_gen"),
        stream_p2b_trials: find_json_u64(&text, "panel2b_multitarget_trials"),
        stream_p3_curves: find_json_u64(&text, "panel3_curve_gen"),
        stream_p3_targets: find_json_u64(&text, "panel3_batch_rho_targets"),
        stream_p3_xcheck: find_json_u64(&text, "panel3_montgomery_crosscheck"),
        p1a_bits: find_json_u32_array(&text, "panel1a_curve_bits"),
        p1a_targets_per_curve: find_json_u64(&text, "targets_per_curve") as usize,
        p1a_rho_targets_per_curve: find_json_u64(&text, "matched_rho_targets_per_curve") as usize,
        p1b_2a_bits: find_json_u32_array(&text, "panel1b_and_2a_curve_bits"),
        p1b_2a_inst_per_curve: find_json_u64(&text, "instances_per_curve") as usize,
        p1b_control_leakages: find_json_u32_array(&text, "control_leakages"),
        p2a_cliff_leakages: find_json_u32_array(&text, "cliff_leakages"),
        hnp_lll_delta: find_json_f64(&text, "lll_delta"),
        hnp_sig_margin_bits: find_json_u64(&text, "sig_margin_bits") as u32,
        hnp_sig_extra_rows: find_json_u64(&text, "sig_extra_rows") as usize,
        p2b_bits: find_json_u32_array(&text, "panel2b_curve_bits"),
        p2b_target_counts: find_json_u32_array(&text, "target_counts")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p2b_trials_per_curve: find_json_u64(&text, "trials_per_curve") as usize,
        p3_bits: find_json_u32_array(&text, "panel3_curve_bits"),
        p3_batch_sizes: find_json_u32_array(&text, "batch_sizes")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p3_targets_per_curve: {
            let p3_sec = text.find("\"panel3_params\"").unwrap();
            find_json_u64(&text[p3_sec..], "targets_per_curve") as usize
        },
        p3_timing_repeats: find_json_u64(&text, "timing_repeats") as usize,
        p3_xcheck_per_curve: find_json_u64(&text, "exactness_checks_per_curve") as usize,
    }
}

fn ols_json(f: OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
        f.slope, f.intercept, f.r2, f.ci95_lo, f.ci95_hi, f.n
    )
}

fn median_f64(mut xs: Vec<f64>) -> f64 {
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mid = xs.len() / 2;
    if xs.len().is_multiple_of(2) {
        0.5 * (xs[mid - 1] + xs[mid])
    } else {
        xs[mid]
    }
}

fn mean_f64(xs: &[f64]) -> f64 {
    xs.iter().sum::<f64>() / (xs.len() as f64)
}

fn generate_valid_recurrence_quad(
    curve: &Curve,
    d: u64,
    rng: &mut SplitMix64,
) -> ([EcdsaSig; 4], u64, u64) {
    let q = curve.scalar_mul(d, curve.generator());
    loop {
        let a = rng.gen_range(2, curve.n - 1);
        let b = rng.gen_range(1, curve.n - 1);
        let mut k = rng.gen_range(2, curve.n - 1);
        let mut sigs = Vec::with_capacity(4);
        let mut ok = true;
        for _ in 0..4 {
            let z = rng.gen_range(1, curve.n);
            match ecdsa_sign(curve, d, z, k) {
                Some(sig) if ecdsa_verify(curve, q, sig) => {
                    sigs.push(sig);
                    k = mod_add(mod_mul(a, k, curve.n), b, curve.n);
                }
                _ => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        let arr = [sigs[0], sigs[1], sigs[2], sigs[3]];
        // Ensure non-degenerate known-(a,b) denominator
        let mut probe_ops = OpCounter::new();
        if recover_ecdsa_recurrence_known_ab(curve.n, arr[0], arr[1], a, b, &mut probe_ops)
            != Some(d)
        {
            continue;
        }
        if recover_ecdsa_recurrence_unknown_ab(curve, q, &arr, &mut probe_ops).is_none() {
            continue;
        }
        return (arr, a, b);
    }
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
            _ => panic!("unknown arg: {}", args[i]),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty());

    let t_total = Instant::now();
    let cfg = parse_seeds(&seeds_path);

    // =========================================================================
    // PANEL 1A: Live O(1) Linear-Recurrence ECDSA vs Matched Cold Pollard Rho
    // =========================================================================
    let mut rng_p1a_c = SplitMix64::new(cfg.stream_p1a_curves);
    let mut rng_p1a_k = SplitMix64::new(cfg.stream_p1a_keys);
    let mut rng_p1a_r = SplitMix64::new(cfg.stream_p1a_rho);

    let p1a_curves: Vec<Curve> = cfg
        .p1a_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p1a_c))
        .collect();

    let mut p1a_rows_json = Vec::new();
    let mut p1a_total_targets = 0usize;
    let mut p1a_known_verified = 0usize;
    let mut p1a_unknown_verified = 0usize;
    let mut p1a_sigs_verified = 0usize;
    let mut p1a_rho_total = 0usize;
    let mut p1a_rho_verified = 0usize;

    let mut p1a_log2_n = Vec::new();
    let mut p1a_log2_known_ops = Vec::new();
    let mut p1a_log2_unknown_ops = Vec::new();
    let mut p1a_log2_rho_ops = Vec::new();
    let mut p1a_speedup_16b_known = Vec::new();
    let mut p1a_speedup_32b_known = Vec::new();
    let mut p1a_speedup_32b_unknown = Vec::new();

    for (idx, curve) in p1a_curves.iter().enumerate() {
        let mut known_ops_vec = Vec::new();
        let mut unknown_ops_vec = Vec::new();
        let mut known_us_vec = Vec::new();
        let mut unknown_us_vec = Vec::new();
        let mut curve_known_ok = 0usize;
        let mut curve_unknown_ok = 0usize;

        for _ in 0..cfg.p1a_targets_per_curve {
            p1a_total_targets += 1;
            let d = rng_p1a_k.gen_range(2, curve.n - 1);
            let q = curve.scalar_mul(d, curve.generator());
            let (sigs, a, b) = generate_valid_recurrence_quad(curve, d, &mut rng_p1a_k);
            p1a_sigs_verified += 4;

            let mut ops_k = OpCounter::new();
            let tk = Instant::now();
            let d_k = recover_ecdsa_recurrence_known_ab(curve.n, sigs[0], sigs[1], a, b, &mut ops_k);
            let us_k = tk.elapsed().as_secs_f64() * 1e6;
            if let Some(dk) = d_k {
                if curve.verify_dlog(dk, q) {
                    p1a_known_verified += 1;
                    curve_known_ok += 1;
                }
            }
            known_ops_vec.push(ops_k.ops30() as f64);
            known_us_vec.push(us_k);

            let mut ops_u = OpCounter::new();
            let tu = Instant::now();
            let res_u = recover_ecdsa_recurrence_unknown_ab(curve, q, &sigs, &mut ops_u);
            let us_u = tu.elapsed().as_secs_f64() * 1e6;
            if let Some((du, ar, br)) = res_u {
                if curve.verify_dlog(du, q) && ar == a && br == b {
                    p1a_unknown_verified += 1;
                    curve_unknown_ok += 1;
                }
            }
            unknown_ops_vec.push(ops_u.ops30() as f64);
            unknown_us_vec.push(us_u);
        }

        let mut rho_ops_vec = Vec::new();
        let mut rho_steps_vec = Vec::new();
        let mut rho_us_vec = Vec::new();
        for _ in 0..cfg.p1a_rho_targets_per_curve {
            p1a_rho_total += 1;
            let d = rng_p1a_r.gen_range(2, curve.n - 1);
            let q = curve.scalar_mul(d, curve.generator());
            let seed = rng_p1a_r.next_u64();
            let tr = Instant::now();
            let (kr, steps, rops) = pollard_rho_single_w16(curve, q, seed);
            let us_r = tr.elapsed().as_secs_f64() * 1e6;
            if curve.verify_dlog(kr, q) {
                p1a_rho_verified += 1;
            }
            rho_ops_vec.push(rops.ops30() as f64);
            rho_steps_vec.push(steps as f64);
            rho_us_vec.push(us_r);
        }

        let m_known_ops = mean_f64(&known_ops_vec);
        let m_unknown_ops = mean_f64(&unknown_ops_vec);
        let m_rho_ops = mean_f64(&rho_ops_vec);
        let m_rho_steps = mean_f64(&rho_steps_vec);
        let speedup_known = m_rho_ops / m_known_ops;
        let speedup_unknown = m_rho_ops / m_unknown_ops;

        p1a_log2_n.push((curve.n as f64).log2());
        p1a_log2_known_ops.push(m_known_ops.log2());
        p1a_log2_unknown_ops.push(m_unknown_ops.log2());
        p1a_log2_rho_ops.push(m_rho_ops.log2());
        if curve.bits == 16 {
            p1a_speedup_16b_known.push(speedup_known);
        }
        if curve.bits == 32 {
            p1a_speedup_32b_known.push(speedup_known);
            p1a_speedup_32b_unknown.push(speedup_unknown);
        }

        p1a_rows_json.push(format!(
            "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"known_verified\":{},\"unknown_verified\":{},\"known_mean_ops30\":{:.2},\"unknown_mean_ops30\":{:.2},\"rho_mean_steps\":{:.2},\"rho_mean_ops30\":{:.2},\"known_mean_us\":{:.3},\"unknown_mean_us\":{:.3},\"rho_mean_us\":{:.3},\"speedup_known_ops30\":{:.2},\"speedup_unknown_ops30\":{:.2}}}",
            idx,
            curve.bits,
            curve.p,
            curve.n,
            curve_known_ok,
            curve_unknown_ok,
            m_known_ops,
            m_unknown_ops,
            m_rho_steps,
            m_rho_ops,
            mean_f64(&known_us_vec),
            mean_f64(&unknown_us_vec),
            mean_f64(&rho_us_vec),
            speedup_known,
            speedup_unknown
        ));
    }

    let p1a_known_ols = ols_log2(&p1a_log2_n, &p1a_log2_known_ops);
    let p1a_unknown_ols = ols_log2(&p1a_log2_n, &p1a_log2_unknown_ops);
    let p1a_rho_ols = ols_log2(&p1a_log2_n, &p1a_log2_rho_ops);

    // =========================================================================
    // PANEL 1B & 2A: Biased-Nonce HNP Positive Controls & ell -> 0 Cliff Sweep
    // =========================================================================
    let mut rng_hnp_c = SplitMix64::new(cfg.stream_p1b_curves);
    let mut rng_hnp_i = SplitMix64::new(cfg.stream_p1b_inst ^ cfg.stream_p2a_inst);

    let hnp_curves: Vec<Curve> = cfg
        .p1b_2a_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_hnp_c))
        .collect();

    // Pre-generate 64 deterministic (curve, d, Q, m uniform ECDSA signatures) instances
    // so EVERY ell in {6, 4, 3, 2, 1, 0} is evaluated on the EXACT SAME 64 signature sets!
    struct HnpFixture {
        curve_idx: usize,
        bits: u32,
        d: u64,
        q: prime_ecdsa_lattice_vs_cold::EcPoint,
        sigs: Vec<EcdsaSig>,
        nonces: Vec<u64>,
    }
    let mut hnp_fixtures = Vec::new();
    for (cidx, curve) in hnp_curves.iter().enumerate() {
        let m = hnp_sig_count(curve.bits, cfg.hnp_sig_margin_bits, cfg.hnp_sig_extra_rows);
        for _ in 0..cfg.p1b_2a_inst_per_curve {
            let d = rng_hnp_i.gen_range(2, curve.n - 1);
            let q = curve.scalar_mul(d, curve.generator());
            let mut sigs = Vec::with_capacity(m);
            let mut nonces = Vec::with_capacity(m);
            while sigs.len() < m {
                let k = rng_hnp_i.gen_range(1, curve.n);
                let z = rng_hnp_i.gen_range(1, curve.n);
                if let Some(sig) = ecdsa_sign(curve, d, z, k) {
                    if ecdsa_verify(curve, q, sig) {
                        sigs.push(sig);
                        nonces.push(k);
                    }
                }
            }
            hnp_fixtures.push(HnpFixture {
                curve_idx: cidx,
                bits: curve.bits,
                d,
                q,
                sigs,
                nonces,
            });
        }
    }

    let mut cliff_rows_json = Vec::new();
    let mut p1b_control_total = 0usize;
    let mut p1b_control_recovered = 0usize;
    let mut p1b_ell6_rate = 0.0;
    let mut p1b_ell4_rate = 0.0;
    let mut p1b_ell3_rate = 0.0;
    let mut p2a_ell0_recovered = 0usize;
    let mut p2a_ell0_total = 0usize;
    let mut p2a_ell0_ratio_gt1 = 0usize;
    let mut p2a_ell0_mean_ratio = 0.0;
    let mut p2a_ell0_min_ratio = f64::INFINITY;

    for &ell in &cfg.p2a_cliff_leakages {
        let mut babai_ok = 0usize;
        let mut kannan_ok = 0usize;
        let mut any_ok = 0usize;
        let mut ratio_gt1 = 0usize;
        let mut ratios = Vec::new();
        let mut swaps_bv = Vec::new();
        let mut swaps_k = Vec::new();
        let mut wall_ms_vec = Vec::new();
        let mut m_min = usize::MAX;
        let mut m_max = 0usize;

        for fx in &hnp_fixtures {
            let curve = &hnp_curves[fx.curve_idx];
            let t0 = Instant::now();
            let out = solve_hnp_instance(
                curve,
                fx.q,
                fx.d,
                &fx.sigs,
                &fx.nonces,
                ell,
                cfg.hnp_lll_delta,
            );
            let ms = t0.elapsed().as_secs_f64() * 1e3;
            wall_ms_vec.push(ms);
            m_min = m_min.min(out.m_sigs);
            m_max = m_max.max(out.m_sigs);
            if out.babai_recovered {
                babai_ok += 1;
            }
            if out.kannan_recovered {
                kannan_ok += 1;
            }
            if out.any_recovered {
                any_ok += 1;
            }
            if out.target_over_gh > 1.0 {
                ratio_gt1 += 1;
            }
            ratios.push(out.target_over_gh);
            swaps_bv.push(out.lll_swaps_bv as f64);
            swaps_k.push(out.lll_swaps_kannan as f64);
            let _ = fx.bits;
        }

        let total = hnp_fixtures.len();
        let rate = (any_ok as f64) / (total as f64);
        let min_ratio = ratios.iter().cloned().fold(f64::INFINITY, f64::min);
        let max_ratio = ratios.iter().cloned().fold(0.0f64, f64::max);
        let mean_ratio = mean_f64(&ratios);

        if cfg.p1b_control_leakages.contains(&ell) {
            p1b_control_total += total;
            p1b_control_recovered += any_ok;
        }
        if ell == 6 {
            p1b_ell6_rate = rate;
        } else if ell == 4 {
            p1b_ell4_rate = rate;
        } else if ell == 3 {
            p1b_ell3_rate = rate;
        } else if ell == 0 {
            p2a_ell0_recovered = any_ok;
            p2a_ell0_total = total;
            p2a_ell0_ratio_gt1 = ratio_gt1;
            p2a_ell0_mean_ratio = mean_ratio;
            p2a_ell0_min_ratio = min_ratio;
        }

        cliff_rows_json.push(format!(
            "{{\"ell_bits\":{},\"total_instances\":{},\"m_min\":{},\"m_max\":{},\"babai_recovered\":{},\"kannan_recovered\":{},\"any_recovered\":{},\"recovery_rate\":{:.6},\"mean_target_over_gh\":{:.6},\"min_target_over_gh\":{:.6},\"max_target_over_gh\":{:.6},\"count_ratio_gt_1\":{},\"mean_lll_swaps_bv\":{:.2},\"mean_lll_swaps_kannan\":{:.2},\"mean_wall_ms\":{:.4}}}",
            ell,
            total,
            m_min,
            m_max,
            babai_ok,
            kannan_ok,
            any_ok,
            rate,
            mean_ratio,
            min_ratio,
            max_ratio,
            ratio_gt1,
            mean_f64(&swaps_bv),
            mean_f64(&swaps_k),
            mean_f64(&wall_ms_vec)
        ));
    }

    // =========================================================================
    // PANEL 2B: Multi-Target L-Instance Pollard Rho Shootout (16..22b)
    // =========================================================================
    let mut rng_p2b_c = SplitMix64::new(cfg.stream_p2b_curves);
    let mut rng_p2b_t = SplitMix64::new(cfg.stream_p2b_trials);

    let p2b_curves: Vec<Curve> = cfg
        .p2b_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p2b_c))
        .collect();

    let mut p2b_curve_l_rows_json = Vec::new();
    let mut p2b_summary_by_l_json = Vec::new();
    let mut p2b_total_verified_solves = 0usize;
    let mut p2b_total_expected_solves = 0usize;

    // Store per-(curve, L) means to compute L-ratios and OLS alpha_N per L
    let n_p2b = p2b_curves.len();
    let n_l = cfg.p2b_target_counts.len();
    let mut first_rounds_mat = vec![vec![0.0f64; n_l]; n_p2b];
    let mut first_total_ops_mat = vec![vec![0.0f64; n_l]; n_p2b];
    let mut fixed_q1_mat = vec![vec![0.0f64; n_l]; n_p2b];
    let mut ks_all_mat = vec![vec![0.0f64; n_l]; n_p2b];
    let mut ks_amort_mat = vec![vec![0.0f64; n_l]; n_p2b];

    for (cidx, curve) in p2b_curves.iter().enumerate() {
        for (lidx, &l_cnt) in cfg.p2b_target_counts.iter().enumerate() {
            let mut f_rounds = Vec::new();
            let mut f_tot_ops = Vec::new();
            let mut q1_rounds = Vec::new();
            let mut ks_all = Vec::new();
            let mut ks_am = Vec::new();

            for _ in 0..cfg.p2b_trials_per_curve {
                let mut targets = Vec::with_capacity(l_cnt);
                for _ in 0..l_cnt {
                    let k = rng_p2b_t.gen_range(2, curve.n - 1);
                    targets.push(curve.scalar_mul(k, curve.generator()));
                }
                let tseed = rng_p2b_t.next_u64();
                let res = run_multitarget_trial(curve, &targets, tseed);
                p2b_total_expected_solves += l_cnt + 2;
                p2b_total_verified_solves += res.ks_verified_count
                    + usize::from(res.lockstep_first_verified)
                    + usize::from(res.lockstep_q1_verified);

                f_rounds.push(res.lockstep_first_hit_rounds as f64);
                f_tot_ops.push(res.lockstep_first_hit_total_ops as f64);
                q1_rounds.push(res.lockstep_fixed_q1_rounds as f64);
                ks_all.push(res.ks_all_l_total_steps as f64);
                ks_am.push(res.ks_amortized_steps_per_target);
            }

            let mf = mean_f64(&f_rounds);
            let mft = mean_f64(&f_tot_ops);
            let mq1 = mean_f64(&q1_rounds);
            let mks = mean_f64(&ks_all);
            let mka = mean_f64(&ks_am);

            first_rounds_mat[cidx][lidx] = mf;
            first_total_ops_mat[cidx][lidx] = mft;
            fixed_q1_mat[cidx][lidx] = mq1;
            ks_all_mat[cidx][lidx] = mks;
            ks_amort_mat[cidx][lidx] = mka;

            p2b_curve_l_rows_json.push(format!(
                "{{\"curve_idx\":{},\"bits\":{},\"n\":{},\"L\":{},\"first_hit_rounds\":{:.2},\"first_hit_total_ops\":{:.2},\"fixed_q1_rounds\":{:.2},\"ks_all_l_steps\":{:.2},\"ks_amortized_per_target\":{:.2}}}",
                cidx, curve.bits, curve.n, l_cnt, mf, mft, mq1, mks, mka
            ));
        }
    }

    let p2b_log2_n: Vec<f64> = p2b_curves.iter().map(|c| (c.n as f64).log2()).collect();
    for (lidx, &l_cnt) in cfg.p2b_target_counts.iter().enumerate() {
        let mut first_speedups = Vec::new();
        let mut first_tot_ratios = Vec::new();
        let mut q1_ratios = Vec::new();
        let mut ks_all_ratios = Vec::new();
        let mut ks_amort_speedups = Vec::new();
        let mut log2_ks_all = Vec::new();
        let mut log2_first_rounds = Vec::new();

        for cidx in 0..n_p2b {
            first_speedups.push(first_rounds_mat[cidx][0] / first_rounds_mat[cidx][lidx]);
            first_tot_ratios.push(first_total_ops_mat[cidx][lidx] / first_total_ops_mat[cidx][0]);
            q1_ratios.push(fixed_q1_mat[cidx][lidx] / fixed_q1_mat[cidx][0]);
            ks_all_ratios.push(ks_all_mat[cidx][lidx] / ks_all_mat[cidx][0]);
            ks_amort_speedups.push(ks_amort_mat[cidx][0] / ks_amort_mat[cidx][lidx]);
            log2_ks_all.push(ks_all_mat[cidx][lidx].log2());
            log2_first_rounds.push(first_rounds_mat[cidx][lidx].log2());
        }

        let ols_ks_all = ols_log2(&p2b_log2_n, &log2_ks_all);
        let ols_first = ols_log2(&p2b_log2_n, &log2_first_rounds);

        p2b_summary_by_l_json.push(format!(
            "{{\"L\":{},\"sqrt_L\":{:.4},\"mean_first_hit_depth_speedup\":{:.4},\"mean_first_hit_total_ops_ratio\":{:.4},\"mean_fixed_q1_ratio\":{:.4},\"mean_ks_all_l_ratio\":{:.4},\"mean_ks_amortized_speedup\":{:.4},\"ols_ks_all_l\":{},\"ols_first_hit_depth\":{}}}",
            l_cnt,
            (l_cnt as f64).sqrt(),
            mean_f64(&first_speedups),
            mean_f64(&first_tot_ratios),
            mean_f64(&q1_ratios),
            mean_f64(&ks_all_ratios),
            mean_f64(&ks_amort_speedups),
            ols_json(ols_ks_all),
            ols_json(ols_first)
        ));
    }

    // =========================================================================
    // PANEL 3: Montgomery B-Way Batch Inversion Throughput vs Omega(sqrt(N))
    // =========================================================================
    let mut rng_p3_c = SplitMix64::new(cfg.stream_p3_curves);
    let mut rng_p3_t = SplitMix64::new(cfg.stream_p3_targets);
    let mut rng_p3_x = SplitMix64::new(cfg.stream_p3_xcheck);

    let p3_curves: Vec<Curve> = cfg
        .p3_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p3_c))
        .collect();

    // Exactness cross-check of Montgomery batch inversion across all curves & batch sizes
    let mut mont_total_batches = 0usize;
    let mut mont_exact_batches = 0usize;
    let mut mont_total_elements = 0usize;
    let mut mont_exact_elements = 0usize;
    let mut mont_opcount_exact = 0usize;

    for curve in &p3_curves {
        for &b in &cfg.p3_batch_sizes {
            let mut zs = vec![0u64; b];
            let mut out = vec![0u64; b];
            let mut prefix = vec![0u64; b];
            for _ in 0..cfg.p3_xcheck_per_curve {
                mont_total_batches += 1;
                for z in &mut zs {
                    *z = rng_p3_x.gen_range(1, curve.p);
                }
                let mut ops = OpCounter::new();
                montgomery_batch_inv(&zs, curve.p, &mut out, &mut prefix, &mut ops);
                let mut batch_ok = true;
                for i in 0..b {
                    mont_total_elements += 1;
                    let ref_inv = mod_inv(zs[i], curve.p).unwrap();
                    if out[i] == ref_inv && mod_mul(zs[i], out[i], curve.p) == 1 {
                        mont_exact_elements += 1;
                    } else {
                        batch_ok = false;
                    }
                }
                if batch_ok {
                    mont_exact_batches += 1;
                }
                if ops.finv == 1 && ops.fmul == 3 * (b as u64 - 1) {
                    mont_opcount_exact += 1;
                }
            }
        }
    }

    let n_p3 = p3_curves.len();
    let n_b = cfg.p3_batch_sizes.len();
    let mut p3_steps_mat = vec![vec![0.0f64; n_b]; n_p3];
    let mut p3_ops30_mat = vec![vec![0.0f64; n_b]; n_p3];
    let mut p3_ops30_per_step_mat = vec![vec![0.0f64; n_b]; n_p3];
    let mut p3_ns_per_step_mat = vec![vec![0.0f64; n_b]; n_p3];
    let mut p3_wall_ms_mat = vec![vec![0.0f64; n_b]; n_p3];
    let mut p3_rows_json = Vec::new();
    let mut p3_total_solves = 0usize;
    let mut p3_verified_solves = 0usize;

    for (cidx, curve) in p3_curves.iter().enumerate() {
        // Generate fixed target set per curve so all B in {1,4,16,64} solve identical targets
        let mut targets = Vec::with_capacity(cfg.p3_targets_per_curve);
        let mut target_seeds = Vec::with_capacity(cfg.p3_targets_per_curve);
        for _ in 0..cfg.p3_targets_per_curve {
            let k = rng_p3_t.gen_range(2, curve.n - 1);
            targets.push(curve.scalar_mul(k, curve.generator()));
            target_seeds.push(rng_p3_t.next_u64());
        }

        for (bidx, &batch_b) in cfg.p3_batch_sizes.iter().enumerate() {
            let mut steps_vec = Vec::new();
            let mut ops30_vec = Vec::new();
            let mut ops_step_vec = Vec::new();
            let mut wall_ms_vec = Vec::new();
            let mut ns_step_vec = Vec::new();

            for (tidx, &q) in targets.iter().enumerate() {
                p3_total_solves += 1;
                let seed = target_seeds[tidx] ^ ((batch_b as u64).wrapping_mul(0x9E37_79B9));
                let mut rep_ms = Vec::with_capacity(cfg.p3_timing_repeats);
                let mut last_res = None;
                for _ in 0..cfg.p3_timing_repeats {
                    let r = pollard_rho_montgomery_batch(curve, q, batch_b, seed);
                    rep_ms.push(r.walk_wall_ms);
                    last_res = Some(r);
                }
                let r = last_res.unwrap();
                if r.verified {
                    p3_verified_solves += 1;
                }
                let med_ms = median_f64(rep_ms);
                let steps_f = r.group_steps as f64;
                let ops30_f = r.ops.ops30() as f64;
                steps_vec.push(steps_f);
                ops30_vec.push(ops30_f);
                ops_step_vec.push(ops30_f / steps_f);
                wall_ms_vec.push(med_ms);
                ns_step_vec.push((med_ms * 1e6) / steps_f);
            }

            let m_steps = mean_f64(&steps_vec);
            let m_ops30 = mean_f64(&ops30_vec);
            let m_ops_step = mean_f64(&ops_step_vec);
            let m_wall = mean_f64(&wall_ms_vec);
            let m_ns_step = mean_f64(&ns_step_vec);

            p3_steps_mat[cidx][bidx] = m_steps;
            p3_ops30_mat[cidx][bidx] = m_ops30;
            p3_ops30_per_step_mat[cidx][bidx] = m_ops_step;
            p3_wall_ms_mat[cidx][bidx] = m_wall;
            p3_ns_per_step_mat[cidx][bidx] = m_ns_step;

            p3_rows_json.push(format!(
                "{{\"curve_idx\":{},\"bits\":{},\"n\":{},\"B\":{},\"mean_group_steps\":{:.2},\"mean_ops30\":{:.2},\"ops30_per_step\":{:.4},\"mean_wall_ms\":{:.4},\"ns_per_step\":{:.2}}}",
                cidx, curve.bits, curve.n, batch_b, m_steps, m_ops30, m_ops_step, m_wall, m_ns_step
            ));
        }
    }

    let p3_log2_n: Vec<f64> = p3_curves.iter().map(|c| (c.n as f64).log2()).collect();
    let mut p3_summary_by_b_json = Vec::new();
    for (bidx, &batch_b) in cfg.p3_batch_sizes.iter().enumerate() {
        let mut log2_steps = Vec::new();
        let mut log2_ops30 = Vec::new();
        let mut log2_wall = Vec::new();
        let mut ops_step_speedups = Vec::new();
        let mut wall_step_speedups = Vec::new();
        let mut ops_step_vals = Vec::new();
        let mut ns_step_vals = Vec::new();

        for cidx in 0..n_p3 {
            log2_steps.push(p3_steps_mat[cidx][bidx].log2());
            log2_ops30.push(p3_ops30_mat[cidx][bidx].log2());
            log2_wall.push(p3_wall_ms_mat[cidx][bidx].max(1e-6).log2());
            ops_step_speedups.push(p3_ops30_per_step_mat[cidx][0] / p3_ops30_per_step_mat[cidx][bidx]);
            wall_step_speedups.push(p3_ns_per_step_mat[cidx][0] / p3_ns_per_step_mat[cidx][bidx]);
            ops_step_vals.push(p3_ops30_per_step_mat[cidx][bidx]);
            ns_step_vals.push(p3_ns_per_step_mat[cidx][bidx]);
        }

        let ols_steps = ols_log2(&p3_log2_n, &log2_steps);
        let ols_ops30 = ols_log2(&p3_log2_n, &log2_ops30);
        let ols_wall = ols_log2(&p3_log2_n, &log2_wall);

        p3_summary_by_b_json.push(format!(
            "{{\"B\":{},\"mean_ops30_per_step\":{:.4},\"mean_ns_per_step\":{:.2},\"mean_ops30_step_speedup\":{:.4},\"mean_wall_step_speedup\":{:.4},\"ols_group_steps\":{},\"ols_ops30\":{},\"ols_wall_ms\":{}}}",
            batch_b,
            mean_f64(&ops_step_vals),
            mean_f64(&ns_step_vals),
            mean_f64(&ops_step_speedups),
            mean_f64(&wall_step_speedups),
            ols_json(ols_steps),
            ols_json(ols_ops30),
            ols_json(ols_wall)
        ));
    }

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // =========================================================================
    // EMIT COMPLETE JSON RESULTS
    // =========================================================================
    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-ECDSA-LATTICE-RECURRENCE-VS-COLD-20261225\",\n\
  \"total_wall_s\": {:.4},\n\
  \"panel1a_summary\": {{\n\
    \"total_curves\": {},\n\
    \"total_targets\": {},\n\
    \"total_sigs_verified\": {},\n\
    \"known_ab_verified\": {},\n\
    \"unknown_ab_verified\": {},\n\
    \"matched_rho_total\": {},\n\
    \"matched_rho_verified\": {},\n\
    \"bits_16_mean_known_speedup\": {:.2},\n\
    \"bits_32_mean_known_speedup\": {:.2},\n\
    \"bits_32_mean_unknown_speedup\": {:.2},\n\
    \"ols_known_ops30\": {},\n\
    \"ols_unknown_ops30\": {},\n\
    \"ols_rho_ops30\": {}\n\
  }},\n\
  \"panel1a_rows\": [\n    {}\n  ],\n\
  \"panel1b_and_2a_summary\": {{\n\
    \"total_curves\": {},\n\
    \"instances_per_ell\": {},\n\
    \"control_total\": {},\n\
    \"control_recovered\": {},\n\
    \"ell6_recovery_rate\": {:.6},\n\
    \"ell4_recovery_rate\": {:.6},\n\
    \"ell3_recovery_rate\": {:.6},\n\
    \"ell0_total\": {},\n\
    \"ell0_recovered\": {},\n\
    \"ell0_ratio_gt1_count\": {},\n\
    \"ell0_mean_target_over_gh\": {:.6},\n\
    \"ell0_min_target_over_gh\": {:.6}\n\
  }},\n\
  \"panel2a_cliff_rows\": [\n    {}\n  ],\n\
  \"panel2b_summary\": {{\n\
    \"total_curves\": {},\n\
    \"trials_per_curve\": {},\n\
    \"total_solves_expected\": {},\n\
    \"total_solves_verified\": {},\n\
    \"by_L\": [\n      {}\n    ]\n\
  }},\n\
  \"panel2b_rows\": [\n    {}\n  ],\n\
  \"panel3_summary\": {{\n\
    \"total_curves\": {},\n\
    \"total_solves\": {},\n\
    \"verified_solves\": {},\n\
    \"montgomery_total_batches\": {},\n\
    \"montgomery_exact_batches\": {},\n\
    \"montgomery_total_elements\": {},\n\
    \"montgomery_exact_elements\": {},\n\
    \"montgomery_opcount_exact\": {},\n\
    \"by_B\": [\n      {}\n    ]\n  }},\n\
  \"panel3_rows\": [\n    {}\n  ]\n\
}}\n",
        total_wall_s,
        p1a_curves.len(),
        p1a_total_targets,
        p1a_sigs_verified,
        p1a_known_verified,
        p1a_unknown_verified,
        p1a_rho_total,
        p1a_rho_verified,
        mean_f64(&p1a_speedup_16b_known),
        mean_f64(&p1a_speedup_32b_known),
        mean_f64(&p1a_speedup_32b_unknown),
        ols_json(p1a_known_ols),
        ols_json(p1a_unknown_ols),
        ols_json(p1a_rho_ols),
        p1a_rows_json.join(",\n    "),
        hnp_curves.len(),
        hnp_fixtures.len(),
        p1b_control_total,
        p1b_control_recovered,
        p1b_ell6_rate,
        p1b_ell4_rate,
        p1b_ell3_rate,
        p2a_ell0_total,
        p2a_ell0_recovered,
        p2a_ell0_ratio_gt1,
        p2a_ell0_mean_ratio,
        p2a_ell0_min_ratio,
        cliff_rows_json.join(",\n    "),
        p2b_curves.len(),
        cfg.p2b_trials_per_curve,
        p2b_total_expected_solves,
        p2b_total_verified_solves,
        p2b_summary_by_l_json.join(",\n      "),
        p2b_curve_l_rows_json.join(",\n    "),
        p3_curves.len(),
        p3_total_solves,
        p3_verified_solves,
        mont_total_batches,
        mont_exact_batches,
        mont_total_elements,
        mont_exact_elements,
        mont_opcount_exact,
        p3_summary_by_b_json.join(",\n      "),
        p3_rows_json.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");
    eprintln!(
        "Wave 67D complete in {:.3}s: P1A known {}/{} unknown {}/{} rho {}/{}; P1B/2A ell6={:.1}% ell4={:.1}% ell3={:.1}% ell0={}/{}; P2B verified {}/{}; P3 verified {}/{} Mont exact {}/{}",
        total_wall_s,
        p1a_known_verified,
        p1a_total_targets,
        p1a_unknown_verified,
        p1a_total_targets,
        p1a_rho_verified,
        p1a_rho_total,
        p1b_ell6_rate * 100.0,
        p1b_ell4_rate * 100.0,
        p1b_ell3_rate * 100.0,
        p2a_ell0_recovered,
        p2a_ell0_total,
        p2b_total_verified_solves,
        p2b_total_expected_solves,
        p3_verified_solves,
        p3_total_solves,
        mont_exact_batches,
        mont_total_batches
    );
}
