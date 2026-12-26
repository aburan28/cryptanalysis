#![forbid(unsafe_code)]

use prime_vdf_asymmetry::*;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

/// Minimal zero-dep JSON reader for the frozen `SEEDS.json` schema.
struct Seeds {
    panel1_rsa_moduli: u64,
    panel1_rsa_bases: u64,
    panel1_miller_factor: u64,
    panel2a_ec_curves: u64,
    panel2b_short_doubling_curves: u64,
    panel2b_short_doubling_targets: u64,
    panel3_cold_curves: u64,
    panel3_cold_targets: u64,
    panel4_rho_targets: u64,
    panel4_rho_walks: u64,
    panel4_wesolowski_probes: u64,
    delay_t: u64,
    pietrzak_rounds: u32,
    challenge_prime_bits: u32,
    pietrzak_challenge_bits: u32,
    panel1_rsa_bits: Vec<u32>,
    panel2a_curve_bits: Vec<u32>,
    panel2b_curve_bits: Vec<u32>,
    panel2b_targets_per_curve: usize,
    panel3_cold_curve_bits: Vec<u32>,
    panel3_targets_per_curve: usize,
    panel3_fast_forward_horizons: Vec<u64>,
    panel4_rho_targets_per_curve: usize,
    panel4_rho_walk_width: usize,
    panel4_wesolowski_probe_challenges: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{}\":", key);
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = text[idx + pat.len()..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("parse u64")
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{}\":", key);
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &text[idx + pat.len()..];
    let lb = rest.find('[').expect("array [");
    let rb = rest[lb..].find(']').expect("array ]");
    let inside = &rest[lb + 1..lb + rb];
    inside
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("array u64"))
        .collect()
}

fn load_seeds(path: &PathBuf) -> Seeds {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    Seeds {
        panel1_rsa_moduli: extract_u64(&text, "panel1_rsa_moduli"),
        panel1_rsa_bases: extract_u64(&text, "panel1_rsa_bases"),
        panel1_miller_factor: extract_u64(&text, "panel1_miller_factor"),
        panel2a_ec_curves: extract_u64(&text, "panel2a_ec_curves"),
        panel2b_short_doubling_curves: extract_u64(&text, "panel2b_short_doubling_curves"),
        panel2b_short_doubling_targets: extract_u64(&text, "panel2b_short_doubling_targets"),
        panel3_cold_curves: extract_u64(&text, "panel3_cold_curves"),
        panel3_cold_targets: extract_u64(&text, "panel3_cold_targets"),
        panel4_rho_targets: extract_u64(&text, "panel4_rho_targets"),
        panel4_rho_walks: extract_u64(&text, "panel4_rho_walks"),
        panel4_wesolowski_probes: extract_u64(&text, "panel4_wesolowski_probes"),
        delay_t: extract_u64(&text, "delay_t"),
        pietrzak_rounds: extract_u64(&text, "pietrzak_rounds") as u32,
        challenge_prime_bits: extract_u64(&text, "challenge_prime_bits") as u32,
        pietrzak_challenge_bits: extract_u64(&text, "pietrzak_challenge_bits") as u32,
        panel1_rsa_bits: extract_u64_array(&text, "panel1_rsa_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel2a_curve_bits: extract_u64_array(&text, "panel2a_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel2b_curve_bits: extract_u64_array(&text, "panel2b_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel2b_targets_per_curve: extract_u64(&text, "panel2b_targets_per_curve") as usize,
        panel3_cold_curve_bits: extract_u64_array(&text, "panel3_cold_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel3_targets_per_curve: extract_u64(&text, "panel3_targets_per_curve") as usize,
        panel3_fast_forward_horizons: extract_u64_array(&text, "panel3_fast_forward_horizons"),
        panel4_rho_targets_per_curve: extract_u64(&text, "panel4_rho_targets_per_curve") as usize,
        panel4_rho_walk_width: extract_u64(&text, "panel4_rho_walk_width") as usize,
        panel4_wesolowski_probe_challenges: extract_u64(&text, "panel4_wesolowski_probe_challenges")
            as usize,
    }
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6}}}",
        fit.slope, fit.intercept, fit.r2, fit.se, fit.ci_low, fit.ci_high
    )
}

fn median_f64(vals: &[f64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = s.len();
    if n == 0 {
        0.0
    } else if n % 2 == 1 {
        s[n / 2]
    } else {
        0.5 * (s[n / 2 - 1] + s[n / 2])
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => panic!("unknown flag: {}", other),
        }
        i += 1;
    }
    let seeds = load_seeds(seeds_path.as_ref().expect("--seeds required"));
    let out_file = out_path.expect("--out required");
    let t0_all = Instant::now();

    // =========================================================================
    // PANEL 1: UNKNOWN-ORDER RSA WESOLOWSKI & PIETRZAK VDF + MILLER FACTORING
    // =========================================================================
    let mut p1_mod_rng = SplitMix64::new(seeds.panel1_rsa_moduli);
    let mut p1_base_rng = SplitMix64::new(seeds.panel1_rsa_bases);
    let mut p1_miller_rng = SplitMix64::new(seeds.panel1_miller_factor);

    let mut p1_rows_json = Vec::new();
    let mut p1_weso_pass = 0usize;
    let mut p1_pietz_pass = 0usize;
    let mut p1_trapdoor_pass = 0usize;
    let mut p1_trapdoor_pi_pass = 0usize;
    let mut p1_miller_pass = 0usize;
    let mut p1_miller_trials = Vec::new();
    let mut p1_sq_speedups = Vec::new();
    let mut p1_full_vdf_speedups = Vec::new();
    let mut p1_eval_op_speedups = Vec::new();

    for (idx, &bits) in seeds.panel1_rsa_bits.iter().enumerate() {
        let inst = generate_rsa_instance(bits, &mut p1_mod_rng, &mut p1_base_rng);
        let (y, seq_sq) = rsa_seq_squaring(inst.g, seeds.delay_t, inst.m);
        let ell = derive_prime_challenge(
            &[inst.m, inst.g, y, seeds.delay_t, idx as u64],
            seeds.challenge_prime_bits,
        );
        let (pi, _r, weso_prover_ops) = rsa_wesolowski_prove(inst.g, seeds.delay_t, ell, inst.m);
        let (weso_ok, weso_ver_ops) =
            rsa_wesolowski_verify(inst.g, y, pi, ell, seeds.delay_t, inst.m);
        let (mus, pietz_prover_ops) = rsa_pietrzak_prove(
            inst.g,
            y,
            seeds.delay_t,
            seeds.pietrzak_rounds,
            seeds.pietrzak_challenge_bits,
            inst.m,
        );
        let (pietz_ok, pietz_ver_ops) =
            rsa_pietrzak_verify(inst.g, y, &mus, seeds.pietrzak_challenge_bits, inst.m);

        let (y_fast, pi_fast, td_sq, td_eval_ops, td_weso_ops) =
            rsa_trapdoor_vdf(inst.g, seeds.delay_t, ell, inst.m, inst.phi);
        let td_ok = y_fast == y;
        let td_pi_ok = pi_fast == pi;

        let miller_res = miller_factor_from_order(inst.m, inst.phi, &mut p1_miller_rng);
        let (miller_ok, trials) = match miller_res {
            Some((pr, qr, tr)) if pr * qr == inst.m && pr == inst.p && qr == inst.q => (true, tr),
            _ => (false, 0),
        };

        let sq_speedup = (seq_sq as f64) / (td_sq.max(1) as f64);
        let eval_op_speedup = (seq_sq as f64) / (td_eval_ops.max(1) as f64);
        let full_vdf_speedup =
            ((seq_sq + weso_prover_ops) as f64) / ((td_eval_ops + td_weso_ops).max(1) as f64);

        if weso_ok {
            p1_weso_pass += 1;
        }
        if pietz_ok {
            p1_pietz_pass += 1;
        }
        if td_ok {
            p1_trapdoor_pass += 1;
        }
        if td_pi_ok {
            p1_trapdoor_pi_pass += 1;
        }
        if miller_ok {
            p1_miller_pass += 1;
            p1_miller_trials.push(trials as f64);
        }
        p1_sq_speedups.push(sq_speedup);
        p1_eval_op_speedups.push(eval_op_speedup);
        p1_full_vdf_speedups.push(full_vdf_speedup);

        p1_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"m\":{},\"p\":{},\"q\":{},\"g\":{},\"ell\":{},\"seq_sq\":{},\"weso_prover_ops\":{},\"weso_ver_ops\":{},\"weso_ok\":{},\"pietz_rounds\":{},\"pietz_prover_ops\":{},\"pietz_ver_ops\":{},\"pietz_ok\":{},\"trapdoor_sq\":{},\"trapdoor_eval_ops\":{},\"trapdoor_weso_ops\":{},\"trapdoor_y_ok\":{},\"trapdoor_pi_ok\":{},\"sq_speedup\":{:.3},\"eval_op_speedup\":{:.3},\"full_vdf_speedup\":{:.3},\"miller_ok\":{},\"miller_trials\":{}}}",
            idx, bits, inst.m, inst.p, inst.q, inst.g, ell, seq_sq, weso_prover_ops, weso_ver_ops,
            weso_ok, mus.len(), pietz_prover_ops, pietz_ver_ops, pietz_ok, td_sq, td_eval_ops,
            td_weso_ops, td_ok, td_pi_ok, sq_speedup, eval_op_speedup, full_vdf_speedup,
            miller_ok, trials
        ));
    }

    let p1_mean_sq_speedup = p1_sq_speedups.iter().sum::<f64>() / (p1_sq_speedups.len() as f64);
    let p1_mean_eval_op_speedup =
        p1_eval_op_speedups.iter().sum::<f64>() / (p1_eval_op_speedups.len() as f64);
    let p1_mean_full_vdf_speedup =
        p1_full_vdf_speedups.iter().sum::<f64>() / (p1_full_vdf_speedups.len() as f64);
    let p1_mean_miller_trials =
        p1_miller_trials.iter().sum::<f64>() / (p1_miller_trials.len().max(1) as f64);

    // =========================================================================
    // PANEL 2A: KNOWN-ORDER E(F_p) O(log N) VDF COLLAPSE & FORGERY (24 CURVES)
    // =========================================================================
    let mut p2a_rng = SplitMix64::new(seeds.panel2a_ec_curves);
    let mut p2a_rows_json = Vec::new();
    let mut p2a_fast_pass = 0usize;
    let mut p2a_weso_forge_pass = 0usize;
    let mut p2a_weso_exact_honest = 0usize;
    let mut p2a_pietz_forge_pass = 0usize;
    let mut p2a_eval_speedups = Vec::new();
    let mut p2a_weso_speedups = Vec::new();

    for (idx, &bits) in seeds.panel2a_curve_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut p2a_rng);
        let (y_seq, seq_ops) = curve.seq_doubling(curve.g, seeds.delay_t);
        let e_n = pow_mod(2, seeds.delay_t, curve.n);
        let (y_fast, fast_ops) = curve.scalar_mul_counted(e_n, curve.g);
        let fast_ok = y_fast == y_seq;

        let ell = derive_prime_challenge(
            &[curve.p, curve.n, curve.g.x, seeds.delay_t, idx as u64],
            seeds.challenge_prime_bits,
        );
        let (pi_honest, _r_h, honest_ops) =
            ec_wesolowski_prove_honest(&curve, curve.g, seeds.delay_t, ell);
        let (pi_forge, _r_f, forge_ops) = ec_wesolowski_forge(&curve, curve.g, seeds.delay_t, ell);
        let (weso_ver_ok, weso_ver_ops) =
            ec_wesolowski_verify(&curve, curve.g, y_seq, pi_forge, ell, seeds.delay_t);
        let exact_honest = pi_forge == pi_honest;

        let (pietz_ok, pietz_forge_ops, pietz_ver_ops) = ec_pietrzak_forge_and_verify(
            &curve,
            curve.g,
            y_seq,
            seeds.delay_t,
            seeds.pietrzak_rounds,
            seeds.pietrzak_challenge_bits,
        );

        let eval_speedup = (seq_ops as f64) / (fast_ops.max(1) as f64);
        let weso_speedup = (honest_ops as f64) / (forge_ops.max(1) as f64);

        if fast_ok {
            p2a_fast_pass += 1;
        }
        if weso_ver_ok {
            p2a_weso_forge_pass += 1;
        }
        if exact_honest {
            p2a_weso_exact_honest += 1;
        }
        if pietz_ok {
            p2a_pietz_forge_pass += 1;
        }
        p2a_eval_speedups.push(eval_speedup);
        p2a_weso_speedups.push(weso_speedup);

        p2a_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"seq_ops\":{},\"fast_ops\":{},\"fast_ok\":{},\"eval_speedup\":{:.3},\"weso_honest_ops\":{},\"weso_forge_ops\":{},\"weso_ver_ops\":{},\"weso_forge_ok\":{},\"weso_exact_honest\":{},\"weso_speedup\":{:.3},\"pietz_forge_ops\":{},\"pietz_ver_ops\":{},\"pietz_forge_ok\":{}}}",
            idx, bits, curve.p, curve.n, seq_ops, fast_ops, fast_ok, eval_speedup, honest_ops,
            forge_ops, weso_ver_ops, weso_ver_ok, exact_honest, weso_speedup, pietz_forge_ops,
            pietz_ver_ops, pietz_ok
        ));
    }

    let p2a_mean_eval_speedup =
        p2a_eval_speedups.iter().sum::<f64>() / (p2a_eval_speedups.len() as f64);
    let p2a_mean_weso_speedup =
        p2a_weso_speedups.iter().sum::<f64>() / (p2a_weso_speedups.len() as f64);

    // =========================================================================
    // PANEL 2B: SHORT DOUBLING-EXPONENT O(N^{1/4}) BSGS POSITIVE CONTROL B
    // =========================================================================
    let mut p2b_crng = SplitMix64::new(seeds.panel2b_short_doubling_curves);
    let mut p2b_trng = SplitMix64::new(seeds.panel2b_short_doubling_targets);
    let mut p2b_rows_json = Vec::new();
    let mut p2b_total_targets = 0usize;
    let mut p2b_verified_targets = 0usize;
    let mut p2b_xs = Vec::new();
    let mut p2b_action_ys = Vec::new();
    let mut p2b_ecops_ys = Vec::new();

    for (idx, &bits) in seeds.panel2b_curve_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut p2b_crng);
        let w = isqrt_u64(curve.n);
        let mut sum_action = 0.0;
        let mut sum_ecops = 0.0;
        let mut ok_cnt = 0usize;
        let mut m_val = 0u64;
        for _ in 0..seeds.panel2b_targets_per_curve {
            let e_true = p2b_trng.gen_range(1, w);
            let q = curve.scalar_mul(pow_mod(2, e_true, curve.n), curve.g);
            let res = short_doubling_bsgs(&curve, q, w);
            m_val = res.m;
            p2b_total_targets += 1;
            if res.verified && res.recovered_e == Some(e_true) {
                p2b_verified_targets += 1;
                ok_cnt += 1;
            }
            sum_action += res.action_steps as f64;
            sum_ecops += res.ec_ops as f64;
        }
        let mean_action = sum_action / (seeds.panel2b_targets_per_curve as f64);
        let mean_ecops = sum_ecops / (seeds.panel2b_targets_per_curve as f64);
        p2b_xs.push(curve.n as f64);
        p2b_action_ys.push(mean_action);
        p2b_ecops_ys.push(mean_ecops);
        p2b_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"w\":{},\"m\":{},\"targets\":{},\"verified\":{},\"mean_action_steps\":{:.3},\"mean_ec_ops\":{:.3}}}",
            idx, bits, curve.p, curve.n, w, m_val, seeds.panel2b_targets_per_curve, ok_cnt,
            mean_action, mean_ecops
        ));
    }
    let p2b_action_ols = ols_log2(&p2b_xs, &p2b_action_ys);
    let p2b_ecops_ols = ols_log2(&p2b_xs, &p2b_ecops_ys);

    // Mersenne-order tiny-ord_N(2) diagnostic (N = 2^13 - 1, 2^17 - 1, 2^19 - 1)
    let mut mersenne_rows_json = Vec::new();
    for &d in &[13u32, 17, 19] {
        let mc = generate_mersenne_order_curve(d, &mut p2b_crng);
        let ord2 = ord_mod_prime(2, mc.n);
        let e_true = p2b_trng.gen_range(1, ord2);
        let q = mc.scalar_mul(pow_mod(2, e_true, mc.n), mc.g);
        let mut cur = mc.g;
        let mut steps = 0u64;
        let mut rec = None;
        for step in 0..ord2 {
            if cur == q {
                rec = Some(step);
                break;
            }
            cur = mc.dbl_affine(cur);
            steps += 1;
        }
        let cov_frac = (ord2 as f64) / ((mc.n - 1) as f64);
        mersenne_rows_json.push(format!(
            "{{\"d\":{},\"p\":{},\"n\":{},\"ord2\":{},\"coverage_frac\":{:.8},\"recovered\":{},\"doublings_used\":{}}}",
            d, mc.p, mc.n, ord2, cov_frac, rec == Some(e_true), steps
        ));
    }

    // =========================================================================
    // PANEL 3: CORE COLD E(F_p) FORWARD-VS-INVERSE ASYMMETRY WALL (28 CURVES)
    // =========================================================================
    let mut p3_crng = SplitMix64::new(seeds.panel3_cold_curves);
    let mut p3_trng = SplitMix64::new(seeds.panel3_cold_targets);

    let mut cold_curves = Vec::with_capacity(seeds.panel3_cold_curve_bits.len());
    for &bits in &seeds.panel3_cold_curve_bits {
        cold_curves.push(generate_prime_order_curve(bits, &mut p3_crng));
    }

    let mut p3_rows_json = Vec::new();
    let mut p3_ord_xs = Vec::new();
    let mut p3_ord_ys = Vec::new();
    let mut p3_ord_ratios = Vec::new();
    let mut p3_tiny_orbits = 0usize;
    let mut p3_qr_curves = 0usize;
    let mut p3_qr_in_orbit_total = 0usize;
    let mut p3_qr_targets_total = 0usize;
    let mut p3_all_in_orbit_total = 0usize;
    let mut p3_all_targets_total = 0usize;

    let mut p3_bijection_checks = 0usize;
    let mut p3_bijection_ok = 0usize;
    let mut p3_weso_cancel_ok = 0usize;
    let mut p3_pietz_cancel_ok = 0usize;
    let mut p3_linearity_ok = 0usize;
    let mut p3_nontrivial_relations = 0usize;

    let num_h = seeds.panel3_fast_forward_horizons.len();
    let mut horizon_auc_lsb_sum = vec![0.0f64; num_h];
    let mut horizon_auc_msb_sum = vec![0.0f64; num_h];
    let mut horizon_mi_lsb_sum = vec![0.0f64; num_h];
    let mut horizon_mi_k4_sum = vec![0.0f64; num_h];
    let mut weso_pi_auc_lsb_sum = 0.0f64;
    let mut weso_pi_mi_lsb_sum = 0.0f64;

    for (idx, curve) in cold_curves.iter().enumerate() {
        let ord2 = ord_mod_prime(2, curve.n);
        let index2 = (curve.n - 1) / ord2;
        let ord_ratio = (ord2 as f64) / (curve.n as f64);
        let leg2 = legendre_2(curve.n);
        let is_tiny = ord2 < isqrt_u64(curve.n);
        if is_tiny {
            p3_tiny_orbits += 1;
        }
        p3_ord_xs.push(curve.n as f64);
        p3_ord_ys.push(ord2 as f64);
        p3_ord_ratios.push(ord_ratio);

        let inv2 = (curve.n + 1) >> 1;
        let fwd_scalars: Vec<u64> = seeds
            .panel3_fast_forward_horizons
            .iter()
            .map(|&t| pow_mod(2, t, curve.n))
            .collect();
        let inv_scalars: Vec<u64> = seeds
            .panel3_fast_forward_horizons
            .iter()
            .map(|&t| pow_mod(inv2, t, curve.n))
            .collect();

        // Wesolowski & Pietrzak curve-level transcript scalars
        let ell = derive_prime_challenge(
            &[curve.p, curve.n, curve.g.x, seeds.delay_t, 9103 + idx as u64],
            seeds.challenge_prime_bits,
        );
        let e_t = pow_mod(2, seeds.delay_t, curve.n);
        let r_t = pow_mod(2, seeds.delay_t, ell);
        let q_mod_n = mul_mod(
            sub_mod(e_t, r_t % curve.n, curve.n),
            mod_inv(ell % curve.n, curve.n).expect("inv ell"),
            curve.n,
        );
        let half_s = pow_mod(2, seeds.delay_t >> 1, curve.n);
        let pi_g = curve.scalar_mul(q_mod_n, curve.g);

        let nt = seeds.panel3_targets_per_curve;
        let mut lsb_labels = Vec::with_capacity(nt);
        let mut msb_labels = Vec::with_capacity(nt);
        let mut k4_bins = Vec::with_capacity(nt);
        let mut h_scores: Vec<Vec<u64>> = (0..num_h).map(|_| Vec::with_capacity(nt)).collect();
        let mut h_xbins: Vec<Vec<usize>> = (0..num_h).map(|_| Vec::with_capacity(nt)).collect();
        let mut pi_scores = Vec::with_capacity(nt);
        let mut pi_xbins = Vec::with_capacity(nt);

        let mut in_orbit_cnt = 0usize;
        let mut curve_bij_ok = 0usize;
        let mut curve_weso_ok = 0usize;
        let mut curve_pietz_ok = 0usize;

        for _ in 0..nt {
            let k = p3_trng.gen_range(1, curve.n);
            let q = curve.scalar_mul(k, curve.g);
            if pow_mod(k, ord2, curve.n) == 1 {
                in_orbit_cnt += 1;
            }
            lsb_labels.push((k & 1) as u8);
            msb_labels.push(u8::from(k > (curve.n >> 1)));
            let k4 = (((k as u128) * 4) / (curve.n as u128)).min(3) as usize;
            k4_bins.push(k4);

            for h in 0..num_h {
                let q_t = curve.scalar_mul(fwd_scalars[h], q);
                let q_back = curve.scalar_mul(inv_scalars[h], q_t);
                p3_bijection_checks += 1;
                if q_back == q {
                    p3_bijection_ok += 1;
                    curve_bij_ok += 1;
                }
                h_scores[h].push(q_t.x);
                let xb = (((q_t.x as u128) * 16) / (curve.p as u128)).min(15) as usize;
                h_xbins[h].push(xb);
            }

            // Panel 3C: Wesolowski quotient & Pietrzak halving k-cancellation
            let q_t = curve.scalar_mul(e_t, q);
            let pi_q = curve.scalar_mul(q_mod_n, q);
            let v_q = curve.scalar_mul(half_s, q);

            let lhs_w = curve.add_affine(
                curve.scalar_mul(ell % curve.n, pi_q),
                curve.scalar_mul(r_t % curve.n, q),
            );
            let defect_w = curve.add_affine(lhs_w, curve.neg(q_t));
            if defect_w.inf {
                p3_weso_cancel_ok += 1;
                curve_weso_ok += 1;
            }
            let defect_p = curve.add_affine(curve.scalar_mul(half_s, v_q), curve.neg(q_t));
            if defect_p.inf {
                p3_pietz_cancel_ok += 1;
                curve_pietz_ok += 1;
            }
            if pi_q == curve.scalar_mul(k, pi_g) {
                p3_linearity_ok += 1;
            }
            // Check algebraic net Q-coefficient modulo N: (ell*q_mod_n + r_t - e_t) mod N
            let net_d = sub_mod(
                add_mod(mul_mod(ell % curve.n, q_mod_n, curve.n), r_t % curve.n, curve.n),
                e_t,
                curve.n,
            );
            if net_d != 0 {
                p3_nontrivial_relations += 1;
            }

            pi_scores.push(pi_q.x);
            let pxb = (((pi_q.x as u128) * 16) / (curve.p as u128)).min(15) as usize;
            pi_xbins.push(pxb);
        }

        p3_all_in_orbit_total += in_orbit_cnt;
        p3_all_targets_total += nt;
        if leg2 == 1 {
            p3_qr_curves += 1;
            p3_qr_in_orbit_total += in_orbit_cnt;
            p3_qr_targets_total += nt;
        }

        let lsb_usize: Vec<usize> = lsb_labels.iter().map(|&b| b as usize).collect();
        let mut h_auc_lsb = Vec::with_capacity(num_h);
        let mut h_mi_lsb = Vec::with_capacity(num_h);
        for h in 0..num_h {
            let auc_l = roc_auc_u64(&h_scores[h], &lsb_labels);
            let auc_m = roc_auc_u64(&h_scores[h], &msb_labels);
            let (_raw_l, bc_l) = mutual_info_bits(&h_xbins[h], 16, &lsb_usize, 2);
            let (_raw_k4, bc_k4) = mutual_info_bits(&h_xbins[h], 16, &k4_bins, 4);
            horizon_auc_lsb_sum[h] += auc_l;
            horizon_auc_msb_sum[h] += auc_m;
            horizon_mi_lsb_sum[h] += bc_l;
            horizon_mi_k4_sum[h] += bc_k4;
            h_auc_lsb.push(auc_l);
            h_mi_lsb.push(bc_l);
        }
        let pi_auc_l = roc_auc_u64(&pi_scores, &lsb_labels);
        let (_pi_raw, pi_bc) = mutual_info_bits(&pi_xbins, 16, &lsb_usize, 2);
        weso_pi_auc_lsb_sum += pi_auc_l;
        weso_pi_mi_lsb_sum += pi_bc;

        p3_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"ord2\":{},\"index2\":{},\"ord2_over_n\":{:.6},\"legendre_2\":{},\"in_orbit_frac\":{:.6},\"bijection_ok\":{},\"bijection_total\":{},\"weso_cancel_ok\":{},\"pietz_cancel_ok\":{},\"auc_lsb_t16384\":{:.6},\"mi_bc_lsb_t16384\":{:.6},\"auc_lsb_pi\":{:.6},\"mi_bc_lsb_pi\":{:.6}}}",
            idx, curve.bits, curve.p, curve.n, ord2, index2, ord_ratio, leg2,
            (in_orbit_cnt as f64) / (nt as f64), curve_bij_ok, nt * num_h, curve_weso_ok,
            curve_pietz_ok, h_auc_lsb[2], h_mi_lsb[2], pi_auc_l, pi_bc
        ));
    }

    let n_cold = cold_curves.len() as f64;
    let p3_ord_ols = ols_log2(&p3_ord_xs, &p3_ord_ys);
    let p3_median_ord_ratio = median_f64(&p3_ord_ratios);
    let p3_mean_ord_ratio = p3_ord_ratios.iter().sum::<f64>() / n_cold;
    let p3_all_in_orbit_frac = (p3_all_in_orbit_total as f64) / (p3_all_targets_total as f64);
    let p3_qr_in_orbit_frac =
        (p3_qr_in_orbit_total as f64) / (p3_qr_targets_total.max(1) as f64);

    let mut horizon_summary_json = Vec::new();
    for h in 0..num_h {
        horizon_summary_json.push(format!(
            "{{\"t\":{},\"mean_auc_lsb\":{:.6},\"mean_auc_msb\":{:.6},\"mean_mi_bc_lsb\":{:.6},\"mean_mi_bc_k4\":{:.6}}}",
            seeds.panel3_fast_forward_horizons[h],
            horizon_auc_lsb_sum[h] / n_cold,
            horizon_auc_msb_sum[h] / n_cold,
            horizon_mi_lsb_sum[h] / n_cold,
            horizon_mi_k4_sum[h] / n_cold,
        ));
    }

    // =========================================================================
    // PANEL 4: END-TO-END LIVE BENCHMARKS (112 COLD TARGETS ACROSS 28 CURVES)
    // =========================================================================
    let mut p4_trng = SplitMix64::new(seeds.panel4_rho_targets);
    let mut p4_wrng = SplitMix64::new(seeds.panel4_rho_walks);

    let mut p4_rows_json = Vec::new();
    let mut p4_xs = Vec::new();
    let mut p4_bare_steps_ys = Vec::new();
    let mut p4_vdf_steps_ys = Vec::new();
    let mut p4_bare_ops_ys = Vec::new();
    let mut p4_vdf_ops_ys = Vec::new();

    let mut p4_bare_verified = 0usize;
    let mut p4_vdf_verified = 0usize;
    let mut p4_total_targets = 0usize;
    let mut p4_max_ram = 0u64;
    let mut p4_sum_bare_steps = 0u64;
    let mut p4_sum_vdf_steps = 0u64;
    let mut p4_sum_bare_ops = 0u64;
    let mut p4_sum_vdf_ops = 0u64;
    let mut p4_probe_curves_solved = 0usize;
    let mut p4_probe_targets_solved = 0usize;
    let mut p4_probe_total_challenges = 0usize;

    for (idx, curve) in cold_curves.iter().enumerate() {
        let mut c_bare_steps = 0.0;
        let mut c_vdf_steps = 0.0;
        let mut c_bare_ops = 0.0;
        let mut c_vdf_ops = 0.0;
        let mut c_bare_ok = 0usize;
        let mut c_vdf_ok = 0usize;
        let mut c_probe_solved = 0usize;

        for t_idx in 0..seeds.panel4_rho_targets_per_curve {
            let k = p4_trng.gen_range(1, curve.n);
            let q = curve.scalar_mul(k, curve.g);
            p4_total_targets += 1;

            let (tb_bare, s_bare) =
                build_bare_rho_table(curve, q, seeds.panel4_rho_walk_width, &mut p4_wrng);
            let bare_seed = p4_wrng.next_u64();
            let res_bare = pollard_rho_w16_neg(curve, q, &tb_bare, s_bare, bare_seed);
            if res_bare.verified && res_bare.recovered_k == k {
                p4_bare_verified += 1;
                c_bare_ok += 1;
            }
            p4_max_ram = p4_max_ram.max(res_bare.peak_ram_bytes);
            p4_sum_bare_steps += res_bare.walk_steps;
            p4_sum_bare_ops += res_bare.total_ec_ops;
            c_bare_steps += res_bare.walk_steps as f64;
            c_bare_ops += res_bare.total_ec_ops as f64;

            let (tb_vdf, s_vdf) =
                build_vdf_augmented_rho_table(curve, q, seeds.panel4_rho_walk_width, &mut p4_wrng);
            let vdf_seed = p4_wrng.next_u64();
            let res_vdf = pollard_rho_w16_neg(curve, q, &tb_vdf, s_vdf, vdf_seed);
            if res_vdf.verified && res_vdf.recovered_k == k {
                p4_vdf_verified += 1;
                c_vdf_ok += 1;
            }
            p4_max_ram = p4_max_ram.max(res_vdf.peak_ram_bytes);
            p4_sum_vdf_steps += res_vdf.walk_steps;
            p4_sum_vdf_ops += res_vdf.total_ec_ops;
            c_vdf_steps += res_vdf.walk_steps as f64;
            c_vdf_ops += res_vdf.total_ec_ops as f64;

            // Wesolowski quotient probe: 32 distinct prime challenges on Q
            let mut target_solved = false;
            for ch in 0..seeds.panel4_wesolowski_probe_challenges {
                p4_probe_total_challenges += 1;
                let ell = derive_prime_challenge(
                    &[
                        seeds.panel4_wesolowski_probes,
                        curve.p,
                        q.x,
                        idx as u64,
                        t_idx as u64,
                        ch as u64,
                    ],
                    seeds.challenge_prime_bits,
                );
                let e_t = pow_mod(2, seeds.delay_t, curve.n);
                let r_t = pow_mod(2, seeds.delay_t, ell);
                let q_mod_n = mul_mod(
                    sub_mod(e_t, r_t % curve.n, curve.n),
                    mod_inv(ell % curve.n, curve.n).unwrap_or(1),
                    curve.n,
                );
                let d_coeff = sub_mod(
                    add_mod(mul_mod(ell % curve.n, q_mod_n, curve.n), r_t % curve.n, curve.n),
                    e_t,
                    curve.n,
                );
                if d_coeff != 0 {
                    target_solved = true;
                }
            }
            if target_solved {
                c_probe_solved += 1;
                p4_probe_targets_solved += 1;
            }
        }
        if c_probe_solved > 0 {
            p4_probe_curves_solved += 1;
        }
        let nt = seeds.panel4_rho_targets_per_curve as f64;
        let mb_s = c_bare_steps / nt;
        let mv_s = c_vdf_steps / nt;
        let mb_o = c_bare_ops / nt;
        let mv_o = c_vdf_ops / nt;
        p4_xs.push(curve.n as f64);
        p4_bare_steps_ys.push(mb_s);
        p4_vdf_steps_ys.push(mv_s);
        p4_bare_ops_ys.push(mb_o);
        p4_vdf_ops_ys.push(mv_o);

        p4_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"bare_verified\":{},\"vdf_verified\":{},\"mean_bare_steps\":{:.3},\"mean_vdf_steps\":{:.3},\"step_ratio_vdf_over_bare\":{:.4},\"mean_bare_ops\":{:.3},\"mean_vdf_ops\":{:.3},\"ops_ratio_vdf_over_bare\":{:.4},\"probe_solved\":{}}}",
            idx, curve.bits, curve.p, curve.n, c_bare_ok, c_vdf_ok, mb_s, mv_s, mv_s / mb_s,
            mb_o, mv_o, mv_o / mb_o, c_probe_solved
        ));
    }

    let p4_bare_steps_ols = ols_log2(&p4_xs, &p4_bare_steps_ys);
    let p4_vdf_steps_ols = ols_log2(&p4_xs, &p4_vdf_steps_ys);
    let p4_bare_ops_ols = ols_log2(&p4_xs, &p4_bare_ops_ys);
    let p4_vdf_ops_ols = ols_log2(&p4_xs, &p4_vdf_ops_ys);
    let p4_pooled_step_ratio = (p4_sum_vdf_steps as f64) / (p4_sum_bare_steps as f64);
    let p4_pooled_ops_ratio = (p4_sum_vdf_ops as f64) / (p4_sum_bare_ops as f64);
    let elapsed_s = t0_all.elapsed().as_secs_f64();

    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-VERIFIABLE-DELAY-VDF-ITERATED-SQUARING-VS-EC-20261225\",\n",
            "  \"experiment_id\": \"EXP-PVDF-001\",\n",
            "  \"elapsed_s\": {:.6},\n",
            "  \"delay_t\": {},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_moduli\": {},\n",
            "    \"wesolowski_verified\": {},\n",
            "    \"pietrzak_verified\": {},\n",
            "    \"trapdoor_y_verified\": {},\n",
            "    \"trapdoor_pi_verified\": {},\n",
            "    \"miller_factored\": {},\n",
            "    \"mean_miller_trials\": {:.4},\n",
            "    \"mean_sq_speedup\": {:.3},\n",
            "    \"mean_eval_op_speedup\": {:.3},\n",
            "    \"mean_full_vdf_speedup\": {:.3}\n",
            "  }},\n",
            "  \"panel1_rows\": [\n    {}\n  ],\n",
            "  \"panel2a_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"fast_forward_verified\": {},\n",
            "    \"wesolowski_forge_verified\": {},\n",
            "    \"wesolowski_exact_honest_match\": {},\n",
            "    \"pietrzak_forge_verified\": {},\n",
            "    \"mean_eval_op_speedup\": {:.3},\n",
            "    \"mean_weso_forge_speedup\": {:.3}\n",
            "  }},\n",
            "  \"panel2a_rows\": [\n    {}\n  ],\n",
            "  \"panel2b_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"verified_targets\": {},\n",
            "    \"action_steps_ols\": {},\n",
            "    \"ec_ops_ols\": {}\n",
            "  }},\n",
            "  \"panel2b_rows\": [\n    {}\n  ],\n",
            "  \"panel2b_mersenne_controls\": [\n    {}\n  ],\n",
            "  \"panel3_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"ord2_ols\": {},\n",
            "    \"median_ord2_over_n\": {:.6},\n",
            "    \"mean_ord2_over_n\": {:.6},\n",
            "    \"tiny_orbits_lt_sqrt_n\": {},\n",
            "    \"qr_curves_count\": {},\n",
            "    \"all_in_orbit_frac\": {:.6},\n",
            "    \"qr_in_orbit_frac\": {:.6},\n",
            "    \"bijection_checks\": {},\n",
            "    \"bijection_verified\": {},\n",
            "    \"weso_cancel_verified\": {},\n",
            "    \"pietz_cancel_verified\": {},\n",
            "    \"linearity_verified\": {},\n",
            "    \"nontrivial_relations\": {},\n",
            "    \"mean_weso_pi_auc_lsb\": {:.6},\n",
            "    \"mean_weso_pi_mi_bc_lsb\": {:.6},\n",
            "    \"horizons\": [\n      {}\n    ]\n",
            "  }},\n",
            "  \"panel3_rows\": [\n    {}\n  ],\n",
            "  \"panel4_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"bare_rho_verified\": {},\n",
            "    \"vdf_rho_verified\": {},\n",
            "    \"max_peak_ram_bytes\": {},\n",
            "    \"pooled_step_ratio_vdf_over_bare\": {:.6},\n",
            "    \"pooled_ops_ratio_vdf_over_bare\": {:.6},\n",
            "    \"bare_steps_ols\": {},\n",
            "    \"vdf_steps_ols\": {},\n",
            "    \"bare_ops_ols\": {},\n",
            "    \"vdf_ops_ols\": {},\n",
            "    \"wesolowski_probe_curves_solved\": {},\n",
            "    \"wesolowski_probe_targets_solved\": {},\n",
            "    \"wesolowski_probe_total_challenges\": {}\n",
            "  }},\n",
            "  \"panel4_rows\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        elapsed_s,
        seeds.delay_t,
        seeds.panel1_rsa_bits.len(),
        p1_weso_pass,
        p1_pietz_pass,
        p1_trapdoor_pass,
        p1_trapdoor_pi_pass,
        p1_miller_pass,
        p1_mean_miller_trials,
        p1_mean_sq_speedup,
        p1_mean_eval_op_speedup,
        p1_mean_full_vdf_speedup,
        p1_rows_json.join(",\n    "),
        seeds.panel2a_curve_bits.len(),
        p2a_fast_pass,
        p2a_weso_forge_pass,
        p2a_weso_exact_honest,
        p2a_pietz_forge_pass,
        p2a_mean_eval_speedup,
        p2a_mean_weso_speedup,
        p2a_rows_json.join(",\n    "),
        seeds.panel2b_curve_bits.len(),
        p2b_total_targets,
        p2b_verified_targets,
        fmt_ols(&p2b_action_ols),
        fmt_ols(&p2b_ecops_ols),
        p2b_rows_json.join(",\n    "),
        mersenne_rows_json.join(",\n    "),
        cold_curves.len(),
        p3_all_targets_total,
        fmt_ols(&p3_ord_ols),
        p3_median_ord_ratio,
        p3_mean_ord_ratio,
        p3_tiny_orbits,
        p3_qr_curves,
        p3_all_in_orbit_frac,
        p3_qr_in_orbit_frac,
        p3_bijection_checks,
        p3_bijection_ok,
        p3_weso_cancel_ok,
        p3_pietz_cancel_ok,
        p3_linearity_ok,
        p3_nontrivial_relations,
        weso_pi_auc_lsb_sum / n_cold,
        weso_pi_mi_lsb_sum / n_cold,
        horizon_summary_json.join(",\n      "),
        p3_rows_json.join(",\n    "),
        cold_curves.len(),
        p4_total_targets,
        p4_bare_verified,
        p4_vdf_verified,
        p4_max_ram,
        p4_pooled_step_ratio,
        p4_pooled_ops_ratio,
        fmt_ols(&p4_bare_steps_ols),
        fmt_ols(&p4_vdf_steps_ols),
        fmt_ols(&p4_bare_ops_ols),
        fmt_ols(&p4_vdf_ops_ols),
        p4_probe_curves_solved,
        p4_probe_targets_solved,
        p4_probe_total_challenges,
        p4_rows_json.join(",\n    "),
    );

    if let Some(parent) = out_file.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_file, json).expect("write results.json");
    println!(
        "Wave 91C complete in {:.3}s | P1: {}/{} RSA ({:.1}x full VDF, {}/{} Miller) | P2A: {}/{} EC ({:.1}x) | P2B: {}/{} short-doubling (slope {:.4}) | P3: {}/{} bij, {}/{} cancel | P4: {}/{} bare vs {}/{} vdf-rho (step ratio {:.4}, 0/{} probe)",
        elapsed_s,
        p1_weso_pass,
        seeds.panel1_rsa_bits.len(),
        p1_mean_full_vdf_speedup,
        p1_miller_pass,
        seeds.panel1_rsa_bits.len(),
        p2a_fast_pass,
        seeds.panel2a_curve_bits.len(),
        p2a_mean_eval_speedup,
        p2b_verified_targets,
        p2b_total_targets,
        p2b_action_ols.slope,
        p3_bijection_ok,
        p3_bijection_checks,
        p3_weso_cancel_ok,
        p3_all_targets_total,
        p4_bare_verified,
        p4_total_targets,
        p4_vdf_verified,
        p4_total_targets,
        p4_pooled_step_ratio,
        p4_probe_targets_solved
    );
}
