#![forbid(unsafe_code)]

use prime_hmc_class_group::*;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct SeedsConfig {
    s_p1_disc: u64,
    s_p1_alg: u64,
    s_p1_hmc: u64,
    s_p1_rho: u64,
    s_p2_disc: u64,
    s_p2_hnf: u64,
    s_p3_curve: u64,
    s_p3_targets: u64,
    s_p3_pairs: u64,
    s_p4_ec_rho: u64,
    s_p4_ec_probes: u64,
    p1_disc_bits: Vec<u32>,
    p1_min_h_bits: u32,
    p1_max_h_bits: u32,
    p1_alg_triples: usize,
    p1_rho_targets: usize,
    p2_disc_bits: Vec<u32>,
    p2_euler_bound: usize,
    p3_curve_bits: Vec<u32>,
    p3_targets_per_curve: usize,
    p3_pairs_per_curve: usize,
    p3_ec_rho_targets: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("invalid u64")
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let s = tok.trim();
            if s.is_empty() {
                None
            } else {
                Some(s.parse::<u32>().expect("invalid u32 in array"))
            }
        })
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        s_p1_disc: extract_u64(&text, "panel1_disc_gen"),
        s_p1_alg: extract_u64(&text, "panel1_algebra_audit"),
        s_p1_hmc: extract_u64(&text, "panel1_hmc_dlp"),
        s_p1_rho: extract_u64(&text, "panel1_cl_rho"),
        s_p2_disc: extract_u64(&text, "panel2_disc_gen"),
        s_p2_hnf: extract_u64(&text, "panel2_hnf_relations"),
        s_p3_curve: extract_u64(&text, "panel3_curve_gen"),
        s_p3_targets: extract_u64(&text, "panel3_ec_targets"),
        s_p3_pairs: extract_u64(&text, "panel3_ec_pairs"),
        s_p4_ec_rho: extract_u64(&text, "panel4_ec_rho"),
        s_p4_ec_probes: extract_u64(&text, "panel4_ec_probes"),
        p1_disc_bits: extract_u32_array(&text, "panel1_disc_bits"),
        p1_min_h_bits: extract_u64(&text, "min_h_bits") as u32,
        p1_max_h_bits: extract_u64(&text, "max_h_bits") as u32,
        p1_alg_triples: extract_u64(&text, "algebra_triples_per_disc") as usize,
        p1_rho_targets: extract_u64(&text, "cl_rho_targets_per_disc") as usize,
        p2_disc_bits: extract_u32_array(&text, "panel2_disc_bits"),
        p2_euler_bound: extract_u64(&text, "euler_prime_bound") as usize,
        p3_curve_bits: extract_u32_array(&text, "panel3_curve_bits"),
        p3_targets_per_curve: extract_u64(&text, "targets_per_curve") as usize,
        p3_pairs_per_curve: extract_u64(&text, "pairs_per_curve") as usize,
        p3_ec_rho_targets: extract_u64(&text, "ec_rho_targets_per_curve") as usize,
    }
}

fn fmt_ols(o: OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r_squared\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}}}",
        o.slope, o.intercept, o.r_squared, o.ci95_low, o.ci95_high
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
            _ => {}
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "pass --seeds <SEEDS.json>");
    assert!(!out_path.is_empty(), "pass --out <results.json>");

    let t0 = Instant::now();
    let cfg = load_seeds(Path::new(&seeds_path));
    let primes = sieve_primes(cfg.p2_euler_bound.max(4000));

    // =========================================================================
    // PANEL 1: Live Cl(Delta) Algebra, Lagrange Reduction, & Hafner-McCurley DLP
    // =========================================================================
    let mut rng_p1_disc = SplitMix64::new(cfg.s_p1_disc);
    let mut rng_p1_alg = SplitMix64::new(cfg.s_p1_alg);
    let mut rng_p1_hmc = SplitMix64::new(cfg.s_p1_hmc);
    let mut rng_p1_rho = SplitMix64::new(cfg.s_p1_rho);

    let mut p1_rows_json: Vec<String> = Vec::new();
    let mut p1_log_h: Vec<f64> = Vec::new();
    let mut p1_log_hmc_ops: Vec<f64> = Vec::new();
    let mut p1_log_rho_ops: Vec<f64> = Vec::new();

    let mut p1_assoc_total = 0usize;
    let mut p1_assoc_ok = 0usize;
    let mut p1_inv_total = 0usize;
    let mut p1_inv_ok = 0usize;
    let mut p1_lagrange_total = 0usize;
    let mut p1_lagrange_ok = 0usize;
    let mut p1_rel_total = 0usize;
    let mut p1_rel_verified = 0usize;
    let mut p1_nonzero_rels = 0usize;
    let mut p1_hmc_verified = 0usize;
    let mut p1_rho_solves = 0usize;
    let mut p1_rho_verified = 0usize;
    let mut p1_hmc_beats_rho_large = 0usize;
    let mut p1_large_count = 0usize;
    let mut p1_cl_norm_ratio_sum = 0.0f64;
    let mut p1_cl_norm_ratio_max = 0.0f64;
    let mut p1_last_speedup = 0.0f64;

    for (idx, &bits) in cfg.p1_disc_bits.iter().enumerate() {
        let (disc, h) = generate_prime_h_discriminant(
            bits,
            cfg.p1_min_h_bits,
            cfg.p1_max_h_bits,
            &mut rng_p1_disc,
            &primes,
        );
        let h_bits = bit_len_u64(h);
        let id = QForm::principal(disc);
        let fb_alg = build_factor_base(disc, 12, &primes);

        // Algebra audit: associativity, inverse, Lagrange bound 3*a^2 <= |Delta|
        for _ in 0..cfg.p1_alg_triples {
            let e1 = 1 + rng_p1_alg.next_range(h - 1);
            let e2 = 1 + rng_p1_alg.next_range(h - 1);
            let e3 = 1 + rng_p1_alg.next_range(h - 1);
            let f1 = QForm::pow(fb_alg[0].form, e1, disc);
            let f2 = QForm::pow(fb_alg[1].form, e2, disc);
            let f3 = QForm::pow(fb_alg[2].form, e3, disc);
            let lhs = QForm::compose(QForm::compose(f1, f2), f3);
            let rhs = QForm::compose(f1, QForm::compose(f2, f3));
            p1_assoc_total += 1;
            if lhs == rhs {
                p1_assoc_ok += 1;
            }
            p1_inv_total += 1;
            if QForm::compose(f1, f1.inv()) == id {
                p1_inv_ok += 1;
            }
            for f in [f1, f2, f3] {
                p1_lagrange_total += 1;
                if f.is_reduced() && 3 * f.a * f.a <= -disc {
                    p1_lagrange_ok += 1;
                }
            }
        }

        // Generator independent of small FB index 0
        let gen_exp = 1 + rng_p1_hmc.next_range(h - 1);
        let i_gen = QForm::pow(fb_alg[fb_alg.len() - 1].form, gen_exp, disc);
        let k_true = 1 + rng_p1_hmc.next_range(h - 1);
        let i_target = QForm::pow(i_gen, k_true, disc);

        let t_hmc = Instant::now();
        let hmc = solve_cl_dlp_hafner_mccurley(disc, h, i_gen, i_target, &primes, &mut rng_p1_hmc);
        let hmc_us = t_hmc.elapsed().as_secs_f64() * 1e6;
        assert!(hmc.verified && hmc.k_recovered == k_true);

        p1_hmc_verified += usize::from(hmc.verified);
        p1_rel_total += hmc.smooth_factorizations_total;
        p1_rel_verified += hmc.smooth_factorizations_verified;
        p1_nonzero_rels += hmc.relations_collected;
        p1_lagrange_total += hmc.reduced_norms_checked;
        p1_lagrange_ok += hmc.lagrange_bound_hits;
        p1_cl_norm_ratio_sum += hmc.mean_log_norm_ratio;
        if hmc.max_log_norm_ratio > p1_cl_norm_ratio_max {
            p1_cl_norm_ratio_max = hmc.max_log_norm_ratio;
        }

        // Matched Cl(Delta) W=16 Pollard rho (average across cl_rho_targets_per_disc targets)
        let mut rho_ops_sum = 0u64;
        let t_rho = Instant::now();
        for t_i in 0..cfg.p1_rho_targets {
            let kt = if t_i == 0 {
                k_true
            } else {
                1 + rng_p1_rho.next_range(h - 1)
            };
            let qt = QForm::pow(i_gen, kt, disc);
            let (kr, ops, ok) = solve_cl_dlp_pollard_rho(disc, h, i_gen, qt, &mut rng_p1_rho);
            assert!(ok && kr == kt);
            rho_ops_sum += ops;
            p1_rho_solves += 1;
            p1_rho_verified += usize::from(ok);
        }
        let rho_us = (t_rho.elapsed().as_secs_f64() * 1e6) / (cfg.p1_rho_targets as f64);
        let rho_mean_ops = (rho_ops_sum as f64) / (cfg.p1_rho_targets as f64);
        let speedup_ops = rho_mean_ops / (hmc.total_group_ops as f64);

        if bits >= 36 {
            p1_large_count += 1;
            if (hmc.total_group_ops as f64) < rho_mean_ops {
                p1_hmc_beats_rho_large += 1;
            }
        }
        if idx + 1 == cfg.p1_disc_bits.len() {
            p1_last_speedup = speedup_ops;
        }

        p1_log_h.push((h as f64).log2());
        p1_log_hmc_ops.push((hmc.total_group_ops as f64).log2());
        p1_log_rho_ops.push(rho_mean_ops.log2());

        p1_rows_json.push(format!(
            "    {{\"index\": {idx}, \"disc\": {disc}, \"disc_bits\": {bits}, \"h\": {h}, \"h_bits\": {h_bits}, \
             \"fb_size\": {}, \"smooth_factorizations\": {}, \"smooth_factorizations_verified\": {}, \"relations\": {}, \
             \"hmc_walk_ops\": {}, \"hmc_descent_ops\": {}, \"hmc_group_ops\": {}, \"hmc_linalg_ops\": {}, \"hmc_us\": {:.1}, \
             \"rho_mean_ops\": {:.2}, \"rho_us\": {:.1}, \"ops_speedup_vs_rho\": {:.4}, \
             \"mean_log_norm_ratio\": {:.5}, \"max_log_norm_ratio\": {:.5}, \"verified\": true}}",
            hmc.fb_size,
            hmc.smooth_factorizations_total,
            hmc.smooth_factorizations_verified,
            hmc.relations_collected,
            hmc.walk_ops,
            hmc.descent_ops,
            hmc.total_group_ops,
            hmc.linalg_ops,
            hmc_us,
            rho_mean_ops,
            rho_us,
            speedup_ops,
            hmc.mean_log_norm_ratio,
            hmc.max_log_norm_ratio
        ));
    }

    let p1_hmc_ols = fit_ols(&p1_log_h, &p1_log_hmc_ops);
    let p1_rho_ols = fit_ols(&p1_log_h, &p1_log_rho_ops);
    let p1_mean_cl_norm_ratio = p1_cl_norm_ratio_sum / (cfg.p1_disc_bits.len() as f64);

    // =========================================================================
    // PANEL 2: Exact Class-Number Recovery From Relation-Lattice HNF Determinant
    // =========================================================================
    let mut rng_p2_disc = SplitMix64::new(cfg.s_p2_disc);
    let mut rng_p2_hnf = SplitMix64::new(cfg.s_p2_hnf);
    let mut p2_rows_json: Vec<String> = Vec::new();
    let mut p2_exact_matches = 0usize;
    let mut p2_total_rels = 0usize;
    let mut p2_verified_rels = 0usize;

    for (idx, &bits) in cfg.p2_disc_bits.iter().enumerate() {
        let disc = generate_fundamental_discriminant(bits, &mut rng_p2_disc);
        let t_enum = Instant::now();
        let h_enum = exact_class_number_enum(disc);
        let enum_ms = t_enum.elapsed().as_secs_f64() * 1e3;

        let t_hnf = Instant::now();
        let hnf_res = recover_class_number_via_hnf(disc, &primes, &mut rng_p2_hnf);
        let hnf_ms = t_hnf.elapsed().as_secs_f64() * 1e3;

        let matched = hnf_res.h_hnf == h_enum;
        assert!(matched, "Panel 2 HNF mismatch at disc={disc}: {} vs {h_enum}", hnf_res.h_hnf);
        p2_exact_matches += usize::from(matched);
        p2_total_rels += hnf_res.relations_used;
        p2_verified_rels += hnf_res.relations_verified;

        p2_rows_json.push(format!(
            "    {{\"index\": {idx}, \"disc\": {disc}, \"disc_bits\": {bits}, \"h_enum\": {h_enum}, \
             \"h_hnf\": {}, \"exact_match\": {matched}, \"fb_size\": {}, \"relations_used\": {}, \
             \"relations_verified\": {}, \"walk_ops\": {}, \"enum_ms\": {:.3}, \"hnf_ms\": {:.3}}}",
            hnf_res.h_hnf,
            hnf_res.fb_size,
            hnf_res.relations_used,
            hnf_res.relations_verified,
            hnf_res.walk_ops,
            enum_ms,
            hnf_ms
        ));
    }

    // =========================================================================
    // PANEL 3 & PANEL 4: Cold Prime-Order E(F_p) Wall (28 curves, 28,000 targets)
    // =========================================================================
    let mut rng_p3_curve = SplitMix64::new(cfg.s_p3_curve);
    let mut rng_p3_targets = SplitMix64::new(cfg.s_p3_targets);
    let mut rng_p3_pairs = SplitMix64::new(cfg.s_p3_pairs);
    let mut rng_p4_ec_rho = SplitMix64::new(cfg.s_p4_ec_rho);
    let mut rng_p4_probes = SplitMix64::new(cfg.s_p4_ec_probes);

    let mut p3_rows_json: Vec<String> = Vec::new();
    let mut total_ec_targets = 0usize;
    let mut total_smooth19_targets = 0usize;
    let mut total_smooth19_composite = 0usize;
    let mut total_smooth19_liftable = 0usize;
    let mut total_smooth19_valid_rels = 0usize;
    let mut total_smooth19_single_prime_tautologies = 0usize;
    let mut total_pairs = 0usize;
    let mut total_pair_mult_hits = 0usize;
    let mut total_pair_mult_hits_z = 0usize;

    let mut sum_x_over_p = 0.0f64;
    let mut sum_logx_over_logp = 0.0f64;
    let mut ec_halfbit_hits = 0usize;

    let mut all_smooth19_flags: Vec<bool> = Vec::with_capacity(28_000);
    let mut all_k_msb_flags: Vec<bool> = Vec::with_capacity(28_000);
    let mut all_k_lsb_flags: Vec<bool> = Vec::with_capacity(28_000);

    let mut coprime_cl_dpi_curves = 0usize;
    let mut max_h_dpi_over_n = 0.0f64;
    let mut mean_h_dpi_over_n_sum = 0.0f64;

    let mut p4_ec_rho_solves = 0usize;
    let mut p4_ec_rho_verified = 0usize;
    let mut p4_ec_rho_max_ram = 0usize;
    let mut p4_ec_log_n: Vec<f64> = Vec::new();
    let mut p4_ec_log_rho_ops: Vec<f64> = Vec::new();
    let mut p4_smooth_probe_solves = 0usize;
    let mut p4_smooth_probe_trials = 0usize;
    let mut p4_cl_dpi_probe_solves = 0usize;

    for (idx, &bits) in cfg.p3_curve_bits.iter().enumerate() {
        let curve = CurveFp::generate_cold_prime_order(bits, &mut rng_p3_curve);
        let p = curve.p;
        let n = curve.order;
        let log2_p = (p as f64).log2();

        // Precompute canonical lifts of primes <= 19 on E(F_p)
        let mut lifts_19: [Option<EcPoint>; 8] = [None; 8];
        for (pi, &q) in SMOOTH19_PRIMES.iter().enumerate() {
            lifts_19[pi] = curve.lift_x_canonical(q);
        }

        // Panel 3A & 3B: 1,000 targets per curve
        let mut c_smooth = 0usize;
        let mut c_liftable = 0usize;
        let mut c_valid_rels = 0usize;
        let mut c_sum_xp = 0.0f64;
        let mut c_sum_lxp = 0.0f64;

        for _ in 0..cfg.p3_targets_per_curve {
            let k = 1 + rng_p3_targets.next_range(n - 1);
            let q_pt = curve.scalar_mul(k, curve.gen);
            let xq = match q_pt {
                EcPoint::Affine(x, _) => x,
                EcPoint::Infinity => 0,
            };
            total_ec_targets += 1;

            let xp = (xq as f64) / (p as f64);
            let lxp = if xq >= 2 {
                (xq as f64).log2() / log2_p
            } else {
                0.0
            };
            c_sum_xp += xp;
            c_sum_lxp += lxp;
            sum_x_over_p += xp;
            sum_logx_over_logp += lxp;
            if 3u128 * (xq as u128) * (xq as u128) <= (p as u128) {
                ec_halfbit_hits += 1;
            }

            let is_s19 = factor_19_smooth(xq);
            all_smooth19_flags.push(is_s19.is_some());
            all_k_msb_flags.push(k >= n / 2);
            all_k_lsb_flags.push((k & 1) == 1);

            if let Some(exps) = is_s19 {
                c_smooth += 1;
                total_smooth19_targets += 1;
                let total_exp: u32 = exps.iter().sum();
                if total_exp < 2 {
                    // Single prime x(Q) = q (or x = 1): trivial identity 1*P_q == P_q, not a composite norm factorization
                    if total_exp == 1 {
                        if let Some((pi, _)) = exps.iter().enumerate().find(|(_, &e)| e == 1) {
                            if lifts_19[pi] == Some(q_pt) {
                                total_smooth19_single_prime_tautologies += 1;
                            }
                        }
                    }
                } else {
                    total_smooth19_composite += 1;
                    // Check if every prime factor q_i | x(Q) lifts to E(F_p) and matches Q
                    let mut all_lift = true;
                    let mut acc = EcPoint::Infinity;
                    for (pi, &e) in exps.iter().enumerate() {
                        if e > 0 {
                            if let Some(lp) = lifts_19[pi] {
                                acc = curve.add(acc, curve.scalar_mul(e as u64, lp));
                            } else {
                                all_lift = false;
                                break;
                            }
                        }
                    }
                    if all_lift {
                        c_liftable += 1;
                        total_smooth19_liftable += 1;
                        if acc == q_pt {
                            c_valid_rels += 1;
                            total_smooth19_valid_rels += 1;
                        }
                    }
                }
            }
        }

        // Panel 3A: 1,000 random point pairs testing x(P+Q) == x(P)*x(Q) (mod p)
        let mut c_pair_hits = 0usize;
        for _ in 0..cfg.p3_pairs_per_curve {
            let k1 = 1 + rng_p3_pairs.next_range(n - 1);
            let k2 = 1 + rng_p3_pairs.next_range(n - 1);
            if k1 == k2 || (k1 + k2).is_multiple_of(n) {
                continue;
            }
            let p1 = curve.scalar_mul(k1, curve.gen);
            let p2 = curve.scalar_mul(k2, curve.gen);
            let p3 = curve.add(p1, p2);
            if let (
                EcPoint::Affine(x1, _),
                EcPoint::Affine(x2, _),
                EcPoint::Affine(x3, _),
            ) = (p1, p2, p3)
            {
                total_pairs += 1;
                if x3 == mul_mod(x1, x2, p) {
                    c_pair_hits += 1;
                    total_pair_mult_hits += 1;
                }
                if (x3 as u128) == (x1 as u128) * (x2 as u128) {
                    total_pair_mult_hits_z += 1;
                }
            }
        }

        // Panel 3C: Category separation Cl(D_pi) vs E(F_p)
        let trace_t: i128 = (p as i128) + 1 - (n as i128);
        let d_pi: i128 = trace_t * trace_t - 4 * (p as i128);
        assert!(d_pi < 0);
        let h_dpi = exact_class_number_enum(d_pi);
        let g_n_h = gcd_u64(n, h_dpi);
        if g_n_h == 1 {
            coprime_cl_dpi_curves += 1;
        }
        let ratio_h_n = (h_dpi as f64) / (n as f64);
        mean_h_dpi_over_n_sum += ratio_h_n;
        if ratio_h_n > max_h_dpi_over_n {
            max_h_dpi_over_n = ratio_h_n;
        }

        // Panel 4 Arm 3: Cold E(F_p) W=16 negation-map Pollard rho (4 targets/curve = 112)
        let mut ec_rho_ops_sum = 0u64;
        for _ in 0..cfg.p3_ec_rho_targets {
            let kt = 1 + rng_p4_ec_rho.next_range(n - 1);
            let qt = curve.scalar_mul(kt, curve.gen);
            let (kr, ops, ram, ok) = solve_ec_pollard_rho_w16_neg(&curve, qt, &mut rng_p4_ec_rho);
            assert!(ok && kr == kt);
            ec_rho_ops_sum += ops;
            p4_ec_rho_solves += 1;
            p4_ec_rho_verified += usize::from(ok);
            if ram > p4_ec_rho_max_ram {
                p4_ec_rho_max_ram = ram;
            }
        }
        let ec_rho_mean_ops = (ec_rho_ops_sum as f64) / (cfg.p3_ec_rho_targets as f64);
        p4_ec_log_n.push((n as f64).log2());
        p4_ec_log_rho_ops.push(ec_rho_mean_ops.log2());

        // Panel 4 Arm 4: cold_ec_smooth_x_hmc_probe (live 256-step smooth-x relation attempt)
        let mut probe_valid_rels = 0usize;
        let kt_probe = 1 + rng_p4_probes.next_range(n - 1);
        let qt_probe = curve.scalar_mul(kt_probe, curve.gen);
        let mut w_pt = qt_probe;
        for _ in 0..256 {
            p4_smooth_probe_trials += 1;
            w_pt = curve.add(w_pt, curve.gen);
            if let EcPoint::Affine(xw, _) = w_pt {
                if let Some(exps) = factor_19_smooth(xw) {
                    if exps.iter().sum::<u32>() >= 2 {
                        let mut all_lift = true;
                        let mut acc = EcPoint::Infinity;
                        for (pi, &e) in exps.iter().enumerate() {
                            if e > 0 {
                                if let Some(lp) = lifts_19[pi] {
                                    acc = curve.add(acc, curve.scalar_mul(e as u64, lp));
                                } else {
                                    all_lift = false;
                                    break;
                                }
                            }
                        }
                        if all_lift && acc == w_pt {
                            probe_valid_rels += 1;
                        }
                    }
                }
            }
        }
        // Need >= 8 independent relations for 8-prime FB to solve DLP
        if probe_valid_rels >= 8 {
            p4_smooth_probe_solves += 1;
        }

        // Panel 4 Arm 5: cold_ec_cl_dpi_transfer_probe (requires non-trivial Hom(E, Cl(D_pi)))
        if g_n_h > 1 {
            p4_cl_dpi_probe_solves += 1;
        }

        p3_rows_json.push(format!(
            "    {{\"index\": {idx}, \"bits\": {bits}, \"p\": {p}, \"a\": {}, \"b\": {}, \"order_n\": {n}, \
             \"trace_t\": {trace_t}, \"d_pi\": {d_pi}, \"h_dpi\": {h_dpi}, \"gcd_n_h_dpi\": {g_n_h}, \
             \"h_dpi_over_n\": {:.6}, \"smooth19_targets\": {c_smooth}, \"smooth19_liftable\": {c_liftable}, \
             \"smooth19_valid_rels\": {c_valid_rels}, \"pair_mult_hits\": {c_pair_hits}, \
             \"mean_x_over_p\": {:.5}, \"mean_logx_over_logp\": {:.5}, \"ec_rho_mean_ops\": {:.2}}}",
            curve.a,
            curve.b,
            ratio_h_n,
            c_sum_xp / (cfg.p3_targets_per_curve as f64),
            c_sum_lxp / (cfg.p3_targets_per_curve as f64),
            ec_rho_mean_ops
        ));
    }

    let p3_mean_x_over_p = sum_x_over_p / (total_ec_targets as f64);
    let p3_mean_logx_over_logp = sum_logx_over_logp / (total_ec_targets as f64);
    let p3_pair_nonmult_frac =
        1.0 - (total_pair_mult_hits as f64) / (total_pairs.max(1) as f64);
    let p3_auc_msb = binary_roc_auc(&all_smooth19_flags, &all_k_msb_flags);
    let p3_auc_lsb = binary_roc_auc(&all_smooth19_flags, &all_k_lsb_flags);
    let p3_mi_msb = binary_mi_bc_bits(&all_smooth19_flags, &all_k_msb_flags);
    let p3_mi_lsb = binary_mi_bc_bits(&all_smooth19_flags, &all_k_lsb_flags);
    let p3_mean_h_dpi_over_n = mean_h_dpi_over_n_sum / (cfg.p3_curve_bits.len() as f64);

    let p4_ec_rho_ols = fit_ols(&p4_ec_log_n, &p4_ec_log_rho_ops);
    let wall_s = t0.elapsed().as_secs_f64();

    // =========================================================================
    // Emit Exact JSON Report
    // =========================================================================
    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-HAFNER-MCCURLEY-IMAG-CLASS-GROUP-NORM-EC-WALL-20261225\",\n\
  \"exp_id\": \"EXP-PHMC-001\",\n\
  \"wall_s\": {wall_s:.4},\n\
  \"panel1_summary\": {{\n\
    \"total_discriminants\": {},\n\
    \"hmc_verified\": {p1_hmc_verified},\n\
    \"rho_total_solves\": {p1_rho_solves},\n\
    \"rho_verified\": {p1_rho_verified},\n\
    \"assoc_total\": {p1_assoc_total},\n\
    \"assoc_ok\": {p1_assoc_ok},\n\
    \"inv_total\": {p1_inv_total},\n\
    \"inv_ok\": {p1_inv_ok},\n\
    \"lagrange_bound_total\": {p1_lagrange_total},\n\
    \"lagrange_bound_ok\": {p1_lagrange_ok},\n\
    \"relations_total\": {p1_rel_total},\n\
    \"relations_verified\": {p1_rel_verified},\n\
    \"nonzero_relations_used\": {p1_nonzero_rels},\n\
    \"mean_cl_log_norm_ratio\": {p1_mean_cl_norm_ratio:.6},\n\
    \"max_cl_log_norm_ratio\": {p1_cl_norm_ratio_max:.6},\n\
    \"large_disc_count_ge_36b\": {p1_large_count},\n\
    \"hmc_beats_rho_ge_36b\": {p1_hmc_beats_rho_large},\n\
    \"max_disc_44b_ops_speedup\": {p1_last_speedup:.4},\n\
    \"hmc_ops_ols\": {},\n\
    \"rho_ops_ols\": {}\n\
  }},\n\
  \"panel1_rows\": [\n{}\n  ],\n\
  \"panel2_summary\": {{\n\
    \"total_discriminants\": {},\n\
    \"exact_hnf_matches\": {p2_exact_matches},\n\
    \"total_relations_used\": {p2_total_rels},\n\
    \"total_relations_verified\": {p2_verified_rels}\n\
  }},\n\
  \"panel2_rows\": [\n{}\n  ],\n\
  \"panel3_summary\": {{\n\
    \"total_curves\": {},\n\
    \"total_targets\": {total_ec_targets},\n\
    \"smooth19_targets\": {total_smooth19_targets},\n\
    \"smooth19_composite_targets\": {total_smooth19_composite},\n\
    \"smooth19_single_prime_tautologies\": {total_smooth19_single_prime_tautologies},\n\
    \"smooth19_all_liftable\": {total_smooth19_liftable},\n\
    \"smooth19_valid_relations\": {total_smooth19_valid_rels},\n\
    \"total_pairs\": {total_pairs},\n\
    \"pair_mult_hits_mod_p\": {total_pair_mult_hits},\n\
    \"pair_mult_hits_z\": {total_pair_mult_hits_z},\n\
    \"pair_nonmult_fraction\": {p3_pair_nonmult_frac:.6},\n\
    \"mean_x_over_p\": {p3_mean_x_over_p:.6},\n\
    \"mean_logx_over_logp\": {p3_mean_logx_over_logp:.6},\n\
    \"ec_halfbit_3x2_le_p_hits\": {ec_halfbit_hits},\n\
    \"ec_halfbit_fraction\": {:.6},\n\
    \"auc_smooth19_vs_k_msb\": {p3_auc_msb:.6},\n\
    \"auc_smooth19_vs_k_lsb\": {p3_auc_lsb:.6},\n\
    \"mi_bc_smooth19_vs_k_msb_bits\": {p3_mi_msb:.6},\n\
    \"mi_bc_smooth19_vs_k_lsb_bits\": {p3_mi_lsb:.6},\n\
    \"coprime_gcd_n_h_dpi_curves\": {coprime_cl_dpi_curves},\n\
    \"mean_h_dpi_over_n\": {p3_mean_h_dpi_over_n:.6},\n\
    \"max_h_dpi_over_n\": {max_h_dpi_over_n:.6}\n\
  }},\n\
  \"panel3_rows\": [\n{}\n  ],\n\
  \"panel4_summary\": {{\n\
    \"cl_delta_hafner_mccurley_subrho\": {{\n\
      \"solved\": {p1_hmc_verified},\n\
      \"total\": {},\n\
      \"ols\": {}\n\
    }},\n\
    \"cl_delta_pollard_rho_baseline\": {{\n\
      \"solved_discriminants\": {},\n\
      \"solved_targets\": {p1_rho_verified},\n\
      \"total_targets\": {p1_rho_solves},\n\
      \"ols\": {}\n\
    }},\n\
    \"cold_ec_pollard_rho_w16_neg\": {{\n\
      \"solved\": {p4_ec_rho_verified},\n\
      \"total\": {p4_ec_rho_solves},\n\
      \"peak_ram_bytes\": {p4_ec_rho_max_ram},\n\
      \"ols\": {}\n\
    }},\n\
    \"cold_ec_smooth_x_hmc_probe\": {{\n\
      \"solved\": {p4_smooth_probe_solves},\n\
      \"total\": {},\n\
      \"walk_trials\": {p4_smooth_probe_trials}\n\
    }},\n\
    \"cold_ec_cl_dpi_transfer_probe\": {{\n\
      \"solved\": {p4_cl_dpi_probe_solves},\n\
      \"total\": {}\n\
    }}\n\
  }}\n\
}}\n",
        cfg.p1_disc_bits.len(),
        fmt_ols(p1_hmc_ols),
        fmt_ols(p1_rho_ols),
        p1_rows_json.join(",\n"),
        cfg.p2_disc_bits.len(),
        p2_rows_json.join(",\n"),
        cfg.p3_curve_bits.len(),
        (ec_halfbit_hits as f64) / (total_ec_targets as f64),
        p3_rows_json.join(",\n"),
        cfg.p1_disc_bits.len(),
        fmt_ols(p1_hmc_ols),
        cfg.p1_disc_bits.len(),
        fmt_ols(p1_rho_ols),
        fmt_ols(p4_ec_rho_ols),
        cfg.p3_curve_bits.len(),
        cfg.p3_curve_bits.len(),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    println!(
        "Wave 98B EXP-PHMC-001 complete in {wall_s:.3}s | P1 HMC {p1_hmc_verified}/{} OLS={:.4} vs Cl-rho OLS={:.4} (44b speedup {:.2}x) | P2 HNF {p2_exact_matches}/{} | P3 EC smooth19 valid={total_smooth19_valid_rels}/{total_ec_targets} nonmult={:.5} logx/logp={p3_mean_logx_over_logp:.4} AUC={p3_auc_msb:.4} MI={p3_mi_msb:.6} gcd=1 {coprime_cl_dpi_curves}/{} | P4 EC-rho {p4_ec_rho_verified}/{p4_ec_rho_solves} OLS={:.4} ({p4_ec_rho_max_ram} B)",
        cfg.p1_disc_bits.len(),
        p1_hmc_ols.slope,
        p1_rho_ols.slope,
        p1_last_speedup,
        cfg.p2_disc_bits.len(),
        p3_pair_nonmult_frac,
        cfg.p3_curve_bits.len(),
        p4_ec_rho_ols.slope
    );
}
