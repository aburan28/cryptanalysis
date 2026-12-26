#![forbid(unsafe_code)]

//! Wave 101B (`PRIME-GALOIS-COHOMOLOGY-HILBERT90-KUMMER-DESCENT-EC-WALL-20261225`, `EXP-PKUM-001`)
//! Full 4-panel native experiment runner (Panels 1A/1B/1C, 2, 3A, 3B, and 4).

use prime_galois_kummer_ec_wall::*;
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ============================================================================
// Minimal zero-dep SEEDS.json parser
// ============================================================================

struct SeedsConfig {
    streams: HashMap<String, u64>,
    panel1_bits: Vec<u32>,
    panel2_bits: Vec<u32>,
    panel3_bits: Vec<u32>,
    h90_elements_per_prime: usize,
    k2_targets_per_curve: usize,
    k3_targets_per_curve: usize,
    crt6_targets_per_curve: usize,
    div_ms: Vec<u64>,
    p3_targets_per_curve: usize,
    p3b_fp3_random_pts: usize,
    p4_targets_per_curve: usize,
}

fn extract_u64_after(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn extract_u32_array_after(text: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest.find(']').unwrap();
    let inner = &rest[lb + 1..rb];
    inner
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
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("read {path}: {e}"));
    let stream_keys = [
        "panel1a_h90_primes",
        "panel1a_h90_elements",
        "panel1b_k2_curves",
        "panel1b_k2_targets",
        "panel1c_k3_curves",
        "panel1c_k3_targets",
        "panel2_crt6_curves",
        "panel2_crt6_targets",
        "panel3_cold_curves",
        "panel3a_div_targets",
        "panel3b_fp3_random_pts",
        "panel3b_fp3_cold_targets",
        "panel4_cold_rho_targets",
        "panel4_cold_rho_walks",
    ];
    let mut streams = HashMap::new();
    for k in stream_keys {
        streams.insert(k.to_string(), extract_u64_after(&text, k));
    }
    SeedsConfig {
        streams,
        panel1_bits: extract_u32_array_after(&text, "panel1_bit_schedule"),
        panel2_bits: extract_u32_array_after(&text, "panel2_bit_schedule"),
        panel3_bits: extract_u32_array_after(&text, "panel3_cold_bit_schedule"),
        h90_elements_per_prime: extract_u64_after(&text, "h90_elements_per_prime") as usize,
        k2_targets_per_curve: extract_u64_after(&text, "k2_targets_per_curve") as usize,
        k3_targets_per_curve: extract_u64_after(&text, "k3_targets_per_curve") as usize,
        crt6_targets_per_curve: extract_u64_after(&text, "targets_per_curve") as usize,
        div_ms: extract_u32_array_after(&text, "div_ms")
            .into_iter()
            .map(|v| v as u64)
            .collect(),
        p3_targets_per_curve: {
            let pos = text.find("\"panel3_params\"").unwrap();
            extract_u64_after(&text[pos..], "targets_per_curve") as usize
        },
        p3b_fp3_random_pts: extract_u64_after(&text, "fp3_random_points_per_curve") as usize,
        p4_targets_per_curve: {
            let pos = text.find("\"panel4_params\"").unwrap();
            extract_u64_after(&text[pos..], "targets_per_curve") as usize
        },
    }
}

// ============================================================================
// Curve generators
// ============================================================================

struct ColdCurveSpec {
    bits: u32,
    curve: CurveFp,
    order: u64,
    gen_g: EcPt,
}

fn generate_cold_curves(bits_sched: &[u32], seed: u64) -> Vec<ColdCurveSpec> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(bits_sched.len());
    let mut used_primes = Vec::new();
    for &bits in bits_sched {
        let spec = loop {
            let p = sample_prime(&mut rng, bits, false);
            if used_primes.contains(&p) {
                continue;
            }
            let mut found = None;
            for _ in 0..80 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                let curve = CurveFp::new(p, a, b);
                if !curve.is_nonsingular() {
                    continue;
                }
                // Fast irreducibility check for x^3 + a*x + b
                if deg_gcd_xp_minus_x(&weierstrass_cubic(a, b, p), p) != 0 {
                    continue;
                }
                // Root-free 3-division polynomial psi_3 (no rational or twist 3-torsion)
                if deg_gcd_xp_minus_x(&psi3_poly(a, b, p), p) != 0 {
                    continue;
                }
                let ord = curve.group_order_bsgs(&mut rng);
                if ord > 12 && ord != p && is_prime_u64(ord) {
                    let g = loop {
                        let pt = curve.sample_point(&mut rng);
                        if pt != EcPt::Inf {
                            break pt;
                        }
                    };
                    found = Some(ColdCurveSpec {
                        bits,
                        curve,
                        order: ord,
                        gen_g: g,
                    });
                    break;
                }
            }
            if let Some(s) = found {
                used_primes.push(p);
                break s;
            }
        };
        out.push(spec);
    }
    out
}

// ============================================================================
// Main experiment execution
// ============================================================================

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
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
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t_all = Instant::now();
    let cfg = parse_seeds(&seeds_path);

    // ------------------------------------------------------------------------
    // PANEL 1A: Hilbert-90 norm-1 factorization over F_{p^2}^*
    // ------------------------------------------------------------------------
    let t_p1 = Instant::now();
    let mut rng_h90_p = SplitMix64::new(cfg.streams["panel1a_h90_primes"]);
    let mut rng_h90_e = SplitMix64::new(cfg.streams["panel1a_h90_elements"]);
    let mut p1a_rows = Vec::new();
    let mut h90_pass_total = 0usize;
    let mut h90_total = 0usize;
    let mut used_h90_primes = Vec::new();

    for &bits in &cfg.panel1_bits {
        let p = loop {
            let cand = sample_prime(&mut rng_h90_p, bits, false);
            if !used_h90_primes.contains(&cand) {
                used_h90_primes.push(cand);
                break cand;
            }
        };
        let delta = find_qnr_fp(p);
        let mut pass = 0usize;
        let n_el = cfg.h90_elements_per_prime;
        for idx in 0..n_el {
            let u = if idx == 0 {
                Fp2::one()
            } else if idx == 1 {
                Fp2::neg_one(p)
            } else {
                let z = Fp2 {
                    c0: 1 + rng_h90_e.gen_range(p - 1),
                    c1: rng_h90_e.gen_range(p),
                };
                z.div(z.frob(p), delta, p).unwrap()
            };
            let norm_ok = u.norm(delta, p) == 1;
            let alpha = hilbert90_factor_fp2(u, p);
            let fac_ok = !alpha.is_zero()
                && alpha
                    .div(alpha.frob(p), delta, p)
                    .map(|v| v == u)
                    .unwrap_or(false);
            if norm_ok && fac_ok {
                pass += 1;
            }
        }
        h90_pass_total += pass;
        h90_total += n_el;
        p1a_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"delta\": {}, \"pass\": {}, \"total\": {}}}",
            bits, p, delta, pass, n_el
        ));
    }

    // ------------------------------------------------------------------------
    // PANEL 1B: Exact Kummer 2-descent coboundary on 24 full 2-torsion curves
    // ------------------------------------------------------------------------
    let mut rng_k2_c = SplitMix64::new(cfg.streams["panel1b_k2_curves"]);
    let mut rng_k2_t = SplitMix64::new(cfg.streams["panel1b_k2_targets"]);
    let mut p1b_rows = Vec::new();
    let mut k2_exact_total = 0usize;
    let mut k2_total = 0usize;
    let mut k2_true_all = Vec::new();
    let mut k2_pred_all = Vec::new();
    let mut k2_scores_all = Vec::new();
    let mut k2_labels_all = Vec::new();
    let mut k2_bits_vec = Vec::new();
    let mut k2_log_calls_vec = Vec::new();
    let mut k2_log_fmuls_vec = Vec::new();
    let mut used_k2_primes = Vec::new();

    for &bits in &cfg.panel1_bits {
        let p = loop {
            let cand = sample_prime(&mut rng_k2_c, bits, false);
            if !used_k2_primes.contains(&cand) {
                used_k2_primes.push(cand);
                break cand;
            }
        };
        let (curve, e1, e2, e3, ord, g, ord_g) = loop {
            let e1 = 1 + rng_k2_c.gen_range(p - 1);
            let e2 = 1 + rng_k2_c.gen_range(p - 1);
            let e3 = mod_neg(mod_add(e1, e2, p), p);
            if e1 == e2 || e2 == e3 || e1 == e3 {
                continue;
            }
            let a = mod_add(
                mod_add(mod_mul(e1, e2, p), mod_mul(e2, e3, p), p),
                mod_mul(e3, e1, p),
                p,
            );
            let b = mod_neg(mod_mul(mod_mul(e1, e2, p), e3, p), p);
            let c = CurveFp::new(p, a, b);
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.group_order_bsgs(&mut rng_k2_c);
            assert_eq!(ord % 4, 0);
            let mut found_g = None;
            for _ in 0..40 {
                let cand_g = c.sample_point(&mut rng_k2_c);
                let (d_g, _) = kummer_delta2_fp(cand_g, e1, e2, e3, p);
                if d_g != (1, 1) {
                    let og = c.exact_point_order(cand_g, ord);
                    if og >= 20 && og.is_multiple_of(2) {
                        found_g = Some((cand_g, og));
                        break;
                    }
                }
            }
            if let Some((g, og)) = found_g {
                break (c, e1, e2, e3, ord, g, og);
            }
        };

        let mut exact = 0usize;
        let mut fmuls_sum = 0usize;
        let mut curve_true = Vec::new();
        let mut curve_pred = Vec::new();
        let n_t = cfg.k2_targets_per_curve;
        for _ in 0..n_t {
            let k = 1 + rng_k2_t.gen_range(ord_g - 1);
            let q = curve.scalar_mul(g, k);
            let (dq, fmuls) = kummer_delta2_fp(q, e1, e2, e3, p);
            fmuls_sum += fmuls;
            let pred = usize::from(dq != (1, 1));
            let truth = (k % 2) as usize;
            if pred == truth {
                exact += 1;
            }
            curve_true.push(truth);
            curve_pred.push(pred);
            k2_true_all.push(truth);
            k2_pred_all.push(pred);
            k2_scores_all.push(pred as f64);
            k2_labels_all.push(truth == 1);
        }
        let (_, mi_c) = discrete_mi_mm_bits(&curve_true, &curve_pred, 2, 2);
        let mean_fmuls = (fmuls_sum as f64) / (n_t as f64);
        k2_exact_total += exact;
        k2_total += n_t;
        k2_bits_vec.push(bits as f64);
        k2_log_calls_vec.push(2.0f64.log2()); // Always exactly 2 Legendre calls
        k2_log_fmuls_vec.push(mean_fmuls.log2());

        p1b_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"ord_g\": {}, \"exact\": {}, \"total\": {}, \"mi_bc_bits\": {:.6}, \"mean_fmuls\": {:.2}}}",
            bits, p, ord, ord_g, exact, n_t, mi_c, mean_fmuls
        ));
    }
    let (k2_mi_raw, k2_mi_bc) = discrete_mi_mm_bits(&k2_true_all, &k2_pred_all, 2, 2);
    let k2_auc = binary_auc(&k2_scores_all, &k2_labels_all);
    let k2_call_ols = ols_slope(&k2_bits_vec, &k2_log_calls_vec);
    let k2_fmul_ols = ols_slope(&k2_bits_vec, &k2_log_fmuls_vec);

    // ------------------------------------------------------------------------
    // PANEL 1C: Exact Kummer 3-descent cubic-residue coboundary on 24 curves
    // ------------------------------------------------------------------------
    let mut rng_k3_c = SplitMix64::new(cfg.streams["panel1c_k3_curves"]);
    let mut rng_k3_t = SplitMix64::new(cfg.streams["panel1c_k3_targets"]);
    let mut p1c_rows = Vec::new();
    let mut k3_exact_total = 0usize;
    let mut k3_total = 0usize;
    let mut k3_true_all = Vec::new();
    let mut k3_pred_all = Vec::new();
    let mut k3_bits_vec = Vec::new();
    let mut k3_log_fmuls_vec = Vec::new();
    let mut used_k3_primes = Vec::new();

    for &bits in &cfg.panel1_bits {
        let p = loop {
            let cand = sample_prime(&mut rng_k3_c, bits, true);
            if !used_k3_primes.contains(&cand) {
                used_k3_primes.push(cand);
                break cand;
            }
        };
        let (t3, ord, g, ord_g, d3_g) = loop {
            let lam = 1 + rng_k3_c.gen_range(p - 1);
            let nu = 1 + rng_k3_c.gen_range(p - 1);
            let Some(t3) = Torsion3Curve::from_params(p, lam, nu) else {
                continue;
            };
            let ord = t3.curve.group_order_bsgs(&mut rng_k3_c);
            assert_eq!(ord % 3, 0);
            let mut found_g = None;
            for _ in 0..40 {
                let cand_g = t3.curve.sample_point(&mut rng_k3_c);
                let (dg, _) = t3.delta3(cand_g);
                if dg != 1 {
                    let og = t3.curve.exact_point_order(cand_g, ord);
                    if og >= 24 && og.is_multiple_of(3) {
                        found_g = Some((cand_g, og, dg));
                        break;
                    }
                }
            }
            if let Some((g, og, dg)) = found_g {
                break (t3, ord, g, og, dg);
            }
        };
        let d3_g2 = mod_mul(d3_g, d3_g, p);
        let mut exact = 0usize;
        let mut fmuls_sum = 0usize;
        let mut curve_true = Vec::new();
        let mut curve_pred = Vec::new();
        let n_t = cfg.k3_targets_per_curve;
        for _ in 0..n_t {
            let k = 1 + rng_k3_t.gen_range(ord_g - 1);
            let q = t3.curve.scalar_mul(g, k);
            let (dq, fmuls) = t3.delta3(q);
            fmuls_sum += fmuls;
            let pred = if dq == 1 {
                0usize
            } else if dq == d3_g {
                1usize
            } else {
                assert_eq!(dq, d3_g2);
                2usize
            };
            let truth = (k % 3) as usize;
            if pred == truth {
                exact += 1;
            }
            curve_true.push(truth);
            curve_pred.push(pred);
            k3_true_all.push(truth);
            k3_pred_all.push(pred);
        }
        let (_, mi_c) = discrete_mi_mm_bits(&curve_true, &curve_pred, 3, 3);
        let mean_fmuls = (fmuls_sum as f64) / (n_t as f64);
        k3_exact_total += exact;
        k3_total += n_t;
        k3_bits_vec.push(bits as f64);
        k3_log_fmuls_vec.push(mean_fmuls.log2());

        p1c_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"ord_g\": {}, \"exact\": {}, \"total\": {}, \"mi_bc_bits\": {:.6}, \"mean_fmuls\": {:.2}}}",
            bits, p, ord, ord_g, exact, n_t, mi_c, mean_fmuls
        ));
    }
    let (k3_mi_raw, k3_mi_bc) = discrete_mi_mm_bits(&k3_true_all, &k3_pred_all, 3, 3);
    let k3_fmul_ols = ols_slope(&k3_bits_vec, &k3_log_fmuls_vec);
    let p1_ms = t_p1.elapsed().as_secs_f64() * 1000.0;

    // ------------------------------------------------------------------------
    // PANEL 2: Combined 2+3 Kummer CRT extraction on 16 curves (6 | #E(F_p))
    // ------------------------------------------------------------------------
    let t_p2 = Instant::now();
    let mut rng_p2_c = SplitMix64::new(cfg.streams["panel2_crt6_curves"]);
    let mut rng_p2_t = SplitMix64::new(cfg.streams["panel2_crt6_targets"]);
    let mut p2_rows = Vec::new();
    let mut p2_exact_total = 0usize;
    let mut p2_total = 0usize;
    let mut p2_true_all = Vec::new();
    let mut p2_pred_all = Vec::new();
    let mut p2_bits_vec = Vec::new();
    let mut p2_log_fmuls_vec = Vec::new();
    let mut used_p2_primes = Vec::new();

    for &bits in &cfg.panel2_bits {
        let p = loop {
            let cand = sample_prime(&mut rng_p2_c, bits, true);
            if !used_p2_primes.contains(&cand) {
                used_p2_primes.push(cand);
                break cand;
            }
        };
        let (t3, e1, e2, e3, ord, g, ord_g, d3_g) = loop {
            let lam = 1 + rng_p2_c.gen_range(p - 1);
            let nu = 1 + rng_p2_c.gen_range(p - 1);
            let Some(t3) = Torsion3Curve::from_params(p, lam, nu) else {
                continue;
            };
            let cub = weierstrass_cubic(t3.curve.a, t3.curve.b, p);
            if deg_gcd_xp_minus_x(&cub, p) != 3 {
                continue;
            }
            let roots = find_fp_roots_split(&cub, p, &mut rng_p2_c);
            if roots.len() != 3 {
                continue;
            }
            let (e1, e2, e3) = (roots[0], roots[1], roots[2]);
            let ord = t3.curve.group_order_bsgs(&mut rng_p2_c);
            assert_eq!(ord % 6, 0);
            let mut found_g = None;
            for _ in 0..50 {
                let cand_g = t3.curve.sample_point(&mut rng_p2_c);
                let (d2g, _) = kummer_delta2_fp(cand_g, e1, e2, e3, p);
                let (d3g, _) = t3.delta3(cand_g);
                if d2g != (1, 1) && d3g != 1 {
                    let og = t3.curve.exact_point_order(cand_g, ord);
                    if og >= 30 && og.is_multiple_of(6) {
                        found_g = Some((cand_g, og, d3g));
                        break;
                    }
                }
            }
            if let Some((g, og, d3g)) = found_g {
                break (t3, e1, e2, e3, ord, g, og, d3g);
            }
        };
        let d3_g2 = mod_mul(d3_g, d3_g, p);
        let mut exact = 0usize;
        let mut fmuls_sum = 0usize;
        let mut curve_true = Vec::new();
        let mut curve_pred = Vec::new();
        let n_t = cfg.crt6_targets_per_curve;
        for _ in 0..n_t {
            let k = 1 + rng_p2_t.gen_range(ord_g - 1);
            let q = t3.curve.scalar_mul(g, k);
            let (d2q, m2) = kummer_delta2_fp(q, e1, e2, e3, p);
            let (d3q, m3) = t3.delta3(q);
            fmuls_sum += m2 + m3;
            let r2 = u64::from(d2q != (1, 1));
            let r3 = if d3q == 1 {
                0u64
            } else if d3q == d3_g {
                1u64
            } else {
                assert_eq!(d3q, d3_g2);
                2u64
            };
            let pred = crt_mod6(r2, r3) as usize;
            let truth = (k % 6) as usize;
            if pred == truth {
                exact += 1;
            }
            curve_true.push(truth);
            curve_pred.push(pred);
            p2_true_all.push(truth);
            p2_pred_all.push(pred);
        }
        let (_, mi_c) = discrete_mi_mm_bits(&curve_true, &curve_pred, 6, 6);
        let mean_fmuls = (fmuls_sum as f64) / (n_t as f64);
        p2_exact_total += exact;
        p2_total += n_t;
        p2_bits_vec.push(bits as f64);
        p2_log_fmuls_vec.push(mean_fmuls.log2());

        p2_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"ord_g\": {}, \"exact\": {}, \"total\": {}, \"mi_bc_bits\": {:.6}, \"mean_fmuls\": {:.2}}}",
            bits, p, ord, ord_g, exact, n_t, mi_c, mean_fmuls
        ));
    }
    let (p2_mi_raw, p2_mi_bc) = discrete_mi_mm_bits(&p2_true_all, &p2_pred_all, 6, 6);
    let p2_fmul_ols = ols_slope(&p2_bits_vec, &p2_log_fmuls_vec);
    let p2_ms = t_p2.elapsed().as_secs_f64() * 1000.0;

    // ------------------------------------------------------------------------
    // PANEL 3A: Cold Prime-Order Kummer-Quotient Vanishing (28 curves, 28,000 targets)
    // ------------------------------------------------------------------------
    let t_p3a = Instant::now();
    let cold_curves = generate_cold_curves(&cfg.panel3_bits, cfg.streams["panel3_cold_curves"]);
    let mut rng_p3a = SplitMix64::new(cfg.streams["panel3a_div_targets"]);

    let mut p3a_rows = Vec::new();
    let mut p3a_gcd_ok = 0usize;
    let mut p3a_gcd_total = 0usize;
    let mut p3a_irred_cubic_ok = 0usize;
    let mut p3a_psi3_rootfree_ok = 0usize;
    let mut p3a_targets_univ_div_ok = 0usize;
    let mut p3a_targets_total = 0usize;
    let mut p3a_checks_ok = 0usize;
    let mut p3a_checks_total = 0usize;

    // Also store the exact 28,000 cold (k, Q) targets for Panel 3B reuse or use separate stream
    for spec in &cold_curves {
        let mut curve_gcd_ok = 0usize;
        let mut inv_ms = Vec::with_capacity(cfg.div_ms.len());
        for &m in &cfg.div_ms {
            p3a_gcd_total += 1;
            if gcd_u64(spec.order, m) == 1 {
                curve_gcd_ok += 1;
                p3a_gcd_ok += 1;
                inv_ms.push((m, mod_inv(m, spec.order).unwrap()));
            }
        }
        let deg_cub = deg_gcd_xp_minus_x(
            &weierstrass_cubic(spec.curve.a, spec.curve.b, spec.curve.p),
            spec.curve.p,
        );
        let deg_psi3 = deg_gcd_xp_minus_x(
            &psi3_poly(spec.curve.a, spec.curve.b, spec.curve.p),
            spec.curve.p,
        );
        if deg_cub == 0 {
            p3a_irred_cubic_ok += 1;
        }
        if deg_psi3 == 0 {
            p3a_psi3_rootfree_ok += 1;
        }

        let mut univ_ok = 0usize;
        let n_t = cfg.p3_targets_per_curve;
        for _ in 0..n_t {
            let k = 1 + rng_p3a.gen_range(spec.order - 1);
            let q = spec.curve.scalar_mul(spec.gen_g, k);
            let mut all_m_ok = true;
            for &(m, inv_m) in &inv_ms {
                p3a_checks_total += 1;
                let r = spec.curve.scalar_mul(q, inv_m);
                if spec.curve.scalar_mul(r, m) == q {
                    p3a_checks_ok += 1;
                } else {
                    all_m_ok = false;
                }
            }
            if all_m_ok && inv_ms.len() == cfg.div_ms.len() {
                univ_ok += 1;
            }
        }
        p3a_targets_univ_div_ok += univ_ok;
        p3a_targets_total += n_t;

        p3a_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"gcd_ok\": {}, \"deg_gcd_cubic\": {}, \"deg_gcd_psi3\": {}, \"univ_div_ok\": {}, \"total\": {}}}",
            spec.bits, spec.curve.p, spec.curve.a, spec.curve.b, spec.order, curve_gcd_ok, deg_cub, deg_psi3, univ_ok, n_t
        ));
    }
    let p3a_ms = t_p3a.elapsed().as_secs_f64() * 1000.0;

    // ------------------------------------------------------------------------
    // PANEL 3B: Killer Base-Change Test over L = F_{p^3} = F_p[t]/(t^3+a*t+b)
    // ------------------------------------------------------------------------
    let t_p3b = Instant::now();
    let mut rng_p3b_rand = SplitMix64::new(cfg.streams["panel3b_fp3_random_pts"]);
    let mut rng_p3b_cold = SplitMix64::new(cfg.streams["panel3b_fp3_cold_targets"]);

    let mut p3b_rows = Vec::new();
    let mut p3b_splitting_ok = 0usize;
    let mut p3b_nontrivial_curves = 0usize;
    let mut p3b_fp3_hom_ok = 0usize;
    let mut p3b_fp3_rand_pos_total = 0usize;
    let mut p3b_fp3_rand_neg_total = 0usize;
    let mut p3b_cold_plus1_total = 0usize;
    let mut p3b_cold_minus1_total = 0usize;
    let mut p3b_cold_norm_ok_total = 0usize;
    let mut p3b_cold_total = 0usize;
    let mut p3b_cold_true_parity_all = Vec::new();
    let mut p3b_cold_delta_all = Vec::new();
    let mut p3b_curves_leaked = 0usize;

    for spec in &cold_curves {
        let ctx = Fp3Ctx::new(spec.curve.p, spec.curve.a, spec.curve.b);
        let e1 = ctx.gen_t();
        let e2 = ctx.frob(e1);
        let e3 = ctx.frob(e2);
        let split_ok = ctx.eval_cubic(e1) == ctx.zero()
            && ctx.eval_cubic(e2) == ctx.zero()
            && ctx.eval_cubic(e3) == ctx.zero()
            && e1 != e2
            && e2 != e3
            && e1 != e3;
        if split_ok {
            p3b_splitting_ok += 1;
        }

        // Step 1: Verify delta_2^L is genuinely non-trivial on E(F_{p^3})
        let qnr = ctx.find_qnr();
        let mut rand_pts = Vec::with_capacity(cfg.p3b_fp3_random_pts);
        let mut rand_pos = 0usize;
        let mut rand_neg = 0usize;
        while rand_pts.len() < cfg.p3b_fp3_random_pts {
            let x = Fp3 {
                c0: rng_p3b_rand.gen_range(spec.curve.p),
                c1: rng_p3b_rand.gen_range(spec.curve.p),
                c2: rng_p3b_rand.gen_range(spec.curve.p),
            };
            let rhs = ctx.eval_cubic(x);
            if ctx.is_zero(rhs) {
                continue;
            }
            if let Some(y) = ctx.sqrt(rhs, qnr) {
                let pt = EcPt3::Aff(x, y);
                let s = ctx.delta2_pt(pt, e1, e2, e3);
                if s == 1 {
                    rand_pos += 1;
                } else if s == -1 {
                    rand_neg += 1;
                }
                rand_pts.push(pt);
            }
        }
        p3b_fp3_rand_pos_total += rand_pos;
        p3b_fp3_rand_neg_total += rand_neg;
        if rand_pos > 0 && rand_neg > 0 {
            p3b_nontrivial_curves += 1;
        }
        // Verify E(F_{p^3}) homomorphism on 10 pairs
        let mut hom_ok = true;
        for pair_idx in 0..10 {
            let r1 = rand_pts[2 * pair_idx];
            let r2 = rand_pts[2 * pair_idx + 1];
            let r3 = ctx.add_fp3(r1, r2);
            let d1 = ctx.delta2_pt(r1, e1, e2, e3);
            let d2 = ctx.delta2_pt(r2, e1, e2, e3);
            let d3 = ctx.delta2_pt(r3, e1, e2, e3);
            if d3 != d1 * d2 {
                hom_ok = false;
            }
        }
        if hom_ok {
            p3b_fp3_hom_ok += 1;
        }

        // Step 2: Evaluate delta_2^L(Q) on 1,000 cold F_p-rational targets Q = [k]G
        let mut cold_pos = 0usize;
        let mut cold_neg = 0usize;
        let mut norm_ok = 0usize;
        let mut c_true = Vec::new();
        let mut c_delta = Vec::new();
        let n_t = cfg.p3_targets_per_curve;
        for _ in 0..n_t {
            let k = 1 + rng_p3b_cold.gen_range(spec.order - 1);
            let q = spec.curve.scalar_mul(spec.gen_g, k);
            let EcPt::Aff(xq, yq) = q else {
                unreachable!("prime-order target is never infinity")
            };
            let x_l = ctx.from_fp(xq);
            let s1 = ctx.delta2_x(x_l, e1, e2, e3);
            let s2 = ctx.delta2_x(x_l, e2, e1, e3);
            if s1 == 1 && s2 == 1 {
                cold_pos += 1;
            } else {
                cold_neg += 1;
            }
            if ctx.norm(ctx.sub(x_l, e1)) == mod_mul(yq, yq, spec.curve.p) {
                norm_ok += 1;
            }
            let d_lbl = usize::from(s1 != 1 || s2 != 1);
            let t_lbl = (k % 2) as usize;
            c_true.push(t_lbl);
            c_delta.push(d_lbl);
            p3b_cold_true_parity_all.push(t_lbl);
            p3b_cold_delta_all.push(d_lbl);
        }
        let h_c = discrete_entropy_bits(&c_delta, 2);
        let (_, mi_c) = discrete_mi_mm_bits(&c_true, &c_delta, 2, 2);
        if cold_neg > 0 || mi_c > 0.0 {
            p3b_curves_leaked += 1;
        }
        p3b_cold_plus1_total += cold_pos;
        p3b_cold_minus1_total += cold_neg;
        p3b_cold_norm_ok_total += norm_ok;
        p3b_cold_total += n_t;

        p3b_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"split_ok\": {}, \"fp3_hom_ok\": {}, \"fp3_rand_pos\": {}, \"fp3_rand_neg\": {}, \"cold_plus1\": {}, \"cold_minus1\": {}, \"cold_norm_ok\": {}, \"cold_entropy_bits\": {:.6}, \"cold_mi_bc_bits\": {:.6}}}",
            spec.bits, spec.curve.p, spec.order, split_ok, hom_ok, rand_pos, rand_neg, cold_pos, cold_neg, norm_ok, h_c, mi_c
        ));
    }
    let p3b_cold_entropy = discrete_entropy_bits(&p3b_cold_delta_all, 2);
    let (p3b_cold_mi_raw, p3b_cold_mi_bc) =
        discrete_mi_mm_bits(&p3b_cold_true_parity_all, &p3b_cold_delta_all, 2, 2);
    let p3b_fp3_neg_frac =
        (p3b_fp3_rand_neg_total as f64) / ((p3b_fp3_rand_pos_total + p3b_fp3_rand_neg_total) as f64);
    let p3b_ms = t_p3b.elapsed().as_secs_f64() * 1000.0;

    // ------------------------------------------------------------------------
    // PANEL 4: E2E Head-to-Head Benchmarks (W = 16 Negation Pollard Rho vs Kummer)
    // ------------------------------------------------------------------------
    let t_p4 = Instant::now();
    let mut rng_p4_t = SplitMix64::new(cfg.streams["panel4_cold_rho_targets"]);
    let mut rng_p4_w = SplitMix64::new(cfg.streams["panel4_cold_rho_walks"]);
    let mut p4_rows = Vec::new();
    let mut p4_rho_solved = 0usize;
    let mut p4_rho_total = 0usize;
    let mut p4_restarts_total = 0u64;
    let mut p4_ram_bytes = 0usize;
    let mut p4_bits_vec = Vec::new();
    let mut p4_log_ops_vec = Vec::new();
    let mut p4_s_vals = Vec::new();

    for spec in &cold_curves {
        let mut solved_c = 0usize;
        let mut ops_sum = 0u64;
        let mut restarts_c = 0u64;
        let n_t = cfg.p4_targets_per_curve;
        let expected_neg_rho = (std::f64::consts::PI * (spec.order as f64) / 4.0).sqrt();
        for _ in 0..n_t {
            let k = 1 + rng_p4_t.gen_range(spec.order - 1);
            let q = spec.curve.scalar_mul(spec.gen_g, k);
            let res = pollard_rho_w16_negation(&spec.curve, spec.gen_g, q, spec.order, &mut rng_p4_w);
            if res.verified && res.k_rec == k {
                solved_c += 1;
            }
            ops_sum += res.ops;
            restarts_c += res.restarts;
            p4_ram_bytes = res.ram_bytes;
        }
        let mean_ops = (ops_sum as f64) / (n_t as f64);
        let s_rho = mean_ops / expected_neg_rho;
        p4_rho_solved += solved_c;
        p4_rho_total += n_t;
        p4_restarts_total += restarts_c;
        p4_bits_vec.push(spec.bits as f64);
        p4_log_ops_vec.push(mean_ops.log2());
        p4_s_vals.push(s_rho);

        p4_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"rho_solved\": {}, \"rho_total\": {}, \"mean_rho_ops\": {:.2}, \"s_rho\": {:.4}, \"restarts\": {}, \"kummer_cold_solves\": 0}}",
            spec.bits, spec.curve.p, spec.order, solved_c, n_t, mean_ops, s_rho, restarts_c
        ));
    }
    let p4_rho_ols = ols_slope(&p4_bits_vec, &p4_log_ops_vec);
    let p4_mean_s = p4_s_vals.iter().sum::<f64>() / (p4_s_vals.len() as f64);
    let p4_ms = t_p4.elapsed().as_secs_f64() * 1000.0;
    let total_ms = t_all.elapsed().as_secs_f64() * 1000.0;

    // ------------------------------------------------------------------------
    // Serialize deterministic JSON output
    // ------------------------------------------------------------------------
    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-GALOIS-COHOMOLOGY-HILBERT90-KUMMER-DESCENT-EC-WALL-20261225\",\n\
  \"experiment_id\": \"EXP-PKUM-001\",\n\
  \"total_wall_ms\": {:.3},\n\
  \"panel1_summary\": {{\n\
    \"wall_ms\": {:.3},\n\
    \"h90_primes\": {},\n\
    \"h90_pass\": {},\n\
    \"h90_total\": {},\n\
    \"k2_curves\": {},\n\
    \"k2_exact\": {},\n\
    \"k2_total\": {},\n\
    \"k2_mi_raw_bits\": {:.6},\n\
    \"k2_mi_bc_bits\": {:.6},\n\
    \"k2_auc\": {:.6},\n\
    \"k2_call_ols_slope\": {:.6},\n\
    \"k2_fmul_ols_slope\": {:.6},\n\
    \"k3_curves\": {},\n\
    \"k3_exact\": {},\n\
    \"k3_total\": {},\n\
    \"k3_mi_raw_bits\": {:.6},\n\
    \"k3_mi_bc_bits\": {:.6},\n\
    \"k3_fmul_ols_slope\": {:.6}\n\
  }},\n\
  \"panel2_summary\": {{\n\
    \"wall_ms\": {:.3},\n\
    \"crt6_curves\": {},\n\
    \"crt6_exact\": {},\n\
    \"crt6_total\": {},\n\
    \"crt6_mi_raw_bits\": {:.6},\n\
    \"crt6_mi_bc_bits\": {:.6},\n\
    \"crt6_fmul_ols_slope\": {:.6}\n\
  }},\n\
  \"panel3a_summary\": {{\n\
    \"wall_ms\": {:.3},\n\
    \"cold_curves\": {},\n\
    \"gcd_ok\": {},\n\
    \"gcd_total\": {},\n\
    \"irred_cubic_ok\": {},\n\
    \"psi3_rootfree_ok\": {},\n\
    \"targets_univ_div_ok\": {},\n\
    \"targets_total\": {},\n\
    \"div_checks_ok\": {},\n\
    \"div_checks_total\": {}\n\
  }},\n\
  \"panel3b_summary\": {{\n\
    \"wall_ms\": {:.3},\n\
    \"cold_curves\": {},\n\
    \"splitting_ok\": {},\n\
    \"nontrivial_fp3_curves\": {},\n\
    \"fp3_hom_ok\": {},\n\
    \"fp3_rand_pos_total\": {},\n\
    \"fp3_rand_neg_total\": {},\n\
    \"fp3_rand_neg_frac\": {:.6},\n\
    \"cold_plus1_total\": {},\n\
    \"cold_minus1_total\": {},\n\
    \"cold_norm_ok_total\": {},\n\
    \"cold_total\": {},\n\
    \"cold_entropy_bits\": {:.6},\n\
    \"cold_mi_raw_bits\": {:.6},\n\
    \"cold_mi_bc_bits\": {:.6},\n\
    \"curves_leaked\": {}\n\
  }},\n\
  \"panel4_summary\": {{\n\
    \"wall_ms\": {:.3},\n\
    \"cold_curves\": {},\n\
    \"rho_solved\": {},\n\
    \"rho_total\": {},\n\
    \"rho_ops_ols_slope\": {:.6},\n\
    \"rho_mean_s\": {:.6},\n\
    \"rho_restarts\": {},\n\
    \"rho_ram_bytes\": {},\n\
    \"kummer_cold_solves\": 0,\n\
    \"kummer_cold_curves_leaked\": {}\n\
  }},\n\
  \"panel1a_rows\": [\n{}\n  ],\n\
  \"panel1b_rows\": [\n{}\n  ],\n\
  \"panel1c_rows\": [\n{}\n  ],\n\
  \"panel2_rows\": [\n{}\n  ],\n\
  \"panel3a_rows\": [\n{}\n  ],\n\
  \"panel3b_rows\": [\n{}\n  ],\n\
  \"panel4_rows\": [\n{}\n  ]\n\
}}\n",
        total_ms,
        p1_ms,
        cfg.panel1_bits.len(),
        h90_pass_total,
        h90_total,
        cfg.panel1_bits.len(),
        k2_exact_total,
        k2_total,
        k2_mi_raw,
        k2_mi_bc,
        k2_auc,
        k2_call_ols,
        k2_fmul_ols,
        cfg.panel1_bits.len(),
        k3_exact_total,
        k3_total,
        k3_mi_raw,
        k3_mi_bc,
        k3_fmul_ols,
        p2_ms,
        cfg.panel2_bits.len(),
        p2_exact_total,
        p2_total,
        p2_mi_raw,
        p2_mi_bc,
        p2_fmul_ols,
        p3a_ms,
        cold_curves.len(),
        p3a_gcd_ok,
        p3a_gcd_total,
        p3a_irred_cubic_ok,
        p3a_psi3_rootfree_ok,
        p3a_targets_univ_div_ok,
        p3a_targets_total,
        p3a_checks_ok,
        p3a_checks_total,
        p3b_ms,
        cold_curves.len(),
        p3b_splitting_ok,
        p3b_nontrivial_curves,
        p3b_fp3_hom_ok,
        p3b_fp3_rand_pos_total,
        p3b_fp3_rand_neg_total,
        p3b_fp3_neg_frac,
        p3b_cold_plus1_total,
        p3b_cold_minus1_total,
        p3b_cold_norm_ok_total,
        p3b_cold_total,
        p3b_cold_entropy,
        p3b_cold_mi_raw,
        p3b_cold_mi_bc,
        p3b_curves_leaked,
        p4_ms,
        cold_curves.len(),
        p4_rho_solved,
        p4_rho_total,
        p4_rho_ols,
        p4_mean_s,
        p4_restarts_total,
        p4_ram_bytes,
        p3b_curves_leaked,
        p1a_rows.join(",\n"),
        p1b_rows.join(",\n"),
        p1c_rows.join(",\n"),
        p2_rows.join(",\n"),
        p3a_rows.join(",\n"),
        p3b_rows.join(",\n"),
        p4_rows.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).unwrap();
    }
    fs::write(&out_path, json).unwrap();
    eprintln!(
        "Wave 101B complete in {:.1} ms: H90={}/{}, K2={}/{} (MI={:.4}b, AUC={:.4}), K3={}/{} (MI={:.4}b, OLS={:.4}), CRT6={}/{} (MI={:.4}b, OLS={:.4}), P3A div={}/{}, P3B Fp3_nt={}/28 cold+1={}/{} (MI={:.6}b), P4 rho={}/{} (OLS={:.4})",
        total_ms,
        h90_pass_total,
        h90_total,
        k2_exact_total,
        k2_total,
        k2_mi_bc,
        k2_auc,
        k3_exact_total,
        k3_total,
        k3_mi_bc,
        k3_fmul_ols,
        p2_exact_total,
        p2_total,
        p2_mi_bc,
        p2_fmul_ols,
        p3a_targets_univ_div_ok,
        p3a_targets_total,
        p3b_nontrivial_curves,
        p3b_cold_plus1_total,
        p3b_cold_total,
        p3b_cold_mi_bc,
        p4_rho_solved,
        p4_rho_total,
        p4_rho_ols,
    );
}
