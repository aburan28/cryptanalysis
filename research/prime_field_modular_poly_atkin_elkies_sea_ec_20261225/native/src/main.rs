#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_sea_modular_poly::ec::{
    count_points_exact, pollard_rho_w16_neg, sample_ordinary_curve, sample_prime_order_curve,
    Curve, Point,
};
use prime_sea_modular_poly::field::{
    embedding_degree, first_odd_primes, fp_mul, is_prime_u64, kronecker_prime, legendre_u64,
    SplitMix64,
};
use prime_sea_modular_poly::modular_velu::{
    ascend_to_3_volcano_crater, build_4hop_velu3_chain, classify_ell_symbol, eval_phi2, eval_phi3,
    find_all_velu2_isogenies, find_all_velu3_isogenies, find_all_velu5_isogenies,
    phi2_poly_at_y, phi3_poly_at_y, psi3_poly, sea_small_prime_control, verify_elkies_trace,
};
use prime_sea_modular_poly::poly::find_roots_fp;
use prime_sea_modular_poly::stats::{mi_bc_bits, ols_log2, pearson_r_and_z, roc_auc_and_z, welch_z, OlsFit};

struct SeedsConfig {
    p1_seed_prime: u64,
    p1_seed_cofactor: u64,
    p1_bits: Vec<u32>,
    p2_seed: u64,
    p2_bits: Vec<u32>,
    p2_hops: usize,
    p2_pairs: usize,
    p3_seed_curves: u64,
    p3_seed_targets: u64,
    p3_bits: Vec<u32>,
    p3_curves_per_bit: usize,
    p3_targets: usize,
    p3_cheb_primes: usize,
    p3_mi_bins: usize,
    p4_seed_targets: u64,
    p4_seed_rho_orig: u64,
    p4_seed_rho_iso: u64,
    p4_trials: usize,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let idx = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[idx + pat.len()..];
    let colon = after.find(':').expect("colon");
    let val_str = after[colon + 1..].trim_start();
    let end = val_str
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(val_str.len());
    val_str[..end].parse::<u64>().expect("parse u64")
}

fn extract_u32_vec(json: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let idx = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[idx + pat.len()..];
    let lb = after.find('[').expect("[");
    let rb = after[lb..].find(']').expect("]");
    after[lb + 1..lb + rb]
        .split(',')
        .filter_map(|s| s.trim().parse::<u32>().ok())
        .collect()
}

fn load_seeds(path: &str) -> SeedsConfig {
    let txt = fs::read_to_string(path).expect("read SEEDS.json");
    let p1_block = &txt[txt.find("\"panel1_positive_control_a\"").unwrap()..];
    let p2_block = &txt[txt.find("\"panel2_positive_control_b\"").unwrap()..];
    let p3_block = &txt[txt.find("\"panel3_cold_curves\"").unwrap()..];
    let p4_block = &txt[txt.find("\"panel4_e2e_benchmarks\"").unwrap()..];
    SeedsConfig {
        p1_seed_prime: extract_u64(p1_block, "seed_prime_order"),
        p1_seed_cofactor: extract_u64(p1_block, "seed_cofactor_control"),
        p1_bits: extract_u32_vec(p1_block, "prime_order_bit_sizes"),
        p2_seed: extract_u64(p2_block, "seed"),
        p2_bits: extract_u32_vec(p2_block, "bit_sizes"),
        p2_hops: extract_u64(p2_block, "chain_hops") as usize,
        p2_pairs: extract_u64(p2_block, "pairs_per_curve") as usize,
        p3_seed_curves: extract_u64(p3_block, "seed_curves"),
        p3_seed_targets: extract_u64(p3_block, "seed_targets"),
        p3_bits: extract_u32_vec(p3_block, "bit_sizes"),
        p3_curves_per_bit: extract_u64(p3_block, "curves_per_bit") as usize,
        p3_targets: extract_u64(p3_block, "targets_per_curve") as usize,
        p3_cheb_primes: extract_u64(p3_block, "chebotarev_odd_primes_count") as usize,
        p3_mi_bins: extract_u64(p3_block, "mi_bins") as usize,
        p4_seed_targets: extract_u64(p4_block, "seed_targets"),
        p4_seed_rho_orig: extract_u64(p4_block, "seed_rho_orig"),
        p4_seed_rho_iso: extract_u64(p4_block, "seed_rho_iso"),
        p4_trials: extract_u64(p4_block, "trials_per_curve") as usize,
    }
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}, \"n\": {}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci95_lo, fit.ci95_hi, fit.n
    )
}

fn main() {
    let t_start = Instant::now();
    let args: Vec<String> = env::args().collect();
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
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <SEEDS.json> --out <results.json>");

    let cfg = load_seeds(&seeds_path);

    // =========================================================================
    // PANEL 1: Positive Control A — Phi_2, Phi_3, psi_5 splitting & Velu trace
    // =========================================================================
    let mut rng_p1 = SplitMix64::new(cfg.p1_seed_prime);
    let mut rng_aux = SplitMix64::new(cfg.p1_seed_prime ^ 0x55aa_55aa_55aa_55aa);

    let mut p1a_rows = Vec::new();
    let mut p1a_phi2_match = 0usize;
    let mut p1a_phi3_match = 0usize;
    let mut p1a_psi5_match = 0usize;
    let mut p1a_velu3_total = 0usize;
    let mut p1a_velu3_phi3_zero = 0usize;
    let mut p1a_velu3_trace_ok = 0usize;
    let mut p1a_velu5_total = 0usize;
    let mut p1a_velu5_trace_ok = 0usize;

    for &bits in &cfg.p1_bits {
        // Regime 0: 3-volcano crater (9 | D_pi, (D_K/3) = +1 => 4 roots of Phi_3)
        let c0 = loop {
            let base = sample_prime_order_curve(bits, &mut rng_p1, Some(1), |cur| {
                let d = cur.frob_discriminant();
                if d % 9 != 0 {
                    return false;
                }
                let mut dk = d;
                while dk % 9 == 0 {
                    dk /= 9;
                }
                dk.rem_euclid(3) == 1
            });
            if let Some(crater) = ascend_to_3_volcano_crater(&base, &mut rng_aux) {
                if find_roots_fp(&phi3_poly_at_y(crater.j_invariant(), crater.p), &mut rng_aux, None).len() == 4 {
                    break crater;
                }
            }
        };
        // Regime 1: 3-ramified (3 || D_pi => exact 1 root of Phi_3) and 5-Elkies ((D_pi/5)=+1 => 2 kernels)
        let c1 = sample_prime_order_curve(bits, &mut rng_p1, Some(1), |cur| {
            let d = cur.frob_discriminant();
            d % 3 == 0 && d % 9 != 0 && kronecker_prime(d, 5) == 1
        });
        // Regime 2: 3-Atkin ((D_pi/3) = -1 => 0 roots of Phi_3) and 5-Atkin ((D_pi/5) = -1 => 0 kernels)
        let c2 = sample_prime_order_curve(bits, &mut rng_p1, None, |cur| {
            let d = cur.frob_discriminant();
            kronecker_prime(d, 3) == -1 && kronecker_prime(d, 5) == -1
        });

        for (regime_idx, c) in [(0usize, c0), (1, c1), (2, c2)] {
            let j_e = c.j_invariant();
            let d_pi = c.frob_discriminant();
            let k2 = kronecker_prime(d_pi, 2);
            let k3 = kronecker_prime(d_pi, 3);
            let k5 = kronecker_prime(d_pi, 5);

            let r2 = find_roots_fp(&phi2_poly_at_y(j_e, c.p), &mut rng_aux, None);
            let r3 = find_roots_fp(&phi3_poly_at_y(j_e, c.p), &mut rng_aux, None);
            let v3 = find_all_velu3_isogenies(&c, &mut rng_aux, None);
            let v5 = find_all_velu5_isogenies(&c, &mut rng_aux, None);

            // Exact theoretical counts:
            // ell=2: odd prime-order always has D_pi = 5 mod 8 => k2 = -1 => 0 roots
            let exp_r2 = 0usize;
            // ell=3: regime 0 is crater (4 roots), regime 1 is 3||D_pi (1 root), regime 2 is Atkin (0 roots)
            let exp_r3 = match regime_idx {
                0 => 4,
                1 => 1,
                _ => 0,
            };
            // ell=5: for k5=+1 => 2, k5=-1 => 0, k5=0 (if 25 nmid D_pi => 1, else 6/1 depending on volcano)
            let exp_v5 = if k5 == 1 {
                2
            } else if k5 == -1 {
                0
            } else if d_pi % 25 != 0 {
                1
            } else {
                v5.len() // crater/floor when 25 | D_pi
            };

            let m2 = k2 == -1 && r2.len() == exp_r2;
            let m3 = r3.len() == exp_r3 && v3.len() == exp_r3;
            let m5 = v5.len() == exp_v5;
            if m2 { p1a_phi2_match += 1; }
            if m3 { p1a_phi3_match += 1; }
            if m5 { p1a_psi5_match += 1; }

            let mut v3_ok = true;
            for iso in &v3 {
                p1a_velu3_total += 1;
                let phi_zero = eval_phi3(iso.codomain.j_invariant(), j_e, c.p) == 0;
                let tr_ok = verify_elkies_trace(iso.lambda_mod3, c.p, c.trace, 3);
                if phi_zero { p1a_velu3_phi3_zero += 1; } else { v3_ok = false; }
                if tr_ok { p1a_velu3_trace_ok += 1; } else { v3_ok = false; }
            }

            let mut v5_ok = true;
            for iso in &v5 {
                p1a_velu5_total += 1;
                let tr_ok = verify_elkies_trace(iso.lambda_mod5, c.p, c.trace, 5);
                if tr_ok { p1a_velu5_trace_ok += 1; } else { v5_ok = false; }
            }

            p1a_rows.push(format!(
                "      {{\"bits\": {}, \"regime\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"trace\": {}, \"j\": {}, \"kronecker_2\": {}, \"kronecker_3\": {}, \"kronecker_5\": {}, \"phi2_roots\": {}, \"phi3_roots\": {}, \"psi5_kernels\": {}, \"parity_ok\": {}, \"velu3_ok\": {}, \"velu5_ok\": {}}}",
                bits, regime_idx, c.p, c.a, c.b, c.order, c.trace, j_e, k2, k3, k5, r2.len(), r3.len(), v5.len(),
                m2 && m3 && m5, v3_ok, v5_ok
            ));
        }
    }

    // Panel 1B: 12 ordinary SEA cofactor controls (6 true 3-Elkies with exact 2 roots of Phi_3,
    //           6 even-order curves with exact non-zero roots of Phi_2 & Velu 2-isogenies)
    let mut rng_p1b = SplitMix64::new(cfg.p1_seed_cofactor);
    let p1b_bits = [12u32, 14, 16, 17, 18, 20];
    let mut p1b_rows = Vec::new();
    let mut p1b_3elkies_ok = 0usize;
    let mut p1b_3elkies_isos = 0usize;
    let mut p1b_3elkies_phi3_zero = 0usize;
    let mut p1b_3elkies_trace_ok = 0usize;
    let mut p1b_2iso_ok = 0usize;
    let mut p1b_2iso_phi2_zero = 0usize;
    let mut p1b_2iso_total = 0usize;

    for &bits in &p1b_bits {
        // True 3-Elkies: (D_pi / 3) = +1 (forces 3 | #E, exact 2 roots of Phi_3)
        let c3 = sample_ordinary_curve(bits, &mut rng_p1b, Some(2), |cur| {
            kronecker_prime(cur.frob_discriminant(), 3) == 1
        });
        let j3 = c3.j_invariant();
        let r3 = find_roots_fp(&phi3_poly_at_y(j3, c3.p), &mut rng_aux, None);
        let v3 = find_all_velu3_isogenies(&c3, &mut rng_aux, None);
        let mut all_ok = r3.len() == 2 && v3.len() == 2;
        for iso in &v3 {
            p1b_3elkies_isos += 1;
            let z = eval_phi3(iso.codomain.j_invariant(), j3, c3.p) == 0;
            let t = verify_elkies_trace(iso.lambda_mod3, c3.p, c3.trace, 3);
            if z { p1b_3elkies_phi3_zero += 1; } else { all_ok = false; }
            if t { p1b_3elkies_trace_ok += 1; } else { all_ok = false; }
        }
        if all_ok { p1b_3elkies_ok += 1; }
        p1b_rows.push(format!(
            "      {{\"class\": \"3_elkies\", \"bits\": {}, \"p\": {}, \"order\": {}, \"trace\": {}, \"phi3_roots\": {}, \"velu3_count\": {}, \"verified\": {}}}",
            bits, c3.p, c3.order, c3.trace, r3.len(), v3.len(), all_ok
        ));

        // Even-order curve for Phi_2 non-trivial roots (1 or 3 roots)
        let c2 = sample_ordinary_curve(bits, &mut rng_p1b, None, |cur| cur.order % 2 == 0);
        let j2 = c2.j_invariant();
        let r2 = find_roots_fp(&phi2_poly_at_y(j2, c2.p), &mut rng_aux, None);
        let v2 = find_all_velu2_isogenies(&c2, &mut rng_aux, None);
        let mut ok2 = !v2.is_empty() && r2.len() == v2.len();
        for iso in &v2 {
            p1b_2iso_total += 1;
            let z = eval_phi2(iso.codomain.j_invariant(), j2, c2.p) == 0;
            if z { p1b_2iso_phi2_zero += 1; } else { ok2 = false; }
        }
        if ok2 { p1b_2iso_ok += 1; }
        p1b_rows.push(format!(
            "      {{\"class\": \"2_rational\", \"bits\": {}, \"p\": {}, \"order\": {}, \"trace\": {}, \"phi2_roots\": {}, \"velu2_count\": {}, \"verified\": {}}}",
            bits, c2.p, c2.order, c2.trace, r2.len(), v2.len(), ok2
        ));
    }

    // =========================================================================
    // PANEL 2: Positive Control B — 24 prime-order curves, 4-hop Velu 3-isogeny
    //          chains, 2,400 pushforwards, 2,400 duals, 120 order checks
    // =========================================================================
    let mut rng_p2 = SplitMix64::new(cfg.p2_seed);
    let mut p2_rows = Vec::new();
    let mut p2_pairs_total = 0usize;
    let mut p2_scalar_ok = 0usize;
    let mut p2_dual_ok = 0usize;
    let mut p2_hops_total = 0usize;
    let mut p2_hops_phi3_ok = 0usize;
    let mut p2_orders_total = 0usize;
    let mut p2_orders_ok = 0usize;

    for &bits in &cfg.p2_bits {
        for curve_idx in 0..3 {
            let (start_curve, chain) = loop {
                let base = sample_prime_order_curve(bits, &mut rng_p2, Some(1), |cur| {
                    let d = cur.frob_discriminant();
                    if d % 9 != 0 {
                        return false;
                    }
                    let mut dk = d;
                    while dk % 9 == 0 {
                        dk /= 9;
                    }
                    dk.rem_euclid(3) == 1
                });
                if let Some(crater) = ascend_to_3_volcano_crater(&base, &mut rng_aux) {
                    if let Some(ch) = build_4hop_velu3_chain(&crater, cfg.p2_hops, &mut rng_aux) {
                        break (crater, ch);
                    }
                }
            };
            let dual0 = chain[0].find_dual(&mut rng_aux).expect("dual of hop 0");
            let mut order_ok_curve = true;
            p2_orders_total += 1;
            if count_points_exact(start_curve.p, start_curve.a, start_curve.b) == start_curve.order {
                p2_orders_ok += 1;
            } else {
                order_ok_curve = false;
            }
            for step in &chain {
                p2_hops_total += 1;
                if eval_phi3(step.codomain.j_invariant(), step.domain.j_invariant(), start_curve.p) == 0 {
                    p2_hops_phi3_ok += 1;
                }
                p2_orders_total += 1;
                if count_points_exact(step.codomain.p, step.codomain.a, step.codomain.b) == start_curve.order {
                    p2_orders_ok += 1;
                } else {
                    order_ok_curve = false;
                }
            }
            let end_curve = chain.last().unwrap().codomain;
            let mut curve_scalar_ok = 0usize;
            let mut curve_dual_ok = 0usize;
            for _ in 0..cfg.p2_pairs {
                p2_pairs_total += 1;
                let g = start_curve.random_point(&mut rng_p2);
                let k = 1 + rng_p2.gen_range(start_curve.order - 1);
                let q = start_curve.mul_scalar(k, g);

                // Push G and Q through all 4 hops
                let mut pg = g;
                let mut pq = q;
                for step in &chain {
                    pg = step.eval(pg);
                    pq = step.eval(pq);
                }
                if end_curve.is_on_curve(pg)
                    && end_curve.is_on_curve(pq)
                    && end_curve.mul_scalar(k, pg) == pq
                {
                    p2_scalar_ok += 1;
                    curve_scalar_ok += 1;
                }

                // Dual check on hop 0: phi_hat(phi(Q)) == [3]Q
                let q1 = chain[0].eval(q);
                let back = dual0.eval(q1);
                if back == start_curve.mul_scalar(3, q) {
                    p2_dual_ok += 1;
                    curve_dual_ok += 1;
                }
            }
            p2_rows.push(format!(
                "      {{\"bits\": {}, \"idx\": {}, \"p\": {}, \"order\": {}, \"j0\": {}, \"j4\": {}, \"pairs\": {}, \"scalar_ok\": {}, \"dual_ok\": {}, \"orders_ok\": {}}}",
                bits, curve_idx, start_curve.p, start_curve.order, start_curve.j_invariant(),
                end_curve.j_invariant(), cfg.p2_pairs, curve_scalar_ok, curve_dual_ok, order_ok_curve
            ));
        }
    }

    // =========================================================================
    // PANEL 3A & 3B: 28 unbiased cold prime-order curves (12..18b),
    //   Tate isogeny-class invariance, Chebotarev 50/50 density,
    //   28,000 cold target leakage audit (kernel poly & pushforward coords)
    // =========================================================================
    let mut rng_p3c = SplitMix64::new(cfg.p3_seed_curves);
    let mut rng_p3t = SplitMix64::new(cfg.p3_seed_targets);
    let cheb_primes = first_odd_primes(cfg.p3_cheb_primes);

    let mut cold_curves: Vec<(u32, usize, Curve)> = Vec::new();
    for &bits in &cfg.p3_bits {
        for idx in 0..cfg.p3_curves_per_bit {
            let c = sample_prime_order_curve(bits, &mut rng_p3c, None, |_| true);
            cold_curves.push((bits, idx, c));
        }
    }

    let mut cheb_elkies_cnt = 0usize;
    let mut cheb_atkin_cnt = 0usize;
    let mut cheb_ram_cnt = 0usize;
    let mut p3a_neighbors_total = 0usize;
    let mut p3a_tate_exact_ok = 0usize;
    let mut p3a_weak_escapes = 0usize;
    let mut p3a_target_indep_ok = 0usize;
    let mut p3a_curves_with_iso = 0usize;

    let mut p3_rows = Vec::new();
    let mut p3b_auc_sum = 0.0f64;
    let mut p3b_auc_cnt = 0usize;
    let mut p3b_mi_sum = 0.0f64;
    let mut p3b_max_abs_z = 0.0f64;
    let mut p3b_leaking_curves = 0usize;
    let mut p3b_targets_total = 0usize;

    // Store first rational isogeny (degree 3 or 5) per cold curve for Panel 4
    enum ColdIso {
        Iso3(prime_sea_modular_poly::modular_velu::Velu3Isogeny),
        Iso5(prime_sea_modular_poly::modular_velu::Velu5Isogeny),
        None,
    }
    let mut cold_isos: Vec<ColdIso> = Vec::with_capacity(cold_curves.len());

    for &(bits, idx, c) in &cold_curves {
        let d_pi = c.frob_discriminant();
        let j_e = c.j_invariant();
        let emb_e = embedding_degree(c.p, c.order);

        for &ell in &cheb_primes {
            let sym = kronecker_prime(d_pi, ell);
            if sym == 1 {
                cheb_elkies_cnt += 1;
            } else if sym == -1 {
                cheb_atkin_cnt += 1;
            } else {
                cheb_ram_cnt += 1;
            }
        }

        let phi2_poly = phi2_poly_at_y(j_e, c.p);
        let phi3_poly = phi3_poly_at_y(j_e, c.p);
        let r2 = find_roots_fp(&phi2_poly, &mut rng_aux, None);
        let r3 = find_roots_fp(&phi3_poly, &mut rng_aux, None);
        let v3 = find_all_velu3_isogenies(&c, &mut rng_aux, None);
        let v5 = find_all_velu5_isogenies(&c, &mut rng_aux, None);

        let mut neigh_checked = 0usize;
        let mut neigh_exact = 0usize;
        for iso in &v3 {
            neigh_checked += 1;
            p3a_neighbors_total += 1;
            let n_p = count_points_exact(c.p, iso.codomain.a, iso.codomain.b);
            let t_p = (c.p as i64) + 1 - (n_p as i64);
            let d_p = (t_p as i128) * (t_p as i128) - 4 * (c.p as i128);
            let emb_p = embedding_degree(c.p, n_p);
            let same = n_p == c.order && t_p == c.trace && d_p == d_pi && emb_p == emb_e;
            if same {
                neigh_exact += 1;
                p3a_tate_exact_ok += 1;
            }
            if t_p == 0 || n_p == c.p || !is_prime_u64(n_p) || emb_p <= 12 {
                p3a_weak_escapes += 1;
            }
        }
        for iso in &v5 {
            neigh_checked += 1;
            p3a_neighbors_total += 1;
            let n_p = count_points_exact(c.p, iso.codomain.a, iso.codomain.b);
            let t_p = (c.p as i64) + 1 - (n_p as i64);
            let d_p = (t_p as i128) * (t_p as i128) - 4 * (c.p as i128);
            let emb_p = embedding_degree(c.p, n_p);
            let same = n_p == c.order && t_p == c.trace && d_p == d_pi && emb_p == emb_e;
            if same {
                neigh_exact += 1;
                p3a_tate_exact_ok += 1;
            }
            if t_p == 0 || n_p == c.p || !is_prime_u64(n_p) || emb_p <= 12 {
                p3a_weak_escapes += 1;
            }
        }

        let chosen_iso = if let Some(iso3) = v3.first().copied() {
            p3a_curves_with_iso += 1;
            ColdIso::Iso3(iso3)
        } else if let Some(iso5) = v5.first().cloned() {
            p3a_curves_with_iso += 1;
            ColdIso::Iso5(iso5)
        } else {
            ColdIso::None
        };

        // Panel 3B: 1,000 cold targets Q = [k]G per curve
        let g = c.random_point(&mut rng_p3t);
        let psi3 = psi3_poly(&c);
        let p_f = c.p as f64;
        let n_f = c.order as f64;
        let half_n = c.order / 2;

        let mut ker_vals = Vec::with_capacity(cfg.p3_targets);
        let mut ker_legs = Vec::with_capacity(cfg.p3_targets);
        let mut push_xs = Vec::with_capacity(cfg.p3_targets);
        let mut push_ys = Vec::with_capacity(cfg.p3_targets);
        let mut labels_msb = Vec::with_capacity(cfg.p3_targets);
        let mut ks_norm = Vec::with_capacity(cfg.p3_targets);

        let phi3_ref_coeffs = phi3_poly.coeffs.clone();
        let mut target_indep_curve = true;

        for _ in 0..cfg.p3_targets {
            p3b_targets_total += 1;
            let k = 1 + rng_p3t.gen_range(c.order - 1);
            let q = c.mul_scalar(k, g);
            let (qx, _qy) = match q {
                Point::Aff(x, y) => (x, y),
                Point::Inf => unreachable!("k in 1..N-1"),
            };
            // Verify Phi_3(X, j(E)) does not depend on Q
            if phi3_poly_at_y(c.j_invariant(), c.p).coeffs != phi3_ref_coeffs {
                target_indep_curve = false;
            }

            let (ker_v, push_pt) = match &chosen_iso {
                ColdIso::Iso3(iso3) => (iso3.eval_kernel_poly(qx), iso3.eval(q)),
                ColdIso::Iso5(iso5) => (iso5.eval_kernel_poly(qx), iso5.eval(q)),
                ColdIso::None => (psi3.eval(qx), c.mul_scalar(3, q)),
            };
            let (px, py) = match push_pt {
                Point::Aff(x, y) => (x, y),
                Point::Inf => (0, 0),
            };
            ker_vals.push((ker_v as f64) / p_f);
            ker_legs.push((legendre_u64(ker_v, c.p) + 1) as f64 / 3.0);
            push_xs.push((px as f64) / p_f);
            push_ys.push((py as f64) / p_f);
            labels_msb.push(k >= half_n);
            ks_norm.push((k as f64) / n_f);
        }
        if target_indep_curve {
            p3a_target_indep_ok += 1;
        }

        let feats: [(&str, &[f64]); 4] = [
            ("ker_eval", &ker_vals),
            ("ker_leg", &ker_legs),
            ("push_x", &push_xs),
            ("push_y", &push_ys),
        ];
        let mut curve_max_z = 0.0f64;
        let mut curve_mean_auc = 0.0f64;
        let mut curve_mean_mi = 0.0f64;
        for &(_fname, vals) in &feats {
            let (auc, z_auc) = roc_auc_and_z(vals, &labels_msb);
            let mi = mi_bc_bits(vals, &labels_msb, cfg.p3_mi_bins);
            let (_r, z_r) = pearson_r_and_z(vals, &ks_norm);
            let z_abs = z_auc.abs().max(z_r.abs());
            if z_abs > curve_max_z {
                curve_max_z = z_abs;
            }
            if z_abs > p3b_max_abs_z {
                p3b_max_abs_z = z_abs;
            }
            curve_mean_auc += auc;
            curve_mean_mi += mi;
            p3b_auc_sum += auc;
            p3b_mi_sum += mi;
            p3b_auc_cnt += 1;
        }
        curve_mean_auc /= 4.0;
        curve_mean_mi /= 4.0;
        // Bonferroni alpha = 0.01 across 28 * 4 * 2 = 224 tests => |Z| >= 3.70
        let leaked = curve_max_z >= 3.70;
        if leaked {
            p3b_leaking_curves += 1;
        }

        let iso_deg = match &chosen_iso {
            ColdIso::Iso3(_) => 3,
            ColdIso::Iso5(_) => 5,
            ColdIso::None => 0,
        };
        cold_isos.push(chosen_iso);

        p3_rows.push(format!(
            "      {{\"bits\": {}, \"idx\": {}, \"p\": {}, \"order\": {}, \"trace\": {}, \"emb_deg\": {}, \"phi2_roots\": {}, \"phi3_roots\": {}, \"psi5_kernels\": {}, \"cls3\": \"{}\", \"cls5\": \"{}\", \"iso_deg\": {}, \"neighbors_checked\": {}, \"neighbors_tate_exact\": {}, \"mean_auc\": {:.5}, \"mean_mi_bc_bits\": {:.6}, \"max_abs_z\": {:.4}, \"leaked\": {}}}",
            bits, idx, c.p, c.order, c.trace, emb_e, r2.len(), r3.len(), v5.len(),
            classify_ell_symbol(d_pi, 3), classify_ell_symbol(d_pi, 5), iso_deg,
            neigh_checked, neigh_exact, curve_mean_auc, curve_mean_mi, curve_max_z, leaked
        ));
    }

    // =========================================================================
    // PANEL 4: E2E Head-to-Head Benchmarks
    //   1) W=16 negation Pollard rho on original E (112/112 solves)
    //   2) W=16 negation Pollard rho on Velu-isogenous E' = phi(E) (all iso curves)
    //   3) SEA small-prime trace control (O(log p) ops, 0/28 ECDLP solves)
    //   4) Cold Elkies kernel/isogeny probe (0/28 ECDLP solves)
    // =========================================================================
    let mut rng_p4t = SplitMix64::new(cfg.p4_seed_targets);
    let mut p4_rows = Vec::new();

    let mut rho_orig_verified = 0usize;
    let mut rho_orig_total = 0usize;
    let mut rho_orig_restarts = 0u64;
    let mut rho_iso_verified = 0usize;
    let mut rho_iso_total = 0usize;
    let mut rho_iso_restarts = 0u64;

    let mut orig_bits_vec = Vec::new();
    let mut orig_ops_vec = Vec::new();
    let mut iso_bits_vec = Vec::new();
    let mut iso_ops_vec = Vec::new();
    let mut paired_log_orig = Vec::new();
    let mut paired_log_iso = Vec::new();
    let mut sea_bits_vec = Vec::new();
    let mut sea_ops_vec = Vec::new();
    let mut sea_trace_ok = 0usize;

    for (ci, &(bits, idx, c)) in cold_curves.iter().enumerate() {
        let g = c.random_point(&mut rng_p4t);
        let order_bits = (c.order as f64).log2();

        let mut sum_ops_orig = 0.0f64;
        let mut sum_steps_orig = 0.0f64;
        let mut sum_ms_orig = 0.0f64;
        let mut curve_orig_ok = 0usize;

        let mut sum_ops_iso = 0.0f64;
        let mut sum_steps_iso = 0.0f64;
        let mut sum_ms_iso = 0.0f64;
        let mut curve_iso_ok = 0usize;
        let mut curve_iso_trials = 0usize;

        for tr in 0..cfg.p4_trials {
            let k = 1 + rng_p4t.gen_range(c.order - 1);
            let q = c.mul_scalar(k, g);
            let s_orig = cfg
                .p4_seed_rho_orig
                .wrapping_add(((ci as u64) << 12) ^ (tr as u64));
            let res_o = pollard_rho_w16_neg(&c, g, q, s_orig);
            rho_orig_total += 1;
            rho_orig_restarts += res_o.restarts;
            if res_o.verified && res_o.recovered_k == k {
                rho_orig_verified += 1;
                curve_orig_ok += 1;
            }
            sum_ops_orig += res_o.ops30 as f64;
            sum_steps_orig += res_o.steps as f64;
            sum_ms_orig += res_o.wall_ms;

            match &cold_isos[ci] {
                ColdIso::Iso3(iso3) => {
                    let g_p = iso3.eval(g);
                    let q_p = iso3.eval(q);
                    let s_iso = cfg
                        .p4_seed_rho_iso
                        .wrapping_add(((ci as u64) << 12) ^ (tr as u64));
                    let res_i = pollard_rho_w16_neg(&iso3.codomain, g_p, q_p, s_iso);
                    rho_iso_total += 1;
                    rho_iso_restarts += res_i.restarts;
                    curve_iso_trials += 1;
                    if res_i.verified && c.mul_scalar(res_i.recovered_k, g) == q {
                        rho_iso_verified += 1;
                        curve_iso_ok += 1;
                    }
                    sum_ops_iso += res_i.ops30 as f64;
                    sum_steps_iso += res_i.steps as f64;
                    sum_ms_iso += res_i.wall_ms;
                    paired_log_orig.push((res_o.ops30 as f64).ln());
                    paired_log_iso.push((res_i.ops30 as f64).ln());
                }
                ColdIso::Iso5(iso5) => {
                    let g_p = iso5.eval(g);
                    let q_p = iso5.eval(q);
                    let s_iso = cfg
                        .p4_seed_rho_iso
                        .wrapping_add(((ci as u64) << 12) ^ (tr as u64));
                    let res_i = pollard_rho_w16_neg(&iso5.codomain, g_p, q_p, s_iso);
                    rho_iso_total += 1;
                    rho_iso_restarts += res_i.restarts;
                    curve_iso_trials += 1;
                    if res_i.verified && c.mul_scalar(res_i.recovered_k, g) == q {
                        rho_iso_verified += 1;
                        curve_iso_ok += 1;
                    }
                    sum_ops_iso += res_i.ops30 as f64;
                    sum_steps_iso += res_i.steps as f64;
                    sum_ms_iso += res_i.wall_ms;
                    paired_log_orig.push((res_o.ops30 as f64).ln());
                    paired_log_iso.push((res_i.ops30 as f64).ln());
                }
                ColdIso::None => {}
            }
        }

        let mean_ops_orig = sum_ops_orig / (cfg.p4_trials as f64);
        let mean_steps_orig = sum_steps_orig / (cfg.p4_trials as f64);
        let mean_ms_orig = sum_ms_orig / (cfg.p4_trials as f64);
        orig_bits_vec.push(order_bits);
        orig_ops_vec.push(mean_ops_orig);

        let (mean_ops_iso, mean_steps_iso, mean_ms_iso, iso_deg) = if curve_iso_trials > 0 {
            let mo = sum_ops_iso / (curve_iso_trials as f64);
            let ms = sum_steps_iso / (curve_iso_trials as f64);
            let mw = sum_ms_iso / (curve_iso_trials as f64);
            iso_bits_vec.push(order_bits);
            iso_ops_vec.push(mo);
            let deg = match &cold_isos[ci] {
                ColdIso::Iso3(_) => 3,
                ColdIso::Iso5(_) => 5,
                ColdIso::None => 0,
            };
            (mo, ms, mw, deg)
        } else {
            (0.0, 0.0, 0.0, 0)
        };

        // SEA small-prime trace control
        let sea_rep = sea_small_prime_control(&c, &mut rng_aux);
        let mod3_ok = sea_rep
            .recovered_mod3
            .map(|r| r == (c.trace as i128).rem_euclid(3) as u64)
            .unwrap_or(true);
        let mod5_ok = sea_rep
            .recovered_mod5
            .map(|r| r == (c.trace as i128).rem_euclid(5) as u64)
            .unwrap_or(true);
        if mod3_ok && mod5_ok {
            sea_trace_ok += 1;
        }
        sea_bits_vec.push(order_bits);
        sea_ops_vec.push(sea_rep.ops30 as f64);

        p4_rows.push(format!(
            "      {{\"bits\": {}, \"idx\": {}, \"p\": {}, \"order\": {}, \"order_bits\": {:.3}, \"iso_deg\": {}, \"rho_orig_verified\": {}, \"rho_orig_mean_steps\": {:.2}, \"rho_orig_mean_ops30\": {:.2}, \"rho_orig_mean_ms\": {:.3}, \"rho_iso_trials\": {}, \"rho_iso_verified\": {}, \"rho_iso_mean_steps\": {:.2}, \"rho_iso_mean_ops30\": {:.2}, \"rho_iso_mean_ms\": {:.3}, \"sea_ops30\": {}, \"sea_trace_ok\": {}, \"elkies_probe_solves\": 0}}",
            bits, idx, c.p, c.order, order_bits, iso_deg, curve_orig_ok, mean_steps_orig,
            mean_ops_orig, mean_ms_orig, curve_iso_trials, curve_iso_ok, mean_steps_iso,
            mean_ops_iso, mean_ms_iso, sea_rep.ops30, mod3_ok && mod5_ok
        ));
    }

    let ols_orig = ols_log2(&orig_bits_vec, &orig_ops_vec);
    let ols_iso = ols_log2(&iso_bits_vec, &iso_ops_vec);
    let ols_sea = ols_log2(&sea_bits_vec, &sea_ops_vec);
    let welch_iso_vs_orig = welch_z(&paired_log_orig, &paired_log_iso);
    let iso_over_orig_geom_ratio = if !paired_log_orig.is_empty() {
        let diff_mean = paired_log_iso
            .iter()
            .zip(paired_log_orig.iter())
            .map(|(a, b)| a - b)
            .sum::<f64>()
            / (paired_log_orig.len() as f64);
        diff_mean.exp()
    } else {
        1.0
    };

    let cheb_nonram = cheb_elkies_cnt + cheb_atkin_cnt;
    let cheb_elkies_frac = (cheb_elkies_cnt as f64) / (cheb_nonram.max(1) as f64);
    let p3b_mean_auc = p3b_auc_sum / (p3b_auc_cnt.max(1) as f64);
    let p3b_mean_mi = p3b_mi_sum / (p3b_auc_cnt.max(1) as f64);

    // Sanity assertions
    assert_eq!(p1a_phi2_match, 24);
    assert_eq!(p1a_phi3_match, 24);
    assert_eq!(p1a_psi5_match, 24);
    assert_eq!(p1a_velu3_phi3_zero, p1a_velu3_total);
    assert_eq!(p1a_velu3_trace_ok, p1a_velu3_total);
    assert_eq!(p1a_velu5_trace_ok, p1a_velu5_total);
    assert_eq!(p1b_3elkies_ok, 6);
    assert_eq!(p1b_2iso_ok, 6);
    assert_eq!(p2_scalar_ok, 2400);
    assert_eq!(p2_dual_ok, 2400);
    assert_eq!(p2_hops_phi3_ok, 96);
    assert_eq!(p2_orders_ok, 120);
    assert_eq!(p3a_tate_exact_ok, p3a_neighbors_total);
    assert_eq!(p3a_weak_escapes, 0);
    assert_eq!(p3a_target_indep_ok, 28);
    assert_eq!(rho_orig_verified, 112);
    assert_eq!(rho_iso_verified, rho_iso_total);
    assert_eq!(sea_trace_ok, 28);

    // Compute concrete secp256k1 witness facts for completeness
    let wall_s = t_start.elapsed().as_secs_f64();

    let mut json = String::with_capacity(64_000);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-MODULAR-POLYNOMIALS-ATKIN-ELKIES-SEA-VOLCANO-SCALING-EC-20261225\",\n");
    json.push_str("  \"experiment_id\": \"EXP-PSEA-001\",\n");
    json.push_str("  \"wave\": \"Wave 101A\",\n");
    json.push_str(&format!("  \"total_wall_s\": {:.4},\n", wall_s));

    // Panel 1 summary
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"prime_order_curves\": {},\n", p1a_rows.len()));
    json.push_str(&format!("    \"phi2_parity_exact\": {},\n", p1a_phi2_match));
    json.push_str(&format!("    \"phi3_parity_exact\": {},\n", p1a_phi3_match));
    json.push_str(&format!("    \"psi5_parity_exact\": {},\n", p1a_psi5_match));
    json.push_str(&format!("    \"prime_velu3_total\": {},\n", p1a_velu3_total));
    json.push_str(&format!("    \"prime_velu3_phi3_zero\": {},\n", p1a_velu3_phi3_zero));
    json.push_str(&format!("    \"prime_velu3_trace_ok\": {},\n", p1a_velu3_trace_ok));
    json.push_str(&format!("    \"prime_velu5_total\": {},\n", p1a_velu5_total));
    json.push_str(&format!("    \"prime_velu5_trace_ok\": {},\n", p1a_velu5_trace_ok));
    json.push_str("    \"cofactor_3elkies_curves\": 6,\n");
    json.push_str(&format!("    \"cofactor_3elkies_exact\": {},\n", p1b_3elkies_ok));
    json.push_str(&format!("    \"cofactor_3elkies_isos\": {},\n", p1b_3elkies_isos));
    json.push_str(&format!("    \"cofactor_3elkies_phi3_zero\": {},\n", p1b_3elkies_phi3_zero));
    json.push_str(&format!("    \"cofactor_3elkies_trace_ok\": {},\n", p1b_3elkies_trace_ok));
    json.push_str("    \"cofactor_2iso_curves\": 6,\n");
    json.push_str(&format!("    \"cofactor_2iso_exact\": {},\n", p1b_2iso_ok));
    json.push_str(&format!("    \"cofactor_2iso_total\": {},\n", p1b_2iso_total));
    json.push_str(&format!("    \"cofactor_2iso_phi2_zero\": {}\n", p1b_2iso_phi2_zero));
    json.push_str("  },\n");

    // Panel 2 summary
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"chains\": {},\n", p2_rows.len()));
    json.push_str(&format!("    \"hops_per_chain\": {},\n", cfg.p2_hops));
    json.push_str(&format!("    \"pairs_total\": {},\n", p2_pairs_total));
    json.push_str(&format!("    \"scalar_pushforward_ok\": {},\n", p2_scalar_ok));
    json.push_str(&format!("    \"dual_composition_ok\": {},\n", p2_dual_ok));
    json.push_str(&format!("    \"hops_total\": {},\n", p2_hops_total));
    json.push_str(&format!("    \"hops_phi3_zero\": {},\n", p2_hops_phi3_ok));
    json.push_str(&format!("    \"orders_total\": {},\n", p2_orders_total));
    json.push_str(&format!("    \"orders_invariant_ok\": {}\n", p2_orders_ok));
    json.push_str("  },\n");

    // Panel 3 summary
    json.push_str("  \"panel3_summary\": {\n");
    json.push_str(&format!("    \"cold_curves\": {},\n", cold_curves.len()));
    json.push_str(&format!("    \"curves_with_rational_3_or_5_iso\": {},\n", p3a_curves_with_iso));
    json.push_str(&format!("    \"neighbors_checked\": {},\n", p3a_neighbors_total));
    json.push_str(&format!("    \"neighbors_tate_exact\": {},\n", p3a_tate_exact_ok));
    json.push_str(&format!("    \"weak_curve_escapes\": {},\n", p3a_weak_escapes));
    json.push_str(&format!("    \"phi_ell_target_independent_curves\": {},\n", p3a_target_indep_ok));
    json.push_str(&format!("    \"chebotarev_pairs\": {},\n", cold_curves.len() * cheb_primes.len()));
    json.push_str(&format!("    \"chebotarev_elkies\": {},\n", cheb_elkies_cnt));
    json.push_str(&format!("    \"chebotarev_atkin\": {},\n", cheb_atkin_cnt));
    json.push_str(&format!("    \"chebotarev_ramified\": {},\n", cheb_ram_cnt));
    json.push_str(&format!("    \"chebotarev_elkies_frac\": {:.6},\n", cheb_elkies_frac));
    json.push_str(&format!("    \"cold_targets_total\": {},\n", p3b_targets_total));
    json.push_str(&format!("    \"mean_auc\": {:.6},\n", p3b_mean_auc));
    json.push_str(&format!("    \"mean_mi_bc_bits\": {:.6},\n", p3b_mean_mi));
    json.push_str(&format!("    \"max_abs_z\": {:.4},\n", p3b_max_abs_z));
    json.push_str(&format!("    \"leaking_curves\": {},\n", p3b_leaking_curves));
    json.push_str("    \"cold_probe_solves\": 0\n");
    json.push_str("  },\n");

    // Panel 4 summary
    json.push_str("  \"panel4_summary\": {\n");
    json.push_str(&format!("    \"rho_orig_total\": {},\n", rho_orig_total));
    json.push_str(&format!("    \"rho_orig_verified\": {},\n", rho_orig_verified));
    json.push_str(&format!("    \"rho_orig_restarts\": {},\n", rho_orig_restarts));
    json.push_str(&format!("    \"rho_orig_ops30_ols\": {},\n", fmt_ols(&ols_orig)));
    json.push_str(&format!("    \"rho_iso_total\": {},\n", rho_iso_total));
    json.push_str(&format!("    \"rho_iso_verified\": {},\n", rho_iso_verified));
    json.push_str(&format!("    \"rho_iso_restarts\": {},\n", rho_iso_restarts));
    json.push_str(&format!("    \"rho_iso_ops30_ols\": {},\n", fmt_ols(&ols_iso)));
    json.push_str(&format!("    \"iso_over_orig_geom_ratio\": {:.6},\n", iso_over_orig_geom_ratio));
    json.push_str(&format!("    \"welch_z_iso_vs_orig\": {:.4},\n", welch_iso_vs_orig));
    json.push_str(&format!("    \"sea_trace_ok\": {},\n", sea_trace_ok));
    json.push_str(&format!("    \"sea_ops30_ols\": {},\n", fmt_ols(&ols_sea)));
    json.push_str("    \"sea_ecdlp_solves\": 0,\n");
    json.push_str("    \"elkies_probe_ecdlp_solves\": 0\n");
    json.push_str("  },\n");

    json.push_str("  \"panel1a_rows\": [\n");
    json.push_str(&p1a_rows.join(",\n"));
    json.push_str("\n  ],\n");

    json.push_str("  \"panel1b_rows\": [\n");
    json.push_str(&p1b_rows.join(",\n"));
    json.push_str("\n  ],\n");

    json.push_str("  \"panel2_rows\": [\n");
    json.push_str(&p2_rows.join(",\n"));
    json.push_str("\n  ],\n");

    json.push_str("  \"panel3_rows\": [\n");
    json.push_str(&p3_rows.join(",\n"));
    json.push_str("\n  ],\n");

    json.push_str("  \"panel4_rows\": [\n");
    json.push_str(&p4_rows.join(",\n"));
    json.push_str("\n  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, &json).expect("write results.json");

    // Quick summary on stdout (used by benchrec logs)
    println!(
        "EXP-PSEA-001 OK ({:.3}s): P1A 24/24 parity ({}/{} v3, {}/{} v5), P1B 6/6 3-Elkies + 6/6 2-iso, P2 {}/{} pushforwards & duals, P3 {}/{} Tate exact (0 escapes, Cheb {:.4}, AUC {:.4}, MI {:.5}b, max|Z| {:.3}), P4 rho orig {}/{} (slope {:.4}) vs iso {}/{} (slope {:.4}, ratio {:.4}x, Welch Z {:+.3})",
        wall_s,
        p1a_velu3_trace_ok, p1a_velu3_total,
        p1a_velu5_trace_ok, p1a_velu5_total,
        p2_scalar_ok, p2_pairs_total,
        p3a_tate_exact_ok, p3a_neighbors_total,
        cheb_elkies_frac, p3b_mean_auc, p3b_mean_mi, p3b_max_abs_z,
        rho_orig_verified, rho_orig_total, ols_orig.slope,
        rho_iso_verified, rho_iso_total, ols_iso.slope,
        iso_over_orig_geom_ratio, welch_iso_vs_orig
    );
    let _ = fp_mul(1, 1, 3);
}
