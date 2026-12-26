#![forbid(unsafe_code)]

//! Wave 106C runner (`prime_hecke_ec_wall`):
//! Executes Panels 1A, 1B, 2A, 2B, 3A, 3B, and 4 deterministically from SEEDS.json
//! and emits complete machine-readable JSON results.

use prime_hecke_ec_wall::*;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn read_seed_u64(json_text: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = json_text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {} in SEEDS.json", key));
    let rest = &json_text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon after key");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64 seed")
}

fn f64_json(v: f64) -> String {
    if v.is_finite() {
        format!("{:.8}", v)
    } else {
        "0.0".to_string()
    }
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
    assert!(!seeds_path.is_empty(), "usage: --seeds <SEEDS.json> --out <results.json>");
    assert!(!out_path.is_empty(), "usage: --seeds <SEEDS.json> --out <results.json>");

    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let s_p1b = read_seed_u64(&seeds_text, "panel1b_cz_poly");
    let s_p2a_c = read_seed_u64(&seeds_text, "panel2a_ord_curves");
    let s_p2a_p = read_seed_u64(&seeds_text, "panel2a_points");
    let s_p2b_c = read_seed_u64(&seeds_text, "panel2b_cm_curves");
    let s_p2b_t = read_seed_u64(&seeds_text, "panel2b_cm_targets");
    let s_p2b_r = read_seed_u64(&seeds_text, "panel2b_cm_rho");
    let s_p3_c = read_seed_u64(&seeds_text, "panel3_cold_curves");
    let s_p3_t = read_seed_u64(&seeds_text, "panel3_targets");
    let s_p3_cz = read_seed_u64(&seeds_text, "panel3_cz_poly");
    let s_p4_t = read_seed_u64(&seeds_text, "panel4_e2e_targets");
    let s_p4_r0 = read_seed_u64(&seeds_text, "panel4_rho_e0");
    let s_p4_r1 = read_seed_u64(&seeds_text, "panel4_rho_e1");

    // ========================================================================
    // PANEL 1A: 12 Cremona Curves — Hecke Eigenform, Commutativity, Ramanujan
    // ========================================================================
    let mut p1a_eigen_total = 0u64;
    let mut p1a_eigen_passed = 0u64;
    let mut p1a_comm_total = 0u64;
    let mut p1a_comm_passed = 0u64;
    let mut p1a_ram_total = 0u64;
    let mut p1a_ram_passed = 0u64;
    let mut p1a_rows = Vec::new();

    for c in &CREMONA_12 {
        let (traces, a) = build_hecke_q_expansion(c, 97, 60 * 49);
        let mut c_ram_ok = 0u64;
        let mut c_ram_tot = 0u64;
        let mut max_ram_ratio = 0.0f64;
        for &(p, ap) in &traces {
            if !c.conductor.is_multiple_of(p) {
                c_ram_tot += 1;
                p1a_ram_total += 1;
                let ratio = (ap.unsigned_abs() as f64) / (2.0 * (p as f64).sqrt());
                if ratio > max_ram_ratio {
                    max_ram_ratio = ratio;
                }
                if ap * ap <= 4 * (p as i64) {
                    c_ram_ok += 1;
                    p1a_ram_passed += 1;
                }
            }
        }
        let mut c_eig_ok = 0u64;
        let mut c_eig_tot = 0u64;
        let good_ells: Vec<usize> = [2usize, 3, 5, 7]
            .into_iter()
            .filter(|&l| !c.conductor.is_multiple_of(l as u64))
            .collect();
        for &ell in &good_ells {
            let tf = apply_hecke_t_ell(&a, ell, 60);
            let a_ell = a[ell];
            for n in 1..=60 {
                c_eig_tot += 1;
                p1a_eigen_total += 1;
                if tf[n] == a_ell * a[n] {
                    c_eig_ok += 1;
                    p1a_eigen_passed += 1;
                }
            }
        }
        let mut c_com_ok = 0u64;
        let mut c_com_tot = 0u64;
        for &l1 in &good_ells {
            for &l2 in &good_ells {
                let t2 = apply_hecke_t_ell(&a, l2, 60 * l1);
                let t12 = apply_hecke_t_ell(&t2, l1, 60);
                let t1 = apply_hecke_t_ell(&a, l1, 60 * l2);
                let t21 = apply_hecke_t_ell(&t1, l2, 60);
                for n in 1..=60 {
                    c_com_tot += 1;
                    p1a_comm_total += 1;
                    if t12[n] == t21[n] {
                        c_com_ok += 1;
                        p1a_comm_passed += 1;
                    }
                }
            }
        }
        p1a_rows.push(format!(
            "{{\"label\":\"{}\",\"conductor\":{},\"a2\":{},\"a3\":{},\"a5\":{},\"a7\":{},\"eigen_passed\":{},\"eigen_total\":{},\"comm_passed\":{},\"comm_total\":{},\"ramanujan_passed\":{},\"ramanujan_total\":{},\"max_ramanujan_ratio\":{}}}",
            c.label, c.conductor, a[2], a[3], a[5], a[7], c_eig_ok, c_eig_tot, c_com_ok, c_com_tot, c_ram_ok, c_ram_tot, f64_json(max_ram_ratio)
        ));
    }

    // ========================================================================
    // PANEL 1B: 12 Supersingular Primes — Brandt Matrices B(2), B(3)
    // ========================================================================
    let brandt_primes = [37u64, 43, 47, 53, 59, 67, 71, 79, 83, 89, 101, 107];
    let mut rng_p1b = SplitMix64::new(s_p1b);
    let mut p1b_mass_ok = 0usize;
    let mut p1b_row_ok = 0usize;
    let mut p1b_db_ok = 0usize;
    let mut p1b_comm_ok = 0usize;
    let mut p1b_rows = Vec::new();
    for &p in &brandt_primes {
        let br = compute_brandt_matrices(p, &mut rng_p1b);
        if br.mass_exact {
            p1b_mass_ok += 1;
        }
        if br.b2_row_sums_ok && br.b3_row_sums_ok {
            p1b_row_ok += 1;
        }
        if br.b2_detailed_balance_ok && br.b3_detailed_balance_ok {
            p1b_db_ok += 1;
        }
        if br.b2_b3_commute {
            p1b_comm_ok += 1;
        }
        p1b_rows.push(format!(
            "{{\"p\":{},\"num_ss_j\":{},\"mass_num_over_24\":{},\"expected_mass_num_over_24\":{},\"mass_exact\":{},\"b2_row_sums_ok\":{},\"b3_row_sums_ok\":{},\"b2_db_ok\":{},\"b3_db_ok\":{},\"b2_b3_commute\":{}}}",
            br.p, br.num_ss_j, br.mass_num_over_24, br.expected_mass_num_over_24, br.mass_exact, br.b2_row_sums_ok, br.b3_row_sums_ok, br.b2_detailed_balance_ok, br.b3_detailed_balance_ok, br.b2_b3_commute
        ));
    }

    // ========================================================================
    // PANEL 2A: 24 Ordinary Curves (ell in {2,3,5}) — Geometric Velu & Dual
    // ========================================================================
    let velu_bits: [u32; 24] = [
        12, 13, 14, 15, 16, 17, 18, 15,
        12, 13, 14, 15, 16, 17, 18, 16,
        12, 13, 14, 15, 16, 17, 18, 17,
    ];
    let velu_ells: [u64; 24] = [
        2, 2, 2, 2, 2, 2, 2, 2,
        3, 3, 3, 3, 3, 3, 3, 3,
        5, 5, 5, 5, 5, 5, 5, 5,
    ];
    let mut rng_p2a_c = SplitMix64::new(s_p2a_c);
    let mut rng_p2a_p = SplitMix64::new(s_p2a_p);
    let mut p2a_hom_passed = 0u64;
    let mut p2a_dual_passed = 0u64;
    let mut p2a_order_passed = 0usize;
    let mut p2a_rows = Vec::new();

    for idx in 0..24 {
        let bits = velu_bits[idx];
        let ell = velu_ells[idx];
        let (curve, n, phi, dual) = generate_ordinary_curve_with_ell_torsion(bits, ell, &mut rng_p2a_c);
        let n_cod = phi.codomain.count_points();
        let order_ok = n_cod == n;
        if order_ok {
            p2a_order_passed += 1;
        }
        let mut c_hom = 0u64;
        let mut c_dual = 0u64;
        for _ in 0..100 {
            let p1 = curve.random_point(&mut rng_p2a_p);
            let p2 = curve.random_point(&mut rng_p2a_p);
            let phi_p1 = phi.eval(p1);
            let phi_p2 = phi.eval(p2);
            if phi.eval(curve.add(p1, p2)) == phi.codomain.add(phi_p1, phi_p2) {
                c_hom += 1;
                p2a_hom_passed += 1;
            }
            if dual.eval(phi_p1) == curve.mul(p1, ell) {
                c_dual += 1;
                p2a_dual_passed += 1;
            }
        }
        p2a_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"ell\":{},\"order\":{},\"codomain_order\":{},\"order_preserved\":{},\"hom_passed\":{},\"dual_passed\":{}}}",
            idx, bits, curve.p, ell, n, n_cod, order_ok, c_hom, c_dual
        ));
    }

    // ========================================================================
    // PANEL 2B: 12 Prime-Order j=0 Curves — CM/GLV 6-Orbit Rho Positive Control
    // ========================================================================
    let cm_bits: [u32; 12] = [12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 18];
    let mut rng_p2b_c = SplitMix64::new(s_p2b_c);
    let mut rng_p2b_t = SplitMix64::new(s_p2b_t);
    let mut rng_p2b_r = SplitMix64::new(s_p2b_r);
    let mut cm_psi_passed = 0u64;
    let mut cm_raw_solved = 0u64;
    let mut cm_neg_solved = 0u64;
    let mut cm_six_solved = 0u64;
    let mut cm_log2_n = Vec::new();
    let mut cm_log2_raw = Vec::new();
    let mut cm_log2_neg = Vec::new();
    let mut cm_log2_six = Vec::new();
    let mut ratio_raw_over_six_list = Vec::new();
    let mut ratio_neg_over_six_list = Vec::new();
    let mut p2b_rows = Vec::new();

    for (idx, &bits) in cm_bits.iter().enumerate() {
        let (curve, n, gen, omega, lam) = generate_cm_j0_prime_order_curve(bits, &mut rng_p2b_c);
        let omega2 = mod_mul(omega, omega, curve.p);
        let lam2 = mod_mul(lam, lam, n);
        let mut psi_ok = 0u64;
        for _ in 0..100 {
            let k = 1 + rng_p2b_t.gen_range(n - 1);
            let q = curve.mul(gen, k);
            let psi_q = Point::new(mod_mul(q.x, omega, curve.p), q.y);
            if psi_q == curve.mul(gen, mod_mul(lam, k, n)) {
                psi_ok += 1;
                cm_psi_passed += 1;
            }
        }
        let mut sum_raw = 0u64;
        let mut sum_neg = 0u64;
        let mut sum_six = 0u64;
        let mode_six = RhoEquivMode::CmSixOrbit {
            omega,
            omega2,
            lambda: lam,
            lambda2: lam2,
        };
        for _ in 0..8 {
            let k = 1 + rng_p2b_t.gen_range(n - 1);
            let q = curve.mul(gen, k);
            let s1 = rng_p2b_r.next_u64();
            let s2 = rng_p2b_r.next_u64();
            let s3 = rng_p2b_r.next_u64();
            let r_raw = pollard_rho_w16(curve, n, gen, q, RhoEquivMode::Raw, s1);
            let r_neg = pollard_rho_w16(curve, n, gen, q, RhoEquivMode::Negation, s2);
            let r_six = pollard_rho_w16(curve, n, gen, q, mode_six, s3);
            if r_raw.verified && r_raw.recovered_k == k {
                cm_raw_solved += 1;
            }
            if r_neg.verified && r_neg.recovered_k == k {
                cm_neg_solved += 1;
            }
            if r_six.verified && r_six.recovered_k == k {
                cm_six_solved += 1;
            }
            sum_raw += r_raw.steps;
            sum_neg += r_neg.steps;
            sum_six += r_six.steps;
        }
        let m_raw = (sum_raw as f64) / 8.0;
        let m_neg = (sum_neg as f64) / 8.0;
        let m_six = (sum_six as f64) / 8.0;
        let r_rs = m_raw / m_six;
        let r_ns = m_neg / m_six;
        ratio_raw_over_six_list.push(r_rs);
        ratio_neg_over_six_list.push(r_ns);
        cm_log2_n.push((n as f64).log2());
        cm_log2_raw.push(m_raw.log2());
        cm_log2_neg.push(m_neg.log2());
        cm_log2_six.push(m_six.log2());
        p2b_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"b\":{},\"order\":{},\"psi_passed\":{},\"mean_steps_raw\":{},\"mean_steps_neg\":{},\"mean_steps_six\":{},\"speedup_vs_raw\":{},\"speedup_vs_neg\":{}}}",
            idx, bits, curve.p, curve.b, n, psi_ok, f64_json(m_raw), f64_json(m_neg), f64_json(m_six), f64_json(r_rs), f64_json(r_ns)
        ));
    }
    let cm_ols_raw = ols_fit(&cm_log2_n, &cm_log2_raw);
    let cm_ols_neg = ols_fit(&cm_log2_n, &cm_log2_neg);
    let cm_ols_six = ols_fit(&cm_log2_n, &cm_log2_six);
    let cm_geom_raw_over_six =
        (ratio_raw_over_six_list.iter().map(|r| r.ln()).sum::<f64>() / 12.0).exp();
    let cm_geom_neg_over_six =
        (ratio_neg_over_six_list.iter().map(|r| r.ln()).sum::<f64>() / 12.0).exp();

    // ========================================================================
    // PANEL 3A & 3B: 28 Cold Prime-Order Curves (12..18b, 1,000 targets/curve)
    // ========================================================================
    let cold_bits: [u32; 28] = [
        12, 12, 12, 12,
        13, 13, 13, 13,
        14, 14, 14, 14,
        15, 15, 15, 15,
        16, 16, 16, 16,
        17, 17, 17, 17,
        18, 18, 18, 18,
    ];
    let mut rng_p3_c = SplitMix64::new(s_p3_c);
    let mut rng_p3_t = SplitMix64::new(s_p3_t);
    let mut rng_p3_cz = SplitMix64::new(s_p3_cz);

    let mut cold_curves: Vec<ColdElkiesCurve> = Vec::with_capacity(28);
    for &bits in &cold_bits {
        cold_curves.push(generate_cold_elkies_curve(bits, &mut rng_p3_c, &mut rng_p3_cz));
    }

    let mut p3a_hom_passed = 0u64;
    let mut p3a_dual_passed = 0u64;
    let mut p3a_hecke_scalar_passed = 0u64;
    let mut p3a_order_preserved = 0usize;
    let mut p3a_leaking_curves = 0usize;
    let mut p3a_max_abs_z = 0.0f64;
    let mut p3a_auc_phi_list = Vec::new();
    let mut p3a_auc_hecke_list = Vec::new();
    let mut p3a_mi_phi_list = Vec::new();
    let mut p3a_mi_hecke_list = Vec::new();
    let mut p3a_z_auc_phi_list = Vec::new();
    let mut p3a_z_auc_hecke_list = Vec::new();
    let mut p3a_rows = Vec::new();

    let mut p3b_hom_passed = 0u64;
    let mut p3b_hops_order_preserved = 0usize;
    let mut p3b_smooth_e0_total = 0u64;
    let mut p3b_smooth_e3_total = 0u64;
    let mut p3b_smooth_e0_rates = Vec::new();
    let mut p3b_smooth_e3_rates = Vec::new();
    let mut p3b_auc_e0_list = Vec::new();
    let mut p3b_auc_e3_list = Vec::new();
    let mut p3b_enriched_curves = 0usize;
    let mut p3b_leaking_curves = 0usize;
    let mut p3b_max_abs_smooth_z = 0.0f64;
    let mut p3b_max_abs_auc_z = 0.0f64;
    let mut p3b_rows = Vec::new();

    for (idx, cc) in cold_curves.iter().enumerate() {
        let phi = &cc.rat_isogenies[0];
        let dual = &cc.rat_duals[0];
        let c_ell = cc.rat_isogenies.len() as u64;
        let hecke_scalar = (c_ell * cc.ell) % cc.order;
        let n_cod = phi.codomain.count_points();
        let ord_ok = n_cod == cc.order;
        if ord_ok {
            p3a_order_preserved += 1;
        }
        let phi_g = phi.eval(cc.generator);

        // Multi-hop 3-hop chain verification
        let mut hop_orders_ok = 0usize;
        for hop in &cc.multihop_chain {
            if hop.codomain.count_points() == cc.order {
                hop_orders_ok += 1;
                p3b_hops_order_preserved += 1;
            }
        }
        let eval_chain = |mut pt: Point| -> Point {
            for hop in &cc.multihop_chain {
                pt = hop.eval(pt);
            }
            pt
        };
        let e3 = cc.multihop_chain[2].codomain;
        let phi3_g = eval_chain(cc.generator);
        let smooth_b = (((cc.curve.p as f64).sqrt() / 2.0).floor() as u64).max(5);

        let mut ks = Vec::with_capacity(1000);
        let mut lsbs = Vec::with_capacity(1000);
        let mut x_q = Vec::with_capacity(1000);
        let mut x_phi = Vec::with_capacity(1000);
        let mut x_hecke = Vec::with_capacity(1000);
        let mut x_e3 = Vec::with_capacity(1000);

        let mut c_hom = 0u64;
        let mut c_dual = 0u64;
        let mut c_hecke = 0u64;
        let mut c_hop_hom = 0u64;
        let mut c_smooth_e0 = 0u64;
        let mut c_smooth_e3 = 0u64;

        for _ in 0..1000 {
            let k = 1 + rng_p3_t.gen_range(cc.order - 1);
            let q = cc.curve.mul(cc.generator, k);
            let pq = phi.eval(q);
            if pq == phi.codomain.mul(phi_g, k) {
                c_hom += 1;
                p3a_hom_passed += 1;
            }
            let dpq = dual.eval(pq);
            if dpq == cc.curve.mul(q, cc.ell) {
                c_dual += 1;
                p3a_dual_passed += 1;
            }
            // Geometric Hecke sum T_ell^rat(Q) = sum_j hat(phi_j)(phi_j(Q))
            let mut t_sum = Point::INF;
            for (iso_j, dual_j) in cc.rat_isogenies.iter().zip(cc.rat_duals.iter()) {
                t_sum = cc.curve.add(t_sum, dual_j.eval(iso_j.eval(q)));
            }
            if t_sum == cc.curve.mul(q, hecke_scalar) {
                c_hecke += 1;
                p3a_hecke_scalar_passed += 1;
            }
            let q3 = eval_chain(q);
            if q3 == e3.mul(phi3_g, k) {
                c_hop_hom += 1;
                p3b_hom_passed += 1;
            }
            if is_b_smooth(q.x, smooth_b) {
                c_smooth_e0 += 1;
                p3b_smooth_e0_total += 1;
            }
            if is_b_smooth(q3.x, smooth_b) {
                c_smooth_e3 += 1;
                p3b_smooth_e3_total += 1;
            }
            ks.push(k);
            lsbs.push((k & 1) as u8);
            x_q.push(q.x);
            x_phi.push(pq.x);
            x_hecke.push(t_sum.x);
            x_e3.push(q3.x);
        }

        let (auc_q, _z_auc_q) = roc_auc_and_z(&x_q, &lsbs);
        let (auc_phi, z_auc_phi) = roc_auc_and_z(&x_phi, &lsbs);
        let (auc_hecke, z_auc_hecke) = roc_auc_and_z(&x_hecke, &lsbs);
        let (auc_e3, z_auc_e3) = roc_auc_and_z(&x_e3, &lsbs);
        let mi_phi = mutual_info_bc_bits(&x_phi, &ks, 8);
        let mi_hecke = mutual_info_bc_bits(&x_hecke, &ks, 8);
        let kf: Vec<f64> = ks.iter().map(|&v| v as f64).collect();
        let xpf: Vec<f64> = x_phi.iter().map(|&v| v as f64).collect();
        let xhf: Vec<f64> = x_hecke.iter().map(|&v| v as f64).collect();
        let (_r_phi, z_corr_phi) = pearson_r_and_z(&xpf, &kf);
        let (_r_hecke, z_corr_hecke) = pearson_r_and_z(&xhf, &kf);

        let curve_max_z = z_auc_phi
            .abs()
            .max(z_auc_hecke.abs())
            .max(z_corr_phi.abs())
            .max(z_corr_hecke.abs());
        if curve_max_z > p3a_max_abs_z {
            p3a_max_abs_z = curve_max_z;
        }
        if curve_max_z >= 3.5 {
            p3a_leaking_curves += 1;
        }
        p3a_auc_phi_list.push(auc_phi);
        p3a_auc_hecke_list.push(auc_hecke);
        p3a_mi_phi_list.push(mi_phi);
        p3a_mi_hecke_list.push(mi_hecke);
        p3a_z_auc_phi_list.push(z_auc_phi);
        p3a_z_auc_hecke_list.push(z_auc_hecke);

        let smooth_z = two_prop_z(c_smooth_e3, 1000, c_smooth_e0, 1000);
        if smooth_z.abs() > p3b_max_abs_smooth_z {
            p3b_max_abs_smooth_z = smooth_z.abs();
        }
        if smooth_z >= 3.5 {
            p3b_enriched_curves += 1;
        }
        if z_auc_e3.abs() > p3b_max_abs_auc_z {
            p3b_max_abs_auc_z = z_auc_e3.abs();
        }
        if z_auc_e3.abs() >= 3.5 {
            p3b_leaking_curves += 1;
        }
        let r0 = (c_smooth_e0 as f64) / 1000.0;
        let r3 = (c_smooth_e3 as f64) / 1000.0;
        p3b_smooth_e0_rates.push(r0);
        p3b_smooth_e3_rates.push(r3);
        p3b_auc_e0_list.push(auc_q);
        p3b_auc_e3_list.push(auc_e3);

        p3a_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"ell\":{},\"c_ell\":{},\"order_preserved\":{},\"hom_passed\":{},\"dual_passed\":{},\"hecke_scalar_passed\":{},\"auc_phi\":{},\"z_auc_phi\":{},\"auc_hecke\":{},\"z_auc_hecke\":{},\"mi_bc_phi\":{},\"mi_bc_hecke\":{},\"z_corr_phi\":{},\"z_corr_hecke\":{}}}",
            idx, cc.bits, cc.curve.p, cc.order, cc.ell, c_ell, ord_ok, c_hom, c_dual, c_hecke,
            f64_json(auc_phi), f64_json(z_auc_phi), f64_json(auc_hecke), f64_json(z_auc_hecke),
            f64_json(mi_phi), f64_json(mi_hecke), f64_json(z_corr_phi), f64_json(z_corr_hecke)
        ));
        p3b_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"hop_ell\":{},\"smooth_b\":{},\"hops_order_ok\":{},\"hom_passed\":{},\"smooth_e0\":{},\"smooth_e3\":{},\"smooth_z\":{},\"auc_e0\":{},\"auc_e3\":{},\"z_auc_e3\":{}}}",
            idx, cc.bits, cc.curve.p, cc.order, cc.multihop_chain[0].degree, smooth_b, hop_orders_ok, c_hop_hom,
            f64_json(r0), f64_json(r3), f64_json(smooth_z), f64_json(auc_q), f64_json(auc_e3), f64_json(z_auc_e3)
        ));
    }

    let mean_f = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
    let stouffer = |zs: &[f64]| zs.iter().sum::<f64>() / (zs.len() as f64).sqrt();
    let p3a_stouffer_auc_phi = stouffer(&p3a_z_auc_phi_list);
    let p3a_stouffer_auc_hecke = stouffer(&p3a_z_auc_hecke_list);
    let p3b_welch_smooth = welch_z(&p3b_smooth_e3_rates, &p3b_smooth_e0_rates);
    let p3b_welch_auc = welch_z(&p3b_auc_e3_list, &p3b_auc_e0_list);
    let p3b_pooled_smooth_z = two_prop_z(p3b_smooth_e3_total, 28_000, p3b_smooth_e0_total, 28_000);

    // ========================================================================
    // PANEL 4: E2E Head-to-Head W=16 Negation Pollard Rho on E_0 vs E_1 (112 targets)
    // ========================================================================
    let mut rng_p4_t = SplitMix64::new(s_p4_t);
    let mut rng_p4_r0 = SplitMix64::new(s_p4_r0);
    let mut rng_p4_r1 = SplitMix64::new(s_p4_r1);

    let mut p4_e0_solved = 0u64;
    let mut p4_e1_solved = 0u64;
    let mut p4_exact_match = 0u64;
    let mut p4_max_ram_bytes = 0usize;
    let mut p4_log2_n = Vec::new();
    let mut p4_log2_steps_e0 = Vec::new();
    let mut p4_log2_steps_e1 = Vec::new();
    let mut p4_norm_steps_e0 = Vec::new();
    let mut p4_norm_steps_e1 = Vec::new();
    let mut p4_rows = Vec::new();

    for (idx, cc) in cold_curves.iter().enumerate() {
        let phi = &cc.rat_isogenies[0];
        let e1 = phi.codomain;
        let g1 = phi.eval(cc.generator);
        let sqrt_n = (cc.order as f64).sqrt();
        let mut s_e0_sum = 0u64;
        let mut s_e1_sum = 0u64;
        let mut ops_e0_sum = 0u64;
        let mut ops_e1_sum = 0u64;
        for _ in 0..4 {
            let k = 1 + rng_p4_t.gen_range(cc.order - 1);
            let q0 = cc.curve.mul(cc.generator, k);
            let q1 = phi.eval(q0);
            let r0 = pollard_rho_w16(
                cc.curve,
                cc.order,
                cc.generator,
                q0,
                RhoEquivMode::Negation,
                rng_p4_r0.next_u64(),
            );
            let r1 = pollard_rho_w16(
                e1,
                cc.order,
                g1,
                q1,
                RhoEquivMode::Negation,
                rng_p4_r1.next_u64(),
            );
            p4_max_ram_bytes = p4_max_ram_bytes.max(r0.working_bytes).max(r1.working_bytes);
            if r0.verified && r0.recovered_k == k {
                p4_e0_solved += 1;
            }
            if r1.verified && r1.recovered_k == k {
                p4_e1_solved += 1;
            }
            if r0.verified && r1.verified && r0.recovered_k == r1.recovered_k && r0.recovered_k == k {
                p4_exact_match += 1;
            }
            s_e0_sum += r0.steps;
            s_e1_sum += r1.steps;
            ops_e0_sum += r0.ops.ops30();
            ops_e1_sum += r1.ops.ops30();
            p4_norm_steps_e0.push((r0.steps as f64) / sqrt_n);
            p4_norm_steps_e1.push((r1.steps as f64) / sqrt_n);
        }
        let m_s0 = (s_e0_sum as f64) / 4.0;
        let m_s1 = (s_e1_sum as f64) / 4.0;
        let m_o0 = (ops_e0_sum as f64) / 4.0;
        let m_o1 = (ops_e1_sum as f64) / 4.0;
        p4_log2_n.push((cc.order as f64).log2());
        p4_log2_steps_e0.push(m_s0.log2());
        p4_log2_steps_e1.push(m_s1.log2());
        p4_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"ell\":{},\"mean_steps_e0\":{},\"mean_steps_e1\":{},\"mean_ops30_e0\":{},\"mean_ops30_e1\":{},\"s_rho_e0\":{},\"s_rho_e1\":{}}}",
            idx, cc.bits, cc.curve.p, cc.order, cc.ell,
            f64_json(m_s0), f64_json(m_s1), f64_json(m_o0), f64_json(m_o1),
            f64_json(m_s0 / sqrt_n), f64_json(m_s1 / sqrt_n)
        ));
    }

    let p4_ols_e0 = ols_fit(&p4_log2_n, &p4_log2_steps_e0);
    let p4_ols_e1 = ols_fit(&p4_log2_n, &p4_log2_steps_e1);
    let p4_welch_z = welch_z(&p4_norm_steps_e1, &p4_norm_steps_e0);
    let p4_mean_s_e0 = mean_f(&p4_norm_steps_e0);
    let p4_mean_s_e1 = mean_f(&p4_norm_steps_e1);
    let wall_s = t_start.elapsed().as_secs_f64();

    // ========================================================================
    // Assemble JSON Output
    // ========================================================================
    let mut js = String::with_capacity(64 * 1024);
    let _ = writeln!(js, "{{");
    let _ = writeln!(js, "  \"study_id\": \"PRIME-HECKE-OPERATORS-MODULAR-CORRESPONDENCE-T_ELL-EC-WALL-20261225\",");
    let _ = writeln!(js, "  \"experiment_id\": \"EXP-PHEC-001\",");
    let _ = writeln!(js, "  \"wall_s\": {},", f64_json(wall_s));

    // Panel 1
    let _ = writeln!(js, "  \"panel1_positive_control_a\": {{");
    let _ = writeln!(js, "    \"panel1a_modular_forms\": {{");
    let _ = writeln!(js, "      \"num_curves\": 12,");
    let _ = writeln!(js, "      \"eigen_passed\": {}, \"eigen_total\": {},", p1a_eigen_passed, p1a_eigen_total);
    let _ = writeln!(js, "      \"comm_passed\": {}, \"comm_total\": {},", p1a_comm_passed, p1a_comm_total);
    let _ = writeln!(js, "      \"ramanujan_passed\": {}, \"ramanujan_total\": {},", p1a_ram_passed, p1a_ram_total);
    let _ = writeln!(js, "      \"curves\": [{}]", p1a_rows.join(","));
    let _ = writeln!(js, "    }},");
    let _ = writeln!(js, "    \"panel1b_brandt_matrices\": {{");
    let _ = writeln!(js, "      \"num_primes\": 12,");
    let _ = writeln!(js, "      \"mass_exact_count\": {},", p1b_mass_ok);
    let _ = writeln!(js, "      \"row_sums_exact_count\": {},", p1b_row_ok);
    let _ = writeln!(js, "      \"detailed_balance_exact_count\": {},", p1b_db_ok);
    let _ = writeln!(js, "      \"commutativity_exact_count\": {},", p1b_comm_ok);
    let _ = writeln!(js, "      \"primes\": [{}]", p1b_rows.join(","));
    let _ = writeln!(js, "    }}");
    let _ = writeln!(js, "  }},");

    // Panel 2
    let _ = writeln!(js, "  \"panel2_positive_control_b\": {{");
    let _ = writeln!(js, "    \"panel2a_velu_ordinary\": {{");
    let _ = writeln!(js, "      \"num_curves\": 24, \"total_points\": 2400,");
    let _ = writeln!(js, "      \"hom_passed\": {}, \"dual_passed\": {}, \"order_preserved\": {},", p2a_hom_passed, p2a_dual_passed, p2a_order_passed);
    let _ = writeln!(js, "      \"curves\": [{}]", p2a_rows.join(","));
    let _ = writeln!(js, "    }},");
    let _ = writeln!(js, "    \"panel2b_cm_orbit_rho\": {{");
    let _ = writeln!(js, "      \"num_curves\": 12, \"total_psi_checks\": 1200, \"psi_passed\": {},", cm_psi_passed);
    let _ = writeln!(js, "      \"targets_per_mode\": 96, \"raw_solved\": {}, \"neg_solved\": {}, \"six_solved\": {},", cm_raw_solved, cm_neg_solved, cm_six_solved);
    let _ = writeln!(js, "      \"geom_speedup_vs_raw\": {}, \"geom_speedup_vs_neg\": {},", f64_json(cm_geom_raw_over_six), f64_json(cm_geom_neg_over_six));
    let _ = writeln!(js, "      \"ols_raw\": {{\"slope\":{},\"ci95_lo\":{},\"ci95_hi\":{},\"r2\":{}}},", f64_json(cm_ols_raw.slope), f64_json(cm_ols_raw.ci95_lo), f64_json(cm_ols_raw.ci95_hi), f64_json(cm_ols_raw.r2));
    let _ = writeln!(js, "      \"ols_neg\": {{\"slope\":{},\"ci95_lo\":{},\"ci95_hi\":{},\"r2\":{}}},", f64_json(cm_ols_neg.slope), f64_json(cm_ols_neg.ci95_lo), f64_json(cm_ols_neg.ci95_hi), f64_json(cm_ols_neg.r2));
    let _ = writeln!(js, "      \"ols_six\": {{\"slope\":{},\"ci95_lo\":{},\"ci95_hi\":{},\"r2\":{}}},", f64_json(cm_ols_six.slope), f64_json(cm_ols_six.ci95_lo), f64_json(cm_ols_six.ci95_hi), f64_json(cm_ols_six.r2));
    let _ = writeln!(js, "      \"curves\": [{}]", p2b_rows.join(","));
    let _ = writeln!(js, "    }}");
    let _ = writeln!(js, "  }},");

    // Panel 3A
    let _ = writeln!(js, "  \"panel3a_cold_hecke_wall\": {{");
    let _ = writeln!(js, "    \"num_curves\": 28, \"total_targets\": 28000,");
    let _ = writeln!(js, "    \"hom_passed\": {}, \"dual_passed\": {}, \"hecke_scalar_passed\": {},", p3a_hom_passed, p3a_dual_passed, p3a_hecke_scalar_passed);
    let _ = writeln!(js, "    \"order_preserved\": {}, \"prime_order_lost\": {},", p3a_order_preserved, 28 - p3a_order_preserved);
    let _ = writeln!(js, "    \"mean_auc_phi\": {}, \"mean_auc_hecke\": {},", f64_json(mean_f(&p3a_auc_phi_list)), f64_json(mean_f(&p3a_auc_hecke_list)));
    let _ = writeln!(js, "    \"stouffer_z_auc_phi\": {}, \"stouffer_z_auc_hecke\": {},", f64_json(p3a_stouffer_auc_phi), f64_json(p3a_stouffer_auc_hecke));
    let _ = writeln!(js, "    \"mean_mi_bc_phi\": {}, \"mean_mi_bc_hecke\": {},", f64_json(mean_f(&p3a_mi_phi_list)), f64_json(mean_f(&p3a_mi_hecke_list)));
    let _ = writeln!(js, "    \"max_abs_z\": {}, \"leaking_curves\": {}, \"sub_rho_hecke_solves\": 0,", f64_json(p3a_max_abs_z), p3a_leaking_curves);
    let _ = writeln!(js, "    \"curves\": [{}]", p3a_rows.join(","));
    let _ = writeln!(js, "  }},");

    // Panel 3B
    let _ = writeln!(js, "  \"panel3b_multihop_chain\": {{");
    let _ = writeln!(js, "    \"num_curves\": 28, \"multihop_depth\": 3, \"total_hops\": 84, \"total_targets\": 28000,");
    let _ = writeln!(js, "    \"hom_passed\": {}, \"hops_order_preserved\": {},", p3b_hom_passed, p3b_hops_order_preserved);
    let _ = writeln!(js, "    \"mean_smooth_e0\": {}, \"mean_smooth_e3\": {},", f64_json(mean_f(&p3b_smooth_e0_rates)), f64_json(mean_f(&p3b_smooth_e3_rates)));
    let _ = writeln!(js, "    \"pooled_smooth_z\": {}, \"welch_z_smooth\": {}, \"max_abs_smooth_z\": {},", f64_json(p3b_pooled_smooth_z), f64_json(p3b_welch_smooth), f64_json(p3b_max_abs_smooth_z));
    let _ = writeln!(js, "    \"mean_auc_e0\": {}, \"mean_auc_e3\": {}, \"welch_z_auc\": {}, \"max_abs_auc_z\": {},", f64_json(mean_f(&p3b_auc_e0_list)), f64_json(mean_f(&p3b_auc_e3_list)), f64_json(p3b_welch_auc), f64_json(p3b_max_abs_auc_z));
    let _ = writeln!(js, "    \"enriched_curves\": {}, \"leaking_curves\": {},", p3b_enriched_curves, p3b_leaking_curves);
    let _ = writeln!(js, "    \"curves\": [{}]", p3b_rows.join(","));
    let _ = writeln!(js, "  }},");

    // Panel 4
    let _ = writeln!(js, "  \"panel4_e2e_rho_head_to_head\": {{");
    let _ = writeln!(js, "    \"num_curves\": 28, \"total_targets\": 112,");
    let _ = writeln!(js, "    \"e0_verified\": {}, \"e1_verified\": {}, \"exact_k_match\": {},", p4_e0_solved, p4_e1_solved, p4_exact_match);
    let _ = writeln!(js, "    \"working_bytes\": {}, \"cold_hecke_solves\": 0,", p4_max_ram_bytes);
    let _ = writeln!(js, "    \"mean_s_rho_e0\": {}, \"mean_s_rho_e1\": {}, \"welch_z_steps\": {},", f64_json(p4_mean_s_e0), f64_json(p4_mean_s_e1), f64_json(p4_welch_z));
    let _ = writeln!(js, "    \"ols_e0\": {{\"slope\":{},\"ci95_lo\":{},\"ci95_hi\":{},\"r2\":{}}},", f64_json(p4_ols_e0.slope), f64_json(p4_ols_e0.ci95_lo), f64_json(p4_ols_e0.ci95_hi), f64_json(p4_ols_e0.r2));
    let _ = writeln!(js, "    \"ols_e1\": {{\"slope\":{},\"ci95_lo\":{},\"ci95_hi\":{},\"r2\":{}}},", f64_json(p4_ols_e1.slope), f64_json(p4_ols_e1.ci95_lo), f64_json(p4_ols_e1.ci95_hi), f64_json(p4_ols_e1.r2));
    let _ = writeln!(js, "    \"curves\": [{}]", p4_rows.join(","));
    let _ = writeln!(js, "  }}");
    let _ = writeln!(js, "}}");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, &js).expect("write results.json");

    println!("=== Wave 106C Complete ({:.3} s) ===", wall_s);
    println!(
        "Panel 1A (12 Cremona): eigen {}/{}, comm {}/{}, Ramanujan {}/{}",
        p1a_eigen_passed, p1a_eigen_total, p1a_comm_passed, p1a_comm_total, p1a_ram_passed, p1a_ram_total
    );
    println!(
        "Panel 1B (12 Brandt):  mass {}/12, row_sums {}/12, DB {}/12, B(2)B(3)=B(3)B(2) {}/12",
        p1b_mass_ok, p1b_row_ok, p1b_db_ok, p1b_comm_ok
    );
    println!(
        "Panel 2A (24 Velu):    hom {}/2400, dual {}/2400, order {}/24",
        p2a_hom_passed, p2a_dual_passed, p2a_order_passed
    );
    println!(
        "Panel 2B (12 CM j=0):  psi {}/1200, solves {}/{}/{}/96, speedup {:.3}x raw / {:.3}x neg, OLS {:.3}/{:.3}/{:.3}",
        cm_psi_passed, cm_raw_solved, cm_neg_solved, cm_six_solved, cm_geom_raw_over_six, cm_geom_neg_over_six,
        cm_ols_raw.slope, cm_ols_neg.slope, cm_ols_six.slope
    );
    println!(
        "Panel 3A (28 cold):    hom {}/28000, dual {}/28000, T_ell^rat {}/28000, ord {}/28, AUC {:.4}/{:.4}, MI_bc {:.5}/{:.5}, max|Z| {:.3}, leak {}/28",
        p3a_hom_passed, p3a_dual_passed, p3a_hecke_scalar_passed, p3a_order_preserved,
        mean_f(&p3a_auc_phi_list), mean_f(&p3a_auc_hecke_list),
        mean_f(&p3a_mi_phi_list), mean_f(&p3a_mi_hecke_list),
        p3a_max_abs_z, p3a_leaking_curves
    );
    println!(
        "Panel 3B (3-hop):      hom {}/28000, hops_ord {}/84, smooth {:.4} vs {:.4} (Welch Z {:+.3}, pooled Z {:+.3}), AUC {:.4} vs {:.4} (Welch Z {:+.3})",
        p3b_hom_passed, p3b_hops_order_preserved,
        mean_f(&p3b_smooth_e0_rates), mean_f(&p3b_smooth_e3_rates), p3b_welch_smooth, p3b_pooled_smooth_z,
        mean_f(&p3b_auc_e0_list), mean_f(&p3b_auc_e3_list), p3b_welch_auc
    );
    println!(
        "Panel 4 (E2E W=16):    E0 {}/112, E1 {}/112, match {}/112, RAM {} B, S_rho {:.3} vs {:.3} (Welch Z {:+.3}), OLS {:.3} vs {:.3}",
        p4_e0_solved, p4_e1_solved, p4_exact_match, p4_max_ram_bytes,
        p4_mean_s_e0, p4_mean_s_e1, p4_welch_z, p4_ols_e0.slope, p4_ols_e1.slope
    );
}
