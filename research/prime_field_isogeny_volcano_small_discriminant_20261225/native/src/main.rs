#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_pivs::ec::Curve;
use prime_pivs::ecdlp::{
    build_fb_phi_closed, build_fb_plain_x, build_fb_volcano_guided, eval_semaev_smoothness,
    solve_bsgs_2d_endo, solve_pollard_rho_w16, verify_phi_push_rank_invariance, RhoMode,
};
use prime_pivs::field::{
    find_roots_fp, fundamental_discriminant, is_prime_u64, mod_add, mod_mul, mod_neg, mod_sub,
    Poly, SplitMix64,
};
use prime_pivs::isogeny::{
    build_cm_curve, build_volcano_curve, find_velu5_isogenies, hilbert_class_eval, map_volcano,
    phi_ell_eval, sample_random_prime_order_curve, EndoMap, Velu2Map, VeluOddMap,
};
use prime_pivs::ols_fit;

fn parse_hex_seed(text: &str, key: &str, default_val: u64) -> u64 {
    let needle = format!("\"{key}\"");
    let Some(pos) = text.find(&needle) else {
        return default_val;
    };
    let rest = &text[pos + needle.len()..];
    let Some(colon) = rest.find(':') else {
        return default_val;
    };
    let after = rest[colon + 1..].trim_start();
    if let Some(stripped) = after.strip_prefix("\"0x") {
        if let Some(end) = stripped.find('"') {
            let clean: String = stripped[..end].chars().filter(|&c| c != '_').collect();
            if let Ok(v) = u64::from_str_radix(&clean, 16) {
                return v;
            }
        }
    }
    default_val
}

fn median_f64(vals: &mut [f64]) -> f64 {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = vals.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            _ => i += 1,
        }
    }
    assert!(!seeds_path.is_empty(), "usage: prime_pivs --seeds <SEEDS.json> --out <results.json>");
    assert!(!out_path.is_empty(), "usage: prime_pivs --seeds <SEEDS.json> --out <results.json>");

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let master_seed = parse_hex_seed(&seeds_text, "master_seed", 0x68B0_2026_1225_9001);
    let volcano_seed = parse_hex_seed(&seeds_text, "volcano_seed", 0x68B1_0000_0001_0001);
    let cm_seed = parse_hex_seed(&seeds_text, "cm_seed", 0x68B1_0000_0002_0002);
    let rel_seed = parse_hex_seed(&seeds_text, "relation_seed", 0x68B2_0000_0001_0001);
    let ecdlp_seed = parse_hex_seed(&seeds_text, "ecdlp_seed", 0x68B2_0000_0002_0002);
    let census_seed = parse_hex_seed(&seeds_text, "census_seed", 0x68B3_0000_0001_0001);

    // =========================================================================
    // PANEL 1A: Exact Phi_2, Phi_3, Phi_5 Modular Polynomial Parity (12..20b)
    // =========================================================================
    let mut rng1a = SplitMix64::new(master_seed ^ 0x1A1A_1A1A);
    let phi_bits = [12u32, 14, 16, 18, 20];
    let mut p1a_total_2 = 0usize;
    let mut p1a_ok_2 = 0usize;
    let mut p1a_total_3 = 0usize;
    let mut p1a_ok_3 = 0usize;
    let mut p1a_total_5 = 0usize;
    let mut p1a_ok_5 = 0usize;
    let mut p1a_hom_checked = 0usize;
    let mut p1a_hom_ok = 0usize;
    let mut p1a_rows = Vec::new();

    for &bits in &phi_bits {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let span = hi - lo + 1;
        // Find 5 curves per bit size that collectively exhibit 2-, 3-, and 5-isogenies
        let mut found_for_bit = 0usize;
        let mut found_2 = 0usize;
        let mut found_3 = 0usize;
        let mut found_5 = 0usize;
        while found_for_bit < 5 || found_2 < 5 || found_3 < 5 || found_5 < 5 {
            let cand_p = (lo + rng1a.gen_range(span)) | 1;
            if cand_p <= 13 || !is_prime_u64(cand_p) {
                continue;
            }
            let a = 1 + rng1a.gen_range(cand_p - 1);
            let b = 1 + rng1a.gen_range(cand_p - 1);
            let Some(c) = Curve::new(cand_p, a, b) else {
                continue;
            };
            let j0 = c.j_invariant();
            if j0 == 0 || j0 == 1728 % cand_p {
                continue;
            }
            let mut used = false;
            let pts: Vec<_> = (0..4).map(|_| c.random_point(&mut rng1a)).collect();

            if found_2 < 5 {
                let r2 = find_roots_fp(&c.cubic_poly(), cand_p);
                if let Some(&x0) = r2.first() {
                    let v2 = Velu2Map::build(c, x0);
                    let jp = v2.codomain.j_invariant();
                    let phi_ok = phi_ell_eval(2, j0, jp, cand_p) == 0;
                    let hom_ok = v2.eval(c.add(pts[0], pts[1]))
                        == v2.codomain.add(v2.eval(pts[0]), v2.eval(pts[1]))
                        && v2.codomain.is_on_curve(v2.eval(pts[2]));
                    p1a_total_2 += 1;
                    if phi_ok {
                        p1a_ok_2 += 1;
                    }
                    p1a_hom_checked += 1;
                    if hom_ok {
                        p1a_hom_ok += 1;
                    }
                    p1a_rows.push(format!(
                        "{{\"bits\":{bits},\"p\":{cand_p},\"ell\":2,\"j\":{j0},\"j_prime\":{jp},\"phi_zero\":{phi_ok},\"hom_ok\":{hom_ok}}}"
                    ));
                    found_2 += 1;
                    used = true;
                }
            }
            if found_3 < 5 {
                let r3 = find_roots_fp(&c.psi_3(), cand_p);
                if let Some(&x0) = r3.first() {
                    let h = Poly::from_coeffs(vec![mod_neg(x0, cand_p), 1], cand_p);
                    if let Some(v3) = VeluOddMap::build(c, &h) {
                        let jp = v3.codomain.j_invariant();
                        let phi_ok = phi_ell_eval(3, j0, jp, cand_p) == 0;
                        let hom_ok = v3.eval(c.add(pts[0], pts[1]))
                            == v3.codomain.add(v3.eval(pts[0]), v3.eval(pts[1]))
                            && v3.codomain.is_on_curve(v3.eval(pts[2]));
                        p1a_total_3 += 1;
                        if phi_ok {
                            p1a_ok_3 += 1;
                        }
                        p1a_hom_checked += 1;
                        if hom_ok {
                            p1a_hom_ok += 1;
                        }
                        p1a_rows.push(format!(
                            "{{\"bits\":{bits},\"p\":{cand_p},\"ell\":3,\"j\":{j0},\"j_prime\":{jp},\"phi_zero\":{phi_ok},\"hom_ok\":{hom_ok}}}"
                        ));
                        found_3 += 1;
                        used = true;
                    }
                }
            }
            if found_5 < 5 {
                let v5s = find_velu5_isogenies(c, &pts);
                if let Some(v5) = v5s.first() {
                    let jp = v5.codomain.j_invariant();
                    let phi_ok = phi_ell_eval(5, j0, jp, cand_p) == 0;
                    let hom_ok = v5.eval(c.add(pts[0], pts[1]))
                        == v5.codomain.add(v5.eval(pts[0]), v5.eval(pts[1]))
                        && v5.codomain.is_on_curve(v5.eval(pts[2]));
                    p1a_total_5 += 1;
                    if phi_ok {
                        p1a_ok_5 += 1;
                    }
                    p1a_hom_checked += 1;
                    if hom_ok {
                        p1a_hom_ok += 1;
                    }
                    p1a_rows.push(format!(
                        "{{\"bits\":{bits},\"p\":{cand_p},\"ell\":5,\"j\":{j0},\"j_prime\":{jp},\"phi_zero\":{phi_ok},\"hom_ok\":{hom_ok}}}"
                    ));
                    found_5 += 1;
                    used = true;
                }
            }
            if used {
                found_for_bit += 1;
            }
        }
    }
    let p1a_total = p1a_total_2 + p1a_total_3 + p1a_total_5;
    let p1a_ok = p1a_ok_2 + p1a_ok_3 + p1a_ok_5;
    assert_eq!(p1a_ok, p1a_total, "Panel 1A Phi_ell failure");
    assert_eq!(p1a_hom_ok, p1a_hom_checked, "Panel 1A Velu hom failure");

    // =========================================================================
    // PANEL 1B: Complete 2- and 3-Isogeny Volcano Mapping (16 volcanoes)
    // =========================================================================
    let mut rng1b = SplitMix64::new(volcano_seed);
    let volcano_specs: [(u64, u32); 16] = [
        (2, 1),
        (2, 1),
        (2, 2),
        (2, 2),
        (2, 2),
        (2, 3),
        (2, 3),
        (2, 3),
        (3, 1),
        (3, 1),
        (3, 1),
        (3, 1),
        (3, 2),
        (3, 2),
        (3, 2),
        (3, 2),
    ];
    let mut p1b_rows = Vec::new();
    let mut p1b_exact = 0usize;
    for &(ell, target_h) in &volcano_specs {
        let (curve, n, t, f, dk) = build_volcano_curve(ell, target_h, &mut rng1b);
        let vs = map_volcano(curve.p, curve.j_invariant(), ell, n, t, f, dk)
            .expect("valid complete volcano");
        let matched = vs.theoretical_height == vs.empirical_height && vs.all_phi_verified;
        if matched {
            p1b_exact += 1;
        }
        p1b_rows.push(format!(
            "{{\"ell\":{},\"p\":{},\"start_j\":{},\"order\":{},\"trace\":{},\"conductor\":{},\"abs_d_k\":{},\"h_theory\":{},\"h_empirical\":{},\"total_nodes\":{},\"crater_nodes\":{},\"interior_nodes\":{},\"floor_nodes\":{},\"matched\":{}}}",
            vs.ell,
            vs.p,
            vs.start_j,
            vs.curve_order,
            vs.trace,
            vs.conductor,
            vs.abs_d_k,
            vs.theoretical_height,
            vs.empirical_height,
            vs.total_nodes,
            vs.crater_nodes,
            vs.interior_nodes,
            vs.floor_nodes,
            matched
        ));
    }
    assert_eq!(p1b_exact, volcano_specs.len(), "Panel 1B volcano height mismatch");

    // =========================================================================
    // PANEL 1C: Small-|D| Endomorphism & 2D Cornacchia/Babai Control (21 curves)
    // =========================================================================
    let mut rng1c = SplitMix64::new(cm_seed);
    let cm_discs = [3u64, 4, 7, 8, 11, 15, 19];
    let cm_bits = [14u32, 16, 18];
    let mut p1c_rows = Vec::new();
    let mut p1c_hilbert_ok = 0usize;
    let mut p1c_charpoly_ok = 0usize;
    let mut p1c_pts_total = 0usize;
    let mut p1c_pts_ok = 0usize;
    let mut p1c_babai_total = 0usize;
    let mut p1c_babai_ok = 0usize;
    let mut p1c_max_coord_ratio = 0.0f64;

    for &d_abs in &cm_discs {
        for &bits in &cm_bits {
            let cm = build_cm_curve(d_abs, bits, &mut rng1c);
            let h_ok = hilbert_class_eval(d_abs, cm.j, cm.curve.p) == 0;
            if h_ok {
                p1c_hilbert_ok += 1;
            }
            let lam2 = mod_mul(cm.lambda, cm.lambda, cm.n);
            let tr_term = if cm.endo_tr >= 0 {
                mod_mul(cm.endo_tr as u64, cm.lambda, cm.n)
            } else {
                mod_neg(mod_mul((-cm.endo_tr) as u64, cm.lambda, cm.n), cm.n)
            };
            let char_ok = mod_add(mod_sub(lam2, tr_term, cm.n), cm.endo_deg % cm.n, cm.n) == 0;
            if char_ok {
                p1c_charpoly_ok += 1;
            }
            let mut pts_ok = 0usize;
            for _ in 0..10 {
                let s = 1 + rng1c.gen_range(cm.n - 1);
                let pt = cm.curve.mul(s, cm.g);
                p1c_pts_total += 1;
                if cm.endo.eval(pt) == cm.curve.mul(cm.lambda, pt) {
                    pts_ok += 1;
                    p1c_pts_ok += 1;
                }
            }
            let phi_g = cm.endo.eval(cm.g);
            let sqrt_n = (cm.n as f64).sqrt();
            let mut babai_ok = 0usize;
            let mut max_ratio_curve = 0.0f64;
            for _ in 0..20 {
                let k = 1 + rng1c.gen_range(cm.n - 1);
                let (k1, k2) = cm.babai.decompose(k);
                let p1 = cm.curve.mul_signed(k1, cm.g);
                let p2 = cm.curve.mul_signed(k2, phi_g);
                let rec = cm.curve.add(p1, p2);
                let ratio = (k1.abs().max(k2.abs()) as f64) / sqrt_n;
                if ratio > max_ratio_curve {
                    max_ratio_curve = ratio;
                }
                if ratio > p1c_max_coord_ratio {
                    p1c_max_coord_ratio = ratio;
                }
                p1c_babai_total += 1;
                if rec == cm.curve.mul(k, cm.g) {
                    babai_ok += 1;
                    p1c_babai_ok += 1;
                }
            }
            p1c_rows.push(format!(
                "{{\"d_abs\":{},\"bits\":{},\"p\":{},\"n\":{},\"cofactor\":{},\"j\":{},\"endo_deg\":{},\"endo_tr\":{},\"lambda\":{},\"hilbert_ok\":{},\"charpoly_ok\":{},\"pts_ok\":{},\"babai_ok\":{},\"max_coord_over_sqrt_n\":{:.4}}}",
                cm.d_abs, cm.bits, cm.curve.p, cm.n, cm.cofactor, cm.j, cm.endo_deg, cm.endo_tr,
                cm.lambda, h_ok, char_ok, pts_ok, babai_ok, max_ratio_curve
            ));
        }
    }
    assert_eq!(p1c_hilbert_ok, 21);
    assert_eq!(p1c_charpoly_ok, 21);
    assert_eq!(p1c_pts_ok, p1c_pts_total);
    assert_eq!(p1c_babai_ok, p1c_babai_total);

    // =========================================================================
    // PANEL 2A: Endomorphism-Orbit / Volcano Factor Base Semaev Smoothness &
    //           Exact mod-N Rank Invariance (14 small-|D| curves + controls)
    // =========================================================================
    let mut rng2a = SplitMix64::new(rel_seed);
    let mut p2a_rows = Vec::new();
    let mut total_rels = 0usize;
    let mut total_push_exact = 0usize;
    let mut total_delta_rank = 0usize;

    let mut bx_m2_hits = 0usize;
    let mut bx_m2_exp = 0.0f64;
    let mut bphi_m2_hits = 0usize;
    let mut bphi_m2_exp = 0.0f64;
    let mut bvolc_m2_hits = 0usize;
    let mut bvolc_m2_exp = 0.0f64;
    let mut ord_m2_hits = 0usize;
    let mut ord_m2_exp = 0.0f64;

    let mut bx_m3_hits = 0usize;
    let mut bx_m3_exp = 0.0f64;
    let mut bphi_m3_hits = 0usize;
    let mut bphi_m3_exp = 0.0f64;
    let mut bvolc_m3_hits = 0usize;
    let mut bvolc_m3_exp = 0.0f64;
    let mut ord_m3_hits = 0usize;
    let mut ord_m3_exp = 0.0f64;

    for &bits in &[14u32, 16] {
        let fb_sz = if bits == 14 { 48usize } else { 84usize };
        let fb_m3_sz = if bits == 14 { 14usize } else { 22usize };
        let m2_tgts = 4000usize;
        let m3_tgts = 300usize;
        // Ordinary large-|D| control curve for this bit size
        let (ord_c, ord_n, _ord_t, ord_g) = sample_random_prime_order_curve(bits, &mut rng2a);
        let fb_ord = build_fb_plain_x(ord_c, 1, ord_n, fb_sz);
        let ev_ord = eval_semaev_smoothness(ord_c, ord_g, ord_n, &fb_ord, fb_m3_sz, m2_tgts, m3_tgts, &mut rng2a);
        ord_m2_hits += ev_ord.m2_hits;
        ord_m2_exp += ev_ord.m2_expected;
        ord_m3_hits += ev_ord.m3_hits;
        ord_m3_exp += ev_ord.m3_expected;

        for &d_abs in &cm_discs {
            let cm = build_cm_curve(d_abs, bits, &mut rng2a);
            let fb_x = build_fb_plain_x(cm.curve, cm.cofactor, cm.n, fb_sz);
            let (fb_phi, orbit_reps) = build_fb_phi_closed(&cm, fb_sz);
            let fb_volc = build_fb_volcano_guided(&cm, fb_sz);

            let ri = verify_phi_push_rank_invariance(&cm, &fb_phi, &orbit_reps, &mut rng2a);
            total_rels += ri.relations_collected;
            total_push_exact += ri.phi_push_exact_matches;
            total_delta_rank += ri.delta_rank;

            let ev_x = eval_semaev_smoothness(cm.curve, cm.g, cm.n, &fb_x, fb_m3_sz, m2_tgts, m3_tgts, &mut rng2a);
            let ev_phi = eval_semaev_smoothness(cm.curve, cm.g, cm.n, &fb_phi, fb_m3_sz, m2_tgts, m3_tgts, &mut rng2a);
            let ev_volc = eval_semaev_smoothness(cm.curve, cm.g, cm.n, &fb_volc, fb_m3_sz, m2_tgts, m3_tgts, &mut rng2a);

            bx_m2_hits += ev_x.m2_hits;
            bx_m2_exp += ev_x.m2_expected;
            bphi_m2_hits += ev_phi.m2_hits;
            bphi_m2_exp += ev_phi.m2_expected;
            bvolc_m2_hits += ev_volc.m2_hits;
            bvolc_m2_exp += ev_volc.m2_expected;

            bx_m3_hits += ev_x.m3_hits;
            bx_m3_exp += ev_x.m3_expected;
            bphi_m3_hits += ev_phi.m3_hits;
            bphi_m3_exp += ev_phi.m3_expected;
            bvolc_m3_hits += ev_volc.m3_hits;
            bvolc_m3_exp += ev_volc.m3_expected;

            p2a_rows.push(format!(
                "{{\"bits\":{bits},\"d_abs\":{d_abs},\"n\":{},\"fb_size\":{},\"rels\":{},\"push_exact\":{},\"rank_before\":{},\"rank_after\":{},\"delta_rank\":{},\"bx_m2_hits\":{},\"bx_m2_exp\":{:.2},\"bphi_m2_hits\":{},\"bphi_m2_exp\":{:.2},\"bvolc_m2_hits\":{},\"bvolc_m2_exp\":{:.2},\"bx_m3_hits\":{},\"bx_m3_exp\":{:.2},\"bphi_m3_hits\":{},\"bphi_m3_exp\":{:.2},\"bvolc_m3_hits\":{},\"bvolc_m3_exp\":{:.2}}}",
                cm.n, ev_x.fb_size, ri.relations_collected, ri.phi_push_exact_matches,
                ri.rank_before, ri.rank_after_push, ri.delta_rank,
                ev_x.m2_hits, ev_x.m2_expected, ev_phi.m2_hits, ev_phi.m2_expected,
                ev_volc.m2_hits, ev_volc.m2_expected, ev_x.m3_hits, ev_x.m3_expected,
                ev_phi.m3_hits, ev_phi.m3_expected, ev_volc.m3_hits, ev_volc.m3_expected
            ));
        }
    }
    assert_eq!(total_push_exact, total_rels, "phi-push relation mismatch");
    assert_eq!(total_delta_rank, 0, "nonzero delta_rank under phi-push!");

    let z_poisson = |obs: usize, exp: f64| -> f64 {
        if exp > 1e-9 {
            (obs as f64 - exp) / exp.sqrt()
        } else {
            0.0
        }
    };
    let bx_m2_z = z_poisson(bx_m2_hits, bx_m2_exp);
    let bphi_m2_z = z_poisson(bphi_m2_hits, bphi_m2_exp);
    let bvolc_m2_z = z_poisson(bvolc_m2_hits, bvolc_m2_exp);
    let ord_m2_z = z_poisson(ord_m2_hits, ord_m2_exp);
    let bx_m3_z = z_poisson(bx_m3_hits, bx_m3_exp);
    let bphi_m3_z = z_poisson(bphi_m3_hits, bphi_m3_exp);
    let bvolc_m3_z = z_poisson(bvolc_m3_hits, bvolc_m3_exp);
    let ord_m3_z = z_poisson(ord_m3_hits, ord_m3_exp);

    // =========================================================================
    // PANEL 2B: Live Small-|D| vs Ordinary Large-|D| ECDLP Shootout (14..22b)
    // =========================================================================
    let mut rng2b = SplitMix64::new(ecdlp_seed);
    let ecdlp_bits = [14u32, 16, 18, 20, 22];
    let n_targets = 32usize;
    let mut p2b_rows = Vec::new();
    let mut total_ecdlp_solves = 0usize;
    let mut total_ecdlp_verified = 0usize;

    // Collect log2(N) and log2(mean_steps / mean_ops30) per arm for OLS slopes
    let mut arm_log_n: Vec<Vec<f64>> = vec![Vec::new(); 6];
    let mut arm_log_steps: Vec<Vec<f64>> = vec![Vec::new(); 6];
    let mut arm_log_ops: Vec<Vec<f64>> = vec![Vec::new(); 6];
    // Arm indices:
    // 0: rho_std (ordinary)
    // 1: rho_neg (ordinary <-1>)
    // 2: rho_aut4 (|D|=4, |Aut|=4)
    // 3: rho_aut6 (|D|=3, |Aut|=6)
    // 4: rho_endo_deg23 (|D| in {7,8,11} pooled)
    // 5: bsgs_2d_endo (|D| in {3,4,7,8,11} pooled)

    let mut aut4_speedup_sum = 0.0f64;
    let mut aut6_speedup_sum = 0.0f64;
    let mut endo23_step_speedup_sum = 0.0f64;
    let mut endo23_ops_speedup_sum = 0.0f64;

    for &bits in &ecdlp_bits {
        // Build matched ordinary + |D| in {3, 4, 7, 8, 11} curves at this bit size
        let (ord_c, ord_n, _t, ord_g) = sample_random_prime_order_curve(bits, &mut rng2b);
        let cm3 = build_cm_curve(3, bits, &mut rng2b);
        let cm4 = build_cm_curve(4, bits, &mut rng2b);
        let cm7 = build_cm_curve(7, bits, &mut rng2b);
        let cm8 = build_cm_curve(8, bits, &mut rng2b);
        let cm11 = build_cm_curve(11, bits, &mut rng2b);

        // 0 & 1: rho_std and rho_neg on ordinary prime-order control
        let mut std_steps = 0u64;
        let mut std_ops = 0u64;
        let mut neg_steps = 0u64;
        let mut neg_ops = 0u64;
        for t_idx in 0..n_targets {
            let k = 1 + rng2b.gen_range(ord_n - 1);
            let q = ord_c.mul(k, ord_g);
            let s0 = solve_pollard_rho_w16(ord_c, ord_g, q, ord_n, RhoMode::Standard, None, rng2b.next_u64() ^ (t_idx as u64));
            let s1 = solve_pollard_rho_w16(ord_c, ord_g, q, ord_n, RhoMode::NegQuotient, None, rng2b.next_u64() ^ (t_idx as u64));
            total_ecdlp_solves += 2;
            if s0.verified && s0.k_rec == k {
                total_ecdlp_verified += 1;
            }
            if s1.verified && s1.k_rec == k {
                total_ecdlp_verified += 1;
            }
            std_steps += s0.steps;
            std_ops += s0.ops30;
            neg_steps += s1.steps;
            neg_ops += s1.ops30;
        }
        let std_ms = (std_steps as f64) / (n_targets as f64);
        let std_mo = (std_ops as f64) / (n_targets as f64);
        let neg_ms = (neg_steps as f64) / (n_targets as f64);
        let neg_mo = (neg_ops as f64) / (n_targets as f64);
        arm_log_n[0].push((ord_n as f64).log2());
        arm_log_steps[0].push(std_ms.log2());
        arm_log_ops[0].push(std_mo.log2());
        arm_log_n[1].push((ord_n as f64).log2());
        arm_log_steps[1].push(neg_ms.log2());
        arm_log_ops[1].push(neg_mo.log2());

        // 2: rho_aut4 vs matched rho_neg on |D|=4
        let i_root = match cm4.endo {
            EndoMap::AutI { i_root, .. } => i_root,
            _ => unreachable!(),
        };
        let mut aut4_steps = 0u64;
        let mut aut4_ops = 0u64;
        let mut cm4_neg_steps = 0u64;
        for t_idx in 0..n_targets {
            let k = 1 + rng2b.gen_range(cm4.n - 1);
            let q = cm4.curve.mul(k, cm4.g);
            let s_a4 = solve_pollard_rho_w16(
                cm4.curve,
                cm4.g,
                q,
                cm4.n,
                RhoMode::Aut4 {
                    i_root,
                    lam_i: cm4.lambda,
                },
                None,
                rng2b.next_u64() ^ (t_idx as u64),
            );
            let s_n4 = solve_pollard_rho_w16(
                cm4.curve,
                cm4.g,
                q,
                cm4.n,
                RhoMode::NegQuotient,
                None,
                rng2b.next_u64() ^ (t_idx as u64),
            );
            total_ecdlp_solves += 2;
            if s_a4.verified && s_a4.k_rec == k {
                total_ecdlp_verified += 1;
            }
            if s_n4.verified && s_n4.k_rec == k {
                total_ecdlp_verified += 1;
            }
            aut4_steps += s_a4.steps;
            aut4_ops += s_a4.ops30;
            cm4_neg_steps += s_n4.steps;
        }
        let aut4_ms = (aut4_steps as f64) / (n_targets as f64);
        let aut4_mo = (aut4_ops as f64) / (n_targets as f64);
        let cm4_neg_ms = (cm4_neg_steps as f64) / (n_targets as f64);
        let aut4_sp = cm4_neg_ms / aut4_ms;
        aut4_speedup_sum += aut4_sp;
        arm_log_n[2].push((cm4.n as f64).log2());
        arm_log_steps[2].push(aut4_ms.log2());
        arm_log_ops[2].push(aut4_mo.log2());

        // 3: rho_aut6 vs matched rho_neg on |D|=3
        let zeta3 = match cm3.endo {
            EndoMap::AutZeta3 { zeta3, .. } => zeta3,
            _ => unreachable!(),
        };
        let mut aut6_steps = 0u64;
        let mut aut6_ops = 0u64;
        let mut cm3_neg_steps = 0u64;
        for t_idx in 0..n_targets {
            let k = 1 + rng2b.gen_range(cm3.n - 1);
            let q = cm3.curve.mul(k, cm3.g);
            let s_a6 = solve_pollard_rho_w16(
                cm3.curve,
                cm3.g,
                q,
                cm3.n,
                RhoMode::Aut6 {
                    zeta3,
                    lam_z: cm3.lambda,
                },
                None,
                rng2b.next_u64() ^ (t_idx as u64),
            );
            let s_n3 = solve_pollard_rho_w16(
                cm3.curve,
                cm3.g,
                q,
                cm3.n,
                RhoMode::NegQuotient,
                None,
                rng2b.next_u64() ^ (t_idx as u64),
            );
            total_ecdlp_solves += 2;
            if s_a6.verified && s_a6.k_rec == k {
                total_ecdlp_verified += 1;
            }
            if s_n3.verified && s_n3.k_rec == k {
                total_ecdlp_verified += 1;
            }
            aut6_steps += s_a6.steps;
            aut6_ops += s_a6.ops30;
            cm3_neg_steps += s_n3.steps;
        }
        let aut6_ms = (aut6_steps as f64) / (n_targets as f64);
        let aut6_mo = (aut6_ops as f64) / (n_targets as f64);
        let cm3_neg_ms = (cm3_neg_steps as f64) / (n_targets as f64);
        let aut6_sp = cm3_neg_ms / aut6_ms;
        aut6_speedup_sum += aut6_sp;
        arm_log_n[3].push((cm3.n as f64).log2());
        arm_log_steps[3].push(aut6_ms.log2());
        arm_log_ops[3].push(aut6_mo.log2());

        // 4: rho_endo_deg23 vs matched rho_neg on |D| in {7, 8, 11}
        let deg23_curves = [&cm7, &cm8, &cm11];
        let mut e23_steps = 0u64;
        let mut e23_ops = 0u64;
        let mut e23_base_steps = 0u64;
        let mut e23_base_ops = 0u64;
        let mut e23_log_n_sum = 0.0f64;
        let e23_tgts_each = 16usize;
        for cm in &deg23_curves {
            e23_log_n_sum += (cm.n as f64).log2();
            for t_idx in 0..e23_tgts_each {
                let k = 1 + rng2b.gen_range(cm.n - 1);
                let q = cm.curve.mul(k, cm.g);
                let s_e = solve_pollard_rho_w16(
                    cm.curve,
                    cm.g,
                    q,
                    cm.n,
                    RhoMode::EndoDeg23,
                    Some((&cm.endo, cm.lambda)),
                    rng2b.next_u64() ^ (t_idx as u64),
                );
                let s_b = solve_pollard_rho_w16(
                    cm.curve,
                    cm.g,
                    q,
                    cm.n,
                    RhoMode::NegQuotient,
                    None,
                    rng2b.next_u64() ^ (t_idx as u64),
                );
                total_ecdlp_solves += 2;
                if s_e.verified && s_e.k_rec == k {
                    total_ecdlp_verified += 1;
                }
                if s_b.verified && s_b.k_rec == k {
                    total_ecdlp_verified += 1;
                }
                e23_steps += s_e.steps;
                e23_ops += s_e.ops30;
                e23_base_steps += s_b.steps;
                e23_base_ops += s_b.ops30;
            }
        }
        let e23_cnt = (deg23_curves.len() * e23_tgts_each) as f64;
        let e23_ms = (e23_steps as f64) / e23_cnt;
        let e23_mo = (e23_ops as f64) / e23_cnt;
        let e23_bms = (e23_base_steps as f64) / e23_cnt;
        let e23_bmo = (e23_base_ops as f64) / e23_cnt;
        let e23_step_sp = e23_bms / e23_ms;
        let e23_ops_sp = e23_bmo / e23_mo;
        endo23_step_speedup_sum += e23_step_sp;
        endo23_ops_speedup_sum += e23_ops_sp;
        arm_log_n[4].push(e23_log_n_sum / (deg23_curves.len() as f64));
        arm_log_steps[4].push(e23_ms.log2());
        arm_log_ops[4].push(e23_mo.log2());

        // 5: 2D endomorphism-coordinate BSGS across |D| in {3, 4, 7, 8, 11}
        let all_cm = [&cm3, &cm4, &cm7, &cm8, &cm11];
        let mut bsgs_steps = 0u64;
        let mut bsgs_ops = 0u64;
        let mut bsgs_log_n_sum = 0.0f64;
        let bsgs_tgts_each = 8usize;
        for cm in &all_cm {
            bsgs_log_n_sum += (cm.n as f64).log2();
            let phi_g = cm.endo.eval(cm.g);
            for _ in 0..bsgs_tgts_each {
                let k = 1 + rng2b.gen_range(cm.n - 1);
                let q = cm.curve.mul(k, cm.g);
                let sb = solve_bsgs_2d_endo(cm.curve, cm.g, phi_g, q, &cm.babai);
                total_ecdlp_solves += 1;
                if sb.verified && sb.k_rec == k {
                    total_ecdlp_verified += 1;
                }
                bsgs_steps += sb.steps;
                bsgs_ops += sb.ops30;
            }
        }
        let bsgs_cnt = (all_cm.len() * bsgs_tgts_each) as f64;
        let bsgs_ms = (bsgs_steps as f64) / bsgs_cnt;
        let bsgs_mo = (bsgs_ops as f64) / bsgs_cnt;
        arm_log_n[5].push(bsgs_log_n_sum / (all_cm.len() as f64));
        arm_log_steps[5].push(bsgs_ms.log2());
        arm_log_ops[5].push(bsgs_mo.log2());

        p2b_rows.push(format!(
            "{{\"bits\":{bits},\"ord_n\":{ord_n},\"rho_std_steps\":{std_ms:.2},\"rho_std_ops30\":{std_mo:.1},\"rho_neg_steps\":{neg_ms:.2},\"rho_neg_ops30\":{neg_mo:.1},\"rho_aut4_steps\":{aut4_ms:.2},\"rho_aut4_ops30\":{aut4_mo:.1},\"rho_aut4_speedup_vs_neg\":{aut4_sp:.4},\"rho_aut6_steps\":{aut6_ms:.2},\"rho_aut6_ops30\":{aut6_mo:.1},\"rho_aut6_speedup_vs_neg\":{aut6_sp:.4},\"rho_endo23_steps\":{e23_ms:.2},\"rho_endo23_ops30\":{e23_mo:.1},\"rho_endo23_step_speedup\":{e23_step_sp:.4},\"rho_endo23_ops_speedup\":{e23_ops_sp:.4},\"bsgs_2d_steps\":{bsgs_ms:.2},\"bsgs_2d_ops30\":{bsgs_mo:.1}}}"
        ));
    }
    assert_eq!(
        total_ecdlp_verified, total_ecdlp_solves,
        "Panel 2B ECDLP verification failure!"
    );

    let mean_aut4_speedup = aut4_speedup_sum / (ecdlp_bits.len() as f64);
    let mean_aut6_speedup = aut6_speedup_sum / (ecdlp_bits.len() as f64);
    let mean_endo23_step_speedup = endo23_step_speedup_sum / (ecdlp_bits.len() as f64);
    let mean_endo23_ops_speedup = endo23_ops_speedup_sum / (ecdlp_bits.len() as f64);

    let arm_names = [
        "rho_std",
        "rho_neg",
        "rho_aut4",
        "rho_aut6",
        "rho_endo_deg23",
        "bsgs_2d_endo",
    ];
    let mut ols_steps_json = Vec::new();
    let mut ols_ops_json = Vec::new();
    for a in 0..6 {
        let fs = ols_fit(&arm_log_n[a], &arm_log_steps[a]);
        let fo = ols_fit(&arm_log_n[a], &arm_log_ops[a]);
        ols_steps_json.push(format!(
            "\"{}\":{{\"slope\":{:.4},\"intercept\":{:.4},\"r2\":{:.5},\"ci95\":[{:.4},{:.4}]}}",
            arm_names[a], fs.slope, fs.intercept, fs.r2, fs.ci95_lo, fs.ci95_hi
        ));
        ols_ops_json.push(format!(
            "\"{}\":{{\"slope\":{:.4},\"intercept\":{:.4},\"r2\":{:.5},\"ci95\":[{:.4},{:.4}]}}",
            arm_names[a], fo.slope, fo.intercept, fo.r2, fo.ci95_lo, fo.ci95_hi
        ));
    }

    // =========================================================================
    // PANEL 3: Generic Prime-Order E(F_p) Fundamental Discriminant Census &
    //          Endomorphism-Degree Floor (12..24b, 50 curves/bit = 350 curves)
    // =========================================================================
    let mut rng3 = SplitMix64::new(census_seed);
    let census_bits = [12u32, 14, 16, 18, 20, 22, 24];
    let curves_per_bit = 50usize;
    let mut p3_rows = Vec::new();
    let mut p3_total_curves = 0usize;
    let mut p3_f1_count = 0usize;
    let mut p3_fle4_count = 0usize;
    let mut p3_small_d_16_24 = 0usize;
    let mut p3_log_p_med = Vec::new();
    let mut p3_log_dk_med = Vec::new();
    let mut p3_log_deg_exact_med = Vec::new();
    let mut p3_log_deg_sqrt_med = Vec::new();

    for &bits in &census_bits {
        let mut dk_vals = Vec::with_capacity(curves_per_bit);
        let mut ratio_vals = Vec::with_capacity(curves_per_bit);
        let mut deg_exact_vals = Vec::with_capacity(curves_per_bit);
        let mut deg_sqrt_vals = Vec::with_capacity(curves_per_bit);
        let mut p_vals = Vec::with_capacity(curves_per_bit);
        let mut f1_bit = 0usize;
        let mut fle4_bit = 0usize;
        let mut min_dk = u64::MAX;
        let mut max_f = 0u64;

        for _ in 0..curves_per_bit {
            let (c, _n, t, _g) = sample_random_prime_order_curve(bits, &mut rng3);
            let t_abs = t.unsigned_abs();
            let delta_abs = 4 * c.p - t_abs * t_abs;
            let (f, dk) = fundamental_discriminant(delta_abs);
            assert_eq!(f * f * dk, delta_abs);
            p3_total_curves += 1;
            if f == 1 {
                f1_bit += 1;
                p3_f1_count += 1;
            }
            if f <= 4 {
                fle4_bit += 1;
                p3_fle4_count += 1;
            }
            if bits >= 16 && dk <= 19 {
                p3_small_d_16_24 += 1;
            }
            if dk < min_dk {
                min_dk = dk;
            }
            if f > max_f {
                max_f = f;
            }
            let deg_exact = dk.div_ceil(4) as f64;
            let deg_sqrt = (dk as f64).sqrt() / 2.0;
            p_vals.push(c.p as f64);
            dk_vals.push(dk as f64);
            ratio_vals.push((dk as f64) / (c.p as f64));
            deg_exact_vals.push(deg_exact);
            deg_sqrt_vals.push(deg_sqrt);
        }

        let med_p = median_f64(&mut p_vals);
        let med_dk = median_f64(&mut dk_vals);
        let med_ratio = median_f64(&mut ratio_vals);
        let med_deg_exact = median_f64(&mut deg_exact_vals);
        let med_deg_sqrt = median_f64(&mut deg_sqrt_vals);
        p3_log_p_med.push(med_p.log2());
        p3_log_dk_med.push(med_dk.log2());
        p3_log_deg_exact_med.push(med_deg_exact.log2());
        p3_log_deg_sqrt_med.push(med_deg_sqrt.log2());

        p3_rows.push(format!(
            "{{\"bits\":{bits},\"curves\":{curves_per_bit},\"median_p\":{med_p:.1},\"median_abs_d_k\":{med_dk:.1},\"median_dk_over_p\":{med_ratio:.4},\"min_abs_d_k\":{min_dk},\"f_eq_1_frac\":{:.4},\"f_le_4_frac\":{:.4},\"max_conductor\":{max_f},\"median_deg_floor_exact\":{med_deg_exact:.1},\"median_deg_floor_sqrt\":{med_deg_sqrt:.2}}}",
            (f1_bit as f64) / (curves_per_bit as f64),
            (fle4_bit as f64) / (curves_per_bit as f64)
        ));
    }

    let dk_ols = ols_fit(&p3_log_p_med, &p3_log_dk_med);
    let deg_exact_ols = ols_fit(&p3_log_p_med, &p3_log_deg_exact_med);
    let deg_sqrt_ols = ols_fit(&p3_log_p_med, &p3_log_deg_sqrt_med);
    let p3_f1_frac = (p3_f1_count as f64) / (p3_total_curves as f64);
    let p3_fle4_frac = (p3_fle4_count as f64) / (p3_total_curves as f64);

    let wall_s = t0.elapsed().as_secs_f64();

    // =========================================================================
    // Emit results.json
    // =========================================================================
    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-ISOGENY-VOLCANO-SMALL-DISCRIMINANT-20261225\",\n\
  \"spec_id\": \"EXP-PIVS-001\",\n\
  \"wall_s\": {wall_s:.4},\n\
  \"panel1_summary\": {{\n\
    \"phi_total_isogenies\": {p1a_total},\n\
    \"phi_verified_isogenies\": {p1a_ok},\n\
    \"phi2_verified\": {p1a_ok_2},\n\
    \"phi3_verified\": {p1a_ok_3},\n\
    \"phi5_verified\": {p1a_ok_5},\n\
    \"velu_hom_checked\": {p1a_hom_checked},\n\
    \"velu_hom_ok\": {p1a_hom_ok},\n\
    \"volcanoes_total\": {},\n\
    \"volcanoes_height_exact\": {p1b_exact},\n\
    \"cm_curves_total\": 21,\n\
    \"cm_hilbert_ok\": {p1c_hilbert_ok},\n\
    \"cm_charpoly_ok\": {p1c_charpoly_ok},\n\
    \"cm_eigen_pts_total\": {p1c_pts_total},\n\
    \"cm_eigen_pts_ok\": {p1c_pts_ok},\n\
    \"cm_babai_total\": {p1c_babai_total},\n\
    \"cm_babai_ok\": {p1c_babai_ok},\n\
    \"cm_babai_max_coord_over_sqrt_n\": {p1c_max_coord_ratio:.4}\n\
  }},\n\
  \"panel1a_rows\": [{}],\n\
  \"panel1b_rows\": [{}],\n\
  \"panel1c_rows\": [{}],\n\
  \"panel2_summary\": {{\n\
    \"relation_curves\": 14,\n\
    \"relations_collected\": {total_rels},\n\
    \"phi_push_exact_matches\": {total_push_exact},\n\
    \"total_delta_rank\": {total_delta_rank},\n\
    \"semaev_pooled\": {{\n\
      \"bx_m2\": {{\"hits\": {bx_m2_hits}, \"expected\": {bx_m2_exp:.2}, \"z\": {bx_m2_z:.3}}},\n\
      \"bphi_m2\": {{\"hits\": {bphi_m2_hits}, \"expected\": {bphi_m2_exp:.2}, \"z\": {bphi_m2_z:.3}}},\n\
      \"bvolc_m2\": {{\"hits\": {bvolc_m2_hits}, \"expected\": {bvolc_m2_exp:.2}, \"z\": {bvolc_m2_z:.3}}},\n\
      \"ord_m2\": {{\"hits\": {ord_m2_hits}, \"expected\": {ord_m2_exp:.2}, \"z\": {ord_m2_z:.3}}},\n\
      \"bx_m3\": {{\"hits\": {bx_m3_hits}, \"expected\": {bx_m3_exp:.2}, \"z\": {bx_m3_z:.3}}},\n\
      \"bphi_m3\": {{\"hits\": {bphi_m3_hits}, \"expected\": {bphi_m3_exp:.2}, \"z\": {bphi_m3_z:.3}}},\n\
      \"bvolc_m3\": {{\"hits\": {bvolc_m3_hits}, \"expected\": {bvolc_m3_exp:.2}, \"z\": {bvolc_m3_z:.3}}},\n\
      \"ord_m3\": {{\"hits\": {ord_m3_hits}, \"expected\": {ord_m3_exp:.2}, \"z\": {ord_m3_z:.3}}}\n\
    }},\n\
    \"ecdlp_total_solves\": {total_ecdlp_solves},\n\
    \"ecdlp_verified_solves\": {total_ecdlp_verified},\n\
    \"mean_aut4_speedup_vs_neg\": {mean_aut4_speedup:.4},\n\
    \"mean_aut6_speedup_vs_neg\": {mean_aut6_speedup:.4},\n\
    \"mean_endo23_step_speedup_vs_neg\": {mean_endo23_step_speedup:.4},\n\
    \"mean_endo23_ops_speedup_vs_neg\": {mean_endo23_ops_speedup:.4},\n\
    \"ols_steps\": {{{}}},\n\
    \"ols_ops30\": {{{}}}\n\
  }},\n\
  \"panel2a_rows\": [{}],\n\
  \"panel2b_rows\": [{}],\n\
  \"panel3_summary\": {{\n\
    \"total_curves\": {p3_total_curves},\n\
    \"f_eq_1_count\": {p3_f1_count},\n\
    \"f_eq_1_frac\": {p3_f1_frac:.4},\n\
    \"f_le_4_count\": {p3_fle4_count},\n\
    \"f_le_4_frac\": {p3_fle4_frac:.4},\n\
    \"small_d_le19_in_16_24b\": {p3_small_d_16_24},\n\
    \"median_dk_ols\": {{\"slope\": {:.4}, \"intercept\": {:.4}, \"r2\": {:.5}, \"ci95\": [{:.4}, {:.4}]}},\n\
    \"median_deg_exact_ols\": {{\"slope\": {:.4}, \"intercept\": {:.4}, \"r2\": {:.5}, \"ci95\": [{:.4}, {:.4}]}},\n\
    \"median_deg_sqrt_ols\": {{\"slope\": {:.4}, \"intercept\": {:.4}, \"r2\": {:.5}, \"ci95\": [{:.4}, {:.4}]}}\n\
  }},\n\
  \"panel3_rows\": [{}]\n\
}}\n",
        volcano_specs.len(),
        p1a_rows.join(","),
        p1b_rows.join(","),
        p1c_rows.join(","),
        ols_steps_json.join(","),
        ols_ops_json.join(","),
        p2a_rows.join(","),
        p2b_rows.join(","),
        dk_ols.slope, dk_ols.intercept, dk_ols.r2, dk_ols.ci95_lo, dk_ols.ci95_hi,
        deg_exact_ols.slope, deg_exact_ols.intercept, deg_exact_ols.r2, deg_exact_ols.ci95_lo, deg_exact_ols.ci95_hi,
        deg_sqrt_ols.slope, deg_sqrt_ols.intercept, deg_sqrt_ols.r2, deg_sqrt_ols.ci95_lo, deg_sqrt_ols.ci95_hi,
        p3_rows.join(",")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, json).expect("write results.json");
    println!(
        "Wave 68B done in {:.3}s | P1: Phi={}/{}, Volc={}/{}, CM=21/21, Babai={}/{} | P2: Rels={}, dRank={}, ECDLP={}/{} | P3: {} curves, f<=4 {:.1}%",
        wall_s, p1a_ok, p1a_total, p1b_exact, volcano_specs.len(), p1c_babai_ok, p1c_babai_total,
        total_rels, total_delta_rank, total_ecdlp_verified, total_ecdlp_solves,
        p3_total_curves, 100.0 * p3_fle4_frac
    );
}
