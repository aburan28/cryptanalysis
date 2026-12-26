#![forbid(unsafe_code)]

use g33_cp_eval::{
    build_s5_cp_factor, find_cofactor8_curve, find_prime_order_curve, run_cp_rank6_s4, run_cp_s5,
    run_cyclefree_pollard_rho, run_direct_secant_mitm, sample_factor_base, FpOps, Point, Rng,
};
use std::collections::BTreeSet;
use std::env;
use std::fs;

fn digest_relations(rels: &BTreeSet<g33_cp_eval::RelationKey>) -> u64 {
    // Simple deterministic FNV-1a 64-bit digest for exact parity & A/A verification
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for r in rels {
        for &x in &[r.i as u64, r.j as u64, r.k as u64, r.l as u64, r.signs as u64] {
            h ^= x;
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
    }
    h
}

fn ops_per_rel(ops: &FpOps, rel_count: usize, inv_weight: u64) -> f64 {
    if rel_count == 0 {
        ops.charged_eq_muls(inv_weight) as f64
    } else {
        ops.charged_eq_muls(inv_weight) as f64 / rel_count as f64
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--output" && i + 1 < args.len() {
            out_path = Some(args[i + 1].clone());
            i += 2;
        } else {
            i += 1;
        }
    }

    let primes: [u64; 4] = [1009, 4099, 16411, 65537];
    let v_sizes: [usize; 4] = [8, 12, 16, 24];
    let inv_w: u64 = 10;
    let fb_seed_base: u64 = 33009001;
    let target_seed_base: u64 = 33009101;
    let rho_seed_base: u64 = 33009201;
    let rho_trials: usize = 3;

    let mut rank_checks_json = Vec::new();
    let mut s4_rows_json = Vec::new();
    let mut s5_rows_json = Vec::new();
    let mut rho_rows_json = Vec::new();

    // Falsifier tracking
    let mut cp_s4_beats_dir_primes: BTreeSet<u64> = BTreeSet::new();
    let mut cp_s5_beats_dir_primes: BTreeSet<u64> = BTreeSet::new();
    let mut cp_beats_rho_primes: BTreeSet<u64> = BTreeSet::new();
    let mut all_parity_ok = true;
    let mut all_ranks_ok = true;
    let mut all_rho_ok = true;

    for (pi, &p) in primes.iter().enumerate() {
        // --- Cofactor-8 curve: verify exact S_5 torsion rank drops & run torsion-target evaluators ---
        let (c8, t8, t4, t2) = find_cofactor8_curve(p);
        let gen_base = sample_factor_base(&c8, 8, target_seed_base + pi as u64);
        let x_gen = match gen_base[0] { Point::Aff(x, _) => x, _ => unreachable!() };
        let x_t2 = match t2 { Point::Aff(x, _) => x, _ => unreachable!() };
        let x_t4 = match t4 { Point::Aff(x, _) => x, _ => unreachable!() };
        let x_t8 = match t8 { Point::Aff(x, _) => x, _ => unreachable!() };

        let mut dummy = FpOps::default();
        let (rg, _, _) = build_s5_cp_factor(&c8, x_gen, &mut dummy);
        let (r2, _, _) = build_s5_cp_factor(&c8, x_t2, &mut dummy);
        let (r4, _, _) = build_s5_cp_factor(&c8, x_t4, &mut dummy);
        let (r8, _, _) = build_s5_cp_factor(&c8, x_t8, &mut dummy);
        let ranks_ok = rg == 15 && r2 == 15 && r4 == 6 && r8 == 13;
        if !ranks_ok {
            all_ranks_ok = false;
        }
        rank_checks_json.push(format!(
            "{{\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"s4_rank\":6,\"s5_rank_generic\":{},\"s5_rank_ord2\":{},\"s5_rank_ord4\":{},\"s5_rank_ord8\":{},\"ok\":{}}}",
            p, c8.a, c8.b, c8.n, rg, r2, r4, r8, ranks_ok
        ));

        // Run S_5 torsion-drop positive checks (generic, ord4, ord8) at |V| = 12
        let base_c8 = sample_factor_base(&c8, 12, fb_seed_base + 100 + pi as u64);
        for &(label, tgt) in &[("generic", gen_base[0]), ("ord4", t4), ("ord8", t8)] {
            let (rel_cp, ops_cp, rank_used, hits) = run_cp_s5(&c8, &base_c8, tgt);
            let (rel_dir, ops_dir) = run_direct_secant_mitm(&c8, &base_c8, tgt);
            let parity_ok = rel_cp == rel_dir;
            if !parity_ok {
                all_parity_ok = false;
            }
            let cp_opr = ops_per_rel(&ops_cp, rel_cp.len(), inv_w);
            let dir_opr = ops_per_rel(&ops_dir, rel_dir.len(), inv_w);
            s5_rows_json.push(format!(
                "{{\"p\":{},\"curve\":\"cofactor8\",\"target_class\":\"{}\",\"v\":12,\"rank\":{},\"zero_hits\":{},\"relations\":{},\"parity_ok\":{},\"digest\":\"{:016x}\",\"cp_ops\":{},\"dir_ops\":{},\"cp_eq_muls_per_rel\":{:.2},\"dir_eq_muls_per_rel\":{:.2}}}",
                p, label, rank_used, hits, rel_cp.len(), parity_ok, digest_relations(&rel_cp),
                ops_cp.to_json(inv_w), ops_dir.to_json(inv_w), cp_opr, dir_opr
            ));
        }

        // --- Prime-order curve: S_4, generic S_5, direct MITM, and blind Pollard rho ---
        let (cp, g) = find_prime_order_curve(p);
        let mut s4_v24_cp_ops = 0u64;

        for (vi, &v) in v_sizes.iter().enumerate() {
            let base = sample_factor_base(&cp, v, fb_seed_base + (pi * 10 + vi) as u64);
            let (rel_cp4, ops_cp4, hits4) = run_cp_rank6_s4(&cp, &base);
            let (rel_dir4, ops_dir4) = run_direct_secant_mitm(&cp, &base, Point::Inf);
            let parity_ok = rel_cp4 == rel_dir4;
            if !parity_ok {
                all_parity_ok = false;
            }
            let cp_opr = ops_per_rel(&ops_cp4, rel_cp4.len(), inv_w);
            let dir_opr = ops_per_rel(&ops_dir4, rel_dir4.len(), inv_w);
            if p >= 4099 && v == 16 && cp_opr < dir_opr {
                cp_s4_beats_dir_primes.insert(p);
            }
            if v == 24 {
                s4_v24_cp_ops = ops_cp4.charged_eq_muls(inv_w);
            }
            s4_rows_json.push(format!(
                "{{\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"v\":{},\"m\":{},\"zero_hits\":{},\"relations\":{},\"parity_ok\":{},\"digest\":\"{:016x}\",\"cp_ops\":{},\"dir_ops\":{},\"cp_eq_muls_per_rel\":{:.2},\"dir_eq_muls_per_rel\":{:.2}}}",
                p, cp.a, cp.b, cp.n, v, v * (v - 1) / 2, hits4, rel_cp4.len(), parity_ok,
                digest_relations(&rel_cp4), ops_cp4.to_json(inv_w), ops_dir4.to_json(inv_w), cp_opr, dir_opr
            ));

            // Prime-order S_5 generic at |V| in {8, 12, 16} (skip 24 to keep runtime crisp)
            if v <= 16 {
                let target_pt = cp.mul_raw(7 + vi as u64, g);
                let (rel_cp5, ops_cp5, rank5, hits5) = run_cp_s5(&cp, &base, target_pt);
                let (rel_dir5, ops_dir5) = run_direct_secant_mitm(&cp, &base, target_pt);
                let p5_ok = rel_cp5 == rel_dir5;
                if !p5_ok {
                    all_parity_ok = false;
                }
                let cp5_opr = ops_per_rel(&ops_cp5, rel_cp5.len(), inv_w);
                let dir5_opr = ops_per_rel(&ops_dir5, rel_dir5.len(), inv_w);
                if p >= 4099 && v == 16 && cp5_opr < dir5_opr {
                    cp_s5_beats_dir_primes.insert(p);
                }
                s5_rows_json.push(format!(
                    "{{\"p\":{},\"curve\":\"prime\",\"target_class\":\"generic\",\"v\":{},\"rank\":{},\"zero_hits\":{},\"relations\":{},\"parity_ok\":{},\"digest\":\"{:016x}\",\"cp_ops\":{},\"dir_ops\":{},\"cp_eq_muls_per_rel\":{:.2},\"dir_eq_muls_per_rel\":{:.2}}}",
                    p, v, rank5, hits5, rel_cp5.len(), p5_ok, digest_relations(&rel_cp5),
                    ops_cp5.to_json(inv_w), ops_dir5.to_json(inv_w), cp5_opr, dir5_opr
                ));
            }
        }

        // Blind cycle-free Pollard rho trials on prime-order curve
        let mut rho_sum_eq_muls = 0u64;
        for t in 0..rho_trials {
            let mut rng = Rng::new(rho_seed_base + (pi * 100 + t) as u64);
            let secret = rng.gen_range(cp.n - 2) + 2;
            let q = cp.mul_raw(secret, g);
            let (found, ops_rho, steps, dp_size) =
                run_cyclefree_pollard_rho(&cp, g, q, rho_seed_base + 1000 + (pi * 100 + t) as u64, 16);
            let ok = found == Some(secret);
            if !ok {
                all_rho_ok = false;
            }
            rho_sum_eq_muls += ops_rho.charged_eq_muls(inv_w);
            rho_rows_json.push(format!(
                "{{\"p\":{},\"order\":{},\"trial\":{},\"secret\":{},\"recovered\":{},\"ok\":{},\"steps\":{},\"dp_table\":{},\"rho_ops\":{}}}",
                p, cp.n, t, secret,
                found.map_or("null".to_string(), |x| x.to_string()),
                ok, steps, dp_size, ops_rho.to_json(inv_w)
            ));
        }
        let rho_mean_eq_muls = rho_sum_eq_muls as f64 / rho_trials as f64;
        if p >= 16411 && (s4_v24_cp_ops as f64) < rho_mean_eq_muls {
            cp_beats_rho_primes.insert(p);
        }
    }

    let falsified = cp_s4_beats_dir_primes.len() >= 2
        || cp_s5_beats_dir_primes.len() >= 2
        || !cp_beats_rho_primes.is_empty();

    let json = format!(
        "{{\n  \"experiment_id\": \"G33-009-CP-EVALUATOR-20261222\",\n  \"all_ranks_ok\": {},\n  \"all_parity_ok\": {},\n  \"all_rho_ok\": {},\n  \"falsifier_triggered\": {},\n  \"cp_s4_beats_dir_primes\": {:?},\n  \"cp_s5_beats_dir_primes\": {:?},\n  \"cp_beats_rho_primes\": {:?},\n  \"rank_checks\": [\n    {}\n  ],\n  \"s4_results\": [\n    {}\n  ],\n  \"s5_results\": [\n    {}\n  ],\n  \"rho_results\": [\n    {}\n  ]\n}}\n",
        all_ranks_ok,
        all_parity_ok,
        all_rho_ok,
        falsified,
        cp_s4_beats_dir_primes.iter().collect::<Vec<_>>(),
        cp_s5_beats_dir_primes.iter().collect::<Vec<_>>(),
        cp_beats_rho_primes.iter().collect::<Vec<_>>(),
        rank_checks_json.join(",\n    "),
        s4_rows_json.join(",\n    "),
        s5_rows_json.join(",\n    "),
        rho_rows_json.join(",\n    "),
    );

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("failed to write output JSON");
        eprintln!("Wrote {} (ranks_ok={}, parity_ok={}, rho_ok={}, falsifier_triggered={})",
            path, all_ranks_ok, all_parity_ok, all_rho_ok, falsified);
    } else {
        print!("{}", json);
    }
}
