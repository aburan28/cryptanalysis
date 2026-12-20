#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;

use s4_cdcl_tower::cnf::{build_cnf_instance, decode_word, Arm};
use s4_cdcl_tower::fp::{
    eval_s3, kummer_subgroup, random_factor_base, select_curve, select_targets,
};
use s4_cdcl_tower::solvers::{run_cadical, run_kissat, run_msolve, Verdict};
use s4_cdcl_tower::systems::build_msolve_instance;

const ROOT_SEED: u64 = 2026122004;
const PRIMES: [u64; 3] = [257, 641, 769];
const SIZES: [usize; 3] = [4, 8, 16];
const TIMEOUT_S: u64 = 30;

struct Row {
    p: u64,
    a: u64,
    b: u64,
    v_size: usize,
    arm: Arm,
    target_idx: usize,
    xr: u64,
    expected_sat: bool,
    cnf_vars: usize,
    cnf_clauses: usize,
    cadical_verdict: Verdict,
    cadical_conflicts: u64,
    cadical_decisions: u64,
    cadical_propagations: u64,
    cadical_wall_us: u64,
    kissat_verdict: Verdict,
    kissat_conflicts: u64,
    kissat_decisions: u64,
    kissat_propagations: u64,
    kissat_wall_us: u64,
    msolve_verdict: Verdict,
    msolve_wall_us: u64,
    msolve_basis_len: usize,
}

fn median_u64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2] as f64
    } else {
        (s[n / 2 - 1] as f64 + s[n / 2] as f64) / 2.0
    }
}

fn mean_u64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.iter().sum::<u64>() as f64 / vals.len() as f64
}

fn verify_witness(v: &[u64], x1: u64, x2: u64, xr: u64, a: u64, b: u64, p: u64) -> bool {
    v.contains(&x1) && v.contains(&x2) && eval_s3(x1, x2, xr, a, b, p) == 0
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results-summary.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let mut rows: Vec<Row> = Vec::new();
    let mut total_checks = 0usize;
    let mut oracle_mismatches = 0usize;
    let mut witness_failures = 0usize;
    let mut cross_arm_mismatches = 0usize;
    let mut timeouts_cadical = 0usize;
    let mut timeouts_kissat = 0usize;
    let mut timeouts_msolve = 0usize;

    for &p in &PRIMES {
        let curve = select_curve(p, ROOT_SEED, &SIZES);
        eprintln!("=== p={p} curve y^2 = x^3 + {}x + {} ===", curve.a, curve.b);
        for (sz_idx, &sz) in SIZES.iter().enumerate() {
            let t = sz_idx + 2; // 4 -> 2, 8 -> 3, 16 -> 4
            let v_kum = kummer_subgroup(p, sz);
            let v_rand = random_factor_base(
                p,
                sz,
                ROOT_SEED ^ (p << 16) ^ (sz as u64) ^ 0xA5A5_5A5A,
            );
            let targets_kum = select_targets(
                &curve,
                &v_kum,
                ROOT_SEED ^ (p << 8) ^ (sz as u64) ^ 0x1111,
                2,
                2,
            );
            let targets_rand = select_targets(
                &curve,
                &v_rand,
                ROOT_SEED ^ (p << 8) ^ (sz as u64) ^ 0x2222,
                2,
                2,
            );

            for arm in Arm::all() {
                let (v, targets) = match arm {
                    Arm::KummerQrs | Arm::KummerDirect => (&v_kum, &targets_kum),
                    Arm::RandomQrs | Arm::FlatQrs => (&v_rand, &targets_rand),
                };

                for (t_idx, tgt) in targets.iter().enumerate() {
                    let tag = format!("p{p}_v{sz}_{}_{t_idx}", arm.as_str());
                    let built = build_cnf_instance(arm, p, curve.a, curve.b, tgt.xr, v, t);
                    let ms_in = build_msolve_instance(arm, p, curve.a, curve.b, tgt.xr, v, t);

                    let cad = run_cadical(&built.dimacs, built.num_vars, TIMEOUT_S, &tag);
                    let kis = run_kissat(&built.dimacs, built.num_vars, TIMEOUT_S, &tag);
                    let ms = run_msolve(&ms_in, TIMEOUT_S, &tag);

                    let exp_verdict = if tgt.expected_sat {
                        Verdict::Sat
                    } else {
                        Verdict::Unsat
                    };

                    // Check CaDiCaL
                    if cad.verdict == Verdict::Timeout {
                        timeouts_cadical += 1;
                    } else {
                        total_checks += 1;
                        if cad.verdict != exp_verdict {
                            oracle_mismatches += 1;
                            eprintln!("MISMATCH cadical {tag}: got {:?}, exp {:?}", cad.verdict, exp_verdict);
                        } else if cad.verdict == Verdict::Sat {
                            let x1 = decode_word(&built.x1_word, &cad.model);
                            let x2 = decode_word(&built.x2_word, &cad.model);
                            if !verify_witness(v, x1, x2, tgt.xr, curve.a, curve.b, p) {
                                witness_failures += 1;
                                eprintln!("BAD WITNESS cadical {tag}: x1={x1}, x2={x2}");
                            }
                        }
                    }

                    // Check Kissat
                    if kis.verdict == Verdict::Timeout {
                        timeouts_kissat += 1;
                    } else {
                        total_checks += 1;
                        if kis.verdict != exp_verdict {
                            oracle_mismatches += 1;
                            eprintln!("MISMATCH kissat {tag}: got {:?}, exp {:?}", kis.verdict, exp_verdict);
                        } else if kis.verdict == Verdict::Sat {
                            let x1 = decode_word(&built.x1_word, &kis.model);
                            let x2 = decode_word(&built.x2_word, &kis.model);
                            if !verify_witness(v, x1, x2, tgt.xr, curve.a, curve.b, p) {
                                witness_failures += 1;
                                eprintln!("BAD WITNESS kissat {tag}: x1={x1}, x2={x2}");
                            }
                        }
                    }

                    // Check msolve
                    if ms.verdict == Verdict::Timeout {
                        timeouts_msolve += 1;
                    } else {
                        total_checks += 1;
                        if ms.verdict != exp_verdict {
                            oracle_mismatches += 1;
                            eprintln!("MISMATCH msolve {tag}: got {:?}, exp {:?}", ms.verdict, exp_verdict);
                        }
                    }

                    rows.push(Row {
                        p,
                        a: curve.a,
                        b: curve.b,
                        v_size: sz,
                        arm,
                        target_idx: t_idx,
                        xr: tgt.xr,
                        expected_sat: tgt.expected_sat,
                        cnf_vars: built.num_vars,
                        cnf_clauses: built.num_clauses,
                        cadical_verdict: cad.verdict,
                        cadical_conflicts: cad.conflicts,
                        cadical_decisions: cad.decisions,
                        cadical_propagations: cad.propagations,
                        cadical_wall_us: cad.wall_us,
                        kissat_verdict: kis.verdict,
                        kissat_conflicts: kis.conflicts,
                        kissat_decisions: kis.decisions,
                        kissat_propagations: kis.propagations,
                        kissat_wall_us: kis.wall_us,
                        msolve_verdict: ms.verdict,
                        msolve_wall_us: ms.wall_us,
                        msolve_basis_len: ms.basis_len,
                    });
                }

                let cell: Vec<&Row> = rows
                    .iter()
                    .filter(|r| r.p == p && r.v_size == sz && r.arm == arm)
                    .collect();
                let cad_c: Vec<u64> = cell.iter().map(|r| r.cadical_conflicts).collect();
                let kis_c: Vec<u64> = cell.iter().map(|r| r.kissat_conflicts).collect();
                let cad_t: Vec<u64> = cell.iter().map(|r| r.cadical_wall_us).collect();
                let kis_t: Vec<u64> = cell.iter().map(|r| r.kissat_wall_us).collect();
                let ms_t: Vec<u64> = cell.iter().map(|r| r.msolve_wall_us).collect();
                eprintln!(
                    "  p={p:3} |V|={sz:2} {:13} vars={:5} cls={:6} | cad_c={:7.1} kis_c={:7.1} | cad_ms={:6.2} kis_ms={:6.2} ms_ms={:6.2}",
                    arm.as_str(),
                    cell[0].cnf_vars,
                    cell[0].cnf_clauses,
                    median_u64(&cad_c),
                    median_u64(&kis_c),
                    median_u64(&cad_t) / 1000.0,
                    median_u64(&kis_t) / 1000.0,
                    median_u64(&ms_t) / 1000.0,
                );
            }

            // Cross-arm parity check
            for t_idx in 0..4 {
                let kq = rows.iter().find(|r| r.p == p && r.v_size == sz && r.arm == Arm::KummerQrs && r.target_idx == t_idx).unwrap();
                let kd = rows.iter().find(|r| r.p == p && r.v_size == sz && r.arm == Arm::KummerDirect && r.target_idx == t_idx).unwrap();
                let rq = rows.iter().find(|r| r.p == p && r.v_size == sz && r.arm == Arm::RandomQrs && r.target_idx == t_idx).unwrap();
                let fq = rows.iter().find(|r| r.p == p && r.v_size == sz && r.arm == Arm::FlatQrs && r.target_idx == t_idx).unwrap();
                if kq.expected_sat != kd.expected_sat || rq.expected_sat != fq.expected_sat {
                    cross_arm_mismatches += 1;
                }
            }
        }
    }

    // A/A determinism control on p=257, |V|=4 across all 4 arms
    let mut aa_drift = 0usize;
    let curve257 = select_curve(257, ROOT_SEED, &SIZES);
    let v_kum4 = kummer_subgroup(257, 4);
    let v_rand4 = random_factor_base(257, 4, ROOT_SEED ^ (257u64 << 16) ^ 4 ^ 0xA5A5_5A5A);
    let t_kum4 = select_targets(&curve257, &v_kum4, ROOT_SEED ^ (257u64 << 8) ^ 4 ^ 0x1111, 2, 2);
    let t_rand4 = select_targets(&curve257, &v_rand4, ROOT_SEED ^ (257u64 << 8) ^ 4 ^ 0x2222, 2, 2);
    for arm in Arm::all() {
        let (v, tgts) = match arm {
            Arm::KummerQrs | Arm::KummerDirect => (&v_kum4, &t_kum4),
            Arm::RandomQrs | Arm::FlatQrs => (&v_rand4, &t_rand4),
        };
        for (t_idx, tgt) in tgts.iter().enumerate() {
            let orig = rows
                .iter()
                .find(|r| r.p == 257 && r.v_size == 4 && r.arm == arm && r.target_idx == t_idx)
                .unwrap();
            let built = build_cnf_instance(arm, 257, curve257.a, curve257.b, tgt.xr, v, 2);
            let cad = run_cadical(&built.dimacs, built.num_vars, TIMEOUT_S, "aa_cad");
            let kis = run_kissat(&built.dimacs, built.num_vars, TIMEOUT_S, "aa_kis");
            if cad.conflicts != orig.cadical_conflicts
                || cad.decisions != orig.cadical_decisions
                || kis.conflicts != orig.kissat_conflicts
                || kis.decisions != orig.kissat_decisions
            {
                aa_drift += 1;
            }
        }
    }

    // Serialize JSON manually (zero external dependencies)
    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-S4-CDCL-TOWER-20261220\",\n");
    json.push_str(&format!("  \"root_seed\": {ROOT_SEED},\n"));
    json.push_str(&format!("  \"timeout_seconds\": {TIMEOUT_S},\n"));
    json.push_str(&format!("  \"total_instances\": {},\n", rows.len()));
    json.push_str(&format!("  \"total_solver_checks\": {total_checks},\n"));
    json.push_str(&format!("  \"oracle_mismatches\": {oracle_mismatches},\n"));
    json.push_str(&format!("  \"witness_failures\": {witness_failures},\n"));
    json.push_str(&format!("  \"cross_arm_mismatches\": {cross_arm_mismatches},\n"));
    json.push_str(&format!("  \"aa_determinism_drift\": {aa_drift},\n"));
    json.push_str(&format!("  \"timeouts\": {{\"cadical\": {timeouts_cadical}, \"kissat\": {timeouts_kissat}, \"msolve\": {timeouts_msolve}}},\n"));

    // Aggregated cells
    json.push_str("  \"cells\": [\n");
    let mut cell_entries = Vec::new();
    for &p in &PRIMES {
        for &sz in &SIZES {
            for arm in Arm::all() {
                let cell: Vec<&Row> = rows
                    .iter()
                    .filter(|r| r.p == p && r.v_size == sz && r.arm == arm)
                    .collect();
                let cad_c: Vec<u64> = cell.iter().map(|r| r.cadical_conflicts).collect();
                let kis_c: Vec<u64> = cell.iter().map(|r| r.kissat_conflicts).collect();
                let cad_d: Vec<u64> = cell.iter().map(|r| r.cadical_decisions).collect();
                let kis_d: Vec<u64> = cell.iter().map(|r| r.kissat_decisions).collect();
                let cad_t: Vec<u64> = cell.iter().map(|r| r.cadical_wall_us).collect();
                let kis_t: Vec<u64> = cell.iter().map(|r| r.kissat_wall_us).collect();
                let ms_t: Vec<u64> = cell.iter().map(|r| r.msolve_wall_us).collect();
                let cad_to = cell.iter().filter(|r| r.cadical_verdict == Verdict::Timeout).count();
                let kis_to = cell.iter().filter(|r| r.kissat_verdict == Verdict::Timeout).count();
                let ms_to = cell.iter().filter(|r| r.msolve_verdict == Verdict::Timeout).count();
                cell_entries.push(format!(
                    "    {{\"p\": {p}, \"v_size\": {sz}, \"arm\": \"{}\", \"cnf_vars\": {}, \"cnf_clauses\": {}, \"cadical_conflicts_med\": {:.2}, \"cadical_conflicts_mean\": {:.2}, \"kissat_conflicts_med\": {:.2}, \"kissat_conflicts_mean\": {:.2}, \"cadical_decisions_med\": {:.2}, \"kissat_decisions_med\": {:.2}, \"cadical_wall_us_med\": {:.2}, \"kissat_wall_us_med\": {:.2}, \"msolve_wall_us_med\": {:.2}, \"timeouts\": {{\"cadical\": {cad_to}, \"kissat\": {kis_to}, \"msolve\": {ms_to}}}}}",
                    arm.as_str(),
                    cell[0].cnf_vars,
                    cell[0].cnf_clauses,
                    median_u64(&cad_c),
                    mean_u64(&cad_c),
                    median_u64(&kis_c),
                    mean_u64(&kis_c),
                    median_u64(&cad_d),
                    median_u64(&kis_d),
                    median_u64(&cad_t),
                    median_u64(&kis_t),
                    median_u64(&ms_t),
                ));
            }
        }
    }
    json.push_str(&cell_entries.join(",\n"));
    json.push_str("\n  ],\n");

    // Per-instance rows
    json.push_str("  \"rows\": [\n");
    let row_entries: Vec<String> = rows
        .iter()
        .map(|r| {
            format!(
                "    {{\"p\": {}, \"a\": {}, \"b\": {}, \"v_size\": {}, \"arm\": \"{}\", \"target_idx\": {}, \"xr\": {}, \"expected_sat\": {}, \"cnf_vars\": {}, \"cnf_clauses\": {}, \"cadical\": {{\"verdict\": \"{}\", \"conflicts\": {}, \"decisions\": {}, \"propagations\": {}, \"wall_us\": {}}}, \"kissat\": {{\"verdict\": \"{}\", \"conflicts\": {}, \"decisions\": {}, \"propagations\": {}, \"wall_us\": {}}}, \"msolve\": {{\"verdict\": \"{}\", \"wall_us\": {}, \"basis_len\": {}}}}}",
                r.p, r.a, r.b, r.v_size, r.arm.as_str(), r.target_idx, r.xr, r.expected_sat,
                r.cnf_vars, r.cnf_clauses,
                r.cadical_verdict.as_str(), r.cadical_conflicts, r.cadical_decisions, r.cadical_propagations, r.cadical_wall_us,
                r.kissat_verdict.as_str(), r.kissat_conflicts, r.kissat_decisions, r.kissat_propagations, r.kissat_wall_us,
                r.msolve_verdict.as_str(), r.msolve_wall_us, r.msolve_basis_len
            )
        })
        .collect();
    json.push_str(&row_entries.join(",\n"));
    json.push_str("\n  ]\n}\n");

    fs::write(&out_path, json).expect("write results-summary.json");
    eprintln!(
        "DONE: instances={} checks={} oracle_mismatches={} witness_failures={} cross_arm_mismatches={} aa_drift={} timeouts=(cad:{}, kis:{}, ms:{})",
        rows.len(),
        total_checks,
        oracle_mismatches,
        witness_failures,
        cross_arm_mismatches,
        aa_drift,
        timeouts_cadical,
        timeouts_kissat,
        timeouts_msolve
    );
    assert_eq!(oracle_mismatches, 0, "Oracle mismatch detected!");
    assert_eq!(witness_failures, 0, "Invalid SAT witness detected!");
    assert_eq!(cross_arm_mismatches, 0, "Cross-arm parity failure!");
    assert_eq!(aa_drift, 0, "A/A determinism drift detected!");
}

#[cfg(test)]
mod tests {
    use super::*;
    use s4_cdcl_tower::cnf::CnfBuilder;
    use s4_cdcl_tower::fp::{add_mod, eval_poly, mul_mod, sub_mod, vanishing_poly_coeffs, SplitMix64};

    #[test]
    fn test_bitblasted_add_sub_mul_sq_on_p257() {
        let p = 257u64;
        let mut rng = SplitMix64::new(42);
        for case in 0..20 {
            let a = if case == 0 { 0 } else if case == 1 { 256 } else { rng.next_range(p) };
            let b = if case == 0 { 0 } else if case == 1 { 256 } else { rng.next_range(p) };

            let mut cnf = CnfBuilder::new();
            let wa = cnf.new_field_var(p);
            let wb = cnf.new_field_var(p);
            cnf.assert_eq_const(&wa, a);
            cnf.assert_eq_const(&wb, b);

            let w_add = cnf.add_mod(&wa, &wb, p);
            let w_sub = cnf.sub_mod(&wa, &wb, p);
            let w_mul = cnf.mul_mod(&wa, &wb, p);
            let w_sq = cnf.mul_mod(&wa, &wa, p);

            let res = run_cadical(&cnf.to_dimacs(), cnf.num_vars(), 10, &format!("ut_arith_{case}"));
            assert_eq!(res.verdict, Verdict::Sat);
            assert_eq!(decode_word(&w_add, &res.model), add_mod(a, b, p));
            assert_eq!(decode_word(&w_sub, &res.model), sub_mod(a, b, p));
            assert_eq!(decode_word(&w_mul, &res.model), mul_mod(a, b, p));
            assert_eq!(decode_word(&w_sq, &res.model), mul_mod(a, a, p));
        }
    }

    #[test]
    fn test_bitblasted_s3_on_p257() {
        let p = 257u64;
        let a = 3u64;
        let b = 9u64;
        let mut rng = SplitMix64::new(1337);
        for case in 0..16 {
            let x1 = rng.next_range(p);
            let x2 = rng.next_range(p);
            let xr = rng.next_range(p);

            let mut cnf = CnfBuilder::new();
            let wx1 = cnf.new_field_var(p);
            let wx2 = cnf.new_field_var(p);
            cnf.assert_eq_const(&wx1, x1);
            cnf.assert_eq_const(&wx2, x2);
            let ws3 = cnf.eval_s3(&wx1, &wx2, xr, a, b, p);

            let res = run_cadical(&cnf.to_dimacs(), cnf.num_vars(), 10, &format!("ut_s3_{case}"));
            assert_eq!(res.verdict, Verdict::Sat);
            assert_eq!(decode_word(&ws3, &res.model), eval_s3(x1, x2, xr, a, b, p));
        }
    }

    #[test]
    fn test_all_four_arms_bijection_p257_v4() {
        let p = 257u64;
        let curve = select_curve(p, ROOT_SEED, &[4]);
        let v_kum = kummer_subgroup(p, 4);
        let v_rand = random_factor_base(p, 4, 999);
        let coeffs = vanishing_poly_coeffs(&v_rand, p);
        for &r in &v_rand {
            assert_eq!(eval_poly(&coeffs, r, p), 0);
        }

        for arm in Arm::all() {
            let v = match arm {
                Arm::KummerQrs | Arm::KummerDirect => &v_kum,
                Arm::RandomQrs | Arm::FlatQrs => &v_rand,
            };
            let tgts = select_targets(&curve, v, 777, 1, 1);
            for (idx, tgt) in tgts.iter().enumerate() {
                let built = build_cnf_instance(arm, p, curve.a, curve.b, tgt.xr, v, 2);
                let ms_in = build_msolve_instance(arm, p, curve.a, curve.b, tgt.xr, v, 2);
                let cad = run_cadical(&built.dimacs, built.num_vars, 15, &format!("ut_arm_{}_{idx}", arm.as_str()));
                let ms = run_msolve(&ms_in, 15, &format!("ut_ms_{}_{idx}", arm.as_str()));
                let exp = if tgt.expected_sat { Verdict::Sat } else { Verdict::Unsat };
                assert_eq!(cad.verdict, exp, "cadical arm={:?}", arm);
                assert_eq!(ms.verdict, exp, "msolve arm={:?}", arm);
                if exp == Verdict::Sat {
                    let x1 = decode_word(&built.x1_word, &cad.model);
                    let x2 = decode_word(&built.x2_word, &cad.model);
                    assert!(verify_witness(v, x1, x2, tgt.xr, curve.a, curve.b, p));
                }
            }
        }
    }
}
