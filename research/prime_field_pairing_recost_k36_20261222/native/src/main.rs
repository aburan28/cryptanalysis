#![forbid(unsafe_code)]

mod ec;
mod extnfs;
mod fp;
mod fpk;
mod rho;
mod tate_ic;

use ec::CurveFp;
use extnfs::audit_curves;
use fp::OpCounter;
use rho::cyclefree_pollard_rho;
use tate_ic::tate_transfer_index_calculus;

const SEEDS: &[u64] = &[104729, 203947, 314159, 409613, 524287];
const BILIN_MULTS: &[u64] = &[2, 7, 13, 42, 99];
const RHO_BRANCHES: usize = 32;

fn curves() -> Vec<CurveFp> {
    vec![
        CurveFp {
            name: "k3_main_r10069",
            p: 184146577,
            a: 0,
            b: 1,
            n: 184141872,
            r: 10069,
            k: 3,
            f_c: 3,
            g: (152211566, 166863539),
            small_control: false,
        },
        CurveFp {
            name: "k4_main_r10169",
            p: 129941821,
            a: 2,
            b: 0,
            n: 129939482,
            r: 10169,
            k: 4,
            f_c: 2,
            g: (43629778, 105859474),
            small_control: false,
        },
        CurveFp {
            name: "k6_main_r10177",
            p: 25925593,
            a: 0,
            b: 2,
            n: 25920819,
            r: 10177,
            k: 6,
            f_c: 10,
            g: (14816675, 4487661),
            small_control: false,
        },
    ]
}

fn secret_for_seed(seed: u64, r: u64) -> u64 {
    let mixed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (mixed % (r - 2)) + 2
}

fn fb_bound_for_k(k: usize) -> u64 {
    match k {
        3 => 400,
        4 => 800,
        6 => 2500,
        _ => 500,
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("full");

    if mode == "extnfs" {
        print_extnfs_json();
        return;
    }

    let curve_list = curves();
    let mut curve_jsons = Vec::new();
    let mut all_bilin_ok = true;
    let mut all_rho_ok = true;
    let mut all_aa_ok = true;
    let mut falsifier_f1_triggered = false;

    for c in &curve_list {
        assert!(c.check_curve_order_sanity(), "curve {} failed sanity check", c.name);
        let s_pt = c.find_independent_point_s();
        let params = c.fpk_params();
        let mut dummy = OpCounter::default();
        let (eg, m_g, f_g) = c.tate_pairing(c.g, &s_pt);
        let non_degenerate = !eg.is_one(c.k) && eg.pow_u64(c.r, &params, &mut dummy).is_one(c.k);

        let mut bilin_checks_ok = 0usize;
        for &m in BILIN_MULTS {
            let mg = c.mul_fp(Some(c.g), m, &mut dummy).unwrap();
            let (emg, _, _) = c.tate_pairing(mg, &s_pt);
            let eg_m = eg.pow_u64(m, &params, &mut dummy);
            if emg == eg_m {
                bilin_checks_ok += 1;
            } else {
                all_bilin_ok = false;
            }
        }
        if !non_degenerate {
            all_bilin_ok = false;
        }

        let mut rho_rows = Vec::new();
        let mut rho_muls_vec = Vec::new();
        let mut rho_exact = 0usize;
        for &seed in SEEDS {
            let secret = secret_for_seed(seed, c.r);
            let q = c.mul_fp(Some(c.g), secret, &mut dummy).unwrap();
            let res = cyclefree_pollard_rho(c, q, seed, RHO_BRANCHES);
            let exact = res.recovered_s == secret;
            if exact {
                rho_exact += 1;
            } else {
                all_rho_ok = false;
            }
            let mul_eq = res.ops.total_mul_eq();
            rho_muls_vec.push(mul_eq);
            rho_rows.push(format!(
                "{{\"seed\":{},\"recovered_exact\":{},\"steps\":{},\"fp_muls\":{},\"fp_sqrs\":{},\"fp_invs\":{},\"total_mul_eq\":{}}}",
                seed, exact, res.steps, res.ops.fp_muls, res.ops.fp_sqrs, res.ops.fp_invs, mul_eq
            ));
        }
        // A/A control on first seed
        let aa_seed = SEEDS[0];
        let aa_secret = secret_for_seed(aa_seed, c.r);
        let aa_q = c.mul_fp(Some(c.g), aa_secret, &mut dummy).unwrap();
        let aa1 = cyclefree_pollard_rho(c, aa_q, aa_seed, RHO_BRANCHES);
        let aa2 = cyclefree_pollard_rho(c, aa_q, aa_seed, RHO_BRANCHES);
        let aa_ok = aa1.recovered_s == aa2.recovered_s
            && aa1.steps == aa2.steps
            && aa1.ops.total_mul_eq() == aa2.ops.total_mul_eq();
        if !aa_ok {
            all_aa_ok = false;
        }

        let mean_rho_mul_eq: f64 =
            rho_muls_vec.iter().map(|&v| v as f64).sum::<f64>() / (rho_muls_vec.len() as f64);

        // Tate-pairing transfer + blind index calculus on first seed (max_trials bounded)
        let ic_seed = SEEDS[0];
        let ic_secret = secret_for_seed(ic_seed, c.r);
        let ic_q = c.mul_fp(Some(c.g), ic_secret, &mut dummy).unwrap();
        let fb_bound = fb_bound_for_k(c.k);
        let ic = tate_transfer_index_calculus(c, ic_q, &s_pt, fb_bound, ic_seed, 25000);
        let ic_exact = ic.recovered_s == Some(ic_secret);
        let pairing_only_mul_eq = (m_g.total_mul_eq() + f_g.total_mul_eq()) * 2;
        let ratio_vs_rho = (ic.total_mul_eq as f64) / mean_rho_mul_eq;
        if ic.total_mul_eq as f64 >= mean_rho_mul_eq {
            falsifier_f1_triggered = true;
        }

        curve_jsons.push(format!(
            concat!(
                "{{",
                "\"name\":\"{}\",",
                "\"p\":{},\"a\":{},\"b\":{},\"n\":{},\"r\":{},\"k\":{},\"f_c\":{},",
                "\"non_degenerate\":{},\"bilinearity_passed\":{},\"bilinearity_total\":{},",
                "\"single_miller_mul_eq\":{},\"single_final_exp_mul_eq\":{},\"two_pairing_mul_eq\":{},",
                "\"rho_exact\":{},\"rho_total\":{},\"rho_mean_mul_eq\":{:.2},\"aa_control_exact\":{},",
                "\"rho_runs\":[{}],",
                "\"tate_ic\":{{",
                "\"seed\":{},\"fb_bound\":{},\"fb_size\":{},\"schirokauer_cols\":{},",
                "\"trials\":{},\"relations_collected\":{},\"completed\":{},\"recovered_exact\":{},",
                "\"miller_mul_eq\":{},\"final_exp_mul_eq\":{},\"relation_mul_eq\":{},\"la_mul_eq\":{},",
                "\"total_mul_eq\":{},\"ratio_to_rho_mean\":{:.2}",
                "}}",
                "}}"
            ),
            c.name,
            c.p,
            c.a,
            c.b,
            c.n,
            c.r,
            c.k,
            c.f_c,
            non_degenerate,
            bilin_checks_ok,
            BILIN_MULTS.len(),
            m_g.total_mul_eq(),
            f_g.total_mul_eq(),
            pairing_only_mul_eq,
            rho_exact,
            SEEDS.len(),
            mean_rho_mul_eq,
            aa_ok,
            rho_rows.join(","),
            ic_seed,
            fb_bound,
            ic.fb_size,
            ic.schirokauer_cols,
            ic.trials,
            ic.relations_collected,
            ic.completed,
            ic_exact,
            ic.miller_ops.total_mul_eq(),
            ic.final_exp_ops.total_mul_eq(),
            ic.relation_ops.total_mul_eq(),
            ic.la_ops.total_mul_eq(),
            ic.total_mul_eq,
            ratio_vs_rho
        ));
    }

    let audit = audit_curves();
    let mut audit_jsons = Vec::new();
    let mut falsifier_f2_triggered = false;
    for row in &audit {
        if row.below_80_stnfs {
            falsifier_f2_triggered = true;
        }
        audit_jsons.push(format!(
            concat!(
                "{{",
                "\"name\":\"{}\",\"p_bits\":{},\"r_bits\":{},\"k\":{},\"log2_q\":{},",
                "\"rho_bits\":{:.2},\"l_stnfs_48_9\":{},\"l_gnfs_64_9\":{},\"l_kb_32_9\":{},",
                "\"min_sec_bits_48_9\":{:.2},\"bottleneck\":\"{}\",",
                "\"below_80_stnfs\":{},\"below_80_kb\":{}",
                "}}"
            ),
            row.name,
            row.p_bits,
            row.r_bits,
            opt_u32_json(row.k),
            opt_u32_json(row.log2_q),
            row.rho_bits,
            opt_f64_json(row.l_stnfs_48_9),
            opt_f64_json(row.l_gnfs_64_9),
            opt_f64_json(row.l_kb_32_9),
            row.min_sec_bits_48_9,
            row.bottleneck,
            row.below_80_stnfs,
            row.below_80_kb
        ));
    }

    println!(
        "{{\"experiment_id\":\"PAIRING-RECOST-K36-20261222\",\"all_bilin_ok\":{},\"all_rho_ok\":{},\"all_aa_ok\":{},\"falsifier_f1_triggered\":{},\"falsifier_f2_triggered\":{},\"curves\":[{}],\"extnfs_audit\":[{}]}}",
        all_bilin_ok,
        all_rho_ok,
        all_aa_ok,
        falsifier_f1_triggered,
        falsifier_f2_triggered,
        curve_jsons.join(","),
        audit_jsons.join(",")
    );
}

fn opt_u32_json(v: Option<u32>) -> String {
    match v {
        Some(x) => x.to_string(),
        None => "null".to_string(),
    }
}

fn opt_f64_json(v: Option<f64>) -> String {
    match v {
        Some(x) => format!("{:.4}", x),
        None => "null".to_string(),
    }
}

fn print_extnfs_json() {
    let audit = audit_curves();
    let mut rows = Vec::new();
    for row in &audit {
        rows.push(format!(
            "{{\"name\":\"{}\",\"p_bits\":{},\"r_bits\":{},\"k\":{},\"log2_q\":{},\"rho_bits\":{:.2},\"l_stnfs_48_9\":{},\"l_gnfs_64_9\":{},\"l_kb_32_9\":{},\"min_sec_bits_48_9\":{:.2},\"bottleneck\":\"{}\",\"below_80_stnfs\":{},\"below_80_kb\":{}}}",
            row.name,
            row.p_bits,
            row.r_bits,
            opt_u32_json(row.k),
            opt_u32_json(row.log2_q),
            row.rho_bits,
            opt_f64_json(row.l_stnfs_48_9),
            opt_f64_json(row.l_gnfs_64_9),
            opt_f64_json(row.l_kb_32_9),
            row.min_sec_bits_48_9,
            row.bottleneck,
            row.below_80_stnfs,
            row.below_80_kb
        ));
    }
    println!("[{}]", rows.join(","));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tate_ic::build_factor_base;

    #[test]
    fn test_curves_order_and_bilinearity() {
        let mut dummy = OpCounter::default();
        for c in curves() {
            assert!(c.check_curve_order_sanity(), "sanity failed for {}", c.name);
            let s_pt = c.find_independent_point_s();
            let params = c.fpk_params();
            let (eg, _, _) = c.tate_pairing(c.g, &s_pt);
            assert!(!eg.is_one(c.k), "degenerate pairing for {}", c.name);
            assert!(eg.pow_u64(c.r, &params, &mut dummy).is_one(c.k), "order mismatch for {}", c.name);
            for &m in &[3u64, 11, 29] {
                let mg = c.mul_fp(Some(c.g), m, &mut dummy).unwrap();
                let (emg, _, _) = c.tate_pairing(mg, &s_pt);
                assert_eq!(emg, eg.pow_u64(m, &params, &mut dummy), "bilinearity failed for {} m={}", c.name, m);
            }
        }
    }

    #[test]
    fn test_rho_exact_recovery_and_aa_determinism() {
        let mut dummy = OpCounter::default();
        for c in curves() {
            let s = secret_for_seed(104729, c.r);
            let q = c.mul_fp(Some(c.g), s, &mut dummy).unwrap();
            let r1 = cyclefree_pollard_rho(&c, q, 104729, RHO_BRANCHES);
            let r2 = cyclefree_pollard_rho(&c, q, 104729, RHO_BRANCHES);
            assert_eq!(r1.recovered_s, s);
            assert_eq!(r1.recovered_s, r2.recovered_s);
            assert_eq!(r1.steps, r2.steps);
            assert_eq!(r1.ops.total_mul_eq(), r2.ops.total_mul_eq());
        }
    }

    #[test]
    fn test_factor_base_nonempty() {
        for c in curves() {
            let fb = build_factor_base(c.k, c.f_c, 200);
            assert!(!fb.is_empty(), "empty factor base for {}", c.name);
        }
    }

    #[test]
    fn test_extnfs_audit_bounds() {
        let rows = audit_curves();
        assert_eq!(rows.len(), 7);
        // Under c = (48/9)^(1/3), no audited curve drops below 80 bits.
        assert!(rows.iter().all(|r| !r.below_80_stnfs));
        // MNT4-298 drops below 80 under aggressive (32/9)^(1/3) sensitivity.
        let mnt4 = rows.iter().find(|r| r.name == "MNT4-298").unwrap();
        assert!(mnt4.below_80_kb);
        // BLS12-381 stays rho-bound.
        let bls = rows.iter().find(|r| r.name == "BLS12-381").unwrap();
        assert_eq!(bls.bottleneck, "pollard_rho");
    }
}
