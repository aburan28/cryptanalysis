#![forbid(unsafe_code)]

mod ec;
mod field;
mod fq3_obstruction;
mod rng;
mod solver;

use ec::{fp_ec_mul, select_curve_and_generator};
use field::FpmField;
use fq3_obstruction::check_fq3_obstruction;
use rng::SplitMix64;
use solver::{best_of_2_shared_pm, cyclefree_pollard_rho, d3_tangent_cover_e2e_solve};
use std::fs;
use std::path::Path;

const BASE_SEED: u64 = 0xD37A_96E2_2026_1222;
const PRIMES: [u64; 6] = [13, 19, 31, 61, 103, 199];
const TRIALS_PER_PRIME: usize = 3;
const FQ3_PRIMES: [u64; 3] = [7, 13, 19];

fn main() {
    let out_dir = Path::new("../data");
    fs::create_dir_all(out_dir).expect("create ../data");

    let mut trial_rows = Vec::new();
    let mut prime_summaries = Vec::new();
    let mut falsifier_primes_ge61_beating_rho = 0usize;
    let mut total_cover_solved = 0usize;
    let mut total_rho_solved = 0usize;
    let mut total_pm_solved = 0usize;
    let mut total_trials = 0usize;

    for &q in &PRIMES {
        let (a, b, order, r, g_pt) = select_curve_and_generator(q);
        let mut cover_fpm_sum = 0u64;
        let mut rho_fpm_sum = 0u64;
        let mut pm_fpm_sum = 0u64;
        let mut p1_sum = 0u64;
        let mut p2_sum = 0u64;
        let mut p3_sum = 0u64;
        let mut p4_sum = 0u64;
        let mut cover_ok = 0usize;
        let mut rho_ok = 0usize;
        let mut pm_ok = 0usize;

        for t in 0..TRIALS_PER_PRIME {
            total_trials += 1;
            let seed = BASE_SEED ^ q.wrapping_mul(0x9e37_79b9) ^ (t as u64).wrapping_mul(0xbf58_476d);
            let mut rng = SplitMix64::new(seed);
            let secret_x = 1 + rng.gen_range(r - 1);
            let mut setup_f = FpmField::new(q);
            let q_pt = fp_ec_mul(&mut setup_f, a, g_pt, secret_x);

            // Cold, blind runs (secret_x is NEVER passed to any solver!)
            let rho = cyclefree_pollard_rho(q, a, g_pt, q_pt, r, seed ^ 0x1111);
            let pm = best_of_2_shared_pm(q, a, g_pt, q_pt, r, seed ^ 0x2222);
            let cov = d3_tangent_cover_e2e_solve(q, a, b, order, r, g_pt, q_pt, seed ^ 0x3333);

            assert!(rho.solved && rho.recovered_x == secret_x, "rho failed q={q} t={t}");
            assert!(pm.solved && pm.recovered_x == secret_x, "pm failed q={q} t={t}");
            assert!(
                cov.solved && cov.recovered_x == secret_x,
                "cover failed q={q} t={t} r={r} order={order} solved={} rec={} sec={} fb={} rels={} core={}x{} trials={} direct={} line={} fpm={}",
                cov.solved, cov.recovered_x, secret_x, cov.fb_size, cov.raw_relations, cov.core_rows, cov.core_cols, cov.pullback_trials, cov.direct_hits, cov.line_hits, cov.total_fpm
            );

            cover_ok += usize::from(cov.solved);
            rho_ok += usize::from(rho.solved);
            pm_ok += usize::from(pm.solved);
            total_cover_solved += usize::from(cov.solved);
            total_rho_solved += usize::from(rho.solved);
            total_pm_solved += usize::from(pm.solved);

            cover_fpm_sum += cov.total_fpm;
            rho_fpm_sum += rho.fpm;
            pm_fpm_sum += pm.fpm;
            p1_sum += cov.fpm_phase1_setup_fb;
            p2_sum += cov.fpm_phase2_pullback;
            p3_sum += cov.fpm_phase3_linalg;
            p4_sum += cov.fpm_phase4_verify;

            trial_rows.push(format!(
                "  {{\"q\": {q}, \"trial\": {t}, \"curve_a\": {a}, \"curve_b\": {b}, \"order\": {order}, \"r\": {r}, \
\"rho_fpm\": {}, \"rho_steps\": {}, \"rho_solved\": {}, \
\"pm_fpm\": {}, \"pm_steps\": {}, \"pm_solved\": {}, \
\"cover_total_fpm\": {}, \"cover_p1_setup_fb\": {}, \"cover_p2_pullback\": {}, \"cover_p3_linalg\": {}, \"cover_p4_verify\": {}, \
\"fb_size\": {}, \"raw_relations\": {}, \"core_rows\": {}, \"core_cols\": {}, \
\"pullback_trials\": {}, \"direct_hits\": {}, \"line_hits\": {}, \
\"cube_root_checks\": {}, \"cube_roots_extracted\": {}, \"la_fr_ops\": {}, \"cover_solved\": {}}}",
                rho.fpm,
                rho.steps,
                rho.solved,
                pm.fpm,
                pm.steps,
                pm.solved,
                cov.total_fpm,
                cov.fpm_phase1_setup_fb,
                cov.fpm_phase2_pullback,
                cov.fpm_phase3_linalg,
                cov.fpm_phase4_verify,
                cov.fb_size,
                cov.raw_relations,
                cov.core_rows,
                cov.core_cols,
                cov.pullback_trials,
                cov.direct_hits,
                cov.line_hits,
                cov.cube_root_checks,
                cov.cube_roots_extracted,
                cov.la_fr_ops,
                cov.solved
            ));
        }

        let n = TRIALS_PER_PRIME as f64;
        let mean_cover = cover_fpm_sum as f64 / n;
        let mean_rho = rho_fpm_sum as f64 / n;
        let mean_pm = pm_fpm_sum as f64 / n;
        let beats_rho = mean_cover < mean_rho;
        let beats_pm = mean_cover < mean_pm;
        if q >= 61 && beats_rho {
            falsifier_primes_ge61_beating_rho += 1;
        }
        let ratio_vs_rho = mean_cover / mean_rho;
        let ratio_vs_pm = mean_cover / mean_pm;

        prime_summaries.push(format!(
            "  {{\"q\": {q}, \"curve_a\": {a}, \"curve_b\": {b}, \"order\": {order}, \"r\": {r}, \
\"trials\": {TRIALS_PER_PRIME}, \"cover_ok\": {cover_ok}, \"rho_ok\": {rho_ok}, \"pm_ok\": {pm_ok}, \
\"mean_rho_fpm\": {mean_rho:.2}, \"mean_pm_fpm\": {mean_pm:.2}, \"mean_cover_fpm\": {mean_cover:.2}, \
\"mean_p1_setup_fb\": {:.2}, \"mean_p2_pullback\": {:.2}, \"mean_p3_linalg\": {:.2}, \"mean_p4_verify\": {:.2}, \
\"cover_over_rho\": {ratio_vs_rho:.3}, \"cover_over_pm\": {ratio_vs_pm:.3}, \
\"cover_beats_rho\": {beats_rho}, \"cover_beats_pm\": {beats_pm}}}",
            p1_sum as f64 / n,
            p2_sum as f64 / n,
            p3_sum as f64 / n,
            p4_sum as f64 / n
        ));

        println!(
            "q={q:3} r={r:3} | rho={mean_rho:8.1} | pm16={mean_pm:8.1} | cover={mean_cover:10.1} (P1={:.0} P2={:.0} P3={:.0} P4={:.0}) | cover/rho={ratio_vs_rho:.2}x | ok={cover_ok}/{TRIALS_PER_PRIME}",
            p1_sum as f64 / n,
            p2_sum as f64 / n,
            p3_sum as f64 / n,
            p4_sum as f64 / n
        );
    }

    // F_{q^3} base-field obstruction check
    let mut fq3_rows = Vec::new();
    let mut fq3_obstructed = 0usize;
    for &q in &FQ3_PRIMES {
        let res = check_fq3_obstruction(q);
        if res.obstructed {
            fq3_obstructed += 1;
        }
        fq3_rows.push(format!(
            "  {{\"q\": {}, \"mod_poly_c0\": {}, \"mod_poly_c1\": {}, \"j_in_fq\": {}, \"lam_in_fq\": {}, \"c0_in_fq\": {}, \"frob_lam_differs\": {}, \"frob_c0_differs\": {}, \"minimal_field_degree\": {}, \"obstructed\": {}}}",
            res.q,
            res.mod_poly_c0,
            res.mod_poly_c1,
            res.j_in_fq,
            res.lam_in_fq,
            res.c0_in_fq,
            res.frob_lam_differs,
            res.frob_c0_differs,
            res.minimal_field_degree,
            res.obstructed
        ));
        println!(
            "Fq3 obstruction q={q:2}: j_in_fq={} lam_in_fq={} c0_in_fq={} minimal_deg={} obstructed={}",
            res.j_in_fq, res.lam_in_fq, res.c0_in_fq, res.minimal_field_degree, res.obstructed
        );
    }

    let falsifier_triggered = falsifier_primes_ge61_beating_rho >= 2;
    let summary_json = format!(
        "{{\n\
  \"experiment_id\": \"D3-TANGENT-COVER-E2E-20261222\",\n\
  \"total_trials\": {total_trials},\n\
  \"cover_solved\": {total_cover_solved},\n\
  \"rho_solved\": {total_rho_solved},\n\
  \"pm_solved\": {total_pm_solved},\n\
  \"primes_ge61_cover_beats_rho\": {falsifier_primes_ge61_beating_rho},\n\
  \"falsifier_threshold\": 2,\n\
  \"falsifier_triggered\": {falsifier_triggered},\n\
  \"fq3_checked\": {},\n\
  \"fq3_obstructed\": {fq3_obstructed}\n\
}}\n",
        FQ3_PRIMES.len()
    );

    fs::write(
        out_dir.join("trials.json"),
        format!("[\n{}\n]\n", trial_rows.join(",\n")),
    )
    .expect("write trials.json");
    fs::write(
        out_dir.join("prime_summary.json"),
        format!("[\n{}\n]\n", prime_summaries.join(",\n")),
    )
    .expect("write prime_summary.json");
    fs::write(
        out_dir.join("fq3_obstruction.json"),
        format!("[\n{}\n]\n", fq3_rows.join(",\n")),
    )
    .expect("write fq3_obstruction.json");
    fs::write(out_dir.join("summary.json"), summary_json).expect("write summary.json");

    println!(
        "SUMMARY: cover={total_cover_solved}/{total_trials} rho={total_rho_solved}/{total_trials} pm={total_pm_solved}/{total_trials} primes_ge61_beating_rho={falsifier_primes_ge61_beating_rho} falsifier_triggered={falsifier_triggered} fq3_obstructed={fq3_obstructed}/{}",
        FQ3_PRIMES.len()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cbrt_all_target_primes() {
        for &q in &PRIMES {
            assert_eq!((q - 1) % 3, 0);
            let mut f = FpmField::new(q);
            for z in 1..q {
                let z2 = f.sqr(z);
                let z3 = f.mul(z2, z);
                assert!(f.is_cube(z3), "z^3 must be a cube mod {q}");
                let r = f.cbrt(z3).expect("cbrt must exist");
                let r2 = f.sqr(r);
                let r3 = f.mul(r2, r);
                assert_eq!(r3, z3, "cbrt^3 != z^3 mod {q}");
            }
        }
    }

    #[test]
    fn test_blind_recovery_q13_q19_q31() {
        for &q in &[13u64, 19, 31] {
            let (a, b, order, r, g_pt) = select_curve_and_generator(q);
            let mut rng = SplitMix64::new(BASE_SEED ^ q);
            let secret = 1 + rng.gen_range(r - 1);
            let mut sf = FpmField::new(q);
            let q_pt = fp_ec_mul(&mut sf, a, g_pt, secret);

            let rho = cyclefree_pollard_rho(q, a, g_pt, q_pt, r, 100 + q);
            let pm = best_of_2_shared_pm(q, a, g_pt, q_pt, r, 200 + q);
            let cov = d3_tangent_cover_e2e_solve(q, a, b, order, r, g_pt, q_pt, 300 + q);

            assert!(rho.solved && rho.recovered_x == secret);
            assert!(pm.solved && pm.recovered_x == secret);
            assert!(cov.solved && cov.recovered_x == secret);
        }
    }

    #[test]
    fn test_fq3_obstruction_detected() {
        for &q in &FQ3_PRIMES {
            let res = check_fq3_obstruction(q);
            assert!(res.obstructed, "expected obstruction for q={q}");
            assert!(!res.j_in_fq);
            assert_eq!(res.minimal_field_degree, 3);
        }
    }

    #[test]
    fn test_curve_points_on_curve() {
        for &q in &PRIMES {
            let (a, b, order, r, g_pt) = select_curve_and_generator(q);
            assert!(ec::verify_point_on_curve(q, a, b, g_pt));
            let mut f = FpmField::new(q);
            assert_eq!(fp_ec_mul(&mut f, a, g_pt, r), ec::FpPoint::Inf);
            assert!(order >= r);
        }
    }
}
