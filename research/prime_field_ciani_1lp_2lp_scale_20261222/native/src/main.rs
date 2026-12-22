#![forbid(unsafe_code)]

mod ciani;
mod ec;
mod fp;
mod fq3;
mod rho;
mod solver;

use ciani::{select_ordinary_curve_fq3, solve_ciani_mode, solve_native_s3_fq3, CianiMode, MethodResult};
use fp::{FpmCounter, Rng};
use rho::cyclefree_pollard_rho_fq3;
use std::fs;
use std::path::Path;

const PRIMES: [u64; 6] = [31, 47, 67, 83, 103, 127];
const CURVE_SEED: u64 = 0xC1A1_2026_1222_0001;
const STREAM_A_SEED: u64 = 0xC1A1_57A0_2026_1222;
const STREAM_AP_SEED: u64 = 0xC1A1_57A1_2026_1222;
const SOLVER_SEED: u64 = 0xC1A1_501E_2026_1222;
const RHO_SEED: u64 = 0xC1A1_8400_2026_1222;
const HARD_CAP_RATIO: f64 = 0.42;
const PROTOCOL_MAX_RATIO: f64 = 0.45;

#[derive(Clone, Debug)]
struct OlsFit {
    slope: f64,
    intercept: f64,
    r2: f64,
    ci95_lo: f64,
    ci95_hi: f64,
}

fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let sxx: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    let sxy: f64 = xs.iter().zip(ys.iter()).map(|(x, y)| (x - mx) * (y - my)).sum();
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let ss_res: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(x, y)| {
            let e = y - (intercept + slope * x);
            e * e
        })
        .sum();
    let ss_tot: f64 = ys.iter().map(|y| (y - my) * (y - my)).sum();
    let r2 = if ss_tot > 0.0 { 1.0 - ss_res / ss_tot } else { 1.0 };
    let df = (xs.len() as isize - 2).max(1) as f64;
    let se = ((ss_res / df) / sxx).sqrt();
    // Two-sided t_{0.975} approximation for small df
    let t_crit = match xs.len().saturating_sub(2) {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        _ => 2.262,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se,
        ci95_hi: slope + t_crit * se,
    }
}

fn method_json(m: &MethodResult) -> String {
    format!(
        concat!(
            "{{",
            "\"method\":\"{}\",",
            "\"x_recovered\":{},",
            "\"route_fpm\":{},",
            "\"rootfind_fpm\":{},",
            "\"solve_fpm\":{},",
            "\"total_fpm\":{},",
            "\"wall_ns\":{},",
            "\"fb_size\":{},",
            "\"lp_used\":{},",
            "\"pure_ic_ratio\":{:.6},",
            "\"trials\":{},",
            "\"relations\":{},",
            "\"lp_collisions\":{},",
            "\"gain_edges\":{},",
            "\"balanced_cycles\":{},",
            "\"leaves_pruned\":{},",
            "\"verified\":{}",
            "}}"
        ),
        m.method,
        m.x_recovered,
        m.route_fpm,
        m.rootfind_fpm,
        m.solve_fpm,
        m.total_fpm,
        m.wall_ns,
        m.fb_size,
        m.lp_used,
        m.pure_ic_ratio,
        m.trials,
        m.relations,
        m.lp_collisions,
        m.gain_edges,
        m.balanced_cycles,
        m.leaves_pruned,
        m.verified,
    )
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out_path = args
        .iter()
        .position(|s| s == "--out")
        .and_then(|i| args.get(i + 1))
        .map(String::as_str)
        .unwrap_or("../results/measurements.json");
    let max_q: u64 = args
        .iter()
        .position(|s| s == "--max-q")
        .and_then(|i| args.get(i + 1))
        .and_then(|s| s.parse().ok())
        .unwrap_or(127);
    let active_primes: Vec<u64> = PRIMES.iter().copied().filter(|&p| p <= max_q).collect();

    // 1. Planted positive control (q = 31, x_secret = 7)
    let (pc_curve, pc_meta, pc_g) = select_ordinary_curve_fq3(31, CURVE_SEED);
    let mut vc = FpmCounter::new();
    let pc_q = pc_curve.scalar_mul(pc_g, 7, &mut vc);
    let pc_full = solve_ciani_mode(&pc_curve, pc_g, pc_q, pc_meta.r, SOLVER_SEED, CianiMode::FullOnly, HARD_CAP_RATIO);
    let pc_1lp = solve_ciani_mode(&pc_curve, pc_g, pc_q, pc_meta.r, SOLVER_SEED, CianiMode::OneLp2Core, HARD_CAP_RATIO);
    let pc_2lp = solve_ciani_mode(&pc_curve, pc_g, pc_q, pc_meta.r, SOLVER_SEED, CianiMode::TwoLpGain2Core, HARD_CAP_RATIO);
    let pc_s3 = solve_native_s3_fq3(&pc_curve, pc_g, pc_q, pc_meta.r, SOLVER_SEED);
    let pc_rho = cyclefree_pollard_rho_fq3(&pc_curve, pc_g, pc_q, pc_meta.r, RHO_SEED);
    let planted_ok = pc_full.verified && pc_full.x_recovered == 7
        && pc_1lp.verified && pc_1lp.x_recovered == 7
        && pc_2lp.verified && pc_2lp.x_recovered == 7
        && pc_s3.verified && pc_s3.x_recovered == 7
        && pc_rho.x_recovered == 7;
    assert!(planted_ok, "Planted positive control failed!");

    // 2. A/A determinism control at q = 47
    let (aa_curve, aa_meta, aa_g) = select_ordinary_curve_fq3(47, CURVE_SEED);
    let mut aa_rng = Rng::new(STREAM_A_SEED ^ 47);
    let aa_x = aa_rng.next_mod(aa_meta.r - 2) + 2;
    let aa_q = aa_curve.scalar_mul(aa_g, aa_x, &mut vc);
    let aa_full_1 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 47, CianiMode::FullOnly, HARD_CAP_RATIO);
    let aa_full_2 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 47, CianiMode::FullOnly, HARD_CAP_RATIO);
    let aa_1lp_1 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 47, CianiMode::OneLp2Core, HARD_CAP_RATIO);
    let aa_1lp_2 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 47, CianiMode::OneLp2Core, HARD_CAP_RATIO);
    let aa_2lp_1 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 47, CianiMode::TwoLpGain2Core, HARD_CAP_RATIO);
    let aa_2lp_2 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 47, CianiMode::TwoLpGain2Core, HARD_CAP_RATIO);
    let aa_ok = aa_full_1.total_fpm == aa_full_2.total_fpm
        && aa_full_1.x_recovered == aa_full_2.x_recovered
        && aa_1lp_1.total_fpm == aa_1lp_2.total_fpm
        && aa_1lp_1.x_recovered == aa_1lp_2.x_recovered
        && aa_2lp_1.total_fpm == aa_2lp_2.total_fpm
        && aa_2lp_1.x_recovered == aa_2lp_2.x_recovered;
    assert!(aa_ok, "A/A determinism control failed!");

    // 3. Measure all 6 primes across Stream A and Stream A'
    let mut all_ok = true;
    let mut all_pure_ic_ok = true;
    let mut cell_jsons = Vec::new();
    let mut log_r = Vec::new();
    let mut log_full = Vec::new();
    let mut log_1lp = Vec::new();
    let mut log_2lp = Vec::new();
    let mut log_s3 = Vec::new();
    let mut log_rho = Vec::new();

    let mut largest_summary = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0.0f64);

    println!(
        "{:>4} {:>7} {:>5} {:>4} {:>6} | {:>10} {:>10} {:>10} {:>11} {:>9} | {:>8} {:>8}",
        "q", "r", "bits", "|B|", "ICrat", "full_fpm", "1lp_fpm", "2lp_fpm", "s3_fpm", "rho_fpm", "2lp/rho", "2lp/full"
    );
    println!("{}", "-".repeat(120));

    for &q in &active_primes {
        let (curve, meta, g) = select_ordinary_curve_fq3(q, CURVE_SEED);
        let mut mean_full_fpm = 0.0;
        let mut mean_1lp_fpm = 0.0;
        let mut mean_2lp_fpm = 0.0;
        let mut mean_s3_fpm = 0.0;
        let mut mean_rho_fpm = 0.0;
        let mut mean_full_ns = 0.0;
        let mut mean_1lp_ns = 0.0;
        let mut mean_2lp_ns = 0.0;
        let mut mean_rho_ns = 0.0;
        let mut max_ic_ratio = 0.0f64;

        for (stream_name, stream_seed) in [("A", STREAM_A_SEED), ("A_prime", STREAM_AP_SEED)] {
            let mut s_rng = Rng::new(stream_seed ^ q.wrapping_mul(131));
            let x_secret = s_rng.next_mod(meta.r - 2) + 2;
            let q_pt = curve.scalar_mul(g, x_secret, &mut vc);
            let sseed = SOLVER_SEED ^ q.wrapping_mul(97) ^ stream_seed;
            let rseed = RHO_SEED ^ q.wrapping_mul(53) ^ stream_seed;

            let m_full = solve_ciani_mode(&curve, g, q_pt, meta.r, sseed, CianiMode::FullOnly, HARD_CAP_RATIO);
            let m_1lp = solve_ciani_mode(&curve, g, q_pt, meta.r, sseed, CianiMode::OneLp2Core, HARD_CAP_RATIO);
            let m_2lp = solve_ciani_mode(&curve, g, q_pt, meta.r, sseed, CianiMode::TwoLpGain2Core, HARD_CAP_RATIO);
            let m_s3 = solve_native_s3_fq3(&curve, g, q_pt, meta.r, sseed);
            let rho = cyclefree_pollard_rho_fq3(&curve, g, q_pt, meta.r, rseed);
            let rho_ok = rho.x_recovered == x_secret && curve.scalar_mul(g, rho.x_recovered, &mut vc) == q_pt;

            let cell_ok = m_full.verified && m_1lp.verified && m_2lp.verified && m_s3.verified && rho_ok;
            all_ok &= cell_ok;
            let cell_ic_ok = m_1lp.pure_ic_ratio < PROTOCOL_MAX_RATIO && m_2lp.pure_ic_ratio < PROTOCOL_MAX_RATIO;
            all_pure_ic_ok &= cell_ic_ok;
            max_ic_ratio = max_ic_ratio.max(m_1lp.pure_ic_ratio).max(m_2lp.pure_ic_ratio);

            mean_full_fpm += m_full.total_fpm as f64 / 2.0;
            mean_1lp_fpm += m_1lp.total_fpm as f64 / 2.0;
            mean_2lp_fpm += m_2lp.total_fpm as f64 / 2.0;
            mean_s3_fpm += m_s3.total_fpm as f64 / 2.0;
            mean_rho_fpm += rho.total_fpm as f64 / 2.0;
            mean_full_ns += m_full.wall_ns as f64 / 2.0;
            mean_1lp_ns += m_1lp.wall_ns as f64 / 2.0;
            mean_2lp_ns += m_2lp.wall_ns as f64 / 2.0;
            mean_rho_ns += rho.wall_ns as f64 / 2.0;

            cell_jsons.push(format!(
                concat!(
                    "{{",
                    "\"q\":{},\"q3\":{},\"group_order\":{},\"r\":{},\"r_bits\":{:.4},",
                    "\"trace\":{},\"is_ordinary\":{},\"j_not_0_1728\":{},",
                    "\"stream\":\"{}\",\"verified\":{},",
                    "\"ciani_full_only\":{},",
                    "\"ciani_1lp_2core\":{},",
                    "\"ciani_2lp_gain_2core\":{},",
                    "\"native_s3\":{},",
                    "\"cyclefree_pollard_rho\":{{",
                    "\"x_recovered\":{},\"total_fpm\":{},\"wall_ns\":{},\"steps\":{},\"escape_doublings\":{},\"verified\":{}",
                    "}}",
                    "}}"
                ),
                meta.q,
                meta.q3,
                meta.group_order,
                meta.r,
                meta.r_bits,
                meta.trace,
                meta.is_ordinary,
                meta.j_not_0_1728,
                stream_name,
                cell_ok,
                method_json(&m_full),
                method_json(&m_1lp),
                method_json(&m_2lp),
                method_json(&m_s3),
                rho.x_recovered,
                rho.total_fpm,
                rho.wall_ns,
                rho.steps,
                rho.escape_doublings,
                rho_ok,
            ));

            if stream_name == "A" {
                println!(
                    "{:>4} {:>7} {:>5.2} {:>4} {:>6.3} | {:>10} {:>10} {:>10} {:>11} {:>9} | {:>8.4} {:>8.4}",
                    q,
                    meta.r,
                    meta.r_bits,
                    m_2lp.fb_size,
                    m_2lp.pure_ic_ratio,
                    m_full.total_fpm,
                    m_1lp.total_fpm,
                    m_2lp.total_fpm,
                    m_s3.total_fpm,
                    rho.total_fpm,
                    m_2lp.total_fpm as f64 / rho.total_fpm as f64,
                    m_2lp.total_fpm as f64 / m_full.total_fpm as f64,
                );
            }
        }

        log_r.push(meta.r_bits);
        log_full.push(mean_full_fpm.log2());
        log_1lp.push(mean_1lp_fpm.log2());
        log_2lp.push(mean_2lp_fpm.log2());
        log_s3.push(mean_s3_fpm.log2());
        log_rho.push(mean_rho_fpm.log2());

        if q == *active_primes.last().unwrap() {
            largest_summary = (
                q,
                mean_full_fpm as u64,
                mean_1lp_fpm as u64,
                mean_2lp_fpm as u64,
                mean_rho_fpm as u64,
                mean_1lp_ns as u64,
                mean_2lp_ns as u64,
                mean_rho_ns as u64,
                max_ic_ratio,
            );
            let _ = mean_full_ns;
        }
    }

    let fit_full = ols_log2(&log_r, &log_full);
    let fit_1lp = ols_log2(&log_r, &log_1lp);
    let fit_2lp = ols_log2(&log_r, &log_2lp);
    let fit_s3 = ols_log2(&log_r, &log_s3);
    let fit_rho = ols_log2(&log_r, &log_rho);

    // Frozen falsifier check at largest prime q:
    let (lq, _lfull, l1lp_fpm, l2lp_fpm, lrho_fpm, l1lp_ns, l2lp_ns, lrho_ns, l_ic) = largest_summary;
    let one_lp_wins = l1lp_fpm < lrho_fpm && l1lp_ns < lrho_ns;
    let two_lp_wins = l2lp_fpm < lrho_fpm && l2lp_ns < lrho_ns;
    let supported = (one_lp_wins || two_lp_wins) && all_pure_ic_ok && all_ok;
    let verdict = if supported { "SUPPORTED" } else { "FALSIFIED" };

    println!("{}", "-".repeat(120));
    println!(
        "OLS slopes: full={:.4} [{:.4},{:.4}] | 1lp={:.4} [{:.4},{:.4}] | 2lp={:.4} [{:.4},{:.4}] | s3={:.4} | rho={:.4}",
        fit_full.slope, fit_full.ci95_lo, fit_full.ci95_hi,
        fit_1lp.slope, fit_1lp.ci95_lo, fit_1lp.ci95_hi,
        fit_2lp.slope, fit_2lp.ci95_lo, fit_2lp.ci95_hi,
        fit_s3.slope, fit_rho.slope
    );
    println!(
        "Largest q={} verdict={} (1lp_wins={}, 2lp_wins={}, all_ok={}, pure_ic_ok={}, max_ic_ratio={:.4})",
        lq, verdict, one_lp_wins, two_lp_wins, all_ok, all_pure_ic_ok, l_ic
    );

    let fit_json = |f: &OlsFit| {
        format!(
            "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
            f.slope, f.intercept, f.r2, f.ci95_lo, f.ci95_hi
        )
    };

    let json = format!(
        concat!(
            "{{\n",
            "  \"experiment_id\": \"CIANI-1LP-2LP-SCALE-20261222\",\n",
            "  \"lead_closed\": \"LEAD-TRF-ciani-plane-quartic-cubic-descent\",\n",
            "  \"verdict\": \"{}\",\n",
            "  \"controls\": {{\n",
            "    \"planted_control_ok\": {},\n",
            "    \"aa_determinism_ok\": {},\n",
            "    \"all_blind_recovery_ok\": {},\n",
            "    \"all_pure_ic_ok\": {}\n",
            "  }},\n",
            "  \"ols_fits\": {{\n",
            "    \"ciani_full_only\": {},\n",
            "    \"ciani_1lp_2core\": {},\n",
            "    \"ciani_2lp_gain_2core\": {},\n",
            "    \"native_s3\": {},\n",
            "    \"cyclefree_pollard_rho\": {}\n",
            "  }},\n",
            "  \"cells\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        verdict,
        planted_ok,
        aa_ok,
        all_ok,
        all_pure_ic_ok,
        fit_json(&fit_full),
        fit_json(&fit_1lp),
        fit_json(&fit_2lp),
        fit_json(&fit_s3),
        fit_json(&fit_rho),
        cell_jsons.join(",\n    "),
    );

    if let Some(parent) = Path::new(out_path).parent() {
        let _ = fs::create_dir_all(parent);
    }
    fs::write(out_path, json).expect("failed to write measurements.json");
    println!("Wrote {}", out_path);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fq3::Fq3;
    use crate::solver::{OneLpTable, SignedGainGraph2Lp};

    #[test]
    fn test_ordinary_curve_and_velu_homomorphism() {
        let (curve, meta, g) = select_ordinary_curve_fq3(31, CURVE_SEED);
        assert!(meta.is_ordinary);
        assert!(meta.j_not_0_1728);
        assert!(curve.is_on_curve(g));
        let mut c = FpmCounter::new();
        let poly = crate::fq3::PolyFq3::trim(vec![curve.b, curve.a, Fq3::zero(), Fq3::one()]);
        let mut rng = Rng::new(42);
        let roots = poly.roots_in_fq3(&curve.field, &mut c, &mut rng);
        assert!(!roots.is_empty());
        let (e2, t) = curve.velu_2_isogeny(roots[0], &mut c);
        let g2 = curve.scalar_mul(g, 2, &mut c);
        let g3 = curve.add(g, g2, &mut c);
        let lhs = curve.velu_2_eval(roots[0], t, g3, &mut c);
        let rhs = e2.add(
            curve.velu_2_eval(roots[0], t, g, &mut c),
            curve.velu_2_eval(roots[0], t, g2, &mut c),
            &mut c,
        );
        assert_eq!(lhs, rhs);
    }

    #[test]
    fn test_one_lp_collision_eliminates_lp() {
        let r = 101u64;
        let mut tbl = OneLpTable::new(r, 10);
        // L + P0 = 10*G + 3*Q
        assert!(tbl.insert_or_collide((1, 2, 0), 1, &[(0, 1)], 10, 3).is_none());
        // -L + P1 = -4*G - 1*Q  =>  L - P1 = 4*G + 1*Q
        let res = tbl.insert_or_collide((1, 2, 0), -1, &[(1, 1)], r - 4, r - 1);
        assert!(res.is_some());
        let (_terms, da, db) = res.unwrap();
        // (10-4)? No: second normalized is L - P1 = 4*G + 1*Q; minus first (L + P0 = 10*G + 3*Q) => -P1 - P0 = -6*G - 2*Q
        assert_eq!(da, r - 6);
        assert_eq!(db, r - 2);
    }

    #[test]
    fn test_signed_gain_graph_balanced_cycle() {
        let r = 101u64;
        let mut g = SignedGainGraph2Lp::new(r, 10);
        // L0 + L1 = 10*G + 2*Q
        assert!(g.add_edge(((1, 0, 1), 1), ((2, 0, 1), 1), &[], 10, 2).is_none());
        // L1 + L2 = 7*G + 1*Q
        assert!(g.add_edge(((2, 0, 1), 1), ((3, 0, 1), 1), &[], 7, 1).is_none());
        // L0 - L2 = 5*G + 1*Q closes a balanced cycle!
        let cyc = g.add_edge(((1, 0, 1), 1), ((3, 0, 1), -1), &[], 5, 1);
        assert!(cyc.is_some());
        assert_eq!(g.balanced_cycles, 1);
    }

    #[test]
    fn test_all_solvers_recover_q31() {
        let (curve, meta, g) = select_ordinary_curve_fq3(31, CURVE_SEED);
        let mut c = FpmCounter::new();
        let x_secret = 17u64;
        let q_pt = curve.scalar_mul(g, x_secret, &mut c);
        for mode in [CianiMode::FullOnly, CianiMode::OneLp2Core, CianiMode::TwoLpGain2Core] {
            let res = solve_ciani_mode(&curve, g, q_pt, meta.r, SOLVER_SEED, mode, HARD_CAP_RATIO);
            assert!(res.verified, "mode {} failed", mode.name());
            assert_eq!(res.x_recovered, x_secret);
            assert!(res.pure_ic_ratio < PROTOCOL_MAX_RATIO);
        }
        let s3 = solve_native_s3_fq3(&curve, g, q_pt, meta.r, SOLVER_SEED);
        assert!(s3.verified && s3.x_recovered == x_secret);
        let rho = cyclefree_pollard_rho_fq3(&curve, g, q_pt, meta.r, RHO_SEED);
        assert_eq!(rho.x_recovered, x_secret);
    }
}
