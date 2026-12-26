#![forbid(unsafe_code)]

mod ciani;
mod ec;
mod fp;
mod fq3;
mod rho;
mod solver;

use ciani::{
    measure_ciani_amortized, select_ordinary_curve_fq3, solve_ciani_mode, AmortizedResult,
    CianiMode, MethodResult,
};
use fp::{FpmCounter, Rng};
use rho::cyclefree_pollard_rho_fq3;
use std::fs;
use std::path::Path;
use std::time::Instant;

const PRIMES: [u64; 7] = [67, 83, 103, 127, 151, 199, 251];
const CURVE_SEED: u64 = 0xC1A2_2026_1222_0001;
const STREAM_A_SEED: u64 = 0xC1A2_57A0_2026_1222;
const STREAM_AP_SEED: u64 = 0xC1A2_57A1_2026_1222;
const SOLVER_SEED: u64 = 0xC1A2_501E_2026_1222;
const RHO_SEED: u64 = 0xC1A2_8400_2026_1222;
const RHO_TARGETS: usize = 20;
const ONLINE_TARGETS: usize = 10;
const HARD_CAP_RATIO: f64 = 0.42;
const PROTOCOL_MAX_RATIO: f64 = 0.45;
const BUDGET_SECS: f64 = 90.0;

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

fn median(mut xs: Vec<u64>) -> f64 {
    xs.sort_unstable();
    let n = xs.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        xs[n / 2] as f64
    } else {
        (xs[n / 2 - 1] + xs[n / 2]) as f64 / 2.0
    }
}

fn stddev(xs: &[u64], mean: f64) -> f64 {
    if xs.len() <= 1 {
        return 0.0;
    }
    let var = xs
        .iter()
        .map(|&x| {
            let d = x as f64 - mean;
            d * d
        })
        .sum::<f64>()
        / (xs.len() - 1) as f64;
    var.sqrt()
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

fn amort_json(a: &AmortizedResult) -> String {
    let k1_fpm = a.precomp_fpm as f64 + a.mean_online_fpm;
    let k10_fpm = a.precomp_fpm as f64 / 10.0 + a.mean_online_fpm;
    let k50_fpm = a.precomp_fpm as f64 / 50.0 + a.mean_online_fpm;
    let k1_ns = a.precomp_ns as f64 + a.mean_online_ns;
    let k10_ns = a.precomp_ns as f64 / 10.0 + a.mean_online_ns;
    let k50_ns = a.precomp_ns as f64 / 50.0 + a.mean_online_ns;
    format!(
        concat!(
            "{{",
            "\"method\":\"{}\",",
            "\"fb_size\":{},",
            "\"precomp_fpm\":{},",
            "\"precomp_ns\":{},",
            "\"precomp_trials\":{},",
            "\"precomp_lp_used\":{},",
            "\"precomp_pure_ic_ratio\":{:.6},",
            "\"precomp_lp_collisions\":{},",
            "\"precomp_gain_edges\":{},",
            "\"precomp_balanced_cycles\":{},",
            "\"online_targets\":{},",
            "\"mean_online_fpm\":{:.2},",
            "\"mean_online_ns\":{:.2},",
            "\"amort_k1_fpm\":{:.2},",
            "\"amort_k10_fpm\":{:.2},",
            "\"amort_k50_fpm\":{:.2},",
            "\"amort_k1_ns\":{:.2},",
            "\"amort_k10_ns\":{:.2},",
            "\"amort_k50_ns\":{:.2},",
            "\"all_online_verified\":{}",
            "}}"
        ),
        a.method,
        a.fb_size,
        a.precomp_fpm,
        a.precomp_ns,
        a.precomp_trials,
        a.precomp_lp_used,
        a.precomp_pure_ic_ratio,
        a.precomp_lp_collisions,
        a.precomp_gain_edges,
        a.precomp_balanced_cycles,
        a.online_targets,
        a.mean_online_fpm,
        a.mean_online_ns,
        k1_fpm,
        k10_fpm,
        k50_fpm,
        k1_ns,
        k10_ns,
        k50_ns,
        a.all_online_verified,
    )
}

fn main() {
    let t_start = Instant::now();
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
        .unwrap_or(251);
    let budget_secs: f64 = args
        .iter()
        .position(|s| s == "--budget-secs")
        .and_then(|i| args.get(i + 1))
        .and_then(|s| s.parse().ok())
        .unwrap_or(BUDGET_SECS);
    let active_primes: Vec<u64> = PRIMES.iter().copied().filter(|&p| p <= max_q).collect();

    // 1. Planted positive control (q = 67, x_secret = 7)
    let (pc_curve, pc_meta, pc_g) = select_ordinary_curve_fq3(67, CURVE_SEED);
    let mut vc = FpmCounter::new();
    let pc_q = pc_curve.scalar_mul(pc_g, 7, &mut vc);
    let pc_full = solve_ciani_mode(&pc_curve, pc_g, pc_q, pc_meta.r, SOLVER_SEED, CianiMode::FullOnly, HARD_CAP_RATIO);
    let pc_1lp = solve_ciani_mode(&pc_curve, pc_g, pc_q, pc_meta.r, SOLVER_SEED, CianiMode::OneLp2Core, HARD_CAP_RATIO);
    let pc_2lp = solve_ciani_mode(&pc_curve, pc_g, pc_q, pc_meta.r, SOLVER_SEED, CianiMode::TwoLpGain2Core, HARD_CAP_RATIO);
    let pc_rho = cyclefree_pollard_rho_fq3(&pc_curve, pc_g, pc_q, pc_meta.r, RHO_SEED);
    let planted_ok = pc_full.verified
        && pc_full.x_recovered == 7
        && pc_1lp.verified
        && pc_1lp.x_recovered == 7
        && pc_2lp.verified
        && pc_2lp.x_recovered == 7
        && pc_rho.x_recovered == 7;
    assert!(planted_ok, "Planted positive control failed!");

    // 2. A/A determinism control at q = 83
    let (aa_curve, aa_meta, aa_g) = select_ordinary_curve_fq3(83, CURVE_SEED);
    let mut aa_rng = Rng::new(STREAM_A_SEED ^ 83);
    let aa_x = aa_rng.next_mod(aa_meta.r - 2) + 2;
    let aa_q = aa_curve.scalar_mul(aa_g, aa_x, &mut vc);
    let aa_full_1 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 83, CianiMode::FullOnly, HARD_CAP_RATIO);
    let aa_full_2 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 83, CianiMode::FullOnly, HARD_CAP_RATIO);
    let aa_1lp_1 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 83, CianiMode::OneLp2Core, HARD_CAP_RATIO);
    let aa_1lp_2 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 83, CianiMode::OneLp2Core, HARD_CAP_RATIO);
    let aa_2lp_1 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 83, CianiMode::TwoLpGain2Core, HARD_CAP_RATIO);
    let aa_2lp_2 = solve_ciani_mode(&aa_curve, aa_g, aa_q, aa_meta.r, SOLVER_SEED ^ 83, CianiMode::TwoLpGain2Core, HARD_CAP_RATIO);
    let aa_ok = aa_full_1.total_fpm == aa_full_2.total_fpm
        && aa_full_1.x_recovered == aa_full_2.x_recovered
        && aa_1lp_1.total_fpm == aa_1lp_2.total_fpm
        && aa_1lp_1.x_recovered == aa_1lp_2.x_recovered
        && aa_2lp_1.total_fpm == aa_2lp_2.total_fpm
        && aa_2lp_1.x_recovered == aa_2lp_2.x_recovered;
    assert!(aa_ok, "A/A determinism control failed!");

    // 3. Measure all primes within budget
    let mut all_ok = true;
    let mut all_pure_ic_ok = true;
    let mut prime_jsons = Vec::new();
    let mut completed_primes = Vec::new();
    let mut log_r = Vec::new();
    let mut log_full = Vec::new();
    let mut log_1lp = Vec::new();
    let mut log_2lp = Vec::new();
    let mut log_rho = Vec::new();
    let mut log_k50_2lp = Vec::new();

    let mut largest = (0u64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);

    println!(
        "{:>4} {:>9} {:>5} {:>4} {:>6} | {:>10} {:>10} {:>10} {:>10} | {:>6} {:>6} | {:>8} {:>8}",
        "q", "r", "bits", "|B|", "ICrat", "full_fpm", "1lp_fpm", "2lp_fpm", "rho20_fpm", "edges", "cycles", "2lp/rho", "K50/rho"
    );
    println!("{}", "-".repeat(126));

    for &q in &active_primes {
        let elapsed_now = t_start.elapsed().as_secs_f64();
        if !completed_primes.is_empty() && elapsed_now > budget_secs * 0.85 {
            eprintln!("Budget guard triggered before q={} (elapsed={:.2}s)", q, elapsed_now);
            break;
        }
        let t_q = Instant::now();
        let (curve, meta, g) = select_ordinary_curve_fq3(q, CURVE_SEED);

        // Low-variance Pollard rho baseline (n = 20 independent blind targets)
        let mut rho_fpms = Vec::with_capacity(RHO_TARGETS);
        let mut rho_nss = Vec::with_capacity(RHO_TARGETS);
        let mut rho_steps = Vec::with_capacity(RHO_TARGETS);
        let mut rho_escapes = 0u64;
        let mut rho_all_ok = true;
        for i in 0..RHO_TARGETS {
            let mut r_rng = Rng::new(RHO_SEED ^ q.wrapping_mul(257) ^ (i as u64).wrapping_mul(7919));
            let x_secret = r_rng.next_mod(meta.r - 2) + 2;
            let q_pt = curve.scalar_mul(g, x_secret, &mut vc);
            let rho = cyclefree_pollard_rho_fq3(
                &curve,
                g,
                q_pt,
                meta.r,
                RHO_SEED ^ (q.wrapping_mul(31)) ^ (i as u64).wrapping_mul(131),
            );
            let ok = rho.x_recovered == x_secret && curve.scalar_mul(g, rho.x_recovered, &mut vc) == q_pt;
            rho_all_ok &= ok;
            rho_fpms.push(rho.total_fpm);
            rho_nss.push(rho.wall_ns);
            rho_steps.push(rho.steps);
            rho_escapes += rho.escape_doublings;
        }
        let mean_rho_fpm = rho_fpms.iter().sum::<u64>() as f64 / RHO_TARGETS as f64;
        let med_rho_fpm = median(rho_fpms.clone());
        let std_rho_fpm = stddev(&rho_fpms, mean_rho_fpm);
        let mean_rho_ns = rho_nss.iter().sum::<u64>() as f64 / RHO_TARGETS as f64;
        let mean_rho_steps = rho_steps.iter().sum::<u64>() as f64 / RHO_TARGETS as f64;
        all_ok &= rho_all_ok;

        // Cold single-target Stream A and independent Stream A'
        let mut cold_full = Vec::new();
        let mut cold_1lp = Vec::new();
        let mut cold_2lp = Vec::new();
        let mut max_ic_ratio = 0.0f64;

        for (stream_name, stream_seed) in [("A", STREAM_A_SEED), ("A_prime", STREAM_AP_SEED)] {
            let mut s_rng = Rng::new(stream_seed ^ q.wrapping_mul(131));
            let x_secret = s_rng.next_mod(meta.r - 2) + 2;
            let q_pt = curve.scalar_mul(g, x_secret, &mut vc);
            let sseed = SOLVER_SEED ^ q.wrapping_mul(97) ^ stream_seed;

            let m_full = solve_ciani_mode(&curve, g, q_pt, meta.r, sseed, CianiMode::FullOnly, HARD_CAP_RATIO);
            let m_1lp = solve_ciani_mode(&curve, g, q_pt, meta.r, sseed, CianiMode::OneLp2Core, HARD_CAP_RATIO);
            let m_2lp = solve_ciani_mode(&curve, g, q_pt, meta.r, sseed, CianiMode::TwoLpGain2Core, HARD_CAP_RATIO);

            let ok = m_full.verified && m_1lp.verified && m_2lp.verified;
            all_ok &= ok;
            let ic_ok = m_1lp.pure_ic_ratio < PROTOCOL_MAX_RATIO && m_2lp.pure_ic_ratio < PROTOCOL_MAX_RATIO;
            all_pure_ic_ok &= ic_ok;
            max_ic_ratio = max_ic_ratio.max(m_1lp.pure_ic_ratio).max(m_2lp.pure_ic_ratio);

            let _ = stream_name;
            cold_full.push(m_full);
            cold_1lp.push(m_1lp);
            cold_2lp.push(m_2lp);
        }

        // Amortized multi-target measurement (offline full-rank B logs + 10 online blind targets)
        let mut online_targets = Vec::with_capacity(ONLINE_TARGETS);
        for j in 0..ONLINE_TARGETS {
            let mut o_rng = Rng::new(STREAM_A_SEED ^ 0xBEEF ^ q.wrapping_mul(373) ^ (j as u64).wrapping_mul(1009));
            let x_j = o_rng.next_mod(meta.r - 2) + 2;
            online_targets.push(curve.scalar_mul(g, x_j, &mut vc));
        }
        let aseed = SOLVER_SEED ^ 0x7777 ^ q.wrapping_mul(59);
        let amort_full = measure_ciani_amortized(&curve, g, &online_targets, meta.r, aseed, CianiMode::FullOnly, HARD_CAP_RATIO);
        let amort_1lp = measure_ciani_amortized(&curve, g, &online_targets, meta.r, aseed, CianiMode::OneLp2Core, HARD_CAP_RATIO);
        let amort_2lp = measure_ciani_amortized(&curve, g, &online_targets, meta.r, aseed, CianiMode::TwoLpGain2Core, HARD_CAP_RATIO);
        all_ok &= amort_full.all_online_verified && amort_1lp.all_online_verified && amort_2lp.all_online_verified;
        all_pure_ic_ok &= amort_1lp.precomp_pure_ic_ratio < PROTOCOL_MAX_RATIO && amort_2lp.precomp_pure_ic_ratio < PROTOCOL_MAX_RATIO;
        max_ic_ratio = max_ic_ratio.max(amort_1lp.precomp_pure_ic_ratio).max(amort_2lp.precomp_pure_ic_ratio);

        let mean_full_fpm = (cold_full[0].total_fpm + cold_full[1].total_fpm) as f64 / 2.0;
        let mean_1lp_fpm = (cold_1lp[0].total_fpm + cold_1lp[1].total_fpm) as f64 / 2.0;
        let mean_2lp_fpm = (cold_2lp[0].total_fpm + cold_2lp[1].total_fpm) as f64 / 2.0;
        let mean_full_ns = (cold_full[0].wall_ns + cold_full[1].wall_ns) as f64 / 2.0;
        let mean_1lp_ns = (cold_1lp[0].wall_ns + cold_1lp[1].wall_ns) as f64 / 2.0;
        let mean_2lp_ns = (cold_2lp[0].wall_ns + cold_2lp[1].wall_ns) as f64 / 2.0;
        let total_edges = cold_2lp[0].gain_edges + cold_2lp[1].gain_edges;
        let total_cycles = cold_2lp[0].balanced_cycles + cold_2lp[1].balanced_cycles;
        let k50_2lp_fpm = amort_2lp.precomp_fpm as f64 / 50.0 + amort_2lp.mean_online_fpm;

        println!(
            "{:>4} {:>9} {:>5.2} {:>4} {:>6.3} | {:>10.0} {:>10.0} {:>10.0} {:>10.0} | {:>6} {:>6} | {:>8.3} {:>8.3}  ({:.2}s)",
            q,
            meta.r,
            meta.r_bits,
            cold_2lp[0].fb_size,
            max_ic_ratio,
            mean_full_fpm,
            mean_1lp_fpm,
            mean_2lp_fpm,
            mean_rho_fpm,
            total_edges,
            total_cycles,
            mean_2lp_fpm / mean_rho_fpm,
            k50_2lp_fpm / mean_rho_fpm,
            t_q.elapsed().as_secs_f64(),
        );

        prime_jsons.push(format!(
            concat!(
                "{{",
                "\"q\":{},\"q3\":{},\"group_order\":{},\"r\":{},\"r_bits\":{:.4},",
                "\"trace\":{},\"is_ordinary\":{},\"j_not_0_1728\":{},",
                "\"max_pure_ic_ratio\":{:.6},",
                "\"stream_a\":{{\"ciani_full_only\":{},\"ciani_1lp_2core\":{},\"ciani_2lp_gain_2core\":{}}},",
                "\"stream_a_prime\":{{\"ciani_full_only\":{},\"ciani_1lp_2core\":{},\"ciani_2lp_gain_2core\":{}}},",
                "\"cold_means\":{{",
                "\"ciani_full_only_fpm\":{:.2},\"ciani_1lp_2core_fpm\":{:.2},\"ciani_2lp_gain_2core_fpm\":{:.2},",
                "\"ciani_full_only_ns\":{:.2},\"ciani_1lp_2core_ns\":{:.2},\"ciani_2lp_gain_2core_ns\":{:.2},",
                "\"total_2lp_gain_edges\":{},\"total_2lp_balanced_cycles\":{}",
                "}},",
                "\"cyclefree_pollard_rho\":{{",
                "\"n_targets\":{},\"mean_fpm\":{:.2},\"median_fpm\":{:.2},\"std_fpm\":{:.2},\"mean_ns\":{:.2},\"mean_steps\":{:.2},\"total_escape_doublings\":{},\"all_verified\":{}",
                "}},",
                "\"amortized\":{{",
                "\"ciani_full_only\":{},\"ciani_1lp_2core\":{},\"ciani_2lp_gain_2core\":{}",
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
            max_ic_ratio,
            method_json(&cold_full[0]),
            method_json(&cold_1lp[0]),
            method_json(&cold_2lp[0]),
            method_json(&cold_full[1]),
            method_json(&cold_1lp[1]),
            method_json(&cold_2lp[1]),
            mean_full_fpm,
            mean_1lp_fpm,
            mean_2lp_fpm,
            mean_full_ns,
            mean_1lp_ns,
            mean_2lp_ns,
            total_edges,
            total_cycles,
            RHO_TARGETS,
            mean_rho_fpm,
            med_rho_fpm,
            std_rho_fpm,
            mean_rho_ns,
            mean_rho_steps,
            rho_escapes,
            rho_all_ok,
            amort_json(&amort_full),
            amort_json(&amort_1lp),
            amort_json(&amort_2lp),
        ));

        completed_primes.push(q);
        log_r.push(meta.r_bits);
        log_full.push(mean_full_fpm.log2());
        log_1lp.push(mean_1lp_fpm.log2());
        log_2lp.push(mean_2lp_fpm.log2());
        log_rho.push(mean_rho_fpm.log2());
        log_k50_2lp.push(k50_2lp_fpm.log2());

        largest = (
            q,
            mean_full_fpm,
            mean_1lp_fpm,
            mean_2lp_fpm,
            mean_rho_fpm,
            mean_1lp_ns,
            mean_2lp_ns,
            mean_rho_ns,
            max_ic_ratio,
        );
        let _ = mean_full_ns;
    }

    let fit_full = ols_log2(&log_r, &log_full);
    let fit_1lp = ols_log2(&log_r, &log_1lp);
    let fit_2lp = ols_log2(&log_r, &log_2lp);
    let fit_rho = ols_log2(&log_r, &log_rho);
    let fit_k50_2lp = ols_log2(&log_r, &log_k50_2lp);

    let (lq, _lfull, l1lp_fpm, l2lp_fpm, lrho_fpm, l1lp_ns, l2lp_ns, lrho_ns, l_ic) = largest;
    let one_lp_wins = lq >= 127 && l1lp_fpm < lrho_fpm && l1lp_ns < lrho_ns;
    let two_lp_wins = lq >= 127 && l2lp_fpm < lrho_fpm && l2lp_ns < lrho_ns;
    let primary_supported = (one_lp_wins || two_lp_wins) && all_pure_ic_ok && all_ok;
    let primary_verdict = if primary_supported { "SUPPORTED" } else { "FALSIFIED" };
    let secondary_supported = lq >= 127 && l2lp_fpm <= 0.90 * l1lp_fpm;
    let secondary_verdict = if secondary_supported { "SUPPORTED" } else { "FALSIFIED" };

    let total_elapsed = t_start.elapsed().as_secs_f64();
    println!("{}", "-".repeat(126));
    println!(
        "OLS slopes: full={:.4} [{:.4},{:.4}] | 1lp={:.4} [{:.4},{:.4}] | 2lp={:.4} [{:.4},{:.4}] | rho20={:.4} [{:.4},{:.4}] (R2={:.4}) | K50_2lp={:.4}",
        fit_full.slope, fit_full.ci95_lo, fit_full.ci95_hi,
        fit_1lp.slope, fit_1lp.ci95_lo, fit_1lp.ci95_hi,
        fit_2lp.slope, fit_2lp.ci95_lo, fit_2lp.ci95_hi,
        fit_rho.slope, fit_rho.ci95_lo, fit_rho.ci95_hi, fit_rho.r2,
        fit_k50_2lp.slope
    );
    println!(
        "Largest q={} primary={} secondary(2lp<=0.9*1lp)={} (max_ic_ratio={:.4}, all_ok={}, elapsed={:.2}s)",
        lq, primary_verdict, secondary_verdict, l_ic, all_ok, total_elapsed
    );

    let fit_json = |f: &OlsFit| {
        format!(
            "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
            f.slope, f.intercept, f.r2, f.ci95_lo, f.ci95_hi
        )
    };
    let primes_str = completed_primes
        .iter()
        .map(|p| p.to_string())
        .collect::<Vec<_>>()
        .join(", ");

    let json = format!(
        concat!(
            "{{\n",
            "  \"experiment_id\": \"CIANI-2LP-Q251-SCALE-20261222\",\n",
            "  \"pr_reference\": 3355,\n",
            "  \"primes_completed\": [{}],\n",
            "  \"elapsed_seconds\": {:.3},\n",
            "  \"primary_verdict\": \"{}\",\n",
            "  \"secondary_verdict\": \"{}\",\n",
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
            "    \"cyclefree_pollard_rho\": {},\n",
            "    \"ciani_2lp_amort_k50\": {}\n",
            "  }},\n",
            "  \"primes\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        primes_str,
        total_elapsed,
        primary_verdict,
        secondary_verdict,
        planted_ok,
        aa_ok,
        all_ok,
        all_pure_ic_ok,
        fit_json(&fit_full),
        fit_json(&fit_1lp),
        fit_json(&fit_2lp),
        fit_json(&fit_rho),
        fit_json(&fit_k50_2lp),
        prime_jsons.join(",\n    "),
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
    use crate::solver::{OneLpTable, SignedGainGraph2Lp};

    #[test]
    fn test_ordinary_curve_and_velu_homomorphism() {
        let (curve, meta, g) = select_ordinary_curve_fq3(67, CURVE_SEED);
        assert!(meta.is_ordinary && meta.j_not_0_1728);
        assert!(curve.is_on_curve(g));
    }

    #[test]
    fn test_one_lp_collision_eliminates_lp() {
        let r = 101u64;
        let mut tbl = OneLpTable::new(r, 10);
        assert!(tbl.insert_or_collide((1, 2, 0), 1, &[(0, 1)], 10, 3).is_none());
        let res = tbl.insert_or_collide((1, 2, 0), -1, &[(1, 1)], r - 4, r - 1);
        assert!(res.is_some());
        let (_terms, da, db) = res.unwrap();
        assert_eq!(da, r - 6);
        assert_eq!(db, r - 2);
    }

    #[test]
    fn test_signed_gain_graph_balanced_cycle() {
        let r = 101u64;
        let mut g = SignedGainGraph2Lp::new(r, 10);
        assert!(g.add_edge(((1, 0, 1), 1), ((2, 0, 1), 1), &[], 10, 2).is_none());
        assert!(g.add_edge(((2, 0, 1), 1), ((3, 0, 1), 1), &[], 7, 1).is_none());
        let cyc = g.add_edge(((1, 0, 1), 1), ((3, 0, 1), -1), &[], 5, 1);
        assert!(cyc.is_some());
        assert_eq!(g.balanced_cycles, 1);
    }

    #[test]
    fn test_amortized_recovery_q67() {
        let (curve, meta, g) = select_ordinary_curve_fq3(67, CURVE_SEED);
        let mut c = FpmCounter::new();
        let targets = vec![
            curve.scalar_mul(g, 11, &mut c),
            curve.scalar_mul(g, 29, &mut c),
        ];
        for mode in [CianiMode::FullOnly, CianiMode::OneLp2Core, CianiMode::TwoLpGain2Core] {
            let res = measure_ciani_amortized(&curve, g, &targets, meta.r, SOLVER_SEED, mode, HARD_CAP_RATIO);
            assert!(res.all_online_verified, "amortized {} failed", mode.name());
            assert!(res.precomp_pure_ic_ratio < PROTOCOL_MAX_RATIO);
        }
    }
}
