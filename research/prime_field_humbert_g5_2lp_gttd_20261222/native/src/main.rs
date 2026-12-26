#![forbid(unsafe_code)]
//! HUMBERT-G5-2LP-GTTD-20261222 — Zero-dependency standalone Rust measurement binary
//! executing `open_next_step` of `LEAD-TRF-quartic-genus5-humbert-cover`.

mod ec;
mod field;
mod humbert;
mod poly;
mod solver;

use ec::{Pt4, RhoMetrics, cyclefree_pollard_rho};
use field::Rng;
use humbert::{HumbertInstance, IcMode, IcSolveMetrics, Panel1Record, run_panel1_check, solve_humbert_ic_cold};
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// Exact frozen seeds & parameters from SEEDS.json (Commit 1)
const PANEL1_VERIFY_PRIMES: [u64; 3] = [17, 19, 23];
const PANEL1_PUSHFORWARD_PRIMES: [u64; 5] = [17, 19, 23, 29, 31];
const PANEL2_SCALING_PRIMES: [u64; 7] = [127, 191, 283, 419, 619, 907, 1327];
const GTTD_FB_COEFF: f64 = 0.80;
const PURE_IC_MAX_RATIO: f64 = 0.45;

const PANEL1_CURVE_SEED: u64 = 0x4855_4d42_4735_5631;
const PANEL2_CURVE_SEED: u64 = 0x4855_4d42_4735_4356;
const FB_SUBSET_SEED: u64 = 0x4754_5444_4642_3038;
const STREAM_A_SECRET_SEED: u64 = 0x5354_524d_415f_3236;
const STREAM_AP_SECRET_SEED: u64 = 0x5354_524d_4150_3236;
const SOLVER_WALK_SEED: u64 = 0x4855_4d42_5741_4c4b;
const POLLARD_RHO_SEED: u64 = 0x5248_4f46_5134_4735;
const PLANTED_CONTROL_Q: u64 = 127;
const PLANTED_CONTROL_SECRET: u64 = 42;
const AA_CONTROL_Q: u64 = 283;

/// Cold blind evaluator entry point `eval_point(E, G, Q)` via GTTD `2LP` index calculus.
pub fn eval_point(e: &HumbertInstance, g: &Pt4, q: &Pt4) -> u64 {
    let m = solve_humbert_ic_cold(
        e,
        g,
        q,
        IcMode::Gttd2Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        SOLVER_WALK_SEED ^ e.p,
    );
    assert!(m.verified, "eval_point GTTD 2LP verification failed");
    m.x_recovered
}

#[derive(Clone, Debug)]
struct CellMeasurement {
    q: u64,
    stream: &'static str,
    e_order: u128,
    d_order: u64,
    r: u64,
    r_bits: f64,
    trace_e: i128,
    is_ordinary: bool,
    j_not_0_1728: bool,
    j_orbit_4: bool,
    x_secret: u64,
    m_0lp: IcSolveMetrics,
    m_1lp: IcSolveMetrics,
    m_2lp: IcSolveMetrics,
    m_0lp_full: IcSolveMetrics,
    m_rho: RhoMetrics,
    rho_verified: bool,
    all_verified: bool,
}

#[derive(Clone, Debug)]
struct PrimeMeanRow {
    q: u64,
    r: u64,
    r_bits: f64,
    fb_b: usize,
    lp_pool_l: usize,
    nx_total: usize,
    pure_ic_folded_ratio: f64,
    pure_ic_unfolded_ratio: f64,
    mean_0lp_ops30: f64,
    mean_1lp_ops30: f64,
    mean_2lp_ops30: f64,
    mean_0lp_full_ops30: f64,
    mean_rho_ops30: f64,
    mean_0lp_ns: f64,
    mean_1lp_ns: f64,
    mean_2lp_ns: f64,
    mean_0lp_full_ns: f64,
    mean_rho_ns: f64,
    ratio_0lp_over_rho: f64,
    ratio_1lp_over_rho: f64,
    ratio_2lp_over_rho: f64,
    ratio_0lp_full_over_rho: f64,
    mean_1lp_collisions: f64,
    mean_2lp_balanced_cycles: f64,
    mean_2lp_closed_cycles: f64,
    mean_2lp_lp_known: f64,
}

#[derive(Clone, Copy, Debug)]
struct OlsFit {
    slope: f64,
    r2: f64,
    se_slope: f64,
}

fn fit_ols(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let r2 = if syy > 0.0 { (sxy * sxy) / (sxx * syy) } else { 1.0 };
    let rss: f64 = xs
        .iter()
        .zip(ys)
        .map(|(&x, &y)| {
            let e = y - (intercept + slope * x);
            e * e
        })
        .sum();
    let dof = (n - 2.0).max(1.0);
    let se_slope = (rss / (dof * sxx)).sqrt();
    OlsFit {
        slope,
        r2,
        se_slope,
    }
}

fn peak_rss_kb() -> u64 {
    fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with("VmHWM:"))
                .and_then(|l| l.split_whitespace().nth(1))
                .and_then(|v| v.parse().ok())
        })
        .unwrap_or(0)
}

fn format_ic_json(m: &IcSolveMetrics) -> String {
    format!(
        "{{\"x_recovered\":{},\"verified\":{},\"fb_b\":{},\"lp_pool_l\":{},\"nx_total\":{},\"pure_ic_folded_ratio\":{:.6},\"pure_ic_unfolded_ratio\":{:.6},\"candidates_hyp\":{},\"candidates_quad\":{},\"candidates_descent\":{},\"full_0lp_relations\":{},\"one_lp_collisions\":{},\"balanced_2lp_cycles\":{},\"closed_2lp_cycles\":{},\"odd_2lp_cycles\":{},\"lp_vertices_seen\":{},\"lp_leaves_pruned\":{},\"lp_known_for_descent\":{},\"la_cols\":{},\"la_rows\":{},\"la_mulmods\":{},\"ops30\":{},\"wall_ns\":{},\"iota_invariants_ok\":{},\"pushforward_8p_ok\":{}}}",
        m.x_recovered,
        m.verified,
        m.fb_b,
        m.lp_pool_l,
        m.nx_total,
        m.pure_ic_folded_ratio,
        m.pure_ic_unfolded_ratio,
        m.candidates_hyp,
        m.candidates_quad,
        m.candidates_descent,
        m.full_0lp_relations,
        m.one_lp_collisions,
        m.balanced_2lp_cycles,
        m.closed_2lp_cycles,
        m.odd_2lp_cycles,
        m.lp_vertices_seen,
        m.lp_leaves_pruned,
        m.lp_known_for_descent,
        m.la_cols,
        m.la_rows,
        m.la_mulmods,
        m.ops30,
        m.wall_ns,
        m.iota_invariants_ok,
        m.pushforward_8p_ok
    )
}

fn run_blind_cell(
    inst: &HumbertInstance,
    gen: &Pt4,
    stream: &'static str,
    secret_seed: u64,
    stream_tag: u64,
) -> CellMeasurement {
    let mut srng = Rng(secret_seed ^ inst.p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let x_secret = 1 + srng.below(inst.r - 1);
    let ce = inst.curve4();
    let target_q = ce.mul(gen, x_secret as u128);

    let base_walk = SOLVER_WALK_SEED ^ inst.p.wrapping_mul(0x517C_C1B7) ^ stream_tag;
    let m_0lp = solve_humbert_ic_cold(
        inst,
        gen,
        &target_q,
        IcMode::Gttd0Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        base_walk ^ 0x101,
    );
    let m_1lp = solve_humbert_ic_cold(
        inst,
        gen,
        &target_q,
        IcMode::Gttd1Lp2Core,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        base_walk ^ 0x202,
    );
    let m_2lp = solve_humbert_ic_cold(
        inst,
        gen,
        &target_q,
        IcMode::Gttd2Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        base_walk ^ 0x303,
    );
    let m_0lp_full = solve_humbert_ic_cold(
        inst,
        gen,
        &target_q,
        IcMode::FullIota0Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        base_walk ^ 0x404,
    );
    let m_rho = cyclefree_pollard_rho(
        &ce,
        gen,
        &target_q,
        inst.r,
        POLLARD_RHO_SEED ^ inst.p.wrapping_mul(0xD1B5_4A32) ^ stream_tag,
    );
    let rho_verified = m_rho.x_recovered == Some(x_secret)
        && ce.mul(gen, m_rho.x_recovered.unwrap_or(0) as u128) == target_q;

    let all_verified = m_0lp.verified
        && m_0lp.x_recovered == x_secret
        && m_1lp.verified
        && m_1lp.x_recovered == x_secret
        && m_2lp.verified
        && m_2lp.x_recovered == x_secret
        && m_0lp_full.verified
        && m_0lp_full.x_recovered == x_secret
        && rho_verified
        && m_0lp.iota_invariants_ok
        && m_1lp.iota_invariants_ok
        && m_2lp.iota_invariants_ok
        && m_0lp_full.iota_invariants_ok
        && m_2lp.pushforward_8p_ok;

    CellMeasurement {
        q: inst.p,
        stream,
        e_order: inst.e_order,
        d_order: inst.d_order,
        r: inst.r,
        r_bits: (inst.r as f64).log2(),
        trace_e: inst.trace_e,
        is_ordinary: inst.is_ordinary,
        j_not_0_1728: inst.j_not_0_1728,
        j_orbit_4: inst.j_orbit_4,
        x_secret,
        m_0lp,
        m_1lp,
        m_2lp,
        m_0lp_full,
        m_rho,
        rho_verified,
        all_verified,
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            i += 1;
        }
    }

    let t_suite = Instant::now();

    // 1. Panel 1: Exact Zeta / L-polynomial & [8]P Pushforward Sanity Panel
    let mut panel1: Vec<Panel1Record> = Vec::new();
    for &q in &PANEL1_PUSHFORWARD_PRIMES {
        let full_lpoly = PANEL1_VERIFY_PRIMES.contains(&q);
        let rec = run_panel1_check(q, full_lpoly, PANEL1_CURVE_SEED);
        eprintln!(
            "[panel1] q={} r={} lpoly_checked={} lpoly_ok={} twist_rej={} push8P_ok={}",
            rec.q,
            rec.r,
            rec.lpoly_checked,
            rec.lpoly_exact_match,
            rec.wrong_twist_rejected,
            rec.pushforward_8p_ok
        );
        panel1.push(rec);
    }
    let panel1_all_ok = panel1.iter().all(|p| {
        p.lpoly_exact_match && p.wrong_twist_rejected && p.jac_order_match && p.pushforward_8p_ok
    });

    // 2. Panel 2: Main Cold Blind Pure-IC Scaling Matrix across 7 Primes x (Stream A + Stream A')
    let mut cells: Vec<CellMeasurement> = Vec::new();
    let mut prime_means: Vec<PrimeMeanRow> = Vec::new();
    let mut inst_127: Option<(HumbertInstance, Pt4)> = None;
    let mut inst_283: Option<(HumbertInstance, Pt4)> = None;

    for &q in &PANEL2_SCALING_PRIMES {
        let mut crng = Rng(PANEL2_CURVE_SEED ^ q.wrapping_mul(0x94D0_49BB_1331_11EB));
        let inst = HumbertInstance::sample(q, 1, true, &mut crng);
        let ce = inst.curve4();
        let cof = inst.e_order / inst.r as u128;
        let gen = loop {
            let pt = ce.mul(&ce.random_point(&inst.sq4, &mut crng), cof);
            if pt.is_some() {
                break pt;
            }
        };
        assert!(ce.mul(&gen, inst.r as u128).is_none());

        if q == PLANTED_CONTROL_Q {
            inst_127 = Some((inst.clone(), gen));
        }
        if q == AA_CONTROL_Q {
            inst_283 = Some((inst.clone(), gen));
        }

        let cell_a = run_blind_cell(&inst, &gen, "A", STREAM_A_SECRET_SEED, 0xAAAA_0001);
        let cell_ap = run_blind_cell(&inst, &gen, "A_prime", STREAM_AP_SECRET_SEED, 0xBBBB_0002);

        let mean_0lp_ops30 = 0.5 * (cell_a.m_0lp.ops30 as f64 + cell_ap.m_0lp.ops30 as f64);
        let mean_1lp_ops30 = 0.5 * (cell_a.m_1lp.ops30 as f64 + cell_ap.m_1lp.ops30 as f64);
        let mean_2lp_ops30 = 0.5 * (cell_a.m_2lp.ops30 as f64 + cell_ap.m_2lp.ops30 as f64);
        let mean_0lp_full_ops30 =
            0.5 * (cell_a.m_0lp_full.ops30 as f64 + cell_ap.m_0lp_full.ops30 as f64);
        let mean_rho_ops30 = 0.5 * (cell_a.m_rho.ops30 as f64 + cell_ap.m_rho.ops30 as f64);

        let mean_0lp_ns = 0.5 * (cell_a.m_0lp.wall_ns as f64 + cell_ap.m_0lp.wall_ns as f64);
        let mean_1lp_ns = 0.5 * (cell_a.m_1lp.wall_ns as f64 + cell_ap.m_1lp.wall_ns as f64);
        let mean_2lp_ns = 0.5 * (cell_a.m_2lp.wall_ns as f64 + cell_ap.m_2lp.wall_ns as f64);
        let mean_0lp_full_ns =
            0.5 * (cell_a.m_0lp_full.wall_ns as f64 + cell_ap.m_0lp_full.wall_ns as f64);
        let mean_rho_ns = 0.5 * (cell_a.m_rho.wall_ns as f64 + cell_ap.m_rho.wall_ns as f64);

        let pm = PrimeMeanRow {
            q,
            r: inst.r,
            r_bits: (inst.r as f64).log2(),
            fb_b: cell_a.m_2lp.fb_b,
            lp_pool_l: cell_a.m_2lp.lp_pool_l,
            nx_total: cell_a.m_2lp.nx_total,
            pure_ic_folded_ratio: cell_a.m_2lp.pure_ic_folded_ratio,
            pure_ic_unfolded_ratio: cell_a.m_2lp.pure_ic_unfolded_ratio,
            mean_0lp_ops30,
            mean_1lp_ops30,
            mean_2lp_ops30,
            mean_0lp_full_ops30,
            mean_rho_ops30,
            mean_0lp_ns,
            mean_1lp_ns,
            mean_2lp_ns,
            mean_0lp_full_ns,
            mean_rho_ns,
            ratio_0lp_over_rho: mean_0lp_ops30 / mean_rho_ops30,
            ratio_1lp_over_rho: mean_1lp_ops30 / mean_rho_ops30,
            ratio_2lp_over_rho: mean_2lp_ops30 / mean_rho_ops30,
            ratio_0lp_full_over_rho: mean_0lp_full_ops30 / mean_rho_ops30,
            mean_1lp_collisions: 0.5
                * (cell_a.m_1lp.one_lp_collisions as f64
                    + cell_ap.m_1lp.one_lp_collisions as f64),
            mean_2lp_balanced_cycles: 0.5
                * (cell_a.m_2lp.balanced_2lp_cycles as f64
                    + cell_ap.m_2lp.balanced_2lp_cycles as f64),
            mean_2lp_closed_cycles: 0.5
                * (cell_a.m_2lp.closed_2lp_cycles as f64
                    + cell_ap.m_2lp.closed_2lp_cycles as f64),
            mean_2lp_lp_known: 0.5
                * (cell_a.m_2lp.lp_known_for_descent as f64
                    + cell_ap.m_2lp.lp_known_for_descent as f64),
        };
        eprintln!(
            "[panel2] q={:4} r={} ({:.1}b) |B|={} |L|={} pure_uf={:.4} | 0LP/rho={:.2}x 1LP/rho={:.2}x 2LP/rho={:.2}x full/rho={:.2}x | bal_2lp_cyc={:.1} ok={}/{}",
            q,
            pm.r,
            pm.r_bits,
            pm.fb_b,
            pm.lp_pool_l,
            pm.pure_ic_unfolded_ratio,
            pm.ratio_0lp_over_rho,
            pm.ratio_1lp_over_rho,
            pm.ratio_2lp_over_rho,
            pm.ratio_0lp_full_over_rho,
            pm.mean_2lp_balanced_cycles,
            cell_a.all_verified as u8 + cell_ap.all_verified as u8,
            2
        );
        prime_means.push(pm);
        cells.push(cell_a);
        cells.push(cell_ap);
    }

    // 3. Controls: Planted Scalar Positive Control (q = 127, x = 42) & A/A Determinism (q = 283)
    let (p_inst, p_gen) = inst_127.expect("q=127 instance present");
    let p_ce = p_inst.curve4();
    let p_q = p_ce.mul(&p_gen, PLANTED_CONTROL_SECRET as u128);
    let p_0lp = solve_humbert_ic_cold(
        &p_inst,
        &p_gen,
        &p_q,
        IcMode::Gttd0Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        SOLVER_WALK_SEED ^ 0x7771,
    );
    let p_1lp = solve_humbert_ic_cold(
        &p_inst,
        &p_gen,
        &p_q,
        IcMode::Gttd1Lp2Core,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        SOLVER_WALK_SEED ^ 0x7772,
    );
    let p_2lp = solve_humbert_ic_cold(
        &p_inst,
        &p_gen,
        &p_q,
        IcMode::Gttd2Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        SOLVER_WALK_SEED ^ 0x7773,
    );
    let p_full = solve_humbert_ic_cold(
        &p_inst,
        &p_gen,
        &p_q,
        IcMode::FullIota0Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        SOLVER_WALK_SEED ^ 0x7774,
    );
    let p_rho = cyclefree_pollard_rho(&p_ce, &p_gen, &p_q, p_inst.r, POLLARD_RHO_SEED ^ 0x7775);
    let eval_pt_rec = eval_point(&p_inst, &p_gen, &p_q);
    let planted_control_ok = p_0lp.verified
        && p_0lp.x_recovered == PLANTED_CONTROL_SECRET
        && p_1lp.verified
        && p_1lp.x_recovered == PLANTED_CONTROL_SECRET
        && p_2lp.verified
        && p_2lp.x_recovered == PLANTED_CONTROL_SECRET
        && p_full.verified
        && p_full.x_recovered == PLANTED_CONTROL_SECRET
        && p_rho.x_recovered == Some(PLANTED_CONTROL_SECRET)
        && eval_pt_rec == PLANTED_CONTROL_SECRET;

    let (aa_inst, aa_gen) = inst_283.expect("q=283 instance present");
    let cell_283_a = cells
        .iter()
        .find(|c| c.q == AA_CONTROL_Q && c.stream == "A")
        .unwrap();
    let aa_q = aa_inst.curve4().mul(&aa_gen, cell_283_a.x_secret as u128);
    let aa_base_walk = SOLVER_WALK_SEED ^ AA_CONTROL_Q.wrapping_mul(0x517C_C1B7) ^ 0xAAAA_0001;
    let aa_0lp = solve_humbert_ic_cold(
        &aa_inst,
        &aa_gen,
        &aa_q,
        IcMode::Gttd0Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        aa_base_walk ^ 0x101,
    );
    let aa_1lp = solve_humbert_ic_cold(
        &aa_inst,
        &aa_gen,
        &aa_q,
        IcMode::Gttd1Lp2Core,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        aa_base_walk ^ 0x202,
    );
    let aa_2lp = solve_humbert_ic_cold(
        &aa_inst,
        &aa_gen,
        &aa_q,
        IcMode::Gttd2Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED,
        aa_base_walk ^ 0x303,
    );
    let aa_determinism_ok = aa_0lp.ops30 == cell_283_a.m_0lp.ops30
        && aa_0lp.x_recovered == cell_283_a.x_secret
        && aa_1lp.ops30 == cell_283_a.m_1lp.ops30
        && aa_1lp.x_recovered == cell_283_a.x_secret
        && aa_2lp.ops30 == cell_283_a.m_2lp.ops30
        && aa_2lp.balanced_2lp_cycles == cell_283_a.m_2lp.balanced_2lp_cycles
        && aa_2lp.x_recovered == cell_283_a.x_secret;

    // 4. OLS Regression Slopes vs log(r) (All 7 Primes and Top 4 Primes q in {419, 619, 907, 1327})
    let lgr_all: Vec<f64> = prime_means.iter().map(|r| (r.r as f64).ln()).collect();
    let ols_0lp_all = fit_ols(
        &lgr_all,
        &prime_means
            .iter()
            .map(|r| r.mean_0lp_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_1lp_all = fit_ols(
        &lgr_all,
        &prime_means
            .iter()
            .map(|r| r.mean_1lp_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_2lp_all = fit_ols(
        &lgr_all,
        &prime_means
            .iter()
            .map(|r| r.mean_2lp_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_full_all = fit_ols(
        &lgr_all,
        &prime_means
            .iter()
            .map(|r| r.mean_0lp_full_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_rho_all = fit_ols(
        &lgr_all,
        &prime_means
            .iter()
            .map(|r| r.mean_rho_ops30.ln())
            .collect::<Vec<_>>(),
    );

    let lgr_top4 = &lgr_all[3..];
    let ols_0lp_top4 = fit_ols(
        lgr_top4,
        &prime_means[3..]
            .iter()
            .map(|r| r.mean_0lp_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_1lp_top4 = fit_ols(
        lgr_top4,
        &prime_means[3..]
            .iter()
            .map(|r| r.mean_1lp_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_2lp_top4 = fit_ols(
        lgr_top4,
        &prime_means[3..]
            .iter()
            .map(|r| r.mean_2lp_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_full_top4 = fit_ols(
        lgr_top4,
        &prime_means[3..]
            .iter()
            .map(|r| r.mean_0lp_full_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_rho_top4 = fit_ols(
        lgr_top4,
        &prime_means[3..]
            .iter()
            .map(|r| r.mean_rho_ops30.ln())
            .collect::<Vec<_>>(),
    );

    // 5. Evaluate Frozen 5-Part Numeric Falsifier from PROTOCOL.md Section 4
    let total_blind_solves = cells.len() * 5;
    let verified_blind_solves = cells
        .iter()
        .map(|c| {
            (c.m_0lp.verified && c.m_0lp.x_recovered == c.x_secret) as usize
                + (c.m_1lp.verified && c.m_1lp.x_recovered == c.x_secret) as usize
                + (c.m_2lp.verified && c.m_2lp.x_recovered == c.x_secret) as usize
                + (c.m_0lp_full.verified && c.m_0lp_full.x_recovered == c.x_secret) as usize
                + c.rho_verified as usize
        })
        .sum::<usize>();
    let all_blind_recovery_ok = verified_blind_solves == total_blind_solves
        && cells.iter().all(|c| {
            c.all_verified && c.is_ordinary && c.j_not_0_1728 && c.j_orbit_4
        });
    let max_pure_ic_unfolded = cells
        .iter()
        .map(|c| c.m_2lp.pure_ic_unfolded_ratio)
        .fold(0.0f64, f64::max);
    let max_pure_ic_folded = cells
        .iter()
        .map(|c| c.m_2lp.pure_ic_folded_ratio)
        .fold(0.0f64, f64::max);
    let all_pure_ic_ok = max_pure_ic_unfolded < PURE_IC_MAX_RATIO;

    let all_cells_positive_2lp_cycles = cells.iter().all(|c| c.m_2lp.balanced_2lp_cycles > 0);
    let top4_ablation_win = prime_means[3..]
        .iter()
        .all(|pm| pm.mean_2lp_ops30 < pm.mean_1lp_ops30 && pm.mean_2lp_ops30 < pm.mean_0lp_ops30);
    let top4_falling_ratio = prime_means[3]
        .ratio_2lp_over_rho
        > prime_means[4].ratio_2lp_over_rho
        && prime_means[4].ratio_2lp_over_rho > prime_means[5].ratio_2lp_over_rho
        && prime_means[5].ratio_2lp_over_rho > prime_means[6].ratio_2lp_over_rho;
    let crossover_at_1327 = prime_means[6].ratio_2lp_over_rho < 1.00;
    let slope_sub_rho = ols_2lp_all.slope < 0.48 && ols_2lp_top4.slope < 0.48;

    let falsifier_triggered = all_blind_recovery_ok
        && panel1_all_ok
        && planted_control_ok
        && aa_determinism_ok
        && all_pure_ic_ok
        && all_cells_positive_2lp_cycles
        && top4_ablation_win
        && top4_falling_ratio
        && crossover_at_1327
        && slope_sub_rho;

    let verdict = if falsifier_triggered {
        "SUPPORTED"
    } else {
        "FALSIFIED"
    };

    let elapsed_s = t_suite.elapsed().as_secs_f64();
    let rss_kb = peak_rss_kb();
    eprintln!(
        "[done] verdict={} falsifier_triggered={} verified={}/{} max_pure_uf={:.4} slope_2lp_all={:.4} slope_2lp_top4={:.4} q1327_2lp_over_rho={:.3}x elapsed={:.2}s rss={}KB",
        verdict,
        falsifier_triggered,
        verified_blind_solves,
        total_blind_solves,
        max_pure_ic_unfolded,
        ols_2lp_all.slope,
        ols_2lp_top4.slope,
        prime_means[6].ratio_2lp_over_rho,
        elapsed_s,
        rss_kb
    );

    // 6. Emit full canonical JSON artifact
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"HUMBERT-G5-2LP-GTTD-20261222\",\n");
    json.push_str("  \"lead_id\": \"LEAD-TRF-quartic-genus5-humbert-cover\",\n");
    json.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    json.push_str("  \"transfers_to_prime_field_fp\": false,\n");
    json.push_str(&format!("  \"elapsed_s\": {elapsed_s:.4},\n"));
    json.push_str(&format!("  \"peak_rss_kb\": {rss_kb},\n"));
    json.push_str(&format!("  \"total_blind_solves\": {total_blind_solves},\n"));
    json.push_str(&format!("  \"verified_blind_solves\": {verified_blind_solves},\n"));
    json.push_str(&format!(
        "  \"exact_recovery_rate\": {:.6},\n",
        verified_blind_solves as f64 / total_blind_solves as f64
    ));
    json.push_str(&format!(
        "  \"max_pure_ic_folded_ratio\": {max_pure_ic_folded:.6},\n"
    ));
    json.push_str(&format!(
        "  \"max_pure_ic_unfolded_ratio\": {max_pure_ic_unfolded:.6},\n"
    ));

    json.push_str("  \"controls\": {\n");
    json.push_str(&format!("    \"panel1_all_ok\": {panel1_all_ok},\n"));
    json.push_str(&format!("    \"planted_control_ok\": {planted_control_ok},\n"));
    json.push_str(&format!("    \"aa_determinism_ok\": {aa_determinism_ok},\n"));
    json.push_str(&format!("    \"all_blind_recovery_ok\": {all_blind_recovery_ok},\n"));
    json.push_str(&format!("    \"all_pure_ic_ok\": {all_pure_ic_ok},\n"));
    json.push_str(&format!(
        "    \"all_cells_positive_2lp_cycles\": {all_cells_positive_2lp_cycles},\n"
    ));
    json.push_str(&format!("    \"top4_ablation_win\": {top4_ablation_win},\n"));
    json.push_str(&format!("    \"top4_falling_ratio\": {top4_falling_ratio},\n"));
    json.push_str(&format!("    \"crossover_at_1327\": {crossover_at_1327},\n"));
    json.push_str(&format!("    \"slope_sub_rho\": {slope_sub_rho}\n"));
    json.push_str("  },\n");

    let fmt_ols = |f: &OlsFit| -> String {
        format!(
            "{{\"slope_log_r\":{:.6},\"slope_log_q\":{:.6},\"se_slope_log_r\":{:.6},\"ci95_low_log_r\":{:.6},\"ci95_high_log_r\":{:.6},\"r2\":{:.6}}}",
            f.slope,
            4.0 * f.slope,
            f.se_slope,
            f.slope - 1.96 * f.se_slope,
            f.slope + 1.96 * f.se_slope,
            f.r2
        )
    };
    json.push_str("  \"ols_all_7_primes\": {\n");
    json.push_str(&format!("    \"humbert_0lp\": {},\n", fmt_ols(&ols_0lp_all)));
    json.push_str(&format!("    \"humbert_1lp_2core\": {},\n", fmt_ols(&ols_1lp_all)));
    json.push_str(&format!("    \"humbert_2lp_gttd\": {},\n", fmt_ols(&ols_2lp_all)));
    json.push_str(&format!("    \"humbert_0lp_full\": {},\n", fmt_ols(&ols_full_all)));
    json.push_str(&format!(
        "    \"cyclefree_pollard_rho\": {}\n",
        fmt_ols(&ols_rho_all)
    ));
    json.push_str("  },\n");

    json.push_str("  \"ols_top_4_primes\": {\n");
    json.push_str(&format!("    \"humbert_0lp\": {},\n", fmt_ols(&ols_0lp_top4)));
    json.push_str(&format!("    \"humbert_1lp_2core\": {},\n", fmt_ols(&ols_1lp_top4)));
    json.push_str(&format!("    \"humbert_2lp_gttd\": {},\n", fmt_ols(&ols_2lp_top4)));
    json.push_str(&format!("    \"humbert_0lp_full\": {},\n", fmt_ols(&ols_full_top4)));
    json.push_str(&format!(
        "    \"cyclefree_pollard_rho\": {}\n",
        fmt_ols(&ols_rho_top4)
    ));
    json.push_str("  },\n");

    json.push_str("  \"panel1\": [\n");
    for (idx, p) in panel1.iter().enumerate() {
        let comma = if idx + 1 < panel1.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"q\":{},\"e_order\":{},\"d_order\":{},\"r\":{},\"lpoly_checked\":{},\"lpoly_exact_match\":{},\"wrong_twist_rejected\":{},\"jac_order_match\":{},\"pushforward_8p_ok\":{}}}{comma}\n",
            p.q,
            p.e_order,
            p.d_order,
            p.r,
            p.lpoly_checked,
            p.lpoly_exact_match,
            p.wrong_twist_rejected,
            p.jac_order_match,
            p.pushforward_8p_ok
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"prime_means\": [\n");
    for (idx, pm) in prime_means.iter().enumerate() {
        let comma = if idx + 1 < prime_means.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"q\":{},\"r\":{},\"r_bits\":{:.4},\"fb_b\":{},\"lp_pool_l\":{},\"nx_total\":{},\"pure_ic_folded_ratio\":{:.6},\"pure_ic_unfolded_ratio\":{:.6},\"mean_0lp_ops30\":{:.1},\"mean_1lp_ops30\":{:.1},\"mean_2lp_ops30\":{:.1},\"mean_0lp_full_ops30\":{:.1},\"mean_rho_ops30\":{:.1},\"mean_0lp_ns\":{:.1},\"mean_1lp_ns\":{:.1},\"mean_2lp_ns\":{:.1},\"mean_0lp_full_ns\":{:.1},\"mean_rho_ns\":{:.1},\"ratio_0lp_over_rho\":{:.6},\"ratio_1lp_over_rho\":{:.6},\"ratio_2lp_over_rho\":{:.6},\"ratio_0lp_full_over_rho\":{:.6},\"mean_1lp_collisions\":{:.2},\"mean_2lp_balanced_cycles\":{:.2},\"mean_2lp_closed_cycles\":{:.2},\"mean_2lp_lp_known\":{:.2}}}{comma}\n",
            pm.q,
            pm.r,
            pm.r_bits,
            pm.fb_b,
            pm.lp_pool_l,
            pm.nx_total,
            pm.pure_ic_folded_ratio,
            pm.pure_ic_unfolded_ratio,
            pm.mean_0lp_ops30,
            pm.mean_1lp_ops30,
            pm.mean_2lp_ops30,
            pm.mean_0lp_full_ops30,
            pm.mean_rho_ops30,
            pm.mean_0lp_ns,
            pm.mean_1lp_ns,
            pm.mean_2lp_ns,
            pm.mean_0lp_full_ns,
            pm.mean_rho_ns,
            pm.ratio_0lp_over_rho,
            pm.ratio_1lp_over_rho,
            pm.ratio_2lp_over_rho,
            pm.ratio_0lp_full_over_rho,
            pm.mean_1lp_collisions,
            pm.mean_2lp_balanced_cycles,
            pm.mean_2lp_closed_cycles,
            pm.mean_2lp_lp_known
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"cells\": [\n");
    for (idx, c) in cells.iter().enumerate() {
        let comma = if idx + 1 < cells.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"q\":{},\"stream\":\"{}\",\"e_order\":{},\"d_order\":{},\"r\":{},\"r_bits\":{:.4},\"trace_e\":{},\"is_ordinary\":{},\"j_not_0_1728\":{},\"j_orbit_4\":{},\"x_secret\":{},\"verified\":{},\"humbert_0lp\":{},\"humbert_1lp_2core\":{},\"humbert_2lp_gttd\":{},\"humbert_0lp_full\":{},\"cyclefree_pollard_rho\":{{\"x_recovered\":{},\"verified\":{},\"steps\":{},\"ops30\":{},\"wall_ns\":{},\"dp_stored\":{},\"escapes\":{}}}}}{comma}\n",
            c.q,
            c.stream,
            c.e_order,
            c.d_order,
            c.r,
            c.r_bits,
            c.trace_e,
            c.is_ordinary,
            c.j_not_0_1728,
            c.j_orbit_4,
            c.x_secret,
            c.all_verified,
            format_ic_json(&c.m_0lp),
            format_ic_json(&c.m_1lp),
            format_ic_json(&c.m_2lp),
            format_ic_json(&c.m_0lp_full),
            c.m_rho.x_recovered.unwrap_or(0),
            c.rho_verified,
            c.m_rho.steps,
            c.m_rho.ops30,
            c.m_rho.wall_ns,
            c.m_rho.dp_stored,
            c.m_rho.escapes
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(p) = out_path {
        if let Some(parent) = p.parent() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
        fs::write(&p, &json).expect("failed to write measurements JSON");
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::mulr;

    #[test]
    fn panel1_zeta_lpoly_and_pushforward_8p_hold_at_q17() {
        let rec = run_panel1_check(17, true, PANEL1_CURVE_SEED);
        assert!(rec.lpoly_checked);
        assert!(rec.lpoly_exact_match, "L_C(T) != L_E(T^4) L_D(T) at q=17");
        assert!(rec.wrong_twist_rejected, "wrong twist not rejected at q=17");
        assert!(rec.jac_order_match, "#Jac(C) != #E * #D at q=17");
        assert!(rec.pushforward_8p_ok, "pi_0*(T(P)) != [8]P at q=17");
    }

    #[test]
    fn all_five_solvers_recover_blind_ecdlp_under_pure_ic_at_q127() {
        let mut crng = Rng(PANEL2_CURVE_SEED ^ 127u64.wrapping_mul(0x94D0_49BB_1331_11EB));
        let inst = HumbertInstance::sample(127, 1, true, &mut crng);
        assert!(inst.is_ordinary && inst.j_not_0_1728 && inst.j_orbit_4);
        let ce = inst.curve4();
        let cof = inst.e_order / inst.r as u128;
        let gen = loop {
            let pt = ce.mul(&ce.random_point(&inst.sq4, &mut crng), cof);
            if pt.is_some() {
                break pt;
            }
        };
        let cell = run_blind_cell(&inst, &gen, "A", STREAM_A_SECRET_SEED, 0xAAAA_0001);
        assert!(cell.all_verified, "at least one solver failed blind recovery at q=127");
        assert!(
            cell.m_2lp.pure_ic_unfolded_ratio < PURE_IC_MAX_RATIO,
            "Pure-IC cap violated"
        );
        assert!(
            cell.m_2lp.balanced_2lp_cycles > 0,
            "expected > 0 closed balanced 2LP cycles at q=127"
        );
        assert_eq!(eval_point(&inst, &gen, &ce.mul(&gen, 19)), 19);
    }

    #[test]
    fn lanczos_matches_dense_kernel_on_planted_sparse_system() {
        let r = 1_000_003u64;
        let ncols = 90usize;
        let mut rng = Rng(0x1357_9BDF);
        let truth: Vec<u64> = (0..ncols).map(|_| 1 + rng.below(r - 1)).collect();
        let mut rows = Vec::new();
        for i in 0..(ncols + 25) {
            let c1 = i % ncols;
            let mut c2 = rng.below(ncols as u64) as usize;
            while c2 == c1 {
                c2 = rng.below(ncols as u64) as usize;
            }
            let mut c3 = rng.below(ncols as u64) as usize;
            while c3 == c1 || c3 == c2 {
                c3 = rng.below(ncols as u64) as usize;
            }
            let a2 = 1 + rng.below(r - 1);
            let a3 = 1 + rng.below(r - 1);
            let sum = solver::addr(mulr(a2, truth[c2], r), mulr(a3, truth[c3], r), r);
            let a1 = mulr(solver::negr(sum, r), ec::invr(truth[c1], r), r);
            rows.push(solver::merge_row(vec![(c1, a1), (c2, a2), (c3, a3)], r));
        }
        let s_dense = solver::kernel_dense_mod_r(&rows, ncols, r);
        assert_eq!(s_dense.kernel_dim, 1);
        let s_lan = solver::solve_kernel_mod_r(&rows, ncols, ncols - 1, r, 0xCAFE);
        assert_eq!(s_lan.kernel_dim, 1);
        let xv = s_lan.x.unwrap();
        let scale = mulr(truth[ncols - 1], ec::invr(xv[ncols - 1], r), r);
        for c in 0..ncols {
            assert_eq!(mulr(xv[c], scale, r), truth[c]);
        }
    }
}
