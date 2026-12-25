#![forbid(unsafe_code)]
//! HUMBERT-G5-2LP-WALL-CROSSOVER-20261222 — Zero-dependency standalone Rust measurement
//! binary executing uniform-cofactor (`h = 4`, `#E(F_{q^4}) = 4 * r`) replication and
//! `35.1..44.6`-bit `F_{q^4}` wall-clock + `ops30` crossover scale-up of PR `#3398`
//! (`transfers_to_prime_field_fp = false`).

mod ec;
mod field;
mod humbert;
mod poly;
mod solver;

use ec::{Pt4, RhoMetrics, cyclefree_pollard_rho};
use field::Rng;
use humbert::{
    HumbertInstance, IcMode, IcSolveMetrics, Panel1Record, run_panel1_check, solve_humbert_ic_cold,
};
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// Exact frozen seeds & parameters from SEEDS.json (Commit 1)
const UNIFORM_COFACTOR_H: u64 = 4;
const PANEL1_VERIFY_PRIMES: [u64; 3] = [17, 19, 23];
const PANEL1_PUSHFORWARD_PRIMES: [u64; 5] = [17, 19, 23, 29, 31];
const PANEL2_SCALING_PRIMES: [u64; 6] = [619, 911, 1327, 1801, 2411, 3203];
const TARGETS_PER_STREAM: usize = 5;
const GTTD_FB_COEFF: f64 = 0.80;
const PURE_IC_MAX_UNFOLDED_RATIO: f64 = 0.01;
const DUAL_CROSSOVER_MAX_RATIO: f64 = 0.65;

const PANEL1_CURVE_SEED: u64 = 0x5743_3236_5031_4356;
const PANEL2_CURVE_SEED: u64 = 0x5743_3236_4834_4356;
const FB_SUBSET_SEED: u64 = 0x5743_3236_4642_4238;
const STREAM_B_SECRET_SEED: u64 = 0x5354_524d_425f_3236;
const STREAM_BP_SECRET_SEED: u64 = 0x5354_524d_4250_3236;
const SOLVER_WALK_SEED: u64 = 0x5743_3236_5741_4c4b;
const POLLARD_RHO_SEED: u64 = 0x5743_3236_5248_4f34;
const PLANTED_CONTROL_Q: u64 = 619;
const PLANTED_CONTROL_SECRET: u64 = 42;
const AA_CONTROL_Q: u64 = 911;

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
    target_idx: usize,
    e_order: u128,
    d_order: u64,
    r: u64,
    cofactor_h: u64,
    r_bits: f64,
    trace_e: i128,
    is_ordinary: bool,
    j_not_0_1728: bool,
    j_orbit_4: bool,
    x_secret: u64,
    m_1lp: IcSolveMetrics,
    m_2lp: IcSolveMetrics,
    m_rho: RhoMetrics,
    rho_verified: bool,
    all_verified: bool,
}

#[derive(Clone, Copy, Debug)]
struct StreamStats {
    mean_1lp_ops30: f64,
    median_1lp_ops30: f64,
    mean_2lp_ops30: f64,
    median_2lp_ops30: f64,
    mean_rho_ops30: f64,
    median_rho_ops30: f64,
    mean_1lp_ns: f64,
    median_1lp_ns: f64,
    mean_2lp_ns: f64,
    median_2lp_ns: f64,
    mean_rho_ns: f64,
    median_rho_ns: f64,
    ratio_1lp_over_rho_mean_ops30: f64,
    ratio_2lp_over_rho_mean_ops30: f64,
    ratio_2lp_over_rho_median_ops30: f64,
    ratio_1lp_over_rho_mean_ns: f64,
    ratio_2lp_over_rho_mean_ns: f64,
    ratio_2lp_over_rho_median_ns: f64,
    mean_1lp_collisions: f64,
    mean_2lp_balanced_cycles: f64,
    median_2lp_balanced_cycles: f64,
    mean_2lp_closed_cycles: f64,
    mean_2lp_lp_known: f64,
}

#[derive(Clone, Debug)]
struct PrimeSummaryRow {
    q: u64,
    e_order: u128,
    d_order: u64,
    r: u64,
    cofactor_h: u64,
    r_bits: f64,
    fb_b: usize,
    lp_pool_l: usize,
    nx_total: usize,
    pure_ic_folded_ratio: f64,
    pure_ic_unfolded_ratio: f64,
    stream_b: StreamStats,
    stream_bp: StreamStats,
    pooled: StreamStats,
}

fn mean_f64(xs: &[f64]) -> f64 {
    xs.iter().sum::<f64>() / (xs.len() as f64)
}

fn median_f64(xs: &[f64]) -> f64 {
    let mut v = xs.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

fn summarize_cells(slice: &[&CellMeasurement]) -> StreamStats {
    let ops_1lp: Vec<f64> = slice.iter().map(|c| c.m_1lp.ops30 as f64).collect();
    let ops_2lp: Vec<f64> = slice.iter().map(|c| c.m_2lp.ops30 as f64).collect();
    let ops_rho: Vec<f64> = slice.iter().map(|c| c.m_rho.ops30 as f64).collect();
    let ns_1lp: Vec<f64> = slice.iter().map(|c| c.m_1lp.wall_ns as f64).collect();
    let ns_2lp: Vec<f64> = slice.iter().map(|c| c.m_2lp.wall_ns as f64).collect();
    let ns_rho: Vec<f64> = slice.iter().map(|c| c.m_rho.wall_ns as f64).collect();
    let col_1lp: Vec<f64> = slice
        .iter()
        .map(|c| c.m_1lp.one_lp_collisions as f64)
        .collect();
    let bal_2lp: Vec<f64> = slice
        .iter()
        .map(|c| c.m_2lp.balanced_2lp_cycles as f64)
        .collect();
    let cls_2lp: Vec<f64> = slice
        .iter()
        .map(|c| c.m_2lp.closed_2lp_cycles as f64)
        .collect();
    let kn_2lp: Vec<f64> = slice
        .iter()
        .map(|c| c.m_2lp.lp_known_for_descent as f64)
        .collect();

    let mean_1lp_ops30 = mean_f64(&ops_1lp);
    let median_1lp_ops30 = median_f64(&ops_1lp);
    let mean_2lp_ops30 = mean_f64(&ops_2lp);
    let median_2lp_ops30 = median_f64(&ops_2lp);
    let mean_rho_ops30 = mean_f64(&ops_rho);
    let median_rho_ops30 = median_f64(&ops_rho);

    let mean_1lp_ns = mean_f64(&ns_1lp);
    let median_1lp_ns = median_f64(&ns_1lp);
    let mean_2lp_ns = mean_f64(&ns_2lp);
    let median_2lp_ns = median_f64(&ns_2lp);
    let mean_rho_ns = mean_f64(&ns_rho);
    let median_rho_ns = median_f64(&ns_rho);

    StreamStats {
        mean_1lp_ops30,
        median_1lp_ops30,
        mean_2lp_ops30,
        median_2lp_ops30,
        mean_rho_ops30,
        median_rho_ops30,
        mean_1lp_ns,
        median_1lp_ns,
        mean_2lp_ns,
        median_2lp_ns,
        mean_rho_ns,
        median_rho_ns,
        ratio_1lp_over_rho_mean_ops30: mean_1lp_ops30 / mean_rho_ops30,
        ratio_2lp_over_rho_mean_ops30: mean_2lp_ops30 / mean_rho_ops30,
        ratio_2lp_over_rho_median_ops30: median_2lp_ops30 / median_rho_ops30,
        ratio_1lp_over_rho_mean_ns: mean_1lp_ns / mean_rho_ns,
        ratio_2lp_over_rho_mean_ns: mean_2lp_ns / mean_rho_ns,
        ratio_2lp_over_rho_median_ns: median_2lp_ns / median_rho_ns,
        mean_1lp_collisions: mean_f64(&col_1lp),
        mean_2lp_balanced_cycles: mean_f64(&bal_2lp),
        median_2lp_balanced_cycles: median_f64(&bal_2lp),
        mean_2lp_closed_cycles: mean_f64(&cls_2lp),
        mean_2lp_lp_known: mean_f64(&kn_2lp),
    }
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
    let r2 = if syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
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

fn format_stream_stats_json(s: &StreamStats) -> String {
    format!(
        "{{\"mean_1lp_ops30\":{:.1},\"median_1lp_ops30\":{:.1},\"mean_2lp_ops30\":{:.1},\"median_2lp_ops30\":{:.1},\"mean_rho_ops30\":{:.1},\"median_rho_ops30\":{:.1},\"mean_1lp_ns\":{:.1},\"median_1lp_ns\":{:.1},\"mean_2lp_ns\":{:.1},\"median_2lp_ns\":{:.1},\"mean_rho_ns\":{:.1},\"median_rho_ns\":{:.1},\"ratio_1lp_over_rho_mean_ops30\":{:.6},\"ratio_2lp_over_rho_mean_ops30\":{:.6},\"ratio_2lp_over_rho_median_ops30\":{:.6},\"ratio_1lp_over_rho_mean_ns\":{:.6},\"ratio_2lp_over_rho_mean_ns\":{:.6},\"ratio_2lp_over_rho_median_ns\":{:.6},\"mean_1lp_collisions\":{:.2},\"mean_2lp_balanced_cycles\":{:.2},\"median_2lp_balanced_cycles\":{:.2},\"mean_2lp_closed_cycles\":{:.2},\"mean_2lp_lp_known\":{:.2}}}",
        s.mean_1lp_ops30,
        s.median_1lp_ops30,
        s.mean_2lp_ops30,
        s.median_2lp_ops30,
        s.mean_rho_ops30,
        s.median_rho_ops30,
        s.mean_1lp_ns,
        s.median_1lp_ns,
        s.mean_2lp_ns,
        s.median_2lp_ns,
        s.mean_rho_ns,
        s.median_rho_ns,
        s.ratio_1lp_over_rho_mean_ops30,
        s.ratio_2lp_over_rho_mean_ops30,
        s.ratio_2lp_over_rho_median_ops30,
        s.ratio_1lp_over_rho_mean_ns,
        s.ratio_2lp_over_rho_mean_ns,
        s.ratio_2lp_over_rho_median_ns,
        s.mean_1lp_collisions,
        s.mean_2lp_balanced_cycles,
        s.median_2lp_balanced_cycles,
        s.mean_2lp_closed_cycles,
        s.mean_2lp_lp_known
    )
}

fn run_blind_cell(
    inst: &HumbertInstance,
    gen: &Pt4,
    stream: &'static str,
    target_idx: usize,
    secret_seed: u64,
    stream_tag: u64,
) -> CellMeasurement {
    let idx_mix = (target_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    let mut srng = Rng(secret_seed ^ inst.p.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ idx_mix);
    let x_secret = 1 + srng.below(inst.r - 1);
    let ce = inst.curve4();
    let target_q = ce.mul(gen, x_secret as u128);

    let base_walk = SOLVER_WALK_SEED
        ^ inst.p.wrapping_mul(0x517C_C1B7)
        ^ stream_tag
        ^ idx_mix.rotate_left(17);
    let m_1lp = solve_humbert_ic_cold(
        inst,
        gen,
        &target_q,
        IcMode::Gttd1Lp2Core,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED ^ idx_mix.rotate_left(7),
        base_walk ^ 0x202,
    );
    let m_2lp = solve_humbert_ic_cold(
        inst,
        gen,
        &target_q,
        IcMode::Gttd2Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED ^ idx_mix.rotate_left(7),
        base_walk ^ 0x303,
    );
    let m_rho = cyclefree_pollard_rho(
        &ce,
        gen,
        &target_q,
        inst.r,
        POLLARD_RHO_SEED ^ inst.p.wrapping_mul(0xD1B5_4A32) ^ stream_tag ^ idx_mix,
    );
    let rho_verified = m_rho.x_recovered == Some(x_secret)
        && ce.mul(gen, m_rho.x_recovered.unwrap_or(0) as u128) == target_q;

    let all_verified = m_1lp.verified
        && m_1lp.x_recovered == x_secret
        && m_2lp.verified
        && m_2lp.x_recovered == x_secret
        && rho_verified
        && m_1lp.iota_invariants_ok
        && m_2lp.iota_invariants_ok
        && m_1lp.pushforward_8p_ok
        && m_2lp.pushforward_8p_ok;

    CellMeasurement {
        q: inst.p,
        stream,
        target_idx,
        e_order: inst.e_order,
        d_order: inst.d_order,
        r: inst.r,
        cofactor_h: inst.cofactor_h,
        r_bits: (inst.r as f64).log2(),
        trace_e: inst.trace_e,
        is_ordinary: inst.is_ordinary,
        j_not_0_1728: inst.j_not_0_1728,
        j_orbit_4: inst.j_orbit_4,
        x_secret,
        m_1lp,
        m_2lp,
        m_rho,
        rho_verified,
        all_verified,
    }
}

fn dual_crossover_passes(st: &StreamStats, thresh: f64) -> bool {
    st.ratio_2lp_over_rho_mean_ops30 < thresh
        && st.ratio_2lp_over_rho_median_ops30 < thresh
        && st.ratio_2lp_over_rho_mean_ns < thresh
        && st.ratio_2lp_over_rho_median_ns < thresh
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

    // 2. Panel 2: Uniform Cofactor h = 4 Scaling Matrix across 6 Primes x (5 Stream B + 5 Stream B')
    let mut cells: Vec<CellMeasurement> = Vec::new();
    let mut prime_summaries: Vec<PrimeSummaryRow> = Vec::new();
    let mut inst_planted: Option<(HumbertInstance, Pt4)> = None;
    let mut inst_aa: Option<(HumbertInstance, Pt4)> = None;

    for &q in &PANEL2_SCALING_PRIMES {
        let mut crng = Rng(PANEL2_CURVE_SEED ^ q.wrapping_mul(0x94D0_49BB_1331_11EB));
        let inst = HumbertInstance::sample(q, 1, true, &mut crng);
        assert_eq!(inst.cofactor_h, UNIFORM_COFACTOR_H);
        assert_eq!(inst.e_order, (UNIFORM_COFACTOR_H as u128) * (inst.r as u128));
        let ce = inst.curve4();
        let gen = loop {
            let pt = ce.mul(&ce.random_point(&inst.sq4, &mut crng), UNIFORM_COFACTOR_H as u128);
            if pt.is_some() {
                break pt;
            }
        };
        assert!(ce.mul(&gen, inst.r as u128).is_none());

        if q == PLANTED_CONTROL_Q {
            inst_planted = Some((inst.clone(), gen));
        }
        if q == AA_CONTROL_Q {
            inst_aa = Some((inst.clone(), gen));
        }

        let start_idx = cells.len();
        for t_idx in 0..TARGETS_PER_STREAM {
            cells.push(run_blind_cell(
                &inst,
                &gen,
                "B",
                t_idx,
                STREAM_B_SECRET_SEED,
                0xBBBB_1001,
            ));
        }
        for t_idx in 0..TARGETS_PER_STREAM {
            cells.push(run_blind_cell(
                &inst,
                &gen,
                "B_prime",
                t_idx,
                STREAM_BP_SECRET_SEED,
                0xBBBB_2002,
            ));
        }

        let q_cells = &cells[start_idx..];
        let b_refs: Vec<&CellMeasurement> = q_cells.iter().filter(|c| c.stream == "B").collect();
        let bp_refs: Vec<&CellMeasurement> =
            q_cells.iter().filter(|c| c.stream == "B_prime").collect();
        let all_refs: Vec<&CellMeasurement> = q_cells.iter().collect();

        let stream_b = summarize_cells(&b_refs);
        let stream_bp = summarize_cells(&bp_refs);
        let pooled = summarize_cells(&all_refs);
        let c0 = &q_cells[0];
        let ok_cnt = q_cells.iter().filter(|c| c.all_verified).count();

        eprintln!(
            "[panel2] q={:4} h={} r={:14} ({:.2}b) |B|={:3} |L|={:4} pure_uf={:.4} | ops30: 1LP={:.1}M 2LP={:.1}M rho={:.1}M (2LP/rho={:.3}x) | wall: 1LP={:.1}ms 2LP={:.1}ms rho={:.1}ms (2LP/rho={:.3}x) | bal_cyc={:.1} ok={}/{}",
            q,
            inst.cofactor_h,
            inst.r,
            (inst.r as f64).log2(),
            c0.m_2lp.fb_b,
            c0.m_2lp.lp_pool_l,
            c0.m_2lp.pure_ic_unfolded_ratio,
            pooled.mean_1lp_ops30 / 1e6,
            pooled.mean_2lp_ops30 / 1e6,
            pooled.mean_rho_ops30 / 1e6,
            pooled.ratio_2lp_over_rho_mean_ops30,
            pooled.mean_1lp_ns / 1e6,
            pooled.mean_2lp_ns / 1e6,
            pooled.mean_rho_ns / 1e6,
            pooled.ratio_2lp_over_rho_mean_ns,
            pooled.mean_2lp_balanced_cycles,
            ok_cnt,
            q_cells.len()
        );

        prime_summaries.push(PrimeSummaryRow {
            q,
            e_order: inst.e_order,
            d_order: inst.d_order,
            r: inst.r,
            cofactor_h: inst.cofactor_h,
            r_bits: (inst.r as f64).log2(),
            fb_b: c0.m_2lp.fb_b,
            lp_pool_l: c0.m_2lp.lp_pool_l,
            nx_total: c0.m_2lp.nx_total,
            pure_ic_folded_ratio: c0.m_2lp.pure_ic_folded_ratio,
            pure_ic_unfolded_ratio: c0.m_2lp.pure_ic_unfolded_ratio,
            stream_b,
            stream_bp,
            pooled,
        });
    }

    // 3. Controls: Planted Scalar Positive Control (q = 619, x = 42) & A/A Determinism (q = 911)
    let (p_inst, p_gen) = inst_planted.expect("q=619 instance present");
    let p_ce = p_inst.curve4();
    let p_q = p_ce.mul(&p_gen, PLANTED_CONTROL_SECRET as u128);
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
    let p_rho = cyclefree_pollard_rho(&p_ce, &p_gen, &p_q, p_inst.r, POLLARD_RHO_SEED ^ 0x7775);
    let eval_pt_rec = eval_point(&p_inst, &p_gen, &p_q);
    let planted_control_ok = p_1lp.verified
        && p_1lp.x_recovered == PLANTED_CONTROL_SECRET
        && p_2lp.verified
        && p_2lp.x_recovered == PLANTED_CONTROL_SECRET
        && p_rho.x_recovered == Some(PLANTED_CONTROL_SECRET)
        && eval_pt_rec == PLANTED_CONTROL_SECRET;

    let (aa_inst, aa_gen) = inst_aa.expect("q=911 instance present");
    let cell_aa = cells
        .iter()
        .find(|c| c.q == AA_CONTROL_Q && c.stream == "B" && c.target_idx == 0)
        .unwrap();
    let aa_idx_mix = 1u64.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    let aa_q = aa_inst.curve4().mul(&aa_gen, cell_aa.x_secret as u128);
    let aa_base_walk = SOLVER_WALK_SEED
        ^ AA_CONTROL_Q.wrapping_mul(0x517C_C1B7)
        ^ 0xBBBB_1001
        ^ aa_idx_mix.rotate_left(17);
    let aa_1lp = solve_humbert_ic_cold(
        &aa_inst,
        &aa_gen,
        &aa_q,
        IcMode::Gttd1Lp2Core,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED ^ aa_idx_mix.rotate_left(7),
        aa_base_walk ^ 0x202,
    );
    let aa_2lp = solve_humbert_ic_cold(
        &aa_inst,
        &aa_gen,
        &aa_q,
        IcMode::Gttd2Lp,
        GTTD_FB_COEFF,
        FB_SUBSET_SEED ^ aa_idx_mix.rotate_left(7),
        aa_base_walk ^ 0x303,
    );
    let aa_rho = cyclefree_pollard_rho(
        &aa_inst.curve4(),
        &aa_gen,
        &aa_q,
        aa_inst.r,
        POLLARD_RHO_SEED ^ AA_CONTROL_Q.wrapping_mul(0xD1B5_4A32) ^ 0xBBBB_1001 ^ aa_idx_mix,
    );
    let aa_determinism_ok = aa_1lp.ops30 == cell_aa.m_1lp.ops30
        && aa_1lp.x_recovered == cell_aa.x_secret
        && aa_2lp.ops30 == cell_aa.m_2lp.ops30
        && aa_2lp.balanced_2lp_cycles == cell_aa.m_2lp.balanced_2lp_cycles
        && aa_2lp.x_recovered == cell_aa.x_secret
        && aa_rho.ops30 == cell_aa.m_rho.ops30
        && aa_rho.x_recovered == Some(cell_aa.x_secret);

    // 4. OLS Regression Slopes vs log(r) across all 6 uniform-h=4 primes
    let lgr_all: Vec<f64> = prime_summaries.iter().map(|r| (r.r as f64).ln()).collect();
    let ols_1lp_ops = fit_ols(
        &lgr_all,
        &prime_summaries
            .iter()
            .map(|r| r.pooled.mean_1lp_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_2lp_ops = fit_ols(
        &lgr_all,
        &prime_summaries
            .iter()
            .map(|r| r.pooled.mean_2lp_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_rho_ops = fit_ols(
        &lgr_all,
        &prime_summaries
            .iter()
            .map(|r| r.pooled.mean_rho_ops30.ln())
            .collect::<Vec<_>>(),
    );
    let ols_2lp_wall = fit_ols(
        &lgr_all,
        &prime_summaries
            .iter()
            .map(|r| r.pooled.mean_2lp_ns.ln())
            .collect::<Vec<_>>(),
    );
    let ols_rho_wall = fit_ols(
        &lgr_all,
        &prime_summaries
            .iter()
            .map(|r| r.pooled.mean_rho_ns.ln())
            .collect::<Vec<_>>(),
    );

    // 5. Evaluate Frozen 5-Part Pre-Registered Numeric Falsifier (PROTOCOL.md Section 4)
    let total_blind_solves = cells.len() * 3;
    let verified_blind_solves = cells
        .iter()
        .map(|c| {
            (c.m_1lp.verified && c.m_1lp.x_recovered == c.x_secret) as usize
                + (c.m_2lp.verified && c.m_2lp.x_recovered == c.x_secret) as usize
                + c.rho_verified as usize
        })
        .sum::<usize>();
    let all_blind_recovery_ok = verified_blind_solves == total_blind_solves
        && cells
            .iter()
            .all(|c| c.all_verified && c.is_ordinary && c.j_not_0_1728 && c.j_orbit_4);

    let uniform_cofactor_h4_ok = prime_summaries.iter().all(|ps| {
        ps.cofactor_h == UNIFORM_COFACTOR_H
            && ps.e_order == (UNIFORM_COFACTOR_H as u128) * (ps.r as u128)
            && ec::is_prime_u64(ps.r)
    });
    let max_pure_ic_unfolded = cells
        .iter()
        .map(|c| c.m_2lp.pure_ic_unfolded_ratio)
        .fold(0.0f64, f64::max);
    let max_pure_ic_folded = cells
        .iter()
        .map(|c| c.m_2lp.pure_ic_folded_ratio)
        .fold(0.0f64, f64::max);
    let all_pure_ic_ok = max_pure_ic_unfolded < PURE_IC_MAX_UNFOLDED_RATIO;

    let all_cells_positive_2lp_cycles = cells.iter().all(|c| c.m_2lp.balanced_2lp_cycles > 0);
    let all_primes_2lp_beats_1lp = prime_summaries.iter().all(|ps| {
        ps.pooled.mean_2lp_ops30 < ps.pooled.mean_1lp_ops30
            && ps.pooled.median_2lp_ops30 < ps.pooled.median_1lp_ops30
            && ps.pooled.mean_2lp_ns < ps.pooled.mean_1lp_ns
            && ps.pooled.median_2lp_ns < ps.pooled.median_1lp_ns
    });

    let q1327_row = &prime_summaries[2];
    assert_eq!(q1327_row.q, 1327);
    let q1327_replicates_sub_rho_ops30 = q1327_row.pooled.ratio_2lp_over_rho_mean_ops30 < 1.00
        && q1327_row.pooled.ratio_2lp_over_rho_median_ops30 < 1.00;
    let slope_sub_rho_ok = ols_2lp_ops.slope < 0.45 && ols_2lp_ops.slope < ols_rho_ops.slope;

    let q1801_row = &prime_summaries[3];
    let q2411_row = &prime_summaries[4];
    let q3203_row = &prime_summaries[5];
    assert_eq!(q1801_row.q, 1801);
    assert_eq!(q2411_row.q, 2411);
    assert_eq!(q3203_row.q, 3203);

    let top2_dual_crossover_lt_065 =
        dual_crossover_passes(&q2411_row.stream_b, DUAL_CROSSOVER_MAX_RATIO)
            && dual_crossover_passes(&q2411_row.stream_bp, DUAL_CROSSOVER_MAX_RATIO)
            && dual_crossover_passes(&q3203_row.stream_b, DUAL_CROSSOVER_MAX_RATIO)
            && dual_crossover_passes(&q3203_row.stream_bp, DUAL_CROSSOVER_MAX_RATIO);

    let top3_dual_crossover_lt_065 = top2_dual_crossover_lt_065
        && dual_crossover_passes(&q1801_row.stream_b, DUAL_CROSSOVER_MAX_RATIO)
        && dual_crossover_passes(&q1801_row.stream_bp, DUAL_CROSSOVER_MAX_RATIO);

    let q3203_pooled_dual_lt_050 = dual_crossover_passes(&q3203_row.pooled, 0.50);
    let strict_6prime_ratio_monotonic_ops30 = prime_summaries
        .windows(2)
        .all(|w| w[0].pooled.ratio_2lp_over_rho_mean_ops30 > w[1].pooled.ratio_2lp_over_rho_mean_ops30);
    let strict_6prime_ratio_monotonic_wall = prime_summaries
        .windows(2)
        .all(|w| w[0].pooled.ratio_2lp_over_rho_mean_ns > w[1].pooled.ratio_2lp_over_rho_mean_ns);

    let falsifier_triggered = all_blind_recovery_ok
        && panel1_all_ok
        && planted_control_ok
        && aa_determinism_ok
        && uniform_cofactor_h4_ok
        && all_pure_ic_ok
        && all_cells_positive_2lp_cycles
        && all_primes_2lp_beats_1lp
        && q1327_replicates_sub_rho_ops30
        && slope_sub_rho_ok
        && top2_dual_crossover_lt_065;

    let verdict = if falsifier_triggered {
        "SUPPORTED"
    } else {
        "FALSIFIED"
    };

    let elapsed_s = t_suite.elapsed().as_secs_f64();
    let rss_kb = peak_rss_kb();
    eprintln!(
        "[done] verdict={} falsifier_triggered={} verified={}/{} uniform_h4={} max_pure_uf={:.4} slope_2lp={:.4} slope_rho={:.4} q3203_ops={:.3}x q3203_wall={:.3}x elapsed={:.2}s rss={}KB",
        verdict,
        falsifier_triggered,
        verified_blind_solves,
        total_blind_solves,
        uniform_cofactor_h4_ok,
        max_pure_ic_unfolded,
        ols_2lp_ops.slope,
        ols_rho_ops.slope,
        q3203_row.pooled.ratio_2lp_over_rho_mean_ops30,
        q3203_row.pooled.ratio_2lp_over_rho_mean_ns,
        elapsed_s,
        rss_kb
    );

    // 6. Emit canonical JSON artifact
    let mut json = String::with_capacity(131_072);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"HUMBERT-G5-2LP-WALL-CROSSOVER-20261222\",\n");
    json.push_str("  \"lead_id\": \"LEAD-TRF-quartic-genus5-humbert-cover\",\n");
    json.push_str("  \"replicates_pr\": 3398,\n");
    json.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    json.push_str("  \"transfers_to_prime_field_fp\": false,\n");
    json.push_str(&format!("  \"uniform_cofactor_h\": {UNIFORM_COFACTOR_H},\n"));
    json.push_str(&format!("  \"targets_per_stream\": {TARGETS_PER_STREAM},\n"));
    json.push_str(&format!(
        "  \"total_targets_per_prime\": {},\n",
        2 * TARGETS_PER_STREAM
    ));
    json.push_str(&format!("  \"elapsed_s\": {elapsed_s:.4},\n"));
    json.push_str(&format!("  \"peak_rss_kb\": {rss_kb},\n"));
    json.push_str(&format!("  \"total_blind_solves\": {total_blind_solves},\n"));
    json.push_str(&format!(
        "  \"verified_blind_solves\": {verified_blind_solves},\n"
    ));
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
    json.push_str(&format!(
        "    \"all_blind_recovery_ok\": {all_blind_recovery_ok},\n"
    ));
    json.push_str(&format!(
        "    \"uniform_cofactor_h4_ok\": {uniform_cofactor_h4_ok},\n"
    ));
    json.push_str(&format!("    \"all_pure_ic_ok\": {all_pure_ic_ok},\n"));
    json.push_str(&format!(
        "    \"all_cells_positive_2lp_cycles\": {all_cells_positive_2lp_cycles},\n"
    ));
    json.push_str(&format!(
        "    \"all_primes_2lp_beats_1lp\": {all_primes_2lp_beats_1lp},\n"
    ));
    json.push_str(&format!(
        "    \"q1327_replicates_sub_rho_ops30\": {q1327_replicates_sub_rho_ops30},\n"
    ));
    json.push_str(&format!("    \"slope_sub_rho_ok\": {slope_sub_rho_ok},\n"));
    json.push_str(&format!(
        "    \"top2_dual_crossover_lt_065\": {top2_dual_crossover_lt_065},\n"
    ));
    json.push_str(&format!(
        "    \"top3_dual_crossover_lt_065\": {top3_dual_crossover_lt_065},\n"
    ));
    json.push_str(&format!(
        "    \"q3203_pooled_dual_lt_050\": {q3203_pooled_dual_lt_050},\n"
    ));
    json.push_str(&format!(
        "    \"strict_6prime_ratio_monotonic_ops30\": {strict_6prime_ratio_monotonic_ops30},\n"
    ));
    json.push_str(&format!(
        "    \"strict_6prime_ratio_monotonic_wall\": {strict_6prime_ratio_monotonic_wall}\n"
    ));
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
    json.push_str("  \"ols_6_primes\": {\n");
    json.push_str(&format!(
        "    \"humbert_1lp_2core_ops30\": {},\n",
        fmt_ols(&ols_1lp_ops)
    ));
    json.push_str(&format!(
        "    \"humbert_2lp_gttd_ops30\": {},\n",
        fmt_ols(&ols_2lp_ops)
    ));
    json.push_str(&format!(
        "    \"cyclefree_pollard_rho_ops30\": {},\n",
        fmt_ols(&ols_rho_ops)
    ));
    json.push_str(&format!(
        "    \"humbert_2lp_gttd_wall_ns\": {},\n",
        fmt_ols(&ols_2lp_wall)
    ));
    json.push_str(&format!(
        "    \"cyclefree_pollard_rho_wall_ns\": {}\n",
        fmt_ols(&ols_rho_wall)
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

    json.push_str("  \"prime_summaries\": [\n");
    for (idx, ps) in prime_summaries.iter().enumerate() {
        let comma = if idx + 1 < prime_summaries.len() {
            ","
        } else {
            ""
        };
        json.push_str(&format!(
            "    {{\"q\":{},\"e_order\":{},\"d_order\":{},\"r\":{},\"cofactor_h\":{},\"r_bits\":{:.4},\"fb_b\":{},\"lp_pool_l\":{},\"nx_total\":{},\"pure_ic_folded_ratio\":{:.6},\"pure_ic_unfolded_ratio\":{:.6},\"stream_b\":{},\"stream_bp\":{},\"pooled\":{}}}{comma}\n",
            ps.q,
            ps.e_order,
            ps.d_order,
            ps.r,
            ps.cofactor_h,
            ps.r_bits,
            ps.fb_b,
            ps.lp_pool_l,
            ps.nx_total,
            ps.pure_ic_folded_ratio,
            ps.pure_ic_unfolded_ratio,
            format_stream_stats_json(&ps.stream_b),
            format_stream_stats_json(&ps.stream_bp),
            format_stream_stats_json(&ps.pooled)
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"cells\": [\n");
    for (idx, c) in cells.iter().enumerate() {
        let comma = if idx + 1 < cells.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"q\":{},\"stream\":\"{}\",\"target_idx\":{},\"e_order\":{},\"d_order\":{},\"r\":{},\"cofactor_h\":{},\"r_bits\":{:.4},\"trace_e\":{},\"is_ordinary\":{},\"j_not_0_1728\":{},\"j_orbit_4\":{},\"x_secret\":{},\"verified\":{},\"humbert_1lp_2core\":{},\"humbert_2lp_gttd\":{},\"cyclefree_pollard_rho\":{{\"x_recovered\":{},\"verified\":{},\"steps\":{},\"ops30\":{},\"wall_ns\":{},\"dp_stored\":{},\"escapes\":{}}}}}{comma}\n",
            c.q,
            c.stream,
            c.target_idx,
            c.e_order,
            c.d_order,
            c.r,
            c.cofactor_h,
            c.r_bits,
            c.trace_e,
            c.is_ordinary,
            c.j_not_0_1728,
            c.j_orbit_4,
            c.x_secret,
            c.all_verified,
            format_ic_json(&c.m_1lp),
            format_ic_json(&c.m_2lp),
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
    use crate::humbert::FastHyper;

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
    fn fq2_subfield_hyperplane_norm_matches_fq4_reference_bit_for_bit() {
        for &q in &[43u64, 127, 619] {
            let mut rng = Rng(0xABCD_1234 ^ q);
            let inst = HumbertInstance::sample(q, 1, false, &mut rng);
            let fh = FastHyper::new(&inst);
            let mut ops = 0u64;
            for _ in 0..80 {
                let mut c = [0u64; 12];
                c[0] = rng.below(q);
                c[1] = rng.below(q);
                for cj in c.iter_mut().take(6).skip(2) {
                    *cj = rng.below(q);
                }
                let pr_k2 = fh.norm_pre_k2(&c, &mut ops);
                let pr_k4 = fh.norm_pre_k4_ref(&c);
                for t in [0u64, 1, 2, 5, q / 2, q - 1] {
                    let v2 = fh.norm_at_k2(&pr_k2, t, &mut ops);
                    let v4 = fh.norm_at_k4_ref(&pr_k4, t);
                    assert_eq!(
                        v2, v4,
                        "K2 vs K4 hyperplane norm mismatch at q={q}, t={t}"
                    );
                }
            }
        }
    }

    #[test]
    fn uniform_h4_sampler_and_all_three_arms_recover_blind_ecdlp_at_q127() {
        let mut crng = Rng(0x4444_0127);
        let inst = HumbertInstance::sample(127, 1, true, &mut crng);
        assert_eq!(inst.cofactor_h, 4);
        assert_eq!(inst.e_order, 4 * inst.r as u128);
        assert!(ec::is_prime_u64(inst.r));
        assert!(inst.is_ordinary && inst.j_not_0_1728 && inst.j_orbit_4);

        let ce = inst.curve4();
        let gen = loop {
            let pt = ce.mul(&ce.random_point(&inst.sq4, &mut crng), 4);
            if pt.is_some() {
                break pt;
            }
        };
        assert!(ce.on_curve(&gen));
        let cell = run_blind_cell(&inst, &gen, "B", 0, 0x9999_1111, 0xBBBB_1001);
        assert!(cell.all_verified);
        assert!(cell.m_2lp.balanced_2lp_cycles > 0);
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
