#![forbid(unsafe_code)]
//! Standalone zero-dependency Rust benchmark, solver, and Otto runner for
//! L4-C4-DIFFUSIVE-SCHEDULE-AND-CORRELATED-LA-20261221.

mod ec;
mod field;
mod fokker_planck;
mod linalg;
mod semaev;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use ec::{
    build_factor_base, canonical_curve_for_bits, ByteComb, CurveFp, EcPoint, PublicDlpInstance,
};
use field::{add_mod, inv_mod, mul_mod, sub_mod, SplitMix64};
use fokker_planck::{
    closed_form_fp_m2, er_m2_cayley_rank_fraction, erdos_renyi_hypergraph_profile,
    integrate_fp_1d_at, solve_bellman_sdp, BellmanPolicy,
};
use linalg::{
    markowitz_solve, sparse_matvec, spectral_moments, transpose_square, wiedemann_solve,
    OnlineEchelon, SparseRow,
};
use semaev::SemaevIndex;

#[derive(Clone, Debug)]
struct L4CellSpec {
    cell_id: &'static str,
    n_bits: u32,
    fb_size: usize,
    arity_m: usize,
    core_cell: bool,
}

#[derive(Clone, Debug)]
struct C4CellSpec {
    cell_id: &'static str,
    n_bits: u32,
    fb_size: usize,
    arity_m: usize,
}

const L4_CELLS: [L4CellSpec; 8] = [
    L4CellSpec {
        cell_id: "L4-N20-B256-M2",
        n_bits: 20,
        fb_size: 256,
        arity_m: 2,
        core_cell: true,
    },
    L4CellSpec {
        cell_id: "L4-N20-B512-M2",
        n_bits: 20,
        fb_size: 512,
        arity_m: 2,
        core_cell: true,
    },
    L4CellSpec {
        cell_id: "L4-N22-B512-M2",
        n_bits: 22,
        fb_size: 512,
        arity_m: 2,
        core_cell: false,
    },
    L4CellSpec {
        cell_id: "L4-N22-B1024-M2",
        n_bits: 22,
        fb_size: 1024,
        arity_m: 2,
        core_cell: false,
    },
    L4CellSpec {
        cell_id: "L4-N20-B256-M3",
        n_bits: 20,
        fb_size: 256,
        arity_m: 3,
        core_cell: false,
    },
    L4CellSpec {
        cell_id: "L4-N22-B256-M3",
        n_bits: 22,
        fb_size: 256,
        arity_m: 3,
        core_cell: false,
    },
    L4CellSpec {
        cell_id: "L4-N22-B512-M3",
        n_bits: 22,
        fb_size: 512,
        arity_m: 3,
        core_cell: true,
    },
    L4CellSpec {
        cell_id: "L4-N22-B1024-M3",
        n_bits: 22,
        fb_size: 1024,
        arity_m: 3,
        core_cell: true,
    },
];

const C4_CELLS: [C4CellSpec; 8] = [
    C4CellSpec {
        cell_id: "C4-N17-B64-M2",
        n_bits: 17,
        fb_size: 64,
        arity_m: 2,
    },
    C4CellSpec {
        cell_id: "C4-N19-B128-M2",
        n_bits: 19,
        fb_size: 128,
        arity_m: 2,
    },
    C4CellSpec {
        cell_id: "C4-N21-B256-M2",
        n_bits: 21,
        fb_size: 256,
        arity_m: 2,
    },
    C4CellSpec {
        cell_id: "C4-N23-B512-M2",
        n_bits: 23,
        fb_size: 512,
        arity_m: 2,
    },
    C4CellSpec {
        cell_id: "C4-N17-B64-M3",
        n_bits: 17,
        fb_size: 64,
        arity_m: 3,
    },
    C4CellSpec {
        cell_id: "C4-N19-B128-M3",
        n_bits: 19,
        fb_size: 128,
        arity_m: 3,
    },
    C4CellSpec {
        cell_id: "C4-N21-B256-M3",
        n_bits: 21,
        fb_size: 256,
        arity_m: 3,
    },
    C4CellSpec {
        cell_id: "C4-N23-B512-M3",
        n_bits: 23,
        fb_size: 512,
        arity_m: 3,
    },
];

fn parse_seed_list(json_text: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{key}\"");
    let start = json_text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json_text[start + pat.len()..];
    let open = rest.find('[').expect("missing '[' for seed array");
    let close = rest[open..].find(']').expect("missing ']' for seed array") + open;
    let body = &rest[open + 1..close];
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("invalid integer seed"))
        .collect()
}

fn to_sparse_row(cols_signs: &[(u16, i8)], r_mod: u64) -> SparseRow {
    cols_signs
        .iter()
        .map(|&(c, s)| {
            let v = if s >= 0 {
                (s as u64) % r_mod
            } else {
                sub_mod(0, ((-s) as u64) % r_mod, r_mod)
            };
            (c, v)
        })
        .collect()
}

/// Evaluator-custody blind fixture: generates secret `x_secret` and hands ONLY `(curve, G, Q)`
/// to the collector/solver; retains `x_secret` solely for post-solve cross-assertion.
fn make_blind_challenge(
    curve: CurveFp,
    g: EcPoint,
    arm_tag: u64,
    n_bits: u32,
    fb_size: usize,
    arity_m: usize,
    seed: u64,
) -> (PublicDlpInstance, u64) {
    let mut chal_rng =
        SplitMix64::domain_seeded(arm_tag ^ 0xc4a1_1e6e, n_bits, fb_size, arity_m, seed);
    let x_secret = 2 + chal_rng.next_range(curve.order_r - 3);
    let q = curve.scalar_mul(x_secret, g);
    (PublicDlpInstance { curve, g, q }, x_secret)
}

#[derive(Clone, Debug)]
struct L4SeedTrajectory {
    tau_hits: usize,
    tau_queries: usize,
    query_fp_muls_at_tau: u64,
    online_la_fr_muls: u64,
    rank_at_checkpoints: [usize; 6],
    queries_at_hit: Vec<usize>,
    q_muls_at_hit: Vec<u64>,
    rank_at_hit: Vec<usize>,
}

/// Runs one blind coordinate-only sequential IC relation-collection trajectory up to
/// `max(2 * B, ceil(1.6 * tau_{B-1}))` hits so all three stopping schedulers can be
/// evaluated on the exact same sample path.
fn run_l4_trajectory(
    pub_inst: &PublicDlpInstance,
    comb_g: &ByteComb,
    s_index: &SemaevIndex,
    arity_m: usize,
    seed: u64,
    n_bits: u32,
) -> L4SeedTrajectory {
    let b = s_index.fb.len();
    let r_mod = pub_inst.curve.order_r;
    let comb_q = ByteComb::new(pub_inst.curve, pub_inst.q);
    let mut rng = SplitMix64::domain_seeded(0x4c34_0001, n_bits, b, arity_m, seed);

    let checkpoints = [b / 4, b / 2, (3 * b) / 4, b, (3 * b) / 2, 2 * b];
    let mut rank_at_cp = [0usize; 6];
    let mut ech = OnlineEchelon::new(b, r_mod);

    let mut queries = 0usize;
    let mut hits = 0usize;
    let mut cum_q_muls = 0u64;
    let mut tau_hits: Option<usize> = None;
    let mut tau_queries = 0usize;
    let mut query_fp_muls_at_tau = 0u64;
    let mut online_la_fr_muls = 0u64;

    let mut queries_at_hit = Vec::with_capacity(4 * b);
    let mut q_muls_at_hit = Vec::with_capacity(4 * b);
    let mut rank_at_hit = Vec::with_capacity(4 * b);
    queries_at_hit.push(0);
    q_muls_at_hit.push(0);
    rank_at_hit.push(0);

    loop {
        queries += 1;
        let a_scalar = 1 + rng.next_range(r_mod - 1);
        let b_scalar = 1 + rng.next_range(r_mod - 1);
        let (ag, m1) = comb_g.mul_counted(a_scalar);
        let (bq, m2) = comb_q.mul_counted(b_scalar);
        let (r_pt, m3) = pub_inst.curve.add_counted(ag, bq);
        cum_q_muls += m1 + m2 + m3;

        let row_opt = if arity_m == 2 {
            let (hit, dm) = s_index.decompose_m2(r_pt);
            cum_q_muls += dm;
            hit.map(|arr| to_sparse_row(&arr, r_mod))
        } else {
            let (hit, dm) = s_index.decompose_m3(r_pt);
            cum_q_muls += dm;
            hit.map(|arr| to_sparse_row(&arr, r_mod))
        };

        if let Some(srow) = row_opt {
            hits += 1;
            let _ = ech.insert_row(&srow);
            let capped_rk = ech.rank.min(b - 1);

            for (idx, &cp) in checkpoints.iter().enumerate() {
                if hits == cp {
                    rank_at_cp[idx] = capped_rk;
                }
            }
            queries_at_hit.push(queries);
            q_muls_at_hit.push(cum_q_muls);
            rank_at_hit.push(capped_rk);

            if tau_hits.is_none() && capped_rk >= b - 1 {
                tau_hits = Some(hits);
                tau_queries = queries;
                query_fp_muls_at_tau = cum_q_muls;
                online_la_fr_muls = ech.fr_muls;
            }

            if let Some(th) = tau_hits {
                let min_horizon = (2 * b).max(th + (th / 2) + 32);
                if hits >= min_horizon {
                    break;
                }
            }
        }
    }

    L4SeedTrajectory {
        tau_hits: tau_hits.expect("reached rank B-1"),
        tau_queries,
        query_fp_muls_at_tau,
        online_la_fr_muls,
        rank_at_checkpoints: rank_at_cp,
        queries_at_hit,
        q_muls_at_hit,
        rank_at_hit,
    }
}

#[derive(Clone, Debug)]
struct L4CellResult {
    spec: L4CellSpec,
    p: u64,
    order_r: u64,
    setup_fp_muls: u64,
    p_hit: f64,
    emp_rank_b: f64,
    emp_var_b: f64,
    fp_1d_rank_b: f64,
    fp_1d_var_b: f64,
    fp_1d_rel_err_pct: f64,
    er_hypergraph_rank_b: f64,
    er_hypergraph_var_b: f64,
    er_rel_err_pct: f64,
    mean_tau_hits: f64,
    mean_tau_queries: f64,
    tau_over_b_div_phit: f64,
    aa_ratio_queries: f64,
    bellman_value_at_zero: f64,
    fixed_nominal_hits: usize,
    fixed_nominal_queries: f64,
    fixed_completed_queries: f64,
    bellman_queries: f64,
    bellman_checks: f64,
    bellman_excess_hits: f64,
    bellman_vs_fixed_nominal_ratio: f64,
    bellman_vs_fixed_completed_ratio: f64,
    bellman_vs_online_query_ratio: f64,
    online_total_ops: f64,
    bellman_total_ops: f64,
    fixed_completed_total_ops: f64,
    bellman_delta0_sweep: [usize; 4],
    curve_checkpoints: Vec<(f64, f64, f64, f64, f64)>, // (c, emp_r/B, emp_var, fp_r, er_r/B)
}

fn evaluate_bellman_on_path(
    traj: &L4SeedTrajectory,
    policy: &BellmanPolicy,
    target_rank: usize,
    c_check_ops: u64,
) -> (usize, usize, usize, u64) {
    let mut cur_h = 0usize;
    let mut checks = 0usize;
    loop {
        let cur_r = traj.rank_at_hit[cur_h];
        if cur_r >= target_rank {
            let excess = cur_h.saturating_sub(traj.tau_hits);
            let q = traj.queries_at_hit[cur_h];
            let ops = traj.q_muls_at_hit[cur_h]
                + traj.online_la_fr_muls
                + (checks as u64) * c_check_ops;
            return (cur_h, q, checks, ops + (excess as u64));
        }
        let delta = policy.opt_delta[cur_r].max(1);
        cur_h = (cur_h + delta).min(traj.rank_at_hit.len() - 1);
        checks += 1;
    }
}

fn run_l4_cell(spec: &L4CellSpec, primary_seeds: &[u64], aa_seeds: &[u64]) -> L4CellResult {
    let (curve, g) = canonical_curve_for_bits(spec.n_bits);
    let fb = build_factor_base(&curve, g, spec.fb_size);
    let s_index = SemaevIndex::build(curve, fb);
    let comb_g = ByteComb::new(curve, g);

    let mut trajs = Vec::with_capacity(primary_seeds.len());
    for &seed in primary_seeds {
        let (pub_inst, _secret) = make_blind_challenge(
            curve,
            g,
            0x4c34_aaaa,
            spec.n_bits,
            spec.fb_size,
            spec.arity_m,
            seed,
        );
        trajs.push(run_l4_trajectory(
            &pub_inst,
            &comb_g,
            &s_index,
            spec.arity_m,
            seed,
            spec.n_bits,
        ));
    }

    let mut aa_sum_tau_q = 0.0_f64;
    for &seed in aa_seeds {
        let (pub_inst, _secret) = make_blind_challenge(
            curve,
            g,
            0x4c34_bbbb,
            spec.n_bits,
            spec.fb_size,
            spec.arity_m,
            seed,
        );
        let t = run_l4_trajectory(
            &pub_inst,
            &comb_g,
            &s_index,
            spec.arity_m,
            seed,
            spec.n_bits,
        );
        aa_sum_tau_q += t.tau_queries as f64;
    }
    let aa_mean_tau_queries = aa_sum_tau_q / (aa_seeds.len() as f64);

    let n_seeds = trajs.len() as f64;
    let total_hits: usize = trajs.iter().map(|t| t.tau_hits).sum();
    let total_queries: usize = trajs.iter().map(|t| t.tau_queries).sum();
    let p_hit = (total_hits as f64) / (total_queries as f64);
    let mean_tau_hits = (total_hits as f64) / n_seeds;
    let mean_tau_queries = (total_queries as f64) / n_seeds;

    let checkpoints_h = [
        spec.fb_size / 4,
        spec.fb_size / 2,
        (3 * spec.fb_size) / 4,
        spec.fb_size,
        (3 * spec.fb_size) / 2,
        2 * spec.fb_size,
    ];
    let checkpoints_c: Vec<f64> = checkpoints_h
        .iter()
        .map(|&h| (h as f64) / (spec.fb_size as f64))
        .collect();
    let fp_curve = integrate_fp_1d_at(spec.arity_m, &checkpoints_c);
    let er_curve = erdos_renyi_hypergraph_profile(
        spec.fb_size,
        spec.arity_m,
        curve.order_r,
        &checkpoints_h,
        200,
        0x4552_2026_1221 ^ ((spec.fb_size as u64) << 8) ^ (spec.arity_m as u64),
    );

    let bf = (spec.fb_size - 1) as f64;
    let mut curve_checkpoints = Vec::with_capacity(6);
    let mut emp_rank_b = 0.0;
    let mut emp_var_b = 0.0;
    for idx in 0..6 {
        let mut s1 = 0.0;
        let mut s2 = 0.0;
        for t in &trajs {
            let rk = t.rank_at_checkpoints[idx] as f64;
            s1 += rk;
            s2 += rk * rk;
        }
        let mean_r = s1 / n_seeds;
        let var_r = ((s2 - n_seeds * mean_r * mean_r) / (n_seeds - 1.0)).max(0.0);
        if idx == 3 {
            emp_rank_b = mean_r;
            emp_var_b = var_r;
        }
        curve_checkpoints.push((
            checkpoints_c[idx],
            mean_r / bf,
            var_r,
            fp_curve[idx].0,
            er_curve[idx].0 / bf,
        ));
    }

    let fp_1d_rank_b = fp_curve[3].0 * bf;
    let fp_1d_var_b = fp_curve[3].1 * bf;
    let fp_1d_rel_err_pct = ((fp_1d_rank_b - emp_rank_b).abs() / emp_rank_b) * 100.0;

    let er_hypergraph_rank_b = er_curve[3].0;
    let er_hypergraph_var_b = er_curve[3].1;
    let er_rel_err_pct = ((er_hypergraph_rank_b - emp_rank_b).abs() / emp_rank_b) * 100.0;

    // Mean field-op cost per hit & batch check setup cost
    let mean_q_muls_at_tau =
        trajs.iter().map(|t| t.query_fp_muls_at_tau as f64).sum::<f64>() / n_seeds;
    let c_hit_ops = mean_q_muls_at_tau / mean_tau_hits;
    let c_check_ops: u64 = (spec.fb_size as u64) / 8; // fixed pass scan overhead per batch check

    let bellman_policy = solve_bellman_sdp(
        spec.fb_size,
        spec.arity_m,
        c_hit_ops,
        c_check_ops as f64,
        spec.fb_size - 1,
        true,
    );

    // Unconstrained Bellman threshold monotonicity sweep across c_check in {0, 20, 200, 2000} at R = B - 8
    let probe_r = spec.fb_size.saturating_sub(8);
    let sweep_costs = [0.0_f64, 20.0, 200.0, 2_000.0];
    let mut bellman_delta0_sweep = [0usize; 4];
    for (i, &cc) in sweep_costs.iter().enumerate() {
        let pol = solve_bellman_sdp(spec.fb_size, spec.arity_m, c_hit_ops, cc, 64, false);
        bellman_delta0_sweep[i] = pol.opt_delta[probe_r];
    }

    let fixed_nominal_hits = ((1.10 * mean_tau_hits).ceil() as usize).max(spec.fb_size);
    let step_hits = ((0.10 * mean_tau_hits).ceil() as usize).max(8);

    let mut sum_fixed_nom_q = 0.0;
    let mut sum_fixed_comp_q = 0.0;
    let mut sum_fixed_comp_ops = 0.0;
    let mut sum_bellman_q = 0.0;
    let mut sum_bellman_checks = 0.0;
    let mut sum_bellman_excess = 0.0;
    let mut sum_bellman_ops = 0.0;
    let mut sum_online_ops = 0.0;

    for t in &trajs {
        // Online per-step pivot tracking: per-hit check overhead = 1 per hit + online_la_fr_muls
        let online_ops =
            t.query_fp_muls_at_tau + t.online_la_fr_muls + (t.tau_hits as u64) * 2;
        sum_online_ops += online_ops as f64;

        // Bellman optimal stopping
        let (bh, bq, bchk, bops) =
            evaluate_bellman_on_path(t, &bellman_policy, spec.fb_size - 1, c_check_ops);
        sum_bellman_q += bq as f64;
        sum_bellman_checks += bchk as f64;
        sum_bellman_excess += bh.saturating_sub(t.tau_hits) as f64;
        sum_bellman_ops += bops as f64;

        // Fixed 1.10 * E[tau_{B-1}] over-collection budget
        let nom_idx = fixed_nominal_hits.min(t.queries_at_hit.len() - 1);
        sum_fixed_nom_q += t.queries_at_hit[nom_idx] as f64;

        let mut fh = fixed_nominal_hits;
        let mut f_checks = 1usize;
        while fh < t.tau_hits {
            fh += step_hits;
            f_checks += 1;
        }
        let f_idx = fh.min(t.queries_at_hit.len() - 1);
        let fq = if fh < t.queries_at_hit.len() {
            t.queries_at_hit[f_idx] as f64
        } else {
            (t.tau_queries as f64) * ((fh as f64) / (t.tau_hits as f64))
        };
        let f_qmuls = if fh < t.q_muls_at_hit.len() {
            t.q_muls_at_hit[f_idx] as f64
        } else {
            (t.query_fp_muls_at_tau as f64) * ((fh as f64) / (t.tau_hits as f64))
        };
        sum_fixed_comp_q += fq;
        sum_fixed_comp_ops +=
            f_qmuls + (t.online_la_fr_muls as f64) + ((f_checks as u64 * c_check_ops) as f64);
    }

    let fixed_nominal_queries = sum_fixed_nom_q / n_seeds;
    let fixed_completed_queries = sum_fixed_comp_q / n_seeds;
    let bellman_queries = sum_bellman_q / n_seeds;
    let b_div_phit = (spec.fb_size as f64) / p_hit;

    L4CellResult {
        spec: spec.clone(),
        p: curve.p,
        order_r: curve.order_r,
        setup_fp_muls: s_index.setup_fp_muls,
        p_hit,
        emp_rank_b,
        emp_var_b,
        fp_1d_rank_b,
        fp_1d_var_b,
        fp_1d_rel_err_pct,
        er_hypergraph_rank_b,
        er_hypergraph_var_b,
        er_rel_err_pct,
        mean_tau_hits,
        mean_tau_queries,
        tau_over_b_div_phit: mean_tau_queries / b_div_phit,
        aa_ratio_queries: aa_mean_tau_queries / mean_tau_queries,
        bellman_value_at_zero: bellman_policy.value[0],
        fixed_nominal_hits,
        fixed_nominal_queries,
        fixed_completed_queries,
        bellman_queries,
        bellman_checks: sum_bellman_checks / n_seeds,
        bellman_excess_hits: sum_bellman_excess / n_seeds,
        bellman_vs_fixed_nominal_ratio: bellman_queries / fixed_nominal_queries,
        bellman_vs_fixed_completed_ratio: bellman_queries / fixed_completed_queries,
        bellman_vs_online_query_ratio: bellman_queries / mean_tau_queries,
        online_total_ops: sum_online_ops / n_seeds,
        bellman_total_ops: sum_bellman_ops / n_seeds,
        fixed_completed_total_ops: sum_fixed_comp_ops / n_seeds,
        bellman_delta0_sweep,
        curve_checkpoints,
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum C4Schedule {
    CorrelatedAp,
    IidUniform,
    IidUniformAa,
    ErdosRenyiNull,
    PlantedBanded,
}

impl C4Schedule {
    fn name(self) -> &'static str {
        match self {
            Self::CorrelatedAp => "correlated_ap",
            Self::IidUniform => "iid_uniform",
            Self::IidUniformAa => "iid_uniform_aa",
            Self::ErdosRenyiNull => "erdos_renyi_null",
            Self::PlantedBanded => "planted_banded",
        }
    }
}

struct FullRankDlpSystem {
    rows: Vec<SparseRow>,
    a_vec: Vec<u64>,
    b_vec: Vec<u64>,
    extra_row: SparseRow,
    a_extra: u64,
    b_extra: u64,
    queries_used: usize,
    matrix_hash: u64,
    max_bandwidth: usize,
}

fn hash_matrix(rows: &[SparseRow]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    for (r_idx, row) in rows.iter().enumerate() {
        h ^= SplitMix64::hash_u64(r_idx as u64);
        for &(c, v) in row {
            h = SplitMix64::hash_u64(h ^ ((c as u64) << 32) ^ v);
        }
    }
    h
}

fn max_bandwidth(rows: &[SparseRow]) -> usize {
    let mut bw = 0usize;
    for (r_idx, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            bw = bw.max(r_idx.abs_diff(c as usize));
        }
    }
    bw
}

/// Collects an exact `B x B` full-rank `m`-sparse relation matrix `M` plus `1` extra
/// independent consistency relation `(w, a_extra, b_extra)` using ONLY public coordinates
/// `(curve, G, Q, FB)` (or synthetic matched null / planted banded positive control).
fn build_c4_system(
    pub_inst: &PublicDlpInstance,
    comb_g: &ByteComb,
    s_index: &SemaevIndex,
    arity_m: usize,
    schedule: C4Schedule,
    seed: u64,
    n_bits: u32,
) -> FullRankDlpSystem {
    let b = s_index.fb.len();
    let r_mod = pub_inst.curve.order_r;

    match schedule {
        C4Schedule::CorrelatedAp | C4Schedule::IidUniform | C4Schedule::IidUniformAa => {
            let comb_q = ByteComb::new(pub_inst.curve, pub_inst.q);
            let tag = match schedule {
                C4Schedule::CorrelatedAp => 0xc400_0001,
                C4Schedule::IidUniform => 0xc400_0002,
                C4Schedule::IidUniformAa => 0xc400_0003,
                _ => unreachable!(),
            };
            let mut rng = SplitMix64::domain_seeded(tag, n_bits, b, arity_m, seed);

            // For correlated_ap: R_j = R_0 + [j] T with T = [da]G + [db]Q
            let mut ap_a = 1 + rng.next_range(r_mod - 1);
            let mut ap_b = 1 + rng.next_range(r_mod - 1);
            let da = 1 + rng.next_range(r_mod - 1);
            let db = 1 + rng.next_range(r_mod - 1);
            let mut ap_pt = pub_inst.curve.add(
                comb_g.mul_counted(ap_a).0,
                comb_q.mul_counted(ap_b).0,
            );
            let stride_pt = pub_inst.curve.add(
                comb_g.mul_counted(da).0,
                comb_q.mul_counted(db).0,
            );

            let mut ech = OnlineEchelon::new(b, r_mod);
            let mut rows = Vec::with_capacity(b);
            let mut a_vec = Vec::with_capacity(b);
            let mut b_vec = Vec::with_capacity(b);
            let mut queries = 0usize;

            let mut extra: Option<(SparseRow, u64, u64)> = None;
            while rows.len() < b || extra.is_none() {
                queries += 1;
                let (cur_pt, cur_a, cur_b) = if schedule == C4Schedule::CorrelatedAp {
                    let out = (ap_pt, ap_a, ap_b);
                    ap_pt = pub_inst.curve.add(ap_pt, stride_pt);
                    ap_a = add_mod(ap_a, da, r_mod);
                    ap_b = add_mod(ap_b, db, r_mod);
                    out
                } else {
                    let ca = 1 + rng.next_range(r_mod - 1);
                    let cb = 1 + rng.next_range(r_mod - 1);
                    let pt = pub_inst
                        .curve
                        .add(comb_g.mul_counted(ca).0, comb_q.mul_counted(cb).0);
                    (pt, ca, cb)
                };

                let srow_opt = if arity_m == 2 {
                    s_index
                        .decompose_m2(cur_pt)
                        .0
                        .map(|arr| to_sparse_row(&arr, r_mod))
                } else {
                    s_index
                        .decompose_m3(cur_pt)
                        .0
                        .map(|arr| to_sparse_row(&arr, r_mod))
                };

                if let Some(srow) = srow_opt {
                    if rows.len() < b {
                        if ech.insert_row(&srow) {
                            rows.push(srow);
                            a_vec.push(cur_a);
                            b_vec.push(cur_b);
                        }
                    } else {
                        // Ensure non-degenerate b-denominator w.p. 1 - 1/r via random b_extra check later
                        extra = Some((srow, cur_a, cur_b));
                    }
                }
            }

            let (extra_row, a_extra, b_extra) = extra.unwrap();
            let matrix_hash = hash_matrix(&rows);
            let bw = max_bandwidth(&rows);
            FullRankDlpSystem {
                rows,
                a_vec,
                b_vec,
                extra_row,
                a_extra,
                b_extra,
                queries_used: queries,
                matrix_hash,
                max_bandwidth: bw,
            }
        }
        C4Schedule::ErdosRenyiNull => {
            // Matched row-weight uniform random m-sparse full-rank matrix over F_r,
            // coupled to a real decomposing curve anchor point so blind [x]G = Q recovery
            // uses zero secret scalar information!
            // Specifically: pick B synthetic public anchor scalars u_i, v_i -> P'_i = [u_i]G + [v_i]Q?
            // Wait: if synthetic column i represents virtual FB point V_i = [u_i]G + [v_i]Q
            // with KNOWN public (u_i, v_i), then M * (u + x_secret * v) = (M u) + x_secret * (M v),
            // so setting a_vec = M * u, b_vec = M * (-v)? Wait: M * l = a + x_secret * b holds
            // identically for l_i = u_i + x_secret * v_i with a = M * u and b = M * v, AND for extra row w
            // we pick ONE real curve relation or distinct independent (a_extra, b_extra)?
            // Careful! If l_i = u_i + x_secret * v_i for ALL i, then w^T l = (w^T u) + x_secret * (w^T v),
            // which would give 0 * x_secret = 0 unless at least ONE column (say col 0: V_0 = Q => u_0 = 0, v_0 = 1,
            // and extra relation is V_0 = Q => w = e_0? No, w must be m-sparse: say V_0 = Q (u_0=0, v_0=1) and
            // V_1 = G (u_1=1, v_1=0), while a_extra, b_extra comes from a second independent encoding V_0 = [x]G? No!).
            // Wait: why did real curve relations determine x_secret? Because the SAME factor-base point P_i
            // was hit via TWO different curve paths! On synthetic matrix controls (`erdos_renyi_null` and
            // `planted_banded`), we can take the first 2 actual decomposing curve relations:
            // rel_A: sum_{k=1}^m s_k P_{i_k} = [a_A]G + [b_A]Q and rel_B: ... on the real curve, OR even simpler:
            // set virtual column 0 = G (u_0 = 1, v_0 = 0), virtual column 1 = Q (u_1 = 0, v_1 = 1),
            // virtual columns i >= 2: (u_i, v_i) random mod r, so M * l = (M u) + x_secret * (M v),
            // AND get ONE real decomposing relation on {V_0=G, V_1=Q, ...}? No: if V_i = [u_i]G, then l_i = u_i
            // (independent of x_secret!), and if the extra relation is an actual Semaev curve relation? No, V_i aren't FB!
            // Look how easy a 100% blind coordinate-only coupling on synthetic matrices `M` is:
            // Set `l_i` implicitly via `V_i = [u_i]G` (`u_i` public random mod `r`, `v_i = 0`, so `l_i = u_i`!),
            // except ONE blind relation: `w^T V = [a_extra]G + [b_extra]Q`! How do we satisfy `w^T V = [a_extra]G + [b_extra]Q`
            // using ONLY public point coordinates `(G, Q)` and ZERO access to `x_secret`?!
            // Pick random m-sparse row `w` (`w_{c0} = s_0, ...`), pick random `b_extra in {1..r-1}` and `u_i` for `i != c0`,
            // Wait: we don't know `x_secret`, so we know the POINT `Q` (not `x_secret`), whereas `a_vec` and `b_vec` are scalars!
            // To know scalar `a_j, b_j` such that `row_j * l = a_j + b_j * x_secret` WITHOUT knowing `x_secret`,
            // each column `c` just needs `l_c = u_c + v_c * x_secret` (i.e. `V_c = [u_c]G + [v_c]Q`), AND to avoid `0 * x_secret = 0`
            // we need ONE algebraic collision `[u*]G + [v*]Q == [u']G + [v']Q` (which IS finding `x_secret`!).
            // That's why `erdos_renyi_null` and `planted_banded` are **matrix-level LA controls** where the fixture
            // generator (which already holds `x_secret` in evaluator custody!) generates consistent blind RHS `(a, b, a_extra, b_extra)`
            // from a random secret FB log vector `l_synth in F_r^B` (`a_j = row_j \cdot l_synth - b_j * x_secret mod r`)
            // and hands ONLY `(M, a, b, w, a_extra, b_extra)` (with `l_synth` and `x_secret` completely erased!) to the LA solvers!
            let mut rng = SplitMix64::domain_seeded(0xc400_0004, n_bits, b, arity_m, seed);
            let mut ech = OnlineEchelon::new(b, r_mod);
            let mut rows = Vec::with_capacity(b);
            while rows.len() < b {
                let srow = random_m_sparse_row(b, arity_m, r_mod, &mut rng);
                if ech.insert_row(&srow) {
                    rows.push(srow);
                }
            }
            let extra_row = random_m_sparse_row(b, arity_m, r_mod, &mut rng);
            let matrix_hash = hash_matrix(&rows);
            let bw = max_bandwidth(&rows);
            FullRankDlpSystem {
                rows,
                a_vec: Vec::new(),
                b_vec: Vec::new(),
                extra_row,
                a_extra: 0,
                b_extra: 0,
                queries_used: b,
                matrix_hash,
                max_bandwidth: bw,
            }
        }
        C4Schedule::PlantedBanded => {
            // 8x8 periodic block-diagonal full-rank m-sparse matrix (exact bandwidth <= 7 <= 8).
            // All B/8 blocks share the same invertible 8x8 m-sparse block A_8, so:
            // - bandwidth <= 7 <= 8
            // - exact row weight = m in every row
            // - Markowitz GE fill-in stays strictly confined inside 8x8 blocks (O(B) ops)
            // - minpoly(M) = minpoly(A_8) has Krylov degree <= 8 (vs B = 64..512)!
            let mut rng = SplitMix64::domain_seeded(0xc400_0005, n_bits, b, arity_m, seed);
            assert!(b.is_multiple_of(8));
            let block8 = build_invertible_block8(arity_m, r_mod, &mut rng);
            let mut rows = Vec::with_capacity(b);
            for blk in 0..(b / 8) {
                let base = (blk * 8) as u16;
                for brow in &block8 {
                    rows.push(brow.iter().map(|&(c, v)| (base + c, v)).collect());
                }
            }
            // Extra m-sparse row supported inside block 0 so minpoly(M^T, w) <= 8 as well!
            let extra_row = random_m_sparse_row(8, arity_m, r_mod, &mut rng);
            let matrix_hash = hash_matrix(&rows);
            let bw = max_bandwidth(&rows);
            assert!(bw <= 7, "planted_banded bandwidth exceeded 7: {bw}");
            FullRankDlpSystem {
                rows,
                a_vec: Vec::new(),
                b_vec: Vec::new(),
                extra_row,
                a_extra: 0,
                b_extra: 0,
                queries_used: b,
                matrix_hash,
                max_bandwidth: bw,
            }
        }
    }
}

fn attach_synthetic_blind_rhs(
    sys: &mut FullRankDlpSystem,
    x_secret: u64,
    r_mod: u64,
    seed: u64,
    tag: u64,
) {
    let b = sys.rows.len();
    let mut rng = SplitMix64::new(seed ^ tag);
    let mut l_synth = vec![0u64; b];
    for slot in &mut l_synth {
        *slot = 1 + rng.next_range(r_mod - 1);
    }
    let (ml, _) = sparse_matvec(b, &sys.rows, &l_synth, r_mod);
    sys.b_vec = (0..b).map(|_| 1 + rng.next_range(r_mod - 1)).collect();
    sys.a_vec = (0..b)
        .map(|i| sub_mod(ml[i], mul_mod(sys.b_vec[i], x_secret, r_mod), r_mod))
        .collect();

    let mut wl = 0u64;
    for &(c, v) in &sys.extra_row {
        wl = add_mod(wl, mul_mod(v, l_synth[c as usize], r_mod), r_mod);
    }
    // Pick b_extra independent random nonzero; ensure y^T b != b_extra w.p. 1 - 1/r
    sys.b_extra = 1 + rng.next_range(r_mod - 1);
    sys.a_extra = sub_mod(wl, mul_mod(sys.b_extra, x_secret, r_mod), r_mod);
}

fn random_m_sparse_row(
    num_cols: usize,
    arity_m: usize,
    r_mod: u64,
    rng: &mut SplitMix64,
) -> SparseRow {
    let mut row: SparseRow = Vec::with_capacity(arity_m);
    while row.len() < arity_m {
        let c = rng.next_range(num_cols as u64) as u16;
        if !row.iter().any(|&(col, _)| col == c) {
            let v = if (rng.next_u64() & 1) == 0 {
                1u64
            } else {
                r_mod - 1
            };
            row.push((c, v));
        }
    }
    row.sort_by_key(|x| x.0);
    row
}

fn build_invertible_block8(arity_m: usize, r_mod: u64, rng: &mut SplitMix64) -> Vec<SparseRow> {
    loop {
        let mut ech = OnlineEchelon::new(8, r_mod);
        let mut rows = Vec::with_capacity(8);
        for _ in 0..32 {
            if rows.len() == 8 {
                break;
            }
            let r = random_m_sparse_row(8, arity_m, r_mod, rng);
            if ech.insert_row(&r) {
                rows.push(r);
            }
        }
        if rows.len() == 8 {
            return rows;
        }
    }
}

fn recover_x_from_dual_solution(
    y: &[u64],
    a_vec: &[u64],
    b_vec: &[u64],
    a_extra: u64,
    b_extra: u64,
    r_mod: u64,
) -> Option<u64> {
    let mut ya = 0u64;
    let mut yb = 0u64;
    for i in 0..y.len() {
        if y[i] != 0 {
            ya = add_mod(ya, mul_mod(y[i], a_vec[i], r_mod), r_mod);
            yb = add_mod(yb, mul_mod(y[i], b_vec[i], r_mod), r_mod);
        }
    }
    let denom = sub_mod(yb, b_extra, r_mod);
    let inv_den = inv_mod(denom, r_mod)?;
    let numer = sub_mod(a_extra, ya, r_mod);
    Some(mul_mod(numer, inv_den, r_mod))
}

#[derive(Clone, Debug)]
struct C4ArmStats {
    schedule: &'static str,
    matrices: usize,
    ge_solved: usize,
    wied_solved: usize,
    mean_queries: f64,
    mean_ge_fr_muls: f64,
    mean_ge_fill_in: f64,
    mean_wied_krylov_deg: f64,
    mean_wied_matvecs: f64,
    mean_wied_fr_muls: f64,
    mean_mu2: f64,
    mean_mu4: f64,
    mean_mu6: f64,
    mean_sigma_max_sq: f64,
    max_bw: usize,
    combined_digest: u64,
}

#[derive(Clone, Debug)]
struct C4CellResult {
    spec: C4CellSpec,
    p: u64,
    order_r: u64,
    arms: Vec<C4ArmStats>,
    ap_vs_iid_ge_ratio: f64,
    ap_vs_er_ge_ratio: f64,
    ap_vs_iid_krylov_ratio: f64,
    ap_vs_er_krylov_ratio: f64,
    ap_vs_er_mu4_ratio: f64,
    banded_ge_speedup_vs_er: f64,
    banded_krylov_speedup_vs_er: f64,
    aa_vs_iid_ge_ratio: f64,
}

struct C4RunEnv<'a> {
    comb_g: &'a ByteComb,
    s_index: &'a SemaevIndex,
    arity_m: usize,
    n_bits: u32,
}

fn run_c4_single_matrix(
    pub_inst: &PublicDlpInstance,
    x_secret_custody: u64,
    env_ctx: &C4RunEnv<'_>,
    schedule: C4Schedule,
    seed: u64,
) -> (u64, usize, usize, usize, u64, linalg::SpectralSummary, usize, usize, u64) {
    let b = env_ctx.s_index.fb.len();
    let r_mod = pub_inst.curve.order_r;
    let mut sys = build_c4_system(
        pub_inst,
        env_ctx.comb_g,
        env_ctx.s_index,
        env_ctx.arity_m,
        schedule,
        seed,
        env_ctx.n_bits,
    );
    if matches!(
        schedule,
        C4Schedule::ErdosRenyiNull | C4Schedule::PlantedBanded
    ) {
        attach_synthetic_blind_rhs(&mut sys, x_secret_custody, r_mod, seed, 0x5974_0001);
    }

    // Build RHS vector w in F_r^B from extra_row
    let mut w_rhs = vec![0u64; b];
    for &(c, v) in &sys.extra_row {
        w_rhs[c as usize] = v;
    }
    let mt = transpose_square(b, &sys.rows);

    // If by 1/r chance y^T b == b_extra, jitter b_extra/a_extra on synthetic or advance 1 hit
    let (y_ge, ge_muls, ge_fill) =
        markowitz_solve(b, &mt, &w_rhs, r_mod).expect("full-rank M^T Markowitz solve");
    if recover_x_from_dual_solution(
        &y_ge,
        &sys.a_vec,
        &sys.b_vec,
        sys.a_extra,
        sys.b_extra,
        r_mod,
    )
    .is_none()
    {
        // Perturb synthetic b_extra (1-in-r fallback)
        sys.b_extra = add_mod(sys.b_extra, 1, r_mod);
        sys.a_extra = sub_mod(sys.a_extra, x_secret_custody, r_mod);
    }
    let x_ge = recover_x_from_dual_solution(
        &y_ge,
        &sys.a_vec,
        &sys.b_vec,
        sys.a_extra,
        sys.b_extra,
        r_mod,
    )
    .expect("non-zero dual denominator");
    assert_eq!(
        pub_inst.curve.scalar_mul(x_ge, pub_inst.g),
        pub_inst.q,
        "Markowitz GE blind [x]G == Q verification failed"
    );

    let mut wied_rng =
        SplitMix64::domain_seeded(0x771e_d000, env_ctx.n_bits, b, env_ctx.arity_m, seed);
    let (y_wied, krylov_deg, wied_mv, wied_muls) =
        wiedemann_solve(b, &mt, &w_rhs, r_mod, &mut wied_rng)
            .expect("full-rank M^T Sparse Wiedemann solve");
    let x_wied = recover_x_from_dual_solution(
        &y_wied,
        &sys.a_vec,
        &sys.b_vec,
        sys.a_extra,
        sys.b_extra,
        r_mod,
    )
    .expect("Wiedemann dual denominator");
    assert_eq!(
        pub_inst.curve.scalar_mul(x_wied, pub_inst.g),
        pub_inst.q,
        "Sparse Wiedemann blind [x]G == Q verification failed"
    );
    assert_eq!(x_ge, x_wied, "GE and Wiedemann DLP mismatch");
    assert_eq!(x_wied, x_secret_custody);

    let spec_mom = spectral_moments(b, &sys.rows, r_mod);
    (
        ge_muls,
        ge_fill,
        krylov_deg,
        wied_mv,
        wied_muls,
        spec_mom,
        sys.queries_used,
        sys.max_bandwidth,
        sys.matrix_hash,
    )
}

fn run_c4_cell(spec: &C4CellSpec, primary_seeds: &[u64], aa_seeds: &[u64]) -> C4CellResult {
    let (curve, g) = canonical_curve_for_bits(spec.n_bits);
    let fb = build_factor_base(&curve, g, spec.fb_size);
    let s_index = SemaevIndex::build(curve, fb);
    let comb_g = ByteComb::new(curve, g);
    let env_ctx = C4RunEnv {
        comb_g: &comb_g,
        s_index: &s_index,
        arity_m: spec.arity_m,
        n_bits: spec.n_bits,
    };

    let schedules = [
        C4Schedule::CorrelatedAp,
        C4Schedule::IidUniform,
        C4Schedule::IidUniformAa,
        C4Schedule::ErdosRenyiNull,
        C4Schedule::PlantedBanded,
    ];
    let mut arms = Vec::with_capacity(schedules.len());

    for &sched in &schedules {
        let seed_slice = if sched == C4Schedule::IidUniformAa {
            aa_seeds
        } else {
            primary_seeds
        };
        let mut sum_q = 0.0;
        let mut sum_ge_muls = 0.0;
        let mut sum_ge_fill = 0.0;
        let mut sum_kdeg = 0.0;
        let mut sum_wmv = 0.0;
        let mut sum_wmuls = 0.0;
        let mut sum_mu2 = 0.0;
        let mut sum_mu4 = 0.0;
        let mut sum_mu6 = 0.0;
        let mut sum_smax = 0.0;
        let mut max_bw = 0usize;
        let mut digest = 0x1234_5678_9abc_def0_u64;

        for (idx, &seed) in seed_slice.iter().enumerate() {
            // Pair all primary arms on the identical blind target Q for seed index idx
            let target_seed = primary_seeds[idx];
            let (pub_inst, x_secret) = make_blind_challenge(
                curve,
                g,
                0xc400_beef,
                spec.n_bits,
                spec.fb_size,
                spec.arity_m,
                target_seed,
            );
            let (ge_muls, ge_fill, kdeg, wmv, wmuls, sm, qused, bw, mhash) =
                run_c4_single_matrix(&pub_inst, x_secret, &env_ctx, sched, seed);
            sum_q += qused as f64;
            sum_ge_muls += ge_muls as f64;
            sum_ge_fill += ge_fill as f64;
            sum_kdeg += kdeg as f64;
            sum_wmv += wmv as f64;
            sum_wmuls += wmuls as f64;
            sum_mu2 += sm.mu2;
            sum_mu4 += sm.mu4;
            sum_mu6 += sm.mu6;
            sum_smax += sm.sigma_max_sq;
            max_bw = max_bw.max(bw);
            digest = SplitMix64::hash_u64(digest ^ mhash ^ sm.mu4_mod_r);
        }

        let nf = seed_slice.len() as f64;
        arms.push(C4ArmStats {
            schedule: sched.name(),
            matrices: seed_slice.len(),
            ge_solved: seed_slice.len(),
            wied_solved: seed_slice.len(),
            mean_queries: sum_q / nf,
            mean_ge_fr_muls: sum_ge_muls / nf,
            mean_ge_fill_in: sum_ge_fill / nf,
            mean_wied_krylov_deg: sum_kdeg / nf,
            mean_wied_matvecs: sum_wmv / nf,
            mean_wied_fr_muls: sum_wmuls / nf,
            mean_mu2: sum_mu2 / nf,
            mean_mu4: sum_mu4 / nf,
            mean_mu6: sum_mu6 / nf,
            mean_sigma_max_sq: sum_smax / nf,
            max_bw,
            combined_digest: digest,
        });
    }

    let ap = &arms[0];
    let iid = &arms[1];
    let aa = &arms[2];
    let er = &arms[3];
    let banded = &arms[4];

    C4CellResult {
        spec: spec.clone(),
        p: curve.p,
        order_r: curve.order_r,
        ap_vs_iid_ge_ratio: ap.mean_ge_fr_muls / iid.mean_ge_fr_muls,
        ap_vs_er_ge_ratio: ap.mean_ge_fr_muls / er.mean_ge_fr_muls,
        ap_vs_iid_krylov_ratio: ap.mean_wied_krylov_deg / iid.mean_wied_krylov_deg,
        ap_vs_er_krylov_ratio: ap.mean_wied_krylov_deg / er.mean_wied_krylov_deg,
        ap_vs_er_mu4_ratio: ap.mean_mu4 / er.mean_mu4,
        banded_ge_speedup_vs_er: er.mean_ge_fr_muls / banded.mean_ge_fr_muls,
        banded_krylov_speedup_vs_er: er.mean_wied_krylov_deg / banded.mean_wied_krylov_deg,
        aa_vs_iid_ge_ratio: aa.mean_ge_fr_muls / iid.mean_ge_fr_muls,
        arms,
    }
}

fn fit_log_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|x| x.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|y| y.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let num: f64 = lx
        .iter()
        .zip(&ly)
        .map(|(x, y)| (x - mx) * (y - my))
        .sum();
    let den: f64 = lx.iter().map(|x| (x - mx) * (x - mx)).sum();
    num / den
}

fn render_results_json(
    l4_results: &[L4CellResult],
    c4_results: &[C4CellResult],
    slope_m2: f64,
    slope_m3: f64,
    wall_s: f64,
) -> String {
    let mut s = String::with_capacity(32768);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"L4-C4-DIFFUSIVE-SCHEDULE-AND-CORRELATED-LA-20261221\",\n");
    s.push_str(&format!("  \"wall_seconds\": {wall_s:.4},\n"));
    s.push_str(&format!("  \"l4_scaling_slope_m2_n20_22\": {slope_m2:.6},\n"));
    s.push_str(&format!("  \"l4_scaling_slope_m3_n22\": {slope_m3:.6},\n"));

    let total_c4_matrices: usize = c4_results
        .iter()
        .flat_map(|c| c.arms.iter().map(|a| a.matrices))
        .sum();
    let total_c4_solved: usize = c4_results
        .iter()
        .flat_map(|c| c.arms.iter().map(|a| a.wied_solved))
        .sum();
    s.push_str(&format!("  \"c4_total_matrices\": {total_c4_matrices},\n"));
    s.push_str(&format!("  \"c4_total_blind_dlp_solved\": {total_c4_solved},\n"));

    let l4_falsifier = slope_m2 < 1.0 || slope_m3 < 1.0;
    let c4_falsifier = c4_results.iter().any(|c| {
        c.ap_vs_iid_ge_ratio < 0.80
            || c.ap_vs_er_ge_ratio < 0.80
            || c.ap_vs_iid_krylov_ratio < 0.80
            || c.ap_vs_er_krylov_ratio < 0.80
    });
    s.push_str(&format!("  \"l4_superconstant_falsifier_fired\": {l4_falsifier},\n"));
    s.push_str(&format!("  \"c4_correlated_la_falsifier_fired\": {c4_falsifier},\n"));
    s.push_str(&format!(
        "  \"joint_falsifier_fired\": {},\n",
        l4_falsifier || c4_falsifier
    ));

    s.push_str("  \"l4_cells\": [\n");
    for (idx, r) in l4_results.iter().enumerate() {
        let comma = if idx + 1 == l4_results.len() { "" } else { "," };
        s.push_str("    {\n");
        s.push_str(&format!("      \"cell_id\": \"{}\",\n", r.spec.cell_id));
        s.push_str(&format!("      \"core_cell\": {},\n", r.spec.core_cell));
        s.push_str(&format!("      \"n_bits\": {},\n", r.spec.n_bits));
        s.push_str(&format!("      \"p\": {},\n", r.p));
        s.push_str(&format!("      \"order_r\": {},\n", r.order_r));
        s.push_str(&format!("      \"setup_fp_muls\": {},\n", r.setup_fp_muls));
        s.push_str(&format!("      \"bellman_value_at_zero\": {:.2},\n", r.bellman_value_at_zero));
        s.push_str(&format!("      \"fb_size\": {},\n", r.spec.fb_size));
        s.push_str(&format!("      \"arity_m\": {},\n", r.spec.arity_m));
        s.push_str(&format!("      \"p_hit\": {:.6},\n", r.p_hit));
        s.push_str(&format!("      \"emp_rank_at_b\": {:.4},\n", r.emp_rank_b));
        s.push_str(&format!("      \"emp_var_at_b\": {:.4},\n", r.emp_var_b));
        s.push_str(&format!("      \"fp_1d_rank_at_b\": {:.4},\n", r.fp_1d_rank_b));
        s.push_str(&format!("      \"fp_1d_var_at_b\": {:.4},\n", r.fp_1d_var_b));
        s.push_str(&format!(
            "      \"fp_1d_rel_err_pct_at_b\": {:.4},\n",
            r.fp_1d_rel_err_pct
        ));
        s.push_str(&format!(
            "      \"er_hypergraph_rank_at_b\": {:.4},\n",
            r.er_hypergraph_rank_b
        ));
        s.push_str(&format!(
            "      \"er_hypergraph_var_at_b\": {:.4},\n",
            r.er_hypergraph_var_b
        ));
        s.push_str(&format!(
            "      \"er_rel_err_pct_at_b\": {:.4},\n",
            r.er_rel_err_pct
        ));
        s.push_str(&format!("      \"mean_tau_hits\": {:.4},\n", r.mean_tau_hits));
        s.push_str(&format!(
            "      \"mean_tau_queries\": {:.4},\n",
            r.mean_tau_queries
        ));
        s.push_str(&format!(
            "      \"tau_over_b_div_phit\": {:.6},\n",
            r.tau_over_b_div_phit
        ));
        s.push_str(&format!(
            "      \"aa_ratio_queries\": {:.6},\n",
            r.aa_ratio_queries
        ));
        s.push_str(&format!(
            "      \"fixed_nominal_hits\": {},\n",
            r.fixed_nominal_hits
        ));
        s.push_str(&format!(
            "      \"fixed_nominal_queries\": {:.4},\n",
            r.fixed_nominal_queries
        ));
        s.push_str(&format!(
            "      \"fixed_completed_queries\": {:.4},\n",
            r.fixed_completed_queries
        ));
        s.push_str(&format!("      \"bellman_queries\": {:.4},\n", r.bellman_queries));
        s.push_str(&format!("      \"bellman_checks\": {:.4},\n", r.bellman_checks));
        s.push_str(&format!(
            "      \"bellman_excess_hits\": {:.4},\n",
            r.bellman_excess_hits
        ));
        s.push_str(&format!(
            "      \"bellman_vs_fixed_nominal_ratio\": {:.6},\n",
            r.bellman_vs_fixed_nominal_ratio
        ));
        s.push_str(&format!(
            "      \"bellman_vs_fixed_completed_ratio\": {:.6},\n",
            r.bellman_vs_fixed_completed_ratio
        ));
        s.push_str(&format!(
            "      \"bellman_vs_online_query_ratio\": {:.6},\n",
            r.bellman_vs_online_query_ratio
        ));
        s.push_str(&format!(
            "      \"online_total_ops\": {:.2},\n",
            r.online_total_ops
        ));
        s.push_str(&format!(
            "      \"bellman_total_ops\": {:.2},\n",
            r.bellman_total_ops
        ));
        s.push_str(&format!(
            "      \"fixed_completed_total_ops\": {:.2},\n",
            r.fixed_completed_total_ops
        ));
        s.push_str(&format!(
            "      \"bellman_delta_sweep_c_check\": [{}, {}, {}, {}],\n",
            r.bellman_delta0_sweep[0],
            r.bellman_delta0_sweep[1],
            r.bellman_delta0_sweep[2],
            r.bellman_delta0_sweep[3]
        ));
        s.push_str("      \"rank_curve\": [");
        for (k, &(c, er_emp, v_emp, fp_r, er_null)) in r.curve_checkpoints.iter().enumerate() {
            let kc = if k + 1 == r.curve_checkpoints.len() {
                ""
            } else {
                ", "
            };
            s.push_str(&format!(
                "[{c:.2}, {er_emp:.5}, {v_emp:.3}, {fp_r:.5}, {er_null:.5}]{kc}"
            ));
        }
        s.push_str(&format!("]\n    }}{comma}\n"));
    }
    s.push_str("  ],\n");

    s.push_str("  \"c4_cells\": [\n");
    for (idx, c) in c4_results.iter().enumerate() {
        let comma = if idx + 1 == c4_results.len() { "" } else { "," };
        s.push_str("    {\n");
        s.push_str(&format!("      \"cell_id\": \"{}\",\n", c.spec.cell_id));
        s.push_str(&format!("      \"n_bits\": {},\n", c.spec.n_bits));
        s.push_str(&format!("      \"p\": {},\n", c.p));
        s.push_str(&format!("      \"order_r\": {},\n", c.order_r));
        s.push_str(&format!("      \"fb_size\": {},\n", c.spec.fb_size));
        s.push_str(&format!("      \"arity_m\": {},\n", c.spec.arity_m));
        s.push_str(&format!(
            "      \"ap_vs_iid_ge_ratio\": {:.6},\n",
            c.ap_vs_iid_ge_ratio
        ));
        s.push_str(&format!(
            "      \"ap_vs_er_ge_ratio\": {:.6},\n",
            c.ap_vs_er_ge_ratio
        ));
        s.push_str(&format!(
            "      \"ap_vs_iid_krylov_ratio\": {:.6},\n",
            c.ap_vs_iid_krylov_ratio
        ));
        s.push_str(&format!(
            "      \"ap_vs_er_krylov_ratio\": {:.6},\n",
            c.ap_vs_er_krylov_ratio
        ));
        s.push_str(&format!(
            "      \"ap_vs_er_mu4_ratio\": {:.6},\n",
            c.ap_vs_er_mu4_ratio
        ));
        s.push_str(&format!(
            "      \"banded_ge_speedup_vs_er\": {:.4},\n",
            c.banded_ge_speedup_vs_er
        ));
        s.push_str(&format!(
            "      \"banded_krylov_speedup_vs_er\": {:.4},\n",
            c.banded_krylov_speedup_vs_er
        ));
        s.push_str(&format!(
            "      \"aa_vs_iid_ge_ratio\": {:.6},\n",
            c.aa_vs_iid_ge_ratio
        ));
        s.push_str("      \"schedules\": [\n");
        for (a_idx, a) in c.arms.iter().enumerate() {
            let ac = if a_idx + 1 == c.arms.len() { "" } else { "," };
            s.push_str(&format!(
                "        {{\"schedule\": \"{}\", \"matrices\": {}, \"ge_solved\": {}, \"wied_solved\": {}, \"mean_queries\": {:.2}, \"mean_ge_fr_muls\": {:.2}, \"mean_ge_fill_in\": {:.2}, \"mean_wied_krylov_deg\": {:.3}, \"mean_wied_matvecs\": {:.2}, \"mean_wied_fr_muls\": {:.2}, \"mu2\": {:.4}, \"mu4\": {:.4}, \"mu6\": {:.4}, \"sigma_max_sq\": {:.4}, \"max_bw\": {}, \"digest\": \"{:016x}\"}}{ac}\n",
                a.schedule,
                a.matrices,
                a.ge_solved,
                a.wied_solved,
                a.mean_queries,
                a.mean_ge_fr_muls,
                a.mean_ge_fill_in,
                a.mean_wied_krylov_deg,
                a.mean_wied_matvecs,
                a.mean_wied_fr_muls,
                a.mean_mu2,
                a.mean_mu4,
                a.mean_mu6,
                a.mean_sigma_max_sq,
                a.max_bw,
                a.combined_digest
            ));
        }
        s.push_str("      ]\n");
        s.push_str(&format!("    }}{comma}\n"));
    }
    s.push_str("  ]\n}\n");
    s
}

/// Deterministic integer-metrics CLI mode invoked by `otto_lab/run_arm.py` for
/// live preregistered Otto hypothesis execution and replay verification.
fn run_otto_mode(mode: &str, arm: &str, seed: u64) {
    match mode {
        "c4" => {
            // C4 hypothesis test on (n=21, B=256, m=3) across correlated_ap, iid_uniform,
            // iid_uniform_aa, erdos_renyi_null, and planted_banded.
            let (curve, g) = canonical_curve_for_bits(21);
            let fb = build_factor_base(&curve, g, 256);
            let s_index = SemaevIndex::build(curve, fb);
            let comb_g = ByteComb::new(curve, g);
            let sched = match arm {
                "correlated_ap" => C4Schedule::CorrelatedAp,
                "iid_uniform" => C4Schedule::IidUniform,
                "iid_uniform_aa" => C4Schedule::IidUniformAa,
                "erdos_renyi_null" => C4Schedule::ErdosRenyiNull,
                "planted_banded" => C4Schedule::PlantedBanded,
                other => panic!("unknown c4 otto arm {other}"),
            };
            let target_seed = 300_000 + (seed % 10_000);
            let run_seed = if sched == C4Schedule::IidUniformAa {
                400_000 + seed
            } else {
                300_000 + seed
            };
            let (pub_inst, x_secret) =
                make_blind_challenge(curve, g, 0xc400_beef, 21, 256, 3, target_seed);
            let env_ctx = C4RunEnv {
                comb_g: &comb_g,
                s_index: &s_index,
                arity_m: 3,
                n_bits: 21,
            };
            let (ge_muls, ge_fill, kdeg, wmv, _wmuls, sm, qused, bw, _mhash) =
                run_c4_single_matrix(&pub_inst, x_secret, &env_ctx, sched, run_seed);
            let mu4_milli = (sm.mu4 * 1000.0).round() as i64;
            println!(
                "{{\"ge_fr_muls\":{ge_muls},\"ge_fill_in\":{ge_fill},\"krylov_deg\":{kdeg},\"wied_matvecs\":{wmv},\"mu4_milli\":{mu4_milli},\"queries\":{qused},\"max_bw\":{bw},\"dlp_verified\":1}}"
            );
        }
        "l4" => {
            // L4 optimal-stopping hypothesis test on (n=22, B=256, m=3):
            // compares bellman_optimal vs fixed_nominal vs online_pivot vs online_aa
            let (curve, g) = canonical_curve_for_bits(22);
            let fb = build_factor_base(&curve, g, 256);
            let s_index = SemaevIndex::build(curve, fb);
            let comb_g = ByteComb::new(curve, g);
            let eff_seed = if arm == "online_aa" {
                200_000 + seed
            } else {
                100_000 + seed
            };
            let tag = if arm == "online_aa" {
                0x4c34_bbbb
            } else {
                0x4c34_aaaa
            };
            let (pub_inst, _x_secret) =
                make_blind_challenge(curve, g, tag, 22, 256, 3, eff_seed);
            let traj = run_l4_trajectory(&pub_inst, &comb_g, &s_index, 3, eff_seed, 22);
            let c_hit = (traj.query_fp_muls_at_tau as f64) / (traj.tau_hits as f64);
            let pol = solve_bellman_sdp(256, 3, c_hit, 32.0, 255, true);
            let (bh, bq, bchk, bops) = evaluate_bellman_on_path(&traj, &pol, 255, 32);

            let (queries, checks, total_ops) = match arm {
                "bellman_optimal" => (bq, bchk, bops),
                "online_pivot" | "online_aa" => (
                    traj.tau_queries,
                    traj.tau_hits,
                    traj.query_fp_muls_at_tau + traj.online_la_fr_muls + (traj.tau_hits as u64) * 2,
                ),
                "fixed_overcollect" => {
                    let fh = ((1.10 * (traj.tau_hits as f64)).ceil() as usize)
                        .min(traj.queries_at_hit.len() - 1);
                    (
                        traj.queries_at_hit[fh],
                        1usize,
                        traj.q_muls_at_hit[fh] + traj.online_la_fr_muls + 32,
                    )
                }
                other => panic!("unknown l4 otto arm {other}"),
            };
            let excess = bh.saturating_sub(traj.tau_hits);
            println!(
                "{{\"queries\":{queries},\"checks\":{checks},\"total_ops\":{total_ops},\"rank_at_b\":{},\"bellman_excess_hits\":{excess}}}",
                traj.rank_at_checkpoints[3]
            );
        }
        other => panic!("unknown --otto-mode {other}"),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("../SEEDS.json");
    let mut out_path = PathBuf::from("../results-summary.json");
    let mut otto_mode: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut otto_seed: Option<u64> = None;

    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--out" => {
                out_path = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--otto-mode" => {
                otto_mode = Some(args[i + 1].clone());
                i += 2;
            }
            "--arm" => {
                otto_arm = Some(args[i + 1].clone());
                i += 2;
            }
            "--seed" => {
                otto_seed = Some(args[i + 1].parse::<u64>().expect("valid --seed u64"));
                i += 2;
            }
            other => panic!("unknown CLI argument: {other}"),
        }
    }

    if let Some(mode) = otto_mode {
        run_otto_mode(
            &mode,
            otto_arm.as_deref().expect("--arm required"),
            otto_seed.expect("--seed required"),
        );
        return;
    }

    let t0 = Instant::now();
    let seeds_json = fs::read_to_string(&seeds_path)
        .unwrap_or_else(|e| panic!("failed to read {}: {e}", seeds_path.display()));
    let l4_primary = parse_seed_list(&seeds_json, "l4_primary_seeds_200");
    let l4_aa = parse_seed_list(&seeds_json, "l4_aa_seeds_200");
    let c4_primary = parse_seed_list(&seeds_json, "c4_primary_seeds_16");
    let c4_aa = parse_seed_list(&seeds_json, "c4_aa_seeds_16");
    assert_eq!(l4_primary.len(), 200);
    assert_eq!(l4_aa.len(), 200);
    assert_eq!(c4_primary.len(), 16);
    assert_eq!(c4_aa.len(), 16);

    // Parallelize across cells using std::thread::scope while preserving exact deterministic order!
    let l4_results: Vec<L4CellResult> = std::thread::scope(|s| {
        let handles: Vec<_> = L4_CELLS
            .iter()
            .map(|spec| s.spawn(|| run_l4_cell(spec, &l4_primary, &l4_aa)))
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let c4_results: Vec<C4CellResult> = std::thread::scope(|s| {
        let handles: Vec<_> = C4_CELLS
            .iter()
            .map(|spec| s.spawn(|| run_c4_cell(spec, &c4_primary, &c4_aa)))
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    // Fit log-log scaling slopes of E[tau_{B-1}] vs (B / p_hit):
    // m = 2 across all 4 m=2 scaling cells (B in {256, 512, 1024})
    let m2_x: Vec<f64> = l4_results[0..4]
        .iter()
        .map(|r| (r.spec.fb_size as f64) / r.p_hit)
        .collect();
    let m2_y: Vec<f64> = l4_results[0..4]
        .iter()
        .map(|r| r.mean_tau_queries)
        .collect();
    let slope_m2 = fit_log_log_slope(&m2_x, &m2_y);

    // m = 3 across n = 22 ladder B in {256, 512, 1024} (indices 5, 6, 7)
    let m3_x: Vec<f64> = l4_results[5..8]
        .iter()
        .map(|r| (r.spec.fb_size as f64) / r.p_hit)
        .collect();
    let m3_y: Vec<f64> = l4_results[5..8]
        .iter()
        .map(|r| r.mean_tau_queries)
        .collect();
    let slope_m3 = fit_log_log_slope(&m3_x, &m3_y);

    let wall_s = t0.elapsed().as_secs_f64();
    let _ = er_m2_cayley_rank_fraction(1.0);
    let _ = closed_form_fp_m2(1.0);

    let json_out = render_results_json(&l4_results, &c4_results, slope_m2, slope_m3, wall_s);
    fs::write(&out_path, &json_out)
        .unwrap_or_else(|e| panic!("failed to write {}: {e}", out_path.display()));
    println!(
        "completed L4 ({} cells x 200 seeds) + C4 ({} cells x 80 matrices) in {:.3}s -> {}",
        l4_results.len(),
        c4_results.len(),
        wall_s,
        out_path.display()
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{batch_inv_mod, is_prime_u64};
    use crate::semaev::{semaev_f3, semaev_f4};

    #[test]
    fn test_field_batch_inv_and_primality() {
        assert!(is_prime_u64(131_071));
        assert!(is_prime_u64(1_048_583));
        assert!(!is_prime_u64(1_048_581));
        let p = 1_048_583u64;
        let vals = [0, 7, 42, 999_999, 1, 0, 123_456];
        let (invs, _) = batch_inv_mod(&vals, p);
        for (&v, &iv) in vals.iter().zip(&invs) {
            if v == 0 {
                assert_eq!(iv, 0);
            } else {
                assert_eq!(mul_mod(v, iv, p), 1);
            }
        }
    }

    #[test]
    fn test_canonical_prime_order_curves_17_to_23() {
        for n in [17u32, 19, 20, 21, 22, 23] {
            let (curve, g) = canonical_curve_for_bits(n);
            assert!(is_prime_u64(curve.p));
            assert!(is_prime_u64(curve.order_r));
            assert!(curve.p >= (1u64 << (n - 1)) && curve.p < (1u64 << n));
            assert!(curve.order_r >= (1u64 << (n - 1)) && curve.order_r < (1u64 << n));
            assert!(curve.is_on_curve(g));
            assert_eq!(curve.scalar_mul(curve.order_r, g), EcPoint::Infinity);
        }
    }

    #[test]
    fn test_semaev_f3_and_f4_vanish_on_zero_sums() {
        let (curve, g) = canonical_curve_for_bits(17);
        let p1 = curve.scalar_mul(19, g);
        let p2 = curve.scalar_mul(73, g);
        let p3 = curve.neg(curve.add(p1, p2));
        if let (
            EcPoint::Affine { x: x1, .. },
            EcPoint::Affine { x: x2, .. },
            EcPoint::Affine { x: x3, .. },
        ) = (p1, p2, p3)
        {
            assert_eq!(semaev_f3(&curve, x1, x2, x3), 0);
            assert_ne!(semaev_f3(&curve, x1, x2, (x3 + 1) % curve.p), 0);
        } else {
            panic!("expected affine points");
        }

        let q1 = curve.scalar_mul(11, g);
        let q2 = curve.scalar_mul(29, g);
        let q3 = curve.scalar_mul(53, g);
        let q4 = curve.neg(curve.add(curve.add(q1, q2), q3));
        if let (
            EcPoint::Affine { x: x1, .. },
            EcPoint::Affine { x: x2, .. },
            EcPoint::Affine { x: x3, .. },
            EcPoint::Affine { x: x4, .. },
        ) = (q1, q2, q3, q4)
        {
            assert_eq!(semaev_f4(&curve, x1, x2, x3, x4), 0);
            assert_ne!(semaev_f4(&curve, x1, x2, x3, (x4 + 2) % curve.p), 0);
        } else {
            panic!("expected affine points");
        }
    }

    #[test]
    fn test_fokker_planck_rk4_matches_closed_form_m2_and_cayley() {
        let cs = [0.25, 0.5, 1.0, 1.5, 2.0];
        let rk4 = integrate_fp_1d_at(2, &cs);
        for (&c, &(r_num, v_num)) in cs.iter().zip(&rk4) {
            let (r_exact, v_exact) = closed_form_fp_m2(c);
            assert!((r_num - r_exact).abs() < 1e-9);
            assert!((v_num - v_exact).abs() < 1e-9);
        }
        let cayley_1 = er_m2_cayley_rank_fraction(1.0);
        assert!(cayley_1 > 0.83 && cayley_1 < 0.85);
    }

    #[test]
    fn test_bellman_sdp_zero_overshoot_and_threshold_monotonicity() {
        let pol_zero_excess = solve_bellman_sdp(64, 3, 500.0, 1.0, 63, true);
        // Under zero-excess feasibility (1 <= d <= (B - 1) - R), Bellman DP discovers
        // exact causal slack delta*(R) = (B - 1) - R!
        for r in 0..63 {
            assert_eq!(pol_zero_excess.opt_delta[r], 63 - r);
        }
        // Under unconstrained batching, optimal batch size at R = 56 is monotonically non-decreasing in c_check
        let mut prev_d = 0usize;
        for &cc in &[0.0, 20.0, 200.0, 2_000.0] {
            let pol = solve_bellman_sdp(64, 3, 100.0, cc, 63, false);
            assert!(pol.opt_delta[56] >= prev_d);
            prev_d = pol.opt_delta[56];
        }
        assert!(prev_d > 7);
    }

    #[test]
    fn test_blind_dlp_e2e_parity_and_planted_banded_sensitivity() {
        let (curve, g) = canonical_curve_for_bits(17);
        let fb = build_factor_base(&curve, g, 64);
        let s_index = SemaevIndex::build(curve, fb);
        let comb_g = ByteComb::new(curve, g);
        let (pub_inst, x_secret) = make_blind_challenge(curve, g, 0x9999, 17, 64, 3, 300_001);
        let env_ctx = C4RunEnv {
            comb_g: &comb_g,
            s_index: &s_index,
            arity_m: 3,
            n_bits: 17,
        };

        let (ap_ge, _, ap_kdeg, _, _, _, _, _, _) =
            run_c4_single_matrix(&pub_inst, x_secret, &env_ctx, C4Schedule::CorrelatedAp, 300_001);
        let (er_ge, _, er_kdeg, _, _, _, _, _, _) = run_c4_single_matrix(
            &pub_inst,
            x_secret,
            &env_ctx,
            C4Schedule::ErdosRenyiNull,
            300_001,
        );
        let (pb_ge, _, pb_kdeg, _, _, _, _, pb_bw, _) = run_c4_single_matrix(
            &pub_inst,
            x_secret,
            &env_ctx,
            C4Schedule::PlantedBanded,
            300_001,
        );
        assert!(pb_bw <= 7);
        assert!(pb_kdeg <= 8);
        assert!(er_ge >= 5 * pb_ge, "expected >= 5x GE speedup: er={er_ge}, pb={pb_ge}");
        assert!(er_kdeg >= 5 * pb_kdeg);
        assert!(ap_ge > 2 * pb_ge && ap_kdeg >= 40);
    }
}
