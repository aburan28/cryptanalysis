#![forbid(unsafe_code)]

use gag_contraction_topology::internal_f4_ecdlp::{
    solve_blind_ecdlp_cyclefree_rho, solve_blind_ecdlp_engineered_mitm, solve_blind_ecdlp_gag_f4,
};
use gag_contraction_topology::msolve_f4::{calibrate_msolve_startup_ms, solve_with_msolve};
use gag_contraction_topology::poly_semaev::{
    GagTopology, build_prime_gag_system, enumerate_prime_relations_exact, lift_prime_relation,
};
use gag_contraction_topology::weil_fp3::{
    ExtCurve3, Fp3Field, build_weil_fp3_system, enumerate_fp3_m3_exact, lift_fp3_relation,
};
use gag_contraction_topology::{CanonicalRelation, PrimeCurve, SplitMix64, frozen_prime_curves};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

const MASTER_SEED: u64 = 0x6A6C_097E_AC20_2612;
const DOM_A_P1_INST: u64 = 0x1111_6A61_2026_1223;
const DOM_AP_P1_INST: u64 = 0x2222_6A61_2026_1223;
const DOM_P1_LIN: u64 = 0x3333_6A61_2026_1223;
const DOM_P1_AA_LIN: u64 = 0x4444_6A61_2026_1223;
const DOM_A_P2_FP3: u64 = 0x5555_6A62_2026_1223;
const DOM_AP_P2_FP3: u64 = 0x6666_6A62_2026_1223;
const DOM_P2_LIN: u64 = 0x7777_6A62_2026_1223;
const DOM_P2_AA_LIN: u64 = 0x8888_6A62_2026_1223;
const DOM_A_P3_DLP: u64 = 0x9999_6A63_2026_1223;
const DOM_AP_P3_DLP: u64 = 0xAAAA_6A63_2026_1223;
const DOM_IC_WALK_SALT: u64 = 0xBBBB_6A63_2026_1223;
const DOM_RHO_WALK_SALT: u64 = 0xCAFE_6A63_2026_1223;

const ALL_TOPOS: [GagTopology; 5] = [
    GagTopology::Chain,
    GagTopology::BalancedTree,
    GagTopology::Monolithic,
    GagTopology::ChainAa,
    GagTopology::MonolithicAa,
];

#[derive(Clone, Debug)]
struct ArmAgg {
    runs: usize,
    exact_enum_matches: usize,
    max_f4_deg: u64,
    sum_ideal_deg: u64,
    sum_peak_cells: u64,
    sum_total_cells: u64,
    sum_net_wall_ms: f64,
    sum_raw_wall_ms: f64,
    sum_unlifted: usize,
    sum_relations: usize,
    retries_extra: u32,
}

impl Default for ArmAgg {
    fn default() -> Self {
        Self {
            runs: 0,
            exact_enum_matches: 0,
            max_f4_deg: 0,
            sum_ideal_deg: 0,
            sum_peak_cells: 0,
            sum_total_cells: 0,
            sum_net_wall_ms: 0.0,
            sum_raw_wall_ms: 0.0,
            sum_unlifted: 0,
            sum_relations: 0,
            retries_extra: 0,
        }
    }
}

#[derive(Clone, Debug)]
struct Panel1CellRow {
    stream: &'static str,
    p: u64,
    m: usize,
    fb_size: usize,
    arms: [ArmAgg; 5],
}

#[derive(Clone, Debug)]
struct Panel2CellRow {
    stream: &'static str,
    p: u64,
    arms: [ArmAgg; 5],
    min_mono_over_chain_total: f64,
    max_mono_over_chain_total: f64,
    min_mono_over_chain_peak: f64,
    max_mono_over_chain_peak: f64,
}

#[derive(Clone, Debug, Default)]
struct DlpArmAgg {
    runs: usize,
    verified: usize,
    ops30_vals: Vec<u64>,
    wall_ns_vals: Vec<u64>,
    sum_probes: u64,
    max_peak_f4_cells: u64,
}

impl DlpArmAgg {
    fn mean_ops30(&self) -> f64 {
        self.ops30_vals.iter().sum::<u64>() as f64 / self.runs.max(1) as f64
    }

    fn median_ops30(&self) -> u64 {
        let mut v = self.ops30_vals.clone();
        v.sort_unstable();
        if v.is_empty() { 0 } else { v[v.len() / 2] }
    }

    fn mean_wall_ns(&self) -> f64 {
        self.wall_ns_vals.iter().sum::<u64>() as f64 / self.runs.max(1) as f64
    }

    fn median_wall_ns(&self) -> u64 {
        let mut v = self.wall_ns_vals.clone();
        v.sort_unstable();
        if v.is_empty() { 0 } else { v[v.len() / 2] }
    }
}

#[derive(Clone, Debug)]
struct Panel3Row {
    stream: &'static str,
    p: u64,
    r: u64,
    bits: u32,
    arms: [DlpArmAgg; 5], // chain, tree, mono, mitm, rho
}

fn build_prime_fb(curve: &PrimeCurve, fb_size: usize) -> Vec<(u64, u64)> {
    let mut pts = Vec::with_capacity(fb_size);
    let mut cur = None;
    while pts.len() < fb_size {
        cur = curve.add(cur, Some(curve.g));
        let pt = cur.expect("generator order > fb_size");
        if pts.iter().all(|&(fx, _)| fx != pt.0) {
            pts.push(pt);
        }
    }
    pts
}

fn is_lower_arity_fb_sum(curve: &PrimeCurve, fb_pts: &[(u64, u64)], target: (u64, u64), m: usize) -> bool {
    // Arity-1 check: target in +/- B
    if fb_pts.iter().any(|&(fx, _)| fx == target.0) {
        return true;
    }
    if m == 4 {
        // Arity-2 check: target == +/- P_i +/- P_j (which would create O = infinity wire in m = 4)
        for (i, &pi) in fb_pts.iter().enumerate() {
            for si in [false, true] {
                let p1 = if si { curve.neg(Some(pi)) } else { Some(pi) };
                for &pj in fb_pts.iter().skip(i) {
                    for sj in [false, true] {
                        let p2 = if sj { curve.neg(Some(pj)) } else { Some(pj) };
                        if curve.add(p1, p2) == Some(target) {
                            return true;
                        }
                    }
                }
            }
        }
    }
    false
}

fn peak_rss_kb() -> u64 {
    if let Ok(txt) = fs::read_to_string("/proc/self/status") {
        for line in txt.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:")
                && let Some(num) = rest.split_whitespace().next()
                && let Ok(v) = num.parse::<u64>()
            {
                return v;
            }
        }
    }
    0
}

fn main() {
    let mut out_path = PathBuf::from("results/measurements.json");
    let args: Vec<String> = env::args().collect();
    let mut idx = 1;
    while idx < args.len() {
        if args[idx] == "--out" && idx + 1 < args.len() {
            out_path = PathBuf::from(&args[idx + 1]);
            idx += 2;
        } else {
            panic!("unknown argument: {}", args[idx]);
        }
    }

    let t_suite = Instant::now();
    let startup_ms = calibrate_msolve_startup_ms();
    let curves = frozen_prime_curves();

    // ================= PANEL 1: Prime-field E(F_p) m = 3, 4 =================
    let mut panel1_rows: Vec<Panel1CellRow> = Vec::new();
    let mut total_msolve_runs = 0usize;
    let mut total_enum_matches = 0usize;

    for (stream_idx, (stream_name, inst_dom)) in
        [("A", DOM_A_P1_INST), ("A_prime", DOM_AP_P1_INST)].iter().enumerate()
    {
        for curve in &curves {
            for &(m, fb_sizes) in &[(3usize, &[4usize, 6, 8][..]), (4usize, &[3usize, 4, 5][..])] {
                for &fb_size in fb_sizes {
                    let fb_pts = build_prime_fb(curve, fb_size);
                    let fb_xs: Vec<u64> = fb_pts.iter().map(|&(x, _)| x).collect();
                    let salt = ((curve.p << 16) ^ ((m as u64) << 8) ^ (fb_size as u64))
                        .wrapping_add((stream_idx as u64) * 0x1000_0001);
                    let mut inst_rng = SplitMix64::from_domain(MASTER_SEED, *inst_dom, salt);
                    let mut arms: [ArmAgg; 5] = std::array::from_fn(|_| ArmAgg::default());

                    // Instance 0: planted decomposable target (satisfying Semaev's non-lower-arity / no-infinity-wire condition)
                    // Instance 1: uniform blind target [u]G (satisfying non-lower-arity / no-infinity-wire condition)
                    for inst_kind in 0..2usize {
                        let target_pt = if inst_kind == 0 {
                            loop {
                                let mut acc = None;
                                let mut distinct_picks = Vec::with_capacity(m);
                                for _ in 0..m {
                                    let pick = fb_pts[inst_rng.next_range(fb_size as u64) as usize];
                                    distinct_picks.push(pick.0);
                                    let spt = if inst_rng.next_u64() & 1 == 1 {
                                        curve.neg(Some(pick))
                                    } else {
                                        Some(pick)
                                    };
                                    acc = curve.add(acc, spt);
                                }
                                // Require non-identity target, distinct abscissas (curvilinear generic locus),
                                // and not reducible to a lower-arity (1 or m-2) sum over B (no infinity wire).
                                distinct_picks.sort_unstable();
                                distinct_picks.dedup();
                                let want_distinct = fb_size.min(m);
                                if distinct_picks.len() == want_distinct
                                    && let Some(pt) = acc
                                    && !is_lower_arity_fb_sum(curve, &fb_pts, pt, m)
                                {
                                    break pt;
                                }
                            }
                        } else {
                            let mut pt_out = curve.g;
                            for _ in 0..128 {
                                let u = 1 + inst_rng.next_range(curve.r - 1);
                                if let Some(pt) = curve.scalar_mul(u, Some(curve.g))
                                    && !is_lower_arity_fb_sum(curve, &fb_pts, pt, m)
                                {
                                    pt_out = pt;
                                    break;
                                }
                            }
                            pt_out
                        };

                        let enum_rels =
                            enumerate_prime_relations_exact(curve, &fb_pts, Some(target_pt), m);

                        for (t_idx, &topo) in ALL_TOPOS.iter().enumerate() {
                            let lin_dom = if topo.is_reversed_aa() {
                                DOM_P1_AA_LIN
                            } else {
                                DOM_P1_LIN
                            };
                            let mut lin_rng = SplitMix64::from_domain(
                                MASTER_SEED,
                                lin_dom,
                                salt ^ ((inst_kind as u64) << 32) ^ (t_idx as u64),
                            );
                            let n_wires = if topo.base_kind() == GagTopology::Monolithic {
                                0
                            } else {
                                m - 2
                            };
                            let nv_minus_1 = m + n_wires;

                            let tel = solve_with_msolve(
                                |tp, lc| build_prime_gag_system(curve, &fb_xs, target_pt.0, m, tp, lc),
                                topo,
                                curve.p,
                                nv_minus_1,
                                &mut lin_rng,
                                startup_ms,
                            );

                            let mut lifted_rels: Vec<CanonicalRelation> = Vec::new();
                            let mut unlifted = 0usize;
                            for xs in &tel.outer_solutions {
                                if let Some(rel) =
                                    lift_prime_relation(curve, &fb_pts, xs.clone(), Some(target_pt))
                                {
                                    lifted_rels.push(rel);
                                } else {
                                    unlifted += 1;
                                }
                            }
                            lifted_rels.sort();
                            lifted_rels.dedup();

                            let exact_match = lifted_rels == enum_rels;
                            assert!(
                                exact_match,
                                "Panel 1 enumeration mismatch at p={}, m={}, |B|={}, topo={}: msolve={:?} vs enum={:?}",
                                curve.p,
                                m,
                                fb_size,
                                topo.as_str(),
                                lifted_rels,
                                enum_rels
                            );

                            let agg = &mut arms[t_idx];
                            agg.runs += 1;
                            agg.exact_enum_matches += usize::from(exact_match);
                            agg.max_f4_deg = agg.max_f4_deg.max(tel.max_f4_degree);
                            agg.sum_ideal_deg += tel.ideal_degree;
                            agg.sum_peak_cells += tel.peak_f4_cells;
                            agg.sum_total_cells += tel.total_f4_cells;
                            agg.sum_net_wall_ms += tel.net_wall_ms;
                            agg.sum_raw_wall_ms += tel.raw_wall_ms;
                            agg.sum_unlifted += unlifted;
                            agg.sum_relations += lifted_rels.len();
                            agg.retries_extra += tel.runs_charged.saturating_sub(1);

                            total_msolve_runs += 1;
                            total_enum_matches += 1;
                        }
                    }

                    panel1_rows.push(Panel1CellRow {
                        stream: stream_name,
                        p: curve.p,
                        m,
                        fb_size,
                        arms,
                    });
                }
            }
        }
    }

    // ================= PANEL 2: Extension-field Weil-descended E(F_{p^3}) n = m = 3 (30 instances) =================
    let mut panel2_rows: Vec<Panel2CellRow> = Vec::new();
    for (stream_idx, (stream_name, fp3_dom)) in
        [("A", DOM_A_P2_FP3), ("A_prime", DOM_AP_P2_FP3)].iter().enumerate()
    {
        for &p in &[307u64, 1009, 4099] {
            let f3 = Fp3Field::frozen_for_prime(p);
            let salt_base = (p << 12) ^ ((stream_idx as u64) * 0x7777);
            let mut inst_rng = SplitMix64::from_domain(MASTER_SEED, *fp3_dom, salt_base);
            let mut arms: [ArmAgg; 5] = std::array::from_fn(|_| ArmAgg::default());
            let mut min_tot_ratio = f64::INFINITY;
            let mut max_tot_ratio = 0.0f64;
            let mut min_pk_ratio = f64::INFINITY;
            let mut max_pk_ratio = 0.0f64;

            for inst_i in 0..5usize {
                let (ext_curve, target_pt, _planted_xs) =
                    ExtCurve3::sample_curve_and_planted_target(f3, &mut inst_rng);
                let enum_rels = enumerate_fp3_m3_exact(&ext_curve, target_pt);
                assert!(
                    !enum_rels.is_empty(),
                    "planted F_{{p^3}} target must have >= 1 decomposition"
                );

                let mut chain_tot = 0u64;
                let mut chain_pk = 0u64;
                let mut mono_tot = 0u64;
                let mut mono_pk = 0u64;

                for (t_idx, &topo) in ALL_TOPOS.iter().enumerate() {
                    let lin_dom = if topo.is_reversed_aa() {
                        DOM_P2_AA_LIN
                    } else {
                        DOM_P2_LIN
                    };
                    let mut lin_rng = SplitMix64::from_domain(
                        MASTER_SEED,
                        lin_dom,
                        salt_base ^ ((inst_i as u64) << 24) ^ (t_idx as u64),
                    );
                    let nv_minus_1 = if topo.base_kind() == GagTopology::Monolithic {
                        3
                    } else {
                        6
                    };

                    let tel = solve_with_msolve(
                        |tp, lc| build_weil_fp3_system(&ext_curve, target_pt.0, tp, lc),
                        topo,
                        p,
                        nv_minus_1,
                        &mut lin_rng,
                        startup_ms,
                    );

                    let mut lifted_rels: Vec<CanonicalRelation> = Vec::new();
                    let mut unlifted = 0usize;
                    for xs in &tel.outer_solutions {
                        if let Some(rel) = lift_fp3_relation(&ext_curve, xs.clone(), target_pt) {
                            lifted_rels.push(rel);
                        } else {
                            unlifted += 1;
                        }
                    }
                    lifted_rels.sort();
                    lifted_rels.dedup();

                    let exact_match = lifted_rels == enum_rels;
                    assert!(
                        exact_match,
                        "Panel 2 F_{{p^3}} enumeration mismatch at p={p}, inst={inst_i}, topo={}: msolve={lifted_rels:?} vs enum={enum_rels:?}",
                        topo.as_str()
                    );

                    if topo == GagTopology::Chain {
                        chain_tot = tel.total_f4_cells;
                        chain_pk = tel.peak_f4_cells;
                    } else if topo == GagTopology::Monolithic {
                        mono_tot = tel.total_f4_cells;
                        mono_pk = tel.peak_f4_cells;
                    }

                    let agg = &mut arms[t_idx];
                    agg.runs += 1;
                    agg.exact_enum_matches += usize::from(exact_match);
                    agg.max_f4_deg = agg.max_f4_deg.max(tel.max_f4_degree);
                    agg.sum_ideal_deg += tel.ideal_degree;
                    agg.sum_peak_cells += tel.peak_f4_cells;
                    agg.sum_total_cells += tel.total_f4_cells;
                    agg.sum_net_wall_ms += tel.net_wall_ms;
                    agg.sum_raw_wall_ms += tel.raw_wall_ms;
                    agg.sum_unlifted += unlifted;
                    agg.sum_relations += lifted_rels.len();
                    agg.retries_extra += tel.runs_charged.saturating_sub(1);

                    total_msolve_runs += 1;
                    total_enum_matches += 1;
                }

                let tr = mono_tot as f64 / chain_tot.max(1) as f64;
                let pr = mono_pk as f64 / chain_pk.max(1) as f64;
                min_tot_ratio = min_tot_ratio.min(tr);
                max_tot_ratio = max_tot_ratio.max(tr);
                min_pk_ratio = min_pk_ratio.min(pr);
                max_pk_ratio = max_pk_ratio.max(pr);
            }

            panel2_rows.push(Panel2CellRow {
                stream: stream_name,
                p,
                arms,
                min_mono_over_chain_total: min_tot_ratio,
                max_mono_over_chain_total: max_tot_ratio,
                min_mono_over_chain_peak: min_pk_ratio,
                max_mono_over_chain_peak: max_pk_ratio,
            });
        }
    }

    // ================= PANEL 3: End-to-End Cold Prime-Field Blind ECDLP =================
    let mut panel3_rows: Vec<Panel3Row> = Vec::new();
    let mut total_dlp_runs = 0usize;
    let mut total_dlp_verified = 0usize;

    for (stream_idx, (stream_name, dlp_dom)) in
        [("A", DOM_A_P3_DLP), ("A_prime", DOM_AP_P3_DLP)].iter().enumerate()
    {
        for curve in &curves {
            let salt = (curve.p << 8) ^ (stream_idx as u64);
            let mut tgt_rng = SplitMix64::from_domain(MASTER_SEED, *dlp_dom, salt);
            let mut arms: [DlpArmAgg; 5] = std::array::from_fn(|_| DlpArmAgg::default());

            for t_i in 0..2usize {
                // Evaluator custody: sample hidden scalar `x_secret in [2, r - 2]`, pass ONLY curve coordinates `q_pt` to solvers!
                let x_secret = 2 + tgt_rng.next_range(curve.r - 3);
                let q_pt = curve
                    .scalar_mul(x_secret, Some(curve.g))
                    .expect("non-zero scalar on prime-order curve");

                let ic_walk_seed = MASTER_SEED
                    ^ DOM_IC_WALK_SALT
                    ^ (curve.p << 20)
                    ^ ((stream_idx as u64) << 10)
                    ^ (t_i as u64);
                let rho_seed = MASTER_SEED
                    ^ DOM_RHO_WALK_SALT
                    ^ (curve.p << 20)
                    ^ ((stream_idx as u64) << 10)
                    ^ (t_i as u64);

                let results = [
                    solve_blind_ecdlp_gag_f4(curve, q_pt, GagTopology::Chain, 8, ic_walk_seed),
                    solve_blind_ecdlp_gag_f4(
                        curve,
                        q_pt,
                        GagTopology::BalancedTree,
                        8,
                        ic_walk_seed,
                    ),
                    solve_blind_ecdlp_gag_f4(curve, q_pt, GagTopology::Monolithic, 8, ic_walk_seed),
                    solve_blind_ecdlp_engineered_mitm(curve, q_pt),
                    solve_blind_ecdlp_cyclefree_rho(curve, q_pt, rho_seed),
                ];

                for (a_idx, res) in results.into_iter().enumerate() {
                    assert!(
                        res.verified && res.recovered_scalar == x_secret,
                        "Panel 3 blind ECDLP verification failed at p={}, arm_idx={a_idx}",
                        curve.p
                    );
                    let agg = &mut arms[a_idx];
                    agg.runs += 1;
                    agg.verified += 1;
                    agg.ops30_vals.push(res.ops30);
                    agg.wall_ns_vals.push(res.wall_ns);
                    agg.sum_probes += res.probes_or_steps;
                    agg.max_peak_f4_cells = agg.max_peak_f4_cells.max(res.peak_f4_cells);

                    total_dlp_runs += 1;
                    total_dlp_verified += 1;
                }
            }

            panel3_rows.push(Panel3Row {
                stream: stream_name,
                p: curve.p,
                r: curve.r,
                bits: curve.bits,
                arms,
            });
        }
    }

    let elapsed_s = t_suite.elapsed().as_secs_f64();
    let rss_kb = peak_rss_kb();

    // Compute headline pooled metrics and falsifier evaluation
    let p1_m4_chain_peak: u64 = panel1_rows
        .iter()
        .filter(|r| r.m == 4)
        .map(|r| r.arms[0].sum_peak_cells)
        .sum();
    let p1_m4_tree_peak: u64 = panel1_rows
        .iter()
        .filter(|r| r.m == 4)
        .map(|r| r.arms[1].sum_peak_cells)
        .sum();
    let p1_m4_mono_peak: u64 = panel1_rows
        .iter()
        .filter(|r| r.m == 4)
        .map(|r| r.arms[2].sum_peak_cells)
        .sum();
    let p1_m4_chain_aa_peak: u64 = panel1_rows
        .iter()
        .filter(|r| r.m == 4)
        .map(|r| r.arms[3].sum_peak_cells)
        .sum();

    let p1_m3_chain_peak: u64 = panel1_rows
        .iter()
        .filter(|r| r.m == 3)
        .map(|r| r.arms[0].sum_peak_cells)
        .sum();
    let p1_m3_tree_peak: u64 = panel1_rows
        .iter()
        .filter(|r| r.m == 3)
        .map(|r| r.arms[1].sum_peak_cells)
        .sum();
    let p1_m3_mono_peak: u64 = panel1_rows
        .iter()
        .filter(|r| r.m == 3)
        .map(|r| r.arms[2].sum_peak_cells)
        .sum();
    let p1_m3_chain_aa_peak: u64 = panel1_rows
        .iter()
        .filter(|r| r.m == 3)
        .map(|r| r.arms[3].sum_peak_cells)
        .sum();

    let p2_chain_total: u64 = panel2_rows.iter().map(|r| r.arms[0].sum_total_cells).sum();
    let p2_tree_total: u64 = panel2_rows.iter().map(|r| r.arms[1].sum_total_cells).sum();
    let p2_mono_total: u64 = panel2_rows.iter().map(|r| r.arms[2].sum_total_cells).sum();
    let p2_chain_aa_total: u64 = panel2_rows.iter().map(|r| r.arms[3].sum_total_cells).sum();
    let p2_mono_aa_total: u64 = panel2_rows.iter().map(|r| r.arms[4].sum_total_cells).sum();

    let p2_chain_peak: u64 = panel2_rows.iter().map(|r| r.arms[0].sum_peak_cells).sum();
    let p2_tree_peak: u64 = panel2_rows.iter().map(|r| r.arms[1].sum_peak_cells).sum();
    let p2_mono_peak: u64 = panel2_rows.iter().map(|r| r.arms[2].sum_peak_cells).sum();
    let p2_chain_aa_peak: u64 = panel2_rows.iter().map(|r| r.arms[3].sum_peak_cells).sum();

    let p2_chain_net_ms: f64 = panel2_rows.iter().map(|r| r.arms[0].sum_net_wall_ms).sum();
    let p2_tree_net_ms: f64 = panel2_rows.iter().map(|r| r.arms[1].sum_net_wall_ms).sum();
    let p2_mono_net_ms: f64 = panel2_rows.iter().map(|r| r.arms[2].sum_net_wall_ms).sum();

    let p16381_rows: Vec<&Panel3Row> = panel3_rows.iter().filter(|r| r.p == 16381).collect();
    let p16381_mean = |arm_i: usize| -> f64 {
        let tot: u64 = p16381_rows.iter().map(|r| r.arms[arm_i].ops30_vals.iter().sum::<u64>()).sum();
        let cnt: usize = p16381_rows.iter().map(|r| r.arms[arm_i].runs).sum();
        tot as f64 / cnt.max(1) as f64
    };
    let p16381_mean_wall = |arm_i: usize| -> f64 {
        let tot: u64 = p16381_rows.iter().map(|r| r.arms[arm_i].wall_ns_vals.iter().sum::<u64>()).sum();
        let cnt: usize = p16381_rows.iter().map(|r| r.arms[arm_i].runs).sum();
        tot as f64 / cnt.max(1) as f64
    };

    let p16381_chain_ops = p16381_mean(0);
    let p16381_tree_ops = p16381_mean(1);
    let p16381_mono_ops = p16381_mean(2);
    let p16381_mitm_ops = p16381_mean(3);
    let p16381_rho_ops = p16381_mean(4);
    let best_gag_ops = p16381_chain_ops.min(p16381_tree_ops).min(p16381_mono_ops);
    let best_gag_wall = p16381_mean_wall(0).min(p16381_mean_wall(1)).min(p16381_mean_wall(2));
    let mitm_wall = p16381_mean_wall(3);
    let rho_wall = p16381_mean_wall(4);

    let falsifier_triggered = best_gag_ops < p16381_mitm_ops
        && best_gag_ops < p16381_rho_ops
        && best_gag_wall < mitm_wall
        && best_gag_wall < rho_wall;

    // Serialize clean JSON
    let json = render_measurements_json(
        elapsed_s,
        rss_kb,
        startup_ms,
        total_msolve_runs,
        total_enum_matches,
        total_dlp_runs,
        total_dlp_verified,
        falsifier_triggered,
        (
            p1_m3_chain_peak,
            p1_m3_tree_peak,
            p1_m3_mono_peak,
            p1_m3_chain_aa_peak,
            p1_m4_chain_peak,
            p1_m4_tree_peak,
            p1_m4_mono_peak,
            p1_m4_chain_aa_peak,
        ),
        (
            p2_chain_total,
            p2_tree_total,
            p2_mono_total,
            p2_chain_aa_total,
            p2_mono_aa_total,
            p2_chain_peak,
            p2_tree_peak,
            p2_mono_peak,
            p2_chain_aa_peak,
            p2_chain_net_ms,
            p2_tree_net_ms,
            p2_mono_net_ms,
        ),
        (
            p16381_chain_ops,
            p16381_tree_ops,
            p16381_mono_ops,
            p16381_mitm_ops,
            p16381_rho_ops,
            best_gag_wall,
            mitm_wall,
            rho_wall,
        ),
        &panel1_rows,
        &panel2_rows,
        &panel3_rows,
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write measurements.json");
    println!(
        "GAG-CONTRACTION-TOPOLOGY-20261223 complete in {elapsed_s:.3} s (peak RSS {rss_kb} KiB): msolve {total_enum_matches}/{total_msolve_runs} exact, blind DLP {total_dlp_verified}/{total_dlp_runs} verified, falsifier_triggered={falsifier_triggered}"
    );
}

#[allow(clippy::too_many_arguments)]
fn render_measurements_json(
    elapsed_s: f64,
    rss_kb: u64,
    startup_ms: f64,
    total_msolve_runs: usize,
    total_enum_matches: usize,
    total_dlp_runs: usize,
    total_dlp_verified: usize,
    falsifier_triggered: bool,
    p1_totals: (u64, u64, u64, u64, u64, u64, u64, u64),
    p2_totals: (u64, u64, u64, u64, u64, u64, u64, u64, u64, f64, f64, f64),
    p3_16381: (f64, f64, f64, f64, f64, f64, f64, f64),
    panel1: &[Panel1CellRow],
    panel2: &[Panel2CellRow],
    panel3: &[Panel3Row],
) -> String {
    let (
        p1_m3_chain_pk,
        p1_m3_tree_pk,
        p1_m3_mono_pk,
        p1_m3_aa_pk,
        p1_m4_chain_pk,
        p1_m4_tree_pk,
        p1_m4_mono_pk,
        p1_m4_aa_pk,
    ) = p1_totals;
    let (
        p2_chain_tot,
        p2_tree_tot,
        p2_mono_tot,
        p2_chain_aa_tot,
        p2_mono_aa_tot,
        p2_chain_pk,
        p2_tree_pk,
        p2_mono_pk,
        p2_chain_aa_pk,
        p2_chain_ms,
        p2_tree_ms,
        p2_mono_ms,
    ) = p2_totals;
    let (
        p16_chain_ops,
        p16_tree_ops,
        p16_mono_ops,
        p16_mitm_ops,
        p16_rho_ops,
        p16_best_gag_wall,
        p16_mitm_wall,
        p16_rho_wall,
    ) = p3_16381;

    let best_gag_ops = p16_chain_ops.min(p16_tree_ops).min(p16_mono_ops);
    let mut s = String::with_capacity(49152);
    s.push_str("{\n");
    s.push_str("  \"experiment_id\": \"GAG-CONTRACTION-TOPOLOGY-20261223\",\n");
    s.push_str("  \"atlas_lead\": \"LEAD-ICE-gag-contraction-planner\",\n");
    s.push_str(&format!(
        "  \"verdict\": \"{}\",\n",
        if falsifier_triggered {
            "FALSIFIER-SUBRHO-PRIME-GAG-TOPOLOGY"
        } else {
            "TWO-REGIME-CROSSOVER-CONFIRMED-SUBRHO-FALSIFIED"
        }
    ));
    s.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    s.push_str(&format!("  \"elapsed_s\": {elapsed_s:.4},\n"));
    s.push_str(&format!("  \"peak_rss_kb\": {rss_kb},\n"));
    s.push_str(&format!("  \"msolve_startup_median_ms\": {startup_ms:.3},\n"));
    s.push_str(&format!("  \"total_msolve_runs\": {total_msolve_runs},\n"));
    s.push_str(&format!("  \"total_enumeration_matches\": {total_enum_matches},\n"));
    s.push_str(&format!("  \"total_blind_dlp_runs\": {total_dlp_runs},\n"));
    s.push_str(&format!("  \"total_blind_dlp_verified\": {total_dlp_verified},\n"));

    s.push_str("  \"headline_summary\": {\n");
    s.push_str(&format!(
        "    \"fp_m3_mono_over_chain_peak_cells\": {:.6},\n",
        p1_m3_mono_pk as f64 / p1_m3_chain_pk.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp_m3_tree_over_chain_peak_cells\": {:.6},\n",
        p1_m3_tree_pk as f64 / p1_m3_chain_pk.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp_m3_chain_aa_over_chain_peak_cells\": {:.6},\n",
        p1_m3_aa_pk as f64 / p1_m3_chain_pk.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp_m4_chain_over_mono_peak_cells\": {:.6},\n",
        p1_m4_chain_pk as f64 / p1_m4_mono_pk.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp_m4_mono_over_chain_peak_cells\": {:.3},\n",
        p1_m4_mono_pk as f64 / p1_m4_chain_pk.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp_m4_tree_over_chain_peak_cells\": {:.6},\n",
        p1_m4_tree_pk as f64 / p1_m4_chain_pk.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp_m4_chain_aa_over_chain_peak_cells\": {:.6},\n",
        p1_m4_aa_pk as f64 / p1_m4_chain_pk.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp3_n3m3_mono_over_chain_total_cells\": {:.6},\n",
        p2_mono_tot as f64 / p2_chain_tot.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp3_n3m3_tree_over_chain_total_cells\": {:.6},\n",
        p2_tree_tot as f64 / p2_chain_tot.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp3_n3m3_chain_aa_over_chain_total_cells\": {:.6},\n",
        p2_chain_aa_tot as f64 / p2_chain_tot.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp3_n3m3_mono_aa_over_mono_total_cells\": {:.6},\n",
        p2_mono_aa_tot as f64 / p2_mono_tot.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp3_n3m3_mono_over_chain_peak_cells\": {:.6},\n",
        p2_mono_pk as f64 / p2_chain_pk.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp3_n3m3_tree_over_chain_peak_cells\": {:.6},\n",
        p2_tree_pk as f64 / p2_chain_pk.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp3_n3m3_chain_aa_over_chain_peak_cells\": {:.6},\n",
        p2_chain_aa_pk as f64 / p2_chain_pk.max(1) as f64
    ));
    s.push_str(&format!(
        "    \"fp3_n3m3_mono_over_chain_net_wall\": {:.6},\n",
        p2_mono_ms / p2_chain_ms.max(0.001)
    ));
    s.push_str(&format!("    \"fp3_n3m3_chain_sum_net_wall_ms\": {p2_chain_ms:.2},\n"));
    s.push_str(&format!("    \"fp3_n3m3_tree_sum_net_wall_ms\": {p2_tree_ms:.2},\n"));
    s.push_str(&format!("    \"fp3_n3m3_mono_sum_net_wall_ms\": {p2_mono_ms:.2},\n"));
    s.push_str(&format!("    \"p16381_chain_mean_ops30\": {p16_chain_ops:.2},\n"));
    s.push_str(&format!("    \"p16381_tree_mean_ops30\": {p16_tree_ops:.2},\n"));
    s.push_str(&format!("    \"p16381_mono_mean_ops30\": {p16_mono_ops:.2},\n"));
    s.push_str(&format!("    \"p16381_engineered_mitm_mean_ops30\": {p16_mitm_ops:.2},\n"));
    s.push_str(&format!("    \"p16381_cyclefree_rho_mean_ops30\": {p16_rho_ops:.2},\n"));
    s.push_str(&format!(
        "    \"p16381_best_gag_over_mitm_ops30\": {:.4},\n",
        best_gag_ops / p16_mitm_ops.max(1.0)
    ));
    s.push_str(&format!(
        "    \"p16381_best_gag_over_rho_ops30\": {:.4},\n",
        best_gag_ops / p16_rho_ops.max(1.0)
    ));
    s.push_str(&format!(
        "    \"p16381_best_gag_over_mitm_wall\": {:.4},\n",
        p16_best_gag_wall / p16_mitm_wall.max(1.0)
    ));
    s.push_str(&format!(
        "    \"p16381_best_gag_over_rho_wall\": {:.4}\n",
        p16_best_gag_wall / p16_rho_wall.max(1.0)
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel1_prime_field\": [\n");
    for (idx, row) in panel1.iter().enumerate() {
        let comma = if idx + 1 == panel1.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"stream\": \"{}\", \"p\": {}, \"m\": {}, \"fb_size\": {}, \"arms\": {{",
            row.stream, row.p, row.m, row.fb_size
        ));
        for (ti, topo) in ALL_TOPOS.iter().enumerate() {
            let a = &row.arms[ti];
            let sep = if ti + 1 == ALL_TOPOS.len() { "" } else { ", " };
            s.push_str(&format!(
                "\"{}\": {{\"runs\": {}, \"exact_enum\": {}, \"max_f4_deg\": {}, \"mean_ideal_deg\": {:.1}, \"mean_peak_cells\": {:.1}, \"mean_total_cells\": {:.1}, \"mean_net_ms\": {:.2}, \"unlifted\": {}, \"rels\": {}}}{sep}",
                topo.as_str(),
                a.runs,
                a.exact_enum_matches,
                a.max_f4_deg,
                a.sum_ideal_deg as f64 / a.runs.max(1) as f64,
                a.sum_peak_cells as f64 / a.runs.max(1) as f64,
                a.sum_total_cells as f64 / a.runs.max(1) as f64,
                a.sum_net_wall_ms / a.runs.max(1) as f64,
                a.sum_unlifted,
                a.sum_relations,
            ));
        }
        s.push_str(&format!("}}}}{comma}\n"));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel2_ext_field_fp3\": [\n");
    for (idx, row) in panel2.iter().enumerate() {
        let comma = if idx + 1 == panel2.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"stream\": \"{}\", \"p\": {}, \"min_mono_over_chain_total\": {:.5}, \"max_mono_over_chain_total\": {:.5}, \"min_mono_over_chain_peak\": {:.5}, \"max_mono_over_chain_peak\": {:.5}, \"arms\": {{",
            row.stream,
            row.p,
            row.min_mono_over_chain_total,
            row.max_mono_over_chain_total,
            row.min_mono_over_chain_peak,
            row.max_mono_over_chain_peak,
        ));
        for (ti, topo) in ALL_TOPOS.iter().enumerate() {
            let a = &row.arms[ti];
            let sep = if ti + 1 == ALL_TOPOS.len() { "" } else { ", " };
            s.push_str(&format!(
                "\"{}\": {{\"runs\": {}, \"exact_enum\": {}, \"max_f4_deg\": {}, \"mean_ideal_deg\": {:.1}, \"mean_peak_cells\": {:.1}, \"mean_total_cells\": {:.1}, \"mean_net_ms\": {:.2}, \"unlifted\": {}, \"rels\": {}, \"extra_retries\": {}}}{sep}",
                topo.as_str(),
                a.runs,
                a.exact_enum_matches,
                a.max_f4_deg,
                a.sum_ideal_deg as f64 / a.runs.max(1) as f64,
                a.sum_peak_cells as f64 / a.runs.max(1) as f64,
                a.sum_total_cells as f64 / a.runs.max(1) as f64,
                a.sum_net_wall_ms / a.runs.max(1) as f64,
                a.sum_unlifted,
                a.sum_relations,
                a.retries_extra,
            ));
        }
        s.push_str(&format!("}}}}{comma}\n"));
    }
    s.push_str("  ],\n");

    let dlp_names = [
        "gag_f4_ic_chain",
        "gag_f4_ic_balanced_tree",
        "gag_f4_ic_monolithic",
        "engineered_mitm",
        "cyclefree_pollard_rho",
    ];
    s.push_str("  \"panel3_cold_blind_ecdlp\": [\n");
    for (idx, row) in panel3.iter().enumerate() {
        let comma = if idx + 1 == panel3.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"stream\": \"{}\", \"p\": {}, \"r\": {}, \"bits\": {}, \"arms\": {{",
            row.stream, row.p, row.r, row.bits
        ));
        for (ai, name) in dlp_names.iter().enumerate() {
            let a = &row.arms[ai];
            let sep = if ai + 1 == dlp_names.len() { "" } else { ", " };
            s.push_str(&format!(
                "\"{}\": {{\"runs\": {}, \"verified\": {}, \"mean_ops30\": {:.1}, \"median_ops30\": {}, \"mean_wall_ns\": {:.1}, \"median_wall_ns\": {}, \"mean_probes_or_steps\": {:.2}, \"max_peak_f4_cells\": {}}}{sep}",
                name,
                a.runs,
                a.verified,
                a.mean_ops30(),
                a.median_ops30(),
                a.mean_wall_ns(),
                a.median_wall_ns(),
                a.sum_probes as f64 / a.runs.max(1) as f64,
                a.max_peak_f4_cells,
            ));
        }
        s.push_str(&format!("}}}}{comma}\n"));
    }
    s.push_str("  ]\n}\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use gag_contraction_topology::poly_semaev::{TermSpec, s3_poly_fp, s4_poly_fp, s5_poly_fp};
    use gag_contraction_topology::weil_fp3::enumerate_fp3_m3_bruteforce_pairs;

    #[test]
    fn test_frozen_prime_curves_order_and_j() {
        for c in frozen_prime_curves() {
            assert!(c.on_curve(Some(c.g)));
            assert_eq!(c.scalar_mul(c.r, Some(c.g)), None);
            assert_ne!(c.scalar_mul(c.r - 1, Some(c.g)), None);
            assert_ne!(c.r, c.p);
            assert_ne!(c.j, 0);
            assert_ne!(c.j, 1728 % c.p);
        }
    }

    #[test]
    fn test_s3_s4_s5_vanish_on_curve_sums_and_symmetry() {
        let c = frozen_prime_curves()[0]; // p = 307
        let fb = build_prime_fb(&c, 6);
        let p0 = fb[0];
        let p1 = fb[1];
        let p2 = fb[2];
        let p3 = fb[3];

        // 3-point sum R3 = p0 + p1 + p2 (G + 2G + 3G = 6G != O)
        let r3 = c.add(c.add(Some(p0), Some(p1)), Some(p2)).unwrap();
        let s4 = s4_poly_fp(
            c.p,
            c.a,
            c.b,
            TermSpec::Var(0),
            TermSpec::Var(1),
            TermSpec::Var(2),
            TermSpec::Const(r3.0),
        );
        for perm in [
            [p0.0, p1.0, p2.0],
            [p1.0, p2.0, p0.0],
            [p2.0, p0.0, p1.0],
            [p2.0, p1.0, p0.0],
        ] {
            let vals = [perm[0], perm[1], perm[2], 0, 0, 0, 0, 0];
            assert_eq!(s4.eval(&vals, c.p), 0);
        }

        // 4-point sum R4 = p0 - p1 + p2 + p3
        let r4 = c
            .add(
                c.add(Some(p0), c.neg(Some(p1))),
                c.add(Some(p2), Some(p3)),
            )
            .unwrap();
        let s5 = s5_poly_fp(c.p, c.a, c.b, r4.0, [0, 1, 2, 3]);
        for perm in [
            [p0.0, p1.0, p2.0, p3.0],
            [p3.0, p2.0, p1.0, p0.0],
            [p1.0, p3.0, p0.0, p2.0],
            [p2.0, p0.0, p3.0, p1.0],
        ] {
            let vals = [perm[0], perm[1], perm[2], perm[3], 0, 0, 0, 0];
            assert_eq!(s5.eval(&vals, c.p), 0);
        }

        // Also check non-solution doesn't trivially vanish
        let s3 = s3_poly_fp(
            c.p,
            c.a,
            c.b,
            TermSpec::Const(p0.0),
            TermSpec::Const(p1.0),
            TermSpec::Const(p3.0),
        );
        assert_ne!(s3.eval(&[0; 8], c.p), 0);
    }

    #[test]
    fn test_msolve_prime_m3_and_m4_exact_enumeration_agreement() {
        let c = frozen_prime_curves()[0]; // p = 307
        let startup = calibrate_msolve_startup_ms();

        // Test m = 3: R = G + 2G + 4G = 7G (not in +/- {G, 2G, 3G, 4G})
        let fb3 = build_prime_fb(&c, 4);
        let fb3_xs: Vec<u64> = fb3.iter().map(|&(x, _)| x).collect();
        let target3 = c.add(c.add(Some(fb3[0]), Some(fb3[1])), Some(fb3[3])).unwrap();
        assert!(!is_lower_arity_fb_sum(&c, &fb3, target3, 3));
        let enum3 = enumerate_prime_relations_exact(&c, &fb3, Some(target3), 3);
        assert!(!enum3.is_empty());
        for topo in ALL_TOPOS {
            let mut rng = SplitMix64::new(0x1234_5678 ^ (topo as u64));
            let nv_m1 = if topo.base_kind() == GagTopology::Monolithic { 3 } else { 4 };
            let tel = solve_with_msolve(
                |tp, lc| build_prime_gag_system(&c, &fb3_xs, target3.0, 3, tp, lc),
                topo,
                c.p,
                nv_m1,
                &mut rng,
                startup,
            );
            let mut rels: Vec<_> = tel
                .outer_solutions
                .into_iter()
                .filter_map(|xs| lift_prime_relation(&c, &fb3, xs, Some(target3)))
                .collect();
            rels.sort();
            rels.dedup();
            assert_eq!(rels, enum3);
        }

        // Test m = 4: R = G + 2G + 3G + 3G = 9G (not a 1-sum or 2-sum over {G, 2G, 3G} since max 2-sum is 6G!)
        let fb4 = build_prime_fb(&c, 3);
        let fb4_xs: Vec<u64> = fb4.iter().map(|&(x, _)| x).collect();
        let target4 = c
            .add(
                c.add(Some(fb4[0]), Some(fb4[1])),
                c.add(Some(fb4[2]), Some(fb4[2])),
            )
            .unwrap();
        assert!(!is_lower_arity_fb_sum(&c, &fb4, target4, 4));
        let enum4 = enumerate_prime_relations_exact(&c, &fb4, Some(target4), 4);
        assert!(!enum4.is_empty());
        for topo in ALL_TOPOS {
            let mut rng = SplitMix64::new(0x8765_4321 ^ (topo as u64));
            let nv_m1 = if topo.base_kind() == GagTopology::Monolithic { 4 } else { 6 };
            let tel = solve_with_msolve(
                |tp, lc| build_prime_gag_system(&c, &fb4_xs, target4.0, 4, tp, lc),
                topo,
                c.p,
                nv_m1,
                &mut rng,
                startup,
            );
            let mut rels: Vec<_> = tel
                .outer_solutions
                .into_iter()
                .filter_map(|xs| lift_prime_relation(&c, &fb4, xs, Some(target4)))
                .collect();
            rels.sort();
            rels.dedup();
            assert_eq!(rels, enum4);
        }
    }

    #[test]
    fn test_fp3_fast_enumerator_matches_bruteforce_and_msolve() {
        let f3 = Fp3Field::frozen_for_prime(307);
        let mut rng = SplitMix64::new(0xF303_3070_2026);
        let startup = calibrate_msolve_startup_ms();

        for trial in 0..4 {
            let (ec, target, _) = ExtCurve3::sample_curve_and_planted_target(f3, &mut rng);
            let fast = enumerate_fp3_m3_exact(&ec, target);
            let brute = enumerate_fp3_m3_bruteforce_pairs(&ec, target);
            assert_eq!(fast, brute, "fast vs brute mismatch on trial {trial}");

            if trial == 0 {
                for topo in ALL_TOPOS {
                    let mut lrng = SplitMix64::new(0xABCD_0000 ^ (topo as u64));
                    let nv_m1 = if topo.base_kind() == GagTopology::Monolithic { 3 } else { 6 };
                    let tel = solve_with_msolve(
                        |tp, lc| build_weil_fp3_system(&ec, target.0, tp, lc),
                        topo,
                        307,
                        nv_m1,
                        &mut lrng,
                        startup,
                    );
                    let mut rels: Vec<_> = tel
                        .outer_solutions
                        .into_iter()
                        .filter_map(|xs| lift_fp3_relation(&ec, xs, target))
                        .collect();
                    rels.sort();
                    rels.dedup();
                    assert_eq!(rels, fast);
                }
            }
        }
    }

    #[test]
    fn test_inprocess_f4_blind_ecdlp_and_baselines() {
        let c = frozen_prime_curves()[1]; // p = 1009, r = 1013
        let secret = 617u64;
        let q = c.scalar_mul(secret, Some(c.g)).unwrap();

        for topo in [
            GagTopology::Chain,
            GagTopology::BalancedTree,
            GagTopology::Monolithic,
        ] {
            let r_ic = solve_blind_ecdlp_gag_f4(&c, q, topo, 8, 0x7777_8888);
            assert!(r_ic.verified);
            assert_eq!(r_ic.recovered_scalar, secret);
        }
        let r_mitm = solve_blind_ecdlp_engineered_mitm(&c, q);
        assert!(r_mitm.verified && r_mitm.recovered_scalar == secret);

        let r_rho = solve_blind_ecdlp_cyclefree_rho(&c, q, 0x5555_4444);
        assert!(r_rho.verified && r_rho.recovered_scalar == secret);
    }
}
