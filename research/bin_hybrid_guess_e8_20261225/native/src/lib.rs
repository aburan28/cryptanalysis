#![forbid(unsafe_code)]
//! Binary hybrid guess-and-determine `k*(l)` scaling audit & stretch cell `E8 = (3, 22, 8)`
//! (`LEAD-ICE-hybrid-guess-determine-l7`, study `BIN-HYBRID-GUESS-E8-20261225`).

pub mod f4_bool;
pub mod gf2m;
pub mod json_io;
pub mod model;
pub mod msolve;

use crate::f4_bool::{f4_refutes_at_degree, F4Result};
use crate::gf2m::{
    build_chained_m3_system, build_semi_regular_null, enumerate_m3_solutions, rule_r1_plus,
    sample_draws, BoolPoly, DrawInstance, Gf2m, SplitMix64,
};
use crate::json_io::{escape_json_str, parse_json, JsonVal};
use crate::model::{
    boolean_semi_regular_dreg, breakeven_k_vs_deg5, compute_ecc2k130_table, log2_monomials,
    macaulay_cols, ModelRow, N_FIELD_ECC2K130, RHO_LOG2_ECC2K130,
};
use crate::msolve::run_msolve_boolean;
use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::sync::{Condvar, Mutex};
use std::time::Instant;

/// Read Linux `/proc/self/status` `VmHWM` (peak RSS) in MiB.
pub fn read_vmhwm_mib() -> f64 {
    let Ok(text) = fs::read_to_string("/proc/self/status") else {
        return 0.0;
    };
    for line in text.lines() {
        if line.starts_with("VmHWM:") {
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() >= 2 {
                if let Ok(kb) = parts[1].parse::<f64>() {
                    return kb / 1024.0;
                }
            }
        }
    }
    0.0
}

#[derive(Clone, Debug)]
struct CellConfig {
    id: String,
    n: u32,
    ell: usize,
    unsat_draws: usize,
    sat_controls: usize,
    msolve_check_unsat: usize,
    seed: u64,
}

#[derive(Clone, Debug)]
struct FixedDrawSpec {
    source: String,
    draw: u64,
    n: u32,
    ell: usize,
    basis: Vec<u64>,
    x_r: u64,
    expected_solutions: usize,
}

fn parse_fixed_draw(v: &JsonVal) -> FixedDrawSpec {
    let basis = v
        .get("v_basis")
        .and_then(JsonVal::as_arr)
        .expect("v_basis")
        .iter()
        .map(|x| x.as_u64().expect("basis u64"))
        .collect();
    FixedDrawSpec {
        source: v
            .get("source")
            .and_then(JsonVal::as_str)
            .unwrap_or("frozen")
            .to_string(),
        draw: v.get("draw").and_then(JsonVal::as_u64).unwrap_or(0),
        n: v.get("n").and_then(JsonVal::as_u64).expect("n") as u32,
        ell: v.get("ell").and_then(JsonVal::as_u64).expect("ell") as usize,
        basis,
        x_r: v.get("x_r").and_then(JsonVal::as_u64).expect("x_r"),
        expected_solutions: v
            .get("expected_solutions")
            .and_then(JsonVal::as_u64)
            .unwrap_or(0) as usize,
    }
}

#[derive(Clone, Debug)]
pub struct DrawEscalation {
    pub draw_id: String,
    pub source: String,
    pub n: u32,
    pub ell: usize,
    pub n_vars: usize,
    pub k0_refuted: bool,
    pub k0_word_ops: u64,
    /// `Some(k)` if all `2^k` branches refuted at degree <= 4 for some `k <= k_max`,
    /// `None` if level `k_max` failed (certifying `k* >= k_max + 1`).
    pub exact_kstar: Option<usize>,
    /// Certified lower bound (`exact_kstar` if resolved, else `k_max + 1`).
    pub kstar_lower_bound: usize,
    /// Optional diagnostic `k = 4` branch-0 refutation check (`R1+` `[l-1, 2l-1, 3l-1, l-2] = 0`).
    pub k4_b0_refuted: Option<bool>,
    pub k4_b0_word_ops: Option<u64>,
    pub branches_tested: usize,
    pub kstar_branch_word_ops: u64,
    pub total_word_ops: u64,
    pub peak_cols: usize,
    pub peak_rows: usize,
    pub wall_s: f64,
    pub any_capped: bool,
    /// Ratio `hybrid_word_ops / (k0_word_ops * (C(N,<=5)/C(N,<=4))^3.0)` (when `k0_word_ops` measured).
    pub cost_ratio_vs_d5_e3: Option<f64>,
}

/// Symmetry-inequivalent branch indices for level `k` under `R1` (`[l-1, 2l-1, 3l-1]`).
/// Because `S_3(x_1, x_2, u) = S_3(x_2, x_1, u)` and `S_3(u, x_3, x_r)` is independent of
/// `(x_1, x_2)`, swapping `x_1 <-> x_2` is an exact automorphism mapping branch `(b0, b1, ...)`
/// to `(b1, b0, ...)`. Hence for `k >= 2`, branch `(1, 0, b2)` (`b & 3 == 1`) is isomorphic
/// to `(0, 1, b2)` (`b & 3 == 2`) with multiplicity 2.
fn canonical_branches(k: usize, use_x12_symmetry: bool) -> Vec<(usize, u64)> {
    let n = 1usize << k;
    let mut out = Vec::with_capacity(n);
    for b in 0..n {
        if use_x12_symmetry && k >= 2 {
            let b0 = b & 1;
            let b1 = (b >> 1) & 1;
            if b0 == 1 && b1 == 0 {
                continue; // isomorphic to (b0=0, b1=1)
            }
            let mult = if b0 == 0 && b1 == 1 { 2 } else { 1 };
            out.push((b, mult));
        } else {
            out.push((b, 1));
        }
    }
    out
}

/// Escalation mode exploiting exact nested refutation monotonicity
/// (`BinHybridGuessE8.nonrefute_at_k2_implies_all_lower_fail`, Lean Theorem 21):
/// if branch 0 at level `k_probe` fails to refute at degree 4, every level `k <= k_probe`
/// is mathematically certified to fail without redundant re-saturation.
#[derive(Clone, Copy, Debug)]
pub enum EscalationMode {
    /// Start at `k = 0` and escalate `0, 1, ..., k_max` (optimal when `k* = 0` is typical, `l <= 6`).
    BottomUp,
    /// Probe `k = 1 b0` first (`l = 7` where `k* in {1, 2}`): if `k = 1 b0` fails, Lean Theorem 21
    /// certifies `k = 0` failed and we jump straight to `k = 2`; if `k = 1` passes, verify `k = 0`.
    ProbeK1 { measure_k0_explicit: bool },
    /// Probe `k = k_max b0` first (`E8` / `semi_regular_null`): if `k_max b0` fails, Lean Theorem 21
    /// certifies `k = 0..=k_max` all fail (`k* >= k_max + 1`) in a single branch!
    ProbeKMax { measure_k0_explicit: bool },
}

/// Run exact degree-4 escalation `k = 0..=k_max` under variable list `rule_vars`.
#[allow(clippy::too_many_arguments)]
pub fn run_escalation(
    system: &[BoolPoly],
    draw_id: &str,
    source: &str,
    n: u32,
    ell: usize,
    rule_vars: &[usize],
    k_max: usize,
    use_x12_symmetry: bool,
    mode: EscalationMode,
    run_k4_b0_probe: bool,
    n_threads: usize,
) -> DrawEscalation {
    let t0 = Instant::now();
    let n_vars = 3 * ell + n as usize;
    struct EscAcc {
        branches_tested: usize,
        total_word_ops: u64,
        peak_cols: usize,
        peak_rows: usize,
        any_capped: bool,
    }
    impl EscAcc {
        fn record(&mut self, res: &F4Result) {
            self.branches_tested += 1;
            self.total_word_ops += res.word_ops;
            self.peak_cols = self.peak_cols.max(res.peak_cols);
            self.peak_rows = self.peak_rows.max(res.peak_rows);
            self.any_capped |= res.capped;
        }
    }
    let mut acc = EscAcc {
        branches_tested: 0,
        total_word_ops: 0,
        peak_cols: 0,
        peak_rows: 0,
        any_capped: false,
    };

    let run_one = |k: usize, b: usize, acc: &mut EscAcc| -> F4Result {
        let fixes: Vec<(usize, bool)> = (0..k)
            .map(|j| (rule_vars[j], ((b >> j) & 1) == 1))
            .collect();
        let res = f4_refutes_at_degree(system, &fixes, 4, n_threads);
        acc.record(&res);
        res
    };

    let mut k0_refuted = false;
    let mut k0_word_ops = 0u64;
    let mut exact_kstar: Option<usize> = None;
    let mut kstar_branch_word_ops = 0u64;

    let check_level =
        |k: usize, pre_b0: Option<F4Result>, acc: &mut EscAcc| -> (bool, u64) {
            let branches = canonical_branches(k, use_x12_symmetry);
            let mut level_ops = 0u64;
            for (b, mult) in branches {
                let res = if b == 0 {
                    if let Some(r) = pre_b0.clone() {
                        r
                    } else {
                        run_one(k, 0, acc)
                    }
                } else {
                    run_one(k, b, acc)
                };
                level_ops += res.word_ops * mult;
                if !res.refuted {
                    return (false, level_ops);
                }
            }
            (true, level_ops)
        };

    match mode {
        EscalationMode::BottomUp => {
            let r0 = run_one(0, 0, &mut acc);
            k0_refuted = r0.refuted;
            k0_word_ops = r0.word_ops;
            if k0_refuted {
                exact_kstar = Some(0);
                kstar_branch_word_ops = k0_word_ops;
            } else {
                for k in 1..=k_max {
                    let (ok, ops) = check_level(k, None, &mut acc);
                    if ok {
                        exact_kstar = Some(k);
                        kstar_branch_word_ops = ops;
                        break;
                    }
                }
            }
        }
        EscalationMode::ProbeK1 {
            measure_k0_explicit,
        } => {
            if measure_k0_explicit {
                let r0 = run_one(0, 0, &mut acc);
                k0_refuted = r0.refuted;
                k0_word_ops = r0.word_ops;
            }
            if k0_refuted {
                exact_kstar = Some(0);
                kstar_branch_word_ops = k0_word_ops;
            } else {
                let r1_0 = run_one(1, 0, &mut acc);
                if r1_0.refuted {
                    let (ok1, ops1) = check_level(1, Some(r1_0), &mut acc);
                    if ok1 {
                        if !measure_k0_explicit {
                            let r0 = run_one(0, 0, &mut acc);
                            k0_refuted = r0.refuted;
                            k0_word_ops = r0.word_ops;
                        }
                        if k0_refuted {
                            exact_kstar = Some(0);
                            kstar_branch_word_ops = k0_word_ops;
                        } else {
                            exact_kstar = Some(1);
                            kstar_branch_word_ops = ops1;
                        }
                    } else {
                        for k in 2..=k_max {
                            let (ok, ops) = check_level(k, None, &mut acc);
                            if ok {
                                exact_kstar = Some(k);
                                kstar_branch_word_ops = ops;
                                break;
                            }
                        }
                    }
                } else {
                    for k in 2..=k_max {
                        let (ok, ops) = check_level(k, None, &mut acc);
                        if ok {
                            exact_kstar = Some(k);
                            kstar_branch_word_ops = ops;
                            break;
                        }
                    }
                }
            }
        }
        EscalationMode::ProbeKMax {
            measure_k0_explicit,
        } => {
            if measure_k0_explicit {
                let r0 = run_one(0, 0, &mut acc);
                k0_refuted = r0.refuted;
                k0_word_ops = r0.word_ops;
            }
            if k0_refuted {
                exact_kstar = Some(0);
                kstar_branch_word_ops = k0_word_ops;
            } else {
                let r_top0 = run_one(k_max, 0, &mut acc);
                if !r_top0.refuted {
                    exact_kstar = None;
                } else {
                    let (ok_top, ops_top) = check_level(k_max, Some(r_top0), &mut acc);
                    if ok_top {
                        exact_kstar = Some(k_max);
                        kstar_branch_word_ops = ops_top;
                        for k in (1..k_max).rev() {
                            let (ok_k, ops_k) = check_level(k, None, &mut acc);
                            if ok_k {
                                exact_kstar = Some(k);
                                kstar_branch_word_ops = ops_k;
                            } else {
                                break;
                            }
                        }
                        if exact_kstar == Some(1) && !measure_k0_explicit {
                            let r0 = run_one(0, 0, &mut acc);
                            k0_refuted = r0.refuted;
                            k0_word_ops = r0.word_ops;
                            if k0_refuted {
                                exact_kstar = Some(0);
                                kstar_branch_word_ops = k0_word_ops;
                            }
                        }
                    }
                }
            }
        }
    }

    // Optional diagnostic R1+ k = 4 branch-0 probe on censored draws (k* > k_max)
    let mut k4_b0_refuted = None;
    let mut k4_b0_word_ops = None;
    if exact_kstar.is_none() && run_k4_b0_probe && rule_vars.len() >= 4 {
        let res = run_one(4, 0, &mut acc);
        k4_b0_refuted = Some(res.refuted);
        k4_b0_word_ops = Some(res.word_ops);
    }

    let branches_tested = acc.branches_tested;
    let total_word_ops = acc.total_word_ops;
    let peak_cols = acc.peak_cols;
    let peak_rows = acc.peak_rows;
    let any_capped = acc.any_capped;

    let kstar_lower_bound = exact_kstar.unwrap_or(k_max + 1);
    let col_ratio_5_4 =
        (log2_monomials(n_vars as f64, 5).exp2()) / (log2_monomials(n_vars as f64, 4).exp2());
    let cost_ratio_vs_d5_e3 = if exact_kstar.is_some() && k0_word_ops > 0 {
        let d5_proj = (k0_word_ops as f64) * col_ratio_5_4.powf(3.0);
        Some((kstar_branch_word_ops as f64) / d5_proj)
    } else {
        None
    };

    DrawEscalation {
        draw_id: draw_id.to_string(),
        source: source.to_string(),
        n,
        ell,
        n_vars,
        k0_refuted,
        k0_word_ops,
        exact_kstar,
        kstar_lower_bound,
        k4_b0_refuted,
        k4_b0_word_ops,
        branches_tested,
        kstar_branch_word_ops,
        total_word_ops,
        peak_cols,
        peak_rows,
        wall_s: t0.elapsed().as_secs_f64(),
        any_capped,
        cost_ratio_vs_d5_e3,
    }
}

#[derive(Clone, Debug)]
struct CellStats {
    mean: f64,
    median: f64,
    max_val: usize,
    ci95_low: f64,
    ci95_high: f64,
}

fn summarize_kstar(vals: &[usize]) -> CellStats {
    let n = vals.len();
    if n == 0 {
        return CellStats {
            mean: 0.0,
            median: 0.0,
            max_val: 0,
            ci95_low: 0.0,
            ci95_high: 0.0,
        };
    }
    let mut sorted = vals.to_vec();
    sorted.sort_unstable();
    let sum: usize = sorted.iter().sum();
    let mean = (sum as f64) / (n as f64);
    let median = if n.is_multiple_of(2) {
        (sorted[n / 2 - 1] + sorted[n / 2]) as f64 / 2.0
    } else {
        sorted[n / 2] as f64
    };
    let max_val = *sorted.last().unwrap();
    let var = if n > 1 {
        sorted
            .iter()
            .map(|&v| {
                let d = (v as f64) - mean;
                d * d
            })
            .sum::<f64>()
            / ((n - 1) as f64)
    } else {
        0.0
    };
    let se = (var / (n as f64)).sqrt();
    let half = 1.96 * se;
    CellStats {
        mean,
        median,
        max_val,
        ci95_low: (mean - half).max(0.0),
        ci95_high: mean + half,
    }
}

#[derive(Clone, Debug)]
struct MsolveCheckRow {
    draw_id: String,
    ell: usize,
    expected_sat: bool,
    rust_refutes_d4: bool,
    msolve_unsat: bool,
    msolve_max_deg: u32,
    msolve_refutes_d4: bool,
    agreed: bool,
}

#[derive(Clone, Debug)]
struct PlantedSatControlRow {
    draw_id: String,
    ell: usize,
    solution_count: usize,
    witnesses_verified: usize,
    sat_branches_tested: usize,
    sat_branches_false_refuted: usize,
    empty_branches_tested: usize,
    empty_branches_refuted: usize,
}

#[derive(Clone, Debug)]
struct ControlArmRow {
    ell: usize,
    arm: String,
    draws: usize,
    refuted_at_k0: usize,
    refuted_le_kmax: usize,
    mean_kstar_lb: f64,
    max_kstar_lb: usize,
    analytic_semireg_dreg_k0: Option<usize>,
    analytic_semireg_dreg_k3: Option<usize>,
}

/// Run the full `BIN-HYBRID-GUESS-E8-20261225` study from frozen `SEEDS.json`
/// and write `out_path` (`results/measurements.json`).
pub fn run_study(seeds_path: &Path, out_path: &Path, n_threads: usize) -> Result<(), String> {
    let total_t0 = Instant::now();
    let seeds_text = fs::read_to_string(seeds_path)
        .map_err(|e| format!("read {}: {e}", seeds_path.display()))?;
    let seeds_json = parse_json(&seeds_text)?;

    let k_max = seeds_json
        .get("k_max")
        .and_then(JsonVal::as_u64)
        .unwrap_or(3) as usize;

    let cells_arr = seeds_json
        .get("cells")
        .and_then(JsonVal::as_arr)
        .ok_or("missing cells")?;
    let mut cell_cfgs: Vec<CellConfig> = Vec::new();
    for c in cells_arr {
        cell_cfgs.push(CellConfig {
            id: c.get("id").and_then(JsonVal::as_str).unwrap().to_string(),
            n: c.get("n").and_then(JsonVal::as_u64).unwrap() as u32,
            ell: c.get("ell").and_then(JsonVal::as_u64).unwrap() as usize,
            unsat_draws: c.get("unsat_draws").and_then(JsonVal::as_u64).unwrap() as usize,
            sat_controls: c.get("sat_controls").and_then(JsonVal::as_u64).unwrap() as usize,
            msolve_check_unsat: c
                .get("msolve_check_unsat")
                .and_then(JsonVal::as_u64)
                .unwrap() as usize,
            seed: c.get("seed").and_then(JsonVal::as_u64).unwrap(),
        });
    }

    let hist_l7: Vec<FixedDrawSpec> = seeds_json
        .get("historical_l7_draws")
        .and_then(JsonVal::as_arr)
        .map(|a| a.iter().map(parse_fixed_draw).collect())
        .unwrap_or_default();

    let frozen_e8: Vec<FixedDrawSpec> = seeds_json
        .get("frozen_e8_draws")
        .and_then(JsonVal::as_arr)
        .map(|a| a.iter().map(parse_fixed_draw).collect())
        .unwrap_or_default();

    let frozen_e8_sat = seeds_json
        .get("frozen_e8_sat_control")
        .map(parse_fixed_draw)
        .ok_or("missing frozen_e8_sat_control")?;

    let ctrl_seeds = seeds_json
        .get("control_seeds")
        .ok_or("missing control_seeds")?;
    let rand_order_seed = ctrl_seeds
        .get("random_var_order")
        .and_then(JsonVal::as_u64)
        .unwrap();
    let semireg_seed = ctrl_seeds
        .get("semi_regular_null")
        .and_then(JsonVal::as_u64)
        .unwrap();
    let ctrl_draws_per_ell = ctrl_seeds
        .get("draws_per_ell_controls")
        .and_then(JsonVal::as_u64)
        .unwrap() as usize;

    // Phase A: Deterministically generate all draws, Boolean systems, control permutations,
    // and support-matched semi-regular null systems sequentially (preserves 100% RNG determinism!).
    struct PreparedCell {
        cfg: CellConfig,
        n_vars: usize,
        r1_vars: Vec<usize>,
        unsat_draws: Vec<DrawInstance>,
        unsat_systems: Vec<Vec<BoolPoly>>,
        sat_draws: Vec<DrawInstance>,
        sat_systems: Vec<Vec<BoolPoly>>,
        rand_perms: Vec<Vec<usize>>,
        null_systems: Vec<Vec<BoolPoly>>,
    }

    let mut prepared: Vec<PreparedCell> = Vec::with_capacity(cell_cfgs.len());
    let mut rng_rand_order = SplitMix64::new(rand_order_seed);
    let mut rng_semireg = SplitMix64::new(semireg_seed);

    for cfg in &cell_cfgs {
        let gf = Gf2m::new(cfg.n);
        let r1_vars = rule_r1_plus(cfg.ell);
        let n_vars = 3 * cfg.ell + cfg.n as usize;

        let mut unsat_draws: Vec<DrawInstance> = Vec::new();
        let mut sat_draws: Vec<DrawInstance> = Vec::new();

        if cfg.ell == 7 {
            for h in &hist_l7 {
                let sols = enumerate_m3_solutions(&gf, &h.basis, h.x_r);
                assert_eq!(sols.len(), h.expected_solutions, "historical l7 draw count");
                unsat_draws.push(DrawInstance {
                    id: format!("l7_hist_d{}", h.draw),
                    n: h.n,
                    ell: h.ell,
                    basis: h.basis.clone(),
                    x_r: h.x_r,
                    solutions: sols,
                    source: h.source.clone(),
                });
            }
            let need_u = cfg.unsat_draws.saturating_sub(unsat_draws.len());
            let (fresh_u, fresh_s) =
                sample_draws(&gf, cfg.ell, need_u, cfg.sat_controls, cfg.seed, "l7_fresh");
            unsat_draws.extend(fresh_u);
            sat_draws.extend(fresh_s);
        } else if cfg.ell == 8 {
            for fz in &frozen_e8 {
                let sols = enumerate_m3_solutions(&gf, &fz.basis, fz.x_r);
                assert_eq!(sols.len(), fz.expected_solutions, "frozen E8 draw count");
                unsat_draws.push(DrawInstance {
                    id: format!("e8_frozen_d{}", fz.draw),
                    n: fz.n,
                    ell: fz.ell,
                    basis: fz.basis.clone(),
                    x_r: fz.x_r,
                    solutions: sols,
                    source: fz.source.clone(),
                });
            }
            let fz_sat_sols = enumerate_m3_solutions(&gf, &frozen_e8_sat.basis, frozen_e8_sat.x_r);
            assert_eq!(
                fz_sat_sols.len(),
                frozen_e8_sat.expected_solutions,
                "frozen E8 SAT control count"
            );
            sat_draws.push(DrawInstance {
                id: format!("e8_frozen_sat_d{}", frozen_e8_sat.draw),
                n: frozen_e8_sat.n,
                ell: frozen_e8_sat.ell,
                basis: frozen_e8_sat.basis.clone(),
                x_r: frozen_e8_sat.x_r,
                solutions: fz_sat_sols,
                source: frozen_e8_sat.source.clone(),
            });
            let need_u = cfg.unsat_draws.saturating_sub(unsat_draws.len());
            let (fresh_u, _) = sample_draws(&gf, cfg.ell, need_u, 0, cfg.seed, "e8_fresh");
            unsat_draws.extend(fresh_u);
        } else {
            let (u, s) = sample_draws(
                &gf,
                cfg.ell,
                cfg.unsat_draws,
                cfg.sat_controls,
                cfg.seed,
                &cfg.id,
            );
            unsat_draws = u;
            sat_draws = s;
        }

        let unsat_systems: Vec<Vec<BoolPoly>> = unsat_draws
            .iter()
            .map(|d| build_chained_m3_system(&gf, &d.basis, d.x_r))
            .collect();
        let sat_systems: Vec<Vec<BoolPoly>> = sat_draws
            .iter()
            .map(|d| build_chained_m3_system(&gf, &d.basis, d.x_r))
            .collect();

        let mut rand_perms = Vec::new();
        let mut null_systems = Vec::new();
        if cfg.ell >= 5 {
            let n_ctrl = ctrl_draws_per_ell.min(unsat_systems.len());
            for tmpl in unsat_systems.iter().take(n_ctrl) {
                let mut perm: Vec<usize> = (0..n_vars).collect();
                rng_rand_order.shuffle(&mut perm);
                rand_perms.push(perm);
                null_systems.push(build_semi_regular_null(tmpl, &mut rng_semireg));
            }
        }

        prepared.push(PreparedCell {
            cfg: cfg.clone(),
            n_vars,
            r1_vars,
            unsat_draws,
            unsat_systems,
            sat_draws,
            sat_systems,
            rand_perms,
            null_systems,
        });
    }

    // Phase B: Dynamic branch-level LPT work-stealing scheduler across all 5 cells.
    // Eliminates sequential multi-branch straggler tails (e.g. l=7 k*=2 or E8 d6 k*=3) by
    // launching follow-up branches immediately into a single shared priority queue, with
    // automatic multi-thread tail-boost when <= 4 branches remain in flight.
    struct DynDraw {
        cell_idx: usize,
        slot_idx: usize,
        is_rand_ctrl: bool,
        draw_id: String,
        source: String,
        n: u32,
        ell: usize,
        n_vars: usize,
        k_max: usize,
        use_x12_symmetry: bool,
        probe_k1_first: bool,
        run_k4_b0_probe: bool,
        launched: HashSet<(usize, usize)>,
        results: HashMap<(usize, usize), F4Result>,
        resolved: bool,
        t_start: Instant,
        wall_s: f64,
    }

    impl DynDraw {
        fn enqueue_if_new(&mut self, k: usize, b: usize, out: &mut Vec<(usize, usize)>) {
            if self.launched.insert((k, b)) {
                out.push((k, b));
            }
        }

        fn level_status(&self, k: usize) -> (bool, bool) {
            // Returns (all_refuted, any_failed) over canonical branches at level `k`.
            let branches = canonical_branches(k, self.use_x12_symmetry);
            let mut all_ok = true;
            for (b, _) in branches {
                match self.results.get(&(k, b)) {
                    Some(r) if r.refuted => {}
                    Some(_) => return (false, true),
                    None => all_ok = false,
                }
            }
            (all_ok, false)
        }

        fn advance(&mut self) -> Vec<(usize, usize)> {
            if self.resolved {
                return Vec::new();
            }
            let mut to_launch = Vec::new();
            if self.probe_k1_first {
                // l = 7 R1 mode: probe (1, 0) first; if pass -> launch (1, 1) & (0, 0) in parallel;
                // if either k=1 branch fails -> launch all canonical k=2 branches in parallel; etc.
                if !self.launched.contains(&(1, 0)) {
                    self.enqueue_if_new(1, 0, &mut to_launch);
                    return to_launch;
                }
                let Some(r10) = self.results.get(&(1, 0)) else {
                    return to_launch;
                };
                if r10.refuted {
                    let (k1_ok, k1_fail) = self.level_status(1);
                    if !k1_fail {
                        self.enqueue_if_new(1, 1, &mut to_launch);
                        if k1_ok {
                            self.enqueue_if_new(0, 0, &mut to_launch);
                            if self.results.contains_key(&(0, 0)) {
                                self.resolved = true;
                            }
                        }
                        return to_launch;
                    }
                }
                // Level k = 1 failed -> escalate to k = 2..=k_max in parallel per level.
                for k in 2..=self.k_max {
                    let (ok, fail) = self.level_status(k);
                    if ok {
                        self.resolved = true;
                        return to_launch;
                    }
                    if !fail {
                        for (b, _) in canonical_branches(k, self.use_x12_symmetry) {
                            self.enqueue_if_new(k, b, &mut to_launch);
                        }
                        return to_launch;
                    }
                }
                // All levels <= k_max failed (k* >= k_max + 1).
                self.resolved = true;
                to_launch
            } else {
                // E8 R1 and l >= 7 random_var_order mode: probe (k_max, 0) first!
                // If (k_max, 0) fails, Lean Theorem 21 certifies k* >= k_max + 1 in 1 branch.
                // If (k_max, 0) passes, launch ALL remaining canonical k_max branches AND (k_max-1, 0)
                // in parallel!
                let km = self.k_max;
                if !self.launched.contains(&(km, 0)) {
                    self.enqueue_if_new(km, 0, &mut to_launch);
                    if self.run_k4_b0_probe {
                        self.enqueue_if_new(4, 0, &mut to_launch);
                    }
                    return to_launch;
                }
                let Some(r_top0) = self.results.get(&(km, 0)) else {
                    return to_launch;
                };
                if !r_top0.refuted {
                    if self.run_k4_b0_probe && !self.results.contains_key(&(4, 0)) {
                        self.enqueue_if_new(4, 0, &mut to_launch);
                    } else {
                        self.resolved = true;
                    }
                    return to_launch;
                }
                let (top_ok, top_fail) = self.level_status(km);
                if top_fail {
                    if self.run_k4_b0_probe && !self.results.contains_key(&(4, 0)) {
                        self.enqueue_if_new(4, 0, &mut to_launch);
                    } else {
                        self.resolved = true;
                    }
                    return to_launch;
                }
                // If `(k_max, 0)` refuted: check if we already know `(0, 0)` failed (e.g. via
                // Lean Theorem 21 from another arm) or should probe `(0, 0)` directly (R1 only,
                // avoiding an expensive E8 k=0 solve on random_var_order draws that fail at k=3 b1!).
                if !self.is_rand_ctrl {
                    if !self.launched.contains(&(0, 0)) {
                        self.enqueue_if_new(0, 0, &mut to_launch);
                        return to_launch;
                    }
                    if let Some(r0) = self.results.get(&(0, 0)) {
                        if r0.refuted {
                            self.resolved = true;
                            return to_launch;
                        }
                    } else {
                        return to_launch;
                    }
                }
                // For `random_var_order` (no x1<->x2 symmetry, 8 branches at k=3), probe the
                // antipodal branch `(km, (1 << km) - 1)` BEFORE fanning out all 8 branches so
                // draws that fail at `k = 3` certify in 2 branches instead of 8!
                let anti_b = (1usize << km) - 1;
                if self.is_rand_ctrl && !self.results.contains_key(&(km, anti_b)) {
                    self.enqueue_if_new(km, anti_b, &mut to_launch);
                    return to_launch;
                }
                for (b, _) in canonical_branches(km, self.use_x12_symmetry) {
                    self.enqueue_if_new(km, b, &mut to_launch);
                }
                if !top_ok {
                    return to_launch;
                }
                // Level k_max passed ALL branches; check downward k = k_max - 1 ..= 0!
                for k in (0..km).rev() {
                    let (ok, fail) = self.level_status(k);
                    if fail {
                        self.resolved = true;
                        return to_launch;
                    }
                    if !ok {
                        for (b, _) in canonical_branches(k, self.use_x12_symmetry) {
                            self.enqueue_if_new(k, b, &mut to_launch);
                        }
                        return to_launch;
                    }
                }
                self.resolved = true;
                to_launch
            }
        }

        fn finalize(&self) -> DrawEscalation {
            let mut branches_tested = 0usize;
            let mut total_word_ops = 0u64;
            let mut peak_cols = 0usize;
            let mut peak_rows = 0usize;
            let mut any_capped = false;
            for r in self.results.values() {
                branches_tested += 1;
                total_word_ops += r.word_ops;
                peak_cols = peak_cols.max(r.peak_cols);
                peak_rows = peak_rows.max(r.peak_rows);
                any_capped |= r.capped;
            }
            let (k0_refuted, k0_word_ops) = self
                .results
                .get(&(0, 0))
                .map(|r| (r.refuted, r.word_ops))
                .unwrap_or((false, 0));

            let mut exact_kstar: Option<usize> = None;
            let mut kstar_branch_word_ops = 0u64;
            for k in 0..=self.k_max {
                let (ok, _) = self.level_status(k);
                if ok {
                    exact_kstar = Some(k);
                    kstar_branch_word_ops = canonical_branches(k, self.use_x12_symmetry)
                        .into_iter()
                        .map(|(b, mult)| self.results[&(k, b)].word_ops * mult)
                        .sum();
                    break;
                }
            }
            let (k4_b0_refuted, k4_b0_word_ops) = if exact_kstar.is_none() {
                self.results
                    .get(&(4, 0))
                    .map(|r| (Some(r.refuted), Some(r.word_ops)))
                    .unwrap_or((None, None))
            } else {
                (None, None)
            };

            let kstar_lower_bound = exact_kstar.unwrap_or(self.k_max + 1);
            let col_ratio_5_4 = (log2_monomials(self.n_vars as f64, 5).exp2())
                / (log2_monomials(self.n_vars as f64, 4).exp2());
            let cost_ratio_vs_d5_e3 = if exact_kstar.is_some() && k0_word_ops > 0 {
                let d5_proj = (k0_word_ops as f64) * col_ratio_5_4.powf(3.0);
                Some((kstar_branch_word_ops as f64) / d5_proj)
            } else {
                None
            };

            DrawEscalation {
                draw_id: self.draw_id.clone(),
                source: self.source.clone(),
                n: self.n,
                ell: self.ell,
                n_vars: self.n_vars,
                k0_refuted,
                k0_word_ops,
                exact_kstar,
                kstar_lower_bound,
                k4_b0_refuted,
                k4_b0_word_ops,
                branches_tested,
                kstar_branch_word_ops,
                total_word_ops,
                peak_cols,
                peak_rows,
                wall_s: self.wall_s,
                any_capped,
                cost_ratio_vs_d5_e3,
            }
        }
    }

    #[derive(Clone)]
    enum WorkItem {
        DynBranch {
            dyn_idx: usize,
            k: usize,
            b: usize,
        },
        SmallUnsat {
            cell_idx: usize,
            draw_idx: usize,
        },
        SmallSat {
            cell_idx: usize,
            sat_idx: usize,
        },
        HeavySatBranch {
            cell_idx: usize,
            sat_idx: usize,
            is_sat_branch: bool,
            fixes: Vec<(usize, bool)>,
        },
        NullCtrl {
            cell_idx: usize,
            ctrl_idx: usize,
        },
    }

    struct QueueState {
        tasks: Vec<(u32, WorkItem)>,
        in_flight: usize,
        done: bool,
    }

    let mut dyn_draws: Vec<DynDraw> = Vec::new();
    let mut init_tasks: Vec<(u32, WorkItem)> = Vec::new();

    // Pre-initialize heavy SAT control accumulators (`l >= 7`) so their 2 branches run in parallel.
    let mut heavy_sat_meta: Vec<(usize, usize, String, usize, usize)> = Vec::new();
    let mut heavy_sat_acc: Vec<(usize, usize, usize, usize)> = Vec::new();

    for (ci, pc) in prepared.iter().enumerate() {
        let ell = pc.cfg.ell;
        if ell >= 7 {
            for di in 0..pc.unsat_draws.len() {
                let udraw = &pc.unsat_draws[di];
                let dyn_idx = dyn_draws.len();
                let mut dd = DynDraw {
                    cell_idx: ci,
                    slot_idx: di,
                    is_rand_ctrl: false,
                    draw_id: udraw.id.clone(),
                    source: udraw.source.clone(),
                    n: pc.cfg.n,
                    ell,
                    n_vars: pc.n_vars,
                    k_max,
                    use_x12_symmetry: true,
                    probe_k1_first: ell == 7,
                    run_k4_b0_probe: ell == 8 && di == 0,
                    launched: HashSet::new(),
                    results: HashMap::new(),
                    resolved: false,
                    t_start: Instant::now(),
                    wall_s: 0.0,
                };
                let first = dd.advance();
                dyn_draws.push(dd);
                let prio = if ell == 8 && (di == 0 || di == 3) {
                    200
                } else {
                    (ell as u32) * 15 + 15
                };
                for (k, b) in first {
                    init_tasks.push((prio, WorkItem::DynBranch { dyn_idx, k, b }));
                }
            }
            for rci in 0..pc.rand_perms.len() {
                let dyn_idx = dyn_draws.len();
                let mut dd = DynDraw {
                    cell_idx: ci,
                    slot_idx: rci,
                    is_rand_ctrl: true,
                    draw_id: format!("rand_l{}_{rci}", ell),
                    source: "random_var_order".to_string(),
                    n: pc.cfg.n,
                    ell,
                    n_vars: pc.n_vars,
                    k_max,
                    use_x12_symmetry: false,
                    probe_k1_first: ell == 7,
                    run_k4_b0_probe: false,
                    launched: HashSet::new(),
                    results: HashMap::new(),
                    resolved: false,
                    t_start: Instant::now(),
                    wall_s: 0.0,
                };
                let first = dd.advance();
                dyn_draws.push(dd);
                for (k, b) in first {
                    let r_prio = if ell == 8 { 105 } else { (ell as u32) * 15 + 14 };
                    init_tasks.push((r_prio, WorkItem::DynBranch { dyn_idx, k, b }));
                }
            }
            for si in 0..pc.sat_draws.len() {
                let sdraw = &pc.sat_draws[si];
                let sys = &pc.sat_systems[si];
                let verified = sdraw
                    .solutions
                    .iter()
                    .filter(|&&sol| sys.iter().all(|p| !p.eval(sol)))
                    .count();
                let test_k = if ell == 7 { 2 } else { 3 };
                let sol0 = sdraw.solutions[0];
                let sat_fixes: Vec<(usize, bool)> = (0..test_k)
                    .map(|j| (pc.r1_vars[j], ((sol0 >> pc.r1_vars[j]) & 1) == 1))
                    .collect();
                let mut empty_fixes = None;
                for b in 0..(1usize << test_k) {
                    let fixes: Vec<(usize, bool)> = (0..test_k)
                        .map(|j| (pc.r1_vars[j], ((b >> j) & 1) == 1))
                        .collect();
                    let has_sol = sdraw.solutions.iter().any(|&sol| {
                        fixes
                            .iter()
                            .all(|&(v, bit)| (((sol >> v) & 1) == 1) == bit)
                    });
                    if !has_sol {
                        empty_fixes = Some(fixes);
                        break;
                    }
                }
                let h_idx = heavy_sat_meta.len();
                heavy_sat_meta.push((ci, si, sdraw.id.clone(), sdraw.solutions.len(), verified));
                heavy_sat_acc.push((0, 0, 0, 0));
                init_tasks.push((
                    (ell as u32) * 15 + 7,
                    WorkItem::HeavySatBranch {
                        cell_idx: ci,
                        sat_idx: h_idx,
                        is_sat_branch: true,
                        fixes: sat_fixes,
                    },
                ));
                if let Some(ef) = empty_fixes {
                    init_tasks.push((
                        (ell as u32) * 15 + 6,
                        WorkItem::HeavySatBranch {
                            cell_idx: ci,
                            sat_idx: h_idx,
                            is_sat_branch: false,
                            fixes: ef,
                        },
                    ));
                }
            }
        } else {
            for di in 0..pc.unsat_draws.len() {
                init_tasks.push((
                    135 + (ell as u32),
                    WorkItem::SmallUnsat {
                        cell_idx: ci,
                        draw_idx: di,
                    },
                ));
            }
            for si in 0..pc.sat_draws.len() {
                init_tasks.push((
                    134 + (ell as u32),
                    WorkItem::SmallSat {
                        cell_idx: ci,
                        sat_idx: si,
                    },
                ));
            }
        }
        for nci in 0..pc.null_systems.len() {
            init_tasks.push((
                133 + (ell as u32),
                WorkItem::NullCtrl {
                    cell_idx: ci,
                    ctrl_idx: nci,
                },
            ));
        }
    }
    init_tasks.sort_by_key(|a| a.0); // highest priority at tail for O(1) pop()

    let q_pair = (
        Mutex::new(QueueState {
            tasks: init_tasks,
            in_flight: 0,
            done: false,
        }),
        Condvar::new(),
    );
    let dyn_mutex = Mutex::new(dyn_draws);
    let k0_cache_mutex: Mutex<HashMap<(usize, usize), F4Result>> = Mutex::new(HashMap::new());
    let heavy_sat_mutex = Mutex::new(heavy_sat_acc);

    let n_cells = prepared.len();
    let unsat_by_cell: Mutex<Vec<Vec<Option<DrawEscalation>>>> = Mutex::new(
        prepared
            .iter()
            .map(|pc| vec![None; pc.unsat_draws.len()])
            .collect(),
    );
    let sat_by_cell: Mutex<Vec<Vec<Option<PlantedSatControlRow>>>> = Mutex::new(
        prepared
            .iter()
            .map(|pc| vec![None; pc.sat_draws.len()])
            .collect(),
    );
    let rand_by_cell: Mutex<Vec<Vec<Option<DrawEscalation>>>> = Mutex::new(
        prepared
            .iter()
            .map(|pc| vec![None; pc.rand_perms.len()])
            .collect(),
    );
    let null_by_cell: Mutex<Vec<Vec<Option<DrawEscalation>>>> = Mutex::new(
        prepared
            .iter()
            .map(|pc| vec![None; pc.null_systems.len()])
            .collect(),
    );
    let ms_collect: Mutex<Vec<(usize, bool, usize, MsolveCheckRow)>> = Mutex::new(Vec::new());

    // Full-width physical-core work stealing: run `global_workers = total_cores` with 1 thread
    // per branch while the queue has work (maximizing single-threaded symbolic-prep throughput),
    // and smoothly ramp `inner_th` up to `total_cores / in_flight` ONLY once the queue drains so
    // total active threads never oversubscribe the 32 physical Zen 5 cores!
    let total_cores = n_threads.clamp(1, 64);
    let global_workers = std::env::var("BENCH_WORKERS")
        .ok()
        .and_then(|s| s.parse::<usize>().ok())
        .unwrap_or(total_cores)
        .clamp(1, total_cores);
    let base_inner = (total_cores / global_workers).max(1);
    std::thread::scope(|s| {
        for _ in 0..global_workers {
            let prep_ref = &prepared;
            let q_ref = &q_pair;
            let dyn_ref = &dyn_mutex;
            let k0_ref = &k0_cache_mutex;
            let hsat_ref = &heavy_sat_mutex;
            let hmeta_ref = &heavy_sat_meta;
            let unsat_ref = &unsat_by_cell;
            let sat_ref = &sat_by_cell;
            let null_ref = &null_by_cell;
            let ms_ref = &ms_collect;
            s.spawn(move || loop {
                let (item, inner_th) = {
                    let (lock, cvar) = q_ref;
                    let mut st = lock.lock().unwrap();
                    loop {
                        if let Some((_, it)) = st.tasks.pop() {
                            st.in_flight += 1;
                            let th = if st.tasks.is_empty() && st.in_flight <= 8 {
                                (total_cores / st.in_flight.max(1)).clamp(base_inner, 16)
                            } else {
                                base_inner
                            };
                            break (it, th);
                        }
                        if st.in_flight == 0 {
                            st.done = true;
                            cvar.notify_all();
                            return;
                        }
                        if st.done {
                            return;
                        }
                        st = cvar.wait(st).unwrap();
                    }
                };

                let mut newly_spawned: Vec<(u32, WorkItem)> = Vec::new();
                match item {
                    WorkItem::DynBranch { dyn_idx, k, b } => {
                        let (ci, slot, is_rand, ell, already_resolved) = {
                            let dds = dyn_ref.lock().unwrap();
                            let dd = &dds[dyn_idx];
                            (
                                dd.cell_idx,
                                dd.slot_idx,
                                dd.is_rand_ctrl,
                                dd.ell,
                                dd.resolved,
                            )
                        };
                        if already_resolved {
                            // Draw already resolved by another branch (e.g., k = 0 refuted); skip!
                        } else {
                            // Check k = 0 cache:
                            // - If k == 0 and cached -> reuse immediately!
                            // - If is_rand and k0 is ALREADY cached as `refuted == true` -> k* = 0
                            //   is permutation-invariant, so skip this branch completely!
                            let k0_known = k0_ref.lock().unwrap().get(&(ci, slot)).cloned();
                            if is_rand && k0_known.as_ref().is_some_and(|r| r.refuted) {
                                let mut dds = dyn_ref.lock().unwrap();
                                let dd = &mut dds[dyn_idx];
                                dd.results.insert((0, 0), k0_known.unwrap());
                                dd.resolved = true;
                                dd.wall_s = dd.t_start.elapsed().as_secs_f64();
                            } else {
                                let res = if let Some(r) = k0_known.filter(|_| k == 0) {
                                    r
                                } else {
                                    let pc = &prep_ref[ci];
                                    let sys = &pc.unsat_systems[slot];
                                    let vars: &[usize] = if is_rand {
                                        &pc.rand_perms[slot]
                                    } else {
                                        &pc.r1_vars
                                    };
                                    let fixes: Vec<(usize, bool)> =
                                        (0..k).map(|j| (vars[j], ((b >> j) & 1) == 1)).collect();
                                    let use_th = if ell == 8 && k == 0 {
                                        inner_th.max(4)
                                    } else {
                                        inner_th
                                    };
                                    let r = f4_refutes_at_degree(sys, &fixes, 4, use_th);
                                    if k == 0 {
                                        k0_ref.lock().unwrap().insert((ci, slot), r.clone());
                                    } else if !r.refuted {
                                        // By Lean Theorem 21 (monotonicity), failure at any k >= 1
                                        // certifies k = 0 also fails!
                                        k0_ref.lock().unwrap().entry((ci, slot)).or_insert(
                                            F4Result {
                                                refuted: false,
                                                capped: false,
                                                max_deg_reached: r.max_deg_reached,
                                                word_ops: 0,
                                                rounds: 0,
                                                peak_cols: 0,
                                                peak_rows: 0,
                                                basis_size: 0,
                                            },
                                        );
                                    }
                                    r
                                };

                                let next_branches = {
                                    let mut dds = dyn_ref.lock().unwrap();
                                    let dd = &mut dds[dyn_idx];
                                    dd.results.insert((k, b), res);
                                    dd.wall_s = dd.t_start.elapsed().as_secs_f64();
                                    dd.advance()
                                };
                                let prio = if ell == 8 { 220 } else { (ell as u32) * 15 + 50 };
                                for (nk, nb) in next_branches {
                                    newly_spawned.push((
                                        prio,
                                        WorkItem::DynBranch {
                                            dyn_idx,
                                            k: nk,
                                            b: nb,
                                        },
                                    ));
                                }
                            }
                        }
                    }
                    WorkItem::SmallUnsat { cell_idx, draw_idx } => {
                        let pc = &prep_ref[cell_idx];
                        let udraw = &pc.unsat_draws[draw_idx];
                        let sys = &pc.unsat_systems[draw_idx];
                        let esc = run_escalation(
                            sys,
                            &udraw.id,
                            &udraw.source,
                            pc.cfg.n,
                            pc.cfg.ell,
                            &pc.r1_vars,
                            k_max,
                            true,
                            EscalationMode::BottomUp,
                            false,
                            inner_th,
                        );
                        if draw_idx < pc.cfg.msolve_check_unsat {
                            let mv =
                                run_msolve_boolean(sys, pc.n_vars, &[], 2).expect("msolve UNSAT");
                            let agreed = mv.unsat && (esc.k0_refuted == mv.refutes_at_deg4);
                            ms_ref.lock().unwrap().push((
                                cell_idx,
                                false,
                                draw_idx,
                                MsolveCheckRow {
                                    draw_id: udraw.id.clone(),
                                    ell: pc.cfg.ell,
                                    expected_sat: false,
                                    rust_refutes_d4: esc.k0_refuted,
                                    msolve_unsat: mv.unsat,
                                    msolve_max_deg: mv.max_deg,
                                    msolve_refutes_d4: mv.refutes_at_deg4,
                                    agreed,
                                },
                            ));
                        }
                        unsat_ref.lock().unwrap()[cell_idx][draw_idx] = Some(esc);
                    }
                    WorkItem::SmallSat { cell_idx, sat_idx } => {
                        let pc = &prep_ref[cell_idx];
                        let sdraw = &pc.sat_draws[sat_idx];
                        let sys = &pc.sat_systems[sat_idx];
                        let verified = sdraw
                            .solutions
                            .iter()
                            .filter(|&&sol| sys.iter().all(|p| !p.eval(sol)))
                            .count();
                        let sol0 = sdraw.solutions[0];
                        let test_k = if pc.cfg.ell <= 5 { 1 } else { 2 };
                        let sat_fixes: Vec<(usize, bool)> = (0..test_k)
                            .map(|j| (pc.r1_vars[j], ((sol0 >> pc.r1_vars[j]) & 1) == 1))
                            .collect();

                        let mut sat_branches_tested = 0usize;
                        let mut sat_branches_false_refuted = 0usize;
                        let mut empty_branches_tested = 0usize;
                        let mut empty_branches_refuted = 0usize;

                        if pc.cfg.msolve_check_unsat > 0 {
                            let ms_fixes: Vec<(usize, bool)> = if pc.cfg.ell == 6 {
                                sat_fixes.clone()
                            } else {
                                Vec::new()
                            };
                            let rust_res = f4_refutes_at_degree(sys, &ms_fixes, 4, 1);
                            let mv = run_msolve_boolean(sys, pc.n_vars, &ms_fixes, 2)
                                .expect("msolve SAT");
                            let agreed = !rust_res.refuted && !mv.unsat && !mv.refutes_at_deg4;
                            if pc.cfg.ell == 6 {
                                sat_branches_tested += 1;
                                if rust_res.refuted {
                                    sat_branches_false_refuted += 1;
                                }
                            }
                            ms_ref.lock().unwrap().push((
                                cell_idx,
                                true,
                                sat_idx,
                                MsolveCheckRow {
                                    draw_id: sdraw.id.clone(),
                                    ell: pc.cfg.ell,
                                    expected_sat: true,
                                    rust_refutes_d4: rust_res.refuted,
                                    msolve_unsat: mv.unsat,
                                    msolve_max_deg: mv.max_deg,
                                    msolve_refutes_d4: mv.refutes_at_deg4,
                                    agreed,
                                },
                            ));
                        }

                        if sat_branches_tested == 0 {
                            let r_sat = f4_refutes_at_degree(sys, &sat_fixes, 4, 1);
                            sat_branches_tested += 1;
                            if r_sat.refuted {
                                sat_branches_false_refuted += 1;
                            }
                        }
                        for b in 0..(1usize << test_k) {
                            let fixes: Vec<(usize, bool)> = (0..test_k)
                                .map(|j| (pc.r1_vars[j], ((b >> j) & 1) == 1))
                                .collect();
                            let has_sol = sdraw.solutions.iter().any(|&sol| {
                                fixes
                                    .iter()
                                    .all(|&(v, bit)| (((sol >> v) & 1) == 1) == bit)
                            });
                            if !has_sol {
                                let r_emp = f4_refutes_at_degree(sys, &fixes, 4, 1);
                                empty_branches_tested += 1;
                                if r_emp.refuted {
                                    empty_branches_refuted += 1;
                                }
                                break;
                            }
                        }
                        sat_ref.lock().unwrap()[cell_idx][sat_idx] = Some(PlantedSatControlRow {
                            draw_id: sdraw.id.clone(),
                            ell: pc.cfg.ell,
                            solution_count: sdraw.solutions.len(),
                            witnesses_verified: verified,
                            sat_branches_tested,
                            sat_branches_false_refuted,
                            empty_branches_tested,
                            empty_branches_refuted,
                        });
                    }
                    WorkItem::HeavySatBranch {
                        cell_idx,
                        sat_idx: h_idx,
                        is_sat_branch,
                        fixes,
                    } => {
                        let (_, si, _, _, _) = hmeta_ref[h_idx];
                        let sys = &prep_ref[cell_idx].sat_systems[si];
                        let r = f4_refutes_at_degree(sys, &fixes, 4, inner_th);
                        let mut acc = hsat_ref.lock().unwrap();
                        if is_sat_branch {
                            acc[h_idx].0 += 1;
                            if r.refuted {
                                acc[h_idx].1 += 1;
                            }
                        } else {
                            acc[h_idx].2 += 1;
                            if r.refuted {
                                acc[h_idx].3 += 1;
                            }
                        }
                    }
                    WorkItem::NullCtrl { cell_idx, ctrl_idx } => {
                        let pc = &prep_ref[cell_idx];
                        let esc = run_escalation(
                            &pc.null_systems[ctrl_idx],
                            &format!("semireg_l{}_{ctrl_idx}", pc.cfg.ell),
                            "semi_regular_null",
                            pc.cfg.n,
                            pc.cfg.ell,
                            &pc.r1_vars,
                            k_max,
                            false,
                            EscalationMode::ProbeKMax {
                                measure_k0_explicit: false,
                            },
                            false,
                            1,
                        );
                        null_ref.lock().unwrap()[cell_idx][ctrl_idx] = Some(esc);
                    }
                }

                let (lock, cvar) = q_ref;
                let mut st = lock.lock().unwrap();
                st.in_flight -= 1;
                if !newly_spawned.is_empty() {
                    st.tasks.extend(newly_spawned);
                    st.tasks.sort_by_key(|a| a.0);
                    cvar.notify_all();
                } else if st.tasks.is_empty() && st.in_flight == 0 {
                    st.done = true;
                    cvar.notify_all();
                }
            });
        }
    });

    // Phase C: Reassemble results in deterministic canonical order!
    let mut unsat_by_cell = unsat_by_cell.into_inner().unwrap();
    let mut sat_by_cell = sat_by_cell.into_inner().unwrap();
    let mut rand_by_cell = rand_by_cell.into_inner().unwrap();
    let mut null_by_cell = null_by_cell.into_inner().unwrap();
    let mut ms_collect = ms_collect.into_inner().unwrap();

    for dd in dyn_mutex.into_inner().unwrap() {
        let esc = dd.finalize();
        if dd.is_rand_ctrl {
            rand_by_cell[dd.cell_idx][dd.slot_idx] = Some(esc);
        } else {
            unsat_by_cell[dd.cell_idx][dd.slot_idx] = Some(esc);
        }
    }
    let heavy_acc = heavy_sat_mutex.into_inner().unwrap();
    for (h_idx, (ci, si, draw_id, sol_cnt, verified)) in heavy_sat_meta.into_iter().enumerate() {
        let (st, sf, et, er) = heavy_acc[h_idx];
        sat_by_cell[ci][si] = Some(PlantedSatControlRow {
            draw_id,
            ell: prepared[ci].cfg.ell,
            solution_count: sol_cnt,
            witnesses_verified: verified,
            sat_branches_tested: st,
            sat_branches_false_refuted: sf,
            empty_branches_tested: et,
            empty_branches_refuted: er,
        });
    }
    ms_collect.sort_by_key(|&(ci, is_sat, idx, _)| (ci, is_sat, idx));

    let msolve_rows: Vec<MsolveCheckRow> = ms_collect.into_iter().map(|(_, _, _, m)| m).collect();
    let mut sat_control_rows: Vec<PlantedSatControlRow> = Vec::new();
    let mut all_escalations: Vec<DrawEscalation> = Vec::new();
    let mut control_arm_rows: Vec<ControlArmRow> = Vec::new();
    let mut e8_frozen_repro_ok = true;
    let mut l7_hist_repro_ok = true;

    for ci in 0..n_cells {
        let pc = &prepared[ci];
        for r in sat_by_cell[ci].drain(..).flatten() {
            sat_control_rows.push(r);
        }
        let cell_escs: Vec<DrawEscalation> = unsat_by_cell[ci].drain(..).flatten().collect();
        for esc in &cell_escs {
            if pc.cfg.ell == 7 && esc.draw_id.starts_with("l7_hist_") && esc.exact_kstar != Some(2)
            {
                l7_hist_repro_ok = false;
            }
            if pc.cfg.ell == 8 {
                if matches!(
                    esc.draw_id.as_str(),
                    "e8_frozen_d0" | "e8_frozen_d3" | "e8_frozen_d5"
                ) && esc.exact_kstar.is_some()
                {
                    e8_frozen_repro_ok = false;
                }
                if esc.draw_id == "e8_frozen_d6" && !esc.exact_kstar.is_some_and(|k| k <= 3) {
                    e8_frozen_repro_ok = false;
                }
            }
        }
        if pc.cfg.ell >= 5 {
            let n_ctrl = pc.rand_perms.len();
            let mut r_escs: Vec<DrawEscalation> = Vec::with_capacity(n_ctrl);
            for (rci, slot) in rand_by_cell[ci].drain(..).enumerate() {
                if let Some(e) = slot {
                    r_escs.push(e);
                } else if cell_escs[rci].k0_refuted {
                    r_escs.push(cell_escs[rci].clone());
                } else {
                    r_escs.push(run_escalation(
                        &pc.unsat_systems[rci],
                        &format!("rand_l{}_{rci}", pc.cfg.ell),
                        "random_var_order",
                        pc.cfg.n,
                        pc.cfg.ell,
                        &pc.rand_perms[rci],
                        k_max,
                        false,
                        EscalationMode::BottomUp,
                        false,
                        1,
                    ));
                }
            }
            let r_k0 = r_escs.iter().filter(|e| e.k0_refuted).count();
            let r_le = r_escs.iter().filter(|e| e.exact_kstar.is_some()).count();
            let r_lbs: Vec<usize> = r_escs.iter().map(|e| e.kstar_lower_bound).collect();
            let r_stats = summarize_kstar(&r_lbs);
            control_arm_rows.push(ControlArmRow {
                ell: pc.cfg.ell,
                arm: "random_var_order".to_string(),
                draws: n_ctrl,
                refuted_at_k0: r_k0,
                refuted_le_kmax: r_le,
                mean_kstar_lb: r_stats.mean,
                max_kstar_lb: r_stats.max_val,
                analytic_semireg_dreg_k0: None,
                analytic_semireg_dreg_k3: None,
            });

            let s_escs: Vec<DrawEscalation> = null_by_cell[ci].drain(..).flatten().collect();
            let s_k0 = s_escs.iter().filter(|e| e.k0_refuted).count();
            let s_le = s_escs.iter().filter(|e| e.exact_kstar.is_some()).count();
            let s_lbs: Vec<usize> = s_escs.iter().map(|e| e.kstar_lower_bound).collect();
            let s_stats = summarize_kstar(&s_lbs);
            let nu = pc.cfg.n as usize;
            control_arm_rows.push(ControlArmRow {
                ell: pc.cfg.ell,
                arm: "semi_regular_null".to_string(),
                draws: n_ctrl,
                refuted_at_k0: s_k0,
                refuted_le_kmax: s_le,
                mean_kstar_lb: s_stats.mean,
                max_kstar_lb: s_stats.max_val,
                analytic_semireg_dreg_k0: boolean_semi_regular_dreg(pc.n_vars, nu, nu, 14),
                analytic_semireg_dreg_k3: boolean_semi_regular_dreg(pc.n_vars - 3, nu, nu, 14),
            });
        }
        all_escalations.extend(cell_escs);
    }

    // Aggregate per-ell summaries
    let msolve_total = msolve_rows.len();
    let msolve_agreed = msolve_rows.iter().filter(|r| r.agreed).count();
    let msolve_parity_rate = if msolve_total > 0 {
        (msolve_agreed as f64) / (msolve_total as f64)
    } else {
        0.0
    };
    let sat_witnesses_total: usize = sat_control_rows.iter().map(|r| r.solution_count).sum();
    let sat_witnesses_ok: usize = sat_control_rows.iter().map(|r| r.witnesses_verified).sum();
    let sat_false_unsat: usize = sat_control_rows
        .iter()
        .map(|r| r.sat_branches_false_refuted)
        .sum();
    let sat_branches_total: usize = sat_control_rows.iter().map(|r| r.sat_branches_tested).sum();

    let controls_all_passed = msolve_agreed == msolve_total
        && msolve_total > 0
        && sat_witnesses_ok == sat_witnesses_total
        && sat_false_unsat == 0
        && e8_frozen_repro_ok
        && l7_hist_repro_ok
        && all_escalations.iter().all(|e| !e.any_capped);

    let kappa_for = |ell: usize| -> usize {
        all_escalations
            .iter()
            .filter(|e| e.ell == ell)
            .map(|e| e.kstar_lower_bound)
            .max()
            .unwrap_or(0)
    };
    let kappa_4 = kappa_for(4);
    let kappa_5 = kappa_for(5);
    let kappa_6 = kappa_for(6);
    let kappa_7 = kappa_for(7);
    let kappa_8_lb = kappa_for(8);
    let e8_censored_gt3 = all_escalations
        .iter()
        .filter(|e| e.ell == 8 && e.exact_kstar.is_none())
        .count();
    let e8_total = all_escalations.iter().filter(|e| e.ell == 8).count();
    let e8_k0_failed = all_escalations
        .iter()
        .filter(|e| e.ell == 8 && !e.k0_refuted)
        .count();

    let s_lin_favoured = kappa_8_lb >= 3;
    let verdict = if !controls_all_passed {
        "INVALID_CONTROL_FAILURE"
    } else if s_lin_favoured {
        "S_LIN_LEAD_CLOSED"
    } else {
        "S_CONST_ALIVE_ABOVE_RHO"
    };

    let empirical_slope = ((kappa_8_lb.saturating_sub(kappa_6)) as f64) / 2.0;
    let model_rows = compute_ecc2k130_table(empirical_slope.max(1.0));

    let find_m4_w1 = |scen: &str, kap: Option<usize>| -> f64 {
        model_rows
            .iter()
            .find(|r| r.m == 4 && (r.w - 1.0).abs() < 1e-9 && r.scenario == scen && r.kappa == kap)
            .map(|r| r.vs_rho_bits)
            .unwrap_or(f64::NAN)
    };

    let m4_deg4_floor = find_m4_w1("degree_4_k0_floor_contradicted", None);
    let m4_deg5_base = find_m4_w1("degree_5_k0_baseline", None);
    let m4_sconst_k2 = find_m4_w1("S_const_k_eq_kappa", Some(2));
    let m4_slin_k1 = find_m4_w1("S_lin_k_eq_kappa_l_minus_6", Some(1));
    let m4_slin_k2 = find_m4_w1("S_lin_k_eq_kappa_l_minus_6", Some(2));
    let m4_slin_emp = find_m4_w1("S_lin_empirical_fit", None);

    let peak_rss_mib = read_vmhwm_mib();
    let total_wall_s = total_t0.elapsed().as_secs_f64();

    let json_text = serialize_results_json(
        verdict,
        controls_all_passed,
        s_lin_favoured,
        e8_frozen_repro_ok,
        l7_hist_repro_ok,
        k_max,
        total_wall_s,
        peak_rss_mib,
        msolve_total,
        msolve_agreed,
        msolve_parity_rate,
        sat_witnesses_total,
        sat_witnesses_ok,
        sat_branches_total,
        sat_false_unsat,
        &msolve_rows,
        &sat_control_rows,
        &all_escalations,
        &control_arm_rows,
        [kappa_4, kappa_5, kappa_6, kappa_7, kappa_8_lb],
        e8_censored_gt3,
        e8_total,
        e8_k0_failed,
        empirical_slope,
        m4_deg4_floor,
        m4_deg5_base,
        m4_sconst_k2,
        m4_slin_k1,
        m4_slin_k2,
        m4_slin_emp,
        &model_rows,
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).map_err(|e| format!("create_dir_all: {e}"))?;
    }
    fs::write(out_path, json_text).map_err(|e| format!("write {}: {e}", out_path.display()))?;

    println!(
        "BIN-HYBRID-GUESS-E8-20261225 complete: verdict={verdict} controls={controls_all_passed} \
         msolve={msolve_agreed}/{msolve_total} sat_false_unsat={sat_false_unsat}/{sat_branches_total} \
         kappa=[{kappa_4},{kappa_5},{kappa_6},{kappa_7},>={kappa_8_lb}] \
         e8_gt3={e8_censored_gt3}/{e8_total} wall={total_wall_s:.3}s peak_rss={peak_rss_mib:.1}MiB"
    );
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn serialize_results_json(
    verdict: &str,
    controls_all_passed: bool,
    s_lin_favoured: bool,
    e8_frozen_repro_ok: bool,
    l7_hist_repro_ok: bool,
    k_max: usize,
    total_wall_s: f64,
    peak_rss_mib: f64,
    msolve_total: usize,
    msolve_agreed: usize,
    msolve_parity_rate: f64,
    sat_witnesses_total: usize,
    sat_witnesses_ok: usize,
    sat_branches_total: usize,
    sat_false_unsat: usize,
    msolve_rows: &[MsolveCheckRow],
    sat_rows: &[PlantedSatControlRow],
    escalations: &[DrawEscalation],
    control_arms: &[ControlArmRow],
    kappas: [usize; 5],
    e8_censored_gt3: usize,
    e8_total: usize,
    e8_k0_failed: usize,
    empirical_slope: f64,
    m4_deg4_floor: f64,
    m4_deg5_base: f64,
    m4_sconst_k2: f64,
    m4_slin_k1: f64,
    m4_slin_k2: f64,
    m4_slin_emp: f64,
    model_rows: &[ModelRow],
) -> String {
    let mut s = String::with_capacity(64 * 1024);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"BIN-HYBRID-GUESS-E8-20261225\",\n");
    s.push_str("  \"lead_id\": \"LEAD-ICE-hybrid-guess-determine-l7\",\n");
    s.push_str(&format!("  \"verdict\": {},\n", escape_json_str(verdict)));
    s.push_str(&format!(
        "  \"controls_all_passed\": {controls_all_passed},\n"
    ));
    s.push_str("  \"transfers_to_prime_field_fp\": false,\n");
    s.push_str(&format!("  \"k_max\": {k_max},\n"));
    s.push_str(&format!("  \"total_wall_s\": {total_wall_s:.6},\n"));
    s.push_str(&format!("  \"peak_rss_mib\": {peak_rss_mib:.3},\n"));

    s.push_str("  \"decision\": {\n");
    s.push_str(&format!("    \"s_lin_favoured\": {s_lin_favoured},\n"));
    s.push_str(&format!("    \"kappa_4\": {},\n", kappas[0]));
    s.push_str(&format!("    \"kappa_5\": {},\n", kappas[1]));
    s.push_str(&format!("    \"kappa_6\": {},\n", kappas[2]));
    s.push_str(&format!("    \"kappa_7\": {},\n", kappas[3]));
    s.push_str(&format!("    \"kappa_8_lower_bound\": {},\n", kappas[4]));
    s.push_str(&format!("    \"e8_k0_failed\": {e8_k0_failed},\n"));
    s.push_str(&format!(
        "    \"e8_censored_gt_kmax\": {e8_censored_gt3},\n"
    ));
    s.push_str(&format!("    \"e8_total_unsat\": {e8_total},\n"));
    s.push_str(&format!(
        "    \"e8_frozen_repro_ok\": {e8_frozen_repro_ok},\n"
    ));
    s.push_str(&format!(
        "    \"l7_hist_repro_ok\": {l7_hist_repro_ok},\n"
    ));
    s.push_str(&format!(
        "    \"empirical_linear_slope_l6_to_l8\": {empirical_slope:.4}\n"
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel1\": {\n");
    s.push_str(&format!("    \"msolve_total\": {msolve_total},\n"));
    s.push_str(&format!("    \"msolve_agreed\": {msolve_agreed},\n"));
    s.push_str(&format!(
        "    \"msolve_parity_rate\": {msolve_parity_rate:.6},\n"
    ));
    s.push_str(&format!(
        "    \"sat_witnesses_total\": {sat_witnesses_total},\n"
    ));
    s.push_str(&format!(
        "    \"sat_witnesses_verified\": {sat_witnesses_ok},\n"
    ));
    s.push_str(&format!(
        "    \"sat_branches_tested\": {sat_branches_total},\n"
    ));
    s.push_str(&format!("    \"sat_false_unsat\": {sat_false_unsat},\n"));
    s.push_str("    \"msolve_checks\": [\n");
    for (i, r) in msolve_rows.iter().enumerate() {
        let comma = if i + 1 < msolve_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"draw_id\": {}, \"ell\": {}, \"expected_sat\": {}, \"rust_refutes_d4\": {}, \"msolve_unsat\": {}, \"msolve_max_deg\": {}, \"msolve_refutes_d4\": {}, \"agreed\": {}}}{comma}\n",
            escape_json_str(&r.draw_id),
            r.ell,
            r.expected_sat,
            r.rust_refutes_d4,
            r.msolve_unsat,
            r.msolve_max_deg,
            r.msolve_refutes_d4,
            r.agreed
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"planted_sat_controls\": [\n");
    for (i, r) in sat_rows.iter().enumerate() {
        let comma = if i + 1 < sat_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"draw_id\": {}, \"ell\": {}, \"solution_count\": {}, \"witnesses_verified\": {}, \"sat_branches_tested\": {}, \"sat_branches_false_refuted\": {}, \"empty_branches_tested\": {}, \"empty_branches_refuted\": {}}}{comma}\n",
            escape_json_str(&r.draw_id),
            r.ell,
            r.solution_count,
            r.witnesses_verified,
            r.sat_branches_tested,
            r.sat_branches_false_refuted,
            r.empty_branches_tested,
            r.empty_branches_refuted
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    s.push_str("  \"panel2\": {\n");
    s.push_str("    \"ladder_summary\": [\n");
    let ells = [4usize, 5, 6, 7, 8];
    for (ei, &ell) in ells.iter().enumerate() {
        let sub: Vec<&DrawEscalation> = escalations.iter().filter(|e| e.ell == ell).collect();
        let lbs: Vec<usize> = sub.iter().map(|e| e.kstar_lower_bound).collect();
        let st = summarize_kstar(&lbs);
        let n_val = sub.first().map(|e| e.n).unwrap_or(0);
        let nv = sub.first().map(|e| e.n_vars).unwrap_or(0);
        let k0_ref = sub.iter().filter(|e| e.k0_refuted).count();
        let resolved = sub.iter().filter(|e| e.exact_kstar.is_some()).count();
        let censored = sub.len() - resolved;
        let mean_ops = if sub.is_empty() {
            0.0
        } else {
            sub.iter().map(|e| e.total_word_ops as f64).sum::<f64>() / (sub.len() as f64)
        };
        let mac4 = macaulay_cols(nv as u64, 4);
        let mac5 = macaulay_cols(nv as u64, 5);
        let comma = if ei + 1 < ells.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"ell\": {ell}, \"n\": {n_val}, \"n_vars\": {nv}, \"draws\": {}, \"k0_refuted\": {k0_ref}, \"resolved_le_kmax\": {resolved}, \"censored_gt_kmax\": {censored}, \"kstar_lb_mean\": {:.4}, \"kstar_lb_median\": {:.4}, \"kstar_lb_max\": {}, \"kstar_lb_ci95_low\": {:.4}, \"kstar_lb_ci95_high\": {:.4}, \"mean_total_word_ops\": {:.1}, \"macaulay_cols_d4\": {mac4}, \"macaulay_cols_d5\": {mac5}}}{comma}\n",
            sub.len(),
            st.mean,
            st.median,
            st.max_val,
            st.ci95_low,
            st.ci95_high,
            mean_ops
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"draws\": [\n");
    for (i, d) in escalations.iter().enumerate() {
        let comma = if i + 1 < escalations.len() { "," } else { "" };
        let ek = match d.exact_kstar {
            Some(k) => k.to_string(),
            None => "null".to_string(),
        };
        let k4r = match d.k4_b0_refuted {
            Some(b) => b.to_string(),
            None => "null".to_string(),
        };
        let k4o = match d.k4_b0_word_ops {
            Some(o) => o.to_string(),
            None => "null".to_string(),
        };
        let cr = match d.cost_ratio_vs_d5_e3 {
            Some(r) => format!("{r:.6}"),
            None => "null".to_string(),
        };
        s.push_str(&format!(
            "      {{\"draw_id\": {}, \"source\": {}, \"n\": {}, \"ell\": {}, \"n_vars\": {}, \"k0_refuted\": {}, \"k0_word_ops\": {}, \"exact_kstar\": {ek}, \"kstar_lower_bound\": {}, \"k4_b0_refuted\": {k4r}, \"k4_b0_word_ops\": {k4o}, \"branches_tested\": {}, \"kstar_branch_word_ops\": {}, \"total_word_ops\": {}, \"peak_cols\": {}, \"peak_rows\": {}, \"wall_s\": {:.4}, \"capped\": {}, \"cost_ratio_vs_d5_e3\": {cr}}}{comma}\n",
            escape_json_str(&d.draw_id),
            escape_json_str(&d.source),
            d.n,
            d.ell,
            d.n_vars,
            d.k0_refuted,
            d.k0_word_ops,
            d.kstar_lower_bound,
            d.branches_tested,
            d.kstar_branch_word_ops,
            d.total_word_ops,
            d.peak_cols,
            d.peak_rows,
            d.wall_s,
            d.any_capped
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"controls\": [\n");
    for (i, c) in control_arms.iter().enumerate() {
        let comma = if i + 1 < control_arms.len() { "," } else { "" };
        let d0 = match c.analytic_semireg_dreg_k0 {
            Some(v) => v.to_string(),
            None => "null".to_string(),
        };
        let d3 = match c.analytic_semireg_dreg_k3 {
            Some(v) => v.to_string(),
            None => "null".to_string(),
        };
        s.push_str(&format!(
            "      {{\"ell\": {}, \"arm\": {}, \"draws\": {}, \"refuted_at_k0\": {}, \"refuted_le_kmax\": {}, \"mean_kstar_lb\": {:.4}, \"max_kstar_lb\": {}, \"analytic_semireg_dreg_k0\": {d0}, \"analytic_semireg_dreg_k3\": {d3}}}{comma}\n",
            c.ell,
            escape_json_str(&c.arm),
            c.draws,
            c.refuted_at_k0,
            c.refuted_le_kmax,
            c.mean_kstar_lb,
            c.max_kstar_lb
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    s.push_str("  \"panel3\": {\n");
    s.push_str(&format!("    \"n_field\": {N_FIELD_ECC2K130},\n"));
    s.push_str(&format!("    \"rho_log2\": {RHO_LOG2_ECC2K130:.2},\n"));
    s.push_str(&format!(
        "    \"ecc2k130_m4_deg4_floor_bits_over_rho\": {m4_deg4_floor:.4},\n"
    ));
    s.push_str(&format!(
        "    \"ecc2k130_m4_deg5_bits_over_rho\": {m4_deg5_base:.4},\n"
    ));
    s.push_str(&format!(
        "    \"ecc2k130_m4_sconst_k2_bits_over_rho\": {m4_sconst_k2:.4},\n"
    ));
    s.push_str(&format!(
        "    \"ecc2k130_m4_slin_k1_bits_over_rho\": {m4_slin_k1:.4},\n"
    ));
    s.push_str(&format!(
        "    \"ecc2k130_m4_slin_k2_bits_over_rho\": {m4_slin_k2:.4},\n"
    ));
    s.push_str(&format!(
        "    \"ecc2k130_m4_slin_bits_over_rho\": {m4_slin_emp:.4},\n"
    ));
    s.push_str(&format!(
        "    \"breakeven_k_vs_deg5_m4_l34_w1\": {},\n",
        breakeven_k_vs_deg5(34, 1.0)
    ));
    s.push_str(&format!(
        "    \"breakeven_k_vs_deg5_m4_l34_w2\": {},\n",
        breakeven_k_vs_deg5(34, 2.0)
    ));
    s.push_str("    \"transfers_to_prime_field_fp\": false,\n");
    s.push_str("    \"prime_field_non_transfer_reason\": \"Weil descent exploits composite extension F_{2^n}/F_2 with F_2-linear Frobenius squaring and Boolean quotient x^2 = x; prime fields F_p have extension degree [F_p : F_p] = 1 with no proper subfield descent and no low-degree Boolean field equations.\",\n");
    s.push_str("    \"cost_table\": [\n");
    for (i, r) in model_rows.iter().enumerate() {
        let comma = if i + 1 < model_rows.len() { "," } else { "" };
        let kap = match r.kappa {
            Some(k) => k.to_string(),
            None => "null".to_string(),
        };
        s.push_str(&format!(
            "      {{\"m\": {}, \"scenario\": {}, \"kappa\": {kap}, \"w\": {:.1}, \"best_l\": {}, \"k_at_best_l\": {}, \"total_log2\": {:.4}, \"vs_rho_bits\": {:.4}}}{comma}\n",
            r.m,
            escape_json_str(&r.scenario),
            r.w,
            r.best_l,
            r.k_at_best_l,
            r.total_log2,
            r.vs_rho_bits
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  }\n");
    s.push_str("}\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_irreducible_polys_match_crypto() {
        assert_eq!(
            gf2m::find_irreducible_sparse(10),
            Some((1 << 10) | (1 << 3) | 1)
        );
        assert_eq!(
            gf2m::find_irreducible_sparse(13),
            Some((1 << 13) | (1 << 4) | (1 << 3) | (1 << 1) | 1)
        );
        assert_eq!(
            gf2m::find_irreducible_sparse(16),
            Some((1 << 16) | (1 << 5) | (1 << 3) | (1 << 1) | 1)
        );
        assert_eq!(
            gf2m::find_irreducible_sparse(19),
            Some((1 << 19) | (1 << 5) | (1 << 2) | (1 << 1) | 1)
        );
        assert_eq!(
            gf2m::find_irreducible_sparse(22),
            Some((1 << 22) | (1 << 1) | 1)
        );
    }

    #[test]
    fn test_gf2m_inv_and_quadratic_solver() {
        let gf = Gf2m::new(13);
        for a in [1u64, 2, 7, 131, 4095, 7919] {
            let inv = gf.inv(a);
            assert_eq!(gf.mul(a, inv), 1);
        }
        let r1 = 313u64;
        let r2 = 2741u64;
        let mut roots = gf.solve_quadratic(1, r1 ^ r2, gf.mul(r1, r2));
        roots.sort_unstable();
        assert_eq!(roots, vec![r1, r2]);
    }

    #[test]
    fn test_frozen_e8_sat_draw1_exact_6_solutions() {
        let gf = Gf2m::new(22);
        let basis = vec![
            334153, 3451135, 2819091, 4181276, 2795240, 632367, 4107881, 3479999,
        ];
        let x_r = 2765832;
        let sols = enumerate_m3_solutions(&gf, &basis, x_r);
        assert_eq!(sols.len(), 6);
        let sys = build_chained_m3_system(&gf, &basis, x_r);
        assert_eq!(sys.len(), 44);
        for sol in sols {
            for eq in &sys {
                assert!(!eq.eval(sol), "solution must satisfy every Boolean equation");
            }
        }
    }

    #[test]
    fn test_f4_boolean_refutation_soundness_and_x12_symmetry() {
        let gf = Gf2m::new(10);
        let (unsat, sat) = sample_draws(&gf, 4, 2, 2, 0x1234_5678, "unit");
        for u in &unsat {
            let sys = build_chained_m3_system(&gf, &u.basis, u.x_r);
            let res = f4_refutes_at_degree(&sys, &[], 4, 2);
            assert!(res.refuted && !res.capped, "l=4 UNSAT must refute at deg <= 4");
            // Verify x_1 <-> x_2 branch symmetry at k = 2 under R1 = [3, 7]
            let r01 = f4_refutes_at_degree(&sys, &[(3, false), (7, true)], 4, 2);
            let r10 = f4_refutes_at_degree(&sys, &[(3, true), (7, false)], 4, 2);
            assert_eq!(r01.refuted, r10.refuted);
        }
        for s in &sat {
            let sys = build_chained_m3_system(&gf, &s.basis, s.x_r);
            let res = f4_refutes_at_degree(&sys, &[], 4, 2);
            assert!(!res.refuted, "SAT system must never refute");
        }
    }

    #[test]
    fn test_ecc2k130_model_matches_historical_table() {
        let rows = compute_ecc2k130_table(2.0);
        let get = |scen: &str, kap: Option<usize>| -> f64 {
            rows.iter()
                .find(|r| {
                    r.m == 4 && (r.w - 1.0).abs() < 1e-9 && r.scenario == scen && r.kappa == kap
                })
                .unwrap()
                .vs_rho_bits
        };
        assert!((get("degree_4_k0_floor_contradicted", None) - 7.62).abs() < 0.02);
        assert!((get("degree_5_k0_baseline", None) - 10.32).abs() < 0.02);
        assert!((get("S_const_k_eq_kappa", Some(2)) - 8.43).abs() < 0.02);
        assert!((get("S_lin_k_eq_kappa_l_minus_6", Some(1)) - 30.72).abs() < 0.02);
        assert!((get("S_lin_k_eq_kappa_l_minus_6", Some(2)) - 58.27).abs() < 0.02);
        assert_eq!(macaulay_cols(46, 4), 179_447);
        assert_eq!(macaulay_cols(43, 4), 136_698);
        assert_eq!(macaulay_cols(42, 4), 124_314);
        assert_eq!(macaulay_cols(40, 4), 102_091);
    }

    #[test]
    fn test_semi_regular_hilbert_dreg() {
        assert_eq!(boolean_semi_regular_dreg(46, 22, 22, 14), Some(10));
        let d3 = boolean_semi_regular_dreg(43, 22, 22, 14).unwrap();
        assert!(d3 > 4 && d3 <= 10);
    }
}
