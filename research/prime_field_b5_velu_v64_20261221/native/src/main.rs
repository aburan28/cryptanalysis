#![forbid(unsafe_code)]
//! Standalone zero-dependency Rust harness for experiment `B5-A5-VELU-V64-AND-CHAINED-XDBL-20261221`.
//!
//! Subcommands:
//!   - `sanity-gate`: runs independent `SEEDS.json` SHA-256 verification and `2^k` (`k=1..6`) Velu/xDBL/flat bijection gates.
//!   - `run-arm1 --out <json_path>`: executes the full 1,400-run matched 5-presentation `msolve -v 2 -t 1` sweep
//!     plus parametrization ideal-degree cross-check and A/A replicate check.
//!   - `run-arm2 --out <json_path>`: executes the full `A5` `ENC-0.2` DP bit-weight sweep (`w in {0, 2, 4, 6}`)
//!     across 20-, 22-, and 24-bit prime-order curves vs matched DP Pollard rho (96 paired blind ECDLP solves + A/A control).
//!   - `run-all --out-dir <dir>`: runs `sanity-gate`, `run-arm1`, and `run-arm2`, writing `results-summary.json`.
//!   - `otto-seed --mode <arm1|arm2> --arm <arm_name> --seed <u64>`: deterministic single-seed runner for Otto lab verification.

pub mod arm2;
pub mod curve;
pub mod fp;
pub mod msolve;
pub mod presentations;
pub mod sha256;
pub mod wiedemann;

use std::path::{Path, PathBuf};
use std::time::Instant;

use arm2::{solve_enc02_velu_dp, solve_matched_dp_pollard_rho, ARM2_PANEL};
use curve::{Curve, Point, VeluTower};
use fp::FpCounter;
use msolve::{ols_slope, resolve_msolve_bin, run_msolve_system};
use presentations::{
    build_presentation_system, build_squaring_coset, exact_oracle_closure_count, PresentationKind,
};
use sha256::{
    hex_encode, root_bytes, stream_digest, stream_seed_u64, SplitMix64, EXPECTED_ROOT_HEX,
};

#[derive(Debug, Clone, Copy)]
pub struct Arm1Instance {
    pub id: &'static str,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub x0: u64,
    pub omega64: u64,
    pub sq_alpha: u64,
    pub ck_3: u64,
    pub ck_4: u64,
    pub ck_5: u64,
    pub ck_6: u64,
}

impl Arm1Instance {
    pub fn ck_for(self, k: usize) -> u64 {
        match k {
            3 => self.ck_3,
            4 => self.ck_4,
            5 => self.ck_5,
            6 => self.ck_6,
            _ => panic!("unsupported k={}", k),
        }
    }
}

pub const ARM1_PANEL: [Arm1Instance; 2] = [
    Arm1Instance {
        id: "V1_131713",
        p: 131713,
        a: 6,
        b: 131706,
        x0: 1,
        omega64: 19350,
        sq_alpha: 1,
        ck_3: 7645,
        ck_4: 73331,
        ck_5: 9307,
        ck_6: 55728,
    },
    Arm1Instance {
        id: "V2_65537",
        p: 65537,
        a: 61594,
        b: 34758,
        x0: 50275,
        omega64: 8224,
        sq_alpha: 3,
        ck_3: 20083,
        ck_4: 46029,
        ck_5: 19889,
        ck_6: 49902,
    },
];

pub fn verify_all_sanity_gates() -> Result<(), String> {
    let root_hex = hex_encode(&root_bytes());
    if root_hex != EXPECTED_ROOT_HEX {
        return Err(format!(
            "root SHA-256 mismatch: got {}, expected {}",
            root_hex, EXPECTED_ROOT_HEX
        ));
    }
    let expected_streams = [
        (
            "arm1_planted",
            "8a72df6980cbaf5860d46b965f1797a3ce469faa1edcf6f917c9766a31795846",
        ),
        (
            "arm1_random_unsat",
            "f54ab474f45ea15f2deab79bfe71fef52af5e0c703184ac28cff85d273f357bd",
        ),
        (
            "arm1_random_base",
            "332e54034194742cbd56c99294b4bf0683b2f278c70a20b2fc5b36ce9e9b557d",
        ),
        (
            "arm1_aa_replay",
            "d1663700fe2e7acb7b55c1deb01f71f8c7649b56813610246c5040aee590a155",
        ),
        (
            "arm2_dlp_targets",
            "74c36d9f4ec6b5b8433b37de41a4a054181b616ad042f737176cd104ffc39656",
        ),
        (
            "arm2_walk_salt",
            "1379630be7f4f1a02b4730cfd8d2989caa98cf83c35babc3afed1a353dc2da87",
        ),
        (
            "arm2_aa_walk_salt",
            "349721653e389e3a1260577c917bc24ab52e970677497969658731688dcbd323",
        ),
    ];
    for (name, exp_hex) in expected_streams {
        let got = hex_encode(&stream_digest(name));
        if got != exp_hex {
            return Err(format!("stream {} digest mismatch: {}", name, got));
        }
    }

    // Verify Arm 1 curves across k = 3, 4, 5, 6 exhaustively over all x in F_p!
    for inst in ARM1_PANEL {
        let curve = Curve::new(inst.p, inst.a, inst.b);
        let tower = VeluTower::build(curve, inst.x0, 6);
        let mut c = FpCounter::default();
        for k in [3usize, 4, 5, 6] {
            let ck = inst.ck_for(k);
            let v = tower.verify_coset_bijection_gate(k, ck)?;
            for &vx in &v {
                if curve.lift_x(vx, &mut c).is_none() {
                    return Err(format!(
                        "{}: k={} coset element {} is off-curve",
                        inst.id, k, vx
                    ));
                }
            }
            let (_, sq_pts) = build_squaring_coset(curve, inst.omega64, inst.sq_alpha, k);
            if sq_pts.len() < 4 {
                return Err(format!("{}: k={} squaring coset < 4 on-curve pts", inst.id, k));
            }
        }
    }

    // Verify Arm 2 target prime-order curves and 6-step Velu auxiliary curves!
    for inst in ARM2_PANEL {
        let target_curve = Curve::new(inst.p, inst.target_a, inst.target_b);
        if !target_curve.is_ordinary_nonspecial() {
            return Err(format!("{}: target curve not ordinary non-special", inst.id));
        }
        let g = Point::Affine(inst.generator.0, inst.generator.1);
        let mut c = FpCounter::default();
        if !target_curve.is_on_curve(g) {
            return Err(format!("{}: generator off curve", inst.id));
        }
        if target_curve.scalar_mul(inst.r, g, &mut c) != Point::Infinity {
            return Err(format!("{}: [r]G != O", inst.id));
        }
        let aux_curve = Curve::new(inst.p, inst.aux_a, inst.aux_b);
        let aux_tower = VeluTower::build(aux_curve, inst.aux_x0, inst.velu_k);
        let v = aux_tower.verify_coset_bijection_gate(inst.velu_k, inst.aux_c6)?;
        let on_tgt = v
            .iter()
            .filter(|&&vx| target_curve.lift_x(vx, &mut c).is_some())
            .count();
        if on_tgt != inst.expected_fb_size {
            return Err(format!(
                "{}: expected fb_size {}, got {}",
                inst.id, inst.expected_fb_size, on_tgt
            ));
        }
    }
    Ok(())
}

fn median_u64(vals: &[u64]) -> u64 {
    assert!(!vals.is_empty());
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn median_u32(vals: &[u32]) -> u32 {
    assert!(!vals.is_empty());
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn median_f64(vals: &[f64]) -> f64 {
    assert!(!vals.is_empty());
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    s[s.len() / 2]
}

#[derive(Debug, Clone)]
pub struct Arm1CellSummary {
    pub prime_id: &'static str,
    pub p: u64,
    pub semaev: &'static str, // "S_3" or "S_4"
    pub arity_m: usize,
    pub k: usize,
    pub v_size: usize,
    pub presentation: &'static str,
    pub num_planted: usize,
    pub num_random: usize,
    pub completed_ok: usize,
    pub timeouts: usize,
    pub sat_bijection_matches: usize,
    pub d_wall_planted_med: u32,
    pub d_wall_random_med: u32,
    pub max_cols_planted_med: u64,
    pub max_cols_random_med: u64,
    pub max_cols_all_med: u64,
    pub msolve_wall_s_med: f64,
    pub msolve_wall_s_total: f64,
    pub build_fp_ops_med: u64,
    pub est_f4_row_col_ops_med: u64,
}

#[derive(Debug, Clone)]
pub struct Arm1SlopeSummary {
    pub prime_id: &'static str,
    pub p: u64,
    pub semaev: &'static str,
    pub presentation: &'static str,
    pub slope_log2_cols_per_k: f64,
}

pub fn run_arm1_full(workdir: &Path, targets_per_kind: usize) -> String {
    let msolve_bin = resolve_msolve_bin();
    let t_start = Instant::now();
    let mut cell_summaries: Vec<Arm1CellSummary> = Vec::new();
    let mut total_velu_flat_xdbl_pairs = 0usize;
    let mut exact_velu_flat_xdbl_agreements = 0usize;
    let mut param_crosschecks = 0usize;
    let mut param_crosscheck_agreements = 0usize;

    for (p_idx, inst) in ARM1_PANEL.iter().enumerate() {
        let curve = Curve::new(inst.p, inst.a, inst.b);
        let tower = VeluTower::build(curve, inst.x0, 6);
        let mut dummy_c = FpCounter::default();

        // Collect all on-curve abscissae once for fast random_base & random_unsat drawing.
        let mut all_on_curve_pts: Vec<Point> = Vec::new();
        let mut all_on_curve_xs: Vec<u64> = Vec::new();
        for x in 0..inst.p {
            if let Some(pt) = curve.lift_x(x, &mut dummy_c) {
                all_on_curve_pts.push(pt);
                all_on_curve_xs.push(x);
            }
        }

        for &(semaev_name, arity_m, ks) in &[
            ("S_3", 2usize, &[3usize, 4, 5, 6][..]),
            ("S_4", 3usize, &[3usize, 4, 5][..]),
        ] {
            for &k in ks {
                let v_size = 1usize << k;
                let ck = inst.ck_for(k);
                let velu_coset = tower
                    .verify_coset_bijection_gate(k, ck)
                    .expect("Velu coset verified");
                let velu_pts: Vec<Point> = velu_coset
                    .iter()
                    .map(|&vx| curve.lift_x(vx, &mut dummy_c).expect("on-curve"))
                    .collect();

                let (sq_coset, sq_pts) =
                    build_squaring_coset(curve, inst.omega64, inst.sq_alpha, k);

                let domain = ((p_idx as u64) << 16) ^ ((arity_m as u64) << 8) ^ (k as u64);
                let mut rng_rand_base = SplitMix64::new(stream_seed_u64("arm1_random_base", domain));
                let mut pool = all_on_curve_xs.clone();
                rng_rand_base.shuffle(&mut pool);
                let mut rand_coset: Vec<u64> = pool[..v_size].to_vec();
                rand_coset.sort_unstable();
                let rand_pts: Vec<Point> = rand_coset
                    .iter()
                    .map(|&vx| curve.lift_x(vx, &mut dummy_c).expect("on-curve"))
                    .collect();

                // Draw `targets_per_kind` planted SAT targets per base family:
                // velu_chain, xdbl_chain, and flat_kernel_poly share the EXACT SAME planted targets!
                let mut rng_planted = SplitMix64::new(stream_seed_u64("arm1_planted", domain));
                let draw_planted =
                    |pts: &[Point], base_xs: &[u64], rng: &mut SplitMix64| -> Vec<u64> {
                        let mut targets = Vec::with_capacity(targets_per_kind);
                        let mut c = FpCounter::default();
                        while targets.len() < targets_per_kind {
                            let mut sum = Point::Infinity;
                            for _ in 0..arity_m {
                                let idx = rng.next_bounded(pts.len() as u64) as usize;
                                let pt = pts[idx];
                                let signed = if rng.next_bounded(2) == 0 {
                                    pt
                                } else {
                                    curve.neg(pt, &mut c)
                                };
                                sum = curve.add(sum, signed, &mut c);
                            }
                            if let Point::Affine(xr, _) = sum {
                                let (sat, _) =
                                    exact_oracle_closure_count(curve, arity_m, base_xs, xr, &mut c);
                                if sat {
                                    targets.push(xr);
                                }
                            }
                        }
                        targets
                    };

                let planted_velu = draw_planted(&velu_pts, &velu_coset, &mut rng_planted);
                let planted_sq = draw_planted(&sq_pts, &sq_coset, &mut rng_planted);
                let planted_rand = draw_planted(&rand_pts, &rand_coset, &mut rng_planted);

                // Draw `targets_per_kind` uniform random UNSAT targets shared IDENTICALLY across all 5 presentations!
                let mut rng_unsat = SplitMix64::new(stream_seed_u64("arm1_random_unsat", domain));
                let mut shared_unsat_targets = Vec::with_capacity(targets_per_kind);
                while shared_unsat_targets.len() < targets_per_kind {
                    let cand_x =
                        all_on_curve_xs[rng_unsat.next_bounded(all_on_curve_xs.len() as u64) as usize];
                    let (sat_v, _) =
                        exact_oracle_closure_count(curve, arity_m, &velu_coset, cand_x, &mut dummy_c);
                    let (sat_sq, _) =
                        exact_oracle_closure_count(curve, arity_m, &sq_coset, cand_x, &mut dummy_c);
                    let (sat_r, _) =
                        exact_oracle_closure_count(curve, arity_m, &rand_coset, cand_x, &mut dummy_c);
                    if !sat_v && !sat_sq && !sat_r {
                        shared_unsat_targets.push(cand_x);
                    }
                }

                // Store per-target SAT/UNSAT verdicts for the 3 exact-coset presentations (`velu_chain`, `xdbl_chain`, `flat_kernel_poly`)
                let mut velu_sat_vec: Vec<Option<bool>> = Vec::new();
                let mut xdbl_sat_vec: Vec<Option<bool>> = Vec::new();
                let mut flat_sat_vec: Vec<Option<bool>> = Vec::new();

                for kind in PresentationKind::ALL {
                    let (planted_xs, base_xs): (&[u64], &[u64]) = match kind {
                        PresentationKind::VeluChain
                        | PresentationKind::XdblChain
                        | PresentationKind::FlatKernelPoly => (&planted_velu, &velu_coset),
                        PresentationKind::SquaringChain => (&planted_sq, &sq_coset),
                        PresentationKind::RandomSplitPoly => (&planted_rand, &rand_coset),
                    };

                    let mut completed_ok = 0usize;
                    let mut timeouts = 0usize;
                    let mut sat_matches = 0usize;
                    let mut d_planted = Vec::new();
                    let mut d_random = Vec::new();
                    let mut cols_planted = Vec::new();
                    let mut cols_random = Vec::new();
                    let mut cols_all = Vec::new();
                    let mut walls = Vec::new();
                    let mut build_ops = Vec::new();
                    let mut est_f4_ops = Vec::new();
                    let mut this_arm_sats = Vec::new();

                    for (is_planted, targets) in
                        [(true, planted_xs), (false, shared_unsat_targets.as_slice())]
                    {
                        for (t_idx, &xr) in targets.iter().enumerate() {
                            let mut b_cnt = FpCounter::default();
                            let sys = build_presentation_system(
                                kind,
                                &tower,
                                arity_m,
                                k,
                                ck,
                                inst.sq_alpha,
                                &velu_coset,
                                &rand_coset,
                                xr,
                                &mut b_cnt,
                            );
                            let input_ms = sys.to_msolve_input();
                            let stem = format!(
                                "{}_{}_k{}_{}_{}_{}",
                                inst.id,
                                semaev_name,
                                k,
                                kind.slug(),
                                if is_planted { "sat" } else { "unsat" },
                                t_idx
                            );
                            let res = run_msolve_system(
                                &msolve_bin,
                                &input_ms,
                                &sys.var_names,
                                workdir,
                                &stem,
                                true,
                                60,
                                3_500_000,
                            )
                            .expect("msolve execution");

                            build_ops.push(b_cnt.priced_mul_equiv(inst.p));
                            walls.push(res.msolve_elapsed_s);
                            est_f4_ops.push(res.est_f4_row_col_ops);

                            if res.status == "ok" {
                                completed_ok += 1;
                            } else if res.status == "timeout" {
                                timeouts += 1;
                            }
                            if res.f4_complete || res.status == "ok" {
                                if is_planted {
                                    d_planted.push(res.d_wall);
                                    cols_planted.push(res.max_f4_cols);
                                } else {
                                    d_random.push(res.d_wall);
                                    cols_random.push(res.max_f4_cols);
                                }
                                cols_all.push(res.max_f4_cols);
                            }
                            if res.is_sat == Some(is_planted) {
                                sat_matches += 1;
                            }
                            this_arm_sats.push(res.is_sat);

                            // Parametrization `degree of ideal` cross-check on first planted target for S_3 (all k) and S_4 (k <= 4)
                            if is_planted && t_idx == 0 && (arity_m == 2 || k <= 4) {
                                let (_, oracle_deg) = exact_oracle_closure_count(
                                    curve,
                                    arity_m,
                                    base_xs,
                                    xr,
                                    &mut dummy_c,
                                );
                                let pres = run_msolve_system(
                                    &msolve_bin,
                                    &input_ms,
                                    &sys.var_names,
                                    workdir,
                                    &format!("{}_param", stem),
                                    false,
                                    60,
                                    3_500_000,
                                )
                                .expect("msolve param cross-check");
                                if let Some(mdeg) = pres.degree_of_ideal {
                                    param_crosschecks += 1;
                                    if mdeg == oracle_deg {
                                        param_crosscheck_agreements += 1;
                                    }
                                }
                            }
                        }
                    }

                    match kind {
                        PresentationKind::VeluChain => velu_sat_vec = this_arm_sats,
                        PresentationKind::XdblChain => xdbl_sat_vec = this_arm_sats,
                        PresentationKind::FlatKernelPoly => flat_sat_vec = this_arm_sats,
                        _ => {}
                    }

                    cell_summaries.push(Arm1CellSummary {
                        prime_id: inst.id,
                        p: inst.p,
                        semaev: semaev_name,
                        arity_m,
                        k,
                        v_size,
                        presentation: kind.slug(),
                        num_planted: targets_per_kind,
                        num_random: targets_per_kind,
                        completed_ok,
                        timeouts,
                        sat_bijection_matches: sat_matches,
                        d_wall_planted_med: if d_planted.is_empty() {
                            0
                        } else {
                            median_u32(&d_planted)
                        },
                        d_wall_random_med: if d_random.is_empty() {
                            0
                        } else {
                            median_u32(&d_random)
                        },
                        max_cols_planted_med: if cols_planted.is_empty() {
                            0
                        } else {
                            median_u64(&cols_planted)
                        },
                        max_cols_random_med: if cols_random.is_empty() {
                            0
                        } else {
                            median_u64(&cols_random)
                        },
                        max_cols_all_med: if cols_all.is_empty() {
                            0
                        } else {
                            median_u64(&cols_all)
                        },
                        msolve_wall_s_med: median_f64(&walls),
                        msolve_wall_s_total: walls.iter().sum(),
                        build_fp_ops_med: median_u64(&build_ops),
                        est_f4_row_col_ops_med: median_u64(&est_f4_ops),
                    });
                }

                for idx in 0..(2 * targets_per_kind) {
                    let expected = Some(idx < targets_per_kind);
                    total_velu_flat_xdbl_pairs += 1;
                    if velu_sat_vec[idx] == expected
                        && flat_sat_vec[idx] == expected
                        && xdbl_sat_vec[idx] == expected
                    {
                        exact_velu_flat_xdbl_agreements += 1;
                    }
                }
            }
        }
    }

    // Compute OLS log2-column growth slopes vs k for every (prime, semaev, presentation)!
    let mut slopes: Vec<Arm1SlopeSummary> = Vec::new();
    for inst in ARM1_PANEL {
        for semaev_name in ["S_3", "S_4"] {
            for kind in PresentationKind::ALL {
                let rows: Vec<&Arm1CellSummary> = cell_summaries
                    .iter()
                    .filter(|r| {
                        r.prime_id == inst.id
                            && r.semaev == semaev_name
                            && r.presentation == kind.slug()
                            && r.max_cols_all_med > 0
                    })
                    .collect();
                let xs: Vec<f64> = rows.iter().map(|r| r.k as f64).collect();
                let ys: Vec<f64> = rows
                    .iter()
                    .map(|r| (r.max_cols_all_med as f64).log2())
                    .collect();
                let slope = if xs.len() >= 2 {
                    ols_slope(&xs, &ys)
                } else {
                    0.0
                };
                slopes.push(Arm1SlopeSummary {
                    prime_id: inst.id,
                    p: inst.p,
                    semaev: semaev_name,
                    presentation: kind.slug(),
                    slope_log2_cols_per_k: slope,
                });
            }
        }
    }

    // Evaluate F1_F4_SLOPE falsifier: does velu_chain or xdbl_chain achieve > 15% lower log2-col slope
    // than BOTH random_split_poly and squaring_chain on BOTH S_3 and S_4 across both primes?
    let lookup_slope = |pid: &str, sem: &str, pres: &str| -> f64 {
        slopes
            .iter()
            .find(|s| s.prime_id == pid && s.semaev == sem && s.presentation == pres)
            .map(|s| s.slope_log2_cols_per_k)
            .unwrap_or(f64::INFINITY)
    };
    let mut f1_velu_passes_all = true;
    let mut f1_xdbl_passes_all = true;
    for inst in ARM1_PANEL {
        for sem in ["S_3", "S_4"] {
            let s_velu = lookup_slope(inst.id, sem, "velu_chain");
            let s_xdbl = lookup_slope(inst.id, sem, "xdbl_chain");
            let s_rand = lookup_slope(inst.id, sem, "random_split_poly");
            let s_sq = lookup_slope(inst.id, sem, "squaring_chain");
            let thresh = 0.85 * s_rand.min(s_sq);
            if s_velu >= thresh || s_velu.is_nan() {
                f1_velu_passes_all = false;
            }
            if s_xdbl >= thresh || s_xdbl.is_nan() {
                f1_xdbl_passes_all = false;
            }
        }
    }
    let f1_falsifier_fired = f1_velu_passes_all || f1_xdbl_passes_all;
    let elapsed_total = t_start.elapsed().as_secs_f64();

    // Render structured JSON summary
    let mut j = String::new();
    j.push_str("{\n");
    j.push_str(&format!(
        "  \"arm\": \"arm1_f4_wall_5presentations\",\n  \"targets_per_kind\": {},\n  \"total_msolve_runs\": {},\n  \"elapsed_total_s\": {:.4},\n",
        targets_per_kind,
        cell_summaries.len() * 2 * targets_per_kind,
        elapsed_total
    ));
    j.push_str(&format!(
        "  \"velu_xdbl_flat_bijection_pairs\": {},\n  \"velu_xdbl_flat_bijection_agreements\": {},\n  \"param_ideal_degree_crosschecks\": {},\n  \"param_ideal_degree_agreements\": {},\n  \"f1_falsifier_fired\": {},\n",
        total_velu_flat_xdbl_pairs,
        exact_velu_flat_xdbl_agreements,
        param_crosschecks,
        param_crosscheck_agreements,
        f1_falsifier_fired
    ));
    j.push_str("  \"slopes\": [\n");
    for (idx, s) in slopes.iter().enumerate() {
        let comma = if idx + 1 < slopes.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"prime_id\": \"{}\", \"p\": {}, \"semaev\": \"{}\", \"presentation\": \"{}\", \"slope_log2_cols_per_k\": {:.6}}}{}\n",
            s.prime_id, s.p, s.semaev, s.presentation, s.slope_log2_cols_per_k, comma
        ));
    }
    j.push_str("  ],\n  \"cells\": [\n");
    for (idx, c) in cell_summaries.iter().enumerate() {
        let comma = if idx + 1 < cell_summaries.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"prime_id\": \"{}\", \"p\": {}, \"semaev\": \"{}\", \"arity_m\": {}, \"k\": {}, \"v_size\": {}, \"presentation\": \"{}\", \"completed_ok\": {}, \"timeouts\": {}, \"sat_bijection_matches\": {}, \"d_wall_planted_med\": {}, \"d_wall_random_med\": {}, \"max_cols_planted_med\": {}, \"max_cols_random_med\": {}, \"max_cols_all_med\": {}, \"msolve_wall_s_med\": {:.5}, \"msolve_wall_s_total\": {:.5}, \"build_fp_ops_med\": {}, \"est_f4_row_col_ops_med\": {}}}{}\n",
            c.prime_id,
            c.p,
            c.semaev,
            c.arity_m,
            c.k,
            c.v_size,
            c.presentation,
            c.completed_ok,
            c.timeouts,
            c.sat_bijection_matches,
            c.d_wall_planted_med,
            c.d_wall_random_med,
            c.max_cols_planted_med,
            c.max_cols_random_med,
            c.max_cols_all_med,
            c.msolve_wall_s_med,
            c.msolve_wall_s_total,
            c.build_fp_ops_med,
            c.est_f4_row_col_ops_med,
            comma
        ));
    }
    j.push_str("  ]\n}\n");
    j
}

pub fn run_arm2_full(num_targets_per_curve: usize) -> String {
    let t_start = Instant::now();
    let weights = [0u32, 2, 4, 6];
    let walk_salt_primary = stream_seed_u64("arm2_walk_salt", 0);
    let walk_salt_aa = stream_seed_u64("arm2_aa_walk_salt", 0);

    let mut cell_jsons: Vec<String> = Vec::new();
    let mut total_solves = 0usize;
    let mut verified_solves = 0usize;
    let mut min_ratio = f64::INFINITY;
    let mut max_ratio = 0.0f64;
    let mut f2_sub_rho_fired = false;

    for (c_idx, inst) in ARM2_PANEL.iter().enumerate() {
        let curve = Curve::new(inst.p, inst.target_a, inst.target_b);
        let g = Point::Affine(inst.generator.0, inst.generator.1);
        let mut target_rng = SplitMix64::new(stream_seed_u64("arm2_dlp_targets", c_idx as u64));

        // Evaluator-custody blind targets `(x_secret, Q = [x_secret]G)`:
        let mut challenges: Vec<(u64, Point)> = Vec::with_capacity(num_targets_per_curve);
        let mut dummy_c = FpCounter::default();
        for _ in 0..num_targets_per_curve {
            let x_secret = 1 + target_rng.next_bounded(inst.r - 1);
            let q = curve.scalar_mul(x_secret, g, &mut dummy_c);
            challenges.push((x_secret, q));
        }

        for &w_bits in &weights {
            let mut enc_ops = Vec::with_capacity(num_targets_per_curve);
            let mut enc_thinned_ops = Vec::with_capacity(num_targets_per_curve);
            let mut enc_steps = Vec::with_capacity(num_targets_per_curve);
            let mut enc_setup = Vec::with_capacity(num_targets_per_curve);
            let mut enc_walk = Vec::with_capacity(num_targets_per_curve);
            let mut enc_velu = Vec::with_capacity(num_targets_per_curve);
            let mut enc_oracle = Vec::with_capacity(num_targets_per_curve);
            let mut enc_wied = Vec::with_capacity(num_targets_per_curve);
            let mut rho_ops = Vec::with_capacity(num_targets_per_curve);
            let mut rho_steps = Vec::with_capacity(num_targets_per_curve);
            let mut aa_enc_ops = Vec::with_capacity(num_targets_per_curve);
            let mut cell_exact_recoveries = 0usize;

            for (t_idx, &(x_secret, target_q)) in challenges.iter().enumerate() {
                let seed_t = walk_salt_primary ^ ((t_idx as u64) * 0x9E37_79B9_7F4A_7C15);
                let enc = solve_enc02_velu_dp(inst, target_q, w_bits, seed_t);
                let rho = solve_matched_dp_pollard_rho(inst, target_q, w_bits, seed_t);

                // A/A control on disjoint walk salt at w = 0
                if w_bits == 0 {
                    let seed_aa = walk_salt_aa ^ ((t_idx as u64) * 0x9E37_79B9_7F4A_7C15);
                    let enc_aa = solve_enc02_velu_dp(inst, target_q, w_bits, seed_aa);
                    assert_eq!(enc_aa.recovered_dlog, x_secret);
                    aa_enc_ops.push(enc_aa.total_priced_fp_ops);
                }

                total_solves += 1;
                if enc.verified_on_curve
                    && rho.verified_on_curve
                    && enc.recovered_dlog == x_secret
                    && rho.recovered_dlog == x_secret
                {
                    verified_solves += 1;
                    cell_exact_recoveries += 1;
                }

                enc_ops.push(enc.total_priced_fp_ops);
                enc_thinned_ops.push(enc.dp_thinned_projected_priced_ops);
                enc_steps.push(enc.walk_steps);
                enc_setup.push(enc.setup_ops.priced_mul_equiv(inst.p));
                enc_walk.push(enc.walk_ops.priced_mul_equiv(inst.p));
                enc_velu.push(enc.velu_filter_ops.priced_mul_equiv(inst.p));
                enc_oracle.push(enc.oracle_ops.priced_mul_equiv(inst.p));
                enc_wied.push(enc.wiedemann_ops.priced_mul_equiv(inst.p));
                rho_ops.push(rho.total_priced_fp_ops);
                rho_steps.push(rho.walk_steps);
            }

            let med_enc = median_u64(&enc_ops);
            let med_thinned = median_u64(&enc_thinned_ops);
            let med_rho = median_u64(&rho_ops);
            let ratio_med = (med_enc as f64) / (med_rho as f64);
            let ratio_thinned = (med_thinned as f64) / (med_rho as f64);
            if w_bits > 0 && ratio_med < 1.0 {
                f2_sub_rho_fired = true;
            }
            min_ratio = min_ratio.min(ratio_med);
            max_ratio = max_ratio.max(ratio_med);

            let aa_ratio_str = if !aa_enc_ops.is_empty() {
                format!("{:.4}", (median_u64(&aa_enc_ops) as f64) / (med_enc as f64))
            } else {
                "null".to_string()
            };

            cell_jsons.push(format!(
                "    {{\"instance_id\": \"{}\", \"bits\": {}, \"p\": {}, \"r\": {}, \"fb_size\": {}, \"w_bits\": {}, \"targets\": {}, \"exact_blind_recoveries\": {}, \"enc02_priced_ops_med\": {}, \"rho_priced_ops_med\": {}, \"enc02_over_rho_ratio\": {:.4}, \"dp_thinned_priced_ops_med\": {}, \"dp_thinned_over_rho_ratio\": {:.4}, \"enc02_walk_steps_med\": {}, \"rho_walk_steps_med\": {}, \"stage_ops_med\": {{\"setup\": {}, \"walk\": {}, \"velu_filter\": {}, \"oracle\": {}, \"wiedemann\": {}}}, \"aa_disjoint_seed_ratio\": {}}}",
                inst.id,
                inst.bits,
                inst.p,
                inst.r,
                inst.expected_fb_size,
                w_bits,
                num_targets_per_curve,
                cell_exact_recoveries,
                med_enc,
                med_rho,
                ratio_med,
                med_thinned,
                ratio_thinned,
                median_u64(&enc_steps),
                median_u64(&rho_steps),
                median_u64(&enc_setup),
                median_u64(&enc_walk),
                median_u64(&enc_velu),
                median_u64(&enc_oracle),
                median_u64(&enc_wied),
                aa_ratio_str
            ));
        }
    }

    let elapsed_s = t_start.elapsed().as_secs_f64();
    format!(
        "{{\n  \"arm\": \"arm2_a5_enc02_dp_weight_sweep\",\n  \"targets_per_curve\": {},\n  \"total_paired_blind_solves\": {},\n  \"verified_exact_blind_solves\": {},\n  \"min_enc02_over_rho_ratio\": {:.4},\n  \"max_enc02_over_rho_ratio\": {:.4},\n  \"f2_sub_rho_falsifier_fired\": {},\n  \"elapsed_total_s\": {:.4},\n  \"cells\": [\n{}\n  ]\n}}\n",
        num_targets_per_curve,
        total_solves,
        verified_solves,
        min_ratio,
        max_ratio,
        f2_sub_rho_fired,
        elapsed_s,
        cell_jsons.join(",\n")
    )
}

/// Fast, deterministic single-seed Otto experiment entrypoint:
/// prints integer JSON metrics `{"priced_fp_ops": ..., "walk_steps": ..., "exact_dlog_ok": 1}` to stdout!
fn run_otto_seed(arm: &str, seed: u64) -> String {
    let inst = &ARM2_PANEL[0]; // 20-bit prime-order curve p=786433, r=785333
    let curve = Curve::new(inst.p, inst.target_a, inst.target_b);
    let g = Point::Affine(inst.generator.0, inst.generator.1);
    let mut rng = SplitMix64::new(stream_seed_u64("arm2_dlp_targets", seed));
    let x_secret = 1 + rng.next_bounded(inst.r - 1);
    let mut dummy = FpCounter::default();
    let q = curve.scalar_mul(x_secret, g, &mut dummy);
    let walk_seed = stream_seed_u64("arm2_walk_salt", seed);

    match arm {
        "enc02_w0" | "enc02_w0_aa" => {
            let rec = solve_enc02_velu_dp(inst, q, 0, walk_seed);
            assert_eq!(rec.recovered_dlog, x_secret);
            format!(
                "{{\"priced_fp_ops\":{},\"walk_steps\":{},\"exact_dlog_ok\":{}}}",
                rec.total_priced_fp_ops,
                rec.walk_steps,
                i32::from(rec.verified_on_curve && rec.recovered_dlog == x_secret)
            )
        }
        "enc02_w4" => {
            let rec = solve_enc02_velu_dp(inst, q, 4, walk_seed);
            assert_eq!(rec.recovered_dlog, x_secret);
            format!(
                "{{\"priced_fp_ops\":{},\"walk_steps\":{},\"exact_dlog_ok\":{}}}",
                rec.total_priced_fp_ops,
                rec.walk_steps,
                i32::from(rec.verified_on_curve && rec.recovered_dlog == x_secret)
            )
        }
        "rho_w4" | "rho_w4_aa" => {
            let rec = solve_matched_dp_pollard_rho(inst, q, 4, walk_seed);
            assert_eq!(rec.recovered_dlog, x_secret);
            format!(
                "{{\"priced_fp_ops\":{},\"walk_steps\":{},\"exact_dlog_ok\":{}}}",
                rec.total_priced_fp_ops,
                rec.walk_steps,
                i32::from(rec.verified_on_curve && rec.recovered_dlog == x_secret)
            )
        }
        _ => panic!("unknown otto arm: {}", arm),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).map(|s| s.as_str()).unwrap_or("help");
    match cmd {
        "sanity-gate" => {
            verify_all_sanity_gates().expect("2^k sanity gate failed");
            println!("{{\"sanity_gate\":\"PASS\",\"seeds_verified\":true,\"velu_v64_verified\":true}}");
        }
        "run-arm1" => {
            verify_all_sanity_gates().expect("2^k sanity gate failed");
            let mut out_path = PathBuf::from("arm1-summary.json");
            let mut targets = 10usize;
            let mut i = 2;
            while i < args.len() {
                if args[i] == "--out" && i + 1 < args.len() {
                    out_path = PathBuf::from(&args[i + 1]);
                    i += 2;
                } else if args[i] == "--targets" && i + 1 < args.len() {
                    targets = args[i + 1].parse().expect("targets usize");
                    i += 2;
                } else {
                    i += 1;
                }
            }
            let tmp = std::env::temp_dir().join(format!("b5_velu_msolve_{}", std::process::id()));
            let json = run_arm1_full(&tmp, targets);
            let _ = std::fs::remove_dir_all(&tmp);
            std::fs::write(&out_path, &json).expect("write arm1 output");
            println!("wrote {}", out_path.display());
        }
        "run-arm2" => {
            verify_all_sanity_gates().expect("2^k sanity gate failed");
            let mut out_path = PathBuf::from("arm2-summary.json");
            let mut targets = 8usize;
            let mut i = 2;
            while i < args.len() {
                if args[i] == "--out" && i + 1 < args.len() {
                    out_path = PathBuf::from(&args[i + 1]);
                    i += 2;
                } else if args[i] == "--targets" && i + 1 < args.len() {
                    targets = args[i + 1].parse().expect("targets usize");
                    i += 2;
                } else {
                    i += 1;
                }
            }
            let json = run_arm2_full(targets);
            std::fs::write(&out_path, &json).expect("write arm2 output");
            println!("wrote {}", out_path.display());
        }
        "run-all" => {
            verify_all_sanity_gates().expect("2^k sanity gate failed");
            let mut out_dir = PathBuf::from(".");
            let mut i = 2;
            while i < args.len() {
                if args[i] == "--out-dir" && i + 1 < args.len() {
                    out_dir = PathBuf::from(&args[i + 1]);
                    i += 2;
                } else {
                    i += 1;
                }
            }
            std::fs::create_dir_all(&out_dir).expect("create out_dir");
            let tmp = std::env::temp_dir().join(format!("b5_velu_msolve_{}", std::process::id()));
            let arm1_json = run_arm1_full(&tmp, 10);
            let _ = std::fs::remove_dir_all(&tmp);
            let arm2_json = run_arm2_full(8);
            std::fs::write(out_dir.join("arm1-summary.json"), &arm1_json).expect("write arm1");
            std::fs::write(out_dir.join("arm2-summary.json"), &arm2_json).expect("write arm2");
            let combined = format!(
                "{{\n  \"study\": \"B5-A5-VELU-V64-AND-CHAINED-XDBL-20261221\",\n  \"sanity_gate\": \"PASS\",\n  \"arm1\": {},\n  \"arm2\": {}\n}}\n",
                arm1_json.trim(),
                arm2_json.trim()
            );
            std::fs::write(out_dir.join("results-summary.json"), combined).expect("write summary");
            println!("wrote results-summary.json in {}", out_dir.display());
        }
        "otto-seed" => {
            let mut arm = "rho_w4";
            let mut seed = 1u64;
            let mut i = 2;
            while i < args.len() {
                if args[i] == "--arm" && i + 1 < args.len() {
                    arm = &args[i + 1];
                    i += 2;
                } else if args[i] == "--seed" && i + 1 < args.len() {
                    seed = args[i + 1].parse().expect("seed u64");
                    i += 2;
                } else {
                    i += 1;
                }
            }
            println!("{}", run_otto_seed(arm, seed));
        }
        _ => {
            eprintln!("Usage: prime_b5_velu_v64 <sanity-gate|run-arm1|run-arm2|run-all|otto-seed>");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::presentations::eval_s3;

    #[test]
    fn test_sanity_gate_and_2k_velu_coset_bijection() {
        verify_all_sanity_gates().expect("all frozen SEEDS.json and 2^k Velu coset gates must pass");
    }

    #[test]
    fn test_semaev_s3_identity_on_curve_points() {
        let inst = ARM1_PANEL[0];
        let curve = Curve::new(inst.p, inst.a, inst.b);
        let mut c = FpCounter::default();
        let p1 = curve.lift_x(2, &mut c).unwrap();
        let p2 = curve.lift_x(5, &mut c).unwrap();
        let p_sum = curve.add(p1, p2, &mut c);
        let p_diff = curve.add(p1, curve.neg(p2, &mut c), &mut c);
        if let (Point::Affine(x1, _), Point::Affine(x2, _), Point::Affine(xs, _), Point::Affine(xd, _)) =
            (p1, p2, p_sum, p_diff)
        {
            assert_eq!(eval_s3(curve, x1, x2, xs, &mut c), 0);
            assert_eq!(eval_s3(curve, x1, x2, xd, &mut c), 0);
        } else {
            panic!("expected affine points");
        }
    }

    #[test]
    fn test_planted_positive_and_unsat_msolve_bijection_control() {
        let inst = ARM1_PANEL[0];
        let curve = Curve::new(inst.p, inst.a, inst.b);
        let tower = VeluTower::build(curve, inst.x0, 6);
        let mut c = FpCounter::default();
        let k = 4usize;
        let ck = inst.ck_for(k);
        let velu_coset = tower.verify_coset_bijection_gate(k, ck).unwrap();
        let p1 = curve.lift_x(velu_coset[1], &mut c).unwrap();
        let p2 = curve.lift_x(velu_coset[4], &mut c).unwrap();
        let Point::Affine(x_sat, _) = curve.add(p1, p2, &mut c) else {
            panic!("expected affine planted target");
        };

        // Find a verified UNSAT target x_unsat
        let mut x_unsat = 0u64;
        for cand in 3..500 {
            if curve.lift_x(cand, &mut c).is_some() {
                let (sat, _) = exact_oracle_closure_count(curve, 2, &velu_coset, cand, &mut c);
                if !sat {
                    x_unsat = cand;
                    break;
                }
            }
        }
        assert_ne!(x_unsat, 0);

        let msolve_bin = resolve_msolve_bin();
        let tmp = std::env::temp_dir().join(format!("b5_test_msolve_{}", std::process::id()));
        for kind in [
            PresentationKind::VeluChain,
            PresentationKind::XdblChain,
            PresentationKind::FlatKernelPoly,
        ] {
            let sys_sat = build_presentation_system(
                kind,
                &tower,
                2,
                k,
                ck,
                inst.sq_alpha,
                &velu_coset,
                &velu_coset,
                x_sat,
                &mut c,
            );
            let r_sat = run_msolve_system(
                &msolve_bin,
                &sys_sat.to_msolve_input(),
                &sys_sat.var_names,
                &tmp,
                &format!("test_sat_{}", kind.slug()),
                true,
                30,
                3_500_000,
            )
            .unwrap();
            assert_eq!(r_sat.status, "ok");
            assert_eq!(r_sat.is_sat, Some(true), "{} must be SAT", kind.slug());

            let sys_unsat = build_presentation_system(
                kind,
                &tower,
                2,
                k,
                ck,
                inst.sq_alpha,
                &velu_coset,
                &velu_coset,
                x_unsat,
                &mut c,
            );
            let r_unsat = run_msolve_system(
                &msolve_bin,
                &sys_unsat.to_msolve_input(),
                &sys_unsat.var_names,
                &tmp,
                &format!("test_unsat_{}", kind.slug()),
                true,
                30,
                3_500_000,
            )
            .unwrap();
            assert_eq!(r_unsat.status, "ok");
            assert_eq!(r_unsat.is_sat, Some(false), "{} must be UNSAT", kind.slug());
        }
        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_blind_e2e_dlp_recovery_and_aa_determinism() {
        let inst = &ARM2_PANEL[0]; // 20-bit prime-order curve
        let curve = Curve::new(inst.p, inst.target_a, inst.target_b);
        let g = Point::Affine(inst.generator.0, inst.generator.1);
        let mut c = FpCounter::default();
        let x_secret = 424_242 % inst.r;
        let target_q = curve.scalar_mul(x_secret, g, &mut c);

        for &w in &[0u32, 2u32, 4u32, 6u32] {
            let enc1 = solve_enc02_velu_dp(inst, target_q, w, 0x1234_5678);
            let enc2 = solve_enc02_velu_dp(inst, target_q, w, 0x1234_5678);
            assert!(enc1.verified_on_curve);
            assert_eq!(enc1.recovered_dlog, x_secret);
            // A/A deterministic replay check: identical inputs produce bit-identical op counts!
            assert_eq!(enc1.total_priced_fp_ops, enc2.total_priced_fp_ops);

            let rho1 = solve_matched_dp_pollard_rho(inst, target_q, w, 0x1234_5678);
            assert!(rho1.verified_on_curve);
            assert_eq!(rho1.recovered_dlog, x_secret);
        }
    }
}
