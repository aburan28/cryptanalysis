#![forbid(unsafe_code)]

mod ec;
mod ic_m5;
mod poly_rr;
mod rho_volcano;

use std::env;
use std::fs;
use std::time::Instant;

use ec::{
    frozen_generic_curves, frozen_volcano_curves, peak_rss_kb, Curve, Glv2dBasis, OpCounters,
    Point, SplitMix64, VolcanoCurve,
};
use ic_m5::{solve_semaev_m5_asym_3_2, IcSolveResult};
use poly_rr::{
    rr_deg2_fb_size, run_splitting_census_cell, solve_rr_pade_dlp, CensusContext, CensusRow,
    RrPadeSpec, SPEC_D4_DEG2_M1, SPEC_D4_DEG2_M2, SPEC_D4_M1, SPEC_D4_M2, SPEC_D5_M1, SPEC_D5_M2,
    SPEC_D6_M1, SPEC_D6_M2, SPEC_D8_M1, SPEC_D8_M2,
};
use rho_volcano::{
    solve_cyclefree_dp_rho, solve_volcano_glv2d_kangaroo, solve_volcano_orbit_dp_rho, RhoOutcome,
};

const STREAM_A_TARGETS: usize = 8;
const STREAM_A_PRIME_TARGETS: usize = 4;
const PANEL2B_DEG2_TARGETS: usize = 4;
const CENSUS_A_TRIALS: usize = 4096;
const CENSUS_A_PRIME_TRIALS: usize = 2048;
const RHO_BATCH_W: usize = 16;

const DOM_STREAM_A_TARGETS: u64 = 0x1212_3434_5656_7878;
const DOM_STREAM_A_PRIME_TARGETS: u64 = 0x9A9A_BCBC_DEF0_1234;
const DOM_RR_STREAM_A: u64 = 0x3141_5926_5358_9793;
const DOM_RR_STREAM_A_PRIME: u64 = 0x2718_2818_2845_9045;
const DOM_IC_STREAM_A: u64 = 0x5656_7878_9A9A_BCBC;
const DOM_IC_STREAM_A_PRIME: u64 = 0x5B5B_6C6C_7D7D_8E8E;
const DOM_RHO_STREAM_A: u64 = 0xABAB_CDCD_1234_5678;
const DOM_RHO_STREAM_A_PRIME: u64 = 0xA1A1_B2B2_C3C3_D4D4;
const DOM_VOLCANO_STREAM_A: u64 = 0x7788_99AA_BBCC_DDEE;
const DOM_VOLCANO_STREAM_A_PRIME: u64 = 0xEEFF_0011_2233_4455;
const DOM_CENSUS_STREAM_A: u64 = 0xCAFE_BABE_1357_9BDF;
const DOM_CENSUS_STREAM_A_PRIME: u64 = 0xF00D_BABE_2468_ACE0;

/// Public point-evaluation DLP helper (`[x]g == q`).
#[allow(dead_code)]
pub fn eval_point(e: &Curve, g: Point, q: Point) -> Option<u64> {
    let mut c = *e;
    c.g = g;
    solve_cyclefree_dp_rho(&c, q, RHO_BATCH_W, DOM_RHO_STREAM_A).recovered_x
}

#[derive(Clone, Debug)]
struct SolveRow {
    panel: &'static str,
    stream: &'static str,
    curve_id: &'static str,
    cm_d: u32,
    deg_phi: u32,
    p: u64,
    r: u64,
    bits: u32,
    arm: &'static str,
    target_idx: usize,
    verified: bool,
    fb_b: usize,
    echelon_pivots: usize,
    table_bytes_est: usize,
    peak_rss_kb: u64,
    tb_ns: u64,
    search_ns: u64,
    la_ns: u64,
    total_ns: u64,
    tb_ops30: u64,
    search_ops30: u64,
    la_ops30: u64,
    total_ops30: u64,
    trials_or_steps: u64,
    full_relations: u64,
}

impl SolveRow {
    #[allow(clippy::too_many_arguments)]
    fn from_ic(
        panel: &'static str,
        stream: &'static str,
        curve: &Curve,
        cm_d: u32,
        deg_phi: u32,
        arm: &'static str,
        target_idx: usize,
        verified: bool,
        res: &IcSolveResult,
    ) -> Self {
        let total_ns = res.tb_ns + res.search_ns + res.la_ns;
        let tb_ops30 = res.tb_counters.total_ops(30);
        let search_ops30 = res.sr_counters.total_ops(30);
        let la_ops30 = res.la_counters.total_ops(30);
        Self {
            panel,
            stream,
            curve_id: curve.id,
            cm_d,
            deg_phi,
            p: curve.p,
            r: curve.r,
            bits: curve.bits,
            arm,
            target_idx,
            verified,
            fb_b: res.fb_b,
            echelon_pivots: res.echelon_pivots,
            table_bytes_est: res.table_bytes_est,
            peak_rss_kb: res.peak_rss_kb,
            tb_ns: res.tb_ns,
            search_ns: res.search_ns,
            la_ns: res.la_ns,
            total_ns,
            tb_ops30,
            search_ops30,
            la_ops30,
            total_ops30: tb_ops30 + search_ops30 + la_ops30,
            trials_or_steps: res.trials,
            full_relations: res.full_relations,
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn from_rho(
        panel: &'static str,
        stream: &'static str,
        curve: &Curve,
        cm_d: u32,
        deg_phi: u32,
        arm: &'static str,
        target_idx: usize,
        verified: bool,
        wall_ns: u64,
        res: &RhoOutcome,
    ) -> Self {
        let ops30 = res.counters.total_ops(30);
        Self {
            panel,
            stream,
            curve_id: curve.id,
            cm_d,
            deg_phi,
            p: curve.p,
            r: curve.r,
            bits: curve.bits,
            arm,
            target_idx,
            verified,
            fb_b: 0,
            echelon_pivots: 0,
            table_bytes_est: res.dp_inserts * 32,
            peak_rss_kb: peak_rss_kb(),
            tb_ns: 0,
            search_ns: wall_ns,
            la_ns: 0,
            total_ns: wall_ns,
            tb_ops30: 0,
            search_ops30: ops30,
            la_ops30: 0,
            total_ops30: ops30,
            trials_or_steps: res.steps,
            full_relations: 0,
        }
    }

    fn to_json(&self) -> String {
        format!(
            concat!(
                "{{\"panel\":\"{}\",\"stream\":\"{}\",\"curve_id\":\"{}\",\"cm_d\":{},\"deg_phi\":{},",
                "\"p\":{},\"r\":{},\"bits\":{},\"arm\":\"{}\",\"target_idx\":{},\"verified\":{},",
                "\"fb_b\":{},\"echelon_pivots\":{},\"table_bytes_est\":{},\"peak_rss_kb\":{},",
                "\"tb_ns\":{},\"search_ns\":{},\"la_ns\":{},\"total_ns\":{},",
                "\"tb_ops30\":{},\"search_ops30\":{},\"la_ops30\":{},\"total_ops30\":{},",
                "\"trials_or_steps\":{},\"full_relations\":{}}}"
            ),
            self.panel,
            self.stream,
            self.curve_id,
            self.cm_d,
            self.deg_phi,
            self.p,
            self.r,
            self.bits,
            self.arm,
            self.target_idx,
            self.verified,
            self.fb_b,
            self.echelon_pivots,
            self.table_bytes_est,
            self.peak_rss_kb,
            self.tb_ns,
            self.search_ns,
            self.la_ns,
            self.total_ns,
            self.tb_ops30,
            self.search_ops30,
            self.la_ops30,
            self.total_ops30,
            self.trials_or_steps,
            self.full_relations,
        )
    }
}

fn derive_targets(curve: &Curve, domain: u64, count: usize) -> Vec<(u64, Point)> {
    let mut rng = SplitMix64::new(
        domain
            ^ curve.p.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ curve.r.wrapping_mul(0x517C_C1B7_2722_0A95),
    );
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let secret = rng.next_range(curve.r - 3) + 2;
        let q = curve.scalar_mul_raw(secret, curve.g);
        assert_ne!(q, Point::Infinity, "target hit infinity");
        out.push((secret, q));
    }
    out
}

fn verify_scalar(curve: &Curve, q: Point, cand: Option<u64>) -> bool {
    match cand {
        Some(x) => curve.scalar_mul_raw(x % curve.r, curve.g) == q,
        None => false,
    }
}

fn run_panel1_census(curves: &[Curve], out: &mut Vec<CensusRow>) {
    // Sweep d in {4, 5, 6, 8, 10}, k in {1, 2, 3} (m0 = 1), and Hermite osculating m0 in {2, 3} (k = 1).
    let configs: &[(usize, &'static [usize])] = &[
        (4, &[1]),
        (4, &[1, 1]),
        (4, &[1, 1, 1]),
        (4, &[2]),
        (4, &[3]),
        (5, &[1]),
        (5, &[1, 1]),
        (5, &[1, 1, 1]),
        (5, &[2]),
        (5, &[3]),
        (6, &[1]),
        (6, &[1, 1]),
        (6, &[1, 1, 1]),
        (6, &[2]),
        (6, &[3]),
        (8, &[1]),
        (8, &[1, 1]),
        (8, &[1, 1, 1]),
        (8, &[2]),
        (8, &[3]),
        (10, &[1, 1, 1]),
        (10, &[3]),
    ];

    let ctxs: Vec<CensusContext> = curves.iter().map(CensusContext::build).collect();
    for (s_name, dom, n_trials) in [
        ("A", DOM_CENSUS_STREAM_A, CENSUS_A_TRIALS),
        ("A_prime", DOM_CENSUS_STREAM_A_PRIME, CENSUS_A_PRIME_TRIALS),
    ] {
        for (curve, ctx) in curves.iter().zip(ctxs.iter()) {
            for (c_idx, &(d, mults)) in configs.iter().enumerate() {
                let seed = dom
                    ^ curve.p.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ ((c_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9));
                let row = run_splitting_census_cell(s_name, curve, ctx, d, mults, n_trials, seed);
                assert_eq!(
                    row.rr_splits, row.verified_relations,
                    "unverified RR divisor split in census {} {} d={}",
                    s_name, curve.id, d
                );
                out.push(row);
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_panel2_generic(
    stream_name: &'static str,
    curves: &[Curve],
    dom_targets: u64,
    dom_rr: u64,
    dom_ic: u64,
    dom_rho: u64,
    n_targets: usize,
    rows: &mut Vec<SolveRow>,
) {
    let rr_specs: &[&RrPadeSpec] = &[
        &SPEC_D4_M1,
        &SPEC_D4_M2,
        &SPEC_D5_M1,
        &SPEC_D5_M2,
        &SPEC_D6_M1,
        &SPEC_D6_M2,
        &SPEC_D8_M1,
        &SPEC_D8_M2,
    ];

    for curve in curves {
        let t_c = Instant::now();
        let targets = derive_targets(curve, dom_targets, n_targets);
        for (t_idx, &(_secret, q)) in targets.iter().enumerate() {
            for (s_idx, spec) in rr_specs.iter().enumerate() {
                let seed = dom_rr
                    ^ curve.p.wrapping_mul(0x517C_C1B7_2722_0A95)
                    ^ ((t_idx as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15))
                    ^ ((s_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9));
                let res = solve_rr_pade_dlp(curve, None, false, spec, None, q, seed);
                let verified = verify_scalar(curve, q, res.recovered_x);
                assert!(
                    verified,
                    "Panel 2 verification failed: {} {} {} target {}",
                    stream_name, curve.id, spec.name, t_idx
                );
                rows.push(SolveRow::from_ic(
                    "panel2_generic",
                    stream_name,
                    curve,
                    0,
                    1,
                    spec.name,
                    t_idx,
                    verified,
                    &res,
                ));
            }

            let ic_seed = dom_ic
                ^ curve.p.wrapping_mul(0x517C_C1B7_2722_0A95)
                ^ ((t_idx as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let ic_res = solve_semaev_m5_asym_3_2(curve, q, ic_seed);
            let ic_ok = verify_scalar(curve, q, ic_res.recovered_x);
            assert!(
                ic_ok,
                "Panel 2 Semaev m=5 failed: {} {} target {}",
                stream_name, curve.id, t_idx
            );
            rows.push(SolveRow::from_ic(
                "panel2_generic",
                stream_name,
                curve,
                0,
                1,
                "semaev_m5_asym_3_2",
                t_idx,
                ic_ok,
                &ic_res,
            ));

            let rho_seed = dom_rho
                ^ curve.p.wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ ((t_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9));
            let t0 = Instant::now();
            let rho_res = solve_cyclefree_dp_rho(curve, q, RHO_BATCH_W, rho_seed);
            let wall_ns = t0.elapsed().as_nanos() as u64;
            let rho_ok = verify_scalar(curve, q, rho_res.recovered_x);
            assert!(
                rho_ok,
                "Panel 2 rho failed: {} {} target {}",
                stream_name, curve.id, t_idx
            );
            rows.push(SolveRow::from_rho(
                "panel2_generic",
                stream_name,
                curve,
                0,
                1,
                "cyclefree_pollard_rho",
                t_idx,
                rho_ok,
                wall_ns,
                &rho_res,
            ));
        }
        eprintln!("  panel2 {} {} done in {:.3}s", stream_name, curve.id, t_c.elapsed().as_secs_f64());
    }
}

fn run_panel2b_deg2(curves: &[Curve], rows: &mut Vec<SolveRow>) {
    let deg2_specs: &[&RrPadeSpec] = &[&SPEC_D4_DEG2_M1, &SPEC_D4_DEG2_M2];
    for curve in curves.iter().filter(|c| c.bits <= 18) {
        let t_c = Instant::now();
        let targets = derive_targets(curve, DOM_STREAM_A_TARGETS, PANEL2B_DEG2_TARGETS);
        let fb_b = rr_deg2_fb_size(curve.p);
        for (t_idx, &(_secret, q)) in targets.iter().enumerate() {
            for (s_idx, spec) in deg2_specs.iter().enumerate() {
                let seed = DOM_RR_STREAM_A
                    ^ 0xD2D2_D2D2_D2D2_D2D2
                    ^ curve.p.wrapping_mul(0x517C_C1B7_2722_0A95)
                    ^ ((t_idx as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15))
                    ^ ((s_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9));
                let res = solve_rr_pade_dlp(curve, None, false, spec, Some(fb_b), q, seed);
                let verified = verify_scalar(curve, q, res.recovered_x);
                assert!(
                    verified,
                    "Panel 2b deg2 verification failed: {} {} target {}",
                    curve.id, spec.name, t_idx
                );
                rows.push(SolveRow::from_ic(
                    "panel2b_deg2",
                    "A",
                    curve,
                    0,
                    1,
                    spec.name,
                    t_idx,
                    verified,
                    &res,
                ));
            }
        }
        eprintln!("  panel2b {} done in {:.3}s", curve.id, t_c.elapsed().as_secs_f64());
    }
}

fn run_panel3_volcano(
    stream_name: &'static str,
    vcurves: &[VolcanoCurve],
    dom_targets: u64,
    dom_vol: u64,
    dom_rho: u64,
    n_targets: usize,
    rows: &mut Vec<SolveRow>,
) {
    for vc in vcurves {
        let curve = &vc.curve;
        let basis = Glv2dBasis::new(curve.r, vc.lambda);
        let targets = derive_targets(curve, dom_targets, n_targets);

        for (t_idx, &(secret, q)) in targets.iter().enumerate() {
            // Verify 2D Z[lambda] lattice decomposition on every target scalar.
            let (u0, u1) = basis.decompose(secret);
            assert!(
                u0.abs() <= basis.bound_u0 && u1.abs() <= basis.bound_u1,
                "GLV 2D decomposition exceeded fundamental box"
            );
            assert_eq!(basis.recompose_mod_r(u0, u1), secret % curve.r);

            // (i-a) Unfolded RR Padé (`|B|` SparseEchelon columns)
            let seed_unf = dom_vol
                ^ curve.p.wrapping_mul(0x517C_C1B7_2722_0A95)
                ^ ((t_idx as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15))
                ^ 0x1111_2222_3333_4444;
            let res_unf = solve_rr_pade_dlp(curve, Some(vc), false, &SPEC_D4_M2, None, q, seed_unf);
            let ok_unf = verify_scalar(curve, q, res_unf.recovered_x);
            assert!(
                ok_unf,
                "Volcano unfolded RR failed: {} {} target {}",
                stream_name, curve.id, t_idx
            );
            rows.push(SolveRow::from_ic(
                "panel3_volcano",
                stream_name,
                curve,
                vc.cm_d,
                vc.deg_phi,
                "rr_pade_d4_m2_unfolded",
                t_idx,
                ok_unf,
                &res_unf,
            ));

            // (i-b) phi_D-folded RR Padé (`|B|/2` SparseEchelon columns)
            let res_fold = solve_rr_pade_dlp(curve, Some(vc), true, &SPEC_D4_M2, None, q, seed_unf);
            let ok_fold = verify_scalar(curve, q, res_fold.recovered_x);
            assert!(
                ok_fold,
                "Volcano phi-folded RR failed: {} {} target {}",
                stream_name, curve.id, t_idx
            );
            rows.push(SolveRow::from_ic(
                "panel3_volcano",
                stream_name,
                curve,
                vc.cm_d,
                vc.deg_phi,
                "rr_pade_d4_m2_phi_folded",
                t_idx,
                ok_fold,
                &res_fold,
            ));

            // (ii-a) Volcano-crater twin-DP Pollard rho `{+-P, +-phi_D(P)}`
            let vrho_seed = dom_rho
                ^ curve.p.wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ ((t_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9))
                ^ 0x5555_6666_7777_8888;
            let t_vr = Instant::now();
            let vrho_res = solve_volcano_orbit_dp_rho(vc, q, RHO_BATCH_W, vrho_seed);
            let vrho_ns = t_vr.elapsed().as_nanos() as u64;
            let ok_vrho = verify_scalar(curve, q, vrho_res.recovered_x);
            assert!(
                ok_vrho,
                "Volcano orbit DP rho failed: {} {} target {}",
                stream_name, curve.id, t_idx
            );
            rows.push(SolveRow::from_rho(
                "panel3_volcano",
                stream_name,
                curve,
                vc.cm_d,
                vc.deg_phi,
                "volcano_orbit_dp_rho",
                t_idx,
                ok_vrho,
                vrho_ns,
                &vrho_res,
            ));

            // (ii-b) 2D Z[lambda] short-lattice Gaudry-Schost GLV Kangaroo
            let kang_seed = dom_vol
                ^ curve.r.wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ ((t_idx as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15))
                ^ 0xAAAA_BBBB_CCCC_DDDD;
            let t_kg = Instant::now();
            let kang_res = solve_volcano_glv2d_kangaroo(vc, q, RHO_BATCH_W, kang_seed);
            let kang_ns = t_kg.elapsed().as_nanos() as u64;
            let ok_kang = verify_scalar(curve, q, kang_res.recovered_x);
            assert!(
                ok_kang,
                "Volcano GLV-2D Kangaroo failed: {} {} target {}",
                stream_name, curve.id, t_idx
            );
            rows.push(SolveRow::from_rho(
                "panel3_volcano",
                stream_name,
                curve,
                vc.cm_d,
                vc.deg_phi,
                "volcano_glv2d_kangaroo",
                t_idx,
                ok_kang,
                kang_ns,
                &kang_res,
            ));

            // Baseline cyclefree_pollard_rho
            let rho_seed = dom_rho
                ^ curve.p.wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ ((t_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9));
            let t0 = Instant::now();
            let rho_res = solve_cyclefree_dp_rho(curve, q, RHO_BATCH_W, rho_seed);
            let rho_ns = t0.elapsed().as_nanos() as u64;
            let ok_rho = verify_scalar(curve, q, rho_res.recovered_x);
            assert!(
                ok_rho,
                "Volcano baseline rho failed: {} {} target {}",
                stream_name, curve.id, t_idx
            );
            rows.push(SolveRow::from_rho(
                "panel3_volcano",
                stream_name,
                curve,
                vc.cm_d,
                vc.deg_phi,
                "cyclefree_pollard_rho",
                t_idx,
                ok_rho,
                rho_ns,
                &rho_res,
            ));
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(args[i + 1].clone());
            i += 2;
        } else {
            panic!("unknown argument: {}", args[i]);
        }
    }

    let gen_curves = frozen_generic_curves();
    let vol_curves = frozen_volcano_curves();
    assert_eq!(gen_curves.len(), 4);
    assert_eq!(vol_curves.len(), 16);
    for c in &gen_curves {
        c.validate();
    }
    for vc in &vol_curves {
        vc.validate();
    }

    let t_start = Instant::now();
    let mut census_rows = Vec::new();
    let mut solve_rows = Vec::new();

    run_panel1_census(&gen_curves, &mut census_rows);

    run_panel2_generic(
        "A",
        &gen_curves,
        DOM_STREAM_A_TARGETS,
        DOM_RR_STREAM_A,
        DOM_IC_STREAM_A,
        DOM_RHO_STREAM_A,
        STREAM_A_TARGETS,
        &mut solve_rows,
    );
    run_panel2_generic(
        "A_prime",
        &gen_curves,
        DOM_STREAM_A_PRIME_TARGETS,
        DOM_RR_STREAM_A_PRIME,
        DOM_IC_STREAM_A_PRIME,
        DOM_RHO_STREAM_A_PRIME,
        STREAM_A_PRIME_TARGETS,
        &mut solve_rows,
    );

    run_panel2b_deg2(&gen_curves, &mut solve_rows);

    run_panel3_volcano(
        "A",
        &vol_curves,
        DOM_STREAM_A_TARGETS,
        DOM_VOLCANO_STREAM_A,
        DOM_RHO_STREAM_A,
        STREAM_A_TARGETS,
        &mut solve_rows,
    );
    run_panel3_volcano(
        "A_prime",
        &vol_curves,
        DOM_STREAM_A_PRIME_TARGETS,
        DOM_VOLCANO_STREAM_A_PRIME,
        DOM_RHO_STREAM_A_PRIME,
        STREAM_A_PRIME_TARGETS,
        &mut solve_rows,
    );

    let elapsed_s = t_start.elapsed().as_secs_f64();
    let total_solves = solve_rows.len();
    let verified_solves = solve_rows.iter().filter(|r| r.verified).count();
    let peak_rss = peak_rss_kb();
    assert_eq!(total_solves, verified_solves, "not all solves verified");

    // Verify endomorphism & GLV 2D summary block for JSON metadata.
    let mut endo_meta = Vec::with_capacity(vol_curves.len());
    for vc in &vol_curves {
        let basis = Glv2dBasis::new(vc.curve.r, vc.lambda);
        let mut dummy = OpCounters::default();
        let phi_g = vc.eval_phi(vc.curve.g, &mut dummy);
        let ok = phi_g == vc.curve.scalar_mul_raw(vc.lambda, vc.curve.g);
        endo_meta.push(format!(
            concat!(
                "{{\"curve_id\":\"{}\",\"cm_d\":{},\"deg_phi\":{},\"bits\":{},",
                "\"p\":{},\"r\":{},\"cofactor\":{},\"gamma\":{},\"crater_u\":{},\"j_inv\":{},\"lambda\":{},\"trace_phi\":{},",
                "\"phi_verified\":{},\"glv_bound_u0\":{},\"glv_bound_u1\":{}}}"
            ),
            vc.curve.id,
            vc.cm_d,
            vc.deg_phi,
            vc.curve.bits,
            vc.curve.p,
            vc.curve.r,
            vc.curve.cofactor,
            vc.gamma,
            vc.crater_u,
            vc.curve.j_invariant(),
            vc.lambda,
            vc.trace_phi,
            ok,
            basis.bound_u0,
            basis.bound_u1,
        ));
    }

    let mut json = String::with_capacity(solve_rows.len() * 360 + census_rows.len() * 300 + 4096);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"NON-SEMAEV-RR-VOLCANO-20261222\",\n");
    json.push_str(&format!("  \"elapsed_s\": {elapsed_s:.6},\n"));
    json.push_str(&format!("  \"total_solves\": {total_solves},\n"));
    json.push_str(&format!("  \"verified_solves\": {verified_solves},\n"));
    json.push_str(&format!("  \"census_cells\": {},\n", census_rows.len()));
    json.push_str(&format!("  \"peak_rss_kb\": {peak_rss},\n"));
    json.push_str("  \"volcano_endomorphisms\": [\n");
    for (idx, item) in endo_meta.iter().enumerate() {
        json.push_str("    ");
        json.push_str(item);
        if idx + 1 < endo_meta.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ],\n");
    json.push_str("  \"census_rows\": [\n");
    for (idx, row) in census_rows.iter().enumerate() {
        json.push_str("    ");
        json.push_str(&row.to_json());
        if idx + 1 < census_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ],\n");
    json.push_str("  \"rows\": [\n");
    for (idx, row) in solve_rows.iter().enumerate() {
        json.push_str("    ");
        json.push_str(&row.to_json());
        if idx + 1 < solve_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ]\n}\n");

    if let Some(path) = out_path {
        if let Some(parent) = std::path::Path::new(&path).parent() {
            fs::create_dir_all(parent).expect("create output directory");
        }
        fs::write(&path, &json).expect("write measurements.json");
        eprintln!(
            "Wrote {total_solves} blind solves ({verified_solves}/{total_solves} verified) and {} census cells to {path} in {elapsed_s:.3}s (peak RSS {peak_rss} KiB)",
            census_rows.len()
        );
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{mod_add, mod_inv, mod_neg};
    use crate::poly_rr::{
        basis_to_uv_small, fill_osculating_rows, solve_square_systems_batched, PolyFp, SmallPoly,
        SubproductSplitter, RR_BATCH,
    };

    #[test]
    fn all_generic_and_volcano_curves_validate_and_glv_decompose() {
        let gen_curves = frozen_generic_curves();
        assert_eq!(gen_curves.len(), 4);
        for c in &gen_curves {
            c.validate();
        }
        let vol_curves = frozen_volcano_curves();
        assert_eq!(vol_curves.len(), 16);
        for vc in &vol_curves {
            vc.validate();
            let basis = Glv2dBasis::new(vc.curve.r, vc.lambda);
            let mut dummy = OpCounters::default();
            let phi_g = vc.eval_phi(vc.curve.g, &mut dummy);
            for s in [1u64, 7, 42, vc.curve.r / 3, vc.curve.r - 2] {
                let (u0, u1) = basis.decompose(s);
                assert!(u0.abs() <= basis.bound_u0);
                assert!(u1.abs() <= basis.bound_u1);
                assert_eq!(basis.recompose_mod_r(u0, u1), s % vc.curve.r);
                let p0 = if u0 >= 0 {
                    vc.curve.scalar_mul_raw(u0 as u64, vc.curve.g)
                } else {
                    vc.curve
                        .neg(vc.curve.scalar_mul_raw((-u0) as u64, vc.curve.g))
                };
                let p1 = if u1 >= 0 {
                    vc.curve.scalar_mul_raw(u1 as u64, phi_g)
                } else {
                    vc.curve.neg(vc.curve.scalar_mul_raw((-u1) as u64, phi_g))
                };
                assert_eq!(
                    vc.curve.add_raw(p0, p1),
                    vc.curve.scalar_mul_raw(s, vc.curve.g)
                );
            }
        }
    }

    #[test]
    fn subproduct_splitter_matches_exact_roots_with_multiplicity() {
        let p = 32_771u64;
        let xs: Vec<u64> = (1..=37).map(|i| (i * 17) % p).collect();
        let mut c = OpCounters::default();
        let splitter = SubproductSplitter::build(xs.clone(), p, &mut c);

        let l0 = PolyFp {
            coeffs: vec![mod_neg(xs[3], p), 1],
        };
        let l1 = PolyFp {
            coeffs: vec![mod_neg(xs[19], p), 1],
        };
        let l_out = PolyFp {
            coeffs: vec![mod_neg(9999, p), 1],
        };
        // Repeated root `(x - xs[3])^2 * (x - xs[19])` and non-smooth `(x - xs[3]) * (x - 9999)`.
        let g_smooth = l0.mul(&l0, p, &mut c).mul(&l1, p, &mut c).to_small();
        let g_nonsmooth = l0.mul(&l_out, p, &mut c).to_small();
        let out = splitter.split_batch(&[g_smooth, g_nonsmooth], p, &mut c);
        assert_eq!(out[0], Some(vec![(3, 2), (19, 1)]));
        assert_eq!(out[1], None);
    }

    #[test]
    fn riemann_roch_osculating_norm_divisibility_across_d4_to_d10() {
        let curve = &frozen_generic_curves()[0];
        let p = curve.p;
        let Point::Affine { x: rx, y: ry } = curve.scalar_mul_raw(19, curve.g) else {
            panic!("infinity");
        };
        let inv_2y = mod_inv(mod_add(ry, ry, p), p);
        let mut c = OpCounters::default();

        for &(d, m0) in &[(4usize, 3usize), (5, 4), (6, 5), (8, 7), (10, 9)] {
            let mut mats = [[[0u64; 10]; 10]; RR_BATCH];
            let mut rhss = [[0u64; 10]; RR_BATCH];
            let mut sols = [[0u64; 10]; RR_BATCH];
            let mut valid = [false; RR_BATCH];
            valid[0] = true;
            fill_osculating_rows(d, rx, ry, inv_2y, m0, curve.a, p, &mut mats[0], 0, &mut c);
            for row in 0..m0 {
                rhss[0][row] = mod_neg(mats[0][row][d - 1], p);
            }
            solve_square_systems_batched(
                m0,
                &mut mats[..1],
                &mut rhss[..1],
                &mut sols[..1],
                &mut valid[..1],
                p,
                &mut c,
            );
            assert!(valid[0], "RR system singular at d={d}");
            let mut coeffs = [0u64; 10];
            coeffs[..m0].copy_from_slice(&sols[0][..m0]);
            coeffs[d - 1] = 1;
            let (u, v) = basis_to_uv_small(d, &coeffs);
            let mut quot = u.norm_weierstrass(&v, curve.a, curve.b, p, &mut c);
            assert_eq!(quot.degree(), d, "norm degree mismatch at d={d}");
            for _ in 0..m0 {
                let rem = quot.div_by_linear_in_place(rx, p, &mut c);
                assert_eq!(rem, 0, "osculating contact failed at d={d}");
            }
            assert_eq!(quot.degree(), 1);
            let quot_monic: SmallPoly = quot.make_monic(p, &mut c);
            let x_rem = mod_neg(quot_monic.c[0], p);
            // By Abel-Jacobi, the single remaining zero must have x-coordinate equal to `[-(d-1)]R`!
            let expected = curve.neg(curve.scalar_mul_raw(m0 as u64, Point::Affine { x: rx, y: ry }));
            assert_eq!(
                expected,
                Point::Affine {
                    x: x_rem,
                    y: match expected {
                        Point::Affine { y, .. } => y,
                        Point::Infinity => 0,
                    }
                }
            );
        }
    }

    #[test]
    fn all_solver_arms_recover_blind_dlp_at_16b() {
        let gen_curve = &frozen_generic_curves()[0];
        let (_, q) = derive_targets(gen_curve, DOM_STREAM_A_TARGETS, 1)[0];
        for spec in [&SPEC_D4_M1, &SPEC_D4_M2, &SPEC_D6_M2, &SPEC_D8_M2] {
            let res = solve_rr_pade_dlp(gen_curve, None, false, spec, None, q, DOM_RR_STREAM_A);
            assert!(verify_scalar(gen_curve, q, res.recovered_x), "{} failed", spec.name);
        }
        let m5 = solve_semaev_m5_asym_3_2(gen_curve, q, DOM_IC_STREAM_A);
        assert!(verify_scalar(gen_curve, q, m5.recovered_x));
        assert_eq!(
            eval_point(gen_curve, gen_curve.g, q).map(|x| gen_curve.scalar_mul_raw(x, gen_curve.g)),
            Some(q)
        );

        let vc = &frozen_volcano_curves()[8]; // cmD11_b16 (strict prime order, deg_phi = 3)
        let (_, vq) = derive_targets(&vc.curve, DOM_STREAM_A_TARGETS, 1)[0];
        let unf = solve_rr_pade_dlp(&vc.curve, Some(vc), false, &SPEC_D4_M2, None, vq, DOM_VOLCANO_STREAM_A);
        let fold = solve_rr_pade_dlp(&vc.curve, Some(vc), true, &SPEC_D4_M2, None, vq, DOM_VOLCANO_STREAM_A);
        assert!(verify_scalar(&vc.curve, vq, unf.recovered_x));
        assert!(verify_scalar(&vc.curve, vq, fold.recovered_x));
        assert!(fold.echelon_pivots < unf.echelon_pivots);

        let vr = solve_volcano_orbit_dp_rho(vc, vq, RHO_BATCH_W, DOM_RHO_STREAM_A);
        assert!(verify_scalar(&vc.curve, vq, vr.recovered_x));
        let kg = solve_volcano_glv2d_kangaroo(vc, vq, RHO_BATCH_W, DOM_VOLCANO_STREAM_A);
        assert!(verify_scalar(&vc.curve, vq, kg.recovered_x));
    }
}
