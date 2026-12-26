#![forbid(unsafe_code)]

//! Wave 59B (`BIN-PRIME-PDP-SAT-F4-CLOSURE-20261225`) benchmark runner.
//! Executes Panels 1, 2, and 3 against live `cadical 2.1.3`, `kissat 4.0.3`,
//! `msolve 0.11.0`, and exact enumeration/MITM, and writes complete JSON evidence.

use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;
use std::sync::Mutex;
use std::time::Instant;

use bin_prime_pdp_sat_f4_closure::binary_enc::{
    BinaryEncoding, encode_binary_s3, encode_binary_s4, extract_x_values,
    generate_planted_linear_xor,
};
use bin_prime_pdp_sat_f4_closure::gf2n::{
    BinCurve, BinPoint, GroundTruthClass, SplitMix64, mitm_classify_s3, mitm_classify_s4,
};
use bin_prime_pdp_sat_f4_closure::prime_fp::{
    FpCurve, FpPoint, encode_fp_s3, extract_fp_x, mitm_s3_fp, pollard_rho_fp,
};
use bin_prime_pdp_sat_f4_closure::solvers::{
    MsolveOut, SatOut, SolverStatus, eval_gf2_msolve_poly, run_msolve, run_sat_solver,
};
use bin_prime_pdp_sat_f4_closure::stats::{
    JsonVal, OlsFit, geomean, json_escape, mean, median, ols_fit, parse_json,
};

#[derive(Clone, Debug)]
struct BinCurveSpec {
    id: String,
    family: String,
    n: usize,
    poly: u32,
    a: u32,
    b: u32,
    order: usize,
}

#[derive(Clone, Debug)]
struct FpCurveSpec {
    id: String,
    bits: usize,
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    fb_size: usize,
}

#[derive(Clone, Copy, Debug)]
struct SolverLimits {
    cadical_timeout_ms: u64,
    kissat_timeout_ms: u64,
    msolve_timeout_ms: u64,
    sat_conflict_cap: u64,
    worker_threads: usize,
}

fn run_triple_solvers(dimacs: &str, msolve_input: &str, limits: SolverLimits) -> (SatOut, SatOut, MsolveOut) {
    std::thread::scope(|s| {
        let h_cad = s.spawn(|| {
            run_sat_solver(
                "cadical",
                dimacs,
                limits.cadical_timeout_ms,
                limits.sat_conflict_cap,
            )
        });
        let h_kis = s.spawn(|| {
            run_sat_solver(
                "kissat",
                dimacs,
                limits.kissat_timeout_ms,
                limits.sat_conflict_cap,
            )
        });
        let ms = run_msolve(msolve_input, limits.msolve_timeout_ms);
        (h_cad.join().unwrap(), h_kis.join().unwrap(), ms)
    })
}

/// Generic bounded thread-pool parallel map using zero-dep `std::thread::scope`.
fn par_map<T, R, F>(items: Vec<T>, workers: usize, f: F) -> Vec<R>
where
    T: Send,
    R: Send,
    F: Fn(T) -> R + Sync,
{
    let n = items.len();
    if n == 0 {
        return Vec::new();
    }
    let threads = workers.max(1).min(n);
    let queue: Mutex<Vec<(usize, T)>> = Mutex::new(items.into_iter().enumerate().rev().collect());
    let results: Mutex<Vec<Option<R>>> = Mutex::new((0..n).map(|_| None).collect());

    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| loop {
                let job = {
                    let mut q = queue.lock().unwrap();
                    q.pop()
                };
                let Some((idx, item)) = job else {
                    break;
                };
                let res = f(item);
                results.lock().unwrap()[idx] = Some(res);
            });
        }
    });

    results
        .into_inner()
        .unwrap()
        .into_iter()
        .map(|o| o.unwrap())
        .collect()
}

fn parse_hex_u32(s: &str) -> u32 {
    let stripped = s
        .strip_prefix("0x")
        .or_else(|| s.strip_prefix("0X"))
        .unwrap_or(s);
    u32::from_str_radix(stripped, 16).expect("valid hex")
}

/// Sample a planted on-curve decomposition target Q = P_1 + ... + P_m with P_i in V_l \cap E.
fn sample_planted_on_curve(
    curve: &BinCurve,
    m: usize,
    l: usize,
    rng: &mut SplitMix64,
) -> (BinPoint, u32, Vec<u32>) {
    let sz = 1u32 << l;
    let mut on_pts: Vec<(u32, BinPoint)> = (1..sz)
        .filter_map(|x| curve.lift_x(x).map(|pt| (x, pt)))
        .collect();
    if on_pts.len() < 2
        && let Some(pt0) = curve.lift_x(0)
    {
        on_pts.push((0, pt0));
    }
    assert!(!on_pts.is_empty(), "no on-curve points in V_{l}");
    for _ in 0..5000 {
        let mut xs = Vec::with_capacity(m);
        let mut sum = BinPoint::Inf;
        for _ in 0..m {
            let (x, pt) = on_pts[rng.next_usize(on_pts.len())];
            let p = if (rng.next_u64() & 1) == 0 {
                pt
            } else {
                curve.neg(pt)
            };
            xs.push(x);
            sum = curve.add(sum, p);
        }
        if let BinPoint::Affine(xq, _) = sum
            && xq >= sz
        {
            return (sum, xq, xs);
        }
    }
    panic!("failed to sample planted on-curve target for m={m} l={l}");
}

/// Sample a pure twist-only target Q' = P'_1 + ... + P'_m on E' with P'_i in V_l \cap E'
/// and exact ground-truth class == SatTwistOnly (so no on-curve decomposition exists).
fn sample_twist_only(
    curve: &BinCurve,
    m: usize,
    l: usize,
    rng: &mut SplitMix64,
) -> (u32, Vec<u32>) {
    let sz = 1u32 << l;
    let twist = curve.twist_curve();
    let tw_pts: Vec<(u32, BinPoint)> = (1..sz)
        .filter(|&x| !curve.is_on_curve_x(x))
        .filter_map(|x| twist.lift_x(x).map(|pt| (x, pt)))
        .collect();
    assert!(!tw_pts.is_empty(), "no twist points in V_{l}");
    for _ in 0..5000 {
        let mut xs = Vec::with_capacity(m);
        let mut sum = BinPoint::Inf;
        for _ in 0..m {
            let (x, pt) = tw_pts[rng.next_usize(tw_pts.len())];
            let p = if (rng.next_u64() & 1) == 0 {
                pt
            } else {
                twist.neg(pt)
            };
            xs.push(x);
            sum = twist.add(sum, p);
        }
        if let BinPoint::Affine(xq, _) = sum
            && xq >= sz
            && !curve.is_on_curve_x(xq)
        {
            let gt = if m == 2 {
                mitm_classify_s3(curve, l, xq, false)
            } else {
                mitm_classify_s4(curve, l, xq, false, false)
            };
            if gt.class == GroundTruthClass::SatTwistOnly {
                return (xq, xs);
            }
        }
    }
    panic!("failed to sample SAT_TWIST_ONLY target for m={m} l={l}");
}

/// Sample an on-curve target Q in E(F_{2^n}) whose exact algebraic decomposition class is UNSAT_ALGEBRAIC.
fn sample_unsat_on_curve(
    curve: &BinCurve,
    m: usize,
    l: usize,
    rng: &mut SplitMix64,
    used: &mut Vec<u32>,
) -> u32 {
    let sz = 1u32 << l;
    let field_sz = 1u32 << curve.field.n;
    for _ in 0..20_000 {
        let xq = sz + (rng.next_u64() as u32 % (field_sz - sz));
        if used.contains(&xq) || !curve.is_on_curve_x(xq) {
            continue;
        }
        let gt = if m == 2 {
            mitm_classify_s3(curve, l, xq, false)
        } else {
            mitm_classify_s4(curve, l, xq, false, false)
        };
        if gt.class == GroundTruthClass::UnsatAlgebraic {
            used.push(xq);
            return xq;
        }
    }
    panic!("failed to sample UNSAT_ALGEBRAIC target for n={} m={m} l={l}", curve.field.n);
}

#[derive(Clone, Debug)]
struct LinearXorRow {
    k: usize,
    draw: usize,
    status: SolverStatus,
    d_solv: usize,
    basis_size: usize,
    wall_ms: f64,
    unique_witness_verified: bool,
}

#[derive(Clone, Debug)]
struct PlantedEcRow {
    curve_id: String,
    family: String,
    n: usize,
    m: usize,
    l: usize,
    xq: u32,
    cadical_status: SolverStatus,
    cadical_ec_verified: bool,
    cadical_conflicts: u64,
    cadical_wall_ms: f64,
    kissat_status: SolverStatus,
    kissat_ec_verified: bool,
    kissat_conflicts: u64,
    kissat_wall_ms: f64,
    msolve_status: SolverStatus,
    msolve_d_solv: usize,
    msolve_wall_ms: f64,
    mitm_verified: bool,
    mitm_ops: u64,
    mitm_wall_ms: f64,
}

#[derive(Clone, Debug)]
struct SideClassRow {
    curve_id: String,
    n: usize,
    m: usize,
    l: usize,
    xq: u32,
    gt_class: GroundTruthClass,
    alg_solutions: usize,
    on_curve_solutions: usize,
    cadical_status: SolverStatus,
    kissat_status: SolverStatus,
    msolve_status: SolverStatus,
    mitm_status: SolverStatus,
    all_4_agree: bool,
    cadical_wall_ms: f64,
    kissat_wall_ms: f64,
    msolve_wall_ms: f64,
    mitm_wall_ms: f64,
}

#[derive(Clone, Debug)]
struct BinaryRaceRow {
    curve_id: String,
    family: String,
    n: usize,
    m: usize,
    l: usize,
    draw: usize,
    xq: u32,
    enc: BinaryEncoding,
    cnf_vars: usize,
    cnf_clauses: usize,
    msolve_nvars: usize,
    cadical: SatOut,
    kissat: SatOut,
    msolve: MsolveOut,
    mitm_ops: u64,
    mitm_wall_ms: f64,
    all_unsat_agree: bool,
}

#[derive(Clone, Debug)]
struct TwistAblationRow {
    curve_id: String,
    n: usize,
    m: usize,
    l: usize,
    kind: String, // "SAT_TWIST_ONLY" or "SAT_ON_CURVE"
    xq: u32,
    direct_cadical: SolverStatus,
    direct_kissat: SolverStatus,
    direct_msolve: SolverStatus,
    emem_cadical: SolverStatus,
    emem_kissat: SolverStatus,
    emem_msolve: SolverStatus,
    direct_cadical_conflicts: u64,
    emem_cadical_conflicts: u64,
    emem_behavior_ok: bool,
}

#[derive(Clone, Debug)]
struct PrimeFpRow {
    curve_id: String,
    bits: usize,
    p: u64,
    order: u64,
    fb_size: usize,
    kind: String, // "SAT" or "UNSAT"
    draw: usize,
    xq: u64,
    cnf_vars: usize,
    cnf_clauses: usize,
    cadical: SatOut,
    kissat: SatOut,
    msolve: MsolveOut,
    mitm_is_sat: bool,
    mitm_ops: u64,
    mitm_wall_ms: f64,
    sat_witness_ec_verified: bool,
    all_4_agree: bool,
}

#[derive(Clone, Debug)]
struct PrimeRhoRow {
    curve_id: String,
    bits: usize,
    p: u64,
    order: u64,
    draw: usize,
    verified: bool,
    steps: u64,
    wall_ms: f64,
}

fn fmt_ols_json(fit: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"slope_se\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        fit.n, fit.slope, fit.intercept, fit.r2, fit.slope_se, fit.ci95_lo, fit.ci95_hi
    )
}

fn main() {
    let total_t0 = Instant::now();
    let args: Vec<String> = std::env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => panic!("unknown flag {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds");
    let out_path = out_path.expect("missing --out");
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let root: JsonVal = parse_json(&seeds_text);

    let lim_j = root.get("solver_limits");
    let limits = SolverLimits {
        cadical_timeout_ms: lim_j.get("cadical_timeout_ms").as_u64(),
        kissat_timeout_ms: lim_j.get("kissat_timeout_ms").as_u64(),
        msolve_timeout_ms: lim_j.get("msolve_timeout_ms").as_u64(),
        sat_conflict_cap: lim_j.get("sat_conflict_cap").as_u64(),
        worker_threads: lim_j.get("worker_threads").as_usize(),
    };

    let streams = root.get("streams");
    let mut rng_1a_xor = SplitMix64::new(streams.get("panel1a_linear_xor").as_u64());
    let mut rng_1a_ec = SplitMix64::new(streams.get("panel1a_planted_ec").as_u64());
    let mut rng_1b = SplitMix64::new(streams.get("panel1b_side_classified").as_u64());
    let mut rng_2_race = SplitMix64::new(streams.get("panel2_binary_race").as_u64());
    let mut rng_2_tw = SplitMix64::new(streams.get("panel2_twist_ablation").as_u64());
    let mut rng_3_fp = SplitMix64::new(streams.get("panel3_prime_field").as_u64());
    let mut rng_3_rho = SplitMix64::new(streams.get("panel3_pollard_rho").as_u64());

    let bin_specs: Vec<BinCurveSpec> = root
        .get("binary_curves")
        .as_arr()
        .iter()
        .map(|c| BinCurveSpec {
            id: c.get("id").as_str().to_string(),
            family: c.get("family").as_str().to_string(),
            n: c.get("n").as_usize(),
            poly: parse_hex_u32(c.get("poly_hex").as_str()),
            a: c.get("a").as_u64() as u32,
            b: c.get("b").as_u64() as u32,
            order: c.get("order").as_usize(),
        })
        .collect();

    let bin_curves: BTreeMap<String, (BinCurveSpec, BinCurve)> = bin_specs
        .iter()
        .map(|s| {
            let curve = BinCurve::new(s.n, s.poly, s.a, s.b);
            debug_assert_eq!(curve.count_points(), s.order);
            let _ = s.order;
            (s.id.clone(), (s.clone(), curve))
        })
        .collect();

    // =========================================================================
    // Build all deterministic job lists first (exact PRNG order), then execute
    // all panels concurrently across available cores (every solver single-threaded).
    // =========================================================================
    let p1 = root.get("panel1_params");
    let xor_dims: Vec<usize> = p1
        .get("linear_xor_dims")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let xor_draws = p1.get("linear_xor_draws_per_dim").as_usize();
    let mut xor_jobs = Vec::new();
    for k in xor_dims {
        for draw in 0..xor_draws {
            let (inp, planted) = generate_planted_linear_xor(k, &mut rng_1a_xor);
            xor_jobs.push((k, draw, inp, planted));
        }
    }

    let planted_s3_ls: Vec<usize> = p1
        .get("planted_s3_l_values")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let planted_s4_ls: Vec<usize> = p1
        .get("planted_s4_l_values")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let mut planted_jobs = Vec::new();
    for spec in &bin_specs {
        let (_, curve) = &bin_curves[&spec.id];
        for &l in &planted_s3_ls {
            let (q, xq, _xs) = sample_planted_on_curve(curve, 2, l, &mut rng_1a_ec);
            planted_jobs.push((spec.clone(), *curve, 2usize, l, q, xq));
        }
        for &l in &planted_s4_ls {
            let (q, xq, _xs) = sample_planted_on_curve(curve, 3, l, &mut rng_1a_ec);
            planted_jobs.push((spec.clone(), *curve, 3usize, l, q, xq));
        }
    }

    let sc_curves: Vec<String> = p1
        .get("side_classified_curves")
        .as_arr()
        .iter()
        .map(|v| v.as_str().to_string())
        .collect();
    let sc_s3_ls: Vec<usize> = p1
        .get("side_classified_s3_l_values")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let sc_s4_ls: Vec<usize> = p1
        .get("side_classified_s4_l_values")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let mut sc_jobs = Vec::new();
    for cid in &sc_curves {
        let (spec, curve) = &bin_curves[cid];
        let mut used_s3 = Vec::new();
        for &l in &sc_s3_ls {
            let (_, xq_on, _) = sample_planted_on_curve(curve, 2, l, &mut rng_1b);
            let (xq_tw, _) = sample_twist_only(curve, 2, l, &mut rng_1b);
            let xq_un = sample_unsat_on_curve(curve, 2, l, &mut rng_1b, &mut used_s3);
            for xq in [xq_on, xq_tw, xq_un] {
                sc_jobs.push((spec.clone(), *curve, 2usize, l, xq));
            }
        }
        let mut used_s4 = Vec::new();
        for &l in &sc_s4_ls {
            let (_, xq_on, _) = sample_planted_on_curve(curve, 3, l, &mut rng_1b);
            let (xq_tw, _) = sample_twist_only(curve, 3, l, &mut rng_1b);
            let xq_un = sample_unsat_on_curve(curve, 3, l, &mut rng_1b, &mut used_s4);
            for xq in [xq_on, xq_tw, xq_un] {
                sc_jobs.push((spec.clone(), *curve, 3usize, l, xq));
            }
        }
    }
    type ScJob = (BinCurveSpec, BinCurve, usize, usize, u32);
    let mut indexed_sc: Vec<(usize, ScJob)> = sc_jobs.into_iter().enumerate().collect();
    indexed_sc.sort_by_key(|a| std::cmp::Reverse((a.1.2, a.1.3, a.1.0.n)));

    let p2 = root.get("panel2_params");
    let s3_ls: Vec<usize> = p2
        .get("s3_l_values")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let s3_draws = p2.get("s3_unsat_draws_per_cell").as_usize();
    let s4_ls_small: Vec<usize> = p2
        .get("s4_l_values_n11_n13")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let s4_draws_small = p2.get("s4_unsat_draws_n11_n13").as_usize();
    let s4_ls_17: Vec<usize> = p2
        .get("s4_l_values_n17")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let s4_draws_17_34 = p2.get("s4_unsat_draws_n17_l3_l4").as_usize();
    let s4_draws_17_5 = p2.get("s4_unsat_draws_n17_l5").as_usize();

    let mut race_jobs = Vec::new();
    for spec in &bin_specs {
        let (_, curve) = &bin_curves[&spec.id];
        let mut used_s3 = Vec::new();
        for &l in &s3_ls {
            for draw in 0..s3_draws {
                let xq = sample_unsat_on_curve(curve, 2, l, &mut rng_2_race, &mut used_s3);
                for enc in BinaryEncoding::all() {
                    race_jobs.push((spec.clone(), *curve, 2usize, l, draw, xq, enc));
                }
            }
        }
        let mut used_s4 = Vec::new();
        let ls = if spec.n == 17 { &s4_ls_17 } else { &s4_ls_small };
        for &l in ls {
            let draws = if spec.n == 17 {
                if l == 5 { s4_draws_17_5 } else { s4_draws_17_34 }
            } else {
                s4_draws_small
            };
            for draw in 0..draws {
                let xq = sample_unsat_on_curve(curve, 3, l, &mut rng_2_race, &mut used_s4);
                for enc in BinaryEncoding::all() {
                    race_jobs.push((spec.clone(), *curve, 3usize, l, draw, xq, enc));
                }
            }
        }
    }
    type RaceJob = (BinCurveSpec, BinCurve, usize, usize, usize, u32, BinaryEncoding);
    let mut indexed_race: Vec<(usize, RaceJob)> = race_jobs.into_iter().enumerate().collect();
    indexed_race.sort_by_key(|a| std::cmp::Reverse((a.1.2, a.1.3, a.1.0.n)));

    let tw_s3_ls: Vec<usize> = p2
        .get("twist_ablation_s3_l")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let tw_s4_ls: Vec<usize> = p2
        .get("twist_ablation_s4_l")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let mut tw_jobs = Vec::new();
    for spec in &bin_specs {
        let (_, curve) = &bin_curves[&spec.id];
        for &l in &tw_s3_ls {
            let (xq_tw, _) = sample_twist_only(curve, 2, l, &mut rng_2_tw);
            let (_, xq_on, _) = sample_planted_on_curve(curve, 2, l, &mut rng_2_tw);
            tw_jobs.push((spec.clone(), *curve, 2usize, l, "SAT_TWIST_ONLY".to_string(), xq_tw));
            tw_jobs.push((spec.clone(), *curve, 2usize, l, "SAT_ON_CURVE".to_string(), xq_on));
        }
        for &l in &tw_s4_ls {
            let (xq_tw, _) = sample_twist_only(curve, 3, l, &mut rng_2_tw);
            let (_, xq_on, _) = sample_planted_on_curve(curve, 3, l, &mut rng_2_tw);
            tw_jobs.push((spec.clone(), *curve, 3usize, l, "SAT_TWIST_ONLY".to_string(), xq_tw));
            tw_jobs.push((spec.clone(), *curve, 3usize, l, "SAT_ON_CURVE".to_string(), xq_on));
        }
    }

    let p3 = root.get("panel3_params");
    let fp_specs: Vec<FpCurveSpec> = p3
        .get("prime_curves")
        .as_arr()
        .iter()
        .map(|c| FpCurveSpec {
            id: c.get("id").as_str().to_string(),
            bits: c.get("bits").as_usize(),
            p: c.get("p").as_u64(),
            a: c.get("a").as_u64(),
            b: c.get("b").as_u64(),
            order: c.get("order").as_u64(),
            fb_size: c.get("fb_size").as_usize(),
        })
        .collect();
    let fp_sat_draws = p3.get("sat_draws_per_curve").as_usize();
    let fp_unsat_draws = p3.get("unsat_draws_per_curve").as_usize();
    let fp_rho_draws = p3.get("rho_draws_per_curve").as_usize();

    let mut fp_jobs = Vec::new();
    let mut rho_rows = Vec::new();
    for spec in &fp_specs {
        let curve = FpCurve::new(spec.p, spec.a, spec.b, spec.order);
        let fb = curve.build_factor_base(spec.fb_size);
        let g_pt = curve.lift_x(fb[0]).unwrap();
        let mut used_sat = Vec::new();
        for draw in 0..fp_sat_draws {
            let mut chosen = None;
            for _ in 0..1000 {
                let x1 = fb[rng_3_fp.next_usize(fb.len())];
                let x2 = fb[rng_3_fp.next_usize(fb.len())];
                let p1 = curve.lift_x(x1).unwrap();
                let p2 = curve.lift_x(x2).unwrap();
                let q = curve.add(p1, p2);
                if let FpPoint::Affine(xq, _) = q
                    && !used_sat.contains(&xq)
                {
                    used_sat.push(xq);
                    chosen = Some((q, xq));
                    break;
                }
            }
            let (q, xq) = chosen.expect("planted F_p SAT");
            fp_jobs.push((spec.clone(), curve, fb.clone(), "SAT".to_string(), draw, q, xq));
        }
        let mut used_un = Vec::new();
        for draw in 0..fp_unsat_draws {
            let mut chosen = None;
            for _ in 0..2000 {
                let k = 2 + (rng_3_fp.next_u64() % (spec.order - 3));
                let q = curve.mul_scalar(g_pt, k);
                if let FpPoint::Affine(xq, _) = q
                    && !used_un.contains(&xq)
                    && !mitm_s3_fp(&curve, &fb, q).is_sat
                {
                    used_un.push(xq);
                    chosen = Some((q, xq));
                    break;
                }
            }
            let (q, xq) = chosen.expect("F_p UNSAT");
            fp_jobs.push((spec.clone(), curve, fb.clone(), "UNSAT".to_string(), draw, q, xq));
        }
        for draw in 0..fp_rho_draws {
            let k = 2 + (rng_3_rho.next_u64() % (spec.order - 3));
            let target = curve.mul_scalar(g_pt, k);
            let rho = pollard_rho_fp(&curve, g_pt, target, &mut rng_3_rho);
            rho_rows.push(PrimeRhoRow {
                curve_id: spec.id.clone(),
                bits: spec.bits,
                p: spec.p,
                order: spec.order,
                draw,
                verified: rho.verified,
                steps: rho.steps,
                wall_ms: rho.wall_ms,
            });
        }
    }

    // Execute all panels concurrently via `std::thread::scope`!
    let (linear_xor_rows, planted_ec_rows, side_class_rows, race_rows, twist_ablation_rows, fp_rows) =
        std::thread::scope(|s| {
            let h_xor = s.spawn(|| {
                par_map(xor_jobs, 4, |(k, draw, inp, planted)| {
                    let ms = run_msolve(&inp, limits.msolve_timeout_ms);
                    let unique_witness_verified = ms.status == SolverStatus::Sat
                        && ms.gb_polys.len() == k
                        && ms
                            .gb_polys
                            .iter()
                            .all(|p| eval_gf2_msolve_poly(p, &planted) == 0);
                    LinearXorRow {
                        k,
                        draw,
                        status: ms.status,
                        d_solv: ms.d_solv,
                        basis_size: ms.gb_polys.len(),
                        wall_ms: ms.wall_ms,
                        unique_witness_verified,
                    }
                })
            });

            let h_pl = s.spawn(|| {
                par_map(planted_jobs, 4, |(spec, curve, m, l, q, xq)| {
                    let enc = if m == 2 {
                        encode_binary_s3(&curve, l, xq, BinaryEncoding::EMem)
                    } else {
                        encode_binary_s4(&curve, l, xq, BinaryEncoding::EMem)
                    };
                    let (cad, kis, ms) = run_triple_solvers(&enc.dimacs, &enc.msolve_input, limits);
                    let mitm = if m == 2 {
                        mitm_classify_s3(&curve, l, xq, true)
                    } else {
                        mitm_classify_s4(&curve, l, xq, true, false)
                    };
                    let verify_sat = |sat: &SatOut| -> bool {
                        if sat.status != SolverStatus::Sat {
                            return false;
                        }
                        let xs = extract_x_values(&sat.model, &enc.x_cnf_vars);
                        if m == 2 {
                            curve.verify_s3_on_curve(xs[0], xs[1], q)
                        } else {
                            curve.verify_s4_on_curve(xs[0], xs[1], xs[2], q)
                        }
                    };
                    let mitm_verified = mitm
                        .witness_on_curve
                        .as_ref()
                        .map(|w| {
                            if m == 2 {
                                curve.verify_s3_on_curve(w[0], w[1], q)
                            } else {
                                curve.verify_s4_on_curve(w[0], w[1], w[2], q)
                            }
                        })
                        .unwrap_or(false);
                    PlantedEcRow {
                        curve_id: spec.id,
                        family: spec.family,
                        n: spec.n,
                        m,
                        l,
                        xq,
                        cadical_status: cad.status,
                        cadical_ec_verified: verify_sat(&cad),
                        cadical_conflicts: cad.conflicts,
                        cadical_wall_ms: cad.wall_ms,
                        kissat_status: kis.status,
                        kissat_ec_verified: verify_sat(&kis),
                        kissat_conflicts: kis.conflicts,
                        kissat_wall_ms: kis.wall_ms,
                        msolve_status: ms.status,
                        msolve_d_solv: ms.d_solv,
                        msolve_wall_ms: ms.wall_ms,
                        mitm_verified,
                        mitm_ops: mitm.mitm_ops,
                        mitm_wall_ms: mitm.wall_ms,
                    }
                })
            });

            let h_sc = s.spawn(|| {
                let sc_pairs = par_map(indexed_sc, limits.worker_threads, |(orig_idx, (spec, curve, m, l, xq))| {
                    let gt = if m == 2 {
                        mitm_classify_s3(&curve, l, xq, false)
                    } else {
                        mitm_classify_s4(&curve, l, xq, false, false)
                    };
                    let enc = if m == 2 {
                        encode_binary_s3(&curve, l, xq, BinaryEncoding::Direct)
                    } else {
                        encode_binary_s4(&curve, l, xq, BinaryEncoding::Direct)
                    };
                    let (cad, kis, ms) = run_triple_solvers(&enc.dimacs, &enc.msolve_input, limits);
                    let mitm_status = if gt.class.is_alg_sat() {
                        SolverStatus::Sat
                    } else {
                        SolverStatus::Unsat
                    };
                    let all_4_agree = cad.status == mitm_status
                        && kis.status == mitm_status
                        && ms.status == mitm_status;
                    (
                        orig_idx,
                        SideClassRow {
                            curve_id: spec.id,
                            n: spec.n,
                            m,
                            l,
                            xq,
                            gt_class: gt.class,
                            alg_solutions: gt.total_alg_solutions,
                            on_curve_solutions: gt.on_curve_solutions,
                            cadical_status: cad.status,
                            kissat_status: kis.status,
                            msolve_status: ms.status,
                            mitm_status,
                            all_4_agree,
                            cadical_wall_ms: cad.wall_ms,
                            kissat_wall_ms: kis.wall_ms,
                            msolve_wall_ms: ms.wall_ms,
                            mitm_wall_ms: gt.wall_ms,
                        },
                    )
                });
                let mut ordered: Vec<Option<SideClassRow>> = vec![None; sc_pairs.len()];
                for (idx, row) in sc_pairs {
                    ordered[idx] = Some(row);
                }
                ordered.into_iter().map(|o| o.unwrap()).collect::<Vec<_>>()
            });

            let h_race = s.spawn(|| {
                let race_out_pairs = par_map(
                    indexed_race,
                    limits.worker_threads * 2,
                    |(orig_idx, (spec, curve, m, l, draw, xq, enc))| {
                        let encoded = if m == 2 {
                            encode_binary_s3(&curve, l, xq, enc)
                        } else {
                            encode_binary_s4(&curve, l, xq, enc)
                        };
                        let mitm = if m == 2 {
                            mitm_classify_s3(&curve, l, xq, enc.has_emem())
                        } else {
                            mitm_classify_s4(&curve, l, xq, enc.has_emem(), enc.has_sym())
                        };
                        let (cad, kis, ms) =
                            run_triple_solvers(&encoded.dimacs, &encoded.msolve_input, limits);
                        let all_unsat_agree = cad.status == SolverStatus::Unsat
                            && kis.status == SolverStatus::Unsat
                            && ms.status == SolverStatus::Unsat
                            && mitm.class == GroundTruthClass::UnsatAlgebraic;
                        (
                            orig_idx,
                            BinaryRaceRow {
                                curve_id: spec.id,
                                family: spec.family,
                                n: spec.n,
                                m,
                                l,
                                draw,
                                xq,
                                enc,
                                cnf_vars: encoded.cnf_vars,
                                cnf_clauses: encoded.cnf_clauses,
                                msolve_nvars: encoded.msolve_nvars,
                                cadical: cad,
                                kissat: kis,
                                msolve: ms,
                                mitm_ops: mitm.mitm_ops,
                                mitm_wall_ms: mitm.wall_ms,
                                all_unsat_agree,
                            },
                        )
                    },
                );
                let mut ordered: Vec<Option<BinaryRaceRow>> = vec![None; race_out_pairs.len()];
                for (idx, row) in race_out_pairs {
                    ordered[idx] = Some(row);
                }
                ordered.into_iter().map(|o| o.unwrap()).collect::<Vec<_>>()
            });

            let h_tw = s.spawn(|| {
                par_map(tw_jobs, 4, |(spec, curve, m, l, kind, xq)| {
                    let enc_dir = if m == 2 {
                        encode_binary_s3(&curve, l, xq, BinaryEncoding::Direct)
                    } else {
                        encode_binary_s4(&curve, l, xq, BinaryEncoding::Direct)
                    };
                    let enc_em = if m == 2 {
                        encode_binary_s3(&curve, l, xq, BinaryEncoding::EMem)
                    } else {
                        encode_binary_s4(&curve, l, xq, BinaryEncoding::EMem)
                    };
                    let (dc, dk, dm) = run_triple_solvers(&enc_dir.dimacs, &enc_dir.msolve_input, limits);
                    let (ec, ek, em) = run_triple_solvers(&enc_em.dimacs, &enc_em.msolve_input, limits);
                    let emem_behavior_ok = if kind == "SAT_TWIST_ONLY" {
                        dc.status == SolverStatus::Sat
                            && dk.status == SolverStatus::Sat
                            && dm.status == SolverStatus::Sat
                            && ec.status == SolverStatus::Unsat
                            && ek.status == SolverStatus::Unsat
                            && em.status == SolverStatus::Unsat
                    } else {
                        dc.status == SolverStatus::Sat
                            && dk.status == SolverStatus::Sat
                            && dm.status == SolverStatus::Sat
                            && ec.status == SolverStatus::Sat
                            && ek.status == SolverStatus::Sat
                            && em.status == SolverStatus::Sat
                    };
                    TwistAblationRow {
                        curve_id: spec.id,
                        n: spec.n,
                        m,
                        l,
                        kind,
                        xq,
                        direct_cadical: dc.status,
                        direct_kissat: dk.status,
                        direct_msolve: dm.status,
                        emem_cadical: ec.status,
                        emem_kissat: ek.status,
                        emem_msolve: em.status,
                        direct_cadical_conflicts: dc.conflicts,
                        emem_cadical_conflicts: ec.conflicts,
                        emem_behavior_ok,
                    }
                })
            });

            let h_fp = s.spawn(|| {
                par_map(fp_jobs, 6, |(spec, curve, fb, kind, draw, q, xq)| {
                    let mitm = mitm_s3_fp(&curve, &fb, q);
                    let enc = encode_fp_s3(&curve, spec.bits, &fb, xq);
                    let (cad, kis, ms) = run_triple_solvers(&enc.dimacs, &enc.msolve_input, limits);
                    let expected = if mitm.is_sat {
                        SolverStatus::Sat
                    } else {
                        SolverStatus::Unsat
                    };
                    let sat_witness_ec_verified = if mitm.is_sat {
                        let cad_ok = if cad.status == SolverStatus::Sat {
                            let (x1, x2) = extract_fp_x(&cad.model, &enc.x1_vars, &enc.x2_vars);
                            curve.verify_s3_on_curve(x1, x2, q)
                        } else {
                            false
                        };
                        let kis_ok = if kis.status == SolverStatus::Sat {
                            let (x1, x2) = extract_fp_x(&kis.model, &enc.x1_vars, &enc.x2_vars);
                            curve.verify_s3_on_curve(x1, x2, q)
                        } else {
                            false
                        };
                        cad_ok && kis_ok && mitm.ec_verified
                    } else {
                        true
                    };
                    let all_4_agree = cad.status == expected
                        && kis.status == expected
                        && ms.status == expected;
                    PrimeFpRow {
                        curve_id: spec.id,
                        bits: spec.bits,
                        p: spec.p,
                        order: spec.order,
                        fb_size: spec.fb_size,
                        kind,
                        draw,
                        xq,
                        cnf_vars: enc.cnf_vars,
                        cnf_clauses: enc.cnf_clauses,
                        cadical: cad,
                        kissat: kis,
                        msolve: ms,
                        mitm_is_sat: mitm.is_sat,
                        mitm_ops: mitm.mitm_ops,
                        mitm_wall_ms: mitm.wall_ms,
                        sat_witness_ec_verified,
                        all_4_agree,
                    }
                })
            });

            (
                h_xor.join().unwrap(),
                h_pl.join().unwrap(),
                h_sc.join().unwrap(),
                h_race.join().unwrap(),
                h_tw.join().unwrap(),
                h_fp.join().unwrap(),
            )
        });

    // =========================================================================
    // Compute Summaries & OLS Scaling Exponents
    // =========================================================================
    let xor_total = linear_xor_rows.len();
    let xor_pass = linear_xor_rows
        .iter()
        .filter(|r| r.unique_witness_verified && r.d_solv <= 1)
        .count();
    let xor_max_df4 = linear_xor_rows.iter().map(|r| r.d_solv).max().unwrap_or(0);
    let xor_mean_ms = mean(&linear_xor_rows.iter().map(|r| r.wall_ms).collect::<Vec<_>>());

    let planted_total = planted_ec_rows.len();
    let planted_all_verified = planted_ec_rows
        .iter()
        .filter(|r| {
            r.cadical_ec_verified
                && r.kissat_ec_verified
                && r.msolve_status == SolverStatus::Sat
                && r.mitm_verified
        })
        .count();

    let sc_total = side_class_rows.len();
    let sc_agree = side_class_rows.iter().filter(|r| r.all_4_agree).count();
    let sc_censored = side_class_rows
        .iter()
        .filter(|r| {
            r.cadical_status == SolverStatus::Censored
                || r.kissat_status == SolverStatus::Censored
                || r.msolve_status == SolverStatus::Censored
        })
        .count();
    let sc_uncensored_discrepancies = side_class_rows
        .iter()
        .filter(|r| {
            (r.cadical_status != SolverStatus::Censored && r.cadical_status != r.mitm_status)
                || (r.kissat_status != SolverStatus::Censored && r.kissat_status != r.mitm_status)
                || (r.msolve_status != SolverStatus::Censored && r.msolve_status != r.mitm_status)
        })
        .count();

    let race_total = race_rows.len();
    let race_all_unsat_agree = race_rows.iter().filter(|r| r.all_unsat_agree).count();
    let race_uncensored_discrepancies = race_rows
        .iter()
        .filter(|r| {
            (r.cadical.status != SolverStatus::Censored && r.cadical.status != SolverStatus::Unsat)
                || (r.kissat.status != SolverStatus::Censored && r.kissat.status != SolverStatus::Unsat)
                || (r.msolve.status != SolverStatus::Censored && r.msolve.status != SolverStatus::Unsat)
        })
        .count();
    let race_censored_cadical = race_rows
        .iter()
        .filter(|r| r.cadical.status == SolverStatus::Censored)
        .count();
    let race_censored_kissat = race_rows
        .iter()
        .filter(|r| r.kissat.status == SolverStatus::Censored)
        .count();
    let race_censored_msolve = race_rows
        .iter()
        .filter(|r| r.msolve.status == SolverStatus::Censored)
        .count();

    let mitm_beats_all_count = race_rows
        .iter()
        .filter(|r| {
            r.mitm_wall_ms < r.cadical.wall_ms
                && r.mitm_wall_ms < r.kissat.wall_ms
                && r.mitm_wall_ms < r.msolve.wall_ms
        })
        .count();

    // Cell summaries grouped by (m, n, l, enc)
    let mut cell_groups: BTreeMap<(usize, usize, usize, &str), Vec<&BinaryRaceRow>> = BTreeMap::new();
    for r in &race_rows {
        cell_groups
            .entry((r.m, r.n, r.l, r.enc.as_str()))
            .or_default()
            .push(r);
    }

    // Track peak SAT-vs-msolve wall ratio (testing >= 10x H-ICPERF-c9380d discriminator)
    let mut peak_cadical_over_msolve = 0.0f64;
    let mut peak_kissat_over_msolve = 0.0f64;
    let mut peak_best_cdcl_over_msolve = 0.0f64;
    let mut peak_gap_cell = String::new();
    let mut cells_ge_10x_cdcl_over_f4 = 0usize;

    let mut cell_summary_json = Vec::new();
    for ((m, n, l, enc), rows) in &cell_groups {
        let cad_ms = mean(&rows.iter().map(|r| r.cadical.wall_ms).collect::<Vec<_>>());
        let kis_ms = mean(&rows.iter().map(|r| r.kissat.wall_ms).collect::<Vec<_>>());
        let ms_ms = mean(&rows.iter().map(|r| r.msolve.wall_ms).collect::<Vec<_>>());
        let mitm_ms = mean(&rows.iter().map(|r| r.mitm_wall_ms).collect::<Vec<_>>());
        let cad_cf = mean(&rows.iter().map(|r| r.cadical.conflicts as f64).collect::<Vec<_>>());
        let kis_cf = mean(&rows.iter().map(|r| r.kissat.conflicts as f64).collect::<Vec<_>>());
        let ms_df4 = mean(&rows.iter().map(|r| r.msolve.d_solv as f64).collect::<Vec<_>>());
        let ms_cells = mean(&rows.iter().map(|r| r.msolve.peak_cells as f64).collect::<Vec<_>>());
        let mitm_ops = mean(&rows.iter().map(|r| r.mitm_ops as f64).collect::<Vec<_>>());
        let best_cdcl_ms = cad_ms.min(kis_ms);
        let ratio_cad_ms = cad_ms / ms_ms.max(1e-6);
        let ratio_kis_ms = kis_ms / ms_ms.max(1e-6);
        let ratio_best_cdcl_ms = best_cdcl_ms / ms_ms.max(1e-6);
        if ratio_cad_ms > peak_cadical_over_msolve {
            peak_cadical_over_msolve = ratio_cad_ms;
        }
        if ratio_kis_ms > peak_kissat_over_msolve {
            peak_kissat_over_msolve = ratio_kis_ms;
        }
        if ratio_best_cdcl_ms > peak_best_cdcl_over_msolve {
            peak_best_cdcl_over_msolve = ratio_best_cdcl_ms;
            peak_gap_cell = format!("m={m},n={n},l={l},enc={enc}");
        }
        if ratio_best_cdcl_ms >= 10.0 {
            cells_ge_10x_cdcl_over_f4 += 1;
        }
        cell_summary_json.push(format!(
            "{{\"m\":{m},\"n\":{n},\"l\":{l},\"enc\":{},\"count\":{},\"cadical_ms\":{:.3},\"kissat_ms\":{:.3},\"msolve_ms\":{:.3},\"mitm_ms\":{:.5},\"cadical_conflicts\":{:.1},\"kissat_conflicts\":{:.1},\"msolve_d_solv\":{:.2},\"msolve_peak_cells\":{:.1},\"mitm_ops\":{:.1},\"cadical_over_msolve\":{:.3},\"kissat_over_msolve\":{:.3},\"best_cdcl_over_msolve\":{:.3},\"msolve_over_mitm\":{:.1},\"best_cdcl_over_mitm\":{:.1}}}",
            json_escape(enc),
            rows.len(),
            cad_ms,
            kis_ms,
            ms_ms,
            mitm_ms,
            cad_cf,
            kis_cf,
            ms_df4,
            ms_cells,
            mitm_ops,
            ratio_cad_ms,
            ratio_kis_ms,
            ratio_best_cdcl_ms,
            ms_ms / mitm_ms.max(1e-6),
            best_cdcl_ms / mitm_ms.max(1e-6),
        ));
    }

    // Compute exact E-membership and symmetrisation reduction factors (direct / enc) on paired UNSAT targets!
    let mut paired_map: BTreeMap<(String, usize, usize, usize), BTreeMap<&str, &BinaryRaceRow>> =
        BTreeMap::new();
    for r in &race_rows {
        paired_map
            .entry((r.curve_id.clone(), r.m, r.l, r.draw))
            .or_default()
            .insert(r.enc.as_str(), r);
    }

    let mut emem_cf_ratios_s4 = Vec::new();
    let mut emem_wall_ratios_s4 = Vec::new();
    let mut sym_cf_ratios_s4 = Vec::new();
    let mut sym_wall_ratios_s4 = Vec::new();
    let mut sym_emem_cf_ratios_s4 = Vec::new();
    let mut sym_emem_wall_ratios_s4 = Vec::new();
    let mut emem_cf_ratios_s3 = Vec::new();
    let mut sym_cf_ratios_s3 = Vec::new();

    for ((_cid, m, _l, _draw), encs) in &paired_map {
        let Some(dir) = encs.get("direct") else { continue };
        if let Some(em) = encs.get("emem") {
            let cf_r = (dir.cadical.conflicts.max(1) as f64) / (em.cadical.conflicts.max(1) as f64);
            let wl_r = dir.cadical.wall_ms / em.cadical.wall_ms.max(1e-6);
            if *m == 3 {
                emem_cf_ratios_s4.push(cf_r);
                emem_wall_ratios_s4.push(wl_r);
            } else {
                emem_cf_ratios_s3.push(cf_r);
            }
        }
        if let Some(sy) = encs.get("sym") {
            let cf_r = (dir.cadical.conflicts.max(1) as f64) / (sy.cadical.conflicts.max(1) as f64);
            let wl_r = dir.cadical.wall_ms / sy.cadical.wall_ms.max(1e-6);
            if *m == 3 {
                sym_cf_ratios_s4.push(cf_r);
                sym_wall_ratios_s4.push(wl_r);
            } else {
                sym_cf_ratios_s3.push(cf_r);
            }
        }
        if let Some(se) = encs.get("sym_emem")
            && *m == 3
        {
            let cf_r = (dir.cadical.conflicts.max(1) as f64) / (se.cadical.conflicts.max(1) as f64);
            let wl_r = dir.cadical.wall_ms / se.cadical.wall_ms.max(1e-6);
            sym_emem_cf_ratios_s4.push(cf_r);
            sym_emem_wall_ratios_s4.push(wl_r);
        }
    }

    // OLS scaling exponents alpha in log2(cost) vs l for every (m, enc, metric)
    let mut ols_entries = Vec::new();
    for m in [2usize, 3usize] {
        for enc in BinaryEncoding::all() {
            let sub: Vec<&BinaryRaceRow> = race_rows
                .iter()
                .filter(|r| r.m == m && r.enc == enc)
                .collect();
            let xs: Vec<f64> = sub.iter().map(|r| r.l as f64).collect();
            let y_cad_cf: Vec<f64> = sub
                .iter()
                .map(|r| (r.cadical.conflicts.max(1) as f64).log2())
                .collect();
            let y_kis_cf: Vec<f64> = sub
                .iter()
                .map(|r| (r.kissat.conflicts.max(1) as f64).log2())
                .collect();
            let y_cad_ms: Vec<f64> = sub.iter().map(|r| r.cadical.wall_ms.max(1e-4).log2()).collect();
            let y_kis_ms: Vec<f64> = sub.iter().map(|r| r.kissat.wall_ms.max(1e-4).log2()).collect();
            let y_ms_cells: Vec<f64> = sub
                .iter()
                .map(|r| (r.msolve.peak_cells.max(1) as f64).log2())
                .collect();
            let y_ms_ms: Vec<f64> = sub.iter().map(|r| r.msolve.wall_ms.max(1e-4).log2()).collect();
            let y_mitm_ops: Vec<f64> = sub
                .iter()
                .map(|r| (r.mitm_ops.max(1) as f64).log2())
                .collect();

            ols_entries.push(format!(
                "{{\"m\":{m},\"enc\":{},\"sub_rho_threshold\":{:.3},\"cadical_conflicts\":{},\"kissat_conflicts\":{},\"cadical_wall_ms\":{},\"kissat_wall_ms\":{},\"msolve_peak_cells\":{},\"msolve_wall_ms\":{},\"mitm_ops\":{}}}",
                json_escape(enc.as_str()),
                (m as f64) / 2.0 - 1.0,
                fmt_ols_json(&ols_fit(&xs, &y_cad_cf)),
                fmt_ols_json(&ols_fit(&xs, &y_kis_cf)),
                fmt_ols_json(&ols_fit(&xs, &y_cad_ms)),
                fmt_ols_json(&ols_fit(&xs, &y_kis_ms)),
                fmt_ols_json(&ols_fit(&xs, &y_ms_cells)),
                fmt_ols_json(&ols_fit(&xs, &y_ms_ms)),
                fmt_ols_json(&ols_fit(&xs, &y_mitm_ops)),
            ));
        }
    }

    // Per-n S_4 OLS for n in {11, 13, 17} to show clean fixed-curve scaling!
    let mut ols_s4_by_n = Vec::new();
    for n_val in [11usize, 13usize, 17usize] {
        for enc in BinaryEncoding::all() {
            let sub: Vec<&BinaryRaceRow> = race_rows
                .iter()
                .filter(|r| r.m == 3 && r.n == n_val && r.enc == enc)
                .collect();
            let xs: Vec<f64> = sub.iter().map(|r| r.l as f64).collect();
            let y_cad_cf: Vec<f64> = sub
                .iter()
                .map(|r| (r.cadical.conflicts.max(1) as f64).log2())
                .collect();
            let y_kis_cf: Vec<f64> = sub
                .iter()
                .map(|r| (r.kissat.conflicts.max(1) as f64).log2())
                .collect();
            let y_ms_cells: Vec<f64> = sub
                .iter()
                .map(|r| (r.msolve.peak_cells.max(1) as f64).log2())
                .collect();
            let y_ms_ms: Vec<f64> = sub.iter().map(|r| r.msolve.wall_ms.max(1e-4).log2()).collect();
            ols_s4_by_n.push(format!(
                "{{\"n\":{n_val},\"enc\":{},\"cadical_conflicts\":{},\"kissat_conflicts\":{},\"msolve_peak_cells\":{},\"msolve_wall_ms\":{}}}",
                json_escape(enc.as_str()),
                fmt_ols_json(&ols_fit(&xs, &y_cad_cf)),
                fmt_ols_json(&ols_fit(&xs, &y_kis_cf)),
                fmt_ols_json(&ols_fit(&xs, &y_ms_cells)),
                fmt_ols_json(&ols_fit(&xs, &y_ms_ms)),
            ));
        }
    }

    // Twist ablation summary
    let tw_total = twist_ablation_rows.len();
    let tw_only_total = twist_ablation_rows
        .iter()
        .filter(|r| r.kind == "SAT_TWIST_ONLY")
        .count();
    let tw_only_eliminated = twist_ablation_rows
        .iter()
        .filter(|r| r.kind == "SAT_TWIST_ONLY" && r.emem_behavior_ok)
        .count();
    let on_curve_total = twist_ablation_rows
        .iter()
        .filter(|r| r.kind == "SAT_ON_CURVE")
        .count();
    let on_curve_preserved = twist_ablation_rows
        .iter()
        .filter(|r| r.kind == "SAT_ON_CURVE" && r.emem_behavior_ok)
        .count();

    // Panel 3 summaries
    let fp_total = fp_rows.len();
    let fp_all_4_agree = fp_rows.iter().filter(|r| r.all_4_agree).count();
    let fp_sat_verified = fp_rows
        .iter()
        .filter(|r| r.kind == "SAT" && r.sat_witness_ec_verified)
        .count();
    let fp_sat_total = fp_rows.iter().filter(|r| r.kind == "SAT").count();
    let fp_rho_verified = rho_rows.iter().filter(|r| r.verified).count();

    let mut fp_by_bits_json = Vec::new();
    let mut b10_cad_over_mitm = 0.0f64;
    let mut b10_kis_over_mitm = 0.0f64;
    let mut b10_ms_over_mitm = 0.0f64;
    for spec in &fp_specs {
        let sub: Vec<&PrimeFpRow> = fp_rows.iter().filter(|r| r.bits == spec.bits).collect();
        let cad_ms = mean(&sub.iter().map(|r| r.cadical.wall_ms).collect::<Vec<_>>());
        let kis_ms = mean(&sub.iter().map(|r| r.kissat.wall_ms).collect::<Vec<_>>());
        let ms_ms = mean(&sub.iter().map(|r| r.msolve.wall_ms).collect::<Vec<_>>());
        let mitm_ms = mean(&sub.iter().map(|r| r.mitm_wall_ms).collect::<Vec<_>>());
        let cad_cf = mean(&sub.iter().map(|r| r.cadical.conflicts as f64).collect::<Vec<_>>());
        let kis_cf = mean(&sub.iter().map(|r| r.kissat.conflicts as f64).collect::<Vec<_>>());
        let ms_df4 = mean(&sub.iter().map(|r| r.msolve.d_solv as f64).collect::<Vec<_>>());
        let ms_cells = mean(&sub.iter().map(|r| r.msolve.peak_cells as f64).collect::<Vec<_>>());
        let cnf_vars = sub[0].cnf_vars;
        let cnf_clauses = sub[0].cnf_clauses;
        let rsub: Vec<&PrimeRhoRow> = rho_rows.iter().filter(|r| r.bits == spec.bits).collect();
        let rho_steps = mean(&rsub.iter().map(|r| r.steps as f64).collect::<Vec<_>>());
        let rho_ms = mean(&rsub.iter().map(|r| r.wall_ms).collect::<Vec<_>>());
        let cad_ratio = cad_ms / mitm_ms.max(1e-6);
        let kis_ratio = kis_ms / mitm_ms.max(1e-6);
        let ms_ratio = ms_ms / mitm_ms.max(1e-6);
        if spec.bits == 10 {
            b10_cad_over_mitm = cad_ratio;
            b10_kis_over_mitm = kis_ratio;
            b10_ms_over_mitm = ms_ratio;
        }
        fp_by_bits_json.push(format!(
            "{{\"curve_id\":{},\"bits\":{},\"p\":{},\"order\":{},\"fb_size\":{},\"cnf_vars\":{},\"cnf_clauses\":{},\"cadical_ms\":{:.3},\"kissat_ms\":{:.3},\"msolve_ms\":{:.3},\"mitm_ms\":{:.5},\"cadical_conflicts\":{:.1},\"kissat_conflicts\":{:.1},\"msolve_d_solv\":{:.2},\"msolve_peak_cells\":{:.1},\"cadical_over_mitm\":{:.1},\"kissat_over_mitm\":{:.1},\"msolve_over_mitm\":{:.1},\"rho_mean_steps\":{:.1},\"rho_mean_ms\":{:.5}}}",
            json_escape(&spec.id),
            spec.bits,
            spec.p,
            spec.order,
            spec.fb_size,
            cnf_vars,
            cnf_clauses,
            cad_ms,
            kis_ms,
            ms_ms,
            mitm_ms,
            cad_cf,
            kis_cf,
            ms_df4,
            ms_cells,
            cad_ratio,
            kis_ratio,
            ms_ratio,
            rho_steps,
            rho_ms,
        ));
    }

    let total_wall_s = total_t0.elapsed().as_secs_f64();

    // =========================================================================
    // Serialize Complete JSON Report
    // =========================================================================
    let mut json = String::with_capacity(256 * 1024);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"BIN-PRIME-PDP-SAT-F4-CLOSURE-20261225\",\n");
    json.push_str("  \"experiment_id\": \"EXP-BPPD-001\",\n");
    json.push_str("  \"transfers_to_prime_field_fp\": false,\n");
    json.push_str(&format!("  \"total_wall_s\": {:.4},\n", total_wall_s));

    // Panel 1 Summary
    json.push_str(&format!(
        "  \"panel1_summary\": {{\"linear_xor_total\":{xor_total},\"linear_xor_pass\":{xor_pass},\"linear_xor_max_d_solv\":{xor_max_df4},\"linear_xor_mean_ms\":{xor_mean_ms:.3},\"planted_ec_total\":{planted_total},\"planted_ec_all_4_verified\":{planted_all_verified},\"side_classified_total\":{sc_total},\"side_classified_all_4_agree\":{sc_agree},\"side_classified_censored\":{sc_censored},\"side_classified_uncensored_discrepancies\":{sc_uncensored_discrepancies}}},\n"
    ));

    // Panel 2 Summary
    json.push_str(&format!(
        "  \"panel2_summary\": {{\"race_total_runs\":{race_total},\"race_all_unsat_agree\":{race_all_unsat_agree},\"race_uncensored_discrepancies\":{race_uncensored_discrepancies},\"race_censored_cadical\":{race_censored_cadical},\"race_censored_kissat\":{race_censored_kissat},\"race_censored_msolve\":{race_censored_msolve},\"mitm_beats_all_solvers_count\":{mitm_beats_all_count},\"peak_cadical_over_msolve\":{peak_cadical_over_msolve:.3},\"peak_kissat_over_msolve\":{peak_kissat_over_msolve:.3},\"peak_best_cdcl_over_msolve\":{peak_best_cdcl_over_msolve:.3},\"peak_gap_cell\":{},\"cells_ge_10x_cdcl_over_f4\":{cells_ge_10x_cdcl_over_f4},\"emem_s4_conflict_reduction_geomean\":{:.3},\"emem_s4_conflict_reduction_median\":{:.3},\"emem_s4_wall_reduction_geomean\":{:.3},\"sym_s4_conflict_reduction_geomean\":{:.3},\"sym_s4_wall_reduction_geomean\":{:.3},\"sym_emem_s4_conflict_reduction_geomean\":{:.3},\"sym_emem_s4_wall_reduction_geomean\":{:.3},\"emem_s3_conflict_reduction_geomean\":{:.3},\"sym_s3_conflict_reduction_geomean\":{:.3},\"twist_ablation_total\":{tw_total},\"twist_only_total\":{tw_only_total},\"twist_only_eliminated_by_emem\":{tw_only_eliminated},\"on_curve_total\":{on_curve_total},\"on_curve_preserved_by_emem\":{on_curve_preserved}}},\n",
        json_escape(&peak_gap_cell),
        geomean(&emem_cf_ratios_s4),
        median(&emem_cf_ratios_s4),
        geomean(&emem_wall_ratios_s4),
        geomean(&sym_cf_ratios_s4),
        geomean(&sym_wall_ratios_s4),
        geomean(&sym_emem_cf_ratios_s4),
        geomean(&sym_emem_wall_ratios_s4),
        geomean(&emem_cf_ratios_s3),
        geomean(&sym_cf_ratios_s3),
    ));

    // Panel 3 Summary
    json.push_str(&format!(
        "  \"panel3_summary\": {{\"fp_total_instances\":{fp_total},\"fp_all_4_agree\":{fp_all_4_agree},\"fp_sat_total\":{fp_sat_total},\"fp_sat_ec_verified\":{fp_sat_verified},\"fp_rho_total\":{},\"fp_rho_verified\":{fp_rho_verified},\"b10_cadical_over_mitm\":{b10_cad_over_mitm:.1},\"b10_kissat_over_mitm\":{b10_kis_over_mitm:.1},\"b10_msolve_over_mitm\":{b10_ms_over_mitm:.1}}},\n",
        rho_rows.len()
    ));

    // Detailed arrays
    json.push_str("  \"panel1_linear_xor_rows\": [\n");
    for (idx, r) in linear_xor_rows.iter().enumerate() {
        let comma = if idx + 1 < linear_xor_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"k\":{},\"draw\":{},\"status\":{},\"d_solv\":{},\"basis_size\":{},\"wall_ms\":{:.3},\"unique_witness_verified\":{}}}{comma}\n",
            r.k, r.draw, json_escape(r.status.as_str()), r.d_solv, r.basis_size, r.wall_ms, r.unique_witness_verified
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel1_planted_ec_rows\": [\n");
    for (idx, r) in planted_ec_rows.iter().enumerate() {
        let comma = if idx + 1 < planted_ec_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_id\":{},\"family\":{},\"n\":{},\"m\":{},\"l\":{},\"xq\":{},\"cadical_status\":{},\"cadical_ec_verified\":{},\"cadical_conflicts\":{},\"cadical_wall_ms\":{:.3},\"kissat_status\":{},\"kissat_ec_verified\":{},\"kissat_conflicts\":{},\"kissat_wall_ms\":{:.3},\"msolve_status\":{},\"msolve_d_solv\":{},\"msolve_wall_ms\":{:.3},\"mitm_verified\":{},\"mitm_ops\":{},\"mitm_wall_ms\":{:.5}}}{comma}\n",
            json_escape(&r.curve_id), json_escape(&r.family), r.n, r.m, r.l, r.xq,
            json_escape(r.cadical_status.as_str()), r.cadical_ec_verified, r.cadical_conflicts, r.cadical_wall_ms,
            json_escape(r.kissat_status.as_str()), r.kissat_ec_verified, r.kissat_conflicts, r.kissat_wall_ms,
            json_escape(r.msolve_status.as_str()), r.msolve_d_solv, r.msolve_wall_ms,
            r.mitm_verified, r.mitm_ops, r.mitm_wall_ms
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel1_side_classified_rows\": [\n");
    for (idx, r) in side_class_rows.iter().enumerate() {
        let comma = if idx + 1 < side_class_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_id\":{},\"n\":{},\"m\":{},\"l\":{},\"xq\":{},\"gt_class\":{},\"alg_solutions\":{},\"on_curve_solutions\":{},\"cadical_status\":{},\"kissat_status\":{},\"msolve_status\":{},\"mitm_status\":{},\"all_4_agree\":{},\"cadical_wall_ms\":{:.3},\"kissat_wall_ms\":{:.3},\"msolve_wall_ms\":{:.3},\"mitm_wall_ms\":{:.5}}}{comma}\n",
            json_escape(&r.curve_id), r.n, r.m, r.l, r.xq, json_escape(r.gt_class.as_str()),
            r.alg_solutions, r.on_curve_solutions,
            json_escape(r.cadical_status.as_str()), json_escape(r.kissat_status.as_str()),
            json_escape(r.msolve_status.as_str()), json_escape(r.mitm_status.as_str()),
            r.all_4_agree, r.cadical_wall_ms, r.kissat_wall_ms, r.msolve_wall_ms, r.mitm_wall_ms
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_cell_summaries\": [\n");
    for (idx, row) in cell_summary_json.iter().enumerate() {
        let comma = if idx + 1 < cell_summary_json.len() { "," } else { "" };
        json.push_str(&format!("    {row}{comma}\n"));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_ols_pooled\": [\n");
    for (idx, row) in ols_entries.iter().enumerate() {
        let comma = if idx + 1 < ols_entries.len() { "," } else { "" };
        json.push_str(&format!("    {row}{comma}\n"));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_ols_s4_by_n\": [\n");
    for (idx, row) in ols_s4_by_n.iter().enumerate() {
        let comma = if idx + 1 < ols_s4_by_n.len() { "," } else { "" };
        json.push_str(&format!("    {row}{comma}\n"));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_twist_ablation_rows\": [\n");
    for (idx, r) in twist_ablation_rows.iter().enumerate() {
        let comma = if idx + 1 < twist_ablation_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_id\":{},\"n\":{},\"m\":{},\"l\":{},\"kind\":{},\"xq\":{},\"direct_cadical\":{},\"direct_kissat\":{},\"direct_msolve\":{},\"emem_cadical\":{},\"emem_kissat\":{},\"emem_msolve\":{},\"direct_cadical_conflicts\":{},\"emem_cadical_conflicts\":{},\"emem_behavior_ok\":{}}}{comma}\n",
            json_escape(&r.curve_id), r.n, r.m, r.l, json_escape(&r.kind), r.xq,
            json_escape(r.direct_cadical.as_str()), json_escape(r.direct_kissat.as_str()), json_escape(r.direct_msolve.as_str()),
            json_escape(r.emem_cadical.as_str()), json_escape(r.emem_kissat.as_str()), json_escape(r.emem_msolve.as_str()),
            r.direct_cadical_conflicts, r.emem_cadical_conflicts, r.emem_behavior_ok
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_race_rows\": [\n");
    for (idx, r) in race_rows.iter().enumerate() {
        let comma = if idx + 1 < race_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_id\":{},\"family\":{},\"n\":{},\"m\":{},\"l\":{},\"draw\":{},\"xq\":{},\"enc\":{},\"cnf_vars\":{},\"cnf_clauses\":{},\"msolve_nvars\":{},\"cadical_status\":{},\"cadical_conflicts\":{},\"cadical_decisions\":{},\"cadical_wall_ms\":{:.3},\"kissat_status\":{},\"kissat_conflicts\":{},\"kissat_decisions\":{},\"kissat_wall_ms\":{:.3},\"msolve_status\":{},\"msolve_d_solv\":{},\"msolve_peak_rows\":{},\"msolve_peak_cols\":{},\"msolve_peak_cells\":{},\"msolve_pairs_reduced\":{},\"msolve_wall_ms\":{:.3},\"mitm_ops\":{},\"mitm_wall_ms\":{:.5},\"all_unsat_agree\":{}}}{comma}\n",
            json_escape(&r.curve_id), json_escape(&r.family), r.n, r.m, r.l, r.draw, r.xq,
            json_escape(r.enc.as_str()), r.cnf_vars, r.cnf_clauses, r.msolve_nvars,
            json_escape(r.cadical.status.as_str()), r.cadical.conflicts, r.cadical.decisions, r.cadical.wall_ms,
            json_escape(r.kissat.status.as_str()), r.kissat.conflicts, r.kissat.decisions, r.kissat.wall_ms,
            json_escape(r.msolve.status.as_str()), r.msolve.d_solv, r.msolve.peak_rows, r.msolve.peak_cols, r.msolve.peak_cells, r.msolve.pairs_reduced, r.msolve.wall_ms,
            r.mitm_ops, r.mitm_wall_ms, r.all_unsat_agree
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_by_bits\": [\n");
    for (idx, row) in fp_by_bits_json.iter().enumerate() {
        let comma = if idx + 1 < fp_by_bits_json.len() { "," } else { "" };
        json.push_str(&format!("    {row}{comma}\n"));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_fp_rows\": [\n");
    for (idx, r) in fp_rows.iter().enumerate() {
        let comma = if idx + 1 < fp_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_id\":{},\"bits\":{},\"p\":{},\"order\":{},\"fb_size\":{},\"kind\":{},\"draw\":{},\"xq\":{},\"cnf_vars\":{},\"cnf_clauses\":{},\"cadical_status\":{},\"cadical_conflicts\":{},\"cadical_decisions\":{},\"cadical_wall_ms\":{:.3},\"kissat_status\":{},\"kissat_conflicts\":{},\"kissat_decisions\":{},\"kissat_wall_ms\":{:.3},\"msolve_status\":{},\"msolve_d_solv\":{},\"msolve_peak_cells\":{},\"msolve_wall_ms\":{:.3},\"mitm_is_sat\":{},\"mitm_ops\":{},\"mitm_wall_ms\":{:.5},\"sat_witness_ec_verified\":{},\"all_4_agree\":{}}}{comma}\n",
            json_escape(&r.curve_id), r.bits, r.p, r.order, r.fb_size, json_escape(&r.kind), r.draw, r.xq,
            r.cnf_vars, r.cnf_clauses,
            json_escape(r.cadical.status.as_str()), r.cadical.conflicts, r.cadical.decisions, r.cadical.wall_ms,
            json_escape(r.kissat.status.as_str()), r.kissat.conflicts, r.kissat.decisions, r.kissat.wall_ms,
            json_escape(r.msolve.status.as_str()), r.msolve.d_solv, r.msolve.peak_cells, r.msolve.wall_ms,
            r.mitm_is_sat, r.mitm_ops, r.mitm_wall_ms, r.sat_witness_ec_verified, r.all_4_agree
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_rho_rows\": [\n");
    for (idx, r) in rho_rows.iter().enumerate() {
        let comma = if idx + 1 < rho_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_id\":{},\"bits\":{},\"p\":{},\"order\":{},\"draw\":{},\"verified\":{},\"steps\":{},\"wall_ms\":{:.5}}}{comma}\n",
            json_escape(&r.curve_id), r.bits, r.p, r.order, r.draw, r.verified, r.steps, r.wall_ms
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, &json).expect("write results.json");
    eprintln!(
        "Wave 59B completed in {:.2}s | P1: xor {}/{}, planted {}/{}, side-class {}/{} | P2: race {}/{} UNSAT agree, MITM wins {}/{}, peak CDCL/F4 {:.2}x ({}) | P3: F_p {}/{} agree, rho {}/{}",
        total_wall_s,
        xor_pass,
        xor_total,
        planted_all_verified,
        planted_total,
        sc_agree,
        sc_total,
        race_all_unsat_agree,
        race_total,
        mitm_beats_all_count,
        race_total,
        peak_best_cdcl_over_msolve,
        peak_gap_cell,
        fp_all_4_agree,
        fp_total,
        fp_rho_verified,
        rho_rows.len(),
    );
}
