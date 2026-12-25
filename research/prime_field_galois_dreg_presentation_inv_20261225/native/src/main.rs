#![forbid(unsafe_code)]

use galois_dreg_presentation_inv::anf::{
    build_chained_m3_s3, build_descended_m2_s3, coords_in_std_basis, BooleanSystem, GlMatrixF2,
};
use galois_dreg_presentation_inv::bin_curve::{
    find_certified_binary_velu, find_different_class_curve, BinCurve, BinPoint, BinVeluEdge,
    VeluEvalCost,
};
use galois_dreg_presentation_inv::bool_f4::{solve_boolean_f4, solve_full_column_macaulay};
use galois_dreg_presentation_inv::fp_curve::{
    build_prime_mb, build_prime_s4, FpCurve, FpPoint, FpVeluEdge,
};
use galois_dreg_presentation_inv::gf2n::{Gf2n, Rng};
use galois_dreg_presentation_inv::msolve::{run_msolve_boolean, run_msolve_fp_s4};
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::sync::Mutex;
use std::thread;
use std::time::Instant;

#[derive(Clone, Debug)]
struct BinaryJob {
    panel: &'static str, // "1A" or "1B"
    n: usize,
    m: usize,
    l: usize,
    ell: u32,
    draw_idx: usize,
    is_sat_draw: bool,
    arm_idx: usize,
    expected_sat: bool,
    expected_sols: BTreeSet<Vec<u32>>,
    sys: BooleanSystem,
    velu_cost: VeluEvalCost,
    run_rust: bool,
    msolve_threads: usize,
}

#[derive(Clone, Debug)]
struct BinaryJobOut {
    job: BinaryJob,
    label: &'static str, // SAT_PLANTED, UNSAT_CLEAN, DEGENERATE_UNIT
    msolve_d_solv: u32,
    msolve_peak_cells: u64,
    msolve_wall_ms: f64,
    msolve_planted_ok: bool,
    rust_ran: bool,
    rust_d_solv: u32,
    rust_ranks: Vec<usize>,
    rust_msolve_parity: bool,
}

#[derive(Clone, Debug)]
struct UnmatchedConfoundOut {
    is_sat_draw: bool,
    disagrees: bool,
}

#[derive(Clone, Debug)]
struct PrimeJob {
    p: u64,
    fb_size: usize,
    arm_idx: usize,
    s3_monomials: usize,
    s4_monomials: usize,
    fb_xs: Vec<u64>,
    expected_sols: BTreeSet<[u64; 3]>,
    s4_poly: galois_dreg_presentation_inv::fp_curve::TriPolyFp,
    mb1: galois_dreg_presentation_inv::fp_curve::TriPolyFp,
    mb2: galois_dreg_presentation_inv::fp_curve::TriPolyFp,
    mb3: galois_dreg_presentation_inv::fp_curve::TriPolyFp,
}

#[derive(Clone, Debug)]
struct PrimeJobOut {
    job: PrimeJob,
    d_solv: u32,
    peak_cells: u64,
    total_cells: u64,
    wall_ms: f64,
    solution_set_parity: bool,
}

type PrimeDrawList = Vec<(bool, u64, BTreeSet<[u64; 3]>)>;
type BinInstanceKey = (&'static str, usize, usize, usize, u32, usize);
type UnmatchedProbe = (usize, usize, u32, usize, bool, BooleanSystem, BooleanSystem);

fn pick_binary_planted_m2(
    curve: BinCurve,
    v_std: &[u32],
    edge: Option<&BinVeluEdge>,
    rng: &mut Rng,
) -> (BinPoint, Vec<u32>) {
    let fb = curve.fb_points(v_std);
    let non_zero: Vec<BinPoint> = fb
        .into_iter()
        .filter(|p| matches!(p, BinPoint::Aff(x, _) if *x != 0))
        .collect();
    for _ in 0..4096 {
        let p1 = non_zero[rng.gen_range(non_zero.len())];
        let p2 = non_zero[rng.gen_range(non_zero.len())];
        let r = curve.add(p1, p2);
        let (BinPoint::Aff(x1, _), BinPoint::Aff(x2, _), BinPoint::Aff(xr, _)) = (p1, p2, r) else {
            continue;
        };
        if xr == 0 {
            continue;
        }
        if let Some(e) = edge {
            if e.kernel.contains(&r) {
                continue;
            }
            let mut c = VeluEvalCost::default();
            if !matches!(e.eval_counted(r, &mut c), BinPoint::Aff(xrp, _) if xrp != 0) {
                continue;
            }
        }
        return (r, vec![x1, x2]);
    }
    panic!("failed to plant m=2 witness on binary curve");
}

fn pick_binary_unsat_m2(
    curve: BinCurve,
    v_std: &[u32],
    edge: Option<&BinVeluEdge>,
    rng: &mut Rng,
) -> BinPoint {
    let sz = curve.field.size();
    for _ in 0..4096 {
        let x = (rng.gen_range((sz - 1) as usize) as u32) + 1;
        let Some((y, _)) = curve.lift_x(x) else { continue };
        let r = BinPoint::Aff(x, y);
        if !curve.exhaustive_decompositions(v_std, 2, x).is_empty() {
            continue;
        }
        if let Some(e) = edge {
            if e.kernel.contains(&r) {
                continue;
            }
            let mut c = VeluEvalCost::default();
            let rp = e.eval_counted(r, &mut c);
            let BinPoint::Aff(xrp, _) = rp else { continue };
            if xrp == 0 || !e.target.exhaustive_decompositions(v_std, 2, xrp).is_empty() {
                continue;
            }
        }
        return r;
    }
    panic!("failed to find clean UNSAT m=2 target on binary curve");
}

fn pick_binary_planted_m3(
    curve: BinCurve,
    v_std: &[u32],
    edge: Option<&BinVeluEdge>,
    rng: &mut Rng,
) -> (BinPoint, Vec<u32>, u32) {
    let fb = curve.fb_points(v_std);
    let non_zero: Vec<BinPoint> = fb
        .into_iter()
        .filter(|p| matches!(p, BinPoint::Aff(x, _) if *x != 0))
        .collect();
    for _ in 0..8192 {
        let p1 = non_zero[rng.gen_range(non_zero.len())];
        let p2 = non_zero[rng.gen_range(non_zero.len())];
        let p3 = non_zero[rng.gen_range(non_zero.len())];
        let u_pt = curve.add(p1, p2);
        let r = curve.add(u_pt, p3);
        let (
            BinPoint::Aff(x1, _),
            BinPoint::Aff(x2, _),
            BinPoint::Aff(x3, _),
            BinPoint::Aff(xu, _),
            BinPoint::Aff(xr, _),
        ) = (p1, p2, p3, u_pt, r)
        else {
            continue;
        };
        if xu == 0 || xr == 0 {
            continue;
        }
        if let Some(e) = edge {
            if e.kernel.contains(&r) {
                continue;
            }
            let mut c = VeluEvalCost::default();
            if !matches!(e.eval_counted(r, &mut c), BinPoint::Aff(xrp, _) if xrp != 0) {
                continue;
            }
        }
        return (r, vec![x1, x2, x3], xu);
    }
    panic!("failed to plant m=3 witness on binary curve");
}

fn pick_binary_unsat_m3(
    curve: BinCurve,
    v_std: &[u32],
    edge: Option<&BinVeluEdge>,
    rng: &mut Rng,
) -> BinPoint {
    let sz = curve.field.size();
    for _ in 0..8192 {
        let x = (rng.gen_range((sz - 1) as usize) as u32) + 1;
        let Some((y, _)) = curve.lift_x(x) else { continue };
        let r = BinPoint::Aff(x, y);
        if !curve.exhaustive_decompositions(v_std, 3, x).is_empty() {
            continue;
        }
        if let Some(e) = edge {
            if e.kernel.contains(&r) {
                continue;
            }
            let mut c = VeluEvalCost::default();
            let rp = e.eval_counted(r, &mut c);
            let BinPoint::Aff(xrp, _) = rp else { continue };
            if xrp == 0 || !e.target.exhaustive_decompositions(v_std, 3, xrp).is_empty() {
                continue;
            }
        }
        return r;
    }
    panic!("failed to find clean UNSAT m=3 target on binary curve");
}

fn execute_binary_job(job: BinaryJob) -> BinaryJobOut {
    let ms = run_msolve_boolean(&job.sys, job.msolve_threads);
    let mut rust_ran = false;
    let mut rust_d_solv = ms.max_f4_degree;
    let mut rust_ranks = Vec::new();
    let mut rust_msolve_parity = true;

    if job.run_rust {
        rust_ran = true;
        if job.panel == "1A" {
            let mac = solve_full_column_macaulay(&job.sys, 5);
            rust_d_solv = mac.d_solv;
            rust_ranks = mac.ranks.iter().map(|r| r.3).collect();
            rust_msolve_parity = mac.unsat == ms.unsat
                && mac.outer_solutions == ms.outer_solutions
                && (!ms.unsat || mac.d_solv == ms.max_f4_degree);
        } else {
            // Chained m=3 Rust MutantXL-F4 closure cross-check (scan degrees 3..=4)
            let f4 = solve_boolean_f4(&job.sys, 4);
            rust_d_solv = f4.d_solv;
            rust_msolve_parity = f4.unsat == ms.unsat
                && (!ms.unsat || f4.d_solv == ms.max_f4_degree)
                && f4.planted_residuals_zero;
        }
    }

    // Pre-registered degeneracy label classification:
    // min non-trivial refutation degree equals the input system's generator degree (2 for m=2, 3 for m=3).
    let min_nontrivial_deg = if job.panel == "1A" { 2 } else { 3 };
    let label = if job.expected_sat {
        let witness_ok = match job.sys.planted_assign {
            Some(_) => ms.planted_recovered,
            None => !ms.unsat && !ms.outer_solutions.is_empty(),
        };
        let sols_subset_ok = job
            .expected_sols
            .iter()
            .all(|s| ms.outer_solutions.contains(s));
        if !ms.unsat && witness_ok && sols_subset_ok && ms.gb_exhausted {
            "SAT_PLANTED"
        } else {
            "DEGENERATE_UNIT"
        }
    } else if ms.unsat && ms.max_f4_degree >= min_nontrivial_deg {
        "UNSAT_CLEAN"
    } else {
        "DEGENERATE_UNIT"
    };

    BinaryJobOut {
        job,
        label,
        msolve_d_solv: ms.max_f4_degree,
        msolve_peak_cells: ms.peak_f4_cells,
        msolve_wall_ms: ms.wall_ms,
        msolve_planted_ok: if ms.unsat { false } else { ms.planted_recovered },
        rust_ran,
        rust_d_solv,
        rust_ranks,
        rust_msolve_parity,
    }
}

fn execute_prime_job(job: PrimeJob) -> PrimeJobOut {
    let run = run_msolve_fp_s4(
        job.p,
        &job.s4_poly,
        &job.mb1,
        &job.mb2,
        &job.mb3,
        &job.fb_xs,
    );
    let expected_unsat = job.expected_sols.is_empty();
    let parity = run.unsat == expected_unsat && run.gb_solutions_in_b3 == job.expected_sols;
    PrimeJobOut {
        solution_set_parity: parity,
        d_solv: run.max_f4_degree,
        peak_cells: run.peak_f4_cells,
        total_cells: run.total_f4_cells,
        wall_ms: run.wall_ms,
        job,
    }
}

fn run_parallel<T: Send, R: Send, F: Fn(T) -> R + Sync>(
    items: Vec<T>,
    workers: usize,
    f: F,
) -> Vec<R> {
    let indexed: Vec<(usize, T)> = items.into_iter().enumerate().collect();
    let queue = Mutex::new(indexed.into_iter());
    let results: Mutex<Vec<(usize, R)>> = Mutex::new(Vec::new());
    let f_ref = &f;
    thread::scope(|s| {
        for _ in 0..workers {
            let q = &queue;
            let res = &results;
            s.spawn(move || {
                loop {
                    let next = {
                        let mut guard = q.lock().unwrap();
                        guard.next()
                    };
                    let Some((idx, item)) = next else { break };
                    let out = f_ref(item);
                    res.lock().unwrap().push((idx, out));
                }
            });
        }
    });
    let mut vec = results.into_inner().unwrap();
    vec.sort_by_key(|(idx, _)| *idx);
    vec.into_iter().map(|(_, r)| r).collect()
}

fn select_prime_fb_and_draws(
    curve: FpCurve,
    fb_size: usize,
    allowed_targets: Option<&BTreeSet<FpPoint>>,
    rng: &mut Rng,
) -> (Vec<u64>, PrimeDrawList) {
    let pts = curve.all_affine_points();
    // Collect distinct x-coordinates of rational points with y != 0 (exclude 2-torsion x for clean non-degenerate lifts)
    let mut xs: Vec<u64> = Vec::new();
    let mut seen = BTreeSet::new();
    for pt in &pts {
        if let FpPoint::Aff(x, y) = *pt {
            if y != 0 && seen.insert(x) {
                xs.push(x);
            }
        }
    }
    // Canonical factor base B: first `fb_size` rational abscissas
    let fb_xs: Vec<u64> = xs.iter().copied().take(fb_size).collect();
    let fb_set: BTreeSet<u64> = fb_xs.iter().copied().collect();

    let mut fb_pts = Vec::new();
    for &x in &fb_xs {
        if let Some((y1, y2)) = curve.lift_x(x) {
            fb_pts.push(FpPoint::Aff(x, y1));
            if y2 != y1 {
                fb_pts.push(FpPoint::Aff(x, y2));
            }
        }
    }

    let mut draws = Vec::new();
    // 2 planted-SAT draws (distinct x_R not in B)
    let mut used_xr = BTreeSet::new();
    for _ in 0..2 {
        let mut found = None;
        for _ in 0..4096 {
            let p1 = fb_pts[rng.gen_range(fb_pts.len())];
            let p2 = fb_pts[rng.gen_range(fb_pts.len())];
            let p3 = fb_pts[rng.gen_range(fb_pts.len())];
            let r = curve.add(curve.add(p1, p2), p3);
            let FpPoint::Aff(xr, yr) = r else { continue };
            if yr == 0 || fb_set.contains(&xr) || used_xr.contains(&xr) {
                continue;
            }
            if let Some(allowed) = allowed_targets {
                if !allowed.contains(&r) {
                    continue;
                }
            }
            let sols = curve.exhaustive_m3_solutions(&fb_xs, xr);
            if !sols.is_empty() {
                used_xr.insert(xr);
                found = Some((true, xr, sols));
                break;
            }
        }
        draws.push(found.expect("planted SAT draw on Fp curve"));
    }

    // 2 clean-UNSAT draws (distinct x_R not in B)
    let cand_pts: Vec<FpPoint> = match allowed_targets {
        Some(allowed) => allowed.iter().copied().collect(),
        None => pts.clone(),
    };
    for _ in 0..2 {
        let mut found = None;
        for _ in 0..4096 {
            let r = cand_pts[rng.gen_range(cand_pts.len())];
            let FpPoint::Aff(xr, yr) = r else { continue };
            if yr == 0 || fb_set.contains(&xr) || used_xr.contains(&xr) {
                continue;
            }
            let sols = curve.exhaustive_m3_solutions(&fb_xs, xr);
            if sols.is_empty() {
                used_xr.insert(xr);
                found = Some((false, xr, sols));
                break;
            }
        }
        draws.push(found.expect("clean UNSAT draw on Fp curve"));
    }
    (fb_xs, draws)
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn main() {
    let t_start = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    // =========================================================================
    // PANEL 1: Binary EXP-DREG-b2e82f Galois Control + Certified Velu F4 Transport
    // =========================================================================
    let n_values = [13usize, 15, 17];
    let l_values = [4usize, 5];
    let velu_ells = [3u32, 5];

    let mut rng_1a = Rng::new(2026122572);
    let mut rng_1b = Rng::new(2026122573);
    let mut rng_gl = Rng::new(2026122574);

    // Certify 6 binary Velu edges (3 fields x 2 degrees) and select random different-class curves
    let mut bin_edges: BTreeMap<(usize, u32), (BinVeluEdge, BinCurve, usize)> = BTreeMap::new();
    for &n in &n_values {
        let field = Gf2n::for_degree(n);
        let mut avoid_orders = Vec::new();
        for &ell in &velu_ells {
            let edge = find_certified_binary_velu(field, ell);
            assert!(edge.certified && edge.non_conjugate);
            avoid_orders.push(edge.order);
            let (rand_curve, rand_ord) =
                find_different_class_curve(field, &avoid_orders, 101 + ell * 37);
            avoid_orders.push(rand_ord);
            bin_edges.insert((n, ell), (edge, rand_curve, rand_ord));
        }
    }

    let mut panel1_jobs: Vec<BinaryJob> = Vec::new();
    let mut unmatched_probes: Vec<UnmatchedProbe> = Vec::new();

    // Build Panel 1A (m = 2 descended S_3, 24 instances x 5 arms = 120 dual-solver jobs + 24 unmatched confound probes)
    for &n in &n_values {
        let field = Gf2n::for_degree(n);
        for &l in &l_values {
            let v_std: Vec<u32> = (0..l).map(|k| 1u32 << k).collect();
            let v_sq = field.frob_basis(&v_std);
            for &ell in &velu_ells {
                let (ref edge, rand_curve, _) = bin_edges[&(n, ell)];
                let src = edge.source;
                let gal = src.galois_conjugate();
                let tgt = edge.target;

                for draw_idx in 0..2usize {
                    let is_sat = draw_idx == 0;
                    let gl = GlMatrixF2::random(l, &mut rng_gl);
                    let v_gl = gl.transform_basis(&v_std);

                    let (r_src, planted_src) = if is_sat {
                        let (r, xs) = pick_binary_planted_m2(src, &v_std, Some(edge), &mut rng_1a);
                        (r, Some(xs))
                    } else {
                        (pick_binary_unsat_m2(src, &v_std, Some(edge), &mut rng_1a), None)
                    };
                    let BinPoint::Aff(xr_src, _) = r_src else {
                        unreachable!()
                    };
                    let xr_gal = field.sq(xr_src);

                    // Transport R -> phi(R) via certified binary Velu edge (charging exact field ops)
                    let mut velu_cost = VeluEvalCost::default();
                    let r_tgt = edge.eval_counted(r_src, &mut velu_cost);
                    let BinPoint::Aff(xr_tgt, _) = r_tgt else {
                        panic!("Velu target hit infinity");
                    };
                    let tgt_sols = tgt.exhaustive_decompositions(&v_std, 2, xr_tgt);
                    let tgt_planted = tgt_sols.iter().next().cloned();

                    // Random different-class control draw (matched SAT/UNSAT)
                    let (r_rand, planted_rand) = if is_sat {
                        let (r, xs) = pick_binary_planted_m2(rand_curve, &v_std, None, &mut rng_1a);
                        (r, Some(xs))
                    } else {
                        (pick_binary_unsat_m2(rand_curve, &v_std, None, &mut rng_1a), None)
                    };
                    let BinPoint::Aff(xr_rand, _) = r_rand else {
                        unreachable!()
                    };

                    // 5 matched arms
                    let src_sols = src.exhaustive_decompositions(&v_std, 2, xr_src);
                    let gal_sols = gal.exhaustive_decompositions(&v_sq, 2, xr_gal);
                    let rand_sols = rand_curve.exhaustive_decompositions(&v_std, 2, xr_rand);

                    let coords_src = planted_src.as_ref().map(|xs| {
                        xs.iter()
                            .map(|&x| coords_in_std_basis(x, l).unwrap())
                            .collect::<Vec<_>>()
                    });
                    let coords_gl = coords_src.as_ref().map(|cs| {
                        cs.iter().map(|&c| gl.transform_coords(c)).collect::<Vec<_>>()
                    });
                    let coords_tgt = tgt_planted.as_ref().map(|xs| {
                        xs.iter()
                            .map(|&x| coords_in_std_basis(x, l).unwrap())
                            .collect::<Vec<_>>()
                    });
                    let coords_rand = planted_rand.as_ref().map(|xs| {
                        xs.iter()
                            .map(|&x| coords_in_std_basis(x, l).unwrap())
                            .collect::<Vec<_>>()
                    });

                    let mut sys_src =
                        build_descended_m2_s3(field, src.b, &v_std, xr_src, coords_src.as_deref());
                    let mut sys_gal =
                        build_descended_m2_s3(field, gal.b, &v_sq, xr_gal, coords_src.as_deref());
                    let mut sys_gl =
                        build_descended_m2_s3(field, src.b, &v_gl, xr_src, coords_gl.as_deref());
                    let mut sys_velu =
                        build_descended_m2_s3(field, tgt.b, &v_std, xr_tgt, coords_tgt.as_deref());
                    let mut sys_rand = build_descended_m2_s3(
                        field,
                        rand_curve.b,
                        &v_std,
                        xr_rand,
                        coords_rand.as_deref(),
                    );
                    // Uniform canonical input-generator RREF across all 5 Panel 1A arms
                    sys_src.canonical_input_rref();
                    sys_gal.canonical_input_rref();
                    sys_gl.canonical_input_rref();
                    sys_velu.canonical_input_rref();
                    sys_rand.canonical_input_rref();

                    // Unmatched Galois confound probe (EXP-DREG-b2e82f P2): b -> b^2 keeping FIXED V and x_R!
                    let sys_unmatched = build_descended_m2_s3(field, gal.b, &v_std, xr_src, None);
                    unmatched_probes.push((
                        n,
                        l,
                        ell,
                        draw_idx,
                        is_sat,
                        sys_src.clone(),
                        sys_unmatched,
                    ));

                    let arm_specs = [
                        (0usize, is_sat, src_sols.clone(), sys_src, VeluEvalCost::default()),
                        (1, is_sat, gal_sols, sys_gal, VeluEvalCost::default()),
                        (2, is_sat, src_sols, sys_gl, VeluEvalCost::default()),
                        (3, !tgt_sols.is_empty(), tgt_sols, sys_velu, velu_cost),
                        (4, is_sat, rand_sols, sys_rand, VeluEvalCost::default()),
                    ];
                    for (arm_idx, exp_sat, exp_sols, sys, vcost) in arm_specs {
                        panel1_jobs.push(BinaryJob {
                            panel: "1A",
                            n,
                            m: 2,
                            l,
                            ell,
                            draw_idx,
                            is_sat_draw: is_sat,
                            arm_idx,
                            expected_sat: exp_sat,
                            expected_sols: exp_sols,
                            sys,
                            velu_cost: vcost,
                            run_rust: true,
                            msolve_threads: 1,
                        });
                    }
                }
            }
        }
    }

    // Build Panel 1B (chained m = 3, (m, l) in {(3, 4), (3, 5)}, n in {13, 15, 17}: 24 instances x 5 arms = 120 jobs)
    for &n in &n_values {
        let field = Gf2n::for_degree(n);
        let u_std: Vec<u32> = (0..n).map(|k| 1u32 << k).collect();
        let u_sq = field.frob_basis(&u_std);
        for &l in &l_values {
            let v_std: Vec<u32> = (0..l).map(|k| 1u32 << k).collect();
            let v_sq = field.frob_basis(&v_std);
            for &ell in &velu_ells {
                let (ref edge, rand_curve, _) = bin_edges[&(n, ell)];
                let src = edge.source;
                let gal = src.galois_conjugate();
                let tgt = edge.target;
                let run_rust = n == 13 && l == 4;

                for draw_idx in 0..2usize {
                    let is_sat = draw_idx == 0;
                    let gl = GlMatrixF2::random(l, &mut rng_gl);
                    let v_gl = gl.transform_basis(&v_std);

                    let (r_src, planted_src) = if is_sat {
                        let (r, xs, xu) = pick_binary_planted_m3(src, &v_std, Some(edge), &mut rng_1b);
                        (r, Some((xs, xu)))
                    } else {
                        (pick_binary_unsat_m3(src, &v_std, Some(edge), &mut rng_1b), None)
                    };
                    let BinPoint::Aff(xr_src, _) = r_src else {
                        unreachable!()
                    };
                    let xr_gal = field.sq(xr_src);

                    let mut velu_cost = VeluEvalCost::default();
                    let r_tgt = edge.eval_counted(r_src, &mut velu_cost);
                    let BinPoint::Aff(xr_tgt, _) = r_tgt else {
                        panic!("Velu target hit infinity");
                    };
                    let tgt_sols = tgt.exhaustive_decompositions(&v_std, 3, xr_tgt);
                    let tgt_planted = tgt_sols.iter().next().and_then(|xs| {
                        let (y1, _) = tgt.lift_x(xs[0])?;
                        let (y2, _) = tgt.lift_x(xs[1])?;
                        for sy1 in [y1, y1 ^ xs[0]] {
                            for sy2 in [y2, y2 ^ xs[1]] {
                                if let BinPoint::Aff(xu, _) =
                                    tgt.add(BinPoint::Aff(xs[0], sy1), BinPoint::Aff(xs[1], sy2))
                                {
                                    if tgt.s3_eval(xu, xs[2], xr_tgt) == 0 {
                                        return Some((xs.clone(), xu));
                                    }
                                }
                            }
                        }
                        None
                    });

                    let (r_rand, planted_rand) = if is_sat {
                        let (r, xs, xu) = pick_binary_planted_m3(rand_curve, &v_std, None, &mut rng_1b);
                        (r, Some((xs, xu)))
                    } else {
                        (pick_binary_unsat_m3(rand_curve, &v_std, None, &mut rng_1b), None)
                    };
                    let BinPoint::Aff(xr_rand, _) = r_rand else {
                        unreachable!()
                    };

                    let src_sols = src.exhaustive_decompositions(&v_std, 3, xr_src);
                    let gal_sols = gal.exhaustive_decompositions(&v_sq, 3, xr_gal);
                    let rand_sols = rand_curve.exhaustive_decompositions(&v_std, 3, xr_rand);

                    let p_src_coords = planted_src.as_ref().map(|(xs, xu)| {
                        (
                            xs.iter()
                                .map(|&x| coords_in_std_basis(x, l).unwrap())
                                .collect::<Vec<_>>(),
                            *xu,
                        )
                    });
                    let p_gl_coords = p_src_coords.as_ref().map(|(cs, xu)| {
                        (
                            cs.iter().map(|&c| gl.transform_coords(c)).collect::<Vec<_>>(),
                            *xu,
                        )
                    });
                    let p_tgt_coords = tgt_planted.as_ref().map(|(xs, xu)| {
                        (
                            xs.iter()
                                .map(|&x| coords_in_std_basis(x, l).unwrap())
                                .collect::<Vec<_>>(),
                            *xu,
                        )
                    });
                    let p_rand_coords = planted_rand.as_ref().map(|(xs, xu)| {
                        (
                            xs.iter()
                                .map(|&x| coords_in_std_basis(x, l).unwrap())
                                .collect::<Vec<_>>(),
                            *xu,
                        )
                    });

                    let sys_src = build_chained_m3_s3(
                        field,
                        src.b,
                        &v_std,
                        &u_std,
                        xr_src,
                        p_src_coords.as_ref().map(|(c, u)| (c.as_slice(), *u)),
                    );
                    let sys_gal = build_chained_m3_s3(
                        field,
                        gal.b,
                        &v_sq,
                        &u_sq,
                        xr_gal,
                        p_src_coords.as_ref().map(|(c, u)| (c.as_slice(), *u)),
                    );
                    let sys_gl = build_chained_m3_s3(
                        field,
                        src.b,
                        &v_gl,
                        &u_std,
                        xr_src,
                        p_gl_coords.as_ref().map(|(c, u)| (c.as_slice(), *u)),
                    );
                    let sys_velu = build_chained_m3_s3(
                        field,
                        tgt.b,
                        &v_std,
                        &u_std,
                        xr_tgt,
                        p_tgt_coords.as_ref().map(|(c, u)| (c.as_slice(), *u)),
                    );
                    let sys_rand = build_chained_m3_s3(
                        field,
                        rand_curve.b,
                        &v_std,
                        &u_std,
                        xr_rand,
                        p_rand_coords.as_ref().map(|(c, u)| (c.as_slice(), *u)),
                    );

                    let arm_specs = [
                        (0usize, is_sat, src_sols.clone(), sys_src, VeluEvalCost::default()),
                        (1, is_sat, gal_sols, sys_gal, VeluEvalCost::default()),
                        (2, is_sat, src_sols, sys_gl, VeluEvalCost::default()),
                        (3, !tgt_sols.is_empty(), tgt_sols, sys_velu, velu_cost),
                        (4, is_sat, rand_sols, sys_rand, VeluEvalCost::default()),
                    ];
                    for (arm_idx, exp_sat, exp_sols, sys, vcost) in arm_specs {
                        panel1_jobs.push(BinaryJob {
                            panel: "1B",
                            n,
                            m: 3,
                            l,
                            ell,
                            draw_idx,
                            is_sat_draw: is_sat,
                            arm_idx,
                            expected_sat: exp_sat,
                            expected_sols: exp_sols,
                            sys,
                            velu_cost: vcost,
                            run_rust,
                            msolve_threads: 4,
                        });
                    }
                }
            }
        }
    }

    let panel1_outs = run_parallel(panel1_jobs, 8, execute_binary_job);

    // Execute the 24 unmatched Galois-confound probes (EXP-DREG-b2e82f P2)
    let unmatched_outs: Vec<UnmatchedConfoundOut> = run_parallel(
        unmatched_probes,
        8,
        |(_n, _l, _ell, _draw_idx, is_sat_draw, sys_src, sys_unm)| {
            let r_src = solve_full_column_macaulay(&sys_src, 5);
            let r_unm = solve_full_column_macaulay(&sys_unm, 5);
            let sr: Vec<usize> = r_src.ranks.iter().map(|r| r.3).collect();
            let ur: Vec<usize> = r_unm.ranks.iter().map(|r| r.3).collect();
            let rank_gap = sr
                .iter()
                .zip(&ur)
                .map(|(&a, &b)| a.abs_diff(b))
                .max()
                .unwrap_or(0);
            let disagrees = rank_gap > 0 || r_src.unsat != r_unm.unsat;
            UnmatchedConfoundOut {
                is_sat_draw,
                disagrees,
            }
        },
    );

    // =========================================================================
    // PANEL 2: Prime-Field Special-j (j=0, j=1728, generic) & Velu ell in {3,5}
    // =========================================================================
    let prime_specs: [(u64, u64, u64); 3] = [(307, 1, 15), (1009, 1, 6), (4099, 1, 13)];
    let fb_sizes = [4usize, 6, 8];
    let mut rng_p2 = Rng::new(2026122575);

    let mut fp_velu_certs: Vec<(u64, u64, u64, u64, usize, usize, bool)> = Vec::new();
    let mut prime_jobs: Vec<PrimeJob> = Vec::new();

    for &(p, ga, gb) in &prime_specs {
        let e_j0 = FpCurve::new(p, 0, 1);
        let e_j1728 = FpCurve::new(p, 1, 0);
        let e_gen = FpCurve::new(p, ga, gb);
        let edge3 = FpVeluEdge::build_certified(e_gen, 3).expect("certified Fp ell=3 Velu");
        let edge5 = FpVeluEdge::build_certified(e_gen, 5).expect("certified Fp ell=5 Velu");
        assert!(edge3.certified && edge5.certified);
        fp_velu_certs.push((p, 3, edge3.target.a, edge3.target.b, edge3.order, edge3.hom_checks, edge3.certified));
        fp_velu_certs.push((p, 5, edge5.target.a, edge5.target.b, edge5.order, edge5.hom_checks, edge5.certified));

        // Precompute exact Velu image sets im(phi_3) and im(phi_5) in E'_ell(F_p)
        let gen_pts = e_gen.all_affine_points();
        let im3: BTreeSet<FpPoint> = gen_pts.iter().map(|&pt| edge3.eval(pt)).collect();
        let im5: BTreeSet<FpPoint> = gen_pts.iter().map(|&pt| edge5.eval(pt)).collect();

        let arm_curves: [(FpCurve, Option<&BTreeSet<FpPoint>>); 5] = [
            (e_j0, None),
            (e_j1728, None),
            (e_gen, None),
            (edge3.target, Some(&im3)),
            (edge5.target, Some(&im5)),
        ];

        for &fb_size in &fb_sizes {
            for (arm_idx, &(curve, allowed)) in arm_curves.iter().enumerate() {
                let (fb_xs, draws) = select_prime_fb_and_draws(curve, fb_size, allowed, &mut rng_p2);
                let mb1 = build_prime_mb(p, 0, &fb_xs);
                let mb2 = build_prime_mb(p, 1, &fb_xs);
                let mb3 = build_prime_mb(p, 2, &fb_xs);
                let s3_monomials = curve.s3_monomial_count();
                for (_is_sat_draw, x_r, expected_sols) in draws {
                    let s4_poly = build_prime_s4(curve, x_r);
                    let s4_monomials = s4_poly.terms.len();
                    prime_jobs.push(PrimeJob {
                        p,
                        fb_size,
                        arm_idx,
                        s3_monomials,
                        s4_monomials,
                        fb_xs: fb_xs.clone(),
                        expected_sols,
                        s4_poly,
                        mb1: mb1.clone(),
                        mb2: mb2.clone(),
                        mb3: mb3.clone(),
                    });
                }
            }
        }
    }

    let prime_outs = run_parallel(prime_jobs, 8, execute_prime_job);

    // =========================================================================
    // AGGREGATION & FROZEN FALSIFIER EVALUATION
    // =========================================================================
    let p1_total_runs = panel1_outs.len();
    let p1_degenerate_unit = panel1_outs.iter().filter(|o| o.label == "DEGENERATE_UNIT").count();
    let p1_sat_planted = panel1_outs.iter().filter(|o| o.label == "SAT_PLANTED").count();
    let p1_unsat_clean = panel1_outs.iter().filter(|o| o.label == "UNSAT_CLEAN").count();
    let p1_rust_runs = panel1_outs.iter().filter(|o| o.rust_ran).count();
    let p1_rust_parity = panel1_outs
        .iter()
        .filter(|o| o.rust_ran && o.rust_msolve_parity)
        .count();

    // Group Panel 1 outputs by instance key: (panel, n, m, l, ell, draw_idx) -> 5 arms
    let mut p1_groups: BTreeMap<BinInstanceKey, Vec<&BinaryJobOut>> = BTreeMap::new();
    for o in &panel1_outs {
        p1_groups
            .entry((o.job.panel, o.job.n, o.job.m, o.job.l, o.job.ell, o.job.draw_idx))
            .or_default()
            .push(o);
    }

    let mut galois_pairs_total = 0usize;
    let mut galois_dsolv_gaps = 0usize;
    let mut galois_rank_pairs_1a = 0usize;
    let mut galois_rank_gaps_1a = 0usize;
    let mut gl_rank_pairs_1a = 0usize;
    let mut gl_rank_gaps_1a = 0usize;
    let mut gl_dsolv_range_nu = 0u32;
    let mut planted_src_gal_gl_total = 0usize;
    let mut planted_src_gal_gl_ok = 0usize;
    let mut p1_velu_strict_dsolv_wins = 0usize;
    let mut p1_velu_unsat_pairs = 0usize;

    // Per-cell summaries for Panel 1A and Panel 1B
    let mut p1_cell_map: BTreeMap<(&'static str, usize, usize, usize), Vec<Vec<&BinaryJobOut>>> =
        BTreeMap::new();
    for (&(panel, n, m, l, _ell, _draw_idx), grp) in &p1_groups {
        assert_eq!(grp.len(), 5);
        let mut by_arm = [grp[0]; 5];
        for &o in grp {
            by_arm[o.job.arm_idx] = o;
        }
        let src = by_arm[0];
        let gal = by_arm[1];
        let glc = by_arm[2];
        let vel = by_arm[3];
        let rnd = by_arm[4];

        galois_pairs_total += 1;
        if src.msolve_d_solv != gal.msolve_d_solv
            || (src.rust_ran && src.rust_d_solv != gal.rust_d_solv)
        {
            galois_dsolv_gaps += 1;
        }
        if panel == "1A" {
            galois_rank_pairs_1a += 1;
            if src.rust_ranks != gal.rust_ranks {
                galois_rank_gaps_1a += 1;
            }
            gl_rank_pairs_1a += 1;
            if src.rust_ranks != glc.rust_ranks {
                gl_rank_gaps_1a += 1;
            }
        }
        let gl_diff = src.msolve_d_solv.abs_diff(glc.msolve_d_solv);
        gl_dsolv_range_nu = gl_dsolv_range_nu.max(gl_diff);

        if src.job.is_sat_draw {
            planted_src_gal_gl_total += 3;
            if src.msolve_planted_ok {
                planted_src_gal_gl_ok += 1;
            }
            if gal.msolve_planted_ok {
                planted_src_gal_gl_ok += 1;
            }
            if glc.msolve_planted_ok {
                planted_src_gal_gl_ok += 1;
            }
        } else {
            p1_velu_unsat_pairs += 1;
            if vel.msolve_d_solv < src.msolve_d_solv
                && vel.msolve_d_solv < glc.msolve_d_solv
                && vel.msolve_d_solv < rnd.msolve_d_solv
            {
                p1_velu_strict_dsolv_wins += 1;
            }
        }

        p1_cell_map
            .entry((panel, n, m, l))
            .or_default()
            .push(by_arm.to_vec());
    }

    let mut falsifier_p1 = false;
    let mut p1_cell_json = Vec::new();
    for (&(panel, n, m, l), instances) in &p1_cell_map {
        let mut arm_dsolv_sum = [0.0f64; 5];
        let mut arm_cells_sum = [0.0f64; 5];
        let mut arm_wall_sum = [0.0f64; 5];
        let mut unsat_n = 0usize;
        let mut velu_wins_cell = 0usize;
        let mut velu_cells_sum = 0.0f64;
        let mut src_cells_sum = 0.0f64;
        let mut gl_cells_sum = 0.0f64;
        let mut rnd_cells_sum = 0.0f64;
        let mut velu_fmul_total = 0u64;
        let mut velu_finv_total = 0u64;

        for inst in instances {
            velu_fmul_total += inst[3].job.velu_cost.fmul;
            velu_finv_total += inst[3].job.velu_cost.finv;
            for a in 0..5 {
                arm_dsolv_sum[a] += inst[a].msolve_d_solv as f64;
                arm_cells_sum[a] += inst[a].msolve_peak_cells as f64;
                arm_wall_sum[a] += inst[a].msolve_wall_ms;
            }
            if !inst[0].job.is_sat_draw {
                unsat_n += 1;
                src_cells_sum += inst[0].msolve_peak_cells as f64;
                gl_cells_sum += inst[2].msolve_peak_cells as f64;
                velu_cells_sum += inst[3].msolve_peak_cells as f64;
                rnd_cells_sum += inst[4].msolve_peak_cells as f64;
                if inst[3].msolve_d_solv < inst[0].msolve_d_solv
                    && inst[3].msolve_d_solv < inst[2].msolve_d_solv
                    && inst[3].msolve_d_solv < inst[4].msolve_d_solv
                {
                    velu_wins_cell += 1;
                }
            }
        }
        let cnt = instances.len() as f64;
        let velu_over_src_cells = if src_cells_sum > 0.0 {
            velu_cells_sum / src_cells_sum
        } else {
            1.0
        };
        let gl_over_src_cells = if src_cells_sum > 0.0 {
            gl_cells_sum / src_cells_sum
        } else {
            1.0
        };
        let rnd_over_src_cells = if src_cells_sum > 0.0 {
            rnd_cells_sum / src_cells_sum
        } else {
            1.0
        };
        if unsat_n > 0
            && (velu_wins_cell as f64) / (unsat_n as f64) >= 0.75
            && velu_over_src_cells <= 0.80
        {
            falsifier_p1 = true;
        }
        p1_cell_json.push(format!(
            concat!(
                "{{\"panel\":\"{}\",\"n\":{},\"m\":{},\"l\":{},\"instances\":{},\"unsat_instances\":{},",
                "\"mean_dsolv\":[{:.3},{:.3},{:.3},{:.3},{:.3}],",
                "\"mean_peak_cells\":[{:.1},{:.1},{:.1},{:.1},{:.1}],",
                "\"mean_wall_ms\":[{:.3},{:.3},{:.3},{:.3},{:.3}],",
                "\"velu_strict_wins\":{},\"velu_over_src_unsat_cells\":{:.4},",
                "\"gl_over_src_unsat_cells\":{:.4},\"rnd_over_src_unsat_cells\":{:.4},",
                "\"velu_transport_fmul\":{},\"velu_transport_finv\":{}}}"
            ),
            panel,
            n,
            m,
            l,
            instances.len(),
            unsat_n,
            arm_dsolv_sum[0] / cnt,
            arm_dsolv_sum[1] / cnt,
            arm_dsolv_sum[2] / cnt,
            arm_dsolv_sum[3] / cnt,
            arm_dsolv_sum[4] / cnt,
            arm_cells_sum[0] / cnt,
            arm_cells_sum[1] / cnt,
            arm_cells_sum[2] / cnt,
            arm_cells_sum[3] / cnt,
            arm_cells_sum[4] / cnt,
            arm_wall_sum[0] / cnt,
            arm_wall_sum[1] / cnt,
            arm_wall_sum[2] / cnt,
            arm_wall_sum[3] / cnt,
            arm_wall_sum[4] / cnt,
            velu_wins_cell,
            velu_over_src_cells,
            gl_over_src_cells,
            rnd_over_src_cells,
            velu_fmul_total,
            velu_finv_total
        ));
    }

    let unmatched_disagrees_total = unmatched_outs.iter().filter(|u| u.disagrees).count();
    let unmatched_sat_disagrees = unmatched_outs
        .iter()
        .filter(|u| u.is_sat_draw && u.disagrees)
        .count();
    let unmatched_sat_total = unmatched_outs.iter().filter(|u| u.is_sat_draw).count();

    // Panel 2 aggregation
    let p2_total_runs = prime_outs.len();
    let p2_parity_ok = prime_outs.iter().filter(|o| o.solution_set_parity).count();
    let p2_parity_rate = (p2_parity_ok as f64) / (p2_total_runs as f64);

    let mut p2_cells: BTreeMap<(u64, usize), Vec<&PrimeJobOut>> = BTreeMap::new();
    for o in &prime_outs {
        p2_cells.entry((o.job.p, o.job.fb_size)).or_default().push(o);
    }

    let mut p2_special_j_dsolv_wins = 0usize;
    let mut p2_cell_json = Vec::new();
    let mut b8_peak_ratio_arm = [Vec::<f64>::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut p2_s3_counts_ok = true;

    for (&(p, fb_size), rows) in &p2_cells {
        let mut mean_dsolv = [0.0f64; 5];
        let mut mean_peak = [0.0f64; 5];
        let mut mean_total = [0.0f64; 5];
        let mut mean_wall = [0.0f64; 5];
        let mut mean_s4_terms = [0.0f64; 5];
        let mut s3_cnt = [0usize; 5];
        let mut arm_dsolvs: [Vec<u32>; 5] = Default::default();

        for &r in rows {
            let a = r.job.arm_idx;
            mean_dsolv[a] += r.d_solv as f64;
            mean_peak[a] += r.peak_cells as f64;
            mean_total[a] += r.total_cells as f64;
            mean_wall[a] += r.wall_ms;
            mean_s4_terms[a] += r.job.s4_monomials as f64;
            s3_cnt[a] = r.job.s3_monomials;
            arm_dsolvs[a].push(r.d_solv);
        }
        if s3_cnt != [9, 10, 13, 13, 13] {
            p2_s3_counts_ok = false;
        }
        for a in 0..5 {
            let k = arm_dsolvs[a].len() as f64;
            mean_dsolv[a] /= k;
            mean_peak[a] /= k;
            mean_total[a] /= k;
            mean_wall[a] /= k;
            mean_s4_terms[a] /= k;
        }
        // Check if any non-generic arm beats generic_j_source (idx 2) on >= 75% of draws in d_solv
        let gen_d = &arm_dsolvs[2];
        let mut cell_win = false;
        for a in [0usize, 1, 3, 4] {
            let wins = arm_dsolvs[a]
                .iter()
                .zip(gen_d.iter())
                .filter(|&(&da, &dg)| da < dg)
                .count();
            if (wins as f64) / (gen_d.len() as f64) >= 0.75 {
                cell_win = true;
            }
            if fb_size == 8 {
                b8_peak_ratio_arm[a].push(mean_peak[a] / mean_peak[2]);
            }
        }
        if cell_win {
            p2_special_j_dsolv_wins += 1;
        }
        p2_cell_json.push(format!(
            concat!(
                "{{\"p\":{},\"fb_size\":{},\"s3_monomials\":[{},{},{},{},{}],",
                "\"mean_s4_monomials\":[{:.1},{:.1},{:.1},{:.1},{:.1}],",
                "\"mean_dsolv\":[{:.3},{:.3},{:.3},{:.3},{:.3}],",
                "\"mean_peak_cells\":[{:.1},{:.1},{:.1},{:.1},{:.1}],",
                "\"mean_total_cells\":[{:.1},{:.1},{:.1},{:.1},{:.1}],",
                "\"mean_wall_ms\":[{:.3},{:.3},{:.3},{:.3},{:.3}],",
                "\"peak_ratio_vs_generic\":[{:.4},{:.4},{:.4},{:.4},{:.4}]}}"
            ),
            p,
            fb_size,
            s3_cnt[0],
            s3_cnt[1],
            s3_cnt[2],
            s3_cnt[3],
            s3_cnt[4],
            mean_s4_terms[0],
            mean_s4_terms[1],
            mean_s4_terms[2],
            mean_s4_terms[3],
            mean_s4_terms[4],
            mean_dsolv[0],
            mean_dsolv[1],
            mean_dsolv[2],
            mean_dsolv[3],
            mean_dsolv[4],
            mean_peak[0],
            mean_peak[1],
            mean_peak[2],
            mean_peak[3],
            mean_peak[4],
            mean_total[0],
            mean_total[1],
            mean_total[2],
            mean_total[3],
            mean_total[4],
            mean_wall[0],
            mean_wall[1],
            mean_wall[2],
            mean_wall[3],
            mean_wall[4],
            mean_peak[0] / mean_peak[2],
            mean_peak[1] / mean_peak[2],
            1.0,
            mean_peak[3] / mean_peak[2],
            mean_peak[4] / mean_peak[2],
        ));
    }

    // Check systematic >= 1.25x reduction (i.e. ratio <= 0.80 across all 3 primes at |B|=8)
    let mut falsifier_p2_cells = false;
    for a in [0usize, 1, 3, 4] {
        if b8_peak_ratio_arm[a].len() == 3 && b8_peak_ratio_arm[a].iter().all(|&r| r <= 0.80) {
            falsifier_p2_cells = true;
        }
    }
    let falsifier_p2 = p2_special_j_dsolv_wins > 0 || falsifier_p2_cells;
    let falsifier_triggered = falsifier_p1 || falsifier_p2;

    let elapsed_s = t_start.elapsed().as_secs_f64();
    let galois_dsolv_gap_rate = (galois_dsolv_gaps as f64) / (galois_pairs_total as f64);

    // Build edge-certification JSON arrays
    let bin_velu_json: Vec<String> = bin_edges
        .values()
        .map(|(e, rc, rord)| {
            format!(
                "{{\"n\":{},\"ell\":{},\"src_b\":{},\"tgt_b\":{},\"order\":{},\"rand_b\":{},\"rand_order\":{},\"non_conjugate\":{},\"hom_checks\":{},\"certified\":{}}}",
                e.source.field.n, e.ell, e.source.b, e.target.b, e.order, rc.b, rord, e.non_conjugate, e.hom_checks, e.certified
            )
        })
        .collect();
    let fp_velu_json: Vec<String> = fp_velu_certs
        .iter()
        .map(|&(p, ell, ta, tb, ord, hc, cert)| {
            format!(
                "{{\"p\":{},\"ell\":{},\"tgt_a\":{},\"tgt_b\":{},\"order\":{},\"hom_checks\":{},\"certified\":{}}}",
                p, ell, ta, tb, ord, hc, cert
            )
        })
        .collect();

    let json = format!(
        concat!(
            "{{\n",
            "  \"experiment\": \"PRIME-GALOIS-DREG-PRESENTATION-INV-20261225\",\n",
            "  \"atlas_lead\": \"LEAD-ICE-curve-presentation-invariance\",\n",
            "  \"elapsed_s\": {:.3},\n",
            "  \"falsifier_triggered\": {},\n",
            "  \"falsifier_panel1_triggered\": {},\n",
            "  \"falsifier_panel2_triggered\": {},\n",
            "  \"panel1_total_runs\": {},\n",
            "  \"panel1_sat_planted\": {},\n",
            "  \"panel1_unsat_clean\": {},\n",
            "  \"panel1_degenerate_unit_count\": {},\n",
            "  \"panel1_rust_runs\": {},\n",
            "  \"panel1_rust_msolve_parity\": {},\n",
            "  \"panel1_galois_pairs_total\": {},\n",
            "  \"panel1_galois_dsolv_gaps\": {},\n",
            "  \"panel1_galois_dsolv_gap_rate\": {:.6},\n",
            "  \"panel1a_galois_rank_pairs\": {},\n",
            "  \"panel1a_galois_rank_gaps\": {},\n",
            "  \"panel1a_gl_rank_pairs\": {},\n",
            "  \"panel1a_gl_rank_gaps\": {},\n",
            "  \"panel1_gl_dsolv_range_nu\": {},\n",
            "  \"panel1_planted_witness_ok\": {},\n",
            "  \"panel1_planted_witness_total\": {},\n",
            "  \"panel1_velu_unsat_pairs\": {},\n",
            "  \"panel1_velu_strict_dsolv_wins\": {},\n",
            "  \"panel1a_unmatched_confound_total\": {},\n",
            "  \"panel1a_unmatched_confound_disagrees\": {},\n",
            "  \"panel1a_unmatched_sat_total\": {},\n",
            "  \"panel1a_unmatched_sat_disagrees\": {},\n",
            "  \"panel2_total_runs\": {},\n",
            "  \"panel2_solution_set_parity_ok\": {},\n",
            "  \"panel2_solution_set_parity_rate\": {:.6},\n",
            "  \"panel2_s3_counts_exact_9_10_13\": {},\n",
            "  \"panel2_special_j_dsolv_wins\": {},\n",
            "  \"panel2_b8_systematic_cell_drop\": {},\n",
            "  \"binary_velu_certificates\": [{}],\n",
            "  \"prime_velu_certificates\": [{}],\n",
            "  \"panel1_cell_summaries\": [\n    {}\n  ],\n",
            "  \"panel2_cell_summaries\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        elapsed_s,
        falsifier_triggered,
        falsifier_p1,
        falsifier_p2,
        p1_total_runs,
        p1_sat_planted,
        p1_unsat_clean,
        p1_degenerate_unit,
        p1_rust_runs,
        p1_rust_parity,
        galois_pairs_total,
        galois_dsolv_gaps,
        galois_dsolv_gap_rate,
        galois_rank_pairs_1a,
        galois_rank_gaps_1a,
        gl_rank_pairs_1a,
        gl_rank_gaps_1a,
        gl_dsolv_range_nu,
        planted_src_gal_gl_ok,
        planted_src_gal_gl_total,
        p1_velu_unsat_pairs,
        p1_velu_strict_dsolv_wins,
        unmatched_outs.len(),
        unmatched_disagrees_total,
        unmatched_sat_total,
        unmatched_sat_disagrees,
        p2_total_runs,
        p2_parity_ok,
        p2_parity_rate,
        p2_s3_counts_ok,
        p2_special_j_dsolv_wins,
        falsifier_p2_cells,
        bin_velu_json.join(", "),
        fp_velu_json.join(", "),
        p1_cell_json.join(",\n    "),
        p2_cell_json.join(",\n    "),
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create results dir");
    }
    fs::write(&out_path, &json).expect("write measurements.json");

    // Print concise summary to stdout (escaped clean text)
    println!(
        "{}",
        json_escape(&format!(
            "DONE elapsed={elapsed_s:.3}s P1_runs={p1_total_runs} degen={p1_degenerate_unit} galois_gap={galois_dsolv_gaps}/{galois_pairs_total} rank_gap={galois_rank_gaps_1a}/{galois_rank_pairs_1a} gl_rank_gap={gl_rank_gaps_1a}/{gl_rank_pairs_1a} rust_parity={p1_rust_parity}/{p1_rust_runs} planted={planted_src_gal_gl_ok}/{planted_src_gal_gl_total} velu_wins={p1_velu_strict_dsolv_wins}/{p1_velu_unsat_pairs} unmatched_sat_disagree={unmatched_sat_disagrees}/{unmatched_sat_total} | P2_runs={p2_total_runs} parity={p2_parity_ok}/{p2_total_runs} s3_9_10_13={p2_s3_counts_ok} p2_wins={p2_special_j_dsolv_wins} falsifier={falsifier_triggered}"
        ))
    );
}
