#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::sync::Mutex;
use std::thread;
use std::time::Instant;

use semaev_solving_degree_lb::field_ec::{
    exhaust_decomposable_abscissae, sample_factor_base, sample_sat_target, sample_unsat_target,
    Curve, Rng,
};
use semaev_solving_degree_lb::macaulay::{
    binom, profile_affine_pc_refutation_degree, profile_homogeneous_first_fall,
    profile_quotient_xl_degree, theoretical_bfs_and_macaulay,
};
use semaev_solving_degree_lb::msolve_runner::{locate_msolve_binary, run_msolve_f4, MsolveVerdict};
use semaev_solving_degree_lb::semaev_poly::{
    build_mb_multivariate, build_mb_univariate, build_planted_rr_quadratics,
    build_semi_regular_random_ctrl, build_symmetric_fb_equations, build_unsym_semaev_poly,
    elem_sym_values, reduce_mod_mb_box, SymDecomposer,
};

const MASTER_SEED: u64 = 0x5E4A_E720_2612_2201;
const DOM_FB_A: u64 = 0x1111_2222_3333_4444;
const DOM_FB_AP: u64 = 0x5555_6666_7777_8888;
const DOM_TGT_A: u64 = 0x9999_AAAA_BBBB_CCCC;
const DOM_TGT_AP: u64 = 0xDDDD_EEEE_FFFF_0001;
const DOM_RND_A: u64 = 0xCAFE_BABE_2026_1222;
const DOM_RND_AP: u64 = 0xDEAD_BEEF_2026_1222;

#[derive(Clone, Copy, Debug)]
struct PrimeCurveSpec {
    p: u64,
    class_name: &'static str,
    a: u64,
    b: u64,
    j: u64,
}

const ALL_CURVES: &[PrimeCurveSpec] = &[
    PrimeCurveSpec { p: 4093,  class_name: "ord",   a: 1, b: 2, j: 3570 },
    PrimeCurveSpec { p: 4093,  class_name: "j0",    a: 0, b: 7, j: 0 },
    PrimeCurveSpec { p: 4093,  class_name: "j1728", a: 5, b: 0, j: 1728 },
    PrimeCurveSpec { p: 6133,  class_name: "ord",   a: 1, b: 2, j: 1814 },
    PrimeCurveSpec { p: 6133,  class_name: "j0",    a: 0, b: 7, j: 0 },
    PrimeCurveSpec { p: 6133,  class_name: "j1728", a: 5, b: 0, j: 1728 },
    PrimeCurveSpec { p: 8209,  class_name: "ord",   a: 1, b: 2, j: 7098 },
    PrimeCurveSpec { p: 8209,  class_name: "j0",    a: 0, b: 7, j: 0 },
    PrimeCurveSpec { p: 8209,  class_name: "j1728", a: 5, b: 0, j: 1728 },
    PrimeCurveSpec { p: 12289, class_name: "ord",   a: 1, b: 2, j: 7084 },
    PrimeCurveSpec { p: 12289, class_name: "j0",    a: 0, b: 7, j: 0 },
    PrimeCurveSpec { p: 12289, class_name: "j1728", a: 5, b: 0, j: 1728 },
    PrimeCurveSpec { p: 16417, class_name: "ord",   a: 1, b: 2, j: 2407 },
    PrimeCurveSpec { p: 16417, class_name: "j0",    a: 0, b: 7, j: 0 },
    PrimeCurveSpec { p: 16417, class_name: "j1728", a: 5, b: 0, j: 1728 },
    PrimeCurveSpec { p: 28657, class_name: "ord",   a: 1, b: 2, j: 20531 },
    PrimeCurveSpec { p: 28657, class_name: "j0",    a: 0, b: 7, j: 0 },
    PrimeCurveSpec { p: 28657, class_name: "j1728", a: 5, b: 0, j: 1728 },
];

#[derive(Clone, Debug)]
struct JobSpec {
    panel: u8, // 1 or 2
    curve_spec: PrimeCurveSpec,
    m: usize,
    d: usize,
    stream: &'static str, // "A" or "A_prime"
    include_planted: bool,
}

#[derive(Clone, Debug)]
struct ArmRow {
    panel: u8,
    p: u64,
    curve_class: &'static str,
    m: usize,
    d: usize,
    stream: &'static str,
    regime: &'static str, // "SAT" or "UNSAT"
    arm: &'static str,
    deg0: usize,
    d_sr_reg: usize,
    d_sr_solv: usize,
    d_mac: usize,
    d_ff: usize,
    ff_hom_rows: usize,
    ff_hom_cols: usize,
    ff_hom_rank: usize,
    ff_hom_nullity: usize,
    ff_nontrivial_syz: usize,
    d_xl_quot: Option<usize>,
    d_pc_aff: Option<usize>,
    d_solv: usize,
    d_solv_raw: usize,
    first_zero_red_deg: usize,
    f4_rounds: usize,
    max_f4_rows: usize,
    max_f4_cols: usize,
    zero_reductions: usize,
    macaulay_aff_width: usize,
    mitm_width: usize,
    verified_exact: bool,
    wall_ns: u64,
}

fn read_peak_rss_kb() -> u64 {
    if let Ok(txt) = fs::read_to_string("/proc/self/status") {
        for line in txt.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(num_s) = rest.split_whitespace().next() {
                    if let Ok(v) = num_s.parse::<u64>() {
                        return v;
                    }
                }
            }
        }
    }
    0
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

fn execute_job(job: &JobSpec, msolve_bin: &str) -> Vec<ArmRow> {
    let p = job.curve_spec.p;
    let curve = Curve::new(
        p,
        job.curve_spec.a,
        job.curve_spec.b,
        job.curve_spec.class_name,
        job.curve_spec.j,
    );
    let pool = curve.enumerate_canonical_abscissa_points();
    let salt = ((p << 20)
        ^ ((job.m as u64) << 12)
        ^ ((job.d as u64) << 6)
        ^ (match job.curve_spec.class_name {
            "ord" => 1,
            "j0" => 2,
            _ => 3,
        }))
    .wrapping_add((job.panel as u64) * 0x1000_0003);

    let (dom_fb, dom_tgt, dom_rnd) = if job.stream == "A" {
        (DOM_FB_A, DOM_TGT_A, DOM_RND_A)
    } else {
        (DOM_FB_AP, DOM_TGT_AP, DOM_RND_AP)
    };

    let mut rng_fb = Rng::from_seed_and_domain(MASTER_SEED, dom_fb, salt);
    let mut rng_tgt = Rng::from_seed_and_domain(MASTER_SEED, dom_tgt, salt);
    let mut rng_rnd = Rng::from_seed_and_domain(MASTER_SEED, dom_rnd, salt);

    let m = job.m;
    let d = job.d;
    let fb = sample_factor_base(&pool, d, &mut rng_fb);
    let fb_x: Vec<u64> = fb.iter().map(|pt| pt.0).collect();
    let decomp_set = exhaust_decomposable_abscissae(&curve, &fb, m);

    let (r_sat, q_sat) = sample_sat_target(&curve, &fb, m, &mut rng_tgt);
    let (r_unsat, q_unsat_ref) = sample_unsat_target(&curve, &pool, &decomp_set, m, &mut rng_tgt);

    let mb_uni = build_mb_univariate(&fb_x, p);
    let mbs: Vec<_> = (0..m)
        .map(|vi| build_mb_multivariate(&mb_uni, m, vi))
        .collect();
    let max_ind = (1usize << (m - 1)).max(d);
    let decomp = SymDecomposer::new(m, max_ind, p);
    let ebs = build_symmetric_fb_equations(&mbs, &decomp, p);

    let mitm_exp = m.div_ceil(2);
    let mitm_width = d.pow(mitm_exp as u32);

    let mut rows = Vec::with_capacity(8);

    for &(regime, r_pt, ref_pts) in &[
        ("SAT", r_sat, q_sat.as_slice()),
        ("UNSAT", r_unsat, q_unsat_ref.as_slice()),
    ] {
        let is_unsat = regime == "UNSAT";
        let s_raw = build_unsym_semaev_poly(m, curve.a, curve.b, r_pt.0, p);
        let s_red = reduce_mod_mb_box(&s_raw, m, &mb_uni, p);
        let sym_m = decomp.decompose(&s_raw);

        // Ground-truth algebraic evaluation check on SAT
        let mut sat_eval_ok = true;
        if !is_unsat {
            let xs: Vec<u64> = ref_pts.iter().map(|pt| pt.0).collect();
            let es = elem_sym_values(&xs, p);
            sat_eval_ok = s_raw.eval(&xs, p) == 0
                && s_red.eval(&xs, p) == 0
                && sym_m.eval(&es, p) == 0
                && ebs.iter().all(|eb| eb.eval(&es, p) == 0);
        }

        // 1. Arm: unsym_semaev (quotient-reduced active F4 + raw F4 cross-check + quotient XL + hom Macaulay)
        {
            let mut sys_red = vec![s_red.clone()];
            sys_red.extend(mbs.clone());
            let mut sys_raw = vec![s_raw.clone()];
            sys_raw.extend(mbs.clone());

            let deg0_red = s_red.total_deg();
            let (d_sr_reg, d_sr_solv, d_mac_raw) =
                theoretical_bfs_and_macaulay(m, m * (1 << (m - 1)), d);
            let prof_hom = profile_homogeneous_first_fall(&sys_red, m, deg0_red + d + 2, p);
            let d_xl = if d.pow(m as u32) <= 700 {
                Some(profile_quotient_xl_degree(&s_red, m, &mb_uni, is_unsat, p).0)
            } else {
                None
            };
            let d_pc = if is_unsat && m <= 3 && d <= 5 {
                profile_affine_pc_refutation_degree(&sys_red, m, 22, 2200, p).map(|x| x.0)
            } else {
                None
            };

            let ms_red = run_msolve_f4(msolve_bin, &sys_red, m, p, 15_000);
            let ms_raw = if job.panel == 1 {
                Some(run_msolve_f4(msolve_bin, &sys_raw, m, p, 15_000))
            } else {
                None
            };
            let d_solv_raw = ms_raw
                .as_ref()
                .map(|r| r.d_solv)
                .unwrap_or_else(|| ms_red.d_solv.max(m * (1 << (m - 1))));
            let expected_v = if is_unsat {
                MsolveVerdict::Unsat
            } else {
                MsolveVerdict::Sat
            };
            let raw_ok = ms_raw
                .as_ref()
                .map(|r| r.verdict == expected_v)
                .unwrap_or(true);

            rows.push(ArmRow {
                panel: job.panel,
                p,
                curve_class: job.curve_spec.class_name,
                m,
                d,
                stream: job.stream,
                regime,
                arm: "unsym_semaev",
                deg0: m * (1 << (m - 1)),
                d_sr_reg,
                d_sr_solv,
                d_mac: d_mac_raw,
                d_ff: prof_hom.d_ff,
                ff_hom_rows: prof_hom.ff_hom_rows,
                ff_hom_cols: prof_hom.ff_hom_cols,
                ff_hom_rank: prof_hom.ff_hom_rank,
                ff_hom_nullity: prof_hom.ff_hom_nullity,
                ff_nontrivial_syz: prof_hom.ff_nontrivial_syz,
                d_xl_quot: d_xl,
                d_pc_aff: d_pc,
                d_solv: ms_red.d_solv,
                d_solv_raw,
                first_zero_red_deg: ms_red.first_zero_red_deg,
                f4_rounds: ms_red.f4_rounds,
                max_f4_rows: ms_red.max_rows,
                max_f4_cols: ms_red.max_cols,
                zero_reductions: ms_red.zero_reductions,
                macaulay_aff_width: binom(m + ms_red.d_solv, m),
                mitm_width,
                verified_exact: sat_eval_ok && ms_red.verdict == expected_v && raw_ok,
                wall_ns: ms_red.wall_ns,
            });
        }

        // 2. Arm: sym_semaev
        let deg0_sym = 1usize << (m - 1);
        let (sr_reg_sym, sr_solv_sym, d_mac_sym) =
            theoretical_bfs_and_macaulay(m, deg0_sym, d);
        let mut sym_sys = vec![sym_m.clone()];
        sym_sys.extend(ebs.clone());
        {
            let prof_hom = profile_homogeneous_first_fall(&sym_sys, m, sr_solv_sym + 3, p);
            let d_pc = if is_unsat && ((m == 2) || (m == 3 && d <= 5)) {
                profile_affine_pc_refutation_degree(&sym_sys, m, 20, 2200, p).map(|x| x.0)
            } else {
                None
            };
            let ms = run_msolve_f4(msolve_bin, &sym_sys, m, p, 15_000);
            let expected_v = if is_unsat {
                MsolveVerdict::Unsat
            } else {
                MsolveVerdict::Sat
            };
            rows.push(ArmRow {
                panel: job.panel,
                p,
                curve_class: job.curve_spec.class_name,
                m,
                d,
                stream: job.stream,
                regime,
                arm: "sym_semaev",
                deg0: deg0_sym,
                d_sr_reg: sr_reg_sym,
                d_sr_solv: sr_solv_sym,
                d_mac: d_mac_sym,
                d_ff: prof_hom.d_ff,
                ff_hom_rows: prof_hom.ff_hom_rows,
                ff_hom_cols: prof_hom.ff_hom_cols,
                ff_hom_rank: prof_hom.ff_hom_rank,
                ff_hom_nullity: prof_hom.ff_hom_nullity,
                ff_nontrivial_syz: prof_hom.ff_nontrivial_syz,
                d_xl_quot: None,
                d_pc_aff: d_pc,
                d_solv: ms.d_solv,
                d_solv_raw: ms.d_solv,
                first_zero_red_deg: ms.first_zero_red_deg,
                f4_rounds: ms.f4_rounds,
                max_f4_rows: ms.max_rows,
                max_f4_cols: ms.max_cols,
                zero_reductions: ms.zero_reductions,
                macaulay_aff_width: binom(m + ms.d_solv, m),
                mitm_width,
                verified_exact: sat_eval_ok && ms.verdict == expected_v,
                wall_ns: ms.wall_ns,
            });
        }

        // 3. Arm: semi_regular_random_ctrl (matched degrees (2^{m-1}, d, ..., d))
        {
            let sr_sys = build_semi_regular_random_ctrl(m, deg0_sym, d, &mut rng_rnd, p);
            let prof_hom = profile_homogeneous_first_fall(&sr_sys, m, sr_solv_sym + 3, p);
            let d_pc = if (m == 2) || (m == 3 && d <= 5) {
                profile_affine_pc_refutation_degree(&sr_sys, m, 20, 2200, p).map(|x| x.0)
            } else {
                None
            };
            let ms = run_msolve_f4(msolve_bin, &sr_sys, m, p, 15_000);
            rows.push(ArmRow {
                panel: job.panel,
                p,
                curve_class: job.curve_spec.class_name,
                m,
                d,
                stream: job.stream,
                regime,
                arm: "semi_regular_random_ctrl",
                deg0: deg0_sym,
                d_sr_reg: sr_reg_sym,
                d_sr_solv: sr_solv_sym,
                d_mac: d_mac_sym,
                d_ff: prof_hom.d_ff,
                ff_hom_rows: prof_hom.ff_hom_rows,
                ff_hom_cols: prof_hom.ff_hom_cols,
                ff_hom_rank: prof_hom.ff_hom_rank,
                ff_hom_nullity: prof_hom.ff_hom_nullity,
                ff_nontrivial_syz: prof_hom.ff_nontrivial_syz,
                d_xl_quot: None,
                d_pc_aff: d_pc,
                d_solv: ms.d_solv,
                d_solv_raw: ms.d_solv,
                first_zero_red_deg: ms.first_zero_red_deg,
                f4_rounds: ms.f4_rounds,
                max_f4_rows: ms.max_rows,
                max_f4_cols: ms.max_cols,
                zero_reductions: ms.zero_reductions,
                macaulay_aff_width: binom(m + ms.d_solv, m),
                mitm_width,
                verified_exact: ms.verdict != MsolveVerdict::Timeout,
                wall_ns: ms.wall_ns,
            });
        }

        // 4. Arm: planted_syzygy_ctrl (Panel 1)
        if job.include_planted {
            let (q1, q2) = build_planted_rr_quadratics(&curve, ref_pts, m);
            let mut planted_ok = true;
            if !is_unsat {
                let xs: Vec<u64> = ref_pts.iter().map(|pt| pt.0).collect();
                let es = elem_sym_values(&xs, p);
                planted_ok = q1.eval(&es, p) == 0 && q2.eval(&es, p) == 0;
            }
            let mut pl_sys = sym_sys;
            pl_sys.push(q1);
            pl_sys.push(q2);
            let prof_hom = profile_homogeneous_first_fall(&pl_sys, m, sr_solv_sym + 2, p);
            let ms = run_msolve_f4(msolve_bin, &pl_sys, m, p, 15_000);
            let expected_v = if is_unsat {
                MsolveVerdict::Unsat
            } else {
                MsolveVerdict::Sat
            };
            rows.push(ArmRow {
                panel: job.panel,
                p,
                curve_class: job.curve_spec.class_name,
                m,
                d,
                stream: job.stream,
                regime,
                arm: "planted_syzygy_ctrl",
                deg0: deg0_sym,
                d_sr_reg: sr_reg_sym,
                d_sr_solv: sr_solv_sym,
                d_mac: d_mac_sym,
                d_ff: prof_hom.d_ff,
                ff_hom_rows: prof_hom.ff_hom_rows,
                ff_hom_cols: prof_hom.ff_hom_cols,
                ff_hom_rank: prof_hom.ff_hom_rank,
                ff_hom_nullity: prof_hom.ff_hom_nullity,
                ff_nontrivial_syz: prof_hom.ff_nontrivial_syz,
                d_xl_quot: None,
                d_pc_aff: None,
                d_solv: ms.d_solv,
                d_solv_raw: ms.d_solv,
                first_zero_red_deg: ms.first_zero_red_deg,
                f4_rounds: ms.f4_rounds,
                max_f4_rows: ms.max_rows,
                max_f4_cols: ms.max_cols,
                zero_reductions: ms.zero_reductions,
                macaulay_aff_width: binom(m + ms.d_solv, m),
                mitm_width,
                verified_exact: sat_eval_ok && planted_ok && ms.verdict == expected_v,
                wall_ns: ms.wall_ns,
            });
        }
    }

    rows
}

fn opt_usize_json(v: Option<usize>) -> String {
    match v {
        Some(n) => n.to_string(),
        None => "null".to_string(),
    }
}

fn main() {
    let mut out_path = PathBuf::from("results/measurements.json");
    let args: Vec<String> = env::args().collect();
    let mut idx = 1usize;
    while idx < args.len() {
        if args[idx] == "--out" && idx + 1 < args.len() {
            out_path = PathBuf::from(&args[idx + 1]);
            idx += 2;
        } else {
            idx += 1;
        }
    }

    let t_start = Instant::now();
    let msolve_bin = locate_msolve_binary();

    // Build deterministic job list for Panel 1 (p = 4093, all 3 curve classes, m=2..4, d=2..8, 4 arms)
    // and Panel 2 (5 remaining primes, all 3 curve classes, m=2..4, d in {3, 5, 8}, 3 core arms).
    let mut jobs = Vec::new();
    for &cs in &ALL_CURVES[..3] {
        for m in [2usize, 3, 4] {
            for d in 2..=8 {
                for stream in ["A", "A_prime"] {
                    jobs.push(JobSpec {
                        panel: 1,
                        curve_spec: cs,
                        m,
                        d,
                        stream,
                        include_planted: true,
                    });
                }
            }
        }
    }
    for &cs in &ALL_CURVES[3..] {
        for m in [2usize, 3, 4] {
            for d in [3usize, 5, 8] {
                for stream in ["A", "A_prime"] {
                    jobs.push(JobSpec {
                        panel: 2,
                        curve_spec: cs,
                        m,
                        d,
                        stream,
                        include_planted: false,
                    });
                }
            }
        }
    }

    // Sort jobs heaviest-first (`m=4, d=8` first) for optimal load balance across 16 workers,
    // then re-sort output rows deterministically by `job_idx`!
    let mut work_order: Vec<usize> = (0..jobs.len()).collect();
    work_order.sort_unstable_by_key(|&ji| std::cmp::Reverse((jobs[ji].m, jobs[ji].d)));

    let queue_idx = Mutex::new(0usize);
    let results_by_job: Mutex<Vec<(usize, Vec<ArmRow>)>> = Mutex::new(Vec::with_capacity(jobs.len()));
    let num_workers = 16usize;

    thread::scope(|s| {
        for _ in 0..num_workers {
            s.spawn(|| loop {
                let next_pos = {
                    let mut guard = queue_idx.lock().unwrap();
                    if *guard >= work_order.len() {
                        None
                    } else {
                        let p = *guard;
                        *guard += 1;
                        Some(p)
                    }
                };
                let Some(pos) = next_pos else {
                    break;
                };
                let ji = work_order[pos];
                let out_rows = execute_job(&jobs[ji], &msolve_bin);
                results_by_job.lock().unwrap().push((ji, out_rows));
            });
        }
    });

    let mut collected = results_by_job.into_inner().unwrap();
    collected.sort_unstable_by_key(|x| x.0);
    let all_rows: Vec<ArmRow> = collected.into_iter().flat_map(|(_, r)| r).collect();

    let elapsed_s = t_start.elapsed().as_secs_f64();
    let peak_rss_kb = read_peak_rss_kb();

    let total_runs = all_rows.len();
    let verified_runs = all_rows.iter().filter(|r| r.verified_exact).count();
    assert_eq!(
        verified_runs, total_runs,
        "exactness gate failure: {verified_runs}/{total_runs} verified"
    );

    // Aggregate Panel 1 `(m, d, arm)` degree summary across p = 4093 `{ord, j0, j1728} x {SAT, UNSAT} x {A, A'}` (n = 12 per cell)
    let mut cell_groups: BTreeMap<(usize, usize, &'static str), Vec<&ArmRow>> = BTreeMap::new();
    for r in all_rows.iter().filter(|r| r.panel == 1) {
        cell_groups.entry((r.m, r.d, r.arm)).or_default().push(r);
    }

    // Compute OLS slopes across d = 3..8 for each (m, arm) on Panel 1 medians
    let xs_d38 = [3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
    let mut slopes: BTreeMap<(usize, &'static str), f64> = BTreeMap::new();
    let mut ladder_tables: BTreeMap<(usize, &'static str), Vec<usize>> = BTreeMap::new();
    let mut ladder_ff_tables: BTreeMap<(usize, &'static str), Vec<usize>> = BTreeMap::new();

    for m in [2usize, 3, 4] {
        for arm in [
            "unsym_semaev",
            "sym_semaev",
            "semi_regular_random_ctrl",
            "planted_syzygy_ctrl",
        ] {
            let mut dsolv_vec = Vec::with_capacity(7);
            let mut dff_vec = Vec::with_capacity(7);
            for d in 2..=8 {
                let grp = cell_groups.get(&(m, d, arm)).unwrap();
                let mut ds: Vec<usize> = grp.iter().map(|r| r.d_solv).collect();
                ds.sort_unstable();
                dsolv_vec.push(ds[ds.len() / 2]);
                let mut dfs: Vec<usize> = grp.iter().map(|r| r.d_ff).collect();
                dfs.sort_unstable();
                dff_vec.push(dfs[dfs.len() / 2]);
            }
            let ys: Vec<f64> = dsolv_vec[1..].iter().map(|&v| v as f64).collect();
            slopes.insert((m, arm), ols_slope(&xs_d38, &ys));
            ladder_tables.insert((m, arm), dsolv_vec);
            ladder_ff_tables.insert((m, arm), dff_vec);
        }
    }

    // Check sym_semaev vs semi_regular_random_ctrl drop across all runs (`sym_semaev` vs matched `semi_regular_random_ctrl`)
    let mut sym_drop_below_sr_count = 0usize;
    let mut planted_drop_count = 0usize;
    let mut planted_d48_total = 0usize;

    for m in [2usize, 3, 4] {
        for d in 2..=8 {
            let sym_d = ladder_tables[&(m, "sym_semaev")][d - 2];
            let sr_d = ladder_tables[&(m, "semi_regular_random_ctrl")][d - 2];
            if sym_d < sr_d {
                sym_drop_below_sr_count += 1;
            }
            if d >= 4 {
                planted_d48_total += 1;
                let pl_d = ladder_tables[&(m, "planted_syzygy_ctrl")][d - 2];
                let pl_ff = ladder_ff_tables[&(m, "planted_syzygy_ctrl")][d - 2];
                if pl_d < sr_d && pl_ff <= 3 {
                    planted_drop_count += 1;
                }
            }
        }
    }

    // Check multi-prime and curve-class invariance across all 6 primes & 3 curve classes for sym_semaev
    let mut prime_curve_deviations = 0usize;
    for r in all_rows.iter().filter(|r| r.arm == "sym_semaev") {
        if r.d_solv != r.d_sr_solv || r.d_ff != r.d_sr_solv {
            prime_curve_deviations += 1;
        }
    }

    let slope_unsym_m3 = slopes[&(3, "unsym_semaev")];
    let slope_unsym_m4 = slopes[&(4, "unsym_semaev")];
    let slope_sym_m3 = slopes[&(3, "sym_semaev")];
    let slope_sym_m4 = slopes[&(4, "sym_semaev")];

    let falsifier_triggered = slope_unsym_m3 < 0.80
        || slope_unsym_m4 < 0.80
        || slope_sym_m3 < 0.80
        || slope_sym_m4 < 0.80
        || sym_drop_below_sr_count > 0;

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create results dir");
    }

    let mut json = String::with_capacity(all_rows.len() * 340 + 4096);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"SEMAEV-SOLVING-DEGREE-LB-20261222\",\n");
    json.push_str("  \"atlas_lead\": \"LEAD-ICE-semaev-solver-degree-lower-bound\",\n");
    json.push_str(&format!("  \"msolve_binary\": \"{msolve_bin}\",\n"));
    json.push_str(&format!("  \"total_runs\": {total_runs},\n"));
    json.push_str(&format!("  \"verified_runs\": {verified_runs},\n"));
    json.push_str("  \"exact_sat_unsat_consistency\": 1.0,\n");
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    json.push_str(&format!(
        "  \"sym_drop_below_semiregular_cells\": {sym_drop_below_sr_count},\n"
    ));
    json.push_str(&format!(
        "  \"sym_prime_and_cm_curve_deviations\": {prime_curve_deviations},\n"
    ));
    json.push_str(&format!(
        "  \"planted_syzygy_detected_d4_to_8\": \"{planted_drop_count}/{planted_d48_total}\",\n"
    ));
    json.push_str(&format!("  \"elapsed_s\": {elapsed_s:.4},\n"));
    json.push_str(&format!("  \"peak_rss_kb\": {peak_rss_kb},\n"));

    json.push_str("  \"ols_slopes_d3_to_8\": {\n");
    let slope_keys = [
        (2usize, "unsym_semaev"),
        (2, "sym_semaev"),
        (2, "semi_regular_random_ctrl"),
        (2, "planted_syzygy_ctrl"),
        (3, "unsym_semaev"),
        (3, "sym_semaev"),
        (3, "semi_regular_random_ctrl"),
        (3, "planted_syzygy_ctrl"),
        (4, "unsym_semaev"),
        (4, "sym_semaev"),
        (4, "semi_regular_random_ctrl"),
        (4, "planted_syzygy_ctrl"),
    ];
    for (i, &(m, arm)) in slope_keys.iter().enumerate() {
        let comma = if i + 1 < slope_keys.len() { "," } else { "" };
        json.push_str(&format!(
            "    \"m{m}_{arm}\": {:.6}{comma}\n",
            slopes[&(m, arm)]
        ));
    }
    json.push_str("  },\n");

    json.push_str("  \"d_solv_ladders_d2_to_8\": {\n");
    for (i, &(m, arm)) in slope_keys.iter().enumerate() {
        let comma = if i + 1 < slope_keys.len() { "," } else { "" };
        json.push_str(&format!(
            "    \"m{m}_{arm}\": {:?}{comma}\n",
            ladder_tables[&(m, arm)]
        ));
    }
    json.push_str("  },\n");

    json.push_str("  \"d_ff_ladders_d2_to_8\": {\n");
    for (i, &(m, arm)) in slope_keys.iter().enumerate() {
        let comma = if i + 1 < slope_keys.len() { "," } else { "" };
        json.push_str(&format!(
            "    \"m{m}_{arm}\": {:?}{comma}\n",
            ladder_ff_tables[&(m, arm)]
        ));
    }
    json.push_str("  },\n");

    json.push_str("  \"runs\": [\n");
    for (idx, r) in all_rows.iter().enumerate() {
        let comma = if idx + 1 < all_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"panel\":{},\"p\":{},\"curve\":\"{}\",\"m\":{},\"d\":{},\"stream\":\"{}\",\"regime\":\"{}\",\"arm\":\"{}\",\"deg0\":{},\"d_sr_reg\":{},\"d_sr_solv\":{},\"d_mac\":{},\"d_ff\":{},\"ff_hom_rows\":{},\"ff_hom_cols\":{},\"ff_hom_rank\":{},\"ff_hom_nullity\":{},\"ff_nontrivial_syz\":{},\"d_xl_quot\":{},\"d_pc_aff\":{},\"d_solv\":{},\"d_solv_raw\":{},\"first_zero_red_deg\":{},\"f4_rounds\":{},\"max_f4_rows\":{},\"max_f4_cols\":{},\"zero_reductions\":{},\"macaulay_aff_width\":{},\"mitm_width\":{},\"verified_exact\":{},\"wall_ns\":{}}}{comma}\n",
            r.panel,
            r.p,
            r.curve_class,
            r.m,
            r.d,
            r.stream,
            r.regime,
            r.arm,
            r.deg0,
            r.d_sr_reg,
            r.d_sr_solv,
            r.d_mac,
            r.d_ff,
            r.ff_hom_rows,
            r.ff_hom_cols,
            r.ff_hom_rank,
            r.ff_hom_nullity,
            r.ff_nontrivial_syz,
            opt_usize_json(r.d_xl_quot),
            opt_usize_json(r.d_pc_aff),
            r.d_solv,
            r.d_solv_raw,
            r.first_zero_red_deg,
            r.f4_rounds,
            r.max_f4_rows,
            r.max_f4_cols,
            r.zero_reductions,
            r.macaulay_aff_width,
            r.mitm_width,
            r.verified_exact,
            r.wall_ns
        ));
    }
    json.push_str("  ]\n}\n");

    fs::write(&out_path, json).expect("write measurements.json");
    println!(
        "Wrote {} ({total_runs} runs verified 100%, falsifier_triggered={falsifier_triggered}, elapsed={elapsed_s:.2}s)",
        out_path.display()
    );
}
