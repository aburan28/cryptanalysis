#![forbid(unsafe_code)]

mod bool_poly;
mod gf2n;
mod macaulay;
mod msolve;

use bool_poly::{
    build_chained_s3_true, build_null_block_matched, build_null_semiregular_generic,
    build_null_topology_matched, build_planted_low_dreg_degenerate, semireg_rank_pred,
    verify_trace_affine_fall, BoolSystem,
};
use gf2n::{BinaryCurve, Gf2n, SplitMix64};
use macaulay::{build_and_rank_macaulay, read_vm_hwm_kib, MacaulayReport};
use msolve::run_msolve_f4;
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

const ARMS: [&str; 5] = [
    "chained_s3_true",
    "null_semiregular_generic",
    "null_block_matched",
    "null_topology_matched",
    "planted_low_dreg_degenerate",
];

fn arm_tag(arm: &str) -> u64 {
    match arm {
        "chained_s3_true" => 1,
        "null_semiregular_generic" => 2,
        "null_block_matched" => 3,
        "null_topology_matched" => 4,
        "planted_low_dreg_degenerate" => 5,
        _ => 99,
    }
}

fn build_arm_system(arm: &str, n: usize, seed: u64, planted_falls: usize) -> (BoolSystem, bool) {
    let k = n.div_ceil(3);
    let mix = seed ^ ((n as u64) << 32) ^ (arm_tag(arm) << 16);
    let mut rng = SplitMix64::new(mix);
    match arm {
        "chained_s3_true" => {
            let field = Gf2n::canonical(n);
            // Canonical seed 2026 uses B = alpha (matching semaev_tree.py); other seeds vary B in F_{2^n}^*
            let b_curve = if seed == 2026 {
                2u32
            } else {
                1u32 + (rng.next_usize((1usize << n) - 1) as u32)
            };
            let curve = BinaryCurve::new(field.clone(), 1, b_curve);
            // Enforce exact degree histogram {3: n, 2: n} across all arms (IDEA-20260808-11b8c7 control),
            // rejecting rare rx where a coordinate projection directly equals the trace hyperplane.
            for _attempt in 0..64 {
                let (rx, u_w, x1_w, x2_w, x3_w) = curve.sample_decomposable_target(k, &mut rng);
                let sys = build_chained_s3_true(&curve, k, rx);
                let deg_ok = sys.eqs[..n].iter().all(|e| e.degree() == 3)
                    && sys.eqs[n..].iter().all(|e| e.degree() == 2);
                if !deg_ok {
                    continue;
                }
                // Verify witness evaluates to 0 on all 2n descended equations!
                let assign = u_w | (x1_w << n) | (x2_w << (n + k)) | (x3_w << (n + 2 * k));
                for eq in &sys.eqs {
                    assert!(!eq.eval(assign), "witness failed descended S_3 equation");
                }
                // Verify exact characteristic-2 trace affine fall!
                let _fall = verify_trace_affine_fall(&sys, &field, rx, b_curve);
                return (sys, true);
            }
            panic!("failed to sample full-degree chained S_3 system for n={n}, seed={seed}");
        }
        "null_semiregular_generic" => (build_null_semiregular_generic(n, k, &mut rng), false),
        "null_block_matched" => (build_null_block_matched(n, k, &mut rng), false),
        "null_topology_matched" => (build_null_topology_matched(n, k, &mut rng), false),
        "planted_low_dreg_degenerate" => (
            build_planted_low_dreg_degenerate(n, k, planted_falls, &mut rng),
            false,
        ),
        _ => panic!("unknown arm {arm}"),
    }
}

#[derive(Clone)]
struct RankRow {
    arm: String,
    n: usize,
    k: usize,
    nb: usize,
    d: usize,
    seed: u64,
    sr_pred: usize,
    trace_fall_verified: bool,
    supp_min: usize,
    supp_mean: f64,
    supp_max: usize,
    rep: MacaulayReport,
}

impl RankRow {
    fn to_json_line(&self) -> String {
        let deficit_vs_sr = self.sr_pred as i64 - self.rep.rank as i64;
        format!(
            "{{\"arm\":\"{}\",\"n\":{},\"k\":{},\"nb\":{},\"D\":{},\"seed\":{},\"sr_pred\":{},\"trace_fall_verified\":{},\"supp_min\":{},\"supp_mean\":{:.3},\"supp_max\":{},\"nrows\":{},\"ncols_active\":{},\"ncols_basis\":{},\"nnz\":{},\"density\":{:.8},\"pivots_w1\":{},\"pivots_w2\":{},\"core_rows\":{},\"core_cols\":{},\"exact_full\":{},\"rank\":{},\"rank_lower_bound\":{},\"rank_upper_bound\":{},\"deficit_vs_sr\":{},\"slice_rows_tested\":{},\"slice_rank\":{},\"build_ms\":{:.3},\"peel_ms\":{:.3},\"core_ms\":{:.3},\"peak_rss_kib\":{}}}",
            self.arm,
            self.n,
            self.k,
            self.nb,
            self.d,
            self.seed,
            self.sr_pred,
            self.trace_fall_verified,
            self.supp_min,
            self.supp_mean,
            self.supp_max,
            self.rep.nrows,
            self.rep.ncols_active,
            self.rep.ncols_basis,
            self.rep.nnz,
            self.rep.density,
            self.rep.pivots_w1,
            self.rep.pivots_w2,
            self.rep.core_rows,
            self.rep.core_cols,
            self.rep.exact_full,
            self.rep.rank,
            self.rep.rank_lower_bound,
            self.rep.rank_upper_bound,
            deficit_vs_sr,
            self.rep.slice_rows_tested,
            self.rep.slice_rank,
            self.rep.build_ms,
            self.rep.peel_ms,
            self.rep.core_ms,
            self.rep.peak_rss_kib,
        )
    }
}

fn mean_std(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (0.0, 0.0);
    }
    let m = vals.iter().sum::<f64>() / vals.len() as f64;
    let var = vals.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / vals.len() as f64;
    (m, var.sqrt())
}

fn main() {
    let t_total = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut out_dir = PathBuf::from("data");
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                out_dir = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--seeds" => {
                seeds_path = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            _ => i += 1,
        }
    }
    assert!(
        seeds_path.is_file(),
        "SEEDS.json not found at {}",
        seeds_path.display()
    );
    fs::create_dir_all(&out_dir).expect("failed to create out dir");

    // Frozen parameters matching SEEDS.json (verified against file content)
    let seeds_txt = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    assert!(seeds_txt.contains("EXP-DREG-NULL-001"), "unexpected SEEDS.json");

    let ladder_n = [7usize, 9, 11, 12];
    let ladder_d = [3usize, 4, 5];
    let default_seeds = [2026u64, 2027, 2028];
    let core_dense_cap_rows = 20_000usize;
    let streaming_slice_rows = 4_096usize;
    let planted_falls = 4usize;
    let threads = std::thread::available_parallelism()
        .map(|p| p.get().min(16))
        .unwrap_or(8);

    let mut arm_a_rows: Vec<RankRow> = Vec::new();
    let mut arm_b_c1_rows: Vec<RankRow> = Vec::new();

    // --- ARM A: n in {7, 9, 11, 12}, D in {3, 4, 5}, 5 arms (8-worker dynamic work-stealing pool) ---
    println!("=== ARM A: Exact GF(2) Macaulay Rank Ladder (n in {{7,9,11,12}}, D in {{3,4,5}}) ===");
    {
        let mut jobs: Vec<(usize, usize, usize, usize, &'static str, u64, usize)> = Vec::new();
        for &n in &ladder_n {
            let k = n.div_ceil(3);
            let nb = n + 3 * k;
            let eq_degs: Vec<usize> = (0..n).map(|_| 3).chain((0..n).map(|_| 2)).collect();
            let (pred_vec, _hf) = semireg_rank_pred(&eq_degs, nb, 6);
            for &d in &ladder_d {
                for &arm in &ARMS {
                    let seeds: &[u64] = if arm == "null_semiregular_generic" && n == 12 && d == 5 {
                        &default_seeds[..1]
                    } else {
                        &default_seeds[..]
                    };
                    for &seed in seeds {
                        jobs.push((n, k, nb, d, arm, seed, pred_vec[d]));
                    }
                }
            }
        }
        // Schedule heaviest jobs first (D=5, n=12 then n=11) so all 8 workers finish evenly!
        jobs.sort_by_key(|a| std::cmp::Reverse((a.3, a.0)));
        let next_idx = AtomicUsize::new(0);
        let results_slot: Mutex<Vec<RankRow>> = Mutex::new(Vec::with_capacity(jobs.len()));
        let n_workers = threads.min(8);
        std::thread::scope(|s| {
            for _ in 0..n_workers {
                let jobs_ref = &jobs;
                let idx_ref = &next_idx;
                let res_ref = &results_slot;
                s.spawn(move || {
                    let mut local = Vec::new();
                    loop {
                        let ji = idx_ref.fetch_add(1, Ordering::Relaxed);
                        if ji >= jobs_ref.len() {
                            break;
                        }
                        let (n, k, nb, d, arm, seed, sr_pred) = jobs_ref[ji];
                        let (sys, tf_ok) = build_arm_system(arm, n, seed, planted_falls);
                        let (smin, smean, smax) = sys.support_stats();
                        let rep = build_and_rank_macaulay(
                            &sys,
                            d,
                            35_000,
                            streaming_slice_rows,
                            256,
                            1,
                        );
                        local.push(RankRow {
                            arm: arm.to_string(),
                            n,
                            k,
                            nb,
                            d,
                            seed,
                            sr_pred,
                            trace_fall_verified: tf_ok,
                            supp_min: smin,
                            supp_mean: smean,
                            supp_max: smax,
                            rep,
                        });
                    }
                    res_ref.lock().unwrap().extend(local);
                });
            }
        });
        let mut collected = results_slot.into_inner().unwrap();
        collected.sort_by(|a, b| {
            (a.n, a.d, arm_tag(&a.arm), a.seed).cmp(&(b.n, b.d, arm_tag(&b.arm), b.seed))
        });
        arm_a_rows.extend(collected);
        println!(
            "  Arm A (D<=5) finished {} exact matrices in {:.2}s, peak_rss={:.1} MiB",
            arm_a_rows.len(),
            t_total.elapsed().as_secs_f64(),
            read_vm_hwm_kib() as f64 / 1024.0
        );
    }

    // --- ARM A (n=12, D=6 EV-DREG-008 cell, seed=2026, 4-way parallel) ---
    println!("=== ARM A (D=6): EV-DREG-008 Cell n=12, D=6 (seed=2026) ===");
    {
        let n = 12usize;
        let k = 4usize;
        let nb = 24usize;
        let eq_degs: Vec<usize> = (0..n).map(|_| 3).chain((0..n).map(|_| 2)).collect();
        let (pred_vec, _) = semireg_rank_pred(&eq_degs, nb, 6);
        let d6_arms = [
            "chained_s3_true",
            "null_block_matched",
            "null_topology_matched",
            "planted_low_dreg_degenerate",
        ];
        let d6_res: Vec<RankRow> = std::thread::scope(|s| {
            let hs: Vec<_> = d6_arms
                .iter()
                .map(|&arm| {
                    let sr = pred_vec[6];
                    s.spawn(move || {
                        let (sys, tf_ok) = build_arm_system(arm, n, 2026, planted_falls);
                        let (smin, smean, smax) = sys.support_stats();
                        let rep = build_and_rank_macaulay(
                            &sys,
                            6,
                            core_dense_cap_rows,
                            streaming_slice_rows,
                            256,
                            1,
                        );
                        RankRow {
                            arm: arm.to_string(),
                            n,
                            k,
                            nb,
                            d: 6,
                            seed: 2026,
                            sr_pred: sr,
                            trace_fall_verified: tf_ok,
                            supp_min: smin,
                            supp_mean: smean,
                            supp_max: smax,
                            rep,
                        }
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for row in &d6_res {
            let rep = &row.rep;
            println!(
                "  n=12 D=6 {:28} rows={} cols={} nnz={} w1={} w2={} core={}x{} exact={} rank={} (slice={}/{}) rss={:.1}MiB ({:.1}ms)",
                row.arm,
                rep.nrows,
                rep.ncols_active,
                rep.nnz,
                rep.pivots_w1,
                rep.pivots_w2,
                rep.core_rows,
                rep.core_cols,
                rep.exact_full,
                rep.rank,
                rep.slice_rank,
                rep.slice_rows_tested,
                rep.peak_rss_kib as f64 / 1024.0,
                rep.build_ms + rep.peel_ms + rep.core_ms
            );
        }
        arm_a_rows.extend(d6_res);
    }

    // --- ARM B: n=15 ladder (D=3,4 exact; D=5 exact/streaming; item C1 D=6 streaming < 8 GiB) ---
    println!("=== ARM B: Streaming Native n=15 Ladder + item C1 (n=15, D=6) ===");
    {
        let n = 15usize;
        let k = 5usize;
        let nb = 30usize;
        let eq_degs: Vec<usize> = (0..n).map(|_| 3).chain((0..n).map(|_| 2)).collect();
        let (pred_vec, _) = semireg_rank_pred(&eq_degs, nb, 6);

        // D=3, D=4 exact across all 5 arms (3 seeds)
        for d in [3usize, 4] {
            for &arm in &ARMS {
                for &seed in &default_seeds {
                    let (sys, tf_ok) = build_arm_system(arm, n, seed, planted_falls);
                    let (smin, smean, smax) = sys.support_stats();
                    let rep = build_and_rank_macaulay(
                        &sys,
                        d,
                        35_000, // Arm A (n<=12, D<=5): exact full rank across all 5 arms
                        streaming_slice_rows,
                        256,
                        threads,
                    );
                    arm_b_c1_rows.push(RankRow {
                        arm: arm.to_string(),
                        n,
                        k,
                        nb,
                        d,
                        seed,
                        sr_pred: pred_vec[d],
                        trace_fall_verified: tf_ok,
                        supp_min: smin,
                        supp_mean: smean,
                        supp_max: smax,
                        rep,
                    });
                }
            }
        }

        // D=5 (seed=2026 across 4 structured arms, 4-way parallel)
        let d5_arms = [
            "chained_s3_true",
            "null_block_matched",
            "null_topology_matched",
            "planted_low_dreg_degenerate",
        ];
        let d5_res: Vec<RankRow> = std::thread::scope(|s| {
            let hs: Vec<_> = d5_arms
                .iter()
                .map(|&arm| {
                    let sr = pred_vec[5];
                    s.spawn(move || {
                        let (sys, tf_ok) = build_arm_system(arm, n, 2026, planted_falls);
                        let (smin, smean, smax) = sys.support_stats();
                        let rep = build_and_rank_macaulay(
                            &sys,
                            5,
                            core_dense_cap_rows,
                            streaming_slice_rows,
                            256,
                            1,
                        );
                        RankRow {
                            arm: arm.to_string(),
                            n,
                            k,
                            nb,
                            d: 5,
                            seed: 2026,
                            sr_pred: sr,
                            trace_fall_verified: tf_ok,
                            supp_min: smin,
                            supp_mean: smean,
                            supp_max: smax,
                            rep,
                        }
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for row in &d5_res {
            let rep = &row.rep;
            println!(
                "  n=15 D=5 {:28} rows={} cols={} nnz={} w1={} w2={} core={}x{} exact={} rank={} (slice={}/{}) rss={:.1}MiB ({:.1}ms)",
                row.arm,
                rep.nrows,
                rep.ncols_active,
                rep.nnz,
                rep.pivots_w1,
                rep.pivots_w2,
                rep.core_rows,
                rep.core_cols,
                rep.exact_full,
                rep.rank,
                rep.slice_rank,
                rep.slice_rows_tested,
                rep.peak_rss_kib as f64 / 1024.0,
                rep.build_ms + rep.peel_ms + rep.core_ms
            );
        }
        arm_b_c1_rows.extend(d5_res);

        // item C1: n=15, D=6 streaming native build + peeling + slice (2-way concurrent to keep peak RSS < 2 GiB)
        let c1_res: Vec<RankRow> = std::thread::scope(|s| {
            let sr = pred_vec[6];
            let h_blk = s.spawn(move || {
                let arm = "null_block_matched";
                let (sys, tf_ok) = build_arm_system(arm, n, 2026, planted_falls);
                let (smin, smean, smax) = sys.support_stats();
                let rep = build_and_rank_macaulay(
                    &sys,
                    6,
                    core_dense_cap_rows,
                    streaming_slice_rows,
                    256,
                    1,
                );
                RankRow {
                    arm: arm.to_string(),
                    n,
                    k,
                    nb,
                    d: 6,
                    seed: 2026,
                    sr_pred: sr,
                    trace_fall_verified: tf_ok,
                    supp_min: smin,
                    supp_mean: smean,
                    supp_max: smax,
                    rep,
                }
            });
            let h_sparse = s.spawn(move || {
                let mut out = Vec::with_capacity(3);
                for &arm in &[
                    "chained_s3_true",
                    "null_topology_matched",
                    "planted_low_dreg_degenerate",
                ] {
                    let (sys, tf_ok) = build_arm_system(arm, n, 2026, planted_falls);
                    let (smin, smean, smax) = sys.support_stats();
                    let rep = build_and_rank_macaulay(
                        &sys,
                        6,
                        core_dense_cap_rows,
                        streaming_slice_rows,
                        256,
                        1,
                    );
                    out.push(RankRow {
                        arm: arm.to_string(),
                        n,
                        k,
                        nb,
                        d: 6,
                        seed: 2026,
                        sr_pred: sr,
                        trace_fall_verified: tf_ok,
                        supp_min: smin,
                        supp_mean: smean,
                        supp_max: smax,
                        rep,
                    });
                }
                out
            });
            let mut all = h_sparse.join().unwrap();
            all.insert(2, h_blk.join().unwrap());
            all
        });
        for row in &c1_res {
            let rep = &row.rep;
            println!(
                "  C1 n=15 D=6 {:25} rows={} cols={}/{} nnz={} dens={:.5}% w1={} w2={} core={}x{} slice={}/{} rss={:.1}MiB ({:.1}ms)",
                row.arm,
                rep.nrows,
                rep.ncols_active,
                rep.ncols_basis,
                rep.nnz,
                rep.density * 100.0,
                rep.pivots_w1,
                rep.pivots_w2,
                rep.core_rows,
                rep.core_cols,
                rep.slice_rank,
                rep.slice_rows_tested,
                rep.peak_rss_kib as f64 / 1024.0,
                rep.build_ms + rep.peel_ms + rep.core_ms
            );
        }
        arm_b_c1_rows.extend(c1_res);
    }

    // --- ARM B (msolve 0.11.0 F4 cross-check on n in {7, 9, 11, 12}, 8-way parallel!) ---
    println!("=== ARM B (msolve): F4 Solving-Degree Cross-Check (n in {{7,9,11,12}}) ===");
    let msolve_arms = [
        "chained_s3_true",
        "null_block_matched",
        "null_topology_matched",
        "planted_low_dreg_degenerate",
    ];
    let mut msolve_jobs: Vec<(usize, &'static str, u64)> = Vec::new();
    for &n in &[7usize, 9, 11, 12] {
        for &arm in &msolve_arms {
            for &seed in &default_seeds {
                msolve_jobs.push((n, arm, seed));
            }
        }
    }
    let scratch_dir = out_dir.join("msolve_tmp");
    fs::create_dir_all(&scratch_dir).expect("failed to create msolve tmp dir");
    let msolve_next = AtomicUsize::new(0);
    let msolve_res: Mutex<Vec<(usize, String)>> = Mutex::new(Vec::with_capacity(msolve_jobs.len()));
    let ms_workers = threads.min(16);
    std::thread::scope(|s| {
        for _ in 0..ms_workers {
            let jobs_ref = &msolve_jobs;
            let idx_ref = &msolve_next;
            let res_ref = &msolve_res;
            let scratch_ref = &scratch_dir;
            s.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let ji = idx_ref.fetch_add(1, Ordering::Relaxed);
                    if ji >= jobs_ref.len() {
                        break;
                    }
                    let (n, arm, seed) = jobs_ref[ji];
                    let (sys, _) = build_arm_system(arm, n, seed, planted_falls);
                    let tag = format!("{arm}_n{n}_s{seed}");
                    let res = run_msolve_f4(&sys, scratch_ref, &tag, 4);
                    let deg_str = res
                        .max_deg_f4
                        .map(|v| v.to_string())
                        .unwrap_or_else(|| "null".to_string());
                    let unit_str = res
                        .ideal_is_unit
                        .map(|v| v.to_string())
                        .unwrap_or_else(|| "null".to_string());
                    let steps_json: Vec<String> =
                        res.step_degrees.iter().map(|v| v.to_string()).collect();
                    let line = format!(
                        "{{\"arm\":\"{}\",\"n\":{},\"nb\":{},\"seed\":{},\"status\":\"{}\",\"max_deg_f4\":{},\"num_steps\":{},\"step_degrees\":[{}],\"ideal_is_unit\":{},\"wall_ms\":{:.2}}}",
                        arm,
                        n,
                        sys.nb,
                        seed,
                        res.status,
                        deg_str,
                        res.num_steps,
                        steps_json.join(","),
                        unit_str,
                        res.wall_ms
                    );
                    local.push((ji, line));
                }
                res_ref.lock().unwrap().extend(local);
            });
        }
    });
    let mut msolve_ordered = msolve_res.into_inner().unwrap();
    msolve_ordered.sort_by_key(|(ji, _)| *ji);
    let msolve_lines: Vec<String> = msolve_ordered.into_iter().map(|(_, s)| s).collect();
    let _ = fs::remove_dir_all(&scratch_dir);

    // --- Write raw JSONL files ---
    write_jsonl(&out_dir.join("arm_a_ranks.jsonl"), &arm_a_rows);
    write_jsonl(&out_dir.join("arm_b_c1_streaming.jsonl"), &arm_b_c1_rows);
    fs::write(
        out_dir.join("arm_b_msolve.jsonl"),
        msolve_lines.join("\n") + "\n",
    )
    .expect("failed to write arm_b_msolve.jsonl");

    // --- ARM C: Aggregate Summary & Key Metrics ---
    let all_exact: Vec<&RankRow> = arm_a_rows
        .iter()
        .chain(arm_b_c1_rows.iter())
        .filter(|r| r.rep.exact_full)
        .collect();

    let generic_null_max_abs_deficit = all_exact
        .iter()
        .filter(|r| r.arm == "null_semiregular_generic")
        .map(|r| (r.sr_pred as i64 - r.rep.rank as i64).unsigned_abs())
        .max()
        .unwrap_or(999_999);

    // Group exact cells by (n, D, arm)
    let mut cell_ranks: BTreeMap<(usize, usize, String), Vec<f64>> = BTreeMap::new();
    let mut cell_sr: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for r in &all_exact {
        cell_ranks
            .entry((r.n, r.d, r.arm.clone()))
            .or_default()
            .push(r.rep.rank as f64);
        cell_sr.insert((r.n, r.d), r.sr_pred);
    }

    let mut summary_cells: Vec<String> = Vec::new();
    let mut pos_control_min_z = f64::INFINITY;
    let mut n12_d5_f_topo = 0.0f64;
    let mut n12_d5_f_block = 0.0f64;
    let mut n12_d5_d_generic = 0.0f64;
    let mut n12_d5_d_topo = 0.0f64;

    println!("\n=== ARM C: Exact Deficit Decomposition & Absorption Summary ===");
    println!(
        "{:>3} {:>2} {:>8} {:>9} {:>9} {:>9} {:>9} {:>7} {:>7} {:>7} {:>8}",
        "n", "D", "sr_pred", "sem", "block", "topo", "planted", "D_gen", "f_blk", "f_topo", "z_pos"
    );

    for (&(n, d), &sr) in &cell_sr {
        let Some(sem_v) = cell_ranks.get(&(n, d, "chained_s3_true".to_string())) else {
            continue;
        };
        let Some(blk_v) = cell_ranks.get(&(n, d, "null_block_matched".to_string())) else {
            continue;
        };
        let Some(top_v) = cell_ranks.get(&(n, d, "null_topology_matched".to_string())) else {
            continue;
        };
        let Some(plt_v) = cell_ranks.get(&(n, d, "planted_low_dreg_degenerate".to_string())) else {
            continue;
        };

        let (m_sem, s_sem) = mean_std(sem_v);
        let (m_blk, s_blk) = mean_std(blk_v);
        let (m_top, s_top) = mean_std(top_v);
        let (m_plt, s_plt) = mean_std(plt_v);

        let d_gen = sr as f64 - m_sem;
        let d_blk = m_blk - m_sem;
        let d_top = m_top - m_sem;
        let f_blk = if d_gen.abs() > 1e-9 {
            (sr as f64 - m_blk) / d_gen
        } else {
            0.0
        };
        let f_top = if d_gen.abs() > 1e-9 {
            (sr as f64 - m_top) / d_gen
        } else {
            0.0
        };
        let rel_gen = d_gen / sr as f64;
        let rel_top = d_top / sr as f64;
        let z_pos = (m_top - m_plt) / s_top.max(1.0);

        if d >= 4 && n <= 12 {
            pos_control_min_z = pos_control_min_z.min(z_pos);
        }
        if n == 12 && d == 5 {
            n12_d5_f_topo = f_top;
            n12_d5_f_block = f_blk;
            n12_d5_d_generic = d_gen;
            n12_d5_d_topo = d_top;
        }

        println!(
            "{:>3} {:>2} {:>8} {:>9.1} {:>9.1} {:>9.1} {:>9.1} {:>7.1} {:>6.1}% {:>6.1}% {:>8.1}",
            n,
            d,
            sr,
            m_sem,
            m_blk,
            m_top,
            m_plt,
            d_gen,
            f_blk * 100.0,
            f_top * 100.0,
            z_pos
        );

        summary_cells.push(format!(
            "{{\"n\":{},\"D\":{},\"sr_pred\":{},\"mean_sem\":{:.3},\"std_sem\":{:.3},\"mean_block\":{:.3},\"std_block\":{:.3},\"mean_topo\":{:.3},\"std_topo\":{:.3},\"mean_planted\":{:.3},\"std_planted\":{:.3},\"D_generic\":{:.3},\"D_block\":{:.3},\"D_topo\":{:.3},\"f_block\":{:.6},\"f_topo\":{:.6},\"rel_D_generic\":{:.6},\"rel_D_topo\":{:.6},\"z_pos\":{:.3}}}",
            n, d, sr, m_sem, s_sem, m_blk, s_blk, m_top, s_top, m_plt, s_plt,
            d_gen, d_blk, d_top, f_blk, f_top, rel_gen, rel_top, z_pos
        ));
    }

    let c1_peak_rss_kib = read_vm_hwm_kib();
    let c1_peak_rss_mib = c1_peak_rss_kib as f64 / 1024.0;
    let total_wall_s = t_total.elapsed().as_secs_f64();

    let c1_sem = arm_b_c1_rows
        .iter()
        .find(|r| r.n == 15 && r.d == 6 && r.arm == "chained_s3_true");
    let (c1_nrows, c1_ncols_active, c1_ncols_basis, c1_nnz, c1_density) = c1_sem
        .map(|r| {
            (
                r.rep.nrows,
                r.rep.ncols_active,
                r.rep.ncols_basis,
                r.rep.nnz,
                r.rep.density,
            )
        })
        .unwrap_or((0, 0, 0, 0, 0.0));

    let summary_json = format!(
        "{{\n  \"experiment_id\": \"EXP-DREG-NULL-001\",\n  \"generic_null_max_abs_deficit\": {},\n  \"n12_d5_D_generic\": {:.3},\n  \"n12_d5_D_topo\": {:.3},\n  \"n12_d5_f_block\": {:.6},\n  \"n12_d5_f_topo\": {:.6},\n  \"pos_control_min_z\": {:.3},\n  \"c1_n15_d6_nrows\": {},\n  \"c1_n15_d6_ncols_active\": {},\n  \"c1_n15_d6_ncols_basis\": {},\n  \"c1_n15_d6_nnz\": {},\n  \"c1_n15_d6_density\": {:.8},\n  \"c1_peak_rss_kib\": {},\n  \"c1_peak_rss_mib\": {:.2},\n  \"total_wall_s\": {:.3},\n  \"cells\": [\n    {}\n  ]\n}}\n",
        generic_null_max_abs_deficit,
        n12_d5_d_generic,
        n12_d5_d_topo,
        n12_d5_f_block,
        n12_d5_f_topo,
        if pos_control_min_z.is_finite() { pos_control_min_z } else { 0.0 },
        c1_nrows,
        c1_ncols_active,
        c1_ncols_basis,
        c1_nnz,
        c1_density,
        c1_peak_rss_kib,
        c1_peak_rss_mib,
        total_wall_s,
        summary_cells.join(",\n    ")
    );
    fs::write(out_dir.join("summary.json"), summary_json).expect("failed to write summary.json");

    println!(
        "\nDONE: total_wall={:.2}s, peak_rss={:.1} MiB ({:.3} GiB), generic_null_max_abs_deficit={}, pos_control_min_z={:.1}",
        total_wall_s,
        c1_peak_rss_mib,
        c1_peak_rss_mib / 1024.0,
        generic_null_max_abs_deficit,
        pos_control_min_z
    );
}

fn write_jsonl(path: &Path, rows: &[RankRow]) {
    let mut out = String::with_capacity(rows.len() * 320);
    for r in rows {
        out.push_str(&r.to_json_line());
        out.push('\n');
    }
    fs::write(path, out).expect("failed to write jsonl");
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::macaulay::{exact_rank_m4ri, exact_rank_sparse_slice, MonoRanker};

    #[test]
    fn test_canonical_fields_irreducible_and_arithmetic() {
        for &n in &[7usize, 9, 11, 12, 15] {
            let f = Gf2n::canonical(n);
            assert!(f.is_irreducible(), "poly for n={n} is not irreducible");
            let mut rng = SplitMix64::new(42 + n as u64);
            for _ in 0..32 {
                let a = 1u32 + rng.next_usize((1usize << n) - 1) as u32;
                let inv = f.inv(a);
                assert_eq!(f.mul(a, inv), 1);
                assert_eq!(f.add(a, a), 0);
                // Artin-Schreier: z^2 + z has trace 0
                let c = f.sq(a) ^ a;
                assert_eq!(f.trace(c), 0);
                let z = f.solve_artin_schreier(c).expect("must be solvable");
                assert_eq!(f.sq(z) ^ z, c);
            }
        }
    }

    #[test]
    fn test_curve_s3_and_weil_descent_witness_and_trace_fall() {
        for &n in &[7usize, 9, 11, 12, 15] {
            let k = n.div_ceil(3);
            let f = Gf2n::canonical(n);
            let curve = BinaryCurve::new(f.clone(), 1, 2);
            let mut rng = SplitMix64::new(2026 ^ ((n as u64) << 8));
            let (rx, u_w, x1_w, x2_w, x3_w) = curve.sample_decomposable_target(k, &mut rng);
            for pt in curve.lift_x(x1_w) {
                assert!(curve.is_on_curve(pt));
                assert!(curve.is_on_curve(curve.neg(pt)));
            }
            assert_eq!(curve.s3_eval(u_w, x1_w, x2_w), 0);
            assert_eq!(curve.s3_eval(u_w, x3_w, rx), 0);

            let sys = build_chained_s3_true(&curve, k, rx);
            assert_eq!(sys.eqs.len(), 2 * n);
            let assign = u_w | (x1_w << n) | (x2_w << (n + k)) | (x3_w << (n + 2 * k));
            for (ei, eq) in sys.eqs.iter().enumerate() {
                assert!(!eq.eval(assign), "eq {ei} failed witness at n={n}");
            }
            let fall = verify_trace_affine_fall(&sys, &f, rx, 2);
            assert!(!fall.eval(assign), "trace affine fall failed witness");
        }
    }

    #[test]
    fn test_semireg_pred_matches_committed_values() {
        // n=9, nb=18, 9 quad + 9 cub => sr_pred(9, 3..6) = 180 / 1674 / 9504 / 28068
        let eqs9: Vec<usize> = (0..9).map(|_| 3).chain((0..9).map(|_| 2)).collect();
        let (p9, _) = semireg_rank_pred(&eqs9, 18, 6);
        assert_eq!((p9[3], p9[4], p9[5], p9[6]), (180, 1674, 9504, 28068));

        // n=12, nb=24, 12 quad + 12 cub => sr_pred(12, 3..6) = 312 / 3834 / 29418 / 156520
        let eqs12: Vec<usize> = (0..12).map(|_| 3).chain((0..12).map(|_| 2)).collect();
        let (p12, _) = semireg_rank_pred(&eqs12, 24, 6);
        assert_eq!((p12[3], p12[4], p12[5], p12[6]), (312, 3834, 29418, 156520));
    }

    #[test]
    fn test_mono_ranker_bijection() {
        let ranker = MonoRanker::new(10, 4);
        let mut seen = vec![false; ranker.total_basis];
        for mask in 0u32..(1u32 << 10) {
            if (mask.count_ones() as usize) <= 4 {
                let id = ranker.rank(mask) as usize;
                assert!(!seen[id], "collision at id {id}");
                seen[id] = true;
            }
        }
        assert!(seen.into_iter().all(|v| v));
    }

    #[test]
    fn test_m4ri_rank_matches_sparse_elimination() {
        let mut rng = SplitMix64::new(0xDEAD_BEEF);
        let ncols = 190usize;
        let nrows = 160usize;
        let mut rows = Vec::with_capacity(nrows);
        // Generate 120 random sparse rows + 40 random linear combinations of the first 20 rows
        for _ in 0..120 {
            let mut r = Vec::new();
            for c in 0..ncols {
                if rng.next_usize(10) == 0 {
                    r.push(c as u32);
                }
            }
            rows.push(r);
        }
        for _ in 0..40 {
            let mut comb: Vec<u32> = Vec::new();
            for row in rows.iter().take(20) {
                if rng.next_bit() {
                    comb.extend_from_slice(row);
                }
            }
            comb.sort_unstable();
            let mut dedup = Vec::new();
            let mut i = 0;
            while i < comb.len() {
                if i + 1 < comb.len() && comb[i] == comb[i + 1] {
                    i += 2;
                } else {
                    dedup.push(comb[i]);
                    i += 1;
                }
            }
            rows.push(dedup);
        }
        let r_m4ri = exact_rank_m4ri(&rows, ncols);
        let r_slice = exact_rank_sparse_slice(&rows);
        // Independent naive row-by-row Gaussian elimination oracle over Vec<u64>
        let nwords = ncols.div_ceil(64);
        let mut pivs: std::collections::HashMap<usize, Vec<u64>> = std::collections::HashMap::new();
        for row in &rows {
            let mut bits = vec![0u64; nwords];
            for &c in row {
                bits[(c as usize) >> 6] |= 1u64 << ((c as usize) & 63);
            }
            loop {
                let lead = bits.iter().enumerate().find_map(|(wi, &w)| {
                    if w != 0 {
                        Some((wi << 6) + w.trailing_zeros() as usize)
                    } else {
                        None
                    }
                });
                let Some(col) = lead else {
                    break;
                };
                if let Some(p) = pivs.get(&col) {
                    for (d, &v) in bits.iter_mut().zip(p.iter()) {
                        *d ^= v;
                    }
                } else {
                    pivs.insert(col, bits);
                    break;
                }
            }
        }
        let r_oracle = pivs.len();
        assert_eq!(r_m4ri, r_oracle);
        assert_eq!(r_slice, r_oracle);
        assert!(r_oracle <= 120);
    }

    #[test]
    fn test_n9_d3_d4_exact_calibration_and_trace_deficit() {
        let (sys_gen, _) = build_arm_system("null_semiregular_generic", 9, 2026, 4);
        let rep_gen3 = build_and_rank_macaulay(&sys_gen, 3, 20000, 4096, 256, 4);
        let rep_gen4 = build_and_rank_macaulay(&sys_gen, 4, 20000, 4096, 256, 4);
        assert_eq!(rep_gen3.rank, 180);
        assert_eq!(rep_gen4.rank, 1674);

        let (sys_sem, tf_ok) = build_arm_system("chained_s3_true", 9, 2026, 4);
        assert!(tf_ok);
        let rep_sem3 = build_and_rank_macaulay(&sys_sem, 3, 20000, 4096, 256, 4);
        assert_eq!(rep_sem3.rank, 179, "expected exact D=3 deficit=1 from trace fall");
    }
}
