#![forbid(unsafe_code)]

use prime_medium_rho_cal::{
    bsgs_negation_solve, fit_finite_size_fixed_one, fit_finite_size_free_asymptote, fit_ols, mix64,
    rho_solve, run_panel2_curve, summarize_with_bootstrap, BsgsRunResult, Curve, CurveSpec,
    FiniteSizeFit, OlsFit, RhoRunResult, SpectralCellResult, SplitMix64, SummaryStats,
};
use std::collections::BTreeMap;
use std::env;
use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use std::sync::Arc;
use std::thread;
use std::time::Instant;

// ============================================================================
// Minimal Zero-Dependency JSON Parser for SEEDS.json
// ============================================================================

struct SeedsConfig {
    master_seed: u64,
    walks_w: usize,
    r_steps: usize,
    runs_per_curve_20_36: usize,
    runs_per_curve_40: usize,
    runs_per_curve_44: usize,
    aa_control_runs_per_curve: usize,
    bootstrap_resamples: usize,
    bootstrap_seed: u64,
    panel2_r_values: Vec<usize>,
    panel2_empirical_runs: usize,
    panel2_mixing_max_steps: usize,
    panel1_curves: Vec<CurveSpec>,
    panel2_curves: Vec<CurveSpec>,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\":");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"))
        + pat.len();
    let rest = text[pos..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("bad u64 for {key}: {e}"))
}

fn extract_u64_array(text: &str, key: &str) -> Vec<usize> {
    let pat = format!("\"{key}\":");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array {key}"))
        + pat.len();
    let rest = &text[pos..];
    let lb = rest.find('[').expect("missing [") + 1;
    let rb = rest[lb..].find(']').expect("missing ]") + lb;
    rest[lb..rb]
        .split(',')
        .map(|s| s.trim().parse::<usize>().expect("bad array int"))
        .collect()
}

fn extract_curves(text: &str, key: &str) -> Vec<CurveSpec> {
    let pat = format!("\"{key}\":");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing curve array {key}"))
        + pat.len();
    let rest = &text[pos..];
    let lb = rest.find('[').expect("missing [") + 1;
    let rb = rest[lb..].find(']').expect("missing ]") + lb;
    let slice = &rest[lb..rb];
    let mut curves = Vec::new();
    let mut cursor = 0usize;
    while let Some(ob) = slice[cursor..].find('{') {
        let start = cursor + ob;
        let cb = slice[start..].find('}').expect("unclosed curve object") + start;
        let obj = &slice[start..=cb];
        curves.push(CurveSpec {
            bits: extract_u64(obj, "bits") as u32,
            curve_idx: extract_u64(obj, "curve_idx") as usize,
            p: extract_u64(obj, "p"),
            a: extract_u64(obj, "a"),
            b: extract_u64(obj, "b"),
            order_n: extract_u64(obj, "order_n"),
            gx: extract_u64(obj, "gx"),
            gy: extract_u64(obj, "gy"),
            j_inv: extract_u64(obj, "j_inv"),
        });
        cursor = cb + 1;
    }
    curves
}

fn load_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("failed reading {path}: {e}"));
    SeedsConfig {
        master_seed: extract_u64(&text, "master_seed"),
        walks_w: extract_u64(&text, "walks_w") as usize,
        r_steps: extract_u64(&text, "r_steps") as usize,
        runs_per_curve_20_36: extract_u64(&text, "runs_per_curve_20_36") as usize,
        runs_per_curve_40: extract_u64(&text, "runs_per_curve_40") as usize,
        runs_per_curve_44: extract_u64(&text, "runs_per_curve_44") as usize,
        aa_control_runs_per_curve: extract_u64(&text, "aa_control_runs_per_curve") as usize,
        bootstrap_resamples: extract_u64(&text, "bootstrap_resamples") as usize,
        bootstrap_seed: extract_u64(&text, "bootstrap_seed"),
        panel2_r_values: extract_u64_array(&text, "r_values"),
        panel2_empirical_runs: extract_u64(&text, "empirical_runs_per_cell") as usize,
        panel2_mixing_max_steps: extract_u64(&text, "mixing_max_steps") as usize,
        panel1_curves: extract_curves(&text, "panel1_curves"),
        panel2_curves: extract_curves(&text, "panel2_curves"),
    }
}

// ============================================================================
// Task Execution & Parallel Work Pool (Zero External Dependencies)
// ============================================================================

#[derive(Clone)]
struct Panel1Task {
    task_id: usize,
    curve_slot: usize,
    bits: u32,
    order_n: u64,
    run_idx: usize,
    target_k: u64,
    seed_plain: u64,
    seed_neg: u64,
}

#[derive(Clone)]
struct Panel1Outcome {
    task: Panel1Task,
    plain: RhoRunResult,
    neg: RhoRunResult,
    bsgs: BsgsRunResult,
}

fn run_tasks_parallel<T, R, F>(tasks: Vec<T>, max_threads: usize, worker: F) -> Vec<R>
where
    T: Send + 'static,
    R: Send + 'static,
    F: Fn(T) -> R + Send + Sync + 'static,
{
    let n = tasks.len();
    if n == 0 {
        return Vec::new();
    }
    let threads = max_threads.min(n).max(1);
    let mut buckets: Vec<Vec<(usize, T)>> = (0..threads).map(|_| Vec::new()).collect();
    for (idx, task) in tasks.into_iter().enumerate() {
        buckets[idx % threads].push((idx, task));
    }
    let worker = Arc::new(worker);
    let mut handles = Vec::with_capacity(threads);
    for bucket in buckets {
        let w = Arc::clone(&worker);
        handles.push(thread::spawn(move || {
            let mut out = Vec::with_capacity(bucket.len());
            for (idx, t) in bucket {
                out.push((idx, w(t)));
            }
            out
        }));
    }
    let mut collected: Vec<Option<R>> = (0..n).map(|_| None).collect();
    for h in handles {
        for (idx, res) in h.join().expect("worker thread panicked") {
            collected[idx] = Some(res);
        }
    }
    collected.into_iter().map(|x| x.unwrap()).collect()
}

// ============================================================================
// JSON Formatting Helpers
// ============================================================================

fn fmt_stats(s: &SummaryStats) -> String {
    format!(
        "{{\"n\": {}, \"mean\": {:.6}, \"median\": {:.6}, \"std\": {:.6}, \"cv\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}}}",
        s.n, s.mean, s.median, s.std, s.cv, s.ci_low, s.ci_high
    )
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"se_slope\": {:.6}, \"r2\": {:.6}}}",
        o.slope, o.intercept, o.se_slope, o.r2
    )
}

fn fmt_fs(f: &FiniteSizeFit) -> String {
    format!(
        "{{\"r_inf\": {:.6}, \"c\": {:.6}, \"beta\": {:.6}, \"rmse\": {:.6}, \"r2\": {:.6}}}",
        f.r_inf, f.c, f.beta, f.rmse, f.r2
    )
}

fn main() {
    let t_start = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds PATH --out PATH");

    let cfg = load_seeds(&seeds_path);
    let avail_cpus = thread::available_parallelism().map(|p| p.get()).unwrap_or(4);
    let rho_threads = avail_cpus.clamp(1, 24);

    // Verify all curves on startup
    let p1_curves: Arc<Vec<Curve>> = Arc::new(
        cfg.panel1_curves
            .iter()
            .map(|s| Curve::new(s.clone()).expect("Panel 1 curve verification failed"))
            .collect(),
    );
    let p2_curves: Arc<Vec<Curve>> = Arc::new(
        cfg.panel2_curves
            .iter()
            .map(|s| Curve::new(s.clone()).expect("Panel 2 curve verification failed"))
            .collect(),
    );

    // Build deterministic Panel 1 tasks
    let mut tasks_20_40 = Vec::new();
    let mut tasks_44 = Vec::new();
    let mut task_id = 0usize;
    for (slot, c) in p1_curves.iter().enumerate() {
        let runs = match c.spec.bits {
            20..=36 => cfg.runs_per_curve_20_36,
            40 => cfg.runs_per_curve_40,
            44 => cfg.runs_per_curve_44,
            b => panic!("unexpected bits {b}"),
        };
        for run_idx in 0..runs {
            let base_seed = mix64(
                cfg.master_seed
                    ^ ((c.spec.bits as u64) << 40)
                    ^ ((c.spec.curve_idx as u64) << 24)
                    ^ ((run_idx as u64) << 8),
            );
            let mut trng = SplitMix64::new(base_seed);
            let target_k = trng.nonzero_below(c.spec.order_n);
            let t = Panel1Task {
                task_id,
                curve_slot: slot,
                bits: c.spec.bits,
                order_n: c.spec.order_n,
                run_idx,
                target_k,
                seed_plain: trng.next_u64(),
                seed_neg: trng.next_u64(),
            };
            task_id += 1;
            if c.spec.bits == 44 {
                tasks_44.push(t);
            } else {
                tasks_20_40.push(t);
            }
        }
    }

    let walks_w = cfg.walks_w;
    let r_steps = cfg.r_steps;

    // Run 20..40b tasks with full rho_threads
    let c_arc = Arc::clone(&p1_curves);
    let mut outcomes = run_tasks_parallel(tasks_20_40, rho_threads, move |task| {
        let curve = &c_arc[task.curve_slot];
        let q_pt = curve.scalar_mul(curve.g, task.target_k);
        let plain = rho_solve(curve, q_pt, task.seed_plain, false, walks_w, r_steps);
        let neg = rho_solve(curve, q_pt, task.seed_neg, true, walks_w, r_steps);
        let bsgs = bsgs_negation_solve(curve, q_pt, walks_w);
        Panel1Outcome {
            task,
            plain,
            neg,
            bsgs,
        }
    });

    // Run 44b rho tasks across rho_threads, and 44b bsgs with <= 6 threads to keep peak RAM < 600 MiB
    let c_arc2 = Arc::clone(&p1_curves);
    let tasks_44_clone = tasks_44.clone();
    let rho44: Vec<(RhoRunResult, RhoRunResult)> =
        run_tasks_parallel(tasks_44_clone, rho_threads, move |task| {
            let curve = &c_arc2[task.curve_slot];
            let q_pt = curve.scalar_mul(curve.g, task.target_k);
            let plain = rho_solve(curve, q_pt, task.seed_plain, false, walks_w, r_steps);
            let neg = rho_solve(curve, q_pt, task.seed_neg, true, walks_w, r_steps);
            (plain, neg)
        });
    let c_arc3 = Arc::clone(&p1_curves);
    let bsgs_threads = rho_threads.clamp(1, 6);
    let bsgs44: Vec<BsgsRunResult> =
        run_tasks_parallel(tasks_44.clone(), bsgs_threads, move |task| {
            let curve = &c_arc3[task.curve_slot];
            let q_pt = curve.scalar_mul(curve.g, task.target_k);
            bsgs_negation_solve(curve, q_pt, walks_w)
        });
    for ((task, (plain, neg)), bsgs) in tasks_44.into_iter().zip(rho44).zip(bsgs44) {
        outcomes.push(Panel1Outcome {
            task,
            plain,
            neg,
            bsgs,
        });
    }
    outcomes.sort_by_key(|o| o.task.task_id);

    // A/A control on rho.negation (32b & 36b, aa_control_runs_per_curve per curve = 48 runs)
    let aa_tasks: Vec<(Panel1Task, u64, u64, u64)> = outcomes
        .iter()
        .filter(|o| {
            (o.task.bits == 32 || o.task.bits == 36)
                && o.task.run_idx < cfg.aa_control_runs_per_curve
        })
        .map(|o| (o.task.clone(), o.neg.total_ops, o.neg.walk_ops, o.neg.recovered_k))
        .collect();
    let c_arc_aa = Arc::clone(&p1_curves);
    let aa_results: Vec<(bool, f64)> =
        run_tasks_parallel(aa_tasks, rho_threads, move |(task, exp_tot, exp_walk, exp_k)| {
            let curve = &c_arc_aa[task.curve_slot];
            let q_pt = curve.scalar_mul(curve.g, task.target_k);
            let rep = rho_solve(curve, q_pt, task.seed_neg, true, walks_w, r_steps);
            let exact = rep.solved
                && rep.verified
                && rep.replay_verified
                && rep.total_ops == exp_tot
                && rep.walk_ops == exp_walk
                && rep.recovered_k == exp_k;
            let ratio = (rep.total_ops as f64) / (exp_tot as f64);
            (exact, ratio)
        });
    let aa_total = aa_results.len();
    let aa_exact = aa_results.iter().filter(|x| x.0).count();
    let aa_mean_ratio = aa_results.iter().map(|x| x.1).sum::<f64>() / (aa_total as f64);

    // Run Panel 2 across curves in parallel
    let r_vals_arc = Arc::new(cfg.panel2_r_values.clone());
    let p2_emp = cfg.panel2_empirical_runs;
    let p2_mix = cfg.panel2_mixing_max_steps;
    let p2_seed = cfg.master_seed ^ 0x55C0_2222;
    let p2_indices: Vec<usize> = (0..p2_curves.len()).collect();
    let p2_arc = Arc::clone(&p2_curves);
    let p2_nested: Vec<Vec<SpectralCellResult>> =
        run_tasks_parallel(p2_indices, rho_threads.min(p2_curves.len()), move |idx| {
            run_panel2_curve(&p2_arc[idx], &r_vals_arc, p2_emp, p2_mix, p2_seed)
        });
    let p2_cells: Vec<SpectralCellResult> = p2_nested.into_iter().flatten().collect();

    // ========================================================================
    // Aggregate Panel 1 Statistics
    // ========================================================================
    let mut by_bits: BTreeMap<u32, Vec<&Panel1Outcome>> = BTreeMap::new();
    for o in &outcomes {
        by_bits.entry(o.task.bits).or_default().push(o);
    }

    let total_solves_all = outcomes.len() * 3;
    let mut verified_all = 0usize;
    let mut rho_solves_all = 0usize;
    let mut rho_replay_verified_all = 0usize;
    for o in &outcomes {
        if o.plain.solved && o.plain.verified {
            verified_all += 1;
        }
        if o.neg.solved && o.neg.verified {
            verified_all += 1;
        }
        if o.bsgs.solved && o.bsgs.verified {
            verified_all += 1;
        }
        rho_solves_all += 2;
        if o.plain.replay_verified {
            rho_replay_verified_all += 1;
        }
        if o.neg.replay_verified {
            rho_replay_verified_all += 1;
        }
    }

    // Per-rung summary arrays for OLS and R(N) fits
    let mut rung_json_entries = Vec::new();
    let mut ns_all = Vec::new();
    let mut log_n_all = Vec::new();
    let mut plain_tot_r_all = Vec::new();
    let mut plain_walk_r_all = Vec::new();
    let mut neg_tot_r_all = Vec::new();
    let mut neg_walk_r_all = Vec::new();
    let mut bsgs_r_all = Vec::new();
    let mut log_plain_tot = Vec::new();
    let mut log_neg_tot = Vec::new();
    let mut log_neg_walk = Vec::new();
    let mut log_bsgs_tot = Vec::new();

    let mut toy_neg_tot_r = Vec::new();
    let mut toy_neg_walk_r = Vec::new();
    let mut toy_plain_tot_r = Vec::new();
    let mut med_neg_tot_r = Vec::new();
    let mut med_neg_walk_r = Vec::new();
    let mut med_plain_tot_r = Vec::new();
    let mut med_plain_walk_r = Vec::new();
    let mut med_bsgs_s = Vec::new();

    let mut log_n_toy = Vec::new();
    let mut log_neg_tot_toy = Vec::new();
    let mut log_plain_tot_toy = Vec::new();
    let mut log_n_med = Vec::new();
    let mut log_neg_tot_med = Vec::new();
    let mut log_neg_walk_med = Vec::new();
    let mut log_plain_tot_med = Vec::new();
    let mut log_bsgs_tot_med = Vec::new();

    for (&bits, rows) in &by_bits {
        let mut p_tot_r = Vec::with_capacity(rows.len());
        let mut p_walk_r = Vec::with_capacity(rows.len());
        let mut n_tot_r = Vec::with_capacity(rows.len());
        let mut n_walk_r = Vec::with_capacity(rows.len());
        let mut b_s = Vec::with_capacity(rows.len());
        let mut b_r_exp = Vec::with_capacity(rows.len());

        let mut p_gae0 = Vec::with_capacity(rows.len());
        let mut p_gae01 = Vec::with_capacity(rows.len());
        let mut p_gae1 = Vec::with_capacity(rows.len());
        let mut n_gae0 = Vec::with_capacity(rows.len());
        let mut n_gae01 = Vec::with_capacity(rows.len());
        let mut n_gae1 = Vec::with_capacity(rows.len());
        let mut b_gae0 = Vec::with_capacity(rows.len());
        let mut b_gae01 = Vec::with_capacity(rows.len());
        let mut b_gae1 = Vec::with_capacity(rows.len());

        let mut mean_n = 0.0f64;
        let mut mean_p_tot = 0.0f64;
        let mut mean_n_tot = 0.0f64;
        let mut mean_n_walk = 0.0f64;
        let mut mean_b_tot = 0.0f64;
        let mut mean_setup = 0.0f64;
        let mut mean_escapes = 0.0f64;
        let mut mean_retries = 0.0f64;
        let mut mean_restarts_neg = 0.0f64;
        let mut dp_bits_rung = 0u32;

        for r in rows {
            let nf = r.task.order_n as f64;
            let sq = nf.sqrt();
            let fl_plain = (PI * nf / 2.0).sqrt();
            let fl_neg = (PI * nf / 4.0).sqrt();
            let fl_bsgs = 1.5 * (nf / 2.0).sqrt();
            dp_bits_rung = r.neg.dp_bits;

            let pr = (r.plain.total_ops as f64) / fl_plain;
            let pwr = (r.plain.walk_ops as f64) / fl_plain;
            let nr = (r.neg.total_ops as f64) / fl_neg;
            let nwr = (r.neg.walk_ops as f64) / fl_neg;
            let bs = (r.bsgs.total_ops as f64) / sq;
            let br = (r.bsgs.total_ops as f64) / fl_bsgs;

            p_tot_r.push(pr);
            p_walk_r.push(pwr);
            n_tot_r.push(nr);
            n_walk_r.push(nwr);
            b_s.push(bs);
            b_r_exp.push(br);

            p_gae0.push((r.plain.total_ops as f64) / sq);
            p_gae01.push((r.plain.total_ops as f64 + 0.1 * r.plain.aux_ops as f64) / sq);
            p_gae1.push((r.plain.total_ops as f64 + r.plain.aux_ops as f64) / sq);

            n_gae0.push((r.neg.total_ops as f64) / sq);
            n_gae01.push((r.neg.total_ops as f64 + 0.1 * r.neg.aux_ops as f64) / sq);
            n_gae1.push((r.neg.total_ops as f64 + r.neg.aux_ops as f64) / sq);

            b_gae0.push((r.bsgs.total_ops as f64) / sq);
            b_gae01.push((r.bsgs.total_ops as f64 + 0.1 * r.bsgs.aux_ops as f64) / sq);
            b_gae1.push((r.bsgs.total_ops as f64 + r.bsgs.aux_ops as f64) / sq);

            mean_n += nf;
            mean_p_tot += r.plain.total_ops as f64;
            mean_n_tot += r.neg.total_ops as f64;
            mean_n_walk += r.neg.walk_ops as f64;
            mean_b_tot += r.bsgs.total_ops as f64;
            mean_setup += r.neg.setup_ops as f64;
            mean_escapes += r.neg.escapes as f64;
            mean_retries += r.neg.lookahead_retries as f64;
            mean_restarts_neg += r.neg.restarts as f64;

            if bits <= 28 {
                toy_neg_tot_r.push(nr);
                toy_neg_walk_r.push(nwr);
                toy_plain_tot_r.push(pr);
            } else {
                med_neg_tot_r.push(nr);
                med_neg_walk_r.push(nwr);
                med_plain_tot_r.push(pr);
                med_plain_walk_r.push(pwr);
                med_bsgs_s.push(bs);
            }
        }
        let cnt = rows.len() as f64;
        mean_n /= cnt;
        mean_p_tot /= cnt;
        mean_n_tot /= cnt;
        mean_n_walk /= cnt;
        mean_b_tot /= cnt;
        mean_setup /= cnt;
        mean_escapes /= cnt;
        mean_retries /= cnt;
        mean_restarts_neg /= cnt;

        let bseed = mix64(cfg.bootstrap_seed ^ (bits as u64));
        let st_p_tot = summarize_with_bootstrap(&p_tot_r, cfg.bootstrap_resamples, bseed ^ 1);
        let st_p_walk = summarize_with_bootstrap(&p_walk_r, cfg.bootstrap_resamples, bseed ^ 2);
        let st_n_tot = summarize_with_bootstrap(&n_tot_r, cfg.bootstrap_resamples, bseed ^ 3);
        let st_n_walk = summarize_with_bootstrap(&n_walk_r, cfg.bootstrap_resamples, bseed ^ 4);
        let st_b_s = summarize_with_bootstrap(&b_s, cfg.bootstrap_resamples, bseed ^ 5);
        let st_b_r = summarize_with_bootstrap(&b_r_exp, cfg.bootstrap_resamples, bseed ^ 6);

        let mean_of = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);

        ns_all.push(mean_n);
        log_n_all.push(mean_n.ln());
        plain_tot_r_all.push(st_p_tot.mean);
        plain_walk_r_all.push(st_p_walk.mean);
        neg_tot_r_all.push(st_n_tot.mean);
        neg_walk_r_all.push(st_n_walk.mean);
        bsgs_r_all.push(st_b_r.mean);
        log_plain_tot.push(mean_p_tot.ln());
        log_neg_tot.push(mean_n_tot.ln());
        log_neg_walk.push(mean_n_walk.ln());
        log_bsgs_tot.push(mean_b_tot.ln());

        if bits <= 28 {
            log_n_toy.push(mean_n.ln());
            log_neg_tot_toy.push(mean_n_tot.ln());
            log_plain_tot_toy.push(mean_p_tot.ln());
        } else {
            log_n_med.push(mean_n.ln());
            log_neg_tot_med.push(mean_n_tot.ln());
            log_neg_walk_med.push(mean_n_walk.ln());
            log_plain_tot_med.push(mean_p_tot.ln());
            log_bsgs_tot_med.push(mean_b_tot.ln());
        }

        let plain_to_neg_ratio = mean_p_tot / mean_n_tot;
        let entry = format!(
            "    {{\n\
             \"bits\": {bits}, \"tier\": \"{}\", \"runs\": {}, \"mean_n\": {:.2}, \"dp_bits\": {dp_bits_rung},\n\
             \"mean_setup_ops\": {:.2}, \"mean_neg_escapes\": {:.3}, \"mean_neg_retries\": {:.2}, \"mean_neg_restarts\": {:.4},\n\
             \"plain_to_neg_total_ratio\": {:.6},\n\
             \"rho_plain_total_over_floor\": {},\n\
             \"rho_plain_walk_over_floor\": {},\n\
             \"rho_neg_total_over_floor\": {},\n\
             \"rho_neg_walk_over_floor\": {},\n\
             \"bsgs_neg_s_over_sqrt_n\": {},\n\
             \"bsgs_neg_over_expected_floor\": {},\n\
             \"gae_band_s\": {{\n\
               \"rho_plain\": [{:.6}, {:.6}, {:.6}],\n\
               \"rho_negation\": [{:.6}, {:.6}, {:.6}],\n\
               \"bsgs_negation\": [{:.6}, {:.6}, {:.6}]\n\
             }}\n\
             }}",
            if bits <= 28 { "toy" } else { "medium" },
            rows.len(),
            mean_n,
            mean_setup,
            mean_escapes,
            mean_retries,
            mean_restarts_neg,
            plain_to_neg_ratio,
            fmt_stats(&st_p_tot),
            fmt_stats(&st_p_walk),
            fmt_stats(&st_n_tot),
            fmt_stats(&st_n_walk),
            fmt_stats(&st_b_s),
            fmt_stats(&st_b_r),
            mean_of(&p_gae0),
            mean_of(&p_gae01),
            mean_of(&p_gae1),
            mean_of(&n_gae0),
            mean_of(&n_gae01),
            mean_of(&n_gae1),
            mean_of(&b_gae0),
            mean_of(&b_gae01),
            mean_of(&b_gae1),
        );
        rung_json_entries.push(entry);
    }

    // Pooled toy & medium stats
    let st_toy_neg_tot = summarize_with_bootstrap(&toy_neg_tot_r, cfg.bootstrap_resamples, cfg.bootstrap_seed ^ 101);
    let st_toy_neg_walk = summarize_with_bootstrap(&toy_neg_walk_r, cfg.bootstrap_resamples, cfg.bootstrap_seed ^ 102);
    let st_toy_plain_tot = summarize_with_bootstrap(&toy_plain_tot_r, cfg.bootstrap_resamples, cfg.bootstrap_seed ^ 103);

    let st_med_neg_tot = summarize_with_bootstrap(&med_neg_tot_r, cfg.bootstrap_resamples, cfg.bootstrap_seed ^ 201);
    let st_med_neg_walk = summarize_with_bootstrap(&med_neg_walk_r, cfg.bootstrap_resamples, cfg.bootstrap_seed ^ 202);
    let st_med_plain_tot = summarize_with_bootstrap(&med_plain_tot_r, cfg.bootstrap_resamples, cfg.bootstrap_seed ^ 203);
    let st_med_plain_walk = summarize_with_bootstrap(&med_plain_walk_r, cfg.bootstrap_resamples, cfg.bootstrap_seed ^ 204);
    let st_med_bsgs_s = summarize_with_bootstrap(&med_bsgs_s, cfg.bootstrap_resamples, cfg.bootstrap_seed ^ 205);

    let med_plain_to_neg_speedup = (st_med_plain_tot.mean * (PI / 2.0).sqrt())
        / (st_med_neg_tot.mean * (PI / 4.0).sqrt());

    // OLS scaling slopes
    let ols_neg_toy = fit_ols(&log_n_toy, &log_neg_tot_toy);
    let ols_plain_toy = fit_ols(&log_n_toy, &log_plain_tot_toy);
    let ols_neg_med = fit_ols(&log_n_med, &log_neg_tot_med);
    let ols_neg_walk_med = fit_ols(&log_n_med, &log_neg_walk_med);
    let ols_plain_med = fit_ols(&log_n_med, &log_plain_tot_med);
    let ols_bsgs_med = fit_ols(&log_n_med, &log_bsgs_tot_med);
    let ols_neg_full = fit_ols(&log_n_all, &log_neg_tot);
    let ols_plain_full = fit_ols(&log_n_all, &log_plain_tot);
    let ols_neg_walk_full = fit_ols(&log_n_all, &log_neg_walk);
    let ols_bsgs_full = fit_ols(&log_n_all, &log_bsgs_tot);

    // Finite-size bias law fits R(N) = 1 + c / N^beta (and free R_inf check)
    let fs_neg_tot_fixed = fit_finite_size_fixed_one(&ns_all, &neg_tot_r_all);
    let fs_neg_tot_free = fit_finite_size_free_asymptote(&ns_all, &neg_tot_r_all);
    let fs_plain_tot_fixed = fit_finite_size_fixed_one(&ns_all, &plain_tot_r_all);
    let fs_plain_tot_free = fit_finite_size_free_asymptote(&ns_all, &plain_tot_r_all);
    let fs_neg_walk_free = fit_finite_size_free_asymptote(&ns_all, &neg_walk_r_all);
    let fs_plain_walk_free = fit_finite_size_free_asymptote(&ns_all, &plain_walk_r_all);

    // Aggregate Panel 2 by r
    let mut p2_by_r: BTreeMap<usize, Vec<&SpectralCellResult>> = BTreeMap::new();
    let mut p2_degraded: Vec<&SpectralCellResult> = Vec::new();
    let mut p2_max_stoch_err = 0.0f64;
    let mut p2_max_lam2_err = 0.0f64;
    let mut p2_teske_total = 0usize;
    let mut p2_teske_verified = 0usize;

    for cell in &p2_cells {
        p2_max_stoch_err = p2_max_stoch_err
            .max(cell.max_row_stochastic_err)
            .max(cell.max_col_stochastic_err);
        p2_max_lam2_err = p2_max_lam2_err.max(cell.lam2_crosscheck_err);
        p2_teske_total += cell.teske_runs;
        p2_teske_verified += cell.teske_verified;
        if cell.is_degraded_control {
            p2_degraded.push(cell);
        } else {
            p2_by_r.entry(cell.r).or_default().push(cell);
        }
    }

    let mut p2_r_summary_json = Vec::new();
    for (&r, list) in &p2_by_r {
        let m = list.len() as f64;
        let mean_lam2 = list.iter().map(|c| c.lam2_fourier).sum::<f64>() / m;
        let mean_gap = list.iter().map(|c| c.spectral_gap).sum::<f64>() / m;
        let mean_tmix = list.iter().map(|c| c.mixing_time_tv25 as f64).sum::<f64>() / m;
        let mean_tv10 = list.iter().map(|c| c.tv_at_t10).sum::<f64>() / m;
        let mean_teske = list.iter().map(|c| c.teske_empirical_c).sum::<f64>() / m;
        p2_r_summary_json.push(format!(
            "    {{\"r\": {r}, \"cells\": {}, \"mean_lam2\": {:.6}, \"mean_spectral_gap\": {:.6}, \"mean_mixing_time_tv25\": {:.3}, \"mean_tv_at_t10\": {:.6}, \"mean_teske_c\": {:.6}}}",
            list.len(),
            mean_lam2,
            mean_gap,
            mean_tmix,
            mean_tv10,
            mean_teske
        ));
    }
    let deg_mean_gap =
        p2_degraded.iter().map(|c| c.spectral_gap).sum::<f64>() / (p2_degraded.len() as f64);
    let deg_mean_lam2 =
        p2_degraded.iter().map(|c| c.lam2_fourier).sum::<f64>() / (p2_degraded.len() as f64);
    let deg_mean_teske =
        p2_degraded.iter().map(|c| c.teske_empirical_c).sum::<f64>() / (p2_degraded.len() as f64);

    let p2_cells_json: Vec<String> = p2_cells
        .iter()
        .map(|c| {
            format!(
                "    {{\"bits\": {}, \"curve_idx\": {}, \"order_n\": {}, \"r\": {}, \"is_degraded_control\": {}, \"max_row_stochastic_err\": {:.3e}, \"max_col_stochastic_err\": {:.3e}, \"lam2_fourier\": {:.8}, \"lam2_lanczos\": {:.8}, \"lam2_crosscheck_err\": {:.3e}, \"spectral_gap\": {:.8}, \"mixing_time_tv25\": {}, \"mixing_censored\": {}, \"tv_at_t10\": {:.6}, \"teske_empirical_c\": {:.6}, \"teske_runs\": {}, \"teske_verified\": {}}}",
                c.bits,
                c.curve_idx,
                c.order_n,
                c.r,
                c.is_degraded_control,
                c.max_row_stochastic_err,
                c.max_col_stochastic_err,
                c.lam2_fourier,
                c.lam2_lanczos,
                c.lam2_crosscheck_err,
                c.spectral_gap,
                c.mixing_time_tv25,
                c.mixing_censored,
                c.tv_at_t10,
                c.teske_empirical_c,
                c.teske_runs,
                c.teske_verified
            )
        })
        .collect();

    let wall_s = t_start.elapsed().as_secs_f64();
    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-MEDIUM-RHO-CALIBRATION-20261225\",\n\
  \"lead_id\": \"LEAD-RHO-matched-rho-calibration\",\n\
  \"hypothesis_id\": \"H-ECDLP-ff38dc\",\n\
  \"known_result_id\": \"KR-RHO-cd0049\",\n\
  \"wall_s\": {wall_s:.4},\n\
  \"rayleigh_cv_theory\": {:.6},\n\
  \"floor_plain_coeff\": {:.6},\n\
  \"floor_neg_coeff\": {:.6},\n\
  \"bsgs_neg_expected_coeff\": {:.6},\n\
  \"panel1_summary\": {{\n\
    \"total_curves\": {},\n\
    \"total_solves\": {total_solves_all},\n\
    \"total_verified\": {verified_all},\n\
    \"total_rho_solves\": {rho_solves_all},\n\
    \"total_rho_replay_verified\": {rho_replay_verified_all},\n\
    \"aa_control_runs\": {aa_total},\n\
    \"aa_control_exact\": {aa_exact},\n\
    \"aa_control_mean_ratio\": {aa_mean_ratio:.8},\n\
    \"toy_rho_neg_total_over_floor\": {},\n\
    \"toy_rho_neg_walk_over_floor\": {},\n\
    \"toy_rho_plain_total_over_floor\": {},\n\
    \"medium_rho_neg_total_over_floor\": {},\n\
    \"medium_rho_neg_walk_over_floor\": {},\n\
    \"medium_rho_plain_total_over_floor\": {},\n\
    \"medium_rho_plain_walk_over_floor\": {},\n\
    \"medium_bsgs_neg_s_over_sqrt_n\": {},\n\
    \"medium_plain_to_neg_speedup\": {med_plain_to_neg_speedup:.6},\n\
    \"medium_neg_within_110_gate\": {},\n\
    \"ols_scaling\": {{\n\
      \"rho_neg_total_toy\": {},\n\
      \"rho_plain_total_toy\": {},\n\
      \"rho_neg_total_medium\": {},\n\
      \"rho_neg_walk_medium\": {},\n\
      \"rho_plain_total_medium\": {},\n\
      \"bsgs_neg_total_medium\": {},\n\
      \"rho_neg_total_full\": {},\n\
      \"rho_plain_total_full\": {},\n\
      \"rho_neg_walk_full\": {},\n\
      \"bsgs_neg_total_full\": {}\n\
    }},\n\
    \"finite_size_fits\": {{\n\
      \"rho_neg_total_fixed_1\": {},\n\
      \"rho_neg_total_free_r_inf\": {},\n\
      \"rho_plain_total_fixed_1\": {},\n\
      \"rho_plain_total_free_r_inf\": {},\n\
      \"rho_neg_walk_free_r_inf\": {},\n\
      \"rho_plain_walk_free_r_inf\": {}\n\
    }}\n\
  }},\n\
  \"panel1_by_bits\": [\n{}\n  ],\n\
  \"panel2_summary\": {{\n\
    \"total_curves\": {},\n\
    \"normal_cells\": {},\n\
    \"degraded_control_cells\": {},\n\
    \"max_stochastic_err\": {p2_max_stoch_err:.3e},\n\
    \"max_lam2_crosscheck_err\": {p2_max_lam2_err:.3e},\n\
    \"teske_total_runs\": {p2_teske_total},\n\
    \"teske_total_verified\": {p2_teske_verified},\n\
    \"degraded_control_mean_lam2\": {deg_mean_lam2:.8},\n\
    \"degraded_control_mean_gap\": {deg_mean_gap:.8},\n\
    \"degraded_control_mean_teske_c\": {deg_mean_teske:.6}\n\
  }},\n\
  \"panel2_by_r\": [\n{}\n  ],\n\
  \"panel2_cells\": [\n{}\n  ]\n\
}}\n",
        ((4.0 - PI) / PI).sqrt(),
        (PI / 2.0).sqrt(),
        (PI / 4.0).sqrt(),
        1.5 / 2.0f64.sqrt(),
        p1_curves.len(),
        fmt_stats(&st_toy_neg_tot),
        fmt_stats(&st_toy_neg_walk),
        fmt_stats(&st_toy_plain_tot),
        fmt_stats(&st_med_neg_tot),
        fmt_stats(&st_med_neg_walk),
        fmt_stats(&st_med_plain_tot),
        fmt_stats(&st_med_plain_walk),
        fmt_stats(&st_med_bsgs_s),
        st_med_neg_tot.mean <= 1.10,
        fmt_ols(&ols_neg_toy),
        fmt_ols(&ols_plain_toy),
        fmt_ols(&ols_neg_med),
        fmt_ols(&ols_neg_walk_med),
        fmt_ols(&ols_plain_med),
        fmt_ols(&ols_bsgs_med),
        fmt_ols(&ols_neg_full),
        fmt_ols(&ols_plain_full),
        fmt_ols(&ols_neg_walk_full),
        fmt_ols(&ols_bsgs_full),
        fmt_fs(&fs_neg_tot_fixed),
        fmt_fs(&fs_neg_tot_free),
        fmt_fs(&fs_plain_tot_fixed),
        fmt_fs(&fs_plain_tot_free),
        fmt_fs(&fs_neg_walk_free),
        fmt_fs(&fs_plain_walk_free),
        rung_json_entries.join(",\n"),
        p2_curves.len(),
        p2_cells.len() - p2_degraded.len(),
        p2_degraded.len(),
        p2_r_summary_json.join(",\n"),
        p2_cells_json.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed creating output dir");
    }
    fs::write(&out_path, json).expect("failed writing results.json");
    println!(
        "DONE in {:.3}s | solves={}/{} | rho_replay={}/{} | A/A={}/{} | med_neg={:.4}x | p2_err={:.2e}",
        wall_s,
        verified_all,
        total_solves_all,
        rho_replay_verified_all,
        rho_solves_all,
        aa_exact,
        aa_total,
        st_med_neg_tot.mean,
        p2_max_lam2_err
    );
}
