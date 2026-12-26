#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;
use std::time::Instant;

use lange_winterhof_interp_bound::fp_ec::{
    generate_cofactor2_curve, generate_prime_order_curve, Curve, Point, SplitMix64,
};
use lange_winterhof_interp_bound::panel1_interp::{run_panel1_curve, Panel1CurveResult};
use lange_winterhof_interp_bound::panel2_query_bias::{
    run_panel2_ordinary_curve, run_panel2_posctrl_rung, PosCtrlBiasRow, QueryBiasStat,
    PANEL2_DEGREES, PANEL2_FAMILIES,
};
use lange_winterhof_interp_bound::panel3_solvers::{
    solve_bsgs_plain, solve_cyclefree_pollard_rho_w16, solve_ecdh_square_interp,
    solve_ecdl_bivariate_interp, SolverRun,
};

fn median_f64(vals: &[f64]) -> f64 {
    assert!(!vals.is_empty());
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2]
    } else {
        0.5 * (s[n / 2 - 1] + s[n / 2])
    }
}

fn ols_slope_r2(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let r2 = if syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    (slope, r2)
}

/// 2,000-resample deterministic bootstrap 95% CI for OLS log2(median ops) vs log2(median N).
fn bootstrap_alpha_ci(
    rungs: &[u32],
    per_rung_n: &[Vec<f64>],
    per_rung_ops: &[Vec<f64>],
    seed: u64,
) -> (f64, f64, f64, f64) {
    let xs: Vec<f64> = per_rung_n.iter().map(|v| median_f64(v).log2()).collect();
    let ys: Vec<f64> = per_rung_ops.iter().map(|v| median_f64(v).log2()).collect();
    let (alpha, r2) = ols_slope_r2(&xs, &ys);

    let mut rng = SplitMix64::new(seed);
    let mut slopes = Vec::with_capacity(2000);
    for _ in 0..2000 {
        let mut bx = Vec::with_capacity(rungs.len());
        let mut by = Vec::with_capacity(rungs.len());
        for r in 0..rungs.len() {
            let m = per_rung_ops[r].len();
            let mut samp_n = Vec::with_capacity(m);
            let mut samp_y = Vec::with_capacity(m);
            for _ in 0..m {
                let idx = (rng.next_u64() % (m as u64)) as usize;
                samp_n.push(per_rung_n[r][idx]);
                samp_y.push(per_rung_ops[r][idx]);
            }
            bx.push(median_f64(&samp_n).log2());
            by.push(median_f64(&samp_y).log2());
        }
        let (sl, _) = ols_slope_r2(&bx, &by);
        slopes.push(sl);
    }
    slopes.sort_by(|a, b| a.total_cmp(b));
    (alpha, r2, slopes[50], slopes[1949])
}

/// 2,000-resample deterministic bootstrap 95% CI for pooled median ratio of paired arrays.
fn bootstrap_ratio_ci(a: &[f64], b: &[f64], seed: u64) -> (f64, f64, f64) {
    let ratios: Vec<f64> = a.iter().zip(b.iter()).map(|(x, y)| x / y).collect();
    let med = median_f64(&ratios);
    let mut rng = SplitMix64::new(seed);
    let mut boots = Vec::with_capacity(2000);
    let n = ratios.len();
    for _ in 0..2000 {
        let mut samp = Vec::with_capacity(n);
        for _ in 0..n {
            let idx = (rng.next_u64() % (n as u64)) as usize;
            samp.push(ratios[idx]);
        }
        boots.push(median_f64(&samp));
    }
    boots.sort_by(|x, y| x.total_cmp(y));
    (med, boots[50], boots[1949])
}

fn run_parallel<T: Send + Sync, R: Send>(
    items: &[T],
    max_threads: usize,
    f: impl Fn(usize, &T) -> R + Sync,
) -> Vec<R> {
    let n = items.len();
    if n == 0 {
        return Vec::new();
    }
    let n_threads = max_threads.min(n).max(1);
    // Dynamic work-stealing in reverse order so heaviest rungs (placed last) start immediately!
    let next_idx = AtomicUsize::new(0);
    let mut out: Vec<Option<R>> = (0..n).map(|_| None).collect();

    thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let f_ref = &f;
            let counter = &next_idx;
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                for _ in 0..n {
                    let k = counter.fetch_add(1, Ordering::Relaxed);
                    if k >= n {
                        break;
                    }
                    let idx = n - 1 - k;
                    local.push((idx, f_ref(idx, &items[idx])));
                }
                local
            }));
        }
        for h in handles {
            for (idx, val) in h.join().expect("worker thread panicked") {
                out[idx] = Some(val);
            }
        }
    });
    out.into_iter().map(|x| x.expect("missing result")).collect()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut idx = 1usize;
    while idx < args.len() {
        if args[idx] == "--out" && idx + 1 < args.len() {
            out_path = args[idx + 1].clone();
            idx += 2;
        } else {
            idx += 1;
        }
    }

    let t_total = Instant::now();
    let workers = thread::available_parallelism()
        .map(|n| n.get().min(64))
        .unwrap_or(32);

    // =========================================================================
    // PREPARE ALL THREE PANELS DETERMINISTICALLY, THEN EXECUTE CONCURRENTLY
    // =========================================================================
    let p1_rungs: [u32; 4] = [10, 12, 14, 16];
    let mut p1_tasks: Vec<(u32, &'static str, usize, Curve, u64)> = Vec::with_capacity(48);
    let mut rng_p1_a = SplitMix64::new(0x4C57_4942_2612_2301);
    let mut rng_p1_ap = SplitMix64::new(0x4C57_4942_2612_2302);
    let mut rng_p1_sub = SplitMix64::new(0x4C57_4942_2612_2303);

    for &bits in &p1_rungs {
        for c_idx in 0..6 {
            let c = generate_prime_order_curve(bits, &mut rng_p1_a);
            p1_tasks.push((bits, "A", c_idx, c, rng_p1_sub.next_u64()));
        }
        for c_idx in 0..6 {
            let c = generate_prime_order_curve(bits, &mut rng_p1_ap);
            p1_tasks.push((bits, "A_prime", c_idx, c, rng_p1_sub.next_u64()));
        }
    }

    let p2_rungs: [(u32, usize); 4] = [(16, 6), (18, 6), (20, 6), (22, 4)];
    let mut p2_tasks: Vec<(u32, &'static str, usize, Curve, u64)> = Vec::with_capacity(22);
    let mut rng_p2_a = SplitMix64::new(0x4C57_4942_2612_2311);
    let mut rng_p2_ap = SplitMix64::new(0x4C57_4942_2612_2312);
    let mut rng_p2_poly = SplitMix64::new(0x4C57_4942_2612_2313);
    let mut rng_p2_cof2 = SplitMix64::new(0x4C57_4942_2612_2314);

    let mut p2_posctrl_tasks: Vec<(u32, Curve, Curve, u32, u64)> = Vec::with_capacity(4);
    for &(bits, count) in &p2_rungs {
        let half = count / 2;
        let mut first_ord = None;
        for c_idx in 0..half {
            let c = generate_prime_order_curve(bits, &mut rng_p2_a);
            if first_ord.is_none() {
                first_ord = Some(c);
            }
            p2_tasks.push((bits, "A", c_idx, c, rng_p2_poly.next_u64()));
        }
        for c_idx in 0..half {
            let c = generate_prime_order_curve(bits, &mut rng_p2_ap);
            p2_tasks.push((bits, "A_prime", c_idx, c, rng_p2_poly.next_u64()));
        }
        let (cof2_c, e1) = generate_cofactor2_curve(bits, &mut rng_p2_cof2);
        p2_posctrl_tasks.push((
            bits,
            first_ord.expect("missing ordinary curve"),
            cof2_c,
            e1,
            rng_p2_cof2.next_u64(),
        ));
    }

    let p3_rungs: [u32; 4] = [12, 14, 16, 18];
    struct P3Instance {
        bits: u32,
        stream: &'static str,
        idx: usize,
        curve: Curve,
        target_q: Point,
        expected_sq_x: u32,
        rho_seed: u64,
        rho_aa_seed: u64,
    }
    let mut rng_p3_a = SplitMix64::new(0x4C57_4942_2612_2321);
    let mut rng_p3_ap = SplitMix64::new(0x4C57_4942_2612_2322);
    let mut rng_p3_rho = SplitMix64::new(0x4C57_4942_2612_2323);
    let mut rng_p3_aa = SplitMix64::new(0x4C57_4942_2612_2324);

    let mut p3_instances: Vec<P3Instance> = Vec::with_capacity(32);
    for &bits in &p3_rungs {
        for &(stream, is_a) in &[("A", true), ("A_prime", false)] {
            for idx in 0..4 {
                let rng = if is_a { &mut rng_p3_a } else { &mut rng_p3_ap };
                let curve = generate_prime_order_curve(bits, rng);
                let k_secret = 2 + rng.next_u32_range(curve.order - 3);
                let target_q = curve.scalar_mul(curve.gen, k_secret);
                let sq_pt = curve.scalar_mul(target_q, k_secret);
                let Point::Affine(expected_sq_x, _) = sq_pt else {
                    panic!("expected affine k^2*P");
                };
                p3_instances.push(P3Instance {
                    bits,
                    stream,
                    idx,
                    curve,
                    target_q,
                    expected_sq_x,
                    rho_seed: rng_p3_rho.next_u64(),
                    rho_aa_seed: rng_p3_aa.next_u64(),
                });
            }
        }
    }

    let mut p3_work: Vec<(usize, usize)> = Vec::with_capacity(p3_instances.len() * 5);
    for inst_i in 0..p3_instances.len() {
        for arm_id in 0..5 {
            p3_work.push((inst_i, arm_id));
        }
    }

    let p1_threads = (workers / 3).max(16);
    let p2_threads = (workers / 4).max(8);
    let p3_threads = (workers / 2).max(16);

    let (
        (p1_results, p1_elapsed_s),
        (p2_ord_stats, p2_pos_rows, p2_elapsed_s),
        (p3_runs, p3_elapsed_s),
    ) = thread::scope(|s| {
        let h1 = s.spawn(|| {
            let t0 = Instant::now();
            let res: Vec<Panel1CurveResult> = run_parallel(&p1_tasks, p1_threads, |_, task| {
                run_panel1_curve(task.0, task.1, task.2, &task.3, task.4)
            });
            (res, t0.elapsed().as_secs_f64())
        });
        let h2 = s.spawn(|| {
            let t0 = Instant::now();
            let ord_nested: Vec<Vec<QueryBiasStat>> =
                run_parallel(&p2_tasks, p2_threads, |_, task| {
                    run_panel2_ordinary_curve(task.0, task.1, task.2, &task.3, task.4)
                });
            let pos_nested: Vec<Vec<PosCtrlBiasRow>> =
                run_parallel(&p2_posctrl_tasks, 4, |_, task| {
                    run_panel2_posctrl_rung(task.0, &task.1, &task.2, task.3, task.4)
                });
            let ord: Vec<QueryBiasStat> = ord_nested.into_iter().flatten().collect();
            let pos: Vec<PosCtrlBiasRow> = pos_nested.into_iter().flatten().collect();
            (ord, pos, t0.elapsed().as_secs_f64())
        });
        let h3 = s.spawn(|| {
            let t0 = Instant::now();
            let runs: Vec<SolverRun> = run_parallel(&p3_work, p3_threads, |_, &(inst_i, arm_id)| {
                let inst = &p3_instances[inst_i];
                match arm_id {
                    0 => solve_ecdl_bivariate_interp(
                        inst.bits,
                        inst.stream,
                        inst.idx,
                        &inst.curve,
                        inst.target_q,
                    ),
                    1 => solve_ecdh_square_interp(
                        inst.bits,
                        inst.stream,
                        inst.idx,
                        &inst.curve,
                        inst.target_q,
                        inst.expected_sq_x,
                    ),
                    2 => solve_bsgs_plain(
                        inst.bits,
                        inst.stream,
                        inst.idx,
                        &inst.curve,
                        inst.target_q,
                    ),
                    3 => solve_cyclefree_pollard_rho_w16(
                        "cyclefree_pollard_rho_w16",
                        inst.bits,
                        inst.stream,
                        inst.idx,
                        &inst.curve,
                        inst.target_q,
                        inst.rho_seed,
                    ),
                    _ => solve_cyclefree_pollard_rho_w16(
                        "cyclefree_pollard_rho_aa",
                        inst.bits,
                        inst.stream,
                        inst.idx,
                        &inst.curve,
                        inst.target_q,
                        inst.rho_aa_seed,
                    ),
                }
            });
            (runs, t0.elapsed().as_secs_f64())
        });
        (
            h1.join().expect("panel1 panicked"),
            h2.join().expect("panel2 panicked"),
            h3.join().expect("panel3 panicked"),
        )
    });
    let total_elapsed_s = t_total.elapsed().as_secs_f64();

    // =========================================================================
    // AGGREGATION & FROZEN DECISION RULES
    // =========================================================================
    // Panel 1 aggregates
    let mut p1_total_cells = 0usize;
    let mut p1_planted_exact = 0usize;
    let mut p1_g0_const_exact = 0usize;
    let mut p1_lw_sat_ecdl = 0usize;
    let mut p1_lw_sat_g1 = 0usize;
    let mut p1_lw_sat_ecdh = 0usize;
    let mut p1_min_deg_ratio_ecdl = 1.0f64;
    let mut p1_min_deg_ratio_g1 = 1.0f64;
    let mut p1_min_deg_ratio_ecdh = 1.0f64;
    let mut p1_min_sparsity_ratio = 1.0f64;

    let mut p1_all_ecdl_deg_ratios = Vec::new();
    let mut p1_all_g1_deg_ratios = Vec::new();
    let mut p1_all_ecdh_deg_ratios = Vec::new();
    let mut p1_all_rand_deg_ratios = Vec::new();
    let mut p1_all_ecdl_sp_ratios = Vec::new();
    let mut p1_all_g1_sp_ratios = Vec::new();
    let mut p1_all_ecdh_sp_ratios = Vec::new();
    let mut p1_all_rand_sp_ratios = Vec::new();

    for cr in &p1_results {
        for row in &cr.subsets {
            p1_total_cells += 1;
            if row.planted_deg == 4 && row.planted_sparsity <= 5 {
                p1_planted_exact += 1;
            }
            if row.ecdl_biv_g0_deg == 0 && row.ecdl_biv_g0_sparsity == 1 {
                p1_g0_const_exact += 1;
            }
            if row.ecdl_x_deg >= row.lw_dup_lb {
                p1_lw_sat_ecdl += 1;
            }
            if row.ecdl_biv_g1_deg >= row.lw_dup_lb {
                p1_lw_sat_g1 += 1;
            }
            if row.ecdh_x_deg >= row.lw_dup_lb {
                p1_lw_sat_ecdh += 1;
            }
            let max_d = (row.subset_size - 1) as f64;
            let sz = row.subset_size as f64;
            let dr_ecdl = row.ecdl_x_deg as f64 / max_d;
            let dr_g1 = row.ecdl_biv_g1_deg as f64 / max_d;
            let dr_ecdh = row.ecdh_x_deg as f64 / max_d;
            let dr_rand = row.rand_perm_deg as f64 / max_d;

            let sr_ecdl = row.ecdl_x_sparsity as f64 / sz;
            let sr_g1 = row.ecdl_biv_g1_sparsity as f64 / sz;
            let sr_ecdh = row.ecdh_x_sparsity as f64 / sz;
            let sr_rand = row.rand_perm_sparsity as f64 / sz;

            p1_min_deg_ratio_ecdl = p1_min_deg_ratio_ecdl.min(dr_ecdl);
            p1_min_deg_ratio_g1 = p1_min_deg_ratio_g1.min(dr_g1);
            p1_min_deg_ratio_ecdh = p1_min_deg_ratio_ecdh.min(dr_ecdh);
            p1_min_sparsity_ratio = p1_min_sparsity_ratio.min(sr_ecdl).min(sr_g1).min(sr_ecdh);

            p1_all_ecdl_deg_ratios.push(dr_ecdl);
            p1_all_g1_deg_ratios.push(dr_g1);
            p1_all_ecdh_deg_ratios.push(dr_ecdh);
            p1_all_rand_deg_ratios.push(dr_rand);
            p1_all_ecdl_sp_ratios.push(sr_ecdl);
            p1_all_g1_sp_ratios.push(sr_g1);
            p1_all_ecdh_sp_ratios.push(sr_ecdh);
            p1_all_rand_sp_ratios.push(sr_rand);
        }
    }

    // Panel 2 aggregates
    let p2_ordinary_total = p2_ord_stats.len();
    let mut p2_ordinary_exceed_5 = 0usize;
    let mut p2_max_ord_weil = 0.0f64;
    let mut p2_max_ord_z = 0.0f64;
    let mut p2_max_ord_desc = String::new();
    for s in &p2_ord_stats {
        if s.weil_ratio > 5.0 {
            p2_ordinary_exceed_5 += 1;
        }
        if s.weil_ratio > p2_max_ord_weil {
            p2_max_ord_weil = s.weil_ratio;
            p2_max_ord_desc = format!("{}b|D={}|{}|N={}", s.bits, s.degree, s.family, s.order);
        }
        if s.z_score > p2_max_ord_z {
            p2_max_ord_z = s.z_score;
        }
    }
    let p2_pos_total = p2_pos_rows.len();
    let p2_pos_detected = p2_pos_rows
        .iter()
        .filter(|r| r.z_score > 10.0 && r.weil_ratio > 5.0)
        .count();
    let p2_pos_min_z = p2_pos_rows
        .iter()
        .map(|r| r.z_score)
        .fold(f64::INFINITY, f64::min);
    let p2_pos_min_weil = p2_pos_rows
        .iter()
        .map(|r| r.weil_ratio)
        .fold(f64::INFINITY, f64::min);

    // Panel 3 aggregates
    let p3_wrong_answers = p3_runs.iter().filter(|r| !r.verified).count();
    let p3_arms: [&str; 5] = [
        "ecdl_bivariate_interp_solver",
        "ecdh_square_interp_solver",
        "bsgs_plain",
        "cyclefree_pollard_rho_w16",
        "cyclefree_pollard_rho_aa",
    ];
    let mut arm_alphas: Vec<(&str, f64, f64, f64, f64)> = Vec::new();
    for (a_idx, &arm) in p3_arms.iter().enumerate() {
        let mut per_n = Vec::new();
        let mut per_ops = Vec::new();
        for &bits in &p3_rungs {
            let mut vn = Vec::new();
            let mut vo = Vec::new();
            for r in &p3_runs {
                if r.arm == arm && r.bits == bits {
                    vn.push(f64::from(r.order));
                    vo.push(r.ops30 as f64);
                }
            }
            per_n.push(vn);
            per_ops.push(vo);
        }
        let (alpha, r2, lo, hi) =
            bootstrap_alpha_ci(&p3_rungs, &per_n, &per_ops, 0xB007_0001 + a_idx as u64);
        arm_alphas.push((arm, alpha, r2, lo, hi));
    }

    // A/A pooled ops30 ratio for Pollard rho
    let mut rho_w16_vals = Vec::new();
    let mut rho_aa_vals = Vec::new();
    for inst_i in 0..p3_instances.len() {
        let r_w16 = &p3_runs[inst_i * 5 + 3];
        let r_aa = &p3_runs[inst_i * 5 + 4];
        rho_w16_vals.push(r_w16.ops30 as f64);
        rho_aa_vals.push(r_aa.ops30 as f64);
    }
    let (rho_aa_med, rho_aa_lo, rho_aa_hi) =
        bootstrap_ratio_ci(&rho_w16_vals, &rho_aa_vals, 0xAA00_2026);

    let ecdl_interp_alpha_lo = arm_alphas[0].3;
    let ecdh_interp_alpha_lo = arm_alphas[1].3;
    let rho_aa_ci_contains_1 = rho_aa_lo <= 1.0 && 1.0 <= rho_aa_hi;

    let all_valid = p1_planted_exact == p1_total_cells
        && p1_g0_const_exact == p1_total_cells
        && p1_lw_sat_ecdl == p1_total_cells
        && p1_lw_sat_g1 == p1_total_cells
        && p1_lw_sat_ecdh == p1_total_cells
        && p1_min_sparsity_ratio >= 0.95
        && p2_pos_detected == p2_pos_total
        && p2_ordinary_exceed_5 == 0
        && p3_wrong_answers == 0
        && ecdl_interp_alpha_lo > 1.75
        && ecdh_interp_alpha_lo > 1.75
        && rho_aa_ci_contains_1;

    let verdict = if all_valid {
        "LANGE-WINTERHOF-AND-LOWDEG-QUERY-BARRIERS-CONFIRMED"
    } else {
        "LOW-DEGREE-OR-BIAS-ESCAPE-REOPEN"
    };

    // =========================================================================
    // SERIALIZE JSON REPORT
    // =========================================================================
    let mut j = String::with_capacity(262_144);
    j.push_str("{\n");
    j.push_str("  \"experiment_id\": \"LANGE-WINTERHOF-INTERP-BOUND-20261223\",\n");
    j.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
    j.push_str(&format!("  \"falsifier_triggered\": {},\n", !all_valid));
    j.push_str(&format!("  \"total_elapsed_s\": {:.3},\n", total_elapsed_s));
    j.push_str(&format!("  \"panel1_elapsed_s\": {:.3},\n", p1_elapsed_s));
    j.push_str(&format!("  \"panel2_elapsed_s\": {:.3},\n", p2_elapsed_s));
    j.push_str(&format!("  \"panel3_elapsed_s\": {:.3},\n", p3_elapsed_s));
    j.push_str(&format!("  \"threads_used\": {workers},\n"));

    // Summary block
    j.push_str("  \"summary\": {\n");
    j.push_str(&format!("    \"panel1_curves\": {},\n", p1_results.len()));
    j.push_str(&format!("    \"panel1_cells\": {p1_total_cells},\n"));
    j.push_str(&format!("    \"panel1_planted_exact\": {p1_planted_exact},\n"));
    j.push_str(&format!("    \"panel1_biv_g0_const_exact\": {p1_g0_const_exact},\n"));
    j.push_str(&format!("    \"panel1_lw_sat_ecdl\": {p1_lw_sat_ecdl},\n"));
    j.push_str(&format!("    \"panel1_lw_sat_biv_g1\": {p1_lw_sat_g1},\n"));
    j.push_str(&format!("    \"panel1_lw_sat_ecdh\": {p1_lw_sat_ecdh},\n"));
    j.push_str(&format!("    \"panel1_median_deg_ratio_ecdl\": {:.6},\n", median_f64(&p1_all_ecdl_deg_ratios)));
    j.push_str(&format!("    \"panel1_median_deg_ratio_biv_g1\": {:.6},\n", median_f64(&p1_all_g1_deg_ratios)));
    j.push_str(&format!("    \"panel1_median_deg_ratio_ecdh\": {:.6},\n", median_f64(&p1_all_ecdh_deg_ratios)));
    j.push_str(&format!("    \"panel1_median_deg_ratio_rand\": {:.6},\n", median_f64(&p1_all_rand_deg_ratios)));
    j.push_str(&format!("    \"panel1_min_deg_ratio_ecdl\": {:.6},\n", p1_min_deg_ratio_ecdl));
    j.push_str(&format!("    \"panel1_min_deg_ratio_biv_g1\": {:.6},\n", p1_min_deg_ratio_g1));
    j.push_str(&format!("    \"panel1_min_deg_ratio_ecdh\": {:.6},\n", p1_min_deg_ratio_ecdh));
    j.push_str(&format!("    \"panel1_median_sparsity_ratio_ecdl\": {:.6},\n", median_f64(&p1_all_ecdl_sp_ratios)));
    j.push_str(&format!("    \"panel1_median_sparsity_ratio_biv_g1\": {:.6},\n", median_f64(&p1_all_g1_sp_ratios)));
    j.push_str(&format!("    \"panel1_median_sparsity_ratio_ecdh\": {:.6},\n", median_f64(&p1_all_ecdh_sp_ratios)));
    j.push_str(&format!("    \"panel1_median_sparsity_ratio_rand\": {:.6},\n", median_f64(&p1_all_rand_sp_ratios)));
    j.push_str(&format!("    \"panel1_min_sparsity_ratio\": {:.6},\n", p1_min_sparsity_ratio));
    j.push_str(&format!("    \"panel2_ordinary_curves\": {},\n", p2_tasks.len()));
    j.push_str(&format!("    \"panel2_ordinary_tests\": {p2_ordinary_total},\n"));
    j.push_str(&format!("    \"panel2_ordinary_exceed_5_weil\": {p2_ordinary_exceed_5},\n"));
    j.push_str(&format!("    \"panel2_max_ordinary_weil_ratio\": {:.6},\n", p2_max_ord_weil));
    j.push_str(&format!("    \"panel2_max_ordinary_z_score\": {:.6},\n", p2_max_ord_z));
    j.push_str(&format!("    \"panel2_max_ordinary_cell\": \"{p2_max_ord_desc}\",\n"));
    j.push_str(&format!("    \"panel2_posctrl_total\": {p2_pos_total},\n"));
    j.push_str(&format!("    \"panel2_posctrl_detected\": {p2_pos_detected},\n"));
    j.push_str(&format!("    \"panel2_posctrl_min_z\": {:.3},\n", p2_pos_min_z));
    j.push_str(&format!("    \"panel2_posctrl_min_weil_ratio\": {:.3},\n", p2_pos_min_weil));
    j.push_str(&format!("    \"panel3_instances\": {},\n", p3_instances.len()));
    j.push_str(&format!("    \"panel3_wrong_answers\": {p3_wrong_answers},\n"));
    j.push_str(&format!("    \"panel3_rho_aa_pooled_ratio\": {:.6},\n", rho_aa_med));
    j.push_str(&format!("    \"panel3_rho_aa_ci95\": [{:.6}, {:.6}]\n", rho_aa_lo, rho_aa_hi));
    j.push_str("  },\n");

    // Panel 1 rung x omission summary
    j.push_str("  \"panel1_rung_summary\": [\n");
    let omission_labels = ["s=0", "s=1", "s=2", "s=4", "s=8", "s=floor(M/10)"];
    let mut first = true;
    for &bits in &p1_rungs {
        for &olab in &omission_labels {
            let matching: Vec<_> = p1_results
                .iter()
                .filter(|c| c.bits == bits)
                .flat_map(|c| c.subsets.iter().filter(move |r| r.omission_label == olab))
                .collect();
            let med_sz = median_f64(&matching.iter().map(|r| r.subset_size as f64).collect::<Vec<_>>());
            let med_lw = median_f64(&matching.iter().map(|r| r.lw_dup_lb as f64).collect::<Vec<_>>());
            let med_ecdl_d = median_f64(&matching.iter().map(|r| r.ecdl_x_deg as f64).collect::<Vec<_>>());
            let med_g1_d = median_f64(&matching.iter().map(|r| r.ecdl_biv_g1_deg as f64).collect::<Vec<_>>());
            let med_ecdh_d = median_f64(&matching.iter().map(|r| r.ecdh_x_deg as f64).collect::<Vec<_>>());
            let med_rand_d = median_f64(&matching.iter().map(|r| r.rand_perm_deg as f64).collect::<Vec<_>>());
            let med_ecdl_sp = median_f64(&matching.iter().map(|r| r.ecdl_x_sparsity as f64 / r.subset_size as f64).collect::<Vec<_>>());
            let med_g1_sp = median_f64(&matching.iter().map(|r| r.ecdl_biv_g1_sparsity as f64 / r.subset_size as f64).collect::<Vec<_>>());
            let med_ecdh_sp = median_f64(&matching.iter().map(|r| r.ecdh_x_sparsity as f64 / r.subset_size as f64).collect::<Vec<_>>());
            let med_rand_sp = median_f64(&matching.iter().map(|r| r.rand_perm_sparsity as f64 / r.subset_size as f64).collect::<Vec<_>>());
            let planted_ok = matching.iter().filter(|r| r.planted_deg == 4 && r.planted_sparsity <= 5).count();
            if !first {
                j.push_str(",\n");
            }
            first = false;
            j.push_str(&format!(
                "    {{\"bits\": {bits}, \"omission\": \"{olab}\", \"n_curves\": {}, \"median_subset_size\": {:.1}, \"median_lw_lb\": {:.1}, \"median_ecdl_deg\": {:.1}, \"median_biv_g1_deg\": {:.1}, \"median_ecdh_deg\": {:.1}, \"median_rand_deg\": {:.1}, \"median_ecdl_sp_frac\": {:.6}, \"median_biv_g1_sp_frac\": {:.6}, \"median_ecdh_sp_frac\": {:.6}, \"median_rand_sp_frac\": {:.6}, \"planted_ok\": {planted_ok}}}",
                matching.len(), med_sz, med_lw, med_ecdl_d, med_g1_d, med_ecdh_d, med_rand_d, med_ecdl_sp, med_g1_sp, med_ecdh_sp, med_rand_sp
            ));
        }
    }
    j.push_str("\n  ],\n");

    // Panel 1 stream summary (for Otto A/A & treatment arms)
    j.push_str("  \"panel1_stream_summary\": [\n");
    first = true;
    for &stream in &["A", "A_prime"] {
        let rows: Vec<_> = p1_results
            .iter()
            .filter(|c| c.stream == stream)
            .flat_map(|c| c.subsets.iter())
            .collect();
        let med_ecdl_dr = median_f64(&rows.iter().map(|r| r.ecdl_x_deg as f64 / (r.subset_size - 1) as f64).collect::<Vec<_>>());
        let med_g1_dr = median_f64(&rows.iter().map(|r| r.ecdl_biv_g1_deg as f64 / (r.subset_size - 1) as f64).collect::<Vec<_>>());
        let med_ecdh_dr = median_f64(&rows.iter().map(|r| r.ecdh_x_deg as f64 / (r.subset_size - 1) as f64).collect::<Vec<_>>());
        let med_rand_dr = median_f64(&rows.iter().map(|r| r.rand_perm_deg as f64 / (r.subset_size - 1) as f64).collect::<Vec<_>>());
        let med_plant_dr = median_f64(&rows.iter().map(|r| r.planted_deg as f64 / (r.subset_size - 1) as f64).collect::<Vec<_>>());
        if !first {
            j.push_str(",\n");
        }
        first = false;
        j.push_str(&format!(
            "    {{\"stream\": \"{stream}\", \"cells\": {}, \"median_ecdl_deg_ratio\": {:.6}, \"median_g1_deg_ratio\": {:.6}, \"median_ecdh_deg_ratio\": {:.6}, \"median_rand_deg_ratio\": {:.6}, \"median_planted_deg_ratio\": {:.6}}}",
            rows.len(), med_ecdl_dr, med_g1_dr, med_ecdh_dr, med_rand_dr, med_plant_dr
        ));
    }
    j.push_str("\n  ],\n");

    // Panel 2 rung x degree summary
    j.push_str("  \"panel2_rung_degree_summary\": [\n");
    first = true;
    for &(bits, _) in &p2_rungs {
        for &deg in &PANEL2_DEGREES {
            let matching: Vec<_> = p2_ord_stats
                .iter()
                .filter(|s| s.bits == bits && s.degree == deg)
                .collect();
            let max_weil = matching.iter().map(|s| s.weil_ratio).fold(0.0f64, f64::max);
            let med_weil = median_f64(&matching.iter().map(|s| s.weil_ratio).collect::<Vec<_>>());
            let max_z = matching.iter().map(|s| s.z_score).fold(0.0f64, f64::max);
            let max_bias = matching.iter().map(|s| s.bias).fold(0.0f64, f64::max);
            let med_floor = median_f64(&matching.iter().map(|s| s.weil_floor).collect::<Vec<_>>());
            let exceed = matching.iter().filter(|s| s.weil_ratio > 5.0).count();
            if !first {
                j.push_str(",\n");
            }
            first = false;
            j.push_str(&format!(
                "    {{\"bits\": {bits}, \"degree\": {deg}, \"n_tests\": {}, \"max_bias\": {:.8}, \"median_weil_floor\": {:.8}, \"median_weil_ratio\": {:.6}, \"max_weil_ratio\": {:.6}, \"max_z_score\": {:.4}, \"exceed_5_weil\": {exceed}}}",
                matching.len(), max_bias, med_floor, med_weil, max_weil, max_z
            ));
        }
    }
    j.push_str("\n  ],\n");

    // Panel 2 family summary
    j.push_str("  \"panel2_family_summary\": [\n");
    first = true;
    for &fam in &PANEL2_FAMILIES {
        let matching: Vec<_> = p2_ord_stats.iter().filter(|s| s.family == fam).collect();
        let max_weil = matching.iter().map(|s| s.weil_ratio).fold(0.0f64, f64::max);
        let med_weil = median_f64(&matching.iter().map(|s| s.weil_ratio).collect::<Vec<_>>());
        let max_z = matching.iter().map(|s| s.z_score).fold(0.0f64, f64::max);
        if !first {
            j.push_str(",\n");
        }
        first = false;
        j.push_str(&format!(
            "    {{\"family\": \"{fam}\", \"n_tests\": {}, \"median_weil_ratio\": {:.6}, \"max_weil_ratio\": {:.6}, \"max_z_score\": {:.4}}}",
            matching.len(), med_weil, max_weil, max_z
        ));
    }
    j.push_str("\n  ],\n");

    // Panel 2 positive control rows
    j.push_str("  \"panel2_posctrl_rows\": [\n");
    first = true;
    for r in &p2_pos_rows {
        if !first {
            j.push_str(",\n");
        }
        first = false;
        j.push_str(&format!(
            "    {{\"bits\": {}, \"degree\": {}, \"control_kind\": \"{}\", \"order\": {}, \"n_eff\": {}, \"bias\": {:.6}, \"weil_floor\": {:.8}, \"weil_ratio\": {:.3}, \"z_score\": {:.3}}}",
            r.bits, r.degree, r.control_kind, r.order, r.n_eff, r.bias, r.weil_floor, r.weil_ratio, r.z_score
        ));
    }
    j.push_str("\n  ],\n");

    // Panel 3 rung x arm summary
    j.push_str("  \"panel3_rung_arm_summary\": [\n");
    first = true;
    for &bits in &p3_rungs {
        for &arm in &p3_arms {
            let matching: Vec<_> = p3_runs
                .iter()
                .filter(|r| r.bits == bits && r.arm == arm)
                .collect();
            let med_n = median_f64(&matching.iter().map(|r| f64::from(r.order)).collect::<Vec<_>>());
            let med_ops30 = median_f64(&matching.iter().map(|r| r.ops30 as f64).collect::<Vec<_>>());
            let med_ops10 = median_f64(&matching.iter().map(|r| r.ops10 as f64).collect::<Vec<_>>());
            let med_ms = median_f64(&matching.iter().map(|r| r.wall_ms).collect::<Vec<_>>());
            let verified_cnt = matching.iter().filter(|r| r.verified).count();
            if !first {
                j.push_str(",\n");
            }
            first = false;
            j.push_str(&format!(
                "    {{\"bits\": {bits}, \"arm\": \"{arm}\", \"n_instances\": {}, \"verified\": {verified_cnt}, \"median_order\": {:.1}, \"median_ops30\": {:.1}, \"median_ops10\": {:.1}, \"median_wall_ms\": {:.3}}}",
                matching.len(), med_n, med_ops30, med_ops10, med_ms
            ));
        }
    }
    j.push_str("\n  ],\n");

    // Panel 3 stream summary (for Otto A/A & treatment checks)
    j.push_str("  \"panel3_stream_summary\": [\n");
    first = true;
    for &stream in &["A", "A_prime"] {
        for &arm in &p3_arms {
            let mut sum_med_ops30 = 0.0f64;
            let mut med_18b = 0.0f64;
            let mut verified_cnt = 0usize;
            for &bits in &p3_rungs {
                let matching: Vec<_> = p3_runs
                    .iter()
                    .filter(|r| r.stream == stream && r.arm == arm && r.bits == bits)
                    .collect();
                verified_cnt += matching.iter().filter(|r| r.verified).count();
                let m30 = median_f64(&matching.iter().map(|r| r.ops30 as f64).collect::<Vec<_>>());
                sum_med_ops30 += m30;
                if bits == 18 {
                    med_18b = m30;
                }
            }
            if !first {
                j.push_str(",\n");
            }
            first = false;
            j.push_str(&format!(
                "    {{\"stream\": \"{stream}\", \"arm\": \"{arm}\", \"verified\": {verified_cnt}, \"sum_median_ops30_12_18b\": {:.1}, \"median_ops30_18b\": {:.1}}}",
                sum_med_ops30, med_18b
            ));
        }
    }
    j.push_str("\n  ],\n");

    // Panel 3 scaling exponents
    j.push_str("  \"panel3_scaling_exponents\": [\n");
    first = true;
    for &(arm, alpha, r2, lo, hi) in &arm_alphas {
        if !first {
            j.push_str(",\n");
        }
        first = false;
        j.push_str(&format!(
            "    {{\"arm\": \"{arm}\", \"alpha_ops30\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}, \"r2\": {:.6}}}",
            alpha, lo, hi, r2
        ));
    }
    j.push_str("\n  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output dir");
        }
    }
    fs::write(&out_path, j).expect("failed to write measurements.json");
    println!(
        "LANGE-WINTERHOF-INTERP-BOUND-20261223 DONE in {:.3}s (P1={:.2}s, P2={:.2}s, P3={:.2}s) | verdict={} | wrote {}",
        total_elapsed_s, p1_elapsed_s, p2_elapsed_s, p3_elapsed_s, verdict, out_path
    );
}
