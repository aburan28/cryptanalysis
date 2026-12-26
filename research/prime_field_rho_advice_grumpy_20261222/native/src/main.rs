#![forbid(unsafe_code)]

use rho_advice_grumpy::{
    solve_best_of_2_shared_pm_w16, solve_bsgs_balanced, solve_grumpy_store_all,
    solve_plain_dp_rho, AdviceTable, Curve, Rng, CURVES,
};
use std::env;
use std::fs;
use std::time::Instant;

const DEFAULT_N: usize = 100;
const K_BATCH: usize = 16;

struct Stats {
    n: usize,
    verified: usize,
    mean_steps: f64,
    se_steps: f64,
    mean_ops_w10: f64,
    mean_ops_w30: f64,
    mean_peak_entries: f64,
    max_peak_entries: usize,
    mean_restarts: f64,
}

fn summarize(
    n: usize,
    verified: usize,
    steps: &[f64],
    ops10: &[f64],
    ops30: &[f64],
    peaks: &[usize],
    restarts: &[f64],
) -> Stats {
    let nf = n as f64;
    let mean_steps = steps.iter().sum::<f64>() / nf;
    let var = if n > 1 {
        steps
            .iter()
            .map(|&s| (s - mean_steps) * (s - mean_steps))
            .sum::<f64>()
            / (nf - 1.0)
    } else {
        0.0
    };
    let se_steps = (var / nf).sqrt();
    let mean_ops_w10 = ops10.iter().sum::<f64>() / nf;
    let mean_ops_w30 = ops30.iter().sum::<f64>() / nf;
    let mean_peak_entries = peaks.iter().map(|&p| p as f64).sum::<f64>() / nf;
    let max_peak_entries = peaks.iter().copied().max().unwrap_or(0);
    let mean_restarts = restarts.iter().sum::<f64>() / nf;
    Stats {
        n,
        verified,
        mean_steps,
        se_steps,
        mean_ops_w10,
        mean_ops_w30,
        mean_peak_entries,
        max_peak_entries,
        mean_restarts,
    }
}

fn emit_cell_json(
    curve: &Curve,
    stream: &str,
    schedule: &str,
    st: &Stats,
    extra: Option<(f64, f64, f64, f64, f64, f64)>,
) -> String {
    let sqrt_r = (curve.r as f64).sqrt();
    let c = st.mean_steps / sqrt_r;
    let se_c = st.se_steps / sqrt_r;
    let ops_per_step_w10 = if st.mean_steps > 0.0 {
        st.mean_ops_w10 / st.mean_steps
    } else {
        0.0
    };
    let ops_per_step_w30 = if st.mean_steps > 0.0 {
        st.mean_ops_w30 / st.mean_steps
    } else {
        0.0
    };
    let mut s = format!(
        "    {{\"curve\":\"{}\",\"bits\":{},\"p\":{},\"r\":{},\"sqrt_r\":{:.6},\"stream\":\"{}\",\"schedule\":\"{}\",\"n\":{},\"verified\":{},\"mean_steps\":{:.4},\"se_steps\":{:.4},\"c\":{:.6},\"se_c\":{:.6},\"mean_ops_w10\":{:.4},\"mean_ops_w30\":{:.4},\"ops_per_step_w10\":{:.4},\"ops_per_step_w30\":{:.4},\"mean_peak_entries\":{:.2},\"max_peak_entries\":{},\"mean_restarts\":{:.4}",
        curve.label,
        curve.bits,
        curve.p,
        curve.r,
        sqrt_r,
        stream,
        schedule,
        st.n,
        st.verified,
        st.mean_steps,
        st.se_steps,
        c,
        se_c,
        st.mean_ops_w10,
        st.mean_ops_w30,
        ops_per_step_w10,
        ops_per_step_w30,
        st.mean_peak_entries,
        st.max_peak_entries,
        st.mean_restarts
    );
    if let Some((off_steps, off_w10, off_w30, amort_steps, tmd_steps, tmd_ops_w10)) = extra {
        s.push_str(&format!(
            ",\"k_batch\":{},\"t_adv\":{},\"mean_offline_steps\":{:.4},\"mean_offline_ops_w10\":{:.4},\"mean_offline_ops_w30\":{:.4},\"amortized_steps_k16\":{:.4},\"amortized_c_k16\":{:.6},\"tmd_prod_steps\":{:.6},\"tmd_prod_ops_w10\":{:.6}",
            K_BATCH,
            curve.advice_t_adv,
            off_steps,
            off_w10,
            off_w30,
            amort_steps,
            amort_steps / sqrt_r,
            tmd_steps,
            tmd_ops_w10
        ));
    }
    s.push('}');
    s
}

fn run_stream(
    curve: &Curve,
    stream: &str,
    sec_seed: u64,
    sol_seed: u64,
    n: usize,
) -> (Vec<String>, f64, f64, bool) {
    let mut rng = Rng::new(sec_seed ^ (curve.p.wrapping_mul(0x9e37)));
    let secrets: Vec<u64> = (0..n).map(|_| rng.secret_nonzero(curve.r)).collect();
    let targets: Vec<_> = secrets
        .iter()
        .map(|&x| curve.mul_scalar(x, curve.g))
        .collect();
    let sqrt_r = (curve.r as f64).sqrt();
    let mut rows = Vec::new();
    let grumpy_c;
    let advice_tmd_ops;
    let mut all_ok = true;

    // 1. plain_dp_rho
    {
        let mut steps = Vec::with_capacity(n);
        let mut w10 = Vec::with_capacity(n);
        let mut w30 = Vec::with_capacity(n);
        let mut peaks = Vec::with_capacity(n);
        let mut restarts = Vec::with_capacity(n);
        let mut ok = 0usize;
        for (i, (&x, &q)) in secrets.iter().zip(targets.iter()).enumerate() {
            let res = solve_plain_dp_rho(curve, q, sol_seed.wrapping_add(1_000_000 + i as u64));
            if res.verified && res.x == x {
                ok += 1;
            }
            steps.push(res.steps as f64);
            w10.push(res.cost.ops(10) as f64);
            w30.push(res.cost.ops(30) as f64);
            peaks.push(res.peak_entries);
            restarts.push(res.restarts as f64);
        }
        if ok != n {
            all_ok = false;
        }
        let st = summarize(n, ok, &steps, &w10, &w30, &peaks, &restarts);
        rows.push(emit_cell_json(curve, stream, "plain_dp_rho", &st, None));
    }

    // 2. best_of_2_shared_pm_w16
    {
        let mut steps = Vec::with_capacity(n);
        let mut w10 = Vec::with_capacity(n);
        let mut w30 = Vec::with_capacity(n);
        let mut peaks = Vec::with_capacity(n);
        let mut restarts = Vec::with_capacity(n);
        let mut ok = 0usize;
        for (i, (&x, &q)) in secrets.iter().zip(targets.iter()).enumerate() {
            let res =
                solve_best_of_2_shared_pm_w16(curve, q, sol_seed.wrapping_add(2_000_000 + i as u64));
            if res.verified && res.x == x {
                ok += 1;
            }
            steps.push(res.steps as f64);
            w10.push(res.cost.ops(10) as f64);
            w30.push(res.cost.ops(30) as f64);
            peaks.push(res.peak_entries);
            restarts.push(res.restarts as f64);
        }
        if ok != n {
            all_ok = false;
        }
        let st = summarize(n, ok, &steps, &w10, &w30, &peaks, &restarts);
        rows.push(emit_cell_json(
            curve,
            stream,
            "best_of_2_shared_pm_w16",
            &st,
            None,
        ));
    }

    // 3. grumpy_store_all
    {
        let mut steps = Vec::with_capacity(n);
        let mut w10 = Vec::with_capacity(n);
        let mut w30 = Vec::with_capacity(n);
        let mut peaks = Vec::with_capacity(n);
        let mut restarts = Vec::with_capacity(n);
        let mut ok = 0usize;
        for (i, (&x, &q)) in secrets.iter().zip(targets.iter()).enumerate() {
            let res = solve_grumpy_store_all(curve, q, sol_seed.wrapping_add(3_000_000 + i as u64));
            if res.verified && res.x == x {
                ok += 1;
            }
            steps.push(res.steps as f64);
            w10.push(res.cost.ops(10) as f64);
            w30.push(res.cost.ops(30) as f64);
            peaks.push(res.peak_entries);
            restarts.push(res.restarts as f64);
        }
        if ok != n {
            all_ok = false;
        }
        let st = summarize(n, ok, &steps, &w10, &w30, &peaks, &restarts);
        grumpy_c = st.mean_steps / sqrt_r;
        rows.push(emit_cell_json(curve, stream, "grumpy_store_all", &st, None));
    }

    // 4. advice_table_bl (K = 16 multi-target batches)
    {
        let mut steps = Vec::with_capacity(n);
        let mut w10 = Vec::with_capacity(n);
        let mut w30 = Vec::with_capacity(n);
        let mut peaks = Vec::with_capacity(n);
        let mut restarts = Vec::with_capacity(n);
        let mut off_steps_all = Vec::new();
        let mut off_w10_all = Vec::new();
        let mut off_w30_all = Vec::new();
        let mut ok = 0usize;

        let n_batches = n.div_ceil(K_BATCH);
        for b in 0..n_batches {
            let adv = AdviceTable::build(
                curve,
                sol_seed.wrapping_add(4_000_000 + (b as u64) * 1000 + curve.p),
            );
            off_steps_all.push(adv.offline_steps as f64);
            off_w10_all.push(adv.offline_cost.ops(10) as f64);
            off_w30_all.push(adv.offline_cost.ops(30) as f64);
            let start = b * K_BATCH;
            let end = (start + K_BATCH).min(n);
            for i in start..end {
                let res = adv.solve_online(
                    curve,
                    targets[i],
                    sol_seed.wrapping_add(5_000_000 + i as u64),
                );
                if res.verified && res.x == secrets[i] {
                    ok += 1;
                }
                steps.push(res.steps as f64);
                w10.push(res.cost.ops(10) as f64);
                w30.push(res.cost.ops(30) as f64);
                peaks.push(res.peak_entries);
                restarts.push(res.restarts as f64);
            }
        }
        if ok != n {
            all_ok = false;
        }
        let st = summarize(n, ok, &steps, &w10, &w30, &peaks, &restarts);
        let mean_off_steps = off_steps_all.iter().sum::<f64>() / off_steps_all.len() as f64;
        let mean_off_w10 = off_w10_all.iter().sum::<f64>() / off_w10_all.len() as f64;
        let mean_off_w30 = off_w30_all.iter().sum::<f64>() / off_w30_all.len() as f64;
        let amort_steps = mean_off_steps / K_BATCH as f64 + st.mean_steps;
        let sqrt_t = st.mean_peak_entries.sqrt();
        let tmd_steps = st.mean_steps * sqrt_t / sqrt_r;
        let tmd_ops_w10 = st.mean_ops_w10 * sqrt_t / sqrt_r;
        advice_tmd_ops = tmd_ops_w10;
        rows.push(emit_cell_json(
            curve,
            stream,
            "advice_table_bl",
            &st,
            Some((
                mean_off_steps,
                mean_off_w10,
                mean_off_w30,
                amort_steps,
                tmd_steps,
                tmd_ops_w10,
            )),
        ));
    }

    // 5. Diagnostic reference: bsgs_balanced (no negation map)
    {
        let mut steps = Vec::with_capacity(n);
        let mut w10 = Vec::with_capacity(n);
        let mut w30 = Vec::with_capacity(n);
        let mut peaks = Vec::with_capacity(n);
        let mut restarts = Vec::with_capacity(n);
        let mut ok = 0usize;
        for (&x, &q) in secrets.iter().zip(targets.iter()) {
            let res = solve_bsgs_balanced(curve, q);
            if res.verified && res.x == x {
                ok += 1;
            }
            steps.push(res.steps as f64);
            w10.push(res.cost.ops(10) as f64);
            w30.push(res.cost.ops(30) as f64);
            peaks.push(res.peak_entries);
            restarts.push(res.restarts as f64);
        }
        if ok != n {
            all_ok = false;
        }
        let st = summarize(n, ok, &steps, &w10, &w30, &peaks, &restarts);
        rows.push(emit_cell_json(curve, stream, "bsgs_balanced", &st, None));
    }

    (rows, grumpy_c, advice_tmd_ops, all_ok)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut n = DEFAULT_N;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" if i + 1 < args.len() => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--n" if i + 1 < args.len() => {
                n = args[i + 1].parse().expect("invalid --n");
                i += 2;
            }
            _ => i += 1,
        }
    }

    let t0 = Instant::now();
    let mut all_rows = Vec::new();
    let mut min_grumpy_c = f64::INFINITY;
    let mut min_advice_tmd_ops = f64::INFINITY;
    let mut all_ok = true;

    for curve in &CURVES {
        let (rows_a, gc_a, tmd_a, ok_a) = run_stream(curve, "A", 2026122201, 2026122202, n);
        all_rows.extend(rows_a);
        min_grumpy_c = min_grumpy_c.min(gc_a);
        min_advice_tmd_ops = min_advice_tmd_ops.min(tmd_a);
        all_ok &= ok_a;

        let (rows_aa, gc_aa, tmd_aa, ok_aa) = run_stream(curve, "AA", 2026122203, 2026122204, n);
        all_rows.extend(rows_aa);
        min_grumpy_c = min_grumpy_c.min(gc_aa);
        min_advice_tmd_ops = min_advice_tmd_ops.min(tmd_aa);
        all_ok &= ok_aa;
    }

    let elapsed_ms = t0.elapsed().as_millis();
    let falsifier_grumpy = min_grumpy_c < 0.80;
    let falsifier_advice = min_advice_tmd_ops < 0.50;
    let falsifier_triggered = falsifier_grumpy || falsifier_advice;

    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"experiment\": \"RHO-ADVICE-AND-GRUMPY-20261222\",\n");
    json.push_str(&format!("  \"n_solves_per_cell\": {},\n", n));
    json.push_str(&format!("  \"k_batch_advice\": {},\n", K_BATCH));
    json.push_str(&format!("  \"elapsed_ms\": {},\n", elapsed_ms));
    json.push_str(&format!("  \"all_exact_verified\": {},\n", all_ok));
    json.push_str(&format!("  \"min_grumpy_c\": {:.6},\n", min_grumpy_c));
    json.push_str(&format!(
        "  \"min_advice_tmd_ops_w10\": {:.6},\n",
        min_advice_tmd_ops
    ));
    json.push_str(&format!(
        "  \"falsifier_grumpy_lt_0_80\": {},\n",
        falsifier_grumpy
    ));
    json.push_str(&format!(
        "  \"falsifier_advice_lt_0_50\": {},\n",
        falsifier_advice
    ));
    json.push_str(&format!(
        "  \"falsifier_triggered\": {},\n",
        falsifier_triggered
    ));
    json.push_str("  \"rows\": [\n");
    for (idx, row) in all_rows.iter().enumerate() {
        json.push_str(row);
        if idx + 1 < all_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ]\n}\n");

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("write json");
        eprintln!(
            "wrote {} ({} rows, {} ms, all_ok={}, falsifier={})",
            path,
            all_rows.len(),
            elapsed_ms,
            all_ok,
            falsifier_triggered
        );
    } else {
        print!("{}", json);
    }

    if !all_ok {
        std::process::exit(1);
    }
}
