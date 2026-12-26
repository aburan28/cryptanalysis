#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::thread;
use std::time::Instant;

use mahalanobis_veronese_minors::fp_ec::{
    generate_prime_order_instance, CurveInstance, OpCounter, SplitMix64,
};
use mahalanobis_veronese_minors::rho_neg::{solve_rho_neg_w16, SolveOutcome};
use mahalanobis_veronese_minors::veronese_minors::{
    build_randmat_kernel, build_veronese_kernel, count_2minor_hits, optimal_n_prime,
    solve_minors_variant_with_n_prime, solve_randmat_variant, verify_planted_positive_controls,
    MinorsVariant, PlantedControlCheck,
};

// Frozen constants from SEEDS.json (Commit 1)
const MASTER_SEED: u64 = 0x2310_0413_2260_7098;
const DOM_INST_A: u64 = 0x4D56_4D20_2612_2301;
const DOM_INST_AP: u64 = 0x4D56_4D20_2612_2302;
const DOM_RHO_W16: u64 = 0x4D56_4D20_2612_2311;
const DOM_RHO_AA: u64 = 0x4D56_4D20_2612_2312;
const DOM_V1: u64 = 0x4D56_4D20_2612_2321;
const DOM_V2: u64 = 0x4D56_4D20_2612_2322;
const DOM_V3A: u64 = 0x4D56_4D20_2612_2323;
const DOM_V3B: u64 = 0x4D56_4D20_2612_2324;
const DOM_V4: u64 = 0x4D56_4D20_2612_2325;
const DOM_RANDMAT: u64 = 0x4D56_4D20_2612_2331;
const DOM_PLANTED: u64 = 0x4D56_4D20_2612_2332;
const DOM_INFLATED: u64 = 0x4D56_4D20_2612_2341;

const BIT_RUNGS: [u32; 6] = [12, 15, 18, 21, 24, 28];
const INST_PER_STREAM: usize = 10;
const FM_CAP: u64 = 80_000_000;
const CENSUS_KERNELS: usize = 16;
const BOOTSTRAP_ITERS: usize = 2000;

#[derive(Clone, Debug)]
struct InstanceAllResults {
    inst: CurveInstance,
    stream_idx: usize,
    n_prime: usize,
    l: usize,
    binom_2l_l: u128,
    planted: PlantedControlCheck,
    rho_w16: SolveOutcome,
    rho_aa: SolveOutcome,
    v1: SolveOutcome,
    v2: SolveOutcome,
    v3a: SolveOutcome,
    v3b: SolveOutcome,
    v4: SolveOutcome,
    randmat_v1: SolveOutcome,
    randmat_v3a: SolveOutcome,
    census_ec_hits: u64,
    census_ec_tested: u64,
    census_ec_rank_ok: u64,
    census_ec_kernels: u64,
    census_rm_hits: u64,
    census_rm_tested: u64,
    inflated_v3a: Option<SolveOutcome>,
    inflated_n_prime: Option<usize>,
}

fn median_f64(mut vals: Vec<f64>) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

fn quantile_f64(mut vals: Vec<f64>, q: f64) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_by(|a, b| a.total_cmp(b));
    let pos = q.clamp(0.0, 1.0) * ((vals.len() - 1) as f64);
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    if lo == hi {
        vals[lo]
    } else {
        let frac = pos - (lo as f64);
        vals[lo] * (1.0 - frac) + vals[hi] * frac
    }
}

fn mean_f64(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        0.0
    } else {
        vals.iter().sum::<f64>() / (vals.len() as f64)
    }
}

/// Ordinary least squares slope `dy/dx` and `R^2`.
fn ols_slope_r2(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    if xs.len() < 2 {
        return (0.0, 0.0);
    }
    let mx = mean_f64(xs);
    let my = mean_f64(ys);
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
    if sxx == 0.0 {
        return (0.0, 0.0);
    }
    let slope = sxy / sxx;
    let r2 = if syy == 0.0 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (slope, r2)
}

#[derive(Clone, Debug)]
struct ExponentFit {
    alpha: f64,
    ci95_lo: f64,
    ci95_hi: f64,
    r2: f64,
    rungs_used: Vec<u32>,
}

/// Fit `alpha = d(log2 median FM) / d(log2 median N)` with 2,000-resample bootstrap 95% CI.
fn fit_exponent_with_bootstrap(
    rungs: &[u32],
    rung_n_orders: &[Vec<f64>],
    rung_fms: &[Vec<f64>],
    seed: u64,
) -> ExponentFit {
    let mut xs = Vec::with_capacity(rungs.len());
    let mut ys = Vec::with_capacity(rungs.len());
    for i in 0..rungs.len() {
        xs.push(median_f64(rung_n_orders[i].clone()).log2());
        ys.push(median_f64(rung_fms[i].clone()).max(1.0).log2());
    }
    let (alpha, r2) = ols_slope_r2(&xs, &ys);

    let mut rng = SplitMix64::new(seed);
    let mut slopes = Vec::with_capacity(BOOTSTRAP_ITERS);
    for _ in 0..BOOTSTRAP_ITERS {
        let mut bx = Vec::with_capacity(rungs.len());
        let mut by = Vec::with_capacity(rungs.len());
        for i in 0..rungs.len() {
            let m = rung_fms[i].len();
            let mut sn = Vec::with_capacity(m);
            let mut sf = Vec::with_capacity(m);
            for _ in 0..m {
                let idx = (rng.next_u64() as usize) % m;
                sn.push(rung_n_orders[i][idx]);
                sf.push(rung_fms[i][idx]);
            }
            bx.push(median_f64(sn).log2());
            by.push(median_f64(sf).max(1.0).log2());
        }
        let (sl, _) = ols_slope_r2(&bx, &by);
        slopes.push(sl);
    }
    let ci95_lo = quantile_f64(slopes.clone(), 0.025);
    let ci95_hi = quantile_f64(slopes, 0.975);
    ExponentFit {
        alpha,
        ci95_lo,
        ci95_hi,
        r2,
        rungs_used: rungs.to_vec(),
    }
}

/// Bootstrap 95% CI for ratio of medians `median(a) / median(b)` (paired or stratified by rung).
fn bootstrap_stratified_median_ratio(
    rung_a: &[Vec<f64>],
    rung_b: &[Vec<f64>],
    seed: u64,
) -> (f64, f64, f64) {
    // Pooled geometric mean of per-rung median ratios (scale-invariant across bit-rungs!)
    let calc = |ra: &[Vec<f64>], rb: &[Vec<f64>]| -> f64 {
        let mut log_sum = 0.0;
        for i in 0..ra.len() {
            let ma = median_f64(ra[i].clone()).max(1.0);
            let mb = median_f64(rb[i].clone()).max(1.0);
            log_sum += (ma / mb).ln();
        }
        (log_sum / (ra.len() as f64)).exp()
    };
    let est = calc(rung_a, rung_b);
    let mut rng = SplitMix64::new(seed);
    let mut samples = Vec::with_capacity(BOOTSTRAP_ITERS);
    for _ in 0..BOOTSTRAP_ITERS {
        let mut ba = Vec::with_capacity(rung_a.len());
        let mut bb = Vec::with_capacity(rung_b.len());
        for i in 0..rung_a.len() {
            let m = rung_a[i].len();
            let mut sa = Vec::with_capacity(m);
            let mut sb = Vec::with_capacity(m);
            for _ in 0..m {
                let idx = (rng.next_u64() as usize) % m;
                sa.push(rung_a[i][idx]);
                sb.push(rung_b[i][idx]);
            }
            ba.push(sa);
            bb.push(sb);
        }
        samples.push(calc(&ba, &bb));
    }
    let lo = quantile_f64(samples.clone(), 0.025);
    let hi = quantile_f64(samples, 0.975);
    (est, lo, hi)
}

#[derive(Clone, Debug)]
struct ArmRungStats {
    n_total: usize,
    n_solved: usize,
    n_verified: usize,
    n_wrong: usize,
    n_censored: usize,
    median_fm_i10: f64,
    mean_fm_i10: f64,
    q25_fm_i10: f64,
    q75_fm_i10: f64,
    median_fm_i5: f64,
    median_fm_i40: f64,
    median_kernels: f64,
    mean_kernels: f64,
    max_kernels: u64,
    median_det_checks: f64,
    median_curve_ops: f64,
    median_muls: f64,
    median_sqrs: f64,
    median_invs: f64,
    median_schur_steps: f64,
    median_sig_hashes: f64,
}

fn summarize_outcomes(outcomes: &[SolveOutcome]) -> ArmRungStats {
    let n_total = outcomes.len();
    let n_solved = outcomes.iter().filter(|o| o.solved).count();
    let n_verified = outcomes.iter().filter(|o| o.solved && o.verified).count();
    let n_wrong = outcomes.iter().filter(|o| o.solved && !o.verified).count();
    let n_censored = outcomes.iter().filter(|o| o.censored).count();

    let fm10: Vec<f64> = outcomes.iter().map(|o| o.ops.fm_at(10) as f64).collect();
    let fm5: Vec<f64> = outcomes.iter().map(|o| o.ops.fm_at(5) as f64).collect();
    let fm40: Vec<f64> = outcomes.iter().map(|o| o.ops.fm_at(40) as f64).collect();
    let kerns: Vec<f64> = outcomes
        .iter()
        .map(|o| o.ops.kernels_built as f64)
        .collect();
    let max_kernels = outcomes
        .iter()
        .map(|o| o.ops.kernels_built)
        .max()
        .unwrap_or(0);
    let dets: Vec<f64> = outcomes.iter().map(|o| o.ops.det_checks as f64).collect();
    let cops: Vec<f64> = outcomes.iter().map(|o| o.ops.curve_ops as f64).collect();
    let muls: Vec<f64> = outcomes.iter().map(|o| o.ops.muls as f64).collect();
    let sqrs: Vec<f64> = outcomes.iter().map(|o| o.ops.sqrs as f64).collect();
    let invs: Vec<f64> = outcomes.iter().map(|o| o.ops.invs as f64).collect();
    let schur: Vec<f64> = outcomes.iter().map(|o| o.ops.schur_steps as f64).collect();
    let sigh: Vec<f64> = outcomes
        .iter()
        .map(|o| o.ops.signature_hashes as f64)
        .collect();

    ArmRungStats {
        n_total,
        n_solved,
        n_verified,
        n_wrong,
        n_censored,
        median_fm_i10: median_f64(fm10.clone()),
        mean_fm_i10: mean_f64(&fm10),
        q25_fm_i10: quantile_f64(fm10.clone(), 0.25),
        q75_fm_i10: quantile_f64(fm10, 0.75),
        median_fm_i5: median_f64(fm5),
        median_fm_i40: median_f64(fm40),
        median_kernels: median_f64(kerns.clone()),
        mean_kernels: mean_f64(&kerns),
        max_kernels,
        median_det_checks: median_f64(dets),
        median_curve_ops: median_f64(cops),
        median_muls: median_f64(muls),
        median_sqrs: median_f64(sqrs),
        median_invs: median_f64(invs),
        median_schur_steps: median_f64(schur),
        median_sig_hashes: median_f64(sigh),
    }
}

fn eval_single_instance(inst: CurveInstance, stream_idx: usize) -> InstanceAllResults {
    let bits = inst.bits;
    let idx = inst.inst_idx as u64;
    let s_u64 = stream_idx as u64;
    let (n_prime, l, binom_2l_l) = optimal_n_prime(inst.n_order);

    // 1. Planted positive control (2-dev direct, 2-dev Jacobi inv, 3-dev direct, 3-dev Jacobi inv)
    let mut rng_pl = SplitMix64::from_domain(MASTER_SEED, DOM_PLANTED, s_u64, bits, idx);
    let planted = verify_planted_positive_controls(
        &inst.curve,
        inst.n_order,
        inst.p_gen,
        inst.q_target,
        inst.k_planted,
        n_prime,
        &mut rng_pl,
    );

    // 2. Matched negation Pollard rho (w=16) & A/A control
    let mut rng_rho = SplitMix64::from_domain(MASTER_SEED, DOM_RHO_W16, s_u64, bits, idx);
    let rho_w16 = solve_rho_neg_w16(
        &inst.curve,
        inst.n_order,
        inst.p_gen,
        inst.q_target,
        &mut rng_rho,
        FM_CAP,
    );
    let mut rng_aa = SplitMix64::from_domain(MASTER_SEED, DOM_RHO_AA, s_u64, bits, idx);
    let rho_aa = solve_rho_neg_w16(
        &inst.curve,
        inst.n_order,
        inst.p_gen,
        inst.q_target,
        &mut rng_aa,
        FM_CAP,
    );

    // 3. Minors variants V1, V2, V3a, V3b, V4
    let mut rng_v1 = SplitMix64::from_domain(MASTER_SEED, DOM_V1, s_u64, bits, idx);
    let (v1, _) = solve_minors_variant_with_n_prime(
        MinorsVariant::V1All2Minors,
        &inst.curve,
        inst.n_order,
        inst.p_gen,
        inst.q_target,
        n_prime,
        &mut rng_v1,
        FM_CAP,
    );

    let mut rng_v2 = SplitMix64::from_domain(MASTER_SEED, DOM_V2, s_u64, bits, idx);
    let (v2, _) = solve_minors_variant_with_n_prime(
        MinorsVariant::V2GescSchur,
        &inst.curve,
        inst.n_order,
        inst.p_gen,
        inst.q_target,
        n_prime,
        &mut rng_v2,
        FM_CAP,
    );

    let mut rng_v3a = SplitMix64::from_domain(MASTER_SEED, DOM_V3A, s_u64, bits, idx);
    let (v3a, _) = solve_minors_variant_with_n_prime(
        MinorsVariant::V3aApm2,
        &inst.curve,
        inst.n_order,
        inst.p_gen,
        inst.q_target,
        n_prime,
        &mut rng_v3a,
        FM_CAP,
    );

    let mut rng_v3b = SplitMix64::from_domain(MASTER_SEED, DOM_V3B, s_u64, bits, idx);
    let (v3b, _) = solve_minors_variant_with_n_prime(
        MinorsVariant::V3bApm3,
        &inst.curve,
        inst.n_order,
        inst.p_gen,
        inst.q_target,
        n_prime,
        &mut rng_v3b,
        FM_CAP,
    );

    let mut rng_v4 = SplitMix64::from_domain(MASTER_SEED, DOM_V4, s_u64, bits, idx);
    let (v4, _) = solve_minors_variant_with_n_prime(
        MinorsVariant::V4GdDefect,
        &inst.curve,
        inst.n_order,
        inst.p_gen,
        inst.q_target,
        n_prime,
        &mut rng_v4,
        FM_CAP,
    );

    // 4. Structure-free GL_l(F_p) random-matrix negative controls (V1 & V3a races)
    let mut rng_rm_v1 =
        SplitMix64::from_domain(MASTER_SEED, DOM_RANDMAT ^ 0x101, s_u64, bits, idx);
    let randmat_v1 = solve_randmat_variant(
        MinorsVariant::V1All2Minors,
        &inst.curve.fp,
        bits,
        n_prime,
        &mut rng_rm_v1,
        FM_CAP,
    );

    let mut rng_rm_v3a =
        SplitMix64::from_domain(MASTER_SEED, DOM_RANDMAT ^ 0x202, s_u64, bits, idx);
    let randmat_v3a = solve_randmat_variant(
        MinorsVariant::V3aApm2,
        &inst.curve.fp,
        bits,
        n_prime,
        &mut rng_rm_v3a,
        FM_CAP,
    );

    // 5. Matched 16-kernel zero-minor density census (elliptic vs GL_l(F_p) random matrices)
    let mut rng_cen_ec =
        SplitMix64::from_domain(MASTER_SEED, DOM_RANDMAT ^ 0x303, s_u64, bits, idx);
    let mut rng_cen_rm =
        SplitMix64::from_domain(MASTER_SEED, DOM_RANDMAT ^ 0x404, s_u64, bits, idx);
    let mut census_ec_hits = 0u64;
    let mut census_ec_tested = 0u64;
    let mut census_ec_rank_ok = 0u64;
    let mut census_ec_kernels = 0u64;
    let mut census_rm_hits = 0u64;
    let mut census_rm_tested = 0u64;

    let mut dummy_ctr = OpCounter::default();
    let mut built_ec = 0usize;
    let mut attempts = 0usize;
    while built_ec < CENSUS_KERNELS && attempts < CENSUS_KERNELS * 4 {
        attempts += 1;
        if let Some(kd) = build_veronese_kernel(
            &inst.curve,
            inst.n_order,
            inst.p_gen,
            inst.q_target,
            n_prime,
            &mut rng_cen_ec,
            &mut dummy_ctr,
            None,
        ) {
            if kd.direct_hit_k.is_some() {
                continue;
            }
            census_ec_kernels += 1;
            if kd.veronese_rank == l {
                census_ec_rank_ok += 1;
            }
            let (h, t) = count_2minor_hits(&kd.a_mat, l, &inst.curve.fp);
            census_ec_hits += h;
            census_ec_tested += t;
            built_ec += 1;
        }
    }
    for _ in 0..CENSUS_KERNELS {
        let kd = build_randmat_kernel(&inst.curve.fp, n_prime, bits, &mut rng_cen_rm, &mut dummy_ctr);
        let (h, t) = count_2minor_hits(&kd.a_mat, l, &inst.curve.fp);
        census_rm_hits += h;
        census_rm_tested += t;
    }

    // 6. Paper-3 Inflated-n' diagnostic (12b, 15b, 18b: n'_infl = n' + 2 on V3a_apm_2)
    let (inflated_v3a, inflated_n_prime) = if matches!(bits, 12 | 15 | 18) {
        let n_infl = n_prime + 2;
        let mut rng_inf = SplitMix64::from_domain(MASTER_SEED, DOM_INFLATED, s_u64, bits, idx);
        let (out_inf, _) = solve_minors_variant_with_n_prime(
            MinorsVariant::V3aApm2,
            &inst.curve,
            inst.n_order,
            inst.p_gen,
            inst.q_target,
            n_infl,
            &mut rng_inf,
            FM_CAP,
        );
        (Some(out_inf), Some(n_infl))
    } else {
        (None, None)
    };

    InstanceAllResults {
        inst,
        stream_idx,
        n_prime,
        l,
        binom_2l_l,
        planted,
        rho_w16,
        rho_aa,
        v1,
        v2,
        v3a,
        v3b,
        v4,
        randmat_v1,
        randmat_v3a,
        census_ec_hits,
        census_ec_tested,
        census_ec_rank_ok,
        census_ec_kernels,
        census_rm_hits,
        census_rm_tested,
        inflated_v3a,
        inflated_n_prime,
    }
}

fn outcome_for_arm(r: &InstanceAllResults, arm: &str) -> SolveOutcome {
    match arm {
        "rho_neg_w16" => r.rho_w16,
        "rho_neg_aa" => r.rho_aa,
        "V1_all_2_minors" => r.v1,
        "V2_gesc_schur" => r.v2,
        "V3a_apm_2" => r.v3a,
        "V3b_apm_3" => r.v3b,
        "V4_gd_defect" => r.v4,
        "randmat_V1" => r.randmat_v1,
        "randmat_V3a" => r.randmat_v3a,
        _ => panic!("unknown arm {arm}"),
    }
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn fmt_u32_vec(v: &[u32]) -> String {
    let parts: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from(
        "research/prime_field_mahalanobis_veronese_minors_20261223/results/measurements.json",
    );
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();

    // Generate all 120 deterministic certified prime-order curve instances (6 rungs x 2 streams x 10)
    let mut jobs: Vec<(CurveInstance, usize)> = Vec::with_capacity(120);
    for &bits in &BIT_RUNGS {
        for (stream_idx, &(stream_name, dom)) in
            [("A", DOM_INST_A), ("A_prime", DOM_INST_AP)].iter().enumerate()
        {
            for inst_idx in 0..INST_PER_STREAM {
                let mut rng = SplitMix64::from_domain(
                    MASTER_SEED,
                    dom,
                    stream_idx as u64,
                    bits,
                    inst_idx as u64,
                );
                let inst = generate_prime_order_instance(bits, stream_name, inst_idx, &mut rng);
                jobs.push((inst, stream_idx));
            }
        }
    }

    // Parallel deterministic evaluation via zero-dep std::thread::scope
    let n_threads = thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(8)
        .min(32);
    let chunk_size = jobs.len().div_ceil(n_threads);
    let mut results_slots: Vec<Option<InstanceAllResults>> = vec![None; jobs.len()];

    thread::scope(|s| {
        let mut handles = Vec::new();
        for (chunk_idx, chunk) in jobs.chunks(chunk_size).enumerate() {
            let start = chunk_idx * chunk_size;
            let owned: Vec<(CurveInstance, usize)> = chunk.to_vec();
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(owned.len());
                for (offset, (inst, sidx)) in owned.into_iter().enumerate() {
                    local.push((start + offset, eval_single_instance(inst, sidx)));
                }
                local
            }));
        }
        for h in handles {
            for (slot, res) in h.join().expect("worker thread panicked") {
                results_slots[slot] = Some(res);
            }
        }
    });

    let all_res: Vec<InstanceAllResults> =
        results_slots.into_iter().map(|o| o.unwrap()).collect();
    let elapsed_s = t0.elapsed().as_secs_f64();

    // Aggregate planted positive controls
    let mut pl_rank_ok = 0usize;
    let mut pl_d2_dir = 0usize;
    let mut pl_d2_inv = 0usize;
    let mut pl_d3_dir = 0usize;
    let mut pl_d3_inv = 0usize;
    let mut pl_one_kern = 0usize;
    for r in &all_res {
        if r.planted.rank_eq_l {
            pl_rank_ok += 1;
        }
        if r.planted.dev2_direct_ok {
            pl_d2_dir += 1;
        }
        if r.planted.dev2_jacobi_inv_ok {
            pl_d2_inv += 1;
        }
        if r.planted.dev3_direct_ok {
            pl_d3_dir += 1;
        }
        if r.planted.dev3_jacobi_inv_ok {
            pl_d3_inv += 1;
        }
        if r.planted.all_one_kernel_no_direct_shortcut {
            pl_one_kern += 1;
        }
    }
    let planted_rate = ((pl_d2_dir + pl_d2_inv + pl_d3_dir + pl_d3_inv) as f64) / 480.0;

    let arms = [
        "rho_neg_w16",
        "rho_neg_aa",
        "V1_all_2_minors",
        "V2_gesc_schur",
        "V3a_apm_2",
        "V3b_apm_3",
        "V4_gd_defect",
        "randmat_V1",
        "randmat_V3a",
    ];
    let minors_arms = [
        "V1_all_2_minors",
        "V2_gesc_schur",
        "V3a_apm_2",
        "V3b_apm_3",
        "V4_gd_defect",
    ];

    // Wrong answers across all real-curve solver arms + inflated diagnostic
    let mut total_wrong_answers = 0usize;
    for r in &all_res {
        for arm in [
            "rho_neg_w16",
            "rho_neg_aa",
            "V1_all_2_minors",
            "V2_gesc_schur",
            "V3a_apm_2",
            "V3b_apm_3",
            "V4_gd_defect",
        ] {
            let o = outcome_for_arm(r, arm);
            if o.solved && !o.verified {
                total_wrong_answers += 1;
            }
        }
        if let Some(o) = r.inflated_v3a {
            if o.solved && !o.verified {
                total_wrong_answers += 1;
            }
        }
    }

    // Per-rung stats per arm
    let mut rung_arm_stats: Vec<(u32, String, ArmRungStats)> = Vec::new();
    let mut rho_med_i10 = [0.0f64; 6];
    let mut rho_med_i5 = [0.0f64; 6];
    let mut rho_med_i40 = [0.0f64; 6];

    for (ri, &bits) in BIT_RUNGS.iter().enumerate() {
        let slice: Vec<&InstanceAllResults> =
            all_res.iter().filter(|r| r.inst.bits == bits).collect();
        for &arm in &arms {
            let outs: Vec<SolveOutcome> = slice.iter().map(|r| outcome_for_arm(r, arm)).collect();
            let st = summarize_outcomes(&outs);
            if arm == "rho_neg_w16" {
                rho_med_i10[ri] = st.median_fm_i10;
                rho_med_i5[ri] = st.median_fm_i5;
                rho_med_i40[ri] = st.median_fm_i40;
            }
            rung_arm_stats.push((bits, arm.to_string(), st));
        }
    }

    let get_stat = |bits: u32, arm: &str| -> &ArmRungStats {
        &rung_arm_stats
            .iter()
            .find(|(b, a, _)| *b == bits && a == arm)
            .unwrap()
            .2
    };

    // Compute per-rung V3_headline and minors_headline
    let mut headline_winners: Vec<(u32, String, f64, f64, f64, f64)> = Vec::new(); // (bits, winner, med_i10, ratio_i10, ratio_i5, ratio_i40)
    let mut v3_headline_rows: Vec<(u32, String, f64, f64)> = Vec::new();
    for (ri, &bits) in BIT_RUNGS.iter().enumerate() {
        let s3a = get_stat(bits, "V3a_apm_2");
        let s3b = get_stat(bits, "V3b_apm_3");
        if s3a.median_fm_i10 <= s3b.median_fm_i10 {
            v3_headline_rows.push((
                bits,
                "V3a_apm_2".to_string(),
                s3a.median_fm_i10,
                s3a.median_fm_i10 / rho_med_i10[ri],
            ));
        } else {
            v3_headline_rows.push((
                bits,
                "V3b_apm_3".to_string(),
                s3b.median_fm_i10,
                s3b.median_fm_i10 / rho_med_i10[ri],
            ));
        }

        let mut best_arm = minors_arms[0];
        let mut best_st = get_stat(bits, best_arm);
        for &m_arm in &minors_arms[1..] {
            let st = get_stat(bits, m_arm);
            if st.median_fm_i10 < best_st.median_fm_i10 {
                best_arm = m_arm;
                best_st = st;
            }
        }
        headline_winners.push((
            bits,
            best_arm.to_string(),
            best_st.median_fm_i10,
            best_st.median_fm_i10 / rho_med_i10[ri],
            best_st.median_fm_i5 / rho_med_i5[ri],
            best_st.median_fm_i40 / rho_med_i40[ri],
        ));
    }

    // Fit OLS exponents with 2,000-resample bootstrap 95% CIs over rungs with >= 80% (16/20) uncensored
    let fit_arm = |arm: &str, inv_weight: u64, seed: u64| -> ExponentFit {
        let mut fit_rungs = Vec::new();
        let mut fit_ns = Vec::new();
        let mut fit_fms = Vec::new();
        for &bits in &BIT_RUNGS {
            let st = get_stat(bits, arm);
            if st.n_total - st.n_censored >= 16 {
                let slice: Vec<&InstanceAllResults> =
                    all_res.iter().filter(|r| r.inst.bits == bits).collect();
                fit_rungs.push(bits);
                fit_ns.push(slice.iter().map(|r| r.inst.n_order as f64).collect());
                fit_fms.push(
                    slice
                        .iter()
                        .map(|r| outcome_for_arm(r, arm).ops.fm_at(inv_weight) as f64)
                        .collect(),
                );
            }
        }
        fit_exponent_with_bootstrap(&fit_rungs, &fit_ns, &fit_fms, seed)
    };

    let fit_rho_w16 = fit_arm("rho_neg_w16", 10, 0xB001);
    let fit_rho_aa = fit_arm("rho_neg_aa", 10, 0xB002);
    let fit_v1 = fit_arm("V1_all_2_minors", 10, 0xB003);
    let fit_v2 = fit_arm("V2_gesc_schur", 10, 0xB004);
    let fit_v3a = fit_arm("V3a_apm_2", 10, 0xB005);
    let fit_v3b = fit_arm("V3b_apm_3", 10, 0xB006);
    let fit_v4 = fit_arm("V4_gd_defect", 10, 0xB007);

    // Headline min-median exponent across rungs where the winning minors variant has >= 16/20 uncensored
    let fit_headline_at = |inv_weight: u64, seed: u64| -> ExponentFit {
        let mut fit_rungs = Vec::new();
        let mut fit_ns = Vec::new();
        let mut fit_fms = Vec::new();
        for (ri, &bits) in BIT_RUNGS.iter().enumerate() {
            let win_arm = &headline_winners[ri].1;
            let st = get_stat(bits, win_arm);
            if st.n_total - st.n_censored >= 16 {
                let slice: Vec<&InstanceAllResults> =
                    all_res.iter().filter(|r| r.inst.bits == bits).collect();
                fit_rungs.push(bits);
                fit_ns.push(slice.iter().map(|r| r.inst.n_order as f64).collect());
                fit_fms.push(
                    slice
                        .iter()
                        .map(|r| outcome_for_arm(r, win_arm).ops.fm_at(inv_weight) as f64)
                        .collect(),
                );
            }
        }
        fit_exponent_with_bootstrap(&fit_rungs, &fit_ns, &fit_fms, seed)
    };
    let fit_headline_i10 = fit_headline_at(10, 0xB010);
    let fit_headline_i5 = fit_headline_at(5, 0xB011);
    let fit_headline_i40 = fit_headline_at(40, 0xB012);

    // V3_headline fit
    let fit_v3_headline = {
        let mut fit_rungs = Vec::new();
        let mut fit_ns = Vec::new();
        let mut fit_fms = Vec::new();
        for (ri, &bits) in BIT_RUNGS.iter().enumerate() {
            let win_arm = &v3_headline_rows[ri].1;
            let st = get_stat(bits, win_arm);
            if st.n_total - st.n_censored >= 16 {
                let slice: Vec<&InstanceAllResults> =
                    all_res.iter().filter(|r| r.inst.bits == bits).collect();
                fit_rungs.push(bits);
                fit_ns.push(slice.iter().map(|r| r.inst.n_order as f64).collect());
                fit_fms.push(
                    slice
                        .iter()
                        .map(|r| outcome_for_arm(r, win_arm).ops.fm_at(10) as f64)
                        .collect(),
                );
            }
        }
        fit_exponent_with_bootstrap(&fit_rungs, &fit_ns, &fit_fms, 0xB013)
    };

    // A/A ratio: rho_neg_w16 / rho_neg_aa across all 6 rungs (120 instances)
    let (aa_ratio, aa_lo, aa_hi) = {
        let mut ra = Vec::new();
        let mut rb = Vec::new();
        for &bits in &BIT_RUNGS {
            let slice: Vec<&InstanceAllResults> =
                all_res.iter().filter(|r| r.inst.bits == bits).collect();
            ra.push(slice.iter().map(|r| r.rho_w16.ops.fm() as f64).collect());
            rb.push(slice.iter().map(|r| r.rho_aa.ops.fm() as f64).collect());
        }
        bootstrap_stratified_median_ratio(&ra, &rb, 0xC001)
    };

    // C-structure ratio: elliptic / randmat over uncensored rungs (>= 16/20 uncensored in BOTH)
    let calc_c_struct = |ec_arm: &str, rm_arm: &str, seed: u64| -> (f64, f64, f64, Vec<u32>) {
        let mut ra = Vec::new();
        let mut rb = Vec::new();
        let mut used = Vec::new();
        for &bits in &BIT_RUNGS {
            let st_e = get_stat(bits, ec_arm);
            let st_r = get_stat(bits, rm_arm);
            if st_e.n_total - st_e.n_censored >= 16 && st_r.n_total - st_r.n_censored >= 16 {
                let slice: Vec<&InstanceAllResults> =
                    all_res.iter().filter(|r| r.inst.bits == bits).collect();
                used.push(bits);
                ra.push(
                    slice
                        .iter()
                        .map(|r| outcome_for_arm(r, ec_arm).ops.fm() as f64)
                        .collect(),
                );
                rb.push(
                    slice
                        .iter()
                        .map(|r| outcome_for_arm(r, rm_arm).ops.fm() as f64)
                        .collect(),
                );
            }
        }
        let (est, lo, hi) = bootstrap_stratified_median_ratio(&ra, &rb, seed);
        (est, lo, hi, used)
    };
    let (cs_v1, cs_v1_lo, cs_v1_hi, cs_v1_rungs) =
        calc_c_struct("V1_all_2_minors", "randmat_V1", 0xC002);
    let (cs_v3a, cs_v3a_lo, cs_v3a_hi, cs_v3a_rungs) =
        calc_c_struct("V3a_apm_2", "randmat_V3a", 0xC003);

    // Pooled C-structure across both V1 and V3a uncensored strata
    let (cs_pool, cs_pool_lo, cs_pool_hi) = {
        let mut ra = Vec::new();
        let mut rb = Vec::new();
        for &(ec_arm, rm_arm) in &[("V1_all_2_minors", "randmat_V1"), ("V3a_apm_2", "randmat_V3a")] {
            for &bits in &BIT_RUNGS {
                let st_e = get_stat(bits, ec_arm);
                let st_r = get_stat(bits, rm_arm);
                if st_e.n_total - st_e.n_censored >= 16 && st_r.n_total - st_r.n_censored >= 16 {
                    let slice: Vec<&InstanceAllResults> =
                        all_res.iter().filter(|r| r.inst.bits == bits).collect();
                    ra.push(
                        slice
                            .iter()
                            .map(|r| outcome_for_arm(r, ec_arm).ops.fm() as f64)
                            .collect(),
                    );
                    rb.push(
                        slice
                            .iter()
                            .map(|r| outcome_for_arm(r, rm_arm).ops.fm() as f64)
                            .collect(),
                    );
                }
            }
        }
        bootstrap_stratified_median_ratio(&ra, &rb, 0xC004)
    };

    // Decision gate checks
    let min_rung_headline_over_rho = headline_winners
        .iter()
        .map(|x| x.3)
        .fold(f64::INFINITY, f64::min);
    let ratio_21b = headline_winners
        .iter()
        .find(|x| x.0 == 21)
        .map(|x| x.3)
        .unwrap_or(0.0);
    let ratio_28b = headline_winners
        .iter()
        .find(|x| x.0 == 28)
        .map(|x| x.3)
        .unwrap_or(0.0);
    let rho_aa_ci_contains_1 = aa_lo <= 1.0 && aa_hi >= 1.0 && (0.75..=1.33).contains(&aa_ratio);
    let c_struct_no_saving = cs_pool >= 0.80 && cs_pool_lo <= 1.0 && cs_pool_hi >= 1.0;

    let any_sub_rho = [
        &fit_v1, &fit_v2, &fit_v3a, &fit_v3b, &fit_v4,
    ]
    .iter()
    .any(|f| f.rungs_used.len() >= 3 && f.ci95_hi < 0.50)
        || headline_winners.iter().any(|x| x.0 >= 21 && x.3 < 1.0);

    let verdict = if planted_rate < 1.0 || total_wrong_answers > 0 || !rho_aa_ci_contains_1 {
        "INVALID"
    } else if any_sub_rho {
        "SUB-RHO-CANDIDATE-REOPEN"
    } else if fit_headline_i10.ci95_lo > 0.50
        && min_rung_headline_over_rho > 1.0
        && c_struct_no_saving
    {
        "ALL-MINORS-VARIANTS-OBSTRUCTED-LINEAR-SUBSET-BARRIER-CONFIRMED"
    } else {
        "INCONCLUSIVE"
    };

    // Emit clean deterministic JSON
    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"MAHALANOBIS-VERONESE-MINORS-20261223\",\n");
    json.push_str("  \"atlas_lead\": \"LEAD-EXO-minors-guess-and-determine\",\n");
    json.push_str("  \"master_seed_hex\": \"0x2310041322607098\",\n");
    json.push_str(&format!("  \"fm_cap_per_row\": {FM_CAP},\n"));
    json.push_str("  \"fm_weights_headline\": {\"mul\": 1, \"sqr\": 1, \"inv\": 10},\n");
    json.push_str("  \"fm_inv_sensitivity\": [5, 10, 40],\n");
    json.push_str(&format!("  \"total_curve_instances\": {},\n", all_res.len()));
    json.push_str(&format!("  \"threads_used\": {n_threads},\n"));
    json.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(elapsed_s)));

    // Corpus summary
    json.push_str("  \"corpus_ladder\": [\n");
    for (ri, &bits) in BIT_RUNGS.iter().enumerate() {
        let slice: Vec<&InstanceAllResults> =
            all_res.iter().filter(|r| r.inst.bits == bits).collect();
        let n_prime = slice[0].n_prime;
        let l = slice[0].l;
        let m_mon = (n_prime + 2) * (n_prime + 1) / 2;
        let binom = slice[0].binom_2l_l;
        let ns: Vec<f64> = slice.iter().map(|r| r.inst.n_order as f64).collect();
        let ps: Vec<f64> = slice.iter().map(|r| r.inst.curve.fp.p as f64).collect();
        let comma = if ri + 1 < BIT_RUNGS.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {bits}, \"instances\": {}, \"n_prime\": {n_prime}, \"l\": {l}, \"m_mon\": {m_mon}, \"binom_2l_l\": {binom}, \"median_n_order\": {}, \"median_p\": {}}}{comma}\n",
            slice.len(),
            fmt_f64(median_f64(ns)),
            fmt_f64(median_f64(ps))
        ));
    }
    json.push_str("  ],\n");

    // Planted positive control
    json.push_str("  \"planted_positive_control\": {\n");
    json.push_str("    \"instances_total\": 120,\n");
    json.push_str(&format!("    \"rank_eq_l_count\": {pl_rank_ok},\n"));
    json.push_str(&format!("    \"dev2_direct_1kernel_ok\": {pl_d2_dir},\n"));
    json.push_str(&format!("    \"dev2_jacobi_inv_1kernel_ok\": {pl_d2_inv},\n"));
    json.push_str(&format!("    \"dev3_direct_1kernel_ok\": {pl_d3_dir},\n"));
    json.push_str(&format!("    \"dev3_jacobi_inv_1kernel_ok\": {pl_d3_inv},\n"));
    json.push_str(&format!("    \"no_direct_shortcut_count\": {pl_one_kern},\n"));
    json.push_str(&format!("    \"recovery_rate\": {}\n", fmt_f64(planted_rate)));
    json.push_str("  },\n");

    // Arm x Rung table
    json.push_str("  \"arm_rung_summary\": [\n");
    for (idx_row, (bits, arm, st)) in rung_arm_stats.iter().enumerate() {
        let ri = BIT_RUNGS.iter().position(|&b| b == *bits).unwrap();
        let ratio_i10 = st.median_fm_i10 / rho_med_i10[ri];
        let ratio_i5 = st.median_fm_i5 / rho_med_i5[ri];
        let ratio_i40 = st.median_fm_i40 / rho_med_i40[ri];
        let comma = if idx_row + 1 < rung_arm_stats.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {bits}, \"arm\": \"{arm}\", \"n_total\": {}, \"n_solved\": {}, \"n_verified\": {}, \"n_wrong\": {}, \"n_censored\": {}, \"median_fm_i10\": {}, \"mean_fm_i10\": {}, \"q25_fm_i10\": {}, \"q75_fm_i10\": {}, \"median_fm_i5\": {}, \"median_fm_i40\": {}, \"ratio_over_rho_i10\": {}, \"ratio_over_rho_i5\": {}, \"ratio_over_rho_i40\": {}, \"median_kernels\": {}, \"mean_kernels\": {}, \"max_kernels\": {}, \"median_det_checks\": {}, \"median_curve_ops\": {}, \"median_muls\": {}, \"median_sqrs\": {}, \"median_invs\": {}, \"median_schur_steps\": {}, \"median_sig_hashes\": {}}}{comma}\n",
            st.n_total,
            st.n_solved,
            st.n_verified,
            st.n_wrong,
            st.n_censored,
            fmt_f64(st.median_fm_i10),
            fmt_f64(st.mean_fm_i10),
            fmt_f64(st.q25_fm_i10),
            fmt_f64(st.q75_fm_i10),
            fmt_f64(st.median_fm_i5),
            fmt_f64(st.median_fm_i40),
            fmt_f64(ratio_i10),
            fmt_f64(ratio_i5),
            fmt_f64(ratio_i40),
            fmt_f64(st.median_kernels),
            fmt_f64(st.mean_kernels),
            st.max_kernels,
            fmt_f64(st.median_det_checks),
            fmt_f64(st.median_curve_ops),
            fmt_f64(st.median_muls),
            fmt_f64(st.median_sqrs),
            fmt_f64(st.median_invs),
            fmt_f64(st.median_schur_steps),
            fmt_f64(st.median_sig_hashes),
        ));
    }
    json.push_str("  ],\n");

    // Per-stream (A vs A_prime) summary for Otto A/B & replication audit
    json.push_str("  \"stream_summary\": [\n");
    let mut stream_entries = Vec::new();
    for (s_idx, s_name) in ["A", "A_prime"].iter().enumerate() {
        for &bits in &BIT_RUNGS {
            let slice: Vec<&InstanceAllResults> = all_res
                .iter()
                .filter(|r| r.inst.bits == bits && r.stream_idx == s_idx)
                .collect();
            for &arm in &arms {
                let outs: Vec<SolveOutcome> =
                    slice.iter().map(|r| outcome_for_arm(r, arm)).collect();
                let st = summarize_outcomes(&outs);
                stream_entries.push(format!(
                    "    {{\"stream\": \"{s_name}\", \"bits\": {bits}, \"arm\": \"{arm}\", \"n_solved\": {}, \"n_censored\": {}, \"median_fm_i10\": {}, \"median_kernels\": {}}}",
                    st.n_solved,
                    st.n_censored,
                    fmt_f64(st.median_fm_i10),
                    fmt_f64(st.median_kernels),
                ));
            }
        }
    }
    json.push_str(&stream_entries.join(",\n"));
    json.push_str("\n  ],\n");

    // Headline summaries per rung
    json.push_str("  \"headline_by_rung\": [\n");
    for (ri, (bits, win, med, r10, r5, r40)) in headline_winners.iter().enumerate() {
        let (_, v3w, v3med, v3rat) = &v3_headline_rows[ri];
        let comma = if ri + 1 < headline_winners.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {bits}, \"rho_median_fm_i10\": {}, \"minors_headline_arm\": \"{win}\", \"minors_headline_median_fm_i10\": {}, \"ratio_over_rho_i10\": {}, \"ratio_over_rho_i5\": {}, \"ratio_over_rho_i40\": {}, \"v3_headline_arm\": \"{v3w}\", \"v3_headline_median_fm_i10\": {}, \"v3_ratio_over_rho_i10\": {}}}{comma}\n",
            fmt_f64(rho_med_i10[ri]),
            fmt_f64(*med),
            fmt_f64(*r10),
            fmt_f64(*r5),
            fmt_f64(*r40),
            fmt_f64(*v3med),
            fmt_f64(*v3rat),
        ));
    }
    json.push_str("  ],\n");

    // Exponent fits
    let fmt_fit = |name: &str, f: &ExponentFit| -> String {
        format!(
            "    \"{name}\": {{\"alpha\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}, \"rungs_used\": {}}}",
            fmt_f64(f.alpha),
            fmt_f64(f.ci95_lo),
            fmt_f64(f.ci95_hi),
            fmt_f64(f.r2),
            fmt_u32_vec(&f.rungs_used),
        )
    };
    json.push_str("  \"scaling_exponents\": {\n");
    let fit_lines = [
        fmt_fit("rho_neg_w16", &fit_rho_w16),
        fmt_fit("rho_neg_aa", &fit_rho_aa),
        fmt_fit("V1_all_2_minors", &fit_v1),
        fmt_fit("V2_gesc_schur", &fit_v2),
        fmt_fit("V3a_apm_2", &fit_v3a),
        fmt_fit("V3b_apm_3", &fit_v3b),
        fmt_fit("V4_gd_defect", &fit_v4),
        fmt_fit("V3_headline", &fit_v3_headline),
        fmt_fit("minors_headline_i10", &fit_headline_i10),
        fmt_fit("minors_headline_i5", &fit_headline_i5),
        fmt_fit("minors_headline_i40", &fit_headline_i40),
    ];
    json.push_str(&fit_lines.join(",\n"));
    json.push_str("\n  },\n");

    // Controls: A/A, C-structure races, 16-kernel density census, inflated-n' diagnostic
    json.push_str("  \"controls\": {\n");
    json.push_str(&format!(
        "    \"rho_aa_ratio\": {{\"pooled_ratio\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"ci_contains_1\": {}}},\n",
        fmt_f64(aa_ratio),
        fmt_f64(aa_lo),
        fmt_f64(aa_hi),
        rho_aa_ci_contains_1
    ));
    json.push_str(&format!(
        "    \"c_structure_v1\": {{\"pooled_ratio\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"rungs_used\": {}}},\n",
        fmt_f64(cs_v1),
        fmt_f64(cs_v1_lo),
        fmt_f64(cs_v1_hi),
        fmt_u32_vec(&cs_v1_rungs)
    ));
    json.push_str(&format!(
        "    \"c_structure_v3a\": {{\"pooled_ratio\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"rungs_used\": {}}},\n",
        fmt_f64(cs_v3a),
        fmt_f64(cs_v3a_lo),
        fmt_f64(cs_v3a_hi),
        fmt_u32_vec(&cs_v3a_rungs)
    ));
    json.push_str(&format!(
        "    \"c_structure_pooled\": {{\"pooled_ratio\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"ci_contains_1\": {}}},\n",
        fmt_f64(cs_pool),
        fmt_f64(cs_pool_lo),
        fmt_f64(cs_pool_hi),
        cs_pool_lo <= 1.0 && cs_pool_hi >= 1.0
    ));

    // 16-kernel zero-minor density census
    json.push_str("    \"zero_minor_density_census\": [\n");
    for (ri, &bits) in BIT_RUNGS.iter().enumerate() {
        let slice: Vec<&InstanceAllResults> =
            all_res.iter().filter(|r| r.inst.bits == bits).collect();
        let ec_hits: u64 = slice.iter().map(|r| r.census_ec_hits).sum();
        let ec_tested: u64 = slice.iter().map(|r| r.census_ec_tested).sum();
        let ec_rank_ok: u64 = slice.iter().map(|r| r.census_ec_rank_ok).sum();
        let ec_kernels: u64 = slice.iter().map(|r| r.census_ec_kernels).sum();
        let rm_hits: u64 = slice.iter().map(|r| r.census_rm_hits).sum();
        let rm_tested: u64 = slice.iter().map(|r| r.census_rm_tested).sum();
        let exp_p: f64 = slice
            .iter()
            .map(|r| (r.census_ec_tested as f64) / (r.inst.curve.fp.p as f64))
            .sum();
        let exp_n: f64 = slice
            .iter()
            .map(|r| (r.census_ec_tested as f64) / (r.inst.n_order as f64))
            .sum();
        let ec_dens = (ec_hits as f64) / (ec_tested.max(1) as f64);
        let rm_dens = (rm_hits as f64) / (rm_tested.max(1) as f64);
        let dens_ratio = if rm_hits > 0 { ec_dens / rm_dens } else { 0.0 };
        let comma = if ri + 1 < BIT_RUNGS.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"bits\": {bits}, \"ec_kernels\": {ec_kernels}, \"ec_rank_eq_l\": {ec_rank_ok}, \"ec_hits\": {ec_hits}, \"ec_tested\": {ec_tested}, \"rm_hits\": {rm_hits}, \"rm_tested\": {rm_tested}, \"expected_hits_over_p\": {}, \"expected_hits_over_n\": {}, \"ec_density\": {:.10e}, \"rm_density\": {:.10e}, \"density_ratio_ec_over_rm\": {}}}{comma}\n",
            fmt_f64(exp_p),
            fmt_f64(exp_n),
            ec_dens,
            rm_dens,
            fmt_f64(dens_ratio)
        ));
    }
    json.push_str("    ],\n");

    // Inflated-n' diagnostic (12b, 15b, 18b)
    json.push_str("    \"inflated_n_prime_diagnostic\": [\n");
    for (idx_d, &bits) in [12u32, 15, 18].iter().enumerate() {
        let slice: Vec<&InstanceAllResults> =
            all_res.iter().filter(|r| r.inst.bits == bits).collect();
        let n_min = slice[0].n_prime;
        let n_infl = slice[0].inflated_n_prime.unwrap();
        let base_st = get_stat(bits, "V3a_apm_2");
        let inf_outs: Vec<SolveOutcome> = slice.iter().map(|r| r.inflated_v3a.unwrap()).collect();
        let inf_st = summarize_outcomes(&inf_outs);
        let fm_ratio = inf_st.median_fm_i10 / base_st.median_fm_i10.max(1.0);
        let comma = if idx_d + 1 < 3 { "," } else { "" };
        json.push_str(&format!(
            "      {{\"bits\": {bits}, \"n_prime_min\": {n_min}, \"l_min\": {}, \"n_prime_infl\": {n_infl}, \"l_infl\": {}, \"n_solved_infl\": {}, \"n_censored_infl\": {}, \"median_kernels_min\": {}, \"median_kernels_infl\": {}, \"median_fm_min\": {}, \"median_fm_infl\": {}, \"fm_inflation_ratio\": {}}}{comma}\n",
            3 * n_min,
            3 * n_infl,
            inf_st.n_solved,
            inf_st.n_censored,
            fmt_f64(base_st.median_kernels),
            fmt_f64(inf_st.median_kernels),
            fmt_f64(base_st.median_fm_i10),
            fmt_f64(inf_st.median_fm_i10),
            fmt_f64(fm_ratio)
        ));
    }
    json.push_str("    ]\n");
    json.push_str("  },\n");

    // Decision gate verdict
    json.push_str("  \"decision_gate\": {\n");
    json.push_str(&format!("    \"verdict\": \"{verdict}\",\n"));
    json.push_str(&format!("    \"wrong_answers_total\": {total_wrong_answers},\n"));
    json.push_str(&format!(
        "    \"planted_posctrl_rate\": {},\n",
        fmt_f64(planted_rate)
    ));
    json.push_str(&format!(
        "    \"rho_aa_ci_contains_1\": {rho_aa_ci_contains_1},\n"
    ));
    json.push_str(&format!(
        "    \"headline_alpha_i10\": {},\n",
        fmt_f64(fit_headline_i10.alpha)
    ));
    json.push_str(&format!(
        "    \"headline_alpha_ci95_lo\": {},\n",
        fmt_f64(fit_headline_i10.ci95_lo)
    ));
    json.push_str(&format!(
        "    \"headline_alpha_ci95_hi\": {},\n",
        fmt_f64(fit_headline_i10.ci95_hi)
    ));
    json.push_str(&format!(
        "    \"rho_alpha_i10\": {},\n",
        fmt_f64(fit_rho_w16.alpha)
    ));
    json.push_str(&format!(
        "    \"min_rung_headline_over_rho_ratio\": {},\n",
        fmt_f64(min_rung_headline_over_rho)
    ));
    json.push_str(&format!(
        "    \"headline_over_rho_21b_ratio\": {},\n",
        fmt_f64(ratio_21b)
    ));
    json.push_str(&format!(
        "    \"headline_over_rho_28b_lower_bound_ratio\": {},\n",
        fmt_f64(ratio_28b)
    ));
    json.push_str(&format!(
        "    \"c_structure_no_saving\": {c_struct_no_saving}\n"
    ));
    json.push_str("  }\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create results dir");
    }
    fs::write(&out_path, &json).expect("write measurements.json");

    eprintln!(
        "MAHALANOBIS-VERONESE-MINORS-20261223 done in {elapsed_s:.3} s ({n_threads} threads) | verdict={verdict} | planted={pl_d2_dir}/120,{pl_d2_inv}/120,{pl_d3_dir}/120,{pl_d3_inv}/120 | wrong={total_wrong_answers} | alpha_headline={:.4} [{:.4}, {:.4}] vs alpha_rho={:.4} | 21b_ratio={:.2}x | 28b_lb_ratio={:.2}x",
        fit_headline_i10.alpha,
        fit_headline_i10.ci95_lo,
        fit_headline_i10.ci95_hi,
        fit_rho_w16.alpha,
        ratio_21b,
        ratio_28b,
    );
}
