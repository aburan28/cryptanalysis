#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;
use std::time::Instant;

use prime_shor_mps::{
    generate_prime_order_curves, interleaved_cut_spectrum, mean, mod_mul, mod_sub, ols_fit,
    phase_oracle_cut_spectrum, register_ab_cut_spectrum, solve_pollard_rho, std_dev, Curve,
    RhoResult, SeedsConfig, SpectralOpts, SpectrumStats, SplitMix64,
};

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.10}")
    } else {
        "0.0".to_string()
    }
}

fn fmt_spec_json(s: &SpectrumStats) -> String {
    let fids: Vec<String> = s.fidelities.iter().map(|&x| fmt_f64(x)).collect();
    format!(
        "{{\"schmidt_rank\":{},\"norm_sum\":{},\"norm_err\":{},\"max_offdiag\":{},\"s1_vn\":{},\"s2_renyi2\":{},\"chi_50\":{},\"chi_99\":{},\"top1_sq\":{},\"fidelities\":[{}]}}",
        s.schmidt_rank,
        fmt_f64(s.norm_sum),
        fmt_f64(s.norm_err),
        fmt_f64(s.max_offdiag),
        fmt_f64(s.s1_vn),
        fmt_f64(s.s2_renyi2),
        s.chi_50,
        s.chi_99,
        fmt_f64(s.top1_sq),
        fids.join(",")
    )
}

/// Deterministic zero-dependency parallel map preserving exact output ordering.
fn par_map<T: Sync, R: Send>(items: &[T], max_workers: usize, f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    let n = items.len();
    if n == 0 {
        return Vec::new();
    }
    let hw = thread::available_parallelism()
        .map(std::num::NonZeroUsize::get)
        .unwrap_or(1);
    let workers = max_workers.min(hw).min(n).max(1);
    if workers == 1 {
        return items.iter().map(f).collect();
    }
    let next_idx = AtomicUsize::new(0);
    let slots: Vec<std::sync::Mutex<Option<R>>> =
        (0..n).map(|_| std::sync::Mutex::new(None)).collect();
    thread::scope(|s| {
        for _ in 0..workers {
            s.spawn(|| loop {
                let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                if idx >= n {
                    break;
                }
                let res = f(&items[idx]);
                *slots[idx].lock().expect("slot lock poisoned") = Some(res);
            });
        }
    });
    slots
        .into_iter()
        .map(|m| m.into_inner().expect("slot lock poisoned").expect("missing slot"))
        .collect()
}

struct P1Task {
    bits: usize,
    mid_cut: usize,
    curve: Curve,
    k_rand: u64,
    r_shift: u64,
    null_perms: Vec<Vec<u32>>,
}

struct P1Out {
    inter_cuts: Vec<(usize, SpectrumStats)>,
    psi_e_mid: SpectrumStats,
    psi_e_ab: SpectrumStats,
    coset_rand_mid: SpectrumStats,
    coset_rand_ab: SpectrumStats,
    coset_small_mid: SpectrumStats,
    phase_e_mid: SpectrumStats,
    null_inter: Vec<SpectrumStats>,
    null_ab: Vec<SpectrumStats>,
    null_phase: Vec<SpectrumStats>,
}

struct P2PhaseTask {
    bits: usize,
    mid_cut: usize,
    vals: Vec<u32>,
    phase_mod: u64,
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_shor_mps --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let t0 = Instant::now();
    let seeds_str = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::from_json_str(&seeds_str).expect("failed to parse SEEDS.json");

    let mut rng_p1_curve = SplitMix64::new(cfg.panel1_curve_gen);
    let mut rng_p1_anom = SplitMix64::new(cfg.panel1_anomalous_gen);
    let mut rng_p1_coset = SplitMix64::new(cfg.panel1_coset_keys);
    let mut rng_p1_null = SplitMix64::new(cfg.panel1_perm_null);
    let mut rng_p1_pow2 = SplitMix64::new(cfg.panel1_pow2_shift);

    let p1_opts = SpectralOpts {
        max_sweeps: cfg.panel1_jacobi_max_sweeps,
        tol: cfg.panel1_jacobi_tol,
        sv_rank_tol: cfg.panel1_sv_rank_tol,
        truncation_chis: &cfg.truncation_chis,
    };
    let p2_opts = SpectralOpts {
        max_sweeps: cfg.panel2_jacobi_max_sweeps,
        tol: cfg.panel2_jacobi_tol,
        sv_rank_tol: cfg.panel2_sv_rank_tol,
        truncation_chis: &cfg.truncation_chis,
    };

    let mut max_norm_err = 0.0f64;
    let mut max_offdiag = 0.0f64;
    let mut track = |st: &SpectrumStats| {
        if st.norm_err > max_norm_err {
            max_norm_err = st.norm_err;
        }
        if st.max_offdiag > max_offdiag {
            max_offdiag = st.max_offdiag;
        }
    };

    // =========================================================================
    // PANEL 1: Exact Schmidt Spectra (6..10b, 20 Prime-Order Curves + Controls)
    // =========================================================================

    // 1. Positive Control A: pow2_period_ctrl (y = (a + s) mod 2^b)
    let mut pow2_rows_json = Vec::new();
    let mut pow2_max_chi = 0usize;
    let mut pow2_max_s1 = 0.0f64;
    let mut pow2_min_f2 = 1.0f64;
    let mut pow2_phase_max_chi = 0usize;

    for &bits in &cfg.panel1_bit_schedule {
        let n = 1usize << bits;
        let mut s = (rng_p1_pow2.next_range((n / 2) as u64) as usize) | 1;
        if s == 0 {
            s = 1;
        }
        let f_vals: Vec<u32> = (0..n).map(|a| ((a + s) & (n - 1)) as u32).collect();
        let mut cut_jsons = Vec::new();
        for cut in 1..bits {
            let st = interleaved_cut_spectrum(
                &f_vals,
                bits,
                cut,
                cfg.panel1_jacobi_max_sweeps,
                cfg.panel1_jacobi_tol,
                cfg.panel1_sv_rank_tol,
                &cfg.truncation_chis,
            );
            track(&st);
            if st.schmidt_rank > pow2_max_chi {
                pow2_max_chi = st.schmidt_rank;
            }
            if st.s1_vn > pow2_max_s1 {
                pow2_max_s1 = st.s1_vn;
            }
            if st.fidelities[0] < pow2_min_f2 {
                pow2_min_f2 = st.fidelities[0];
            }
            cut_jsons.push(format!("{{\"cut\":{cut},\"spec\":{}}}", fmt_spec_json(&st)));
        }
        let ab = register_ab_cut_spectrum(
            &f_vals,
            cfg.panel1_jacobi_max_sweeps,
            cfg.panel1_jacobi_tol,
            cfg.panel1_sv_rank_tol,
            &cfg.truncation_chis,
        );
        track(&ab);
        let ph = phase_oracle_cut_spectrum(&f_vals, n as u64, bits, bits / 2, p1_opts);
        track(&ph);
        if ph.schmidt_rank > pow2_phase_max_chi {
            pow2_phase_max_chi = ph.schmidt_rank;
        }
        pow2_rows_json.push(format!(
            "{{\"bits\":{bits},\"n\":{n},\"shift\":{s},\"interleaved_cuts\":[{}],\"ab_cut\":{},\"phase_mid\":{}}}",
            cut_jsons.join(","),
            fmt_spec_json(&ab),
            fmt_spec_json(&ph)
        ));
    }

    // 2. Positive Control B: anomalous_linear_ctrl (#E(F_p) = p)
    let mut anom_curves_all: Vec<(usize, Curve)> = Vec::new();
    for &bits in &cfg.panel1_bit_schedule {
        let curves = generate_prime_order_curves(
            bits,
            cfg.anomalous_curves_per_bit,
            &mut rng_p1_anom,
            true,
        );
        for c in curves {
            anom_curves_all.push((bits, c));
        }
    }
    let anom_specs = par_map(&anom_curves_all, 16, |&(bits, ref curve)| {
        let mid_cut = bits / 2;
        let p = curve.p;
        let lin1: Vec<u32> = (0..p).map(|a| a as u32).collect();
        let lin3: Vec<u32> = (0..p)
            .map(|a| mod_mul(a, cfg.anomalous_small_mult, p) as u32)
            .collect();
        let raw_xs = curve.abscissa_table();
        let st_c1 = interleaved_cut_spectrum(
            &lin1,
            bits,
            mid_cut,
            cfg.panel1_jacobi_max_sweeps,
            cfg.panel1_jacobi_tol,
            cfg.panel1_sv_rank_tol,
            &cfg.truncation_chis,
        );
        let st_c3 = interleaved_cut_spectrum(
            &lin3,
            bits,
            mid_cut,
            cfg.panel1_jacobi_max_sweeps,
            cfg.panel1_jacobi_tol,
            cfg.panel1_sv_rank_tol,
            &cfg.truncation_chis,
        );
        let st_raw = interleaved_cut_spectrum(
            &raw_xs,
            bits,
            mid_cut,
            cfg.panel1_jacobi_max_sweeps,
            cfg.panel1_jacobi_tol,
            cfg.panel1_sv_rank_tol,
            &cfg.truncation_chis,
        );
        (st_c1, st_c3, st_raw)
    });

    let mut anom_rows_json = Vec::new();
    let mut anom_c1_max_chi = 0usize;
    let mut anom_c3_max_chi = 0usize;
    for ((bits, curve), (st_c1, st_c3, st_raw)) in anom_curves_all.iter().zip(anom_specs.iter()) {
        track(st_c1);
        track(st_c3);
        track(st_raw);
        if st_c1.schmidt_rank > anom_c1_max_chi {
            anom_c1_max_chi = st_c1.schmidt_rank;
        }
        if st_c3.schmidt_rank > anom_c3_max_chi {
            anom_c3_max_chi = st_c3.schmidt_rank;
        }
        anom_rows_json.push(format!(
            "{{\"bits\":{bits},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"mid_cut\":{},\"lift_c1_mid\":{},\"lift_c3_mid\":{},\"raw_x_mid\":{}}}",
            curve.p,
            curve.a,
            curve.b,
            curve.order,
            bits / 2,
            fmt_spec_json(st_c1),
            fmt_spec_json(st_c3),
            fmt_spec_json(st_raw),
        ));
    }

    // 3. Prime-Order E(F_p) Curves (20 curves across 6..10b) - deterministic RNG prep, parallel SVD
    let mut p1_tasks = Vec::new();
    for &bits in &cfg.panel1_bit_schedule {
        let curves = generate_prime_order_curves(
            bits,
            cfg.panel1_curves_per_bit,
            &mut rng_p1_curve,
            false,
        );
        let mid_cut = bits / 2;
        for curve in curves {
            let n = curve.order as usize;
            let k_lo = curve.order / 4 + 1;
            let k_span = (curve.order / 2).max(2);
            let k_rand = k_lo + rng_p1_coset.next_range(k_span);
            let r_shift = rng_p1_coset.next_range(curve.order);
            let mut null_perms = Vec::with_capacity(cfg.perm_null_replicates);
            for _ in 0..cfg.perm_null_replicates {
                null_perms.push(rng_p1_null.random_bijection(n));
            }
            p1_tasks.push(P1Task {
                bits,
                mid_cut,
                curve,
                k_rand,
                r_shift,
                null_perms,
            });
        }
    }

    let p1_outs = par_map(&p1_tasks, 16, |t| {
        let xs = t.curve.abscissa_table();
        let mut inter_cuts = Vec::with_capacity(t.bits - 1);
        let mut psi_e_mid = None;
        for cut in 1..t.bits {
            let st = interleaved_cut_spectrum(
                &xs,
                t.bits,
                cut,
                cfg.panel1_jacobi_max_sweeps,
                cfg.panel1_jacobi_tol,
                cfg.panel1_sv_rank_tol,
                &cfg.truncation_chis,
            );
            if cut == t.mid_cut {
                psi_e_mid = Some(st.clone());
            }
            inter_cuts.push((cut, st));
        }
        let psi_e_mid = psi_e_mid.expect("mid cut missing");
        let psi_e_ab = register_ab_cut_spectrum(
            &xs,
            cfg.panel1_jacobi_max_sweeps,
            cfg.panel1_jacobi_tol,
            cfg.panel1_sv_rank_tol,
            &cfg.truncation_chis,
        );
        let coset_rand_vals: Vec<u32> = (0..t.curve.order)
            .map(|a| mod_sub(t.r_shift, mod_mul(t.k_rand, a, t.curve.order), t.curve.order) as u32)
            .collect();
        let coset_small_vals: Vec<u32> = (0..t.curve.order)
            .map(|a| {
                mod_sub(
                    t.r_shift,
                    mod_mul(cfg.coset_small_k, a, t.curve.order),
                    t.curve.order,
                ) as u32
            })
            .collect();
        let coset_rand_mid = interleaved_cut_spectrum(
            &coset_rand_vals,
            t.bits,
            t.mid_cut,
            cfg.panel1_jacobi_max_sweeps,
            cfg.panel1_jacobi_tol,
            cfg.panel1_sv_rank_tol,
            &cfg.truncation_chis,
        );
        let coset_rand_ab = register_ab_cut_spectrum(
            &coset_rand_vals,
            cfg.panel1_jacobi_max_sweeps,
            cfg.panel1_jacobi_tol,
            cfg.panel1_sv_rank_tol,
            &cfg.truncation_chis,
        );
        let coset_small_mid = interleaved_cut_spectrum(
            &coset_small_vals,
            t.bits,
            t.mid_cut,
            cfg.panel1_jacobi_max_sweeps,
            cfg.panel1_jacobi_tol,
            cfg.panel1_sv_rank_tol,
            &cfg.truncation_chis,
        );
        let phase_e_mid = phase_oracle_cut_spectrum(&xs, t.curve.p, t.bits, t.mid_cut, p1_opts);
        let mut null_inter = Vec::with_capacity(t.null_perms.len());
        let mut null_ab = Vec::with_capacity(t.null_perms.len());
        let mut null_phase = Vec::with_capacity(t.null_perms.len());
        for perm in &t.null_perms {
            null_inter.push(interleaved_cut_spectrum(
                perm,
                t.bits,
                t.mid_cut,
                cfg.panel1_jacobi_max_sweeps,
                cfg.panel1_jacobi_tol,
                cfg.panel1_sv_rank_tol,
                &cfg.truncation_chis,
            ));
            null_ab.push(register_ab_cut_spectrum(
                perm,
                cfg.panel1_jacobi_max_sweeps,
                cfg.panel1_jacobi_tol,
                cfg.panel1_sv_rank_tol,
                &cfg.truncation_chis,
            ));
            null_phase.push(phase_oracle_cut_spectrum(
                perm,
                t.curve.order,
                t.bits,
                t.mid_cut,
                p1_opts,
            ));
        }
        P1Out {
            inter_cuts,
            psi_e_mid,
            psi_e_ab,
            coset_rand_mid,
            coset_rand_ab,
            coset_small_mid,
            phase_e_mid,
            null_inter,
            null_ab,
            null_phase,
        }
    });

    let mut p1_rows_json = Vec::new();
    let mut p1_bits_vec = Vec::new();
    let mut p1_log2_chi99_inter = Vec::new();
    let mut p1_log2_chi50_inter = Vec::new();
    let mut p1_log2_chi99_phase = Vec::new();
    let mut p1_log2_chi50_phase = Vec::new();
    let mut p1_phase_z_scores = Vec::new();
    let mut p1_ab_exact_match_count = 0usize;
    let mut p1_total_curves = 0usize;
    let mut p1_coset_small_max_chi = 0usize;
    let mut p1_min_inter_chi_over_n = f64::INFINITY;
    let mut p1_min_coset_rand_chi_over_n = f64::INFINITY;
    let mut p1_b10_f8_vals = Vec::new();
    let mut p1_inter_mid_ratio_to_null = Vec::new();

    for (t, o) in p1_tasks.iter().zip(p1_outs.iter()) {
        p1_total_curves += 1;
        let n = t.curve.order as usize;
        let mut inter_cuts_json = Vec::new();
        for (cut, st) in &o.inter_cuts {
            track(st);
            inter_cuts_json.push(format!("{{\"cut\":{cut},\"spec\":{}}}", fmt_spec_json(st)));
        }
        track(&o.psi_e_ab);
        track(&o.coset_rand_mid);
        track(&o.coset_rand_ab);
        track(&o.coset_small_mid);
        track(&o.phase_e_mid);

        let expected_ab_rank = n.div_ceil(2);
        let expected_ab_s1 = (n as f64).log2() - ((n - 1) as f64) / (n as f64);
        if o.psi_e_ab.schmidt_rank == expected_ab_rank
            && (o.psi_e_ab.s1_vn - expected_ab_s1).abs() < 1e-10
        {
            p1_ab_exact_match_count += 1;
        }
        if o.coset_small_mid.schmidt_rank > p1_coset_small_max_chi {
            p1_coset_small_max_chi = o.coset_small_mid.schmidt_rank;
        }

        let mut null_inter_chis = Vec::new();
        let mut null_inter_s1s = Vec::new();
        let mut null_inter_f8s = Vec::new();
        let mut null_phase_s1s = Vec::new();
        let mut null_phase_chi50s = Vec::new();
        let mut null_ab_exact_all = true;

        for ((ni, na), np) in o
            .null_inter
            .iter()
            .zip(o.null_ab.iter())
            .zip(o.null_phase.iter())
        {
            track(ni);
            track(na);
            track(np);
            if na.schmidt_rank != n {
                null_ab_exact_all = false;
            }
            null_inter_chis.push(ni.schmidt_rank as f64);
            null_inter_s1s.push(ni.s1_vn);
            null_inter_f8s.push(ni.fidelities[2]);
            null_phase_s1s.push(np.s1_vn);
            null_phase_chi50s.push(np.chi_50 as f64);
        }

        let null_phase_s1_mean = mean(&null_phase_s1s);
        let null_phase_s1_sd = std_dev(&null_phase_s1s).max(1e-6);
        let phase_z = (o.phase_e_mid.s1_vn - null_phase_s1_mean) / null_phase_s1_sd;
        p1_phase_z_scores.push(phase_z);

        let null_inter_chi_mean = mean(&null_inter_chis);
        p1_inter_mid_ratio_to_null.push((o.psi_e_mid.schmidt_rank as f64) / null_inter_chi_mean);

        let chi_over_n = (o.psi_e_mid.schmidt_rank as f64) / (n as f64);
        if chi_over_n < p1_min_inter_chi_over_n {
            p1_min_inter_chi_over_n = chi_over_n;
        }
        let coset_over_n = (o.coset_rand_mid.schmidt_rank as f64) / (n as f64);
        if coset_over_n < p1_min_coset_rand_chi_over_n {
            p1_min_coset_rand_chi_over_n = coset_over_n;
        }
        if t.bits == 10 {
            p1_b10_f8_vals.push(o.psi_e_mid.fidelities[2]);
        }

        p1_bits_vec.push(t.bits as f64);
        p1_log2_chi99_inter.push((o.psi_e_mid.chi_99 as f64).log2());
        p1_log2_chi50_inter.push((o.psi_e_mid.chi_50 as f64).log2());
        p1_log2_chi99_phase.push((o.phase_e_mid.chi_99 as f64).log2());
        p1_log2_chi50_phase.push((o.phase_e_mid.chi_50 as f64).log2());

        p1_rows_json.push(format!(
            "{{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"mid_cut\":{},\"k_rand\":{},\"r_shift\":{},\"psi_e_inter_cuts\":[{}],\"psi_e_mid\":{},\"psi_e_ab\":{},\"coset_rand_mid\":{},\"coset_rand_ab\":{},\"coset_small_mid\":{},\"phase_e_mid\":{},\"null_inter_chi_mean\":{},\"null_inter_s1_mean\":{},\"null_inter_f8_mean\":{},\"null_phase_s1_mean\":{},\"null_phase_s1_sd\":{},\"null_phase_chi50_mean\":{},\"phase_s1_z\":{},\"null_ab_exact\":{}}}",
            t.bits,
            t.curve.p,
            t.curve.a,
            t.curve.b,
            t.curve.order,
            t.mid_cut,
            t.k_rand,
            t.r_shift,
            inter_cuts_json.join(","),
            fmt_spec_json(&o.psi_e_mid),
            fmt_spec_json(&o.psi_e_ab),
            fmt_spec_json(&o.coset_rand_mid),
            fmt_spec_json(&o.coset_rand_ab),
            fmt_spec_json(&o.coset_small_mid),
            fmt_spec_json(&o.phase_e_mid),
            fmt_f64(null_inter_chi_mean),
            fmt_f64(mean(&null_inter_s1s)),
            fmt_f64(mean(&null_inter_f8s)),
            fmt_f64(null_phase_s1_mean),
            fmt_f64(null_phase_s1_sd),
            fmt_f64(mean(&null_phase_chi50s)),
            fmt_f64(phase_z),
            null_ab_exact_all,
        ));
    }

    let (p1_slope_inter_chi99, _) = ols_fit(&p1_bits_vec, &p1_log2_chi99_inter);
    let (p1_slope_inter_chi50, _) = ols_fit(&p1_bits_vec, &p1_log2_chi50_inter);
    let (p1_slope_phase_chi99, _) = ols_fit(&p1_bits_vec, &p1_log2_chi99_phase);
    let (p1_slope_phase_chi50, _) = ols_fit(&p1_bits_vec, &p1_log2_chi50_phase);

    // =========================================================================
    // PANEL 2: Classical MPS Cost vs Matched W=16 Pollard Rho (10..18b)
    // =========================================================================

    let mut rng_p2_curve = SplitMix64::new(cfg.panel2_curve_gen);
    let mut rng_p2_target = SplitMix64::new(cfg.panel2_rho_targets);
    let mut rng_p2_walk = SplitMix64::new(cfg.panel2_rho_walks);
    let mut rng_p2_null = SplitMix64::new(cfg.panel2_perm_null);

    // Prepare all Panel 2 curves, Pollard rho solves, and phase-oracle tasks deterministically
    let mut p2_bit_groups: Vec<(usize, Vec<Curve>, Vec<Vec<RhoResult>>)> = Vec::new();
    let mut p2_null_tasks: Vec<P2PhaseTask> = Vec::new();
    let mut p2_curve_tasks: Vec<P2PhaseTask> = Vec::new();

    for &bits in &cfg.panel2_bit_schedule {
        let curves = generate_prime_order_curves(
            bits,
            cfg.panel2_curves_per_bit,
            &mut rng_p2_curve,
            false,
        );
        let mid_cut = bits / 2;
        let ref_n = curves[0].order as usize;
        for _ in 0..cfg.panel2_null_replicates_per_bit {
            let perm = rng_p2_null.random_bijection(ref_n);
            p2_null_tasks.push(P2PhaseTask {
                bits,
                mid_cut,
                vals: perm,
                phase_mod: curves[0].order,
            });
        }
        let mut group_rhos = Vec::with_capacity(curves.len());
        for curve in &curves {
            let xs = curve.abscissa_table();
            p2_curve_tasks.push(P2PhaseTask {
                bits,
                mid_cut,
                vals: xs,
                phase_mod: curve.p,
            });
            let mut rhos = Vec::with_capacity(cfg.rho_targets_per_curve);
            for _ in 0..cfg.rho_targets_per_curve {
                let k = 1 + rng_p2_target.next_range(curve.order - 1);
                let q = curve.scalar_mul(k, curve.gen);
                let res = solve_pollard_rho(
                    curve,
                    q,
                    k,
                    cfg.rho_walk_width,
                    cfg.rho_max_steps_factor,
                    &mut rng_p2_walk,
                );
                rhos.push(res);
            }
            group_rhos.push(rhos);
        }
        p2_bit_groups.push((bits, curves, group_rhos));
    }

    // Run all exact Hermitian Jacobi tasks across 10..18b in parallel (reverse order so
    // heaviest 18b tasks start first for minimal tail latency!)
    let mut all_p2_tasks: Vec<P2PhaseTask> = Vec::new();
    let n_null_tasks = p2_null_tasks.len();
    all_p2_tasks.extend(p2_null_tasks);
    all_p2_tasks.extend(p2_curve_tasks);
    let rev_indices: Vec<usize> = (0..all_p2_tasks.len()).rev().collect();
    let rev_specs = par_map(&rev_indices, 16, |&idx| {
        let t = &all_p2_tasks[idx];
        phase_oracle_cut_spectrum(&t.vals, t.phase_mod, t.bits, t.mid_cut, p2_opts)
    });
    let mut all_p2_specs: Vec<Option<SpectrumStats>> = vec![None; all_p2_tasks.len()];
    for (&idx, sp) in rev_indices.iter().zip(rev_specs) {
        all_p2_specs[idx] = Some(sp);
    }
    let all_p2_specs: Vec<SpectrumStats> = all_p2_specs.into_iter().map(Option::unwrap).collect();
    let p2_null_specs = &all_p2_specs[..n_null_tasks];
    let p2_curve_specs = &all_p2_specs[n_null_tasks..];

    let mut p2_curve_rows_json = Vec::new();
    let mut p2_by_bit_json = Vec::new();
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_rho_restarts = 0u64;
    let mut p2_rank_saturated_count = 0usize;
    let mut p2_total_curves = 0usize;

    let mut p2_bits_all = Vec::new();
    let mut p2_log2_n_all = Vec::new();
    let mut p2_log2_chi50_all = Vec::new();
    let mut p2_log2_chi99_all = Vec::new();
    let mut p2_log2_quad_all = Vec::new();
    let mut p2_log2_svd_all = Vec::new();
    let mut p2_log2_rho_all = Vec::new();
    let mut p2_s_rho_all = Vec::new();
    let mut p2_z_scores_all = Vec::new();
    let mut p2_b18_s1_ratio = 0.0f64;
    let mut p2_b18_quad_over_rho = 0.0f64;
    let mut p2_b18_sweep_over_rho = 0.0f64;

    let mut null_cursor = 0usize;
    let mut curve_cursor = 0usize;

    for (bits, curves, group_rhos) in &p2_bit_groups {
        let bits = *bits;
        let mid_cut = bits / 2;
        let d_l = 1usize << mid_cut;

        let mut null_s1s = Vec::new();
        let mut null_chi50s = Vec::new();
        for _ in 0..cfg.panel2_null_replicates_per_bit {
            let n_ph = &p2_null_specs[null_cursor];
            null_cursor += 1;
            track(n_ph);
            null_s1s.push(n_ph.s1_vn);
            null_chi50s.push(n_ph.chi_50 as f64);
        }
        let null_s1_mean = mean(&null_s1s);
        let null_s1_sd = std_dev(&null_s1s).max(0.02);

        let mut bit_chi50s = Vec::new();
        let mut bit_chi99s = Vec::new();
        let mut bit_s1s = Vec::new();
        let mut bit_s2s = Vec::new();
        let mut bit_quads = Vec::new();
        let mut bit_svds = Vec::new();
        let mut bit_sweeps = Vec::new();
        let mut bit_mem_bytes = Vec::new();
        let mut bit_rho_ops = Vec::new();
        let mut bit_s_rhos = Vec::new();
        let mut bit_sqrt_ns = Vec::new();

        for (curve, rhos) in curves.iter().zip(group_rhos.iter()) {
            p2_total_curves += 1;
            let ph = &p2_curve_specs[curve_cursor];
            curve_cursor += 1;
            track(ph);
            if ph.schmidt_rank == d_l {
                p2_rank_saturated_count += 1;
            }

            let chi50 = ph.chi_50 as f64;
            let quad_flops = chi50 * chi50;
            let svd_flops = chi50 * chi50 * chi50;
            let sweep_flops = (bits as f64) * svd_flops;
            let mem_bytes = (2 * bits) as f64 * chi50 * chi50 * 16.0;
            let ab_chi50_lb = ((curve.order - 1) / 4) + 1;

            let mut curve_rho_ops = Vec::new();
            let mut curve_s_rhos = Vec::new();
            for res in rhos {
                total_rho_solves += 1;
                if res.solved && res.verified {
                    total_rho_verified += 1;
                }
                total_rho_restarts += res.restarts as u64;
                curve_rho_ops.push(res.group_ops as f64);
                curve_s_rhos.push(res.s_rho);
                p2_s_rho_all.push(res.s_rho);
            }

            let mean_rho_ops = mean(&curve_rho_ops);
            let mean_s_rho = mean(&curve_s_rhos);
            let sqrt_n = (curve.order as f64).sqrt();
            let z_s1 = (ph.s1_vn - null_s1_mean) / null_s1_sd;
            p2_z_scores_all.push(z_s1);

            bit_chi50s.push(chi50);
            bit_chi99s.push(ph.chi_99 as f64);
            bit_s1s.push(ph.s1_vn);
            bit_s2s.push(ph.s2_renyi2);
            bit_quads.push(quad_flops);
            bit_svds.push(svd_flops);
            bit_sweeps.push(sweep_flops);
            bit_mem_bytes.push(mem_bytes);
            bit_rho_ops.push(mean_rho_ops);
            bit_s_rhos.push(mean_s_rho);
            bit_sqrt_ns.push(sqrt_n);

            p2_bits_all.push(bits as f64);
            p2_log2_n_all.push((curve.order as f64).log2());
            p2_log2_chi50_all.push(chi50.log2());
            p2_log2_chi99_all.push((ph.chi_99 as f64).log2());
            p2_log2_quad_all.push(quad_flops.log2());
            p2_log2_svd_all.push(svd_flops.log2());
            p2_log2_rho_all.push(mean_rho_ops.log2());

            p2_curve_rows_json.push(format!(
                "{{\"bits\":{bits},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"mid_cut\":{mid_cut},\"d_l\":{d_l},\"phase_mid\":{},\"ab_chi50_lb\":{ab_chi50_lb},\"mps_quad_flops\":{},\"mps_svd_flops\":{},\"mps_sweep_flops\":{},\"mps_mem_bytes\":{},\"rho_mean_ops\":{},\"rho_mean_s\":{},\"z_s1_vs_null\":{}}}",
                curve.p,
                curve.a,
                curve.b,
                curve.order,
                fmt_spec_json(ph),
                fmt_f64(quad_flops),
                fmt_f64(svd_flops),
                fmt_f64(sweep_flops),
                fmt_f64(mem_bytes),
                fmt_f64(mean_rho_ops),
                fmt_f64(mean_s_rho),
                fmt_f64(z_s1),
            ));
        }

        let mean_s1 = mean(&bit_s1s);
        let s1_ratio = mean_s1 / (mid_cut as f64);
        let mean_quad = mean(&bit_quads);
        let mean_sweep = mean(&bit_sweeps);
        let mean_rho = mean(&bit_rho_ops);
        let mean_sqrt_n = mean(&bit_sqrt_ns);
        if bits == 18 {
            p2_b18_s1_ratio = s1_ratio;
            p2_b18_quad_over_rho = mean_quad / mean_rho;
            p2_b18_sweep_over_rho = mean_sweep / mean_rho;
        }

        p2_by_bit_json.push(format!(
            "{{\"bits\":{bits},\"mid_cut\":{mid_cut},\"d_l\":{d_l},\"mean_sqrt_n\":{},\"mean_chi50\":{},\"mean_chi99\":{},\"mean_s1\":{},\"s1_over_mid_cut\":{},\"mean_s2\":{},\"null_s1_mean\":{},\"null_chi50_mean\":{},\"mean_quad_flops\":{},\"mean_svd_flops\":{},\"mean_sweep_flops\":{},\"mean_mem_bytes\":{},\"mean_rho_ops\":{},\"mean_s_rho\":{},\"quad_over_rho\":{},\"svd_over_rho\":{},\"sweep_over_rho\":{}}}",
            fmt_f64(mean_sqrt_n),
            fmt_f64(mean(&bit_chi50s)),
            fmt_f64(mean(&bit_chi99s)),
            fmt_f64(mean_s1),
            fmt_f64(s1_ratio),
            fmt_f64(mean(&bit_s2s)),
            fmt_f64(null_s1_mean),
            fmt_f64(mean(&null_chi50s)),
            fmt_f64(mean_quad),
            fmt_f64(mean(&bit_svds)),
            fmt_f64(mean_sweep),
            fmt_f64(mean(&bit_mem_bytes)),
            fmt_f64(mean_rho),
            fmt_f64(mean(&bit_s_rhos)),
            fmt_f64(mean_quad / mean_rho),
            fmt_f64(mean(&bit_svds) / mean_rho),
            fmt_f64(mean_sweep / mean_rho),
        ));
    }

    let (p2_slope_chi50_b, _) = ols_fit(&p2_bits_all, &p2_log2_chi50_all);
    let (p2_slope_chi99_b, _) = ols_fit(&p2_bits_all, &p2_log2_chi99_all);
    let (p2_slope_quad_b, _) = ols_fit(&p2_bits_all, &p2_log2_quad_all);
    let (p2_slope_svd_b, _) = ols_fit(&p2_bits_all, &p2_log2_svd_all);
    let (p2_slope_rho_b, _) = ols_fit(&p2_bits_all, &p2_log2_rho_all);
    let (p2_slope_chi50_logn, _) = ols_fit(&p2_log2_n_all, &p2_log2_chi50_all);
    let (p2_slope_chi99_logn, _) = ols_fit(&p2_log2_n_all, &p2_log2_chi99_all);
    let elapsed_s = t0.elapsed().as_secs_f64();

    let json = format!(
        "{{\n  \"study_id\": \"{}\",\n  \"master_seed\": {},\n  \"elapsed_s\": {},\n  \"invariants\": {{\n    \"max_norm_err\": {},\n    \"max_offdiag_residual\": {}\n  }},\n  \"panel1_summary\": {{\n    \"total_curves\": {},\n    \"pow2_max_chi\": {},\n    \"pow2_max_s1\": {},\n    \"pow2_min_f2\": {},\n    \"pow2_phase_max_chi\": {},\n    \"anom_c1_max_chi\": {},\n    \"anom_c3_max_chi\": {},\n    \"ab_exact_match_count\": {},\n    \"coset_small_max_chi\": {},\n    \"min_psi_e_inter_chi_over_n\": {},\n    \"min_coset_rand_chi_over_n\": {},\n    \"b10_psi_e_mean_f8\": {},\n    \"mean_psi_e_inter_chi_ratio_to_null\": {},\n    \"ols_inter_chi99_slope_vs_b\": {},\n    \"ols_inter_chi50_slope_vs_b\": {},\n    \"ols_phase_chi99_slope_vs_b\": {},\n    \"ols_phase_chi50_slope_vs_b\": {},\n    \"mean_phase_s1_z_vs_null\": {}\n  }},\n  \"panel2_summary\": {{\n    \"total_curves\": {},\n    \"rank_saturated_count\": {},\n    \"total_rho_solves\": {},\n    \"total_rho_verified\": {},\n    \"total_rho_restarts\": {},\n    \"mean_s_rho\": {},\n    \"std_s_rho\": {},\n    \"ols_chi50_slope_vs_b\": {},\n    \"ols_chi99_slope_vs_b\": {},\n    \"ols_chi50_slope_vs_log2n\": {},\n    \"ols_chi99_slope_vs_log2n\": {},\n    \"ols_quad_flops_slope_vs_b\": {},\n    \"ols_svd_flops_slope_vs_b\": {},\n    \"ols_rho_ops_slope_vs_b\": {},\n    \"mean_phase_s1_z_vs_null\": {},\n    \"b18_s1_over_mid_cut\": {},\n    \"b18_quad_over_rho\": {},\n    \"b18_sweep_over_rho\": {}\n  }},\n  \"pow2_controls\": [{}],\n  \"anomalous_controls\": [{}],\n  \"panel1_curves\": [{}],\n  \"panel2_by_bit\": [{}],\n  \"panel2_curves\": [{}]\n}}\n",
        cfg.study_id,
        cfg.master_seed,
        fmt_f64(elapsed_s),
        fmt_f64(max_norm_err),
        fmt_f64(max_offdiag),
        p1_total_curves,
        pow2_max_chi,
        fmt_f64(pow2_max_s1),
        fmt_f64(pow2_min_f2),
        pow2_phase_max_chi,
        anom_c1_max_chi,
        anom_c3_max_chi,
        p1_ab_exact_match_count,
        p1_coset_small_max_chi,
        fmt_f64(p1_min_inter_chi_over_n),
        fmt_f64(p1_min_coset_rand_chi_over_n),
        fmt_f64(mean(&p1_b10_f8_vals)),
        fmt_f64(mean(&p1_inter_mid_ratio_to_null)),
        fmt_f64(p1_slope_inter_chi99),
        fmt_f64(p1_slope_inter_chi50),
        fmt_f64(p1_slope_phase_chi99),
        fmt_f64(p1_slope_phase_chi50),
        fmt_f64(mean(&p1_phase_z_scores)),
        p2_total_curves,
        p2_rank_saturated_count,
        total_rho_solves,
        total_rho_verified,
        total_rho_restarts,
        fmt_f64(mean(&p2_s_rho_all)),
        fmt_f64(std_dev(&p2_s_rho_all)),
        fmt_f64(p2_slope_chi50_b),
        fmt_f64(p2_slope_chi99_b),
        fmt_f64(p2_slope_chi50_logn),
        fmt_f64(p2_slope_chi99_logn),
        fmt_f64(p2_slope_quad_b),
        fmt_f64(p2_slope_svd_b),
        fmt_f64(p2_slope_rho_b),
        fmt_f64(mean(&p2_z_scores_all)),
        fmt_f64(p2_b18_s1_ratio),
        fmt_f64(p2_b18_quad_over_rho),
        fmt_f64(p2_b18_sweep_over_rho),
        pow2_rows_json.join(","),
        anom_rows_json.join(","),
        p1_rows_json.join(","),
        p2_by_bit_json.join(","),
        p2_curve_rows_json.join(","),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output dir");
        }
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    println!(
        "DONE {} in {:.2}s | norm_err={:.2e} offdiag={:.2e} | pow2_chi={} anom_c1={} anom_c3={} | P1 inter_chi99_slope={:.3} phase_chi50_slope={:.3} | P2 chi50_slope={:.3} rho={}/{} S_rho={:.3} b18_quad/rho={:.1}x b18_sweep/rho={:.1}x",
        cfg.study_id,
        elapsed_s,
        max_norm_err,
        max_offdiag,
        pow2_max_chi,
        anom_c1_max_chi,
        anom_c3_max_chi,
        p1_slope_inter_chi99,
        p1_slope_phase_chi50,
        p2_slope_chi50_b,
        total_rho_verified,
        total_rho_solves,
        mean(&p2_s_rho_all),
        p2_b18_quad_over_rho,
        p2_b18_sweep_over_rho,
    );
}
