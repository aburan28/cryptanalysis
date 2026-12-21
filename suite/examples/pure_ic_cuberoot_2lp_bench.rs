//! Paired A/B Pure Algebraic Index Calculus Benchmark Harness:
//! - Arm 0: 0-LP `S_3` Full-FB Baseline
//! - Arm 1: 4-Way ILP Parallel-Stream Half-Montgomery 2-LP (`12(L-1)+9 == 3(4L-1)`)
//! - Arm 2: 8-Way ILP Parallel-Stream Half-Montgomery 2-LP (`24(L-1)+21 == 3(8L-1)`)
//! - Arm 3: Multi-Target Shared-Reservoir Amortized 2-LP (`N` natural arbitrary targets)
//! - Arm 4: `L(4O)` Vieta-Pencil `s_1`-Inversion (`r=2` passive roots) & Coppersmith `S_m` Audit
//!
//! Run: `cargo run --release --example pure_ic_cuberoot_2lp_bench`

use cryptanalysis_suite::cryptanalysis::pure_ic_cuberoot_2lp_ilp::{
    audit_l4o_vieta_pencil_s1_inversion, certified_ordinary_ladder, solve_cold_0lp_s3_baseline,
    solve_cold_2lp_ilp_pure_ic, solve_multitarget_shared_reservoir_2lp,
    verify_coppersmith_semaev_s3_bound, AffinePt, IlpWidth, SplitMix64,
};
use std::fs;
use std::path::Path;

fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    let mut sstot = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
        sstot += (y - my) * (y - my);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    let mut ssres = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let pred = slope * x + intercept;
        ssres += (y - pred) * (y - pred);
    }
    let r2 = if sstot > 0.0 { 1.0 - ssres / sstot } else { 1.0 };
    (slope, r2)
}

fn main() {
    let out_dir = Path::new("research/pure_ic_cuberoot_2lp_ilp_20261220");
    fs::create_dir_all(out_dir).expect("create output dir");

    let ladder = certified_ordinary_ladder();
    println!("=== Certified Strictly Ordinary Prime-Order Curve Ladder ({} curves) ===", ladder.len());
    for c in &ladder {
        println!(
            "  {:12} | bits={:2} | p={:<11} | n={:<11} | j={:<11} | t={}",
            c.name,
            64 - c.p.leading_zeros(),
            c.p,
            c.order_n,
            c.j_inv,
            c.trace_t
        );
    }

    let mut json_rows = Vec::new();
    let mut log_n_4w = Vec::new();
    let mut log_muls_4w = Vec::new();
    let mut log_muls_8w = Vec::new();
    let mut log_n_0lp = Vec::new();
    let mut log_muls_0lp = Vec::new();

    // Experiment 1: Paired Cold A/B (4-Way vs 8-Way ILP Half-Montgomery 2-LP, plus 0-LP baseline)
    println!("\n=== Experiment 1: Paired Cold Solve Ladder (3 natural targets/curve) ===");
    for curve in &ladder {
        let bits = 64 - curve.p.leading_zeros();
        let n_f = curve.order_n as f64;
        // Sub-square-root algebraic locus: |B| = max(8, round(n^0.12)), |L| <= 0.42 * sqrt(n)
        // Interval width lp_window = floor(0.82 * sqrt(n)) => ~0.41 * sqrt(n) curve points up to sign.
        let fb_size = (n_f.powf(0.14).round() as usize).clamp(8, 64);
        let lp_window = ((0.82 * n_f.sqrt()) as u64).max(40);
        let reps = if bits <= 26 { 3usize } else { 1usize };

        let mut rng = SplitMix64::new(0xC0DE_2026_0000_0001 ^ curve.p);
        let mut sum_muls_4w = 0.0;
        let mut sum_sec_4w = 0.0;
        let mut sum_muls_8w = 0.0;
        let mut sum_sec_8w = 0.0;
        let mut sum_active_lp = 0.0;
        let mut sum_muls_0lp = 0.0;
        let mut sum_sec_0lp = 0.0;
        let mut run_0lp = false;

        for rep in 0..reps {
            let secret_x = 1 + rng.next_range(curve.order_n - 1);
            let q = curve.mul(curve.gen_g, secret_x);
            let seed = 0x5EED_0000_0000_0000 ^ (curve.p << 8) ^ (rep as u64);

            let r4 = solve_cold_2lp_ilp_pure_ic(curve, q, fb_size, lp_window, IlpWidth::Way4, seed)
                .expect("4-way solve");
            assert!(r4.verified && r4.recovered_x == secret_x);
            let m4 = r4.ops.total_mul_equiv(bits) as f64;
            sum_muls_4w += m4;
            sum_sec_4w += r4.wall_secs;
            sum_active_lp += r4.active_lp_slots as f64;

            let r8 = solve_cold_2lp_ilp_pure_ic(curve, q, fb_size, lp_window, IlpWidth::Way8, seed)
                .expect("8-way solve");
            assert!(r8.verified && r8.recovered_x == secret_x);
            let m8 = r8.ops.total_mul_equiv(bits) as f64;
            sum_muls_8w += m8;
            sum_sec_8w += r8.wall_secs;

            if bits <= 22 {
                run_0lp = true;
                let fb_0lp = (n_f.powf(1.0 / 3.0).round() as usize).max(16);
                let r0 = solve_cold_0lp_s3_baseline(curve, q, fb_0lp, seed).expect("0-LP solve");
                assert!(r0.verified && r0.recovered_x == secret_x);
                sum_muls_0lp += r0.ops.total_mul_equiv(bits) as f64;
                sum_sec_0lp += r0.wall_secs;
            }
        }

        let avg_m4 = sum_muls_4w / (reps as f64);
        let avg_s4 = sum_sec_4w / (reps as f64);
        let avg_m8 = sum_muls_8w / (reps as f64);
        let avg_s8 = sum_sec_8w / (reps as f64);
        let avg_lp = sum_active_lp / (reps as f64);
        let rho_ref = 1.2533 * n_f.sqrt() * 8.0; // matched Pollard rho reference (~8 F_p muls/step)
        let cube_ref = n_f.powf(1.0 / 3.0);

        log_n_4w.push(n_f.log2());
        log_muls_4w.push(avg_m4.log2());
        log_muls_8w.push(avg_m8.log2());

        if run_0lp {
            let avg_m0 = sum_muls_0lp / (reps as f64);
            let avg_s0 = sum_sec_0lp / (reps as f64);
            log_n_0lp.push(n_f.log2());
            log_muls_0lp.push(avg_m0.log2());
            println!(
                "  {:12} ({:2}b) | 4W: {:.3e} muls ({:.4}s, {:.2}M/s) | 8W: {:.3e} muls ({:.4}s, {:.2}M/s) | 0LP: {:.3e} ({:.4}s) | ratio 4W/rho={:.2}x",
                curve.name,
                bits,
                avg_m4,
                avg_s4,
                avg_m4 / avg_s4 / 1e6,
                avg_m8,
                avg_s8,
                avg_m8 / avg_s8 / 1e6,
                avg_m0,
                avg_s0,
                avg_m4 / rho_ref
            );
            json_rows.push(format!(
                "    {{\"curve\":\"{}\",\"bits\":{},\"p\":{},\"n\":{},\"reps\":{},\"fb_size\":{},\"lp_window\":{},\"active_lps\":{:.1},\"muls_4w\":{:.1},\"sec_4w\":{:.6},\"muls_8w\":{:.1},\"sec_8w\":{:.6},\"muls_0lp\":{:.1},\"sec_0lp\":{:.6},\"rho_ref_muls\":{:.1},\"cube_ref_n13\":{:.1}}}",
                curve.name, bits, curve.p, curve.order_n, reps, fb_size, lp_window, avg_lp, avg_m4, avg_s4, avg_m8, avg_s8, avg_m0, avg_s0, rho_ref, cube_ref
            ));
        } else {
            println!(
                "  {:12} ({:2}b) | 4W: {:.3e} muls ({:.4}s, {:.2}M/s) | 8W: {:.3e} muls ({:.4}s, {:.2}M/s) | active_L={:.0} | ratio 4W/rho={:.2}x",
                curve.name,
                bits,
                avg_m4,
                avg_s4,
                avg_m4 / avg_s4 / 1e6,
                avg_m8,
                avg_s8,
                avg_m8 / avg_s8 / 1e6,
                avg_lp,
                avg_m4 / rho_ref
            );
            json_rows.push(format!(
                "    {{\"curve\":\"{}\",\"bits\":{},\"p\":{},\"n\":{},\"reps\":{},\"fb_size\":{},\"lp_window\":{},\"active_lps\":{:.1},\"muls_4w\":{:.1},\"sec_4w\":{:.6},\"muls_8w\":{:.1},\"sec_8w\":{:.6},\"muls_0lp\":null,\"sec_0lp\":null,\"rho_ref_muls\":{:.1},\"cube_ref_n13\":{:.1}}}",
                curve.name, bits, curve.p, curve.order_n, reps, fb_size, lp_window, avg_lp, avg_m4, avg_s4, avg_m8, avg_s8, rho_ref, cube_ref
            ));
        }
    }

    let (alpha_4w, r2_4w) = ols_slope(&log_n_4w, &log_muls_4w);
    let (alpha_8w, r2_8w) = ols_slope(&log_n_4w, &log_muls_8w);
    let (alpha_0lp, r2_0lp) = ols_slope(&log_n_0lp, &log_muls_0lp);
    println!(
        "\nFitted Cold Exponents: 4W alpha={:.4} (R^2={:.4}), 8W alpha={:.4} (R^2={:.4}), 0LP alpha={:.4} (R^2={:.4})",
        alpha_4w, r2_4w, alpha_8w, r2_8w, alpha_0lp, r2_0lp
    );

    // Experiment 2: Multi-Target Shared-Reservoir Amortized Scaling (N = 1, 4, 16, 64 on 20-bit & 22-bit curves)
    println!("\n=== Experiment 2: Multi-Target Shared-Reservoir Amortized 2-LP Scaling ===");
    let mut mt_json = Vec::new();
    for curve in ladder.iter().filter(|c| {
        let b = 64 - c.p.leading_zeros();
        b == 20 || b == 22
    }) {
        let n_f = curve.order_n as f64;
        let fb_size = (n_f.powf(0.14).round() as usize).clamp(8, 32);
        let lp_window = (0.82 * n_f.sqrt()) as u64;
        let mut rng = SplitMix64::new(0x7777_1111_2026 ^ curve.p);

        for &num_t in &[1usize, 4, 16, 64] {
            let targets: Vec<AffinePt> = (0..num_t)
                .map(|_| {
                    let k = 1 + rng.next_range(curve.order_n - 1);
                    curve.mul(curve.gen_g, k)
                })
                .collect();
            // Optimal K* = min(0.40*sqrt(n), max(sqrt(2*|B|*|L|), sqrt(0.41*N)*n^0.25))
            let l_est = 0.41 * n_f.sqrt();
            let k_min = (2.0 * (fb_size as f64) * l_est).sqrt();
            let k_opt = (0.41 * (num_t as f64)).sqrt() * n_f.powf(0.25);
            let k_target = k_opt.max(k_min).min(0.38 * n_f.sqrt()) as usize;

            let mt = solve_multitarget_shared_reservoir_2lp(
                curve,
                &targets,
                fb_size,
                lp_window,
                k_target,
                0xABCD_0000 ^ (num_t as u64),
            )
            .expect("multi-target solve");
            assert_eq!(mt.verified_count, num_t);
            let eff_exp = mt.amortized_muls_per_target.log2() / n_f.log2();
            println!(
                "  {} | N={:2} | K_active={:4} | amortized={:.3e} muls/tgt (n^{:.4}) | verified={}/{} | {:.3}s",
                curve.name,
                num_t,
                mt.offline_active_lps,
                mt.amortized_muls_per_target,
                eff_exp,
                mt.verified_count,
                num_t,
                mt.wall_secs
            );
            mt_json.push(format!(
                "    {{\"curve\":\"{}\",\"n\":{},\"num_targets\":{},\"k_active\":{},\"amortized_muls_per_target\":{:.1},\"effective_exp\":{:.4},\"verified\":{},\"wall_secs\":{:.6}}}",
                curve.name, curve.order_n, num_t, mt.offline_active_lps, mt.amortized_muls_per_target, eff_exp, mt.verified_count, mt.wall_secs
            ));
        }
    }

    // Experiment 3: L(4O) Vieta-Pencil s_1-Inversion (r=2 Passive Roots) & Coppersmith S_m Barrier
    println!("\n=== Experiment 3: L(4O) Vieta-Pencil s_1-Inversion & Coppersmith S_m Barrier ===");
    let mut vieta_json = Vec::new();
    for curve in ladder.iter().take(4) {
        let n_f = curve.order_n as f64;
        let lp_window = (0.82 * n_f.sqrt()) as u64;
        let trials = (lp_window * 20).clamp(4000, 40_000);
        let aud = audit_l4o_vieta_pencil_s1_inversion(curve, lp_window, trials, 0x9999 ^ curve.p);
        assert_eq!(aud.verified_on_curve, aud.valid_2lp_edges);
        println!(
            "  {} | s1_trials={} | qr_passes={} | 2LP_edges={} (100% on-curve) | muls/edge={:.3e}",
            curve.name, aud.s1_trials, aud.qr_passes, aud.valid_2lp_edges, aud.muls_per_2lp_edge
        );
        vieta_json.push(format!(
            "    {{\"curve\":\"{}\",\"p\":{},\"lp_window\":{},\"s1_trials\":{},\"qr_passes\":{},\"valid_2lp_edges\":{},\"verified_on_curve\":{},\"muls_per_2lp_edge\":{:.1}}}",
            curve.name, aud.p, aud.lp_window, aud.s1_trials, aud.qr_passes, aud.valid_2lp_edges, aud.verified_on_curve, aud.muls_per_2lp_edge
        ));
    }

    let (beta_cop, beta_exist, obstructed) = verify_coppersmith_semaev_s3_bound();
    println!(
        "  Coppersmith S_3(e1,e2; xR) mod p: beta_max={:.6} < beta_exist={:.6} (obstructed={})",
        beta_cop, beta_exist, obstructed
    );

    let json = format!(
        "{{\n  \"alpha_4w\": {:.6},\n  \"r2_4w\": {:.6},\n  \"alpha_8w\": {:.6},\n  \"r2_8w\": {:.6},\n  \"alpha_0lp\": {:.6},\n  \"r2_0lp\": {:.6},\n  \"coppersmith_s3\": {{\"beta_max\": {:.6}, \"beta_exist\": {:.6}, \"obstructed\": {}}},\n  \"cold_ladder\": [\n{}\n  ],\n  \"multitarget\": [\n{}\n  ],\n  \"vieta_pencil\": [\n{}\n  ]\n}}\n",
        alpha_4w,
        r2_4w,
        alpha_8w,
        r2_8w,
        alpha_0lp,
        r2_0lp,
        beta_cop,
        beta_exist,
        obstructed,
        json_rows.join(",\n"),
        mt_json.join(",\n"),
        vieta_json.join(",\n"),
    );
    fs::write(out_dir.join("results.json"), json).expect("write results.json");
    println!("\nWrote {}", out_dir.join("results.json").display());
}
