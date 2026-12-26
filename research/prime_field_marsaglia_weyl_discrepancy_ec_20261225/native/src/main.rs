#![forbid(unsafe_code)]

use prime_marsaglia_weyl_ec::*;
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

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
                eprintln!("Unknown argument: {}", other);
                std::process::exit(2);
            }
        }
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_marsaglia_weyl_ec --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let t_global = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let seeds = SeedsManifest::parse(&seeds_text).expect("parse SEEDS.json");

    // ========================================================================
    // PANEL 1: Marsaglia Hyperplane & Coveyou-MacPherson Spectral Positive Control A
    // (24 Primes 12b..22b: F_p^+ additive, LCG small-a, LCG random-a)
    // ========================================================================
    let mut rng_p1_prime = SplitMix64::new(seeds.stream_p1_prime);
    let mut rng_p1_fp = SplitMix64::new(seeds.stream_p1_fp_plus);
    let mut rng_p1_sm = SplitMix64::new(seeds.stream_p1_lcg_small);
    let mut rng_p1_rd = SplitMix64::new(seeds.stream_p1_lcg_rand);

    let m_len = seeds.sequence_length;
    let mut p1_rows_json = Vec::new();
    let mut p1_fp_w_exact = 0usize;
    let mut p1_fp_rec_ok = 0usize;
    let mut p1_lcg_sm_w_exact = 0usize;
    let mut p1_lcg_sm_rec_ok = 0usize;
    let mut p1_lcg_rd_w_exact = 0usize;
    let mut p1_lcg_rd_rec_ok = 0usize;
    let mut p1_fp_occ16 = Vec::new();
    let mut p1_fp_chi2_16 = Vec::new();
    let mut p1_lcg_sm_occ16 = Vec::new();
    let mut p1_lcg_sm_chi2_16 = Vec::new();
    let mut p1_lcg_sm_w_vals = Vec::new();
    let mut p1_lcg_rd_w_vals = Vec::new();
    let mut p1_fp_w_vals = Vec::new();
    let mut p1_log2_p = Vec::new();
    let mut p1_fp_log2_ops30 = Vec::new();
    let mut p1_lcg_log2_ops30 = Vec::new();
    let mut p1_fp_wall_ms = Vec::new();
    let mut p1_lcg_wall_ms = Vec::new();

    for (idx, &bits) in seeds.panel1_prime_bits.iter().enumerate() {
        let p = sample_prime_bits(bits, &mut rng_p1_prime);
        let pf = p as f64;

        // (i) F_p^+ additive progression: x_j = (k0 + j)*g mod p
        let g = rng_p1_fp.gen_range(2, p - 1);
        let k0 = rng_p1_fp.gen_range(2, p - 1);
        let mut fp_xs = Vec::with_capacity(m_len + 2);
        for j in 0..(m_len + 2) as u64 {
            fp_xs.push(mod_mul(mod_add(k0, j, p), g, p));
        }
        let fp_w = weyl_sum_2d_direct(&fp_xs[..m_len + 1], p, -1, 1);
        if (fp_w - 1.0).abs() < 1e-9 {
            p1_fp_w_exact += 1;
        }
        let fp_pairs: Vec<(f64, f64)> = (0..m_len)
            .map(|j| (fp_xs[j] as f64 / pf, fp_xs[j + 1] as f64 / pf))
            .collect();
        let fp_g16 = grid_2d_audit(&fp_pairs, seeds.grid_fine);
        let t_fp = Instant::now();
        let (rec_k, fp_ops) = fp_plus_recover_1output(p, g, fp_xs[0]);
        let fp_ms = t_fp.elapsed().as_secs_f64() * 1000.0;
        let fp_ok = rec_k == Some(k0);
        if fp_ok {
            p1_fp_rec_ok += 1;
        }

        // (ii-a) LCG small multiplier a in [2, 8] (inside [-8, 8]^2 search box!)
        let a_sm = rng_p1_sm.gen_range(2, 9);
        let c_sm = rng_p1_sm.gen_range(1, p - 1);
        let mut x_sm = rng_p1_sm.gen_range(1, p - 1);
        // Avoid fixed point x1 == x0
        if mod_add(mod_mul(a_sm, x_sm, p), c_sm, p) == x_sm {
            x_sm = mod_add(x_sm, 1, p);
        }
        let mut lcg_sm_xs = Vec::with_capacity(m_len + 2);
        for _ in 0..(m_len + 2) {
            lcg_sm_xs.push(x_sm);
            x_sm = mod_add(mod_mul(a_sm, x_sm, p), c_sm, p);
        }
        let lcg_sm_w = weyl_sum_2d_direct(&lcg_sm_xs[..m_len + 1], p, -(a_sm as i64), 1);
        let lcg_sm_dual_norm = ((a_sm * a_sm + 1) as f64).sqrt();
        if (lcg_sm_w - 1.0).abs() < 1e-9 {
            p1_lcg_sm_w_exact += 1;
        }
        let lcg_sm_pairs: Vec<(f64, f64)> = (0..m_len)
            .map(|j| (lcg_sm_xs[j] as f64 / pf, lcg_sm_xs[j + 1] as f64 / pf))
            .collect();
        let lcg_sm_g16 = grid_2d_audit(&lcg_sm_pairs, seeds.grid_fine);
        let t_lcg = Instant::now();
        let (rec_sm, lcg_ops) =
            lcg_recover_3output(p, lcg_sm_xs[0], lcg_sm_xs[1], lcg_sm_xs[2]);
        let lcg_ms = t_lcg.elapsed().as_secs_f64() * 1000.0;
        let sm_ok = rec_sm == Some((a_sm, c_sm))
            && (0..m_len).all(|j| mod_add(mod_mul(a_sm, lcg_sm_xs[j], p), c_sm, p) == lcg_sm_xs[j + 1]);
        if sm_ok {
            p1_lcg_sm_rec_ok += 1;
        }

        // (ii-b) LCG random full-range multiplier a in [18, p-2] + Gauss-Lagrange short dual vector
        let a_rd = rng_p1_rd.gen_range(18, p - 1);
        let c_rd = rng_p1_rd.gen_range(1, p - 1);
        let mut x_rd = rng_p1_rd.gen_range(1, p - 1);
        if mod_add(mod_mul(a_rd, x_rd, p), c_rd, p) == x_rd {
            x_rd = mod_add(x_rd, 1, p);
        }
        let mut lcg_rd_xs = Vec::with_capacity(m_len + 2);
        for _ in 0..(m_len + 2) {
            lcg_rd_xs.push(x_rd);
            x_rd = mod_add(mod_mul(a_rd, x_rd, p), c_rd, p);
        }
        let (dh1, dh2) = lcg_dual_shortest_vector(p, a_rd);
        let lcg_rd_dual_norm = ((dh1 as f64).hypot(dh2 as f64)).max(1.0);
        let lcg_rd_w = weyl_sum_2d_direct(&lcg_rd_xs[..m_len + 1], p, dh1, dh2);
        if (lcg_rd_w - 1.0).abs() < 1e-9 {
            p1_lcg_rd_w_exact += 1;
        }
        let (rec_rd, _) = lcg_recover_3output(p, lcg_rd_xs[0], lcg_rd_xs[1], lcg_rd_xs[2]);
        let rd_ok = rec_rd == Some((a_rd, c_rd))
            && (0..m_len).all(|j| mod_add(mod_mul(a_rd, lcg_rd_xs[j], p), c_rd, p) == lcg_rd_xs[j + 1]);
        if rd_ok {
            p1_lcg_rd_rec_ok += 1;
        }

        p1_fp_occ16.push(fp_g16.occupancy_frac);
        p1_fp_chi2_16.push(fp_g16.chi2);
        p1_lcg_sm_occ16.push(lcg_sm_g16.occupancy_frac);
        p1_lcg_sm_chi2_16.push(lcg_sm_g16.chi2);
        p1_fp_w_vals.push(fp_w);
        p1_lcg_sm_w_vals.push(lcg_sm_w);
        p1_lcg_rd_w_vals.push(lcg_rd_w);
        p1_log2_p.push(pf.log2());
        p1_fp_log2_ops30.push((fp_ops.ops30() as f64).log2());
        p1_lcg_log2_ops30.push((lcg_ops.ops30() as f64).log2());
        p1_fp_wall_ms.push(fp_ms);
        p1_lcg_wall_ms.push(lcg_ms);

        p1_rows_json.push(format!(
            concat!(
                "{{",
                "\"idx\":{},\"bits\":{},\"p\":{},",
                "\"fp_plus\":{{\"g\":{},\"w_dual\":{:.8},\"occ16\":{:.6},\"chi2_16\":{:.2},\"recovered\":{},\"ops30\":{},\"wall_ms\":{:.6}}},",
                "\"lcg_small\":{{\"a\":{},\"dual_norm\":{:.4},\"w_dual\":{:.8},\"occ16\":{:.6},\"chi2_16\":{:.2},\"recovered\":{},\"ops30\":{},\"wall_ms\":{:.6}}},",
                "\"lcg_rand\":{{\"a\":{},\"dual_vec\":[{},{}],\"dual_norm\":{:.4},\"norm_over_sqrt_p\":{:.4},\"w_dual\":{:.8},\"recovered\":{}}}",
                "}}"
            ),
            idx, bits, p,
            g, fp_w, fp_g16.occupancy_frac, fp_g16.chi2, fp_ok, fp_ops.ops30(), fp_ms,
            a_sm, lcg_sm_dual_norm, lcg_sm_w, lcg_sm_g16.occupancy_frac, lcg_sm_g16.chi2, sm_ok, lcg_ops.ops30(), lcg_ms,
            a_rd, dh1, dh2, lcg_rd_dual_norm, lcg_rd_dual_norm / pf.sqrt(), lcg_rd_w, rd_ok
        ));
    }

    let p1_fp_ols = ols_fit(&p1_log2_p, &p1_fp_log2_ops30);
    let p1_lcg_ols = ols_fit(&p1_log2_p, &p1_lcg_log2_ops30);

    // ========================================================================
    // PANELS 2, 3, 4: 28 Cold Prime-Order E(F_p) Curves (12b..18b)
    // ========================================================================
    let mut rng_p2_curve = SplitMix64::new(seeds.stream_p2_curve);
    let mut rng_p2_off = SplitMix64::new(seeds.stream_p2_offsets);
    let mut rng_p3c_tgt = SplitMix64::new(seeds.stream_p3c_targets);
    let mut rng_p4_rho_t = SplitMix64::new(seeds.stream_p4_rho_targets);

    let pairs_n = seeds.pairs_per_curve;
    let mut curve_rows_json = Vec::new();

    // Panel 2 accumulators
    let mut p2_total_pairs = 0usize;
    let mut p2_s3_zero_ok = 0usize;
    let mut p2_s3_roots_ok = 0usize;

    // Panel 3A/3B accumulators
    let mut p3a_d1_vals = Vec::new();
    let mut p3a_occ8_vals = Vec::new();
    let mut p3a_occ16_vals = Vec::new();
    let mut p3a_chi2_8_vals = Vec::new();
    let mut p3a_chi2_16_vals = Vec::new();
    let mut p3a_d2_16_vals = Vec::new();
    let mut p3b_max_w2d_vals = Vec::new();
    let mut p3b_rms_w2d_vals = Vec::new();
    let mut p3b_max_w3d_vals = Vec::new();
    let mut p3b_rms_w3d_vals = Vec::new();
    let mut p3b_num_vec_2d = 0usize;
    let mut p3b_num_vec_3d = 0usize;
    let mut p3b_peaks_above_thresh = 0usize;

    // Panel 3C accumulators (pooled across 28,000 cold targets)
    let mut p3c_total_chains = 0usize;
    let mut p3c_sim_exact = 0usize;
    let mut p3c_feat_w2d_plus = Vec::with_capacity(28 * pairs_n);
    let mut p3c_feat_w2d_minus = Vec::with_capacity(28 * pairs_n);
    let mut p3c_feat_w3d_d2 = Vec::with_capacity(28 * pairs_n);
    let mut p3c_label_high = Vec::with_capacity(28 * pairs_n);
    let mut p3c_label_lsb = Vec::with_capacity(28 * pairs_n);
    let mut p3c_bins_w2d = Vec::with_capacity(28 * pairs_n);
    let mut p3c_bins_w3d = Vec::with_capacity(28 * pairs_n);
    let mut p3c_bins_k = Vec::with_capacity(28 * pairs_n);
    let mut p3c_curve_aucs = Vec::new();
    let mut p3c_curve_mis = Vec::new();

    // Panel 4 accumulators
    let mut p4_rho_total = 0usize;
    let mut p4_rho_verified = 0usize;
    let mut p4_rho_max_bytes = 0usize;
    let mut p4_rho_log2_n = Vec::new();
    let mut p4_rho_log2_ops30 = Vec::new();
    let mut p4_rho_log2_steps = Vec::new();
    let mut p4_rho_total_restarts = 0u64;
    let mut p4_rho_curve_mean_ops30 = Vec::new();
    let mut p4_rho_curve_mean_ms = Vec::new();
    let mut p4_spectral_solved = 0usize;
    let mut p4_s3_probe_solved = 0usize;
    let mut p4_s3_probe_steps_exact = 0usize;
    let mut p4_s3_probe_steps_checked = 0usize;

    for (cidx, &bits) in seeds.panel2_curve_bits.iter().enumerate() {
        let curve = sample_cold_prime_order_curve(bits, &mut rng_p2_curve);
        let p = curve.p;
        let pf = p as f64;
        let n = curve.order;
        let nf = n as f64;
        let gx = match curve.gen {
            Point::Aff(x, _) => x,
            Point::Inf => unreachable!(),
        };

        // Cold starting offset k0 avoiding {0, 1, -1, -2} across [k0-1, k0+pairs_n+2]
        let k0 = rng_p2_off.gen_range(10, n - (pairs_n as u64) - 10);

        // Generate consecutive points [k0 - 1]G .. [k0 + pairs_n + 2]G
        let mut pts = Vec::with_capacity(pairs_n + 4);
        let mut cur = curve.scalar_mul(k0 - 1, curve.gen);
        for _ in 0..(pairs_n + 4) {
            pts.push(cur);
            cur = curve.add(cur, curve.gen);
        }
        // xs_seq[j] = x([k0 + j]G) for j = 0 .. pairs_n + 2
        let mut xs_seq = Vec::with_capacity(pairs_n + 3);
        for pt in &pts[1..] {
            match *pt {
                Point::Aff(x, _) => xs_seq.push(x),
                Point::Inf => panic!("unexpected Inf in cold window"),
            }
        }
        let x_before_k0 = match pts[0] {
            Point::Aff(x, _) => x,
            Point::Inf => panic!("unexpected Inf at k0-1"),
        };

        // --- Panel 2: Exact S_3 curve incidence & O(1) quadratic root prediction ---
        let mut c_s3_zero = 0usize;
        let mut c_s3_roots = 0usize;
        let mut s3_ops = FieldOps::default();
        for j in 0..pairs_n {
            let x_prev = if j == 0 { x_before_k0 } else { xs_seq[j - 1] };
            let x_cur = xs_seq[j];
            let x_next = xs_seq[j + 1];
            p2_total_pairs += 1;
            if curve.semaev_s3(x_cur, x_next, gx) == 0 {
                c_s3_zero += 1;
                p2_s3_zero_ok += 1;
            }
            if let Some(roots) = curve.solve_s3_roots(x_cur, gx, &mut s3_ops) {
                let mut exp_pair = (x_prev, x_next);
                if exp_pair.0 > exp_pair.1 {
                    exp_pair = (exp_pair.1, exp_pair.0);
                }
                if roots == exp_pair {
                    c_s3_roots += 1;
                    p2_s3_roots_ok += 1;
                }
            }
        }

        // --- Panel 3A: 1D Star Discrepancy & 2D Box-Grid Discrepancy/Occupancy ---
        let u1d: Vec<f64> = xs_seq[..pairs_n].iter().map(|&x| (x as f64) / pf).collect();
        let d1 = star_discrepancy_1d(&u1d);
        let u2d: Vec<(f64, f64)> = (0..pairs_n)
            .map(|j| ((xs_seq[j] as f64) / pf, (xs_seq[j + 1] as f64) / pf))
            .collect();
        let g8 = grid_2d_audit(&u2d, seeds.grid_coarse);
        let g16 = grid_2d_audit(&u2d, seeds.grid_fine);

        p3a_d1_vals.push(d1);
        p3a_occ8_vals.push(g8.occupancy_frac);
        p3a_occ16_vals.push(g16.occupancy_frac);
        p3a_chi2_8_vals.push(g8.chi2);
        p3a_chi2_16_vals.push(g16.chi2);
        p3a_d2_16_vals.push(g16.star_disc_2d_grid);

        // --- Panel 3B: 2D & 3D Dual-Lattice Weyl Trigonometric Spectral Audit ---
        let scan2 = weyl_scan_2d(&xs_seq[..pairs_n + 1], p, seeds.weyl_2d_bound);
        let scan3 = weyl_scan_3d(&xs_seq[..pairs_n + 2], p, seeds.weyl_3d_bound);
        p3b_num_vec_2d = scan2.num_vectors;
        p3b_num_vec_3d = scan3.num_vectors;
        p3b_max_w2d_vals.push(scan2.max_abs_w);
        p3b_rms_w2d_vals.push(scan2.rms_w);
        p3b_max_w3d_vals.push(scan3.max_abs_w);
        p3b_rms_w3d_vals.push(scan3.rms_w);
        if scan2.max_abs_w > seeds.spectral_peak_threshold
            || scan3.max_abs_w > seeds.spectral_peak_threshold
        {
            p3b_peaks_above_thresh += 1;
        }

        // --- Panel 3C: Pure-(G, Q) Next-State Simulation & Zero k-Leakage Audit ---
        let mut c_sim_ok = 0usize;
        let mut c_scores = Vec::with_capacity(pairs_n);
        let mut c_labels = Vec::with_capacity(pairs_n);
        let mut c_xbins = Vec::with_capacity(pairs_n);
        let mut c_kbins = Vec::with_capacity(pairs_n);
        let nb = seeds.mi_bins;
        for _ in 0..pairs_n {
            let kt = rng_p3c_tgt.gen_range(5, n - 5);
            let q = curve.scalar_mul(kt, curve.gen);
            // Pure-(G, Q) simulation without using kt:
            let sim_q1 = curve.add(q, curve.gen);
            let sim_q2 = curve.add(sim_q1, curve.gen);
            // Ground truth via secret scalar:
            let true_q1 = curve.scalar_mul(kt + 1, curve.gen);
            let true_q2 = curve.scalar_mul(kt + 2, curve.gen);
            p3c_total_chains += 1;
            if let (
                Point::Aff(x0, _),
                Point::Aff(sx1, _),
                Point::Aff(sx2, _),
                Point::Aff(tx1, _),
                Point::Aff(tx2, _),
            ) = (q, sim_q1, sim_q2, true_q1, true_q2)
            {
                if sx1 == tx1 && sx2 == tx2 {
                    c_sim_ok += 1;
                    p3c_sim_exact += 1;
                }
                let f_plus = (std::f64::consts::TAU * (mod_add(x0, sx1, p) as f64) / pf).cos();
                let f_minus = (std::f64::consts::TAU * (mod_sub(sx1, x0, p) as f64) / pf).cos();
                let d2_mod = mod_sub(mod_add(x0, sx2, p), mod_add(sx1, sx1, p), p);
                let f_3d = (std::f64::consts::TAU * (d2_mod as f64) / pf).cos();
                let lbl_hi = kt >= n / 2;
                let lbl_lsb = (kt & 1) == 1;
                let bx2 = (((f_minus + 1.0) * 0.5 * (nb as f64)).floor() as usize).min(nb - 1);
                let bx3 = (((f_3d + 1.0) * 0.5 * (nb as f64)).floor() as usize).min(nb - 1);
                let bk = (((kt as f64 / nf) * (nb as f64)).floor() as usize).min(nb - 1);

                p3c_feat_w2d_plus.push(f_plus);
                p3c_feat_w2d_minus.push(f_minus);
                p3c_feat_w3d_d2.push(f_3d);
                p3c_label_high.push(lbl_hi);
                p3c_label_lsb.push(lbl_lsb);
                p3c_bins_w2d.push(bx2);
                p3c_bins_w3d.push(bx3);
                p3c_bins_k.push(bk);

                c_scores.push(f_minus);
                c_labels.push(lbl_hi);
                c_xbins.push(bx2);
                c_kbins.push(bk);
            }
        }
        let c_auc = roc_auc(&c_scores, &c_labels);
        let c_mi = mi_bc_bits(&c_xbins, &c_kbins, nb);
        p3c_curve_aucs.push(c_auc);
        p3c_curve_mis.push(c_mi);

        // --- Panel 4: Live Benchmarks (W=16 Pollard rho x 4 targets + 2 cold probes) ---
        let mut c_rho_ops30 = 0u64;
        let mut c_rho_steps = 0u64;
        let mut c_rho_ms = 0.0f64;
        let mut c_rho_ok = 0usize;
        let mut primary_q = Point::Inf;
        for ti in 0..seeds.rho_targets_per_curve {
            let kt = rng_p4_rho_t.gen_range(10, n - 10);
            let qt = curve.scalar_mul(kt, curve.gen);
            if ti == 0 {
                primary_q = qt;
            }
            let wseed = seeds
                .stream_p4_rho_walks
                .wrapping_add((cidx as u64) * 100 + (ti as u64));
            let rres = pollard_rho_w16_neg(&curve, qt, wseed);
            p4_rho_total += 1;
            if rres.verified && rres.recovered_k == kt {
                p4_rho_verified += 1;
                c_rho_ok += 1;
            }
            p4_rho_max_bytes = p4_rho_max_bytes.max(rres.peak_bytes);
            p4_rho_total_restarts += rres.restarts;
            p4_rho_log2_n.push(nf.log2());
            p4_rho_log2_ops30.push((rres.ops.ops30() as f64).log2());
            p4_rho_log2_steps.push((rres.steps.max(1) as f64).log2());
            c_rho_ops30 += rres.ops.ops30();
            c_rho_steps += rres.steps;
            c_rho_ms += rres.wall_ms;
        }
        let c_rho_mean_ops = (c_rho_ops30 as f64) / (seeds.rho_targets_per_curve as f64);
        let c_rho_mean_steps = (c_rho_steps as f64) / (seeds.rho_targets_per_curve as f64);
        let c_rho_mean_ms = c_rho_ms / (seeds.rho_targets_per_curve as f64);
        p4_rho_curve_mean_ops30.push(c_rho_mean_ops);
        p4_rho_curve_mean_ms.push(c_rho_mean_ms);

        // Cold spectral probe (uses primary window)
        let (sp_solved, sp_peak, sp_ops, sp_ms) = cold_ec_marsaglia_spectral_probe(
            &xs_seq[..pairs_n + 2],
            p,
            seeds.weyl_2d_bound,
            seeds.weyl_3d_bound,
            seeds.spectral_peak_threshold,
        );
        if sp_solved {
            p4_spectral_solved += 1;
        }

        // Cold S_3 orbit extrapolation probe on primary cold target
        // Ensure target is cold (distance > 2*N^{1/4} from 0 and G; already holds for almost all random targets,
        // and we test it directly on primary_q!).
        let (s3p_solved, s3p_exact, s3p_checked, s3p_ops, s3p_ms) =
            cold_ec_s3_orbit_extrapolation_probe(&curve, primary_q);
        if s3p_solved {
            p4_s3_probe_solved += 1;
        }
        p4_s3_probe_steps_exact += s3p_exact;
        p4_s3_probe_steps_checked += s3p_checked;

        curve_rows_json.push(format!(
            concat!(
                "{{",
                "\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},",
                "\"p2\":{{\"pairs\":{},\"s3_zero\":{},\"s3_roots_ok\":{}}},",
                "\"p3a\":{{\"d1\":{:.6},\"occ8\":{:.6},\"chi2_8\":{:.2},\"occ16\":{:.6},\"chi2_16\":{:.2},\"d2_16\":{:.6}}},",
                "\"p3b\":{{\"max_w2d\":{:.6},\"rms_w2d\":{:.6},\"argmax_2d\":[{},{}],\"max_w3d\":{:.6},\"rms_w3d\":{:.6},\"argmax_3d\":[{},{},{}]}},",
                "\"p3c\":{{\"sim_exact\":{},\"auc_w2d_high\":{:.6},\"mi_bc_bits\":{:.6}}},",
                "\"p4\":{{\"rho_ok\":{},\"rho_mean_ops30\":{:.1},\"rho_mean_steps\":{:.1},\"rho_mean_ms\":{:.4},\"spectral_solved\":{},\"spectral_peak\":{:.6},\"spectral_ops\":{},\"spectral_ms\":{:.4},\"s3_probe_solved\":{},\"s3_probe_exact\":{},\"s3_probe_checked\":{},\"s3_probe_ops30\":{},\"s3_probe_ms\":{:.4}}}",
                "}}"
            ),
            cidx, bits, p, curve.a, curve.b, n,
            pairs_n, c_s3_zero, c_s3_roots,
            d1, g8.occupancy_frac, g8.chi2, g16.occupancy_frac, g16.chi2, g16.star_disc_2d_grid,
            scan2.max_abs_w, scan2.rms_w, scan2.argmax_h.0, scan2.argmax_h.1,
            scan3.max_abs_w, scan3.rms_w, scan3.argmax_h.0, scan3.argmax_h.1, scan3.argmax_h.2,
            c_sim_ok, c_auc, c_mi,
            c_rho_ok, c_rho_mean_ops, c_rho_mean_steps, c_rho_mean_ms,
            sp_solved, sp_peak, sp_ops, sp_ms,
            s3p_solved, s3p_exact, s3p_checked, s3p_ops.ops30(), s3p_ms
        ));
    }

    // Summary statistics across all panels
    let (p1_fp_occ16_mean, _) = mean_std(&p1_fp_occ16);
    let (p1_fp_chi2_mean, _) = mean_std(&p1_fp_chi2_16);
    let (p1_lcg_sm_occ16_mean, _) = mean_std(&p1_lcg_sm_occ16);
    let (p1_lcg_sm_chi2_mean, _) = mean_std(&p1_lcg_sm_chi2_16);
    let (p1_fp_w_mean, _) = mean_std(&p1_fp_w_vals);
    let (p1_lcg_sm_w_mean, _) = mean_std(&p1_lcg_sm_w_vals);
    let (p1_lcg_rd_w_mean, _) = mean_std(&p1_lcg_rd_w_vals);

    let (p3a_d1_mean, p3a_d1_std) = mean_std(&p3a_d1_vals);
    let p3a_d1_max = p3a_d1_vals.iter().copied().fold(0.0f64, f64::max);
    let (p3a_occ8_mean, _) = mean_std(&p3a_occ8_vals);
    let p3a_occ8_min = p3a_occ8_vals.iter().copied().fold(1.0f64, f64::min);
    let (p3a_occ16_mean, _) = mean_std(&p3a_occ16_vals);
    let p3a_occ16_min = p3a_occ16_vals.iter().copied().fold(1.0f64, f64::min);
    let (p3a_chi2_8_mean, _) = mean_std(&p3a_chi2_8_vals);
    let (p3a_chi2_16_mean, _) = mean_std(&p3a_chi2_16_vals);
    let (p3a_d2_16_mean, _) = mean_std(&p3a_d2_16_vals);

    let (p3b_w2d_mean, p3b_w2d_std) = mean_std(&p3b_max_w2d_vals);
    let p3b_w2d_max = p3b_max_w2d_vals.iter().copied().fold(0.0f64, f64::max);
    let (p3b_rms2d_mean, _) = mean_std(&p3b_rms_w2d_vals);
    let (p3b_w3d_mean, p3b_w3d_std) = mean_std(&p3b_max_w3d_vals);
    let p3b_w3d_max = p3b_max_w3d_vals.iter().copied().fold(0.0f64, f64::max);
    let (p3b_rms3d_mean, _) = mean_std(&p3b_rms_w3d_vals);
    let p3b_sep_sigma_2d = if p3b_w2d_std > 1e-12 {
        (1.0 - p3b_w2d_mean) / p3b_w2d_std
    } else {
        0.0
    };
    let p3b_sep_sigma_3d = if p3b_w3d_std > 1e-12 {
        (1.0 - p3b_w3d_mean) / p3b_w3d_std
    } else {
        0.0
    };

    let p3c_pooled_auc_w2d_plus_hi = roc_auc(&p3c_feat_w2d_plus, &p3c_label_high);
    let p3c_pooled_auc_w2d_minus_hi = roc_auc(&p3c_feat_w2d_minus, &p3c_label_high);
    let p3c_pooled_auc_w3d_hi = roc_auc(&p3c_feat_w3d_d2, &p3c_label_high);
    let p3c_pooled_auc_w2d_lsb = roc_auc(&p3c_feat_w2d_minus, &p3c_label_lsb);
    let p3c_pooled_mi_2d = mi_bc_bits(&p3c_bins_w2d, &p3c_bins_k, seeds.mi_bins);
    let p3c_pooled_mi_3d = mi_bc_bits(&p3c_bins_w3d, &p3c_bins_k, seeds.mi_bins);
    let (p3c_curve_auc_mean, _) = mean_std(&p3c_curve_aucs);
    let (p3c_curve_mi_mean, _) = mean_std(&p3c_curve_mis);

    let p4_rho_ops30_ols = ols_fit(&p4_rho_log2_n, &p4_rho_log2_ops30);
    let p4_rho_steps_ols = ols_fit(&p4_rho_log2_n, &p4_rho_log2_steps);
    let wall_s = t_global.elapsed().as_secs_f64();

    let mut out = String::new();
    let _ = writeln!(out, "{{");
    let _ = writeln!(
        out,
        "  \"study_id\": \"PRIME-MARSAGLIA-HYPERPLANE-WEYL-DISCREPANCY-SPECTRAL-EC-20261225\","
    );
    let _ = writeln!(out, "  \"expspec_id\": \"EXP-PVDC-001\",");
    let _ = writeln!(out, "  \"wall_s\": {:.6},", wall_s);
    let _ = writeln!(out, "  \"panel1_summary\": {{");
    let _ = writeln!(out, "    \"total_primes\": {},", seeds.panel1_prime_bits.len());
    let _ = writeln!(out, "    \"fp_plus_w_exact\": {},", p1_fp_w_exact);
    let _ = writeln!(out, "    \"fp_plus_recovered\": {},", p1_fp_rec_ok);
    let _ = writeln!(out, "    \"fp_plus_mean_w_dual\": {:.8},", p1_fp_w_mean);
    let _ = writeln!(out, "    \"fp_plus_mean_occ16\": {:.6},", p1_fp_occ16_mean);
    let _ = writeln!(out, "    \"fp_plus_mean_chi2_16\": {:.2},", p1_fp_chi2_mean);
    let _ = writeln!(out, "    \"lcg_small_w_exact\": {},", p1_lcg_sm_w_exact);
    let _ = writeln!(out, "    \"lcg_small_recovered\": {},", p1_lcg_sm_rec_ok);
    let _ = writeln!(out, "    \"lcg_small_mean_w_dual\": {:.8},", p1_lcg_sm_w_mean);
    let _ = writeln!(out, "    \"lcg_small_mean_occ16\": {:.6},", p1_lcg_sm_occ16_mean);
    let _ = writeln!(out, "    \"lcg_small_mean_chi2_16\": {:.2},", p1_lcg_sm_chi2_mean);
    let _ = writeln!(out, "    \"lcg_rand_w_exact\": {},", p1_lcg_rd_w_exact);
    let _ = writeln!(out, "    \"lcg_rand_recovered\": {},", p1_lcg_rd_rec_ok);
    let _ = writeln!(out, "    \"lcg_rand_mean_w_dual\": {:.8},", p1_lcg_rd_w_mean);
    let _ = writeln!(
        out,
        "    \"fp_plus_ops30_ols\": {{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"n\":{}}},",
        p1_fp_ols.slope, p1_fp_ols.intercept, p1_fp_ols.r2, p1_fp_ols.ci_low, p1_fp_ols.ci_high, p1_fp_ols.n
    );
    let _ = writeln!(
        out,
        "    \"lcg_ops30_ols\": {{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"n\":{}}}",
        p1_lcg_ols.slope, p1_lcg_ols.intercept, p1_lcg_ols.r2, p1_lcg_ols.ci_low, p1_lcg_ols.ci_high, p1_lcg_ols.n
    );
    let _ = writeln!(out, "  }},");

    let _ = writeln!(out, "  \"panel2_summary\": {{");
    let _ = writeln!(out, "    \"total_curves\": {},", seeds.panel2_curve_bits.len());
    let _ = writeln!(out, "    \"total_pairs\": {},", p2_total_pairs);
    let _ = writeln!(out, "    \"s3_zero_verified\": {},", p2_s3_zero_ok);
    let _ = writeln!(out, "    \"s3_roots_verified\": {}", p2_s3_roots_ok);
    let _ = writeln!(out, "  }},");

    let _ = writeln!(out, "  \"panel3_summary\": {{");
    let _ = writeln!(out, "    \"p3a_d1_mean\": {:.6},", p3a_d1_mean);
    let _ = writeln!(out, "    \"p3a_d1_std\": {:.6},", p3a_d1_std);
    let _ = writeln!(out, "    \"p3a_d1_max\": {:.6},", p3a_d1_max);
    let _ = writeln!(out, "    \"p3a_occ8_mean\": {:.6},", p3a_occ8_mean);
    let _ = writeln!(out, "    \"p3a_occ8_min\": {:.6},", p3a_occ8_min);
    let _ = writeln!(out, "    \"p3a_occ16_mean\": {:.6},", p3a_occ16_mean);
    let _ = writeln!(out, "    \"p3a_occ16_min\": {:.6},", p3a_occ16_min);
    let _ = writeln!(out, "    \"p3a_chi2_8_mean\": {:.2},", p3a_chi2_8_mean);
    let _ = writeln!(out, "    \"p3a_chi2_16_mean\": {:.2},", p3a_chi2_16_mean);
    let _ = writeln!(out, "    \"p3a_d2_16_mean\": {:.6},", p3a_d2_16_mean);
    let _ = writeln!(out, "    \"p3b_num_vec_2d\": {},", p3b_num_vec_2d);
    let _ = writeln!(out, "    \"p3b_num_vec_3d\": {},", p3b_num_vec_3d);
    let _ = writeln!(out, "    \"p3b_max_w2d_mean\": {:.6},", p3b_w2d_mean);
    let _ = writeln!(out, "    \"p3b_max_w2d_std\": {:.6},", p3b_w2d_std);
    let _ = writeln!(out, "    \"p3b_max_w2d_global_max\": {:.6},", p3b_w2d_max);
    let _ = writeln!(out, "    \"p3b_rms_w2d_mean\": {:.6},", p3b_rms2d_mean);
    let _ = writeln!(out, "    \"p3b_max_w3d_mean\": {:.6},", p3b_w3d_mean);
    let _ = writeln!(out, "    \"p3b_max_w3d_std\": {:.6},", p3b_w3d_std);
    let _ = writeln!(out, "    \"p3b_max_w3d_global_max\": {:.6},", p3b_w3d_max);
    let _ = writeln!(out, "    \"p3b_rms_w3d_mean\": {:.6},", p3b_rms3d_mean);
    let _ = writeln!(out, "    \"p3b_sep_sigma_2d\": {:.2},", p3b_sep_sigma_2d);
    let _ = writeln!(out, "    \"p3b_sep_sigma_3d\": {:.2},", p3b_sep_sigma_3d);
    let _ = writeln!(out, "    \"p3b_peaks_above_thresh\": {},", p3b_peaks_above_thresh);
    let _ = writeln!(out, "    \"p3c_total_chains\": {},", p3c_total_chains);
    let _ = writeln!(out, "    \"p3c_sim_exact\": {},", p3c_sim_exact);
    let _ = writeln!(out, "    \"p3c_pooled_auc_w2d_plus_hi\": {:.6},", p3c_pooled_auc_w2d_plus_hi);
    let _ = writeln!(out, "    \"p3c_pooled_auc_w2d_minus_hi\": {:.6},", p3c_pooled_auc_w2d_minus_hi);
    let _ = writeln!(out, "    \"p3c_pooled_auc_w3d_hi\": {:.6},", p3c_pooled_auc_w3d_hi);
    let _ = writeln!(out, "    \"p3c_pooled_auc_w2d_lsb\": {:.6},", p3c_pooled_auc_w2d_lsb);
    let _ = writeln!(out, "    \"p3c_pooled_mi_2d_bits\": {:.6},", p3c_pooled_mi_2d);
    let _ = writeln!(out, "    \"p3c_pooled_mi_3d_bits\": {:.6},", p3c_pooled_mi_3d);
    let _ = writeln!(out, "    \"p3c_curve_auc_mean\": {:.6},", p3c_curve_auc_mean);
    let _ = writeln!(out, "    \"p3c_curve_mi_mean_bits\": {:.6}", p3c_curve_mi_mean);
    let _ = writeln!(out, "  }},");

    let _ = writeln!(out, "  \"panel4_summary\": {{");
    let _ = writeln!(out, "    \"lcg_o1_solved\": {},", p1_lcg_sm_rec_ok);
    let _ = writeln!(out, "    \"fp_plus_o1_solved\": {},", p1_fp_rec_ok);
    let _ = writeln!(out, "    \"rho_total\": {},", p4_rho_total);
    let _ = writeln!(out, "    \"rho_verified\": {},", p4_rho_verified);
    let _ = writeln!(out, "    \"rho_max_peak_bytes\": {},", p4_rho_max_bytes);
    let _ = writeln!(out, "    \"rho_total_restarts\": {},", p4_rho_total_restarts);
    let _ = writeln!(
        out,
        "    \"rho_ops30_ols\": {{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"n\":{}}},",
        p4_rho_ops30_ols.slope, p4_rho_ops30_ols.intercept, p4_rho_ops30_ols.r2,
        p4_rho_ops30_ols.ci_low, p4_rho_ops30_ols.ci_high, p4_rho_ops30_ols.n
    );
    let _ = writeln!(
        out,
        "    \"rho_steps_ols\": {{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"n\":{}}},",
        p4_rho_steps_ols.slope, p4_rho_steps_ols.intercept, p4_rho_steps_ols.r2,
        p4_rho_steps_ols.ci_low, p4_rho_steps_ols.ci_high, p4_rho_steps_ols.n
    );
    let _ = writeln!(out, "    \"cold_spectral_probe_solved\": {},", p4_spectral_solved);
    let _ = writeln!(out, "    \"cold_s3_probe_solved\": {},", p4_s3_probe_solved);
    let _ = writeln!(out, "    \"cold_s3_probe_steps_exact\": {},", p4_s3_probe_steps_exact);
    let _ = writeln!(out, "    \"cold_s3_probe_steps_checked\": {}", p4_s3_probe_steps_checked);
    let _ = writeln!(out, "  }},");

    let _ = writeln!(out, "  \"panel1_rows\": [");
    for (idx, row) in p1_rows_json.iter().enumerate() {
        let comma = if idx + 1 < p1_rows_json.len() { "," } else { "" };
        let _ = writeln!(out, "    {}{}", row, comma);
    }
    let _ = writeln!(out, "  ],");

    let _ = writeln!(out, "  \"curve_rows\": [");
    for (idx, row) in curve_rows_json.iter().enumerate() {
        let comma = if idx + 1 < curve_rows_json.len() { "," } else { "" };
        let _ = writeln!(out, "    {}{}", row, comma);
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    fs::write(&out_path, &out).expect("write results.json");

    println!(
        "Wave 96A complete in {:.3}s | P1: FP+ {}/24, LCG-sm {}/24, LCG-rd {}/24 (|W|=1.0000) | P2: S3 {}/{}, roots {}/{} | P3: D1={:.4}, occ16={:.3}, maxW2D={:.4} ({:.1}s), maxW3D={:.4} ({:.1}s), sim {}/{}, AUC={:.4}, MI={:.5}b | P4: rho {}/{} (slope {:.4}), spec {}/28, s3p {}/28",
        wall_s,
        p1_fp_rec_ok,
        p1_lcg_sm_rec_ok,
        p1_lcg_rd_rec_ok,
        p2_s3_zero_ok,
        p2_total_pairs,
        p2_s3_roots_ok,
        p2_total_pairs,
        p3a_d1_mean,
        p3a_occ16_mean,
        p3b_w2d_mean,
        p3b_sep_sigma_2d,
        p3b_w3d_mean,
        p3b_sep_sigma_3d,
        p3c_sim_exact,
        p3c_total_chains,
        p3c_pooled_auc_w2d_minus_hi,
        p3c_pooled_mi_2d,
        p4_rho_verified,
        p4_rho_total,
        p4_rho_ops30_ols.slope,
        p4_spectral_solved,
        p4_s3_probe_solved,
    );
}
