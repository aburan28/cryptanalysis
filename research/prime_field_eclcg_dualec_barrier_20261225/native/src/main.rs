#![forbid(unsafe_code)]

use prime_eclcg_dualec::{
    compute_eclcg_rr_nullspace, discrete_mi_bits, generate_prime_order_curve, linear_relation_lll,
    pollard_rho_w16, run_dual_ec_state_exhaustion, run_dual_ec_trapdoor_instance,
    run_eclcg_recovery_instance, stream_stats, sub_mod, DualEcParams, Point, SplitMix64,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// ============================================================================
// Minimal zero-dep parser for SEEDS.json (extracts named u64 fields & u32 arrays)
// ============================================================================

fn extract_u64_map(src: &str) -> HashMap<String, u64> {
    let mut map = HashMap::new();
    for line in src.lines() {
        let t = line.trim();
        if let Some(colon) = t.find(':') {
            let key_part = t[..colon].trim().trim_matches('"');
            let val_part = t[colon + 1..].trim().trim_end_matches(',').trim();
            if let Ok(v) = val_part.parse::<u64>() {
                map.insert(key_part.to_string(), v);
            }
        }
    }
    map
}

fn extract_u32_array(src: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{}\"", key);
    let pos = src.find(&needle).expect("missing key in SEEDS.json");
    let after = &src[pos + needle.len()..];
    let lb = after.find('[').expect("missing '['");
    let rb = after[lb..].find(']').expect("missing ']'");
    let body = &after[lb + 1..lb + rb];
    body.split(',')
        .filter_map(|s| s.trim().parse::<u32>().ok())
        .collect()
}

fn mean(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

fn std_sample(xs: &[f64]) -> f64 {
    if xs.len() < 2 {
        return 0.0;
    }
    let m = mean(xs);
    let var = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / ((xs.len() - 1) as f64);
    var.sqrt()
}

fn geom_mean(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        return 0.0;
    }
    let s: f64 = xs.iter().map(|&x| x.max(1e-18).ln()).sum();
    (s / (xs.len() as f64)).exp()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut out_path = PathBuf::from("results.json");
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = PathBuf::from(&args[i]);
            }
            "--out" => {
                i += 1;
                out_path = PathBuf::from(&args[i]);
            }
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let seeds = extract_u64_map(&seeds_text);
    let p1a_bits = extract_u32_array(&seeds_text, "panel1a_bit_schedule");
    let p1a_ells = extract_u32_array(&seeds_text, "truncation_lsbs");
    let p1b_bits = extract_u32_array(&seeds_text, "panel1b_bit_schedule");
    let p1b_dims = extract_u32_array(&seeds_text, "window_dims");
    let p2_bits = extract_u32_array(&seeds_text, "panel2_bit_schedule");
    let p2_truncs = extract_u32_array(&seeds_text, "trapdoor_trunc_bits");

    let targets_per_curve = *seeds.get("targets_per_curve").unwrap_or(&64) as usize;
    let null_reps_1b = *seeds.get("null_replicates_per_cell").unwrap_or(&8) as usize;
    let mi_perm_reps = *seeds.get("mi_perm_replicates").unwrap_or(&200) as usize;
    let stream_blocks = *seeds.get("stream_blocks").unwrap_or(&64) as usize;
    let stream_trunc = *seeds.get("stream_trunc_bits").unwrap_or(&2) as u32;
    let stream_null_reps = *seeds.get("stream_null_replicates").unwrap_or(&32) as usize;
    let rho_targets_per_curve = *seeds.get("rho_targets_per_curve").unwrap_or(&4) as usize;

    // ========================================================================
    // PANEL 1A: Live EC-LCG Riemann-Roch / S_3 Multilinear LLL State Recovery
    // ========================================================================
    let mut rng_1a_curve = SplitMix64::new(seeds["panel1a_curve_gen"]);
    let mut rng_1a_p0 = SplitMix64::new(seeds["panel1a_secret_p0"]);
    let mut rng_1a_rr = SplitMix64::new(seeds["panel1a_rr_samples"]);

    let mut p1a_rows = Vec::new();
    let mut p1a_curves = Vec::with_capacity(p1a_bits.len());
    for &b in &p1a_bits {
        p1a_curves.push(generate_prime_order_curve(b, &mut rng_1a_curve));
    }

    for (ci, curve) in p1a_curves.iter().enumerate() {
        let null_basis = compute_eclcg_rr_nullspace(curve, &mut rng_1a_rr);
        assert_eq!(null_basis.len(), 7, "Riemann-Roch nullity must equal 7");
        let k0 = rng_1a_p0.gen_range_inclusive(10, curve.order - 10);
        let p0 = curve.scalar_mul(k0, curve.gen);
        for &ell in &p1a_ells {
            let row = run_eclcg_recovery_instance(ci, curve, &null_basis, p0, ell, 0.99);
            p1a_rows.push(row);
        }
    }

    let p1a_l2_ok = p1a_rows
        .iter()
        .filter(|r| r.ell == 2 && r.lsb_exact_match && r.point_p0_exact_match)
        .count();
    let p1a_l4_ok = p1a_rows
        .iter()
        .filter(|r| r.ell == 4 && r.lsb_exact_match && r.point_p0_exact_match)
        .count();
    let p1a_l6_ok = p1a_rows
        .iter()
        .filter(|r| r.ell == 6 && r.lsb_exact_match && r.point_p0_exact_match)
        .count();
    let p1a_l6_ge27_total = p1a_rows.iter().filter(|r| r.ell == 6 && r.bits >= 27).count();
    let p1a_l6_ge27_ok = p1a_rows
        .iter()
        .filter(|r| r.ell == 6 && r.bits >= 27 && r.lsb_exact_match && r.point_p0_exact_match)
        .count();
    let p1a_all_s3_ok = p1a_rows.iter().all(|r| r.s3_check_ok);

    // ========================================================================
    // PANEL 1B: ECDLP Full-Coordinate Trajectory & S_3-Difference LLL + MI Audit
    // ========================================================================
    let mut rng_1b_curve = SplitMix64::new(seeds["panel1b_curve_gen"]);
    let mut rng_1b_q = SplitMix64::new(seeds["panel1b_targets_q"]);
    let mut rng_1b_null = SplitMix64::new(seeds["panel1b_fp_null"]);
    let mut rng_1b_perm = SplitMix64::new(seeds["panel1b_mi_perm_null"]);

    let mut p1b_curves = Vec::with_capacity(p1b_bits.len());
    for &b in &p1b_bits {
        p1b_curves.push(generate_prime_order_curve(b, &mut rng_1b_curve));
    }

    // Track per-dim aggregated metrics and MI feature vectors across all 32*64 = 2048 targets
    struct DimStats {
        m: usize,
        traj_norms: Vec<f64>,
        diff_norms: Vec<f64>,
        null_norms: Vec<f64>,
        cell_z_traj: Vec<f64>,
        cell_z_diff: Vec<f64>,
        // MI feature pairs (feat_v, feat_k)
        v_mod4: Vec<usize>,
        k_mod4: Vec<usize>,
        v_qbin: Vec<usize>,
        k_qbin: Vec<usize>,
    }

    let mut dim_stats: Vec<DimStats> = p1b_dims
        .iter()
        .map(|&m| DimStats {
            m: m as usize,
            traj_norms: Vec::new(),
            diff_norms: Vec::new(),
            null_norms: Vec::new(),
            cell_z_traj: Vec::new(),
            cell_z_diff: Vec::new(),
            v_mod4: Vec::new(),
            k_mod4: Vec::new(),
            v_qbin: Vec::new(),
            k_qbin: Vec::new(),
        })
        .collect();

    let mut shift_invariance_checked = 0usize;
    let mut shift_invariance_exact = 0usize;

    for curve in &p1b_curves {
        // Exact algebraic shift-invariance verification of the EC-LCG RR ideal under P_0 -> P_0 + [Delta]G
        let rr_basis = compute_eclcg_rr_nullspace(curve, &mut rng_1b_null);
        for _ in 0..8 {
            let k_base = rng_1b_q.gen_range_inclusive(5, curve.order - 25);
            let delta_shift = rng_1b_q.gen_range_inclusive(1, 15);
            let q0 = curve.scalar_mul(k_base, curve.gen);
            let q_shifted = curve.add(q0, curve.scalar_mul(delta_shift, curve.gen));
            let q_direct = curve.scalar_mul(k_base + delta_shift, curve.gen);
            // Check both exact group shift equivariance AND exact vanishing of the SAME RR basis
            let mut eval_ok = q_shifted == q_direct;
            for pt in [q0, q_shifted] {
                let p1 = curve.add(pt, curve.gen);
                let p2 = curve.add(p1, curve.gen);
                let p3 = curve.add(p2, curve.gen);
                if let (
                    Point::Affine(x0, _),
                    Point::Affine(x1, _),
                    Point::Affine(x2, _),
                    Point::Affine(x3, _),
                ) = (pt, p1, p2, p3)
                {
                    let xs = [x0, x1, x2, x3];
                    for eq in &rr_basis {
                        let mut acc = 0u64;
                        for (idx_m, &mask) in prime_eclcg_dualec::RR_MASKS.iter().enumerate() {
                            let mut mon = 1u64;
                            for (bit, &xv) in xs.iter().enumerate() {
                                if ((mask >> bit) & 1) == 1 {
                                    mon = prime_eclcg_dualec::mul_mod(mon, xv, curve.p);
                                }
                            }
                            acc = prime_eclcg_dualec::add_mod(
                                acc,
                                prime_eclcg_dualec::mul_mod(eq[idx_m], mon, curve.p),
                                curve.p,
                            );
                        }
                        if acc != 0 {
                            eval_ok = false;
                        }
                    }
                } else {
                    eval_ok = false;
                }
            }
            shift_invariance_checked += 1;
            if eval_ok {
                shift_invariance_exact += 1;
            }
        }

        let max_m = *p1b_dims.iter().max().unwrap() as usize;
        // Sample `targets_per_curve` distinct scalar targets Q = [k]G
        let mut ks = Vec::with_capacity(targets_per_curve);
        let mut trajs_x: Vec<Vec<u64>> = Vec::with_capacity(targets_per_curve);
        for _ in 0..targets_per_curve {
            let k = rng_1b_q.gen_range_inclusive(2, curve.order - (max_m as u64) - 3);
            let mut cur = curve.scalar_mul(k, curve.gen);
            let mut xs = Vec::with_capacity(max_m + 1);
            for _ in 0..=max_m {
                let x = match cur {
                    Point::Affine(xv, _) => xv,
                    Point::Infinity => 0,
                };
                xs.push(x);
                cur = curve.add(cur, curve.gen);
            }
            ks.push(k);
            trajs_x.push(xs);
        }

        for ds in &mut dim_stats {
            let m = ds.m;
            // Random F_p^m vector null replicates for this (curve, m)
            let mut c_null = Vec::with_capacity(null_reps_1b);
            for _ in 0..null_reps_1b {
                let rv: Vec<u64> = (0..m)
                    .map(|_| rng_1b_null.gen_range_inclusive(1, curve.p - 1))
                    .collect();
                let (_, nrm) = linear_relation_lll(&rv, curve.p, 0.99);
                c_null.push(nrm);
                ds.null_norms.push(nrm);
            }
            let null_mu = mean(&c_null);
            let null_sd = std_sample(&c_null).max(1e-6);

            let mut c_traj = Vec::with_capacity(targets_per_curve);
            let mut c_diff = Vec::with_capacity(targets_per_curve);
            for (ti, xs) in trajs_x.iter().enumerate() {
                let (v_tr, nrm_tr) = linear_relation_lll(&xs[0..m], curve.p, 0.99);
                let diffs: Vec<u64> = (0..m)
                    .map(|j| sub_mod(xs[j + 1], xs[j], curve.p))
                    .collect();
                let (_, nrm_df) = linear_relation_lll(&diffs, curve.p, 0.99);
                c_traj.push(nrm_tr);
                c_diff.push(nrm_df);
                ds.traj_norms.push(nrm_tr);
                ds.diff_norms.push(nrm_df);

                let v0_m4 = v_tr[0].rem_euclid(4) as usize;
                let k_val = ks[ti];
                let k_m4 = (k_val % 4) as usize;
                let k_qb = (((k_val as f64) / (curve.order as f64)) * 4.0)
                    .floor()
                    .clamp(0.0, 3.0) as usize;
                let v_qb = if nrm_tr < null_mu - 0.674 * null_sd {
                    0
                } else if nrm_tr < null_mu {
                    1
                } else if nrm_tr < null_mu + 0.674 * null_sd {
                    2
                } else {
                    3
                };
                ds.v_mod4.push(v0_m4);
                ds.k_mod4.push(k_m4);
                ds.v_qbin.push(v_qb);
                ds.k_qbin.push(k_qb);
            }
            let z_tr = (mean(&c_traj) - null_mu) / (null_sd / (null_reps_1b as f64).sqrt());
            let z_df = (mean(&c_diff) - null_mu) / (null_sd / (null_reps_1b as f64).sqrt());
            ds.cell_z_traj.push(z_tr);
            ds.cell_z_diff.push(z_df);
        }
    }

    // Compute pooled statistics & MI permutation null Z-scores for each m in {4, 8, 12}
    struct DimSummary {
        m: usize,
        mean_traj: f64,
        mean_diff: f64,
        mean_null: f64,
        geom_ratio_traj: f64,
        geom_ratio_diff: f64,
        pooled_z_traj: f64,
        pooled_z_diff: f64,
        mi_mod4_raw: f64,
        mi_mod4_mm: f64,
        mi_mod4_perm_z: f64,
        mi_qbin_raw: f64,
        mi_qbin_mm: f64,
        mi_qbin_perm_z: f64,
    }

    let mut dim_summaries = Vec::new();
    for ds in &dim_stats {
        let m_tr = mean(&ds.traj_norms);
        let m_df = mean(&ds.diff_norms);
        let m_nu = mean(&ds.null_norms);
        let s_tr = std_sample(&ds.traj_norms);
        let s_df = std_sample(&ds.diff_norms);
        let s_nu = std_sample(&ds.null_norms);
        let n_tr = ds.traj_norms.len() as f64;
        let n_nu = ds.null_norms.len() as f64;
        let se_tr = (s_tr * s_tr / n_tr + s_nu * s_nu / n_nu).sqrt().max(1e-9);
        let se_df = (s_df * s_df / n_tr + s_nu * s_nu / n_nu).sqrt().max(1e-9);
        let pz_tr = (m_tr - m_nu) / se_tr;
        let pz_df = (m_df - m_nu) / se_df;

        let (mi_m4_raw, mi_m4_mm) = discrete_mi_bits(&ds.v_mod4, &ds.k_mod4, 4, 4);
        let (mi_qb_raw, mi_qb_mm) = discrete_mi_bits(&ds.v_qbin, &ds.k_qbin, 4, 4);

        // Permutation null for raw MI
        let mut perm_m4 = Vec::with_capacity(mi_perm_reps);
        let mut perm_qb = Vec::with_capacity(mi_perm_reps);
        let mut shuf_m4 = ds.k_mod4.clone();
        let mut shuf_qb = ds.k_qbin.clone();
        let len_n = shuf_m4.len();
        for _ in 0..mi_perm_reps {
            for j in (1..len_n).rev() {
                let r1 = rng_1b_perm.gen_range((j + 1) as u64) as usize;
                shuf_m4.swap(j, r1);
                let r2 = rng_1b_perm.gen_range((j + 1) as u64) as usize;
                shuf_qb.swap(j, r2);
            }
            perm_m4.push(discrete_mi_bits(&ds.v_mod4, &shuf_m4, 4, 4).0);
            perm_qb.push(discrete_mi_bits(&ds.v_qbin, &shuf_qb, 4, 4).0);
        }
        let z_m4 = (mi_m4_raw - mean(&perm_m4)) / std_sample(&perm_m4).max(1e-9);
        let z_qb = (mi_qb_raw - mean(&perm_qb)) / std_sample(&perm_qb).max(1e-9);

        dim_summaries.push(DimSummary {
            m: ds.m,
            mean_traj: m_tr,
            mean_diff: m_df,
            mean_null: m_nu,
            geom_ratio_traj: geom_mean(&ds.traj_norms) / geom_mean(&ds.null_norms),
            geom_ratio_diff: geom_mean(&ds.diff_norms) / geom_mean(&ds.null_norms),
            pooled_z_traj: pz_tr,
            pooled_z_diff: pz_df,
            mi_mod4_raw: mi_m4_raw,
            mi_mod4_mm: mi_m4_mm,
            mi_mod4_perm_z: z_m4,
            mi_qbin_raw: mi_qb_raw,
            mi_qbin_mm: mi_qb_mm,
            mi_qbin_perm_z: z_qb,
        });
    }

    // ========================================================================
    // PANEL 2: Live Dual_EC_DRBG Trapdoor Positive Control vs Trapdoor-Free Audit
    // ========================================================================
    let mut rng_2_curve = SplitMix64::new(seeds["panel2_curve_gen"]);
    let mut rng_2_e = SplitMix64::new(seeds["panel2_backdoor_e"]);
    let mut rng_2_s = SplitMix64::new(seeds["panel2_initial_state"]);
    let mut rng_2_null = SplitMix64::new(seeds["panel2_stream_null"]);
    let mut rng_2_rho_t = SplitMix64::new(seeds["panel2_rho_targets"]);
    let mut rng_2_rho_w = SplitMix64::new(seeds["panel2_rho_walks"]);

    let mut p2_trapdoor_rows = Vec::new();
    struct StreamCurveRow {
        curve_idx: usize,
        bits: u32,
        p: u64,
        order: u64,
        z_bias: f64,
        z_autocorr: f64,
        z_coll: f64,
        obs_bias: f64,
        obs_autocorr: f64,
        obs_coll: f64,
    }
    let mut p2_stream_rows = Vec::new();

    struct RhoCurveRow {
        curve_idx: usize,
        bits: u32,
        order: u64,
        backdoor_verified: bool,
        backdoor_ops: u64,
        solves: usize,
        verified: usize,
        mean_ops: f64,
        mean_s_rho: f64,
        total_restarts: u64,
    }
    let mut p2_rho_rows = Vec::new();

    struct ExhaustRow {
        curve_idx: usize,
        bits: u32,
        order: u64,
        found_exact: bool,
        exhaust_ops: u64,
        rho_backdoor_ops: u64,
        trapdoor_t2_muls: u64,
    }
    let mut p2_exhaust_rows = Vec::new();

    for (ci, &b) in p2_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(b, &mut rng_2_curve);
        let e = rng_2_e.gen_range_inclusive(3, curve.order - 3);
        let params = DualEcParams::new(curve, e);
        let s1 = rng_2_s.gen_range_inclusive(2, curve.order - 2);

        // Part 2A: Trapdoor positive control across t in {0, 2, 4, 6}
        let mut t2_muls = 0u64;
        for &t in &p2_truncs {
            let row = run_dual_ec_trapdoor_instance(ci, &params, s1, t);
            if t == 2 {
                t2_muls = row.trapdoor_scalar_muls;
            }
            p2_trapdoor_rows.push(row);
        }

        // Part 2B(a): Trapdoor-free L=64 output stream audit (t = 2) vs 32 random_stream_null reps
        let out_bits = curve.bits - stream_trunc;
        let out_mask = (1u64 << out_bits) - 1;
        let mut s_cur = s1;
        let mut blocks = Vec::with_capacity(stream_blocks);
        for _ in 0..stream_blocks {
            let (out, s_nxt) = params.step(s_cur, stream_trunc);
            blocks.push(out);
            s_cur = s_nxt;
        }
        let (obs_bias, obs_ac, obs_col) = stream_stats(&blocks, out_bits);

        let mut null_bias = Vec::with_capacity(stream_null_reps);
        let mut null_ac = Vec::with_capacity(stream_null_reps);
        let mut null_col = Vec::with_capacity(stream_null_reps);
        for _ in 0..stream_null_reps {
            let mut nblocks = Vec::with_capacity(stream_blocks);
            for _ in 0..stream_blocks {
                let rpt = curve.random_point(&mut rng_2_null);
                let rx = match rpt {
                    Point::Affine(x, _) => x & out_mask,
                    Point::Infinity => 0,
                };
                nblocks.push(rx);
            }
            let (nb, na, nc) = stream_stats(&nblocks, out_bits);
            null_bias.push(nb);
            null_ac.push(na);
            null_col.push(nc);
        }
        let zb = (obs_bias - mean(&null_bias)) / std_sample(&null_bias).max(1e-9);
        let za = (obs_ac - mean(&null_ac)) / std_sample(&null_ac).max(1e-9);
        let zc = (obs_col - mean(&null_col)) / std_sample(&null_col).max(1e-9);
        p2_stream_rows.push(StreamCurveRow {
            curve_idx: ci,
            bits: b,
            p: curve.p,
            order: curve.order,
            z_bias: zb,
            z_autocorr: za,
            z_coll: zc,
            obs_bias,
            obs_autocorr: obs_ac,
            obs_coll: obs_col,
        });

        // Part 2B(b): Matched W=16 cycle-free Pollard rho (Target 0 = actual backdoor Q=[e]P + 3 fresh targets)
        let mut ops_vec = Vec::with_capacity(rho_targets_per_curve);
        let mut s_vec = Vec::with_capacity(rho_targets_per_curve);
        let mut verified_cnt = 0usize;
        let mut restarts_sum = 0u64;
        let mut bd_ok = false;
        let mut bd_ops = 0u64;

        for ti in 0..rho_targets_per_curve {
            let (target_pt, true_k) = if ti == 0 {
                (params.q_pt, e)
            } else {
                let k_t = rng_2_rho_t.gen_range_inclusive(2, curve.order - 2);
                (curve.scalar_mul(k_t, params.p_pt), k_t)
            };
            let res = pollard_rho_w16(&curve, params.p_pt, target_pt, &mut rng_2_rho_w);
            let ok = res.verified && res.recovered_k == true_k;
            if ok {
                verified_cnt += 1;
            }
            if ti == 0 {
                bd_ok = ok;
                bd_ops = res.group_ops;
            }
            ops_vec.push(res.group_ops as f64);
            s_vec.push(res.s_rho);
            restarts_sum += res.restarts;
        }
        p2_rho_rows.push(RhoCurveRow {
            curve_idx: ci,
            bits: b,
            order: curve.order,
            backdoor_verified: bd_ok,
            backdoor_ops: bd_ops,
            solves: rho_targets_per_curve,
            verified: verified_cnt,
            mean_ops: mean(&ops_vec),
            mean_s_rho: mean(&s_vec),
            total_restarts: restarts_sum,
        });

        // Part 2B(c): Live trapdoor-free linear state exhaustion on 14b curves
        if b <= 14 {
            let (r1_ex, s2_ex) = params.step(s1, stream_trunc);
            let (r2_ex, _) = params.step(s2_ex, stream_trunc);
            let (found_s2, ex_ops) = run_dual_ec_state_exhaustion(&params, r1_ex, r2_ex, stream_trunc);
            p2_exhaust_rows.push(ExhaustRow {
                curve_idx: ci,
                bits: b,
                order: curve.order,
                found_exact: found_s2 == Some(s2_ex),
                exhaust_ops: ex_ops,
                rho_backdoor_ops: bd_ops,
                trapdoor_t2_muls: t2_muls,
            });
        }
    }

    // Aggregate Panel 2 summaries
    let p2a_total = p2_trapdoor_rows.len();
    let p2a_exact_s2 = p2_trapdoor_rows
        .iter()
        .filter(|r| r.exact_s2_recovered && r.exact_next_output_predicted)
        .count();
    let p2a_all_within_2t = p2_trapdoor_rows.iter().all(|r| r.within_2_pow_t);

    // Pooled Stouffer Z-scores across the 24 independent curves: sum(Z_i) / sqrt(24)
    let k_curves = (p2_stream_rows.len() as f64).sqrt();
    let pooled_z_bias = p2_stream_rows.iter().map(|r| r.z_bias).sum::<f64>() / k_curves;
    let pooled_z_autocorr = p2_stream_rows.iter().map(|r| r.z_autocorr).sum::<f64>() / k_curves;
    let pooled_z_coll = p2_stream_rows.iter().map(|r| r.z_coll).sum::<f64>() / k_curves;
    let max_abs_pooled_stream_z = pooled_z_bias
        .abs()
        .max(pooled_z_autocorr.abs())
        .max(pooled_z_coll.abs());

    let rho_total_solves: usize = p2_rho_rows.iter().map(|r| r.solves).sum();
    let rho_total_verified: usize = p2_rho_rows.iter().map(|r| r.verified).sum();
    let rho_backdoors_verified: usize = p2_rho_rows.iter().filter(|r| r.backdoor_verified).count();
    let rho_mean_s = mean(&p2_rho_rows.iter().map(|r| r.mean_s_rho).collect::<Vec<_>>());
    let rho_total_restarts: u64 = p2_rho_rows.iter().map(|r| r.total_restarts).sum();

    let max_abs_1b_z = dim_summaries
        .iter()
        .map(|d| d.pooled_z_traj.abs().max(d.pooled_z_diff.abs()))
        .fold(0.0f64, f64::max);
    let max_mi_mm = dim_summaries
        .iter()
        .map(|d| d.mi_mod4_mm.max(d.mi_qbin_mm))
        .fold(0.0f64, f64::max);

    let elapsed_s = t0.elapsed().as_secs_f64();

    // ========================================================================
    // Emit structured JSON report
    // ========================================================================
    let mut js = String::with_capacity(65536);
    js.push_str("{\n");
    js.push_str("  \"study_id\": \"PRIME-ECLCG-DUALEC-BARRIER-20261225\",\n");
    js.push_str(&format!("  \"wall_time_s\": {:.6},\n", elapsed_s));

    // Panel 1A summary
    js.push_str("  \"panel1a_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p1a_curves.len()));
    js.push_str(&format!("    \"total_instances\": {},\n", p1a_rows.len()));
    js.push_str(&format!("    \"l2_exact_recovered\": {},\n", p1a_l2_ok));
    js.push_str(&format!("    \"l4_exact_recovered\": {},\n", p1a_l4_ok));
    js.push_str(&format!("    \"l6_exact_recovered\": {},\n", p1a_l6_ok));
    js.push_str(&format!("    \"l6_ge27_total\": {},\n", p1a_l6_ge27_total));
    js.push_str(&format!("    \"l6_ge27_recovered\": {},\n", p1a_l6_ge27_ok));
    js.push_str(&format!("    \"all_s3_identities_ok\": {}\n", p1a_all_s3_ok));
    js.push_str("  },\n");

    // Panel 1A rows
    js.push_str("  \"panel1a_rows\": [\n");
    for (idx, r) in p1a_rows.iter().enumerate() {
        let comma = if idx + 1 < p1a_rows.len() { "," } else { "" };
        let rank_s = match r.recovered_rank_idx {
            Some(v) => v.to_string(),
            None => "null".to_string(),
        };
        js.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"ell\": {}, \"rr_nullity\": {}, \"s3_check_ok\": {}, \"lsb_exact_match\": {}, \"point_p0_exact_match\": {}, \"recovered_rank_idx\": {}, \"shortest_norm_ratio\": {:.6}}}{}\n",
            r.curve_idx, r.bits, r.p, r.order, r.ell, r.rr_nullity, r.s3_check_ok,
            r.lsb_exact_match, r.point_p0_exact_match, rank_s, r.shortest_norm_ratio, comma
        ));
    }
    js.push_str("  ],\n");

    // Panel 1B summary
    js.push_str("  \"panel1b_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p1b_curves.len()));
    js.push_str(&format!(
        "    \"total_targets\": {},\n",
        p1b_curves.len() * targets_per_curve
    ));
    js.push_str(&format!(
        "    \"shift_invariance_checked\": {},\n",
        shift_invariance_checked
    ));
    js.push_str(&format!(
        "    \"shift_invariance_exact\": {},\n",
        shift_invariance_exact
    ));
    js.push_str("    \"exact_algebraic_mi_bits\": 0.000000,\n");
    js.push_str(&format!("    \"max_empirical_mi_mm_bits\": {:.6},\n", max_mi_mm));
    js.push_str(&format!("    \"max_abs_pooled_z\": {:.6}\n", max_abs_1b_z));
    js.push_str("  },\n");

    // Panel 1B by dim
    js.push_str("  \"panel1b_by_dim\": [\n");
    for (idx, d) in dim_summaries.iter().enumerate() {
        let comma = if idx + 1 < dim_summaries.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"m\": {}, \"mean_traj_norm\": {:.6}, \"mean_diff_norm\": {:.6}, \"mean_null_norm\": {:.6}, \"geom_ratio_traj\": {:.6}, \"geom_ratio_diff\": {:.6}, \"pooled_z_traj\": {:.6}, \"pooled_z_diff\": {:.6}, \"mi_mod4_raw_bits\": {:.6}, \"mi_mod4_mm_bits\": {:.6}, \"mi_mod4_perm_z\": {:.6}, \"mi_qbin_raw_bits\": {:.6}, \"mi_qbin_mm_bits\": {:.6}, \"mi_qbin_perm_z\": {:.6}}}{}\n",
            d.m, d.mean_traj, d.mean_diff, d.mean_null, d.geom_ratio_traj, d.geom_ratio_diff,
            d.pooled_z_traj, d.pooled_z_diff, d.mi_mod4_raw, d.mi_mod4_mm, d.mi_mod4_perm_z,
            d.mi_qbin_raw, d.mi_qbin_mm, d.mi_qbin_perm_z, comma
        ));
    }
    js.push_str("  ],\n");

    // Panel 2 summary
    js.push_str("  \"panel2_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p2_bits.len()));
    js.push_str(&format!("    \"trapdoor_total_instances\": {},\n", p2a_total));
    js.push_str(&format!("    \"trapdoor_exact_recovered\": {},\n", p2a_exact_s2));
    js.push_str(&format!("    \"trapdoor_all_within_2_pow_t\": {},\n", p2a_all_within_2t));
    js.push_str(&format!("    \"stream_blocks_per_curve\": {},\n", stream_blocks));
    js.push_str(&format!("    \"pooled_z_bit_bias\": {:.6},\n", pooled_z_bias));
    js.push_str(&format!("    \"pooled_z_autocorr\": {:.6},\n", pooled_z_autocorr));
    js.push_str(&format!("    \"pooled_z_collisions\": {:.6},\n", pooled_z_coll));
    js.push_str(&format!(
        "    \"max_abs_pooled_stream_z\": {:.6},\n",
        max_abs_pooled_stream_z
    ));
    js.push_str(&format!("    \"rho_total_solves\": {},\n", rho_total_solves));
    js.push_str(&format!("    \"rho_total_verified\": {},\n", rho_total_verified));
    js.push_str(&format!(
        "    \"rho_backdoors_verified\": {},\n",
        rho_backdoors_verified
    ));
    js.push_str(&format!("    \"rho_mean_s\": {:.6},\n", rho_mean_s));
    js.push_str(&format!("    \"rho_total_restarts\": {}\n", rho_total_restarts));
    js.push_str("  },\n");

    // Panel 2A rows
    js.push_str("  \"panel2a_trapdoor_rows\": [\n");
    for (idx, r) in p2_trapdoor_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_trapdoor_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"trunc_bits\": {}, \"max_prefixes\": {}, \"qr_candidates\": {}, \"trapdoor_scalar_muls\": {}, \"total_scalar_muls\": {}, \"exact_s2_recovered\": {}, \"exact_next_output_predicted\": {}, \"within_2_pow_t\": {}}}{}\n",
            r.curve_idx, r.bits, r.p, r.order, r.trunc_bits, r.max_prefixes, r.qr_candidates,
            r.trapdoor_scalar_muls, r.total_scalar_muls, r.exact_s2_recovered,
            r.exact_next_output_predicted, r.within_2_pow_t, comma
        ));
    }
    js.push_str("  ],\n");

    // Panel 2B stream rows
    js.push_str("  \"panel2b_stream_rows\": [\n");
    for (idx, r) in p2_stream_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_stream_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"obs_bias\": {:.6}, \"obs_autocorr\": {:.6}, \"obs_coll\": {:.2}, \"z_bias\": {:.6}, \"z_autocorr\": {:.6}, \"z_coll\": {:.6}}}{}\n",
            r.curve_idx, r.bits, r.p, r.order, r.obs_bias, r.obs_autocorr, r.obs_coll,
            r.z_bias, r.z_autocorr, r.z_coll, comma
        ));
    }
    js.push_str("  ],\n");

    // Panel 2B rho rows
    js.push_str("  \"panel2b_rho_rows\": [\n");
    for (idx, r) in p2_rho_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rho_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"order\": {}, \"backdoor_verified\": {}, \"backdoor_ops\": {}, \"solves\": {}, \"verified\": {}, \"mean_ops\": {:.2}, \"mean_s_rho\": {:.6}, \"total_restarts\": {}}}{}\n",
            r.curve_idx, r.bits, r.order, r.backdoor_verified, r.backdoor_ops,
            r.solves, r.verified, r.mean_ops, r.mean_s_rho, r.total_restarts, comma
        ));
    }
    js.push_str("  ],\n");

    // Panel 2B state exhaustion rows
    js.push_str("  \"panel2b_exhaust_rows\": [\n");
    for (idx, r) in p2_exhaust_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_exhaust_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"order\": {}, \"found_exact\": {}, \"exhaust_ops\": {}, \"rho_backdoor_ops\": {}, \"trapdoor_t2_muls\": {}}}{}\n",
            r.curve_idx, r.bits, r.order, r.found_exact, r.exhaust_ops,
            r.rho_backdoor_ops, r.trapdoor_t2_muls, comma
        ));
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_path, js).expect("failed to write results.json");

    println!(
        "Wave 55B complete in {:.3}s | P1A: l2={}/24 l4={}/24 l6={}/24 (ge27b {}/{}) | P1B: max|Z|={:.3} max_MI_mm={:.6} shift={}/{} | P2A: {}/{} (<=2^t:{}) | P2B: stream_max|Z|={:.3} rho={}/{} S_rho={:.3}",
        elapsed_s,
        p1a_l2_ok,
        p1a_l4_ok,
        p1a_l6_ok,
        p1a_l6_ge27_ok,
        p1a_l6_ge27_total,
        max_abs_1b_z,
        max_mi_mm,
        shift_invariance_exact,
        shift_invariance_checked,
        p2a_exact_s2,
        p2a_total,
        p2a_all_within_2t,
        max_abs_pooled_stream_z,
        rho_total_verified,
        rho_total_solves,
        rho_mean_s,
    );
}
