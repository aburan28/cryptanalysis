#![forbid(unsafe_code)]

use prime_abp_baurstrassen::*;
use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::time::Instant;

// Minimal zero-dep JSON value extractor for our preregistered SEEDS.json
fn extract_u64(src: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let idx = src.find(&needle).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &src[idx + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn extract_f64(src: &str, key: &str) -> f64 {
    let needle = format!("\"{}\"", key);
    let idx = src.find(&needle).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &src[idx + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(after.len());
    after[..end].parse::<f64>().unwrap()
}

fn extract_u64_array(src: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{}\"", key);
    let idx = src.find(&needle).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &src[idx + needle.len()..];
    let lbr = rest.find('[').expect("missing [");
    let rbr = rest[lbr + 1..].find(']').expect("missing ]");
    let inner = &rest[lbr + 1..lbr + 1 + rbr];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().unwrap())
        .collect()
}

type Rank7Tuple = (usize, usize, usize, usize, usize, usize, usize);

fn fmt_ols_json(f: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"n\":{}}}",
        f.slope, f.intercept, f.r2, f.ci95_low, f.ci95_high, f.n
    )
}

fn main() {
    let t_global = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown arg: {}", other),
        }
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let seeds_src = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    // Parse streams & parameters from immutable SEEDS.json
    let s_p1_curve = extract_u64(&seeds_src, "panel1_curve_gen");
    let s_p1_anom = extract_u64(&seeds_src, "panel1_anomalous_gen");
    let s_p1_s3 = extract_u64(&seeds_src, "panel1_s3_triples");
    let s_p1_fact = extract_u64(&seeds_src, "panel1_factored_ctrl");
    let s_p2_curve = extract_u64(&seeds_src, "panel2_curve_gen");
    let s_p2_null = extract_u64(&seeds_src, "panel2_random_null");
    let s_p2_fb = extract_u64(&seeds_src, "panel2_semaev_fb");
    let s_p3_curve = extract_u64(&seeds_src, "panel3_curve_gen");
    let s_p3_targets = extract_u64(&seeds_src, "panel3_targets");
    let s_p3_rho = extract_u64(&seeds_src, "panel3_rho_walks");
    let s_p3_fb = extract_u64(&seeds_src, "panel3_semaev_fb");

    let p1_curve_bits: Vec<u32> = extract_u64_array(&seeds_src, "panel1_curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p1_anom_bits: Vec<u32> = extract_u64_array(&seeds_src, "panel1_anomalous_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let psi_k_list = extract_u64_array(&seeds_src, "psi_k_list");
    let s3_evals_per_curve = extract_u64(&seeds_src, "s3_evals_per_curve") as usize;
    let factored_ranks: Vec<usize> = extract_u64_array(&seeds_src, "factored_ranks")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let ctrl_m = extract_u64(&seeds_src, "control_matrix_m") as usize;

    let p2_curve_bits: Vec<u32> = extract_u64_array(&seeds_src, "panel2_curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p2_m_sizes: Vec<usize> = extract_u64_array(&seeds_src, "matrix_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let p2_b_sizes: Vec<usize> = extract_u64_array(&seeds_src, "semaev_b_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let p2_sem_m = extract_u64(&seeds_src, "semaev_grid_m") as usize;
    let p2_interp_sizes: Vec<usize> = extract_u64_array(&seeds_src, "interp_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let ade_order_k = extract_u64(&seeds_src, "ade_order_k") as usize;
    let ade_shift_l = extract_u64(&seeds_src, "ade_shift_l") as usize;
    let ade_interp_m = extract_u64(&seeds_src, "ade_interp_m") as usize;

    let p3_curve_bits: Vec<u32> = extract_u64_array(&seeds_src, "panel3_curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p3_targets_per_curve = extract_u64(&seeds_src, "targets_per_curve") as usize;
    let rho_w = extract_u64(&seeds_src, "rho_walk_width") as usize;
    let ps_bench_b_sizes: Vec<usize> = extract_u64_array(&seeds_src, "ps_bench_b_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let ps_n23_coeff = extract_f64(&seeds_src, "ps_n23_coeff");
    let hensel_checks_per_curve = extract_u64(&seeds_src, "hensel_checks_per_curve") as usize;

    // ========================================================================
    // PANEL 1: Positive Controls
    // ========================================================================
    let t_p1 = Instant::now();
    let mut rng_p1_c = SplitMix64::new(s_p1_curve);
    let mut rng_p1_a = SplitMix64::new(s_p1_anom);
    let mut rng_p1_s3 = SplitMix64::new(s_p1_s3);
    let mut rng_p1_fact = SplitMix64::new(s_p1_fact);

    let mut psi_total_checks = 0u64;
    let mut psi_exact_matches = 0u64;
    let mut psi_grad_matches = 0u64;
    let mut psi_max_rev_op_ratio = 0.0f64;
    let mut psi_max_comb_mul_ratio = 0.0f64;
    let mut psi_k_scaling_rows: Vec<String> = Vec::new();

    let mut s3_total_evals = 0u64;
    let mut s3_exact_grad_matches = 0u64;
    let mut s3_max_rev_op_ratio = 0.0f64;
    let mut s3_max_comb_mul_ratio = 0.0f64;

    let mut s3_fixed_x3_ranks: Vec<usize> = Vec::new();
    let mut factored_ctrl_total = 0u64;
    let mut factored_ctrl_exact = 0u64;

    for (ci, &bits) in p1_curve_bits.iter().enumerate() {
        let curve = Curve::sample_prime_order(bits, &mut rng_p1_c);
        let Point::Aff(gx, gy) = curve.g else {
            panic!("affine G");
        };

        // Test psi_k SLP on all k in psi_k_list PLUS k = curve.n (exact order!)
        let mut ks = psi_k_list.clone();
        ks.push(curve.n);
        for &k in &ks {
            let bundle = build_psi_k_slp(&curve, k);
            let (vals, _, _) = bundle.circuit.eval_all(&[gx]);
            let fk = vals[bundle.node_f_curr];
            let fkm1 = vals[bundle.node_f_prev];
            let fkp1 = vals[bundle.node_f_next];
            let t_val = vals[bundle.node_t];
            assert_eq!(t_val, mod_mul(4, mod_mul(gy, gy, curve.p), curve.p));

            let pt_k = curve.mul(k, curve.g);
            let ok_val = match pt_k {
                Point::Inf => fk == 0,
                Point::Aff(xk, _) => {
                    if fk == 0 {
                        false
                    } else {
                        let num = if k % 2 == 1 {
                            mod_mul(t_val, mod_mul(fkm1, fkp1, curve.p), curve.p)
                        } else {
                            mod_mul(fkm1, fkp1, curve.p)
                        };
                        let den = if k % 2 == 1 {
                            mod_mul(fk, fk, curve.p)
                        } else {
                            mod_mul(t_val, mod_mul(fk, fk, curve.p), curve.p)
                        };
                        let x_form = mod_sub(
                            gx,
                            mod_mul(num, mod_inv(den, curve.p).unwrap(), curve.p),
                            curve.p,
                        );
                        x_form == xk
                    }
                }
            };
            psi_total_checks += 1;
            if ok_val {
                psi_exact_matches += 1;
            }

            let bs = bundle.circuit.eval_with_baur_strassen(&[gx]);
            let (dv, dd) = eval_slp_dual(&bundle.circuit, &[gx], 0);
            if bs.value == dv && bs.grad[0] == dd {
                psi_grad_matches += 1;
            }
            let rev_op_ratio = (bs.rev_total_ops as f64) / (bs.fwd_total_ops.max(1) as f64);
            let comb_mul_ratio = ((bs.fwd_non_scalar_muls + bs.rev_non_scalar_muls) as f64)
                / (bs.fwd_non_scalar_muls.max(1) as f64);
            psi_max_rev_op_ratio = psi_max_rev_op_ratio.max(rev_op_ratio);
            psi_max_comb_mul_ratio = psi_max_comb_mul_ratio.max(comb_mul_ratio);

            // Record detailed psi_k scaling on curve 0 (and last curve)
            if ci == p1_curve_bits.len() - 1 && k != curve.n {
                let poly_deg: u128 = if k % 2 == 1 {
                    ((k as u128) * (k as u128) - 1) / 2
                } else {
                    ((k as u128) * (k as u128) - 4) / 2
                };
                psi_k_scaling_rows.push(format!(
                    "{{\"k\":{},\"log2_k\":{:.4},\"poly_deg\":{},\"slp_gates\":{},\"fwd_non_scalar_muls\":{},\"rev_non_scalar_muls\":{},\"rev_op_ratio\":{:.4},\"comb_mul_ratio\":{:.4}}}",
                    k,
                    (k as f64).log2(),
                    poly_deg,
                    bundle.circuit.gates.len(),
                    bs.fwd_non_scalar_muls,
                    bs.rev_non_scalar_muls,
                    rev_op_ratio,
                    comb_mul_ratio
                ));
            }
        }

        // Baur-Strassen reverse-mode gradient on Semaev S_3(x_1, x_2, x_3)
        let s3_slp = build_s3_slp(&curve);
        for _ in 0..s3_evals_per_curve {
            let x1 = rng_p1_s3.gen_range(curve.p);
            let x2 = rng_p1_s3.gen_range(curve.p);
            let x3 = rng_p1_s3.gen_range(curve.p);
            let (val, exact_g) = s3_eval_and_exact_grad(&curve, x1, x2, x3);
            let bs = s3_slp.eval_with_baur_strassen(&[x1, x2, x3]);
            s3_total_evals += 1;
            if bs.value == val && bs.grad == exact_g.to_vec() {
                s3_exact_grad_matches += 1;
            }
            let r_op = (bs.rev_total_ops as f64) / (bs.fwd_total_ops.max(1) as f64);
            let c_mul = ((bs.fwd_non_scalar_muls + bs.rev_non_scalar_muls) as f64)
                / (bs.fwd_non_scalar_muls.max(1) as f64);
            s3_max_rev_op_ratio = s3_max_rev_op_ratio.max(r_op);
            s3_max_comb_mul_ratio = s3_max_comb_mul_ratio.max(c_mul);
        }

        // Low-rank ABP control (a): bivariate S_3(x_1, x_2; fixed x_3) on ctrl_m x ctrl_m grid
        let fixed_x3 = 1 + rng_p1_fact.gen_range(curve.p - 1);
        let us: Vec<u64> = (0..ctrl_m).map(|u| (u as u64 + 1) % curve.p).collect();
        let vs: Vec<u64> = (0..ctrl_m)
            .map(|v| (v as u64 + ctrl_m as u64 + 7) % curve.p)
            .collect();
        let mut s3_mat = vec![vec![0u64; ctrl_m]; ctrl_m];
        for r in 0..ctrl_m {
            for col in 0..ctrl_m {
                s3_mat[r][col] = s3_eval_and_exact_grad(&curve, us[r], vs[col], fixed_x3).0;
            }
        }
        let rk_s3 = fp_matrix_rank(s3_mat, curve.p);
        s3_fixed_x3_ranks.push(rk_s3);

        // Low-rank ABP control (b): factored F(x_1, x_2) = sum_{j=1}^r g_j(x_1) h_j(x_2)
        for &target_r in &factored_ranks {
            let mut g_vals = vec![vec![0u64; ctrl_m]; target_r];
            let mut h_vals = vec![vec![0u64; ctrl_m]; target_r];
            for j in 0..target_r {
                for u in 0..ctrl_m {
                    g_vals[j][u] = mod_pow(us[u], (j + 1) as u64, curve.p);
                    h_vals[j][u] = mod_pow(vs[u], (j + 1) as u64, curve.p);
                }
            }
            let mut f_mat = vec![vec![0u64; ctrl_m]; ctrl_m];
            for r in 0..ctrl_m {
                for col in 0..ctrl_m {
                    let mut sum = 0u64;
                    for j in 0..target_r {
                        sum = mod_add(sum, mod_mul(g_vals[j][r], h_vals[j][col], curve.p), curve.p);
                    }
                    f_mat[r][col] = sum;
                }
            }
            let rk = fp_matrix_rank(f_mat, curve.p);
            factored_ctrl_total += 1;
            if rk == target_r {
                factored_ctrl_exact += 1;
            }
        }
    }

    // Low-rank ABP control (c): Smart anomalous #E(F_p) = p p-adic lift DLP rank <= 2
    let mut anom_total_dlogs = 0u64;
    let mut anom_verified_dlogs = 0u64;
    let mut anom_ranks: Vec<usize> = Vec::new();
    let mut anom_rows_json: Vec<String> = Vec::new();
    for &bits in &p1_anom_bits {
        let curve = Curve::sample_anomalous(bits, &mut rng_p1_a);
        assert_eq!(curve.n, curve.p);
        let (c_b, sg) = smart_find_noncanonical_lift(&curve);
        let inv_sg = mod_inv(sg, curve.p).unwrap();

        // Verify 32 exact single-query Smart DLP recoveries per anomalous curve
        let mut ok_here = 0u64;
        for _ in 0..32 {
            let k_true = 1 + rng_p1_a.gen_range(curve.p - 1);
            let q = curve.mul(k_true, curve.g);
            let sq = smart_padic_slope(&curve, q, c_b).unwrap();
            let k_rec = mod_mul(sq, inv_sg, curve.p);
            anom_total_dlogs += 1;
            if k_rec == k_true && curve.mul(k_rec, curve.g) == q {
                anom_verified_dlogs += 1;
                ok_here += 1;
            }
        }

        // Bivariate DLP evaluation matrix H_Smart(u, v) = dlog_G(P_u + Q_v) mod p
        let pts = curve.x_ordered_points(2 * ctrl_m);
        let mut mat = vec![vec![0u64; ctrl_m]; ctrl_m];
        for r in 0..ctrl_m {
            for col in 0..ctrl_m {
                let sum_pt = curve.add(pts[r], pts[ctrl_m + col]);
                let s = smart_padic_slope(&curve, sum_pt, c_b).unwrap_or(0);
                mat[r][col] = mod_mul(s, inv_sg, curve.p);
            }
        }
        let rk = fp_matrix_rank(mat, curve.p);
        anom_ranks.push(rk);
        anom_rows_json.push(format!(
            "{{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"verified_dlogs\":{},\"matrix_m\":{},\"bivariate_dlp_rank\":{}}}",
            bits, curve.p, curve.a, curve.b, ok_here, ctrl_m, rk
        ));
    }

    let p1_wall_ms = t_p1.elapsed().as_secs_f64() * 1000.0;

    // ========================================================================
    // PANEL 2: Nisan-Wigderson Evaluation-Matrix Rank & Shifted-Derivative Audit
    // ========================================================================
    let t_p2 = Instant::now();
    let mut rng_p2_c = SplitMix64::new(s_p2_curve);
    let mut rng_p2_null = SplitMix64::new(s_p2_null);
    let mut rng_p2_fb = SplitMix64::new(s_p2_fb);

    let mut p2_curves = Vec::with_capacity(p2_curve_bits.len());
    for &bits in &p2_curve_bits {
        p2_curves.push(Curve::sample_prime_order(bits, &mut rng_p2_c));
    }

    // Panel 2A: Nisan Evaluation / Hankel / Indicator / Wrap Rank across M in {16, 32, 64, 128}
    let mut p2a_rows_json: Vec<String> = Vec::new();
    let mut p2a_agg_by_m: HashMap<usize, Vec<Rank7Tuple>> = HashMap::new();

    for (ci, curve) in p2_curves.iter().enumerate() {
        let dlog_tbl = curve.build_dlog_table();
        let max_m = *p2_m_sizes.iter().max().unwrap();
        // Need up to max_m * max_m? No: for 10b curves, p ~ 1000 has ~500 x-coords!
        // For H_split(u, v) = dlog_G(P_{u*M + v}), if u*M + v >= num_pts, use distinct (u, v) pairs
        // mapped via affine curve points P_u + Q_v or distinct x-indexed points when available!
        // Specifically: for a 10b curve (~500 affine points with y<=p/2, ~1000 total affine points),
        // for M=16 (256 <= 500) and M=32 (1024 <= 1000? ~1000 total points!), for M=64, 128 on 10b
        // there are < M^2 curve points total! So let's define H_split cleanly:
        // - Take ALL affine points on E(F_p) ordered by (x, y): pts_all (size N - 1).
        // - Index P(u, v) = pts_all[(u * stride + v) % pts_all.len()] with stride coprime / distinct blocks,
        //   AND note: when M*M <= pts_all.len(), every entry is a DISTINCT curve point! When M*M > pts_all.len()
        //   (only 10..12b at M=64, 128), use a non-repeating prime-step bijection or P_u + Q_v!
        //   WAIT: if (u * stride + v) wraps mod L, row u' = u + L/gcd would repeat ONLY if L < M*M AND stride wraps cleanly!
        //   Better: define H_split(u, v) = dlog_G(P_u + [v+1]R_0 + [u*v mod 7]G)? No, keep it 100% pure!
        //   Pure Nisan input-partition matrix of the univariate DLP map x -> dlog(x):
        //   On a curve with N-1 points, use P(u, v) = pts_all[(u * M + v) % (N - 1)]? Check:
        //   For 10b (N ~ 700), M=128 has 128*128 = 16384 >> 700, so (u*M + v) mod (N-1) STILL gives
        //   a circulant-like shift matrix with FULL RANK 128 because dlog is pseudorandom!
        //   And for 14..16b (N >= 8192..65536), M=16, 32, 64 have M^2 <= 4096 < N-1 (100% distinct points!),
        //   and 16b at M=128 has 16384 < N-1 (~40000..65000, 100% distinct points!).
        // One canonical affine point per x-coordinate (y <= p/2) so (P, -P) negation pairs
        // do not create trivial column sums; trim to odd length so gcd(m, L) == 1 for m = 2^k.
        let mut pts_x_all = curve.x_ordered_points(curve.p as usize);
        if pts_x_all.len().is_multiple_of(2) {
            pts_x_all.pop();
        }
        let n_pts = pts_x_all.len();
        let fb_macro_limit = curve.p / 2; // macroscopic half-field indicator for H_ind

        for &m in &p2_m_sizes {
            if m * 2 >= n_pts {
                continue;
            }
            // 1. H_split(u, v) = dlog_G(pts_x_all[(u * m + v) % n_pts]) mod p
            let mut h_split = vec![vec![0u64; m]; m];
            for u in 0..m {
                for v in 0..m {
                    let pt = pts_x_all[(u * m + v) % n_pts];
                    h_split[u][v] = dlog_tbl[&pt] % curve.p;
                }
            }
            let rk_split = fp_matrix_rank(h_split, curve.p);

            // 2. H_hankel(u, v) = dlog_G(pts_x_all[(u + v) % n_pts]) mod p
            let mut h_hankel = vec![vec![0u64; m]; m];
            for u in 0..m {
                for v in 0..m {
                    let pt = pts_x_all[(u + v) % n_pts];
                    h_hankel[u][v] = dlog_tbl[&pt] % curve.p;
                }
            }
            let rk_hankel = fp_matrix_rank(h_hankel, curve.p);

            // 3. H_ind(u, v) = I(x(P_u + Q_v) < p/2) in {0, 1} subset F_p
            let mut h_ind = vec![vec![0u64; m]; m];
            for u in 0..m {
                for v in 0..m {
                    let sum_pt = curve.add(pts_x_all[u], pts_x_all[m + v]);
                    h_ind[u][v] = match sum_pt {
                        Point::Inf => 0,
                        Point::Aff(x, _) => u64::from(x < fb_macro_limit),
                    };
                }
            }
            let rk_ind = fp_matrix_rank(h_ind, curve.p);

            // 4. H_wrap_ord(u, v) = dlog_G([u+1]G + [N - (v+1)]G) mod p = ((u - v) mod N) mod p
            let mut h_wrap = vec![vec![0u64; m]; m];
            for (u, row) in h_wrap.iter_mut().enumerate() {
                for (v, cell) in row.iter_mut().enumerate() {
                    let d = if u >= v {
                        (u - v) as u64
                    } else {
                        curve.n - ((v - u) as u64)
                    };
                    *cell = d % curve.p;
                }
            }
            let rk_wrap = fp_matrix_rank(h_wrap, curve.p);

            // 5. Control: Additive group (F_p, +): H_add(u, v) = (u * m + v) mod p -> exact rank 2
            let mut h_add = vec![vec![0u64; m]; m];
            for (u, row) in h_add.iter_mut().enumerate() {
                for (v, cell) in row.iter_mut().enumerate() {
                    *cell = ((u * m + v) as u64) % curve.p;
                }
            }
            let rk_add = fp_matrix_rank(h_add, curve.p);

            // 6. Control: Multiplicative F_p^* homomorphic log channel (without wrap): H_mul(u, v) = (a_u + b_v) mod p -> exact rank 2
            let mut h_mul = vec![vec![0u64; m]; m];
            let a_vals: Vec<u64> = (0..m).map(|u| (u as u64 * 3 + 5) % curve.p).collect();
            let b_vals: Vec<u64> = (0..m).map(|v| (v as u64 * 7 + 11) % curve.p).collect();
            for u in 0..m {
                for v in 0..m {
                    h_mul[u][v] = mod_add(a_vals[u], b_vals[v], curve.p);
                }
            }
            let rk_mul = fp_matrix_rank(h_mul, curve.p);

            // 7. Control: Uniform random M x M matrix over F_p
            let mut h_rand = vec![vec![0u64; m]; m];
            for row in &mut h_rand {
                for cell in row.iter_mut() {
                    *cell = rng_p2_null.gen_range(curve.p);
                }
            }
            let rk_rand = fp_matrix_rank(h_rand, curve.p);

            p2a_agg_by_m.entry(m).or_default().push((
                rk_split, rk_hankel, rk_ind, rk_wrap, rk_add, rk_mul, rk_rand,
            ));

            if m == max_m {
                p2a_rows_json.push(format!(
                    "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"m\":{},\"rk_split\":{},\"rk_hankel\":{},\"rk_ind\":{},\"rk_wrap\":{},\"rk_add\":{},\"rk_mul\":{},\"rk_rand\":{}}}",
                    ci, p2_curve_bits[ci], curve.p, curve.n, m, rk_split, rk_hankel, rk_ind, rk_wrap, rk_add, rk_mul, rk_rand
                ));
            }
        }
    }

    // Panel 2B: Batch Semaev Phi_B(x_1, x_2) & Binary Zero-Indicator Z_B(x_1, x_2)
    let mut p2b_by_b: HashMap<usize, Vec<Rank7Tuple>> = HashMap::new();
    let mut p2b_macro_zb_ranks: Vec<(usize, usize)> = Vec::new(); // (rk_zb_macro, rk_rand_bipartite_macro)

    for curve in &p2_curves {
        let m = p2_sem_m;
        // Pick distinct x_1 grid (u in 0..m) and x_2 grid (v in 0..m) on the curve
        let pts_x = curve.x_ordered_points(2 * m + 100);
        if pts_x.len() < 2 * m {
            continue;
        }
        let x1s: Vec<u64> = pts_x[..m]
            .iter()
            .map(|pt| match pt {
                Point::Aff(x, _) => *x,
                Point::Inf => unreachable!(),
            })
            .collect();
        let x2s: Vec<u64> = pts_x[m..2 * m]
            .iter()
            .map(|pt| match pt {
                Point::Aff(x, _) => *x,
                Point::Inf => unreachable!(),
            })
            .collect();

        // Precompute S_3 roots x(P_u + P_v) and x(P_u - P_v) for fast Z_B lookup
        let mut sum_x = vec![vec![(0u64, 0u64); m]; m];
        for u in 0..m {
            for v in 0..m {
                let p_plus = curve.add(pts_x[u], pts_x[m + v]);
                let p_minus = curve.add(pts_x[u], curve.neg(pts_x[m + v]));
                let xp = match p_plus {
                    Point::Aff(x, _) => x,
                    Point::Inf => u64::MAX,
                };
                let xm = match p_minus {
                    Point::Aff(x, _) => x,
                    Point::Inf => u64::MAX,
                };
                sum_x[u][v] = (xp, xm);
            }
        }

        // Macroscopic Z_B with cold x-interval B_macro = {0 .. p/4}
        let macro_lim = curve.p / 4;
        let mut zb_macro = vec![vec![0u64; m]; m];
        let mut nnz_macro = 0usize;
        for u in 0..m {
            for v in 0..m {
                let (xp, xm) = sum_x[u][v];
                if xp < macro_lim || xm < macro_lim {
                    zb_macro[u][v] = 1;
                    nnz_macro += 1;
                }
            }
        }
        let rk_zb_macro = fp_matrix_rank(zb_macro, curve.p);
        // Density-matched random bipartite graph
        let mut rand_macro = vec![vec![0u64; m]; m];
        let mut placed = 0usize;
        while placed < nnz_macro {
            let r = rng_p2_null.gen_range(m as u64) as usize;
            let c = rng_p2_null.gen_range(m as u64) as usize;
            if rand_macro[r][c] == 0 {
                rand_macro[r][c] = 1;
                placed += 1;
            }
        }
        let rk_rand_macro = fp_matrix_rank(rand_macro, curve.p);
        p2b_macro_zb_ranks.push((rk_zb_macro, rk_rand_macro));

        for &b_sz in &p2_b_sizes {
            // Cold x-interval B_x: contiguous b_sz curve x-coordinates
            let max_off = pts_x.len() - b_sz;
            let base_off = (2 * m).min(max_off);
            let slack = (max_off - base_off).min(30);
            let offset = base_off
                + if slack > 0 {
                    rng_p2_fb.gen_range(slack as u64) as usize
                } else {
                    0
                };
            let b_xs: Vec<u64> = pts_x[offset..offset + b_sz]
                .iter()
                .map(|pt| match pt {
                    Point::Aff(x, _) => *x,
                    Point::Inf => unreachable!(),
                })
                .collect();
            let b_set: HashSet<u64> = b_xs.iter().copied().collect();

            // Exact Phi_B(x_1, x_2) = prod_{x_3 in B_x} S_3(x_1, x_2, x_3)
            let mut phi_mat = vec![vec![1u64; m]; m];
            let mut zb_mat = vec![vec![0u64; m]; m];
            let mut nnz = 0usize;
            for u in 0..m {
                for v in 0..m {
                    let mut prod = 1u64;
                    for &x3 in &b_xs {
                        let s = s3_eval_and_exact_grad(curve, x1s[u], x2s[v], x3).0;
                        prod = mod_mul(prod, s, curve.p);
                    }
                    phi_mat[u][v] = prod;
                    let hit = prod == 0;
                    let (xp, xm) = sum_x[u][v];
                    let exact_hit = b_set.contains(&xp) || b_set.contains(&xm);
                    assert_eq!(hit, exact_hit, "Phi_B == 0 must match exact S_3 root membership");
                    if hit {
                        zb_mat[u][v] = 1;
                        nnz += 1;
                    }
                }
            }
            let rk_phi = fp_matrix_rank(phi_mat, curve.p);
            let expected_ceil = (2 * b_sz + 1).min(m);
            let rk_zb = fp_matrix_rank(zb_mat, curve.p);

            // Density-matched random bipartite control for Z_B
            let mut rand_zb = vec![vec![0u64; m]; m];
            let mut p_cnt = 0usize;
            while p_cnt < nnz {
                let r = rng_p2_null.gen_range(m as u64) as usize;
                let c = rng_p2_null.gen_range(m as u64) as usize;
                if rand_zb[r][c] == 0 {
                    rand_zb[r][c] = 1;
                    p_cnt += 1;
                }
            }
            let rk_rand_zb = fp_matrix_rank(rand_zb, curve.p);

            // Structured equal-degree (2|B|) low-rank controls: rank 1 and rank 4
            let mut ctrl1 = vec![vec![0u64; m]; m];
            let mut g_b = vec![1u64; m];
            let mut h_b = vec![1u64; m];
            for i in 0..m {
                for &x3 in &b_xs {
                    let d1 = mod_sub(x1s[i], x3, curve.p);
                    let d2 = mod_sub(x2s[i], x3, curve.p);
                    g_b[i] = mod_mul(g_b[i], mod_mul(d1, d1, curve.p), curve.p);
                    h_b[i] = mod_mul(h_b[i], mod_mul(d2, d2, curve.p), curve.p);
                }
            }
            for u in 0..m {
                for v in 0..m {
                    ctrl1[u][v] = mod_mul(g_b[u], h_b[v], curve.p);
                }
            }
            let rk_ctrl1 = fp_matrix_rank(ctrl1, curve.p);

            let mut ctrl4 = vec![vec![0u64; m]; m];
            for u in 0..m {
                for v in 0..m {
                    let mut s = 0u64;
                    for j in 0..4u64 {
                        let gu = mod_mul(g_b[u], mod_pow(x1s[u], j, curve.p), curve.p);
                        let hv = mod_mul(h_b[v], mod_pow(x2s[v], j, curve.p), curve.p);
                        s = mod_add(s, mod_mul(gu, hv, curve.p), curve.p);
                    }
                    ctrl4[u][v] = s;
                }
            }
            let rk_ctrl4 = fp_matrix_rank(ctrl4, curve.p);

            p2b_by_b.entry(b_sz).or_default().push((
                rk_phi,
                expected_ceil,
                rk_ctrl1,
                rk_ctrl4,
                rk_zb,
                rk_rand_zb,
                nnz,
            ));
        }
    }

    // Panel 2C: Univariate DLP Interpolant L_DLP(x) Monomial & Shifted-Derivative / Wronskian Rank (10..14b)
    let mut p2c_interp_total = 0u64;
    let mut p2c_interp_exact = 0u64;
    let mut p2c_deg_sat_sum = 0.0f64;
    let mut p2c_nonzero_frac_sum = 0.0f64;
    let mut p2c_ade_cold_ranks: Vec<usize> = Vec::new();
    let mut p2c_ade_mono_ranks: Vec<usize> = Vec::new();
    let mut p2c_ade_shiftpow_ranks: Vec<usize> = Vec::new();
    let mut p2c_ade_lowdeg_ranks: Vec<usize> = Vec::new();
    let mut p2c_add_ctrl_degs: Vec<usize> = Vec::new();
    let ade_full_dim = (ade_order_k + 1) * (ade_shift_l + 1);

    for (ci, curve) in p2_curves.iter().enumerate() {
        if p2_curve_bits[ci] > 14 {
            continue;
        }
        let dlog_tbl = curve.build_dlog_table();
        let max_im = *p2_interp_sizes.iter().max().unwrap();
        let pts = curve.x_ordered_points(max_im);
        for &im in &p2_interp_sizes {
            let xs: Vec<u64> = pts[..im]
                .iter()
                .map(|pt| match pt {
                    Point::Aff(x, _) => *x,
                    Point::Inf => unreachable!(),
                })
                .collect();
            let ys: Vec<u64> = pts[..im].iter().map(|pt| dlog_tbl[pt] % curve.p).collect();
            let poly = newton_interpolate(&xs, &ys, curve.p);
            let mut ok = true;
            for idx in 0..im {
                if eval_horner(&poly, xs[idx], curve.p).0 != ys[idx] {
                    ok = false;
                }
            }
            p2c_interp_total += 1;
            if ok {
                p2c_interp_exact += 1;
            }
            let deg = poly_degree(&poly);
            let nnz_coeffs = poly.iter().filter(|&&v| v != 0).count();
            p2c_deg_sat_sum += (deg as f64) / ((im - 1) as f64);
            p2c_nonzero_frac_sum += (nnz_coeffs as f64) / (im as f64);

            // Additive linear control: y = 3x + 7 mod p -> degree 1
            let ys_add: Vec<u64> = xs
                .iter()
                .map(|&x| mod_add(mod_mul(3, x, curve.p), 7, curve.p))
                .collect();
            let poly_add = newton_interpolate(&xs, &ys_add, curve.p);
            p2c_add_ctrl_degs.push(poly_degree(&poly_add));

            if im == ade_interp_m {
                // Shifted-derivative Wronskian span on L_DLP(x)
                let rk_cold = shifted_derivative_rank(&poly, ade_order_k, ade_shift_l, curve.p);
                p2c_ade_cold_ranks.push(rk_cold);

                // Positive control 1: monomial x^{M-1}
                let mut mono = vec![0u64; im];
                mono[im - 1] = 1;
                p2c_ade_mono_ranks.push(shifted_derivative_rank(
                    &mono,
                    ade_order_k,
                    ade_shift_l,
                    curve.p,
                ));

                // Positive control 2: shifted power (x + 5)^{M-1}
                let ys_sp: Vec<u64> = xs
                    .iter()
                    .map(|&x| mod_pow(mod_add(x, 5, curve.p), (im - 1) as u64, curve.p))
                    .collect();
                let sp_poly = newton_interpolate(&xs, &ys_sp, curve.p);
                p2c_ade_shiftpow_ranks.push(shifted_derivative_rank(
                    &sp_poly,
                    ade_order_k,
                    ade_shift_l,
                    curve.p,
                ));

                // Positive control 3: low-degree polynomial (degree 3)
                let mut lowdeg = vec![0u64; im];
                lowdeg[0] = 7;
                lowdeg[1] = 13;
                lowdeg[2] = 5;
                lowdeg[3] = 2;
                p2c_ade_lowdeg_ranks.push(shifted_derivative_rank(
                    &lowdeg,
                    ade_order_k,
                    ade_shift_l,
                    curve.p,
                ));
            }
        }
    }

    let p2_wall_ms = t_p2.elapsed().as_secs_f64() * 1000.0;

    // ========================================================================
    // PANEL 3: Live Paterson-Stockmeyer O(sqrt(d)) Circuit Evaluation vs Cold E(F_p) Pollard Rho
    // ========================================================================
    let t_p3 = Instant::now();
    let mut rng_p3_c = SplitMix64::new(s_p3_curve);
    let mut rng_p3_t = SplitMix64::new(s_p3_targets);
    let mut rng_p3_r = SplitMix64::new(s_p3_rho);
    let mut rng_p3_fb = SplitMix64::new(s_p3_fb);

    let mut p3_curves = Vec::with_capacity(p3_curve_bits.len());
    for &bits in &p3_curve_bits {
        p3_curves.push(Curve::sample_prime_order(bits, &mut rng_p3_c));
    }

    // Panel 3A: Exact Paterson-Stockmeyer non-scalar multiplication reduction on Phi_B
    let bench_curve = p3_curves.last().unwrap(); // 18-bit cold curve
    let bench_pts = bench_curve.x_ordered_points(600);
    let mut ps_bench_rows_json: Vec<String> = Vec::new();
    let mut ps_bench_all_exact = true;
    let mut ps_d512_reduction = 0.0f64;

    for &b_sz in &ps_bench_b_sizes {
        let x1 = match bench_pts[0] {
            Point::Aff(x, _) => x,
            Point::Inf => unreachable!(),
        };
        let b_xs: Vec<u64> = bench_pts[1..=b_sz]
            .iter()
            .map(|pt| match pt {
                Point::Aff(x, _) => *x,
                Point::Inf => unreachable!(),
            })
            .collect();
        let mut fc_build = FieldCounters::default();
        let phi_poly = build_phi_b_poly(bench_curve, x1, &b_xs, &mut fc_build);
        let deg = poly_degree(&phi_poly);

        let mut exact_here = true;
        let mut horner_ns = 0u64;
        let mut ps_ns = 0u64;
        let mut ps_tot = 0u64;
        for &pt in &bench_pts[b_sz + 1..b_sz + 17] {
            let Point::Aff(x2, _) = pt else { continue };
            let mut direct = 1u64;
            for &x3 in &b_xs {
                direct = mod_mul(
                    direct,
                    s3_eval_and_exact_grad(bench_curve, x1, x2, x3).0,
                    bench_curve.p,
                );
            }
            let (vh, h_ns, _) = eval_horner(&phi_poly, x2, bench_curve.p);
            let (vp, p_ns, p_tot) = eval_paterson_stockmeyer(&phi_poly, x2, bench_curve.p);
            if direct != vh || vh != vp {
                exact_here = false;
                ps_bench_all_exact = false;
            }
            horner_ns = h_ns;
            ps_ns = p_ns;
            ps_tot = p_tot;
        }
        let reduction = (horner_ns as f64) / (ps_ns.max(1) as f64);
        if b_sz == 256 {
            ps_d512_reduction = reduction;
        }
        ps_bench_rows_json.push(format!(
            "{{\"b_size\":{},\"poly_deg\":{},\"horner_non_scalar_muls\":{},\"ps_non_scalar_muls\":{},\"ps_total_muls\":{},\"non_scalar_reduction\":{:.4},\"all_exact\":{}}}",
            b_sz, deg, horner_ns, ps_ns, ps_tot, reduction, exact_here
        ));
    }

    // Panel 3B: Live 64/64 verified cold E(F_p) solves + Hensel Newton lift checks
    let mut hensel_total = 0u64;
    let mut hensel_exact = 0u64;

    let mut total_targets = 0u64;
    let mut rho_verified = 0u64;
    let mut n23_verified = 0u64;
    let mut n25_verified = 0u64;
    let mut max_rho_peak_bytes = 0usize;
    let mut rho_beats_n23_curves = 0usize;
    let mut rho_beats_n25_curves = 0usize;

    let mut xs_n_curve = Vec::new();
    let mut ys_rho_ops30 = Vec::new();
    let mut ys_rho_steps = Vec::new();
    let mut ys_n23_opt_ns = Vec::new();
    let mut ys_n23_ops30 = Vec::new();
    let mut ys_n25_opt_ns_la = Vec::new();
    let mut ys_n25_ops30 = Vec::new();
    let mut p3_curve_rows_json: Vec<String> = Vec::new();

    for (ci, curve) in p3_curves.iter().enumerate() {
        let s3_slp = build_s3_slp(curve);

        // Verify Hensel Newton lifts using Baur-Strassen derivative on S_3
        let mut h_ok = 0usize;
        for _ in 0..hensel_checks_per_curve {
            let s1 = 1 + rng_p3_t.gen_range(curve.n - 2);
            let s2 = 1 + rng_p3_t.gen_range(curve.n - 2);
            let p1 = curve.mul(s1, curve.g);
            let p2 = curve.mul(s2, curve.g);
            let p3 = curve.add(p1, p2);
            if let (Point::Aff(x1, _), Point::Aff(x2, _), Point::Aff(x3, _)) = (p1, p2, p3) {
                if x1 != x2 {
                    if let Some((_, res_p2)) = s3_hensel_newton_lift_p2(curve, &s3_slp, x1, x2, x3) {
                        hensel_total += 1;
                        if res_p2 == 0 {
                            hensel_exact += 1;
                            h_ok += 1;
                        }
                    }
                }
            }
        }

        let b_n23 = ((ps_n23_coeff * (curve.n as f64).powf(2.0 / 3.0)).ceil() as usize).max(8);
        let b_n25 = ((curve.n as f64).powf(0.4).ceil() as usize).max(8);

        let mut sum_rho_ops = 0.0;
        let mut sum_rho_steps = 0.0;
        let mut sum_rho_ms = 0.0;
        let mut sum_n23_opt = 0.0;
        let mut sum_n23_ops = 0.0;
        let mut sum_n23_ms = 0.0;
        let mut sum_n25_opt = 0.0;
        let mut sum_n25_ops = 0.0;
        let mut sum_n25_ms = 0.0;
        let mut peak_n23_ram = 0usize;
        let mut peak_n25_ram = 0usize;

        for _ in 0..p3_targets_per_curve {
            let k_true = 2 + rng_p3_t.gen_range(curve.n - 3);
            let q = curve.mul(k_true, curve.g);
            total_targets += 1;

            let r_seed = rng_p3_r.next_u64();
            let rho = solve_pollard_rho_w16(curve, q, rho_w, r_seed);
            assert!(rho.verified && rho.k_rec == k_true);
            rho_verified += 1;
            max_rho_peak_bytes = max_rho_peak_bytes.max(rho.peak_bytes);

            let fb_seed_1 = rng_p3_fb.next_u64();
            let res_n23 = solve_ps_batch_semaev(curve, q, b_n23, &s3_slp, fb_seed_1);
            assert!(res_n23.verified && res_n23.k_rec == k_true);
            n23_verified += 1;
            peak_n23_ram = peak_n23_ram.max(res_n23.peak_bytes);

            let fb_seed_2 = rng_p3_fb.next_u64();
            let res_n25 = solve_ps_batch_semaev(curve, q, b_n25, &s3_slp, fb_seed_2);
            assert!(res_n25.verified && res_n25.k_rec == k_true);
            n25_verified += 1;
            peak_n25_ram = peak_n25_ram.max(res_n25.peak_bytes);

            sum_rho_ops += rho.ops30 as f64;
            sum_rho_steps += rho.steps as f64;
            sum_rho_ms += rho.wall_ms;
            sum_n23_opt += res_n23.optimistic_n23_cost as f64;
            sum_n23_ops += res_n23.ops30 as f64;
            sum_n23_ms += res_n23.wall_ms;
            sum_n25_opt += res_n25.optimistic_n45_cost as f64;
            sum_n25_ops += res_n25.ops30 as f64;
            sum_n25_ms += res_n25.wall_ms;
        }

        let t_f = p3_targets_per_curve as f64;
        let m_rho_ops = sum_rho_ops / t_f;
        let m_rho_steps = sum_rho_steps / t_f;
        let m_rho_ms = sum_rho_ms / t_f;
        let m_n23_opt = sum_n23_opt / t_f;
        let m_n23_ops = sum_n23_ops / t_f;
        let m_n23_ms = sum_n23_ms / t_f;
        let m_n25_opt = sum_n25_opt / t_f;
        let m_n25_ops = sum_n25_ops / t_f;
        let m_n25_ms = sum_n25_ms / t_f;

        if m_rho_ops < m_n23_ops {
            rho_beats_n23_curves += 1;
        }
        if m_rho_ops < m_n25_ops {
            rho_beats_n25_curves += 1;
        }

        xs_n_curve.push(curve.n as f64);
        ys_rho_ops30.push(m_rho_ops);
        ys_rho_steps.push(m_rho_steps);
        ys_n23_opt_ns.push(m_n23_opt);
        ys_n23_ops30.push(m_n23_ops);
        ys_n25_opt_ns_la.push(m_n25_opt);
        ys_n25_ops30.push(m_n25_ops);

        p3_curve_rows_json.push(format!(
            "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"b_n23\":{},\"b_n25\":{},\"hensel_ok\":{},\"rho_mean_ops30\":{:.2},\"rho_mean_steps\":{:.2},\"rho_mean_ms\":{:.4},\"n23_mean_opt_ns\":{:.2},\"n23_mean_ops30\":{:.2},\"n23_mean_ms\":{:.4},\"n23_peak_bytes\":{},\"n25_mean_opt_ns_la\":{:.2},\"n25_mean_ops30\":{:.2},\"n25_mean_ms\":{:.4},\"n25_peak_bytes\":{}}}",
            ci,
            p3_curve_bits[ci],
            curve.p,
            curve.n,
            b_n23,
            b_n25,
            h_ok,
            m_rho_ops,
            m_rho_steps,
            m_rho_ms,
            m_n23_opt,
            m_n23_ops,
            m_n23_ms,
            peak_n23_ram,
            m_n25_opt,
            m_n25_ops,
            m_n25_ms,
            peak_n25_ram
        ));
    }

    let ols_rho_ops30 = ols_log2(&xs_n_curve, &ys_rho_ops30);
    let ols_rho_steps = ols_log2(&xs_n_curve, &ys_rho_steps);
    let ols_n23_opt_ns = ols_log2(&xs_n_curve, &ys_n23_opt_ns);
    let ols_n23_ops30 = ols_log2(&xs_n_curve, &ys_n23_ops30);
    let ols_n25_opt_ns_la = ols_log2(&xs_n_curve, &ys_n25_opt_ns_la);
    let ols_n25_ops30 = ols_log2(&xs_n_curve, &ys_n25_ops30);

    // 18b means (last 4 curves)
    let mean_last4 = |v: &[f64]| v[v.len() - 4..].iter().sum::<f64>() / 4.0;
    let b18_rho_ops30 = mean_last4(&ys_rho_ops30);
    let b18_n23_ops30 = mean_last4(&ys_n23_ops30);
    let b18_n25_ops30 = mean_last4(&ys_n25_ops30);
    let b18_n23_opt_ns = mean_last4(&ys_n23_opt_ns);
    let b18_n25_opt_ns_la = mean_last4(&ys_n25_opt_ns_la);
    let b18_rho_steps = mean_last4(&ys_rho_steps);

    let p3_wall_ms = t_p3.elapsed().as_secs_f64() * 1000.0;
    let total_wall_ms = t_global.elapsed().as_secs_f64() * 1000.0;

    // Aggregate Panel 2A summary by M
    let mut p2a_by_m_json: Vec<String> = Vec::new();
    let mut p2a_min_cold_sat = 1.0f64;
    for &m in &p2_m_sizes {
        let rows = &p2a_agg_by_m[&m];
        let cnt = rows.len() as f64;
        let mean_sat = |idx_fn: fn(&Rank7Tuple) -> usize| {
            rows.iter().map(|r| idx_fn(r) as f64 / (m as f64)).sum::<f64>() / cnt
        };
        let s_split = mean_sat(|r| r.0);
        let s_hankel = mean_sat(|r| r.1);
        let s_ind = mean_sat(|r| r.2);
        let s_wrap = mean_sat(|r| r.3);
        let max_add = rows.iter().map(|r| r.4).max().unwrap();
        let max_mul = rows.iter().map(|r| r.5).max().unwrap();
        let s_rand = mean_sat(|r| r.6);
        p2a_min_cold_sat = p2a_min_cold_sat.min(s_split).min(s_hankel).min(s_ind);
        p2a_by_m_json.push(format!(
            "{{\"m\":{},\"n_curves\":{},\"mean_sat_split\":{:.6},\"mean_sat_hankel\":{:.6},\"mean_sat_ind\":{:.6},\"mean_sat_wrap_ord\":{:.6},\"max_rk_add\":{},\"max_rk_mul\":{},\"mean_sat_rand\":{:.6}}}",
            m, rows.len(), s_split, s_hankel, s_ind, s_wrap, max_add, max_mul, s_rand
        ));
    }

    // Aggregate Panel 2B summary by |B|
    let mut p2b_by_b_json: Vec<String> = Vec::new();
    let mut p2b_phi_exact_ceiling_hits = 0usize;
    let mut p2b_phi_total_cells = 0usize;
    for &b_sz in &p2_b_sizes {
        let rows = &p2b_by_b[&b_sz];
        let cnt = rows.len() as f64;
        let expected_ceil = rows[0].1;
        let exact_hits = rows.iter().filter(|r| r.0 == r.1).count();
        p2b_phi_exact_ceiling_hits += exact_hits;
        p2b_phi_total_cells += rows.len();
        let mean_phi = rows.iter().map(|r| r.0 as f64).sum::<f64>() / cnt;
        let max_ctrl1 = rows.iter().map(|r| r.2).max().unwrap();
        let max_ctrl4 = rows.iter().map(|r| r.3).max().unwrap();
        let mean_zb = rows.iter().map(|r| r.4 as f64).sum::<f64>() / cnt;
        let mean_rand_zb = rows.iter().map(|r| r.5 as f64).sum::<f64>() / cnt;
        let mean_nnz = rows.iter().map(|r| r.6 as f64).sum::<f64>() / cnt;
        p2b_by_b_json.push(format!(
            "{{\"b_size\":{},\"n_curves\":{},\"expected_ceiling\":{},\"mean_rk_phi\":{:.4},\"exact_ceiling_hits\":{},\"max_rk_ctrl1\":{},\"max_rk_ctrl4\":{},\"mean_rk_zb\":{:.4},\"mean_rk_rand_zb\":{:.4},\"mean_nnz_zb\":{:.2}}}",
            b_sz, rows.len(), expected_ceil, mean_phi, exact_hits, max_ctrl1, max_ctrl4, mean_zb, mean_rand_zb, mean_nnz
        ));
    }

    let mean_zb_macro = p2b_macro_zb_ranks.iter().map(|x| x.0 as f64).sum::<f64>()
        / (p2b_macro_zb_ranks.len() as f64);
    let mean_rand_macro = p2b_macro_zb_ranks.iter().map(|x| x.1 as f64).sum::<f64>()
        / (p2b_macro_zb_ranks.len() as f64);

    let mean_deg_sat = p2c_deg_sat_sum / (p2c_interp_total as f64);
    let mean_nnz_frac = p2c_nonzero_frac_sum / (p2c_interp_total as f64);
    let mean_ade_cold =
        p2c_ade_cold_ranks.iter().sum::<usize>() as f64 / (p2c_ade_cold_ranks.len() as f64);
    let mean_ade_mono =
        p2c_ade_mono_ranks.iter().sum::<usize>() as f64 / (p2c_ade_mono_ranks.len() as f64);
    let mean_ade_shiftpow =
        p2c_ade_shiftpow_ranks.iter().sum::<usize>() as f64 / (p2c_ade_shiftpow_ranks.len() as f64);
    let mean_ade_lowdeg =
        p2c_ade_lowdeg_ranks.iter().sum::<usize>() as f64 / (p2c_ade_lowdeg_ranks.len() as f64);
    let max_add_ctrl_deg = *p2c_add_ctrl_degs.iter().max().unwrap();

    let s3_max_rank = *s3_fixed_x3_ranks.iter().max().unwrap();
    let s3_min_rank = *s3_fixed_x3_ranks.iter().min().unwrap();
    let anom_max_rank = *anom_ranks.iter().max().unwrap();

    // Emit structured JSON
    let json = format!(
        r#"{{
  "study_id": "PRIME-ABP-BAURSTRASSEN-CIRCUIT-SEMAEV-20261225",
  "expspec_id": "EXP-PABC-001",
  "total_wall_ms": {total_wall_ms:.3},
  "panel1": {{
    "wall_ms": {p1_wall_ms:.3},
    "n_prime_curves": {n_p1_curves},
    "n_anomalous_curves": {n_p1_anom},
    "psi_total_checks": {psi_total_checks},
    "psi_exact_matches": {psi_exact_matches},
    "psi_grad_matches": {psi_grad_matches},
    "psi_max_rev_op_ratio": {psi_max_rev_op_ratio:.6},
    "psi_max_comb_mul_ratio": {psi_max_comb_mul_ratio:.6},
    "s3_total_evals": {s3_total_evals},
    "s3_exact_grad_matches": {s3_exact_grad_matches},
    "s3_max_rev_op_ratio": {s3_max_rev_op_ratio:.6},
    "s3_max_comb_mul_ratio": {s3_max_comb_mul_ratio:.6},
    "s3_fixed_x3_min_rank": {s3_min_rank},
    "s3_fixed_x3_max_rank": {s3_max_rank},
    "factored_ctrl_total": {factored_ctrl_total},
    "factored_ctrl_exact": {factored_ctrl_exact},
    "anom_total_dlogs": {anom_total_dlogs},
    "anom_verified_dlogs": {anom_verified_dlogs},
    "anom_max_bivariate_rank": {anom_max_rank},
    "psi_k_scaling_rows": [{psi_k_scaling_rows}],
    "anomalous_rows": [{anom_rows_json}]
  }},
  "panel2": {{
    "wall_ms": {p2_wall_ms:.3},
    "n_curves": {n_p2_curves},
    "p2a_min_cold_saturation": {p2a_min_cold_sat:.6},
    "p2a_by_m": [{p2a_by_m_json}],
    "p2a_m128_rows": [{p2a_rows_json}],
    "p2b_grid_m": {p2_sem_m},
    "p2b_phi_exact_ceiling_hits": {p2b_phi_exact_ceiling_hits},
    "p2b_phi_total_cells": {p2b_phi_total_cells},
    "p2b_macro_zb_mean_rank": {mean_zb_macro:.4},
    "p2b_macro_rand_mean_rank": {mean_rand_macro:.4},
    "p2b_by_b": [{p2b_by_b_json}],
    "p2c_interp_total": {p2c_interp_total},
    "p2c_interp_exact": {p2c_interp_exact},
    "p2c_mean_deg_saturation": {mean_deg_sat:.6},
    "p2c_mean_nonzero_monomial_frac": {mean_nnz_frac:.6},
    "p2c_max_additive_ctrl_deg": {max_add_ctrl_deg},
    "p2c_ade_full_dim": {ade_full_dim},
    "p2c_ade_cold_mean_rank": {mean_ade_cold:.4},
    "p2c_ade_cold_min_rank": {min_ade_cold},
    "p2c_ade_mono_mean_rank": {mean_ade_mono:.4},
    "p2c_ade_shiftpow_mean_rank": {mean_ade_shiftpow:.4},
    "p2c_ade_lowdeg_mean_rank": {mean_ade_lowdeg:.4}
  }},
  "panel3": {{
    "wall_ms": {p3_wall_ms:.3},
    "n_curves": {n_p3_curves},
    "total_targets": {total_targets},
    "rho_verified": {rho_verified},
    "n23_verified": {n23_verified},
    "n25_verified": {n25_verified},
    "hensel_total": {hensel_total},
    "hensel_exact": {hensel_exact},
    "ps_bench_all_exact": {ps_bench_all_exact},
    "ps_d512_non_scalar_reduction": {ps_d512_reduction:.4},
    "max_rho_peak_bytes": {max_rho_peak_bytes},
    "rho_beats_n23_curves": {rho_beats_n23_curves},
    "rho_beats_n25_curves": {rho_beats_n25_curves},
    "b18_mean_rho_ops30": {b18_rho_ops30:.2},
    "b18_mean_rho_steps": {b18_rho_steps:.2},
    "b18_mean_n23_opt_ns": {b18_n23_opt_ns:.2},
    "b18_mean_n23_ops30": {b18_n23_ops30:.2},
    "b18_mean_n25_opt_ns_la": {b18_n25_opt_ns_la:.2},
    "b18_mean_n25_ops30": {b18_n25_ops30:.2},
    "b18_n23_vs_rho_ops30_ratio": {b18_n23_ratio:.4},
    "b18_n25_vs_rho_ops30_ratio": {b18_n25_ratio:.4},
    "ols_rho_ops30": {ols_rho_ops30},
    "ols_rho_steps": {ols_rho_steps},
    "ols_n23_opt_ns": {ols_n23_opt_ns},
    "ols_n23_ops30": {ols_n23_ops30},
    "ols_n25_opt_ns_la": {ols_n25_opt_ns_la},
    "ols_n25_ops30": {ols_n25_ops30},
    "ps_bench_rows": [{ps_bench_rows_json}],
    "curve_rows": [{p3_curve_rows_json}]
  }}
}}
"#,
        total_wall_ms = total_wall_ms,
        p1_wall_ms = p1_wall_ms,
        n_p1_curves = p1_curve_bits.len(),
        n_p1_anom = p1_anom_bits.len(),
        psi_total_checks = psi_total_checks,
        psi_exact_matches = psi_exact_matches,
        psi_grad_matches = psi_grad_matches,
        psi_max_rev_op_ratio = psi_max_rev_op_ratio,
        psi_max_comb_mul_ratio = psi_max_comb_mul_ratio,
        s3_total_evals = s3_total_evals,
        s3_exact_grad_matches = s3_exact_grad_matches,
        s3_max_rev_op_ratio = s3_max_rev_op_ratio,
        s3_max_comb_mul_ratio = s3_max_comb_mul_ratio,
        s3_min_rank = s3_min_rank,
        s3_max_rank = s3_max_rank,
        factored_ctrl_total = factored_ctrl_total,
        factored_ctrl_exact = factored_ctrl_exact,
        anom_total_dlogs = anom_total_dlogs,
        anom_verified_dlogs = anom_verified_dlogs,
        anom_max_rank = anom_max_rank,
        psi_k_scaling_rows = psi_k_scaling_rows.join(","),
        anom_rows_json = anom_rows_json.join(","),
        p2_wall_ms = p2_wall_ms,
        n_p2_curves = p2_curves.len(),
        p2a_min_cold_sat = p2a_min_cold_sat,
        p2a_by_m_json = p2a_by_m_json.join(","),
        p2a_rows_json = p2a_rows_json.join(","),
        p2_sem_m = p2_sem_m,
        p2b_phi_exact_ceiling_hits = p2b_phi_exact_ceiling_hits,
        p2b_phi_total_cells = p2b_phi_total_cells,
        mean_zb_macro = mean_zb_macro,
        mean_rand_macro = mean_rand_macro,
        p2b_by_b_json = p2b_by_b_json.join(","),
        p2c_interp_total = p2c_interp_total,
        p2c_interp_exact = p2c_interp_exact,
        mean_deg_sat = mean_deg_sat,
        mean_nnz_frac = mean_nnz_frac,
        max_add_ctrl_deg = max_add_ctrl_deg,
        ade_full_dim = ade_full_dim,
        mean_ade_cold = mean_ade_cold,
        min_ade_cold = *p2c_ade_cold_ranks.iter().min().unwrap(),
        mean_ade_mono = mean_ade_mono,
        mean_ade_shiftpow = mean_ade_shiftpow,
        mean_ade_lowdeg = mean_ade_lowdeg,
        p3_wall_ms = p3_wall_ms,
        n_p3_curves = p3_curves.len(),
        total_targets = total_targets,
        rho_verified = rho_verified,
        n23_verified = n23_verified,
        n25_verified = n25_verified,
        hensel_total = hensel_total,
        hensel_exact = hensel_exact,
        ps_bench_all_exact = ps_bench_all_exact,
        ps_d512_reduction = ps_d512_reduction,
        max_rho_peak_bytes = max_rho_peak_bytes,
        rho_beats_n23_curves = rho_beats_n23_curves,
        rho_beats_n25_curves = rho_beats_n25_curves,
        b18_rho_ops30 = b18_rho_ops30,
        b18_rho_steps = b18_rho_steps,
        b18_n23_opt_ns = b18_n23_opt_ns,
        b18_n23_ops30 = b18_n23_ops30,
        b18_n25_opt_ns_la = b18_n25_opt_ns_la,
        b18_n25_ops30 = b18_n25_ops30,
        b18_n23_ratio = b18_n23_ops30 / b18_rho_ops30,
        b18_n25_ratio = b18_n25_ops30 / b18_rho_ops30,
        ols_rho_ops30 = fmt_ols_json(&ols_rho_ops30),
        ols_rho_steps = fmt_ols_json(&ols_rho_steps),
        ols_n23_opt_ns = fmt_ols_json(&ols_n23_opt_ns),
        ols_n23_ops30 = fmt_ols_json(&ols_n23_ops30),
        ols_n25_opt_ns_la = fmt_ols_json(&ols_n25_opt_ns_la),
        ols_n25_ops30 = fmt_ols_json(&ols_n25_ops30),
        ps_bench_rows_json = ps_bench_rows_json.join(","),
        p3_curve_rows_json = p3_curve_rows_json.join(","),
    );

    if let Some(parent) = std::path::Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, &json).expect("write results.json");

    println!(
        "Wave 67B complete in {:.3} s | P1: psi {}/{} grad {}/{}, S3 {}/{} (max rev/fwd {:.2}x, comb_mul {:.2}x), Smart {}/{} (max rk {}) | P2: min cold sat {:.4}, Phi_B ceiling {}/{}, ADE cold {:.2}/{} | P3: PS d=512 {:.2}x, rho {}/{}, n23 {}/{} (opt slope {:.4}), n25 {}/{} (opt slope {:.4}) vs rho slope {:.4}",
        total_wall_ms / 1000.0,
        psi_exact_matches,
        psi_total_checks,
        psi_grad_matches,
        psi_total_checks,
        s3_exact_grad_matches,
        s3_total_evals,
        psi_max_rev_op_ratio.max(s3_max_rev_op_ratio),
        psi_max_comb_mul_ratio.max(s3_max_comb_mul_ratio),
        anom_verified_dlogs,
        anom_total_dlogs,
        anom_max_rank,
        p2a_min_cold_sat,
        p2b_phi_exact_ceiling_hits,
        p2b_phi_total_cells,
        mean_ade_cold,
        ade_full_dim,
        ps_d512_reduction,
        rho_verified,
        total_targets,
        n23_verified,
        total_targets,
        ols_n23_opt_ns.slope,
        n25_verified,
        total_targets,
        ols_n25_opt_ns_la.slope,
        ols_rho_ops30.slope
    );
}
