#![forbid(unsafe_code)]

use prime_eds_somos_nets::*;
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let pat = format!("\"{}\"", key);
    let idx = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {} in SEEDS.json", key));
    let rest = &json[idx + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("failed parsing u64 for {}: {}", key, e))
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{}\"", key);
    let idx = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {} in SEEDS.json", key));
    let rest = &json[idx + pat.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb + 1..].find(']').expect("missing ]");
    let body = &rest[lb + 1..lb + 1 + rb];
    body.split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("bad u32 in array"))
            }
        })
        .collect()
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{:.6}", v)
    } else {
        "0.0".to_string()
    }
}

fn json_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{},\"intercept\":{},\"r2\":{},\"ci_lo\":{},\"ci_hi\":{}}}",
        o.n,
        fmt_f64(o.slope),
        fmt_f64(o.intercept),
        fmt_f64(o.r2),
        fmt_f64(o.ci_lo),
        fmt_f64(o.ci_hi),
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => panic!("Unknown flag: {}", other),
        }
        i += 1;
    }

    let seeds_path = seeds_path.expect("missing --seeds <path>");
    let out_path = out_path.expect("missing --out <path>");
    let seeds_txt = fs::read_to_string(&seeds_path).expect("failed reading SEEDS.json");

    let t_total = Instant::now();

    let s_cold = parse_u64_field(&seeds_txt, "cold_curve_gen");
    let s_eds_idx = parse_u64_field(&seeds_txt, "eds_random_indices");
    let s_ward = parse_u64_field(&seeds_txt, "ward_random_pairs");
    let s_k2 = parse_u64_field(&seeds_txt, "k2_supersingular_gen");
    let s_k2_bilin = parse_u64_field(&seeds_txt, "k2_bilinearity_pairs");
    let s_k2_mov = parse_u64_field(&seeds_txt, "k2_mov_targets");
    let s_lfsr = parse_u64_field(&seeds_txt, "bm_lfsr_control");
    let s_leak = parse_u64_field(&seeds_txt, "net2d_leakage_targets");
    let s_e2e_q = parse_u64_field(&seeds_txt, "e2e_ecdlp_targets");
    let s_e2e_rho = parse_u64_field(&seeds_txt, "e2e_rho_walks");

    let cold_bits = parse_u32_array(&seeds_txt, "cold_curve_bits");
    let k2_bits = parse_u32_array(&seeds_txt, "k2_supersingular_bits");
    let bm_lengths: Vec<usize> = parse_u32_array(&seeds_txt, "bm_lengths")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let hankel_sizes: Vec<usize> = parse_u32_array(&seeds_txt, "hankel_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();

    let eds_prefix_len = parse_u64_field(&seeds_txt, "eds_prefix_len") as usize;
    let eds_large_samples = parse_u64_field(&seeds_txt, "eds_large_samples_per_curve") as usize;
    let ward_pairs_per_curve = parse_u64_field(&seeds_txt, "ward_pairs_per_curve") as usize;
    let full_rank_max_bits = parse_u64_field(&seeds_txt, "full_rank_apparition_max_bits") as u32;
    let quasi_checks_per_curve = parse_u64_field(&seeds_txt, "quasi_period_checks_per_curve") as usize;
    let char0_terms = parse_u64_field(&seeds_txt, "char0_eds_terms") as usize;

    let bilin_pairs = parse_u64_field(&seeds_txt, "bilinearity_pairs_per_curve") as usize;
    let net2d_id_checks = parse_u64_field(&seeds_txt, "net2d_identity_checks_per_curve") as usize;
    let mov_targets_per_curve = parse_u64_field(&seeds_txt, "mov_targets_per_curve") as usize;

    let lfsr_order = parse_u64_field(&seeds_txt, "lfsr_control_order") as usize;
    let grid_bound = parse_u64_field(&seeds_txt, "net2d_zero_grid_bound") as usize;
    let grid_bound_large = parse_u64_field(&seeds_txt, "net2d_zero_grid_large_bound") as usize;
    let planted_zeros_per_curve = parse_u64_field(&seeds_txt, "net2d_planted_zeros_per_curve") as usize;
    let leakage_targets_per_curve = parse_u64_field(&seeds_txt, "leakage_targets_per_curve") as usize;

    let e2e_max_bits = parse_u64_field(&seeds_txt, "e2e_max_bits") as u32;
    let rho_targets_per_curve = parse_u64_field(&seeds_txt, "rho_targets_per_curve") as usize;

    // ------------------------------------------------------------------------
    // Generate corpora deterministically
    // ------------------------------------------------------------------------
    let mut rng_cold = SplitMix64::new(s_cold);
    let cold_curves: Vec<ColdCurveInstance> = cold_bits
        .iter()
        .map(|&b| generate_cold_prime_curve(b, &mut rng_cold))
        .collect();

    let mut rng_k2 = SplitMix64::new(s_k2);
    let k2_curves: Vec<K2SupersingularInstance> = k2_bits
        .iter()
        .map(|&b| generate_k2_supersingular_curve(b, &mut rng_k2))
        .collect();

    // ========================================================================
    // PANEL 1: Live Positive Control A (1D EDS, Ward/Somos-4, Shipsey,
    //          Quasi-Periodicity, Rank of Apparition, Char-0 Z-Divisibility)
    // ========================================================================
    let mut rng_idx = SplitMix64::new(s_eds_idx);
    let mut rng_ward = SplitMix64::new(s_ward);

    let mut p1_index_checks = 0usize;
    let mut p1_index_passed = 0usize;
    let mut p1_ward_checks = 0usize;
    let mut p1_ward_passed = 0usize;
    let mut p1_full_rank_curves = 0usize;
    let mut p1_full_rank_passed = 0usize;
    let mut p1_boundary_rank_curves = 0usize;
    let mut p1_boundary_rank_passed = 0usize;
    let mut p1_quasi_checks = 0usize;
    let mut p1_quasi_passed = 0usize;
    let mut p1_u_sq_checks = 0usize;
    let mut p1_u_sq_passed = 0usize;
    let mut p1_legendre_verified = 0usize;
    let mut p1_legendre_total = 0usize;

    for inst in &cold_curves {
        let curve = inst.curve;
        let g = inst.generator;
        let p = curve.p;
        let n = curve.order;
        let mut ctr = FieldCounter::default();
        let init = Eds1DInit::from_point(curve, g, &mut ctr);

        if inst.bits <= 16 {
            p1_legendre_total += 1;
            if exact_point_count_legendre(curve) == n {
                p1_legendre_verified += 1;
            }
        }

        let seq_len = eds_prefix_len.max(520);
        let psi = eds_division_poly_seq(curve, g, seq_len);
        let ward_seq = eds_ward_somos4_seq(curve, g, seq_len, &mut ctr);

        // 1. Exact agreement W_k(psi) == W_k(Ward/Somos-4) == W_k(Shipsey O(log k)) on 1..=256
        for k in 1..=eds_prefix_len {
            p1_index_checks += 1;
            let sh = shipsey_eval(&init, k as u64, &mut ctr);
            if psi[k] == ward_seq[k] && psi[k] == sh {
                p1_index_passed += 1;
            }
        }

        // 2. Quasi-periodicity W_{k+N} == u * v^k * W_k mod p + large-index Shipsey checks up to 3*N
        let w_nm1 = shipsey_eval(&init, n - 1, &mut ctr);
        let w_n = shipsey_eval(&init, n, &mut ctr);
        let w_np1 = shipsey_eval(&init, n + 1, &mut ctr);
        let w_np2 = shipsey_eval(&init, n + 2, &mut ctr);
        let w_2n = shipsey_eval(&init, 2 * n, &mut ctr);

        p1_boundary_rank_curves += 1;
        if w_n == 0 && w_nm1 != 0 && w_np1 != 0 && w_2n == 0 {
            p1_boundary_rank_passed += 1;
        }

        let v = mul_mod_raw(
            w_np2,
            inv_mod_raw(mul_mod_raw(init.w2, w_np1, p), p).unwrap(),
            p,
        );
        let u = mul_mod_raw(w_np1, inv_mod_raw(v, p).unwrap(), p);

        p1_u_sq_checks += 1;
        if mul_mod_raw(u, u, p) == neg_mod(mul_mod_raw(w_np1, w_nm1, p), p) {
            p1_u_sq_passed += 1;
        }

        let mut vk = 1u64;
        for (k, &psi_k) in psi
            .iter()
            .enumerate()
            .take(quasi_checks_per_curve + 1)
            .skip(1)
        {
            vk = mul_mod_raw(vk, v, p);
            p1_quasi_checks += 1;
            let lhs = shipsey_eval(&init, (k as u64) + n, &mut ctr);
            let rhs = mul_mod_raw(mul_mod_raw(u, vk, p), psi_k, p);
            if lhs == rhs {
                p1_quasi_passed += 1;
            }
        }

        // Large-index random parity checks against x([k]P) = x(P) - W_{k-1}W_{k+1}/W_k^2
        for _ in 0..eds_large_samples {
            let k = rng_idx.gen_range(2, 3 * n);
            p1_index_checks += 1;
            let blk = shipsey_eval_block(&init, k, &mut ctr);
            let pt_k = curve.scalar_mul(k, g, &mut ctr);
            if pt_k.inf {
                if blk[3] == 0 {
                    p1_index_passed += 1;
                }
            } else if blk[3] != 0 {
                let x_eds = sub_mod(
                    g.x,
                    mul_mod_raw(
                        mul_mod_raw(blk[2], blk[4], p),
                        inv_mod_raw(mul_mod_raw(blk[3], blk[3], p), p).unwrap(),
                        p,
                    ),
                    p,
                );
                if x_eds == pt_k.x {
                    p1_index_passed += 1;
                }
            }
        }

        // 3. Ward bilinear recurrence across random (m, n_idx) pairs
        for _ in 0..ward_pairs_per_curve {
            let m = rng_ward.gen_range(3, eds_prefix_len as u64 / 2) as usize;
            let n_idx = rng_ward.gen_range(1, m as u64) as usize;
            p1_ward_checks += 1;
            let lhs = mul_mod_raw(psi[m + n_idx], psi[m - n_idx], p);
            let t1 = mul_mod_raw(
                mul_mod_raw(psi[m + 1], psi[m - 1], p),
                mul_mod_raw(psi[n_idx], psi[n_idx], p),
                p,
            );
            let t2 = mul_mod_raw(
                mul_mod_raw(psi[n_idx + 1], psi[n_idx - 1], p),
                mul_mod_raw(psi[m], psi[m], p),
                p,
            );
            if lhs == sub_mod(t1, t2, p) {
                p1_ward_passed += 1;
            }
        }

        // 4. Exhaustive rank-of-apparition check on all curves with bits <= full_rank_max_bits
        if inst.bits <= full_rank_max_bits {
            p1_full_rank_curves += 1;
            let full_seq = eds_ward_somos4_seq(curve, g, n as usize, &mut ctr);
            let ok = full_seq[n as usize] == 0 && full_seq[1..(n as usize)].iter().all(|&x| x != 0);
            if ok {
                p1_full_rank_passed += 1;
            }
        }
    }

    // Char-0 Z-EDS divisibility control on 4 rational curves
    let char0_reports = [
        run_char0_eds_curve(
            Char0CurveSpec { label: "37a1", a1: 0, a2: 0, a3: 1, a4: -1, a6: 0, px: 0, py: 0 },
            char0_terms,
        ),
        run_char0_eds_curve(
            Char0CurveSpec { label: "43a1", a1: 0, a2: 1, a3: 1, a4: 0, a6: 0, px: 0, py: 0 },
            char0_terms,
        ),
        run_char0_eds_curve(
            Char0CurveSpec { label: "53a1", a1: 1, a2: -1, a3: 1, a4: 0, a6: 0, px: 0, py: 0 },
            char0_terms,
        ),
        run_char0_eds_curve(
            Char0CurveSpec { label: "mordell_y2_x3_m2", a1: 0, a2: 0, a3: 0, a4: 0, a6: -2, px: 3, py: 5 },
            24,
        ),
    ];

    // ========================================================================
    // PANEL 2: Live Positive Control B (Stange 2D Elliptic Net & k = 2 MOV)
    // ========================================================================
    let mut rng_bilin = SplitMix64::new(s_k2_bilin);
    let mut rng_mov = SplitMix64::new(s_k2_mov);

    let mut p2_net2d_id_checks = 0usize;
    let mut p2_net2d_id_passed = 0usize;
    let mut p2_bilin_checks = 0usize;
    let mut p2_bilin_passed = 0usize;
    let mut p2_nondeg_checks = 0usize;
    let mut p2_nondeg_passed = 0usize;
    let mut p2_mov_solves = 0usize;
    let mut p2_mov_verified = 0usize;

    let mut p2_rows_json = Vec::new();
    let mut p2_ns = Vec::new();
    let mut p2_pair_fmuls = Vec::new();
    let mut p2_total_fmuls = Vec::new();
    let mut p2_wall_ns_vec = Vec::new();

    for (ci, inst) in k2_curves.iter().enumerate() {
        let curve = inst.curve;
        let p = curve.p;
        let n = curve.order;
        let g = inst.generator;
        let phi_g = curve.distortion_phi(g);
        let mut ctr = FieldCounter::default();

        // 1. Verify 2D net bilinear identities over F_p on (g, q_aux = [7]g)
        let q_aux = curve.scalar_mul(7, g, &mut ctr);
        let net_fp = StangeNetFp::new(curve, g, q_aux, &mut ctr).expect("valid 2D net");
        let grid = net_fp.build_grid(8).expect("valid 2D grid");
        let get_w = |a: i64, b: i64| -> u64 { grid[(b + 8) as usize][(a + 8) as usize] };
        for _ in 0..net2d_id_checks {
            // Check fundamental 3-term 2D net identity with s = (0, 0)
            let p_v = (
                rng_bilin.gen_range(0, 5) as i64 - 2,
                rng_bilin.gen_range(0, 5) as i64 - 2,
            );
            let q_v = (
                rng_bilin.gen_range(0, 5) as i64 - 2,
                rng_bilin.gen_range(0, 5) as i64 - 2,
            );
            let r_v = (
                rng_bilin.gen_range(0, 5) as i64 - 2,
                rng_bilin.gen_range(0, 5) as i64 - 2,
            );
            p2_net2d_id_checks += 1;
            let t1 = mul_mod_raw(
                mul_mod_raw(get_w(p_v.0 + q_v.0, p_v.1 + q_v.1), get_w(p_v.0 - q_v.0, p_v.1 - q_v.1), p),
                mul_mod_raw(get_w(r_v.0, r_v.1), get_w(r_v.0, r_v.1), p),
                p,
            );
            let t2 = mul_mod_raw(
                mul_mod_raw(get_w(q_v.0 + r_v.0, q_v.1 + r_v.1), get_w(q_v.0 - r_v.0, q_v.1 - r_v.1), p),
                mul_mod_raw(get_w(p_v.0, p_v.1), get_w(p_v.0, p_v.1), p),
                p,
            );
            let t3 = mul_mod_raw(
                mul_mod_raw(get_w(r_v.0 + p_v.0, r_v.1 + p_v.1), get_w(r_v.0 - p_v.0, r_v.1 - p_v.1), p),
                mul_mod_raw(get_w(q_v.0, q_v.1), get_w(q_v.0, q_v.1), p),
                p,
            );
            if add_mod(add_mod(t1, t2, p), t3, p) == 0 {
                p2_net2d_id_passed += 1;
            }
        }

        // 2. Non-degeneracy & bilinearity of Stange net-only Tate pairing
        let e_base = StangeNetFp2::tate_pairing(curve, PointFp2::from_fp(g), phi_g, n, &mut ctr)
            .expect("valid net Tate pairing");
        p2_nondeg_checks += 1;
        if e_base != Fp2::ONE && e_base.pow_u128(n as u128, p, &mut ctr) == Fp2::ONE {
            p2_nondeg_passed += 1;
        }
        for _ in 0..bilin_pairs {
            let a = rng_bilin.gen_range(2, n - 2);
            let b = rng_bilin.gen_range(2, n - 2);
            let ap = curve.scalar_mul(a, g, &mut ctr);
            let bq = curve.scalar_mul_fp2(b, phi_g, &mut ctr);
            let e_ab = StangeNetFp2::tate_pairing(curve, PointFp2::from_fp(ap), bq, n, &mut ctr)
                .expect("valid net Tate pairing ab");
            let expected = e_base.pow_u128((a as u128) * (b as u128), p, &mut ctr);
            p2_bilin_checks += 1;
            if e_ab == expected {
                p2_bilin_passed += 1;
            }
        }

        // 3. Live net-only MOV discrete-log recovery
        let mut curve_pair_fmul = 0u64;
        let mut curve_total_fmul = 0u64;
        let mut curve_wall_ns = 0u64;
        let mut curve_verified = 0usize;
        for _ in 0..mov_targets_per_curve {
            let k_sec = rng_mov.gen_range(2, n - 2);
            let q_pt = curve.scalar_mul(k_sec, g, &mut ctr);
            let mov = stange_net_k2_mov_solve(curve, g, q_pt).expect("MOV solve must succeed");
            p2_mov_solves += 1;
            if mov.verified && mov.k_rec == k_sec {
                p2_mov_verified += 1;
                curve_verified += 1;
            }
            curve_pair_fmul += mov.pairing_fmul;
            curve_total_fmul += mov.total_fmul;
            curve_wall_ns += mov.wall_ns;
        }
        let mean_pair_fmul = curve_pair_fmul as f64 / mov_targets_per_curve as f64;
        let mean_total_fmul = curve_total_fmul as f64 / mov_targets_per_curve as f64;
        let mean_wall_ns = curve_wall_ns as f64 / mov_targets_per_curve as f64;
        p2_ns.push(n as f64);
        p2_pair_fmuls.push(mean_pair_fmul);
        p2_total_fmuls.push(mean_total_fmul);
        p2_wall_ns_vec.push(mean_wall_ns);

        p2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"cofactor\":{},\"mov_verified\":{},\"mean_pairing_fmul\":{},\"mean_total_fmul\":{},\"mean_wall_ns\":{}}}",
            ci, inst.bits, p, n, inst.cofactor, curve_verified, fmt_f64(mean_pair_fmul), fmt_f64(mean_total_fmul), fmt_f64(mean_wall_ns)
        ));
    }

    let p2_ols_pair_fmul = ols_log2(&p2_ns, &p2_pair_fmuls);
    let p2_ols_total_fmul = ols_log2(&p2_ns, &p2_total_fmuls);

    // ========================================================================
    // PANEL 3: Core Cold E(F_p) Audit (BM Linear Complexity, Hankel Rank,
    //          2D Net Zero-Equivalence, & Statistical Leakage Audit)
    // ========================================================================
    let mut rng_lfsr = SplitMix64::new(s_lfsr);
    let mut rng_leak = SplitMix64::new(s_leak);

    // 3A. Berlekamp-Massey & Hankel across all 32 curves
    let mut bm_w_ratios: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut bm_r_ratios: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut bm_lfsr_vals: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut hankel_w_full: HashMap<usize, (usize, usize)> = HashMap::new();
    let mut hankel_r_full: HashMap<usize, (usize, usize)> = HashMap::new();
    let mut hankel_lfsr_exact: HashMap<usize, (usize, usize)> = HashMap::new();

    for &len in &bm_lengths {
        bm_w_ratios.insert(len, Vec::new());
        bm_r_ratios.insert(len, Vec::new());
        bm_lfsr_vals.insert(len, Vec::new());
    }
    for &m in &hankel_sizes {
        hankel_w_full.insert(m, (0, 0));
        hankel_r_full.insert(m, (0, 0));
        hankel_lfsr_exact.insert(m, (0, 0));
    }

    let max_bm = *bm_lengths.iter().max().unwrap();
    for inst in &cold_curves {
        let curve = inst.curve;
        let p = curve.p;
        let psi = eds_division_poly_seq(curve, inst.generator, max_bm + 4);
        let w_seq = &psi[1..=max_bm];
        let mut r_seq = Vec::with_capacity(max_bm);
        for k in 1..=max_bm {
            let ratio = if psi[k] != 0 {
                mul_mod_raw(psi[k + 1], inv_mod_raw(psi[k], p).unwrap(), p)
            } else {
                0
            };
            r_seq.push(ratio);
        }

        // Order-8 LFSR control over F_p
        let mut coeffs = vec![0u64; lfsr_order];
        let mut lfsr = vec![0u64; max_bm];
        for j in 0..lfsr_order {
            coeffs[j] = rng_lfsr.gen_range(1, p);
            lfsr[j] = rng_lfsr.gen_range(1, p);
        }
        for t in lfsr_order..max_bm {
            let mut acc = 0u64;
            for j in 0..lfsr_order {
                acc = add_mod(acc, mul_mod_raw(coeffs[j], lfsr[t - 1 - j], p), p);
            }
            lfsr[t] = acc;
        }

        for &len in &bm_lengths {
            let lw = berlekamp_massey_fp(&w_seq[..len], p);
            let lr = berlekamp_massey_fp(&r_seq[..len], p);
            let ll = berlekamp_massey_fp(&lfsr[..len], p);
            bm_w_ratios.get_mut(&len).unwrap().push(lw as f64 / (len as f64 / 2.0));
            bm_r_ratios.get_mut(&len).unwrap().push(lr as f64 / (len as f64 / 2.0));
            bm_lfsr_vals.get_mut(&len).unwrap().push(ll);
        }

        for &m in &hankel_sizes {
            let rw = hankel_rank_fp(w_seq, m, p);
            let rr = hankel_rank_fp(&r_seq, m, p);
            let rl = hankel_rank_fp(&lfsr, m, p);
            let ew = hankel_w_full.get_mut(&m).unwrap();
            ew.1 += 1;
            if rw == m {
                ew.0 += 1;
            }
            let er = hankel_r_full.get_mut(&m).unwrap();
            er.1 += 1;
            if rr == m {
                er.0 += 1;
            }
            let el = hankel_lfsr_exact.get_mut(&m).unwrap();
            el.1 += 1;
            if rl == lfsr_order {
                el.0 += 1;
            }
        }
    }

    // 3B. 2D Net Zero-Equivalence Audit + Planted Zeros + Coordinate-Only Leakage Audit
    let mut zeq_grid_total = 0usize;
    let mut zeq_grid_matched = 0usize;
    let mut zeq_grid_zeros_found = 0usize;
    let mut zeq_planted_total = 0usize;
    let mut zeq_planted_matched = 0usize;

    let feature_names = [
        "W(1,-1)",
        "W(2,1)",
        "W(1,2)",
        "W(2,-1)",
        "W(3,1)",
        "W(2,1)/W(1,1)",
        "W(3,1)/W(2,1)",
        "W(2,2)/W(1,2)",
    ];
    let mut feat_vals: Vec<Vec<f64>> = vec![Vec::new(); feature_names.len()];
    let mut y_lsb: Vec<u8> = Vec::new();
    let mut y_msb: Vec<u8> = Vec::new();
    let mut y_half: Vec<u8> = Vec::new();

    for (ci, inst) in cold_curves.iter().enumerate() {
        let curve = inst.curve;
        let p = curve.p;
        let n = curve.order;
        let g = inst.generator;
        let mut ctr = FieldCounter::default();

        // Pick deterministic primary target Q = [k]G for zero-equivalence audit
        let k_zeq = rng_leak.gen_range(10, n - 10);
        let q_zeq = curve.scalar_mul(k_zeq, g, &mut ctr);
        let net = StangeNetFp::new(curve, g, q_zeq, &mut ctr).expect("valid 2D net");

        // Full grid |a|, |b| <= 16 on all 32 curves, and |a|, |b| <= 32 on 12b curves (first 4)
        let bnd = if ci < 4 { grid_bound_large } else { grid_bound };
        let grid = net.build_grid(bnd).expect("valid zero-eq grid");
        for b in -(bnd as i64)..=(bnd as i64) {
            for a in -(bnd as i64)..=(bnd as i64) {
                let w = grid[(b + bnd as i64) as usize][(a + bnd as i64) as usize];
                let lin = (((a as i128) + (b as i128) * (k_zeq as i128)).rem_euclid(n as i128)) as u64;
                zeq_grid_total += 1;
                if (w == 0) == (lin == 0) {
                    zeq_grid_matched += 1;
                }
                if w == 0 {
                    zeq_grid_zeros_found += 1;
                }
            }
        }

        // Planted exact non-trivial zeros (a, b) with b in 1..=planted_zeros_per_curve and a + b*k == 0 mod N
        for b_p in 1..=planted_zeros_per_curve {
            let rem = (((b_p as u128) * (k_zeq as u128)) % (n as u128)) as u64;
            let a_p = if rem == 0 { 0i64 } else { (n - rem) as i64 };
            // Verify W(a_p, b_p) == 0 AND W(a_p + 1, b_p) != 0
            if let (Some(w_zero), Some(w_near)) = (
                net.eval_arbitrary_small_b(a_p, b_p, &mut ctr),
                net.eval_arbitrary_small_b(a_p + 1, b_p, &mut ctr),
            ) {
                zeq_planted_total += 1;
                if w_zero == 0 && w_near != 0 {
                    zeq_planted_matched += 1;
                }
            }
        }

        // Statistical leakage audit: 64 independent secret targets per curve (2,048 total)
        let mut collected = 0usize;
        let msb_shift = 63 - n.leading_zeros();
        let half_n = n / 2;
        while collected < leakage_targets_per_curve {
            let k_sec = rng_leak.gen_range(3, n - 3);
            let q_sec = curve.scalar_mul(k_sec, g, &mut ctr);
            let net_s = match StangeNetFp::new(curve, g, q_sec, &mut ctr) {
                Some(v) => v,
                None => continue,
            };
            let w1_m1 = net_s.w1_m1;
            let w2_1 = net_s.w2_1;
            let w1_2 = add_mod(w2_1, w1_m1, p);
            let w2_m1 = net_s.w2_m1;
            let w3_1 = mul_mod_raw(
                net_s.w1_m1_inv,
                sub_mod(net_s.eds_p.w3, mul_mod_raw(w2_1, net_s.eds_p.w2_sq, p), p),
                p,
            );
            // W(2, 2) = (W(3,1)W(1,1) + W(1,-1)W(2,1)^2) / W(2,0)
            let w2_2 = mul_mod_raw(
                add_mod(w3_1, mul_mod_raw(w1_m1, mul_mod_raw(w2_1, w2_1, p), p), p),
                net_s.eds_p.w2_inv,
                p,
            );
            if w2_1 == 0 || w1_2 == 0 {
                continue;
            }
            let r_21_11 = w2_1;
            let r_31_21 = mul_mod_raw(w3_1, inv_mod_raw(w2_1, p).unwrap(), p);
            let r_22_12 = mul_mod_raw(w2_2, inv_mod_raw(w1_2, p).unwrap(), p);

            let pf = p as f64;
            let vals = [
                w1_m1 as f64 / pf,
                w2_1 as f64 / pf,
                w1_2 as f64 / pf,
                w2_m1 as f64 / pf,
                w3_1 as f64 / pf,
                r_21_11 as f64 / pf,
                r_31_21 as f64 / pf,
                r_22_12 as f64 / pf,
            ];
            for (fi, &v) in vals.iter().enumerate() {
                feat_vals[fi].push(v);
            }
            y_lsb.push((k_sec & 1) as u8);
            y_msb.push(((k_sec >> (msb_shift - 1)) & 1) as u8);
            y_half.push(u8::from(k_sec < half_n));
            collected += 1;
        }
    }

    let mut leakage_metrics = Vec::new();
    let targets: [(&str, &[u8]); 3] = [("LSB(k)", &y_lsb), ("MSB(k)", &y_msb), ("k<N/2", &y_half)];
    for (fi, &fname) in feature_names.iter().enumerate() {
        for &(tname, y_vec) in &targets {
            leakage_metrics.push(compute_leakage_metric(fname, tname, &feat_vals[fi], y_vec));
        }
    }
    // Calibrated planted-leakage positive control
    let planted_x: Vec<f64> = y_lsb.iter().map(|&b| b as f64).collect();
    let planted_ctrl = compute_leakage_metric("planted_lsb_oracle", "LSB(k)", &planted_x, &y_lsb);

    let max_abs_z_leak = leakage_metrics
        .iter()
        .map(|m| m.z_auc.abs())
        .fold(0.0f64, f64::max);
    let max_abs_corr_leak = leakage_metrics
        .iter()
        .map(|m| m.corr.abs())
        .fold(0.0f64, f64::max);
    let mean_auc_leak =
        leakage_metrics.iter().map(|m| m.auc).sum::<f64>() / leakage_metrics.len() as f64;
    let min_auc_leak = leakage_metrics
        .iter()
        .map(|m| m.auc)
        .fold(1.0f64, f64::min);
    let max_auc_leak = leakage_metrics
        .iter()
        .map(|m| m.auc)
        .fold(0.0f64, f64::max);
    let mean_mi_leak =
        leakage_metrics.iter().map(|m| m.mi_bc_bits).sum::<f64>() / leakage_metrics.len() as f64;
    let max_mi_leak = leakage_metrics
        .iter()
        .map(|m| m.mi_bc_bits)
        .fold(0.0f64, f64::max);

    // ========================================================================
    // PANEL 4: End-to-End Live ECDLP Benchmarks (12b..18b, 28 Cold Curves)
    // ========================================================================
    let mut rng_e2e_q = SplitMix64::new(s_e2e_q);
    let mut rng_e2e_rho = SplitMix64::new(s_e2e_rho);

    let mut e2e_rows_json = Vec::new();
    let mut e2e_ns = Vec::new();
    let mut rho_steps_vec = Vec::new();
    let mut scan_steps_vec = Vec::new();
    let mut bsgs_steps_vec = Vec::new();
    let mut rho_fmuls = Vec::new();
    let mut rho_ops30s = Vec::new();
    let mut rho_walls = Vec::new();
    let mut scan_fmuls = Vec::new();
    let mut scan_ops30s = Vec::new();
    let mut scan_walls = Vec::new();
    let mut bsgs_fmuls = Vec::new();
    let mut bsgs_ops30s = Vec::new();
    let mut bsgs_walls = Vec::new();

    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_scan_solves = 0usize;
    let mut total_scan_verified = 0usize;
    let mut total_bsgs_solves = 0usize;
    let mut total_bsgs_verified = 0usize;
    let mut max_rho_ram = 0usize;
    let mut bits18_rho_fmul_sum = 0.0;
    let mut bits18_bsgs_fmul_sum = 0.0;
    let mut bits18_scan_fmul_sum = 0.0;
    let mut bits18_bsgs_ram_sum = 0.0;
    let mut bits18_count = 0usize;

    for (ci, inst) in cold_curves.iter().enumerate() {
        if inst.bits > e2e_max_bits {
            continue;
        }
        let curve = inst.curve;
        let g = inst.generator;
        let n = curve.order;
        let mut ctr = FieldCounter::default();

        // Primary target Q_0 shared by all 3 cold solvers (choose k in [N/4, 3N/4] for fair non-trivial scan)
        let k0 = rng_e2e_q.gen_range(n / 4, (3 * n) / 4);
        let q0 = curve.scalar_mul(k0, g, &mut ctr);

        let r_scan = solve_eds_zero_scan(curve, g, q0);
        total_scan_solves += 1;
        if r_scan.verified && r_scan.k_rec == k0 {
            total_scan_verified += 1;
        }

        let r_bsgs = solve_elliptic_net_2d_bsgs(curve, g, q0);
        total_bsgs_solves += 1;
        if r_bsgs.verified && r_bsgs.k_rec == k0 {
            total_bsgs_verified += 1;
        }

        // Run matched <-1>-rho across rho_targets_per_curve targets (starting with Q_0)
        let mut rho_fmul_sum = 0u64;
        let mut rho_ops30_sum = 0u64;
        let mut rho_wall_sum = 0u64;
        let mut rho_steps_sum = 0u64;
        let mut rho_ram_c = 0usize;
        for t in 0..rho_targets_per_curve {
            let (kt, qt) = if t == 0 {
                (k0, q0)
            } else {
                let k = rng_e2e_q.gen_range(5, n - 5);
                (k, curve.scalar_mul(k, g, &mut ctr))
            };
            let seed = rng_e2e_rho.next_u64();
            let rr = solve_pollard_rho_neg_w16(curve, g, qt, seed);
            total_rho_solves += 1;
            if rr.verified && rr.k_rec == kt {
                total_rho_verified += 1;
            }
            rho_fmul_sum += rr.fmul;
            rho_ops30_sum += rr.ops30;
            rho_wall_sum += rr.wall_ns;
            rho_steps_sum += rr.steps;
            rho_ram_c = rho_ram_c.max(rr.peak_bytes);
            max_rho_ram = max_rho_ram.max(rr.peak_bytes);
        }

        let mean_rho_fmul = rho_fmul_sum as f64 / rho_targets_per_curve as f64;
        let mean_rho_ops30 = rho_ops30_sum as f64 / rho_targets_per_curve as f64;
        let mean_rho_wall = rho_wall_sum as f64 / rho_targets_per_curve as f64;
        let mean_rho_steps = rho_steps_sum as f64 / rho_targets_per_curve as f64;

        e2e_ns.push(n as f64);
        rho_steps_vec.push(mean_rho_steps);
        scan_steps_vec.push(r_scan.steps as f64);
        bsgs_steps_vec.push(r_bsgs.steps as f64);
        rho_fmuls.push(mean_rho_fmul);
        rho_ops30s.push(mean_rho_ops30);
        rho_walls.push(mean_rho_wall);
        scan_fmuls.push(r_scan.fmul as f64);
        scan_ops30s.push(r_scan.ops30 as f64);
        scan_walls.push(r_scan.wall_ns as f64);
        bsgs_fmuls.push(r_bsgs.fmul as f64);
        bsgs_ops30s.push(r_bsgs.ops30 as f64);
        bsgs_walls.push(r_bsgs.wall_ns as f64);

        if inst.bits == e2e_max_bits {
            bits18_rho_fmul_sum += mean_rho_fmul;
            bits18_bsgs_fmul_sum += r_bsgs.fmul as f64;
            bits18_scan_fmul_sum += r_scan.fmul as f64;
            bits18_bsgs_ram_sum += r_bsgs.peak_bytes as f64;
            bits18_count += 1;
        }

        e2e_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"k0\":{},\"rho_neg_w16\":{{\"mean_steps\":{},\"mean_fmul\":{},\"mean_ops30\":{},\"mean_wall_ns\":{},\"peak_bytes\":{}}},\"eds_zero_scan\":{{\"steps\":{},\"fmul\":{},\"ops30\":{},\"wall_ns\":{},\"peak_bytes\":{},\"verified\":{}}},\"elliptic_net_2d_bsgs\":{{\"steps\":{},\"fmul\":{},\"ops30\":{},\"wall_ns\":{},\"peak_bytes\":{},\"verified\":{}}}}}",
            ci,
            inst.bits,
            curve.p,
            n,
            k0,
            fmt_f64(mean_rho_steps),
            fmt_f64(mean_rho_fmul),
            fmt_f64(mean_rho_ops30),
            fmt_f64(mean_rho_wall),
            rho_ram_c,
            r_scan.steps,
            r_scan.fmul,
            r_scan.ops30,
            r_scan.wall_ns,
            r_scan.peak_bytes,
            r_scan.verified,
            r_bsgs.steps,
            r_bsgs.fmul,
            r_bsgs.ops30,
            r_bsgs.wall_ns,
            r_bsgs.peak_bytes,
            r_bsgs.verified,
        ));
    }

    let ols_rho_steps = ols_log2(&e2e_ns, &rho_steps_vec);
    let ols_scan_steps = ols_log2(&e2e_ns, &scan_steps_vec);
    let ols_bsgs_steps = ols_log2(&e2e_ns, &bsgs_steps_vec);
    let ols_rho_fmul = ols_log2(&e2e_ns, &rho_fmuls);
    let ols_rho_ops30 = ols_log2(&e2e_ns, &rho_ops30s);
    let ols_rho_wall = ols_log2(&e2e_ns, &rho_walls);
    let ols_scan_fmul = ols_log2(&e2e_ns, &scan_fmuls);
    let ols_scan_ops30 = ols_log2(&e2e_ns, &scan_ops30s);
    let ols_scan_wall = ols_log2(&e2e_ns, &scan_walls);
    let ols_bsgs_fmul = ols_log2(&e2e_ns, &bsgs_fmuls);
    let ols_bsgs_ops30 = ols_log2(&e2e_ns, &bsgs_ops30s);
    let ols_bsgs_wall = ols_log2(&e2e_ns, &bsgs_walls);

    let wall_s = t_total.elapsed().as_secs_f64();

    // Format JSON output
    let char0_json: Vec<String> = char0_reports
        .iter()
        .map(|r| {
            format!(
                "{{\"label\":\"{}\",\"num_terms\":{},\"max_bit_len\":{},\"ward_checks\":{},\"ward_passed\":{},\"div_pairs\":{},\"div_passed\":{}}}",
                r.label, r.num_terms, r.max_bit_len, r.ward_checks, r.ward_passed, r.div_pairs, r.div_passed
            )
        })
        .collect();

    let bm_summary_json: Vec<String> = bm_lengths
        .iter()
        .map(|&len| {
            let vw = &bm_w_ratios[&len];
            let vr = &bm_r_ratios[&len];
            let vl = &bm_lfsr_vals[&len];
            let mw = vw.iter().sum::<f64>() / vw.len() as f64;
            let mr = vr.iter().sum::<f64>() / vr.len() as f64;
            let l_exact = vl.iter().filter(|&&x| x == lfsr_order).count();
            format!(
                "{{\"n\":{},\"eds_w_mean_ratio\":{},\"eds_ratio_mean_ratio\":{},\"lfsr_exact_count\":{},\"curves\":{}}}",
                len, fmt_f64(mw), fmt_f64(mr), l_exact, vw.len()
            )
        })
        .collect();

    let hankel_summary_json: Vec<String> = hankel_sizes
        .iter()
        .map(|&m| {
            let (wf, wt) = hankel_w_full[&m];
            let (rf, rt) = hankel_r_full[&m];
            let (lf, lt) = hankel_lfsr_exact[&m];
            format!(
                "{{\"m\":{},\"eds_w_full_rank\":{},\"eds_w_total\":{},\"eds_ratio_full_rank\":{},\"eds_ratio_total\":{},\"lfsr_rank_exact\":{},\"lfsr_total\":{}}}",
                m, wf, wt, rf, rt, lf, lt
            )
        })
        .collect();

    let leak_json: Vec<String> = leakage_metrics
        .iter()
        .map(|m| {
            format!(
                "{{\"feature\":\"{}\",\"target\":\"{}\",\"n\":{},\"corr\":{},\"auc\":{},\"z_auc\":{},\"mi_bc_bits\":{}}}",
                m.feature, m.target, m.n, fmt_f64(m.corr), fmt_f64(m.auc), fmt_f64(m.z_auc), fmt_f64(m.mi_bc_bits)
            )
        })
        .collect();

    let total_hankel_cold: usize = hankel_sizes
        .iter()
        .map(|m| hankel_w_full[m].1 + hankel_r_full[m].1)
        .sum();
    let total_hankel_full: usize = hankel_sizes
        .iter()
        .map(|m| hankel_w_full[m].0 + hankel_r_full[m].0)
        .sum();

    let char0_total_div_pairs: usize = char0_reports.iter().map(|r| r.div_pairs).sum();
    let char0_total_div_passed: usize = char0_reports.iter().map(|r| r.div_passed).sum();
    let char0_total_ward_checks: usize = char0_reports.iter().map(|r| r.ward_checks).sum();
    let char0_total_ward_passed: usize = char0_reports.iter().map(|r| r.ward_passed).sum();

    let bits18_bsgs_over_rho_fmul = bits18_bsgs_fmul_sum / bits18_rho_fmul_sum;
    let bits18_scan_over_rho_fmul = bits18_scan_fmul_sum / bits18_rho_fmul_sum;
    let bits18_mean_bsgs_ram = bits18_bsgs_ram_sum / bits18_count as f64;

    let full_json = format!(
        "{{\n\
  \"study_id\": \"PRIME-ELLIPTIC-NETS-EDS-SOMOS-RECURRENCE-20261225\",\n\
  \"wall_s\": {},\n\
  \"panel1_eds_controls\": {{\n\
    \"cold_curves\": {},\n\
    \"legendre_verified\": {},\n\
    \"legendre_total\": {},\n\
    \"index_checks\": {},\n\
    \"index_passed\": {},\n\
    \"ward_checks\": {},\n\
    \"ward_passed\": {},\n\
    \"full_rank_curves\": {},\n\
    \"full_rank_passed\": {},\n\
    \"boundary_rank_curves\": {},\n\
    \"boundary_rank_passed\": {},\n\
    \"quasi_checks\": {},\n\
    \"quasi_passed\": {},\n\
    \"u_sq_checks\": {},\n\
    \"u_sq_passed\": {},\n\
    \"char0_total_ward_checks\": {},\n\
    \"char0_total_ward_passed\": {},\n\
    \"char0_total_div_pairs\": {},\n\
    \"char0_total_div_passed\": {},\n\
    \"char0_curves\": [{}]\n\
  }},\n\
  \"panel2_k2_stange_mov\": {{\n\
    \"k2_curves\": {},\n\
    \"net2d_id_checks\": {},\n\
    \"net2d_id_passed\": {},\n\
    \"nondeg_checks\": {},\n\
    \"nondeg_passed\": {},\n\
    \"bilin_checks\": {},\n\
    \"bilin_passed\": {},\n\
    \"mov_solves\": {},\n\
    \"mov_verified\": {},\n\
    \"ols_pairing_fmul\": {},\n\
    \"ols_total_fmul\": {},\n\
    \"rows\": [{}]\n\
  }},\n\
  \"panel3_cold_bm_hankel_net2d\": {{\n\
    \"bm_summary\": [{}],\n\
    \"hankel_summary\": [{}],\n\
    \"hankel_cold_full_rank\": {},\n\
    \"hankel_cold_total\": {},\n\
    \"zeq_grid_total\": {},\n\
    \"zeq_grid_matched\": {},\n\
    \"zeq_grid_zeros_found\": {},\n\
    \"zeq_planted_total\": {},\n\
    \"zeq_planted_matched\": {},\n\
    \"leakage_targets_total\": {},\n\
    \"leakage_mean_auc\": {},\n\
    \"leakage_min_auc\": {},\n\
    \"leakage_max_auc\": {},\n\
    \"leakage_max_abs_z\": {},\n\
    \"leakage_max_abs_corr\": {},\n\
    \"leakage_mean_mi_bc_bits\": {},\n\
    \"leakage_max_mi_bc_bits\": {},\n\
    \"planted_control\": {{\"feature\":\"{}\",\"target\":\"{}\",\"n\":{},\"corr\":{},\"auc\":{},\"z_auc\":{},\"mi_bc_bits\":{}}},\n\
    \"leakage_cells\": [{}]\n\
  }},\n\
  \"panel4_e2e_ecdlp\": {{\n\
    \"e2e_curves\": {},\n\
    \"rho_solves\": {},\n\
    \"rho_verified\": {},\n\
    \"scan_solves\": {},\n\
    \"scan_verified\": {},\n\
    \"bsgs_solves\": {},\n\
    \"bsgs_verified\": {},\n\
    \"max_rho_peak_bytes\": {},\n\
    \"bits18_mean_bsgs_peak_bytes\": {},\n\
    \"bits18_bsgs_over_rho_fmul\": {},\n\
    \"bits18_scan_over_rho_fmul\": {},\n\
    \"ols_steps\": {{\n\
      \"pollard_rho_neg_w16\": {},\n\
      \"eds_zero_scan\": {},\n\
      \"elliptic_net_2d_bsgs\": {}\n\
    }},\n\
    \"ols_fmul\": {{\n\
      \"pollard_rho_neg_w16\": {},\n\
      \"eds_zero_scan\": {},\n\
      \"elliptic_net_2d_bsgs\": {}\n\
    }},\n\
    \"ols_ops30\": {{\n\
      \"pollard_rho_neg_w16\": {},\n\
      \"eds_zero_scan\": {},\n\
      \"elliptic_net_2d_bsgs\": {}\n\
    }},\n\
    \"ols_wall_ns\": {{\n\
      \"pollard_rho_neg_w16\": {},\n\
      \"eds_zero_scan\": {},\n\
      \"elliptic_net_2d_bsgs\": {}\n\
    }},\n\
    \"rows\": [{}]\n\
  }}\n\
}}\n",
        fmt_f64(wall_s),
        cold_curves.len(),
        p1_legendre_verified,
        p1_legendre_total,
        p1_index_checks,
        p1_index_passed,
        p1_ward_checks,
        p1_ward_passed,
        p1_full_rank_curves,
        p1_full_rank_passed,
        p1_boundary_rank_curves,
        p1_boundary_rank_passed,
        p1_quasi_checks,
        p1_quasi_passed,
        p1_u_sq_checks,
        p1_u_sq_passed,
        char0_total_ward_checks,
        char0_total_ward_passed,
        char0_total_div_pairs,
        char0_total_div_passed,
        char0_json.join(","),
        k2_curves.len(),
        p2_net2d_id_checks,
        p2_net2d_id_passed,
        p2_nondeg_checks,
        p2_nondeg_passed,
        p2_bilin_checks,
        p2_bilin_passed,
        p2_mov_solves,
        p2_mov_verified,
        json_ols(&p2_ols_pair_fmul),
        json_ols(&p2_ols_total_fmul),
        p2_rows_json.join(","),
        bm_summary_json.join(","),
        hankel_summary_json.join(","),
        total_hankel_full,
        total_hankel_cold,
        zeq_grid_total,
        zeq_grid_matched,
        zeq_grid_zeros_found,
        zeq_planted_total,
        zeq_planted_matched,
        y_lsb.len(),
        fmt_f64(mean_auc_leak),
        fmt_f64(min_auc_leak),
        fmt_f64(max_auc_leak),
        fmt_f64(max_abs_z_leak),
        fmt_f64(max_abs_corr_leak),
        fmt_f64(mean_mi_leak),
        fmt_f64(max_mi_leak),
        planted_ctrl.feature,
        planted_ctrl.target,
        planted_ctrl.n,
        fmt_f64(planted_ctrl.corr),
        fmt_f64(planted_ctrl.auc),
        fmt_f64(planted_ctrl.z_auc),
        fmt_f64(planted_ctrl.mi_bc_bits),
        leak_json.join(","),
        e2e_ns.len(),
        total_rho_solves,
        total_rho_verified,
        total_scan_solves,
        total_scan_verified,
        total_bsgs_solves,
        total_bsgs_verified,
        max_rho_ram,
        fmt_f64(bits18_mean_bsgs_ram),
        fmt_f64(bits18_bsgs_over_rho_fmul),
        fmt_f64(bits18_scan_over_rho_fmul),
        json_ols(&ols_rho_steps),
        json_ols(&ols_scan_steps),
        json_ols(&ols_bsgs_steps),
        json_ols(&ols_rho_fmul),
        json_ols(&ols_scan_fmul),
        json_ols(&ols_bsgs_fmul),
        json_ols(&ols_rho_ops30),
        json_ols(&ols_scan_ops30),
        json_ols(&ols_bsgs_ops30),
        json_ols(&ols_rho_wall),
        json_ols(&ols_scan_wall),
        json_ols(&ols_bsgs_wall),
        e2e_rows_json.join(","),
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed creating output dir");
    }
    fs::write(&out_path, full_json).expect("failed writing results.json");

    println!(
        "Wave 76D complete in {:.3}s | P1: idx {}/{}, ward {}/{}, quasi {}/{}, char0 div {}/{} | P2: bilin {}/{}, MOV {}/{} | P3: Hankel {}/{}, zeq {}/{}, planted {}/{}, leak AUC {:.4} max|Z| {:.2} MI {:.5} | P4: rho {}/{} (alpha {:.3}), bsgs {}/{} (alpha {:.3}, {:.2}x @18b), scan {}/{} (alpha {:.3}, {:.1}x @18b)",
        wall_s,
        p1_index_passed,
        p1_index_checks,
        p1_ward_passed,
        p1_ward_checks,
        p1_quasi_passed,
        p1_quasi_checks,
        char0_total_div_passed,
        char0_total_div_pairs,
        p2_bilin_passed,
        p2_bilin_checks,
        p2_mov_verified,
        p2_mov_solves,
        total_hankel_full,
        total_hankel_cold,
        zeq_grid_matched,
        zeq_grid_total,
        zeq_planted_matched,
        zeq_planted_total,
        mean_auc_leak,
        max_abs_z_leak,
        mean_mi_leak,
        total_rho_verified,
        total_rho_solves,
        ols_rho_fmul.slope,
        total_bsgs_verified,
        total_bsgs_solves,
        ols_bsgs_fmul.slope,
        bits18_bsgs_over_rho_fmul,
        total_scan_verified,
        total_scan_solves,
        ols_scan_fmul.slope,
        bits18_scan_over_rho_fmul,
    );
}
