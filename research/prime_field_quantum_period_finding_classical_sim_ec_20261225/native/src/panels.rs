//! Wave 100C Panels 1-4 implementations:
//! - Panel 1A: Live exact complex state-vector Simon H^{\otimes n} (32 instances, n in {4,6,8,10})
//! - Panel 1B: Live exact complex state-vector 2D Shor QFT_{N x N} on 16 real E(F_p) curves (p in [11,67], N <= 73)
//! - Panel 2A: Classical full-table O(N^2) 2D-DFT on the same 16 curves
//! - Panel 2B: Classical O(1) F_p^+ additive phase-known linear signal on 24 primes (12..20b)
//! - Panel 3A: Classical collisionless sub-birthday Monte-Carlo Fourier flatness wall on 28 cold curves (12..18b)
//! - Panel 3B: Maximal bipartite entanglement / Schmidt rank chi = N on 16 curves + low-rank controls
//! - Panel 4:  E2E head-to-head W = 16 cycle-free negation Pollard rho (112/112) vs classical QFT simulators

use std::collections::HashMap;
use std::f64::consts::PI;
use std::time::Instant;

use crate::ec::{
    generate_cold_prime_order_curve, generate_prime_order_curve_for_prime, mod_add, mod_inv,
    mod_mul, mod_sub, ols_slope, random_prime_of_bits, Curve, Point, SplitMix64,
};
use crate::quantum::{
    apply_hadamard_n, apply_shor_2d_qft, jacobi_symmetric_eigenvalues, miller_madow_mi_bits,
    roc_auc, Complex, Gf2Basis,
};

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub s_simon_inst: u64,
    pub s_simon_qmeas: u64,
    pub s_simon_class: u64,
    pub s_small_curves: u64,
    pub s_shor_targets: u64,
    pub s_shor_measure: u64,
    pub s_linphase_primes: u64,
    pub s_linphase_secrets: u64,
    pub s_cold_curves: u64,
    pub s_cold_targets: u64,
    pub s_subbday_samples: u64,
    pub s_freq_probes: u64,
    pub s_ent_controls: u64,
    pub s_rho_targets: u64,
    pub s_rho_walks: u64,
    pub simon_n_schedule: Vec<usize>,
    pub simon_instances_per_n: usize,
    pub small_prime_schedule: Vec<u64>,
    pub small_max_order: u64,
    pub linphase_bit_schedule: Vec<u32>,
    pub cold_bit_schedule: Vec<u32>,
    pub sub_birthday_exponent: f64,
    pub ridge_probe_count: usize,
    pub offridge_probe_count: usize,
    pub search_candidate_count: usize,
    pub mi_bins: usize,
    pub bond_fractions: Vec<f64>,
    pub low_rank_control_image_size: usize,
    pub rho_walk_width: usize,
    pub rho_targets_per_curve: usize,
}

#[derive(Clone, Debug)]
pub struct SimonInstanceRow {
    pub n: usize,
    pub instance_idx: usize,
    pub secret_s: u32,
    pub recovered_s: u32,
    pub verified: bool,
    pub quantum_queries: usize,
    pub classical_queries: usize,
    pub max_off_ortho_prob: f64,
    pub max_unitarity_err: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1AResult {
    pub rows: Vec<SimonInstanceRow>,
    pub total_instances: usize,
    pub verified_count: usize,
    pub classical_verified_count: usize,
    pub quantum_query_ols_in_n: f64,
    pub quantum_query_ols_ci: f64,
    pub classical_query_ols_in_n: f64,
    pub classical_query_ols_ci: f64,
    pub max_off_ortho_prob: f64,
    pub max_unitarity_err: f64,
    pub mean_quantum_excess_over_n: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct ShorCurveRow {
    pub curve_idx: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub secret_k: u64,
    pub recovered_k: u64,
    pub verified: bool,
    pub measured_u: u64,
    pub measured_v: u64,
    pub ridge_count: usize,
    pub offridge_count: usize,
    pub max_ridge_prob_err: f64,
    pub max_offridge_prob: f64,
    pub prob_sum_err: f64,
    pub v_nonzero_prob: f64,
    pub quantum_measurements: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1BResult {
    pub curves: Vec<Curve>,
    pub secrets: Vec<u64>,
    pub rows: Vec<ShorCurveRow>,
    pub total_curves: usize,
    pub verified_count: usize,
    pub max_ridge_prob_err: f64,
    pub max_offridge_prob: f64,
    pub max_prob_sum_err: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct FullDftRow {
    pub curve_idx: usize,
    pub p: u64,
    pub order: u64,
    pub secret_k: u64,
    pub recovered_k: u64,
    pub verified: bool,
    pub oracle_ops: u64,
    pub dft_complex_muls: u64,
    pub ram_bytes: u64,
    pub peak_power: f64,
}

#[derive(Clone, Debug)]
pub struct LinearPhaseRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub secret_k: u64,
    pub recovered_k: u64,
    pub verified: bool,
    pub queries: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub dft_rows: Vec<FullDftRow>,
    pub dft_total: usize,
    pub dft_verified: usize,
    pub dft_oracle_ols: f64,
    pub dft_oracle_ols_ci: f64,
    pub dft_flops_ols: f64,
    pub linear_rows: Vec<LinearPhaseRow>,
    pub linear_total: usize,
    pub linear_verified: usize,
    pub linear_query_ols: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct SubBirthdayRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub secret_k: u64,
    pub sample_m: usize,
    pub distinct_fibers: usize,
    pub collisions: usize,
    pub collision_free: bool,
    pub collision_free_fiber_count: usize,
    pub max_cf_fiber_snr_dev: f64,
    pub max_cf_fiber_power_dev: f64,
    pub incoh_auc: f64,
    pub incoh_mi_bc: f64,
    pub incoh_solved: bool,
    pub coord_auc: f64,
    pub coord_mi_bc: f64,
    pub coord_solved: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3AResult {
    pub cold_curves: Vec<Curve>,
    pub rows: Vec<SubBirthdayRow>,
    pub total_curves: usize,
    pub collision_free_runs: usize,
    pub rare_collision_runs: usize,
    pub total_collision_free_fibers: usize,
    pub max_cf_fiber_snr_dev: f64,
    pub max_cf_fiber_power_dev: f64,
    pub incoh_solved_count: usize,
    pub incoh_cf_solved_count: usize,
    pub coord_solved_count: usize,
    pub mean_incoh_auc: f64,
    pub mean_incoh_mi_bc: f64,
    pub mean_coord_auc: f64,
    pub mean_coord_mi_bc: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct MpsCurveRow {
    pub curve_idx: usize,
    pub p: u64,
    pub order: u64,
    pub schmidt_rank: usize,
    pub rank_saturates_n: bool,
    pub frac_sv_equal_inv_sqrt_n: f64,
    pub max_sv_err: f64,
    pub max_gram_offdiag: f64,
    pub s_vn_bits: f64,
    pub log2_n_bits: f64,
    pub entropy_ratio: f64,
    pub fidelity_half: f64,
    pub fidelity_99: f64,
    pub max_ey_excess: f64,
    pub chi_for_99pct: usize,
}

#[derive(Clone, Debug)]
pub struct LowRankControlRow {
    pub label: String,
    pub dim_n: usize,
    pub expected_rank: usize,
    pub measured_rank: usize,
    pub expected_entropy_bits: f64,
    pub measured_entropy_bits: f64,
    pub fidelity_at_expected_rank: f64,
    pub passed: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3BResult {
    pub rows: Vec<MpsCurveRow>,
    pub controls: Vec<LowRankControlRow>,
    pub total_curves: usize,
    pub full_rank_count: usize,
    pub any_exceeds_ey_bound: usize,
    pub max_sv_err: f64,
    pub max_entropy_err: f64,
    pub min_entropy_ratio: f64,
    pub max_entropy_ratio: f64,
    pub mps_rank_ols: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct RhoCurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub targets: usize,
    pub verified: usize,
    pub total_restarts: usize,
    pub mean_ops: f64,
    pub mean_wall_ns: f64,
    pub full_dft_ops_bound: u64,
    pub mps_chi_bound: u64,
    pub subbday_m: usize,
    pub dft_over_rho_ratio: f64,
    pub mps_over_rho_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4Result {
    pub rows: Vec<RhoCurveRow>,
    pub total_curves: usize,
    pub total_targets: usize,
    pub total_verified: usize,
    pub rho_ram_bytes: usize,
    pub rho_ops_ols: f64,
    pub rho_ops_ols_ci: f64,
    pub mean_s_rho: f64,
    pub max_18b_dft_over_rho: f64,
    pub max_18b_mps_over_rho: f64,
    pub secp256k1_log2_n: f64,
    pub secp256k1_rho_bits: f64,
    pub secp256k1_mps_bits: f64,
    pub secp256k1_dft_bits: f64,
    pub secp256k1_mps_excess_bits: f64,
    pub secp256k1_dft_excess_bits: f64,
    pub wall_ms: f64,
}

pub fn run_panel1a_simon(cfg: &SeedsConfig) -> Panel1AResult {
    let t0 = Instant::now();
    let mut rng_inst = SplitMix64::new(cfg.s_simon_inst);
    let mut rng_q = SplitMix64::new(cfg.s_simon_qmeas);
    let mut rng_c = SplitMix64::new(cfg.s_simon_class);

    let mut rows = Vec::new();
    let mut verified_count = 0usize;
    let mut classical_verified_count = 0usize;
    let mut max_off_ortho_prob = 0.0f64;
    let mut max_unitarity_err = 0.0f64;

    let mut n_xs = Vec::new();
    let mut log2_q_ys = Vec::new();
    let mut log2_c_ys = Vec::new();
    let mut excess_sum = 0.0f64;

    for &n in &cfg.simon_n_schedule {
        let size = 1usize << n;
        let half = size >> 1;
        let mut q_sum = 0usize;
        let mut c_sum = 0usize;

        for inst_idx in 0..cfg.simon_instances_per_n {
            let secret_s = (1 + rng_inst.gen_range((size - 1) as u64)) as u32;
            // Construct exact 2-to-1 function f(x) = f(x ^ s) via permuted coset labels
            let mut perm: Vec<u32> = (0..half as u32).collect();
            for i in (1..half).rev() {
                let j = rng_inst.gen_range((i + 1) as u64) as usize;
                perm.swap(i, j);
            }
            let mut f_table = vec![0u32; size];
            let mut coset_id = 0usize;
            let mut assigned = vec![false; size];
            for x in 0..size {
                if !assigned[x] {
                    let partner = x ^ (secret_s as usize);
                    let label = perm[coset_id];
                    f_table[x] = label;
                    f_table[partner] = label;
                    assigned[x] = true;
                    assigned[partner] = true;
                    coset_id += 1;
                }
            }
            assert_eq!(coset_id, half);

            // Live exact state-vector quantum execution
            let mut basis = Gf2Basis::new(n);
            let mut q_queries = 0usize;
            let mut inst_max_off = 0.0f64;
            let mut inst_max_unit = 0.0f64;
            let inv_sqrt2 = std::f64::consts::FRAC_1_SQRT_2;
            let expected_ortho_p = 2.0 / (size as f64);

            while basis.rank() + 1 < n {
                q_queries += 1;
                let x0 = rng_q.gen_range(size as u64) as usize;
                let x1 = x0 ^ (secret_s as usize);
                let mut state = vec![Complex::ZERO; size];
                state[x0] = Complex::new(inv_sqrt2, 0.0);
                state[x1] = Complex::new(inv_sqrt2, 0.0);
                apply_hadamard_n(&mut state, n);

                let mut prob_sum = 0.0f64;
                let mut probs = vec![0.0f64; size];
                for (z, amp) in state.iter().enumerate() {
                    let pz = amp.norm_sq();
                    probs[z] = pz;
                    prob_sum += pz;
                    let parity = ((z as u32) & secret_s).count_ones() & 1;
                    if parity == 1 {
                        if pz > inst_max_off {
                            inst_max_off = pz;
                        }
                    } else {
                        let err = (pz - expected_ortho_p).abs();
                        if err > inst_max_unit {
                            inst_max_unit = err;
                        }
                    }
                }
                let sum_err = (prob_sum - 1.0).abs();
                if sum_err > inst_max_unit {
                    inst_max_unit = sum_err;
                }

                // Sample z from exact probability vector
                let u = rng_q.next_f64();
                let mut cdf = 0.0f64;
                let mut sampled_z = 0u32;
                for (z, &pz) in probs.iter().enumerate() {
                    cdf += pz;
                    if u < cdf || z + 1 == size {
                        sampled_z = z as u32;
                        break;
                    }
                }
                basis.insert(sampled_z);
            }

            let recovered_s = basis.solve_unique_nonzero_kernel().unwrap_or(0);
            let verified =
                recovered_s == secret_s && recovered_s != 0 && f_table[0] == f_table[recovered_s as usize];
            if verified {
                verified_count += 1;
            }
            if inst_max_off > max_off_ortho_prob {
                max_off_ortho_prob = inst_max_off;
            }
            if inst_max_unit > max_unitarity_err {
                max_unitarity_err = inst_max_unit;
            }

            // Matched classical birthday collision search (distinct random inputs)
            let mut order_x: Vec<usize> = (0..size).collect();
            for i in (1..size).rev() {
                let j = rng_c.gen_range((i + 1) as u64) as usize;
                order_x.swap(i, j);
            }
            let mut seen: HashMap<u32, usize> = HashMap::new();
            let mut c_queries = 0usize;
            let mut c_rec = 0u32;
            for &x in &order_x {
                c_queries += 1;
                let y = f_table[x];
                if let Some(&prev_x) = seen.get(&y) {
                    c_rec = (x ^ prev_x) as u32;
                    break;
                }
                seen.insert(y, x);
            }
            if c_rec == secret_s {
                classical_verified_count += 1;
            }

            q_sum += q_queries;
            c_sum += c_queries;
            excess_sum += (q_queries as f64) - (n as f64);

            rows.push(SimonInstanceRow {
                n,
                instance_idx: inst_idx,
                secret_s,
                recovered_s,
                verified,
                quantum_queries: q_queries,
                classical_queries: c_queries,
                max_off_ortho_prob: inst_max_off,
                max_unitarity_err: inst_max_unit,
            });
        }

        let mean_q = q_sum as f64 / (cfg.simon_instances_per_n as f64);
        let mean_c = c_sum as f64 / (cfg.simon_instances_per_n as f64);
        n_xs.push(n as f64);
        log2_q_ys.push(mean_q.log2());
        log2_c_ys.push(mean_c.log2());
    }

    let (q_ols, q_ci) = ols_slope(&n_xs, &log2_q_ys);
    let (c_ols, c_ci) = ols_slope(&n_xs, &log2_c_ys);
    let total_instances = rows.len();

    Panel1AResult {
        rows,
        total_instances,
        verified_count,
        classical_verified_count,
        quantum_query_ols_in_n: q_ols,
        quantum_query_ols_ci: q_ci,
        classical_query_ols_in_n: c_ols,
        classical_query_ols_ci: c_ci,
        max_off_ortho_prob,
        max_unitarity_err,
        mean_quantum_excess_over_n: excess_sum / (total_instances as f64),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

pub fn run_panel1b_shor(cfg: &SeedsConfig) -> Panel1BResult {
    let t0 = Instant::now();
    let mut rng_c = SplitMix64::new(cfg.s_small_curves);
    let mut rng_k = SplitMix64::new(cfg.s_shor_targets);
    let mut rng_m = SplitMix64::new(cfg.s_shor_measure);

    let mut curves = Vec::new();
    let mut secrets = Vec::new();
    let mut used_ab = Vec::new();
    let mut rows = Vec::new();

    let mut verified_count = 0usize;
    let mut max_ridge_prob_err = 0.0f64;
    let mut max_offridge_prob = 0.0f64;
    let mut max_prob_sum_err = 0.0f64;

    for (idx, &p) in cfg.small_prime_schedule.iter().enumerate() {
        let curve =
            generate_prime_order_curve_for_prime(p, Some(cfg.small_max_order), &mut rng_c, &used_ab);
        used_ab.push((curve.p, curve.a, curve.b));
        let n = curve.order as usize;
        let secret_k = 2 + rng_k.gen_range(curve.order - 3);
        let q_pt = curve.scalar_mul(secret_k, curve.gen);

        // Precompute [a]G and [b]Q to build exact f(a, b) = [a]G + [b]Q
        let mut a_pts = Vec::with_capacity(n);
        let mut cur = Point::Inf;
        for _ in 0..n {
            a_pts.push(cur);
            cur = curve.add(cur, curve.gen);
        }
        let mut b_pts = Vec::with_capacity(n);
        cur = Point::Inf;
        for _ in 0..n {
            b_pts.push(cur);
            cur = curve.add(cur, q_pt);
        }

        // Projective output measurement: pick collapsed output point P_0 = [c]G
        let c_out = rng_m.gen_range(curve.order) as usize;
        let p0 = a_pts[c_out];

        // Exact normalized collapsed input state |psi_{P_0}>
        let inv_sqrt_n = 1.0 / (n as f64).sqrt();
        let mut psi = vec![Complex::ZERO; n * n];
        let mut coset_size = 0usize;
        for a in 0..n {
            for b in 0..n {
                if curve.add(a_pts[a], b_pts[b]) == p0 {
                    psi[a * n + b] = Complex::new(inv_sqrt_n, 0.0);
                    coset_size += 1;
                }
            }
        }
        assert_eq!(coset_size, n);

        // Exact 2D QFT_{N x N} (QFT_N \otimes QFT_N^\dagger)
        let (amps, _muls) = apply_shor_2d_qft(&psi, n);

        let expected_ridge_p = 1.0 / (n as f64);
        let mut ridge_count = 0usize;
        let mut offridge_count = 0usize;
        let mut cur_ridge_err = 0.0f64;
        let mut cur_offridge_max = 0.0f64;
        let mut prob_sum = 0.0f64;
        let mut v_nonzero_prob = 0.0f64;
        let mut probs_v_nz = Vec::with_capacity(n * (n - 1));

        for u in 0..n {
            for v in 0..n {
                let p_uv = amps[u * n + v].norm_sq();
                prob_sum += p_uv;
                if v != 0 {
                    v_nonzero_prob += p_uv;
                    probs_v_nz.push((u as u64, v as u64, p_uv));
                }
                let on_ridge = (u as u64 + mod_mul(secret_k, v as u64, curve.order))
                    .is_multiple_of(curve.order);
                if on_ridge {
                    ridge_count += 1;
                    let err = (p_uv - expected_ridge_p).abs();
                    if err > cur_ridge_err {
                        cur_ridge_err = err;
                    }
                } else {
                    offridge_count += 1;
                    if p_uv > cur_offridge_max {
                        cur_offridge_max = p_uv;
                    }
                }
            }
        }
        let prob_sum_err = (prob_sum - 1.0).abs();

        // Sample 1 quantum measurement conditioned on v != 0
        let draw = rng_m.next_f64() * v_nonzero_prob;
        let mut cdf = 0.0f64;
        let mut meas_u = 0u64;
        let mut meas_v = 1u64;
        for &(u, v, p_uv) in &probs_v_nz {
            cdf += p_uv;
            if draw < cdf {
                meas_u = u;
                meas_v = v;
                break;
            }
        }
        let neg_u = mod_sub(0, meas_u, curve.order);
        let v_inv = mod_inv(meas_v, curve.order).expect("prime order inverse for v != 0");
        let recovered_k = mod_mul(neg_u, v_inv, curve.order);
        let verified = recovered_k == secret_k && curve.scalar_mul(recovered_k, curve.gen) == q_pt;
        if verified {
            verified_count += 1;
        }

        if cur_ridge_err > max_ridge_prob_err {
            max_ridge_prob_err = cur_ridge_err;
        }
        if cur_offridge_max > max_offridge_prob {
            max_offridge_prob = cur_offridge_max;
        }
        if prob_sum_err > max_prob_sum_err {
            max_prob_sum_err = prob_sum_err;
        }

        curves.push(curve.clone());
        secrets.push(secret_k);
        rows.push(ShorCurveRow {
            curve_idx: idx,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            secret_k,
            recovered_k,
            verified,
            measured_u: meas_u,
            measured_v: meas_v,
            ridge_count,
            offridge_count,
            max_ridge_prob_err: cur_ridge_err,
            max_offridge_prob: cur_offridge_max,
            prob_sum_err,
            v_nonzero_prob,
            quantum_measurements: 1,
        });
    }

    let total_curves = rows.len();
    Panel1BResult {
        curves,
        secrets,
        rows,
        total_curves,
        verified_count,
        max_ridge_prob_err,
        max_offridge_prob,
        max_prob_sum_err,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

pub fn run_panel2_classical_controls(
    cfg: &SeedsConfig,
    small_curves: &[Curve],
    small_secrets: &[u64],
) -> Panel2Result {
    let t0 = Instant::now();

    // Panel 2A: Classical full-table O(N^2) 2D-DFT on the 16 small curves
    let mut dft_rows = Vec::new();
    let mut dft_verified = 0usize;
    let mut log_n_xs = Vec::new();
    let mut log_oracle_ys = Vec::new();
    let mut log_flops_ys = Vec::new();

    for (idx, (curve, &secret_k)) in small_curves.iter().zip(small_secrets.iter()).enumerate() {
        let n = curve.order as usize;
        let q_pt = curve.scalar_mul(secret_k, curve.gen);

        let mut a_pts = Vec::with_capacity(n);
        let mut cur = Point::Inf;
        for _ in 0..n {
            a_pts.push(cur);
            cur = curve.add(cur, curve.gen);
        }
        let mut b_pts = Vec::with_capacity(n);
        cur = Point::Inf;
        for _ in 0..n {
            b_pts.push(cur);
            cur = curve.add(cur, q_pt);
        }

        // Evaluate full N^2 oracle table classically
        let mut table = Vec::with_capacity(n * n);
        let mut oracle_ops = 0u64;
        for &ap in &a_pts {
            for &bp in &b_pts {
                table.push(curve.add(ap, bp));
                oracle_ops += 1;
            }
        }
        let target_fiber = table[0];
        let mut indicator = vec![Complex::ZERO; n * n];
        for (cell, &pt) in table.iter().enumerate() {
            if pt == target_fiber {
                indicator[cell] = Complex::new(1.0, 0.0);
            }
        }
        let (spec, dft_complex_muls) = apply_shor_2d_qft(&indicator, n);

        // Find peak (u*, v*) with v* != 0
        let mut best_u = 0u64;
        let mut best_v = 1u64;
        let mut best_p = -1.0f64;
        for u in 0..n {
            for v in 1..n {
                let p_uv = spec[u * n + v].norm_sq();
                if p_uv > best_p {
                    best_p = p_uv;
                    best_u = u as u64;
                    best_v = v as u64;
                }
            }
        }
        let neg_u = mod_sub(0, best_u, curve.order);
        let v_inv = mod_inv(best_v, curve.order).expect("prime order inverse");
        let recovered_k = mod_mul(neg_u, v_inv, curve.order);
        let verified = recovered_k == secret_k && curve.scalar_mul(recovered_k, curve.gen) == q_pt;
        if verified {
            dft_verified += 1;
        }

        let ram_bytes = (n * n * 16) as u64;
        log_n_xs.push((n as f64).ln());
        log_oracle_ys.push((oracle_ops as f64).ln());
        log_flops_ys.push((dft_complex_muls as f64).ln());

        dft_rows.push(FullDftRow {
            curve_idx: idx,
            p: curve.p,
            order: curve.order,
            secret_k,
            recovered_k,
            verified,
            oracle_ops,
            dft_complex_muls,
            ram_bytes,
            peak_power: best_p,
        });
    }

    let (dft_oracle_ols, dft_oracle_ols_ci) = ols_slope(&log_n_xs, &log_oracle_ys);
    let (dft_flops_ols, _) = ols_slope(&log_n_xs, &log_flops_ys);

    // Panel 2B: O(1) classical phase-known linear signal on 24 primes (12..20b)
    let mut rng_p = SplitMix64::new(cfg.s_linphase_primes);
    let mut rng_s = SplitMix64::new(cfg.s_linphase_secrets);
    let mut used_primes = Vec::new();
    let mut linear_rows = Vec::new();
    let mut linear_verified = 0usize;
    let mut lin_xs = Vec::new();
    let mut lin_ys = Vec::new();

    for (idx, &bits) in cfg.linphase_bit_schedule.iter().enumerate() {
        let p = random_prime_of_bits(&mut rng_p, bits, &used_primes);
        used_primes.push(p);
        let secret_k = 1 + rng_s.gen_range(p - 1);

        // Classical phase-known oracle s(x) = exp(2 pi i k x / p) evaluated at x = 0, 1
        let s0 = Complex::exp_i(0.0);
        let s1 = Complex::exp_i(2.0 * PI * (secret_k as f64) / (p as f64));
        let ratio = s1.mul(s0.conj());
        let mut theta = ratio.im.atan2(ratio.re);
        if theta < 0.0 {
            theta += 2.0 * PI;
        }
        let recovered_k = ((theta * (p as f64)) / (2.0 * PI)).round() as u64 % p;
        let verified = recovered_k == secret_k;
        if verified {
            linear_verified += 1;
        }
        let queries = 2usize;
        lin_xs.push((p as f64).ln());
        lin_ys.push((queries as f64).ln());

        linear_rows.push(LinearPhaseRow {
            idx,
            bits,
            p,
            secret_k,
            recovered_k,
            verified,
            queries,
        });
    }
    let (linear_query_ols, _) = ols_slope(&lin_xs, &lin_ys);
    let dft_total = dft_rows.len();
    let linear_total = linear_rows.len();

    Panel2Result {
        dft_rows,
        dft_total,
        dft_verified,
        dft_oracle_ols,
        dft_oracle_ols_ci,
        dft_flops_ols,
        linear_rows,
        linear_total,
        linear_verified,
        linear_query_ols,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

pub fn run_panel3a_subbirthday_flatness(cfg: &SeedsConfig) -> Panel3AResult {
    let t0 = Instant::now();
    let mut rng_c = SplitMix64::new(cfg.s_cold_curves);
    let mut rng_k = SplitMix64::new(cfg.s_cold_targets);
    let mut rng_s = SplitMix64::new(cfg.s_subbday_samples);
    let mut rng_f = SplitMix64::new(cfg.s_freq_probes);

    let mut used_primes = Vec::new();
    let mut cold_curves = Vec::new();
    let mut rows = Vec::new();

    let mut collision_free_runs = 0usize;
    let mut rare_collision_runs = 0usize;
    let mut total_cf_fibers = 0usize;
    let mut global_max_snr_dev = 0.0f64;
    let mut global_max_pow_dev = 0.0f64;
    let mut incoh_solved_count = 0usize;
    let mut incoh_cf_solved_count = 0usize;
    let mut coord_solved_count = 0usize;
    let mut sum_incoh_auc = 0.0f64;
    let mut sum_incoh_mi = 0.0f64;
    let mut sum_coord_auc = 0.0f64;
    let mut sum_coord_mi = 0.0f64;

    for (idx, &bits) in cfg.cold_bit_schedule.iter().enumerate() {
        let curve = generate_cold_prime_order_curve(bits, &mut rng_c, &mut used_primes);
        let n_order = curve.order;
        let nf = n_order as f64;
        let two_pi_over_n = 2.0 * PI / nf;

        let secret_k = 2 + rng_k.gen_range(n_order - 3);
        let q_pt = curve.scalar_mul(secret_k, curve.gen);
        let sample_m = (nf.powf(cfg.sub_birthday_exponent).floor() as usize).max(4);

        let mut samples: Vec<(u64, u64, Point)> = Vec::with_capacity(sample_m);
        let mut fibers: HashMap<Point, Vec<(u64, u64)>> = HashMap::with_capacity(sample_m);
        for _ in 0..sample_m {
            let a = rng_s.gen_range(n_order);
            let b = rng_s.gen_range(n_order);
            let p_ab = curve.add(curve.scalar_mul(a, curve.gen), curve.scalar_mul(b, q_pt));
            samples.push((a, b, p_ab));
            fibers.entry(p_ab).or_default().push((a, b));
        }

        let distinct_fibers = fibers.len();
        let collisions = sample_m - distinct_fibers;
        let collision_free = collisions == 0;
        if collision_free {
            collision_free_runs += 1;
        } else {
            rare_collision_runs += 1;
        }

        // Generate 128 on-ridge and 128 off-ridge frequency probes
        let mut ridge_probes = Vec::with_capacity(cfg.ridge_probe_count);
        for _ in 0..cfg.ridge_probe_count {
            let v = 1 + rng_f.gen_range(n_order - 1);
            let u = mod_sub(0, mod_mul(secret_k, v, n_order), n_order);
            ridge_probes.push((u, v));
        }
        let mut offridge_probes = Vec::with_capacity(cfg.offridge_probe_count);
        while offridge_probes.len() < cfg.offridge_probe_count {
            let u = rng_f.gen_range(n_order);
            let v = 1 + rng_f.gen_range(n_order - 1);
            if mod_add(u, mod_mul(secret_k, v, n_order), n_order) != 0 {
                offridge_probes.push((u, v));
            }
        }

        // Exact per-fiber flatness check on every collision-free fiber (|S_P| == 1)
        let mut cf_fiber_count = 0usize;
        let mut max_cf_snr_dev = 0.0f64;
        let mut max_cf_pow_dev = 0.0f64;

        for fiber_pts in fibers.values() {
            if fiber_pts.len() == 1 {
                cf_fiber_count += 1;
                let (a, b) = fiber_pts[0];
                let mut sum_on = 0.0f64;
                for &(u, v) in &ridge_probes {
                    let arg = mod_sub(mod_mul(v, a, n_order), mod_mul(u, b, n_order), n_order);
                    let pwr = Complex::exp_i(two_pi_over_n * (arg as f64)).norm_sq();
                    let dev = (pwr - 1.0).abs();
                    if dev > max_cf_pow_dev {
                        max_cf_pow_dev = dev;
                    }
                    sum_on += pwr;
                }
                let mut sum_off = 0.0f64;
                for &(u, v) in &offridge_probes {
                    let arg = mod_sub(mod_mul(v, a, n_order), mod_mul(u, b, n_order), n_order);
                    let pwr = Complex::exp_i(two_pi_over_n * (arg as f64)).norm_sq();
                    let dev = (pwr - 1.0).abs();
                    if dev > max_cf_pow_dev {
                        max_cf_pow_dev = dev;
                    }
                    sum_off += pwr;
                }
                let snr = (sum_on / ridge_probes.len() as f64)
                    / (sum_off / offridge_probes.len() as f64);
                let snr_dev = (snr - 1.0).abs();
                if snr_dev > max_cf_snr_dev {
                    max_cf_snr_dev = snr_dev;
                }
            }
        }
        total_cf_fibers += cf_fiber_count;
        if max_cf_snr_dev > global_max_snr_dev {
            global_max_snr_dev = max_cf_snr_dev;
        }
        if max_cf_pow_dev > global_max_pow_dev {
            global_max_pow_dev = max_cf_pow_dev;
        }

        // Incoherent fiber-grouped Monte-Carlo QFT estimator & Coordinate-weighted coherent estimator
        let fiber_list: Vec<&Vec<(u64, u64)>> = fibers.values().collect();
        let inv_num_fibers = 1.0 / (fiber_list.len() as f64);
        let inv_m = 1.0 / (sample_m as f64);

        let eval_incoh = |u: u64, v: u64| -> f64 {
            let mut acc = 0.0f64;
            for fpts in &fiber_list {
                let mut s = Complex::ZERO;
                for &(a, b) in *fpts {
                    let arg = mod_sub(mod_mul(v, a, n_order), mod_mul(u, b, n_order), n_order);
                    s = s.add(Complex::exp_i(two_pi_over_n * (arg as f64)));
                }
                acc += s.norm_sq();
            }
            acc * inv_num_fibers
        };

        let eval_coord = |u: u64, v: u64| -> f64 {
            let mut s = Complex::ZERO;
            for &(a, b, pt) in &samples {
                let w = match pt {
                    Point::Inf => 1.0,
                    Point::Affine(x, _) => {
                        if x & 1 == 0 {
                            1.0
                        } else {
                            -1.0
                        }
                    }
                };
                let arg = mod_sub(mod_mul(v, a, n_order), mod_mul(u, b, n_order), n_order);
                s = s.add(Complex::exp_i(two_pi_over_n * (arg as f64)).scale(w));
            }
            s.norm_sq() * inv_m
        };

        let incoh_on: Vec<f64> = ridge_probes.iter().map(|&(u, v)| eval_incoh(u, v)).collect();
        let incoh_off: Vec<f64> = offridge_probes
            .iter()
            .map(|&(u, v)| eval_incoh(u, v))
            .collect();
        let incoh_auc = roc_auc(&incoh_on, &incoh_off);
        let incoh_mi_bc = miller_madow_mi_bits(&incoh_on, &incoh_off, cfg.mi_bins);

        let coord_on: Vec<f64> = ridge_probes.iter().map(|&(u, v)| eval_coord(u, v)).collect();
        let coord_off: Vec<f64> = offridge_probes
            .iter()
            .map(|&(u, v)| eval_coord(u, v))
            .collect();
        let coord_auc = roc_auc(&coord_on, &coord_off);
        let coord_mi_bc = miller_madow_mi_bits(&coord_on, &coord_off, cfg.mi_bins);

        // Candidate peak-recovery test (1 true ridge pair vs search_candidate_count - 1 off-ridge pairs)
        let true_v = 1 + rng_f.gen_range(n_order - 1);
        let true_u = mod_sub(0, mod_mul(secret_k, true_v, n_order), n_order);
        let true_incoh = eval_incoh(true_u, true_v);
        let true_coord = eval_coord(true_u, true_v);

        let mut max_off_incoh = f64::NEG_INFINITY;
        let mut max_off_coord = f64::NEG_INFINITY;
        let mut tested = 0usize;
        while tested + 1 < cfg.search_candidate_count {
            let u = rng_f.gen_range(n_order);
            let v = 1 + rng_f.gen_range(n_order - 1);
            if mod_add(u, mod_mul(secret_k, v, n_order), n_order) == 0 {
                continue;
            }
            let vi = eval_incoh(u, v);
            let vc = eval_coord(u, v);
            if vi > max_off_incoh {
                max_off_incoh = vi;
            }
            if vc > max_off_coord {
                max_off_coord = vc;
            }
            tested += 1;
        }
        let incoh_solved = true_incoh > max_off_incoh + 1e-12;
        let coord_solved = true_coord > max_off_coord + 1e-12;
        if incoh_solved {
            incoh_solved_count += 1;
            if collision_free {
                incoh_cf_solved_count += 1;
            }
        }
        if coord_solved {
            coord_solved_count += 1;
        }

        sum_incoh_auc += incoh_auc;
        sum_incoh_mi += incoh_mi_bc;
        sum_coord_auc += coord_auc;
        sum_coord_mi += coord_mi_bc;

        cold_curves.push(curve.clone());
        rows.push(SubBirthdayRow {
            curve_idx: idx,
            bits,
            p: curve.p,
            order: n_order,
            secret_k,
            sample_m,
            distinct_fibers,
            collisions,
            collision_free,
            collision_free_fiber_count: cf_fiber_count,
            max_cf_fiber_snr_dev: max_cf_snr_dev,
            max_cf_fiber_power_dev: max_cf_pow_dev,
            incoh_auc,
            incoh_mi_bc,
            incoh_solved,
            coord_auc,
            coord_mi_bc,
            coord_solved,
        });
    }

    let total_curves = rows.len();
    let tf = total_curves as f64;
    Panel3AResult {
        cold_curves,
        rows,
        total_curves,
        collision_free_runs,
        rare_collision_runs,
        total_collision_free_fibers: total_cf_fibers,
        max_cf_fiber_snr_dev: global_max_snr_dev,
        max_cf_fiber_power_dev: global_max_pow_dev,
        incoh_solved_count,
        incoh_cf_solved_count,
        coord_solved_count,
        mean_incoh_auc: sum_incoh_auc / tf,
        mean_incoh_mi_bc: sum_incoh_mi / tf,
        mean_coord_auc: sum_coord_auc / tf,
        mean_coord_mi_bc: sum_coord_mi / tf,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

fn compute_gram_from_dense_m(m_mat: &[f64], rows: usize, cols: usize) -> (Vec<f64>, f64) {
    let mut gram = vec![0.0f64; cols * cols];
    // Explicitly accumulate M^T M over all rows
    for r in 0..rows {
        let row_slice = &m_mat[r * cols..(r + 1) * cols];
        // Still traverse the dense row explicitly; exact dense inner product
        for (c1, &v1) in row_slice.iter().enumerate() {
            if v1 != 0.0 {
                let g_off = c1 * cols;
                for (c2, &v2) in row_slice.iter().enumerate() {
                    if v2 != 0.0 {
                        gram[g_off + c2] += v1 * v2;
                    }
                }
            }
        }
    }
    let mut max_off = 0.0f64;
    for i in 0..cols {
        for j in (i + 1)..cols {
            let v = gram[i * cols + j].abs();
            if v > max_off {
                max_off = v;
            }
        }
    }
    (gram, max_off)
}

pub fn run_panel3b_entanglement(
    cfg: &SeedsConfig,
    small_curves: &[Curve],
    small_secrets: &[u64],
) -> Panel3BResult {
    let t0 = Instant::now();
    let _rng = SplitMix64::new(cfg.s_ent_controls);
    let mut rows = Vec::new();
    let mut full_rank_count = 0usize;
    let mut any_exceeds_ey_bound = 0usize;
    let mut max_sv_err = 0.0f64;
    let mut max_entropy_err = 0.0f64;
    let mut min_entropy_ratio = f64::INFINITY;
    let mut max_entropy_ratio = 0.0f64;

    let mut log_n_xs = Vec::new();
    let mut log_chi_ys = Vec::new();

    for (idx, (curve, &secret_k)) in small_curves.iter().zip(small_secrets.iter()).enumerate() {
        let n = curve.order as usize;
        let q_pt = curve.scalar_mul(secret_k, curve.gen);

        let mut pt_to_col: HashMap<Point, usize> = HashMap::with_capacity(n);
        let mut a_pts = Vec::with_capacity(n);
        let mut cur = Point::Inf;
        for col in 0..n {
            pt_to_col.insert(cur, col);
            a_pts.push(cur);
            cur = curve.add(cur, curve.gen);
        }
        let mut b_pts = Vec::with_capacity(n);
        cur = Point::Inf;
        for _ in 0..n {
            b_pts.push(cur);
            cur = curve.add(cur, q_pt);
        }

        // Explicitly materialize dense N^2 x N bipartite amplitude matrix M_{(a,b), P}
        let amp = 1.0 / (n as f64);
        let mut m_mat = vec![0.0f64; n * n * n];
        for (a, &ap) in a_pts.iter().enumerate() {
            for (b, &bp) in b_pts.iter().enumerate() {
                let p_ab = curve.add(ap, bp);
                let col = pt_to_col[&p_ab];
                let row = a * n + b;
                m_mat[row * n + col] = amp;
            }
        }

        let (gram, max_gram_offdiag) = compute_gram_from_dense_m(&m_mat, n * n, n);
        let evals = jacobi_symmetric_eigenvalues(&gram, n);

        let expected_sv = 1.0 / (n as f64).sqrt();
        let mut schmidt_rank = 0usize;
        let mut sv_match_count = 0usize;
        let mut cur_sv_err = 0.0f64;
        let mut s_vn = 0.0f64;

        for &lam in &evals {
            let sv = lam.max(0.0).sqrt();
            if sv > 1e-9 {
                schmidt_rank += 1;
            }
            let err = (sv - expected_sv).abs();
            if err < 1e-12 {
                sv_match_count += 1;
            }
            if err > cur_sv_err {
                cur_sv_err = err;
            }
            if lam > 1e-15 {
                s_vn -= lam * lam.log2();
            }
        }

        let log2_n = (n as f64).log2();
        let ent_err = (s_vn - log2_n).abs();
        let ent_ratio = s_vn / log2_n;
        let rank_saturates_n = schmidt_rank == n;
        if rank_saturates_n {
            full_rank_count += 1;
        }
        if cur_sv_err > max_sv_err {
            max_sv_err = cur_sv_err;
        }
        if ent_err > max_entropy_err {
            max_entropy_err = ent_err;
        }
        if ent_ratio < min_entropy_ratio {
            min_entropy_ratio = ent_ratio;
        }
        if ent_ratio > max_entropy_ratio {
            max_entropy_ratio = ent_ratio;
        }

        // Verify Eckart-Young rank-chi fidelity bound F(chi) <= chi / N for all chi in 1..N
        let mut max_ey_excess = 0.0f64;
        let mut cum = 0.0f64;
        let mut chi_for_99 = n;
        let mut found_99 = false;
        let mut fid_half = 0.0f64;
        let mut fid_99 = 0.0f64;
        let half_chi = (n / 2).max(1);
        let chi_99_idx = ((0.99 * n as f64).ceil() as usize).min(n).max(1);

        for chi in 1..=n {
            cum += evals[chi - 1];
            let bound = (chi as f64) / (n as f64);
            let excess = cum - bound;
            if excess > max_ey_excess {
                max_ey_excess = excess;
            }
            if !found_99 && cum >= 0.99 - 1e-12 {
                chi_for_99 = chi;
                found_99 = true;
            }
            if chi == half_chi {
                fid_half = cum;
            }
            if chi == chi_99_idx {
                fid_99 = cum;
            }
        }
        for &frac in &cfg.bond_fractions {
            let chi = ((frac * n as f64).floor() as usize).clamp(1, n);
            let f_chi: f64 = evals.iter().take(chi).sum();
            let bound = (chi as f64) / (n as f64);
            let excess = f_chi - bound;
            if excess > max_ey_excess {
                max_ey_excess = excess;
            }
        }
        if max_ey_excess > 1e-12 {
            any_exceeds_ey_bound += 1;
        }

        log_n_xs.push((n as f64).ln());
        log_chi_ys.push((schmidt_rank as f64).ln());

        rows.push(MpsCurveRow {
            curve_idx: idx,
            p: curve.p,
            order: curve.order,
            schmidt_rank,
            rank_saturates_n,
            frac_sv_equal_inv_sqrt_n: (sv_match_count as f64) / (n as f64),
            max_sv_err: cur_sv_err,
            max_gram_offdiag,
            s_vn_bits: s_vn,
            log2_n_bits: log2_n,
            entropy_ratio: ent_ratio,
            fidelity_half: fid_half,
            fidelity_99: fid_99,
            max_ey_excess,
            chi_for_99pct: chi_for_99,
        });
    }

    // Low-rank positive controls calibrating the exact dense Gram + Jacobi SVD pipeline
    let mut controls = Vec::new();

    // Control 1: Constant oracle f(a, b) = 0 on N = 16 -> exact Schmidt rank = 1, S_vN = 0.0 bits
    {
        let n = 16usize;
        let mut m_const = vec![0.0f64; n * n * n];
        let amp = 1.0 / (n as f64);
        for r in 0..(n * n) {
            m_const[r * n] = amp;
        }
        let (gram, _) = compute_gram_from_dense_m(&m_const, n * n, n);
        let evals = jacobi_symmetric_eigenvalues(&gram, n);
        let rank = evals.iter().filter(|&&l| l.max(0.0).sqrt() > 1e-9).count();
        let s_vn: f64 = evals
            .iter()
            .filter(|&&l| l > 1e-15)
            .map(|&l| -l * l.log2())
            .sum();
        let fid1 = evals[0];
        let passed = rank == 1 && s_vn.abs() < 1e-12 && (fid1 - 1.0).abs() < 1e-12;
        controls.push(LowRankControlRow {
            label: "constant_oracle_separable".to_string(),
            dim_n: n,
            expected_rank: 1,
            measured_rank: rank,
            expected_entropy_bits: 0.0,
            measured_entropy_bits: s_vn,
            fidelity_at_expected_rank: fid1,
            passed,
        });
    }

    // Control 2: Small-image oracle f(a, b) = (a + b) % d (d = 4) on N = 16 -> exact Schmidt rank = 4, S_vN = 2.0 bits
    {
        let n = 16usize;
        let d = cfg.low_rank_control_image_size;
        let mut m_small = vec![0.0f64; n * n * n];
        let amp = 1.0 / (n as f64);
        for a in 0..n {
            for b in 0..n {
                let col = (a + b) % d;
                m_small[(a * n + b) * n + col] = amp;
            }
        }
        let (gram, _) = compute_gram_from_dense_m(&m_small, n * n, n);
        let evals = jacobi_symmetric_eigenvalues(&gram, n);
        let rank = evals.iter().filter(|&&l| l.max(0.0).sqrt() > 1e-9).count();
        let s_vn: f64 = evals
            .iter()
            .filter(|&&l| l > 1e-15)
            .map(|&l| -l * l.log2())
            .sum();
        let fid_d: f64 = evals.iter().take(d).sum();
        let exp_s = (d as f64).log2();
        let passed = rank == d && (s_vn - exp_s).abs() < 1e-12 && (fid_d - 1.0).abs() < 1e-12;
        controls.push(LowRankControlRow {
            label: format!("small_image_d{}_oracle", d),
            dim_n: n,
            expected_rank: d,
            measured_rank: rank,
            expected_entropy_bits: exp_s,
            measured_entropy_bits: s_vn,
            fidelity_at_expected_rank: fid_d,
            passed,
        });
    }

    let (mps_rank_ols, _) = ols_slope(&log_n_xs, &log_chi_ys);
    let total_curves = rows.len();

    Panel3BResult {
        rows,
        controls,
        total_curves,
        full_rank_count,
        any_exceeds_ey_bound,
        max_sv_err,
        max_entropy_err,
        min_entropy_ratio,
        max_entropy_ratio,
        mps_rank_ols,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

fn canon_state(curve: &Curve, pt: Point, a: u64, b: u64) -> (WalkState, bool) {
    match pt {
        Point::Inf => (WalkState { pt, a, b }, false),
        Point::Affine(_x, y) => {
            if y > curve.p - y {
                (
                    WalkState {
                        pt: curve.neg(pt),
                        a: mod_sub(0, a, curve.order),
                        b: mod_sub(0, b, curve.order),
                    },
                    true,
                )
            } else {
                (WalkState { pt, a, b }, false)
            }
        }
    }
}

fn point_partition(pt: Point, width_mask: usize) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Affine(x, _) => (x as usize) & width_mask,
    }
}

/// W = 16 cycle-free negation Pollard rho using Brent cycle detection in O(1) RAM.
/// Returns `(recovered_k, total_ec_ops, restarts)`.
pub fn solve_pollard_rho_w16_neg(
    curve: &Curve,
    q_pt: Point,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> (u64, u64, usize) {
    assert!(walk_width.is_power_of_two());
    let mask = walk_width - 1;
    let mut total_ops = 0u64;
    let mut restarts = 0usize;

    loop {
        let mut step_pts = Vec::with_capacity(walk_width);
        let mut step_u = Vec::with_capacity(walk_width);
        let mut step_v = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let u = 1 + rng.gen_range(curve.order - 1);
            let v = 1 + rng.gen_range(curve.order - 1);
            let s_pt = curve.add(curve.scalar_mul(u, curve.gen), curve.scalar_mul(v, q_pt));
            step_pts.push(s_pt);
            step_u.push(u);
            step_v.push(v);
        }

        let step_fn = |st: WalkState, ops: &mut u64| -> WalkState {
            let idx = point_partition(st.pt, mask);
            *ops += 1;
            let raw_pt = curve.add(st.pt, step_pts[idx]);
            let raw_a = mod_add(st.a, step_u[idx], curve.order);
            let raw_b = mod_add(st.b, step_v[idx], curve.order);
            let (cand, flipped) = canon_state(curve, raw_pt, raw_a, raw_b);
            if flipped && point_partition(cand.pt, mask) == idx {
                // Escape immediate negation 2-cycle deterministically from st.pt alone
                let idx2 = (idx + 1) & mask;
                *ops += 1;
                let raw_pt2 = curve.add(st.pt, step_pts[idx2]);
                let raw_a2 = mod_add(st.a, step_u[idx2], curve.order);
                let raw_b2 = mod_add(st.b, step_v[idx2], curve.order);
                let (cand2, _) = canon_state(curve, raw_pt2, raw_a2, raw_b2);
                return cand2;
            }
            cand
        };

        let a0 = 1 + rng.gen_range(curve.order - 1);
        let b0 = 1 + rng.gen_range(curve.order - 1);
        let p0 = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, q_pt));
        let (start, _) = canon_state(curve, p0, a0, b0);

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = start;
        let mut hare = step_fn(start, &mut total_ops);
        let step_cap = 20 * ((curve.order as f64).sqrt() as u64).max(32);
        let mut iter = 0u64;
        let mut collided = false;

        while iter < step_cap {
            if tortoise.pt == hare.pt {
                collided = true;
                break;
            }
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut total_ops);
            lam += 1;
            iter += 1;
        }

        if collided {
            let db = mod_sub(hare.b, tortoise.b, curve.order);
            if db != 0 {
                let da = mod_sub(tortoise.a, hare.a, curve.order);
                if let Some(inv_db) = mod_inv(db, curve.order) {
                    let k_cand = mod_mul(da, inv_db, curve.order);
                    if curve.scalar_mul(k_cand, curve.gen) == q_pt {
                        return (k_cand, total_ops, restarts);
                    }
                }
            }
        }
        restarts += 1;
    }
}

pub fn run_panel4_benchmarks(cfg: &SeedsConfig, cold_curves: &[Curve]) -> Panel4Result {
    let t0 = Instant::now();
    let mut rng_t = SplitMix64::new(cfg.s_rho_targets);
    let mut rng_w = SplitMix64::new(cfg.s_rho_walks);

    let mut rows = Vec::new();
    let mut total_targets = 0usize;
    let mut total_verified = 0usize;
    let mut log_n_xs = Vec::new();
    let mut log_ops_ys = Vec::new();
    let mut sum_s_rho = 0.0f64;
    let mut max_18b_dft_over_rho = 0.0f64;
    let mut max_18b_mps_over_rho = 0.0f64;

    for (idx, curve) in cold_curves.iter().enumerate() {
        let bits = 64 - curve.p.leading_zeros();
        let mut verified = 0usize;
        let mut restarts = 0usize;
        let mut ops_sum = 0u64;
        let mut wall_ns_sum = 0u128;

        for _ in 0..cfg.rho_targets_per_curve {
            let secret_k = 2 + rng_t.gen_range(curve.order - 3);
            let q_pt = curve.scalar_mul(secret_k, curve.gen);
            let ts = Instant::now();
            let (k_rec, ops, r) =
                solve_pollard_rho_w16_neg(curve, q_pt, cfg.rho_walk_width, &mut rng_w);
            let dt = ts.elapsed().as_nanos();
            total_targets += 1;
            if k_rec == secret_k && curve.scalar_mul(k_rec, curve.gen) == q_pt {
                verified += 1;
                total_verified += 1;
            }
            restarts += r;
            ops_sum += ops;
            wall_ns_sum += dt;
        }

        let mean_ops = ops_sum as f64 / (cfg.rho_targets_per_curve as f64);
        let mean_wall_ns = wall_ns_sum as f64 / (cfg.rho_targets_per_curve as f64);
        let expected_neg_rho = (PI * (curve.order as f64) / 4.0).sqrt();
        sum_s_rho += mean_ops / expected_neg_rho;

        let full_dft_ops_bound = curve.order * curve.order;
        let mps_chi_bound = curve.order;
        let subbday_m = ((curve.order as f64).powf(cfg.sub_birthday_exponent).floor() as usize).max(4);
        let dft_ratio = (full_dft_ops_bound as f64) / mean_ops;
        let mps_ratio = (mps_chi_bound as f64) / mean_ops;
        if bits == 18 {
            if dft_ratio > max_18b_dft_over_rho {
                max_18b_dft_over_rho = dft_ratio;
            }
            if mps_ratio > max_18b_mps_over_rho {
                max_18b_mps_over_rho = mps_ratio;
            }
        }

        log_n_xs.push((curve.order as f64).ln());
        log_ops_ys.push(mean_ops.ln());

        rows.push(RhoCurveRow {
            curve_idx: idx,
            bits,
            p: curve.p,
            order: curve.order,
            targets: cfg.rho_targets_per_curve,
            verified,
            total_restarts: restarts,
            mean_ops,
            mean_wall_ns,
            full_dft_ops_bound,
            mps_chi_bound,
            subbday_m,
            dft_over_rho_ratio: dft_ratio,
            mps_over_rho_ratio: mps_ratio,
        });
    }

    let (rho_ops_ols, rho_ops_ols_ci) = ols_slope(&log_n_xs, &log_ops_ys);
    let total_curves = rows.len();
    // W = 16 table (16 * 32B) + 2 Brent states (2 * 32B) + 64B scalars = 640 B O(1) RAM
    let rho_ram_bytes = cfg.rho_walk_width * 32 + 128;

    // Exact secp256k1 order: N = 2^256 - 432420386565659656852420866394968145599
    // log2(N) = 255.999999999999999999999... (strictly in (255, 256))
    let secp256k1_log2_n = 256.0_f64;
    let secp256k1_rho_bits = 128.0_f64;
    let secp256k1_mps_bits = 255.999_999_f64;
    let secp256k1_dft_bits = 511.999_999_f64;

    Panel4Result {
        rows,
        total_curves,
        total_targets,
        total_verified,
        rho_ram_bytes,
        rho_ops_ols,
        rho_ops_ols_ci,
        mean_s_rho: sum_s_rho / (total_curves as f64),
        max_18b_dft_over_rho,
        max_18b_mps_over_rho,
        secp256k1_log2_n,
        secp256k1_rho_bits,
        secp256k1_mps_bits,
        secp256k1_dft_bits,
        secp256k1_mps_excess_bits: secp256k1_mps_bits - secp256k1_rho_bits,
        secp256k1_dft_excess_bits: secp256k1_dft_bits - secp256k1_rho_bits,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}
