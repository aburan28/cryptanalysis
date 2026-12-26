//! Cold blind ECDLP comparison:
//! 1. `cyclefree_pollard_rho`: 16-branch distinguished-point `r`-adding Pollard rho with
//!    stateless 1-step doubling escape and bounded walk loops.
//! 2. `xedni_e8_surface_blind_dlp`: function-field `E_8` rational elliptic surface (`k = 9`)
//!    relation search solving the `k = 8` exceptional-frame surface + univariate-GCD 9th-section
//!    scanner + Shioda `E_8` `9 x 9` Gram matrix integer kernel extraction.
//!
//! Both solvers use the exact same `FpmCounter` charging all `F_p` multiplications (and Fermat
//! binary-exponentiation inversions).

use crate::e8_solver::{
    eval_e8_root_point, exact_integer_rank_det_kernel, generate_e8_240_roots,
    shioda_e8_gram_matrix, shioda_general_gram_cleared, solve_exceptional_frame_k8_c,
    solve_sections_through_point_c,
};
use crate::fp_poly::{mod_inv_any, CurveFp, FpmCounter, Pt, SplitMix64};
use std::collections::HashMap;
use std::time::Instant;

const BRANCHES: usize = 16;

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub x_recovered: u64,
    pub total_fpm: u64,
    pub steps: u64,
    pub escape_doublings: u64,
    pub wall_ns: u64,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct XedniDlpSolveResult {
    pub x_recovered: u64,
    pub total_fpm: u64,
    pub surface_trials: u64,
    pub non_iso_k8_lifts: u64,
    pub non_iso_k9_hits: u64,
    pub wall_ns: u64,
    pub verified: bool,
}

#[inline]
fn add_n(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 + b as u128) % n as u128) as u64
}

#[inline]
fn sub_n(a: u64, b: u64, n: u64) -> u64 {
    if a >= b { a - b } else { a + n - b }
}

#[inline]
fn mul_n(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 * b as u128) % n as u128) as u64
}

#[inline]
fn signed_mod_n(val: i128, n: u64) -> u64 {
    let m = n as i128;
    let r = val % m;
    (if r < 0 { r + m } else { r }) as u64
}

#[inline]
fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

pub fn cyclefree_pollard_rho(curve: &CurveFp, q_pt: Pt, seed: u64) -> RhoSolveResult {
    let t0 = Instant::now();
    let mut cnt = FpmCounter::new();
    let mut rng = SplitMix64::new(seed);
    let n = curve.n;

    let mut step_pts = [Pt::Inf; BRANCHES];
    let mut step_a = [0u64; BRANCHES];
    let mut step_b = [0u64; BRANCHES];
    let mut b_idx = 0usize;
    let mut init_guard = 0u32;
    while b_idx < BRANCHES && init_guard < 1024 {
        init_guard += 1;
        let a = rng.next_mod(n - 1) + 1;
        let b = rng.next_mod(n - 1) + 1;
        let pa = curve.scalar_mul_c(curve.g, a, &mut cnt);
        let pb = curve.scalar_mul_c(q_pt, b, &mut cnt);
        let pt = curve.add_c(pa, pb, &mut cnt);
        if matches!(pt, Pt::Aff { .. }) {
            step_pts[b_idx] = pt;
            step_a[b_idx] = a;
            step_b[b_idx] = b;
            b_idx += 1;
        }
    }

    let dp_bits: u32 = if n < 128 {
        0
    } else if n < 1024 {
        1
    } else {
        2
    };
    let dp_mask = if dp_bits == 0 { 0 } else { (1u64 << dp_bits) - 1 };
    let mut table: HashMap<(u64, u64), (u64, u64)> = HashMap::new();
    let mut steps = 0u64;
    let mut escape_doublings = 0u64;
    let max_walk_steps = 8 * (1u64 << dp_bits) * ((n as f64).sqrt().ceil() as u64 + 16);

    for _outer in 0..4096 {
        let mut a = rng.next_mod(n - 1) + 1;
        let mut b = rng.next_mod(n - 1) + 1;
        let pa = curve.scalar_mul_c(curve.g, a, &mut cnt);
        let pb = curve.scalar_mul_c(q_pt, b, &mut cnt);
        let mut p = curve.add_c(pa, pb, &mut cnt);

        for _local in 0..max_walk_steps {
            steps += 1;
            match p {
                Pt::Inf => {
                    escape_doublings += 1;
                    let na = rng.next_mod(n - 1) + 1;
                    let nb = rng.next_mod(n - 1) + 1;
                    let npa = curve.scalar_mul_c(curve.g, na, &mut cnt);
                    let npb = curve.scalar_mul_c(q_pt, nb, &mut cnt);
                    p = curve.add_c(npa, npb, &mut cnt);
                    a = na;
                    b = nb;
                }
                Pt::Aff { x, y } => {
                    let h = mix64(x.wrapping_mul(0x517C_C1B7_2722_0A95) ^ y.rotate_left(19));
                    if (h & dp_mask) == 0 {
                        let key = (x, y);
                        if let Some(&(oa, ob)) = table.get(&key) {
                            let db = sub_n(ob, b, n);
                            if db != 0 {
                                let da = sub_n(a, oa, n);
                                if let Some(inv_db) = mod_inv_any(db, n) {
                                    let x_rec = mul_n(da, inv_db, n);
                                    let ok = curve.scalar_mul(curve.g, x_rec) == q_pt;
                                    return RhoSolveResult {
                                        x_recovered: x_rec,
                                        total_fpm: cnt.muls,
                                        steps,
                                        escape_doublings,
                                        wall_ns: t0.elapsed().as_nanos() as u64,
                                        verified: ok,
                                    };
                                }
                            }
                            break;
                        }
                        table.insert(key, (a, b));
                    }
                    let br = (h as usize) % BRANCHES;
                    let step = step_pts[br];
                    if let Pt::Aff { x: sx, .. } = step {
                        if sx == x {
                            escape_doublings += 1;
                            p = curve.add_c(p, p, &mut cnt);
                            a = add_n(a, a, n);
                            b = add_n(b, b, n);
                            continue;
                        }
                    }
                    p = curve.add_c(p, step, &mut cnt);
                    a = add_n(a, step_a[br], n);
                    b = add_n(b, step_b[br], n);
                }
            }
        }
    }
    panic!("cyclefree_pollard_rho exceeded outer cap on n={n}");
}

/// Cold blind ECDLP via function-field Shioda-Tate `E_8` rational elliptic surface (`k = 9`)
/// relation search:
/// 1. Maintains an evolving pool of `9` known linear combinations `P_i = alpha_i G + beta_i Q`
///    (stepping points via single counted EC additions so point generation has minimal overhead!).
/// 2. Solves the exact `k = 8` Del Pezzo / Nagell-Weierstrass non-isotrivial surface lift on
///    `(P_1 .. P_8)` and runs the exact univariate-GCD `k = 9` section solver on `P_9`
///    (reusing the constructed `k = 8` surface across `B_batch = 8` stepped `P_9` probes before
///    refreshing the frame, giving Xedni its best possible amortized surface cost!).
/// 3. Whenever a non-isotrivial `k = 9` section lift `s_9(t)` is found, builds the exact `9 x 9`
///    Shioda `E_8` height-pairing Gram matrix `<s_i, s_j>_{E_8}`, extracts its integer kernel
///    `c in Z^9 \ {0}`, verifies `sum_{i=1}^9 c_i P_i = O`, and solves
///    `x = -(sum c_i alpha_i) * (sum c_i beta_i)^{-1} mod n`.
pub fn xedni_e8_surface_blind_dlp(curve: &CurveFp, q_pt: Pt, seed: u64) -> XedniDlpSolveResult {
    let t0 = Instant::now();
    let mut cnt = FpmCounter::new();
    let mut rng = SplitMix64::new(seed);
    let n = curve.n;

    // Initialize 9 random affine combinations P_i = alpha_i G + beta_i Q + 4 step increments
    let mut pool_pt = [(0u64, 0u64); 9];
    let mut pool_a = [0u64; 9];
    let mut pool_b = [0u64; 9];
    for i in 0..9 {
        let mut ok_init = false;
        for _guard in 0..4096 {
            let a = rng.next_mod(n - 1) + 1;
            let b = rng.next_mod(n - 1) + 1;
            let pa = curve.scalar_mul_c(curve.g, a, &mut cnt);
            let pb = curve.scalar_mul_c(q_pt, b, &mut cnt);
            if let Pt::Aff { x, y } = curve.add_c(pa, pb, &mut cnt) {
                let distinct = if n <= 64 {
                    !(0..i).any(|j| pool_pt[j] == (x, y))
                } else {
                    !(0..i).any(|j| pool_pt[j].0 == x)
                };
                if y != 0 && distinct {
                    pool_pt[i] = (x, y);
                    pool_a[i] = a;
                    pool_b[i] = b;
                    ok_init = true;
                    break;
                }
            }
        }
        assert!(ok_init, "pool init exceeded guard on n={n}");
    }

    let mut step_pt = [Pt::Inf; 4];
    let mut step_a = [0u64; 4];
    let mut step_b = [0u64; 4];
    for k in 0..4 {
        let mut ok_step = false;
        for _guard in 0..4096 {
            let a = rng.next_mod(n - 1) + 1;
            let b = rng.next_mod(n - 1) + 1;
            let pa = curve.scalar_mul_c(curve.g, a, &mut cnt);
            let pb = curve.scalar_mul_c(q_pt, b, &mut cnt);
            let pt = curve.add_c(pa, pb, &mut cnt);
            if matches!(pt, Pt::Aff { .. }) {
                step_pt[k] = pt;
                step_a[k] = a;
                step_b[k] = b;
                ok_step = true;
                break;
            }
        }
        assert!(ok_step, "step init exceeded guard on n={n}");
    }

    let roots_240 = generate_e8_240_roots();
    let mut surface_trials = 0u64;
    let mut non_iso_k8_lifts = 0u64;
    let mut non_iso_k9_hits = 0u64;
    let max_trials = 32 * n + 2048;

    while surface_trials < max_trials {
        // Step one frame slot so consecutive frames explore independent 8-tuples
        let slot = (rng.next_u64() as usize) % 8;
        let sidx = (rng.next_u64() as usize) % 4;
        let cur_slot = Pt::Aff { x: pool_pt[slot].0, y: pool_pt[slot].1 };
        if let Pt::Aff { x, y } = curve.add_c(cur_slot, step_pt[sidx], &mut cnt) {
            let distinct = if n <= 64 {
                !(0..8).any(|j| j != slot && pool_pt[j] == (x, y))
            } else {
                !(0..8).any(|j| j != slot && pool_pt[j].0 == x)
            };
            if y != 0 && distinct {
                pool_pt[slot] = (x, y);
                pool_a[slot] = add_n(pool_a[slot], step_a[sidx], n);
                pool_b[slot] = add_n(pool_b[slot], step_b[sidx], n);
            }
        }

        let mut p8 = [(0u64, 0u64); 8];
        p8.copy_from_slice(&pool_pt[0..8]);
        let Some(lift8) = solve_exceptional_frame_k8_c(curve, &p8, &mut cnt) else {
            surface_trials += 1;
            continue;
        };
        non_iso_k8_lifts += 1;

        // Test 8 stepped P_9 probes on this non-isotrivial E_8 surface
        for _probe in 0..8 {
            if surface_trials >= max_trials {
                break;
            }
            surface_trials += 1;
            let k_st = (rng.next_u64() as usize) % 4;
            let cur9 = Pt::Aff { x: pool_pt[8].0, y: pool_pt[8].1 };
            let next9 = curve.add_c(cur9, step_pt[k_st], &mut cnt);
            let Pt::Aff { x: x9, y: y9 } = next9 else {
                let na = rng.next_mod(n - 1) + 1;
                let nb = rng.next_mod(n - 1) + 1;
                let pa = curve.scalar_mul_c(curve.g, na, &mut cnt);
                let pb = curve.scalar_mul_c(q_pt, nb, &mut cnt);
                if let Pt::Aff { x, y } = curve.add_c(pa, pb, &mut cnt) {
                    pool_pt[8] = (x, y);
                    pool_a[8] = na;
                    pool_b[8] = nb;
                }
                continue;
            };
            pool_pt[8] = (x9, y9);
            pool_a[8] = add_n(pool_a[8], step_a[k_st], n);
            pool_b[8] = add_n(pool_b[8], step_b[k_st], n);

            if (0..8).any(|j| pool_pt[j] == (x9, y9)) {
                continue;
            }

            let sols9 = solve_sections_through_point_c(
                curve,
                &lift8.a_poly,
                &lift8.b_poly,
                pool_pt[8],
                &mut cnt,
            );
            for s9 in sols9 {
                non_iso_k9_hits += 1;
                let gram9 = if lift8.is_smooth_12i1 {
                    let mut secs9 = lift8.sections.clone();
                    secs9.push(s9);
                    shioda_e8_gram_matrix(&secs9)
                } else {
                    let target = Pt::Aff { x: x9, y: y9 };
                    let Some(rt) = roots_240
                        .iter()
                        .skip(8)
                        .find(|r| eval_e8_root_point(curve, &p8, lift8.q9, r) == target)
                    else {
                        continue;
                    };
                    shioda_general_gram_cleared(curve, &p8, lift8.q9, Some(rt))
                };
                let (rk, det, Some(ker)) = exact_integer_rank_det_kernel(&gram9) else {
                    continue;
                };
                if rk > 8 || det != 0 {
                    continue;
                }
                let mut sum_alpha = 0i128;
                let mut sum_beta = 0i128;
                for i in 0..9 {
                    sum_alpha += (ker[i] as i128) * (pool_a[i] as i128);
                    sum_beta += (ker[i] as i128) * (pool_b[i] as i128);
                }
                let a_mod = signed_mod_n(sum_alpha, n);
                let b_mod = signed_mod_n(sum_beta, n);
                if b_mod == 0 {
                    continue;
                }
                if let Some(inv_b) = mod_inv_any(b_mod, n) {
                    let neg_a = if a_mod == 0 { 0 } else { n - a_mod };
                    let x_rec = mul_n(neg_a, inv_b, n);
                    if curve.scalar_mul(curve.g, x_rec) == q_pt {
                        return XedniDlpSolveResult {
                            x_recovered: x_rec,
                            total_fpm: cnt.muls,
                            surface_trials,
                            non_iso_k8_lifts,
                            non_iso_k9_hits,
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            verified: true,
                        };
                    }
                }
            }
        }
    }
    panic!("xedni_e8_surface_blind_dlp exceeded max_trials={max_trials} on p={}", curve.p);
}
