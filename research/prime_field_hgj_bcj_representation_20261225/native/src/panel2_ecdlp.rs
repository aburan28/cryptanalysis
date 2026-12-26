#![forbid(unsafe_code)]

use crate::ec::{
    generate_prime_order_curve, generate_smooth_cofactor_curve, inv_mod, legendre_symbol, mul_mod,
    sub_mod, Curve, Point,
};
use crate::prng::{splitmix64_hash, SplitMix64};
use crate::stats::{binomial_z_score, ols_log2, OlsFit};
use std::collections::HashMap;
use std::time::Instant;

pub const FILTER_NAMES: [&str; 4] = [
    "mod_M_x",
    "interval_x",
    "hash_prefix_x",
    "legendre_sign_bucket",
];
pub const FILTER_FACTORS: [u64; 5] = [4, 8, 16, 32, 64];

#[derive(Clone, Debug)]
pub struct SmoothControlRow {
    pub cofactor: u64,
    pub p: u64,
    pub order: u64,
    pub prime_subgroup_order: u64,
    pub hgj_trials: u64,
    pub hgj_hits: u64,
    pub hgj_survival: f64,
    pub bcj_trials: u64,
    pub bcj_hits: u64,
    pub bcj_survival: f64,
    pub mean_list_reduction_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct FilterRSummary {
    pub filter: String,
    pub r: u64,
    pub rep_family: String,
    pub trials: u64,
    pub hits: u64,
    pub survival: f64,
    pub expected: f64,
    pub r_times_survival: f64,
    pub z_score: f64,
    pub fixed_c0_trials: u64,
    pub fixed_c0_hits: u64,
    pub fixed_c0_survival: f64,
}

#[derive(Clone, Debug)]
pub struct FilterPooledSummary {
    pub filter: String,
    pub total_trials: u64,
    pub total_hits: u64,
    pub expected_hits: f64,
    pub pooled_z: f64,
    pub mean_r_times_survival: f64,
}

#[derive(Clone, Debug)]
pub struct CurveAuditRow {
    pub index: usize,
    pub bits: u32,
    pub family: String,
    pub p: u64,
    pub order: u64,
    pub total_trials: u64,
    pub total_hits: u64,
    pub expected_hits: f64,
    pub pooled_z: f64,
    pub mean_r_times_survival: f64,
}

#[derive(Clone, Debug)]
pub struct E2eBitRow {
    pub bits: u32,
    pub curves: usize,
    pub instances: usize,
    pub mean_log2_n: f64,
    pub mean_sqrt_n: f64,
    pub bsgs_verified: usize,
    pub bsgs_mean_ops: f64,
    pub bsgs_mean_mem: f64,
    pub bsgs_mean_us: f64,
    pub bsgs_s: f64,
    pub hgj_fixed_verified: usize,
    pub hgj_fixed_mean_ops: f64,
    pub hgj_fixed_mean_ideal_ops: f64,
    pub hgj_fixed_mean_pairs: f64,
    pub hgj_fixed_mean_mem: f64,
    pub hgj_fixed_mean_us: f64,
    pub hgj_fixed_s: f64,
    pub bcj_grow_r: u64,
    pub bcj_grow_verified: usize,
    pub bcj_grow_mean_ops: f64,
    pub bcj_grow_mean_ideal_ops: f64,
    pub bcj_grow_mean_pairs: f64,
    pub bcj_grow_mean_mem: f64,
    pub bcj_grow_mean_us: f64,
    pub bcj_grow_s: f64,
    pub rho_verified: usize,
    pub rho_mean_ops: f64,
    pub rho_mean_mem: f64,
    pub rho_mean_us: f64,
    pub rho_s: f64,
    pub rho_restarts: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub smooth_rows: Vec<SmoothControlRow>,
    pub smooth_total_trials: u64,
    pub smooth_total_hits: u64,
    pub smooth_min_survival: f64,
    pub filter_r_rows: Vec<FilterRSummary>,
    pub filter_pooled: Vec<FilterPooledSummary>,
    pub curve_audit_rows: Vec<CurveAuditRow>,
    pub max_abs_z_filter_pooled: f64,
    pub max_abs_z_curve_pooled: f64,
    pub max_abs_z_filter_r: f64,
    pub overall_mean_r_times_survival: f64,
    pub e2e_by_bit: Vec<E2eBitRow>,
    pub total_e2e_instances: usize,
    pub bsgs_total_verified: usize,
    pub hgj_fixed_total_verified: usize,
    pub bcj_grow_total_verified: usize,
    pub rho_total_verified: usize,
    pub bsgs_ols: OlsFit,
    pub hgj_fixed_ols: OlsFit,
    pub hgj_fixed_ideal_ols: OlsFit,
    pub bcj_grow_ols: OlsFit,
    pub bcj_grow_ideal_ols: OlsFit,
    pub rho_ols: OlsFit,
}

pub fn eval_filter(curve: &Curve, pt: Point, filter_idx: usize, r: u64) -> u64 {
    match pt {
        Point::Infinity => 0,
        Point::Affine(x, y) => match filter_idx {
            0 => x % r,                                                       // mod_M_x
            1 => ((u128::from(x) * u128::from(r)) / u128::from(curve.p)) as u64, // interval_x
            2 => splitmix64_hash(x) % r,                                      // hash_prefix_x
            3 => {
                // legendre_sign_bucket: 2 low bits from (chi2(x), y > p/2), remaining bits from x-bucket.
                let qr = if legendre_symbol(x, curve.p) == 1 { 1u64 } else { 0u64 };
                let ysign = if y > (curve.p - 1) / 2 { 1u64 } else { 0u64 };
                let high_buckets = r / 4;
                let xb = ((u128::from(x) * u128::from(high_buckets)) / u128::from(curve.p)) as u64;
                (xb * 4 + qr * 2 + ysign) % r
            }
            _ => unreachable!(),
        },
    }
}

/// Generate a balanced-weight integer `k` in `[1, max_k]` with exact Hamming weight `w` (even)
/// using bits `0..bit_width`, plus `count` distinct `{0, 1}` HGJ splits `k = k1 + k2` (each weight `w/2`)
/// and `count` distinct `{-1, 0, +1}` BCJ signed splits `k = k1 + k2` (with canceling `(+1, -1)` overlaps).
fn sample_hgj_bcj_splits(
    order: u64,
    bit_width: u32,
    rng: &mut SplitMix64,
) -> (u64, u64, u64) {
    // Pick a balanced binary weight w (even, at least 4) on `bit_width` bits (< order).
    let usable_bits = bit_width.saturating_sub(1).max(8) as usize;
    let half_w = (usable_bits / 4).max(2);
    let w = 2 * half_w;

    let mut positions: Vec<usize> = (0..usable_bits).collect();
    rng.shuffle(&mut positions);
    let ones = &positions[..w];
    let zeros = &positions[w..];

    let mut k = 0u64;
    for &pos in ones {
        k |= 1u64 << pos;
    }
    if k == 0 || k >= order {
        k = (k % (order - 1)) + 1;
    }

    // HGJ {0, 1} split: pick half_w of the `ones` bits for k1_hgj; complement is k - k1_hgj.
    let mut ones_shuf = ones.to_vec();
    rng.shuffle(&mut ones_shuf);
    let mut k1_hgj = 0u64;
    for &pos in ones_shuf.iter().take(half_w) {
        k1_hgj |= 1u64 << pos;
    }

    // BCJ {-1, 0, +1} split: start from an HGJ split, then add 2 canceling (+1, -1) / (-1, +1)
    // pairs on distinct zero positions of k (mod `order`).
    let mut k1_bcj = k1_hgj % order;
    if zeros.len() >= 2 {
        let mut z_shuf = zeros.to_vec();
        rng.shuffle(&mut z_shuf);
        let add_bit = (1u64 << z_shuf[0]) % order;
        let sub_bit = (1u64 << z_shuf[1]) % order;
        k1_bcj = (k1_bcj + add_bit) % order;
        k1_bcj = sub_mod(k1_bcj, sub_bit, order);
    }

    (k, k1_hgj % order, k1_bcj)
}

/// Run Positive Control 2: Smooth-Cofactor Homomorphic Projection `M | #E(F_p)`.
fn run_smooth_controls(
    seed_curves: u64,
    seed_targets: u64,
    n0_bits: u32,
    curves_per_cofactor: usize,
    targets_per_curve: usize,
    reps_per_target: usize,
) -> Vec<SmoothControlRow> {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut used_primes = Vec::new();
    let mut rows = Vec::new();

    for &cofactor in &[16u64, 32, 64, 128] {
        for _ in 0..curves_per_cofactor {
            let curve = generate_smooth_cofactor_curve(cofactor, n0_bits, &mut rng_c, &mut used_primes);
            let n0 = curve.prime_subgroup_order;
            let phi_gen = curve.mul(n0, curve.generator);

            // Build exact discrete-log lookup table for the cyclic quotient <phi_gen> of order M.
            let mut phi_dlog: HashMap<Point, u64> = HashMap::with_capacity(cofactor as usize * 2);
            let mut cur = Point::Infinity;
            for d in 0..cofactor {
                phi_dlog.insert(cur, d);
                cur = curve.add(cur, phi_gen);
            }
            assert_eq!(phi_dlog.len(), cofactor as usize);
            assert_eq!(cur, Point::Infinity);

            let phi = |pt: Point| -> u64 {
                let img = curve.mul(n0, pt);
                *phi_dlog.get(&img).expect("image must lie in <phi_gen>")
            };

            let mut hgj_trials = 0u64;
            let mut hgj_hits = 0u64;
            let mut bcj_trials = 0u64;
            let mut bcj_hits = 0u64;

            for _ in 0..targets_per_curve {
                for _ in 0..reps_per_target {
                    let (k, k1_hgj, k1_bcj) = sample_hgj_bcj_splits(curve.order, curve.bits, &mut rng_t);
                    let q_pt = curve.mul(k, curve.generator);
                    let phi_q = phi(q_pt);

                    // HGJ {0, 1} check
                    let p1 = curve.mul(k1_hgj, curve.generator);
                    let p2 = curve.sub(q_pt, p1);
                    let c1 = phi(p1);
                    let t1 = (phi_q + cofactor - c1) % cofactor;
                    hgj_trials += 1;
                    if phi(p2) == t1 {
                        hgj_hits += 1;
                    }

                    // BCJ {-1, 0, +1} check
                    let b1 = curve.mul(k1_bcj, curve.generator);
                    let b2 = curve.sub(q_pt, b1);
                    let cb = phi(b1);
                    let tb = (phi_q + cofactor - cb) % cofactor;
                    bcj_trials += 1;
                    if phi(b2) == tb {
                        bcj_hits += 1;
                    }
                }
            }

            // Measure exact M-fold filtered list reduction ratio across uniform pool of size 32 * M.
            let pool_size = (cofactor * 32) as usize;
            let mut counts = vec![0usize; cofactor as usize];
            let mut pt_cur = curve.generator;
            for _ in 0..pool_size {
                let bkt = phi(pt_cur) as usize;
                counts[bkt] += 1;
                pt_cur = curve.add(pt_cur, curve.generator);
            }
            let mean_bucket = counts.iter().sum::<usize>() as f64 / (cofactor as f64);
            let mean_list_reduction_ratio = (pool_size as f64) / mean_bucket;

            rows.push(SmoothControlRow {
                cofactor,
                p: curve.p,
                order: curve.order,
                prime_subgroup_order: n0,
                hgj_trials,
                hgj_hits,
                hgj_survival: (hgj_hits as f64) / (hgj_trials as f64),
                bcj_trials,
                bcj_hits,
                bcj_survival: (bcj_hits as f64) / (bcj_trials as f64),
                mean_list_reduction_ratio,
            });
        }
    }

    rows
}

/// Plain O(sqrt(N)) BSGS / MITM solver on prime-order E(F_p).
pub fn solve_bsgs_mitm(curve: &Curve, q_pt: Point) -> (bool, u64, u64, f64) {
    let t0 = Instant::now();
    let n = curve.order;
    let m = ((n as f64).sqrt().ceil() as u64).max(1);
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 8);
    let mut cur = Point::Infinity;
    let mut ops = 0u64;
    for j in 0..m {
        baby.insert(cur, j);
        cur = curve.add(cur, curve.generator);
        ops += 1;
    }
    let step = curve.neg(cur); // -[m]P
    let mut gamma = q_pt;
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let k_rec = (i * m + j) % n;
            let ok = curve.mul(k_rec, curve.generator) == q_pt;
            return (ok, ops, m, t0.elapsed().as_secs_f64() * 1e6);
        }
        gamma = curve.add(gamma, step);
        ops += 1;
    }
    (false, ops, m, t0.elapsed().as_secs_f64() * 1e6)
}

/// E2E Non-Homomorphic HGJ/BCJ filtered merge solver on prime-order E(F_p).
/// Builds two representation lists of size L = ceil(sqrt(R * N)) guaranteeing ~R exact
/// representations k = k1 + k2 (mod N) (unsigned additive for HGJ, signed symmetric for BCJ),
/// partitions them via non-homomorphic `mod_M_x` into R buckets, and probes filtered bucket pairs
/// (c, t) until [k_rec]P == Q is recovered and verified.
pub fn solve_nonhom_rep_ecdlp(
    curve: &Curve,
    q_pt: Point,
    r: u64,
    signed_bcj: bool,
    rng: &mut SplitMix64,
) -> (bool, u64, u64, u64, u64, f64) {
    let t0 = Instant::now();
    let n = curve.order;
    let l = (((r as f64) * (n as f64)).sqrt().ceil() as u64).max(2);
    let stride = n.div_ceil(l).max(1);

    // Build L1 and L2 partitioned into R buckets via non-homomorphic mod_M_x filter.
    let mut b1: Vec<Vec<(Point, u64)>> = vec![Vec::new(); r as usize];
    let mut b2: Vec<Vec<(Point, u64)>> = vec![Vec::new(); r as usize];
    let mut group_ops = 0u64;

    if !signed_bcj {
        // Unsigned {0, ..., L-1} for L1 (X = [k1]P) and {0, stride, ..., (L-1)*stride} for L2 (Y = [k2]P).
        // True HGJ filtering: filter L1 by f([k1]P) and L2 by f([k2]P) independently of Q,
        // then check Q - Y in L1!
        let mut p_cur = Point::Infinity;
        for a in 0..l {
            let bkt = eval_filter(curve, p_cur, 0, r) as usize;
            b1[bkt].push((p_cur, a % n));
            p_cur = curve.add(p_cur, curve.generator);
            group_ops += 1;
        }
        let step_pt = curve.mul(stride, curve.generator);
        let mut y_cur = Point::Infinity;
        for j in 0..l {
            let k2 = mul_mod(j, stride, n);
            let bkt = eval_filter(curve, y_cur, 0, r) as usize;
            b2[bkt].push((y_cur, k2));
            y_cur = curve.add(y_cur, step_pt);
            group_ops += 1;
        }
    } else {
        // Signed symmetric BCJ-style splits: k1 in [-L/2, L - L/2), k2 in [-L/2, L - L/2) * stride.
        // Filter L1 by f([k1]P) and L2 by f([k2]P) independently of Q!
        let half = l / 2;
        let start_k1 = (n - (half % n)) % n;
        let mut p_cur = curve.mul(start_k1, curve.generator);
        group_ops += 1;
        for idx in 0..l {
            let k1 = (start_k1 + idx) % n;
            let bkt = eval_filter(curve, p_cur, 0, r) as usize;
            b1[bkt].push((p_cur, k1));
            p_cur = curve.add(p_cur, curve.generator);
            group_ops += 1;
        }
        let start_k2 = (n - mul_mod(half, stride, n)) % n;
        let step_pt = curve.mul(stride, curve.generator);
        let mut y_cur = curve.mul(start_k2, curve.generator);
        group_ops += 1;
        for idx in 0..l {
            let k2 = (start_k2 + mul_mod(idx, stride, n)) % n;
            let bkt = eval_filter(curve, y_cur, 0, r) as usize;
            b2[bkt].push((y_cur, k2));
            y_cur = curve.add(y_cur, step_pt);
            group_ops += 1;
        }
    }

    // Build deterministic probe order over all R^2 bucket pairs (starting with the homomorphic
    // analog pairs c + t == f(Q) mod R, then remaining pairs in shuffled order).
    let fq = eval_filter(curve, q_pt, 0, r);
    let mut pairs: Vec<(usize, usize)> = Vec::with_capacity((r * r) as usize);
    for c in 0..r {
        let t = (fq + r - c) % r;
        pairs.push((c as usize, t as usize));
    }
    let mut rest: Vec<(usize, usize)> = Vec::with_capacity((r * (r - 1)) as usize);
    for c in 0..r {
        let t_hom = (fq + r - c) % r;
        for t in 0..r {
            if t != t_hom {
                rest.push((c as usize, t as usize));
            }
        }
    }
    rng.shuffle(&mut rest);
    pairs.extend(rest);

    let mut idealized_ops = 0u64;
    let mut pairs_tried = 0u64;
    let peak_mem = 2 * l;

    for (c, t) in pairs {
        pairs_tried += 1;
        let left = &b1[c];
        let right = &b2[t];
        let mut tbl: HashMap<Point, u64> = HashMap::with_capacity(left.len() * 2 + 4);
        for &(pt, k1) in left {
            tbl.insert(pt, k1);
            idealized_ops += 1;
        }
        for &(pt_y, k2) in right {
            idealized_ops += 1;
            let target_x = curve.sub(q_pt, pt_y);
            if let Some(&k1) = tbl.get(&target_x) {
                let k_rec = (k1 + k2) % n;
                if curve.mul(k_rec, curve.generator) == q_pt {
                    let total_ops = group_ops + idealized_ops;
                    return (
                        true,
                        total_ops,
                        idealized_ops,
                        pairs_tried,
                        peak_mem,
                        t0.elapsed().as_secs_f64() * 1e6,
                    );
                }
            }
        }
    }

    (
        false,
        group_ops + idealized_ops,
        idealized_ops,
        pairs_tried,
        peak_mem,
        t0.elapsed().as_secs_f64() * 1e6,
    )
}

/// Matched Teske W=16 cycle-free Pollard rho with Brent cycle detection and deterministic restarts.
pub fn solve_pollard_rho_w16(
    curve: &Curve,
    q_pt: Point,
    rng: &mut SplitMix64,
    max_restarts: u32,
) -> (bool, u64, u64, u64, f64) {
    let t0 = Instant::now();
    let n = curve.order;
    const W: usize = 16;
    let mut total_ops = 0u64;
    let max_steps_per_attempt = ((n as f64).sqrt() * 25.0).ceil() as u64 + 1024;

    for attempt in 0..max_restarts {
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let mut step_pt = [Point::Infinity; W];
        for i in 0..W {
            let ai = 1 + rng.gen_range(n - 1);
            let bi = 1 + rng.gen_range(n - 1);
            step_a[i] = ai;
            step_b[i] = bi;
            step_pt[i] = curve.add(curve.mul(ai, curve.generator), curve.mul(bi, q_pt));
        }

        let next_step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Infinity => 0,
                Point::Affine(x, _) => (splitmix64_hash(x) as usize) & (W - 1),
            };
            (
                curve.add(pt, step_pt[idx]),
                (a + step_a[idx]) % n,
                (b + step_b[idx]) % n,
            )
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul(a0, curve.generator), curve.mul(b0, q_pt));

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (p0, a0, b0);
        let mut hare = next_step(p0, a0, b0);
        total_ops += 1;

        let mut steps = 0u64;
        while tort.0 != hare.0 && steps < max_steps_per_attempt {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = next_step(hare.0, hare.1, hare.2);
            lam += 1;
            steps += 1;
            total_ops += 1;
        }

        if tort.0 == hare.0 {
            let db = sub_mod(tort.2, hare.2, n);
            let da = sub_mod(hare.1, tort.1, n);
            if db != 0 {
                if let Some(inv_db) = inv_mod(db, n) {
                    let k_rec = mul_mod(da, inv_db, n);
                    if curve.mul(k_rec, curve.generator) == q_pt {
                        return (
                            true,
                            total_ops,
                            (W + 4) as u64,
                            u64::from(attempt),
                            t0.elapsed().as_secs_f64() * 1e6,
                        );
                    }
                }
            }
        }
    }

    (
        false,
        total_ops,
        (W + 4) as u64,
        u64::from(max_restarts),
        t0.elapsed().as_secs_f64() * 1e6,
    )
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    seed_smooth_curves: u64,
    seed_smooth_targets: u64,
    seed_prime_curves: u64,
    seed_prime_targets: u64,
    seed_rep_audit: u64,
    seed_nonhom_solver: u64,
    seed_rho: u64,
) -> Panel2Report {
    // 1. Positive Control 2: Smooth-Cofactor Homomorphic Quotients
    let smooth_rows = run_smooth_controls(seed_smooth_curves, seed_smooth_targets, 14, 2, 4, 512);
    let smooth_total_trials: u64 = smooth_rows.iter().map(|r| r.hgj_trials + r.bcj_trials).sum();
    let smooth_total_hits: u64 = smooth_rows.iter().map(|r| r.hgj_hits + r.bcj_hits).sum();
    let smooth_min_survival = smooth_rows
        .iter()
        .map(|r| r.hgj_survival.min(r.bcj_survival))
        .fold(1.0_f64, f64::min);

    // 2. Generate 24 strictly prime-order curves (15 generic + 9 j=0 across 14..22b)
    let mut rng_pc = SplitMix64::new(seed_prime_curves);
    let mut used_primes = Vec::new();
    let mut curves = Vec::with_capacity(24);
    let generic_bits = [14u32, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 21, 22];
    let j0_bits = [14u32, 15, 16, 17, 18, 19, 20, 21, 22];
    for &b in &generic_bits {
        curves.push(generate_prime_order_curve(b, "generic", &mut rng_pc, &mut used_primes));
    }
    for &b in &j0_bits {
        curves.push(generate_prime_order_curve(b, "j0", &mut rng_pc, &mut used_primes));
    }
    curves.sort_by_key(|c| (c.bits, c.family.clone()));

    // 3. Representation-Cancellation Audit on all 24 prime-order curves
    // Accumulators: [rep_family 0=hgj, 1=bcj][filter 0..4][r_idx 0..5]
    let mut fr_trials = [[[0u64; 5]; 4]; 2];
    let mut fr_hits = [[[0u64; 5]; 4]; 2];
    let mut fr_c0_trials = [[[0u64; 5]; 4]; 2];
    let mut fr_c0_hits = [[[0u64; 5]; 4]; 2];

    let mut filter_total_trials = [0u64; 4];
    let mut filter_total_hits = [0u64; 4];
    let mut filter_exp_hits = [0.0_f64; 4];
    let mut filter_var_hits = [0.0_f64; 4];

    let mut curve_audit_rows = Vec::with_capacity(curves.len());
    let mut rng_audit = SplitMix64::new(seed_rep_audit);
    let reps_per_curve = 2048usize;

    for (cidx, curve) in curves.iter().enumerate() {
        let mut c_trials = 0u64;
        let mut c_hits = 0u64;
        let mut c_exp = 0.0_f64;
        let mut c_var = 0.0_f64;
        let mut c_r_surv_sum = 0.0_f64;
        let mut c_r_surv_cnt = 0usize;

        let mut local_hits = [[0u64; 5]; 4];
        let mut local_trials = [[0u64; 5]; 4];

        // Draw independent representations per R in {4, 8, 16, 32, 64} and per filter so that
        // pooled Binomial Z-scores across R and filters satisfy exact mathematical independence
        // (eliminating nested mod-64 -> mod-32 -> ... correlation!).
        for fidx in 0..4 {
            for (ridx, &r) in FILTER_FACTORS.iter().enumerate() {
                for _ in 0..reps_per_curve {
                    let (k, k1_hgj, k1_bcj) =
                        sample_hgj_bcj_splits(curve.order, curve.bits, &mut rng_audit);
                    let q_pt = curve.mul(k, curve.generator);
                    let p1_hgj = curve.mul(k1_hgj, curve.generator);
                    let p2_hgj = curve.sub(q_pt, p1_hgj);
                    let p1_bcj = curve.mul(k1_bcj, curve.generator);
                    let p2_bcj = curve.sub(q_pt, p1_bcj);
                    let fq = eval_filter(curve, q_pt, fidx, r);

                    for &(rf, p1, p2) in &[(0usize, p1_hgj, p2_hgj), (1usize, p1_bcj, p2_bcj)] {
                        let f1 = eval_filter(curve, p1, fidx, r);
                        let f2 = eval_filter(curve, p2, fidx, r);
                        let target = (fq + r - f1) % r;
                        let hit = u64::from(f2 == target);

                        fr_trials[rf][fidx][ridx] += 1;
                        fr_hits[rf][fidx][ridx] += hit;
                        if f1 == 0 {
                            fr_c0_trials[rf][fidx][ridx] += 1;
                            fr_c0_hits[rf][fidx][ridx] += hit;
                        }
                        local_trials[fidx][ridx] += 1;
                        local_hits[fidx][ridx] += hit;
                    }
                }
            }
        }

        for fidx in 0..4 {
            for (ridx, &r) in FILTER_FACTORS.iter().enumerate() {
                let n_tr = local_trials[fidx][ridx];
                let n_hi = local_hits[fidx][ridx];
                let p0 = 1.0 / (r as f64);
                let exp = (n_tr as f64) * p0;
                let var = exp * (1.0 - p0);

                c_trials += n_tr;
                c_hits += n_hi;
                c_exp += exp;
                c_var += var;
                c_r_surv_sum += (r as f64) * (n_hi as f64) / (n_tr as f64);
                c_r_surv_cnt += 1;

                filter_total_trials[fidx] += n_tr;
                filter_total_hits[fidx] += n_hi;
                filter_exp_hits[fidx] += exp;
                filter_var_hits[fidx] += var;
            }
        }

        let pooled_z = ((c_hits as f64) - c_exp) / c_var.sqrt();
        curve_audit_rows.push(CurveAuditRow {
            index: cidx,
            bits: curve.bits,
            family: curve.family.clone(),
            p: curve.p,
            order: curve.order,
            total_trials: c_trials,
            total_hits: c_hits,
            expected_hits: c_exp,
            pooled_z,
            mean_r_times_survival: c_r_surv_sum / (c_r_surv_cnt as f64),
        });
    }

    let rep_names = ["hgj_01", "bcj_signed"];
    let mut filter_r_rows = Vec::with_capacity(40);
    let mut max_abs_z_filter_r = 0.0_f64;
    let mut r_surv_all_sum = 0.0_f64;

    for (rf, &rep_name) in rep_names.iter().enumerate() {
        for (fidx, &fname) in FILTER_NAMES.iter().enumerate() {
            for (ridx, &r) in FILTER_FACTORS.iter().enumerate() {
                let tr = fr_trials[rf][fidx][ridx];
                let hi = fr_hits[rf][fidx][ridx];
                let p0 = 1.0 / (r as f64);
                let surv = (hi as f64) / (tr as f64);
                let r_surv = (r as f64) * surv;
                let z = binomial_z_score(hi, tr, p0);
                if z.abs() > max_abs_z_filter_r {
                    max_abs_z_filter_r = z.abs();
                }
                r_surv_all_sum += r_surv;
                let c0_tr = fr_c0_trials[rf][fidx][ridx];
                let c0_hi = fr_c0_hits[rf][fidx][ridx];
                filter_r_rows.push(FilterRSummary {
                    filter: fname.to_string(),
                    r,
                    rep_family: rep_name.to_string(),
                    trials: tr,
                    hits: hi,
                    survival: surv,
                    expected: p0,
                    r_times_survival: r_surv,
                    z_score: z,
                    fixed_c0_trials: c0_tr,
                    fixed_c0_hits: c0_hi,
                    fixed_c0_survival: if c0_tr > 0 {
                        (c0_hi as f64) / (c0_tr as f64)
                    } else {
                        0.0
                    },
                });
            }
        }
    }

    let mut filter_pooled = Vec::with_capacity(4);
    let mut max_abs_z_filter_pooled = 0.0_f64;
    for (fidx, &fname) in FILTER_NAMES.iter().enumerate() {
        let pz = ((filter_total_hits[fidx] as f64) - filter_exp_hits[fidx])
            / filter_var_hits[fidx].sqrt();
        if pz.abs() > max_abs_z_filter_pooled {
            max_abs_z_filter_pooled = pz.abs();
        }
        let mean_rs: f64 = filter_r_rows
            .iter()
            .filter(|row| row.filter == fname)
            .map(|row| row.r_times_survival)
            .sum::<f64>()
            / 10.0;
        filter_pooled.push(FilterPooledSummary {
            filter: fname.to_string(),
            total_trials: filter_total_trials[fidx],
            total_hits: filter_total_hits[fidx],
            expected_hits: filter_exp_hits[fidx],
            pooled_z: pz,
            mean_r_times_survival: mean_rs,
        });
    }
    let max_abs_z_curve_pooled = curve_audit_rows
        .iter()
        .map(|r| r.pooled_z.abs())
        .fold(0.0_f64, f64::max);
    let overall_mean_r_times_survival = r_surv_all_sum / (filter_r_rows.len() as f64);

    // 4. Matched E2E Prime-Order ECDLP Solves (24 curves x 4 targets = 96 instances)
    let mut rng_pt = SplitMix64::new(seed_prime_targets);
    let mut rng_nh = SplitMix64::new(seed_nonhom_solver);
    let mut rng_rho = SplitMix64::new(seed_rho);

    let mut e2e_by_bit = Vec::new();
    let mut xs = Vec::new();
    let mut ys_bsgs = Vec::new();
    let mut ys_hgj_fixed = Vec::new();
    let mut ys_hgj_ideal = Vec::new();
    let mut ys_bcj_grow = Vec::new();
    let mut ys_bcj_ideal = Vec::new();
    let mut ys_rho = Vec::new();

    let mut total_e2e_instances = 0usize;
    let mut bsgs_total_verified = 0usize;
    let mut hgj_fixed_total_verified = 0usize;
    let mut bcj_grow_total_verified = 0usize;
    let mut rho_total_verified = 0usize;

    for bits in 14u32..=22 {
        let group: Vec<&Curve> = curves.iter().filter(|c| c.bits == bits).collect();
        if group.is_empty() {
            continue;
        }
        let grow_r = 1u64 << (((bits - 14) / 4) + 2); // 4 (14..17b), 8 (18..21b), 16 (22b)
        let fixed_r = 8u64;
        let targets_per_curve = 4usize;
        let instances = group.len() * targets_per_curve;

        let mut log2_n_sum = 0.0;
        let mut sqrt_n_sum = 0.0;

        let mut bsgs_ver = 0usize;
        let mut bsgs_ops_sum = 0.0;
        let mut bsgs_mem_sum = 0.0;
        let mut bsgs_us_sum = 0.0;

        let mut hgj_ver = 0usize;
        let mut hgj_ops_sum = 0.0;
        let mut hgj_ideal_sum = 0.0;
        let mut hgj_pairs_sum = 0.0;
        let mut hgj_mem_sum = 0.0;
        let mut hgj_us_sum = 0.0;

        let mut bcj_ver = 0usize;
        let mut bcj_ops_sum = 0.0;
        let mut bcj_ideal_sum = 0.0;
        let mut bcj_pairs_sum = 0.0;
        let mut bcj_mem_sum = 0.0;
        let mut bcj_us_sum = 0.0;

        let mut rho_ver = 0usize;
        let mut rho_ops_sum = 0.0;
        let mut rho_mem_sum = 0.0;
        let mut rho_us_sum = 0.0;
        let mut rho_restarts = 0u64;

        for curve in &group {
            for _ in 0..targets_per_curve {
                let k = 1 + rng_pt.gen_range(curve.order - 1);
                let q_pt = curve.mul(k, curve.generator);
                log2_n_sum += (curve.order as f64).log2();
                sqrt_n_sum += (curve.order as f64).sqrt();

                let (ok_b, ops_b, mem_b, us_b) = solve_bsgs_mitm(curve, q_pt);
                if ok_b {
                    bsgs_ver += 1;
                }
                bsgs_ops_sum += ops_b as f64;
                bsgs_mem_sum += mem_b as f64;
                bsgs_us_sum += us_b;

                let (ok_h, ops_h, id_h, pr_h, mem_h, us_h) =
                    solve_nonhom_rep_ecdlp(curve, q_pt, fixed_r, false, &mut rng_nh);
                if ok_h {
                    hgj_ver += 1;
                }
                hgj_ops_sum += ops_h as f64;
                hgj_ideal_sum += id_h as f64;
                hgj_pairs_sum += pr_h as f64;
                hgj_mem_sum += mem_h as f64;
                hgj_us_sum += us_h;

                let (ok_c, ops_c, id_c, pr_c, mem_c, us_c) =
                    solve_nonhom_rep_ecdlp(curve, q_pt, grow_r, true, &mut rng_nh);
                if ok_c {
                    bcj_ver += 1;
                }
                bcj_ops_sum += ops_c as f64;
                bcj_ideal_sum += id_c as f64;
                bcj_pairs_sum += pr_c as f64;
                bcj_mem_sum += mem_c as f64;
                bcj_us_sum += us_c;

                let (ok_r, ops_r, mem_r, rest_r, us_r) =
                    solve_pollard_rho_w16(curve, q_pt, &mut rng_rho, 16);
                if ok_r {
                    rho_ver += 1;
                }
                rho_ops_sum += ops_r as f64;
                rho_mem_sum += mem_r as f64;
                rho_us_sum += us_r;
                rho_restarts += rest_r;
            }
        }

        let nf = instances as f64;
        let mean_log2_n = log2_n_sum / nf;
        let mean_sqrt_n = sqrt_n_sum / nf;
        let bsgs_mean_ops = bsgs_ops_sum / nf;
        let hgj_fixed_mean_ops = hgj_ops_sum / nf;
        let hgj_fixed_mean_ideal_ops = hgj_ideal_sum / nf;
        let bcj_grow_mean_ops = bcj_ops_sum / nf;
        let bcj_grow_mean_ideal_ops = bcj_ideal_sum / nf;
        let rho_mean_ops = rho_ops_sum / nf;

        xs.push(mean_log2_n);
        ys_bsgs.push(bsgs_mean_ops.log2());
        ys_hgj_fixed.push(hgj_fixed_mean_ops.log2());
        ys_hgj_ideal.push(hgj_fixed_mean_ideal_ops.log2());
        ys_bcj_grow.push(bcj_grow_mean_ops.log2());
        ys_bcj_ideal.push(bcj_grow_mean_ideal_ops.log2());
        ys_rho.push(rho_mean_ops.log2());

        total_e2e_instances += instances;
        bsgs_total_verified += bsgs_ver;
        hgj_fixed_total_verified += hgj_ver;
        bcj_grow_total_verified += bcj_ver;
        rho_total_verified += rho_ver;

        e2e_by_bit.push(E2eBitRow {
            bits,
            curves: group.len(),
            instances,
            mean_log2_n,
            mean_sqrt_n,
            bsgs_verified: bsgs_ver,
            bsgs_mean_ops,
            bsgs_mean_mem: bsgs_mem_sum / nf,
            bsgs_mean_us: bsgs_us_sum / nf,
            bsgs_s: bsgs_mean_ops / mean_sqrt_n,
            hgj_fixed_verified: hgj_ver,
            hgj_fixed_mean_ops,
            hgj_fixed_mean_ideal_ops,
            hgj_fixed_mean_pairs: hgj_pairs_sum / nf,
            hgj_fixed_mean_mem: hgj_mem_sum / nf,
            hgj_fixed_mean_us: hgj_us_sum / nf,
            hgj_fixed_s: hgj_fixed_mean_ops / mean_sqrt_n,
            bcj_grow_r: grow_r,
            bcj_grow_verified: bcj_ver,
            bcj_grow_mean_ops,
            bcj_grow_mean_ideal_ops,
            bcj_grow_mean_pairs: bcj_pairs_sum / nf,
            bcj_grow_mean_mem: bcj_mem_sum / nf,
            bcj_grow_mean_us: bcj_us_sum / nf,
            bcj_grow_s: bcj_grow_mean_ops / mean_sqrt_n,
            rho_verified: rho_ver,
            rho_mean_ops,
            rho_mean_mem: rho_mem_sum / nf,
            rho_mean_us: rho_us_sum / nf,
            rho_s: rho_mean_ops / mean_sqrt_n,
            rho_restarts,
        });
    }

    Panel2Report {
        smooth_rows,
        smooth_total_trials,
        smooth_total_hits,
        smooth_min_survival,
        filter_r_rows,
        filter_pooled,
        curve_audit_rows,
        max_abs_z_filter_pooled,
        max_abs_z_curve_pooled,
        max_abs_z_filter_r,
        overall_mean_r_times_survival,
        e2e_by_bit,
        total_e2e_instances,
        bsgs_total_verified,
        hgj_fixed_total_verified,
        bcj_grow_total_verified,
        rho_total_verified,
        bsgs_ols: ols_log2(&xs, &ys_bsgs),
        hgj_fixed_ols: ols_log2(&xs, &ys_hgj_fixed),
        hgj_fixed_ideal_ols: ols_log2(&xs, &ys_hgj_ideal),
        bcj_grow_ols: ols_log2(&xs, &ys_bcj_grow),
        bcj_grow_ideal_ols: ols_log2(&xs, &ys_bcj_ideal),
        rho_ols: ols_log2(&xs, &ys_rho),
    }
}
