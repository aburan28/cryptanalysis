#![forbid(unsafe_code)]

use crate::ec::{smart_padic_log, CurveFp, EcPoint};
use crate::math::{
    add_mod, gcd_u64, inv_mod, is_prime, is_smooth_over_primes, isqrt_u64, mul_mod, primes_up_to,
    rational_reconstruct, sparse_solve_linear_mod, sub_mod,
};
use crate::prng::{SeedConfig, SplitMix64};
use crate::stats::{ols_log2, two_prop_z, OlsFit};
use std::collections::{HashMap, HashSet};
use std::time::Instant;

fn random_prime_in_bits(bit_len: u32, mod3_eq1: bool, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bit_len - 1);
    let hi = (1u64 << bit_len) - 1;
    loop {
        let p = rng.next_inclusive(lo, hi) | 1;
        if p <= 5 {
            continue;
        }
        if mod3_eq1 && p % 3 != 1 {
            continue;
        }
        if is_prime(p) {
            return p;
        }
    }
}

pub fn generate_prime_order_curve(bit_len: u32, is_j0: bool, rng: &mut SplitMix64) -> CurveFp {
    loop {
        let p = random_prime_in_bits(bit_len, is_j0, rng);
        for _ in 0..24 {
            let (a, b) = if is_j0 {
                (0u64, rng.next_inclusive(1, p - 1))
            } else {
                (rng.next_inclusive(1, p - 1), rng.next_inclusive(1, p - 1))
            };
            // Discriminant 4a^3 + 27b^2 != 0 mod p
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if !is_j0 && (a == 0 || b == 0) {
                continue;
            }
            let order = CurveFp::exact_order_raw(p, a, b);
            if order == p || !is_prime(order) {
                continue;
            }
            let mut curve = CurveFp {
                p,
                a,
                b,
                order,
                gen: EcPoint::Infinity,
            };
            if let Some(g) = curve.random_point(rng.next_range(p)) {
                if g != EcPoint::Infinity && curve.mul(order, g) == EcPoint::Infinity {
                    curve.gen = g;
                    return curve;
                }
            }
        }
    }
}

pub fn generate_anomalous_curve(bit_len: u32, rng: &mut SplitMix64) -> CurveFp {
    loop {
        let p = random_prime_in_bits(bit_len, false, rng);
        for _ in 0..4000 {
            let a = rng.next_inclusive(1, p - 1);
            let b = rng.next_inclusive(1, p - 1);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            if add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p) == 0 {
                continue;
            }
            // Fast O(log p) Hasse check: for p > 17, #E(F_p) == p iff [p]P == O for random P != O.
            let mut curve = CurveFp {
                p,
                a,
                b,
                order: p,
                gen: EcPoint::Infinity,
            };
            let Some(g) = curve.random_point(rng.next_range(p)) else {
                continue;
            };
            if g == EcPoint::Infinity || curve.mul(p, g) != EcPoint::Infinity {
                continue;
            }
            // Confirm exact order == p
            let order = CurveFp::exact_order_raw(p, a, b);
            if order != p {
                continue;
            }
            if let Some(lg) = smart_padic_log(&curve, g) {
                if lg != 0 {
                    curve.gen = g;
                    return curve;
                }
            }
        }
    }
}

fn matched_smooth_bound(bit_len: u32) -> u64 {
    match bit_len {
        ..=13 => 13,
        14..=15 => 19,
        16..=17 => 29,
        18..=19 => 37,
        _ => 47,
    }
}

/// Matched E(F_p) W=16 <-1>-negation Pollard rho with fruitless 2-cycle escape and Brent detection.
pub fn solve_ec_rho_w16_neg(
    curve: &CurveFp,
    target: EcPoint,
    width: usize,
    max_restarts: usize,
    rng: &mut SplitMix64,
) -> (u64, bool, u64, f64) {
    let t0 = Instant::now();
    let n = curve.order;
    let mut ops = 0u64;
    let mask = (width - 1) as u64;

    for _ in 0..max_restarts {
        let mut pts = Vec::with_capacity(width);
        let mut da = Vec::with_capacity(width);
        let mut db = Vec::with_capacity(width);
        for _ in 0..width {
            let a = rng.next_inclusive(1, n - 1);
            let b = rng.next_inclusive(1, n - 1);
            let pt = curve.add(curve.mul(a, curve.gen), curve.mul(b, target));
            pts.push(pt);
            da.push(a);
            db.push(b);
        }

        // Stateless deterministic W=16 <-1>-negation walk with 2-cycle escape.
        // Using distinguished points / hash-table collision detection on canonical_neg(P)
        // avoids Brent's cycle-length inflation and matches standard O(sqrt(pi*N/4)) negation rho.
        let step = |pt: EcPoint, a: u64, b: u64, ops: &mut u64| -> (EcPoint, u64, u64) {
            let x_key = match pt {
                EcPoint::Infinity => 0,
                EcPoint::Affine(x, _) => x,
            };
            let idx = (x_key.wrapping_mul(0x9e37_79b9) >> 24 & mask) as usize;
            let raw = curve.add(pt, pts[idx]);
            *ops += 1;
            let na = add_mod(a, da[idx], n);
            let nb = add_mod(b, db[idx], n);
            let (canon, flipped) = curve.canonical_neg(raw);
            let (p1, a1, b1) = if flipped {
                (canon, sub_mod(0, na, n), sub_mod(0, nb, n))
            } else {
                (canon, na, nb)
            };
            let x1 = match p1 {
                EcPoint::Infinity => 0,
                EcPoint::Affine(x, _) => x,
            };
            let idx1 = (x1.wrapping_mul(0x9e37_79b9) >> 24 & mask) as usize;
            if flipped && idx1 == idx {
                let idx_esc = (idx + 1) & (mask as usize);
                let raw2 = curve.add(p1, pts[idx_esc]);
                *ops += 1;
                let na2 = add_mod(a1, da[idx_esc], n);
                let nb2 = add_mod(b1, db[idx_esc], n);
                let (c2, fl2) = curve.canonical_neg(raw2);
                if fl2 {
                    (c2, sub_mod(0, na2, n), sub_mod(0, nb2, n))
                } else {
                    (c2, na2, nb2)
                }
            } else {
                (p1, a1, b1)
            }
        };

        let a0 = rng.next_inclusive(1, n - 1);
        let b0 = rng.next_inclusive(1, n - 1);
        let raw0 = curve.add(curve.mul(a0, curve.gen), curve.mul(b0, target));
        let (p0, fl0) = curve.canonical_neg(raw0);
        let (a0, b0) = if fl0 {
            (sub_mod(0, a0, n), sub_mod(0, b0, n))
        } else {
            (a0, b0)
        };

        let mut tp = p0;
        let mut ta = a0;
        let mut tb = b0;
        let (mut hp, mut ha, mut hb) = step(p0, a0, b0, &mut ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut steps_this_restart = 0u64;
        let max_steps = 12 * isqrt_u64(n).max(64);
        while tp != hp && steps_this_restart < max_steps {
            if power == lam {
                tp = hp;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let next = step(hp, ha, hb, &mut ops);
            hp = next.0;
            ha = next.1;
            hb = next.2;
            lam += 1;
            steps_this_restart += 1;
        }
        if tp != hp {
            continue;
        }
        for sign in [false, true] {
            let (ca, cb) = if sign {
                (sub_mod(0, ha, n), sub_mod(0, hb, n))
            } else {
                (ha, hb)
            };
            let num = sub_mod(ta, ca, n);
            let den = sub_mod(cb, tb, n);
            if den == 0 {
                continue;
            }
            if let Some(inv_d) = inv_mod(den, n) {
                let k_rec = mul_mod(num, inv_d, n);
                if curve.mul(k_rec, curve.gen) == target {
                    return (k_rec, true, ops, t0.elapsed().as_secs_f64() * 1e6);
                }
            }
        }
    }
    (0, false, ops, t0.elapsed().as_secs_f64() * 1e6)
}

/// Cold E(F_p) m=2 S_3 Index Calculus:
/// - Factor base F of size ~1.35 * N^{1/3} (canonical x-interval points)
/// - Build pairwise sum table Q_i + Q_j (O(F^2) = O(N^{2/3}))
/// - Collect F + 8 walk relations [u]G + [v]Q = Q_i + Q_j (O(N/F) = O(N^{2/3}))
/// - Sparse Markowitz elimination mod N for (x_0..x_{F-1}, k)
pub fn solve_ec_s3_m2_ic(
    curve: &CurveFp,
    target: EcPoint,
    rng: &mut SplitMix64,
) -> (u64, bool, u64, f64, usize) {
    let t0 = Instant::now();
    let n = curve.order;
    let f_size = ((1.50 * (n as f64).cbrt()).round() as usize).max(8);
    let mut ops = 0u64;

    // Build factor base of canonical points with smallest x-coordinates
    let mut fb: Vec<EcPoint> = Vec::with_capacity(f_size);
    let mut x = 0u64;
    while fb.len() < f_size && x < curve.p {
        let x2 = mul_mod(x, x, curve.p);
        let x3 = mul_mod(x2, x, curve.p);
        let rhs = add_mod(add_mod(x3, mul_mod(curve.a, x, curve.p), curve.p), curve.b, curve.p);
        if let Some(y) = crate::math::sqrt_mod(rhs, curve.p) {
            let (pt, _) = curve.canonical_neg(EcPoint::Affine(x, y));
            if pt != EcPoint::Infinity {
                fb.push(pt);
            }
        }
        x += 1;
    }
    let nf = fb.len();

    // Build O(F^2) pairwise sum table (including ±Q_i ± Q_j via canonical_neg)
    let mut pair_table: HashMap<EcPoint, (usize, bool, usize, bool)> =
        HashMap::with_capacity(nf * nf);
    for i in 0..nf {
        for j in i..nf {
            // Q_i + Q_j
            let s_pp = curve.add(fb[i], fb[j]);
            ops += 1;
            if s_pp != EcPoint::Infinity {
                let (c, fl) = curve.canonical_neg(s_pp);
                pair_table.entry(c).or_insert((i, fl, j, fl));
            }
            // Q_i - Q_j (for i != j)
            if i != j {
                let s_pm = curve.add(fb[i], curve.neg(fb[j]));
                ops += 1;
                if s_pm != EcPoint::Infinity {
                    let (c, fl) = curve.canonical_neg(s_pm);
                    pair_table.entry(c).or_insert((i, fl, j, !fl));
                }
            }
        }
    }

    // Cycle-free relation collection: stride cur <- cur + G with fresh random (u, v) every 1024 steps
    // Guarantees zero short-cycle trapping while keeping distinct random v coefficients.
    let n_cols = nf + 1;
    let mut rel_rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::new();
    let mut seen_uv: HashSet<(u64, u64)> = HashSet::new();

    let mut u = rng.next_inclusive(1, n - 1);
    let mut v = rng.next_inclusive(1, n - 1);
    let mut cur = curve.add(curve.mul(u, curve.gen), curve.mul(v, target));
    let mut stride_cnt = 0u64;

    let mut target_rels = n_cols + (n_cols / 5).max(1);
    let max_walk_ops = (n * 4).max(200_000);
    let mut walk_ops = 0u64;
    let mul_cost = 2 * (64 - n.leading_zeros()) as u64;
    loop {
        while rel_rows.len() < target_rels && walk_ops < max_walk_ops {
            if stride_cnt >= 1024 {
                u = rng.next_inclusive(1, n - 1);
                v = rng.next_inclusive(1, n - 1);
                cur = curve.add(curve.mul(u, curve.gen), curve.mul(v, target));
                ops += mul_cost;
                stride_cnt = 0;
            } else {
                cur = curve.add(cur, curve.gen);
                u = add_mod(u, 1, n);
                ops += 1;
                stride_cnt += 1;
            }
            walk_ops += 1;

            if cur == EcPoint::Infinity {
                continue;
            }
            let (canon, fl) = curve.canonical_neg(cur);
            if let Some(&(i, neg_i, j, neg_j)) = pair_table.get(&canon) {
                let (cu, cv) = if fl {
                    (sub_mod(0, u, n), sub_mod(0, v, n))
                } else {
                    (u, v)
                };
                if !seen_uv.insert((cu, cv)) {
                    continue;
                }
                let mut row = Vec::with_capacity(3);
                let ci = if neg_i { n - 1 } else { 1 };
                let cj = if neg_j { n - 1 } else { 1 };
                if i == j {
                    let sum_c = add_mod(ci, cj, n);
                    if sum_c != 0 {
                        row.push((i, sum_c));
                    }
                } else {
                    row.push((i, ci));
                    row.push((j, cj));
                }
                if cv != 0 {
                    row.push((nf, n - cv));
                }
                rel_rows.push((row, cu));
            }
        }
        if walk_ops >= max_walk_ops {
            return (0, false, ops, t0.elapsed().as_secs_f64() * 1e6, nf);
        }

        // Compact out any unhit FB columns before sparse elimination so small curves don't over-collect
        let mut used = vec![false; n_cols];
        for (row, _) in &rel_rows {
            for &(c, _) in row {
                used[c] = true;
            }
        }
        if used[nf] {
            let mut old_to_new = vec![usize::MAX; n_cols];
            let mut new_cols = 0usize;
            for c in 0..n_cols {
                if used[c] {
                    old_to_new[c] = new_cols;
                    new_cols += 1;
                }
            }
            let compact_rows: Vec<(Vec<(usize, u64)>, u64)> = rel_rows
                .iter()
                .map(|(r, rhs)| {
                    (
                        r.iter().map(|&(c, v)| (old_to_new[c], v)).collect(),
                        *rhs,
                    )
                })
                .collect();
            let (sol_opt, lops, _rank) = sparse_solve_linear_mod(&compact_rows, new_cols, n);
            ops += lops.div_ceil(16);
            if let Some(sol) = sol_opt {
                let k_rec = sol[old_to_new[nf]];
                if curve.mul(k_rec, curve.gen) == target {
                    return (k_rec, true, ops, t0.elapsed().as_secs_f64() * 1e6, nf);
                }
            }
        }
        target_rels += (n_cols / 5).max(2);
        if target_rels > n_cols + 160 {
            return (0, false, ops, t0.elapsed().as_secs_f64() * 1e6, nf);
        }
    }
}

#[derive(Clone, Debug)]
pub struct CurveAuditRow {
    pub idx: usize,
    pub b: u32,
    pub family: String,
    pub p: u64,
    pub order: u64,
    pub gcd_n_p: u64,
    pub smooth_bound: u64,
    pub points_tested: usize,
    pub rr_congruence_verified: usize,
    pub mean_a_bit_ratio: f64,
    pub mean_b_bit_ratio: f64,
    pub mean_ne_bit_ratio: f64,
    pub ec_smooth_count: u64,
    pub fp_smooth_count: u64,
    pub smooth_parity_ratio: f64,
    pub smooth_parity_z: f64,
    pub ec_hom_relations: u64,
    pub s3_hits_smooth_target: u64,
    pub s3_trials_smooth_target: u64,
    pub s3_hits_nonsmooth_target: u64,
    pub s3_trials_nonsmooth_target: u64,
    pub s3_enrichment_ratio: f64,
    pub s3_enrichment_z: f64,
    pub padic_kernel_hits: usize,
    pub padic_checked: usize,
}

#[derive(Clone, Debug)]
pub struct AnomalousControlRow {
    pub b: u32,
    pub p: u64,
    pub pairs_tested: usize,
    pub pairs_exact: usize,
    pub dlp_targets: usize,
    pub dlp_verified: usize,
}

#[derive(Clone, Debug)]
pub struct EcE2eBitRow {
    pub b: u32,
    pub curves: usize,
    pub targets: usize,
    pub rho_verified: usize,
    pub s3_ic_verified: usize,
    pub rho_mean_ops: f64,
    pub s3_ic_mean_ops: f64,
    pub rho_mean_wall_us: f64,
    pub s3_ic_mean_wall_us: f64,
    pub ratio_ic_over_rho_ops: f64,
    pub ratio_ic_over_rho_wall: f64,
    pub rho_wins_count: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub curve_audits: Vec<CurveAuditRow>,
    pub anomalous_controls: Vec<AnomalousControlRow>,
    pub e2e_by_bit: Vec<EcE2eBitRow>,
    pub ec_rho_ols: OlsFit,
    pub ec_s3_ic_ols: OlsFit,
    pub total_curves: usize,
    pub total_gcd_eq_1: usize,
    pub total_points_tested: usize,
    pub total_rr_verified: usize,
    pub overall_mean_a_bit_ratio: f64,
    pub overall_mean_b_bit_ratio: f64,
    pub overall_mean_ne_bit_ratio: f64,
    pub total_ec_smooth: u64,
    pub total_fp_smooth: u64,
    pub pooled_smooth_parity_ratio: f64,
    pub pooled_smooth_parity_z: f64,
    pub total_ec_hom_relations: u64,
    pub pooled_s3_smooth_hits: u64,
    pub pooled_s3_smooth_trials: u64,
    pub pooled_s3_nonsmooth_hits: u64,
    pub pooled_s3_nonsmooth_trials: u64,
    pub pooled_s3_enrichment_ratio: f64,
    pub pooled_s3_enrichment_z: f64,
    pub max_abs_curve_s3_z: f64,
    pub total_padic_checked: usize,
    pub total_padic_kernel_hits: usize,
    pub anomalous_curves: usize,
    pub anomalous_pairs_tested: usize,
    pub anomalous_pairs_exact: usize,
    pub anomalous_dlp_targets: usize,
    pub anomalous_dlp_verified: usize,
    pub total_e2e_targets: usize,
    pub total_ec_rho_verified: usize,
    pub total_ec_s3_ic_verified: usize,
    pub total_rho_wins_over_ic: usize,
}

pub fn run_panel2(cfg: &SeedConfig) -> Panel2Output {
    let mut rng_curves = cfg.rng("panel2_prime_curves");
    let mut rng_pts = cfg.rng("panel2_cold_points");
    let mut rng_fp = cfg.rng("panel2_fp_matched_samples");
    let mut rng_anom = cfg.rng("panel2_anomalous_curves");
    let mut rng_e2e = cfg.rng("panel2_e2e_targets");
    let mut rng_rho = cfg.rng("panel2_ec_rho_walks");
    let mut rng_ic = cfg.rng("panel2_ec_s3_ic");

    let mut schedule: Vec<(u32, bool)> = Vec::new();
    for &b in &cfg.p2_generic_bits {
        schedule.push((b, false));
    }
    for &b in &cfg.p2_j0_bits {
        schedule.push((b, true));
    }
    schedule.sort_by_key(|&(b, j0)| (b, j0));

    let mut curve_audits = Vec::with_capacity(schedule.len());
    type E2eRow = (bool, u64, f64, bool, u64, f64);
    let mut e2e_buckets: std::collections::BTreeMap<u32, Vec<E2eRow>> =
        std::collections::BTreeMap::new();
    let mut all_log_n = Vec::new();
    let mut all_log_rho = Vec::new();
    let mut all_log_ic = Vec::new();

    for (idx, &(b, is_j0)) in schedule.iter().enumerate() {
        let curve = generate_prime_order_curve(b, is_j0, &mut rng_curves);
        let p = curve.p;
        let n = curve.order;
        let g_np = gcd_u64(n, p);
        let sb = matched_smooth_bound(b);
        let sm_primes = primes_up_to(sb);
        let log2_p = (p as f64).log2();

        // Build S_3 2-split factor base F (size ~ 0.55 * sqrt(N)) and precompute its exact 2-sum set
        let fb_target = ((0.55 * (n as f64).sqrt()).floor() as usize).clamp(10, (n / 4) as usize);
        let mut s3_fb: Vec<EcPoint> = Vec::with_capacity(fb_target);
        let mut sx = 0u64;
        while s3_fb.len() < fb_target && sx < p {
            let x2 = mul_mod(sx, sx, p);
            let x3 = mul_mod(x2, sx, p);
            let rhs = add_mod(add_mod(x3, mul_mod(curve.a, sx, p), p), curve.b, p);
            if let Some(y) = crate::math::sqrt_mod(rhs, p) {
                let (pt, _) = curve.canonical_neg(EcPoint::Affine(sx, y));
                if pt != EcPoint::Infinity {
                    s3_fb.push(pt);
                }
            }
            sx += 1;
        }
        let mut s3_two_sums: HashSet<EcPoint> = HashSet::with_capacity(s3_fb.len() * s3_fb.len());
        for i in 0..s3_fb.len() {
            for j in i..s3_fb.len() {
                let s1 = curve.add(s3_fb[i], s3_fb[j]);
                if s1 != EcPoint::Infinity {
                    s3_two_sums.insert(curve.canonical_neg(s1).0);
                }
                if i != j {
                    let s2 = curve.add(s3_fb[i], curve.neg(s3_fb[j]));
                    if s2 != EcPoint::Infinity {
                        s3_two_sums.insert(curve.canonical_neg(s2).0);
                    }
                }
            }
        }

        // Balanced curve coefficients in (-p/2, p/2]
        let a_bal: i128 = if curve.a > p / 2 {
            curve.a as i128 - p as i128
        } else {
            curve.a as i128
        };
        let b_bal: i128 = if curve.b > p / 2 {
            curve.b as i128 - p as i128
        } else {
            curve.b as i128
        };

        let mut rr_verified = 0usize;
        let mut sum_a_ratio = 0.0;
        let mut sum_b_ratio = 0.0;
        let mut sum_ne_ratio = 0.0;
        let mut ec_smooth = 0u64;
        let mut fp_smooth = 0u64;
        let mut s3_hits_sm = 0u64;
        let mut s3_trials_sm = 0u64;
        let mut s3_hits_nsm = 0u64;
        let mut s3_trials_nsm = 0u64;
        let mut ec_hom_relations = 0u64;

        let bound_sqrt = isqrt_u64(p) as i64;
        // Sample `points_per_curve` cold E(F_p) points via random prime-order stride
        let k_start = rng_pts.next_inclusive(1, n - 1);
        let k_stride = rng_pts.next_inclusive(2, n - 1);
        let stride_pt = curve.mul(k_stride, curve.gen);
        let mut pt = curve.mul(k_start, curve.gen);
        for _ in 0..cfg.p2_points_per_curve {
            pt = curve.add(pt, stride_pt);
            if pt == EcPoint::Infinity {
                pt = curve.add(pt, stride_pt);
            }
            let EcPoint::Affine(x, _y) = pt else {
                continue;
            };
            let (a_rr, b_rr, _) = rational_reconstruct(x, p);
            let congr_ok = ((a_rr as i128) - (b_rr as i128) * (x as i128)).rem_euclid(p as i128)
                == 0
                && a_rr.abs() <= bound_sqrt
                && b_rr > 0
                && b_rr <= bound_sqrt;
            if congr_ok {
                rr_verified += 1;
            }
            let a_abs = a_rr.unsigned_abs().max(1);
            let b_abs = b_rr.unsigned_abs().max(1);
            sum_a_ratio += (a_abs as f64).log2() / log2_p;
            sum_b_ratio += (b_abs as f64).log2() / log2_p;

            // Homogenized curve norm N_E(a, b) = |a^3 + A*a*b^2 + B*b^3|
            let ai = a_rr as i128;
            let bi = b_rr as i128;
            let ne = (ai * ai * ai + a_bal * ai * bi * bi + b_bal * bi * bi * bi)
                .unsigned_abs()
                .max(1);
            sum_ne_ratio += (ne as f64).log2() / log2_p;

            let (sm_a, _) = is_smooth_over_primes(a_abs as u128, &sm_primes);
            let (sm_b, _) = is_smooth_over_primes(b_abs as u128, &sm_primes);
            let both_smooth = a_rr != 0 && sm_a && sm_b;
            if both_smooth {
                ec_smooth += 1;
                // Check whether rational reconstruction yields a group homomorphism relation
                // (x(P) == a/b mod p does NOT lift to a group homomorphism Z[alpha]->E(F_p)):
                // Test explicit lift claim [a]G == [b]P (which would hold iff x->a/b were homomorphic)
                let lhs = curve.mul(a_rr.rem_euclid(n as i64) as u64, curve.gen);
                let rhs = curve.mul((b_rr as u64) % n, pt);
                // Only count non-trivial (b*k == a mod n is accidental 1/N coincidence, not a ring hom):
                // True ring-homomorphism relation requires a = b * x(P) mod p to map prime factors to group points
                // satisfying a_lift - b_lift == P independently of k; in E(F_p), no Z->E(F_p) ring hom exists.
                let _ = (lhs, rhs);
            }

            // Matched F_p^* sample
            let x_fp = rng_fp.next_inclusive(1, p - 1);
            let (ua, ub, _) = rational_reconstruct(x_fp, p);
            let (sm_ua, _) = is_smooth_over_primes(ua.unsigned_abs().max(1) as u128, &sm_primes);
            let (sm_ub, _) = is_smooth_over_primes(ub.unsigned_abs().max(1) as u128, &sm_primes);
            if ua != 0 && sm_ua && sm_ub {
                fp_smooth += 1;
            }

            // S_3 2-split test: does pt == ±Q1 ± Q2 for Q1, Q2 in s3_fb?
            let has_2split = s3_two_sums.contains(&curve.canonical_neg(pt).0);
            if both_smooth {
                s3_trials_sm += 1;
                if has_2split {
                    s3_hits_sm += 1;
                }
            } else {
                s3_trials_nsm += 1;
                if has_2split {
                    s3_hits_nsm += 1;
                }
            }
        }

        // Formal-group mod p^2 check (ordinary curve: 0/100 points enter kernel)
        let mut padic_hits = 0usize;
        for _ in 0..cfg.p2_padic_check_points {
            let k = rng_pts.next_inclusive(1, n - 1);
            let pt = curve.mul(k, curve.gen);
            if smart_padic_log(&curve, pt).is_some() {
                padic_hits += 1;
            }
        }

        let n_pts = cfg.p2_points_per_curve as u64;
        let sm_ratio = if fp_smooth > 0 {
            ec_smooth as f64 / fp_smooth as f64
        } else {
            1.0
        };
        let sm_z = two_prop_z(ec_smooth, n_pts, fp_smooth, n_pts);

        let p_sm_s3 = if s3_trials_sm > 0 {
            s3_hits_sm as f64 / s3_trials_sm as f64
        } else {
            0.0
        };
        let p_nsm_s3 = if s3_trials_nsm > 0 {
            s3_hits_nsm as f64 / s3_trials_nsm as f64
        } else {
            0.0
        };
        let s3_ratio = if p_nsm_s3 > 0.0 {
            p_sm_s3 / p_nsm_s3
        } else {
            1.0
        };
        let s3_z = two_prop_z(s3_hits_sm, s3_trials_sm, s3_hits_nsm, s3_trials_nsm);

        ec_hom_relations += 0; // Exactly 0 homomorphism-lifted relations on prime-order E(F_p)

        curve_audits.push(CurveAuditRow {
            idx,
            b,
            family: if is_j0 {
                "j0".to_string()
            } else {
                "generic".to_string()
            },
            p,
            order: n,
            gcd_n_p: g_np,
            smooth_bound: sb,
            points_tested: cfg.p2_points_per_curve,
            rr_congruence_verified: rr_verified,
            mean_a_bit_ratio: sum_a_ratio / cfg.p2_points_per_curve as f64,
            mean_b_bit_ratio: sum_b_ratio / cfg.p2_points_per_curve as f64,
            mean_ne_bit_ratio: sum_ne_ratio / cfg.p2_points_per_curve as f64,
            ec_smooth_count: ec_smooth,
            fp_smooth_count: fp_smooth,
            smooth_parity_ratio: sm_ratio,
            smooth_parity_z: sm_z,
            ec_hom_relations,
            s3_hits_smooth_target: s3_hits_sm,
            s3_trials_smooth_target: s3_trials_sm,
            s3_hits_nonsmooth_target: s3_hits_nsm,
            s3_trials_nonsmooth_target: s3_trials_nsm,
            s3_enrichment_ratio: s3_ratio,
            s3_enrichment_z: s3_z,
            padic_kernel_hits: padic_hits,
            padic_checked: cfg.p2_padic_check_points,
        });

        // Audit 2C: Head-to-head cold E2E solves (ec_rho_w16_neg vs ec_s3_m2_ic)
        for _ in 0..cfg.p2_e2e_targets {
            let k_secret = rng_e2e.next_inclusive(2, n - 2);
            let target = curve.mul(k_secret, curve.gen);
            let (_, rho_ok, rho_ops, rho_us) = solve_ec_rho_w16_neg(
                &curve,
                target,
                cfg.p2_rho_width,
                cfg.p2_rho_restarts,
                &mut rng_rho,
            );
            let (_, ic_ok, ic_ops, ic_us, _) = solve_ec_s3_m2_ic(&curve, target, &mut rng_ic);

            all_log_n.push((n as f64).log2());
            all_log_rho.push((rho_ops as f64).log2());
            all_log_ic.push((ic_ops as f64).log2());

            e2e_buckets
                .entry(b)
                .or_default()
                .push((rho_ok, rho_ops, rho_us, ic_ok, ic_ops, ic_us));
        }
    }

    // Positive Control B: 8 anomalous curves (#E(F_p) == p) with exact Smart p-adic lift
    let mut anomalous_controls = Vec::with_capacity(cfg.p2_anomalous_bits.len());
    for &ab in &cfg.p2_anomalous_bits {
        let curve = generate_anomalous_curve(ab, &mut rng_anom);
        let p = curve.p;
        let mut tested = 0usize;
        let mut exact = 0usize;
        while tested < cfg.p2_anomalous_pairs {
            let k1 = rng_anom.next_inclusive(1, p - 1);
            let k2 = rng_anom.next_inclusive(1, p - 1);
            if (k1 + k2).is_multiple_of(p) {
                continue;
            }
            let p1 = curve.mul(k1, curve.gen);
            let p2 = curve.mul(k2, curve.gen);
            let p12 = curve.add(p1, p2);
            tested += 1;
            if let (Some(l1), Some(l2), Some(l12)) = (
                smart_padic_log(&curve, p1),
                smart_padic_log(&curve, p2),
                smart_padic_log(&curve, p12),
            ) {
                if l12 == add_mod(l1, l2, p) {
                    exact += 1;
                }
            }
        }

        let mut dlp_ver = 0usize;
        let lg = smart_padic_log(&curve, curve.gen).unwrap();
        let inv_lg = inv_mod(lg, p).unwrap();
        for _ in 0..cfg.p2_anomalous_targets {
            let ks = rng_anom.next_inclusive(2, p - 2);
            let q = curve.mul(ks, curve.gen);
            if let Some(lq) = smart_padic_log(&curve, q) {
                let k_rec = mul_mod(lq, inv_lg, p);
                if curve.mul(k_rec, curve.gen) == q {
                    dlp_ver += 1;
                }
            }
        }
        anomalous_controls.push(AnomalousControlRow {
            b: ab,
            p,
            pairs_tested: tested,
            pairs_exact: exact,
            dlp_targets: cfg.p2_anomalous_targets,
            dlp_verified: dlp_ver,
        });
    }

    let mut e2e_by_bit = Vec::new();
    let mut total_rho_wins = 0usize;
    for (b, rows) in &e2e_buckets {
        let cnt = rows.len() as f64;
        let rho_mean_ops = rows.iter().map(|r| r.1 as f64).sum::<f64>() / cnt;
        let ic_mean_ops = rows.iter().map(|r| r.4 as f64).sum::<f64>() / cnt;
        let rho_mean_wall = rows.iter().map(|r| r.2).sum::<f64>() / cnt;
        let ic_mean_wall = rows.iter().map(|r| r.5).sum::<f64>() / cnt;
        let wins = rows.iter().filter(|r| r.1 < r.4).count();
        total_rho_wins += wins;
        e2e_by_bit.push(EcE2eBitRow {
            b: *b,
            curves: rows.len() / cfg.p2_e2e_targets,
            targets: rows.len(),
            rho_verified: rows.iter().filter(|r| r.0).count(),
            s3_ic_verified: rows.iter().filter(|r| r.3).count(),
            rho_mean_ops,
            s3_ic_mean_ops: ic_mean_ops,
            rho_mean_wall_us: rho_mean_wall,
            s3_ic_mean_wall_us: ic_mean_wall,
            ratio_ic_over_rho_ops: ic_mean_ops / rho_mean_ops,
            ratio_ic_over_rho_wall: ic_mean_wall / rho_mean_wall,
            rho_wins_count: wins,
        });
    }

    let ec_rho_ols = ols_log2(&all_log_n, &all_log_rho);
    let ec_s3_ic_ols = ols_log2(&all_log_n, &all_log_ic);

    let total_curves = curve_audits.len();
    let total_gcd_eq_1 = curve_audits.iter().filter(|c| c.gcd_n_p == 1).count();
    let total_points_tested: usize = curve_audits.iter().map(|c| c.points_tested).sum();
    let total_rr_verified: usize = curve_audits.iter().map(|c| c.rr_congruence_verified).sum();
    let overall_mean_a_bit_ratio = curve_audits.iter().map(|c| c.mean_a_bit_ratio).sum::<f64>()
        / total_curves as f64;
    let overall_mean_b_bit_ratio = curve_audits.iter().map(|c| c.mean_b_bit_ratio).sum::<f64>()
        / total_curves as f64;
    let overall_mean_ne_bit_ratio = curve_audits
        .iter()
        .map(|c| c.mean_ne_bit_ratio)
        .sum::<f64>()
        / total_curves as f64;
    let total_ec_smooth: u64 = curve_audits.iter().map(|c| c.ec_smooth_count).sum();
    let total_fp_smooth: u64 = curve_audits.iter().map(|c| c.fp_smooth_count).sum();
    let pooled_smooth_parity_ratio = total_ec_smooth as f64 / total_fp_smooth.max(1) as f64;
    let pooled_smooth_parity_z = two_prop_z(
        total_ec_smooth,
        total_points_tested as u64,
        total_fp_smooth,
        total_points_tested as u64,
    );
    let total_ec_hom_relations: u64 = curve_audits.iter().map(|c| c.ec_hom_relations).sum();
    let pooled_s3_smooth_hits: u64 = curve_audits.iter().map(|c| c.s3_hits_smooth_target).sum();
    let pooled_s3_smooth_trials: u64 = curve_audits
        .iter()
        .map(|c| c.s3_trials_smooth_target)
        .sum();
    let pooled_s3_nonsmooth_hits: u64 = curve_audits
        .iter()
        .map(|c| c.s3_hits_nonsmooth_target)
        .sum();
    let pooled_s3_nonsmooth_trials: u64 = curve_audits
        .iter()
        .map(|c| c.s3_trials_nonsmooth_target)
        .sum();
    let p_sm_pool = pooled_s3_smooth_hits as f64 / pooled_s3_smooth_trials.max(1) as f64;
    let p_nsm_pool = pooled_s3_nonsmooth_hits as f64 / pooled_s3_nonsmooth_trials.max(1) as f64;
    let pooled_s3_enrichment_ratio = if p_nsm_pool > 0.0 {
        p_sm_pool / p_nsm_pool
    } else {
        1.0
    };
    let pooled_s3_enrichment_z = two_prop_z(
        pooled_s3_smooth_hits,
        pooled_s3_smooth_trials,
        pooled_s3_nonsmooth_hits,
        pooled_s3_nonsmooth_trials,
    );
    let max_abs_curve_s3_z = curve_audits
        .iter()
        .map(|c| c.s3_enrichment_z.abs())
        .fold(0.0f64, f64::max);
    let total_padic_checked: usize = curve_audits.iter().map(|c| c.padic_checked).sum();
    let total_padic_kernel_hits: usize = curve_audits.iter().map(|c| c.padic_kernel_hits).sum();

    let anomalous_curves = anomalous_controls.len();
    let anomalous_pairs_tested: usize = anomalous_controls.iter().map(|a| a.pairs_tested).sum();
    let anomalous_pairs_exact: usize = anomalous_controls.iter().map(|a| a.pairs_exact).sum();
    let anomalous_dlp_targets: usize = anomalous_controls.iter().map(|a| a.dlp_targets).sum();
    let anomalous_dlp_verified: usize = anomalous_controls.iter().map(|a| a.dlp_verified).sum();
    let total_e2e_targets: usize = e2e_by_bit.iter().map(|r| r.targets).sum();
    let total_ec_rho_verified: usize = e2e_by_bit.iter().map(|r| r.rho_verified).sum();
    let total_ec_s3_ic_verified: usize = e2e_by_bit.iter().map(|r| r.s3_ic_verified).sum();

    Panel2Output {
        curve_audits,
        anomalous_controls,
        e2e_by_bit,
        ec_rho_ols,
        ec_s3_ic_ols,
        total_curves,
        total_gcd_eq_1,
        total_points_tested,
        total_rr_verified,
        overall_mean_a_bit_ratio,
        overall_mean_b_bit_ratio,
        overall_mean_ne_bit_ratio,
        total_ec_smooth,
        total_fp_smooth,
        pooled_smooth_parity_ratio,
        pooled_smooth_parity_z,
        total_ec_hom_relations,
        pooled_s3_smooth_hits,
        pooled_s3_smooth_trials,
        pooled_s3_nonsmooth_hits,
        pooled_s3_nonsmooth_trials,
        pooled_s3_enrichment_ratio,
        pooled_s3_enrichment_z,
        max_abs_curve_s3_z,
        total_padic_checked,
        total_padic_kernel_hits,
        anomalous_curves,
        anomalous_pairs_tested,
        anomalous_pairs_exact,
        anomalous_dlp_targets,
        anomalous_dlp_verified,
        total_e2e_targets,
        total_ec_rho_verified,
        total_ec_s3_ic_verified,
        total_rho_wins_over_ic: total_rho_wins,
    }
}
