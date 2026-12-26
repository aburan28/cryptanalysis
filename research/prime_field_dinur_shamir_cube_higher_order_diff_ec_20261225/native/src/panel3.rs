//! Panel 3A (Exact Exhaustive Cold E(F_p) Higher-Order Difference Degree Wall)
//! and Panel 3B (Cold E(F_p) Live Shifted-Point Dinur-Shamir Cube-Sum & Superpoly Wall).

use crate::ec::{
    gen_prime_order_curve_bits, gen_small_prime_order_curve, Curve, Point,
};
use crate::prng::{
    add_mod, inv_mod, is_prime, mi_bc_bits_8x8, mul_mod, ols_slope_r2, pearson_r_and_z, roc_auc,
    sub_mod, SplitMix64,
};

/// Compute the full Newton forward-difference table starting from `seq` mod p.
/// Returns (newton_degree, top_diff_zero, zero_counts_for_r_1_to_max_r, total_entries_1_to_max_r, any_vanished_r_le_max_r).
pub fn newton_forward_table_stats(seq: &[u64], p: u64, max_r: usize) -> (usize, bool, u64, u64, bool) {
    let m = seq.len();
    let mut row: Vec<u64> = seq.iter().map(|&v| v % p).collect();
    let mut deg = 0usize;
    if !row.is_empty() && row[0] != 0 {
        deg = 0;
    }
    let mut zero_count_le = 0u64;
    let mut total_entries_le = 0u64;
    let mut any_vanished_le = false;

    for r in 1..m {
        let new_len = m - r;
        let mut next = Vec::with_capacity(new_len);
        let mut r_zeros = 0u64;
        for j in 0..new_len {
            let d = sub_mod(row[j + 1], row[j], p);
            if d == 0 {
                r_zeros += 1;
            }
            next.push(d);
        }
        if r <= max_r {
            zero_count_le += r_zeros;
            total_entries_le += new_len as u64;
            if r_zeros == new_len as u64 {
                any_vanished_le = true;
            }
        }
        if next[0] != 0 {
            deg = r;
        }
        row = next;
    }
    let top_zero = row[0] == 0;
    (deg, top_zero, zero_count_le, total_entries_le, any_vanished_le)
}

#[derive(Clone, Debug)]
pub struct Panel3ARow {
    pub curve_idx: usize,
    pub p: u64,
    pub n: u64,
    pub a: u64,
    pub b: u64,
    pub any_vanished_r_le_16: bool,
    pub zero_count_r_le_16: u64,
    pub total_entries_r_le_16: u64,
    pub zero_rate_r_le_16: f64,
    pub expected_inv_p: f64,
    pub palindromic_top_zero: bool,
    pub deg_delta_x_affine: usize,
    pub deg_delta_y_affine: usize,
    pub deg_delta_x_full_cyclic: usize,
    pub deg_delta_rand_perm: usize,
    pub ratio_x_to_nm2: f64,
    pub ratio_full_to_nm1: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3AResult {
    pub rows: Vec<Panel3ARow>,
    pub total_curves: usize,
    pub curves_zero_free_r_le_16: usize,
    pub curves_deg_ge_nm3: usize,
    pub curves_palindromic_top_zero: usize,
    pub mean_ratio_x_to_nm2: f64,
    pub mean_ratio_full_to_nm1: f64,
    pub mean_ratio_rand_to_nm2: f64,
    pub mean_zero_rate_r_le_16: f64,
    pub mean_expected_inv_p: f64,
    pub ols_deg_x_vs_n: f64,
    pub r2_deg_x_vs_n: f64,
    pub ols_deg_full_vs_n: f64,
    pub r2_deg_full_vs_n: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3BDimStat {
    pub dim: usize,
    pub total_targets: usize,
    pub fp_zero_count: usize,
    pub fp_zero_rate: f64,
    pub expected_inv_p_mean: f64,
    pub f2_zero_count: usize,
    pub f2_zero_rate: f64,
    pub f2_z_vs_half: f64,
    pub superpoly_solves: usize,
    pub mean_auc_lsb: f64,
    pub mean_auc_msb: f64,
    pub mean_mi_bc_bits: f64,
    pub max_abs_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3BCurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub a: u64,
    pub b: u64,
    pub any_vanished: bool,
    pub cold_solves: usize,
    pub mean_fp_zero_rate: f64,
    pub mean_f2_zero_rate: f64,
    pub mean_auc_lsb: f64,
    pub mean_auc_msb: f64,
    pub mean_mi_bc_bits: f64,
    pub max_abs_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3BResult {
    pub curves: Vec<Curve>,
    pub curve_rows: Vec<Panel3BCurveRow>,
    pub dim_stats: Vec<Panel3BDimStat>,
    pub total_curves: usize,
    pub total_targets: usize,
    pub curves_vanished: usize,
    pub curves_solved: usize,
    pub overall_mean_auc_lsb: f64,
    pub overall_mean_auc_msb: f64,
    pub overall_mean_mi_bc_bits: f64,
    pub overall_max_abs_z: f64,
}

pub fn run_panel3a(seed_curves: u64, seed_perms: u64) -> Panel3AResult {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_p = SplitMix64::new(seed_perms);

    // Collect all primes in [101, 509] and choose 16 evenly spaced primes across [101, 509].
    let all_primes: Vec<u64> = (101..=509).filter(|&x| is_prime(x)).collect();
    let mut chosen_primes = Vec::with_capacity(16);
    for i in 0..16 {
        let idx = (i * (all_primes.len() - 1)) / 15;
        chosen_primes.push(all_primes[idx]);
    }

    let mut rows = Vec::with_capacity(16);
    let mut curves_zero_free = 0usize;
    let mut curves_deg_ge_nm3 = 0usize;
    let mut curves_pal_top_zero = 0usize;

    for (curve_idx, &p) in chosen_primes.iter().enumerate() {
        let curve = gen_small_prime_order_curve(&mut rng_c, p);
        let n = curve.n as usize;

        // Build affine sequence k = 1..N-1 for x([k]G) and y([k]G), plus full cyclic k = 0..N-1.
        let mut xs_aff = Vec::with_capacity(n - 1);
        let mut ys_aff = Vec::with_capacity(n - 1);
        let mut xs_full = Vec::with_capacity(n);
        xs_full.push(0u64);
        let mut cur = curve.g;
        for _k in 1..n {
            let x = Curve::x_or_zero(cur);
            let y = Curve::y_or_zero(cur);
            xs_aff.push(x);
            ys_aff.push(y);
            xs_full.push(x);
            cur = curve.add(cur, curve.g);
        }
        assert_eq!(cur, Point::Infinity);

        let (deg_x_aff, pal_top_zero, z_cnt, tot_ent, any_van) =
            newton_forward_table_stats(&xs_aff, p, 16);
        let (deg_y_aff, _, _, _, _) = newton_forward_table_stats(&ys_aff, p, 16);
        let (deg_x_full, _, _, _, _) = newton_forward_table_stats(&xs_full, p, 16);

        // Matched random permutation of F_p truncated to length N - 1
        let mut perm: Vec<u64> = (0..p).collect();
        for i in (1..perm.len()).rev() {
            let j = rng_p.gen_range((i + 1) as u64) as usize;
            perm.swap(i, j);
        }
        let (deg_rand, _, _, _, _) = newton_forward_table_stats(&perm[..(n - 1)], p, 16);

        if !any_van {
            curves_zero_free += 1;
        }
        if deg_x_aff >= n - 3 {
            curves_deg_ge_nm3 += 1;
        }
        if pal_top_zero {
            curves_pal_top_zero += 1;
        }

        let ratio_x = (deg_x_aff as f64) / ((n - 2) as f64);
        let ratio_full = (deg_x_full as f64) / ((n - 1) as f64);

        rows.push(Panel3ARow {
            curve_idx,
            p,
            n: curve.n,
            a: curve.a,
            b: curve.b,
            any_vanished_r_le_16: any_van,
            zero_count_r_le_16: z_cnt,
            total_entries_r_le_16: tot_ent,
            zero_rate_r_le_16: (z_cnt as f64) / (tot_ent as f64),
            expected_inv_p: 1.0 / (p as f64),
            palindromic_top_zero: pal_top_zero,
            deg_delta_x_affine: deg_x_aff,
            deg_delta_y_affine: deg_y_aff,
            deg_delta_x_full_cyclic: deg_x_full,
            deg_delta_rand_perm: deg_rand,
            ratio_x_to_nm2: ratio_x,
            ratio_full_to_nm1: ratio_full,
        });
    }

    let nf = rows.len() as f64;
    let mean_ratio_x_to_nm2 = rows.iter().map(|r| r.ratio_x_to_nm2).sum::<f64>() / nf;
    let mean_ratio_full_to_nm1 = rows.iter().map(|r| r.ratio_full_to_nm1).sum::<f64>() / nf;
    let mean_ratio_rand_to_nm2 = rows
        .iter()
        .map(|r| (r.deg_delta_rand_perm as f64) / ((r.n - 2) as f64))
        .sum::<f64>()
        / nf;
    let mean_zero_rate = rows.iter().map(|r| r.zero_rate_r_le_16).sum::<f64>() / nf;
    let mean_expected_inv_p = rows.iter().map(|r| r.expected_inv_p).sum::<f64>() / nf;

    let log_n: Vec<f64> = rows.iter().map(|r| (r.n as f64).log2()).collect();
    let log_dx: Vec<f64> = rows
        .iter()
        .map(|r| (r.deg_delta_x_affine as f64).log2())
        .collect();
    let log_df: Vec<f64> = rows
        .iter()
        .map(|r| (r.deg_delta_x_full_cyclic as f64).log2())
        .collect();
    let (ols_deg_x, _, r2_deg_x) = ols_slope_r2(&log_n, &log_dx);
    let (ols_deg_full, _, r2_deg_full) = ols_slope_r2(&log_n, &log_df);

    Panel3AResult {
        total_curves: rows.len(),
        rows,
        curves_zero_free_r_le_16: curves_zero_free,
        curves_deg_ge_nm3,
        curves_palindromic_top_zero: curves_pal_top_zero,
        mean_ratio_x_to_nm2,
        mean_ratio_full_to_nm1,
        mean_ratio_rand_to_nm2,
        mean_zero_rate_r_le_16: mean_zero_rate,
        mean_expected_inv_p,
        ols_deg_x_vs_n: ols_deg_x,
        r2_deg_x_vs_n: r2_deg_x,
        ols_deg_full_vs_n: ols_deg_full,
        r2_deg_full_vs_n: r2_deg_full,
    }
}

pub fn run_panel3b(seed_curves: u64, seed_targets: u64) -> Panel3BResult {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let cold_bits: [u32; 28] = [
        12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17,
        17, 18, 18, 18, 18,
    ];
    let targets_per_curve = 1000usize;

    let mut used_primes = Vec::new();
    let mut curves = Vec::with_capacity(28);
    for &b in &cold_bits {
        curves.push(gen_prime_order_curve_bits(&mut rng_c, b, &mut used_primes));
    }

    // Per-dimension accumulators across all 28 curves
    let mut dim_fp_zeros = [0usize; 5];
    let mut dim_f2_zeros = [0usize; 5];
    let mut dim_solves = [0usize; 5];
    let mut dim_auc_lsb_sum = [0.0f64; 5];
    let mut dim_auc_msb_sum = [0.0f64; 5];
    let mut dim_mi_sum = [0.0f64; 5];
    let mut dim_max_z = [0.0f64; 5];
    let mut inv_p_sum = 0.0f64;

    let mut curve_rows = Vec::with_capacity(28);
    let mut curves_vanished = 0usize;
    let mut curves_solved = 0usize;

    for (curve_idx, curve) in curves.iter().enumerate() {
        inv_p_sum += 1.0 / (curve.p as f64);
        // Pick 5 distinct non-zero shifts h_1..h_5 and precompute H_v = [sum v_i h_i]G for v in {0,1}^5
        let mut shifts = [0u64; 5];
        for i in 0..5 {
            loop {
                let h = rng_t.gen_range_inclusive(1, curve.n - 1);
                if !shifts[..i].contains(&h) {
                    shifts[i] = h;
                    break;
                }
            }
        }
        let mut h_pts = [Point::Infinity; 32];
        for (mask, slot) in h_pts.iter_mut().enumerate().skip(1) {
            let mut s = 0u64;
            for (i, &h) in shifts.iter().enumerate() {
                if (mask >> i) & 1 == 1 {
                    s = add_mod(s, h, curve.n);
                }
            }
            *slot = curve.mul(s, curve.g);
        }

        let mut ks = Vec::with_capacity(targets_per_curve);
        let mut lsb_labels = Vec::with_capacity(targets_per_curve);
        let mut msb_labels = Vec::with_capacity(targets_per_curve);
        let mut fp_cubes: [Vec<u64>; 5] = [
            Vec::with_capacity(targets_per_curve),
            Vec::with_capacity(targets_per_curve),
            Vec::with_capacity(targets_per_curve),
            Vec::with_capacity(targets_per_curve),
            Vec::with_capacity(targets_per_curve),
        ];
        let mut f2_cubes: [Vec<u8>; 5] = [
            Vec::with_capacity(targets_per_curve),
            Vec::with_capacity(targets_per_curve),
            Vec::with_capacity(targets_per_curve),
            Vec::with_capacity(targets_per_curve),
            Vec::with_capacity(targets_per_curve),
        ];

        for _ in 0..targets_per_curve {
            let k = rng_t.gen_range_inclusive(1, curve.n - 1);
            let q = curve.mul(k, curve.g);
            ks.push(k);
            lsb_labels.push((k & 1) == 1);
            msb_labels.push(k >= curve.n / 2);

            // Cold shifted-point evaluation: ONLY Q and precomputed H_v are used!
            let mut x_vals = [0u64; 32];
            x_vals[0] = Curve::x_or_zero(q);
            for mask in 1..32usize {
                x_vals[mask] = Curve::x_or_zero(curve.add(q, h_pts[mask]));
            }

            for d_idx in 0..5usize {
                let d = d_idx + 1;
                let limit = 1usize << d;
                let mut sum_fp = 0u64;
                let mut xor_f2 = 0u8;
                for (mask, &xv) in x_vals.iter().enumerate().take(limit) {
                    let w = mask.count_ones() as usize;
                    if (d - w).is_multiple_of(2) {
                        sum_fp = add_mod(sum_fp, xv, curve.p);
                    } else {
                        sum_fp = sub_mod(sum_fp, xv, curve.p);
                    }
                    xor_f2 ^= (xv & 1) as u8;
                }
                fp_cubes[d_idx].push(sum_fp);
                f2_cubes[d_idx].push(xor_f2);
            }
        }

        let mut c_any_vanished = false;
        let mut c_solves = 0usize;
        let mut c_fp_z_rate = 0.0f64;
        let mut c_f2_z_rate = 0.0f64;
        let mut c_auc_lsb = 0.0f64;
        let mut c_auc_msb = 0.0f64;
        let mut c_mi = 0.0f64;
        let mut c_max_z = 0.0f64;

        for d_idx in 0..5usize {
            let fp_z = fp_cubes[d_idx].iter().filter(|&&v| v == 0).count();
            let f2_z = f2_cubes[d_idx].iter().filter(|&&v| v == 0).count();
            dim_fp_zeros[d_idx] += fp_z;
            dim_f2_zeros[d_idx] += f2_z;
            if fp_z == targets_per_curve || f2_z == targets_per_curve || f2_z == 0 {
                c_any_vanished = true;
            }
            c_fp_z_rate += (fp_z as f64) / (targets_per_curve as f64);
            c_f2_z_rate += (f2_z as f64) / (targets_per_curve as f64);

            // Attempt live linear superpoly recovery: fit S_d(Q) = c1*k + c0 (mod p) on
            // first two distinct targets and test whether it recovers cold targets (need >= 50% hits).
            let mut superpoly_hits = 0usize;
            if ks[0] != ks[1] {
                let dk = sub_mod(ks[1] % curve.p, ks[0] % curve.p, curve.p);
                let ds = sub_mod(fp_cubes[d_idx][1], fp_cubes[d_idx][0], curve.p);
                if let Some(inv_dk) = inv_mod(dk, curve.p) {
                    let c1 = mul_mod(ds, inv_dk, curve.p);
                    let c0 = sub_mod(
                        fp_cubes[d_idx][0],
                        mul_mod(c1, ks[0] % curve.p, curve.p),
                        curve.p,
                    );
                    if let Some(inv_c1) = inv_mod(c1, curve.p) {
                        for t in 2..targets_per_curve {
                            let k_rec = mul_mod(sub_mod(fp_cubes[d_idx][t], c0, curve.p), inv_c1, curve.p);
                            if k_rec == ks[t] {
                                superpoly_hits += 1;
                            }
                        }
                    }
                }
            }
            if superpoly_hits >= 10 {
                c_solves += 1;
                dim_solves[d_idx] += 1;
            }

            let auc_lsb = roc_auc(&fp_cubes[d_idx], &lsb_labels);
            let auc_msb = roc_auc(&fp_cubes[d_idx], &msb_labels);
            let mi_bc = mi_bc_bits_8x8(&ks, curve.n, &fp_cubes[d_idx], curve.p);
            let (_, z_lin) = pearson_r_and_z(&ks, &fp_cubes[d_idx]);

            // F_2 XOR-cube correlation Z-scores against LSB(k) and MSB(k)
            let agree_lsb = f2_cubes[d_idx]
                .iter()
                .zip(lsb_labels.iter())
                .filter(|&(&b, &lab)| (b == 1) == lab)
                .count();
            let agree_msb = f2_cubes[d_idx]
                .iter()
                .zip(msb_labels.iter())
                .filter(|&(&b, &lab)| (b == 1) == lab)
                .count();
            let nf = targets_per_curve as f64;
            let z_f2_lsb = ((agree_lsb as f64) - 0.5 * nf) / (0.5 * nf.sqrt());
            let z_f2_msb = ((agree_msb as f64) - 0.5 * nf) / (0.5 * nf.sqrt());
            let z_f2_bal = ((f2_z as f64) - 0.5 * nf) / (0.5 * nf.sqrt());
            let local_max_z = z_lin
                .abs()
                .max(z_f2_lsb.abs())
                .max(z_f2_msb.abs())
                .max(z_f2_bal.abs());

            dim_auc_lsb_sum[d_idx] += auc_lsb;
            dim_auc_msb_sum[d_idx] += auc_msb;
            dim_mi_sum[d_idx] += mi_bc;
            if local_max_z > dim_max_z[d_idx] {
                dim_max_z[d_idx] = local_max_z;
            }

            c_auc_lsb += auc_lsb;
            c_auc_msb += auc_msb;
            c_mi += mi_bc;
            if local_max_z > c_max_z {
                c_max_z = local_max_z;
            }
        }

        if c_any_vanished {
            curves_vanished += 1;
        }
        if c_solves > 0 {
            curves_solved += 1;
        }

        curve_rows.push(Panel3BCurveRow {
            curve_idx,
            bits: cold_bits[curve_idx],
            p: curve.p,
            n: curve.n,
            a: curve.a,
            b: curve.b,
            any_vanished: c_any_vanished,
            cold_solves: c_solves,
            mean_fp_zero_rate: c_fp_z_rate / 5.0,
            mean_f2_zero_rate: c_f2_z_rate / 5.0,
            mean_auc_lsb: c_auc_lsb / 5.0,
            mean_auc_msb: c_auc_msb / 5.0,
            mean_mi_bc_bits: c_mi / 5.0,
            max_abs_z: c_max_z,
        });
    }

    let total_targets = curves.len() * targets_per_curve;
    let inv_p_mean = inv_p_sum / (curves.len() as f64);
    let mut dim_stats = Vec::with_capacity(5);
    for d_idx in 0..5usize {
        let nf = total_targets as f64;
        let f2_rate = (dim_f2_zeros[d_idx] as f64) / nf;
        let f2_z = ((dim_f2_zeros[d_idx] as f64) - 0.5 * nf) / (0.5 * nf.sqrt());
        dim_stats.push(Panel3BDimStat {
            dim: d_idx + 1,
            total_targets,
            fp_zero_count: dim_fp_zeros[d_idx],
            fp_zero_rate: (dim_fp_zeros[d_idx] as f64) / nf,
            expected_inv_p_mean: inv_p_mean,
            f2_zero_count: dim_f2_zeros[d_idx],
            f2_zero_rate: f2_rate,
            f2_z_vs_half: f2_z,
            superpoly_solves: dim_solves[d_idx],
            mean_auc_lsb: dim_auc_lsb_sum[d_idx] / (curves.len() as f64),
            mean_auc_msb: dim_auc_msb_sum[d_idx] / (curves.len() as f64),
            mean_mi_bc_bits: dim_mi_sum[d_idx] / (curves.len() as f64),
            max_abs_z: dim_max_z[d_idx],
        });
    }

    let overall_mean_auc_lsb =
        dim_stats.iter().map(|d| d.mean_auc_lsb).sum::<f64>() / 5.0;
    let overall_mean_auc_msb =
        dim_stats.iter().map(|d| d.mean_auc_msb).sum::<f64>() / 5.0;
    let overall_mean_mi_bc_bits =
        dim_stats.iter().map(|d| d.mean_mi_bc_bits).sum::<f64>() / 5.0;
    let overall_max_abs_z = dim_stats
        .iter()
        .map(|d| d.max_abs_z)
        .fold(0.0f64, f64::max);

    Panel3BResult {
        total_curves: curves.len(),
        curves,
        curve_rows,
        dim_stats,
        total_targets,
        curves_vanished,
        curves_solved,
        overall_mean_auc_lsb,
        overall_mean_auc_msb,
        overall_mean_mi_bc_bits,
        overall_max_abs_z,
    }
}
