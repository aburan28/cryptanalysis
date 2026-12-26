use crate::ec::{
    build_cold_rho_table, build_known_keys_rho_table, mod_add, mod_inv, mod_mul, mod_sub,
    pollard_rho_neg_w16_with_table, Curve, Point,
};
use crate::linalg::{
    lagrange_eval_mod_p, mat_vec_mul_mod, rank_mod_n, solve_underdetermined_mod_n,
};
use crate::prng::{SeedManifest, SplitMix64};
use crate::stats::{mean_std, median, mi_bc_bits, ols_fit, roc_auc, welch_z, OlsFit};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct CompositeCrtRow {
    pub curve_idx: usize,
    pub p: u64,
    pub bits: u32,
    pub order: u64,
    pub factors: [u64; 4],
    pub oracle_queries: u32,
    pub targets_recovered: u32,
    pub verified: bool,
    pub wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct DependentTargetRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub order: u64,
    pub q: usize,
    pub verified_keys: usize,
    pub total_keys: usize,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub composite_rows: Vec<CompositeCrtRow>,
    pub composite_total: usize,
    pub composite_verified: usize,
    pub composite_residues_recovered: usize,
    pub composite_residues_total: usize,
    pub dep_rows: Vec<DependentTargetRow>,
    pub dep_total: usize,
    pub dep_verified: usize,
    pub dep_keys_verified: usize,
    pub dep_keys_total: usize,
}

pub fn run_panel1(
    comp_curves: &[Curve],
    prime_curves: &[Curve],
    seeds: &SeedManifest,
) -> Panel1Report {
    let mut rng_comp = SplitMix64::new(seeds.stream("panel1_composite_targets"));
    let mut composite_rows = Vec::with_capacity(comp_curves.len());
    let mut composite_verified = 0usize;
    let mut composite_residues_recovered = 0usize;

    for (idx, curve) in comp_curves.iter().enumerate() {
        let t0 = Instant::now();
        let m = curve.order;
        let g = curve.generator;
        let r = [
            curve.prime_factors[0],
            curve.prime_factors[1],
            curve.prime_factors[2],
            curve.prime_factors[3],
        ];
        let mut ks = [0u64; 4];
        let mut qs = [Point::Inf; 4];
        for j in 0..4 {
            ks[j] = rng_comp.gen_nonzero(m);
            qs[j] = curve.scalar_mul(ks[j], g);
        }
        // Pack 4 independent challenges into ONE point R = sum_{j=1}^4 [M / r_j] Q_j.
        let mut packed = Point::Inf;
        for j in 0..4 {
            let co = m / r[j];
            let proj = curve.scalar_mul(co, qs[j]);
            packed = curve.add(packed, proj);
        }
        // Submit 1 single DLOG oracle query y = dlog_G(R).
        let y = curve
            .exact_dlog_bsgs(g, packed, m)
            .expect("composite DLOG oracle must succeed");
        assert_eq!(curve.scalar_mul(y, g), packed);

        // Simultaneously unpack all 4 residues k_j mod r_j in O(1) from the single y.
        let mut rec_count = 0u32;
        for j in 0..4 {
            let co = m / r[j];
            let inv_co = mod_inv(co % r[j], r[j]).expect("distinct primes guarantee invertibility");
            let kj_rec = mod_mul(y % r[j], inv_co, r[j]);
            let gj = curve.scalar_mul(co, g);
            let pj = curve.scalar_mul(co, qs[j]);
            let ok = kj_rec == (ks[j] % r[j]) && curve.scalar_mul(kj_rec, gj) == pj;
            if ok {
                rec_count += 1;
            }
        }
        let verified = rec_count == 4;
        if verified {
            composite_verified += 1;
        }
        composite_residues_recovered += rec_count as usize;
        composite_rows.push(CompositeCrtRow {
            curve_idx: idx,
            p: curve.p,
            bits: curve.bits,
            order: m,
            factors: r,
            oracle_queries: 1,
            targets_recovered: rec_count,
            verified,
            wall_us: t0.elapsed().as_secs_f64() * 1e6,
        });
    }

    // Panel 1 A2: Linearly dependent targets on prime-order E(F_p).
    let mut rng_dep = SplitMix64::new(seeds.stream("panel1_dep_targets"));
    let mut dep_rows = Vec::with_capacity(prime_curves.len() * seeds.dep_q_grid.len());
    let mut dep_verified = 0usize;
    let mut dep_keys_verified = 0usize;
    let mut dep_keys_total = 0usize;

    for (idx, curve) in prime_curves.iter().enumerate() {
        let n = curve.order;
        let g = curve.generator;
        for &q in &seeds.dep_q_grid {
            let mut ks = Vec::with_capacity(q + 1);
            let mut qs = Vec::with_capacity(q + 1);
            for _ in 0..q {
                let k = rng_dep.gen_nonzero(n);
                ks.push(k);
                qs.push(curve.scalar_mul(k, g));
            }
            let c0 = rng_dep.gen_nonzero(n);
            let mut cs = Vec::with_capacity(q);
            let mut q_dep = curve.scalar_mul(c0, g);
            for &qi in qs.iter().take(q) {
                let ci = rng_dep.gen_nonzero(n);
                cs.push(ci);
                q_dep = curve.add(q_dep, curve.scalar_mul(ci, qi));
            }
            qs.push(q_dep);

            // q oracle queries solve all q+1 keys in O(q) scalar ops.
            let mut ys = Vec::with_capacity(q);
            for &qi in qs.iter().take(q) {
                let yi = curve
                    .exact_dlog_bsgs(g, qi, n)
                    .expect("prime DLOG oracle must succeed");
                ys.push(yi);
            }
            let mut k_dep_rec = c0;
            for i in 0..q {
                k_dep_rec = mod_add(k_dep_rec, mod_mul(cs[i], ys[i], n), n);
            }
            ys.push(k_dep_rec);

            let mut ok_keys = 0usize;
            for i in 0..=q {
                if curve.scalar_mul(ys[i], g) == qs[i] {
                    ok_keys += 1;
                }
            }
            let verified = ok_keys == q + 1;
            if verified {
                dep_verified += 1;
            }
            dep_keys_verified += ok_keys;
            dep_keys_total += q + 1;
            dep_rows.push(DependentTargetRow {
                curve_idx: idx,
                bits: curve.bits,
                order: n,
                q,
                verified_keys: ok_keys,
                total_keys: q + 1,
                verified,
            });
        }
    }

    Panel1Report {
        composite_total: composite_rows.len(),
        composite_verified,
        composite_residues_recovered,
        composite_residues_total: composite_rows.len() * 4,
        composite_rows,
        dep_total: dep_rows.len(),
        dep_verified,
        dep_keys_verified,
        dep_keys_total,
        dep_rows,
    }
}

#[derive(Clone, Debug)]
pub struct Panel2Instance {
    pub q: usize,
    pub rank: usize,
    pub nullspace_exact: bool,
    pub elim_field_ops: u64,
    pub rho_group_ops: u64,
    pub all_keys_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2QSummary {
    pub q: usize,
    pub instances: usize,
    pub rank_exact: usize,
    pub nullspace_exact: usize,
    pub all_keys_verified: usize,
    pub mean_elim_fops: f64,
    pub mean_rho_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub by_q: Vec<Panel2QSummary>,
    pub total_instances: usize,
    pub rank_exact_count: usize,
    pub nullspace_exact_count: usize,
    pub all_keys_verified_count: usize,
    pub t_norm_mean: f64,
    pub t_norm_std: f64,
    pub elim_fops_q_slope: f64,
}

fn build_adaptive_system(
    curve: &Curve,
    qs: &[Point],
    q: usize,
    rng: &mut SplitMix64,
) -> (Vec<Vec<u64>>, Vec<u64>, Vec<u64>) {
    let n = curve.order;
    let g = curve.generator;
    let cols = q + 1;
    let mut a_rows: Vec<Vec<u64>> = Vec::with_capacity(q);
    let mut b_vec: Vec<u64> = Vec::with_capacity(q);
    let mut y_vec: Vec<u64> = Vec::with_capacity(q);
    let mut adaptive_mix = 0u64;

    for j in 0..q {
        // Adaptively mix previous oracle answers into query generation.
        let mut attempt = 0u64;
        let (row, bj) = loop {
            attempt += 1;
            let mut local_rng = SplitMix64::new(
                rng.next_u64()
                    ^ adaptive_mix.wrapping_mul(0x9e37_79b9_7f4a_7c15)
                    ^ ((j as u64) << 32)
                    ^ attempt,
            );
            let mut row = Vec::with_capacity(cols);
            for _ in 0..cols {
                row.push(local_rng.gen_nonzero(n));
            }
            a_rows.push(row);
            if rank_mod_n(&a_rows, n) == j + 1 {
                let row = a_rows.pop().expect("just pushed");
                let bj = local_rng.gen_nonzero(n);
                break (row, bj);
            }
            a_rows.pop();
        };
        let mut r_pt = curve.scalar_mul(bj, g);
        for (i, &ai) in row.iter().enumerate() {
            r_pt = curve.add(r_pt, curve.scalar_mul(ai, qs[i]));
        }
        let yj = curve
            .exact_dlog_bsgs(g, r_pt, n)
            .expect("oracle answer must exist");
        assert_eq!(curve.scalar_mul(yj, g), r_pt);
        adaptive_mix = adaptive_mix.rotate_left(13) ^ yj;
        a_rows.push(row);
        b_vec.push(bj);
        y_vec.push(yj);
    }
    (a_rows, b_vec, y_vec)
}

pub fn run_panel2(prime_curves: &[Curve], seeds: &SeedManifest) -> Panel2Report {
    let mut rng_t = SplitMix64::new(seeds.stream("panel2_adaptive_targets"));
    let mut rng_q = SplitMix64::new(seeds.stream("panel2_adaptive_queries"));
    let mut rng_rho = SplitMix64::new(seeds.stream("panel2_eff_rho_walks"));

    let mut instances = Vec::with_capacity(prime_curves.len() * seeds.panel2_q_grid.len());
    let mut rank_exact_count = 0usize;
    let mut nullspace_exact_count = 0usize;
    let mut all_keys_verified_count = 0usize;
    let mut t_norms = Vec::new();

    for curve in prime_curves {
        let n = curve.order;
        let g = curve.generator;
        for &q in &seeds.panel2_q_grid {
            let mut k_true = Vec::with_capacity(q + 1);
            let mut qs = Vec::with_capacity(q + 1);
            for _ in 0..=q {
                let k = rng_t.gen_nonzero(n);
                k_true.push(k);
                qs.push(curve.scalar_mul(k, g));
            }

            let (a_rows, b_vec, y_vec) = build_adaptive_system(curve, &qs, q, &mut rng_q);
            let rhs: Vec<u64> = y_vec
                .iter()
                .zip(b_vec.iter())
                .map(|(&y, &b)| mod_sub(y, b, n))
                .collect();

            let sol = solve_underdetermined_mod_n(&a_rows, &rhs, n);
            let rank_ok = sol.rank == q;
            if rank_ok {
                rank_exact_count += 1;
            }
            let av = mat_vec_mul_mod(&a_rows, &sol.null_vec, n);
            let ak0 = mat_vec_mul_mod(&a_rows, &sol.k0, n);
            let v_nonzero = sol.null_vec.iter().any(|&x| x != 0);
            let nullspace_exact = rank_ok && v_nonzero && av.iter().all(|&x| x == 0) && ak0 == rhs;
            if nullspace_exact {
                nullspace_exact_count += 1;
            }

            let free_col = sol.free_col.expect("rank q guarantees unique free column");
            // Shift k0 by a deterministic multiple of v to verify general Q_eff = Q_{i*} - [k0_{i*}]G.
            let shift = rng_q.gen_nonzero(n);
            let mut k0_shifted = vec![0u64; q + 1];
            for ((dst, &k0_i), &nv_i) in k0_shifted
                .iter_mut()
                .zip(sol.k0.iter())
                .zip(sol.null_vec.iter())
            {
                *dst = mod_add(k0_i, mod_mul(shift, nv_i, n), n);
            }
            let q_eff = curve.add(
                qs[free_col],
                curve.neg(curve.scalar_mul(k0_shifted[free_col], g)),
            );
            let t_true = mod_sub(k_true[free_col], k0_shifted[free_col], n);
            t_norms.push((t_true as f64) / (n as f64));

            let (table, p0, a0, b0) = build_cold_rho_table(curve, q_eff, &mut rng_rho);
            let rho =
                pollard_rho_neg_w16_with_table(curve, q_eff, &table, p0, a0, b0, &mut rng_rho);

            let inv_v = mod_inv(sol.null_vec[free_col], n).expect("v_{i*} != 0");
            let t_rec = mod_mul(rho.k_rec, inv_v, n);
            let mut all_ok = rho.verified;
            for i in 0..=q {
                let ki_rec = mod_add(k0_shifted[i], mod_mul(t_rec, sol.null_vec[i], n), n);
                if ki_rec != k_true[i] || curve.scalar_mul(ki_rec, g) != qs[i] {
                    all_ok = false;
                }
            }
            if all_ok {
                all_keys_verified_count += 1;
            }

            instances.push(Panel2Instance {
                q,
                rank: sol.rank,
                nullspace_exact,
                elim_field_ops: sol.field_ops,
                rho_group_ops: rho.group_ops,
                all_keys_verified: all_ok,
            });
        }
    }

    let mut by_q = Vec::new();
    let mut log_qs = Vec::new();
    let mut log_fops = Vec::new();
    for &q in &seeds.panel2_q_grid {
        let subset: Vec<&Panel2Instance> = instances.iter().filter(|r| r.q == q).collect();
        let mean_fops = subset.iter().map(|r| r.elim_field_ops as f64).sum::<f64>()
            / (subset.len() as f64);
        let mean_rho = subset.iter().map(|r| r.rho_group_ops as f64).sum::<f64>()
            / (subset.len() as f64);
        if q >= 2 {
            log_qs.push((q as f64).ln());
            log_fops.push(mean_fops.ln());
        }
        by_q.push(Panel2QSummary {
            q,
            instances: subset.len(),
            rank_exact: subset.iter().filter(|r| r.rank == q).count(),
            nullspace_exact: subset.iter().filter(|r| r.nullspace_exact).count(),
            all_keys_verified: subset.iter().filter(|r| r.all_keys_verified).count(),
            mean_elim_fops: mean_fops,
            mean_rho_ops: mean_rho,
        });
    }
    let elim_fit = ols_fit(&log_qs, &log_fops);
    let (t_norm_mean, t_norm_std) = mean_std(&t_norms);

    Panel2Report {
        total_instances: instances.len(),
        by_q,
        rank_exact_count,
        nullspace_exact_count,
        all_keys_verified_count,
        t_norm_mean,
        t_norm_std,
        elim_fops_q_slope: elim_fit.slope,
    }
}

#[derive(Clone, Debug)]
pub struct PredictorMetrics {
    pub name: String,
    pub auc_msb: f64,
    pub mi_bc_msb_bits: f64,
    pub auc_lsb: f64,
    pub mi_bc_lsb_bits: f64,
    pub control_auc_msb: f64,
    pub control_mi_bc_msb_bits: f64,
}

#[derive(Clone, Debug)]
pub struct RhoArmRun {
    pub bits: u32,
    pub order: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u64,
    pub elim_fops: u64,
    pub norm_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub trials_3a: usize,
    pub predictors_3a: Vec<PredictorMetrics>,
    pub max_abs_auc_dev_3a: f64,
    pub max_mi_bc_3a: f64,
    pub min_control_auc_3a: f64,
    pub min_control_mi_3a: f64,
    pub rho_q0_runs: Vec<RhoArmRun>,
    pub rho_q64_runs: Vec<RhoArmRun>,
    pub q0_verified: usize,
    pub q64_verified: usize,
    pub q0_mean_norm_ops: f64,
    pub q64_mean_norm_ops: f64,
    pub q0_median_norm_ops: f64,
    pub q64_median_norm_ops: f64,
    pub ratio_q64_over_q0: f64,
    pub welch_z_q64_vs_q0: f64,
    pub q0_ols: OlsFit,
    pub q64_ols: OlsFit,
}

fn solve_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for i in 0..3 {
        let mut piv = i;
        for r in (i + 1)..3 {
            if a[r][i].abs() > a[piv][i].abs() {
                piv = r;
            }
        }
        if a[piv][i].abs() < 1e-14 {
            return None;
        }
        a.swap(i, piv);
        b.swap(i, piv);
        let diag = a[i][i];
        for cell in a[i].iter_mut().skip(i) {
            *cell /= diag;
        }
        b[i] /= diag;
        let piv_row = a[i];
        for r in 0..3 {
            if r == i {
                continue;
            }
            let f = a[r][i];
            for (cell, &pv) in a[r][i..].iter_mut().zip(piv_row[i..].iter()) {
                *cell -= f * pv;
            }
            b[r] -= f * b[i];
        }
    }
    Some(b)
}

fn evaluate_4_predictors(xs: &[f64], ks: &[f64], x_q: f64) -> [f64; 4] {
    let m = xs.len();
    // 1. Nearest-neighbor x-coordinate.
    let mut best_i = 0usize;
    let mut best_d = f64::INFINITY;
    let mut second_i = 1usize;
    let mut second_d = f64::INFINITY;
    for (i, &xi) in xs.iter().enumerate() {
        let d = (xi - x_q).abs();
        if d < best_d {
            second_d = best_d;
            second_i = best_i;
            best_d = d;
            best_i = i;
        } else if d < second_d {
            second_d = d;
            second_i = i;
        }
    }
    let pred_nn = ks[best_i];

    // 2. Linear regression on (x_i, k_i).
    let mx = xs.iter().sum::<f64>() / (m as f64);
    let my = ks.iter().sum::<f64>() / (m as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for i in 0..m {
        let dx = xs[i] - mx;
        sxx += dx * dx;
        sxy += dx * (ks[i] - my);
    }
    let slope = if sxx > 1e-14 { sxy / sxx } else { 0.0 };
    let pred_lin = my + slope * (x_q - mx);

    // 3. Quadratic regression on (x_i, k_i).
    let mut ata = [[0.0f64; 3]; 3];
    let mut aty = [0.0f64; 3];
    for i in 0..m {
        let u = xs[i] - mx;
        let phi = [1.0, u, u * u];
        for r in 0..3 {
            aty[r] += phi[r] * ks[i];
            for c in 0..3 {
                ata[r][c] += phi[r] * phi[c];
            }
        }
    }
    for (i, row) in ata.iter_mut().enumerate() {
        row[i] += 1e-9;
    }
    let pred_quad = if let Some(coef) = solve_3x3(ata, aty) {
        let uq = x_q - mx;
        coef[0] + coef[1] * uq + coef[2] * uq * uq
    } else {
        pred_lin
    };

    // 4. Nearest-pair coordinate-difference ratio interpolation.
    let dx = xs[second_i] - xs[best_i];
    let pred_ratio = if dx.abs() > 1e-12 {
        let r = ((x_q - xs[best_i]) / dx).clamp(-4.0, 4.0);
        ks[best_i] + r * (ks[second_i] - ks[best_i])
    } else {
        pred_nn
    };

    [pred_nn, pred_lin, pred_quad, pred_ratio]
}

pub fn run_panel3(prime_curves: &[Curve], seeds: &SeedManifest) -> Panel3Report {
    let mut rng_3a = SplitMix64::new(seeds.stream("panel3a_cross_key_trials"));
    let mut rng_ctrl = SplitMix64::new(seeds.stream("panel3a_linear_control"));

    let total_trials = prime_curves.len() * seeds.trials_per_curve_3a;
    let pool = seeds.pool_size_3a;
    let mut scores_msb: [Vec<f64>; 4] = [
        Vec::with_capacity(total_trials),
        Vec::with_capacity(total_trials),
        Vec::with_capacity(total_trials),
        Vec::with_capacity(total_trials),
    ];
    let mut scores_lsb: [Vec<f64>; 4] = [
        Vec::with_capacity(total_trials),
        Vec::with_capacity(total_trials),
        Vec::with_capacity(total_trials),
        Vec::with_capacity(total_trials),
    ];
    let mut ctrl_scores_msb: [Vec<f64>; 4] = [
        Vec::with_capacity(total_trials),
        Vec::with_capacity(total_trials),
        Vec::with_capacity(total_trials),
        Vec::with_capacity(total_trials),
    ];
    let mut labels_msb = Vec::with_capacity(total_trials);
    let mut labels_lsb = Vec::with_capacity(total_trials);
    let mut ctrl_labels_msb = Vec::with_capacity(total_trials);

    let mut xs = vec![0.0f64; pool];
    let mut ks_norm = vec![0.0f64; pool];
    let mut ks_lsb = vec![0.0f64; pool];
    let mut ctrl_ks = vec![0.0f64; pool];

    for curve in prime_curves {
        let n = curve.order;
        let p = curve.p;
        let g = curve.generator;
        let inv_p = 1.0 / (p as f64);
        let inv_n = 1.0 / (n as f64);

        for _ in 0..seeds.trials_per_curve_3a {
            for j in 0..pool {
                let k = rng_3a.gen_nonzero(n);
                let Point::Aff(x, _) = curve.scalar_mul(k, g) else {
                    unreachable!();
                };
                let xf = (x as f64) * inv_p;
                xs[j] = xf;
                ks_norm[j] = (k as f64) * inv_n;
                ks_lsb[j] = (k & 1) as f64;
                // Calibrated affine positive control: monotone affine secret in x + tiny noise.
                let noise = ((rng_ctrl.next_u64() & 0xffff) as f64 / 65536.0 - 0.5) * 0.01;
                ctrl_ks[j] = (0.85 * xf + 0.075 + noise).clamp(0.0, 1.0);
            }
            let k17 = rng_3a.gen_nonzero(n);
            let Point::Aff(x17, _) = curve.scalar_mul(k17, g) else {
                unreachable!();
            };
            let xf17 = (x17 as f64) * inv_p;
            let p_msb = evaluate_4_predictors(&xs, &ks_norm, xf17);
            let p_lsb = evaluate_4_predictors(&xs, &ks_lsb, xf17);
            let p_ctrl = evaluate_4_predictors(&xs, &ctrl_ks, xf17);

            for i in 0..4 {
                scores_msb[i].push(p_msb[i]);
                scores_lsb[i].push(p_lsb[i]);
                ctrl_scores_msb[i].push(p_ctrl[i]);
            }
            labels_msb.push(u8::from(2 * k17 >= n));
            labels_lsb.push((k17 & 1) as u8);
            ctrl_labels_msb.push(u8::from(0.85 * xf17 + 0.075 >= 0.5));
        }
    }

    let names = ["nn_x", "lin_reg", "quad_reg", "diff_ratio"];
    let mut predictors_3a = Vec::with_capacity(4);
    let mut max_abs_auc_dev_3a = 0.0f64;
    let mut max_mi_bc_3a = 0.0f64;
    let mut min_control_auc_3a = 1.0f64;
    let mut min_control_mi_3a = 10.0f64;

    for i in 0..4 {
        let auc_msb = roc_auc(&scores_msb[i], &labels_msb);
        let mi_msb = mi_bc_bits(&scores_msb[i], &labels_msb, seeds.mi_bins_3a);
        let auc_lsb = roc_auc(&scores_lsb[i], &labels_lsb);
        let mi_lsb = mi_bc_bits(&scores_lsb[i], &labels_lsb, seeds.mi_bins_3a);
        let c_auc = roc_auc(&ctrl_scores_msb[i], &ctrl_labels_msb);
        let c_mi = mi_bc_bits(&ctrl_scores_msb[i], &ctrl_labels_msb, seeds.mi_bins_3a);

        max_abs_auc_dev_3a = max_abs_auc_dev_3a
            .max((auc_msb - 0.5).abs())
            .max((auc_lsb - 0.5).abs());
        max_mi_bc_3a = max_mi_bc_3a.max(mi_msb).max(mi_lsb);
        min_control_auc_3a = min_control_auc_3a.min(c_auc);
        min_control_mi_3a = min_control_mi_3a.min(c_mi);

        predictors_3a.push(PredictorMetrics {
            name: names[i].to_string(),
            auc_msb,
            mi_bc_msb_bits: mi_msb,
            auc_lsb,
            mi_bc_lsb_bits: mi_lsb,
            control_auc_msb: c_auc,
            control_mi_bc_msb_bits: c_mi,
        });
    }

    // Panel 3B: Known-key pool (q=64 solved keys) walk-seeding invariance vs cold q=0 rho.
    let mut rng_pool = SplitMix64::new(seeds.stream("panel3b_known_keys_pool"));
    let mut rng_q0 = SplitMix64::new(seeds.stream("panel3b_rho_q0_walks"));
    let mut rng_q64 = SplitMix64::new(seeds.stream("panel3b_rho_q64_walks"));

    let mut rho_q0_runs = Vec::with_capacity(prime_curves.len() * seeds.rho_seeds_per_curve);
    let mut rho_q64_runs = Vec::with_capacity(prime_curves.len() * seeds.rho_seeds_per_curve);

    for curve in prime_curves {
        let n = curve.order;
        let g = curve.generator;
        let sqrt_n = (n as f64).sqrt();

        // Pre-solve q=64 independent keys on the exact same curve.
        let mut known_keys = Vec::with_capacity(seeds.known_key_pool_size_3b);
        for _ in 0..seeds.known_key_pool_size_3b {
            let kj = rng_pool.gen_nonzero(n);
            let qj = curve.scalar_mul(kj, g);
            known_keys.push((qj, kj));
        }

        for _ in 0..seeds.rho_seeds_per_curve {
            // Identical cold target Q_65 for both arms.
            let k65 = rng_pool.gen_nonzero(n);
            let q65 = curve.scalar_mul(k65, g);

            // Arm q=0: standard W=16 <-1>-Pollard rho.
            let (tbl0, p0, a0, b0) = build_cold_rho_table(curve, q65, &mut rng_q0);
            let r0 = pollard_rho_neg_w16_with_table(curve, q65, &tbl0, p0, a0, b0, &mut rng_q0);
            assert!(r0.verified && r0.k_rec == k65);
            rho_q0_runs.push(RhoArmRun {
                bits: curve.bits,
                order: n,
                verified: r0.verified,
                group_ops: r0.group_ops,
                restarts: r0.restarts,
                elim_fops: 0,
                norm_ops: (r0.group_ops as f64) / sqrt_n,
            });

            // Arm q=64: step table + start state built from 64 pre-solved keys.
            let (tbl64, p64, a64, b64) =
                build_known_keys_rho_table(curve, q65, &known_keys, &mut rng_q64);
            let r64 =
                pollard_rho_neg_w16_with_table(curve, q65, &tbl64, p64, a64, b64, &mut rng_q64);
            assert!(r64.verified && r64.k_rec == k65);
            rho_q64_runs.push(RhoArmRun {
                bits: curve.bits,
                order: n,
                verified: r64.verified,
                group_ops: r64.group_ops,
                restarts: r64.restarts,
                elim_fops: 0,
                norm_ops: (r64.group_ops as f64) / sqrt_n,
            });
        }
    }

    let q0_norms: Vec<f64> = rho_q0_runs.iter().map(|r| r.norm_ops).collect();
    let q64_norms: Vec<f64> = rho_q64_runs.iter().map(|r| r.norm_ops).collect();
    let (q0_mean_norm_ops, _) = mean_std(&q0_norms);
    let (q64_mean_norm_ops, _) = mean_std(&q64_norms);
    let q0_median_norm_ops = median(&q0_norms);
    let q64_median_norm_ops = median(&q64_norms);
    let ratio_q64_over_q0 = q64_mean_norm_ops / q0_mean_norm_ops;
    let welch_z_q64_vs_q0 = welch_z(&q64_norms, &q0_norms);

    let q0_xs: Vec<f64> = rho_q0_runs.iter().map(|r| (r.order as f64).ln()).collect();
    let q0_ys: Vec<f64> = rho_q0_runs
        .iter()
        .map(|r| (r.group_ops as f64).ln())
        .collect();
    let q64_xs: Vec<f64> = rho_q64_runs.iter().map(|r| (r.order as f64).ln()).collect();
    let q64_ys: Vec<f64> = rho_q64_runs
        .iter()
        .map(|r| (r.group_ops as f64).ln())
        .collect();

    Panel3Report {
        trials_3a: total_trials,
        predictors_3a,
        max_abs_auc_dev_3a,
        max_mi_bc_3a,
        min_control_auc_3a,
        min_control_mi_3a,
        q0_verified: rho_q0_runs.iter().filter(|r| r.verified).count(),
        q64_verified: rho_q64_runs.iter().filter(|r| r.verified).count(),
        rho_q0_runs,
        rho_q64_runs,
        q0_mean_norm_ops,
        q64_mean_norm_ops,
        q0_median_norm_ops,
        q64_median_norm_ops,
        ratio_q64_over_q0,
        welch_z_q64_vs_q0,
        q0_ols: ols_fit(&q0_xs, &q0_ys),
        q64_ols: ols_fit(&q64_xs, &q64_ys),
    }
}

#[derive(Clone, Debug)]
pub struct Panel4Report {
    pub omdl_q16_runs: Vec<RhoArmRun>,
    pub omdl_q16_verified_instances: usize,
    pub omdl_q16_verified_keys: usize,
    pub omdl_q16_total_keys: usize,
    pub omdl_q16_mean_norm_ops: f64,
    pub omdl_q16_median_norm_ops: f64,
    pub omdl_q16_mean_elim_fops: f64,
    pub omdl_q16_ratio_vs_q0: f64,
    pub omdl_q16_welch_z_vs_q0: f64,
    pub omdl_q16_ols: OlsFit,
    pub interp_curves_tested: usize,
    pub interp_curves_recovered: usize,
    pub interp_trials_tested: usize,
    pub interp_trials_recovered: usize,
}

pub fn run_panel4(
    prime_curves: &[Curve],
    panel3: &Panel3Report,
    seeds: &SeedManifest,
) -> Panel4Report {
    let mut rng_t = SplitMix64::new(seeds.stream("panel4_omdl_q16_targets"));
    let mut rng_q = SplitMix64::new(seeds.stream("panel4_omdl_q16_queries"));
    let mut rng_rho = SplitMix64::new(seeds.stream("panel4_omdl_q16_rho"));
    let mut rng_interp = SplitMix64::new(seeds.stream("panel4_interp_probe"));

    let q = seeds.omdl_q;
    let mut omdl_runs = Vec::with_capacity(prime_curves.len() * seeds.rho_seeds_per_curve);
    let mut omdl_verified_instances = 0usize;
    let mut omdl_verified_keys = 0usize;
    let mut omdl_total_keys = 0usize;

    for curve in prime_curves {
        let n = curve.order;
        let g = curve.generator;
        let sqrt_n = (n as f64).sqrt();

        for _ in 0..seeds.rho_seeds_per_curve {
            let mut k_true = Vec::with_capacity(q + 1);
            let mut qs = Vec::with_capacity(q + 1);
            for _ in 0..=q {
                let k = rng_t.gen_nonzero(n);
                k_true.push(k);
                qs.push(curve.scalar_mul(k, g));
            }
            let (a_rows, b_vec, y_vec) = build_adaptive_system(curve, &qs, q, &mut rng_q);
            let rhs: Vec<u64> = y_vec
                .iter()
                .zip(b_vec.iter())
                .map(|(&y, &b)| mod_sub(y, b, n))
                .collect();

            let sol = solve_underdetermined_mod_n(&a_rows, &rhs, n);
            let free_col = sol.free_col.expect("rank q in Panel 4");
            let q_eff = curve.add(
                qs[free_col],
                curve.neg(curve.scalar_mul(sol.k0[free_col], g)),
            );
            let (tbl, p0, a0, b0) = build_cold_rho_table(curve, q_eff, &mut rng_rho);
            let rho = pollard_rho_neg_w16_with_table(curve, q_eff, &tbl, p0, a0, b0, &mut rng_rho);

            let inv_v = mod_inv(sol.null_vec[free_col], n).expect("v_{i*} != 0");
            let t_rec = mod_mul(rho.k_rec, inv_v, n);
            let mut keys_ok = 0usize;
            for i in 0..=q {
                let ki_rec = mod_add(sol.k0[i], mod_mul(t_rec, sol.null_vec[i], n), n);
                if ki_rec == k_true[i] && curve.scalar_mul(ki_rec, g) == qs[i] {
                    keys_ok += 1;
                }
            }
            let all_ok = rho.verified && keys_ok == q + 1;
            if all_ok {
                omdl_verified_instances += 1;
            }
            omdl_verified_keys += keys_ok;
            omdl_total_keys += q + 1;

            omdl_runs.push(RhoArmRun {
                bits: curve.bits,
                order: n,
                verified: all_ok,
                group_ops: rho.group_ops,
                restarts: rho.restarts,
                elim_fops: sol.field_ops,
                norm_ops: (rho.group_ops as f64) / sqrt_n,
            });
        }
    }

    // Arm 5: known_key_interp_probe (16-point x-coordinate Lagrange + OLS exact key recovery probe).
    let mut interp_curves_recovered = 0usize;
    let mut interp_trials_tested = 0usize;
    let mut interp_trials_recovered = 0usize;
    for curve in prime_curves {
        let n = curve.order;
        let p = curve.p;
        let g = curve.generator;
        let mut curve_hit = false;
        for _ in 0..seeds.rho_seeds_per_curve {
            interp_trials_tested += 1;
            let mut xs_u64 = Vec::with_capacity(16);
            let mut ks_u64 = Vec::with_capacity(16);
            let mut xs_f = Vec::with_capacity(16);
            let mut ks_f = Vec::with_capacity(16);
            while xs_u64.len() < 16 {
                let k = rng_interp.gen_nonzero(n);
                let Point::Aff(x, _) = curve.scalar_mul(k, g) else {
                    continue;
                };
                if xs_u64.contains(&x) {
                    continue;
                }
                xs_u64.push(x);
                ks_u64.push(k);
                xs_f.push((x as f64) / (p as f64));
                ks_f.push((k as f64) / (n as f64));
            }
            let k17 = rng_interp.gen_nonzero(n);
            let q17 = curve.scalar_mul(k17, g);
            let Point::Aff(x17, _) = q17 else {
                unreachable!();
            };

            let mut cands = Vec::new();
            if let Some(lag) = lagrange_eval_mod_p(&xs_u64, &ks_u64, x17, p) {
                cands.push(lag % n);
            }
            let real_preds = evaluate_4_predictors(&xs_f, &ks_f, (x17 as f64) / (p as f64));
            for pr in real_preds {
                let k_est = (pr.clamp(0.0, 1.0) * (n as f64)).round() as u64;
                cands.push(k_est % n);
            }
            let hit = cands
                .into_iter()
                .any(|kc| kc != 0 && curve.scalar_mul(kc, g) == q17);
            if hit {
                interp_trials_recovered += 1;
                curve_hit = true;
            }
        }
        if curve_hit {
            interp_curves_recovered += 1;
        }
    }

    let q0_norms: Vec<f64> = panel3.rho_q0_runs.iter().map(|r| r.norm_ops).collect();
    let omdl_norms: Vec<f64> = omdl_runs.iter().map(|r| r.norm_ops).collect();
    let (omdl_mean_norm_ops, _) = mean_std(&omdl_norms);
    let omdl_median_norm_ops = median(&omdl_norms);
    let omdl_mean_elim_fops =
        omdl_runs.iter().map(|r| r.elim_fops as f64).sum::<f64>() / (omdl_runs.len() as f64);
    let omdl_xs: Vec<f64> = omdl_runs.iter().map(|r| (r.order as f64).ln()).collect();
    let omdl_ys: Vec<f64> = omdl_runs.iter().map(|r| (r.group_ops as f64).ln()).collect();

    Panel4Report {
        omdl_q16_runs: omdl_runs,
        omdl_q16_verified_instances: omdl_verified_instances,
        omdl_q16_verified_keys: omdl_verified_keys,
        omdl_q16_total_keys: omdl_total_keys,
        omdl_q16_mean_norm_ops: omdl_mean_norm_ops,
        omdl_q16_median_norm_ops: omdl_median_norm_ops,
        omdl_q16_mean_elim_fops: omdl_mean_elim_fops,
        omdl_q16_ratio_vs_q0: omdl_mean_norm_ops / panel3.q0_mean_norm_ops,
        omdl_q16_welch_z_vs_q0: welch_z(&omdl_norms, &q0_norms),
        omdl_q16_ols: ols_fit(&omdl_xs, &omdl_ys),
        interp_curves_tested: prime_curves.len(),
        interp_curves_recovered,
        interp_trials_tested,
        interp_trials_recovered,
    }
}
