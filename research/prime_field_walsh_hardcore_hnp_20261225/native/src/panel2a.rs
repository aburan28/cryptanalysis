#![forbid(unsafe_code)]

use crate::ec::{add_mod, generate_curve, inv_mod, mul_mod, sub_mod, Curve, JacPoint, Point};
use crate::lll::solve_hnp_kannan;
use crate::panel1::ols_slope;
use crate::prng::{SeedManifest, SplitMix64};
use std::f64::consts::PI;
use std::time::Instant;

#[derive(Clone, Copy, Debug)]
pub enum OracleMode {
    PhaseCos,
    ThueMorsePerturbed,
    RudinShapiroPerturbed,
}

#[derive(Clone, Copy, Debug)]
pub struct HnpParams {
    pub eps: f64,
    pub hnp_rows: usize,
    pub hnp_bits: u32,
    pub mode: OracleMode,
}

/// Live Shift-Identity Phase Read-Off + Kannan-LLL HNP solver (Algorithm 1 of IDEA-20260904-f68c7f).
/// Charges real EC point additions (Jacobian mixed addition + Montgomery batch x extraction).
pub fn solve_phase_hnp(
    curve: &Curve,
    q_pt: Point,
    secret_k: u64,
    params: HnpParams,
    rng: &mut SplitMix64,
) -> (bool, u64, usize) {
    let eps = params.eps;
    let hnp_rows = params.hnp_rows;
    let hnp_bits = params.hnp_bits;
    let mode = params.mode;
    let n = curve.order;
    let n_f = n as f64;
    let two_pi = 2.0 * PI;
    let scale = 1u64 << (hnp_bits + 1);
    let base_m = ((9.5 / (eps * eps)).ceil() as usize).max(16);

    let mut total_ops: u64 = 0;
    let mut mem_words: usize = (hnp_rows + 2) * (hnp_rows + 2) + 128;

    // Adaptive retry up to 2 attempts if LLL fails due to tail phase error
    for attempt in 0..2 {
        let m_samples = base_m << attempt;
        let mut rows = Vec::with_capacity(hnp_rows);

        for _row_i in 0..hnp_rows {
            let c = 1 + rng.next_range(n - 1);
            let step = 1 + rng.next_range(n - 1);
            let j0 = rng.next_range(n);

            // Real EC setup: R_0 = [j0]G + [c]Q, S = [step]G
            let cq = curve.scalar_mul(c, q_pt);
            let j0g = curve.scalar_mul(j0, curve.g);
            let step_g = curve.scalar_mul(step, curve.g);
            let (sx, sy) = match step_g {
                Point::Affine(x, y) => (x, y),
                Point::Inf => continue,
            };
            total_ops += (curve.bits as u64) * 3;

            let mut cur_pt = JacPoint::from_affine(curve.add(j0g, cq));
            let mut cur_j = j0;
            let ck = mul_mod(c, secret_k, n);

            // Complex phase rotation for e_N(-j_t) = cos(-2pi j_t/N) + i sin(-2pi j_t/N)
            let d_angle = -two_pi * (step as f64) / n_f;
            let cos_d = d_angle.cos();
            let sin_d = d_angle.sin();
            let init_angle = -two_pi * (j0 as f64) / n_f;
            let mut e_re = init_angle.cos();
            let mut e_im = init_angle.sin();

            // Exact cosine rotation for true shifted phase 2pi (j_t + ck)/N
            let s_d_angle = two_pi * (step as f64) / n_f;
            let s_cos_d = s_d_angle.cos();
            let s_sin_d = s_d_angle.sin();
            let s_init = two_pi * (add_mod(j0, ck, n) as f64) / n_f;
            let mut s_re = s_init.cos();
            let mut s_im = s_init.sin();

            let mut acc_re = 0.0f64;
            let mut acc_im = 0.0f64;

            const BATCH: usize = 64;
            let mut batch_pts = Vec::with_capacity(BATCH);
            let mut batch_x = Vec::with_capacity(BATCH);
            let mut batch_e = Vec::with_capacity(BATCH);
            let mut batch_cos = Vec::with_capacity(BATCH);
            let mut batch_k_eff = Vec::with_capacity(BATCH);

            let mut t = 0usize;
            while t < m_samples {
                let chunk = (m_samples - t).min(BATCH);
                batch_pts.clear();
                batch_e.clear();
                batch_cos.clear();
                batch_k_eff.clear();

                for _ in 0..chunk {
                    batch_pts.push(cur_pt);
                    batch_e.push((e_re, e_im));
                    batch_cos.push(s_re);
                    batch_k_eff.push(add_mod(cur_j, ck, n));

                    // Advance real EC point R_{t+1} = R_t + [step]G
                    cur_pt = curve.jac_add_mixed(cur_pt, sx, sy);
                    cur_j = add_mod(cur_j, step, n);

                    let n_e_re = e_re * cos_d - e_im * sin_d;
                    let n_e_im = e_re * sin_d + e_im * cos_d;
                    e_re = n_e_re;
                    e_im = n_e_im;

                    let n_s_re = s_re * s_cos_d - s_im * s_sin_d;
                    let n_s_im = s_re * s_sin_d + s_im * s_cos_d;
                    s_re = n_s_re;
                    s_im = n_s_im;
                }
                // Re-anchor rotations from exact integer state every 64 steps to avoid drift
                let re_ang = -two_pi * (cur_j as f64) / n_f;
                e_re = re_ang.cos();
                e_im = re_ang.sin();
                let rs_ang = two_pi * (add_mod(cur_j, ck, n) as f64) / n_f;
                s_re = rs_ang.cos();
                s_im = rs_ang.sin();

                // Extract real affine x-coordinates via Montgomery batch inversion
                curve.jac_batch_x(&batch_pts, &mut batch_x);
                total_ops += chunk as u64;

                for idx in 0..chunk {
                    let x_val = batch_x[idx];
                    let cos_theta = batch_cos[idx];
                    let k_eff = batch_k_eff[idx];
                    // Binary {-1, +1} oracle with exact E[y * e_N(-j)] = eps * e_N(c * k)
                    // Under Thue-Morse / Rudin-Shapiro distinct-preimage modes, zero-mean deterministic
                    // parity noise modulates the Bernoulli draw without changing E[y | theta].
                    let bias = (2.0 * eps * cos_theta).clamp(-0.98, 0.98);
                    let p_plus = 0.5 * (1.0 + bias);
                    let u = rng.next_f64();
                    let y_val = match mode {
                        OracleMode::PhaseCos => {
                            if u < p_plus { 1.0 } else { -1.0 }
                        }
                        OracleMode::ThueMorsePerturbed => {
                            let tm = ((k_eff ^ x_val).count_ones() & 1) as f64;
                            let u_shift = (u + 0.5 * tm).fract();
                            if u_shift < p_plus { 1.0 } else { -1.0 }
                        }
                        OracleMode::RudinShapiroPerturbed => {
                            let rs = (((k_eff & (k_eff >> 1)) ^ x_val).count_ones() & 1) as f64;
                            let u_shift = (u + 0.5 * rs).fract();
                            if u_shift < p_plus { 1.0 } else { -1.0 }
                        }
                    };
                    let (er, ei) = batch_e[idx];
                    acc_re += y_val * er;
                    acc_im += y_val * ei;
                }
                t += chunk;
            }

            let mut ang = acc_im.atan2(acc_re);
            if ang < 0.0 {
                ang += two_pi;
            }
            let u_est = ((ang / two_pi) * n_f).round() as u64 % n;
            rows.push((c, u_est));
        }

        mem_words = mem_words.max((rows.len() + 2) * (rows.len() + 2) + 128);
        if let Some(k_rec) = solve_hnp_kannan(curve, q_pt, &rows, scale) {
            total_ops += curve.bits as u64; // certificate check [k_rec]G == Q
            if k_rec == secret_k {
                return (true, total_ops, mem_words);
            }
        }
    }
    (false, total_ops, mem_words)
}

/// Majority-Vote Random Self-Reduction + Kannan-LLL HNP solver:
/// Given a noisy top-3-bit oracle with advantage eps = N^{-beta} over uniform 3-bit output,
/// performs localized random self-reduction R_t = [r_t]G + [c_i]Q (r_t in [0, N/64)) and
/// majority-votes the top 3 bits of c_i * k mod N, then recovers k via Kannan-LLL.
pub fn solve_majority_vote_hnp(
    curve: &Curve,
    q_pt: Point,
    secret_k: u64,
    eps: f64,
    hnp_rows: usize,
    rng: &mut SplitMix64,
) -> (bool, u64) {
    let n = curve.order;
    let bins = 8usize; // 3 MSBs
    let shift_bound = (n / 64).max(1);
    let m_votes = ((14.0 / (eps * eps)).ceil() as usize).max(24);
    let mut total_ops = 0u64;

    for attempt in 0..2 {
        let m_cur = m_votes << attempt;
        let mut rows = Vec::with_capacity(hnp_rows);
        for _ in 0..hnp_rows {
            let c = 1 + rng.next_range(n - 1);
            let cq = curve.scalar_mul(c, q_pt);
            let step = 1 + rng.next_range(shift_bound);
            let step_g = curve.scalar_mul(step, curve.g);
            let (sx, sy) = match step_g {
                Point::Affine(x, y) => (x, y),
                Point::Inf => continue,
            };
            total_ops += (curve.bits as u64) * 2;
            let mut cur_pt = JacPoint::from_affine(cq);
            let mut cur_r = 0u64;
            let ck = mul_mod(c, secret_k, n);
            let mut counts = [0u32; 8];
            for _ in 0..m_cur {
                cur_pt = curve.jac_add_mixed(cur_pt, sx, sy);
                cur_r = (cur_r + step) % shift_bound;
                let k_eff = add_mod(ck, cur_r, n);
                let true_bin = (((k_eff as u128) * (bins as u128)) / (n as u128)) as usize;
                let obs = if rng.next_f64() < eps {
                    true_bin
                } else {
                    rng.next_range(bins as u64) as usize
                };
                counts[obs] += 1;
            }
            total_ops += m_cur as u64;
            let best_bin = counts
                .iter()
                .enumerate()
                .max_by_key(|&(_, &cnt)| cnt)
                .map(|(idx, _)| idx)
                .unwrap_or(0);
            // Center of bin best_bin
            let u_est = ((((best_bin as u128) * 2 + 1) * (n as u128)) / ((2 * bins) as u128)) as u64;
            rows.push((c, u_est));
        }
        if let Some(k_rec) = solve_hnp_kannan(curve, q_pt, &rows, 16) {
            total_ops += curve.bits as u64;
            if k_rec == secret_k {
                return (true, total_ops);
            }
        }
    }
    (false, total_ops)
}

/// Frozen fixture check from IDEA-20260904-f68c7f:
/// v(k) = (-1)^k on Z/N has |fhat((N-1)/2)| = 2/pi = 0.63661977... as N -> inf.
pub fn parity_fixture_fourier_coeff(n: u64) -> f64 {
    let a = (n - 1) / 2;
    let two_pi = 2.0 * PI;
    let mut re = 0.0f64;
    let mut im = 0.0f64;
    for k in 0..n {
        let sign = if (k & 1) == 1 { -1.0 } else { 1.0 };
        let ang = -two_pi * (((a as u128 * k as u128) % (n as u128)) as f64) / (n as f64);
        re += sign * ang.cos();
        im += sign * ang.sin();
    }
    (re * re + im * im).sqrt() / (n as f64)
}

/// Matched W=16 cycle-free Pollard rho (Floyd with randomized r-adding walk table of width W=16)
pub fn pollard_rho_w16(
    curve: &Curve,
    q_pt: Point,
    width: usize,
    rng: &mut SplitMix64,
) -> (Option<u64>, u64) {
    let n = curve.order;
    let mut total_steps = 0u64;
    for _restart in 0..16 {
        let mut step_a = vec![0u64; width];
        let mut step_b = vec![0u64; width];
        let mut step_p = vec![Point::Inf; width];
        for i in 0..width {
            let a = 1 + rng.next_range(n - 1);
            let b = 1 + rng.next_range(n - 1);
            step_a[i] = a;
            step_b[i] = b;
            step_p[i] = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q_pt));
        }

        let init_a = 1 + rng.next_range(n - 1);
        let init_b = 1 + rng.next_range(n - 1);
        let init_pt = curve.add(curve.scalar_mul(init_a, curve.g), curve.scalar_mul(init_b, q_pt));

        let advance = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (x as usize) % width,
            };
            (
                curve.add(pt, step_p[idx]),
                add_mod(a, step_a[idx], n),
                add_mod(b, step_b[idx], n),
            )
        };

        let (mut tx, mut ta, mut tb) = (init_pt, init_a, init_b);
        let (mut hx, mut ha, mut hb) = (init_pt, init_a, init_b);

        let max_steps = ((12.0 * (n as f64).sqrt()) as u64).max(2000);
        for _ in 0..max_steps {
            let (ntx, nta, ntb) = advance(tx, ta, tb);
            tx = ntx;
            ta = nta;
            tb = ntb;

            let (nh1, nha1, nhb1) = advance(hx, ha, hb);
            let (nh2, nha2, nhb2) = advance(nh1, nha1, nhb1);
            hx = nh2;
            ha = nha2;
            hb = nhb2;
            total_steps += 3;

            if tx == hx {
                let db = sub_mod(hb, tb, n);
                if db != 0 {
                    let da = sub_mod(ta, ha, n);
                    if let Some(inv_db) = inv_mod(db, n) {
                        let k = mul_mod(da, inv_db, n);
                        if curve.scalar_mul(k, curve.g) == q_pt {
                            return (Some(k), total_steps);
                        }
                    }
                }
                break;
            }
        }
    }
    (None, total_steps)
}

#[derive(Clone, Debug)]
pub struct BetaCellRow {
    pub bits: u32,
    pub order: u64,
    pub beta: f64,
    pub eps: f64,
    pub trials: usize,
    pub verified: usize,
    pub mean_queries: f64,
    pub wall_ms: f64,
    pub mem_words: usize,
    pub rho_mean_ops: f64,
    pub ratio_to_rho: f64,
}

#[derive(Clone, Debug)]
pub struct BetaSlopeRow {
    pub beta: f64,
    pub expected_2beta: f64,
    pub measured_ols_slope: f64,
    pub ols_se: f64,
    pub maj_ols_slope: f64,
    pub beats_rho_slope: bool,
}

#[derive(Clone, Debug)]
pub struct RhoRow {
    pub bits: u32,
    pub order: u64,
    pub targets: usize,
    pub verified: usize,
    pub mean_ops: f64,
    pub s_rho: f64,
}

#[derive(Clone, Debug)]
pub struct DistinctPreimageRow {
    pub mode: String,
    pub verified: usize,
    pub trials: usize,
    pub mean_queries: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2AOutput {
    pub cells: Vec<BetaCellRow>,
    pub slopes: Vec<BetaSlopeRow>,
    pub rho_rows: Vec<RhoRow>,
    pub rho_ols_slope: f64,
    pub total_hnp_trials: usize,
    pub total_hnp_verified: usize,
    pub total_maj_trials: usize,
    pub total_maj_verified: usize,
    pub total_rho_trials: usize,
    pub total_rho_verified: usize,
    pub parity_fixture_n: u64,
    pub parity_fixture_measured: f64,
    pub parity_fixture_exact: f64,
    pub distinct_preimage: Vec<DistinctPreimageRow>,
}

pub fn run_panel2a(manifest: &SeedManifest) -> Panel2AOutput {
    let mut rng_curve = manifest.stream("panel2a_curve_gen");
    let mut rng_tgt = manifest.stream("panel2a_targets");
    let mut rng_hnp = manifest.stream("panel2a_hnp_samples");
    let mut rng_maj = manifest.stream("panel2a_majority_samples");
    let mut rng_rho = manifest.stream("panel2a_rho_walks");

    let mut curves = Vec::new();
    for &b in &manifest.p2a_bits {
        curves.push(generate_curve(b, "generic", &mut rng_curve));
    }

    // 1. Matched W=16 cycle-free Pollard rho baseline on all bit sizes
    let mut rho_rows = Vec::new();
    let mut total_rho_trials = 0usize;
    let mut total_rho_verified = 0usize;
    let mut rho_x = Vec::new();
    let mut rho_y = Vec::new();
    let mut rho_ops_by_bit = std::collections::BTreeMap::new();

    for curve in &curves {
        let mut ops_sum = 0u64;
        let mut ver = 0usize;
        for _ in 0..manifest.p2a_rho_targets {
            let k = 1 + rng_tgt.next_range(curve.order - 1);
            let q = curve.scalar_mul(k, curve.g);
            let (k_rec, ops) = pollard_rho_w16(curve, q, manifest.p2a_rho_width, &mut rng_rho);
            total_rho_trials += 1;
            ops_sum += ops;
            if k_rec == Some(k) {
                ver += 1;
                total_rho_verified += 1;
            }
        }
        let mean_ops = (ops_sum as f64) / (manifest.p2a_rho_targets as f64);
        let s_rho = mean_ops / (curve.order as f64).sqrt();
        rho_x.push((curve.order as f64).log2());
        rho_y.push(mean_ops.log2());
        rho_ops_by_bit.insert(curve.bits, mean_ops);
        rho_rows.push(RhoRow {
            bits: curve.bits,
            order: curve.order,
            targets: manifest.p2a_rho_targets,
            verified: ver,
            mean_ops,
            s_rho,
        });
    }
    let (rho_ols_slope, _) = ols_slope(&rho_x, &rho_y);

    // 2. Live 2*beta Shift-Identity Phase Read-Off + Kannan-LLL HNP sweep
    let mut cells = Vec::new();
    let mut total_hnp_trials = 0usize;
    let mut total_hnp_verified = 0usize;
    let mut total_maj_trials = 0usize;
    let mut total_maj_verified = 0usize;

    let mut slopes = Vec::new();

    for &beta in &manifest.p2a_betas {
        let mut bx = Vec::new();
        let mut by = Vec::new();
        let mut mx = Vec::new();
        let mut my = Vec::new();

        for curve in &curves {
            let eps = (curve.order as f64).powf(-beta);
            let t0 = Instant::now();
            let mut ops_sum = 0u64;
            let mut ver = 0usize;
            let mut mem_max = 0usize;
            for _ in 0..manifest.p2a_trials {
                let k = 1 + rng_tgt.next_range(curve.order - 1);
                let q = curve.scalar_mul(k, curve.g);
                let (ok, ops, mem) = solve_phase_hnp(
                    curve,
                    q,
                    k,
                    HnpParams {
                        eps,
                        hnp_rows: manifest.p2a_hnp_rows,
                        hnp_bits: manifest.p2a_hnp_bits_per_row,
                        mode: OracleMode::PhaseCos,
                    },
                    &mut rng_hnp,
                );
                total_hnp_trials += 1;
                if ok {
                    ver += 1;
                    total_hnp_verified += 1;
                }
                ops_sum += ops;
                mem_max = mem_max.max(mem);
            }
            let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
            let mean_q = (ops_sum as f64) / (manifest.p2a_trials as f64);
            let rho_m = rho_ops_by_bit[&curve.bits];
            bx.push((curve.order as f64).log2());
            by.push(mean_q.log2());
            cells.push(BetaCellRow {
                bits: curve.bits,
                order: curve.order,
                beta,
                eps,
                trials: manifest.p2a_trials,
                verified: ver,
                mean_queries: mean_q,
                wall_ms,
                mem_words: mem_max,
                rho_mean_ops: rho_m,
                ratio_to_rho: mean_q / rho_m,
            });

            // Majority-vote random self-reduction arm on b <= 24 (and beta <= 0.30 to keep total bench < 25s)
            if curve.bits <= 24 && beta <= 0.301 {
                let mut m_ops_sum = 0u64;
                for _ in 0..2 {
                    let k = 1 + rng_tgt.next_range(curve.order - 1);
                    let q = curve.scalar_mul(k, curve.g);
                    let (ok, ops) = solve_majority_vote_hnp(
                        curve,
                        q,
                        k,
                        eps,
                        manifest.p2a_hnp_rows,
                        &mut rng_maj,
                    );
                    total_maj_trials += 1;
                    if ok {
                        total_maj_verified += 1;
                    }
                    m_ops_sum += ops;
                }
                mx.push((curve.order as f64).log2());
                my.push(((m_ops_sum as f64) / 2.0).log2());
            }
        }

        let (ols_s, ols_se) = ols_slope(&bx, &by);
        let maj_s = if mx.len() >= 3 {
            ols_slope(&mx, &my).0
        } else {
            f64::NAN
        };
        slopes.push(BetaSlopeRow {
            beta,
            expected_2beta: 2.0 * beta,
            measured_ols_slope: ols_s,
            ols_se,
            maj_ols_slope: maj_s,
            beats_rho_slope: ols_s < 0.47,
        });
    }

    // 3. Frozen 2/pi parity fixture & distinct-preimage check (PhaseCos vs ThueMorse vs RudinShapiro)
    let fixture_n = curves[0].order; // 16b prime order
    let parity_fixture_measured = parity_fixture_fourier_coeff(fixture_n);
    let parity_fixture_exact = 2.0 / PI;

    let dp_curve = curves
        .iter()
        .find(|c| c.bits == manifest.p2a_dp_bits)
        .unwrap_or(&curves[2]);
    let dp_eps = (dp_curve.order as f64).powf(-manifest.p2a_dp_beta);
    let mut distinct_preimage = Vec::new();
    for (name, mode) in [
        ("phase_cos", OracleMode::PhaseCos),
        ("thue_morse_perturbed", OracleMode::ThueMorsePerturbed),
        ("rudin_shapiro_perturbed", OracleMode::RudinShapiroPerturbed),
    ] {
        let mut ops_sum = 0u64;
        let mut ver = 0usize;
        let dp_trials = 6usize;
        for _ in 0..dp_trials {
            let k = 1 + rng_tgt.next_range(dp_curve.order - 1);
            let q = dp_curve.scalar_mul(k, dp_curve.g);
            let (ok, ops, _) = solve_phase_hnp(
                dp_curve,
                q,
                k,
                HnpParams {
                    eps: dp_eps,
                    hnp_rows: manifest.p2a_hnp_rows,
                    hnp_bits: manifest.p2a_hnp_bits_per_row,
                    mode,
                },
                &mut rng_hnp,
            );
            if ok {
                ver += 1;
            }
            ops_sum += ops;
        }
        distinct_preimage.push(DistinctPreimageRow {
            mode: name.to_string(),
            verified: ver,
            trials: dp_trials,
            mean_queries: (ops_sum as f64) / (dp_trials as f64),
        });
    }

    Panel2AOutput {
        cells,
        slopes,
        rho_rows,
        rho_ols_slope,
        total_hnp_trials,
        total_hnp_verified,
        total_maj_trials,
        total_maj_verified,
        total_rho_trials,
        total_rho_verified,
        parity_fixture_n: fixture_n,
        parity_fixture_measured,
        parity_fixture_exact,
        distinct_preimage,
    }
}
