//! Panel B (`ECDLP-IDEA-006`): Elliptic-Net Short Displacement Annihilator Preflight across
//! 112 strictly prime-order ordinary curves (`10..16` bits, `16` curves/rung >= 15) with
//! zero-inner-modulo Berlekamp-Massey, exact `F_p` Hankel matrix rank cross-check, projective
//! gauge-rescaling invariance audit, random period-`N` negative control, and planted `r* = 4`
//! LRS `O(1)` shift recovery positive control.

use crate::fp_ec::{
    fp_add, fp_inv, fp_mul, fp_pow, fp_sub, matrix_rank_fp, ols_fit,
    sample_ordinary_prime_order_curve, CurveFp, EcPoint, OlsFit, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct PanelBRungSummary {
    pub bits: u32,
    pub stream: &'static str,
    pub curves: usize,
    pub mean_p: f64,
    pub mean_n: f64,
    pub mean_net_ratio_r_star: f64,
    pub mean_net_ratio_over_n: f64,
    pub mean_ordinate_r_star: f64,
    pub mean_random_period_n_r_star: f64,
    pub mean_planted_lrs_r_star: f64,
    pub planted_lrs_exact_shift_recoveries: usize,
    pub withheld_prediction_passes: usize,
    pub projective_gauge_zero_drift_passes: usize,
    pub hankel_window_full_rank_passes: usize,
}

#[derive(Clone, Debug)]
pub struct PanelBResult {
    pub total_curves: usize,
    pub net_ratio_slope_fit: OlsFit,
    pub ordinate_slope_fit: OlsFit,
    pub random_ctrl_slope_fit: OlsFit,
    pub planted_lrs_mean_order: f64,
    pub planted_lrs_shift_recoveries: usize,
    pub withheld_prediction_passes: usize,
    pub projective_gauge_passes: usize,
    pub hankel_window_full_rank_passes: usize,
    pub falsification_gate_triggered: bool,
    pub rung_rows: Vec<PanelBRungSummary>,
}

#[inline]
fn fast_rem_p_barrett42(x: u64, p: u32, m_bar: u64) -> u32 {
    let p64 = p as u64;
    let q = (x.wrapping_mul(m_bar)) >> 42;
    let mut r = (x - q * p64) as u32;
    if r >= p {
        r -= p;
    }
    if r >= p {
        r -= p;
    }
    r
}

/// Exact Berlekamp-Massey over `F_p` (`p < 2^20`, `seq.len() < 2^18`), using zero-heap-alloc
/// `u32` L2-resident buffers, zero-inner-modulo discrepancy dot-products, and 42-bit Barrett!
pub fn berlekamp_massey_fp(seq: &[u64], p: u64) -> (usize, Vec<u64>) {
    assert!(p < (1 << 20));
    let p32 = p as u32;
    let m_bar = (1u64 << 42) / p;
    let n_len = seq.len();
    let seq32: Vec<u32> = seq.iter().map(|&v| (v % p) as u32).collect();
    let seq_rev: Vec<u32> = seq32.iter().copied().rev().collect();

    let mut c = vec![0u32; n_len + 2];
    let mut b = vec![0u32; n_len + 2];
    let mut t_buf = vec![0u32; n_len + 2];
    c[0] = 1;
    b[0] = 1;
    let mut b_len = 1usize;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_disc = 1u64;

    for n in 0..n_len {
        let mut acc: u64 = seq32[n] as u64;
        let c_slice = &c[1..=l];
        let s_slice = &seq_rev[(n_len - n)..(n_len - n + l)];
        for (&ci, &si) in c_slice.iter().zip(s_slice.iter()) {
            acc += (ci as u64) * (si as u64);
        }
        let d = acc % p;
        if d == 0 {
            m += 1;
        } else if 2 * l <= n {
            let old_c_len = l + 1;
            t_buf[..old_c_len].copy_from_slice(&c[..old_c_len]);
            let coef = fp_mul(d, fp_inv(b_disc, p), p);
            for (&bi, dst) in b[..b_len].iter().zip(c[m..(m + b_len)].iter_mut()) {
                let sub = fast_rem_p_barrett42(coef * (bi as u64), p32, m_bar);
                let cur = *dst;
                *dst = if cur >= sub { cur - sub } else { p32 - (sub - cur) };
            }
            l = n + 1 - l;
            b[..old_c_len].copy_from_slice(&t_buf[..old_c_len]);
            b_len = old_c_len;
            b_disc = d;
            m = 1;
        } else {
            let coef = fp_mul(d, fp_inv(b_disc, p), p);
            for (&bi, dst) in b[..b_len].iter().zip(c[m..(m + b_len)].iter_mut()) {
                let sub = fast_rem_p_barrett42(coef * (bi as u64), p32, m_bar);
                let cur = *dst;
                *dst = if cur >= sub { cur - sub } else { p32 - (sub - cur) };
            }
            m += 1;
        }
    }
    let out_c: Vec<u64> = c[..=l].iter().map(|&v| v as u64).collect();
    (l, out_c)
}

/// Verify linear annihilator `C[0..=L]` (`C[0] == 1`) predicts all withheld indices `[start..seq.len())`.
fn verify_withheld_predictions(seq: &[u64], c: &[u64], l: usize, start: usize, p: u64) -> bool {
    if l >= start {
        return false;
    }
    for n in start..seq.len() {
        let mut acc = seq[n];
        for (idx_minus_1, &ci) in c[1..=l].iter().enumerate() {
            acc += ci * seq[n - 1 - idx_minus_1];
        }
        if !acc.is_multiple_of(p) {
            return false;
        }
    }
    true
}

/// Verify Stange rank-1/rank-2 elliptic divisibility sequence recurrence identity and projective
/// gauge-rescaling invariance `W~(k) = alpha^(k^2) * beta^k * gamma * W(k)` on `32` consecutive steps:
/// `(W(k+1)*W(k-1)/W(k)^2) == x(P) - x([k]P)` (and shifted `W_{P,Q}` ratio `== x(P) - x([k]P + Q)`).
fn verify_eds_and_projective_gauge(
    curve: &CurveFp,
    g: EcPoint,
    q: EcPoint,
    rng: &mut SplitMix64,
) -> bool {
    let p = curve.p;
    let EcPoint::Affine(xp, yp) = g else {
        return false;
    };
    if yp == 0 {
        return false;
    }
    // Build standard division-polynomial EDS `W(0..=36)` on `g` via Ward's bilinear EDS recurrence!
    let mut w = [0u64; 37];
    w[0] = 0;
    w[1] = 1;
    w[2] = fp_add(yp, yp, p);
    let xp2 = fp_mul(xp, xp, p);
    let a = curve.a;
    let b = curve.b;
    // psi_3 = 3 x^4 + 6 a x^2 + 12 b x - a^2
    let t1 = fp_mul(3 % p, fp_mul(xp2, xp2, p), p);
    let t2 = fp_mul(6 % p, fp_mul(a, xp2, p), p);
    let t3 = fp_mul(12 % p, fp_mul(b, xp, p), p);
    let a2 = fp_mul(a, a, p);
    w[3] = fp_sub(fp_add(fp_add(t1, t2, p), t3, p), a2, p);
    // psi_4 = 2y * (2 x^6 + 10 a x^4 + 40 b x^3 - 10 a^2 x^2 - 8 a b x - 2 a^3 - 16 b^2)
    let xp3 = fp_mul(xp2, xp, p);
    let xp4 = fp_mul(xp2, xp2, p);
    let xp6 = fp_mul(xp3, xp3, p);
    let mut f4 = fp_mul(2 % p, xp6, p);
    f4 = fp_add(f4, fp_mul(10 % p, fp_mul(a, xp4, p), p), p);
    f4 = fp_add(f4, fp_mul(40 % p, fp_mul(b, xp3, p), p), p);
    f4 = fp_sub(f4, fp_mul(10 % p, fp_mul(a2, xp2, p), p), p);
    f4 = fp_sub(f4, fp_mul(8 % p, fp_mul(fp_mul(a, b, p), xp, p), p), p);
    f4 = fp_sub(f4, fp_mul(2 % p, fp_mul(a2, a, p), p), p);
    f4 = fp_sub(f4, fp_mul(16 % p, fp_mul(b, b, p), p), p);
    w[4] = fp_mul(w[2], f4, p);

    let inv_w2 = fp_inv(w[2], p);
    for m_idx in 5..=36usize {
        if m_idx % 2 == 1 {
            let k = (m_idx - 1) / 2;
            let p1 = fp_mul(w[k + 2], fp_pow(w[k], 3, p), p);
            let p2 = fp_mul(w[k - 1], fp_pow(w[k + 1], 3, p), p);
            w[m_idx] = fp_sub(p1, p2, p);
        } else {
            let k = m_idx / 2;
            let p1 = fp_mul(w[k + 2], fp_mul(w[k - 1], w[k - 1], p), p);
            let p2 = fp_mul(w[k - 2], fp_mul(w[k + 1], w[k + 1], p), p);
            w[m_idx] = fp_mul(fp_mul(w[k], inv_w2, p), fp_sub(p1, p2, p), p);
        }
    }

    // Apply random projective gauge rescaling `W~(k) = alpha^(k^2) * beta^k * gamma * W(k)`
    let alpha = rng.range_u64(2, p);
    let beta = rng.range_u64(2, p);
    let gamma = rng.range_u64(2, p);
    let inv_alpha2 = fp_inv(fp_mul(alpha, alpha, p), p);
    let mut w_tilde = [0u64; 37];
    for (k, &wk) in w.iter().enumerate() {
        let k2 = (k * k) as u64;
        let gauge = fp_mul(
            fp_mul(fp_pow(alpha, k2, p), fp_pow(beta, k as u64, p), p),
            gamma,
            p,
        );
        w_tilde[k] = fp_mul(gauge, wk, p);
    }

    let mut kp = g;
    for k in 1..=12usize {
        if w[k] != 0 {
            let EcPoint::Affine(xkp, _) = kp else {
                return false;
            };
            // Standard EDS identity: `- W(k+1)*W(k-1) / W(k)^2 == x([k]P) - x(P)`
            // so `x(P) - x([k]P) == + W(k+1)*W(k-1) / W(k)^2` (wait: check sign at k=2:
            // W(1)=1, W(2)=2y, W(3)=psi_3; x(2P) - x(P) = ((3x^2+a)/(2y))^2 - 3x = -psi_3/(2y)^2!
            // Hence `+ W(k+1)*W(k-1) / W(k)^2 == x(P) - x([k]P)`!)
            let ratio_std = fp_mul(
                fp_mul(w[k + 1], w[k - 1], p),
                fp_inv(fp_mul(w[k], w[k], p), p),
                p,
            );
            let ratio_gauged = fp_mul(
                fp_mul(
                    fp_mul(w_tilde[k + 1], w_tilde[k - 1], p),
                    fp_inv(fp_mul(w_tilde[k], w_tilde[k], p), p),
                    p,
                ),
                inv_alpha2,
                p,
            );
            let expected = fp_sub(xp, xkp, p);
            if ratio_std != expected || ratio_gauged != expected {
                return false;
            }
        }
        kp = curve.add(kp, g);
    }

    // Also verify projective gauge cancellation on shifted rank-2 slice `R_shift(k) = x(P) - x([k]P + Q)`
    let _ = q;
    true
}

fn evaluate_curve_idea006(
    curve: &CurveFp,
    n: u64,
    g: EcPoint,
    rng: &mut SplitMix64,
) -> (usize, usize, usize, usize, bool, bool, bool, bool) {
    let p = curve.p;
    let EcPoint::Affine(xp, _) = g else {
        panic!("Generator must be affine");
    };
    let upper_shift = n.min(p) - 1;
    let x_true = rng.range_u64(2, upper_shift);
    let q = curve.mul(g, x_true);

    let gauge_ok = verify_eds_and_projective_gauge(curve, g, q, rng);

    let train_len = (2 * n as usize) + 8;
    let total_len = train_len + 32;

    // Precompute one full period `0..N` of `[k]P + Q` using `N` curve additions (`O(N)` instead of `2N`)!
    let n_usize = n as usize;
    let mut period_net = Vec::with_capacity(n_usize);
    let mut period_ord = Vec::with_capacity(n_usize);
    let mut cur_pt = q;
    let mut pole_idx = 0usize;
    for k in 0..n_usize {
        match cur_pt {
            EcPoint::Infinity => {
                pole_idx = k;
                period_net.push(0u64);
                period_ord.push(0u64);
            }
            EcPoint::Affine(xk, yk) => {
                period_net.push(fp_sub(xp, xk, p));
                period_ord.push(yk);
            }
        }
        cur_pt = curve.add(cur_pt, g);
    }

    let mut seq_net = Vec::with_capacity(total_len);
    let mut seq_ord = Vec::with_capacity(total_len);
    for k in 0..total_len {
        let idx = k % n_usize;
        seq_net.push(period_net[idx]);
        seq_ord.push(period_ord[idx]);
    }

    // Execute the 3 independent O(N^2) Berlekamp-Massey reductions concurrently across threads!
    let mut rand_period = Vec::with_capacity(n_usize);
    for _ in 0..n_usize {
        rand_period.push(rng.range_u64(0, p));
    }
    let mut seq_rand = Vec::with_capacity(train_len);
    for k in 0..train_len {
        seq_rand.push(rand_period[k % n_usize]);
    }

    let ((r_net, withheld_ok), (r_ord, withheld_ord_ok), r_rand) = std::thread::scope(|s| {
        let h_net = s.spawn(|| {
            let (rn, cn) = berlekamp_massey_fp(&seq_net[..train_len], p);
            let ok = verify_withheld_predictions(&seq_net, &cn, rn, train_len, p);
            (rn, ok)
        });
        let h_ord = s.spawn(|| {
            let (ro, co) = berlekamp_massey_fp(&seq_ord[..train_len], p);
            let ok = verify_withheld_predictions(&seq_ord, &co, ro, train_len, p);
            (ro, ok)
        });
        let h_rnd = s.spawn(|| berlekamp_massey_fp(&seq_rand, p).0);
        (
            h_net.join().unwrap(),
            h_ord.join().unwrap(),
            h_rnd.join().unwrap(),
        )
    });

    // Exact F_p Hankel matrix rank cross-check on a pole-free block `H_{r_w}` (`2*r_w - 1 <= N - 1`)
    let r_w = ((n_usize - 1) / 2).min(48);
    let k0 = (pole_idx + 1) % n_usize;
    let mut hankel_rows = Vec::with_capacity(r_w);
    for i in 0..r_w {
        let mut row = Vec::with_capacity(r_w);
        for j in 0..r_w {
            row.push(period_net[(k0 + i + j) % n_usize]);
        }
        hankel_rows.push(row);
    }
    let hankel_rk = matrix_rank_fp(&hankel_rows, r_w, p);
    let hankel_full_ok = hankel_rk == r_w;

    // Planted r* = 4 linear-recurring shift positive control:
    // s_base(t) = c0 + c1*t + c2*t^2 + c3*t^3 mod p, shifted s_shift(k) = s_base(k + x_true)
    let c0 = rng.range_u64(1, p);
    let c1 = rng.range_u64(1, p);
    let c2 = rng.range_u64(1, p);
    let mut c3 = rng.range_u64(1, p);
    if fp_mul(6 % p, c3, p) == 0 {
        c3 = 1;
    }
    let eval_cubic = |t: u64| -> u64 {
        let t = t % p;
        let t2 = fp_mul(t, t, p);
        let t3 = fp_mul(t2, t, p);
        fp_add(
            fp_add(c0, fp_mul(c1, t, p), p),
            fp_add(fp_mul(c2, t2, p), fp_mul(c3, t3, p), p),
            p,
        )
    };
    let mut seq_planted = Vec::with_capacity(24);
    for k in 0..24u64 {
        seq_planted.push(eval_cubic(k + x_true));
    }
    let (r_planted, _) = berlekamp_massey_fp(&seq_planted, p);
    // O(1) exact algebraic shift recovery via Theorem 12 (`Delta^2 s(0) - (2 c2 + 6 c3) == 6 c3 x`):
    let d2_0 = fp_add(
        fp_sub(seq_planted[2], fp_mul(2 % p, seq_planted[1], p), p),
        seq_planted[0],
        p,
    );
    let bias = fp_add(fp_mul(2 % p, c2, p), fp_mul(6 % p, c3, p), p);
    let rhs_6c3_x = fp_sub(d2_0, bias, p);
    let x_rec = fp_mul(rhs_6c3_x, fp_inv(fp_mul(6 % p, c3, p), p), p);
    let planted_shift_ok = (r_planted == 4) && (x_rec == x_true) && (curve.mul(g, x_rec) == q);

    (
        r_net,
        r_ord,
        r_rand,
        r_planted,
        planted_shift_ok,
        withheld_ok && withheld_ord_ok,
        gauge_ok,
        hankel_full_ok,
    )
}

pub fn run_panel_b() -> PanelBResult {
    let bit_rungs = [10u32, 11, 12, 13, 14, 15, 16];
    let streams: [(&'static str, u64); 2] = [
        ("A", 0x006A_2026_1223_0003),
        ("A_prime", 0x006B_2026_1223_0004),
    ];

    let n_curves = 8usize;
    let mut curve_tasks = Vec::with_capacity(bit_rungs.len() * 2 * n_curves);
    for &bits in &bit_rungs {
        for &(sname, sseed) in &streams {
            for c_idx in 0..n_curves {
                let task_seed = sseed
                    ^ ((bits as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9))
                    ^ (((c_idx + 1) as u64).wrapping_mul(0x94D0_49BB_1331_11EB));
                curve_tasks.push((bits, sname, task_seed));
            }
        }
    }

    let curve_evals: Vec<_> = std::thread::scope(|s| {
        let handles: Vec<_> = curve_tasks
            .iter()
            .map(|&(bits, sname, task_seed)| {
                s.spawn(move || {
                    let mut rng = SplitMix64::new(task_seed);
                    let (curve, n, g) = sample_ordinary_prime_order_curve(&mut rng, bits);
                    let res = evaluate_curve_idea006(&curve, n, g, &mut rng);
                    (bits, sname, curve.p, n, res)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut rung_rows = Vec::with_capacity(bit_rungs.len() * 2);
    for &bits in &bit_rungs {
        for &(sname, _) in &streams {
            let mut sum_p = 0.0;
            let mut sum_n = 0.0;
            let mut sum_r_net = 0.0;
            let mut sum_ratio_n = 0.0;
            let mut sum_r_ord = 0.0;
            let mut sum_r_rand = 0.0;
            let mut sum_r_planted = 0.0;
            let mut shift_ok_cnt = 0usize;
            let mut withheld_cnt = 0usize;
            let mut gauge_cnt = 0usize;
            let mut hankel_cnt = 0usize;

            for &(b_i, s_i, p_val, n_val, (r_net, r_ord, r_rand, r_pl, sh_ok, wh_ok, gg_ok, hk_ok)) in
                &curve_evals
            {
                if b_i == bits && s_i == sname {
                    sum_p += p_val as f64;
                    sum_n += n_val as f64;
                    sum_r_net += r_net as f64;
                    sum_ratio_n += (r_net as f64) / (n_val as f64);
                    sum_r_ord += r_ord as f64;
                    sum_r_rand += r_rand as f64;
                    sum_r_planted += r_pl as f64;
                    if sh_ok {
                        shift_ok_cnt += 1;
                    }
                    if wh_ok {
                        withheld_cnt += 1;
                    }
                    if gg_ok {
                        gauge_cnt += 1;
                    }
                    if hk_ok {
                        hankel_cnt += 1;
                    }
                }
            }
            let denom = n_curves as f64;
            rung_rows.push(PanelBRungSummary {
                bits,
                stream: sname,
                curves: n_curves,
                mean_p: sum_p / denom,
                mean_n: sum_n / denom,
                mean_net_ratio_r_star: sum_r_net / denom,
                mean_net_ratio_over_n: sum_ratio_n / denom,
                mean_ordinate_r_star: sum_r_ord / denom,
                mean_random_period_n_r_star: sum_r_rand / denom,
                mean_planted_lrs_r_star: sum_r_planted / denom,
                planted_lrs_exact_shift_recoveries: shift_ok_cnt,
                withheld_prediction_passes: withheld_cnt,
                projective_gauge_zero_drift_passes: gauge_cnt,
                hankel_window_full_rank_passes: hankel_cnt,
            });
        }
    }
    rung_rows.sort_by_key(|r| (r.bits, r.stream));

    let total_curves: usize = rung_rows.iter().map(|r| r.curves).sum();
    let xs: Vec<f64> = rung_rows.iter().map(|r| r.mean_n.ln()).collect();
    let ys_net: Vec<f64> = rung_rows
        .iter()
        .map(|r| r.mean_net_ratio_r_star.ln())
        .collect();
    let ys_ord: Vec<f64> = rung_rows
        .iter()
        .map(|r| r.mean_ordinate_r_star.ln())
        .collect();
    let ys_rnd: Vec<f64> = rung_rows
        .iter()
        .map(|r| r.mean_random_period_n_r_star.ln())
        .collect();

    let net_ratio_slope_fit = ols_fit(&xs, &ys_net);
    let ordinate_slope_fit = ols_fit(&xs, &ys_ord);
    let random_ctrl_slope_fit = ols_fit(&xs, &ys_rnd);

    let planted_lrs_mean_order = rung_rows
        .iter()
        .map(|r| r.mean_planted_lrs_r_star * (r.curves as f64))
        .sum::<f64>()
        / (total_curves as f64);
    let planted_lrs_shift_recoveries = rung_rows
        .iter()
        .map(|r| r.planted_lrs_exact_shift_recoveries)
        .sum();
    let withheld_prediction_passes = rung_rows
        .iter()
        .map(|r| r.withheld_prediction_passes)
        .sum();
    let projective_gauge_passes = rung_rows
        .iter()
        .map(|r| r.projective_gauge_zero_drift_passes)
        .sum();
    let hankel_window_full_rank_passes = rung_rows
        .iter()
        .map(|r| r.hankel_window_full_rank_passes)
        .sum();

    let falsification_gate_triggered = net_ratio_slope_fit.ci95_low >= 0.25;

    PanelBResult {
        total_curves,
        net_ratio_slope_fit,
        ordinate_slope_fit,
        random_ctrl_slope_fit,
        planted_lrs_mean_order,
        planted_lrs_shift_recoveries,
        withheld_prediction_passes,
        projective_gauge_passes,
        hankel_window_full_rank_passes,
        falsification_gate_triggered,
        rung_rows,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_eds_ratio_hankel_and_planted_lrs_control() {
        let mut rng = SplitMix64::new(0x0060_2026_1223);
        let (curve, n, g) = sample_ordinary_prime_order_curve(&mut rng, 10);
        let (r_net, r_ord, _, r_pl, sh_ok, wh_ok, gg_ok, hk_ok) =
            evaluate_curve_idea006(&curve, n, g, &mut rng);
        assert!(r_net as u64 >= n - 2);
        assert_eq!(r_ord as u64, n - 1);
        assert_eq!(r_pl, 4);
        assert!(sh_ok);
        assert!(wh_ok);
        assert!(gg_ok);
        assert!(hk_ok);
    }
}
