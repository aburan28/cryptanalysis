use crate::fp_ec::{legendre_u32, Curve, MontField, MontPoint, OpCounter, SplitMix64};

pub const PANEL2_DEGREES: [usize; 6] = [1, 2, 3, 4, 6, 8];
pub const PANEL2_FAMILIES: [&str; 7] = [
    "single_leg_half",
    "single_leg_lsb",
    "single_thresh_lsb",
    "single_leg_qrk",
    "tuple4_leg_mean",
    "tuple4_leg_lsb",
    "tuple4_thresh_lsb",
];

#[derive(Clone, Debug)]
pub struct QueryBiasStat {
    pub bits: u32,
    pub stream: &'static str,
    pub curve_idx: usize,
    pub order: u32,
    pub degree: usize,
    pub family: &'static str,
    pub n_eff: usize,
    pub bias: f64,
    pub weil_floor: f64,
    pub weil_ratio: f64,
    pub z_score: f64,
}

#[derive(Clone, Debug)]
pub struct PosCtrlBiasRow {
    pub bits: u32,
    pub degree: usize,
    pub control_kind: &'static str,
    pub order: u32,
    pub n_eff: usize,
    pub bias: f64,
    pub weil_floor: f64,
    pub weil_ratio: f64,
    pub z_score: f64,
}

/// Deterministic non-degenerate single-point degree-D polynomial `F_D(x, y) = A(x) + y * B(x)`
/// where `deg A = D` and `deg B = D - 1` (coefficients in Montgomery form).
struct SinglePoly {
    deg: usize,
    a_coeffs: Vec<u32>, // length D + 1, a_coeffs[D] != 0
    b_coeffs: Vec<u32>, // length D,     b_coeffs[D-1] != 0
}

impl SinglePoly {
    fn sample(mf: &MontField, deg: usize, rng: &mut SplitMix64) -> Self {
        let mut a_coeffs = Vec::with_capacity(deg + 1);
        for _ in 0..=deg {
            a_coeffs.push(mf.to_mont(1 + rng.next_u32_range(mf.p - 1)));
        }
        let mut b_coeffs = Vec::with_capacity(deg);
        for _ in 0..deg {
            b_coeffs.push(mf.to_mont(1 + rng.next_u32_range(mf.p - 1)));
        }
        Self {
            deg,
            a_coeffs,
            b_coeffs,
        }
    }

    #[inline(always)]
    fn eval_mont(&self, mf: &MontField, xm: u32, ym: u32) -> u32 {
        let mut acc_a = self.a_coeffs[self.deg];
        for i in (0..self.deg).rev() {
            acc_a = mf.add(mf.mul(acc_a, xm), self.a_coeffs[i]);
        }
        let mut acc_b = self.b_coeffs[self.deg - 1];
        for i in (0..self.deg - 1).rev() {
            acc_b = mf.add(mf.mul(acc_b, xm), self.b_coeffs[i]);
        }
        mf.add(acc_a, mf.mul(ym, acc_b))
    }
}

/// Deterministic non-degenerate mixed multivariate degree-D polynomial across 4 adaptive tuple
/// points `R_i(k) = (a_i + b_i k)P` (`i = 0..4`), built from affine linear forms
/// `u_i = alpha_i * x_i + beta_i * y_i + gamma_i`.
struct Tuple4Poly {
    alpha: [u32; 4],
    beta: [u32; 4],
    gamma: [u32; 4],
    lam1: [u32; 6],
    lam2: [u32; 6],
    c0: [u32; 6],
}

impl Tuple4Poly {
    fn sample(mf: &MontField, rng: &mut SplitMix64) -> Self {
        let mut nz = || mf.to_mont(1 + rng.next_u32_range(mf.p - 1));
        let alpha = [nz(), nz(), nz(), nz()];
        let beta = [nz(), nz(), nz(), nz()];
        let gamma = [nz(), nz(), nz(), nz()];
        let lam1 = [nz(), nz(), nz(), nz(), nz(), nz()];
        let lam2 = [nz(), nz(), nz(), nz(), nz(), nz()];
        let c0 = [nz(), nz(), nz(), nz(), nz(), nz()];
        Self {
            alpha,
            beta,
            gamma,
            lam1,
            lam2,
            c0,
        }
    }

    /// Evaluate all 6 degrees `D in {1, 2, 3, 4, 6, 8}` simultaneously in Montgomery form.
    #[inline(always)]
    fn eval_all_degrees_mont(&self, mf: &MontField, xs: [u32; 4], ys: [u32; 4]) -> [u32; 6] {
        let mut u = [0u32; 4];
        for i in 0..4 {
            let t1 = mf.mul(self.alpha[i], xs[i]);
            let t2 = mf.mul(self.beta[i], ys[i]);
            u[i] = mf.add(mf.add(t1, t2), self.gamma[i]);
        }
        let u01 = mf.mul(u[0], u[1]);
        let u23 = mf.mul(u[2], u[3]);
        let u02 = mf.mul(u[0], u[2]);
        let u13 = mf.mul(u[1], u[3]);
        let u0_2 = mf.sqr(u[0]);
        let u1_2 = mf.sqr(u[1]);
        let u2_2 = mf.sqr(u[2]);
        let u3_2 = mf.sqr(u[3]);

        // D = 1: u0 + lam1*u1 + lam2*u2 + u3 + c0
        let d1 = mf.add(
            mf.add(u[0], mf.mul(self.lam1[0], u[1])),
            mf.add(mf.mul(self.lam2[0], u[2]), mf.add(u[3], self.c0[0])),
        );
        // D = 2: u0*u1 + u2*u3 + lam1*u0*u2 + lam2*u1*u3 + c0
        let d2 = mf.add(
            mf.add(u01, u23),
            mf.add(mf.mul(self.lam1[1], u02), mf.add(mf.mul(self.lam2[1], u13), self.c0[1])),
        );
        // D = 3: u0*u1*u2 + u1*u2*u3 + lam1*u0*u3^2 + lam2*u1^2*u2 + c0
        let d3 = mf.add(
            mf.add(mf.mul(u01, u[2]), mf.mul(u[1], u23)),
            mf.add(
                mf.mul(self.lam1[2], mf.mul(u[0], u3_2)),
                mf.add(mf.mul(self.lam2[2], mf.mul(u1_2, u[2])), self.c0[2]),
            ),
        );
        // D = 4: u0*u1*u2*u3 + lam1*u0^2*u2^2 + lam2*u1^2*u3^2 + c0
        let u0123 = mf.mul(u01, u23);
        let d4 = mf.add(
            u0123,
            mf.add(
                mf.mul(self.lam1[3], mf.mul(u0_2, u2_2)),
                mf.add(mf.mul(self.lam2[3], mf.mul(u1_2, u3_2)), self.c0[3]),
            ),
        );
        // D = 6: u0^2*u1^2*u2*u3 + lam1*u0*u1*u2^2*u3^2 + lam2*u0^3*u3^3 + c0
        let u01_2 = mf.mul(u0_2, u1_2);
        let u23_2 = mf.mul(u2_2, u3_2);
        let d6 = mf.add(
            mf.mul(u01_2, u23),
            mf.add(
                mf.mul(self.lam1[4], mf.mul(u01, u23_2)),
                mf.add(
                    mf.mul(self.lam2[4], mf.mul(mf.mul(u0_2, u[0]), mf.mul(u3_2, u[3]))),
                    self.c0[4],
                ),
            ),
        );
        // D = 8: u0^2*u1^2*u2^2*u3^2 + lam1*u0^3*u1^2*u2^2*u3 + lam2*u0*u2^3*u3^4 + c0
        let u3_4 = mf.sqr(u3_2);
        let d8 = mf.add(
            mf.mul(u01_2, u23_2),
            mf.add(
                mf.mul(
                    self.lam1[5],
                    mf.mul(mf.mul(u01_2, u[0]), mf.mul(u2_2, u[3])),
                ),
                mf.add(
                    mf.mul(self.lam2[5], mf.mul(mf.mul(u[0], mf.mul(u2_2, u[2])), u3_4)),
                    self.c0[5],
                ),
            ),
        );
        [d1, d2, d3, d4, d6, d8]
    }
}

/// Exhaustively evaluate all 6 degrees x 7 non-trivial coordinate-test families on one ordinary
/// prime-order curve `E/F_p` across all `k in 1..N-1`.
pub fn run_panel2_ordinary_curve(
    bits: u32,
    stream: &'static str,
    curve_idx: usize,
    curve: &Curve,
    poly_seed: u64,
) -> Vec<QueryBiasStat> {
    let mf = curve.mf;
    let p = curve.p;
    let half_p = p >> 1;
    let n = curve.order as usize;
    let m = (n - 1) / 2;
    let mut rng = SplitMix64::new(poly_seed);
    let mut dummy_ops = OpCounter::default();

    // Sample deterministic non-degenerate polynomials for each D in {1, 2, 3, 4, 6, 8}
    let single_polys: Vec<SinglePoly> = PANEL2_DEGREES
        .iter()
        .map(|&d| SinglePoly::sample(&mf, d, &mut rng))
        .collect();
    let tuple_poly = Tuple4Poly::sample(&mf, &mut rng);

    // Adaptive 4-tuple linear combinations R_i(k) = (a_i + b_i * k)P, b_i in {1, 2, 3, 5}, distinct a_i != 0
    let b_mults: [u32; 4] = [1, 2, 3, 5];
    let mut a_offs = [0u32; 4];
    for a_off in &mut a_offs {
        *a_off = 1 + rng.next_u32_range(curve.order - 2);
    }

    // 5 parallel affine walk streams: stream 0 is [k]P, streams 1..=4 are (a_i + b_i*k)P.
    // Advance in batched blocks of B = 256 points (5 * 256 = 1280 lanes batch-inverted together!).
    let block = 256usize.min(n - 1);
    let gen_m = curve.to_mont_pt(curve.gen);

    // Base points for k = 1..=block across all 5 streams
    let step_scalars: [u32; 5] = [1, b_mults[0], b_mults[1], b_mults[2], b_mults[3]];
    let start_scalars: [u32; 5] = [
        1,
        (a_offs[0] + b_mults[0]) % curve.order,
        (a_offs[1] + b_mults[1]) % curve.order,
        (a_offs[2] + b_mults[2]) % curve.order,
        (a_offs[3] + b_mults[3]) % curve.order,
    ];

    let total_lanes = 5 * block;
    let mut lanes = vec![MontPoint::Inf; total_lanes];
    let mut deltas = vec![MontPoint::Inf; total_lanes];
    for s in 0..5 {
        let step_1 = curve.scalar_mul_mont(gen_m, step_scalars[s], &mut dummy_ops);
        let step_b = curve.scalar_mul_mont(
            gen_m,
            ((u64::from(step_scalars[s]) * block as u64) % u64::from(curve.order)) as u32,
            &mut dummy_ops,
        );
        let mut cur = curve.scalar_mul_mont(gen_m, start_scalars[s], &mut dummy_ops);
        for i in 0..block {
            lanes[s * block + i] = cur;
            deltas[s * block + i] = step_b;
            cur = curve.add_mont(cur, step_1, &mut dummy_ops);
        }
    }
    let mut dens = vec![0u32; total_lanes];
    let mut invs = vec![0u32; total_lanes];

    // Accumulators: [degree_idx][family_idx]
    let mut sums = [[0i64; 7]; 6];
    let mut counts = [0usize; 7];

    let mut k_base = 1usize;
    while k_base < n {
        let take = (n - k_base).min(block);
        for i in 0..take {
            let k = k_base + i;
            let sign_lsb: i64 = if (k & 1) == 0 { 1 } else { -1 };

            // Single-point families evaluated on sign-fixed half k in 1..=M (zero negation cancellation)
            if k <= m {
                if let MontPoint::Affine(xm, ym) = lanes[i] {
                    let qrk = i64::from(legendre_u32(k as u32, curve.order));
                    counts[0] += 1;
                    counts[1] += 1;
                    counts[2] += 1;
                    counts[3] += 1;
                    for (d_idx, sp) in single_polys.iter().enumerate() {
                        let val_std = mf.from_mont(sp.eval_mont(&mf, xm, ym));
                        let leg = i64::from(legendre_u32(val_std, p));
                        let thr: i64 = if val_std < half_p { 1 } else { -1 };
                        sums[d_idx][0] += leg;
                        sums[d_idx][1] += sign_lsb * leg;
                        sums[d_idx][2] += sign_lsb * thr;
                        sums[d_idx][3] += qrk * leg;
                    }
                }
            }

            // Adaptive 4-tuple families over all k in 1..N-1 where all 4 tuple points are affine
            let p1 = lanes[block + i];
            let p2 = lanes[2 * block + i];
            let p3 = lanes[3 * block + i];
            let p4 = lanes[4 * block + i];
            if let (
                MontPoint::Affine(x1, y1),
                MontPoint::Affine(x2, y2),
                MontPoint::Affine(x3, y3),
                MontPoint::Affine(x4, y4),
            ) = (p1, p2, p3, p4)
            {
                counts[4] += 1;
                counts[5] += 1;
                counts[6] += 1;
                let vals = tuple_poly.eval_all_degrees_mont(&mf, [x1, x2, x3, x4], [y1, y2, y3, y4]);
                for d_idx in 0..6 {
                    let val_std = mf.from_mont(vals[d_idx]);
                    let leg = i64::from(legendre_u32(val_std, p));
                    let thr: i64 = if val_std < half_p { 1 } else { -1 };
                    sums[d_idx][4] += leg;
                    sums[d_idx][5] += sign_lsb * leg;
                    sums[d_idx][6] += sign_lsb * thr;
                }
            }
        }
        k_base += take;
        if k_base < n {
            curve.batch_add_mont(&mut lanes, &deltas, &mut dens, &mut invs, &mut dummy_ops);
        }
    }

    let sqrt_n = f64::from(curve.order).sqrt();
    let mut out = Vec::with_capacity(6 * 7);
    for (d_idx, &deg) in PANEL2_DEGREES.iter().enumerate() {
        let weil_floor = (deg as f64) / sqrt_n;
        for (f_idx, &fam) in PANEL2_FAMILIES.iter().enumerate() {
            let n_eff = counts[f_idx];
            let bias = (sums[d_idx][f_idx].unsigned_abs() as f64) / (n_eff as f64);
            let weil_ratio = bias / weil_floor;
            let z_score = bias * (n_eff as f64).sqrt();
            out.push(QueryBiasStat {
                bits,
                stream,
                curve_idx,
                order: curve.order,
                degree: deg,
                family: fam,
                n_eff,
                bias,
                weil_floor,
                weil_ratio,
                z_score,
            });
        }
    }
    out
}

/// Evaluate planted algebraic-bias positive controls for one rung (`16b..22b`) across all 6 degrees:
/// - Odd `D in {1, 3}`: genuine cofactor-2 curve 2-descent Kummer leak `(x([k]P_2) - e1) * (x + c)^{D-1}` vs `(-1)^k`;
/// - Even `D in {2, 4, 6, 8}`: planted quadratic-residue polynomial mask `H_{D/2}(x, y)^2` on the ordinary curve.
pub fn run_panel2_posctrl_rung(
    bits: u32,
    ordinary_curve: &Curve,
    cof2_curve: &Curve,
    e1: u32,
    seed: u64,
) -> Vec<PosCtrlBiasRow> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(6);
    let mut dummy_ops = OpCounter::default();

    // 1. Odd D in {1, 3} on certified cofactor-2 curve E_2 (order 2*N_0, 2-torsion (e1, 0))
    let mf2 = cof2_curve.mf;
    let e1_m = mf2.to_mont(e1);
    let c_shift_m = mf2.to_mont(1 + rng.next_u32_range(cof2_curve.p - 1));
    let n2 = cof2_curve.order as usize;
    let block2 = 256usize.min(n2 - 1);
    let gen2_m = cof2_curve.to_mont_pt(cof2_curve.gen);
    let mut lanes2 = vec![MontPoint::Inf; block2];
    let mut cur2 = gen2_m;
    for lane in lanes2.iter_mut() {
        *lane = cur2;
        cur2 = cof2_curve.add_mont(cur2, gen2_m, &mut dummy_ops);
    }
    let step2 = cof2_curve.scalar_mul_mont(gen2_m, block2 as u32, &mut dummy_ops);
    let deltas2 = vec![step2; block2];
    let mut dens2 = vec![0u32; block2];
    let mut invs2 = vec![0u32; block2];

    let mut sum_d1 = 0i64;
    let mut sum_d3 = 0i64;
    let mut n_eff_cof2 = 0usize;
    let mut k_base = 1usize;
    while k_base < n2 {
        let take = (n2 - k_base).min(block2);
        for (i, lane) in lanes2.iter().enumerate().take(take) {
            let k = k_base + i;
            if k == n2 / 2 {
                continue; // skip 2-torsion point (e1, 0) where x - e1 == 0
            }
            if let MontPoint::Affine(xm, _) = *lane {
                let sign_lsb: i64 = if (k & 1) == 0 { 1 } else { -1 };
                let dx_m = mf2.sub(xm, e1_m);
                let dx_std = mf2.from_mont(dx_m);
                let l1 = i64::from(legendre_u32(dx_std, cof2_curve.p));
                let sh_m = mf2.add(xm, c_shift_m);
                let d3_val = mf2.from_mont(mf2.mul(dx_m, mf2.sqr(sh_m)));
                let l3 = i64::from(legendre_u32(d3_val, cof2_curve.p));
                sum_d1 += sign_lsb * l1;
                sum_d3 += sign_lsb * l3;
                n_eff_cof2 += 1;
            }
        }
        k_base += take;
        if k_base < n2 {
            cof2_curve.batch_add_mont(&mut lanes2, &deltas2, &mut dens2, &mut invs2, &mut dummy_ops);
        }
    }

    let sqrt_n2 = f64::from(cof2_curve.order).sqrt();
    for &(deg, sum_v, kind) in &[
        (1usize, sum_d1, "posctrl_cofactor2_legendre"),
        (3usize, sum_d3, "posctrl_cofactor2_cubic_mask"),
    ] {
        let bias = (sum_v.unsigned_abs() as f64) / (n_eff_cof2 as f64);
        let weil_floor = (deg as f64) / sqrt_n2;
        out.push(PosCtrlBiasRow {
            bits,
            degree: deg,
            control_kind: kind,
            order: cof2_curve.order,
            n_eff: n_eff_cof2,
            bias,
            weil_floor,
            weil_ratio: bias / weil_floor,
            z_score: bias * (n_eff_cof2 as f64).sqrt(),
        });
    }

    // 2. Even D in {2, 4, 6, 8}: planted quadratic-residue polynomial mask H_{D/2}(x, y)^2 on ordinary curve
    let mf = ordinary_curve.mf;
    let half_polys: Vec<SinglePoly> = [1usize, 2, 3, 4]
        .iter()
        .map(|&hd| SinglePoly::sample(&mf, hd, &mut rng))
        .collect();
    let n = ordinary_curve.order as usize;
    let m = (n - 1) / 2;
    let block = 256usize.min(m);
    let gen_m = ordinary_curve.to_mont_pt(ordinary_curve.gen);
    let mut lanes = vec![MontPoint::Inf; block];
    let mut cur = gen_m;
    for lane in lanes.iter_mut() {
        *lane = cur;
        cur = ordinary_curve.add_mont(cur, gen_m, &mut dummy_ops);
    }
    let step = ordinary_curve.scalar_mul_mont(gen_m, block as u32, &mut dummy_ops);
    let deltas = vec![step; block];
    let mut dens = vec![0u32; block];
    let mut invs = vec![0u32; block];

    let mut sums_even = [0i64; 4];
    let mut n_eff_even = 0usize;
    let mut k_b = 1usize;
    while k_b <= m {
        let take = (m + 1 - k_b).min(block);
        for lane in lanes.iter().take(take) {
            if let MontPoint::Affine(xm, ym) = *lane {
                n_eff_even += 1;
                for (idx, hp) in half_polys.iter().enumerate() {
                    let h_val = hp.eval_mont(&mf, xm, ym);
                    let sq_std = mf.from_mont(mf.sqr(h_val));
                    sums_even[idx] += i64::from(legendre_u32(sq_std, ordinary_curve.p));
                }
            }
        }
        k_b += take;
        if k_b <= m {
            ordinary_curve.batch_add_mont(&mut lanes, &deltas, &mut dens, &mut invs, &mut dummy_ops);
        }
    }

    let sqrt_n = f64::from(ordinary_curve.order).sqrt();
    for (idx, &deg) in [2usize, 4, 6, 8].iter().enumerate() {
        let bias = (sums_even[idx].unsigned_abs() as f64) / (n_eff_even as f64);
        let weil_floor = (deg as f64) / sqrt_n;
        out.push(PosCtrlBiasRow {
            bits,
            degree: deg,
            control_kind: "posctrl_planted_poly_mask",
            order: ordinary_curve.order,
            n_eff: n_eff_even,
            bias,
            weil_floor,
            weil_ratio: bias / weil_floor,
            z_score: bias * (n_eff_even as f64).sqrt(),
        });
    }

    out.sort_by_key(|r| r.degree);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp_ec::{generate_cofactor2_curve, generate_prime_order_curve};

    #[test]
    fn test_panel2_ordinary_and_posctrl() {
        let mut rng = SplitMix64::new(0x5555_6666);
        let ord = generate_prime_order_curve(12, &mut rng);
        let (cof2, e1) = generate_cofactor2_curve(12, &mut rng);

        let stats = run_panel2_ordinary_curve(12, "A", 0, &ord, 0x7777_8888);
        assert_eq!(stats.len(), 42);
        for s in &stats {
            assert!(s.weil_ratio < 5.0, "ordinary bias exceeded Weil envelope: {s:?}");
        }

        let pos = run_panel2_posctrl_rung(12, &ord, &cof2, e1, 0x8888_9999);
        assert_eq!(pos.len(), 6);
        for p in &pos {
            assert!(p.bias > 0.95, "planted posctrl bias too low: {p:?}");
            assert!(p.z_score > 10.0);
            assert!(p.weil_ratio > 5.0);
        }
    }
}
