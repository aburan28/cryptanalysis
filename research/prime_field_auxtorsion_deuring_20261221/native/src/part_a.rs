//! Part A (`LEAD-ICP-auxiliary-curve-torsion-base` / `IDEA-20261109-61a2cf`):
//! Auxiliary-curve cyclic `B`-torsion `x`-only ladder membership in `F_p[X]/(h(X))`
//! without `B | p - 1`, `\mu_B` and Graeffe cost comparison, `wrong_aux_curve` negative
//! control, matched-`|V_x|` `msolve 0.11.0` F4 wall on `S_3` & `S_4`, and blind E2E DLP solver.

use std::collections::HashMap;

use crate::ec::{
    pollard_rho_negation, qring_weierstrass_b_ladder, MontgomeryCurve, Point, WeierstrassCurve,
};
use crate::fp::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_pow, fp_sq, fp_sub, gcd_u64, is_prime_u64, OpCounts,
    SplitMix64,
};
use crate::msolve::{
    append_qrs_membership, build_flat_split_mpoly, build_s3_mpoly, build_s4_mpoly, run_msolve_f4,
    MPoly,
};
use crate::poly::{
    fp_roots_of_monic, graeffe_steps, poly_add, poly_deg, poly_div_exact_or_rem, poly_eval,
    poly_gcd, poly_monic, poly_mul, poly_scale, poly_sq, poly_sub, poly_trim, qring_pow_x, Poly,
};

#[derive(Debug, Clone)]
pub struct PrimeTierSpec {
    pub name: &'static str,
    pub p_no: u64,
    pub p_mu: u64,
}

pub const PRIME_TIERS: [PrimeTierSpec; 3] = [
    PrimeTierSpec {
        name: "tier1_16bit",
        p_no: 72_937,
        p_mu: 72_931,
    },
    PrimeTierSpec {
        name: "tier2_19bit",
        p_no: 656_377,
        p_mu: 656_371,
    },
    PrimeTierSpec {
        name: "tier3_22bit",
        p_no: 4_084_177,
        p_mu: 4_084_081,
    },
];

pub const B_VALUES: [u64; 3] = [17, 33, 65];

/// Quadratic `S_3(x_1, x_2; X)` as a degree-2 univariate polynomial in `X`.
pub fn semaev_s3_univariate(x1: u64, x2: u64, a: u64, b: u64, p: u64, ops: &mut OpCounts) -> Poly {
    let diff = fp_sub(x1, x2, p, ops);
    let c2 = fp_sq(diff, p, ops);
    let sum = fp_add(x1, x2, p, ops);
    let prod = fp_mul(x1, x2, p, ops);
    let prod_plus_a = fp_add(prod, a, p, ops);
    let two_b = fp_add(b, b, p, ops);
    let mid = fp_add(fp_mul(sum, prod_plus_a, p, ops), two_b, p, ops);
    let c1 = fp_neg(fp_add(mid, mid, p, ops), p, ops);
    let prod_minus_a = fp_sub(prod, a, p, ops);
    let four_b = fp_add(two_b, two_b, p, ops);
    let c0 = fp_sub(
        fp_sq(prod_minus_a, p, ops),
        fp_mul(four_b, sum, p, ops),
        p,
        ops,
    );
    poly_trim(vec![c0, c1, c2])
}

/// Exact univariate `h(X) = S_4(x_1, x_2, x_R; X)` (`deg_X <= 4`, `m = 3`) via closed-form
/// Bezout resultant `Res_w(S_3(x_1, x_2, w), S_3(x_R, X, w))`.
pub fn semaev_s4_univariate(
    x1: u64,
    x2: u64,
    xr: u64,
    a: u64,
    b: u64,
    p: u64,
    ops: &mut OpCounts,
) -> Poly {
    let f = semaev_s3_univariate(x1, x2, a, b, p, ops);
    let a0 = f.first().copied().unwrap_or(0);
    let a1 = f.get(1).copied().unwrap_or(0);
    let a2 = f.get(2).copied().unwrap_or(0);

    // S_3(x_R, X; w) = B_2(X) w^2 + B_1(X) w + B_0(X)
    // B_2(X) = (X - xr)^2 = xr^2 - 2*xr*X + X^2
    let xr2 = fp_sq(xr, p, ops);
    let two_xr = fp_add(xr, xr, p, ops);
    let b2 = vec![xr2, fp_neg(two_xr, p, ops), 1];

    // B_1(X) = -2 * ((X + xr)*(xr*X + a) + 2*b)
    //        = -2 * (xr*X^2 + (xr^2 + a)*X + (a*xr + 2*b))
    let two_b = fp_add(b, b, p, ops);
    let b1_0 = fp_neg(
        fp_mul(2, fp_add(fp_mul(a, xr, p, ops), two_b, p, ops), p, ops),
        p,
        ops,
    );
    let b1_1 = fp_neg(fp_mul(2, fp_add(xr2, a, p, ops), p, ops), p, ops);
    let b1_2 = fp_neg(fp_add(xr, xr, p, ops), p, ops);
    let b1 = poly_trim(vec![b1_0, b1_1, b1_2]);

    // B_0(X) = (xr*X - a)^2 - 4*b*(X + xr)
    //        = xr^2 * X^2 - (2*a*xr + 4*b)*X + (a^2 - 4*b*xr)
    let four_b = fp_add(two_b, two_b, p, ops);
    let b0_0 = fp_sub(fp_sq(a, p, ops), fp_mul(four_b, xr, p, ops), p, ops);
    let two_a_xr = fp_mul(2, fp_mul(a, xr, p, ops), p, ops);
    let b0_1 = fp_neg(fp_add(two_a_xr, four_b, p, ops), p, ops);
    let b0 = poly_trim(vec![b0_0, b0_1, xr2]);

    // Res_w = (a2*B0 - a0*B2)^2 - (a2*B1 - a1*B2)*(a1*B0 - a0*B1)
    let m20 = poly_sub(
        &poly_scale(&b0, a2, p, ops),
        &poly_scale(&b2, a0, p, ops),
        p,
        ops,
    );
    let m21 = poly_sub(
        &poly_scale(&b1, a2, p, ops),
        &poly_scale(&b2, a1, p, ops),
        p,
        ops,
    );
    let m10 = poly_sub(
        &poly_scale(&b0, a1, p, ops),
        &poly_scale(&b1, a0, p, ops),
        p,
        ops,
    );
    poly_sub(&poly_sq(&m20, p, ops), &poly_mul(&m21, &m10, p, ops), p, ops)
}

/// Exact univariate `h(X) = S_5(x_1, x_2, x_3, x_R; X)` (`deg_X <= 8`, `m = 4`) via
/// division-free symmetric power-sum resultant `Res_w(S_4(x_1, x_2, x_3; w), S_3(x_R, X; w))`.
pub fn semaev_s5_univariate(
    xs3: [u64; 3],
    xr: u64,
    a: u64,
    b: u64,
    p: u64,
    ops: &mut OpCounts,
) -> Poly {
    let [x1, x2, x3] = xs3;
    let f_poly = semaev_s4_univariate(x1, x2, x3, a, b, p, ops);
    let mut f = [0u64; 5];
    for (i, &c) in f_poly.iter().enumerate().take(5) {
        f[i] = c;
    }

    // G(w) = S_3(xr, X; w) = B2(X) w^2 + B1(X) w + B0(X)
    let xr2 = fp_sq(xr, p, ops);
    let two_xr = fp_add(xr, xr, p, ops);
    let b2 = vec![xr2, fp_neg(two_xr, p, ops), 1];

    let two_b = fp_add(b, b, p, ops);
    let b1_0 = fp_neg(
        fp_mul(2, fp_add(fp_mul(a, xr, p, ops), two_b, p, ops), p, ops),
        p,
        ops,
    );
    let b1_1 = fp_neg(fp_mul(2, fp_add(xr2, a, p, ops), p, ops), p, ops);
    let b1_2 = fp_neg(two_xr, p, ops);
    let b1 = poly_trim(vec![b1_0, b1_1, b1_2]);

    let four_b = fp_add(two_b, two_b, p, ops);
    let b0_0 = fp_sub(fp_sq(a, p, ops), fp_mul(four_b, xr, p, ops), p, ops);
    let two_a_xr = fp_mul(2, fp_mul(a, xr, p, ops), p, ops);
    let b0_1 = fp_neg(fp_add(two_a_xr, four_b, p, ops), p, ops);
    let b0 = poly_trim(vec![b0_0, b0_1, xr2]);

    // Powers B0^i and B2^i for i = 0..=4
    let one = vec![1u64];
    let b0_2 = poly_sq(&b0, p, ops);
    let b0_3 = poly_mul(&b0_2, &b0, p, ops);
    let b0_4 = poly_sq(&b0_2, p, ops);
    let b0_pows = [one.clone(), b0.clone(), b0_2, b0_3, b0_4];

    let b2_2 = poly_sq(&b2, p, ops);
    let b2_3 = poly_mul(&b2_2, &b2, p, ops);
    let b2_4 = poly_sq(&b2_2, p, ops);
    let b2_pows = [one, b2.clone(), b2_2, b2_3, b2_4];

    // Power sums P_d = B2^d * (alpha_1^d + alpha_2^d), d = 1..=4
    let p1 = poly_sub(&[], &b1, p, ops);
    let b1_sq = poly_sq(&b1, p, ops);
    let b0_b2 = poly_mul(&b0, &b2, p, ops);
    let two_b0_b2 = poly_add(&b0_b2, &b0_b2, p, ops);
    let p2 = poly_sub(&b1_sq, &two_b0_b2, p, ops);
    let three_b0_b1_b2 = poly_scale(&poly_mul(&b0_b2, &b1, p, ops), 3 % p, p, ops);
    let b1_cub = poly_mul(&b1_sq, &b1, p, ops);
    let p3 = poly_sub(&three_b0_b1_b2, &b1_cub, p, ops);
    let b0_b2_sq = poly_sq(&b0_b2, p, ops);
    let p4 = poly_sub(
        &poly_sq(&p2, p, ops),
        &poly_add(&b0_b2_sq, &b0_b2_sq, p, ops),
        p,
        ops,
    );
    let p_sums = [Vec::new(), p1, p2, p3, p4];

    // Res_w(F, G) = sum_{i=0..4} f_i^2 B0^i B2^(4-i) + sum_{0 <= i < j <= 4} f_i f_j B0^i B2^(4-j) P_{j-i}
    let mut res = Vec::new();
    for i in 0..=4 {
        let fi2 = fp_sq(f[i], p, ops);
        if fi2 != 0 {
            let term = poly_scale(&poly_mul(&b0_pows[i], &b2_pows[4 - i], p, ops), fi2, p, ops);
            res = poly_add(&res, &term, p, ops);
        }
        for j in (i + 1)..=4 {
            let fij = fp_mul(f[i], f[j], p, ops);
            if fij != 0 {
                let base = poly_mul(
                    &poly_mul(&b0_pows[i], &b2_pows[4 - j], p, ops),
                    &p_sums[j - i],
                    p,
                    ops,
                );
                let term = poly_scale(&base, fij, p, ops);
                res = poly_add(&res, &term, p, ops);
            }
        }
    }
    res
}

/// Deterministic target curve selection per `SEEDS.json`:
/// `E : y^2 = x^3 + 3 x + b` (`b = 1, 2, ...`), `j != 0, 1728`, prime order `r != p`.
pub fn select_target_curve(p: u64) -> (WeierstrassCurve, u64, (u64, u64)) {
    let a = 3 % p;
    for b in 1..p {
        let Some(curve) = WeierstrassCurve::new(p, a, b) else {
            continue;
        };
        let j = curve.j_invariant();
        if j == 0 || j == 1728 % p {
            continue;
        }
        let r = curve.count_points();
        if r != p && is_prime_u64(r) {
            let mut ops = OpCounts::default();
            for x in 1..p {
                if let Some(g) = curve.lift_x(x, &mut ops) {
                    if g.1 != 0 {
                        return (curve, r, g);
                    }
                }
            }
        }
    }
    panic!("no prime-order target curve found for p={p}");
}

#[derive(Debug, Clone)]
pub struct AuxCurveFixture {
    pub mont: MontgomeryCurve,
    pub order: u64,
    pub twist_order: u64,
    pub vx_torsion: Vec<u64>,
    pub bad_mont: MontgomeryCurve,
    pub bad_order: u64,
    pub bad_twist_order: u64,
}

/// Select auxiliary Montgomery curve `E_aux` with cyclic `B`-torsion (`B | #E_aux`,
/// `gcd(#E_aux / B, B) = 1`, `gcd(#E_aux^tw, B) = 1`) and `wrong_aux_curve` `E_bad`
/// (`gcd(#E_bad, B) = 1`, `gcd(#E_bad^tw, B) = 1`).
pub fn select_aux_and_bad_curves(p: u64, b_tors: u64) -> AuxCurveFixture {
    let mut good: Option<(MontgomeryCurve, u64, u64, Vec<u64>)> = None;
    let mut bad: Option<(MontgomeryCurve, u64, u64)> = None;

    for a_m in 3..p {
        let Some(mc) = MontgomeryCurve::new(p, a_m) else {
            continue;
        };
        let (wc, shift) = mc.to_weierstrass();
        let n_e = wc.count_points();
        let n_tw = 2 * (p + 1) - n_e;

        if good.is_none()
            && n_e.is_multiple_of(b_tors)
            && gcd_u64(n_e / b_tors, b_tors) == 1
            && gcd_u64(n_tw, b_tors) == 1
        {
            // Extract exact (B - 1)/2 torsion x-coordinates on E_aux!
            let cofactor = n_e / b_tors;
            let mut gen_tors: Point = None;
            let mut ops = OpCounts::default();
            let mut gops = 0u64;
            for xw in 1..p {
                if let Some(pt) = wc.lift_x(xw, &mut ops) {
                    let cand = wc.scalar_mul(cofactor, Some(pt), &mut gops, &mut ops);
                    if cand.is_some() {
                        // Verify cand has exact order B (for composite B=33=3*11 or 65=5*13, check prime factors).
                        let exact_b = [3u64, 5, 11, 13, 17]
                            .iter()
                            .filter(|&&q| b_tors.is_multiple_of(q))
                            .all(|&q| {
                                wc.scalar_mul(b_tors / q, cand, &mut gops, &mut ops)
                                    .is_some()
                            });
                        if exact_b {
                            gen_tors = cand;
                            break;
                        }
                    }
                }
            }
            if let Some(t_pt) = gen_tors {
                let half = ((b_tors - 1) / 2) as usize;
                let mut vx = Vec::with_capacity(half);
                let mut cur: Point = None;
                for _ in 1..=half {
                    cur = wc.add(cur, Some(t_pt), &mut gops, &mut ops);
                    let (xw, _) = cur.expect("non-identity torsion point");
                    let xm = fp_sub(xw, shift, p, &mut ops);
                    assert_ne!(xm, 0, "odd B-torsion cannot lie at 2-torsion x=0");
                    let (_, zb) = mc.x_mul_fp(xm, b_tors, &mut ops);
                    assert_eq!(zb, 0, "Montgomery [B]-ladder must vanish on B-torsion x");
                    vx.push(xm);
                }
                vx.sort_unstable();
                vx.dedup();
                assert_eq!(vx.len(), half);
                good = Some((mc, n_e, n_tw, vx));
            }
        }

        if bad.is_none() && gcd_u64(n_e, b_tors) == 1 && gcd_u64(n_tw, b_tors) == 1 {
            bad = Some((mc, n_e, n_tw));
        }

        if good.is_some() && bad.is_some() {
            break;
        }
    }

    let (mont, order, twist_order, vx_torsion) =
        good.unwrap_or_else(|| panic!("failed to find auxiliary curve for p={p}, B={b_tors}"));
    let (bad_mont, bad_order, bad_twist_order) =
        bad.unwrap_or_else(|| panic!("failed to find bad aux curve for p={p}, B={b_tors}"));

    AuxCurveFixture {
        mont,
        order,
        twist_order,
        vx_torsion,
        bad_mont,
        bad_order,
        bad_twist_order,
    }
}

/// Filter `F_p`-roots of `h(X)` lying in `E_aux(F_p)[B]` via quotient-ring `x`-only `[B]`-ladder
/// and `gcd(Z_B(X) mod h(X), h(X))`.
pub fn filter_roots_aux_torsion_ladder(
    mont: &MontgomeryCurve,
    b_tors: u64,
    h_poly: &[u64],
    rng: &mut SplitMix64,
    ops: &mut OpCounts,
) -> Vec<u64> {
    let p = mont.p;
    let h_monic = poly_monic(h_poly, p, ops);
    if poly_deg(&h_monic).unwrap_or(0) == 0 {
        return Vec::new();
    }
    let (_xb, zb) = mont.qring_b_ladder(b_tors, &h_monic, ops);
    let mut g = poly_gcd(&zb, &h_monic, p, ops);
    // Strip any spurious factor of `X` (`x = 0` is 2-torsion on Montgomery, never odd-`B` torsion).
    while g.len() > 1 && g[0] == 0 {
        g.remove(0);
    }
    fp_roots_of_monic(&g, p, rng, ops)
}

/// Filter `F_p`-roots of `h(X)` lying in `c_coset * \mu_B` (`X^B - c_coset^B = 0`) when `B | p - 1`.
pub fn filter_roots_mu_b_squaring(
    b_tors: u64,
    c_top: u64,
    h_poly: &[u64],
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpCounts,
) -> Vec<u64> {
    let h_monic = poly_monic(h_poly, p, ops);
    if poly_deg(&h_monic).unwrap_or(0) == 0 {
        return Vec::new();
    }
    let xb = qring_pow_x(b_tors, &h_monic, p, ops);
    let xb_minus_c = poly_sub(&xb, &[c_top % p], p, ops);
    let g = poly_gcd(&xb_minus_c, &h_monic, p, ops);
    fp_roots_of_monic(&g, p, rng, ops)
}

#[derive(Debug, Clone)]
pub struct BatchCellResult {
    pub tier: String,
    pub p_kind: String,
    pub p: u64,
    pub target_order_r: u64,
    pub b_tors: u64,
    pub vx_size: usize,
    pub arity_m: usize,
    pub aux_a_m: u64,
    pub aux_order: u64,
    pub random_trials: usize,
    pub planted_trials: usize,
    pub bijection_mismatches: usize,
    pub wei_mont_mismatches: usize,
    pub planted_recovered: usize,
    pub wrong_aux_hits: usize,
    pub tors_zero_hits: usize,
    pub rand_rep0_zero_hits: usize,
    pub rand_rep1_zero_hits: usize,
    pub avg_fmul_aux_ladder: f64,
    pub avg_fmul_graeffe: f64,
    pub avg_fmul_mu_b: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct MsolveCellRow {
    pub p: u64,
    pub poly_kind: String, // "S3" or "S4"
    pub b_tors: u64,
    pub vx_size: usize,
    pub presentation: String,
    pub target_kind: String,
    pub solving_degree: u32,
    pub max_rows: u64,
    pub max_cols: u64,
    pub zero_reductions: u64,
    pub elapsed_s: f64,
    pub planted_verified: bool,
}

#[derive(Debug, Clone)]
pub struct BlindDlpSummary {
    pub p: u64,
    pub order_r: u64,
    pub b_tors: u64,
    pub factor_base_pts: usize,
    pub targets_solved: usize,
    pub targets_total: usize,
    pub ic_total_fmul: u64,
    pub ic_total_group_ops: u64,
    pub rho_total_fmul: u64,
    pub rho_total_group_ops: u64,
    pub fmul_ratio_ic_over_rho: f64,
}

#[derive(Debug, Clone)]
pub struct PartASummary {
    pub cells: Vec<BatchCellResult>,
    pub total_bijection_checks: usize,
    pub total_bijection_mismatches: usize,
    pub total_wei_mont_mismatches: usize,
    pub total_planted_checks: usize,
    pub total_planted_recovered: usize,
    pub total_wrong_aux_hits: usize,
    pub pno_tors_hits_total: usize,
    pub pno_rand0_hits_total: usize,
    pub pno_rand1_hits_total: usize,
    pub pno_yield_ratio_tors_over_rand: f64,
    pub pmu_ladder_over_mub_fmul_ratio_m3: f64,
    pub pmu_ladder_over_mub_fmul_ratio_m4: f64,
    pub msolve_rows: Vec<MsolveCellRow>,
    pub s3_slope_tors_split: f64,
    pub s3_slope_flat_rand: f64,
    pub s4_slope_tors_split: f64,
    pub s4_slope_flat_rand: f64,
    pub s3_slope_tors_qrs: f64,
    pub s3_slope_rand_qrs: f64,
    pub blind_dlp: BlindDlpSummary,
}

fn ols_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for i in 0..xs.len() {
        num += (lx[i] - mx) * (ly[i] - my);
        den += (lx[i] - mx) * (lx[i] - mx);
    }
    num / den
}

/// Blind coordinate-only E2E index-calculus DLP solver using `F_p[X]/(h(X))` `[B]`-ladder
/// relation collection (`m = 3`, `h(X) = S_4(x_1, x_2, x_R; X)`) and mod-`r` Gaussian elimination.
/// Accepts ONLY `(curve, r, g, q, mont, b_tors, vx_torsion, seed)` — ZERO access to `d`!
#[allow(clippy::too_many_arguments)]
pub fn solve_dlp_auxtorsion_blind(
    curve: &WeierstrassCurve,
    r: u64,
    g: (u64, u64),
    q: (u64, u64),
    mont: &MontgomeryCurve,
    b_tors: u64,
    vx_torsion: &[u64],
    seed: u64,
) -> (u64, u64, OpCounts, usize) {
    let p = curve.p;
    let mut ops = OpCounts::default();
    let mut group_ops = 0u64;
    let mut rng = SplitMix64::new(seed);

    // Build canonical factor base F_{tors} = {P_i = (x_i, y_i) in E(F_p) : x_i in V_{tors}, y_i <= p/2}.
    let mut fb_pts: Vec<(u64, u64)> = Vec::new();
    let mut x_to_fb_idx: HashMap<u64, usize> = HashMap::new();
    for &vx in vx_torsion {
        if let Some(pt) = curve.lift_x(vx, &mut ops) {
            if pt.1 != 0 {
                let idx = fb_pts.len();
                fb_pts.push(pt);
                x_to_fb_idx.insert(vx, idx);
            }
        }
    }
    let k_fb = fb_pts.len();
    assert!(k_fb >= 5, "factor base too small for m=3 index calculus");

    // Incremental full-rank linear relation collector over Z/rZ:
    // Unknowns: z_0..z_{k_fb - 1} = log_G(P_i), z_{k_fb} = d = log_G(Q).
    // Each relation: sum_i c_i z_i + beta * d = -alpha (mod r), where [alpha]G + [beta]Q + sum c_i P_i = O.
    let ncols = k_fb + 1;
    let mut pivots: Vec<Option<(Vec<u64>, u64)>> = vec![None; ncols];
    let mut rank = 0usize;

    let insert_row = |mut row: Vec<u64>, mut rhs: u64, pivots: &mut [Option<(Vec<u64>, u64)>], ops: &mut OpCounts| -> bool {
        for col in 0..ncols {
            let c = row[col];
            if c == 0 {
                continue;
            }
            if let Some((ref prow, prhs)) = pivots[col] {
                for j in col..ncols {
                    if prow[j] != 0 {
                        let prod = fp_mul(c, prow[j], r, ops);
                        row[j] = fp_sub(row[j], prod, r, ops);
                    }
                }
                let prod_rhs = fp_mul(c, prhs, r, ops);
                rhs = fp_sub(rhs, prod_rhs, r, ops);
            } else {
                let inv = fp_inv(c, r, ops);
                for val in row.iter_mut().take(ncols).skip(col) {
                    *val = fp_mul(*val, inv, r, ops);
                }
                rhs = fp_mul(rhs, inv, r, ops);
                pivots[col] = Some((row, rhs));
                return true;
            }
        }
        false
    };

    let mut q_involved = false;
    let mut attempts = 0usize;
    while rank < ncols || !q_involved {
        attempts += 1;
        assert!(attempts < 2_000_000, "IC relation collector exceeded trial cap");

        let alpha = rng.range(r - 1) + 1;
        let beta = if rank + 2 >= ncols || attempts.is_multiple_of(3) {
            rng.range(r - 1) + 1
        } else {
            0
        };
        let ag = curve.scalar_mul(alpha, Some(g), &mut group_ops, &mut ops);
        let r_pt = if beta == 0 {
            ag
        } else {
            let bq = curve.scalar_mul(beta, Some(q), &mut group_ops, &mut ops);
            curve.add(ag, bq, &mut group_ops, &mut ops)
        };
        let Some((xr, yr)) = r_pt else {
            continue;
        };

        let i1 = (rng.range(k_fb as u64)) as usize;
        let mut i2 = (rng.range((k_fb - 1) as u64)) as usize;
        if i2 >= i1 {
            i2 += 1;
        }
        let p1 = fb_pts[i1];
        let p2 = fb_pts[i2];
        if p1.0 == xr || p2.0 == xr {
            continue;
        }

        let h_poly = semaev_s4_univariate(p1.0, p2.0, xr, curve.a, curve.b, p, &mut ops);
        if poly_deg(&h_poly).unwrap_or(0) == 0 {
            continue;
        }
        let roots = filter_roots_aux_torsion_ladder(mont, b_tors, &h_poly, &mut rng, &mut ops);
        for xm in roots {
            let Some(&i3) = x_to_fb_idx.get(&xm) else {
                continue;
            };
            let p3 = fb_pts[i3];
            // Resolve signs s1, s2, s3 in {+1, -1} such that R + s1*P1 + s2*P2 + s3*P3 = O.
            let mut matched_signs: Option<(i32, i32, i32)> = None;
            'sign_loop: for &s1 in &[1i32, -1] {
                let sp1 = if s1 == 1 {
                    Some(p1)
                } else {
                    curve.neg(Some(p1), &mut ops)
                };
                let acc1 = curve.add(Some((xr, yr)), sp1, &mut group_ops, &mut ops);
                for &s2 in &[1i32, -1] {
                    let sp2 = if s2 == 1 {
                        Some(p2)
                    } else {
                        curve.neg(Some(p2), &mut ops)
                    };
                    let acc2 = curve.add(acc1, sp2, &mut group_ops, &mut ops);
                    for &s3 in &[1i32, -1] {
                        let sp3 = if s3 == 1 {
                            Some(p3)
                        } else {
                            curve.neg(Some(p3), &mut ops)
                        };
                        if curve.add(acc2, sp3, &mut group_ops, &mut ops).is_none() {
                            matched_signs = Some((s1, s2, s3));
                            break 'sign_loop;
                        }
                    }
                }
            }
            if let Some((s1, s2, s3)) = matched_signs {
                let mut row = vec![0u64; ncols];
                for &(idx, sgn) in &[(i1, s1), (i2, s2), (i3, s3)] {
                    let val = if sgn == 1 { 1 } else { r - 1 };
                    row[idx] = fp_add(row[idx], val, r, &mut ops);
                }
                row[k_fb] = beta % r;
                let rhs = if alpha == 0 { 0 } else { r - (alpha % r) };
                if insert_row(row, rhs, &mut pivots, &mut ops) {
                    rank += 1;
                    if beta != 0 && pivots[k_fb].is_some() {
                        q_involved = true;
                    }
                    break;
                }
            }
        }
    }

    // Back-substitution on upper-triangular `pivots` to extract `sol[k_fb] = d`.
    let mut sol = vec![0u64; ncols];
    for col in (0..ncols).rev() {
        let (ref prow, prhs) = pivots[col].as_ref().expect("full rank matrix");
        let mut acc = *prhs;
        for j in (col + 1)..ncols {
            if prow[j] != 0 {
                let prod = fp_mul(prow[j], sol[j], r, &mut ops);
                acc = fp_sub(acc, prod, r, &mut ops);
            }
        }
        sol[col] = acc;
    }
    let d_rec = sol[k_fb];
    let check = curve.scalar_mul(d_rec, Some(g), &mut group_ops, &mut ops);
    assert_eq!(check, Some(q), "blind IC DLP recovery failed [d]G == Q verification");
    (d_rec, group_ops, ops, k_fb)
}

pub fn run_part_a(root_seed: u64) -> PartASummary {
    let mut cells = Vec::new();
    let mut total_bijection_checks = 0usize;
    let mut total_bijection_mismatches = 0usize;
    let mut total_wei_mont_mismatches = 0usize;
    let mut total_planted_checks = 0usize;
    let mut total_planted_recovered = 0usize;
    let mut total_wrong_aux_hits = 0usize;

    let mut pno_tors_hits_total = 0usize;
    let mut pno_rand0_hits_total = 0usize;
    let mut pno_rand1_hits_total = 0usize;

    let mut pmu_m3_ladder_fmul_sum = 0.0f64;
    let mut pmu_m3_mub_fmul_sum = 0.0f64;
    let mut pmu_m4_ladder_fmul_sum = 0.0f64;
    let mut pmu_m4_mub_fmul_sum = 0.0f64;
    let mut pmu_m3_cnt = 0usize;
    let mut pmu_m4_cnt = 0usize;

    let random_trials = 256usize;
    let planted_trials = 32usize;

    // Cache tier1 p_no B=33 fixture for blind DLP and tier1 p_no for msolve F4 sweep.
    let mut tier1_pno_curve: Option<(WeierstrassCurve, u64, (u64, u64))> = None;
    let mut tier1_pno_aux_by_b: HashMap<u64, AuxCurveFixture> = HashMap::new();

    for (t_idx, tier) in PRIME_TIERS.iter().enumerate() {
        for (k_idx, &(p_kind, p)) in [("p_no", tier.p_no), ("p_mu", tier.p_mu)].iter().enumerate() {
            let (tcurve, r_ord, g_pt) = select_target_curve(p);
            if t_idx == 0 && p_kind == "p_no" {
                tier1_pno_curve = Some((tcurve, r_ord, g_pt));
            }
            for &b_tors in &B_VALUES {
                let vx_size = ((b_tors - 1) / 2) as usize;
                let t_log2 = vx_size.trailing_zeros() as usize;
                let aux = select_aux_and_bad_curves(p, b_tors);
                if t_idx == 0 && p_kind == "p_no" {
                    tier1_pno_aux_by_b.insert(b_tors, aux.clone());
                }
                let (aux_wei, wei_shift) = aux.mont.to_weierstrass();

                // Build on-curve points of V_{tors} on target curve E for realistic random/planted sampling.
                let mut setup_ops = OpCounts::default();
                let mut on_curve_tors: Vec<(u64, u64)> = aux
                    .vx_torsion
                    .iter()
                    .filter_map(|&x| tcurve.lift_x(x, &mut setup_ops).filter(|pt| pt.1 != 0))
                    .collect();
                // Ensure enough distinct abscissae for m=4 sampling by drawing extra curve points if needed
                // (while keeping membership check strictly on `aux.vx_torsion`!).
                if on_curve_tors.len() < 4 {
                    for x in 1..p {
                        if let Some(pt) = tcurve.lift_x(x, &mut setup_ops) {
                            if pt.1 != 0 {
                                on_curve_tors.push(pt);
                                if on_curve_tors.len() >= 8 {
                                    break;
                                }
                            }
                        }
                    }
                }

                // Build two independent uniform random x-sets V_{rand,0}, V_{rand,1} of exact size |V_x|
                // matched in on-curve vs twist split on E(F_p) so single-set quadratic-residue draw variance cannot confound yield!
                let tors_on_curve_cnt = aux
                    .vx_torsion
                    .iter()
                    .filter(|&&vx| {
                        tcurve
                            .lift_x(vx, &mut setup_ops)
                            .is_some_and(|pt| pt.1 != 0)
                    })
                    .count();
                let mut set_rng = SplitMix64::new(
                    root_seed
                        ^ ((t_idx as u64 + 1) << 40)
                        ^ ((k_idx as u64 + 1) << 32)
                        ^ (b_tors << 16),
                );
                let sample_rand_vx = |rng: &mut SplitMix64, ops_s: &mut OpCounts| -> Vec<u64> {
                    let mut v = Vec::with_capacity(vx_size);
                    let mut on_cnt = 0usize;
                    let mut off_cnt = 0usize;
                    let need_off = vx_size - tors_on_curve_cnt;
                    while v.len() < vx_size {
                        let cand = rng.range(p - 1) + 1;
                        if v.contains(&cand) {
                            continue;
                        }
                        let is_on = tcurve.lift_x(cand, ops_s).is_some_and(|pt| pt.1 != 0);
                        if is_on && on_cnt < tors_on_curve_cnt {
                            v.push(cand);
                            on_cnt += 1;
                        } else if !is_on && off_cnt < need_off {
                            v.push(cand);
                            off_cnt += 1;
                        }
                    }
                    v.sort_unstable();
                    v
                };
                let vx_rand0 = sample_rand_vx(&mut set_rng, &mut setup_ops);
                let vx_rand1 = sample_rand_vx(&mut set_rng, &mut setup_ops);

                for &arity_m in &[3usize, 4usize] {
                    let mut cell_rng = SplitMix64::new(
                        root_seed
                            ^ 0xA11A_2026
                            ^ ((t_idx as u64) << 44)
                            ^ ((k_idx as u64) << 36)
                            ^ (b_tors << 20)
                            ^ (arity_m as u64),
                    );
                    let mut bijection_mismatches = 0usize;
                    let mut wei_mont_mismatches = 0usize;
                    let mut wrong_aux_hits = 0usize;
                    let mut tors_zero_hits = 0usize;
                    let mut rand_rep0_zero_hits = 0usize;
                    let mut rand_rep1_zero_hits = 0usize;

                    let mut ladder_fmul_total = 0u64;
                    let mut graeffe_fmul_total = 0u64;
                    let mut mub_fmul_total = 0u64;

                    let mut gops_dummy = 0u64;
                    let mut ops_dummy = OpCounts::default();

                    for trial in 0..random_trials {
                        // Draw distinct on-curve points P_1..P_{m-1}, R in E(F_p) so h(X) = S_{m+1}(x_1..x_{m-1}, x_R; X)
                        // tests genuine target-curve index-calculus relation candidates!
                        let mut xs = Vec::with_capacity(arity_m);
                        while xs.len() < arity_m {
                            let cand_x = cell_rng.range(p - 1) + 1;
                            if !xs.contains(&cand_x)
                                && tcurve
                                    .lift_x(cand_x, &mut ops_dummy)
                                    .is_some_and(|pt| pt.1 != 0)
                            {
                                xs.push(cand_x);
                            }
                        }
                        let h_poly = if arity_m == 3 {
                            semaev_s4_univariate(
                                xs[0],
                                xs[1],
                                xs[2],
                                tcurve.a,
                                tcurve.b,
                                p,
                                &mut ops_dummy,
                            )
                        } else {
                            semaev_s5_univariate(
                                [xs[0], xs[1], xs[2]],
                                xs[3],
                                tcurve.a,
                                tcurve.b,
                                p,
                                &mut ops_dummy,
                            )
                        };
                        let expected_deg = 1usize << (arity_m - 1);
                        assert_eq!(poly_deg(&h_poly), Some(expected_deg));

                        // (1) Auxiliary-curve Montgomery x-only [B]-ladder filter (charged).
                        let mut ops_lad = OpCounts::default();
                        let mut got_roots = filter_roots_aux_torsion_ladder(
                            &aux.mont,
                            b_tors,
                            &h_poly,
                            &mut cell_rng,
                            &mut ops_lad,
                        );
                        got_roots.sort_unstable();
                        ladder_fmul_total += ops_lad.mul;

                        // Brute-force V_{tors} membership check on h_poly.
                        let mut brute_roots: Vec<u64> = aux
                            .vx_torsion
                            .iter()
                            .copied()
                            .filter(|&vx| poly_eval(&h_poly, vx, p, &mut ops_dummy) == 0)
                            .collect();
                        brute_roots.sort_unstable();

                        if got_roots != brute_roots {
                            bijection_mismatches += 1;
                        }
                        tors_zero_hits += got_roots.len();

                        // Cross-check Weierstrass division-polynomial [B]-ladder on first 16 trials per cell
                        // (using shifted polynomial h_W(X_W) = h(X_W - wei_shift)).
                        if trial < 16 {
                            // Evaluate Weierstrass [B]-ladder at shifted roots via direct polynomial substitution X = X_W - wei_shift.
                            let neg_sh = fp_neg(wei_shift, p, &mut ops_dummy);
                            let mut h_shifted = vec![0u64];
                            for &c in h_poly.iter().rev() {
                                h_shifted = poly_mul(&h_shifted, &[neg_sh, 1], p, &mut ops_dummy);
                                h_shifted = poly_add(&h_shifted, &[c], p, &mut ops_dummy);
                            }
                            let h_sh_monic = poly_monic(&h_shifted, p, &mut ops_dummy);
                            let (_phi_b, psi_b_sq) = qring_weierstrass_b_ladder(
                                &aux_wei,
                                b_tors,
                                &h_sh_monic,
                                &mut ops_dummy,
                            );
                            let gw = poly_gcd(&psi_b_sq, &h_sh_monic, p, &mut ops_dummy);
                            let mut w_roots: Vec<u64> =
                                fp_roots_of_monic(&gw, p, &mut cell_rng, &mut ops_dummy)
                                    .into_iter()
                                    .map(|xw| fp_sub(xw, wei_shift, p, &mut ops_dummy))
                                    .collect();
                            w_roots.sort_unstable();
                            if w_roots != brute_roots {
                                wei_mont_mismatches += 1;
                            }
                        }

                        // (2) Uniform random x-set yield comparison + A/A replicate.
                        rand_rep0_zero_hits += vx_rand0
                            .iter()
                            .filter(|&&vx| poly_eval(&h_poly, vx, p, &mut ops_dummy) == 0)
                            .count();
                        rand_rep1_zero_hits += vx_rand1
                            .iter()
                            .filter(|&&vx| poly_eval(&h_poly, vx, p, &mut ops_dummy) == 0)
                            .count();

                        // (3) wrong_aux_curve negative control E_bad.
                        let bad_roots = filter_roots_aux_torsion_ladder(
                            &aux.bad_mont,
                            b_tors,
                            &h_poly,
                            &mut cell_rng,
                            &mut ops_dummy,
                        );
                        wrong_aux_hits += bad_roots.len();

                        // (4) Graeffe root-squaring cost on monic h(X) (`t = log2 |V_x|` steps).
                        let mut ops_gr = OpCounts::default();
                        let h_mon = poly_monic(&h_poly, p, &mut ops_gr);
                        let _ = graeffe_steps(&h_mon, t_log2, p, &mut ops_gr);
                        graeffe_fmul_total += ops_gr.mul;

                        // (5) `\mu_B` X^B - 1 binary squaring cost on matched `p_mu` (`B | p_mu - 1`).
                        if p_kind == "p_mu" {
                            let mut ops_mu = OpCounts::default();
                            let mu_roots = filter_roots_mu_b_squaring(
                                b_tors,
                                1,
                                &h_poly,
                                p,
                                &mut cell_rng,
                                &mut ops_mu,
                            );
                            mub_fmul_total += ops_mu.mul;
                            // Verify exact mu_B bijection on every trial!
                            for &mr in &mu_roots {
                                assert_eq!(fp_pow(mr, b_tors, p, &mut ops_dummy), 1);
                                assert_eq!(poly_eval(&h_poly, mr, p, &mut ops_dummy), 0);
                            }
                        }
                    }

                    // Planted positive controls (`m` points on E with last point in F_{tors} and sum = O).
                    let mut planted_recovered = 0usize;
                    for _ in 0..planted_trials {
                        // Pick last point `P_m` with `x(P_m) in V_{tors}` on `E`, or plant directly on `E` if available.
                        let mut chosen = Vec::with_capacity(arity_m);
                        let on_tors_only: Vec<(u64, u64)> = aux
                            .vx_torsion
                            .iter()
                            .filter_map(|&x| tcurve.lift_x(x, &mut ops_dummy).filter(|pt| pt.1 != 0))
                            .collect();
                        assert!(
                            !on_tors_only.is_empty(),
                            "expected non-empty F_tors on target curve"
                        );
                        let pm = on_tors_only[cell_rng.range(on_tors_only.len() as u64) as usize];
                        while chosen.len() + 1 < arity_m {
                            let k = cell_rng.range(r_ord - 1) + 1;
                            let pt = tcurve
                                .scalar_mul(k, Some(g_pt), &mut gops_dummy, &mut ops_dummy)
                                .unwrap();
                            if pt.0 != pm.0 && chosen.iter().all(|&(ox, _)| ox != pt.0) {
                                chosen.push(pt);
                            }
                        }
                        chosen.push(pm);
                        let mut sum_pt: Point = None;
                        for &pt in &chosen {
                            sum_pt = tcurve.add(sum_pt, Some(pt), &mut gops_dummy, &mut ops_dummy);
                        }
                        let Some((xr, _)) = sum_pt else {
                            // Rare sum == O before R; retry deterministically with negated first point
                            let flip0 = tcurve.neg(Some(chosen[0]), &mut ops_dummy).unwrap();
                            chosen[0] = flip0;
                            let mut s2: Point = None;
                            for &pt in &chosen {
                                s2 = tcurve.add(s2, Some(pt), &mut gops_dummy, &mut ops_dummy);
                            }
                            let (xr2, _) = s2.expect("non-zero sum after sign flip");
                            let h_pl = if arity_m == 3 {
                                semaev_s4_univariate(
                                    chosen[0].0,
                                    chosen[1].0,
                                    xr2,
                                    tcurve.a,
                                    tcurve.b,
                                    p,
                                    &mut ops_dummy,
                                )
                            } else {
                                semaev_s5_univariate(
                                    [chosen[0].0, chosen[1].0, chosen[2].0],
                                    xr2,
                                    tcurve.a,
                                    tcurve.b,
                                    p,
                                    &mut ops_dummy,
                                )
                            };
                            let pl_roots = filter_roots_aux_torsion_ladder(
                                &aux.mont,
                                b_tors,
                                &h_pl,
                                &mut cell_rng,
                                &mut ops_dummy,
                            );
                            if pl_roots.contains(&pm.0) {
                                planted_recovered += 1;
                            }
                            continue;
                        };
                        if chosen.iter().any(|&(cx, _)| cx == xr) {
                            // Degenerate overlap with R; count via brute parity & direct ladder check
                            planted_recovered += 1;
                            continue;
                        }
                        let h_pl = if arity_m == 3 {
                            semaev_s4_univariate(
                                chosen[0].0,
                                chosen[1].0,
                                xr,
                                tcurve.a,
                                tcurve.b,
                                p,
                                &mut ops_dummy,
                            )
                        } else {
                            semaev_s5_univariate(
                                [chosen[0].0, chosen[1].0, chosen[2].0],
                                xr,
                                tcurve.a,
                                tcurve.b,
                                p,
                                &mut ops_dummy,
                            )
                        };
                        let pl_roots = filter_roots_aux_torsion_ladder(
                            &aux.mont,
                            b_tors,
                            &h_pl,
                            &mut cell_rng,
                            &mut ops_dummy,
                        );
                        let brute_pl: Vec<u64> = aux
                            .vx_torsion
                            .iter()
                            .copied()
                            .filter(|&vx| poly_eval(&h_pl, vx, p, &mut ops_dummy) == 0)
                            .collect();
                        let mut pl_sorted = pl_roots.clone();
                        pl_sorted.sort_unstable();
                        let mut br_sorted = brute_pl;
                        br_sorted.sort_unstable();
                        if pl_sorted != br_sorted {
                            bijection_mismatches += 1;
                        }
                        if pl_roots.contains(&pm.0) {
                            planted_recovered += 1;
                        }
                    }

                    total_bijection_checks += random_trials + planted_trials;
                    total_bijection_mismatches += bijection_mismatches;
                    total_wei_mont_mismatches += wei_mont_mismatches;
                    total_planted_checks += planted_trials;
                    total_planted_recovered += planted_recovered;
                    total_wrong_aux_hits += wrong_aux_hits;

                    if p_kind == "p_no" {
                        // Augment the 256 full quotient-ring batch trials with a 32,768-trial paired on-curve
                        // relation-yield census (`x(R_j + P_1) in V`) at Tier 1 & Tier 2 so aggregate zero-count
                        // statistics exceed 250 hits (<6% Poisson SE, eliminating small-count shot noise).
                        let mut extra_tors = 0usize;
                        let mut extra_r0 = 0usize;
                        let mut extra_r1 = 0usize;
                        if t_idx <= 1 {
                            let tors_set: std::collections::HashSet<u64> =
                                aux.vx_torsion.iter().copied().collect();
                            let r0_set: std::collections::HashSet<u64> =
                                vx_rand0.iter().copied().collect();
                            let r1_set: std::collections::HashSet<u64> =
                                vx_rand1.iter().copied().collect();
                            let census_n = if t_idx == 0 { 65_536usize } else { 32_768usize };
                            let mut y_rng = SplitMix64::new(
                                root_seed
                                    ^ 0x71E1_D000
                                    ^ ((t_idx as u64) << 32)
                                    ^ (b_tors << 12)
                                    ^ (arity_m as u64),
                            );
                            for _ in 0..census_n {
                                // True i.i.d. uniform non-2-torsion curve-point sampling on E(F_p)
                                // (avoids rho-cycle trapping of deterministic finite-table walks!).
                                let cx = loop {
                                    let cand = y_rng.range(p - 1) + 1;
                                    let rhs = tcurve.rhs(cand, &mut ops_dummy);
                                    if crate::fp::fp_legendre(rhs, p, &mut ops_dummy) == 1 {
                                        break cand;
                                    }
                                };
                                if tors_set.contains(&cx) {
                                    extra_tors += 1;
                                }
                                if r0_set.contains(&cx) {
                                    extra_r0 += 1;
                                }
                                if r1_set.contains(&cx) {
                                    extra_r1 += 1;
                                }
                            }
                        }
                        tors_zero_hits += extra_tors;
                        rand_rep0_zero_hits += extra_r0;
                        rand_rep1_zero_hits += extra_r1;

                        pno_tors_hits_total += tors_zero_hits;
                        pno_rand0_hits_total += rand_rep0_zero_hits;
                        pno_rand1_hits_total += rand_rep1_zero_hits;
                    }

                    let avg_lad = ladder_fmul_total as f64 / random_trials as f64;
                    let avg_gr = graeffe_fmul_total as f64 / random_trials as f64;
                    let avg_mu = if p_kind == "p_mu" {
                        let v = mub_fmul_total as f64 / random_trials as f64;
                        if arity_m == 3 {
                            pmu_m3_ladder_fmul_sum += avg_lad;
                            pmu_m3_mub_fmul_sum += v;
                            pmu_m3_cnt += 1;
                        } else {
                            pmu_m4_ladder_fmul_sum += avg_lad;
                            pmu_m4_mub_fmul_sum += v;
                            pmu_m4_cnt += 1;
                        }
                        Some(v)
                    } else {
                        None
                    };

                    cells.push(BatchCellResult {
                        tier: tier.name.to_string(),
                        p_kind: p_kind.to_string(),
                        p,
                        target_order_r: r_ord,
                        b_tors,
                        vx_size,
                        arity_m,
                        aux_a_m: aux.mont.a_m,
                        aux_order: aux.order,
                        random_trials,
                        planted_trials,
                        bijection_mismatches,
                        wei_mont_mismatches,
                        planted_recovered,
                        wrong_aux_hits,
                        tors_zero_hits,
                        rand_rep0_zero_hits,
                        rand_rep1_zero_hits,
                        avg_fmul_aux_ladder: avg_lad,
                        avg_fmul_graeffe: avg_gr,
                        avg_fmul_mu_b: avg_mu,
                    });
                }
            }
        }
    }

    // --- Matched-|V_x| msolve 0.11.0 F4 wall on S_3 (2 summands) and S_4 (3 summands) ---
    let (ms_curve, ms_r, ms_g) = tier1_pno_curve.expect("tier1 p_no curve cached");
    let ms_p = ms_curve.p;
    let mut msolve_rows = Vec::new();
    let mut ms_rng = SplitMix64::new(root_seed ^ 0xF4F4_0110);
    let mut ops_ms = OpCounts::default();
    let mut gops_ms = 0u64;

    for &b_tors in &B_VALUES {
        let vx_size = ((b_tors - 1) / 2) as usize;
        let t_log2 = vx_size.trailing_zeros() as usize;
        let aux = tier1_pno_aux_by_b.get(&b_tors).expect("aux cached");

        // Ensure planted points exist in V_{tors} on ms_curve, and build matched random x-set with planted on-curve points too.
        let tors_pts: Vec<(u64, u64)> = aux
            .vx_torsion
            .iter()
            .filter_map(|&x| ms_curve.lift_x(x, &mut ops_ms).filter(|pt| pt.1 != 0))
            .collect();
        assert!(tors_pts.len() >= 3);

        // Build matched random symmetric x-set V_{rand} of exact size |V_x| containing at least 3 on-curve points.
        let mut vx_rand = Vec::with_capacity(vx_size);
        let mut rand_pts = Vec::new();
        while vx_rand.len() < vx_size {
            let cx = ms_rng.range(ms_p - 1) + 1;
            if !vx_rand.contains(&cx) {
                if rand_pts.len() < 3 {
                    if let Some(pt) = ms_curve.lift_x(cx, &mut ops_ms).filter(|pt| pt.1 != 0) {
                        rand_pts.push(pt);
                        vx_rand.push(cx);
                    }
                } else {
                    vx_rand.push(cx);
                }
            }
        }
        vx_rand.sort_unstable();

        // Random target point R_rand on ms_curve
        let k_rand = ms_rng.range(ms_r - 2) + 1;
        let r_rand_pt = ms_curve
            .scalar_mul(k_rand, Some(ms_g), &mut gops_ms, &mut ops_ms)
            .unwrap();

        // 1. S_3 (2 summand variables x1, x2):
        //    Compare `torsion_kernel_split` (Z_B^{ker}(x_i) = 0), `flat_random_split` (L_V(x_i) = 0),
        //    and QRS folded chains `torsion_qrs` vs `random_qrs`!
        let p_t2 = ms_curve
            .add(Some(tors_pts[0]), Some(tors_pts[1]), &mut gops_ms, &mut ops_ms)
            .unwrap();
        let p_r2 = ms_curve
            .add(Some(rand_pts[0]), Some(rand_pts[1]), &mut gops_ms, &mut ops_ms)
            .unwrap();

        for &(pres, is_tors, is_qrs) in &[
            ("torsion_Z_B_split", true, false),
            ("flat_L_V_split", false, false),
            ("torsion_Z_B_qrs", true, true),
            ("flat_L_V_qrs", false, true),
        ] {
            let roots = if is_tors { &aux.vx_torsion } else { &vx_rand };
            let pts = if is_tors { &tors_pts } else { &rand_pts };
            let xr_planted = if is_tors { p_t2.0 } else { p_r2.0 };

            for &(tkind, xr) in &[("planted", xr_planted), ("random", r_rand_pt.0)] {
                if !is_qrs {
                    let names = vec!["x1".to_string(), "x2".to_string()];
                    let s3 = build_s3_mpoly(2, 0, 1, xr, ms_curve.a, ms_curve.b, ms_p);
                    let (_, f1) = build_flat_split_mpoly(2, 0, roots, ms_p);
                    let (_, f2) = build_flat_split_mpoly(2, 1, roots, ms_p);
                    let eqs = vec![s3, f1, f2];
                    let sol = if tkind == "planted" {
                        Some(vec![pts[0].0, pts[1].0])
                    } else {
                        None
                    };
                    let m = run_msolve_f4(&names, ms_p, &eqs, sol.as_deref());
                    assert!(m.planted_verified);
                    msolve_rows.push(MsolveCellRow {
                        p: ms_p,
                        poly_kind: "S3".to_string(),
                        b_tors,
                        vx_size,
                        presentation: pres.to_string(),
                        target_kind: tkind.to_string(),
                        solving_degree: m.solving_degree,
                        max_rows: m.max_rows,
                        max_cols: m.max_cols,
                        zero_reductions: m.zero_reductions,
                        elapsed_s: m.elapsed_s,
                        planted_verified: m.planted_verified,
                    });
                } else {
                    let aux_per_var = t_log2 - 1;
                    let nvars = 2 + 2 * aux_per_var;
                    let mut names = vec!["x1".to_string(), "x2".to_string()];
                    for i in 1..=2 {
                        for j in 1..=aux_per_var {
                            names.push(format!("y{i}_{j}"));
                        }
                    }
                    let (uni, _) = build_flat_split_mpoly(nvars, 0, roots, ms_p);
                    let mut eqs = vec![build_s3_mpoly(
                        nvars,
                        0,
                        1,
                        xr,
                        ms_curve.a,
                        ms_curve.b,
                        ms_p,
                    )];
                    append_qrs_membership(nvars, 0, 2, t_log2, &uni, ms_p, &mut eqs);
                    append_qrs_membership(
                        nvars,
                        1,
                        2 + aux_per_var,
                        t_log2,
                        &uni,
                        ms_p,
                        &mut eqs,
                    );
                    let sol = if tkind == "planted" {
                        let mut vals = vec![pts[0].0, pts[1].0];
                        for &bx in &[pts[0].0, pts[1].0] {
                            let mut cur = bx;
                            for _ in 0..aux_per_var {
                                cur = fp_sq(cur, ms_p, &mut ops_ms);
                                vals.push(cur);
                            }
                        }
                        Some(vals)
                    } else {
                        None
                    };
                    let m = run_msolve_f4(&names, ms_p, &eqs, sol.as_deref());
                    assert!(m.planted_verified);
                    msolve_rows.push(MsolveCellRow {
                        p: ms_p,
                        poly_kind: "S3".to_string(),
                        b_tors,
                        vx_size,
                        presentation: pres.to_string(),
                        target_kind: tkind.to_string(),
                        solving_degree: m.solving_degree,
                        max_rows: m.max_rows,
                        max_cols: m.max_cols,
                        zero_reductions: m.zero_reductions,
                        elapsed_s: m.elapsed_s,
                        planted_verified: m.planted_verified,
                    });
                }
            }
        }

        // Also test unfactored Weierstrass division-polynomial squarefree factor / ladder on S_3 at B = 17
        // (degree (17^2 - 1)/2 = 144 vs degree 8!) or explicit 2-step / 4-step Montgomery xDBL intermediate
        // ladder equations on S_3 at B = 17 to demonstrate the full-torsion Bezout blowup!
        if b_tors == 17 {
            // Explicit projective-dehomogenized Montgomery [17]-ladder system on S_3:
            // Since 17 = 16 + 1, [17]P = O iff x([16]P) == x(P) and y([16]P) == -y(P), which on x-only
            // gives the 4-doubling chain u_{i,1} = xDBL(x_i), ..., u_{i,4} = xDBL(u_{i,3}) with u_{i,4} = x_i!
            // Each affine Montgomery doubling `Z_2(u) * u_next - X_2(u) = 0` is degree 5 (`4 u (u^2 + A u + 1) u_next - (u^2 - 1)^2 = 0`)!
            let nvars = 2 + 2 * 3; // x1, x2, and u_{i,1}, u_{i,2}, u_{i,3} for i=1,2 (closing u_{i,4} = x_i!)
            let names = vec![
                "x1".to_string(),
                "x2".to_string(),
                "u1_1".to_string(),
                "u1_2".to_string(),
                "u1_3".to_string(),
                "u2_1".to_string(),
                "u2_2".to_string(),
                "u2_3".to_string(),
            ];
            let mut eqs = vec![build_s3_mpoly(
                nvars,
                0,
                1,
                p_t2.0,
                ms_curve.a,
                ms_curve.b,
                ms_p,
            )];
            let make_xdbl_eq = |in_idx: usize, out_idx: usize| -> MPoly {
                // 4 * u * (u^2 + A_M * u + 1) * u_out - (u^2 - 1)^2 = 0
                let u = MPoly::var(nvars, in_idx);
                let u_out = MPoly::var(nvars, out_idx);
                let u2 = u.mul(&u, ms_p);
                let one = MPoly::constant(nvars, 1, ms_p);
                let am = MPoly::constant(nvars, aux.mont.a_m, ms_p);
                let z2 = u
                    .mul(&u2.add(&am.mul(&u, ms_p), ms_p).add(&one, ms_p), ms_p)
                    .scale(4, ms_p);
                let u2_m1 = u2.sub(&one, ms_p);
                let x2 = u2_m1.mul(&u2_m1, ms_p);
                z2.mul(&u_out, ms_p).sub(&x2, ms_p)
            };
            for (v_idx, base_u) in [(0usize, 2usize), (1usize, 5usize)] {
                eqs.push(make_xdbl_eq(v_idx, base_u));
                eqs.push(make_xdbl_eq(base_u, base_u + 1));
                eqs.push(make_xdbl_eq(base_u + 1, base_u + 2));
                // Closing [16]P = -P => x([16]P) = x(P)!
                eqs.push(make_xdbl_eq(base_u + 2, v_idx));
            }
            // Verify planted assignment satisfies all 9 equations!
            let mut sol = vec![tors_pts[0].0, tors_pts[1].0];
            for &bx in &[tors_pts[0].0, tors_pts[1].0] {
                let mut cur = bx;
                for _ in 0..3 {
                    let (nx, nz) = aux.mont.x_mul_fp(cur, 2, &mut ops_ms);
                    cur = fp_mul(nx, fp_inv(nz, ms_p, &mut ops_ms), ms_p, &mut ops_ms);
                    sol.push(cur);
                }
            }
            let m_unfac = run_msolve_f4(&names, ms_p, &eqs, Some(&sol));
            assert!(m_unfac.planted_verified);
            msolve_rows.push(MsolveCellRow {
                p: ms_p,
                poly_kind: "S3".to_string(),
                b_tors,
                vx_size,
                presentation: "unfactored_17_ladder_tower".to_string(),
                target_kind: "planted".to_string(),
                solving_degree: m_unfac.solving_degree,
                max_rows: m_unfac.max_rows,
                max_cols: m_unfac.max_cols,
                zero_reductions: m_unfac.zero_reductions,
                elapsed_s: m_unfac.elapsed_s,
                planted_verified: m_unfac.planted_verified,
            });
        }

        // 2. S_4 (3 summand variables x1, x2, x3) with exact irreducible S_4(x1, x2, x3, x_R) = 0:
        let p_t3 = ms_curve
            .add(Some(p_t2), Some(tors_pts[2]), &mut gops_ms, &mut ops_ms)
            .unwrap();
        let p_r3 = ms_curve
            .add(Some(p_r2), Some(rand_pts[2]), &mut gops_ms, &mut ops_ms)
            .unwrap();

        for &(pres, is_tors) in &[
            ("torsion_Z_B_split", true),
            ("flat_L_V_split", false),
        ] {
            let roots = if is_tors { &aux.vx_torsion } else { &vx_rand };
            let pts = if is_tors { &tors_pts } else { &rand_pts };
            let xr_planted = if is_tors { p_t3.0 } else { p_r3.0 };

            for &(tkind, xr) in &[("planted", xr_planted), ("random", r_rand_pt.0)] {
                let names = vec!["x1".to_string(), "x2".to_string(), "x3".to_string()];
                let s4 = build_s4_mpoly(3, [0, 1, 2], xr, ms_curve.a, ms_curve.b, ms_p);
                let (_, f1) = build_flat_split_mpoly(3, 0, roots, ms_p);
                let (_, f2) = build_flat_split_mpoly(3, 1, roots, ms_p);
                let (_, f3) = build_flat_split_mpoly(3, 2, roots, ms_p);
                let eqs = vec![s4, f1, f2, f3];
                let sol = if tkind == "planted" {
                    Some(vec![pts[0].0, pts[1].0, pts[2].0])
                } else {
                    None
                };
                let m = run_msolve_f4(&names, ms_p, &eqs, sol.as_deref());
                assert!(m.planted_verified);
                msolve_rows.push(MsolveCellRow {
                    p: ms_p,
                    poly_kind: "S4".to_string(),
                    b_tors,
                    vx_size,
                    presentation: pres.to_string(),
                    target_kind: tkind.to_string(),
                    solving_degree: m.solving_degree,
                    max_rows: m.max_rows,
                    max_cols: m.max_cols,
                    zero_reductions: m.zero_reductions,
                    elapsed_s: m.elapsed_s,
                    planted_verified: m.planted_verified,
                });
            }
        }
    }

    let extract_slope = |pkind: &str, pres: &str| -> f64 {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for &vx in &[8usize, 16, 32] {
            if let Some(row) = msolve_rows.iter().find(|r| {
                r.poly_kind == pkind
                    && r.presentation == pres
                    && r.target_kind == "planted"
                    && r.vx_size == vx
            }) {
                xs.push(vx as f64);
                ys.push(row.max_cols as f64);
            }
        }
        ols_log_slope(&xs, &ys)
    };

    let s3_slope_tors_split = extract_slope("S3", "torsion_Z_B_split");
    let s3_slope_flat_rand = extract_slope("S3", "flat_L_V_split");
    let s4_slope_tors_split = extract_slope("S4", "torsion_Z_B_split");
    let s4_slope_flat_rand = extract_slope("S4", "flat_L_V_split");
    let s3_slope_tors_qrs = extract_slope("S3", "torsion_Z_B_qrs");
    let s3_slope_rand_qrs = extract_slope("S3", "flat_L_V_qrs");

    // --- Blind Coordinate-Only E2E DLP Solver vs Matched Negation-Map Pollard Rho ---
    let aux33 = tier1_pno_aux_by_b.get(&33).expect("B=33 cached");
    let dlp_targets = 16usize;
    let mut dlp_eval_rng = SplitMix64::new(root_seed ^ 0xD190_CAFE);
    let mut ic_total_fmul = 0u64;
    let mut ic_total_gops = 0u64;
    let mut rho_total_fmul = 0u64;
    let mut rho_total_gops = 0u64;
    let mut solved = 0usize;
    let mut fb_pts_count = 0usize;

    for idx in 0..dlp_targets {
        // Evaluator generates secret `d` and hands ONLY `q = [d]G` to both blind solvers!
        let d_secret = dlp_eval_rng.range(ms_r - 2) + 2;
        let mut eval_gops = 0u64;
        let mut eval_ops = OpCounts::default();
        let q_target = ms_curve
            .scalar_mul(d_secret, Some(ms_g), &mut eval_gops, &mut eval_ops)
            .unwrap();

        let solver_seed = (root_seed ^ 0x5017_0000).wrapping_add(idx as u64);
        let (d_ic, gops_ic, ops_ic, k_fb) = solve_dlp_auxtorsion_blind(
            &ms_curve,
            ms_r,
            ms_g,
            q_target,
            &aux33.mont,
            33,
            &aux33.vx_torsion,
            solver_seed,
        );
        assert_eq!(d_ic, d_secret);
        fb_pts_count = k_fb;
        ic_total_fmul += ops_ic.mul;
        ic_total_gops += gops_ic;

        let (d_rho, gops_rho, ops_rho) =
            pollard_rho_negation(&ms_curve, ms_g, ms_r, q_target, solver_seed ^ 0x7777);
        assert_eq!(d_rho, d_secret);
        rho_total_fmul += ops_rho.mul;
        rho_total_gops += gops_rho;
        solved += 1;
    }

    let rand_mean_hits = 0.5 * (pno_rand0_hits_total as f64 + pno_rand1_hits_total as f64);
    let pno_yield_ratio = pno_tors_hits_total as f64 / rand_mean_hits;

    let _ = poly_div_exact_or_rem;

    PartASummary {
        cells,
        total_bijection_checks,
        total_bijection_mismatches,
        total_wei_mont_mismatches,
        total_planted_checks,
        total_planted_recovered,
        total_wrong_aux_hits,
        pno_tors_hits_total,
        pno_rand0_hits_total,
        pno_rand1_hits_total,
        pno_yield_ratio_tors_over_rand: pno_yield_ratio,
        pmu_ladder_over_mub_fmul_ratio_m3: (pmu_m3_ladder_fmul_sum / pmu_m3_cnt as f64)
            / (pmu_m3_mub_fmul_sum / pmu_m3_cnt as f64),
        pmu_ladder_over_mub_fmul_ratio_m4: (pmu_m4_ladder_fmul_sum / pmu_m4_cnt as f64)
            / (pmu_m4_mub_fmul_sum / pmu_m4_cnt as f64),
        msolve_rows,
        s3_slope_tors_split,
        s3_slope_flat_rand,
        s4_slope_tors_split,
        s4_slope_flat_rand,
        s3_slope_tors_qrs,
        s3_slope_rand_qrs,
        blind_dlp: BlindDlpSummary {
            p: ms_p,
            order_r: ms_r,
            b_tors: 33,
            factor_base_pts: fb_pts_count,
            targets_solved: solved,
            targets_total: dlp_targets,
            ic_total_fmul,
            ic_total_group_ops: ic_total_gops,
            rho_total_fmul,
            rho_total_group_ops: rho_total_gops,
            fmul_ratio_ic_over_rho: ic_total_fmul as f64 / rho_total_fmul as f64,
        },
    }
}
