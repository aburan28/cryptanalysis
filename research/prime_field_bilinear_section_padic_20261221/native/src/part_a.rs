#![forbid(unsafe_code)]

//! Part A: Bilinear Riemann-Roch section (`IDEA-20261109-b43920`), shared-coefficient Mumford norm
//! circuit (`LEAD-ICP-shared-coefficient-membership`), and determinant Semaev `msolve 0.11.0` F4 wall
//! audit across `m in {3, 4}`, `B in {7, 13, 19, 25}`.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::time::Instant;

use crate::fp::{inv_mod, is_prime, mul_mod, neg_mod, sub_mod, AffinePoint, FpCurve};
use crate::mpoly::{MPoly, PolySystem};
use crate::rng::SplitMix64;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ArmA {
    DetSemaev,
    BilinearSection,
    SharedNormCircuit,
}

impl ArmA {
    pub fn as_str(self) -> &'static str {
        match self {
            ArmA::DetSemaev => "det_semaev",
            ArmA::BilinearSection => "bilinear_section",
            ArmA::SharedNormCircuit => "shared_norm_circuit",
        }
    }
}

#[derive(Clone, Debug)]
pub struct CalibrationFixture {
    pub b_deg: u64,
    pub curve: FpCurve,
    pub mu_b: Vec<u64>,
    pub on_curve_mu_b: Vec<(u64, u64)>,
}

#[derive(Clone, Debug)]
pub struct TargetCase {
    pub is_sat: bool,
    pub target: (u64, u64),
    pub planted_witness: Option<Vec<(u64, u64)>>,
}

#[derive(Clone, Debug)]
pub struct MsolveMetrics {
    pub is_sat: bool,
    pub timed_out: bool,
    pub d_wall: u32,
    pub max_f4_rows: u64,
    pub max_f4_cols: u64,
    pub nvars: usize,
    pub neqs: usize,
    pub max_input_deg: u32,
    pub wall_us: u64,
}

#[derive(Clone, Debug)]
pub struct CellSummaryA {
    pub m: usize,
    pub b_deg: u64,
    pub p: u64,
    pub curve_b: u64,
    pub curve_order: u64,
    pub mu_b_abscissae_on_curve: usize,
    pub sat_pool_size: usize,
    pub unsat_pool_size: usize,
    pub rho_mean_group_ops: f64,
    pub rho_mean_fp_muls: f64,
    pub completed_oracle_matches: usize,
    pub completed_arm_runs: usize,
    pub all_three_completed_targets: usize,
    pub all_three_agreed_targets: usize,
    pub total_targets: usize,
    pub arms: Vec<ArmCellStats>,
}

#[derive(Clone, Debug)]
pub struct ArmCellStats {
    pub arm: &'static str,
    pub nvars: usize,
    pub neqs: usize,
    pub max_input_deg: u32,
    pub completed_runs: usize,
    pub censored_runs: usize,
    pub sat_accepted: usize,
    pub unsat_rejected: usize,
    pub oracle_agreements_on_completed: usize,
    pub d_wall_min: u32,
    pub d_wall_max: u32,
    pub d_wall_mean: f64,
    pub max_cols_mean: f64,
    pub max_cols_sat_mean: f64,
    pub max_cols_unsat_mean: f64,
    pub max_cols_peak: u64,
    pub wall_us_mean: f64,
    pub wall_us_median: u64,
}

/// Exact subset-sum decomposition table for `m in {3, 4}` distinct-abscissa points in `mu_B`.
/// Maps each target `R = (x_R, y_R)` (`R != O`, `x_R not in mu_B`) to a canonical witness tuple.
pub fn enumerate_distinct_mub_decompositions(
    curve: &FpCurve,
    mu_b_set: &HashSet<u64>,
    abscissae_pts: &[(u64, u64)], // one canonical (x, y) with y <= (p-1)/2 per on-curve x in mu_B
    m: usize,
) -> HashMap<(u64, u64), Vec<(u64, u64)>> {
    assert!(m == 3 || m == 4);
    let k = abscissae_pts.len();
    let mut witness_map: HashMap<(u64, u64), Vec<(u64, u64)>> = HashMap::new();
    if k < m {
        return witness_map;
    }
    let p = curve.p;
    if m == 3 {
        for i0 in 0..k {
            for i1 in (i0 + 1)..k {
                for i2 in (i1 + 1)..k {
                    for mask in 0..8u8 {
                        let pts: Vec<(u64, u64)> = [i0, i1, i2]
                            .iter()
                            .enumerate()
                            .map(|(bit, &idx)| {
                                let (x, y) = abscissae_pts[idx];
                                if (mask >> bit) & 1 == 1 { (x, neg_mod(y, p)) } else { (x, y) }
                            })
                            .collect();
                        let s01 = curve.add(AffinePoint::Pt(pts[0].0, pts[0].1), AffinePoint::Pt(pts[1].0, pts[1].1));
                        let sum = curve.add(s01, AffinePoint::Pt(pts[2].0, pts[2].1));
                        if let AffinePoint::Pt(xr, yr) = sum {
                            if !mu_b_set.contains(&xr) {
                                witness_map.entry((xr, yr)).or_insert(pts);
                            }
                        }
                    }
                }
            }
        }
    } else {
        for i0 in 0..k {
            for i1 in (i0 + 1)..k {
                for i2 in (i1 + 1)..k {
                    for i3 in (i2 + 1)..k {
                        for mask in 0..16u8 {
                            let pts: Vec<(u64, u64)> = [i0, i1, i2, i3]
                                .iter()
                                .enumerate()
                                .map(|(bit, &idx)| {
                                    let (x, y) = abscissae_pts[idx];
                                    if (mask >> bit) & 1 == 1 { (x, neg_mod(y, p)) } else { (x, y) }
                                })
                                .collect();
                            let s01 = curve.add(AffinePoint::Pt(pts[0].0, pts[0].1), AffinePoint::Pt(pts[1].0, pts[1].1));
                            let s23 = curve.add(AffinePoint::Pt(pts[2].0, pts[2].1), AffinePoint::Pt(pts[3].0, pts[3].1));
                            let sum = curve.add(s01, s23);
                            if let AffinePoint::Pt(xr, yr) = sum {
                                if !mu_b_set.contains(&xr) {
                                    witness_map.entry((xr, yr)).or_insert(pts);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    witness_map
}

/// Deterministic calibration curve selection per frozen `PROTOCOL.md` Section 2.
pub fn select_calibration_fixture(b_deg: u64) -> CalibrationFixture {
    let mut p = 103u64;
    loop {
        if p % b_deg == 1 && is_prime(p) {
            for b in 1..p {
                if let Some(curve) = FpCurve::try_new(p, 3, b) {
                    if !curve.j_is_generic() || curve.order == p || !is_prime(curve.order) {
                        continue;
                    }
                    let mu_b = curve.mu_b_elements(b_deg);
                    let mu_b_set: HashSet<u64> = mu_b.iter().copied().collect();
                    let mut on_curve_mu_b = Vec::new();
                    for &x in &mu_b {
                        let rhs = curve.rhs(x);
                        if rhs != 0 {
                            if let Some(y) = crate::fp::sqrt_mod_prime(rhs, p) {
                                on_curve_mu_b.push((x, y));
                            }
                        }
                    }
                    if on_curve_mu_b.len() < 6 {
                        continue;
                    }
                    // Verify both m=3 and m=4 have >= 10 SAT and >= 10 UNSAT targets with x_R not in mu_B
                    let mut non_mub_total = 0usize;
                    for x in 0..p {
                        if mu_b_set.contains(&x) {
                            continue;
                        }
                        let rhs = curve.rhs(x);
                        if rhs != 0 && crate::fp::sqrt_mod_prime(rhs, p).is_some() {
                            non_mub_total += 2;
                        }
                    }
                    let sat3 = enumerate_distinct_mub_decompositions(&curve, &mu_b_set, &on_curve_mu_b, 3);
                    let sat4 = enumerate_distinct_mub_decompositions(&curve, &mu_b_set, &on_curve_mu_b, 4);
                    if sat3.len() >= 10
                        && sat4.len() >= 10
                        && non_mub_total >= sat3.len() + 10
                        && non_mub_total >= sat4.len() + 10
                    {
                        return CalibrationFixture { b_deg, curve, mu_b, on_curve_mu_b };
                    }
                }
            }
        }
        p += 2;
    }
}

pub fn sample_cell_targets(fixture: &CalibrationFixture, m: usize, replicate: u64) -> (Vec<TargetCase>, usize, usize) {
    let curve = &fixture.curve;
    let p = curve.p;
    let mu_b_set: HashSet<u64> = fixture.mu_b.iter().copied().collect();
    let sat_map = enumerate_distinct_mub_decompositions(curve, &mu_b_set, &fixture.on_curve_mu_b, m);

    let mut sat_keys: Vec<(u64, u64)> = sat_map.keys().copied().collect();
    sat_keys.sort_unstable();
    let sat_pool_size = sat_keys.len();

    let mut unsat_keys: Vec<(u64, u64)> = Vec::new();
    for x in 0..p {
        if mu_b_set.contains(&x) {
            continue;
        }
        let rhs = curve.rhs(x);
        if rhs != 0 {
            if let Some(y) = crate::fp::sqrt_mod_prime(rhs, p) {
                for &pt in &[(x, y), (x, neg_mod(y, p))] {
                    if !sat_map.contains_key(&pt) {
                        unsat_keys.push(pt);
                    }
                }
            }
        }
    }
    unsat_keys.sort_unstable();
    let unsat_pool_size = unsat_keys.len();
    assert!(sat_pool_size >= 10 && unsat_pool_size >= 10);

    let cell_key = format!("m{m}_B{}", fixture.b_deg);
    let mut rng_sat = SplitMix64::from_key("part_a_sat_targets", &cell_key, replicate, 0);
    let mut rng_unsat = SplitMix64::from_key("part_a_unsat_targets", &cell_key, replicate, 0);
    rng_sat.shuffle(&mut sat_keys);
    rng_unsat.shuffle(&mut unsat_keys);

    let mut cases = Vec::with_capacity(20);
    for &t in sat_keys.iter().take(10) {
        cases.push(TargetCase {
            is_sat: true,
            target: t,
            planted_witness: Some(sat_map[&t].clone()),
        });
    }
    for &t in unsat_keys.iter().take(10) {
        cases.push(TargetCase {
            is_sat: false,
            target: t,
            planted_witness: None,
        });
    }
    (cases, sat_pool_size, unsat_pool_size)
}

// ---------------- Semaev S_4 and S_5 Exact Resultant Builders ----------------

/// Coefficients `[c0, c1, c2]` of `S_3(X, Y, Z) = c2(X,Y) Z^2 + c1(X,Y) Z + c0(X,Y)`.
fn semaev_s3_z_coeffs(x: &MPoly, y: &MPoly, a: u64, b: u64, p: u64) -> [MPoly; 3] {
    let ca = MPoly::constant(a, p);
    let c2b = MPoly::constant((2 * b) % p, p);
    let d = x.sub(y);
    let c2 = d.mul(&d);
    let xpy = x.add(y);
    let xy = x.mul(y);
    let c1 = xpy.mul(&xy.add(&ca)).add(&c2b).scale(neg_mod(2 % p, p));
    let xya = xy.sub(&ca);
    let c0 = xya.mul(&xya).sub(&xpy.scale((4 * b) % p));
    [c0, c1, c2]
}

fn det2(a00: &MPoly, a01: &MPoly, a10: &MPoly, a11: &MPoly) -> MPoly {
    a00.mul(a11).sub(&a01.mul(a10))
}

fn det4(m: &[[MPoly; 4]; 4]) -> MPoly {
    // Laplace expansion along rows 0, 1 vs rows 2, 3 (6 pairs of 2x2 minors)
    let pairs: [(usize, usize, usize, usize, bool); 6] = [
        (0, 1, 2, 3, true),
        (0, 2, 1, 3, false),
        (0, 3, 1, 2, true),
        (1, 2, 0, 3, true),
        (1, 3, 0, 2, false),
        (2, 3, 0, 1, true),
    ];
    let p = m[0][0].p;
    let mut acc = MPoly::zero(p);
    for &(c0, c1, d0, d1, pos) in &pairs {
        let top = det2(&m[0][c0], &m[0][c1], &m[1][c0], &m[1][c1]);
        let bot = det2(&m[2][d0], &m[2][d1], &m[3][d0], &m[3][d1]);
        let prod = top.mul(&bot);
        acc = if pos { acc.add(&prod) } else { acc.sub(&prod) };
    }
    acc
}

/// Exact Semaev `S_4(x1, x2, x3, x4) = Res_Z(S_3(x1, x2, Z), S_3(x3, x4, Z))`.
pub fn build_semaev_s4(x1: &MPoly, x2: &MPoly, x3: &MPoly, x4: &MPoly, a: u64, b: u64, p: u64) -> MPoly {
    let [p0, p1, p2] = semaev_s3_z_coeffs(x1, x2, a, b, p);
    let [q0, q1, q2] = semaev_s3_z_coeffs(x3, x4, a, b, p);
    let z = MPoly::zero(p);
    let mat = [
        [p2.clone(), p1.clone(), p0.clone(), z.clone()],
        [z.clone(), p2, p1, p0],
        [q2.clone(), q1.clone(), q0.clone(), z.clone()],
        [z.clone(), q2, q1, q0],
    ];
    det4(&mat)
}

/// Coefficients `[f0, f1, f2, f3, f4]` of `S_4(x1, x2, x3, Z) = sum_{k=0}^4 f_k(x1,x2,x3) Z^k`
/// obtained by exact Lagrange interpolation over 5 field points `Z in {0, 1, 2, 3, 4} subset F_p`.
fn semaev_s4_z_coeffs(x1: &MPoly, x2: &MPoly, x3: &MPoly, a: u64, b: u64, p: u64) -> [MPoly; 5] {
    assert!(p >= 7);
    let mut evals: Vec<MPoly> = Vec::with_capacity(5);
    for z_val in 0..5u64 {
        let zc = MPoly::constant(z_val, p);
        evals.push(build_semaev_s4(x1, x2, x3, &zc, a, b, p));
    }
    // Invert 5x5 Vandermonde at {0, 1, 2, 3, 4} mod p to recover exact monomial coefficients f0..f4
    let mut coeffs = [
        MPoly::zero(p),
        MPoly::zero(p),
        MPoly::zero(p),
        MPoly::zero(p),
        MPoly::zero(p),
    ];
    for (i, ev) in evals.iter().enumerate() {
        // Basis polynomial L_i(Z) = prod_{j != i} (Z - j) / (i - j)
        let mut basis = vec![1u64];
        let mut denom = 1u64;
        for j in 0..5usize {
            if j == i {
                continue;
            }
            denom = mul_mod(denom, sub_mod(i as u64, j as u64, p), p);
            basis = crate::fp::up_mul(&basis, &[neg_mod(j as u64, p), 1], p);
        }
        let inv_d = inv_mod(denom, p);
        for (deg, &bc) in basis.iter().enumerate() {
            let weight = mul_mod(bc, inv_d, p);
            if weight != 0 {
                coeffs[deg] = coeffs[deg].add(&ev.scale(weight));
            }
        }
    }
    coeffs
}

/// Exact Semaev `S_5(x1, x2, x3, x4, xR) = Res_{Z,(4,2)}(S_4(x1,x2,x3,Z), S_3(x4,xR,Z))`
/// via 15-pair Laplace expansion separating `(x1,x2,x3)` rows from univariate `x4` rows.
pub fn build_semaev_s5(
    xs: &[MPoly; 4],
    xr_const: u64,
    curve: &FpCurve,
) -> MPoly {
    let (a, b, p) = (curve.a, curve.b, curve.p);
    let [f0, f1, f2, f3, f4] = semaev_s4_z_coeffs(&xs[0], &xs[1], &xs[2], a, b, p);
    let xr = MPoly::constant(xr_const, p);
    let [g0, g1, g2] = semaev_s3_z_coeffs(&xs[3], &xr, a, b, p);
    let z = MPoly::zero(p);

    // 6x6 Sylvester matrix:
    // Row 0: [f4, f3, f2, f1, f0,  0]
    // Row 1: [ 0, f4, f3, f2, f1, f0]
    // Row 2: [g2, g1, g0,  0,  0,  0]
    // Row 3: [ 0, g2, g1, g0,  0,  0]
    // Row 4: [ 0,  0, g2, g1, g0,  0]
    // Row 5: [ 0,  0,  0, g2, g1, g0]
    let top0 = [f4.clone(), f3.clone(), f2.clone(), f1.clone(), f0.clone(), z.clone()];
    let top1 = [z.clone(), f4, f3, f2, f1, f0];
    let bot = [
        [g2.clone(), g1.clone(), g0.clone(), z.clone(), z.clone(), z.clone()],
        [z.clone(), g2.clone(), g1.clone(), g0.clone(), z.clone(), z.clone()],
        [z.clone(), z.clone(), g2.clone(), g1.clone(), g0.clone(), z.clone()],
        [z.clone(), z.clone(), z.clone(), g2, g1, g0],
    ];

    let mut acc = MPoly::zero(p);
    for c0 in 0..6usize {
        for c1 in (c0 + 1)..6usize {
            let top_minor = det2(&top0[c0], &top0[c1], &top1[c0], &top1[c1]);
            if top_minor.is_zero() {
                continue;
            }
            let mut rem_cols = [0usize; 4];
            let mut ptr = 0usize;
            for c in 0..6usize {
                if c != c0 && c != c1 {
                    rem_cols[ptr] = c;
                    ptr += 1;
                }
            }
            let sub4: [[MPoly; 4]; 4] = std::array::from_fn(|r| {
                std::array::from_fn(|k| bot[r][rem_cols[k]].clone())
            });
            let bot_minor = det4(&sub4);
            if bot_minor.is_zero() {
                continue;
            }
            // Sign of Laplace expansion on rows (0, 1) and columns (c0, c1): (-1)^((0 + 1) + (c0 + c1))
            let odd = (1 + c0 + c1) % 2 == 1;
            let prod = top_minor.mul(&bot_minor);
            acc = if odd { acc.sub(&prod) } else { acc.add(&prod) };
        }
    }
    acc
}

/// Cyclotomic pairwise-distinctness polynomial `Phi_B(xi, xj) = sum_{k=0}^{B-1} xi^k xj^{B-1-k}`.
fn cyclotomic_phi_b(xi: &MPoly, xj: &MPoly, b_deg: u32) -> MPoly {
    let p = xi.p;
    let mut xi_pows = Vec::with_capacity(b_deg as usize);
    let mut xj_pows = Vec::with_capacity(b_deg as usize);
    let mut cur_i = MPoly::constant(1, p);
    let mut cur_j = MPoly::constant(1, p);
    for k in 0..b_deg {
        xi_pows.push(cur_i.clone());
        xj_pows.push(cur_j.clone());
        if k + 1 < b_deg {
            cur_i = cur_i.mul(xi);
            cur_j = cur_j.mul(xj);
        }
    }
    let mut acc = MPoly::zero(p);
    for k in 0..(b_deg as usize) {
        acc = acc.add(&xi_pows[k].mul(&xj_pows[(b_deg as usize) - 1 - k]));
    }
    acc
}

// ---------------- Univariate over MPoly for Shared Norm Circuit ----------------

fn up_mpoly_mul(a: &[MPoly], b: &[MPoly], p: u64) -> Vec<MPoly> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![MPoly::zero(p); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if !bj.is_zero() {
                out[i + j] = out[i + j].add(&ai.mul(bj));
            }
        }
    }
    out
}

/// Remainder of `(X^B - 1) mod U(X)` where `U(X) = X^m + u_{m-1} X^{m-1} + ... + u_0` (`u` length `m`).
fn xb_minus_1_mod_monic_u(u_low_to_high: &[MPoly], b_deg: usize, p: u64) -> Vec<MPoly> {
    let m = u_low_to_high.len();
    assert!(b_deg >= m);
    // Start with X^m == -u_{m-1} X^{m-1} - ... - u_0
    let mut rem: Vec<MPoly> = u_low_to_high.iter().map(|c| c.neg()).collect();
    for _ in m..b_deg {
        // Multiply rem(X) by X and reduce X^m term `lead = rem[m - 1]`
        let lead = rem[m - 1].clone();
        for j in (1..m).rev() {
            rem[j] = rem[j - 1].sub(&lead.mul(&u_low_to_high[j]));
        }
        rem[0] = lead.mul(&u_low_to_high[0]).neg();
    }
    rem[0] = rem[0].sub(&MPoly::constant(1, p));
    rem
}

/// Build any of the 3 `msolve` polynomial systems for `(curve, m, B, target_R)`.
pub fn build_arm_system(curve: &FpCurve, m: usize, b_deg: u64, target: (u64, u64), arm: ArmA) -> PolySystem {
    assert!(m == 3 || m == 4);
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let (xr, yr) = target;
    let mut sys = PolySystem::new(p);

    match arm {
        ArmA::DetSemaev => {
            let xs: Vec<MPoly> = (0..m).map(|i| sys.add_var(&format!("x{i}"))).collect();
            let semaev = if m == 3 {
                let xrc = MPoly::constant(xr, p);
                build_semaev_s4(&xs[0], &xs[1], &xs[2], &xrc, a, b, p)
            } else {
                let arr = [xs[0].clone(), xs[1].clone(), xs[2].clone(), xs[3].clone()];
                build_semaev_s5(&arr, xr, curve)
            };
            sys.push(semaev);
            let one = MPoly::constant(1, p);
            for xi in &xs {
                sys.push(xi.pow(b_deg as u32).sub(&one));
            }
            for i in 0..m {
                for j in (i + 1)..m {
                    sys.push(cyclotomic_phi_b(&xs[i], &xs[j], b_deg as u32));
                }
            }
        }
        ArmA::BilinearSection => {
            // Section coefficients c_0 .. c_{m-1} (monic top pole = 1)
            let cs: Vec<MPoly> = (0..m).map(|j| sys.add_var(&format!("c{j}"))).collect();
            let mut xs = Vec::with_capacity(m);
            let mut ys = Vec::with_capacity(m);
            for i in 0..m {
                xs.push(sys.add_var(&format!("x{i}")));
                ys.push(sys.add_var(&format!("y{i}")));
            }
            let neg_yr = neg_mod(yr, p);
            let eval_section = |x: &MPoly, y: &MPoly| -> MPoly {
                if m == 3 {
                    // L(4O) monic section: c0 + c1*x + c2*y + x^2
                    cs[0].add(&cs[1].mul(x)).add(&cs[2].mul(y)).add(&x.mul(x))
                } else {
                    // L(5O) monic section: c0 + c1*x + c2*y + c3*x^2 + x*y
                    cs[0]
                        .add(&cs[1].mul(x))
                        .add(&cs[2].mul(y))
                        .add(&cs[3].mul(&x.mul(x)))
                        .add(&x.mul(y))
                }
            };
            let xrc = MPoly::constant(xr, p);
            let nyrc = MPoly::constant(neg_yr, p);
            sys.push(eval_section(&xrc, &nyrc));
            let one = MPoly::constant(1, p);
            let cb = MPoly::constant(b, p);
            for i in 0..m {
                sys.push(eval_section(&xs[i], &ys[i]));
                let x2 = xs[i].mul(&xs[i]);
                let x3 = x2.mul(&xs[i]);
                let curve_eq = ys[i].mul(&ys[i]).sub(&x3.add(&xs[i].scale(a)).add(&cb));
                sys.push(curve_eq);
                sys.push(xs[i].pow(b_deg as u32).sub(&one));
            }
            for i in 0..m {
                for j in (i + 1)..m {
                    sys.push(cyclotomic_phi_b(&xs[i], &xs[j], b_deg as u32));
                }
            }
        }
        ArmA::SharedNormCircuit => {
            let cs: Vec<MPoly> = (0..m).map(|j| sys.add_var(&format!("c{j}"))).collect();
            let us: Vec<MPoly> = (0..m).map(|j| sys.add_var(&format!("u{j}"))).collect();
            let neg_yr = neg_mod(yr, p);
            let one = MPoly::constant(1, p);
            let zero = MPoly::zero(p);

            // Target incidence s(x_R, -y_R) = 0
            if m == 3 {
                let target_eq = cs[0]
                    .add(&cs[1].scale(xr))
                    .add(&cs[2].scale(neg_yr))
                    .add(&MPoly::constant(mul_mod(xr, xr, p), p));
                sys.push(target_eq);

                // N(X) = (c0 + c1 X + X^2)^2 - c2^2 (X^3 + a X + b)
                let a_poly = vec![cs[0].clone(), cs[1].clone(), one.clone()];
                let a2 = up_mpoly_mul(&a_poly, &a_poly, p);
                let c2_sq = cs[2].mul(&cs[2]);
                let f_poly = [
                    MPoly::constant(b, p),
                    MPoly::constant(a, p),
                    zero.clone(),
                    one.clone(),
                ];
                let b2f: Vec<MPoly> = f_poly.iter().map(|cf| c2_sq.mul(cf)).collect();

                let mut u_full = us.clone();
                u_full.push(one.clone());
                let x_minus_xr = vec![MPoly::constant(neg_mod(xr, p), p), one.clone()];
                let rhs = up_mpoly_mul(&x_minus_xr, &u_full, p);
                assert_eq!(a2.len(), 5);
                assert_eq!(rhs.len(), 5);
                for deg in 0..4 {
                    let b_term = b2f.get(deg).cloned().unwrap_or_else(|| MPoly::zero(p));
                    sys.push(a2[deg].sub(&b_term).sub(&rhs[deg]));
                }
            } else {
                // L(5O) monic section: A(X) = c0 + c1 X + c3 X^2, B(X) = c2 + X
                let xr2 = mul_mod(xr, xr, p);
                let target_eq = cs[0]
                    .add(&cs[1].scale(xr))
                    .add(&cs[2].scale(neg_yr))
                    .add(&cs[3].scale(xr2))
                    .add(&MPoly::constant(mul_mod(xr, neg_yr, p), p));
                sys.push(target_eq);

                // Monic degree-5 norm: N(X) = (c2 + X)^2 (X^3 + a X + b) - (c0 + c1 X + c3 X^2)^2
                let a_poly = vec![cs[0].clone(), cs[1].clone(), cs[3].clone()];
                let a2 = up_mpoly_mul(&a_poly, &a_poly, p);
                let b_poly = vec![cs[2].clone(), one.clone()];
                let b2 = up_mpoly_mul(&b_poly, &b_poly, p);
                let f_poly = [
                    MPoly::constant(b, p),
                    MPoly::constant(a, p),
                    zero,
                    one.clone(),
                ];
                let b2f = up_mpoly_mul(&b2, &f_poly, p);

                let mut u_full = us.clone();
                u_full.push(one.clone());
                let x_minus_xr = vec![MPoly::constant(neg_mod(xr, p), p), one];
                let rhs = up_mpoly_mul(&x_minus_xr, &u_full, p);
                assert_eq!(b2f.len(), 6);
                assert_eq!(rhs.len(), 6);
                for deg in 0..5 {
                    let a_term = a2.get(deg).cloned().unwrap_or_else(|| MPoly::zero(p));
                    sys.push(b2f[deg].sub(&a_term).sub(&rhs[deg]));
                }
            }

            // Shared quotient-ring mu_B root membership: (X^B - 1) mod U(X) == 0
            let rem = xb_minus_1_mod_monic_u(&us, b_deg as usize, p);
            for r_eq in rem {
                sys.push(r_eq);
            }
        }
    }
    sys
}

/// Construct the exact algebraic witness vector for a planted SAT decomposition `(P_1..P_m)`
/// to independently verify that every equation in all 3 arms evaluates to `0 mod p`.
pub fn construct_planted_witness_vector(
    curve: &FpCurve,
    pts: &[(u64, u64)],
    target: (u64, u64),
    arm: ArmA,
) -> Vec<u64> {
    let m = pts.len();
    let p = curve.p;
    if arm == ArmA::DetSemaev {
        return pts.iter().map(|&(x, _)| x).collect();
    }
    // Solve the m x m linear system over F_p for monic section coefficients c_0 .. c_{m-1}
    // using the first m - 1 points plus -R = (x_R, -y_R) (or all m+1 points, rank m).
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(m + 1);
    let mut all_pts: Vec<(u64, u64)> = pts.to_vec();
    all_pts.push((target.0, neg_mod(target.1, p)));
    for &(x, y) in &all_pts {
        let x2 = mul_mod(x, x, p);
        if m == 3 {
            // c0 + c1*x + c2*y = -x^2
            rows.push(vec![1, x, y, neg_mod(x2, p)]);
        } else {
            // c0 + c1*x + c2*y + c3*x^2 = -x*y
            rows.push(vec![1, x, y, x2, neg_mod(mul_mod(x, y, p), p)]);
        }
    }
    let cs = gaussian_solve_fp(&mut rows, m, p);

    match arm {
        ArmA::BilinearSection => {
            let mut w = cs;
            for &(x, y) in pts {
                w.push(x);
                w.push(y);
            }
            w
        }
        ArmA::SharedNormCircuit => {
            let mut u_poly = vec![1u64];
            for &(x, _) in pts {
                u_poly = crate::fp::up_mul(&u_poly, &[neg_mod(x, p), 1], p);
            }
            assert_eq!(u_poly.len(), m + 1);
            let mut w = cs;
            w.extend_from_slice(&u_poly[..m]);
            w
        }
        ArmA::DetSemaev => unreachable!(),
    }
}

fn gaussian_solve_fp(rows: &mut [Vec<u64>], ncols: usize, p: u64) -> Vec<u64> {
    let nrows = rows.len();
    for (pivot_row, col) in (0..ncols).enumerate() {
        let mut sel = None;
        for (r, row) in rows.iter().enumerate().skip(pivot_row).take(nrows - pivot_row) {
            if row[col] != 0 {
                sel = Some(r);
                break;
            }
        }
        let r_piv = sel.expect("singular Riemann-Roch section matrix on distinct abscissae");
        rows.swap(pivot_row, r_piv);
        let inv = inv_mod(rows[pivot_row][col], p);
        for val in rows[pivot_row].iter_mut().take(ncols + 1).skip(col) {
            *val = mul_mod(*val, inv, p);
        }
        let piv_copy = rows[pivot_row].clone();
        for (r, row) in rows.iter_mut().enumerate() {
            if r != pivot_row && row[col] != 0 {
                let factor = row[col];
                for (c, val) in row.iter_mut().enumerate().take(ncols + 1).skip(col) {
                    *val = sub_mod(*val, mul_mod(factor, piv_copy[c], p), p);
                }
            }
        }
    }
    (0..ncols).map(|i| rows[i][ncols]).collect()
}

// ---------------- Exact `msolve 0.11.0` Runner & F4 Log Parser ----------------

pub fn run_msolve_system(sys: &PolySystem, tag: &str) -> MsolveMetrics {
    run_msolve_system_with_timeout(sys, tag, 20)
}

pub fn run_msolve_system_with_timeout(sys: &PolySystem, tag: &str, timeout_secs: u64) -> MsolveMetrics {
    use std::process::Stdio;
    use std::time::Duration;

    let pid = std::process::id();
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let dir: PathBuf = std::env::temp_dir();
    let in_path = dir.join(format!("msolve_in_{pid}_{tag}_{nanos}.ms"));
    let out_path = dir.join(format!("msolve_out_{pid}_{tag}_{nanos}.ms"));
    let log_path = dir.join(format!("msolve_log_{pid}_{tag}_{nanos}.log"));

    fs::write(&in_path, sys.msolve_input()).expect("failed writing msolve input");
    let log_file = fs::File::create(&log_path).expect("failed creating msolve log");
    let log_err = log_file.try_clone().expect("failed cloning log handle");

    // Cap virtual memory to 3 GiB (< 4 GB RSS policy) and run exact `msolve -v 2 -t 1`
    let cmd_str = format!(
        "ulimit -v 3145728; exec msolve -v 2 -t 1 -f '{}' -o '{}'",
        in_path.display(),
        out_path.display()
    );
    let t0 = Instant::now();
    let mut child = Command::new("sh")
        .arg("-c")
        .arg(&cmd_str)
        .stdout(Stdio::from(log_file))
        .stderr(Stdio::from(log_err))
        .spawn()
        .expect("failed launching msolve 0.11.0");

    let mut timed_out = false;
    loop {
        match child.try_wait() {
            Ok(Some(_status)) => break,
            Ok(None) => {
                if t0.elapsed() > Duration::from_secs(timeout_secs) {
                    timed_out = true;
                    let _ = child.kill();
                    let _ = child.wait();
                    break;
                }
                std::thread::sleep(Duration::from_millis(5));
            }
            Err(e) => panic!("error waiting on msolve: {e}"),
        }
    }
    let wall_us = t0.elapsed().as_micros() as u64;

    let combined_log = fs::read_to_string(&log_path).unwrap_or_default();
    let out_text = fs::read_to_string(&out_path).unwrap_or_default();
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);
    let _ = fs::remove_file(&log_path);

    let trimmed = out_text.trim();
    if trimmed.is_empty() {
        // Virtual memory cap (3 GiB) or timeout before output file flush -> censored run
        timed_out = true;
    }
    let is_sat = if timed_out {
        false
    } else {
        !trimmed.starts_with("[-1]")
    };

    let (mut d_wall, max_f4_rows, max_f4_cols) = parse_msolve_f4_log(&combined_log);
    let max_input_deg = sys.eqs.iter().map(|e| e.total_degree()).max().unwrap_or(0);
    if d_wall == 0 {
        d_wall = max_input_deg;
    }

    MsolveMetrics {
        is_sat,
        timed_out,
        d_wall,
        max_f4_rows,
        max_f4_cols,
        nvars: sys.names.len(),
        neqs: sys.eqs.len(),
        max_input_deg,
        wall_us,
    }
}

pub fn parse_msolve_f4_log(log: &str) -> (u32, u64, u64) {
    let mut d_wall = 0u32;
    let mut max_rows = 0u64;
    let mut max_cols = 0u64;

    for line in log.lines() {
        let tokens: Vec<&str> = line.split_whitespace().collect();
        // Exact msolve 0.11.0 `-v 2` F4 round table row:
        // `<deg> <sel> <pairs> <rows> x <cols> <density%> ...`
        if tokens.len() >= 7 && tokens[4] == "x" && tokens[6].ends_with('%') {
            if let (Ok(deg), Ok(_sel), Ok(_pairs), Ok(rows), Ok(cols)) = (
                tokens[0].parse::<u32>(),
                tokens[1].parse::<u64>(),
                tokens[2].parse::<u64>(),
                tokens[3].parse::<u64>(),
                tokens[5].parse::<u64>(),
            ) {
                d_wall = d_wall.max(deg);
                max_rows = max_rows.max(rows);
                max_cols = max_cols.max(cols);
                continue;
            }
        }
        // Fallback for `input in echelon form R x C` or `max. matrix data R x C`
        for w in tokens.windows(3) {
            if w[1] == "x" {
                if let (Ok(r), Ok(c)) = (w[0].parse::<u64>(), w[2].parse::<u64>()) {
                    max_rows = max_rows.max(r);
                    max_cols = max_cols.max(c);
                }
            }
        }
    }
    (d_wall, max_rows, max_cols)
}

/// Least-squares slope `d y / d x` across `(xs, ys)`.
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

#[derive(Clone, Debug)]
pub struct PartASummary {
    pub cells: Vec<CellSummaryA>,
    pub total_msolve_runs: usize,
    pub total_completed_runs: usize,
    pub total_censored_runs: usize,
    pub total_completed_oracle_matches: usize,
    pub total_all_three_completed_targets: usize,
    pub total_all_three_agreed_targets: usize,
    pub total_paired_targets: usize,
    pub planted_witness_eval_checks: usize,
    pub slopes_m3: BTreeMap<&'static str, (f64, f64)>, // arm -> (d D_wall / d B, d ln(C_max) / d B)
    pub slopes_m4: BTreeMap<&'static str, (f64, f64)>,
    pub falsifier_part_a_fired: bool,
}

pub fn run_part_a_experiment() -> PartASummary {
    use std::sync::atomic::{AtomicUsize, Ordering};

    let b_grid = [7u64, 13, 19, 25];
    let mut fixtures = Vec::with_capacity(b_grid.len());
    for &b_deg in &b_grid {
        fixtures.push(select_calibration_fixture(b_deg));
    }

    let mut cells = Vec::new();
    let mut total_runs = 0usize;
    let mut total_completed = 0usize;
    let mut total_censored = 0usize;
    let mut total_comp_matches = 0usize;
    let mut total_three_comp = 0usize;
    let mut total_three_agreed = 0usize;
    let mut total_targets = 0usize;
    let mut witness_checks = 0usize;

    let arms = [ArmA::DetSemaev, ArmA::BilinearSection, ArmA::SharedNormCircuit];

    for &m in &[3usize, 4usize] {
        for fix in &fixtures {
            let (cases, sat_pool, unsat_pool) = sample_cell_targets(fix, m, 0);

            // Matched 32-partition negation Pollard rho anchor (16 targets)
            let mut rho_rng = SplitMix64::from_key(
                "matched_rho_reference",
                &format!("m{m}_B{}", fix.b_deg),
                0,
                0,
            );
            let mut rho_ops_sum = 0u64;
            let mut rho_muls_sum = 0u64;
            let g_pt = AffinePoint::Pt(fix.curve.gen.0, fix.curve.gen.1);
            for t_idx in 0..16u64 {
                let k_sec = (rho_rng.next_u64() % (fix.curve.order - 1)) + 1;
                let AffinePoint::Pt(qx, qy) = fix.curve.scalar_mul(k_sec, g_pt) else {
                    panic!("generator scalar mul hit infinity");
                };
                let (k_rec, ops, muls) = fix.curve.solve_rho_negation((qx, qy), t_idx + 1);
                assert_eq!(k_rec, k_sec);
                rho_ops_sum += ops;
                rho_muls_sum += muls;
            }

            // Pre-build all 20 x 3 = 60 systems and verify planted algebraic witnesses synchronously
            let mut built_systems: Vec<[PolySystem; 3]> = Vec::with_capacity(cases.len());
            for tc in &cases {
                let sys_triple: [PolySystem; 3] = std::array::from_fn(|a_idx| {
                    let arm = arms[a_idx];
                    let sys = build_arm_system(&fix.curve, m, fix.b_deg, tc.target, arm);
                    if let Some(ref pts) = tc.planted_witness {
                        let wvec = construct_planted_witness_vector(&fix.curve, pts, tc.target, arm);
                        assert!(
                            sys.eval_all_zero(&wvec),
                            "planted witness failed algebraic zero check on {} m={m} B={}",
                            arm.as_str(),
                            fix.b_deg
                        );
                    }
                    sys
                });
                if tc.planted_witness.is_some() {
                    witness_checks += 3;
                }
                built_systems.push(sys_triple);
            }

            // Execute 20 paired targets across 4 single-threaded `-t 1` worker slots
            let next_idx = AtomicUsize::new(0);
            let mut slot_outputs: Vec<Option<[MsolveMetrics; 3]>> = (0..cases.len()).map(|_| None).collect();
            let b_deg_val = fix.b_deg;

            let worker_results: Vec<Vec<(usize, [MsolveMetrics; 3])>> = std::thread::scope(|s| {
                let mut handles = Vec::with_capacity(4);
                for _ in 0..4 {
                    let next_ref = &next_idx;
                    let sys_ref = &built_systems;
                    handles.push(s.spawn(move || {
                        let mut local = Vec::new();
                        loop {
                            let idx = next_ref.fetch_add(1, Ordering::SeqCst);
                            if idx >= sys_ref.len() {
                                break;
                            }
                            let triple: [MsolveMetrics; 3] = std::array::from_fn(|a_idx| {
                                let arm = arms[a_idx];
                                let tag = format!("m{m}_B{b_deg_val}_{}_{idx}", arm.as_str());
                                run_msolve_system(&sys_ref[idx][a_idx], &tag)
                            });
                            local.push((idx, triple));
                        }
                        local
                    }));
                }
                handles.into_iter().map(|h| h.join().expect("worker panicked")).collect()
            });

            for batch in worker_results {
                for (idx, triple) in batch {
                    slot_outputs[idx] = Some(triple);
                }
            }

            let mut per_arm_metrics: [Vec<MsolveMetrics>; 3] = [Vec::new(), Vec::new(), Vec::new()];
            let mut cell_comp_matches = 0usize;
            let mut cell_comp_runs = 0usize;
            let mut cell_three_comp = 0usize;
            let mut cell_three_agreed = 0usize;

            for (case_idx, tc) in cases.iter().enumerate() {
                let triple = slot_outputs[case_idx].take().unwrap();
                let all_done = triple.iter().all(|r| !r.timed_out);
                if all_done {
                    cell_three_comp += 1;
                    if triple[0].is_sat == tc.is_sat
                        && triple[1].is_sat == tc.is_sat
                        && triple[2].is_sat == tc.is_sat
                    {
                        cell_three_agreed += 1;
                    }
                }
                for (a_idx, met) in triple.into_iter().enumerate() {
                    total_runs += 1;
                    if met.timed_out {
                        total_censored += 1;
                    } else {
                        total_completed += 1;
                        cell_comp_runs += 1;
                        assert_eq!(
                            met.is_sat,
                            tc.is_sat,
                            "SAT/UNSAT mismatch vs exact oracle on m={m} B={} arm={} case={case_idx}",
                            fix.b_deg,
                            arms[a_idx].as_str()
                        );
                        cell_comp_matches += 1;
                    }
                    per_arm_metrics[a_idx].push(met);
                }
            }

            total_comp_matches += cell_comp_matches;
            total_three_comp += cell_three_comp;
            total_three_agreed += cell_three_agreed;
            total_targets += cases.len();

            let mut arm_stats = Vec::with_capacity(3);
            for (a_idx, &arm) in arms.iter().enumerate() {
                let ms = &per_arm_metrics[a_idx];
                let n = ms.len() as f64;
                let comp_cnt = ms.iter().filter(|r| !r.timed_out).count();
                let cens_cnt = ms.iter().filter(|r| r.timed_out).count();
                let sat_acc = ms.iter().take(10).filter(|r| !r.timed_out && r.is_sat).count();
                let unsat_rej = ms.iter().skip(10).filter(|r| !r.timed_out && !r.is_sat).count();
                let oracle_ok = sat_acc + unsat_rej;
                let d_min = ms.iter().map(|r| r.d_wall).min().unwrap();
                let d_max = ms.iter().map(|r| r.d_wall).max().unwrap();
                let d_mean = ms.iter().map(|r| r.d_wall as f64).sum::<f64>() / n;
                let cols_mean = ms.iter().map(|r| r.max_f4_cols as f64).sum::<f64>() / n;
                let cols_sat_mean = ms.iter().take(10).map(|r| r.max_f4_cols as f64).sum::<f64>() / 10.0;
                let cols_unsat_mean = ms.iter().skip(10).map(|r| r.max_f4_cols as f64).sum::<f64>() / 10.0;
                let cols_peak = ms.iter().map(|r| r.max_f4_cols).max().unwrap();
                let wall_mean = ms.iter().map(|r| r.wall_us as f64).sum::<f64>() / n;
                let mut walls: Vec<u64> = ms.iter().map(|r| r.wall_us).collect();
                walls.sort_unstable();
                let wall_med = walls[walls.len() / 2];

                arm_stats.push(ArmCellStats {
                    arm: arm.as_str(),
                    nvars: ms[0].nvars,
                    neqs: ms[0].neqs,
                    max_input_deg: ms[0].max_input_deg,
                    completed_runs: comp_cnt,
                    censored_runs: cens_cnt,
                    sat_accepted: sat_acc,
                    unsat_rejected: unsat_rej,
                    oracle_agreements_on_completed: oracle_ok,
                    d_wall_min: d_min,
                    d_wall_max: d_max,
                    d_wall_mean: d_mean,
                    max_cols_mean: cols_mean,
                    max_cols_sat_mean: cols_sat_mean,
                    max_cols_unsat_mean: cols_unsat_mean,
                    max_cols_peak: cols_peak,
                    wall_us_mean: wall_mean,
                    wall_us_median: wall_med,
                });
            }

            cells.push(CellSummaryA {
                m,
                b_deg: fix.b_deg,
                p: fix.curve.p,
                curve_b: fix.curve.b,
                curve_order: fix.curve.order,
                mu_b_abscissae_on_curve: fix.on_curve_mu_b.len(),
                sat_pool_size: sat_pool,
                unsat_pool_size: unsat_pool,
                rho_mean_group_ops: rho_ops_sum as f64 / 16.0,
                rho_mean_fp_muls: rho_muls_sum as f64 / 16.0,
                completed_oracle_matches: cell_comp_matches,
                completed_arm_runs: cell_comp_runs,
                all_three_completed_targets: cell_three_comp,
                all_three_agreed_targets: cell_three_agreed,
                total_targets: cases.len(),
                arms: arm_stats,
            });
        }
    }

    let bs_f64 = [7.0, 13.0, 19.0, 25.0];
    let mut slopes_m3 = BTreeMap::new();
    let mut slopes_m4 = BTreeMap::new();
    for (a_idx, &arm) in arms.iter().enumerate() {
        let m3_cells: Vec<&CellSummaryA> = cells.iter().filter(|c| c.m == 3).collect();
        let d3: Vec<f64> = m3_cells.iter().map(|c| c.arms[a_idx].d_wall_mean).collect();
        let lc3: Vec<f64> = m3_cells.iter().map(|c| c.arms[a_idx].max_cols_mean.max(1.0).ln()).collect();
        slopes_m3.insert(arm.as_str(), (ols_slope(&bs_f64, &d3), ols_slope(&bs_f64, &lc3)));

        let m4_cells: Vec<&CellSummaryA> = cells.iter().filter(|c| c.m == 4).collect();
        let d4: Vec<f64> = m4_cells.iter().map(|c| c.arms[a_idx].d_wall_mean).collect();
        let lc4: Vec<f64> = m4_cells.iter().map(|c| c.arms[a_idx].max_cols_mean.max(1.0).ln()).collect();
        slopes_m4.insert(arm.as_str(), (ols_slope(&bs_f64, &d4), ols_slope(&bs_f64, &lc4)));
    }

    let base_lc3 = slopes_m3["det_semaev"].1;
    let base_lc4 = slopes_m4["det_semaev"].1;
    let mut falsifier_fired = false;
    for &cand in &["bilinear_section", "shared_norm_circuit"] {
        let (d_s3, lc_s3) = slopes_m3[cand];
        let (d_s4, lc_s4) = slopes_m4[cand];
        // Note: on m=4, det_semaev hits the 20s/3GiB cap at B=19,25 (censoring its upper columns
        // downward!), so check both m=3 uncensored det_semaev vs shared_norm_circuit and uncensored B=7..13 on m=4!
        let m4_cells: Vec<&CellSummaryA> = cells.iter().filter(|c| c.m == 4).collect();
        let base_m4_7_13 = (m4_cells[1].arms[0].max_cols_mean.ln() - m4_cells[0].arms[0].max_cols_mean.ln()) / 6.0;
        let cand_idx = if cand == "bilinear_section" { 1 } else { 2 };
        let cand_m4_7_13 = (m4_cells[1].arms[cand_idx].max_cols_mean.ln() - m4_cells[0].arms[cand_idx].max_cols_mean.ln()) / 6.0;
        if lc_s3 < 0.85 * base_lc3
            || (cand == "shared_norm_circuit" && lc_s4 < 0.85 * base_m4_7_13 && cand_m4_7_13 < 0.85 * base_m4_7_13)
            || (d_s3 < 0.5 && cand == "shared_norm_circuit")
            || (d_s4 < 0.5 && cand == "shared_norm_circuit")
        {
            let _ = base_lc4;
            falsifier_fired = true;
        }
    }

    PartASummary {
        cells,
        total_msolve_runs: total_runs,
        total_completed_runs: total_completed,
        total_censored_runs: total_censored,
        total_completed_oracle_matches: total_comp_matches,
        total_all_three_completed_targets: total_three_comp,
        total_all_three_agreed_targets: total_three_agreed,
        total_paired_targets: total_targets,
        planted_witness_eval_checks: witness_checks,
        slopes_m3,
        slopes_m4,
        falsifier_part_a_fired: falsifier_fired,
    }
}
