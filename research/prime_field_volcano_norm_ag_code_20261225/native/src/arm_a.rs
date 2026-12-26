#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{
    construct_cm_prime_curve, construct_generic_prime_curve, construct_volcano_floor_curve,
    verify_explicit_endomorphism_action, CmCurveSpec, Curve, Point,
};
use crate::fp::{mod_add, mod_inv, mod_mul, mod_neg, mod_pow, mod_sqrt, mod_sub};
use crate::stats::{
    domain_seed, mean_bootstrap_ci, mean_f64, median_f64, ols_log2_with_bootstrap, OlsFit,
    SplitMix64,
};

#[derive(Clone, Debug)]
pub struct ArmACellResult {
    pub bits: u32,
    pub label: String,
    pub family: String,
    pub p: u64,
    pub order_n: u64,
    pub trace: i64,
    pub abs_d: u64,
    pub conductor_v: u64,
    pub aut_size: u64,
    pub lambda: u64,
    pub explicit_endo_ok: bool,
    // 2D O-ideal lattice reduction
    pub min_alg_norm_qd: i128,
    pub min_alg_norm_ratio_n: f64,
    pub svp2_euclid: f64,
    pub babai2_mean_euclid: f64,
    pub babai2_mean_alg_norm: f64,
    // Higher-rank r=3 and r=4 LLL rank collapse
    pub r3_kernel_vecs: usize,
    pub r3_max_kernel_norm: f64,
    pub r3_first_nonkernel_norm: f64,
    pub r3_babai_mean_euclid: f64,
    pub r4_kernel_vecs: usize,
    pub r4_max_kernel_norm: f64,
    pub r4_first_nonkernel_norm: f64,
    pub r4_babai_mean_euclid: f64,
    // O-ideal norm-<=B factor base F_O(B)
    pub norm_ball_b: u64,
    pub norm_ball_size: usize,
    pub norm_ball_online_ops30: f64,
    pub norm_ball_cold_ops30: f64,
    pub norm_ball_verified: usize,
    // Pollard rho comparison (30 independent targets)
    pub generic_rho_ops30: f64,
    pub generic_rho_median: f64,
    pub generic_rho_ci: (f64, f64),
    pub generic_rho_wall_ms: f64,
    pub orbit_rho_ops30: f64,
    pub orbit_rho_median: f64,
    pub orbit_rho_ci: (f64, f64),
    pub orbit_rho_wall_ms: f64,
    pub orbit_over_generic_ops: f64,
    pub orbit_over_generic_wall: f64,
    pub rho_verified_count: usize,
    pub targets_total: usize,
}

#[derive(Clone, Debug)]
pub struct ArmASummary {
    pub cells: Vec<ArmACellResult>,
    pub slope_svp2_euclid: OlsFit,
    pub slope_babai2_euclid: OlsFit,
    pub slope_r3_nonkernel: OlsFit,
    pub slope_r4_nonkernel: OlsFit,
    pub slope_norm_ball_cold: OlsFit,
    pub slope_generic_rho: OlsFit,
    pub slope_orbit_rho_d3: OlsFit,
    pub slope_orbit_rho_d4: OlsFit,
    pub slope_orbit_rho_all: OlsFit,
    pub maximal_exact_norm_n_hits: usize,
    pub maximal_total: usize,
    pub r3_collapse_100pct: bool,
    pub r4_collapse_100pct: bool,
    pub volcano_velu_exact_count: usize,
    pub volcano_velu_total: usize,
    pub mean_speedup_d3: f64,
    pub mean_speedup_d4: f64,
    pub mean_speedup_dge7: f64,
}

#[inline]
fn alg_norm_qd(a: i128, b: i128, s: i64, q: i64) -> i128 {
    a * a + (s as i128) * a * b + (q as i128) * b * b
}

#[inline]
fn alg_inner_2x(u: [i128; 2], v: [i128; 2], s: i64, q: i64) -> i128 {
    2 * u[0] * v[0] + (s as i128) * (u[0] * v[1] + u[1] * v[0]) + 2 * (q as i128) * u[1] * v[1]
}

fn round_div_i128(num: i128, den: i128) -> i128 {
    if den == 0 {
        return 0;
    }
    let (n, d) = if den < 0 { (-num, -den) } else { (num, den) };
    if n >= 0 {
        (n + d / 2) / d
    } else {
        -((-n + d / 2) / d)
    }
}

/// Exact 2D Gauss-Lagrange reduction in algebraic norm Q_D(a, b) = a^2 + s*a*b + q*b^2.
pub fn gauss_reduce_2d_qd(n: u64, lambda: u64, s: i64, q: i64) -> ([i128; 2], [i128; 2]) {
    let mut v1 = [n as i128, 0i128];
    let mut v2 = [-(lambda as i128), 1i128];
    for _ in 0..2000 {
        let n1 = alg_norm_qd(v1[0], v1[1], s, q);
        let n2 = alg_norm_qd(v2[0], v2[1], s, q);
        if n2 < n1 {
            std::mem::swap(&mut v1, &mut v2);
        }
        let denom = 2 * alg_norm_qd(v1[0], v1[1], s, q);
        if denom == 0 {
            break;
        }
        let mu = round_div_i128(alg_inner_2x(v1, v2, s, q), denom);
        if mu == 0 {
            break;
        }
        v2[0] -= mu * v1[0];
        v2[1] -= mu * v1[1];
    }
    let n1 = alg_norm_qd(v1[0], v1[1], s, q);
    let n2 = alg_norm_qd(v2[0], v2[1], s, q);
    if n2 < n1 {
        (v2, v1)
    } else {
        (v1, v2)
    }
}

/// Exact 2D Gauss-Lagrange reduction in Euclidean norm a^2 + b^2.
pub fn gauss_reduce_2d_euclid(n: u64, lambda: u64) -> ([i128; 2], [i128; 2]) {
    let mut v1 = [n as i128, 0i128];
    let mut v2 = [-(lambda as i128), 1i128];
    for _ in 0..2000 {
        let n1 = v1[0] * v1[0] + v1[1] * v1[1];
        let n2 = v2[0] * v2[0] + v2[1] * v2[1];
        if n2 < n1 {
            std::mem::swap(&mut v1, &mut v2);
        }
        let denom = v1[0] * v1[0] + v1[1] * v1[1];
        if denom == 0 {
            break;
        }
        let dot = v1[0] * v2[0] + v1[1] * v2[1];
        let mu = round_div_i128(dot, denom);
        if mu == 0 {
            break;
        }
        v2[0] -= mu * v1[0];
        v2[1] -= mu * v1[1];
    }
    let n1 = v1[0] * v1[0] + v1[1] * v1[1];
    let n2 = v2[0] * v2[0] + v2[1] * v2[1];
    if n2 < n1 {
        (v2, v1)
    } else {
        (v1, v2)
    }
}

/// Exact 2D Voronoi CVP for target (k, 0) modulo L_N = Z*v1 + Z*v2.
fn exact_cvp_2d(v1: [i128; 2], v2: [i128; 2], k: u64, s: i64, q: i64) -> (f64, i128) {
    let det = (v1[0] * v2[1] - v1[1] * v2[0]) as f64;
    let kf = k as f64;
    let c1 = ((kf * (v2[1] as f64)) / det).round() as i128;
    let c2 = ((-kf * (v1[1] as f64)) / det).round() as i128;
    let mut best_euc = i128::MAX;
    let mut best_qd = i128::MAX;
    for d1 in -2..=2 {
        for d2 in -2..=2 {
            let a = (k as i128) - (c1 + d1) * v1[0] - (c2 + d2) * v2[0];
            let b = -(c1 + d1) * v1[1] - (c2 + d2) * v2[1];
            let euc = a * a + b * b;
            if euc < best_euc {
                best_euc = euc;
            }
            let qd = alg_norm_qd(a, b, s, q);
            if qd < best_qd {
                best_qd = qd;
            }
        }
    }
    ((best_euc as f64).sqrt(), best_qd)
}

/// Exact r-dimensional LLL lattice reduction (delta = 0.99) with exact i128 basis vectors.
pub fn lll_reduce(mut basis: Vec<Vec<i128>>) -> Vec<Vec<i128>> {
    let r = basis.len();
    if r <= 1 {
        return basis;
    }
    let delta = 0.99f64;

    let compute_gs = |b: &[Vec<i128>]| -> (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<f64>) {
        let mut bstar = vec![vec![0.0f64; r]; r];
        let mut mu = vec![vec![0.0f64; r]; r];
        let mut norm2 = vec![0.0f64; r];
        for i in 0..r {
            for j in 0..r {
                bstar[i][j] = b[i][j] as f64;
            }
            for j in 0..i {
                let mut dot = 0.0;
                for m in 0..r {
                    dot += (b[i][m] as f64) * bstar[j][m];
                }
                mu[i][j] = if norm2[j] > 1e-18 {
                    dot / norm2[j]
                } else {
                    0.0
                };
                let row_j = bstar[j].clone();
                for (bi, &bj) in bstar[i].iter_mut().zip(row_j.iter()) {
                    *bi -= mu[i][j] * bj;
                }
            }
            norm2[i] = bstar[i].iter().map(|&x| x * x).sum();
        }
        (bstar, mu, norm2)
    };

    let (mut _bstar, mut mu, mut norm2) = compute_gs(&basis);
    let mut k = 1usize;
    let mut steps = 0usize;
    while k < r && steps < 4000 {
        steps += 1;
        // Size reduction
        for j in (0..k).rev() {
            if mu[k][j].abs() > 0.5 {
                let q = mu[k][j].round() as i128;
                if q != 0 {
                    let row_j = basis[j].clone();
                    for (bk, &bj) in basis[k].iter_mut().zip(row_j.iter()) {
                        *bk -= q * bj;
                    }
                    let gs = compute_gs(&basis);
                    _bstar = gs.0;
                    mu = gs.1;
                    norm2 = gs.2;
                }
            }
        }
        // Lovasz condition
        let lhs = norm2[k];
        let rhs = (delta - mu[k][k - 1] * mu[k][k - 1]) * norm2[k - 1];
        if lhs < rhs - 1e-9 {
            basis.swap(k, k - 1);
            let gs = compute_gs(&basis);
            _bstar = gs.0;
            mu = gs.1;
            norm2 = gs.2;
            k = k.saturating_sub(1).max(1);
        } else {
            k += 1;
        }
    }
    basis
}

fn vec_norm_f64(v: &[i128]) -> f64 {
    let s: f64 = v.iter().map(|&x| (x as f64) * (x as f64)).sum();
    s.sqrt()
}

/// Evaluate higher-rank r-tuple commuting endomorphism lift on L_N^{(r)}.
/// phi_j = a_j + b_j * omega in End(E) = Z[omega].
fn evaluate_higher_rank_lift(
    n: u64,
    lambda: u64,
    phi_ab: &[(i128, i128)],
    targets: &[u64],
) -> (usize, f64, f64, f64) {
    let r = phi_ab.len();
    let mut lambdas = Vec::with_capacity(r);
    for &(a, b) in phi_ab {
        let a_mod = a.rem_euclid(n as i128) as u64;
        let b_mod = b.rem_euclid(n as i128) as u64;
        lambdas.push(mod_add(a_mod, mod_mul(b_mod, lambda, n), n));
    }
    assert_eq!(lambdas[0], 1, "phi_0 must be 1");

    // Basis of L_N^{(r)} = { c in Z^r : sum c_j * lambda_j == 0 (mod N) }
    let mut basis = vec![vec![0i128; r]; r];
    basis[0][0] = n as i128;
    for j in 1..r {
        basis[j][0] = -((lambdas[j] % n) as i128);
        basis[j][j] = 1;
    }

    let reduced = lll_reduce(basis);

    let mut kernel_vecs = 0usize;
    let mut max_kernel_norm = 0.0f64;
    let mut first_nonkernel_norm = 0.0f64;

    for v in &reduced {
        // Check exact modular membership sum v_j * lambda_j == 0 (mod N)
        let mut mod_sum = 0i128;
        let mut img_a = 0i128;
        let mut img_b = 0i128;
        for j in 0..r {
            mod_sum += v[j] * (lambdas[j] as i128);
            img_a += v[j] * phi_ab[j].0;
            img_b += v[j] * phi_ab[j].1;
        }
        assert_eq!(mod_sum.rem_euclid(n as i128), 0, "LLL vector must stay in L_N^(r)");
        let vn = vec_norm_f64(v);
        if img_a == 0 && img_b == 0 {
            kernel_vecs += 1;
            if vn > max_kernel_norm {
                max_kernel_norm = vn;
            }
        } else if first_nonkernel_norm == 0.0 || vn < first_nonkernel_norm {
            first_nonkernel_norm = vn;
        }
    }

    // Babai nearest-plane CVP for targets (k, 0, ..., 0)
    // Precompute Gram-Schmidt of reduced basis
    let mut bstar = vec![vec![0.0f64; r]; r];
    let mut norm2 = vec![0.0f64; r];
    for i in 0..r {
        for m in 0..r {
            bstar[i][m] = reduced[i][m] as f64;
        }
        for j in 0..i {
            let dot: f64 = (0..r).map(|m| (reduced[i][m] as f64) * bstar[j][m]).sum();
            let mu = if norm2[j] > 1e-18 { dot / norm2[j] } else { 0.0 };
            let row_j = bstar[j].clone();
            for (bi, &bj) in bstar[i].iter_mut().zip(row_j.iter()) {
                *bi -= mu * bj;
            }
        }
        norm2[i] = bstar[i].iter().map(|x| x * x).sum();
    }

    let mut cvp_norms = Vec::with_capacity(targets.len());
    for &k in targets {
        let mut w = vec![0i128; r];
        w[0] = k as i128;
        for i in (0..r).rev() {
            let dot: f64 = (0..r).map(|m| (w[m] as f64) * bstar[i][m]).sum();
            let q = if norm2[i] > 1e-18 {
                (dot / norm2[i]).round() as i128
            } else {
                0
            };
            for m in 0..r {
                w[m] -= q * reduced[i][m];
            }
        }
        cvp_norms.push(vec_norm_f64(&w));
    }

    (
        kernel_vecs,
        max_kernel_norm,
        first_nonkernel_norm,
        mean_f64(&cvp_norms),
    )
}

/// O-ideal norm-<=B volcano factor base F_O(B) and meet-in-the-middle search.
fn run_norm_ball_search(spec: &CmCurveSpec, targets: &[u64]) -> (u64, usize, f64, f64, usize) {
    let n = spec.curve.order;
    let s = spec.omega_s;
    let q = spec.omega_q;
    let abs_d = spec.abs_d as f64;
    // Choose B so |F_O(B)| ~ sqrt(N): number of pairs with Q_D <= B is ~ (2*pi / sqrt(|D|)) * B,
    // half after +-1 canonicalization -> pi * B / sqrt(|D|) ~ sqrt(N).
    let target_size = (n as f64).sqrt();
    let b_bound = ((target_size * abs_d.sqrt()) / std::f64::consts::PI)
        .ceil()
        .max(4.0) as u64;
    // Cap b_bound for generic large-|D| so enumeration stays bounded (for generic |D|~4p, Q_D(a,0)=a^2 <= B)
    let b_cap = b_bound.min(n / 2);

    let max_b = (((4.0 * (b_cap as f64)) / abs_d).sqrt().floor() as i64).min(4096);
    let mut table: HashMap<Point, u64> = HashMap::new();
    let mut build_ops = 0u64;
    let p_lam = spec.curve.mul(spec.gen, spec.lambda);
    build_ops += 32;

    // Enumerate (a, b) with Q_D(a, b) <= b_cap, b >= 0 (if b == 0, a >= 0) to mod out +-1
    let mut cur_b_pt = Point::Inf;
    for b in 0..=max_b {
        // Q_D(a, b) = (a + s*b/2)^2 + (|D|/4)*b^2 <= b_cap
        let rem = (b_cap as f64) - 0.25 * abs_d * ((b * b) as f64);
        if rem < 0.0 {
            break;
        }
        let rad = rem.sqrt().floor() as i64;
        let center = -((s * b) / 2);
        let a_lo = if b == 0 { 0 } else { center - rad - 1 };
        let a_hi = center + rad + 1;

        let mut pt = if a_lo >= 0 {
            spec.curve.add(cur_b_pt, spec.curve.mul(spec.gen, a_lo as u64))
        } else {
            spec.curve.add(
                cur_b_pt,
                spec.curve.neg(spec.curve.mul(spec.gen, (-a_lo) as u64)),
            )
        };
        build_ops += 16;

        for a in a_lo..=a_hi {
            if alg_norm_qd(a as i128, b as i128, s, q) <= (b_cap as i128) {
                let scalar = mod_add(
                    (a as i128).rem_euclid(n as i128) as u64,
                    mod_mul((b as i128).rem_euclid(n as i128) as u64, spec.lambda, n),
                    n,
                );
                let canon_pt = canon_neg(&spec.curve, pt);
                let canon_sc = if canon_pt == pt {
                    scalar
                } else {
                    mod_neg(scalar, n)
                };
                table.entry(canon_pt).or_insert(canon_sc);
                if table.len() >= 16_384 {
                    break;
                }
            }
            pt = spec.curve.add(pt, spec.gen);
            build_ops += 1;
        }
        if table.len() >= 16_384 {
            break;
        }
        cur_b_pt = spec.curve.add(cur_b_pt, p_lam);
        build_ops += 1;
    }

    let stride = ((table.len() as u64) * 2).clamp(1, n - 1);
    let giant_step_pt = spec.curve.mul(spec.gen, stride);
    let max_giants = ((n / stride) + 4).min(65_536);

    let mut online_ops_list = Vec::with_capacity(targets.len());
    let mut verified = 0usize;
    for &k in targets {
        let q_pt = spec.curve.mul(spec.gen, k);
        let mut cur = q_pt;
        let mut ops = 0u64;
        let mut found = None;
        for j in 0..=max_giants {
            let c_pt = canon_neg(&spec.curve, cur);
            if let Some(&sc) = table.get(&c_pt) {
                // cur == +- [sc] G  =>  Q + j*stride*G == +- sc*G
                let shift = mod_mul(j, stride, n);
                let cand1 = mod_sub(sc, shift, n);
                let cand2 = mod_sub(mod_neg(sc, n), shift, n);
                if spec.curve.mul(spec.gen, cand1) == q_pt {
                    found = Some(cand1);
                    break;
                }
                if spec.curve.mul(spec.gen, cand2) == q_pt {
                    found = Some(cand2);
                    break;
                }
            }
            cur = spec.curve.add(cur, giant_step_pt);
            ops += 1;
        }
        if let Some(k_hat) = found {
            if k_hat == k {
                verified += 1;
            }
        }
        online_ops_list.push(ops as f64);
    }

    let online_mean = mean_f64(&online_ops_list);
    let cold_mean = online_mean + (build_ops as f64) / (targets.len() as f64);
    (b_cap, table.len(), online_mean, cold_mean, verified)
}

#[inline]
fn canon_neg(curve: &Curve, pt: Point) -> Point {
    match pt {
        Point::Inf => Point::Inf,
        Point::Aff(x, y) => {
            let ny = mod_neg(y, curve.p);
            if y <= ny { pt } else { Point::Aff(x, ny) }
        }
    }
}

/// Public wrapper for choosing Pollard rho orbit mode.
pub enum OrbitModePublic<'a> {
    None,
    ForSpec(&'a CmCurveSpec),
}

impl<'a> OrbitModePublic<'a> {
    pub fn into_mode(self) -> OrbitMode {
        match self {
            OrbitModePublic::None => OrbitMode::None,
            OrbitModePublic::ForSpec(spec) => OrbitMode::for_spec(spec),
        }
    }
}

/// Automorphism group context for O*-orbit reduction in Pollard rho.
#[derive(Clone, Copy)]
pub enum OrbitMode {
    None,
    Negation,
    Aut4 { ii: u64, lam: u64 },
    Aut6 { beta: u64, beta2: u64, lam: u64, lam2: u64 },
}

impl OrbitMode {
    fn for_spec(spec: &CmCurveSpec) -> Self {
        let p = spec.curve.p;
        let n = spec.curve.order;
        match spec.abs_d {
            3 => {
                // Find primitive cube root of unity beta and exact eigenvalue of (beta*x, y)
                let mut beta = 0u64;
                for g in 2..p {
                    let cand = mod_pow(g, (p - 1) / 3, p);
                    if cand != 1 {
                        beta = cand;
                        break;
                    }
                }
                let Point::Aff(gx, gy) = spec.gen else {
                    return OrbitMode::Negation;
                };
                let img = Point::Aff(mod_mul(beta, gx, p), gy);
                // Possible eigenvalues of phi(x,y)=(beta*x, y): -lambda or -(1-lambda) = lambda-1
                let c1 = mod_neg(spec.lambda, n);
                let c2 = mod_sub(spec.lambda, 1, n);
                let lam = if spec.curve.mul(spec.gen, c1) == img {
                    c1
                } else if spec.curve.mul(spec.gen, c2) == img {
                    c2
                } else {
                    return OrbitMode::Negation;
                };
                OrbitMode::Aut6 {
                    beta,
                    beta2: mod_mul(beta, beta, p),
                    lam,
                    lam2: mod_mul(lam, lam, n),
                }
            }
            4 => {
                let Some(ii) = mod_sqrt(p - 1, p) else {
                    return OrbitMode::Negation;
                };
                let Point::Aff(gx, gy) = spec.gen else {
                    return OrbitMode::Negation;
                };
                let img = Point::Aff(mod_neg(gx, p), mod_mul(ii, gy, p));
                let lam = if spec.curve.mul(spec.gen, spec.lambda) == img {
                    spec.lambda
                } else if spec.curve.mul(spec.gen, mod_neg(spec.lambda, n)) == img {
                    mod_neg(spec.lambda, n)
                } else {
                    return OrbitMode::Negation;
                };
                OrbitMode::Aut4 { ii, lam }
            }
            _ => OrbitMode::Negation,
        }
    }

    #[inline]
    fn canonicalize(&self, curve: &Curve, pt: Point) -> (Point, u64) {
        let p = curve.p;
        let n = curve.order;
        let Point::Aff(x, y) = pt else {
            return (Point::Inf, 1);
        };
        match *self {
            OrbitMode::None => (pt, 1),
            OrbitMode::Negation => {
                let ny = mod_neg(y, p);
                if y <= ny {
                    (pt, 1)
                } else {
                    (Point::Aff(x, ny), n - 1)
                }
            }
            OrbitMode::Aut4 { ii, lam } => {
                let ny = mod_neg(y, p);
                let nx = mod_neg(x, p);
                let iy = mod_mul(ii, y, p);
                let niy = mod_neg(iy, p);
                let cands = [
                    (x, y, 1u64),
                    (x, ny, n - 1),
                    (nx, iy, lam),
                    (nx, niy, mod_neg(lam, n)),
                ];
                let mut best = cands[0];
                for &c in &cands[1..] {
                    if (c.0, c.1) < (best.0, best.1) {
                        best = c;
                    }
                }
                (Point::Aff(best.0, best.1), best.2)
            }
            OrbitMode::Aut6 {
                beta,
                beta2,
                lam,
                lam2,
            } => {
                let ny = mod_neg(y, p);
                let bx = mod_mul(beta, x, p);
                let b2x = mod_mul(beta2, x, p);
                let cands = [
                    (x, y, 1u64),
                    (x, ny, n - 1),
                    (bx, y, lam),
                    (bx, ny, mod_neg(lam, n)),
                    (b2x, y, lam2),
                    (b2x, ny, mod_neg(lam2, n)),
                ];
                let mut best = cands[0];
                for &c in &cands[1..] {
                    if (c.0, c.1) < (best.0, best.1) {
                        best = c;
                    }
                }
                (Point::Aff(best.0, best.1), best.2)
            }
        }
    }
}

/// Deterministic cycle-free Pollard rho (Brent cycle detection + O*-orbit canonicalization +
/// deterministic 2-cycle escape) with strict bounded step cap.
pub fn pollard_rho_solve(
    curve: &Curve,
    gen: Point,
    target: Point,
    mode: OrbitMode,
    seed: u64,
) -> Option<(u64, u64)> {
    const BRANCHES: usize = 32;
    let n = curve.order;
    let max_steps_per_restart = (((n as f64).sqrt() * 24.0) as u64).max(2048);
    let mut total_ops = 0u64;

    for restart in 0..16u64 {
        let mut rng = SplitMix64::new(seed ^ (restart.wrapping_mul(0x9e37_79b9_7f4a_7c15)));
        let mut step_pts = [Point::Inf; BRANCHES];
        let mut step_a = [0u64; BRANCHES];
        let mut step_b = [0u64; BRANCHES];
        for i in 0..BRANCHES {
            let a = 1 + rng.gen_range(n - 1);
            let b = 1 + rng.gen_range(n - 1);
            step_a[i] = a;
            step_b[i] = b;
            step_pts[i] = curve.add(curve.mul(gen, a), curve.mul(target, b));
        }

        let branch_idx = |pt: Point| -> usize {
            match pt {
                Point::Inf => 0,
                Point::Aff(x, y) => {
                    let mut h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y.rotate_left(17);
                    h ^= h >> 30;
                    h = h.wrapping_mul(0xbf58_476d_1ce4_e5b9);
                    ((h >> 32) as usize) & (BRANCHES - 1)
                }
            }
        };

        let raw_step = |pt: Point, a: u64, b: u64, idx: usize| -> (Point, u64, u64) {
            let nxt = curve.add(pt, step_pts[idx]);
            let na = mod_add(a, step_a[idx], n);
            let nb = mod_add(b, step_b[idx], n);
            let (cpt, mult) = mode.canonicalize(curve, nxt);
            (cpt, mod_mul(na, mult, n), mod_mul(nb, mult, n))
        };

        let step = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let idx = branch_idx(pt);
            let (p1, a1, b1) = raw_step(pt, a, b, idx);
            *ops += 1;
            if matches!(mode, OrbitMode::None) {
                return (p1, a1, b1);
            }
            // Escape self-loop or 2-cycle (fruitless cycle under O*-orbit folding)
            let idx2 = branch_idx(p1);
            let (p2, _, _) = raw_step(p1, a1, b1, idx2);
            if p1 == pt || p2 == pt {
                let alt = (idx + 1) & (BRANCHES - 1);
                let (pa, aa, ba) = raw_step(pt, a, b, alt);
                *ops += 1;
                return (pa, aa, ba);
            }
            (p1, a1, b1)
        };

        let init_a = 1 + rng.gen_range(n - 1);
        let init_b = 1 + rng.gen_range(n - 1);
        let init_pt = curve.add(curve.mul(gen, init_a), curve.mul(target, init_b));
        let (mut tort_p, mult) = mode.canonicalize(curve, init_pt);
        let mut tort_a = mod_mul(init_a, mult, n);
        let mut tort_b = mod_mul(init_b, mult, n);

        let (mut hare_p, mut hare_a, mut hare_b) =
            step(tort_p, tort_a, tort_b, &mut total_ops);

        let mut power = 1u64;
        let mut lam_len = 1u64;
        let mut steps = 0u64;

        while tort_p != hare_p && steps < max_steps_per_restart {
            if power == lam_len {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam_len = 0;
            }
            let (np, na, nb) = step(hare_p, hare_a, hare_b, &mut total_ops);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam_len += 1;
            steps += 1;
        }

        if tort_p == hare_p {
            let db = mod_sub(hare_b, tort_b, n);
            if db != 0 {
                let da = mod_sub(tort_a, hare_a, n);
                let k = mod_mul(da, mod_inv(db, n).unwrap(), n);
                if curve.mul(gen, k) == target {
                    return Some((k, total_ops));
                }
            }
        }
    }
    None
}

pub fn run_arm_a(master_seed: u64, targets_per_cell: usize, boot_resamples: usize, boot_seed: u64) -> ArmASummary {
    let bit_sizes = [14u32, 16, 18, 20, 22];
    let small_cm_ds = [3u64, 4, 7, 8, 11, 19, 20];
    let volcano_craters = [3u64, 4];

    let mut cells = Vec::new();

    for &bits in &bit_sizes {
        let mut specs: Vec<CmCurveSpec> = Vec::new();
        for &abs_d in &small_cm_ds {
            let s = domain_seed(master_seed, 1, bits as u64, abs_d, 1000003);
            specs.push(construct_cm_prime_curve(bits, abs_d, false, s));
        }
        for &crater_d in &volcano_craters {
            let s = domain_seed(master_seed, 2, bits as u64, crater_d, 1000003);
            specs.push(construct_volcano_floor_curve(bits, crater_d, s));
        }
        for g_idx in 0..2usize {
            let s = domain_seed(master_seed, 3, bits as u64, g_idx as u64, 1000003);
            specs.push(construct_generic_prime_curve(bits, g_idx, s));
        }

        for (spec_idx, spec) in specs.iter().enumerate() {
            let n = spec.curve.order;
            let explicit_endo_ok = verify_explicit_endomorphism_action(spec);

            // Deterministic 30 targets
            let mut trng = SplitMix64::new(domain_seed(
                master_seed,
                10,
                bits as u64,
                spec_idx as u64,
                2000003,
            ));
            let mut targets = Vec::with_capacity(targets_per_cell);
            for _ in 0..targets_per_cell {
                targets.push(1 + trng.gen_range(n - 1));
            }

            // 1. 2D O-ideal lattice reduction
            let (qd_v1, _qd_v2) = gauss_reduce_2d_qd(n, spec.lambda, spec.omega_s, spec.omega_q);
            let min_alg_norm_qd = alg_norm_qd(qd_v1[0], qd_v1[1], spec.omega_s, spec.omega_q);
            let min_alg_norm_ratio_n = (min_alg_norm_qd as f64) / (n as f64);

            let (eu_v1, eu_v2) = gauss_reduce_2d_euclid(n, spec.lambda);
            let svp2_euclid = ((eu_v1[0] * eu_v1[0] + eu_v1[1] * eu_v1[1]) as f64).sqrt();

            let mut babai2_euc = Vec::with_capacity(targets.len());
            let mut babai2_alg = Vec::with_capacity(targets.len());
            for &k in &targets {
                let (e_norm, qd_norm) = exact_cvp_2d(eu_v1, eu_v2, k, spec.omega_s, spec.omega_q);
                babai2_euc.push(e_norm);
                babai2_alg.push(qd_norm as f64);
            }

            // 2. Higher-rank r=3 and r=4 commuting endomorphism lifts
            // For small-|D| CM & volcano curves (q < 100), omega^2 = s*omega - q has small norm O(|D|);
            // for generic large-|D| controls where q ~ p, use small-coefficient commuting elements
            // {1, omega, 1 + omega, 1 + 2*omega} in End(E) = Z[omega].
            let phi_r3 = if spec.omega_q < 100 {
                [
                    (1i128, 0i128),
                    (0i128, 1i128),
                    (-(spec.omega_q as i128), spec.omega_s as i128),
                ]
            } else {
                [(1i128, 0i128), (0i128, 1i128), (1i128, 1i128)]
            };
            let phi_r4 = if spec.omega_q < 100 {
                [
                    (1i128, 0i128),
                    (0i128, 1i128),
                    (-(spec.omega_q as i128), spec.omega_s as i128),
                    (1i128, 2i128),
                ]
            } else {
                [
                    (1i128, 0i128),
                    (0i128, 1i128),
                    (1i128, 1i128),
                    (1i128, 2i128),
                ]
            };
            let (r3_kernel_vecs, r3_max_kernel_norm, r3_first_nonkernel_norm, r3_babai_mean_euclid) =
                evaluate_higher_rank_lift(n, spec.lambda, &phi_r3, &targets);
            let (r4_kernel_vecs, r4_max_kernel_norm, r4_first_nonkernel_norm, r4_babai_mean_euclid) =
                evaluate_higher_rank_lift(n, spec.lambda, &phi_r4, &targets);

            // 3. O-ideal norm-<=B factor base F_O(B)
            let (norm_ball_b, norm_ball_size, norm_ball_online_ops30, norm_ball_cold_ops30, norm_ball_verified) =
                run_norm_ball_search(spec, &targets);

            // 4. Matched cycle-free Pollard rho: generic (OrbitMode::None) vs O*-orbit reduced
            let orbit_mode = OrbitMode::for_spec(spec);
            let mut gen_ops = Vec::with_capacity(targets.len());
            let mut orb_ops = Vec::with_capacity(targets.len());
            let mut rho_verified = 0usize;

            let t0 = Instant::now();
            for (ti, &k) in targets.iter().enumerate() {
                let q_pt = spec.curve.mul(spec.gen, k);
                let rseed = domain_seed(master_seed, 20, bits as u64, spec_idx as u64, 3000017 + ti as u64);
                if let Some((k_hat, ops)) =
                    pollard_rho_solve(&spec.curve, spec.gen, q_pt, OrbitMode::None, rseed)
                {
                    if k_hat == k {
                        rho_verified += 1;
                    }
                    gen_ops.push(ops as f64);
                }
            }
            let generic_rho_wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

            let t1 = Instant::now();
            let mut orb_verified = 0usize;
            for (ti, &k) in targets.iter().enumerate() {
                let q_pt = spec.curve.mul(spec.gen, k);
                let rseed = domain_seed(master_seed, 21, bits as u64, spec_idx as u64, 3000017 + ti as u64);
                if let Some((k_hat, ops)) =
                    pollard_rho_solve(&spec.curve, spec.gen, q_pt, orbit_mode, rseed)
                {
                    if k_hat == k {
                        orb_verified += 1;
                    }
                    orb_ops.push(ops as f64);
                }
            }
            let orbit_rho_wall_ms = t1.elapsed().as_secs_f64() * 1000.0;

            let generic_rho_ops30 = mean_f64(&gen_ops);
            let orbit_rho_ops30 = mean_f64(&orb_ops);
            let generic_rho_ci = mean_bootstrap_ci(&gen_ops, boot_resamples, boot_seed ^ (bits as u64) ^ (spec_idx as u64));
            let orbit_rho_ci = mean_bootstrap_ci(&orb_ops, boot_resamples, boot_seed ^ 0x5555 ^ (bits as u64) ^ (spec_idx as u64));

            cells.push(ArmACellResult {
                bits,
                label: spec.label.clone(),
                family: spec.family.clone(),
                p: spec.curve.p,
                order_n: n,
                trace: spec.curve.trace,
                abs_d: spec.abs_d,
                conductor_v: spec.conductor_v,
                aut_size: spec.aut_size,
                lambda: spec.lambda,
                explicit_endo_ok,
                min_alg_norm_qd,
                min_alg_norm_ratio_n,
                svp2_euclid,
                babai2_mean_euclid: mean_f64(&babai2_euc),
                babai2_mean_alg_norm: mean_f64(&babai2_alg),
                r3_kernel_vecs,
                r3_max_kernel_norm,
                r3_first_nonkernel_norm,
                r3_babai_mean_euclid,
                r4_kernel_vecs,
                r4_max_kernel_norm,
                r4_first_nonkernel_norm,
                r4_babai_mean_euclid,
                norm_ball_b,
                norm_ball_size,
                norm_ball_online_ops30,
                norm_ball_cold_ops30,
                norm_ball_verified,
                generic_rho_ops30,
                generic_rho_median: median_f64(&gen_ops),
                generic_rho_ci,
                generic_rho_wall_ms,
                orbit_rho_ops30,
                orbit_rho_median: median_f64(&orb_ops),
                orbit_rho_ci,
                orbit_rho_wall_ms,
                orbit_over_generic_ops: orbit_rho_ops30 / generic_rho_ops30.max(1e-9),
                orbit_over_generic_wall: orbit_rho_wall_ms / generic_rho_wall_ms.max(1e-9),
                rho_verified_count: rho_verified.min(orb_verified),
                targets_total: targets.len(),
            });
        }
    }

    // Aggregate OLS fits on small-CM maximal crater curves + all curves
    let cm_cells: Vec<&ArmACellResult> = cells
        .iter()
        .filter(|c| c.family.starts_with("cm_d"))
        .collect();
    let cm_ns: Vec<f64> = cm_cells.iter().map(|c| c.order_n as f64).collect();
    let cm_svp2: Vec<f64> = cm_cells.iter().map(|c| c.svp2_euclid).collect();
    let cm_babai2: Vec<f64> = cm_cells.iter().map(|c| c.babai2_mean_euclid).collect();
    let cm_r3_nk: Vec<f64> = cm_cells.iter().map(|c| c.r3_first_nonkernel_norm).collect();
    let cm_r4_nk: Vec<f64> = cm_cells.iter().map(|c| c.r4_first_nonkernel_norm).collect();
    let cm_ball: Vec<f64> = cm_cells.iter().map(|c| c.norm_ball_cold_ops30).collect();

    let all_ns: Vec<f64> = cells.iter().map(|c| c.order_n as f64).collect();
    let all_gen_rho: Vec<f64> = cells.iter().map(|c| c.generic_rho_ops30).collect();
    let all_orb_rho: Vec<f64> = cells.iter().map(|c| c.orbit_rho_ops30).collect();

    let d3_cells: Vec<&ArmACellResult> = cells.iter().filter(|c| c.family == "cm_d3").collect();
    let d4_cells: Vec<&ArmACellResult> = cells.iter().filter(|c| c.family == "cm_d4").collect();
    let dge7_cells: Vec<&ArmACellResult> = cells
        .iter()
        .filter(|c| c.family != "cm_d3" && c.family != "cm_d4")
        .collect();

    let h1_cm_cells: Vec<&ArmACellResult> = cm_cells
        .iter()
        .copied()
        .filter(|c| c.abs_d != 20)
        .collect();
    let maximal_exact_norm_n_hits = h1_cm_cells
        .iter()
        .filter(|c| c.min_alg_norm_qd == (c.order_n as i128))
        .count();
    let r3_collapse_100pct = cells.iter().all(|c| c.r3_kernel_vecs == 1);
    let r4_collapse_100pct = cells.iter().all(|c| c.r4_kernel_vecs == 2);
    let volcano_cells: Vec<&ArmACellResult> = cells
        .iter()
        .filter(|c| c.family.starts_with("volcano_floor"))
        .collect();
    let volcano_velu_exact_count = volcano_cells.iter().filter(|c| c.explicit_endo_ok).count();

    let mean_speedup_d3 = mean_f64(
        &d3_cells
            .iter()
            .map(|c| c.generic_rho_ops30 / c.orbit_rho_ops30.max(1e-9))
            .collect::<Vec<_>>(),
    );
    let mean_speedup_d4 = mean_f64(
        &d4_cells
            .iter()
            .map(|c| c.generic_rho_ops30 / c.orbit_rho_ops30.max(1e-9))
            .collect::<Vec<_>>(),
    );
    let mean_speedup_dge7 = mean_f64(
        &dge7_cells
            .iter()
            .map(|c| c.generic_rho_ops30 / c.orbit_rho_ops30.max(1e-9))
            .collect::<Vec<_>>(),
    );

    ArmASummary {
        slope_svp2_euclid: ols_log2_with_bootstrap(&cm_ns, &cm_svp2, boot_resamples, boot_seed ^ 1),
        slope_babai2_euclid: ols_log2_with_bootstrap(&cm_ns, &cm_babai2, boot_resamples, boot_seed ^ 2),
        slope_r3_nonkernel: ols_log2_with_bootstrap(&cm_ns, &cm_r3_nk, boot_resamples, boot_seed ^ 3),
        slope_r4_nonkernel: ols_log2_with_bootstrap(&cm_ns, &cm_r4_nk, boot_resamples, boot_seed ^ 4),
        slope_norm_ball_cold: ols_log2_with_bootstrap(&cm_ns, &cm_ball, boot_resamples, boot_seed ^ 5),
        slope_generic_rho: ols_log2_with_bootstrap(&all_ns, &all_gen_rho, boot_resamples, boot_seed ^ 6),
        slope_orbit_rho_d3: ols_log2_with_bootstrap(
            &d3_cells.iter().map(|c| c.order_n as f64).collect::<Vec<_>>(),
            &d3_cells.iter().map(|c| c.orbit_rho_ops30).collect::<Vec<_>>(),
            boot_resamples,
            boot_seed ^ 7,
        ),
        slope_orbit_rho_d4: ols_log2_with_bootstrap(
            &d4_cells.iter().map(|c| c.order_n as f64).collect::<Vec<_>>(),
            &d4_cells.iter().map(|c| c.orbit_rho_ops30).collect::<Vec<_>>(),
            boot_resamples,
            boot_seed ^ 8,
        ),
        slope_orbit_rho_all: ols_log2_with_bootstrap(&all_ns, &all_orb_rho, boot_resamples, boot_seed ^ 9),
        maximal_exact_norm_n_hits,
        maximal_total: h1_cm_cells.len(),
        r3_collapse_100pct,
        r4_collapse_100pct,
        volcano_velu_exact_count,
        volcano_velu_total: volcano_cells.len(),
        mean_speedup_d3,
        mean_speedup_d4,
        mean_speedup_dge7,
        cells,
    }
}
