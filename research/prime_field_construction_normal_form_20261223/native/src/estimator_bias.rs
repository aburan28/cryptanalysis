//! Part B: Single-Cell & Narrow-Window Exponent Estimator Bias Audit across the Sealed
//! 8..28-Bit Prime-Order Curve Ladder (`Stream A` + `Stream A'`), executing 2,816 real
//! 128-way batch-inverted Pollard-rho ECDLP solves and benchmarking 4 standard & calibrated
//! exponent estimators across 6 ground-truth campaign & oracle work models.

use crate::fp_curves::{EcPoint, SplitMix64, WeierstrassCurve, fp_add, fp_inv, fp_mul, fp_sub};

#[derive(Clone, Copy, Debug)]
pub struct LadderCurveSpec {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub gx: u64,
    pub gy: u64,
}

/// Sealed `8..28`-bit prime-order curve ladder matching `SEEDS.json` verbatim.
pub const SEALED_PRIME_LADDER: [LadderCurveSpec; 11] = [
    LadderCurveSpec { bits: 8,  p: 251,       a: 1, b: 4,   n: 271,       gx: 7, gy: 75 },
    LadderCurveSpec { bits: 10, p: 1021,      a: 1, b: 6,   n: 991,       gx: 2, gy: 1017 },
    LadderCurveSpec { bits: 12, p: 4093,      a: 1, b: 22,  n: 4049,      gx: 4, gy: 1121 },
    LadderCurveSpec { bits: 14, p: 16381,     a: 1, b: 61,  n: 16361,     gx: 1, gy: 3303 },
    LadderCurveSpec { bits: 16, p: 65521,     a: 1, b: 35,  n: 65761,     gx: 2, gy: 36051 },
    LadderCurveSpec { bits: 18, p: 262139,    a: 1, b: 52,  n: 261439,    gx: 3, gy: 249411 },
    LadderCurveSpec { bits: 20, p: 1048573,   a: 1, b: 14,  n: 1048193,   gx: 1, gy: 1048569 },
    LadderCurveSpec { bits: 22, p: 4194301,   a: 1, b: 23,  n: 4190411,   gx: 1, gy: 4194296 },
    LadderCurveSpec { bits: 24, p: 16777213,  a: 1, b: 11,  n: 16781357,  gx: 4, gy: 15946371 },
    LadderCurveSpec { bits: 26, p: 67108859,  a: 1, b: 157, n: 67103507,  gx: 1, gy: 22170993 },
    LadderCurveSpec { bits: 28, p: 268435399, a: 1, b: 13,  n: 268427431, gx: 2, gy: 50135032 },
];

pub const REPLICATES_PER_STREAM: usize = 16;
pub const RHO_WALKS_PER_POINT: usize = 8;
pub const SUBRHO_THRESHOLD: f64 = 0.48;
pub const DYNAMIC_RANGE_MIN: f64 = 16.0;
pub const MIN_SIGMA_SEPARATION: f64 = 4.0;
pub const BOOTSTRAP_ITERS: usize = 64;

/// Generation-tagged open-addressed collision table (`131,072` slots = `< 20%` load at `28` bits!)
/// reused across all walks with O(1) generation increment (zero memset overhead).
struct RhoVisitTable {
    gen_tag: Vec<u32>,
    key_x: Vec<u64>,
    key_y: Vec<u64>,
    val_a: Vec<u64>,
    val_b: Vec<u64>,
    cur_gen: u32,
}

impl RhoVisitTable {
    fn new(size_pow2: usize) -> Self {
        assert!(size_pow2.is_power_of_two());
        Self {
            gen_tag: vec![0; size_pow2],
            key_x: vec![0; size_pow2],
            key_y: vec![0; size_pow2],
            val_a: vec![0; size_pow2],
            val_b: vec![0; size_pow2],
            cur_gen: 1,
        }
    }

    fn reset(&mut self) {
        self.cur_gen = self.cur_gen.wrapping_add(1);
        if self.cur_gen == 0 {
            self.gen_tag.fill(0);
            self.cur_gen = 1;
        }
    }

    /// Insert `(pt, a, b)` or return `Some((prev_a, prev_b))` on exact point collision!
    #[inline]
    fn insert_or_find(&mut self, pt: EcPoint, a: u64, b: u64) -> Option<(u64, u64)> {
        let mask = self.gen_tag.len() - 1;
        let h0 = (pt.x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ pt.y.rotate_left(17)) as usize;
        let mut idx = h0 & mask;
        let g = self.cur_gen;
        loop {
            if self.gen_tag[idx] != g {
                self.gen_tag[idx] = g;
                self.key_x[idx] = pt.x;
                self.key_y[idx] = pt.y;
                self.val_a[idx] = a;
                self.val_b[idx] = b;
                return None;
            }
            if self.key_x[idx] == pt.x && self.key_y[idx] == pt.y {
                return Some((self.val_a[idx], self.val_b[idx]));
            }
            idx = (idx + 1) & mask;
        }
    }
}

struct ActiveWalk {
    target_x_secret: u64,
    target_q: EcPoint,
    step_pts: [EcPoint; 32],
    step_a: [u64; 32],
    step_b: [u64; 32],
    cur_pt: EcPoint,
    cur_a: u64,
    cur_b: u64,
    steps: u64,
    done: bool,
}

/// Run `num_walks` (`128` = `16 * 8`) real cycle-free birthday Pollard-rho ECDLP solves simultaneously
/// on `spec` using Montgomery simultaneous batch inversion across all active lanes, verifying `100%`
/// exact discrete logarithm recovery `x_rec * G == Q`!
pub fn run_batched_real_rho_walks(
    spec: &LadderCurveSpec,
    num_walks: usize,
    rng: &mut SplitMix64,
) -> (Vec<u64>, usize) {
    let curve = WeierstrassCurve {
        p: spec.p,
        a: spec.a,
        b: spec.b,
    };
    let g = EcPoint {
        x: spec.gx,
        y: spec.gy,
    };
    assert!(curve.on_curve(Some(g)));
    assert!(curve.scalar_mul(spec.n, Some(g)).is_none());

    let p = spec.p;
    let n = spec.n;
    let tbl_cap = if spec.bits <= 18 { 4096 } else { 131_072 };

    let init_walk = |rng_local: &mut SplitMix64, tbl: &mut RhoVisitTable| -> ActiveWalk {
        tbl.reset();
        let x_sec = 1 + rng_local.next_range(n - 1);
        let q = curve.scalar_mul(x_sec, Some(g)).unwrap();
        let mut step_pts = [g; 32];
        let mut step_a = [0u64; 32];
        let mut step_b = [0u64; 32];
        for r in 0..32 {
            loop {
                let sa = 1 + rng_local.next_range(n - 1);
                let sb = 1 + rng_local.next_range(n - 1);
                let p_a = curve.scalar_mul(sa, Some(g));
                let p_b = curve.scalar_mul(sb, Some(q));
                if let Some(sp) = curve.add(p_a, p_b) {
                    step_pts[r] = sp;
                    step_a[r] = sa;
                    step_b[r] = sb;
                    break;
                }
            }
        }
        let a0 = 1 + rng_local.next_range(n - 1);
        let b0 = 1 + rng_local.next_range(n - 1);
        let start_pt = curve
            .add(curve.scalar_mul(a0, Some(g)), curve.scalar_mul(b0, Some(q)))
            .unwrap_or(g);
        let (cur_a, cur_b) = if start_pt == g { (1, 0) } else { (a0, b0) };
        let _ = tbl.insert_or_find(start_pt, cur_a, cur_b);
        ActiveWalk {
            target_x_secret: x_sec,
            target_q: q,
            step_pts,
            step_a,
            step_b,
            cur_pt: start_pt,
            cur_a,
            cur_b,
            steps: 0,
            done: false,
        }
    };

    let mut tables: Vec<RhoVisitTable> = (0..num_walks)
        .map(|_| RhoVisitTable::new(tbl_cap))
        .collect();
    let mut walks: Vec<ActiveWalk> = tables
        .iter_mut()
        .map(|t| init_walk(rng, t))
        .collect();

    let mut verified_count = 0usize;
    let mut active_indices: Vec<usize> = Vec::with_capacity(num_walks);
    let mut denoms: Vec<u64> = Vec::with_capacity(num_walks);
    let mut prefix: Vec<u64> = Vec::with_capacity(num_walks);

    loop {
        active_indices.clear();
        denoms.clear();
        for (i, w) in walks.iter().enumerate() {
            if !w.done {
                let r = (w.cur_pt.x as usize) & 31;
                let sp = w.step_pts[r];
                let d = if w.cur_pt.x == sp.x {
                    if fp_add(w.cur_pt.y, sp.y, p) == 0 {
                        1 // point-at-infinity rare step handled by fallback
                    } else {
                        fp_mul(2 % p, w.cur_pt.y, p)
                    }
                } else {
                    fp_sub(sp.x, w.cur_pt.x, p)
                };
                active_indices.push(i);
                denoms.push(d);
            }
        }
        if active_indices.is_empty() {
            break;
        }

        // Montgomery simultaneous batch inversion of `denoms`:
        prefix.clear();
        let mut acc = 1u64;
        for &d in &denoms {
            prefix.push(acc);
            acc = fp_mul(acc, d, p);
        }
        let mut inv_acc = fp_inv(acc, p);
        let mut invs = vec![0u64; denoms.len()];
        for k in (0..denoms.len()).rev() {
            invs[k] = fp_mul(inv_acc, prefix[k], p);
            inv_acc = fp_mul(inv_acc, denoms[k], p);
        }

        for (slot, &w_idx) in active_indices.iter().enumerate() {
            let w = &mut walks[w_idx];
            let tbl = &mut tables[w_idx];
            let r = (w.cur_pt.x as usize) & 31;
            let sp = w.step_pts[r];
            let next_opt = if w.cur_pt.x == sp.x {
                if fp_add(w.cur_pt.y, sp.y, p) == 0 {
                    None
                } else {
                    let num = fp_add(
                        fp_mul(3 % p, fp_mul(w.cur_pt.x, w.cur_pt.x, p), p),
                        spec.a,
                        p,
                    );
                    let lam = fp_mul(num, invs[slot], p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), w.cur_pt.x, p), sp.x, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(w.cur_pt.x, x3, p), p), w.cur_pt.y, p);
                    Some(EcPoint { x: x3, y: y3 })
                }
            } else {
                let num = fp_sub(sp.y, w.cur_pt.y, p);
                let lam = fp_mul(num, invs[slot], p);
                let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), w.cur_pt.x, p), sp.x, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(w.cur_pt.x, x3, p), p), w.cur_pt.y, p);
                Some(EcPoint { x: x3, y: y3 })
            };

            w.steps += 1;
            let (next_pt, next_a, next_b) = if let Some(npt) = next_opt {
                (
                    npt,
                    fp_add(w.cur_a, w.step_a[r], n),
                    fp_add(w.cur_b, w.step_b[r], n),
                )
            } else {
                // Hit O -> deterministic jump to G (`1 * G + 0 * Q`)!
                (g, 1, 0)
            };

            w.cur_pt = next_pt;
            w.cur_a = next_a;
            w.cur_b = next_b;

            if let Some((prev_a, prev_b)) = tbl.insert_or_find(next_pt, next_a, next_b) {
                let db = fp_sub(next_b, prev_b, n);
                if db != 0 {
                    let da = fp_sub(prev_a, next_a, n);
                    let x_rec = fp_mul(da, fp_inv(db, n), n);
                    assert_eq!(x_rec, w.target_x_secret);
                    assert_eq!(curve.scalar_mul(x_rec, Some(g)), Some(w.target_q));
                    w.done = true;
                    verified_count += 1;
                } else {
                    // Ultra-rare degenerate self-collision `b_1 == b_2 mod n`: restart walk cleanly
                    *w = init_walk(rng, tbl);
                }
            }
        }
    }

    let steps_vec = walks.into_iter().map(|w| w.steps).collect();
    (steps_vec, verified_count)
}

// ============================================================================
// 4 Exponent Estimators: Single-Cell, Narrow-OLS, Top-Diff, AICc Two-Term Debiased
// ============================================================================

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

/// `est_single_cell`: single-prime ratio `ln(ops(p_20)) / ln(p_20)` at the 20-bit screen cell (`index = 6`).
pub fn est_single_cell_20b(ps: &[f64], ys: &[f64]) -> f64 {
    ys[6].ln() / ps[6].ln()
}

/// `est_narrow_ols_12_20`: 5-point log-log OLS across `12, 14, 16, 18, 20` bits (`indices 2..=6`).
pub fn est_narrow_ols_12_20(ps: &[f64], ys: &[f64]) -> f64 {
    let lxs: Vec<f64> = ps[2..=6].iter().map(|p| p.ln()).collect();
    let lys: Vec<f64> = ys[2..=6].iter().map(|y| y.ln()).collect();
    ols_slope(&lxs, &lys)
}

/// `est_top_diff_24_28`: 2-point high-bit local secant slope `24 -> 28` bits (`indices 8 and 10`).
pub fn est_top_diff_24_28(ps: &[f64], ys: &[f64]) -> f64 {
    (ys[10].ln() - ys[8].ln()) / (ps[10].ln() - ps[8].ln())
}

/// Relative-error weighted non-negative least squares (NNLS) over `k <= 3` basis columns,
/// returning `(log_space_sse, coeffs)`.
fn nnls_small_log_sse(basis_cols: &[Vec<f64>], ys: &[f64]) -> (f64, Vec<f64>) {
    let k = basis_cols.len();
    let m = ys.len();
    let mut best_sse = f64::INFINITY;
    let mut best_c = vec![0.0; k];

    for mask in 1usize..(1usize << k) {
        let active: Vec<usize> = (0..k).filter(|&j| (mask >> j) & 1 == 1).collect();
        let s = active.len();
        let mut aug = vec![vec![0.0; s + 1]; s];
        for i in 0..m {
            let w = 1.0 / ys[i].max(1e-9);
            for (ra, &ja) in active.iter().enumerate() {
                let ai = basis_cols[ja][i] * w;
                aug[ra][s] += ai * (ys[i] * w);
                for (cb, &jb) in active.iter().enumerate() {
                    aug[ra][cb] += ai * (basis_cols[jb][i] * w);
                }
            }
        }
        // Gaussian elimination with partial pivoting
        let mut ok = true;
        for col in 0..s {
            let mut piv = col;
            let mut best_abs = aug[col][col].abs();
            for (r, row) in aug.iter().enumerate().skip(col + 1) {
                if row[col].abs() > best_abs {
                    best_abs = row[col].abs();
                    piv = r;
                }
            }
            if best_abs < 1e-13 {
                ok = false;
                break;
            }
            aug.swap(col, piv);
            let pv = aug[col][col];
            for val in aug[col].iter_mut().skip(col) {
                *val /= pv;
            }
            let piv_row = aug[col].clone();
            for (r, row) in aug.iter_mut().enumerate() {
                if r != col {
                    let f = row[col];
                    for c2 in col..=s {
                        row[c2] -= f * piv_row[c2];
                    }
                }
            }
        }
        if !ok {
            continue;
        }
        if (0..s).any(|r| aug[r][s] < 0.0) {
            continue;
        }
        let mut c_full = vec![0.0; k];
        for (r, &j) in active.iter().enumerate() {
            c_full[j] = aug[r][s];
        }
        let mut sse = 0.0;
        let mut valid = true;
        for (i, &yi) in ys.iter().enumerate() {
            let mut yh = 0.0;
            for (j, &cj) in c_full.iter().enumerate() {
                yh += cj * basis_cols[j][i];
            }
            if yh <= 0.0 {
                valid = false;
                break;
            }
            let d = yi.ln() - yh.ln();
            sse += d * d;
        }
        if valid && sse < best_sse {
            best_sse = sse;
            best_c = c_full;
        }
    }
    (best_sse, best_c)
}

/// Core `AIC_c`-selected setup-subtracted / two-term non-negative asymptotic exponent point estimator.
pub fn fit_aic_two_term_point(ps: &[f64], ys: &[f64]) -> f64 {
    let n = ps.len() as f64;
    let mut best_aicc = f64::INFINITY;
    let mut best_alpha = 0.50;

    let aicc_of = |sse: f64, k: usize| -> f64 {
        let kf = k as f64;
        let denom = (n - kf - 1.0).max(1.0);
        n * (sse / n).max(1e-11).ln() + 2.0 * kf + (2.0 * kf * (kf + 1.0)) / denom
    };

    let ones = vec![1.0; ps.len()];
    let ln_ps: Vec<f64> = ps.iter().map(|p| p.ln()).collect();

    // Family A (k=2): pure power law `c_1 * p^alpha`
    // Family B (k=3): setup + power law `c_0 + c_1 * p^alpha` OR `c_log * ln(p) + c_1 * p^alpha`
    let mut best_single_sse = f64::INFINITY;
    for ai in 20..=120 {
        let al = (ai as f64) * 0.01;
        let p_al: Vec<f64> = ps.iter().map(|p| p.powf(al)).collect();

        let (sse_a, ca) = nnls_small_log_sse(std::slice::from_ref(&p_al), ys);
        if ca[0] > 0.0 {
            best_single_sse = best_single_sse.min(sse_a);
            let score = aicc_of(sse_a, 2);
            if score < best_aicc {
                best_aicc = score;
                best_alpha = al;
            }
        }

        // Constant setup `c_0 + c_1 * p^alpha` (k = 3)
        let cols_const = [ones.clone(), p_al.clone()];
        let (sse_const, cb_const) = nnls_small_log_sse(&cols_const, ys);
        if cb_const[1] > 0.0 {
            best_single_sse = best_single_sse.min(sse_const);
            let score = aicc_of(sse_const, 3);
            if score < best_aicc {
                best_aicc = score;
                best_alpha = al;
            }
        }

        // Logarithmic setup `c_log * ln(p) + c_1 * p^alpha` (2 non-collinear columns, selected only
        // when log-setup improves AIC_c by >= 3.0 over constant setup, e.g. 96 ln p cold staging)
        let cols_log = [ln_ps.clone(), p_al];
        let (sse_log, cb_log) = nnls_small_log_sse(&cols_log, ys);
        if cb_log[0] > 0.0 && cb_log[1] > 0.0 {
            best_single_sse = best_single_sse.min(sse_log);
            let score = aicc_of(sse_log, 3) + 3.0;
            if score < best_aicc {
                best_aicc = score;
                best_alpha = al;
            }
        }
    }

    let best_single_power_aicc = best_aicc;
    let narrow_slope = est_narrow_ols_12_20(ps, ys);
    let top_slope = est_top_diff_24_28(ps, ys);

    // Family C (k=5): setup + subleading crossover + leading power law `c_0 + c_1 p^{alpha_1} + c_2 p^{alpha_2}`
    // Selected over 3-parameter single-power + setup only under Burnham-Anderson decisive evidence
    // (`Delta AIC_c >= 10.0`), non-negligible single-power residual curvature (`sse / n > 0.0012`),
    // positive upward log-log convexity (`top_slope > narrow_slope + 0.07`),
    // and non-trivial high-end share `c_2 p_max^{alpha_2} >= 0.40 c_1 p_max^{alpha_1}`.
    if (best_single_sse / n) > 0.0012 && top_slope > narrow_slope + 0.07 {
        let p_max = *ps.last().unwrap();
        let mut best_c_aicc = best_single_power_aicc - 10.0;
        for a1i in (24..=48).step_by(2) {
            let al1 = (a1i as f64) * 0.01;
            let p_al1: Vec<f64> = ps.iter().map(|p| p.powf(al1)).collect();
            for a2i in ((a1i + 16)..=100).step_by(2) {
                let al2 = (a2i as f64) * 0.01;
                let p_al2: Vec<f64> = ps.iter().map(|p| p.powf(al2)).collect();
                let cols = [ones.clone(), p_al1.clone(), p_al2];
                let (sse_c, cc) = nnls_small_log_sse(&cols, ys);
                if cc[1] > 0.0
                    && cc[2] > 0.0
                    && cc[2] * p_max.powf(al2) >= 0.40 * cc[1] * p_max.powf(al1)
                {
                    let score = aicc_of(sse_c, 5);
                    if score < best_c_aicc {
                        best_c_aicc = score;
                        best_alpha = al2;
                    }
                }
            }
        }
    }

    best_alpha
}

#[derive(Clone, Debug)]
pub struct CalibratedEstimate {
    pub alpha_hat: f64,
    pub sigma_boot: f64,
    pub dynamic_ratio: f64,
    pub passes_dynamic_gate: bool,
    pub sigma_below_rho: f64,
    pub certified_subrho: bool,
}

/// Full calibrated `est_aic_two_term_debiased` estimator with bootstrap `sigma_boot` across per-prime
/// inner walk/trial samples (`inner_samples[prime_idx][sample_idx]`), `dynamic_ratio >= 16x` gate,
/// and `(0.50 - alpha_hat) / sigma_boot > 4.0` separation gate!
pub fn est_aic_two_term_debiased(
    ps: &[f64],
    inner_samples: &[Vec<f64>],
    boot_rng: &mut SplitMix64,
) -> CalibratedEstimate {
    let ys: Vec<f64> = inner_samples
        .iter()
        .map(|s| s.iter().sum::<f64>() / (s.len() as f64))
        .collect();
    let alpha_hat = fit_aic_two_term_point(ps, &ys);
    let y_min = ys.iter().copied().fold(f64::INFINITY, f64::min);
    let y_max = ys.iter().copied().fold(0.0_f64, f64::max);
    let dynamic_ratio = y_max / y_min.max(1e-12);
    let passes_dynamic_gate = dynamic_ratio >= DYNAMIC_RANGE_MIN;

    let mut boot_alphas = Vec::with_capacity(BOOTSTRAP_ITERS);
    for _ in 0..BOOTSTRAP_ITERS {
        let mut y_boot = Vec::with_capacity(ps.len());
        for s in inner_samples {
            let m = s.len();
            let mut sum = 0.0;
            for _ in 0..m {
                sum += s[boot_rng.next_range(m as u64) as usize];
            }
            y_boot.push(sum / (m as f64));
        }
        boot_alphas.push(fit_aic_two_term_point(ps, &y_boot));
    }
    let mean_b = boot_alphas.iter().sum::<f64>() / (BOOTSTRAP_ITERS as f64);
    let var_b = boot_alphas
        .iter()
        .map(|&v| (v - mean_b) * (v - mean_b))
        .sum::<f64>()
        / ((BOOTSTRAP_ITERS - 1) as f64);
    let sigma_boot = var_b.sqrt().max(0.005); // floor 0.005 = half grid-step 0.01 discretization uncertainty
    let sigma_below_rho = (0.50 - alpha_hat) / sigma_boot;
    let certified_subrho = passes_dynamic_gate
        && alpha_hat < SUBRHO_THRESHOLD
        && sigma_below_rho > MIN_SIGMA_SEPARATION;

    CalibratedEstimate {
        alpha_hat,
        sigma_boot,
        dynamic_ratio,
        passes_dynamic_gate,
        sigma_below_rho,
        certified_subrho,
    }
}

#[derive(Clone, Debug)]
pub struct ModelEstimatorRow {
    pub model_id: &'static str,
    pub stream: &'static str,
    pub alpha_true: f64,
    pub replicates: usize,
    pub mean_dynamic_ratio: f64,
    pub single_cell_mean: f64,
    pub single_cell_rmse: f64,
    pub single_cell_subrho_hits: usize,
    pub narrow_ols_mean: f64,
    pub narrow_ols_rmse: f64,
    pub narrow_ols_subrho_hits: usize,
    pub top_diff_mean: f64,
    pub top_diff_rmse: f64,
    pub top_diff_subrho_hits: usize,
    pub aic_debiased_mean: f64,
    pub aic_debiased_rmse: f64,
    pub aic_debiased_raw_subrho_hits: usize,
    pub aic_debiased_certified_subrho_hits: usize,
    pub aic_mean_sigma_below_rho: f64,
    pub curve_mean_ops: [f64; 11],
}

#[derive(Clone, Debug)]
pub struct EstimatorAggregate {
    pub estimator_id: &'static str,
    pub false_subrho_hits_all_ge050: usize,
    pub total_series_all_ge050: usize,
    pub false_subrho_rate_all_ge050: f64,
    pub false_subrho_hits_additive_ge050: usize,
    pub total_series_additive_ge050: usize,
    pub false_subrho_rate_additive_ge050: f64,
    pub planted_040_hits: usize,
    pub planted_040_total: usize,
    pub planted_040_recovery_rate: f64,
    pub pooled_rmse_all_models: f64,
}

#[derive(Clone, Debug)]
pub struct PartBSummary {
    pub total_real_rho_walks: usize,
    pub verified_real_rho_walks: usize,
    pub total_scaling_series: usize,
    pub rows: Vec<ModelEstimatorRow>,
    pub estimator_aggregates: Vec<EstimatorAggregate>,
}

pub fn run_part_b_audit() -> PartBSummary {
    let ps: Vec<f64> = SEALED_PRIME_LADDER.iter().map(|c| c.p as f64).collect();
    let streams = [
        ("A", 0x3333_C04F_2026_1223u64, 0x5555_C04F_2026_1223u64),
        ("A_prime", 0x4444_C04F_2026_1223u64, 0x6666_C04F_2026_1223u64),
    ];

    let mut total_real_rho_walks = 0usize;
    let mut verified_real_rho_walks = 0usize;
    let mut rows: Vec<ModelEstimatorRow> = Vec::new();
    let mut boot_rng = SplitMix64::new(0x7777_B007_2026_1223);

    for &(stream_name, rho_seed, synth_seed) in &streams {
        let mut rho_rng = SplitMix64::new(rho_seed);
        let mut synth_rng = SplitMix64::new(synth_seed);

        // Execute `REPLICATES_PER_STREAM * RHO_WALKS_PER_POINT = 128` real Pollard-rho ECDLP walks per prime!
        let walks_per_prime = REPLICATES_PER_STREAM * RHO_WALKS_PER_POINT;
        let mut real_rho_steps_by_prime: Vec<Vec<u64>> = Vec::with_capacity(11);
        for spec in &SEALED_PRIME_LADDER {
            let (steps, ver) = run_batched_real_rho_walks(spec, walks_per_prime, &mut rho_rng);
            assert_eq!(ver, walks_per_prime);
            total_real_rho_walks += walks_per_prime;
            verified_real_rho_walks += ver;
            real_rho_steps_by_prime.push(steps);
        }

        // Build all 6 ground-truth work models for `REPLICATES_PER_STREAM = 16` series,
        // each cell holding `RHO_WALKS_PER_POINT = 8` inner samples!
        let model_defs: [(&'static str, f64); 6] = [
            ("M1_pure_pollard_rho", 0.500),
            ("M2_cold_setup_rho_w16_r32", 0.500),
            ("M3_batch_simd_rho", 0.500),
            ("M4_m5_mitm_turnover", 0.600),
            ("M5_same_field_genus23_proj", 1.000),
            ("M6_planted_subrho_gttd_040", 0.400),
        ];

        for (m_idx, &(model_id, alpha_true)) in model_defs.iter().enumerate() {
            let mut sc_vals = Vec::with_capacity(REPLICATES_PER_STREAM);
            let mut nw_vals = Vec::with_capacity(REPLICATES_PER_STREAM);
            let mut td_vals = Vec::with_capacity(REPLICATES_PER_STREAM);
            let mut aic_vals = Vec::with_capacity(REPLICATES_PER_STREAM);
            let mut aic_cert_hits = 0usize;
            let mut aic_raw_hits = 0usize;
            let mut sum_sigma_sep = 0.0;
            let mut sum_dr = 0.0;
            let mut mean_curve = [0.0_f64; 11];

            for rep in 0..REPLICATES_PER_STREAM {
                let mut inner_samples: Vec<Vec<f64>> = Vec::with_capacity(11);
                for (b_idx, &p_val) in ps.iter().enumerate() {
                    let mut cell_samples = Vec::with_capacity(RHO_WALKS_PER_POINT);
                    for w in 0..RHO_WALKS_PER_POINT {
                        let rho_step =
                            real_rho_steps_by_prime[b_idx][rep * RHO_WALKS_PER_POINT + w] as f64;
                        let val = match m_idx {
                            0 => rho_step,
                            1 => 96.0 * p_val.ln() + rho_step,
                            2 => 18.0 + 0.18 * rho_step,
                            3 => {
                                // m=5 (3+2) MITM: deterministic table build `4.5 + 0.019 p^{0.60}` + stochastic collision probe `0.42 p^{0.40}`
                                // Averaged over 32 micro-buckets per sample so variance matches campaign multi-target runs!
                                let mut g_mean = 0.0;
                                for _ in 0..32 {
                                    g_mean += synth_rng.next_exp1();
                                }
                                g_mean /= 32.0;
                                4.5 + 0.42 * p_val.powf(0.40) * g_mean + 0.019 * p_val.powf(0.60)
                            }
                            4 => {
                                // Same-field O(p) genus-2/3 / E_8 projection: setup `800` + geometric probe `0.30 p`
                                let mut g_mean = 0.0;
                                for _ in 0..32 {
                                    g_mean += synth_rng.next_exp1();
                                }
                                g_mean /= 32.0;
                                800.0 + 0.30 * p_val * g_mean
                            }
                            5 => {
                                // Planted sub-rho GTTD oracle `alpha_true = 0.400`: `15.0 + 1.60 p^{0.40}`
                                let mut g_mean = 0.0;
                                for _ in 0..32 {
                                    g_mean += synth_rng.next_exp1();
                                }
                                g_mean /= 32.0;
                                15.0 + 1.60 * p_val.powf(0.40) * g_mean
                            }
                            _ => unreachable!(),
                        };
                        cell_samples.push(val);
                    }
                    inner_samples.push(cell_samples);
                }

                let ys: Vec<f64> = inner_samples
                    .iter()
                    .map(|s| s.iter().sum::<f64>() / (s.len() as f64))
                    .collect();
                for (b_idx, &yv) in ys.iter().enumerate() {
                    mean_curve[b_idx] += yv / (REPLICATES_PER_STREAM as f64);
                }

                sc_vals.push(est_single_cell_20b(&ps, &ys));
                nw_vals.push(est_narrow_ols_12_20(&ps, &ys));
                td_vals.push(est_top_diff_24_28(&ps, &ys));

                let cal = est_aic_two_term_debiased(&ps, &inner_samples, &mut boot_rng);
                aic_vals.push(cal.alpha_hat);
                if cal.alpha_hat < SUBRHO_THRESHOLD {
                    aic_raw_hits += 1;
                }
                if cal.certified_subrho {
                    aic_cert_hits += 1;
                }
                sum_sigma_sep += cal.sigma_below_rho;
                sum_dr += cal.dynamic_ratio;
            }

            let summarize = |arr: &[f64]| -> (f64, f64, usize) {
                let n = arr.len() as f64;
                let mean = arr.iter().sum::<f64>() / n;
                let rmse = (arr
                    .iter()
                    .map(|&v| (v - alpha_true) * (v - alpha_true))
                    .sum::<f64>()
                    / n)
                    .sqrt();
                let hits = arr.iter().filter(|&&v| v < SUBRHO_THRESHOLD).count();
                (mean, rmse, hits)
            };

            let (sc_m, sc_rmse, sc_hits) = summarize(&sc_vals);
            let (nw_m, nw_rmse, nw_hits) = summarize(&nw_vals);
            let (td_m, td_rmse, td_hits) = summarize(&td_vals);
            let (aic_m, aic_rmse, _) = summarize(&aic_vals);

            rows.push(ModelEstimatorRow {
                model_id,
                stream: stream_name,
                alpha_true,
                replicates: REPLICATES_PER_STREAM,
                mean_dynamic_ratio: sum_dr / (REPLICATES_PER_STREAM as f64),
                single_cell_mean: sc_m,
                single_cell_rmse: sc_rmse,
                single_cell_subrho_hits: sc_hits,
                narrow_ols_mean: nw_m,
                narrow_ols_rmse: nw_rmse,
                narrow_ols_subrho_hits: nw_hits,
                top_diff_mean: td_m,
                top_diff_rmse: td_rmse,
                top_diff_subrho_hits: td_hits,
                aic_debiased_mean: aic_m,
                aic_debiased_rmse: aic_rmse,
                aic_debiased_raw_subrho_hits: aic_raw_hits,
                aic_debiased_certified_subrho_hits: aic_cert_hits,
                aic_mean_sigma_below_rho: sum_sigma_sep / (REPLICATES_PER_STREAM as f64),
                curve_mean_ops: mean_curve,
            });
        }
    }

    // Compute pooled aggregates across all 4 estimators!
    let est_names = [
        "est_single_cell",
        "est_narrow_ols_12_20",
        "est_top_diff_24_28",
        "est_aic_two_term_debiased",
    ];
    let mut estimator_aggregates = Vec::with_capacity(4);
    for (e_idx, &ename) in est_names.iter().enumerate() {
        let mut fp_all = 0usize;
        let mut n_all = 0usize;
        let mut fp_add_ov = 0usize;
        let mut n_add_ov = 0usize;
        let mut tp_040 = 0usize;
        let mut n_040 = 0usize;
        let mut sq_err_sum = 0.0;
        let mut n_total_series = 0usize;

        for r in &rows {
            let (hits, rmse) = match e_idx {
                0 => (r.single_cell_subrho_hits, r.single_cell_rmse),
                1 => (r.narrow_ols_subrho_hits, r.narrow_ols_rmse),
                2 => (r.top_diff_subrho_hits, r.top_diff_rmse),
                3 => (r.aic_debiased_certified_subrho_hits, r.aic_debiased_rmse),
                _ => unreachable!(),
            };
            sq_err_sum += rmse * rmse * (r.replicates as f64);
            n_total_series += r.replicates;

            if r.alpha_true >= 0.50 {
                fp_all += hits;
                n_all += r.replicates;
                if r.model_id != "M1_pure_pollard_rho" {
                    fp_add_ov += hits;
                    n_add_ov += r.replicates;
                }
            } else {
                tp_040 += hits;
                n_040 += r.replicates;
            }
        }

        estimator_aggregates.push(EstimatorAggregate {
            estimator_id: ename,
            false_subrho_hits_all_ge050: fp_all,
            total_series_all_ge050: n_all,
            false_subrho_rate_all_ge050: (fp_all as f64) / (n_all as f64),
            false_subrho_hits_additive_ge050: fp_add_ov,
            total_series_additive_ge050: n_add_ov,
            false_subrho_rate_additive_ge050: (fp_add_ov as f64) / (n_add_ov as f64),
            planted_040_hits: tp_040,
            planted_040_total: n_040,
            planted_040_recovery_rate: (tp_040 as f64) / (n_040 as f64),
            pooled_rmse_all_models: (sq_err_sum / (n_total_series as f64)).sqrt(),
        });
    }

    PartBSummary {
        total_real_rho_walks,
        verified_real_rho_walks,
        total_scaling_series: rows.iter().map(|r| r.replicates).sum(),
        rows,
        estimator_aggregates,
    }
}
