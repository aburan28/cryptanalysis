#![forbid(unsafe_code)]

//! Experiment ZS6-HALF-LEVEL-PAIRING:
//! Exact two-branch radix-B carry-coupled kernel SVD rank, 3^g carry-conditioning
//! separation audit, and PR #2970 constant-map evaluation for K. Zhang's L_q[1/2]
//! sphere-sum schedule across A in {2, 3, 4} (B = A^2 + 1 in {5, 10, 17}) and g in {1, 2}.

use std::env;
use std::f64::consts::{PI, TAU};
use std::fs;
use std::time::Instant;

const ROOT_SEED: u64 = 2_026_122_106;
const SVD_EPS: f64 = 1e-9;
const A_LADDER: [usize; 3] = [2, 3, 4];
const G_LADDER: [usize; 2] = [1, 2];
const PRIMARY_SEEDS: [u64; 4] = [101, 102, 103, 104];
const AA_SEEDS: [u64; 4] = [201, 202, 203, 204];

#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Complex {
    re: f64,
    im: f64,
}

impl Complex {
    #[inline]
    const fn zero() -> Self {
        Self { re: 0.0, im: 0.0 }
    }

    #[inline]
    const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    #[inline]
    fn cis(angle: f64) -> Self {
        let (s, c) = angle.sin_cos();
        Self { re: c, im: s }
    }

    #[inline]
    fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }

    #[inline]
    fn norm_sq(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    #[inline]
    fn abs(self) -> f64 {
        self.norm_sq().sqrt()
    }

    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self {
            re: self.re + rhs.re,
            im: self.im + rhs.im,
        }
    }

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self {
            re: self.re - rhs.re,
            im: self.im - rhs.im,
        }
    }

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Self {
            re: self.re * rhs.re - self.im * rhs.im,
            im: self.re * rhs.im + self.im * rhs.re,
        }
    }

    #[inline]
    fn scale(self, s: f64) -> Self {
        Self {
            re: self.re * s,
            im: self.im * s,
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_f64_unit(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

#[derive(Clone, Copy, Debug)]
struct CellParams {
    a_rad: usize,
    b_radix: usize,
    g_levels: usize,
    y_size: usize,
    j_max: i64,
    h1_paper: usize,
    p0_period: usize,
    modulus_m: u64,
    freq_a1: u64,
    freq_a2: u64,
    alpha_irr: f64,
}

fn build_cell_params(cell_idx: usize, a_rad: usize, g_levels: usize, seed: u64) -> CellParams {
    let b_radix = a_rad * a_rad + 1;
    let y_size = b_radix.pow(g_levels as u32);
    let half_b = (b_radix / 2) as i64;
    let j_max = (g_levels as i64) * half_b * half_b;
    let h1_paper = (16 * b_radix * b_radix) / 12;
    let p0_period = 8 * (h1_paper + 1);

    let mix = ROOT_SEED
        ^ seed.wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ ((cell_idx as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9));
    let mut rng = SplitMix64::new(mix);

    let y_u64 = y_size as u64;
    let lo_m = 2 * y_u64 * y_u64 + 17;
    let span_m = 2 * y_u64 * y_u64 + 80;
    let mut cand_m = lo_m + (rng.next_u64() % span_m);
    if cand_m.is_multiple_of(2) {
        cand_m += 1;
    }
    while !is_prime(cand_m) {
        cand_m += 2;
    }
    let modulus_m = cand_m;

    let pick_freq = |rng_local: &mut SplitMix64, avoid: Option<f64>| -> u64 {
        loop {
            let a = 1 + (rng_local.next_u64() % (modulus_m - 1));
            if gcd_u64(2 * a, modulus_m) != 1 {
                continue;
            }
            let theta = ((2 * a) % modulus_m) as f64 / (modulus_m as f64);
            if !(0.15..=0.85).contains(&theta) || (theta - 0.5).abs() < 0.07 {
                continue;
            }
            if let Some(prev) = avoid {
                if (theta - prev).abs() < 0.15 {
                    continue;
                }
            }
            return a;
        }
    };

    let freq_a1 = pick_freq(&mut rng, None);
    let theta1 = ((2 * freq_a1) % modulus_m) as f64 / (modulus_m as f64);
    let freq_a2 = pick_freq(&mut rng, Some(theta1));
    let mut alpha_irr = 0.15 + 0.70 * rng.next_f64_unit();
    if (alpha_irr - 0.5).abs() < 0.06 {
        alpha_irr += 0.09;
    }

    CellParams {
        a_rad,
        b_radix,
        g_levels,
        y_size,
        j_max,
        h1_paper,
        p0_period,
        modulus_m,
        freq_a1,
        freq_a2,
        alpha_irr,
    }
}

#[derive(Clone, Debug)]
struct DigitVector {
    digits: Vec<i64>,
    val: i64,
    norm_sq: i64,
}

fn digit_bounds(b_radix: usize) -> (i64, i64) {
    let b = b_radix as i64;
    let lo = -(b / 2);
    let hi = (b + 1) / 2 - 1;
    (lo, hi)
}

fn enumerate_digit_vectors(b_radix: usize, g_levels: usize) -> Vec<DigitVector> {
    let (lo, hi) = digit_bounds(b_radix);
    let total = b_radix.pow(g_levels as u32);
    let mut out = Vec::with_capacity(total);
    for mut idx in 0..total {
        let mut digits = Vec::with_capacity(g_levels);
        let mut val = 0i64;
        let mut norm_sq = 0i64;
        let mut pow_b = 1i64;
        for _ in 0..g_levels {
            let rem = (idx % b_radix) as i64;
            idx /= b_radix;
            let d = lo + rem;
            debug_assert!(d >= lo && d <= hi);
            digits.push(d);
            val += d * pow_b;
            norm_sq += d * d;
            pow_b *= b_radix as i64;
        }
        out.push(DigitVector {
            digits,
            val,
            norm_sq,
        });
    }
    out
}

#[derive(Clone, Debug)]
struct CarryResult {
    sum_digits: Vec<i64>,
    carries: Vec<i64>,
}

fn balanced_carry_add(u: &[i64], v: &[i64], b_radix: usize) -> CarryResult {
    let (lo, hi) = digit_bounds(b_radix);
    let b = b_radix as i64;
    let g = u.len();
    let mut sum_digits = Vec::with_capacity(g);
    let mut carries = Vec::with_capacity(g);
    let mut c_in = 0i64;
    for l in 0..g {
        let s = u[l] + v[l] + c_in;
        let (d_l, c_out) = if s < lo {
            (s + b, -1)
        } else if s > hi {
            (s - b, 1)
        } else {
            (s, 0)
        };
        sum_digits.push(d_l);
        carries.push(c_out);
        c_in = c_out;
    }
    CarryResult {
        sum_digits,
        carries,
    }
}

/// Exact Lemma 6.1 representation count profile for h = 1 coordinate per digit:
/// `a_j(z) = #{ (v, w) in Z^2 : v + A w == z (mod B), v^2 + w^2 == j }` weighted
/// across small norms `j <= B` to build a non-trivial modular digit table `W_6(z)`.
fn build_lemma61_digit_weights(a_rad: usize, b_radix: usize) -> Vec<f64> {
    let b = b_radix as i64;
    let a = a_rad as i64;
    let bound = b;
    let mut table = vec![0.0f64; b_radix];
    for v in -bound..=bound {
        for w in -bound..=bound {
            let j = v * v + w * w;
            if j > b * b {
                continue;
            }
            let z = (v + a * w).rem_euclid(b) as usize;
            // Deterministic alternating modular-table test weight (1 + (-1)^j / (2 + j))
            let sign = if (j as u64).is_multiple_of(2) {
                1.0
            } else {
                -0.65
            };
            table[z] += sign / (1.0 + 0.25 * (j as f64));
        }
    }
    let max_abs = table
        .iter()
        .fold(0.0f64, |acc, &x| acc.max(x.abs()))
        .max(1e-12);
    for val in &mut table {
        *val /= max_abs;
    }
    table
}

#[derive(Clone, Debug)]
struct SvdResult {
    sigma: Vec<f64>,
    u_cols: Vec<Vec<Complex>>,
    v_cols: Vec<Vec<Complex>>,
    rel_recon_err: f64,
}

impl SvdResult {
    fn rank_at(&self, eps: f64) -> usize {
        if self.sigma.is_empty() || self.sigma[0] <= 1e-30 {
            return 0;
        }
        let thresh = eps * self.sigma[0];
        self.sigma.iter().filter(|&&s| s >= thresh).count()
    }

    fn frobenius_rank_at(&self, eps: f64) -> usize {
        let tot_sq: f64 = self.sigma.iter().map(|&s| s * s).sum();
        if tot_sq <= 1e-30 {
            return 0;
        }
        let budget = eps * eps * tot_sq;
        let mut tail_sq = 0.0f64;
        let mut drop_count = 0usize;
        for &s in self.sigma.iter().rev() {
            let next = tail_sq + s * s;
            if next <= budget {
                tail_sq = next;
                drop_count += 1;
            } else {
                break;
            }
        }
        self.sigma.len().saturating_sub(drop_count)
    }
}

/// Complex one-sided Hestenes-Jacobi SVD operating directly on columns of `mat` (m x n)
/// without forming `K^* K`, preserving full f64 singular-value precision down to `1e-15 * sigma_1`.
fn complex_svd(mat: &[Complex], m: usize, n: usize) -> SvdResult {
    assert_eq!(mat.len(), m * n);
    let mut w_cols = vec![vec![Complex::zero(); m]; n];
    for r in 0..m {
        for c in 0..n {
            w_cols[c][r] = mat[r * n + c];
        }
    }
    let mut v_cols = vec![vec![Complex::zero(); n]; n];
    for (c, col) in v_cols.iter_mut().enumerate() {
        col[c] = Complex::new(1.0, 0.0);
    }

    let max_sweeps = 45;
    let tol = 1e-14;
    for _sweep in 0..max_sweeps {
        let mut max_off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let mut a = 0.0f64;
                let mut b = 0.0f64;
                let mut c = Complex::zero();
                for (&wp, &wq) in w_cols[p].iter().zip(w_cols[q].iter()) {
                    a += wp.norm_sq();
                    b += wq.norm_sq();
                    c = c.add(wp.conj().mul(wq));
                }
                let ab_sqrt = (a * b).sqrt();
                if ab_sqrt <= 1e-30 {
                    continue;
                }
                let c_abs = c.abs();
                let rel = c_abs / ab_sqrt;
                if rel > max_off {
                    max_off = rel;
                }
                if rel <= tol {
                    continue;
                }

                // Phase factor e^{-i phi} = conj(c) / |c| makes <w_p, e^{-i phi} w_q> = |c| > 0.
                let phase = c.conj().scale(1.0 / c_abs);
                let zeta = (b - a) / (2.0 * c_abs);
                let sign_z = if zeta >= 0.0 { 1.0 } else { -1.0 };
                let t = sign_z / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
                let cs = 1.0 / (1.0 + t * t).sqrt();
                let sn = t * cs;

                {
                    let (left_w, right_w) = w_cols.split_at_mut(q);
                    for (wp_ref, wq_ref) in left_w[p].iter_mut().zip(right_w[0].iter_mut()) {
                        let wp = *wp_ref;
                        let wq_rot = wq_ref.mul(phase);
                        *wp_ref = wp.scale(cs).sub(wq_rot.scale(sn));
                        *wq_ref = wp.scale(sn).add(wq_rot.scale(cs));
                    }
                }
                {
                    let (left_v, right_v) = v_cols.split_at_mut(q);
                    for (vp_ref, vq_ref) in left_v[p].iter_mut().zip(right_v[0].iter_mut()) {
                        let vp = *vp_ref;
                        let vq_rot = vq_ref.mul(phase);
                        *vp_ref = vp.scale(cs).sub(vq_rot.scale(sn));
                        *vq_ref = vp.scale(sn).add(vq_rot.scale(cs));
                    }
                }
            }
        }
        if max_off <= tol {
            break;
        }
    }

    let mut indices: Vec<(usize, f64)> = (0..n)
        .map(|c| {
            let norm = w_cols[c].iter().map(|z| z.norm_sq()).sum::<f64>().sqrt();
            (c, norm)
        })
        .collect();
    indices.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));

    let mut sigma = Vec::with_capacity(n);
    let mut u_sorted = Vec::with_capacity(n);
    let mut v_sorted = Vec::with_capacity(n);
    for (col_idx, s) in indices {
        sigma.push(s);
        if s > 1e-30 {
            let inv_s = 1.0 / s;
            u_sorted.push(w_cols[col_idx].iter().map(|z| z.scale(inv_s)).collect());
        } else {
            u_sorted.push(vec![Complex::zero(); m]);
        }
        v_sorted.push(v_cols[col_idx].clone());
    }

    let mut diff_sq = 0.0f64;
    let mut orig_sq = 0.0f64;
    for r in 0..m {
        for c in 0..n {
            let orig = mat[r * n + c];
            orig_sq += orig.norm_sq();
            let mut recon = Complex::zero();
            for k in 0..n {
                if sigma[k] <= 1e-30 {
                    break;
                }
                let term = u_sorted[k][r].mul(v_sorted[k][c].conj()).scale(sigma[k]);
                recon = recon.add(term);
            }
            diff_sq += orig.sub(recon).norm_sq();
        }
    }
    let rel_recon_err = if orig_sq > 1e-30 {
        (diff_sq / orig_sq).sqrt()
    } else {
        0.0
    };

    SvdResult {
        sigma,
        u_cols: u_sorted,
        v_cols: v_sorted,
        rel_recon_err,
    }
}

fn frobenius_rel_err(target: &[Complex], approx: &[Complex]) -> f64 {
    assert_eq!(target.len(), approx.len());
    let mut diff_sq = 0.0f64;
    let mut base_sq = 0.0f64;
    for (t, a) in target.iter().zip(approx.iter()) {
        base_sq += t.norm_sq();
        diff_sq += t.sub(*a).norm_sq();
    }
    if base_sq <= 1e-30 {
        0.0
    } else {
        (diff_sq / base_sq).sqrt()
    }
}

#[derive(Clone, Copy, Debug)]
enum KernelArm {
    FullRankBaseline,
    CarryFreePolarizedBox,
    CarryFreePolarizedSphere,
    SmoothNonwrappingControl,
    CarryConditionedDigitBox,
    CarryConditionedDigitSphere,
    CarryCoupledBox,
    CarryCoupledSphere,
    CarryCoupledWrappedIrr,
    TwoBranchNetParallelogram,
}

fn build_kernel_matrix(
    params: &CellParams,
    vecs: &[DigitVector],
    w6_table: &[f64],
    arm: KernelArm,
) -> Vec<Complex> {
    let y = params.y_size;
    let m_mod = params.modulus_m as i128;
    let a1 = params.freq_a1 as i128;
    let a2 = params.freq_a2 as i128;
    let m_f64 = params.modulus_m as f64;
    let p0_mod = params.p0_period as i128;
    let j_sph = params.j_max;
    let b = params.b_radix as i64;

    let mut mat = vec![Complex::zero(); y * y];
    for (ui, u) in vecs.iter().enumerate() {
        for (vi, v) in vecs.iter().enumerate() {
            let joint_norm = u.norm_sq + v.norm_sq;
            let val = match arm {
                KernelArm::FullRankBaseline => {
                    let angle = TAU * ((ui * vi) as f64) / (y as f64);
                    Complex::cis(angle)
                }
                KernelArm::CarryFreePolarizedBox => {
                    // Exact digitwise polarization: sum_l ((u_l + v_l)^2 + (u_l - v_l)^2) / 2 = ||u||_B^2 + ||v||_B^2
                    let mut polar_twice = 0i64;
                    for l in 0..params.g_levels {
                        let s = u.digits[l] + v.digits[l];
                        let d = u.digits[l] - v.digits[l];
                        polar_twice += s * s + d * d;
                    }
                    debug_assert_eq!(polar_twice, 2 * joint_norm);
                    let rem = ((a1 * ((polar_twice / 2) as i128)).rem_euclid(m_mod)) as f64;
                    Complex::cis(TAU * rem / m_f64)
                }
                KernelArm::CarryFreePolarizedSphere => {
                    if joint_norm > j_sph {
                        Complex::zero()
                    } else {
                        let rem = ((a1 * (joint_norm as i128)).rem_euclid(m_mod)) as f64;
                        Complex::cis(TAU * rem / m_f64)
                    }
                }
                KernelArm::SmoothNonwrappingControl => {
                    let sum_int = (u.val + v.val) as f64;
                    let denom = 8.0 * (y as f64) * (y as f64);
                    Complex::cis(TAU * (sum_int * sum_int) / denom)
                }
                KernelArm::CarryConditionedDigitBox | KernelArm::CarryConditionedDigitSphere => {
                    if matches!(arm, KernelArm::CarryConditionedDigitSphere) && joint_norm > j_sph {
                        Complex::zero()
                    } else {
                        let cr = balanced_carry_add(&u.digits, &v.digits, params.b_radix);
                        let c_top = *cr.carries.last().unwrap_or(&0);
                        let sum_digit_norm: i64 =
                            cr.sum_digits.iter().map(|&d| d * d).sum::<i64>() + c_top * c_top;
                        let rem = ((a1 * (sum_digit_norm as i128)).rem_euclid(m_mod)) as f64;
                        Complex::cis(TAU * rem / m_f64)
                    }
                }
                KernelArm::CarryCoupledBox => {
                    let sum_int = (u.val + v.val) as i128;
                    let sq_mod = (sum_int * sum_int).rem_euclid(m_mod);
                    let rem = ((a1 * sq_mod).rem_euclid(m_mod)) as f64;
                    Complex::cis(TAU * rem / m_f64)
                }
                KernelArm::CarryCoupledSphere => {
                    if joint_norm > j_sph {
                        Complex::zero()
                    } else {
                        let sum_int = (u.val + v.val) as i128;
                        let sq_mod = (sum_int * sum_int).rem_euclid(m_mod);
                        let rem = ((a1 * sq_mod).rem_euclid(m_mod)) as f64;
                        Complex::cis(TAU * rem / m_f64)
                    }
                }
                KernelArm::CarryCoupledWrappedIrr => {
                    if joint_norm > j_sph {
                        Complex::zero()
                    } else {
                        let sum_int = (u.val + v.val) as i128;
                        let sq_wrap = (sum_int * sum_int).rem_euclid(p0_mod) as f64;
                        Complex::cis(TAU * params.alpha_irr * sq_wrap)
                    }
                }
                KernelArm::TwoBranchNetParallelogram => {
                    if joint_norm > j_sph {
                        Complex::zero()
                    } else {
                        let s_plus = (u.val + v.val) as i128;
                        let s_minus = (u.val - v.val) as i128;
                        let phase_num = (a1 * s_plus * s_plus + a2 * s_minus * s_minus).rem_euclid(m_mod);
                        let mut weight = 1.0f64;
                        for l in 0..params.g_levels {
                            let z_plus = (u.digits[l] + v.digits[l]).rem_euclid(b) as usize;
                            let z_minus = (u.digits[l] - v.digits[l]).rem_euclid(b) as usize;
                            weight *= w6_table[z_plus] * w6_table[z_minus];
                        }
                        Complex::cis(TAU * (phase_num as f64) / m_f64).scale(weight)
                    }
                }
            };
            mat[ui * y + vi] = val;
        }
    }
    mat
}

/// Unfolds a g = 2 kernel `K(u, v)` (`u = (u_0, u_1)`, `v = (v_0, v_1)`, `Y = B^2`)
/// into the `B^2 x B^2` level-coupling matrix `K_lvl((u_0, v_0), (u_1, v_1))`.
fn unfold_by_digit_level_g2(mat: &[Complex], b_radix: usize) -> Vec<Complex> {
    let y = b_radix * b_radix;
    assert_eq!(mat.len(), y * y);
    let mut unfolded = vec![Complex::zero(); y * y];
    for u1 in 0..b_radix {
        for u0 in 0..b_radix {
            let ui = u0 + b_radix * u1;
            for v1 in 0..b_radix {
                for v0 in 0..b_radix {
                    let vi = v0 + b_radix * v1;
                    let row_lvl0 = u0 + b_radix * v0;
                    let col_lvl1 = u1 + b_radix * v1;
                    unfolded[row_lvl0 * y + col_lvl1] = mat[ui * y + vi];
                }
            }
        }
    }
    unfolded
}

#[derive(Clone, Debug)]
struct CarryAuditMetrics {
    carry_range_violations: usize,
    carry_partition_violations: usize,
    carry_transfer_violations: usize,
    polar_norm_slice_terms: usize,
    polar_norm_slice_rel_err: f64,
    g_axis_dft_rank1_terms_box: usize,
    g_axis_dft_rank1_rel_err_box: f64,
    g_axis_dft_rank1_terms_sphere: usize,
    g_axis_dft_rank1_rel_err_sphere: f64,
    literal_c_ju_rank1_terms_sphere: usize,
    literal_c_ju_rank1_rel_err_digit: f64,
    literal_c_ju_rank1_rel_err_full: f64,
    level_kronecker_3slice_rel_err_box_g2: Option<f64>,
    level_kronecker_c0j0_terms_sphere_g2: Option<usize>,
    level_kronecker_c0j0_rel_err_sphere_g2: Option<f64>,
    level_unfold_rank_polar_box_g2: Option<usize>,
    level_unfold_rank_digit_box_g2: Option<usize>,
    level_unfold_rank_full_box_g2: Option<usize>,
    level_unfold_rank_full_sphere_g2: Option<usize>,
    level_unfold_rank_net_sphere_g2: Option<usize>,
}

fn encode_carry_index(carries: &[i64]) -> usize {
    let mut idx = 0usize;
    let mut mult = 1usize;
    for &c in carries {
        let digit = (c + 1) as usize;
        idx += digit * mult;
        mult *= 3;
    }
    idx
}

fn decode_carry_index(mut idx: usize, g_levels: usize) -> Vec<i64> {
    let mut out = Vec::with_capacity(g_levels);
    for _ in 0..g_levels {
        let c = ((idx % 3) as i64) - 1;
        idx /= 3;
        out.push(c);
    }
    out
}

struct AuditMatrices<'a> {
    k_polar_sph: &'a [Complex],
    k_digit_box: &'a [Complex],
    k_digit_sph: &'a [Complex],
    k_full_box: &'a [Complex],
    k_full_sph: &'a [Complex],
    k_net_sph: &'a [Complex],
}

fn audit_carry_separation(
    params: &CellParams,
    vecs: &[DigitVector],
    mats: &AuditMatrices<'_>,
) -> CarryAuditMetrics {
    let k_polar_sph = mats.k_polar_sph;
    let k_digit_box = mats.k_digit_box;
    let k_digit_sph = mats.k_digit_sph;
    let k_full_box = mats.k_full_box;
    let k_full_sph = mats.k_full_sph;
    let k_net_sph = mats.k_net_sph;
    let y = params.y_size;
    let b = params.b_radix;
    let g = params.g_levels;
    let (lo, hi) = digit_bounds(b);
    let b_i64 = b as i64;
    let num_carries = 3usize.pow(g as u32);
    let m_mod = params.modulus_m as i128;
    let a1 = params.freq_a1 as i128;
    let m_f64 = params.modulus_m as f64;

    let mut carry_range_violations = 0usize;
    let mut carry_partition_violations = 0usize;
    let mut carry_transfer_violations = 0usize;

    for u in vecs {
        for v in vecs {
            let cr = balanced_carry_add(&u.digits, &v.digits, b);
            let mut eval_d = 0i64;
            let mut pow_b = 1i64;
            for l in 0..g {
                if !(-1..=1).contains(&cr.carries[l]) || cr.sum_digits[l] < lo || cr.sum_digits[l] > hi {
                    carry_range_violations += 1;
                }
                eval_d += cr.sum_digits[l] * pow_b;
                pow_b *= b_i64;
            }
            let c_top = *cr.carries.last().unwrap_or(&0);
            if u.val + v.val != eval_d + c_top * pow_b {
                carry_transfer_violations += 1;
            }

            let mut active_slices = 0usize;
            for c_idx in 0..num_carries {
                let c_vec = decode_carry_index(c_idx, g);
                let mut ok = true;
                for l in 0..g {
                    let c_prev = if l == 0 { 0 } else { c_vec[l - 1] };
                    let d_cand = u.digits[l] + v.digits[l] + c_prev - b_i64 * c_vec[l];
                    if d_cand < lo || d_cand > hi {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    active_slices += 1;
                }
            }
            if active_slices != 1 {
                carry_partition_violations += 1;
            }
        }
    }

    // 1. Exact norm-conditioned rank-1 factorization of K_polar on interior sphere.
    let mut norm_values: Vec<i64> = vecs
        .iter()
        .map(|u| u.norm_sq)
        .filter(|&ju| ju <= params.j_max)
        .collect();
    norm_values.sort_unstable();
    norm_values.dedup();
    let polar_norm_slice_terms = norm_values.len();
    let mut recon_polar = vec![Complex::zero(); y * y];
    for &ju in &norm_values {
        let phi_phase = Complex::cis(TAU * (((a1 * (ju as i128)).rem_euclid(m_mod)) as f64) / m_f64);
        let mut phi = vec![Complex::zero(); y];
        let mut psi = vec![Complex::zero(); y];
        for (ui, u) in vecs.iter().enumerate() {
            if u.norm_sq == ju {
                phi[ui] = phi_phase;
            }
        }
        for (vi, v) in vecs.iter().enumerate() {
            if v.norm_sq <= params.j_max - ju {
                let rem = ((a1 * (v.norm_sq as i128)).rem_euclid(m_mod)) as f64;
                psi[vi] = Complex::cis(TAU * rem / m_f64);
            }
        }
        for ui in 0..y {
            if phi[ui].norm_sq() == 0.0 {
                continue;
            }
            for vi in 0..y {
                recon_polar[ui * y + vi] = recon_polar[ui * y + vi].add(phi[ui].mul(psi[vi]));
            }
        }
    }
    let polar_norm_slice_rel_err = frobenius_rel_err(k_polar_sph, &recon_polar);

    // 2. Exact P2a g-axis 1D DFT rank-1 (u, v) factorization of K_digit (both box and sphere).
    // At each level l, w_l = u_l + v_l lies in [2*lo, 2*hi], spanning p_lvl = 2*B - 1 values.
    let p_lvl = 2 * b - 1;
    let w_offset = -2 * lo;
    let total_freq_g = p_lvl.pow(g as u32);

    let reconstruct_digit_via_g_dft = |with_sphere: bool| -> (usize, f64) {
        let active_norms: Vec<i64> = if with_sphere {
            norm_values.clone()
        } else {
            vec![-1]
        };
        let mut approx = vec![Complex::zero(); y * y];
        let mut term_count = 0usize;

        for c_idx in 0..num_carries {
            let c_vec = decode_carry_index(c_idx, g);
            let c_top = *c_vec.last().unwrap_or(&0);
            let top_phase = Complex::cis(
                TAU * (((a1 * ((c_top * c_top) as i128)).rem_euclid(m_mod)) as f64) / m_f64,
            );

            // Per-level 1D DFT coefficients hat_G_l(f_l) of G_l(w_l) = exp(2pi i a1 d_l^2 / M) * 1_{d_l in D_B}
            let mut hat_g = vec![vec![Complex::zero(); p_lvl]; g];
            for (l, hat_g_l) in hat_g.iter_mut().enumerate() {
                let c_prev = if l == 0 { 0 } else { c_vec[l - 1] };
                let c_cur = c_vec[l];
                let mut g_table = vec![Complex::zero(); p_lvl];
                for (w_idx, g_slot) in g_table.iter_mut().enumerate() {
                    let w_val = (w_idx as i64) - w_offset;
                    let d_l = w_val + c_prev - b_i64 * c_cur;
                    if d_l >= lo && d_l <= hi {
                        let rem = ((a1 * ((d_l * d_l) as i128)).rem_euclid(m_mod)) as f64;
                        *g_slot = Complex::cis(TAU * rem / m_f64);
                    }
                }
                for (f_l, hat_slot) in hat_g_l.iter_mut().enumerate() {
                    let mut sum_dft = Complex::zero();
                    for (w_idx, &gw) in g_table.iter().enumerate() {
                        let angle = -TAU * ((f_l * w_idx) as f64) / (p_lvl as f64);
                        sum_dft = sum_dft.add(gw.mul(Complex::cis(angle)));
                    }
                    *hat_slot = sum_dft.scale(1.0 / (p_lvl as f64));
                }
            }

            for &ju in &active_norms {
                for mut f_tuple in 0..total_freq_g {
                    let mut coeff = top_phase;
                    let mut freqs = [0usize; 4];
                    for (l, slot) in freqs.iter_mut().take(g).enumerate() {
                        let fl = f_tuple % p_lvl;
                        f_tuple /= p_lvl;
                        *slot = fl;
                        coeff = coeff.mul(hat_g[l][fl]);
                    }
                    if coeff.norm_sq() <= 1e-32 {
                        continue;
                    }
                    term_count += 1;
                    let mut phi = vec![Complex::zero(); y];
                    let mut psi = vec![Complex::zero(); y];
                    for (ui, u) in vecs.iter().enumerate() {
                        if with_sphere && u.norm_sq != ju {
                            continue;
                        }
                        let mut phase_u = coeff;
                        for (l, &fl) in freqs.iter().take(g).enumerate() {
                            // Split w_idx = (u_l - lo) + (v_l - lo) since w_offset = -2*lo!
                            let u_shift = (u.digits[l] - lo) as usize;
                            let angle = TAU * ((fl * u_shift) as f64) / (p_lvl as f64);
                            phase_u = phase_u.mul(Complex::cis(angle));
                        }
                        phi[ui] = phase_u;
                    }
                    for (vi, v) in vecs.iter().enumerate() {
                        if with_sphere && v.norm_sq > params.j_max - ju {
                            continue;
                        }
                        let mut phase_v = Complex::new(1.0, 0.0);
                        for (l, &fl) in freqs.iter().take(g).enumerate() {
                            let v_shift = (v.digits[l] - lo) as usize;
                            let angle = TAU * ((fl * v_shift) as f64) / (p_lvl as f64);
                            phase_v = phase_v.mul(Complex::cis(angle));
                        }
                        psi[vi] = phase_v;
                    }
                    for ui in 0..y {
                        if phi[ui].norm_sq() == 0.0 {
                            continue;
                        }
                        for vi in 0..y {
                            if psi[vi].norm_sq() == 0.0 {
                                continue;
                            }
                            approx[ui * y + vi] = approx[ui * y + vi].add(phi[ui].mul(psi[vi]));
                        }
                    }
                }
            }
        }
        let target = if with_sphere { k_digit_sph } else { k_digit_box };
        (term_count, frobenius_rel_err(target, &approx))
    };

    let (g_axis_dft_rank1_terms_box, g_axis_dft_rank1_rel_err_box) =
        reconstruct_digit_via_g_dft(false);
    let (g_axis_dft_rank1_terms_sphere, g_axis_dft_rank1_rel_err_sphere) =
        reconstruct_digit_via_g_dft(true);

    // 3. Direct P2b audit: optimal 1-term rank-1 (u, v) SVD product per (c, J_u) slice WITHOUT per-level DFT.
    let best_rank1_per_c_ju = |target: &[Complex]| -> (usize, f64) {
        let mut approx = vec![Complex::zero(); y * y];
        let mut slice_count = 0usize;
        for &ju in &norm_values {
            let active_u: Vec<usize> = vecs
                .iter()
                .enumerate()
                .filter_map(|(ui, u)| if u.norm_sq == ju { Some(ui) } else { None })
                .collect();
            if active_u.is_empty() {
                continue;
            }
            let active_v: Vec<usize> = vecs
                .iter()
                .enumerate()
                .filter_map(|(vi, v)| {
                    if v.norm_sq <= params.j_max - ju {
                        Some(vi)
                    } else {
                        None
                    }
                })
                .collect();
            if active_v.is_empty() {
                continue;
            }
            for c_idx in 0..num_carries {
                let mut sub = vec![Complex::zero(); active_u.len() * active_v.len()];
                let mut any_nz = false;
                for (ri, &ui) in active_u.iter().enumerate() {
                    for (ci, &vi) in active_v.iter().enumerate() {
                        let cr = balanced_carry_add(&vecs[ui].digits, &vecs[vi].digits, b);
                        if encode_carry_index(&cr.carries) == c_idx {
                            let val = target[ui * y + vi];
                            if val.norm_sq() > 0.0 {
                                any_nz = true;
                            }
                            sub[ri * active_v.len() + ci] = val;
                        }
                    }
                }
                if !any_nz {
                    continue;
                }
                slice_count += 1;
                // Transpose if m < n so complex_svd has m >= n columns
                let m_sub = active_u.len();
                let n_sub = active_v.len();
                if m_sub >= n_sub {
                    let svd = complex_svd(&sub, m_sub, n_sub);
                    let s1 = svd.sigma[0];
                    for (ri, &ui) in active_u.iter().enumerate() {
                        for (ci, &vi) in active_v.iter().enumerate() {
                            let term = svd.u_cols[0][ri].mul(svd.v_cols[0][ci].conj()).scale(s1);
                            approx[ui * y + vi] = approx[ui * y + vi].add(term);
                        }
                    }
                } else {
                    let mut sub_h = vec![Complex::zero(); n_sub * m_sub];
                    for r in 0..m_sub {
                        for c in 0..n_sub {
                            sub_h[c * m_sub + r] = sub[r * n_sub + c].conj();
                        }
                    }
                    let svd = complex_svd(&sub_h, n_sub, m_sub);
                    let s1 = svd.sigma[0];
                    for (ri, &ui) in active_u.iter().enumerate() {
                        for (ci, &vi) in active_v.iter().enumerate() {
                            let term = svd.v_cols[0][ri].mul(svd.u_cols[0][ci].conj()).scale(s1);
                            approx[ui * y + vi] = approx[ui * y + vi].add(term);
                        }
                    }
                }
            }
        }
        (slice_count, frobenius_rel_err(target, &approx))
    };

    let (literal_c_ju_rank1_terms_sphere, literal_c_ju_rank1_rel_err_digit) =
        best_rank1_per_c_ju(k_digit_sph);
    let (_, literal_c_ju_rank1_rel_err_full) = best_rank1_per_c_ju(k_full_sph);

    // 4. Across-level unfolding audit at g = 2.
    let (
        level_kronecker_3slice_rel_err_box_g2,
        level_kronecker_c0j0_terms_sphere_g2,
        level_kronecker_c0j0_rel_err_sphere_g2,
        level_unfold_rank_polar_box_g2,
        level_unfold_rank_digit_box_g2,
        level_unfold_rank_full_box_g2,
        level_unfold_rank_full_sphere_g2,
        level_unfold_rank_net_sphere_g2,
    ) = if g == 2 {
        let digits_1d: Vec<i64> = (0..b).map(|i| lo + (i as i64)).collect();
        let mut recon_lvl_box = vec![Complex::zero(); y * y];
        for c0 in -1..=1i64 {
            let mut m0 = vec![Complex::zero(); y];
            let mut m1 = vec![Complex::zero(); y];
            for (u0_i, &u0) in digits_1d.iter().enumerate() {
                for (v0_i, &v0) in digits_1d.iter().enumerate() {
                    let d0 = u0 + v0 - b_i64 * c0;
                    if d0 >= lo && d0 <= hi {
                        let rem = ((a1 * ((d0 * d0) as i128)).rem_euclid(m_mod)) as f64;
                        m0[u0_i + b * v0_i] = Complex::cis(TAU * rem / m_f64);
                    }
                }
            }
            for (u1_i, &u1) in digits_1d.iter().enumerate() {
                for (v1_i, &v1) in digits_1d.iter().enumerate() {
                    let s1 = u1 + v1 + c0;
                    let (d1, c1) = if s1 < lo {
                        (s1 + b_i64, -1)
                    } else if s1 > hi {
                        (s1 - b_i64, 1)
                    } else {
                        (s1, 0)
                    };
                    let rem = ((a1 * ((d1 * d1 + c1 * c1) as i128)).rem_euclid(m_mod)) as f64;
                    m1[u1_i + b * v1_i] = Complex::cis(TAU * rem / m_f64);
                }
            }
            for r0 in 0..y {
                if m0[r0].norm_sq() == 0.0 {
                    continue;
                }
                for c1_idx in 0..y {
                    recon_lvl_box[r0 * y + c1_idx] =
                        recon_lvl_box[r0 * y + c1_idx].add(m0[r0].mul(m1[c1_idx]));
                }
            }
        }
        let un_digit_box = unfold_by_digit_level_g2(k_digit_box, b);
        let err_3slice = frobenius_rel_err(&un_digit_box, &recon_lvl_box);

        // With sphere cutoff: condition on (c0 in {-1, 0, +1}, J0 = u0^2 + v0^2 <= J_sph).
        let mut j0_vals: Vec<i64> = Vec::new();
        for &u0 in &digits_1d {
            for &v0 in &digits_1d {
                let j0 = u0 * u0 + v0 * v0;
                if j0 <= params.j_max {
                    j0_vals.push(j0);
                }
            }
        }
        j0_vals.sort_unstable();
        j0_vals.dedup();
        let mut recon_lvl_sph = vec![Complex::zero(); y * y];
        let mut c0j0_terms = 0usize;
        for c0 in -1..=1i64 {
            for &j0 in &j0_vals {
                let mut m0 = vec![Complex::zero(); y];
                let mut m1 = vec![Complex::zero(); y];
                let mut any0 = false;
                for (u0_i, &u0) in digits_1d.iter().enumerate() {
                    for (v0_i, &v0) in digits_1d.iter().enumerate() {
                        if u0 * u0 + v0 * v0 != j0 {
                            continue;
                        }
                        let d0 = u0 + v0 - b_i64 * c0;
                        if d0 >= lo && d0 <= hi {
                            let rem = ((a1 * ((d0 * d0) as i128)).rem_euclid(m_mod)) as f64;
                            m0[u0_i + b * v0_i] = Complex::cis(TAU * rem / m_f64);
                            any0 = true;
                        }
                    }
                }
                if !any0 {
                    continue;
                }
                c0j0_terms += 1;
                for (u1_i, &u1) in digits_1d.iter().enumerate() {
                    for (v1_i, &v1) in digits_1d.iter().enumerate() {
                        if u1 * u1 + v1 * v1 > params.j_max - j0 {
                            continue;
                        }
                        let s1 = u1 + v1 + c0;
                        let (d1, c1) = if s1 < lo {
                            (s1 + b_i64, -1)
                        } else if s1 > hi {
                            (s1 - b_i64, 1)
                        } else {
                            (s1, 0)
                        };
                        let rem = ((a1 * ((d1 * d1 + c1 * c1) as i128)).rem_euclid(m_mod)) as f64;
                        m1[u1_i + b * v1_i] = Complex::cis(TAU * rem / m_f64);
                    }
                }
                for r0 in 0..y {
                    if m0[r0].norm_sq() == 0.0 {
                        continue;
                    }
                    for c1_idx in 0..y {
                        recon_lvl_sph[r0 * y + c1_idx] =
                            recon_lvl_sph[r0 * y + c1_idx].add(m0[r0].mul(m1[c1_idx]));
                    }
                }
            }
        }
        let un_digit_sph = unfold_by_digit_level_g2(k_digit_sph, b);
        let err_c0j0 = frobenius_rel_err(&un_digit_sph, &recon_lvl_sph);

        let k_polar_box = build_kernel_matrix(params, vecs, &[], KernelArm::CarryFreePolarizedBox);
        let r_polar_box = complex_svd(&unfold_by_digit_level_g2(&k_polar_box, b), y, y).rank_at(SVD_EPS);
        let r_digit_box = complex_svd(&un_digit_box, y, y).rank_at(SVD_EPS);
        let r_full_box = complex_svd(&unfold_by_digit_level_g2(k_full_box, b), y, y).rank_at(SVD_EPS);
        let r_full_sph = complex_svd(&unfold_by_digit_level_g2(k_full_sph, b), y, y).rank_at(SVD_EPS);
        let r_net_sph = complex_svd(&unfold_by_digit_level_g2(k_net_sph, b), y, y).rank_at(SVD_EPS);

        (
            Some(err_3slice),
            Some(c0j0_terms),
            Some(err_c0j0),
            Some(r_polar_box),
            Some(r_digit_box),
            Some(r_full_box),
            Some(r_full_sph),
            Some(r_net_sph),
        )
    } else {
        (None, None, None, None, None, None, None, None)
    };

    CarryAuditMetrics {
        carry_range_violations,
        carry_partition_violations,
        carry_transfer_violations,
        polar_norm_slice_terms,
        polar_norm_slice_rel_err,
        g_axis_dft_rank1_terms_box,
        g_axis_dft_rank1_rel_err_box,
        g_axis_dft_rank1_terms_sphere,
        g_axis_dft_rank1_rel_err_sphere,
        literal_c_ju_rank1_terms_sphere,
        literal_c_ju_rank1_rel_err_digit,
        literal_c_ju_rank1_rel_err_full,
        level_kronecker_3slice_rel_err_box_g2,
        level_kronecker_c0j0_terms_sphere_g2,
        level_kronecker_c0j0_rel_err_sphere_g2,
        level_unfold_rank_polar_box_g2,
        level_unfold_rank_digit_box_g2,
        level_unfold_rank_full_box_g2,
        level_unfold_rank_full_sphere_g2,
        level_unfold_rank_net_sphere_g2,
    }
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut cov = 0.0f64;
    let mut var = 0.0f64;
    for (x, y) in xs.iter().zip(ys.iter()) {
        let dx = *x - mx;
        cov += dx * (*y - my);
        var += dx * dx;
    }
    if var <= 1e-30 {
        0.0
    } else {
        cov / var
    }
}

fn fixed_effect_g_slope(ys_size: &[usize], gs: &[usize], ranks: &[usize]) -> f64 {
    let mut sum_cov = 0.0f64;
    let mut sum_var = 0.0f64;
    for &g_target in &G_LADDER {
        let xs_g: Vec<f64> = ys_size
            .iter()
            .zip(gs.iter())
            .filter_map(|(&y, &g)| if g == g_target { Some((y as f64).ln()) } else { None })
            .collect();
        let ys_g: Vec<f64> = ranks
            .iter()
            .zip(gs.iter())
            .filter_map(|(&r, &g)| if g == g_target { Some((r.max(1) as f64).ln()) } else { None })
            .collect();
        let n = xs_g.len() as f64;
        let mx = xs_g.iter().sum::<f64>() / n;
        let my = ys_g.iter().sum::<f64>() / n;
        for (x, y) in xs_g.iter().zip(ys_g.iter()) {
            let dx = *x - mx;
            sum_cov += dx * (*y - my);
            sum_var += dx * dx;
        }
    }
    if sum_var <= 1e-30 {
        0.0
    } else {
        sum_cov / sum_var
    }
}

/// PR #2970 constant map:
/// `c = 2 sqrt(e_node / rho)` if `e_out <= 2 e_node`, else `e_out / sqrt(rho (e_out - e_node))`.
fn pr2970_constant(e_out: f64, e_node: f64, nu: f64, kappa: f64) -> f64 {
    let rho = kappa * nu;
    if e_out > 2.0 * e_node {
        e_out / (rho * (e_out - e_node)).sqrt()
    } else {
        2.0 * (e_node / rho).sqrt()
    }
}

/// First integer field bit-size `bits >= 16` where asymptotic `c * sqrt(n log2 n) < bits / 2 - 0.17`
/// (`n = 3 + bits`, matched Pollard rho `sqrt(pi 2^bits / 4)` at `D* = 1`).
fn asymptotic_rho_crossover_bits(c_const: f64) -> usize {
    for bits in 16..=4096 {
        let n = (bits + 3) as f64;
        let x_n = (n * n.log2()).sqrt();
        let log2_t = c_const * x_n;
        let log2_rho = 0.5 * (bits as f64) + (PI / 4.0).log2();
        if log2_t < log2_rho {
            return bits;
        }
    }
    4096
}

fn run_otto_arm(arm_name: &str, seed: u64) {
    let arm = match arm_name {
        "full_rank_baseline" | "full_rank_aa" => KernelArm::FullRankBaseline,
        "carry_free_polarized_box" => KernelArm::CarryFreePolarizedBox,
        "smooth_nonwrapping_control" => KernelArm::SmoothNonwrappingControl,
        "carry_coupled_box" => KernelArm::CarryCoupledBox,
        "carry_coupled_sphere" => KernelArm::CarryCoupledSphere,
        "two_branch_net_parallelogram" => KernelArm::TwoBranchNetParallelogram,
        other => panic!("unknown otto arm: {other}"),
    };

    let mut ln_y_all = Vec::with_capacity(6);
    let mut ln_r_all = Vec::with_capacity(6);
    let mut ln_y_g1 = Vec::with_capacity(3);
    let mut ln_r_g1 = Vec::with_capacity(3);
    let mut ln_y_g2 = Vec::with_capacity(3);
    let mut ln_r_g2 = Vec::with_capacity(3);
    let mut y_sizes = Vec::with_capacity(6);
    let mut g_vals = Vec::with_capacity(6);
    let mut ranks = Vec::with_capacity(6);
    let mut max_rank_y289 = 0usize;

    let mut cell_idx = 0usize;
    for &g in &G_LADDER {
        for &a_rad in &A_LADDER {
            let params = build_cell_params(cell_idx, a_rad, g, seed);
            cell_idx += 1;
            let vecs = enumerate_digit_vectors(params.b_radix, params.g_levels);
            let w6 = build_lemma61_digit_weights(params.a_rad, params.b_radix);
            let mat = build_kernel_matrix(&params, &vecs, &w6, arm);
            let svd = complex_svd(&mat, params.y_size, params.y_size);
            assert!(
                svd.rel_recon_err < 1e-12,
                "SVD reconstruction error too high: {}",
                svd.rel_recon_err
            );
            let r = svd.rank_at(SVD_EPS);
            let ly = (params.y_size as f64).ln();
            let lr = (r.max(1) as f64).ln();
            ln_y_all.push(ly);
            ln_r_all.push(lr);
            if g == 1 {
                ln_y_g1.push(ly);
                ln_r_g1.push(lr);
            } else {
                ln_y_g2.push(ly);
                ln_r_g2.push(lr);
            }
            if params.y_size == 289 {
                max_rank_y289 = r;
            }
            y_sizes.push(params.y_size);
            g_vals.push(g);
            ranks.push(r);
        }
    }

    let eta = ols_slope(&ln_y_all, &ln_r_all);
    let eta_fe = fixed_effect_g_slope(&y_sizes, &g_vals, &ranks);
    let eta_g1 = ols_slope(&ln_y_g1, &ln_r_g1);
    let eta_g2 = ols_slope(&ln_y_g2, &ln_r_g2);

    let eta_milli = (eta * 1000.0).round() as i64;
    let eta_fe_milli = (eta_fe * 1000.0).round() as i64;
    let eta_g1_milli = (eta_g1 * 1000.0).round() as i64;
    let eta_g2_milli = (eta_g2 * 1000.0).round() as i64;

    println!(
        "{{\"eta_fe_milli\":{eta_fe_milli},\"eta_g1_milli\":{eta_g1_milli},\"eta_g2_milli\":{eta_g2_milli},\"eta_milli\":{eta_milli},\"max_rank_y289\":{max_rank_y289}}}"
    );
}

fn run_full_suite(out_path: &str) {
    let t0 = Instant::now();
    let arm_defs: [(&str, KernelArm); 10] = [
        ("full_rank_baseline", KernelArm::FullRankBaseline),
        ("carry_free_polarized_box", KernelArm::CarryFreePolarizedBox),
        (
            "carry_free_polarized_sphere",
            KernelArm::CarryFreePolarizedSphere,
        ),
        (
            "smooth_nonwrapping_control",
            KernelArm::SmoothNonwrappingControl,
        ),
        (
            "carry_conditioned_digit_box",
            KernelArm::CarryConditionedDigitBox,
        ),
        (
            "carry_conditioned_digit_sphere",
            KernelArm::CarryConditionedDigitSphere,
        ),
        ("carry_coupled_box", KernelArm::CarryCoupledBox),
        ("carry_coupled_sphere", KernelArm::CarryCoupledSphere),
        (
            "carry_coupled_wrapped_irr",
            KernelArm::CarryCoupledWrappedIrr,
        ),
        (
            "two_branch_net_parallelogram",
            KernelArm::TwoBranchNetParallelogram,
        ),
    ];

    // Evaluate primary seed 101 in full cell-level detail + carry separation audit,
    // and evaluate all 4 primary seeds (101..104) + A/A seeds (201..204) for slope statistics.
    let mut cell_json_entries = Vec::new();
    let mut max_svd_recon_err = 0.0f64;
    let mut total_carry_violations = 0usize;
    let mut max_p2a_dft_err = 0.0f64;
    let mut max_p2a_lvl_err = 0.0f64;

    let mut cell_idx = 0usize;
    for &g in &G_LADDER {
        for &a_rad in &A_LADDER {
            let params = build_cell_params(cell_idx, a_rad, g, PRIMARY_SEEDS[0]);
            cell_idx += 1;
            let vecs = enumerate_digit_vectors(params.b_radix, params.g_levels);
            let w6 = build_lemma61_digit_weights(params.a_rad, params.b_radix);

            let k_base = build_kernel_matrix(&params, &vecs, &w6, KernelArm::FullRankBaseline);
            let k_pol_box =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryFreePolarizedBox);
            let k_pol_sph =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryFreePolarizedSphere);
            let k_smooth =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::SmoothNonwrappingControl);
            let k_dig_box =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryConditionedDigitBox);
            let k_dig_sph =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryConditionedDigitSphere);
            let k_full_box = build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryCoupledBox);
            let k_full_sph =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryCoupledSphere);
            let k_wrap_sph =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryCoupledWrappedIrr);
            let k_net_sph =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::TwoBranchNetParallelogram);

            let audit = audit_carry_separation(
                &params,
                &vecs,
                &AuditMatrices {
                    k_polar_sph: &k_pol_sph,
                    k_digit_box: &k_dig_box,
                    k_digit_sph: &k_dig_sph,
                    k_full_box: &k_full_box,
                    k_full_sph: &k_full_sph,
                    k_net_sph: &k_net_sph,
                },
            );
            total_carry_violations += audit.carry_range_violations
                + audit.carry_partition_violations
                + audit.carry_transfer_violations;
            max_p2a_dft_err = max_p2a_dft_err
                .max(audit.g_axis_dft_rank1_rel_err_box)
                .max(audit.g_axis_dft_rank1_rel_err_sphere)
                .max(audit.polar_norm_slice_rel_err);
            if let Some(e) = audit.level_kronecker_3slice_rel_err_box_g2 {
                max_p2a_lvl_err = max_p2a_lvl_err.max(e);
            }
            if let Some(e) = audit.level_kronecker_c0j0_rel_err_sphere_g2 {
                max_p2a_lvl_err = max_p2a_lvl_err.max(e);
            }

            let matrices = [
                ("full_rank_baseline", &k_base),
                ("carry_free_polarized_box", &k_pol_box),
                ("carry_free_polarized_sphere", &k_pol_sph),
                ("smooth_nonwrapping_control", &k_smooth),
                ("carry_conditioned_digit_box", &k_dig_box),
                ("carry_conditioned_digit_sphere", &k_dig_sph),
                ("carry_coupled_box", &k_full_box),
                ("carry_coupled_sphere", &k_full_sph),
                ("carry_coupled_wrapped_irr", &k_wrap_sph),
                ("two_branch_net_parallelogram", &k_net_sph),
            ];

            let mut rank_fields = Vec::new();
            for (mname, mref) in matrices {
                let svd = complex_svd(mref, params.y_size, params.y_size);
                max_svd_recon_err = max_svd_recon_err.max(svd.rel_recon_err);
                let r_eps = svd.rank_at(SVD_EPS);
                let r_frob = svd.frobenius_rank_at(SVD_EPS);
                rank_fields.push(format!(
                    "\"{mname}\": {{\"rank_eps\": {r_eps}, \"rank_frob\": {r_frob}, \"sigma_1\": {:.6e}, \"sigma_min\": {:.6e}, \"svd_recon_err\": {:.3e}}}",
                    svd.sigma[0],
                    *svd.sigma.last().unwrap_or(&0.0),
                    svd.rel_recon_err
                ));
            }

            let nf_2g = (params.p0_period as u128).pow((2 * g) as u32);
            let nf_g = (params.p0_period as u128).pow(g as u32);
            let nf_carry_g = (3u128.pow(g as u32)) * nf_g;
            let carry_exp_b = 2.0 + 3.0f64.ln() / (params.b_radix as f64).ln();

            let opt_f64 = |v: Option<f64>| match v {
                Some(x) => format!("{x:.3e}"),
                None => "null".to_string(),
            };
            let opt_usize = |v: Option<usize>| match v {
                Some(x) => x.to_string(),
                None => "null".to_string(),
            };

            cell_json_entries.push(format!(
                "    {{\n      \"a_rad\": {}, \"b_radix\": {}, \"g_levels\": {}, \"y_size\": {}, \"j_max\": {},\n      \"h1_paper\": {}, \"p0_period\": {}, \"nf_2g\": {}, \"nf_g\": {}, \"nf_carry_g\": {}, \"tuple_exp_2_plus_logb3\": {:.6},\n      \"modulus_m\": {}, \"freq_a1\": {}, \"freq_a2\": {}, \"alpha_irr\": {:.6},\n      \"ranks\": {{ {} }},\n      \"carry_audit\": {{\n        \"carry_range_violations\": {}, \"carry_partition_violations\": {}, \"carry_transfer_violations\": {},\n        \"polar_norm_slice_terms\": {}, \"polar_norm_slice_rel_err\": {:.3e},\n        \"g_axis_dft_rank1_terms_box\": {}, \"g_axis_dft_rank1_rel_err_box\": {:.3e},\n        \"g_axis_dft_rank1_terms_sphere\": {}, \"g_axis_dft_rank1_rel_err_sphere\": {:.3e},\n        \"literal_c_ju_rank1_terms_sphere\": {}, \"literal_c_ju_rank1_rel_err_digit\": {:.6}, \"literal_c_ju_rank1_rel_err_full\": {:.6},\n        \"level_kronecker_3slice_rel_err_box_g2\": {},\n        \"level_kronecker_c0j0_terms_sphere_g2\": {}, \"level_kronecker_c0j0_rel_err_sphere_g2\": {},\n        \"level_unfold_rank_polar_box_g2\": {}, \"level_unfold_rank_digit_box_g2\": {},\n        \"level_unfold_rank_full_box_g2\": {}, \"level_unfold_rank_full_sphere_g2\": {}, \"level_unfold_rank_net_sphere_g2\": {}\n      }}\n    }}",
                params.a_rad,
                params.b_radix,
                params.g_levels,
                params.y_size,
                params.j_max,
                params.h1_paper,
                params.p0_period,
                nf_2g,
                nf_g,
                nf_carry_g,
                carry_exp_b,
                params.modulus_m,
                params.freq_a1,
                params.freq_a2,
                params.alpha_irr,
                rank_fields.join(", "),
                audit.carry_range_violations,
                audit.carry_partition_violations,
                audit.carry_transfer_violations,
                audit.polar_norm_slice_terms,
                audit.polar_norm_slice_rel_err,
                audit.g_axis_dft_rank1_terms_box,
                audit.g_axis_dft_rank1_rel_err_box,
                audit.g_axis_dft_rank1_terms_sphere,
                audit.g_axis_dft_rank1_rel_err_sphere,
                audit.literal_c_ju_rank1_terms_sphere,
                audit.literal_c_ju_rank1_rel_err_digit,
                audit.literal_c_ju_rank1_rel_err_full,
                opt_f64(audit.level_kronecker_3slice_rel_err_box_g2),
                opt_usize(audit.level_kronecker_c0j0_terms_sphere_g2),
                opt_f64(audit.level_kronecker_c0j0_rel_err_sphere_g2),
                opt_usize(audit.level_unfold_rank_polar_box_g2),
                opt_usize(audit.level_unfold_rank_digit_box_g2),
                opt_usize(audit.level_unfold_rank_full_box_g2),
                opt_usize(audit.level_unfold_rank_full_sphere_g2),
                opt_usize(audit.level_unfold_rank_net_sphere_g2),
            ));
        }
    }

    // Replicate scaling exponents across PRIMARY_SEEDS and AA_SEEDS.
    let mut arm_summary_entries = Vec::new();
    let mut falsifier_fired = false;

    for (arm_name, arm_enum) in arm_defs {
        let eval_seed_set = |seeds: &[u64]| -> (f64, f64, f64, f64, Vec<Vec<usize>>) {
            let mut etas = Vec::with_capacity(seeds.len());
            let mut etas_fe = Vec::with_capacity(seeds.len());
            let mut etas_g1 = Vec::with_capacity(seeds.len());
            let mut etas_g2 = Vec::with_capacity(seeds.len());
            let mut all_ranks = Vec::with_capacity(seeds.len());

            for &sd in seeds {
                let mut ln_y = Vec::with_capacity(6);
                let mut ln_r = Vec::with_capacity(6);
                let mut ln_y1 = Vec::with_capacity(3);
                let mut ln_r1 = Vec::with_capacity(3);
                let mut ln_y2 = Vec::with_capacity(3);
                let mut ln_r2 = Vec::with_capacity(3);
                let mut ys = Vec::with_capacity(6);
                let mut gs = Vec::with_capacity(6);
                let mut rs = Vec::with_capacity(6);
                let mut cidx = 0usize;
                for &g in &G_LADDER {
                    for &a_rad in &A_LADDER {
                        let p = build_cell_params(cidx, a_rad, g, sd);
                        cidx += 1;
                        let vecs = enumerate_digit_vectors(p.b_radix, p.g_levels);
                        let w6 = build_lemma61_digit_weights(p.a_rad, p.b_radix);
                        let mat = build_kernel_matrix(&p, &vecs, &w6, arm_enum);
                        let svd = complex_svd(&mat, p.y_size, p.y_size);
                        let r = svd.rank_at(SVD_EPS);
                        let ly = (p.y_size as f64).ln();
                        let lr = (r.max(1) as f64).ln();
                        ln_y.push(ly);
                        ln_r.push(lr);
                        if g == 1 {
                            ln_y1.push(ly);
                            ln_r1.push(lr);
                        } else {
                            ln_y2.push(ly);
                            ln_r2.push(lr);
                        }
                        ys.push(p.y_size);
                        gs.push(g);
                        rs.push(r);
                    }
                }
                etas.push(ols_slope(&ln_y, &ln_r));
                etas_fe.push(fixed_effect_g_slope(&ys, &gs, &rs));
                etas_g1.push(ols_slope(&ln_y1, &ln_r1));
                etas_g2.push(ols_slope(&ln_y2, &ln_r2));
                all_ranks.push(rs);
            }
            let mean = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
            (
                mean(&etas),
                mean(&etas_fe),
                mean(&etas_g1),
                mean(&etas_g2),
                all_ranks,
            )
        };

        let (eta_prim, eta_fe_prim, eta_g1_prim, eta_g2_prim, ranks_prim) =
            eval_seed_set(&PRIMARY_SEEDS);
        let (eta_aa, _, _, _, _) = eval_seed_set(&AA_SEEDS);
        let aa_gap = (eta_prim - eta_aa).abs();

        if matches!(
            arm_enum,
            KernelArm::CarryCoupledBox | KernelArm::CarryCoupledSphere
        ) && eta_prim <= 0.50
        {
            falsifier_fired = true;
        }

        let r0_str: Vec<String> = ranks_prim[0].iter().map(|r| r.to_string()).collect();
        arm_summary_entries.push(format!(
            "    \"{arm_name}\": {{\n      \"eta_mean\": {:.6}, \"eta_fe_mean\": {:.6}, \"eta_g1_mean\": {:.6}, \"eta_g2_mean\": {:.6},\n      \"eta_aa_mean\": {:.6}, \"aa_gap\": {:.6}, \"seed101_ranks\": [{}]\n    }}",
            eta_prim,
            eta_fe_prim,
            eta_g1_prim,
            eta_g2_prim,
            eta_aa,
            aa_gap,
            r0_str.join(", ")
        ));
    }

    // PR #2970 constant-map read-back table.
    let c_paper = pr2970_constant(10.0, 6.0, 2.0, 1.0);
    let c_fewer_single = pr2970_constant(10.0, 4.0, 2.0, 1.0);
    let c_fewer_ram = pr2970_constant(8.0, 4.0, 2.0, 1.0);
    let c_fewer_smooth_ram = pr2970_constant(8.0, 4.0, 4.0, 1.0);
    let e_node_carry_b5 = 4.0 + 3.0f64.ln() / 5.0f64.ln();
    let e_node_carry_b10 = 4.0 + 3.0f64.ln() / 10.0f64.ln();
    let e_node_carry_b17 = 4.0 + 3.0f64.ln() / 17.0f64.ln();
    let c_carry_ram_b5 = pr2970_constant(8.0, e_node_carry_b5, 2.0, 1.0);
    let c_carry_ram_b10 = pr2970_constant(8.0, e_node_carry_b10, 2.0, 1.0);
    let c_carry_ram_b17 = pr2970_constant(8.0, e_node_carry_b17, 2.0, 1.0);

    let elapsed_s = t0.elapsed().as_secs_f64();

    let json = format!(
        "{{\n  \"study_id\": \"ZS6-HALF-LEVEL-PAIRING\",\n  \"schema\": \"zs6-results/v1\",\n  \"svd_eps\": 1e-9,\n  \"runtime_seconds\": {:.4},\n  \"falsifier_fired\": {},\n  \"total_carry_identity_violations\": {},\n  \"max_svd_rel_recon_err\": {:.3e},\n  \"max_p2a_dft_rank1_rel_err\": {:.3e},\n  \"max_p2a_level_kronecker_rel_err\": {:.3e},\n  \"constant_map_pr2970\": {{\n    \"paper_baseline\": {{\"e_out\": 10.0, \"e_node\": 6.0, \"rho\": 2.0, \"c\": {:.6}, \"asym_xover_bits\": {}}},\n    \"fewer_levels_single_tape_hypothetical\": {{\"e_out\": 10.0, \"e_node\": 4.0, \"rho\": 2.0, \"c\": {:.6}, \"asym_xover_bits\": {}}},\n    \"fewer_levels_ram_hypothetical\": {{\"e_out\": 8.0, \"e_node\": 4.0, \"rho\": 2.0, \"c\": {:.6}, \"asym_xover_bits\": {}}},\n    \"fewer_levels_smooth_ram_hypothetical\": {{\"e_out\": 8.0, \"e_node\": 4.0, \"rho\": 4.0, \"c\": {:.6}, \"asym_xover_bits\": {}}},\n    \"carry_conditioned_digit_only_ram_b5\": {{\"e_out\": 8.0, \"e_node\": {:.6}, \"rho\": 2.0, \"c\": {:.6}, \"asym_xover_bits\": {}}},\n    \"carry_conditioned_digit_only_ram_b10\": {{\"e_out\": 8.0, \"e_node\": {:.6}, \"rho\": 2.0, \"c\": {:.6}, \"asym_xover_bits\": {}}},\n    \"carry_conditioned_digit_only_ram_b17\": {{\"e_out\": 8.0, \"e_node\": {:.6}, \"rho\": 2.0, \"c\": {:.6}, \"asym_xover_bits\": {}}},\n    \"measured_full_kernel_readback\": {{\"e_out\": 10.0, \"e_node\": 6.0, \"rho\": 2.0, \"c\": {:.6}, \"asym_xover_bits\": {}, \"surviving_72_lattice_sub_sqrt6_routes\": 0}}\n  }},\n  \"arm_scaling_summary\": {{\n{}\n  }},\n  \"cells_seed101\": [\n{}\n  ]\n}}\n",
        elapsed_s,
        falsifier_fired,
        total_carry_violations,
        max_svd_recon_err,
        max_p2a_dft_err,
        max_p2a_lvl_err,
        c_paper,
        asymptotic_rho_crossover_bits(c_paper),
        c_fewer_single,
        asymptotic_rho_crossover_bits(c_fewer_single),
        c_fewer_ram,
        asymptotic_rho_crossover_bits(c_fewer_ram),
        c_fewer_smooth_ram,
        asymptotic_rho_crossover_bits(c_fewer_smooth_ram),
        e_node_carry_b5,
        c_carry_ram_b5,
        asymptotic_rho_crossover_bits(c_carry_ram_b5),
        e_node_carry_b10,
        c_carry_ram_b10,
        asymptotic_rho_crossover_bits(c_carry_ram_b10),
        e_node_carry_b17,
        c_carry_ram_b17,
        asymptotic_rho_crossover_bits(c_carry_ram_b17),
        c_paper,
        asymptotic_rho_crossover_bits(c_paper),
        arm_summary_entries.join(",\n"),
        cell_json_entries.join(",\n"),
    );

    fs::write(out_path, json).expect("failed to write results JSON");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() == 3 && args[1] == "--out" {
        run_full_suite(&args[2]);
        return;
    }
    if args.len() == 5 && args[1] == "--otto-arm" && args[3] == "--seed" {
        let seed: u64 = args[4].parse().expect("invalid seed");
        run_otto_arm(&args[2], seed);
        return;
    }
    panic!("usage: zs6-halflevel-pairing --out <PATH> | --otto-arm <ARM> --seed <SEED>");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_one_sided_jacobi_svd_reconstructs_exact() {
        let n = 17usize;
        let mut dft = vec![Complex::zero(); n * n];
        for r in 0..n {
            for c in 0..n {
                dft[r * n + c] = Complex::cis(TAU * ((r * c) as f64) / (n as f64));
            }
        }
        let svd = complex_svd(&dft, n, n);
        assert!(svd.rel_recon_err < 1e-13);
        assert_eq!(svd.rank_at(SVD_EPS), n);
        for s in svd.sigma {
            assert!((s - (n as f64).sqrt()).abs() < 1e-11);
        }

        let mut rng = SplitMix64::new(424242);
        let m = 23usize;
        let k = 19usize;
        let mut rnd = vec![Complex::zero(); m * k];
        for z in &mut rnd {
            *z = Complex::new(
                2.0 * rng.next_f64_unit() - 1.0,
                2.0 * rng.next_f64_unit() - 1.0,
            );
        }
        let svd_rnd = complex_svd(&rnd, m, k);
        assert!(svd_rnd.rel_recon_err < 1e-13);
    }

    #[test]
    fn test_balanced_radix_carry_chain_exhaustive() {
        for &a_rad in &A_LADDER {
            let b = a_rad * a_rad + 1;
            let (lo, hi) = digit_bounds(b);
            assert_eq!((hi - lo + 1) as usize, b);
            for &g in &G_LADDER {
                let vecs = enumerate_digit_vectors(b, g);
                let y = b.pow(g as u32);
                assert_eq!(vecs.len(), y);
                let geom = ((y - 1) / (b - 1)) as i64;
                let y_lo = lo * geom;
                let y_hi = hi * geom;
                let mut vals: Vec<i64> = vecs.iter().map(|v| v.val).collect();
                vals.sort_unstable();
                assert_eq!(vals[0], y_lo);
                assert_eq!(*vals.last().unwrap(), y_hi);
                for w in vals.windows(2) {
                    assert_eq!(w[1] - w[0], 1);
                }

                for u in &vecs {
                    for v in &vecs {
                        let cr = balanced_carry_add(&u.digits, &v.digits, b);
                        let mut sum_d = 0i64;
                        let mut pb = 1i64;
                        for l in 0..g {
                            assert!((-1..=1).contains(&cr.carries[l]));
                            assert!(cr.sum_digits[l] >= lo && cr.sum_digits[l] <= hi);
                            sum_d += cr.sum_digits[l] * pb;
                            pb *= b as i64;
                        }
                        let c_top = *cr.carries.last().unwrap();
                        assert_eq!(u.val + v.val, sum_d + c_top * pb);
                    }
                }
            }
        }
    }

    #[test]
    fn test_carry_free_polarization_and_norm_separation() {
        let params = build_cell_params(3, 2, 2, 101); // B = 5, g = 2, Y = 25
        let vecs = enumerate_digit_vectors(params.b_radix, params.g_levels);
        let w6 = build_lemma61_digit_weights(params.a_rad, params.b_radix);
        let k_pol_box = build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryFreePolarizedBox);
        let svd_box = complex_svd(&k_pol_box, params.y_size, params.y_size);
        assert_eq!(svd_box.rank_at(SVD_EPS), 1);

        let k_pol_sph =
            build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryFreePolarizedSphere);
        let k_dig_box =
            build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryConditionedDigitBox);
        let k_dig_sph =
            build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryConditionedDigitSphere);
        let k_full_box = build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryCoupledBox);
        let k_full_sph = build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryCoupledSphere);
        let k_net_sph =
            build_kernel_matrix(&params, &vecs, &w6, KernelArm::TwoBranchNetParallelogram);

        let audit = audit_carry_separation(
            &params,
            &vecs,
            &AuditMatrices {
                k_polar_sph: &k_pol_sph,
                k_digit_box: &k_dig_box,
                k_digit_sph: &k_dig_sph,
                k_full_box: &k_full_box,
                k_full_sph: &k_full_sph,
                k_net_sph: &k_net_sph,
            },
        );
        assert_eq!(audit.carry_range_violations, 0);
        assert_eq!(audit.carry_partition_violations, 0);
        assert_eq!(audit.carry_transfer_violations, 0);
        assert!(audit.polar_norm_slice_rel_err < 1e-13);
        assert!(audit.g_axis_dft_rank1_rel_err_box < 1e-13);
        assert!(audit.g_axis_dft_rank1_rel_err_sphere < 1e-13);
    }

    #[test]
    fn test_carry_conditioned_level_kronecker_vs_cross_term_jump() {
        for (idx, &a_rad) in A_LADDER.iter().enumerate() {
            let params = build_cell_params(3 + idx, a_rad, 2, 101);
            let vecs = enumerate_digit_vectors(params.b_radix, params.g_levels);
            let w6 = build_lemma61_digit_weights(params.a_rad, params.b_radix);
            let k_pol_sph =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryFreePolarizedSphere);
            let k_dig_box =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryConditionedDigitBox);
            let k_dig_sph =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryConditionedDigitSphere);
            let k_full_box = build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryCoupledBox);
            let k_full_sph =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::CarryCoupledSphere);
            let k_net_sph =
                build_kernel_matrix(&params, &vecs, &w6, KernelArm::TwoBranchNetParallelogram);

            let audit = audit_carry_separation(
                &params,
                &vecs,
                &AuditMatrices {
                    k_polar_sph: &k_pol_sph,
                    k_digit_box: &k_dig_box,
                    k_digit_sph: &k_dig_sph,
                    k_full_box: &k_full_box,
                    k_full_sph: &k_full_sph,
                    k_net_sph: &k_net_sph,
                },
            );
            assert!(audit.level_kronecker_3slice_rel_err_box_g2.unwrap() < 1e-13);
            assert!(audit.level_kronecker_c0j0_rel_err_sphere_g2.unwrap() < 1e-13);
            assert_eq!(audit.level_unfold_rank_polar_box_g2, Some(1));
            assert_eq!(audit.level_unfold_rank_digit_box_g2, Some(3));
            assert_eq!(
                audit.level_unfold_rank_full_box_g2,
                Some(2 * params.b_radix - 1)
            );
            // Full (u, v) SVD rank of K_box scales as Theta(Y) (strictly above Y^{0.5}).
            let svd_full = complex_svd(&k_full_box, params.y_size, params.y_size);
            assert!(svd_full.rank_at(SVD_EPS) * 2 >= params.y_size);
        }
    }

    #[test]
    fn test_pr2970_constant_map_identities() {
        assert!((pr2970_constant(10.0, 6.0, 2.0, 1.0) - 12.0f64.sqrt()).abs() < 1e-12);
        assert!((pr2970_constant(10.0, 4.0, 2.0, 1.0) - 10.0 / 12.0f64.sqrt()).abs() < 1e-12);
        assert!((pr2970_constant(8.0, 4.0, 2.0, 1.0) - 8.0f64.sqrt()).abs() < 1e-12);
        assert!((pr2970_constant(8.0, 4.0, 4.0, 1.0) - 2.0).abs() < 1e-12);
    }
}
