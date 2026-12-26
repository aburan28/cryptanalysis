#![forbid(unsafe_code)]

use crate::ec::{mod_add, mod_inv, mod_mul, mod_sub, CurveClass, CurveInstance, EcPoint};
use crate::prng::SplitMix64;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

// =============================================================================
// I1: Non-Saturated QTT / MPS Middle-Bond SVD Rank & Entanglement Entropy
// =============================================================================

#[derive(Clone, Debug)]
pub struct SvdMetrics {
    pub r_eff: f64,
    pub s_vn: f64,
    pub r_stable: f64,
    pub e4: f64,
    pub frob_rel_err: f64,
}

/// Exact symmetric Jacobi eigendecomposition of m x m matrix G = A^T A, returning singular-value metrics.
pub fn exact_middle_cut_svd(signal: &[f64], m: usize) -> SvdMetrics {
    assert_eq!(signal.len(), m * m);
    // Compute Gram matrix G = A^T A (symmetric PSD, m x m)
    let mut g = vec![0.0f64; m * m];
    let mut frob2 = 0.0f64;
    for row in 0..m {
        let base = row * m;
        for c in 0..m {
            let v = signal[base + c];
            frob2 += v * v;
        }
    }
    for i in 0..m {
        for j in i..m {
            let mut acc = 0.0f64;
            for r in 0..m {
                acc += signal[r * m + i] * signal[r * m + j];
            }
            g[i * m + j] = acc;
            g[j * m + i] = acc;
        }
    }

    // Cyclic Jacobi diagonalization
    for _sweep in 0..40 {
        let mut max_off = 0.0f64;
        for p in 0..m {
            for q in (p + 1)..m {
                let apq = g[p * m + q];
                let abs_apq = apq.abs();
                if abs_apq > max_off {
                    max_off = abs_apq;
                }
                if abs_apq < 1e-13 * frob2.max(1.0) {
                    continue;
                }
                let app = g[p * m + p];
                let aqq = g[q * m + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                g[p * m + p] = app - t * apq;
                g[q * m + q] = aqq + t * apq;
                g[p * m + q] = 0.0;
                g[q * m + p] = 0.0;

                for r in 0..m {
                    if r == p || r == q {
                        continue;
                    }
                    let arp = g[r * m + p];
                    let arq = g[r * m + q];
                    let nrp = c * arp - s * arq;
                    let nrq = s * arp + c * arq;
                    g[r * m + p] = nrp;
                    g[p * m + r] = nrp;
                    g[r * m + q] = nrq;
                    g[q * m + r] = nrq;
                }
            }
        }
        if max_off < 1e-12 * frob2.max(1.0) {
            break;
        }
    }

    let mut eigs: Vec<f64> = (0..m).map(|i| g[i * m + i].max(0.0)).collect();
    eigs.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let sum_eigs: f64 = eigs.iter().sum();
    let frob_rel_err = (sum_eigs - frob2).abs() / frob2.max(1.0);
    let mut s_vn = 0.0f64;
    for &ev in &eigs {
        let prob = ev / sum_eigs;
        if prob > 1e-15 {
            s_vn -= prob * prob.ln();
        }
    }
    let r_eff = s_vn.exp();
    let r_stable = if eigs[0] > 0.0 { sum_eigs / eigs[0] } else { 0.0 };
    let e4: f64 = eigs.iter().take(4).sum::<f64>() / sum_eigs;
    SvdMetrics {
        r_eff,
        s_vn,
        r_stable,
        e4,
        frob_rel_err,
    }
}

/// Synthetic low-rank structured binary {-1, +1} indicator controls proving non-saturation.
pub fn qtt_positive_controls(log2_len: usize) -> (SvdMetrics, SvdMetrics) {
    let len = 1usize << log2_len;
    let m = 1usize << (log2_len / 2);
    // Control 1: periodic-4 indicator (exact Schmidt rank 1)
    let per4: Vec<f64> = (0..len)
        .map(|k| if (k % 4) < 2 { 1.0 } else { -1.0 })
        .collect();
    // Control 2: genuine {-1, +1} binary indicator of exact Schmidt rank 4:
    // row class c = i % 4 selects one of 4 orthogonal Walsh patterns over column j.
    let mut rank4 = vec![0.0f64; len];
    for i in 0..m {
        let cls = i % 4;
        for j in 0..m {
            let v = match cls {
                0 => 1.0,
                1 => if (j & 1) == 0 { 1.0 } else { -1.0 },
                2 => if ((j >> 1) & 1) == 0 { 1.0 } else { -1.0 },
                _ => if ((j >> 2) & 1) == 0 { 1.0 } else { -1.0 },
            };
            rank4[i * m + j] = v;
        }
    }
    (
        exact_middle_cut_svd(&per4, m),
        exact_middle_cut_svd(&rank4, m),
    )
}

#[derive(Clone, Debug)]
pub struct I1CurveReading {
    pub r_eff_l10: f64,
    pub null_r_eff_l10: f64,
    pub r_eff_l12: Option<f64>,
    pub s_vn_l12: Option<f64>,
    pub r_stable_l12: Option<f64>,
    pub e4_l12: Option<f64>,
    pub null_r_eff_l12: Option<f64>,
    pub null_s_vn_l12: Option<f64>,
    pub max_frob_err: f64,
}

pub fn run_i1_qtt(
    curve: &CurveInstance,
    xs: &[u64],
    null_reps: usize,
    rng: &mut SplitMix64,
) -> I1CurveReading {
    let half_p = curve.p / 2;
    // L = 10 (1024 -> 32x32, chi_max = 32; zero wrap for all 12..16b curves)
    let sig10: Vec<f64> = (1..=1024)
        .map(|k| if xs[k] < half_p { 1.0 } else { -1.0 })
        .collect();
    let svd10 = exact_middle_cut_svd(&sig10, 32);
    let mut max_frob_err = svd10.frob_rel_err;
    let mut null10_reff = 0.0;
    let mut perm10 = sig10.clone();
    for _ in 0..null_reps {
        rng.shuffle(&mut perm10);
        let ns = exact_middle_cut_svd(&perm10, 32);
        max_frob_err = max_frob_err.max(ns.frob_rel_err);
        null10_reff += ns.r_eff;
    }
    null10_reff /= null_reps as f64;

    // L = 12 (4096 -> 64x64, chi_max = 64; strictly b >= 13 for exact 40/class matching & zero wrap)
    let (r_eff_l12, s_vn_l12, r_stable_l12, e4_l12, null_r_eff_l12, null_s_vn_l12) =
        if curve.bits >= 13 && curve.n > 4096 {
        let sig12: Vec<f64> = (1..=4096)
            .map(|k| if xs[k] < half_p { 1.0 } else { -1.0 })
            .collect();
        let svd12 = exact_middle_cut_svd(&sig12, 64);
        max_frob_err = max_frob_err.max(svd12.frob_rel_err);
        let mut nr = 0.0;
        let mut ns_acc = 0.0;
        let mut perm12 = sig12.clone();
        for _ in 0..null_reps {
            rng.shuffle(&mut perm12);
            let ns = exact_middle_cut_svd(&perm12, 64);
            max_frob_err = max_frob_err.max(ns.frob_rel_err);
            nr += ns.r_eff;
            ns_acc += ns.s_vn;
        }
        (
            Some(svd12.r_eff),
            Some(svd12.s_vn),
            Some(svd12.r_stable),
            Some(svd12.e4),
            Some(nr / null_reps as f64),
            Some(ns_acc / null_reps as f64),
        )
    } else {
        (None, None, None, None, None, None)
    };

    I1CurveReading {
        r_eff_l10: svd10.r_eff,
        null_r_eff_l10: null10_reff,
        r_eff_l12,
        s_vn_l12,
        r_stable_l12,
        e4_l12,
        null_r_eff_l12,
        null_s_vn_l12,
        max_frob_err,
    }
}

// =============================================================================
// I2: Character-Sum Maximum max_{a != 0} |C_E(a)| / sqrt(p) via Bluestein FFT
// =============================================================================

/// Iterative radix-2 Cooley-Tukey FFT on power-of-two complex buffer `(re, im)`.
fn fft_radix2(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    assert!(n.is_power_of_two() && im.len() == n);
    // Bit-reversal permutation
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let ang = sign * 2.0 * PI / (len as f64);
        let wlen_r = ang.cos();
        let wlen_i = ang.sin();
        let mut i = 0usize;
        while i < n {
            let mut wr = 1.0f64;
            let mut wi = 0.0f64;
            for k in 0..half {
                let u_r = re[i + k];
                let u_i = im[i + k];
                let v_r = re[i + k + half] * wr - im[i + k + half] * wi;
                let v_i = re[i + k + half] * wi + im[i + k + half] * wr;
                re[i + k] = u_r + v_r;
                im[i + k] = u_i + v_i;
                re[i + k + half] = u_r - v_r;
                im[i + k + half] = u_i - v_i;
                let nwr = wr * wlen_r - wi * wlen_i;
                wi = wr * wlen_i + wi * wlen_r;
                wr = nwr;
            }
            i += len;
        }
        len <<= 1;
    }
    if inverse {
        let inv_n = 1.0 / (n as f64);
        for k in 0..n {
            re[k] *= inv_n;
            im[k] *= inv_n;
        }
    }
}

/// Reusable Bluestein chirp-Z FFT plan for exact length-N prime DFT.
pub struct BluesteinPlan {
    n: usize,
    m: usize,
    chirp_r: Vec<f64>,
    chirp_i: Vec<f64>,
    b_fft_r: Vec<f64>,
    b_fft_i: Vec<f64>,
}

impl BluesteinPlan {
    pub fn new(n: usize) -> Self {
        let m = (2 * n - 1).next_power_of_two();
        let mut chirp_r = vec![0.0f64; n];
        let mut chirp_i = vec![0.0f64; n];
        let two_n = (2 * n) as u128;
        for k in 0..n {
            let k2_mod = ((k as u128) * (k as u128)) % two_n;
            let angle = PI * (k2_mod as f64) / (n as f64);
            chirp_r[k] = angle.cos();
            chirp_i[k] = -angle.sin();
        }
        let mut b_fft_r = vec![0.0f64; m];
        let mut b_fft_i = vec![0.0f64; m];
        b_fft_r[0] = chirp_r[0];
        b_fft_i[0] = -chirp_i[0];
        for k in 1..n {
            b_fft_r[k] = chirp_r[k];
            b_fft_i[k] = -chirp_i[k];
            b_fft_r[m - k] = chirp_r[k];
            b_fft_i[m - k] = -chirp_i[k];
        }
        fft_radix2(&mut b_fft_r, &mut b_fft_i, false);
        Self {
            n,
            m,
            chirp_r,
            chirp_i,
            b_fft_r,
            b_fft_i,
        }
    }

    /// Exact real-input prime-length DFT returning `(re, im)` of length N.
    pub fn dft_real(&self, input: &[f64]) -> (Vec<f64>, Vec<f64>) {
        assert_eq!(input.len(), self.n);
        let mut a_r = vec![0.0f64; self.m];
        let mut a_i = vec![0.0f64; self.m];
        for k in 0..self.n {
            let v = input[k];
            if v != 0.0 {
                a_r[k] = v * self.chirp_r[k];
                a_i[k] = v * self.chirp_i[k];
            }
        }
        fft_radix2(&mut a_r, &mut a_i, false);
        for k in 0..self.m {
            let ar = a_r[k];
            let ai = a_i[k];
            let br = self.b_fft_r[k];
            let bi = self.b_fft_i[k];
            a_r[k] = ar * br - ai * bi;
            a_i[k] = ar * bi + ai * br;
        }
        fft_radix2(&mut a_r, &mut a_i, true);
        let mut out_r = vec![0.0f64; self.n];
        let mut out_i = vec![0.0f64; self.n];
        for k in 0..self.n {
            let cr = a_r[k];
            let ci = a_i[k];
            out_r[k] = cr * self.chirp_r[k] - ci * self.chirp_i[k];
            out_i[k] = cr * self.chirp_i[k] + ci * self.chirp_r[k];
        }
        (out_r, out_i)
    }
}

/// Partition distinct nonzero x-coordinates of E(F_p) into map x -> [k, N-k].
pub fn build_x_to_ks(xs: &[u64]) -> BTreeMap<u64, [usize; 2]> {
    let mut map: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
    for (k, &x) in xs.iter().enumerate().skip(1) {
        if x == 0 {
            continue;
        }
        map.entry(x).or_default().push(k);
    }
    let mut out = BTreeMap::new();
    for (x, ks) in map {
        if ks.len() == 2 {
            out.insert(x, [ks[0], ks[1]]);
        }
    }
    out
}

/// Build zeta_3 3-orbits `{x, beta*x, beta^2*x}` for a Class C (j=0) curve.
pub fn build_zeta_orbits(
    curve: &CurveInstance,
    x_to_ks: &BTreeMap<u64, [usize; 2]>,
) -> Vec<[u64; 3]> {
    let beta = curve.beta_fp.expect("Class C requires beta_fp");
    let p = curve.p;
    let mut seen = BTreeSet::new();
    let mut orbits = Vec::new();
    for &x in x_to_ks.keys() {
        if seen.contains(&x) {
            continue;
        }
        let x1 = mod_mul(beta, x, p);
        let x2 = mod_mul(beta, x1, p);
        if x_to_ks.contains_key(&x1) && x_to_ks.contains_key(&x2) {
            seen.insert(x);
            seen.insert(x1);
            seen.insert(x2);
            orbits.push([x, x1, x2]);
        }
    }
    orbits
}

fn eval_charsum_stats(
    plan: &BluesteinPlan,
    p: u64,
    n: usize,
    ks: &[usize],
    lambda_fn: Option<u64>,
    crosscheck_freqs: usize,
    rng: &mut SplitMix64,
) -> (f64, Option<f64>, f64) {
    let mut indicator = vec![0.0f64; n];
    for &k in ks {
        indicator[k] = 1.0;
    }
    let (re, im) = plan.dft_real(&indicator);
    let sqrt_p = (p as f64).sqrt();
    let mut max_mag = 0.0f64;
    for a in 1..n {
        let mag = (re[a] * re[a] + im[a] * im[a]).sqrt();
        if mag > max_mag {
            max_mag = mag;
        }
    }
    // Direct O(|ks|) cross-check on random nonzero frequencies
    let mut max_err = 0.0f64;
    for _ in 0..crosscheck_freqs {
        let a = 1 + rng.gen_range_usize(n - 1);
        let mut d_re = 0.0f64;
        let mut d_im = 0.0f64;
        for &k in ks {
            let prod = ((a as u128) * (k as u128)) % (n as u128);
            let ang = -2.0 * PI * (prod as f64) / (n as f64);
            d_re += ang.cos();
            d_im += ang.sin();
        }
        let err = ((re[a] - d_re).powi(2) + (im[a] - d_im).powi(2)).sqrt();
        if err > max_err {
            max_err = err;
        }
    }
    let corr3 = lambda_fn.map(|lam| {
        let mut dot = 0.0f64;
        let mut norm2 = 0.0f64;
        for a in 1..n {
            let la = (((a as u128) * (lam as u128)) % (n as u128)) as usize;
            dot += re[a] * re[la] + im[a] * im[la];
            norm2 += re[a] * re[a] + im[a] * im[a];
        }
        if norm2 > 0.0 { dot / norm2 } else { 0.0 }
    });
    (max_mag / sqrt_p, corr3, max_err)
}

#[derive(Clone, Debug)]
pub struct I2CurveReading {
    pub cmax_interval: f64,
    pub cmax_null_mean: f64,
    /// Only populated for Class C (j=0) with zeta_3-stable factor base B_zeta
    pub cmax_zeta: Option<f64>,
    pub corr3_interval: Option<f64>,
    pub corr3_zeta: Option<f64>,
    pub max_dft_err: f64,
}

pub fn run_i2_charsum(
    curve: &CurveInstance,
    x_to_ks: &BTreeMap<u64, [usize; 2]>,
    null_reps: usize,
    crosscheck_freqs: usize,
    rng: &mut SplitMix64,
) -> I2CurveReading {
    let n = curve.n as usize;
    let plan = BluesteinPlan::new(n);
    let all_xs: Vec<u64> = x_to_ks.keys().copied().collect();
    let m_fb = 3 * ((all_xs.len() / 2) / 3);
    assert!(m_fb >= 6);

    // Smallest-x interval factor base B_int of size M
    let mut ks_int = Vec::with_capacity(2 * m_fb);
    for &x in all_xs.iter().take(m_fb) {
        let pair = x_to_ks[&x];
        ks_int.push(pair[0]);
        ks_int.push(pair[1]);
    }
    let (cmax_interval, corr3_interval, mut max_dft_err) = eval_charsum_stats(
        &plan,
        curve.p,
        n,
        &ks_int,
        curve.lambda_fn,
        crosscheck_freqs,
        rng,
    );

    // Matched negation-symmetric random factor-base null (null_reps replicates)
    let mut perm_xs = all_xs.clone();
    let mut null_vals = Vec::with_capacity(null_reps);
    for _ in 0..null_reps {
        rng.shuffle(&mut perm_xs);
        let mut ks_r = Vec::with_capacity(2 * m_fb);
        for &x in perm_xs.iter().take(m_fb) {
            let pair = x_to_ks[&x];
            ks_r.push(pair[0]);
            ks_r.push(pair[1]);
        }
        let (cm, _, err) = eval_charsum_stats(&plan, curve.p, n, &ks_r, None, 2, rng);
        max_dft_err = max_dft_err.max(err);
        null_vals.push(cm);
    }
    let null_mean = null_vals.iter().sum::<f64>() / (null_reps as f64);

    // Class C zeta_3-stable factor base B_zeta = union of m_fb/3 complete 3-orbits
    let (cmax_zeta, corr3_zeta) = if curve.class == CurveClass::ClassCJ0Cm {
        let mut orbits = build_zeta_orbits(curve, x_to_ks);
        rng.shuffle(&mut orbits);
        let need_orbs = m_fb / 3;
        assert!(orbits.len() >= need_orbs);
        let mut ks_z = Vec::with_capacity(2 * m_fb);
        for orb in orbits.iter().take(need_orbs) {
            for &x in orb {
                let pair = x_to_ks[&x];
                ks_z.push(pair[0]);
                ks_z.push(pair[1]);
            }
        }
        let (cm_z, c3_z, err_z) = eval_charsum_stats(
            &plan,
            curve.p,
            n,
            &ks_z,
            curve.lambda_fn,
            crosscheck_freqs,
            rng,
        );
        max_dft_err = max_dft_err.max(err_z);
        (Some(cm_z), c3_z)
    } else {
        (None, None)
    };

    I2CurveReading {
        cmax_interval,
        cmax_null_mean: null_mean,
        cmax_zeta,
        corr3_interval,
        corr3_zeta,
        max_dft_err,
    }
}

// =============================================================================
// I3: Low-Degree Polynomial Evaluation Rank with Relation-Free Multipliers
// =============================================================================

/// Exact F_p Gaussian elimination rank of an rows x cols matrix.
fn fp_matrix_rank(mut mat: Vec<Vec<u64>>, p: u64) -> usize {
    let rows = mat.len();
    if rows == 0 {
        return 0;
    }
    let cols = mat[0].len();
    let mut rank = 0usize;
    for col in 0..cols {
        let mut pivot = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                pivot = Some(r);
                break;
            }
        }
        let Some(piv_r) = pivot else {
            continue;
        };
        mat.swap(rank, piv_r);
        let inv_p = mod_inv(mat[rank][col], p).expect("nonzero pivot");
        for val in mat[rank].iter_mut().take(cols).skip(col) {
            *val = mod_mul(*val, inv_p, p);
        }
        let pivot_row = mat[rank].clone();
        for row in mat.iter_mut().take(rows).skip(rank + 1) {
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            for (val, &piv) in row
                .iter_mut()
                .zip(pivot_row.iter())
                .take(cols)
                .skip(col)
            {
                let sub_v = mod_mul(factor, piv, p);
                *val = mod_sub(*val, sub_v, p);
            }
        }
        rank += 1;
        if rank == rows {
            break;
        }
    }
    rank
}

/// Evaluate all C(d+2, 2) bivariate monomials x^r * u^s (r+s <= d) over F_p and return exact rank.
fn poly_eval_rank_deg5(pairs: &[(u64, u64)], p: u64) -> usize {
    let mut mat = Vec::with_capacity(pairs.len());
    for &(x, u) in pairs {
        let mut xpow = [1u64; 6];
        let mut upow = [1u64; 6];
        for e in 1..=5 {
            xpow[e] = mod_mul(xpow[e - 1], x, p);
            upow[e] = mod_mul(upow[e - 1], u, p);
        }
        let mut row = Vec::with_capacity(21);
        for total in 0..=5 {
            for (r, &xr) in xpow.iter().enumerate().take(total + 1) {
                let s = total - r;
                row.push(mod_mul(xr, upow[s], p));
            }
        }
        mat.push(row);
    }
    fp_matrix_rank(mat, p)
}

/// Sample R relation-free Sidon multipliers in [1, N-1]:
/// all +-m_i distinct, all pairwise sums (m_i + m_j) mod N (i <= j) distinct, and no m_l == m_i + m_j.
fn sample_sidon_multipliers(n: u64, count: usize, rng: &mut SplitMix64) -> Vec<u64> {
    let mut chosen: Vec<u64> = Vec::with_capacity(count);
    let mut used_vals: BTreeSet<u64> = BTreeSet::new();
    let mut used_sums: BTreeSet<u64> = BTreeSet::new();
    let mut attempts = 0usize;
    while chosen.len() < count {
        attempts += 1;
        if attempts > 50_000 {
            chosen.clear();
            used_vals.clear();
            used_sums.clear();
            attempts = 0;
        }
        let cand = 1 + rng.gen_range(n - 1);
        let neg = n - cand;
        if used_vals.contains(&cand) || used_vals.contains(&neg) || used_sums.contains(&cand) {
            continue;
        }
        let mut new_sums = Vec::with_capacity(chosen.len() + 1);
        let mut ok = true;
        let s_self = mod_add(cand, cand, n);
        if s_self == 0 || used_sums.contains(&s_self) || used_vals.contains(&s_self) {
            ok = false;
        } else {
            new_sums.push(s_self);
        }
        if ok {
            for &prev in &chosen {
                let s1 = mod_add(cand, prev, n);
                if s1 == 0
                    || used_sums.contains(&s1)
                    || used_vals.contains(&s1)
                    || new_sums.contains(&s1)
                {
                    ok = false;
                    break;
                }
                new_sums.push(s1);
            }
        }
        if ok {
            used_vals.insert(cand);
            used_vals.insert(neg);
            for s in new_sums {
                used_sums.insert(s);
            }
            chosen.push(cand);
        }
    }
    chosen
}

#[derive(Clone, Debug)]
pub struct I3CurveReading {
    pub natural_rank: usize,
    pub control_k2_rank: usize,
    pub control_quad_rank: usize,
    pub control_lambda_rank: Option<usize>,
}

pub fn run_i3_poly_rank(curve: &CurveInstance, rng: &mut SplitMix64) -> I3CurveReading {
    let mults = sample_sidon_multipliers(curve.n, 25, rng);
    // Avoid low-degree endomorphisms (+-1..4, +-lambda, +-lambda^2, +-2*lambda, +-2*lambda^2)
    let secret_k = loop {
        let k = 5 + rng.gen_range(curve.n - 10);
        if let Some(lam) = curve.lambda_fn {
            let lam2 = mod_mul(lam, lam, curve.n);
            let tlam = mod_add(lam, lam, curve.n);
            let tlam2 = mod_add(lam2, lam2, curve.n);
            if k == lam
                || k == curve.n - lam
                || k == lam2
                || k == curve.n - lam2
                || k == tlam
                || k == curve.n - tlam
                || k == tlam2
                || k == curve.n - tlam2
            {
                continue;
            }
        }
        break k;
    };
    let q_pt = curve.mul(curve.gen, secret_k);
    let q2_pt = curve.mul(curve.gen, 2);
    let c0 = 1 + rng.gen_range(curve.p - 1);
    let c1 = 1 + rng.gen_range(curve.p - 1);
    let c2 = 1 + rng.gen_range(curve.p - 1);

    let mut nat_pairs = Vec::with_capacity(25);
    let mut k2_pairs = Vec::with_capacity(25);
    let mut quad_pairs = Vec::with_capacity(25);
    let mut lam_pairs = Vec::with_capacity(25);
    let q_lam = curve.lambda_fn.map(|lam| curve.mul(curve.gen, lam));

    for &m in &mults {
        let EcPoint::Affine(xp, _) = curve.mul(curve.gen, m) else {
            panic!("Sidon multiple hit Infinity");
        };
        let EcPoint::Affine(xq, _) = curve.mul(q_pt, m) else {
            panic!("Sidon multiple of Q hit Infinity");
        };
        let EcPoint::Affine(x2, _) = curve.mul(q2_pt, m) else {
            panic!("Sidon multiple of [2]P hit Infinity");
        };
        nat_pairs.push((xp, xq));
        k2_pairs.push((xp, x2));
        let u_quad = mod_add(
            mod_add(c0, mod_mul(c1, xp, curve.p), curve.p),
            mod_mul(c2, mod_mul(xp, xp, curve.p), curve.p),
            curve.p,
        );
        quad_pairs.push((xp, u_quad));
        if let Some(ql) = q_lam {
            let EcPoint::Affine(xl, _) = curve.mul(ql, m) else {
                panic!("Sidon multiple of [lambda]P hit Infinity");
            };
            lam_pairs.push((xp, xl));
        }
    }

    I3CurveReading {
        natural_rank: poly_eval_rank_deg5(&nat_pairs, curve.p),
        control_k2_rank: poly_eval_rank_deg5(&k2_pairs, curve.p),
        control_quad_rank: poly_eval_rank_deg5(&quad_pairs, curve.p),
        control_lambda_rank: if lam_pairs.is_empty() {
            None
        } else {
            Some(poly_eval_rank_deg5(&lam_pairs, curve.p))
        },
    }
}

// =============================================================================
// I4: m = 2 x-Keyed Sumset / Decomposition Yield vs Matched Random Factor Base
// =============================================================================

struct SumsetEval {
    coverage: f64,
    y_self: u64,
    orbit_equivariance: Option<f64>,
}

fn eval_m2_sumset(n: usize, ks: &[usize], lambda_fn: Option<u64>) -> SumsetEval {
    let mut in_fb = vec![false; n];
    for &k in ks {
        in_fb[k] = true;
    }
    let mut conv = vec![0u32; n];
    for &k1 in ks {
        for &k2 in ks {
            let mut s = k1 + k2;
            if s >= n {
                s -= n;
            }
            conv[s] += 1;
        }
    }
    let covered = conv.iter().filter(|&&c| c > 0).count();
    let coverage = (covered as f64) / (n as f64);
    let mut y_self = 0u64;
    for &k in ks {
        y_self += conv[k] as u64;
    }
    let orbit_equivariance = lambda_fn.map(|lam| {
        let mut eq_cnt = 0usize;
        for q in 0..n {
            let lq = (((q as u128) * (lam as u128)) % (n as u128)) as usize;
            if conv[q] == conv[lq] {
                eq_cnt += 1;
            }
        }
        (eq_cnt as f64) / (n as f64)
    });
    SumsetEval {
        coverage,
        y_self,
        orbit_equivariance,
    }
}

#[derive(Clone, Debug)]
pub struct I4CurveReading {
    pub cov_x_over_rand: f64,
    pub y_self_x_over_rand: f64,
    pub orbit_equiv_x: Option<f64>,
    /// Only populated for Class C (j=0) with zeta_3-stable factor base B_zeta
    pub cov_zeta_over_rand: Option<f64>,
    pub y_self_zeta_over_rand: Option<f64>,
    pub y_self_zeta_nontrivial_over_rand: Option<f64>,
    pub orbit_equiv_zeta: Option<f64>,
}

pub fn run_i4_sumset(
    curve: &CurveInstance,
    x_to_ks: &BTreeMap<u64, [usize; 2]>,
    null_reps: usize,
    rng: &mut SplitMix64,
) -> I4CurveReading {
    let n = curve.n as usize;
    let all_xs: Vec<u64> = x_to_ks.keys().copied().collect();
    let m_orbs = ((curve.p as f64).sqrt() / 3.0).round().max(4.0) as usize;
    let m_fb = 3 * m_orbs;

    // Smallest-x interval factor base B_x
    let mut ks_x = Vec::with_capacity(2 * m_fb);
    for &x in all_xs.iter().take(m_fb) {
        let pair = x_to_ks[&x];
        ks_x.push(pair[0]);
        ks_x.push(pair[1]);
    }
    let eval_x = eval_m2_sumset(n, &ks_x, curve.lambda_fn);

    // Matched random factor base B_rand (null_reps replicates)
    let mut perm_xs = all_xs.clone();
    let mut rand_cov_acc = 0.0f64;
    let mut rand_ys_acc = 0.0f64;
    for _ in 0..null_reps {
        rng.shuffle(&mut perm_xs);
        let mut ks_r = Vec::with_capacity(2 * m_fb);
        for &x in perm_xs.iter().take(m_fb) {
            let pair = x_to_ks[&x];
            ks_r.push(pair[0]);
            ks_r.push(pair[1]);
        }
        let er = eval_m2_sumset(n, &ks_r, None);
        rand_cov_acc += er.coverage;
        rand_ys_acc += er.y_self as f64;
    }
    let rand_cov = rand_cov_acc / (null_reps as f64);
    let rand_ys = (rand_ys_acc / (null_reps as f64)).max(1.0);

    // Class C zeta_3-stable factor base B_zeta
    let (cov_z, ys_z, ys_z_nt, oeq_z) = if curve.class == CurveClass::ClassCJ0Cm {
        let mut orbits = build_zeta_orbits(curve, x_to_ks);
        rng.shuffle(&mut orbits);
        assert!(orbits.len() >= m_orbs);
        let mut ks_z = Vec::with_capacity(2 * m_fb);
        for orb in orbits.iter().take(m_orbs) {
            for &x in orb {
                let pair = x_to_ks[&x];
                ks_z.push(pair[0]);
                ks_z.push(pair[1]);
            }
        }
        let ez = eval_m2_sumset(n, &ks_z, curve.lambda_fn);
        // Each 3-orbit has 6 points {+-P, +-phi(P), +-phi^2(P)}.
        // Trivial horizontal-line ordered pairs P1 + P2 = -P3 within the same orbit:
        // For each of the 6 points P1, there are 2 choices of P2 in the same sign-orbit (phi(P1), phi^2(P1))
        // giving 6 * 2 = 12 ordered pairs per 3-orbit = 4 * m_fb total deterministic horizontal-line hits!
        let trivial_hits = (4 * m_fb) as u64;
        assert!(
            ez.y_self >= trivial_hits,
            "zeta_3 self hits must be >= 4*M"
        );
        let nontrivial_hits = ez.y_self - trivial_hits;
        (
            Some(ez.coverage / rand_cov),
            Some((ez.y_self as f64) / rand_ys),
            Some((nontrivial_hits as f64) / rand_ys),
            ez.orbit_equivariance,
        )
    } else {
        (None, None, None, None)
    };

    I4CurveReading {
        cov_x_over_rand: eval_x.coverage / rand_cov,
        y_self_x_over_rand: (eval_x.y_self as f64) / rand_ys,
        orbit_equiv_x: eval_x.orbit_equivariance,
        cov_zeta_over_rand: cov_z,
        y_self_zeta_over_rand: ys_z,
        y_self_zeta_nontrivial_over_rand: ys_z_nt,
        orbit_equiv_zeta: oeq_z,
    }
}
