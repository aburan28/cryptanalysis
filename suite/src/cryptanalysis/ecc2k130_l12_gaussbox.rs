//! Direct Gauss-sum evaluation of Section 7 phase boxes via axis peeling.
//!
//! For a [`QuadraticPhase`] `Q(z) = c0 + v·z + z^t F z` over the integer box
//! `Π_k [low_k, low_k + b_k)` and modulus `m`, the box sum
//!
//! ```text
//! S = Σ_{z ∈ box} exp(2πi·Q(z) / m)
//! ```
//!
//! is evaluated without enumerating all box points and without the Section 7
//! smoothing-plan Cartesian product (which is `~2.6e16` plans on the real
//! `N = 1` phase, see the problem record `ecc2k130-l12-real-prefix-height-barrier`).
//!
//! # Method
//!
//! The largest axis `k` (length `N`) is *peeled* analytically.  Writing
//! `z_k = low_k + n` with `n ∈ [0, N)`, the phase separates as
//!
//! ```text
//! Q = A·n² + B(z)·n + C(z),   A = F[k][k],
//! ```
//!
//! so the inner sum over `n` is an incomplete quadratic Gauss sum
//!
//! ```text
//! Σ_{n<N} exp(2πi(A·n² + B·n) / m) = q·T[B] + Ψ[B],
//! ```
//!
//! where `q = N / m`, `r = N % m` and
//!
//! ```text
//! T[B] = Σ_{n<m}   exp(2πi(A·n² + B·n) / m)   (full-period table)
//! Ψ[B] = Σ_{n<r}   exp(2πi(A·n² + B·n) / m)   (incomplete table)
//! ```
//!
//! Both tables are computed once per phase by a Bluestein chirp-z transform
//! (radix-2 FFT) in `O(m log m)`.  The remaining axes are then enumerated
//! directly when their product is at most `max_small_volume`; each point
//! contributes `exp(2πi·C(z)/m)·(q·T[B(z)] + Ψ[B(z)])` in `O(1)`.
//!
//! When the total box volume is at most `max_small_volume`, the sum is
//! computed by direct enumeration instead (no peeling).
//!
//! All phase coefficients are reduced modulo `m` first (the exponent is
//! periodic), so all intermediate arithmetic fits in `i128` for the volume
//! budgets used here.  Angles are computed in `f64`; the modulus must be at
//! most `2^53` for exact angle arithmetic (the real CRT path uses
//! `m = 2(ell-1) ~ 7e4`).

use super::ecc2k130_l12_phase::{BoxAxis, QuadraticPhase};

/// f64 machine epsilon.
const F64_EPS: f64 = 2.220446049250313e-16;

/// Overflow-insurance bound for the unreduced incremental gradient `m_vec`.
const M_REDUCE_BOUND: u128 = (i128::MAX >> 1) as u128;

/// Default cap on the enumerated (non-peeled) box volume.
pub const GAUSSBOX_DEFAULT_MAX_SMALL_VOLUME: u64 = 4_000_000;

/// Complex pair with the operations used here.
#[derive(Clone, Copy, Debug)]
struct Cx {
    re: f64,
    im: f64,
}

impl Cx {
    fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    fn mul(self, o: Self) -> Self {
        Cx::new(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )
    }
    fn add(self, o: Self) -> Self {
        Cx::new(self.re + o.re, self.im + o.im)
    }
    fn scale(self, s: f64) -> Self {
        Cx::new(self.re * s, self.im * s)
    }
    fn exp(angle: f64) -> Self {
        Cx::new(angle.cos(), angle.sin())
    }
    fn abs(self) -> f64 {
        (self.re * self.re + self.im * self.im).sqrt()
    }
}

/// In-place radix-2 Cooley-Tukey FFT.  `sign = -1.0` computes the forward
/// DFT `Σ x[j] e^{-2πi jk/n}`, `sign = +1.0` the unnormalized inverse.
fn fft_inplace(buf: &mut [Cx], sign: f64) {
    let n = buf.len();
    debug_assert!(n.is_power_of_two());
    // Bit-reversal permutation (standard XOR form; terminates because the
    // mask halves to 0 and `j & 0 == 0` ends the inner loop).
    let mut j = 0usize;
    for i in 1..n {
        let mut mask = n >> 1;
        while j & mask != 0 {
            j ^= mask;
            mask >>= 1;
        }
        j ^= mask;
        if i < j {
            buf.swap(i, j);
        }
    }
    let mut len = 2usize;
    while len <= n {
        let ang = sign * 2.0 * std::f64::consts::PI / (len as f64);
        let wlen = Cx::exp(ang);
        let half = len / 2;
        let mut i = 0usize;
        while i < n {
            let mut w = Cx::new(1.0, 0.0);
            for kk in 0..half {
                let u = buf[i + kk];
                let v = buf[i + kk + half].mul(w);
                buf[i + kk] = Cx::new(u.re + v.re, u.im + v.im);
                buf[i + kk + half] = Cx::new(u.re - v.re, u.im - v.im);
                w = w.mul(wlen);
            }
            i += len;
        }
        len <<= 1;
    }
}

/// Chirp value `α[x] = exp(πi·x²/m)` for an integer `x` (depends on `x² mod 2m`).
fn chirp_alpha(x: usize, m: usize) -> Cx {
    let two_m = 2 * m;
    let xs = (x as u128 * x as u128) % (two_m as u128);
    let angle = std::f64::consts::PI * (xs as f64) / (m as f64);
    Cx::exp(angle)
}

/// Compute the table `T[B] = Σ_{n=0}^{m-1} c[n]·exp(+2πi·B·n/m)` for all
/// `B ∈ [0, m)` via a Bluestein chirp-z transform.
///
/// Identity: `exp(2πiBn/m) = α[B]·α[n]·conj(α[B-n])` with
/// `α[x] = exp(πix²/m)`, so `T = α ⊙ (g ⊛ β)` where `g[n] = c[n]·α[n]` and
/// `β[k] = conj(α[k])` placed on the cyclic group `Z_L`, `L ≥ 2m-1`.
fn dft_table_positive(c: &[Cx], m: usize) -> Vec<Cx> {
    if m == 1 {
        return vec![c[0]];
    }
    let l = (2 * m - 1).next_power_of_two();
    let mut g = vec![Cx::new(0.0, 0.0); l];
    let mut beta = vec![Cx::new(0.0, 0.0); l];
    for n in 0..m {
        g[n] = c[n].mul(chirp_alpha(n, m));
    }
    beta[0] = Cx::new(1.0, 0.0);
    for k in 1..m {
        let bk = chirp_alpha(k, m);
        let conj = Cx::new(bk.re, -bk.im);
        beta[k] = conj;
        beta[l - k] = conj;
    }
    fft_inplace(&mut g, -1.0);
    fft_inplace(&mut beta, -1.0);
    let mut prod: Vec<Cx> = Vec::with_capacity(l);
    for i in 0..l {
        prod.push(g[i].mul(beta[i]));
    }
    fft_inplace(&mut prod, 1.0);
    let inv_l = 1.0 / (l as f64);
    let mut out: Vec<Cx> = Vec::with_capacity(m);
    for b in 0..m {
        let a_b = chirp_alpha(b, m);
        out.push(prod[b].scale(inv_l).mul(a_b));
    }
    out
}

/// Conservative absolute error bound for one entry of a Bluestein DFT table
/// of length `m` (radix-2 FFT of size `l = (2m-1).next_power_of_two()`).
fn table_error_bound(m: usize) -> f64 {
    let l = (2 * m - 1).next_power_of_two() as f64;
    32.0 * F64_EPS * l * l.log2() + 16.0 * F64_EPS * (m as f64)
}

/// Build the full-period and incomplete Gauss tables for one phase axis.
///
/// Returns `(full, psi, tbl_err)` where `full[B] = Σ_{n<m} exp(2πi(A n²+Bn)/m)`
/// (all zeros if `!want_full`), `psi[B] = Σ_{n<r} exp(2πi(A n²+Bn)/m)`, and
/// `tbl_err` is the conservative per-entry absolute error bound.
fn build_gauss_tables(a: i128, m: u64, want_full: bool, r: usize) -> Result<(Vec<Cx>, Vec<Cx>, f64), String> {
    if m == 0 {
        return Err("zero phase modulus".into());
    }
    if (m as i128) > (1i128 << 53) {
        return Err("modulus too large for f64 angle arithmetic".into());
    }
    let mi = m as i128;
    let aa = a.rem_euclid(mi) as u128;
    let m128 = mi as u128;
    // c[n] = exp(2πi·(A·n² mod m)/m)
    let mut c_full: Vec<Cx> = Vec::with_capacity(m as usize);
    for n in 0..m as usize {
        let nsq = (n as u128 * n as u128) % m128;
        let num = (aa * nsq) % m128;
        let angle = 2.0 * std::f64::consts::PI * (num as f64) / (m as f64);
        c_full.push(Cx::exp(angle));
    }
    let mut c_trunc: Vec<Cx> = Vec::with_capacity(m as usize);
    for n in 0..m as usize {
        if n < r {
            c_trunc.push(c_full[n]);
        } else {
            c_trunc.push(Cx::new(0.0, 0.0));
        }
    }
    let psi = dft_table_positive(&c_trunc, m as usize);
    let full = if want_full {
        dft_table_positive(&c_full, m as usize)
    } else {
        vec![Cx::new(0.0, 0.0); m as usize]
    };
    Ok((full, psi, table_error_bound(m as usize)))
}

/// Direct enumeration of the box sum (exact ground truth for small boxes).
/// Coefficients must already be reduced modulo `m`.
fn gauss_box_sum_direct_reduced(
    f: &[Vec<i128>],
    v: &[i128],
    c0: i128,
    axes: &[BoxAxis],
    m: u64,
) -> Result<(f64, f64, f64), String> {
    let mi = m as i128;
    let dim = axes.len();
    if dim == 0 {
        let p = c0.rem_euclid(mi);
        let angle = 2.0 * std::f64::consts::PI * (p as f64) / (m as f64);
        return Ok((angle.cos(), angle.sin(), 0.0));
    }
    let mut idx = vec![0usize; dim];
    let mut re = 0.0f64;
    let mut im = 0.0f64;
    let mut err = 0.0f64;
    let mut n_points = 0u64;
    loop {
        let mut q = c0;
        for i in 0..dim {
            let zi = (axes[i].low + idx[i] as i64) as i128;
            q += v[i] * zi;
            for j in 0..dim {
                let zj = (axes[j].low + idx[j] as i64) as i128;
                q += f[i][j] * zi * zj;
            }
        }
        let p = q.rem_euclid(mi);
        let angle = 2.0 * std::f64::consts::PI * (p as f64) / (m as f64);
        re += angle.cos();
        im += angle.sin();
        err += 4.0 * F64_EPS;
        n_points += 1;
        // advance odometer: increment the last axis, carrying on overflow.
        // `overflow` stays true only when every axis wrapped (box exhausted).
        let mut overflow = true;
        for t in (0..dim).rev() {
            idx[t] += 1;
            if idx[t] < axes[t].len as usize {
                overflow = false;
                break;
            }
            idx[t] = 0;
        }
        if overflow {
            break;
        }
    }
    let _ = n_points;
    Ok((re, im, err))
}

/// Evaluate the box sum `Σ_{z ∈ box} exp(2πi·Q(z)/m)` of a [`QuadraticPhase`],
/// returning `(re, im, err)` with a conservative absolute error bound.
///
/// Uses axis peeling when the box is too large for direct enumeration (see
/// the module documentation).  Falls back to direct enumeration when the
/// total volume is at most `max_small_volume`.
pub fn gauss_box_sum_via_peeling(
    phase: &QuadraticPhase,
    max_small_volume: u64,
) -> Result<(f64, f64, f64), String> {
    let dim = phase.dim;
    let m = phase.modulus;
    if m == 0 {
        return Err("zero phase modulus".into());
    }
    if (m as i128) > (1i128 << 53) {
        return Err("modulus too large for f64 angle arithmetic".into());
    }
    let mi = m as i128;

    // Reduce coefficients modulo m (the exponent is periodic in each coefficient).
    let f_red: Vec<Vec<i128>> = phase
        .f
        .iter()
        .map(|row| row.iter().map(|&x| (x as i128).rem_euclid(mi)).collect())
        .collect();
    let v_red: Vec<i128> = phase.v.iter().map(|&x| (x as i128).rem_euclid(mi)).collect();
    let c0_red = (phase.c0 as i128).rem_euclid(mi);

    // Total box volume (saturating; only compared against the budget).
    let mut vol: u128 = 1;
    for ax in &phase.box_axes {
        vol = vol.saturating_mul(ax.len as u128);
    }

    if dim == 0 {
        let p = c0_red;
        let angle = 2.0 * std::f64::consts::PI * (p as f64) / (m as f64);
        return Ok((angle.cos(), angle.sin(), 0.0));
    }

    if vol <= max_small_volume as u128 {
        return gauss_box_sum_direct_reduced(&f_red, &v_red, c0_red, &phase.box_axes, m);
    }

    // Peel the largest axis.
    let mut k = 0usize;
    for i in 1..dim {
        if phase.box_axes[i].len > phase.box_axes[k].len {
            k = i;
        }
    }
    let n_k = phase.box_axes[k].len;
    let low_k = phase.box_axes[k].low;
    if n_k == 0 {
        // Empty box: no points.
        return Ok((0.0, 0.0, 0.0));
    }
    let small_vol = vol / (n_k as u128);
    if small_vol > max_small_volume as u128 {
        return Err(format!(
            "axis peeling requires remaining box volume {small_vol} <= {max_small_volume}"
        ));
    }

    let a_coeff = f_red[k][k];
    let n_i = n_k as i128;
    let q = n_i / mi;
    let r = (n_i % mi) as usize;
    let want_full = q > 0;

    let (t_tab, psi_tab, tbl_err) = build_gauss_tables(a_coeff, m, want_full, r)?;
    let q_f = q as f64;

    // Small-axis data.
    let small_idx: Vec<usize> = (0..dim).filter(|&i| i != k).collect();
    let ds = small_idx.len();
    let lens: Vec<u64> = small_idx.iter().map(|&i| phase.box_axes[i].len).collect();
    let lows: Vec<i64> = small_idx.iter().map(|&i| phase.box_axes[i].low).collect();
    // Cross coefficients W[j] = F[k][j] + F[j][k] for j != k (reduced).
    let mut w_cross: Vec<i128> = Vec::with_capacity(ds);
    for &j in &small_idx {
        w_cross.push((f_red[k][j] + f_red[j][k]).rem_euclid(mi));
    }
    // Constant part of C: c0 + v[k]*low_k + F[k][k]*low_k^2.
    let const_c = (c0_red + v_red[k] * (low_k as i128) + a_coeff * ((low_k as i128) * (low_k as i128)))
        .rem_euclid(mi);
    let two_fkk_low = (2 * a_coeff * (low_k as i128)).rem_euclid(mi);
    let v_k = v_red[k];

    // Incremental-update data (computed once per phase).  Over the small
    // axes, C(z) = const_c + Σ_s L[s]·a_s + Σ_{s,t} F[s][t]·a_s·a_t and
    // B(z) = B_const + Σ_s W[s]·a_s.  Both are maintained modulo m and, as
    // the odometer advances, updated in O(ds) per changed axis instead of
    // re-evaluating the full O(ds²) quadratic form at every point.  The
    // update is exact integer arithmetic modulo m, so no roundoff accumulates
    // in C or B across the enumeration.
    let mut f_sm: Vec<Vec<i128>> = vec![vec![0i128; ds]; ds];
    for s in 0..ds {
        for t in 0..ds {
            f_sm[s][t] = f_red[small_idx[s]][small_idx[t]].rem_euclid(mi);
        }
    }
    // G[s][t] = (F[s][t] + F[t][s]) mod m: the symmetrized coupling driving
    // the incremental M update.  Precomputed once per phase so the inner loop
    // carries no division for it.
    let mut g_coupling: Vec<Vec<i128>> = vec![vec![0i128; ds]; ds];
    for s in 0..ds {
        for t in 0..ds {
            g_coupling[s][t] = (f_sm[s][t] + f_sm[t][s]).rem_euclid(mi);
        }
    }
    // L[s] = v[small_idx[s]] + low_k·W[s]  (linear part of C in a_s).
    let mut l_lin: Vec<i128> = vec![0i128; ds];
    for s in 0..ds {
        l_lin[s] = (v_red[small_idx[s]] + (low_k as i128) * w_cross[s]).rem_euclid(mi);
    }
    let b_const = (two_fkk_low + v_k).rem_euclid(mi);
    // M[t] = Σ_s (F[t][s] + F[s][t])·a_s: the symmetrized gradient of the
    // quadratic form, used by the incremental C update below.
    let mut a: Vec<i128> = lows.iter().map(|&l| l as i128).collect();
    let mut m_vec: Vec<i128> = vec![0i128; ds];
    for t in 0..ds {
        let mut acc = 0i128;
        for s in 0..ds {
            acc += g_coupling[t][s] * a[s];
        }
        m_vec[t] = acc.rem_euclid(mi);
    }
    let mut cq = const_c;
    for s in 0..ds {
        cq += l_lin[s] * a[s];
        for t in 0..ds {
            cq += f_sm[s][t] * a[s] * a[t];
        }
    }
    cq = cq.rem_euclid(mi);
    let mut b_val = b_const;
    for s in 0..ds {
        b_val += w_cross[s] * a[s];
    }
    b_val = b_val.rem_euclid(mi);

    // Odometer over the small axes.
    let mut idx = vec![0usize; ds];
    let mut re = 0.0f64;
    let mut im = 0.0f64;
    let mut err = 0.0f64;
    let mut abs_sum = 0.0f64;
    let mut n_points = 0u64;
    loop {
        // Process the current point from the running (cq, b_val).
        let inner = t_tab[b_val as usize].scale(q_f).add(psi_tab[b_val as usize]);
        let angle = 2.0 * std::f64::consts::PI * (cq as f64) / (m as f64);
        let term = Cx::exp(angle).mul(inner);
        let mag = term.abs();
        abs_sum += mag;
        err += q_f * tbl_err + tbl_err + 4.0 * F64_EPS * mag + F64_EPS;
        re += term.re;
        im += term.im;
        n_points += 1;

        // advance odometer: increment the last small axis, carrying on
        // overflow.  `overflow` stays true only when every axis wrapped.
        let mut overflow = true;
        for t in (0..ds).rev() {
            idx[t] += 1;
            if idx[t] < lens[t] as usize {
                overflow = false;
                break;
            }
            idx[t] = 0;
        }
        if overflow {
            break;
        }

        // Incremental update of (cq, b_val, m_vec) for each axis that changed.
        // Sequential single-axis updates compose to the exact simultaneous
        // delta (the cross terms between changed axes are picked up by the
        // running M), so processing the changed axes in any order is correct.
        for s in 0..ds {
            let new_a = (lows[s] + idx[s] as i64) as i128;
            if new_a == a[s] {
                continue;
            }
            let d = new_a - a[s];
            // ΔC = d·(L[s] + M[s]) + F[s][s]·d²  (M[s] before this update).
            let lm = (l_lin[s] + m_vec[s]).rem_euclid(mi);
            let delta = d * lm + f_sm[s][s] * d * d;
            cq = (cq + delta).rem_euclid(mi);
            // M[t] += G[t][s]·d for every t (G precomputed; no division).
            // m_vec is left unreduced — the ΔC formula below only consumes it
            // modulo m — and kept bounded by the threshold check below.
            for t in 0..ds {
                m_vec[t] += g_coupling[t][s] * d;
            }
            // B += W[s]·d.
            b_val = (b_val + w_cross[s] * d).rem_euclid(mi);
            a[s] = new_a;
        }
        // Keep m_vec bounded: the ΔC formula only needs it modulo m, so reduce
        // the rare entry that has drifted far from [0, m).  For the volume
        // budgets used this never triggers; it is pure overflow insurance.
        for t in 0..ds {
            if m_vec[t].unsigned_abs() > M_REDUCE_BOUND {
                m_vec[t] = m_vec[t].rem_euclid(mi);
            }
        }
    }
    let _ = (abs_sum, n_points);
    Ok((re, im, err))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic LCG for reproducible pseudo-random phases.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self, bound: i128) -> i128 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (((self.0 >> 33) as i128) % bound).rem_euclid(bound)
        }
    }

    fn build_phase(
        m: u64,
        f: Vec<Vec<i64>>,
        v: Vec<i64>,
        c0: i64,
        lows: Vec<i64>,
        lens: Vec<u64>,
    ) -> QuadraticPhase {
        let dim = lens.len();
        let box_axes: Vec<BoxAxis> = lows
            .into_iter()
            .zip(lens.into_iter())
            .map(|(low, len)| BoxAxis { low, len })
            .collect();
        QuadraticPhase::new(dim, m, f, v, c0, box_axes).unwrap()
    }

    /// Exact reference: enumerate the box directly (used only for small boxes).
    fn direct_sum(phase: &QuadraticPhase) -> (f64, f64) {
        let m = phase.modulus;
        let mi = m as i128;
        let dim = phase.dim;
        let mut idx = vec![0usize; dim];
        let mut re = 0.0;
        let mut im = 0.0;
        loop {
            let z: Vec<i64> = idx
                .iter()
                .zip(phase.box_axes.iter())
                .map(|(&i, ax)| ax.low + i as i64)
                .collect();
            let q = phase.phase_numerator(&z);
            let p = q.rem_euclid(mi);
            let angle = 2.0 * std::f64::consts::PI * (p as f64) / (m as f64);
            re += angle.cos();
            im += angle.sin();
            let mut overflow = true;
            for t in (0..dim).rev() {
                idx[t] += 1;
                if idx[t] < phase.box_axes[t].len as usize {
                    overflow = false;
                    break;
                }
                idx[t] = 0;
            }
            if overflow {
                break;
            }
        }
        (re, im)
    }

    /// Geometric-series closed form for `Σ_{n=n0}^{n1} exp(2πi·θ·n)` (exact
    /// reference for the linear-only case `A = 0`).
    fn geo_sum(theta: f64, n0: i64, n1: i64, m: u64) -> (f64, f64) {
        // θ = v/m reduced; sum over n of exp(2πi θ n).
        let t = (theta * (m as f64)).rem_euclid(m as f64) / (m as f64);
        let count = (n1 - n0 + 1) as f64;
        let mid = (n0 + n1) as f64 / 2.0;
        let phase = 2.0 * std::f64::consts::PI * t * mid;
        let denom_sin = (std::f64::consts::PI * t).sin();
        let (amp, ang) = if denom_sin.abs() < 1e-14 {
            (count, 0.0)
        } else {
            let num = (std::f64::consts::PI * t * count).sin();
            (num / denom_sin, 0.0)
        };
        let _ = ang;
        let c = Cx::exp(phase);
        let s = c.scale(amp);
        (s.re, s.im)
    }

    #[test]
    fn gauss_box_peeling_matches_direct_enumeration_across_shapes() {
        // Shapes cover q = 0 (N < m), q >= 1 with r = 0 and r > 0, A in
        // {0, 1, m-1, m/2, random}, nonzero off-diagonal coupling, nonzero
        // lows, and dim 1..3.
        let cases: Vec<(u64, Vec<u64>)> = vec![
            (7, vec![3, 5]),          // q = 0 for the peeled axis
            (7, vec![2, 7]),          // q = 1, r = 0
            (7, vec![2, 9]),          // q = 1, r = 2
            (11, vec![5, 13]),        // q = 1, r = 2
            (7, vec![1, 100]),        // q = 14, r = 2
            (7, vec![1, 49]),         // q = 7, r = 0
            (5, vec![13, 3, 2]),      // dim 3
            (13, vec![2, 40]),        // q = 3, r = 1
        ];
        let mut rng = Lcg(0xEC12030);
        for (ci, &(m, ref lens)) in cases.iter().enumerate() {
            for trial in 0..4 {
                let dim = lens.len();
                // Random coefficients, with the peel-axis diagonal forced to
                // interesting values on some trials.
                let peel = lens.iter().enumerate().max_by_key(|&(_, &l)| l).unwrap().0;
                let mut f: Vec<Vec<i64>> = vec![vec![0; dim]; dim];
                for i in 0..dim {
                    for j in 0..dim {
                        f[i][j] = rng.next(m as i128) as i64;
                    }
                }
                let diag = match trial {
                    0 => 0,
                    1 => 1,
                    2 => (m - 1) as i64,
                    _ => rng.next(m as i128) as i64,
                };
                for i in 0..dim {
                    f[peel][i] = if i == peel { diag } else { f[peel][i] };
                }
                let v: Vec<i64> = (0..dim).map(|_| rng.next(m as i128) as i64).collect();
                let c0 = rng.next(m as i128) as i64;
                let lows: Vec<i64> = (0..dim).map(|_| rng.next(3) as i64).collect();
                let phase = build_phase(m, f, v, c0, lows.clone(), lens.clone());
                let (exp_re, exp_im) = direct_sum(&phase);
                // Force the peel path: budget = remaining box volume after
                // peeling the largest axis, which is >= small_vol (accepted)
                // and < total volume (so the direct path is skipped).
                let total_vol: u64 = lens.iter().product();
                let max_len = *lens.iter().max().unwrap();
                let peel_budget = total_vol / max_len;
                let (re, im, err) =
                    gauss_box_sum_via_peeling(&phase, peel_budget).expect("peel eval");
                let scale = 1.0 + exp_re.abs() + exp_im.abs();
                assert!(
                    (re - exp_re).abs() <= 1e-9 * scale && (im - exp_im).abs() <= 1e-9 * scale,
                    "case {ci} trial {trial} m={m} lens={lens:?} peel={peel}: \
                     peel ({re}, {im}) vs direct ({exp_re}, {exp_im})"
                );
                // The direct path must also match for the same phase.
                let (re2, im2, err2) =
                    gauss_box_sum_via_peeling(&phase, u64::MAX).expect("direct eval");
                assert!(
                    (re2 - exp_re).abs() <= 1e-9 * scale && (im2 - exp_im).abs() <= 1e-9 * scale,
                    "case {ci} trial {trial}: direct ({re2}, {im2}) vs ({exp_re}, {exp_im})"
                );
                let _ = err + err2;
            }
        }
    }

    #[test]
    fn gauss_box_peeling_linear_only_matches_geometric_product() {
        // f = 0 (purely linear phase): the box sum factorizes into per-axis
        // geometric series.  This exercises the A = 0 table path.
        let m = 17u64;
        let lens: Vec<u64> = vec![4, 9, 3];
        let lows: Vec<i64> = vec![0, 0, 1];
        let v: Vec<i64> = vec![3, 5, 11];
        let c0 = 4i64;
        let f: Vec<Vec<i64>> = vec![vec![0; 3]; 3];
        let phase = build_phase(m, f, v.clone(), c0, lows.clone(), lens.clone());
        let mut acc = Cx::new(1.0, 0.0);
        let two_pi = 2.0 * std::f64::consts::PI;
        for (k, (&vk, &len)) in v.iter().zip(lens.iter()).enumerate() {
            let theta = (vk as f64) / (m as f64);
            let (gr, gi) = geo_sum(theta, lows[k], lows[k] + len as i64 - 1, m);
            let _ = (two_pi, gr, gi);
            let s = Cx::new(gr, gi);
            acc = acc.mul(s);
        }
        let e = Cx::exp(two_pi * (c0 as f64) / (m as f64));
        let expected = e.mul(acc);
        // Budget = remaining volume after peeling the largest axis (9), which
        // forces the peel path.
        let total_vol: u64 = lens.iter().product();
        let max_len = *lens.iter().max().unwrap();
        let peel_budget = total_vol / max_len;
        let (re, im, _err) = gauss_box_sum_via_peeling(&phase, peel_budget).expect("peel eval");
        let scale = 1.0 + expected.re.abs() + expected.im.abs();
        assert!(
            (re - expected.re).abs() <= 1e-9 * scale && (im - expected.im).abs() <= 1e-9 * scale,
            "linear-only peel ({re}, {im}) vs geometric ({}, {})",
            expected.re,
            expected.im
        );
    }

    #[test]
    fn gauss_box_peeling_zero_phase_matches_volume() {
        // Q ≡ 0 (the u = 0 phase of the CRT path): S = box volume.
        let m = 203u64;
        let lens: Vec<u64> = vec![2, 3, 1000, 5000];
        let f: Vec<Vec<i64>> = vec![vec![0; 4]; 4];
        let v: Vec<i64> = vec![0; 4];
        let phase = build_phase(m, f, v, 0, vec![0; 4], lens.clone());
        let volume: f64 = lens.iter().map(|&l| l as f64).product();
        // Budget = remaining volume after peeling the largest axis (5000),
        // which forces the peel path.
        let total_vol: u64 = lens.iter().product();
        let max_len = *lens.iter().max().unwrap();
        let peel_budget = total_vol / max_len;
        let (re, im, err) = gauss_box_sum_via_peeling(&phase, peel_budget).expect("peel eval");
        assert!((re - volume).abs() <= 1e-6 * volume, "zero phase peel re={re} volume={volume}");
        assert!(im.abs() <= 1e-6 * volume, "zero phase peel im={im}");
        assert!(err < 1.0, "zero phase err bound too big: {err}");
    }

    #[test]
    fn bluestein_dft_table_matches_naive_dft() {
        // Independent check of the table primitive on a small modulus.
        let m = 9usize;
        let mut rng = Lcg(0x9e5);
        let c: Vec<Cx> = (0..m)
            .map(|_| Cx::new(rng.next(1000) as f64 / 100.0 - 5.0, rng.next(1000) as f64 / 100.0 - 5.0))
            .collect();
        let tab = dft_table_positive(&c, m);
        let mi = m as f64;
        for b in 0..m {
            let mut er = 0.0;
            let mut ei = 0.0;
            for n in 0..m {
                let angle = 2.0 * std::f64::consts::PI * (b as f64) * (n as f64) / mi;
                let w = Cx::exp(angle);
                let t = c[n].mul(w);
                er += t.re;
                ei += t.im;
            }
            let scale = 1.0 + er.abs() + ei.abs();
            assert!(
                (tab[b].re - er).abs() <= 1e-8 * scale && (tab[b].im - ei).abs() <= 1e-8 * scale,
                "dft table b={b}: got ({}, {}) naive ({}, {})",
                tab[b].re,
                tab[b].im,
                er,
                ei
            );
        }
    }

    #[test]
    fn bluestein_dft_table_constant_and_step_inputs() {
        // Isolate the zero-phase failure: constant c[n]=1 must give T[0]=m and
        // T[B!=0]=0; a step c[n]=1 for n<r must give the truncated sum.
        for &m in &[9usize, 17, 203] {
            let c_one: Vec<Cx> = (0..m).map(|_| Cx::new(1.0, 0.0)).collect();
            let tab = dft_table_positive(&c_one, m);
            let mf = m as f64;
            assert!(
                (tab[0].re - mf).abs() <= 1e-6 * mf && tab[0].im.abs() <= 1e-6 * mf,
                "constant c m={m}: T[0] = ({}, {}) want ({m}, 0)",
                tab[0].re,
                tab[0].im
            );
            for b in 1..m {
                assert!(
                    tab[b].re.abs() <= 1e-6 * mf && tab[b].im.abs() <= 1e-6 * mf,
                    "constant c m={m}: T[{b}] = ({}, {}) want (0, 0)",
                    tab[b].re,
                    tab[b].im
                );
            }
            // Step input: c[n] = 1 for n < r, 0 otherwise.
            let r = m / 2;
            let c_step: Vec<Cx> = (0..m)
                .map(|n| if n < r { Cx::new(1.0, 0.0) } else { Cx::new(0.0, 0.0) })
                .collect();
            let tab2 = dft_table_positive(&c_step, m);
            for b in 0..m {
                let mut er = 0.0;
                let mut ei = 0.0;
                for n in 0..r {
                    let angle = 2.0 * std::f64::consts::PI * (b as f64) * (n as f64) / mf;
                    er += angle.cos();
                    ei += angle.sin();
                }
                let scale = 1.0 + er.abs() + ei.abs();
                assert!(
                    (tab2[b].re - er).abs() <= 1e-6 * scale && (tab2[b].im - ei).abs() <= 1e-6 * scale,
                    "step c m={m} b={b}: got ({}, {}) want ({}, {})",
                    tab2[b].re,
                    tab2[b].im,
                    er,
                    ei
                );
            }
        }
    }
}
