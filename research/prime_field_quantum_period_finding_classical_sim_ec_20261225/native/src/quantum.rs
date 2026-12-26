//! Complex arithmetic, exact Simon H^{\otimes n}, exact 2D Shor QFT_{N x N},
//! Jacobi symmetric eigensolver for dense Gram matrix M^T M, ROC AUC, and Miller-Madow MI_bc.

use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, Default)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    pub const ZERO: Self = Self { re: 0.0, im: 0.0 };

    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    pub fn exp_i(theta: f64) -> Self {
        Self {
            re: theta.cos(),
            im: theta.sin(),
        }
    }

    pub fn add(self, o: Self) -> Self {
        Self {
            re: self.re + o.re,
            im: self.im + o.im,
        }
    }

    pub fn sub(self, o: Self) -> Self {
        Self {
            re: self.re - o.re,
            im: self.im - o.im,
        }
    }

    pub fn mul(self, o: Self) -> Self {
        Self {
            re: self.re * o.re - self.im * o.im,
            im: self.re * o.im + self.im * o.re,
        }
    }

    pub fn scale(self, s: f64) -> Self {
        Self {
            re: self.re * s,
            im: self.im * s,
        }
    }

    pub fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }

    pub fn norm_sq(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
}

/// Exact in-place n-qubit Hadamard transform H^{\otimes n} on a 2^n complex state vector.
pub fn apply_hadamard_n(state: &mut [Complex], n: usize) {
    assert_eq!(state.len(), 1usize << n);
    let inv_sqrt2 = std::f64::consts::FRAC_1_SQRT_2;
    for bit in 0..n {
        let step = 1usize << bit;
        let stride = step << 1;
        let mut base = 0usize;
        while base < state.len() {
            for offset in 0..step {
                let i = base + offset;
                let j = i + step;
                let u = state[i];
                let v = state[j];
                state[i] = u.add(v).scale(inv_sqrt2);
                state[j] = u.sub(v).scale(inv_sqrt2);
            }
            base += stride;
        }
    }
}

/// Exact GF(2) incremental Gaussian elimination basis for n-bit vectors.
#[derive(Clone, Debug)]
pub struct Gf2Basis {
    n: usize,
    pivots: Vec<u32>,
    rank: usize,
}

impl Gf2Basis {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            pivots: vec![0u32; n],
            rank: 0,
        }
    }

    pub fn rank(&self) -> usize {
        self.rank
    }

    pub fn insert(&mut self, mut v: u32) -> bool {
        for bit in (0..self.n).rev() {
            if (v >> bit) & 1 == 1 {
                if self.pivots[bit] == 0 {
                    self.pivots[bit] = v;
                    self.rank += 1;
                    return true;
                }
                v ^= self.pivots[bit];
            }
        }
        false
    }

    /// When rank == n - 1, solve for the unique nonzero vector s orthogonal to all rows.
    pub fn solve_unique_nonzero_kernel(&self) -> Option<u32> {
        if self.rank + 1 != self.n {
            return None;
        }
        let free_bit = (0..self.n).find(|&b| self.pivots[b] == 0)?;
        let mut s = 1u32 << free_bit;
        // Back-substitute upward from bit 0 to n-1.
        // Because pivot[b] has highest set bit b, any bit < b in pivot[b] is already determined.
        for bit in 0..self.n {
            let row = self.pivots[bit];
            if row != 0 {
                let lower = row & !(1u32 << bit);
                let parity = (lower & s).count_ones() & 1;
                if parity == 1 {
                    s |= 1u32 << bit;
                }
            }
        }
        Some(s)
    }
}

/// Exact separable 2D Quantum Fourier Transform QFT_N \otimes QFT_N^\dagger:
///   amp[u * N + v] = (1/N) sum_{a,b} psi[a * N + b] * exp(2 pi i (v*a - u*b) / N)
/// Returns `(amp_vec, complex_mul_ops)`.
pub fn apply_shor_2d_qft(psi: &[Complex], n: usize) -> (Vec<Complex>, u64) {
    assert_eq!(psi.len(), n * n);
    let nf = n as f64;
    let inv_sqrt_n = 1.0 / nf.sqrt();
    let two_pi_over_n = 2.0 * PI / nf;

    // Precompute roots of unity exp(+2 pi i t / N) and exp(-2 pi i t / N) for t in 0..N.
    let mut omega_pos = Vec::with_capacity(n);
    let mut omega_neg = Vec::with_capacity(n);
    for t in 0..n {
        let th = two_pi_over_n * (t as f64);
        omega_pos.push(Complex::exp_i(th));
        omega_neg.push(Complex::exp_i(-th));
    }

    let mut complex_muls = 0u64;
    // Stage 1: transform along b with exp(-2 pi i u b / N) -> tmp[a * N + u]
    let mut tmp = vec![Complex::ZERO; n * n];
    for a in 0..n {
        let row_off = a * n;
        for u in 0..n {
            let mut acc = Complex::ZERO;
            let mut idx = 0usize;
            for b in 0..n {
                acc = acc.add(psi[row_off + b].mul(omega_neg[idx]));
                idx += u;
                if idx >= n {
                    idx -= n;
                }
                complex_muls += 1;
            }
            tmp[row_off + u] = acc.scale(inv_sqrt_n);
        }
    }

    // Stage 2: transform along a with exp(+2 pi i v a / N) -> out[u * N + v]
    let mut out = vec![Complex::ZERO; n * n];
    for u in 0..n {
        let out_off = u * n;
        for v in 0..n {
            let mut acc = Complex::ZERO;
            let mut idx = 0usize;
            for a in 0..n {
                acc = acc.add(tmp[a * n + u].mul(omega_pos[idx]));
                idx += v;
                if idx >= n {
                    idx -= n;
                }
                complex_muls += 1;
            }
            out[out_off + v] = acc.scale(inv_sqrt_n);
        }
    }
    (out, complex_muls)
}

/// Exact zero-dep Jacobi symmetric eigensolver returning eigenvalues sorted descending.
pub fn jacobi_symmetric_eigenvalues(mat: &[f64], n: usize) -> Vec<f64> {
    assert_eq!(mat.len(), n * n);
    let mut a = mat.to_vec();
    let max_sweeps = 64usize;
    for _ in 0..max_sweeps {
        let mut max_off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let v = a[p * n + q].abs();
                if v > max_off {
                    max_off = v;
                }
            }
        }
        if max_off < 1e-15 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() < 1e-16 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;
                for r in 0..n {
                    if r == p || r == q {
                        continue;
                    }
                    let arp = a[r * n + p];
                    let arq = a[r * n + q];
                    let nrp = c * arp - s * arq;
                    let nrq = s * arp + c * arq;
                    a[r * n + p] = nrp;
                    a[p * n + r] = nrp;
                    a[r * n + q] = nrq;
                    a[q * n + r] = nrq;
                }
            }
        }
    }
    let mut evals: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    evals.sort_by(|x, y| y.partial_cmp(x).unwrap_or(std::cmp::Ordering::Equal));
    evals
}

/// Exact ROC AUC with mid-rank tie handling (exact constant scores yield 0.500000).
pub fn roc_auc(pos: &[f64], neg: &[f64]) -> f64 {
    if pos.is_empty() || neg.is_empty() {
        return 0.5;
    }
    let mut wins = 0.0f64;
    let eps = 1e-12;
    for &p in pos {
        for &q in neg {
            if p > q + eps {
                wins += 1.0;
            } else if (p - q).abs() <= eps {
                wins += 0.5;
            }
        }
    }
    wins / ((pos.len() * neg.len()) as f64)
}

/// Miller-Madow bias-corrected discrete mutual information (in bits) between
/// scalar scores and binary class indicator (pos=1, neg=0).
pub fn miller_madow_mi_bits(pos: &[f64], neg: &[f64], num_bins: usize) -> f64 {
    let total = pos.len() + neg.len();
    if total == 0 || num_bins < 2 {
        return 0.0;
    }
    let mut min_v = f64::INFINITY;
    let mut max_v = f64::NEG_INFINITY;
    for &v in pos.iter().chain(neg.iter()) {
        if v < min_v {
            min_v = v;
        }
        if v > max_v {
            max_v = v;
        }
    }
    if (max_v - min_v) <= 1e-12 {
        return 0.0;
    }
    let mut c_pos = vec![0usize; num_bins];
    let mut c_neg = vec![0usize; num_bins];
    let span = max_v - min_v;
    for &v in pos {
        let mut b = (((v - min_v) / span) * (num_bins as f64)).floor() as usize;
        if b >= num_bins {
            b = num_bins - 1;
        }
        c_pos[b] += 1;
    }
    for &v in neg {
        let mut b = (((v - min_v) / span) * (num_bins as f64)).floor() as usize;
        if b >= num_bins {
            b = num_bins - 1;
        }
        c_neg[b] += 1;
    }
    let n_f = total as f64;
    let p_y1 = pos.len() as f64 / n_f;
    let p_y0 = neg.len() as f64 / n_f;
    let mut mi = 0.0f64;
    let mut active_bins = 0usize;
    for b in 0..num_bins {
        let cb = c_pos[b] + c_neg[b];
        if cb == 0 {
            continue;
        }
        active_bins += 1;
        let pb = cb as f64 / n_f;
        if c_pos[b] > 0 {
            let pxy = c_pos[b] as f64 / n_f;
            mi += pxy * (pxy / (pb * p_y1)).log2();
        }
        if c_neg[b] > 0 {
            let pxy = c_neg[b] as f64 / n_f;
            mi += pxy * (pxy / (pb * p_y0)).log2();
        }
    }
    // Miller-Madow correction: (B_active - 1) * (2 - 1) / (2 * N * ln 2)
    let bias = ((active_bins.saturating_sub(1)) as f64) / (2.0 * n_f * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}
