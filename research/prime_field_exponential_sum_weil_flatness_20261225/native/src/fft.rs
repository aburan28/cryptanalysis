#![forbid(unsafe_code)]

use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, Default)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    pub const ZERO: Self = Self { re: 0.0, im: 0.0 };
    pub const ONE: Self = Self { re: 1.0, im: 0.0 };

    #[inline]
    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    #[inline]
    pub fn cis(theta: f64) -> Self {
        let (s, c) = theta.sin_cos();
        Self { re: c, im: s }
    }

    #[inline]
    pub fn cadd(self, o: Self) -> Self {
        Self {
            re: self.re + o.re,
            im: self.im + o.im,
        }
    }

    #[inline]
    pub fn csub(self, o: Self) -> Self {
        Self {
            re: self.re - o.re,
            im: self.im - o.im,
        }
    }

    #[inline]
    pub fn cmul(self, o: Self) -> Self {
        Self {
            re: self.re * o.re - self.im * o.im,
            im: self.re * o.im + self.im * o.re,
        }
    }

    #[inline]
    pub fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }

    #[inline]
    pub fn scale(self, s: f64) -> Self {
        Self {
            re: self.re * s,
            im: self.im * s,
        }
    }

    #[inline]
    pub fn norm_sq(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    #[inline]
    pub fn abs(self) -> f64 {
        self.norm_sq().sqrt()
    }

    #[inline]
    pub fn arg(self) -> f64 {
        self.im.atan2(self.re)
    }
}

/// Exact radix-2 Cooley-Tukey iterative FFT. Length must be a power of 2.
pub fn fft_radix2(a: &mut [Complex], invert: bool) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());

    // Bit-reversal permutation
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }

    let mut len = 2usize;
    let sign = if invert { 1.0 } else { -1.0 };
    while len <= n {
        let half = len >> 1;
        let ang = sign * 2.0 * PI / (len as f64);
        let wlen = Complex::cis(ang);
        let mut i = 0usize;
        while i < n {
            let mut w = Complex::ONE;
            for k in 0..half {
                let u = a[i + k];
                let v = a[i + k + half].cmul(w);
                a[i + k] = u.cadd(v);
                a[i + k + half] = u.csub(v);
                w = w.cmul(wlen);
            }
            i += len;
        }
        len <<= 1;
    }

    if invert {
        let inv_n = 1.0 / (n as f64);
        for x in a.iter_mut() {
            *x = x.scale(inv_n);
        }
    }
}

/// Exact arbitrary-length DFT via Bluestein's chirp-z algorithm in O(N log N).
/// Computes out[c] = sum_{k=0}^{N-1} input[k] * exp(sign * 2*pi*i * c * k / N).
pub fn dft_bluestein(input: &[Complex], sign: f64) -> Vec<Complex> {
    let n = input.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![input[0]];
    }

    let m = (2 * n - 1).next_power_of_two();
    let mut chirp = Vec::with_capacity(n);
    let nf = n as f64;
    let n2 = 2 * (n as u128);
    for k in 0..n {
        // Reduce k^2 mod (2*n) exactly in u128 so angle stays in [0, 2*pi) with full f64 precision
        let k2 = ((k as u128) * (k as u128)) % n2;
        let angle = sign * PI * (k2 as f64) / nf;
        chirp.push(Complex::cis(angle));
    }

    let mut a = vec![Complex::ZERO; m];
    let mut b = vec![Complex::ZERO; m];
    for k in 0..n {
        a[k] = input[k].cmul(chirp[k]);
    }
    b[0] = chirp[0].conj();
    for k in 1..n {
        let c = chirp[k].conj();
        b[k] = c;
        b[m - k] = c;
    }

    fft_radix2(&mut a, false);
    fft_radix2(&mut b, false);
    for i in 0..m {
        a[i] = a[i].cmul(b[i]);
    }
    fft_radix2(&mut a, true);

    let mut out = Vec::with_capacity(n);
    for c in 0..n {
        out.push(a[c].cmul(chirp[c]));
    }
    out
}

/// Exact direct O(N * K) DFT on a specified list of frequencies for independent cross-checking.
pub fn dft_direct_subset(input: &[Complex], freqs: &[usize], sign: f64) -> Vec<Complex> {
    let n = input.len();
    let nf = n as f64;
    let nu = n as u128;
    let mut out = Vec::with_capacity(freqs.len());
    for &c in freqs {
        let mut acc = Complex::ZERO;
        let cu = (c % n) as u128;
        for (k, &v) in input.iter().enumerate() {
            if v.re == 0.0 && v.im == 0.0 {
                continue;
            }
            let ck = (cu * (k as u128)) % nu;
            let ang = sign * 2.0 * PI * (ck as f64) / nf;
            acc = acc.cadd(v.cmul(Complex::cis(ang)));
        }
        out.push(acc);
    }
    out
}
