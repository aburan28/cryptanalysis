//! Exact prime-field, quadratic-extension F_{p^2}, Dickson D_k(x, 1),
//! 2D Gauss lattice reduction, and SplitMix64 utilities (zero dependencies).

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += i128::from(m);
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let d = (n - 1) >> (n - 1).trailing_zeros();
    let s = (n - 1).trailing_zeros();
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks modular square root over odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while tmp != 1 {
            tmp = mod_mul(tmp, tmp, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

/// Element a + b*i in F_{p^2} = F_p[i]/(i^2 + 1) for p == 3 (mod 4).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub re: u64,
    pub im: u64,
}

impl Fp2 {
    pub const ONE: Fp2 = Fp2 { re: 1, im: 0 };

    pub fn new(re: u64, im: u64, p: u64) -> Self {
        Self {
            re: re % p,
            im: im % p,
        }
    }

    pub fn add(self, rhs: Self, p: u64) -> Self {
        Self {
            re: mod_add(self.re, rhs.re, p),
            im: mod_add(self.im, rhs.im, p),
        }
    }

    pub fn mul(self, rhs: Self, p: u64) -> Self {
        let ac = mod_mul(self.re, rhs.re, p);
        let bd = mod_mul(self.im, rhs.im, p);
        let ad = mod_mul(self.re, rhs.im, p);
        let bc = mod_mul(self.im, rhs.re, p);
        Self {
            re: mod_sub(ac, bd, p),
            im: mod_add(ad, bc, p),
        }
    }

    pub fn conj(self, p: u64) -> Self {
        Self {
            re: self.re,
            im: mod_neg(self.im, p),
        }
    }

    pub fn norm(self, p: u64) -> u64 {
        mod_add(
            mod_mul(self.re, self.re, p),
            mod_mul(self.im, self.im, p),
            p,
        )
    }

    pub fn inv(self, p: u64) -> Option<Self> {
        let n_inv = mod_inv(self.norm(p), p)?;
        let c = self.conj(p);
        Some(Self {
            re: mod_mul(c.re, n_inv, p),
            im: mod_mul(c.im, n_inv, p),
        })
    }

    pub fn pow(mut self, mut exp: u64, p: u64) -> Self {
        let mut acc = Fp2::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(self, p);
            }
            self = self.mul(self, p);
            exp >>= 1;
        }
        acc
    }

    /// Hilbert-90 torus homomorphism phi(z) = z / conj(z) in T_2(F_p).
    pub fn torus_phi(self, p: u64) -> Option<Self> {
        let c_inv = self.conj(p).inv(p)?;
        Some(self.mul(c_inv, p))
    }
}

/// Exact O(log k) Dickson polynomial D_k(x, 1) mod p via Lucas doubling:
/// D_0 = 2, D_1 = x, D_{n+2} = x * D_{n+1} - D_n (mod p).
pub fn dickson_d1(k: u64, x: u64, p: u64) -> u64 {
    let x = x % p;
    if k == 0 {
        return 2 % p;
    }
    let mut v0 = 2 % p;
    let mut v1 = x;
    let bits = 64 - k.leading_zeros();
    for shift in (0..bits).rev() {
        let bit = (k >> shift) & 1;
        if bit == 0 {
            let new_v1 = mod_sub(mod_mul(v0, v1, p), x, p);
            let new_v0 = mod_sub(mod_mul(v0, v0, p), 2 % p, p);
            v0 = new_v0;
            v1 = new_v1;
        } else {
            let new_v0 = mod_sub(mod_mul(v0, v1, p), x, p);
            let new_v1 = mod_sub(mod_mul(v1, v1, p), 2 % p, p);
            v0 = new_v0;
            v1 = new_v1;
        }
    }
    v0
}

/// Exact 2D Gauss-Lagrange lattice reduction of L_t = {(c, d) in Z^2 : d == c*t (mod p)}.
/// Returns a short primitive vector (c, d) with gcd(|c|, |d|) = 1 and d == c*t (mod p).
pub fn gauss_reduce_torus_lattice(t: u64, p: u64) -> (i64, i64) {
    let mut u = (1i128, i128::from(t));
    let mut v = (0i128, i128::from(p));
    let norm2 = |w: (i128, i128)| w.0 * w.0 + w.1 * w.1;
    if norm2(v) < norm2(u) {
        std::mem::swap(&mut u, &mut v);
    }
    loop {
        let nu = norm2(u);
        if nu == 0 {
            break;
        }
        let dot = u.0 * v.0 + u.1 * v.1;
        let mu = if dot >= 0 {
            (dot + nu / 2) / nu
        } else {
            (dot - nu / 2) / nu
        };
        if mu == 0 {
            break;
        }
        v = (v.0 - mu * u.0, v.1 - mu * u.1);
        if norm2(v) < norm2(u) {
            std::mem::swap(&mut u, &mut v);
        } else {
            break;
        }
    }
    let g = gcd_u64(u.0.unsigned_abs() as u64, u.1.unsigned_abs() as u64).max(1);
    ((u.0 / i128::from(g)) as i64, (u.1 / i128::from(g)) as i64)
}

/// Ordinary least squares slope of y vs x.
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        num += dx * (y - my);
        den += dx * dx;
    }
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

/// Exact ROC-AUC and Mann-Whitney Z-score for binary labels (0/1).
pub fn roc_auc_and_z(scores: &[f64], labels: &[u8]) -> (f64, f64) {
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n1 = labels.iter().filter(|&&l| l == 1).count() as f64;
    let n0 = labels.iter().filter(|&&l| l == 0).count() as f64;
    if n0 == 0.0 || n1 == 0.0 {
        return (0.5, 0.0);
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() == 0.0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for pair in &pairs[i..j] {
            if pair.1 == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - n1 * (n1 + 1.0) / 2.0;
    let auc = u / (n0 * n1);
    let se = ((n0 + n1 + 1.0) / (12.0 * n0 * n1)).sqrt();
    let z = (auc - 0.5) / se;
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information in bits between binned feature (0..bins)
/// and discrete class (0..n_classes).
pub fn mutual_info_miller_madow(
    feat_bins: &[usize],
    labels: &[usize],
    n_bins: usize,
    n_classes: usize,
) -> f64 {
    let n = feat_bins.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut joint = vec![0usize; n_bins * n_classes];
    let mut marg_x = vec![0usize; n_bins];
    let mut marg_y = vec![0usize; n_classes];
    for (&b, &c) in feat_bins.iter().zip(labels.iter()) {
        joint[b * n_classes + c] += 1;
        marg_x[b] += 1;
        marg_y[c] += 1;
    }
    let mut mi = 0.0;
    let mut nonzero_joint = 0usize;
    for b in 0..n_bins {
        for c in 0..n_classes {
            let cnt = joint[b * n_classes + c];
            if cnt > 0 {
                nonzero_joint += 1;
                let pxy = cnt as f64 / n;
                let px = marg_x[b] as f64 / n;
                let py = marg_y[c] as f64 / n;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let kx = marg_x.iter().filter(|&&v| v > 0).count();
    let ky = marg_y.iter().filter(|&&v| v > 0).count();
    let df = (nonzero_joint as isize - kx as isize - ky as isize + 1).max(0) as f64;
    let correction = df / (2.0 * n * std::f64::consts::LN_2);
    (mi - correction).max(0.0)
}
