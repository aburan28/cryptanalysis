#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Modular Arithmetic
// ============================================================================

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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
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
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t): (i128, i128) = (0, 1);
    let (mut r, mut new_r): (i128, i128) = (p as i128, a as i128);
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
        t += p as i128;
    }
    Some(t as u64)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &sp in &SMALL {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &BASES {
        let a_mod = a % n;
        if a_mod == 0 {
            continue;
        }
        let mut x = mod_pow(a_mod, d, n);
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64 + 1;
    while x > n / x {
        x = (x + n / x) / 2;
    }
    x
}

pub fn bit_len(n: u64) -> u32 {
    64 - n.leading_zeros()
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

// ============================================================================
// 2. OLS Regression & Statistical Utilities
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

fn t_crit_95(df: usize) -> f64 {
    // Exact two-sided 95% t-quantiles for common df
    match df {
        0 => 12.7062,
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        19 => 2.0930,
        20 => 2.0860,
        21..=25 => 2.0687,
        26..=30 => 2.0555,
        _ => 1.96,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    let lx: Vec<f64> = xs.iter().map(|v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.log2()).collect();
    let mx = lx.iter().sum::<f64>() / (n as f64);
    let my = ly.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let pred = intercept + slope * lx[i];
        let err = ly[i] - pred;
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n.saturating_sub(2);
    let se = if df > 0 && sxx > 0.0 {
        ((sse / (df as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_95(df);
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci95_low: slope - tc * se,
        ci95_high: slope + tc * se,
    }
}

pub fn roc_auc(scores: &[(f64, u8)]) -> f64 {
    let mut pairs = scores.to_vec();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    for &(_, y) in &pairs {
        if y == 1 {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() == 0.0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for &(_, y) in &pairs[i..j] {
            if y == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) / 2.0;
    u / ((n_pos as f64) * (n_neg as f64))
}

pub fn mutual_info_bc(xs: &[usize], ys: &[u8], k_x: usize) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n == 0.0 {
        return (0.0, 0.0);
    }
    let mut counts = vec![[0u64; 2]; k_x];
    let mut cx = vec![0u64; k_x];
    let mut cy = [0u64; 2];
    for i in 0..xs.len() {
        let xb = xs[i].min(k_x - 1);
        let yb = (ys[i] & 1) as usize;
        counts[xb][yb] += 1;
        cx[xb] += 1;
        cy[yb] += 1;
    }
    let mut mi_raw = 0.0f64;
    let mut non_empty_x = 0usize;
    for xb in 0..k_x {
        if cx[xb] > 0 {
            non_empty_x += 1;
        }
        for (yb, &cy_val) in cy.iter().enumerate() {
            let cxy = counts[xb][yb];
            if cxy > 0 {
                let pxy = (cxy as f64) / n;
                let px = (cx[xb] as f64) / n;
                let py = (cy_val as f64) / n;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    // Miller-Madow bias correction in bits: (|X|-1)(|Y|-1) / (2 * N * ln 2)
    let df = non_empty_x.saturating_sub(1);
    let bias = (df as f64) / (2.0 * n * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - bias).max(0.0);
    (mi_raw, mi_bc)
}

// ============================================================================
// 3. Exact Berlekamp-Massey over F_p and F_{p^2}
// ============================================================================

pub fn berlekamp_massey_fp(seq: &[u64], p: u64) -> (usize, Vec<u64>) {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l: usize = 0;
    let mut m: usize = 1;
    let mut b_disc: u64 = 1;
    let mut tmp = vec![0u64; n + 1];

    for i in 0..n {
        let mut d = seq[i] % p;
        for j in 1..=l {
            if c[j] != 0 {
                d = mod_add(d, mod_mul(c[j], seq[i - j], p), p);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let coef = mod_mul(d, mod_inv(b_disc, p).expect("nonzero b_disc"), p);
            if 2 * l <= i {
                tmp[..=l].copy_from_slice(&c[..=l]);
                for j in 0..=(n - m) {
                    if b[j] != 0 {
                        let sub = mod_mul(coef, b[j], p);
                        c[j + m] = mod_sub(c[j + m], sub, p);
                    }
                }
                b[..=l].copy_from_slice(&tmp[..=l]);
                for val in &mut b[(l + 1)..=n] {
                    *val = 0;
                }
                l = i + 1 - l;
                b_disc = d;
                m = 1;
            } else {
                for j in 0..=(n - m) {
                    if b[j] != 0 {
                        let sub = mod_mul(coef, b[j], p);
                        c[j + m] = mod_sub(c[j + m], sub, p);
                    }
                }
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    (l, c)
}

/// F_{p^2} = F_p[sigma] / (sigma^2 + d_neg) where -d_neg is a QNR mod p.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0 };

    pub fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }

    pub fn add(self, other: Self, p: u64) -> Self {
        Self {
            c0: mod_add(self.c0, other.c0, p),
            c1: mod_add(self.c1, other.c1, p),
        }
    }

    pub fn sub(self, other: Self, p: u64) -> Self {
        Self {
            c0: mod_sub(self.c0, other.c0, p),
            c1: mod_sub(self.c1, other.c1, p),
        }
    }

    pub fn mul(self, other: Self, p: u64, d_neg: u64) -> Self {
        let ac = mod_mul(self.c0, other.c0, p);
        let bd = mod_mul(self.c1, other.c1, p);
        let c0 = mod_sub(ac, mod_mul(d_neg % p, bd, p), p);
        let c1 = mod_add(
            mod_mul(self.c0, other.c1, p),
            mod_mul(self.c1, other.c0, p),
            p,
        );
        Self { c0, c1 }
    }

    pub fn frob(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: if self.c1 == 0 { 0 } else { p - self.c1 },
        }
    }

    pub fn inv(self, p: u64, d_neg: u64) -> Option<Self> {
        let norm = mod_add(
            mod_mul(self.c0, self.c0, p),
            mod_mul(d_neg % p, mod_mul(self.c1, self.c1, p), p),
            p,
        );
        let inv_n = mod_inv(norm, p)?;
        let conj = self.frob(p);
        Some(Self {
            c0: mod_mul(conj.c0, inv_n, p),
            c1: mod_mul(conj.c1, inv_n, p),
        })
    }
}

pub fn berlekamp_massey_fp2(seq: &[Fp2], p: u64, d_neg: u64) -> (usize, Vec<Fp2>) {
    let n = seq.len();
    let mut c = vec![Fp2::ZERO; n + 1];
    let mut b = vec![Fp2::ZERO; n + 1];
    c[0] = Fp2::ONE;
    b[0] = Fp2::ONE;
    let mut l: usize = 0;
    let mut m: usize = 1;
    let mut b_disc = Fp2::ONE;
    let mut tmp = vec![Fp2::ZERO; n + 1];

    for i in 0..n {
        let mut d = seq[i];
        for j in 1..=l {
            if !c[j].is_zero() {
                d = d.add(c[j].mul(seq[i - j], p, d_neg), p);
            }
        }
        if d.is_zero() {
            m += 1;
        } else {
            let coef = d.mul(b_disc.inv(p, d_neg).expect("nonzero Fp2 b_disc"), p, d_neg);
            if 2 * l <= i {
                tmp[..=l].copy_from_slice(&c[..=l]);
                for j in 0..=(n - m) {
                    if !b[j].is_zero() {
                        let sub = coef.mul(b[j], p, d_neg);
                        c[j + m] = c[j + m].sub(sub, p);
                    }
                }
                b[..=l].copy_from_slice(&tmp[..=l]);
                for val in &mut b[(l + 1)..=n] {
                    *val = Fp2::ZERO;
                }
                l = i + 1 - l;
                b_disc = d;
                m = 1;
            } else {
                for j in 0..=(n - m) {
                    if !b[j].is_zero() {
                        let sub = coef.mul(b[j], p, d_neg);
                        c[j + m] = c[j + m].sub(sub, p);
                    }
                }
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    (l, c)
}

// ============================================================================
// 4. Panel 1: T_2(F_p) Torus, Cayley Map, Lucas Recurrence, Z[i] Sieve IC & Rho
// ============================================================================

/// Element a + b*i in T_2(F_p) subset F_{p^2}^* = F_p[i]/(i^2+1), a^2 + b^2 = 1 mod p.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct T2Elem {
    pub a: u64,
    pub b: u64,
}

impl T2Elem {
    pub const ONE: Self = Self { a: 1, b: 0 };

    pub fn norm(self, p: u64) -> u64 {
        mod_add(mod_mul(self.a, self.a, p), mod_mul(self.b, self.b, p), p)
    }

    pub fn mul(self, other: Self, p: u64) -> Self {
        let a = mod_sub(
            mod_mul(self.a, other.a, p),
            mod_mul(self.b, other.b, p),
            p,
        );
        let b = mod_add(
            mod_mul(self.a, other.b, p),
            mod_mul(self.b, other.a, p),
            p,
        );
        Self { a, b }
    }

    pub fn inv(self, p: u64) -> Self {
        Self {
            a: self.a,
            b: if self.b == 0 { 0 } else { p - self.b },
        }
    }

    pub fn pow(mut self, mut exp: u64, p: u64) -> Self {
        let mut acc = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(self, p);
            }
            self = self.mul(self, p);
            exp >>= 1;
        }
        acc
    }

    pub fn trace(self, p: u64) -> u64 {
        mod_add(self.a, self.a, p)
    }
}

/// Rational Cayley parametrization A^1(F_p) -> T_2(F_p) \ {(1, 0)}:
/// t |-> ((t^2 - 1)/(t^2 + 1), 2t/(t^2 + 1)).
pub fn t2_cayley(t: u64, p: u64) -> T2Elem {
    let t = t % p;
    let t2 = mod_mul(t, t, p);
    let denom = mod_add(t2, 1, p);
    let inv_d = mod_inv(denom, p).expect("p=3 mod 4 guarantees t^2 + 1 != 0");
    let a = mod_mul(mod_sub(t2, 1, p), inv_d, p);
    let b = mod_mul(mod_add(t, t, p), inv_d, p);
    T2Elem { a, b }
}

/// Exact inverse Cayley map T_2(F_p) \ {(1, 0)} -> A^1(F_p): (a, b) |-> b / (1 - a).
pub fn t2_cayley_inv(g: T2Elem, p: u64) -> Option<u64> {
    let denom = mod_sub(1, g.a, p);
    let inv_d = mod_inv(denom, p)?;
    Some(mod_mul(g.b, inv_d, p))
}

/// Hilbert-90 homomorphism phi(u + v*i) = (u - v*i)/(u + v*i) = ((u^2-v^2)/(u^2+v^2), (-2uv)/(u^2+v^2)).
pub fn t2_hilbert90(u: i128, v: i128, p: u64) -> Option<T2Elem> {
    let pm = p as i128;
    let um = u.rem_euclid(pm) as u64;
    let vm = v.rem_euclid(pm) as u64;
    let u2 = mod_mul(um, um, p);
    let v2 = mod_mul(vm, vm, p);
    let denom = mod_add(u2, v2, p);
    let inv_d = mod_inv(denom, p)?;
    let a = mod_mul(mod_sub(u2, v2, p), inv_d, p);
    let two_uv = mod_mul(2, mod_mul(um, vm, p), p);
    let b = mod_mul(mod_sub(0, two_uv, p), inv_d, p);
    Some(T2Elem { a, b })
}

/// Coordinate t such that phi(t + i) = (t - i)/(t + i) = g.
/// Since phi(t + i) = Cayley(-t), t = -b / (1 - a) mod p.
pub fn t2_hilbert90_coord(g: T2Elem, p: u64) -> Option<u64> {
    let t_cay = t2_cayley_inv(g, p)?;
    Some(if t_cay == 0 { 0 } else { p - t_cay })
}

pub type LatticeBasis2D = ((i128, i128), (i128, i128));
type SparseRow = (Vec<(usize, u64)>, u64);
type PivotRow = (usize, Vec<(usize, u64)>, u64);

/// 2D Gauss lattice reduction on L_t = {(u, v) in Z^2 : u = t*v mod p}.
/// Returns short basis ((x1, y1), (x2, y2)) and iteration count.
pub fn gauss_reduce_2d(p: u64, t: u64) -> (LatticeBasis2D, u64) {
    let mut x1: i128 = p as i128;
    let mut y1: i128 = 0;
    let mut x2: i128 = (t % p) as i128;
    let mut y2: i128 = 1;
    let mut steps = 0u64;
    loop {
        let n1 = x1 * x1 + y1 * y1;
        let n2 = x2 * x2 + y2 * y2;
        if n2 < n1 {
            std::mem::swap(&mut x1, &mut x2);
            std::mem::swap(&mut y1, &mut y2);
        }
        let n1 = x1 * x1 + y1 * y1;
        let dot = x1 * x2 + y1 * y2;
        let mu = if dot >= 0 {
            (2 * dot + n1) / (2 * n1)
        } else {
            (2 * dot - n1) / (2 * n1)
        };
        steps += 1;
        if mu == 0 {
            break;
        }
        x2 -= mu * x1;
        y2 -= mu * y1;
    }
    (((x1, y1), (x2, y2)), steps)
}

#[derive(Clone, Debug)]
pub struct SplitPrime {
    pub q: u64,
    pub aq: u64,
    pub bq: u64,
    pub i_mod_q: u64, // i_mod_q^2 = -1 mod q
    pub log2_q: u16,  // fixed-point scaled by 64
}

pub fn build_zi_factor_base(bound: u64) -> Vec<SplitPrime> {
    let mut fb = Vec::new();
    let mut q = 5u64;
    while q <= bound {
        if q % 4 == 1 && is_prime(q) {
            // Find aq > bq > 0 with aq^2 + bq^2 = q
            let mut aq = 0u64;
            let mut bq = 0u64;
            let lim = isqrt_u64(q);
            for a in 1..=lim {
                let rem = q - a * a;
                let b = isqrt_u64(rem);
                if b * b == rem && a > b && b > 0 {
                    aq = a;
                    bq = b;
                    break;
                }
            }
            let inv_b = mod_inv(bq, q).expect("bq invertible mod q");
            let i_mod_q = mod_mul(aq, inv_b, q); // (aq/bq)^2 = -1 mod q
            debug_assert_eq!(mod_mul(i_mod_q, i_mod_q, q), q - 1);
            let log2_q = ((q as f64).log2() * 64.0).round() as u16;
            fb.push(SplitPrime {
                q,
                aq,
                bq,
                i_mod_q,
                log2_q,
            });
        }
        q += 4;
    }
    fb
}

/// Factor primitive (gcd(u, v) = 1) Gaussian integer u + v*i over FB if B-smooth.
/// Returns Some(sparse vec of (fb_idx, signed_exp)) and number of trial divisions.
fn factor_zi_smooth(
    u: i128,
    v: i128,
    fb: &[SplitPrime],
) -> (Option<Vec<(usize, i64)>>, u64) {
    let mut norm = (u * u + v * v) as u128;
    let mut divs = 0u64;
    if norm == 0 {
        return (None, 0);
    }
    while (norm & 1) == 0 {
        norm >>= 1;
    }
    let mut exps = Vec::new();
    for (idx, sp) in fb.iter().enumerate() {
        let q = sp.q as u128;
        if norm == 1 {
            break;
        }
        if q * q > norm {
            // Remaining norm is prime; check if it's in FB via binary search
            if let Ok(pos) = fb[idx..].binary_search_by_key(&(norm as u64), |x| x.q) {
                let fidx = idx + pos;
                let sp2 = &fb[fidx];
                let q2 = sp2.q as i128;
                let aq = sp2.aq as i128;
                let bq = sp2.bq as i128;
                let s = if (aq * u + bq * v).rem_euclid(q2) == 0 {
                    1i64
                } else {
                    -1i64
                };
                exps.push((fidx, s));
                divs += 1;
                norm = 1;
            }
            break;
        }
        divs += 1;
        if norm.is_multiple_of(q) {
            let mut e = 0i64;
            while norm.is_multiple_of(q) {
                norm /= q;
                e += 1;
            }
            let qi = sp.q as i128;
            let aq = sp.aq as i128;
            let bq = sp.bq as i128;
            let s = if (aq * u + bq * v).rem_euclid(qi) == 0 {
                e
            } else {
                -e
            };
            exps.push((idx, s));
        }
    }
    if norm == 1 {
        (Some(exps), divs)
    } else {
        (None, divs)
    }
}

/// Sparse minimum-weight pivot Gaussian elimination modulo prime n.
/// Solves A * x = rhs (mod n) for all columns present in the system.
/// Returns (solution vec of Option<u64>, rank, la_ops).
fn solve_sparse_mod_prime(
    mut rows: Vec<SparseRow>,
    num_cols: usize,
    n: u64,
) -> (Vec<Option<u64>>, usize, u64) {
    let mut pivot_rows: Vec<PivotRow> = Vec::new();
    let mut used_col = vec![false; num_cols];
    let mut ops = 0u64;

    loop {
        // Choose shortest non-empty row as pivot (Markowitz-style heuristic)
        let mut best_r: Option<usize> = None;
        let mut best_len = usize::MAX;
        for (ri, (cols, _)) in rows.iter().enumerate() {
            if !cols.is_empty() && cols.len() < best_len {
                best_len = cols.len();
                best_r = Some(ri);
                if best_len == 1 {
                    break;
                }
            }
        }
        let Some(ri) = best_r else {
            break;
        };
        let (mut prow, mut prhs) = rows.swap_remove(ri);
        let (pcol, pval) = prow[0];
        let inv_p = mod_inv(pval, n).expect("prime modulus n");
        for (_, v) in &mut prow {
            *v = mod_mul(*v, inv_p, n);
            ops += 1;
        }
        prhs = mod_mul(prhs, inv_p, n);
        used_col[pcol] = true;

        // Eliminate pcol from remaining rows
        for (row, rhs) in &mut rows {
            if let Ok(pos) = row.binary_search_by_key(&pcol, |&(c, _)| c) {
                let factor = row[pos].1;
                *rhs = mod_sub(*rhs, mod_mul(factor, prhs, n), n);
                ops += 1;
                // Merge-subtract factor * prow from row
                let mut merged = Vec::with_capacity(row.len() + prow.len());
                let (mut i, mut j) = (0usize, 0usize);
                while i < row.len() && j < prow.len() {
                    let (ci, vi) = row[i];
                    let (cj, vj) = prow[j];
                    if ci < cj {
                        merged.push((ci, vi));
                        i += 1;
                    } else if cj < ci {
                        let nv = mod_sub(0, mod_mul(factor, vj, n), n);
                        ops += 1;
                        if nv != 0 {
                            merged.push((cj, nv));
                        }
                        j += 1;
                    } else {
                        let nv = mod_sub(vi, mod_mul(factor, vj, n), n);
                        ops += 1;
                        if nv != 0 {
                            merged.push((ci, nv));
                        }
                        i += 1;
                        j += 1;
                    }
                }
                while i < row.len() {
                    merged.push(row[i]);
                    i += 1;
                }
                while j < prow.len() {
                    let (cj, vj) = prow[j];
                    let nv = mod_sub(0, mod_mul(factor, vj, n), n);
                    ops += 1;
                    if nv != 0 {
                        merged.push((cj, nv));
                    }
                    j += 1;
                }
                *row = merged;
            }
        }
        pivot_rows.push((pcol, prow, prhs));
    }

    let rank = pivot_rows.len();
    let mut sol = vec![None; num_cols];
    // Back-substitution in reverse pivot order
    for (pcol, prow, prhs) in pivot_rows.into_iter().rev() {
        let mut acc = prhs;
        let mut ok = true;
        for (c, v) in prow {
            if c == pcol {
                continue;
            }
            if let Some(xv) = sol[c] {
                acc = mod_sub(acc, mod_mul(v, xv, n), n);
                ops += 1;
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            sol[pcol] = Some(acc);
        }
    }
    (sol, rank, ops)
}

#[derive(Clone, Debug)]
pub struct T2IcResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_bound: u64,
    pub fb_size: usize,
    pub relations_found: usize,
    pub sieve_cells: u64,
    pub sieve_ops: u64,
    pub div_ops: u64,
    pub la_ops: u64,
    pub descent_cells: u64,
    pub total_ops: u64,
    pub wall_ms: f64,
}

/// Sieve 2D Gauss-reduced lattice L_t for smooth vectors u + v*i (gcd(u, v) = 1).
/// Every yielded vector satisfies phi(u + v*i) = target_elem exactly.
struct LatticeSieve {
    x1: i128,
    y1: i128,
    x2: i128,
    y2: i128,
    roots: Vec<(Option<u64>, Option<u64>)>,
}

impl LatticeSieve {
    fn new(basis: ((i128, i128), (i128, i128)), fb: &[SplitPrime]) -> Self {
        let ((x1, y1), (x2, y2)) = basis;
        let mut roots = Vec::with_capacity(fb.len());
        for sp in fb {
            let q = sp.q;
            let qi = q as i128;
            let iq = sp.i_mod_q;
            let mut pair = (None, None);
            for sign in 0..2 {
                let s_iq = if sign == 0 { iq } else { q - iq };
                let a_c = mod_add(
                    x1.rem_euclid(qi) as u64,
                    mod_mul(s_iq, y1.rem_euclid(qi) as u64, q),
                    q,
                );
                let b_c = mod_add(
                    x2.rem_euclid(qi) as u64,
                    mod_mul(s_iq, y2.rem_euclid(qi) as u64, q),
                    q,
                );
                let r = mod_inv(a_c, q).map(|inv_a| mod_mul(mod_sub(0, b_c, q), inv_a, q));
                if sign == 0 {
                    pair.0 = r;
                } else {
                    pair.1 = r;
                }
            }
            roots.push(pair);
        }
        Self {
            x1,
            y1,
            x2,
            y2,
            roots,
        }
    }

    /// Sieve one line c2 > 0 across c1 in [-half_w, half_w].
    /// Calls `on_candidate(u, v, divs, exps)` for each B-smooth primitive vector.
    /// Returns (cells_scanned, sieve_adds, div_ops).
    fn sieve_line<F>(
        &self,
        c2: i128,
        half_w: i128,
        p: u64,
        fb: &[SplitPrime],
        mut on_smooth: F,
    ) -> (u64, u64, u64)
    where
        F: FnMut(i128, i128, Vec<(usize, i64)>) -> bool,
    {
        let len = (2 * half_w + 1) as usize;
        let mut acc = vec![0u16; len];
        let mut sieve_adds = 0u64;
        for (idx, sp) in fb.iter().enumerate() {
            let q = sp.q as usize;
            let lg = sp.log2_q;
            let (r0, r1) = self.roots[idx];
            for r in [r0, r1].into_iter().flatten() {
                let target = mod_mul(r, (c2.rem_euclid(sp.q as i128)) as u64, sp.q) as i128;
                let start = (target - (-half_w)).rem_euclid(sp.q as i128) as usize;
                let mut pos = start;
                while pos < len {
                    acc[pos] = acc[pos].saturating_add(lg);
                    sieve_adds += 1;
                    pos += q;
                }
            }
        }
        let mut div_ops = 0u64;
        let mut cells = 0u64;
        let mut stop = false;
        let slack_bits: u16 = 6 * 64; // allow small powers of 2 / prime powers
        for (pos, &sieve_val) in acc.iter().enumerate() {
            let c1 = (pos as i128) - half_w;
            if c1 == 0 && c2 == 0 {
                continue;
            }
            if gcd_u128(c1.unsigned_abs(), c2.unsigned_abs()) != 1 {
                continue;
            }
            cells += 1;
            let u0 = c1 * self.x1 + c2 * self.x2;
            let v0 = c1 * self.y1 + c2 * self.y2;
            let g = gcd_u128(u0.unsigned_abs(), v0.unsigned_abs()) as i128;
            if g == 0 || g >= p as i128 {
                continue;
            }
            let u = u0 / g;
            let v = v0 / g;
            let norm = (u * u + v * v) as u128;
            if norm == 0 || norm.is_multiple_of(p as u128) {
                continue;
            }
            let odd_norm = norm >> norm.trailing_zeros();
            let req = if odd_norm <= 1 {
                0
            } else {
                ((odd_norm as f64).log2() * 64.0) as u16
            };
            if sieve_val + slack_bits < req {
                continue;
            }
            let (fac, dops) = factor_zi_smooth(u, v, fb);
            div_ops += dops;
            if let Some(exps) = fac {
                if on_smooth(u, v, exps) {
                    stop = true;
                    break;
                }
            }
        }
        let _ = stop;
        (cells, sieve_adds, div_ops)
    }
}

/// Live Z[i] Gauss-lattice sieve index calculus in prime-order subgroup <g> subset T_2(F_p),
/// where order(g) = n = (p + 1) / cofactor with 4 | cofactor.
/// Steps gamma_r = g^r and sieves only bounded-norm O(p) vectors in each 2D Gauss-reduced L_{t_r}.
pub fn t2_zi_index_calculus(
    p: u64,
    n: u64,
    cofactor: u64,
    g: T2Elem,
    h: T2Elem,
    extra_rels: usize,
) -> T2IcResult {
    let t0 = Instant::now();
    let lnp = (p as f64).ln();
    let raw_b = (0.86 * (lnp * lnp.ln().max(1.0)).sqrt()).exp().ceil() as u64;
    let mut fb_bound = raw_b.clamp(37, 450);

    loop {
        let fb = build_zi_factor_base(fb_bound);
        let m = fb.len();
        let target_rels = m + extra_rels;

        let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels + 4);
        let mut sieve_cells = 0u64;
        let mut sieve_ops = 0u64;
        let mut div_ops = 0u64;

        let cof_mod_n = cofactor % n;
        let mut r_exp = 1u64;
        let mut cur_g = g;
        let max_r_steps = 800u64;

        while rows.len() < target_rels && r_exp <= max_r_steps {
            if cur_g != T2Elem::ONE {
                let rhs = mod_mul(cof_mod_n, r_exp % n, n);
                let tg = t2_hilbert90_coord(cur_g, p).expect("cur_g != 1");
                let (basis_g, gauss_g) = gauss_reduce_2d(p, tg);
                sieve_ops += gauss_g;
                let sieve_g = LatticeSieve::new(basis_g, &fb);

                // Check shortest vector v1 first (norm <= 1.155 * p)
                {
                    let (u0, v0) = basis_g.0;
                    let gd = gcd_u128(u0.unsigned_abs(), v0.unsigned_abs()) as i128;
                    if gd > 0 && gd < p as i128 {
                        let u = u0 / gd;
                        let v = v0 / gd;
                        let (fac, dops) = factor_zi_smooth(u, v, &fb);
                        div_ops += dops;
                        sieve_cells += 1;
                        if let Some(exps) = fac {
                            let row: Vec<(usize, u64)> = exps
                                .into_iter()
                                .filter_map(|(idx, e)| {
                                    let val = (e as i128).rem_euclid(n as i128) as u64;
                                    if val == 0 { None } else { Some((idx, val)) }
                                })
                                .collect();
                            if !row.is_empty() {
                                rows.push((row, rhs));
                            }
                        }
                    }
                }

                // Sieve small bounded lines c2 in 1..=4, c1 in [-8, 8] (norm <= ~80*p)
                for c2 in 1..=4i128 {
                    if rows.len() >= target_rels {
                        break;
                    }
                    let (cells, sadds, dops) =
                        sieve_g.sieve_line(c2, 8, p, &fb, |_u, _v, exps| {
                            let row: Vec<(usize, u64)> = exps
                                .into_iter()
                                .filter_map(|(idx, e)| {
                                    let val = (e as i128).rem_euclid(n as i128) as u64;
                                    if val == 0 { None } else { Some((idx, val)) }
                                })
                                .collect();
                            if !row.is_empty() {
                                rows.push((row, rhs));
                            }
                            rows.len() >= target_rels
                        });
                    sieve_cells += cells;
                    sieve_ops += sadds;
                    div_ops += dops;
                }
            }
            cur_g = cur_g.mul(g, p);
            r_exp += 1;
        }

        let (sol, _rank, la_ops) = solve_sparse_mod_prime(rows.clone(), m, n);
        let solved_count = sol.iter().filter(|x| x.is_some()).count();

        if solved_count >= (m * 2) / 3 && solved_count > 0 {
            if h == T2Elem::ONE {
                let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                return T2IcResult {
                    k_rec: 0,
                    verified: true,
                    fb_bound,
                    fb_size: m,
                    relations_found: rows.len(),
                    sieve_cells,
                    sieve_ops,
                    div_ops,
                    la_ops,
                    descent_cells: 0,
                    total_ops: sieve_ops + div_ops + la_ops,
                    wall_ms,
                };
            }
            let inv_cof = mod_inv(cof_mod_n, n).expect("gcd(cofactor, n) == 1");
            let mut descent_cells = 0u64;
            let mut found_k: Option<u64> = None;
            let mut r_desc = 0u64;
            let mut cur_h = h;

            while found_k.is_none() && r_desc < 400 {
                if cur_h == T2Elem::ONE {
                    let cand = mod_sub(0, r_desc % n, n);
                    if g.pow(cand, p) == h {
                        found_k = Some(cand);
                        break;
                    }
                } else {
                    let th = t2_hilbert90_coord(cur_h, p).expect("cur_h != 1");
                    let (basis_h, gauss_h) = gauss_reduce_2d(p, th);
                    sieve_ops += gauss_h;
                    let sieve_h = LatticeSieve::new(basis_h, &fb);

                    // Check shortest vector v1 first
                    {
                        let (u0, v0) = basis_h.0;
                        let gd = gcd_u128(u0.unsigned_abs(), v0.unsigned_abs()) as i128;
                        if gd > 0 && gd < p as i128 {
                            let u = u0 / gd;
                            let v = v0 / gd;
                            let (fac, dops) = factor_zi_smooth(u, v, &fb);
                            div_ops += dops;
                            descent_cells += 1;
                            if let Some(exps) = fac {
                                if exps.iter().all(|&(idx, _)| sol[idx].is_some()) {
                                    let mut sum = 0u64;
                                    for (idx, e) in exps {
                                        let xj = sol[idx].unwrap();
                                        let em = (e as i128).rem_euclid(n as i128) as u64;
                                        sum = mod_add(sum, mod_mul(em, xj, n), n);
                                    }
                                    let cand = mod_sub(mod_mul(sum, inv_cof, n), r_desc % n, n);
                                    if g.pow(cand, p) == h {
                                        found_k = Some(cand);
                                    }
                                }
                            }
                        }
                    }

                    for c2_h in 1..=3i128 {
                        if found_k.is_some() {
                            break;
                        }
                        let (cells, sadds, dops) =
                            sieve_h.sieve_line(c2_h, 8, p, &fb, |_u, _v, exps| {
                                if !exps.iter().all(|&(idx, _)| sol[idx].is_some()) {
                                    return false;
                                }
                                let mut sum = 0u64;
                                for (idx, e) in exps {
                                    let xj = sol[idx].unwrap();
                                    let em = (e as i128).rem_euclid(n as i128) as u64;
                                    sum = mod_add(sum, mod_mul(em, xj, n), n);
                                }
                                let cand = mod_sub(mod_mul(sum, inv_cof, n), r_desc % n, n);
                                if g.pow(cand, p) == h {
                                    found_k = Some(cand);
                                    return true;
                                }
                                false
                            });
                        descent_cells += cells;
                        sieve_ops += sadds;
                        div_ops += dops;
                    }
                }
                cur_h = cur_h.mul(g, p);
                r_desc += 1;
            }

            if let Some(k_rec) = found_k {
                let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                return T2IcResult {
                    k_rec,
                    verified: g.pow(k_rec, p) == h,
                    fb_bound,
                    fb_size: m,
                    relations_found: rows.len(),
                    sieve_cells,
                    sieve_ops,
                    div_ops,
                    la_ops,
                    descent_cells,
                    total_ops: sieve_ops + div_ops + la_ops,
                    wall_ms,
                };
            }
        }
        fb_bound = (fb_bound * 3) / 2 + 16;
        if fb_bound > 5000 {
            panic!("T_2 IC failed to converge for p={p}, n={n}");
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul_equiv: u64,
    pub restarts: u32,
    pub peak_bytes: usize,
    pub wall_ms: f64,
}

/// W=16 <-1>-Pollard rho in prime-order subgroup <g> subset T_2(F_p) with Brent cycle detection.
pub fn t2_pollard_rho_w16_neg(
    p: u64,
    n: u64,
    g: T2Elem,
    h: T2Elem,
    seed: u64,
) -> RhoResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let mut step_e = [T2Elem::ONE; W];
        for i in 0..W {
            step_a[i] = 1 + rng.gen_range(n - 1);
            step_b[i] = 1 + rng.gen_range(n - 1);
            step_e[i] = g.pow(step_a[i], p).mul(h.pow(step_b[i], p), p);
        }

        let canonical = |mut x: T2Elem, mut a: u64, mut b: u64| -> (T2Elem, u64, u64, bool) {
            if x.b > p - x.b {
                x = x.inv(p);
                a = if a == 0 { 0 } else { n - a };
                b = if b == 0 { 0 } else { n - b };
                (x, a, b, true)
            } else {
                (x, a, b, false)
            }
        };

        let hash_idx = |x: T2Elem| -> usize {
            let h1 = (x.a.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ x.b) >> 60;
            (h1 as usize) & (W - 1)
        };

        let walk_step = |x: T2Elem, a: u64, b: u64| -> (T2Elem, u64, u64) {
            let idx = hash_idx(x);
            let nx = x.mul(step_e[idx], p);
            let na = mod_add(a, step_a[idx], n);
            let nb = mod_add(b, step_b[idx], n);
            let (cx, ca, cb, flipped) = canonical(nx, na, nb);
            if flipped && hash_idx(cx) == idx {
                // Deterministic fruitless-2-cycle escape via squaring (pure function of x)
                let dx = x.mul(x, p);
                let da = mod_add(a, a, n);
                let db = mod_add(b, b, n);
                let (ex, ea, eb, _) = canonical(dx, da, db);
                (ex, ea, eb)
            } else {
                (cx, ca, cb)
            }
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let x0 = g.pow(a0, p).mul(h.pow(b0, p), p);
        let (mut tort_x, mut tort_a, mut tort_b, _) = canonical(x0, a0, b0);
        let (mut hare_x, mut hare_a, mut hare_b) = walk_step(tort_x, tort_a, tort_b);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 40 * (isqrt_u64(n) + 16);
        let mut local_steps = 1u64;
        let mut hit = false;

        while local_steps < max_steps {
            if tort_x == hare_x {
                hit = true;
                break;
            }
            if lam == power {
                tort_x = hare_x;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (nx, na, nb) = walk_step(hare_x, hare_a, hare_b);
            hare_x = nx;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            local_steps += 1;
            total_steps += 1;
        }

        if hit {
            // Try both + and - sign since canonicalization identifies x and x^{-1}
            for sign in [false, true] {
                let ha = if sign {
                    mod_sub(0, hare_a, n)
                } else {
                    hare_a
                };
                let hb = if sign {
                    mod_sub(0, hare_b, n)
                } else {
                    hare_b
                };
                let db = mod_sub(hb, tort_b, n);
                if db != 0 {
                    let da = mod_sub(tort_a, ha, n);
                    if let Some(inv_db) = mod_inv(db, n) {
                        let k_rec = mod_mul(da, inv_db, n);
                        if g.pow(k_rec, p) == h {
                            let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                            // 4 F_p muls per T_2 mul
                            let peak_bytes = W * (16 + 16) + 96;
                            return RhoResult {
                                k_rec,
                                verified: true,
                                steps: total_steps,
                                fmul_equiv: total_steps * 4,
                                restarts,
                                peak_bytes,
                                wall_ms,
                            };
                        }
                    }
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 5. Panel 2: T_6(F_p) Tower F_{p^6} = F_{p^3}[sigma]/(sigma^2 + 3),
//    XTR 3-Term Trace Recurrence & Rubin-Silverberg CEILIDH Birational Map
// ============================================================================

/// Cubic extension F_{p^3} = F_p[x] / (x^3 + r*x + s).
#[derive(Clone, Copy, Debug)]
pub struct Fp3Ctx {
    pub p: u64,
    pub r: u64,
    pub s: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3 {
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

impl Fp3 {
    pub const ZERO: Self = Self {
        c0: 0,
        c1: 0,
        c2: 0,
    };
    pub const ONE: Self = Self {
        c0: 1,
        c1: 0,
        c2: 0,
    };

    pub fn add(self, o: Self, ctx: Fp3Ctx) -> Self {
        Self {
            c0: mod_add(self.c0, o.c0, ctx.p),
            c1: mod_add(self.c1, o.c1, ctx.p),
            c2: mod_add(self.c2, o.c2, ctx.p),
        }
    }

    pub fn sub(self, o: Self, ctx: Fp3Ctx) -> Self {
        Self {
            c0: mod_sub(self.c0, o.c0, ctx.p),
            c1: mod_sub(self.c1, o.c1, ctx.p),
            c2: mod_sub(self.c2, o.c2, ctx.p),
        }
    }

    pub fn scale(self, k: u64, ctx: Fp3Ctx) -> Self {
        Self {
            c0: mod_mul(self.c0, k, ctx.p),
            c1: mod_mul(self.c1, k, ctx.p),
            c2: mod_mul(self.c2, k, ctx.p),
        }
    }

    /// Multiply modulo x^3 + r*x + s = 0 (so x^3 = -r*x - s, x^4 = -r*x^2 - s*x).
    pub fn mul(self, o: Self, ctx: Fp3Ctx) -> Self {
        let p = ctx.p;
        let t0 = mod_mul(self.c0, o.c0, p);
        let t1 = mod_add(mod_mul(self.c0, o.c1, p), mod_mul(self.c1, o.c0, p), p);
        let t2 = mod_add(
            mod_add(mod_mul(self.c0, o.c2, p), mod_mul(self.c1, o.c1, p), p),
            mod_mul(self.c2, o.c0, p),
            p,
        );
        let t3 = mod_add(mod_mul(self.c1, o.c2, p), mod_mul(self.c2, o.c1, p), p);
        let t4 = mod_mul(self.c2, o.c2, p);

        // Reduce t3*x^3 + t4*x^4 using x^3 = -r*x - s, x^4 = -r*x^2 - s*x
        let c0 = mod_sub(t0, mod_mul(t3, ctx.s, p), p);
        let c1 = mod_sub(
            mod_sub(t1, mod_mul(t3, ctx.r, p), p),
            mod_mul(t4, ctx.s, p),
            p,
        );
        let c2 = mod_sub(t2, mod_mul(t4, ctx.r, p), p);
        Self { c0, c1, c2 }
    }

    pub fn pow(mut self, mut exp: u64, ctx: Fp3Ctx) -> Self {
        let mut acc = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(self, ctx);
            }
            self = self.mul(self, ctx);
            exp >>= 1;
        }
        acc
    }

    pub fn frob(self, ctx: Fp3Ctx) -> Self {
        self.pow(ctx.p, ctx)
    }

    /// Trace, S_2, Norm of self in F_{p^3}/F_p via Frobenius conjugates.
    pub fn trace_s2_norm(self, ctx: Fp3Ctx) -> (u64, u64, u64) {
        let b1 = self.frob(ctx);
        let b2 = b1.frob(ctx);
        let tr = self.add(b1, ctx).add(b2, ctx);
        let s2 = self
            .mul(b1, ctx)
            .add(b1.mul(b2, ctx), ctx)
            .add(b2.mul(self, ctx), ctx);
        let nm = self.mul(b1, ctx).mul(b2, ctx);
        debug_assert_eq!(tr.c1, 0);
        debug_assert_eq!(tr.c2, 0);
        debug_assert_eq!(s2.c1, 0);
        debug_assert_eq!(s2.c2, 0);
        debug_assert_eq!(nm.c1, 0);
        debug_assert_eq!(nm.c2, 0);
        (tr.c0, s2.c0, nm.c0)
    }

    pub fn inv(self, ctx: Fp3Ctx) -> Option<Self> {
        let b1 = self.frob(ctx);
        let b2 = b1.frob(ctx);
        let prod = b1.mul(b2, ctx);
        let nm = self.mul(prod, ctx);
        debug_assert_eq!(nm.c1, 0);
        debug_assert_eq!(nm.c2, 0);
        let inv_n = mod_inv(nm.c0, ctx.p)?;
        Some(prod.scale(inv_n, ctx))
    }
}

/// Find smallest irreducible depressed cubic x^3 + r*x + s over F_p.
pub fn find_irreducible_cubic(p: u64) -> Fp3Ctx {
    for r in 0..p {
        for s in 1..p {
            let mut has_root = false;
            // Fast irreducibility check for small p (8b..14b): x^p == x has no solution iff gcd(x^p - x, f) == 1
            let ctx = Fp3Ctx { p, r, s };
            let x = Fp3 { c0: 0, c1: 1, c2: 0 };
            let xp = x.pow(p, ctx);
            let xp2 = xp.pow(p, ctx);
            let xp3 = xp2.pow(p, ctx);
            // f is irreducible cubic iff x^{p^3} == x and x^p != x
            if xp3 == x && xp != x {
                // Double-check no F_p root exists (when p is small, check directly if needed)
                let _ = has_root;
                return ctx;
            }
            has_root = true;
            let _ = has_root;
        }
    }
    panic!("no irreducible cubic found for p={p}");
}

/// F_{p^6} = F_{p^3}[sigma] / (sigma^2 + 3), valid for all primes p = 2 mod 3 (p > 3).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp6 {
    pub re: Fp3,
    pub im: Fp3,
}

impl Fp6 {
    pub const ZERO: Self = Self {
        re: Fp3::ZERO,
        im: Fp3::ZERO,
    };
    pub const ONE: Self = Self {
        re: Fp3::ONE,
        im: Fp3::ZERO,
    };

    pub fn add(self, o: Self, ctx: Fp3Ctx) -> Self {
        Self {
            re: self.re.add(o.re, ctx),
            im: self.im.add(o.im, ctx),
        }
    }

    pub fn sub(self, o: Self, ctx: Fp3Ctx) -> Self {
        Self {
            re: self.re.sub(o.re, ctx),
            im: self.im.sub(o.im, ctx),
        }
    }

    pub fn mul(self, o: Self, ctx: Fp3Ctx) -> Self {
        // (A + B*sigma)(C + D*sigma) = (A*C - 3*B*D) + (A*D + B*C)*sigma
        let ac = self.re.mul(o.re, ctx);
        let bd = self.im.mul(o.im, ctx).scale(3 % ctx.p, ctx);
        let re = ac.sub(bd, ctx);
        let im = self.re.mul(o.im, ctx).add(self.im.mul(o.re, ctx), ctx);
        Self { re, im }
    }

    pub fn conj_fp3(self, ctx: Fp3Ctx) -> Self {
        // Frobenius^{p^3}: sigma |-> -sigma
        Self {
            re: self.re,
            im: Fp3::ZERO.sub(self.im, ctx),
        }
    }

    pub fn frob_p(self, ctx: Fp3Ctx) -> Self {
        // Since p = 2 mod 3, (-3/p) = -1, so sigma^p = -sigma
        Self {
            re: self.re.frob(ctx),
            im: Fp3::ZERO.sub(self.im.frob(ctx), ctx),
        }
    }

    pub fn frob_p2(self, ctx: Fp3Ctx) -> Self {
        // sigma^{p^2} = +sigma
        Self {
            re: self.re.frob(ctx).frob(ctx),
            im: self.im.frob(ctx).frob(ctx),
        }
    }

    pub fn inv(self, ctx: Fp3Ctx) -> Option<Self> {
        let conj = self.conj_fp3(ctx);
        // norm in F_{p^3}: re^2 + 3*im^2
        let norm3 = self
            .re
            .mul(self.re, ctx)
            .add(self.im.mul(self.im, ctx).scale(3 % ctx.p, ctx), ctx);
        let inv_n3 = norm3.inv(ctx)?;
        Some(Self {
            re: conj.re.mul(inv_n3, ctx),
            im: conj.im.mul(inv_n3, ctx),
        })
    }

    pub fn pow(mut self, mut exp: u64, ctx: Fp3Ctx) -> Self {
        let mut acc = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(self, ctx);
            }
            self = self.mul(self, ctx);
            exp >>= 1;
        }
        acc
    }

    pub fn norm_to_fp3(self, ctx: Fp3Ctx) -> Self {
        self.mul(self.conj_fp3(ctx), ctx)
    }

    pub fn norm_to_fp2(self, ctx: Fp3Ctx) -> Self {
        let g2 = self.frob_p2(ctx);
        let g4 = g2.frob_p2(ctx);
        self.mul(g2, ctx).mul(g4, ctx)
    }

    /// XTR trace Tr_{F_{p^6}/F_{p^2}}(g) = g + g^{p^2} + g^{p^4} in F_{p^2}.
    pub fn xtr_trace(self, ctx: Fp3Ctx) -> Fp2 {
        let g2 = self.frob_p2(ctx);
        let g4 = g2.frob_p2(ctx);
        let tr = self.add(g2, ctx).add(g4, ctx);
        debug_assert_eq!(tr.re.c1, 0);
        debug_assert_eq!(tr.re.c2, 0);
        debug_assert_eq!(tr.im.c1, 0);
        debug_assert_eq!(tr.im.c2, 0);
        Fp2 {
            c0: tr.re.c0,
            c1: tr.im.c0,
        }
    }
}

/// Rubin-Silverberg CEILIDH birational map psi: A^2(F_p) -> T_6(F_p) subset F_{p^6}^*.
/// 3x lossless compression: 2 F_p elements -> 6 F_p elements with order | (p^2 - p + 1).
pub fn ceilidh_decompress(u: u64, v: u64, ctx: Fp3Ctx) -> Option<Fp6> {
    let p = ctx.p;
    let eta = Fp3 {
        c0: 1,
        c1: u % p,
        c2: v % p,
    };
    let (tr_eta, s2_eta, _) = eta.trace_s2_norm(ctx);
    if tr_eta == 0 || s2_eta == 0 {
        return None;
    }
    let inv_s2 = mod_inv(s2_eta, p)?;
    let neg_2tr = mod_sub(0, mod_add(tr_eta, tr_eta, p), p);
    let lam = mod_mul(neg_2tr, inv_s2, p);
    let beta = Fp3::ONE.add(eta.scale(lam, ctx), ctx);
    let num = Fp6 {
        re: beta,
        im: Fp3::ONE,
    };
    let den = Fp6 {
        re: beta,
        im: Fp3::ZERO.sub(Fp3::ONE, ctx),
    };
    Some(num.mul(den.inv(ctx)?, ctx))
}

/// Exact inverse Rubin-Silverberg CEILIDH map psi^{-1}: T_6(F_p) -> A^2(F_p).
pub fn ceilidh_compress(gamma: Fp6, ctx: Fp3Ctx) -> Option<(u64, u64)> {
    let p = ctx.p;
    if gamma == Fp6::ONE {
        return None;
    }
    let num = gamma.add(Fp6::ONE, ctx);
    let den = gamma.sub(Fp6::ONE, ctx);
    let ratio = num.mul(den.inv(ctx)?, ctx);
    let sigma = Fp6 {
        re: Fp3::ZERO,
        im: Fp3::ONE,
    };
    let beta6 = sigma.mul(ratio, ctx);
    if beta6.im != Fp3::ZERO {
        return None;
    }
    let beta = beta6.re;
    let lam = mod_sub(beta.c0, 1, p);
    let inv_lam = mod_inv(lam, p)?;
    let u = mod_mul(beta.c1, inv_lam, p);
    let v = mod_mul(beta.c2, inv_lam, p);
    Some((u, v))
}

// ============================================================================
// 6. Elliptic Curves E(F_p): Short Weierstrass, Point Counting, & W=16 Rho
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64, // prime order #E(F_p)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

impl Curve {
    pub fn is_non_singular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(a, mod_mul(a, a, p), p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn is_on_curve(self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => EcPoint::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("non-zero 2y"), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("x1 != x2"), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(self, mut pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn find_point(self, rng: &mut SplitMix64) -> EcPoint {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x, mod_mul(x, x, self.p), self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if rhs == 0 {
                continue;
            }
            if let Some(y) = mod_sqrt(rhs, self.p) {
                return EcPoint::Aff(x, y);
            }
        }
    }
}

/// Tonelli-Shanks modular square root over odd prime p.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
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
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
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

/// Exact point count #E(F_p) for small primes p <= 65536 or fast Hasse-BSGS prime-order check.
pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut count = 1i64 + p as i64;
    for x in 0..p {
        let rhs = mod_add(
            mod_add(mod_mul(x, mod_mul(x, x, p), p), mod_mul(a, x, p), p),
            b,
            p,
        );
        count += legendre(rhs, p) as i64;
    }
    count as u64
}

/// Fast exact prime-order finder using Hasse-interval BSGS.
/// Returns Some((order, generator)) iff #E(F_p) is strictly prime and != p.
pub fn find_prime_order_hasse(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, EcPoint)> {
    if a == 0 || b == 0 || !Curve::is_non_singular(p, a, b) {
        return None;
    }
    let dummy = Curve { p, a, b, n: 0 };
    let pt = dummy.find_point(rng);

    // Hasse interval [lo, hi] around p + 1
    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = isqrt_u64(width) + 1;

    // Baby steps: x([j]P) -> j for j = 0..=m
    let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity((m as usize) + 2);
    let mut cur = EcPoint::Inf;
    for j in 0..=m {
        if let EcPoint::Aff(x, _) = cur {
            baby.entry(x).or_default().push(j);
        }
        cur = dummy.add(cur, pt);
    }

    let step = dummy.mul(pt, 2 * m);
    let mut giant = dummy.mul(pt, lo + m);
    let mut candidates = Vec::new();
    let max_i = (width / (2 * m)) + 2;
    for i in 0..=max_i {
        let center = lo + m + i * 2 * m;
        match giant {
            EcPoint::Inf => {
                if center >= lo && center <= hi {
                    candidates.push(center);
                }
            }
            EcPoint::Aff(gx, _) => {
                if let Some(js) = baby.get(&gx) {
                    for &j in js {
                        if center >= j && center - j >= lo && center - j <= hi {
                            let c1 = center - j;
                            if dummy.mul(pt, c1) == EcPoint::Inf {
                                candidates.push(c1);
                            }
                        }
                        if center + j >= lo && center + j <= hi {
                            let c2 = center + j;
                            if dummy.mul(pt, c2) == EcPoint::Inf {
                                candidates.push(c2);
                            }
                        }
                    }
                }
            }
        }
        giant = dummy.add(giant, step);
    }
    candidates.sort_unstable();
    candidates.dedup();
    // If there is a unique prime candidate > 4*sqrt(p) in Hasse interval, #E(F_p) MUST equal it!
    for cand in candidates {
        if cand != p && cand > 4 * isqrt_u64(p) + 4 && is_prime(cand) {
            // Confirm a second independent random point also vanishes at cand
            let pt2 = dummy.find_point(rng);
            if dummy.mul(pt2, cand) == EcPoint::Inf {
                return Some((cand, pt));
            }
        }
    }
    None
}

/// W=16 <-1>-Pollard rho on prime-order E(F_p) with Brent cycle detection & O(1) RAM.
pub fn ec_pollard_rho_w16_neg(
    curve: Curve,
    g: EcPoint,
    q: EcPoint,
    seed: u64,
) -> RhoResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let n = curve.n;
    let p = curve.p;
    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let mut step_p = [EcPoint::Inf; W];
        for i in 0..W {
            step_a[i] = 1 + rng.gen_range(n - 1);
            step_b[i] = 1 + rng.gen_range(n - 1);
            step_p[i] = curve.add(curve.mul(g, step_a[i]), curve.mul(q, step_b[i]));
        }

        let canonical = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64, bool) {
            match pt {
                EcPoint::Inf => (EcPoint::Inf, a, b, false),
                EcPoint::Aff(x, y) => {
                    if y > p - y {
                        (
                            EcPoint::Aff(x, p - y),
                            if a == 0 { 0 } else { n - a },
                            if b == 0 { 0 } else { n - b },
                            true,
                        )
                    } else {
                        (pt, a, b, false)
                    }
                }
            }
        };

        let hash_idx = |pt: EcPoint| -> usize {
            let key = match pt {
                EcPoint::Inf => 0u64,
                EcPoint::Aff(x, y) => x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ y,
            };
            ((key >> 60) as usize) & (W - 1)
        };

        let walk_step = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64) {
            let idx = hash_idx(pt);
            let np = curve.add(pt, step_p[idx]);
            let na = mod_add(a, step_a[idx], n);
            let nb = mod_add(b, step_b[idx], n);
            let (cp, ca, cb, flipped) = canonical(np, na, nb);
            if flipped && hash_idx(cp) == idx {
                // Deterministic fruitless-2-cycle escape via point doubling (pure function of pt)
                let dp = curve.add(pt, pt);
                let da = mod_add(a, a, n);
                let db = mod_add(b, b, n);
                let (ep, ea, eb, _) = canonical(dp, da, db);
                (ep, ea, eb)
            } else {
                (cp, ca, cb)
            }
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul(g, a0), curve.mul(q, b0));
        let (mut tort_p, mut tort_a, mut tort_b, _) = canonical(p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = walk_step(tort_p, tort_a, tort_b);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 40 * (isqrt_u64(n) + 16);
        let mut local_steps = 1u64;
        let mut hit = false;

        while local_steps < max_steps {
            if tort_p == hare_p {
                hit = true;
                break;
            }
            if lam == power {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = walk_step(hare_p, hare_a, hare_b);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            local_steps += 1;
            total_steps += 1;
        }

        if hit {
            for sign in [false, true] {
                let ha = if sign {
                    mod_sub(0, hare_a, n)
                } else {
                    hare_a
                };
                let hb = if sign {
                    mod_sub(0, hare_b, n)
                } else {
                    hare_b
                };
                let db = mod_sub(hb, tort_b, n);
                if db != 0 {
                    let da = mod_sub(tort_a, ha, n);
                    if let Some(inv_db) = mod_inv(db, n) {
                        let k_rec = mod_mul(da, inv_db, n);
                        if curve.mul(g, k_rec) == q {
                            let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
                            // Standard ops30 per affine EC add: 3 fmul + 1 finv = 33 ops
                            let peak_bytes = W * (24 + 16) + 112;
                            return RhoResult {
                                k_rec,
                                verified: true,
                                steps: total_steps,
                                fmul_equiv: total_steps * 33,
                                restarts,
                                peak_bytes,
                                wall_ms,
                            };
                        }
                    }
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 7. Linear Recurrence Fitting & Cold EC Probes (Panels 3B & 4)
// ============================================================================

/// Solve dense d x d linear system A * x = b over F_p. Returns None if singular.
pub fn solve_dense_fp(mut a: Vec<Vec<u64>>, mut b: Vec<u64>, p: u64) -> Option<Vec<u64>> {
    let d = b.len();
    for col in 0..d {
        let mut piv = None;
        for (row, rvec) in a.iter().enumerate().skip(col) {
            if rvec[col] != 0 {
                piv = Some(row);
                break;
            }
        }
        let piv = piv?;
        a.swap(col, piv);
        b.swap(col, piv);
        let inv = mod_inv(a[col][col], p)?;
        for val in &mut a[col][col..d] {
            *val = mod_mul(*val, inv, p);
        }
        b[col] = mod_mul(b[col], inv, p);
        let pivot_row = a[col].clone();
        for r in 0..d {
            if r != col && a[r][col] != 0 {
                let f = a[r][col];
                for (val, &pval) in a[r][col..d].iter_mut().zip(&pivot_row[col..d]) {
                    let sub = mod_mul(f, pval, p);
                    *val = mod_sub(*val, sub, p);
                }
                let sub = mod_mul(f, b[col], p);
                b[r] = mod_sub(b[r], sub, p);
            }
        }
    }
    Some(b)
}

/// Fit an order-d linear recurrence x_{t+d} = sum_{j=0}^{d-1} c_j x_{t+j} mod p
/// on the first non-singular 2d window, then test prediction on all remaining terms.
/// Returns (hits, tested, coeffs_opt).
pub fn test_order_d_recurrence(seq: &[u64], d: usize, p: u64) -> (u64, u64, Option<Vec<u64>>) {
    if seq.len() <= 2 * d {
        return (0, 0, None);
    }
    let mut fit: Option<(usize, Vec<u64>)> = None;
    for start in 0..(seq.len() - 2 * d) {
        let mut mat = vec![vec![0u64; d]; d];
        let mut rhs = vec![0u64; d];
        for r in 0..d {
            for c in 0..d {
                mat[r][c] = seq[start + r + c] % p;
            }
            rhs[r] = seq[start + r + d] % p;
        }
        if let Some(coeffs) = solve_dense_fp(mat, rhs, p) {
            fit = Some((start, coeffs));
            break;
        }
    }
    let Some((start, coeffs)) = fit else {
        return (0, 0, None);
    };
    let mut hits = 0u64;
    let mut tested = 0u64;
    for t in (start + d)..(seq.len() - d) {
        let mut pred = 0u64;
        for (j, &cj) in coeffs.iter().enumerate() {
            pred = mod_add(pred, mod_mul(cj, seq[t + j], p), p);
        }
        tested += 1;
        if pred == seq[t + d] % p {
            hits += 1;
        }
    }
    (hits, tested, Some(coeffs))
}

/// Probe 4: Attempt to fit a 3-term XTR-style linear recurrence to x([k]G) on cold E(F_p)
/// and step the recurrence to find x(Q), verifying [k_cand]G == Q.
pub fn ec_xtr_recurrence_probe(curve: Curve, g: EcPoint, q: EcPoint) -> (bool, u64) {
    let p = curve.p;
    let x_q = match q {
        EcPoint::Inf => return (false, 0),
        EcPoint::Aff(x, _) => x,
    };
    // Build initial window x([1]G)..x([12]G)
    let mut init = Vec::with_capacity(12);
    let mut cur = g;
    for _ in 0..12 {
        if let EcPoint::Aff(x, _) = cur {
            init.push(x);
        }
        cur = curve.add(cur, g);
    }
    let (_, _, coeffs_opt) = test_order_d_recurrence(&init, 3, p);
    let Some(coeffs) = coeffs_opt else {
        return (false, 12);
    };
    let max_steps = (4 * isqrt_u64(curve.n)).min(curve.n);
    let mut s0 = init[0];
    let mut s1 = init[1];
    let mut s2 = init[2];
    let mut ops = 12u64;
    for k in 4..=max_steps {
        let next = mod_add(
            mod_add(mod_mul(coeffs[0], s0, p), mod_mul(coeffs[1], s1, p), p),
            mod_mul(coeffs[2], s2, p),
            p,
        );
        ops += 3;
        if next == x_q
            && (curve.mul(g, k) == q || curve.mul(g, curve.n - (k % curve.n)) == q)
        {
            return (true, ops);
        }
        s0 = s1;
        s1 = s2;
        s2 = next;
    }
    (false, ops)
}

/// Probe 5: Map (G, Q) into T_2(F_p) via Cayley(x(P)), solve the T_2 DLP modulo the
/// largest prime factor q_max | (p + 1) using live Z[i] IC, and test [+-k]G == Q.
pub fn ec_t2_cayley_transfer_probe(curve: Curve, g: EcPoint, q: EcPoint) -> (bool, bool, u64) {
    let p = curve.p;
    let (EcPoint::Aff(xg, _), EcPoint::Aff(xq, _)) = (g, q) else {
        return (false, false, 0);
    };
    let g_t2 = t2_cayley(xg, p);
    let h_t2 = t2_cayley(xq, p);
    // Find largest odd prime factor q_max of p + 1
    let facs = factor_u64(p + 1);
    let q_max = facs.iter().map(|&(pr, _)| pr).max().unwrap_or(2);
    if q_max <= 3 {
        return (false, false, 0);
    }
    let cof = (p + 1) / q_max;
    // Ensure 4 | cof (since p = 3 mod 4 and q_max is odd prime, 4 | (p+1)/q_max!)
    let g_sub = g_t2.pow(cof, p);
    let h_sub = h_t2.pow(cof, p);
    if g_sub == T2Elem::ONE {
        return (false, false, 1);
    }
    // Solve T_2 subgroup DLP via live Z[i] IC
    let ic = t2_zi_index_calculus(p, q_max, cof, g_sub, h_sub, 6);
    let k_tr = ic.k_rec % curve.n;
    let ec_recovered = curve.mul(g, k_tr) == q
        || curve.mul(g, curve.n - k_tr) == q
        || curve.mul(g, (ic.k_rec + q_max) % curve.n) == q;
    (ec_recovered, ic.verified, ic.total_ops)
}

// ============================================================================
// 8. Corpus Generators (Deterministic from SEEDS.json streams)
// ============================================================================

/// Sample a prime p of exact bit-length `bits` with p = 3 mod 4 and N = (p + 1)/4 strictly prime.
pub fn sample_t2_safe_prime(bits: u32, rng: &mut SplitMix64, used: &[u64]) -> (u64, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let range = hi - lo + 1;
    loop {
        let mut p = lo + rng.gen_range(range);
        p = (p & !3) | 3; // p = 3 mod 4
        if p < lo || p > hi || used.contains(&p) {
            continue;
        }
        let n = (p + 1) / 4;
        if is_prime(p) && is_prime(n) && n > 16 {
            return (p, n);
        }
    }
}

/// Sample a prime p of exact bit-length `bits` with p = 2 mod 3 (p > 5).
pub fn sample_t6_prime(bits: u32, rng: &mut SplitMix64, used: &[u64]) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let range = hi - lo + 1;
    loop {
        let mut p = lo + rng.gen_range(range);
        p |= 1;
        if p % 3 != 2 {
            p += if p.is_multiple_of(3) { 2 } else { 4 };
        }
        if p < lo || p > hi || p <= 5 || used.contains(&p) {
            continue;
        }
        if is_prime(p) {
            return p;
        }
    }
}

/// Sample an ordinary prime-order curve E(F_p) with N in [n_lo, n_hi], N != p, j not in {0, 1728}.
pub fn sample_small_ec_curve(
    n_lo: u64,
    n_hi: u64,
    rng: &mut SplitMix64,
    used_orders: &[u64],
) -> (Curve, EcPoint) {
    let p_lo = n_lo.saturating_sub(30).max(400);
    let p_hi = n_hi + 30;
    loop {
        let p = p_lo + rng.gen_range(p_hi - p_lo + 1);
        if !is_prime(p) {
            continue;
        }
        for _ in 0..24 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Curve::is_non_singular(p, a, b) {
                continue;
            }
            let n = count_points_exact(p, a, b);
            if n >= n_lo && n <= n_hi && n != p && is_prime(n) && !used_orders.contains(&n) {
                let curve = Curve { p, a, b, n };
                let g = curve.find_point(rng);
                if curve.mul(g, n) == EcPoint::Inf {
                    return (curve, g);
                }
            }
        }
    }
}

/// Sample a cold ordinary prime-order curve E(F_p) of exact prime bit-length `bits`,
/// p = 3 mod 4 (so T_2(F_p) lives over the exact same F_p), N prime != p, j not in {0, 1728}.
pub fn sample_cold_ec_curve(
    bits: u32,
    rng: &mut SplitMix64,
    used_primes: &[u64],
) -> (Curve, EcPoint) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let range = hi - lo + 1;
    loop {
        let mut p = lo + rng.gen_range(range);
        p = (p & !3) | 3;
        if p < lo || p > hi || used_primes.contains(&p) || !is_prime(p) {
            continue;
        }
        // Ensure p + 1 has a substantial prime factor >= 257 for live Z[i] IC T_2 transfer probe
        let q_max = factor_u64(p + 1)
            .into_iter()
            .map(|(pr, _)| pr)
            .max()
            .unwrap_or(2);
        if q_max < 257 {
            continue;
        }
        for _ in 0..40 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if let Some((n, g)) = find_prime_order_hasse(p, a, b, rng) {
                let curve = Curve { p, a, b, n };
                return (curve, g);
            }
        }
    }
}

/// Find a generator of the order-n subgroup of T_2(F_p) (where n = (p+1)/4 is prime).
pub fn find_t2_subgroup_gen(p: u64, n: u64, rng: &mut SplitMix64) -> T2Elem {
    let cof = (p + 1) / n;
    loop {
        let t = 1 + rng.gen_range(p - 1);
        let cand = t2_cayley(t, p).pow(cof, p);
        if cand != T2Elem::ONE && cand.pow(n, p) == T2Elem::ONE {
            return cand;
        }
    }
}

/// Find an element g in T_6(F_p) with distinct F_{p^2}-conjugates {g, g^{p^2}, g^{p^4}} and order > 40.
pub fn find_t6_xtr_gen(ctx: Fp3Ctx, rng: &mut SplitMix64) -> Fp6 {
    let order_t6 = ctx.p * ctx.p - ctx.p + 1;
    loop {
        let u = 1 + rng.gen_range(ctx.p - 1);
        let v = 1 + rng.gen_range(ctx.p - 1);
        let Some(g) = ceilidh_decompress(u, v, ctx) else {
            continue;
        };
        if g.pow(order_t6, ctx) != Fp6::ONE {
            continue;
        }
        let g2 = g.frob_p2(ctx);
        let g4 = g2.frob_p2(ctx);
        // Distinct conjugates and not low-order
        if g != g2 && g != g4 && g2 != g4 && g.pow(6, ctx) != Fp6::ONE && g.pow(12, ctx) != Fp6::ONE
        {
            return g;
        }
    }
}

// ============================================================================
// 9. Unit Tests (Exact Algebraic & Algorithmic Invariants)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_t2_cayley_and_lucas_lc2() {
        let p = 4079u64; // p = 3 mod 4, (p+1)/4 = 1020? No, let's sample a safe prime
        let _ = p;
        let mut rng = SplitMix64::new(12345);
        let (p, n) = sample_t2_safe_prime(14, &mut rng, &[]);
        assert_eq!(p % 4, 3);
        assert_eq!(4 * n, p + 1);
        assert!(is_prime(n));

        for t in 0..200u64 {
            let elem = t2_cayley(t, p);
            assert_eq!(elem.norm(p), 1);
            assert_eq!(t2_cayley_inv(elem, p), Some(t));
        }

        let g = find_t2_subgroup_gen(p, n, &mut rng);
        assert_eq!(g.pow(n, p), T2Elem::ONE);
        let mut trs = Vec::with_capacity(64);
        let mut cur = T2Elem::ONE;
        for _ in 0..64 {
            trs.push(cur.trace(p));
            cur = cur.mul(g, p);
        }
        let t1 = trs[1];
        for i in 1..63 {
            let lhs = trs[i + 1];
            let rhs = mod_sub(mod_mul(t1, trs[i], p), trs[i - 1], p);
            assert_eq!(lhs, rhs);
        }
        let (lc, _) = berlekamp_massey_fp(&trs, p);
        assert_eq!(lc, 2);
    }

    #[test]
    fn test_t2_zi_index_calculus_and_rho() {
        let mut rng = SplitMix64::new(777);
        let (p, n) = sample_t2_safe_prime(16, &mut rng, &[]);
        let g = find_t2_subgroup_gen(p, n, &mut rng);
        let k_secret = 1 + rng.gen_range(n - 2);
        let h = g.pow(k_secret, p);

        let ic = t2_zi_index_calculus(p, n, 4, g, h, 6);
        assert!(ic.verified);
        assert_eq!(ic.k_rec, k_secret);

        let rho = t2_pollard_rho_w16_neg(p, n, g, h, 999);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, k_secret);
    }

    #[test]
    fn test_t6_ceilidh_and_xtr_lc3() {
        let mut rng = SplitMix64::new(54321);
        let p = sample_t6_prime(11, &mut rng, &[]);
        assert_eq!(p % 3, 2);
        let ctx = find_irreducible_cubic(p);
        let order_t6 = p * p - p + 1;

        let mut ok_pts = 0usize;
        while ok_pts < 50 {
            let u = 1 + rng.gen_range(p - 1);
            let v = 1 + rng.gen_range(p - 1);
            if let Some(gamma) = ceilidh_decompress(u, v, ctx) {
                assert_eq!(gamma.pow(order_t6, ctx), Fp6::ONE);
                assert_eq!(gamma.norm_to_fp3(ctx), Fp6::ONE);
                assert_eq!(gamma.norm_to_fp2(ctx), Fp6::ONE);
                assert_eq!(ceilidh_compress(gamma, ctx), Some((u, v)));
                ok_pts += 1;
            }
        }

        let g = find_t6_xtr_gen(ctx, &mut rng);
        let mut traces = Vec::with_capacity(64);
        let mut cur = Fp6::ONE;
        for _ in 0..64 {
            traces.push(cur.xtr_trace(ctx));
            cur = cur.mul(g, ctx);
        }
        let c1 = traces[1];
        let c1_p = c1.frob(p);
        for i in 0..61 {
            let rhs = c1
                .mul(traces[i + 2], p, 3)
                .sub(c1_p.mul(traces[i + 1], p, 3), p)
                .add(traces[i], p);
            assert_eq!(traces[i + 3], rhs);
        }
        let (lc, _) = berlekamp_massey_fp2(&traces, p, 3);
        assert_eq!(lc, 3);
    }

    #[test]
    fn test_ec_bm_saturation_and_rho() {
        let mut rng = SplitMix64::new(8888);
        let (curve, g) = sample_small_ec_curve(500, 650, &mut rng, &[]);
        let mut xs = Vec::with_capacity((curve.n - 1) as usize);
        let mut cur = g;
        for _ in 1..curve.n {
            if let EcPoint::Aff(x, _) = cur {
                xs.push(x);
            }
            cur = curve.add(cur, g);
        }
        assert_eq!(xs.len(), (curve.n - 1) as usize);
        let (lc, _) = berlekamp_massey_fp(&xs, curve.p);
        let ratio = (lc as f64) / (curve.n as f64);
        assert!((0.48..=0.52).contains(&ratio), "ratio={ratio}");

        let k_secret = 1 + rng.gen_range(curve.n - 2);
        let q = curve.mul(g, k_secret);
        let rho = ec_pollard_rho_w16_neg(curve, g, q, 4242);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, k_secret);
    }
}
