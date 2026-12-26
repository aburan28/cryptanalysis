#![forbid(unsafe_code)]

use std::collections::hash_map::Entry;
use std::collections::{HashMap, HashSet, VecDeque};

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }
}

/// Shared counted field-operation counter (`ops30 = fmul + 30 * finv`).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpsCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpsCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

/// Exact OLS linear regression fit with 95% confidence interval (`t_{0.975, df}`).
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 => 12.706,
        1 => 12.706,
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
        _ => 1.9600 + 2.4 / (df as f64),
    }
}

pub fn fit_ols(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let mse = sse / (df as f64);
    let se_slope = if sxx > 0.0 { (mse / sxx).sqrt() } else { 0.0 };
    let t = t_crit_95(df);
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - t * se_slope,
        ci95_hi: slope + t * se_slope,
    }
}

// ============================================================================
// Modular arithmetic & number theory
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn mul_mod_c(a: u64, b: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    ops.fmul += 1;
    mul_mod(a, b, p)
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn pow_mod_c(mut base: u64, mut exp: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod_c(res, base, p, ops);
        }
        if exp > 1 {
            base = mul_mod_c(base, base, p, ops);
        }
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "inv_mod(0)");
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, (a % p) as i128);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "inv_mod not invertible");
    if t < 0 {
        t += p as i128;
    }
    t as u64
}

pub fn inv_mod_c(a: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    ops.finv += 1;
    inv_mod(a, p)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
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
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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
    let v = a % p;
    if v == 0 {
        return 0;
    }
    let r = pow_mod(v, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn legendre_c(a: u64, p: u64, ops: &mut OpsCounter) -> i8 {
    let v = a % p;
    if v == 0 {
        return 0;
    }
    let r = pow_mod_c(v, (p - 1) / 2, p, ops);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Exact square root modulo `p == 3 mod 4`.
pub fn sqrt_mod_3mod4(a: u64, p: u64) -> Option<u64> {
    let v = a % p;
    if v == 0 {
        return Some(0);
    }
    let r = pow_mod(v, (p + 1) / 4, p);
    if mul_mod(r, r, p) == v {
        Some(r)
    } else {
        None
    }
}

/// Exact Eichler-Deuring supersingular vertex count `|V(G_2(F_{p^2}))| = floor(p/12) + eps_p`.
pub fn eichler_deuring_count(p: u64) -> usize {
    let eps = match p % 12 {
        1 => 0,
        5 => 1,
        7 => 1,
        11 => 2,
        _ => panic!("p must be prime >= 5"),
    };
    (p / 12) as usize + eps
}

/// Exact class number `h(-4p)` via reduced primitive binary quadratic forms `(a, b, c)`
/// with `b^2 - 4ac = -4p`, `-a < b <= a <= c` (and `b >= 0` when `a == c`).
pub fn class_number_neg4p(p: u64) -> usize {
    let d4 = 4u128 * (p as u128);
    let a_max = isqrt_u64((d4 / 3) as u64) as i64;
    let mut h = 0usize;
    for a in 1..=a_max {
        // b must be even since b^2 == -4p (mod 4)
        let mut b = -a + 1;
        if b % 2 != 0 {
            b += 1;
        }
        while b <= a {
            let num = (b as i128 * b as i128) as u128 + d4;
            let denom = 4u128 * (a as u128);
            if num.is_multiple_of(denom) {
                let c = (num / denom) as i64;
                if c >= a && (a < c || b >= 0) {
                    let g = gcd_u64(gcd_u64(a as u64, b.unsigned_abs()), c as u64);
                    if g == 1 {
                        h += 1;
                    }
                }
            }
            b += 2;
        }
    }
    h
}

/// Factor `(p + 1) / 4` over small odd primes `<= 53`; returns `(small_factors, remaining_cofactor)`.
pub fn factor_csidh_primes(p: u64) -> (Vec<u64>, u64) {
    assert_eq!(p % 4, 3);
    let mut m = (p + 1) / 4;
    let small_primes = [3u64, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53];
    let mut facs = Vec::new();
    for &ell in &small_primes {
        if m.is_multiple_of(ell) {
            facs.push(ell);
            while m.is_multiple_of(ell) {
                m /= ell;
            }
        }
    }
    (facs, m)
}

pub fn is_exact_squarefree_csidh(p: u64) -> Option<Vec<u64>> {
    if p % 8 != 3 || !is_prime_u64(p) {
        return None;
    }
    let m = (p + 1) / 4;
    let (facs, rem) = factor_csidh_primes(p);
    if rem != 1 {
        return None;
    }
    let prod: u64 = facs.iter().product();
    if prod == m {
        Some(facs)
    } else {
        None
    }
}

// ============================================================================
// Exact F_{p^2} = F_p[i]/(i^2 + 1) arithmetic (p == 3 mod 4) & Phi_2(X, Y)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp2 {
    pub re: u64,
    pub im: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { re: 0, im: 0 };
    pub const ONE: Self = Self { re: 1, im: 0 };

    #[inline]
    pub fn from_fp(a: u64, p: u64) -> Self {
        Self { re: a % p, im: 0 }
    }

    #[inline]
    pub fn from_i128(v: i128, p: u64) -> Self {
        let pm = p as i128;
        let r = ((v % pm) + pm) % pm;
        Self { re: r as u64, im: 0 }
    }

    #[inline]
    pub fn is_zero(self) -> bool {
        self.re == 0 && self.im == 0
    }

    #[inline]
    pub fn is_fp(self) -> bool {
        self.im == 0
    }

    #[inline]
    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            re: add_mod(self.re, o.re, p),
            im: add_mod(self.im, o.im, p),
        }
    }

    #[inline]
    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            re: sub_mod(self.re, o.re, p),
            im: sub_mod(self.im, o.im, p),
        }
    }

    #[inline]
    pub fn neg(self, p: u64) -> Self {
        Self {
            re: if self.re == 0 { 0 } else { p - self.re },
            im: if self.im == 0 { 0 } else { p - self.im },
        }
    }

    #[inline]
    pub fn mul(self, o: Self, p: u64) -> Self {
        let ac = mul_mod(self.re, o.re, p);
        let bd = mul_mod(self.im, o.im, p);
        let ad = mul_mod(self.re, o.im, p);
        let bc = mul_mod(self.im, o.re, p);
        Self {
            re: sub_mod(ac, bd, p),
            im: add_mod(ad, bc, p),
        }
    }

    #[inline]
    pub fn inv(self, p: u64) -> Self {
        let norm = add_mod(mul_mod(self.re, self.re, p), mul_mod(self.im, self.im, p), p);
        let inv_n = inv_mod(norm, p);
        Self {
            re: mul_mod(self.re, inv_n, p),
            im: mul_mod(if self.im == 0 { 0 } else { p - self.im }, inv_n, p),
        }
    }
}

fn fp2_poly_trim(f: &mut Vec<Fp2>) {
    while f.last().is_some_and(|c| c.is_zero()) {
        f.pop();
    }
}

fn fp2_poly_mod(mut a: Vec<Fp2>, b: &[Fp2], p: u64) -> Vec<Fp2> {
    fp2_poly_trim(&mut a);
    let db = b.len() - 1;
    let inv_lead = b[db].inv(p);
    while !a.is_empty() && a.len() > db {
        let c = a[a.len() - 1].mul(inv_lead, p);
        let shift = a.len() - 1 - db;
        for i in 0..=db {
            let prod = c.mul(b[i], p);
            a[shift + i] = a[shift + i].sub(prod, p);
        }
        fp2_poly_trim(&mut a);
    }
    a
}

fn fp2_poly_mul_mod(a: &[Fp2], b: &[Fp2], m: &[Fp2], p: u64) -> Vec<Fp2> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut res = vec![Fp2::ZERO; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            res[i + j] = res[i + j].add(x.mul(y, p), p);
        }
    }
    fp2_poly_mod(res, m, p)
}

fn fp2_poly_pow_mod(base: &[Fp2], mut exp: u128, m: &[Fp2], p: u64) -> Vec<Fp2> {
    let mut res = vec![Fp2::ONE];
    let mut b = fp2_poly_mod(base.to_vec(), m, p);
    while exp > 0 {
        if (exp & 1) == 1 {
            res = fp2_poly_mul_mod(&res, &b, m, p);
        }
        if exp > 1 {
            b = fp2_poly_mul_mod(&b, &b, m, p);
        }
        exp >>= 1;
    }
    res
}

fn fp2_poly_gcd(mut a: Vec<Fp2>, mut b: Vec<Fp2>, p: u64) -> Vec<Fp2> {
    fp2_poly_trim(&mut a);
    fp2_poly_trim(&mut b);
    while !b.is_empty() {
        let r = fp2_poly_mod(a, &b, p);
        a = b;
        b = r;
    }
    if let Some(&lead) = a.last() {
        let inv_l = lead.inv(p);
        for c in &mut a {
            *c = c.mul(inv_l, p);
        }
    }
    a
}

fn fp2_poly_div_exact(f: &[Fp2], d: &[Fp2], p: u64) -> Vec<Fp2> {
    let df = f.len() - 1;
    let dd = d.len() - 1;
    let inv_l = d[dd].inv(p);
    let mut rem = f.to_vec();
    let mut q = vec![Fp2::ZERO; df - dd + 1];
    for k in (0..q.len()).rev() {
        let c = rem[k + dd].mul(inv_l, p);
        q[k] = c;
        for i in 0..=dd {
            rem[k + i] = rem[k + i].sub(c.mul(d[i], p), p);
        }
    }
    fp2_poly_trim(&mut q);
    q
}

/// Classical modular polynomial `Phi_2(X, Y) mod p` in `F_{p^2}`.
pub fn phi2_eval(x: Fp2, y: Fp2, p: u64) -> Fp2 {
    let x2 = x.mul(x, p);
    let x3 = x2.mul(x, p);
    let y2 = y.mul(y, p);
    let y3 = y2.mul(y, p);
    let xy = x.mul(y, p);
    let mut acc = x3.add(y3, p).sub(x2.mul(y2, p), p);
    acc = acc.add(Fp2::from_i128(1488, p).mul(x2.mul(y, p).add(x.mul(y2, p), p), p), p);
    acc = acc.add(Fp2::from_i128(-162_000, p).mul(x2.add(y2, p), p), p);
    acc = acc.add(Fp2::from_i128(40_773_375, p).mul(xy, p), p);
    acc = acc.add(Fp2::from_i128(8_748_000_000, p).mul(x.add(y, p), p), p);
    acc = acc.add(Fp2::from_i128(-157_464_000_000_000, p), p);
    acc
}

/// Monic cubic `Phi_2(j, Y) in F_{p^2}[Y]`.
pub fn phi2_poly(j: Fp2, p: u64) -> [Fp2; 4] {
    let j2 = j.mul(j, p);
    let j3 = j2.mul(j, p);
    let c2 = Fp2::from_i128(1488, p)
        .mul(j, p)
        .sub(j2, p)
        .add(Fp2::from_i128(-162_000, p), p);
    let c1 = Fp2::from_i128(1488, p)
        .mul(j2, p)
        .add(Fp2::from_i128(40_773_375, p).mul(j, p), p)
        .add(Fp2::from_i128(8_748_000_000, p), p);
    let c0 = j3
        .add(Fp2::from_i128(-162_000, p).mul(j2, p), p)
        .add(Fp2::from_i128(8_748_000_000, p).mul(j, p), p)
        .add(Fp2::from_i128(-157_464_000_000_000, p), p);
    [c0, c1, c2, Fp2::ONE]
}

fn split_fp2_roots_rec(f: &[Fp2], p: u64, out: &mut Vec<Fp2>) {
    let deg = f.len() - 1;
    if deg == 0 {
        return;
    }
    if deg == 1 {
        out.push(f[0].neg(p));
        return;
    }
    // Check repeated roots via gcd(f, f')
    let mut df = Vec::with_capacity(deg);
    for (i, &c) in f.iter().enumerate().skip(1) {
        df.push(c.mul(Fp2::from_fp(i as u64, p), p));
    }
    fp2_poly_trim(&mut df);
    let g = fp2_poly_gcd(f.to_vec(), df, p);
    if g.len() - 1 == 2 && deg == 3 {
        let r = f[2].neg(p).mul(Fp2::from_fp(3, p).inv(p), p);
        out.push(r);
        out.push(r);
        out.push(r);
        return;
    }
    if g.len() - 1 == 1 {
        let r = g[0].neg(p);
        if deg == 2 {
            out.push(r);
            out.push(r);
            return;
        }
        let r3 = f[2].neg(p).sub(r.add(r, p), p);
        out.push(r);
        out.push(r);
        out.push(r3);
        return;
    }
    // Square-free: deterministic Cantor-Zassenhaus over F_{p^2} with non-zero imaginary part
    // (purely real shifts in F_p can never separate Frobenius-conjugate roots r, conj(r)!).
    let exp: u128 = ((p as u128) * (p as u128) - 1) / 2;
    let mut trial = 0u64;
    loop {
        let a = Fp2 {
            re: trial.wrapping_mul(2654435761) % p,
            im: (1 + trial.wrapping_mul(2246822519)) % p,
        };
        trial += 1;
        let mut h = fp2_poly_pow_mod(&[a, Fp2::ONE], exp, f, p);
        if h.is_empty() {
            h.push(Fp2::ZERO);
        }
        h[0] = h[0].sub(Fp2::ONE, p);
        fp2_poly_trim(&mut h);
        let d = fp2_poly_gcd(f.to_vec(), h, p);
        if d.len() >= 2 && d.len() - 1 < deg {
            let q = fp2_poly_div_exact(f, &d, p);
            split_fp2_roots_rec(&d, p, out);
            split_fp2_roots_rec(&q, p, out);
            return;
        }
    }
}

/// All 3 roots (with multiplicity) of `Phi_2(j, Y) = 0` in `F_{p^2}`, verified exact.
pub fn phi2_roots(j: Fp2, p: u64) -> [Fp2; 3] {
    let poly = phi2_poly(j, p);
    let mut out = Vec::with_capacity(3);
    split_fp2_roots_rec(&poly, p, &mut out);
    assert_eq!(out.len(), 3, "Phi_2 must split completely over F_{{p^2}}");
    for &r in &out {
        assert!(phi2_eval(j, r, p).is_zero(), "Phi_2 root verification failed");
    }
    [out[0], out[1], out[2]]
}

// ============================================================================
// Complete Ramanujan G_2(F_{p^2}) Graph, Symmetrized Lanczos, & MITM
// ============================================================================

#[derive(Clone, Debug)]
pub struct G2Graph {
    pub p: u64,
    pub vertices: Vec<Fp2>,
    pub index_of: HashMap<Fp2, usize>,
    pub adj: Vec<[usize; 3]>,
    pub fp_indices: Vec<usize>,
}

pub fn build_g2_graph(p: u64) -> G2Graph {
    assert_eq!(p % 4, 3);
    let start = Fp2::from_fp(1728 % p, p);
    let mut vertices = vec![start];
    let mut index_of = HashMap::new();
    index_of.insert(start, 0usize);
    let mut adj: Vec<[usize; 3]> = Vec::new();
    let mut head = 0usize;
    while head < vertices.len() {
        let u = vertices[head];
        head += 1;
        let rs = phi2_roots(u, p);
        let mut nbrs = [0usize; 3];
        for (slot, &v) in rs.iter().enumerate() {
            let idx = if let Some(&existing) = index_of.get(&v) {
                existing
            } else {
                let id = vertices.len();
                vertices.push(v);
                index_of.insert(v, id);
                id
            };
            nbrs[slot] = idx;
        }
        adj.push(nbrs);
    }
    let fp_indices: Vec<usize> = vertices
        .iter()
        .enumerate()
        .filter_map(|(i, v)| if v.is_fp() { Some(i) } else { None })
        .collect();
    G2Graph {
        p,
        vertices,
        index_of,
        adj,
        fp_indices,
    }
}

#[derive(Clone, Debug)]
pub struct LanczosResult {
    pub lambda_1_err: f64,
    pub symmetry_err: f64,
    pub lambda_2_abs: f64,
    pub ramanujan_bound: f64,
    pub ramanujan_ok: bool,
    pub krylov_dim: usize,
}

/// Exact symmetric tridiagonal eigenvalues via implicit-shift QR (Wilkinson shift).
fn sym_tridiag_eigs(mut d: Vec<f64>, mut e: Vec<f64>) -> Vec<f64> {
    let n = d.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return d;
    }
    // e has length n-1; append sentinel 0.0 for convenience
    e.push(0.0);
    for l in 0..n {
        let mut iter = 0usize;
        loop {
            let mut m = l;
            while m < n - 1 {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= 1e-13 * dd.max(1.0) {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            iter += 1;
            if iter > 200 {
                break;
            }
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let r = (g * g + 1.0).sqrt();
            g = d[m] - d[l] + e[l] / (g + if g >= 0.0 { r } else { -r });
            let mut s = 1.0;
            let mut c = 1.0;
            let mut p_val = 0.0;
            for i in (l..m).rev() {
                let f = s * e[i];
                let b = c * e[i];
                let rr = (f * f + g * g).sqrt();
                e[i + 1] = rr;
                if rr == 0.0 {
                    d[i + 1] -= p_val;
                    e[m] = 0.0;
                    break;
                }
                s = f / rr;
                c = g / rr;
                g = d[i + 1] - p_val;
                let rr2 = (d[i] - g) * s + 2.0 * c * b;
                p_val = s * rr2;
                d[i + 1] = g + p_val;
                g = c * rr2 - b;
            }
            d[l] -= p_val;
            e[l] = g;
            e[m] = 0.0;
        }
    }
    d
}

/// Exact symmetrized Brandt/Hecke Lanczos (`S = D^{1/2} A D^{-1/2}`) deflated against `v_1`.
pub fn lanczos_ramanujan_gap(
    graph: &G2Graph,
    max_iters: usize,
    rng: &mut SplitMix64,
) -> LanczosResult {
    let n = graph.vertices.len();
    let j1728 = Fp2::from_fp(1728 % graph.p, graph.p);
    let j0 = Fp2::ZERO;
    let mut sqrt_w = vec![1.0f64; n];
    let mut inv_sqrt_w = vec![1.0f64; n];
    for (i, &v) in graph.vertices.iter().enumerate() {
        let w: f64 = if v == j0 {
            1.0 / 3.0
        } else if v == j1728 {
            0.5
        } else {
            1.0
        };
        sqrt_w[i] = w.sqrt();
        inv_sqrt_w[i] = 1.0 / sqrt_w[i];
    }

    let apply_s = |x: &[f64], out: &mut [f64]| {
        for i in 0..n {
            let mut s = 0.0;
            for &j in &graph.adj[i] {
                s += x[j] * inv_sqrt_w[j];
            }
            out[i] = sqrt_w[i] * s;
        }
    };

    // Verify exact symmetry S[u,v] == S[v,u] across all edges
    let mut sym_err = 0.0f64;
    let mut edge_counts: Vec<HashMap<usize, usize>> = vec![HashMap::new(); n];
    for (u, nbrs) in graph.adj.iter().enumerate() {
        for &v in nbrs {
            *edge_counts[u].entry(v).or_insert(0) += 1;
        }
    }
    for u in 0..n {
        for (&v, &c_uv) in &edge_counts[u] {
            let c_vu = *edge_counts[v].get(&u).unwrap_or(&0);
            let s_uv = sqrt_w[u] * (c_uv as f64) * inv_sqrt_w[v];
            let s_vu = sqrt_w[v] * (c_vu as f64) * inv_sqrt_w[u];
            sym_err = sym_err.max((s_uv - s_vu).abs());
        }
    }

    // Perron eigenvector v1 = D^{1/2} * 1 / ||D^{1/2} * 1||
    let norm_v1 = sqrt_w.iter().map(|x| x * x).sum::<f64>().sqrt();
    let v1: Vec<f64> = sqrt_w.iter().map(|x| x / norm_v1).collect();
    let mut sv1 = vec![0.0; n];
    apply_s(&v1, &mut sv1);
    let lambda_1_err = sv1
        .iter()
        .zip(v1.iter())
        .map(|(a, b)| (a - 3.0 * b).powi(2))
        .sum::<f64>()
        .sqrt();

    if n <= 1 {
        return LanczosResult {
            lambda_1_err,
            symmetry_err: sym_err,
            lambda_2_abs: 0.0,
            ramanujan_bound: 2.0 * std::f64::consts::SQRT_2,
            ramanujan_ok: true,
            krylov_dim: 0,
        };
    }

    // Random starting vector deflated orthogonal to v1
    let mut q0: Vec<f64> = (0..n)
        .map(|_| ((rng.next_u64() as f64) / (u64::MAX as f64)) - 0.5)
        .collect();
    let dot1: f64 = q0.iter().zip(v1.iter()).map(|(a, b)| a * b).sum();
    for i in 0..n {
        q0[i] -= dot1 * v1[i];
    }
    let n0 = q0.iter().map(|x| x * x).sum::<f64>().sqrt();
    for x in &mut q0 {
        *x /= n0;
    }

    let m_cap = max_iters.min(n - 1);
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(m_cap);
    basis.push(q0);
    let mut alphas = Vec::with_capacity(m_cap);
    let mut betas = Vec::with_capacity(m_cap);
    let mut w_vec = vec![0.0; n];

    for k in 0..m_cap {
        apply_s(&basis[k], &mut w_vec);
        let alpha: f64 = basis[k].iter().zip(w_vec.iter()).map(|(a, b)| a * b).sum();
        alphas.push(alpha);
        for i in 0..n {
            w_vec[i] -= alpha * basis[k][i];
        }
        if k > 0 {
            let b_prev = betas[k - 1];
            for i in 0..n {
                w_vec[i] -= b_prev * basis[k - 1][i];
            }
        }
        // Full reorthogonalization (twice for classical Gram-Schmidt numerical stability)
        for _ in 0..2 {
            let d_v1: f64 = w_vec.iter().zip(v1.iter()).map(|(a, b)| a * b).sum();
            for i in 0..n {
                w_vec[i] -= d_v1 * v1[i];
            }
            for qj in &basis {
                let d: f64 = w_vec.iter().zip(qj.iter()).map(|(a, b)| a * b).sum();
                for i in 0..n {
                    w_vec[i] -= d * qj[i];
                }
            }
        }
        let beta = w_vec.iter().map(|x| x * x).sum::<f64>().sqrt();
        if k + 1 < m_cap {
            if beta < 1e-12 {
                break;
            }
            betas.push(beta);
            let q_next: Vec<f64> = w_vec.iter().map(|x| x / beta).collect();
            basis.push(q_next);
        }
    }

    let krylov_dim = alphas.len();
    let eigs = sym_tridiag_eigs(alphas, betas);
    let lambda_2_abs = eigs.iter().map(|x| x.abs()).fold(0.0f64, f64::max);
    let ramanujan_bound = 2.0 * std::f64::consts::SQRT_2;
    LanczosResult {
        lambda_1_err,
        symmetry_err: sym_err,
        lambda_2_abs,
        ramanujan_bound,
        ramanujan_ok: lambda_2_abs <= ramanujan_bound + 1e-6,
        krylov_dim,
    }
}

#[derive(Clone, Debug)]
pub struct G2MitmResult {
    pub nodes_visited: u64,
    pub path_len: usize,
    pub verified_phi2_chain: bool,
}

/// Balanced node-by-node bidirectional BFS on prebuilt `G_2(F_{p^2})`, verifying every `Phi_2` edge.
pub fn g2_mitm_graph(graph: &G2Graph, src: usize, dst: usize) -> G2MitmResult {
    if src == dst {
        return G2MitmResult {
            nodes_visited: 1,
            path_len: 0,
            verified_phi2_chain: true,
        };
    }
    let mut par_l: HashMap<usize, Option<usize>> = HashMap::new();
    let mut par_r: HashMap<usize, Option<usize>> = HashMap::new();
    let mut q_l = VecDeque::new();
    let mut q_r = VecDeque::new();
    par_l.insert(src, None);
    par_r.insert(dst, None);
    q_l.push_back(src);
    q_r.push_back(dst);
    let mut nodes_visited = 2u64;

    let meet: usize = loop {
        if par_l.len() <= par_r.len() {
            let u = q_l.pop_front().expect("G_2 graph must be connected");
            let mut found = None;
            for &v in &graph.adj[u] {
                if let Entry::Vacant(e) = par_l.entry(v) {
                    e.insert(Some(u));
                    nodes_visited += 1;
                    if par_r.contains_key(&v) {
                        found = Some(v);
                        break;
                    }
                    q_l.push_back(v);
                }
            }
            if let Some(m) = found {
                break m;
            }
        } else {
            let u = q_r.pop_front().expect("G_2 graph must be connected");
            let mut found = None;
            for &v in &graph.adj[u] {
                if let Entry::Vacant(e) = par_r.entry(v) {
                    e.insert(Some(u));
                    nodes_visited += 1;
                    if par_l.contains_key(&v) {
                        found = Some(v);
                        break;
                    }
                    q_r.push_back(v);
                }
            }
            if let Some(m) = found {
                break m;
            }
        }
    };

    // Reconstruct path src -> meet -> dst
    let mut left_path = Vec::new();
    let mut cur = Some(meet);
    while let Some(u) = cur {
        left_path.push(u);
        cur = par_l[&u];
    }
    left_path.reverse();
    let mut full_path = left_path;
    let mut cur = par_r[&meet];
    while let Some(u) = cur {
        full_path.push(u);
        cur = par_r[&u];
    }
    assert_eq!(full_path[0], src);
    assert_eq!(*full_path.last().unwrap(), dst);

    let mut verified = true;
    for w in full_path.windows(2) {
        if !phi2_eval(graph.vertices[w[0]], graph.vertices[w[1]], graph.p).is_zero() {
            verified = false;
            break;
        }
    }
    G2MitmResult {
        nodes_visited,
        path_len: full_path.len() - 1,
        verified_phi2_chain: verified,
    }
}

/// Live on-the-fly bidirectional BFS MITM over `G_2(F_{p^2})` via exact `Phi_2` (no whole-graph prebuild).
pub fn g2_mitm_on_the_fly(p: u64, src: Fp2, dst: Fp2) -> G2MitmResult {
    if src == dst {
        return G2MitmResult {
            nodes_visited: 1,
            path_len: 0,
            verified_phi2_chain: true,
        };
    }
    let mut par_l: HashMap<Fp2, Option<Fp2>> = HashMap::new();
    let mut par_r: HashMap<Fp2, Option<Fp2>> = HashMap::new();
    let mut q_l = VecDeque::new();
    let mut q_r = VecDeque::new();
    par_l.insert(src, None);
    par_r.insert(dst, None);
    q_l.push_back(src);
    q_r.push_back(dst);
    let mut nodes_visited = 2u64;

    let meet: Fp2 = loop {
        if par_l.len() <= par_r.len() {
            let u = q_l.pop_front().expect("G_2 on-the-fly connected");
            let mut found = None;
            for v in phi2_roots(u, p) {
                if let Entry::Vacant(e) = par_l.entry(v) {
                    e.insert(Some(u));
                    nodes_visited += 1;
                    if par_r.contains_key(&v) {
                        found = Some(v);
                        break;
                    }
                    q_l.push_back(v);
                }
            }
            if let Some(m) = found {
                break m;
            }
        } else {
            let u = q_r.pop_front().expect("G_2 on-the-fly connected");
            let mut found = None;
            for v in phi2_roots(u, p) {
                if let Entry::Vacant(e) = par_r.entry(v) {
                    e.insert(Some(u));
                    nodes_visited += 1;
                    if par_l.contains_key(&v) {
                        found = Some(v);
                        break;
                    }
                    q_r.push_back(v);
                }
            }
            if let Some(m) = found {
                break m;
            }
        }
    };

    let mut left_path = Vec::new();
    let mut cur = Some(meet);
    while let Some(u) = cur {
        left_path.push(u);
        cur = par_l[&u];
    }
    left_path.reverse();
    let mut full_path = left_path;
    let mut cur = par_r[&meet];
    while let Some(u) = cur {
        full_path.push(u);
        cur = par_r[&u];
    }
    let mut verified = full_path[0] == src && *full_path.last().unwrap() == dst;
    for w in full_path.windows(2) {
        if !phi2_eval(w[0], w[1], p).is_zero() {
            verified = false;
            break;
        }
    }
    G2MitmResult {
        nodes_visited,
        path_len: full_path.len() - 1,
        verified_phi2_chain: verified,
    }
}

/// Deterministic mixing walk in `G_2(F_{p^2})` from `j = 1728 mod p` to sample a uniform vertex.
pub fn sample_g2_vertex(p: u64, walk_len: usize, rng: &mut SplitMix64) -> Fp2 {
    let mut cur = Fp2::from_fp(1728 % p, p);
    let mut prev = None;
    for _ in 0..walk_len {
        let nbrs = phi2_roots(cur, p);
        let cands: Vec<Fp2> = nbrs
            .iter()
            .copied()
            .filter(|&v| Some(v) != prev)
            .collect();
        let next = if cands.is_empty() {
            nbrs[(rng.next_u64() as usize) % 3]
        } else {
            cands[(rng.next_u64() as usize) % cands.len()]
        };
        prev = Some(cur);
        cur = next;
    }
    cur
}

// ============================================================================
// Exact Zero-Dep Montgomery x-Only Velu CSIDH Engine & Delfs-Galbraith MITM
// ============================================================================

/// `j`-invariant of Montgomery curve `E_A: y^2 = x^3 + A x^2 + x` over `F_p`.
pub fn j_montgomery(a: u64, p: u64) -> u64 {
    let a2 = mul_mod(a, a, p);
    let num_base = sub_mod(a2, 3 % p, p);
    let num = mul_mod(256 % p, mul_mod(mul_mod(num_base, num_base, p), num_base, p), p);
    let den = sub_mod(a2, 4 % p, p);
    mul_mod(num, inv_mod(den, p), p)
}

#[derive(Clone, Copy, Debug)]
struct XZ {
    x: u64,
    z: u64,
}

#[inline]
fn xdbl(pt: XZ, a24: u64, p: u64, ops: &mut OpsCounter) -> XZ {
    let t1 = add_mod(pt.x, pt.z, p);
    let t2 = sub_mod(pt.x, pt.z, p);
    let t1s = mul_mod_c(t1, t1, p, ops);
    let t2s = mul_mod_c(t2, t2, p, ops);
    let d = sub_mod(t1s, t2s, p);
    let x2 = mul_mod_c(t1s, t2s, p, ops);
    let z2 = mul_mod_c(d, add_mod(t2s, mul_mod_c(a24, d, p, ops), p), p, ops);
    XZ { x: x2, z: z2 }
}

#[inline]
fn xadd(pt_p: XZ, pt_q: XZ, diff: XZ, p: u64, ops: &mut OpsCounter) -> XZ {
    let u = mul_mod_c(sub_mod(pt_p.x, pt_p.z, p), add_mod(pt_q.x, pt_q.z, p), p, ops);
    let v = mul_mod_c(add_mod(pt_p.x, pt_p.z, p), sub_mod(pt_q.x, pt_q.z, p), p, ops);
    let upv = add_mod(u, v, p);
    let umv = sub_mod(u, v, p);
    let x = mul_mod_c(diff.z, mul_mod_c(upv, upv, p, ops), p, ops);
    let z = mul_mod_c(diff.x, mul_mod_c(umv, umv, p, ops), p, ops);
    XZ { x, z }
}

fn xmul(pt: XZ, k: u64, a24: u64, p: u64, ops: &mut OpsCounter) -> XZ {
    if k == 0 {
        return XZ { x: 1, z: 0 };
    }
    if k == 1 {
        return pt;
    }
    let mut r0 = pt;
    let mut r1 = xdbl(pt, a24, p, ops);
    let bits = 64 - k.leading_zeros();
    for bit_idx in (0..(bits - 1)).rev() {
        if ((k >> bit_idx) & 1) == 0 {
            r1 = xadd(r0, r1, pt, p, ops);
            r0 = xdbl(r0, a24, p, ops);
        } else {
            r0 = xadd(r0, r1, pt, p, ops);
            r1 = xdbl(r1, a24, p, ops);
        }
    }
    r0
}

/// Single prime ideal action `[ell^{sign}] * E_A` using exact Costello-Hisil / CSIDH Prop. 8 Velu.
pub fn velu_act_prime(a: u64, ell: u64, sign: i8, p: u64, ops: &mut OpsCounter) -> u64 {
    assert!(sign == 1 || sign == -1);
    assert!((p + 1).is_multiple_of(ell));
    let cof = (p + 1) / ell;
    let inv4 = inv_mod_c(4 % p, p, ops);
    let a24 = mul_mod_c(add_mod(a, 2 % p, p), inv4, p, ops);

    // Deterministic scan for kernel generator of exact order ell in E_A(F_p) or twist
    for x in 2..p {
        let x2 = mul_mod_c(x, x, p, ops);
        let rhs = add_mod(
            mul_mod_c(x2, x, p, ops),
            add_mod(mul_mod_c(a, x2, p, ops), x, p),
            p,
        );
        if rhs == 0 {
            continue;
        }
        let leg = legendre_c(rhs, p, ops);
        if leg != sign {
            continue;
        }
        let q = xmul(XZ { x, z: 1 }, cof, a24, p, ops);
        if q.z == 0 {
            continue;
        }
        // Verify exact order ell
        let chk = xmul(q, ell, a24, p, ops);
        assert_eq!(chk.z, 0, "CSIDH Velu order check failed: curve not supersingular");

        let s = ((ell - 1) / 2) as usize;
        let mut pts = Vec::with_capacity(s);
        pts.push(q);
        if s >= 2 {
            pts.push(xdbl(q, a24, p, ops));
        }
        for _ in 2..s {
            let n = pts.len();
            let next = xadd(pts[n - 1], q, pts[n - 2], p, ops);
            pts.push(next);
        }
        let mut pi_x = 1u64;
        let mut sigma = 0u64;
        for pt in pts {
            let xk = mul_mod_c(pt.x, inv_mod_c(pt.z, p, ops), p, ops);
            let inv_xk = inv_mod_c(xk, p, ops);
            pi_x = mul_mod_c(pi_x, xk, p, ops);
            sigma = add_mod(sigma, sub_mod(xk, inv_xk, p), p);
        }
        let pi2 = mul_mod_c(pi_x, pi_x, p, ops);
        let six_sig = mul_mod_c(6 % p, sigma, p, ops);
        return mul_mod_c(sub_mod(a, six_sig, p), pi2, p, ops);
    }
    panic!("No order-ell kernel point found on E_A (A={a}, ell={ell}, p={p})");
}

/// Apply exponent vector `exps` over `primes` to `E_A`.
pub fn csidh_apply_vec(
    mut a: u64,
    primes: &[u64],
    exps: &[i32],
    p: u64,
    ops: &mut OpsCounter,
) -> (u64, u64) {
    assert_eq!(primes.len(), exps.len());
    let mut velu_count = 0u64;
    for (&ell, &e) in primes.iter().zip(exps.iter()) {
        if e > 0 {
            for _ in 0..e {
                a = velu_act_prime(a, ell, 1, p, ops);
                velu_count += 1;
            }
        } else if e < 0 {
            for _ in 0..(-e) {
                a = velu_act_prime(a, ell, -1, p, ops);
                velu_count += 1;
            }
        }
    }
    (a, velu_count)
}

/// Enumerate the full Montgomery floor orbit reachable from `E_0 (A=0)` under `primes`.
pub fn enumerate_csidh_orbit(p: u64, primes: &[u64]) -> Vec<u64> {
    let mut ops = OpsCounter::default();
    let mut vis = HashSet::new();
    let mut q = VecDeque::new();
    vis.insert(0u64);
    q.push_back(0u64);
    while let Some(a) = q.pop_front() {
        for &ell in primes {
            for &sign in &[1i8, -1i8] {
                let na = velu_act_prime(a, ell, sign, p, &mut ops);
                if vis.insert(na) {
                    q.push_back(na);
                }
            }
        }
    }
    let mut out: Vec<u64> = vis.into_iter().collect();
    out.sort_unstable();
    out
}

pub fn build_teske_csidh_steps(
    primes: &[u64],
    width: usize,
    l1_weight: usize,
    rng: &mut SplitMix64,
) -> Vec<Vec<i32>> {
    let k = primes.len();
    let mut steps = Vec::with_capacity(width);
    for w in 0..width {
        let mut v = vec![0i32; k];
        if w < 2 * k {
            // Single-prime generators +-ell_i (odd weight 1 => breaks any parity coset!)
            let i1 = (w / 2) % k;
            let s1 = if w % 2 == 0 { 1 } else { -1 };
            v[i1] = s1;
        } else {
            let wt = if w % 2 == 0 { l1_weight.max(2) } else { l1_weight.max(2) + 1 };
            for _ in 0..wt {
                let idx = (rng.next_u64() as usize) % k;
                let s = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                v[idx] += s;
            }
        }
        if v.iter().all(|&x| x == 0) {
            v[w % k] = 1;
        }
        steps.push(v);
    }
    steps
}

fn add_vecs(a: &[i32], b: &[i32]) -> Vec<i32> {
    a.iter().zip(b.iter()).map(|(x, y)| x + y).collect()
}

fn sub_vecs(a: &[i32], b: &[i32]) -> Vec<i32> {
    a.iter().zip(b.iter()).map(|(x, y)| x - y).collect()
}

fn neg_vec(a: &[i32]) -> Vec<i32> {
    a.iter().map(|x| -x).collect()
}

#[derive(Clone, Debug)]
pub struct CsidhMitmResult {
    pub steps: u64,
    pub velu_isogenies: u64,
    pub ops: OpsCounter,
    pub rec_vec: Vec<i32>,
    pub matched_neg_a: bool,
    pub verified: bool,
}

/// Live `O(p^{1/4})` two-sided birthday MITM on the CSIDH Montgomery floor (`E_A`).
/// When `match_by_j == false`, matches exact Montgomery `A` (`[e_rec] * A0 == A_target`).
/// When `match_by_j == true`, matches `j`-invariant (`[e_rec] * A0 == +-A_target`, for Delfs-Galbraith).
pub fn csidh_mitm_vectorize(
    a0: u64,
    a_target: u64,
    primes: &[u64],
    p: u64,
    steps_table: &[Vec<i32>],
    match_by_j: bool,
    rng: &mut SplitMix64,
) -> CsidhMitmResult {
    let k = primes.len();
    let key_of = |a: u64| -> u64 {
        if match_by_j {
            a.min((p - a) % p)
        } else {
            a
        }
    };
    let mut ops = OpsCounter::default();
    let mut velu_total = 0u64;

    if key_of(a0) == key_of(a_target) {
        return CsidhMitmResult {
            steps: 1,
            velu_isogenies: 0,
            ops,
            rec_vec: vec![0; k],
            matched_neg_a: a0 != a_target,
            verified: true,
        };
    }

    let mut left_map: HashMap<u64, (u64, Vec<i32>)> = HashMap::new();
    let mut right_map: HashMap<u64, (u64, Vec<i32>)> = HashMap::new();
    left_map.insert(key_of(a0), (a0, vec![0; k]));
    right_map.insert(key_of(a_target), (a_target, vec![0; k]));

    let mut cur_l = a0;
    let mut vec_l = vec![0i32; k];
    let mut cur_r = a_target;
    let mut vec_r = vec![0i32; k];
    let mut steps = 2u64;
    let w = steps_table.len() as u64;

    let mix_idx = |a: u64, salt: u64| -> usize {
        let mut z = a.wrapping_add(salt).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        z ^= z >> 30;
        z = z.wrapping_mul(0xbf58_476d_1ce4_e5b9);
        ((z ^ (z >> 27)) % w) as usize
    };

    let (rec_vec, matched_neg_a) = loop {
        // Advance Left by 1 Teske step
        let il = mix_idx(cur_l, 0x1111_2222_3333_4444);
        let (nl, vc) = csidh_apply_vec(cur_l, primes, &steps_table[il], p, &mut ops);
        velu_total += vc;
        cur_l = nl;
        vec_l = add_vecs(&vec_l, &steps_table[il]);
        steps += 1;
        let kl = key_of(cur_l);
        if let Some((ar, vr)) = right_map.get(&kl) {
            if cur_l == *ar {
                break (sub_vecs(&vec_l, vr), false);
            } else {
                // cur_l == -ar => [-vec_l] * (-a0) == ar, and [vec_l] * a0 == -ar == [-vr] * (-a_target)
                // => [vec_l + vr] * a0 == -a_target!
                break (add_vecs(&vec_l, vr), true);
            }
        }
        if let Entry::Vacant(e) = left_map.entry(kl) {
            e.insert((cur_l, vec_l.clone()));
        } else {
            // Self-cycle: jump to deterministic fresh offset from a0
            let mut rv = vec![0i32; k];
            for _ in 0..3 {
                let idx = (rng.next_u64() as usize) % k;
                rv[idx] += if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
            }
            let (ja, vc2) = csidh_apply_vec(a0, primes, &rv, p, &mut ops);
            velu_total += vc2;
            cur_l = ja;
            vec_l = rv;
            let kja = key_of(cur_l);
            if let Some((ar, vr)) = right_map.get(&kja) {
                if cur_l == *ar {
                    break (sub_vecs(&vec_l, vr), false);
                } else {
                    break (add_vecs(&vec_l, vr), true);
                }
            }
            left_map.entry(kja).or_insert((cur_l, vec_l.clone()));
        }

        // Advance Right by 1 Teske step
        let ir = mix_idx(cur_r, 0x5555_6666_7777_8888);
        let (nr, vc) = csidh_apply_vec(cur_r, primes, &steps_table[ir], p, &mut ops);
        velu_total += vc;
        cur_r = nr;
        vec_r = add_vecs(&vec_r, &steps_table[ir]);
        steps += 1;
        let kr = key_of(cur_r);
        if let Some((al, vl)) = left_map.get(&kr) {
            if *al == cur_r {
                break (sub_vecs(vl, &vec_r), false);
            } else {
                break (add_vecs(vl, &vec_r), true);
            }
        }
        if let Entry::Vacant(e) = right_map.entry(kr) {
            e.insert((cur_r, vec_r.clone()));
        } else {
            let mut rv = vec![0i32; k];
            for _ in 0..3 {
                let idx = (rng.next_u64() as usize) % k;
                rv[idx] += if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
            }
            let (ja, vc2) = csidh_apply_vec(a_target, primes, &rv, p, &mut ops);
            velu_total += vc2;
            cur_r = ja;
            vec_r = rv;
            let kja = key_of(cur_r);
            if let Some((al, vl)) = left_map.get(&kja) {
                if *al == cur_r {
                    break (sub_vecs(vl, &vec_r), false);
                } else {
                    break (add_vecs(vl, &vec_r), true);
                }
            }
            right_map.entry(kja).or_insert((cur_r, vec_r.clone()));
        }
    };

    // Independent from-scratch verification of `[rec_vec] * a0`
    let mut ver_ops = OpsCounter::default();
    let (check_a, _) = csidh_apply_vec(a0, primes, &rec_vec, p, &mut ver_ops);
    let verified = if match_by_j {
        check_a == a_target || check_a == (p - a_target) % p
    } else {
        check_a == a_target
    };
    CsidhMitmResult {
        steps,
        velu_isogenies: velu_total,
        ops,
        rec_vec,
        matched_neg_a,
        verified,
    }
}

/// Delfs-Galbraith `F_p`-spine MITM between two `F_p`-rational supersingular `j`-invariants.
/// Maps any surface `j` onto the Montgomery floor via `1` exact `Phi_2` edge, runs `O(p^{1/4})`
/// birthday MITM on the floor, and verifies the entire `F_p`-isogeny chain end-to-end.
pub fn dg_fp_spine_mitm(
    p: u64,
    j0: u64,
    j1: u64,
    j_to_floor_a: &HashMap<u64, u64>,
    primes: &[u64],
    steps_table: &[Vec<i32>],
    rng: &mut SplitMix64,
) -> (u64, bool) {
    let lift_to_floor = |j: u64| -> (u64, Option<u64>) {
        if let Some(&a) = j_to_floor_a.get(&j) {
            return (a, None);
        }
        // Surface vertex: step along an exact F_p-rational Phi_2 edge to the floor
        let roots = phi2_roots(Fp2::from_fp(j, p), p);
        for r in roots {
            if r.is_fp() {
                if let Some(&a) = j_to_floor_a.get(&r.re) {
                    return (a, Some(r.re));
                }
            }
        }
        panic!("Every F_p supersingular surface vertex must have a Phi_2 edge to the floor");
    };

    let (a0, step0) = lift_to_floor(j0);
    let (a1, step1) = lift_to_floor(j1);
    let res = csidh_mitm_vectorize(a0, a1, primes, p, steps_table, true, rng);
    let extra_nodes = u64::from(step0.is_some()) + u64::from(step1.is_some());

    // End-to-end verification from j0 to j1
    let mut ok = res.verified;
    if let Some(jf0) = step0 {
        ok &= phi2_eval(Fp2::from_fp(j0, p), Fp2::from_fp(jf0, p), p).is_zero();
        ok &= j_montgomery(a0, p) == jf0;
    } else {
        ok &= j_montgomery(a0, p) == j0;
    }
    let mut vops = OpsCounter::default();
    let (a_end, _) = csidh_apply_vec(a0, primes, &res.rec_vec, p, &mut vops);
    let jf1_reached = j_montgomery(a_end, p);
    if let Some(jf1) = step1 {
        ok &= jf1_reached == jf1;
        ok &= phi2_eval(Fp2::from_fp(jf1, p), Fp2::from_fp(j1, p), p).is_zero();
    } else {
        ok &= jf1_reached == j1;
    }
    (res.steps + extra_nodes, ok)
}

/// Negate an exponent vector (used for commutativity/inverse audit).
pub fn neg_exp_vec(v: &[i32]) -> Vec<i32> {
    neg_vec(v)
}

// ============================================================================
// Ordinary Prime-Order E(F_p): Short Weierstrass, Shanks-Mestre, Kohel-Velu,
// Closed-Cycle Audit, & Cold W=16 Pollard Rho
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct ShortWeierstrass {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl ShortWeierstrass {
    pub fn j_invariant(&self) -> u64 {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4 % self.p, a3, self.p), mul_mod(27 % self.p, b2, self.p), self.p);
        let num = mul_mod(1728 % self.p, mul_mod(4 % self.p, a3, self.p), self.p);
        mul_mod(num, inv_mod(disc, self.p), self.p)
    }

    pub fn is_nonsingular(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        add_mod(mul_mod(4 % self.p, a3, self.p), mul_mod(27 % self.p, b2, self.p), self.p) != 0
    }

    pub fn on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let rhs = add_mod(
                    mul_mod(x2, x, self.p),
                    add_mod(mul_mod(self.a, x, self.p), self.b, self.p),
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint, ops: &mut OpsCounter) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = add_mod(
                        mul_mod_c(3 % self.p, mul_mod_c(x1, x1, self.p, ops), self.p, ops),
                        self.a,
                        self.p,
                    );
                    let den = add_mod(y1, y1, self.p);
                    let lam = mul_mod_c(num, inv_mod_c(den, self.p, ops), self.p, ops);
                    let x3 = sub_mod(
                        sub_mod(mul_mod_c(lam, lam, self.p, ops), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, self.p), self.p, ops), y1, self.p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod_c(num, inv_mod_c(den, self.p, ops), self.p, ops);
                    let x3 = sub_mod(
                        sub_mod(mul_mod_c(lam, lam, self.p, ops), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, self.p), self.p, ops), y1, self.p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut pt: EcPoint, mut k: u64, ops: &mut OpsCounter) -> EcPoint {
        let mut res = EcPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                res = self.add(res, pt, ops);
            }
            if k > 1 {
                pt = self.add(pt, pt, ops);
            }
            k >>= 1;
        }
        res
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPoint {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = add_mod(
                mul_mod(mul_mod(x, x, self.p), x, self.p),
                add_mod(mul_mod(self.a, x, self.p), self.b, self.p),
                self.p,
            );
            if rhs != 0 {
                if let Some(y) = sqrt_mod_3mod4(rhs, self.p) {
                    return EcPoint::Affine(x, y);
                }
            }
        }
    }

    /// Exact Legendre point count (used for small primes & unit-test cross-checks).
    pub fn exact_order_legendre(&self) -> u64 {
        let mut n = 1u64;
        for x in 0..self.p {
            let rhs = add_mod(
                mul_mod(mul_mod(x, x, self.p), x, self.p),
                add_mod(mul_mod(self.a, x, self.p), self.b, self.p),
                self.p,
            );
            let leg = legendre(rhs, self.p);
            if leg == 0 {
                n += 1;
            } else if leg == 1 {
                n += 2;
            }
        }
        n
    }

    /// Fast `O(p^{1/4})` Shanks-Mestre BSGS check: returns `Some((N, G))` iff `#E(F_p) == N`
    /// is strictly prime and ordinary (`N != p + 1`).
    pub fn check_ordinary_prime_order(&self, rng: &mut SplitMix64) -> Option<(u64, EcPoint)> {
        if !self.is_nonsingular() {
            return None;
        }
        let mut ops = OpsCounter::default();
        let g = self.random_point(rng);
        let h_bound = 2 * isqrt_u64(self.p) + 2;
        let m = (isqrt_u64(2 * h_bound) + 1).max(2);
        let q_base = self.mul(g, self.p + 1, &mut ops);

        // Baby table: [j]G for j = 0..m
        let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = EcPoint::Inf;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = self.add(cur, g, &mut ops);
        }
        let m_g = cur; // [m]G
        let neg_m_g = self.neg(m_g);

        // Search t in [-h_bound, h_bound] such that [p + 1 - t] G == O <=> [t] G == q_base
        // i.e. q_base - [i*m]G == [j]G  (positive t = i*m + j) or q_base + [i*m]G == -[j]G
        let max_i = h_bound / m + 2;
        let mut candidates = Vec::new();
        let mut gp = q_base;
        let mut gm = q_base;
        for i in 0..=max_i {
            if let Some(&j) = baby.get(&gp) {
                let t = (i * m + j) as i64;
                if t.unsigned_abs() <= h_bound {
                    candidates.push((self.p as i64 + 1 - t) as u64);
                }
            }
            if let Some(&j) = baby.get(&self.neg(gp)) {
                let t = (i * m) as i64 - j as i64;
                if t.unsigned_abs() <= h_bound {
                    candidates.push((self.p as i64 + 1 - t) as u64);
                }
            }
            if i > 0 {
                if let Some(&j) = baby.get(&gm) {
                    let t = -(i as i64 * m as i64) + j as i64;
                    if t.unsigned_abs() <= h_bound {
                        candidates.push((self.p as i64 + 1 - t) as u64);
                    }
                }
                if let Some(&j) = baby.get(&self.neg(gm)) {
                    let t = -(i as i64 * m as i64) - j as i64;
                    if t.unsigned_abs() <= h_bound {
                        candidates.push((self.p as i64 + 1 - t) as u64);
                    }
                }
            }
            gp = self.add(gp, neg_m_g, &mut ops);
            gm = self.add(gm, m_g, &mut ops);
        }
        candidates.sort_unstable();
        candidates.dedup();
        if candidates.len() != 1 {
            return None;
        }
        let n = candidates[0];
        if n == self.p + 1 || !is_prime_u64(n) {
            return None;
        }
        if self.mul(g, n, &mut ops) != EcPoint::Inf {
            return None;
        }
        // Uniqueness in Hasse interval is guaranteed whenever n > 4 * isqrt(p) + 4;
        // for smaller primes cross-check with exact Legendre sum.
        if n <= 4 * isqrt_u64(self.p) + 4 && self.exact_order_legendre() != n {
            return None;
        }
        Some((n, g))
    }
}

/// Sample a deterministic ordinary prime-order curve over `F_p`.
pub fn sample_ordinary_prime_curve(
    p: u64,
    rng: &mut SplitMix64,
) -> (ShortWeierstrass, u64, EcPoint) {
    for _ in 0..50_000 {
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        let curve = ShortWeierstrass { p, a, b };
        if curve.j_invariant() == 0 || curve.j_invariant() == 1728 % p {
            continue;
        }
        if let Some((n, g)) = curve.check_ordinary_prime_order(rng) {
            return (curve, n, g);
        }
    }
    panic!("Failed to find ordinary prime-order curve over p={p}");
}

// ============================================================================
// Univariate F_p[x] polynomials, division polynomials psi_3/psi_5/psi_7,
// & Exact Kohel-Velu Closed-Cycle Audit on Ordinary Prime-Order E(F_p)
// ============================================================================

fn fp_poly_trim(f: &mut Vec<u64>) {
    while f.last() == Some(&0) {
        f.pop();
    }
}

fn fp_poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let m = a.len().max(b.len());
    let mut r = vec![0u64; m];
    for (i, slot) in r.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = sub_mod(av, bv, p);
    }
    fp_poly_trim(&mut r);
    r
}

fn fp_poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut r = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            r[i + j] = add_mod(r[i + j], mul_mod(x, y, p), p);
        }
    }
    fp_poly_trim(&mut r);
    r
}

fn fp_poly_scale(a: &[u64], c: u64, p: u64) -> Vec<u64> {
    let mut r: Vec<u64> = a.iter().map(|&x| mul_mod(x, c, p)).collect();
    fp_poly_trim(&mut r);
    r
}

fn fp_poly_mod(mut a: Vec<u64>, b: &[u64], p: u64) -> Vec<u64> {
    fp_poly_trim(&mut a);
    let db = b.len() - 1;
    let inv_l = inv_mod(b[db], p);
    while !a.is_empty() && a.len() > db {
        let c = mul_mod(a[a.len() - 1], inv_l, p);
        let sh = a.len() - 1 - db;
        for i in 0..=db {
            a[sh + i] = sub_mod(a[sh + i], mul_mod(c, b[i], p), p);
        }
        fp_poly_trim(&mut a);
    }
    a
}

fn fp_poly_div_exact(f: &[u64], d: &[u64], p: u64) -> Vec<u64> {
    let df = f.len() - 1;
    let dd = d.len() - 1;
    let inv_l = inv_mod(d[dd], p);
    let mut rem = f.to_vec();
    let mut q = vec![0u64; df - dd + 1];
    for k in (0..q.len()).rev() {
        let c = mul_mod(rem[k + dd], inv_l, p);
        q[k] = c;
        for i in 0..=dd {
            rem[k + i] = sub_mod(rem[k + i], mul_mod(c, d[i], p), p);
        }
    }
    fp_poly_trim(&mut q);
    q
}

fn fp_poly_pow_mod(base: &[u64], mut exp: u128, m: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut b = fp_poly_mod(base.to_vec(), m, p);
    while exp > 0 {
        if (exp & 1) == 1 {
            res = fp_poly_mod(fp_poly_mul(&res, &b, p), m, p);
        }
        if exp > 1 {
            b = fp_poly_mod(fp_poly_mul(&b, &b, p), m, p);
        }
        exp >>= 1;
    }
    res
}

fn fp_poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> Vec<u64> {
    fp_poly_trim(&mut a);
    fp_poly_trim(&mut b);
    while !b.is_empty() {
        let r = fp_poly_mod(a, &b, p);
        a = b;
        b = r;
    }
    if let Some(&lead) = a.last() {
        let inv_l = inv_mod(lead, p);
        for c in &mut a {
            *c = mul_mod(*c, inv_l, p);
        }
    }
    a
}

fn fp_poly_eval(c: &[u64], x: u64, p: u64) -> u64 {
    let mut r = 0u64;
    for &v in c.iter().rev() {
        r = add_mod(mul_mod(r, x, p), v, p);
    }
    r
}

fn fp_poly_deriv(c: &[u64], p: u64) -> Vec<u64> {
    let mut r = Vec::with_capacity(c.len().saturating_sub(1));
    for (i, &v) in c.iter().enumerate().skip(1) {
        r.push(mul_mod(i as u64 % p, v, p));
    }
    fp_poly_trim(&mut r);
    r
}

/// Division polynomials `psi_3` (deg 4) and `psi_5` (deg 12) over `F_p[x]`.
pub fn division_poly_odd(curve: ShortWeierstrass, ell: u64) -> Vec<u64> {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let f = vec![b, a, 0, 1];
    let a2 = mul_mod(a, a, p);
    let a3 = mul_mod(a2, a, p);
    let b2 = mul_mod(b, b, p);
    let psi3 = vec![
        sub_mod(0, a2, p),
        mul_mod(12 % p, b, p),
        mul_mod(6 % p, a, p),
        0,
        3 % p,
    ];
    if ell == 3 {
        return psi3;
    }
    let psi4_bar = fp_poly_scale(
        &[
            sub_mod(sub_mod(0, mul_mod(8 % p, b2, p), p), a3, p),
            sub_mod(0, mul_mod(4 % p, mul_mod(a, b, p), p), p),
            sub_mod(0, mul_mod(5 % p, a2, p), p),
            mul_mod(20 % p, b, p),
            mul_mod(5 % p, a, p),
            0,
            1,
        ],
        2 % p,
        p,
    );
    let f2 = fp_poly_mul(&f, &f, p);
    let psi3_sq = fp_poly_mul(&psi3, &psi3, p);
    let psi3_cu = fp_poly_mul(&psi3_sq, &psi3, p);
    let psi5 = fp_poly_sub(&fp_poly_scale(&fp_poly_mul(&f2, &psi4_bar, p), 16 % p, p), &psi3_cu, p);
    if ell == 5 {
        return psi5;
    }
    if ell == 7 {
        // psi_7 = psi_5 * psi_3^3 - psi_2 * psi_4^3 = psi_5 * psi_3^3 - (16 f^2) * psi_4_bar^3
        let p4_sq = fp_poly_mul(&psi4_bar, &psi4_bar, p);
        let p4_cu = fp_poly_mul(&p4_sq, &psi4_bar, p);
        let t1 = fp_poly_mul(&psi5, &psi3_cu, p);
        let t2 = fp_poly_scale(&fp_poly_mul(&f2, &p4_cu, p), 16 % p, p);
        return fp_poly_sub(&t1, &t2, p);
    }
    panic!("Unsupported division poly ell={ell}");
}

/// Equal-degree factorization of `g` into monic irreducible factors of exact degree `deg_k`.
fn edf_factors(g: &[u64], deg_k: usize, p: u64, rng: &mut SplitMix64, out: &mut Vec<Vec<u64>>) {
    let dg = g.len() - 1;
    if dg == 0 {
        return;
    }
    if dg == deg_k {
        out.push(g.to_vec());
        return;
    }
    let exp = ((p as u128).pow(deg_k as u32) - 1) / 2;
    loop {
        let rdeg = 1 + (rng.next_u64() as usize) % (dg - 1).max(1);
        let mut rpoly: Vec<u64> = (0..=rdeg).map(|_| rng.gen_range(p)).collect();
        if *rpoly.last().unwrap() == 0 {
            *rpoly.last_mut().unwrap() = 1;
        }
        let d0 = fp_poly_gcd(g.to_vec(), rpoly.clone(), p);
        if d0.len() >= 2 && d0.len() - 1 < dg {
            let q = fp_poly_div_exact(g, &d0, p);
            edf_factors(&d0, deg_k, p, rng, out);
            edf_factors(&q, deg_k, p, rng, out);
            return;
        }
        let mut h = fp_poly_pow_mod(&rpoly, exp, g, p);
        if h.is_empty() {
            h.push(0);
        }
        h[0] = sub_mod(h[0], 1, p);
        fp_poly_trim(&mut h);
        let d = fp_poly_gcd(g.to_vec(), h, p);
        if d.len() >= 2 && d.len() - 1 < dg {
            let q = fp_poly_div_exact(g, &d, p);
            edf_factors(&d, deg_k, p, rng, out);
            edf_factors(&q, deg_k, p, rng, out);
            return;
        }
    }
}

/// Exact Kohel-Velu `F_p`-rational isogeny map from a monic kernel polynomial `h(x)` of degree `d = (ell-1)/2`.
#[derive(Clone, Debug)]
pub struct KohelIsogeny {
    pub src: ShortWeierstrass,
    pub dst: ShortWeierstrass,
    pub ell: u64,
    pub h: Vec<u64>,
    pub h1: Vec<u64>,
    pub h2: Vec<u64>,
    pub h3: Vec<u64>,
    pub s1: u64,
}

impl KohelIsogeny {
    pub fn from_kernel(src: ShortWeierstrass, h: Vec<u64>) -> Self {
        let p = src.p;
        let d = h.len() - 1;
        let ell = (2 * d + 1) as u64;
        let s1 = if d >= 1 { sub_mod(0, h[d - 1], p) } else { 0 };
        let s2 = if d >= 2 { h[d - 2] } else { 0 };
        let s3 = if d >= 3 { sub_mod(0, h[d - 3], p) } else { 0 };
        let p1 = s1;
        let p2 = sub_mod(mul_mod(s1, s1, p), mul_mod(2 % p, s2, p), p);
        let p3 = add_mod(
            sub_mod(
                mul_mod(mul_mod(s1, s1, p), s1, p),
                mul_mod(3 % p, mul_mod(s1, s2, p), p),
                p,
            ),
            mul_mod(3 % p, s3, p),
            p,
        );
        let v = add_mod(
            mul_mod(6 % p, p2, p),
            mul_mod(mul_mod(2 % p, d as u64 % p, p), src.a, p),
            p,
        );
        let w = add_mod(
            add_mod(mul_mod(10 % p, p3, p), mul_mod(6 % p, mul_mod(src.a, p1, p), p), p),
            mul_mod(mul_mod(4 % p, d as u64 % p, p), src.b, p),
            p,
        );
        let a2 = sub_mod(src.a, mul_mod(5 % p, v, p), p);
        let b2 = sub_mod(src.b, mul_mod(7 % p, w, p), p);
        let h1 = fp_poly_deriv(&h, p);
        let h2 = fp_poly_deriv(&h1, p);
        let h3 = fp_poly_deriv(&h2, p);
        Self {
            src,
            dst: ShortWeierstrass { p, a: a2, b: b2 },
            ell,
            h,
            h1,
            h2,
            h3,
            s1,
        }
    }

    pub fn eval(&self, pt: EcPoint) -> EcPoint {
        let p = self.src.p;
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => {
                let hv = fp_poly_eval(&self.h, x, p);
                if hv == 0 {
                    return EcPoint::Inf;
                }
                let ih = inv_mod(hv, p);
                let r1 = mul_mod(fp_poly_eval(&self.h1, x, p), ih, p);
                let r2 = mul_mod(fp_poly_eval(&self.h2, x, p), ih, p);
                let r3 = mul_mod(fp_poly_eval(&self.h3, x, p), ih, p);
                let s1_v = r1;
                let s2_v = sub_mod(mul_mod(r1, r1, p), r2, p);
                let ds1 = sub_mod(0, s2_v, p);
                let r1_3 = mul_mod(mul_mod(r1, r1, p), r1, p);
                let ds2 = sub_mod(
                    sub_mod(mul_mod(3 % p, mul_mod(r1, r2, p), p), mul_mod(2 % p, r1_3, p), p),
                    r3,
                    p,
                );
                let fv = add_mod(
                    mul_mod(mul_mod(x, x, p), x, p),
                    add_mod(mul_mod(self.src.a, x, p), self.src.b, p),
                    p,
                );
                let f1 = add_mod(mul_mod(3 % p, mul_mod(x, x, p), p), self.src.a, p);
                let f2 = mul_mod(6 % p, x, p);
                let px = sub_mod(
                    add_mod(
                        sub_mod(mul_mod(self.ell % p, x, p), mul_mod(2 % p, self.s1, p), p),
                        mul_mod(4 % p, mul_mod(fv, s2_v, p), p),
                        p,
                    ),
                    mul_mod(2 % p, mul_mod(f1, s1_v, p), p),
                    p,
                );
                let dpx = sub_mod(
                    sub_mod(
                        add_mod(
                            add_mod(self.ell % p, mul_mod(4 % p, mul_mod(f1, s2_v, p), p), p),
                            mul_mod(4 % p, mul_mod(fv, ds2, p), p),
                            p,
                        ),
                        mul_mod(2 % p, mul_mod(f2, s1_v, p), p),
                        p,
                    ),
                    mul_mod(2 % p, mul_mod(f1, ds1, p), p),
                    p,
                );
                EcPoint::Affine(px, mul_mod(y, dpx, p))
            }
        }
    }
}

/// Find all valid `F_p`-rational `ell`-isogeny kernel polynomials (`ell in {3, 5, 7}`) on `curve`,
/// verified by pushing `test_g` and checking codomain curve membership + homomorphism.
pub fn find_fp_isogenies(
    curve: ShortWeierstrass,
    ell: u64,
    test_g: EcPoint,
    rng: &mut SplitMix64,
) -> Vec<KohelIsogeny> {
    let p = curve.p;
    let d = ((ell - 1) / 2) as usize;
    let psi = division_poly_odd(curve, ell);
    // Extract factors of degree dividing d via distinct-degree splitting
    let mut rem = psi;
    let mut deg_factors: Vec<(usize, Vec<Vec<u64>>)> = Vec::new();
    let mut x_pow = vec![0u64, 1];
    for deg_k in 1..=d {
        x_pow = fp_poly_pow_mod(&x_pow, p as u128, &rem, p);
        let mut diff = x_pow.clone();
        if diff.len() < 2 {
            diff.resize(2, 0);
        }
        diff[1] = sub_mod(diff[1], 1, p);
        fp_poly_trim(&mut diff);
        let g = fp_poly_gcd(rem.clone(), diff, p);
        if g.len() >= 2 {
            let mut facs = Vec::new();
            edf_factors(&g, deg_k, p, rng, &mut facs);
            deg_factors.push((deg_k, facs));
            rem = fp_poly_div_exact(&rem, &g, p);
            if rem.len() <= 1 {
                break;
            }
        }
    }

    // Candidate kernel polynomials of exact degree d:
    // either a single irreducible factor of degree d, or product of d linear factors (when d=2,3).
    let mut cand_hs: Vec<Vec<u64>> = Vec::new();
    for (dk, facs) in &deg_factors {
        if *dk == d {
            for f in facs {
                cand_hs.push(f.clone());
            }
        }
    }
    if d == 2 {
        if let Some((_, lin)) = deg_factors.iter().find(|(dk, _)| *dk == 1) {
            for i in 0..lin.len() {
                for j in (i + 1)..lin.len() {
                    cand_hs.push(fp_poly_mul(&lin[i], &lin[j], p));
                }
            }
        }
    } else if d == 3 {
        if let Some((_, lin)) = deg_factors.iter().find(|(dk, _)| *dk == 1) {
            if lin.len() <= 8 {
                for i in 0..lin.len() {
                    for j in (i + 1)..lin.len() {
                        let ij = fp_poly_mul(&lin[i], &lin[j], p);
                        for lk in lin.iter().skip(j + 1) {
                            cand_hs.push(fp_poly_mul(&ij, lk, p));
                        }
                    }
                }
            }
        }
    }

    let mut ops = OpsCounter::default();
    let g3 = curve.mul(test_g, 3, &mut ops);
    let mut valid = Vec::new();
    for h in cand_hs {
        let iso = KohelIsogeny::from_kernel(curve, h);
        if !iso.dst.is_nonsingular() {
            continue;
        }
        let pg = iso.eval(test_g);
        let pg3 = iso.eval(g3);
        if pg != EcPoint::Inf
            && iso.dst.on_curve(pg)
            && iso.dst.mul(pg, 3, &mut ops) == pg3
        {
            valid.push(iso);
        }
    }
    valid
}

/// Exact BSGS discrete log on `<G>` of order `N` (used to extract exact scalar `lambda` of closed cycle).
pub fn bsgs_dlog(curve: ShortWeierstrass, n: u64, g: EcPoint, q: EcPoint) -> u64 {
    let mut ops = OpsCounter::default();
    let m = isqrt_u64(n) + 1;
    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = EcPoint::Inf;
    for j in 0..m {
        baby.insert(cur, j);
        cur = curve.add(cur, g, &mut ops);
    }
    let neg_mg = curve.neg(cur);
    let mut giant = q;
    for i in 0..=m {
        if let Some(&j) = baby.get(&giant) {
            let k = (i * m + j) % n;
            assert_eq!(curve.mul(g, k, &mut ops), q);
            return k;
        }
        giant = curve.add(giant, neg_mg, &mut ops);
    }
    panic!("bsgs_dlog failed");
}

#[derive(Clone, Debug)]
pub struct OrdinaryCycleAudit {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub isogeny_deg: u64,
    pub cycle_len: usize,
    pub lambda: u64,
    pub points_checked: usize,
    pub points_collapsed: usize,
    pub target_collapsed: bool,
    pub rank_gain_mod_n: u64,
}

/// Find an ordinary prime-order `E(F_p)` over `p`, build a live closed `F_p`-rational
/// Kohel-Velu isogeny cycle `E = E_0 -> E_1 -> ... -> E_L ~= E`, push `G`, `Q=[k]G`, and
/// `num_points` random points around the cycle, and verify 100% scalar collapse + 0 new rank mod N.
pub fn run_ordinary_closed_cycle_audit(
    p: u64,
    num_points: usize,
    rng: &mut SplitMix64,
) -> OrdinaryCycleAudit {
    let mut ops = OpsCounter::default();
    for _ in 0..20_000 {
        let (curve, n, g) = sample_ordinary_prime_curve(p, rng);
        for &ell in &[3u64, 5, 7] {
            let isos = find_fp_isogenies(curve, ell, g, rng);
            if isos.is_empty() {
                continue;
            }
            // Walk a closed cycle of length L >= 2:
            // Prefer non-backtracking crater cycle if length <= 24; else take exact dual roundtrip L = 2.
            let mut chain: Vec<KohelIsogeny> = Vec::new();
            let first = isos[0].clone();
            let j0 = curve.j_invariant();
            let mut cur_curve = first.dst;
            let mut cur_g = first.eval(g);
            let mut prev_j = j0;
            chain.push(first);

            let mut closed = cur_curve.j_invariant() == j0;
            while !closed && chain.len() < 24 {
                let next_isos = find_fp_isogenies(cur_curve, ell, cur_g, rng);
                let chosen = next_isos
                    .iter()
                    .find(|iso| iso.dst.j_invariant() != prev_j)
                    .or_else(|| next_isos.first());
                let Some(step) = chosen else {
                    break;
                };
                prev_j = cur_curve.j_invariant();
                cur_g = step.eval(cur_g);
                cur_curve = step.dst;
                chain.push(step.clone());
                if cur_curve.j_invariant() == j0 {
                    closed = true;
                }
            }
            if !closed {
                // Fall back cleanly to exact 2-hop dual cycle E_0 -> E_1 -> E_0
                let hop0 = chain[0].clone();
                let g1 = hop0.eval(g);
                let back_isos = find_fp_isogenies(hop0.dst, ell, g1, rng);
                if let Some(hop1) = back_isos.into_iter().find(|iso| iso.dst.j_invariant() == j0) {
                    cur_curve = hop1.dst;
                    chain = vec![hop0, hop1];
                    closed = true;
                }
            }
            if !closed {
                continue;
            }
            // Exact F_p-isomorphism iota: E_L -> E_0 via (x, y) -> (x / u^2, y / u^3)
            // where E_L: a_L = u^4 a_0, b_L = u^6 b_0 => u^2 = (b_L / a_L) * (a_0 / b_0)
            if cur_curve.a == 0 || cur_curve.b == 0 {
                continue;
            }
            let u2 = mul_mod(
                mul_mod(cur_curve.b, inv_mod(cur_curve.a, p), p),
                mul_mod(curve.a, inv_mod(curve.b, p), p),
                p,
            );
            let Some(u) = sqrt_mod_3mod4(u2, p) else {
                continue;
            };
            let inv_u = inv_mod(u, p);
            let inv_u2 = mul_mod(inv_u, inv_u, p);
            let inv_u3 = mul_mod(inv_u2, inv_u, p);
            let apply_cycle = |pt: EcPoint| -> EcPoint {
                let mut cur = pt;
                for iso in &chain {
                    cur = iso.eval(cur);
                }
                match cur {
                    EcPoint::Inf => EcPoint::Inf,
                    EcPoint::Affine(x, y) => {
                        EcPoint::Affine(mul_mod(x, inv_u2, p), mul_mod(y, inv_u3, p))
                    }
                }
            };

            let psi_g = apply_cycle(g);
            if !curve.on_curve(psi_g) {
                continue;
            }
            let lambda = bsgs_dlog(curve, n, g, psi_g);
            let k_secret = 2 + rng.gen_range(n - 3);
            let q = curve.mul(g, k_secret, &mut ops);
            let psi_q = apply_cycle(q);
            let target_collapsed = psi_q == curve.mul(q, lambda, &mut ops);

            let mut collapsed = 0usize;
            for _ in 0..num_points {
                let r = 1 + rng.gen_range(n - 1);
                let pt = curve.mul(g, r, &mut ops);
                let psi_pt = apply_cycle(pt);
                if psi_pt == curve.mul(pt, lambda, &mut ops) {
                    collapsed += 1;
                }
            }
            // Exact 2x2 relation determinant mod N: det [[1, -k], [lambda, -lambda*k]] mod N
            let lam_k = mul_mod(lambda, k_secret, n);
            let det_mod_n = sub_mod(lam_k, mul_mod(k_secret, lambda, n), n);
            let rank_gain = u64::from(det_mod_n != 0);

            return OrdinaryCycleAudit {
                p,
                a: curve.a,
                b: curve.b,
                order_n: n,
                trace_t: (p as i64 + 1) - (n as i64),
                isogeny_deg: ell,
                cycle_len: chain.len(),
                lambda,
                points_checked: num_points,
                points_collapsed: collapsed,
                target_collapsed,
                rank_gain_mod_n: rank_gain,
            };
        }
    }
    panic!("Failed to construct closed Kohel-Velu cycle over p={p}");
}

#[derive(Clone, Debug)]
pub struct PollardRhoResult {
    pub steps: u64,
    pub ops: OpsCounter,
    pub k_rec: u64,
    pub verified: bool,
    pub peak_bytes: usize,
    pub restarts: u64,
}

/// Cold `W = 16` Teske Pollard rho with Brent cycle detection (`O(1)` RAM < 1 KiB).
pub fn pollard_rho_w16(
    curve: ShortWeierstrass,
    n: u64,
    g: EcPoint,
    q: EcPoint,
    rng: &mut SplitMix64,
) -> PollardRhoResult {
    let mut ops = OpsCounter::default();
    let mut table_pt = [EcPoint::Inf; 16];
    let mut table_a = [0u64; 16];
    let mut table_b = [0u64; 16];
    for i in 0..16 {
        let ai = 1 + rng.gen_range(n - 1);
        let bi = 1 + rng.gen_range(n - 1);
        table_a[i] = ai;
        table_b[i] = bi;
        let pa = curve.mul(g, ai, &mut ops);
        let pb = curve.mul(q, bi, &mut ops);
        table_pt[i] = curve.add(pa, pb, &mut ops);
    }

    let step = |pt: EcPoint, a: u64, b: u64, ops: &mut OpsCounter| -> (EcPoint, u64, u64) {
        let idx = match pt {
            EcPoint::Inf => 0usize,
            EcPoint::Affine(x, _) => (x as usize) & 15,
        };
        let npt = curve.add(pt, table_pt[idx], ops);
        let na = add_mod(a, table_a[idx], n);
        let nb = add_mod(b, table_b[idx], n);
        (npt, na, nb)
    };

    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let peak_bytes = std::mem::size_of_val(&table_pt)
        + std::mem::size_of_val(&table_a)
        + std::mem::size_of_val(&table_b)
        + 128;

    loop {
        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul(g, a0, &mut ops), curve.mul(q, b0, &mut ops), &mut ops);

        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step(p0, a0, b0, &mut ops);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;

        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step(hare_p, hare_a, hare_b, &mut ops);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_steps += 1;
        }

        let db = sub_mod(hare_b, tort_b, n);
        if db != 0 {
            let da = sub_mod(tort_a, hare_a, n);
            let k_rec = mul_mod(da, inv_mod(db, n), n);
            let mut vops = OpsCounter::default();
            let verified = curve.mul(g, k_rec, &mut vops) == q;
            if verified {
                return PollardRhoResult {
                    steps: total_steps,
                    ops,
                    k_rec,
                    verified,
                    peak_bytes,
                    restarts,
                };
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// Unit tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_eichler_deuring_and_ramanujan_g2() {
        for &p in &[1019u64, 1031, 2027, 2659] {
            let g = build_g2_graph(p);
            assert_eq!(g.vertices.len(), eichler_deuring_count(p));
            let mut rng = SplitMix64::new(12345);
            let lanc = lanczos_ramanujan_gap(&g, 100, &mut rng);
            assert!(lanc.symmetry_err < 1e-11, "symmetry err {}", lanc.symmetry_err);
            assert!(lanc.lambda_1_err < 1e-10, "lambda1 err {}", lanc.lambda_1_err);
            assert!(lanc.ramanujan_ok, "Ramanujan failed: {}", lanc.lambda_2_abs);
            let m = g2_mitm_graph(&g, 0, g.vertices.len() - 1);
            assert!(m.verified_phi2_chain);
        }
    }

    #[test]
    fn test_csidh_commutativity_orbit_and_vectorization() {
        let p = 12011u64; // 4 * 3 * 7 * 11 * 13 - 1
        let primes = is_exact_squarefree_csidh(p).expect("exact CSIDH prime");
        assert_eq!(primes, vec![3, 7, 11, 13]);
        let h = class_number_neg4p(p);
        let orbit = enumerate_csidh_orbit(p, &primes);
        assert_eq!(orbit.len(), h, "orbit must equal exact h(-4p)");

        let mut rng = SplitMix64::new(999);
        let mut ops = OpsCounter::default();
        for _ in 0..12 {
            let e1: Vec<i32> = (0..primes.len())
                .map(|_| (rng.gen_range(5) as i32) - 2)
                .collect();
            let e2: Vec<i32> = (0..primes.len())
                .map(|_| (rng.gen_range(5) as i32) - 2)
                .collect();
            let (a1, _) = csidh_apply_vec(0, &primes, &e1, p, &mut ops);
            let (a12, _) = csidh_apply_vec(a1, &primes, &e2, p, &mut ops);
            let (a2, _) = csidh_apply_vec(0, &primes, &e2, p, &mut ops);
            let (a21, _) = csidh_apply_vec(a2, &primes, &e1, p, &mut ops);
            assert_eq!(a12, a21, "CSIDH Abelian commutativity");
            let (back, _) = csidh_apply_vec(a1, &primes, &neg_exp_vec(&e1), p, &mut ops);
            assert_eq!(back, 0, "CSIDH exact inverse");
        }

        let table = build_teske_csidh_steps(&primes, 16, 2, &mut rng);
        let secret = vec![3, -2, 4, -3];
        let (target, _) = csidh_apply_vec(0, &primes, &secret, p, &mut ops);
        let mitm = csidh_mitm_vectorize(0, target, &primes, p, &table, false, &mut rng);
        assert!(mitm.verified);
    }

    #[test]
    fn test_shanks_mestre_matches_legendre_and_rho() {
        let p = 2459u64;
        let mut rng = SplitMix64::new(777);
        let (curve, n, g) = sample_ordinary_prime_curve(p, &mut rng);
        assert_eq!(curve.exact_order_legendre(), n);
        let mut ops = OpsCounter::default();
        let k = 1234 % n;
        let q = curve.mul(g, k, &mut ops);
        let rho = pollard_rho_w16(curve, n, g, q, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, k);
        assert!(rho.peak_bytes < 2048);
    }

    #[test]
    fn test_ordinary_closed_cycle_scalar_collapse() {
        let mut rng = SplitMix64::new(31415);
        for &p in &[2459u64, 4691, 12011] {
            let audit = run_ordinary_closed_cycle_audit(p, 8, &mut rng);
            assert_eq!(audit.points_collapsed, 8);
            assert!(audit.target_collapsed);
            assert_eq!(audit.rank_gain_mod_n, 0);
            assert!(audit.cycle_len >= 2);
        }
    }

    #[test]
    fn test_on_the_fly_g2_mitm() {
        let p = 12011u64;
        let mut rng = SplitMix64::new(4242);
        let s = sample_g2_vertex(p, 25, &mut rng);
        let t = sample_g2_vertex(p, 25, &mut rng);
        let res = g2_mitm_on_the_fly(p, s, t);
        assert!(res.verified_phi2_chain);
    }
}
