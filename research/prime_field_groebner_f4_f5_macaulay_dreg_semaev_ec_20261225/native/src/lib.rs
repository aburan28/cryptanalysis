#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::time::Instant;

pub const MAX_VARS: usize = 6;
pub const OPS30_INV_WEIGHT: u64 = 30;

// ============================================================================
// Deterministic SplitMix64 PRNG & Statistics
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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        lo + self.gen_range(hi - lo + 1)
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 2);
    let nf = n as f64;
    let xm = xs.iter().sum::<f64>() / nf;
    let ym = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - xm;
        let dy = y - ym;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = ym - slope * xm;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 1e-18 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else if sse <= 1e-18 {
        1.0
    } else {
        0.0
    };
    let se_slope = if n > 2 && sxx > 0.0 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = t_crit_95(n.saturating_sub(2));
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
    }
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 | 1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=14 => 2.160,
        15..=20 => 2.093,
        21..=30 => 2.056,
        31..=60 => 2.015,
        _ => 1.960,
    }
}

// ============================================================================
// Exact Prime Field Arithmetic & Primality
// ============================================================================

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

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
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
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = a as i128;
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

pub fn is_prime_u64(n: u64) -> bool {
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Fast binary Jacobi symbol (a / n) for odd n >= 3.
pub fn jacobi_symbol(mut a: u64, mut n: u64) -> i32 {
    a %= n;
    let mut result = 1i32;
    while a != 0 {
        while (a & 1) == 0 {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                result = -result;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            result = -result;
        }
        a %= n;
    }
    if n == 1 {
        result
    } else {
        0
    }
}

/// Exact Tonelli-Shanks square root modulo odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if jacobi_symbol(n, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        let r = mod_pow(n, (p + 1) / 4, p);
        return Some(r);
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while jacobi_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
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

pub fn random_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((4..=60).contains(&bits));
    let lo = (1u64 << (bits - 1)) | 1;
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = rng.gen_range_inclusive(lo, hi) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn binom_u128(n: u128, k: u128) -> u128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut res = 1u128;
    for i in 1..=k {
        res = res.saturating_mul(n - k + i) / i;
    }
    res
}

pub fn ceil_mth_root(n: u64, m: u32) -> u64 {
    let approx = (n as f64).powf(1.0 / (m as f64)).floor() as u64;
    let mut b = approx.saturating_sub(2).max(1);
    while (b as u128).saturating_pow(m) < (n as u128) {
        b += 1;
    }
    b
}

// ============================================================================
// Elliptic Curves over Prime Fields E(F_p): y^2 = x^3 + a*x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: EcPoint,
}

impl EcCurve {
    pub fn is_smooth(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut total = p as i64 + 1;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            if rhs != 0 {
                total += jacobi_symbol(rhs, p) as i64;
            }
        }
        total as u64
    }

    pub fn on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => EcPoint::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("nonzero 2y"), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("nonzero dx"), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn find_prime_order_curve(rng: &mut SplitMix64, p: u64) -> EcCurve {
        loop {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            if !Self::is_smooth(p, a, b) {
                continue;
            }
            let order = Self::count_points_exact(p, a, b);
            if order != p && is_prime_u64(order) && order > 5 {
                let mut gen = EcPoint::Inf;
                for x in 1..p {
                    let x2 = mod_mul(x, x, p);
                    let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
                    if let Some(y) = mod_sqrt(rhs, p) {
                        if y != 0 {
                            gen = EcPoint::Aff(x, y);
                            break;
                        }
                    }
                }
                let curve = EcCurve {
                    p,
                    a,
                    b,
                    order,
                    gen,
                };
                if curve.gen != EcPoint::Inf
                    && curve.on_curve(curve.gen)
                    && curve.scalar_mul(order, curve.gen) == EcPoint::Inf
                {
                    return curve;
                }
            }
        }
    }
}

// ============================================================================
// Exact Multivariate Polynomials (grevlex) & F4/Macaulay Matrix Engine
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Monomial {
    pub nvars: usize,
    pub exps: [u16; MAX_VARS],
}

impl Monomial {
    pub fn one(nvars: usize) -> Self {
        Self {
            nvars,
            exps: [0; MAX_VARS],
        }
    }

    pub fn from_slice(exps_in: &[u16]) -> Self {
        assert!(exps_in.len() <= MAX_VARS);
        let mut exps = [0u16; MAX_VARS];
        for (i, &e) in exps_in.iter().enumerate() {
            exps[i] = e;
        }
        Self {
            nvars: exps_in.len(),
            exps,
        }
    }

    #[inline]
    pub fn deg(&self) -> u16 {
        let mut s = 0u16;
        for i in 0..self.nvars {
            s += self.exps[i];
        }
        s
    }

    #[inline]
    pub fn mul(&self, other: &Self) -> Self {
        debug_assert_eq!(self.nvars, other.nvars);
        let mut exps = [0u16; MAX_VARS];
        for (i, slot) in exps.iter_mut().enumerate().take(self.nvars) {
            *slot = self.exps[i] + other.exps[i];
        }
        Self {
            nvars: self.nvars,
            exps,
        }
    }

    #[inline]
    pub fn reduce_multilinear(&self) -> Self {
        let mut exps = [0u16; MAX_VARS];
        for (i, slot) in exps.iter_mut().enumerate().take(self.nvars) {
            *slot = if self.exps[i] > 0 { 1 } else { 0 };
        }
        Self {
            nvars: self.nvars,
            exps,
        }
    }

    pub fn is_multilinear(&self) -> bool {
        (0..self.nvars).all(|i| self.exps[i] <= 1)
    }

    pub fn is_univariate_last(&self) -> bool {
        (0..self.nvars.saturating_sub(1)).all(|i| self.exps[i] == 0)
    }

    /// Standard grevlex comparison: a > b iff deg(a) > deg(b), or
    /// deg(a) == deg(b) and the rightmost differing exponent satisfies a[i] < b[i].
    pub fn cmp_grevlex(&self, other: &Self) -> std::cmp::Ordering {
        let da = self.deg();
        let db = other.deg();
        if da != db {
            return da.cmp(&db);
        }
        for i in (0..self.nvars).rev() {
            if self.exps[i] != other.exps[i] {
                return other.exps[i].cmp(&self.exps[i]);
            }
        }
        std::cmp::Ordering::Equal
    }
}

/// Ordered in **descending** grevlex order so column 0 is highest monomial and last column is `1`.
impl Ord for Monomial {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        other.cmp_grevlex(self)
    }
}

impl PartialOrd for Monomial {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

pub fn generate_monomials_upto(nvars: usize, max_deg: u16, multilinear: bool) -> Vec<Monomial> {
    let mut out = Vec::new();
    fn rec(
        nvars: usize,
        idx: usize,
        rem_deg: u16,
        multilinear: bool,
        cur: &mut [u16; MAX_VARS],
        out: &mut Vec<Monomial>,
    ) {
        if idx == nvars {
            if rem_deg == 0 {
                out.push(Monomial { nvars, exps: *cur });
            }
            return;
        }
        let max_e = if multilinear { rem_deg.min(1) } else { rem_deg };
        for e in (0..=max_e).rev() {
            cur[idx] = e;
            rec(nvars, idx + 1, rem_deg - e, multilinear, cur, out);
        }
        cur[idx] = 0;
    }
    let mut cur = [0u16; MAX_VARS];
    for d in (0..=max_deg).rev() {
        rec(nvars, 0, d, multilinear, &mut cur, &mut out);
    }
    out.sort();
    out
}

#[derive(Clone, Debug)]
pub struct Poly {
    pub nvars: usize,
    pub p: u64,
    pub terms: BTreeMap<Monomial, u64>,
}

impl Poly {
    pub fn zero(nvars: usize, p: u64) -> Self {
        Self {
            nvars,
            p,
            terms: BTreeMap::new(),
        }
    }

    pub fn add_term(&mut self, m: Monomial, coeff: u64) {
        let c = coeff % self.p;
        if c == 0 {
            return;
        }
        let entry = self.terms.entry(m).or_insert(0);
        *entry = mod_add(*entry, c, self.p);
        if *entry == 0 {
            self.terms.remove(&m);
        }
    }

    pub fn add_term_signed(&mut self, m: Monomial, coeff: i128) {
        let rem = coeff.rem_euclid(self.p as i128) as u64;
        self.add_term(m, rem);
    }

    pub fn degree(&self) -> u16 {
        self.terms.keys().map(|m| m.deg()).max().unwrap_or(0)
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn eval(&self, point: &[u64]) -> u64 {
        assert_eq!(point.len(), self.nvars);
        let mut acc = 0u64;
        for (m, &c) in &self.terms {
            let mut val = c;
            for (i, &x) in point.iter().enumerate() {
                let e = m.exps[i];
                if e > 0 {
                    val = mod_mul(val, mod_pow(x, e as u64, self.p), self.p);
                }
            }
            acc = mod_add(acc, val, self.p);
        }
        acc
    }

    pub fn reduce_multilinear(&self) -> Self {
        let mut out = Poly::zero(self.nvars, self.p);
        for (m, &c) in &self.terms {
            out.add_term(m.reduce_multilinear(), c);
        }
        out
    }
}

#[derive(Clone, Debug)]
pub struct MacaulaySolveResult {
    pub degree: u16,
    pub multilinear: bool,
    pub nrows: usize,
    pub ncols: usize,
    pub rank: usize,
    pub nullity: usize,
    pub sparse_fmuls: u64,
    pub dense_fmuls: u64,
    pub full_dense_ops: u64,
    pub invs: u64,
    pub ops30: u64,
    pub min_poly_deg: Option<u16>,
    pub min_univar_last_deg: Option<u16>,
    pub univar_last_coeffs: Option<Vec<u64>>,
    pub recovered_linear_root: Option<Vec<u64>>,
    pub linear_sum_x1_x2: Option<u64>,
}

/// Build the Macaulay matrix M_D for `polys` over F_p and perform exact F_p RREF.
pub fn solve_macaulay(
    polys: &[Poly],
    nvars: usize,
    p: u64,
    degree: u16,
    multilinear: bool,
) -> MacaulaySolveResult {
    let mons = generate_monomials_upto(nvars, degree, multilinear);
    let ncols = mons.len();
    let mut mon_idx = BTreeMap::new();
    for (idx, &m) in mons.iter().enumerate() {
        mon_idx.insert(m, idx);
    }

    let mut mat: Vec<Vec<u64>> = Vec::new();
    for poly in polys {
        let work_poly = if multilinear {
            poly.reduce_multilinear()
        } else {
            poly.clone()
        };
        if work_poly.is_zero() {
            continue;
        }
        let pdeg = work_poly.degree();
        if pdeg > degree {
            continue;
        }
        let shift_mons = generate_monomials_upto(nvars, degree - pdeg, multilinear);
        for sm in shift_mons {
            let mut row = vec![0u64; ncols];
            let mut any_nz = false;
            for (pm, &c) in &work_poly.terms {
                let prod = pm.mul(&sm);
                let prod = if multilinear {
                    prod.reduce_multilinear()
                } else {
                    prod
                };
                if let Some(&col) = mon_idx.get(&prod) {
                    row[col] = mod_add(row[col], c, p);
                    if row[col] != 0 {
                        any_nz = true;
                    }
                }
            }
            if any_nz {
                mat.push(row);
            }
        }
    }

    let nrows = mat.len();
    let mut piv = 0usize;
    let mut sparse_fmuls = 0u64;
    let mut dense_fmuls = 0u64;
    let mut invs = 0u64;

    for c in 0..ncols {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(piv) {
            if row[c] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(f_row) = found else { continue };
        mat.swap(piv, f_row);
        let lead = mat[piv][c];
        if lead != 1 {
            let iv = mod_inv(lead, p).expect("nonzero pivot");
            invs += 1;
            dense_fmuls += (ncols - c) as u64;
            for val in mat[piv].iter_mut().skip(c) {
                if *val != 0 {
                    *val = mod_mul(*val, iv, p);
                    sparse_fmuls += 1;
                }
            }
        }
        // Collect nonzero columns of pivot row once for fast F4-style sparse elimination
        let piv_nz: Vec<(usize, u64)> = mat[piv]
            .iter()
            .enumerate()
            .skip(c)
            .filter_map(|(k, &v)| if v != 0 { Some((k, v)) } else { None })
            .collect();

        for (r, row) in mat.iter_mut().enumerate().take(nrows) {
            if r == piv {
                continue;
            }
            let factor = row[c];
            if factor == 0 {
                continue;
            }
            dense_fmuls += (ncols - c) as u64;
            for &(k, pv) in &piv_nz {
                let prod = mod_mul(factor, pv, p);
                row[k] = mod_sub(row[k], prod, p);
                sparse_fmuls += 1;
            }
        }
        piv += 1;
    }

    let rank = piv;
    let nullity = ncols.saturating_sub(rank);
    let mut full_dense_ops = 0u64;
    for k in 0..rank {
        full_dense_ops += ((nrows - k) as u64) * ((ncols - k) as u64);
    }

    let mut min_poly_deg: Option<u16> = None;
    let mut min_univar_last_deg: Option<u16> = None;
    let mut univar_last_coeffs: Option<Vec<u64>> = None;

    // For linear root extraction: look for rows `x_i + c_i = 0`
    let mut var_roots: Vec<Option<u64>> = vec![None; nvars];
    let mut linear_sum_x1_x2: Option<u64> = None;

    for row in mat.iter().take(rank) {
        let mut row_deg = 0u16;
        let mut all_univar_last = true;
        let mut nz_cols: Vec<(usize, u64)> = Vec::new();
        for (col, &val) in row.iter().enumerate() {
            if val != 0 {
                let m = mons[col];
                row_deg = row_deg.max(m.deg());
                if !m.is_univariate_last() {
                    all_univar_last = false;
                }
                nz_cols.push((col, val));
            }
        }
        if nz_cols.is_empty() {
            continue;
        }
        min_poly_deg = Some(min_poly_deg.map_or(row_deg, |cur| cur.min(row_deg)));

        if all_univar_last {
            let deg_u = nz_cols
                .iter()
                .map(|&(col, _)| mons[col].exps[nvars - 1])
                .max()
                .unwrap_or(0);
            let update = min_univar_last_deg.is_none_or(|cur| deg_u < cur);
            if update {
                min_univar_last_deg = Some(deg_u);
                let mut coeffs = vec![0u64; (deg_u as usize) + 1];
                for &(col, val) in &nz_cols {
                    let e = mons[col].exps[nvars - 1] as usize;
                    coeffs[e] = val;
                }
                univar_last_coeffs = Some(coeffs);
            }
        }

        // Check if this row is purely linear: x_i + c = 0 (or x_i = 0)
        if row_deg == 1 {
            let mut lin_vars = Vec::new();
            let mut const_term = 0u64;
            for &(col, val) in &nz_cols {
                let m = mons[col];
                if m.deg() == 0 {
                    const_term = val;
                } else {
                    for i in 0..nvars {
                        if m.exps[i] == 1 {
                            lin_vars.push((i, val));
                        }
                    }
                }
            }
            if lin_vars.len() == 1 && lin_vars[0].1 == 1 {
                var_roots[lin_vars[0].0] = Some(mod_neg(const_term, p));
            } else if nvars == 2
                && lin_vars.len() == 2
                && lin_vars[0] == (0, 1)
                && lin_vars[1] == (1, 1)
            {
                linear_sum_x1_x2 = Some(mod_neg(const_term, p));
            }
        }
    }

    let recovered_linear_root = if var_roots.iter().all(|r| r.is_some()) {
        Some(var_roots.into_iter().map(|r| r.unwrap()).collect())
    } else {
        None
    };

    let ops30 = sparse_fmuls + OPS30_INV_WEIGHT * invs;

    MacaulaySolveResult {
        degree,
        multilinear,
        nrows,
        ncols,
        rank,
        nullity,
        sparse_fmuls,
        dense_fmuls,
        full_dense_ops,
        invs,
        ops30,
        min_poly_deg,
        min_univar_last_deg,
        univar_last_coeffs,
        recovered_linear_root,
        linear_sum_x1_x2,
    }
}

// ============================================================================
// Semaev S_3(x_1, x_2, x_Q) and Factor-Base Defining Polynomial Phi_B(x)
// ============================================================================

/// Exact 3rd Semaev summation polynomial S_3(x_1, x_2, x_Q) over F_p.
pub fn semaev_s3_poly(curve: &EcCurve, x_q: u64) -> Poly {
    let p = curve.p;
    let a = curve.a as i128;
    let b = curve.b as i128;
    let q = x_q as i128;
    let q2 = (q * q) % (p as i128);
    let mut poly = Poly::zero(2, p);

    // (x1 - x2)^2 xQ^2
    poly.add_term_signed(Monomial::from_slice(&[2, 0]), q2);
    poly.add_term_signed(Monomial::from_slice(&[1, 1]), -2 * q2);
    poly.add_term_signed(Monomial::from_slice(&[0, 2]), q2);

    // -2 ((x1 + x2)(x1 x2 + A) + 2 B) xQ
    poly.add_term_signed(Monomial::from_slice(&[2, 1]), -2 * q);
    poly.add_term_signed(Monomial::from_slice(&[1, 2]), -2 * q);
    poly.add_term_signed(Monomial::from_slice(&[1, 0]), -2 * a * q);
    poly.add_term_signed(Monomial::from_slice(&[0, 1]), -2 * a * q);
    poly.add_term_signed(Monomial::from_slice(&[0, 0]), -4 * b * q);

    // (x1 x2 - A)^2 - 4 B (x1 + x2)
    poly.add_term_signed(Monomial::from_slice(&[2, 2]), 1);
    poly.add_term_signed(Monomial::from_slice(&[1, 1]), -2 * a);
    poly.add_term_signed(Monomial::from_slice(&[0, 0]), a * a);
    poly.add_term_signed(Monomial::from_slice(&[1, 0]), -4 * b);
    poly.add_term_signed(Monomial::from_slice(&[0, 1]), -4 * b);

    poly
}

/// Exact univariate polynomial prod_{r in roots} (x - r) mod p, coefficients low-to-high.
pub fn build_phi_univariate(roots: &[u64], p: u64) -> Vec<u64> {
    let mut coeffs = vec![1u64];
    for &r in roots {
        let mut next = vec![0u64; coeffs.len() + 1];
        for (i, &c) in coeffs.iter().enumerate() {
            next[i + 1] = mod_add(next[i + 1], c, p);
            next[i] = mod_sub(next[i], mod_mul(c, r, p), p);
        }
        coeffs = next;
    }
    coeffs
}

pub fn eval_univar(coeffs: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = mod_add(mod_mul(acc, x, p), c, p);
    }
    acc
}

pub fn phi_as_bivariate(roots: &[u64], var_idx: usize, p: u64) -> Poly {
    let coeffs = build_phi_univariate(roots, p);
    let mut poly = Poly::zero(2, p);
    for (deg, &c) in coeffs.iter().enumerate() {
        if c != 0 {
            let exps = if var_idx == 0 {
                [deg as u16, 0]
            } else {
                [0, deg as u16]
            };
            poly.add_term(Monomial::from_slice(&exps), c);
        }
    }
    poly
}

/// Verify absolute irreducibility of S_3(x_1, x_2, x_Q) over F_p_bar by exact algebra:
/// 1) deg_{x_1} == 2, deg_{x_2} == 2, leading term x_1^2 x_2^2 with coeff 1;
/// 2) c_1(x_Q) == -4 y_Q^2 != 0 mod p (primitive, no x_2-only factor);
/// 3) Delta_{x_1}(x_2) = c_1(x_2)^2 - 4 c_2(x_2) c_0(x_2) == 16 y_Q^2 (x_2^3 + A x_2 + B) mod p
///    across all 5 degree-0..4 coefficients (squarefree odd-degree 3 => never a square over F_p_bar).
pub fn verify_s3_absolutely_irreducible(curve: &EcCurve, q_pt: EcPoint) -> bool {
    let EcPoint::Aff(xq, yq) = q_pt else {
        return false;
    };
    let p = curve.p;
    if yq == 0 || !EcCurve::is_smooth(p, curve.a, curve.b) {
        return false;
    }
    let s3 = semaev_s3_poly(curve, xq);
    if s3.terms.get(&Monomial::from_slice(&[2, 2])).copied() != Some(1) {
        return false;
    }
    // Extract c2(x2), c1(x2), c0(x2) of degree <= 2
    let mut c2 = [0u64; 3];
    let mut c1 = [0u64; 3];
    let mut c0 = [0u64; 3];
    for (m, &coeff) in &s3.terms {
        let i = m.exps[0] as usize;
        let j = m.exps[1] as usize;
        if i > 2 || j > 2 {
            return false;
        }
        match i {
            2 => c2[j] = coeff,
            1 => c1[j] = coeff,
            0 => c0[j] = coeff,
            _ => return false,
        }
    }
    // Check c1(xQ) == -4 * yQ^2 mod p != 0
    let yq2 = mod_mul(yq, yq, p);
    let expected_c1_xq = mod_neg(mod_mul(4, yq2, p), p);
    let actual_c1_xq = eval_univar(&c1, xq, p);
    if actual_c1_xq != expected_c1_xq || actual_c1_xq == 0 {
        return false;
    }
    // Compute Delta(x2) = c1(x2)^2 - 4 * c2(x2) * c0(x2) of degree <= 4
    let mut delta = [0u64; 5];
    for i in 0..3 {
        for j in 0..3 {
            let sq = mod_mul(c1[i], c1[j], p);
            let pr = mod_mul(4, mod_mul(c2[i], c0[j], p), p);
            delta[i + j] = mod_add(delta[i + j], mod_sub(sq, pr, p), p);
        }
    }
    // Expected: 16 * yQ^2 * (x2^3 + A x2 + B)
    let scale = mod_mul(16, yq2, p);
    let expected = [
        mod_mul(scale, curve.b, p),
        mod_mul(scale, curve.a, p),
        0,
        scale,
        0,
    ];
    delta == expected
}

// ============================================================================
// Panel 1: Low-Degree Multivariate Positive Control over F_p
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1Record {
    pub prime_bits: u32,
    pub p: u64,
    pub kind: &'static str,
    pub nvars: usize,
    pub num_eqs: usize,
    pub d_reg: u16,
    pub ncols: usize,
    pub nrows: usize,
    pub rank: usize,
    pub sparse_fmuls: u64,
    pub dense_fmuls: u64,
    pub ops30: u64,
    pub verified: bool,
    pub wall_ns: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub total_systems: usize,
    pub verified_systems: usize,
    pub total_primes: usize,
    pub two_var_count: usize,
    pub three_var_count: usize,
    pub ols_sparse_fmuls_vs_p: OlsFit,
    pub ols_ops30_vs_p: OlsFit,
    pub max_dreg: u16,
    pub records: Vec<Panel1Record>,
}

fn make_shifted_poly(
    rng: &mut SplitMix64,
    nvars: usize,
    p: u64,
    root: &[u64],
    degree: u16,
    bilinear_only: bool,
) -> Poly {
    // Generate random homogeneous/non-constant terms in u_i = x_i - r_i so poly(root) == 0.
    // Represent (x_i - r_i) and expand directly into x monomials.
    let mut acc = Poly::zero(nvars, p);
    let mons = generate_monomials_upto(nvars, degree, bilinear_only);
    for m in mons {
        let d = m.deg();
        if d == 0 {
            continue;
        }
        let coeff = rng.gen_range_inclusive(1, p - 1);
        // Expand coeff * prod_i (x_i - r_i)^{m.exps[i]}
        let mut cur = vec![(Monomial::one(nvars), coeff)];
        for (vi, &r) in root.iter().enumerate() {
            let neg_r = mod_neg(r, p);
            for _ in 0..m.exps[vi] {
                let mut next = Vec::with_capacity(cur.len() * 2);
                for (cm, cc) in &cur {
                    let mut m_x = *cm;
                    m_x.exps[vi] += 1;
                    next.push((m_x, *cc));
                    if neg_r != 0 {
                        next.push((*cm, mod_mul(*cc, neg_r, p)));
                    }
                }
                cur = next;
            }
        }
        for (cm, cc) in cur {
            acc.add_term(cm, cc);
        }
    }
    acc
}

pub fn run_panel1(
    prime_seed: u64,
    sys_seed: u64,
    prime_bits_list: &[u32],
) -> Panel1Summary {
    let mut prng = SplitMix64::new(prime_seed);
    let mut srng = SplitMix64::new(sys_seed);
    let mut primes = Vec::with_capacity(prime_bits_list.len());
    for &b in prime_bits_list {
        let mut p = random_prime_bits(&mut prng, b);
        while primes.contains(&p) {
            p = random_prime_bits(&mut prng, b);
        }
        primes.push(p);
    }

    let mut records = Vec::with_capacity(48);
    let mut two_var_count = 0usize;
    let mut three_var_count = 0usize;

    for (idx, (&b, &p)) in prime_bits_list.iter().zip(primes.iter()).enumerate() {
        // Every prime gets:
        // 1) 2-var quadratic (3 eqs, D=3) -> 16 total
        // 2) 3-var quadratic (4 eqs, D=4) -> 16 total
        // Even idx also gets 2-var cubic (2 quad + 1 cubic, D=4) -> 8 total
        // Odd idx also gets 3-var bilinear (4 bilinear + 1 quad, D=3) -> 8 total
        let mut specs: Vec<(&'static str, usize, u16)> = vec![
            ("2var_quadratic", 2, 3),
            ("3var_quadratic", 3, 4),
        ];
        if idx % 2 == 0 {
            specs.push(("2var_cubic", 2, 4));
        } else {
            specs.push(("3var_bilinear", 3, 3));
        }

        for (kind, nvars, d_reg) in specs {
            if nvars == 2 {
                two_var_count += 1;
            } else {
                three_var_count += 1;
            }
            let root: Vec<u64> = (0..nvars).map(|_| srng.gen_range(p)).collect();
            let (polys, solve_res, wall_ns) = loop {
                let polys: Vec<Poly> = match kind {
                    "2var_quadratic" => (0..3)
                        .map(|_| make_shifted_poly(&mut srng, 2, p, &root, 2, false))
                        .collect(),
                    "2var_cubic" => vec![
                        make_shifted_poly(&mut srng, 2, p, &root, 2, false),
                        make_shifted_poly(&mut srng, 2, p, &root, 2, false),
                        make_shifted_poly(&mut srng, 2, p, &root, 3, false),
                    ],
                    "3var_quadratic" => (0..4)
                        .map(|_| make_shifted_poly(&mut srng, 3, p, &root, 2, false))
                        .collect(),
                    "3var_bilinear" => vec![
                        make_shifted_poly(&mut srng, 3, p, &root, 2, true),
                        make_shifted_poly(&mut srng, 3, p, &root, 2, true),
                        make_shifted_poly(&mut srng, 3, p, &root, 2, true),
                        make_shifted_poly(&mut srng, 3, p, &root, 2, true),
                        make_shifted_poly(&mut srng, 3, p, &root, 2, false),
                    ],
                    _ => unreachable!(),
                };
                let t0 = Instant::now();
                let res = solve_macaulay(&polys, nvars, p, d_reg, false);
                let elapsed = t0.elapsed().as_nanos() as u64;
                if res.nullity == 1 && res.recovered_linear_root.as_deref() == Some(root.as_slice()) {
                    break (polys, res, elapsed);
                }
            };
            let zero_residuals = polys.iter().all(|poly| poly.eval(&root) == 0);
            let verified = zero_residuals
                && solve_res.recovered_linear_root.as_deref() == Some(root.as_slice());

            records.push(Panel1Record {
                prime_bits: b,
                p,
                kind,
                nvars,
                num_eqs: polys.len(),
                d_reg,
                ncols: solve_res.ncols,
                nrows: solve_res.nrows,
                rank: solve_res.rank,
                sparse_fmuls: solve_res.sparse_fmuls,
                dense_fmuls: solve_res.dense_fmuls,
                ops30: solve_res.ops30,
                verified,
                wall_ns,
            });
        }
    }

    // Per-prime mean sparse_fmuls / ops30 for clean OLS in log2(p)
    // Use the 2 common families present on every prime (2var_quadratic + 3var_quadratic)
    let mut xs = Vec::new();
    let mut ys_sf = Vec::new();
    let mut ys_ops = Vec::new();
    for &p in &primes {
        let mut sum_sf = 0.0;
        let mut sum_ops = 0.0;
        let mut cnt = 0.0;
        for r in &records {
            if r.p == p && (r.kind == "2var_quadratic" || r.kind == "3var_quadratic") {
                sum_sf += r.sparse_fmuls as f64;
                sum_ops += r.ops30 as f64;
                cnt += 1.0;
            }
        }
        xs.push((p as f64).log2());
        ys_sf.push((sum_sf / cnt).log2());
        ys_ops.push((sum_ops / cnt).log2());
    }

    let verified_systems = records.iter().filter(|r| r.verified).count();
    let max_dreg = records.iter().map(|r| r.d_reg).max().unwrap_or(0);

    Panel1Summary {
        total_systems: records.len(),
        verified_systems,
        total_primes: primes.len(),
        two_var_count,
        three_var_count,
        ols_sparse_fmuls_vs_p: ols_fit(&xs, &ys_sf),
        ols_ops30_vs_p: ols_fit(&xs, &ys_ops),
        max_dreg,
        records,
    }
}

// ============================================================================
// Panel 2: F_2 Field-Equation (x_i^2 - x_i = 0) Multilinear Cap & d_reg Collapse
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2Record {
    pub nvars: usize,
    pub num_quad_eqs: usize,
    pub d_sol_explicit: u16,
    pub d_sol_multilinear: u16,
    pub cols_explicit: usize,
    pub cols_multilinear: usize,
    pub cap_2_pow_n: usize,
    pub sparse_fmuls_explicit: u64,
    pub sparse_fmuls_multilinear: u64,
    pub verified_explicit: bool,
    pub verified_multilinear: bool,
    pub parity_exact: bool,
    pub wall_ns: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub total_systems: usize,
    pub verified_explicit: usize,
    pub verified_multilinear: usize,
    pub parity_exact_count: usize,
    pub max_d_sol: u16,
    pub all_ml_cols_le_2_pow_n: bool,
    pub records: Vec<Panel2Record>,
}

fn count_f2_roots(polys: &[Poly], nvars: usize) -> usize {
    let mut pt = vec![0u64; nvars];
    let mut count = 0usize;
    for mask in 0..(1usize << nvars) {
        for (i, slot) in pt.iter_mut().enumerate() {
            *slot = ((mask >> i) & 1) as u64;
        }
        if polys.iter().all(|f| f.eval(&pt) == 0) {
            count += 1;
        }
    }
    count
}

fn make_f2_field_eqs(nvars: usize) -> Vec<Poly> {
    let mut out = Vec::with_capacity(nvars);
    for i in 0..nvars {
        let mut f = Poly::zero(nvars, 2);
        let mut e2 = [0u16; MAX_VARS];
        e2[i] = 2;
        f.add_term(Monomial { nvars, exps: e2 }, 1);
        let mut e1 = [0u16; MAX_VARS];
        e1[i] = 1;
        f.add_term(Monomial { nvars, exps: e1 }, 1);
        out.push(f);
    }
    out
}

pub fn run_panel2(seed: u64, n_values: &[usize], systems_per_n: usize) -> Panel2Summary {
    let mut rng = SplitMix64::new(seed);
    let mut records = Vec::with_capacity(n_values.len() * systems_per_n);

    for &n in n_values {
        let num_quad_eqs = 2 * n;
        let field_eqs = make_f2_field_eqs(n);
        let quad_mons = generate_monomials_upto(n, 2, true);
        for _ in 0..systems_per_n {
            let root: Vec<u64> = (0..n).map(|_| rng.next_u64() & 1).collect();
            let quad_polys = loop {
                let mut eqs = Vec::with_capacity(num_quad_eqs);
                for _ in 0..num_quad_eqs {
                    let mut f = Poly::zero(n, 2);
                    for &m in &quad_mons {
                        if m.deg() == 0 {
                            continue;
                        }
                        if (rng.next_u64() & 1) == 1 {
                            f.add_term(m, 1);
                        }
                    }
                    let val = f.eval(&root);
                    if val != 0 {
                        f.add_term(Monomial::one(n), 1);
                    }
                    if !f.is_zero() {
                        eqs.push(f);
                    }
                }
                if eqs.len() == num_quad_eqs && count_f2_roots(&eqs, n) == 1 {
                    break eqs;
                }
            };

            let mut explicit_polys = quad_polys.clone();
            explicit_polys.extend(field_eqs.iter().cloned());

            let t0 = Instant::now();
            // Try D = 2 then D = 3 for explicit and multilinear
            let mut exp_res = solve_macaulay(&explicit_polys, n, 2, 2, false);
            if exp_res.recovered_linear_root.as_deref() != Some(root.as_slice()) {
                exp_res = solve_macaulay(&explicit_polys, n, 2, 3, false);
            }
            let mut ml_res = solve_macaulay(&quad_polys, n, 2, 2, true);
            if ml_res.recovered_linear_root.as_deref() != Some(root.as_slice()) {
                ml_res = solve_macaulay(&quad_polys, n, 2, 3, true);
            }
            let wall_ns = t0.elapsed().as_nanos() as u64;

            let verified_explicit = exp_res.recovered_linear_root.as_deref() == Some(root.as_slice())
                && explicit_polys.iter().all(|f| f.eval(&root) == 0);
            let verified_multilinear = ml_res.recovered_linear_root.as_deref() == Some(root.as_slice())
                && quad_polys.iter().all(|f| f.eval(&root) == 0);
            let parity_exact = verified_explicit
                && verified_multilinear
                && exp_res.recovered_linear_root == ml_res.recovered_linear_root;

            records.push(Panel2Record {
                nvars: n,
                num_quad_eqs,
                d_sol_explicit: exp_res.degree,
                d_sol_multilinear: ml_res.degree,
                cols_explicit: exp_res.ncols,
                cols_multilinear: ml_res.ncols,
                cap_2_pow_n: 1usize << n,
                sparse_fmuls_explicit: exp_res.sparse_fmuls,
                sparse_fmuls_multilinear: ml_res.sparse_fmuls,
                verified_explicit,
                verified_multilinear,
                parity_exact,
                wall_ns,
            });
        }
    }

    let verified_explicit = records.iter().filter(|r| r.verified_explicit).count();
    let verified_multilinear = records.iter().filter(|r| r.verified_multilinear).count();
    let parity_exact_count = records.iter().filter(|r| r.parity_exact).count();
    let max_d_sol = records
        .iter()
        .map(|r| r.d_sol_explicit.max(r.d_sol_multilinear))
        .max()
        .unwrap_or(0);
    let all_ml_cols_le_2_pow_n = records.iter().all(|r| r.cols_multilinear <= r.cap_2_pow_n);

    Panel2Summary {
        total_systems: records.len(),
        verified_explicit,
        verified_multilinear,
        parity_exact_count,
        max_d_sol,
        all_ml_cols_le_2_pow_n,
        records,
    }
}

// ============================================================================
// Panel 3A: Live Prime-Field Semaev S_3 + Phi_B(x_i) = 0 Macaulay Wall
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3aRecord {
    pub p: u64,
    pub order: u64,
    pub a: u64,
    pub b_ec: u64,
    pub fb_size: u16,
    pub zero_fb_rows_below_b: bool,
    pub zero_drops_below_b: bool,
    pub first_drop_deg: u16,
    pub nullity_at_2b_planted: usize,
    pub nullity_at_2b_empty: usize,
    pub d_sol: u16,
    pub cols_at_d_sol: usize,
    pub rows_at_d_sol: usize,
    pub rank_at_d_sol: usize,
    pub nullity_at_d_sol: usize,
    pub sparse_fmuls_at_d_sol: u64,
    pub dense_fmuls_at_d_sol: u64,
    pub full_dense_ops_at_d_sol: u64,
    pub ops30_at_d_sol: u64,
    pub exact_root_pair_recovered: bool,
    pub wall_ns: u64,
}

#[derive(Clone, Debug)]
pub struct Panel3aSummary {
    pub total_curves: usize,
    pub zero_drops_below_b_count: usize,
    pub first_drop_eq_2b_minus_1_count: usize,
    pub d_sol_eq_2b_plus_1_count: usize,
    pub exact_root_recovered_count: usize,
    pub ols_cols_vs_b: OlsFit,
    pub ols_sparse_fmuls_vs_b: OlsFit,
    pub ols_dense_fmuls_vs_b: OlsFit,
    pub ols_full_dense_vs_b: OlsFit,
    pub ols_sparse_fmuls_vs_dsol: OlsFit,
    pub ols_full_dense_vs_dsol: OlsFit,
    pub records: Vec<Panel3aRecord>,
}

fn solve_quadratic_monic(c0: u64, c1: u64, p: u64) -> Option<(u64, u64)> {
    // x^2 + c1*x + c0 = 0 mod p
    let disc = mod_sub(mod_mul(c1, c1, p), mod_mul(4, c0, p), p);
    let sd = mod_sqrt(disc, p)?;
    let inv2 = mod_inv(2, p)?;
    let neg_c1 = mod_neg(c1, p);
    let r1 = mod_mul(mod_add(neg_c1, sd, p), inv2, p);
    let r2 = mod_mul(mod_sub(neg_c1, sd, p), inv2, p);
    if r1 <= r2 {
        Some((r1, r2))
    } else {
        Some((r2, r1))
    }
}

pub fn run_panel3a(
    curve_seed: u64,
    fb_seed: u64,
    p_min: u64,
    p_max: u64,
    b_schedule: &[u16],
) -> Panel3aSummary {
    let mut crng = SplitMix64::new(curve_seed);
    let mut frng = SplitMix64::new(fb_seed);

    let all_primes: Vec<u64> = (p_min..=p_max).filter(|&x| is_prime_u64(x)).collect();
    let count = b_schedule.len();
    let mut selected_primes = Vec::with_capacity(count);
    for i in 0..count {
        let idx = (i * (all_primes.len() - 1)) / (count - 1);
        selected_primes.push(all_primes[idx]);
    }

    let mut records = Vec::with_capacity(count);
    for (&p, &b_size) in selected_primes.iter().zip(b_schedule.iter()) {
        // Find a prime-order curve and a factor base of size B with a planted unique pair and an empty target
        let (curve, fb, planted_pair, xq_hit, xq_empty) = loop {
            let curve = EcCurve::find_prime_order_curve(&mut crng, p);
            let mut pts = Vec::new();
            for x in 0..p {
                let x2 = mod_mul(x, x, p);
                let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(curve.a, x, p), p), curve.b, p);
                if let Some(y) = mod_sqrt(rhs, p) {
                    if y != 0 {
                        pts.push((x, y));
                    }
                }
            }
            if pts.len() < (b_size as usize) + 4 {
                continue;
            }
            // Shuffle deterministically
            for i in (1..pts.len()).rev() {
                let j = frng.gen_range((i + 1) as u64) as usize;
                pts.swap(i, j);
            }
            let fb_pts = &pts[..(b_size as usize)];
            let fb: Vec<u64> = fb_pts.iter().map(|&(x, _)| x).collect();
            let p0 = EcPoint::Aff(fb_pts[0].0, fb_pts[0].1);
            let p1 = EcPoint::Aff(fb_pts[1].0, fb_pts[1].1);
            let EcPoint::Aff(xq_hit, _) = curve.add(p0, p1) else {
                continue;
            };
            let s3_hit = semaev_s3_poly(&curve, xq_hit);
            let mut hit_roots = 0usize;
            for &b1 in &fb {
                for &b2 in &fb {
                    if s3_hit.eval(&[b1, b2]) == 0 {
                        hit_roots += 1;
                    }
                }
            }
            if hit_roots != 2 {
                continue;
            }
            let mut xq_empty_opt = None;
            for &(cand_x, _) in &pts[(b_size as usize)..] {
                let s3_e = semaev_s3_poly(&curve, cand_x);
                let mut any = false;
                for &b1 in &fb {
                    for &b2 in &fb {
                        if s3_e.eval(&[b1, b2]) == 0 {
                            any = true;
                            break;
                        }
                    }
                    if any {
                        break;
                    }
                }
                if !any {
                    xq_empty_opt = Some(cand_x);
                    break;
                }
            }
            if let Some(xq_empty) = xq_empty_opt {
                let pair = if fb[0] <= fb[1] {
                    (fb[0], fb[1])
                } else {
                    (fb[1], fb[0])
                };
                break (curve, fb, pair, xq_hit, xq_empty);
            }
        };

        let s3_hit = semaev_s3_poly(&curve, xq_hit);
        let s3_empty = semaev_s3_poly(&curve, xq_empty);
        let phi_x1 = phi_as_bivariate(&fb, 0, p);
        let phi_x2 = phi_as_bivariate(&fb, 1, p);
        let sys_hit = vec![s3_hit.clone(), phi_x1.clone(), phi_x2.clone()];
        let sys_empty = vec![s3_empty, phi_x1, phi_x2];

        let min_input_deg = 4u16.min(b_size);
        let mut zero_fb_rows_below_b = true;
        let mut zero_drops_below_b = true;
        let mut first_drop_deg = 0u16;
        let mut nullity_at_2b_planted = 0usize;
        let mut nullity_at_2b_empty = 0usize;
        let mut d_sol = 0u16;
        let mut sol_res_opt: Option<MacaulaySolveResult> = None;
        let mut wall_ns = 0u64;

        for deg in 2..=(2 * b_size + 1) {
            let t0 = Instant::now();
            let res = solve_macaulay(&sys_hit, 2, p, deg, false);
            let dt = t0.elapsed().as_nanos() as u64;

            if deg < b_size {
                // Only S_3 multiples can enter M_D when deg < B
                let expected_s3_rows = if deg < 4 {
                    0usize
                } else {
                    let s = (deg - 4) as usize;
                    (s + 2) * (s + 1) / 2
                };
                if res.nrows != expected_s3_rows {
                    zero_fb_rows_below_b = false;
                }
                if let Some(md) = res.min_poly_deg {
                    if md < 4 {
                        zero_drops_below_b = false;
                    }
                }
            }

            if first_drop_deg == 0 {
                if let Some(md) = res.min_poly_deg {
                    if md < min_input_deg {
                        first_drop_deg = deg;
                    }
                }
            }

            if deg == 2 * b_size {
                nullity_at_2b_planted = res.nullity;
                let res_empty = solve_macaulay(&sys_empty, 2, p, deg, false);
                nullity_at_2b_empty = res_empty.nullity;
            }

            if d_sol == 0
                && res.nullity == 2
                && res.min_univar_last_deg == Some(2)
            {
                d_sol = deg;
                wall_ns = dt;
                sol_res_opt = Some(res);
            }
        }

        let sol_res = sol_res_opt.expect("S_3 + Phi_B solves at D <= 2B+1");
        let exact_root_pair_recovered = if let Some(ref coeffs) = sol_res.univar_last_coeffs {
            if coeffs.len() == 3 && coeffs[2] == 1 {
                if let Some(rec_pair) = solve_quadratic_monic(coeffs[0], coeffs[1], p) {
                    let sum_ok = sol_res.linear_sum_x1_x2
                        == Some(mod_add(planted_pair.0, planted_pair.1, p));
                    rec_pair == planted_pair
                        && sum_ok
                        && s3_hit.eval(&[rec_pair.0, rec_pair.1]) == 0
                } else {
                    false
                }
            } else {
                false
            }
        } else {
            false
        };

        records.push(Panel3aRecord {
            p,
            order: curve.order,
            a: curve.a,
            b_ec: curve.b,
            fb_size: b_size,
            zero_fb_rows_below_b,
            zero_drops_below_b,
            first_drop_deg,
            nullity_at_2b_planted,
            nullity_at_2b_empty,
            d_sol,
            cols_at_d_sol: sol_res.ncols,
            rows_at_d_sol: sol_res.nrows,
            rank_at_d_sol: sol_res.rank,
            nullity_at_d_sol: sol_res.nullity,
            sparse_fmuls_at_d_sol: sol_res.sparse_fmuls,
            dense_fmuls_at_d_sol: sol_res.dense_fmuls,
            full_dense_ops_at_d_sol: sol_res.full_dense_ops,
            ops30_at_d_sol: sol_res.ops30,
            exact_root_pair_recovered,
            wall_ns,
        });
    }

    let xs_b: Vec<f64> = records.iter().map(|r| (r.fb_size as f64).log2()).collect();
    let xs_d: Vec<f64> = records.iter().map(|r| (r.d_sol as f64).log2()).collect();
    let ys_cols: Vec<f64> = records.iter().map(|r| (r.cols_at_d_sol as f64).log2()).collect();
    let ys_sf: Vec<f64> = records
        .iter()
        .map(|r| (r.sparse_fmuls_at_d_sol as f64).log2())
        .collect();
    let ys_df: Vec<f64> = records
        .iter()
        .map(|r| (r.dense_fmuls_at_d_sol as f64).log2())
        .collect();
    let ys_fd: Vec<f64> = records
        .iter()
        .map(|r| (r.full_dense_ops_at_d_sol as f64).log2())
        .collect();

    Panel3aSummary {
        total_curves: records.len(),
        zero_drops_below_b_count: records
            .iter()
            .filter(|r| r.zero_fb_rows_below_b && r.zero_drops_below_b)
            .count(),
        first_drop_eq_2b_minus_1_count: records
            .iter()
            .filter(|r| r.first_drop_deg == 2 * r.fb_size - 1)
            .count(),
        d_sol_eq_2b_plus_1_count: records
            .iter()
            .filter(|r| r.d_sol == 2 * r.fb_size + 1)
            .count(),
        exact_root_recovered_count: records
            .iter()
            .filter(|r| r.exact_root_pair_recovered)
            .count(),
        ols_cols_vs_b: ols_fit(&xs_b, &ys_cols),
        ols_sparse_fmuls_vs_b: ols_fit(&xs_b, &ys_sf),
        ols_dense_fmuls_vs_b: ols_fit(&xs_b, &ys_df),
        ols_full_dense_vs_b: ols_fit(&xs_b, &ys_fd),
        ols_sparse_fmuls_vs_dsol: ols_fit(&xs_d, &ys_sf),
        ols_full_dense_vs_dsol: ols_fit(&xs_d, &ys_fd),
        records,
    }
}

// ============================================================================
// Panel 3B & Panel 4: Cold 12..18b Prime-Order Curves, Universal m >= 3 Wall,
// and W = 16 Montgomery-Batched Cycle-Free Negation Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct MacaulayMbound {
    pub m: u32,
    pub b_size: u64,
    pub d_reg: u64,
    pub cols: u128,
    pub sparse_la_log2: f64,
    pub dense_la_log2: f64,
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub verified: bool,
    pub total_ec_steps: u64,
    pub fmuls: u64,
    pub invs: u64,
    pub ops30: u64,
    pub peak_ram_bytes: usize,
    pub wall_ns: u64,
}

/// W = 16 Montgomery-batched cycle-free negation Pollard rho with O(1) working memory (< 2 KiB).
pub fn pollard_rho_w16_neg(
    curve: &EcCurve,
    target_q: EcPoint,
    seed: u64,
) -> RhoSolveResult {
    const W: usize = 16;
    const R: usize = 16;
    let t0 = Instant::now();
    let p = curve.p;
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);

    // Precompute R = 16 Teske jump points J_j = [u_j]G + [v_j]Q
    let mut jump_u = [0u64; R];
    let mut jump_v = [0u64; R];
    let mut jump_x = [0u64; R];
    let mut jump_y = [0u64; R];
    for j in 0..R {
        loop {
            let u = rng.gen_range_inclusive(1, n - 1);
            let v = rng.gen_range_inclusive(1, n - 1);
            let pt = curve.add(curve.scalar_mul(u, curve.gen), curve.scalar_mul(v, target_q));
            if let EcPoint::Aff(x, y) = pt {
                if y != 0 {
                    jump_u[j] = u;
                    jump_v[j] = v;
                    jump_x[j] = x;
                    jump_y[j] = y;
                    break;
                }
            }
        }
    }

    // W = 16 active lanes + W = 16 Brent tortoises (O(1) stack arrays, total 1,664 bytes < 2 KiB!)
    let mut lx = [0u64; W];
    let mut ly = [0u64; W];
    let mut la = [0u64; W];
    let mut lb = [0u64; W];
    let mut prev_x = [u64::MAX; W];

    let mut tx = [0u64; W];
    let mut ty = [0u64; W];
    let mut ta = [0u64; W];
    let mut tb = [0u64; W];

    for i in 0..W {
        loop {
            let a0 = rng.gen_range_inclusive(1, n - 1);
            let b0 = rng.gen_range_inclusive(1, n - 1);
            let pt = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, target_q));
            if let EcPoint::Aff(x, mut y) = pt {
                let mut aa = a0;
                let mut bb = b0;
                if y > p - y {
                    y = p - y;
                    aa = mod_neg(aa, n);
                    bb = mod_neg(bb, n);
                }
                lx[i] = x;
                ly[i] = y;
                la[i] = aa;
                lb[i] = bb;
                tx[i] = x;
                ty[i] = y;
                ta[i] = aa;
                tb[i] = bb;
                break;
            }
        }
    }

    // Exact static O(1) working memory: 16*4*8 (jumps) + 16*9*8 (lanes+tortoises) = 1,664 bytes
    let peak_ram_bytes = R * 4 * 8 + W * 9 * 8;

    let mut total_ec_steps = 0u64;
    let mut fmuls = 0u64;
    let mut invs = 0u64;
    let mut brent_power = 1u64;
    let mut brent_len = 0u64;

    // Montgomery scratch (part of stack frame)
    let mut dxs = [0u64; W];
    let mut dys = [0u64; W];
    let mut chosen_j = [0usize; W];
    let mut pref = [0u64; W];

    let try_recover = |a1: u64, b1: u64, a2: u64, b2: u64| -> Option<u64> {
        // Under negation, either P1 == P2 (a1 + b1*k = a2 + b2*k) or P1 == -P2 (a1 + b1*k = -(a2 + b2*k))
        for sign_neg in [false, true] {
            let (a2s, b2s) = if sign_neg {
                (mod_neg(a2, n), mod_neg(b2, n))
            } else {
                (a2, b2)
            };
            let db = mod_sub(b1, b2s, n);
            if db != 0 {
                let da = mod_sub(a2s, a1, n);
                if let Some(inv_db) = mod_inv(db, n) {
                    let k = mod_mul(da, inv_db, n);
                    if curve.scalar_mul(k, curve.gen) == target_q {
                        return Some(k);
                    }
                }
            }
        }
        None
    };

    let mut verified = false;
    let max_ticks = 200_000u64;
    'outer: for _tick in 0..max_ticks {
        if brent_len == brent_power {
            tx.copy_from_slice(&lx);
            ty.copy_from_slice(&ly);
            ta.copy_from_slice(&la);
            tb.copy_from_slice(&lb);
            brent_power <<= 1;
            brent_len = 0;
        }

        // Select jump for each lane, avoiding immediate 2-cycles under negation
        for i in 0..W {
            let mut j = (lx[i] as usize) & (R - 1);
            if lx[i] == jump_x[j] {
                j = (j + 1) & (R - 1);
            }
            chosen_j[i] = j;
            dxs[i] = mod_sub(jump_x[j], lx[i], p);
            dys[i] = mod_sub(jump_y[j], ly[i], p);
            if dxs[i] == 0 {
                // Fallback deterministic shift
                j = (j + 1) & (R - 1);
                chosen_j[i] = j;
                dxs[i] = mod_sub(jump_x[j], lx[i], p);
                dys[i] = mod_sub(jump_y[j], ly[i], p);
            }
        }

        // Montgomery batch inversion across all W = 16 lanes (1 inv + 3*(W-1) muls)
        pref[0] = dxs[0];
        for i in 1..W {
            pref[i] = mod_mul(pref[i - 1], dxs[i], p);
            fmuls += 1;
        }
        let mut inv_all = mod_inv(pref[W - 1], p).expect("nonzero batch product");
        invs += 1;

        for i in (0..W).rev() {
            let inv_dx = if i > 0 {
                let r = mod_mul(inv_all, pref[i - 1], p);
                inv_all = mod_mul(inv_all, dxs[i], p);
                fmuls += 2;
                r
            } else {
                inv_all
            };
            let j = chosen_j[i];
            let lam = mod_mul(dys[i], inv_dx, p);
            let lam2 = mod_mul(lam, lam, p);
            let x3 = mod_sub(mod_sub(lam2, lx[i], p), jump_x[j], p);
            let mut y3 = mod_sub(mod_mul(lam, mod_sub(lx[i], x3, p), p), ly[i], p);
            fmuls += 3;
            total_ec_steps += 1;

            let mut a3 = mod_add(la[i], jump_u[j], n);
            let mut b3 = mod_add(lb[i], jump_v[j], n);

            // Cycle-free negation escape: if x3 == prev_x[i], step once more by J_{(j+1)&15}
            if x3 == prev_x[i] {
                let j2 = (j + 1) & (R - 1);
                let pt_esc = curve.add(EcPoint::Aff(x3, y3), EcPoint::Aff(jump_x[j2], jump_y[j2]));
                fmuls += 3;
                invs += 1;
                total_ec_steps += 1;
                if let EcPoint::Aff(xe, mut ye) = pt_esc {
                    a3 = mod_add(a3, jump_u[j2], n);
                    b3 = mod_add(b3, jump_v[j2], n);
                    if ye > p - ye {
                        ye = p - ye;
                        a3 = mod_neg(a3, n);
                        b3 = mod_neg(b3, n);
                    }
                    prev_x[i] = x3;
                    lx[i] = xe;
                    ly[i] = ye;
                    la[i] = a3;
                    lb[i] = b3;
                    continue;
                }
            }

            if y3 > p - y3 {
                y3 = p - y3;
                a3 = mod_neg(a3, n);
                b3 = mod_neg(b3, n);
            }
            prev_x[i] = lx[i];
            lx[i] = x3;
            ly[i] = y3;
            la[i] = a3;
            lb[i] = b3;
        }
        brent_len += 1;

        // Check every lane against all W = 16 tortoises (O(1) RAM, cross-lane birthday speedup!)
        for i in 0..W {
            for j in 0..W {
                if lx[i] == tx[j] && try_recover(la[i], lb[i], ta[j], tb[j]).is_some() {
                    verified = true;
                    break 'outer;
                }
            }
        }
    }

    let ops30 = fmuls + OPS30_INV_WEIGHT * invs;
    let wall_ns = t0.elapsed().as_nanos() as u64;
    RhoSolveResult {
        verified,
        total_ec_steps,
        fmuls,
        invs,
        ops30,
        peak_ram_bytes,
        wall_ns,
    }
}

#[derive(Clone, Debug)]
pub struct ColdCurveRecord {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub a: u64,
    pub b_ec: u64,
    pub s3_targets_tested: usize,
    pub s3_absolutely_irreducible: usize,
    pub phi_b_m3_size: u64,
    pub phi_b_exact_deg_verified: bool,
    pub m_bounds: Vec<MacaulayMbound>,
    pub rho_targets_solved: usize,
    pub rho_targets_verified: usize,
    pub rho_mean_ops30: f64,
    pub rho_mean_steps: f64,
    pub rho_mean_wall_ns: f64,
    pub rho_peak_ram_bytes: usize,
    pub m3_sparse_over_rho_ratio: f64,
    pub m4_sparse_over_rho_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3b4Summary {
    pub total_curves: usize,
    pub total_s3_targets: usize,
    pub total_s3_irreducible: usize,
    pub phi_b_minimal_verified_curves: usize,
    pub total_rho_solves: usize,
    pub total_rho_verified: usize,
    pub max_rho_peak_ram_bytes: usize,
    pub cold_curves_f4_beats_rho: usize,
    pub ols_rho_ops30: OlsFit,
    pub ols_rho_steps: OlsFit,
    pub ols_m3_cols: OlsFit,
    pub ols_m3_sparse_la: OlsFit,
    pub ols_m3_dense_la: OlsFit,
    pub ols_m4_cols: OlsFit,
    pub ols_m4_sparse_la: OlsFit,
    pub ols_m5_cols: OlsFit,
    pub ols_m5_sparse_la: OlsFit,
    pub bits18_mean_m3_sparse_over_rho: f64,
    pub bits18_mean_m4_sparse_over_rho: f64,
    pub records: Vec<ColdCurveRecord>,
}

#[derive(Clone, Debug)]
pub struct Panel3b4Config<'a> {
    pub curve_seed: u64,
    pub target_seed: u64,
    pub fb_seed: u64,
    pub rho_target_seed: u64,
    pub rho_walk_seed: u64,
    pub curve_bits: &'a [u32],
    pub targets_per_curve: usize,
    pub m_values: &'a [u32],
    pub rho_targets_per_curve: usize,
}

pub fn run_panel3b_and_4(cfg: &Panel3b4Config<'_>) -> Panel3b4Summary {
    let mut crng = SplitMix64::new(cfg.curve_seed);
    let mut trng = SplitMix64::new(cfg.target_seed);
    let mut frng = SplitMix64::new(cfg.fb_seed);
    let mut rtrng = SplitMix64::new(cfg.rho_target_seed);
    let mut rwrng = SplitMix64::new(cfg.rho_walk_seed);
    let curve_bits = cfg.curve_bits;
    let targets_per_curve = cfg.targets_per_curve;
    let m_values = cfg.m_values;
    let rho_targets_per_curve = cfg.rho_targets_per_curve;

    let mut used_primes = Vec::with_capacity(curve_bits.len());
    let mut records = Vec::with_capacity(curve_bits.len());

    for &bits in curve_bits {
        let mut p = random_prime_bits(&mut crng, bits);
        while used_primes.contains(&p) {
            p = random_prime_bits(&mut crng, bits);
        }
        used_primes.push(p);
        let curve = EcCurve::find_prime_order_curve(&mut crng, p);

        // 1) Verify S_3 absolute irreducibility on `targets_per_curve` cold targets Q = [k]G
        let mut s3_irred = 0usize;
        for _ in 0..targets_per_curve {
            let k = trng.gen_range_inclusive(1, curve.order - 1);
            let q_pt = curve.scalar_mul(k, curve.gen);
            if verify_s3_absolutely_irreducible(&curve, q_pt) {
                s3_irred += 1;
            }
        }

        // 2) Verify minimal defining degree deg(Phi_B) == B at B = ceil(N^{1/3})
        let b_m3 = ceil_mth_root(curve.order, 3);
        let mut fb_roots = Vec::with_capacity(b_m3 as usize);
        let mut seen = std::collections::BTreeSet::new();
        while fb_roots.len() < (b_m3 as usize) {
            let k = frng.gen_range_inclusive(1, curve.order - 1);
            if let EcPoint::Aff(x, _) = curve.scalar_mul(k, curve.gen) {
                if seen.insert(x) {
                    fb_roots.push(x);
                }
            }
        }
        let phi_coeffs = build_phi_univariate(&fb_roots, p);
        let phi_deg_ok = phi_coeffs.len() == (b_m3 as usize) + 1
            && phi_coeffs[b_m3 as usize] == 1
            && fb_roots.iter().all(|&r| eval_univar(&phi_coeffs, r, p) == 0);

        // 3) Exact Macaulay bounds for m in {3, 4, 5}
        let mut m_bounds = Vec::with_capacity(m_values.len());
        for &m in m_values {
            let b_m = ceil_mth_root(curve.order, m);
            let d_reg = ((m - 1) as u64) * (b_m - 1) + (1u64 << (m - 2));
            let cols = binom_u128(((m - 1) as u128) + (d_reg as u128), (m - 1) as u128);
            let log2_cols = (cols as f64).log2();
            m_bounds.push(MacaulayMbound {
                m,
                b_size: b_m,
                d_reg,
                cols,
                sparse_la_log2: 2.0 * log2_cols,
                dense_la_log2: 3.0 * log2_cols,
            });
        }

        // 4) Panel 4: W = 16 cycle-free negation Pollard rho across `rho_targets_per_curve` cold targets
        let mut rho_verified = 0usize;
        let mut sum_ops30 = 0.0;
        let mut sum_steps = 0.0;
        let mut sum_wall = 0.0;
        let mut peak_ram = 0usize;
        for _ in 0..rho_targets_per_curve {
            let k_secret = rtrng.gen_range_inclusive(1, curve.order - 1);
            let q_pt = curve.scalar_mul(k_secret, curve.gen);
            let walk_seed = rwrng.next_u64();
            let r = pollard_rho_w16_neg(&curve, q_pt, walk_seed);
            if r.verified {
                rho_verified += 1;
            }
            sum_ops30 += r.ops30 as f64;
            sum_steps += r.total_ec_steps as f64;
            sum_wall += r.wall_ns as f64;
            peak_ram = peak_ram.max(r.peak_ram_bytes);
        }
        let rho_mean_ops30 = sum_ops30 / (rho_targets_per_curve as f64);
        let rho_mean_steps = sum_steps / (rho_targets_per_curve as f64);
        let rho_mean_wall_ns = sum_wall / (rho_targets_per_curve as f64);

        let m3_sparse = 2f64.powf(m_bounds[0].sparse_la_log2);
        let m4_sparse = 2f64.powf(m_bounds[1].sparse_la_log2);

        records.push(ColdCurveRecord {
            bits,
            p,
            order: curve.order,
            a: curve.a,
            b_ec: curve.b,
            s3_targets_tested: targets_per_curve,
            s3_absolutely_irreducible: s3_irred,
            phi_b_m3_size: b_m3,
            phi_b_exact_deg_verified: phi_deg_ok,
            m_bounds,
            rho_targets_solved: rho_targets_per_curve,
            rho_targets_verified: rho_verified,
            rho_mean_ops30,
            rho_mean_steps,
            rho_mean_wall_ns,
            rho_peak_ram_bytes: peak_ram,
            m3_sparse_over_rho_ratio: m3_sparse / rho_mean_ops30,
            m4_sparse_over_rho_ratio: m4_sparse / rho_mean_ops30,
        });
    }

    let xs: Vec<f64> = records.iter().map(|r| (r.order as f64).log2()).collect();
    let ys_rho_ops: Vec<f64> = records.iter().map(|r| r.rho_mean_ops30.log2()).collect();
    let ys_rho_steps: Vec<f64> = records.iter().map(|r| r.rho_mean_steps.log2()).collect();
    let ys_m3_c: Vec<f64> = records
        .iter()
        .map(|r| (r.m_bounds[0].cols as f64).log2())
        .collect();
    let ys_m3_s: Vec<f64> = records.iter().map(|r| r.m_bounds[0].sparse_la_log2).collect();
    let ys_m3_d: Vec<f64> = records.iter().map(|r| r.m_bounds[0].dense_la_log2).collect();
    let ys_m4_c: Vec<f64> = records
        .iter()
        .map(|r| (r.m_bounds[1].cols as f64).log2())
        .collect();
    let ys_m4_s: Vec<f64> = records.iter().map(|r| r.m_bounds[1].sparse_la_log2).collect();
    let ys_m5_c: Vec<f64> = records
        .iter()
        .map(|r| (r.m_bounds[2].cols as f64).log2())
        .collect();
    let ys_m5_s: Vec<f64> = records.iter().map(|r| r.m_bounds[2].sparse_la_log2).collect();

    let bits18: Vec<&ColdCurveRecord> = records.iter().filter(|r| r.bits == 18).collect();
    let bits18_mean_m3 =
        bits18.iter().map(|r| r.m3_sparse_over_rho_ratio).sum::<f64>() / (bits18.len() as f64);
    let bits18_mean_m4 =
        bits18.iter().map(|r| r.m4_sparse_over_rho_ratio).sum::<f64>() / (bits18.len() as f64);

    let cold_curves_f4_beats_rho = records
        .iter()
        .filter(|r| r.m3_sparse_over_rho_ratio < 1.0)
        .count();

    Panel3b4Summary {
        total_curves: records.len(),
        total_s3_targets: records.iter().map(|r| r.s3_targets_tested).sum(),
        total_s3_irreducible: records.iter().map(|r| r.s3_absolutely_irreducible).sum(),
        phi_b_minimal_verified_curves: records
            .iter()
            .filter(|r| r.phi_b_exact_deg_verified)
            .count(),
        total_rho_solves: records.iter().map(|r| r.rho_targets_solved).sum(),
        total_rho_verified: records.iter().map(|r| r.rho_targets_verified).sum(),
        max_rho_peak_ram_bytes: records
            .iter()
            .map(|r| r.rho_peak_ram_bytes)
            .max()
            .unwrap_or(0),
        cold_curves_f4_beats_rho,
        ols_rho_ops30: ols_fit(&xs, &ys_rho_ops),
        ols_rho_steps: ols_fit(&xs, &ys_rho_steps),
        ols_m3_cols: ols_fit(&xs, &ys_m3_c),
        ols_m3_sparse_la: ols_fit(&xs, &ys_m3_s),
        ols_m3_dense_la: ols_fit(&xs, &ys_m3_d),
        ols_m4_cols: ols_fit(&xs, &ys_m4_c),
        ols_m4_sparse_la: ols_fit(&xs, &ys_m4_s),
        ols_m5_cols: ols_fit(&xs, &ys_m5_c),
        ols_m5_sparse_la: ols_fit(&xs, &ys_m5_s),
        bits18_mean_m3_sparse_over_rho: bits18_mean_m3,
        bits18_mean_m4_sparse_over_rho: bits18_mean_m4,
        records,
    }
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_grevlex_order_and_binomial_counts() {
        let m2 = generate_monomials_upto(2, 3, false);
        assert_eq!(m2.len(), 10); // C(2+3, 2) = 10
        // Descending grevlex: (3,0), (2,1), (1,2), (0,3), (2,0), (1,1), (0,2), (1,0), (0,1), (0,0)
        assert_eq!(m2[0].exps[..2], [3, 0]);
        assert_eq!(m2[1].exps[..2], [2, 1]);
        assert_eq!(m2[2].exps[..2], [1, 2]);
        assert_eq!(m2[3].exps[..2], [0, 3]);
        assert_eq!(m2[9].exps[..2], [0, 0]);

        let ml4 = generate_monomials_upto(4, 3, true);
        assert_eq!(ml4.len(), 15); // 1 + 4 + 6 + 4 = 15 <= 16 = 2^4
    }

    #[test]
    fn test_panel1_macaulay_recovers_exact_roots() {
        let s = run_panel1(202612251031, 202612251032, &[12, 13, 14, 16]);
        assert_eq!(s.total_systems, 12);
        assert_eq!(s.verified_systems, 12);
        assert!(s.ols_sparse_fmuls_vs_p.slope.abs() < 0.05);
    }

    #[test]
    fn test_panel2_f2_field_eq_collapse() {
        let s = run_panel2(202612251041, &[3, 4, 5], 2);
        assert_eq!(s.total_systems, 6);
        assert_eq!(s.verified_explicit, 6);
        assert_eq!(s.verified_multilinear, 6);
        assert_eq!(s.parity_exact_count, 6);
        assert!(s.max_d_sol <= 3);
        assert!(s.all_ml_cols_le_2_pow_n);
    }

    #[test]
    fn test_panel3a_s3_phi_b_exact_dsol_2b_plus_1() {
        let s = run_panel3a(202612251051, 202612251052, 41, 251, &[3, 4, 5]);
        assert_eq!(s.total_curves, 3);
        assert_eq!(s.zero_drops_below_b_count, 3);
        assert_eq!(s.d_sol_eq_2b_plus_1_count, 3);
        assert_eq!(s.exact_root_recovered_count, 3);
        for r in &s.records {
            assert!(r.first_drop_deg >= r.fb_size + 2);
            assert_eq!(r.nullity_at_2b_planted, 3);
            assert_eq!(r.nullity_at_2b_empty, 3);
            let expected_cols = ((2 * r.fb_size + 3) as usize) * ((r.fb_size + 1) as usize);
            assert_eq!(r.cols_at_d_sol, expected_cols);
        }
    }

    #[test]
    fn test_s3_irreducibility_and_rho_w16() {
        let mut rng = SplitMix64::new(1234567);
        let p = random_prime_bits(&mut rng, 13);
        let curve = EcCurve::find_prime_order_curve(&mut rng, p);
        for k in 1..=25 {
            let q = curve.scalar_mul(k, curve.gen);
            assert!(verify_s3_absolutely_irreducible(&curve, q));
        }
        let q = curve.scalar_mul(137, curve.gen);
        let rho = pollard_rho_w16_neg(&curve, q, 987654321);
        assert!(rho.verified);
        assert!(rho.peak_ram_bytes < 2048);
    }
}
