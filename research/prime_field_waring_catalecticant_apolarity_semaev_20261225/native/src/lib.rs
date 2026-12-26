#![forbid(unsafe_code)]

//! Wave 66B (`PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225`):
//! Zero-dependency exact `F_p` Waring symmetric tensor rank, Sylvester apolarity,
//! catalecticant matrix rank (`Cat_{2,2}(tilde_S3)` and `Cat_{k,d-k}(tilde_S4)`),
//! polynomial-value vs zero-indicator rank separation, and `W = 16` Pollard rho probe.

use std::collections::HashSet;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1)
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_nonzero(&mut self, p: u64) -> u64 {
        1 + self.gen_range(p - 1)
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

// ============================================================================
// 2. Exact Prime Field F_p Arithmetic & Number Theory
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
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
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn i128_mod(x: i128, p: u64) -> u64 {
    let m = p as i128;
    let r = x % m;
    if r < 0 {
        (r + m) as u64
    } else {
        r as u64
    }
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, p: u64) -> u64 {
    assert!(a != 0 && a < p, "inv_mod called on zero");
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, a as i128);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "inv_mod: modulus not coprime");
    if t < 0 {
        (t + p as i128) as u64
    } else {
        t as u64
    }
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
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn jacobi_symbol(mut a: u64, mut n: u64) -> i32 {
    assert!(n > 0 && (n & 1) == 1);
    a %= n;
    let mut result = 1i32;
    while a != 0 {
        while (a & 1) == 0 {
            a >>= 1;
            let n8 = n & 7;
            if n8 == 3 || n8 == 5 {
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

pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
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
        let r = pow_mod(n, (p + 1) >> 2, p);
        return Some(r);
    }
    // Tonelli-Shanks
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
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

pub fn sample_prime(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((8..=56).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let span = lo;
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand > 13 && is_prime_u64(cand) {
            return cand;
        }
    }
}

// ============================================================================
// 3. Exact Short-Weierstrass Elliptic Curve E(F_p) & W=16 Pollard Rho
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

impl EcCurve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn discriminant_norm(&self) -> u64 {
        let a2 = mul_mod(self.a, self.a, self.p);
        let a3 = mul_mod(a2, self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p)
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, neg_mod(y, self.p)),
        }
    }

    pub fn double(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    return EcPoint::Infinity;
                }
                let x2 = mul_mod(x, x, self.p);
                let num = add_mod(mul_mod(3, x2, self.p), self.a, self.p);
                let den = add_mod(y, y, self.p);
                let lam = mul_mod(num, inv_mod(den, self.p), self.p);
                let lam2 = mul_mod(lam, lam, self.p);
                let xr = sub_mod(lam2, add_mod(x, x, self.p), self.p);
                let yr = sub_mod(mul_mod(lam, sub_mod(x, xr, self.p), self.p), y, self.p);
                EcPoint::Affine(xr, yr)
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Infinity, q) => q,
            (p, EcPoint::Infinity) => p,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        EcPoint::Infinity
                    } else {
                        self.double(p1)
                    }
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p), self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let xr = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let yr = sub_mod(mul_mod(lam, sub_mod(x1, xr, self.p), self.p), y1, self.p);
                    EcPoint::Affine(xr, yr)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.double(pt);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPoint {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 {
                    neg_mod(y, self.p)
                } else {
                    y
                };
                return EcPoint::Affine(x, y);
            }
        }
    }
}

/// Exact order #E(F_p) via Legendre/Jacobi sum for p <= 2^{16},
/// or Hasse-interval BSGS (Shanks-Mestre) for larger primes.
pub fn count_curve_order(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> u64 {
    if p <= (1u64 << 15) {
        let mut sum: i64 = (p as i64) + 1;
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
            sum += jacobi_symbol(rhs, p) as i64;
        }
        return sum as u64;
    }
    // Hasse-interval BSGS on E(F_p)
    let curve = EcCurve { p, a, b, order: 0 };
    let h_rad = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
    let lo = (p + 1).saturating_sub(h_rad);
    let hi = p + 1 + h_rad;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    // Try a few random points until a single multiple lies in [lo, hi]
    for _ in 0..16 {
        let pt = curve.random_point(rng);
        if pt == EcPoint::Infinity {
            continue;
        }
        let mut baby = std::collections::HashMap::with_capacity((m as usize) * 2);
        let mut cur = EcPoint::Infinity;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = curve.add(cur, pt);
        }
        let step = cur; // [m] pt
        let mut base = curve.scalar_mul(pt, lo);
        let mut cands = Vec::new();
        let n_steps = (width / m) + 2;
        for i in 0..=n_steps {
            let neg_base = curve.neg(base);
            if let Some(&j) = baby.get(&neg_base) {
                let ord = lo + i * m + j;
                if ord >= lo && ord <= hi && curve.scalar_mul(pt, ord) == EcPoint::Infinity {
                    cands.push(ord);
                }
            }
            if let Some(&j) = baby.get(&base) {
                let ord = (lo + i * m).saturating_sub(j);
                if ord >= lo && ord <= hi && curve.scalar_mul(pt, ord) == EcPoint::Infinity {
                    cands.push(ord);
                }
            }
            base = curve.add(base, step);
        }
        cands.sort_unstable();
        cands.dedup();
        if cands.len() == 1 {
            return cands[0];
        }
    }
    // Fallback exact Jacobi sum
    let mut sum: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        sum += jacobi_symbol(rhs, p) as i64;
    }
    sum as u64
}

pub fn sample_prime_order_curve(rng: &mut SplitMix64, bits: u32) -> (EcCurve, EcPoint) {
    loop {
        let p = sample_prime(rng, bits);
        for _ in 0..64 {
            let a = rng.gen_nonzero(p);
            let b = rng.gen_nonzero(p);
            let tmp = EcCurve { p, a, b, order: 0 };
            if tmp.discriminant_norm() == 0 {
                continue;
            }
            let ord = count_curve_order(p, a, b, rng);
            if ord != p && is_prime_u64(ord) {
                let curve = EcCurve { p, a, b, order: ord };
                let g = loop {
                    let pt = curve.random_point(rng);
                    if pt != EcPoint::Infinity {
                        assert_eq!(curve.scalar_mul(pt, ord), EcPoint::Infinity);
                        break pt;
                    }
                };
                return (curve, g);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_recovered: u64,
    pub steps: u64,
    pub restarts: u32,
    pub verified: bool,
}

/// Zero-dependency Teske W=16 adding-walk Pollard rho with Brent cycle detection.
pub fn pollard_rho_w16(
    curve: &EcCurve,
    g: EcPoint,
    q: EcPoint,
    rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.order;
    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        let mut step_pt = [EcPoint::Infinity; 16];
        for i in 0..16 {
            step_a[i] = rng.gen_range(n);
            step_b[i] = rng.gen_range(n);
            let p1 = curve.scalar_mul(g, step_a[i]);
            let p2 = curve.scalar_mul(q, step_b[i]);
            step_pt[i] = curve.add(p1, p2);
        }

        let walk_step = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64) {
            let idx = match pt {
                EcPoint::Infinity => 0usize,
                EcPoint::Affine(x, _) => (x & 15) as usize,
            };
            let npt = curve.add(pt, step_pt[idx]);
            let na = add_mod(a, step_a[idx], n);
            let nb = add_mod(b, step_b[idx], n);
            (npt, na, nb)
        };

        let a0 = rng.gen_range(n);
        let b0 = rng.gen_range(n);
        let p0 = curve.add(curve.scalar_mul(g, a0), curve.scalar_mul(q, b0));

        let mut tort = (p0, a0, b0);
        let mut hare = walk_step(p0, a0, b0);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = walk_step(hare.0, hare.1, hare.2);
            lam += 1;
            total_steps += 1;
        }

        let db = sub_mod(tort.2, hare.2, n);
        if db != 0 {
            let da = sub_mod(hare.1, tort.1, n);
            let k = mul_mod(da, inv_mod(db, n), n);
            let verified = curve.scalar_mul(g, k) == q;
            if verified {
                return RhoResult {
                    k_recovered: k,
                    steps: total_steps,
                    restarts,
                    verified,
                };
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 4. Exact Linear Algebra & Univariate Polynomial Algebra over F_p
// ============================================================================

#[derive(Clone, Debug)]
pub struct RrefResult {
    pub rank: usize,
    pub det: Option<u64>,
    pub rref: Vec<Vec<u64>>,
    pub pivot_cols: Vec<usize>,
}

pub fn fp_rref(mat: &[Vec<u64>], p: u64) -> RrefResult {
    let rows = mat.len();
    let cols = if rows > 0 { mat[0].len() } else { 0 };
    let mut a: Vec<Vec<u64>> = mat
        .iter()
        .map(|row| row.iter().map(|&v| v % p).collect())
        .collect();
    let mut r = 0usize;
    let mut det = 1u64;
    let mut pivot_cols = Vec::new();

    for c in 0..cols {
        if r == rows {
            break;
        }
        let mut piv = None;
        for (i, row) in a.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(piv_idx) = piv else {
            continue;
        };
        if piv_idx != r {
            a.swap(r, piv_idx);
            det = neg_mod(det, p);
        }
        let pv = a[r][c];
        det = mul_mod(det, pv, p);
        let inv_pv = inv_mod(pv, p);
        for val in a[r].iter_mut().skip(c) {
            *val = mul_mod(*val, inv_pv, p);
        }
        let piv_row = a[r].clone();
        for (i, row) in a.iter_mut().enumerate() {
            if i != r && row[c] != 0 {
                let fac = row[c];
                for j in c..cols {
                    let sub = mul_mod(fac, piv_row[j], p);
                    row[j] = sub_mod(row[j], sub, p);
                }
            }
        }
        pivot_cols.push(c);
        r += 1;
    }
    let det_opt = if rows == cols {
        if r == rows {
            Some(det)
        } else {
            Some(0)
        }
    } else {
        None
    };
    RrefResult {
        rank: r,
        det: det_opt,
        rref: a,
        pivot_cols,
    }
}

pub fn fp_rank(mat: &[Vec<u64>], p: u64) -> usize {
    fp_rref(mat, p).rank
}

pub fn fp_det(mat: &[Vec<u64>], p: u64) -> u64 {
    fp_rref(mat, p).det.expect("fp_det requires square matrix")
}

pub fn fp_nullspace(mat: &[Vec<u64>], p: u64) -> Vec<Vec<u64>> {
    let cols = if !mat.is_empty() { mat[0].len() } else { 0 };
    let res = fp_rref(mat, p);
    let mut is_piv = vec![false; cols];
    for &c in &res.pivot_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::new();
    for free_col in 0..cols {
        if is_piv[free_col] {
            continue;
        }
        let mut v = vec![0u64; cols];
        v[free_col] = 1;
        for (row_idx, &pc) in res.pivot_cols.iter().enumerate() {
            v[pc] = neg_mod(res.rref[row_idx][free_col], p);
        }
        basis.push(v);
    }
    basis
}

pub fn fp_solve(a: &[Vec<u64>], b: &[u64], p: u64) -> Option<Vec<u64>> {
    let rows = a.len();
    if rows == 0 {
        return Some(Vec::new());
    }
    let cols = a[0].len();
    assert_eq!(b.len(), rows);
    let mut aug = Vec::with_capacity(rows);
    for i in 0..rows {
        let mut row = a[i].clone();
        row.push(b[i] % p);
        aug.push(row);
    }
    let res = fp_rref(&aug, p);
    // Check inconsistency: pivot in augmented column
    if res.pivot_cols.contains(&cols) {
        return None;
    }
    if res.rank != cols {
        return None;
    }
    let mut x = vec![0u64; cols];
    for (row_idx, &pc) in res.pivot_cols.iter().enumerate() {
        x[pc] = res.rref[row_idx][cols];
    }
    Some(x)
}

pub fn fp_mat_vec(a: &[Vec<u64>], v: &[u64], p: u64) -> Vec<u64> {
    let mut out = vec![0u64; a.len()];
    for (i, row) in a.iter().enumerate() {
        let mut s = 0u64;
        for (&val, &vx) in row.iter().zip(v.iter()) {
            s = add_mod(s, mul_mod(val, vx, p), p);
        }
        out[i] = s;
    }
    out
}

// Univariate polynomials over F_p (coeff[i] = coefficient of X^i)

fn poly_trim(mut f: Vec<u64>) -> Vec<u64> {
    while f.last() == Some(&0) {
        f.pop();
    }
    f
}

fn poly_monic(mut f: Vec<u64>, p: u64) -> Vec<u64> {
    f = poly_trim(f);
    if let Some(&lc) = f.last() {
        if lc != 1 {
            let inv = inv_mod(lc, p);
            for c in &mut f {
                *c = mul_mod(*c, inv, p);
            }
        }
    }
    f
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] = add_mod(out[i + j], mul_mod(ai, bj, p), p);
        }
    }
    poly_trim(out)
}

pub fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = poly_trim(a.to_vec());
    let b = poly_trim(b.to_vec());
    assert!(!b.is_empty());
    let db = b.len() - 1;
    let inv_lc = inv_mod(b[db], p);
    while r.len() >= b.len() {
        let shift = r.len() - b.len();
        let coeff = mul_mod(*r.last().unwrap(), inv_lc, p);
        for (j, &bj) in b.iter().enumerate() {
            r[shift + j] = sub_mod(r[shift + j], mul_mod(coeff, bj, p), p);
        }
        r = poly_trim(r);
    }
    r
}

pub fn poly_div_exact(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = poly_trim(a.to_vec());
    let b = poly_trim(b.to_vec());
    assert!(!b.is_empty());
    if r.len() < b.len() {
        return Vec::new();
    }
    let db = b.len() - 1;
    let inv_lc = inv_mod(b[db], p);
    let mut q = vec![0u64; r.len() - b.len() + 1];
    while r.len() >= b.len() {
        let shift = r.len() - b.len();
        let coeff = mul_mod(*r.last().unwrap(), inv_lc, p);
        q[shift] = coeff;
        for (j, &bj) in b.iter().enumerate() {
            r[shift + j] = sub_mod(r[shift + j], mul_mod(coeff, bj, p), p);
        }
        r = poly_trim(r);
    }
    assert!(r.is_empty(), "poly_div_exact had nonzero remainder");
    poly_trim(q)
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = poly_trim(a.to_vec());
    let mut y = poly_trim(b.to_vec());
    while !y.is_empty() {
        let r = poly_rem(&x, &y, p);
        x = y;
        y = r;
    }
    poly_monic(x, p)
}

pub fn poly_powmod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = poly_rem(base, modulus, p);
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = poly_rem(&poly_mul(&acc, &b, p), modulus, p);
        }
        b = poly_rem(&poly_mul(&b, &b, p), modulus, p);
        exp >>= 1;
    }
    acc
}

pub fn poly_eval(f: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in f.iter().rev() {
        acc = add_mod(mul_mod(acc, x, p), c, p);
    }
    acc
}

/// Cantor-Zassenhaus distinct root finder over F_p for monic square-free polynomial splitting completely in F_p.
pub fn poly_roots_fp(f: &[u64], p: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let f = poly_monic(f.to_vec(), p);
    if f.len() <= 1 {
        return Vec::new();
    }
    // Restrict to linear factors via gcd(f(X), X^p - X)
    let xp = poly_powmod(&[0, 1], p, &f, p);
    let mut xpmx = xp;
    if xpmx.len() < 2 {
        xpmx.resize(2, 0);
    }
    xpmx[1] = sub_mod(xpmx[1], 1, p);
    let split = poly_gcd(&f, &poly_trim(xpmx), p);
    let mut roots = Vec::new();
    let mut stack = vec![split];
    while let Some(cur) = stack.pop() {
        let deg = if cur.is_empty() { 0 } else { cur.len() - 1 };
        if deg == 0 {
            continue;
        }
        if deg == 1 {
            roots.push(neg_mod(cur[0], p));
            continue;
        }
        if deg == 2 {
            // X^2 + b X + c = 0
            let b = cur[1];
            let c = cur[0];
            let disc = sub_mod(mul_mod(b, b, p), mul_mod(4, c, p), p);
            if let Some(s) = sqrt_mod(disc, p) {
                let inv2 = inv_mod(2, p);
                let r1 = mul_mod(sub_mod(s, b, p), inv2, p);
                let r2 = mul_mod(sub_mod(neg_mod(s, p), b, p), inv2, p);
                roots.push(r1);
                if r2 != r1 {
                    roots.push(r2);
                }
            }
            continue;
        }
        // Cantor-Zassenhaus split for deg >= 3
        loop {
            let a = rng.gen_range(p);
            let mut g = poly_powmod(&[a, 1], (p - 1) >> 1, &cur, p);
            if g.is_empty() {
                g.push(p - 1);
            } else {
                g[0] = sub_mod(g[0], 1, p);
            }
            let d = poly_gcd(&cur, &poly_trim(g), p);
            let dd = d.len().saturating_sub(1);
            if dd > 0 && dd < deg {
                let q = poly_div_exact(&cur, &d, p);
                stack.push(d);
                stack.push(q);
                break;
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Real symmetric Jacobi eigensolver for SVD effective rank exp(H(sigma^2)).
#[allow(clippy::needless_range_loop)]
pub fn real_svd_effective_rank(mat: &[Vec<f64>]) -> f64 {
    let rows = mat.len();
    if rows == 0 {
        return 0.0;
    }
    let cols = mat[0].len();
    if cols == 0 {
        return 0.0;
    }
    // Form Gram matrix G = M^T M (cols x cols)
    let mut g = vec![vec![0.0f64; cols]; cols];
    for i in 0..cols {
        for j in i..cols {
            let mut s = 0.0f64;
            for row in mat {
                s += row[i] * row[j];
            }
            g[i][j] = s;
            g[j][i] = s;
        }
    }
    // Cyclic Jacobi rotations
    for _sweep in 0..80 {
        let mut max_off = 0.0f64;
        for p_idx in 0..cols {
            for q_idx in (p_idx + 1)..cols {
                let apq = g[p_idx][q_idx];
                if apq.abs() > max_off {
                    max_off = apq.abs();
                }
                if apq.abs() < 1e-13 {
                    continue;
                }
                let app = g[p_idx][p_idx];
                let aqq = g[q_idx][q_idx];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                g[p_idx][p_idx] = app - t * apq;
                g[q_idx][q_idx] = aqq + t * apq;
                g[p_idx][q_idx] = 0.0;
                g[q_idx][p_idx] = 0.0;
                for (r, gr) in g.iter_mut().enumerate().take(cols) {
                    if r != p_idx && r != q_idx {
                        let arp = gr[p_idx];
                        let arq = gr[q_idx];
                        gr[p_idx] = c * arp - s * arq;
                        gr[q_idx] = s * arp + c * arq;
                    }
                }
                for r in 0..cols {
                    if r != p_idx && r != q_idx {
                        g[p_idx][r] = g[r][p_idx];
                        g[q_idx][r] = g[r][q_idx];
                    }
                }
            }
        }
        if max_off < 1e-12 {
            break;
        }
    }
    let mut eigvals: Vec<f64> = (0..cols).map(|i| g[i][i].max(0.0)).collect();
    let total: f64 = eigvals.iter().sum();
    if total <= 1e-15 {
        return 0.0;
    }
    let mut entropy = 0.0f64;
    for lam in eigvals.drain(..) {
        let prob = lam / total;
        if prob > 1e-15 {
            entropy -= prob * prob.ln();
        }
    }
    entropy.exp()
}

// ============================================================================
// 5. Monomial Indexing, Apolar Contractions & Catalecticants
// ============================================================================

/// Ternary degree-2 monomials (6): [X1^2, X1 X2, X2^2, X1 Z, X2 Z, Z^2]
pub const TERN_DEG2: [(usize, usize, usize); 6] = [
    (2, 0, 0),
    (1, 1, 0),
    (0, 2, 0),
    (1, 0, 1),
    (0, 1, 1),
    (0, 0, 2),
];

/// Ternary degree-3 monomials (10)
pub const TERN_DEG3: [(usize, usize, usize); 10] = [
    (3, 0, 0),
    (2, 1, 0),
    (1, 2, 0),
    (0, 3, 0),
    (2, 0, 1),
    (1, 1, 1),
    (0, 2, 1),
    (1, 0, 2),
    (0, 1, 2),
    (0, 0, 3),
];

/// Ternary degree-4 monomials (15)
pub const TERN_DEG4: [(usize, usize, usize); 15] = [
    (4, 0, 0),
    (3, 1, 0),
    (2, 2, 0),
    (1, 3, 0),
    (0, 4, 0),
    (3, 0, 1),
    (2, 1, 1),
    (1, 2, 1),
    (0, 3, 1),
    (2, 0, 2),
    (1, 1, 2),
    (0, 2, 2),
    (1, 0, 3),
    (0, 1, 3),
    (0, 0, 4),
];

pub fn tern_deg4_index(a: usize, b: usize, c: usize) -> usize {
    debug_assert_eq!(a + b + c, 4);
    for (idx, &(ia, ib, ic)) in TERN_DEG4.iter().enumerate() {
        if ia == a && ib == b && ic == c {
            return idx;
        }
    }
    unreachable!("invalid ternary degree-4 exponent");
}

/// Quaternary degree-2 monomials (10)
pub const QUAT_DEG2: [(usize, usize, usize, usize); 10] = [
    (2, 0, 0, 0),
    (1, 1, 0, 0),
    (1, 0, 1, 0),
    (1, 0, 0, 1),
    (0, 2, 0, 0),
    (0, 1, 1, 0),
    (0, 1, 0, 1),
    (0, 0, 2, 0),
    (0, 0, 1, 1),
    (0, 0, 0, 2),
];

pub fn quat_deg4_monoms() -> Vec<(usize, usize, usize, usize)> {
    let mut out = Vec::with_capacity(35);
    for a in 0..=4 {
        for b in 0..=(4 - a) {
            for c in 0..=(4 - a - b) {
                let d = 4 - a - b - c;
                out.push((a, b, c, d));
            }
        }
    }
    out
}

pub fn quat_deg4_index(a: usize, b: usize, c: usize, d: usize) -> usize {
    debug_assert_eq!(a + b + c + d, 4);
    let mut idx = 0usize;
    for ia in 0..=4 {
        for ib in 0..=(4 - ia) {
            for ic in 0..=(4 - ia - ib) {
                let id = 4 - ia - ib - ic;
                if ia == a && ib == b && ic == c && id == d {
                    return idx;
                }
                idx += 1;
            }
        }
    }
    unreachable!("invalid quaternary degree-4 exponent");
}

#[inline]
pub fn fact_u64(n: usize) -> u64 {
    const F: [u64; 13] = [
        1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800, 39916800, 479001600,
    ];
    F[n]
}

/// Build exact 6x6 middle catalecticant Cat_{2,2}(F) of a ternary quartic F over F_p.
pub fn cat22_ternary(coeffs: &[u64; 15], p: u64) -> Vec<Vec<u64>> {
    let inv24 = inv_mod(24, p);
    let mut mat = vec![vec![0u64; 6]; 6];
    for (i, &(a1, a2, a3)) in TERN_DEG2.iter().enumerate() {
        for (j, &(b1, b2, b3)) in TERN_DEG2.iter().enumerate() {
            let g1 = a1 + b1;
            let g2 = a2 + b2;
            let g3 = a3 + b3;
            let idx = tern_deg4_index(g1, g2, g3);
            let c = coeffs[idx];
            let mult = fact_u64(g1) * fact_u64(g2) * fact_u64(g3);
            mat[i][j] = mul_mod(mul_mod(c, mult % p, p), inv24, p);
        }
    }
    mat
}

/// Build exact 3x10 catalecticant Cat_{1,3}(F) of a ternary quartic F over F_p.
pub fn cat13_ternary(coeffs: &[u64; 15], p: u64) -> Vec<Vec<u64>> {
    let inv24 = inv_mod(24, p);
    const DEG1: [(usize, usize, usize); 3] = [(1, 0, 0), (0, 1, 0), (0, 0, 1)];
    let mut mat = vec![vec![0u64; 10]; 3];
    for (i, &(a1, a2, a3)) in DEG1.iter().enumerate() {
        for (j, &(b1, b2, b3)) in TERN_DEG3.iter().enumerate() {
            let g1 = a1 + b1;
            let g2 = a2 + b2;
            let g3 = a3 + b3;
            let idx = tern_deg4_index(g1, g2, g3);
            let c = coeffs[idx];
            let mult = fact_u64(g1) * fact_u64(g2) * fact_u64(g3);
            mat[i][j] = mul_mod(mul_mod(c, mult % p, p), inv24, p);
        }
    }
    mat
}

/// Build exact 10x10 middle catalecticant Cat_{2,2}(F) of a quaternary quartic F over F_p.
pub fn cat22_quaternary(coeffs: &[u64; 35], p: u64) -> Vec<Vec<u64>> {
    let inv24 = inv_mod(24, p);
    let mut mat = vec![vec![0u64; 10]; 10];
    for (i, &(a1, a2, a3, a4)) in QUAT_DEG2.iter().enumerate() {
        for (j, &(b1, b2, b3, b4)) in QUAT_DEG2.iter().enumerate() {
            let g1 = a1 + b1;
            let g2 = a2 + b2;
            let g3 = a3 + b3;
            let g4 = a4 + b4;
            let idx = quat_deg4_index(g1, g2, g3, g4);
            let c = coeffs[idx];
            let mult = fact_u64(g1) * fact_u64(g2) * fact_u64(g3) * fact_u64(g4);
            mat[i][j] = mul_mod(mul_mod(c, mult % p, p), inv24, p);
        }
    }
    mat
}

// ============================================================================
// 6. Control 1A: Planted Waring-Rank Ternary Quartics & Blind Apolarity Recovery
// ============================================================================

/// Expand F(X1, X2, Z) = sum_i c_i (u_i X1 + v_i X2 + Z)^4 into 15 monomial coefficients.
pub fn expand_planted_ternary_quartic(forms: &[(u64, u64, u64)], p: u64) -> [u64; 15] {
    let mut coeffs = [0u64; 15];
    for &(u, v, c) in forms {
        for (idx, &(g1, g2, g3)) in TERN_DEG4.iter().enumerate() {
            let multinom = 24 / (fact_u64(g1) * fact_u64(g2) * fact_u64(g3));
            let term = mul_mod(
                mul_mod(c, multinom % p, p),
                mul_mod(pow_mod(u, g1 as u64, p), pow_mod(v, g2 as u64, p), p),
                p,
            );
            coeffs[idx] = add_mod(coeffs[idx], term, p);
        }
    }
    coeffs
}

/// Evaluate quadratic Veronese vector v_2(u, v, 1) in TERN_DEG2 order.
pub fn veronese2_tern(u: u64, v: u64, p: u64) -> [u64; 6] {
    [
        mul_mod(u, u, p),
        mul_mod(u, v, p),
        mul_mod(v, v, p),
        u % p,
        v % p,
        1,
    ]
}

/// Solve for weights c_1..c_r given recovered affine points (u_i, v_i) and F coeffs.
fn solve_waring_weights(
    points: &[(u64, u64)],
    coeffs: &[u64; 15],
    p: u64,
) -> Option<Vec<(u64, u64, u64)>> {
    let r = points.len();
    // Build 15 x r Vandermonde-like matrix for all 15 degree-4 monomials
    let mut a = vec![vec![0u64; r]; 15];
    for (idx, &(g1, g2, g3)) in TERN_DEG4.iter().enumerate() {
        let multinom = (24 / (fact_u64(g1) * fact_u64(g2) * fact_u64(g3))) % p;
        for (j, &(u, v)) in points.iter().enumerate() {
            let val = mul_mod(
                multinom,
                mul_mod(pow_mod(u, g1 as u64, p), pow_mod(v, g2 as u64, p), p),
                p,
            );
            a[idx][j] = val;
        }
    }
    let weights = fp_solve(&a, coeffs, p)?;
    let mut out: Vec<(u64, u64, u64)> = points
        .iter()
        .zip(weights.iter())
        .map(|(&(u, v), &c)| (u, v, c))
        .collect();
    out.sort_unstable();
    Some(out)
}

/// Blind Sylvester / Stetter-Moller apolarity decomposition of a ternary quartic
/// of Waring rank r in {1, 2, 3} with affine linear forms (u_i X1 + v_i X2 + Z)^4.
pub fn blind_apolarity_recover_r123(
    coeffs: &[u64; 15],
    p: u64,
    rng: &mut SplitMix64,
) -> Option<Vec<(u64, u64, u64)>> {
    let cat22 = cat22_ternary(coeffs, p);
    let r = fp_rank(&cat22, p);
    match r {
        1 => {
            // 1D column space: last row (index 5 = Z^2) is c * [u^2, u v, v^2, u, v, 1]
            let row5 = &cat22[5];
            let c0 = row5[5];
            if c0 == 0 {
                return None;
            }
            let inv_c0 = inv_mod(c0, p);
            let u = mul_mod(row5[3], inv_c0, p);
            let v = mul_mod(row5[4], inv_c0, p);
            solve_waring_weights(&[(u, v)], coeffs, p)
        }
        2 => {
            // Unique line a*x + b*y + c*z = 0 in left kernel of Cat_{1,3}(F) == right kernel of Cat_{3,1}(F) (10x3)
            let cat13 = cat13_ternary(coeffs, p);
            let mut cat31 = vec![vec![0u64; 3]; 10];
            for i in 0..3 {
                for j in 0..10 {
                    cat31[j][i] = cat13[i][j];
                }
            }
            let ker1 = fp_nullspace(&cat31, p);
            if ker1.len() != 1 {
                return None;
            }
            let line = &ker1[0]; // line[0]*x + line[1]*y + line[2]*1 = 0
            let ker2 = fp_nullspace(&cat22, p);
            // Express either y = alpha*x + beta or x = alpha*y + beta
            let (elim_y, alpha, beta) = if line[1] != 0 {
                let inv_b = inv_mod(line[1], p);
                (
                    true,
                    neg_mod(mul_mod(line[0], inv_b, p), p),
                    neg_mod(mul_mod(line[2], inv_b, p), p),
                )
            } else if line[0] != 0 {
                let inv_a = inv_mod(line[0], p);
                (
                    false,
                    neg_mod(mul_mod(line[1], inv_a, p), p),
                    neg_mod(mul_mod(line[2], inv_a, p), p),
                )
            } else {
                return None;
            };
            // Substitute into quadrics q in ker2 until we get a degree-2 univariate polynomial
            for q in &ker2 {
                // q0 x^2 + q1 x y + q2 y^2 + q3 x + q4 y + q5 = 0
                let (c2, c1, c0) = if elim_y {
                    // y = alpha x + beta
                    let a2 = mul_mod(alpha, alpha, p);
                    let ab2 = mul_mod(2, mul_mod(alpha, beta, p), p);
                    let b2 = mul_mod(beta, beta, p);
                    let c2 = add_mod(
                        add_mod(q[0], mul_mod(q[1], alpha, p), p),
                        mul_mod(q[2], a2, p),
                        p,
                    );
                    let c1 = add_mod(
                        add_mod(
                            add_mod(mul_mod(q[1], beta, p), mul_mod(q[2], ab2, p), p),
                            q[3],
                            p,
                        ),
                        mul_mod(q[4], alpha, p),
                        p,
                    );
                    let c0 = add_mod(
                        add_mod(mul_mod(q[2], b2, p), mul_mod(q[4], beta, p), p),
                        q[5],
                        p,
                    );
                    (c2, c1, c0)
                } else {
                    // x = alpha y + beta
                    let a2 = mul_mod(alpha, alpha, p);
                    let ab2 = mul_mod(2, mul_mod(alpha, beta, p), p);
                    let b2 = mul_mod(beta, beta, p);
                    let c2 = add_mod(
                        add_mod(mul_mod(q[0], a2, p), mul_mod(q[1], alpha, p), p),
                        q[2],
                        p,
                    );
                    let c1 = add_mod(
                        add_mod(
                            add_mod(mul_mod(q[0], ab2, p), mul_mod(q[1], beta, p), p),
                            mul_mod(q[3], alpha, p),
                            p,
                        ),
                        q[4],
                        p,
                    );
                    let c0 = add_mod(
                        add_mod(mul_mod(q[0], b2, p), mul_mod(q[3], beta, p), p),
                        q[5],
                        p,
                    );
                    (c2, c1, c0)
                };
                if c2 == 0 {
                    continue;
                }
                let roots = poly_roots_fp(&[c0, c1, c2], p, rng);
                if roots.len() == 2 {
                    let pts: Vec<(u64, u64)> = roots
                        .into_iter()
                        .map(|t| {
                            if elim_y {
                                (t, add_mod(mul_mod(alpha, t, p), beta, p))
                            } else {
                                (add_mod(mul_mod(alpha, t, p), beta, p), t)
                            }
                        })
                        .collect();
                    if let Some(sol) = solve_waring_weights(&pts, coeffs, p) {
                        return Some(sol);
                    }
                }
            }
            None
        }
        3 => {
            // Exact Stetter-Moller quotient-ring multiplication matrices from ker(Cat_{2,2}(F))
            let ker2 = fp_nullspace(&cat22, p);
            if ker2.len() != 3 {
                return None;
            }
            // RREF of ker2 in column order [x^2, x y, y^2 | x, y, 1] (already TERN_DEG2 order!)
            let rr = fp_rref(&ker2, p);
            if rr.pivot_cols != vec![0, 1, 2] {
                return None;
            }
            // x^2 = a1 x + a2 y + a3  where a_k = -rref[0][2+k]
            let a1 = neg_mod(rr.rref[0][3], p);
            let a2 = neg_mod(rr.rref[0][4], p);
            let a3 = neg_mod(rr.rref[0][5], p);
            // x y = b1 x + b2 y + b3
            let b1 = neg_mod(rr.rref[1][3], p);
            let b2 = neg_mod(rr.rref[1][4], p);
            let b3 = neg_mod(rr.rref[1][5], p);
            // y^2 = c1 x + c2 y + c3
            let c1 = neg_mod(rr.rref[2][3], p);
            let c2 = neg_mod(rr.rref[2][4], p);
            let c3 = neg_mod(rr.rref[2][5], p);

            // Multiplication matrices in basis [1, x, y] (row action e_i M_x = u_i e_i for e_i = [1, u_i, v_i])
            let mx = [
                [0, a3, b3],
                [1, a1, b1],
                [0, a2, b2],
            ];
            let my = [
                [0, b3, c3],
                [0, b1, c1],
                [1, b2, c2],
            ];

            for _ in 0..32 {
                let lam = rng.gen_nonzero(p);
                let mut m = [[0u64; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        m[i][j] = add_mod(mx[i][j], mul_mod(lam, my[i][j], p), p);
                    }
                }
                // Characteristic polynomial det(T I - M) = T^3 - tr(M) T^2 + s2(M) T - det(M)
                let tr = add_mod(add_mod(m[0][0], m[1][1], p), m[2][2], p);
                let min01 = sub_mod(
                    mul_mod(m[0][0], m[1][1], p),
                    mul_mod(m[0][1], m[1][0], p),
                    p,
                );
                let min02 = sub_mod(
                    mul_mod(m[0][0], m[2][2], p),
                    mul_mod(m[0][2], m[2][0], p),
                    p,
                );
                let min12 = sub_mod(
                    mul_mod(m[1][1], m[2][2], p),
                    mul_mod(m[1][2], m[2][1], p),
                    p,
                );
                let s2 = add_mod(add_mod(min01, min02, p), min12, p);
                let m_vec: Vec<Vec<u64>> = m.iter().map(|r| r.to_vec()).collect();
                let det_m = fp_det(&m_vec, p);
                let charpoly = [neg_mod(det_m, p), s2, neg_mod(tr, p), 1];
                let eigs = poly_roots_fp(&charpoly, p, rng);
                if eigs.len() != 3 {
                    continue;
                }
                // For each simple eigenvalue mu, left eigenvector w^T (M - mu I) = 0 <=> (M^T - mu I) w = 0
                let mut pts = Vec::with_capacity(3);
                let mut ok = true;
                for &mu in &eigs {
                    let mut mt = vec![vec![0u64; 3]; 3];
                    for i in 0..3 {
                        for j in 0..3 {
                            mt[i][j] = m[j][i];
                        }
                        mt[i][i] = sub_mod(mt[i][i], mu, p);
                    }
                    let ns = fp_nullspace(&mt, p);
                    if ns.len() != 1 || ns[0][0] == 0 {
                        ok = false;
                        break;
                    }
                    let inv0 = inv_mod(ns[0][0], p);
                    let u = mul_mod(ns[0][1], inv0, p);
                    let v = mul_mod(ns[0][2], inv0, p);
                    pts.push((u, v));
                }
                if ok && pts.len() == 3 {
                    if let Some(sol) = solve_waring_weights(&pts, coeffs, p) {
                        return Some(sol);
                    }
                }
            }
            None
        }
        _ => None,
    }
}

// ============================================================================
// 7. Exact Semaev S_3 & S_4 Polynomials & Closed-Form Identities
// ============================================================================

/// Evaluate S_3(x1, x2, x3) mod p for y^2 = x^3 + A x + B.
pub fn semaev_s3_eval(a: u64, b: u64, x1: u64, x2: u64, x3: u64, p: u64) -> u64 {
    let diff = sub_mod(x1, x2, p);
    let diff2 = mul_mod(diff, diff, p);
    let x3_2 = mul_mod(x3, x3, p);
    let t1 = mul_mod(diff2, x3_2, p);

    let s12 = add_mod(x1, x2, p);
    let p12 = mul_mod(x1, x2, p);
    let inner = add_mod(
        mul_mod(s12, add_mod(p12, a, p), p),
        mul_mod(2, b, p),
        p,
    );
    let t2 = mul_mod(mul_mod(2, inner, p), x3, p);

    let pma = sub_mod(p12, a, p);
    let t3 = sub_mod(mul_mod(pma, pma, p), mul_mod(mul_mod(4, b, p), s12, p), p);
    add_mod(sub_mod(t1, t2, p), t3, p)
}

/// Homogenized ternary quartic tilde_S3(X1, X2, Z; xQ) = Z^4 S_3(X1/Z, X2/Z, xQ).
pub fn semaev_s3_ternary_quartic(a: u64, b: u64, xq: u64, p: u64) -> [u64; 15] {
    let mut c = [0u64; 15];
    let xq2 = mul_mod(xq, xq, p);
    let a2 = mul_mod(a, a, p);
    // x1^2 x2^2: 1
    c[tern_deg4_index(2, 2, 0)] = 1;
    // x1^2 x2 Z and x1 x2^2 Z: -2 xQ
    let m2xq = neg_mod(mul_mod(2, xq, p), p);
    c[tern_deg4_index(2, 1, 1)] = m2xq;
    c[tern_deg4_index(1, 2, 1)] = m2xq;
    // x1^2 Z^2 and x2^2 Z^2: xQ^2
    c[tern_deg4_index(2, 0, 2)] = xq2;
    c[tern_deg4_index(0, 2, 2)] = xq2;
    // x1 x2 Z^2: -2 xQ^2 - 2 A
    c[tern_deg4_index(1, 1, 2)] = neg_mod(add_mod(mul_mod(2, xq2, p), mul_mod(2, a, p), p), p);
    // x1 Z^3 and x2 Z^3: -2 A xQ - 4 B
    let lin = neg_mod(
        add_mod(mul_mod(2, mul_mod(a, xq, p), p), mul_mod(4, b, p), p),
        p,
    );
    c[tern_deg4_index(1, 0, 3)] = lin;
    c[tern_deg4_index(0, 1, 3)] = lin;
    // Z^4: A^2 - 4 B xQ
    c[tern_deg4_index(0, 0, 4)] = sub_mod(a2, mul_mod(4, mul_mod(b, xq, p), p), p);
    c
}

/// Exact closed-form det(Cat_{2,2}(tilde_S3(X1, X2, Z; xQ))) mod p:
/// (3 xQ^2 + A) * (5 A^3 + 45 A^2 xQ^2 + 72 A B xQ - 9 A xQ^4 + 72 B^2 - 72 B xQ^3 - 9 xQ^6) / 46656
pub fn det_cat22_s3_ternary_closed(a: u64, b: u64, xq: u64, p: u64) -> u64 {
    let a2 = mul_mod(a, a, p);
    let a3 = mul_mod(a2, a, p);
    let b2 = mul_mod(b, b, p);
    let x2 = mul_mod(xq, xq, p);
    let x3 = mul_mod(x2, xq, p);
    let x4 = mul_mod(x2, x2, p);
    let x6 = mul_mod(x4, x2, p);

    let f1 = add_mod(a, mul_mod(3, x2, p), p);
    let mut f2 = mul_mod(5, a3, p);
    f2 = add_mod(f2, mul_mod(45, mul_mod(a2, x2, p), p), p);
    f2 = add_mod(f2, mul_mod(72, mul_mod(mul_mod(a, b, p), xq, p), p), p);
    f2 = sub_mod(f2, mul_mod(9, mul_mod(a, x4, p), p), p);
    f2 = add_mod(f2, mul_mod(72, b2, p), p);
    f2 = sub_mod(f2, mul_mod(72, mul_mod(b, x3, p), p), p);
    f2 = sub_mod(f2, mul_mod(9, x6, p), p);

    let inv_46656 = inv_mod(46656 % p, p);
    mul_mod(mul_mod(f1, f2, p), inv_46656, p)
}

/// Homogenized quaternary quartic tilde_S3(X1, X2, X3, Z) = Z^4 S_3(X1/Z, X2/Z, X3/Z).
pub fn semaev_s3_quaternary_quartic(a: u64, b: u64, p: u64) -> [u64; 35] {
    let mut c = [0u64; 35];
    let m2 = neg_mod(2 % p, p);
    let m2a = neg_mod(mul_mod(2, a, p), p);
    let m4b = neg_mod(mul_mod(4, b, p), p);
    // x1^2 x2^2, x1^2 x3^2, x2^2 x3^2 : +1
    c[quat_deg4_index(2, 2, 0, 0)] = 1;
    c[quat_deg4_index(2, 0, 2, 0)] = 1;
    c[quat_deg4_index(0, 2, 2, 0)] = 1;
    // x1^2 x2 x3, x1 x2^2 x3, x1 x2 x3^2 : -2
    c[quat_deg4_index(2, 1, 1, 0)] = m2;
    c[quat_deg4_index(1, 2, 1, 0)] = m2;
    c[quat_deg4_index(1, 1, 2, 0)] = m2;
    // x1 x2 Z^2, x1 x3 Z^2, x2 x3 Z^2 : -2 A
    c[quat_deg4_index(1, 1, 0, 2)] = m2a;
    c[quat_deg4_index(1, 0, 1, 2)] = m2a;
    c[quat_deg4_index(0, 1, 1, 2)] = m2a;
    // x1 Z^3, x2 Z^3, x3 Z^3 : -4 B
    c[quat_deg4_index(1, 0, 0, 3)] = m4b;
    c[quat_deg4_index(0, 1, 0, 3)] = m4b;
    c[quat_deg4_index(0, 0, 1, 3)] = m4b;
    // Z^4 : A^2
    c[quat_deg4_index(0, 0, 0, 4)] = mul_mod(a, a, p);
    c
}

/// Exact closed-form det(Cat_{2,2}(tilde_S3(X1, X2, X3, Z))) mod p:
/// A^2 * (4 A^3 + 27 B^2) / 559872
pub fn det_cat22_s3_quaternary_closed(a: u64, b: u64, p: u64) -> u64 {
    let a2 = mul_mod(a, a, p);
    let a3 = mul_mod(a2, a, p);
    let b2 = mul_mod(b, b, p);
    let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
    let inv_559872 = inv_mod(559872 % p, p);
    mul_mod(mul_mod(a2, disc, p), inv_559872, p)
}

/// Exact 35 monomial coefficients of symmetrized quartic tilde_S4^{sym}(e1, e2, e3, Z; xQ)
/// satisfying tilde_S4^{sym}(x1+x2+x3, x1x2+x1x3+x2x3, x1x2x3, 1; xQ) == Res_t(S_3(x1,x2,t), S_3(x3,xQ,t)).
pub fn semaev_s4_sym_quartic(a: u64, b: u64, xq: u64, p: u64) -> [u64; 35] {
    let a2 = mul_mod(a, a, p);
    let a3 = mul_mod(a2, a, p);
    let a4 = mul_mod(a2, a2, p);
    let b2 = mul_mod(b, b, p);
    let b3 = mul_mod(b2, b, p);
    let x = xq % p;
    let x2 = mul_mod(x, x, p);
    let x3 = mul_mod(x2, x, p);
    let x4 = mul_mod(x2, x2, p);

    let m = |coef: i64, val: u64| -> u64 { mul_mod(i128_mod(coef as i128, p), val, p) };
    let sum = |terms: &[(i64, u64)]| -> u64 {
        let mut acc = 0u64;
        for &(co, v) in terms {
            acc = add_mod(acc, m(co, v), p);
        }
        acc
    };
    let ab = mul_mod(a, b, p);
    let a2b = mul_mod(a2, b, p);
    let a3b = mul_mod(a3, b, p);
    let ab2 = mul_mod(a, b2, p);

    let mut c = [0u64; 35];
    let mut set = |i1: usize, i2: usize, i3: usize, i4: usize, val: u64| {
        c[quat_deg4_index(i1, i2, i3, i4)] = val;
    };

    // (0,0,0,4)
    set(0, 0, 0, 4, sum(&[(1, mul_mod(a4, x4, p)), (-8, mul_mod(a3b, x3, p)), (-64, mul_mod(b3, x3, p))]));
    // (0,0,1,3)
    set(0, 0, 1, 3, sum(&[
        (-64, mul_mod(a4, x, p)), (-64, a3b), (-36, mul_mod(a3, x3, p)),
        (-72, mul_mod(a2b, x2, p)), (-576, mul_mod(ab2, x, p)), (-512, b3), (-192, mul_mod(b2, x3, p)),
    ]));
    // (0,0,2,2)
    set(0, 0, 2, 2, sum(&[(198, mul_mod(a2, x2, p)), (360, mul_mod(ab, x, p)), (192, b2), (-192, mul_mod(b, x3, p))]));
    // (0,0,3,1)
    set(0, 0, 3, 1, sum(&[(-36, mul_mod(a, x, p)), (-24, b), (-64, x3)]));
    // (0,0,4,0)
    set(0, 0, 4, 0, 1);
    // (0,1,0,3)
    set(0, 1, 0, 3, sum(&[
        (-8, mul_mod(a4, x2, p)), (-32, mul_mod(a3b, x, p)), (-4, mul_mod(a3, x4, p)),
        (-16, mul_mod(a2b, x3, p)), (-96, mul_mod(ab2, x2, p)), (-256, mul_mod(b3, x, p)),
    ]));
    // (0,1,1,2)
    set(0, 1, 1, 2, sum(&[
        (16, mul_mod(a3, x, p)), (-32, a2b), (68, mul_mod(a2, x3, p)),
        (384, mul_mod(ab, x2, p)), (672, mul_mod(b2, x, p)),
    ]));
    // (0,1,2,1)
    set(0, 1, 2, 1, sum(&[(-8, a2), (-60, mul_mod(a, x2, p)), (-48, mul_mod(b, x, p))]));
    // (0,1,3,0)
    set(0, 1, 3, 0, m(-4, x));
    // (0,2,0,2)
    set(0, 2, 0, 2, sum(&[
        (16, a4), (16, mul_mod(a3, x2, p)), (6, mul_mod(a2, x4, p)),
        (128, ab2), (56, mul_mod(ab, x3, p)), (240, mul_mod(b2, x2, p)),
    ]));
    // (0,2,1,1)
    set(0, 2, 1, 1, sum(&[(-48, mul_mod(a2, x, p)), (-64, ab), (-28, mul_mod(a, x3, p)), (-24, mul_mod(b, x2, p))]));
    // (0,2,2,0)
    set(0, 2, 2, 0, m(6, x2));
    // (0,3,0,1)
    set(0, 3, 0, 1, sum(&[(-8, mul_mod(a2, x2, p)), (-64, mul_mod(ab, x, p)), (-4, mul_mod(a, x4, p)), (-64, b2), (-32, mul_mod(b, x3, p))]));
    // (0,3,1,0)
    set(0, 3, 1, 0, m(-4, x3));
    // (0,4,0,0)
    set(0, 4, 0, 0, x4);
    // (1,0,0,3)
    set(1, 0, 0, 3, sum(&[
        (-4, mul_mod(a4, x3, p)), (8, mul_mod(a3b, x2, p)), (-8, mul_mod(a2b, x4, p)),
        (-32, mul_mod(ab2, x3, p)), (64, mul_mod(b3, x2, p)),
    ]));
    // (1,0,1,2)
    set(1, 0, 1, 2, sum(&[
        (-60, mul_mod(a3, x2, p)), (-112, mul_mod(a2b, x, p)), (-8, mul_mod(a2, x4, p)),
        (-64, ab2), (-16, mul_mod(ab, x3, p)), (-96, mul_mod(b2, x2, p)),
    ]));
    // (1,0,2,1)
    set(1, 0, 2, 1, sum(&[(68, mul_mod(a2, x, p)), (40, ab), (16, mul_mod(a, x3, p)), (-168, mul_mod(b, x2, p))]));
    // (1,0,3,0)
    set(1, 0, 3, 0, sum(&[(-4, a), (-8, x2)]));
    // (1,1,0,2)
    set(1, 1, 0, 2, sum(&[
        (16, mul_mod(a4, x, p)), (32, a3b), (4, mul_mod(a3, x3, p)), (-8, mul_mod(a2b, x2, p)),
        (128, mul_mod(ab2, x, p)), (16, mul_mod(ab, x4, p)), (256, b3), (64, mul_mod(b2, x3, p)),
    ]));
    // (1,1,1,1)
    set(1, 1, 1, 1, sum(&[
        (16, a3), (-8, mul_mod(a2, x2, p)), (-48, mul_mod(ab, x, p)),
        (16, mul_mod(a, x4, p)), (32, b2), (80, mul_mod(b, x3, p)),
    ]));
    // (1,1,2,0)
    set(1, 1, 2, 0, sum(&[(4, mul_mod(a, x, p)), (-8, b), (16, x3)]));
    // (1,2,0,1)
    set(1, 2, 0, 1, sum(&[
        (16, mul_mod(a3, x, p)), (32, a2b), (4, mul_mod(a2, x3, p)),
        (-56, mul_mod(ab, x2, p)), (-128, mul_mod(b2, x, p)), (-8, mul_mod(b, x4, p)),
    ]));
    // (1,2,1,0)
    set(1, 2, 1, 0, sum(&[(4, mul_mod(a, x2, p)), (16, mul_mod(b, x, p)), (-8, x4)]));
    // (1,3,0,0)
    set(1, 3, 0, 0, sum(&[(-4, mul_mod(a, x3, p)), (-8, mul_mod(b, x2, p))]));
    // (2,0,0,2)
    set(2, 0, 0, 2, sum(&[
        (6, mul_mod(a4, x2, p)), (8, mul_mod(a3b, x, p)), (8, mul_mod(a2b, x3, p)),
        (64, mul_mod(ab2, x2, p)), (64, mul_mod(b3, x, p)), (16, mul_mod(b2, x4, p)),
    ]));
    // (2,0,1,1)
    set(2, 0, 1, 1, sum(&[
        (-28, mul_mod(a3, x, p)), (-8, a2b), (-48, mul_mod(a2, x3, p)),
        (-64, mul_mod(ab, x2, p)), (-160, mul_mod(b2, x, p)), (32, mul_mod(b, x4, p)),
    ]));
    // (2,0,2,0)
    set(2, 0, 2, 0, sum(&[(6, a2), (16, mul_mod(a, x2, p)), (-8, mul_mod(b, x, p)), (16, x4)]));
    // (2,1,0,1)
    set(2, 1, 0, 1, sum(&[
        (-8, a4), (4, mul_mod(a3, x2, p)), (32, mul_mod(a2b, x, p)),
        (-32, ab2), (-32, mul_mod(ab, x3, p)), (-96, mul_mod(b2, x2, p)),
    ]));
    // (2,1,1,0)
    set(2, 1, 1, 0, sum(&[(4, mul_mod(a2, x, p)), (16, ab), (16, mul_mod(a, x3, p)), (48, mul_mod(b, x2, p))]));
    // (2,2,0,0)
    set(2, 2, 0, 0, sum(&[(6, mul_mod(a2, x2, p)), (16, mul_mod(ab, x, p)), (16, b2), (-8, mul_mod(b, x3, p))]));
    // (3,0,0,1)
    set(3, 0, 0, 1, sum(&[
        (-4, mul_mod(a4, x, p)), (-8, a3b), (8, mul_mod(a2b, x2, p)),
        (-32, mul_mod(ab2, x, p)), (-64, b3), (-32, mul_mod(b2, x3, p)),
    ]));
    // (3,0,1,0)
    set(3, 0, 1, 0, sum(&[(-4, a3), (-8, mul_mod(a2, x2, p)), (16, mul_mod(ab, x, p)), (32, mul_mod(b, x3, p))]));
    // (3,1,0,0)
    set(3, 1, 0, 0, sum(&[(-4, mul_mod(a3, x, p)), (-8, a2b), (16, mul_mod(ab, x2, p)), (32, mul_mod(b2, x, p))]));
    // (4,0,0,0)
    set(4, 0, 0, 0, sum(&[(1, a4), (-8, mul_mod(a2b, x, p)), (16, mul_mod(b2, x2, p))]));

    c
}

/// Universal rational triple-point u(xQ) = (u1, u2, u3, u4) in P^3 of tilde_S4^{sym}(e1, e2, e3, Z; xQ).
pub fn s4_sym_triple_point(a: u64, b: u64, xq: u64, p: u64) -> [u64; 4] {
    let a2 = mul_mod(a, a, p);
    let a3 = mul_mod(a2, a, p);
    let b2 = mul_mod(b, b, p);
    let ab = mul_mod(a, b, p);
    let x = xq % p;
    let x2 = mul_mod(x, x, p);
    let x3 = mul_mod(x2, x, p);

    // u1 = 3 A x^2 + 9 B x - A^2
    let u1 = sub_mod(
        add_mod(mul_mod(3, mul_mod(a, x2, p), p), mul_mod(9, mul_mod(b, x, p), p), p),
        a2,
        p,
    );
    // u2 = -A x^3 - 9 B x^2 + 3 A^2 x + 2 A B
    let u2 = sub_mod(
        add_mod(mul_mod(3, mul_mod(a2, x, p), p), mul_mod(2, ab, p), p),
        add_mod(mul_mod(a, x3, p), mul_mod(9, mul_mod(b, x2, p), p), p),
        p,
    );
    // u3 = B x^3 - A^2 x^2 - 2 A B x - A^3 - 8 B^2
    let u3 = sub_mod(
        mul_mod(b, x3, p),
        add_mod(
            add_mod(mul_mod(a2, x2, p), mul_mod(2, mul_mod(ab, x, p), p), p),
            add_mod(a3, mul_mod(8, b2, p), p),
            p,
        ),
        p,
    );
    // u4 = -(x^3 + A x + B)
    let u4 = neg_mod(add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p), p);
    [u1, u2, u3, u4]
}

/// Veronese square v_2(u) in QUAT_DEG2 order (with cross terms multiplied by 2 for differential operator (u . nabla)^2).
/// Wait: Cat_{2,2}(F) * w = 0 where w_beta = (2 / beta!) * u^beta!
/// Specifically, for beta = (b1,b2,b3,b4), (u . nabla)^2 = sum_{|beta|=2} (2!/beta!) u^beta d^beta,
/// so w_beta = (2 / (b1! b2! b3! b4!)) * u1^b1 u2^b2 u3^b3 u4^b4 (1 for squares, 2 for cross terms)!
pub fn differential_square_quat(u: &[u64; 4], p: u64) -> Vec<u64> {
    let mut w = Vec::with_capacity(10);
    for &(b1, b2, b3, b4) in &QUAT_DEG2 {
        let mut val = 1u64;
        for _ in 0..b1 {
            val = mul_mod(val, u[0], p);
        }
        for _ in 0..b2 {
            val = mul_mod(val, u[1], p);
        }
        for _ in 0..b3 {
            val = mul_mod(val, u[2], p);
        }
        for _ in 0..b4 {
            val = mul_mod(val, u[3], p);
        }
        let mult = 2 / (fact_u64(b1) * fact_u64(b2) * fact_u64(b3) * fact_u64(b4));
        w.push(mul_mod(val, mult, p));
    }
    w
}

/// Evaluate a quaternary quartic at (e1, e2, e3, Z).
pub fn eval_quat_deg4(coeffs: &[u64; 35], v: [u64; 4], p: u64) -> u64 {
    let monoms = quat_deg4_monoms();
    let mut acc = 0u64;
    for (idx, &(a, b, c, d)) in monoms.iter().enumerate() {
        let co = coeffs[idx];
        if co == 0 {
            continue;
        }
        let mut t = co;
        t = mul_mod(t, pow_mod(v[0], a as u64, p), p);
        t = mul_mod(t, pow_mod(v[1], b as u64, p), p);
        t = mul_mod(t, pow_mod(v[2], c as u64, p), p);
        t = mul_mod(t, pow_mod(v[3], d as u64, p), p);
        acc = add_mod(acc, t, p);
    }
    acc
}

/// Compute raw degree-12 S_4(x1, x2, x3; xQ) directly via Res_t(S_3(x1, x2, t), S_3(x3, xQ, t))
/// stored in a dense 5x5x5 array indexed by (i1, i2, i3) with 0 <= i_k <= 4 (homogenizing exponent is 12 - i1 - i2 - i3).
pub fn semaev_s4_raw_deg12(a: u64, b: u64, xq: u64, p: u64) -> [[[u64; 5]; 5]; 5] {
    // Polynomials in (x1, x2, x3) with degrees <= 4 in each variable -> represented as Vec<((usize,usize,usize), u64)>
    let poly3_mul = |f: &[[[u64; 5]; 5]; 5], g: &[[[u64; 5]; 5]; 5]| -> [[[u64; 5]; 5]; 5] {
        let mut out = [[[0u64; 5]; 5]; 5];
        for i1 in 0..5 {
            for i2 in 0..5 {
                for i3 in 0..5 {
                    let fv = f[i1][i2][i3];
                    if fv == 0 {
                        continue;
                    }
                    for j1 in 0..(5 - i1) {
                        for j2 in 0..(5 - i2) {
                            for j3 in 0..(5 - i3) {
                                let gv = g[j1][j2][j3];
                                if gv != 0 {
                                    out[i1 + j1][i2 + j2][i3 + j3] = add_mod(
                                        out[i1 + j1][i2 + j2][i3 + j3],
                                        mul_mod(fv, gv, p),
                                        p,
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
        out
    };
    let poly3_sub = |f: &[[[u64; 5]; 5]; 5], g: &[[[u64; 5]; 5]; 5]| -> [[[u64; 5]; 5]; 5] {
        let mut out = [[[0u64; 5]; 5]; 5];
        for i1 in 0..5 {
            for i2 in 0..5 {
                for i3 in 0..5 {
                    out[i1][i2][i3] = sub_mod(f[i1][i2][i3], g[i1][i2][i3], p);
                }
            }
        }
        out
    };

    // S_3(x1, x2, t) = a2 t^2 + a1 t + a0
    let mut a2 = [[[0u64; 5]; 5]; 5];
    a2[2][0][0] = 1;
    a2[1][1][0] = neg_mod(2 % p, p);
    a2[0][2][0] = 1;

    let mut a1 = [[[0u64; 5]; 5]; 5];
    let m2 = neg_mod(2 % p, p);
    let m2a = neg_mod(mul_mod(2, a, p), p);
    let m4b = neg_mod(mul_mod(4, b, p), p);
    a1[2][1][0] = m2;
    a1[1][2][0] = m2;
    a1[1][0][0] = m2a;
    a1[0][1][0] = m2a;
    a1[0][0][0] = m4b;

    let mut a0 = [[[0u64; 5]; 5]; 5];
    a0[2][2][0] = 1;
    a0[1][1][0] = m2a;
    a0[1][0][0] = m4b;
    a0[0][1][0] = m4b;
    a0[0][0][0] = mul_mod(a, a, p);

    // S_3(x3, xQ, t) = b2 t^2 + b1 t + b0
    let xq2 = mul_mod(xq, xq, p);
    let mut b2 = [[[0u64; 5]; 5]; 5];
    b2[0][0][2] = 1;
    b2[0][0][1] = neg_mod(mul_mod(2, xq, p), p);
    b2[0][0][0] = xq2;

    let mut b1 = [[[0u64; 5]; 5]; 5];
    b1[0][0][2] = neg_mod(mul_mod(2, xq, p), p);
    b1[0][0][1] = neg_mod(add_mod(mul_mod(2, xq2, p), mul_mod(2, a, p), p), p);
    b1[0][0][0] = neg_mod(
        add_mod(mul_mod(2, mul_mod(a, xq, p), p), mul_mod(4, b, p), p),
        p,
    );

    let mut b0 = [[[0u64; 5]; 5]; 5];
    b0[0][0][2] = xq2;
    b0[0][0][1] = neg_mod(
        add_mod(mul_mod(2, mul_mod(a, xq, p), p), mul_mod(4, b, p), p),
        p,
    );
    b0[0][0][0] = sub_mod(mul_mod(a, a, p), mul_mod(4, mul_mod(b, xq, p), p), p);

    // Res_t = (a2 b0 - a0 b2)^2 - (a2 b1 - a1 b2)(a1 b0 - a0 b1)
    let u = poly3_sub(&poly3_mul(&a2, &b0), &poly3_mul(&a0, &b2));
    let v = poly3_sub(&poly3_mul(&a2, &b1), &poly3_mul(&a1, &b2));
    let w = poly3_sub(&poly3_mul(&a1, &b0), &poly3_mul(&a0, &b1));
    poly3_sub(&poly3_mul(&u, &u), &poly3_mul(&v, &w))
}

/// Generate all 4-variable monomials of total degree `deg`.
pub fn monoms_4var(deg: usize) -> Vec<(usize, usize, usize, usize)> {
    let mut out = Vec::new();
    for a in 0..=deg {
        for b in 0..=(deg - a) {
            for c in 0..=(deg - a - b) {
                out.push((a, b, c, deg - a - b - c));
            }
        }
    }
    out
}

/// Compute exact F_p-rank of Cat_{a, 12-a}(tilde_S4(X1, X2, X3, Z; xQ)) for raw degree-12 S_4.
/// Returns (total_rows, total_cols, nontrivial_rows, exact_rank).
pub fn cat_rank_raw_s4_deg12(
    poly: &[[[u64; 5]; 5]; 5],
    a_deg: usize,
    p: u64,
) -> (usize, usize, usize, usize) {
    let b_deg = 12 - a_deg;
    let ma = monoms_4var(a_deg);
    let mb = monoms_4var(b_deg);
    let inv_12f = inv_mod(fact_u64(12) % p, p);

    // Restrict to rows/cols with individual x1, x2, x3 degree <= 4 (others are identically 0)
    let ma_nz: Vec<(usize, usize, usize, usize)> = ma
        .iter()
        .copied()
        .filter(|&(i1, i2, i3, _)| i1 <= 4 && i2 <= 4 && i3 <= 4)
        .collect();
    let mb_nz: Vec<(usize, usize, usize, usize)> = mb
        .iter()
        .copied()
        .filter(|&(i1, i2, i3, _)| i1 <= 4 && i2 <= 4 && i3 <= 4)
        .collect();

    let mut mat = vec![vec![0u64; mb_nz.len()]; ma_nz.len()];
    for (r, &(a1, a2, a3, a4)) in ma_nz.iter().enumerate() {
        for (c, &(b1, b2, b3, b4)) in mb_nz.iter().enumerate() {
            let g1 = a1 + b1;
            let g2 = a2 + b2;
            let g3 = a3 + b3;
            if g1 <= 4 && g2 <= 4 && g3 <= 4 {
                let co = poly[g1][g2][g3];
                if co != 0 {
                    let g4 = a4 + b4;
                    let mult = mul_mod(
                        mul_mod(fact_u64(g1) % p, fact_u64(g2) % p, p),
                        mul_mod(fact_u64(g3) % p, fact_u64(g4) % p, p),
                        p,
                    );
                    mat[r][c] = mul_mod(mul_mod(co, mult, p), inv_12f, p);
                }
            }
        }
    }
    let rk = fp_rank(&mat, p);
    (ma.len(), mb.len(), ma_nz.len(), rk)
}

// ============================================================================
// 8. Panel 3 Helpers: Evaluation vs Zero-Indicator Matrices & Random Nulls
// ============================================================================

/// Sample a Q-paired basis B_Q = {P_k, Q - P_k} of size `size` (even) with distinct x-coordinates.
pub fn sample_q_paired_basis(
    curve: &EcCurve,
    q: EcPoint,
    size: usize,
    rng: &mut SplitMix64,
) -> Vec<u64> {
    assert!(size.is_multiple_of(2));
    let mut used_x = HashSet::with_capacity(size * 2);
    let mut xs = Vec::with_capacity(size);
    while xs.len() < size {
        let pt = curve.random_point(rng);
        let EcPoint::Affine(x1, _) = pt else {
            continue;
        };
        let comp = curve.add(q, curve.neg(pt));
        let EcPoint::Affine(x2, _) = comp else {
            continue;
        };
        if x1 == x2 || used_x.contains(&x1) || used_x.contains(&x2) {
            continue;
        }
        used_x.insert(x1);
        used_x.insert(x2);
        xs.push(x1);
        xs.push(x2);
    }
    rng.shuffle(&mut xs);
    xs
}

/// Sample a uniform random factor base B of `size` points with distinct x-coordinates.
pub fn sample_uniform_factor_base(
    curve: &EcCurve,
    size: usize,
    rng: &mut SplitMix64,
) -> Vec<EcPoint> {
    let mut used_x = HashSet::with_capacity(size * 2);
    let mut pts = Vec::with_capacity(size);
    while pts.len() < size {
        let pt = curve.random_point(rng);
        let EcPoint::Affine(x, _) = pt else {
            continue;
        };
        if used_x.insert(x) {
            pts.push(pt);
        }
    }
    pts
}

/// Generate a matched random fixed-point-free involution matrix (size x size) with optional rare noise.
pub fn sample_random_involution_matrix(
    size: usize,
    extra_ones: usize,
    rng: &mut SplitMix64,
) -> Vec<Vec<u64>> {
    let mut perm: Vec<usize> = (0..size).collect();
    rng.shuffle(&mut perm);
    let mut mat = vec![vec![0u64; size]; size];
    for &[u, v] in perm.as_chunks::<2>().0 {
        mat[u][v] = 1;
        mat[v][u] = 1;
    }
    for _ in 0..extra_ones {
        let i = rng.gen_range(size as u64) as usize;
        let j = rng.gen_range(size as u64) as usize;
        if i != j {
            mat[i][j] = 1;
            mat[j][i] = 1;
        }
    }
    mat
}

/// Generate a matched random even-weight (pair-matched) binary relation matrix
/// with the exact same per-row nonzero count as the observed symmetric S_3 relation matrix.
pub fn sample_random_2sparse_matrix(
    row_weights: &[usize],
    cols: usize,
    rng: &mut SplitMix64,
) -> Vec<Vec<u64>> {
    let mut mat = vec![vec![0u64; cols]; row_weights.len()];
    let mut idxs: Vec<usize> = (0..cols).collect();
    for (r, &w) in row_weights.iter().enumerate() {
        let k = w.min(cols);
        for j in 0..k {
            let swap_idx = j + (rng.gen_range((cols - j) as u64) as usize);
            idxs.swap(j, swap_idx);
            mat[r][idxs[j]] = 1;
        }
    }
    mat
}

pub fn binary_to_f64(mat: &[Vec<u64>]) -> Vec<Vec<f64>> {
    mat.iter()
        .map(|r| r.iter().map(|&v| if v != 0 { 1.0 } else { 0.0 }).collect())
        .collect()
}

// ============================================================================
// 9. Unit Tests (Zero-Mock Self-Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_s3_and_s4_vanish_on_curve_relations() {
        let mut rng = SplitMix64::new(42);
        let (curve, g) = sample_prime_order_curve(&mut rng, 14);
        let p = curve.p;
        let p1 = curve.scalar_mul(g, 17);
        let p2 = curve.scalar_mul(g, 43);
        let p3 = curve.neg(curve.add(p1, p2));
        if let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _), EcPoint::Affine(x3, _)) =
            (p1, p2, p3)
        {
            assert_eq!(semaev_s3_eval(curve.a, curve.b, x1, x2, x3, p), 0);
        } else {
            panic!("unexpected infinity");
        }

        // Verify S_4^{sym} == S_4^{raw} on random triples AND vanishes on P1+P2+P3+Q=O
        let q = curve.scalar_mul(g, 99);
        let EcPoint::Affine(xq, _) = q else { panic!() };
        let s4_sym = semaev_s4_sym_quartic(curve.a, curve.b, xq, p);
        let s4_raw = semaev_s4_raw_deg12(curve.a, curve.b, xq, p);

        // Compare on 5 random triples
        for _ in 0..5 {
            let x1 = rng.gen_range(p);
            let x2 = rng.gen_range(p);
            let x3 = rng.gen_range(p);
            let e1 = add_mod(add_mod(x1, x2, p), x3, p);
            let e2 = add_mod(
                add_mod(mul_mod(x1, x2, p), mul_mod(x1, x3, p), p),
                mul_mod(x2, x3, p),
                p,
            );
            let e3 = mul_mod(mul_mod(x1, x2, p), x3, p);
            let v_sym = eval_quat_deg4(&s4_sym, [e1, e2, e3, 1], p);
            let mut v_raw = 0u64;
            for (i1, slice1) in s4_raw.iter().enumerate() {
                let px1 = pow_mod(x1, i1 as u64, p);
                for (i2, slice2) in slice1.iter().enumerate() {
                    let px12 = mul_mod(px1, pow_mod(x2, i2 as u64, p), p);
                    for (i3, &co) in slice2.iter().enumerate() {
                        if co != 0 {
                            let term = mul_mod(co, mul_mod(px12, pow_mod(x3, i3 as u64, p), p), p);
                            v_raw = add_mod(v_raw, term, p);
                        }
                    }
                }
            }
            assert_eq!(v_sym, v_raw, "S4_sym vs S4_raw mismatch");
        }

        // Vanishing on P1 + P2 + P3 + Q = O
        let p3_4 = curve.neg(curve.add(curve.add(p1, p2), q));
        if let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _), EcPoint::Affine(x3, _)) =
            (p1, p2, p3_4)
        {
            let e1 = add_mod(add_mod(x1, x2, p), x3, p);
            let e2 = add_mod(
                add_mod(mul_mod(x1, x2, p), mul_mod(x1, x3, p), p),
                mul_mod(x2, x3, p),
                p,
            );
            let e3 = mul_mod(mul_mod(x1, x2, p), x3, p);
            assert_eq!(eval_quat_deg4(&s4_sym, [e1, e2, e3, 1], p), 0);
        }
    }

    #[test]
    fn test_closed_form_determinants_and_triple_point_annihilator() {
        let mut rng = SplitMix64::new(1337);
        let (curve, _) = sample_prime_order_curve(&mut rng, 15);
        let p = curve.p;

        // 10x10 quaternary det parity
        let q4 = semaev_s3_quaternary_quartic(curve.a, curve.b, p);
        let cat10 = cat22_quaternary(&q4, p);
        assert_eq!(fp_rank(&cat10, p), 10);
        assert_eq!(
            fp_det(&cat10, p),
            det_cat22_s3_quaternary_closed(curve.a, curve.b, p)
        );

        // 6x6 ternary det parity and S_4^{sym} triple-point annihilation
        for _ in 0..16 {
            let xq = rng.gen_range(p);
            let t4 = semaev_s3_ternary_quartic(curve.a, curve.b, xq, p);
            let cat6 = cat22_ternary(&t4, p);
            assert_eq!(
                fp_det(&cat6, p),
                det_cat22_s3_ternary_closed(curve.a, curve.b, xq, p)
            );

            let s4 = semaev_s4_sym_quartic(curve.a, curve.b, xq, p);
            let cat_s4 = cat22_quaternary(&s4, p);
            let u = s4_sym_triple_point(curve.a, curve.b, xq, p);
            let w = differential_square_quat(&u, p);
            let prod = fp_mat_vec(&cat_s4, &w, p);
            assert!(prod.iter().all(|&v| v == 0), "triple-point annihilator failed");
            assert_eq!(fp_rank(&cat_s4, p), 9);
        }

        // Raw S_4 deg-12 maximal non-trivial ranks
        let raw = semaev_s4_raw_deg12(curve.a, curve.b, 7 % p, p);
        assert_eq!(cat_rank_raw_s4_deg12(&raw, 4, p).3, 35);
        assert_eq!(cat_rank_raw_s4_deg12(&raw, 5, p).3, 53);
        assert_eq!(cat_rank_raw_s4_deg12(&raw, 6, p).3, 72);
    }

    #[test]
    fn test_blind_apolarity_recovery_r123() {
        let mut rng = SplitMix64::new(9001);
        let p = sample_prime(&mut rng, 18);
        for r in 1..=3usize {
            let mut planted = Vec::new();
            loop {
                planted.clear();
                let mut rows = Vec::new();
                for _ in 0..r {
                    let u = rng.gen_range(p);
                    let v = rng.gen_range(p);
                    let c = rng.gen_nonzero(p);
                    planted.push((u, v, c));
                    rows.push(vec![1, u, v]);
                }
                // Ensure general position (non-collinear for r=3, distinct for r=2)
                if fp_rank(&rows, p) == r {
                    break;
                }
            }
            planted.sort_unstable();
            let coeffs = expand_planted_ternary_quartic(&planted, p);
            let cat = cat22_ternary(&coeffs, p);
            assert_eq!(fp_rank(&cat, p), r);
            let rec = blind_apolarity_recover_r123(&coeffs, p, &mut rng)
                .expect("blind apolarity failed");
            assert_eq!(rec, planted);
            assert_eq!(expand_planted_ternary_quartic(&rec, p), coeffs);
        }
    }

    #[test]
    fn test_svd_effective_rank_and_pollard_rho() {
        // Identity matrix 8x8 has effective rank == 8.0
        let mut eye = vec![vec![0.0; 8]; 8];
        for (i, row) in eye.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        let reff = real_svd_effective_rank(&eye);
        assert!((reff - 8.0).abs() < 1e-6);

        // Rank-1 all-ones matrix has effective rank == 1.0
        let ones = vec![vec![1.0; 8]; 8];
        assert!((real_svd_effective_rank(&ones) - 1.0).abs() < 1e-6);

        // W=16 Pollard rho exact verification
        let mut rng = SplitMix64::new(2026);
        let (curve, g) = sample_prime_order_curve(&mut rng, 14);
        let k_true = 1 + rng.gen_range(curve.order - 1);
        let q = curve.scalar_mul(g, k_true);
        let res = pollard_rho_w16(&curve, g, q, &mut rng);
        assert!(res.verified);
        assert_eq!(res.k_recovered, k_true);
    }
}
