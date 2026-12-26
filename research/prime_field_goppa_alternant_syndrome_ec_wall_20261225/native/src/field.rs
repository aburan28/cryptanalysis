//! Exact F_p arithmetic, F_p[z] polynomial algebra, and F_p Gaussian elimination.

use crate::prng::SplitMix64;

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
}

impl OpCounter {
    pub fn total(&self) -> u64 {
        self.adds + self.muls + self.invs
    }
}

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

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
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
    // Deterministic bases for all 64-bit integers.
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn random_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut cand = rng.range_u64(lo, hi) | 1;
        if cand < lo {
            cand |= lo;
        }
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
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

/// Polynomial over F_p stored in ascending degree order: coeffs[i] = [z^i].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        let mut poly = Self { coeffs };
        poly.trim();
        poly
    }

    pub fn monomial(deg: usize, coeff: u64, p: u64) -> Self {
        let c = coeff % p;
        if c == 0 {
            return Self::zero();
        }
        let mut coeffs = vec![0u64; deg + 1];
        coeffs[deg] = c;
        Self { coeffs }
    }

    pub fn trim(&mut self) {
        while self.coeffs.last() == Some(&0) {
            self.coeffs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn coeff(&self, i: usize) -> u64 {
        self.coeffs.get(i).copied().unwrap_or(0)
    }

    pub fn leading_coeff(&self) -> u64 {
        self.coeffs.last().copied().unwrap_or(0)
    }

    #[allow(dead_code)]
    pub fn add(&self, other: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = add_mod(self.coeff(i), other.coeff(i), p);
            ops.adds += 1;
        }
        let mut poly = Self { coeffs: out };
        poly.trim();
        poly
    }

    pub fn sub(&self, other: &Self, p: u64, ops: &mut OpCounter) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = sub_mod(self.coeff(i), other.coeff(i), p);
            ops.adds += 1;
        }
        let mut poly = Self { coeffs: out };
        poly.trim();
        poly
    }

    pub fn scale(&self, s: u64, p: u64, ops: &mut OpCounter) -> Self {
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len());
        for &c in &self.coeffs {
            out.push(mul_mod(c, s, p));
            ops.muls += 1;
        }
        let mut poly = Self { coeffs: out };
        poly.trim();
        poly
    }

    pub fn mul(&self, other: &Self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                let prod = mul_mod(a, b, p);
                out[i + j] = add_mod(out[i + j], prod, p);
                ops.muls += 1;
                ops.adds += 1;
            }
        }
        let mut poly = Self { coeffs: out };
        poly.trim();
        poly
    }

    pub fn mod_zk(&self, k: usize) -> Self {
        let take = self.coeffs.len().min(k);
        let mut poly = Self {
            coeffs: self.coeffs[..take].to_vec(),
        };
        poly.trim();
        poly
    }

    pub fn div_rem(&self, divisor: &Self, p: u64, ops: &mut OpCounter) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let mut rem = self.clone();
        let d_deg = divisor.coeffs.len() - 1;
        if rem.coeffs.len() <= d_deg {
            return (Self::zero(), rem);
        }
        let inv_lc = inv_mod(divisor.leading_coeff(), p).expect("prime modulus");
        ops.invs += 1;
        let mut q = vec![0u64; rem.coeffs.len() - d_deg];
        while !rem.is_zero() && rem.coeffs.len() > d_deg {
            let shift = (rem.coeffs.len() - 1) - d_deg;
            let factor = mul_mod(rem.leading_coeff(), inv_lc, p);
            ops.muls += 1;
            q[shift] = factor;
            for (j, &dc) in divisor.coeffs.iter().enumerate() {
                let prod = mul_mod(factor, dc, p);
                rem.coeffs[shift + j] = sub_mod(rem.coeffs[shift + j], prod, p);
                ops.muls += 1;
                ops.adds += 1;
            }
            rem.trim();
        }
        let mut q_poly = Self { coeffs: q };
        q_poly.trim();
        (q_poly, rem)
    }

    pub fn eval(&self, x: u64, p: u64, ops: &mut OpCounter) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = mul_mod(acc, x, p);
            acc = add_mod(acc, c, p);
            ops.muls += 1;
            ops.adds += 1;
        }
        acc
    }

    pub fn formal_deriv(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(mul_mod(c, (i as u64) % p, p));
            ops.muls += 1;
        }
        let mut poly = Self { coeffs: out };
        poly.trim();
        poly
    }
}

/// Exact F_p Gaussian elimination rank of an m x n matrix.
pub fn matrix_rank_mod_p(mat: &[Vec<u64>], p: u64, ops: &mut OpCounter) -> usize {
    if mat.is_empty() {
        return 0;
    }
    let rows = mat.len();
    let cols = mat[0].len();
    let mut a = mat.to_vec();
    let mut r = 0usize;
    for c in 0..cols {
        if r >= rows {
            break;
        }
        let mut piv = None;
        for (i, row) in a.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(p_row) = piv else { continue };
        a.swap(r, p_row);
        let inv = inv_mod(a[r][c], p).expect("nonzero pivot mod prime");
        ops.invs += 1;
        for val in a[r].iter_mut().skip(c) {
            *val = mul_mod(*val, inv, p);
            ops.muls += 1;
        }
        let pivot_row = a[r].clone();
        for row in a.iter_mut().skip(r + 1) {
            let f = row[c];
            if f == 0 {
                continue;
            }
            for (dst, &src) in row[c..cols].iter_mut().zip(pivot_row[c..cols].iter()) {
                let prod = mul_mod(f, src, p);
                *dst = sub_mod(*dst, prod, p);
                ops.muls += 1;
                ops.adds += 1;
            }
        }
        r += 1;
    }
    r
}

/// Find a non-zero vector v in the right kernel of an m x n matrix over F_p (A * v = 0).
pub fn matrix_right_nullvec(mat: &[Vec<u64>], p: u64, ops: &mut OpCounter) -> Option<Vec<u64>> {
    if mat.is_empty() {
        return None;
    }
    let rows = mat.len();
    let cols = mat[0].len();
    let mut a = mat.to_vec();
    let mut piv_cols = Vec::new();
    let mut r = 0usize;
    for c in 0..cols {
        if r >= rows {
            break;
        }
        let mut piv = None;
        for (i, row) in a.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(p_row) = piv else { continue };
        a.swap(r, p_row);
        let inv = inv_mod(a[r][c], p).expect("nonzero pivot");
        ops.invs += 1;
        for val in a[r].iter_mut().skip(c) {
            *val = mul_mod(*val, inv, p);
            ops.muls += 1;
        }
        let pivot_row = a[r].clone();
        for (i, row) in a.iter_mut().enumerate() {
            if i == r {
                continue;
            }
            let f = row[c];
            if f == 0 {
                continue;
            }
            for (dst, &src) in row[c..cols].iter_mut().zip(pivot_row[c..cols].iter()) {
                let prod = mul_mod(f, src, p);
                *dst = sub_mod(*dst, prod, p);
                ops.muls += 1;
                ops.adds += 1;
            }
        }
        piv_cols.push((r, c));
        r += 1;
    }
    let mut is_piv = vec![false; cols];
    for &(_, c) in &piv_cols {
        is_piv[c] = true;
    }
    let free_col = (0..cols).find(|&c| !is_piv[c])?;
    let mut v = vec![0u64; cols];
    v[free_col] = 1;
    for &(row_idx, pcol) in &piv_cols {
        v[pcol] = neg_mod(a[row_idx][free_col], p);
    }
    Some(v)
}

/// Solve an exact (possibly overdetermined) linear system A * x = b over F_p.
/// Returns Some(x) iff a unique exact solution exists.
pub fn solve_linear_unique_mod_p(
    mat: &[Vec<u64>],
    rhs: &[u64],
    p: u64,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let rows = mat.len();
    if rows == 0 || rhs.len() != rows {
        return None;
    }
    let cols = mat[0].len();
    if cols == 0 {
        return if rhs.iter().all(|&b| b % p == 0) {
            Some(Vec::new())
        } else {
            None
        };
    }
    let mut a: Vec<Vec<u64>> = mat
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut r = row.clone();
            r.push(rhs[i] % p);
            r
        })
        .collect();
    let mut r = 0usize;
    for c in 0..cols {
        if r >= rows {
            return None;
        }
        let mut piv = None;
        for (i, row) in a.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let p_row = piv?;
        a.swap(r, p_row);
        let inv = inv_mod(a[r][c], p)?;
        ops.invs += 1;
        for val in a[r].iter_mut().skip(c) {
            *val = mul_mod(*val, inv, p);
            ops.muls += 1;
        }
        let pivot_row = a[r].clone();
        for (i, row) in a.iter_mut().enumerate() {
            if i == r {
                continue;
            }
            let f = row[c];
            if f == 0 {
                continue;
            }
            for (dst, &src) in row[c..=cols].iter_mut().zip(pivot_row[c..=cols].iter()) {
                let prod = mul_mod(f, src, p);
                *dst = sub_mod(*dst, prod, p);
                ops.muls += 1;
                ops.adds += 1;
            }
        }
        r += 1;
    }
    for row in a.iter().skip(cols) {
        if row[cols] != 0 {
            return None;
        }
    }
    let mut sol = vec![0u64; cols];
    for (i, slot) in sol.iter_mut().enumerate() {
        *slot = a[i][cols];
    }
    Some(sol)
}
