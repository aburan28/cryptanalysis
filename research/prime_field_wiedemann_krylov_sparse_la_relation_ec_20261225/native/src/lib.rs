#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

pub const EC_ADD_FMULS: u64 = 11;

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

    pub fn range_u64(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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
        t += m as i128;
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
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &witnesses {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

pub fn icbrt_ceil_u64(n: u64) -> usize {
    let mut x = (n as f64).cbrt().floor() as u64;
    while x.saturating_mul(x).saturating_mul(x) < n {
        x += 1;
    }
    x as usize
}

pub fn ififth_ceil_u64(n: u64) -> usize {
    let mut x = (n as f64).powf(0.2).floor() as u64;
    let pow5 = |v: u64| -> u128 {
        let u = v as u128;
        u * u * u * u * u
    };
    while pow5(x) < n as u128 {
        x += 1;
    }
    x as usize
}

pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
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
        let mut tmp = mul_mod(t, t, p);
        while tmp != 1 {
            tmp = mul_mod(tmp, tmp, p);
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

// ============================================================================
// Sparse CSR Matrix, Wiedemann Krylov + Berlekamp-Massey, and Dense GE
// ============================================================================

#[derive(Clone, Debug)]
pub struct SparseCsr {
    pub nrows: usize,
    pub ncols: usize,
    pub modulus: u64,
    pub row_ptr: Vec<usize>,
    pub col_idx: Vec<usize>,
    pub vals: Vec<u64>,
}

impl SparseCsr {
    pub fn from_rows(nrows: usize, ncols: usize, modulus: u64, rows: &[Vec<(usize, u64)>]) -> Self {
        let mut row_ptr = Vec::with_capacity(nrows + 1);
        let mut col_idx = Vec::new();
        let mut vals = Vec::new();
        row_ptr.push(0);
        for row in rows {
            for &(c, v) in row {
                let vm = v % modulus;
                if vm != 0 {
                    col_idx.push(c);
                    vals.push(vm);
                }
            }
            row_ptr.push(col_idx.len());
        }
        Self {
            nrows,
            ncols,
            modulus,
            row_ptr,
            col_idx,
            vals,
        }
    }

    pub fn nnz(&self) -> usize {
        self.vals.len()
    }

    pub fn csr_ram_bytes(&self) -> usize {
        self.row_ptr.len() * std::mem::size_of::<usize>()
            + self.col_idx.len() * std::mem::size_of::<usize>()
            + self.vals.len() * std::mem::size_of::<u64>()
    }

    pub fn mul_vec(&self, x: &[u64], fmuls: &mut u64) -> Vec<u64> {
        let mut out = vec![0u64; self.nrows];
        let m = self.modulus as u128;
        for (r, slot) in out.iter_mut().enumerate() {
            let start = self.row_ptr[r];
            let end = self.row_ptr[r + 1];
            let mut acc = 0u128;
            for k in start..end {
                acc += (self.vals[k] as u128) * (x[self.col_idx[k]] as u128);
                *fmuls += 1;
            }
            *slot = (acc % m) as u64;
        }
        out
    }

    pub fn scale_rows_left(&self, diag: &[u64], fmuls: &mut u64) -> Self {
        let mut vals = Vec::with_capacity(self.vals.len());
        for (r, &dr) in diag.iter().enumerate().take(self.nrows) {
            for k in self.row_ptr[r]..self.row_ptr[r + 1] {
                vals.push(mul_mod(dr, self.vals[k], self.modulus));
                *fmuls += 1;
            }
        }
        Self {
            nrows: self.nrows,
            ncols: self.ncols,
            modulus: self.modulus,
            row_ptr: self.row_ptr.clone(),
            col_idx: self.col_idx.clone(),
            vals,
        }
    }

    pub fn mul_transpose_vec(&self, y: &[u64], fmuls: &mut u64) -> Vec<u64> {
        let mut out = vec![0u64; self.ncols];
        let m = self.modulus;
        for (r, &yr) in y.iter().enumerate().take(self.nrows) {
            if yr == 0 {
                continue;
            }
            for k in self.row_ptr[r]..self.row_ptr[r + 1] {
                let c = self.col_idx[k];
                out[c] = add_mod(out[c], mul_mod(self.vals[k], yr, m), m);
                *fmuls += 1;
            }
        }
        out
    }

    pub fn verify_nullvec(&self, v: &[u64]) -> bool {
        if v.len() != self.ncols || v.iter().all(|&x| x % self.modulus == 0) {
            return false;
        }
        let mut dummy = 0u64;
        let res = self.mul_vec(v, &mut dummy);
        res.iter().all(|&x| x == 0)
    }

    pub fn to_dense(&self) -> Vec<Vec<u64>> {
        let mut mat = vec![vec![0u64; self.ncols]; self.nrows];
        for (r, row) in mat.iter_mut().enumerate() {
            for k in self.row_ptr[r]..self.row_ptr[r + 1] {
                let c = self.col_idx[k];
                row[c] = add_mod(row[c], self.vals[k], self.modulus);
            }
        }
        mat
    }
}

/// Exact Berlekamp-Massey over F_p.
/// Given sequence s[0..n], returns the minimal annihilating polynomial P(x) = sum_{j=0}^L p_j x^j
/// with p_L = 1 (monic of degree L) such that sum_{j=0}^L p_j s_{k+j} == 0 mod p for all valid k.
pub fn berlekamp_massey_mod(seq: &[u64], p: u64, fmuls: &mut u64, invs: &mut u64) -> Vec<u64> {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l: usize = 0;
    let mut m: usize = 1;
    let mut bv: u64 = 1;

    for idx in 0..n {
        let mut d = seq[idx] % p;
        for i in 1..=l {
            if c[i] != 0 {
                d = add_mod(d, mul_mod(c[i], seq[idx - i], p), p);
                *fmuls += 1;
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let inv_bv = inv_mod(bv, p).expect("nonzero discrepancy in prime field");
            *invs += 1;
            let coef = mul_mod(d, inv_bv, p);
            *fmuls += 1;
            let prev_c = c[..=l].to_vec();
            let b_len = prev_c.len().max(b.len().min(n + 1 - m));
            for i in 0..b_len {
                if i + m <= n && b[i] != 0 {
                    let term = mul_mod(coef, b[i], p);
                    *fmuls += 1;
                    c[i + m] = sub_mod(c[i + m], term, p);
                }
            }
            if 2 * l <= idx {
                let new_l = idx + 1 - l;
                for (slot, &val) in b.iter_mut().zip(prev_c.iter()) {
                    *slot = val;
                }
                for slot in b.iter_mut().skip(prev_c.len()) {
                    *slot = 0;
                }
                l = new_l;
                bv = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }

    // Reciprocal polynomial P(x) = x^L C(1/x): p_j = C_{L - j}, monic p_L = C_0 = 1.
    let mut poly = vec![0u64; l + 1];
    for j in 0..=l {
        poly[j] = c[l - j];
    }
    poly
}

#[derive(Clone, Debug)]
pub struct WiedemannResult {
    pub nullvec: Vec<u64>,
    pub verified: bool,
    pub minpoly_deg: usize,
    pub fmuls: u64,
    pub invs: u64,
    pub matvecs: u64,
    pub retries: usize,
    pub ram_bytes: usize,
}

/// Live Sparse Wiedemann Krylov + Berlekamp-Massey nullspace solver for square singular CSR matrix M mod p.
pub fn wiedemann_nullspace(
    mat: &SparseCsr,
    rng: &mut SplitMix64,
    max_retries: usize,
) -> WiedemannResult {
    assert_eq!(mat.nrows, mat.ncols);
    let n = mat.nrows;
    let p = mat.modulus;
    let mut total_fmuls = 0u64;
    let mut total_invs = 0u64;
    let mut total_matvecs = 0u64;

    // Working RAM: CSR + diag + cur + acc + seq (2n) + BM arrays (2n)
    let ram_bytes = mat.csr_ram_bytes() + (3 * n + 4 * n) * std::mem::size_of::<u64>();

    for attempt in 0..max_retries {
        let diag: Vec<u64> = (0..n).map(|_| rng.range_u64(1, p)).collect();
        let pre = mat.scale_rows_left(&diag, &mut total_fmuls);
        let use_sparse_init = attempt == 0 && p > 1_000;
        let init_idx = (rng.next_u64() as usize) % n;
        let proj_idx = (rng.next_u64() as usize) % n;

        let v0: Vec<u64> = if use_sparse_init {
            let mut v = vec![0u64; n];
            v[init_idx] = 1;
            v
        } else {
            (0..n).map(|_| rng.range_u64(1, p)).collect()
        };
        let u_vec: Option<Vec<u64>> = if use_sparse_init {
            None
        } else {
            Some((0..n).map(|_| rng.range_u64(1, p)).collect())
        };

        // b = A * v0 where A = D * M
        let mut cur = pre.mul_vec(&v0, &mut total_fmuls);
        total_matvecs += 1;
        if cur.iter().all(|&x| x == 0) {
            if mat.verify_nullvec(&v0) {
                return WiedemannResult {
                    nullvec: v0,
                    verified: true,
                    minpoly_deg: 0,
                    fmuls: total_fmuls,
                    invs: total_invs,
                    matvecs: total_matvecs,
                    retries: attempt,
                    ram_bytes,
                };
            }
            continue;
        }

        // Scalar Krylov sequence t_k = u^T A^{k+1} v0 for k = 0..2n-1
        let seq_len = 2 * n;
        let mut seq = Vec::with_capacity(seq_len);
        let proj = |vec: &[u64], fm: &mut u64| -> u64 {
            if let Some(ref u) = u_vec {
                let mut acc = 0u128;
                for (&ui, &vi) in u.iter().zip(vec.iter()) {
                    acc += (ui as u128) * (vi as u128);
                    *fm += 1;
                }
                (acc % (p as u128)) as u64
            } else {
                vec[proj_idx]
            }
        };
        seq.push(proj(&cur, &mut total_fmuls));
        for _ in 1..seq_len {
            cur = pre.mul_vec(&cur, &mut total_fmuls);
            total_matvecs += 1;
            seq.push(proj(&cur, &mut total_fmuls));
        }

        let poly = berlekamp_massey_mod(&seq, p, &mut total_fmuls, &mut total_invs);
        let deg = poly.len().saturating_sub(1);
        if deg == 0 {
            continue;
        }

        // Strip trailing zero powers: poly(x) = x^r * r_poly(x) with r_poly(0) != 0
        let mut r_shift = 0usize;
        while r_shift < poly.len() && poly[r_shift] == 0 {
            r_shift += 1;
        }
        if r_shift >= poly.len() {
            continue;
        }
        let r_poly = &poly[r_shift..];
        let r_deg = r_poly.len() - 1;

        // Horner evaluation: w = r_poly(A) * v0
        let mut acc = if use_sparse_init {
            let mut a = vec![0u64; n];
            a[init_idx] = r_poly[r_deg];
            a
        } else {
            v0.iter()
                .map(|&x| {
                    total_fmuls += 1;
                    mul_mod(r_poly[r_deg], x, p)
                })
                .collect()
        };
        for j in (0..r_deg).rev() {
            acc = pre.mul_vec(&acc, &mut total_fmuls);
            total_matvecs += 1;
            let coeff = r_poly[j];
            if coeff != 0 {
                if use_sparse_init {
                    acc[init_idx] = add_mod(acc[init_idx], coeff, p);
                } else {
                    for (a_slot, &v_val) in acc.iter_mut().zip(v0.iter()) {
                        *a_slot = add_mod(*a_slot, mul_mod(coeff, v_val, p), p);
                        total_fmuls += 1;
                    }
                }
            }
        }

        // Descend A^k w for k = 0..r_shift+1 until A * candidate == 0 and candidate != 0
        let mut cand = acc;
        for _ in 0..=(r_shift + 1) {
            if cand.iter().all(|&x| x == 0) {
                break;
            }
            let next = pre.mul_vec(&cand, &mut total_fmuls);
            total_matvecs += 1;
            if next.iter().all(|&x| x == 0) {
                if mat.verify_nullvec(&cand) {
                    return WiedemannResult {
                        nullvec: cand,
                        verified: true,
                        minpoly_deg: deg,
                        fmuls: total_fmuls,
                        invs: total_invs,
                        matvecs: total_matvecs,
                        retries: attempt,
                        ram_bytes,
                    };
                }
                break;
            }
            cand = next;
        }
    }

    WiedemannResult {
        nullvec: vec![0u64; n],
        verified: false,
        minpoly_deg: 0,
        fmuls: total_fmuls,
        invs: total_invs,
        matvecs: total_matvecs,
        retries: max_retries,
        ram_bytes,
    }
}

/// Matrix-free Sparse Wiedemann for rectangular overdetermined CSR matrix M (m >= n) via A = M^T D M.
pub fn wiedemann_nullspace_rect(
    mat: &SparseCsr,
    rng: &mut SplitMix64,
    max_retries: usize,
) -> WiedemannResult {
    let m_rows = mat.nrows;
    let n = mat.ncols;
    let p = mat.modulus;
    let mut total_fmuls = 0u64;
    let mut total_invs = 0u64;
    let mut total_matvecs = 0u64;
    let ram_bytes = mat.csr_ram_bytes() + (m_rows + 7 * n) * std::mem::size_of::<u64>();

    let apply_a = |mat_ref: &SparseCsr, diag: &[u64], x: &[u64], fm: &mut u64| -> Vec<u64> {
        let mut y = mat_ref.mul_vec(x, fm);
        for (yi, &di) in y.iter_mut().zip(diag.iter()) {
            *yi = mul_mod(*yi, di, p);
            *fm += 1;
        }
        mat_ref.mul_transpose_vec(&y, fm)
    };

    for attempt in 0..max_retries {
        let diag: Vec<u64> = (0..m_rows).map(|_| rng.range_u64(1, p)).collect();
        let use_sparse = attempt == 0 && p > 1_000;
        let init_idx = (rng.next_u64() as usize) % n;
        let proj_idx = (rng.next_u64() as usize) % n;
        let v0: Vec<u64> = if use_sparse {
            let mut v = vec![0u64; n];
            v[init_idx] = 1;
            v
        } else {
            (0..n).map(|_| rng.range_u64(1, p)).collect()
        };
        let u_vec: Option<Vec<u64>> = if use_sparse {
            None
        } else {
            Some((0..n).map(|_| rng.range_u64(1, p)).collect())
        };

        let mut cur = apply_a(mat, &diag, &v0, &mut total_fmuls);
        total_matvecs += 2;
        if cur.iter().all(|&x| x == 0) {
            if mat.verify_nullvec(&v0) {
                return WiedemannResult {
                    nullvec: v0,
                    verified: true,
                    minpoly_deg: 0,
                    fmuls: total_fmuls,
                    invs: total_invs,
                    matvecs: total_matvecs,
                    retries: attempt,
                    ram_bytes,
                };
            }
            continue;
        }

        let seq_len = 2 * n;
        let mut seq = Vec::with_capacity(seq_len);
        let proj = |vec: &[u64], fm: &mut u64| -> u64 {
            if let Some(ref u) = u_vec {
                let mut acc = 0u128;
                for (&ai, &bi) in u.iter().zip(vec.iter()) {
                    acc += (ai as u128) * (bi as u128);
                    *fm += 1;
                }
                (acc % (p as u128)) as u64
            } else {
                vec[proj_idx]
            }
        };
        seq.push(proj(&cur, &mut total_fmuls));
        for _ in 1..seq_len {
            cur = apply_a(mat, &diag, &cur, &mut total_fmuls);
            total_matvecs += 2;
            seq.push(proj(&cur, &mut total_fmuls));
        }

        let poly = berlekamp_massey_mod(&seq, p, &mut total_fmuls, &mut total_invs);
        let deg = poly.len().saturating_sub(1);
        if deg == 0 {
            continue;
        }
        let mut r_shift = 0usize;
        while r_shift < poly.len() && poly[r_shift] == 0 {
            r_shift += 1;
        }
        if r_shift >= poly.len() {
            continue;
        }
        let r_poly = &poly[r_shift..];
        let r_deg = r_poly.len() - 1;

        let mut acc: Vec<u64> = if use_sparse {
            let mut a = vec![0u64; n];
            a[init_idx] = r_poly[r_deg];
            a
        } else {
            v0.iter()
                .map(|&x| {
                    total_fmuls += 1;
                    mul_mod(r_poly[r_deg], x, p)
                })
                .collect()
        };
        for j in (0..r_deg).rev() {
            acc = apply_a(mat, &diag, &acc, &mut total_fmuls);
            total_matvecs += 2;
            let coeff = r_poly[j];
            if coeff != 0 {
                if use_sparse {
                    acc[init_idx] = add_mod(acc[init_idx], coeff, p);
                } else {
                    for (a_slot, &v_val) in acc.iter_mut().zip(v0.iter()) {
                        *a_slot = add_mod(*a_slot, mul_mod(coeff, v_val, p), p);
                        total_fmuls += 1;
                    }
                }
            }
        }

        let mut cand = acc;
        for _ in 0..=(r_shift + 1) {
            if cand.iter().all(|&x| x == 0) {
                break;
            }
            if mat.verify_nullvec(&cand) {
                return WiedemannResult {
                    nullvec: cand,
                    verified: true,
                    minpoly_deg: deg,
                    fmuls: total_fmuls,
                    invs: total_invs,
                    matvecs: total_matvecs,
                    retries: attempt,
                    ram_bytes,
                };
            }
            cand = apply_a(mat, &diag, &cand, &mut total_fmuls);
            total_matvecs += 2;
        }
    }

    WiedemannResult {
        nullvec: vec![0u64; n],
        verified: false,
        minpoly_deg: 0,
        fmuls: total_fmuls,
        invs: total_invs,
        matvecs: total_matvecs,
        retries: max_retries,
        ram_bytes,
    }
}

#[derive(Clone, Debug)]
pub struct DenseGeResult {
    pub nullvec: Vec<u64>,
    pub verified: bool,
    pub rank: usize,
    pub fmuls: u64,
    pub invs: u64,
    pub ram_bytes: usize,
}

/// Exact dense Gaussian elimination mod p for nullspace and rank audit.
pub fn dense_ge_nullspace(mat: &SparseCsr) -> DenseGeResult {
    let nrows = mat.nrows;
    let ncols = mat.ncols;
    let p = mat.modulus;
    let mut a = mat.to_dense();
    let ram_bytes = nrows * ncols * std::mem::size_of::<u64>();
    let mut fmuls = 0u64;
    let mut invs = 0u64;

    let mut pivot_cols: Vec<usize> = Vec::new();
    let mut is_pivot_col = vec![false; ncols];
    let mut row = 0usize;

    for col in 0..ncols {
        if row >= nrows {
            break;
        }
        let mut piv = None;
        for (r, rvec) in a.iter().enumerate().skip(row) {
            if rvec[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        if pr != row {
            a.swap(row, pr);
        }
        let inv_p = inv_mod(a[row][col], p).expect("nonzero pivot in prime field");
        invs += 1;
        for cell in a[row].iter_mut().skip(col) {
            *cell = mul_mod(*cell, inv_p, p);
            fmuls += 1;
        }
        let piv_tail: Vec<u64> = a[row][(col + 1)..ncols].to_vec();
        for target_row in a.iter_mut().skip(row + 1) {
            let factor = target_row[col];
            target_row[col] = 0;
            // Textbook dense O(B^3) elimination pass across full dense row tail
            for (cell, &pv) in target_row[(col + 1)..ncols].iter_mut().zip(piv_tail.iter()) {
                let prod = mul_mod(factor, pv, p);
                fmuls += 1;
                *cell = sub_mod(*cell, prod, p);
            }
        }
        pivot_cols.push(col);
        is_pivot_col[col] = true;
        row += 1;
    }

    let rank = pivot_cols.len();
    let mut nullvec = vec![0u64; ncols];
    let free_col = is_pivot_col.iter().position(|&flag| !flag);
    if let Some(fc) = free_col {
        nullvec[fc] = 1;
        for r in (0..rank).rev() {
            let pc = pivot_cols[r];
            let mut sum = 0u64;
            for c in (pc + 1)..ncols {
                if a[r][c] != 0 && nullvec[c] != 0 {
                    sum = add_mod(sum, mul_mod(a[r][c], nullvec[c], p), p);
                    fmuls += 1;
                }
            }
            nullvec[pc] = sub_mod(0, sum, p);
        }
    }

    let verified = mat.verify_nullvec(&nullvec);
    DenseGeResult {
        nullvec,
        verified,
        rank,
        fmuls,
        invs,
        ram_bytes,
    }
}

/// Construct a random singular B x B sparse matrix with exact row weight `w` and planted rank-(B-1)
/// nullvector `k_true` (all coordinates nonzero mod p).
pub fn generate_sparse_singular_system(
    b: usize,
    weight: usize,
    modulus: u64,
    rng: &mut SplitMix64,
) -> (SparseCsr, Vec<u64>) {
    assert!(weight >= 2 && weight <= b);
    let k_true: Vec<u64> = (0..b).map(|_| rng.range_u64(1, modulus)).collect();
    // Random column permutation so structure is unstructured (like real index-calculus matrices)
    let mut perm: Vec<usize> = (0..b).collect();
    for i in (1..b).rev() {
        let j = (rng.next_u64() as usize) % (i + 1);
        perm.swap(i, j);
    }
    let mut rows = Vec::with_capacity(b);

    for r in 0..b {
        // Anchor two permuted columns so every column is connected without banded diagonal bias
        let mut cols: Vec<usize> = Vec::with_capacity(weight);
        cols.push(perm[r]);
        let next_c = perm[(r + 1) % b];
        if !cols.contains(&next_c) {
            cols.push(next_c);
        }
        while cols.len() < weight {
            let c = (rng.next_u64() as usize) % b;
            if !cols.contains(&c) {
                cols.push(c);
            }
        }
        cols.sort_unstable();

        let mut row = Vec::with_capacity(weight);
        let mut partial = 0u64;
        for &c in &cols[..weight - 1] {
            let coeff = rng.range_u64(1, modulus);
            partial = add_mod(partial, mul_mod(coeff, k_true[c], modulus), modulus);
            row.push((c, coeff));
        }
        let last_c = cols[weight - 1];
        // Ensure last coeff is nonzero; if partial == 0, bump first coeff by 1
        if partial == 0 {
            let c0 = row[0].0;
            row[0].1 = add_mod(row[0].1, 1, modulus);
            if row[0].1 == 0 {
                row[0].1 = 1;
            }
            partial = add_mod(partial, k_true[c0], modulus);
        }
        let inv_kl = inv_mod(k_true[last_c], modulus).expect("nonzero k_true");
        let last_coeff = mul_mod(sub_mod(0, partial, modulus), inv_kl, modulus);
        row.push((last_c, last_coeff));
        rows.push(row);
    }

    (SparseCsr::from_rows(b, b, modulus, &rows), k_true)
}

pub fn random_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = (rng.range_u64(lo, hi) | 1) | lo;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn random_safe_prime_for_q_bits(q_bits: u32, rng: &mut SplitMix64) -> (u64, u64) {
    let lo = 1u64 << (q_bits - 1);
    let hi = 1u64 << q_bits;
    loop {
        let q = (rng.range_u64(lo, hi) | 1) | lo;
        let p = 2 * q + 1;
        if is_prime_u64(q) && is_prime_u64(p) {
            return (p, q);
        }
    }
}

// ============================================================================
// Panel 2: Live Sub-Rho F_p^* Index Calculus Powered by Sparse Wiedemann
// ============================================================================

pub fn small_primes(count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut cand = 2u64;
    while out.len() < count {
        if is_prime_u64(cand) {
            out.push(cand);
        }
        cand += 1;
    }
    out
}

/// Half-GCD rational reconstruction: given z in [1, p-1], find (u, v) with
/// z * v == +/- u mod p and 1 <= u, v <= isqrt(p).
pub fn rational_reconstruct(z: u64, p: u64, gcd_steps: &mut u64) -> Option<(u64, u64)> {
    let bound = isqrt_u64(p);
    let mut r0: i128 = p as i128;
    let mut r1: i128 = (z % p) as i128;
    let mut t0: i128 = 0;
    let mut t1: i128 = 1;

    while r1 > bound as i128 {
        let q = r0 / r1;
        *gcd_steps += 1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
    }
    let u = r1.unsigned_abs() as u64;
    let v = t1.unsigned_abs() as u64;
    if u == 0 || v == 0 || u > bound || v > bound {
        return None;
    }
    Some((u, v))
}

pub fn factor_over_fb(mut x: u64, fb: &[u64], div_ops: &mut u64) -> Option<Vec<i64>> {
    let mut exps = vec![0i64; fb.len()];
    for (i, &pr) in fb.iter().enumerate() {
        *div_ops += 1;
        while x.is_multiple_of(pr) {
            x /= pr;
            exps[i] += 1;
            *div_ops += 1;
        }
        if x == 1 {
            return Some(exps);
        }
    }
    if x == 1 {
        Some(exps)
    } else {
        None
    }
}

#[derive(Clone, Debug)]
pub struct FpStarIcResult {
    pub p: u64,
    pub q: u64,
    pub q_bits: u32,
    pub fb_size: usize,
    pub k_true: u64,
    pub k_rec: u64,
    pub verified: bool,
    pub rel_trials: u64,
    pub rel_mulmods: u64,
    pub rel_gcd_steps: u64,
    pub rel_div_ops: u64,
    pub descent_trials: u64,
    pub wiedemann_fmuls: u64,
    pub wiedemann_ram_bytes: usize,
    pub ic_total_mod_ops: u64,
    pub ic_total_all_ops: u64,
    pub rho_mean_ops: f64,
    pub rho_verified: usize,
    pub rho_targets: usize,
}

/// W=16 Brent Pollard rho in the order-q quadratic-residue subgroup of F_p^*.
pub fn fp_star_pollard_rho_w16(
    p: u64,
    q: u64,
    g: u64,
    h: u64,
    rng: &mut SplitMix64,
    max_steps: u64,
) -> Option<(u64, u64)> {
    const W: usize = 16;
    let mut total_ops = 0u64;

    for _restart in 0..8 {
        let mut u_step = [0u64; W];
        let mut v_step = [0u64; W];
        let mut m_step = [0u64; W];
        for i in 0..W {
            u_step[i] = rng.range_u64(1, q);
            v_step[i] = rng.range_u64(1, q);
            m_step[i] = mul_mod(pow_mod(g, u_step[i], p), pow_mod(h, v_step[i], p), p);
        }

        let step_fn = |x: u64, a: u64, b: u64| -> (u64, u64, u64) {
            let idx = ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize) & (W - 1);
            (
                mul_mod(x, m_step[idx], p),
                add_mod(a, u_step[idx], q),
                add_mod(b, v_step[idx], q),
            )
        };

        let a0 = rng.range_u64(1, q);
        let b0 = rng.range_u64(1, q);
        let x0 = mul_mod(pow_mod(g, a0, p), pow_mod(h, b0, p), p);

        let (mut tx, mut ta, mut tb) = (x0, a0, b0);
        let (mut hx, mut ha, mut hb) = step_fn(x0, a0, b0);
        total_ops += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut steps = 0u64;

        while steps < max_steps {
            if tx == hx {
                let db = sub_mod(tb, hb, q);
                if db != 0 {
                    let da = sub_mod(ha, ta, q);
                    let k = mul_mod(da, inv_mod(db, q)?, q);
                    if pow_mod(g, k, p) == h {
                        return Some((k, total_ops));
                    }
                }
                break;
            }
            if power == lam {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hx, ha, hb);
            hx = next.0;
            ha = next.1;
            hb = next.2;
            lam += 1;
            steps += 1;
            total_ops += 1;
        }
    }
    None
}

#[derive(Clone, Copy, Debug)]
pub struct FpStarGroupParams {
    pub p: u64,
    pub q: u64,
    pub q_bits: u32,
    pub fb_size: usize,
    pub rho_targets: usize,
    pub max_retries: usize,
}

/// Live end-to-end F_p^* index calculus powered by live Sparse Wiedemann.
pub fn solve_fp_star_ic_wiedemann(
    params: FpStarGroupParams,
    rng_target: &mut SplitMix64,
    rng_rho: &mut SplitMix64,
) -> FpStarIcResult {
    let FpStarGroupParams {
        p,
        q,
        q_bits,
        fb_size,
        rho_targets,
        max_retries,
    } = params;
    // Generator g of order-q QR subgroup: choose a quadratic residue outside small primes
    let mut g = 0u64;
    for r in 37..p {
        let cand = mul_mod(r, r, p);
        if cand != 1 {
            g = cand;
            break;
        }
    }
    assert_eq!(pow_mod(g, q, p), 1);

    let fb = small_primes(fb_size);
    let k_true = rng_target.range_u64(2, q - 1);
    let h = pow_mod(g, k_true, p);

    // Harvest sparse homogeneous relations in columns [0 = g, 1..=B = p_1^2..p_B^2]
    // Each smooth g^r == +/- u/v mod p gives g^{2r} == prod p_i^{2(a_i - b_i)} mod p
    // => (-2r)*1 + sum (a_i - b_i) * L_i == 0 mod q, where L_i = log_g(p_i^2).
    let dim = fb_size + 1;
    let mut rel_rows: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut seen_r: HashSet<u64> = HashSet::new();
    let mut rel_trials = 0u64;
    let mut rel_mulmods = 0u64;
    let mut rel_gcd_steps = 0u64;
    let mut rel_div_ops = 0u64;

    // Random-stride multiplicative walk z -> z * g^stride mod p:
    // ONLY 1 mulmod per candidate AND zero correlation between consecutive residues!
    let stride = rng_target.range_u64(q / 5, (4 * q) / 5);
    let g_stride = pow_mod(g, stride, p);
    let mut r_cur = rng_target.range_u64(2, q - 1);
    let mut z_cur = pow_mod(g, r_cur, p);
    rel_mulmods += 2 * (q_bits as u64);

    let target_rels = dim + 6;
    let mut covered_cnt = vec![0usize; fb_size];
    let mut seen_vecs: HashSet<Vec<i64>> = HashSet::new();

    while rel_rows.len() < target_rels || covered_cnt.iter().any(|&c| c < 2) {
        rel_trials += 1;
        if let Some((u, v)) = rational_reconstruct(z_cur, p, &mut rel_gcd_steps) {
            if let Some(eu) = factor_over_fb(u, &fb, &mut rel_div_ops) {
                if let Some(ev) = factor_over_fb(v, &fb, &mut rel_div_ops) {
                    if !seen_r.contains(&r_cur) {
                        let diff_vec: Vec<i64> = (0..fb_size).map(|i| eu[i] - ev[i]).collect();
                        let neg_vec: Vec<i64> = diff_vec.iter().map(|&d| -d).collect();
                        let has_fb = diff_vec.iter().any(|&d| d != 0);
                        if has_fb && !seen_vecs.contains(&diff_vec) && !seen_vecs.contains(&neg_vec)
                        {
                            seen_r.insert(r_cur);
                            seen_vecs.insert(diff_vec.clone());
                            let mut row: Vec<(usize, u64)> = Vec::new();
                            let g_coeff = sub_mod(0, add_mod(r_cur, r_cur, q), q);
                            if g_coeff != 0 {
                                row.push((0, g_coeff));
                            }
                            for (i, &diff) in diff_vec.iter().enumerate() {
                                if diff != 0 {
                                    covered_cnt[i] += 1;
                                    let cmod = if diff > 0 {
                                        (diff as u64) % q
                                    } else {
                                        sub_mod(0, ((-diff) as u64) % q, q)
                                    };
                                    row.push((i + 1, cmod));
                                }
                            }
                            if !row.is_empty() {
                                rel_rows.push(row);
                            }
                        }
                    }
                }
            }
        }
        r_cur = add_mod(r_cur, stride, q);
        if r_cur == 0 {
            r_cur = stride;
            z_cur = g_stride;
        } else {
            z_cur = mul_mod(z_cur, g_stride, p);
        }
        rel_mulmods += 1;
        if rel_trials > 500_000 {
            break;
        }
    }

    // Build a dim x dim sparse matrix covering all fb primes with greedy triangular preference
    // (prefer rows whose largest prime column is `col`, making the dim-1 rows upper-triangular!).
    let mut wiedemann_fmuls = 0u64;
    let mut wiedemann_ram_bytes = 0usize;
    let mut fb_logs = vec![0u64; fb_size];
    let mut la_ok = false;

    let mut chosen_idx: Vec<usize> = Vec::with_capacity(dim);
    for col in (1..dim).rev() {
        let best = rel_rows
            .iter()
            .enumerate()
            .find(|&(idx, r)| {
                !chosen_idx.contains(&idx)
                    && r.iter().any(|&(c, _)| c == col)
                    && r.iter().all(|&(c, _)| c <= col)
            })
            .or_else(|| {
                rel_rows.iter().enumerate().find(|&(idx, r)| {
                    !chosen_idx.contains(&idx) && r.iter().any(|&(c, _)| c == col)
                })
            });
        if let Some((ri, _)) = best {
            chosen_idx.push(ri);
        }
    }
    for idx in 0..rel_rows.len() {
        if chosen_idx.len() >= dim {
            break;
        }
        if !chosen_idx.contains(&idx) {
            chosen_idx.push(idx);
        }
    }
    let chosen_rows: Vec<Vec<(usize, u64)>> = chosen_idx
        .iter()
        .map(|&idx| rel_rows[idx].clone())
        .collect();

    // Fold all remaining extra relations sparsely into the dim square rows via random scalar
    // combinations (sparse left-preconditioner S * M), keeping O(w) sparsity while guaranteeing
    // full rank dim - 1 with probability 1 - O(1/q)!
    let mut sq_rows = chosen_rows;
    let extra_indices: Vec<usize> = (0..rel_rows.len())
        .filter(|idx| !chosen_idx.contains(idx))
        .collect();
    for (e_pos, &e_idx) in extra_indices.iter().enumerate() {
        let target_r = e_pos % dim;
        let scale = rng_target.range_u64(1, q);
        for &(col, val) in &rel_rows[e_idx] {
            let scaled = mul_mod(scale, val, q);
            if let Some(slot) = sq_rows[target_r].iter_mut().find(|(c, _)| *c == col) {
                slot.1 = add_mod(slot.1, scaled, q);
            } else {
                sq_rows[target_r].push((col, scaled));
            }
        }
        sq_rows[target_r].retain(|&(_, v)| v != 0);
    }

    if sq_rows.len() >= dim {
        let csr = SparseCsr::from_rows(dim, dim, q, &sq_rows[..dim]);
        let wres = wiedemann_nullspace(&csr, rng_target, max_retries);
        wiedemann_fmuls += wres.fmuls;
        wiedemann_ram_bytes = wres.ram_bytes;
        if wres.verified && wres.nullvec[0] != 0 {
            let inv0 = inv_mod(wres.nullvec[0], q).unwrap();
            let mut cand_logs = vec![0u64; fb_size];
            let mut all_ok = true;
            for i in 0..fb_size {
                let li = mul_mod(wres.nullvec[i + 1], inv0, q);
                let pi_sq = mul_mod(fb[i], fb[i], p);
                if pow_mod(g, li, p) != pi_sq {
                    all_ok = false;
                    break;
                }
                cand_logs[i] = li;
            }
            if all_ok {
                fb_logs = cand_logs;
                la_ok = true;
            }
        }
    }

    if !la_ok && rel_rows.len() >= dim {
        let rect_csr = SparseCsr::from_rows(rel_rows.len(), dim, q, &rel_rows);
        let wres = wiedemann_nullspace_rect(&rect_csr, rng_target, max_retries);
        wiedemann_fmuls += wres.fmuls;
        wiedemann_ram_bytes = wres.ram_bytes;
        if wres.verified && wres.nullvec[0] != 0 {
            let inv0 = inv_mod(wres.nullvec[0], q).unwrap();
            let mut cand_logs = vec![0u64; fb_size];
            let mut all_ok = true;
            for i in 0..fb_size {
                let li = mul_mod(wres.nullvec[i + 1], inv0, q);
                let pi_sq = mul_mod(fb[i], fb[i], p);
                if pow_mod(g, li, p) != pi_sq {
                    all_ok = false;
                    break;
                }
                cand_logs[i] = li;
            }
            if all_ok {
                fb_logs = cand_logs;
                la_ok = true;
            }
        }
    }

    // Target descent: h * g^s == +/- u/v mod p => h^2 * g^{2s} == prod p_i^{2(a_i - b_i)}
    let mut descent_trials = 0u64;
    let mut s_cur = rng_target.range_u64(1, q - 1);
    let mut hz_cur = mul_mod(h, pow_mod(g, s_cur, p), p);
    rel_mulmods += q_bits as u64;
    let mut k_rec = 0u64;
    let mut verified = false;

    if la_ok {
        let inv2 = inv_mod(2, q).unwrap();
        while descent_trials < 200_000 {
            descent_trials += 1;
            if let Some((u, v)) = rational_reconstruct(hz_cur, p, &mut rel_gcd_steps) {
                if let Some(eu) = factor_over_fb(u, &fb, &mut rel_div_ops) {
                    if let Some(ev) = factor_over_fb(v, &fb, &mut rel_div_ops) {
                        let mut sum_logs = 0u64;
                        for i in 0..fb_size {
                            let diff = eu[i] - ev[i];
                            if diff > 0 {
                                sum_logs = add_mod(
                                    sum_logs,
                                    mul_mod((diff as u64) % q, fb_logs[i], q),
                                    q,
                                );
                            } else if diff < 0 {
                                sum_logs = sub_mod(
                                    sum_logs,
                                    mul_mod(((-diff) as u64) % q, fb_logs[i], q),
                                    q,
                                );
                            }
                        }
                        let rhs = sub_mod(sum_logs, add_mod(s_cur, s_cur, q), q);
                        let cand_k = mul_mod(rhs, inv2, q);
                        if pow_mod(g, cand_k, p) == h {
                            k_rec = cand_k;
                            verified = true;
                            break;
                        }
                    }
                }
            }
            s_cur = add_mod(s_cur, stride, q);
            hz_cur = mul_mod(hz_cur, g_stride, p);
            rel_mulmods += 1;
        }
    }

    // Matched W=16 Pollard rho in F_p^*
    let max_rho_steps = (isqrt_u64(q).max(16)) * 60;
    let mut rho_ops_sum = 0u64;
    let mut rho_verified = 0usize;
    for t_idx in 0..rho_targets {
        let tk = if t_idx == 0 {
            k_true
        } else {
            rng_rho.range_u64(2, q - 1)
        };
        let th = pow_mod(g, tk, p);
        if let Some((rk, rops)) = fp_star_pollard_rho_w16(p, q, g, th, rng_rho, max_rho_steps) {
            if rk == tk && pow_mod(g, rk, p) == th {
                rho_verified += 1;
                rho_ops_sum += rops;
            }
        }
    }

    let ic_total_mod_ops = rel_mulmods + wiedemann_fmuls;
    let ic_total_all_ops = rel_mulmods + rel_gcd_steps + rel_div_ops + wiedemann_fmuls;
    let rho_mean_ops = if rho_verified > 0 {
        rho_ops_sum as f64 / rho_verified as f64
    } else {
        0.0
    };

    FpStarIcResult {
        p,
        q,
        q_bits,
        fb_size,
        k_true,
        k_rec,
        verified,
        rel_trials,
        rel_mulmods,
        rel_gcd_steps,
        rel_div_ops,
        descent_trials,
        wiedemann_fmuls,
        wiedemann_ram_bytes,
        ic_total_mod_ops,
        ic_total_all_ops,
        rho_mean_ops,
        rho_verified,
        rho_targets,
    }
}

// ============================================================================
// Prime-Order Elliptic Curves E(F_p): Arithmetic, Curve Gen, MITM, Rho
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct EcPoint {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl EcPoint {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };

    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: EcPoint,
}

impl EcCurve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mul_mod(pt.y, pt.y, self.p);
        let x2 = mul_mod(pt.x, pt.x, self.p);
        let x3 = mul_mod(x2, pt.x, self.p);
        let ax = mul_mod(self.a, pt.x, self.p);
        let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            EcPoint::new(pt.x, self.p - pt.y)
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if add_mod(p1.y, p2.y, self.p) == 0 {
                return EcPoint::INF;
            }
            let num = add_mod(
                mul_mod(3, mul_mod(p1.x, p1.x, self.p), self.p),
                self.a,
                self.p,
            );
            let den = add_mod(p1.y, p1.y, self.p);
            let inv_den = inv_mod(den, self.p).expect("prime p");
            let lam = mul_mod(num, inv_den, self.p);
            let x3 = sub_mod(
                sub_mod(mul_mod(lam, lam, self.p), p1.x, self.p),
                p2.x,
                self.p,
            );
            let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, self.p), self.p), p1.y, self.p);
            EcPoint::new(x3, y3)
        } else {
            let num = sub_mod(p2.y, p1.y, self.p);
            let den = sub_mod(p2.x, p1.x, self.p);
            let inv_den = inv_mod(den, self.p).expect("prime p");
            let lam = mul_mod(num, inv_den, self.p);
            let x3 = sub_mod(
                sub_mod(mul_mod(lam, lam, self.p), p1.x, self.p),
                p2.x,
                self.p,
            );
            let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, self.p), self.p), p1.y, self.p);
            EcPoint::new(x3, y3)
        }
    }

    pub fn sub(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, mut k: u64, mut pt: EcPoint) -> EcPoint {
        let mut res = EcPoint::INF;
        while k > 0 {
            if (k & 1) == 1 {
                res = self.add(res, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        res
    }

    pub fn signed_mul(&self, c: i64, pt: EcPoint) -> EcPoint {
        if c >= 0 {
            self.mul(c as u64, pt)
        } else {
            self.neg(self.mul((-c) as u64, pt))
        }
    }
}

/// Fast exact Hasse-interval order check via BSGS on a single point P.
/// If P has prime order N in the Hasse interval and 2*N > p + 1 + 2*sqrt(p), then #E(F_p) == N is guaranteed.
pub fn find_prime_order_on_curve(p: u64, a: u64, b: u64, g: EcPoint) -> Option<u64> {
    let tmp = EcCurve { p, a, b, n: 0, g };
    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = (isqrt_u64(width) + 1) as usize;

    let mut baby: HashMap<u64, Vec<(u64, usize)>> = HashMap::with_capacity(m + 1);
    let mut cur = EcPoint::INF;
    for j in 0..m {
        if cur.inf {
            baby.entry(u64::MAX).or_default().push((0, j));
        } else {
            baby.entry(cur.x).or_default().push((cur.y, j));
        }
        cur = tmp.add(cur, g);
    }

    let step = tmp.mul(m as u64, g);
    let neg_step = tmp.neg(step);
    let mut giant = tmp.mul(lo, g);

    let mut found_order: Option<u64> = None;
    let max_i = (width / (m as u64)) + 2;
    for i in 0..=max_i {
        let target = tmp.neg(giant);
        let key = if target.inf { u64::MAX } else { target.x };
        if let Some(entries) = baby.get(&key) {
            for &(by, j) in entries {
                let matched = if target.inf {
                    key == u64::MAX
                } else {
                    by == target.y
                };
                if matched {
                    let cand = lo + i * (m as u64) + (j as u64);
                    if cand >= lo
                        && cand <= hi
                        && tmp.mul(cand, g).inf
                        && (found_order.is_none() || cand < found_order.unwrap())
                    {
                        found_order = Some(cand);
                    }
                }
            }
        }
        giant = tmp.add(giant, step);
        let _ = neg_step;
    }

    let ord = found_order?;
    if is_prime_u64(ord) && 2 * ord > hi {
        Some(ord)
    } else {
        None
    }
}

pub fn exact_curve_order_small(p: u64, a: u64, b: u64) -> u64 {
    let mut order = 1i64; // point at infinity
    for x in 0..p {
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if rhs == 0 {
            order += 1;
        } else if pow_mod(rhs, (p - 1) / 2, p) == 1 {
            order += 2;
        }
    }
    order as u64
}

pub fn find_curve_point(p: u64, a: u64, b: u64, start_x: u64) -> Option<EcPoint> {
    for offset in 0..p {
        let x = (start_x + offset) % p;
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_prime(rhs, p) {
            if y != 0 {
                return Some(EcPoint::new(x, y));
            }
        }
    }
    None
}

pub fn generate_prime_order_curve_bits(bits: u32, rng: &mut SplitMix64) -> EcCurve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let p = random_prime_of_bits(bits, rng);
        for _ in 0..64 {
            let a = rng.range_u64(1, p);
            let b = rng.range_u64(1, p);
            let disc = add_mod(
                mul_mod(4, mul_mod(mul_mod(a, a, p), a, p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let Some(g) = find_curve_point(p, a, b, rng.range_u64(0, p)) else {
                continue;
            };
            if let Some(n) = find_prime_order_on_curve(p, a, b, g) {
                if n != p && n >= lo && n < hi {
                    return EcCurve { p, a, b, n, g };
                }
            }
        }
    }
}

pub fn generate_small_prime_order_curves(
    p_min: u64,
    p_max: u64,
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<EcCurve> {
    let primes: Vec<u64> = (p_min..=p_max).filter(|&x| is_prime_u64(x)).collect();
    let mut curves = Vec::with_capacity(count);
    let mut used_p = HashSet::new();
    let step = (primes.len() / count).max(1);

    for idx in 0..count {
        let mut p_idx = (idx * step) % primes.len();
        loop {
            let p = primes[p_idx];
            p_idx = (p_idx + 1) % primes.len();
            if used_p.contains(&p) {
                continue;
            }
            let mut found = None;
            for _ in 0..200 {
                let a = rng.range_u64(1, p);
                let b = rng.range_u64(1, p);
                let disc = add_mod(
                    mul_mod(4, mul_mod(mul_mod(a, a, p), a, p), p),
                    mul_mod(27, mul_mod(b, b, p), p),
                    p,
                );
                if disc == 0 {
                    continue;
                }
                let n = exact_curve_order_small(p, a, b);
                if n != p && is_prime_u64(n) {
                    if let Some(g) = find_curve_point(p, a, b, rng.range_u64(0, p)) {
                        let c = EcCurve { p, a, b, n, g };
                        if c.mul(n, g).inf {
                            found = Some(c);
                            break;
                        }
                    }
                }
            }
            if let Some(c) = found {
                used_p.insert(p);
                curves.push(c);
                break;
            }
        }
    }
    curves
}

/// Collect `count` distinct non-opposite affine points with smallest x-coordinates (excluding `exclude`).
pub fn build_ec_factor_base(
    curve: &EcCurve,
    count: usize,
    exclude_x: Option<u64>,
) -> Vec<EcPoint> {
    let mut fb = Vec::with_capacity(count);
    for x in 0..curve.p {
        if exclude_x == Some(x) {
            continue;
        }
        let rhs = add_mod(
            add_mod(
                mul_mod(mul_mod(x, x, curve.p), x, curve.p),
                mul_mod(curve.a, x, curve.p),
                curve.p,
            ),
            curve.b,
            curve.p,
        );
        if let Some(y) = sqrt_mod_prime(rhs, curve.p) {
            if y != 0 {
                let can_y = y.min(curve.p - y);
                fb.push(EcPoint::new(x, can_y));
                if fb.len() == count {
                    break;
                }
            }
        }
    }
    fb
}

#[derive(Clone, Copy, Debug)]
pub struct PairEntry {
    pub pt: EcPoint,
    pub i: usize,
    pub j: usize,
    pub sign_j: i8, // +1 for P_i + P_j, -1 for P_i - P_j
}

/// Build the full signed pair table T = { P_i + P_j (i <= j), P_i - P_j (i < j) } of exact size B^2.
pub fn build_signed_pair_table(
    curve: &EcCurve,
    fb: &[EcPoint],
) -> (Vec<PairEntry>, HashMap<u64, Vec<usize>>, u64) {
    let b = fb.len();
    let mut entries = Vec::with_capacity(b * b);
    let mut index: HashMap<u64, Vec<usize>> = HashMap::with_capacity(b * b);
    let mut ec_ops = 0u64;

    for i in 0..b {
        for j in i..b {
            let sum_pt = curve.add(fb[i], fb[j]);
            ec_ops += 1;
            if !sum_pt.inf {
                let eid = entries.len();
                entries.push(PairEntry {
                    pt: sum_pt,
                    i,
                    j,
                    sign_j: 1,
                });
                index.entry(sum_pt.x).or_default().push(eid);
            }
            if i < j {
                let diff_pt = curve.sub(fb[i], fb[j]);
                ec_ops += 1;
                if !diff_pt.inf {
                    let eid = entries.len();
                    entries.push(PairEntry {
                        pt: diff_pt,
                        i,
                        j,
                        sign_j: -1,
                    });
                    index.entry(diff_pt.x).or_default().push(eid);
                }
            }
        }
    }

    (entries, index, ec_ops)
}

#[derive(Clone, Debug)]
pub struct ColdRelationStats {
    pub fb_size: usize,
    pub target_rels: usize,
    pub found_rels: usize,
    pub verified_rels: usize,
    pub table_build_ops: u64,
    pub probe_ops: u64,
    pub total_ec_ops: u64,
    pub total_fmuls_equiv: u64,
    pub table_ram_bytes: usize,
}

/// Live cold m=3 relation finding: P_i +/- P_j = +/- Q_t using B^2 signed pair table.
pub fn harvest_cold_m3_relations(
    curve: &EcCurve,
    fb_size: usize,
    q_pt: EcPoint,
    rng: &mut SplitMix64,
) -> ColdRelationStats {
    let fb = build_ec_factor_base(curve, fb_size, None);
    let (entries, index, build_ops) = build_signed_pair_table(curve, &fb);
    let table_ram_bytes =
        entries.len() * std::mem::size_of::<PairEntry>() + index.len() * 32;

    let target_rels = fb_size;
    let mut found_rels = 0usize;
    let mut verified_rels = 0usize;
    let mut probe_ops = 0u64;
    let mut seen_x = HashSet::new();

    let mut a = rng.range_u64(1, curve.n);
    let b_sc = rng.range_u64(1, curve.n);
    let mut qt = curve.add(curve.mul(a, curve.g), curve.mul(b_sc, q_pt));

    while found_rels < target_rels {
        probe_ops += 1;
        if !qt.inf && !seen_x.contains(&qt.x) {
            if let Some(eids) = index.get(&qt.x) {
                let pe = entries[eids[0]];
                let lhs = if pe.sign_j > 0 {
                    curve.add(fb[pe.i], fb[pe.j])
                } else {
                    curve.sub(fb[pe.i], fb[pe.j])
                };
                if lhs.x == qt.x && (lhs.y == qt.y || add_mod(lhs.y, qt.y, curve.p) == 0) {
                    verified_rels += 1;
                    found_rels += 1;
                    seen_x.insert(qt.x);
                }
            }
        }
        a = add_mod(a, 1, curve.n);
        qt = curve.add(qt, curve.g);
        if probe_ops > 2_000_000 {
            break;
        }
    }

    let total_ec_ops = build_ops + probe_ops;
    ColdRelationStats {
        fb_size,
        target_rels,
        found_rels,
        verified_rels,
        table_build_ops: build_ops,
        probe_ops,
        total_ec_ops,
        total_fmuls_equiv: total_ec_ops * EC_ADD_FMULS,
        table_ram_bytes,
    }
}

/// Live cold m=4 2+2 MITM relation finding: (P_i +/- P_j) + (P_u +/- P_v) = +/- Q_t
/// using shared B^2 signed pair table T. Verifies exact L1-weight-4 curve sum on every hit.
pub fn harvest_cold_m4_mitm_relations(
    curve: &EcCurve,
    fb_size: usize,
    q_pt: EcPoint,
    rng: &mut SplitMix64,
) -> ColdRelationStats {
    let fb = build_ec_factor_base(curve, fb_size, None);
    let (entries, index, build_ops) = build_signed_pair_table(curve, &fb);
    let table_ram_bytes =
        entries.len() * std::mem::size_of::<PairEntry>() + index.len() * 32;

    let target_rels = fb_size;
    let mut found_rels = 0usize;
    let mut verified_rels = 0usize;
    let mut probe_ops = 0u64;
    let mut seen_qt = HashSet::new();

    let mut a = rng.range_u64(1, curve.n);
    let b_sc = rng.range_u64(1, curve.n);
    let mut qt = curve.add(curve.mul(a, curve.g), curve.mul(b_sc, q_pt));

    'outer: while found_rels < target_rels {
        if !qt.inf && !seen_qt.contains(&qt.x) {
            for pe1 in &entries {
                probe_ops += 1;
                let rem = curve.sub(qt, pe1.pt);
                if rem.inf {
                    continue;
                }
                if let Some(eids) = index.get(&rem.x) {
                    for &eid2 in eids {
                        let pe2 = entries[eid2];
                        let s2: i8 = if pe2.pt.y == rem.y { 1 } else { -1 };
                        // Accumulate signed coefficients and require exact L1 weight == 4 (no cancellation)
                        let mut coeffs: Vec<(usize, i8)> = Vec::with_capacity(4);
                        let add_term = |vec: &mut Vec<(usize, i8)>, idx: usize, s: i8| {
                            if let Some(slot) = vec.iter_mut().find(|(k, _)| *k == idx) {
                                slot.1 += s;
                            } else {
                                vec.push((idx, s));
                            }
                        };
                        add_term(&mut coeffs, pe1.i, 1);
                        add_term(&mut coeffs, pe1.j, pe1.sign_j);
                        add_term(&mut coeffs, pe2.i, s2);
                        add_term(&mut coeffs, pe2.j, s2 * pe2.sign_j);
                        let l1_weight: i32 = coeffs.iter().map(|&(_, c)| (c as i32).abs()).sum();
                        if l1_weight == 4 {
                            // Verify exact affine sum on curve
                            let mut check = EcPoint::INF;
                            for &(idx, c) in &coeffs {
                                if c != 0 {
                                    check = curve.add(check, curve.signed_mul(c as i64, fb[idx]));
                                }
                            }
                            if check == qt {
                                verified_rels += 1;
                                found_rels += 1;
                                seen_qt.insert(qt.x);
                                break;
                            }
                        }
                    }
                    if seen_qt.contains(&qt.x) {
                        break;
                    }
                }
                if probe_ops > 2_000_000 {
                    break 'outer;
                }
            }
        }
        a = add_mod(a, 1, curve.n);
        qt = curve.add(qt, curve.g);
    }

    let total_ec_ops = build_ops + probe_ops;
    ColdRelationStats {
        fb_size,
        target_rels,
        found_rels,
        verified_rels,
        table_build_ops: build_ops,
        probe_ops,
        total_ec_ops,
        total_fmuls_equiv: total_ec_ops * EC_ADD_FMULS,
        table_ram_bytes,
    }
}

/// W=16 negation-folded Brent Pollard rho on prime-order E(F_p) with O(1) RAM.
pub fn ec_pollard_rho_neg_w16(
    curve: &EcCurve,
    q_pt: EcPoint,
    rng: &mut SplitMix64,
    max_steps: u64,
) -> Option<(u64, u64, usize)> {
    const W: usize = 16;
    let mut total_ops = 0u64;
    let n = curve.n;
    let half_p = curve.p / 2;

    let canonicalize = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64) {
        if pt.inf || pt.y <= half_p {
            (pt, a, b)
        } else {
            (
                EcPoint::new(pt.x, curve.p - pt.y),
                sub_mod(0, a, n),
                sub_mod(0, b, n),
            )
        }
    };

    for restart in 0..16 {
        let mut u_step = [0u64; W];
        let mut v_step = [0u64; W];
        let mut r_step = [EcPoint::INF; W];
        for i in 0..W {
            u_step[i] = rng.range_u64(1, n);
            v_step[i] = rng.range_u64(1, n);
            r_step[i] = curve.add(
                curve.mul(u_step[i], curve.g),
                curve.mul(v_step[i], q_pt),
            );
        }

        let hash_idx = |pt: EcPoint| -> usize {
            let h = if pt.inf { 0 } else { pt.x };
            ((h.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize) & (W - 1)
        };

        // Deterministic 2-cycle-free negation walk on E/{+/-1}:
        // if canonical(P + R_j) flips sign AND hashes back to the same index j, advance j -> (j+1)%W.
        let step_fn = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64) {
            let mut idx = hash_idx(pt);
            for _ in 0..W {
                let raw_np = curve.add(pt, r_step[idx]);
                let flipped = !raw_np.inf && raw_np.y > half_p;
                let na = add_mod(a, u_step[idx], n);
                let nb = add_mod(b, v_step[idx], n);
                let (cp, ca, cb) = canonicalize(raw_np, na, nb);
                if !(flipped && hash_idx(cp) == idx) {
                    return (cp, ca, cb);
                }
                idx = (idx + 1) & (W - 1);
            }
            let np = curve.add(pt, r_step[idx]);
            canonicalize(np, add_mod(a, u_step[idx], n), add_mod(b, v_step[idx], n))
        };

        let a0 = rng.range_u64(1, n);
        let b0 = rng.range_u64(1, n);
        let p0 = curve.add(curve.mul(a0, curve.g), curve.mul(b0, q_pt));
        let (mut tp, mut ta, mut tb) = canonicalize(p0, a0, b0);
        let (mut hp, mut ha, mut hb) = step_fn(tp, ta, tb);
        total_ops += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut steps = 0u64;

        while steps < max_steps {
            if tp == hp {
                let db = sub_mod(tb, hb, n);
                if db != 0 {
                    let da = sub_mod(ha, ta, n);
                    let k = mul_mod(da, inv_mod(db, n)?, n);
                    if curve.mul(k, curve.g) == q_pt {
                        return Some((k, total_ops, restart));
                    }
                    let k_neg = sub_mod(0, k, n);
                    if curve.mul(k_neg, curve.g) == q_pt {
                        return Some((k_neg, total_ops, restart));
                    }
                }
                break;
            }
            if power == lam {
                tp = hp;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hp, ha, hb);
            hp = next.0;
            ha = next.1;
            hb = next.2;
            lam += 1;
            steps += 1;
            total_ops += 1;
        }
    }
    None
}

// ============================================================================
// Panel 3B: Small Prime-Order E(F_p) m=3 Full-Rank Audit & Live Wiedemann Solve
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3bCurveResult {
    pub p: u64,
    pub n: u64,
    pub fb_size: usize,
    pub total_rels_collected: usize,
    pub exact_rank: usize,
    pub expected_full_rank: usize,
    pub is_full_rank: bool,
    pub wiedemann_verified: bool,
    pub all_fb_logs_verified: bool,
    pub wiedemann_fmuls: u64,
}

pub fn audit_small_ec_full_rank_m3(
    curve: &EcCurve,
    rng: &mut SplitMix64,
    max_retries: usize,
) -> Panel3bCurveResult {
    let b = icbrt_ceil_u64(curve.p).max(5);
    // Factor base columns: col 0 = G, cols 1..b-1 = P_1..P_{b-1}
    let fb_pts = build_ec_factor_base(curve, b - 1, Some(curve.g.x));
    let (entries, index, _) = build_signed_pair_table(curve, &fb_pts);

    // Cold scan Q_t = [r]G for r = 1..n-1 to harvest genuine m=3 relations +/- P_i +/- P_j - [r]G = O
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut cur = curve.g;
    for r in 1..curve.n {
        if !cur.inf {
            if let Some(eids) = index.get(&cur.x) {
                if let Some(&eid) = eids.first() {
                    let pe = entries[eid];
                    let s_all: i8 = if pe.pt.y == cur.y { 1 } else { -1 };
                    // s_all * (P_i + sign_j * P_j) = [r]G => -r * G + c_i P_i + c_j P_j = O
                    let mut row_map: Vec<(usize, i64)> = vec![(0, -(r as i64))];
                    let mut add_c = |col: usize, c: i64| {
                        if let Some(slot) = row_map.iter_mut().find(|(k, _)| *k == col) {
                            slot.1 += c;
                        } else {
                            row_map.push((col, c));
                        }
                    };
                    add_c(pe.i + 1, s_all as i64);
                    add_c(pe.j + 1, (s_all * pe.sign_j) as i64);
                    let mut row: Vec<(usize, u64)> = Vec::new();
                    for (col, coeff) in row_map {
                        if coeff != 0 {
                            let v = if coeff > 0 {
                                (coeff as u64) % curve.n
                            } else {
                                sub_mod(0, ((-coeff) as u64) % curve.n, curve.n)
                            };
                            if v != 0 {
                                row.push((col, v));
                            }
                        }
                    }
                    if row.len() >= 2 {
                        rows.push(row);
                    }
                }
            }
        }
        cur = curve.add(cur, curve.g);
    }

    let full_csr = SparseCsr::from_rows(rows.len(), b, curve.n, &rows);
    let ge_full = dense_ge_nullspace(&full_csr);
    let expected_full_rank = b - 1;
    let is_full_rank = ge_full.rank == expected_full_rank;

    // Select B-1 linearly independent rows + 1 extra real relation to form B x B sparse matrix
    // and solve LIVE with Sparse Wiedemann!
    let mut indep_rows: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut extra_row: Option<Vec<(usize, u64)>> = None;
    for row in &rows {
        let mut trial = indep_rows.clone();
        trial.push(row.clone());
        let csr_t = SparseCsr::from_rows(trial.len(), b, curve.n, &trial);
        let ge_t = dense_ge_nullspace(&csr_t);
        if ge_t.rank > indep_rows.len() {
            indep_rows.push(row.clone());
            if indep_rows.len() == expected_full_rank {
                break;
            }
        } else if extra_row.is_none() {
            extra_row = Some(row.clone());
        }
    }
    if extra_row.is_none() {
        extra_row = rows.last().cloned();
    }
    let mut sq_rows = indep_rows;
    if let Some(er) = extra_row {
        sq_rows.push(er);
    }
    while sq_rows.len() < b {
        sq_rows.push(rows[0].clone());
    }

    let sq_csr = SparseCsr::from_rows(b, b, curve.n, &sq_rows);
    let wres = wiedemann_nullspace(&sq_csr, rng, max_retries);
    let mut all_fb_logs_verified = false;
    if wres.verified && wres.nullvec[0] != 0 {
        let inv0 = inv_mod(wres.nullvec[0], curve.n).unwrap();
        all_fb_logs_verified = (0..fb_pts.len()).all(|i| {
            let li = mul_mod(wres.nullvec[i + 1], inv0, curve.n);
            curve.mul(li, curve.g) == fb_pts[i]
        });
    }

    Panel3bCurveResult {
        p: curve.p,
        n: curve.n,
        fb_size: b,
        total_rels_collected: rows.len(),
        exact_rank: ge_full.rank,
        expected_full_rank,
        is_full_rank,
        wiedemann_verified: wres.verified,
        all_fb_logs_verified,
        wiedemann_fmuls: wres.fmuls,
    }
}

// ============================================================================
// OLS Log-Log Regression Helper
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
}

pub fn ols_log2_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    OlsFit {
        slope,
        intercept,
        r2,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_wiedemann_vs_dense_ge_small() {
        let mut rng = SplitMix64::new(12345);
        let p = random_prime_of_bits(60, &mut rng);
        for &b in &[16usize, 32, 64] {
            let (csr, _k_true) = generate_sparse_singular_system(b, 4, p, &mut rng);
            let wres = wiedemann_nullspace(&csr, &mut rng, 8);
            assert!(wres.verified, "Wiedemann failed for B={b}");
            let gres = dense_ge_nullspace(&csr);
            assert!(gres.verified, "Dense GE failed for B={b}");
            assert_eq!(gres.rank, b - 1);
            assert!(wres.ram_bytes < gres.ram_bytes || b <= 32);
        }
    }

    #[test]
    fn test_fp_star_ic_wiedemann_live() {
        let mut rng_g = SplitMix64::new(777);
        let mut rng_t = SplitMix64::new(888);
        let mut rng_r = SplitMix64::new(999);
        let (p, q) = random_safe_prime_for_q_bits(16, &mut rng_g);
        let res = solve_fp_star_ic_wiedemann(
            FpStarGroupParams {
                p,
                q,
                q_bits: 16,
                fb_size: 6,
                rho_targets: 2,
                max_retries: 8,
            },
            &mut rng_t,
            &mut rng_r,
        );
        assert!(res.verified, "F_p* IC failed");
        assert_eq!(res.k_rec, res.k_true);
        assert_eq!(res.rho_verified, 2);
    }

    #[test]
    fn test_ec_curve_relations_and_rho() {
        let mut rng = SplitMix64::new(4242);
        let curve = generate_prime_order_curve_bits(12, &mut rng);
        assert!(is_prime_u64(curve.n));
        assert!(curve.mul(curve.n, curve.g).inf);
        let k = rng.range_u64(2, curve.n - 1);
        let q_pt = curve.mul(k, curve.g);
        let rho = ec_pollard_rho_neg_w16(&curve, q_pt, &mut rng, 10_000).expect("rho solve");
        assert_eq!(curve.mul(rho.0, curve.g), q_pt);

        let b3 = icbrt_ceil_u64(curve.n);
        let m3 = harvest_cold_m3_relations(&curve, b3, q_pt, &mut rng);
        assert_eq!(m3.found_rels, b3);
        assert_eq!(m3.verified_rels, b3);

        let b5 = ififth_ceil_u64(curve.n);
        let m4 = harvest_cold_m4_mitm_relations(&curve, b5, q_pt, &mut rng);
        assert_eq!(m4.found_rels, b5);
        assert_eq!(m4.verified_rels, b5);
    }

    #[test]
    fn test_small_ec_full_rank_audit() {
        let mut rng = SplitMix64::new(314159);
        let curves = generate_small_prime_order_curves(101, 251, 3, &mut rng);
        for c in &curves {
            let res = audit_small_ec_full_rank_m3(c, &mut rng, 8);
            assert!(res.is_full_rank, "expected full rank on p={}", c.p);
            assert!(res.wiedemann_verified);
            assert!(res.all_fb_logs_verified);
        }
    }
}
