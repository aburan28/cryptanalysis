#![forbid(unsafe_code)]

/// Canonical prime-field operation counter (`ops30 = muls + sqrs + 30 * invs`).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.muls + self.sqrs + 30 * self.invs
    }

    pub fn merge(&mut self, other: &OpCounter) {
        self.muls += other.muls;
        self.sqrs += other.sqrs;
        self.invs += other.invs;
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let p128 = u128::from(p);
    if s >= p128 {
        (s - p128) as u64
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
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn mul_c(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.muls += 1;
    mul_mod(a, b, p)
}

#[inline]
pub fn sqr_c(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.sqrs += 1;
    mul_mod(a, a, p)
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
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

/// Extended Euclidean modular inverse modulo prime `p`.
pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (i128::from(p), i128::from(a % p));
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
        t += i128::from(p);
    }
    Some(t as u64)
}

#[inline]
pub fn inv_c(a: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    if a == 0 {
        return None;
    }
    ops.invs += 1;
    inv_mod(a, p)
}

/// Montgomery batched inversion: replaces `k` inversions with `3(k-1)` muls + `1` inv.
/// Zero inputs receive `0` in the output slice.
pub fn batch_inv_c(vals: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    let n = vals.len();
    let mut out = vec![0u64; n];
    let mut prefix = Vec::with_capacity(n);
    let mut nz_indices = Vec::with_capacity(n);
    let mut acc = 1u64;
    for (i, &v) in vals.iter().enumerate() {
        if v != 0 {
            nz_indices.push(i);
            prefix.push(acc);
            acc = if prefix.len() == 1 {
                v
            } else {
                mul_c(acc, v, p, ops)
            };
        }
    }
    if nz_indices.is_empty() {
        return out;
    }
    let mut inv_acc = inv_c(acc, p, ops).expect("nonzero product invertible");
    for k in (0..nz_indices.len()).rev() {
        let idx = nz_indices[k];
        if k == 0 {
            out[idx] = inv_acc;
        } else {
            out[idx] = mul_c(inv_acc, prefix[k], p, ops);
            inv_acc = mul_c(inv_acc, vals[idx], p, ops);
        }
    }
    out
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &small in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'outer: for &a in &witnesses {
        if a >= n {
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

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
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

/// Compute Reduced Row Echelon Form (RREF) of `mat` (rows x cols) modulo prime `p`,
/// returning pivot column indices.
pub fn rref_mod(mat: &mut [Vec<u64>], p: u64, ops: &mut OpCounter) -> Vec<usize> {
    let nrows = mat.len();
    if nrows == 0 {
        return Vec::new();
    }
    let ncols = mat[0].len();
    let mut pivots = Vec::new();
    let mut row = 0usize;
    for col in 0..ncols {
        if row >= nrows {
            break;
        }
        let mut piv = None;
        for (r, rv) in mat.iter().enumerate().skip(row) {
            if rv[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        mat.swap(row, pr);
        let piv_val = mat[row][col];
        if piv_val != 1 {
            let inv_p = inv_c(piv_val, p, ops).expect("pivot nonzero");
            for v in &mut mat[row][col..ncols] {
                if *v != 0 {
                    *v = mul_c(*v, inv_p, p, ops);
                }
            }
        }
        let piv_row = mat[row].clone();
        for (r, rv) in mat.iter_mut().enumerate() {
            if r == row {
                continue;
            }
            let factor = rv[col];
            if factor != 0 {
                rv[col] = 0;
                for c in (col + 1)..ncols {
                    let pv = piv_row[c];
                    if pv != 0 {
                        let prod = mul_c(factor, pv, p, ops);
                        rv[c] = sub_mod(rv[c], prod, p);
                    }
                }
            }
        }
        pivots.push(col);
        row += 1;
    }
    pivots
}

/// Basis for the right nullspace `{ x : M x = 0 mod p }`.
pub fn right_nullspace_mod(mat: &[Vec<u64>], p: u64, ops: &mut OpCounter) -> Vec<Vec<u64>> {
    if mat.is_empty() {
        return Vec::new();
    }
    let ncols = mat[0].len();
    let mut work = mat.to_vec();
    let pivots = rref_mod(&mut work, p, ops);
    let mut is_pivot = vec![false; ncols];
    for &c in &pivots {
        is_pivot[c] = true;
    }
    let mut basis = Vec::new();
    for free_col in 0..ncols {
        if is_pivot[free_col] {
            continue;
        }
        let mut vec = vec![0u64; ncols];
        vec[free_col] = 1;
        for (r, &pcol) in pivots.iter().enumerate() {
            let v = work[r][free_col];
            if v != 0 {
                vec[pcol] = neg_mod(v, p);
            }
        }
        basis.push(vec);
    }
    basis
}

/// Solve an exact (possibly overdetermined) linear system `A x = b mod p`.
/// Returns `Some(x)` iff a unique solution exists.
pub fn solve_unique_mod(
    a: &[Vec<u64>],
    b: &[u64],
    p: u64,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let nrows = a.len();
    if nrows == 0 {
        return None;
    }
    let ncols = a[0].len();
    let mut aug = Vec::with_capacity(nrows);
    for r in 0..nrows {
        let mut row = Vec::with_capacity(ncols + 1);
        row.extend_from_slice(&a[r]);
        row.push(b[r]);
        aug.push(row);
    }
    let pivots = rref_mod(&mut aug, p, ops);
    if pivots.len() != ncols || *pivots.last()? == ncols {
        return None;
    }
    // Check consistency on remaining rows.
    for row in aug.iter().skip(ncols) {
        if row[ncols] != 0 {
            return None;
        }
    }
    let mut x = vec![0u64; ncols];
    for (r, &pcol) in pivots.iter().enumerate() {
        x[pcol] = aug[r][ncols];
    }
    Some(x)
}

/// Matrix rank modulo prime `p`.
pub fn rank_mod(mat: &[Vec<u64>], p: u64, ops: &mut OpCounter) -> usize {
    let mut work = mat.to_vec();
    rref_mod(&mut work, p, ops).len()
}
