//! Exact finite-field F_p arithmetic, SplitMix64 PRNG, Gaussian Det/rank/solver,
//! and Gray-code / direct Ryser Perm over F_p and F_2.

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
        debug_assert!(upper > 0);
        // Rejection sampling for exact uniformity
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpsCounter {
    pub fadd: u64,
    pub fmul: u64,
    pub finv: u64,
}

impl OpsCounter {
    pub fn ops30(&self) -> u64 {
        self.fadd + self.fmul + 30 * self.finv
    }

    pub fn total_field(&self) -> u64 {
        self.fadd + self.fmul + self.finv
    }

    pub fn merge(&mut self, other: OpsCounter) {
        self.fadd += other.fadd;
        self.fmul += other.fmul;
        self.finv += other.finv;
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let p128 = p as u128;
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
    // Extended Euclidean algorithm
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

#[inline]
pub fn c_add(a: u64, b: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    ops.fadd += 1;
    add_mod(a, b, p)
}

#[inline]
pub fn c_sub(a: u64, b: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    ops.fadd += 1;
    sub_mod(a, b, p)
}

#[inline]
pub fn c_mul(a: u64, b: u64, p: u64, ops: &mut OpsCounter) -> u64 {
    ops.fmul += 1;
    mul_mod(a, b, p)
}

#[inline]
pub fn c_inv(a: u64, p: u64, ops: &mut OpsCounter) -> Option<u64> {
    ops.finv += 1;
    inv_mod(a, p)
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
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
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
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

/// Deterministic Miller-Rabin primality test exact for all u64.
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

/// Exact Gaussian elimination Det(A) over F_p with exact operation counting.
pub fn det_gaussian_fp(mat: &[Vec<u64>], p: u64) -> (u64, OpsCounter) {
    let n = mat.len();
    let mut ops = OpsCounter::default();
    if n == 0 {
        return (1, ops);
    }
    let mut a = mat.to_vec();
    let mut sign_neg = false;
    let mut det = 1u64;

    for col in 0..n {
        let mut pivot_row = None;
        for (r, row) in a.iter().enumerate().skip(col) {
            if row[col] != 0 {
                pivot_row = Some(r);
                break;
            }
        }
        let Some(pr) = pivot_row else {
            return (0, ops);
        };
        if pr != col {
            a.swap(pr, col);
            sign_neg = !sign_neg;
        }
        let pivot = a[col][col];
        det = c_mul(det, pivot, p, &mut ops);
        if col + 1 == n {
            break;
        }
        let inv_pivot = c_inv(pivot, p, &mut ops).expect("nonzero pivot");
        for r in (col + 1)..n {
            let entry = a[r][col];
            if entry == 0 {
                continue;
            }
            let factor = c_mul(entry, inv_pivot, p, &mut ops);
            a[r][col] = 0;
            let pivot_row_slice: Vec<u64> = a[col][(col + 1)..n].to_vec();
            for (cell, &pv) in a[r][(col + 1)..n].iter_mut().zip(pivot_row_slice.iter()) {
                let prod = c_mul(factor, pv, p, &mut ops);
                *cell = c_sub(*cell, prod, p, &mut ops);
            }
        }
    }
    if sign_neg && det != 0 {
        det = p - det;
    }
    (det, ops)
}

/// Exact Gaussian elimination Det(A) over F_2 (returns 0 or 1).
pub fn det_gaussian_f2(mat: &[Vec<u8>]) -> u8 {
    let n = mat.len();
    let mut a: Vec<Vec<u8>> = mat.iter().map(|r| r.iter().map(|&v| v & 1).collect()).collect();
    for col in 0..n {
        let mut pivot = None;
        for (r, row) in a.iter().enumerate().skip(col) {
            if row[col] == 1 {
                pivot = Some(r);
                break;
            }
        }
        let Some(pr) = pivot else {
            return 0;
        };
        if pr != col {
            a.swap(pr, col);
        }
        for r in (col + 1)..n {
            if a[r][col] == 1 {
                let piv: Vec<u8> = a[col][col..n].to_vec();
                for (cell, &pv) in a[r][col..n].iter_mut().zip(piv.iter()) {
                    *cell ^= pv;
                }
            }
        }
    }
    1
}

/// Exact Gray-code Ryser permanent over F_p (O(n * 2^n)).
/// Perm(A) = (-1)^n * sum_{S != empty} (-1)^|S| * prod_{i=0..n-1} (sum_{j in S} A[i][j]).
pub fn perm_ryser_gray_fp(mat: &[Vec<u64>], p: u64) -> (u64, OpsCounter) {
    let n = mat.len();
    let mut ops = OpsCounter::default();
    if n == 0 {
        return (1, ops);
    }
    let mut row_sums = vec![0u64; n];
    let total_subsets = 1usize << n;
    let mut prev_gray = 0usize;
    let mut acc = 0u64;
    let mut parity_odd = false;

    for step in 1..total_subsets {
        let gray = step ^ (step >> 1);
        let diff = gray ^ prev_gray;
        let col = diff.trailing_zeros() as usize;
        let adding = (gray & diff) != 0;
        prev_gray = gray;
        parity_odd = !parity_odd;

        if adding {
            for i in 0..n {
                row_sums[i] = c_add(row_sums[i], mat[i][col], p, &mut ops);
            }
        } else {
            for i in 0..n {
                row_sums[i] = c_sub(row_sums[i], mat[i][col], p, &mut ops);
            }
        }

        let mut prod = row_sums[0];
        for &rs in row_sums.iter().skip(1) {
            prod = c_mul(prod, rs, p, &mut ops);
        }

        if parity_odd {
            acc = c_sub(acc, prod, p, &mut ops);
        } else {
            acc = c_add(acc, prod, p, &mut ops);
        }
    }

    if n % 2 == 1 && acc != 0 {
        acc = p - acc;
    }
    (acc, ops)
}

/// Direct (non-Gray) Ryser permanent over F_p (O(n^2 * 2^n)) for cross-checking and n<=14 comparison.
pub fn perm_ryser_direct_fp(mat: &[Vec<u64>], p: u64) -> (u64, OpsCounter) {
    let n = mat.len();
    let mut ops = OpsCounter::default();
    if n == 0 {
        return (1, ops);
    }
    let total_subsets = 1usize << n;
    let mut acc = 0u64;

    for mask in 1..total_subsets {
        let mut prod = 1u64;
        for (i, row) in mat.iter().enumerate() {
            let mut s = 0u64;
            for (j, &val) in row.iter().enumerate() {
                if ((mask >> j) & 1) == 1 {
                    s = c_add(s, val, p, &mut ops);
                }
            }
            if i == 0 {
                prod = s;
            } else {
                prod = c_mul(prod, s, p, &mut ops);
            }
        }
        if mask.count_ones() % 2 == 1 {
            acc = c_sub(acc, prod, p, &mut ops);
        } else {
            acc = c_add(acc, prod, p, &mut ops);
        }
    }

    if n % 2 == 1 && acc != 0 {
        acc = p - acc;
    }
    (acc, ops)
}

/// Exact rank of an m x n matrix over F_p.
pub fn rank_fp(mat: &[Vec<u64>], p: u64) -> usize {
    if mat.is_empty() || mat[0].is_empty() {
        return 0;
    }
    let m = mat.len();
    let n = mat[0].len();
    let mut a = mat.to_vec();
    let mut rank = 0usize;

    for col in 0..n {
        if rank >= m {
            break;
        }
        let mut pivot_row = None;
        for (r, row) in a.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                pivot_row = Some(r);
                break;
            }
        }
        let Some(pr) = pivot_row else {
            continue;
        };
        a.swap(rank, pr);
        let inv_p = inv_mod(a[rank][col], p).expect("nonzero pivot");
        for cell in &mut a[rank][col..n] {
            *cell = mul_mod(*cell, inv_p, p);
        }
        let piv: Vec<u64> = a[rank][col..n].to_vec();
        for (r, row) in a.iter_mut().enumerate().take(m) {
            if r != rank && row[col] != 0 {
                let f = row[col];
                for (cell, &pv) in row[col..n].iter_mut().zip(piv.iter()) {
                    let prod = mul_mod(f, pv, p);
                    *cell = sub_mod(*cell, prod, p);
                }
            }
        }
        rank += 1;
    }
    rank
}

/// Solve square linear system A x = b over F_p. Returns None if singular.
pub fn solve_linear_fp(mat: &[Vec<u64>], rhs: &[u64], p: u64) -> Option<Vec<u64>> {
    let n = mat.len();
    if n == 0 || rhs.len() != n {
        return None;
    }
    let mut a = mat.to_vec();
    let mut b = rhs.to_vec();

    for col in 0..n {
        let mut pivot_row = None;
        for (r, row) in a.iter().enumerate().skip(col) {
            if row[col] != 0 {
                pivot_row = Some(r);
                break;
            }
        }
        let pr = pivot_row?;
        a.swap(col, pr);
        b.swap(col, pr);

        let inv_p = inv_mod(a[col][col], p)?;
        for cell in &mut a[col][col..n] {
            *cell = mul_mod(*cell, inv_p, p);
        }
        b[col] = mul_mod(b[col], inv_p, p);
        let piv: Vec<u64> = a[col][col..n].to_vec();
        let b_piv = b[col];

        for (r, row) in a.iter_mut().enumerate().take(n) {
            if r != col && row[col] != 0 {
                let f = row[col];
                for (cell, &pv) in row[col..n].iter_mut().zip(piv.iter()) {
                    let prod = mul_mod(f, pv, p);
                    *cell = sub_mod(*cell, prod, p);
                }
                let prod_b = mul_mod(f, b_piv, p);
                b[r] = sub_mod(b[r], prod_b, p);
            }
        }
    }
    Some(b)
}
