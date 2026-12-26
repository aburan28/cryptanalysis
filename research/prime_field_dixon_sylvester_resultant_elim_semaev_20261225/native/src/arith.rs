#![forbid(unsafe_code)]

/// Deterministic splitmix64 PRNG matching SEEDS.json (`splitmix64-v1`).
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
}

/// Exact field-operation counter (modular multiplications and inversions).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub muls: u64,
    pub invs: u64,
}

impl OpCounter {
    pub fn total(&self) -> u64 {
        self.muls + self.invs
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn mul_mod_c(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.muls += 1;
    mul_mod(a, b, p)
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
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

pub fn inv_mod_c(a: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    ops.invs += 1;
    inv_mod(a, p)
}

/// Deterministic Miller-Rabin primality test valid for all u64.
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
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a % n == 0 {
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

/// Generate a deterministic prime with exact bit-length `bits` (i.e. in `[2^(bits-1), 2^bits)`).
pub fn gen_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((4..=60).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let span = lo;
    loop {
        let mut cand = lo + rng.gen_range(span);
        cand |= 1;
        if cand > 3 && is_prime(cand) {
            return cand;
        }
    }
}

/// Legendre symbol (a / p) in {-1, 0, 1} for odd prime p.
pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

/// Tonelli-Shanks modular square root over odd prime p.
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
    while q.is_multiple_of(2) {
        q /= 2;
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

/// Exact determinant of an `n x n` matrix over F_p via Gaussian elimination with partial pivoting.
pub fn det_mod(mat: &[Vec<u64>], p: u64, ops: &mut OpCounter) -> u64 {
    let n = mat.len();
    if n == 0 {
        return 1;
    }
    let mut a: Vec<Vec<u64>> = mat
        .iter()
        .map(|row| row.iter().map(|&v| v % p).collect())
        .collect();
    let mut det = 1u64;
    let mut neg = false;
    for col in 0..n {
        let mut piv = None;
        for (r, row) in a.iter().enumerate().skip(col) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(piv_r) = piv else {
            return 0;
        };
        if piv_r != col {
            a.swap(col, piv_r);
            neg = !neg;
        }
        let piv_val = a[col][col];
        det = mul_mod_c(det, piv_val, p, ops);
        let inv_piv = inv_mod_c(piv_val, p, ops).expect("pivot nonzero");
        let (top, bot) = a.split_at_mut(col + 1);
        let piv_row_slice = &top[col];
        for row_r in bot.iter_mut() {
            if row_r[col] != 0 {
                let factor = mul_mod_c(row_r[col], inv_piv, p, ops);
                row_r[col] = 0;
                for (dst, &src) in row_r[(col + 1)..n]
                    .iter_mut()
                    .zip(piv_row_slice[(col + 1)..n].iter())
                {
                    let prod = mul_mod_c(factor, src, p, ops);
                    *dst = sub_mod(*dst, prod, p);
                }
            }
        }
    }
    if neg { neg_mod(det, p) } else { det }
}

/// Exact rank of an `m x n` matrix over F_p.
pub fn rank_mod(mat: &[Vec<u64>], p: u64) -> usize {
    if mat.is_empty() {
        return 0;
    }
    let rows = mat.len();
    let cols = mat[0].len();
    let mut a: Vec<Vec<u64>> = mat
        .iter()
        .map(|row| row.iter().map(|&v| v % p).collect())
        .collect();
    let mut rank = 0usize;
    for col in 0..cols {
        if rank == rows {
            break;
        }
        let mut piv = None;
        for (r, row) in a.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(piv_r) = piv else {
            continue;
        };
        a.swap(rank, piv_r);
        let inv_piv = inv_mod(a[rank][col], p).expect("pivot nonzero");
        for val in &mut a[rank][col..cols] {
            *val = mul_mod(*val, inv_piv, p);
        }
        let piv_copy = a[rank][(col + 1)..cols].to_vec();
        for (r, row_r) in a.iter_mut().enumerate().take(rows) {
            if r != rank && row_r[col] != 0 {
                let factor = row_r[col];
                row_r[col] = 0;
                for (dst, &src) in row_r[(col + 1)..cols].iter_mut().zip(piv_copy.iter()) {
                    let prod = mul_mod(factor, src, p);
                    *dst = sub_mod(*dst, prod, p);
                }
            }
        }
        rank += 1;
    }
    rank
}

/// Solve a linear system `A x = b (mod n)` for prime modulus `n`, returning the unique solution
/// when `A` has full column rank `cols` and is consistent.
pub fn solve_linear_mod_prime(a_in: &[Vec<u64>], b_in: &[u64], n: u64) -> Option<Vec<u64>> {
    let rows = a_in.len();
    if rows == 0 {
        return None;
    }
    let cols = a_in[0].len();
    assert_eq!(b_in.len(), rows);
    let mut aug: Vec<Vec<u64>> = Vec::with_capacity(rows);
    for r in 0..rows {
        let mut row = Vec::with_capacity(cols + 1);
        for &val in a_in[r].iter().take(cols) {
            row.push(val % n);
        }
        row.push(b_in[r] % n);
        aug.push(row);
    }
    let mut piv_row = 0usize;
    let mut piv_cols = vec![None; cols];
    for col in 0..cols {
        if piv_row == rows {
            break;
        }
        let mut found = None;
        for (r, row) in aug.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(fr) = found else {
            continue;
        };
        aug.swap(piv_row, fr);
        let inv_piv = inv_mod(aug[piv_row][col], n)?;
        for val in &mut aug[piv_row][col..=cols] {
            *val = mul_mod(*val, inv_piv, n);
        }
        let piv_copy = aug[piv_row][(col + 1)..=cols].to_vec();
        for (r, row_r) in aug.iter_mut().enumerate().take(rows) {
            if r != piv_row && row_r[col] != 0 {
                let factor = row_r[col];
                row_r[col] = 0;
                for (dst, &src) in row_r[(col + 1)..=cols].iter_mut().zip(piv_copy.iter()) {
                    let prod = mul_mod(factor, src, n);
                    *dst = sub_mod(*dst, prod, n);
                }
            }
        }
        piv_cols[col] = Some(piv_row);
        piv_row += 1;
    }
    if piv_row < cols {
        return None;
    }
    // Check consistency on remaining rows.
    for row in aug.iter().skip(piv_row) {
        if row[cols] != 0 {
            return None;
        }
    }
    let mut sol = vec![0u64; cols];
    for (col, pr) in piv_cols.iter().enumerate() {
        let r = (*pr)?;
        sol[col] = aug[r][cols];
    }
    Some(sol)
}

/// Ordinary least squares linear regression: returns `(slope, intercept, r2, se_slope)`.
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> (f64, f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0, 0.0, 0.0);
    }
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
    if sxx == 0.0 {
        return (0.0, my, 0.0, 0.0);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy == 0.0 { 1.0 } else { 1.0 - sse / syy };
    let se_slope = if xs.len() > 2 {
        (sse / ((xs.len() - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    (slope, intercept, r2, se_slope)
}
