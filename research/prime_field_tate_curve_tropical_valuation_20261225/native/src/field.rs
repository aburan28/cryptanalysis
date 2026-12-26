//! Core modular arithmetic, deterministic PRNG, elliptic curve primitives, and statistics.

/// Deterministic SplitMix64 PRNG (zero external dependencies).
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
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
        if upper <= 1 {
            return 0;
        }
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }
}

/// Operation counter with standard ops30 = muls + 30 * invs.
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub muls: u64,
    pub invs: u64,
    pub adds: u64,
    pub group_ops: u64,
}

impl OpCounter {
    #[inline]
    pub fn mul(&mut self) {
        self.muls += 1;
    }

    #[inline]
    pub fn inv(&mut self) {
        self.invs += 1;
    }

    #[inline]
    pub fn add(&mut self) {
        self.adds += 1;
    }

    #[inline]
    pub fn group_op(&mut self) {
        self.group_ops += 1;
    }

    #[inline]
    pub fn ops30(&self) -> u64 {
        self.muls + 30 * self.invs
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Extended Euclidean algorithm returning (g, x, y) with a*x + b*y = g.
pub fn egcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    if b == 0 {
        (a.abs(), if a >= 0 { 1 } else { -1 }, 0)
    } else {
        let (g, x1, y1) = egcd_i128(b, a % b);
        (g, y1, x1 - (a / b) * y1)
    }
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (g, x, _) = egcd_i128(a as i128, m as i128);
    if g != 1 {
        return None;
    }
    let m128 = m as i128;
    let inv = ((x % m128) + m128) % m128;
    Some(inv as u64)
}

/// Deterministic Miller-Rabin primality test exact for all u64.
pub fn is_prime(n: u64) -> bool {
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
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a % n, d, n);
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

/// Legendre symbol (a / p) in {-1, 0, 1} for odd prime p.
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

/// Tonelli-Shanks square root modulo odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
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

/// Exact CRT solution x in [0, m1*m2) satisfying x == a1 mod m1, x == a2 mod m2 (gcd(m1,m2)=1).
pub fn crt_pair(a1: u64, m1: u64, a2: u64, m2: u64) -> Option<u128> {
    let inv = mod_inv(m1 % m2, m2)? as u128;
    let a1_mod_m2 = (a1 % m2) as u128;
    let a2_128 = (a2 % m2) as u128;
    let m2_128 = m2 as u128;
    let diff = (a2_128 + m2_128 - a1_mod_m2) % m2_128;
    let t = (diff * inv) % m2_128;
    Some((a1 as u128) + (m1 as u128) * t)
}

/// p-adic valuation v_ell(n) for nonzero u128; returns None for 0.
pub fn val_u128(mut n: u128, ell: u64) -> Option<u32> {
    if n == 0 {
        return None;
    }
    let e = ell as u128;
    let mut v = 0u32;
    while n.is_multiple_of(e) {
        n /= e;
        v += 1;
    }
    Some(v)
}

/// Simple OLS regression y = slope * x + intercept.
#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len().min(ys.len());
    if n < 2 {
        return OlsFit {
            slope: 0.0,
            intercept: 0.0,
            r2: 0.0,
            se_slope: 0.0,
        };
    }
    let nf = n as f64;
    let mx: f64 = xs.iter().take(n).sum::<f64>() / nf;
    let my: f64 = ys.iter().take(n).sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx <= 0.0 {
        return OlsFit {
            slope: 0.0,
            intercept: my,
            r2: 0.0,
            se_slope: 0.0,
        };
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let r = ys[i] - (slope * xs[i] + intercept);
        sse += r * r;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let se_slope = if n > 2 {
        (sse / ((n - 2) as f64 * sxx)).sqrt()
    } else {
        0.0
    };
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
    }
}

/// Miller-Madow bias-corrected mutual information in bits, plus max standardized residual |Z|.
pub fn contingency_mi_and_max_z(counts: &[Vec<u64>]) -> (f64, f64, f64) {
    let rows = counts.len();
    if rows == 0 {
        return (0.0, 0.0, 0.0);
    }
    let cols = counts[0].len();
    let mut row_sums = vec![0u64; rows];
    let mut col_sums = vec![0u64; cols];
    let mut total = 0u64;
    for r in 0..rows {
        for c in 0..cols {
            let v = counts[r][c];
            row_sums[r] += v;
            col_sums[c] += v;
            total += v;
        }
    }
    if total == 0 {
        return (0.0, 0.0, 0.0);
    }
    let n = total as f64;
    let mut mi_raw = 0.0;
    let mut max_z = 0.0f64;
    let active_rows = row_sums.iter().filter(|&&s| s > 0).count();
    let active_cols = col_sums.iter().filter(|&&s| s > 0).count();
    for r in 0..rows {
        if row_sums[r] == 0 {
            continue;
        }
        let pr = (row_sums[r] as f64) / n;
        for c in 0..cols {
            if col_sums[c] == 0 {
                continue;
            }
            let pc = (col_sums[c] as f64) / n;
            let obs = counts[r][c] as f64;
            let exp = n * pr * pc;
            if obs > 0.0 {
                let pxy = obs / n;
                mi_raw += pxy * (pxy / (pr * pc)).log2();
            }
            let var = exp * (1.0 - pr) * (1.0 - pc);
            if var > 1e-12 {
                let z = (obs - exp).abs() / var.sqrt();
                if z > max_z {
                    max_z = z;
                }
            }
        }
    }
    let df = (active_rows.saturating_sub(1)) * (active_cols.saturating_sub(1));
    let bias = (df as f64) / (2.0 * n * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - bias).max(0.0);
    (mi_raw, mi_bc, max_z)
}

/// Exact ROC AUC for integer score predicting binary label in {0, 1}.
pub fn compute_auc(scores_and_labels: &[(u64, u8)]) -> f64 {
    let mut pairs: Vec<(u64, u8)> = scores_and_labels.to_vec();
    pairs.sort_by_key(|&(s, _)| s);
    let n_pos = pairs.iter().filter(|&&(_, y)| y == 1).count() as f64;
    let n_neg = pairs.iter().filter(|&&(_, y)| y == 0).count() as f64;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for &(_, y) in &pairs[i..j] {
            if y == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum_pos - 0.5 * n_pos * (n_pos + 1.0)) / (n_pos * n_neg)
}

/// First `count` prime numbers (2, 3, 5, ...).
pub fn first_primes(count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut cand = 2u64;
    while out.len() < count {
        if is_prime(cand) {
            out.push(cand);
        }
        cand += if cand == 2 { 1 } else { 2 };
    }
    out
}

/// Generate a random prime in [2^(bits-1), 2^bits).
pub fn gen_prime_bits(rng: &mut Rng, bits: u32) -> u64 {
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    loop {
        let mut cand = (rng.next_u64() & mask) | lo | 1;
        if cand < 5 {
            cand = 5;
        }
        if is_prime(cand) {
            return cand;
        }
    }
}

/// Exact Gaussian elimination over Z / m Z (m prime) solving A * x = b.
/// Returns Some(x) if unique solution exists for all columns.
pub fn solve_linear_mod_prime(
    rows: &[Vec<u64>],
    rhs: &[u64],
    ncols: usize,
    m: u64,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let nrows = rows.len();
    if nrows < ncols || rhs.len() != nrows {
        return None;
    }
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(nrows);
    for i in 0..nrows {
        let mut r = Vec::with_capacity(ncols + 1);
        for &v in &rows[i] {
            r.push(v % m);
        }
        r.push(rhs[i] % m);
        mat.push(r);
    }

    let mut piv_row = 0usize;
    let mut piv_cols = Vec::with_capacity(ncols);
    for col in 0..ncols {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let fr = found?;
        mat.swap(piv_row, fr);
        ops.inv();
        let inv = mod_inv(mat[piv_row][col], m)?;
        for entry in mat[piv_row].iter_mut().skip(col) {
            if *entry != 0 {
                *entry = mod_mul(*entry, inv, m);
                ops.mul();
            }
        }
        let pivot_snapshot = mat[piv_row].clone();
        for (r, row) in mat.iter_mut().enumerate() {
            if r == piv_row {
                continue;
            }
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            row[col] = 0;
            for c in (col + 1)..=ncols {
                let pv = pivot_snapshot[c];
                if pv != 0 {
                    let prod = mod_mul(factor, pv, m);
                    ops.mul();
                    row[c] = mod_sub(row[c], prod, m);
                    ops.add();
                }
            }
        }
        piv_cols.push(col);
        piv_row += 1;
    }

    // Check consistency on remaining rows
    for row in mat.iter().skip(ncols) {
        if row[ncols] != 0 {
            return None;
        }
    }
    let mut sol = vec![0u64; ncols];
    for (r, &c) in piv_cols.iter().enumerate() {
        sol[c] = mat[r][ncols];
    }
    Some(sol)
}
