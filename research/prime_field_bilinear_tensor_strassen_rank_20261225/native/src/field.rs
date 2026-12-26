//! Zero-dependency counted prime-field, F_{p^2}, polynomial, Strassen, and F_N linear algebra primitives.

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
        if bound <= 1 {
            return 0;
        }
        let thresh = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= thresh {
                return r % bound;
            }
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldStats {
    pub fmul: u64,
    pub fsqr: u64,
    pub finv: u64,
}

impl FieldStats {
    pub fn fmul_eq(&self, inv_weight: u64) -> u64 {
        self.fmul + self.fsqr + inv_weight * self.finv
    }

    pub fn add_assign(&mut self, other: &FieldStats) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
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
pub fn mul_mod_c(a: u64, b: u64, p: u64, st: &mut FieldStats) -> u64 {
    st.fmul += 1;
    mul_mod(a, b, p)
}

#[inline]
pub fn sqr_mod_c(a: u64, p: u64, st: &mut FieldStats) -> u64 {
    st.fsqr += 1;
    mul_mod(a, a, p)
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

pub fn pow_mod_c(mut base: u64, mut exp: u64, p: u64, st: &mut FieldStats) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod_c(acc, base, p, st);
        }
        if exp > 1 {
            base = sqr_mod_c(base, p, st);
        }
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += p as i128;
    }
    Some(t as u64)
}

pub fn inv_mod_c(a: u64, p: u64, st: &mut FieldStats) -> Option<u64> {
    st.finv += 1;
    inv_mod(a, p)
}

/// Montgomery simultaneous batch inversion: 1 inversion + 3*(n-1) multiplications.
pub fn batch_inv_c(vals: &[u64], p: u64, st: &mut FieldStats) -> Option<Vec<u64>> {
    let n = vals.len();
    if n == 0 {
        return Some(Vec::new());
    }
    let mut pref = Vec::with_capacity(n);
    let mut acc = 1u64;
    for &v in vals {
        if v % p == 0 {
            return None;
        }
        acc = if pref.is_empty() {
            v % p
        } else {
            mul_mod_c(acc, v, p, st)
        };
        pref.push(acc);
    }
    let mut inv_acc = inv_mod_c(acc, p, st)?;
    let mut out = vec![0u64; n];
    for i in (1..n).rev() {
        out[i] = mul_mod_c(inv_acc, pref[i - 1], p, st);
        inv_acc = mul_mod_c(inv_acc, vals[i], p, st);
    }
    out[0] = inv_acc;
    Some(out)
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
    for &q in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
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

pub fn legendre(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) >> 2, p));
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
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

/// 2D Gauss / extended Euclidean lattice reduction: finds small (a, b) with b > 0,
/// gcd(|a|, b) == 1, and a == val * b (mod p), |a|, b ~ sqrt(p).
pub fn gauss_rat_recon(val: u64, p: u64, st: &mut FieldStats) -> (i64, i64) {
    let mut r0 = p as i128;
    let mut r1 = (val % p) as i128;
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    let mut best_a = r1;
    let mut best_b = t1;
    let mut best_norm = best_a * best_a + best_b * best_b;
    while r1 != 0 {
        st.fmul += 1;
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
        if r1 != 0 {
            let norm = r1 * r1 + t1 * t1;
            if norm < best_norm {
                best_norm = norm;
                best_a = r1;
                best_b = t1;
            }
        }
        if r1 * r1 < (p as i128) && t1 * t1 < (p as i128) && r1 != 0 {
            let norm = r1 * r1 + t1 * t1;
            if norm < best_norm {
                best_a = r1;
                best_b = t1;
            }
            break;
        }
    }
    if best_b < 0 {
        best_a = -best_a;
        best_b = -best_b;
    }
    let g = gcd_u64(best_a.unsigned_abs() as u64, best_b as u64) as i128;
    if g > 1 {
        best_a /= g;
        best_b /= g;
    }
    (best_a as i64, best_b as i64)
}

// ---------------------------------------------------------------------------
// F_{p^2} = F_p[i] / (i^2 + 1) for p == 3 (mod 4), Karatsuba 3-mul arithmetic
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0 };

    pub fn new(c0: u64, c1: u64) -> Self {
        Self { c0, c1 }
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, o.c0, p),
            c1: add_mod(self.c1, o.c1, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, o.c0, p),
            c1: sub_mod(self.c1, o.c1, p),
        }
    }

    /// Karatsuba rank-3 multiplication in F_p[i]/(i^2 + 1).
    pub fn mul_c(self, o: Self, p: u64, st: &mut FieldStats) -> Self {
        let m0 = mul_mod_c(self.c0, o.c0, p, st);
        let m1 = mul_mod_c(self.c1, o.c1, p, st);
        let s0 = add_mod(self.c0, self.c1, p);
        let s1 = add_mod(o.c0, o.c1, p);
        let m2 = mul_mod_c(s0, s1, p, st);
        let c0 = sub_mod(m0, m1, p);
        let c1 = sub_mod(sub_mod(m2, m0, p), m1, p);
        Self { c0, c1 }
    }

    pub fn sqr_c(self, p: u64, st: &mut FieldStats) -> Self {
        let a_plus_b = add_mod(self.c0, self.c1, p);
        let a_minus_b = sub_mod(self.c0, self.c1, p);
        let c0 = mul_mod_c(a_plus_b, a_minus_b, p, st);
        let ab = mul_mod_c(self.c0, self.c1, p, st);
        let c1 = add_mod(ab, ab, p);
        Self { c0, c1 }
    }

    pub fn pow_c(mut self, mut exp: u128, p: u64, st: &mut FieldStats) -> Self {
        let mut acc = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul_c(self, p, st);
            }
            if exp > 1 {
                self = self.sqr_c(p, st);
            }
            exp >>= 1;
        }
        acc
    }
}

// ---------------------------------------------------------------------------
// Univariate Polynomials over F_p + Cantor-Zassenhaus Quadratic Root Solver
// ---------------------------------------------------------------------------

pub fn poly_trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64, st: &mut FieldStats) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            let prod = mul_mod_c(ai, bj, p, st);
            out[i + j] = add_mod(out[i + j], prod, p);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_rem(a: &[u64], m: &[u64], p: u64, st: &mut FieldStats) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut m_clean = m.to_vec();
    poly_trim(&mut m_clean);
    if m_clean.is_empty() {
        return r;
    }
    let dm = m_clean.len() - 1;
    let lc_inv = if m_clean[dm] == 1 {
        1
    } else {
        inv_mod_c(m_clean[dm], p, st).unwrap_or(1)
    };
    while r.len() >= m_clean.len() {
        let shift = r.len() - m_clean.len();
        let coeff = if lc_inv == 1 {
            r[r.len() - 1]
        } else {
            mul_mod_c(r[r.len() - 1], lc_inv, p, st)
        };
        for j in 0..m_clean.len() {
            let sub = mul_mod_c(coeff, m_clean[j], p, st);
            r[shift + j] = sub_mod(r[shift + j], sub, p);
        }
        poly_trim(&mut r);
    }
    r
}

pub fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64, st: &mut FieldStats) -> Vec<u64> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !b.is_empty() {
        let r = poly_rem(&a, &b, p, st);
        a = b;
        b = r;
    }
    if let Some(&lc) = a.last() {
        if lc != 1 {
            if let Some(inv) = inv_mod_c(lc, p, st) {
                for c in &mut a {
                    *c = mul_mod_c(*c, inv, p, st);
                }
            }
        }
    }
    a
}

pub fn poly_pow_mod(base: &[u64], mut exp: u128, m: &[u64], p: u64, st: &mut FieldStats) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut cur = poly_rem(base, m, p, st);
    while exp > 0 {
        if (exp & 1) == 1 {
            let prod = poly_mul(&res, &cur, p, st);
            res = poly_rem(&prod, m, p, st);
        }
        if exp > 1 {
            let sq = poly_mul(&cur, &cur, p, st);
            cur = poly_rem(&sq, m, p, st);
        }
        exp >>= 1;
    }
    res
}

/// Exact Rabin irreducibility test for small-degree monic polynomials (deg <= 4) over F_p.
pub fn is_irreducible_fp(f: &[u64], p: u64) -> bool {
    let d = f.len().saturating_sub(1);
    if d == 0 {
        return false;
    }
    if d == 1 {
        return true;
    }
    let mut st = FieldStats::default();
    let x = vec![0u64, 1u64];
    let p_u128 = p as u128;
    // Check X^{p^d} == X mod f
    let mut xpd = x.clone();
    for _ in 0..d {
        xpd = poly_pow_mod(&xpd, p_u128, f, p, &mut st);
    }
    if xpd != x {
        return false;
    }
    // Check gcd(X^{p^{d/q}} - X, f) == 1 for prime divisors q of d
    let divisors: &[usize] = match d {
        2 => &[1],
        3 => &[1],
        4 => &[2],
        _ => &[1],
    };
    for &k in divisors {
        let mut xpk = x.clone();
        for _ in 0..k {
            xpk = poly_pow_mod(&xpk, p_u128, f, p, &mut st);
        }
        let mut diff = xpk;
        if diff.len() < 2 {
            diff.resize(2, 0);
        }
        diff[1] = sub_mod(diff[1], 1, p);
        poly_trim(&mut diff);
        let g = poly_gcd(diff, f.to_vec(), p, &mut st);
        if g.len() > 1 {
            return false;
        }
    }
    true
}

/// Cantor-Zassenhaus root extraction for quadratic c2 * X^2 + c1 * X + c0 == 0 over F_p (p odd).
pub fn solve_quadratic_cz(
    c2: u64,
    c1: u64,
    c0: u64,
    p: u64,
    rng: &mut SplitMix64,
    st: &mut FieldStats,
) -> Vec<u64> {
    let c2 = c2 % p;
    let c1 = c1 % p;
    let c0 = c0 % p;
    if c2 == 0 {
        if c1 == 0 {
            return Vec::new();
        }
        let inv = inv_mod_c(c1, p, st).unwrap_or(0);
        return vec![mul_mod_c(neg_mod(c0, p), inv, p, st)];
    }
    let inv_c2 = match inv_mod_c(c2, p, st) {
        Some(v) => v,
        None => return Vec::new(),
    };
    let b1 = mul_mod_c(c1, inv_c2, p, st);
    let b0 = mul_mod_c(c0, inv_c2, p, st);
    // Discriminant delta = b1^2 - 4 b0
    let b1_sq = sqr_mod_c(b1, p, st);
    let four_b0 = add_mod(add_mod(b0, b0, p), add_mod(b0, b0, p), p);
    let disc = sub_mod(b1_sq, four_b0, p);
    if disc == 0 {
        let half = (p + 1) >> 1;
        let r = mul_mod_c(neg_mod(b1, p), half, p, st);
        return vec![r];
    }
    // Check Euler criterion disc^{(p-1)/2} == 1
    let leg = pow_mod_c(disc, (p - 1) >> 1, p, st);
    if leg != 1 {
        return Vec::new();
    }
    // Genuine Cantor-Zassenhaus splitting of f(X) = X^2 + b1 X + b0
    let f = vec![b0, b1, 1u64];
    let half_exp = ((p - 1) >> 1) as u128;
    for attempt in 0..64u64 {
        let shift = if attempt < 4 {
            attempt
        } else {
            rng.gen_range(p)
        };
        // Compute (X + shift)^{(p-1)/2} mod f(X)
        let lin = vec![shift, 1u64];
        let mut pw = poly_pow_mod(&lin, half_exp, &f, p, st);
        if pw.is_empty() {
            pw.push(p - 1);
        } else {
            pw[0] = sub_mod(pw[0], 1, p);
        }
        poly_trim(&mut pw);
        let g = poly_gcd(pw, f.clone(), p, st);
        if g.len() == 2 {
            // g(X) = X + g[0], root r1 = -g[0]
            let r1 = neg_mod(g[0], p);
            let r2 = sub_mod(neg_mod(b1, p), r1, p);
            if r1 == r2 {
                return vec![r1];
            } else {
                return vec![r1, r2];
            }
        }
    }
    // Deterministic fallback via Tonelli-Shanks (should never be reached in 64 tries)
    if let Some(sq) = tonelli_shanks(disc, p) {
        let half = (p + 1) >> 1;
        let r1 = mul_mod_c(sub_mod(sq, b1, p), half, p, st);
        let r2 = mul_mod_c(sub_mod(neg_mod(sq, p), b1, p), half, p, st);
        return vec![r1, r2];
    }
    Vec::new()
}

// ---------------------------------------------------------------------------
// Linear Algebra & Strassen Matrix Multiplication over F_p and F_N
// ---------------------------------------------------------------------------

pub fn matrix_rank_fp(mut mat: Vec<Vec<u64>>, p: u64) -> usize {
    let rows = mat.len();
    if rows == 0 {
        return 0;
    }
    let cols = mat[0].len();
    let mut r = 0usize;
    for c in 0..cols {
        if r >= rows {
            break;
        }
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] % p != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(p_idx) = piv else {
            continue;
        };
        mat.swap(r, p_idx);
        let inv = inv_mod(mat[r][c], p).expect("nonzero pivot");
        for val in mat[r].iter_mut().skip(c) {
            *val = mul_mod(*val, inv, p);
        }
        for i in 0..rows {
            if i == r {
                continue;
            }
            let factor = mat[i][c];
            if factor == 0 {
                continue;
            }
            let piv_row_copy = mat[r].clone();
            for (dst, &pv) in mat[i].iter_mut().zip(&piv_row_copy).skip(c) {
                let sub = mul_mod(factor, pv, p);
                *dst = sub_mod(*dst, sub, p);
            }
        }
        r += 1;
    }
    r
}

pub fn det3_fp(m: &[[u64; 3]; 3], p: u64) -> u64 {
    let t0 = mul_mod(
        m[0][0],
        sub_mod(mul_mod(m[1][1], m[2][2], p), mul_mod(m[1][2], m[2][1], p), p),
        p,
    );
    let t1 = mul_mod(
        m[0][1],
        sub_mod(mul_mod(m[1][0], m[2][2], p), mul_mod(m[1][2], m[2][0], p), p),
        p,
    );
    let t2 = mul_mod(
        m[0][2],
        sub_mod(mul_mod(m[1][0], m[2][1], p), mul_mod(m[1][1], m[2][0], p), p),
        p,
    );
    add_mod(sub_mod(t0, t1, p), t2, p)
}

/// Schoolbook N x N matrix multiplication over F_p (row-major flat Vec).
pub fn matmul_schoolbook(a: &[u64], b: &[u64], n: usize, p: u64, st: &mut FieldStats) -> Vec<u64> {
    let mut c = vec![0u64; n * n];
    for i in 0..n {
        let row_i = i * n;
        for k in 0..n {
            let aik = a[row_i + k];
            let row_k = k * n;
            for j in 0..n {
                let prod = mul_mod_c(aik, b[row_k + j], p, st);
                c[row_i + j] = add_mod(c[row_i + j], prod, p);
            }
        }
    }
    c
}

fn mat_add(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    a.iter().zip(b.iter()).map(|(&x, &y)| add_mod(x, y, p)).collect()
}

fn mat_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    a.iter().zip(b.iter()).map(|(&x, &y)| sub_mod(x, y, p)).collect()
}

fn split_quadrants(m: &[u64], n: usize) -> (Vec<u64>, Vec<u64>, Vec<u64>, Vec<u64>) {
    let h = n / 2;
    let mut a11 = vec![0u64; h * h];
    let mut a12 = vec![0u64; h * h];
    let mut a21 = vec![0u64; h * h];
    let mut a22 = vec![0u64; h * h];
    for i in 0..h {
        let dst = i * h;
        let src_top = i * n;
        let src_bot = (i + h) * n;
        a11[dst..dst + h].copy_from_slice(&m[src_top..src_top + h]);
        a12[dst..dst + h].copy_from_slice(&m[src_top + h..src_top + n]);
        a21[dst..dst + h].copy_from_slice(&m[src_bot..src_bot + h]);
        a22[dst..dst + h].copy_from_slice(&m[src_bot + h..src_bot + n]);
    }
    (a11, a12, a21, a22)
}

fn join_quadrants(c11: &[u64], c12: &[u64], c21: &[u64], c22: &[u64], n: usize) -> Vec<u64> {
    let h = n / 2;
    let mut c = vec![0u64; n * n];
    for i in 0..h {
        let src = i * h;
        let dst_top = i * n;
        let dst_bot = (i + h) * n;
        c[dst_top..dst_top + h].copy_from_slice(&c11[src..src + h]);
        c[dst_top + h..dst_top + n].copy_from_slice(&c12[src..src + h]);
        c[dst_bot..dst_bot + h].copy_from_slice(&c21[src..src + h]);
        c[dst_bot + h..dst_bot + n].copy_from_slice(&c22[src..src + h]);
    }
    c
}

/// Pure recursive Strassen N x N (N power of 2, base N_0 = 1) over F_p.
/// Executes exact 7^(log2 N) field multiplications.
pub fn matmul_strassen_pow2(a: &[u64], b: &[u64], n: usize, p: u64, st: &mut FieldStats) -> Vec<u64> {
    if n == 1 {
        return vec![mul_mod_c(a[0], b[0], p, st)];
    }
    let h = n / 2;
    let (a11, a12, a21, a22) = split_quadrants(a, n);
    let (b11, b12, b21, b22) = split_quadrants(b, n);

    let m1 = matmul_strassen_pow2(&mat_add(&a11, &a22, p), &mat_add(&b11, &b22, p), h, p, st);
    let m2 = matmul_strassen_pow2(&mat_add(&a21, &a22, p), &b11, h, p, st);
    let m3 = matmul_strassen_pow2(&a11, &mat_sub(&b12, &b22, p), h, p, st);
    let m4 = matmul_strassen_pow2(&a22, &mat_sub(&b21, &b11, p), h, p, st);
    let m5 = matmul_strassen_pow2(&mat_add(&a11, &a12, p), &b22, h, p, st);
    let m6 = matmul_strassen_pow2(&mat_sub(&a21, &a11, p), &mat_add(&b11, &b12, p), h, p, st);
    let m7 = matmul_strassen_pow2(&mat_sub(&a12, &a22, p), &mat_add(&b21, &b22, p), h, p, st);

    let c11 = mat_add(&mat_sub(&mat_add(&m1, &m4, p), &m5, p), &m7, p);
    let c12 = mat_add(&m3, &m5, p);
    let c21 = mat_add(&m2, &m4, p);
    let c22 = mat_add(&mat_add(&mat_sub(&m1, &m2, p), &m3, p), &m6, p);
    join_quadrants(&c11, &c12, &c21, &c22, n)
}

/// Strassen-tiled rectangular multiplication: (m x 4) * (4 x m) -> (m x m),
/// where m is padded to a multiple of 4 and each 4x4 output tile uses exact 4x4 Strassen (49 fmuls).
pub fn matmul_rect4_strassen(
    left: &[[u64; 4]],
    right_t: &[[u64; 4]],
    p: u64,
    st: &mut FieldStats,
) -> Vec<u64> {
    let m = left.len();
    let nb = m.div_ceil(4);
    let mut out = vec![0u64; m * m];
    for bi in 0..nb {
        let mut a4 = [0u64; 16];
        for r in 0..4 {
            let idx = bi * 4 + r;
            if idx < m {
                a4[r * 4..r * 4 + 4].copy_from_slice(&left[idx]);
            }
        }
        for bj in 0..nb {
            let mut b4 = [0u64; 16];
            for c in 0..4 {
                let idx = bj * 4 + c;
                if idx < m {
                    for k in 0..4 {
                        b4[k * 4 + c] = right_t[idx][k];
                    }
                }
            }
            let c4 = matmul_strassen_pow2(&a4, &b4, 4, p, st);
            for r in 0..4 {
                let gi = bi * 4 + r;
                if gi >= m {
                    break;
                }
                for c in 0..4 {
                    let gj = bj * 4 + c;
                    if gj >= m {
                        break;
                    }
                    out[gi * m + gj] = c4[r * 4 + c];
                }
            }
        }
    }
    out
}

/// Incremental row-echelon linear solver over prime field F_N (avoids O(m^2) re-solving).
pub struct IncrementalEchelon {
    n_vars: usize,
    modulus: u64,
    pivots: Vec<Option<(Vec<u64>, u64)>>,
    rank: usize,
}

impl IncrementalEchelon {
    pub fn new(n_vars: usize, modulus: u64) -> Self {
        Self {
            n_vars,
            modulus,
            pivots: vec![None; n_vars],
            rank: 0,
        }
    }

    pub fn rank(&self) -> usize {
        self.rank
    }

    pub fn add_row(&mut self, mut row: Vec<u64>, mut rhs: u64, st: &mut FieldStats) -> bool {
        let m = self.modulus;
        rhs %= m;
        for col in 0..self.n_vars {
            let val = row[col] % m;
            row[col] = val;
            if val == 0 {
                continue;
            }
            if let Some((ref prow, prhs)) = self.pivots[col] {
                for (dst, &pv) in row.iter_mut().zip(prow.iter()).skip(col) {
                    if pv != 0 {
                        let sub = mul_mod_c(val, pv, m, st);
                        *dst = sub_mod(*dst, sub, m);
                    }
                }
                let sub_r = mul_mod_c(val, prhs, m, st);
                rhs = sub_mod(rhs, sub_r, m);
            } else {
                let Some(inv) = inv_mod_c(val, m, st) else {
                    return false;
                };
                for dst in row.iter_mut().skip(col) {
                    if *dst != 0 {
                        *dst = mul_mod_c(*dst, inv, m, st);
                    }
                }
                rhs = mul_mod_c(rhs, inv, m, st);
                self.pivots[col] = Some((row, rhs));
                self.rank += 1;
                return true;
            }
        }
        false
    }

    pub fn back_substitute(&self, st: &mut FieldStats) -> Option<Vec<u64>> {
        if self.rank < self.n_vars {
            return None;
        }
        let m = self.modulus;
        let mut sol = vec![0u64; self.n_vars];
        for col in (0..self.n_vars).rev() {
            let (ref prow, prhs) = self.pivots[col].as_ref()?;
            let mut acc = *prhs;
            for (j, &pv) in prow.iter().enumerate().skip(col + 1) {
                if pv != 0 {
                    let sub = mul_mod_c(pv, sol[j], m, st);
                    acc = sub_mod(acc, sub, m);
                }
            }
            sol[col] = acc;
        }
        Some(sol)
    }
}

/// Solve dense linear system A x = rhs over prime field F_N (returns Some(x) if unique solution exists).
pub fn solve_dense_fn_system(
    rows: &[Vec<u64>],
    rhs: &[u64],
    n_vars: usize,
    modulus: u64,
    st: &mut FieldStats,
) -> Option<Vec<u64>> {
    let m = rows.len();
    if m < n_vars {
        return None;
    }
    let mut aug: Vec<Vec<u64>> = rows
        .iter()
        .zip(rhs.iter())
        .map(|(row, &b)| {
            let mut v = row.clone();
            v.push(b % modulus);
            v
        })
        .collect();
    let mut piv_row = 0usize;
    let mut piv_cols = Vec::with_capacity(n_vars);
    for col in 0..n_vars {
        let mut found = None;
        for (r, row) in aug.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let p_idx = found?;
        aug.swap(piv_row, p_idx);
        let inv = inv_mod_c(aug[piv_row][col], modulus, st)?;
        for val in aug[piv_row].iter_mut().skip(col) {
            if *val != 0 {
                *val = mul_mod_c(*val, inv, modulus, st);
            }
        }
        for r in 0..m {
            if r == piv_row {
                continue;
            }
            let f = aug[r][col];
            if f == 0 {
                continue;
            }
            let piv_copy = aug[piv_row].clone();
            for (dst, &pv) in aug[r].iter_mut().zip(&piv_copy).skip(col) {
                if pv != 0 {
                    let sub = mul_mod_c(f, pv, modulus, st);
                    *dst = sub_mod(*dst, sub, modulus);
                }
            }
        }
        piv_cols.push((piv_row, col));
        piv_row += 1;
    }
    let mut sol = vec![0u64; n_vars];
    for (r, c) in piv_cols {
        sol[c] = aug[r][n_vars];
    }
    Some(sol)
}

/// Sparse relation over F_N:
/// sum_{(col, coeff) in terms} coeff * log(P_col) + q_coeff * log(Q) == rhs (mod N).
/// Eliminates all P-columns via sparse pivoting to find a row with empty P-terms and q_coeff != 0.
#[derive(Clone, Debug)]
pub struct SparseRel {
    pub terms: Vec<(usize, u64)>,
    pub q_coeff: u64,
    pub rhs: u64,
}

fn sparse_combine(
    target: &mut SparseRel,
    piv: &SparseRel,
    factor: u64,
    n_mod: u64,
    st: &mut FieldStats,
) {
    // target = target - factor * piv (terms kept sorted by col)
    let mut merged = Vec::with_capacity(target.terms.len() + piv.terms.len());
    let (mut i, mut j) = (0usize, 0usize);
    while i < target.terms.len() && j < piv.terms.len() {
        let (ci, vi) = target.terms[i];
        let (cj, vj) = piv.terms[j];
        if ci < cj {
            merged.push((ci, vi));
            i += 1;
        } else if cj < ci {
            let sub = mul_mod_c(factor, vj, n_mod, st);
            let nv = neg_mod(sub, n_mod);
            if nv != 0 {
                merged.push((cj, nv));
            }
            j += 1;
        } else {
            let sub = mul_mod_c(factor, vj, n_mod, st);
            let nv = sub_mod(vi, sub, n_mod);
            if nv != 0 {
                merged.push((ci, nv));
            }
            i += 1;
            j += 1;
        }
    }
    while i < target.terms.len() {
        merged.push(target.terms[i]);
        i += 1;
    }
    while j < piv.terms.len() {
        let (cj, vj) = piv.terms[j];
        let sub = mul_mod_c(factor, vj, n_mod, st);
        let nv = neg_mod(sub, n_mod);
        if nv != 0 {
            merged.push((cj, nv));
        }
        j += 1;
    }
    target.terms = merged;
    let sub_q = mul_mod_c(factor, piv.q_coeff, n_mod, st);
    target.q_coeff = sub_mod(target.q_coeff, sub_q, n_mod);
    let sub_r = mul_mod_c(factor, piv.rhs, n_mod, st);
    target.rhs = sub_mod(target.rhs, sub_r, n_mod);
}

/// Online/batch exact sparse F_N Gaussian elimination on harvested S_3 relations.
/// Returns Some(k) as soon as a zero-P-column row has q_coeff != 0 (mod N).
pub fn solve_sparse_fn_for_k(
    rels: &[SparseRel],
    n_fb: usize,
    n_mod: u64,
    st: &mut FieldStats,
) -> Option<u64> {
    let mut pivots: Vec<Option<SparseRel>> = vec![None; n_fb];
    for raw in rels {
        let mut row = raw.clone();
        row.terms.sort_by_key(|&(c, _)| c);
        loop {
            let Some(&(lead_col, lead_val)) = row.terms.first() else {
                if row.q_coeff != 0 {
                    let inv = inv_mod_c(row.q_coeff, n_mod, st)?;
                    return Some(mul_mod_c(row.rhs, inv, n_mod, st));
                }
                break;
            };
            if let Some(ref piv) = pivots[lead_col] {
                sparse_combine(&mut row, piv, lead_val, n_mod, st);
            } else {
                // Normalize row so lead_val == 1
                if lead_val != 1 {
                    let inv = inv_mod_c(lead_val, n_mod, st)?;
                    for (_, v) in &mut row.terms {
                        *v = mul_mod_c(*v, inv, n_mod, st);
                    }
                    row.q_coeff = mul_mod_c(row.q_coeff, inv, n_mod, st);
                    row.rhs = mul_mod_c(row.rhs, inv, n_mod, st);
                }
                pivots[lead_col] = Some(row);
                break;
            }
        }
    }
    None
}
