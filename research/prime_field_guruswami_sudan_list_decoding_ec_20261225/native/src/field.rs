//! Zero-dependency prime-field arithmetic, PRNG, univariate polynomials,
//! Cantor-Zassenhaus root finding, exact F_p RREF/nullspace, and Newton interpolation.

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn from_domain(master: u64, panel_tag: u64, bits: u64, param_tag: u64, trial: u64) -> Self {
        let seed = master ^ (panel_tag << 48) ^ (bits << 32) ^ (param_tag << 16) ^ trial;
        Self::new(seed)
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
        if upper <= 1 {
            return 0;
        }
        let threshold = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < threshold {
                return v % upper;
            }
        }
    }
}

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
pub fn mul_mod_counted(a: u64, b: u64, p: u64, ops: &mut u64) -> u64 {
    *ops += 1;
    mul_mod(a, b, p)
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

pub fn inv_mod_counted(a: u64, p: u64, ops: &mut u64) -> Option<u64> {
    *ops += 1;
    inv_mod(a, p)
}

pub fn is_prime(n: u64) -> bool {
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
    // Deterministic bases for all u64.
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &BASES {
        if a % n == 0 {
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

pub fn sample_prime(bits: u32, rng: &mut SplitMix64, used: &[u64]) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand > 5 && is_prime(cand) && !used.contains(&cand) {
            return cand;
        }
    }
}

pub fn legendre(a: u64, p: u64) -> i32 {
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

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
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

// ============================================================================
// Univariate Polynomials over F_p
// ============================================================================

pub fn poly_trim(v: &mut Vec<u64>) {
    while let Some(&0) = v.last() {
        v.pop();
    }
}

pub fn poly_eval(f: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in f.iter().rev() {
        acc = add_mod(mul_mod(acc, x, p), c, p);
    }
    acc
}

pub fn poly_eval_counted(f: &[u64], x: u64, p: u64, ops: &mut u64) -> u64 {
    let mut acc = 0u64;
    for &c in f.iter().rev() {
        acc = add_mod(mul_mod_counted(acc, x, p, ops), c, p);
    }
    acc
}

pub fn poly_add(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = add_mod(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = sub_mod(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            if bv == 0 {
                continue;
            }
            let prod = mul_mod_counted(av, bv, p, ops);
            out[i + j] = add_mod(out[i + j], prod, p);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_make_monic(a: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    let mut out = a.to_vec();
    poly_trim(&mut out);
    if let Some(&lc) = out.last() {
        if lc != 1 {
            let inv = inv_mod_counted(lc, p, ops).unwrap_or(1);
            for c in &mut out {
                *c = mul_mod_counted(*c, inv, p, ops);
            }
        }
    }
    out
}

pub fn poly_div_rem(a: &[u64], b: &[u64], p: u64, ops: &mut u64) -> (Vec<u64>, Vec<u64>) {
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let mut den = b.to_vec();
    poly_trim(&mut den);
    assert!(!den.is_empty(), "polynomial division by zero");
    if rem.len() < den.len() {
        return (Vec::new(), rem);
    }
    let db = den.len() - 1;
    let lc_inv = inv_mod_counted(den[db], p, ops).expect("prime modulus");
    let mut quot = vec![0u64; rem.len() - db];
    while rem.len() >= den.len() {
        let shift = rem.len() - den.len();
        let coeff = mul_mod_counted(*rem.last().unwrap(), lc_inv, p, ops);
        quot[shift] = coeff;
        for (j, &dj) in den.iter().enumerate() {
            let sub = mul_mod_counted(coeff, dj, p, ops);
            rem[shift + j] = sub_mod(rem[shift + j], sub, p);
        }
        poly_trim(&mut rem);
    }
    poly_trim(&mut quot);
    (quot, rem)
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim(&mut x);
    poly_trim(&mut y);
    while !y.is_empty() {
        let (_, r) = poly_div_rem(&x, &y, p, ops);
        x = y;
        y = r;
    }
    poly_make_monic(&x, p, ops)
}

pub fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    let (_, mut b) = poly_div_rem(base, modulus, p, ops);
    let mut res = vec![1u64];
    while exp > 0 {
        if (exp & 1) == 1 {
            let prod = poly_mul(&res, &b, p, ops);
            let (_, r) = poly_div_rem(&prod, modulus, p, ops);
            res = r;
        }
        let sq = poly_mul(&b, &b, p, ops);
        let (_, r) = poly_div_rem(&sq, modulus, p, ops);
        b = r;
        exp >>= 1;
    }
    res
}

fn cz_split_linear(f: &[u64], p: u64, rng: &mut SplitMix64, ops: &mut u64, out: &mut Vec<u64>) {
    let f = poly_make_monic(f, p, ops);
    if f.len() <= 1 {
        return;
    }
    if f.len() == 2 {
        // y + f[0] = 0 => y = -f[0]
        let root = if f[0] == 0 { 0 } else { p - f[0] };
        out.push(root);
        return;
    }
    let exp = (p - 1) / 2;
    for _ in 0..256 {
        let a = rng.gen_range(p);
        let base = vec![a, 1]; // y + a
        let pw = poly_pow_mod(&base, exp, &f, p, ops);
        let h = poly_sub(&pw, &[1], p);
        let g = poly_gcd(&f, &h, p, ops);
        if g.len() > 1 && g.len() < f.len() {
            let (q, rem) = poly_div_rem(&f, &g, p, ops);
            debug_assert!(rem.is_empty());
            cz_split_linear(&g, p, rng, ops, out);
            cz_split_linear(&q, p, rng, ops, out);
            return;
        }
    }
    // Fallback (only reachable if p == 2, never hit for odd primes): linear scan
    for r in 0..p {
        if poly_eval_counted(&f, r, p, ops) == 0 {
            out.push(r);
        }
    }
}

/// Exact Cantor-Zassenhaus root finder returning all distinct roots of `poly` in F_p.
pub fn poly_roots_fp(poly: &[u64], p: u64, rng: &mut SplitMix64, ops: &mut u64) -> Vec<u64> {
    let f = poly_make_monic(poly, p, ops);
    if f.len() <= 1 {
        return Vec::new();
    }
    let mut roots = Vec::new();
    let mut cur = f;
    // Check y = 0 directly first
    if cur[0] == 0 {
        roots.push(0);
        let mut shift = 0;
        while shift < cur.len() && cur[shift] == 0 {
            shift += 1;
        }
        cur = cur[shift..].to_vec();
    }
    if cur.len() <= 1 {
        roots.sort_unstable();
        roots.dedup();
        return roots;
    }
    // h(y) = gcd(cur(y), y^p - y mod cur(y)) captures all distinct linear factors in F_p
    let yp = poly_pow_mod(&[0, 1], p, &cur, p, ops);
    let yp_minus_y = poly_sub(&yp, &[0, 1], p);
    let lin_prod = poly_gcd(&cur, &yp_minus_y, p, ops);
    let expected = lin_prod.len().saturating_sub(1);
    let mut found = Vec::with_capacity(expected);
    cz_split_linear(&lin_prod, p, rng, ops, &mut found);
    for r in found {
        debug_assert_eq!(poly_eval(poly, r, p), 0);
        roots.push(r);
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

// ============================================================================
// Exact F_p Linear Algebra (RREF, Rank, Right Nullspace)
// ============================================================================

/// Returns `(rank, basis_vectors)` where `basis_vectors` is a basis of `{v : A v = 0}` over F_p.
pub fn rref_nullspace(matrix: &[Vec<u64>], cols: usize, p: u64, ops: &mut u64) -> (usize, Vec<Vec<u64>>) {
    let rows = matrix.len();
    let mut a: Vec<Vec<u64>> = matrix.to_vec();
    let mut pivot_cols: Vec<usize> = Vec::new();
    let mut pivot_row = 0usize;

    for c in 0..cols {
        if pivot_row >= rows {
            break;
        }
        let mut found = None;
        for (r, row) in a.iter().enumerate().skip(pivot_row) {
            if row[c] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(r_idx) = found else {
            continue;
        };
        if r_idx != pivot_row {
            a.swap(pivot_row, r_idx);
        }
        let pv = a[pivot_row][c];
        if pv != 1 {
            let inv = inv_mod_counted(pv, p, ops).expect("prime modulus");
            for val in a[pivot_row].iter_mut().skip(c) {
                if *val != 0 {
                    *val = mul_mod_counted(*val, inv, p, ops);
                }
            }
        }
        let pivot_slice = a[pivot_row].clone();
        for (r, row) in a.iter_mut().enumerate() {
            if r == pivot_row {
                continue;
            }
            let factor = row[c];
            if factor == 0 {
                continue;
            }
            row[c] = 0;
            for j in (c + 1)..cols {
                let pv_j = pivot_slice[j];
                if pv_j != 0 {
                    let prod = mul_mod_counted(factor, pv_j, p, ops);
                    row[j] = sub_mod(row[j], prod, p);
                }
            }
        }
        pivot_cols.push(c);
        pivot_row += 1;
    }

    let mut is_pivot = vec![false; cols];
    for &pc in &pivot_cols {
        is_pivot[pc] = true;
    }
    let mut basis = Vec::new();
    for (free_c, &pv_flag) in is_pivot.iter().enumerate() {
        if pv_flag {
            continue;
        }
        let mut v = vec![0u64; cols];
        v[free_c] = 1;
        for (r, &pc) in pivot_cols.iter().enumerate() {
            let val = a[r][free_c];
            v[pc] = if val == 0 { 0 } else { p - val };
        }
        basis.push(v);
    }
    (pivot_cols.len(), basis)
}

pub fn matrix_rank(matrix: &[Vec<u64>], cols: usize, p: u64) -> usize {
    let mut ops = 0u64;
    let (rank, _) = rref_nullspace(matrix, cols, p, &mut ops);
    rank
}

/// Exact O(M^2) Newton divided-difference Lagrange interpolation over F_p.
/// Returns `(monomial_coeffs, exact_degree)`.
pub fn lagrange_interpolate_fp(points: &[(u64, u64)], p: u64) -> (Vec<u64>, usize) {
    let m = points.len();
    assert!(m >= 1);
    let xs: Vec<u64> = points.iter().map(|&(x, _)| x % p).collect();
    let mut dd: Vec<u64> = points.iter().map(|&(_, y)| y % p).collect();
    // Compute divided differences in-place: dd[j] = f[x_0, ..., x_j]
    for j in 1..m {
        for i in (j..m).rev() {
            let num = sub_mod(dd[i], dd[i - 1], p);
            let den = sub_mod(xs[i], xs[i - j], p);
            let inv = inv_mod(den, p).expect("distinct x coordinates required");
            dd[i] = mul_mod(num, inv, p);
        }
    }
    // Convert Newton form to monomial basis in O(M^2)
    let mut coeffs = vec![0u64; m];
    coeffs[0] = dd[m - 1];
    for k in (0..(m - 1)).rev() {
        // coeffs <- coeffs * (x - xs[k]) + dd[k]
        let neg_xk = if xs[k] == 0 { 0 } else { p - xs[k] };
        let cur_len = m - k;
        for j in (1..cur_len).rev() {
            let prev = coeffs[j - 1];
            let scaled = mul_mod(coeffs[j], neg_xk, p);
            coeffs[j] = add_mod(prev, scaled, p);
        }
        coeffs[0] = add_mod(mul_mod(coeffs[0], neg_xk, p), dd[k], p);
    }
    poly_trim(&mut coeffs);
    let deg = coeffs.len().saturating_sub(1);
    (coeffs, deg)
}
