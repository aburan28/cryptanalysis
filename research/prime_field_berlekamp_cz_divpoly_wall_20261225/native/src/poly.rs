#![forbid(unsafe_code)]

use crate::fp::{add_mod, inv_mod_c, mul_mod_c, neg_mod, sub_mod};
use crate::prng::SplitMix64;

/// Dense polynomial over F_p in ascending degree order: coeffs[i] is coeff of X^i.
/// Invariant: trailing zeros are stripped; zero polynomial is empty vec `vec![]`.
pub type Poly = Vec<u64>;

#[inline]
pub fn poly_trim(a: &mut Poly) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

#[inline]
pub fn poly_deg(a: &[u64]) -> isize {
    if a.is_empty() { -1 } else { (a.len() - 1) as isize }
}

pub fn poly_one() -> Poly {
    vec![1]
}

pub fn poly_x() -> Poly {
    vec![0, 1]
}

pub fn poly_add(a: &[u64], b: &[u64], p: u64) -> Poly {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        *slot = add_mod(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Poly {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        *slot = sub_mod(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_scale(a: &[u64], c: u64, p: u64, fmuls: &mut u64) -> Poly {
    let c = c % p;
    if c == 0 || a.is_empty() {
        return Vec::new();
    }
    if c == 1 {
        return a.to_vec();
    }
    let mut out = Vec::with_capacity(a.len());
    for &v in a {
        out.push(mul_mod_c(v, c, p, fmuls));
    }
    poly_trim(&mut out);
    out
}

/// Fast exact schoolbook multiplication over F_p with deferred u128 accumulation
/// (counts every exact nonzero-degree pair multiply in `fmuls`).
pub fn poly_mul(a: &[u64], b: &[u64], p: u64, fmuls: &mut u64) -> Poly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut acc = vec![0u128; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        let av128 = av as u128;
        for (j, &bv) in b.iter().enumerate() {
            if bv == 0 {
                continue;
            }
            acc[i + j] += av128 * (bv as u128);
            *fmuls += 1;
        }
    }
    let p128 = p as u128;
    let mut out: Poly = acc.into_iter().map(|v| (v % p128) as u64).collect();
    poly_trim(&mut out);
    out
}

pub fn poly_make_monic(a: &[u64], p: u64, fmuls: &mut u64) -> Poly {
    if a.is_empty() {
        return Vec::new();
    }
    let lc = *a.last().unwrap();
    if lc == 1 {
        return a.to_vec();
    }
    let inv = inv_mod_c(lc, p, fmuls).expect("nonzero lc over prime field");
    poly_scale(a, inv, p, fmuls)
}

pub fn poly_div_rem(a: &[u64], b: &[u64], p: u64, fmuls: &mut u64) -> (Poly, Poly) {
    assert!(!b.is_empty(), "polynomial division by zero");
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let deg_b = b.len() - 1;
    if rem.len() <= deg_b {
        return (Vec::new(), rem);
    }
    let lc_b = b[deg_b];
    let inv_lc = if lc_b == 1 {
        1
    } else {
        inv_mod_c(lc_b, p, fmuls).expect("prime field")
    };
    let mut q = vec![0u64; rem.len() - deg_b];
    for i in (deg_b..rem.len()).rev() {
        let c = rem[i];
        if c == 0 {
            continue;
        }
        let factor = if inv_lc == 1 {
            c
        } else {
            mul_mod_c(c, inv_lc, p, fmuls)
        };
        q[i - deg_b] = factor;
        let offset = i - deg_b;
        for j in 0..=deg_b {
            if b[j] == 0 {
                continue;
            }
            let prod = mul_mod_c(factor, b[j], p, fmuls);
            rem[offset + j] = sub_mod(rem[offset + j], prod, p);
        }
    }
    poly_trim(&mut q);
    poly_trim(&mut rem);
    (q, rem)
}

pub fn poly_rem(a: &[u64], b: &[u64], p: u64, fmuls: &mut u64) -> Poly {
    poly_div_rem(a, b, p, fmuls).1
}

pub fn poly_mul_mod(a: &[u64], b: &[u64], m: &[u64], p: u64, fmuls: &mut u64) -> Poly {
    let prod = poly_mul(a, b, p, fmuls);
    poly_rem(&prod, m, p, fmuls)
}

pub fn poly_pow_mod(base: &[u64], mut exp: u64, m: &[u64], p: u64, fmuls: &mut u64) -> Poly {
    if m.len() <= 1 {
        return Vec::new();
    }
    let mut res = poly_one();
    let mut b = poly_rem(base, m, p, fmuls);
    while exp > 0 {
        if exp & 1 == 1 {
            res = poly_mul_mod(&res, &b, m, p, fmuls);
        }
        exp >>= 1;
        if exp > 0 {
            b = poly_mul_mod(&b, &b, m, p, fmuls);
        }
    }
    res
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64, fmuls: &mut u64) -> Poly {
    let mut u = a.to_vec();
    let mut v = b.to_vec();
    poly_trim(&mut u);
    poly_trim(&mut v);
    while !v.is_empty() {
        let r = poly_rem(&u, &v, p, fmuls);
        u = v;
        v = r;
    }
    poly_make_monic(&u, p, fmuls)
}

pub fn poly_deriv(a: &[u64], p: u64) -> Poly {
    if a.len() <= 1 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(a.len() - 1);
    for (i, &c) in a.iter().enumerate().skip(1) {
        let v = ((i as u128 * c as u128) % (p as u128)) as u64;
        out.push(v);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_eval(a: &[u64], x: u64, p: u64, fmuls: &mut u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = add_mod(mul_mod_c(acc, x, p, fmuls), c, p);
    }
    acc
}

pub fn poly_is_sqfree(f: &[u64], p: u64, fmuls: &mut u64) -> bool {
    let df = poly_deriv(f, p);
    if df.is_empty() {
        return false;
    }
    poly_deg(&poly_gcd(f, &df, p, fmuls)) == 0
}

/// Exact Berlekamp d x d Frobenius matrix Q_{i,j} = [X^j](X^{i*p} mod f) for monic f of deg d.
/// Returns (Q_rows, trace_Q_mod_p).
pub fn berlekamp_frobenius_matrix(f: &[u64], p: u64, fmuls: &mut u64) -> (Vec<Vec<u64>>, u64) {
    let d = f.len().saturating_sub(1);
    assert!(d >= 1);
    let mut q = vec![vec![0u64; d]; d];
    q[0][0] = 1;
    let xp = poly_pow_mod(&poly_x(), p, f, p, fmuls);
    let mut cur = poly_one();
    for row in q.iter_mut().skip(1) {
        cur = poly_mul_mod(&cur, &xp, f, p, fmuls);
        for (j, &c) in cur.iter().enumerate() {
            row[j] = c;
        }
    }
    let mut tr = 0u64;
    for (i, row) in q.iter().enumerate() {
        tr = add_mod(tr, row[i], p);
    }
    (q, tr)
}

/// Exact basis of ker(Q^T - I) over F_p via Gaussian elimination (RREF).
/// Every basis polynomial v satisfies v(X)^p == v(X) mod f(X).
pub fn berlekamp_kernel_basis(q: &[Vec<u64>], p: u64, fmuls: &mut u64) -> Vec<Poly> {
    let d = q.len();
    // Form A = Q^T - I
    let mut a = vec![vec![0u64; d]; d];
    for (i, q_row) in q.iter().enumerate() {
        for (j, &qij) in q_row.iter().enumerate() {
            a[j][i] = if i == j { sub_mod(qij, 1, p) } else { qij };
        }
    }
    let mut pivot_col_for_row = vec![None; d];
    let mut is_pivot_col = vec![false; d];
    let mut r = 0usize;
    for col in 0..d {
        let mut piv = None;
        for (row_idx, row) in a.iter().enumerate().skip(r) {
            if row[col] != 0 {
                piv = Some(row_idx);
                break;
            }
        }
        let Some(piv_row) = piv else { continue };
        a.swap(r, piv_row);
        let inv = inv_mod_c(a[r][col], p, fmuls).expect("nonzero pivot");
        if inv != 1 {
            for val in a[r].iter_mut().skip(col) {
                if *val != 0 {
                    *val = mul_mod_c(*val, inv, p, fmuls);
                }
            }
        }
        for row_idx in 0..d {
            if row_idx == r || a[row_idx][col] == 0 {
                continue;
            }
            let factor = a[row_idx][col];
            a[row_idx][col] = 0;
            let piv_slice: Vec<u64> = a[r][(col + 1)..d].to_vec();
            for (dst, &arv) in a[row_idx][(col + 1)..d].iter_mut().zip(piv_slice.iter()) {
                if arv != 0 {
                    let prod = mul_mod_c(factor, arv, p, fmuls);
                    *dst = sub_mod(*dst, prod, p);
                }
            }
        }
        pivot_col_for_row[r] = Some(col);
        is_pivot_col[col] = true;
        r += 1;
    }

    let mut basis = Vec::with_capacity(d - r);
    for (free_col, &piv_flag) in is_pivot_col.iter().enumerate() {
        if piv_flag {
            continue;
        }
        let mut v = vec![0u64; d];
        v[free_col] = 1;
        for row_idx in 0..r {
            if let Some(pcol) = pivot_col_for_row[row_idx] {
                if a[row_idx][free_col] != 0 {
                    v[pcol] = neg_mod(a[row_idx][free_col], p);
                }
            }
        }
        poly_trim(&mut v);
        basis.push(v);
    }
    basis
}

/// Apply precomputed Frobenius matrix Q to polynomial h (deg < d): returns h(X)^p mod f(X).
pub fn apply_frobenius_matrix(h: &[u64], q: &[Vec<u64>], p: u64, fmuls: &mut u64) -> Poly {
    let d = q.len();
    let mut acc = vec![0u128; d];
    for (i, &hi) in h.iter().enumerate() {
        if hi == 0 {
            continue;
        }
        let hi128 = hi as u128;
        for (j, &qij) in q[i].iter().enumerate() {
            if qij != 0 {
                acc[j] += hi128 * (qij as u128);
                *fmuls += 1;
            }
        }
    }
    let p128 = p as u128;
    let mut out: Poly = acc.into_iter().map(|v| (v % p128) as u64).collect();
    poly_trim(&mut out);
    out
}

/// Exact Berlekamp factorization of a monic square-free polynomial over F_p[X] (odd prime p).
/// Returns (sorted_monic_irreducibles, dim_ker, trace_Q).
pub fn berlekamp_factor_sqfree(
    f_in: &[u64],
    p: u64,
    rng: &mut SplitMix64,
    fmuls: &mut u64,
) -> (Vec<Poly>, usize, u64) {
    let f = poly_make_monic(f_in, p, fmuls);
    let d = poly_deg(&f);
    assert!(d >= 1);
    let (q, trace_q) = berlekamp_frobenius_matrix(&f, p, fmuls);
    let basis = berlekamp_kernel_basis(&q, p, fmuls);
    let r = basis.len();
    if r == 1 {
        return (vec![f], 1, trace_q);
    }

    let half_pm1 = (p - 1) >> 1;
    let mut factors = vec![f];
    while factors.len() < r {
        // Random F_p-linear combination of kernel basis vectors + random constant
        let mut h = vec![rng.next_range(p)];
        for v in &basis {
            let coeff = rng.next_range(p);
            if coeff != 0 {
                let scaled = poly_scale(v, coeff, p, fmuls);
                h = poly_add(&h, &scaled, p);
            }
        }
        poly_trim(&mut h);
        if poly_deg(&h) <= 0 {
            continue;
        }
        let mut next_factors = Vec::with_capacity(factors.len() + 2);
        for g in factors {
            if poly_deg(&g) <= 1 {
                next_factors.push(g);
                continue;
            }
            let hr = poly_rem(&h, &g, p, fmuls);
            if poly_deg(&hr) <= 0 {
                next_factors.push(g);
                continue;
            }
            let g0 = poly_gcd(&g, &hr, p, fmuls);
            let (g_rem, split0) = if poly_deg(&g0) > 0 && poly_deg(&g0) < poly_deg(&g) {
                let (q_div, _) = poly_div_rem(&g, &g0, p, fmuls);
                next_factors.push(g0);
                (q_div, true)
            } else {
                (g, false)
            };
            if poly_deg(&g_rem) <= 1 {
                next_factors.push(g_rem);
                continue;
            }
            let hr2 = if split0 { poly_rem(&h, &g_rem, p, fmuls) } else { hr };
            let hp = poly_pow_mod(&hr2, half_pm1, &g_rem, p, fmuls);
            let hp_m1 = poly_sub(&hp, &poly_one(), p);
            let g1 = poly_gcd(&g_rem, &hp_m1, p, fmuls);
            if poly_deg(&g1) > 0 && poly_deg(&g1) < poly_deg(&g_rem) {
                let (g2, _) = poly_div_rem(&g_rem, &g1, p, fmuls);
                next_factors.push(g1);
                next_factors.push(g2);
            } else {
                next_factors.push(g_rem);
            }
        }
        factors = next_factors;
    }
    for fac in &mut factors {
        *fac = poly_make_monic(fac, p, fmuls);
    }
    factors.sort();
    (factors, r, trace_q)
}

/// Distinct-degree factorization (DDF) of a monic square-free polynomial over F_p[X].
/// Returns Vec<(product_of_deg_i_factors, i)>.
pub fn cz_ddf(f_in: &[u64], p: u64, fmuls: &mut u64) -> Vec<(Poly, usize)> {
    let mut f_curr = poly_make_monic(f_in, p, fmuls);
    let mut h = poly_x();
    let mut i = 1usize;
    let mut out = Vec::new();
    while poly_deg(&f_curr) >= (2 * i) as isize {
        h = poly_pow_mod(&h, p, &f_curr, p, fmuls);
        let diff = poly_sub(&h, &poly_x(), p);
        let g = poly_gcd(&diff, &f_curr, p, fmuls);
        if poly_deg(&g) > 0 {
            out.push((g.clone(), i));
            let (q_div, _) = poly_div_rem(&f_curr, &g, p, fmuls);
            f_curr = poly_make_monic(&q_div, p, fmuls);
            h = poly_rem(&h, &f_curr, p, fmuls);
        }
        i += 1;
    }
    if poly_deg(&f_curr) > 0 {
        let d_rem = poly_deg(&f_curr) as usize;
        out.push((f_curr, d_rem));
    }
    out
}

/// Fast degree partition extraction using precomputed Berlekamp Frobenius matrix Q.
/// Returns sorted degree partition Vec<usize> (e.g., [1, 4, 4] for F_3).
pub fn ddf_degree_partition_via_q(f_in: &[u64], q: &[Vec<u64>], p: u64, fmuls: &mut u64) -> Vec<usize> {
    let mut f_curr = f_in.to_vec();
    let mut h = poly_x(); // represents X^{p^i} mod f_in
    let mut i = 1usize;
    let mut degs = Vec::new();
    while poly_deg(&f_curr) >= (2 * i) as isize {
        h = apply_frobenius_matrix(&h, q, p, fmuls);
        let h_mod = poly_rem(&h, &f_curr, p, fmuls);
        let diff = poly_sub(&h_mod, &poly_x(), p);
        let g = poly_gcd(&diff, &f_curr, p, fmuls);
        let dg = poly_deg(&g);
        if dg > 0 {
            let count = (dg as usize) / i;
            for _ in 0..count {
                degs.push(i);
            }
            let (q_div, _) = poly_div_rem(&f_curr, &g, p, fmuls);
            f_curr = poly_make_monic(&q_div, p, fmuls);
        }
        i += 1;
    }
    if poly_deg(&f_curr) > 0 {
        degs.push(poly_deg(&f_curr) as usize);
    }
    degs.sort_unstable();
    degs
}

/// Compute a^{(p^deg_i - 1)/2} mod g without BigInt using
/// (p^i - 1)/2 = ((p-1)/2) * (1 + p + p^2 + ... + p^{i-1}).
fn pow_half_pi_minus_1_mod(
    a: &[u64],
    deg_i: usize,
    g: &[u64],
    p: u64,
    fmuls: &mut u64,
) -> Poly {
    let half_pm1 = (p - 1) >> 1;
    let mut u = poly_pow_mod(a, half_pm1, g, p, fmuls);
    let mut acc = u.clone();
    for _ in 1..deg_i {
        u = poly_pow_mod(&u, p, g, p, fmuls);
        acc = poly_mul_mod(&acc, &u, g, p, fmuls);
    }
    acc
}

/// Equal-degree factorization (EDF) via Cantor-Zassenhaus over F_p[X] (odd prime p).
pub fn cz_edf(
    g_in: &[u64],
    deg_i: usize,
    p: u64,
    rng: &mut SplitMix64,
    fmuls: &mut u64,
) -> Vec<Poly> {
    let g = poly_make_monic(g_in, p, fmuls);
    let dg = poly_deg(&g) as usize;
    if dg == deg_i {
        return vec![g];
    }
    let target_count = dg / deg_i;
    let mut factors = vec![g];
    while factors.len() < target_count {
        let mut next_factors = Vec::with_capacity(factors.len() + 2);
        for h in factors {
            let dh = poly_deg(&h) as usize;
            if dh == deg_i {
                next_factors.push(h);
                continue;
            }
            // Random non-constant polynomial a of degree < dh
            let mut a = vec![0u64; dh];
            for coeff in &mut a {
                *coeff = rng.next_range(p);
            }
            poly_trim(&mut a);
            if poly_deg(&a) <= 0 {
                next_factors.push(h);
                continue;
            }
            let g0 = poly_gcd(&a, &h, p, fmuls);
            if poly_deg(&g0) > 0 && poly_deg(&g0) < dh as isize {
                let (h2, _) = poly_div_rem(&h, &g0, p, fmuls);
                next_factors.push(g0);
                next_factors.push(poly_make_monic(&h2, p, fmuls));
                continue;
            }
            let b = pow_half_pi_minus_1_mod(&a, deg_i, &h, p, fmuls);
            let bm1 = poly_sub(&b, &poly_one(), p);
            let g1 = poly_gcd(&bm1, &h, p, fmuls);
            if poly_deg(&g1) > 0 && poly_deg(&g1) < dh as isize {
                let (h2, _) = poly_div_rem(&h, &g1, p, fmuls);
                next_factors.push(g1);
                next_factors.push(poly_make_monic(&h2, p, fmuls));
            } else {
                next_factors.push(h);
            }
        }
        factors = next_factors;
    }
    for fac in &mut factors {
        *fac = poly_make_monic(fac, p, fmuls);
    }
    factors.sort();
    factors
}

/// Full Cantor-Zassenhaus factorization (DDF + EDF) of monic square-free polynomial over F_p[X].
pub fn cz_factor_sqfree(
    f_in: &[u64],
    p: u64,
    rng: &mut SplitMix64,
    fmuls: &mut u64,
) -> Vec<Poly> {
    let ddf = cz_ddf(f_in, p, fmuls);
    let mut all = Vec::new();
    for (g, deg_i) in ddf {
        let mut edf_res = cz_edf(&g, deg_i, p, rng, fmuls);
        all.append(&mut edf_res);
    }
    all.sort();
    all
}

/// Fast F_p-root finder via Cantor-Zassenhaus: g_1 = gcd(X^p - X, f), then EDF at deg = 1.
/// When f has a unique F_p-root, returns immediately after g_1 with zero EDF iterations.
pub fn cz_fp_roots(f_in: &[u64], p: u64, rng: &mut SplitMix64, fmuls: &mut u64) -> Vec<u64> {
    let f = poly_make_monic(f_in, p, fmuls);
    if poly_deg(&f) <= 0 {
        return Vec::new();
    }
    let xp = poly_pow_mod(&poly_x(), p, &f, p, fmuls);
    let diff = poly_sub(&xp, &poly_x(), p);
    let g1 = poly_gcd(&diff, &f, p, fmuls);
    let dg = poly_deg(&g1);
    if dg <= 0 {
        return Vec::new();
    }
    if dg == 1 {
        let root = neg_mod(g1[0], p);
        return vec![root];
    }
    let lin_factors = cz_edf(&g1, 1, p, rng, fmuls);
    let mut roots: Vec<u64> = lin_factors.into_iter().map(|lf| neg_mod(lf[0], p)).collect();
    roots.sort_unstable();
    roots
}

/// Generate a random monic irreducible polynomial of exact degree d over F_p.
pub fn random_irreducible_poly(d: usize, p: u64, rng: &mut SplitMix64) -> Poly {
    assert!(d >= 1);
    let mut dummy_fmuls = 0u64;
    loop {
        let mut f = vec![0u64; d + 1];
        f[d] = 1;
        for c in f.iter_mut().take(d) {
            *c = rng.next_range(p);
        }
        if d > 1 && f[0] == 0 {
            continue;
        }
        if !poly_is_sqfree(&f, p, &mut dummy_fmuls) {
            continue;
        }
        let ddf = cz_ddf(&f, p, &mut dummy_fmuls);
        if ddf.len() == 1 && ddf[0].1 == d {
            return f;
        }
    }
}

/// Multiply a slice of polynomials together (monic product verification).
pub fn poly_product(polys: &[Poly], p: u64, fmuls: &mut u64) -> Poly {
    let mut acc = poly_one();
    for g in polys {
        acc = poly_mul(&acc, g, p, fmuls);
    }
    acc
}
