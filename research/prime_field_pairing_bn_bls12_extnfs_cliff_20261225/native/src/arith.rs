//! Exact zero-dependency 64-bit / 128-bit prime-field arithmetic, primality,
//! factorization, multiplicative order, and regression statistics.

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

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut res = 1u64;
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
    if a == 0 || p <= 1 {
        return None;
    }
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = i128::from(p);
    let mut new_r = i128::from(a % p);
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

/// Deterministic 64-bit Miller-Rabin primality test (exact for all `u64`).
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1_795_265_022];
    'witness: for &a in &BASES {
        let base = a % n;
        if base == 0 {
            continue;
        }
        let mut x = pow_mod(base, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Legendre symbol `(a / p)` for odd prime `p`: returns `0`, `1`, or `-1`.
pub fn legendre_symbol(a: u64, p: u64) -> i8 {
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

/// Tonelli-Shanks square root mod odd prime `p`.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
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
    let mut r = pow_mod(a, (q + 1) >> 1, p);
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

/// Smallest quadratic non-residue in `F_p` (for `p == 3 mod 4`, returns `p - 1` i.e. `-1`).
pub fn canonical_qnr(p: u64) -> u64 {
    if p % 4 == 3 {
        return p - 1;
    }
    let mut d = 2u64;
    while d < p {
        if legendre_symbol(d, p) == -1 {
            return d;
        }
        d += 1;
    }
    panic!("no QNR found mod {p}");
}

/// Complete prime factorization `(prime, exponent)` of `n >= 1` via trial division + Pollard rho.
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut count = 0u32;
    while n & 1 == 0 {
        n >>= 1;
        count += 1;
    }
    if count > 0 {
        out.push((2, count));
    }
    let mut d = 3u64;
    while d <= 100_000 && d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += 2;
    }
    if n > 1 {
        let mut stack = vec![n];
        let mut bigs = Vec::new();
        while let Some(v) = stack.pop() {
            if v == 1 {
                continue;
            }
            if is_prime_u64(v) {
                bigs.push(v);
                continue;
            }
            let f = pollard_rho_factor(v);
            stack.push(f);
            stack.push(v / f);
        }
        bigs.sort_unstable();
        let mut i = 0;
        while i < bigs.len() {
            let p = bigs[i];
            let mut e = 1u32;
            while i + 1 < bigs.len() && bigs[i + 1] == p {
                i += 1;
                e += 1;
            }
            out.push((p, e));
            i += 1;
        }
    }
    out.sort_unstable_by_key(|&(p, _)| p);
    out
}

fn pollard_rho_factor(n: u64) -> u64 {
    if n.is_multiple_of(2) {
        return 2;
    }
    let mut c = 1u64;
    loop {
        let mut x = 2u64;
        let mut y = 2u64;
        let mut d = 1u64;
        while d == 1 {
            x = add_mod(mul_mod(x, x, n), c, n);
            y = add_mod(mul_mod(y, y, n), c, n);
            y = add_mod(mul_mod(y, y, n), c, n);
            let diff = x.abs_diff(y);
            d = gcd_u64(diff, n);
        }
        if d != n {
            return d;
        }
        c += 1;
    }
}

/// Exact multiplicative order `ord_mod(base, modulus)` for prime `modulus` and `gcd(base, modulus) = 1`.
pub fn ord_mod_prime(base: u64, modulus: u64) -> u64 {
    let b = base % modulus;
    assert!(b != 0 && modulus >= 2);
    let mut ord = modulus - 1;
    let factors = factor_u64(ord);
    for (q, e) in factors {
        for _ in 0..e {
            if pow_mod(b, ord / q, modulus) == 1 {
                ord /= q;
            } else {
                break;
            }
        }
    }
    ord
}

/// Evaluate `Phi_k(p) mod r` for `k in {1, 2, 3, 4, 6, 12}`.
pub fn phi_k_mod(k: u32, p: u64, r: u64) -> u64 {
    let pm = p % r;
    let p2 = mul_mod(pm, pm, r);
    let p4 = mul_mod(p2, p2, r);
    match k {
        1 => sub_mod(pm, 1 % r, r),
        2 => add_mod(pm, 1 % r, r),
        3 => add_mod(add_mod(p2, pm, r), 1 % r, r),
        4 => add_mod(p2, 1 % r, r),
        6 => add_mod(sub_mod(p2, pm, r), 1 % r, r),
        12 => add_mod(sub_mod(p4, p2, r), 1 % r, r),
        _ => panic!("unsupported cyclotomic degree {k}"),
    }
}

/// Verify exact embedding degree `ord_r(p) == k` for prime `r` and `k in {2, 3, 4, 6, 12}`.
pub fn verify_exact_embedding_degree(p: u64, r: u64, k: u32) -> (bool, Vec<(u32, bool)>) {
    let pm = p % r;
    let pk_one = pow_mod(pm, u64::from(k), r) == 1;
    let mut proper_div_hits = Vec::new();
    let mut any_proper_hit = false;
    for d in 1..k {
        if k.is_multiple_of(d) {
            let hit = pow_mod(pm, u64::from(d), r) == 1;
            if hit {
                any_proper_hit = true;
            }
            proper_div_hits.push((d, hit));
        }
    }
    let phi_zero = phi_k_mod(k, p, r) == 0;
    (pk_one && !any_proper_hit && phi_zero, proper_div_hits)
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub slope_se: f64,
    pub r2: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    assert!(xs.len() >= 2);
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let dof = (xs.len() as f64 - 2.0).max(1.0);
    let slope_se = (sse / dof / sxx).sqrt();
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        slope,
        intercept,
        slope_se,
        r2,
    }
}

pub fn median_f64(vals: &[f64]) -> f64 {
    let mut v = vals.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}
