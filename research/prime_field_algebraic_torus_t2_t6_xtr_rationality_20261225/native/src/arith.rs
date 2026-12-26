#![forbid(unsafe_code)]

use crate::prng::SplitMix64;

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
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
        if exp & 1 == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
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

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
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

/// Deterministic Miller-Rabin primality test exact for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &a in &BASES {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

/// Generate a certified torus prime `p = 4*q - 1` in `(2^{bits-1}, 2^bits)`
/// where both `p` and `q` are prime. Automatically satisfies `p == 7 mod 12`
/// (`p == 3 mod 4` and `3 | (p^2 - 1)`), with `|T_2(F_p)| = p + 1 = 4*q`.
pub fn gen_torus_prime(bits: u32, rng: &mut SplitMix64) -> (u64, u64) {
    let lo_p = 1u64 << (bits - 1);
    let hi_p = 1u64 << bits;
    let lo_q = (lo_p + 1).div_ceil(4);
    let hi_q = (hi_p + 1) / 4;
    loop {
        let mut q = rng.gen_in(lo_q, hi_q) | 1;
        // For p = 4q - 1 to be prime (q > 3), we need q == 2 mod 3.
        let rem = q % 3;
        if rem == 0 {
            q += 2;
        } else if rem == 1 {
            q += 4;
        }
        if q >= hi_q || q <= 3 {
            continue;
        }
        if !is_prime_u64(q) {
            continue;
        }
        let p = 4 * q - 1;
        if p > lo_p && p < hi_p && is_prime_u64(p) {
            return (p, q);
        }
    }
}

/// Generate a random odd prime `p` in `(2^{bits-1}, 2^bits)`.
pub fn gen_prime(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = (1u64 << (bits - 1)) | 1;
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_in(lo, hi) | 1;
        if cand > (1u64 << (bits - 1)) && cand < hi && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Square root modulo odd prime `p` via Tonelli-Shanks (fast path for `p == 3 mod 4`).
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
    while q & 1 == 0 {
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

/// Express a prime `ell == 1 mod 4` as `ell = a^2 + b^2` with `a > b > 0`
/// using Cornacchia's algorithm (exact, deterministic).
pub fn cornacchia_two_squares(ell: u64) -> (u64, u64, u64) {
    debug_assert!(ell % 4 == 1 && is_prime_u64(ell));
    let r0 = sqrt_mod_prime(ell - 1, ell).expect("sqrt(-1) exists mod 1 mod 4 prime");
    let r = if r0 > ell / 2 { ell - r0 } else { r0 };
    let limit = isqrt_u64(ell);
    let mut a = ell;
    let mut b = r;
    while b > limit {
        let rem = a % b;
        a = b;
        b = rem;
    }
    let rem_sq = ell - b * b;
    let c = isqrt_u64(rem_sq);
    debug_assert_eq!(b * b + c * c, ell);
    let (hi, lo) = if b > c { (b, c) } else { (c, b) };
    let r_ell = mul_mod(hi, inv_mod(lo, ell).expect("lo invertible"), ell);
    debug_assert_eq!(mul_mod(r_ell, r_ell, ell), ell - 1);
    (hi, lo, r_ell)
}

/// Half-GCD 2D Gauss-reduced basis for the projective Cayley lattice
/// `L(t, p) = {(u, c) in Z^2 : u == c * t (mod p)}`.
/// Returns two consecutive short basis vectors `(u1, c1)` and `(u2, c2)` plus step count.
pub fn half_gcd_cayley_basis(t: u64, p: u64) -> ((i64, i64), (i64, i64), u64) {
    let t = t % p;
    if t == 0 {
        return ((0, 1), (p as i64, 0), 1);
    }
    let bound = isqrt_u64(p) as i128;
    let mut r0: i128 = p as i128;
    let mut r1: i128 = t as i128;
    let mut t0: i128 = 0;
    let mut t1: i128 = 1;
    let mut steps = 0u64;
    while r1 > bound {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
        steps += 1;
    }
    let v1 = (r1 as i64, t1 as i64);
    let v2 = if r1 > 0 {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        steps += 1;
        let n0 = r0 * r0 + t0 * t0;
        let n2 = r2 * r2 + t2 * t2;
        if r2 > 0 && n2 < n0 {
            (r2 as i64, t2 as i64)
        } else {
            (r0 as i64, t0 as i64)
        }
    } else {
        (r0 as i64, t0 as i64)
    };
    (v1, v2, steps.max(1))
}

/// Half-GCD projective Cayley lift: given `t in [0, p-1]`, returns `(u, c, steps)`
/// such that `u == c * t (mod p)`, `c >= 1`, `gcd(|u|, c) == 1`, and `u^2 + c^2 < 2*p`
/// (usually `<= 1.155*p`), minimizing `u^2 + c^2` over the short Euclidean convergents.
pub fn half_gcd_cayley_lift(t: u64, p: u64) -> (i64, u64, u64) {
    let ((u1, c1), (u2, c2), steps) = half_gcd_cayley_basis(t, p);
    let n1 = (u1 as i128) * (u1 as i128) + (c1 as i128) * (c1 as i128);
    let n2 = (u2 as i128) * (u2 as i128) + (c2 as i128) * (c2 as i128);
    let (bu, bc) = if c2 != 0 && n2 < n1 { (u2, c2) } else { (u1, c1) };
    if bc > 0 {
        (bu, bc as u64, steps)
    } else {
        (-bu, (-bc) as u64, steps)
    }
}

/// Sieve primes up to `limit` (inclusive).
pub fn sieve_primes(limit: usize) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let mut is_comp = vec![false; limit + 1];
    let mut primes = Vec::new();
    for i in 2..=limit {
        if !is_comp[i] {
            primes.push(i as u64);
            let mut m = i.saturating_mul(i);
            while m <= limit {
                is_comp[m] = true;
                m += i;
            }
        }
    }
    primes
}

/// Exact Pollard-rho (Brent) factor finder for u64.
fn pollard_rho_factor(n: u64) -> u64 {
    if n.is_multiple_of(2) {
        return 2;
    }
    if n.is_multiple_of(3) {
        return 3;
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

/// Exact prime factorization of `n` (sorted ascending, with multiplicity).
pub fn factor_u64(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    const SMALL: [u64; 25] = [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83,
        89, 97,
    ];
    for &p in &SMALL {
        while n.is_multiple_of(p) {
            out.push(p);
            n /= p;
        }
    }
    let mut stack = Vec::new();
    if n > 1 {
        stack.push(n);
    }
    while let Some(v) = stack.pop() {
        if v <= 1 {
            continue;
        }
        if is_prime_u64(v) {
            out.push(v);
        } else {
            let d = pollard_rho_factor(v);
            stack.push(d);
            stack.push(v / d);
        }
    }
    out.sort_unstable();
    out
}

/// Fast check whether `n` is `bound`-smooth (`P^+(n) <= bound`) using a precomputed prime list
/// up to `bound` when `bound` is modest, or exact factorization fallback.
pub fn is_smooth_u64(mut n: u64, bound: u64, small_primes: &[u64]) -> bool {
    if n <= 1 {
        return true;
    }
    if bound < 2 {
        return false;
    }
    for &p in small_primes {
        if p > bound {
            break;
        }
        while n.is_multiple_of(p) {
            n /= p;
        }
        if n == 1 {
            return true;
        }
        if (p as u128) * (p as u128) > n as u128 {
            return n <= bound;
        }
    }
    if n <= bound {
        return true;
    }
    // Fallback if small_primes didn't reach bound.
    let factors = factor_u64(n);
    factors.last().copied().unwrap_or(1) <= bound
}

/// Exact multiplicative order of `a` modulo prime `n_mod` (`ord_{n_mod}(a)`).
pub fn mult_order_mod_prime(a: u64, n_mod: u64) -> u64 {
    let a = a % n_mod;
    if a == 0 {
        return 0;
    }
    let mut ord = n_mod - 1;
    let mut factors = factor_u64(ord);
    factors.dedup();
    for p in factors {
        while ord.is_multiple_of(p) && pow_mod(a, ord / p, n_mod) == 1 {
            ord /= p;
        }
    }
    ord
}

/// Evaluate cyclotomic polynomial `Phi_n(p) mod m` for `n in {1, 2, 3, 4, 6, 12}`
/// without overflow using exact u128 modular arithmetic.
pub fn cyclotomic_mod(n: u32, p: u64, m: u64) -> u64 {
    let pm = p % m;
    let p2 = mul_mod(pm, pm, m);
    let p4 = mul_mod(p2, p2, m);
    match n {
        1 => sub_mod(pm, 1 % m, m),
        2 => add_mod(pm, 1 % m, m),
        3 => add_mod(add_mod(p2, pm, m), 1 % m, m),
        4 => add_mod(p2, 1 % m, m),
        6 => add_mod(sub_mod(p2, pm, m), 1 % m, m),
        12 => add_mod(sub_mod(p4, p2, m), 1 % m, m),
        _ => panic!("unsupported cyclotomic degree {n}"),
    }
}

/// Ordinary least squares slope, intercept, standard error of slope, and 95% CI half-width.
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> (f64, f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let df = (xs.len().saturating_sub(2)).max(1) as f64;
    let se = if sxx > 0.0 {
        (sse / df / sxx).sqrt()
    } else {
        0.0
    };
    (slope, intercept, se, 1.96 * se)
}
