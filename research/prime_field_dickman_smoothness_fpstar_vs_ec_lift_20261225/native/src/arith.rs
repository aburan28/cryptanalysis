#![forbid(unsafe_code)]

use crate::prng::SplitMix64;

pub const DICKMAN_RHO_2: f64 = 0.306_852_819_440_054_7;
pub const DICKMAN_RHO_3: f64 = 0.048_608_388_291_131_59;
pub const DICKMAN_RHO_4: f64 = 0.004_910_925_647_760_832;

pub fn dickman_rho_exact(u: u32) -> f64 {
    match u {
        1 => 1.0,
        2 => DICKMAN_RHO_2,
        3 => DICKMAN_RHO_3,
        4 => DICKMAN_RHO_4,
        _ => panic!("unsupported u={u}"),
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let m128 = m as u128;
    if s >= m128 {
        (s - m128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        ((a as u128) + (m as u128) - (b as u128)) as u64
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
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

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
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

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) >> 2, p));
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

#[derive(Clone, Debug)]
#[allow(dead_code)]
pub struct SafePrimeGroup {
    pub bits: u32,
    pub p: u64,
    pub q: u64,
    pub g: u64,
}

pub fn find_safe_prime_group(bits: u32, rng: &mut SplitMix64) -> SafePrimeGroup {
    assert!((10..=50).contains(&bits));
    let lo_q = 1u64 << (bits - 2);
    let hi_q = (1u64 << (bits - 1)) - 1;
    let span = hi_q - lo_q + 1;
    let mut q = (lo_q + rng.gen_range(span)) | 1;
    loop {
        if q > hi_q {
            q = lo_q | 1;
        }
        // Safe prime p = 2q + 1 requires q == 5 (mod 6) for q > 3 so p != 0 (mod 3)
        if q % 6 == 5 && is_prime_u64(q) {
            let p = 2 * q + 1;
            if is_prime_u64(p) {
                // Choose a non-trivial pseudorandom generator g = r^2 mod p of G_q
                let g = loop {
                    let r = rng.gen_range_inclusive(3, p - 2);
                    let cand = mul_mod(r, r, p);
                    if cand != 1 && cand != p - 1 && pow_mod(cand, q, p) == 1 {
                        break cand;
                    }
                };
                return SafePrimeGroup { bits, p, q, g };
            }
        }
        q += 2;
    }
}

pub fn primes_up_to(limit: usize) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let mut is_p = vec![true; limit + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= limit {
        if is_p[i] {
            let mut j = i * i;
            while j <= limit {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    is_p.iter()
        .enumerate()
        .filter_map(|(idx, &flag)| if flag { Some(idx as u64) } else { None })
        .collect()
}

pub fn first_n_primes(n: usize) -> Vec<u64> {
    if n == 0 {
        return Vec::new();
    }
    let mut limit = (n * 16).max(64);
    loop {
        let ps = primes_up_to(limit);
        if ps.len() >= n {
            return ps[..n].to_vec();
        }
        limit *= 2;
    }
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

fn pollard_rho_split(n: u64) -> u64 {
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

/// Exact largest prime factor P^+(n) for n >= 1 (returns 1 for n == 1).
pub fn largest_prime_factor(mut n: u64) -> u64 {
    if n <= 1 {
        return 1;
    }
    const SMALL_PRIMES: [u64; 25] = [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
        97,
    ];
    let mut max_p = 1u64;
    for &p in &SMALL_PRIMES {
        if n.is_multiple_of(p) {
            max_p = p;
            while n.is_multiple_of(p) {
                n /= p;
            }
            if n == 1 {
                return max_p;
            }
        }
    }
    let mut stack = vec![n];
    while let Some(v) = stack.pop() {
        if v <= max_p {
            continue;
        }
        if is_prime_u64(v) {
            if v > max_p {
                max_p = v;
            }
        } else {
            let d = pollard_rho_split(v);
            stack.push(d);
            stack.push(v / d);
        }
    }
    max_p
}

/// Exact prime factorization as (prime, exponent) pairs for n >= 1.
pub fn factor_complete(mut n: u64) -> Vec<(u64, u32)> {
    let mut out: Vec<(u64, u32)> = Vec::new();
    if n <= 1 {
        return out;
    }
    const SMALL_PRIMES: [u64; 25] = [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
        97,
    ];
    for &p in &SMALL_PRIMES {
        if n.is_multiple_of(p) {
            let mut e = 0u32;
            while n.is_multiple_of(p) {
                n /= p;
                e += 1;
            }
            out.push((p, e));
        }
    }
    if n > 1 {
        let mut stack = vec![n];
        let mut primes = Vec::new();
        while let Some(v) = stack.pop() {
            if v <= 1 {
                continue;
            }
            if is_prime_u64(v) {
                primes.push(v);
            } else {
                let d = pollard_rho_split(v);
                stack.push(d);
                stack.push(v / d);
            }
        }
        primes.sort_unstable();
        for p in primes {
            if let Some(last) = out.last_mut()
                && last.0 == p
            {
                last.1 += 1;
                continue;
            }
            out.push((p, 1));
        }
    }
    out
}

/// Half-GCD rational reconstruction: given 0 < v < p, finds (neg, num, den)
/// with 1 <= num, den <= sqrt(p) such that v * den == (+num if !neg else -num) (mod p).
/// Returns (neg, num, den, euclid_steps).
pub fn rational_reconstruct(v: u64, p: u64, sqrt_p: u64) -> Option<(bool, u64, u64, u64)> {
    if v == 0 {
        return None;
    }
    let mut r0: i128 = p as i128;
    let mut r1: i128 = v as i128;
    let mut t0: i128 = 0;
    let mut t1: i128 = 1;
    let bound = sqrt_p as i128;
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
    if r1 <= 0 || t1 == 0 {
        return None;
    }
    let neg = t1 < 0;
    let den = t1.unsigned_abs() as u64;
    let num = r1 as u64;
    if num == 0 || den == 0 || num > sqrt_p || den > sqrt_p {
        return None;
    }
    // Verify v * t1 == r1 (mod p): if t1 < 0 then v * (-den) == num => v * den == -num (mod p)
    Some((neg, num, den, steps))
}
