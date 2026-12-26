use crate::prng::SplitMix64;

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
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
    if m == 0 {
        return None;
    }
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

/// Deterministic Miller-Rabin primality test exact for all 64-bit unsigned integers.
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
    let d = (n - 1) >> (n - 1).trailing_zeros();
    let s = (n - 1).trailing_zeros();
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

/// Legendre symbol (a / p) for odd prime p: returns 0, 1, or -1.
pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = pow_mod(a, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root modulo odd prime p.
pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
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

/// Exact CRT combination for coprime moduli p and q.
pub fn crt_pair(rp: u64, p: u64, rq: u64, q: u64) -> u64 {
    let p_inv_q = inv_mod(p % q, q).expect("p and q must be coprime");
    let diff = sub_mod(rq % q, rp % q, q);
    let k = mul_mod(diff, p_inv_q, q);
    ((rp as u128) + (p as u128) * (k as u128)) as u64
}

/// Generate a random prime of exact bit-length `bits` (optional `mod4 == 3`).
pub fn random_prime_bits(rng: &mut SplitMix64, bits: u32, require_blum: bool) -> u64 {
    assert!((4..=62).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let mut cand = rng.gen_range_inclusive(lo, hi) | 1;
        if require_blum {
            cand |= 3;
        }
        if cand <= hi && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Generate a balanced Blum modulus M = p * q of exact bit-length `bits` (p != q, p = q = 3 mod 4).
pub fn random_blum_modulus(rng: &mut SplitMix64, bits: u32) -> (u64, u64, u64) {
    assert!((16..=60).contains(&bits));
    let lo_m = 1u64 << (bits - 1);
    let hi_m = (1u64 << bits) - 1;
    let p_bits = bits / 2;
    let q_bits = bits - p_bits;
    loop {
        let p = random_prime_bits(rng, p_bits, true);
        let q = random_prime_bits(rng, q_bits, true);
        if p == q {
            continue;
        }
        let m128 = (p as u128) * (q as u128);
        if m128 >= (lo_m as u128) && m128 <= (hi_m as u128) {
            let (p_small, q_large) = if p < q { (p, q) } else { (q, p) };
            return (m128 as u64, p_small, q_large);
        }
    }
}

// =============================================================================
// Univariate polynomial arithmetic over F_p[x] (little-endian: c[i] * x^i)
// =============================================================================

pub fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

pub fn poly_deg(a: &[u64]) -> isize {
    (a.len() as isize) - 1
}

pub fn poly_make_monic(a: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    if let Some(&lc) = r.last() {
        if lc != 1 {
            let inv = inv_mod(lc, p).expect("nonzero leading coeff in F_p");
            for c in &mut r {
                *c = mul_mod(*c, inv, p);
            }
        }
    }
    r
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut r = vec![0u64; n];
    for (i, slot) in r.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        *slot = sub_mod(av, bv, p);
    }
    poly_trim(&mut r);
    r
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut r = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            r[i + j] = add_mod(r[i + j], mul_mod(ai, bj, p), p);
        }
    }
    poly_trim(&mut r);
    r
}

pub fn poly_div_rem(a: &[u64], b: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    assert!(!b.is_empty(), "division by zero polynomial");
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let db = b.len() - 1;
    let inv_lc = inv_mod(b[db], p).expect("b leading coeff nonzero");
    if rem.len() < b.len() {
        return (Vec::new(), rem);
    }
    let mut q = vec![0u64; rem.len() - b.len() + 1];
    while rem.len() >= b.len() {
        let shift = rem.len() - b.len();
        let coeff = mul_mod(*rem.last().unwrap(), inv_lc, p);
        q[shift] = coeff;
        for (i, &bi) in b.iter().enumerate() {
            let sub = mul_mod(coeff, bi, p);
            rem[shift + i] = sub_mod(rem[shift + i], sub, p);
        }
        poly_trim(&mut rem);
    }
    poly_trim(&mut q);
    (q, rem)
}

pub fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    poly_div_rem(a, b, p).1
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = poly_make_monic(a, p);
    let mut y = poly_make_monic(b, p);
    while !y.is_empty() {
        let r = poly_rem(&x, &y, p);
        x = y;
        y = poly_make_monic(&r, p);
    }
    poly_make_monic(&x, p)
}

pub fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = poly_rem(base, modulus, p);
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = poly_rem(&poly_mul(&acc, &b, p), modulus, p);
        }
        b = poly_rem(&poly_mul(&b, &b, p), modulus, p);
        exp >>= 1;
    }
    acc
}

#[cfg(test)]
pub fn poly_eval(f: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in f.iter().rev() {
        acc = add_mod(mul_mod(acc, x, p), c, p);
    }
    acc
}

/// Compute g(x) = gcd(f(x), x^p - x) over F_p[x] without knowing any group order.
pub fn poly_rational_root_factor(f: &[u64], p: u64) -> Vec<u64> {
    let f_monic = poly_make_monic(f, p);
    if f_monic.len() <= 1 {
        return f_monic;
    }
    let xp = poly_pow_mod(&[0, 1], p, &f_monic, p);
    let xp_minus_x = poly_sub(&xp, &[0, 1], p);
    poly_gcd(&f_monic, &xp_minus_x, p)
}

/// Split a square-free product of distinct F_p-linear factors using Cantor-Zassenhaus.
fn cz_split(g: &[u64], p: u64, rng: &mut SplitMix64, out: &mut Vec<u64>) {
    let deg = poly_deg(g);
    if deg <= 0 {
        return;
    }
    if deg == 1 {
        let root = sub_mod(0, g[0], p);
        out.push(root);
        return;
    }
    let exp = (p - 1) / 2;
    loop {
        let a = rng.gen_range(p);
        // Compute (x + a)^((p-1)/2) - 1 mod g
        let h = poly_pow_mod(&[a, 1], exp, g, p);
        let h_minus_1 = poly_sub(&h, &[1], p);
        let d = poly_gcd(g, &h_minus_1, p);
        let dd = poly_deg(&d);
        if dd > 0 && dd < deg {
            let (q, rem) = poly_div_rem(g, &d, p);
            debug_assert!(rem.is_empty());
            cz_split(&d, p, rng, out);
            cz_split(&poly_make_monic(&q, p), p, rng, out);
            return;
        }
    }
}

/// Find all distinct F_p-rational roots of f(x) via gcd(f, x^p - x) + Cantor-Zassenhaus.
pub fn poly_roots_fp(f: &[u64], p: u64, rng: &mut SplitMix64) -> (usize, Vec<u64>) {
    let g = poly_rational_root_factor(f, p);
    let deg = poly_deg(&g).max(0) as usize;
    let mut roots = Vec::with_capacity(deg);
    cz_split(&g, p, rng, &mut roots);
    roots.sort_unstable();
    (deg, roots)
}

/// Compute the discriminant of a monic cubic x^3 + c2*x^2 + c1*x + c0 mod p.
/// Delta = 18*c2*c1*c0 - 4*c2^3*c0 + c2^2*c1^2 - 4*c1^3 - 27*c0^2 (mod p).
pub fn cubic_discriminant(c0: u64, c1: u64, c2: u64, p: u64) -> u64 {
    let c2_2 = mul_mod(c2, c2, p);
    let c2_3 = mul_mod(c2_2, c2, p);
    let c1_2 = mul_mod(c1, c1, p);
    let c1_3 = mul_mod(c1_2, c1, p);
    let c0_2 = mul_mod(c0, c0, p);

    let t1 = mul_mod(18 % p, mul_mod(c2, mul_mod(c1, c0, p), p), p);
    let t2 = mul_mod(4 % p, mul_mod(c2_3, c0, p), p);
    let t3 = mul_mod(c2_2, c1_2, p);
    let t4 = mul_mod(4 % p, c1_3, p);
    let t5 = mul_mod(27 % p, c0_2, p);

    let pos = add_mod(t1, t3, p);
    let neg = add_mod(t2, add_mod(t4, t5, p), p);
    sub_mod(pos, neg, p)
}
