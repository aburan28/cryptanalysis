//! Exact F_p field arithmetic, primality, polynomial root counting, and SplitMix64 PRNG.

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

    pub fn range_u64(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let pu = u128::from(p);
    (if s >= pu { s - pu } else { s }) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    // Extended Euclidean algorithm in i128
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a % p);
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

/// Deterministic Tonelli-Shanks square root modulo odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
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

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
pub fn is_prime_u64(n: u64) -> bool {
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
    let witnesses = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &witnesses {
        let a = a % n;
        if a == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

// --- Univariate polynomial arithmetic over F_p (for exact torsion root counting) ---

fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = mod_sub(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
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
            out[i + j] = mod_add(out[i + j], mod_mul(av, bv, p), p);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_rem(a: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    if m.is_empty() {
        return r;
    }
    let deg_m = m.len() - 1;
    let inv_lead = mod_inv(m[deg_m], p).expect("monic/nonzero lead coeff");
    while r.len() > deg_m {
        let deg_r = r.len() - 1;
        let factor = mod_mul(r[deg_r], inv_lead, p);
        let shift = deg_r - deg_m;
        for (i, &mv) in m.iter().enumerate() {
            let sub = mod_mul(factor, mv, p);
            r[shift + i] = mod_sub(r[shift + i], sub, p);
        }
        poly_trim(&mut r);
    }
    r
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim(&mut x);
    poly_trim(&mut y);
    while !y.is_empty() {
        let r = poly_rem(&x, &y, p);
        x = y;
        y = r;
    }
    if let Some(&lead) = x.last() {
        if lead != 1 {
            let inv = mod_inv(lead, p).expect("nonzero lead");
            for c in &mut x {
                *c = mod_mul(*c, inv, p);
            }
        }
    }
    x
}

pub fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut b = poly_rem(base, modulus, p);
    while exp > 0 {
        if (exp & 1) == 1 {
            res = poly_rem(&poly_mul(&res, &b, p), modulus, p);
        }
        b = poly_rem(&poly_mul(&b, &b, p), modulus, p);
        exp >>= 1;
    }
    res
}

/// Exact gcd(x^p - x, f(x)) over F_p[x]; its degree equals the number of distinct F_p-roots of f.
pub fn poly_fp_roots_gcd(f: &[u64], p: u64) -> Vec<u64> {
    let x_poly = vec![0u64, 1u64];
    let xp = poly_pow_mod(&x_poly, p, f, p);
    let xp_minus_x = poly_sub(&xp, &x_poly, p);
    poly_gcd(&xp_minus_x, f, p)
}

/// Find all F_p-roots of a polynomial f of degree <= 4 via Cantor-Zassenhaus splitting of gcd(x^p-x, f).
pub fn poly_find_fp_roots(f: &[u64], p: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let g = poly_fp_roots_gcd(f, p);
    let mut roots = Vec::new();
    if g.len() <= 1 {
        return roots;
    }
    let mut stack = vec![g];
    while let Some(cur) = stack.pop() {
        let deg = cur.len() - 1;
        if deg == 0 {
            continue;
        }
        if deg == 1 {
            // c_0 + c_1 * x = 0 => x = -c_0 / c_1
            let r = mod_mul(mod_neg(cur[0], p), mod_inv(cur[1], p).unwrap(), p);
            roots.push(r);
            continue;
        }
        loop {
            let a = rng.range_u64(0, p);
            let lin = vec![a, 1u64];
            let h = poly_pow_mod(&lin, (p - 1) / 2, &cur, p);
            let h_minus_1 = poly_sub(&h, &[1u64], p);
            let d = poly_gcd(&h_minus_1, &cur, p);
            if d.len() > 1 && d.len() < cur.len() {
                // Divide cur by d
                let q = poly_exact_div(&cur, &d, p);
                stack.push(d);
                stack.push(q);
                break;
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

fn poly_exact_div(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let deg_b = b.len() - 1;
    let inv_lead = mod_inv(b[deg_b], p).expect("nonzero lead");
    let mut q = vec![0u64; r.len().saturating_sub(deg_b)];
    while r.len() > deg_b {
        let deg_r = r.len() - 1;
        let factor = mod_mul(r[deg_r], inv_lead, p);
        let shift = deg_r - deg_b;
        q[shift] = factor;
        for (i, &bv) in b.iter().enumerate() {
            let sub = mod_mul(factor, bv, p);
            r[shift + i] = mod_sub(r[shift + i], sub, p);
        }
        poly_trim(&mut r);
    }
    debug_assert!(r.is_empty());
    poly_trim(&mut q);
    q
}
