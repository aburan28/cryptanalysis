/// Deterministic SplitMix64 PRNG and exact prime-field F_p / F_p[x] arithmetic.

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
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let pm = u128::from(p);
    if s >= pm {
        (s - pm) as u64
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
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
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

/// Returns +1 for quadratic residue, -1 for non-residue, 0 for 0.
pub fn legendre(a: u64, p: u64) -> i8 {
    let v = a % p;
    if v == 0 {
        return 0;
    }
    let r = pow_mod(v, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let n = a % p;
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
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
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
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_add(1).saturating_mul(x.saturating_add(1)) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

// =========================================================================
// Univariate Polynomials over F_p (ascending degree: coeffs[i] * x^i)
// =========================================================================

pub fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

pub fn poly_deg(a: &[u64]) -> isize {
    (a.len() as isize) - 1
}

pub fn poly_add(a: &[u64], b: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = add_mod(av, bv, p);
        *ops += 1;
    }
    poly_trim(&mut out);
    out
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = sub_mod(av, bv, p);
        *ops += 1;
    }
    poly_trim(&mut out);
    out
}

pub fn poly_neg(a: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    *ops += a.len() as u64;
    a.iter().map(|&c| neg_mod(c, p)).collect()
}

pub fn poly_scale(a: &[u64], s: u64, p: u64, ops: &mut u64) -> Vec<u64> {
    if s == 0 || a.is_empty() {
        return Vec::new();
    }
    *ops += a.len() as u64;
    let mut out: Vec<u64> = a.iter().map(|&c| mul_mod(c, s, p)).collect();
    poly_trim(&mut out);
    out
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let prod = mul_mod(ai, bj, p);
            out[i + j] = add_mod(out[i + j], prod, p);
            *ops += 2;
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_div_rem(a: &[u64], b: &[u64], p: u64, ops: &mut u64) -> (Vec<u64>, Vec<u64>) {
    assert!(!b.is_empty(), "polynomial division by zero");
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let db = b.len() - 1;
    if rem.len() < b.len() {
        return (Vec::new(), rem);
    }
    let inv_lc = inv_mod(b[db], p).expect("nonzero leading coeff");
    *ops += 10;
    let q_len = rem.len() - db;
    let mut q = vec![0u64; q_len];
    for shift in (0..q_len).rev() {
        let idx = shift + db;
        if idx >= rem.len() {
            continue;
        }
        let coeff = rem[idx];
        if coeff == 0 {
            continue;
        }
        let qk = mul_mod(coeff, inv_lc, p);
        q[shift] = qk;
        *ops += 1;
        for j in 0..=db {
            let prod = mul_mod(qk, b[j], p);
            rem[shift + j] = sub_mod(rem[shift + j], prod, p);
            *ops += 2;
        }
    }
    poly_trim(&mut q);
    poly_trim(&mut rem);
    (q, rem)
}

pub fn poly_rem(a: &[u64], b: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    poly_div_rem(a, b, p, ops).1
}

pub fn poly_make_monic(a: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    if a.is_empty() {
        return Vec::new();
    }
    let lc = *a.last().unwrap();
    if lc == 1 {
        return a.to_vec();
    }
    let inv_lc = inv_mod(lc, p).expect("invertible leading coeff");
    *ops += 10;
    poly_scale(a, inv_lc, p, ops)
}

pub fn poly_eval(a: &[u64], x: u64, p: u64, ops: &mut u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = add_mod(mul_mod(acc, x, p), c, p);
        *ops += 2;
    }
    acc
}

pub fn poly_deriv(a: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    if a.len() <= 1 {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() - 1];
    for (i, &c) in a.iter().enumerate().skip(1) {
        out[i - 1] = mul_mod(c, (i as u64) % p, p);
        *ops += 1;
    }
    poly_trim(&mut out);
    out
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim(&mut x);
    poly_trim(&mut y);
    while !y.is_empty() {
        let r = poly_rem(&x, &y, p, ops);
        x = y;
        y = r;
    }
    poly_make_monic(&x, p, ops)
}

/// Returns (g, s, t) with g monic and s*a + t*b = g.
pub fn poly_ext_gcd(a: &[u64], b: &[u64], p: u64, ops: &mut u64) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
    let mut r0 = a.to_vec();
    let mut r1 = b.to_vec();
    poly_trim(&mut r0);
    poly_trim(&mut r1);
    let mut s0 = vec![1u64];
    let mut s1: Vec<u64> = Vec::new();
    let mut t0: Vec<u64> = Vec::new();
    let mut t1 = vec![1u64];
    while !r1.is_empty() {
        let (q, r2) = poly_div_rem(&r0, &r1, p, ops);
        let qs1 = poly_mul(&q, &s1, p, ops);
        let s2 = poly_sub(&s0, &qs1, p, ops);
        let qt1 = poly_mul(&q, &t1, p, ops);
        let t2 = poly_sub(&t0, &qt1, p, ops);
        r0 = r1;
        r1 = r2;
        s0 = s1;
        s1 = s2;
        t0 = t1;
        t1 = t2;
    }
    if r0.is_empty() {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let lc = *r0.last().unwrap();
    if lc != 1 {
        let inv_lc = inv_mod(lc, p).expect("nonzero lc");
        *ops += 10;
        r0 = poly_scale(&r0, inv_lc, p, ops);
        s0 = poly_scale(&s0, inv_lc, p, ops);
        t0 = poly_scale(&t0, inv_lc, p, ops);
    }
    (r0, s0, t0)
}

/// Computes base(x)^exp mod m(x) over F_p.
pub fn poly_pow_mod(base: &[u64], mut exp: u64, m: &[u64], p: u64, ops: &mut u64) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut b = poly_rem(base, m, p, ops);
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = poly_mul(&res, &b, p, ops);
            res = poly_rem(&prod, m, p, ops);
        }
        let sq = poly_mul(&b, &b, p, ops);
        b = poly_rem(&sq, m, p, ops);
        exp >>= 1;
    }
    res
}

/// Checks if monic polynomial u(x) splits completely into distinct linear factors over F_p.
pub fn poly_splits_distinct_fp(u: &[u64], p: u64, ops: &mut u64) -> bool {
    let d = poly_deg(u);
    if d <= 0 {
        return true;
    }
    if d == 1 {
        return true;
    }
    let x_poly = vec![0u64, 1u64];
    let xp = poly_pow_mod(&x_poly, p, u, p, ops);
    xp == x_poly
}

/// Extracts all distinct F_p roots of a squarefree splitting monic polynomial u(x) via Cantor-Zassenhaus.
pub fn poly_split_roots(
    u: &[u64],
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut u64,
) -> Vec<u64> {
    let mut roots = Vec::new();
    let mut stack = vec![poly_make_monic(u, p, ops)];
    while let Some(cur) = stack.pop() {
        let d = poly_deg(&cur);
        if d <= 0 {
            continue;
        }
        if d == 1 {
            roots.push(neg_mod(cur[0], p));
            continue;
        }
        if d == 2 {
            // x^2 + b x + c = 0
            let b = cur[1];
            let c = cur[0];
            let disc = sub_mod(mul_mod(b, b, p), mul_mod(4 % p, c, p), p);
            *ops += 5;
            if let Some(sq) = sqrt_mod(disc, p) {
                let inv2 = inv_mod(2, p).unwrap();
                let r1 = mul_mod(sub_mod(sq, b, p), inv2, p);
                let r2 = mul_mod(sub_mod(neg_mod(sq, p), b, p), inv2, p);
                *ops += 15;
                roots.push(r1);
                if r2 != r1 {
                    roots.push(r2);
                }
            }
            continue;
        }
        // Cantor-Zassenhaus split for deg >= 3
        let mut split_done = false;
        for _ in 0..64 {
            let a = rng.gen_range(p);
            let lin = vec![a, 1u64];
            let mut h = poly_pow_mod(&lin, (p - 1) / 2, &cur, p, ops);
            h = poly_sub(&h, &[1u64], p, ops);
            let g = poly_gcd(&cur, &h, p, ops);
            let dg = poly_deg(&g);
            if dg > 0 && dg < d {
                let (q, rem) = poly_div_rem(&cur, &g, p, ops);
                debug_assert!(rem.is_empty());
                stack.push(poly_make_monic(&g, p, ops));
                stack.push(poly_make_monic(&q, p, ops));
                split_done = true;
                break;
            }
        }
        if !split_done {
            // Deterministic fallback for tiny p
            for x in 0..p {
                if poly_eval(&cur, x, p, ops) == 0 {
                    roots.push(x);
                }
            }
        }
    }
    roots.sort_unstable();
    roots
}

/// Builds prod_i (x - x_i)^{mult_i} over F_p.
pub fn poly_from_roots(roots_mult: &[(u64, usize)], p: u64, ops: &mut u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    for &(x0, mult) in roots_mult {
        let lin = [neg_mod(x0, p), 1u64];
        for _ in 0..mult {
            acc = poly_mul(&acc, &lin, p, ops);
        }
    }
    acc
}
