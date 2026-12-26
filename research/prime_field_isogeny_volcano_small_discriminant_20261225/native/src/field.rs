//! Zero-dependency prime-field arithmetic, deterministic PRNG, integer factoring,
//! fundamental-discriminant extraction, and F_p[x] polynomial / Cantor-Zassenhaus roots.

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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
            return 0;
        }
        self.next_u64() % upper
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        (a - b) % p
    } else {
        (p - ((b - a) % p)) % p
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    let r = a % p;
    if r == 0 {
        0
    } else {
        p - r
    }
}

pub fn mod_i128(v: i128, p: u64) -> u64 {
    let pm = i128::from(p);
    let r = v % pm;
    if r < 0 {
        (r + pm) as u64
    } else {
        r as u64
    }
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut res = 1u64;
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
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a);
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
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn legendre(a: u64, p: u64) -> i32 {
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

/// Tonelli-Shanks square root in F_p (p odd prime).
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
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
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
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

/// Exact reduction of a signed base-10 integer string modulo p.
pub fn decimal_mod_p(s: &str, p: u64) -> u64 {
    let bytes = s.as_bytes();
    let (neg, start) = if !bytes.is_empty() && bytes[0] == b'-' {
        (true, 1usize)
    } else {
        (false, 0usize)
    };
    let mut acc: u128 = 0;
    let pm = u128::from(p);
    for &b in &bytes[start..] {
        if b.is_ascii_digit() {
            acc = (acc * 10 + u128::from(b - b'0')) % pm;
        }
    }
    let r = acc as u64;
    if neg {
        mod_neg(r, p)
    } else {
        r
    }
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

/// Exact prime factorization of n >= 1 into sorted (prime, exponent) pairs.
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut c = 0u32;
    while (n & 1) == 0 {
        n >>= 1;
        c += 1;
    }
    if c > 0 {
        out.push((2, c));
    }
    let mut d = 3u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += 2;
        if d > 100_000 && is_prime_u64(n) {
            break;
        }
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

/// Split |Delta_F| = 4p - t^2 > 0 into (f, |d_K|) where -|d_K| is a fundamental
/// imaginary quadratic discriminant and 4p - t^2 = f^2 * |d_K|.
pub fn fundamental_discriminant(delta_abs: u64) -> (u64, u64) {
    let factors = factor_u64(delta_abs);
    let mut f = 1u64;
    let mut sf = 1u64;
    for (q, e) in factors {
        for _ in 0..(e / 2) {
            f *= q;
        }
        if (e & 1) == 1 {
            sf *= q;
        }
    }
    // Negative squarefree integer is -sf.
    // Fundamental discriminant is -sf if -sf == 1 (mod 4) (i.e. sf == 3 (mod 4)),
    // else -4 * sf (absorbing a factor of 2 from f into d_K).
    if sf % 4 == 3 {
        (f, sf)
    } else {
        debug_assert!(f.is_multiple_of(2), "4p - t^2 must satisfy (-delta_abs) == 0 or 1 mod 4");
        (f / 2, 4 * sf)
    }
}

pub fn valuation_u64(mut n: u64, ell: u64) -> u32 {
    if n == 0 || ell <= 1 {
        return 0;
    }
    let mut v = 0u32;
    while n.is_multiple_of(ell) {
        n /= ell;
        v += 1;
    }
    v
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x
}

// ============================================================================
// Dense polynomials over F_p[x] (low-degree first: coeffs[i] * x^i)
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub c: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn constant(v: u64, p: u64) -> Self {
        let v = v % p;
        if v == 0 {
            Self::zero()
        } else {
            Self { c: vec![v] }
        }
    }

    pub fn from_coeffs(mut c: Vec<u64>, p: u64) -> Self {
        for x in &mut c {
            *x %= p;
        }
        while c.last() == Some(&0) {
            c.pop();
        }
        Self { c }
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut r = 0u64;
        for &coeff in self.c.iter().rev() {
            r = mod_add(mod_mul(r, x, p), coeff, p);
        }
        r
    }

    pub fn deriv(&self, p: u64) -> Self {
        if self.c.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.c.len() - 1);
        for (i, &coeff) in self.c.iter().enumerate().skip(1) {
            out.push(mod_mul(i as u64 % p, coeff, p));
        }
        Self::from_coeffs(out, p)
    }

    pub fn monic(&self, p: u64) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = *self.c.last().unwrap();
        let inv = mod_inv(lc, p).expect("nonzero lc in F_p");
        let out = self.c.iter().map(|&v| mod_mul(v, inv, p)).collect();
        Self::from_coeffs(out, p)
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = mod_add(a, b, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = mod_sub(a, b, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn mul(&self, other: &Self, p: u64) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() + other.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.c.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, p), p);
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn div_rem(&self, divisor: &Self, p: u64) -> (Self, Self) {
        assert!(!divisor.is_zero(), "poly division by zero");
        if self.deg() < divisor.deg() {
            return (Self::zero(), self.clone());
        }
        let d_deg = divisor.deg() as usize;
        let inv_lc = mod_inv(*divisor.c.last().unwrap(), p).expect("lc invertible");
        let mut rem = self.c.clone();
        let mut q = vec![0u64; self.c.len() - divisor.c.len() + 1];
        for i in (d_deg..rem.len()).rev() {
            let coeff = rem[i];
            if coeff == 0 {
                continue;
            }
            let factor = mod_mul(coeff, inv_lc, p);
            let shift = i - d_deg;
            q[shift] = factor;
            for (j, &dc) in divisor.c.iter().enumerate() {
                let sub = mod_mul(factor, dc, p);
                rem[shift + j] = mod_sub(rem[shift + j], sub, p);
            }
        }
        (Self::from_coeffs(q, p), Self::from_coeffs(rem, p))
    }

    pub fn gcd(&self, other: &Self, p: u64) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, p);
            a = b;
            b = r;
        }
        a.monic(p)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64) -> Self {
        let mut res = Self::constant(1, p);
        let (_, mut base) = self.div_rem(modulus, p);
        while exp > 0 {
            if (exp & 1) == 1 {
                let (_, r) = res.mul(&base, p).div_rem(modulus, p);
                res = r;
            }
            let (_, r) = base.mul(&base, p).div_rem(modulus, p);
            base = r;
            exp >>= 1;
        }
        res
    }

    /// Computes base^{exp_u128} mod modulus in F_p[x].
    pub fn pow_mod_u128(&self, mut exp: u128, modulus: &Self, p: u64) -> Self {
        let mut res = Self::constant(1, p);
        let (_, mut base) = self.div_rem(modulus, p);
        while exp > 0 {
            if (exp & 1) == 1 {
                let (_, r) = res.mul(&base, p).div_rem(modulus, p);
                res = r;
            }
            let (_, r) = base.mul(&base, p).div_rem(modulus, p);
            base = r;
            exp >>= 1;
        }
        res
    }
}

/// Returns all distinct roots of f in F_p (sorted ascending), using Cantor-Zassenhaus.
pub fn find_roots_fp(f: &Poly, p: u64) -> Vec<u64> {
    if f.deg() <= 0 {
        return Vec::new();
    }
    let x_poly = Poly::from_coeffs(vec![0, 1], p);
    let xp = x_poly.pow_mod(p, f, p);
    let g = f.gcd(&xp.sub(&x_poly, p), p);
    let mut roots = Vec::new();
    let mut stack = vec![g];
    let mut rng = SplitMix64::new(0x517c_c1b7_2722_0a95 ^ p);
    while let Some(cur) = stack.pop() {
        let d = cur.deg();
        if d <= 0 {
            continue;
        }
        if d == 1 {
            // monic x + c0 = 0 => x = -c0
            let r = mod_neg(cur.c[0], p);
            roots.push(r);
            continue;
        }
        // Split cur via gcd(cur, (x + a)^{(p-1)/2} - 1)
        let mut split = false;
        for _ in 0..64 {
            let a = rng.gen_range(p);
            let xa = Poly::from_coeffs(vec![a, 1], p);
            let pw = xa.pow_mod((p - 1) / 2, &cur, p);
            let h = cur.gcd(&pw.sub(&Poly::constant(1, p), p), p);
            if h.deg() > 0 && h.deg() < d {
                let (q, _) = cur.div_rem(&h, p);
                stack.push(h);
                stack.push(q.monic(p));
                split = true;
                break;
            }
        }
        if !split {
            // Fallback for tiny p
            for x in 0..p {
                if cur.eval(x, p) == 0 {
                    roots.push(x);
                }
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Returns all distinct monic irreducible quadratic factors of f in F_p[x]
/// (as well as distinct linear roots). Used to extract cyclic 5-isogeny kernel
/// polynomials of degree 2 from psi_5(x) over F_p.
pub fn find_linear_and_quadratic_factors(f: &Poly, p: u64) -> (Vec<u64>, Vec<Poly>) {
    let roots = find_roots_fp(f, p);
    // Divide out all linear factors (including multiplicities)
    let mut rem = f.monic(p);
    for &r in &roots {
        let lin = Poly::from_coeffs(vec![mod_neg(r, p), 1], p);
        loop {
            let (q, m) = rem.div_rem(&lin, p);
            if m.is_zero() {
                rem = q.monic(p);
            } else {
                break;
            }
        }
    }
    if rem.deg() < 2 {
        return (roots, Vec::new());
    }
    // Extract product of all distinct irreducible quadratic factors:
    // gcd(rem, x^{p^2} - x)
    let x_poly = Poly::from_coeffs(vec![0, 1], p);
    let xp2 = x_poly.pow_mod_u128(u128::from(p) * u128::from(p), &rem, p);
    let g2 = rem.gcd(&xp2.sub(&x_poly, p), p);
    let mut quads = Vec::new();
    let mut stack = vec![g2];
    let mut rng = SplitMix64::new(0x94d0_49bb_1331_11eb ^ p);
    let exp2 = (u128::from(p) * u128::from(p) - 1) / 2;
    while let Some(cur) = stack.pop() {
        let d = cur.deg();
        if d < 2 {
            continue;
        }
        if d == 2 {
            quads.push(cur.monic(p));
            continue;
        }
        for _ in 0..80 {
            let a0 = rng.gen_range(p);
            let a1 = 1 + rng.gen_range(p - 1);
            let rnd = Poly::from_coeffs(vec![a0, a1], p);
            let h0 = cur.gcd(&rnd, p);
            if h0.deg() > 0 && h0.deg() < d {
                let (q, _) = cur.div_rem(&h0, p);
                stack.push(h0.monic(p));
                stack.push(q.monic(p));
                break;
            }
            let pw = rnd.pow_mod_u128(exp2, &cur, p);
            let h = cur.gcd(&pw.sub(&Poly::constant(1, p), p), p);
            if h.deg() > 0 && h.deg() < d {
                let (q, _) = cur.div_rem(&h, p);
                stack.push(h.monic(p));
                stack.push(q.monic(p));
                break;
            }
        }
    }
    (roots, quads)
}
