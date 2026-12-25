//! Deterministic SplitMix64 PRNG, exact F_p arithmetic, primality, factorization,
//! multiplicative order, and univariate polynomial factorization over F_p.

/// Deterministic SplitMix64 PRNG matching `splitmix64-v1`.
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

    pub fn range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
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

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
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
    if a == 0 || p <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    while ((x + 1) as u128) * ((x + 1) as u128) <= n as u128 {
        x += 1;
    }
    x
}

/// Deterministic Miller-Rabin primality test exact for all u64.
pub fn is_prime(n: u64) -> bool {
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
    while d.is_multiple_of(2) {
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

pub fn legendre(a: u64, p: u64) -> i8 {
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

/// Tonelli-Shanks square root modulo odd prime p.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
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
    let mut r = pow_mod(n, q.div_ceil(2), p);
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

/// Return a 4th root of `a` mod odd prime `p`, if one exists.
pub fn fourth_root_mod(a: u64, p: u64) -> Option<u64> {
    let r1 = sqrt_mod(a, p)?;
    if let Some(u) = sqrt_mod(r1, p) {
        return Some(u);
    }
    let r2 = neg_mod(r1, p);
    sqrt_mod(r2, p)
}

/// Prime factorization of n (u64) via trial division (exact, fast for <= 40 bits).
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n < 2 {
        return out;
    }
    let mut cnt = 0u32;
    while n.is_multiple_of(2) {
        n >>= 1;
        cnt += 1;
    }
    if cnt > 0 {
        out.push((2, cnt));
    }
    let mut d = 3u64;
    while d * d <= n {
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
        out.push((n, 1));
    }
    out
}

/// Exact multiplicative order of `a` in (Z / n Z)* where `n` is prime, with full verification.
pub fn mult_order_mod_prime(a: u64, n: u64) -> u64 {
    let a = a % n;
    assert!(a != 0, "zero has no multiplicative order");
    assert!(is_prime(n), "modulus must be prime");
    let factors = factor_u64(n - 1);
    let mut ord = n - 1;
    for &(q, _) in &factors {
        while ord.is_multiple_of(q) && pow_mod(a, ord / q, n) == 1 {
            ord /= q;
        }
    }
    // Exact verification
    assert_eq!(pow_mod(a, ord, n), 1, "order verification failed");
    let ord_factors = factor_u64(ord);
    for &(q, _) in &ord_factors {
        assert_ne!(
            pow_mod(a, ord / q, n),
            1,
            "order minimality verification failed"
        );
    }
    ord
}

/// Dense univariate polynomial over F_p, stored little-endian: c[i] is coeff of x^i.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub p: u64,
    pub c: Vec<u64>,
}

impl PolyFp {
    pub fn new(p: u64, mut c: Vec<u64>) -> Self {
        for v in &mut c {
            *v %= p;
        }
        while c.last() == Some(&0) {
            c.pop();
        }
        Self { p, c }
    }

    pub fn zero(p: u64) -> Self {
        Self { p, c: Vec::new() }
    }

    pub fn one(p: u64) -> Self {
        Self { p, c: vec![1 % p] }
    }

    pub fn x(p: u64) -> Self {
        Self { p, c: vec![0, 1] }
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn deg(&self) -> isize {
        (self.c.len() as isize) - 1
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = add_mod(mul_mod(acc, x, self.p), coeff, self.p);
        }
        acc
    }

    pub fn deriv(&self) -> Self {
        if self.c.len() <= 1 {
            return Self::zero(self.p);
        }
        let mut out = Vec::with_capacity(self.c.len() - 1);
        for i in 1..self.c.len() {
            out.push(mul_mod(self.c[i], (i as u64) % self.p, self.p));
        }
        Self::new(self.p, out)
    }

    pub fn make_monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let lc = *self.c.last().unwrap();
        let inv = inv_mod(lc, self.p).expect("prime field");
        let out = self.c.iter().map(|&v| mul_mod(v, inv, self.p)).collect();
        Self::new(self.p, out)
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = add_mod(a, b, self.p);
        }
        Self::new(self.p, out)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = sub_mod(a, b, self.p);
        }
        Self::new(self.p, out)
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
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
                let prod = mul_mod(a, b, self.p);
                out[i + j] = add_mod(out[i + j], prod, self.p);
            }
        }
        Self::new(self.p, out)
    }

    pub fn scale(&self, s: u64) -> Self {
        let s = s % self.p;
        if s == 0 {
            return Self::zero(self.p);
        }
        Self::new(
            self.p,
            self.c.iter().map(|&v| mul_mod(v, s, self.p)).collect(),
        )
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let p = self.p;
        let mut rem = self.c.clone();
        let d_deg = divisor.c.len() - 1;
        let lc_inv = inv_mod(*divisor.c.last().unwrap(), p).expect("prime field");
        if rem.len() < divisor.c.len() {
            return (Self::zero(p), self.clone());
        }
        let mut q = vec![0u64; rem.len() - d_deg];
        for i in (d_deg..rem.len()).rev() {
            let c = rem[i];
            if c == 0 {
                continue;
            }
            let factor = mul_mod(c, lc_inv, p);
            q[i - d_deg] = factor;
            for j in 0..=d_deg {
                let sub = mul_mod(factor, divisor.c[j], p);
                rem[i - d_deg + j] = sub_mod(rem[i - d_deg + j], sub, p);
            }
        }
        (Self::new(p, q), Self::new(p, rem))
    }

    pub fn rem(&self, divisor: &Self) -> Self {
        self.div_rem(divisor).1
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem(&b);
            a = b;
            b = r;
        }
        a.make_monic()
    }

    pub fn pow_mod(&self, mut exp: u128, modulus: &Self) -> Self {
        let mut acc = Self::one(self.p);
        let mut base = self.rem(modulus);
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(&base).rem(modulus);
            }
            base = base.mul(&base).rem(modulus);
            exp >>= 1;
        }
        acc
    }

    /// Find all distinct roots of `self` in F_p via Cantor-Zassenhaus.
    pub fn roots_fp(&self, rng: &mut SplitMix64) -> Vec<u64> {
        let p = self.p;
        let f = self.make_monic();
        if f.deg() <= 0 {
            return Vec::new();
        }
        let xp = Self::x(p).pow_mod(p as u128, &f);
        let xpmx = xp.sub(&Self::x(p));
        let mut lin = f.gcd(&xpmx);
        let mut roots = Vec::new();
        if lin.deg() <= 0 {
            return roots;
        }
        let mut stack = vec![lin];
        while let Some(cur) = stack.pop() {
            let d = cur.deg();
            if d == 1 {
                roots.push(neg_mod(cur.c[0], p));
                continue;
            }
            if d <= 0 {
                continue;
            }
            loop {
                let a = rng.range(0, p);
                let base = Self::new(p, vec![a, 1]);
                let g1 = base.gcd(&cur);
                if g1.deg() > 0 && g1.deg() < d {
                    let (q, _) = cur.div_rem(&g1);
                    stack.push(g1.make_monic());
                    stack.push(q.make_monic());
                    break;
                }
                let t = base
                    .pow_mod(((p - 1) / 2) as u128, &cur)
                    .sub(&Self::one(p));
                let g = t.gcd(&cur);
                if g.deg() > 0 && g.deg() < d {
                    let (q, _) = cur.div_rem(&g);
                    stack.push(g.make_monic());
                    stack.push(q.make_monic());
                    break;
                }
            }
        }
        // Keep compiler happy about mutable lin binding
        lin = Self::zero(p);
        let _ = lin;
        roots.sort_unstable();
        roots.dedup();
        roots
    }

    /// Find all monic irreducible quadratic factors of `self` over F_p via Cantor-Zassenhaus.
    pub fn irreducible_quad_factors(&self, rng: &mut SplitMix64) -> Vec<PolyFp> {
        let p = self.p;
        let f = self.make_monic();
        if f.deg() < 2 {
            return Vec::new();
        }
        // Remove linear factors first
        let xp = Self::x(p).pow_mod(p as u128, &f);
        let g1 = f.gcd(&xp.sub(&Self::x(p)));
        let (f_nolin, _) = f.div_rem(&g1);
        if f_nolin.deg() < 2 {
            return Vec::new();
        }
        let xp2 = Self::x(p).pow_mod((p as u128) * (p as u128), &f_nolin);
        let g2 = f_nolin.gcd(&xp2.sub(&Self::x(p)));
        if g2.deg() < 2 {
            return Vec::new();
        }
        let mut factors = Vec::new();
        let mut stack = vec![g2.make_monic()];
        let exp = ((p as u128) * (p as u128) - 1) / 2;
        while let Some(cur) = stack.pop() {
            let d = cur.deg();
            if d == 2 {
                factors.push(cur.make_monic());
                continue;
            }
            if d < 2 {
                continue;
            }
            loop {
                let c0 = rng.range(0, p);
                let c1 = rng.range(0, p);
                let c2 = rng.range(1, p);
                let base = Self::new(p, vec![c0, c1, c2]);
                let g_init = base.gcd(&cur);
                if g_init.deg() >= 2 && g_init.deg() < d {
                    let (q, _) = cur.div_rem(&g_init);
                    stack.push(g_init.make_monic());
                    stack.push(q.make_monic());
                    break;
                }
                let t = base.pow_mod(exp, &cur).sub(&Self::one(p));
                let g = t.gcd(&cur);
                if g.deg() >= 2 && g.deg() < d {
                    let (q, _) = cur.div_rem(&g);
                    stack.push(g.make_monic());
                    stack.push(q.make_monic());
                    break;
                }
            }
        }
        factors
    }
}

/// Compute `4p = t^2 + |D| v^2` representation via Cornacchia's algorithm when `D < 0`.
/// Returns `Some((t, v))` with `t >= 0, v > 0` such that `t^2 + d_abs * v^2 = 4*p`.
pub fn cornacchia_4p(p: u64, d_abs: u64) -> Option<(u64, u64)> {
    let p128 = p as u128;
    let d128 = d_abs as u128;
    if d_abs >= 4 * p {
        return None;
    }
    let neg_d = neg_mod(d_abs % p, p);
    let mut x0 = sqrt_mod(neg_d, p)?;
    // We need x0^2 ≡ -d_abs (mod 4p) -> x0 and d_abs must have same parity
    if (x0 & 1) != (d_abs & 1) {
        x0 = p - x0;
    }
    let mut a = 2 * p128;
    let mut b = x0 as u128;
    let limit = (isqrt_u64(4 * p) as u128) + 1;
    while b >= limit {
        let r = a % b;
        a = b;
        b = r;
    }
    let rem = 4 * p128 - b * b;
    if !rem.is_multiple_of(d128) {
        return None;
    }
    let v2 = rem / d128;
    let v = isqrt_u64(v2 as u64) as u128;
    if v * v == v2 && v > 0 {
        Some((b as u64, v as u64))
    } else {
        None
    }
}
