//! Base prime field `F_q` arithmetic with explicit `F_q` multiplication counter (`FPM`),
//! modular arithmetic mod `r`, Tonelli-Shanks square root, univariate polynomial root finding,
//! and deterministic SplitMix64 PRNG.

#[derive(Clone, Copy, Debug, Default)]
pub struct FpmCounter {
    pub muls: u64,
}

impl FpmCounter {
    #[inline]
    pub fn new() -> Self {
        Self { muls: 0 }
    }

    #[inline]
    pub fn tick(&mut self, n: u64) {
        self.muls = self.muls.saturating_add(n);
    }
}

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_mod(&mut self, m: u64) -> u64 {
        self.next_u64() % m
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, q: u64) -> u64 {
    let s = a + b;
    if s >= q { s - q } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, q: u64) -> u64 {
    if a >= b { a - b } else { a + q - b }
}

#[inline]
pub fn fp_neg(a: u64, q: u64) -> u64 {
    if a == 0 { 0 } else { q - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, q: u64, c: &mut FpmCounter) -> u64 {
    c.tick(1);
    ((a as u128 * b as u128) % (q as u128)) as u64
}

#[inline]
#[allow(dead_code)]
pub fn fp_mul_unc(a: u64, b: u64, q: u64) -> u64 {
    ((a as u128 * b as u128) % (q as u128)) as u64
}

#[inline]
pub fn fp_sqr(a: u64, q: u64, c: &mut FpmCounter) -> u64 {
    fp_mul(a, a, q, c)
}

pub fn fp_pow(mut base: u64, mut exp: u64, q: u64, c: &mut FpmCounter) -> u64 {
    let mut res = 1u64;
    base %= q;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, q, c);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(base, q, c);
        }
    }
    res
}

/// F_q inversion via Fermat's little theorem (counted in FPM).
pub fn fp_inv(a: u64, q: u64, c: &mut FpmCounter) -> u64 {
    debug_assert!(a != 0, "inversion of zero in F_q");
    fp_pow(a, q - 2, q, c)
}

/// Uncounted inversion mod arbitrary modulus `m` (extended Euclidean algorithm).
pub fn mod_inv_unc(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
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
        t += m as i128;
    }
    Some(t as u64)
}

#[inline]
pub fn fp_legendre(a: u64, q: u64, c: &mut FpmCounter) -> i8 {
    if a == 0 {
        return 0;
    }
    let v = fp_pow(a, (q - 1) / 2, q, c);
    if v == 1 { 1 } else { -1 }
}

/// Tonelli-Shanks square root in `F_q` (odd prime `q`).
pub fn fp_sqrt(n: u64, q: u64, c: &mut FpmCounter) -> Option<u64> {
    let n = n % q;
    if n == 0 {
        return Some(0);
    }
    if fp_legendre(n, q, c) != 1 {
        return None;
    }
    if q % 4 == 3 {
        return Some(fp_pow(n, (q + 1) / 4, q, c));
    }
    let mut s = 0u64;
    let mut d = q - 1;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_legendre(z, q, c) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut cc = fp_pow(z, d, q, c);
    let mut t = fp_pow(n, d, q, c);
    let mut r = fp_pow(n, d.div_ceil(2), q, c);
    while t != 1 {
        let mut i = 1u64;
        let mut t2 = fp_sqr(t, q, c);
        while t2 != 1 {
            t2 = fp_sqr(t2, q, c);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let mut b = cc;
        for _ in 0..(m - i - 1) {
            b = fp_sqr(b, q, c);
        }
        m = i;
        cc = fp_sqr(b, q, c);
        t = fp_mul(t, cc, q, c);
        r = fp_mul(r, b, q, c);
    }
    Some(r)
}

/// Smallest quadratic non-residue in `F_q` (odd prime `q`).
#[allow(dead_code)]
pub fn smallest_non_square(q: u64) -> u64 {
    let mut c = FpmCounter::new();
    for d in 2..q {
        if fp_legendre(d, q, &mut c) == -1 {
            return d;
        }
    }
    unreachable!("every odd prime has a non-square")
}

/// Univariate polynomial over `F_q`, low-to-high coefficients.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
}

impl PolyFp {
    pub fn trim(mut coeffs: Vec<u64>) -> Self {
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn zero() -> Self {
        Self { coeffs: vec![] }
    }

    pub fn one() -> Self {
        Self { coeffs: vec![1] }
    }

    pub fn x() -> Self {
        Self { coeffs: vec![0, 1] }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> isize {
        self.coeffs.len() as isize - 1
    }

    #[allow(dead_code)]
    pub fn eval(&self, x: u64, q: u64, c: &mut FpmCounter) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul(acc, x, q, c), coeff, q);
        }
        acc
    }

    pub fn monic(&self, q: u64, c: &mut FpmCounter) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let lc = *self.coeffs.last().unwrap();
        if lc == 1 {
            return self.clone();
        }
        let inv = fp_inv(lc, q, c);
        let coeffs = self.coeffs.iter().map(|&a| fp_mul(a, inv, q, c)).collect();
        Self::trim(coeffs)
    }

    #[allow(dead_code)]
    pub fn add(&self, other: &Self, q: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, v) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *v = fp_add(a, b, q);
        }
        Self::trim(out)
    }

    pub fn sub(&self, other: &Self, q: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, v) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *v = fp_sub(a, b, q);
        }
        Self::trim(out)
    }

    pub fn mul(&self, other: &Self, q: u64, c: &mut FpmCounter) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = fp_mul(a, b, q, c);
                out[i + j] = fp_add(out[i + j], prod, q);
            }
        }
        Self::trim(out)
    }

    pub fn div_rem(&self, other: &Self, q: u64, c: &mut FpmCounter) -> (Self, Self) {
        let mut r = self.coeffs.clone();
        let d_b = other.deg();
        assert!(d_b >= 0, "division by zero polynomial");
        let inv_lc = fp_inv(*other.coeffs.last().unwrap(), q, c);
        if (r.len() as isize - 1) < d_b {
            return (Self::zero(), Self::trim(r));
        }
        let q_len = r.len() - other.coeffs.len() + 1;
        let mut quot = vec![0u64; q_len];
        for i in (0..q_len).rev() {
            let lead = r[i + other.coeffs.len() - 1];
            if lead == 0 {
                continue;
            }
            let factor = fp_mul(lead, inv_lc, q, c);
            quot[i] = factor;
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b != 0 {
                    let sub_v = fp_mul(factor, b, q, c);
                    r[i + j] = fp_sub(r[i + j], sub_v, q);
                }
            }
        }
        (Self::trim(quot), Self::trim(r))
    }

    pub fn gcd(mut a: Self, mut b: Self, q: u64, c: &mut FpmCounter) -> Self {
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, q, c);
            a = b;
            b = r;
        }
        a.monic(q, c)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, q: u64, c: &mut FpmCounter) -> Self {
        let mut res = Self::one();
        let (_, mut base) = self.div_rem(modulus, q, c);
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = res.mul(&base, q, c);
                res = prod.div_rem(modulus, q, c).1;
            }
            exp >>= 1;
            if exp > 0 {
                let sq = base.mul(&base, q, c);
                base = sq.div_rem(modulus, q, c).1;
            }
        }
        res
    }

    /// Exact `O(log q)` Cantor-Zassenhaus root finding for all distinct roots in `F_q`.
    pub fn roots_in_fq(&self, q: u64, c: &mut FpmCounter, rng: &mut Rng) -> Vec<u64> {
        if self.is_zero() || self.deg() <= 0 {
            return vec![];
        }
        let f = self.monic(q, c);
        let xq = Self::x().pow_mod(q, &f, q, c);
        let g = Self::gcd(f, xq.sub(&Self::x(), q), q, c);
        let mut roots = Vec::new();
        if g.deg() <= 0 {
            return roots;
        }
        let mut stack = vec![g];
        let half = (q - 1) / 2;
        while let Some(h) = stack.pop() {
            let d = h.deg();
            if d == 1 {
                roots.push(fp_neg(h.coeffs[0], q));
                continue;
            }
            if d == 2 {
                // Monic x^2 + b x + c_0
                let b = h.coeffs[1];
                let c0 = h.coeffs[0];
                let b2 = fp_sqr(b, q, c);
                let four_c = fp_mul(4 % q, c0, q, c);
                let disc = fp_sub(b2, four_c, q);
                if let Some(s) = fp_sqrt(disc, q, c) {
                    let inv2 = fp_inv(2 % q, q, c);
                    let r1 = fp_mul(fp_sub(s, b, q), inv2, q, c);
                    let r2 = fp_mul(fp_sub(fp_neg(s, q), b, q), inv2, q, c);
                    roots.push(r1);
                    if r2 != r1 {
                        roots.push(r2);
                    }
                }
                continue;
            }
            loop {
                let a = rng.next_mod(q);
                let shift = Self::trim(vec![a, 1]);
                let g1 = Self::gcd(h.clone(), shift.clone(), q, c);
                if g1.deg() > 0 && g1.deg() < d {
                    let (q_part, _) = h.div_rem(&g1, q, c);
                    stack.push(g1);
                    stack.push(q_part);
                    break;
                }
                let p = shift.pow_mod(half, &h, q, c).sub(&Self::one(), q);
                let s = Self::gcd(h.clone(), p, q, c);
                if s.deg() > 0 && s.deg() < d {
                    let (q_part, _) = h.div_rem(&s, q, c);
                    stack.push(s);
                    stack.push(q_part);
                    break;
                }
            }
        }
        roots.sort_unstable();
        roots.dedup();
        roots
    }
}

/// Largest prime factor of `n` (trial division, fast for `n <= 10^6`).
pub fn largest_prime_factor(mut n: u64) -> u64 {
    let mut largest = 1u64;
    while n.is_multiple_of(2) {
        largest = 2;
        n /= 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        while n.is_multiple_of(d) {
            largest = d;
            n /= d;
        }
        d += 2;
    }
    if n > 1 {
        largest = n;
    }
    largest
}
