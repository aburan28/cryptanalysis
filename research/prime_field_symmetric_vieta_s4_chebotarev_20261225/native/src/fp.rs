#![forbid(unsafe_code)]

use crate::prng::SplitMix64;

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    if s >= u128::from(p) {
        (s - u128::from(p)) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn fp_from_i64(v: i64, p: u64) -> u64 {
    let pi = i128::from(p);
    let r = i128::from(v).rem_euclid(pi);
    r as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64, fmul: &mut u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fp_mul(acc, base, p);
            *fmul += 1;
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul(base, base, p);
            *fmul += 1;
        }
    }
    acc
}

pub fn fp_inv(a: u64, p: u64) -> Option<u64> {
    if a.is_multiple_of(p) {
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

pub fn fp_legendre(a: u64, p: u64) -> i8 {
    let x = a % p;
    if x == 0 {
        return 0;
    }
    let mut dummy = 0u64;
    let r = fp_pow(x, (p - 1) >> 1, p, &mut dummy);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime p. Returns canonical root <= p/2.
pub fn fp_sqrt(n: u64, p: u64, fmul: &mut u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow(n, (p - 1) >> 1, p, fmul) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        let r = fp_pow(n, (p + 1) >> 2, p, fmul);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow(z, (p - 1) >> 1, p, fmul) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p, fmul);
    let mut t = fp_pow(n, q, p, fmul);
    let mut r = fp_pow(n, (q + 1) >> 1, p, fmul);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = fp_mul(t, t, p);
        *fmul += 1;
        while t2 != 1 {
            t2 = fp_mul(t2, t2, p);
            *fmul += 1;
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_mul(b, b, p);
            *fmul += 1;
        }
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
        *fmul += 3;
    }
    Some(r.min(p - r))
}

/// Deterministic Miller-Rabin primality test for u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut r = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        r += 1;
    }
    let mut dummy = 0u64;
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = fp_pow(a, d, n, &mut dummy);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..r {
            x = fp_mul(x, x, n);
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

/// Univariate polynomial over F_p in ascending degree order: c[0] + c[1]*x + ...
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub c: Vec<u64>,
}

impl Poly {
    pub fn new(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        while c.last() == Some(&0) {
            c.pop();
        }
        Self { c }
    }

    pub fn degree(&self) -> isize {
        self.c.len() as isize - 1
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn eval(&self, x: u64, p: u64, fmul: &mut u64) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = fp_add(fp_mul(acc, x, p), coeff, p);
            *fmul += 1;
        }
        acc
    }

    pub fn make_monic(&self, p: u64, fmul: &mut u64) -> Self {
        if self.c.is_empty() {
            return self.clone();
        }
        let lc = *self.c.last().unwrap();
        if lc == 1 {
            return self.clone();
        }
        let inv = fp_inv(lc, p).expect("nonzero lc");
        *fmul += 1;
        let c = self
            .c
            .iter()
            .map(|&v| {
                *fmul += 1;
                fp_mul(v, inv, p)
            })
            .collect();
        Self { c }
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = fp_sub(a, b, p);
        }
        Self::new(out, p)
    }

    pub fn mul(&self, other: &Self, p: u64, fmul: &mut u64) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self { c: vec![] };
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
                let prod = fp_mul(a, b, p);
                *fmul += 1;
                out[i + j] = fp_add(out[i + j], prod, p);
            }
        }
        Self::new(out, p)
    }

    pub fn div_rem(&self, divisor: &Self, p: u64, fmul: &mut u64) -> (Self, Self) {
        assert!(!divisor.is_zero());
        let mut rem = self.c.clone();
        let d_deg = divisor.c.len() - 1;
        let lc_inv = fp_inv(*divisor.c.last().unwrap(), p).unwrap();
        *fmul += 1;
        if rem.len() < divisor.c.len() {
            return (Self { c: vec![] }, Self::new(rem, p));
        }
        let mut quot = vec![0u64; rem.len() - d_deg];
        while rem.len() >= divisor.c.len() {
            let deg_diff = rem.len() - divisor.c.len();
            let lead = *rem.last().unwrap();
            if lead != 0 {
                let q = fp_mul(lead, lc_inv, p);
                *fmul += 1;
                quot[deg_diff] = q;
                for (i, &dc) in divisor.c.iter().enumerate() {
                    let sub = fp_mul(q, dc, p);
                    *fmul += 1;
                    rem[deg_diff + i] = fp_sub(rem[deg_diff + i], sub, p);
                }
            }
            rem.pop();
        }
        (Self::new(quot, p), Self::new(rem, p))
    }

    pub fn rem(&self, divisor: &Self, p: u64, fmul: &mut u64) -> Self {
        self.div_rem(divisor, p, fmul).1
    }

    pub fn gcd(&self, other: &Self, p: u64, fmul: &mut u64) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem(&b, p, fmul);
            a = b;
            b = r;
        }
        a.make_monic(p, fmul)
    }

    pub fn derivative(&self, p: u64, fmul: &mut u64) -> Self {
        if self.c.len() <= 1 {
            return Self { c: vec![] };
        }
        let mut out = Vec::with_capacity(self.c.len() - 1);
        for (i, &coeff) in self.c.iter().enumerate().skip(1) {
            out.push(fp_mul(coeff, (i as u64) % p, p));
            *fmul += 1;
        }
        Self::new(out, p)
    }

    /// Compute base^exp mod modulus over F_p[t].
    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64, fmul: &mut u64) -> Self {
        let mut res = Self::new(vec![1], p);
        let mut base = self.rem(modulus, p, fmul);
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(&base, p, fmul).rem(modulus, p, fmul);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base, p, fmul).rem(modulus, p, fmul);
            }
        }
        res
    }
}

/// Find all distinct roots in F_p of a nonzero polynomial over F_p using Cantor-Zassenhaus.
pub fn poly_distinct_roots(f: &Poly, p: u64, rng: &mut SplitMix64, fmul: &mut u64) -> Vec<u64> {
    if f.degree() <= 0 {
        return vec![];
    }
    let f = f.make_monic(p, fmul);
    if f.degree() == 1 {
        return vec![fp_neg(f.c[0], p)];
    }
    // g = gcd(f, x^p - x)
    let x_poly = Poly::new(vec![0, 1], p);
    let xp = x_poly.pow_mod(p, &f, p, fmul);
    let xp_minus_x = xp.sub(&x_poly, p);
    let g = f.gcd(&xp_minus_x, p, fmul);
    let mut roots = Vec::new();
    split_linear_factors(&g, p, rng, fmul, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    roots
}

fn split_linear_factors(
    g: &Poly,
    p: u64,
    rng: &mut SplitMix64,
    fmul: &mut u64,
    roots: &mut Vec<u64>,
) {
    let deg = g.degree();
    if deg <= 0 {
        return;
    }
    if deg == 1 {
        roots.push(fp_neg(g.c[0], p));
        return;
    }
    if deg == 2 {
        // Monic quadratic t^2 + b*t + c = 0
        let b = g.c[1];
        let c = g.c[0];
        let disc = fp_sub(fp_mul(b, b, p), fp_mul(4 % p, c, p), p);
        *fmul += 2;
        if let Some(s) = fp_sqrt(disc, p, fmul) {
            let inv2 = (p + 1) >> 1;
            let neg_b = fp_neg(b, p);
            let r1 = fp_mul(fp_add(neg_b, s, p), inv2, p);
            let r2 = fp_mul(fp_sub(neg_b, s, p), inv2, p);
            *fmul += 2;
            roots.push(r1);
            if r2 != r1 {
                roots.push(r2);
            }
        }
        return;
    }
    let exp = (p - 1) >> 1;
    let one = Poly::new(vec![1], p);
    loop {
        let a = rng.gen_range(p);
        let shift = Poly::new(vec![a, 1], p);
        let h = shift.pow_mod(exp, g, p, fmul).sub(&one, p);
        let d = g.gcd(&h, p, fmul);
        if d.degree() > 0 && d.degree() < deg {
            let (q, _) = g.div_rem(&d, p, fmul);
            split_linear_factors(&d, p, rng, fmul, roots);
            split_linear_factors(&q, p, rng, fmul, roots);
            return;
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CubicSplit {
    /// (1, 1, 1): 3 distinct linear factors over F_p
    ThreeLinear,
    /// (2, 1): 1 linear factor and 1 irreducible quadratic over F_p
    LinearQuadratic,
    /// (3): irreducible cubic over F_p
    Irreducible,
    /// Repeated root (discriminant == 0 mod p)
    Repeated,
}

/// Classify a monic cubic t^3 + c2*t^2 + c1*t + c0 over F_p and return its distinct roots.
pub fn classify_monic_cubic(
    c0: u64,
    c1: u64,
    c2: u64,
    p: u64,
    rng: &mut SplitMix64,
    fmul: &mut u64,
) -> (CubicSplit, Vec<u64>) {
    let f = Poly::new(vec![c0, c1, c2, 1], p);
    // Check repeated roots via gcd(f, f')
    let df = f.derivative(p, fmul);
    let g_sq = f.gcd(&df, p, fmul);
    let roots = poly_distinct_roots(&f, p, rng, fmul);
    if g_sq.degree() > 0 {
        return (CubicSplit::Repeated, roots);
    }
    let split = match roots.len() {
        3 => CubicSplit::ThreeLinear,
        1 => CubicSplit::LinearQuadratic,
        0 => CubicSplit::Irreducible,
        _ => CubicSplit::Repeated,
    };
    (split, roots)
}
