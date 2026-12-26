//! Exact prime-field F_p arithmetic, deterministic PRNG, primality, and F_p[X] polynomials.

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
    pub fn range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        if hi_excl <= lo {
            return lo;
        }
        lo + (self.next_u64() % (hi_excl - lo))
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
        a + (p - b)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    res
}

/// Extended Euclidean modular inverse mod `m` (returns `None` if gcd != 1).
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t): (i128, i128) = (0, 1);
    let (mut r, mut new_r): (i128, i128) = (m as i128, a as i128);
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

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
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
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    let bases = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'witness: for &a in &bases {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a % n, d, n);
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

/// Returns Legendre symbol (a/p) in {-1, 0, +1} for odd prime p.
pub fn legendre(a: u64, p: u64) -> i32 {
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

/// Tonelli-Shanks square root mod odd prime p.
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
        return Some(pow_mod(n, (p + 1) >> 2, p));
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
    let mut r = pow_mod(n, (q + 1) >> 1, p);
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

/// Trial factorization for u64 integers (fast for <= 32-bit orders).
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut c = 0u32;
    while n.is_multiple_of(2) {
        n >>= 1;
        c += 1;
    }
    if c > 0 {
        out.push((2, c));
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

/// Count proper prime-power subfields F_q subsetneq F_{p^n} for a field of size `q_size`.
/// For prime `p`, returns `(1, 0)` meaning extension degree n=1 and 0 proper subfields.
pub fn field_extension_info(q_size: u64) -> (u32, u32) {
    let factors = factor_u64(q_size);
    if factors.len() != 1 {
        return (0, 0);
    }
    let n = factors[0].1;
    let mut proper_subfields = 0u32;
    for d in 1..n {
        if n.is_multiple_of(d) {
            proper_subfields += 1;
        }
    }
    (n, proper_subfields)
}

/// Dense polynomial over F_p[X], normalized so trailing zeros are trimmed.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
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
        while c.last().copied() == Some(0) {
            c.pop();
        }
        Self { c }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    /// Degree of polynomial (-1 for zero polynomial).
    #[inline]
    pub fn deg(&self) -> i32 {
        (self.c.len() as i32) - 1
    }

    #[inline]
    pub fn coeff(&self, i: usize) -> u64 {
        self.c.get(i).copied().unwrap_or(0)
    }

    #[inline]
    pub fn lead(&self) -> u64 {
        self.c.last().copied().unwrap_or(0)
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &ci in self.c.iter().rev() {
            acc = add_mod(mul_mod(acc, x, p), ci, p);
        }
        acc
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = add_mod(self.coeff(i), other.coeff(i), p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = sub_mod(self.coeff(i), other.coeff(i), p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn neg(&self, p: u64) -> Self {
        let out = self.c.iter().map(|&x| neg_mod(x, p)).collect();
        Self::from_coeffs(out, p)
    }

    pub fn scale(&self, s: u64, p: u64) -> Self {
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let out = self.c.iter().map(|&x| mul_mod(x, s, p)).collect();
        Self { c: out }
    }

    pub fn mul(&self, other: &Self, p: u64) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() + other.c.len() - 1];
        for (i, &ai) in self.c.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in other.c.iter().enumerate() {
                if bj == 0 {
                    continue;
                }
                out[i + j] = add_mod(out[i + j], mul_mod(ai, bj, p), p);
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn monic(&self, p: u64) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv = inv_mod(self.lead(), p).expect("nonzero lead mod prime");
        self.scale(inv, p)
    }

    pub fn div_rem(&self, divisor: &Self, p: u64) -> (Self, Self) {
        assert!(!divisor.is_zero(), "polynomial division by zero");
        if self.deg() < divisor.deg() {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.c.clone();
        let d_deg = divisor.c.len() - 1;
        let inv_lead = inv_mod(divisor.lead(), p).expect("nonzero lead mod prime");
        let mut q = vec![0u64; self.c.len() - d_deg];
        for i in (d_deg..self.c.len()).rev() {
            let coef = rem[i];
            if coef == 0 {
                continue;
            }
            let factor = mul_mod(coef, inv_lead, p);
            q[i - d_deg] = factor;
            for j in 0..=d_deg {
                let prod = mul_mod(factor, divisor.c[j], p);
                rem[i - d_deg + j] = sub_mod(rem[i - d_deg + j], prod, p);
            }
        }
        (Self::from_coeffs(q, p), Self::from_coeffs(rem, p))
    }

    pub fn rem(&self, divisor: &Self, p: u64) -> Self {
        self.div_rem(divisor, p).1
    }

    pub fn div_exact(&self, divisor: &Self, p: u64) -> Self {
        let (q, r) = self.div_rem(divisor, p);
        debug_assert!(r.is_zero(), "div_exact had nonzero remainder");
        q
    }

    pub fn gcd(&self, other: &Self, p: u64) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem(&b, p);
            a = b;
            b = r;
        }
        a.monic(p)
    }

    /// Extended Euclidean algorithm: returns monic `(g, s, t)` with `s*self + t*other = g`.
    pub fn xgcd(&self, other: &Self, p: u64) -> (Self, Self, Self) {
        let mut r0 = self.clone();
        let mut r1 = other.clone();
        let mut s0 = Self::constant(1, p);
        let mut s1 = Self::zero();
        let mut t0 = Self::zero();
        let mut t1 = Self::constant(1, p);
        while !r1.is_zero() {
            let (q, r2) = r0.div_rem(&r1, p);
            let s2 = s0.sub(&q.mul(&s1, p), p);
            let t2 = t0.sub(&q.mul(&t1, p), p);
            r0 = r1;
            r1 = r2;
            s0 = s1;
            s1 = s2;
            t0 = t1;
            t1 = t2;
        }
        if r0.is_zero() {
            return (Self::zero(), Self::zero(), Self::zero());
        }
        let inv = inv_mod(r0.lead(), p).expect("nonzero lead mod prime");
        (r0.scale(inv, p), s0.scale(inv, p), t0.scale(inv, p))
    }

    pub fn derivative(&self, p: u64) -> Self {
        if self.c.len() <= 1 {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() - 1];
        for i in 1..self.c.len() {
            out[i - 1] = mul_mod(self.c[i], (i as u64) % p, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn is_squarefree(&self, p: u64) -> bool {
        if self.deg() <= 0 {
            return false;
        }
        let d = self.derivative(p);
        self.gcd(&d, p).deg() == 0
    }

    /// Compute `base^exp mod modulus` in F_p[X].
    pub fn pow_mod_poly(base: &Self, mut exp: u64, modulus: &Self, p: u64) -> Self {
        let mut res = Self::constant(1, p);
        let mut b = base.rem(modulus, p);
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(&b, p).rem(modulus, p);
            }
            b = b.mul(&b, p).rem(modulus, p);
            exp >>= 1;
        }
        res
    }

    /// Find all roots in F_p (with multiplicities) of a monic polynomial `u(X)` if it splits
    /// completely over F_p. Returns `Some(roots)` iff `u(X)` splits completely into linear
    /// factors over F_p. Uses direct formula for deg <= 2 and Cantor-Zassenhaus / gcd for deg 3.
    pub fn split_roots_complete(&self, p: u64, rng: &mut Rng) -> Option<Vec<u64>> {
        let d = self.deg();
        if d <= 0 {
            return Some(Vec::new());
        }
        let u = self.monic(p);
        if d == 1 {
            return Some(vec![neg_mod(u.coeff(0), p)]);
        }
        if d == 2 {
            // X^2 + b X + c = 0
            let b = u.coeff(1);
            let c = u.coeff(0);
            let disc = sub_mod(mul_mod(b, b, p), mul_mod(4 % p, c, p), p);
            let s = sqrt_mod(disc, p)?;
            let inv2 = inv_mod(2, p)?;
            let r1 = mul_mod(sub_mod(s, b, p), inv2, p);
            let r2 = mul_mod(sub_mod(neg_mod(s, p), b, p), inv2, p);
            return Some(vec![r1, r2]);
        }
        // Check if u splits completely over F_p: first check X^p == X mod u_rad,
        // or directly check if gcd(X^p - X, u) has same degree as u / gcd(u, u').
        // Even simpler for small degree (d <= 3): extract squarefree part / check repeated roots.
        let mut roots = Vec::with_capacity(d as usize);
        let mut cur = u;
        let x_poly = Poly::from_coeffs(vec![0, 1], p);

        // First peel any repeated roots via gcd(cur, cur')
        while cur.deg() > 0 {
            let g_rep = cur.gcd(&cur.derivative(p), p);
            let sqfree = cur.div_exact(&g_rep, p);
            // Check whether sqfree splits completely over F_p: X^p == X mod sqfree
            let xp = Poly::pow_mod_poly(&x_poly, p, &sqfree, p);
            if xp != x_poly.rem(&sqfree, p) {
                return None;
            }
            // Factor sqfree completely via Cantor-Zassenhaus (deg <= 3)
            let mut stack = vec![sqfree];
            let mut layer_roots = Vec::new();
            while let Some(f) = stack.pop() {
                let fd = f.deg();
                if fd == 1 {
                    layer_roots.push(neg_mod(f.coeff(0), p));
                } else if fd == 2 {
                    let sub = f.split_roots_complete(p, rng)?;
                    layer_roots.extend(sub);
                } else {
                    // Cantor-Zassenhaus split for odd prime p
                    let exp = (p - 1) >> 1;
                    let mut split_done = false;
                    for _ in 0..64 {
                        let a = rng.range(0, p);
                        let lin = Poly::from_coeffs(vec![a, 1], p);
                        let h = Poly::pow_mod_poly(&lin, exp, &f, p)
                            .sub(&Poly::constant(1, p), p);
                        let g = f.gcd(&h, p);
                        if g.deg() > 0 && g.deg() < fd {
                            let q = f.div_exact(&g, p);
                            stack.push(g);
                            stack.push(q);
                            split_done = true;
                            break;
                        }
                    }
                    if !split_done {
                        return None;
                    }
                }
            }
            for r in layer_roots {
                roots.push(r);
            }
            cur = g_rep;
        }
        Some(roots)
    }
}

/// Ordinary Least Squares slope + 95% two-sided t-interval (using normal/t critical value).
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len().min(ys.len());
    assert!(n >= 3, "need at least 3 points for OLS CI");
    let nf = n as f64;
    let mx: f64 = xs[..n].iter().sum::<f64>() / nf;
    let my: f64 = ys[..n].iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ys[i] - (intercept + slope * xs[i]);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = if sxx > 0.0 && df > 0.0 {
        (sse / df / sxx).sqrt()
    } else {
        0.0
    };
    // Exact 97.5% Student-t critical values for common df, asymptotic 1.96 for large df.
    let t_crit = match n - 2 {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=15 => 2.160,
        16..=25 => 2.086,
        26..=40 => 2.042,
        41..=80 => 1.995,
        _ => 1.960,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
        n,
    }
}
