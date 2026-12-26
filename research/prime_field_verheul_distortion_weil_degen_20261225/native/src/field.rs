//! Exact zero-dependency finite-field arithmetic over F_p, F_{p^2}, and F_{p^3},
//! deterministic Miller-Rabin primality, SplitMix64 PRNG, and integer utilities.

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
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (if s >= p as u128 { s - p as u128 } else { s }) as u64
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
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u128, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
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
        t += p as i128;
    }
    Some(t as u64)
}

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
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &witnesses {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow(a % n, d as u128, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, ((p - 1) / 2) as u128, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root in F_p.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, ((p + 1) / 4) as u128, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q as u128, p);
    let mut t = mod_pow(a, q as u128, p);
    let mut r = mod_pow(a, q.div_ceil(2) as u128, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u128 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

pub fn smallest_qnr(p: u64) -> u64 {
    if p % 4 == 3 {
        return p - 1; // -1 is QNR => F_{p^2} = F_p[i]/(i^2 + 1)
    }
    let mut nr = 2u64;
    while legendre_symbol(nr, p) != -1 {
        nr += 1;
    }
    nr
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

/// Exact multiplicative order of `base` modulo prime `n`.
pub fn mult_order_mod_prime(base: u64, n: u64) -> u64 {
    let mut ord = n - 1;
    let b = base % n;
    for (q, _) in factor_u64(n - 1) {
        while ord.is_multiple_of(q) && mod_pow(b, (ord / q) as u128, n) == 1 {
            ord /= q;
        }
    }
    ord
}

/// Quadratic extension F_{p^2} = F_p[u] / (u^2 - nr), where nr is QNR mod p.
/// For p = 3 mod 4, nr = p - 1 so u = i with i^2 = -1.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2Ctx {
    pub p: u64,
    pub nr: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2Ctx {
    pub fn new(p: u64) -> Self {
        Self {
            p,
            nr: smallest_qnr(p),
        }
    }

    pub fn zero(&self) -> Fp2 {
        Fp2 { c0: 0, c1: 0 }
    }

    pub fn one(&self) -> Fp2 {
        Fp2 { c0: 1, c1: 0 }
    }

    pub fn lift(&self, x: u64) -> Fp2 {
        Fp2 {
            c0: x % self.p,
            c1: 0,
        }
    }

    pub fn add(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: mod_add(a.c0, b.c0, self.p),
            c1: mod_add(a.c1, b.c1, self.p),
        }
    }

    pub fn sub(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: mod_sub(a.c0, b.c0, self.p),
            c1: mod_sub(a.c1, b.c1, self.p),
        }
    }

    pub fn neg(&self, a: Fp2) -> Fp2 {
        Fp2 {
            c0: mod_neg(a.c0, self.p),
            c1: mod_neg(a.c1, self.p),
        }
    }

    pub fn mul(&self, a: Fp2, b: Fp2) -> Fp2 {
        let p = self.p;
        let t0 = mod_mul(a.c0, b.c0, p);
        let t1 = mod_mul(a.c1, b.c1, p);
        let c0 = mod_add(t0, mod_mul(t1, self.nr, p), p);
        let c1 = mod_add(mod_mul(a.c0, b.c1, p), mod_mul(a.c1, b.c0, p), p);
        Fp2 { c0, c1 }
    }

    pub fn sq(&self, a: Fp2) -> Fp2 {
        self.mul(a, a)
    }

    /// Norm N(a) = c0^2 - nr * c1^2 in F_p.
    pub fn norm(&self, a: Fp2) -> u64 {
        let p = self.p;
        let a0 = mod_mul(a.c0, a.c0, p);
        let a1 = mod_mul(self.nr, mod_mul(a.c1, a.c1, p), p);
        mod_sub(a0, a1, p)
    }

    pub fn inv(&self, a: Fp2) -> Option<Fp2> {
        let n = self.norm(a);
        let n_inv = mod_inv(n, self.p)?;
        Some(Fp2 {
            c0: mod_mul(a.c0, n_inv, self.p),
            c1: mod_mul(mod_neg(a.c1, self.p), n_inv, self.p),
        })
    }

    pub fn pow(&self, mut base: Fp2, mut exp: u128) -> Fp2 {
        let mut acc = self.one();
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        acc
    }

    /// Frobenius x -> x^p = (c0, -c1) because nr is QNR => u^p = -u.
    pub fn frob(&self, a: Fp2) -> Fp2 {
        Fp2 {
            c0: a.c0,
            c1: mod_neg(a.c1, self.p),
        }
    }

    /// Square root in F_{p^2}.
    pub fn sqrt(&self, a: Fp2) -> Option<Fp2> {
        let p = self.p;
        if a == self.zero() {
            return Some(self.zero());
        }
        if a.c1 == 0 {
            if let Some(r) = mod_sqrt(a.c0, p) {
                return Some(Fp2 { c0: r, c1: 0 });
            }
            let nr_inv = mod_inv(self.nr, p)?;
            let r = mod_sqrt(mod_mul(a.c0, nr_inv, p), p)?;
            return Some(Fp2 { c0: 0, c1: r });
        }
        let n = self.norm(a);
        let delta = mod_sqrt(n, p)?;
        let inv2 = mod_inv(2, p)?;
        let cand0 = mod_mul(mod_add(a.c0, delta, p), inv2, p);
        let x0 = if let Some(r) = mod_sqrt(cand0, p) {
            r
        } else {
            let cand1 = mod_mul(mod_sub(a.c0, delta, p), inv2, p);
            mod_sqrt(cand1, p)?
        };
        let denom = mod_inv(mod_mul(2, x0, p), p)?;
        let x1 = mod_mul(a.c1, denom, p);
        let res = Fp2 { c0: x0, c1: x1 };
        debug_assert_eq!(self.sq(res), a);
        Some(res)
    }
}

/// Cubic extension F_{p^3} = F_p[u] / (u^3 - c1*u - c0), irreducible over F_p.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3Ctx {
    pub p: u64,
    pub c0: u64,
    pub c1: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3 {
    pub a0: u64,
    pub a1: u64,
    pub a2: u64,
}

fn eval_cubic_has_root(p: u64, c1: u64, c0: u64) -> bool {
    // Check if x^3 - c1*x - c0 has a root in F_p via x^p mod f(x) == x or direct scan for small p.
    // Using exact degree-3 polynomial exponentiation gcd(x^p - x, f(x)) != 1 works in O(log p)!
    let ctx = Fp3Ctx { p, c0, c1 };
    let u = Fp3 {
        a0: 0,
        a1: 1,
        a2: 0,
    };
    let up = ctx.pow(u, p as u128);
    // f(x) is irreducible of degree 3 over F_p iff x^{p^3} == x and x^p != x
    // Wait: if f has a root in F_p, then gcd(x^p - x, f) has degree >= 1.
    // Even simpler: compute (x^p - x) mod f; f has a root iff gcd(x^p - x, f) != 1!
    let diff = ctx.sub(up, u);
    if diff == ctx.zero() {
        return true;
    }
    // Polynomial gcd over F_p between f(x) = x^3 - c1*x - c0 and diff = a2*x^2 + a1*x + a0
    let mut r0 = vec![mod_neg(c0, p), mod_neg(c1, p), 0, 1];
    let mut r1 = vec![diff.a0, diff.a1, diff.a2];
    trim_poly(&mut r1);
    while !r1.is_empty() {
        let rem = poly_rem(&r0, &r1, p);
        r0 = r1;
        r1 = rem;
    }
    // deg(gcd) >= 1 iff r0.len() > 1
    r0.len() > 1
}

fn trim_poly(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    trim_poly(&mut r);
    if b.is_empty() {
        return r;
    }
    let deg_b = b.len() - 1;
    let lc_inv = mod_inv(b[deg_b], p).expect("nonzero lc");
    while r.len() >= b.len() {
        let deg_r = r.len() - 1;
        let shift = deg_r - deg_b;
        let coeff = mod_mul(r[deg_r], lc_inv, p);
        for i in 0..b.len() {
            r[i + shift] = mod_sub(r[i + shift], mod_mul(coeff, b[i], p), p);
        }
        trim_poly(&mut r);
    }
    r
}

fn poly_ext_gcd(a: &[u64], b: &[u64], p: u64) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
    let mut r0 = a.to_vec();
    trim_poly(&mut r0);
    let mut r1 = b.to_vec();
    trim_poly(&mut r1);
    let mut s0 = vec![1u64];
    let mut s1: Vec<u64> = vec![];
    let mut t0: Vec<u64> = vec![];
    let mut t1 = vec![1u64];
    while !r1.is_empty() {
        let (q, rem) = poly_div_rem(&r0, &r1, p);
        let s2 = poly_sub(&s0, &poly_mul(&q, &s1, p), p);
        let t2 = poly_sub(&t0, &poly_mul(&q, &t1, p), p);
        r0 = r1;
        r1 = rem;
        s0 = s1;
        s1 = s2;
        t0 = t1;
        t1 = t2;
    }
    (r0, s0, t0)
}

fn poly_div_rem(a: &[u64], b: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let mut r = a.to_vec();
    trim_poly(&mut r);
    if r.len() < b.len() {
        return (vec![], r);
    }
    let deg_b = b.len() - 1;
    let lc_inv = mod_inv(b[deg_b], p).expect("nonzero lc");
    let mut q = vec![0u64; r.len() - b.len() + 1];
    while r.len() >= b.len() {
        let deg_r = r.len() - 1;
        let shift = deg_r - deg_b;
        let coeff = mod_mul(r[deg_r], lc_inv, p);
        q[shift] = coeff;
        for i in 0..b.len() {
            r[i + shift] = mod_sub(r[i + shift], mod_mul(coeff, b[i], p), p);
        }
        trim_poly(&mut r);
    }
    trim_poly(&mut q);
    (q, r)
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] = mod_add(out[i + j], mod_mul(ai, bj, p), p);
        }
    }
    trim_poly(&mut out);
    out
}

fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = mod_sub(av, bv, p);
    }
    trim_poly(&mut out);
    out
}

impl Fp3Ctx {
    pub fn new(p: u64) -> Self {
        // First try x^3 - c0 (works for p = 1 mod 3)
        if p % 3 == 1 {
            for c0 in 2..p {
                if !eval_cubic_has_root(p, 0, c0) {
                    return Self { p, c0, c1: 0 };
                }
            }
        }
        // General irreducible x^3 - c1*x - c0
        for c1 in 1..p {
            for c0 in 1..p {
                if !eval_cubic_has_root(p, c1, c0) {
                    return Self { p, c0, c1 };
                }
            }
        }
        panic!("no irreducible cubic found over F_{p}");
    }

    pub fn zero(&self) -> Fp3 {
        Fp3 {
            a0: 0,
            a1: 0,
            a2: 0,
        }
    }

    pub fn one(&self) -> Fp3 {
        Fp3 {
            a0: 1,
            a1: 0,
            a2: 0,
        }
    }

    pub fn lift(&self, x: u64) -> Fp3 {
        Fp3 {
            a0: x % self.p,
            a1: 0,
            a2: 0,
        }
    }

    pub fn add(&self, x: Fp3, y: Fp3) -> Fp3 {
        Fp3 {
            a0: mod_add(x.a0, y.a0, self.p),
            a1: mod_add(x.a1, y.a1, self.p),
            a2: mod_add(x.a2, y.a2, self.p),
        }
    }

    pub fn sub(&self, x: Fp3, y: Fp3) -> Fp3 {
        Fp3 {
            a0: mod_sub(x.a0, y.a0, self.p),
            a1: mod_sub(x.a1, y.a1, self.p),
            a2: mod_sub(x.a2, y.a2, self.p),
        }
    }

    pub fn neg(&self, x: Fp3) -> Fp3 {
        Fp3 {
            a0: mod_neg(x.a0, self.p),
            a1: mod_neg(x.a1, self.p),
            a2: mod_neg(x.a2, self.p),
        }
    }

    pub fn mul(&self, x: Fp3, y: Fp3) -> Fp3 {
        let p = self.p;
        // Product coeffs d0..d4
        let d0 = mod_mul(x.a0, y.a0, p);
        let d1 = mod_add(mod_mul(x.a0, y.a1, p), mod_mul(x.a1, y.a0, p), p);
        let d2 = mod_add(
            mod_add(mod_mul(x.a0, y.a2, p), mod_mul(x.a1, y.a1, p), p),
            mod_mul(x.a2, y.a0, p),
            p,
        );
        let d3 = mod_add(mod_mul(x.a1, y.a2, p), mod_mul(x.a2, y.a1, p), p);
        let d4 = mod_mul(x.a2, y.a2, p);
        // Reduce u^4 = c1*u^2 + c0*u, u^3 = c1*u + c0
        let r2 = mod_add(d2, mod_mul(d4, self.c1, p), p);
        let r1 = mod_add(
            mod_add(d1, mod_mul(d3, self.c1, p), p),
            mod_mul(d4, self.c0, p),
            p,
        );
        let r0 = mod_add(d0, mod_mul(d3, self.c0, p), p);
        Fp3 {
            a0: r0,
            a1: r1,
            a2: r2,
        }
    }

    pub fn sq(&self, x: Fp3) -> Fp3 {
        self.mul(x, x)
    }

    pub fn inv(&self, x: Fp3) -> Option<Fp3> {
        if x == self.zero() {
            return None;
        }
        let p = self.p;
        let modulus = vec![mod_neg(self.c0, p), mod_neg(self.c1, p), 0, 1];
        let poly = vec![x.a0, x.a1, x.a2];
        let (g, _s, t) = poly_ext_gcd(&modulus, &poly, p);
        if g.len() != 1 {
            return None;
        }
        let g_inv = mod_inv(g[0], p)?;
        Some(Fp3 {
            a0: mod_mul(t.first().copied().unwrap_or(0), g_inv, p),
            a1: mod_mul(t.get(1).copied().unwrap_or(0), g_inv, p),
            a2: mod_mul(t.get(2).copied().unwrap_or(0), g_inv, p),
        })
    }

    pub fn pow(&self, mut base: Fp3, mut exp: u128) -> Fp3 {
        let mut acc = self.one();
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        acc
    }

    pub fn frob(&self, x: Fp3) -> Fp3 {
        self.pow(x, self.p as u128)
    }

    /// Tonelli-Shanks square root in F_{p^3}^* (order p^3 - 1).
    pub fn sqrt(&self, a: Fp3, rng: &mut SplitMix64) -> Option<Fp3> {
        if a == self.zero() {
            return Some(self.zero());
        }
        let p128 = self.p as u128;
        let q_ord = p128 * p128 * p128 - 1;
        if self.pow(a, q_ord / 2) != self.one() {
            return None;
        }
        if q_ord % 4 == 2 {
            // p^3 = 3 mod 4
            return Some(self.pow(a, (q_ord + 2) / 4));
        }
        let mut q = q_ord;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q >>= 1;
            s += 1;
        }
        // Find non-square z in F_{p^3}
        let mut z;
        loop {
            z = Fp3 {
                a0: rng.gen_range(self.p),
                a1: rng.gen_range(self.p),
                a2: rng.gen_range(self.p),
            };
            if z != self.zero() && self.pow(z, q_ord / 2) != self.one() {
                break;
            }
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != self.one() {
            let mut i = 1u32;
            let mut tt = self.sq(t);
            while tt != self.one() {
                tt = self.sq(tt);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1));
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        debug_assert_eq!(self.sq(r), a);
        Some(r)
    }
}
