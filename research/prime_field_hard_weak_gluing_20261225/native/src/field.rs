use std::cell::Cell;

thread_local! {
    static FMUL_COUNT: Cell<u64> = const { Cell::new(0) };
}

pub fn reset_fmuls() {
    FMUL_COUNT.with(|c| c.set(0));
}

pub fn get_fmuls() -> u64 {
    FMUL_COUNT.with(Cell::get)
}

#[inline]
pub fn bump_fmuls(n: u64) {
    FMUL_COUNT.with(|c| c.set(c.get().wrapping_add(n)));
}

/// Deterministic SplitMix64 PRNG matching SEEDS.json.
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
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

/// Prime-field arithmetic over F_p (p >= 5, fits in u64).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    pub const fn new(p: u64) -> Self {
        Self { p }
    }

    #[inline]
    pub fn norm(&self, x: i128) -> u64 {
        let m = i128::from(self.p);
        let r = x % m;
        if r < 0 {
            (r + m) as u64
        } else {
            r as u64
        }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = u128::from(a) + u128::from(b);
        let p = u128::from(self.p);
        if s >= p { (s - p) as u64 } else { s as u64 }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { self.p - (b - a) }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        bump_fmuls(1);
        ((u128::from(a) * u128::from(b)) % u128::from(self.p)) as u64
    }

    #[inline]
    pub fn sq(&self, a: u64) -> u64 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sq(base);
            }
        }
        acc
    }

    pub fn inv(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return None;
        }
        // Extended Euclidean algorithm; count ~log2(p) equivalent mul cost or 1 inversion (~10 fmuls).
        let (mut t, mut new_t) = (0i128, 1i128);
        let (mut r, mut new_r) = (i128::from(self.p), i128::from(a));
        while new_r != 0 {
            let q = r / new_r;
            (t, new_t) = (new_t, t - q * new_t);
            (r, new_r) = (new_r, r - q * new_r);
        }
        if r != 1 {
            return None;
        }
        bump_fmuls(8);
        Some(if t < 0 { (t + i128::from(self.p)) as u64 } else { t as u64 })
    }

    pub fn div(&self, a: u64, b: u64) -> Option<u64> {
        Some(self.mul(a, self.inv(b)?))
    }

    /// Legendre symbol: 0 if a == 0, 1 if quadratic residue, -1 if non-residue.
    pub fn legendre(&self, a: u64) -> i8 {
        if a == 0 {
            return 0;
        }
        let r = self.pow(a, (self.p - 1) / 2);
        if r == 1 { 1 } else { -1 }
    }

    pub fn is_square(&self, a: u64) -> bool {
        a == 0 || self.legendre(a) == 1
    }

    /// Tonelli-Shanks square root in F_p.
    pub fn sqrt(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(a, (self.p + 1) / 4));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut t2 = self.sq(t);
            while t2 != 1 {
                t2 = self.sq(t2);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }

    pub fn first_non_square(&self) -> u64 {
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        z
    }
}

/// Quadratic extension F_{p^2} = F_p[u] / (u^2 - non_res).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub fp: Fp,
    pub non_res: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2Elem {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const fn new(p: u64, non_res: u64) -> Self {
        Self {
            fp: Fp::new(p),
            non_res,
        }
    }

    pub const fn zero(&self) -> Fp2Elem {
        Fp2Elem { c0: 0, c1: 0 }
    }

    pub const fn one(&self) -> Fp2Elem {
        Fp2Elem { c0: 1, c1: 0 }
    }

    pub const fn from_fp(&self, x: u64) -> Fp2Elem {
        Fp2Elem { c0: x, c1: 0 }
    }

    pub fn add(&self, a: Fp2Elem, b: Fp2Elem) -> Fp2Elem {
        Fp2Elem {
            c0: self.fp.add(a.c0, b.c0),
            c1: self.fp.add(a.c1, b.c1),
        }
    }

    pub fn sub(&self, a: Fp2Elem, b: Fp2Elem) -> Fp2Elem {
        Fp2Elem {
            c0: self.fp.sub(a.c0, b.c0),
            c1: self.fp.sub(a.c1, b.c1),
        }
    }

    pub fn neg(&self, a: Fp2Elem) -> Fp2Elem {
        Fp2Elem {
            c0: self.fp.neg(a.c0),
            c1: self.fp.neg(a.c1),
        }
    }

    pub fn mul(&self, a: Fp2Elem, b: Fp2Elem) -> Fp2Elem {
        let a0b0 = self.fp.mul(a.c0, b.c0);
        let a1b1 = self.fp.mul(a.c1, b.c1);
        let a0b1 = self.fp.mul(a.c0, b.c1);
        let a1b0 = self.fp.mul(a.c1, b.c0);
        let nr_a1b1 = self.fp.mul(self.non_res, a1b1);
        Fp2Elem {
            c0: self.fp.add(a0b0, nr_a1b1),
            c1: self.fp.add(a0b1, a1b0),
        }
    }

    pub fn sq(&self, a: Fp2Elem) -> Fp2Elem {
        self.mul(a, a)
    }

    pub fn conj(&self, a: Fp2Elem) -> Fp2Elem {
        Fp2Elem {
            c0: a.c0,
            c1: self.fp.neg(a.c1),
        }
    }

    pub fn norm(&self, a: Fp2Elem) -> u64 {
        let c0sq = self.fp.sq(a.c0);
        let c1sq = self.fp.sq(a.c1);
        let nr_c1sq = self.fp.mul(self.non_res, c1sq);
        self.fp.sub(c0sq, nr_c1sq)
    }

    pub fn inv(&self, a: Fp2Elem) -> Option<Fp2Elem> {
        let n_inv = self.fp.inv(self.norm(a))?;
        let cj = self.conj(a);
        Some(Fp2Elem {
            c0: self.fp.mul(cj.c0, n_inv),
            c1: self.fp.mul(cj.c1, n_inv),
        })
    }

    pub fn div(&self, a: Fp2Elem, b: Fp2Elem) -> Option<Fp2Elem> {
        Some(self.mul(a, self.inv(b)?))
    }

    pub fn pow(&self, mut base: Fp2Elem, mut exp: u128) -> Fp2Elem {
        let mut acc = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sq(base);
            }
        }
        acc
    }

    /// Square root in F_{p^2}.
    pub fn sqrt(&self, a: Fp2Elem) -> Option<Fp2Elem> {
        if a == self.zero() {
            return Some(self.zero());
        }
        let inv2 = self.fp.inv(2)?;
        if a.c1 == 0 {
            if let Some(r) = self.fp.sqrt(a.c0) {
                return Some(Fp2Elem { c0: r, c1: 0 });
            }
            // a.c0 = non_res * s^2 => sqrt(a) = s * u
            let q = self.fp.div(a.c0, self.non_res)?;
            let s = self.fp.sqrt(q)?;
            return Some(Fp2Elem { c0: 0, c1: s });
        }
        let n = self.norm(a);
        let delta = self.fp.sqrt(n)?;
        let try1 = self.fp.mul(self.fp.add(a.c0, delta), inv2);
        let x0 = if let Some(r) = self.fp.sqrt(try1) {
            r
        } else {
            let try2 = self.fp.mul(self.fp.sub(a.c0, delta), inv2);
            self.fp.sqrt(try2)?
        };
        let two_x0 = self.fp.add(x0, x0);
        let x1 = self.fp.div(a.c1, two_x0)?;
        let res = Fp2Elem { c0: x0, c1: x1 };
        if self.sq(res) == a { Some(res) } else { None }
    }
}

/// Cubic extension F_{p^3} = F_p[t] / (t^3 + m2*t^2 + m1*t + m0) where modulus is irreducible.
#[derive(Clone, Copy, Debug)]
pub struct Fp3 {
    pub fp: Fp,
    pub m0: u64,
    pub m1: u64,
    pub m2: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3Elem {
    pub c: [u64; 3],
}

impl Fp3 {
    pub const fn new(p: u64, m0: u64, m1: u64, m2: u64) -> Self {
        Self {
            fp: Fp::new(p),
            m0,
            m1,
            m2,
        }
    }

    pub const fn zero(&self) -> Fp3Elem {
        Fp3Elem { c: [0, 0, 0] }
    }

    pub const fn one(&self) -> Fp3Elem {
        Fp3Elem { c: [1, 0, 0] }
    }

    pub const fn generator(&self) -> Fp3Elem {
        Fp3Elem { c: [0, 1, 0] }
    }

    pub const fn from_fp(&self, x: u64) -> Fp3Elem {
        Fp3Elem { c: [x, 0, 0] }
    }

    pub fn add(&self, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        Fp3Elem {
            c: [
                self.fp.add(a.c[0], b.c[0]),
                self.fp.add(a.c[1], b.c[1]),
                self.fp.add(a.c[2], b.c[2]),
            ],
        }
    }

    pub fn sub(&self, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        Fp3Elem {
            c: [
                self.fp.sub(a.c[0], b.c[0]),
                self.fp.sub(a.c[1], b.c[1]),
                self.fp.sub(a.c[2], b.c[2]),
            ],
        }
    }

    pub fn neg(&self, a: Fp3Elem) -> Fp3Elem {
        Fp3Elem {
            c: [self.fp.neg(a.c[0]), self.fp.neg(a.c[1]), self.fp.neg(a.c[2])],
        }
    }

    pub fn mul(&self, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        let mut prod = [0u64; 5];
        for i in 0..3 {
            for j in 0..3 {
                let t = self.fp.mul(a.c[i], b.c[j]);
                prod[i + j] = self.fp.add(prod[i + j], t);
            }
        }
        // Reduce degree 4 and 3 using t^3 = -(m2*t^2 + m1*t + m0).
        for deg in (3..=4).rev() {
            let lead = prod[deg];
            if lead != 0 {
                let shift = deg - 3;
                prod[shift] = self.fp.sub(prod[shift], self.fp.mul(lead, self.m0));
                prod[shift + 1] = self.fp.sub(prod[shift + 1], self.fp.mul(lead, self.m1));
                prod[shift + 2] = self.fp.sub(prod[shift + 2], self.fp.mul(lead, self.m2));
                prod[deg] = 0;
            }
        }
        Fp3Elem {
            c: [prod[0], prod[1], prod[2]],
        }
    }

    pub fn pow(&self, mut base: Fp3Elem, mut exp: u128) -> Fp3Elem {
        let mut acc = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.mul(base, base);
            }
        }
        acc
    }

    pub fn frob(&self, a: Fp3Elem) -> Fp3Elem {
        self.pow(a, u128::from(self.fp.p))
    }

    /// Invert nonzero element in F_{p^3} via a^(p^3 - 2) or norm = a * a^p * a^{p^2} in F_p.
    pub fn inv(&self, a: Fp3Elem) -> Option<Fp3Elem> {
        if a == self.zero() {
            return None;
        }
        let ap = self.frob(a);
        let ap2 = self.frob(ap);
        let adj = self.mul(ap, ap2);
        let n = self.mul(a, adj);
        debug_assert_eq!(n.c[1], 0);
        debug_assert_eq!(n.c[2], 0);
        let n_inv = self.fp.inv(n.c[0])?;
        Some(self.mul(adj, self.from_fp(n_inv)))
    }

    pub fn div(&self, a: Fp3Elem, b: Fp3Elem) -> Option<Fp3Elem> {
        Some(self.mul(a, self.inv(b)?))
    }

    /// Evaluate a monic cubic x^3 + c2*x^2 + c1*x + c0 (with coefficients in F_p) at x in F_{p^3}.
    pub fn eval_cubic_fp(&self, c: [u64; 3], x: Fp3Elem) -> Fp3Elem {
        let x2 = self.mul(x, x);
        let x3 = self.mul(x2, x);
        let t2 = self.mul(self.from_fp(c[2]), x2);
        let t1 = self.mul(self.from_fp(c[1]), x);
        let t0 = self.from_fp(c[0]);
        self.add(self.add(x3, t2), self.add(t1, t0))
    }

    /// Find one root in F_{p^3} of an irreducible F_p-cubic x^3 + c2*x^2 + c1*x + c0
    /// using Cantor-Zassenhaus splitting over F_{p^3}.
    pub fn find_cubic_root(&self, c: [u64; 3], rng: &mut SplitMix64) -> Option<Fp3Elem> {
        // Represent polynomials over F_{p^3} as Vec<Fp3Elem>, low degree first.
        let f = vec![
            self.from_fp(c[0]),
            self.from_fp(c[1]),
            self.from_fp(c[2]),
            self.one(),
        ];
        let p = u128::from(self.fp.p);
        let exp = (p * p * p - 1) / 2;

        for _ in 0..64 {
            let a = Fp3Elem {
                c: [
                    rng.gen_range(self.fp.p),
                    rng.gen_range(self.fp.p),
                    rng.gen_range(self.fp.p),
                ],
            };
            // Compute (x + a)^((p^3 - 1)/2) - 1 mod f(x).
            let base = vec![a, self.one()];
            let mut g = self.poly_pow_mod(&base, exp, &f);
            g[0] = self.sub(g[0], self.one());
            let d = self.poly_gcd(&f, &g);
            if d.len() == 2 {
                // Linear factor d[1]*x + d[0] => root = -d[0]/d[1].
                let root = self.neg(self.div(d[0], d[1])?);
                if self.eval_cubic_fp(c, root) == self.zero() {
                    return Some(root);
                }
            } else if d.len() == 3 {
                // Quadratic factor => divide f by d to get linear factor!
                let (q, _) = self.poly_div_rem(&f, &d);
                if q.len() == 2 {
                    let root = self.neg(self.div(q[0], q[1])?);
                    if self.eval_cubic_fp(c, root) == self.zero() {
                        return Some(root);
                    }
                }
            }
        }
        None
    }

    fn poly_trim(&self, mut v: Vec<Fp3Elem>) -> Vec<Fp3Elem> {
        while v.last().is_some_and(|&x| x == self.zero()) {
            v.pop();
        }
        v
    }

    fn poly_mul_mod(&self, a: &[Fp3Elem], b: &[Fp3Elem], m: &[Fp3Elem]) -> Vec<Fp3Elem> {
        if a.is_empty() || b.is_empty() {
            return vec![];
        }
        let mut out = vec![self.zero(); a.len() + b.len() - 1];
        for (i, &ai) in a.iter().enumerate() {
            for (j, &bj) in b.iter().enumerate() {
                out[i + j] = self.add(out[i + j], self.mul(ai, bj));
            }
        }
        self.poly_div_rem(&out, m).1
    }

    fn poly_div_rem(&self, a: &[Fp3Elem], b: &[Fp3Elem]) -> (Vec<Fp3Elem>, Vec<Fp3Elem>) {
        let mut r = self.poly_trim(a.to_vec());
        let b = self.poly_trim(b.to_vec());
        if r.len() < b.len() {
            return (vec![], r);
        }
        let db = b.len() - 1;
        let inv_lead = self.inv(b[db]).expect("nonzero divisor lead");
        let mut q = vec![self.zero(); r.len() - db];
        while r.len() >= b.len() {
            let dr = r.len() - 1;
            let coeff = self.mul(r[dr], inv_lead);
            let shift = dr - db;
            q[shift] = coeff;
            for i in 0..=db {
                r[shift + i] = self.sub(r[shift + i], self.mul(coeff, b[i]));
            }
            r = self.poly_trim(r);
        }
        (self.poly_trim(q), r)
    }

    fn poly_gcd(&self, a: &[Fp3Elem], b: &[Fp3Elem]) -> Vec<Fp3Elem> {
        let mut x = self.poly_trim(a.to_vec());
        let mut y = self.poly_trim(b.to_vec());
        while !y.is_empty() {
            let (_, r) = self.poly_div_rem(&x, &y);
            x = y;
            y = r;
        }
        if let Some(&lead) = x.last()
            && let Some(inv_l) = self.inv(lead)
        {
            for c in &mut x {
                *c = self.mul(*c, inv_l);
            }
        }
        x
    }

    fn poly_pow_mod(&self, base: &[Fp3Elem], mut exp: u128, m: &[Fp3Elem]) -> Vec<Fp3Elem> {
        let mut acc = vec![self.one()];
        let mut b = self.poly_div_rem(base, m).1;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.poly_mul_mod(&acc, &b, m);
            }
            exp >>= 1;
            if exp > 0 {
                b = self.poly_mul_mod(&b, &b, m);
            }
        }
        acc
    }
}

/// Ring arithmetic over Z / p^2 Z (p <= 2^30, p^2 fits comfortably in u64/u128).
#[derive(Clone, Copy, Debug)]
pub struct ZModP2 {
    pub p: u64,
    pub p2: u128,
}

impl ZModP2 {
    pub const fn new(p: u64) -> Self {
        let pu = p as u128;
        Self { p, p2: pu * pu }
    }

    #[inline]
    pub fn norm(&self, x: i128) -> u128 {
        let m = self.p2 as i128;
        let r = x % m;
        if r < 0 { (r + m) as u128 } else { r as u128 }
    }

    #[inline]
    pub fn add(&self, a: u128, b: u128) -> u128 {
        let s = a + b;
        if s >= self.p2 { s - self.p2 } else { s }
    }

    #[inline]
    pub fn sub(&self, a: u128, b: u128) -> u128 {
        if a >= b { a - b } else { self.p2 - (b - a) }
    }

    #[inline]
    pub fn neg(&self, a: u128) -> u128 {
        if a == 0 { 0 } else { self.p2 - a }
    }

    #[inline]
    pub fn mul(&self, a: u128, b: u128) -> u128 {
        // For p < 2^20, p^2 < 2^40, so a * b < 2^80 fits in u128 without overflow!
        (a * b) % self.p2
    }

    /// Invert a unit in Z / p^2 Z (requires a % p != 0).
    pub fn inv(&self, a: u128) -> Option<u128> {
        let a_mod_p = (a % u128::from(self.p)) as u64;
        if a_mod_p == 0 {
            return None;
        }
        let inv_p = u128::from(Fp::new(self.p).inv(a_mod_p)?);
        // One Hensel step: inv_p2 = inv_p * (2 - a * inv_p) mod p^2.
        let prod = self.mul(a, inv_p);
        let two_minus = self.sub(2, prod);
        Some(self.mul(inv_p, two_minus))
    }

    pub fn div(&self, a: u128, b: u128) -> Option<u128> {
        Some(self.mul(a, self.inv(b)?))
    }

    /// Lift a square root y0 (with y0^2 = rhs mod p, y0 != 0 mod p) to Z/p^2Z.
    pub fn lift_sqrt(&self, rhs: u128, y0: u64) -> Option<u128> {
        let y0_u = u128::from(y0);
        let diff = self.sub(rhs, self.mul(y0_u, y0_u));
        let p_u = u128::from(self.p);
        debug_assert_eq!(diff % p_u, 0);
        let fp = Fp::new(self.p);
        let q = (diff / p_u) as u64;
        let denom = fp.add(y0, y0);
        let k = fp.div(q, denom)?;
        Some(self.add(y0_u, u128::from(k) * p_u))
    }
}

/// Deterministic Miller-Rabin primality test for u64.
pub fn is_prime(n: u64) -> bool {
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
    let fp = Fp::new(n);
    'outer: for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a_mod = a % n;
        if a_mod == 0 {
            continue;
        }
        let mut x = fp.pow(a_mod, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = fp.sq(x);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// Largest prime factor of n (for n >= 2).
pub fn largest_prime_factor(mut n: u64) -> u64 {
    let mut best = 1u64;
    let mut d = 2u64;
    while d * d <= n {
        while n.is_multiple_of(d) {
            best = d;
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        best = n;
    }
    best
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}
