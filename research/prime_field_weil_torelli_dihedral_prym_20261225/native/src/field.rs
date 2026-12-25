#![forbid(unsafe_code)]

//! Small prime fields, extension fields F_{q^k} (q in {2, 3, 5, 7}, k in {1..4}),
//! prime-field arithmetic F_p with exact ops30 cost accounting, polynomial utilities,
//! and deterministic SplitMix64 PRNG. Zero external dependencies.

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

/// Exact field-operation cost counter (`ops30 = muls + sqrs + 30 * invs`).
#[derive(Clone, Copy, Debug, Default)]
pub struct CostCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

impl CostCounter {
    pub fn ops30(&self) -> u64 {
        self.muls + self.sqrs + 30 * self.invs
    }
}

/// Prime field `F_p` for odd primes `p < 2^31`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        Self { p }
    }

    #[inline]
    pub fn norm(&self, x: i128) -> u64 {
        let p = self.p as i128;
        let r = x % p;
        (if r < 0 { r + p } else { r }) as u64
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn mul_c(&self, a: u64, b: u64, c: &mut CostCounter) -> u64 {
        c.muls += 1;
        self.mul(a, b)
    }

    #[inline]
    pub fn sqr_c(&self, a: u64, c: &mut CostCounter) -> u64 {
        c.sqrs += 1;
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    pub fn pow_c(&self, mut base: u64, mut exp: u64, c: &mut CostCounter) -> u64 {
        let mut res = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul_c(res, base, c);
            }
            if exp > 1 {
                base = self.sqr_c(base, c);
            }
            exp >>= 1;
        }
        res
    }

    pub fn inv(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return None;
        }
        // Extended Euclidean algorithm
        let mut t: i64 = 0;
        let mut new_t: i64 = 1;
        let mut r: i64 = self.p as i64;
        let mut new_r: i64 = (a % self.p) as i64;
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
            t += self.p as i64;
        }
        Some(t as u64)
    }

    pub fn inv_c(&self, a: u64, c: &mut CostCounter) -> Option<u64> {
        if a == 0 {
            return None;
        }
        c.invs += 1;
        self.inv(a)
    }

    /// Legendre symbol in {-1, 0, 1}.
    pub fn legendre(&self, a: u64) -> i32 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let r = self.pow(a, (self.p - 1) / 2);
        if r == 1 {
            1
        } else {
            -1
        }
    }

    /// Fast square root for `p ≡ 3 (mod 4)` (also falls back to Tonelli-Shanks for `p ≡ 1 (mod 4)`).
    pub fn sqrt(&self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.p % 4 == 3 {
            let r = self.pow(a, (self.p + 1) / 4);
            if self.mul(r, r) == a {
                Some(r)
            } else {
                None
            }
        } else {
            if self.legendre(a) != 1 {
                return None;
            }
            let mut q = self.p - 1;
            let mut s = 0u32;
            while q.is_multiple_of(2) {
                q /= 2;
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
                let mut tt = self.mul(t, t);
                while tt != 1 {
                    tt = self.mul(tt, tt);
                    i += 1;
                }
                let b = self.pow(c, 1u64 << (m - i - 1));
                m = i;
                c = self.mul(b, b);
                t = self.mul(t, c);
                r = self.mul(r, b);
            }
            Some(r)
        }
    }

    pub fn sqrt_c(&self, a: u64, c: &mut CostCounter) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.p % 4 == 3 {
            let r = self.pow_c(a, (self.p + 1) / 4, c);
            if self.sqr_c(r, c) == a {
                Some(r)
            } else {
                None
            }
        } else {
            // Count Euler exponentiation cost
            let _ = self.pow_c(a, (self.p - 1) / 2, c);
            self.sqrt(a)
        }
    }
}

/// Quadratic extension `F_{p^2} = F_p[i] / (i^2 + 1)` for `p ≡ 3 (mod 4)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2Elem {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2Elem {
    pub fn zero() -> Self {
        Self { c0: 0, c1: 0 }
    }
    pub fn one() -> Self {
        Self { c0: 1, c1: 0 }
    }
    pub fn from_fp(x: u64) -> Self {
        Self { c0: x, c1: 0 }
    }
    pub fn is_zero(&self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }
    pub fn add(&self, o: Self, f: Fp) -> Self {
        Self {
            c0: f.add(self.c0, o.c0),
            c1: f.add(self.c1, o.c1),
        }
    }
    pub fn sub(&self, o: Self, f: Fp) -> Self {
        Self {
            c0: f.sub(self.c0, o.c0),
            c1: f.sub(self.c1, o.c1),
        }
    }
    pub fn neg(&self, f: Fp) -> Self {
        Self {
            c0: f.neg(self.c0),
            c1: f.neg(self.c1),
        }
    }
    pub fn mul(&self, o: Self, f: Fp) -> Self {
        // (a + b i)(c + d i) = (ac - bd) + (ad + bc) i
        let ac = f.mul(self.c0, o.c0);
        let bd = f.mul(self.c1, o.c1);
        let ad = f.mul(self.c0, o.c1);
        let bc = f.mul(self.c1, o.c0);
        Self {
            c0: f.sub(ac, bd),
            c1: f.add(ad, bc),
        }
    }
    pub fn inv(&self, f: Fp) -> Option<Self> {
        let norm = f.add(f.mul(self.c0, self.c0), f.mul(self.c1, self.c1));
        let inv_n = f.inv(norm)?;
        Some(Self {
            c0: f.mul(self.c0, inv_n),
            c1: f.mul(f.neg(self.c1), inv_n),
        })
    }
}

/// Dense polynomial over `F_p` (low-to-high coefficients, trimmed so top coeff != 0 unless empty).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, f: Fp) -> Self {
        for c in &mut coeffs {
            *c %= f.p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> i32 {
        self.coeffs.len() as i32 - 1
    }

    pub fn coeff(&self, i: usize) -> u64 {
        self.coeffs.get(i).copied().unwrap_or(0)
    }

    pub fn lc(&self) -> u64 {
        self.coeffs.last().copied().unwrap_or(0)
    }

    pub fn eval(&self, x: u64, f: Fp) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = f.add(f.mul(acc, x), c);
        }
        acc
    }

    pub fn add(&self, o: &Self, f: Fp) -> Self {
        let n = self.coeffs.len().max(o.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = f.add(self.coeff(i), o.coeff(i));
        }
        Self::from_coeffs(out, f)
    }

    pub fn sub(&self, o: &Self, f: Fp) -> Self {
        let n = self.coeffs.len().max(o.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = f.sub(self.coeff(i), o.coeff(i));
        }
        Self::from_coeffs(out, f)
    }

    pub fn scale(&self, s: u64, f: Fp, c: &mut CostCounter) -> Self {
        if s == 0 {
            return Self::zero();
        }
        let out = self.coeffs.iter().map(|&a| f.mul_c(a, s, c)).collect();
        Self::from_coeffs(out, f)
    }

    pub fn mul_c(&self, o: &Self, f: Fp, c: &mut CostCounter) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + o.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in o.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = f.mul_c(a, b, c);
                out[i + j] = f.add(out[i + j], prod);
            }
        }
        Self::from_coeffs(out, f)
    }

    pub fn monic_c(&self, f: Fp, c: &mut CostCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = self.lc();
        if lc == 1 {
            return self.clone();
        }
        let inv = f.inv_c(lc, c).expect("nonzero lc");
        self.scale(inv, f, c)
    }

    pub fn div_rem_c(&self, b: &Self, f: Fp, c: &mut CostCounter) -> (Self, Self) {
        assert!(!b.is_zero(), "poly division by zero");
        let mut r = self.coeffs.clone();
        let db = b.coeffs.len() - 1;
        if r.len() <= db {
            return (Self::zero(), Self::from_coeffs(r, f));
        }
        let inv_lc = if b.lc() == 1 {
            1
        } else {
            f.inv_c(b.lc(), c).expect("nonzero lc")
        };
        let mut q = vec![0u64; r.len() - db];
        for i in (db..r.len()).rev() {
            let coeff = r[i];
            if coeff == 0 {
                continue;
            }
            let factor = if inv_lc == 1 {
                coeff
            } else {
                f.mul_c(coeff, inv_lc, c)
            };
            q[i - db] = factor;
            for j in 0..=db {
                let sub = f.mul_c(factor, b.coeffs[j], c);
                r[i - db + j] = f.sub(r[i - db + j], sub);
            }
        }
        (Self::from_coeffs(q, f), Self::from_coeffs(r, f))
    }

    pub fn xgcd_c(a: &Self, b: &Self, f: Fp, c: &mut CostCounter) -> (Self, Self, Self) {
        let mut r0 = a.clone();
        let mut r1 = b.clone();
        let mut s0 = Self::from_coeffs(vec![1], f);
        let mut s1 = Self::zero();
        let mut t0 = Self::zero();
        let mut t1 = Self::from_coeffs(vec![1], f);
        while !r1.is_zero() {
            let (q, r2) = r0.div_rem_c(&r1, f, c);
            let s2 = s0.sub(&q.mul_c(&s1, f, c), f);
            let t2 = t0.sub(&q.mul_c(&t1, f, c), f);
            r0 = r1;
            r1 = r2;
            s0 = s1;
            s1 = s2;
            t0 = t1;
            t1 = t2;
        }
        if r0.is_zero() {
            return (r0, s0, t0);
        }
        let lc = r0.lc();
        if lc == 1 {
            (r0, s0, t0)
        } else {
            let inv = f.inv_c(lc, c).expect("nonzero lc");
            (r0.scale(inv, f, c), s0.scale(inv, f, c), t0.scale(inv, f, c))
        }
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, f: Fp) -> Self {
        let mut c = CostCounter::default();
        let mut res = Self::from_coeffs(vec![1], f);
        let mut base = self.div_rem_c(modulus, f, &mut c).1;
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul_c(&base, f, &mut c).div_rem_c(modulus, f, &mut c).1;
            }
            base = base.mul_c(&base, f, &mut c).div_rem_c(modulus, f, &mut c).1;
            exp >>= 1;
        }
        res
    }

    /// Find one root in `F_p` of a polynomial (Cantor-Zassenhaus / direct scan for small degree).
    pub fn find_root_fp(&self, f: Fp, rng: &mut Rng64) -> Option<u64> {
        let mut c = CostCounter::default();
        let x_poly = Self::from_coeffs(vec![0, 1], f);
        let xp = x_poly.pow_mod(f.p, self, f);
        let mut g = Self::xgcd_c(self, &xp.sub(&x_poly, f), f, &mut c).0;
        if g.deg() <= 0 {
            return None;
        }
        if g.eval(0, f) == 0 {
            return Some(0);
        }
        let mut guard = 0usize;
        while g.deg() > 1 && guard < 128 {
            guard += 1;
            let a = rng.gen_range(f.p);
            let shifted = Self::from_coeffs(vec![a, 1], f);
            let p_half = shifted.pow_mod((f.p - 1) / 2, &g, f);
            let cand = Self::xgcd_c(&g, &p_half.sub(&Self::from_coeffs(vec![1], f), f), f, &mut c).0;
            if cand.deg() > 0 && cand.deg() < g.deg() {
                g = cand;
            }
        }
        if g.deg() == 1 {
            let root = f.neg(f.mul(g.coeff(0), f.inv(g.coeff(1))?));
            if self.eval(root, f) == 0 {
                return Some(root);
            }
        }
        None
    }
}

/// Extension field `F_{q^k}` for small prime `q in {2, 3, 5, 7}` and `k in {1, 2, 3, 4}`,
/// represented by fixed-size array `[u8; 4]` (unused slots are 0).
#[derive(Clone, Copy, Debug)]
pub struct SmallExtField {
    pub q: u8,
    pub k: usize,
    /// Irreducible monic modulus `t^k + sum_{i=0}^{k-1} mod_coeffs[i] t^i`.
    /// Stored as `-mod_coeffs[i] mod q` so `t^k = sum red[i] t^i`.
    pub red: [u8; 4],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct ExtElem(pub [u8; 4]);

impl ExtElem {
    pub const ZERO: Self = Self([0, 0, 0, 0]);
    pub const ONE: Self = Self([1, 0, 0, 0]);

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.0 == [0, 0, 0, 0]
    }

    #[inline]
    pub fn from_base(a: u8) -> Self {
        Self([a, 0, 0, 0])
    }
}

impl SmallExtField {
    pub fn new(q: u8, k: usize) -> Self {
        let red = match (q, k) {
            (_, 1) => [0, 0, 0, 0],
            // q = 2
            (2, 2) => [1, 1, 0, 0],       // t^2 = t + 1
            (2, 3) => [1, 1, 0, 0],       // t^3 = t + 1
            (2, 4) => [1, 1, 0, 0],       // t^4 = t + 1
            // q = 3
            (3, 2) => [2, 0, 0, 0],       // t^2 = -1 = 2 (t^2 + 1)
            (3, 3) => [2, 1, 0, 0],       // t^3 = t + 2 (t^3 + 2t + 1)
            (3, 4) => [1, 2, 0, 0],       // t^4 = 2t + 1 (t^4 + t + 2)
            // q = 5
            (5, 2) => [3, 0, 0, 0],       // t^2 = 3 (t^2 + 2)
            (5, 3) => [3, 2, 0, 0],       // t^3 = 2t + 3 (t^3 + 3t + 2)
            (5, 4) => [3, 0, 4, 0],       // t^4 = 4t^2 + 3 (t^4 + t^2 + 2)
            // q = 7
            (7, 2) => [6, 0, 0, 0],       // t^2 = 6 (t^2 + 1)
            (7, 3) => [5, 0, 0, 0],       // t^3 = 5 (t^3 + 2)
            (7, 4) => [6, 6, 0, 0],       // t^4 = 6t + 6 (t^4 + t + 1)
            _ => panic!("unsupported SmallExtField ({q}, {k})"),
        };
        Self { q, k, red }
    }

    pub fn order(&self) -> usize {
        (self.q as usize).pow(self.k as u32)
    }

    pub fn from_index(&self, mut idx: usize) -> ExtElem {
        let mut a = [0u8; 4];
        let q = self.q as usize;
        for slot in a.iter_mut().take(self.k) {
            *slot = (idx % q) as u8;
            idx /= q;
        }
        ExtElem(a)
    }

    pub fn to_index(&self, e: ExtElem) -> usize {
        let q = self.q as usize;
        let mut idx = 0usize;
        let mut mult = 1usize;
        for i in 0..self.k {
            idx += (e.0[i] as usize) * mult;
            mult *= q;
        }
        idx
    }

    #[inline]
    pub fn add(&self, a: ExtElem, b: ExtElem) -> ExtElem {
        let q = self.q;
        let mut out = [0u8; 4];
        for (i, slot) in out.iter_mut().enumerate().take(self.k) {
            let s = a.0[i] + b.0[i];
            *slot = if s >= q { s - q } else { s };
        }
        ExtElem(out)
    }

    #[inline]
    pub fn sub(&self, a: ExtElem, b: ExtElem) -> ExtElem {
        let q = self.q;
        let mut out = [0u8; 4];
        for (i, slot) in out.iter_mut().enumerate().take(self.k) {
            *slot = if a.0[i] >= b.0[i] {
                a.0[i] - b.0[i]
            } else {
                a.0[i] + q - b.0[i]
            };
        }
        ExtElem(out)
    }

    #[inline]
    pub fn mul(&self, a: ExtElem, b: ExtElem) -> ExtElem {
        let q = self.q as u16;
        let k = self.k;
        let mut tmp = [0u16; 7];
        for i in 0..k {
            let ai = a.0[i] as u16;
            if ai == 0 {
                continue;
            }
            for j in 0..k {
                tmp[i + j] += ai * (b.0[j] as u16);
            }
        }
        for deg in (k..(2 * k - 1)).rev() {
            let c = tmp[deg] % q;
            if c != 0 {
                let shift = deg - k;
                for j in 0..k {
                    tmp[shift + j] += c * (self.red[j] as u16);
                }
            }
        }
        let mut out = [0u8; 4];
        for i in 0..k {
            out[i] = (tmp[i] % q) as u8;
        }
        ExtElem(out)
    }

    #[inline]
    pub fn sqr(&self, a: ExtElem) -> ExtElem {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: ExtElem, mut exp: u32) -> ExtElem {
        let mut res = ExtElem::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    #[inline]
    pub fn frob(&self, a: ExtElem) -> ExtElem {
        self.pow(a, self.q as u32)
    }

    pub fn inv(&self, a: ExtElem) -> Option<ExtElem> {
        if a.is_zero() {
            return None;
        }
        let exp = (self.order() as u32) - 2;
        Some(self.pow(a, exp))
    }

    pub fn scale_base(&self, a: ExtElem, c: u8) -> ExtElem {
        if c == 0 {
            return ExtElem::ZERO;
        }
        if c == 1 {
            return a;
        }
        let q = self.q as u16;
        let c = c as u16;
        let mut out = [0u8; 4];
        for (i, slot) in out.iter_mut().enumerate().take(self.k) {
            *slot = ((a.0[i] as u16 * c) % q) as u8;
        }
        ExtElem(out)
    }
}

/// Deterministic primality test for `u64` (trial division + Miller-Rabin).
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
        d /= 2;
        s += 1;
    }
    let f = Fp::new(n);
    for &a in &[2u64, 3, 5, 7, 11, 13, 17] {
        if a >= n {
            continue;
        }
        let mut x = f.pow(a, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = f.mul(x, x);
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
