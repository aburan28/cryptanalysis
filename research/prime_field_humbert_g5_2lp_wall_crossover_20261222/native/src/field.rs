//! Finite-field arithmetic over `F_p` (`p < 2^17`), `K4 = F_{p^4} = F_p[t]/(m(t))`,
//! `FL = F_{p^8} = K4[s]/(s^2 - nu)`, and stack-allocated `Gfk = F_{p^k}` (`k <= 5`),
//! with deterministic splitmix64 RNG and uniform `ops30` accounting.

use std::cell::Cell;

/// Deterministic splitmix64 PRNG.
#[derive(Clone, Copy, Debug)]
pub struct Rng(pub u64);

impl Rng {
    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn below(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }
}

#[inline(always)]
pub fn addm(a: u64, b: u64, p: u64) -> u64 {
    let c = a + b;
    if c >= p { c - p } else { c }
}

#[inline(always)]
pub fn subm(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline(always)]
pub fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn powm(mut a: u64, mut e: u128, p: u64) -> u64 {
    let mut r = 1 % p;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, a, p);
        }
        a = mulm(a, a, p);
        e >>= 1;
    }
    r
}

pub fn invm(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "inverse of zero mod {p}");
    powm(a, (p - 2) as u128, p)
}

pub fn legendre(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    if powm(a, ((p - 1) / 2) as u128, p) == 1 {
        1
    } else {
        -1
    }
}

/// Fast Barrett-reduced base field `F_p` for odd primes `3 <= p < 2^17`.
#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
    mu: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!((3..(1 << 17)).contains(&p));
        Self {
            p,
            mu: ((1u128 << 64) / p as u128) as u64,
        }
    }

    #[inline(always)]
    pub fn red(&self, a: u64) -> u64 {
        let q = ((a as u128 * self.mu as u128) >> 64) as u64;
        let mut r = a - q * self.p;
        while r >= self.p {
            r -= self.p;
        }
        r
    }

    #[inline(always)]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let c = a + b;
        if c >= self.p { c - self.p } else { c }
    }

    #[inline(always)]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.p - b }
    }

    #[inline(always)]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline(always)]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        self.red(a * b)
    }

    pub fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1 % self.p;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }

    pub fn legendre(&self, a: u64) -> i32 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        if self.pow(a, (self.p - 1) / 2) == 1 {
            1
        } else {
            -1
        }
    }
}

pub type E4 = [u64; 4];

/// Quartic extension `K4 = F_p[t]/(t^4 + m3 t^3 + m2 t^2 + m1 t + m0)` with Barrett reduction
/// and an `ops30` accumulator (`28` per K4 mul/sqr, `16` per Frobenius, `166` per K4 inv).
#[derive(Clone, Debug)]
pub struct FK {
    pub f: Fp,
    pub m: E4,
    pub red: [E4; 3],
    pub frob_t: [E4; 4],
    pub frob2_t: [E4; 4],
    pub inv_fp: Vec<u32>,
    pub ops30: Cell<u64>,
}

impl FK {
    pub fn new(p: u64, m: E4) -> Self {
        let f = Fp::new(p);
        let t4: E4 = [f.neg(m[0]), f.neg(m[1]), f.neg(m[2]), f.neg(m[3])];
        let mut inv_fp = vec![0u32; p as usize];
        inv_fp[1] = 1;
        for i in 2..p {
            inv_fp[i as usize] = f.neg(f.red((p / i) * inv_fp[(p % i) as usize] as u64)) as u32;
        }
        let mut fk = Self {
            f,
            m,
            red: [t4, [0; 4], [0; 4]],
            frob_t: [[0; 4]; 4],
            frob2_t: [[0; 4]; 4],
            inv_fp,
            ops30: Cell::new(p - 2),
        };
        let t = [0, 1, 0, 0];
        fk.red[1] = fk.mul_uncounted(&t4, &t);
        fk.red[2] = fk.mul_uncounted(&fk.red[1], &t);
        let tp = fk.pow_uncounted(&t, p as u128);
        let mut acc = [1, 0, 0, 0];
        for j in 0..4 {
            fk.frob_t[j] = acc;
            acc = fk.mul_uncounted(&acc, &tp);
        }
        for j in 0..4 {
            fk.frob2_t[j] = fk.frob_uncounted(&fk.frob_t[j]);
        }
        fk
    }

    #[inline(always)]
    pub fn add_ops(&self, delta: u64) {
        self.ops30.set(self.ops30.get() + delta);
    }

    #[inline(always)]
    pub fn reset_ops(&self, init: u64) {
        self.ops30.set(init);
    }

    #[inline(always)]
    pub fn get_ops(&self) -> u64 {
        self.ops30.get()
    }

    #[inline(always)]
    pub fn is_fp(a: &E4) -> bool {
        a[1] == 0 && a[2] == 0 && a[3] == 0
    }

    #[inline(always)]
    pub fn add(&self, a: &E4, b: &E4) -> E4 {
        [
            self.f.add(a[0], b[0]),
            self.f.add(a[1], b[1]),
            self.f.add(a[2], b[2]),
            self.f.add(a[3], b[3]),
        ]
    }

    #[inline(always)]
    pub fn sub(&self, a: &E4, b: &E4) -> E4 {
        [
            self.f.sub(a[0], b[0]),
            self.f.sub(a[1], b[1]),
            self.f.sub(a[2], b[2]),
            self.f.sub(a[3], b[3]),
        ]
    }

    #[inline(always)]
    pub fn neg(&self, a: &E4) -> E4 {
        [
            self.f.neg(a[0]),
            self.f.neg(a[1]),
            self.f.neg(a[2]),
            self.f.neg(a[3]),
        ]
    }

    #[inline(always)]
    pub fn scal_uncounted(&self, c: u64, a: &E4) -> E4 {
        [
            self.f.mul(c, a[0]),
            self.f.mul(c, a[1]),
            self.f.mul(c, a[2]),
            self.f.mul(c, a[3]),
        ]
    }

    #[inline(always)]
    pub fn scal(&self, c: u64, a: &E4) -> E4 {
        self.add_ops(4);
        self.scal_uncounted(c, a)
    }

    #[inline(always)]
    pub fn mul_uncounted(&self, a: &E4, b: &E4) -> E4 {
        let mut c = [0u64; 7];
        for i in 0..4 {
            for j in 0..4 {
                c[i + j] += a[i] * b[j];
            }
        }
        let mut r = [c[0], c[1], c[2], c[3]];
        for h in 0..3 {
            let ch = self.f.red(c[4 + h]);
            for (ri, &red_hi) in r.iter_mut().zip(&self.red[h]) {
                *ri += ch * red_hi;
            }
        }
        [
            self.f.red(r[0]),
            self.f.red(r[1]),
            self.f.red(r[2]),
            self.f.red(r[3]),
        ]
    }

    #[inline(always)]
    pub fn mul(&self, a: &E4, b: &E4) -> E4 {
        self.add_ops(28);
        self.mul_uncounted(a, b)
    }

    #[inline(always)]
    pub fn frob_uncounted(&self, a: &E4) -> E4 {
        let mut r = [0u64; 4];
        for (&aj, frob_j) in a.iter().zip(&self.frob_t) {
            for (ri, &fji) in r.iter_mut().zip(frob_j) {
                *ri += aj * fji;
            }
        }
        [
            self.f.red(r[0]),
            self.f.red(r[1]),
            self.f.red(r[2]),
            self.f.red(r[3]),
        ]
    }

    #[inline(always)]
    pub fn frob2_uncounted(&self, a: &E4) -> E4 {
        let mut r = [0u64; 4];
        for (&aj, frob_j) in a.iter().zip(&self.frob2_t) {
            for (ri, &fji) in r.iter_mut().zip(frob_j) {
                *ri += aj * fji;
            }
        }
        [
            self.f.red(r[0]),
            self.f.red(r[1]),
            self.f.red(r[2]),
            self.f.red(r[3]),
        ]
    }

    #[inline(always)]
    pub fn frob(&self, a: &E4) -> E4 {
        self.add_ops(16);
        self.frob_uncounted(a)
    }

    pub fn frob_n(&self, a: &E4, n: usize) -> E4 {
        let mut r = *a;
        for _ in 0..n {
            r = self.frob(&r);
        }
        r
    }

    pub fn orbit_size(&self, a: &E4) -> usize {
        let f1 = self.frob_uncounted(a);
        if f1 == *a {
            return 1;
        }
        let f2 = self.frob_uncounted(&f1);
        if f2 == *a {
            return 2;
        }
        4
    }

    pub fn norm(&self, a: &E4) -> u64 {
        let f1 = self.frob(a);
        let f2 = self.frob(&f1);
        let f3 = self.frob(&f2);
        let c1 = self.mul(a, &f1);
        let c2 = self.mul(&f2, &f3);
        let n = self.mul(&c1, &c2);
        debug_assert!(n[1] == 0 && n[2] == 0 && n[3] == 0);
        n[0]
    }

    pub fn chi(&self, a: &E4) -> i32 {
        if *a == [0; 4] {
            return 0;
        }
        self.f.legendre(self.norm(a))
    }

    #[inline]
    pub fn inv(&self, a: &E4) -> E4 {
        assert!(*a != [0; 4], "K4 inverse of zero");
        let f1 = self.frob_uncounted(a);
        let f2 = self.frob_uncounted(&f1);
        let f3 = self.frob_uncounted(&f2);
        let c = self.mul_uncounted(&self.mul_uncounted(&f1, &f2), &f3);
        let n = self.mul_uncounted(a, &c)[0];
        let ni = self.inv_fp[n as usize] as u64;
        // 3 Frobenius (48) + 3 K4 products (84) + 4 scalar muls (4) + 1 Fp inv (30) = 166 ops30
        self.add_ops(166);
        [
            self.f.mul(ni, c[0]),
            self.f.mul(ni, c[1]),
            self.f.mul(ni, c[2]),
            self.f.mul(ni, c[3]),
        ]
    }

    pub fn pow_uncounted(&self, a: &E4, mut e: u128) -> E4 {
        let mut r = [1, 0, 0, 0];
        let mut b = *a;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul_uncounted(&r, &b);
            }
            b = self.mul_uncounted(&b, &b);
            e >>= 1;
        }
        r
    }

    pub fn pow(&self, a: &E4, mut e: u128) -> E4 {
        let mut r = [1, 0, 0, 0];
        let mut b = *a;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(&r, &b);
            }
            b = self.mul(&b, &b);
            e >>= 1;
        }
        r
    }
}

/// Tonelli-Shanks square root inside `K4`, given a non-square `nu` of `K4`.
#[derive(Clone, Debug)]
pub struct Sqrt4 {
    s: u32,
    t: u128,
    z: E4,
}

impl Sqrt4 {
    pub fn new(fk: &FK, nu: &E4) -> Self {
        let ord = (fk.f.p as u128).pow(4) - 1;
        let s = ord.trailing_zeros();
        let t = ord >> s;
        Self {
            s,
            t,
            z: fk.pow(nu, t),
        }
    }

    pub fn sqrt(&self, fk: &FK, a: &E4) -> Option<E4> {
        if *a == [0; 4] {
            return Some([0; 4]);
        }
        if fk.chi(a) != 1 {
            return None;
        }
        let one = [1, 0, 0, 0];
        let mut m = self.s;
        let mut c = self.z;
        let mut t = fk.pow(a, self.t);
        let mut r = fk.pow(a, self.t.div_ceil(2));
        while t != one {
            let mut i = 0;
            let mut tt = t;
            while tt != one {
                tt = fk.mul(&tt, &tt);
                i += 1;
                assert!(i < m, "Sqrt4 Tonelli-Shanks exceeded 2-adic bound");
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = fk.mul(&b, &b);
            }
            m = i;
            c = fk.mul(&b, &b);
            t = fk.mul(&t, &c);
            r = fk.mul(&r, &b);
        }
        debug_assert_eq!(fk.mul_uncounted(&r, &r), *a);
        Some(r)
    }
}

pub type EL = (E4, E4);

fn big_mul_u128(a: u128, b: u128) -> [u64; 4] {
    let (a0, a1) = (a as u64 as u128, a >> 64);
    let (b0, b1) = (b as u64 as u128, b >> 64);
    let mut out = [0u64; 4];
    let mut acc = [0u128; 4];
    for (i, &x) in [a0, a1].iter().enumerate() {
        for (j, &y) in [b0, b1].iter().enumerate() {
            let pr = x * y;
            acc[i + j] += pr as u64 as u128;
            acc[i + j + 1] += pr >> 64;
        }
    }
    let mut carry = 0u128;
    for i in 0..4 {
        let v = acc[i] + carry;
        out[i] = v as u64;
        carry = v >> 64;
    }
    assert_eq!(carry, 0);
    out
}

fn big_shr(m: [u64; 4], sh: u32) -> [u64; 4] {
    let (w, b) = ((sh / 64) as usize, sh % 64);
    let mut out = [0u64; 4];
    for i in 0..4 {
        let lo = if i + w < 4 { m[i + w] } else { 0 };
        let hi = if i + w + 1 < 4 { m[i + w + 1] } else { 0 };
        out[i] = if b == 0 {
            lo
        } else {
            (lo >> b) | (hi << (64 - b))
        };
    }
    out
}

fn big_odd_part_minus_one(n: [u64; 4]) -> (u32, [u64; 3]) {
    let mut m = n;
    for limb in &mut m {
        let (v, borrow) = limb.overflowing_sub(1);
        *limb = v;
        if !borrow {
            break;
        }
    }
    let mut tz = 0u32;
    for &limb in &m {
        if limb == 0 {
            tz += 64;
        } else {
            tz += limb.trailing_zeros();
            break;
        }
    }
    let t = big_shr(m, tz);
    assert_eq!(t[3], 0);
    (tz, [t[0], t[1], t[2]])
}

/// Degree-8 extension `FL = K4[s]/(s^2 - nu) = F_{p^8}` backed by fast `FK`.
#[derive(Clone, Debug)]
pub struct FL {
    pub k: FK,
    pub nu: E4,
    pub s_frob: E4,
    two_adic: u32,
    odd_part: [u64; 3],
    odd_half: [u64; 3],
}

impl FL {
    pub fn new(k: FK, nu: E4) -> Self {
        assert_eq!(k.chi(&nu), -1, "nu must be a non-square in K4");
        let p = k.f.p;
        let s_frob = k.pow_uncounted(&nu, ((p - 1) / 2) as u128);
        let p4 = (p as u128).pow(4);
        let (two_adic, odd_part) = big_odd_part_minus_one(big_mul_u128(p4, p4));
        let mut odd_half = [
            (odd_part[0] >> 1) | (odd_part[1] << 63),
            (odd_part[1] >> 1) | (odd_part[2] << 63),
            odd_part[2] >> 1,
        ];
        for limb in &mut odd_half {
            let (v, c) = limb.overflowing_add(1);
            *limb = v;
            if !c {
                break;
            }
        }
        Self {
            k,
            nu,
            s_frob,
            two_adic,
            odd_part,
            odd_half,
        }
    }

    #[inline(always)]
    pub fn zero(&self) -> EL {
        ([0; 4], [0; 4])
    }

    #[inline(always)]
    pub fn one(&self) -> EL {
        ([1, 0, 0, 0], [0; 4])
    }

    #[inline(always)]
    pub fn scalar(&self, a: u64) -> EL {
        ([a % self.k.f.p, 0, 0, 0], [0; 4])
    }

    #[inline(always)]
    pub fn emb(&self, a: &E4) -> EL {
        (*a, [0; 4])
    }

    #[inline(always)]
    pub fn in_k4(a: &EL) -> bool {
        a.1 == [0; 4]
    }

    #[inline(always)]
    pub fn in_fp(a: &EL) -> bool {
        a.1 == [0; 4] && FK::is_fp(&a.0)
    }

    #[inline(always)]
    pub fn coords(a: &EL) -> [u64; 8] {
        [
            a.0[0], a.0[1], a.0[2], a.0[3], a.1[0], a.1[1], a.1[2], a.1[3],
        ]
    }

    #[inline(always)]
    pub fn add(&self, a: &EL, b: &EL) -> EL {
        (self.k.add(&a.0, &b.0), self.k.add(&a.1, &b.1))
    }

    #[inline(always)]
    pub fn sub(&self, a: &EL, b: &EL) -> EL {
        (self.k.sub(&a.0, &b.0), self.k.sub(&a.1, &b.1))
    }

    #[inline(always)]
    pub fn neg(&self, a: &EL) -> EL {
        (self.k.neg(&a.0), self.k.neg(&a.1))
    }

    /// Karatsuba multiplication in `K4[s]/(s^2 - nu)`: 4 `K4` products (`112` `ops30`).
    #[inline(always)]
    pub fn mul(&self, a: &EL, b: &EL) -> EL {
        let k = &self.k;
        let a0b0 = k.mul(&a.0, &b.0);
        let a1b1 = k.mul(&a.1, &b.1);
        let c0 = k.add(&a0b0, &k.mul(&self.nu, &a1b1));
        let sum_a = k.add(&a.0, &a.1);
        let sum_b = k.add(&b.0, &b.1);
        let c1 = k.sub(&k.sub(&k.mul(&sum_a, &sum_b), &a0b0), &a1b1);
        (c0, c1)
    }

    /// Embedded `K4` element times `FL` element: 2 `K4` products (`56` `ops30`).
    #[inline(always)]
    pub fn mul_k4(&self, a: &E4, b: &EL) -> EL {
        (self.k.mul(a, &b.0), self.k.mul(a, &b.1))
    }

    #[inline(always)]
    pub fn frob(&self, a: &EL) -> EL {
        let f0 = self.k.frob(&a.0);
        let f1 = self.k.frob(&a.1);
        (f0, self.k.mul(&f1, &self.s_frob))
    }

    pub fn norm_k4(&self, a: &EL) -> E4 {
        let k = &self.k;
        let s0 = k.mul(&a.0, &a.0);
        let s1 = k.mul(&a.1, &a.1);
        k.sub(&s0, &k.mul(&self.nu, &s1))
    }

    pub fn inv(&self, a: &EL) -> EL {
        let n = self.norm_k4(a);
        let ni = self.k.inv(&n);
        (self.k.mul(&a.0, &ni), self.k.neg(&self.k.mul(&a.1, &ni)))
    }

    pub fn chi(&self, a: &EL) -> i32 {
        self.k.chi(&self.norm_k4(a))
    }

    pub fn pow_big(&self, a: &EL, e: &[u64; 3]) -> EL {
        let mut r = self.one();
        let mut b = *a;
        let mut e = *e;
        while e != [0; 3] {
            if e[0] & 1 == 1 {
                r = self.mul(&r, &b);
            }
            b = self.mul(&b, &b);
            e = [
                (e[0] >> 1) | (e[1] << 63),
                (e[1] >> 1) | (e[2] << 63),
                e[2] >> 1,
            ];
        }
        r
    }

    pub fn sqrt(&self, a: &EL) -> Option<EL> {
        if *a == ([0; 4], [0; 4]) {
            return Some(self.zero());
        }
        if self.chi(a) != 1 {
            return None;
        }
        let g = self.pow_big(&([0; 4], [1, 0, 0, 0]), &self.odd_part);
        let mut m = self.two_adic;
        let mut c = g;
        let mut t = self.pow_big(a, &self.odd_part);
        let mut r = self.pow_big(a, &self.odd_half);
        let one = self.one();
        while t != one {
            let mut i = 0;
            let mut tt = t;
            while tt != one {
                tt = self.mul(&tt, &tt);
                i += 1;
                assert!(i < m, "FL::sqrt Tonelli-Shanks exceeded 2-adic bound");
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.mul(&b, &b);
            }
            m = i;
            c = self.mul(&b, &b);
            t = self.mul(&t, &c);
            r = self.mul(&r, &b);
        }
        debug_assert_eq!(self.mul(&r, &r), *a);
        Some(r)
    }
}

/// Zero-allocation stack `F_{p^k}` (`k in {3, 5}`) for fast exact Panel 1 point counting.
#[derive(Clone, Copy, Debug)]
pub struct StackGfk {
    pub f: Fp,
    pub k: usize,
    pub m: [u64; 6],
}

impl StackGfk {
    pub fn new(p: u64, k: usize, m_slice: &[u64]) -> Self {
        assert!(k <= 5 && m_slice.len() == k + 1);
        let mut m = [0u64; 6];
        m[..=k].copy_from_slice(m_slice);
        Self {
            f: Fp::new(p),
            k,
            m,
        }
    }

    #[inline(always)]
    pub fn mul(&self, a: &[u64; 5], b: &[u64; 5]) -> [u64; 5] {
        let k = self.k;
        let mut c = [0u64; 10];
        for i in 0..k {
            if a[i] == 0 {
                continue;
            }
            for j in 0..k {
                c[i + j] += a[i] * b[j];
            }
        }
        for v in &mut c[..2 * k - 1] {
            *v = self.f.red(*v);
        }
        for d in (k..2 * k - 1).rev() {
            let cd = c[d];
            if cd == 0 {
                continue;
            }
            c[d] = 0;
            for i in 0..k {
                c[d - k + i] = self.f.sub(c[d - k + i], self.f.mul(cd, self.m[i]));
            }
        }
        let mut out = [0u64; 5];
        out[..k].copy_from_slice(&c[..k]);
        out
    }

    pub fn pow(&self, a: &[u64; 5], mut e: u128) -> [u64; 5] {
        let mut r = [0u64; 5];
        r[0] = 1;
        let mut b = *a;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(&r, &b);
            }
            b = self.mul(&b, &b);
            e >>= 1;
        }
        r
    }

    pub fn norm(&self, a: &[u64; 5]) -> u64 {
        let p = self.f.p as u128;
        let e = (p.pow(self.k as u32) - 1) / (p - 1);
        let r = self.pow(a, e);
        debug_assert!(r[1..self.k].iter().all(|&x| x == 0));
        r[0]
    }
}
