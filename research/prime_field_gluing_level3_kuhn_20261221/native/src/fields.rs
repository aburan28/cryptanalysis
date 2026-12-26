//! Counted base-field `F_q` arithmetic (`FPM = fmul + fsqr + 10 * finv`), generic finite-field
//! trait `FieldCtx` implemented for `Fp`, `Fq2` (any odd prime `q`), and `Fq3` (any prime `q >= 7`),
//! deterministic `SplitMix64` target seeding, and `2`-core `col_G`-pivot RREF over `Z/nZ`.

use std::fmt::Debug;
use std::hash::Hash;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpMetrics {
    pub fmul: u64,
    pub fsqr: u64,
    pub finv: u64,
    pub fadd: u64,
}

impl OpMetrics {
    #[inline]
    pub fn fpm(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    #[inline]
    pub fn raw_fq_muls(&self) -> u64 {
        self.fmul + self.fsqr
    }

    #[inline]
    pub fn merge(&mut self, other: &OpMetrics) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.finv += other.finv;
        self.fadd += other.fadd;
    }
}

pub fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = x;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

/// Deterministic secret scalar `x_secret in [2, n - 2]` matching `SEEDS.json`.
pub fn derive_secret_scalar(root_seed: u64, stratum_id: u64, q: u64, rep: u64, n: u64) -> u64 {
    assert!(n > 5);
    let mixed = splitmix64(root_seed ^ (stratum_id << 32) ^ (q << 8) ^ rep);
    (mixed % (n - 3)) + 2
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    if n.is_multiple_of(3) {
        return n == 3;
    }
    let mut d = 5u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

pub fn is_perfect_square_i128(k: i128) -> bool {
    if k < 0 {
        return false;
    }
    let u = k as u128;
    let mut x = (u as f64).sqrt() as u128;
    while (x + 1) * (x + 1) <= u {
        x += 1;
    }
    while x * x > u {
        x -= 1;
    }
    x * x == u
}

pub trait FieldCtx: Clone + Debug {
    type Elem: Copy + Eq + Hash + Debug + Ord + Default;

    fn zero(&self) -> Self::Elem;
    fn one(&self) -> Self::Elem;
    #[allow(clippy::wrong_self_convention)]
    fn from_u64(&self, v: u64) -> Self::Elem;
    #[allow(clippy::wrong_self_convention)]
    fn from_i64(&self, v: i64) -> Self::Elem;
    fn base_char(&self) -> u64;
    fn ext_deg(&self) -> u32;
    fn card(&self) -> u64;
    fn index_to_elem(&self, idx: u64) -> Self::Elem;
    fn elem_to_index(&self, a: Self::Elem) -> u64;
    fn in_base_field(&self, a: Self::Elem) -> bool;

    fn add(&self, a: Self::Elem, b: Self::Elem, m: &mut OpMetrics) -> Self::Elem;
    fn sub(&self, a: Self::Elem, b: Self::Elem, m: &mut OpMetrics) -> Self::Elem;
    fn neg(&self, a: Self::Elem, m: &mut OpMetrics) -> Self::Elem;
    fn mul(&self, a: Self::Elem, b: Self::Elem, m: &mut OpMetrics) -> Self::Elem;
    fn sqr(&self, a: Self::Elem, m: &mut OpMetrics) -> Self::Elem;
    fn inv(&self, a: Self::Elem, m: &mut OpMetrics) -> Option<Self::Elem>;
    fn is_square_non_zero(&self, a: Self::Elem, m: &mut OpMetrics) -> bool;
    fn sqrt(&self, a: Self::Elem, m: &mut OpMetrics) -> Option<Self::Elem>;

    fn pow(&self, mut base: Self::Elem, mut exp: u64, m: &mut OpMetrics) -> Self::Elem {
        let mut acc = self.one();
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base, m);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, m);
            }
        }
        acc
    }
}

// ============================================================================
// 1. Prime Field F_p
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
    pub qnr: u64,
    pub q_odd: u64,
    pub s_two: u32,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p >= 3 && (p & 1) == 1);
        let mut q_odd = p - 1;
        let mut s_two = 0u32;
        while (q_odd & 1) == 0 {
            q_odd >>= 1;
            s_two += 1;
        }
        let mut tmp = Self {
            p,
            qnr: 2,
            q_odd,
            s_two,
        };
        if is_prime_u64(p) {
            let mut dummy = OpMetrics::default();
            let mut z = 2u64;
            while z < p && tmp.legendre(z, &mut dummy) != -1 {
                z += 1;
            }
            tmp.qnr = z;
        }
        tmp
    }

    #[inline]
    pub fn norm(&self, x: i128) -> u64 {
        let m = self.p as i128;
        let r = x % m;
        if r < 0 {
            (r + m) as u64
        } else {
            r as u64
        }
    }

    #[inline]
    pub fn add_u(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        m.fadd += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub_u(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        m.fadd += 1;
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline]
    pub fn neg_u(&self, a: u64, m: &mut OpMetrics) -> u64 {
        m.fadd += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul_u(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        m.fmul += 1;
        ((a as u128 * b as u128) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn sqr_u(&self, a: u64, m: &mut OpMetrics) -> u64 {
        m.fsqr += 1;
        ((a as u128 * a as u128) % (self.p as u128)) as u64
    }

    pub fn pow_u(&self, mut base: u64, mut exp: u64, m: &mut OpMetrics) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul_u(acc, base, m);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr_u(base, m);
            }
        }
        acc
    }

    pub fn inv_u(&self, a: u64, m: &mut OpMetrics) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return None;
        }
        m.finv += 1;
        let mut t: i128 = 0;
        let mut new_t: i128 = 1;
        let mut r: i128 = self.p as i128;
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
            t += self.p as i128;
        }
        Some(t as u64)
    }

    pub fn legendre(&self, a: u64, m: &mut OpMetrics) -> i8 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let e = self.pow_u(a, (self.p - 1) / 2, m);
        if e == 1 {
            1
        } else {
            -1
        }
    }

    pub fn sqrt_u(&self, a: u64, m: &mut OpMetrics) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.s_two == 1 {
            let r = self.pow_u(a, (self.p + 1) / 4, m);
            return if self.sqr_u(r, m) == a { Some(r) } else { None };
        }
        let w = self.pow_u(a, (self.q_odd - 1) / 2, m);
        let mut r = self.mul_u(a, w, m);
        let mut t = self.mul_u(r, w, m);
        let mut c = self.pow_u(self.qnr, self.q_odd, m);
        let mut m_exp = self.s_two;
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.sqr_u(t, m);
            while tt != 1 {
                if i >= m_exp {
                    return None;
                }
                tt = self.sqr_u(tt, m);
                i += 1;
            }
            if i >= m_exp {
                return None;
            }
            let mut b = c;
            for _ in 0..(m_exp - i - 1) {
                b = self.sqr_u(b, m);
            }
            r = self.mul_u(r, b, m);
            c = self.sqr_u(b, m);
            t = self.mul_u(t, c, m);
            m_exp = i;
        }
        Some(r)
    }
}

impl FieldCtx for Fp {
    type Elem = u64;

    #[inline]
    fn zero(&self) -> u64 {
        0
    }
    #[inline]
    fn one(&self) -> u64 {
        1
    }
    #[inline]
    fn from_u64(&self, v: u64) -> u64 {
        v % self.p
    }
    #[inline]
    fn from_i64(&self, v: i64) -> u64 {
        self.norm(v as i128)
    }
    #[inline]
    fn base_char(&self) -> u64 {
        self.p
    }
    #[inline]
    fn ext_deg(&self) -> u32 {
        1
    }
    #[inline]
    fn card(&self) -> u64 {
        self.p
    }
    #[inline]
    fn index_to_elem(&self, idx: u64) -> u64 {
        idx % self.p
    }
    #[inline]
    fn elem_to_index(&self, a: u64) -> u64 {
        a
    }
    #[inline]
    fn in_base_field(&self, _a: u64) -> bool {
        true
    }
    #[inline]
    fn add(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        self.add_u(a, b, m)
    }
    #[inline]
    fn sub(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        self.sub_u(a, b, m)
    }
    #[inline]
    fn neg(&self, a: u64, m: &mut OpMetrics) -> u64 {
        self.neg_u(a, m)
    }
    #[inline]
    fn mul(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        self.mul_u(a, b, m)
    }
    #[inline]
    fn sqr(&self, a: u64, m: &mut OpMetrics) -> u64 {
        self.sqr_u(a, m)
    }
    #[inline]
    fn inv(&self, a: u64, m: &mut OpMetrics) -> Option<u64> {
        self.inv_u(a, m)
    }
    #[inline]
    fn is_square_non_zero(&self, a: u64, m: &mut OpMetrics) -> bool {
        a != 0 && self.legendre(a, m) == 1
    }
    #[inline]
    fn sqrt(&self, a: u64, m: &mut OpMetrics) -> Option<u64> {
        self.sqrt_u(a, m)
    }
}

// ============================================================================
// 2. Quadratic Extension F_{q^2} = F_q[delta] / (delta^2 - d_ns) (Any Odd Prime q)
// ============================================================================

pub type Fq2Elem = [u64; 2];

#[derive(Clone, Debug)]
pub struct Fq2 {
    pub fp: Fp,
    pub d_ns: u64,
    pub q2: u64,
    pub qnr2: Fq2Elem,
    pub q2_odd: u64,
    pub s2_two: u32,
    qr_fq: Vec<i8>,
}

impl Fq2 {
    pub fn new(q: u64) -> Self {
        assert!(is_prime_u64(q) && q >= 5);
        let fp = Fp::new(q);
        // Prefer d_ns = q - 1 (-1) when q == 3 mod 4, otherwise fp.qnr
        let d_ns = if (q & 3) == 3 { q - 1 } else { fp.qnr };
        let mut qr_fq = vec![-1i8; q as usize];
        qr_fq[0] = 0;
        for x in 1..q {
            qr_fq[((x * x) % q) as usize] = 1;
        }
        let q2 = q * q;
        let mut q2_odd = q2 - 1;
        let mut s2_two = 0u32;
        while (q2_odd & 1) == 0 {
            q2_odd >>= 1;
            s2_two += 1;
        }
        let mut ctx = Self {
            fp,
            d_ns,
            q2,
            qnr2: [1, 1],
            q2_odd,
            s2_two,
            qr_fq,
        };
        let mut dummy = OpMetrics::default();
        for idx in 1..q2 {
            let cand = ctx.index_to_elem(idx);
            if !ctx.is_square_non_zero(cand, &mut dummy) {
                ctx.qnr2 = cand;
                break;
            }
        }
        ctx
    }

    #[inline]
    pub fn frob(&self, a: Fq2Elem, m: &mut OpMetrics) -> Fq2Elem {
        [a[0], self.fp.neg_u(a[1], m)]
    }

    #[inline]
    pub fn norm_fq(&self, a: Fq2Elem, m: &mut OpMetrics) -> u64 {
        // a0^2 - d_ns * a1^2
        let a0_2 = self.fp.sqr_u(a[0], m);
        let a1_2 = self.fp.sqr_u(a[1], m);
        let da1_2 = if self.d_ns == self.fp.p - 1 {
            self.fp.neg_u(a1_2, m)
        } else {
            self.fp.mul_u(self.d_ns, a1_2, m)
        };
        self.fp.sub_u(a0_2, da1_2, m)
    }
}

impl FieldCtx for Fq2 {
    type Elem = Fq2Elem;

    #[inline]
    fn zero(&self) -> Fq2Elem {
        [0, 0]
    }
    #[inline]
    fn one(&self) -> Fq2Elem {
        [1, 0]
    }
    #[inline]
    fn from_u64(&self, v: u64) -> Fq2Elem {
        [v % self.fp.p, 0]
    }
    #[inline]
    fn from_i64(&self, v: i64) -> Fq2Elem {
        [self.fp.norm(v as i128), 0]
    }
    #[inline]
    fn base_char(&self) -> u64 {
        self.fp.p
    }
    #[inline]
    fn ext_deg(&self) -> u32 {
        2
    }
    #[inline]
    fn card(&self) -> u64 {
        self.q2
    }
    #[inline]
    fn index_to_elem(&self, idx: u64) -> Fq2Elem {
        let q = self.fp.p;
        [idx % q, (idx / q) % q]
    }
    #[inline]
    fn elem_to_index(&self, a: Fq2Elem) -> u64 {
        a[0] + self.fp.p * a[1]
    }
    #[inline]
    fn in_base_field(&self, a: Fq2Elem) -> bool {
        a[1] == 0
    }
    #[inline]
    fn add(&self, a: Fq2Elem, b: Fq2Elem, m: &mut OpMetrics) -> Fq2Elem {
        [self.fp.add_u(a[0], b[0], m), self.fp.add_u(a[1], b[1], m)]
    }
    #[inline]
    fn sub(&self, a: Fq2Elem, b: Fq2Elem, m: &mut OpMetrics) -> Fq2Elem {
        [self.fp.sub_u(a[0], b[0], m), self.fp.sub_u(a[1], b[1], m)]
    }
    #[inline]
    fn neg(&self, a: Fq2Elem, m: &mut OpMetrics) -> Fq2Elem {
        [self.fp.neg_u(a[0], m), self.fp.neg_u(a[1], m)]
    }
    #[inline]
    fn mul(&self, a: Fq2Elem, b: Fq2Elem, m: &mut OpMetrics) -> Fq2Elem {
        let a0b0 = self.fp.mul_u(a[0], b[0], m);
        let a1b1 = self.fp.mul_u(a[1], b[1], m);
        let da1b1 = if self.d_ns == self.fp.p - 1 {
            self.fp.neg_u(a1b1, m)
        } else {
            self.fp.mul_u(self.d_ns, a1b1, m)
        };
        let re = self.fp.add_u(a0b0, da1b1, m);
        let a0b1 = self.fp.mul_u(a[0], b[1], m);
        let a1b0 = self.fp.mul_u(a[1], b[0], m);
        let im = self.fp.add_u(a0b1, a1b0, m);
        [re, im]
    }
    #[inline]
    fn sqr(&self, a: Fq2Elem, m: &mut OpMetrics) -> Fq2Elem {
        self.mul(a, a, m)
    }
    fn inv(&self, a: Fq2Elem, m: &mut OpMetrics) -> Option<Fq2Elem> {
        if a == [0, 0] {
            return None;
        }
        let nrm = self.norm_fq(a, m);
        let inrm = self.fp.inv_u(nrm, m)?;
        Some([
            self.fp.mul_u(a[0], inrm, m),
            self.fp.mul_u(self.fp.neg_u(a[1], m), inrm, m),
        ])
    }
    #[inline]
    fn is_square_non_zero(&self, a: Fq2Elem, m: &mut OpMetrics) -> bool {
        if a == [0, 0] {
            return false;
        }
        let nrm = self.norm_fq(a, m);
        self.qr_fq[nrm as usize] == 1
    }
    fn sqrt(&self, a: Fq2Elem, m: &mut OpMetrics) -> Option<Fq2Elem> {
        if a == [0, 0] {
            return Some([0, 0]);
        }
        if !self.is_square_non_zero(a, m) {
            return None;
        }
        let w = self.pow(a, (self.q2_odd - 1) / 2, m);
        let mut r = self.mul(a, w, m);
        let mut t = self.mul(r, w, m);
        let mut c = self.pow(self.qnr2, self.q2_odd, m);
        let mut m_exp = self.s2_two;
        while t != [1, 0] {
            let mut i = 1u32;
            let mut tt = self.sqr(t, m);
            while tt != [1, 0] {
                if i >= m_exp {
                    return None;
                }
                tt = self.sqr(tt, m);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m_exp - i - 1) {
                b = self.sqr(b, m);
            }
            r = self.mul(r, b, m);
            c = self.sqr(b, m);
            t = self.mul(t, c, m);
            m_exp = i;
        }
        Some(r)
    }
}

// ============================================================================
// 3. Cubic Extension F_{q^3} = F_q[theta] / (theta^3 - c_1 theta - c_0)
// ============================================================================

pub type Fq3Elem = [u64; 3];

#[derive(Clone, Debug)]
pub struct Fq3 {
    pub fp: Fp,
    pub c1: u64,
    pub c0: u64,
    pub q3: u64,
    pub theta_q: Fq3Elem,
    pub theta_q2: Fq3Elem,
    pub qnr3: Fq3Elem,
    pub q3_odd: u64,
    pub s3_two: u32,
    qr_fq: Vec<i8>,
}

impl Fq3 {
    pub fn new(q: u64) -> Self {
        assert!(is_prime_u64(q) && q >= 7);
        let fp = Fp::new(q);
        let mut dummy = OpMetrics::default();
        let mut found = None;
        'search: for c1 in 0..q {
            for c0 in 1..q {
                let mut has_root = false;
                for x in 0..q {
                    let x3 = fp.mul_u(fp.sqr_u(x, &mut dummy), x, &mut dummy);
                    let rhs = fp.add_u(fp.mul_u(c1, x, &mut dummy), c0, &mut dummy);
                    if x3 == rhs {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    found = Some((c1, c0));
                    break 'search;
                }
            }
        }
        let (c1, c0) = found.expect("irreducible cubic exists over F_q");
        let mut qr_fq = vec![-1i8; q as usize];
        qr_fq[0] = 0;
        for x in 1..q {
            qr_fq[((x * x) % q) as usize] = 1;
        }
        let q3 = q * q * q;
        let mut q3_odd = q3 - 1;
        let mut s3_two = 0u32;
        while (q3_odd & 1) == 0 {
            q3_odd >>= 1;
            s3_two += 1;
        }
        let mut res = Self {
            fp,
            c1,
            c0,
            q3,
            theta_q: [0, 1, 0],
            theta_q2: [0, 1, 0],
            qnr3: [1, 1, 0],
            q3_odd,
            s3_two,
            qr_fq,
        };
        let tq = res.pow([0, 1, 0], q, &mut dummy);
        let tq2 = res.pow(tq, q, &mut dummy);
        res.theta_q = tq;
        res.theta_q2 = tq2;
        for idx in 1..q3 {
            let cand = res.index_to_elem(idx);
            if !res.is_square_non_zero(cand, &mut dummy) {
                res.qnr3 = cand;
                break;
            }
        }
        res
    }

    pub const ZERO: Fq3Elem = [0, 0, 0];
    pub const ONE: Fq3Elem = [1, 0, 0];
    pub const THETA: Fq3Elem = [0, 1, 0];

    #[inline]
    pub fn scale(&self, k: u64, a: Fq3Elem, m: &mut OpMetrics) -> Fq3Elem {
        [
            self.fp.mul_u(k, a[0], m),
            self.fp.mul_u(k, a[1], m),
            self.fp.mul_u(k, a[2], m),
        ]
    }

    #[inline]
    pub fn frob(&self, a: Fq3Elem, m: &mut OpMetrics) -> Fq3Elem {
        let tq = self.theta_q;
        let tq_sq = self.sqr(tq, m);
        let p1 = self.scale(a[1], tq, m);
        let p2 = self.scale(a[2], tq_sq, m);
        self.add([a[0], 0, 0], self.add(p1, p2, m), m)
    }

    #[inline]
    pub fn norm_fq(&self, a: Fq3Elem, m: &mut OpMetrics) -> u64 {
        let aq = self.frob(a, m);
        let aq2 = self.frob(aq, m);
        let prod = self.mul(a, self.mul(aq, aq2, m), m);
        prod[0]
    }
}

impl FieldCtx for Fq3 {
    type Elem = Fq3Elem;

    #[inline]
    fn zero(&self) -> Fq3Elem {
        [0, 0, 0]
    }
    #[inline]
    fn one(&self) -> Fq3Elem {
        [1, 0, 0]
    }
    #[inline]
    fn from_u64(&self, v: u64) -> Fq3Elem {
        [v % self.fp.p, 0, 0]
    }
    #[inline]
    fn from_i64(&self, v: i64) -> Fq3Elem {
        [self.fp.norm(v as i128), 0, 0]
    }
    #[inline]
    fn base_char(&self) -> u64 {
        self.fp.p
    }
    #[inline]
    fn ext_deg(&self) -> u32 {
        3
    }
    #[inline]
    fn card(&self) -> u64 {
        self.q3
    }
    #[inline]
    fn index_to_elem(&self, idx: u64) -> Fq3Elem {
        let q = self.fp.p;
        [idx % q, (idx / q) % q, (idx / (q * q)) % q]
    }
    #[inline]
    fn elem_to_index(&self, a: Fq3Elem) -> u64 {
        let q = self.fp.p;
        a[0] + q * a[1] + q * q * a[2]
    }
    #[inline]
    fn in_base_field(&self, a: Fq3Elem) -> bool {
        a[1] == 0 && a[2] == 0
    }
    #[inline]
    fn add(&self, a: Fq3Elem, b: Fq3Elem, m: &mut OpMetrics) -> Fq3Elem {
        [
            self.fp.add_u(a[0], b[0], m),
            self.fp.add_u(a[1], b[1], m),
            self.fp.add_u(a[2], b[2], m),
        ]
    }
    #[inline]
    fn sub(&self, a: Fq3Elem, b: Fq3Elem, m: &mut OpMetrics) -> Fq3Elem {
        [
            self.fp.sub_u(a[0], b[0], m),
            self.fp.sub_u(a[1], b[1], m),
            self.fp.sub_u(a[2], b[2], m),
        ]
    }
    #[inline]
    fn neg(&self, a: Fq3Elem, m: &mut OpMetrics) -> Fq3Elem {
        [
            self.fp.neg_u(a[0], m),
            self.fp.neg_u(a[1], m),
            self.fp.neg_u(a[2], m),
        ]
    }
    #[inline]
    fn mul(&self, a: Fq3Elem, b: Fq3Elem, m: &mut OpMetrics) -> Fq3Elem {
        let mut d0 = self.fp.mul_u(a[0], b[0], m);
        let a0b1 = self.fp.mul_u(a[0], b[1], m);
        let a1b0 = self.fp.mul_u(a[1], b[0], m);
        let mut d1 = self.fp.add_u(a0b1, a1b0, m);

        let a0b2 = self.fp.mul_u(a[0], b[2], m);
        let a1b1 = self.fp.mul_u(a[1], b[1], m);
        let a2b0 = self.fp.mul_u(a[2], b[0], m);
        let mut d2 = self.fp.add_u(self.fp.add_u(a0b2, a1b1, m), a2b0, m);

        let a1b2 = self.fp.mul_u(a[1], b[2], m);
        let a2b1 = self.fp.mul_u(a[2], b[1], m);
        let d3 = self.fp.add_u(a1b2, a2b1, m);
        let d4 = self.fp.mul_u(a[2], b[2], m);

        let c1_d4 = self.fp.mul_u(self.c1, d4, m);
        let c0_d4 = self.fp.mul_u(self.c0, d4, m);
        let c1_d3 = self.fp.mul_u(self.c1, d3, m);
        let c0_d3 = self.fp.mul_u(self.c0, d3, m);
        d2 = self.fp.add_u(d2, c1_d4, m);
        d1 = self.fp.add_u(d1, self.fp.add_u(c0_d4, c1_d3, m), m);
        d0 = self.fp.add_u(d0, c0_d3, m);
        [d0, d1, d2]
    }
    #[inline]
    fn sqr(&self, a: Fq3Elem, m: &mut OpMetrics) -> Fq3Elem {
        self.mul(a, a, m)
    }
    fn inv(&self, a: Fq3Elem, m: &mut OpMetrics) -> Option<Fq3Elem> {
        if a == Self::ZERO {
            return None;
        }
        let aq = self.frob(a, m);
        let aq2 = self.frob(aq, m);
        let conj = self.mul(aq, aq2, m);
        let nrm = self.mul(a, conj, m)[0];
        let inv_nrm = self.fp.inv_u(nrm, m)?;
        Some(self.scale(inv_nrm, conj, m))
    }
    #[inline]
    fn is_square_non_zero(&self, a: Fq3Elem, m: &mut OpMetrics) -> bool {
        if a == Self::ZERO {
            return false;
        }
        let nrm = self.norm_fq(a, m);
        self.qr_fq[nrm as usize] == 1
    }
    fn sqrt(&self, a: Fq3Elem, m: &mut OpMetrics) -> Option<Fq3Elem> {
        if a == Self::ZERO {
            return Some(Self::ZERO);
        }
        if !self.is_square_non_zero(a, m) {
            return None;
        }
        if (self.q3 & 3) == 3 {
            return Some(self.pow(a, (self.q3 + 1) / 4, m));
        }
        let w = self.pow(a, (self.q3_odd - 1) / 2, m);
        let mut r = self.mul(a, w, m);
        let mut t = self.mul(r, w, m);
        let mut c = self.pow(self.qnr3, self.q3_odd, m);
        let mut m_exp = self.s3_two;
        while t != Self::ONE {
            let mut i = 1u32;
            let mut tt = self.sqr(t, m);
            while tt != Self::ONE {
                if i >= m_exp {
                    return None;
                }
                tt = self.sqr(tt, m);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m_exp - i - 1) {
                b = self.sqr(b, m);
            }
            r = self.mul(r, b, m);
            c = self.sqr(b, m);
            t = self.mul(t, c, m);
            m_exp = i;
        }
        Some(r)
    }
}

/// Exact `2`-core homogeneous RREF over `Z/nZ` (`n` prime), charging `Z/nZ` reductions into `m_la`
/// or separately returning `(rank, Option<kernel_vec>)` as soon as `col_g` is a pivot and `col_q` free.
pub fn rref_homog_mod_n(
    rows: &[Vec<u64>],
    ncols: usize,
    col_g: usize,
    n: u64,
    m: &mut OpMetrics,
) -> (usize, Option<Vec<u64>>) {
    assert!(ncols >= 2 && col_g + 1 < ncols);
    let col_q = ncols - 1;
    let fn_ctx = Fp::new(n);
    let mut mat: Vec<Vec<u64>> = rows.to_vec();
    let mut r_idx = 0usize;
    let mut pivs = Vec::with_capacity(ncols);

    for c in 0..ncols {
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r_idx) {
            if !row[c].is_multiple_of(n) {
                piv = Some(i);
                break;
            }
        }
        let Some(p_row) = piv else {
            continue;
        };
        mat.swap(r_idx, p_row);
        let inv = fn_ctx.inv_u(mat[r_idx][c], m).expect("prime modulus n");
        for slot in mat[r_idx].iter_mut().take(ncols).skip(c) {
            *slot = fn_ctx.mul_u(*slot, inv, m);
        }
        let piv_copy = mat[r_idx].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i != r_idx && row[c] != 0 {
                let fac = row[c];
                for (j, &pv) in piv_copy.iter().enumerate().skip(c) {
                    let prod = fn_ctx.mul_u(fac, pv, m);
                    row[j] = fn_ctx.sub_u(row[j], prod, m);
                }
            }
        }
        pivs.push(c);
        r_idx += 1;
    }

    assert!(
        !pivs.contains(&col_q),
        "Inconsistent homogeneous relation matrix (pivot at col_q)!"
    );
    let Some(r_g) = pivs.iter().position(|&c| c == col_g) else {
        return (r_idx, None);
    };
    if mat[r_g][col_q].is_multiple_of(n) {
        return (r_idx, None);
    }
    let mut vec = vec![0u64; ncols];
    vec[col_q] = 1;
    for (idx, &pc) in pivs.iter().enumerate() {
        vec[pc] = fn_ctx.neg_u(mat[idx][col_q], m);
    }
    if vec[col_g] == 0 {
        return (r_idx, None);
    }
    (r_idx, Some(vec))
}
