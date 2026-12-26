//! Exact finite-field arithmetic for `GF(q^n)` (`SmallField` Zech-log table for `q^n <= 10^6`,
//! and `PolyField7` compact polynomial-basis arithmetic for `GF(11^7)` with `11^7 = 19,487,171`).

/// Deterministic SplitMix64 PRNG (matching `SEEDS.json`).
#[derive(Clone, Copy, Debug)]
pub struct Rng(u64);

impl Rng {
    pub const fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub const fn with_tag(master_seed: u64, tag: u64) -> Self {
        Self(master_seed ^ tag.wrapping_mul(0x9E37_79B9_7F4A_7C15))
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn below(&mut self, n: u32) -> u32 {
        (self.next_u64() % u64::from(n)) as u32
    }

    pub fn below_usize(&mut self, n: usize) -> usize {
        (self.next_u64() % (n as u64)) as usize
    }
}

/// Zech-log finite field `GF(q^n)` for prime `q` (`0` = zero, `e >= 1` = `alpha^(e - 1)`).
pub struct SmallField {
    pub q: u32,
    pub n: u32,
    pub size: u32,
    pub m: u32,
    pub zech: Vec<u32>,
    pub idx_of: Vec<u32>,
    pub el_of: Vec<u32>,
}

impl SmallField {
    pub fn build(q: u32, n: u32) -> Self {
        let size = q.pow(n);
        let m = size - 1;
        let nn = n as usize;
        let digits = |mut i: u32| -> Vec<u32> {
            let mut v = vec![0u32; nn];
            for slot in &mut v {
                *slot = i % q;
                i /= q;
            }
            v
        };
        let index = |v: &[u32]| -> u32 {
            let mut i = 0u32;
            for &c in v.iter().rev() {
                i = i * q + c;
            }
            i
        };
        for cand in 0..size {
            let md = digits(cand);
            for s in 0..q {
                let mut exp_idx = vec![0u32; m as usize];
                let mut cur = vec![0u32; nn];
                cur[0] = 1;
                let mut ok = true;
                for slot in &mut exp_idx {
                    let ci = index(&cur);
                    if ci == 0 || (ci == 1 && *slot != 0) {
                        ok = false;
                        break;
                    }
                    *slot = ci;
                    let mut nx = vec![0u32; nn];
                    let top = cur[nn - 1];
                    for i in 0..nn {
                        let sh = if i > 0 { cur[i - 1] } else { 0 };
                        nx[i] = (sh + (q - md[i]) * top + s * cur[i]) % q;
                    }
                    cur = nx;
                }
                if !ok {
                    continue;
                }
                // Re-verify primitive period (no earlier return to 1)
                let mut distinct = true;
                for (k, &ci) in exp_idx.iter().enumerate() {
                    if k > 0 && ci == 1 {
                        distinct = false;
                        break;
                    }
                }
                if !distinct || index(&cur) != 1 {
                    continue;
                }
                let mut el_of = vec![0u32; size as usize];
                let mut idx_of = vec![0u32; size as usize];
                for (k, &ci) in exp_idx.iter().enumerate() {
                    el_of[ci as usize] = k as u32 + 1;
                    idx_of[k + 1] = ci;
                }
                let mut zech = vec![0u32; m as usize];
                for (k, &ci) in exp_idx.iter().enumerate() {
                    let mut dv = digits(ci);
                    dv[0] = (dv[0] + 1) % q;
                    zech[k] = el_of[index(&dv) as usize];
                }
                return Self {
                    q,
                    n,
                    size,
                    m,
                    zech,
                    idx_of,
                    el_of,
                };
            }
        }
        panic!("could not construct primitive GF({q}^{n})");
    }

    #[inline]
    pub fn mul(&self, a: u32, b: u32) -> u32 {
        if a == 0 || b == 0 {
            0
        } else {
            let s = a + b - 2;
            (if s >= self.m { s - self.m } else { s }) + 1
        }
    }

    #[inline]
    pub fn inv(&self, a: u32) -> u32 {
        debug_assert!(a != 0);
        (self.m - (a - 1)) % self.m + 1
    }

    #[inline]
    pub fn neg(&self, a: u32) -> u32 {
        if a == 0 {
            0
        } else {
            (a - 1 + self.m / 2) % self.m + 1
        }
    }

    #[inline]
    pub fn add(&self, a: u32, b: u32) -> u32 {
        if a == 0 {
            return b;
        }
        if b == 0 {
            return a;
        }
        let dlt = if b >= a { b - a } else { b + self.m - a };
        let z = self.zech[dlt as usize];
        if z == 0 {
            0
        } else {
            let s = a + z - 2;
            (if s >= self.m { s - self.m } else { s }) + 1
        }
    }

    #[inline]
    pub fn sub(&self, a: u32, b: u32) -> u32 {
        self.add(a, self.neg(b))
    }

    #[inline]
    pub fn div(&self, a: u32, b: u32) -> u32 {
        self.mul(a, self.inv(b))
    }

    #[inline]
    pub fn frob(&self, a: u32) -> u32 {
        if a == 0 {
            0
        } else {
            (((a - 1) as u64 * u64::from(self.q)) % u64::from(self.m)) as u32 + 1
        }
    }

    #[inline]
    pub fn frobk(&self, a: u32, qk: u64) -> u32 {
        if a == 0 {
            0
        } else {
            (((a - 1) as u64 * qk) % u64::from(self.m)) as u32 + 1
        }
    }

    #[inline]
    pub fn is_sq(&self, a: u32) -> bool {
        a == 0 || (a - 1).is_multiple_of(2)
    }

    #[inline]
    pub fn sqrt(&self, a: u32) -> Option<u32> {
        if a == 0 {
            return Some(0);
        }
        if (a - 1) % 2 == 1 {
            None
        } else {
            Some((a - 1) / 2 + 1)
        }
    }

    #[inline]
    pub fn int(&self, c: i64) -> u32 {
        self.el_of[c.rem_euclid(i64::from(self.q)) as usize]
    }

    #[inline]
    pub fn pow(&self, a: u32, e: u64) -> u32 {
        if e == 0 {
            return 1;
        }
        if a == 0 {
            return 0;
        }
        (((a - 1) as u64 * (e % u64::from(self.m))) % u64::from(self.m)) as u32 + 1
    }

    #[inline]
    pub fn in_fq(&self, a: u32) -> bool {
        self.frob(a) == a
    }

    #[inline]
    pub fn characteristic(&self) -> u32 {
        let mut p = 2;
        while !self.q.is_multiple_of(p) {
            p += 1;
        }
        p
    }
}

/// Compact polynomial-basis field `GF(p^7) = F_p[t] / (t^7 + c1*t + c0)` for odd prime `p`
/// (used for exact exhaustive `q = 11, n = 7` enumeration where `11^7 = 19,487,171`).
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub struct Fp7Elem(pub [u16; 7]);

pub struct PolyField7 {
    pub p: u32,
    pub c1: u32,
    pub c0: u32,
    pub inv_p: Vec<u16>,
    /// Precomputed Frobenius matrix: `frob_basis[i] = t^(p * i) mod f(t)`.
    pub frob_basis: [[u16; 7]; 7],
}

impl PolyField7 {
    pub const ZERO: Fp7Elem = Fp7Elem([0; 7]);
    pub const ONE: Fp7Elem = Fp7Elem([1, 0, 0, 0, 0, 0, 0]);

    pub fn build(p: u32) -> Self {
        let mut inv_p = vec![0u16; p as usize];
        for a in 1..p {
            let mut b = 1u32;
            while (a * b) % p != 1 {
                b += 1;
            }
            inv_p[a as usize] = b as u16;
        }
        // Find first irreducible trinomial t^7 + c1*t + c0 over F_p via Rabin test
        for c1 in 1..p {
            for c0 in 1..p {
                let mut f = Self {
                    p,
                    c1,
                    c0,
                    inv_p: inv_p.clone(),
                    frob_basis: [[0; 7]; 7],
                };
                if f.is_trinomial_irreducible() {
                    // Precompute Frobenius images of t^0..t^6
                    let t = Fp7Elem([0, 1, 0, 0, 0, 0, 0]);
                    let tp = f.pow(t, u64::from(p));
                    let mut cur = Self::ONE;
                    let mut basis = [[0u16; 7]; 7];
                    for slot in &mut basis {
                        *slot = cur.0;
                        cur = f.mul(cur, tp);
                    }
                    f.frob_basis = basis;
                    return f;
                }
            }
        }
        panic!("no irreducible trinomial t^7 + c1*t + c0 over F_{p}");
    }

    fn is_trinomial_irreducible(&self) -> bool {
        // Rabin test for degree 7 (prime): irreducible iff t^(p^7) == t and t^p != t
        let t = Fp7Elem([0, 1, 0, 0, 0, 0, 0]);
        let tp = self.pow(t, u64::from(self.p));
        if tp == t {
            return false;
        }
        let mut cur = tp;
        for _ in 1..7 {
            cur = self.pow(cur, u64::from(self.p));
        }
        cur == t
    }

    #[inline]
    pub fn from_fp(&self, c: u32) -> Fp7Elem {
        Fp7Elem([(c % self.p) as u16, 0, 0, 0, 0, 0, 0])
    }

    #[inline]
    pub fn from_i64(&self, c: i64) -> Fp7Elem {
        self.from_fp(c.rem_euclid(i64::from(self.p)) as u32)
    }

    #[inline]
    pub fn encode(&self, a: Fp7Elem) -> u32 {
        let mut v = 0u32;
        for &c in a.0.iter().rev() {
            v = v * self.p + u32::from(c);
        }
        v
    }

    #[inline]
    pub fn decode(&self, mut v: u32) -> Fp7Elem {
        let mut c = [0u16; 7];
        for slot in &mut c {
            *slot = (v % self.p) as u16;
            v /= self.p;
        }
        Fp7Elem(c)
    }

    #[inline]
    pub fn in_fp(&self, a: Fp7Elem) -> bool {
        a.0[1] == 0
            && a.0[2] == 0
            && a.0[3] == 0
            && a.0[4] == 0
            && a.0[5] == 0
            && a.0[6] == 0
    }

    #[inline]
    pub fn add(&self, a: Fp7Elem, b: Fp7Elem) -> Fp7Elem {
        let p = self.p as u16;
        let mut c = [0u16; 7];
        for (i, slot) in c.iter_mut().enumerate() {
            let s = a.0[i] + b.0[i];
            *slot = if s >= p { s - p } else { s };
        }
        Fp7Elem(c)
    }

    #[inline]
    pub fn neg(&self, a: Fp7Elem) -> Fp7Elem {
        let p = self.p as u16;
        let mut c = [0u16; 7];
        for (i, slot) in c.iter_mut().enumerate() {
            *slot = if a.0[i] == 0 { 0 } else { p - a.0[i] };
        }
        Fp7Elem(c)
    }

    #[inline]
    pub fn sub(&self, a: Fp7Elem, b: Fp7Elem) -> Fp7Elem {
        let p = self.p as u16;
        let mut c = [0u16; 7];
        for (i, slot) in c.iter_mut().enumerate() {
            *slot = if a.0[i] >= b.0[i] {
                a.0[i] - b.0[i]
            } else {
                a.0[i] + p - b.0[i]
            };
        }
        Fp7Elem(c)
    }

    #[inline]
    pub fn mul(&self, a: Fp7Elem, b: Fp7Elem) -> Fp7Elem {
        let mut tmp = [0u32; 13];
        for i in 0..7 {
            let ai = u32::from(a.0[i]);
            if ai == 0 {
                continue;
            }
            for j in 0..7 {
                tmp[i + j] += ai * u32::from(b.0[j]);
            }
        }
        let p = self.p;
        let neg_c1 = (p - self.c1) % p;
        let neg_c0 = (p - self.c0) % p;
        // Reduce degrees 12 down to 7 using t^7 = -c1*t - c0
        for k in (7..13).rev() {
            let v = tmp[k] % p;
            if v != 0 {
                tmp[k - 6] += v * neg_c1;
                tmp[k - 7] += v * neg_c0;
            }
        }
        let mut out = [0u16; 7];
        for i in 0..7 {
            out[i] = (tmp[i] % p) as u16;
        }
        Fp7Elem(out)
    }

    #[inline]
    pub fn frob(&self, a: Fp7Elem) -> Fp7Elem {
        let mut acc = [0u32; 7];
        for i in 0..7 {
            let ai = u32::from(a.0[i]);
            if ai == 0 {
                continue;
            }
            for (j, slot) in acc.iter_mut().enumerate() {
                *slot += ai * u32::from(self.frob_basis[i][j]);
            }
        }
        let p = self.p;
        let mut out = [0u16; 7];
        for j in 0..7 {
            out[j] = (acc[j] % p) as u16;
        }
        Fp7Elem(out)
    }

    pub fn pow(&self, mut base: Fp7Elem, mut exp: u64) -> Fp7Elem {
        let mut acc = Self::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    /// Extended Euclidean algorithm in `F_p[t]` for exact inversion.
    pub fn inv(&self, a: Fp7Elem) -> Fp7Elem {
        assert!(a != Self::ZERO, "division by zero in PolyField7");
        let p = self.p;
        let mut r0 = [0u32; 8];
        r0[7] = 1;
        r0[1] = self.c1;
        r0[0] = self.c0;
        let mut d0 = 7usize;

        let mut r1 = [0u32; 8];
        let mut d1 = 0usize;
        for (i, slot) in r1.iter_mut().enumerate().take(7) {
            *slot = u32::from(a.0[i]);
            if *slot != 0 {
                d1 = i;
            }
        }

        let mut t0 = [0u32; 8];
        let mut t1 = [0u32; 8];
        t1[0] = 1;

        while d1 > 0 {
            let mut rem = r0;
            let mut drem = d0;
            let mut qpoly = [0u32; 8];
            let inv_lead = u32::from(self.inv_p[r1[d1] as usize]);
            while drem >= d1 && rem[drem] != 0 {
                let shift = drem - d1;
                let coef = (rem[drem] * inv_lead) % p;
                qpoly[shift] = coef;
                for j in 0..=d1 {
                    let sub = (coef * r1[j]) % p;
                    rem[shift + j] = (rem[shift + j] + p - sub) % p;
                }
                while drem > 0 && rem[drem] == 0 {
                    drem -= 1;
                }
            }
            // t_new = t0 - q * t1
            let mut tnew = t0;
            for i in 0..=d0.saturating_sub(d1) {
                if qpoly[i] == 0 {
                    continue;
                }
                for j in 0..7 {
                    if i + j < 8 && t1[j] != 0 {
                        let sub = (qpoly[i] * t1[j]) % p;
                        tnew[i + j] = (tnew[i + j] + p - sub) % p;
                    }
                }
            }
            r0 = r1;
            d0 = d1;
            r1 = rem;
            d1 = drem;
            t0 = t1;
            t1 = tnew;
        }
        let inv_const = u32::from(self.inv_p[r1[0] as usize]);
        let mut out = [0u16; 7];
        for i in 0..7 {
            out[i] = ((t1[i] * inv_const) % p) as u16;
        }
        Fp7Elem(out)
    }

    #[inline]
    pub fn div(&self, a: Fp7Elem, b: Fp7Elem) -> Fp7Elem {
        self.mul(a, self.inv(b))
    }

    /// Number of roots of monic cubic `f(x) = x^3 + a*x + b` in `GF(p^7)` via exact
    /// `deg gcd(x^(p^7) - x, f(x))` using Frobenius-chain polynomial exponentiation.
    pub fn cubic_root_count(&self, a: Fp7Elem, b: Fp7Elem) -> u32 {
        // Compute x^(p^7) mod f(x) by applying x -> x^p seven times modulo f(x)
        let f = [b, a, Self::ZERO, Self::ONE];
        // Multiply two degree-<=2 polynomials modulo f(x)
        let poly_mul_mod = |u: [Fp7Elem; 3], v: [Fp7Elem; 3]| -> [Fp7Elem; 3] {
            let mut w = [Self::ZERO; 5];
            for i in 0..3 {
                for j in 0..3 {
                    w[i + j] = self.add(w[i + j], self.mul(u[i], v[j]));
                }
            }
            // Reduce w[4], w[3] using x^3 = -a*x - b
            for k in (3..5).rev() {
                let c = w[k];
                if c != Self::ZERO {
                    w[k - 2] = self.sub(w[k - 2], self.mul(c, a));
                    w[k - 3] = self.sub(w[k - 3], self.mul(c, b));
                }
            }
            [w[0], w[1], w[2]]
        };
        let poly_pow_mod = |mut base: [Fp7Elem; 3], mut exp: u64| -> [Fp7Elem; 3] {
            let mut acc = [Self::ONE, Self::ZERO, Self::ZERO];
            while exp > 0 {
                if exp & 1 == 1 {
                    acc = poly_mul_mod(acc, base);
                }
                base = poly_mul_mod(base, base);
                exp >>= 1;
            }
            acc
        };
        // x^p mod f, then compose via repeated powering by p (7 times total = p^7)
        let mut xp = [Self::ZERO, Self::ONE, Self::ZERO];
        for _ in 0..7 {
            xp = poly_pow_mod(xp, u64::from(self.p));
        }
        // g = x^(p^7) - x mod f
        let g = [xp[0], self.sub(xp[1], Self::ONE), xp[2]];
        // Polynomial gcd(f, g) in GF(p^7)[x]
        let mut r0 = f.to_vec();
        while r0.last() == Some(&Self::ZERO) {
            r0.pop();
        }
        let mut r1 = g.to_vec();
        while r1.last() == Some(&Self::ZERO) {
            r1.pop();
        }
        while !r1.is_empty() {
            let mut rem = r0;
            let d1 = r1.len() - 1;
            let inv_l = self.inv(r1[d1]);
            while rem.len() > d1 {
                let drem = rem.len() - 1;
                let coef = self.mul(rem[drem], inv_l);
                let shift = drem - d1;
                for j in 0..=d1 {
                    rem[shift + j] = self.sub(rem[shift + j], self.mul(coef, r1[j]));
                }
                while rem.last() == Some(&Self::ZERO) {
                    rem.pop();
                }
            }
            r0 = r1;
            r1 = rem;
        }
        // Degree of gcd = number of distinct roots in GF(p^7)
        (r0.len() as u32).saturating_sub(1)
    }
}
