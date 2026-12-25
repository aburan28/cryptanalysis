#![forbid(unsafe_code)]

//! Exact arithmetic in F_q, F_{q^2}, and F_{q^3} (for odd primes q >= 5).

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Rng {
    state: u64,
}

impl Rng {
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

    pub fn gen_range(&mut self, n: u64) -> u64 {
        if n == 0 {
            return 0;
        }
        self.next_u64() % n
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn fp_pow(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            res = fp_mul(res, a, p);
        }
        a = fp_mul(a, a, p);
        e >>= 1;
    }
    res
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert_ne!(a % p, 0, "inversion of zero mod {p}");
    fp_pow(a, p - 2, p)
}

pub fn fp_legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

pub fn fp_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if fp_legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(a, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(a, q, p);
    let mut r = fp_pow(a, (q + 1) / 2, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul(t, t, p);
        while tt != 1 {
            tt = fp_mul(tt, tt, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r)
}

/// F_{p^2} = F_p[i] / (i^2 - nr), where nr is a quadratic non-residue mod p.
#[derive(Clone, Copy, Debug)]
pub struct Fp2Ctx {
    pub p: u64,
    pub nr: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2(pub u64, pub u64);

impl Fp2Ctx {
    pub fn new(p: u64) -> Self {
        let mut nr = 2u64;
        while fp_legendre(nr, p) != -1 {
            nr += 1;
        }
        Self { p, nr }
    }

    pub fn zero(self) -> Fp2 { Fp2(0, 0) }
    pub fn one(self) -> Fp2 { Fp2(1, 0) }
    pub fn from_fp(self, a: u64) -> Fp2 { Fp2(a % self.p, 0) }

    pub fn add(self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2(fp_add(a.0, b.0, self.p), fp_add(a.1, b.1, self.p))
    }
    pub fn sub(self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2(fp_sub(a.0, b.0, self.p), fp_sub(a.1, b.1, self.p))
    }
    pub fn neg(self, a: Fp2) -> Fp2 {
        Fp2(fp_neg(a.0, self.p), fp_neg(a.1, self.p))
    }
    pub fn mul(self, a: Fp2, b: Fp2) -> Fp2 {
        let p = self.p;
        let t0 = fp_mul(a.0, b.0, p);
        let t1 = fp_mul(a.1, b.1, p);
        let c0 = fp_add(t0, fp_mul(self.nr, t1, p), p);
        let c1 = fp_add(fp_mul(a.0, b.1, p), fp_mul(a.1, b.0, p), p);
        Fp2(c0, c1)
    }
    pub fn sq(self, a: Fp2) -> Fp2 { self.mul(a, a) }
    pub fn is_zero(self, a: Fp2) -> bool { a.0 == 0 && a.1 == 0 }
    pub fn legendre(self, a: Fp2) -> i8 {
        if self.is_zero(a) {
            return 0;
        }
        let norm = fp_sub(fp_mul(a.0, a.0, self.p), fp_mul(self.nr, fp_mul(a.1, a.1, self.p), self.p), self.p);
        fp_legendre(norm, self.p)
    }
}

/// F_{p^3} = F_p[t] / (t^3 + c2*t^2 + c1*t + c0), irreducible monic cubic.
#[derive(Clone, Copy, Debug)]
pub struct Fp3Ctx {
    pub p: u64,
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
    /// Frobenius image of t: t^p
    pub t_frob: Fp3,
    /// t^{2p}
    pub t2_frob: Fp3,
    /// Quadratic non-residue in F_{p^3}
    pub qnr: Fp3,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp3(pub u64, pub u64, pub u64);

impl Fp3 {
    pub const ZERO: Fp3 = Fp3(0, 0, 0);
    pub const ONE: Fp3 = Fp3(1, 0, 0);
    pub fn is_zero(self) -> bool { self.0 == 0 && self.1 == 0 && self.2 == 0 }
    pub fn from_fp(a: u64, p: u64) -> Fp3 { Fp3(a % p, 0, 0) }
}

fn poly3_has_root(c0: u64, c1: u64, c2: u64, p: u64) -> bool {
    for x in 0..p {
        let mut v = fp_add(x, c2, p);
        v = fp_add(fp_mul(v, x, p), c1, p);
        v = fp_add(fp_mul(v, x, p), c0, p);
        if v == 0 {
            return true;
        }
    }
    false
}

impl Fp3Ctx {
    pub fn new(p: u64) -> Self {
        let (c0, c1, c2) = find_irreducible_cubic(p);
        let mut ctx = Self {
            p,
            c0,
            c1,
            c2,
            t_frob: Fp3::ZERO,
            t2_frob: Fp3::ZERO,
            qnr: Fp3::ONE,
        };
        let t = Fp3(0, 1, 0);
        ctx.t_frob = ctx.pow(t, p as u128);
        ctx.t2_frob = ctx.sq(ctx.t_frob);
        // Find a quadratic non-residue in F_{p^3}
        let mut cand = Fp3(2 % p, 0, 0);
        if ctx.legendre(cand) != -1 {
            'search: for a2 in 0..p {
                for a1 in 0..p {
                    for a0 in 0..p {
                        let c = Fp3(a0, a1, a2);
                        if ctx.legendre(c) == -1 {
                            cand = c;
                            break 'search;
                        }
                    }
                }
            }
        }
        ctx.qnr = cand;
        ctx
    }

    pub fn add(self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3(
            fp_add(a.0, b.0, self.p),
            fp_add(a.1, b.1, self.p),
            fp_add(a.2, b.2, self.p),
        )
    }

    pub fn sub(self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3(
            fp_sub(a.0, b.0, self.p),
            fp_sub(a.1, b.1, self.p),
            fp_sub(a.2, b.2, self.p),
        )
    }

    pub fn neg(self, a: Fp3) -> Fp3 {
        Fp3(
            fp_neg(a.0, self.p),
            fp_neg(a.1, self.p),
            fp_neg(a.2, self.p),
        )
    }

    pub fn scale(self, a: Fp3, s: u64) -> Fp3 {
        Fp3(
            fp_mul(a.0, s, self.p),
            fp_mul(a.1, s, self.p),
            fp_mul(a.2, s, self.p),
        )
    }

    pub fn mul(self, a: Fp3, b: Fp3) -> Fp3 {
        let p = self.p;
        let d0 = fp_mul(a.0, b.0, p);
        let d1 = fp_add(fp_mul(a.0, b.1, p), fp_mul(a.1, b.0, p), p);
        let d2 = fp_add(
            fp_add(fp_mul(a.0, b.2, p), fp_mul(a.1, b.1, p), p),
            fp_mul(a.2, b.0, p),
            p,
        );
        let d3 = fp_add(fp_mul(a.1, b.2, p), fp_mul(a.2, b.1, p), p);
        let mut d4 = fp_mul(a.2, b.2, p);
        // Reduce t^4 = -c2 t^3 - c1 t^2 - c0 t
        let r3 = fp_sub(d3, fp_mul(d4, self.c2, p), p);
        let r2 = fp_sub(d2, fp_mul(d4, self.c1, p), p);
        let r1 = fp_sub(d1, fp_mul(d4, self.c0, p), p);
        let _ = d4;
        d4 = r3;
        // Reduce t^3 = -c2 t^2 - c1 t - c0
        let f2 = fp_sub(r2, fp_mul(d4, self.c2, p), p);
        let f1 = fp_sub(r1, fp_mul(d4, self.c1, p), p);
        let f0 = fp_sub(d0, fp_mul(d4, self.c0, p), p);
        Fp3(f0, f1, f2)
    }

    pub fn sq(self, a: Fp3) -> Fp3 {
        self.mul(a, a)
    }

    pub fn pow(self, mut a: Fp3, mut e: u128) -> Fp3 {
        let mut res = Fp3::ONE;
        while e > 0 {
            if e & 1 == 1 {
                res = self.mul(res, a);
            }
            a = self.sq(a);
            e >>= 1;
        }
        res
    }

    pub fn frob(self, a: Fp3) -> Fp3 {
        let s0 = Fp3(a.0, 0, 0);
        let s1 = self.scale(self.t_frob, a.1);
        let s2 = self.scale(self.t2_frob, a.2);
        self.add(self.add(s0, s1), s2)
    }

    pub fn frob2(self, a: Fp3) -> Fp3 {
        self.frob(self.frob(a))
    }

    pub fn trace(self, a: Fp3) -> u64 {
        let s = self.add(self.add(a, self.frob(a)), self.frob2(a));
        debug_assert_eq!(s.1, 0);
        debug_assert_eq!(s.2, 0);
        s.0
    }

    pub fn norm(self, a: Fp3) -> u64 {
        let n = self.mul(self.mul(a, self.frob(a)), self.frob2(a));
        debug_assert_eq!(n.1, 0);
        debug_assert_eq!(n.2, 0);
        n.0
    }

    pub fn inv(self, a: Fp3) -> Fp3 {
        assert!(!a.is_zero(), "F_p3 inversion of zero");
        let a1 = self.frob(a);
        let a2 = self.frob(a1);
        let prod12 = self.mul(a1, a2);
        let n = self.mul(a, prod12).0;
        self.scale(prod12, fp_inv(n, self.p))
    }

    #[allow(dead_code)]
    pub fn order_m1_half(self) -> u128 {
        let q3 = (self.p as u128) * (self.p as u128) * (self.p as u128);
        (q3 - 1) / 2
    }

    pub fn legendre(self, a: Fp3) -> i8 {
        if a.is_zero() {
            return 0;
        }
        // Since (p^3 - 1)/2 = (p - 1)/2 * (p^2 + p + 1), a is a square in F_{p^3}
        // iff norm(a) is a square in F_p!
        fp_legendre(self.norm(a), self.p)
    }

    pub fn sqrt(self, a: Fp3) -> Option<Fp3> {
        if a.is_zero() {
            return Some(Fp3::ZERO);
        }
        if self.legendre(a) != 1 {
            return None;
        }
        let q3 = (self.p as u128) * (self.p as u128) * (self.p as u128);
        if q3 % 4 == 3 {
            return Some(self.pow(a, (q3 + 1) / 4));
        }
        let mut q = q3 - 1;
        let mut s = 0u32;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut m = s;
        let mut c = self.pow(self.qnr, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, (q + 1) / 2);
        while t != Fp3::ONE {
            let mut i = 1u32;
            let mut tt = self.sq(t);
            while tt != Fp3::ONE {
                tt = self.sq(tt);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1));
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }

    pub fn from_index(self, mut idx: u64) -> Fp3 {
        let a0 = idx % self.p;
        idx /= self.p;
        let a1 = idx % self.p;
        idx /= self.p;
        let a2 = idx % self.p;
        Fp3(a0, a1, a2)
    }

    pub fn random(self, rng: &mut Rng) -> Fp3 {
        Fp3(rng.gen_range(self.p), rng.gen_range(self.p), rng.gen_range(self.p))
    }

    /// Evaluate linear form L(X,Y,Z) = X + t*Y + t^2*Z in F_{p^3}.
    pub fn linear_form(self, x: u64, y: u64, z: u64) -> Fp3 {
        Fp3(x % self.p, y % self.p, z % self.p)
    }
}

fn find_irreducible_cubic(p: u64) -> (u64, u64, u64) {
    // Prefer sparse t^3 + c1*t + c0
    for c1 in 0..p {
        for c0 in 1..p {
            if !poly3_has_root(c0, c1, 0, p) {
                return (c0, c1, 0);
            }
        }
    }
    for c2 in 1..p {
        for c1 in 0..p {
            for c0 in 1..p {
                if !poly3_has_root(c0, c1, c2, p) {
                    return (c0, c1, c2);
                }
            }
        }
    }
    unreachable!("no irreducible cubic found mod {p}");
}

pub fn is_subfield_trace(t: i64, q: u64) -> bool {
    let qi = q as i64;
    let bound = (2.0 * (q as f64).sqrt()).floor() as i64;
    for s in -bound..=bound {
        if s * s * s - 3 * qi * s == t {
            return true;
        }
    }
    false
}

pub fn is_ordinary_trace(t: i64, q: u64) -> bool {
    let qi = q as i64;
    t.rem_euclid(qi) != 0
}

pub fn count_ordinary_non_subfield_traces(q: u64) -> u64 {
    let q3 = (q as f64).powi(3);
    let bound = (2.0 * q3.sqrt()).floor() as i64;
    let mut count = 0u64;
    for t in -bound..=bound {
        if is_ordinary_trace(t, q) && !is_subfield_trace(t, q) {
            count += 1;
        }
    }
    count
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fp3_identities() {
        for p in [5u64, 7, 11, 13, 17, 19] {
            let ctx = Fp3Ctx::new(p);
            let a = Fp3(2 % p, 3 % p, 1 % p);
            let inv = ctx.inv(a);
            assert_eq!(ctx.mul(a, inv), Fp3::ONE);
            let f3 = ctx.frob(ctx.frob(ctx.frob(a)));
            assert_eq!(f3, a);
            let s = ctx.sq(a);
            let r = ctx.sqrt(s).expect("square must have sqrt");
            assert!(r == a || r == ctx.neg(a));
        }
    }
}
