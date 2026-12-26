//! Exact zero-dependency tower field arithmetic: `F_{p^2}`, `F_{p^3}`, `F_{p^4}`, `F_{p^6}`.
//!
//! - `Fp2Ctx`: `F_p[u] / (u^2 - non_res)` where `non_res` is a QNR in `F_p` (`p - 1` when `p == 3 mod 4`).
//! - `Fp3Ctx`: `F_p[w] / (w^3 - c1 * w - c0)` where `w^3 - c1 * w - c0` is irreducible over `F_p`.
//! - `Fp4Ctx`: `F_{p^2}[v] / (v^2 - xi)` where `xi` is a non-square in `F_{p^2}`.
//! - `Fp6Ctx`: `F_{p^3}[v] / (v^2 - eta)` where `eta` is a non-square in `F_{p^3}`.

use crate::arith::{add_mod, canonical_qnr, inv_mod, mul_mod, neg_mod, sub_mod};

// ================================ F_{p^2} ================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct Fp2Ctx {
    pub p: u64,
    pub non_res: u64,
}

impl Fp2Ctx {
    pub fn new(p: u64) -> Self {
        Self {
            p,
            non_res: canonical_qnr(p),
        }
    }

    pub fn zero(&self) -> Fp2 {
        Fp2 { c0: 0, c1: 0 }
    }

    pub fn one(&self) -> Fp2 {
        Fp2 { c0: 1, c1: 0 }
    }

    pub fn embed_fp(&self, a: u64) -> Fp2 {
        Fp2 {
            c0: a % self.p,
            c1: 0,
        }
    }

    pub fn is_zero(&self, a: Fp2) -> bool {
        a.c0 == 0 && a.c1 == 0
    }

    pub fn add(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: add_mod(a.c0, b.c0, self.p),
            c1: add_mod(a.c1, b.c1, self.p),
        }
    }

    pub fn sub(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: sub_mod(a.c0, b.c0, self.p),
            c1: sub_mod(a.c1, b.c1, self.p),
        }
    }

    pub fn neg(&self, a: Fp2) -> Fp2 {
        Fp2 {
            c0: neg_mod(a.c0, self.p),
            c1: neg_mod(a.c1, self.p),
        }
    }

    pub fn mul(&self, a: Fp2, b: Fp2) -> Fp2 {
        let a0b0 = mul_mod(a.c0, b.c0, self.p);
        let a1b1 = mul_mod(a.c1, b.c1, self.p);
        let c0 = add_mod(a0b0, mul_mod(a1b1, self.non_res, self.p), self.p);
        let c1 = add_mod(
            mul_mod(a.c0, b.c1, self.p),
            mul_mod(a.c1, b.c0, self.p),
            self.p,
        );
        Fp2 { c0, c1 }
    }

    pub fn sq(&self, a: Fp2) -> Fp2 {
        self.mul(a, a)
    }

    pub fn norm(&self, a: Fp2) -> u64 {
        let a0s = mul_mod(a.c0, a.c0, self.p);
        let a1s = mul_mod(a.c1, a.c1, self.p);
        sub_mod(a0s, mul_mod(a1s, self.non_res, self.p), self.p)
    }

    pub fn inv(&self, a: Fp2) -> Option<Fp2> {
        let n = self.norm(a);
        let n_inv = inv_mod(n, self.p)?;
        Some(Fp2 {
            c0: mul_mod(a.c0, n_inv, self.p),
            c1: mul_mod(neg_mod(a.c1, self.p), n_inv, self.p),
        })
    }

    pub fn pow(&self, mut base: Fp2, mut exp: u128) -> Fp2 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }

    pub fn is_square(&self, a: Fp2) -> bool {
        if self.is_zero(a) {
            return true;
        }
        let order_m1 = u128::from(self.p) * u128::from(self.p) - 1;
        self.pow(a, order_m1 >> 1) == self.one()
    }

    /// Tonelli-Shanks square root in `F_{p^2}`.
    pub fn sqrt(&self, a: Fp2) -> Option<Fp2> {
        if self.is_zero(a) {
            return Some(self.zero());
        }
        let q_m1 = u128::from(self.p) * u128::from(self.p) - 1;
        if self.pow(a, q_m1 >> 1) != self.one() {
            return None;
        }
        let mut odd = q_m1;
        let mut s = 0u32;
        while odd & 1 == 0 {
            odd >>= 1;
            s += 1;
        }
        // Find a deterministic non-square in F_{p^2}
        let mut z = Fp2 { c0: 1, c1: 1 };
        let mut step = 1u64;
        while self.pow(z, q_m1 >> 1) == self.one() {
            step += 1;
            z = Fp2 {
                c0: step % self.p,
                c1: 1 + (step / self.p) % (self.p - 1),
            };
        }
        let mut m = s;
        let mut c = self.pow(z, odd);
        let mut t = self.pow(a, odd);
        let mut r = self.pow(a, (odd + 1) >> 1);
        while t != self.one() {
            let mut i = 1u32;
            let mut tt = self.sq(t);
            while tt != self.one() {
                tt = self.sq(tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sq(b);
            }
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        debug_assert_eq!(self.sq(r), a);
        Some(r)
    }
}

// ================================ F_{p^3} ================================

/// Element `c0 + c1*w + c2*w^2` of `F_p[w] / (w^3 - c1_mod*w - c0_mod)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp3 {
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct Fp3Ctx {
    pub p: u64,
    /// Reduction rule: `w^3 = m1 * w + m0` in `F_p`.
    pub m0: u64,
    pub m1: u64,
    /// Precomputed `w^p` and `w^{2p}` for fast Frobenius `a |-> a^p`.
    pub wp: Fp3,
    pub w2p: Fp3,
}

impl Fp3Ctx {
    /// Construct `F_{p^3} = F_p[w] / (w^3 - m1*w - m0)` by finding the first irreducible cubic.
    pub fn new(p: u64) -> Self {
        // First try binomials w^3 - m0 (possible when p == 1 mod 3), then trinomials w^3 - w - m0.
        let candidates: Vec<(u64, u64)> = (1..p)
            .map(|m0| (m0, 0u64))
            .chain((1..p).map(|m0| (m0, 1u64)))
            .chain((1..p).map(|m0| (m0, 2u64)))
            .collect();
        for (m0, m1) in candidates {
            if is_irreducible_cubic(p, m0, m1) {
                let mut ctx = Self {
                    p,
                    m0,
                    m1,
                    wp: Fp3 {
                        c0: 0,
                        c1: 1,
                        c2: 0,
                    },
                    w2p: Fp3 {
                        c0: 0,
                        c1: 0,
                        c2: 1,
                    },
                };
                let w = Fp3 {
                    c0: 0,
                    c1: 1,
                    c2: 0,
                };
                let wp = ctx.pow(w, u128::from(p));
                let w2p = ctx.sq(wp);
                ctx.wp = wp;
                ctx.w2p = w2p;
                return ctx;
            }
        }
        panic!("no irreducible cubic found over F_{p}");
    }

    pub fn zero(&self) -> Fp3 {
        Fp3 {
            c0: 0,
            c1: 0,
            c2: 0,
        }
    }

    pub fn one(&self) -> Fp3 {
        Fp3 {
            c0: 1,
            c1: 0,
            c2: 0,
        }
    }

    pub fn embed_fp(&self, a: u64) -> Fp3 {
        Fp3 {
            c0: a % self.p,
            c1: 0,
            c2: 0,
        }
    }

    pub fn is_zero(&self, a: Fp3) -> bool {
        a.c0 == 0 && a.c1 == 0 && a.c2 == 0
    }

    pub fn add(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c0: add_mod(a.c0, b.c0, self.p),
            c1: add_mod(a.c1, b.c1, self.p),
            c2: add_mod(a.c2, b.c2, self.p),
        }
    }

    pub fn sub(&self, a: Fp3, b: Fp3) -> Fp3 {
        Fp3 {
            c0: sub_mod(a.c0, b.c0, self.p),
            c1: sub_mod(a.c1, b.c1, self.p),
            c2: sub_mod(a.c2, b.c2, self.p),
        }
    }

    pub fn neg(&self, a: Fp3) -> Fp3 {
        Fp3 {
            c0: neg_mod(a.c0, self.p),
            c1: neg_mod(a.c1, self.p),
            c2: neg_mod(a.c2, self.p),
        }
    }

    pub fn scale(&self, a: Fp3, s: u64) -> Fp3 {
        Fp3 {
            c0: mul_mod(a.c0, s, self.p),
            c1: mul_mod(a.c1, s, self.p),
            c2: mul_mod(a.c2, s, self.p),
        }
    }

    pub fn mul(&self, a: Fp3, b: Fp3) -> Fp3 {
        let p = self.p;
        let d0 = mul_mod(a.c0, b.c0, p);
        let d1 = add_mod(mul_mod(a.c0, b.c1, p), mul_mod(a.c1, b.c0, p), p);
        let d2 = add_mod(
            add_mod(mul_mod(a.c0, b.c2, p), mul_mod(a.c1, b.c1, p), p),
            mul_mod(a.c2, b.c0, p),
            p,
        );
        let d3 = add_mod(mul_mod(a.c1, b.c2, p), mul_mod(a.c2, b.c1, p), p);
        let d4 = mul_mod(a.c2, b.c2, p);
        // Reduce w^4 = m1*w^2 + m0*w, w^3 = m1*w + m0
        let c0 = add_mod(d0, mul_mod(d3, self.m0, p), p);
        let c1 = add_mod(
            add_mod(d1, mul_mod(d3, self.m1, p), p),
            mul_mod(d4, self.m0, p),
            p,
        );
        let c2 = add_mod(d2, mul_mod(d4, self.m1, p), p);
        Fp3 { c0, c1, c2 }
    }

    pub fn sq(&self, a: Fp3) -> Fp3 {
        self.mul(a, a)
    }

    pub fn frob(&self, a: Fp3) -> Fp3 {
        let t0 = self.embed_fp(a.c0);
        let t1 = self.scale(self.wp, a.c1);
        let t2 = self.scale(self.w2p, a.c2);
        self.add(self.add(t0, t1), t2)
    }

    pub fn inv(&self, a: Fp3) -> Option<Fp3> {
        if self.is_zero(a) {
            return None;
        }
        // a^{-1} = (a^p * a^{p^2}) / N(a), where N(a) = a * a^p * a^{p^2} in F_p.
        let ap = self.frob(a);
        let ap2 = self.frob(ap);
        let conj = self.mul(ap, ap2);
        let norm_elem = self.mul(a, conj);
        debug_assert_eq!(norm_elem.c1, 0);
        debug_assert_eq!(norm_elem.c2, 0);
        let n_inv = inv_mod(norm_elem.c0, self.p)?;
        Some(self.scale(conj, n_inv))
    }

    pub fn pow(&self, mut base: Fp3, mut exp: u128) -> Fp3 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }

    pub fn is_square(&self, a: Fp3) -> bool {
        if self.is_zero(a) {
            return true;
        }
        let p = u128::from(self.p);
        let q_m1 = p * p * p - 1;
        self.pow(a, q_m1 >> 1) == self.one()
    }

    /// Tonelli-Shanks square root in `F_{p^3}`.
    pub fn sqrt(&self, a: Fp3) -> Option<Fp3> {
        if self.is_zero(a) {
            return Some(self.zero());
        }
        let p = u128::from(self.p);
        let q = p * p * p;
        let q_m1 = q - 1;
        if self.pow(a, q_m1 >> 1) != self.one() {
            return None;
        }
        if q % 4 == 3 {
            let r = self.pow(a, (q + 1) >> 2);
            debug_assert_eq!(self.sq(r), a);
            return Some(r);
        }
        let mut odd = q_m1;
        let mut s = 0u32;
        while odd & 1 == 0 {
            odd >>= 1;
            s += 1;
        }
        let mut step = 1u64;
        let mut z = Fp3 {
            c0: 1,
            c1: 1,
            c2: 0,
        };
        while self.pow(z, q_m1 >> 1) == self.one() {
            step += 1;
            z = Fp3 {
                c0: step % self.p,
                c1: 1 + (step / self.p) % (self.p - 1),
                c2: (step / (self.p * self.p)) % self.p,
            };
        }
        let mut m = s;
        let mut c = self.pow(z, odd);
        let mut t = self.pow(a, odd);
        let mut r = self.pow(a, (odd + 1) >> 1);
        while t != self.one() {
            let mut i = 1u32;
            let mut tt = self.sq(t);
            while tt != self.one() {
                tt = self.sq(tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sq(b);
            }
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        debug_assert_eq!(self.sq(r), a);
        Some(r)
    }
}

/// Check if cubic `f(w) = w^3 - m1*w - m0` is irreducible over `F_p`.
/// A cubic is irreducible iff it has no root in `F_p`, which holds iff `gcd(w^p - w, f(w)) == 1`.
fn is_irreducible_cubic(p: u64, m0: u64, m1: u64) -> bool {
    let mul_c = |a: [u64; 3], b: [u64; 3]| -> [u64; 3] {
        let d0 = mul_mod(a[0], b[0], p);
        let d1 = add_mod(mul_mod(a[0], b[1], p), mul_mod(a[1], b[0], p), p);
        let d2 = add_mod(
            add_mod(mul_mod(a[0], b[2], p), mul_mod(a[1], b[1], p), p),
            mul_mod(a[2], b[0], p),
            p,
        );
        let d3 = add_mod(mul_mod(a[1], b[2], p), mul_mod(a[2], b[1], p), p);
        let d4 = mul_mod(a[2], b[2], p);
        [
            add_mod(d0, mul_mod(d3, m0, p), p),
            add_mod(
                add_mod(d1, mul_mod(d3, m1, p), p),
                mul_mod(d4, m0, p),
                p,
            ),
            add_mod(d2, mul_mod(d4, m1, p), p),
        ]
    };
    // Compute w^p mod f(w)
    let mut base = [0u64, 1, 0];
    let mut res = [1u64, 0, 0];
    let mut exp = p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_c(res, base);
        }
        base = mul_c(base, base);
        exp >>= 1;
    }
    // g(w) = w^p - w mod f(w)
    let g = [res[0], sub_mod(res[1], 1, p), res[2]];
    let f = vec![neg_mod(m0, p), neg_mod(m1, p), 0, 1];
    let gv = trim_poly(vec![g[0], g[1], g[2]]);
    if gv.is_empty() {
        return false;
    }
    poly_gcd(&f, &gv, p).len() == 1
}

fn trim_poly(mut a: Vec<u64>) -> Vec<u64> {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

fn poly_rem(mut a: Vec<u64>, b: &[u64], p: u64) -> Vec<u64> {
    a = trim_poly(a);
    let db = b.len() - 1;
    let lead_inv = inv_mod(b[db], p).unwrap();
    while a.len() >= b.len() {
        let da = a.len() - 1;
        let coeff = mul_mod(a[da], lead_inv, p);
        let shift = da - db;
        for i in 0..=db {
            a[shift + i] = sub_mod(a[shift + i], mul_mod(coeff, b[i], p), p);
        }
        a = trim_poly(a);
    }
    a
}

fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = trim_poly(a.to_vec());
    let mut y = trim_poly(b.to_vec());
    while !y.is_empty() {
        let r = poly_rem(x, &y, p);
        x = y;
        y = r;
    }
    x
}

// ================================ F_{p^4} ================================

/// Element `c0 + c1*v` of `F_{p^2}[v] / (v^2 - xi)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp4 {
    pub c0: Fp2,
    pub c1: Fp2,
}

#[derive(Clone, Copy, Debug)]
pub struct Fp4Ctx {
    pub fp2: Fp2Ctx,
    pub xi: Fp2,
}

impl Fp4Ctx {
    pub fn new(p: u64) -> Self {
        let fp2 = Fp2Ctx::new(p);
        let mut step = 1u64;
        let mut xi = Fp2 { c0: 1, c1: 1 };
        while fp2.is_square(xi) {
            step += 1;
            xi = Fp2 {
                c0: step % p,
                c1: 1 + (step / p) % (p - 1),
            };
        }
        Self { fp2, xi }
    }

    pub fn zero(&self) -> Fp4 {
        Fp4 {
            c0: self.fp2.zero(),
            c1: self.fp2.zero(),
        }
    }

    pub fn one(&self) -> Fp4 {
        Fp4 {
            c0: self.fp2.one(),
            c1: self.fp2.zero(),
        }
    }

    pub fn embed_fp(&self, a: u64) -> Fp4 {
        Fp4 {
            c0: self.fp2.embed_fp(a),
            c1: self.fp2.zero(),
        }
    }

    pub fn add(&self, a: Fp4, b: Fp4) -> Fp4 {
        Fp4 {
            c0: self.fp2.add(a.c0, b.c0),
            c1: self.fp2.add(a.c1, b.c1),
        }
    }

    pub fn sub(&self, a: Fp4, b: Fp4) -> Fp4 {
        Fp4 {
            c0: self.fp2.sub(a.c0, b.c0),
            c1: self.fp2.sub(a.c1, b.c1),
        }
    }

    pub fn mul(&self, a: Fp4, b: Fp4) -> Fp4 {
        let a0b0 = self.fp2.mul(a.c0, b.c0);
        let a1b1 = self.fp2.mul(a.c1, b.c1);
        let c0 = self.fp2.add(a0b0, self.fp2.mul(a1b1, self.xi));
        let c1 = self
            .fp2
            .add(self.fp2.mul(a.c0, b.c1), self.fp2.mul(a.c1, b.c0));
        Fp4 { c0, c1 }
    }

    pub fn sq(&self, a: Fp4) -> Fp4 {
        self.mul(a, a)
    }

    pub fn inv(&self, a: Fp4) -> Option<Fp4> {
        let norm = self
            .fp2
            .sub(self.fp2.sq(a.c0), self.fp2.mul(self.fp2.sq(a.c1), self.xi));
        let n_inv = self.fp2.inv(norm)?;
        Some(Fp4 {
            c0: self.fp2.mul(a.c0, n_inv),
            c1: self.fp2.mul(self.fp2.neg(a.c1), n_inv),
        })
    }

    pub fn pow(&self, mut base: Fp4, mut exp: u128) -> Fp4 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }
}

// ================================ F_{p^6} ================================

/// Element `c0 + c1*v` of `F_{p^3}[v] / (v^2 - eta)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp6 {
    pub c0: Fp3,
    pub c1: Fp3,
}

#[derive(Clone, Copy, Debug)]
pub struct Fp6Ctx {
    pub fp3: Fp3Ctx,
    pub eta: Fp3,
}

impl Fp6Ctx {
    pub fn new(p: u64) -> Self {
        let fp3 = Fp3Ctx::new(p);
        let mut step = 1u64;
        let mut eta = Fp3 {
            c0: 1,
            c1: 1,
            c2: 0,
        };
        while fp3.is_square(eta) {
            step += 1;
            eta = Fp3 {
                c0: step % p,
                c1: 1 + (step / p) % (p - 1),
                c2: (step / (p * p)) % p,
            };
        }
        Self { fp3, eta }
    }

    pub fn zero(&self) -> Fp6 {
        Fp6 {
            c0: self.fp3.zero(),
            c1: self.fp3.zero(),
        }
    }

    pub fn one(&self) -> Fp6 {
        Fp6 {
            c0: self.fp3.one(),
            c1: self.fp3.zero(),
        }
    }

    pub fn embed_fp(&self, a: u64) -> Fp6 {
        Fp6 {
            c0: self.fp3.embed_fp(a),
            c1: self.fp3.zero(),
        }
    }

    pub fn add(&self, a: Fp6, b: Fp6) -> Fp6 {
        Fp6 {
            c0: self.fp3.add(a.c0, b.c0),
            c1: self.fp3.add(a.c1, b.c1),
        }
    }

    pub fn sub(&self, a: Fp6, b: Fp6) -> Fp6 {
        Fp6 {
            c0: self.fp3.sub(a.c0, b.c0),
            c1: self.fp3.sub(a.c1, b.c1),
        }
    }

    pub fn mul(&self, a: Fp6, b: Fp6) -> Fp6 {
        let a0b0 = self.fp3.mul(a.c0, b.c0);
        let a1b1 = self.fp3.mul(a.c1, b.c1);
        let c0 = self.fp3.add(a0b0, self.fp3.mul(a1b1, self.eta));
        let c1 = self
            .fp3
            .add(self.fp3.mul(a.c0, b.c1), self.fp3.mul(a.c1, b.c0));
        Fp6 { c0, c1 }
    }

    pub fn sq(&self, a: Fp6) -> Fp6 {
        self.mul(a, a)
    }

    pub fn inv(&self, a: Fp6) -> Option<Fp6> {
        let norm = self
            .fp3
            .sub(self.fp3.sq(a.c0), self.fp3.mul(self.fp3.sq(a.c1), self.eta));
        let n_inv = self.fp3.inv(norm)?;
        Some(Fp6 {
            c0: self.fp3.mul(a.c0, n_inv),
            c1: self.fp3.mul(self.fp3.neg(a.c1), n_inv),
        })
    }

    pub fn pow(&self, mut base: Fp6, mut exp: u128) -> Fp6 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }
}
