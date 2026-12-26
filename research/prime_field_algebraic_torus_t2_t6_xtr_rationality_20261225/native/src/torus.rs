#![forbid(unsafe_code)]

use crate::arith::{add_mod, inv_mod, mul_mod, sub_mod};
use crate::prng::SplitMix64;

/// Element `c0 + c1 * i` of `F_{p^2} = F_p[i]/(i^2 + 1)` for primes `p == 3 mod 4`.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    #[inline]
    pub const fn new(c0: u64, c1: u64) -> Self {
        Self { c0, c1 }
    }

    #[inline]
    pub const fn zero() -> Self {
        Self { c0: 0, c1: 0 }
    }

    #[inline]
    pub const fn one() -> Self {
        Self { c0: 1, c1: 0 }
    }

    #[inline]
    pub fn from_fp(x: u64, p: u64) -> Self {
        Self { c0: x % p, c1: 0 }
    }

    #[inline]
    pub fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }

    #[inline]
    pub fn add(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, rhs.c0, p),
            c1: add_mod(self.c1, rhs.c1, p),
        }
    }

    #[inline]
    pub fn sub(self, rhs: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, rhs.c0, p),
            c1: sub_mod(self.c1, rhs.c1, p),
        }
    }

    /// Karatsuba multiplication in `F_{p^2}` (3 `F_p` multiplications).
    #[inline]
    pub fn mul(self, rhs: Self, p: u64) -> Self {
        let v0 = mul_mod(self.c0, rhs.c0, p);
        let v1 = mul_mod(self.c1, rhs.c1, p);
        let s0 = add_mod(self.c0, self.c1, p);
        let s1 = add_mod(rhs.c0, rhs.c1, p);
        let c0 = sub_mod(v0, v1, p);
        let c1 = sub_mod(sub_mod(mul_mod(s0, s1, p), v0, p), v1, p);
        Self { c0, c1 }
    }

    /// Squaring in `F_{p^2}` (2 `F_p` multiplications).
    #[inline]
    pub fn sq(self, p: u64) -> Self {
        let a_plus_b = add_mod(self.c0, self.c1, p);
        let a_minus_b = sub_mod(self.c0, self.c1, p);
        let c0 = mul_mod(a_plus_b, a_minus_b, p);
        let ab = mul_mod(self.c0, self.c1, p);
        let c1 = add_mod(ab, ab, p);
        Self { c0, c1 }
    }

    /// Conjugate / `p`-Frobenius (`a + b i |-> a - b i` since `p == 3 mod 4`).
    #[inline]
    pub fn conj(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: if self.c1 == 0 { 0 } else { p - self.c1 },
        }
    }

    /// Field norm `N_{F_{p^2}/F_p}(a + b i) = a^2 + b^2 mod p`.
    #[inline]
    pub fn norm(self, p: u64) -> u64 {
        add_mod(mul_mod(self.c0, self.c0, p), mul_mod(self.c1, self.c1, p), p)
    }

    pub fn inv(self, p: u64) -> Option<Self> {
        let n = self.norm(p);
        let n_inv = inv_mod(n, p)?;
        let cj = self.conj(p);
        Some(Self {
            c0: mul_mod(cj.c0, n_inv, p),
            c1: mul_mod(cj.c1, n_inv, p),
        })
    }

    pub fn pow_u64(mut self, mut exp: u64, p: u64) -> Self {
        let mut res = Self::one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(self, p);
            }
            self = self.sq(p);
            exp >>= 1;
        }
        res
    }

    pub fn pow_u128(mut self, mut exp: u128, p: u64) -> Self {
        let mut res = Self::one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(self, p);
            }
            self = self.sq(p);
            exp >>= 1;
        }
        res
    }

    pub fn scale(self, s: u64, p: u64) -> Self {
        Self {
            c0: mul_mod(self.c0, s, p),
            c1: mul_mod(self.c1, s, p),
        }
    }
}

/// Forward Cayley bijection `phi: F_p -> T_2(F_p) \ {1}`,
/// `phi(t) = (t + i)/(t - i) = ((t^2 - 1) + 2 t i)/(t^2 + 1)`.
pub fn cayley_forward(t: u64, p: u64) -> Fp2 {
    let t = t % p;
    let t2 = mul_mod(t, t, p);
    let den = add_mod(t2, 1, p);
    let den_inv = inv_mod(den, p).expect("t^2 + 1 != 0 mod p for p == 3 mod 4");
    let num0 = sub_mod(t2, 1, p);
    let num1 = add_mod(t, t, p);
    Fp2::new(mul_mod(num0, den_inv, p), mul_mod(num1, den_inv, p))
}

/// Inverse Cayley bijection `psi: T_2(F_p) \ {1} -> F_p`,
/// `psi(x + y i) = y / (1 - x) mod p`. Returns `None` iff `alpha == 1`.
pub fn cayley_inverse(alpha: Fp2, p: u64) -> Option<u64> {
    if alpha == Fp2::one() {
        return None;
    }
    let den = sub_mod(1, alpha.c0, p);
    let den_inv = inv_mod(den, p)?;
    Some(mul_mod(alpha.c1, den_inv, p))
}

/// Rational `T_2(F_p)` Cayley group law in affine `t`-coordinate:
/// `phi(t1) * phi(t2) == phi((t1*t2 - 1) / (t1 + t2))` (returns `None` iff product is `1`).
pub fn cayley_mul_law(t1: u64, t2: u64, p: u64) -> Option<u64> {
    let den = add_mod(t1, t2, p);
    if den == 0 {
        return None;
    }
    let num = sub_mod(mul_mod(t1, t2, p), 1, p);
    Some(mul_mod(num, inv_mod(den, p)?, p))
}

/// Projective Cayley element `(u + c i) / (u - c i) in T_2(F_p)`.
pub fn cayley_projective(u: i64, c: u64, p: u64) -> Fp2 {
    let u_fp = u.rem_euclid(p as i64) as u64;
    let c_fp = c % p;
    let num = Fp2::new(u_fp, c_fp);
    let den = Fp2::new(u_fp, if c_fp == 0 { 0 } else { p - c_fp });
    num.mul(den.inv(p).expect("u - c i invertible"), p)
}

/// Generate a generator `g` of the exact prime-order subgroup `G_q \subset T_2(F_p)`
/// where `p = 4q - 1` (`|T_2(F_p)| = 4q`, `|G_q| = q`).
pub fn gen_t2_subgroup_generator(p: u64, q: u64, rng: &mut SplitMix64) -> Fp2 {
    loop {
        let t = rng.gen_in(1, p);
        let alpha = cayley_forward(t, p);
        // Project into G_q by raising to the 4th power.
        let g = alpha.sq(p).sq(p);
        if g != Fp2::one() && g.pow_u64(q, p) == Fp2::one() {
            debug_assert_eq!(g.norm(p), 1);
            return g;
        }
    }
}

/// Element `a0 + a1 * w + a2 * w^2` of `F_{p^6} = F_{p^2}[w]/(w^3 - xi)`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Fp6 {
    pub a0: Fp2,
    pub a1: Fp2,
    pub a2: Fp2,
}

/// Context for `F_{p^6} = F_{p^2}[w]/(w^3 - xi)` where `xi in F_{p^2}^*` is a non-cube.
#[derive(Copy, Clone, Debug)]
pub struct Fp6Ctx {
    pub p: u64,
    pub xi: Fp2,
    pub zeta: Fp2,  // xi^{(p^2 - 1)/3}, primitive cube root of unity in F_{p^2}
    pub zeta2: Fp2, // zeta^2
}

impl Fp6Ctx {
    pub fn new(p: u64) -> Self {
        let exp = ((p as u128) * (p as u128) - 1) / 3;
        for k in 1u64..10_000 {
            let xi = Fp2::new(k % p, 1);
            let zeta = xi.pow_u128(exp, p);
            if zeta != Fp2::one() {
                let zeta2 = zeta.sq(p);
                debug_assert_eq!(zeta.mul(zeta2, p), Fp2::one());
                return Self { p, xi, zeta, zeta2 };
            }
        }
        panic!("failed to find non-cube in F_{{p^2}} for p={p}");
    }

    pub fn one(&self) -> Fp6 {
        Fp6 {
            a0: Fp2::one(),
            a1: Fp2::zero(),
            a2: Fp2::zero(),
        }
    }

    pub fn add(&self, x: Fp6, y: Fp6) -> Fp6 {
        Fp6 {
            a0: x.a0.add(y.a0, self.p),
            a1: x.a1.add(y.a1, self.p),
            a2: x.a2.add(y.a2, self.p),
        }
    }

    pub fn mul(&self, x: Fp6, y: Fp6) -> Fp6 {
        let p = self.p;
        let t0 = x.a0.mul(y.a0, p);
        let t1 = x.a0.mul(y.a1, p).add(x.a1.mul(y.a0, p), p);
        let t2 = x
            .a0
            .mul(y.a2, p)
            .add(x.a1.mul(y.a1, p), p)
            .add(x.a2.mul(y.a0, p), p);
        let t3 = x.a1.mul(y.a2, p).add(x.a2.mul(y.a1, p), p);
        let t4 = x.a2.mul(y.a2, p);
        Fp6 {
            a0: t0.add(t3.mul(self.xi, p), p),
            a1: t1.add(t4.mul(self.xi, p), p),
            a2: t2,
        }
    }

    pub fn pow_u128(&self, mut base: Fp6, mut exp: u128) -> Fp6 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    /// `p^2`-Frobenius `alpha |-> alpha^{p^2}` on `F_{p^6}`.
    pub fn frobenius_p2(&self, x: Fp6) -> Fp6 {
        Fp6 {
            a0: x.a0,
            a1: x.a1.mul(self.zeta, self.p),
            a2: x.a2.mul(self.zeta2, self.p),
        }
    }

    /// Explicit trace `Tr_{F_{p^6}/F_{p^2}}(alpha) = alpha + alpha^{p^2} + alpha^{p^4}`.
    pub fn trace_fp2(&self, x: Fp6) -> Fp2 {
        let x_p2 = self.frobenius_p2(x);
        let x_p4 = self.frobenius_p2(x_p2);
        let sum = self.add(self.add(x, x_p2), x_p4);
        debug_assert!(sum.a1.is_zero() && sum.a2.is_zero());
        sum.a0
    }

    /// Generate a non-trivial element `g in T_6(F_p) = ker(Phi_6(Frob))`
    /// satisfying `g^{p^2 - p + 1} == 1`.
    pub fn gen_t6_element(&self, rng: &mut SplitMix64) -> Fp6 {
        let p128 = self.p as u128;
        // (p^6 - 1) / (p^2 - p + 1) = (p^3 - 1) * (p + 1)
        let cofactor = (p128 * p128 * p128 - 1) * (p128 + 1);
        let phi6 = p128 * p128 - p128 + 1;
        loop {
            let alpha = Fp6 {
                a0: Fp2::new(rng.gen_range(self.p), rng.gen_range(self.p)),
                a1: Fp2::new(rng.gen_range(self.p), rng.gen_range(self.p)),
                a2: Fp2::new(rng.gen_range(self.p), rng.gen_range(self.p)),
            };
            if alpha.a0.is_zero() && alpha.a1.is_zero() && alpha.a2.is_zero() {
                continue;
            }
            let g = self.pow_u128(alpha, cofactor);
            if g != self.one() && self.pow_u128(g, phi6) == self.one() {
                return g;
            }
        }
    }
}

/// XTR third-order trace step: `c_{n+1} = c1 * c_n - c1^p * c_{n-1} + c_{n-2}` in `F_{p^2}`.
#[inline]
pub fn xtr_next_trace(c1: Fp2, c1_p: Fp2, c_n: Fp2, c_nm1: Fp2, c_nm2: Fp2, p: u64) -> Fp2 {
    let t1 = c1.mul(c_n, p);
    let t2 = c1_p.mul(c_nm1, p);
    t1.sub(t2, p).add(c_nm2, p)
}
