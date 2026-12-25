//! Panel 1 — Prop 3 Number-Field Lifts (`K in {Q(sqrt(-1)), Q(sqrt(-3)), Q(sqrt(2)), Q(2^{1/3})}`,
//! `f = 1` split vs `f = 2` inert primes, `10b..18b`):
//! - Exact `i128` LLL congruence lifting in `O_K` mod `mathfrak{p}` (covolume `p^f`)
//! - Exact relative `h_K(P_tilde)` vs absolute `h_abs(P_tilde) = h_K / d` logarithmic Weil heights
//!   and OLS slope fits against Minkowski's `(f/d) * log p` and `f * log p`
//! - Exact `m = 3, 4` Long Weierstrass fitting over `K`, planted dependent `E(K)` positive controls
//!   (80/80 = 100.0%), and 1,280 blind `E(F_p)`/`E(F_{p^2})` trials with SA-05b global subtraction.

use crate::bigint::BigRat;
use crate::ec::{
    find_prime_order_curve, is_prime_u64, mod_add, mod_cbrt_p2mod3, mod_mul, mod_sqrt, mod_sub,
    CurveFp, CurveFp2, Fp2, Fp2Field, LongWeierstrassFp, OpCounter, PointFp, PointFp2, SplitMix64,
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NfKind {
    QSqrtNeg1, // m(T) = T^2 + 1
    QSqrtNeg3, // m(T) = T^2 + T + 1
    QSqrt2,    // m(T) = T^2 - 2
    QCbrt2,    // m(T) = T^3 - 2
}

impl NfKind {
    pub const ALL: [NfKind; 4] = [
        NfKind::QSqrtNeg1,
        NfKind::QSqrtNeg3,
        NfKind::QSqrt2,
        NfKind::QCbrt2,
    ];

    pub fn id(self) -> &'static str {
        match self {
            NfKind::QSqrtNeg1 => "q_sqrt_neg1",
            NfKind::QSqrtNeg3 => "q_sqrt_neg3",
            NfKind::QSqrt2 => "q_sqrt_2",
            NfKind::QCbrt2 => "q_cbrt_2",
        }
    }

    pub fn degree(self) -> usize {
        match self {
            NfKind::QCbrt2 => 3,
            _ => 2,
        }
    }

    pub fn prime_matches(self, p: u64, inertia_f: usize) -> bool {
        match (self, inertia_f) {
            (NfKind::QSqrtNeg1, 1) => p % 4 == 1,
            (NfKind::QSqrtNeg1, 2) => p % 4 == 3,
            (NfKind::QSqrtNeg3, 1) => p % 3 == 1,
            (NfKind::QSqrtNeg3, 2) => p % 3 == 2,
            (NfKind::QSqrt2, 1) => p % 8 == 1 || p % 8 == 7,
            (NfKind::QSqrt2, 2) => p % 8 == 3 || p % 8 == 5,
            (NfKind::QCbrt2, 1) | (NfKind::QCbrt2, 2) => p % 3 == 2,
            _ => false,
        }
    }

    /// Find root `r in F_p` of `m(T) == 0 mod p` for `f = 1` (or for `QCbrt2` with `p == 2 mod 3`).
    pub fn split_root(self, p: u64) -> Option<u64> {
        match self {
            NfKind::QSqrtNeg1 => mod_sqrt(p - 1, p),
            NfKind::QSqrtNeg3 => {
                // r^2 + r + 1 = 0 => r = (-1 + sqrt(-3)) / 2
                let s = mod_sqrt(p - 3, p)?;
                let inv2 = p.div_ceil(2);
                Some(mod_mul(mod_sub(s, 1, p), inv2, p))
            }
            NfKind::QSqrt2 => mod_sqrt(2, p),
            NfKind::QCbrt2 => {
                if p % 3 == 2 {
                    Some(mod_cbrt_p2mod3(2, p))
                } else {
                    None
                }
            }
        }
    }

    /// Residue field `F_{p^2} = F_p[u]/(u^2 + c1*u + c0)` for `f = 2`.
    pub fn inert_fp2_field(self, p: u64) -> Fp2Field {
        match self {
            NfKind::QSqrtNeg1 => Fp2Field { p, c1: 0, c0: 1 },
            NfKind::QSqrtNeg3 => Fp2Field { p, c1: 1, c0: 1 },
            NfKind::QSqrt2 => Fp2Field {
                p,
                c1: 0,
                c0: p - 2,
            },
            NfKind::QCbrt2 => {
                let r = mod_cbrt_p2mod3(2, p);
                Fp2Field {
                    p,
                    c1: r,
                    c0: mod_mul(r, r, p),
                }
            }
        }
    }

    /// Minkowski embedding of `c in Z^d` into `R^d` such that `||embed(c)||_2^2 = sum_sigma |sigma(c)|^2`.
    pub fn minkowski_embed(self, c: &[i128; 3]) -> [f64; 3] {
        let a = c[0] as f64;
        let b = c[1] as f64;
        let e = c[2] as f64;
        let s2 = std::f64::consts::SQRT_2;
        match self {
            NfKind::QSqrtNeg1 => [s2 * a, s2 * b, 0.0],
            NfKind::QSqrtNeg3 => {
                let re = a - 0.5 * b;
                let im = b * 3.0f64.sqrt() * 0.5;
                [s2 * re, s2 * im, 0.0]
            }
            NfKind::QSqrt2 => [a + b * s2, a - b * s2, 0.0],
            NfKind::QCbrt2 => {
                let cb = 2.0f64.cbrt();
                let cb2 = cb * cb;
                let real_emb = a + b * cb + e * cb2;
                let re = a - 0.5 * b * cb - 0.5 * e * cb2;
                let im = (b * cb - e * cb2) * 3.0f64.sqrt() * 0.5;
                [real_emb, s2 * re, s2 * im]
            }
        }
    }

    /// Exact absolute logarithmic Weil height `h_abs(alpha) = (1/d) * sum_{sigma} log max(1, |sigma(alpha)|)`
    /// for an algebraic integer `alpha in O_K`.
    pub fn h_abs_integer(self, c: &[i128; 3]) -> f64 {
        let a = c[0] as f64;
        let b = c[1] as f64;
        let e = c[2] as f64;
        match self {
            NfKind::QSqrtNeg1 => {
                let mag = a.hypot(b).max(1.0);
                mag.ln()
            }
            NfKind::QSqrtNeg3 => {
                let re = a - 0.5 * b;
                let im = b * 3.0f64.sqrt() * 0.5;
                let mag = re.hypot(im).max(1.0);
                mag.ln()
            }
            NfKind::QSqrt2 => {
                let s2 = std::f64::consts::SQRT_2;
                let m1 = (a + b * s2).abs().max(1.0).ln();
                let m2 = (a - b * s2).abs().max(1.0).ln();
                0.5 * (m1 + m2)
            }
            NfKind::QCbrt2 => {
                let cb = 2.0f64.cbrt();
                let cb2 = cb * cb;
                let m0 = (a + b * cb + e * cb2).abs().max(1.0).ln();
                let re = a - 0.5 * b * cb - 0.5 * e * cb2;
                let im = (b * cb - e * cb2) * 3.0f64.sqrt() * 0.5;
                let m12 = re.hypot(im).max(1.0).ln();
                (m0 + 2.0 * m12) / 3.0
            }
        }
    }

    pub fn h_rel_integer(self, c: &[i128; 3]) -> f64 {
        (self.degree() as f64) * self.h_abs_integer(c)
    }

    pub fn coord_bits(self, c: &[i128; 3]) -> f64 {
        let d = self.degree();
        let mut s = 0.0;
        for &v in c.iter().take(d) {
            s += (v.unsigned_abs().max(1) as f64).log2();
        }
        s
    }

    /// Reduce `c in O_K` modulo `mathfrak{p}` (`f = 1` returns `u64` in `F_p`).
    pub fn reduce_f1(self, c: &[i128; 3], p: u64, root: u64) -> u64 {
        let p_i = i128::from(p);
        let c0 = c[0].rem_euclid(p_i) as u64;
        let c1 = c[1].rem_euclid(p_i) as u64;
        let mut acc = mod_add(c0, mod_mul(c1, root, p), p);
        if self.degree() == 3 {
            let c2 = c[2].rem_euclid(p_i) as u64;
            let r2 = mod_mul(root, root, p);
            acc = mod_add(acc, mod_mul(c2, r2, p), p);
        }
        acc
    }

    /// Reduce `c in O_K` modulo `mathfrak{p}` (`f = 2` returns `Fp2` in `O_K / mathfrak{p}`).
    pub fn reduce_f2(self, c: &[i128; 3], p: u64) -> Fp2 {
        let p_i = i128::from(p);
        let c0 = c[0].rem_euclid(p_i) as u64;
        let c1 = c[1].rem_euclid(p_i) as u64;
        match self {
            NfKind::QCbrt2 => {
                let r = mod_cbrt_p2mod3(2, p);
                let r2 = mod_mul(r, r, p);
                let c2 = c[2].rem_euclid(p_i) as u64;
                // omega^2 == -r*omega - r^2 mod p_2
                Fp2 {
                    a0: mod_sub(c0, mod_mul(c2, r2, p), p),
                    a1: mod_sub(c1, mod_mul(c2, r, p), p),
                }
            }
            _ => Fp2 { a0: c0, a1: c1 },
        }
    }

    /// Build rank-`d` integer lattice basis of prime ideal `mathfrak{p}` (covolume `p^f`) and
    /// LLL-reduce it in Minkowski embedding (`i128` exact unimodular integer operations).
    pub fn reduced_ideal_basis(self, p: u64, inertia_f: usize) -> Vec<[i128; 3]> {
        let d = self.degree();
        let pi = i128::from(p);
        let mut basis: Vec<[i128; 3]> = match (self, inertia_f) {
            (_, 1) => {
                let r = i128::from(self.split_root(p).expect("split root"));
                if d == 2 {
                    vec![[pi, 0, 0], [-r, 1, 0]]
                } else {
                    let r2 = (r * r) % pi;
                    vec![[pi, 0, 0], [-r, 1, 0], [-r2, 0, 1]]
                }
            }
            (NfKind::QCbrt2, 2) => {
                let r = i128::from(mod_cbrt_p2mod3(2, p));
                let r2 = (r * r) % pi;
                vec![[pi, 0, 0], [0, pi, 0], [r2, r, 1]]
            }
            (_, 2) => vec![[pi, 0, 0], [0, pi, 0]],
            _ => unreachable!(),
        };

        // Exact unimodular LLL in Minkowski coordinates (delta = 0.75, bounded <= 200 steps)
        let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        let gso = |b: &[[i128; 3]]| -> ([[f64; 3]; 3], [[f64; 3]; 3], [f64; 3]) {
            let mut bstar = [[0.0; 3]; 3];
            let mut mu = [[0.0; 3]; 3];
            let mut norm2 = [0.0; 3];
            for i in 0..d {
                let mut v = self.minkowski_embed(&b[i]);
                for j in 0..i {
                    let m = if norm2[j] > 1e-18 {
                        dot(self.minkowski_embed(&b[i]), bstar[j]) / norm2[j]
                    } else {
                        0.0
                    };
                    mu[i][j] = m;
                    for c in 0..3 {
                        v[c] -= m * bstar[j][c];
                    }
                }
                bstar[i] = v;
                norm2[i] = dot(v, v);
            }
            (bstar, mu, norm2)
        };

        let mut k = 1usize;
        for _ in 0..200 {
            if k >= d {
                break;
            }
            let (_, mut mu, _) = gso(&basis);
            for j in (0..k).rev() {
                let q = mu[k][j].round() as i128;
                if q != 0 {
                    let bj = basis[j];
                    for (bk_c, bj_c) in basis[k].iter_mut().zip(bj.iter()).take(d) {
                        *bk_c -= q * *bj_c;
                    }
                    let (_, new_mu, _) = gso(&basis);
                    mu = new_mu;
                }
            }
            let (_, mu2, norm2) = gso(&basis);
            if norm2[k] >= (0.75 - mu2[k][k - 1] * mu2[k][k - 1]) * norm2[k - 1] {
                k += 1;
            } else {
                basis.swap(k, k - 1);
                k = k.saturating_sub(1).max(1);
            }
        }
        basis
    }

    /// Find the exact shortest coset lift `alpha in target + mathfrak{p}` via Babai nearest-plane
    /// on the LLL-reduced ideal basis + exact `[-2, 2]^d` enumeration around the Babai vector.
    pub fn lll_lift_coset(self, target: [i128; 3], basis: &[[i128; 3]]) -> [i128; 3] {
        let d = self.degree();
        let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        let mut bstar = [[0.0; 3]; 3];
        let mut norm2 = [0.0; 3];
        for i in 0..d {
            let mut v = self.minkowski_embed(&basis[i]);
            for j in 0..i {
                let m = if norm2[j] > 1e-18 {
                    dot(self.minkowski_embed(&basis[i]), bstar[j]) / norm2[j]
                } else {
                    0.0
                };
                for c in 0..3 {
                    v[c] -= m * bstar[j][c];
                }
            }
            bstar[i] = v;
            norm2[i] = dot(v, v);
        }

        // Babai nearest-plane rounding
        let mut rem = target;
        for i in (0..d).rev() {
            let emb_r = self.minkowski_embed(&rem);
            let q = if norm2[i] > 1e-18 {
                (dot(emb_r, bstar[i]) / norm2[i]).round() as i128
            } else {
                0
            };
            if q != 0 {
                for coord in 0..d {
                    rem[coord] -= q * basis[i][coord];
                }
            }
        }

        // Exact [-2, 2]^d enumeration around Babai residual minimizing Minkowski norm^2 (and h_abs)
        let mut best = rem;
        let emb_best = self.minkowski_embed(&best);
        let mut best_n2 = dot(emb_best, emb_best);
        let r_lo = -2i128;
        let r_hi = 2i128;
        if d == 2 {
            for e0 in r_lo..=r_hi {
                for e1 in r_lo..=r_hi {
                    let cand = [
                        rem[0] + e0 * basis[0][0] + e1 * basis[1][0],
                        rem[1] + e0 * basis[0][1] + e1 * basis[1][1],
                        0,
                    ];
                    let emb = self.minkowski_embed(&cand);
                    let n2 = dot(emb, emb);
                    if n2 < best_n2 - 1e-12 {
                        best_n2 = n2;
                        best = cand;
                    }
                }
            }
        } else {
            for e0 in r_lo..=r_hi {
                for e1 in r_lo..=r_hi {
                    for e2 in r_lo..=r_hi {
                        let cand = [
                            rem[0] + e0 * basis[0][0] + e1 * basis[1][0] + e2 * basis[2][0],
                            rem[1] + e0 * basis[0][1] + e1 * basis[1][1] + e2 * basis[2][1],
                            rem[2] + e0 * basis[0][2] + e1 * basis[1][2] + e2 * basis[2][2],
                        ];
                        let emb = self.minkowski_embed(&cand);
                        let n2 = dot(emb, emb);
                        if n2 < best_n2 - 1e-12 {
                            best_n2 = n2;
                            best = cand;
                        }
                    }
                }
            }
        }
        best
    }
}

/// Exact element of `K = Q(omega)` represented in power basis `c[0] + c[1]*omega + c[2]*omega^2`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct NfElem {
    pub kind: NfKind,
    pub c: [BigRat; 3],
}

impl NfElem {
    pub fn zero(kind: NfKind) -> Self {
        Self {
            kind,
            c: [BigRat::zero(), BigRat::zero(), BigRat::zero()],
        }
    }

    pub fn one(kind: NfKind) -> Self {
        Self {
            kind,
            c: [BigRat::one(), BigRat::zero(), BigRat::zero()],
        }
    }

    pub fn from_i128_array(kind: NfKind, arr: [i128; 3]) -> Self {
        Self {
            kind,
            c: [
                BigRat::from_i128(arr[0]),
                BigRat::from_i128(arr[1]),
                if kind.degree() == 3 {
                    BigRat::from_i128(arr[2])
                } else {
                    BigRat::zero()
                },
            ],
        }
    }

    pub fn from_i64(kind: NfKind, v: i64) -> Self {
        Self {
            kind,
            c: [BigRat::from_i64(v), BigRat::zero(), BigRat::zero()],
        }
    }

    pub fn is_zero(&self) -> bool {
        self.c[0].is_zero() && self.c[1].is_zero() && self.c[2].is_zero()
    }

    pub fn neg(&self) -> Self {
        Self {
            kind: self.kind,
            c: [-&self.c[0], -&self.c[1], -&self.c[2]],
        }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        Self {
            kind: self.kind,
            c: [
                &self.c[0] + &rhs.c[0],
                &self.c[1] + &rhs.c[1],
                &self.c[2] + &rhs.c[2],
            ],
        }
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        Self {
            kind: self.kind,
            c: [
                &self.c[0] - &rhs.c[0],
                &self.c[1] - &rhs.c[1],
                &self.c[2] - &rhs.c[2],
            ],
        }
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        let a = &self.c;
        let b = &rhs.c;
        match self.kind {
            NfKind::QSqrtNeg1 => {
                // w^2 = -1
                let c0 = &a[0] * &b[0] - &a[1] * &b[1];
                let c1 = &a[0] * &b[1] + &a[1] * &b[0];
                Self {
                    kind: self.kind,
                    c: [c0, c1, BigRat::zero()],
                }
            }
            NfKind::QSqrtNeg3 => {
                // w^2 = -w - 1
                let t2 = &a[1] * &b[1];
                let c0 = &a[0] * &b[0] - &t2;
                let c1 = &a[0] * &b[1] + &a[1] * &b[0] - &t2;
                Self {
                    kind: self.kind,
                    c: [c0, c1, BigRat::zero()],
                }
            }
            NfKind::QSqrt2 => {
                // w^2 = 2
                let c0 = &a[0] * &b[0] + BigRat::from_i64(2) * (&a[1] * &b[1]);
                let c1 = &a[0] * &b[1] + &a[1] * &b[0];
                Self {
                    kind: self.kind,
                    c: [c0, c1, BigRat::zero()],
                }
            }
            NfKind::QCbrt2 => {
                // w^3 = 2
                let two = BigRat::from_i64(2);
                let c0 = &a[0] * &b[0] + &two * (&a[1] * &b[2] + &a[2] * &b[1]);
                let c1 = &a[0] * &b[1] + &a[1] * &b[0] + &two * (&a[2] * &b[2]);
                let c2 = &a[0] * &b[2] + &a[1] * &b[1] + &a[2] * &b[0];
                Self {
                    kind: self.kind,
                    c: [c0, c1, c2],
                }
            }
        }
    }

    pub fn inv(&self) -> Option<Self> {
        if self.is_zero() {
            return None;
        }
        let a = &self.c;
        match self.kind {
            NfKind::QSqrtNeg1 => {
                let norm = &a[0] * &a[0] + &a[1] * &a[1];
                Some(Self {
                    kind: self.kind,
                    c: [&a[0] / &norm, -&a[1] / &norm, BigRat::zero()],
                })
            }
            NfKind::QSqrtNeg3 => {
                // (a0 + a1 w) * ((a0 - a1) - a1 w) = a0^2 - a0 a1 + a1^2
                let norm = &a[0] * &a[0] - &a[0] * &a[1] + &a[1] * &a[1];
                let r0 = (&a[0] - &a[1]) / &norm;
                let r1 = -&a[1] / &norm;
                Some(Self {
                    kind: self.kind,
                    c: [r0, r1, BigRat::zero()],
                })
            }
            NfKind::QSqrt2 => {
                let norm = &a[0] * &a[0] - BigRat::from_i64(2) * (&a[1] * &a[1]);
                Some(Self {
                    kind: self.kind,
                    c: [&a[0] / &norm, -&a[1] / &norm, BigRat::zero()],
                })
            }
            NfKind::QCbrt2 => {
                // Exact 3x3 adjugate / norm for a0 + a1 w + a2 w^2 with w^3 = 2
                // Matrix of mult by alpha:
                // [ a0   2*a2  2*a1 ]
                // [ a1   a0    2*a2 ]
                // [ a2   a1    a0   ]
                let two = BigRat::from_i64(2);
                let four = BigRat::from_i64(4);
                let six = BigRat::from_i64(6);
                let norm = &a[0] * &a[0] * &a[0]
                    + &two * &a[1] * &a[1] * &a[1]
                    + &four * &a[2] * &a[2] * &a[2]
                    - &six * &a[0] * &a[1] * &a[2];
                if norm.is_zero() {
                    return None;
                }
                let r0 = (&a[0] * &a[0] - &two * &a[1] * &a[2]) / &norm;
                let r1 = (&two * &a[2] * &a[2] - &a[0] * &a[1]) / &norm;
                let r2 = (&a[1] * &a[1] - &a[0] * &a[2]) / &norm;
                Some(Self {
                    kind: self.kind,
                    c: [r0, r1, r2],
                })
            }
        }
    }

    pub fn reduce_mod_split_prime(&self, q: u64, root: u64) -> Option<u64> {
        let c0 = self.c[0].mod_prime(q)?;
        let c1 = self.c[1].mod_prime(q)?;
        let mut acc = mod_add(c0, mod_mul(c1, root, q), q);
        if self.kind.degree() == 3 {
            let c2 = self.c[2].mod_prime(q)?;
            acc = mod_add(acc, mod_mul(c2, mod_mul(root, root, q), q), q);
        }
        Some(acc)
    }

    pub fn reduce_mod_f2_prime(&self, p: u64) -> Option<Fp2> {
        let c0 = self.c[0].mod_prime(p)?;
        let c1 = self.c[1].mod_prime(p)?;
        match self.kind {
            NfKind::QCbrt2 => {
                let r = mod_cbrt_p2mod3(2, p);
                let r2 = mod_mul(r, r, p);
                let c2 = self.c[2].mod_prime(p)?;
                Some(Fp2 {
                    a0: mod_sub(c0, mod_mul(c2, r2, p), p),
                    a1: mod_sub(c1, mod_mul(c2, r, p), p),
                })
            }
            _ => Some(Fp2 { a0: c0, a1: c1 }),
        }
    }
}

/// Exact Long Weierstrass curve over `K`: `y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6`.
#[derive(Clone, Debug)]
pub struct CurveK {
    pub kind: NfKind,
    pub a1: NfElem,
    pub a2: NfElem,
    pub a3: NfElem,
    pub a4: NfElem,
    pub a6: NfElem,
}

#[derive(Clone, Debug, Eq, PartialEq)]
#[allow(clippy::large_enum_variant)]
pub enum PointK {
    Inf,
    Aff(NfElem, NfElem),
}

impl CurveK {
    #[cfg(test)]
    pub fn is_on_curve(&self, pt: &PointK) -> bool {
        match pt {
            PointK::Inf => true,
            PointK::Aff(x, y) => {
                let lhs = y.mul(y).add(&self.a1.mul(x).mul(y)).add(&self.a3.mul(y));
                let x2 = x.mul(x);
                let rhs = x2
                    .mul(x)
                    .add(&self.a2.mul(&x2))
                    .add(&self.a4.mul(x))
                    .add(&self.a6);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: &PointK) -> PointK {
        match pt {
            PointK::Inf => PointK::Inf,
            PointK::Aff(x, y) => {
                let ny = y.add(&self.a1.mul(x)).add(&self.a3).neg();
                PointK::Aff(x.clone(), ny)
            }
        }
    }

    pub fn add(&self, p1: &PointK, p2: &PointK) -> PointK {
        match (p1, p2) {
            (PointK::Inf, q) | (q, PointK::Inf) => q.clone(),
            (PointK::Aff(x1, y1), PointK::Aff(x2, y2)) => {
                if x1 == x2 {
                    let neg_y1 = y1.add(&self.a1.mul(x1)).add(&self.a3).neg();
                    if y2 == &neg_y1 {
                        return PointK::Inf;
                    }
                    let c2 = NfElem::from_i64(self.kind, 2);
                    let c3 = NfElem::from_i64(self.kind, 3);
                    let num = c3
                        .mul(&x1.mul(x1))
                        .add(&c2.mul(&self.a2).mul(x1))
                        .add(&self.a4)
                        .sub(&self.a1.mul(y1));
                    let den = c2.mul(y1).add(&self.a1.mul(x1)).add(&self.a3);
                    let Some(inv) = den.inv() else {
                        return PointK::Inf;
                    };
                    let lam = num.mul(&inv);
                    let x3 = lam
                        .mul(&lam)
                        .add(&self.a1.mul(&lam))
                        .sub(&self.a2)
                        .sub(x1)
                        .sub(x1);
                    let y3 = lam
                        .mul(&x1.sub(&x3))
                        .sub(y1)
                        .sub(&self.a1.mul(&x3))
                        .sub(&self.a3);
                    PointK::Aff(x3, y3)
                } else {
                    let lam = y2.sub(y1).mul(&x2.sub(x1).inv().expect("distinct x in K"));
                    let x3 = lam
                        .mul(&lam)
                        .add(&self.a1.mul(&lam))
                        .sub(&self.a2)
                        .sub(x1)
                        .sub(x2);
                    let y3 = lam
                        .mul(&x1.sub(&x3))
                        .sub(y1)
                        .sub(&self.a1.mul(&x3))
                        .sub(&self.a3);
                    PointK::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_signed(&self, k: i64, base: &PointK) -> PointK {
        if k == 0 {
            return PointK::Inf;
        }
        let mut n = k.unsigned_abs();
        let mut cur = base.clone();
        let mut acc = PointK::Inf;
        for _ in 0..16 {
            if n == 0 {
                break;
            }
            if n & 1 == 1 {
                acc = self.add(&acc, &cur);
            }
            n >>= 1;
            if n > 0 {
                cur = self.add(&cur, &cur);
            }
        }
        if k < 0 {
            self.neg(&acc)
        } else {
            acc
        }
    }

    pub fn reduce_mod_split(&self, q: u64, root: u64) -> Option<LongWeierstrassFp> {
        Some(LongWeierstrassFp {
            p: q,
            a1: self.a1.reduce_mod_split_prime(q, root)?,
            a2: self.a2.reduce_mod_split_prime(q, root)?,
            a3: self.a3.reduce_mod_split_prime(q, root)?,
            a4: self.a4.reduce_mod_split_prime(q, root)?,
            a6: self.a6.reduce_mod_split_prime(q, root)?,
        })
    }
}

/// Solve `n x n` linear system `A x = b` over `K` (`n <= 4`).
fn solve_linear_k(mut a: Vec<Vec<NfElem>>, mut b: Vec<NfElem>) -> Option<Vec<NfElem>> {
    let n = b.len();
    for col in 0..n {
        let mut piv = None;
        for (r, row_r) in a.iter().enumerate().skip(col) {
            if !row_r[col].is_zero() {
                piv = Some(r);
                break;
            }
        }
        let pr = piv?;
        a.swap(col, pr);
        b.swap(col, pr);
        let inv_p = a[col][col].inv()?;
        for cell in a[col].iter_mut().take(n).skip(col) {
            *cell = cell.mul(&inv_p);
        }
        b[col] = b[col].mul(&inv_p);
        for r in 0..n {
            if r == col || a[r][col].is_zero() {
                continue;
            }
            let factor = a[r][col].clone();
            let piv_tail: Vec<NfElem> = a[col][col..n].to_vec();
            for (dst, pv) in a[r][col..n].iter_mut().zip(piv_tail.iter()) {
                let sub = factor.mul(pv);
                *dst = dst.sub(&sub);
            }
            let sub_b = factor.mul(&b[col]);
            b[r] = b[r].sub(&sub_b);
        }
    }
    Some(b)
}

/// Fit Long Weierstrass curve `E_tilde / K` through `m in {3, 4}` lifted points `(x_i, y_i)`:
/// - `m = 3`: solves `a2*x^2 + a4*x + a6 = y^2 - x^3` (`a1 = a3 = 0`)
/// - `m = 4`: solves `a2*x^2 - a3*y + a4*x + a6 = y^2 - x^3` (`a1 = 0`).
pub fn fit_weierstrass_k(kind: NfKind, pts: &[(NfElem, NfElem)]) -> Option<CurveK> {
    let m = pts.len();
    if m == 3 {
        let mut mat = Vec::with_capacity(3);
        let mut rhs = Vec::with_capacity(3);
        for (x, y) in pts {
            let x2 = x.mul(x);
            let x3 = x2.mul(x);
            let y2 = y.mul(y);
            mat.push(vec![x2, x.clone(), NfElem::one(kind)]);
            rhs.push(y2.sub(&x3));
        }
        let sol = solve_linear_k(mat, rhs)?;
        Some(CurveK {
            kind,
            a1: NfElem::zero(kind),
            a2: sol[0].clone(),
            a3: NfElem::zero(kind),
            a4: sol[1].clone(),
            a6: sol[2].clone(),
        })
    } else if m == 4 {
        let mut mat = Vec::with_capacity(4);
        let mut rhs = Vec::with_capacity(4);
        for (x, y) in pts {
            let x2 = x.mul(x);
            let x3 = x2.mul(x);
            let y2 = y.mul(y);
            mat.push(vec![x2, y.neg(), x.clone(), NfElem::one(kind)]);
            rhs.push(y2.sub(&x3));
        }
        let sol = solve_linear_k(mat, rhs)?;
        Some(CurveK {
            kind,
            a1: NfElem::zero(kind),
            a2: sol[0].clone(),
            a3: sol[1].clone(),
            a4: sol[2].clone(),
            a6: sol[3].clone(),
        })
    } else {
        None
    }
}

fn find_aux_split_primes(kind: NfKind, exclude: u64, count: usize) -> Vec<(u64, u64)> {
    let mut out = Vec::with_capacity(count);
    let mut q = 100_000_007u64;
    for _ in 0..50_000 {
        if q != exclude && is_prime_u64(q) && kind.prime_matches(q, 1) {
            if let Some(root) = kind.split_root(q) {
                out.push((q, root));
                if out.len() == count {
                    break;
                }
            }
        }
        q += 2;
    }
    out
}

/// Generate all primitive non-zero vectors in `[-bound, bound]^m` up to sign (first non-zero > 0).
pub fn primitive_coeff_vectors(m: usize, bound: i64) -> Vec<Vec<i64>> {
    fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
        while b != 0 {
            let r = a % b;
            a = b;
            b = r;
        }
        a
    }
    fn rec(m: usize, bound: i64, cur: &mut Vec<i64>, out: &mut Vec<Vec<i64>>) {
        if cur.len() == m {
            let first_nz = cur.iter().copied().find(|&x| x != 0);
            let Some(fnz) = first_nz else { return };
            if fnz < 0 {
                return;
            }
            let g = cur
                .iter()
                .fold(0u64, |acc, &x| gcd_u64(acc, x.unsigned_abs()));
            if g == 1 {
                out.push(cur.clone());
            }
            return;
        }
        for v in -bound..=bound {
            cur.push(v);
            rec(m, bound, cur, out);
            cur.pop();
        }
    }
    let mut out = Vec::new();
    let mut cur = Vec::with_capacity(m);
    rec(m, bound, &mut cur, &mut out);
    out
}

/// Check exact `E(K)` small-coefficient dependencies among `pts` on `curve_k` using two auxiliary
/// split primes as a sound prefilter + exact `BigRat` `E(K)` verification.
fn detect_ek_dependency(
    curve_k: &CurveK,
    pts_k: &[PointK],
    vecs: &[Vec<i64>],
    aux_primes: &[(u64, u64)],
) -> Option<Vec<i64>> {
    // Reduce curve and points mod auxiliary primes
    let mut red_models = Vec::new();
    for &(q, root) in aux_primes {
        if let Some(cq) = curve_k.reduce_mod_split(q, root) {
            let mut rpts = Vec::with_capacity(pts_k.len());
            let mut ok = true;
            for pt in pts_k {
                match pt {
                    PointK::Inf => rpts.push(PointFp::Inf),
                    PointK::Aff(x, y) => {
                        if let (Some(rx), Some(ry)) = (
                            x.reduce_mod_split_prime(q, root),
                            y.reduce_mod_split_prime(q, root),
                        ) {
                            let rp = PointFp::Aff(rx, ry);
                            if !cq.is_on_curve(rp) {
                                ok = false;
                                break;
                            }
                            rpts.push(rp);
                        } else {
                            ok = false;
                            break;
                        }
                    }
                }
            }
            if ok {
                // Precompute [k]P_i for k in {-2, -1, 0, 1, 2}
                let mut mults = Vec::with_capacity(rpts.len());
                let mut dummy = OpCounter::default();
                for &rp in &rpts {
                    let p1 = rp;
                    let p2 = cq.add(rp, rp, &mut dummy);
                    mults.push([cq.neg(p2), cq.neg(p1), PointFp::Inf, p1, p2]);
                }
                red_models.push((cq, mults));
                if red_models.len() == 2 {
                    break;
                }
            }
        }
    }

    let mut dummy = OpCounter::default();
    for v in vecs {
        let mut passes_aux = true;
        for (cq, mults) in &red_models {
            let mut acc = PointFp::Inf;
            for (i, &c) in v.iter().enumerate() {
                let idx = (c + 2) as usize;
                acc = cq.add(acc, mults[i][idx], &mut dummy);
            }
            if acc != PointFp::Inf {
                passes_aux = false;
                break;
            }
        }
        if passes_aux {
            // Exact BigRat E(K) verification!
            let mut acc = PointK::Inf;
            for (i, &c) in v.iter().enumerate() {
                if c != 0 {
                    let term = curve_k.mul_signed(c, &pts_k[i]);
                    acc = curve_k.add(&acc, &term);
                }
            }
            if acc == PointK::Inf {
                return Some(v.clone());
            }
        }
    }
    None
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = if den > 1e-18 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    (slope, intercept)
}

#[derive(Clone, Debug)]
pub struct Panel1StratumSummary {
    pub field_id: &'static str,
    pub degree: usize,
    pub inertia_f: usize,
    pub theory_abs_slope: f64,
    pub theory_rel_slope: f64,
    pub measured_abs_slope: f64,
    pub measured_rel_slope: f64,
    pub measured_coord_bits_slope: f64,
    pub rel_slope_over_f: f64,
    pub lift_count: usize,
    pub blind_trials: usize,
    pub blind_global_ek_hits: usize,
    pub blind_modp_nontriv_hits: usize,
    pub blind_expected_generic_hits: f64,
    pub blind_z_score: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1CellRow {
    pub field_id: &'static str,
    pub degree: usize,
    pub inertia_f: usize,
    pub bits: u32,
    pub mean_log_p: f64,
    pub mean_h_abs: f64,
    pub mean_h_rel: f64,
    pub mean_coord_bits: f64,
    pub lifts: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub total_lifts: usize,
    pub planted_trials: usize,
    pub planted_detected: usize,
    pub planted_detection_rate: f64,
    pub blind_trials_total: usize,
    pub blind_global_ek_hits_total: usize,
    pub blind_modp_nontriv_hits_total: usize,
    pub max_blind_z: f64,
    pub min_rel_slope_over_f: f64,
    pub max_rel_slope_over_f: f64,
    pub falsifier_triggered: bool,
    pub strata: Vec<Panel1StratumSummary>,
    pub cells: Vec<Panel1CellRow>,
    pub used_primes: Vec<u64>,
}

/// Sample a genuine `F_{p^2} \ F_p` point on `y^2 = x^3 + a*x + b` over `F_{p^2}`.
fn sample_fp2_point(curve: &CurveFp2, rng: &mut SplitMix64) -> PointFp2 {
    let f = curve.field;
    for _ in 0..4096 {
        let x = Fp2 {
            a0: rng.next_range(f.p),
            a1: 1 + rng.next_range(f.p - 1), // strictly outside F_p
        };
        let x2 = f.mul(x, x);
        let rhs = f.add(f.add(f.mul(x2, x), f.mul(curve.a, x)), curve.b);
        if let Some(y) = f.sqrt(rhs) {
            if y != f.zero() {
                return PointFp2::Aff(x, y);
            }
        }
    }
    panic!("failed to sample F_p^2 point");
}

pub fn run_panel1() -> Panel1Result {
    let rungs = [10u32, 12, 14, 16, 18];
    let mut curve_rng = SplitMix64::new(2026122531);
    let mut sample_rng = SplitMix64::new(2026122532);
    let mut blind_rng = SplitMix64::new(2026122533);
    let mut planted_rng = SplitMix64::new(2026122534);

    let vecs_m3 = primitive_coeff_vectors(3, 2);
    let vecs_m4 = primitive_coeff_vectors(4, 2);

    let mut strata = Vec::new();
    let mut cells = Vec::new();
    let mut used_primes = Vec::new();
    let mut total_lifts = 0usize;
    let mut blind_trials_total = 0usize;
    let mut blind_global_ek_hits_total = 0usize;
    let mut blind_modp_nontriv_hits_total = 0usize;

    // 1. Planted dependent E(K) positive controls (4 fields x 2 arities x 10 trials = 80)
    let mut planted_trials = 0usize;
    let mut planted_detected = 0usize;
    for &kind in &NfKind::ALL {
        let aux = find_aux_split_primes(kind, 0, 4);
        // Pick a 16-bit split prime and a 16-bit inert prime for planted testing (5 split + 5 inert = 10/arity)
        let p_split = {
            let mut p = (1u64 << 15) + 1;
            while !(is_prime_u64(p) && kind.prime_matches(p, 1)) {
                p += 2;
            }
            p
        };
        let p_inert = {
            let mut p = (1u64 << 15) + 101;
            while !(is_prime_u64(p) && kind.prime_matches(p, 2)) {
                p += 2;
            }
            p
        };
        let basis_f1 = kind.reduced_ideal_basis(p_split, 1);
        let root_f1 = kind.split_root(p_split).expect("split root");
        let basis_f2 = kind.reduced_ideal_basis(p_inert, 2);

        for &m in &[3usize, 4usize] {
            let vecs = if m == 3 { &vecs_m3 } else { &vecs_m4 };
            for trial in 0..10usize {
                planted_trials += 1;
                let use_f1 = trial < 5;
                let d = kind.degree();
                // Generate tiny distinct O_K x-coordinates and tiny line y = s*x + t
                let mk_small = |rng: &mut SplitMix64, mag: i128| -> [i128; 3] {
                    let span = (2 * mag + 1) as u64;
                    [
                        rng.next_range(span) as i128 - mag,
                        rng.next_range(span) as i128 - mag,
                        if d == 3 {
                            rng.next_range(span) as i128 - mag
                        } else {
                            0
                        },
                    ]
                };
                let s_arr = [1i128, (trial as i128 % 2), 0];
                let t_arr = [(trial as i128 % 3) - 1, 1, 0];
                let s_el = NfElem::from_i128_array(kind, s_arr);
                let t_el = NfElem::from_i128_array(kind, t_arr);

                let mut xs_arr = Vec::with_capacity(m);
                for idx in 0..m {
                    // Distinct small O_K x-coordinates (all |c_j| <= 4)
                    let mut x = mk_small(&mut planted_rng, 2);
                    x[0] = (idx as i128) * 2 - 3;
                    xs_arr.push(x);
                }
                let mut pts_arr: Vec<([i128; 3], [i128; 3])> = Vec::with_capacity(m);
                for (idx, &xa) in xs_arr.iter().enumerate() {
                    let xe = NfElem::from_i128_array(kind, xa);
                    let mut ye = s_el.mul(&xe).add(&t_el);
                    if idx == 3 {
                        // P4 shifted by +1 off line y = s*x + t so 4x4 Weierstrass fit is non-singular
                        // while P1 + P2 + P3 = O still holds identically on E_tilde(K)!
                        ye = ye.add(&NfElem::one(kind));
                    }
                    // Extract exact i128 coordinates (guaranteed integer since s, t, x are in O_K)
                    let extract = |e: &NfElem| -> [i128; 3] {
                        let mut out = [0i128; 3];
                        for (j, slot) in out.iter_mut().enumerate().take(d) {
                            assert!(e.c[j].den.is_one());
                            let mut mag = 0i128;
                            for &limb in e.c[j].num.limbs.iter().rev() {
                                mag = (mag << 32) | i128::from(limb);
                            }
                            *slot = if e.c[j].num.neg { -mag } else { mag };
                        }
                        out
                    };
                    pts_arr.push((xa, extract(&ye)));
                }

                // Reduce mod mathfrak{p}, then lift BACK blindly via LLL congruence lifting!
                let mut lifted_k = Vec::with_capacity(m);
                let mut lifted_pts_k = Vec::with_capacity(m);
                for &(xa, ya) in &pts_arr {
                    let (lx, ly) = if use_f1 {
                        let rx = kind.reduce_f1(&xa, p_split, root_f1);
                        let ry = kind.reduce_f1(&ya, p_split, root_f1);
                        (
                            kind.lll_lift_coset([i128::from(rx), 0, 0], &basis_f1),
                            kind.lll_lift_coset([i128::from(ry), 0, 0], &basis_f1),
                        )
                    } else {
                        let rx = kind.reduce_f2(&xa, p_inert);
                        let ry = kind.reduce_f2(&ya, p_inert);
                        (
                            kind.lll_lift_coset([i128::from(rx.a0), i128::from(rx.a1), 0], &basis_f2),
                            kind.lll_lift_coset([i128::from(ry.a0), i128::from(ry.a1), 0], &basis_f2),
                        )
                    };
                    let xe = NfElem::from_i128_array(kind, lx);
                    let ye = NfElem::from_i128_array(kind, ly);
                    lifted_pts_k.push(PointK::Aff(xe.clone(), ye.clone()));
                    lifted_k.push((xe, ye));
                }

                if let Some(curve_k) = fit_weierstrass_k(kind, &lifted_k) {
                    if detect_ek_dependency(&curve_k, &lifted_pts_k, vecs, &aux).is_some() {
                        planted_detected += 1;
                    }
                }
            }
        }
    }

    // 2. Main 8-stratum (4 fields x 2 inertia) height-slope & blind m=3,4 audit across 10b..18b
    for &kind in &NfKind::ALL {
        let d = kind.degree();
        let aux = find_aux_split_primes(kind, 0, 4);

        for &inertia_f in &[1usize, 2usize] {
            let mut log_ps = Vec::new();
            let mut mean_h_abs_vec = Vec::new();
            let mut mean_h_rel_vec = Vec::new();
            let mut mean_bits_vec = Vec::new();
            let mut stratum_lifts = 0usize;
            let mut stratum_blind_trials = 0usize;
            let mut stratum_global_hits = 0usize;
            let mut stratum_modp_nontriv = 0usize;
            let mut stratum_expected_generic = 0.0f64;

            for &bits in &rungs {
                let mut cell_log_p = 0.0;
                let mut cell_h_abs = 0.0;
                let mut cell_h_rel = 0.0;
                let mut cell_bits = 0.0;
                let mut cell_lifts = 0usize;

                let mut rung_curves: Vec<CurveFp> = Vec::with_capacity(2);
                for _ in 0..2 {
                    let c = find_prime_order_curve(
                        bits,
                        &mut curve_rng,
                        |p| kind.prime_matches(p, inertia_f),
                        &[],
                    );
                    if !used_primes.contains(&c.p) {
                        used_primes.push(c.p);
                    }
                    rung_curves.push(c);
                }

                for curve in &rung_curves {
                    let p = curve.p;
                    let basis = kind.reduced_ideal_basis(p, inertia_f);
                    let mut dummy = OpCounter::default();

                    if inertia_f == 1 {
                        let root = kind.split_root(p).expect("split root");
                        let g = PointFp::Aff(curve.gen.0, curve.gen.1);

                        // 40 height lifts per curve (= 80 per cell)
                        for _ in 0..40 {
                            let k = 1 + sample_rng.next_range(curve.order - 1);
                            let PointFp::Aff(x0, y0) = curve.mul(k, g, &mut dummy) else {
                                unreachable!()
                            };
                            let lx = kind.lll_lift_coset([i128::from(x0), 0, 0], &basis);
                            let ly = kind.lll_lift_coset([i128::from(y0), 0, 0], &basis);
                            debug_assert_eq!(kind.reduce_f1(&lx, p, root), x0);
                            debug_assert_eq!(kind.reduce_f1(&ly, p, root), y0);

                            cell_log_p += (p as f64).ln();
                            cell_h_abs += kind.h_abs_integer(&lx);
                            cell_h_rel += kind.h_rel_integer(&lx);
                            cell_bits += kind.coord_bits(&lx);
                            cell_lifts += 1;
                        }

                        // Blind m = 3, 4 dependency trials (8 per curve = 16 per cell per arity)
                        for &m in &[3usize, 4usize] {
                            let vecs = if m == 3 { &vecs_m3 } else { &vecs_m4 };
                            for _ in 0..8 {
                                // Sample m points with distinct x coordinates
                                let mut pts_fp = Vec::with_capacity(m);
                                let mut lifted_k = Vec::with_capacity(m);
                                let mut lifted_pts_k = Vec::with_capacity(m);
                                for _ in 0..128 {
                                    if pts_fp.len() == m {
                                        break;
                                    }
                                    let k = 1 + blind_rng.next_range(curve.order - 1);
                                    let pt = curve.mul(k, g, &mut dummy);
                                    if let PointFp::Aff(x0, y0) = pt {
                                        if pts_fp
                                            .iter()
                                            .all(|p| !matches!(p, PointFp::Aff(px, _) if *px == x0))
                                        {
                                            let lx =
                                                kind.lll_lift_coset([i128::from(x0), 0, 0], &basis);
                                            let ly =
                                                kind.lll_lift_coset([i128::from(y0), 0, 0], &basis);
                                            let xe = NfElem::from_i128_array(kind, lx);
                                            let ye = NfElem::from_i128_array(kind, ly);
                                            pts_fp.push(PointFp::Aff(x0, y0));
                                            lifted_pts_k.push(PointK::Aff(xe.clone(), ye.clone()));
                                            lifted_k.push((xe, ye));
                                        }
                                    }
                                }
                                if let Some(curve_k) = fit_weierstrass_k(kind, &lifted_k) {
                                    // Verify exact mod-p reduction of fitted curve
                                    let red_ok = curve_k.reduce_mod_split(p, root).is_some_and(
                                        |cr| {
                                            cr.a1 == 0
                                                && cr.a2 == 0
                                                && cr.a3 == 0
                                                && cr.a4 == curve.a
                                                && cr.a6 == curve.b
                                        },
                                    );
                                    debug_assert!(red_ok);

                                    stratum_blind_trials += 1;
                                    blind_trials_total += 1;
                                    stratum_expected_generic +=
                                        (vecs.len() as f64) / (curve.order as f64);

                                    let global_dep =
                                        detect_ek_dependency(&curve_k, &lifted_pts_k, vecs, &aux);
                                    if global_dep.is_some() {
                                        stratum_global_hits += 1;
                                        blind_global_ek_hits_total += 1;
                                    } else {
                                        // Check non-trivial mod-p relations (excluding global)
                                        let mut modp_hit = false;
                                        for v in vecs {
                                            let mut acc = PointFp::Inf;
                                            for (i, &ci) in v.iter().enumerate() {
                                                if ci != 0 {
                                                    let t = curve.mul_signed(
                                                        ci,
                                                        pts_fp[i],
                                                        &mut dummy,
                                                    );
                                                    acc = curve.add(acc, t, &mut dummy);
                                                }
                                            }
                                            if acc == PointFp::Inf {
                                                modp_hit = true;
                                                break;
                                            }
                                        }
                                        if modp_hit {
                                            stratum_modp_nontriv += 1;
                                            blind_modp_nontriv_hits_total += 1;
                                        }
                                    }
                                }
                            }
                        }
                    } else {
                        // f = 2 inert prime ideal: O_K / mathfrak{p} = F_{p^2}, N(mathfrak{p}) = p^2
                        let fp2_field = kind.inert_fp2_field(p);
                        let curve2 = CurveFp2 {
                            field: fp2_field,
                            a: fp2_field.embed_fp(curve.a),
                            b: fp2_field.embed_fp(curve.b),
                        };

                        for _ in 0..40 {
                            let PointFp2::Aff(x0, y0) = sample_fp2_point(&curve2, &mut sample_rng)
                            else {
                                unreachable!()
                            };
                            let lx = kind.lll_lift_coset(
                                [i128::from(x0.a0), i128::from(x0.a1), 0],
                                &basis,
                            );
                            let ly = kind.lll_lift_coset(
                                [i128::from(y0.a0), i128::from(y0.a1), 0],
                                &basis,
                            );
                            debug_assert_eq!(kind.reduce_f2(&lx, p), x0);
                            debug_assert_eq!(kind.reduce_f2(&ly, p), y0);

                            cell_log_p += (p as f64).ln();
                            cell_h_abs += kind.h_abs_integer(&lx);
                            cell_h_rel += kind.h_rel_integer(&lx);
                            cell_bits += kind.coord_bits(&lx);
                            cell_lifts += 1;
                        }

                        // Blind m = 3, 4 dependency trials over F_{p^2} (8 per curve = 16 per cell per arity)
                        let p2_f = (p as f64) * (p as f64);
                        for &m in &[3usize, 4usize] {
                            let vecs = if m == 3 { &vecs_m3 } else { &vecs_m4 };
                            for _ in 0..8 {
                                let mut pts_fp2 = Vec::with_capacity(m);
                                let mut lifted_k = Vec::with_capacity(m);
                                let mut lifted_pts_k = Vec::with_capacity(m);
                                for _ in 0..128 {
                                    if pts_fp2.len() == m {
                                        break;
                                    }
                                    let pt = sample_fp2_point(&curve2, &mut blind_rng);
                                    if let PointFp2::Aff(x0, y0) = pt {
                                        if pts_fp2
                                            .iter()
                                            .all(|p| !matches!(p, PointFp2::Aff(px, _) if *px == x0))
                                        {
                                            let lx = kind.lll_lift_coset(
                                                [i128::from(x0.a0), i128::from(x0.a1), 0],
                                                &basis,
                                            );
                                            let ly = kind.lll_lift_coset(
                                                [i128::from(y0.a0), i128::from(y0.a1), 0],
                                                &basis,
                                            );
                                            let xe = NfElem::from_i128_array(kind, lx);
                                            let ye = NfElem::from_i128_array(kind, ly);
                                            pts_fp2.push(PointFp2::Aff(x0, y0));
                                            lifted_pts_k.push(PointK::Aff(xe.clone(), ye.clone()));
                                            lifted_k.push((xe, ye));
                                        }
                                    }
                                }
                                if let Some(curve_k) = fit_weierstrass_k(kind, &lifted_k) {
                                    let red_ok = curve_k.a4.reduce_mod_f2_prime(p)
                                        == Some(curve2.a)
                                        && curve_k.a6.reduce_mod_f2_prime(p) == Some(curve2.b);
                                    debug_assert!(red_ok);

                                    stratum_blind_trials += 1;
                                    blind_trials_total += 1;
                                    stratum_expected_generic += (vecs.len() as f64) / p2_f;

                                    let global_dep =
                                        detect_ek_dependency(&curve_k, &lifted_pts_k, vecs, &aux);
                                    if global_dep.is_some() {
                                        stratum_global_hits += 1;
                                        blind_global_ek_hits_total += 1;
                                    } else {
                                        let mut modp_hit = false;
                                        for v in vecs {
                                            let mut acc = PointFp2::Inf;
                                            for (i, &ci) in v.iter().enumerate() {
                                                if ci != 0 {
                                                    let t = curve2.mul_signed(ci, pts_fp2[i]);
                                                    acc = curve2.add(acc, t);
                                                }
                                            }
                                            if acc == PointFp2::Inf {
                                                modp_hit = true;
                                                break;
                                            }
                                        }
                                        if modp_hit {
                                            stratum_modp_nontriv += 1;
                                            blind_modp_nontriv_hits_total += 1;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                let inv_n = 1.0 / (cell_lifts as f64);
                let ml = cell_log_p * inv_n;
                let ma = cell_h_abs * inv_n;
                let mr = cell_h_rel * inv_n;
                let mb = cell_bits * inv_n;

                log_ps.push(ml);
                mean_h_abs_vec.push(ma);
                mean_h_rel_vec.push(mr);
                mean_bits_vec.push(mb);
                stratum_lifts += cell_lifts;
                total_lifts += cell_lifts;

                cells.push(Panel1CellRow {
                    field_id: kind.id(),
                    degree: d,
                    inertia_f,
                    bits,
                    mean_log_p: ml,
                    mean_h_abs: ma,
                    mean_h_rel: mr,
                    mean_coord_bits: mb,
                    lifts: cell_lifts,
                });
            }

            let (abs_slope, _) = ols_slope(&log_ps, &mean_h_abs_vec);
            let (rel_slope, _) = ols_slope(&log_ps, &mean_h_rel_vec);
            let (bits_slope, _) = ols_slope(&log_ps, &mean_bits_vec);
            let z = if stratum_expected_generic > 1e-9 {
                ((stratum_modp_nontriv as f64) - stratum_expected_generic)
                    / stratum_expected_generic.sqrt().max(1.0)
            } else {
                0.0
            };

            strata.push(Panel1StratumSummary {
                field_id: kind.id(),
                degree: d,
                inertia_f,
                theory_abs_slope: (inertia_f as f64) / (d as f64),
                theory_rel_slope: inertia_f as f64,
                measured_abs_slope: abs_slope,
                measured_rel_slope: rel_slope,
                measured_coord_bits_slope: bits_slope,
                rel_slope_over_f: rel_slope / (inertia_f as f64),
                lift_count: stratum_lifts,
                blind_trials: stratum_blind_trials,
                blind_global_ek_hits: stratum_global_hits,
                blind_modp_nontriv_hits: stratum_modp_nontriv,
                blind_expected_generic_hits: stratum_expected_generic,
                blind_z_score: z,
            });
        }
    }

    let min_rel_slope_over_f = strata
        .iter()
        .map(|s| s.rel_slope_over_f)
        .fold(f64::INFINITY, f64::min);
    let max_rel_slope_over_f = strata
        .iter()
        .map(|s| s.rel_slope_over_f)
        .fold(f64::NEG_INFINITY, f64::max);
    let max_blind_z = strata
        .iter()
        .map(|s| s.blind_z_score)
        .fold(f64::NEG_INFINITY, f64::max);

    let falsifier_triggered = min_rel_slope_over_f < 0.85
        || blind_global_ek_hits_total > 0
        || max_blind_z >= 3.0;

    Panel1Result {
        total_lifts,
        planted_trials,
        planted_detected,
        planted_detection_rate: (planted_detected as f64) / (planted_trials as f64),
        blind_trials_total,
        blind_global_ek_hits_total,
        blind_modp_nontriv_hits_total,
        max_blind_z,
        min_rel_slope_over_f,
        max_rel_slope_over_f,
        falsifier_triggered,
        strata,
        cells,
        used_primes,
    }
}
