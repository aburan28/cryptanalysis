//! Exact `#Jac(F_q)` of a one-point model `y^m = F(x)` or `y² + h(x)y =
//! F(x)` from its L-polynomial, by counting points over `F_{q^d}` for
//! `d = 1..g` (any field `F_q`, `q < 2^64`), and the lift of an
//! L-polynomial from `F_q` to `F_{q^n}` ([`lift_l_poly`]).
//!
//! `N_d = #C(F_{p^d}) = 1 + Σ_{x ∈ F_{p^d}} #{t ∈ F_{p^d} : t^m = F(x)}`
//! (the `1` is the point at infinity, rational and unique on a one-point
//! model). Each `x` contributes `1` when `F(x) = 0`, else `gcd(m, p^d − 1)`
//! when `F(x)` is an `m`-th power in `F_{p^d}` and `0` otherwise. Over a
//! prime field the power test is a norm to `F_{p^k}` (`k` the order of `p`
//! modulo the gcd, usually 1) and a short exponentiation there, in the
//! packed `F_{p^d}` of [`Fp::new_ext`]; over an extension base field it is
//! one exponentiation in `F_q[x]/π_d`.
//!
//! From `s_k = p^k + 1 − N_k` Newton's identities give the coefficients
//! `a_1..a_g` of `L(T) = ∏ (1 − α_i T)`, the functional equation
//! `a_{2g−k} = p^{g−k} a_k` the rest, and `#Jac(F_p) = L(1)`.
//!
//! Cost: a Horner evaluation and a power test per element of `F_{p^d}`,
//! `d ≤ g`; [`l_polynomial`] refuses above a work cap ([`counting_work`],
//! which prices the test as a full exponentiation, so on a prime field it
//! is an upper bound). The order
//! is exact (no Hasse–Weil guess), and the caller still checks `h·R = 0`.

use num_bigint::{BigInt, BigUint};
use num_integer::Integer;
use num_traits::{One, Signed, Zero};

use super::fp::{Fe, Fp};
use super::poly::Poly;
use super::HgError;

/// L-polynomial data of a curve over `F_q`.
#[derive(Clone, Debug)]
pub struct ZetaReport {
    /// `N_1..N_g`.
    pub point_counts: Vec<BigUint>,
    /// `a_0..a_{2g}` of `L(T)`.
    pub l_poly: Vec<BigInt>,
    /// `L(1) = #Jac(F_q)`.
    pub jacobian_order: BigUint,
    /// Estimated work (see [`counting_work`]).
    pub work: u128,
}

/// Estimated cost of [`l_polynomial`] in field multiplications:
/// `Σ_{d ≤ g} q^d · d² · (deg F + d·log₂ q)` (per element of `F_{q^d}`,
/// one Horner evaluation and one exponentiation, each `deg F` or `d·log₂ q`
/// products of `d`-coefficient polynomials).
pub fn counting_work(q: u64, genus: u32, deg_f: usize) -> u128 {
    let lg = (64 - q.leading_zeros()) as u128;
    (1..=genus)
        .map(|d| {
            (q as u128)
                .saturating_pow(d)
                .saturating_mul(d as u128 * d as u128 * (deg_f as u128 + d as u128 * lg))
        })
        .fold(0u128, |a, b| a.saturating_add(b))
}

/// Exact L-polynomial and `#Jac(F_q)` of `y^m = F(x)` of genus `genus`;
/// refuses when [`counting_work`] exceeds `max_work`.
pub fn l_polynomial(
    field: &Fp,
    m: u32,
    f: &Poly,
    genus: u32,
    max_work: u128,
) -> Result<ZetaReport, HgError> {
    l_polynomial_h(field, m, f, None, genus, max_work)
}

/// [`l_polynomial`] for `y^m = F(x)` (`h = None`) or the hyperelliptic
/// `y² + h(x) y = F(x)` (`m = 2`, `h = Some`), over any field `F_q` with
/// `q < 2^64`.
pub fn l_polynomial_h(
    field: &Fp,
    m: u32,
    f: &Poly,
    h: Option<&Poly>,
    genus: u32,
    max_work: u128,
) -> Result<ZetaReport, HgError> {
    let q = field
        .q_u64()
        .ok_or(HgError::Unsupported("point counting needs q < 2^64"))?;
    let g = genus as usize;
    if g == 0 {
        return Err(HgError::Unsupported("genus 0"));
    }
    let h = h.filter(|h| !h.is_zero());
    if h.is_some() && m != 2 {
        return Err(HgError::Unsupported("h(x) needs m = 2"));
    }
    let work = counting_work(q, genus, f.degree().unwrap_or(0));
    if work > max_work {
        return Err(HgError::Unsupported(
            "point counting over F_{q^d}, d ≤ g, is above the work cap",
        ));
    }
    let counts: Vec<BigUint> = (1..=g)
        .map(|d| BigUint::from(points_over(field, m, f, h, d)))
        .collect();
    let a = l_poly_from_counts(&BigUint::from(q), &counts)?;
    let total: BigInt = a.iter().sum();
    if !total.is_positive() {
        return Err(HgError::BadCurve("L(1) is not positive"));
    }
    Ok(ZetaReport {
        point_counts: counts,
        l_poly: a,
        jacobian_order: total.to_biguint().expect("positive"),
        work,
    })
}

/// `a_0..a_{2g}` of `L(T)` from `N_1..N_g` over `F_q`: Newton's identities
/// on `s_k = q^k + 1 − N_k`, then `a_{2g−k} = q^{g−k} a_k`.
pub fn l_poly_from_counts(q: &BigUint, counts: &[BigUint]) -> Result<Vec<BigInt>, HgError> {
    let g = counts.len();
    let mut a: Vec<BigInt> = vec![BigInt::zero(); 2 * g + 1];
    a[0] = BigInt::one();
    let s: Vec<BigInt> = (1..=g)
        .map(|k| BigInt::from(q.pow(k as u32)) + 1 - BigInt::from(counts[k - 1].clone()))
        .collect();
    for k in 1..=g {
        let mut acc = BigInt::zero();
        for i in 1..=k {
            acc += &s[i - 1] * &a[k - i];
        }
        let (quo, r) = (-acc).div_rem(&BigInt::from(k));
        if !r.is_zero() {
            return Err(HgError::BadCurve(
                "point counts are not those of a curve of this genus",
            ));
        }
        a[k] = quo;
    }
    for k in 0..g {
        a[2 * g - k] = BigInt::from(q.pow((g - k) as u32)) * &a[k];
    }
    Ok(a)
}

/// The L-polynomial over `F_{q^n}` of a curve whose L-polynomial over
/// `F_q` is `l` (`a_0..a_{2g}`): the reciprocal roots `α_i` become
/// `α_i^n`. Power sums of the `α_i` by Newton's identities, every `n`-th
/// one kept, back to elementary symmetric functions. `#Jac(F_{q^n})` is the
/// sum of the result.
pub fn lift_l_poly(l: &[BigInt], n: u32) -> Vec<BigInt> {
    let two_g = l.len() - 1;
    let n = n as usize;
    // e_i = (−1)^i a_i (L(T) = ∏(1 − α T) = Σ (−1)^i e_i T^i).
    let e = |i: usize| -> BigInt {
        if i > two_g {
            BigInt::zero()
        } else if i.is_multiple_of(2) {
            l[i].clone()
        } else {
            -l[i].clone()
        }
    };
    // p_j = Σ α^j, j = 1..2g·n.
    let top = two_g * n;
    let mut pw: Vec<BigInt> = vec![BigInt::zero(); top + 1];
    for j in 1..=top {
        let mut acc = BigInt::zero();
        for i in 1..j.min(two_g + 1) {
            let term = e(i) * &pw[j - i];
            if i % 2 == 1 {
                acc += term;
            } else {
                acc -= term;
            }
        }
        if j <= two_g {
            let term = e(j) * BigInt::from(j);
            if j % 2 == 1 {
                acc += term;
            } else {
                acc -= term;
            }
        }
        pw[j] = acc;
    }
    // Elementary symmetric E_j of α^n from P_i = p_{in}.
    let mut big_e: Vec<BigInt> = vec![BigInt::zero(); two_g + 1];
    big_e[0] = BigInt::one();
    for j in 1..=two_g {
        let mut acc = BigInt::zero();
        for i in 1..=j {
            let term = &big_e[j - i] * &pw[i * n];
            if i % 2 == 1 {
                acc += term;
            } else {
                acc -= term;
            }
        }
        big_e[j] = acc / BigInt::from(j);
    }
    // a'_j = (−1)^j E_j.
    big_e
        .into_iter()
        .enumerate()
        .map(|(j, v)| if j % 2 == 0 { v } else { -v })
        .collect()
}

/// Number of `y` over one `x`: `y^m = F(x)` (`h = None`) or
/// `y² + h(x) y = F(x)`; `fx`, `hx` in the field `F_{q^d}` given by `ops`.
struct FieldOps<'a> {
    field: &'a Fp,
    /// `F_{q^d} = F_q[x]/π` (degree `d ≥ 2`), or `F_q` itself.
    pi: Option<Poly>,
    d: usize,
    /// `(q^d − 1)/gcd(m, q^d − 1)` and the gcd (Kummer test).
    e: BigUint,
    gd: u64,
}

impl FieldOps<'_> {
    fn is_zero(&self, a: &Poly) -> bool {
        a.is_zero()
    }
    fn mul(&self, a: &Poly, b: &Poly) -> Poly {
        match &self.pi {
            Some(pi) => Poly::mulmod(a, b, pi, self.field),
            None => a.mul(b, self.field),
        }
    }
    fn pow(&self, a: &Poly, e: &BigUint) -> Poly {
        match &self.pi {
            Some(pi) => a.powmod(e, pi, self.field),
            None => Poly::constant(self.field.pow_big(a.coeff(0), e)),
        }
    }
    fn inv(&self, a: &Poly) -> Poly {
        match &self.pi {
            Some(pi) => a.inv_mod(pi, self.field).expect("nonzero"),
            None => Poly::constant(self.field.inv(a.coeff(0)).expect("nonzero")),
        }
    }
    /// Absolute trace to `F_2` (characteristic 2).
    fn trace2(&self, a: &Poly) -> bool {
        let terms = self.d * self.field.degree() as usize;
        let mut acc = a.clone();
        let mut cur = a.clone();
        for _ in 1..terms {
            cur = self.mul(&cur, &cur);
            acc = acc.add(&cur, self.field);
        }
        !acc.is_zero()
    }
    fn count(&self, m: u32, fx: &Poly, hx: Option<&Poly>) -> u64 {
        let k = self.field;
        match hx {
            None => {
                if self.is_zero(fx) {
                    1
                } else if self.pow(fx, &self.e).is_one() {
                    self.gd
                } else {
                    0
                }
            }
            Some(hx) => {
                debug_assert_eq!(m, 2);
                if k.char_two() {
                    if self.is_zero(hx) {
                        1
                    } else {
                        // y = h z: z² + z = f/h², solvable iff Tr(f/h²) = 0.
                        let hi = self.inv(hx);
                        let z = self.mul(fx, &self.mul(&hi, &hi));
                        if self.trace2(&z) {
                            0
                        } else {
                            2
                        }
                    }
                } else {
                    // Discriminant h² + 4f: 1 + χ(disc).
                    let disc = self.mul(hx, hx).add(&fx.mul_scalar(k.reduce_u64(4), k), k);
                    if self.is_zero(&disc) {
                        1
                    } else {
                        let half = (k.q_big().pow(self.d as u32) - 1u32) >> 1u32;
                        if self.pow(&disc, &half).is_one() {
                            2
                        } else {
                            0
                        }
                    }
                }
            }
        }
    }
}

/// `#C(F_{q^d})` of `y^m = F(x)` or `y² + h(x) y = F(x)`:
/// `1 + Σ_x #{y}` over `x ∈ F_{q^d} = F_q[x]/π_d`. Parallel over the
/// leading coefficient of `x`.
pub fn points_over(field: &Fp, m: u32, f: &Poly, h: Option<&Poly>, d: usize) -> u64 {
    if let Some(n) = points_over_prime(field, m, f, h, d) {
        return n;
    }
    points_over_poly(field, m, f, h, d)
}

/// `F_{p^d}` for an odd `p` (`p < 2^32` when `d ≥ 2`) on coefficient
/// slices in the polynomial basis of [`Fp::new_ext`]'s modulus, for the
/// point count: products accumulate in `u128` scratch of the caller's,
/// without the fixed-size buffers of the general kernels.
struct CountField {
    d: usize,
    sp: super::fpext::SmallPrime,
    /// `t^d = Σ r_j t^j`: the nonzero `(j, r_j)`.
    taps: Vec<(usize, u64)>,
    /// The `p^k`-power Frobenius (`k` below), an `F_p`-linear map: row `i`
    /// holds `(t^i)^{p^k}`; `None` when the norm is the identity.
    frob: Option<Vec<u64>>,
    /// Number of conjugates in the norm to `F_{p^k}`: `d/k`.
    conjugates: usize,
    /// `(p^k − 1)/g`, the exponent of the residue test in `F_{p^k}`.
    exponent: u64,
    /// `k = 1`: `residues[v]` says whether `v ∈ F_p^*` is a `g`-th power.
    residues: Option<Vec<bool>>,
}

/// Per-task scratch of [`CountField`].
struct CountScratch {
    x: Vec<u64>,
    acc: Vec<u64>,
    fx: Vec<u64>,
    hx: Vec<u64>,
    n: Vec<u64>,
    conj: Vec<u64>,
    tmp: Vec<u64>,
    r: Vec<u64>,
    b: Vec<u64>,
    wide: Vec<u128>,
}

impl CountScratch {
    fn new(d: usize) -> Self {
        let z = || vec![0u64; d];
        CountScratch {
            x: z(),
            acc: z(),
            fx: z(),
            hx: z(),
            n: z(),
            conj: z(),
            tmp: z(),
            r: z(),
            b: z(),
            wide: vec![0u128; 2 * d],
        }
    }
}

impl CountField {
    /// `F_{p^d}` with the residue test for `g`-th powers (`g | p^d − 1`).
    fn new(p: u64, d: usize, g: u64) -> Option<Self> {
        let e = if d == 1 {
            Fp::new(p).ok()?
        } else {
            Fp::new_ext(&BigUint::from(p), d as u32).ok()?
        };
        let mut c = vec![0u64; d];
        let mut taps = Vec::new();
        if d > 1 {
            c[1] = 1;
            let t = e.fe_from_prime_coeffs(&c);
            e.prime_coeffs(e.pow(t, d as u64), &mut c);
            taps = c
                .iter()
                .enumerate()
                .filter(|(_, &r)| r != 0)
                .map(|(j, &r)| (j, r))
                .collect();
        }
        let k = (1..=d)
            .find(|&k| (p.pow(k as u32) - 1).is_multiple_of(g))
            .expect("p^d ≡ 1 mod g");
        let pk = p.pow(k as u32);
        let frob = (d / k > 1).then(|| {
            let mut rows = vec![0u64; d * d];
            for i in 0..d {
                c.iter_mut().for_each(|v| *v = 0);
                c[i] = 1;
                let img = e.pow(e.fe_from_prime_coeffs(&c), pk);
                e.prime_coeffs(img, &mut rows[i * d..(i + 1) * d]);
            }
            rows
        });
        let sp = super::fpext::SmallPrime::new(p);
        // A table of g-th powers when the norm lands in F_p and the table is
        // cheaper than the count.
        let residues = (k == 1 && g > 1 && d > 1 && p <= 1 << 22).then(|| {
            let mut t = vec![false; p as usize];
            for x in 1..p {
                let mut y = 1u64;
                for _ in 0..g {
                    y = sp.mul(y, x);
                }
                t[y as usize] = true;
            }
            t
        });
        Some(CountField {
            d,
            sp,
            taps,
            frob,
            conjugates: d / k,
            exponent: (pk - 1) / g,
            residues,
        })
    }

    /// `out = a·b` (`out` distinct from `a` and `b`).
    fn mul(&self, a: &[u64], b: &[u64], out: &mut [u64], wide: &mut [u128]) {
        let d = self.d;
        if d == 1 {
            out[0] = self.sp.mul(a[0], b[0]);
            return;
        }
        let w = &mut wide[..2 * d - 1];
        w.iter_mut().for_each(|v| *v = 0);
        for (i, &x) in a.iter().enumerate() {
            if x != 0 {
                for (v, &y) in w[i..i + d].iter_mut().zip(b) {
                    *v += x as u128 * y as u128;
                }
            }
        }
        for i in (d..2 * d - 1).rev() {
            let top = self.sp.red(w[i]);
            if top != 0 {
                for &(j, r) in &self.taps {
                    w[i - d + j] += top as u128 * r as u128;
                }
            }
        }
        for (o, &v) in out.iter_mut().zip(w.iter()) {
            *o = self.sp.red(v);
        }
    }

    /// `out = a^{p^k}` by the linear Frobenius.
    fn frobenius(&self, rows: &[u64], a: &[u64], out: &mut [u64], wide: &mut [u128]) {
        let d = self.d;
        let w = &mut wide[..d];
        w.iter_mut().for_each(|v| *v = 0);
        for (i, &x) in a.iter().enumerate() {
            if x != 0 {
                for (v, &r) in w.iter_mut().zip(&rows[i * d..(i + 1) * d]) {
                    *v += x as u128 * r as u128;
                }
            }
        }
        for (o, &v) in out.iter_mut().zip(w.iter()) {
            *o = self.sp.red(v);
        }
    }

    /// `acc = Σ coeffs_i x^i` by Horner (coefficients in `F_p`).
    fn horner(&self, coeffs: &[u64], s: &mut CountScratch, into_h: bool) {
        let d = self.d;
        let (x, wide) = (&s.x, &mut s.wide);
        let (acc, tmp) = (&mut s.acc, &mut s.tmp);
        acc.iter_mut().for_each(|v| *v = 0);
        for &c in coeffs.iter().rev() {
            self.mul(acc, x, tmp, wide);
            acc[..d].copy_from_slice(&tmp[..d]);
            acc[0] = self.sp.add(acc[0], c);
        }
        if into_h {
            s.hx.copy_from_slice(&s.acc);
        } else {
            s.fx.copy_from_slice(&s.acc);
        }
    }

    /// Whether the nonzero `c` in `s.n` is a `g`-th power: its norm to
    /// `F_{p^k}`, then the table or `N^{(p^k−1)/g} = 1`.
    fn residue(&self, s: &mut CountScratch) -> bool {
        if let Some(rows) = &self.frob {
            s.conj.copy_from_slice(&s.n);
            for _ in 1..self.conjugates {
                self.frobenius(rows, &s.conj, &mut s.tmp, &mut s.wide);
                s.conj.copy_from_slice(&s.tmp);
                self.mul(&s.n, &s.conj, &mut s.tmp, &mut s.wide);
                s.n.copy_from_slice(&s.tmp);
            }
        }
        if let Some(t) = &self.residues {
            debug_assert!(s.n[1..].iter().all(|&v| v == 0), "the norm lies in F_p");
            return t[s.n[0] as usize];
        }
        // Square-and-multiply in F_{p^d} (the norm lies in F_{p^k}).
        s.r.iter_mut().for_each(|v| *v = 0);
        s.r[0] = 1;
        s.b.copy_from_slice(&s.n);
        let mut e = self.exponent;
        while e > 0 {
            if e & 1 == 1 {
                self.mul(&s.r, &s.b, &mut s.tmp, &mut s.wide);
                s.r.copy_from_slice(&s.tmp);
            }
            e >>= 1;
            if e > 0 {
                self.mul(&s.b, &s.b, &mut s.tmp, &mut s.wide);
                s.b.copy_from_slice(&s.tmp);
            }
        }
        s.r[0] == 1 && s.r[1..].iter().all(|&v| v == 0)
    }
}

/// [`points_over`] over a prime field `F_p`: `F_{p^d}` on coefficient
/// slices ([`CountField`]), or the packed binary field for `p = 2`, and the
/// Kummer test by a norm: for `g = gcd(m, p^d − 1)` and `k` the order of
/// `p` modulo `g` (`k | d`), `c^{(p^d−1)/g} = N(c)^{(p^k−1)/g}`, `N(c) =
/// ∏_{j < d/k} c^{p^{kj}}` the norm to `F_{p^k}`, whose conjugates come
/// from the `F_p`-linear Frobenius: `2(d/k − 1)` products and, for `k = 1`
/// (`g | p − 1`), a table lookup per `x`, where the general path takes an
/// exponentiation of `d·log₂ p` bits. The quadratic character of `h² + 4F`
/// is the case `g = 2`; in characteristic 2 the trace comes from the field.
/// `None` for an extension base field or an `F_{p^d}` the kernels do not
/// take.
fn points_over_prime(field: &Fp, m: u32, f: &Poly, h: Option<&Poly>, d: usize) -> Option<u64> {
    use rayon::prelude::*;
    if !field.is_prime_field() || d == 0 {
        return None;
    }
    let p = field.q_u64()?;
    let qd = p.checked_pow(d as u32)?;
    if p == 2 {
        return points_over_binary(field, m, f, h, d);
    }
    if d > 1 && p >= 1 << 32 {
        return None;
    }
    let lift = |poly: &Poly| -> Vec<u64> {
        poly.c
            .iter()
            .map(|&c| c.to_u64().expect("prime field below 2^64"))
            .collect()
    };
    let fc = lift(f);
    let hc = h.map(lift);
    let g = match &hc {
        None => gcd_u64(m as u64, (qd - 1) % m as u64),
        Some(_) => 2,
    };
    let cf = CountField::new(p, d, g)?;
    let four = 4 % p;
    // Chunks of consecutive x, each walked with an odometer over its
    // base-p digits.
    const CHUNK: u64 = 1 << 12;
    let chunks = qd.div_ceil(CHUNK);
    let affine: u64 = (0..chunks)
        .into_par_iter()
        .map(|ci| {
            let mut s = CountScratch::new(d);
            let (lo, hi) = (ci * CHUNK, ((ci + 1) * CHUNK).min(qd));
            let mut v = lo;
            for c in s.x.iter_mut() {
                *c = v % p;
                v /= p;
            }
            let mut sum = 0u64;
            for _ in lo..hi {
                cf.horner(&fc, &mut s, false);
                sum += match &hc {
                    None => {
                        // F(x) = 0 gives one point; with g = 1 every
                        // value is an m-th power, also one point.
                        if g == 1 || s.fx.iter().all(|&c| c == 0) {
                            1
                        } else {
                            s.n.copy_from_slice(&s.fx);
                            if cf.residue(&mut s) {
                                g
                            } else {
                                0
                            }
                        }
                    }
                    Some(hc) => {
                        debug_assert_eq!(m, 2);
                        cf.horner(hc, &mut s, true);
                        // disc = h² + 4F (in s.n); 1 + χ(disc).
                        cf.mul(&s.hx, &s.hx, &mut s.n, &mut s.wide);
                        for (dc, &fc) in s.n.iter_mut().zip(&s.fx) {
                            *dc = cf.sp.add(*dc, cf.sp.mul(four, fc));
                        }
                        if s.n.iter().all(|&c| c == 0) {
                            1
                        } else if cf.residue(&mut s) {
                            2
                        } else {
                            0
                        }
                    }
                };
                // Next x: increment the base-p digits.
                for c in s.x.iter_mut() {
                    *c += 1;
                    if *c < p {
                        break;
                    }
                    *c = 0;
                }
            }
            sum
        })
        .sum();
    Some(1 + affine)
}

/// [`points_over_prime`] in characteristic 2 (`F_2` itself, or `F_{2^d}`
/// packed): `y^m = F` by the power test, `y² + hy = F` by the trace of
/// `F/h²`.
fn points_over_binary(field: &Fp, m: u32, f: &Poly, h: Option<&Poly>, d: usize) -> Option<u64> {
    use rayon::prelude::*;
    let qd = 2u64.checked_pow(d as u32)?;
    let e = if d == 1 {
        *field
    } else {
        Fp::new_ext(&BigUint::from(2u32), d as u32).ok()?
    };
    let lift = |poly: &Poly| -> Vec<Fe> {
        poly.c
            .iter()
            .map(|&c| e.element(c.to_u64().expect("F_2")))
            .collect()
    };
    let fc = lift(f);
    let hc = h.map(lift);
    let g = gcd_u64(m as u64, (qd - 1) % m as u64);
    let exponent = (qd - 1) / g;
    let horner = |coeffs: &[Fe], x: Fe| -> Fe {
        coeffs
            .iter()
            .rev()
            .fold(Fe::ZERO, |acc, &c| e.add(e.mul(acc, x), c))
    };
    let affine: u64 = (0..qd)
        .into_par_iter()
        .map(|i| {
            let x = e.element(i);
            let fx = horner(&fc, x);
            match &hc {
                None => {
                    if fx.is_zero() {
                        1
                    } else if g == 1 || e.pow(fx, exponent).is_one() {
                        g
                    } else {
                        0
                    }
                }
                Some(hc) => {
                    debug_assert_eq!(m, 2);
                    let hx = horner(hc, x);
                    if hx.is_zero() {
                        1
                    } else {
                        // y = h z: z² + z = F/h², solvable iff Tr(F/h²) = 0.
                        let hi = e.inv(hx).expect("nonzero");
                        if e.trace2(e.mul(fx, e.mul(hi, hi))).is_zero() {
                            2
                        } else {
                            0
                        }
                    }
                }
            }
        })
        .sum();
    Some(1 + affine)
}

/// [`points_over`] with `F_{q^d} = F_q[x]/π_d` as reduced polynomials, for
/// any base field below `2^64` (extension base fields, and the `F_{p^d}`
/// that [`points_over_prime`] does not take).
fn points_over_poly(field: &Fp, m: u32, f: &Poly, h: Option<&Poly>, d: usize) -> u64 {
    use rand::rngs::StdRng;
    use rand::SeedableRng;
    use rayon::prelude::*;
    let q = field.q_u64().expect("counting needs a small field");
    let qd = q.pow(d as u32);
    let gd = gcd_u64(m as u64, (qd - 1) % m as u64);
    let pi =
        (d > 1).then(|| Poly::random_irreducible(d, field, &mut StdRng::seed_from_u64(d as u64)));
    let ops = FieldOps {
        field,
        pi,
        d,
        e: BigUint::from((qd - 1) / gd),
        gd,
    };
    let affine: u64 = (0..q)
        .into_par_iter()
        .map(|top| {
            let mut c = vec![0u64; d];
            c[d - 1] = top;
            let mut sum = 0u64;
            loop {
                let x = Poly::from_fe(c.iter().map(|&i| field.element(i)).collect(), field);
                // Horner: F(x) and h(x) in F_{q^d}.
                let horner = |poly: &Poly| {
                    let mut acc = Poly::zero();
                    for &coef in poly.c.iter().rev() {
                        acc = ops.mul(&acc, &x).add(&Poly::constant(coef), field);
                    }
                    acc
                };
                let fx = horner(f);
                let hx = h.map(horner);
                sum += ops.count(m, &fx, hx.as_ref());
                // Odometer over the low d − 1 coefficients.
                let mut i = 0;
                loop {
                    if i + 1 >= d {
                        return sum;
                    }
                    c[i] += 1;
                    if c[i] < q {
                        break;
                    }
                    c[i] = 0;
                    i += 1;
                }
            }
        })
        .sum();
    1 + affine
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::cantor::HyperellipticCurve;
    use crate::highgenus::instances::{hyperelliptic_instance, superelliptic_power_instance};
    use crate::highgenus::kummer::SuperellipticCurve;
    use crate::highgenus::JacobianGroup;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    #[test]
    fn matches_the_jacobi_sum_orders() {
        for g in 2..=3u32 {
            let inst = hyperelliptic_instance(g, 30, (6, 30), 3).unwrap();
            let z = l_polynomial(&inst.group.field, 2, &inst.group.f, g, 1_000_000_000).unwrap();
            assert_eq!(z.jacobian_order, inst.jacobian_order, "g = {g}");
        }
        let inst = superelliptic_power_instance(3, 4, 30, (6, 30), 3).unwrap();
        let z = l_polynomial(&inst.group.field, 3, &inst.group.big_f, 3, 1_000_000_000).unwrap();
        assert_eq!(z.jacobian_order, inst.jacobian_order, "Picard");
        let inst = superelliptic_power_instance(4, 3, 30, (6, 30), 3).unwrap();
        let z = l_polynomial(&inst.group.field, 4, &inst.group.big_f, 3, 1_000_000_000).unwrap();
        assert_eq!(z.jacobian_order, inst.jacobian_order, "y^4 = x^3 + a");
    }

    /// The packed, norm-based count agrees with the polynomial one on
    /// random right-hand sides: `y^m = F` for `m = 2..6` (the norm to
    /// `F_p` and, where `p` has order `k > 1` modulo `gcd(m, p^d − 1)`, to
    /// `F_{p^k}`), `y² + hy = F` in odd characteristic and in
    /// characteristic 2, `F` with repeated and zero roots, `d = 1..4`.
    #[test]
    fn packed_count_matches_the_polynomial_count() {
        let mut rng = StdRng::seed_from_u64(31);
        let mut cases = 0;
        for &p in &[2u64, 3, 5, 7, 11, 13, 31] {
            let field = Fp::new(p).unwrap();
            for d in 1..=4usize {
                if p.pow(d as u32) > 30_000 {
                    continue;
                }
                for m in 2..=6u32 {
                    for deg in [3usize, 4, 5] {
                        let mut f = Poly::random(deg, &field, &mut rng);
                        if deg == 5 {
                            // A double root and a root at 0.
                            let r = Poly::from_fe(vec![field.element(1 % p), Fe::ONE], &field);
                            f = f
                                .mul(&r, &field)
                                .mul(&r, &field)
                                .mul(&Poly::from_fe(vec![Fe::ZERO, Fe::ONE], &field), &field);
                        }
                        let a = points_over_prime(&field, m, &f, None, d).expect("prime field");
                        let b = points_over_poly(&field, m, &f, None, d);
                        assert_eq!(a, b, "p={p} d={d} m={m} F={f:?}");
                        cases += 1;
                    }
                }
                for deg in [3usize, 5] {
                    let f = Poly::random(deg, &field, &mut rng);
                    let h = Poly::random(2, &field, &mut rng);
                    let a = points_over_prime(&field, 2, &f, Some(&h), d).expect("prime field");
                    let b = points_over_poly(&field, 2, &f, Some(&h), d);
                    assert_eq!(a, b, "p={p} d={d} h={h:?} F={f:?}");
                    cases += 1;
                }
            }
        }
        assert!(cases > 300, "{cases}");
        // An extension base field takes the polynomial path.
        let f4 = Fp::new_ext(&BigUint::from(2u32), 2).unwrap();
        assert!(points_over_prime(&f4, 3, &Poly::random(4, &f4, &mut rng), None, 2).is_none());
    }

    #[test]
    fn annihilates_random_classes_of_random_curves() {
        let mut rng = StdRng::seed_from_u64(9);
        let field = Fp::new(13).unwrap();
        for g in 1..=4u32 {
            let c = HyperellipticCurve::random(field, g, &mut rng).unwrap();
            let z = l_polynomial(&field, 2, &c.f, g, 1_000_000_000).unwrap();
            for _ in 0..3 {
                let r = c.random_element(2, &mut rng);
                assert!(c.is_identity(&c.scalar_mul(&z.jacobian_order, &r)), "g={g}");
            }
        }
        let field = Fp::new(31).unwrap();
        let c = SuperellipticCurve::random_superelliptic(field, 3, 4, &mut rng).unwrap();
        let z = l_polynomial(&field, 3, &c.big_f, 3, 1_000_000_000).unwrap();
        for _ in 0..3 {
            let r = c.random_element(2, &mut rng);
            assert!(c.is_identity(&c.scalar_mul(&z.jacobian_order, &r)));
        }
    }
}
