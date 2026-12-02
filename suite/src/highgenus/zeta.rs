//! Exact `#Jac(F_q)` of a one-point model `y^m = F(x)` or `y² + h(x)y =
//! F(x)` from its L-polynomial, by counting points over `F_{q^d}` for
//! `d = 1..g` (any field `F_q`, `q < 2^64`), and the lift of an
//! L-polynomial from `F_q` to `F_{q^n}` ([`lift_l_poly`]).
//!
//! `N_d = #C(F_{p^d}) = 1 + Σ_{x ∈ F_{p^d}} #{t ∈ F_{p^d} : t^m = F(x)}`
//! (the `1` is the point at infinity, rational and unique on a one-point
//! model). The `x` are grouped by minimal polynomial: a monic irreducible
//! `π` of degree `e | d` contributes `e` values of `x`, all with the same
//! count — `1` when `π | F`, else `gcd(m, p^d − 1)` when `F mod π` is an
//! `m`-th power in `F_{p^d}` and `0` otherwise. The power test runs in
//! `F_{p^e} = F_p[x]/π` with the exponent reduced modulo `p^e − 1`.
//!
//! From `s_k = p^k + 1 − N_k` Newton's identities give the coefficients
//! `a_1..a_g` of `L(T) = ∏ (1 − α_i T)`, the functional equation
//! `a_{2g−k} = p^{g−k} a_k` the rest, and `#Jac(F_p) = L(1)`.
//!
//! Cost: one exponentiation per monic irreducible of degree `≤ g`, about
//! `p^g / g` of them; [`l_polynomial`] refuses above a work cap. The order
//! is exact (no Hasse–Weil guess), and the caller still checks `h·R = 0`.

use num_bigint::{BigInt, BigUint};
use num_integer::Integer;
use num_traits::{One, Signed, Zero};

use super::fp::Fp;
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
        } else if i % 2 == 0 {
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
                    let disc = self
                        .mul(hx, hx)
                        .add(&fx.mul_scalar(k.reduce_u64(4), k), k);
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
fn points_over(field: &Fp, m: u32, f: &Poly, h: Option<&Poly>, d: usize) -> u64 {
    use rand::rngs::StdRng;
    use rand::SeedableRng;
    use rayon::prelude::*;
    let q = field.q_u64().expect("counting needs a small field");
    let qd = q.pow(d as u32);
    let gd = gcd_u64(m as u64, (qd - 1) % m as u64);
    let pi = (d > 1).then(|| Poly::random_irreducible(d, field, &mut StdRng::seed_from_u64(d as u64)));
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
