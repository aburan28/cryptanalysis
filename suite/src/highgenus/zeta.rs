//! Exact `#Jac(F_p)` of a one-point model `y^m = F(x)` from its
//! L-polynomial, by counting points over `F_{p^d}` for `d = 1..g`.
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
use num_traits::{One, Signed, ToPrimitive, Zero};

use super::ext::Fq;
use super::fp::Fp;
use super::poly::Poly;
use super::HgError;

/// L-polynomial data of a curve over `F_p`.
#[derive(Clone, Debug)]
pub struct ZetaReport {
    /// `N_1..N_g`.
    pub point_counts: Vec<BigUint>,
    /// `a_0..a_{2g}` of `L(T)`.
    pub l_poly: Vec<BigInt>,
    /// `L(1) = #Jac(F_p)`.
    pub jacobian_order: BigUint,
    /// Monic irreducibles enumerated (one exponentiation each).
    pub irreducibles: u128,
}

/// Number of monic irreducibles of degree `≤ g` over `F_p` (the work unit).
pub fn counting_work(p: u64, genus: u32) -> u128 {
    (1..=genus as usize)
        .map(|e| Poly::count_monic_irreducibles(e, p))
        .fold(0u128, |a, b| a.saturating_add(b))
}

/// Exact L-polynomial and `#Jac(F_p)` of `y^m = F(x)` of genus `genus`;
/// refuses when [`counting_work`] exceeds `max_irreducibles`.
pub fn l_polynomial(
    field: &Fp,
    m: u32,
    f: &Poly,
    genus: u32,
    max_irreducibles: u128,
) -> Result<ZetaReport, HgError> {
    let p = field.p();
    let g = genus as usize;
    if g == 0 {
        return Err(HgError::Unsupported("genus 0"));
    }
    let work = counting_work(p, genus);
    if work > max_irreducibles {
        return Err(HgError::Unsupported(
            "point counting over F_{p^d}, d ≤ g, is above the work cap",
        ));
    }
    let pb = BigUint::from(p);
    let mut counts: Vec<BigUint> = vec![BigUint::one(); g];
    // gcd(m, p^d − 1) and (p^d − 1)/gcd for each d.
    let pd_minus_1: Vec<BigUint> = (1..=g).map(|d| pb.pow(d as u32) - 1u32).collect();
    let gd: Vec<u64> = pd_minus_1
        .iter()
        .map(|v| (v % BigUint::from(m)).to_u64().unwrap_or(0))
        .map(|r| gcd_u64(m as u64, r))
        .collect();
    for e in 1..=g {
        let pe_minus_1 = pb.pow(e as u32) - 1u32;
        // Exponents (p^d − 1)/g_d mod (p^e − 1) for d = e, 2e, … ≤ g.
        let ds: Vec<usize> = (e..=g).step_by(e).collect();
        let exps: Vec<BigUint> = ds
            .iter()
            .map(|&d| (&pd_minus_1[d - 1] / BigUint::from(gd[d - 1])) % &pe_minus_1)
            .collect();
        for pi in Poly::all_monic_irreducibles(e, field) {
            let a = f.rem(&pi, field);
            if a.is_zero() {
                for &d in &ds {
                    counts[d - 1] += e as u32;
                }
                continue;
            }
            let fq = Fq::new(*field, pi);
            for (idx, &d) in ds.iter().enumerate() {
                if fq.pow(&a, &exps[idx]).is_one() {
                    counts[d - 1] += BigUint::from(e as u64 * gd[d - 1]);
                }
            }
        }
    }
    // Newton: k a_k = −Σ_{i=1..k} s_i a_{k−i}, s_k = p^k + 1 − N_k.
    let mut a: Vec<BigInt> = vec![BigInt::zero(); 2 * g + 1];
    a[0] = BigInt::one();
    let s: Vec<BigInt> = (1..=g)
        .map(|k| BigInt::from(pb.pow(k as u32)) + 1 - BigInt::from(counts[k - 1].clone()))
        .collect();
    for k in 1..=g {
        let mut acc = BigInt::zero();
        for i in 1..=k {
            acc += &s[i - 1] * &a[k - i];
        }
        let (q, r) = (-acc).div_rem(&BigInt::from(k));
        if !r.is_zero() {
            return Err(HgError::BadCurve(
                "point counts are not those of a curve of this genus",
            ));
        }
        a[k] = q;
    }
    for k in 0..g {
        a[2 * g - k] = BigInt::from(pb.pow((g - k) as u32)) * &a[k];
    }
    let total: BigInt = a.iter().sum();
    if !total.is_positive() {
        return Err(HgError::BadCurve("L(1) is not positive"));
    }
    Ok(ZetaReport {
        point_counts: counts,
        l_poly: a,
        jacobian_order: total.to_biguint().expect("positive"),
        irreducibles: work,
    })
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
            let z = l_polynomial(&inst.group.field, 2, &inst.group.f, g, 10_000_000).unwrap();
            assert_eq!(z.jacobian_order, inst.jacobian_order, "g = {g}");
        }
        let inst = superelliptic_power_instance(3, 4, 30, (6, 30), 3).unwrap();
        let z = l_polynomial(&inst.group.field, 3, &inst.group.big_f, 3, 10_000_000).unwrap();
        assert_eq!(z.jacobian_order, inst.jacobian_order, "Picard");
        let inst = superelliptic_power_instance(4, 3, 30, (6, 30), 3).unwrap();
        let z = l_polynomial(&inst.group.field, 4, &inst.group.big_f, 3, 10_000_000).unwrap();
        assert_eq!(z.jacobian_order, inst.jacobian_order, "y^4 = x^3 + a");
    }

    #[test]
    fn annihilates_random_classes_of_random_curves() {
        let mut rng = StdRng::seed_from_u64(9);
        let field = Fp::new(13).unwrap();
        for g in 1..=4u32 {
            let c = HyperellipticCurve::random(field, g, &mut rng).unwrap();
            let z = l_polynomial(&field, 2, &c.f, g, 10_000_000).unwrap();
            for _ in 0..3 {
                let r = c.random_element(2, &mut rng);
                assert!(c.is_identity(&c.scalar_mul(&z.jacobian_order, &r)), "g={g}");
            }
        }
        let field = Fp::new(31).unwrap();
        let c = SuperellipticCurve::random_superelliptic(field, 3, 4, &mut rng).unwrap();
        let z = l_polynomial(&field, 3, &c.big_f, 3, 10_000_000).unwrap();
        for _ in 0..3 {
            let r = c.random_element(2, &mut rng);
            assert!(c.is_identity(&c.scalar_mul(&z.jacobian_order, &r)));
        }
    }
}
