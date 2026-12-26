//! Independent exact-sphere controls for Zhang's binary-curve search.
//!
//! The oracle in this module deliberately does not use an elliptic net.  It
//! enumerates every integer vector on a squared-norm shell and assigns weight
//! one exactly when `[C+val(x)]P-Q=O`.  This isolates sphere coverage,
//! isolation, and top-down digit recovery from net/quotient arithmetic.
//! Exhaustive enumeration is a correctness reference, not the L[1/2]
//! evaluator or a performance claim.

use num_bigint::{BigInt, BigUint, Sign};
use num_integer::Integer;
use num_traits::{One, Zero};

use crate::binary_ecc::curve::{point_add, point_neg, BinaryCurve, BinaryPoint};
use crate::cryptanalysis::zhang_binary_net::signed_mul;

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

/// Enumerate all integer vectors of length `dim` with squared norm `j`.
/// Returns false instead of exceeding `limit`.
pub fn for_each_sphere_vector<F: FnMut(&[i64])>(
    dim: usize,
    j: u64,
    limit: usize,
    mut f: F,
) -> bool {
    fn rec<F: FnMut(&[i64])>(
        pos: usize,
        rem: u64,
        buf: &mut [i64],
        f: &mut F,
        count: &mut usize,
        limit: usize,
    ) -> bool {
        if pos == 0 {
            if rem == 0 {
                if *count == limit {
                    return false;
                }
                *count += 1;
                f(buf);
            }
            return true;
        }
        let bound = isqrt_u64(rem) as i64;
        for d in -bound..=bound {
            let square = (d as u64) * (d as u64);
            if square > rem {
                continue;
            }
            buf[pos - 1] = d;
            if !rec(pos - 1, rem - square, buf, f, count, limit) {
                return false;
            }
        }
        true
    }

    let mut buf = vec![0i64; dim];
    let mut count = 0usize;
    rec(dim, j, &mut buf, &mut f, &mut count, limit)
}

/// `val(x)=sum B^j x_j` with signed arbitrary-width arithmetic.
pub fn value_of_digits(x: &[i64], radix: u64) -> BigInt {
    let radix = BigInt::from(radix);
    let mut power = BigInt::one();
    let mut value = BigInt::zero();
    for &digit in x {
        value += BigInt::from(digit) * &power;
        power *= &radix;
    }
    value
}

/// Number of relation terms on one exact sphere, or `None` above the cap.
pub fn indicator_sphere_sum(
    curve: &BinaryCurve,
    p: &BinaryPoint,
    q: &BinaryPoint,
    center: &BigInt,
    dim: usize,
    j: u64,
    radix: u64,
    point_limit: usize,
) -> Option<u64> {
    let mut sum = 0u64;
    let ok = for_each_sphere_vector(dim, j, point_limit, |x| {
        let i = center + value_of_digits(x, radix);
        let ip = signed_mul(curve, p, &i);
        let residual = point_add(curve, &ip, &point_neg(q));
        if residual == BinaryPoint::Infinity {
            sum += 1;
        }
    });
    if ok {
        Some(sum)
    } else {
        None
    }
}

/// Result of exact top-down recovery and independent point replay.
#[derive(Clone, Debug)]
pub struct SphereWitness {
    pub scalar: BigInt,
    pub queries: u64,
    pub point_evaluations: u64,
}

/// Recover a scalar solely from restricted sphere sums, then verify `[i]P=Q`.
pub fn recover_indicator_witness(
    curve: &BinaryCurve,
    p: &BinaryPoint,
    q: &BinaryPoint,
    center: &BigInt,
    dim: usize,
    j: u64,
    radix: u64,
    point_limit: usize,
) -> Option<SphereWitness> {
    let mut center = center.clone();
    let mut dim = dim;
    let mut j = j;
    let mut queries = 0u64;
    let mut point_evaluations = 0u64;
    while dim > 0 {
        let bound = isqrt_u64(j) as i64;
        let power = BigInt::from(radix).pow((dim - 1) as u32);
        let mut found = false;
        for digit in -bound..=bound {
            let square = (digit as u64) * (digit as u64);
            if square > j {
                continue;
            }
            let next_center = &center + &power * digit;
            queries += 1;
            let sum = indicator_sphere_sum(
                curve,
                p,
                q,
                &next_center,
                dim - 1,
                j - square,
                radix,
                point_limit,
            )?;
            point_evaluations += sum;
            if sum != 0 {
                center = next_center;
                j -= square;
                dim -= 1;
                found = true;
                break;
            }
        }
        if !found {
            return None;
        }
    }
    if signed_mul(curve, p, &center) != *q {
        return None;
    }
    Some(SphereWitness {
        scalar: center,
        queries,
        point_evaluations,
    })
}

/// Least nonnegative residue modulo a declared subgroup order.
pub fn least_residue(scalar: &BigInt, order: &BigUint) -> BigUint {
    let modulus = BigInt::from_biguint(Sign::Plus, order.clone());
    scalar
        .mod_floor(&modulus)
        .to_biguint()
        .expect("Euclidean residue is nonnegative")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::curve::scalar_mul;
    use crate::binary_ecc::f2m::{F2mElement, IrreduciblePoly};
    use num_traits::ToPrimitive;

    fn fe(value: u64) -> F2mElement {
        F2mElement::from_biguint(&BigUint::from(value), 4)
    }

    fn fixture() -> (BinaryCurve, BinaryPoint, BigUint) {
        for a in 0..16u64 {
            for b in 1..16u64 {
                let curve = BinaryCurve {
                    m: 4,
                    irreducible: IrreduciblePoly {
                        degree: 4,
                        low_terms: vec![0, 1],
                    },
                    a: fe(a),
                    b: fe(b),
                    generator: BinaryPoint::Infinity,
                    order: BigUint::one(),
                    cofactor: BigUint::one(),
                };
                let mut points = Vec::new();
                for x in 0..16u64 {
                    for y in 0..16u64 {
                        let point = BinaryPoint::Affine { x: fe(x), y: fe(y) };
                        if curve.is_on_curve(&point) {
                            points.push(point);
                        }
                    }
                }
                for p in points {
                    if p == BinaryPoint::Infinity {
                        continue;
                    }
                    for k in 3..=32u64 {
                        if scalar_mul(&curve, &p, &BigUint::from(k)) == BinaryPoint::Infinity {
                            if k % 2 == 1 {
                                return (curve, p, BigUint::from(k));
                            }
                            break;
                        }
                    }
                }
            }
        }
        panic!("no odd-order GF(16) point")
    }

    fn balanced_digits(mut value: i64, radix: i64) -> Vec<i64> {
        let mut digits = Vec::new();
        while value != 0 {
            let mut digit = value % radix;
            if digit > radix / 2 {
                digit -= radix;
            } else if digit < -radix / 2 {
                digit += radix;
            }
            digits.push(digit);
            value = (value - digit) / radix;
        }
        digits
    }

    #[test]
    fn exact_shell_counts_include_unbalanced_vectors() {
        let mut shell = Vec::new();
        assert!(for_each_sphere_vector(2, 4, 100, |x| shell.push(x.to_vec())));
        assert_eq!(shell.len(), 4); // (+/-2,0),(0,+/-2)
        let mut shell = Vec::new();
        assert!(for_each_sphere_vector(2, 5, 100, |x| shell.push(x.to_vec())));
        assert_eq!(shell.len(), 8); // (+/-1,+/-2) and (+/-2,+/-1)
        assert_eq!(value_of_digits(&[2, -1], 5), BigInt::from(-3));
    }

    #[test]
    fn indicator_sphere_recovers_and_replays_small_scalars() {
        let (curve, p, r) = fixture();
        for k in 0..r.to_u64().unwrap() {
            let q = scalar_mul(&curve, &p, &BigUint::from(k));
            let digits = balanced_digits(k as i64, 5);
            let dim = digits.len().max(1);
            let j = digits.iter().map(|d| (d * d) as u64).sum();
            let center = BigInt::zero();
            let witness = recover_indicator_witness(&curve, &p, &q, &center, dim, j, 5, 10_000)
                .unwrap_or_else(|| panic!("no witness for scalar {k}"));
            assert_eq!(least_residue(&witness.scalar, &r), BigUint::from(k));
            assert_eq!(signed_mul(&curve, &p, &witness.scalar), q);
        }
    }

    #[test]
    fn zero_shell_and_empty_shell_are_distinct() {
        let (curve, p, _) = fixture();
        let q = BinaryPoint::Infinity;
        assert_eq!(
            indicator_sphere_sum(&curve, &p, &q, &BigInt::zero(), 2, 0, 5, 100),
            Some(1)
        );
        assert_eq!(
            indicator_sphere_sum(&curve, &p, &q, &BigInt::zero(), 2, 3, 5, 100),
            Some(0)
        );
        let witness =
            recover_indicator_witness(&curve, &p, &q, &BigInt::zero(), 2, 0, 5, 100).unwrap();
        assert!(witness.scalar.is_zero());
    }
}
