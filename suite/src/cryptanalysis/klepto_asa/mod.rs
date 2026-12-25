//! Synthetic Curve25519 full-group Elligator2 transport controls.
//!
//! This is variable-time research arithmetic, not a signing implementation.

use crate::ecc::curve25519::{fe_add, fe_inv, fe_mul, fe_sq, fe_sqrt, fe_sub, p};
use num_bigint::BigUint;
use num_traits::{One, Zero};
use rand::RngCore;

#[derive(Clone, Debug, PartialEq, Eq)]
struct Affine {
    x: BigUint,
    y: BigUint,
}

type Point = Option<Affine>;

fn curve_a() -> BigUint {
    BigUint::from(486662u32)
}

fn subgroup_order() -> BigUint {
    BigUint::parse_bytes(
        b"7237005577332262213973186563042994240857116359379907606001950938285454250989",
        10,
    )
    .expect("fixed Curve25519 subgroup order")
}

fn half() -> BigUint {
    (p() - BigUint::one()) >> 1
}

fn rep_count() -> BigUint {
    half() + BigUint::one()
}

fn neg(value: &BigUint) -> BigUint {
    fe_sub(&BigUint::zero(), value)
}

fn rhs(x: &BigUint) -> BigUint {
    let x2 = fe_sq(x);
    fe_add(&fe_add(&fe_mul(&x2, x), &fe_mul(&curve_a(), &x2)), x)
}

fn root(value: &BigUint) -> Option<BigUint> {
    let y = fe_sqrt(value)?;
    let minus_y = neg(&y);
    Some(y.min(minus_y))
}

fn on_curve(point: &Affine) -> bool {
    point.x < p() && point.y < p() && fe_sq(&point.y) == rhs(&point.x)
}

fn direct(rep: &BigUint) -> Point {
    if rep >= &rep_count() {
        return None;
    }
    if rep.is_zero() {
        return Some(Affine {
            x: BigUint::zero(),
            y: BigUint::zero(),
        });
    }
    let denominator = fe_add(&BigUint::one(), &fe_mul(&BigUint::from(2u8), &fe_sq(rep)));
    if denominator.is_zero() {
        return None;
    }
    let w = neg(&fe_mul(&curve_a(), &fe_inv(&denominator)));
    let legendre = rhs(&w).modpow(&((p() - BigUint::one()) >> 1), &p());
    let positive = legendre == BigUint::one();
    if !positive && legendre != p() - BigUint::one() {
        return None;
    }
    let x = if positive {
        w
    } else {
        fe_sub(&neg(&w), &curve_a())
    };
    let y = root(&rhs(&x))?;
    Some(Affine {
        x,
        y: if positive { neg(&y) } else { y },
    })
}

fn inverse(point: &Point) -> Option<BigUint> {
    let point = point.as_ref()?;
    if !on_curve(point) {
        return None;
    }
    if point.x.is_zero() && point.y.is_zero() {
        return Some(BigUint::zero());
    }
    if point.x == neg(&curve_a()) || point.y.is_zero() {
        return None;
    }
    let square = if point.y <= half() {
        let denominator = fe_mul(&BigUint::from(2u8), &fe_add(&point.x, &curve_a()));
        neg(&fe_mul(&point.x, &fe_inv(&denominator)))
    } else {
        let denominator = fe_mul(&BigUint::from(2u8), &point.x);
        neg(&fe_mul(
            &fe_add(&point.x, &curve_a()),
            &fe_inv(&denominator),
        ))
    };
    let rep = root(&square)?;
    if rep >= rep_count() || direct(&rep) != Some(point.clone()) {
        return None;
    }
    Some(rep)
}

fn add(first: &Point, second: &Point) -> Point {
    let (Some(p1), Some(p2)) = (first.as_ref(), second.as_ref()) else {
        return first.clone().or_else(|| second.clone());
    };
    if p1.x == p2.x && fe_add(&p1.y, &p2.y).is_zero() {
        return None;
    }
    let slope = if p1 == p2 {
        let numerator = fe_add(
            &fe_add(
                &fe_mul(&BigUint::from(3u8), &fe_sq(&p1.x)),
                &fe_mul(&fe_mul(&BigUint::from(2u8), &curve_a()), &p1.x),
            ),
            &BigUint::one(),
        );
        fe_mul(&numerator, &fe_inv(&fe_mul(&BigUint::from(2u8), &p1.y)))
    } else {
        fe_mul(&fe_sub(&p2.y, &p1.y), &fe_inv(&fe_sub(&p2.x, &p1.x)))
    };
    let x = fe_sub(&fe_sub(&fe_sub(&fe_sq(&slope), &curve_a()), &p1.x), &p2.x);
    let y = fe_sub(&fe_mul(&slope, &fe_sub(&p1.x, &x)), &p1.y);
    Some(Affine { x, y })
}

fn multiply(scalar: &BigUint, point: &Point) -> Point {
    let mut n = scalar.clone();
    let mut base = point.clone();
    let mut result = None;
    while !n.is_zero() {
        if (&n & BigUint::one()) == BigUint::one() {
            result = add(&result, &base);
        }
        base = add(&base, &base);
        n >>= 1;
    }
    result
}

fn basepoint() -> Point {
    let x = BigUint::from(9u8);
    Some(Affine {
        y: root(&rhs(&x)).expect("Curve25519 basepoint ordinate"),
        x,
    })
}

fn torsion_generator() -> Point {
    for u in 1u32..100 {
        let x = BigUint::from(u);
        let Some(y) = root(&rhs(&x)) else { continue };
        let candidate = multiply(&subgroup_order(), &Some(Affine { x, y }));
        if candidate.is_some()
            && multiply(&BigUint::from(8u8), &candidate).is_none()
            && multiply(&BigUint::from(4u8), &candidate).is_some()
        {
            return candidate;
        }
    }
    panic!("no eight-torsion generator found in fixed search")
}

/// A retained synthetic Elligator representative and its generation cost.
#[derive(Debug)]
pub struct FullgroupSample {
    pub scalar: BigUint,
    pub torsion_index: u8,
    pub representative: BigUint,
    pub attempts: u32,
    pub scalar_draws: u32,
}

fn sample_scalar<R: RngCore>(rng: &mut R) -> (BigUint, u32) {
    let order = subgroup_order();
    let mut draws = 0u32;
    loop {
        draws = draws.checked_add(1).expect("scalar draw counter overflow");
        let mut bytes = [0u8; 32];
        rng.fill_bytes(&mut bytes);
        bytes[31] &= 0x1f;
        let candidate = BigUint::from_bytes_le(&bytes);
        if candidate < order {
            return (candidate, draws);
        }
    }
}

fn sample_with_base<R: RngCore>(rng: &mut R, g: &Point, torsion: &Point) -> FullgroupSample {
    let mut attempts = 0u32;
    let mut scalar_draws = 0u32;
    loop {
        attempts = attempts.checked_add(1).expect("attempt counter overflow");
        let (scalar, draws) = sample_scalar(rng);
        scalar_draws = scalar_draws
            .checked_add(draws)
            .expect("scalar draw counter overflow");
        let mut torsion_byte = [0u8; 1];
        rng.fill_bytes(&mut torsion_byte);
        let torsion_index = torsion_byte[0] & 7;
        let point = add(
            &multiply(&scalar, g),
            &multiply(&BigUint::from(torsion_index), torsion),
        );
        if let Some(representative) = inverse(&point) {
            return FullgroupSample {
                scalar,
                torsion_index,
                representative,
                attempts,
                scalar_draws,
            };
        }
    }
}

/// Draw one invertible full-group point with unbiased scalar and torsion draws.
///
/// The RNG must supply uniform bytes. This research helper is variable-time.
pub fn sample_fullgroup_rep<R: RngCore>(rng: &mut R) -> FullgroupSample {
    let g = basepoint();
    let torsion = torsion_generator();
    sample_with_base(rng, &g, &torsion)
}

/// Check a deterministic full-group Elligator/DH control case.
///
/// Returns whether the point has a canonical representative. The DH identity
/// and any recovered representative are checked regardless of that outcome.
pub fn fullgroup_control(e: u64, torsion_index: u8, holder_scalar: u64) -> bool {
    assert!(torsion_index < 8 && holder_scalar.is_multiple_of(8));
    let g = basepoint();
    let torsion = torsion_generator();
    check_case(e, torsion_index, holder_scalar, &g, &torsion)
}

fn check_case(e: u64, torsion_index: u8, holder_scalar: u64, g: &Point, torsion: &Point) -> bool {
    let ephemeral = add(
        &multiply(&BigUint::from(e), g),
        &multiply(&BigUint::from(torsion_index), torsion),
    );
    let holder = multiply(&BigUint::from(holder_scalar), g);
    assert_eq!(
        multiply(&BigUint::from(holder_scalar), &ephemeral),
        multiply(&BigUint::from(e), &holder)
    );
    if let Some(rep) = inverse(&ephemeral) {
        assert_eq!(direct(&rep), ephemeral);
        true
    } else {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, SeedableRng};
    use sha2::{Digest, Sha256};

    #[test]
    fn published_elligator_direct_inverse_vector() {
        let rep = BigUint::from_bytes_le(
            &hex::decode("66665895c5bc6e44ba8d65fd9307092e3244bf2c18877832bd568cb3a2d38a12")
                .unwrap(),
        );
        let expected = Some(Affine {
            x: BigUint::from_bytes_le(
                &hex::decode("04d44290d13100b2c25290c9343d70c12ed4813487a07ac1176daa5925e7975e")
                    .unwrap(),
            ),
            y: BigUint::from_bytes_le(
                &hex::decode("c35aa4226513c49a3c12b48d47f7e176e64c122345cad87c4e3ec9a72c828900")
                    .unwrap(),
            ),
        });
        assert_eq!(direct(&rep), expected);
        assert_eq!(inverse(&expected), Some(rep));
    }

    #[test]
    fn exceptional_field_and_rep_endpoints() {
        let exponent = (p() - BigUint::one()) >> 1;
        let nonresidue = p() - BigUint::one();
        let minus_half = neg(&fe_inv(&BigUint::from(2u8)));
        assert_eq!(minus_half.modpow(&exponent, &p()), nonresidue);
        let discriminant = fe_sub(&fe_sq(&curve_a()), &BigUint::from(4u8));
        assert_eq!(discriminant.modpow(&exponent, &p()), nonresidue);
        let zero = BigUint::zero();
        assert_eq!(inverse(&direct(&zero)), Some(zero));
        let highest = rep_count() - BigUint::one();
        assert_eq!(inverse(&direct(&highest)), Some(highest));
        assert_eq!(direct(&rep_count()), None);
    }

    #[test]
    fn cross_language_elligator_digest() {
        let mut reps = vec![
            BigUint::zero(),
            BigUint::one(),
            rep_count() - BigUint::one(),
        ];
        let mut counter = 0u32;
        let mut rejected = 0u32;
        while reps.len() < 131 {
            let mut source = Sha256::new();
            source.update(b"klepto-asa-map-v1|");
            source.update(counter.to_be_bytes());
            let digest = source.finalize();
            counter += 1;
            let mut bytes = digest.to_vec();
            bytes[31] &= 0x3f;
            let candidate = BigUint::from_bytes_le(&bytes);
            if candidate < rep_count() {
                reps.push(candidate);
            } else {
                rejected += 1;
            }
        }
        assert_eq!(counter, 128);
        assert_eq!(rejected, 0);
        let mut transcript = Sha256::new();
        for rep in reps {
            let point = direct(&rep).expect("canonical representative maps to point");
            assert_eq!(inverse(&Some(point.clone())), Some(rep.clone()));
            for value in [&rep, &point.x, &point.y] {
                let mut bytes = value.to_bytes_le();
                bytes.resize(32, 0);
                transcript.update(bytes);
            }
        }
        assert_eq!(
            hex::encode(transcript.finalize()),
            "7e5e965faeefe1ca1af4fcb5e1f08a26405bb3c5ae56f6e65ef8ef52a77b3dbf"
        );
    }

    #[test]
    fn fullgroup_dh_and_inverse_controls() {
        let g = basepoint();
        assert!(multiply(&subgroup_order(), &g).is_none());
        let torsion = torsion_generator();
        assert!(multiply(&BigUint::from(8u8), &torsion).is_none());
        assert!(multiply(&BigUint::from(4u8), &torsion).is_some());
        let mut accepted = 0;
        for e in 1..=3 {
            for torsion_index in 0..8 {
                accepted += usize::from(check_case(e, torsion_index, 40, &g, &torsion));
            }
        }
        assert!(accepted > 0 && accepted < 24);

        let with_torsion = add(&g, &torsion);
        assert_ne!(
            multiply(&BigUint::from(41u8), &with_torsion),
            multiply(&BigUint::from(41u8), &g)
        );
        assert_eq!(inverse(&None), None);
        assert_eq!(
            inverse(&Some(Affine {
                x: BigUint::zero(),
                y: BigUint::zero()
            })),
            Some(BigUint::zero())
        );
    }

    #[test]
    fn frozen_sampler_cases() {
        let mut rng = StdRng::from_seed([0x42u8; 32]);
        let g = basepoint();
        let torsion = torsion_generator();
        let holder_scalar = BigUint::from(40u8);
        let holder = multiply(&holder_scalar, &g);
        for case in 0..4 {
            let sample = sample_with_base(&mut rng, &g, &torsion);
            let point = direct(&sample.representative);
            assert_eq!(inverse(&point), Some(sample.representative.clone()));
            assert_eq!(
                multiply(&subgroup_order(), &point).is_none(),
                sample.torsion_index == 0
            );
            assert_eq!(
                multiply(&holder_scalar, &point),
                multiply(&sample.scalar, &holder)
            );
            println!(
                "case={case} attempts={} scalar_draws={} torsion_index={}",
                sample.attempts, sample.scalar_draws, sample.torsion_index
            );
        }
    }
}
