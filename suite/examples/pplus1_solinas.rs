//! Base-field p+1 experiments for synthetic sparse Solinas fields.
//!
//! The positive controls in this file concern deliberately constructed
//! trace-zero curves y^2 = x^3 + x with #E(F_p) = p+1.  They are not
//! attacks on standardized nonzero-trace curves.  Wall-clock timings are
//! not benchmark claims.

use cryptanalysis_suite::cryptanalysis::weak_curves::is_probable_prime;
use cryptanalysis_suite::cryptanalysis::weak_curves::smooth_order::{
    pohlig_hellman_attack, PohligHellmanOptions,
};
use cryptanalysis_suite::ecc::curve::CurveParams;
use num_bigint::{BigInt, BigUint, ToBigUint};
use num_traits::{One, Zero};

/// A pinned p+1 factorization fixture. Every prime factor fits in u64.
struct FactorFixture {
    name: &'static str,
    p: BigUint,
    factors: Vec<(u64, u32)>,
}

fn pow2(exponent: u32) -> BigUint {
    BigUint::one() << exponent
}

fn sparse_prime(terms: &[(u32, i32)]) -> BigUint {
    let value = terms.iter().fold(BigInt::zero(), |acc, (exponent, sign)| {
        acc + BigInt::from(*sign) * BigInt::from(pow2(*exponent))
    });
    assert!(value > BigInt::zero());
    value.to_biguint().expect("positive sparse prime")
}

fn big_factors(factors: &[(u64, u32)]) -> Vec<(BigUint, u32)> {
    factors
        .iter()
        .map(|(prime, exponent)| (BigUint::from(*prime), *exponent))
        .collect()
}

fn fixture_104() -> FactorFixture {
    FactorFixture {
        name: "104-bit shifted Mersenne",
        p: sparse_prime(&[(104, 1), (4, -1), (0, -1)]),
        factors: vec![
            (2, 4),
            (3, 1),
            (5, 3),
            (11, 1),
            (31, 1),
            (41, 1),
            (101, 1),
            (251, 1),
            (601, 1),
            (1801, 1),
            (4051, 1),
            (8101, 1),
            (268501, 1),
        ],
    }
}

fn fixture_113() -> FactorFixture {
    FactorFixture {
        name: "113-bit signed Solinas",
        p: sparse_prime(&[(112, 1), (80, 1), (64, -1), (32, -1), (0, -1)]),
        factors: vec![
            (2, 32),
            (3, 2),
            (5, 1),
            (7, 1),
            (13, 1),
            (17, 1),
            (97, 1),
            (241, 1),
            (257, 1),
            (641, 1),
            (673, 1),
            (6700417, 1),
        ],
    }
}

fn fixture_129() -> FactorFixture {
    FactorFixture {
        name: "129-bit signed Solinas",
        p: sparse_prime(&[(128, 1), (112, 1), (80, -1), (48, 1), (0, -1)]),
        factors: vec![
            (2, 48),
            (29, 1),
            (65537, 1),
            (2943631, 1),
            (216091834619, 1),
        ],
    }
}

fn fixture_256() -> FactorFixture {
    FactorFixture {
        name: "256-bit four-term Solinas",
        p: sparse_prime(&[(256, 1), (208, -1), (160, -1), (112, 1), (0, -1)]),
        factors: vec![
            (2, 112),
            (3, 4),
            (5, 2),
            (7, 2),
            (13, 2),
            (17, 2),
            (97, 2),
            (193, 1),
            (241, 2),
            (257, 2),
            (673, 2),
            (65537, 1),
            (22253377, 1),
        ],
    }
}

fn all_fixtures() -> Vec<FactorFixture> {
    vec![fixture_104(), fixture_113(), fixture_129(), fixture_256()]
}

fn verify_fixture(fixture: &FactorFixture) -> BigUint {
    assert!(is_probable_prime(&fixture.p), "{}: p not prime", fixture.name);
    let factors = big_factors(&fixture.factors);
    let order = factors.iter().fold(BigUint::one(), |acc, (prime, exponent)| {
        acc * prime.pow(*exponent)
    });
    assert_eq!(order, &fixture.p + BigUint::one(), "{}: wrong product", fixture.name);
    for (prime, _) in &factors {
        assert!(is_probable_prime(prime), "{}: composite factor", fixture.name);
    }
    order
}

/// Build y^2=x^3+x and lift a small x-coordinate.  p=3 (mod 4) gives
/// #E(F_p)=p+1 by the character-sum cancellation proved in the report.
fn j1728_curve(name: &'static str, p: BigUint, gx: u64) -> CurveParams {
    assert_eq!(&p % 4u32, BigUint::from(3u32));
    let x = BigUint::from(gx);
    let rhs = (&x * &x * &x + &x) % &p;
    let exponent = (&p + BigUint::one()) >> 2;
    let y = rhs.modpow(&exponent, &p);
    assert_eq!(&y * &y % &p, rhs, "chosen x is not on the curve");
    CurveParams {
        name,
        n: &p + BigUint::one(),
        p,
        a: BigUint::one(),
        b: BigUint::zero(),
        gx: x,
        gy: y,
        h: 1,
    }
}

fn largest_component_bits(components: &[BigUint]) -> u64 {
    components.iter().map(BigUint::bits).max().unwrap_or(1)
}

/// The 512-bit generated instance:
/// p+1 = X^16 (X^2+1) (X^2-X+1)^4 (X^2+X+1)^3, X=2^16.
fn generated_512() -> (BigUint, Vec<BigUint>, Vec<u32>) {
    let p = BigUint::parse_bytes(
        b"13407603358638155815325372186641999265366862820624171688594312055879426129914934940268073116869346453710124450152776033653748338457124073906314557222027263",
        10,
    )
    .unwrap();
    let x = pow2(16);
    let h4 = &x * &x + BigUint::one();
    let h6 = &x * &x - &x + BigUint::one();
    let h3 = &x * &x + &x + BigUint::one();
    (p, vec![h4, h6, h3], vec![1, 4, 3])
}

fn recover_256_bit_control() -> BigUint {
    let fixture = fixture_256();
    let order = verify_fixture(&fixture);
    let curve = j1728_curve("synthetic-pplus1-256", fixture.p.clone(), 29);
    let generator = curve.generator();
    let secret = (BigUint::one() << 255) + (BigUint::one() << 200) + 12345u32;
    let target = generator.scalar_mul(&secret, &curve.a_fe());
    let factors = big_factors(&fixture.factors);
    let outcome = pohlig_hellman_attack(
        &curve,
        &generator,
        &target,
        &order,
        Some(&factors),
        &PohligHellmanOptions::default(),
    )
    .expect("synthetic PH recovery must succeed");
    assert_eq!(outcome.order_of_g, order);
    assert_eq!(outcome.scalar, secret);
    assert_eq!(outcome.largest_prime_bits, 25);
    assert_eq!(generator.scalar_mul(&outcome.scalar, &curve.a_fe()), target);
    outcome.scalar
}

fn legendre(value: &BigUint, p: &BigUint) -> BigUint {
    value.modpow(&((p - BigUint::one()) >> 1), p)
}

fn naive_point_count(p: u64, a: &BigUint, b: &BigUint) -> u64 {
    let modulus = BigUint::from(p);
    let mut count = 1u64;
    for x in 0..p {
        let x = BigUint::from(x);
        let rhs = (&x * &x * &x + a * &x + b) % &modulus;
        if rhs.is_zero() {
            count += 1;
        } else if legendre(&rhs, &modulus) == BigUint::one() {
            count += 2;
        }
    }
    count
}

fn signed_mod(value: i128, p: u64) -> BigUint {
    let modulus = BigInt::from(p);
    let residue = (BigInt::from(value) % &modulus + &modulus) % &modulus;
    residue.to_biguint().unwrap()
}

/// Generic j-model used by the CM validation: a=3k, b=2k for
/// k=j/(1728-j), with special models at j=0 and j=1728.
fn cm_model(j: i128, p: u64) -> Option<(BigUint, BigUint)> {
    if j == 0 {
        return Some((BigUint::zero(), BigUint::one()));
    }
    if j == 1728 {
        return Some((BigUint::one(), BigUint::zero()));
    }
    let modulus = BigUint::from(p);
    let numerator = signed_mod(j, p);
    let denominator = signed_mod(1728 - j, p);
    if denominator.is_zero() {
        return None;
    }
    let inverse = denominator.modpow(&(&modulus - 2u32), &modulus);
    let k = numerator * inverse % &modulus;
    let a = 3u32 * &k % &modulus;
    let b = 2u32 * &k % &modulus;
    if (4u32 * &a * &a * &a + 27u32 * &b * &b) % &modulus == BigUint::zero() {
        return None;
    }
    Some((a, b))
}

fn main() {
    for fixture in all_fixtures() {
        let order = verify_fixture(&fixture);
        let largest = fixture
            .factors
            .iter()
            .map(|(prime, _)| BigUint::from(*prime).bits())
            .max()
            .unwrap();
        println!("{}: order bits={}, largest prime bits={}", fixture.name, order.bits(), largest);
    }
    let (p512, components, exponents) = generated_512();
    assert!(is_probable_prime(&p512));
    let x_power = pow2(256);
    let order = components
        .iter()
        .zip(exponents.iter())
        .fold(x_power, |acc, (component, exponent)| {
            acc * component.pow(*exponent)
        });
    assert_eq!(order, &p512 + BigUint::one());
    println!(
        "512-bit generated field: algebraic component bound={} bits",
        largest_component_bits(&components)
    );
    let recovered = recover_256_bit_control();
    println!("256-bit synthetic recovery verified: scalar bits={}", recovered.bits());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn factor_fixtures_are_complete() {
        let fixtures = all_fixtures();
        let expected_bits = [104, 113, 129, 256];
        let expected_largest = [19, 23, 38, 25];
        for (index, fixture) in fixtures.iter().enumerate() {
            let order = verify_fixture(fixture);
            assert_eq!(order.bits(), expected_bits[index]);
            let largest = fixture
                .factors
                .iter()
                .map(|(prime, _)| BigUint::from(*prime).bits())
                .max()
                .unwrap();
            assert_eq!(largest, expected_largest[index]);
        }
    }

    #[test]
    fn sparse_256_polynomial_identity() {
        let x = pow2(16);
        let h1 = &x - BigUint::one();
        let h2 = &x + BigUint::one();
        let h3 = &x * &x + &x + BigUint::one();
        let h6 = &x * &x - &x + BigUint::one();
        let factored = x.pow(7) * h1.pow(2) * h2 * h6 * h3.pow(2);
        let expanded = pow2(256) - pow2(208) - pow2(160) + pow2(112);
        assert_eq!(factored, expanded);
        assert_eq!(expanded, fixture_256().p + BigUint::one());
    }

    #[test]
    fn generated_512_bound_is_certified() {
        let (p, components, exponents) = generated_512();
        assert_eq!(p.bits(), 512);
        assert!(is_probable_prime(&p));
        assert_eq!(largest_component_bits(&components), 33);
        let order = components
            .iter()
            .zip(exponents.iter())
            .fold(pow2(256), |acc, (component, exponent)| {
                acc * component.pow(*exponent)
            });
        assert_eq!(order, p + BigUint::one());
    }

    #[test]
    fn nonzero_trace_pplus1_is_only_scalar_multiplication() {
        let p = BigUint::from(2029u32);
        let order = BigUint::from(1940u32);
        let trace = BigUint::from(90u32);
        assert_eq!(&p + BigUint::one() - &order, trace);
        let mut checked = 0;
        for gx in 0..64u64 {
            let rhs = ((gx as u128 * gx as u128 * gx as u128 + gx as u128) % 2029) as u64;
            let Some(y) = (0..2029u64).find(|y| (y * y) % 2029 == rhs) else {
                continue;
            };
            let curve = CurveParams {
                name: "nonzero-trace-control",
                p: p.clone(),
                a: BigUint::one(),
                b: BigUint::zero(),
                gx: BigUint::from(gx),
                gy: BigUint::from(y),
                n: order.clone(),
                h: 1,
            };
            let point = curve.generator();
            assert_eq!(
                point.scalar_mul(&(&p + BigUint::one()), &curve.a_fe()),
                point.scalar_mul(&trace, &curve.a_fe())
            );
            checked += 1;
        }
        assert!(checked >= 20);
    }

    #[test]
    fn cm_inert_models_have_trace_zero() {
        let cms = [
            (-3, 0),
            (-4, 1728),
            (-7, -3375),
            (-8, 8000),
            (-11, -32768),
            (-19, -884736),
            (-43, -884736000),
            (-67, -147197952000),
            (-163, -262537412640768000),
        ];
        let mut tested = 0;
        for p in 5..500 {
            let p_big = BigUint::from(p);
            if !is_probable_prime(&p_big) {
                continue;
            }
            for (discriminant, j) in cms {
                if (discriminant % p as i128) == 0 {
                    continue;
                }
                let residue = signed_mod(discriminant, p);
                if legendre(&residue, &p_big) != &p_big - BigUint::one() {
                    continue;
                }
                let Some((a, b)) = cm_model(j, p) else {
                    continue;
                };
                assert_eq!(naive_point_count(p, &a, &b), p + 1, "D={discriminant}, p={p}");
                tested += 1;
            }
        }
        assert!(tested >= 250);
    }

    #[test]
    fn ph_recovers_full_256_bit_synthetic_secret() {
        let recovered = recover_256_bit_control();
        assert_eq!(recovered.bits(), 256);
    }
}
