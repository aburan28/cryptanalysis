//! Known-answer tests for the extension fields: the [`Fp`] API over
//! `F_{2^k}` and odd `F_{p^k}`, polynomial factoring over `F_q`, the Cantor
//! engine for `y² + h(x) y = f(x)` in characteristic 2 and over odd
//! extensions, the ideal engine over `F_{2^k}`, point counts against brute
//! force, and the lift of an L-polynomial from `F_p` to `F_{p^n}` against a
//! direct count.

use num_bigint::BigUint;
use rand::rngs::StdRng;
use rand::SeedableRng;

use super::cantor::HyperellipticCurve;
use super::fp::{Fe, Fp};
use super::kummer::SuperellipticCurve;
use super::poly::Poly;
use super::zeta::{l_polynomial, l_polynomial_h, lift_l_poly};
use super::JacobianGroup;

fn ext(p: u64, k: u32) -> Fp {
    Fp::new_ext(&BigUint::from(p), k).unwrap()
}

fn fields() -> Vec<Fp> {
    vec![
        ext(2, 2),
        ext(2, 7),
        ext(2, 64),
        ext(2, 127),
        ext(2, 163),
        ext(2, 256),
        ext(3, 2),
        ext(3, 5),
        ext(5, 3),
        ext(7, 2),
        ext(101, 3),
        ext((1 << 61) - 1, 2),
    ]
}

#[test]
fn field_api_over_extension_fields() {
    let mut rng = StdRng::seed_from_u64(11);
    for f in fields() {
        assert_eq!(f.q_big(), f.p_big().pow(f.degree()), "{}", f.name());
        for _ in 0..30 {
            let (a, b, c) = (f.random(&mut rng), f.random(&mut rng), f.random(&mut rng));
            assert!(f.is_canonical(a));
            assert_eq!(f.mul(f.add(a, b), c), f.add(f.mul(a, c), f.mul(b, c)));
            assert_eq!(f.sub(f.add(a, b), b), a);
            assert_eq!(f.add(a, f.neg(a)), Fe::ZERO);
            if !a.is_zero() {
                assert_eq!(f.mul(a, f.inv(a).unwrap()), Fe::ONE, "{}", f.name());
            }
            let sq = f.sqr(a);
            assert!(f.is_square(sq));
            let r = f.sqrt(sq).unwrap();
            assert_eq!(f.sqr(r), sq, "{}", f.name());
            // p-th root inverts the Frobenius.
            let ap = f.pow_big(a, &f.p_big());
            assert_eq!(f.pth_root(ap), a, "{}", f.name());
            // a^q = a.
            assert_eq!(f.pow_big(a, &f.q_big()), a, "{}", f.name());
        }
        if f.char_two() {
            // Exactly half the elements have trace 0 (spot check: Tr(1) = k mod 2).
            let one_trace = f.trace2(Fe::ONE);
            assert_eq!(one_trace.is_zero(), f.degree() % 2 == 0);
        } else {
            // Non-squares exist and are detected.
            let mut found = false;
            for _ in 0..64 {
                let a = f.random_nonzero(&mut rng);
                if !f.is_square(a) {
                    assert!(f.sqrt(a).is_none());
                    found = true;
                    break;
                }
            }
            assert!(found, "{}", f.name());
        }
    }
    // Index round trip on small fields.
    for f in [ext(2, 5), ext(3, 3), ext(5, 2)] {
        let q = f.q_u64().unwrap();
        let mut seen = std::collections::HashSet::new();
        for i in 0..q {
            let a = f.element(i);
            assert!(f.is_canonical(a));
            assert_eq!(f.index(a), i);
            assert!(seen.insert(a));
        }
    }
}

#[test]
fn polynomials_factor_over_extension_fields() {
    let mut rng = StdRng::seed_from_u64(12);
    for f in [ext(2, 3), ext(2, 8), ext(3, 2), ext(5, 3), ext(2, 61)] {
        // A product of random irreducibles factors back.
        let mut want: Vec<(Poly, usize)> = Vec::new();
        let mut prod = Poly::one();
        for (d, e) in [(1usize, 2usize), (2, 1), (3, 1)] {
            let g = Poly::random_irreducible(d, &f, &mut rng);
            if want.iter().any(|(h, _)| *h == g) {
                continue;
            }
            for _ in 0..e {
                prod = prod.mul(&g, &f);
            }
            want.push((g, e));
        }
        let mut got = prod.factor(&f, &mut rng);
        want.sort_by(|a, b| (a.0.degree(), &a.0.c).cmp(&(b.0.degree(), &b.0.c)));
        got.sort_by(|a, b| (a.0.degree(), &a.0.c).cmp(&(b.0.degree(), &b.0.c)));
        assert_eq!(got, want, "{}", f.name());
        // Roots of a product of distinct linear factors.
        let mut rs: Vec<Fe> = (0..4).map(|_| f.random(&mut rng)).collect();
        rs.sort_unstable();
        rs.dedup();
        let mut lin = Poly::one();
        for &r in &rs {
            lin = lin.mul(&Poly::from_fe(vec![f.neg(r), Fe::ONE], &f), &f);
        }
        assert_eq!(lin.roots(&f), rs, "{}", f.name());
    }
    // Irreducible counts over small F_q.
    for f in [ext(2, 2), ext(2, 3), ext(3, 2)] {
        let q = f.q_u64().unwrap();
        for d in 1..=3 {
            let all = Poly::all_monic_irreducibles(d, &f);
            assert_eq!(
                all.len() as u128,
                Poly::count_monic_irreducibles(d, q),
                "{} d {d}",
                f.name()
            );
        }
    }
}

/// `#C(F_q)` of `y² + h y = f` by enumerating every `(x, y)`.
fn brute_points(c: &HyperellipticCurve) -> u64 {
    let k = &c.field;
    let q = k.q_u64().unwrap();
    let mut n = 1;
    for i in 0..q {
        let x = k.element(i);
        let fx = c.f.eval(x, k);
        let hx = c.h.eval(x, k);
        for j in 0..q {
            let y = k.element(j);
            if k.add(k.sqr(y), k.mul(hx, y)) == fx {
                n += 1;
            }
        }
    }
    n
}

#[test]
fn characteristic_two_hyperelliptic_jacobians() {
    let mut rng = StdRng::seed_from_u64(13);
    for (k, g) in [(2u32, 2u32), (3, 2), (4, 2), (5, 2), (3, 3), (4, 3), (2, 4)] {
        let f = ext(2, k);
        for _ in 0..3 {
            let c = HyperellipticCurve::random(f, g, &mut rng).unwrap();
            assert!(!c.h.is_zero());
            let z = l_polynomial_h(&f, 2, &c.f, Some(&c.h), g, 2_000_000_000).unwrap();
            assert_eq!(
                z.point_counts[0],
                BigUint::from(brute_points(&c)),
                "F_2^{k} g {g}"
            );
            for _ in 0..4 {
                let a = c.random_element(2, &mut rng);
                let b = c.random_element(2, &mut rng);
                let d = c.random_element(2, &mut rng);
                c.validate(&a).unwrap();
                let ab = c.add(&a, &b);
                c.validate(&ab).unwrap();
                assert_eq!(
                    c.add(&ab, &d),
                    c.add(&a, &c.add(&b, &d)),
                    "assoc F_2^{k} g {g}"
                );
                assert!(
                    c.is_identity(&c.add(&a, &c.neg(&a))),
                    "inverse F_2^{k} g {g}"
                );
                assert!(
                    c.is_identity(&c.scalar_mul(&z.jacobian_order, &a)),
                    "order F_2^{k} g {g}"
                );
            }
        }
    }
}

#[test]
fn odd_extension_hyperelliptic_jacobians() {
    let mut rng = StdRng::seed_from_u64(14);
    for (p, k, g) in [(3u64, 2u32, 2u32), (3, 3, 2), (5, 2, 2), (7, 2, 3)] {
        let f = ext(p, k);
        // y² = f and y² + h y = f (the second only checked for consistency).
        let c = HyperellipticCurve::random(f, g, &mut rng).unwrap();
        let z = l_polynomial(&f, 2, &c.f, g, 2_000_000_000).unwrap();
        assert_eq!(z.point_counts[0], BigUint::from(brute_points(&c)));
        let h = Poly::random(1, &f, &mut rng);
        let ch = HyperellipticCurve::with_h(f, h.clone(), c.f.clone()).unwrap();
        let zh = l_polynomial_h(&f, 2, &ch.f, Some(&ch.h), g, 2_000_000_000).unwrap();
        assert_eq!(zh.point_counts[0], BigUint::from(brute_points(&ch)));
        for (curve, order) in [(&c, &z.jacobian_order), (&ch, &zh.jacobian_order)] {
            for _ in 0..3 {
                let a = curve.random_element(2, &mut rng);
                let b = curve.random_element(2, &mut rng);
                curve.validate(&curve.add(&a, &b)).unwrap();
                assert!(curve.is_identity(&curve.scalar_mul(order, &a)), "F_{p}^{k}");
            }
        }
    }
}

#[test]
fn lifted_orders_match_direct_counts() {
    // Curves over F_2 and F_3, counted over F_{p^n} directly and lifted.
    let mut rng = StdRng::seed_from_u64(15);
    for (p, g, ns) in [
        (2u64, 2u32, vec![2u32, 3, 4, 5]),
        (3, 2, vec![2, 3]),
        (2, 3, vec![2]),
    ] {
        let base = Fp::new(p).unwrap();
        let c0 = HyperellipticCurve::random(base, g, &mut rng).unwrap();
        // Coefficients in F_p, read as constants of F_{p^n}.
        let h0: Vec<u64> = c0.h.c.iter().map(|x| x.lo()).collect();
        let f0: Vec<u64> = c0.f.c.iter().map(|x| x.lo()).collect();
        let z0 = l_polynomial_h(&base, 2, &c0.f, Some(&c0.h), g, 2_000_000_000).unwrap();
        for n in ns {
            let fe = ext(p, n);
            let h = Poly::from_coeffs(h0.clone(), &fe);
            let f = Poly::from_coeffs(f0.clone(), &fe);
            let zn = l_polynomial_h(&fe, 2, &f, Some(&h), g, 20_000_000_000).unwrap();
            let lifted = lift_l_poly(&z0.l_poly, n);
            assert_eq!(lifted, zn.l_poly, "p {p} g {g} n {n}");
            let sum: num_bigint::BigInt = lifted.iter().sum();
            assert_eq!(sum.to_biguint().unwrap(), zn.jacobian_order);
        }
    }
}

#[test]
fn picard_curves_over_binary_fields() {
    let mut rng = StdRng::seed_from_u64(16);
    for k in [3u32, 4] {
        let f = ext(2, k);
        let c = SuperellipticCurve::random_superelliptic(f, 3, 4, &mut rng).unwrap();
        assert_eq!(c.genus, 3);
        let z = l_polynomial(&f, 3, &c.big_f, 3, 2_000_000_000).unwrap();
        for _ in 0..3 {
            let a = c.random_element(2, &mut rng);
            assert!(
                c.is_identity(&c.scalar_mul(&z.jacobian_order, &a)),
                "F_2^{k}"
            );
        }
    }
}

/// Field-operation timings (run with --ignored --nocapture); not a test of
/// correctness, an aid for the speed work on odd extensions.
#[test]
#[ignore]
fn field_operation_timings() {
    use std::time::Instant;
    let mut rng = StdRng::seed_from_u64(99);
    for f in [
        Fp::new(1009).unwrap(),
        ext(2, 61),
        ext(2, 127),
        ext(3, 40),
        ext(3, 101),
        ext(7, 5),
        ext(101, 3),
    ] {
        let xs: Vec<Fe> = (0..1024).map(|_| f.random_nonzero(&mut rng)).collect();
        let reps = 200usize;
        let t = Instant::now();
        let mut acc = Fe::ONE;
        for _ in 0..reps {
            for &x in &xs {
                acc = f.mul(acc, x);
            }
        }
        let mul_ns = t.elapsed().as_nanos() as f64 / (reps * xs.len()) as f64;
        let t = Instant::now();
        for _ in 0..reps {
            for &x in &xs {
                acc = f.add(acc, x);
            }
        }
        let add_ns = t.elapsed().as_nanos() as f64 / (reps * xs.len()) as f64;
        let t = Instant::now();
        for &x in xs.iter().take(64) {
            acc = f.add(acc, f.inv(x).unwrap());
        }
        let inv_ns = t.elapsed().as_nanos() as f64 / 64.0;
        std::hint::black_box(acc);
        println!(
            "{:>10}: mul {mul_ns:8.1} ns  add {add_ns:7.1} ns  inv {inv_ns:10.1} ns",
            f.name()
        );
    }
}

/// `--fast-fq-mul` ([`set_fast_small_k`]): the specialised `k = 2` product must
/// return exactly the generic product for every input, so the flag changes
/// time and nothing else. Covers several `p` at `k = 2` (where the fast path
/// applies), `k = 3` and `p = 3` (where it does not and the generic path must
/// still be taken), and asserts the flag is off by default.
#[test]
fn fast_small_k_product_matches_the_generic_product() {
    use super::fpext::{fast_small_k, set_fast_small_k};
    assert!(!fast_small_k(), "the fast small-k product must default to off");
    let mut rng = StdRng::seed_from_u64(20261215);
    let cases: Vec<(u64, u32)> = vec![
        (5, 2),
        (7, 2),
        (101, 2),
        (163, 2),
        (197, 2),
        (65_537, 2),
        (2_147_483_647, 2), // 2^31 - 1: just under the guard
        (3, 2),             // characteristic 3 keeps its own kernel
        (101, 3),           // k != 2 keeps the generic path
        (5, 4),
    ];
    let mut compared = 0usize;
    for (p, k) in cases {
        let f = ext(p, k);
        let mut pairs = Vec::new();
        for _ in 0..400 {
            pairs.push((f.random(&mut rng), f.random(&mut rng)));
        }
        // Edge inputs as well as random ones.
        pairs.push((Fe::ZERO, f.random(&mut rng)));
        pairs.push((Fe::ONE, f.random(&mut rng)));
        pairs.push((f.random(&mut rng), Fe::ZERO));
        pairs.push((f.random(&mut rng), Fe::ONE));
        set_fast_small_k(false);
        let generic: Vec<Fe> = pairs.iter().map(|&(a, b)| f.mul(a, b)).collect();
        set_fast_small_k(true);
        let fast: Vec<Fe> = pairs.iter().map(|&(a, b)| f.mul(a, b)).collect();
        set_fast_small_k(false);
        for (i, ((a, b), (g, q))) in pairs.iter().zip(generic.iter().zip(fast.iter())).enumerate() {
            assert_eq!(g, q, "p={p} k={k} case {i}: {a:?} * {b:?}");
            compared += 1;
        }
        // The product is still the field's product: a * a^-1 = 1 under the flag.
        set_fast_small_k(true);
        for &(a, _) in pairs.iter().take(50) {
            if !a.is_zero() {
                assert_eq!(f.mul(a, f.inv(a).unwrap()), Fe::ONE, "p={p} k={k} inverse");
            }
        }
        set_fast_small_k(false);
    }
    assert!(compared >= 4000, "{compared} products compared");
    assert!(!fast_small_k(), "the flag must be left off");
}
