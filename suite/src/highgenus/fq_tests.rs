//! Known-answer tests for the extension fields: the [`Fp`] API over
//! `F_{2^k}` and odd `F_{p^k}`, polynomial factoring over `F_q`, the Cantor
//! engine for `y² + h(x) y = f(x)` in characteristic 2 and over odd
//! extensions, the ideal engine over `F_{2^k}`, point counts against brute
//! force, and the lift of an L-polynomial from `F_p` to `F_{p^n}` against a
//! direct count.

use num_bigint::BigUint;
use num_traits::ToPrimitive;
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

// ── G5: superelliptic Jacobians over odd extension fields ──────────────────
//
// The `SuperellipticCurve` (ideal) engine was only exercised over `F_p` and
// over `F_{2^k}` (`picard_curves_over_binary_fields`). These tests run it over
// `F_{5^2}`, `F_{7^2}`, `F_{5^3}` and `F_{11^2}`, `F_{23^2}`: group axioms on
// random classes, exact place counts against the zeta-function point counts,
// and, for the supersingular `y^3 = x^4 + a`, the closed-form order lifted to
// `F_{p^2}`.

/// The shapes the group-axiom tests cover: `(label, curve)` for a field.
fn superelliptic_shapes(f: Fp, rng: &mut StdRng) -> Vec<(String, SuperellipticCurve)> {
    let mut out = Vec::new();
    // y^3 = f1 f2^2 (`random_trigonal`), genera 2, 3 (d2 = 1) and 4 (d2 = 2).
    for g in [2u32, 3, 4] {
        let c = SuperellipticCurve::random_trigonal(f, g, rng).unwrap();
        assert_eq!(c.genus, g);
        out.push((format!("{} y^3=f1*f2^2 g{g}", f.name()), c));
    }
    // Picard y^3 = f4 (genus 3) and y^4 = f3 (genus 3).
    let c = SuperellipticCurve::random_superelliptic(f, 3, 4, rng).unwrap();
    assert_eq!(c.genus, 3);
    out.push((format!("{} y^3=f4 (Picard)", f.name()), c));
    let c = SuperellipticCurve::random_superelliptic(f, 4, 3, rng).unwrap();
    assert_eq!(c.genus, 3);
    out.push((format!("{} y^4=f3", f.name()), c));
    out
}

/// Group axioms of a Jacobian on `n` random class triples.
fn check_group_axioms<G: JacobianGroup>(
    c: &G,
    label: &str,
    n: usize,
    mut sample: impl FnMut() -> G::Elem,
) {
    for t in 0..n {
        let (a, b, d) = (sample(), sample(), sample());
        // Associativity and commutativity.
        let ab = c.add(&a, &b);
        assert_eq!(c.add(&ab, &d), c.add(&a, &c.add(&b, &d)), "assoc {label} #{t}");
        assert_eq!(ab, c.add(&b, &a), "commutative {label} #{t}");
        // Identity and inverse.
        assert_eq!(c.add(&a, &c.identity()), a, "identity {label} #{t}");
        let na = c.neg(&a);
        assert!(c.is_identity(&c.add(&a, &na)), "a + (-a) {label} #{t}");
        assert_eq!(c.neg(&na), a, "-(-a) {label} #{t}");
        // 2a = a + a = [2]a and 3a = a + 2a = [3]a.
        let two = c.add(&a, &a);
        assert_eq!(c.double(&a), two, "double {label} #{t}");
        assert_eq!(c.scalar_mul(&BigUint::from(2u32), &a), two, "[2] {label} #{t}");
        assert_eq!(
            c.scalar_mul(&BigUint::from(3u32), &a),
            c.add(&a, &two),
            "[3] {label} #{t}"
        );
        // (a + b) - b = a.
        assert_eq!(c.add(&ab, &c.neg(&b)), a, "(a+b)-b {label} #{t}");
    }
}

#[test]
fn odd_extension_superelliptic_group_axioms() {
    let mut rng = StdRng::seed_from_u64(0x65_01);
    for (p, k) in [(5u64, 2u32), (7, 2), (5, 3)] {
        let f = ext(p, k);
        assert!(f.is_odd() && f.degree() == k && !f.is_prime_field());
        for (label, c) in superelliptic_shapes(f, &mut rng) {
            // Random classes built from places of degree one and two.
            let mut srng = StdRng::seed_from_u64(0x65_02 ^ p ^ ((k as u64) << 8));
            check_group_axioms(&c, &label, 3, || c.random_element(2, &mut srng));
            // Class equality after double reduction: `R` is an involution on
            // canonical representatives (negation), and `canonical` is
            // idempotent; every sample is canonical.
            for _ in 0..3 {
                let a = c.random_element(2, &mut srng);
                assert!(c.is_canonical(&a), "{label}: sample not canonical");
                assert_eq!(c.canonical(&a), a, "{label}: canonical not idempotent");
                assert_eq!(
                    c.reduce_once(&c.reduce_once(&a)),
                    a,
                    "{label}: R(R(a)) != a"
                );
                assert_eq!(c.neg_class(&c.neg_class(&a)), a, "{label}: neg neg");
                assert!(c.is_canonical(&c.neg_class(&a)), "{label}: -a not canonical");
            }
        }
    }
}

/// `#C(F_q)` as a count of places of degree one: the place at infinity plus,
/// over every `x = a`, the residue-degree-one primes `places_above(x - a)`.
fn degree_one_places(c: &SuperellipticCurve, rng: &mut StdRng) -> u64 {
    let f = c.field;
    let q = f.q_u64().unwrap();
    let mut n = 1u64;
    for i in 0..q {
        let a = f.element(i);
        let pi = Poly::from_fe(vec![f.neg(a), Fe::ONE], &f);
        n += c.places_above(&pi, rng).len() as u64;
    }
    n
}

/// Number of places of degree two above the degree-two primes `π` of `F_q[x]`
/// (residue degree one). For `m = 3` and `q ≡ 1 (mod 3)` the cubic `t^3 = c`
/// has residue type 1+1+1 or 3, never 2, so these are all the degree-two
/// places and `B_2 = (N_2 − N_1)/2`.
fn degree_two_places_above_quadratics(c: &SuperellipticCurve, rng: &mut StdRng) -> u64 {
    Poly::all_monic_irreducibles(2, &c.field)
        .iter()
        .map(|pi| c.places_above(pi, rng).len() as u64)
        .sum()
}

#[test]
fn odd_extension_trigonal_place_counts_match_zeta() {
    use super::zeta::points_over;
    let mut rng = StdRng::seed_from_u64(0x65_03);
    for (p, k) in [(5u64, 2u32), (7, 2)] {
        let f = ext(p, k);
        let q = f.q_u64().unwrap();
        assert_eq!(q % 3, 1, "the degree-two count below needs q = 1 mod 3");
        let mut shapes: Vec<(String, SuperellipticCurve)> = Vec::new();
        for g in [2u32, 3] {
            shapes.push((
                format!("{} y^3=f1*f2^2 g{g}", f.name()),
                SuperellipticCurve::random_trigonal(f, g, &mut rng).unwrap(),
            ));
        }
        shapes.push((
            format!("{} Picard", f.name()),
            SuperellipticCurve::random_superelliptic(f, 3, 4, &mut rng).unwrap(),
        ));
        for (label, c) in shapes {
            let z = l_polynomial(&f, 3, &c.big_f, c.genus, 4_000_000_000).unwrap();
            // Degree one: places = points of the smooth model = N_1.
            let b1 = degree_one_places(&c, &mut rng);
            assert_eq!(BigUint::from(b1), z.point_counts[0], "{label}: N_1");
            // Degree two: N_2 = N_1 + 2 B_2 where N_2 is counted over F_{q^2}.
            let n2 = points_over(&f, 3, &c.big_f, None, 2);
            let b2 = degree_two_places_above_quadratics(&c, &mut rng);
            assert_eq!(n2, b1 + 2 * b2, "{label}: N_2 = N_1 + 2 B_2");
            // The L-polynomial built from N_1.. reproduces N_2 when g >= 2.
            if c.genus >= 2 {
                assert_eq!(BigUint::from(n2), z.point_counts[1], "{label}: zeta N_2");
            }
            // Exact order: h R = 0 for random classes, and the order lies in
            // the Hasse–Weil interval.
            let h = z.jacobian_order.clone();
            for _ in 0..4 {
                let r = c.random_element(2, &mut rng);
                assert!(c.is_identity(&c.scalar_mul(&h, &r)), "{label}: h R != 0");
            }
            let s = (q as f64).sqrt();
            let hf = h.to_string().parse::<f64>().unwrap();
            let g2 = 2.0 * c.genus as f64;
            assert!(hf >= (s - 1.0).powf(g2) && hf <= (s + 1.0).powf(g2), "{label}: Hasse-Weil");
        }
    }
}

/// `y^3 = x^4 + a` over `F_{p^k}` with `a` in the prime field.
fn picard_x4_plus_a(f: Fp, a: u64) -> SuperellipticCurve {
    let big_f = Poly::from_coeffs(vec![a, 0, 0, 0, 1], &f);
    SuperellipticCurve::from_squarefree(f, 3, big_f).unwrap()
}

#[test]
fn supersingular_picard_order_over_prime_and_quadratic_extension() {
    use super::supersingular::quartic_order;
    let mut rng = StdRng::seed_from_u64(0x65_04);
    for (p, a, direct) in [(11u64, 1u64, true), (23, 5, false)] {
        assert_eq!(p % 12, 11);
        let n = BigUint::from(p) + 1u32;
        // Over F_p: #Jac = (p + 1)^3 = quartic_order(p) = L(1), L = (1 + p T^2)^3.
        let fp = Fp::new(p).unwrap();
        let c1 = picard_x4_plus_a(fp, a);
        assert_eq!(c1.genus, 3);
        let z1 = l_polynomial(&fp, 3, &c1.big_f, 3, 2_000_000_000).unwrap();
        assert_eq!(z1.jacobian_order, n.pow(3), "p {p}: #Jac(F_p)");
        assert_eq!(quartic_order(&BigUint::from(p)).unwrap(), n.pow(3));
        assert_eq!(z1.point_counts[0], n, "p {p}: N_1 = p + 1");
        assert_eq!(BigUint::from(degree_one_places(&c1, &mut rng)), n);
        for _ in 0..4 {
            let r = c1.random_element(3, &mut rng);
            assert!(c1.is_identity(&c1.scalar_mul(&n.pow(3), &r)), "p {p}: order over F_p");
            // Frobenius satisfies pi^2 = -p, so the group is killed by p + 1.
            assert!(c1.is_identity(&c1.scalar_mul(&n, &r)), "p {p}: (p+1) R = 0 over F_p");
        }
        // Over F_{p^2}: reciprocal roots alpha -> alpha^2 = -p (all six), so
        // L_2(T) = (1 + p T)^6 and #Jac = (p + 1)^6 = (Z/(p+1))^6.
        let lifted = lift_l_poly(&z1.l_poly, 2);
        let sum: num_bigint::BigInt = lifted.iter().sum();
        let order2 = sum.to_biguint().unwrap();
        assert_eq!(order2, n.pow(6), "p {p}: lifted #Jac(F_p^2)");
        let f2 = ext(p, 2);
        let c2 = picard_x4_plus_a(f2, a);
        if direct {
            // Direct count over F_{p^2} agrees with the lift (q^3 = 1.7M).
            let z2 = l_polynomial(&f2, 3, &c2.big_f, 3, 4_000_000_000).unwrap();
            assert_eq!(z2.l_poly, lifted, "p {p}: lifted L-polynomial = direct");
            assert_eq!(z2.jacobian_order, order2);
        }
        // N_1(F_{p^2}) = p^2 + 1 + 6p, counted as places of degree one.
        let want = BigUint::from(p * p + 6 * p + 1);
        assert_eq!(BigUint::from(degree_one_places(&c2, &mut rng)), want, "p {p}: N_1(F_p^2)");
        for _ in 0..4 {
            let r = c2.random_element(3, &mut rng);
            assert!(c2.is_identity(&c2.scalar_mul(&order2, &r)), "p {p}: h R = 0 over F_p^2");
            assert!(c2.is_identity(&c2.scalar_mul(&n, &r)), "p {p}: (p+1) R = 0 over F_p^2");
        }
        // The exponent is exactly p + 1, not smaller: for every prime q
        // dividing p + 1 some class is not killed by (p + 1) / q, so no
        // proper divisor of p + 1 annihilates the group.
        let n64 = n.to_u64().unwrap();
        let mut rest = n64;
        let mut primes = Vec::new();
        let mut q = 2u64;
        while q * q <= rest {
            if rest % q == 0 {
                primes.push(q);
                while rest % q == 0 {
                    rest /= q;
                }
            }
            q += 1;
        }
        if rest > 1 {
            primes.push(rest);
        }
        for q in primes {
            let cof = &n / q;
            let mut seen_survivor = false;
            for _ in 0..60 {
                let r = c2.random_element(3, &mut rng);
                if !c2.is_identity(&c2.scalar_mul(&cof, &r)) {
                    seen_survivor = true;
                    break;
                }
            }
            assert!(
                seen_survivor,
                "p {p}: exponent of Jac(F_p^2) is exactly p + 1; (p+1)/{q} kills every sampled class"
            );
        }
    }
}
