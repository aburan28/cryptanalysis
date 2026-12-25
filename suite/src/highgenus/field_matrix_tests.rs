//! Field-size matrix: one test over every field size the module claims, from
//! `F_3` to a 255-bit prime, binary fields up to `F_{2^127}` and odd
//! extensions up to `F_{(2^61-1)^2}`.
//!
//! For each field the matrix runs
//!
//! 1. field axioms through the [`Fp`] API (spot checks),
//! 2. a genus-5 hyperelliptic Jacobian (`y^2 = f`, `deg f = 11`, odd `q`;
//!    `y^2 + h y = f` with `h != 0` over `F_{2^k}`): associativity on three
//!    random classes, `d + (-d) = 0`, `2d = d + d = [2]d`,
//! 3. the same model with `h = 0` (`y^2 = f`), which is *refused* in
//!    characteristic 2,
//! 4. a genus-5 trigonal superelliptic Jacobian `y^3 = f1 f2^2` (`p != 3`),
//!    same group checks, *refused* in characteristic 3,
//! 5. `y^m = F` with `m = p` (only for the fields with `p <= 7`), which is
//!    *refused* by the `p | m` check in every field it applies to.
//!
//! The table is printed to stderr as markdown (`--nocapture`) and returned.
//! A refusal is recorded with its exact [`HgError`]; the test asserts the
//! error text for every cell that must be refused and asserts that no other
//! cell is. A failed group axiom is a panic, never a "refused" cell.
//! `[pcc:unverified]`.

use std::time::Instant;

use num_bigint::BigUint;
use num_traits::One;
use rand::rngs::StdRng;
use rand::SeedableRng;
use rayon::prelude::*;

use super::cantor::HyperellipticCurve;
use super::fp::{is_probable_prime, Fe, Fp};
use super::kummer::SuperellipticCurve;
use super::poly::Poly;
use super::{HgError, JacobianGroup};

const GENUS: u32 = 5;

/// One row of the matrix.
#[derive(Clone, Debug)]
pub(crate) struct MatrixRow {
    pub field: String,
    /// The characteristic, `u64::MAX` when it does not fit.
    pub p: u64,
    /// `ceil(log2 q)`.
    pub bits: u32,
    /// Field axioms spot checks (panics on failure, so always `Ok`).
    pub field_axioms: Result<(), HgError>,
    /// `y^2 (+ h y) = f`, genus 5, `h` random (nonzero in characteristic 2).
    pub hyper: Result<(), HgError>,
    /// `y^2 = f`, `h = 0`, genus 5.
    pub hyper_h0: Result<(), HgError>,
    /// `y^3 = f1 f2^2`, genus 5.
    pub trigonal: Result<(), HgError>,
    /// `y^p = F`; `None` when `p` does not fit a small `m` (`p > 7`).
    pub p_divides_m: Option<Result<(), HgError>>,
    pub millis: u128,
    /// Milliseconds spent in `[hyper, hyper_h0, trigonal]`.
    pub cell_millis: [u128; 3],
}

fn prime(bits: u32, sub: u64) -> BigUint {
    (BigUint::one() << bits) - sub
}

/// `(label, p, k)`: every field of the matrix.
fn field_list() -> Vec<(BigUint, u32)> {
    let mut v: Vec<(BigUint, u32)> = vec![
        (BigUint::from(3u32), 1),
        (BigUint::from(5u32), 1),
        (BigUint::from(7u32), 1),
        (prime(31, 1), 1),  // 2^31 - 1
        (prime(61, 1), 1),  // 2^61 - 1
        (prime(64, 59), 1), // 2^64 - 59, the largest 64-bit prime
        (prime(127, 1), 1), // 2^127 - 1
        (prime(255, 19), 1), // 2^255 - 19
    ];
    for k in [3u32, 8, 31, 64, 127] {
        v.push((BigUint::from(2u32), k));
    }
    v.push((BigUint::from(3u32), 4));
    v.push((BigUint::from(5u32), 3));
    v.push((BigUint::from(7u32), 2));
    v.push((prime(61, 1), 2));
    v
}

/// The field axioms on `n` random triples, through the `Fp` API.
fn field_axioms(f: &Fp, rng: &mut StdRng, n: usize) {
    let name = f.name();
    assert!(is_probable_prime(&f.p_big()), "{name}: characteristic is prime");
    assert_eq!(f.q_big(), f.p_big().pow(f.degree()), "{name}: q = p^k");
    assert!(f.is_canonical(Fe::ZERO) && f.is_canonical(Fe::ONE));
    assert_eq!(f.add(Fe::ONE, f.neg(Fe::ONE)), Fe::ZERO, "{name}: 1 - 1");
    for _ in 0..n {
        let (a, b, c) = (f.random(rng), f.random(rng), f.random(rng));
        assert!(f.is_canonical(a), "{name}: canonical");
        // Ring axioms.
        assert_eq!(f.add(a, b), f.add(b, a), "{name}: + commutes");
        assert_eq!(f.mul(a, b), f.mul(b, a), "{name}: * commutes");
        assert_eq!(f.add(f.add(a, b), c), f.add(a, f.add(b, c)), "{name}: + assoc");
        assert_eq!(f.mul(f.mul(a, b), c), f.mul(a, f.mul(b, c)), "{name}: * assoc");
        assert_eq!(
            f.mul(a, f.add(b, c)),
            f.add(f.mul(a, b), f.mul(a, c)),
            "{name}: distributive"
        );
        assert_eq!(f.add(a, Fe::ZERO), a, "{name}: 0");
        assert_eq!(f.mul(a, Fe::ONE), a, "{name}: 1");
        assert_eq!(f.add(a, f.neg(a)), Fe::ZERO, "{name}: -a");
        assert_eq!(f.sub(f.add(a, b), b), a, "{name}: sub");
        assert_eq!(f.sqr(a), f.mul(a, a), "{name}: sqr");
        assert_eq!(f.mul(f.add(a, a), b), f.add(f.mul(a, b), f.mul(a, b)), "{name}: 2ab");
        // Characteristic p: (a + b)^p = a^p + b^p, and a^q = a.
        let p = f.p_big();
        assert_eq!(
            f.pow_big(f.add(a, b), &p),
            f.add(f.pow_big(a, &p), f.pow_big(b, &p)),
            "{name}: Frobenius is additive"
        );
        assert_eq!(f.pow_big(a, &f.q_big()), a, "{name}: a^q = a");
        assert_eq!(f.pth_root(f.pow_big(a, &p)), a, "{name}: p-th root");
        if !a.is_zero() {
            let ai = f.inv(a).expect("nonzero has an inverse");
            assert_eq!(f.mul(a, ai), Fe::ONE, "{name}: inverse");
            assert_eq!(f.div(f.mul(a, b), a), Some(b), "{name}: division");
            assert_eq!(
                f.pow_big(a, &(f.q_big() - 1u32)),
                Fe::ONE,
                "{name}: a^(q-1) = 1"
            );
        } else {
            assert!(f.inv(a).is_none(), "{name}: 0 has no inverse");
        }
        // Every square has a square root that squares back.
        let sq = f.sqr(a);
        assert!(f.is_square(sq), "{name}: a^2 is a square");
        let r = f.sqrt(sq).expect("square root of a square");
        assert_eq!(f.sqr(r), sq, "{name}: sqrt");
    }
    assert!(f.inv(Fe::ZERO).is_none());
    if f.char_two() {
        // Tr(1) = k mod 2.
        assert_eq!(f.trace2(Fe::ONE).is_zero(), f.degree() % 2 == 0, "{name}: Tr(1)");
    } else {
        // Both squares and non-squares occur (exactly half the units are
        // squares; a 64-sample draw misses either with probability 2^-63).
        let (mut sq, mut non) = (false, false);
        for _ in 0..64 {
            let a = f.random_nonzero(rng);
            if f.is_square(a) {
                sq = true;
                assert!(f.sqrt(a).is_some(), "{name}");
            } else {
                non = true;
                assert!(f.sqrt(a).is_none(), "{name}");
            }
        }
        assert!(sq && non, "{name}: squares and non-squares both occur");
    }
}

/// Group axioms on random classes: associativity on three classes, `d +
/// (-d) = 0`, `2d = d + d = [2]d`, `-(-d) = d`, `(a + b) - b = a`.
/// Returns how many sampled classes were non-trivial.
fn group_axioms<G: JacobianGroup>(
    c: &G,
    label: &str,
    triples: usize,
    mut sample: impl FnMut() -> G::Elem,
) -> usize {
    let mut nontrivial = 0;
    for t in 0..triples {
        let (a, b, d) = (sample(), sample(), sample());
        nontrivial += [&a, &b, &d].iter().filter(|x| !c.is_identity(x)).count();
        let ab = c.add(&a, &b);
        assert_eq!(c.add(&ab, &d), c.add(&a, &c.add(&b, &d)), "{label}: assoc #{t}");
        assert_eq!(ab, c.add(&b, &a), "{label}: commutative #{t}");
        assert_eq!(c.add(&a, &c.identity()), a, "{label}: identity #{t}");
        let na = c.neg(&a);
        assert!(c.is_identity(&c.add(&a, &na)), "{label}: a + (-a) #{t}");
        assert_eq!(c.neg(&na), a, "{label}: -(-a) #{t}");
        let two = c.add(&a, &a);
        assert_eq!(c.double(&a), two, "{label}: 2a = a + a #{t}");
        assert_eq!(c.scalar_mul(&BigUint::from(2u32), &a), two, "{label}: [2]a #{t}");
        assert_eq!(c.add(&ab, &c.neg(&b)), a, "{label}: (a+b)-b #{t}");
    }
    nontrivial
}

/// Largest place degree sampled: small fields have few low-degree places.
fn place_degree(f: &Fp) -> usize {
    match f.q_u64() {
        Some(q) if q <= 16 => 3,
        _ => 2,
    }
}

fn hyper_cell(f: Fp, h_zero: bool, rng: &mut StdRng) -> Result<(), HgError> {
    let label = format!("{} hyperelliptic{}", f.name(), if h_zero { " h=0" } else { "" });
    let c = if h_zero {
        let f11 = Poly::random_squarefree_monic(2 * GENUS as usize + 1, &f, rng);
        HyperellipticCurve::new(f, f11)?
    } else {
        HyperellipticCurve::random(f, GENUS, rng)?
    };
    assert_eq!(c.genus, GENUS, "{label}");
    assert_eq!(c.f.degree(), Some(11), "{label}");
    if h_zero {
        assert!(c.h.is_zero(), "{label}");
    }
    if f.char_two() {
        assert!(!c.h.is_zero(), "{label}: h != 0 in characteristic 2");
    }
    let md = place_degree(&f);
    let mut srng = StdRng::seed_from_u64(rng_seed(&f) ^ 0x7e);
    let nt = group_axioms(&c, &label, 3, || {
        let d = c.random_element(md, &mut srng);
        c.validate(&d).expect("sample is a valid reduced divisor");
        d
    });
    assert!(nt > 0, "{label}: every sampled class was trivial");
    Ok(())
}

fn trigonal_cell(f: Fp, rng: &mut StdRng) -> Result<(), HgError> {
    let label = format!("{} trigonal", f.name());
    let c = SuperellipticCurve::random_trigonal(f, GENUS, rng)?;
    assert_eq!(c.genus, GENUS, "{label}");
    assert_eq!(c.m, 3);
    let md = place_degree(&f);
    let mut srng = StdRng::seed_from_u64(rng_seed(&f) ^ 0x3e);
    let nt = group_axioms(&c, &label, 3, || {
        let d = c.random_element(md, &mut srng);
        assert!(c.is_canonical(&d), "{label}: sample not canonical");
        d
    });
    assert!(nt > 0, "{label}: every sampled class was trivial");
    Ok(())
}

/// `y^p = F` for `p` small enough to be an `m`: the `p | m` refusal.
fn p_divides_m_cell(f: Fp, rng: &mut StdRng) -> Option<Result<(), HgError>> {
    let p = f.p_u64()?;
    if p > 7 {
        return None;
    }
    // F of degree prime to p (and squarefree/monic), so the only reason
    // for refusal is p | m.
    let d = if p == 2 { 5 } else { 4 };
    let big_f = Poly::random_squarefree_monic(d, &f, rng);
    Some(SuperellipticCurve::new(f, p as u32, vec![(big_f, 1)]).map(|_| ()))
}

fn rng_seed(f: &Fp) -> u64 {
    let b = f.q_big();
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for d in b.to_u64_digits() {
        h = (h ^ d).wrapping_mul(0x1000_0000_01b3);
    }
    h ^ (f.degree() as u64) << 56
}

fn run_row(p: &BigUint, k: u32) -> MatrixRow {
    let t = Instant::now();
    let f = Fp::new_ext(p, k).unwrap_or_else(|e| panic!("field {p}^{k}: {e}"));
    let mut rng = StdRng::seed_from_u64(rng_seed(&f));
    field_axioms(&f, &mut rng, 12);
    let t1 = Instant::now();
    let hyper = hyper_cell(f, false, &mut rng);
    let m1 = t1.elapsed().as_millis();
    let hyper_h0 = hyper_cell(f, true, &mut rng);
    let m2 = t1.elapsed().as_millis() - m1;
    let trigonal = trigonal_cell(f, &mut rng);
    let m3 = t1.elapsed().as_millis() - m1 - m2;
    let p_divides_m = p_divides_m_cell(f, &mut rng);
    MatrixRow {
        field: f.name(),
        p: f.p_u64().unwrap_or(u64::MAX),
        bits: f.q_big().bits() as u32,
        field_axioms: Ok(()),
        hyper,
        hyper_h0,
        trigonal,
        p_divides_m,
        millis: t.elapsed().as_millis(),
        cell_millis: [m1, m2, m3],
    }
}

fn cell(r: &Result<(), HgError>) -> String {
    match r {
        Ok(()) => "ok".to_string(),
        Err(e) => format!("refused: {e}"),
    }
}

/// Run the whole matrix (rows in parallel) and print it as markdown.
pub(crate) fn field_matrix() -> Vec<MatrixRow> {
    let list = field_list();
    let rows: Vec<MatrixRow> = list.par_iter().map(|(p, k)| run_row(p, *k)).collect();
    let mut out = String::new();
    out.push_str(
        "\n| field | bits | field axioms | hyperelliptic g5 (h random) | y^2=f (h=0) | trigonal y^3=f1 f2^2 g5 | y^p=F (p<=7) | ms (hyper/h0/trig) |\n",
    );
    out.push_str("|:--|--:|:--|:--|:--|:--|:--|--:|\n");
    for r in &rows {
        let pm = match &r.p_divides_m {
            Some(x) => cell(x),
            None => "n/a (p > 7)".to_string(),
        };
        out.push_str(&format!(
            "| {} | {} | {} | {} | {} | {} | {} | {} ({}/{}/{}) |\n",
            r.field,
            r.bits,
            cell(&r.field_axioms),
            cell(&r.hyper),
            cell(&r.hyper_h0),
            cell(&r.trigonal),
            pm,
            r.millis,
            r.cell_millis[0],
            r.cell_millis[1],
            r.cell_millis[2]
        ));
    }
    eprintln!("{out}");
    rows
}

#[test]
fn field_size_matrix_group_axioms_and_exact_refusals() {
    let rows = field_matrix();
    assert_eq!(rows.len(), field_list().len());

    let h0_char2 = HgError::BadCurve("characteristic 2 needs y^2 + h(x) y = f(x) with h nonzero");
    let tri_char3 = HgError::BadCurve("y³ = F is inseparable in characteristic 3");
    let p_div_m = HgError::BadCurve("p must not divide m");

    let mut refused = 0usize;
    let mut passed = 0usize;
    for r in &rows {
        let p = r.p;
        let char2 = p == 2;
        let char3 = p == 3;
        assert_eq!(r.field_axioms, Ok(()), "{}", r.field);
        // Genus-5 hyperelliptic with a random h: constructible everywhere.
        assert_eq!(r.hyper, Ok(()), "{}: hyperelliptic", r.field);
        // y^2 = f with h = 0: refused in characteristic 2, exactly.
        if char2 {
            assert_eq!(r.hyper_h0, Err(h0_char2.clone()), "{}: h = 0", r.field);
        } else {
            assert_eq!(r.hyper_h0, Ok(()), "{}: y^2 = f", r.field);
        }
        // Trigonal: refused in characteristic 3, exactly.
        if char3 {
            assert_eq!(r.trigonal, Err(tri_char3.clone()), "{}: trigonal", r.field);
        } else {
            assert_eq!(r.trigonal, Ok(()), "{}: trigonal", r.field);
        }
        // y^p = F: refused by `p | m` in every field with p <= 7, n/a above.
        match (&r.p_divides_m, p) {
            (Some(x), 2 | 3 | 5 | 7) => {
                assert_eq!(*x, Err(p_div_m.clone()), "{}: p | m", r.field)
            }
            (None, p) => assert!(p > 7, "{}: p | m cell missing", r.field),
            (Some(x), _) => panic!("{}: unexpected p | m cell {x:?}", r.field),
        }
        for c in [&r.hyper, &r.hyper_h0, &r.trigonal] {
            if c.is_ok() {
                passed += 1;
            } else {
                refused += 1;
            }
        }
        refused += r.p_divides_m.iter().filter(|x| x.is_err()).count();
    }
    // 17 fields x 3 group cells: refusals are the h = 0 cells of the 5 binary
    // fields, the trigonal cells over F_3 and F_{3^4}, and the p | m cells of
    // the 3 tiny primes (3, 5, 7), the 5 binary fields, F_{3^4}, F_{5^3} and
    // F_{7^2}.
    eprintln!("matrix: {passed} group cells passed, {refused} refused (asserted exact)");
    assert!(passed > 0 && refused > 0);
    // Every binary field was in the matrix, up to 2^127.
    for k in [3, 8, 31, 64, 127] {
        assert!(rows.iter().any(|r| r.field == format!("F_2^{k}")), "F_2^{k}");
    }
    assert!(rows.iter().any(|r| r.bits == 255), "a 255-bit prime is in the matrix");
}
