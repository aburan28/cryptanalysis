//! Adversarial regression tests for the exact-order certification gap in the
//! high-genus relation lattice (`suite/docs/highgenus/ORDER_CERTIFICATION_AUDIT.md`).
//!
//! Notation. `G` is the group, `P_1..P_m` the factor base, `H = <P_i>`,
//! `phi : Z^m -> H` the evaluation map, `K = ker phi` (`[Z^m : K] = |H|`) and
//! `L <= K` the lattice of the relations that were collected and verified.
//! [`lattice_index`] returns (the gcd of sampled maximal minors of) `[Z^m : L]
//! = |H| * [K : L]`: a multiple of `|H|`, a *candidate*, not `|G|`, and not
//! even `|H|` unless `L = K`, the minors cover the determinantal divisor, and
//! the factor base generates `G`.
//!
//! Every test models the group explicitly (so that the "true order" is known
//! by construction, not by the code under test) and feeds `lattice_index`
//! relations that hold in that group. The expected numbers are worked out by
//! hand in the comments. `[pcc:unverified]`: these tests pin the *gap*, they
//! certify nothing about any Jacobian.

use num_bigint::BigUint;
use num_traits::{ToPrimitive, Zero};
use rand::rngs::StdRng;
use rand::SeedableRng;

use super::cantor::HyperellipticCurve;
use super::fp::Fp;
use super::ic::{
    build_factor_base, index_calculus_dlp_with_seed_relations, lattice_index, IcParams, Relation,
};
use super::poly::Poly;
use super::zeta::l_polynomial;
use super::{HgError, JacobianGroup};

/// The relation `sum coeffs[i].1 * P_{coeffs[i].0} = 0`.
fn rel(coeffs: &[(usize, i64)]) -> Relation {
    Relation {
        coeffs: coeffs.to_vec(),
        alpha: BigUint::zero(),
        beta: BigUint::zero(),
    }
}

fn big(n: u64) -> BigUint {
    BigUint::from(n)
}

/// All `m x m` minors' gcd of an integer matrix with `m = 2` columns,
/// computed by brute force over every pair of rows: the determinantal
/// divisor `d_2`, which equals `[Z^2 : L]` when the rows have rank 2.
fn gcd_of_all_2x2_minors(rows: &[[i64; 2]]) -> i64 {
    fn gcd(a: i64, b: i64) -> i64 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
    let mut g = 0;
    for i in 0..rows.len() {
        for j in i + 1..rows.len() {
            g = gcd(g, rows[i][0] * rows[j][1] - rows[i][1] * rows[j][0]);
        }
    }
    g
}

/// The `//!` lines at the top of `ic.rs`, as one string.
fn ic_module_doc() -> String {
    include_str!("ic.rs")
        .lines()
        .take_while(|l| l.starts_with("//!"))
        .collect::<Vec<_>>()
        .join("\n")
}

/// The `///` lines directly above the first item whose declaration starts
/// with `needle`.
fn doc_above(needle: &str) -> String {
    let lines: Vec<&str> = include_str!("ic.rs").lines().collect();
    let at = lines
        .iter()
        .position(|l| l.starts_with(needle))
        .unwrap_or_else(|| panic!("{needle} not found in ic.rs"));
    let mut doc = Vec::new();
    let mut i = at;
    while i > 0 && (lines[i - 1].starts_with("///") || lines[i - 1].starts_with("#[")) {
        i -= 1;
        if lines[i].starts_with("///") {
            doc.push(lines[i]);
        }
    }
    doc.reverse();
    doc.join("\n")
}

// ── (a) Z/6 with the single relation 12 P = 0 ──────────────────────────────

/// `G = Z/6`, `P = 1` generates, factor base `{P}`, the only collected
/// relation is `12 P = 0` (true in `G`: `12 mod 6 = 0`).
///
/// Hand computation. `phi : Z -> Z/6`, `phi(1) = P`, `K = ker phi = 6Z`, so
/// `[Z : K] = 6 = |G| = |H|`. The collected lattice is `L = 12Z`, and the
/// relation matrix is the `1 x 1` matrix `[12]` whose only maximal minor is
/// `12`; `[Z : L] = 12 = |H| * [K : L] = 6 * 2`. So `lattice_index` must say
/// `12`, a multiple of `|G| = 6`, and not `6`.
#[test]
fn z6_single_relation_12p_gives_index_12_not_the_order_6() {
    // The group model: Z/6, P = 1.
    let order_g = 6u64;
    let p = 1u64;
    let holds = |c: i64| (c.rem_euclid(order_g as i64) as u64 * p) % order_g == 0;
    assert!(holds(12), "12 P = 0 holds in Z/6");
    assert!(holds(6), "6 P = 0 holds in Z/6 (the generator of K)");
    assert!(!holds(3) && !holds(1), "3 P and P are not 0");

    let relations = [rel(&[(0, 12)])];
    // Every minors/seed choice sees the same single minor.
    for minors in [1usize, 3, 12] {
        for seed in [0u64, 1, 5, 0xabcd] {
            let h = lattice_index(&relations, 1, minors, seed).unwrap();
            assert_eq!(h, big(12), "minors {minors} seed {seed}");
            assert_ne!(h, big(order_g), "the index is NOT the group order");
            assert_eq!(&h % order_g, BigUint::zero(), "but it is a multiple of it");
            assert_eq!(&h / order_g, big(2), "[K : L] = [6Z : 12Z] = 2");
        }
    }
    // With the generator of the kernel (6 P = 0) the same function returns the
    // true order: the number reported is only as good as the relation set.
    assert_eq!(lattice_index(&[rel(&[(0, 6)])], 1, 3, 1).unwrap(), big(6));
    // A relation that is a multiple of an earlier one never lowers the index:
    // 12 P = 0 and 24 P = 0 together still give 12 or 24 (gcd of the sampled
    // minors), both multiples of 6 and neither equal to 6.
    let two = [rel(&[(0, 12)]), rel(&[(0, 24)])];
    for seed in 0..16u64 {
        let h = lattice_index(&two, 1, 3, seed).unwrap();
        assert!(h == big(12) || h == big(24), "seed {seed}: {h}");
        assert_ne!(h, big(order_g));
    }
}

/// The documentation calls the number a candidate and a multiple: the module
/// documentation of `ic.rs` (which states the contract of the order mode).
#[test]
fn module_doc_calls_the_lattice_index_a_candidate_multiple() {
    let doc = ic_module_doc();
    assert!(doc.contains("candidate"), "module doc must say candidate:\n{doc}");
    assert!(
        doc.contains("multiple") && doc.contains("not necessarily equal"),
        "module doc must say the index is a multiple, not necessarily equal:\n{doc}"
    );
    assert!(
        doc.contains("ORDER_CERTIFICATION_AUDIT.md"),
        "module doc must point at the audit"
    );
    assert!(doc.contains("[pcc:unverified]"), "must stay [pcc:unverified]");
}

/// The function-level documentation and the return type. The return type of
/// `lattice_index` is a bare `BigUint` and `OrderReport::order` is a bare
/// `BigUint` named `order`; the doc of `lattice_index` is the contract the
/// caller sees. The audit asks that every place that reports the number says
/// "candidate".
#[test]
fn item_docs_of_lattice_index_and_order_report_call_it_a_candidate() {
    let d = doc_above("pub fn lattice_index");
    assert!(
        d.contains("candidate") || d.contains("multiple"),
        "lattice_index doc does not say candidate/multiple:\n{d}"
    );
    let r = doc_above("pub struct OrderReport");
    assert!(
        r.contains("candidate"),
        "OrderReport doc does not say candidate:\n{r}"
    );
}

// ── (b) Z/2 x Z/2 with a one-element factor base ───────────────────────────

/// `G = Z/2 x Z/2`, factor base `{P}` with `P = (1, 0)`. Then `H = <P>` has
/// order 2 although `|G| = 4`.
///
/// Hand computation. `phi : Z -> G`, `1 -> (1,0)`, `K = 2Z`, `[Z : K] = 2 =
/// |H|`. The verified relation `2 P = 0` gives `L = 2Z = K`, the `1 x 1`
/// minor is 2, and `[Z : L] = 2 = |H| != |G| = 4`. Conversely the (true but
/// incomplete) relation `4 P = 0` alone gives `L = 4Z`, index 4, which equals
/// `|G|` for the wrong reason (`|H| = 2`, `[K : L] = 2`).
#[test]
fn klein_four_one_element_factor_base_reports_the_subgroup_order() {
    let in_g = |c: i64, v: (u8, u8)| ((c.rem_euclid(2) as u8 * v.0) % 2, (c.rem_euclid(2) as u8 * v.1) % 2);
    let p = (1u8, 0u8);
    assert_eq!(in_g(2, p), (0, 0), "2 P = 0");
    assert_ne!(in_g(1, p), (0, 0), "P != 0");
    let order_g = 4u64;

    let h = lattice_index(&[rel(&[(0, 2)])], 1, 3, 1).unwrap();
    assert_eq!(h, big(2), "|<P>| = 2");
    assert_ne!(h, big(order_g), "the index is the subgroup order, not |G| = 4");

    // The incomplete relation set that happens to hit |G|.
    let h4 = lattice_index(&[rel(&[(0, 4)])], 1, 3, 1).unwrap();
    assert_eq!(h4, big(4));
    assert_eq!(h4, big(order_g), "coincides with |G| ...");
    assert_ne!(h4, big(2), "... while |H| is 2: right number, wrong reason");

    // A factor base that generates G: {P, Q}, Q = (0,1), relations 2P = 0,
    // 2Q = 0: matrix diag(2, 2), single maximal minor 4 = |G|.
    let full = [rel(&[(0, 2)]), rel(&[(1, 2)])];
    for seed in 0..4u64 {
        assert_eq!(lattice_index(&full, 2, 3, seed).unwrap(), big(4));
    }
    // A redundant factor base {P, Q, R = P + Q}: rows (2,0,0), (0,2,0),
    // (0,0,2), (1,1,-1). Maximal minors (hand): rows {1,2,3} = 8,
    // {1,2,4} = -4, {1,3,4} = -4, {2,3,4} = 4, gcd = 4 = |G| = [Z^3 : K].
    // A single sampled minor can be 8 (a multiple of the order); with 12
    // samples (each sample misses {1,2,3} with probability 3/4) it is 4.
    let tri = [
        rel(&[(0, 2)]),
        rel(&[(1, 2)]),
        rel(&[(2, 2)]),
        rel(&[(0, 1), (1, 1), (2, -1)]),
    ];
    let mut seen_spurious_8 = false;
    for seed in 0..64u64 {
        let one = lattice_index(&tri, 3, 1, seed).unwrap();
        assert!(one == big(8) || one == big(4), "one minor: {one}");
        seen_spurious_8 |= one == big(8);
        assert_eq!(lattice_index(&tri, 3, 12, seed).unwrap(), big(4), "seed {seed}");
    }
    assert!(seen_spurious_8, "a single sampled minor is sometimes 8 = 2|G|");
}

// ── (c) sampled minors gcd vs gcd of all minors ────────────────────────────

/// Relation rows (two columns) all in `{(a, b) : a = b mod 2}` and spanning
/// it: `E_1..E_6` even rows and `S = (1, 1)`.
///
/// Hand computation. `E_i = 2 e_i` with `e = (1,0), (0,1), (2,1), (1,2),
/// (3,0), (0,3)`, `S = (1,1)`. For two even rows the minor is
/// `4 det(e_i, e_j)`, a multiple of 4 (e.g. `E_1, E_2`: `4`; `E_1, E_3`: `4`;
/// `E_3, E_4`: `4 (4 - 1) = 12`; `E_1, E_5` and `E_2, E_6` are parallel: 0).
/// With `S`: `det(E_i, S) = 2 (a_i - b_i)` for `e_i = (a_i, b_i)`:
/// `E_1: 2, E_2: -2, E_3: 2, E_4: -2, E_5: 6, E_6: -6`. Hence the gcd of all
/// maximal minors is `gcd(4, ..., 2, ...) = 2`, which is `[Z^2 : L]`:
/// `L = {(a, b) : a = b mod 2}` (since `(a, b) = b S + ((a - b)/2) E_1`), a
/// sublattice of index 2. But a sample whose rows avoid `S` only ever sees
/// multiples of 4: its gcd is a *spurious* multiple of 4, twice the true index.
const MINOR_ROWS: [[i64; 2]; 7] = [
    [2, 0],
    [0, 2],
    [4, 2],
    [2, 4],
    [6, 0],
    [0, 6],
    [1, 1],
];

fn minor_relations() -> Vec<Relation> {
    MINOR_ROWS
        .iter()
        .map(|r| rel(&[(0, r[0]), (1, r[1])]))
        .collect()
}

#[test]
fn sampled_minors_gcd_can_have_a_spurious_factor_that_all_minors_do_not() {
    // Exhaustive hand-checkable ground truth over all 21 row pairs.
    assert_eq!(gcd_of_all_2x2_minors(&MINOR_ROWS), 2, "gcd of all minors = [Z^2 : L]");
    let even_only: Vec<[i64; 2]> = MINOR_ROWS[..6].to_vec();
    assert_eq!(
        gcd_of_all_2x2_minors(&even_only),
        4,
        "the minors that avoid S have gcd 4 (spurious factor 2)"
    );
    let with_s: Vec<i64> = MINOR_ROWS[..6]
        .iter()
        .map(|r| (r[0] * 1 - r[1] * 1).abs())
        .collect();
    assert_eq!(with_s, vec![2, 2, 2, 2, 6, 6], "|det(E_i, S)| = 2|a_i - b_i|");

    let rels = minor_relations();
    let mut spurious3 = 0;
    let mut spurious12 = 0;
    let mut first_bad: Option<u64> = None;
    for seed in 0..300u64 {
        let h3 = lattice_index(&rels, 2, 3, seed).unwrap();
        let h12 = lattice_index(&rels, 2, 12, seed).unwrap();
        // Never below, always a multiple of the true index 2 (here: 2 or 4,
        // as every sampled minor divides into {2, 4, 6, 12, ..} patterns and
        // contains only the factor-4 family or a factor-2 one).
        for (tag, h) in [("3", &h3), ("12", &h12)] {
            assert_eq!(h % 2u32, BigUint::zero(), "minors {tag} seed {seed}: {h}");
        }
        if h3 != big(2) {
            spurious3 += 1;
            first_bad.get_or_insert(seed);
        }
        if h12 != big(2) {
            spurious12 += 1;
        }
    }
    eprintln!("minors-gcd spurious over 300 seeds: 3 samples {spurious3}, 12 samples {spurious12}");
    let seed = first_bad.expect("some 3-sample gcd must carry the spurious factor");
    // The pinned pair: 3 sampled minors give 4 = 2 * [Z^2 : L], 12 give 2.
    let h3 = lattice_index(&rels, 2, 3, seed).unwrap();
    let h12 = lattice_index(&rels, 2, 12, seed).unwrap();
    assert_eq!(h3, big(4), "seed {seed}: 3 minors: spurious gcd 4");
    assert_eq!(h12, big(2), "seed {seed}: 12 minors: gcd = index = 2");
    assert!(spurious3 > 0, "3 sampled minors are sometimes wrong ...");
    assert!(
        spurious12 < spurious3,
        "... and 12 are wrong less often ({spurious12} vs {spurious3}) but nothing proves 0"
    );
    // One sample is the weakest: it is the gcd of a single minor, any of the
    // determinants above.
    let mut singles = std::collections::BTreeSet::new();
    for seed in 0..300u64 {
        singles.insert(lattice_index(&rels, 2, 1, seed).unwrap().to_u64().unwrap());
    }
    assert!(singles.contains(&2) && singles.iter().any(|&v| v >= 4), "{singles:?}");
}

// ── Invalid relation: independent group-equality replay ────────────────────

/// A verified relation lies in `K`; an unverified one need not. The one
/// place `ic.rs` replays seed relations in the real group is
/// `index_calculus_dlp_with_seed_relations`: a relation that is false in the
/// Jacobian is rejected there, before it can enter any linear system.
#[test]
fn an_invalid_relation_is_rejected_by_the_group_replay() {
    let k = Fp::new(23).unwrap();
    let c = HyperellipticCurve::new(k, Poly::from_coeffs(vec![1, 1, 2, 3, 0, 1], &k)).unwrap();
    let mut rng = StdRng::seed_from_u64(11);
    let fb = build_factor_base(&c, 1, &mut rng).unwrap();
    assert!(fb.len() >= 3, "toy factor base has {} places", fb.len());
    let d1 = fb.places[0].elem.clone();
    let d2 = fb.places[1].elem.clone();
    let n = big(7); // only needs to be a prime for the entry check
    let params = IcParams {
        extra_relations: 2,
        seed: 3,
        ..Default::default()
    };
    // Sanity for the construction: P_0 is neither 0 nor 2-torsion.
    assert!(!c.is_identity(&d1));
    assert!(!c.is_identity(&c.add(&d1, &d1)));
    let replay = HgError::BadDivisor("seed relation fails group replay");

    // False: P_0 = 0 (alpha = beta = 0).
    let bad = Relation {
        coeffs: vec![(0, 1)],
        alpha: BigUint::zero(),
        beta: BigUint::zero(),
    };
    assert_eq!(
        index_calculus_dlp_with_seed_relations(&c, &fb, &d1, &d2, &n, &[bad], &params).unwrap_err(),
        replay
    );
    // False: -P_0 = 1 * D1 with D1 = P_0 (sign error in one coefficient).
    let sign = Relation {
        coeffs: vec![(0, -1)],
        alpha: big(1),
        beta: BigUint::zero(),
    };
    assert_eq!(
        index_calculus_dlp_with_seed_relations(&c, &fb, &d1, &d2, &n, &[sign], &params)
            .unwrap_err(),
        replay
    );
    // False: one good and one bad row; the whole call is refused.
    let good = Relation {
        coeffs: vec![(0, 1)],
        alpha: big(1),
        beta: BigUint::zero(),
    };
    let bad2 = Relation {
        coeffs: vec![(1, 1)],
        alpha: big(1),
        beta: BigUint::zero(),
    };
    assert_eq!(
        index_calculus_dlp_with_seed_relations(&c, &fb, &d1, &d2, &n, &[good.clone(), bad2], &params)
            .unwrap_err(),
        replay
    );
    // Out-of-range index: refused with its own message.
    let oob = Relation {
        coeffs: vec![(fb.len() + 5, 1)],
        alpha: BigUint::zero(),
        beta: BigUint::zero(),
    };
    assert_eq!(
        index_calculus_dlp_with_seed_relations(&c, &fb, &d1, &d2, &n, &[oob], &params).unwrap_err(),
        HgError::BadDivisor("seed relation factor-base index out of range")
    );
    // A true relation passes the replay (whatever the solver then does with
    // a non-subgroup-order modulus, it is not the replay error).
    if let Err(e) = index_calculus_dlp_with_seed_relations(&c, &fb, &d1, &d2, &n, &[good], &params) {
        assert_ne!(e, replay, "a true relation must pass the replay");
    }
}

// ── Rare torsion: a passing annihilation sample is not a certificate ───────

/// Let `q || N = #Jac(F_p)` (so the `q`-part is `Z/q`) and `h = N / q`.
/// The classes `q R` are all killed by `h`, and so is every `R` whose
/// `q`-component is zero (a fraction `1/q` of the group): a sample drawn from
/// that set passes `h R = 0` although `h` is not even a multiple of the group
/// order, let alone the order. A generic class is not killed.
#[test]
fn annihilation_by_a_proper_cofactor_passes_on_a_rare_subset_only() {
    let k = Fp::new(23).unwrap();
    let mut found = None;
    'search: for seed in 0..200u64 {
        let mut rng = StdRng::seed_from_u64(0xa11 + seed);
        let c = HyperellipticCurve::random(k, 2, &mut rng).unwrap();
        let z = l_polynomial(&k, 2, &c.f, 2, 1_000_000_000).unwrap();
        let n = z.jacobian_order.clone();
        let nn = n.to_u64().unwrap();
        // A prime q with q || N, q >= 5 (so that 1/q is rare and q is odd).
        for q in [5u64, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47] {
            if nn % q == 0 && (nn / q) % q != 0 {
                found = Some((c, n, q));
                break 'search;
            }
        }
    }
    let (c, n, q) = found.expect("a Jacobian with a prime q || N");
    let h = &n / q;
    assert_ne!(h, n);
    let mut rng = StdRng::seed_from_u64(77);
    // N annihilates everything (a Lagrange identity, the only sound test).
    for _ in 0..6 {
        let r = c.random_element(2, &mut rng);
        assert!(c.is_identity(&c.scalar_mul(&n, &r)));
    }
    // The rare subset: q R, always killed by h = N / q.
    for _ in 0..6 {
        let r = c.random_element(2, &mut rng);
        let qr = c.scalar_mul(&big(q), &r);
        assert!(c.is_identity(&c.scalar_mul(&h, &qr)), "h kills q R");
    }
    // A generic class (nonzero q-component) is not killed by h: the exponent
    // of the group is not a divisor of h, so h is not a universal annihilator.
    let mut survivors = 0;
    for _ in 0..40 {
        let r = c.random_element(2, &mut rng);
        if !c.is_identity(&c.scalar_mul(&h, &r)) {
            survivors += 1;
        }
    }
    assert!(survivors > 0, "some class has a nonzero q-component (q = {q}, N = {n})");
}
