//! Scaled end-to-end analytic binary-field elliptic-net L[1/2] control tests.
//!
//! Covers:
//! 1. Coordinate-only end-to-end order and discrete-log recovery via `PrefixOracle`
//!    on non-trivial binary Koblitz curves over `F_{2^7}`:
//!    - `E_1(F_{2^7}): y^2 + xy = x^3 + x^2 + 1` (`#E = 142 = 2 * 71`, prime `r = 71`)
//!    - `E_0(F_{2^7}): y^2 + xy = x^3 + 1` (`#E = 116 = 4 * 29`, prime `r = 29`)
//!    with multiple non-trivial targets `Q = [k]G` and out-of-subgroup absent controls.
//!
//! The Section 6 + Section 7 bridge wiring (`ecc2k130_l12_scalar_crt` CRT box
//! lift to `ecc2k130_l12_scalarbox::scalar_box_sum_mod_ell_section7`) is
//! covered by the `ecc2k130_l12_scalar_crt` and `ecc2k130_l12_scalarbox`
//! test suites, which anchor the Section 7 checked path against the CRT
//! Fourier reference and the direct signed `F_{2^m}` box evaluation.

use std::collections::HashMap;

use num_bigint::{BigInt, BigUint, Sign};
use num_rational::BigRational;
use num_traits::{One, ToPrimitive, Zero};

use crate::binary_ecc::curve::{point_add, point_neg, scalar_mul, BinaryCurve, BinaryPoint};
use crate::binary_ecc::f2m::{F2mElement, IrreduciblePoly};
use crate::cryptanalysis::ecc2k130_l12::{Ecc2k130Net2, F2Ctx};
use crate::cryptanalysis::ecc2k130_l12_prefix::{
    search_log_from_prefix_distinguished, search_order_from_prefix, LogPrefixOutcome, PrefixOracle,
    PrefixShift,
};
use crate::cryptanalysis::ecc2k130_l12_section7_bridge::{
    evaluate_phase_box_section7, Section7BoxConfig,
};

/// Check whether an affine or infinity point lies on `y^2 + xy = x^3 + a x^2 + b`.
pub fn is_on_binary_curve(curve: &BinaryCurve, pt: &BinaryPoint) -> bool {
    match pt {
        BinaryPoint::Infinity => true,
        BinaryPoint::Affine { x, y } => {
            let ctx = F2Ctx {
                irr: &curve.irreducible,
                m: curve.m,
            };
            let lhs = ctx.add(&ctx.square(y), &ctx.mul(x, y));
            let x2 = ctx.square(x);
            let x3 = ctx.mul(&x2, x);
            let ax2 = ctx.mul(&curve.a, &x2);
            let rhs = ctx.add(&ctx.add(&x3, &ax2), &curve.b);
            lhs == rhs
        }
    }
}

/// Rank-1 prefix oracle using only `(curve, g)` coordinates to recover `ord(G)`.
struct Rank1OrderPrefix<'a> {
    net: Ecc2k130Net2<'a>,
}

impl<'a> Rank1OrderPrefix<'a> {
    fn new(curve: &'a BinaryCurve, g: BinaryPoint, aux_q: BinaryPoint) -> Self {
        Self {
            net: Ecc2k130Net2::new(curve, g, aux_q),
        }
    }
}

impl<'a> PrefixOracle for Rank1OrderPrefix<'a> {
    type Weight = F2mElement;

    fn prefix(&mut self, shift: PrefixShift, n: &BigUint) -> F2mElement {
        assert_eq!(shift, PrefixShift::Zero, "Rank1OrderPrefix handles Zero shift only");
        let nu = n.to_u64().expect("scaled curve prefix length fits in u64");
        let mut acc = self.net.ctx.zero();
        for i in 0..nu {
            let idx = BigInt::from(i);
            if self.net.w(&idx, &BigInt::zero()).is_zero() {
                acc = acc.add(&self.net.ctx.one());
            }
        }
        acc
    }
}

/// Rank-2 elliptic-net `Omega((i, -1))` indicator over an arbitrary Koblitz `BinaryCurve`.
struct BinaryCurveOmega<'a> {
    net: Ecc2k130Net2<'a>,
    annihilator: BigUint,
    l_mod: BigUint,
    memo: HashMap<BigInt, F2mElement>,
}

impl<'a> BinaryCurveOmega<'a> {
    fn new(curve: &'a BinaryCurve, g: BinaryPoint, q: BinaryPoint, annihilator: &BigUint) -> Self {
        let net = Ecc2k130Net2::new(curve, g, q);
        let q_minus_1 = (BigUint::one() << curve.m) - BigUint::one();
        let m2 = annihilator * annihilator;
        let l = (&m2 - BigUint::one()) >> 1u32;
        let l_mod = l % &q_minus_1;
        Self {
            net,
            annihilator: annihilator.clone(),
            l_mod,
            memo: HashMap::new(),
        }
    }

    fn net_value(&mut self, i: &BigInt) -> F2mElement {
        self.net.w(i, &BigInt::from(-1))
    }

    fn omega_search(&mut self, i: &BigInt) -> F2mElement {
        if let Some(v) = self.memo.get(i) {
            return v.clone();
        }
        let ctx = self.net.ctx;
        let one = BigInt::one();
        let wi = self.net_value(i);
        let val = if !wi.is_zero() {
            ctx.zero()
        } else {
            let ip = i + &one;
            let im = i - &one;
            let wp = self.net_value(&ip);
            let wm = self.net_value(&im);
            let xv = ctx.mul(&wp, &wm);
            let c = ctx.pow(&xv, &self.l_mod);
            let m_big = BigInt::from_biguint(Sign::Plus, self.annihilator.clone());
            let mi = &m_big * i;
            let huge_a = mi + BigInt::from(2u8);
            let huge_b = -&m_big;
            let last = self.net.w(&huge_a, &huge_b);
            ctx.mul(&c, &last)
        };
        self.memo.insert(i.clone(), val.clone());
        val
    }
}

struct BinaryOmegaPrefixOracle<'a> {
    omega: BinaryCurveOmega<'a>,
}

impl<'a> PrefixOracle for BinaryOmegaPrefixOracle<'a> {
    type Weight = F2mElement;

    fn prefix(&mut self, shift: PrefixShift, n: &BigUint) -> F2mElement {
        let nu = n.to_u64().expect("scaled curve prefix length fits in u64");
        let mut acc = self.omega.net.ctx.zero();
        for i in 0..nu {
            let idx = BigInt::from(i);
            let w = match shift {
                PrefixShift::Zero => {
                    if self.omega.net.w(&idx, &BigInt::zero()).is_zero() {
                        self.omega.net.ctx.one()
                    } else {
                        self.omega.net.ctx.zero()
                    }
                }
                PrefixShift::MinusE2 => self.omega.omega_search(&idx),
            };
            acc = acc.add(&w);
        }
        acc
    }
}

/// Outcome of coordinate-only elliptic-net `PrefixOracle` DLP recovery.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CoordinateDlpOutcome {
    Found {
        order: BigUint,
        scalar: BigUint,
        order_queries: u64,
        log_queries: u64,
    },
    Absent {
        order: BigUint,
        order_queries: u64,
        log_queries: u64,
    },
}

/// Coarse Hasse upper bound `2^m + 1 + 2^((m+3)/2)` computed solely from
/// field degree `m`; valid since `2 * ceil(2^{m/2}) <= 2^((m+3)/2)`.
/// Lean mirror: `ECIdentity.Rate.hasse_two_pow` in
/// `formal/ECIdentity/Rate.lean`.
pub fn hasse_upper_bound(m: u32) -> BigUint {
    let q = BigUint::one() << m;
    let two_sqrt = BigUint::one() << ((m + 3) / 2);
    q + BigUint::one() + two_sqrt
}

/// Coordinate-only end-to-end DLP solver using the Section 4.6 `PrefixOracle` driver
/// and exact rank-2 elliptic net `Ecc2k130Net2` / `Omega`.
///
/// Accepts ONLY `(curve, g, q)` coordinates — zero access to any scalar `k` or
/// pre-supplied subgroup order `r`.
pub fn solve_dlp_coordinate_only(
    curve: &BinaryCurve,
    g: &BinaryPoint,
    q: &BinaryPoint,
) -> Result<CoordinateDlpOutcome, String> {
    if !is_on_binary_curve(curve, g) {
        return Err("generator G is not on curve".into());
    }
    if !is_on_binary_curve(curve, q) {
        return Err("target Q is not on curve".into());
    }
    let gx_zero = match g {
        BinaryPoint::Infinity => return Err("generator G cannot be Infinity".into()),
        BinaryPoint::Affine { x, .. } => x.is_zero(),
    };
    if gx_zero {
        return Err("generator G has x=0 (2-torsion)".into());
    }

    let order_bound = hasse_upper_bound(curve.m);

    // Step 1: recover order r = ord(G) from coordinates of G alone via PrefixShift::Zero.
    // We need a finite auxiliary point with x != 0 and x != x(G) for Ecc2k130Net2::new;
    // [2]G satisfies this whenever ord(G) > 3.
    let two_g = point_add(curve, g, g);
    let mut order_oracle = Rank1OrderPrefix::new(curve, g.clone(), two_g);
    let ord_out = search_order_from_prefix(&mut order_oracle, &order_bound)
        .ok_or_else(|| "failed to recover order of G within Hasse bound".to_string())?;
    let r = ord_out.value;
    if r <= BigUint::from(2u8) || (&r & BigUint::one()).is_zero() {
        return Err(format!("recovered order {r} is not an odd integer > 2"));
    }
    if scalar_mul(curve, g, &r) != BinaryPoint::Infinity {
        return Err(format!("recovered order {r} failed [r]G == O check"));
    }

    // Step 2: Section 4.1 pre-net coordinate checks (Q in {O, G, -G} or 2-torsion x(Q)=0).
    if *q == BinaryPoint::Infinity {
        return Ok(CoordinateDlpOutcome::Found {
            order: r,
            scalar: BigUint::zero(),
            order_queries: ord_out.prefix_queries,
            log_queries: 0,
        });
    }
    if q == g {
        return Ok(CoordinateDlpOutcome::Found {
            order: r,
            scalar: BigUint::one(),
            order_queries: ord_out.prefix_queries,
            log_queries: 0,
        });
    }
    if *q == point_neg(g) {
        let k = &r - BigUint::one();
        return Ok(CoordinateDlpOutcome::Found {
            order: r,
            scalar: k,
            order_queries: ord_out.prefix_queries,
            log_queries: 0,
        });
    }
    if let BinaryPoint::Affine { x, .. } = q {
        if x.is_zero() {
            return Ok(CoordinateDlpOutcome::Absent {
                order: r,
                order_queries: ord_out.prefix_queries,
                log_queries: 0,
            });
        }
    }

    // Step 3: Build rank-2 elliptic-net Omega oracle from (curve, G, Q, r) and recover log.
    let mut oracle = BinaryOmegaPrefixOracle {
        omega: BinaryCurveOmega::new(curve, g.clone(), q.clone(), &r),
    };
    match search_log_from_prefix_distinguished(&mut oracle, &r) {
        LogPrefixOutcome::Found(out) => {
            if scalar_mul(curve, g, &out.value) != *q {
                return Err(format!(
                    "recovered scalar {} failed coordinate verification [k]G == Q",
                    out.value
                ));
            }
            Ok(CoordinateDlpOutcome::Found {
                order: r,
                scalar: out.value,
                order_queries: ord_out.prefix_queries,
                log_queries: out.prefix_queries,
            })
        }
        LogPrefixOutcome::Absent { prefix_queries } => Ok(CoordinateDlpOutcome::Absent {
            order: r,
            order_queries: ord_out.prefix_queries,
            log_queries: prefix_queries,
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_l12_phase::{BoxAxis, QuadraticPhase};

    fn koblitz_f2_7(a_bit: u8) -> BinaryCurve {
        // z^7 + z + 1 is primitive/irreducible over F_2.
        let irr = IrreduciblePoly {
            degree: 7,
            low_terms: vec![0, 1],
        };
        BinaryCurve {
            m: 7,
            irreducible: irr,
            a: if a_bit == 0 {
                F2mElement::zero(7)
            } else {
                F2mElement::one(7)
            },
            b: F2mElement::one(7),
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: BigUint::one(),
        }
    }

    fn count_points_and_find_order(
        curve: &BinaryCurve,
        target_order: u64,
    ) -> (u64, BinaryPoint) {
        let field_size = 1u64 << curve.m;
        let mut count = 1u64; // Infinity
        let mut generator = None;
        for xi in 0..field_size {
            let x = F2mElement::from_biguint(&BigUint::from(xi), curve.m);
            for yi in 0..field_size {
                let y = F2mElement::from_biguint(&BigUint::from(yi), curve.m);
                let pt = BinaryPoint::Affine { x: x.clone(), y: y.clone() };
                if !is_on_binary_curve(curve, &pt) {
                    continue;
                }
                count += 1;
                if generator.is_none() && xi != 0 {
                    if scalar_mul(curve, &pt, &BigUint::from(target_order))
                        == BinaryPoint::Infinity
                        && pt != BinaryPoint::Infinity
                    {
                        generator = Some(pt);
                    }
                }
            }
        }
        (count, generator.expect("prime-order generator exists"))
    }

    #[test]
    fn koblitz_f2_7_coordinate_only_e2e_solves_and_absent_controls() {
        // Curve 1: E_1(F_{2^7}): y^2 + xy = x^3 + x^2 + 1, #E = 142 = 2 * 71 (prime r = 71).
        let curve1 = koblitz_f2_7(1);
        let (count1, g1) = count_points_and_find_order(&curve1, 71);
        assert_eq!(count1, 142, "E_1(F_{{2^7}}) must have order 142 = 2 * 71");

        let two_torsion = BinaryPoint::Affine {
            x: F2mElement::zero(7),
            y: F2mElement::one(7),
        };
        assert!(is_on_binary_curve(&curve1, &two_torsion));
        assert_eq!(
            point_add(&curve1, &two_torsion, &two_torsion),
            BinaryPoint::Infinity
        );

        for k in [5u64, 17, 31, 49, 63] {
            let q = scalar_mul(&curve1, &g1, &BigUint::from(k));
            assert_ne!(q, point_neg(&g1), "target must not be -G");
            let outcome = solve_dlp_coordinate_only(&curve1, &g1, &q).expect("solve E_1");
            match outcome {
                CoordinateDlpOutcome::Found {
                    order,
                    scalar,
                    order_queries,
                    log_queries,
                } => {
                    assert_eq!(order, BigUint::from(71u64));
                    assert_eq!(scalar, BigUint::from(k));
                    assert_eq!(scalar_mul(&curve1, &g1, &scalar), q);
                    println!(
                        "E_1(F_2^7) r=71: k={k} recovered={scalar} (order_q={order_queries}, log_q={log_queries})"
                    );
                }
                CoordinateDlpOutcome::Absent { .. } => panic!("expected Found for k={k}"),
            }
        }

        // Absent-target control: Q = [19]G + (0, 1) has order 142, x(Q) != 0, not in <G>.
        let q_absent = point_add(
            &curve1,
            &scalar_mul(&curve1, &g1, &BigUint::from(19u64)),
            &two_torsion,
        );
        let absent_out = solve_dlp_coordinate_only(&curve1, &g1, &q_absent).expect("absent E_1");
        match absent_out {
            CoordinateDlpOutcome::Absent {
                order,
                order_queries,
                log_queries,
            } => {
                assert_eq!(order, BigUint::from(71u64));
                assert_eq!(log_queries, 1, "absent check should terminate on S_-e2(r) == 0");
                println!(
                    "E_1(F_2^7) r=71: absent target [19]G+(0,1) certified Absent (order_q={order_queries}, log_q={log_queries})"
                );
            }
            CoordinateDlpOutcome::Found { scalar, .. } => {
                panic!("false positive scalar {scalar} for out-of-subgroup target")
            }
        }

        // Curve 2: E_0(F_{2^7}): y^2 + xy = x^3 + 1, #E = 116 = 4 * 29 (prime r = 29).
        let curve0 = koblitz_f2_7(0);
        let (count0, g0) = count_points_and_find_order(&curve0, 29);
        assert_eq!(count0, 116, "E_0(F_{{2^7}}) must have order 116 = 4 * 29");
        for k in [5u64, 11, 17, 23] {
            let q = scalar_mul(&curve0, &g0, &BigUint::from(k));
            let outcome = solve_dlp_coordinate_only(&curve0, &g0, &q).expect("solve E_0");
            match outcome {
                CoordinateDlpOutcome::Found {
                    order,
                    scalar,
                    order_queries,
                    log_queries,
                } => {
                    assert_eq!(order, BigUint::from(29u64));
                    assert_eq!(scalar, BigUint::from(k));
                    assert_eq!(scalar_mul(&curve0, &g0, &scalar), q);
                    println!(
                        "E_0(F_2^7) r=29: k={k} recovered={scalar} (order_q={order_queries}, log_q={log_queries})"
                    );
                }
                CoordinateDlpOutcome::Absent { .. } => panic!("expected Found for k={k}"),
            }
        }
        let q0_absent = point_add(
            &curve0,
            &scalar_mul(&curve0, &g0, &BigUint::from(7u64)),
            &two_torsion,
        );
        let absent0 = solve_dlp_coordinate_only(&curve0, &g0, &q0_absent).expect("absent E_0");
        assert!(matches!(absent0, CoordinateDlpOutcome::Absent { .. }));
    }

    /// The Step 2 pre-net coordinate branches resolve without any rank-2
    /// net queries: `Q = O` (scalar 0), `Q = G` (scalar 1), `Q = -G`
    /// (scalar r-1), and 2-torsion `x(Q) = 0` targets are certified Absent
    /// after order recovery.
    #[test]
    fn coordinate_only_prebranch_controls_resolve_without_net_queries() {
        let curve1 = koblitz_f2_7(1);
        let (_count, g1) = count_points_and_find_order(&curve1, 71);
        let two_torsion = BinaryPoint::Affine {
            x: F2mElement::zero(7),
            y: F2mElement::one(7),
        };
        assert!(is_on_binary_curve(&curve1, &two_torsion));

        // Q = O: scalar 0, no log queries.
        match solve_dlp_coordinate_only(&curve1, &g1, &BinaryPoint::Infinity).expect("Q=O") {
            CoordinateDlpOutcome::Found { order, scalar, log_queries, .. } => {
                assert_eq!(order, BigUint::from(71u64));
                assert_eq!(scalar, BigUint::zero());
                assert_eq!(log_queries, 0);
            }
            CoordinateDlpOutcome::Absent { .. } => panic!("Q=O must be Found with scalar 0"),
        }

        // Q = G: scalar 1, no log queries.
        match solve_dlp_coordinate_only(&curve1, &g1, &g1).expect("Q=G") {
            CoordinateDlpOutcome::Found { order, scalar, log_queries, .. } => {
                assert_eq!(order, BigUint::from(71u64));
                assert_eq!(scalar, BigUint::one());
                assert_eq!(log_queries, 0);
            }
            CoordinateDlpOutcome::Absent { .. } => panic!("Q=G must be Found with scalar 1"),
        }

        // Q = -G: scalar r - 1 = 70, no log queries.
        let neg_g = point_neg(&g1);
        match solve_dlp_coordinate_only(&curve1, &g1, &neg_g).expect("Q=-G") {
            CoordinateDlpOutcome::Found { order, scalar, log_queries, .. } => {
                assert_eq!(order, BigUint::from(71u64));
                assert_eq!(scalar, BigUint::from(70u64));
                assert_eq!(log_queries, 0);
            }
            CoordinateDlpOutcome::Absent { .. } => panic!("Q=-G must be Found with scalar r-1"),
        }

        // Q = 2-torsion (0, 1): x(Q) = 0, outside <G>: Absent after order recovery.
        match solve_dlp_coordinate_only(&curve1, &g1, &two_torsion).expect("2-torsion") {
            CoordinateDlpOutcome::Absent { order, .. } => {
                assert_eq!(order, BigUint::from(71u64));
            }
            CoordinateDlpOutcome::Found { scalar, .. } => {
                panic!("2-torsion target must be Absent, got scalar {scalar}")
            }
        }
    }

    // Diagnostic only: Section 7 moment evaluation with rational Taylor
    // arithmetic is very slow — measured > 50 min in a debug build and
    // ~38 min CPU in a release build for this tiny 2-cell box (13
    // smoothing plans x up to 32 rectangles at taylor_order 5; SIGTERM at
    // the 3000 s / 2400 s caps on 2026-12-20), so it is ignored in the
    // default sweep. Run explicitly with
    // `cargo test ecc2k130_l12_e2e_control::diagnostic_section7 -- --ignored`.
    #[ignore]
    #[test]
    fn diagnostic_section7_bridge_behavior() {
        let phase = QuadraticPhase::new(
            1,
            10,
            vec![vec![1i64]],
            vec![1i64],
            0,
            vec![BoxAxis { low: 0, len: 2 }],
        )
        .unwrap();
        let naive = phase.naive_sum();
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 5,
            pi_ratio_override: Some(BigRational::new(BigInt::from(314159), BigInt::from(100000))),
            retention_bound_override: Some(BigRational::from_integer(BigInt::from(4))),
        };
        let (val, cells) = evaluate_phase_box_section7(&phase, &cfg).unwrap();
        println!("naive={naive:?} section7=({}, {}) cells={cells}", val.re, val.im);
    }

    // Bounded companion to the stress diagnostic above: same phase and
    // Section 7 configuration, but the rectangle enumeration is capped at
    // one rectangle per plan (`upper_sq_limit_override = 1`), so the full
    // taylor_order 5 rational moment path completes in ~0.1 s instead of
    // an hour (measured 2026-12-20). Runs in the default sweep and pins
    // the current Section 7 behavior as a characterization regression.
    #[test]
    fn section7_bounded_box_evaluation_matches_pinned_values() {
        use crate::cryptanalysis::ecc2k130_l12_phase::{BoxAxis, QuadraticPhase};
        use crate::cryptanalysis::ecc2k130_l12_section7_bridge::{
            evaluate_phase_plans_moment_with_limit, smoothing_plans,
        };
        let phase = QuadraticPhase::new(
            1,
            10,
            vec![vec![1i64]],
            vec![1i64],
            0,
            vec![BoxAxis { low: 0, len: 2 }],
        )
        .unwrap();
        let plans = smoothing_plans(1, &[2]).unwrap();
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 5,
            pi_ratio_override: Some(BigRational::new(BigInt::from(314159), BigInt::from(100000))),
            retention_bound_override: Some(BigRational::from_integer(BigInt::from(4))),
        };
        // At taylor_order = 5 with P = 1 and retention_bound = 4, the unwrapped
        // Taylor cube integral (+1983.48, +1410.51) overflows Moment.bits's
        // centered range (-8.037, +8.037); the certified Moment.recover check
        // must reject the wraparound rather than silently returning -12.4977 + 7.5988i.
        let err = evaluate_phase_plans_moment_with_limit(&phase, &plans, &cfg, Some(1))
            .expect_err("order-5 Moment.recover overflow must be rejected");
        assert!(
            err.contains("Moment.recover range overflow"),
            "unexpected error: {err}"
        );

        // Meanwhile the erfc-collapsed Siegel-LLL certified Section 7 evaluator
        // reproduces the exact 2-point box sum without wraparound.
        let (val, stats) = crate::cryptanalysis::ecc2k130_l12_section7_bridge::evaluate_phase_box_section7_certified(
            &phase,
            &Section7BoxConfig {
                precision: 1,
                taylor_order: 5,
                pi_ratio_override: None,
                retention_bound_override: None,
            },
        )
        .unwrap();
        let (exact_re, exact_im) = phase.naive_sum();
        let err_abs = ((val.re - exact_re).powi(2) + (val.im - exact_im).powi(2)).sqrt();
        assert!(err_abs < 1e-5, "certified section7 mismatch: {err_abs} (got {val:?}, exact ({exact_re}, {exact_im}))");
        assert!(stats.evaluated_slabs > 0);
    }
}
