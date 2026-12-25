//! Tests for the numerical lift certifier.
//!
//! Every test here is built so that it *can* fail: each analytic value is
//! checked against an independently computed one (a closed form from the
//! literature, or an `f64` quadrature of the same integral that shares no
//! code with the `BigInt` path), each decision is checked against the
//! exact rational certifier, and the precision ladder reports the
//! precision at which the decision stops being right instead of assuming
//! it never does.
//!
//! The fixtures are [`super::super::lift_bounded`]'s own, so the cost
//! comparison is like for like: LMFDB 92.a1 `y² = x³ − x + 1` with
//! `G = (0,1)`, `2G = (1/4, −7/8)`, `3G = (56, 419)`, and the planted
//! lift curve `y² = x³ − 4x + 1` with `(3,4) + (20,89) = (2,1)`.

use super::*;

fn rat(n: i64) -> BigRational {
    BigRational::from_integer(BigInt::from(n))
}

fn q(n: i64, d: i64) -> BigRational {
    BigRational::new(BigInt::from(n), BigInt::from(d))
}

/// LMFDB 92.a1: `y² = x³ − x + 1`, one real root, `E(R)` connected.
fn curve_92a1() -> RatCurve {
    RatCurve {
        a2: rat(0),
        a4: rat(-1),
        a6: rat(1),
    }
}

/// The planted lift curve of `lift_bounded`'s tests: `y² = x³ − 4x + 1`,
/// three real roots, so `E(R)` has a bounded component.
fn curve_planted() -> RatCurve {
    RatCurve {
        a2: rat(0),
        a4: rat(-4),
        a6: rat(1),
    }
}

fn pt(x: BigRational, y: BigRational) -> RatPt {
    Some((x, y))
}

/// `|a − b| / max(1, |a|)` as an `f64`, for comparisons against the
/// independent quadrature.
fn rel_err(a: &Fx, b: f64) -> f64 {
    let a = a.to_f64();
    (a - b).abs() / a.abs().max(1.0)
}

// ── the independent check: an f64 quadrature of the same integral ──
//
// `f(e₁ + s) = s³ + 3e₁s² + (3e₁² + p)s`, so with `x = e₁ + t²`
//
//     ω = ∫_{e₁}^∞ dx/√f = ∫₀^∞ 2 dt/√(t⁴ + 3e₁t² + (3e₁² + p)),
//
// and `t = u/(1−u)` carries that to a bounded, smooth integrand on
// `[0, 1]` whose value at `u = 1` is `2`.  Simpson on a fine grid then
// gives about twelve digits, with no `BigInt`, no AGM and no arctan in
// sight.

fn period_by_quadrature(e1: f64, p: f64, panels: u32) -> f64 {
    let c0 = 3.0 * e1 * e1 + p;
    let c1 = 3.0 * e1;
    let g = |u: f64| -> f64 {
        if u >= 1.0 {
            return 2.0;
        }
        let t = u / (1.0 - u);
        let t2 = t * t;
        2.0 / ((t2 * t2 + c1 * t2 + c0).sqrt() * (1.0 - u) * (1.0 - u))
    };
    let n = panels * 2;
    let h = 1.0 / n as f64;
    let mut s = g(0.0) + g(1.0);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        s += w * g(i as f64 * h);
    }
    s * h / 3.0
}

fn largest_root(c: &RealCurve) -> f64 {
    match c.roots() {
        RootCase::ThreeReal { e1, .. } => e1.to_f64(),
        RootCase::OneReal { e1 } => e1.to_f64(),
    }
}

// ── fixed-point arithmetic ─────────────────────────────────────────

#[test]
fn fixed_point_arithmetic_is_accurate_to_the_last_place() {
    let b = 128;
    let three = Fx::from_i64(b, 3);
    let seven = Fx::from_i64(b, 7);
    let r = &three / &seven;
    // 3/7 · 7 = 3, up to one unit in the last place of the division.
    let back = &r * &seven;
    let err = (&back - &three).abs();
    assert!(err <= Fx::pow2(b, -123), "3/7·7 off by {}", err.to_f64());
    // √2 squared is 2.
    let two = Fx::from_i64(b, 2);
    let s = two.sqrt().unwrap();
    assert!((s.to_f64() - std::f64::consts::SQRT_2).abs() < 1e-15);
    let sq = &s * &s;
    assert!((&two - &sq).abs() <= Fx::pow2(b, -123));
    // Negative square roots are refused rather than wrapped.
    assert!(Fx::from_i64(b, -1).sqrt().is_none());
    // Rounding is half away from zero.
    assert_eq!(Fx::from_rational(b, &q(-3, 2)).round(), BigInt::from(-2));
    assert_eq!(Fx::from_rational(b, &q(3, 2)).round(), BigInt::from(2));
    assert_eq!(Fx::from_rational(b, &q(7, 5)).round(), BigInt::from(1));
}

#[test]
fn pi_and_arctan_match_their_known_expansions() {
    // π to 40 significant digits, from its decimal expansion.
    let pi_dec = "3.1415926535897932384626433832795028841972";
    let computed = pi(160);
    let as_rat = BigRational::new(computed.raw().clone(), BigInt::from(1) << 160u32);
    // Compare the first 36 digits after the point.
    let scale = BigInt::from(10u32).pow(36);
    let got = (as_rat * BigRational::from_integer(scale.clone())).to_integer();
    let want: BigInt = pi_dec.replace('.', "")[..37].parse::<BigInt>().unwrap();
    let diff = (&got - &want).abs();
    assert!(diff <= BigInt::from(2), "π wrong: {got} vs {want}");
    // arctan(1) = π/4 and arctan(√3) = π/3.
    let b = 160;
    let a1 = atan(&Fx::from_i64(b, 1));
    assert!((&a1 - &pi(b).half().half()).abs() <= Fx::pow2(b, -140));
    let r3 = Fx::from_i64(b, 3).sqrt().unwrap();
    let a3 = atan(&r3);
    let third = &pi(b) / &Fx::from_i64(b, 3);
    assert!(
        (&a3 - &third).abs() <= Fx::pow2(b, -140),
        "arctan(√3) = {} vs π/3 = {}",
        a3.to_f64(),
        third.to_f64()
    );
    // Odd, and the |x| > 1 branch is consistent with the |x| < 1 one.
    let x = Fx::from_rational(b, &q(5, 3));
    let y = Fx::from_rational(b, &q(3, 5));
    let sum = &atan(&x) + &atan(&y);
    assert!((&sum - &pi(b).half()).abs() <= Fx::pow2(b, -140));
    assert_eq!(atan(&(-&x)), -&atan(&x));
}

#[test]
fn agm_reproduces_gauss_constant() {
    // AGM(1, √2) = 1.1981402347355922074…, the reciprocal of Gauss's
    // constant; π/AGM(√2, 1) is the lemniscate constant below.
    let b = 160;
    let one = Fx::from_i64(b, 1);
    let r2 = Fx::from_i64(b, 2).sqrt().unwrap();
    let m = agm(&one, &r2).unwrap();
    assert!(
        (m.to_f64() - 1.198140234735592).abs() < 1e-14,
        "AGM(1,√2) = {}",
        m.to_f64()
    );
    // Homogeneity: AGM(ca, cb) = c·AGM(a, b).
    let c = Fx::from_i64(b, 7);
    let m2 = agm(&(&one * &c), &(&r2 * &c)).unwrap();
    assert!((&m2 - &(&m * &c)).abs() <= Fx::pow2(b, -148));
    // Two precisions agree.
    let m_lo = agm(&Fx::from_i64(64, 1), &Fx::from_i64(64, 2).sqrt().unwrap()).unwrap();
    assert!((&m_lo - &m.round_to(64)).abs() <= Fx::pow2(64, -58));
}

#[test]
fn the_incomplete_integral_at_infinity_is_the_complete_one() {
    // I(T) → π/(2·AGM(a,b)) as T → ∞, and I is odd.
    let b = 128;
    let a = Fx::from_i64(b, 3);
    let bb = Fx::from_i64(b, 1);
    let m = agm(&a, &bb).unwrap();
    let complete = &pi(b).half() / &m;
    for e in [20, 40, 60] {
        let t = Fx::pow2(b, e);
        let i = incomplete_agm(&t, &a, &bb).unwrap();
        let gap = (&complete - &i).abs();
        // The tail is ∫_T^∞ dt/t² = 1/T.
        assert!(
            gap <= Fx::pow2(b, -e + 2),
            "T = 2^{e}: gap {} is not O(1/T)",
            gap.to_f64()
        );
    }
    // Odd in T, up to the truncation of the division in the last place.
    let t = Fx::from_i64(b, 5);
    let odd = &incomplete_agm(&(-&t), &a, &bb).unwrap() + &incomplete_agm(&t, &a, &bb).unwrap();
    assert!(
        odd.abs() <= Fx::pow2(b, -126),
        "I(−T) + I(T) = {} is not zero to the last place",
        odd.to_f64()
    );
    // I(0) = 0 exactly.
    assert!(incomplete_agm(&Fx::zero(b), &a, &bb).unwrap().is_zero());
}

// ── the period ─────────────────────────────────────────────────────

#[test]
fn the_real_period_of_y2_eq_x3_minus_x_is_the_lemniscate_constant() {
    // y² = x³ − x has roots 1, 0, −1 and real period
    // π/AGM(√2, 1) = Γ(1/4)²/(2√(2π)) = 2.6220575542921198104648395…
    // (tables that say 5.2441151… are reporting ∫_{E(R)}|ω| over both
    // components, which is twice this).
    let c = RatCurve {
        a2: rat(0),
        a4: rat(-1),
        a6: rat(0),
    };
    let rc = RealCurve::from_rat_curve(&c, 192).unwrap();
    let want = 2.6220575542921198;
    assert!(
        rel_err(rc.period(), want) < 1e-15,
        "ω = {} want {want}",
        rc.period().to_f64()
    );
    match rc.roots() {
        RootCase::ThreeReal { e1, e2, e3 } => {
            assert!((e1.to_f64() - 1.0).abs() < 1e-30);
            assert!(e2.to_f64().abs() < 1e-30);
            assert!((e3.to_f64() + 1.0).abs() < 1e-30);
        }
        other => panic!("expected three real roots, got {other:?}"),
    }
}

#[test]
fn the_period_agrees_with_an_independent_quadrature_in_both_root_cases() {
    // Five curves: three with positive discriminant (three real roots),
    // two with negative (one real root), including both fixtures.
    let curves: Vec<(&str, RatCurve)> = vec![
        ("y²=x³−x", {
            RatCurve {
                a2: rat(0),
                a4: rat(-1),
                a6: rat(0),
            }
        }),
        ("y²=x³−4x+1 (planted)", curve_planted()),
        ("y²=x³−7x+6", {
            RatCurve {
                a2: rat(0),
                a4: rat(-7),
                a6: rat(6),
            }
        }),
        ("y²=x³−x+1 (92a1)", curve_92a1()),
        ("y²=x³+1", {
            RatCurve {
                a2: rat(0),
                a4: rat(0),
                a6: rat(1),
            }
        }),
        // A curve with a nonzero x² term, to exercise the depression.
        ("y²=x³+3x²−2x+5", {
            RatCurve {
                a2: rat(3),
                a4: rat(-2),
                a6: rat(5),
            }
        }),
    ];
    for (name, c) in curves {
        let rc = RealCurve::from_rat_curve(&c, 160).unwrap();
        let (p, _) = rc.coefficients();
        let quad = period_by_quadrature(largest_root(&rc), p.to_f64(), 400_000);
        let err = rel_err(rc.period(), quad);
        println!(
            "{name:<24} ω(AGM) = {:.15}  ω(Simpson) = {:.15}  rel err {:.2e}",
            rc.period().to_f64(),
            quad,
            err
        );
        assert!(err < 1e-9, "{name}: AGM and quadrature disagree by {err:e}");
    }
}

#[test]
fn the_period_and_the_logarithm_agree_between_two_precisions() {
    let c = curve_92a1();
    let g = pt(rat(0), rat(1));
    let lo = RealCurve::from_rat_curve(&c, 96).unwrap();
    let hi = RealCurve::from_rat_curve(&c, 256).unwrap();
    let gap = (&lo.period().round_to(96) - &hi.period().round_to(96)).abs();
    assert!(
        gap <= Fx::pow2(96, -80),
        "periods differ by 2^{:?}",
        log2_of(&gap)
    );
    for k in 1..=6 {
        let p = c.mul(&g, k);
        let a = lo.elliptic_log(&p).unwrap();
        let b = hi.elliptic_log(&p).unwrap().round_to(96);
        let d = (&a - &b).abs();
        assert!(
            d <= Fx::pow2(96, -70),
            "u({k}G) differs between 96 and 256 bits by 2^{:?}",
            log2_of(&d)
        );
    }
}

// ── additivity ─────────────────────────────────────────────────────

#[test]
fn the_elliptic_logarithm_is_additive_on_many_rational_points() {
    // u(P) + u(Q) − u(P+Q) ∈ ωZ for rational points built as small
    // combinations of two independent points of y² = x³ − 4x + 1, whose
    // heights run to hundreds of bits.  Points on the bounded component
    // are not decidable here and must be *reported* as such, not
    // silently mis-added, so the test counts both populations.
    let bits = 160;
    let c = curve_planted();
    let rc = RealCurve::from_rat_curve(&c, bits).unwrap();
    // (2,1) and (3,4) are on the identity component; (0,1) is on the
    // bounded one (e₃ ≈ −2.115 ≤ 0 ≤ e₂ ≈ 0.254), so combinations with
    // it land on either component and both populations get exercised.
    let p = pt(rat(2), rat(1));
    let qq = pt(rat(3), rat(4));
    let tt = pt(rat(0), rat(1));
    let mut points = Vec::new();
    for a in -2i32..=2 {
        for b in -2i32..=2 {
            for t in 0..=1 {
                if a == 0 && b == 0 && t == 0 {
                    continue;
                }
                let v = c.add(&c.add(&c.mul(&p, a), &c.mul(&qq, b)), &c.mul(&tt, t));
                points.push(v);
            }
        }
    }
    let tol = Fx::pow2(bits, -((bits / 2) as i32));
    let (mut tested, mut egg) = (0u32, 0u32);
    let mut worst = Fx::zero(bits);
    for (i, a) in points.iter().enumerate() {
        for b in points.iter().skip(i).step_by(3) {
            let s = c.add(a, b);
            let (ua, ub, us) = (rc.elliptic_log(a), rc.elliptic_log(b), rc.elliptic_log(&s));
            match (ua, ub, us) {
                (Ok(ua), Ok(ub), Ok(us)) => {
                    let form = &(&ua + &ub) - &us;
                    let red = rc.reduce_mod_period(&form).abs();
                    if red > worst {
                        worst = red.clone();
                    }
                    assert!(
                        red < tol,
                        "additivity fails by 2^{} on a pair of heights {} and {}",
                        log2_of(&red).unwrap_or(i64::MIN),
                        point_bits(a),
                        point_bits(b)
                    );
                    tested += 1;
                }
                (ua, ub, us) => {
                    for e in [ua, ub, us].into_iter().flat_map(|r| r.err()) {
                        assert!(
                            matches!(e, LogError::OnBoundedComponent | LogError::TooCloseToRoot),
                            "unexpected failure {e:?}"
                        );
                    }
                    egg += 1;
                }
            }
        }
    }
    println!(
        "additivity: {tested} identity-component triples verified, {egg} skipped for the \
         bounded component; worst residual 2^{}",
        log2_of(&worst).unwrap_or(i64::MIN)
    );
    assert!(tested >= 100, "only {tested} triples were decidable");
    assert!(egg > 0, "the fixture should exercise the bounded component");
}

#[test]
fn a_bounded_component_point_is_declined_not_guessed() {
    // (0, 1) is on the bounded component of y² = x³ − 4x + 1
    // (e₃ ≈ −2.115 ≤ 0 ≤ e₂ ≈ 0.254), and 0 < e₁ ≈ 1.861.
    let bits = 128;
    let rc = RealCurve::from_rat_curve(&curve_planted(), bits).unwrap();
    assert_eq!(
        rc.elliptic_log(&pt(rat(0), rat(1))),
        Err(LogError::OnBoundedComponent)
    );
    let cert = certify_on(
        &rc,
        &pt(rat(2), rat(1)),
        &pt(rat(0), rat(1)),
        &pt(rat(3), rat(4)),
        1,
        1,
    )
    .unwrap();
    assert!(matches!(cert.verdict, Verdict::Undecided(_)));
}

// ── the decisions ──────────────────────────────────────────────────

#[test]
fn the_known_relations_are_accepted_and_the_near_misses_rejected() {
    let bits = 192;

    // 92.a1: 2G + 3G = 5G, with 2G = (1/4, −7/8) and 3G = (56, 419).
    let c = curve_92a1();
    let g = pt(rat(0), rat(1));
    let g2 = c.mul(&g, 2);
    let g3 = c.mul(&g, 3);
    assert_eq!(g2, pt(q(1, 4), q(-7, 8)));
    assert_eq!(g3, pt(rat(56), rat(419)));
    let g5 = c.mul(&g, 5);
    let ok = certify(&c, &g5, &g2, &g3, 1, 1, bits).unwrap();
    assert_eq!(ok.verdict, Verdict::Holds, "{ok:?}");
    assert!(holds_exactly(&c, &g5, &g2, &g3, 1, 1));

    // The near miss: replace 2G by the neighbouring integral point
    // (3, 5) of the same curve and keep the coefficients.
    let near = pt(rat(3), rat(5));
    assert!(c.is_on_curve(&near));
    let bad = certify(&c, &g5, &near, &g3, 1, 1, bits).unwrap();
    assert_eq!(bad.verdict, Verdict::Fails, "{bad:?}");
    assert!(!holds_exactly(&c, &g5, &near, &g3, 1, 1));
    println!(
        "92a1 1·2G + 1·3G = 5G: |form| = 2^{:?}; with (3,5) for 2G: 2^{:?} (threshold 2^{})",
        ok.log2_reduced(),
        bad.log2_reduced(),
        log2_of(&bad.threshold).unwrap_or(i64::MIN)
    );

    // The lift fixture: (3,4) + (20,89) = (2,1) on y² = x³ − 4x + 1,
    // and the near miss (4,7) + (20,89) ≠ (2,1).
    let lifts = [
        LiftZ { x: 2, y: 1 },
        LiftZ { x: 3, y: 4 },
        LiftZ { x: 20, y: 89 },
    ];
    let good = certify_lift(&lifts, 1, 1, bits).unwrap();
    assert_eq!(good.verdict, Verdict::Holds, "{good:?}");
    let swapped = [
        LiftZ { x: 2, y: 1 },
        LiftZ { x: 4, y: 7 },
        LiftZ { x: 20, y: 89 },
    ];
    // The swap changes the curve through the three points, so the
    // comparison is of one certified cell against one rejected cell,
    // exactly as the oracle sees them.
    let miss = certify_lift(&swapped, 1, 1, bits).unwrap();
    assert_eq!(miss.verdict, Verdict::Fails, "{miss:?}");

    // And the near miss on a *fixed* curve: (4,7) + (20,89) ≠ (2,1) on
    // y² = x³ − 4x + 1 itself.
    let pc = curve_planted();
    let same_curve = certify(
        &pc,
        &pt(rat(2), rat(1)),
        &pt(rat(4), rat(7)),
        &pt(rat(20), rat(89)),
        1,
        1,
        bits,
    )
    .unwrap();
    assert_eq!(same_curve.verdict, Verdict::Fails, "{same_curve:?}");
    assert!(!holds_exactly(
        &pc,
        &pt(rat(2), rat(1)),
        &pt(rat(4), rat(7)),
        &pt(rat(20), rat(89)),
        1,
        1
    ));
}

#[test]
fn the_certifier_agrees_with_the_exact_one_over_the_coefficient_ladder() {
    // For each m = 2..9 take a coefficient vector with |c₁| + |c₂| = m,
    // build R exactly as c₁P₁ + c₂P₂ (so the relation holds), and also
    // test the same vector against a wrong target (so it fails).
    let bits = 192;
    let c = curve_planted();
    let p1 = pt(rat(3), rat(4));
    let p2 = pt(rat(20), rat(89));
    let rc = RealCurve::from_rat_curve(&c, bits).unwrap();
    let wrong = pt(rat(2), rat(1));
    for m in 2..=9i32 {
        for c1 in 1..m {
            let c2 = m - c1;
            for sign in [1i32, -1] {
                let c2 = c2 * sign;
                let target = c.add(&c.mul(&p1, c1), &c.mul(&p2, c2));
                let exact = holds_exactly(&c, &target, &p1, &p2, c1, c2);
                assert!(exact, "the planted target must satisfy its own relation");
                let got = certify_on(&rc, &target, &p1, &p2, c1, c2).unwrap();
                assert_eq!(
                    got.verdict,
                    Verdict::Holds,
                    "m={m} ({c1},{c2}) planted relation rejected: {got:?}"
                );
                let bad = certify_on(&rc, &wrong, &p1, &p2, c1, c2).unwrap();
                let exact_bad = holds_exactly(&c, &wrong, &p1, &p2, c1, c2);
                match bad.verdict {
                    Verdict::Holds => assert!(exact_bad, "m={m} ({c1},{c2}) false accept"),
                    Verdict::Fails => assert!(!exact_bad, "m={m} ({c1},{c2}) false reject"),
                    Verdict::Undecided(w) => panic!("m={m} ({c1},{c2}) undecided: {w}"),
                }
            }
        }
    }
}

// ── precision sensitivity: the honest part ─────────────────────────

#[test]
fn the_decision_is_stable_as_precision_rises_and_breaks_when_it_is_too_low() {
    // The true relation's reduced form must shrink with the precision
    // (it is zero), while the near miss's must not (it is a fixed
    // nonzero real).  Below some precision the threshold swallows the
    // near miss and the certifier accepts a relation that does not hold:
    // the ladder finds that precision rather than assuming it away.
    let c = curve_92a1();
    let g = pt(rat(0), rat(1));
    let g2 = c.mul(&g, 2);
    let g3 = c.mul(&g, 3);
    let g5 = c.mul(&g, 5);
    let near = pt(rat(3), rat(5));
    let mut first_sound = None;
    let mut broke_at = Vec::new();
    for bits in [16u32, 24, 32, 48, 64, 96, 128, 192, 256, 384] {
        let ok = certify(&c, &g5, &g2, &g3, 1, 1, bits).unwrap();
        let bad = certify(&c, &g5, &near, &g3, 1, 1, bits).unwrap();
        println!(
            "bits = {bits:>4}  τ = 2^{:<6} true relation: {:<9} log2|form| = {:<8} \
             near miss: {:<9} log2|form| = {:?}",
            bad.log2_threshold().unwrap_or(i64::MIN),
            format!("{:?}", ok.verdict),
            format!("{:?}", ok.log2_reduced()),
            format!("{:?}", bad.verdict),
            bad.log2_reduced()
        );
        let sound = ok.verdict == Verdict::Holds && bad.verdict == Verdict::Fails;
        if sound {
            if first_sound.is_none() {
                first_sound = Some(bits);
            }
        } else {
            broke_at.push(bits);
            // Below the sound range the failure is a *false accept* or
            // an honest refusal, never a false reject of a true
            // relation.
            assert_ne!(
                ok.verdict,
                Verdict::Fails,
                "bits = {bits}: a true relation was rejected"
            );
        }
        if bits >= 64 {
            assert!(sound, "bits = {bits}: the decision is wrong");
            // The true form shrinks like the working precision.
            let lg = ok.log2_reduced().unwrap_or(i64::MIN);
            assert!(
                lg <= -(bits as i64) + 40,
                "bits = {bits}: the true relation's form is only 2^{lg}"
            );
            // The near miss stays a constant of order 1.
            let lgb = bad.log2_reduced().expect("a nonzero near miss");
            assert!(
                (-16..4).contains(&lgb),
                "bits = {bits}: the near miss moved to 2^{lgb}"
            );
        }
    }
    println!("sound from {first_sound:?} bits; wrong at {broke_at:?}");
    assert!(
        !broke_at.is_empty(),
        "the ladder never exercised a precision that is too low"
    );
    assert!(first_sound.unwrap() <= 64);
}

// ── cost ───────────────────────────────────────────────────────────

#[test]
fn numerical_certification_costs_less_than_exact_certification() {
    // Same inputs, both certifiers, over the ladder m = 2..9 on the
    // planted lift curve.  The exact arm's cost is driven by the height
    // of [c]P̂, which grows like c²; the numerical arm's cost does not
    // depend on c at all.
    let c = curve_planted();
    let p1 = pt(rat(3), rat(4));
    let p2 = pt(rat(20), rat(89));
    let mut rows = Vec::new();
    // 64 fractional bits is the cheapest precision the ladder found
    // sound; 192 is the precision the other tests use.
    for bits in [64u32, 192] {
        for m in 2..=9i32 {
            let c1 = 1;
            let c2 = m - 1;
            let target = c.add(&c.mul(&p1, c1), &c.mul(&p2, c2));
            rows.push(
                cost_row(
                    &format!("planted m={m} b={bits}"),
                    &c,
                    &target,
                    &p1,
                    &p2,
                    c1,
                    c2,
                    bits,
                    32,
                )
                .unwrap(),
            );
        }
    }
    print!("{}", render_cost_table(&rows));
    for r in &rows {
        assert!(r.agrees(), "{r:?}");
    }
    let first = &rows[0];
    let last = &rows[7];
    println!(
        "exact height: {} bits at m=2 -> {} bits at m=9; exact {} ns -> {} ns; \
         numeric total {} ns -> {} ns",
        first.exact_height_bits,
        last.exact_height_bits,
        first.exact_ns,
        last.exact_ns,
        first.numeric_total_ns(),
        last.numeric_total_ns()
    );
    // Where the numerical arm starts to pay, per precision: the first m
    // at which one exact decision costs more than one numerical one,
    // roots and period included (they are not amortizable, see
    // `CostRow::numeric_total_ns`).
    for bits in [64u32, 192] {
        let cross = rows
            .iter()
            .filter(|r| r.bits == bits)
            .find(|r| r.exact_ns > r.numeric_total_ns())
            .map(|r| r.m);
        println!("crossover at {bits} bits: m = {cross:?}");
    }
    // The exact arm's coordinate height grows with m; the numerical
    // arm's work is the same at every m.
    assert!(last.exact_height_bits > 4 * first.exact_height_bits);
    assert!(
        last.exact_ns > 20 * first.exact_ns,
        "the exact arm did not get dearer with m: {} -> {}",
        first.exact_ns,
        last.exact_ns
    );
    for bits in [64u32, 192] {
        let totals: Vec<u128> = rows
            .iter()
            .filter(|r| r.bits == bits)
            .map(|r| r.numeric_total_ns())
            .collect();
        let (lo, hi) = (*totals.iter().min().unwrap(), *totals.iter().max().unwrap());
        assert!(
            hi * 10 <= lo * 16,
            "the numerical arm at {bits} bits is not flat in m: {lo} .. {hi} ns"
        );
    }
}
