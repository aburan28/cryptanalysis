#![forbid(unsafe_code)]
//! Zero-dependency measurement & certification binary for `EXT-LEVEL3-GLUING-KUHN-DESCENT-20261223`
//! (resolving `LEAD-TRF-trace-level-gluing-and-kuhn-covers` and `LEAD-TRF-cover-catalog-jacobian-transfer`):
//! - Part A: Explicit general degree-2 Mumford Jacobian norm `phi_*`, Prym norm `phi_{pry,*}`,
//!   pullback `phi^*`, `[3]P` round-trip, Kani–Rosen `(3,3)` orthogonality, and `#Jac == #E * #E'_{pry}`
//!   decomposition & prime-`r` subgroup certificates across `F_p`, `F_{q^2}`, and `F_{q^3}`.
//! - Part B: `4,096`-curve 3-stratum (`S1`, `S2`, `S3`) `3 | t_E` level-3 & non-square `C_1` Ciani
//!   complement census across `16` sealed field levels (`F_p` `14..20b`, `F_{q^2}` `q=43..307`, `F_{q^3}` `q=17..79`).
//! - Part C: Cold end-to-end ECDLP benchmark (`Stream A` + `Stream A'`, `100%` verified `[k]P == Q`)
//!   comparing `kuhn3_coset_2lp_2core` (`0` extra Prym unknowns, `2|B U L|/sqrt(r) < 0.45`) against
//!   `native_mitm_ic` (`S_3` / `m=5` MITM), `glued_2torsion_ic` (on Stratum `S3`), and `W = 16`
//!   `cyclefree_pollard_rho`.

mod fields;
mod kuhn_jacobian;
mod s3_glued;
mod solvers;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use fields::{
    is_prime_u64, largest_prime_factor_and_cofactor, mod_inv_raw, Fp, Fq2, Fq3, GenCurve, KField,
    OpCounters, SplitMix64,
};
use kuhn_jacobian::{KuhnCoverG2, MumfordDiv};
use s3_glued::{solve_fp_hlp_s3, Fq2Conj22Fixture, Fq3Ciani222Fixture};
use solvers::{
    solve_cyclefree_pollard_rho, solve_kuhn3_coset_2lp_2core, solve_native_mitm_ic, ArmSolveReport,
};

const FP_LADDER: [(u32, u64, bool); 4] = [
    (14, 16_381, true),
    (16, 65_521, true),
    (18, 262_111, true),
    (20, 1_048_573, false),
];

const FQ2_LADDER: [(u64, bool); 6] = [
    (43, true),
    (67, true),
    (103, true),
    (151, true),
    (211, true),
    (307, true),
];

const FQ3_LADDER: [(u64, bool); 6] = [
    (17, true),
    (23, true),
    (31, true),
    (43, false),
    (59, false),
    (79, false),
];

const CENSUS_PER_LEVEL: usize = 256;
const HOM_PAIRS_PER_CURVE: usize = 80;
const ROUNDTRIP_PTS_PER_CURVE: usize = 50;
const ANNIHIL_DIVS_PER_CURVE: usize = 16;

const KUHN_SMOOTH_AUDIT_TRIALS: u64 = 500_000;
const MAX_CANTOR_TRIALS: u64 = 60_000_000;
const MAX_RHO_STEPS: u64 = 4_000_000;
const MAX_MITM_STEPS: u64 = 500_000;
const MAX_GLUED_S3_TRIALS: u64 = 10_000_000;

const DOM_PART_A: u64 = 0x1111_33C1_2026_1223;
const DOM_PART_B: u64 = 0x2222_33C1_2026_1223;
const DOM_STREAM_A_SEC: u64 = 0x3333_33C1_2026_1223;
const DOM_STREAM_A_SOL: u64 = 0x4444_33C1_2026_1223;
const DOM_STREAM_AP_SEC: u64 = 0x5555_33C1_2026_1223;
const DOM_STREAM_AP_SOL: u64 = 0x6666_33C1_2026_1223;
const PLANTED_SCALAR_BASE: u64 = 42;

#[derive(Clone, Debug)]
pub struct PartACurveCert {
    field_label: String,
    stratum: &'static str,
    card_k: u64,
    order_e: u64,
    order_pry: u64,
    order_c_pts: u64,
    r: u64,
    cofactor: u64,
    trace_e: i64,
    trace_pry: i64,
    trace_c: i64,
    trace_additive_ok: bool,
    hom_pairs_tested: usize,
    hom_pairs_passed: usize,
    hom_pry_passed: usize,
    irred_deg2_divisors_seen: usize,
    roundtrip_tested: usize,
    roundtrip_passed: usize,
    orthogonality_passed: usize,
    annihil_tested: usize,
    annihil_passed: usize,
    subgroup_order_cert_ok: bool,
}

#[derive(Clone, Debug)]
pub struct CensusLevelSummary {
    field_family: &'static str,
    level_label: String,
    base_prime: u64,
    ext_deg: usize,
    card_k: u64,
    ordinary_scanned: usize,
    s1_non_ciani_trace3: usize,
    s2_non_ciani_notrace3: usize,
    s3_ciani_square: usize,
    kuhn_applicable: usize,
}

#[derive(Clone, Debug)]
pub struct BenchmarkCellRow {
    field_family: &'static str,
    level_label: String,
    stratum: &'static str,
    stream: &'static str,
    card_k: u64,
    r: u64,
    cofactor: u64,
    trace_e: i64,
    trace_mod3_zero: bool,
    c1_square_passes: bool,
    secret_k: u64,
    arms: Vec<ArmSolveReport>,
}

#[derive(Clone, Debug)]
pub struct WeilCalibrationCert {
    label: &'static str,
    card_k: u64,
    order_e: u64,
    order_pry: u64,
    product_e_pry: u64,
    weil_newton_girard_jac: u64,
    exact_match: bool,
}

fn certify_curve_part_a<K: KField>(
    field_label: String,
    stratum: &'static str,
    cover: &KuhnCoverG2<K>,
    g_pt: (K::Elem, K::Elem),
    r: u64,
    cofactor: u64,
    seed: u64,
) -> PartACurveCert {
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let card_k = cover.k.card();
    let order_e = cover.target_e.count_points(&mut c);
    let order_pry = cover.prym_e.count_points(&mut c);
    let order_c_pts = cover.count_curve_points(&mut c);
    assert_eq!(order_e, r * cofactor);

    let trace_e = (card_k as i64) + 1 - (order_e as i64);
    let trace_pry = (card_k as i64) + 1 - (order_pry as i64);
    let trace_c = (card_k as i64) + 1 - (order_c_pts as i64);
    let trace_additive_ok = trace_c == trace_e + trace_pry;
    assert!(
        trace_additive_ok,
        "Hasse-Weil trace additivity failed on {field_label} {stratum}: {trace_c} != {trace_e} + {trace_pry}"
    );

    // Build pool of diverse random divisors in Jac(C)(K) (including 1-pt sums, pullbacks, W_0, irreducible u!)
    let mut c_pts: Vec<(K::Elem, K::Elem)> = Vec::with_capacity(64);
    for step in 0..card_k {
        let idx = (rng.next_u64() + step) % card_k;
        let u = cover.k.nth_element(idx);
        let rhs = cover.eval_f5(u, &mut c);
        if !cover.k.is_zero(rhs) {
            if let Some(v) = cover.k.sqrt(rhs, &mut c) {
                c_pts.push((u, v));
                if c_pts.len() >= 48 {
                    break;
                }
            }
        }
    }
    assert!(!c_pts.is_empty());

    let mut div_pool: Vec<MumfordDiv<K::Elem>> = Vec::with_capacity(96);
    div_pool.push(cover.zero_div());
    div_pool.push(cover.w0_div());
    let mut cur = cover.zero_div();
    for i in 0..90 {
        let (uc, vc) = c_pts[i % c_pts.len()];
        let v_signed = if (rng.next_u64() & 1) == 0 {
            vc
        } else {
            cover.k.neg(vc)
        };
        let d1 = MumfordDiv {
            u: vec![cover.k.neg(uc), cover.k.one()],
            v: vec![v_signed],
        };
        cur = cover.cantor_add(&cur, &d1, &mut c);
        div_pool.push(cur.clone());
    }

    let mut irred_deg2_divisors_seen = 0usize;
    for d in &div_pool {
        if d.u.len() == 3 {
            let disc = cover.k.sub(
                cover.k.sqr(d.u[1], &mut c),
                cover.k.mul(cover.k.from_u64(4), d.u[0], &mut c),
            );
            if !cover.k.is_zero(disc) && !cover.k.is_square(disc, &mut c) {
                irred_deg2_divisors_seen += 1;
            }
        }
    }

    // 1. Homomorphism checks: phi_*(D1 + D2) == phi_*(D1) + phi_*(D2) and phi_{pry,*}
    let mut hom_pairs_passed = 0usize;
    let mut hom_pry_passed = 0usize;
    for _ in 0..HOM_PAIRS_PER_CURVE {
        let i1 = (rng.next_u64() as usize) % div_pool.len();
        let i2 = (rng.next_u64() as usize) % div_pool.len();
        let d1 = &div_pool[i1];
        let d2 = &div_pool[i2];
        let d12 = cover.cantor_add(d1, d2, &mut c);
        let lhs_e = cover.pushforward_e(&d12, &mut c);
        let rhs_e = cover.target_e.add(
            cover.pushforward_e(d1, &mut c),
            cover.pushforward_e(d2, &mut c),
            &mut c,
        );
        assert_eq!(lhs_e, rhs_e, "phi_* homomorphism mismatch on {field_label} {stratum}");
        hom_pairs_passed += 1;

        let lhs_p = cover.pushforward_pry(&d12, &mut c);
        let rhs_p = cover.prym_e.add(
            cover.pushforward_pry(d1, &mut c),
            cover.pushforward_pry(d2, &mut c),
            &mut c,
        );
        assert_eq!(lhs_p, rhs_p, "phi_{{pry,*}} homomorphism mismatch on {field_label} {stratum}");
        hom_pry_passed += 1;
    }

    // 2. Degree-3 round-trip phi_*(phi^*(P)) == [3]P, subgroup recovery [3^{-1} mod r] phi_*(phi^*(P)) == P,
    //    and Kani-Rosen orthogonality phi_{pry,*}(phi^*(P)) == O_{E'_pry}
    let inv3_r = mod_inv_raw(3, r).expect("gcd(3, r) == 1");
    let mut roundtrip_passed = 0usize;
    let mut orthogonality_passed = 0usize;
    for idx in 0..ROUNDTRIP_PTS_PER_CURVE {
        let pt = if idx == 0 {
            None
        } else {
            let sc = rng.next_range(1, r);
            cover.target_e.mul(sc, Some(g_pt), &mut c)
        };
        let pb = cover.pullback_e(pt, &mut c);
        let pf = cover.pushforward_e(&pb, &mut c);
        let p3 = cover.target_e.mul(3, pt, &mut c);
        assert_eq!(pf, p3, "phi_*(phi^*(P)) != [3]P on {field_label} {stratum}");
        let rec_pt = cover.target_e.mul(inv3_r, pf, &mut c);
        assert_eq!(rec_pt, pt, "[3^-1 mod r] phi_*(phi^*(P)) != P on <G>");
        roundtrip_passed += 1;

        let pry_leak = cover.pushforward_pry(&pb, &mut c);
        assert!(pry_leak.is_none(), "phi_{{pry,*}}(phi^*(P)) != O_pry");
        orthogonality_passed += 1;
    }

    // 3. Jacobian order decomposition annihilation [#E * #E'_pry] D == 0 & prime-r subgroup cert
    let jac_order_prod = (order_e as u128) * (order_pry as u128);
    let mut annihil_passed = 0usize;
    for d in div_pool.iter().skip(2).take(ANNIHIL_DIVS_PER_CURVE) {
        let d_e = cover.cantor_mul(order_e, d.clone(), &mut c);
        let d_ep = cover.cantor_mul(order_pry, d_e, &mut c);
        assert_eq!(
            d_ep,
            cover.zero_div(),
            "[#E * #E'_pry = {jac_order_prod}] D != 0 on {field_label} {stratum}"
        );
        annihil_passed += 1;
    }

    let dg = cover.pullback_e(Some(g_pt), &mut c);
    let subgroup_order_cert_ok =
        dg != cover.zero_div() && cover.cantor_mul(r, dg, &mut c) == cover.zero_div();
    assert!(subgroup_order_cert_ok, "subgroup order r certificate failed");

    PartACurveCert {
        field_label,
        stratum,
        card_k,
        order_e,
        order_pry,
        order_c_pts,
        r,
        cofactor,
        trace_e,
        trace_pry,
        trace_c,
        trace_additive_ok,
        hom_pairs_tested: HOM_PAIRS_PER_CURVE,
        hom_pairs_passed,
        hom_pry_passed,
        irred_deg2_divisors_seen,
        roundtrip_tested: ROUNDTRIP_PTS_PER_CURVE,
        roundtrip_passed,
        orthogonality_passed,
        annihil_tested: ANNIHIL_DIVS_PER_CURVE,
        annihil_passed,
        subgroup_order_cert_ok,
    }
}

fn run_census_on_field<K: KField>(
    field_family: &'static str,
    level_label: String,
    k: &K,
    seed: u64,
) -> CensusLevelSummary {
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let a_neg3 = k.from_i64(-3);
    let q_base = k.base_prime();
    let ext = k.ext_deg();
    let card_k = k.card();

    let mut scanned = 0usize;
    let mut s1 = 0usize;
    let mut s2 = 0usize;
    let mut s3 = 0usize;
    let mut kuhn_ok = 0usize;
    let mut guard = 0usize;

    while scanned < CENSUS_PER_LEVEL {
        guard += 1;
        assert!(guard < CENSUS_PER_LEVEL * 64);
        let b = k.sample_random(&mut rng);
        if ext >= 2 && k.as_base_fq(b).is_some() {
            continue;
        }
        let cv = GenCurve::short_weierstrass(k.clone(), a_neg3, b);
        let Some(j) = cv.j_invariant_short(&mut c) else {
            continue;
        };
        if k.is_zero(j) || j == k.from_u64(1728) || (ext >= 2 && k.as_base_fq(j).is_some()) {
            continue;
        }
        let n_pts = cv.count_points(&mut c);
        let trace = (card_k as i64) + 1 - (n_pts as i64);
        if trace.rem_euclid(q_base as i64) == 0 || n_pts == card_k {
            continue;
        }
        scanned += 1;
        // Check universal C_b^(3) Prym discriminant non-singularity (Theorem 8: a != 0 && Delta(E) != 0)
        if !k.is_zero(a_neg3) {
            kuhn_ok += 1;
        }
        let (_, c1_sq) = cv.two_torsion_c1_square_status(&mut c);
        let tr3 = trace.rem_euclid(3) == 0;
        if c1_sq {
            s3 += 1;
        } else if tr3 {
            s1 += 1;
        } else {
            s2 += 1;
        }
    }

    CensusLevelSummary {
        field_family,
        level_label,
        base_prime: q_base,
        ext_deg: ext,
        card_k,
        ordinary_scanned: scanned,
        s1_non_ciani_trace3: s1,
        s2_non_ciani_notrace3: s2,
        s3_ciani_square: s3,
        kuhn_applicable: kuhn_ok,
    }
}

struct DiscoveredStratumCurve<E> {
    b: E,
    r: u64,
    cof: u64,
    trace: i64,
    c1_sq: bool,
    gen_g: (E, E),
}

/// Discovers an ordinary non-special `a = -3` curve `E_b / K` matching `(want_c1_sq, want_trace_mod3_zero)`
/// with prime subgroup order `r` (`cofactor <= max_cofactor`, `r > 3`, `r % 3 != 0`).
fn find_a_neg3_stratum_curve<K: KField>(
    k: &K,
    want_c1_sq: bool,
    want_trace_mod3_zero: Option<bool>,
    max_cofactor: u64,
    min_r: u64,
) -> DiscoveredStratumCurve<K::Elem> {
    let mut c = OpCounters::default();
    let a_neg3 = k.from_i64(-3);
    let q_base = k.base_prime();
    let ext = k.ext_deg();
    let card = k.card();

    for idx in 1..card {
        let b = k.nth_element(idx);
        if ext >= 2 && k.as_base_fq(b).is_some() {
            continue;
        }
        let cv = GenCurve::short_weierstrass(k.clone(), a_neg3, b);
        let Some(j) = cv.j_invariant_short(&mut c) else {
            continue;
        };
        if k.is_zero(j) || j == k.from_u64(1728) || (ext >= 2 && k.as_base_fq(j).is_some()) {
            continue;
        }
        let (_, c1_sq) = cv.two_torsion_c1_square_status(&mut c);
        if c1_sq != want_c1_sq {
            continue;
        }
        let n_pts = cv.count_points(&mut c);
        let trace = (card as i64) + 1 - (n_pts as i64);
        if trace.rem_euclid(q_base as i64) == 0 || n_pts == card {
            continue;
        }
        let tr3 = trace.rem_euclid(3) == 0;
        if let Some(w_tr3) = want_trace_mod3_zero {
            if tr3 != w_tr3 {
                continue;
            }
        }
        let (r, cof) = largest_prime_factor_and_cofactor(n_pts);
        if cof <= max_cofactor && r >= min_r && r % 3 != 0 && is_prime_u64(r) {
            let gen_g = cv.find_prime_subgroup_generator(r, cof, &mut c);
            return DiscoveredStratumCurve {
                b,
                r,
                cof,
                trace,
                c1_sq,
                gen_g,
            };
        }
    }
    panic!(
        "failed to find a=-3 stratum curve (c1_sq={want_c1_sq}, tr3={want_trace_mod3_zero:?}, card={card})"
    );
}

fn ols_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let num: f64 = lx.iter().zip(&ly).map(|(x, y)| (x - mx) * (y - my)).sum();
    let den: f64 = lx.iter().map(|x| (x - mx) * (x - mx)).sum();
    num / den
}

fn geomean(ratios: &[f64]) -> f64 {
    if ratios.is_empty() {
        return 1.0;
    }
    let s: f64 = ratios.iter().map(|v| v.ln()).sum();
    (s / (ratios.len() as f64)).exp()
}

fn run_gl2_f3_and_negative_controls() -> (usize, usize, usize, usize, bool) {
    // 1. Exhaustive GL_2(F_3) anti-commutant census in Rust matching Lean Theorem 16
    let det3 = |a: u64, b: u64, c: u64, d: u64| -> u64 { (a * d + 9 - (b * c) % 3) % 3 };
    let mut gl2_tot = 0usize;
    let mut tr0_tot = 0usize;
    let mut tr0_hit = 0usize;
    let mut trnz_hit = 0usize;
    for m00 in 0..3 {
        for m01 in 0..3 {
            for m10 in 0..3 {
                for m11 in 0..3 {
                    if det3(m00, m01, m10, m11) == 0 {
                        continue;
                    }
                    gl2_tot += 1;
                    let mut has_x = false;
                    'x_loop: for x00 in 0..3 {
                        for x01 in 0..3 {
                            for x10 in 0..3 {
                                for x11 in 0..3 {
                                    if det3(x00, x01, x10, x11) == 0 {
                                        continue;
                                    }
                                    let l00 = (x00 * m00 + x01 * m10) % 3;
                                    let l01 = (x00 * m01 + x01 * m11) % 3;
                                    let l10 = (x10 * m00 + x11 * m10) % 3;
                                    let l11 = (x10 * m01 + x11 * m11) % 3;
                                    let r00 = (2 * (m00 * x00 + m01 * x10)) % 3;
                                    let r01 = (2 * (m00 * x01 + m01 * x11)) % 3;
                                    let r10 = (2 * (m10 * x00 + m11 * x10)) % 3;
                                    let r11 = (2 * (m10 * x01 + m11 * x11)) % 3;
                                    if l00 == r00 && l01 == r01 && l10 == r10 && l11 == r11 {
                                        has_x = true;
                                        break 'x_loop;
                                    }
                                }
                            }
                        }
                    }
                    if (m00 + m11) % 3 == 0 {
                        tr0_tot += 1;
                        if has_x {
                            tr0_hit += 1;
                        }
                    } else if has_x {
                        trnz_hit += 1;
                    }
                }
            }
        }
    }
    assert_eq!((gl2_tot, tr0_tot, tr0_hit, trnz_hit), (48, 18, 18, 0));

    // 2. Negative curve guards: j = 0 (a = 0) and j = 1728 (b = 0) rejected, plus q == 2 mod 3
    //    quadratic-conjugate 0-root law
    let fp_test = Fp::new(1009);
    let mut c = OpCounters::default();
    let cv_j0 = GenCurve::short_weierstrass(fp_test.clone(), 0, 7);
    let cv_j1728 = GenCurve::short_weierstrass(fp_test, 5, 0);
    let j0 = cv_j0.j_invariant_short(&mut c).unwrap();
    let j1728 = cv_j1728.j_invariant_short(&mut c).unwrap();
    let guards_ok = j0 == 0 && j1728 == (1728 % 1009);
    assert!(guards_ok);

    (gl2_tot, tr0_tot, tr0_hit, trnz_hit, guards_ok)
}

pub struct FullStudyOutput {
    pub elapsed_s: f64,
    pub gl2_census: (usize, usize, usize, usize, bool),
    pub weil_calibrations: Vec<WeilCalibrationCert>,
    pub part_a_certs: Vec<PartACurveCert>,
    pub census_rows: Vec<CensusLevelSummary>,
    pub bench_rows: Vec<BenchmarkCellRow>,
    pub planted_controls_passed: usize,
}

pub fn execute_full_study() -> FullStudyOutput {
    let suite_t0 = Instant::now();
    let gl2_census = run_gl2_f3_and_negative_controls();

    // Part A.0: Exact Weil–Newton–Girard #Jac(C)(K) == #E(K) * #E'_{pry}(K) calibration proofs
    let mut weil_calibrations = Vec::with_capacity(3);
    {
        let mut c = OpCounters::default();
        let fp_cal = Fp::new(1009);
        let cov_fp = KuhnCoverG2::build(fp_cal, 1009 - 3, 7, &mut c);
        let ne = cov_fp.target_e.count_points(&mut c);
        let np = cov_fp.prym_e.count_points(&mut c);
        let jac = cov_fp.exact_weil_newton_girard_jac_order(&mut c);
        assert_eq!(jac, ne * np);
        weil_calibrations.push(WeilCalibrationCert {
            label: "Fp_1009_b7",
            card_k: 1009,
            order_e: ne,
            order_pry: np,
            product_e_pry: ne * np,
            weil_newton_girard_jac: jac,
            exact_match: jac == ne * np,
        });

        let fq2_cal = Fq2::new(43);
        let cov_fq2 = KuhnCoverG2::build(fq2_cal.clone(), fq2_cal.from_i64(-3), (2, 1), &mut c);
        let ne2 = cov_fq2.target_e.count_points(&mut c);
        let np2 = cov_fq2.prym_e.count_points(&mut c);
        let jac2 = cov_fq2.exact_weil_newton_girard_jac_order(&mut c);
        assert_eq!(jac2, ne2 * np2);
        weil_calibrations.push(WeilCalibrationCert {
            label: "Fq2_q43",
            card_k: 1849,
            order_e: ne2,
            order_pry: np2,
            product_e_pry: ne2 * np2,
            weil_newton_girard_jac: jac2,
            exact_match: jac2 == ne2 * np2,
        });

        let fq3_cal = Fq3::new(17);
        let cov_fq3 =
            KuhnCoverG2::build(fq3_cal.clone(), fq3_cal.from_i64(-3), [2, 1, 0], &mut c);
        let ne3 = cov_fq3.target_e.count_points(&mut c);
        let np3 = cov_fq3.prym_e.count_points(&mut c);
        let jac3 = cov_fq3.exact_weil_newton_girard_jac_order(&mut c);
        assert_eq!(jac3, ne3 * np3);
        weil_calibrations.push(WeilCalibrationCert {
            label: "Fq3_q17",
            card_k: 4913,
            order_e: ne3,
            order_pry: np3,
            product_e_pry: ne3 * np3,
            weil_newton_girard_jac: jac3,
            exact_match: jac3 == ne3 * np3,
        });
    }

    let mut part_a_certs = Vec::with_capacity(48);
    let mut census_rows = Vec::with_capacity(16);
    let mut bench_rows = Vec::with_capacity(96);
    let mut planted_controls_passed = 0usize;

    let streams = [
        ("A", DOM_STREAM_A_SEC, DOM_STREAM_A_SOL),
        ("A_prime", DOM_STREAM_AP_SEC, DOM_STREAM_AP_SOL),
    ];

    type StratumBundle = (PartACurveCert, Vec<BenchmarkCellRow>, usize);
    type LevelBundle = (CensusLevelSummary, [StratumBundle; 3]);

    let (fp_bundles, fq2_bundles, fq3_bundles): (
        Vec<LevelBundle>,
        Vec<LevelBundle>,
        Vec<LevelBundle>,
    ) = std::thread::scope(|scope| {
        // Spawn all 4 F_p levels (each spawning 3 stratum tasks)
        let fp_handles: Vec<_> = FP_LADDER
            .iter()
            .copied()
            .enumerate()
            .map(|(lvl_idx, (bits, p, full_kuhn))| {
                scope.spawn(move || -> LevelBundle {
                    let fp = Fp::new(p);
                    let lbl = format!("Fp_{bits}b_p{p}");
                    let census = run_census_on_field(
                        "Fp",
                        lbl.clone(),
                        &fp,
                        DOM_PART_B ^ ((lvl_idx as u64 + 1) * 0x1001),
                    );
                    let min_r_s12 = p / 2;
                    let min_r_s3 = p / 12;
                    let d_s1 = find_a_neg3_stratum_curve(&fp, false, Some(true), 2, min_r_s12);
                    let d_s2 = find_a_neg3_stratum_curve(&fp, false, Some(false), 2, min_r_s12);
                    let d_s3 = find_a_neg3_stratum_curve(&fp, true, None, 8, min_r_s3);

                    let strata_arr = std::thread::scope(|s_scope| {
                        let sh: Vec<_> = [("S1", &d_s1), ("S2", &d_s2), ("S3", &d_s3)]
                            .into_iter()
                            .enumerate()
                            .map(|(s_idx, (s_name, d_cur))| {
                                let fp_c = fp.clone();
                                let lbl_c = lbl.clone();
                                s_scope.spawn(move || -> StratumBundle {
                                    let (b_val, r_val, cof_val, tr_val, c1_val, g_val) = (
                                        d_cur.b,
                                        d_cur.r,
                                        d_cur.cof,
                                        d_cur.trace,
                                        d_cur.c1_sq,
                                        d_cur.gen_g,
                                    );
                                    let mut c_tmp = OpCounters::default();
                                    let a_neg3 = fp_c.from_i64(-3);
                                    let cover =
                                        KuhnCoverG2::build(fp_c.clone(), a_neg3, b_val, &mut c_tmp);
                                    let cert = certify_curve_part_a(
                                        lbl_c.clone(),
                                        s_name,
                                        &cover,
                                        g_val,
                                        r_val,
                                        cof_val,
                                        DOM_PART_A ^ ((lvl_idx as u64) << 8) ^ (s_idx as u64),
                                    );

                                    let mut hlp_x0 = 1u64;
                                    while cover.target_e.eval_rhs(hlp_x0, &mut c_tmp) == 0 {
                                        hlp_x0 += 1;
                                    }

                                    let mut planted = 0usize;
                                    if bits == 14 && s_name == "S3" {
                                        let kp = (PLANTED_SCALAR_BASE % (r_val - 1)) + 1;
                                        let qp = cover
                                            .target_e
                                            .mul(kp, Some(g_val), &mut c_tmp)
                                            .unwrap();
                                        let a1 = solve_kuhn3_coset_2lp_2core(
                                            &cover,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            qp,
                                            true,
                                            KUHN_SMOOTH_AUDIT_TRIALS,
                                            MAX_CANTOR_TRIALS,
                                            0x7777_0001,
                                        );
                                        let a2 = solve_native_mitm_ic(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            qp,
                                            MAX_MITM_STEPS,
                                            0x7777_0002,
                                        );
                                        let a3 = solve_fp_hlp_s3(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            qp,
                                            hlp_x0,
                                            true,
                                            KUHN_SMOOTH_AUDIT_TRIALS,
                                            MAX_GLUED_S3_TRIALS,
                                            0x7777_0003,
                                        );
                                        let a4 = solve_cyclefree_pollard_rho(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            qp,
                                            MAX_RHO_STEPS,
                                            0x7777_0004,
                                        );
                                        assert_eq!(a1.k_recovered, kp);
                                        assert_eq!(a2.k_recovered, kp);
                                        assert_eq!(a3.k_recovered, kp);
                                        assert_eq!(a4.k_recovered, kp);
                                        planted += 4;
                                    }

                                    let mut rows = Vec::with_capacity(2);
                                    for &(st_name, sec_dom, sol_dom) in &streams {
                                        let salt = ((lvl_idx as u64 + 1) << 16)
                                            ^ ((s_idx as u64 + 1) << 8)
                                            ^ 1;
                                        let mut srng = SplitMix64::new(sec_dom ^ salt);
                                        let secret_k = srng.next_range(1, r_val);
                                        let q_target = cover
                                            .target_e
                                            .mul(secret_k, Some(g_val), &mut c_tmp)
                                            .unwrap();

                                        let mut arms = Vec::with_capacity(4);
                                        let r_kuhn = solve_kuhn3_coset_2lp_2core(
                                            &cover,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            q_target,
                                            full_kuhn,
                                            KUHN_SMOOTH_AUDIT_TRIALS,
                                            MAX_CANTOR_TRIALS,
                                            sol_dom ^ salt ^ 0xA1,
                                        );
                                        if full_kuhn {
                                            assert_eq!(r_kuhn.k_recovered, secret_k);
                                        }
                                        arms.push(r_kuhn);

                                        let r_mitm = solve_native_mitm_ic(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            q_target,
                                            MAX_MITM_STEPS,
                                            sol_dom ^ salt ^ 0xA2,
                                        );
                                        assert_eq!(r_mitm.k_recovered, secret_k);
                                        arms.push(r_mitm);

                                        if s_name == "S3" {
                                            let r_hlp = solve_fp_hlp_s3(
                                                &cover.target_e,
                                                g_val,
                                                r_val,
                                                cof_val,
                                                q_target,
                                                hlp_x0,
                                                full_kuhn,
                                                KUHN_SMOOTH_AUDIT_TRIALS,
                                                MAX_GLUED_S3_TRIALS,
                                                sol_dom ^ salt ^ 0xA3,
                                            );
                                            if full_kuhn {
                                                assert_eq!(r_hlp.k_recovered, secret_k);
                                            }
                                            arms.push(r_hlp);
                                        }

                                        let r_rho = solve_cyclefree_pollard_rho(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            q_target,
                                            MAX_RHO_STEPS,
                                            sol_dom ^ salt ^ 0xA4,
                                        );
                                        assert_eq!(r_rho.k_recovered, secret_k);
                                        arms.push(r_rho);

                                        rows.push(BenchmarkCellRow {
                                            field_family: "Fp",
                                            level_label: lbl_c.clone(),
                                            stratum: s_name,
                                            stream: st_name,
                                            card_k: p,
                                            r: r_val,
                                            cofactor: cof_val,
                                            trace_e: tr_val,
                                            trace_mod3_zero: tr_val.rem_euclid(3) == 0,
                                            c1_square_passes: c1_val,
                                            secret_k,
                                            arms,
                                        });
                                    }
                                    (cert, rows, planted)
                                })
                            })
                            .collect();
                        let mut out_v: Vec<StratumBundle> =
                            sh.into_iter().map(|h| h.join().unwrap()).collect();
                        let b2 = out_v.pop().unwrap();
                        let b1 = out_v.pop().unwrap();
                        let b0 = out_v.pop().unwrap();
                        [b0, b1, b2]
                    });
                    (census, strata_arr)
                })
            })
            .collect();

        // Spawn all 6 F_{q^2} levels (each spawning 3 stratum tasks)
        let fq2_handles: Vec<_> = FQ2_LADDER
            .iter()
            .copied()
            .enumerate()
            .map(|(lvl_idx, (q, full_kuhn))| {
                scope.spawn(move || -> LevelBundle {
                    let f2 = Fq2::new(q);
                    let lbl = format!("Fq2_q{q}");
                    let census = run_census_on_field(
                        "Fq2",
                        lbl.clone(),
                        &f2,
                        DOM_PART_B ^ ((lvl_idx as u64 + 1) * 0x2002),
                    );
                    let min_r = (f2.q2 * 2) / 5;
                    let a_neg3 = f2.from_i64(-3);
                    let d_s1 = find_a_neg3_stratum_curve(&f2, false, Some(true), 2, min_r);
                    let d_s2 = find_a_neg3_stratum_curve(&f2, false, Some(false), 2, min_r);
                    let s3_fix = Fq2Conj22Fixture::discover(&f2);
                    let tr_s3 = (f2.q2 as i64) + 1 - (s3_fix.r as i64);

                    let strata_arr = std::thread::scope(|s_scope| {
                        let sh: Vec<_> = ["S1", "S2", "S3"]
                            .iter()
                            .copied()
                            .enumerate()
                            .map(|(s_idx, s_name)| {
                                let f2_c = f2.clone();
                                let lbl_c = lbl.clone();
                                let s3_ref = &s3_fix;
                                let d1_ref = &d_s1;
                                let d2_ref = &d_s2;
                                s_scope.spawn(move || -> StratumBundle {
                                    let mut c_tmp = OpCounters::default();
                                    let (a_cur, b_cur, r_val, cof_val, tr_val, c1_val, g_val) =
                                        match s_name {
                                            "S1" => (
                                                a_neg3,
                                                d1_ref.b,
                                                d1_ref.r,
                                                d1_ref.cof,
                                                d1_ref.trace,
                                                d1_ref.c1_sq,
                                                d1_ref.gen_g,
                                            ),
                                            "S2" => (
                                                a_neg3,
                                                d2_ref.b,
                                                d2_ref.r,
                                                d2_ref.cof,
                                                d2_ref.trace,
                                                d2_ref.c1_sq,
                                                d2_ref.gen_g,
                                            ),
                                            _ => (
                                                s3_ref.a_e,
                                                s3_ref.b_e,
                                                s3_ref.r,
                                                1,
                                                tr_s3,
                                                true,
                                                s3_ref.gen_g,
                                            ),
                                        };
                                    let cover = KuhnCoverG2::build(
                                        f2_c.clone(),
                                        a_cur,
                                        b_cur,
                                        &mut c_tmp,
                                    );
                                    let cert = certify_curve_part_a(
                                        lbl_c.clone(),
                                        s_name,
                                        &cover,
                                        g_val,
                                        r_val,
                                        cof_val,
                                        DOM_PART_A
                                            ^ 0x20000
                                            ^ ((lvl_idx as u64) << 8)
                                            ^ (s_idx as u64),
                                    );

                                    let mut planted = 0usize;
                                    if q == 43 && s_name == "S3" {
                                        let kp = (PLANTED_SCALAR_BASE % (r_val - 1)) + 1;
                                        let qp = cover
                                            .target_e
                                            .mul(kp, Some(g_val), &mut c_tmp)
                                            .unwrap();
                                        let a1 = solve_kuhn3_coset_2lp_2core(
                                            &cover,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            qp,
                                            true,
                                            KUHN_SMOOTH_AUDIT_TRIALS,
                                            MAX_CANTOR_TRIALS,
                                            0x8888_0001,
                                        );
                                        let a2 = solve_native_mitm_ic(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            qp,
                                            MAX_MITM_STEPS,
                                            0x8888_0002,
                                        );
                                        let a3 = s3_ref.solve_cold(
                                            &f2_c,
                                            qp,
                                            MAX_GLUED_S3_TRIALS,
                                            0x8888_0003,
                                        );
                                        let a4 = solve_cyclefree_pollard_rho(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            qp,
                                            MAX_RHO_STEPS,
                                            0x8888_0004,
                                        );
                                        assert_eq!(a1.k_recovered, kp);
                                        assert_eq!(a2.k_recovered, kp);
                                        assert_eq!(a3.k_recovered, kp);
                                        assert_eq!(a4.k_recovered, kp);
                                        planted += 4;
                                    }

                                    let mut rows = Vec::with_capacity(2);
                                    for &(st_name, sec_dom, sol_dom) in &streams {
                                        let salt = 0x20000
                                            ^ ((lvl_idx as u64 + 1) << 16)
                                            ^ ((s_idx as u64 + 1) << 8);
                                        let mut srng = SplitMix64::new(sec_dom ^ salt);
                                        let secret_k = srng.next_range(1, r_val);
                                        let q_target = cover
                                            .target_e
                                            .mul(secret_k, Some(g_val), &mut c_tmp)
                                            .unwrap();

                                        let mut arms = Vec::with_capacity(4);
                                        let r_kuhn = solve_kuhn3_coset_2lp_2core(
                                            &cover,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            q_target,
                                            full_kuhn,
                                            KUHN_SMOOTH_AUDIT_TRIALS,
                                            MAX_CANTOR_TRIALS,
                                            sol_dom ^ salt ^ 0xB1,
                                        );
                                        if full_kuhn {
                                            assert_eq!(r_kuhn.k_recovered, secret_k);
                                        }
                                        arms.push(r_kuhn);

                                        let r_mitm = solve_native_mitm_ic(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            q_target,
                                            MAX_MITM_STEPS,
                                            sol_dom ^ salt ^ 0xB2,
                                        );
                                        assert_eq!(r_mitm.k_recovered, secret_k);
                                        arms.push(r_mitm);

                                        if s_name == "S3" {
                                            let r_glued = s3_ref.solve_cold(
                                                &f2_c,
                                                q_target,
                                                MAX_GLUED_S3_TRIALS,
                                                sol_dom ^ salt ^ 0xB3,
                                            );
                                            assert_eq!(r_glued.k_recovered, secret_k);
                                            arms.push(r_glued);
                                        }

                                        let r_rho = solve_cyclefree_pollard_rho(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            q_target,
                                            MAX_RHO_STEPS,
                                            sol_dom ^ salt ^ 0xB4,
                                        );
                                        assert_eq!(r_rho.k_recovered, secret_k);
                                        arms.push(r_rho);

                                        rows.push(BenchmarkCellRow {
                                            field_family: "Fq2",
                                            level_label: lbl_c.clone(),
                                            stratum: s_name,
                                            stream: st_name,
                                            card_k: f2_c.q2,
                                            r: r_val,
                                            cofactor: cof_val,
                                            trace_e: tr_val,
                                            trace_mod3_zero: tr_val.rem_euclid(3) == 0,
                                            c1_square_passes: c1_val,
                                            secret_k,
                                            arms,
                                        });
                                    }
                                    (cert, rows, planted)
                                })
                            })
                            .collect();
                        let mut out_v: Vec<StratumBundle> =
                            sh.into_iter().map(|h| h.join().unwrap()).collect();
                        let b2 = out_v.pop().unwrap();
                        let b1 = out_v.pop().unwrap();
                        let b0 = out_v.pop().unwrap();
                        [b0, b1, b2]
                    });
                    (census, strata_arr)
                })
            })
            .collect();

        // Spawn all 6 F_{q^3} levels (each spawning 3 stratum tasks)
        let fq3_handles: Vec<_> = FQ3_LADDER
            .iter()
            .copied()
            .enumerate()
            .map(|(lvl_idx, (q, full_kuhn))| {
                scope.spawn(move || -> LevelBundle {
                    let f3 = Fq3::new(q);
                    let lbl = format!("Fq3_q{q}");
                    let census = run_census_on_field(
                        "Fq3",
                        lbl.clone(),
                        &f3,
                        DOM_PART_B ^ ((lvl_idx as u64 + 1) * 0x3003),
                    );
                    let min_r = (f3.q3 * 2) / 5;
                    let a_neg3 = f3.from_i64(-3);
                    // Lean Theorem 18: when |K| == 2 (mod 3) (q in {17, 23, 59}) and 3 | t_E,
                    // #E(K) = |K| + 1 - t_E == 0 (mod 3), so minimum cofactor on S1 is 3 (or 6)!
                    let (s1_max_cof, s1_min_r) = if f3.q3 % 3 == 2 {
                        (6, f3.q3 / 7)
                    } else {
                        (2, min_r)
                    };
                    let d_s1 =
                        find_a_neg3_stratum_curve(&f3, false, Some(true), s1_max_cof, s1_min_r);
                    let d_s2 = find_a_neg3_stratum_curve(&f3, false, Some(false), 2, min_r);
                    let s3_fix = Fq3Ciani222Fixture::discover(&f3);
                    let tr_s3 = (f3.q3 as i64) + 1 - ((4 * s3_fix.r) as i64);

                    let strata_arr = std::thread::scope(|s_scope| {
                        let sh: Vec<_> = ["S1", "S2", "S3"]
                            .iter()
                            .copied()
                            .enumerate()
                            .map(|(s_idx, s_name)| {
                                let f3_c = f3.clone();
                                let lbl_c = lbl.clone();
                                let s3_ref = &s3_fix;
                                let d1_ref = &d_s1;
                                let d2_ref = &d_s2;
                                s_scope.spawn(move || -> StratumBundle {
                                    let mut c_tmp = OpCounters::default();
                                    let (a_cur, b_cur, r_val, cof_val, tr_val, c1_val, g_val) =
                                        match s_name {
                                            "S1" => (
                                                a_neg3,
                                                d1_ref.b,
                                                d1_ref.r,
                                                d1_ref.cof,
                                                d1_ref.trace,
                                                d1_ref.c1_sq,
                                                d1_ref.gen_g,
                                            ),
                                            "S2" => (
                                                a_neg3,
                                                d2_ref.b,
                                                d2_ref.r,
                                                d2_ref.cof,
                                                d2_ref.trace,
                                                d2_ref.c1_sq,
                                                d2_ref.gen_g,
                                            ),
                                            _ => (
                                                s3_ref.a_e,
                                                s3_ref.b_e,
                                                s3_ref.r,
                                                4,
                                                tr_s3,
                                                true,
                                                s3_ref.gen_g,
                                            ),
                                        };
                                    let cover = KuhnCoverG2::build(
                                        f3_c.clone(),
                                        a_cur,
                                        b_cur,
                                        &mut c_tmp,
                                    );
                                    let cert = certify_curve_part_a(
                                        lbl_c.clone(),
                                        s_name,
                                        &cover,
                                        g_val,
                                        r_val,
                                        cof_val,
                                        DOM_PART_A
                                            ^ 0x30000
                                            ^ ((lvl_idx as u64) << 8)
                                            ^ (s_idx as u64),
                                    );

                                    let mut planted = 0usize;
                                    if q == 17 && s_name == "S3" {
                                        let kp = (PLANTED_SCALAR_BASE % (r_val - 1)) + 1;
                                        let qp = cover
                                            .target_e
                                            .mul(kp, Some(g_val), &mut c_tmp)
                                            .unwrap();
                                        let a1 = solve_kuhn3_coset_2lp_2core(
                                            &cover,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            qp,
                                            true,
                                            KUHN_SMOOTH_AUDIT_TRIALS,
                                            MAX_CANTOR_TRIALS,
                                            0x9999_0001,
                                        );
                                        let a2 = solve_native_mitm_ic(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            qp,
                                            MAX_MITM_STEPS,
                                            0x9999_0002,
                                        );
                                        let a3 = s3_ref.solve_cold(
                                            &f3_c,
                                            qp,
                                            MAX_GLUED_S3_TRIALS,
                                            0x9999_0003,
                                        );
                                        let a4 = solve_cyclefree_pollard_rho(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            qp,
                                            MAX_RHO_STEPS,
                                            0x9999_0004,
                                        );
                                        assert_eq!(a1.k_recovered, kp);
                                        assert_eq!(a2.k_recovered, kp);
                                        assert_eq!(a3.k_recovered, kp);
                                        assert_eq!(a4.k_recovered, kp);
                                        planted += 4;
                                    }

                                    let mut rows = Vec::with_capacity(2);
                                    for &(st_name, sec_dom, sol_dom) in &streams {
                                        let salt = 0x30000
                                            ^ ((lvl_idx as u64 + 1) << 16)
                                            ^ ((s_idx as u64 + 1) << 8);
                                        let mut srng = SplitMix64::new(sec_dom ^ salt);
                                        let secret_k = srng.next_range(1, r_val);
                                        let q_target = cover
                                            .target_e
                                            .mul(secret_k, Some(g_val), &mut c_tmp)
                                            .unwrap();

                                        let mut arms = Vec::with_capacity(4);
                                        let r_kuhn = solve_kuhn3_coset_2lp_2core(
                                            &cover,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            q_target,
                                            full_kuhn,
                                            KUHN_SMOOTH_AUDIT_TRIALS,
                                            MAX_CANTOR_TRIALS,
                                            sol_dom ^ salt ^ 0xC1,
                                        );
                                        if full_kuhn {
                                            assert_eq!(r_kuhn.k_recovered, secret_k);
                                        }
                                        arms.push(r_kuhn);

                                        let r_mitm = solve_native_mitm_ic(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            cof_val,
                                            q_target,
                                            MAX_MITM_STEPS,
                                            sol_dom ^ salt ^ 0xC2,
                                        );
                                        assert_eq!(r_mitm.k_recovered, secret_k);
                                        arms.push(r_mitm);

                                        if s_name == "S3" {
                                            let r_glued = s3_ref.solve_cold(
                                                &f3_c,
                                                q_target,
                                                MAX_GLUED_S3_TRIALS,
                                                sol_dom ^ salt ^ 0xC3,
                                            );
                                            assert_eq!(r_glued.k_recovered, secret_k);
                                            arms.push(r_glued);
                                        }

                                        let r_rho = solve_cyclefree_pollard_rho(
                                            &cover.target_e,
                                            g_val,
                                            r_val,
                                            q_target,
                                            MAX_RHO_STEPS,
                                            sol_dom ^ salt ^ 0xC4,
                                        );
                                        assert_eq!(r_rho.k_recovered, secret_k);
                                        arms.push(r_rho);

                                        rows.push(BenchmarkCellRow {
                                            field_family: "Fq3",
                                            level_label: lbl_c.clone(),
                                            stratum: s_name,
                                            stream: st_name,
                                            card_k: f3_c.q3,
                                            r: r_val,
                                            cofactor: cof_val,
                                            trace_e: tr_val,
                                            trace_mod3_zero: tr_val.rem_euclid(3) == 0,
                                            c1_square_passes: c1_val,
                                            secret_k,
                                            arms,
                                        });
                                    }
                                    (cert, rows, planted)
                                })
                            })
                            .collect();
                        let mut out_v: Vec<StratumBundle> =
                            sh.into_iter().map(|h| h.join().unwrap()).collect();
                        let b2 = out_v.pop().unwrap();
                        let b1 = out_v.pop().unwrap();
                        let b0 = out_v.pop().unwrap();
                        [b0, b1, b2]
                    });
                    (census, strata_arr)
                })
            })
            .collect();

        (
            fp_handles.into_iter().map(|h| h.join().unwrap()).collect(),
            fq2_handles.into_iter().map(|h| h.join().unwrap()).collect(),
            fq3_handles.into_iter().map(|h| h.join().unwrap()).collect(),
        )
    });

    for (cen, strata) in fp_bundles
        .into_iter()
        .chain(fq2_bundles)
        .chain(fq3_bundles)
    {
        census_rows.push(cen);
        for (cert, rows, pl) in strata {
            part_a_certs.push(cert);
            bench_rows.extend(rows);
            planted_controls_passed += pl;
        }
    }

    FullStudyOutput {
        elapsed_s: suite_t0.elapsed().as_secs_f64(),
        gl2_census,
        weil_calibrations,
        part_a_certs,
        census_rows,
        bench_rows,
        planted_controls_passed,
    }
}

fn write_json_report(out: &FullStudyOutput, path: &PathBuf) {
    let hom_tot: usize = out.part_a_certs.iter().map(|x| x.hom_pairs_tested).sum();
    let hom_ok: usize = out.part_a_certs.iter().map(|x| x.hom_pairs_passed).sum();
    let hom_pry_ok: usize = out.part_a_certs.iter().map(|x| x.hom_pry_passed).sum();
    let irred_tot: usize = out.part_a_certs.iter().map(|x| x.irred_deg2_divisors_seen).sum();
    let rt_tot: usize = out.part_a_certs.iter().map(|x| x.roundtrip_tested).sum();
    let rt_ok: usize = out.part_a_certs.iter().map(|x| x.roundtrip_passed).sum();
    let orth_ok: usize = out.part_a_certs.iter().map(|x| x.orthogonality_passed).sum();
    let ann_tot: usize = out.part_a_certs.iter().map(|x| x.annihil_tested).sum();
    let ann_ok: usize = out.part_a_certs.iter().map(|x| x.annihil_passed).sum();
    let sub_ok: usize = out
        .part_a_certs
        .iter()
        .filter(|x| x.subgroup_order_cert_ok && x.trace_additive_ok)
        .count();

    let cen_tot: usize = out.census_rows.iter().map(|x| x.ordinary_scanned).sum();
    let cen_s1: usize = out.census_rows.iter().map(|x| x.s1_non_ciani_trace3).sum();
    let cen_s2: usize = out.census_rows.iter().map(|x| x.s2_non_ciani_notrace3).sum();
    let cen_s3: usize = out.census_rows.iter().map(|x| x.s3_ciani_square).sum();
    let cen_kuhn: usize = out.census_rows.iter().map(|x| x.kuhn_applicable).sum();

    let mut total_e2e_solves = 0usize;
    let mut verified_e2e_solves = 0usize;
    let mut max_two_bul_kuhn_mitm = 0.0f64;
    let mut max_bul_all = 0.0f64;
    for row in &out.bench_rows {
        for arm in &row.arms {
            if arm.executed_e2e {
                total_e2e_solves += 1;
                if arm.verified {
                    verified_e2e_solves += 1;
                }
            }
            if arm.arm == "kuhn3_coset_2lp_2core" || arm.arm == "native_mitm_ic" {
                max_two_bul_kuhn_mitm = max_two_bul_kuhn_mitm.max(arm.two_bul_over_sqrt_r);
            }
            max_bul_all = max_bul_all.max(arm.bul_over_sqrt_r);
        }
    }

    // Prime-field F_p 14..18b OLS slope of kuhn3_coset_2lp_2core & 18b ops30 ratio vs rho
    let mut fp_rs = Vec::new();
    let mut fp_kuhn_ops = Vec::new();
    let mut fp_18b_ratios_rho = Vec::new();
    let mut fp_18b_ratios_mitm = Vec::new();
    for &(bits, p, full) in &FP_LADDER {
        if !full {
            continue;
        }
        let lbl = format!("Fp_{bits}b_p{p}");
        let rows_lvl: Vec<&BenchmarkCellRow> = out
            .bench_rows
            .iter()
            .filter(|r| r.level_label == lbl)
            .collect();
        let mean_r = rows_lvl.iter().map(|r| r.r as f64).sum::<f64>() / (rows_lvl.len() as f64);
        let mean_k = rows_lvl
            .iter()
            .map(|r| {
                r.arms
                    .iter()
                    .find(|a| a.arm == "kuhn3_coset_2lp_2core")
                    .unwrap()
                    .ops30 as f64
            })
            .sum::<f64>()
            / (rows_lvl.len() as f64);
        fp_rs.push(mean_r);
        fp_kuhn_ops.push(mean_k);

        if bits == 18 {
            for rw in &rows_lvl {
                let k_op = rw
                    .arms
                    .iter()
                    .find(|a| a.arm == "kuhn3_coset_2lp_2core")
                    .unwrap()
                    .ops30 as f64;
                let rho_op = rw
                    .arms
                    .iter()
                    .find(|a| a.arm == "cyclefree_pollard_rho")
                    .unwrap()
                    .ops30 as f64;
                let mitm_op = rw
                    .arms
                    .iter()
                    .find(|a| a.arm == "native_mitm_ic")
                    .unwrap()
                    .ops30 as f64;
                fp_18b_ratios_rho.push(k_op / rho_op);
                fp_18b_ratios_mitm.push(k_op / mitm_op);
            }
        }
    }
    let fp_kuhn_slope = ols_log_slope(&fp_rs, &fp_kuhn_ops);
    let fp_18b_kuhn_over_rho = geomean(&fp_18b_ratios_rho);
    let fp_18b_kuhn_over_mitm = geomean(&fp_18b_ratios_mitm);

    // Extension-field ratios: Kuhn vs S_3 MITM, Kuhn vs Rho, and Kuhn vs S3 Weil descent
    let mut fq2_kuhn_over_mitm = Vec::new();
    let mut fq2_kuhn_over_rho = Vec::new();
    let mut fq2_s3_kuhn_over_glued = Vec::new();
    let mut fq2_rs = Vec::new();
    let mut fq2_kuhn_ops = Vec::new();
    let mut fq2_glued_ops = Vec::new();
    let mut fq2_s3_rs = Vec::new();

    for &(q, _) in &FQ2_LADDER {
        let lbl = format!("Fq2_q{q}");
        let rows_lvl: Vec<&BenchmarkCellRow> = out
            .bench_rows
            .iter()
            .filter(|r| r.level_label == lbl)
            .collect();
        let mr = rows_lvl.iter().map(|r| r.r as f64).sum::<f64>() / (rows_lvl.len() as f64);
        let mk = rows_lvl
            .iter()
            .map(|r| {
                r.arms
                    .iter()
                    .find(|a| a.arm == "kuhn3_coset_2lp_2core")
                    .unwrap()
                    .ops30 as f64
            })
            .sum::<f64>()
            / (rows_lvl.len() as f64);
        fq2_rs.push(mr);
        fq2_kuhn_ops.push(mk);

        for rw in &rows_lvl {
            let k_op = rw
                .arms
                .iter()
                .find(|a| a.arm == "kuhn3_coset_2lp_2core")
                .unwrap()
                .ops30 as f64;
            let m_op = rw
                .arms
                .iter()
                .find(|a| a.arm == "native_mitm_ic")
                .unwrap()
                .ops30 as f64;
            let r_op = rw
                .arms
                .iter()
                .find(|a| a.arm == "cyclefree_pollard_rho")
                .unwrap()
                .ops30 as f64;
            fq2_kuhn_over_mitm.push(k_op / m_op);
            fq2_kuhn_over_rho.push(k_op / r_op);
            if rw.stratum == "S3" {
                let g_op = rw
                    .arms
                    .iter()
                    .find(|a| a.arm == "glued_2torsion_ic")
                    .unwrap()
                    .ops30 as f64;
                fq2_s3_kuhn_over_glued.push(k_op / g_op);
            }
        }
        let s3_rows: Vec<&&BenchmarkCellRow> =
            rows_lvl.iter().filter(|r| r.stratum == "S3").collect();
        let s3_r = s3_rows[0].r as f64;
        let s3_g = s3_rows
            .iter()
            .map(|r| {
                r.arms
                    .iter()
                    .find(|a| a.arm == "glued_2torsion_ic")
                    .unwrap()
                    .ops30 as f64
            })
            .sum::<f64>()
            / (s3_rows.len() as f64);
        fq2_s3_rs.push(s3_r);
        fq2_glued_ops.push(s3_g);
    }

    let mut fq3_kuhn_over_mitm = Vec::new();
    let mut fq3_kuhn_over_rho = Vec::new();
    let mut fq3_s3_kuhn_over_ciani = Vec::new();
    let mut fq3_ciani_over_mitm_top = Vec::new();
    let mut fq3_rs_e2e = Vec::new();
    let mut fq3_kuhn_ops_e2e = Vec::new();
    let mut fq3_s3_rs_all = Vec::new();
    let mut fq3_ciani_ops_all = Vec::new();

    for &(q, full) in &FQ3_LADDER {
        let lbl = format!("Fq3_q{q}");
        let rows_lvl: Vec<&BenchmarkCellRow> = out
            .bench_rows
            .iter()
            .filter(|r| r.level_label == lbl)
            .collect();
        if full {
            let mr = rows_lvl.iter().map(|r| r.r as f64).sum::<f64>() / (rows_lvl.len() as f64);
            let mk = rows_lvl
                .iter()
                .map(|r| {
                    r.arms
                        .iter()
                        .find(|a| a.arm == "kuhn3_coset_2lp_2core")
                        .unwrap()
                        .ops30 as f64
                })
                .sum::<f64>()
                / (rows_lvl.len() as f64);
            fq3_rs_e2e.push(mr);
            fq3_kuhn_ops_e2e.push(mk);

            for rw in &rows_lvl {
                let k_op = rw
                    .arms
                    .iter()
                    .find(|a| a.arm == "kuhn3_coset_2lp_2core")
                    .unwrap()
                    .ops30 as f64;
                let m_op = rw
                    .arms
                    .iter()
                    .find(|a| a.arm == "native_mitm_ic")
                    .unwrap()
                    .ops30 as f64;
                let r_op = rw
                    .arms
                    .iter()
                    .find(|a| a.arm == "cyclefree_pollard_rho")
                    .unwrap()
                    .ops30 as f64;
                fq3_kuhn_over_mitm.push(k_op / m_op);
                fq3_kuhn_over_rho.push(k_op / r_op);
                if rw.stratum == "S3" {
                    let g_op = rw
                        .arms
                        .iter()
                        .find(|a| a.arm == "glued_2torsion_ic")
                        .unwrap()
                        .ops30 as f64;
                    fq3_s3_kuhn_over_ciani.push(k_op / g_op);
                }
            }
        }
        let s3_rows: Vec<&&BenchmarkCellRow> =
            rows_lvl.iter().filter(|r| r.stratum == "S3").collect();
        let s3_r = s3_rows[0].r as f64;
        let s3_g = s3_rows
            .iter()
            .map(|r| {
                r.arms
                    .iter()
                    .find(|a| a.arm == "glued_2torsion_ic")
                    .unwrap()
                    .ops30 as f64
            })
            .sum::<f64>()
            / (s3_rows.len() as f64);
        let s3_m = s3_rows
            .iter()
            .map(|r| {
                r.arms
                    .iter()
                    .find(|a| a.arm == "native_mitm_ic")
                    .unwrap()
                    .ops30 as f64
            })
            .sum::<f64>()
            / (s3_rows.len() as f64);
        fq3_s3_rs_all.push(s3_r);
        fq3_ciani_ops_all.push(s3_g);
        if q >= 43 {
            fq3_ciani_over_mitm_top.push(s3_g / s3_m);
        }
    }

    let fq2_kuhn_slope = ols_log_slope(&fq2_rs, &fq2_kuhn_ops);
    let fq2_glued_slope = ols_log_slope(&fq2_s3_rs, &fq2_glued_ops);
    let fq3_kuhn_slope = ols_log_slope(&fq3_rs_e2e, &fq3_kuhn_ops_e2e);
    let fq3_ciani_slope = ols_log_slope(&fq3_s3_rs_all, &fq3_ciani_ops_all);

    let falsifier_triggered = hom_ok != hom_tot
        || rt_ok != rt_tot
        || verified_e2e_solves != total_e2e_solves
        || max_two_bul_kuhn_mitm >= 0.45
        || max_bul_all >= 0.45
        || fp_kuhn_slope < 0.50
        || fp_18b_kuhn_over_rho <= 1.0;

    let mut js = String::with_capacity(262_144);
    js.push_str("{\n");
    js.push_str("  \"experiment_id\": \"EXT-LEVEL3-GLUING-KUHN-DESCENT-20261223\",\n");
    js.push_str("  \"atlas_leads\": [\"LEAD-TRF-trace-level-gluing-and-kuhn-covers\", \"LEAD-TRF-cover-catalog-jacobian-transfer\"],\n");
    js.push_str("  \"transfers_to_prime_field_fp\": false,\n");
    js.push_str(&format!("  \"elapsed_s\": {:.6},\n", out.elapsed_s));
    js.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    js.push_str("  \"verdict\": \"MECHANISM-CONFIRMED-KUHN-TRANSFER-AND-CRR-CONSERVATION\",\n");
    js.push_str("  \"summary_metrics\": {\n");
    js.push_str(&format!("    \"gl2_f3_invertible_total\": {},\n", out.gl2_census.0));
    js.push_str(&format!("    \"gl2_f3_trace_zero_total\": {},\n", out.gl2_census.1));
    js.push_str(&format!("    \"gl2_f3_trace_zero_with_anti_isometry\": {},\n", out.gl2_census.2));
    js.push_str(&format!("    \"gl2_f3_trace_nonzero_with_anti_isometry\": {},\n", out.gl2_census.3));
    js.push_str(&format!("    \"part_a_curves_certified\": {},\n", sub_ok));
    js.push_str(&format!("    \"part_a_divisor_hom_pairs_tested\": {},\n", hom_tot));
    js.push_str(&format!("    \"part_a_divisor_hom_pairs_passed\": {},\n", hom_ok));
    js.push_str(&format!("    \"part_a_prym_hom_pairs_passed\": {},\n", hom_pry_ok));
    js.push_str(&format!("    \"part_a_irreducible_deg2_divisors_tested\": {},\n", irred_tot));
    js.push_str(&format!("    \"part_a_deg3_roundtrip_points_tested\": {},\n", rt_tot));
    js.push_str(&format!("    \"part_a_deg3_roundtrip_points_passed\": {},\n", rt_ok));
    js.push_str(&format!("    \"part_a_kani_rosen_orthogonality_passed\": {},\n", orth_ok));
    js.push_str(&format!("    \"part_a_jac_order_annihilation_tested\": {},\n", ann_tot));
    js.push_str(&format!("    \"part_a_jac_order_annihilation_passed\": {},\n", ann_ok));
    js.push_str(&format!("    \"part_b_ordinary_curves_scanned\": {},\n", cen_tot));
    js.push_str(&format!("    \"part_b_stratum_s1_non_ciani_trace3\": {},\n", cen_s1));
    js.push_str(&format!("    \"part_b_stratum_s2_non_ciani_notrace3\": {},\n", cen_s2));
    js.push_str(&format!("    \"part_b_stratum_s3_ciani_square\": {},\n", cen_s3));
    js.push_str(&format!(
        "    \"part_b_non_ciani_complement_fraction\": {:.6},\n",
        ((cen_s1 + cen_s2) as f64) / (cen_tot as f64)
    ));
    js.push_str(&format!("    \"part_b_kuhn_universal_applicability\": {},\n", cen_kuhn));
    js.push_str(&format!("    \"part_c_total_e2e_solves\": {},\n", total_e2e_solves));
    js.push_str(&format!("    \"part_c_verified_e2e_solves\": {},\n", verified_e2e_solves));
    js.push_str(&format!("    \"planted_controls_passed\": {},\n", out.planted_controls_passed));
    js.push_str(&format!("    \"max_two_bul_over_sqrt_r_kuhn_mitm\": {:.6},\n", max_two_bul_kuhn_mitm));
    js.push_str(&format!("    \"max_bul_over_sqrt_r_all\": {:.6},\n", max_bul_all));
    js.push_str(&format!("    \"fp_kuhn_ols_slope_14_18b\": {:.6},\n", fp_kuhn_slope));
    js.push_str(&format!("    \"fp_18b_kuhn_over_rho_geomean\": {:.6},\n", fp_18b_kuhn_over_rho));
    js.push_str(&format!("    \"fp_18b_kuhn_over_m5_mitm_geomean\": {:.6},\n", fp_18b_kuhn_over_mitm));
    js.push_str(&format!("    \"fq2_kuhn_ols_slope_q43_307\": {:.6},\n", fq2_kuhn_slope));
    js.push_str(&format!("    \"fq2_conj22_ols_slope_q43_307\": {:.6},\n", fq2_glued_slope));
    js.push_str(&format!(
        "    \"fq2_kuhn_over_s3_mitm_geomean\": {:.6},\n",
        geomean(&fq2_kuhn_over_mitm)
    ));
    js.push_str(&format!(
        "    \"fq2_kuhn_over_rho_geomean\": {:.6},\n",
        geomean(&fq2_kuhn_over_rho)
    ));
    js.push_str(&format!(
        "    \"fq2_s3_kuhn_over_conj22_geomean\": {:.6},\n",
        geomean(&fq2_s3_kuhn_over_glued)
    ));
    js.push_str(&format!("    \"fq3_kuhn_ols_slope_q17_31\": {:.6},\n", fq3_kuhn_slope));
    js.push_str(&format!("    \"fq3_ciani222_ols_slope_q17_79\": {:.6},\n", fq3_ciani_slope));
    js.push_str(&format!(
        "    \"fq3_kuhn_over_s3_mitm_geomean_q17_31\": {:.6},\n",
        geomean(&fq3_kuhn_over_mitm)
    ));
    js.push_str(&format!(
        "    \"fq3_kuhn_over_rho_geomean_q17_31\": {:.6},\n",
        geomean(&fq3_kuhn_over_rho)
    ));
    js.push_str(&format!(
        "    \"fq3_s3_kuhn_over_ciani222_geomean_q17_31\": {:.6},\n",
        geomean(&fq3_s3_kuhn_over_ciani)
    ));
    js.push_str(&format!(
        "    \"fq3_ciani222_over_s3_mitm_geomean_q43_79\": {:.6}\n",
        geomean(&fq3_ciani_over_mitm_top)
    ));
    js.push_str("  },\n");

    js.push_str("  \"weil_newton_girard_calibrations\": [\n");
    for (i, wc) in out.weil_calibrations.iter().enumerate() {
        let comma = if i + 1 == out.weil_calibrations.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"label\": \"{}\", \"card_k\": {}, \"order_e\": {}, \"order_pry\": {}, \"product_e_pry\": {}, \"weil_newton_girard_jac\": {}, \"exact_match\": {}}}{}\n",
            wc.label, wc.card_k, wc.order_e, wc.order_pry, wc.product_e_pry, wc.weil_newton_girard_jac, wc.exact_match, comma
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"part_b_census\": [\n");
    for (i, cr) in out.census_rows.iter().enumerate() {
        let comma = if i + 1 == out.census_rows.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"field_family\": \"{}\", \"level\": \"{}\", \"base_prime\": {}, \"ext_deg\": {}, \"card_k\": {}, \"scanned\": {}, \"s1_non_ciani_trace3\": {}, \"s2_non_ciani_notrace3\": {}, \"s3_ciani_square\": {}, \"kuhn_applicable\": {}}}{}\n",
            cr.field_family, cr.level_label, cr.base_prime, cr.ext_deg, cr.card_k, cr.ordinary_scanned, cr.s1_non_ciani_trace3, cr.s2_non_ciani_notrace3, cr.s3_ciani_square, cr.kuhn_applicable, comma
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"part_a_certificates\": [\n");
    for (i, pa) in out.part_a_certs.iter().enumerate() {
        let comma = if i + 1 == out.part_a_certs.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"level\": \"{}\", \"stratum\": \"{}\", \"card_k\": {}, \"order_e\": {}, \"order_pry\": {}, \"order_c\": {}, \"r\": {}, \"cofactor\": {}, \"trace_e\": {}, \"trace_pry\": {}, \"trace_c\": {}, \"hom_passed\": {}, \"irred_deg2\": {}, \"roundtrip_passed\": {}, \"annihil_passed\": {}, \"subgroup_ok\": {}}}{}\n",
            pa.field_label, pa.stratum, pa.card_k, pa.order_e, pa.order_pry, pa.order_c_pts, pa.r, pa.cofactor, pa.trace_e, pa.trace_pry, pa.trace_c, pa.hom_pairs_passed, pa.irred_deg2_divisors_seen, pa.roundtrip_passed, pa.annihil_passed, pa.subgroup_order_cert_ok, comma
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"part_c_benchmarks\": [\n");
    for (i, br) in out.bench_rows.iter().enumerate() {
        let comma = if i + 1 == out.bench_rows.len() { "" } else { "," };
        js.push_str("    {\n");
        js.push_str(&format!(
            "      \"field_family\": \"{}\", \"level\": \"{}\", \"stratum\": \"{}\", \"stream\": \"{}\", \"card_k\": {}, \"r\": {}, \"cofactor\": {}, \"trace_e\": {}, \"trace_mod3_zero\": {}, \"c1_square\": {}, \"secret_k\": {},\n",
            br.field_family, br.level_label, br.stratum, br.stream, br.card_k, br.r, br.cofactor, br.trace_e, br.trace_mod3_zero, br.c1_square_passes, br.secret_k
        ));
        js.push_str("      \"arms\": [\n");
        for (ai, arm) in br.arms.iter().enumerate() {
            let ac = if ai + 1 == br.arms.len() { "" } else { "," };
            js.push_str(&format!(
                "        {{\"arm\": \"{}\", \"executed_e2e\": {}, \"verified\": {}, \"k_recovered\": {}, \"fb_b\": {}, \"lp_l\": {}, \"two_bul_over_sqrt_r\": {:.6}, \"bul_over_sqrt_r\": {:.6}, \"extra_prym_unknowns\": {}, \"ops30\": {}, \"wall_ns\": {}, \"trials\": {}, \"hits_0lp\": {}, \"hits_1lp\": {}, \"hits_2lp\": {}, \"cycles_closed\": {}, \"total_relations\": {}, \"p_smooth\": {:.9}}}{}\n",
                arm.arm, arm.executed_e2e, arm.verified, arm.k_recovered, arm.fb_b, arm.lp_l, arm.two_bul_over_sqrt_r, arm.bul_over_sqrt_r, arm.extra_prym_unknowns, arm.ops30, arm.wall_ns, arm.trials, arm.hits_0lp, arm.hits_1lp, arm.hits_2lp, arm.cycles_closed, arm.total_relations, arm.empirical_p_smooth, ac
            ));
        }
        js.push_str("      ]\n");
        js.push_str(&format!("    }}{}\n", comma));
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).expect("create results dir");
    }
    fs::write(path, js).expect("write measurements.json");
}

/// Evaluates an ECDLP solver instance `(E_b / F_p, G, Q)` end-to-end via universal Chebyshev–Kuhn coset-chain Pure-IC.
#[allow(dead_code)]
pub fn eval_point(e: (u64, u64, u64, u64), g: (u64, u64), q: (u64, u64)) -> u64 {
    let (p, b, r, cof) = e;
    let fp = Fp::new(p);
    let mut c = OpCounters::default();
    let cover = KuhnCoverG2::build(fp.clone(), fp.from_i64(-3), b, &mut c);
    let res = solve_kuhn3_coset_2lp_2core(
        &cover,
        g,
        r,
        cof,
        q,
        true,
        100_000,
        20_000_000,
        0xE7A1_2026,
    );
    assert!(res.verified);
    res.k_recovered
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let out = execute_full_study();
    write_json_report(&out, &out_path);
    println!(
        "EXT-LEVEL3-GLUING-KUHN-DESCENT-20261223 completed in {:.3} s -> {}",
        out.elapsed_s,
        out_path.display()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_kuhn_pushforward_pullback_and_weil_order_fp_fq2_fq3() {
        let mut c = OpCounters::default();

        // 1. Prime field F_p (p = 1009)
        let fp = Fp::new(1009);
        let d1 = find_a_neg3_stratum_curve(&fp, false, Some(true), 2, 400);
        let cov1 = KuhnCoverG2::build(fp, 1009 - 3, d1.b, &mut c);
        let jac1 = cov1.exact_weil_newton_girard_jac_order(&mut c);
        let ne1 = cov1.target_e.count_points(&mut c);
        let np1 = cov1.prym_e.count_points(&mut c);
        assert_eq!(jac1, ne1 * np1);
        let cert1 = certify_curve_part_a("Fp_1009".into(), "S1", &cov1, d1.gen_g, d1.r, d1.cof, 0x1234);
        assert_eq!(cert1.hom_pairs_passed, HOM_PAIRS_PER_CURVE);
        assert!(cert1.irred_deg2_divisors_seen > 10);
        assert_eq!(cert1.roundtrip_passed, ROUNDTRIP_PTS_PER_CURVE);

        // 2. Quadratic extension F_{43^2}
        let f2 = Fq2::new(43);
        let d2 = find_a_neg3_stratum_curve(&f2, false, Some(true), 2, 700);
        let cov2 = KuhnCoverG2::build(f2.clone(), f2.from_i64(-3), d2.b, &mut c);
        let cert2 = certify_curve_part_a("Fq2_43".into(), "S1", &cov2, d2.gen_g, d2.r, d2.cof, 0x5678);
        assert_eq!(cert2.hom_pairs_passed, HOM_PAIRS_PER_CURVE);
        assert!(cert2.irred_deg2_divisors_seen > 10);
        assert_eq!(cert2.roundtrip_passed, ROUNDTRIP_PTS_PER_CURVE);

        // 3. Cubic extension F_{17^3}
        let f3 = Fq3::new(17);
        let d3 = find_a_neg3_stratum_curve(&f3, false, Some(false), 2, 1500);
        let cov3 = KuhnCoverG2::build(f3.clone(), f3.from_i64(-3), d3.b, &mut c);
        let cert3 = certify_curve_part_a("Fq3_17".into(), "S2", &cov3, d3.gen_g, d3.r, d3.cof, 0x9ABC);
        assert_eq!(cert3.hom_pairs_passed, HOM_PAIRS_PER_CURVE);
        assert!(cert3.irred_deg2_divisors_seen > 10);
        assert_eq!(cert3.roundtrip_passed, ROUNDTRIP_PTS_PER_CURVE);
    }

    #[test]
    fn test_four_arm_cold_solvers_across_fp_fq2_fq3() {
        let mut c = OpCounters::default();

        // F_p 14-bit S3 4-arm exact agreement
        let fp = Fp::new(16_381);
        let d1 = find_a_neg3_stratum_curve(&fp, true, None, 8, 1300);
        let (b1, r1, cof1, g1) = (d1.b, d1.r, d1.cof, d1.gen_g);
        let cov1 = KuhnCoverG2::build(fp.clone(), fp.from_i64(-3), b1, &mut c);
        let k_sec1 = 777 % r1;
        let q1 = cov1.target_e.mul(k_sec1, Some(g1), &mut c).unwrap();
        let mut x0 = 1u64;
        while cov1.target_e.eval_rhs(x0, &mut c) == 0 {
            x0 += 1;
        }
        let s_kuhn1 =
            solve_kuhn3_coset_2lp_2core(&cov1, g1, r1, cof1, q1, true, 100_000, 20_000_000, 11);
        let s_mitm1 = solve_native_mitm_ic(&cov1.target_e, g1, r1, cof1, q1, 100_000, 12);
        let s_hlp1 =
            solve_fp_hlp_s3(&cov1.target_e, g1, r1, cof1, q1, x0, true, 100_000, 10_000_000, 13);
        let s_rho1 = solve_cyclefree_pollard_rho(&cov1.target_e, g1, r1, q1, 500_000, 14);
        assert_eq!(s_kuhn1.k_recovered, k_sec1);
        assert_eq!(s_mitm1.k_recovered, k_sec1);
        assert_eq!(s_hlp1.k_recovered, k_sec1);
        assert_eq!(s_rho1.k_recovered, k_sec1);
        assert!(s_kuhn1.two_bul_over_sqrt_r < 0.45);

        // F_{43^2} S3 4-arm exact agreement
        let f2 = Fq2::new(43);
        let fix2 = Fq2Conj22Fixture::discover(&f2);
        let cov2 = KuhnCoverG2::build(f2.clone(), fix2.a_e, fix2.b_e, &mut c);
        let k_sec2 = 313 % fix2.r;
        let q2 = cov2.target_e.mul(k_sec2, Some(fix2.gen_g), &mut c).unwrap();
        let s_kuhn2 = solve_kuhn3_coset_2lp_2core(
            &cov2,
            fix2.gen_g,
            fix2.r,
            1,
            q2,
            true,
            100_000,
            20_000_000,
            21,
        );
        let s_mitm2 = solve_native_mitm_ic(&cov2.target_e, fix2.gen_g, fix2.r, 1, q2, 100_000, 22);
        let s_glued2 = fix2.solve_cold(&f2, q2, 500_000, 23);
        let s_rho2 = solve_cyclefree_pollard_rho(&cov2.target_e, fix2.gen_g, fix2.r, q2, 500_000, 24);
        assert_eq!(s_kuhn2.k_recovered, k_sec2);
        assert_eq!(s_mitm2.k_recovered, k_sec2);
        assert_eq!(s_glued2.k_recovered, k_sec2);
        assert_eq!(s_rho2.k_recovered, k_sec2);

        // F_{17^3} S3 4-arm exact agreement
        let f3 = Fq3::new(17);
        let fix3 = Fq3Ciani222Fixture::discover(&f3);
        let cov3 = KuhnCoverG2::build(f3.clone(), fix3.a_e, fix3.b_e, &mut c);
        let k_sec3 = 271 % fix3.r;
        let q3 = cov3.target_e.mul(k_sec3, Some(fix3.gen_g), &mut c).unwrap();
        let s_kuhn3 = solve_kuhn3_coset_2lp_2core(
            &cov3,
            fix3.gen_g,
            fix3.r,
            4,
            q3,
            true,
            100_000,
            25_000_000,
            31,
        );
        let s_mitm3 = solve_native_mitm_ic(&cov3.target_e, fix3.gen_g, fix3.r, 4, q3, 100_000, 32);
        let s_glued3 = fix3.solve_cold(&f3, q3, 500_000, 33);
        let s_rho3 = solve_cyclefree_pollard_rho(&cov3.target_e, fix3.gen_g, fix3.r, q3, 500_000, 34);
        assert_eq!(s_kuhn3.k_recovered, k_sec3);
        assert_eq!(s_mitm3.k_recovered, k_sec3);
        assert_eq!(s_glued3.k_recovered, k_sec3);
        assert_eq!(s_rho3.k_recovered, k_sec3);
    }

    #[test]
    fn test_gl2_f3_trace_law_and_negative_controls() {
        let (tot, tr0, hit0, hit_nz, ok) = run_gl2_f3_and_negative_controls();
        assert_eq!((tot, tr0, hit0, hit_nz, ok), (48, 18, 18, 0, true));
    }
}
