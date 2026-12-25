#![forbid(unsafe_code)]

//! Main runner & unit tests for NONKUMMER-ARTIN-SCHREIER-COVERS-20261225.
//! Executes Panel 1 (60 non-Kummer cyclic ell-covers), Panel 2 (48 wild Artin-Schreier
//! and Weil-descent Galois-closed covers), and Panel 3 (exact pushforward checks + 480
//! cold verified E2E solves across F_p and F_{3^n}/F_{5^n}), writing canonical JSON.

mod ec;
mod field;
mod panel1;
mod panel2;
mod panel3;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn fmt_i128_vec(v: &[i128]) -> String {
    let inner: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", inner.join(", "))
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            i += 1;
        }
    }

    let t_start = Instant::now();

    // Run Panels 1, 2, 3 concurrently using zero-dep std::thread::scope (100% deterministic seeds)
    let (p1_res, p2_res, p3_res) = std::thread::scope(|s| {
        let h1 = s.spawn(|| {
            let t0 = Instant::now();
            let r = panel1::run_panel1(2026122531);
            (r, t0.elapsed().as_secs_f64())
        });
        let h2 = s.spawn(|| {
            let t0 = Instant::now();
            let r = panel2::run_panel2(2026122532);
            (r, t0.elapsed().as_secs_f64())
        });
        let h3 = s.spawn(|| {
            let t0 = Instant::now();
            let r = panel3::run_panel3(
                2026122533,
                2026122534,
                2026122535,
                2026122536,
                2026122537,
                2026122538,
            );
            (r, t0.elapsed().as_secs_f64())
        });
        (h1.join().unwrap(), h2.join().unwrap(), h3.join().unwrap())
    });
    let (p1_records, t_p1) = p1_res;
    let (p2_records, t_p2) = p2_res;
    let (p3, t_p3) = p3_res;
    let elapsed_s = t_start.elapsed().as_secs_f64();

    // Panel 1 aggregates
    let p1_total = p1_records.len();
    let p1_exact = p1_records
        .iter()
        .filter(|r| r.rh_match && r.palindrome_ok && r.le_divides_lc && r.direct_count_ok)
        .count();
    let p1_noniso: Vec<&panel1::Panel1Record> =
        p1_records.iter().filter(|r| r.ramification_r > 0).collect();
    let p1_min_noniso_g = p1_noniso
        .iter()
        .map(|r| r.measured_genus)
        .min()
        .unwrap_or(0);
    let p1_genus2_count = p1_noniso.iter().filter(|r| r.measured_genus == 2).count();
    let p1_flex_isogenies = p1_records.iter().filter(|r| r.is_unramified_isogeny).count();
    let p1_falsifier = p1_exact != p1_total
        || p1_noniso.iter().any(|r| r.measured_genus < r.ell)
        || p1_genus2_count > 0;

    // Panel 2 aggregates
    let p2_total = p2_records.len();
    let p2_exact = p2_records
        .iter()
        .filter(|r| {
            r.hasse_arf_match
                && r.deuring_shafarevich_match
                && r.palindrome_ok
                && r.le_divides_lc
                && r.direct_count_ok
        })
        .count();
    let p2_ramified_min_g = p2_records
        .iter()
        .filter(|r| r.reduced_jump_m > 0)
        .map(|r| r.measured_genus)
        .min()
        .unwrap_or(0);
    let p2_xline_violation = p2_records.iter().any(|r| {
        r.family.starts_with("xline") && r.measured_genus < 1 + 3 * (r.p as usize - 1) / 2
    });
    let p2_weil_violation = p2_records
        .iter()
        .any(|r| r.m_as >= 2 && r.measured_genus <= r.m_as);
    let p2_falsifier = p2_exact != p2_total || p2_xline_violation || p2_weil_violation;

    // Panel 3 aggregates
    let p3_min_fp_ratio = p3
        .fp_rows
        .iter()
        .map(|r| r.cover_vs_rho_ops30_ratio)
        .fold(f64::INFINITY, f64::min);
    let p3_max_fp_ratio = p3
        .fp_rows
        .iter()
        .map(|r| r.cover_vs_rho_ops30_ratio)
        .fold(0.0f64, f64::max);
    let p3_18b_ratio = p3
        .fp_rows
        .last()
        .map(|r| r.cover_vs_rho_ops30_ratio)
        .unwrap_or(0.0);
    let p3_largest_f3n = p3.ext_rows.iter().find(|r| r.p == 3 && r.n == 7).unwrap();
    let p3_largest_f5n = p3.ext_rows.iter().find(|r| r.p == 5 && r.n == 5).unwrap();
    let p3_falsifier = p3.total_verified != p3.total_solves
        || p3.rho_aa_max_drift != 0
        || p3.pushforward_fp_passed != p3.pushforward_fp_checks
        || p3.pushforward_as_passed != p3.pushforward_as_checks
        || p3_18b_ratio < 1.0
        || (p3_largest_f3n.as_ic_vs_rho_ops30_ratio < 1.0
            && p3_largest_f3n.as_ic_vs_mitm_ops30_ratio < 1.0)
        || (p3_largest_f5n.as_ic_vs_rho_ops30_ratio < 1.0
            && p3_largest_f5n.as_ic_vs_mitm_ops30_ratio < 1.0);

    let falsifier_triggered = p1_falsifier || p2_falsifier || p3_falsifier;
    let transfers_to_prime_field_fp = false;

    // Serialize canonical JSON cleanly (zero external dependencies)
    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    json.push_str("  \"experiment\": \"NONKUMMER-ARTIN-SCHREIER-COVERS-20261225\",\n");
    json.push_str("  \"atlas_leads\": [\"LEAD-TRF-small-genus-cover-general\", \"LEAD-TRF-odd-prime-ghs-cover-floor\"],\n");
    json.push_str(&format!("  \"elapsed_s\": {:.6},\n", elapsed_s));
    json.push_str(&format!("  \"panel1_elapsed_s\": {:.6},\n", t_p1));
    json.push_str(&format!("  \"panel2_elapsed_s\": {:.6},\n", t_p2));
    json.push_str(&format!("  \"panel3_elapsed_s\": {:.6},\n", t_p3));
    json.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    json.push_str(&format!("  \"panel1_falsifier\": {},\n", p1_falsifier));
    json.push_str(&format!("  \"panel2_falsifier\": {},\n", p2_falsifier));
    json.push_str(&format!("  \"panel3_falsifier\": {},\n", p3_falsifier));
    json.push_str(&format!("  \"transfers_to_prime_field_fp\": {},\n", transfers_to_prime_field_fp));

    // Top-level summary metrics
    json.push_str(&format!("  \"panel1_total_covers\": {},\n", p1_total));
    json.push_str(&format!("  \"panel1_exact_matches\": {},\n", p1_exact));
    json.push_str(&format!(
        "  \"panel1_exact_match_rate\": {:.6},\n",
        p1_exact as f64 / p1_total as f64
    ));
    json.push_str(&format!("  \"panel1_nonisogeny_covers\": {},\n", p1_noniso.len()));
    json.push_str(&format!("  \"panel1_min_nonisogeny_genus\": {},\n", p1_min_noniso_g));
    json.push_str(&format!("  \"panel1_genus2_count\": {},\n", p1_genus2_count));
    json.push_str(&format!("  \"panel1_flex_isogenies\": {},\n", p1_flex_isogenies));

    json.push_str(&format!("  \"panel2_total_covers\": {},\n", p2_total));
    json.push_str(&format!("  \"panel2_exact_matches\": {},\n", p2_exact));
    json.push_str(&format!(
        "  \"panel2_exact_match_rate\": {:.6},\n",
        p2_exact as f64 / p2_total as f64
    ));
    json.push_str(&format!("  \"panel2_ramified_min_genus\": {},\n", p2_ramified_min_g));

    json.push_str(&format!("  \"panel3_pushforward_fp_checks\": {},\n", p3.pushforward_fp_checks));
    json.push_str(&format!("  \"panel3_pushforward_fp_passed\": {},\n", p3.pushforward_fp_passed));
    json.push_str(&format!("  \"panel3_pushforward_as_checks\": {},\n", p3.pushforward_as_checks));
    json.push_str(&format!("  \"panel3_pushforward_as_passed\": {},\n", p3.pushforward_as_passed));
    json.push_str(&format!(
        "  \"panel3_pushforward_total_checks\": {},\n",
        p3.pushforward_fp_checks + p3.pushforward_as_checks
    ));
    json.push_str(&format!(
        "  \"panel3_pushforward_total_passed\": {},\n",
        p3.pushforward_fp_passed + p3.pushforward_as_passed
    ));
    json.push_str(&format!("  \"panel3_total_solves\": {},\n", p3.total_solves));
    json.push_str(&format!("  \"panel3_total_verified\": {},\n", p3.total_verified));
    json.push_str(&format!(
        "  \"panel3_exact_solve_rate\": {:.6},\n",
        p3.total_verified as f64 / p3.total_solves as f64
    ));
    json.push_str(&format!("  \"panel3_rho_aa_max_drift\": {},\n", p3.rho_aa_max_drift));
    json.push_str(&format!("  \"panel3_min_fp_cover_vs_rho_ops30\": {:.6},\n", p3_min_fp_ratio));
    json.push_str(&format!("  \"panel3_max_fp_cover_vs_rho_ops30\": {:.6},\n", p3_max_fp_ratio));
    json.push_str(&format!("  \"panel3_fp_18b_cover_vs_rho_ops30\": {:.6},\n", p3_18b_ratio));

    // Panel 1 detailed records
    json.push_str("  \"panel1_records\": [\n");
    for (idx, r) in p1_records.iter().enumerate() {
        let comma = if idx + 1 < p1_records.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"id\": \"{}\", \"subpanel\": \"{}\", \"p\": {}, \"ext_deg\": {}, \"q\": {}, \"ell\": {}, \"fn_space\": \"{}\", \"config\": \"{}\", \"ramification_r\": {}, \"o_unramified\": {}, \"expected_genus\": {}, \"measured_genus\": {}, \"rh_match\": {}, \"palindrome_ok\": {}, \"le_divides_lc\": {}, \"direct_count_ok\": {}, \"is_unramified_isogeny\": {}, \"n_e_1\": {}, \"n_c_1\": {}, \"l_e\": {}, \"l_c\": {}}}{}\n",
            r.id,
            r.subpanel,
            r.p,
            r.ext_deg,
            r.q,
            r.ell,
            r.fn_space,
            r.config,
            r.ramification_r,
            r.o_unramified,
            r.expected_genus,
            r.measured_genus,
            r.rh_match,
            r.palindrome_ok,
            r.le_divides_lc,
            r.direct_count_ok,
            r.is_unramified_isogeny,
            r.n_e_1,
            r.n_c_1,
            fmt_i128_vec(&r.l_e),
            fmt_i128_vec(&r.l_c),
            comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 detailed records
    json.push_str("  \"panel2_records\": [\n");
    for (idx, r) in p2_records.iter().enumerate() {
        let comma = if idx + 1 < p2_records.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"id\": \"{}\", \"subpanel\": \"{}\", \"p\": {}, \"ext_deg\": {}, \"q\": {}, \"m_as\": {}, \"is_ordinary\": {}, \"family\": \"{}\", \"reduced_jump_m\": {}, \"expected_genus\": {}, \"measured_genus\": {}, \"expected_prank\": {}, \"measured_prank\": {}, \"hasse_arf_match\": {}, \"deuring_shafarevich_match\": {}, \"palindrome_ok\": {}, \"le_divides_lc\": {}, \"direct_count_ok\": {}, \"n_e_1\": {}, \"n_c_1\": {}, \"l_e_deg\": {}, \"l_c_deg\": {}}}{}\n",
            r.id,
            r.subpanel,
            r.p,
            r.ext_deg,
            r.q,
            r.m_as,
            r.is_ordinary,
            r.family,
            r.reduced_jump_m,
            r.expected_genus,
            r.measured_genus,
            r.expected_prank,
            r.measured_prank,
            r.hasse_arf_match,
            r.deuring_shafarevich_match,
            r.palindrome_ok,
            r.le_divides_lc,
            r.direct_count_ok,
            r.n_e_1,
            r.n_c_1,
            r.l_e_deg,
            r.l_c_deg,
            comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3 F_p rows
    json.push_str("  \"panel3_fp_rows\": [\n");
    for (idx, r) in p3.fp_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.fp_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"targets\": {}, \"rho_verified\": {}, \"rho_aa_verified\": {}, \"rho_aa_max_drift\": {}, \"cover_ic_verified\": {}, \"mean_rho_ops30\": {:.3}, \"mean_cover_ic_ops30\": {:.3}, \"cover_vs_rho_ops30_ratio\": {:.6}, \"mean_rho_ms\": {:.4}, \"mean_cover_ic_ms\": {:.4}, \"mean_fb_size\": {:.2}, \"diem_g3_theory_ops\": {:.2}, \"rho_theory_ops\": {:.2}}}{}\n",
            r.bits,
            r.curves,
            r.targets,
            r.rho_verified,
            r.rho_aa_verified,
            r.rho_aa_max_drift,
            r.cover_ic_verified,
            r.mean_rho_ops30,
            r.mean_cover_ic_ops30,
            r.cover_vs_rho_ops30_ratio,
            r.mean_rho_ms,
            r.mean_cover_ic_ms,
            r.mean_fb_size,
            r.diem_g3_theory_ops,
            r.rho_theory_ops,
            comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3 extension rows
    json.push_str("  \"panel3_ext_rows\": [\n");
    for (idx, r) in p3.ext_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.ext_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\": {}, \"n\": {}, \"q\": {}, \"curves\": {}, \"targets\": {}, \"mean_subgroup_r\": {:.2}, \"rho_verified\": {}, \"mitm_verified\": {}, \"as_ic_verified\": {}, \"mean_rho_ops30\": {:.3}, \"mean_mitm_ops30\": {:.3}, \"mean_as_ic_ops30\": {:.3}, \"as_ic_vs_rho_ops30_ratio\": {:.6}, \"as_ic_vs_mitm_ops30_ratio\": {:.6}, \"mean_rho_ms\": {:.4}, \"mean_mitm_ms\": {:.4}, \"mean_as_ic_ms\": {:.4}, \"hasse_arf_g_xline\": {}}}{}\n",
            r.p,
            r.n,
            r.q,
            r.curves,
            r.targets,
            r.mean_subgroup_r,
            r.rho_verified,
            r.mitm_verified,
            r.as_ic_verified,
            r.mean_rho_ops30,
            r.mean_mitm_ops30,
            r.mean_as_ic_ops30,
            r.as_ic_vs_rho_ops30_ratio,
            r.as_ic_vs_mitm_ops30_ratio,
            r.mean_rho_ms,
            r.mean_mitm_ms,
            r.mean_as_ic_ms,
            r.hasse_arf_g_xline,
            comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(path) = out_path {
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
        fs::write(&path, &json).expect("failed to write measurements JSON");
        eprintln!(
            "Wrote {} ({} bytes) in {:.3}s | P1={}/{}, P2={}/{}, P3={}/{} solves, falsifier={}",
            path.display(),
            json.len(),
            elapsed_s,
            p1_exact,
            p1_total,
            p2_exact,
            p2_total,
            p3.total_verified,
            p3.total_solves,
            falsifier_triggered
        );
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{FpCurve, FqCurve, FqPoint, OpCounter};
    use crate::field::{
        check_lpoly_palindrome, int_poly_div_exact, CycInt, FqCtx, SplitMix64,
    };

    #[test]
    fn test_fq_extension_field_arithmetic_and_artin_schreier() {
        for &(p, n) in &[(3u64, 2usize), (3, 3), (3, 4), (5, 2), (5, 3), (7, 2)] {
            let ctx = FqCtx::new(p, n);
            let a = ctx.gen();
            let inv_a = ctx.inv(&a);
            assert!(ctx.mul(&a, &inv_a).is_one());
            // Test Frobenius p^n == id
            let mut cur = a;
            for _ in 0..n {
                cur = ctx.frob(&cur);
            }
            assert_eq!(cur, a);
            // Test Artin-Schreier solver on zero-trace elements
            for idx in 0..ctx.q.min(64) {
                let v = ctx.from_index(idx);
                let roots = ctx.solve_artin_schreier(&v);
                if ctx.trace_to_fp(&v) == 0 {
                    assert_eq!(roots.len(), p as usize);
                    for r in &roots {
                        assert_eq!(ctx.sub(&ctx.frob(r), r), v);
                    }
                } else {
                    assert!(roots.is_empty());
                }
            }
        }
    }

    #[test]
    fn test_cyclotomic_ring_exact_division() {
        for &ell in &[3usize, 5, 7] {
            let z = CycInt::zeta_pow(ell, 1);
            let a = CycInt::from_int(ell, 3).add(&z.mul(&CycInt::from_int(ell, 2)));
            let b = CycInt::from_int(ell, 5).sub(&CycInt::zeta_pow(ell, 2));
            let prod = a.mul(&b);
            assert_eq!(prod.div_exact_cyc(&b), Some(a));
        }
    }

    #[test]
    fn test_char3_ordinary_curve_group_law_and_lpoly() {
        let ctx = FqCtx::new(3, 2);
        let curve = FqCurve::new(ctx.clone(), ctx.from_fp(1), ctx.zero(), ctx.from_fp(1));
        assert!(curve.is_smooth());
        let ord = curve.order();
        let mut ops = OpCounter::default();
        for pt in curve.enumerate_points() {
            assert!(curve.is_on_curve(pt));
            assert_eq!(curve.scalar_mul(ord, pt, &mut ops), FqPoint::Inf);
        }
        let l_e = curve.l_poly();
        assert!(check_lpoly_palindrome(&l_e, 9, 1));
        assert!(int_poly_div_exact(&l_e, &l_e).is_some());
    }

    #[test]
    fn test_fp_cube_roots_and_solvers() {
        let mut rng = SplitMix64::new(42);
        let curve = FpCurve::generate_prime_order_mod3(12, &mut rng);
        let (_, _, c1, c0) = curve.find_ordinary_tangent_line();
        let mut ops = OpCounter::default();
        let secret = 1234 % curve.order;
        let q_pt = curve.scalar_mul(secret, curve.gen, &mut ops);
        let (x_rho, _, _) = panel3::pollard_rho_fp(&curve, q_pt, 99);
        assert_eq!(x_rho, secret);
        let (x_ic, _, _, _) = panel3::nonkummer_l3_cover_ic_fp(&curve, c1, c0, q_pt, 100);
        assert_eq!(x_ic, secret);
    }

    #[test]
    fn test_fq_as_cover_solver_e2e() {
        let ctx = FqCtx::new(3, 4);
        let (curve, r, gen) = (1..ctx.q)
            .find_map(|idx| {
                let a6 = ctx.from_index(idx);
                let c = FqCurve::new(ctx.clone(), ctx.from_fp(1), ctx.zero(), a6);
                if !c.is_smooth() {
                    return None;
                }
                let (r, g) = c.largest_prime_subgroup();
                if r >= 29 {
                    Some((c, r, g))
                } else {
                    None
                }
            })
            .expect("curve with prime subgroup >= 29 over F_{3^4}");
        let mut ops = OpCounter::default();
        let secret = (r / 2).max(2);
        let q_pt = curve.scalar_mul(secret, gen, &mut ops);
        let (x_rho, _, _) = panel3::pollard_rho_fq(&curve, gen, r, q_pt, 17);
        let (x_mitm, _, _) = panel3::mitm_bsgs_fq(&curve, gen, r, q_pt);
        let (x_ic, _, _, _) = panel3::artin_schreier_cover_ic_fq(&curve, gen, r, q_pt, 18);
        assert_eq!(x_rho, secret);
        assert_eq!(x_mitm, secret);
        assert_eq!(x_ic, secret);
    }
}
