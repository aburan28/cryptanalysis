#![forbid(unsafe_code)]
#![allow(clippy::too_many_arguments, clippy::wrong_self_convention, clippy::needless_range_loop, clippy::manual_is_multiple_of, clippy::manual_div_ceil, clippy::map_entry)]

mod ec;
mod fp;
mod quartic;

use std::collections::BTreeSet;
use std::time::Instant;

use ec::{cyclefree_pollard_rho, find_generator_of_prime_order, largest_prime_factor, native_neg_rho, EcPt};
use fp::{count_ordinary_non_subfield_traces, is_ordinary_trace, is_subfield_trace, Fp2Ctx, Fp3, Fp3Ctx, Rng};
use quartic::{CianiSplit, CianiTwisted, LPolyG3, PlaneQuarticIcSolver};

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn find_good_twisted_curve(ctx: Fp3Ctx, rng: &mut Rng) -> Option<(CianiTwisted, u64, i64, u64)> {
    let q3 = ctx.p * ctx.p * ctx.p;
    let mut best: Option<(CianiTwisted, u64, i64, u64)> = None;
    for _ in 0..400 {
        let alpha = ctx.random(rng);
        let beta = ctx.random(rng);
        let tw = CianiTwisted { ctx, alpha, beta };
        if !tw.is_smooth() {
            continue;
        }
        let (order, trace) = tw.quotient_trace();
        if !is_ordinary_trace(trace, ctx.p) || is_subfield_trace(trace, ctx.p) {
            continue;
        }
        let r = largest_prime_factor(order);
        if r > q3 / 8 {
            return Some((tw, order, trace, r));
        }
        if best.as_ref().map(|b| r > b.3).unwrap_or(true) {
            best = Some((tw, order, trace, r));
        }
    }
    best
}

fn median_u64(vals: &mut [u64]) -> u64 {
    vals.sort_unstable();
    let n = vals.len();
    if n == 0 {
        0
    } else if n % 2 == 1 {
        vals[n / 2]
    } else {
        (vals[n / 2 - 1] + vals[n / 2]) / 2
    }
}

fn main() {
    let t_start = Instant::now();
    let mut cov_rng = Rng::new(0x534d_4954_4843_4f56);

    // -----------------------------------------------------------------------
    // Part 1: L-polynomial decomposition & ordinary non-subfield coverage
    // -----------------------------------------------------------------------
    let coverage_primes = [5u64, 7, 11];
    let samples_a = 2000usize;
    let samples_b = 4000usize;
    let samples_c = 2000usize;

    let mut cov_json_parts = Vec::new();
    for &p in &coverage_primes {
        let ctx2 = Fp2Ctx::new(p);
        let ctx3 = Fp3Ctx::new(p);
        let ord_nonsub_total = count_ordinary_non_subfield_traces(p);

        // Family A: Split Ciani V_4-quartic
        let mut a_smooth = 0u64;
        let mut a_lpoly_checked = 0u64;
        let mut a_lpoly_ok = 0u64;
        let mut a_ord_nonsub_hits: BTreeSet<i64> = BTreeSet::new();
        let mut a_traces_even_order = 0u64;
        for s_idx in 0..samples_a {
            let ca = CianiSplit {
                p,
                a: 1 + cov_rng.gen_range(p - 1),
                b: 1 + cov_rng.gen_range(p - 1),
                c: 1 + cov_rng.gen_range(p - 1),
                d: cov_rng.gen_range(p),
                e: cov_rng.gen_range(p),
                f: cov_rng.gen_range(p),
            };
            if !ca.is_smooth() {
                continue;
            }
            a_smooth += 1;
            let (t1, t2, t3) = ca.quotient_traces();
            let l_split = LPolyG3::from_split_traces(p, t1, t2, t3);
            if l_split.a1 == 0 && l_split.a2 == 0 {
                let te = -l_split.a3;
                if is_ordinary_trace(te, p) && !is_subfield_trace(te, p) {
                    a_ord_nonsub_hits.insert(te);
                }
            }
            if ((p as i64 + 1) - t1) % 2 == 0 {
                a_traces_even_order += 1;
            }
            // Verify full L-poly via direct point counting on first 15 smooth curves per prime (exact Kani-Rosen check)
            if s_idx < 200 && a_lpoly_checked < 15 {
                let n1 = ca.count_fp();
                let n2 = ca.count_fp2(ctx2);
                let n3 = ca.count_fp3(ctx3);
                let l_obs = LPolyG3::from_counts(p, n1, n2, n3);
                a_lpoly_checked += 1;
                if l_obs == l_split {
                    a_lpoly_ok += 1;
                }
            }
        }

        // Family B: C_3-twisted Ciani (F_{q^3}-descent)
        let mut b_smooth = 0u64;
        let mut b_lpoly_checked = 0u64;
        let mut b_lpoly_ok = 0u64;
        let mut b_ord_nonsub_hits: BTreeSet<i64> = BTreeSet::new();
        let mut b_subfield_hits: BTreeSet<i64> = BTreeSet::new();
        let mut b_supersingular_hits: BTreeSet<i64> = BTreeSet::new();
        let mut b_even_order = 0u64;
        let mut b_div4_order = 0u64;
        let mut b_all_traces: BTreeSet<i64> = BTreeSet::new();

        for _ in 0..samples_b {
            let tw = CianiTwisted {
                ctx: ctx3,
                alpha: ctx3.random(&mut cov_rng),
                beta: ctx3.random(&mut cov_rng),
            };
            if !tw.is_smooth() {
                continue;
            }
            b_smooth += 1;
            let (order, te) = tw.quotient_trace();
            b_all_traces.insert(te);
            if order % 2 == 0 {
                b_even_order += 1;
            }
            if order % 4 == 0 {
                b_div4_order += 1;
            }
            if is_subfield_trace(te, p) {
                b_subfield_hits.insert(te);
            } else if !is_ordinary_trace(te, p) {
                b_supersingular_hits.insert(te);
            } else {
                b_ord_nonsub_hits.insert(te);
            }
            // Verify full L-poly via direct point counting on first 5 smooth curves per prime (exact Galois descent check)
            if b_lpoly_checked < 5 && p <= 7 {
                let pq = tw.to_plane_quartic();
                let n1 = pq.count_fp();
                let n2 = tw.count_fp2(&pq);
                let n3 = tw.count_fp3();
                let l_obs = LPolyG3::from_counts(p, n1, n2, n3);
                let l_exp = LPolyG3::weil_res3(te);
                b_lpoly_checked += 1;
                if l_obs == l_exp {
                    b_lpoly_ok += 1;
                }
            }
        }
        // For p=11, still verify exact #Q_B(F_p) == p + 1 and #Q_B(F_{p^3}) == p^3 + 1 - te
        if p == 11 {
            let mut rng_chk = Rng::new(0x11_11_11_11);
            for _ in 0..10 {
                let tw = CianiTwisted {
                    ctx: ctx3,
                    alpha: ctx3.random(&mut rng_chk),
                    beta: ctx3.random(&mut rng_chk),
                };
                if !tw.is_smooth() { continue; }
                let (_order, te) = tw.quotient_trace();
                let pq = tw.to_plane_quartic();
                let n1 = pq.count_fp();
                let n3 = tw.count_fp3();
                b_lpoly_checked += 1;
                if n1 == p + 1 && n3 as i64 == (p * p * p + 1) as i64 - te {
                    b_lpoly_ok += 1;
                }
                if b_lpoly_checked >= 5 { break; }
            }
        }

        // Family C: S_3-symmetric (subfield) Ciani slice (alpha, beta in F_p)
        let mut c_smooth = 0u64;
        let mut c_ord_nonsub_hits: BTreeSet<i64> = BTreeSet::new();
        let mut c_subfield_hits: BTreeSet<i64> = BTreeSet::new();
        let mut c_supersingular_hits: BTreeSet<i64> = BTreeSet::new();
        for _ in 0..samples_c {
            let tw = CianiTwisted {
                ctx: ctx3,
                alpha: Fp3::from_fp(1 + cov_rng.gen_range(p - 1), p),
                beta: Fp3::from_fp(cov_rng.gen_range(p), p),
            };
            if !tw.is_smooth() {
                continue;
            }
            c_smooth += 1;
            let (_order, te) = tw.quotient_trace();
            if is_subfield_trace(te, p) {
                c_subfield_hits.insert(te);
            } else if !is_ordinary_trace(te, p) {
                c_supersingular_hits.insert(te);
            } else {
                c_ord_nonsub_hits.insert(te);
            }
        }

        let b_cov_pct = if ord_nonsub_total > 0 {
            100.0 * (b_ord_nonsub_hits.len() as f64) / (ord_nonsub_total as f64)
        } else {
            0.0
        };
        let a_cov_pct = if ord_nonsub_total > 0 {
            100.0 * (a_ord_nonsub_hits.len() as f64) / (ord_nonsub_total as f64)
        } else {
            0.0
        };

        cov_json_parts.push(format!(
            concat!(
                "    {{\n",
                "      \"q\": {},\n",
                "      \"ord_nonsub_total\": {},\n",
                "      \"family_a\": {{\n",
                "        \"samples\": {}, \"smooth\": {}, \"lpoly_checked\": {}, \"lpoly_ok\": {},\n",
                "        \"ord_nonsub_hits\": {}, \"coverage_pct\": {:.4}, \"even_order_e1\": {}\n",
                "      }},\n",
                "      \"family_b\": {{\n",
                "        \"samples\": {}, \"smooth\": {}, \"lpoly_checked\": {}, \"lpoly_ok\": {},\n",
                "        \"distinct_traces\": {}, \"ord_nonsub_hits\": {}, \"coverage_pct\": {:.4},\n",
                "        \"subfield_hits\": {}, \"supersingular_hits\": {},\n",
                "        \"even_order_count\": {}, \"div4_order_count\": {}\n",
                "      }},\n",
                "      \"family_c\": {{\n",
                "        \"samples\": {}, \"smooth\": {}, \"ord_nonsub_hits\": {},\n",
                "        \"subfield_hits\": {}, \"supersingular_hits\": {}\n",
                "      }}\n",
                "    }}"
            ),
            p,
            ord_nonsub_total,
            samples_a, a_smooth, a_lpoly_checked, a_lpoly_ok,
            a_ord_nonsub_hits.len(), a_cov_pct, a_traces_even_order,
            samples_b, b_smooth, b_lpoly_checked, b_lpoly_ok,
            b_all_traces.len(), b_ord_nonsub_hits.len(), b_cov_pct,
            b_subfield_hits.len(), b_supersingular_hits.len(),
            b_even_order, b_div4_order,
            samples_c, c_smooth, c_ord_nonsub_hits.len(),
            c_subfield_hits.len(), c_supersingular_hits.len(),
        ));
    }

    // -----------------------------------------------------------------------
    // Part 2: Cold blind DLP recovery on Stream A + Stream A' (q in {11,13,17,19})
    // -----------------------------------------------------------------------
    let dlp_primes = [11u64, 13, 17, 19];
    let targets_per_stream = 5usize;
    let mut dlp_json_parts = Vec::new();
    let mut total_verified = 0u64;
    let mut total_targets = 0u64;

    for &p in &dlp_primes {
        let ctx3 = Fp3Ctx::new(p);
        let mut curve_rng = Rng::new(0x4355_5256_4500_0000 ^ p);
        let (tw, order, trace, r) = find_good_twisted_curve(ctx3, &mut curve_rng)
            .expect("should find smooth ordinary non-subfield twisted Ciani curve");
        let pq = tw.to_plane_quartic();
        let (curve, params, sqrt_a) = tw.build_weierstrass_map();
        let g = find_generator_of_prime_order(&curve, order, r, &mut curve_rng);

        let t_build = Instant::now();
        let solver = PlaneQuarticIcSolver::build(&tw, &pq, &curve, &params, sqrt_a, order, r, g);
        let build_ns = t_build.elapsed().as_nanos() as u64;

        let mut stream_a_rng = Rng::new(0x534d_4954_4841_3031 ^ p);
        let mut stream_ap_rng = Rng::new(0x534d_4954_4841_3032 ^ p);
        let mut solver_rng = Rng::new(0x534f_4c56_4552_3031 ^ p);

        let run_stream = |label: &str, target_rng: &mut Rng, s_rng: &mut Rng, total_v: &mut u64, total_t: &mut u64| -> String {
            let mut ic_ops_vec = Vec::new();
            let mut ic_descent_vec = Vec::new();
            let mut ic_ns_vec = Vec::new();
            let mut rho_ops_vec = Vec::new();
            let mut rho_ns_vec = Vec::new();
            let mut neg_rho_ops_vec = Vec::new();
            let mut neg_rho_ns_vec = Vec::new();
            let mut ok = 0u64;

            for _ in 0..targets_per_stream {
                let x_secret = 1 + target_rng.gen_range(r - 1);
                let q_target = curve.scalar_mul(g, x_secret);

                let t0 = Instant::now();
                let (x_ic, d_ops, _hit) = solver.solve_blind(q_target, s_rng);
                let ic_ns = t0.elapsed().as_nanos() as u64;
                let ic_ok = curve.scalar_mul(g, x_ic) == q_target;

                let t1 = Instant::now();
                let (x_rho, r_ops) = cyclefree_pollard_rho(&curve, g, q_target, r, s_rng);
                let rho_ns = t1.elapsed().as_nanos() as u64;
                let rho_ok = curve.scalar_mul(g, x_rho) == q_target;

                let t2 = Instant::now();
                let (x_nrho, nr_ops) = native_neg_rho(&curve, g, q_target, r, s_rng);
                let nrho_ns = t2.elapsed().as_nanos() as u64;
                let nrho_ok = curve.scalar_mul(g, x_nrho) == q_target;

                *total_t += 1;
                if ic_ok && rho_ok && nrho_ok {
                    ok += 1;
                    *total_v += 1;
                }
                ic_descent_vec.push(d_ops);
                ic_ops_vec.push(solver.relation_ops + solver.linalg_ops + solver.table_ops + d_ops);
                ic_ns_vec.push(build_ns / (targets_per_stream as u64) + ic_ns);
                rho_ops_vec.push(r_ops);
                rho_ns_vec.push(rho_ns);
                neg_rho_ops_vec.push(nr_ops);
                neg_rho_ns_vec.push(nrho_ns);
            }

            let med_ic_total = median_u64(&mut ic_ops_vec);
            let med_ic_descent = median_u64(&mut ic_descent_vec);
            let med_ic_ns = median_u64(&mut ic_ns_vec);
            let med_rho = median_u64(&mut rho_ops_vec);
            let med_rho_ns = median_u64(&mut rho_ns_vec);
            let med_neg_rho = median_u64(&mut neg_rho_ops_vec);
            let med_neg_rho_ns = median_u64(&mut neg_rho_ns_vec);

            format!(
                concat!(
                    "        \"{}\": {{\n",
                    "          \"targets\": {}, \"verified\": {},\n",
                    "          \"median_ic_total_ops\": {}, \"median_ic_descent_ops\": {}, \"median_ic_ns\": {},\n",
                    "          \"median_rho_ops\": {}, \"median_rho_ns\": {},\n",
                    "          \"median_neg_rho_ops\": {}, \"median_neg_rho_ns\": {},\n",
                    "          \"ic_total_over_rho\": {:.4}, \"ic_descent_over_rho\": {:.4}\n",
                    "        }}"
                ),
                json_escape(label),
                targets_per_stream, ok,
                med_ic_total, med_ic_descent, med_ic_ns,
                med_rho, med_rho_ns,
                med_neg_rho, med_neg_rho_ns,
                (med_ic_total as f64) / (med_rho.max(1) as f64),
                (med_ic_descent as f64) / (med_rho.max(1) as f64),
            )
        };

        let sa = run_stream("stream_a", &mut stream_a_rng, &mut solver_rng, &mut total_verified, &mut total_targets);
        let sap = run_stream("stream_a_prime", &mut stream_ap_rng, &mut solver_rng, &mut total_verified, &mut total_targets);

        // Planted control: pick a solved factor-base point with non-Inf projection.
        let mut planted_ok = false;
        let mut planted_ops = 0u64;
        for (i, &lg_opt) in solver.fb_logs.iter().enumerate() {
            if let Some(lg_true) = lg_opt {
                if !matches!(solver.fb_points[i], EcPt::Inf) {
                    let (x_got, d_ops, _hit) = solver.solve_blind(solver.fb_points[i], &mut solver_rng);
                    planted_ops = d_ops;
                    planted_ok = x_got == lg_true && curve.scalar_mul(g, x_got) == solver.fb_points[i];
                    break;
                }
            }
        }

        dlp_json_parts.push(format!(
            concat!(
                "    {{\n",
                "      \"q\": {}, \"curve_order\": {}, \"trace\": {}, \"subgroup_order_r\": {},\n",
                "      \"alpha\": [{}, {}, {}], \"beta\": [{}, {}, {}],\n",
                "      \"fb_size\": {}, \"fb_solved\": {}, \"lines_tested\": {}, \"lines_split\": {},\n",
                "      \"relations_verified\": {}, \"matrix_rank\": {}, \"pair_table_size\": {},\n",
                "      \"relation_ops\": {}, \"linalg_ops\": {}, \"table_ops\": {}, \"build_ns\": {},\n",
                "      \"planted_control_ok\": {}, \"planted_control_descent_ops\": {},\n",
                "      \"streams\": {{\n{},\n{}\n      }}\n",
                "    }}"
            ),
            p, order, trace, r,
            tw.alpha.0, tw.alpha.1, tw.alpha.2,
            tw.beta.0, tw.beta.1, tw.beta.2,
            solver.fb_points.len(), solver.fb_solved, solver.lines_tested, solver.lines_split,
            solver.relations_verified, solver.matrix_rank, solver.pair_table.len(),
            solver.relation_ops, solver.linalg_ops, solver.table_ops, build_ns,
            planted_ok, planted_ops,
            sa, sap,
        ));
    }

    let elapsed_ms = t_start.elapsed().as_millis();
    println!("{{");
    println!("  \"experiment_id\": \"ODD-CHAR-SMITH-QUARTIC-20261222\",");
    println!("  \"elapsed_ms\": {},", elapsed_ms);
    println!("  \"total_dlp_targets\": {},", total_targets);
    println!("  \"total_dlp_verified\": {},", total_verified);
    println!("  \"coverage\": [\n{}\n  ],", cov_json_parts.join(",\n"));
    println!("  \"dlp_benchmarks\": [\n{}\n  ]", dlp_json_parts.join(",\n"));
    println!("}}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ciani_split_lpoly_exact() {
        let p = 5u64;
        let ctx2 = Fp2Ctx::new(p);
        let ctx3 = Fp3Ctx::new(p);
        let ca = CianiSplit { p, a: 1, b: 2, c: 2, d: 1, e: 2, f: 4 };
        assert!(ca.is_smooth());
        let (t1, t2, t3) = ca.quotient_traces();
        let l_exp = LPolyG3::from_split_traces(p, t1, t2, t3);
        let (n1, n2, n3) = (ca.count_fp(), ca.count_fp2(ctx2), ca.count_fp3(ctx3));
        let l_obs = LPolyG3::from_counts(p, n1, n2, n3);
        assert_eq!(l_obs, l_exp, "t=({t1},{t2},{t3}) n=({n1},{n2},{n3})");
    }

    #[test]
    fn test_ciani_twisted_weierstrass_map() {
        let p = 5u64;
        let ctx3 = Fp3Ctx::new(p);
        let mut rng = Rng::new(42);
        let (tw, order, _trace, _r) = find_good_twisted_curve(ctx3, &mut rng).unwrap();
        let pq = tw.to_plane_quartic();
        let (curve, params, sqrt_a) = tw.build_weierstrass_map();
        let count = curve.count_points();
        let qpts = pq.points_fp();
        let mut on_curve = 0usize;
        for &pt in &qpts {
            let ept = tw.map_point_to_ec(pt, &params, sqrt_a).unwrap();
            if curve.is_on_curve(ept) {
                on_curve += 1;
            }
        }
        assert_eq!(on_curve, qpts.len(), "points from Q_B must land on E_1");
        assert_eq!(count, order);
    }
}
