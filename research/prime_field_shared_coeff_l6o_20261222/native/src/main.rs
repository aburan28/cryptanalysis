#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use shared_coeff_l6o::field_ec::{
    aux_f4_curve, primary_curves, CosetBase, Curve, OpCounts, Pt, Rng,
};
use shared_coeff_l6o::msolve_f4::{
    expand_graeffe_system, expand_quotient_system, run_msolve_system, MsolveStatus,
};
use shared_coeff_l6o::poly_circuits::{
    eval_graeffe_cauchy, eval_graeffe_sym, eval_per_root_pkm, eval_quotient_mod_u,
    plant_noncoprime_twist_spoof, plant_section_params, split_all_fp_roots, PolyFp, SectionEval,
};
use shared_coeff_l6o::solvers::{
    solve_cyclefree_pollard_rho, solve_engineered_mitm_k3_dlp, solve_engineered_mitm_l6o_dlp,
    solve_l6o_shared_dlp, solve_msolve_f4_e2e_dlp, BlindSolveRecord, SharedDlpMode,
};

const DOM_TARGETS_A: u64 = 0x51A2_ED60_EFF1_60A1;
const DOM_TARGETS_AP: u64 = 0x51A2_ED60_EFF1_60A2;
const DOM_PANEL1_A: u64 = 0xC1A2_7CE4_5050_00A1;
const DOM_PANEL1_AP: u64 = 0xC1A2_7CE4_5050_00A2;
const DOM_PANEL2_A: u64 = 0xF462_0EB4_E200_00A1;
const DOM_PANEL2_AP: u64 = 0xF462_0EB4_E200_00A2;
const DOM_PANEL3_SHARED_A: u64 = 0x62AE_FFE7_0E20_00A1;
const DOM_PANEL3_SHARED_AP: u64 = 0x62AE_FFE7_0E20_00A2;
const DOM_PANEL3_MITM_A: u64 = 0x4174_1600_0000_00A1;
const DOM_PANEL3_MITM_AP: u64 = 0x4174_1600_0000_00A2;
const DOM_PANEL3_RHO_A: u64 = 0x210D_CA1D_0000_00A1;
const DOM_PANEL3_RHO_AP: u64 = 0x210D_CA1D_0000_00A2;

const MSOLVE_BIN: &str = "/home/adamburan/.local/bin/msolve";
const MSOLVE_TIMEOUT_MS: u64 = 4000;

#[derive(Clone, Debug)]
struct Panel1Cell {
    curve_id: &'static str,
    p: u64,
    k: usize,
    t: u32,
    size_b: usize,
    usable_fb_x: usize,
    trials_total: usize,
    sat_sqfr_count: usize,
    sat_sqfr_all_agree: usize,
    sat_rep_count: usize,
    sat_rep_graeffe_accept: usize,
    sat_rep_quotient_reject: usize,
    spoof_count: usize,
    spoof_raw_graeffe_accept: usize,
    spoof_guarded_reject: usize,
    unsat_count: usize,
    unsat_all_reject: usize,
    k2_l2o_sqfr_solutions: usize,
    abel_violations: u64,
    mean_ops30_per_root_pkm: f64,
    mean_ops30_quotient_mod_u: f64,
    mean_ops30_graeffe_cauchy: f64,
    mean_ops30_graeffe_sym: f64,
    mean_ns_per_root_pkm: f64,
    mean_ns_quotient_mod_u: f64,
    mean_ns_graeffe_cauchy: f64,
    mean_ns_graeffe_sym: f64,
}

#[derive(Clone, Debug)]
struct Panel2Cell {
    curve_id: &'static str,
    p: u64,
    k: usize,
    t: u32,
    size_b: usize,
    usable_fb_x: usize,
    system_kind: &'static str,
    probe_class: &'static str,
    stream: &'static str,
    status: &'static str,
    input_max_deg: usize,
    input_total_terms: usize,
    f4_rounds: usize,
    d_reg: usize,
    max_rows: usize,
    matrix_width: usize,
    f4_sparse_ops: u64,
    f4_dense_ops: u64,
    ideal_degree: i64,
    fp_solutions_found: usize,
    abel_violations: u64,
    wall_ns: u64,
}

#[derive(Clone, Debug)]
struct Panel3GroupSummary {
    panel: &'static str,
    curve_id: &'static str,
    p: u64,
    log2_p: f64,
    arm: &'static str,
    n_solves: usize,
    verified_solves: usize,
    abel_violations: u64,
    median_ops30: u64,
    mean_ops30: f64,
    median_wall_ns: u64,
    mean_wall_ns: f64,
    median_trials: u64,
    median_relations: usize,
    sum_repeated_root_relations: usize,
    median_pivots: usize,
}

fn median_u64(mut v: Vec<u64>) -> u64 {
    if v.is_empty() {
        return 0;
    }
    v.sort_unstable();
    let mid = v.len() / 2;
    if (v.len() & 1) == 1 {
        v[mid]
    } else {
        (v[mid - 1] + v[mid]) / 2
    }
}

fn median_usize(mut v: Vec<usize>) -> usize {
    if v.is_empty() {
        return 0;
    }
    v.sort_unstable();
    let mid = v.len() / 2;
    if (v.len() & 1) == 1 {
        v[mid]
    } else {
        (v[mid - 1] + v[mid]) / 2
    }
}

fn peak_rss_kb() -> u64 {
    if let Ok(status) = fs::read_to_string("/proc/self/status") {
        for line in status.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(tok) = rest.split_whitespace().next() {
                    if let Ok(kb) = tok.parse::<u64>() {
                        return kb;
                    }
                }
            }
        }
    }
    0
}

fn sample_planted_sqfr(
    curve: &Curve,
    base: &CosetBase,
    k: usize,
    rng: &mut Rng,
    ops: &mut OpCounts,
) -> (Pt, Vec<u64>) {
    let m = base.fb_pts.len();
    assert!(m >= k, "squarefree planting requires |B_E| >= k");
    for _ in 0..2_000 {
        let mut pool: Vec<usize> = (0..m).collect();
        for i in 0..k {
            let j = i + ((rng.next_u64() as usize) % (m - i));
            pool.swap(i, j);
        }
        let mut q_pts = Vec::with_capacity(k);
        let mut sum_q = Pt::INF;
        for &idx in pool.iter().take(k) {
            let pt = if (rng.next_u64() & 1) == 0 {
                base.fb_pts[idx]
            } else {
                curve.neg(base.fb_pts[idx])
            };
            q_pts.push(pt);
            sum_q = curve.add(sum_q, pt, ops);
        }
        let r_pt = curve.neg(sum_q);
        if r_pt.inf || q_pts.iter().any(|&qp| qp.x == r_pt.x) {
            continue;
        }
        if let Some(s) = plant_section_params(curve, r_pt, &q_pts, ops) {
            return (r_pt, s);
        }
    }
    panic!("failed to sample squarefree planted section");
}

fn sample_planted_repeated(
    curve: &Curve,
    base: &CosetBase,
    k: usize,
    rng: &mut Rng,
    ops: &mut OpCounts,
) -> (Pt, Vec<u64>) {
    let m = base.fb_pts.len();
    assert!(m >= 1);
    for _ in 0..2_000 {
        // Assign one consistent sign to each fb point so P_i and -P_i never collide
        let signed_pool: Vec<Pt> = (0..m)
            .map(|idx| {
                if (rng.next_u64() & 1) == 0 {
                    base.fb_pts[idx]
                } else {
                    curve.neg(base.fb_pts[idx])
                }
            })
            .collect();
        let rep_idx = (rng.next_u64() as usize) % m;
        let rep_pt = signed_pool[rep_idx];
        if rep_pt.y == 0 {
            continue;
        }
        let mut q_pts = Vec::with_capacity(k);
        q_pts.push(rep_pt);
        q_pts.push(rep_pt);
        if m >= k - 1 {
            // Distinct remaining points so multiplicity is exactly 2 at rep_pt
            let mut others: Vec<usize> = (0..m).filter(|&i| i != rep_idx).collect();
            for i in 0..(k - 2) {
                let j = i + ((rng.next_u64() as usize) % (others.len() - i));
                others.swap(i, j);
                q_pts.push(signed_pool[others[i]]);
            }
        } else {
            // Small coset (e.g. t=1, m=2 < k-1): sample with replacement from consistent signed_pool
            for _ in 0..(k - 2) {
                let idx = (rng.next_u64() as usize) % m;
                if signed_pool[idx].y == 0 {
                    q_pts.push(rep_pt);
                } else {
                    q_pts.push(signed_pool[idx]);
                }
            }
        }
        let mut sum_q = Pt::INF;
        for &qp in &q_pts {
            sum_q = curve.add(sum_q, qp, ops);
        }
        let r_pt = curve.neg(sum_q);
        if r_pt.inf || q_pts.iter().any(|&qp| qp.x == r_pt.x) {
            continue;
        }
        if let Some(s) = plant_section_params(curve, r_pt, &q_pts, ops) {
            return (r_pt, s);
        }
    }
    panic!("failed to sample repeated-root planted section");
}

fn run_panel1_census(curves: &[Curve]) -> Vec<Panel1Cell> {
    let mut out = Vec::new();
    for curve in curves {
        for &t in &[3u32, 4, 5] {
            let mut setup_ops = OpCounts::default();
            let base = CosetBase::build(curve, t, &mut setup_ops);
            for k in 2..=5usize {
                let mut sat_sqfr_count = 0usize;
                let mut sat_sqfr_all_agree = 0usize;
                let mut sat_rep_count = 0usize;
                let mut sat_rep_graeffe_accept = 0usize;
                let mut sat_rep_quotient_reject = 0usize;
                let mut spoof_count = 0usize;
                let mut spoof_raw_graeffe_accept = 0usize;
                let mut spoof_guarded_reject = 0usize;
                let mut unsat_count = 0usize;
                let mut unsat_all_reject = 0usize;
                let mut k2_l2o_sqfr_solutions = 0usize;
                let mut abel_violations = 0u64;

                let mut tot_ops_pkm = 0u64;
                let mut tot_ops_quo = 0u64;
                let mut tot_ops_gc = 0u64;
                let mut tot_ops_gs = 0u64;
                let mut tot_ns_pkm = 0u64;
                let mut tot_ns_quo = 0u64;
                let mut tot_ns_gc = 0u64;
                let mut tot_ns_gs = 0u64;
                let mut eval_count = 0usize;

                for (stream_dom, n_trials) in [(DOM_PANEL1_A, 256usize), (DOM_PANEL1_AP, 128usize)] {
                    let seed = stream_dom ^ curve.p ^ ((k as u64) << 16) ^ ((t as u64) << 8);
                    let mut rng = Rng::new(seed);
                    let mut cz_rng = Rng::new(seed ^ 0x5555_AAAA);
                    let mut gen_ops = OpCounts::default();

                    for idx in 0..n_trials {
                        // k = 2 L(2O) empty squarefree-chart negative control check on every k=2 trial
                        if k == 2 {
                            let x1 = base.fb_pts[idx % base.fb_pts.len()].x;
                            // L(2O) monic section A(X) = X - x1, B(X) = 0 => norm (X - x1)^2 = X^2 - 2*x1*X + x1^2
                            let u_l2o = [
                                ((x1 as u128 * x1 as u128) % (curve.p as u128)) as u64,
                                if x1 == 0 {
                                    0
                                } else {
                                    curve.p - ((2 * x1) % curve.p)
                                },
                                1u64,
                            ];
                            let mut q_ops = OpCounts::default();
                            if shared_coeff_l6o::poly_circuits::eval_quotient_mod_u_raw(
                                &u_l2o,
                                t,
                                base.c0,
                                curve.p,
                                &mut q_ops,
                            ) {
                                k2_l2o_sqfr_solutions += 1;
                            }
                        }

                        let class_id = idx & 3;
                        let (r_pt, s_vec, class_tag): (Pt, Vec<u64>, u8) = match class_id {
                            0 => {
                                let (rp, sv) =
                                    sample_planted_sqfr(curve, &base, k, &mut rng, &mut gen_ops);
                                (rp, sv, 0)
                            }
                            1 => {
                                let (rp, sv) =
                                    sample_planted_repeated(curve, &base, k, &mut rng, &mut gen_ops);
                                (rp, sv, 1)
                            }
                            2 if k >= 3 && !base.twist_x.is_empty() => {
                                let txi = base.twist_x[idx % base.twist_x.len()];
                                if let Some((rp, sv)) = plant_noncoprime_twist_spoof(
                                    curve,
                                    k,
                                    txi,
                                    &base.fb_pts,
                                    &mut gen_ops,
                                ) {
                                    (rp, sv, 2)
                                } else {
                                    let scalar = rng.next_nonzero_mod(curve.r);
                                    let rp = curve.scalar_mul(scalar, curve.g, &mut gen_ops);
                                    let sv: Vec<u64> =
                                        (0..(k - 1)).map(|_| rng.next_mod(curve.p)).collect();
                                    (rp, sv, 3)
                                }
                            }
                            _ => {
                                let scalar = rng.next_nonzero_mod(curve.r);
                                let rp = curve.scalar_mul(scalar, curve.g, &mut gen_ops);
                                let sv: Vec<u64> =
                                    (0..(k - 1)).map(|_| rng.next_mod(curve.p)).collect();
                                (rp, sv, 3)
                            }
                        };

                        let sec = SectionEval::build(curve, r_pt, k, &s_vec, &mut gen_ops);

                        let mut ops_pkm = OpCounts::default();
                        let t0 = Instant::now();
                        let pkm_roots = eval_per_root_pkm(
                            &sec,
                            t,
                            base.c0,
                            curve.p,
                            &mut cz_rng,
                            &mut ops_pkm,
                        );
                        tot_ns_pkm += t0.elapsed().as_nanos() as u64;
                        tot_ops_pkm += ops_pkm.ops30();

                        let mut ops_quo = OpCounts::default();
                        let t1 = Instant::now();
                        let quo_ok = eval_quotient_mod_u(&sec, t, base.c0, curve.p, &mut ops_quo);
                        tot_ns_quo += t1.elapsed().as_nanos() as u64;
                        tot_ops_quo += ops_quo.ops30();

                        let mut ops_gc = OpCounts::default();
                        let t2 = Instant::now();
                        let (gc_raw, gc_ok) =
                            eval_graeffe_cauchy(&sec, t, base.c0, curve.p, &mut ops_gc);
                        tot_ns_gc += t2.elapsed().as_nanos() as u64;
                        tot_ops_gc += ops_gc.ops30();

                        let mut ops_gs = OpCounts::default();
                        let t3 = Instant::now();
                        let gs_ok = eval_graeffe_sym(&sec, t, base.c0, curve.p, &mut ops_gs);
                        tot_ns_gs += t3.elapsed().as_nanos() as u64;
                        tot_ops_gs += ops_gs.ops30();

                        eval_count += 1;
                        let pkm_ok = pkm_roots.is_some();

                        // Verify 0 Abel-sum violations on every accepted coprime section!
                        if let Some(ref rts) = pkm_roots {
                            if sec
                                .recover_and_verify_abel(curve, r_pt, rts, &mut gen_ops)
                                .is_err()
                            {
                                abel_violations += 1;
                            }
                        }

                        match class_tag {
                            0 => {
                                sat_sqfr_count += 1;
                                if pkm_ok && quo_ok && gc_ok && gs_ok {
                                    sat_sqfr_all_agree += 1;
                                }
                            }
                            1 => {
                                sat_rep_count += 1;
                                if pkm_ok && gc_ok && gs_ok {
                                    sat_rep_graeffe_accept += 1;
                                }
                                if !quo_ok {
                                    sat_rep_quotient_reject += 1;
                                }
                            }
                            2 => {
                                spoof_count += 1;
                                if gc_raw {
                                    spoof_raw_graeffe_accept += 1;
                                }
                                if !pkm_ok && !quo_ok && !gc_ok && !gs_ok {
                                    spoof_guarded_reject += 1;
                                }
                            }
                            _ => {
                                unsat_count += 1;
                                // Note: a random section could accidentally split in B with tiny probability (~(|B|/p)^k / k!);
                                // what must NEVER disagree is pkm_ok == gc_ok == gs_ok!
                                assert_eq!(pkm_ok, gc_ok);
                                assert_eq!(gc_ok, gs_ok);
                                if !pkm_ok && !quo_ok && !gc_ok && !gs_ok {
                                    unsat_all_reject += 1;
                                }
                            }
                        }
                    }
                }

                let denom = eval_count.max(1) as f64;
                out.push(Panel1Cell {
                    curve_id: curve.id,
                    p: curve.p,
                    k,
                    t,
                    size_b: base.size_b,
                    usable_fb_x: base.fb_pts.len(),
                    trials_total: eval_count,
                    sat_sqfr_count,
                    sat_sqfr_all_agree,
                    sat_rep_count,
                    sat_rep_graeffe_accept,
                    sat_rep_quotient_reject,
                    spoof_count,
                    spoof_raw_graeffe_accept,
                    spoof_guarded_reject,
                    unsat_count,
                    unsat_all_reject,
                    k2_l2o_sqfr_solutions,
                    abel_violations,
                    mean_ops30_per_root_pkm: (tot_ops_pkm as f64) / denom,
                    mean_ops30_quotient_mod_u: (tot_ops_quo as f64) / denom,
                    mean_ops30_graeffe_cauchy: (tot_ops_gc as f64) / denom,
                    mean_ops30_graeffe_sym: (tot_ops_gs as f64) / denom,
                    mean_ns_per_root_pkm: (tot_ns_pkm as f64) / denom,
                    mean_ns_quotient_mod_u: (tot_ns_quo as f64) / denom,
                    mean_ns_graeffe_cauchy: (tot_ns_gc as f64) / denom,
                    mean_ns_graeffe_sym: (tot_ns_gs as f64) / denom,
                });
            }
        }
    }
    out
}

fn run_panel2_msolve(curves: &[Curve]) -> Vec<Panel2Cell> {
    let mut out = Vec::new();
    let kt_grid: &[(usize, &[u32])] = &[
        (2, &[1, 2, 3, 4]),
        (3, &[1, 2, 3, 4]),
        (4, &[1, 2]),
        (5, &[1, 2]),
    ];

    let mut work_tag = 10_000u64;
    for &(k, t_list) in kt_grid {
        for &t in t_list {
            let mut graeffe_censored = false;
            let mut quotient_censored = false;

            for curve in curves {
                let mut ops = OpCounts::default();
                let base = CosetBase::build(curve, t, &mut ops);
                let mut rng_a =
                    Rng::new(DOM_PANEL2_A ^ curve.p ^ ((k as u64) << 16) ^ ((t as u64) << 8));
                let mut rng_ap =
                    Rng::new(DOM_PANEL2_AP ^ curve.p ^ ((k as u64) << 16) ^ ((t as u64) << 8));
                let mut cz_rng = Rng::new(0xABCD_EF01 ^ curve.p);

                // Sample planted SAT probes on Stream A & Stream A', plus blind natural probe on Stream A
                let (r_sat_a, _s_sat_a) = if base.fb_pts.len() >= k {
                    sample_planted_sqfr(curve, &base, k, &mut rng_a, &mut ops)
                } else {
                    sample_planted_repeated(curve, &base, k, &mut rng_a, &mut ops)
                };
                let (r_sat_ap, _s_sat_ap) = if base.fb_pts.len() >= k {
                    sample_planted_sqfr(curve, &base, k, &mut rng_ap, &mut ops)
                } else {
                    sample_planted_repeated(curve, &base, k, &mut rng_ap, &mut ops)
                };
                let r_blind_a =
                    curve.scalar_mul(rng_a.next_nonzero_mod(curve.r), curve.g, &mut ops);

                let tasks: [(&'static str, &'static str, &'static str, Pt); 4] = [
                    ("msolve_f4_graeffe", "planted_sat", "A", r_sat_a),
                    ("msolve_f4_graeffe", "planted_sat", "A_prime", r_sat_ap),
                    ("msolve_f4_graeffe", "natural_blind", "A", r_blind_a),
                    ("msolve_f4_quotient", "planted_sat", "A", r_sat_a),
                ];

                for (sys_kind, probe_cls, stream_name, r_probe) in tasks {
                    let is_quo = sys_kind == "msolve_f4_quotient";
                    if (is_quo && quotient_censored) || (!is_quo && graeffe_censored) {
                        out.push(Panel2Cell {
                            curve_id: curve.id,
                            p: curve.p,
                            k,
                            t,
                            size_b: base.size_b,
                            usable_fb_x: base.fb_pts.len(),
                            system_kind: sys_kind,
                            probe_class: probe_cls,
                            stream: stream_name,
                            status: "censored_timeout",
                            input_max_deg: if is_quo {
                                2 * ((1usize << t).saturating_sub(k - 1)).max(1)
                            } else {
                                2 * (1usize << t)
                            },
                            input_total_terms: 0,
                            f4_rounds: 0,
                            d_reg: 0,
                            max_rows: 0,
                            matrix_width: 0,
                            f4_sparse_ops: 0,
                            f4_dense_ops: 0,
                            ideal_degree: 0,
                            fp_solutions_found: 0,
                            abel_violations: 0,
                            wall_ns: MSOLVE_TIMEOUT_MS * 1_000_000,
                        });
                        continue;
                    }

                    // Note: quotient_mod_u rejects repeated roots when |B_E| < k (e.g. k=4,5 at t=1 -> |B_E|=2);
                    // still solves cleanly to UNSAT (ideal_degree = 0)!
                    let eqs = if is_quo {
                        expand_quotient_system(curve, r_probe, k, t, base.c0)
                    } else {
                        expand_graeffe_system(curve, r_probe, k, t, base.c0)
                    };
                    work_tag += 1;
                    let res =
                        run_msolve_system(MSOLVE_BIN, &eqs, k - 1, curve.p, MSOLVE_TIMEOUT_MS, work_tag);

                    if res.status == MsolveStatus::CensoredTimeout {
                        if is_quo {
                            quotient_censored = true;
                        } else {
                            graeffe_censored = true;
                        }
                    }

                    let mut abel_violations = 0u64;
                    let mut coprime_valid_sols = 0usize;
                    for sol in &res.fp_solutions {
                        let sec = SectionEval::build(curve, r_probe, k, sol, &mut ops);
                        if !sec.is_coprime(curve.p, &mut ops) {
                            continue;
                        }
                        coprime_valid_sols += 1;
                        let u_poly = PolyFp::from_vec(sec.u_coeffs.clone());
                        if let Some(rts) =
                            split_all_fp_roots(&u_poly, curve.p, &mut cz_rng, &mut ops)
                        {
                            if sec
                                .recover_and_verify_abel(curve, r_probe, &rts, &mut ops)
                                .is_err()
                            {
                                abel_violations += 1;
                            }
                        } else {
                            abel_violations += 1;
                        }
                    }

                    out.push(Panel2Cell {
                        curve_id: curve.id,
                        p: curve.p,
                        k,
                        t,
                        size_b: base.size_b,
                        usable_fb_x: base.fb_pts.len(),
                        system_kind: sys_kind,
                        probe_class: probe_cls,
                        stream: stream_name,
                        status: match res.status {
                            MsolveStatus::Solved => "solved",
                            MsolveStatus::CensoredTimeout => "censored_timeout",
                        },
                        input_max_deg: res.input_max_deg,
                        input_total_terms: res.input_total_terms,
                        f4_rounds: res.f4_rounds,
                        d_reg: res.d_reg,
                        max_rows: res.max_rows,
                        matrix_width: res.max_cols,
                        f4_sparse_ops: res.f4_sparse_ops,
                        f4_dense_ops: res.f4_dense_ops,
                        ideal_degree: res.ideal_degree,
                        fp_solutions_found: coprime_valid_sols,
                        abel_violations,
                        wall_ns: res.wall_ns,
                    });
                }
            }
        }
    }
    out
}

fn summarize_solves(
    panel: &'static str,
    curve: &Curve,
    arm: &'static str,
    recs: &[BlindSolveRecord],
) -> Panel3GroupSummary {
    let n = recs.len();
    let verified_solves = recs.iter().filter(|r| r.verified).count();
    let abel_violations: u64 = recs.iter().map(|r| r.abel_violations).sum();
    let ops_vec: Vec<u64> = recs.iter().map(|r| r.ops30).collect();
    let ns_vec: Vec<u64> = recs.iter().map(|r| r.total_ns).collect();
    let tr_vec: Vec<u64> = recs.iter().map(|r| r.trials_or_steps).collect();
    let rel_vec: Vec<usize> = recs.iter().map(|r| r.full_relations).collect();
    let piv_vec: Vec<usize> = recs.iter().map(|r| r.echelon_pivots).collect();
    let sum_rep: usize = recs.iter().map(|r| r.repeated_root_relations).sum();

    let mean_ops30 = (ops_vec.iter().sum::<u64>() as f64) / (n.max(1) as f64);
    let mean_wall_ns = (ns_vec.iter().sum::<u64>() as f64) / (n.max(1) as f64);

    Panel3GroupSummary {
        panel,
        curve_id: curve.id,
        p: curve.p,
        log2_p: curve.log2_p,
        arm,
        n_solves: n,
        verified_solves,
        abel_violations,
        median_ops30: median_u64(ops_vec),
        mean_ops30,
        median_wall_ns: median_u64(ns_vec),
        mean_wall_ns,
        median_trials: median_u64(tr_vec),
        median_relations: median_usize(rel_vec),
        sum_repeated_root_relations: sum_rep,
        median_pivots: median_usize(piv_vec),
    }
}

fn run_panel3_blind_dlp(
    curves: &[Curve],
) -> (Vec<Panel3GroupSummary>, Vec<(String, &'static str, BlindSolveRecord)>) {
    let mut summaries = Vec::new();
    let mut all_raw = Vec::new();

    for curve in curves {
        eprintln!("[Panel 3a] running blind ECDLP on {} (p={})...", curve.id, curve.p);
        let mut gen_ops = OpCounts::default();
        let mut rng_ta = Rng::new(DOM_TARGETS_A ^ curve.p);
        let mut rng_tap = Rng::new(DOM_TARGETS_AP ^ curve.p);

        let mut targets: Vec<(&'static str, usize, u64, Pt)> = Vec::with_capacity(12);
        for idx in 0..8usize {
            let x = 2 + (rng_ta.next_u64() % (curve.r - 3));
            let q = curve.scalar_mul(x, curve.g, &mut gen_ops);
            targets.push(("A", idx, x, q));
        }
        for idx in 0..4usize {
            let x = 2 + (rng_tap.next_u64() % (curve.r - 3));
            let q = curve.scalar_mul(x, curve.g, &mut gen_ops);
            targets.push(("A_prime", idx, x, q));
        }

        let mut recs_pkm = Vec::with_capacity(12);
        let mut recs_quo = Vec::with_capacity(12);
        let mut recs_gra = Vec::with_capacity(12);
        let mut recs_mitm = Vec::with_capacity(12);
        let mut recs_rho = Vec::with_capacity(12);

        for &(stream_name, t_idx, secret_x, q_pt) in &targets {
            let is_ap = stream_name == "A_prime";
            let s_shared = (if is_ap {
                DOM_PANEL3_SHARED_AP
            } else {
                DOM_PANEL3_SHARED_A
            }) ^ curve.p
                ^ ((t_idx as u64) << 12);
            let s_mitm = (if is_ap {
                DOM_PANEL3_MITM_AP
            } else {
                DOM_PANEL3_MITM_A
            }) ^ curve.p
                ^ ((t_idx as u64) << 12);
            let s_rho = (if is_ap {
                DOM_PANEL3_RHO_AP
            } else {
                DOM_PANEL3_RHO_A
            }) ^ curve.p
                ^ ((t_idx as u64) << 12);

            let r_pkm = solve_l6o_shared_dlp(curve, q_pt, s_shared, SharedDlpMode::PerRootPkm);
            assert_eq!(r_pkm.recovered_x, secret_x);
            let r_quo = solve_l6o_shared_dlp(curve, q_pt, s_shared, SharedDlpMode::QuotientModU);
            assert_eq!(r_quo.recovered_x, secret_x);
            let r_gra = solve_l6o_shared_dlp(curve, q_pt, s_shared, SharedDlpMode::GraeffeTower);
            assert_eq!(r_gra.recovered_x, secret_x);
            let r_mitm = solve_engineered_mitm_l6o_dlp(curve, q_pt, s_mitm);
            assert_eq!(r_mitm.recovered_x, secret_x);
            let r_rho = solve_cyclefree_pollard_rho(curve, q_pt, s_rho);
            assert_eq!(r_rho.recovered_x, secret_x);

            all_raw.push((curve.id.to_string(), stream_name, r_pkm.clone()));
            all_raw.push((curve.id.to_string(), stream_name, r_quo.clone()));
            all_raw.push((curve.id.to_string(), stream_name, r_gra.clone()));
            all_raw.push((curve.id.to_string(), stream_name, r_mitm.clone()));
            all_raw.push((curve.id.to_string(), stream_name, r_rho.clone()));

            recs_pkm.push(r_pkm);
            recs_quo.push(r_quo);
            recs_gra.push(r_gra);
            recs_mitm.push(r_mitm);
            recs_rho.push(r_rho);
        }

        summaries.push(summarize_solves(
            "panel3a_l6o",
            curve,
            "per_root_pkm_l6o_dlp",
            &recs_pkm,
        ));
        summaries.push(summarize_solves(
            "panel3a_l6o",
            curve,
            "quotient_mod_u_l6o_dlp",
            &recs_quo,
        ));
        summaries.push(summarize_solves(
            "panel3a_l6o",
            curve,
            "graeffe_tower_l6o_dlp",
            &recs_gra,
        ));
        summaries.push(summarize_solves(
            "panel3a_l6o",
            curve,
            "engineered_mitm_l6o_dlp",
            &recs_mitm,
        ));
        summaries.push(summarize_solves(
            "panel3a_l6o",
            curve,
            "cyclefree_pollard_rho",
            &recs_rho,
        ));
    }

    // Sub-Panel 3b: End-to-end msolve Gröbner F4 blind ECDLP on c12_3329 (2 Stream A + 2 Stream A')
    let aux = aux_f4_curve();
    eprintln!(
        "[Panel 3b] running end-to-end msolve F4 blind ECDLP on {} (p={})...",
        aux.id, aux.p
    );
    let mut gen_ops = OpCounts::default();
    let mut rng_ta = Rng::new(DOM_TARGETS_A ^ aux.p);
    let mut rng_tap = Rng::new(DOM_TARGETS_AP ^ aux.p);
    let mut aux_targets = Vec::with_capacity(4);
    for idx in 0..2usize {
        let x = 2 + (rng_ta.next_u64() % (aux.r - 3));
        aux_targets.push(("A", idx, x, aux.scalar_mul(x, aux.g, &mut gen_ops)));
    }
    for idx in 0..2usize {
        let x = 2 + (rng_tap.next_u64() % (aux.r - 3));
        aux_targets.push(("A_prime", idx, x, aux.scalar_mul(x, aux.g, &mut gen_ops)));
    }
    let mut recs_f4 = Vec::with_capacity(4);
    let mut recs_mitm_k3 = Vec::with_capacity(4);
    let mut recs_rho_aux = Vec::with_capacity(4);
    for &(stream_name, t_idx, secret_x, q_pt) in &aux_targets {
        let is_ap = stream_name == "A_prime";
        let s_f4 = (if is_ap { DOM_PANEL2_AP } else { DOM_PANEL2_A }) ^ aux.p ^ ((t_idx as u64) << 12);
        let s_m3 = (if is_ap {
            DOM_PANEL3_MITM_AP
        } else {
            DOM_PANEL3_MITM_A
        }) ^ aux.p
            ^ ((t_idx as u64) << 12);
        let s_rh = (if is_ap {
            DOM_PANEL3_RHO_AP
        } else {
            DOM_PANEL3_RHO_A
        }) ^ aux.p
            ^ ((t_idx as u64) << 12);

        let r_f4 = solve_msolve_f4_e2e_dlp(&aux, q_pt, s_f4, MSOLVE_BIN, MSOLVE_TIMEOUT_MS);
        assert_eq!(r_f4.recovered_x, secret_x);
        let r_m3 = solve_engineered_mitm_k3_dlp(&aux, q_pt, s_m3);
        assert_eq!(r_m3.recovered_x, secret_x);
        let r_rh = solve_cyclefree_pollard_rho(&aux, q_pt, s_rh);
        assert_eq!(r_rh.recovered_x, secret_x);

        all_raw.push((aux.id.to_string(), stream_name, r_f4.clone()));
        all_raw.push((aux.id.to_string(), stream_name, r_m3.clone()));
        all_raw.push((aux.id.to_string(), stream_name, r_rh.clone()));

        recs_f4.push(r_f4);
        recs_mitm_k3.push(r_m3);
        recs_rho_aux.push(r_rh);
    }
    summaries.push(summarize_solves(
        "panel3b_f4_e2e",
        &aux,
        "msolve_f4_shared_dlp",
        &recs_f4,
    ));
    summaries.push(summarize_solves(
        "panel3b_f4_e2e",
        &aux,
        "engineered_mitm_k3_dlp",
        &recs_mitm_k3,
    ));
    summaries.push(summarize_solves(
        "panel3b_f4_e2e",
        &aux,
        "cyclefree_pollard_rho",
        &recs_rho_aux,
    ));

    (summaries, all_raw)
}

fn fit_f4_exponent_e(panel2: &[Panel2Cell], k: usize, sys_kind: &str) -> Option<(f64, f64)> {
    // Average sparse_ops and matrix_width per t across solved planted_sat cells for given (k, sys_kind)
    let mut by_t: Vec<(u32, f64, f64)> = Vec::new();
    for t in 1..=4u32 {
        let matching: Vec<&Panel2Cell> = panel2
            .iter()
            .filter(|c| {
                c.k == k
                    && c.t == t
                    && c.system_kind == sys_kind
                    && c.probe_class == "planted_sat"
                    && c.status == "solved"
            })
            .collect();
        if !matching.is_empty() {
            let mean_ops = (matching.iter().map(|c| c.f4_sparse_ops).sum::<u64>() as f64)
                / (matching.len() as f64);
            let mean_w = (matching.iter().map(|c| c.matrix_width).sum::<usize>() as f64)
                / (matching.len() as f64);
            if mean_ops > 0.0 && mean_w > 0.0 {
                by_t.push((t, mean_ops.log2(), mean_w.log2()));
            }
        }
    }
    if by_t.len() < 2 {
        return None;
    }
    // OLS slope of log2(ops) and log2(matrix_width) against t = log2(|B|)
    let n = by_t.len() as f64;
    let sum_t: f64 = by_t.iter().map(|x| x.0 as f64).sum();
    let sum_tt: f64 = by_t.iter().map(|x| (x.0 as f64) * (x.0 as f64)).sum();
    let sum_ops: f64 = by_t.iter().map(|x| x.1).sum();
    let sum_t_ops: f64 = by_t.iter().map(|x| (x.0 as f64) * x.1).sum();
    let sum_w: f64 = by_t.iter().map(|x| x.2).sum();
    let sum_t_w: f64 = by_t.iter().map(|x| (x.0 as f64) * x.2).sum();
    let denom = n * sum_tt - sum_t * sum_t;
    if denom.abs() < 1e-12 {
        return None;
    }
    let e_ops = (n * sum_t_ops - sum_t * sum_ops) / denom;
    let e_width = (n * sum_t_w - sum_t * sum_w) / denom;
    Some((e_ops, e_width))
}

fn format_measurements_json(
    elapsed_s: f64,
    rss_kb: u64,
    p1: &[Panel1Cell],
    p2: &[Panel2Cell],
    p3_sum: &[Panel3GroupSummary],
    p3_raw: &[(String, &'static str, BlindSolveRecord)],
) -> String {
    let total_blind = p3_raw.len();
    let verified_blind = p3_raw.iter().filter(|(_, _, r)| r.verified).count();
    let total_abel_violations: u64 = p1.iter().map(|c| c.abel_violations).sum::<u64>()
        + p2.iter().map(|c| c.abel_violations).sum::<u64>()
        + p3_raw.iter().map(|(_, _, r)| r.abel_violations).sum::<u64>();

    let mut f4_slopes_json = Vec::new();
    for k in [2usize, 3, 4, 5] {
        for sys in ["msolve_f4_graeffe", "msolve_f4_quotient"] {
            let gate_e = (k as f64) / 2.0 - 1.0;
            let (e_ops, e_width) = fit_f4_exponent_e(p2, k, sys).unwrap_or((0.0, 0.0));
            let passes_gate = e_ops > 0.0 && e_ops < gate_e;
            f4_slopes_json.push(format!(
                "    {{\"k\": {}, \"system\": \"{}\", \"e_sparse_ops\": {:.4}, \"e_matrix_width\": {:.4}, \"strict_gate_e_lt\": {:.2}, \"passes_gate\": {}}}",
                k, sys, e_ops, e_width, gate_e, passes_gate
            ));
        }
    }

    // Check frozen falsifier at largest primary prime `c20_786433`
    let get_c20 = |arm: &str| -> (u64, u64) {
        p3_sum
            .iter()
            .find(|s| s.curve_id == "c20_786433" && s.arm == arm)
            .map(|s| (s.median_ops30, s.median_wall_ns))
            .unwrap_or((u64::MAX, u64::MAX))
    };
    let (gra_ops, gra_ns) = get_c20("graeffe_tower_l6o_dlp");
    let (quo_ops, quo_ns) = get_c20("quotient_mod_u_l6o_dlp");
    let (mitm_ops, mitm_ns) = get_c20("engineered_mitm_l6o_dlp");
    let (rho_ops, rho_ns) = get_c20("cyclefree_pollard_rho");

    let any_e_passes = [3usize, 4, 5].iter().any(|&k| {
        let gate = (k as f64) / 2.0 - 1.0;
        ["msolve_f4_graeffe", "msolve_f4_quotient"]
            .iter()
            .any(|&sys| {
                fit_f4_exponent_e(p2, k, sys)
                    .map(|(e_ops, _)| e_ops < gate)
                    .unwrap_or(false)
            })
    });
    let shared_beats_both_at_c20 = ((gra_ops < mitm_ops && gra_ops < rho_ops)
        && (gra_ns < mitm_ns && gra_ns < rho_ns))
        || ((quo_ops < mitm_ops && quo_ops < rho_ops) && (quo_ns < mitm_ns && quo_ns < rho_ns));
    let falsifier_triggered =
        verified_blind == total_blind && any_e_passes && shared_beats_both_at_c20;

    let mut s = String::with_capacity(512 * 1024);
    s.push_str("{\n");
    s.push_str("  \"schema\": \"shared_coeff_l6o.measurements/v1\",\n");
    s.push_str("  \"experiment_id\": \"SHARED-COEFF-MEMBERSHIP-L6O-20261222\",\n");
    s.push_str("  \"atlas_lead_id\": \"LEAD-ICP-shared-coefficient-membership\",\n");
    s.push_str(&format!("  \"elapsed_s\": {:.4},\n", elapsed_s));
    s.push_str(&format!("  \"peak_rss_kb\": {},\n", rss_kb));
    s.push_str(&format!("  \"total_blind_solves\": {},\n", total_blind));
    s.push_str(&format!("  \"verified_blind_solves\": {},\n", verified_blind));
    s.push_str(&format!(
        "  \"exact_recovery_rate\": {:.6},\n",
        (verified_blind as f64) / (total_blind.max(1) as f64)
    ));
    s.push_str(&format!(
        "  \"total_abel_violations\": {},\n",
        total_abel_violations
    ));
    s.push_str(&format!("  \"panel1_census_cells\": {},\n", p1.len()));
    s.push_str(&format!("  \"panel2_msolve_runs\": {},\n", p2.len()));
    s.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));

    s.push_str("  \"f4_pdp_exponents\": [\n");
    s.push_str(&f4_slopes_json.join(",\n"));
    s.push_str("\n  ],\n");

    s.push_str("  \"panel1_census\": [\n");
    for (i, c) in p1.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"curve_id\": \"{}\", \"p\": {}, \"k\": {}, \"t\": {}, \"size_b\": {}, \"usable_fb_x\": {}, \"trials_total\": {}, \"sat_sqfr_count\": {}, \"sat_sqfr_all_agree\": {}, \"sat_rep_count\": {}, \"sat_rep_graeffe_accept\": {}, \"sat_rep_quotient_reject\": {}, \"spoof_count\": {}, \"spoof_raw_graeffe_accept\": {}, \"spoof_guarded_reject\": {}, \"unsat_count\": {}, \"unsat_all_reject\": {}, \"k2_l2o_sqfr_solutions\": {}, \"abel_violations\": {}, \"mean_ops30_per_root_pkm\": {:.2}, \"mean_ops30_quotient_mod_u\": {:.2}, \"mean_ops30_graeffe_cauchy\": {:.2}, \"mean_ops30_graeffe_sym\": {:.2}, \"mean_ns_per_root_pkm\": {:.1}, \"mean_ns_quotient_mod_u\": {:.1}, \"mean_ns_graeffe_cauchy\": {:.1}, \"mean_ns_graeffe_sym\": {:.1}}}{}\n",
            c.curve_id, c.p, c.k, c.t, c.size_b, c.usable_fb_x, c.trials_total,
            c.sat_sqfr_count, c.sat_sqfr_all_agree,
            c.sat_rep_count, c.sat_rep_graeffe_accept, c.sat_rep_quotient_reject,
            c.spoof_count, c.spoof_raw_graeffe_accept, c.spoof_guarded_reject,
            c.unsat_count, c.unsat_all_reject, c.k2_l2o_sqfr_solutions, c.abel_violations,
            c.mean_ops30_per_root_pkm, c.mean_ops30_quotient_mod_u, c.mean_ops30_graeffe_cauchy, c.mean_ops30_graeffe_sym,
            c.mean_ns_per_root_pkm, c.mean_ns_quotient_mod_u, c.mean_ns_graeffe_cauchy, c.mean_ns_graeffe_sym,
            if i + 1 < p1.len() { "," } else { "" }
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel2_msolve\": [\n");
    for (i, c) in p2.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"curve_id\": \"{}\", \"p\": {}, \"k\": {}, \"t\": {}, \"size_b\": {}, \"usable_fb_x\": {}, \"system_kind\": \"{}\", \"probe_class\": \"{}\", \"stream\": \"{}\", \"status\": \"{}\", \"input_max_deg\": {}, \"input_total_terms\": {}, \"f4_rounds\": {}, \"d_reg\": {}, \"max_rows\": {}, \"matrix_width\": {}, \"f4_sparse_ops\": {}, \"f4_dense_ops\": {}, \"ideal_degree\": {}, \"fp_solutions_found\": {}, \"abel_violations\": {}, \"wall_ns\": {}}}{}\n",
            c.curve_id, c.p, c.k, c.t, c.size_b, c.usable_fb_x,
            c.system_kind, c.probe_class, c.stream, c.status,
            c.input_max_deg, c.input_total_terms, c.f4_rounds, c.d_reg, c.max_rows, c.matrix_width,
            c.f4_sparse_ops, c.f4_dense_ops, c.ideal_degree, c.fp_solutions_found, c.abel_violations, c.wall_ns,
            if i + 1 < p2.len() { "," } else { "" }
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3_summaries\": [\n");
    for (i, g) in p3_sum.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"panel\": \"{}\", \"curve_id\": \"{}\", \"p\": {}, \"log2_p\": {:.2}, \"arm\": \"{}\", \"n_solves\": {}, \"verified_solves\": {}, \"abel_violations\": {}, \"median_ops30\": {}, \"mean_ops30\": {:.2}, \"median_wall_ns\": {}, \"mean_wall_ns\": {:.1}, \"median_trials\": {}, \"median_relations\": {}, \"sum_repeated_root_relations\": {}, \"median_pivots\": {}}}{}\n",
            g.panel, g.curve_id, g.p, g.log2_p, g.arm, g.n_solves, g.verified_solves, g.abel_violations,
            g.median_ops30, g.mean_ops30, g.median_wall_ns, g.mean_wall_ns,
            g.median_trials, g.median_relations, g.sum_repeated_root_relations, g.median_pivots,
            if i + 1 < p3_sum.len() { "," } else { "" }
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3_solves\": [\n");
    for (i, (cid, stream_name, r)) in p3_raw.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"curve_id\": \"{}\", \"stream\": \"{}\", \"arm\": \"{}\", \"recovered_x\": {}, \"verified\": {}, \"abel_violations\": {}, \"trials_or_steps\": {}, \"full_relations\": {}, \"repeated_root_relations\": {}, \"echelon_pivots\": {}, \"ops30\": {}, \"fp_mul\": {}, \"fp_sqr\": {}, \"fp_inv\": {}, \"fr_mul\": {}, \"fr_inv\": {}, \"table_ops\": {}, \"f4_la_ops\": {}, \"setup_ns\": {}, \"search_ns\": {}, \"total_ns\": {}}}{}\n",
            cid, stream_name, r.arm, r.recovered_x, r.verified, r.abel_violations,
            r.trials_or_steps, r.full_relations, r.repeated_root_relations, r.echelon_pivots,
            r.ops30, r.ops.fp_mul, r.ops.fp_sqr, r.ops.fp_inv, r.ops.fr_mul, r.ops.fr_inv,
            r.ops.table_ops, r.ops.f4_la_ops, r.setup_ns, r.search_ns, r.total_ns,
            if i + 1 < p3_raw.len() { "," } else { "" }
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let t_total = Instant::now();
    let curves = primary_curves();

    eprintln!("[1/3] Running Panel 1: L((k+1)O) Chart Correspondence & Membership Circuit Census...");
    let p1 = run_panel1_census(&curves);
    eprintln!(
        "      Panel 1 complete ({} cells, {:.2} s)",
        p1.len(),
        t_total.elapsed().as_secs_f64()
    );

    eprintln!("[2/3] Running Panel 2: Symbolic Expansion & msolve Gröbner F4 Scaling...");
    let p2 = run_panel2_msolve(&curves);
    eprintln!(
        "      Panel 2 complete ({} msolve runs, {:.2} s)",
        p2.len(),
        t_total.elapsed().as_secs_f64()
    );

    eprintln!("[3/3] Running Panel 3: Complete Cold Blind ECDLP Recovery (Stream A + A')...");
    let (p3_sum, p3_raw) = run_panel3_blind_dlp(&curves);
    let elapsed_s = t_total.elapsed().as_secs_f64();
    let rss_kb = peak_rss_kb();
    eprintln!(
        "      Panel 3 complete ({} blind solves, total elapsed {:.2} s, peak RSS {} KiB)",
        p3_raw.len(),
        elapsed_s,
        rss_kb
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create results directory");
        }
    }
    let json = format_measurements_json(elapsed_s, rss_kb, &p1, &p2, &p3_sum, &p3_raw);
    fs::write(&out_path, json).expect("write measurements.json");
    eprintln!("Wrote {}", out_path.display());
}
