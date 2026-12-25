#![forbid(unsafe_code)]

mod cover;
mod curve;
mod field;
mod linalg;
mod nagao_f4;
mod rng;
mod walk;

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::time::Instant;

use cover::{
    build_sieve_setup, collect_small_prime_e2e, run_sieve_sample, Cover, FactorBase, Hyp, SieveArm,
};
use curve::{
    generate_weak_instance, rho_calibrate_w16, rho_solve_w16, EllE, C_ADD_E_U1,
};
use field::{Fq3, OpCount};
use linalg::{calibrate_sparse_wiedemann, solve_e2e_dlp_mod_l};
use nagao_f4::{build_nagao_system, run_nagao_macaulay_f4};
use rng::{JsonVal, SplitMix64};
use walk::{
    run_density_audit, run_live_walks, run_prime_field_nontransfer_check, run_step_cost_probe,
    WalkStepCostRow,
};

/// Compute Section 5a GAE ratio at weight w in {0, 0.1, 1}:
/// (muls_c / 331 + w * nat_c) / (muls_r / 331 + w * nat_r).
fn gae_ratio(muls_c: f64, nat_c: f64, muls_r: f64, nat_r: f64, w: f64) -> f64 {
    let c = muls_c / (C_ADD_E_U1 as f64) + w * nat_c;
    let r = muls_r / (C_ADD_E_U1 as f64) + w * nat_r;
    c / r.max(1e-12)
}

/// Like-for-like S+ / (rho S+) pricing every fp_add and native_op at 1 F_p mul on both arms.
fn s_plus_ratio(muls_c: f64, adds_c: f64, nat_c: f64, muls_r: f64, adds_r: f64, nat_r: f64) -> f64 {
    (muls_c + adds_c + nat_c) / (muls_r + adds_r + nat_r).max(1e-12)
}

fn fmt_f(x: f64) -> String {
    if x.is_nan() || x.is_infinite() {
        "null".to_string()
    } else {
        format!("{x:.6}")
    }
}

fn json_band_block(
    muls_c: f64,
    adds_c: f64,
    nat_c: f64,
    muls_r: f64,
    adds_r: f64,
    nat_r: f64,
) -> String {
    let sp = s_plus_ratio(muls_c, adds_c, nat_c, muls_r, adds_r, nat_r);
    let lb0 = gae_ratio(muls_c, nat_c, muls_r, nat_r, 0.0);
    let lb01 = gae_ratio(muls_c, nat_c, muls_r, nat_r, 0.1);
    let lb1 = gae_ratio(muls_c, nat_c, muls_r, nat_r, 1.0);
    let la0 = gae_ratio(muls_c, adds_c + nat_c, muls_r, adds_r + nat_r, 0.0);
    let la01 = gae_ratio(muls_c, adds_c + nat_c, muls_r, adds_r + nat_r, 0.1);
    let la1 = gae_ratio(muls_c, adds_c + nat_c, muls_r, adds_r + nat_r, 1.0);
    format!(
        "{{\"s_over_rho\":{},\"s_plus_over_rho_s_plus\":{},\"layer_b_w0\":{},\"layer_b_w01\":{},\"layer_b_w1\":{},\"layer_a_plus_w0\":{},\"layer_a_plus_w01\":{},\"layer_a_plus_w1\":{}}}",
        fmt_f(lb0),
        fmt_f(sp),
        fmt_f(lb0),
        fmt_f(lb01),
        fmt_f(lb1),
        fmt_f(la0),
        fmt_f(la01),
        fmt_f(la1)
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = JsonVal::parse(&seeds_text).expect("parse SEEDS.json");
    let streams = cfg.get("streams").unwrap();

    // ── PANEL 3 FIRST (step costs are reused to price walk-charged generic curves in Panel 2!) ──
    let t_p3 = Instant::now();
    let p3_params = cfg.get("panel3_params").unwrap();
    let mut rng_dens = SplitMix64::new(streams.get("panel3_density_sample").unwrap().as_u64().unwrap());
    let mut rng_walk = SplitMix64::new(streams.get("panel3_walk_trials").unwrap().as_u64().unwrap());
    let mut rng_step = SplitMix64::new(streams.get("panel3_step_cost_probe").unwrap().as_u64().unwrap());

    let dens_primes: Vec<u64> = p3_params
        .get("density_primes")
        .unwrap()
        .as_arr()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap())
        .collect();
    let dens_samples_obj = p3_params.get("density_samples_by_prime").unwrap();
    let walk_primes: Vec<u64> = p3_params
        .get("live_walk_primes")
        .unwrap()
        .as_arr()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap())
        .collect();
    let walk_trials_obj = p3_params.get("live_walk_trials_by_prime").unwrap();
    let walk_caps_obj = p3_params.get("live_walk_step_cap_by_prime").unwrap();
    let step_primes: Vec<u64> = p3_params
        .get("step_cost_primes")
        .unwrap()
        .as_arr()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap())
        .collect();
    let step_probes = p3_params.get("step_cost_probes_per_prime").unwrap().as_usize().unwrap();

    let dens_tasks: Vec<(u64, u64, u64)> = dens_primes
        .iter()
        .map(|&p| {
            let ns = dens_samples_obj.get(&p.to_string()).unwrap().as_u64().unwrap();
            (p, ns, rng_dens.next_u64())
        })
        .collect();
    let walk_tasks: Vec<(u64, usize, u64, bool, u64)> = walk_primes
        .iter()
        .flat_map(|&p| {
            let nt = walk_trials_obj.get(&p.to_string()).unwrap().as_usize().unwrap();
            let cap = walk_caps_obj.get(&p.to_string()).unwrap().as_u64().unwrap();
            [
                (p, nt, cap, false, rng_walk.next_u64()),
                (p, nt, cap, true, rng_walk.next_u64()),
            ]
        })
        .collect();
    let step_tasks: Vec<(u64, usize, u64)> = step_primes
        .iter()
        .map(|&p| (p, step_probes, rng_step.next_u64()))
        .collect();

    let (density_rows, live_walk_rows, step_cost_vec) = std::thread::scope(|sc| {
        let dh: Vec<_> = dens_tasks
            .into_iter()
            .map(|(p, ns, s)| {
                sc.spawn(move || {
                    let mut r = SplitMix64::new(s);
                    run_density_audit(p, ns, &mut r)
                })
            })
            .collect();
        let wh: Vec<_> = walk_tasks
            .into_iter()
            .map(|(p, nt, cap, u3, s)| {
                sc.spawn(move || {
                    let mut r = SplitMix64::new(s);
                    run_live_walks(p, nt, cap, u3, &mut r)
                })
            })
            .collect();
        let sh: Vec<_> = step_tasks
            .into_iter()
            .map(|(p, pr, s)| {
                sc.spawn(move || {
                    let mut r = SplitMix64::new(s);
                    (p, run_step_cost_probe(p, pr, &mut r))
                })
            })
            .collect();
        (
            dh.into_iter().map(|h| h.join().unwrap()).collect::<Vec<_>>(),
            wh.into_iter().map(|h| h.join().unwrap()).collect::<Vec<_>>(),
            sh.into_iter().map(|h| h.join().unwrap()).collect::<Vec<_>>(),
        )
    });
    let mut step_cost_map: BTreeMap<u64, WalkStepCostRow> = BTreeMap::new();
    for (p, row) in step_cost_vec {
        step_cost_map.insert(p, row);
    }
    let pf_check = run_prime_field_nontransfer_check(&step_primes);
    let p3_ms = t_p3.elapsed().as_secs_f64() * 1e3;
    eprintln!("[phase] Panel 3 done in {:.2}s", p3_ms / 1e3);

    // ── PANEL 1: Exact E(F_{p^6}) Weak-Class Cover & Verified E2E Solves (p in {17, 37, 53, 101}) ──
    let t_p1 = Instant::now();
    let p1_primes: Vec<u64> = cfg
        .get("panel1_primes")
        .unwrap()
        .as_arr()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap())
        .collect();
    let p1_counts = cfg.get("panel1_curves_per_prime").unwrap();
    let p1_params = cfg.get("panel1_params").unwrap();
    let rho_w = p1_params.get("rho_walk_width").unwrap().as_usize().unwrap();
    let rho_r = p1_params.get("rho_branch_table").unwrap().as_usize().unwrap();
    let hom_checks = p1_params.get("homomorphism_checks_per_curve").unwrap().as_usize().unwrap();
    let p1_nagao_probes = p1_params.get("nagao_f4_probes_per_curve").unwrap().as_usize().unwrap();

    let mut rng_p1_curve = SplitMix64::new(streams.get("panel1_curve_gen").unwrap().as_u64().unwrap());
    let mut rng_p1_k = SplitMix64::new(streams.get("panel1_target_k").unwrap().as_u64().unwrap());
    let mut rng_p1_cov = SplitMix64::new(streams.get("panel1_cover_search").unwrap().as_u64().unwrap());
    let mut rng_p1_rho = SplitMix64::new(streams.get("panel1_rho_walks").unwrap().as_u64().unwrap());

    let mut p1_json_rows = Vec::new();
    let mut p1_total_curves = 0usize;
    let mut p1_cover_verified = 0usize;
    let mut p1_rho_verified = 0usize;
    let mut p1_hom_passed = 0usize;
    let mut p1_hom_tried = 0usize;
    let mut p1_total_rels_verified = 0usize;
    let mut p1_nagao_unit_ok = 0usize;
    let mut p1_nagao_total = 0usize;

    for &p in &p1_primes {
        let n_curves = p1_counts.get(&p.to_string()).unwrap().as_usize().unwrap();
        let f = Fq3::new(p);
        for cid in 0..n_curves {
            p1_total_curves += 1;
            let inst = generate_weak_instance(&f, &mut rng_p1_curve);
            let ec = EllE::new(&f, inst.alpha);
            let cov = Cover::new(&f, inst.alpha).expect("weak curve admits genus-3 cover");
            let k_true = rng_p1_k.gen_range_u64(inst.l - 2) + 1;
            let q_pt = ec.mul_u64(&inst.gen_p, k_true);

            // 1. Homomorphism verification
            let (hp, ht) = cov.verify_homomorphism(&f, &ec, inst.gen_p, inst.l, hom_checks, &mut rng_p1_cov);
            p1_hom_passed += hp;
            p1_hom_tried += ht;

            // 2. Factor base & cover transfer
            let base = FactorBase::build(&f.f, &cov.hx, &mut rng_p1_cov);
            let phi_p = cov.transfer(&f, &inst.gen_p).expect("transfer(P)");
            let phi_q = cov.transfer(&f, &q_pt).expect("transfer(Q)");
            let jac = Hyp {
                f: &f.f,
                h: cov.hx.clone(),
                g: 3,
            };
            // Verify Phi(Q) == [k_true] Phi(P)
            let transfer_exact = jac.mul_u64(&phi_p, k_true) == phi_q;
            assert!(transfer_exact, "Phi([k]P) != Phi(Q)");

            // 3. Nagao 6-variable F4 probe on this curve
            let mut nagao_muls_sum = 0u64;
            let mut nagao_adds_sum = 0u64;
            let mut nagao_nat_sum = 0u64;
            let mut nagao_delta = 0usize;
            for pr_i in 0..p1_nagao_probes {
                let d_probe = jac.mul_u64(&phi_p, (pr_i as u64) + 3);
                let eqs = build_nagao_system(&f.f, &cov.hx, &d_probe);
                let nrep = run_nagao_macaulay_f4(&f.f, &eqs, 4);
                p1_nagao_total += 1;
                if nrep.unit_pivot_verified {
                    p1_nagao_unit_ok += 1;
                }
                nagao_muls_sum += nrep.ops.fp_muls;
                nagao_adds_sum += nrep.ops.fp_adds;
                nagao_nat_sum += nrep.ops.native_ops;
                nagao_delta = nrep.staircase_delta;
            }

            // 4. Full E2E Cover relation collection + sparse 2-core + Z/lZ LA + DLP recovery!
            let cdata = collect_small_prime_e2e(
                &f.f,
                &cov,
                &base,
                &phi_p,
                &phi_q,
                inst.l,
                &mut rng_p1_cov,
            );
            p1_total_rels_verified += cdata.total_relations_verified;
            let e2e = solve_e2e_dlp_mod_l(
                base.len(),
                &cdata.relations,
                inst.l,
                &f.f.cnt,
            )
            .expect("E2E Z/lZ linear algebra solves DLP");
            let cov_ok = e2e.k_rec == k_true && ec.mul_u64(&inst.gen_p, e2e.k_rec) == q_pt;
            if cov_ok {
                p1_cover_verified += 1;
            }

            let mut cov_total = cdata.ops;
            cov_total.add_assign(e2e.la_ops);

            // 5. Matched W=16 cycle-free negation Pollard rho on the EXACT same (E, l, P, Q)
            let rho = rho_solve_w16(&ec, inst.l, inst.gen_p, q_pt, rho_w, rho_r, &mut rng_p1_rho);
            let rho_ok = rho.verified && rho.k_rec == k_true;
            if rho_ok {
                p1_rho_verified += 1;
            }
            eprintln!(
                "[P1 p={} cid={}] cover={} rho={} rels={} (sieve={}, lp={}) rho_steps={}",
                p, cid, cov_ok, rho_ok, cdata.relations.len(), cdata.sieve_relations_found, cdata.lp_quad_merges, rho.steps
            );

            let u1_band = json_band_block(
                cov_total.fp_muls as f64,
                cov_total.fp_adds as f64,
                cov_total.native_ops as f64,
                rho.u1_ops.fp_muls as f64,
                rho.u1_ops.fp_adds as f64,
                rho.u1_ops.native_ops as f64,
            );
            let u2_band = json_band_block(
                cov_total.fp_muls as f64,
                cov_total.fp_adds as f64,
                cov_total.native_ops as f64,
                rho.u2_muls_equiv,
                rho.u1_ops.fp_adds as f64,
                rho.u1_ops.native_ops as f64,
            );

            p1_json_rows.push(format!(
                concat!(
                    "{{\"p\":{},\"curve_id\":{},\"l\":{},\"l_bits\":{},\"fb_size\":{},",
                    "\"hom_passed\":{},\"hom_tried\":{},\"transfer_exact\":{},",
                    "\"pure_fb_rels\":{},\"lp_quad_merges\":{},\"sieve_rels\":{},",
                    "\"core_rows\":{},\"core_cols\":{},",
                    "\"cover_verified\":{},\"rho_verified\":{},",
                    "\"cover_muls\":{},\"cover_adds\":{},\"cover_native\":{},",
                    "\"la_muls\":{},\"la_adds\":{},\"la_native\":{},",
                    "\"nagao_d4_muls_mean\":{},\"nagao_d4_adds_mean\":{},\"nagao_d4_native_mean\":{},\"nagao_d4_delta\":{},",
                    "\"rho_steps\":{},\"rho_steps_over_sqrt_l\":{},\"rho_u1_muls\":{},\"rho_u2_muls\":{},\"rho_adds\":{},\"rho_native\":{},",
                    "\"weak_u1\":{},\"weak_u2\":{}}}"
                ),
                p,
                cid,
                inst.l,
                64 - inst.l.leading_zeros(),
                base.len(),
                hp,
                ht,
                transfer_exact,
                cdata.relations.len(),
                cdata.lp_quad_merges,
                cdata.sieve_relations_found,
                e2e.core_rows,
                e2e.core_cols,
                cov_ok,
                rho_ok,
                cov_total.fp_muls,
                cov_total.fp_adds,
                cov_total.native_ops,
                e2e.la_ops.fp_muls,
                e2e.la_ops.fp_adds,
                e2e.la_ops.native_ops,
                nagao_muls_sum / p1_nagao_probes as u64,
                nagao_adds_sum / p1_nagao_probes as u64,
                nagao_nat_sum / p1_nagao_probes as u64,
                nagao_delta,
                rho.steps,
                fmt_f(rho.steps_over_sqrt_l),
                rho.u1_ops.fp_muls,
                fmt_f(rho.u2_muls_equiv),
                rho.u1_ops.fp_adds,
                rho.u1_ops.native_ops,
                u1_band,
                u2_band
            ));
        }
    }
    let p1_ms = t_p1.elapsed().as_secs_f64() * 1e3;
    eprintln!("[phase] Panel 1 done in {:.2}s ({}/{} cover, {}/{} rho)", p1_ms / 1e3, p1_cover_verified, p1_total_curves, p1_rho_verified, p1_total_curves);

    // ── PANEL 2: Fully-Charged Weak-Class & Generic Walk-Charged Ladder (p in {251..1823}) ──
    let t_p2 = Instant::now();
    let p2_primes: Vec<u64> = cfg
        .get("panel2_primes")
        .unwrap()
        .as_arr()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap())
        .collect();
    let p2_counts = cfg.get("panel2_curves_per_prime").unwrap();
    let p2_params = cfg.get("panel2_params").unwrap();
    let m_map = p2_params.get("sieve_m_by_prime").unwrap();
    let b_map = p2_params.get("sieve_b_samples_by_prime").unwrap();
    let p2_nagao_probes = p2_params.get("nagao_f4_probes_per_curve").unwrap().as_usize().unwrap();
    let p2_la_matvecs = p2_params.get("la_wiedemann_sample_matvecs").unwrap().as_usize().unwrap();
    let p2_rho_steps = p2_params.get("rho_calibration_steps").unwrap().as_u64().unwrap();
    let p2_rho_w = p2_params.get("rho_walk_width").unwrap().as_usize().unwrap();
    let excess_factor = p2_params.get("relation_excess_factor").unwrap().as_f64().unwrap();

    let mut rng_p2_curve = SplitMix64::new(streams.get("panel2_curve_gen").unwrap().as_u64().unwrap());
    let mut rng_p2_scr = SplitMix64::new(streams.get("panel2_sieve_scramble").unwrap().as_u64().unwrap());
    let mut rng_p2_nagao = SplitMix64::new(streams.get("panel2_nagao_probes").unwrap().as_u64().unwrap());
    let mut rng_p2_la = SplitMix64::new(streams.get("panel2_la_wiedemann").unwrap().as_u64().unwrap());
    let mut rng_p2_rho = SplitMix64::new(streams.get("panel2_rho_calibration").unwrap().as_u64().unwrap());

    let mut p2_json_rows = Vec::new();
    let mut p2_total_sieve_rels_verified = 0u64;
    let mut p2_total_hom_passed = 0usize;
    let mut p2_total_hom_tried = 0usize;
    let mut p2_weak_all_sub_rho_1009_plus = true;

    let mut p2_tasks = Vec::new();
    for &p in &p2_primes {
        let n_curves = p2_counts.get(&p.to_string()).unwrap().as_usize().unwrap();
        let m_sieve = m_map.get(&p.to_string()).unwrap().as_usize().unwrap();
        let b_samples = b_map.get(&p.to_string()).unwrap().as_u64().unwrap();
        for cid in 0..n_curves {
            p2_tasks.push((
                p,
                cid,
                m_sieve,
                b_samples,
                rng_p2_curve.next_u64(),
                rng_p2_scr.next_u64(),
                rng_p2_nagao.next_u64(),
                rng_p2_la.next_u64(),
                rng_p2_rho.next_u64(),
            ));
        }
    }

    let p2_results: Vec<(String, u64, usize, usize, bool)> = std::thread::scope(|sc| {
        let mut handles = Vec::with_capacity(p2_tasks.len());
        for (p, cid, m_sieve, b_samples, s_curve, s_scr, s_nagao, s_la, s_rho) in p2_tasks {
            let walk_row = step_cost_map.get(&p).unwrap().clone();
            handles.push(sc.spawn(move || {
                let mut l_rng_curve = SplitMix64::new(s_curve);
                let mut l_rng_scr = SplitMix64::new(s_scr);
                let mut l_rng_nagao = SplitMix64::new(s_nagao);
                let mut l_rng_la = SplitMix64::new(s_la);
                let mut l_rng_rho = SplitMix64::new(s_rho);

                let t_c = Instant::now();
                let f = Fq3::new(p);
                let inst = generate_weak_instance(&f, &mut l_rng_curve);
                let t_gen = t_c.elapsed().as_secs_f64();
                let ec = EllE::new(&f, inst.alpha);
                let cov = Cover::new(&f, inst.alpha).expect("weak curve cover");
                let (hp, ht) = cov.verify_homomorphism(&f, &ec, inst.gen_p, inst.l, 4, &mut l_rng_nagao);

                let base = FactorBase::build(&f.f, &cov.hx, &mut l_rng_nagao);
                let n_fb = base.len();
                let n_rel_target = ((n_fb as f64) * excess_factor).ceil() as u64;
                let setup = build_sieve_setup(&f.f, &cov.hx, &base, m_sieve);

                let phi_p = cov.transfer(&f, &inst.gen_p).expect("transfer(P)");
                let jac = Hyp {
                    f: &f.f,
                    h: cov.hx.clone(),
                    g: 3,
                };
                let mut n_ops = OpCount::ZERO;
                let mut n_delta = 0usize;
                let mut n_rows = 0usize;
                let mut n_cols = 0usize;
                for pr_i in 0..p2_nagao_probes {
                    let d_probe = jac.mul_u64(&phi_p, (pr_i as u64) + 5);
                    let eqs = build_nagao_system(&f.f, &cov.hx, &d_probe);
                    let nrep = run_nagao_macaulay_f4(&f.f, &eqs, 5);
                    assert!(nrep.unit_pivot_verified, "Nagao unit pivot must hold");
                    n_ops.add_assign(nrep.ops);
                    n_delta = nrep.staircase_delta;
                    n_rows = nrep.max_rows;
                    n_cols = nrep.max_cols;
                }
                let nagao_per_test_muls = n_ops.fp_muls as f64 / p2_nagao_probes as f64;
                let nagao_per_test_adds = n_ops.fp_adds as f64 / p2_nagao_probes as f64;
                let nagao_per_test_nat = n_ops.native_ops as f64 / p2_nagao_probes as f64;
                let desc_muls = 1440.0 * nagao_per_test_muls;
                let desc_adds = 1440.0 * nagao_per_test_adds;
                let desc_nat = 1440.0 * nagao_per_test_nat;

                let la = calibrate_sparse_wiedemann(
                    n_fb,
                    n_rel_target as usize,
                    m_sieve,
                    inst.l,
                    p2_la_matvecs,
                    &mut l_rng_la,
                );

                let q_pt = ec.mul_u64(&inst.gen_p, l_rng_rho.gen_range_u64(inst.l - 2) + 1);
                let rho = rho_calibrate_w16(
                    &ec,
                    inst.l,
                    inst.gen_p,
                    q_pt,
                    p2_rho_w,
                    p2_rho_steps,
                    &mut l_rng_rho,
                );

                let scramble = (l_rng_scr.next_u64() as u128) | 1;
                let mut arm_jsons = Vec::new();
                let mut local_sieve_rels = 0u64;
                let mut local_sub_rho_ok = true;
                let u_rep = run_sieve_sample(&f.f, &setup, &base, SieveArm::Table, b_samples, scramble, &mut l_rng_scr);
                local_sieve_rels += u_rep.verified_relations;
                let fact_m: f64 = (1..=m_sieve).map(|k| k as f64).product();
                let theory_rels_per_line = 0.9 * (p as f64) / fact_m;
                let measured_rels_per_line = if u_rep.verified_relations >= 5 && u_rep.lines_generated > 0 {
                    u_rep.verified_relations as f64 / u_rep.lines_generated as f64
                } else {
                    theory_rels_per_line
                };
                let needed_lines = (n_rel_target as f64) / measured_rels_per_line;

                for arm in [SieveArm::Plain, SieveArm::Horner, SieveArm::Table] {
                    let srep = if arm == SieveArm::Table {
                        u_rep.clone()
                    } else {
                        let sub_b = if p >= 1009 { 1500 } else { 2000 };
                        run_sieve_sample(&f.f, &setup, &base, arm, sub_b, scramble, &mut l_rng_scr)
                    };
                    if arm != SieveArm::Table {
                        local_sieve_rels += srep.verified_relations;
                    }
                    let lgen = srep.lines_generated.max(1) as f64;
                    let enum_muls = needed_lines * (srep.enum_ops.fp_muls as f64 / lgen);
                    let enum_adds = needed_lines * (srep.enum_ops.fp_adds as f64 / lgen);
                    let enum_nat = needed_lines * (srep.enum_ops.native_ops as f64 / lgen);
                    let sieve_muls = needed_lines * (srep.sieve_ops.fp_muls as f64 / lgen);
                    let sieve_adds = needed_lines * (srep.sieve_ops.fp_adds as f64 / lgen);
                    let sieve_nat = needed_lines * (srep.sieve_ops.native_ops as f64 / lgen);
                    let ver_muls = (n_rel_target as f64)
                        * (srep.verify_ops.fp_muls as f64 / srep.verified_relations.max(1) as f64);
                    let ver_adds = (n_rel_target as f64)
                        * (srep.verify_ops.fp_adds as f64 / srep.verified_relations.max(1) as f64);

                    let cov_muls = setup.setup_ops.fp_muls as f64
                        + enum_muls
                        + sieve_muls
                        + ver_muls
                        + desc_muls
                        + la.full_wiedemann_ops.fp_muls as f64;
                    let cov_adds = setup.setup_ops.fp_adds as f64
                        + enum_adds
                        + sieve_adds
                        + ver_adds
                        + desc_adds
                        + la.full_wiedemann_ops.fp_adds as f64;
                    let cov_nat = setup.setup_ops.native_ops as f64
                        + enum_nat
                        + sieve_nat
                        + desc_nat
                        + la.full_wiedemann_ops.native_ops as f64;

                    let weak_u1 = json_band_block(cov_muls, cov_adds, cov_nat, rho.expected_u1_muls, rho.expected_fp_adds, rho.expected_native_ops);
                    let weak_u2 = json_band_block(cov_muls, cov_adds, cov_nat, rho.expected_u2_muls, rho.expected_fp_adds, rho.expected_native_ops);
                    let walk2_u1 = json_band_block(cov_muls + walk_row.expected_walk2_muls, cov_adds + walk_row.expected_walk2_adds, cov_nat + walk_row.expected_walk2_native, rho.expected_u1_muls, rho.expected_fp_adds, rho.expected_native_ops);
                    let walk2_u2 = json_band_block(cov_muls + walk_row.expected_walk2_muls, cov_adds + walk_row.expected_walk2_adds, cov_nat + walk_row.expected_walk2_native, rho.expected_u2_muls, rho.expected_fp_adds, rho.expected_native_ops);
                    let walk23_u1 = json_band_block(cov_muls + walk_row.expected_walk23_muls, cov_adds + walk_row.expected_walk23_adds, cov_nat + walk_row.expected_walk23_native, rho.expected_u1_muls, rho.expected_fp_adds, rho.expected_native_ops);
                    let walk23_u2 = json_band_block(cov_muls + walk_row.expected_walk23_muls, cov_adds + walk_row.expected_walk23_adds, cov_nat + walk_row.expected_walk23_native, rho.expected_u2_muls, rho.expected_fp_adds, rho.expected_native_ops);

                    if p >= 1009 {
                        let check_w1_u2 = gae_ratio(cov_muls, cov_adds + cov_nat, rho.expected_u2_muls, rho.expected_fp_adds + rho.expected_native_ops, 1.0);
                        if check_w1_u2 >= 1.0 {
                            local_sub_rho_ok = false;
                        }
                    }

                    arm_jsons.push(format!(
                        concat!(
                            "{{\"arm\":\"{}\",\"b_tested\":{},\"lines_generated\":{},\"verified_rels_sample\":{},",
                            "\"muls_per_line\":{},\"adds_per_line\":{},\"native_per_line\":{},",
                            "\"phase_muls\":{{\"enum\":{},\"sieve\":{},\"descent\":{},\"la\":{},\"total\":{}}},",
                            "\"phase_adds\":{{\"enum\":{},\"sieve\":{},\"descent\":{},\"la\":{},\"total\":{}}},",
                            "\"phase_native\":{{\"enum\":{},\"sieve\":{},\"descent\":{},\"la\":{},\"total\":{}}},",
                            "\"weak_u1\":{},\"weak_u2\":{},",
                            "\"generic_walk2_u1\":{},\"generic_walk2_u2\":{},",
                            "\"generic_walk23_u1\":{},\"generic_walk23_u2\":{}}}"
                        ),
                        arm.name(),
                        srep.b_tested,
                        srep.lines_generated,
                        srep.verified_relations,
                        fmt_f((srep.enum_ops.fp_muls + srep.sieve_ops.fp_muls) as f64 / lgen),
                        fmt_f((srep.enum_ops.fp_adds + srep.sieve_ops.fp_adds) as f64 / lgen),
                        fmt_f((srep.enum_ops.native_ops + srep.sieve_ops.native_ops) as f64 / lgen),
                        fmt_f(enum_muls),
                        fmt_f(sieve_muls),
                        fmt_f(desc_muls),
                        la.full_wiedemann_ops.fp_muls,
                        fmt_f(cov_muls),
                        fmt_f(enum_adds),
                        fmt_f(sieve_adds),
                        fmt_f(desc_adds),
                        la.full_wiedemann_ops.fp_adds,
                        fmt_f(cov_adds),
                        fmt_f(enum_nat),
                        fmt_f(sieve_nat),
                        fmt_f(desc_nat),
                        la.full_wiedemann_ops.native_ops,
                        fmt_f(cov_nat),
                        weak_u1,
                        weak_u2,
                        walk2_u1,
                        walk2_u2,
                        walk23_u1,
                        walk23_u2
                    ));
                }

                eprintln!(
                    "[P2 p={} cid={}] m={} fb={} rels_sample={} (gen={:.2}s, total={:.2}s)",
                    p, cid, m_sieve, n_fb, u_rep.verified_relations, t_gen, t_c.elapsed().as_secs_f64()
                );
                let row_str = format!(
                    concat!(
                        "{{\"p\":{},\"curve_id\":{},\"l\":{},\"l_bits\":{},\"fb_size\":{},\"m_sieve\":{},",
                        "\"n_rel_target\":{},\"measured_rels_per_line\":{},\"theory_rels_per_line\":{},\"needed_lines\":{},",
                        "\"nagao_d5\":{{\"max_rows\":{},\"max_cols\":{},\"delta\":{},\"muls_per_test\":{},\"adds_per_test\":{},\"native_per_test\":{}}},",
                        "\"sparse_la\":{{\"core_cols\":{},\"core_rows\":{},\"avg_row_weight\":{},\"full_muls\":{},\"full_adds\":{},\"full_native\":{}}},",
                        "\"rho\":{{\"expected_steps\":{},\"expected_u1_muls\":{},\"expected_u2_muls\":{},\"expected_fp_adds\":{},\"expected_native\":{},\"adds_per_step\":{},\"native_per_step\":{}}},",
                        "\"arms\":[{}]}}"
                    ),
                    p,
                    cid,
                    inst.l,
                    64 - inst.l.leading_zeros(),
                    n_fb,
                    m_sieve,
                    n_rel_target,
                    fmt_f(measured_rels_per_line),
                    fmt_f(theory_rels_per_line),
                    fmt_f(needed_lines),
                    n_rows,
                    n_cols,
                    n_delta,
                    fmt_f(nagao_per_test_muls),
                    fmt_f(nagao_per_test_adds),
                    fmt_f(nagao_per_test_nat),
                    la.core_cols,
                    la.core_rows,
                    fmt_f(la.avg_row_weight),
                    la.full_wiedemann_ops.fp_muls,
                    la.full_wiedemann_ops.fp_adds,
                    la.full_wiedemann_ops.native_ops,
                    fmt_f(rho.expected_steps),
                    fmt_f(rho.expected_u1_muls),
                    fmt_f(rho.expected_u2_muls),
                    fmt_f(rho.expected_fp_adds),
                    fmt_f(rho.expected_native_ops),
                    fmt_f(rho.fp_adds_per_step),
                    fmt_f(rho.native_ops_per_step),
                    arm_jsons.join(",")
                );
                (row_str, local_sieve_rels, hp, ht, local_sub_rho_ok)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    for (row_str, srels, hp, ht, ok) in p2_results {
        p2_json_rows.push(row_str);
        p2_total_sieve_rels_verified += srels;
        p2_total_hom_passed += hp;
        p2_total_hom_tried += ht;
        if !ok {
            p2_weak_all_sub_rho_1009_plus = false;
        }
    }
    let p2_ms = t_p2.elapsed().as_secs_f64() * 1e3;
    let total_ms = t_total.elapsed().as_secs_f64() * 1e3;

    // Serialize Panel 3 JSON arrays
    let dens_json: Vec<String> = density_rows
        .iter()
        .map(|r| {
            format!(
                "{{\"p\":{},\"q\":{},\"samples\":{},\"weak_hits\":{},\"weak_fraction\":{},\"weak_fraction_times_q\":{},\"theory_3_over_qm1_times_q\":{},\"z_score\":{},\"lifts_checked\":{},\"lifts_verified\":{}}}",
                r.p, r.q, r.samples, r.weak_hits, fmt_f(r.weak_fraction), fmt_f(r.weak_fraction_times_q),
                fmt_f(r.theory_3_over_qm1_times_q), fmt_f(r.z_score), r.lifts_checked, r.lifts_verified
            )
        })
        .collect();
    let live_walk_json: Vec<String> = live_walk_rows
        .iter()
        .map(|r| {
            format!(
                "{{\"p\":{},\"q\":{},\"mode\":\"{}\",\"trials\":{},\"step_cap\":{},\"found\":{},\"crater_exhausted\":{},\"capped\":{},\"mean_steps_found\":{},\"q_over_3\":{},\"steps_over_q3\":{},\"mean_distinct_j\":{},\"mean_muls_per_step\":{},\"mean_adds_per_step\":{}}}",
                r.p, r.q, if r.use_three { "2,3-isogeny" } else { "2-isogeny-only" },
                r.trials, r.step_cap, r.found, r.crater_exhausted, r.capped,
                fmt_f(r.mean_steps_found), fmt_f(r.q_over_3), fmt_f(r.steps_over_q3),
                fmt_f(r.mean_distinct_j), fmt_f(r.mean_muls_per_step), fmt_f(r.mean_adds_per_step)
            )
        })
        .collect();
    let step_cost_json: Vec<String> = step_cost_map
        .values()
        .map(|r| {
            format!(
                "{{\"p\":{},\"q_over_3\":{},\"probes\":{},\"two_step_muls\":{},\"two_step_adds\":{},\"two_step_native\":{},\"two_three_step_muls\":{},\"two_three_step_adds\":{},\"two_three_step_native\":{},\"expected_walk2_muls\":{},\"expected_walk2_adds\":{},\"expected_walk23_muls\":{},\"expected_walk23_adds\":{}}}",
                r.p, fmt_f(r.q_over_3), r.probes,
                r.two_step_ops.fp_muls, r.two_step_ops.fp_adds, r.two_step_ops.native_ops,
                r.two_three_step_ops.fp_muls, r.two_three_step_ops.fp_adds, r.two_three_step_ops.native_ops,
                fmt_f(r.expected_walk2_muls), fmt_f(r.expected_walk2_adds),
                fmt_f(r.expected_walk23_muls), fmt_f(r.expected_walk23_adds)
            )
        })
        .collect();

    let all_lifts_ok = density_rows.iter().all(|r| r.lifts_checked == r.lifts_verified);
    let max_abs_dens_z = density_rows
        .iter()
        .map(|r| r.z_score.abs())
        .fold(0.0f64, f64::max);

    let full_json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"FP6-JV-WALK-CHARGED-AUDIT-20261225\",\n",
            "  \"lead_id\": \"LEAD-TRF-jv-sieve-fp6-weak-class\",\n",
            "  \"transfers_to_prime_field_fp\": {},\n",
            "  \"wall_ms\": {{\"panel1\": {}, \"panel2\": {}, \"panel3\": {}, \"total\": {}}},\n",
            "  \"summary\": {{\n",
            "    \"panel1_curves\": {},\n",
            "    \"panel1_cover_e2e_verified\": {},\n",
            "    \"panel1_rho_w16_verified\": {},\n",
            "    \"panel1_hom_passed\": {},\n",
            "    \"panel1_hom_tried\": {},\n",
            "    \"panel1_relations_verified\": {},\n",
            "    \"panel1_nagao_unit_pivot_ok\": {},\n",
            "    \"panel1_nagao_probes\": {},\n",
            "    \"panel2_hom_passed\": {},\n",
            "    \"panel2_hom_tried\": {},\n",
            "    \"panel2_sieve_relations_verified\": {},\n",
            "    \"panel2_weak_all_sub_rho_1009_plus\": {},\n",
            "    \"panel3_all_weak_lifts_verified\": {},\n",
            "    \"panel3_max_abs_density_z\": {}\n",
            "  }},\n",
            "  \"prime_field_nontransfer\": {{\n",
            "    \"primes_checked\": {},\n",
            "    \"all_trivial_frobenius_singular\": {},\n",
            "    \"all_lack_degree6_tower\": {},\n",
            "    \"all_prime_order_no_4_torsion\": {},\n",
            "    \"transfers_to_prime_field_fp\": {}\n",
            "  }},\n",
            "  \"panel1_rows\": [{}],\n",
            "  \"panel2_rows\": [{}],\n",
            "  \"panel3_density\": [{}],\n",
            "  \"panel3_live_walks\": [{}],\n",
            "  \"panel3_step_costs\": [{}]\n",
            "}}\n"
        ),
        pf_check.transfers_to_prime_field_fp,
        fmt_f(p1_ms),
        fmt_f(p2_ms),
        fmt_f(p3_ms),
        fmt_f(total_ms),
        p1_total_curves,
        p1_cover_verified,
        p1_rho_verified,
        p1_hom_passed,
        p1_hom_tried,
        p1_total_rels_verified,
        p1_nagao_unit_ok,
        p1_nagao_total,
        p2_total_hom_passed,
        p2_total_hom_tried,
        p2_total_sieve_rels_verified,
        p2_weak_all_sub_rho_1009_plus,
        all_lifts_ok,
        fmt_f(max_abs_dens_z),
        pf_check.primes_checked,
        pf_check.all_trivial_frobenius_singular,
        pf_check.all_lack_degree6_tower,
        pf_check.all_prime_order_no_4_torsion,
        pf_check.transfers_to_prime_field_fp,
        p1_json_rows.join(","),
        p2_json_rows.join(","),
        dens_json.join(","),
        live_walk_json.join(","),
        step_cost_json.join(",")
    );

    if let Some(parent) = std::path::Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, full_json).expect("write results.json");
    eprintln!(
        "FP6-JV-WALK-CHARGED-AUDIT-20261225 complete in {:.2}s (P1 {:.2}s, P2 {:.2}s, P3 {:.2}s): P1 {}/{} cover, {}/{} rho, P2 {} sieve rels verified, weak_sub_rho_1009+={}, transfers_to_fp={}",
        total_ms / 1e3,
        p1_ms / 1e3,
        p2_ms / 1e3,
        p3_ms / 1e3,
        p1_cover_verified,
        p1_total_curves,
        p1_rho_verified,
        p1_total_curves,
        p2_total_sieve_rels_verified,
        p2_weak_all_sub_rho_1009_plus,
        pf_check.transfers_to_prime_field_fp
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Fld, E6};
    use crate::walk::Curve2;

    #[test]
    fn tower_and_affine_add_exact_331_muls() {
        for p in [17u64, 37, 101, 1009, 1823] {
            let f = Fq3::new(p);
            let mut rng = SplitMix64::new(p ^ 0x1234_5678);
            let a = f.random(&mut rng);
            let b = f.random(&mut rng);
            assert_eq!(f.mul(&a, &f.inv(&a)), E6::ONE);
            let s3 = f.sigma(&f.sigma(&f.sigma(&a)));
            assert_eq!(s3, a, "sigma^3 == id on F_{{p^6}}");
            // Verify fast Frobenius sqrt on squares
            let sq = f.sq(&a);
            let r = f.sqrt(&sq, &mut rng).expect("sqrt of square");
            assert_eq!(f.sq(&r), sq);
            // Verify exact c_add_e = 331 F_p muls on affine addition of distinct points
            let alpha = loop {
                let c = f.random(&mut rng);
                if !c.in_fq() && c != E6::ZERO {
                    break c;
                }
            };
            let ec = EllE::new(&f, alpha);
            let p1 = ec.random_point(&mut rng);
            let p2 = ec.random_point(&mut rng);
            let t0 = f.snapshot();
            let p3 = ec.add(&p1, &p2);
            let d = f.snapshot().sub(t0);
            assert!(ec.on_curve(&p3));
            assert_eq!(d.fp_muls, C_ADD_E_U1, "affine E(F_{{p^6}}) add must cost exactly 331 F_p muls");
            let _ = b;
        }
    }

    #[test]
    fn cover_homomorphism_and_e2e_dlp_p17() {
        let f = Fq3::new(17);
        let mut rng = SplitMix64::new(0x000A_11CE_0017);
        let inst = generate_weak_instance(&f, &mut rng);
        let ec = EllE::new(&f, inst.alpha);
        let cov = Cover::new(&f, inst.alpha).expect("cover");
        let (hp, ht) = cov.verify_homomorphism(&f, &ec, inst.gen_p, inst.l, 6, &mut rng);
        assert_eq!(hp, ht);
        let base = FactorBase::build(&f.f, &cov.hx, &mut rng);
        let k_true = 12345 % (inst.l - 2) + 1;
        let q_pt = ec.mul_u64(&inst.gen_p, k_true);
        let phi_p = cov.transfer(&f, &inst.gen_p).unwrap();
        let phi_q = cov.transfer(&f, &q_pt).unwrap();
        let cdata = collect_small_prime_e2e(&f.f, &cov, &base, &phi_p, &phi_q, inst.l, &mut rng);
        let e2e = solve_e2e_dlp_mod_l(
            base.len(),
            &cdata.relations,
            inst.l,
            &f.f.cnt,
        )
        .expect("e2e solve");
        assert_eq!(e2e.k_rec, k_true);
        let rho = rho_solve_w16(&ec, inst.l, inst.gen_p, q_pt, 16, 32, &mut rng);
        assert!(rho.verified && rho.k_rec == k_true);
    }

    #[test]
    fn nagao_macaulay_unit_pivot_and_planted_check() {
        let f = Fq3::new(37);
        let mut rng = SplitMix64::new(0xBEEF_0037);
        let alpha = loop {
            let c = f.random(&mut rng);
            if !c.in_fq() && c != E6::ZERO {
                break c;
            }
        };
        let cov = Cover::new(&f, alpha).unwrap();
        let ec = EllE::new(&f, alpha);
        let p1 = ec.random_point(&mut rng);
        let d = cov.transfer(&f, &p1).unwrap();
        let eqs = build_nagao_system(&f.f, &cov.hx, &d);
        assert_eq!(eqs.len(), 6);
        let rep = run_nagao_macaulay_f4(&f.f, &eqs, 4);
        assert!(rep.unit_pivot_verified);
        assert!(rep.ops.fp_muls > 0 && rep.ops.fp_adds > 0);
    }

    #[test]
    fn weak_lift_and_isogeny_invariance() {
        let f = Fq3::new(17);
        let mut rng = SplitMix64::new(0x5A17_0017);
        let mut verified = 0;
        for _ in 0..3000 {
            let c = Curve2::random(&f, &mut rng);
            if let Some((_, ok)) = c.lift_to_weak_alpha(&f, &mut rng) {
                assert!(ok, "weak curve lift must match j-invariant and build cover");
                verified += 1;
                if verified >= 8 {
                    break;
                }
            }
        }
        assert!(verified >= 8);
        let pf = run_prime_field_nontransfer_check(&[17, 37, 53, 101, 1009, 1823]);
        assert!(!pf.transfers_to_prime_field_fp);
    }
}
