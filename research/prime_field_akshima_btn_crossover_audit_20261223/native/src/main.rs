#![forbid(unsafe_code)]

mod audit;
mod btn;
mod ec;
mod fourier;
mod hashed_fb;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use audit::{audit_asymptotic_crossover, audit_deployed_curves, audit_partial_contraction};
use btn::{
    analyze_elimination, brute_force_ec_add_count, build_ec_add_btn, build_ec_add_btn_sliced,
    build_planted_chain_btn, contract_exact,
};
use ec::{
    build_calibration_curve, cyclefree_pollard_rho, generate_prime_order_instance, mod_add,
    mod_mul, Point, SplitMix64,
};
use fourier::audit_fourier_gadget;
use hashed_fb::solve_hashed_fb;

const BIT_RUNGS: [u32; 5] = [10, 12, 14, 16, 18];
const INSTANCES_PER_STREAM: usize = 3;
const CALIBRATION_PRIMES: [u64; 6] = [7, 11, 13, 17, 19, 23];
const FOURIER_D: [usize; 5] = [8, 12, 16, 24, 32];
const PARTIAL_B: [u32; 6] = [16, 32, 64, 128, 256, 521];
const PARTIAL_M: [usize; 9] = [2, 3, 4, 5, 6, 7, 8, 9, 10];
const MAX_LIVE_TENSOR_RANK: usize = 18;
const MAX_BTN_VERTICES_CAP: usize = 8192;

fn median_f64(vals: &[f64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = s.len();
    if n.is_multiple_of(2) {
        0.5 * (s[n / 2 - 1] + s[n / 2])
    } else {
        s[n / 2]
    }
}

fn ols_slope_r2(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
        syy += (y - my) * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let r2 = if syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    (slope, intercept, r2)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("measurements.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();

    // -------------------------------------------------------------------------
    // Panel 1A: Small-prime live exact contraction calibration (4b..5b, parallel)
    // -------------------------------------------------------------------------
    let calib_rows: Vec<_> = std::thread::scope(|scope| {
        let handles: Vec<_> = CALIBRATION_PRIMES
            .iter()
            .map(|&p| {
                scope.spawn(move || {
                    let curve = build_calibration_curve(p);
                    let x_r = match curve.scalar_mul_clean(3, curve.gen) {
                        Point::Aff(x, _) => x,
                        Point::Inf => 1,
                    };
                    let hash_alpha = 5 % p;
                    let hash_beta = 1 % p;
                    let hash_tau = (p * 3 / 4).max(2);

                    let net = build_ec_add_btn(&curve, x_r, hash_alpha, hash_beta, hash_tau);
                    let elim = analyze_elimination(&net, MAX_BTN_VERTICES_CAP);
                    let (exact_count, exact_flops) = if let Some(exact) =
                        contract_exact(&net, &elim.order_minfill, MAX_LIVE_TENSOR_RANK)
                    {
                        (exact.count, exact.exact_flops)
                    } else {
                        // Exact partition-sliced live tensor contraction over (x1, W) in F_p^2
                        let mut total_c = 0u128;
                        let mut total_f = 0u64;
                        for x1_val in 0..p {
                            if mod_add(mod_mul(hash_alpha, x1_val, p), hash_beta, p) >= hash_tau {
                                continue;
                            }
                            for w_val in 0..p {
                                let snet = build_ec_add_btn_sliced(
                                    &curve, x_r, hash_alpha, hash_beta, hash_tau, x1_val, w_val,
                                );
                                let selim = analyze_elimination(&snet, MAX_BTN_VERTICES_CAP);
                                let sexact = contract_exact(
                                    &snet,
                                    &selim.order_minfill,
                                    MAX_LIVE_TENSOR_RANK,
                                )
                                .expect("sliced calibration prime must contract live");
                                total_c += sexact.count;
                                total_f = total_f.saturating_add(sexact.exact_flops);
                            }
                        }
                        (total_c, total_f)
                    };
                    let brute = brute_force_ec_add_count(&curve, x_r, hash_alpha, hash_beta, hash_tau);
                    let matched = exact_count == brute;
                    (
                        p,
                        curve.bits,
                        net.num_vars,
                        net.parsimonious_edges,
                        elim.tw_minfill,
                        exact_count,
                        brute,
                        exact_flops,
                        matched,
                    )
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let calib_exact_matches = calib_rows.iter().filter(|r| r.8).count();

    // -------------------------------------------------------------------------
    // Panel 1B: 30 prime-order curves across 10, 12, 14, 16, 18 bits (Streams A & A')
    // -------------------------------------------------------------------------
    let mut rng_gen_a = SplitMix64::new(0x414B_5348_2026_1201);
    let mut rng_gen_ap = SplitMix64::new(0x414B_5348_2026_1202);
    let mut rng_fb_m2 = SplitMix64::new(0x414B_5348_2026_1211);
    let mut rng_fb_m3 = SplitMix64::new(0x414B_5348_2026_1212);
    let mut rng_chain = SplitMix64::new(0x414B_5348_2026_1221);
    let mut rng_rho = SplitMix64::new(0x414B_5348_2026_1231);
    let mut rng_rho_aa = SplitMix64::new(0x414B_5348_2026_1232);

    struct Panel1InstanceRow {
        bits: u32,
        stream: &'static str,
        idx: usize,
        p: u64,
        order: u64,
        m2_verified: bool,
        m2_fb_size: usize,
        m2_relations: usize,
        m2_sumset_ops: u64,
        m2_brute_ops: u64,
        m2_la_ops: u64,
        m3_tested: bool,
        m3_verified: bool,
        m3_fb_size: usize,
        m3_la_ops: u64,
        btn_vars: usize,
        btn_edges: usize,
        btn_vertices: usize,
        btn_dmax: usize,
        btn_tw_mindeg: usize,
        btn_tw_minfill: usize,
        btn_log2_flops_1call: f64,
        btn_log2_flops_total: f64,
        btn_log2_ops30_1call: f64,
        btn_log2_ops30_total: f64,
        chain_tw: usize,
        chain_count: u128,
        chain_flops: u64,
        chain_ok: bool,
        rho_verified: bool,
        rho_ops: u64,
        rho_walk_steps: u64,
        rho_fm_i10: u64,
        rho_aa_verified: bool,
        rho_aa_ops: u64,
        rho_aa_walk_steps: u64,
        rho_aa_fm_i10: u64,
    }

    // Pre-generate all 30 deterministic curve instances and per-instance domain seeds
    // so parallel execution across threads produces 100% bit-identical outputs.
    let mut specs = Vec::with_capacity(30);
    for &bits in &BIT_RUNGS {
        for (stream, rng_gen) in [("A", &mut rng_gen_a), ("A_prime", &mut rng_gen_ap)] {
            for idx in 0..INSTANCES_PER_STREAM {
                let inst = generate_prime_order_instance(bits, rng_gen);
                let s_m2 = rng_fb_m2.next_u64();
                let s_m3 = rng_fb_m3.next_u64();
                let s_ch = rng_chain.next_u64();
                let s_rho = rng_rho.next_u64();
                let s_aa = rng_rho_aa.next_u64();
                specs.push((bits, stream, idx, inst, s_m2, s_m3, s_ch, s_rho, s_aa));
            }
        }
    }

    let mut wrong_answers = 0usize;
    let p1_rows: Vec<Panel1InstanceRow> = std::thread::scope(|scope| {
        let handles: Vec<_> = specs
            .into_iter()
            .map(|(bits, stream, idx, inst, s_m2, s_m3, s_ch, s_rho, s_aa)| {
                scope.spawn(move || {
                    let curve = &inst.curve;
                    let mut r_m2 = SplitMix64::new(s_m2);
                    let mut r_m3 = SplitMix64::new(s_m3);
                    let mut r_ch = SplitMix64::new(s_ch);
                    let mut r_rho = SplitMix64::new(s_rho);
                    let mut r_aa = SplitMix64::new(s_aa);

                    // 1a. Hashed-FB m=2
                    let res_m2 = solve_hashed_fb(curve, inst.target_q, 2, 1.35, &mut r_m2);

                    // 1a-ext. Hashed-FB m=3 on 10..14b
                    let (m3_tested, m3_verified, m3_fb_size, m3_la_ops, m3_ok) = if bits <= 14 {
                        let r3 = solve_hashed_fb(curve, inst.target_q, 3, 1.85, &mut r_m3);
                        let ok = r3.verified && r3.recovered_x == inst.secret_x;
                        (true, r3.verified, r3.fb_size, r3.la_mod_ops, ok)
                    } else {
                        (false, true, 0, 0, true)
                    };

                    // 1b. Compiled parsimonious elliptic-addition BTN + exact elimination width
                    let x_r = match inst.target_q {
                        Point::Aff(x, _) => x,
                        Point::Inf => 1,
                    };
                    let hash_alpha = 5 % curve.p;
                    let hash_beta = mod_add(1, curve.a, curve.p);
                    let hash_tau = (res_m2.fb_size as u64).clamp(2, curve.p - 1);
                    let ec_btn = build_ec_add_btn(curve, x_r, hash_alpha, hash_beta, hash_tau);
                    let elim = analyze_elimination(&ec_btn, MAX_BTN_VERTICES_CAP);
                    let log2_calls = (res_m2.relations_collected as f64).log2();
                    let log2_ops30_div = (30.0 * f64::from(bits) * f64::from(bits)).log2();
                    let btn_log2_flops_1call = elim.log2_flops_minfill;
                    let btn_log2_flops_total = elim.log2_flops_minfill + log2_calls;
                    let btn_log2_ops30_1call = btn_log2_flops_1call - log2_ops30_div;
                    let btn_log2_ops30_total = btn_log2_flops_total - log2_ops30_div;

                    // 1c. Planted tw=2 chain positive control (live exact contraction)
                    let witness = r_ch.next_u64() & ((1u64 << bits) - 1);
                    let chain_btn = build_planted_chain_btn(bits as usize, witness);
                    let chain_elim = analyze_elimination(&chain_btn, MAX_BTN_VERTICES_CAP);
                    let chain_exact = contract_exact(
                        &chain_btn,
                        &chain_elim.order_minfill,
                        MAX_LIVE_TENSOR_RANK,
                    )
                    .expect("planted tw=2 chain must contract live");
                    let chain_ok = chain_exact.count == 1
                        && chain_elim.tw_minfill == 2
                        && chain_exact.peak_rank == 2;

                    // 1d. Matched W=16 cycle-free Pollard rho + A/A control
                    let rho = cyclefree_pollard_rho(curve, inst.target_q, &mut r_rho);
                    let rho_aa = cyclefree_pollard_rho(curve, inst.target_q, &mut r_aa);

                    debug_assert_eq!(mod_mul(1, curve.a, curve.p), curve.a);
                    let local_wrong = usize::from(
                        !res_m2.verified || res_m2.recovered_x != inst.secret_x,
                    ) + usize::from(!m3_ok)
                        + usize::from(!rho.verified || rho.recovered_x != inst.secret_x)
                        + usize::from(!rho_aa.verified || rho_aa.recovered_x != inst.secret_x);

                    (
                        Panel1InstanceRow {
                            bits,
                            stream,
                            idx,
                            p: curve.p,
                            order: curve.order,
                            m2_verified: res_m2.verified,
                            m2_fb_size: res_m2.fb_size,
                            m2_relations: res_m2.relations_collected,
                            m2_sumset_ops: res_m2.sumset_group_ops,
                            m2_brute_ops: res_m2.brute_sumset_ops_est,
                            m2_la_ops: res_m2.la_mod_ops,
                            m3_tested,
                            m3_verified,
                            m3_fb_size,
                            m3_la_ops,
                            btn_vars: ec_btn.num_vars,
                            btn_edges: ec_btn.parsimonious_edges,
                            btn_vertices: ec_btn.parsimonious_vertices,
                            btn_dmax: ec_btn.max_local_degree,
                            btn_tw_mindeg: elim.tw_mindeg,
                            btn_tw_minfill: elim.tw_minfill,
                            btn_log2_flops_1call,
                            btn_log2_flops_total,
                            btn_log2_ops30_1call,
                            btn_log2_ops30_total,
                            chain_tw: chain_elim.tw_minfill,
                            chain_count: chain_exact.count,
                            chain_flops: chain_exact.exact_flops,
                            chain_ok,
                            rho_verified: rho.verified,
                            rho_ops: rho.group_ops,
                            rho_walk_steps: rho.walk_steps,
                            rho_fm_i10: rho.fm_i10,
                            rho_aa_verified: rho_aa.verified,
                            rho_aa_ops: rho_aa.group_ops,
                            rho_aa_walk_steps: rho_aa.walk_steps,
                            rho_aa_fm_i10: rho_aa.fm_i10,
                        },
                        local_wrong,
                    )
                })
            })
            .collect();
        let mut out = Vec::with_capacity(handles.len());
        for h in handles {
            let (row, lw) = h.join().expect("worker panicked");
            wrong_answers += lw;
            out.push(row);
        }
        out
    });

    // Panel 1 aggregates per bit-rung
    let mut rung_b_f = Vec::new();
    let mut rung_log2_n = Vec::new();
    let mut rung_tw_mf = Vec::new();
    let mut rung_log2_rho_ops = Vec::new();
    let mut rung_log2_rho_walk = Vec::new();
    let mut rung_log2_rho_aa_ops = Vec::new();
    let mut rung_log2_rho_aa_walk = Vec::new();
    let mut rung_ratio_16b_ops30_1call = 0.0;
    let mut rung_ratio_18b_ops30_1call = 0.0;
    let mut rung_ratio_16b_ops30_total = 0.0;
    let mut rung_ratio_18b_ops30_total = 0.0;

    let mut p1_rung_summaries = Vec::new();
    for &bits in &BIT_RUNGS {
        let sub: Vec<&Panel1InstanceRow> = p1_rows.iter().filter(|r| r.bits == bits).collect();
        let med_n = median_f64(&sub.iter().map(|r| r.order as f64).collect::<Vec<_>>());
        let med_edges = median_f64(&sub.iter().map(|r| r.btn_edges as f64).collect::<Vec<_>>());
        let med_vars = median_f64(&sub.iter().map(|r| r.btn_vars as f64).collect::<Vec<_>>());
        let med_dmax = median_f64(&sub.iter().map(|r| r.btn_dmax as f64).collect::<Vec<_>>());
        let med_tw_md = median_f64(&sub.iter().map(|r| r.btn_tw_mindeg as f64).collect::<Vec<_>>());
        let med_tw_mf = median_f64(&sub.iter().map(|r| r.btn_tw_minfill as f64).collect::<Vec<_>>());
        let med_log2_flops_1 = median_f64(&sub.iter().map(|r| r.btn_log2_flops_1call).collect::<Vec<_>>());
        let med_log2_flops_tot = median_f64(&sub.iter().map(|r| r.btn_log2_flops_total).collect::<Vec<_>>());
        let med_log2_ops30_1 = median_f64(&sub.iter().map(|r| r.btn_log2_ops30_1call).collect::<Vec<_>>());
        let med_log2_ops30_tot = median_f64(&sub.iter().map(|r| r.btn_log2_ops30_total).collect::<Vec<_>>());
        let med_chain_flops = median_f64(&sub.iter().map(|r| r.chain_flops as f64).collect::<Vec<_>>());
        let med_rho_ops = median_f64(&sub.iter().map(|r| r.rho_ops as f64).collect::<Vec<_>>());
        let med_rho_walk = median_f64(&sub.iter().map(|r| r.rho_walk_steps as f64).collect::<Vec<_>>());
        let med_rho_aa_ops = median_f64(&sub.iter().map(|r| r.rho_aa_ops as f64).collect::<Vec<_>>());
        let med_rho_aa_walk = median_f64(&sub.iter().map(|r| r.rho_aa_walk_steps as f64).collect::<Vec<_>>());
        let med_sumset_ops = median_f64(&sub.iter().map(|r| r.m2_sumset_ops as f64).collect::<Vec<_>>());
        let med_brute_ops = median_f64(&sub.iter().map(|r| r.m2_brute_ops as f64).collect::<Vec<_>>());
        let med_la_ops = median_f64(&sub.iter().map(|r| r.m2_la_ops as f64).collect::<Vec<_>>());

        let log2_ratio_1call = med_log2_ops30_1 - med_rho_ops.log2();
        let log2_ratio_total = med_log2_ops30_tot - med_rho_ops.log2();
        if bits == 16 {
            rung_ratio_16b_ops30_1call = 2.0f64.powf(log2_ratio_1call);
            rung_ratio_16b_ops30_total = 2.0f64.powf(log2_ratio_total);
        }
        if bits == 18 {
            rung_ratio_18b_ops30_1call = 2.0f64.powf(log2_ratio_1call);
            rung_ratio_18b_ops30_total = 2.0f64.powf(log2_ratio_total);
        }

        rung_b_f.push(f64::from(bits));
        rung_log2_n.push(med_n.log2());
        rung_tw_mf.push(med_tw_mf);
        rung_log2_rho_ops.push(med_rho_ops.log2());
        rung_log2_rho_walk.push(med_rho_walk.log2());
        rung_log2_rho_aa_ops.push(med_rho_aa_ops.log2());
        rung_log2_rho_aa_walk.push(med_rho_aa_walk.log2());

        p1_rung_summaries.push((
            bits,
            med_n,
            med_vars,
            med_edges,
            med_dmax,
            med_tw_md,
            med_tw_mf,
            med_log2_flops_1,
            med_log2_flops_tot,
            med_log2_ops30_1,
            med_log2_ops30_tot,
            med_chain_flops,
            med_rho_ops,
            med_rho_aa_ops,
            med_sumset_ops,
            med_brute_ops,
            med_la_ops,
            log2_ratio_1call,
            log2_ratio_total,
        ));
    }

    let (btn_tw_slope, btn_tw_intercept, btn_tw_r2) = ols_slope_r2(&rung_b_f, &rung_tw_mf);
    let (rho_alpha, _, rho_r2) = ols_slope_r2(&rung_log2_n, &rung_log2_rho_ops);
    let (rho_walk_alpha, _, rho_walk_r2) = ols_slope_r2(&rung_log2_n, &rung_log2_rho_walk);
    let (rho_aa_alpha, _, _) = ols_slope_r2(&rung_log2_n, &rung_log2_rho_aa_ops);
    let (rho_aa_walk_alpha, _, _) = ols_slope_r2(&rung_log2_n, &rung_log2_rho_aa_walk);

    let pooled_rho_ratios: Vec<f64> = p1_rows
        .iter()
        .map(|r| (r.rho_ops as f64) / (r.rho_aa_ops as f64))
        .collect();
    let rho_aa_pooled_ratio = median_f64(&pooled_rho_ratios);

    // -------------------------------------------------------------------------
    // Panel 2: Theorem 3 Fourier Multiplier Gadget + Partial Contraction Audit
    // -------------------------------------------------------------------------
    let mut rng_fourier = SplitMix64::new(0x414B_5348_2026_1241);
    let fourier_rows: Vec<_> = FOURIER_D
        .iter()
        .map(|&d| audit_fourier_gadget(d, 64, &mut rng_fourier))
        .collect();
    let fourier_bounds_pass = fourier_rows
        .iter()
        .filter(|r| r.edge_bound_pass && r.degree_bound_pass)
        .count();
    let fourier_pairs_total: usize = fourier_rows.iter().map(|r| r.pairs_tested).sum();
    let fourier_pairs_matched: usize = fourier_rows.iter().map(|r| r.pairs_matched).sum();

    let partial_rows = audit_partial_contraction(&PARTIAL_B, &PARTIAL_M);
    let partial_sub_rho_count = partial_rows.iter().filter(|r| r.sub_rho_found).count();

    // -------------------------------------------------------------------------
    // Panel 3: Deployed Curves & Asymptotic Crossover Audit
    // -------------------------------------------------------------------------
    let deployed_rows = audit_deployed_curves();
    let all_deployed_above_rho = deployed_rows.iter().all(|r| r.strictly_above_rho);
    let crossover_rows = audit_asymptotic_crossover();

    let elapsed_s = t0.elapsed().as_secs_f64();

    let m2_verified_count = p1_rows.iter().filter(|r| r.m2_verified).count();
    let m3_rows_count = p1_rows.iter().filter(|r| r.m3_tested).count();
    let m3_verified_count = p1_rows.iter().filter(|r| r.m3_tested && r.m3_verified).count();
    let chain_ok_count = p1_rows.iter().filter(|r| r.chain_ok).count();
    let rho_verified_count = p1_rows.iter().filter(|r| r.rho_verified).count();
    let rho_aa_verified_count = p1_rows.iter().filter(|r| r.rho_aa_verified).count();

    let verdict = if m2_verified_count == 30
        && m3_verified_count == m3_rows_count
        && chain_ok_count == 30
        && calib_exact_matches == CALIBRATION_PRIMES.len()
        && rho_verified_count == 30
        && rho_aa_verified_count == 30
        && wrong_answers == 0
        && btn_tw_slope >= 0.85
        && rung_ratio_16b_ops30_total > 1000.0
        && rung_ratio_18b_ops30_total > 1000.0
        && fourier_bounds_pass == FOURIER_D.len()
        && fourier_pairs_matched == fourier_pairs_total
        && partial_sub_rho_count == 0
        && all_deployed_above_rho
    {
        "CONCRETE-CROSSOVER-BARRIER-CERTIFIED-OPEN-BLOCKED"
    } else {
        "CONCRETE-SUB-RHO-CANDIDATE-REOPEN"
    };

    // Serialize structured JSON (zero external crates)
    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"AKSHIMA-BTN-CROSSOVER-AUDIT-20261223\",\n");
    json.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
    json.push_str(&format!("  \"elapsed_s\": {elapsed_s:.6},\n"));
    json.push_str("  \"summary\": {\n");
    json.push_str(&format!("    \"total_curve_instances\": {},\n", p1_rows.len()));
    json.push_str(&format!("    \"wrong_answers_total\": {wrong_answers},\n"));
    json.push_str(&format!("    \"hashed_fb_m2_verified\": {m2_verified_count},\n"));
    json.push_str(&format!("    \"hashed_fb_m3_total\": {m3_rows_count},\n"));
    json.push_str(&format!("    \"hashed_fb_m3_verified\": {m3_verified_count},\n"));
    json.push_str(&format!("    \"planted_tw2_chain_verified\": {chain_ok_count},\n"));
    json.push_str(&format!("    \"calib_exact_matches\": {calib_exact_matches},\n"));
    json.push_str(&format!("    \"calib_total\": {},\n", CALIBRATION_PRIMES.len()));
    json.push_str(&format!("    \"rho_verified\": {rho_verified_count},\n"));
    json.push_str(&format!("    \"rho_aa_verified\": {rho_aa_verified_count},\n"));
    json.push_str(&format!("    \"rho_alpha\": {rho_alpha:.6},\n"));
    json.push_str(&format!("    \"rho_r2\": {rho_r2:.6},\n"));
    json.push_str(&format!("    \"rho_walk_alpha\": {rho_walk_alpha:.6},\n"));
    json.push_str(&format!("    \"rho_walk_r2\": {rho_walk_r2:.6},\n"));
    json.push_str(&format!("    \"rho_aa_alpha\": {rho_aa_alpha:.6},\n"));
    json.push_str(&format!("    \"rho_aa_walk_alpha\": {rho_aa_walk_alpha:.6},\n"));
    json.push_str(&format!("    \"rho_aa_pooled_ratio\": {rho_aa_pooled_ratio:.6},\n"));
    json.push_str(&format!("    \"btn_tw_minfill_slope\": {btn_tw_slope:.6},\n"));
    json.push_str(&format!("    \"btn_tw_minfill_intercept\": {btn_tw_intercept:.6},\n"));
    json.push_str(&format!("    \"btn_tw_minfill_r2\": {btn_tw_r2:.6},\n"));
    json.push_str(&format!("    \"btn_over_rho_16b_ops30_1call\": {rung_ratio_16b_ops30_1call:.6},\n"));
    json.push_str(&format!("    \"btn_over_rho_16b_ops30_total\": {rung_ratio_16b_ops30_total:.6},\n"));
    json.push_str(&format!("    \"btn_over_rho_18b_ops30_1call\": {rung_ratio_18b_ops30_1call:.6},\n"));
    json.push_str(&format!("    \"btn_over_rho_18b_ops30_total\": {rung_ratio_18b_ops30_total:.6},\n"));
    json.push_str(&format!("    \"fourier_bounds_pass\": {fourier_bounds_pass},\n"));
    json.push_str(&format!("    \"fourier_pairs_matched\": {fourier_pairs_matched},\n"));
    json.push_str(&format!("    \"fourier_pairs_total\": {fourier_pairs_total},\n"));
    json.push_str(&format!("    \"partial_sub_rho_count\": {partial_sub_rho_count},\n"));
    json.push_str(&format!("    \"all_deployed_above_rho\": {all_deployed_above_rho},\n"));
    json.push_str(&format!(
        "    \"curve25519_call_prefix_bits\": {:.6},\n",
        deployed_rows[0].conservative_call_prefix_bits
    ));
    json.push_str(&format!(
        "    \"curve25519_dense_la_bits\": {:.6},\n",
        deployed_rows[0].conservative_dense_la_bits
    ));
    json.push_str("    \"published_recursion_threshold_log2_s\": 131072\n");
    json.push_str("  },\n");

    // Panel 1 Calibration rows
    json.push_str("  \"panel1_calibration\": [\n");
    for (idx, r) in calib_rows.iter().enumerate() {
        let comma = if idx + 1 < calib_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\": {}, \"bits\": {}, \"vars\": {}, \"edges\": {}, \"tw_minfill\": {}, \"exact_count\": {}, \"brute_count\": {}, \"exact_flops\": {}, \"matched\": {}}}{comma}\n",
            r.0, r.1, r.2, r.3, r.4, r.5, r.6, r.7, r.8
        ));
    }
    json.push_str("  ],\n");

    // Panel 1 Rung summary
    json.push_str("  \"panel1_rung_summary\": [\n");
    for (idx, r) in p1_rung_summaries.iter().enumerate() {
        let comma = if idx + 1 < p1_rung_summaries.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"median_order\": {:.1}, \"median_btn_vars\": {:.1}, \"median_btn_edges\": {:.1}, \"median_btn_dmax\": {:.1}, \"median_tw_mindeg\": {:.1}, \"median_tw_minfill\": {:.1}, \"median_log2_flops_1call\": {:.4}, \"median_log2_flops_total\": {:.4}, \"median_log2_ops30_1call\": {:.4}, \"median_log2_ops30_total\": {:.4}, \"median_chain_flops\": {:.1}, \"median_rho_ops\": {:.1}, \"median_rho_aa_ops\": {:.1}, \"median_sumset_ops\": {:.1}, \"median_brute_sumset_ops\": {:.1}, \"median_la_ops\": {:.1}, \"log2_ops30_over_rho_1call\": {:.4}, \"log2_ops30_over_rho_total\": {:.4}}}{comma}\n",
            r.0, r.1, r.2, r.3, r.4, r.5, r.6, r.7, r.8, r.9, r.10, r.11, r.12, r.13, r.14, r.15, r.16, r.17, r.18
        ));
    }
    json.push_str("  ],\n");

    // Panel 1 Stream summary (for Otto A/A_prime cells)
    json.push_str("  \"panel1_stream_summary\": [\n");
    let mut s_entries = Vec::new();
    for stream in ["A", "A_prime"] {
        let sub: Vec<&Panel1InstanceRow> = p1_rows.iter().filter(|r| r.stream == stream).collect();
        let sub_18: Vec<&Panel1InstanceRow> = sub.iter().copied().filter(|r| r.bits == 18).collect();
        let xs: Vec<f64> = sub.iter().map(|r| f64::from(r.bits)).collect();
        let ys_tw: Vec<f64> = sub.iter().map(|r| r.btn_tw_minfill as f64).collect();
        let (tw_s, _, _) = ols_slope_r2(&xs, &ys_tw);
        let ys_rho: Vec<f64> = sub.iter().map(|r| (r.rho_ops as f64).log2()).collect();
        let xs_n: Vec<f64> = sub.iter().map(|r| (r.order as f64).log2()).collect();
        let (rho_s, _, _) = ols_slope_r2(&xs_n, &ys_rho);
        let med_rho_18 = median_f64(&sub_18.iter().map(|r| r.rho_ops as f64).collect::<Vec<_>>());
        let med_rho_aa_18 = median_f64(&sub_18.iter().map(|r| r.rho_aa_ops as f64).collect::<Vec<_>>());
        let med_btn_log2_18 = median_f64(&sub_18.iter().map(|r| r.btn_log2_ops30_total).collect::<Vec<_>>());
        let med_sumset_18 = median_f64(&sub_18.iter().map(|r| r.m2_sumset_ops as f64).collect::<Vec<_>>());
        let med_chain_18 = median_f64(&sub_18.iter().map(|r| r.chain_flops as f64).collect::<Vec<_>>());
        let m2_ok = sub.iter().filter(|r| r.m2_verified).count();
        let chain_ok = sub.iter().filter(|r| r.chain_ok).count();
        s_entries.push(format!(
            "    {{\"stream\": \"{stream}\", \"m2_verified\": {m2_ok}, \"chain_verified\": {chain_ok}, \"btn_tw_slope\": {tw_s:.6}, \"rho_alpha\": {rho_s:.6}, \"median_rho_18b_ops\": {med_rho_18:.2}, \"median_rho_aa_18b_ops\": {med_rho_aa_18:.2}, \"median_btn_18b_log2_ops30_total\": {med_btn_log2_18:.4}, \"median_sumset_18b_ops\": {med_sumset_18:.2}, \"median_chain_18b_flops\": {med_chain_18:.2}}}"
        ));
    }
    json.push_str(&s_entries.join(",\n"));
    json.push_str("\n  ],\n");

    // Panel 1 per-instance rows
    json.push_str("  \"panel1_instances\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"stream\": \"{}\", \"idx\": {}, \"p\": {}, \"order\": {}, \"m2_verified\": {}, \"m2_fb_size\": {}, \"m2_relations\": {}, \"m2_sumset_ops\": {}, \"m2_brute_ops\": {}, \"m2_la_ops\": {}, \"m3_tested\": {}, \"m3_verified\": {}, \"m3_fb_size\": {}, \"m3_la_ops\": {}, \"btn_vars\": {}, \"btn_edges\": {}, \"btn_vertices\": {}, \"btn_dmax\": {}, \"btn_tw_mindeg\": {}, \"btn_tw_minfill\": {}, \"btn_log2_flops_1call\": {:.4}, \"btn_log2_flops_total\": {:.4}, \"btn_log2_ops30_1call\": {:.4}, \"btn_log2_ops30_total\": {:.4}, \"chain_tw\": {}, \"chain_count\": {}, \"chain_flops\": {}, \"chain_ok\": {}, \"rho_verified\": {}, \"rho_ops\": {}, \"rho_fm_i10\": {}, \"rho_aa_verified\": {}, \"rho_aa_ops\": {}, \"rho_aa_fm_i10\": {}}}{comma}\n",
            r.bits, r.stream, r.idx, r.p, r.order, r.m2_verified, r.m2_fb_size, r.m2_relations,
            r.m2_sumset_ops, r.m2_brute_ops, r.m2_la_ops, r.m3_tested, r.m3_verified, r.m3_fb_size,
            r.m3_la_ops, r.btn_vars, r.btn_edges, r.btn_vertices, r.btn_dmax, r.btn_tw_mindeg,
            r.btn_tw_minfill, r.btn_log2_flops_1call, r.btn_log2_flops_total, r.btn_log2_ops30_1call,
            r.btn_log2_ops30_total, r.chain_tw, r.chain_count, r.chain_flops, r.chain_ok,
            r.rho_verified, r.rho_ops, r.rho_fm_i10, r.rho_aa_verified, r.rho_aa_ops, r.rho_aa_fm_i10
        ));
    }
    json.push_str("  ],\n");

    // Panel 2a: Fourier gadget
    json.push_str("  \"panel2_fourier_gadget\": [\n");
    for (idx, r) in fourier_rows.iter().enumerate() {
        let comma = if idx + 1 < fourier_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"d\": {}, \"j\": {}, \"k\": {}, \"n\": {}, \"length\": {}, \"first\": {}, \"second\": {}, \"edge_count\": {}, \"edge_bound\": {}, \"edge_bound_pass\": {}, \"vertex_count\": {}, \"max_degree\": {}, \"degree_bound\": {:.4}, \"degree_bound_pass\": {}, \"pairs_tested\": {}, \"pairs_matched\": {}, \"all_matched\": {}}}{comma}\n",
            r.params.d, r.params.j, r.params.k, r.params.n, r.params.length, r.params.first,
            r.params.second, r.edge_count, r.edge_bound, r.edge_bound_pass, r.vertex_count,
            r.max_degree, r.degree_bound_f64, r.degree_bound_pass, r.pairs_tested,
            r.pairs_matched, r.all_matched
        ));
    }
    json.push_str("  ],\n");

    // Panel 2b: Partial contraction
    json.push_str("  \"panel2_partial_contraction\": [\n");
    for (idx, r) in partial_rows.iter().enumerate() {
        let comma = if idx + 1 < partial_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"rho_bits\": {:.2}, \"best_exact_tw_bits\": {:.4}, \"best_asymp_unit_bits\": {:.4}, \"best_asymp_fourier_bits\": {:.4}, \"best_m_asymp_unit\": {}, \"best_g_asymp_unit\": {}, \"sub_rho_found\": {}}}{comma}\n",
            r.bits, r.rho_bits, r.best_exact_tw_bits, r.best_asymp_unit_bits,
            r.best_asymp_fourier_bits, r.best_m_asymp_unit, r.best_g_asymp_unit, r.sub_rho_found
        ));
    }
    json.push_str("  ],\n");

    // Panel 3a: Deployed curves
    json.push_str("  \"panel3_deployed_curves\": [\n");
    for (idx, r) in deployed_rows.iter().enumerate() {
        let comma = if idx + 1 < deployed_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"name\": \"{}\", \"field_bits\": {}, \"subgroup_bits\": {}, \"cofactor\": {}, \"default_m\": {}, \"rho_bits\": {:.2}, \"bare_call_prefix_bits\": {:.4}, \"conservative_call_prefix_bits\": {:.4}, \"bare_sparse_la_bits\": {:.4}, \"bare_cw_la_bits\": {:.4}, \"bare_dense_la_bits\": {:.4}, \"conservative_dense_la_bits\": {:.4}, \"asymp_single_call_unit_bits\": {:.4}, \"asymp_single_call_fourier_bits\": {:.4}, \"best_overall_over_m_sparse_bits\": {:.4}, \"best_overall_over_m_dense_bits\": {:.4}, \"recursion_u_fourier\": {}, \"strictly_above_rho\": {}}}{comma}\n",
            r.name, r.field_bits, r.subgroup_bits, r.cofactor, r.default_m, r.rho_bits,
            r.bare_call_prefix_bits, r.conservative_call_prefix_bits, r.bare_sparse_la_bits,
            r.bare_cw_la_bits, r.bare_dense_la_bits, r.conservative_dense_la_bits,
            r.asymp_single_call_unit_bits, r.asymp_single_call_fourier_bits,
            r.best_overall_over_m_sparse_bits, r.best_overall_over_m_dense_bits,
            r.recursion_u_fourier, r.strictly_above_rho
        ));
    }
    json.push_str("  ],\n");

    // Panel 3b: Crossover b*
    json.push_str("  \"panel3_asymptotic_crossover\": [\n");
    for (idx, r) in crossover_rows.iter().enumerate() {
        let comma = if idx + 1 < crossover_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"label\": \"{}\", \"c\": {:.2}, \"c_edge\": {:.2}, \"m\": {}, \"required_log2_s\": {:.4}, \"log2_b_star\": {:.4}, \"exceeds_2_pow_16\": {}}}{comma}\n",
            r.label, r.c, r.c_edge, r.m, r.required_log2_s, r.log2_b_star, r.exceeds_2_pow_16
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output parent dir");
        }
    }
    fs::write(&out_path, &json).expect("write measurements.json");

    println!(
        "AKSHIMA-BTN-CROSSOVER-AUDIT-20261223: verdict={verdict} elapsed={elapsed_s:.3}s \
         m2={m2_verified_count}/30 m3={m3_verified_count}/{m3_rows_count} \
         chain_tw2={chain_ok_count}/30 calib={calib_exact_matches}/{} \
         tw_slope={btn_tw_slope:.3} btn_over_rho_18b_tot={rung_ratio_18b_ops30_total:.2e}x \
         fourier_bounds={fourier_bounds_pass}/5 fourier_exact={fourier_pairs_matched}/{fourier_pairs_total} \
         partial_sub_rho={partial_sub_rho_count} deployed_safe={all_deployed_above_rho}",
        CALIBRATION_PRIMES.len()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ec_group_laws_and_rho() {
        let mut rng = SplitMix64::new(0x1234_5678);
        let inst = generate_prime_order_instance(12, &mut rng);
        assert!(inst.curve.is_on_curve(inst.curve.gen));
        assert!(inst.curve.is_on_curve(inst.target_q));
        let rho = cyclefree_pollard_rho(&inst.curve, inst.target_q, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.recovered_x, inst.secret_x);
    }

    #[test]
    fn test_hashed_fb_m2_and_m3_soundness() {
        let mut rng = SplitMix64::new(0xABCD_EF01);
        let inst = generate_prime_order_instance(11, &mut rng);
        let r2 = solve_hashed_fb(&inst.curve, inst.target_q, 2, 1.35, &mut rng);
        assert!(r2.verified);
        assert_eq!(r2.recovered_x, inst.secret_x);
        let r3 = solve_hashed_fb(&inst.curve, inst.target_q, 3, 1.85, &mut rng);
        assert!(r3.verified);
        assert_eq!(r3.recovered_x, inst.secret_x);
    }

    #[test]
    fn test_planted_tw2_chain_exact_contraction() {
        for bits in [8usize, 12, 16, 18] {
            let witness = 0x2A55u64 & ((1u64 << bits) - 1);
            let net = build_planted_chain_btn(bits, witness);
            let elim = analyze_elimination(&net, MAX_BTN_VERTICES_CAP);
            assert_eq!(elim.tw_minfill, 2);
            let exact = contract_exact(&net, &elim.order_minfill, MAX_LIVE_TENSOR_RANK)
                .expect("tw=2 chain must contract live");
            assert_eq!(exact.count, 1);
            assert_eq!(exact.peak_rank, 2);
        }
    }

    #[test]
    fn test_ec_add_btn_exact_calibration_parity() {
        for &p in &CALIBRATION_PRIMES {
            let curve = build_calibration_curve(p);
            let x_r = match curve.scalar_mul_clean(2, curve.gen) {
                Point::Aff(x, _) => x,
                Point::Inf => 1,
            };
            let net = build_ec_add_btn(&curve, x_r, 5 % p, 1 % p, (p * 3 / 4).max(2));
            let elim = analyze_elimination(&net, MAX_BTN_VERTICES_CAP);
            let exact_count =
                if let Some(exact) = contract_exact(&net, &elim.order_minfill, MAX_LIVE_TENSOR_RANK)
                {
                    exact.count
                } else {
                    let mut sum = 0u128;
                    let hash_alpha = 5 % p;
                    let hash_beta = 1 % p;
                    let hash_tau = (p * 3 / 4).max(2);
                    for x1_val in 0..p {
                        if mod_add(mod_mul(hash_alpha, x1_val, p), hash_beta, p) >= hash_tau {
                            continue;
                        }
                        for w_val in 0..p {
                            let snet = build_ec_add_btn_sliced(
                                &curve,
                                x_r,
                                hash_alpha,
                                hash_beta,
                                hash_tau,
                                x1_val,
                                w_val,
                            );
                            let selim = analyze_elimination(&snet, MAX_BTN_VERTICES_CAP);
                            let sexact = contract_exact(
                                &snet,
                                &selim.order_minfill,
                                MAX_LIVE_TENSOR_RANK,
                            )
                            .expect("sliced calibration curve must contract live");
                            sum += sexact.count;
                        }
                    }
                    sum
                };
            let brute = brute_force_ec_add_count(&curve, x_r, 5 % p, 1 % p, (p * 3 / 4).max(2));
            assert_eq!(exact_count, brute, "mismatch at calibration prime p={p}");
        }
    }

    #[test]
    fn test_fourier_thm3_bounds_and_exact_products() {
        let mut rng = SplitMix64::new(0x5555_AAAA);
        for &d in &FOURIER_D {
            let row = audit_fourier_gadget(d, 32, &mut rng);
            assert!(row.edge_bound_pass, "edge bound failed at d={d}");
            assert!(row.degree_bound_pass, "degree bound failed at d={d}");
            assert!(row.all_matched, "product mismatch at d={d}");
        }
    }

    #[test]
    fn test_partial_contraction_no_sub_rho() {
        let rows = audit_partial_contraction(&PARTIAL_B, &PARTIAL_M);
        assert_eq!(rows.len(), PARTIAL_B.len());
        for r in rows {
            assert!(!r.sub_rho_found, "unexpected sub-rho at b={}", r.bits);
        }
    }

    #[test]
    fn test_deployed_curves_and_crossover_cert() {
        let deployed = audit_deployed_curves();
        assert_eq!(deployed.len(), 5);
        assert!(deployed[0].conservative_call_prefix_bits >= 149.0);
        assert!(deployed[0].conservative_dense_la_bits >= 412.0);
        for r in &deployed {
            assert!(r.strictly_above_rho, "curve {} below rho", r.name);
            assert_eq!(r.recursion_u_fourier, 0);
        }
        let cross = audit_asymptotic_crossover();
        assert!(cross[1].log2_b_star > 30.0); // m=3 unit optimistic
        assert!(cross[2].log2_b_star > 95.0); // m=5 sparse LA unit optimistic
        assert!(cross[3].log2_b_star > 190.0); // m=7 dense LA unit optimistic
    }
}
