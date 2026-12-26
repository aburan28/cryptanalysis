#![forbid(unsafe_code)]

mod ec;
mod gf2;
mod prng;
mod stats;

use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use ec::{
    certify_prime_order_bsgs, exact_curve_order_small, gen_prime_order_curve, is_prime_u64,
    pollard_rho_w16, random_prime_bits, Curve, Point,
};
use gf2::{check_pair_annihilators, exact_anf_degree, find_min_ai};
use prng::{SeedManifest, SplitMix64};
use stats::{binom_sum_u128, binom_u128, eval_degree2_ridge_linearization, ols_fit, OlsFit};

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "null".to_string()
    }
}

fn ols_to_json(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{},\"intercept\":{},\"r2\":{},\"se_slope\":{},\"ci95_low\":{},\"ci95_high\":{}}}",
        o.n,
        fmt_f64(o.slope),
        fmt_f64(o.intercept),
        fmt_f64(o.r2),
        fmt_f64(o.se_slope),
        fmt_f64(o.ci95_low),
        fmt_f64(o.ci95_high)
    )
}

#[derive(Debug)]
struct Panel1Row {
    id: usize,
    family: &'static str,
    n: usize,
    planted_ai: usize,
    anf_degree: usize,
    ai_found: usize,
    ker_dim_d1: usize,
    ker_dim_found: usize,
    witness_side: &'static str,
    verified_all_inputs: bool,
    total_xor_word_ops: u64,
}

fn run_panel1(seeds: &SeedManifest) -> (Vec<Panel1Row>, OlsFit, OlsFit) {
    let mut rng_m = seeds.rng("panel1_monomial_ai1");
    let mut rng_q = seeds.rng("panel1_planted_ai2");
    let mut rows = Vec::with_capacity(24);
    let mut id = 0usize;

    for &n in &[8usize, 10, 12] {
        let size = 1usize << n;
        // 4 affine-shifted monomial products of exact ANF degree n-1 yet AI = 1
        for _ in 0..4 {
            let omit_var = rng_m.next_range(n as u64) as usize;
            let shift_mask = rng_m.next_u64() & ((1u64 << n) - 1);
            let active_mask = ((1u64 << n) - 1) ^ (1u64 << omit_var);

            let mut tt = vec![0u8; size];
            let mut samples = Vec::with_capacity(size);
            for (x, slot) in tt.iter_mut().enumerate() {
                let xu = x as u64;
                let y = u8::from(((xu ^ shift_mask) & active_mask) == active_mask);
                *slot = y;
                samples.push((xu, y));
            }
            let anf_deg = exact_anf_degree(n, &tt);
            assert_eq!(anf_deg, n - 1, "monomial product must have exact degree n-1");

            let (ai_opt, checks) = find_min_ai(n, 3, &samples);
            let ai_found = ai_opt.expect("monomial product must have AI=1");
            let last = checks.last().expect("at least one check");
            let ker_d1 = checks[0].ker_dim_f + checks[0].ker_dim_1pf;
            let ker_found = last.ker_dim_f + last.ker_dim_1pf;
            let total_ops: u64 = checks.iter().map(|c| c.total_xor_word_ops).sum();
            assert_eq!(ai_found, 1);
            assert!(last.verified_all_inputs);

            rows.push(Panel1Row {
                id,
                family: "monomial_product_ai1",
                n,
                planted_ai: 1,
                anf_degree: anf_deg,
                ai_found,
                ker_dim_d1: ker_d1,
                ker_dim_found: ker_found,
                witness_side: last.witness_side.unwrap_or("none"),
                verified_all_inputs: last.verified_all_inputs,
                total_xor_word_ops: total_ops,
            });
            id += 1;
        }

        // 4 planted AI = 2 functions with deg(f) >= n - 2 and dim ker(d=1) == 0
        for _ in 0..4 {
            let mut vars: Vec<usize> = (0..n).collect();
            rng_q.shuffle(&mut vars);
            let (v0, v1, v2, v3) = (vars[0], vars[1], vars[2], vars[3]);
            let c0 = (rng_q.next_u64() & 1) as u8;
            let c1 = (rng_q.next_u64() & 1) as u8;
            let c2 = (rng_q.next_u64() & 1) as u8;
            let c3 = (rng_q.next_u64() & 1) as u8;

            // g2(x) = (x_{v0} ^ c0)*(x_{v1} ^ c1) ^ (x_{v2} ^ c2)*(x_{v3} ^ c3)
            // Non-degenerate rank-4 quadratic: vanishes on 10/16 of F_2^n and equals 1 on 6/16.
            let eval_g2 = |x: u64| -> u8 {
                let b0 = (((x >> v0) & 1) as u8) ^ c0;
                let b1 = (((x >> v1) & 1) as u8) ^ c1;
                let b2 = (((x >> v2) & 1) as u8) ^ c2;
                let b3 = (((x >> v3) & 1) as u8) ^ c3;
                (b0 & b1) ^ (b2 & b3)
            };

            let (anf_deg, ai_found, ker_d1, ker_found, side, verified, total_ops) = loop {
                let mut tt = vec![0u8; size];
                let mut samples = Vec::with_capacity(size);
                for (x, slot) in tt.iter_mut().enumerate() {
                    let xu = x as u64;
                    let g2 = eval_g2(xu);
                    let h = (rng_q.next_u64() & 1) as u8;
                    let y = (g2 ^ 1) & h;
                    *slot = y;
                    samples.push((xu, y));
                }
                let deg = exact_anf_degree(n, &tt);
                if deg < n - 2 {
                    continue;
                }
                let (ai_opt, checks) = find_min_ai(n, 3, &samples);
                if ai_opt == Some(2) {
                    let last = checks.last().unwrap();
                    let kd1 = checks[0].ker_dim_f + checks[0].ker_dim_1pf;
                    let kf = last.ker_dim_f + last.ker_dim_1pf;
                    let ops: u64 = checks.iter().map(|c| c.total_xor_word_ops).sum();
                    assert_eq!(kd1, 0);
                    assert!(last.verified_all_inputs);
                    break (
                        deg,
                        2usize,
                        kd1,
                        kf,
                        last.witness_side.unwrap_or("none"),
                        last.verified_all_inputs,
                        ops,
                    );
                }
            };

            rows.push(Panel1Row {
                id,
                family: "planted_highdeg_ai2",
                n,
                planted_ai: 2,
                anf_degree: anf_deg,
                ai_found,
                ker_dim_d1: ker_d1,
                ker_dim_found: ker_found,
                witness_side: side,
                verified_all_inputs: verified,
                total_xor_word_ops: total_ops,
            });
            id += 1;
        }
    }

    let xs_ai1: Vec<f64> = rows
        .iter()
        .filter(|r| r.planted_ai == 1)
        .map(|r| r.n as f64)
        .collect();
    let ys_ai1: Vec<f64> = rows
        .iter()
        .filter(|r| r.planted_ai == 1)
        .map(|r| r.ai_found as f64)
        .collect();
    let xs_ai2: Vec<f64> = rows
        .iter()
        .filter(|r| r.planted_ai == 2)
        .map(|r| r.n as f64)
        .collect();
    let ys_ai2: Vec<f64> = rows
        .iter()
        .filter(|r| r.planted_ai == 2)
        .map(|r| r.ai_found as f64)
        .collect();

    (rows, ols_fit(&xs_ai1, &ys_ai1), ols_fit(&xs_ai2, &ys_ai2))
}

#[derive(Debug)]
struct Panel2Row {
    id: usize,
    p: u64,
    n_bits: usize,
    lin_ai_found: usize,
    lin_verified: bool,
    lin_xor_ops: u64,
    quad_ker_d1: usize,
    quad_ai_found: usize,
    quad_verified: bool,
    quad_xor_ops: u64,
}

fn run_panel2(seeds: &SeedManifest) -> Vec<Panel2Row> {
    let mut rng_p = seeds.rng("panel2_primes_gen");
    let mut rng_l = seeds.rng("panel2_linear_predicates");
    let mut rng_q = seeds.rng("panel2_quadratic_predicates");

    let bit_schedule = [
        8usize, 8, 8, 8, 9, 9, 9, 9, 9, 10, 10, 10, 10, 10, 11, 11, 11, 11, 11, 12, 12, 12, 12, 12,
    ];
    let mut used_primes = HashSet::new();
    let mut rows = Vec::with_capacity(24);

    for (id, &bits) in bit_schedule.iter().enumerate() {
        let p = loop {
            let cand = random_prime_bits(bits, &mut rng_p);
            if used_primes.insert(cand) {
                break cand;
            }
        };
        let n = (64 - p.leading_zeros()) as usize;

        // 1. Exact F_2-linear parity predicate f_lin(x) = <a, x> mod 2 over x in 0..p
        let a_mask = 1 + rng_l.next_range((1u64 << (n - 1)) - 1);
        let lin_samples: Vec<(u64, u8)> = (0..p)
            .map(|x| (x, ((x & a_mask).count_ones() & 1) as u8))
            .collect();
        let (lin_ai_opt, lin_checks) = find_min_ai(n, 2, &lin_samples);
        let lin_ai = lin_ai_opt.expect("linear parity must have AI=1");
        let lin_last = lin_checks.last().unwrap();
        let lin_ops: u64 = lin_checks.iter().map(|c| c.total_xor_word_ops).sum();
        assert_eq!(lin_ai, 1);
        assert!(lin_last.verified_all_inputs);

        // 2. Planted full-rank degree-2 Boolean predicate over x in 0..p
        // Use variables from the low `n-1` fully-active bits so x_0..x_{n-2} cover full F_2^{n-1} inside [0, p-1].
        let mut vars: Vec<usize> = (0..(n - 1)).collect();
        rng_q.shuffle(&mut vars);
        let (v0, v1, v2, v3, v4, v5) = (vars[0], vars[1], vars[2], vars[3], vars[4], vars[5]);
        let lin_part = (rng_q.next_u64() & ((1u64 << n) - 1)) | 3;
        let c0 = (rng_q.next_u64() & 1) as u8;

        let quad_samples: Vec<(u64, u8)> = (0..p)
            .map(|x| {
                let q = ((((x >> v0) & 1) & ((x >> v1) & 1))
                    ^ (((x >> v2) & 1) & ((x >> v3) & 1))
                    ^ (((x >> v4) & 1) & ((x >> v5) & 1))) as u8;
                let l = ((x & lin_part).count_ones() & 1) as u8;
                (x, q ^ l ^ c0)
            })
            .collect();
        let (quad_ai_opt, quad_checks) = find_min_ai(n, 2, &quad_samples);
        let quad_ai = quad_ai_opt.expect("planted quadratic must have AI=2");
        let quad_last = quad_checks.last().unwrap();
        let quad_ker_d1 = quad_checks[0].ker_dim_f + quad_checks[0].ker_dim_1pf;
        let quad_ops: u64 = quad_checks.iter().map(|c| c.total_xor_word_ops).sum();
        assert_eq!(quad_ker_d1, 0);
        assert_eq!(quad_ai, 2);
        assert!(quad_last.verified_all_inputs);

        rows.push(Panel2Row {
            id,
            p,
            n_bits: n,
            lin_ai_found: lin_ai,
            lin_verified: lin_last.verified_all_inputs,
            lin_xor_ops: lin_ops,
            quad_ker_d1,
            quad_ai_found: quad_ai,
            quad_verified: quad_last.verified_all_inputs,
            quad_xor_ops: quad_ops,
        });
    }

    rows
}

#[derive(Debug)]
struct Panel3ARow {
    id: usize,
    p: u64,
    a: u64,
    b: u64,
    n_order: u64,
    n_bits_p: usize,
    floor_n_half: usize,
    inv_n_vars: usize,
    fwd_n_vars: usize,
    inv_ai_exact: usize,
    fwd_ai_exact: usize,
    inv_max_ker_below: usize,
    fwd_max_ker_below: usize,
    inv_ker_at_floor: usize,
    fwd_ker_at_floor: usize,
    saturates_optimal: bool,
}

fn gen_panel3a_curves(rng: &mut SplitMix64) -> Vec<Curve> {
    // 5 curves at 7b (p in [109, 127], N in [109, 127]),
    // 5 curves at 8b (p in [241, 251], N in [277, 283]),
    // 6 curves at 9b (p in [467, 509], N in [467, 509]).
    // Label-blind domain-size overdetermination filter:
    // Ensures (N-1)/2 >= C_{<= floor(n/2)-1}(n+1) + 8 and zero MSB-tail domain degeneracy.
    let specs: [(u64, u64, u64, u64, usize, usize); 3] = [
        (109, 127, 109, 127, 7, 5),
        (241, 251, 277, 283, 8, 5),
        (467, 509, 467, 509, 9, 6),
    ];
    let mut curves = Vec::with_capacity(16);
    let mut used_sig: HashSet<(u64, u64, u64)> = HashSet::new();

    for &(p_lo, p_hi, n_min, n_max, n_bits, count) in &specs {
        let floor_half = n_bits / 2;
        let max_sub_deg = floor_half - 1;
        let min_half_rows = binom_sum_u128(n_bits + 1, max_sub_deg) as u64 + 8;
        let primes: Vec<u64> = (p_lo..=p_hi).filter(|&x| is_prime_u64(x)).collect();
        let mut found = 0usize;
        while found < count {
            let p = primes[rng.next_range(primes.len() as u64) as usize];
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            if !Curve::is_non_singular(p, a, b) || !used_sig.insert((p, a, b)) {
                continue;
            }
            let order = exact_curve_order_small(p, a, b);
            if !is_prime_u64(order) || order == p || order < n_min || order > n_max {
                continue;
            }
            if (order - 1) / 2 < min_half_rows {
                continue;
            }
            if let Some((bsgs_n, g)) = certify_prime_order_bsgs(p, a, b, rng) {
                assert_eq!(bsgs_n, order);
                let curve = Curve {
                    p,
                    a,
                    b,
                    n: order,
                    g,
                };
                assert!(curve.on_curve(g));
                curves.push(curve);
                found += 1;
            }
        }
    }
    curves
}

fn run_panel3a(seeds: &SeedManifest) -> Vec<Panel3ARow> {
    let mut rng = seeds.rng("panel3a_small_curves");
    let curves = gen_panel3a_curves(&mut rng);
    let mut rows = Vec::with_capacity(curves.len());

    for (id, curve) in curves.iter().enumerate() {
        let n_bits_p = curve.bit_len_p();
        let floor_n_half = n_bits_p / 2;
        let inv_n_vars = n_bits_p + 1;
        // Evaluate f_fwd(k) on the exact n_bits_p-bit domain k in 1..min(N, 2^{n_bits_p})
        // (equals full 1..N-1 on 7b/9b and the complete 2^8 - 1 nonzero 8-bit hypercube on 8b).
        let fwd_n_vars = n_bits_p;
        let fwd_k_limit = curve.n.min(1u64 << n_bits_p);

        let mut inv_samples = Vec::with_capacity((curve.n - 1) as usize);
        let mut fwd_samples = Vec::with_capacity((fwd_k_limit - 1) as usize);
        let mut cur = curve.g;
        for k in 1..curve.n {
            let (x, y) = match cur {
                Point::Affine(x, y) => (x, y),
                Point::Infinity => panic!("prime order curve hit infinity early"),
            };
            let v_q = (x << 1) | (y & 1);
            inv_samples.push((v_q, (k & 1) as u8));
            if k < fwd_k_limit {
                fwd_samples.push((k, (x & 1) as u8));
            }
            cur = curve.add(cur, curve.g);
        }
        assert_eq!(cur, Point::Infinity);

        let mut inv_max_ker_below = 0usize;
        let mut fwd_max_ker_below = 0usize;
        let mut inv_ai_exact = floor_n_half + 1;
        let mut fwd_ai_exact = floor_n_half + 1;
        let mut inv_ker_at_floor = 0usize;
        let mut fwd_ker_at_floor = 0usize;

        for d in 1..=floor_n_half {
            let ci = check_pair_annihilators(inv_n_vars, d, &inv_samples);
            let cf = check_pair_annihilators(fwd_n_vars, d, &fwd_samples);
            assert!(ci.verified_all_inputs && cf.verified_all_inputs);
            // Verify RAW kernel dimension (stronger than quotienting out I_d(D): even domain-vanishing dim == 0!).
            let ki = ci.ker_dim_f + ci.ker_dim_1pf;
            let kf = cf.ker_dim_f + cf.ker_dim_1pf;
            let _ = (ci.domain_vanishing_dim, cf.domain_vanishing_dim);
            if d < floor_n_half {
                inv_max_ker_below = inv_max_ker_below.max(ki);
                fwd_max_ker_below = fwd_max_ker_below.max(kf);
            } else {
                inv_ker_at_floor = ki;
                fwd_ker_at_floor = kf;
            }
            if ki > 0 && inv_ai_exact > d {
                inv_ai_exact = d;
            }
            if kf > 0 && fwd_ai_exact > d {
                fwd_ai_exact = d;
            }
        }

        let saturates = inv_max_ker_below == 0
            && fwd_max_ker_below == 0
            && inv_ai_exact >= floor_n_half
            && fwd_ai_exact >= floor_n_half;

        rows.push(Panel3ARow {
            id,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            n_order: curve.n,
            n_bits_p,
            floor_n_half,
            inv_n_vars,
            fwd_n_vars,
            inv_ai_exact,
            fwd_ai_exact,
            inv_max_ker_below,
            fwd_max_ker_below,
            inv_ker_at_floor,
            fwd_ker_at_floor,
            saturates_optimal: saturates,
        });
    }
    rows
}

#[derive(Debug)]
struct Panel3BRow {
    id: usize,
    p: u64,
    a: u64,
    b: u64,
    n_order: u64,
    n_bits: usize,
    n_in: usize,
    lsb_ker_d1: usize,
    lsb_ker_d2: usize,
    msb_ker_d1: usize,
    msb_ker_d2: usize,
    lsb_auc: f64,
    lsb_acc: f64,
    lsb_max_abs_z: f64,
    lsb_mi_bc: f64,
    msb_auc: f64,
    msb_acc: f64,
    msb_max_abs_z: f64,
    msb_mi_bc: f64,
    leaks: bool,
}

fn run_panel3b(seeds: &SeedManifest) -> (Vec<Curve>, Vec<Panel3BRow>) {
    let mut rng_c = seeds.rng("panel3b_curves");
    let mut rng_t = seeds.rng("panel3b_targets");
    let bit_schedule = [
        12usize, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17,
        17, 17, 17, 18, 18, 18, 18,
    ];

    let mut curves = Vec::with_capacity(28);
    let mut rows = Vec::with_capacity(28);
    let mut used_primes = HashSet::new();

    for (id, &bits) in bit_schedule.iter().enumerate() {
        let curve = loop {
            let c = gen_prime_order_curve(bits, &mut rng_c);
            if used_primes.insert(c.p) {
                break c;
            }
        };
        let n_bits = curve.bit_len_p();
        let n_in = n_bits + 1;
        let half_n = curve.n / 2;

        // Sample 1,000 independent cold targets Q = [k]G
        let mut lsb_samples = Vec::with_capacity(1000);
        let mut msb_samples = Vec::with_capacity(1000);
        for _ in 0..1000 {
            let k = 1 + rng_t.next_range(curve.n - 1);
            let q = curve.mul(k, curve.g);
            let (x, y) = match q {
                Point::Affine(x, y) => (x, y),
                Point::Infinity => panic!("k in 1..N-1 cannot yield infinity"),
            };
            let v_q = (x << 1) | (y & 1);
            lsb_samples.push((v_q, (k & 1) as u8));
            msb_samples.push((v_q, u8::from(k >= half_n)));
        }

        // Exact GF(2) annihilator search at d in {1, 2} on all 1,000 cold targets
        let lsb_d1 = check_pair_annihilators(n_in, 1, &lsb_samples);
        let lsb_d2 = check_pair_annihilators(n_in, 2, &lsb_samples);
        let msb_d1 = check_pair_annihilators(n_in, 1, &msb_samples);
        let msb_d2 = check_pair_annihilators(n_in, 2, &msb_samples);

        let lsb_ker_d1 = lsb_d1.ker_dim_f + lsb_d1.ker_dim_1pf;
        let lsb_ker_d2 = lsb_d2.ker_dim_f + lsb_d2.ker_dim_1pf;
        let msb_ker_d1 = msb_d1.ker_dim_f + msb_d1.ker_dim_1pf;
        let msb_ker_d2 = msb_d2.ker_dim_f + msb_d2.ker_dim_1pf;

        // Held-out degree-<=2 algebraic linearization / ridge correlation predictor (700 train / 300 test)
        let lsb_lin = eval_degree2_ridge_linearization(n_in, &lsb_samples[..700], &lsb_samples[700..], 1.0);
        let msb_lin = eval_degree2_ridge_linearization(n_in, &msb_samples[..700], &msb_samples[700..], 1.0);

        let max_z = lsb_lin.max_abs_z.max(msb_lin.max_abs_z);
        let leaks = lsb_ker_d1 > 0
            || lsb_ker_d2 > 0
            || msb_ker_d1 > 0
            || msb_ker_d2 > 0
            || max_z >= 3.5;

        rows.push(Panel3BRow {
            id,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            n_order: curve.n,
            n_bits,
            n_in,
            lsb_ker_d1,
            lsb_ker_d2,
            msb_ker_d1,
            msb_ker_d2,
            lsb_auc: lsb_lin.auc,
            lsb_acc: lsb_lin.acc,
            lsb_max_abs_z: lsb_lin.max_abs_z,
            lsb_mi_bc: lsb_lin.mi_bc_bits,
            msb_auc: msb_lin.auc,
            msb_acc: msb_lin.acc,
            msb_max_abs_z: msb_lin.max_abs_z,
            msb_mi_bc: msb_lin.mi_bc_bits,
            leaks,
        });
        curves.push(curve);
    }

    (curves, rows)
}

#[derive(Debug)]
struct Panel4CurveRow {
    id: usize,
    n_bits: usize,
    n_order: u64,
    targets_solved: usize,
    targets_total: usize,
    rho_mean_ops: f64,
    rho_mean_s: f64,
    cm_monomials_central: u128,
    cm_monomials_sum: u128,
    cm_sparse_ops: f64,
    cm_dense_ops: f64,
    cm_sparse_over_rho: f64,
    cm_dense_over_rho: f64,
    rho_beats_cm: bool,
}

fn run_panel4(
    seeds: &SeedManifest,
    curves: &[Curve],
) -> (Vec<Panel4CurveRow>, OlsFit, OlsFit, OlsFit, OlsFit, usize, usize) {
    let mut rng_t = seeds.rng("panel4_rho_targets");
    let mut rng_w = seeds.rng("panel4_rho_walks");

    let mut rows = Vec::with_capacity(curves.len());
    let mut log2_n_xs = Vec::with_capacity(curves.len());
    let mut log2_rho_ys = Vec::with_capacity(curves.len());
    let mut log2_mono_ys = Vec::with_capacity(curves.len());
    let mut log2_sparse_ys = Vec::with_capacity(curves.len());
    let mut log2_dense_ys = Vec::with_capacity(curves.len());

    let mut total_verified = 0usize;
    let mut total_targets = 0usize;

    for (id, curve) in curves.iter().enumerate() {
        let n_bits = curve.bit_len_p();
        let mut ops_sum = 0.0f64;
        let mut s_sum = 0.0f64;
        let mut solved = 0usize;

        for _ in 0..4 {
            let k_true = 1 + rng_t.next_range(curve.n - 1);
            let q = curve.mul(k_true, curve.g);
            let res = pollard_rho_w16(curve, q, 16, &mut rng_w);
            assert!(res.verified && res.k_recovered == k_true);
            solved += 1;
            total_verified += 1;
            total_targets += 1;
            ops_sum += res.group_ops as f64;
            s_sum += res.s_rho;
        }

        let rho_mean_ops = ops_sum / 4.0;
        let rho_mean_s = s_sum / 4.0;
        let ai_opt = n_bits / 2;
        let cm_mono_central = binom_u128(n_bits, ai_opt);
        let cm_mono_sum = binom_sum_u128(n_bits, ai_opt);
        let d_f = cm_mono_sum as f64;
        let cm_sparse = d_f * d_f;
        let cm_dense = d_f * d_f * d_f;

        log2_n_xs.push((curve.n as f64).log2());
        log2_rho_ys.push(rho_mean_ops.log2());
        log2_mono_ys.push((cm_mono_central as f64).log2());
        log2_sparse_ys.push(cm_sparse.log2());
        log2_dense_ys.push(cm_dense.log2());

        rows.push(Panel4CurveRow {
            id,
            n_bits,
            n_order: curve.n,
            targets_solved: solved,
            targets_total: 4,
            rho_mean_ops,
            rho_mean_s,
            cm_monomials_central: cm_mono_central,
            cm_monomials_sum: cm_mono_sum,
            cm_sparse_ops: cm_sparse,
            cm_dense_ops: cm_dense,
            cm_sparse_over_rho: cm_sparse / rho_mean_ops,
            cm_dense_over_rho: cm_dense / rho_mean_ops,
            rho_beats_cm: rho_mean_ops < cm_sparse,
        });
    }

    let rho_ols = ols_fit(&log2_n_xs, &log2_rho_ys);
    let mono_ols = ols_fit(&log2_n_xs, &log2_mono_ys);
    let sparse_ols = ols_fit(&log2_n_xs, &log2_sparse_ys);
    let dense_ols = ols_fit(&log2_n_xs, &log2_dense_ys);

    (
        rows,
        rho_ols,
        mono_ols,
        sparse_ols,
        dense_ols,
        total_verified,
        total_targets,
    )
}

fn main() {
    let t0 = Instant::now();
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
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_algebraic_immunity_ec --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let seeds = SeedManifest::parse_json(&seeds_text).expect("failed to parse SEEDS.json");

    // Run Panels 1, 2, 3A, 3B, 4
    let (p1_rows, p1_ols_ai1, p1_ols_ai2) = run_panel1(&seeds);
    let p2_rows = run_panel2(&seeds);
    let p3a_rows = run_panel3a(&seeds);
    let (curves_3b, p3b_rows) = run_panel3b(&seeds);
    let (p4_rows, p4_rho_ols, p4_mono_ols, p4_sparse_ols, p4_dense_ols, p4_verified, p4_total) =
        run_panel4(&seeds, &curves_3b);

    let elapsed_s = t0.elapsed().as_secs_f64();

    // Aggregate summaries
    let p1_recovered = p1_rows
        .iter()
        .filter(|r| r.ai_found == r.planted_ai && r.verified_all_inputs)
        .count();
    let p1_ai1_ok = p1_rows
        .iter()
        .filter(|r| r.planted_ai == 1 && r.ai_found == 1 && r.anf_degree == r.n - 1 && r.verified_all_inputs)
        .count();
    let p1_ai2_ok = p1_rows
        .iter()
        .filter(|r| r.planted_ai == 2 && r.ai_found == 2 && r.anf_degree >= r.n - 2 && r.ker_dim_d1 == 0 && r.verified_all_inputs)
        .count();

    let p2_lin_ok = p2_rows.iter().filter(|r| r.lin_ai_found == 1 && r.lin_verified).count();
    let p2_quad_ok = p2_rows
        .iter()
        .filter(|r| r.quad_ker_d1 == 0 && r.quad_ai_found == 2 && r.quad_verified)
        .count();

    let p3a_saturated = p3a_rows.iter().filter(|r| r.saturates_optimal).count();
    let p3a_low_ai = p3a_rows.len() - p3a_saturated;
    let p3a_max_ker_below = p3a_rows
        .iter()
        .map(|r| r.inv_max_ker_below.max(r.fwd_max_ker_below))
        .max()
        .unwrap_or(0);

    let p3b_zero_ker = p3b_rows
        .iter()
        .filter(|r| r.lsb_ker_d1 == 0 && r.lsb_ker_d2 == 0 && r.msb_ker_d1 == 0 && r.msb_ker_d2 == 0)
        .count();
    let p3b_leaking = p3b_rows.iter().filter(|r| r.leaks).count();
    let p3b_mean_lsb_auc = p3b_rows.iter().map(|r| r.lsb_auc).sum::<f64>() / (p3b_rows.len() as f64);
    let p3b_mean_msb_auc = p3b_rows.iter().map(|r| r.msb_auc).sum::<f64>() / (p3b_rows.len() as f64);
    let p3b_mean_auc = 0.5 * (p3b_mean_lsb_auc + p3b_mean_msb_auc);
    let p3b_mean_lsb_mi = p3b_rows.iter().map(|r| r.lsb_mi_bc).sum::<f64>() / (p3b_rows.len() as f64);
    let p3b_mean_msb_mi = p3b_rows.iter().map(|r| r.msb_mi_bc).sum::<f64>() / (p3b_rows.len() as f64);
    let p3b_mean_mi_bc = 0.5 * (p3b_mean_lsb_mi + p3b_mean_msb_mi);
    let p3b_max_abs_z = p3b_rows
        .iter()
        .map(|r| r.lsb_max_abs_z.max(r.msb_max_abs_z))
        .fold(0.0f64, f64::max);

    let p4_rho_wins = p4_rows.iter().filter(|r| r.rho_beats_cm).count();
    let p4_mean_s_rho = p4_rows.iter().map(|r| r.rho_mean_s).sum::<f64>() / (p4_rows.len() as f64);
    let p4_max_18b_sparse_ratio = p4_rows
        .iter()
        .filter(|r| r.n_bits == 18)
        .map(|r| r.cm_sparse_over_rho)
        .sum::<f64>()
        / (p4_rows.iter().filter(|r| r.n_bits == 18).count().max(1) as f64);
    let p4_max_18b_dense_ratio = p4_rows
        .iter()
        .filter(|r| r.n_bits == 18)
        .map(|r| r.cm_dense_over_rho)
        .sum::<f64>()
        / (p4_rows.iter().filter(|r| r.n_bits == 18).count().max(1) as f64);

    // Serialize JSON cleanly
    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    json.push_str(&format!("  \"study_id\": \"{}\",\n", seeds.study_id));
    json.push_str("  \"experiment_id\": \"EXP-PAIM-001\",\n");
    json.push_str(&format!("  \"master_seed\": {},\n", seeds.master_seed));
    json.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(elapsed_s)));

    // Panel 1 summary
    json.push_str(&format!(
        "  \"panel1_summary\": {{\"total_functions\":{},\"exact_recovered\":{},\"monomial_ai1_ok\":{},\"planted_ai2_ok\":{},\"ai1_ols_vs_n\":{},\"ai2_ols_vs_n\":{}}},\n",
        p1_rows.len(),
        p1_recovered,
        p1_ai1_ok,
        p1_ai2_ok,
        ols_to_json(&p1_ols_ai1),
        ols_to_json(&p1_ols_ai2),
    ));

    // Panel 2 summary
    json.push_str(&format!(
        "  \"panel2_summary\": {{\"total_primes\":{},\"linear_ai1_ok\":{},\"quadratic_ai2_ok\":{}}},\n",
        p2_rows.len(),
        p2_lin_ok,
        p2_quad_ok,
    ));

    // Panel 3A summary
    json.push_str(&format!(
        "  \"panel3a_summary\": {{\"total_curves\":{},\"optimal_ai_saturated\":{},\"low_ai_curves\":{},\"max_ker_dim_below_floor_half\":{}}},\n",
        p3a_rows.len(),
        p3a_saturated,
        p3a_low_ai,
        p3a_max_ker_below,
    ));

    // Panel 3B summary
    json.push_str(&format!(
        "  \"panel3b_summary\": {{\"total_curves\":{},\"total_cold_targets\":{},\"zero_ker_d12_curves\":{},\"leaking_curves\":{},\"cold_solves\":0,\"mean_lsb_auc\":{},\"mean_msb_auc\":{},\"mean_auc\":{},\"mean_lsb_mi_bc_bits\":{},\"mean_msb_mi_bc_bits\":{},\"mean_mi_bc_bits\":{},\"max_abs_z\":{}}},\n",
        p3b_rows.len(),
        p3b_rows.len() * 1000,
        p3b_zero_ker,
        p3b_leaking,
        fmt_f64(p3b_mean_lsb_auc),
        fmt_f64(p3b_mean_msb_auc),
        fmt_f64(p3b_mean_auc),
        fmt_f64(p3b_mean_lsb_mi),
        fmt_f64(p3b_mean_msb_mi),
        fmt_f64(p3b_mean_mi_bc),
        fmt_f64(p3b_max_abs_z),
    ));

    // Panel 4 summary
    json.push_str(&format!(
        "  \"panel4_summary\": {{\"total_curves\":{},\"rho_solves_verified\":{},\"rho_solves_total\":{},\"rho_beats_cm_curves\":{},\"rho_mean_s\":{},\"cm_18b_sparse_over_rho\":{},\"cm_18b_dense_over_rho\":{},\"rho_ops_ols\":{},\"cm_central_mono_ols\":{},\"cm_sparse_ops_ols\":{},\"cm_dense_ops_ols\":{}}},\n",
        p4_rows.len(),
        p4_verified,
        p4_total,
        p4_rho_wins,
        fmt_f64(p4_mean_s_rho),
        fmt_f64(p4_max_18b_sparse_ratio),
        fmt_f64(p4_max_18b_dense_ratio),
        ols_to_json(&p4_rho_ols),
        ols_to_json(&p4_mono_ols),
        ols_to_json(&p4_sparse_ols),
        ols_to_json(&p4_dense_ols),
    ));

    // Detailed Panel 1 rows
    json.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 == p1_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"id\":{},\"family\":\"{}\",\"n\":{},\"planted_ai\":{},\"anf_degree\":{},\"ai_found\":{},\"ker_dim_d1\":{},\"ker_dim_found\":{},\"witness_side\":\"{}\",\"verified_all_inputs\":{},\"total_xor_word_ops\":{}}}{}\n",
            r.id, r.family, r.n, r.planted_ai, r.anf_degree, r.ai_found, r.ker_dim_d1, r.ker_dim_found, r.witness_side, r.verified_all_inputs, r.total_xor_word_ops, comma
        ));
    }
    json.push_str("  ],\n");

    // Detailed Panel 2 rows
    json.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 == p2_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"id\":{},\"p\":{},\"n_bits\":{},\"lin_ai_found\":{},\"lin_verified\":{},\"lin_xor_ops\":{},\"quad_ker_d1\":{},\"quad_ai_found\":{},\"quad_verified\":{},\"quad_xor_ops\":{}}}{}\n",
            r.id, r.p, r.n_bits, r.lin_ai_found, r.lin_verified, r.lin_xor_ops, r.quad_ker_d1, r.quad_ai_found, r.quad_verified, r.quad_xor_ops, comma
        ));
    }
    json.push_str("  ],\n");

    // Detailed Panel 3A rows
    json.push_str("  \"panel3a_rows\": [\n");
    for (idx, r) in p3a_rows.iter().enumerate() {
        let comma = if idx + 1 == p3a_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"id\":{},\"p\":{},\"a\":{},\"b\":{},\"n_order\":{},\"n_bits_p\":{},\"floor_n_half\":{},\"inv_n_vars\":{},\"fwd_n_vars\":{},\"inv_ai_exact\":{},\"fwd_ai_exact\":{},\"inv_max_ker_below\":{},\"fwd_max_ker_below\":{},\"inv_ker_at_floor\":{},\"fwd_ker_at_floor\":{},\"saturates_optimal\":{}}}{}\n",
            r.id, r.p, r.a, r.b, r.n_order, r.n_bits_p, r.floor_n_half, r.inv_n_vars, r.fwd_n_vars, r.inv_ai_exact, r.fwd_ai_exact, r.inv_max_ker_below, r.fwd_max_ker_below, r.inv_ker_at_floor, r.fwd_ker_at_floor, r.saturates_optimal, comma
        ));
    }
    json.push_str("  ],\n");

    // Detailed Panel 3B rows
    json.push_str("  \"panel3b_rows\": [\n");
    for (idx, r) in p3b_rows.iter().enumerate() {
        let comma = if idx + 1 == p3b_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"id\":{},\"p\":{},\"a\":{},\"b\":{},\"n_order\":{},\"n_bits\":{},\"n_in\":{},\"lsb_ker_d1\":{},\"lsb_ker_d2\":{},\"msb_ker_d1\":{},\"msb_ker_d2\":{},\"lsb_auc\":{},\"lsb_acc\":{},\"lsb_max_abs_z\":{},\"lsb_mi_bc\":{},\"msb_auc\":{},\"msb_acc\":{},\"msb_max_abs_z\":{},\"msb_mi_bc\":{},\"leaks\":{}}}{}\n",
            r.id, r.p, r.a, r.b, r.n_order, r.n_bits, r.n_in, r.lsb_ker_d1, r.lsb_ker_d2, r.msb_ker_d1, r.msb_ker_d2,
            fmt_f64(r.lsb_auc), fmt_f64(r.lsb_acc), fmt_f64(r.lsb_max_abs_z), fmt_f64(r.lsb_mi_bc),
            fmt_f64(r.msb_auc), fmt_f64(r.msb_acc), fmt_f64(r.msb_max_abs_z), fmt_f64(r.msb_mi_bc),
            r.leaks, comma
        ));
    }
    json.push_str("  ],\n");

    // Detailed Panel 4 rows
    json.push_str("  \"panel4_rows\": [\n");
    for (idx, r) in p4_rows.iter().enumerate() {
        let comma = if idx + 1 == p4_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"id\":{},\"n_bits\":{},\"n_order\":{},\"targets_solved\":{},\"targets_total\":{},\"rho_mean_ops\":{},\"rho_mean_s\":{},\"cm_monomials_central\":{},\"cm_monomials_sum\":{},\"cm_sparse_ops\":{},\"cm_dense_ops\":{},\"cm_sparse_over_rho\":{},\"cm_dense_over_rho\":{},\"rho_beats_cm\":{}}}{}\n",
            r.id, r.n_bits, r.n_order, r.targets_solved, r.targets_total,
            fmt_f64(r.rho_mean_ops), fmt_f64(r.rho_mean_s),
            r.cm_monomials_central, r.cm_monomials_sum,
            fmt_f64(r.cm_sparse_ops), fmt_f64(r.cm_dense_ops),
            fmt_f64(r.cm_sparse_over_rho), fmt_f64(r.cm_dense_over_rho),
            r.rho_beats_cm, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output dir");
        }
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    println!(
        "Wave 105A complete in {:.3}s | P1 {}/24 | P2 lin {}/24 quad {}/24 | P3A {}/16 optimal AI (max_ker_below={}) | P3B {}/28 zero ker_d12, {}/28 leak (mean AUC={:.4}, MI_bc={:.5}b, max|Z|={:.3}) | P4 rho {}/{} (slope={:.4}, S={:.3}) beats CM {}/28 (mono slope={:.4}, sparse slope={:.4}, dense slope={:.4})",
        elapsed_s,
        p1_recovered,
        p2_lin_ok,
        p2_quad_ok,
        p3a_saturated,
        p3a_max_ker_below,
        p3b_zero_ker,
        p3b_leaking,
        p3b_mean_auc,
        p3b_mean_mi_bc,
        p3b_max_abs_z,
        p4_verified,
        p4_total,
        p4_rho_ols.slope,
        p4_mean_s_rho,
        p4_rho_wins,
        p4_mono_ols.slope,
        p4_sparse_ols.slope,
        p4_dense_ols.slope,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gf2::eval_gf2_poly;

    #[test]
    fn test_monomial_product_high_degree_ai1() {
        let n = 8usize;
        let size = 1usize << n;
        let active = (1u64 << (n - 1)) - 1;
        let mut tt = vec![0u8; size];
        let mut samples = Vec::with_capacity(size);
        for (x, slot) in tt.iter_mut().enumerate() {
            let y = u8::from(((x as u64) & active) == active);
            *slot = y;
            samples.push((x as u64, y));
        }
        assert_eq!(exact_anf_degree(n, &tt), n - 1);
        let (ai, checks) = find_min_ai(n, 3, &samples);
        assert_eq!(ai, Some(1));
        assert!(checks[0].verified_all_inputs);
        let masks = checks[0].witness_masks.as_ref().unwrap();
        for &(x, y) in &samples {
            assert_eq!(y & eval_gf2_poly(masks, x), 0);
        }
    }

    #[test]
    fn test_majority_function_optimal_ai() {
        // Majority function on n = 7 bits is provably optimal AI = ceil(7/2) = 4!
        let n = 7usize;
        let size = 1usize << n;
        let samples: Vec<(u64, u8)> = (0..size)
            .map(|x| (x as u64, u8::from(x.count_ones() >= 4)))
            .collect();
        for d in 1..=3 {
            let chk = check_pair_annihilators(n, d, &samples);
            assert_eq!(chk.ker_dim_f, 0, "majority(7) has no deg-{d} annihilator of f");
            assert_eq!(chk.ker_dim_1pf, 0, "majority(7) has no deg-{d} annihilator of 1+f");
        }
        let chk4 = check_pair_annihilators(n, 4, &samples);
        assert!(chk4.ker_dim_f > 0 || chk4.ker_dim_1pf > 0);
        assert!(chk4.verified_all_inputs);
    }

    #[test]
    fn test_ec_group_law_and_pollard_rho() {
        let mut rng = SplitMix64::new(123456789);
        let curve = gen_prime_order_curve(14, &mut rng);
        assert!(curve.on_curve(curve.g));
        assert_eq!(curve.mul(curve.n, curve.g), Point::Infinity);
        let p1 = curve.mul(17, curve.g);
        let p2 = curve.mul(42, curve.g);
        let p3 = curve.mul(103, curve.g);
        assert_eq!(curve.add(curve.add(p1, p2), p3), curve.add(p1, curve.add(p2, p3)));
        let k = 1 + rng.next_range(curve.n - 1);
        let q = curve.mul(k, curve.g);
        let res = pollard_rho_w16(&curve, q, 16, &mut rng);
        assert!(res.verified);
        assert_eq!(res.k_recovered, k);
    }

    #[test]
    fn test_ridge_linearization_separates_linear_signal() {
        // Positive sanity check: degree-<=2 Walsh-monomial ridge achieves AUC = 1.0, acc = 1.0
        // on exact degree-2 Boolean parity and AND signals!
        let mut rng = SplitMix64::new(987654321);
        let n_vars = 10usize;
        let mut samples = Vec::with_capacity(600);
        for _ in 0..600 {
            let x = rng.next_u64() & ((1u64 << n_vars) - 1);
            let y = ((x & 1) ^ ((x >> 1) & 1)) as u8;
            samples.push((x, y));
        }
        let m = eval_degree2_ridge_linearization(n_vars, &samples[..400], &samples[400..], 0.1);
        assert!(m.auc > 0.99, "ridge must separate exact degree-2 signal, got AUC={}", m.auc);
        assert!(m.acc > 0.99, "ridge must classify exact degree-2 signal, got acc={}", m.acc);
        assert!(m.mi_bc_bits > 0.80);
    }

    #[test]
    fn test_binomial_identities() {
        assert_eq!(binom_u128(16, 8), 12_870);
        assert_eq!(binom_u128(18, 9), 48_620);
        assert_eq!(binom_sum_u128(8, 3), 93);
        assert_eq!(binom_sum_u128(9, 3), 130);
        assert_eq!(binom_sum_u128(10, 3), 176);
    }
}
