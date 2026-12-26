#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_boolean_ai_ec::{
    algebraic_immunity_on_support, anf_degree, binom_sum_u128, binom_u128, eval_f2_poly,
    f2_incremental_echelon, f2_nullspace_basis, fit_monomial_ridge, generate_even_order_curve,
    generate_prime_order_curve_in_p_range, legendre_symbol, mod_sub, monomials_up_to,
    mutual_info_bc_bits, ols_slope, pollard_rho_w16_neg, roc_auc, score_monomial_ridge,
    verify_mobius_involution, walsh_nonlinearity_full, walsh_nonlinearity_support, Curve, Point,
    SplitMix64,
};

fn parse_seed_streams(json_text: &str) -> HashMap<String, u64> {
    let mut map = HashMap::new();
    for line in json_text.lines() {
        let trimmed = line.trim().trim_end_matches(',');
        if let Some((lhs, rhs)) = trimmed.split_once(':') {
            let key = lhs.trim().trim_matches('"');
            let val_str = rhs.trim();
            if let Ok(v) = val_str.parse::<u64>() {
                map.insert(key.to_string(), v);
            }
        }
    }
    map
}

fn fmt_f64(v: f64) -> String {
    if v.is_nan() || v.is_infinite() {
        "0.0".to_string()
    } else {
        format!("{v:.6}")
    }
}

fn mean_std(vals: &[f64]) -> (f64, f64) {
    let n = vals.len() as f64;
    if n == 0.0 {
        return (0.0, 0.0);
    }
    let m = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|&v| (v - m) * (v - m)).sum::<f64>() / n;
    (m, var.sqrt())
}

// ============================================================================
// Panel 1: Positive Control A (24 planted Boolean functions across n in {8,9,10})
// ============================================================================

struct Panel1Row {
    index: usize,
    family: String,
    n: usize,
    expected_ai: usize,
    measured_ai: usize,
    anf_deg: i32,
    walsh_nl: usize,
    witness_verified: bool,
    mobius_ok: bool,
    parseval_err: i128,
    wall_ms: f64,
}

fn run_panel1(streams: &HashMap<String, u64>) -> Vec<Panel1Row> {
    let mut rng_aff = SplitMix64::new(streams["panel1_planted_affine"]);
    let mut rng_quad = SplitMix64::new(streams["panel1_planted_quad"]);
    let mut rng_high = SplitMix64::new(streams["panel1_planted_high_ai"]);

    let n_sched = [8usize, 8, 8, 9, 9, 9, 10, 10];
    let high_modes = [
        "majority", "random", "majority", "majority", "random", "random", "majority", "random",
    ];
    let mut rows = Vec::with_capacity(24);
    let mut idx = 0usize;

    // 8 Affine functions (AI = 1, NL = 0, deg_ANF = 1)
    for &n in &n_sched {
        let t0 = Instant::now();
        let size = 1usize << n;
        let mask = 1 + (rng_aff.gen_range((size - 1) as u64) as usize);
        let c = (rng_aff.next_u64() & 1) as u8;
        let tt: Vec<u8> = (0..size)
            .map(|x| (((x & mask).count_ones() as u8) ^ c) & 1)
            .collect();
        let xs: Vec<u32> = (0..size as u32).collect();
        let mobius_ok = verify_mobius_involution(&tt, n);
        let deg = anf_degree(&tt, n);
        let (nl, perr) = walsh_nonlinearity_full(&tt, n);
        let ai_res = algebraic_immunity_on_support(&xs, &tt, n, n.div_ceil(2), true);
        let w_ok = ai_res
            .witness
            .as_ref()
            .is_some_and(|w| w.degree == 1 && w.verified_all_inputs);
        rows.push(Panel1Row {
            index: idx,
            family: "affine_ai1".to_string(),
            n,
            expected_ai: 1,
            measured_ai: ai_res.ai,
            anf_deg: deg,
            walsh_nl: nl,
            witness_verified: w_ok,
            mobius_ok,
            parseval_err: perr,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        });
        idx += 1;
    }

    // 8 Quadratic-annihilated high-ANF functions (AI = 2, deg_ANF >= n - 2, NL > 0)
    for &n in &n_sched {
        let t0 = Instant::now();
        let size = 1usize << n;
        let xs: Vec<u32> = (0..size as u32).collect();
        // Random bit permutation for the quadratic annihilator q(x) = (y0&y1)^(y2&y3)^(y4&y5)^(y6&y7)^c
        let mut perm: Vec<usize> = (0..n).collect();
        rng_quad.shuffle(&mut perm);
        let c = (rng_quad.next_u64() & 1) as u8;
        let lin_mask = rng_quad.gen_range(size as u64) as usize;
        let q_tt: Vec<u8> = (0..size)
            .map(|x| {
                let b = |k: usize| ((x >> perm[k]) & 1) as u8;
                let mut v = (b(0) & b(1)) ^ (b(2) & b(3)) ^ (b(4) & b(5)) ^ (b(6) & b(7)) ^ c;
                v ^= ((x & lin_mask).count_ones() & 1) as u8;
                v & 1
            })
            .collect();

        // Build f(x): 0 wherever q(x) == 1; random balanced bits where q(x) == 0.
        // Guaranteed f * q == 0 identically, while deg_ANF(f) is high (>= n - 2) and AI(f) == 2.
        let mut tt = vec![0u8; size];
        loop {
            for x in 0..size {
                if q_tt[x] == 1 {
                    tt[x] = 0;
                } else {
                    tt[x] = (rng_quad.next_u64() & 1) as u8;
                }
            }
            let deg = anf_degree(&tt, n);
            let ai_check = algebraic_immunity_on_support(&xs, &tt, n, 2, false);
            if ai_check.ai == 2 && deg >= (n as i32 - 2) {
                break;
            }
        }
        let mobius_ok = verify_mobius_involution(&tt, n);
        let deg = anf_degree(&tt, n);
        let (nl, perr) = walsh_nonlinearity_full(&tt, n);
        let ai_res = algebraic_immunity_on_support(&xs, &tt, n, n.div_ceil(2), true);
        let w_ok = ai_res
            .witness
            .as_ref()
            .is_some_and(|w| w.degree == 2 && w.verified_all_inputs);
        rows.push(Panel1Row {
            index: idx,
            family: "quadratic_annihilated_ai2".to_string(),
            n,
            expected_ai: 2,
            measured_ai: ai_res.ai,
            anf_deg: deg,
            walsh_nl: nl,
            witness_verified: w_ok,
            mobius_ok,
            parseval_err: perr,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        });
        idx += 1;
    }

    // 8 Majority / balanced random high-AI functions
    for (&n, &mode) in n_sched.iter().zip(high_modes.iter()) {
        let t0 = Instant::now();
        let size = 1usize << n;
        let xs: Vec<u32> = (0..size as u32).collect();
        let tt: Vec<u8> = if mode == "majority" {
            let thresh = n.div_ceil(2) as u32;
            (0..size)
                .map(|x| if x.count_ones() >= thresh { 1 } else { 0 })
                .collect()
        } else {
            // Balanced random Boolean function (exact weight 2^(n-1)).
            let mut v = vec![0u8; size];
            for slot in v.iter_mut().take(size / 2) {
                *slot = 1;
            }
            rng_high.shuffle(&mut v);
            v
        };
        let mobius_ok = verify_mobius_involution(&tt, n);
        let deg = anf_degree(&tt, n);
        let (nl, perr) = walsh_nonlinearity_full(&tt, n);
        let ai_res = algebraic_immunity_on_support(&xs, &tt, n, n.div_ceil(2), true);
        let expected_ai = if mode == "majority" {
            n.div_ceil(2)
        } else {
            // Random balanced functions achieve floor(n/2) or ceil(n/2).
            n / 2
        };
        let w_ok = ai_res
            .witness
            .as_ref()
            .is_some_and(|w| w.degree == ai_res.ai && w.verified_all_inputs);
        rows.push(Panel1Row {
            index: idx,
            family: format!("{mode}_high_ai"),
            n,
            expected_ai,
            measured_ai: ai_res.ai,
            anf_deg: deg,
            walsh_nl: nl,
            witness_verified: w_ok,
            mobius_ok,
            parseval_err: perr,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        });
        idx += 1;
    }

    rows
}

// ============================================================================
// Panel 2: Positive Control B (16 even-order curves, 16,000 Kummer LSB checks)
// ============================================================================

struct Panel2Row {
    bits: usize,
    p: u64,
    order: u64,
    odd_prime_n: u64,
    root_r: u64,
    points_tested: usize,
    exact_hits: usize,
    auc: f64,
    mi_bc_bits: f64,
}

fn run_panel2(streams: &HashMap<String, u64>) -> (Vec<Panel2Row>, f64, f64) {
    let mut rng_c = SplitMix64::new(streams["panel2_even_curves"]);
    let mut rng_p = SplitMix64::new(streams["panel2_even_points"]);
    let bit_sched = [9, 9, 9, 9, 10, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12];
    let mut used = HashSet::new();
    let mut rows = Vec::with_capacity(16);
    let mut all_scores = Vec::with_capacity(16_000);
    let mut all_preds = Vec::with_capacity(16_000);
    let mut all_labels = Vec::with_capacity(16_000);

    for &bits in &bit_sched {
        let ec = generate_even_order_curve(bits, &mut used, &mut rng_c);
        let mut scores = Vec::with_capacity(1000);
        let mut preds = Vec::with_capacity(1000);
        let mut labels = Vec::with_capacity(1000);
        let mut hits = 0usize;

        while labels.len() < 1000 {
            let k = 1 + rng_p.gen_range(ec.curve.order - 1);
            if k == ec.odd_prime_n {
                continue;
            }
            if let Point::Aff(xq, _) = ec.curve.mul(ec.curve.generator, k) {
                let leg = legendre_symbol(mod_sub(xq, ec.root_r, ec.curve.p), ec.curve.p);
                let pred = if leg == -1 { 1u8 } else { 0u8 };
                let label = (k & 1) as u8;
                if pred == label {
                    hits += 1;
                }
                let sc = if pred == 1 { 1.0 } else { -1.0 };
                scores.push(sc);
                preds.push(pred);
                labels.push(label);
                all_scores.push(sc);
                all_preds.push(pred);
                all_labels.push(label);
            }
        }
        let auc = roc_auc(&scores, &labels);
        let mi_bc = mutual_info_bc_bits(&preds, &labels);
        rows.push(Panel2Row {
            bits,
            p: ec.curve.p,
            order: ec.curve.order,
            odd_prime_n: ec.odd_prime_n,
            root_r: ec.root_r,
            points_tested: labels.len(),
            exact_hits: hits,
            auc,
            mi_bc_bits: mi_bc,
        });
    }
    let pooled_auc = roc_auc(&all_scores, &all_labels);
    let pooled_mi = mutual_info_bc_bits(&all_preds, &all_labels);
    (rows, pooled_auc, pooled_mi)
}

// ============================================================================
// Panel 3A: Exhaustive 7b..10b Prime-Order E(F_p) AI, ANF, and Walsh NL
// ============================================================================

struct Panel3ARow {
    bits: usize,
    p: u64,
    order: u64,
    support_x_len: usize,
    support_xy_len: usize,
    ai_lsb_xy: usize,
    ai_lsb_xy_rand_mean: f64,
    ai_lsb_xy_rand_max: usize,
    deg12_ann_lsb_xy: usize,
    ai_msb_x: usize,
    ai_msb_x_rand_mean: f64,
    ai_msb_x_rand_max: usize,
    deg12_ann_msb_x: usize,
    ai_hlsb_x: usize,
    deg_anf_lsb_xy: i32,
    deg_anf_msb_x: i32,
    nl_lsb_xy: f64,
    nl_lsb_xy_rand_mean: f64,
    nl_lsb_xy_z: f64,
    nl_msb_x: f64,
    nl_msb_x_rand_mean: f64,
    nl_msb_x_z: f64,
    parseval_err: i128,
    mobius_ok: bool,
}

fn run_panel3a(streams: &HashMap<String, u64>) -> Vec<Panel3ARow> {
    let mut rng_c = SplitMix64::new(streams["panel3a_small_curves"]);
    let mut rng_n = SplitMix64::new(streams["panel3a_matched_nulls"]);
    let sched = [
        (7usize, 107u64, 127u64, 101u64, 139u64),
        (7, 107, 127, 101, 139),
        (7, 107, 127, 101, 139),
        (7, 107, 127, 101, 139),
        (8, 223, 251, 211, 269),
        (8, 223, 251, 211, 269),
        (8, 223, 251, 211, 269),
        (8, 223, 251, 211, 269),
        (9, 449, 509, 431, 523),
        (9, 449, 509, 431, 523),
        (9, 449, 509, 431, 523),
        (9, 449, 509, 431, 523),
        (10, 907, 1021, 881, 1031),
        (10, 907, 1021, 881, 1031),
        (10, 907, 1021, 881, 1031),
        (10, 907, 1021, 881, 1031),
    ];

    let mut used = HashSet::new();
    let mut rows = Vec::with_capacity(16);

    for &(bits, min_p, max_p, min_n, max_n) in &sched {
        let curve = generate_prime_order_curve_in_p_range(
            min_p, max_p, min_n, max_n, &mut used, &mut rng_c,
        );
        let n_ord = curve.order;
        let half_n = (n_ord - 1) / 2;

        // Enumerate full group [1]G .. [N-1]G
        let mut xs_xy = Vec::with_capacity((n_ord - 1) as usize);
        let mut ys_lsb_xy = Vec::with_capacity((n_ord - 1) as usize);
        let mut x_map_lsb0: HashMap<u32, u8> = HashMap::with_capacity(half_n as usize);
        let mut x_map_msb: HashMap<u32, u8> = HashMap::with_capacity(half_n as usize);

        let mut cur = curve.generator;
        for k in 1..n_ord {
            if let Point::Aff(x, y) = cur {
                let ys = curve.y_sign(y);
                let code_xy = ((x as u32) << 1) | (ys as u32);
                let lsb = (k & 1) as u8;
                xs_xy.push(code_xy);
                ys_lsb_xy.push(lsb);
                if ys == 0 {
                    x_map_lsb0.insert(x as u32, lsb);
                }
                let k_canon = k.min(n_ord - k);
                let msb = if 2 * k_canon >= half_n { 1u8 } else { 0u8 };
                x_map_msb.entry(x as u32).or_insert(msb);
            }
            cur = curve.add(cur, curve.generator);
        }
        assert_eq!(xs_xy.len(), (n_ord - 1) as usize);
        assert_eq!(x_map_msb.len(), half_n as usize);

        let mut xs_x: Vec<u32> = x_map_msb.keys().copied().collect();
        xs_x.sort_unstable();
        let ys_msb_x: Vec<u8> = xs_x.iter().map(|x| x_map_msb[x]).collect();
        let ys_hlsb_x: Vec<u8> = xs_x.iter().map(|x| x_map_lsb0[x]).collect();

        // Zero-padded full truth tables for exact Reed-Muller ANF degree.
        let mut tt_lsb_xy = vec![0u8; 1usize << (bits + 1)];
        for (&z, &v) in xs_xy.iter().zip(ys_lsb_xy.iter()) {
            tt_lsb_xy[z as usize] = v;
        }
        let mut tt_msb_x = vec![0u8; 1usize << bits];
        for (&x, &v) in xs_x.iter().zip(ys_msb_x.iter()) {
            tt_msb_x[x as usize] = v;
        }
        let mobius_ok = verify_mobius_involution(&tt_lsb_xy, bits + 1)
            && verify_mobius_involution(&tt_msb_x, bits);
        let deg_anf_lsb_xy = anf_degree(&tt_lsb_xy, bits + 1);
        let deg_anf_msb_x = anf_degree(&tt_msb_x, bits);

        // Exact support-restricted AI for d = 1..=4
        let ai_lsb_res = algebraic_immunity_on_support(&xs_xy, &ys_lsb_xy, bits + 1, 4, false);
        let ai_msb_res = algebraic_immunity_on_support(&xs_x, &ys_msb_x, bits, 4, false);
        let ai_hlsb_res = algebraic_immunity_on_support(&xs_x, &ys_hlsb_x, bits, 4, false);

        let deg12_ann_lsb_xy = ai_lsb_res
            .deg_annihilator_dims
            .iter()
            .take(2)
            .sum::<usize>();
        let deg12_ann_msb_x = ai_msb_res
            .deg_annihilator_dims
            .iter()
            .take(2)
            .sum::<usize>();

        // Exact support-restricted Walsh nonlinearity & Parseval error
        let (nl_lsb_xy, _, perr1) = walsh_nonlinearity_support(&xs_xy, &ys_lsb_xy, bits + 1);
        let (nl_msb_x, _, perr2) = walsh_nonlinearity_support(&xs_x, &ys_msb_x, bits);

        // 16 matched random Boolean functions on exact same supports S_xy and S_x
        let ones_msb = ys_msb_x.iter().filter(|&&b| b == 1).count();
        let mut rand_ai_lsb = Vec::with_capacity(16);
        let mut rand_nl_lsb = Vec::with_capacity(16);
        let mut rand_ai_msb = Vec::with_capacity(16);
        let mut rand_nl_msb = Vec::with_capacity(16);

        // Map each x in xs_x to its index for generating negation-symmetric random functions on S_xy
        let mut x_to_pos: HashMap<u32, usize> = HashMap::with_capacity(xs_x.len());
        for (i, &x) in xs_x.iter().enumerate() {
            x_to_pos.insert(x, i);
        }

        for _ in 0..16 {
            // Matched balanced random Boolean function on S_x
            let mut r_msb = vec![0u8; xs_x.len()];
            for slot in r_msb.iter_mut().take(ones_msb) {
                *slot = 1;
            }
            rng_n.shuffle(&mut r_msb);
            let r_ai_m = algebraic_immunity_on_support(&xs_x, &r_msb, bits, 4, false);
            let (r_nl_m, _, _) = walsh_nonlinearity_support(&xs_x, &r_msb, bits);
            rand_ai_msb.push(r_ai_m.ai as f64);
            rand_nl_msb.push(r_nl_m);

            // Matched negation-symmetric random Boolean function on S_xy: g(x, y_s) = h(x) ^ y_s
            let mut h_rand = vec![0u8; xs_x.len()];
            for slot in h_rand.iter_mut().take(xs_x.len() / 2) {
                *slot = 1;
            }
            rng_n.shuffle(&mut h_rand);
            let r_lsb_xy: Vec<u8> = xs_xy
                .iter()
                .map(|&z| {
                    let x = z >> 1;
                    let ys = (z & 1) as u8;
                    h_rand[x_to_pos[&x]] ^ ys
                })
                .collect();
            let r_ai_l = algebraic_immunity_on_support(&xs_xy, &r_lsb_xy, bits + 1, 4, false);
            let (r_nl_l, _, _) = walsh_nonlinearity_support(&xs_xy, &r_lsb_xy, bits + 1);
            rand_ai_lsb.push(r_ai_l.ai as f64);
            rand_nl_lsb.push(r_nl_l);
        }

        let (ai_l_mean, _) = mean_std(&rand_ai_lsb);
        let ai_l_max = rand_ai_lsb.iter().map(|&v| v as usize).max().unwrap_or(0);
        let (nl_l_mean, nl_l_std) = mean_std(&rand_nl_lsb);
        let nl_l_z = if nl_l_std > 1e-12 {
            (nl_lsb_xy - nl_l_mean) / nl_l_std
        } else {
            0.0
        };

        let (ai_m_mean, _) = mean_std(&rand_ai_msb);
        let ai_m_max = rand_ai_msb.iter().map(|&v| v as usize).max().unwrap_or(0);
        let (nl_m_mean, nl_m_std) = mean_std(&rand_nl_msb);
        let nl_m_z = if nl_m_std > 1e-12 {
            (nl_msb_x - nl_m_mean) / nl_m_std
        } else {
            0.0
        };

        rows.push(Panel3ARow {
            bits,
            p: curve.p,
            order: n_ord,
            support_x_len: xs_x.len(),
            support_xy_len: xs_xy.len(),
            ai_lsb_xy: ai_lsb_res.ai,
            ai_lsb_xy_rand_mean: ai_l_mean,
            ai_lsb_xy_rand_max: ai_l_max,
            deg12_ann_lsb_xy,
            ai_msb_x: ai_msb_res.ai,
            ai_msb_x_rand_mean: ai_m_mean,
            ai_msb_x_rand_max: ai_m_max,
            deg12_ann_msb_x,
            ai_hlsb_x: ai_hlsb_res.ai,
            deg_anf_lsb_xy,
            deg_anf_msb_x,
            nl_lsb_xy,
            nl_lsb_xy_rand_mean: nl_l_mean,
            nl_lsb_xy_z: nl_l_z,
            nl_msb_x,
            nl_msb_x_rand_mean: nl_m_mean,
            nl_msb_x_z: nl_m_z,
            parseval_err: perr1 + perr2,
            mobius_ok,
        });
    }
    rows
}

// ============================================================================
// Panel 3B & Panel 4: 28 Cold Prime-Order Curves (12b..18b)
// ============================================================================

struct Panel3BRow {
    bits: usize,
    p: u64,
    order: u64,
    deg2_monos: usize,
    deg2_lsb_gen_ann: bool,
    deg2_msb_gen_ann: bool,
    deg3_top8_lsb_gen_ann: bool,
    deg3_top8_msb_gen_ann: bool,
    deg2_lsb_auc: f64,
    deg2_msb_auc: f64,
    deg3_lsb_auc: f64,
    deg3_msb_auc: f64,
    ctrl_ai2_gen_ann: bool,
    ctrl_ai2_test_acc: f64,
    ctrl_ai2_auc: f64,
    ctrl_ai2_mi_bc: f64,
    ctrl_ai2_wall_ms: f64,
    cold_deg2_probe_ms: f64,
}

struct Panel3BSummary {
    rows: Vec<Panel3BRow>,
    curves: Vec<(usize, Curve)>,
    total_held_out: usize,
    cold_gen_ann_count: usize,
    pooled_deg2_lsb_auc: f64,
    pooled_deg2_lsb_mi_bc: f64,
    pooled_deg2_msb_auc: f64,
    pooled_deg2_msb_mi_bc: f64,
    pooled_deg3_lsb_auc: f64,
    pooled_deg3_lsb_mi_bc: f64,
    pooled_deg3_msb_auc: f64,
    pooled_deg3_msb_mi_bc: f64,
    ctrl_ai2_gen_count: usize,
    ctrl_ai2_pooled_auc: f64,
    ctrl_ai2_pooled_mi_bc: f64,
    ctrl_ai2_exact_hits: usize,
}

fn check_annihilator_generalizes(
    train_xs: &[u32],
    train_ys: &[u8],
    test_xs: &[u32],
    test_ys: &[u8],
    monos: &[u32],
) -> bool {
    let t1: Vec<u32> = train_xs
        .iter()
        .zip(train_ys.iter())
        .filter(|(_, &y)| y == 1)
        .map(|(&x, _)| x)
        .collect();
    let t0: Vec<u32> = train_xs
        .iter()
        .zip(train_ys.iter())
        .filter(|(_, &y)| y == 0)
        .map(|(&x, _)| x)
        .collect();

    // Quotient out the domain vanishing ideal I(S) on training points.
    let (rank_s, _) = f2_incremental_echelon(train_xs, monos);

    // A genuine generalizing annihilator must:
    // (1) vanish on ALL training points in its target class AND ALL held-out test points in that class,
    // (2) fire nontrivially (>= 10 held-out points in the opposite class, avoiding 1-point range-boundary coincidences).
    let (r1, piv1) = f2_incremental_echelon(&t1, monos);
    if r1 < rank_s {
        let basis = f2_nullspace_basis(monos.len(), piv1, 32);
        for c in basis {
            let opp_fires = test_xs
                .iter()
                .zip(test_ys.iter())
                .filter(|(&x, &y)| y == 0 && eval_f2_poly(x, monos, &c) == 1)
                .count();
            let zero_on_ones = test_xs
                .iter()
                .zip(test_ys.iter())
                .all(|(&x, &y)| y == 0 || eval_f2_poly(x, monos, &c) == 0);
            if opp_fires >= 10 && zero_on_ones {
                return true;
            }
        }
    }

    let (r0, piv0) = f2_incremental_echelon(&t0, monos);
    if r0 < rank_s {
        let basis = f2_nullspace_basis(monos.len(), piv0, 32);
        for c in basis {
            let opp_fires = test_xs
                .iter()
                .zip(test_ys.iter())
                .filter(|(&x, &y)| y == 1 && eval_f2_poly(x, monos, &c) == 1)
                .count();
            let zero_on_zeros = test_xs
                .iter()
                .zip(test_ys.iter())
                .all(|(&x, &y)| y == 1 || eval_f2_poly(x, monos, &c) == 0);
            if opp_fires >= 10 && zero_on_zeros {
                return true;
            }
        }
    }
    false
}

fn run_panel3b(streams: &HashMap<String, u64>) -> Panel3BSummary {
    let mut rng_c = SplitMix64::new(streams["panel3b_cold_curves"]);
    let mut rng_s = SplitMix64::new(streams["panel3b_train_test_splits"]);
    let mut rng_ctrl = SplitMix64::new(streams["panel3b_planted_ai2"]);

    let bit_sched = [
        12usize, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17,
        17, 17, 17, 18, 18, 18, 18,
    ];
    let mut used = HashSet::new();
    let mut curves = Vec::with_capacity(28);
    let mut rows = Vec::with_capacity(28);

    let monos_d3_top8 = monomials_up_to(8, 3);

    let mut pool_d2_lsb_s = Vec::with_capacity(14_000);
    let mut pool_d2_lsb_p = Vec::with_capacity(14_000);
    let mut pool_d2_lsb_y = Vec::with_capacity(14_000);

    let mut pool_d2_msb_s = Vec::with_capacity(14_000);
    let mut pool_d2_msb_p = Vec::with_capacity(14_000);
    let mut pool_d2_msb_y = Vec::with_capacity(14_000);

    let mut pool_d3_lsb_s = Vec::with_capacity(14_000);
    let mut pool_d3_lsb_p = Vec::with_capacity(14_000);
    let mut pool_d3_lsb_y = Vec::with_capacity(14_000);

    let mut pool_d3_msb_s = Vec::with_capacity(14_000);
    let mut pool_d3_msb_p = Vec::with_capacity(14_000);
    let mut pool_d3_msb_y = Vec::with_capacity(14_000);

    let mut pool_ctrl_s = Vec::with_capacity(14_000);
    let mut pool_ctrl_p = Vec::with_capacity(14_000);
    let mut pool_ctrl_y = Vec::with_capacity(14_000);
    let mut ctrl_hits_total = 0usize;
    let mut ctrl_gen_count = 0usize;
    let mut cold_gen_count = 0usize;

    for &bits in &bit_sched {
        // Use upper-quarter b-bit primes so all quadratic bit products fire densely on [0, p-1].
        let min_p = (7u64 << (bits - 3)) | 1;
        let max_p = (1u64 << bits) - 1;
        let min_n = (min_p).saturating_sub(2 * ((max_p as f64).sqrt() as u64 + 2));
        let max_n = max_p + 2 * ((max_p as f64).sqrt() as u64 + 2);
        let curve = generate_prime_order_curve_in_p_range(
            min_p, max_p, min_n, max_n, &mut used, &mut rng_c,
        );
        curves.push((bits, curve));
        let n_ord = curve.order;
        let half_n = (n_ord - 1) / 2;

        // Draw 1,000 points with STRICTLY DISJOINT x-coordinates (500 train, 500 cold test)
        // so zero conjugate pairs {P, -P} leak across the train/test boundary!
        let mut seen_x = HashSet::with_capacity(1024);
        let mut samples: Vec<(u64, u64, u64)> = Vec::with_capacity(1000);
        while samples.len() < 1000 {
            let k = 1 + rng_s.gen_range(n_ord - 1);
            if let Point::Aff(x, y) = curve.mul(curve.generator, k) {
                if seen_x.insert(x) {
                    samples.push((k, x, y));
                }
            }
        }

        let mut tr_xy = Vec::with_capacity(500);
        let mut tr_x = Vec::with_capacity(500);
        let mut tr_top8_xy = Vec::with_capacity(500);
        let mut tr_top8_x = Vec::with_capacity(500);
        let mut tr_lsb = Vec::with_capacity(500);
        let mut tr_msb = Vec::with_capacity(500);

        let mut te_xy = Vec::with_capacity(500);
        let mut te_x = Vec::with_capacity(500);
        let mut te_top8_xy = Vec::with_capacity(500);
        let mut te_top8_x = Vec::with_capacity(500);
        let mut te_lsb = Vec::with_capacity(500);
        let mut te_msb = Vec::with_capacity(500);

        for (i, &(k, x, y)) in samples.iter().enumerate() {
            let ys = curve.y_sign(y);
            let z_xy = ((x as u32) << 1) | (ys as u32);
            let z_x = x as u32;
            let shift7 = bits.saturating_sub(7);
            let shift8 = bits.saturating_sub(8);
            let t8_xy = (((x >> shift7) as u32 & 0x7f) << 1) | (ys as u32);
            let t8_x = (x >> shift8) as u32 & 0xff;
            let lsb = (k & 1) as u8;
            let k_canon = k.min(n_ord - k);
            let msb = if 2 * k_canon >= half_n { 1u8 } else { 0u8 };
            if i < 500 {
                tr_xy.push(z_xy);
                tr_x.push(z_x);
                tr_top8_xy.push(t8_xy);
                tr_top8_x.push(t8_x);
                tr_lsb.push(lsb);
                tr_msb.push(msb);
            } else {
                te_xy.push(z_xy);
                te_x.push(z_x);
                te_top8_xy.push(t8_xy);
                te_top8_x.push(t8_x);
                te_lsb.push(lsb);
                te_msb.push(msb);
            }
        }

        let m_xy = bits + 1;
        let monos_d2_xy = monomials_up_to(m_xy, 2);
        let monos_d2_x = monomials_up_to(bits, 2);

        let t_cold0 = Instant::now();
        let d2_lsb_gen =
            check_annihilator_generalizes(&tr_xy, &tr_lsb, &te_xy, &te_lsb, &monos_d2_xy);
        let d2_msb_gen = check_annihilator_generalizes(&tr_x, &tr_msb, &te_x, &te_msb, &monos_d2_x);
        let cold_deg2_probe_ms = t_cold0.elapsed().as_secs_f64() * 1000.0;

        let d3_lsb_gen = check_annihilator_generalizes(
            &tr_top8_xy,
            &tr_lsb,
            &te_top8_xy,
            &te_lsb,
            &monos_d3_top8,
        );
        let d3_msb_gen = check_annihilator_generalizes(
            &tr_top8_x,
            &tr_msb,
            &te_top8_x,
            &te_msb,
            &monos_d3_top8,
        );
        if d2_lsb_gen || d2_msb_gen || d3_lsb_gen || d3_msb_gen {
            cold_gen_count += 1;
        }

        // L2-regularized bounded-degree monomial classifiers on held-out cold targets
        let w_d2_lsb = fit_monomial_ridge(&tr_xy, &tr_lsb, &monos_d2_xy, 4.0);
        let s_d2_lsb: Vec<f64> = te_xy
            .iter()
            .map(|&z| score_monomial_ridge(z, &monos_d2_xy, &w_d2_lsb))
            .collect();
        let p_d2_lsb: Vec<u8> = s_d2_lsb.iter().map(|&s| u8::from(s >= 0.0)).collect();
        let d2_lsb_auc = roc_auc(&s_d2_lsb, &te_lsb);
        pool_d2_lsb_s.extend_from_slice(&s_d2_lsb);
        pool_d2_lsb_p.extend_from_slice(&p_d2_lsb);
        pool_d2_lsb_y.extend_from_slice(&te_lsb);

        let w_d2_msb = fit_monomial_ridge(&tr_x, &tr_msb, &monos_d2_x, 4.0);
        let s_d2_msb: Vec<f64> = te_x
            .iter()
            .map(|&z| score_monomial_ridge(z, &monos_d2_x, &w_d2_msb))
            .collect();
        let p_d2_msb: Vec<u8> = s_d2_msb.iter().map(|&s| u8::from(s >= 0.0)).collect();
        let d2_msb_auc = roc_auc(&s_d2_msb, &te_msb);
        pool_d2_msb_s.extend_from_slice(&s_d2_msb);
        pool_d2_msb_p.extend_from_slice(&p_d2_msb);
        pool_d2_msb_y.extend_from_slice(&te_msb);

        let w_d3_lsb = fit_monomial_ridge(&tr_top8_xy, &tr_lsb, &monos_d3_top8, 4.0);
        let s_d3_lsb: Vec<f64> = te_top8_xy
            .iter()
            .map(|&z| score_monomial_ridge(z, &monos_d3_top8, &w_d3_lsb))
            .collect();
        let p_d3_lsb: Vec<u8> = s_d3_lsb.iter().map(|&s| u8::from(s >= 0.0)).collect();
        let d3_lsb_auc = roc_auc(&s_d3_lsb, &te_lsb);
        pool_d3_lsb_s.extend_from_slice(&s_d3_lsb);
        pool_d3_lsb_p.extend_from_slice(&p_d3_lsb);
        pool_d3_lsb_y.extend_from_slice(&te_lsb);

        let w_d3_msb = fit_monomial_ridge(&tr_top8_x, &tr_msb, &monos_d3_top8, 4.0);
        let s_d3_msb: Vec<f64> = te_top8_x
            .iter()
            .map(|&z| score_monomial_ridge(z, &monos_d3_top8, &w_d3_msb))
            .collect();
        let p_d3_msb: Vec<u8> = s_d3_msb.iter().map(|&s| u8::from(s >= 0.0)).collect();
        let d3_msb_auc = roc_auc(&s_d3_msb, &te_msb);
        pool_d3_msb_s.extend_from_slice(&s_d3_msb);
        pool_d3_msb_p.extend_from_slice(&p_d3_msb);
        pool_d3_msb_y.extend_from_slice(&te_msb);

        // Matched planted AI=2 control on exact same train/test curve points (z in F_2^{bits+1})
        let t_ctrl0 = Instant::now();
        let mut perm: Vec<usize> = (0..m_xy).collect();
        rng_ctrl.shuffle(&mut perm);
        let c_bit = (rng_ctrl.next_u64() & 1) as u8;
        let eval_ctrl = |z: u32| -> u8 {
            let b = |idx: usize| ((z >> perm[idx]) & 1) as u8;
            ((b(0) & b(1)) ^ (b(2) & b(3)) ^ (b(4) & b(5)) ^ c_bit) & 1
        };
        let tr_ctrl: Vec<u8> = tr_xy.iter().map(|&z| eval_ctrl(z)).collect();
        let te_ctrl: Vec<u8> = te_xy.iter().map(|&z| eval_ctrl(z)).collect();

        // Recover exact degree-2 annihilator of (1 + f_ctrl), i.e., g == f_ctrl!
        let t0_ctrl: Vec<u32> = tr_xy
            .iter()
            .zip(tr_ctrl.iter())
            .filter(|(_, &y)| y == 0)
            .map(|(&z, _)| z)
            .collect();
        let (r0_c, piv0_c) = f2_incremental_echelon(&t0_ctrl, &monos_d2_xy);
        let mut recovered_c: Option<Vec<u8>> = None;
        if r0_c < monos_d2_xy.len() {
            let basis = f2_nullspace_basis(monos_d2_xy.len(), piv0_c, 8);
            for cand in basis {
                let ok_ones = tr_xy
                    .iter()
                    .zip(tr_ctrl.iter())
                    .all(|(&z, &y)| y == 0 || eval_f2_poly(z, &monos_d2_xy, &cand) == 1);
                if ok_ones {
                    recovered_c = Some(cand);
                    break;
                }
            }
        }
        let ctrl_wall_ms = t_ctrl0.elapsed().as_secs_f64() * 1000.0;

        let mut c_preds = Vec::with_capacity(500);
        let mut c_scores = Vec::with_capacity(500);
        let mut c_hits = 0usize;
        let ctrl_gen = if let Some(ref coeffs) = recovered_c {
            for (&z, &y) in te_xy.iter().zip(te_ctrl.iter()) {
                let p = eval_f2_poly(z, &monos_d2_xy, coeffs);
                if p == y {
                    c_hits += 1;
                }
                c_preds.push(p);
                c_scores.push(if p == 1 { 1.0 } else { -1.0 });
            }
            c_hits == te_ctrl.len()
        } else {
            for _ in 0..te_ctrl.len() {
                c_preds.push(0);
                c_scores.push(0.0);
            }
            false
        };
        if ctrl_gen {
            ctrl_gen_count += 1;
        }
        ctrl_hits_total += c_hits;
        let c_auc = roc_auc(&c_scores, &te_ctrl);
        let c_mi = mutual_info_bc_bits(&c_preds, &te_ctrl);
        pool_ctrl_s.extend_from_slice(&c_scores);
        pool_ctrl_p.extend_from_slice(&c_preds);
        pool_ctrl_y.extend_from_slice(&te_ctrl);

        rows.push(Panel3BRow {
            bits,
            p: curve.p,
            order: n_ord,
            deg2_monos: monos_d2_xy.len(),
            deg2_lsb_gen_ann: d2_lsb_gen,
            deg2_msb_gen_ann: d2_msb_gen,
            deg3_top8_lsb_gen_ann: d3_lsb_gen,
            deg3_top8_msb_gen_ann: d3_msb_gen,
            deg2_lsb_auc: d2_lsb_auc,
            deg2_msb_auc: d2_msb_auc,
            deg3_lsb_auc: d3_lsb_auc,
            deg3_msb_auc: d3_msb_auc,
            ctrl_ai2_gen_ann: ctrl_gen,
            ctrl_ai2_test_acc: c_hits as f64 / te_ctrl.len() as f64,
            ctrl_ai2_auc: c_auc,
            ctrl_ai2_mi_bc: c_mi,
            ctrl_ai2_wall_ms: ctrl_wall_ms,
            cold_deg2_probe_ms,
        });
    }

    Panel3BSummary {
        rows,
        curves,
        total_held_out: pool_d2_lsb_y.len(),
        cold_gen_ann_count: cold_gen_count,
        pooled_deg2_lsb_auc: roc_auc(&pool_d2_lsb_s, &pool_d2_lsb_y),
        pooled_deg2_lsb_mi_bc: mutual_info_bc_bits(&pool_d2_lsb_p, &pool_d2_lsb_y),
        pooled_deg2_msb_auc: roc_auc(&pool_d2_msb_s, &pool_d2_msb_y),
        pooled_deg2_msb_mi_bc: mutual_info_bc_bits(&pool_d2_msb_p, &pool_d2_msb_y),
        pooled_deg3_lsb_auc: roc_auc(&pool_d3_lsb_s, &pool_d3_lsb_y),
        pooled_deg3_lsb_mi_bc: mutual_info_bc_bits(&pool_d3_lsb_p, &pool_d3_lsb_y),
        pooled_deg3_msb_auc: roc_auc(&pool_d3_msb_s, &pool_d3_msb_y),
        pooled_deg3_msb_mi_bc: mutual_info_bc_bits(&pool_d3_msb_p, &pool_d3_msb_y),
        ctrl_ai2_gen_count: ctrl_gen_count,
        ctrl_ai2_pooled_auc: roc_auc(&pool_ctrl_s, &pool_ctrl_y),
        ctrl_ai2_pooled_mi_bc: mutual_info_bc_bits(&pool_ctrl_p, &pool_ctrl_y),
        ctrl_ai2_exact_hits: ctrl_hits_total,
    }
}

// ============================================================================
// Panel 4: End-to-End Live Benchmarks (W=16 Pollard Rho vs Courtois-Meier Floor)
// ============================================================================

struct Panel4BitRow {
    bits: usize,
    mean_order: f64,
    rho_solves: usize,
    rho_verified: usize,
    rho_mean_ops: f64,
    rho_mean_s: f64,
    rho_restarts: u64,
    rho_ram_bytes: usize,
    cm_central_binom: u128,
    cm_binom_sum_half: u128,
    cm_la_quad_central: f64,
    cm_la_quad_full: f64,
    cm_la_over_rho_ratio: f64,
    cold_deg2_recoveries: usize,
}

struct Panel4Summary {
    by_bits: Vec<Panel4BitRow>,
    total_rho_targets: usize,
    total_rho_verified: usize,
    total_rho_restarts: u64,
    rho_ram_bytes: usize,
    ols_slope_rho: f64,
    ols_slope_cm_la_central: f64,
    ols_slope_cm_la_full: f64,
    curves_rho_beats_cm_la: usize,
    secp256k1_log2_cm_la_central: f64,
    secp256k1_log2_rho: f64,
    secp256k1_log2_gap: f64,
}

fn log2_choose_central(n: usize) -> f64 {
    // Exact log2(C(n, n/2)) via log-gamma / sum_i log2((n - i) / (i + 1))
    let k = n / 2;
    let mut acc = 0.0f64;
    for i in 0..k {
        acc += ((n - i) as f64 / (i + 1) as f64).log2();
    }
    acc
}

fn run_panel4(curves: &[(usize, Curve)], streams: &HashMap<String, u64>) -> Panel4Summary {
    let mut rng = SplitMix64::new(streams["panel4_pollard_rho"]);
    let mut log_ns = Vec::with_capacity(28);
    let mut log_rho_ops = Vec::with_capacity(28);
    let mut log_cm_central = Vec::with_capacity(28);
    let mut log_cm_full = Vec::with_capacity(28);

    let mut total_targets = 0usize;
    let mut total_verified = 0usize;
    let mut total_restarts = 0u64;
    let mut ram_bytes = 0usize;
    let mut rho_beats_count = 0usize;

    type BitGroupEntry = (u64, f64, f64, u64, usize, usize);
    let mut bit_groups: HashMap<usize, Vec<BitGroupEntry>> = HashMap::new();

    for &(bits, curve) in curves {
        let mut c_ops_sum = 0.0f64;
        let mut c_s_sum = 0.0f64;
        let mut c_restarts = 0u64;
        let mut c_ver = 0usize;
        for _ in 0..4 {
            let k_true = 1 + rng.gen_range(curve.order - 1);
            let q = curve.mul(curve.generator, k_true);
            let seed = rng.next_u64();
            let res = pollard_rho_w16_neg(&curve, q, seed);
            total_targets += 1;
            if res.verified && res.recovered_k == k_true {
                total_verified += 1;
                c_ver += 1;
            }
            total_restarts += res.restarts;
            c_restarts += res.restarts;
            ram_bytes = res.ram_bytes;
            c_ops_sum += res.group_ops as f64;
            c_s_sum += (res.group_ops as f64) / (curve.order as f64).sqrt();
        }
        let mean_ops = c_ops_sum / 4.0;
        let mean_s = c_s_sum / 4.0;
        let cb = binom_u128(bits, bits / 2);
        let bs = binom_sum_u128(bits, bits / 2);
        let cm_quad_c = (cb as f64) * (cb as f64);
        let cm_quad_f = (bs as f64) * (bs as f64);

        if mean_ops < cm_quad_c {
            rho_beats_count += 1;
        }
        log_ns.push((curve.order as f64).log2());
        log_rho_ops.push(mean_ops.log2());
        log_cm_central.push(cm_quad_c.log2());
        log_cm_full.push(cm_quad_f.log2());

        bit_groups
            .entry(bits)
            .or_default()
            .push((curve.order, mean_ops, mean_s, c_restarts, c_ver, 4));
    }

    let mut by_bits = Vec::new();
    for bits in 12..=18 {
        if let Some(entries) = bit_groups.get(&bits) {
            let m = entries.len() as f64;
            let mean_ord = entries.iter().map(|e| e.0 as f64).sum::<f64>() / m;
            let mean_ops = entries.iter().map(|e| e.1).sum::<f64>() / m;
            let mean_s = entries.iter().map(|e| e.2).sum::<f64>() / m;
            let restarts = entries.iter().map(|e| e.3).sum::<u64>();
            let ver = entries.iter().map(|e| e.4).sum::<usize>();
            let tot = entries.iter().map(|e| e.5).sum::<usize>();
            let cb = binom_u128(bits, bits / 2);
            let bs = binom_sum_u128(bits, bits / 2);
            let cm_quad_c = (cb as f64) * (cb as f64);
            let cm_quad_f = (bs as f64) * (bs as f64);
            by_bits.push(Panel4BitRow {
                bits,
                mean_order: mean_ord,
                rho_solves: tot,
                rho_verified: ver,
                rho_mean_ops: mean_ops,
                rho_mean_s: mean_s,
                rho_restarts: restarts,
                rho_ram_bytes: ram_bytes,
                cm_central_binom: cb,
                cm_binom_sum_half: bs,
                cm_la_quad_central: cm_quad_c,
                cm_la_quad_full: cm_quad_f,
                cm_la_over_rho_ratio: cm_quad_c / mean_ops,
                cold_deg2_recoveries: 0,
            });
        }
    }

    let secp_log2_cb = log2_choose_central(256);
    let secp_log2_cm_la = 2.0 * secp_log2_cb;
    let secp_log2_rho = 128.0;

    Panel4Summary {
        by_bits,
        total_rho_targets: total_targets,
        total_rho_verified: total_verified,
        total_rho_restarts: total_restarts,
        rho_ram_bytes: ram_bytes,
        ols_slope_rho: ols_slope(&log_ns, &log_rho_ops),
        ols_slope_cm_la_central: ols_slope(&log_ns, &log_cm_central),
        ols_slope_cm_la_full: ols_slope(&log_ns, &log_cm_full),
        curves_rho_beats_cm_la: rho_beats_count,
        secp256k1_log2_cm_la_central: secp_log2_cm_la,
        secp256k1_log2_rho: secp_log2_rho,
        secp256k1_log2_gap: secp_log2_cm_la - secp_log2_rho,
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            _ => i += 1,
        }
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_boolean_ai_ec --seeds SEEDS.json --out results.json");
        std::process::exit(2);
    }

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let streams = parse_seed_streams(&seeds_text);

    // Run Panels 1, 2, 3A, 3B, 4
    let p1 = run_panel1(&streams);
    let (p2, p2_auc, p2_mi) = run_panel2(&streams);
    let p3a = run_panel3a(&streams);
    let p3b = run_panel3b(&streams);
    let p4 = run_panel4(&p3b.curves, &streams);
    let wall_s = t_total.elapsed().as_secs_f64();

    // Panel 1 aggregate assertions & summary
    let p1_exact_ai = p1
        .iter()
        .filter(|r| {
            if r.family == "affine_ai1" {
                r.measured_ai == 1 && r.walsh_nl == 0 && r.anf_deg == 1
            } else if r.family == "quadratic_annihilated_ai2" {
                r.measured_ai == 2 && r.anf_deg >= (r.n as i32 - 2) && r.walsh_nl > 0
            } else if r.family == "majority_high_ai" {
                r.measured_ai == r.n.div_ceil(2)
            } else {
                r.measured_ai >= r.n / 2 && r.measured_ai <= r.n.div_ceil(2)
            }
        })
        .count();
    let p1_witness_ok = p1.iter().filter(|r| r.witness_verified).count();
    let p1_mobius_ok = p1.iter().filter(|r| r.mobius_ok).count();
    let p1_parseval_err: i128 = p1.iter().map(|r| r.parseval_err).sum();
    let p1_mean_ms = p1.iter().map(|r| r.wall_ms).sum::<f64>() / p1.len() as f64;

    // Panel 2 summary
    let p2_points: usize = p2.iter().map(|r| r.points_tested).sum();
    let p2_hits: usize = p2.iter().map(|r| r.exact_hits).sum();
    let p2_exact_curves = p2
        .iter()
        .filter(|r| r.exact_hits == r.points_tested)
        .count();

    // Panel 3A summary: curve saturates maximal AI when both f_LSB and f_MSB match or exceed
    // the rounded mean (mode) of 16 matched random Boolean functions on the exact same support S,
    // with 0 degree-1/2 annihilators on all n >= 8.
    let p3a_sat_count = p3a
        .iter()
        .filter(|r| {
            r.ai_lsb_xy >= r.ai_lsb_xy_rand_mean.round() as usize
                && r.ai_msb_x >= r.ai_msb_x_rand_mean.round() as usize
                && r.deg12_ann_lsb_xy == 0
                && (r.bits < 8 || r.deg12_ann_msb_x == 0)
        })
        .count();
    let p3a_deg_anf_max_count = p3a
        .iter()
        .filter(|r| r.deg_anf_lsb_xy >= r.bits as i32 && r.deg_anf_msb_x >= (r.bits as i32 - 1))
        .count();
    let p3a_deg12_n_ge_8: usize = p3a
        .iter()
        .filter(|r| r.bits >= 8)
        .map(|r| r.deg12_ann_lsb_xy + r.deg12_ann_msb_x)
        .sum();
    let p3a_mean_abs_z_lsb =
        p3a.iter().map(|r| r.nl_lsb_xy_z.abs()).sum::<f64>() / p3a.len() as f64;
    let p3a_mean_abs_z_msb = p3a.iter().map(|r| r.nl_msb_x_z.abs()).sum::<f64>() / p3a.len() as f64;
    let p3a_parseval_err: i128 = p3a.iter().map(|r| r.parseval_err).sum();
    let p3a_mobius_ok = p3a.iter().filter(|r| r.mobius_ok).count();

    // Serialize JSON cleanly
    let mut out = String::with_capacity(32768);
    out.push_str("{\n");
    out.push_str(
        "  \"study_id\": \"PRIME-BOOLEAN-ALGEBRAIC-IMMUNITY-ANNIHILATOR-EC-WALL-20261225\",\n",
    );
    out.push_str("  \"experiment_id\": \"EXP-PAIB-001\",\n");
    out.push_str(&format!("  \"wall_s\": {},\n", fmt_f64(wall_s)));

    // panel1_summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_functions\": {},\n", p1.len()));
    out.push_str(&format!("    \"exact_ai_detected\": {},\n", p1_exact_ai));
    out.push_str(&format!(
        "    \"witnesses_verified_all_inputs\": {},\n",
        p1_witness_ok
    ));
    out.push_str(&format!("    \"mobius_involution_ok\": {},\n", p1_mobius_ok));
    out.push_str(&format!("    \"total_parseval_err\": {},\n", p1_parseval_err));
    out.push_str(&format!("    \"mean_wall_ms\": {}\n", fmt_f64(p1_mean_ms)));
    out.push_str("  },\n");

    // panel1_rows
    out.push_str("  \"panel1_rows\": [\n");
    for (i, r) in p1.iter().enumerate() {
        let comma = if i + 1 < p1.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"index\": {}, \"family\": \"{}\", \"n\": {}, \"expected_ai\": {}, \"measured_ai\": {}, \"anf_deg\": {}, \"walsh_nl\": {}, \"witness_verified\": {}, \"mobius_ok\": {}, \"parseval_err\": {}, \"wall_ms\": {}}}{}\n",
            r.index, r.family, r.n, r.expected_ai, r.measured_ai, r.anf_deg, r.walsh_nl, r.witness_verified, r.mobius_ok, r.parseval_err, fmt_f64(r.wall_ms), comma
        ));
    }
    out.push_str("  ],\n");

    // panel2_summary
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p2.len()));
    out.push_str(&format!("    \"exact_curves\": {},\n", p2_exact_curves));
    out.push_str(&format!("    \"total_points\": {},\n", p2_points));
    out.push_str(&format!("    \"exact_lsb_hits\": {},\n", p2_hits));
    out.push_str(&format!(
        "    \"accuracy\": {},\n",
        fmt_f64(p2_hits as f64 / p2_points as f64)
    ));
    out.push_str(&format!("    \"pooled_auc\": {},\n", fmt_f64(p2_auc)));
    out.push_str(&format!("    \"pooled_mi_bc_bits\": {}\n", fmt_f64(p2_mi)));
    out.push_str("  },\n");

    // panel2_rows
    out.push_str("  \"panel2_rows\": [\n");
    for (i, r) in p2.iter().enumerate() {
        let comma = if i + 1 < p2.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"odd_prime_n\": {}, \"root_r\": {}, \"points_tested\": {}, \"exact_hits\": {}, \"auc\": {}, \"mi_bc_bits\": {}}}{}\n",
            r.bits, r.p, r.order, r.odd_prime_n, r.root_r, r.points_tested, r.exact_hits, fmt_f64(r.auc), fmt_f64(r.mi_bc_bits), comma
        ));
    }
    out.push_str("  ],\n");

    // panel3a_summary
    out.push_str("  \"panel3a_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p3a.len()));
    out.push_str(&format!(
        "    \"saturated_max_ai_curves\": {},\n",
        p3a_sat_count
    ));
    out.push_str(&format!(
        "    \"max_anf_deg_curves\": {},\n",
        p3a_deg_anf_max_count
    ));
    out.push_str(&format!(
        "    \"deg12_annihilators_n_ge_8\": {},\n",
        p3a_deg12_n_ge_8
    ));
    out.push_str(&format!(
        "    \"mean_abs_z_nl_lsb\": {},\n",
        fmt_f64(p3a_mean_abs_z_lsb)
    ));
    out.push_str(&format!(
        "    \"mean_abs_z_nl_msb\": {},\n",
        fmt_f64(p3a_mean_abs_z_msb)
    ));
    out.push_str(&format!("    \"mobius_involution_ok\": {},\n", p3a_mobius_ok));
    out.push_str(&format!("    \"total_parseval_err\": {}\n", p3a_parseval_err));
    out.push_str("  },\n");

    // panel3a_rows
    out.push_str("  \"panel3a_rows\": [\n");
    for (i, r) in p3a.iter().enumerate() {
        let comma = if i + 1 < p3a.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"support_x\": {}, \"support_xy\": {}, \"ai_lsb_xy\": {}, \"ai_lsb_xy_rand_mean\": {}, \"ai_lsb_xy_rand_max\": {}, \"deg12_ann_lsb_xy\": {}, \"ai_msb_x\": {}, \"ai_msb_x_rand_mean\": {}, \"ai_msb_x_rand_max\": {}, \"deg12_ann_msb_x\": {}, \"ai_hlsb_x\": {}, \"deg_anf_lsb_xy\": {}, \"deg_anf_msb_x\": {}, \"nl_lsb_xy\": {}, \"nl_lsb_xy_rand_mean\": {}, \"nl_lsb_xy_z\": {}, \"nl_msb_x\": {}, \"nl_msb_x_rand_mean\": {}, \"nl_msb_x_z\": {}}}{}\n",
            r.bits, r.p, r.order, r.support_x_len, r.support_xy_len, r.ai_lsb_xy, fmt_f64(r.ai_lsb_xy_rand_mean), r.ai_lsb_xy_rand_max, r.deg12_ann_lsb_xy, r.ai_msb_x, fmt_f64(r.ai_msb_x_rand_mean), r.ai_msb_x_rand_max, r.deg12_ann_msb_x, r.ai_hlsb_x, r.deg_anf_lsb_xy, r.deg_anf_msb_x, fmt_f64(r.nl_lsb_xy), fmt_f64(r.nl_lsb_xy_rand_mean), fmt_f64(r.nl_lsb_xy_z), fmt_f64(r.nl_msb_x), fmt_f64(r.nl_msb_x_rand_mean), fmt_f64(r.nl_msb_x_z), comma
        ));
    }
    out.push_str("  ],\n");

    // panel3b_summary
    out.push_str("  \"panel3b_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p3b.rows.len()));
    out.push_str(&format!(
        "    \"total_held_out_targets\": {},\n",
        p3b.total_held_out
    ));
    out.push_str(&format!(
        "    \"cold_generalizing_annihilators\": {},\n",
        p3b.cold_gen_ann_count
    ));
    out.push_str(&format!(
        "    \"pooled_deg2_lsb_auc\": {},\n",
        fmt_f64(p3b.pooled_deg2_lsb_auc)
    ));
    out.push_str(&format!(
        "    \"pooled_deg2_lsb_mi_bc_bits\": {},\n",
        fmt_f64(p3b.pooled_deg2_lsb_mi_bc)
    ));
    out.push_str(&format!(
        "    \"pooled_deg2_msb_auc\": {},\n",
        fmt_f64(p3b.pooled_deg2_msb_auc)
    ));
    out.push_str(&format!(
        "    \"pooled_deg2_msb_mi_bc_bits\": {},\n",
        fmt_f64(p3b.pooled_deg2_msb_mi_bc)
    ));
    out.push_str(&format!(
        "    \"pooled_deg3_top8_lsb_auc\": {},\n",
        fmt_f64(p3b.pooled_deg3_lsb_auc)
    ));
    out.push_str(&format!(
        "    \"pooled_deg3_top8_lsb_mi_bc_bits\": {},\n",
        fmt_f64(p3b.pooled_deg3_lsb_mi_bc)
    ));
    out.push_str(&format!(
        "    \"pooled_deg3_top8_msb_auc\": {},\n",
        fmt_f64(p3b.pooled_deg3_msb_auc)
    ));
    out.push_str(&format!(
        "    \"pooled_deg3_top8_msb_mi_bc_bits\": {},\n",
        fmt_f64(p3b.pooled_deg3_msb_mi_bc)
    ));
    out.push_str(&format!(
        "    \"ctrl_ai2_generalizing_curves\": {},\n",
        p3b.ctrl_ai2_gen_count
    ));
    out.push_str(&format!(
        "    \"ctrl_ai2_exact_hits\": {},\n",
        p3b.ctrl_ai2_exact_hits
    ));
    out.push_str(&format!(
        "    \"ctrl_ai2_pooled_auc\": {},\n",
        fmt_f64(p3b.ctrl_ai2_pooled_auc)
    ));
    out.push_str(&format!(
        "    \"ctrl_ai2_pooled_mi_bc_bits\": {}\n",
        fmt_f64(p3b.ctrl_ai2_pooled_mi_bc)
    ));
    out.push_str("  },\n");

    // panel3b_rows
    out.push_str("  \"panel3b_rows\": [\n");
    for (i, r) in p3b.rows.iter().enumerate() {
        let comma = if i + 1 < p3b.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"deg2_monos\": {}, \"deg2_lsb_gen\": {}, \"deg2_msb_gen\": {}, \"deg3_top8_lsb_gen\": {}, \"deg3_top8_msb_gen\": {}, \"deg2_lsb_auc\": {}, \"deg2_msb_auc\": {}, \"deg3_lsb_auc\": {}, \"deg3_msb_auc\": {}, \"ctrl_ai2_gen\": {}, \"ctrl_ai2_acc\": {}, \"ctrl_ai2_auc\": {}, \"ctrl_ai2_mi_bc\": {}, \"ctrl_ai2_wall_ms\": {}, \"cold_deg2_probe_ms\": {}}}{}\n",
            r.bits, r.p, r.order, r.deg2_monos, r.deg2_lsb_gen_ann, r.deg2_msb_gen_ann, r.deg3_top8_lsb_gen_ann, r.deg3_top8_msb_gen_ann, fmt_f64(r.deg2_lsb_auc), fmt_f64(r.deg2_msb_auc), fmt_f64(r.deg3_lsb_auc), fmt_f64(r.deg3_msb_auc), r.ctrl_ai2_gen_ann, fmt_f64(r.ctrl_ai2_test_acc), fmt_f64(r.ctrl_ai2_auc), fmt_f64(r.ctrl_ai2_mi_bc), fmt_f64(r.ctrl_ai2_wall_ms), fmt_f64(r.cold_deg2_probe_ms), comma
        ));
    }
    out.push_str("  ],\n");

    // panel4_summary
    out.push_str("  \"panel4_summary\": {\n");
    out.push_str(&format!(
        "    \"total_rho_targets\": {},\n",
        p4.total_rho_targets
    ));
    out.push_str(&format!(
        "    \"total_rho_verified\": {},\n",
        p4.total_rho_verified
    ));
    out.push_str(&format!(
        "    \"total_rho_restarts\": {},\n",
        p4.total_rho_restarts
    ));
    out.push_str(&format!("    \"rho_ram_bytes\": {},\n", p4.rho_ram_bytes));
    out.push_str(&format!(
        "    \"ols_slope_rho\": {},\n",
        fmt_f64(p4.ols_slope_rho)
    ));
    out.push_str(&format!(
        "    \"ols_slope_cm_la_central\": {},\n",
        fmt_f64(p4.ols_slope_cm_la_central)
    ));
    out.push_str(&format!(
        "    \"ols_slope_cm_la_full\": {},\n",
        fmt_f64(p4.ols_slope_cm_la_full)
    ));
    out.push_str(&format!(
        "    \"curves_rho_beats_cm_la\": {},\n",
        p4.curves_rho_beats_cm_la
    ));
    out.push_str(&format!(
        "    \"cold_deg2_recoveries\": {},\n",
        p3b.cold_gen_ann_count
    ));
    out.push_str(&format!(
        "    \"secp256k1_log2_cm_la_central\": {},\n",
        fmt_f64(p4.secp256k1_log2_cm_la_central)
    ));
    out.push_str(&format!(
        "    \"secp256k1_log2_rho\": {},\n",
        fmt_f64(p4.secp256k1_log2_rho)
    ));
    out.push_str(&format!(
        "    \"secp256k1_log2_gap\": {}\n",
        fmt_f64(p4.secp256k1_log2_gap)
    ));
    out.push_str("  },\n");

    // panel4_by_bits
    out.push_str("  \"panel4_by_bits\": [\n");
    for (i, r) in p4.by_bits.iter().enumerate() {
        let comma = if i + 1 < p4.by_bits.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"mean_order\": {}, \"rho_solves\": {}, \"rho_verified\": {}, \"rho_mean_ops\": {}, \"rho_mean_s\": {}, \"rho_restarts\": {}, \"rho_ram_bytes\": {}, \"cm_central_binom\": {}, \"cm_binom_sum_half\": {}, \"cm_la_quad_central\": {}, \"cm_la_quad_full\": {}, \"cm_la_over_rho_ratio\": {}, \"cold_deg2_recoveries\": {}}}{}\n",
            r.bits, fmt_f64(r.mean_order), r.rho_solves, r.rho_verified, fmt_f64(r.rho_mean_ops), fmt_f64(r.rho_mean_s), r.rho_restarts, r.rho_ram_bytes, r.cm_central_binom, r.cm_binom_sum_half, fmt_f64(r.cm_la_quad_central), fmt_f64(r.cm_la_quad_full), fmt_f64(r.cm_la_over_rho_ratio), r.cold_deg2_recoveries, comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_path, out).expect("failed to write results.json");

    eprintln!(
        "Wave 89A complete in {:.3}s: P1 {}/24 AI ({}/24 witnesses), P2 {}/{} Kummer ({:.4} AUC), P3A {}/16 max-AI ({}/16 max-ANF, deg12_n>=8={}), P3B {}/28 cold gen (AUC d2={:.4}/{:.4} d3={:.4}/{:.4}, ctrl {}/28), P4 {}/112 rho (slope={:.3} vs CM LA={:.3})",
        wall_s,
        p1_exact_ai,
        p1_witness_ok,
        p2_hits,
        p2_points,
        p2_auc,
        p3a_sat_count,
        p3a_deg_anf_max_count,
        p3a_deg12_n_ge_8,
        p3b.cold_gen_ann_count,
        p3b.pooled_deg2_lsb_auc,
        p3b.pooled_deg2_msb_auc,
        p3b.pooled_deg3_lsb_auc,
        p3b.pooled_deg3_msb_auc,
        p3b.ctrl_ai2_gen_count,
        p4.total_rho_verified,
        p4.ols_slope_rho,
        p4.ols_slope_cm_la_central,
    );
}
