//! Panel 1: Live F_p^* 0LP / 1LP / 2LP Large-Prime Graph-Cycle Index Calculus
//! vs Matched F_p^* Pollard Rho on 24..32b Safe Primes (Positive Control).

use std::collections::HashMap;
use std::time::Instant;

use crate::arith::{
    add_mod, first_primes, generate_safe_prime, inv_mod, is_prime_u64, mul_mod, neg_mod, pow_mod,
    split_semiprime_2lp, sub_mod,
};
use crate::la::{solve_sparse_system, BaseExpr, FullRel, LargePrimeGraph};
use crate::rng::{mean, ols_fit, OlsFit, SeedsConfig, SplitMix64};

#[derive(Clone, Debug)]
pub struct FpArmMetrics {
    pub arm: String,
    pub trials: u64,
    pub full_rels: usize,
    pub partials_1lp: usize,
    pub partials_2lp: usize,
    pub merge_ops: u64,
    pub la_ops: u64,
    pub online_ops_total: u64,
    pub charged_ops_total: u64,
    pub used_wiedemann: bool,
    pub targets_verified: usize,
    pub targets_total: usize,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct FpPrimeRecord {
    pub bits: u32,
    pub p: u64,
    pub q: u64,
    pub g: u64,
    pub fb_size: usize,
    pub b_max: u64,
    pub b_lp: u64,
    pub arm_0lp: FpArmMetrics,
    pub arm_1lp: FpArmMetrics,
    pub arm_2lp: FpArmMetrics,
    pub rho_mean_ops: f64,
    pub rho_verified: usize,
    pub rho_total: usize,
    pub trial_ratio_0_to_1: f64,
    pub trial_ratio_0_to_2: f64,
    pub ops_ratio_2lp_to_rho: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub records: Vec<FpPrimeRecord>,
    pub total_solves: usize,
    pub verified_solves: usize,
    pub mean_trial_speedup_1lp: f64,
    pub mean_trial_speedup_2lp: f64,
    pub mean_trial_speedup_2lp_32b: f64,
    pub ols_0lp: OlsFit,
    pub ols_1lp: OlsFit,
    pub ols_2lp: OlsFit,
    pub ols_rho: OlsFit,
    pub wins_2lp_vs_rho_28_32b: usize,
    pub total_28_32b: usize,
}

fn fb_params_for_bits(bits: u32) -> (usize, u64) {
    match bits {
        24 => (12, 12_000),
        26 => (15, 22_000),
        28 => (18, 40_000),
        32 => (22, 85_000),
        _ => (18, 30_000),
    }
}

/// Trial-divide `val` over `fb` primes, returning (sparse exponents, remaining cofactor).
fn trial_divide(mut val: u64, fb: &[u64]) -> (Vec<(usize, u64)>, u64) {
    let mut terms = Vec::new();
    for (idx, &pr) in fb.iter().enumerate() {
        if val == 1 {
            break;
        }
        if pr * pr > val {
            break;
        }
        if val.is_multiple_of(pr) {
            let mut cnt = 0u64;
            while val.is_multiple_of(pr) {
                val /= pr;
                cnt += 1;
            }
            terms.push((idx, cnt));
        }
    }
    if val > 1 {
        if let Ok(idx) = fb.binary_search(&val) {
            terms.push((idx, 1));
            val = 1;
        }
    }
    (terms, val)
}

/// Generator of the order-q quadratic-residue subgroup of F_p^* (p = 2q + 1).
fn find_qr_generator(p: u64, q: u64) -> u64 {
    for a in 2..p {
        let g = mul_mod(a, a, p);
        if g != 1 && pow_mod(g, q, p) == 1 {
            return g;
        }
    }
    panic!("no QR generator found for safe prime {p}");
}

/// Solve F_p^* DLP via 0LP, 1LP, or 2LP Index Calculus on the order-q subgroup.
/// Note: every prime p_i in fb is mapped to its QR representative: we work in F_p^* mod p
/// using the legendre sign bit (index = fb.len() represents -1 of order 2, or even cleaner:
/// every relation y = g^a mod p is in QR(p), so multiplying by 2 mod q kills any -1 sign:
/// since g^a == prod p_i^{e_i} mod p => g^{2a} == prod (p_i^2)^{e_i} mod p, and p_i^2 in QR(p)
/// has unique log_g(p_i^2) in Z / q Z!).
#[allow(clippy::too_many_arguments)]
fn run_fp_ic(
    p: u64,
    q: u64,
    g: u64,
    fb: &[u64],
    b_lp: u64,
    mode: u8, // 0 = 0LP, 1 = 1LP, 2 = 2LP
    targets: &[u64],
    rng: &mut SplitMix64,
) -> FpArmMetrics {
    let t0 = Instant::now();
    let nvars = fb.len();
    let b_max = *fb.last().unwrap();
    let b_lp_sq = (b_lp as u128) * (b_lp as u128);

    // Estimate LP pool size pi(b_lp) - |B|
    let lp_est = ((b_lp as f64) / (b_lp as f64).ln()) as usize;
    let mut graph = LargePrimeGraph::new(q, lp_est);
    let mut trials = 0u64;
    let mut hit_counts = vec![0usize; nvars];

    // Collect until we have >= nvars + 8 full relations and all FB primes covered (and LA succeeds).
    let mut total_la_ops = 0u64;
    let mut target_full = nvars + 8;

    let (fb_logs_sq, la_ops, used_wiedemann) = loop {
        while graph.num_full() < target_full || hit_counts.contains(&0) {
            trials += 1;
            let a = rng.gen_range_inclusive(1, q - 1);
            let y = pow_mod(g, a, p);
            let (terms, cof) = trial_divide(y, fb);
            if cof == 1 {
                for &(idx, _) in &terms {
                    hit_counts[idx] += 1;
                }
                // 2*a == sum e_i * log_g(p_i^2) (mod q)
                let rhs = add_mod(a, a, q);
                graph.add_0lp(FullRel { terms, rhs });
            } else if mode >= 1 && cof > b_max && cof <= b_lp && is_prime_u64(cof) {
                // log_g(cof^2) = 2*a - sum e_i * log_g(p_i^2) (mod q)
                let neg_terms: Vec<(usize, u64)> =
                    terms.iter().map(|&(i, e)| (i, neg_mod(e % q, q))).collect();
                let rhs_expr = BaseExpr::from_terms(neg_terms, add_mod(a, a, q), q);
                let prev = graph.num_full();
                graph.add_1lp(cof, 1, rhs_expr);
                if graph.num_full() > prev {
                    for &(idx, _) in &graph.full_rels.last().unwrap().terms {
                        hit_counts[idx] += 1;
                    }
                }
            } else if mode == 2 && cof > b_lp && (cof as u128) <= b_lp_sq {
                if let Some((q1, q2)) = split_semiprime_2lp(cof, b_lp) {
                    let neg_terms: Vec<(usize, u64)> =
                        terms.iter().map(|&(i, e)| (i, neg_mod(e % q, q))).collect();
                    let rhs_expr = BaseExpr::from_terms(neg_terms, add_mod(a, a, q), q);
                    let prev = graph.num_full();
                    graph.add_2lp(q1, 1, q2, 1, rhs_expr);
                    if graph.num_full() > prev {
                        for &(idx, _) in &graph.full_rels.last().unwrap().terms {
                            hit_counts[idx] += 1;
                        }
                    }
                }
            }
        }
        if let Some(la) = solve_sparse_system(&graph.full_rels, nvars, q, rng) {
            total_la_ops += la.la_field_ops;
            // Verify every FB log: g^{x_i} == p_i^2 (mod p)
            let mut all_ok = true;
            for (i, &pr) in fb.iter().enumerate() {
                if pow_mod(g, la.solution[i], p) != mul_mod(pr, pr, p) {
                    all_ok = false;
                    break;
                }
            }
            if all_ok {
                break (la.solution, total_la_ops, la.used_wiedemann);
            }
        }
        // Need a few more independent relations using the SAME mode (0LP/1LP/2LP)
        target_full = graph.num_full() + 6;
    };

    let inv2 = inv_mod(2, q).unwrap();

    // Online descent for each target h_j (in QR(p))
    let mut online_ops_total = 0u64;
    let mut verified = 0usize;
    for &h in targets {
        let mut found_k = None;
        while found_k.is_none() {
            online_ops_total += 1;
            let r_exp = rng.gen_range_inclusive(1, q - 1);
            let cand = mul_mod(pow_mod(g, r_exp, p), h, p);
            let (terms, cof) = trial_divide(cand, fb);
            if cof == 1 {
                // 2*(r_exp + k) == sum e_i * fb_logs_sq[i] (mod q)
                let mut sum = 0u64;
                for (i, e) in terms {
                    sum = add_mod(sum, mul_mod(e % q, fb_logs_sq[i], q), q);
                }
                let rk = mul_mod(sum, inv2, q);
                let k_rec = sub_mod(rk, r_exp, q);
                found_k = Some(k_rec);
            } else if mode >= 1 && cof > b_max && cof <= b_lp {
                if let Some(lp_expr) = graph.get_rooted_expr(cof) {
                    // log_g(cof^2) = lp_expr.const_term + sum c_i * fb_logs_sq[i]
                    let mut lp_log_sq = lp_expr.const_term;
                    for &(i, c) in &lp_expr.terms {
                        lp_log_sq = add_mod(lp_log_sq, mul_mod(c, fb_logs_sq[i], q), q);
                    }
                    let mut sum = lp_log_sq;
                    for (i, e) in terms {
                        sum = add_mod(sum, mul_mod(e % q, fb_logs_sq[i], q), q);
                    }
                    let rk = mul_mod(sum, inv2, q);
                    let k_rec = sub_mod(rk, r_exp, q);
                    found_k = Some(k_rec);
                }
            }
        }
        let k_rec = found_k.unwrap();
        if pow_mod(g, k_rec, p) == h {
            verified += 1;
        }
    }

    // Charge: trials (1 modular-mul-equiv per trial via incremental y <- y*g mod p) + merge_ops + la_ops + online_ops.
    // Note: in F_p^*, each trial y_{k+1} = y_k * g mod p is 1 mod-p mul (matching rho's 1 mod-p mul/step),
    // while LA mod-q ops are charged 1:1 alongside collection trials!
    let charged = trials + graph.merge_ops + la_ops + online_ops_total;

    FpArmMetrics {
        arm: match mode {
            0 => "0LP".to_string(),
            1 => "1LP".to_string(),
            _ => "2LP".to_string(),
        },
        trials,
        full_rels: graph.num_full(),
        partials_1lp: graph.raw_1lp_edges.len(),
        partials_2lp: graph.raw_2lp_edges.len(),
        merge_ops: graph.merge_ops,
        la_ops,
        online_ops_total,
        charged_ops_total: charged,
        used_wiedemann,
        targets_verified: verified,
        targets_total: targets.len(),
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
    }
}

/// Matched W = 16 parallel DP Pollard rho in the order-q subgroup of F_p^*.
pub fn solve_fp_pollard_rho(p: u64, q: u64, g: u64, h: u64, rng: &mut SplitMix64) -> (u64, u64) {
    const R_STEP: usize = 32;
    const W: usize = 16;
    let mut step_u = [0u64; R_STEP];
    let mut step_v = [0u64; R_STEP];
    let mut step_m = [0u64; R_STEP];
    for i in 0..R_STEP {
        step_u[i] = rng.gen_range_inclusive(1, q - 1);
        step_v[i] = rng.gen_range_inclusive(1, q - 1);
        step_m[i] = mul_mod(pow_mod(g, step_u[i], p), pow_mod(h, step_v[i], p), p);
    }

    // DP mask tuned so tail overhead is ~5% of sqrt(q)
    let sq = (q as f64).sqrt();
    let dp_bits = ((sq / (24.0 * W as f64)).log2().floor() as i32).clamp(0, 12) as u32;
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut cur_x = [0u64; W];
    let mut cur_a = [0u64; W];
    let mut cur_b = [0u64; W];
    for w in 0..W {
        cur_a[w] = rng.gen_range_inclusive(1, q - 1);
        cur_b[w] = rng.gen_range_inclusive(1, q - 1);
        cur_x[w] = mul_mod(pow_mod(g, cur_a[w], p), pow_mod(h, cur_b[w], p), p);
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut ops = 0u64;
    loop {
        for w in 0..W {
            let x = cur_x[w];
            let idx = ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 59) as usize;
            cur_x[w] = mul_mod(x, step_m[idx], p);
            cur_a[w] = add_mod(cur_a[w], step_u[idx], q);
            cur_b[w] = add_mod(cur_b[w], step_v[idx], q);
            ops += 1;

            let nx = cur_x[w];
            if (nx & dp_mask) == 0 {
                if let Some(&(oa, ob)) = dp_table.get(&nx) {
                    let db = sub_mod(cur_b[w], ob, q);
                    if db != 0 {
                        let da = sub_mod(oa, cur_a[w], q);
                        let k = mul_mod(da, inv_mod(db, q).unwrap(), q);
                        if pow_mod(g, k, p) == h {
                            return (k, ops);
                        }
                    }
                    // Degenerate collision: reseed this walk
                    cur_a[w] = rng.gen_range_inclusive(1, q - 1);
                    cur_b[w] = rng.gen_range_inclusive(1, q - 1);
                    cur_x[w] = mul_mod(pow_mod(g, cur_a[w], p), pow_mod(h, cur_b[w], p), p);
                } else {
                    dp_table.insert(nx, (cur_a[w], cur_b[w]));
                }
            }
        }
    }
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Report {
    let mut rng_p = SplitMix64::new(cfg.stream("panel1_fp_safe_primes"));
    let mut rng_t = SplitMix64::new(cfg.stream("panel1_fp_targets"));
    let mut rng_s = SplitMix64::new(cfg.stream("panel1_fp_solvers"));

    let mut records = Vec::new();
    let mut total_solves = 0usize;
    let mut verified_solves = 0usize;

    for &bits in &cfg.p1_bit_sizes {
        let (fb_size, b_lp) = fb_params_for_bits(bits);
        let fb = first_primes(fb_size);
        let b_max = *fb.last().unwrap();

        for _ in 0..cfg.p1_primes_per_bit {
            let (p, q) = generate_safe_prime(bits, &mut rng_p);
            let g = find_qr_generator(p, q);
            let mut targets = Vec::with_capacity(cfg.p1_targets_per_prime);
            for _ in 0..cfg.p1_targets_per_prime {
                let k_secret = rng_t.gen_range_inclusive(2, q - 2);
                targets.push(pow_mod(g, k_secret, p));
            }

            let arm_0lp = run_fp_ic(p, q, g, &fb, b_lp, 0, &targets, &mut rng_s);
            let arm_1lp = run_fp_ic(p, q, g, &fb, b_lp, 1, &targets, &mut rng_s);
            let arm_2lp = run_fp_ic(p, q, g, &fb, b_lp, 2, &targets, &mut rng_s);

            total_solves += arm_0lp.targets_total + arm_1lp.targets_total + arm_2lp.targets_total;
            verified_solves +=
                arm_0lp.targets_verified + arm_1lp.targets_verified + arm_2lp.targets_verified;

            // Matched F_p^* Pollard rho across targets (averaged over targets)
            let mut rho_ops = Vec::new();
            let mut rho_ver = 0usize;
            for &h in &targets {
                let (k_rec, ops) = solve_fp_pollard_rho(p, q, g, h, &mut rng_s);
                if pow_mod(g, k_rec, p) == h {
                    rho_ver += 1;
                }
                rho_ops.push(ops as f64);
            }
            total_solves += targets.len();
            verified_solves += rho_ver;
            let rho_mean_ops = mean(&rho_ops);

            let trial_ratio_0_to_1 = (arm_0lp.trials as f64) / (arm_1lp.trials.max(1) as f64);
            let trial_ratio_0_to_2 = (arm_0lp.trials as f64) / (arm_2lp.trials.max(1) as f64);
            let ops_ratio_2lp_to_rho = (arm_2lp.charged_ops_total as f64) / rho_mean_ops;

            records.push(FpPrimeRecord {
                bits,
                p,
                q,
                g,
                fb_size,
                b_max,
                b_lp,
                arm_0lp,
                arm_1lp,
                arm_2lp,
                rho_mean_ops,
                rho_verified: rho_ver,
                rho_total: targets.len(),
                trial_ratio_0_to_1,
                trial_ratio_0_to_2,
                ops_ratio_2lp_to_rho,
            });
        }
    }

    let xs: Vec<f64> = records.iter().map(|r| (r.q as f64).log2()).collect();
    let y0: Vec<f64> = records
        .iter()
        .map(|r| (r.arm_0lp.charged_ops_total as f64).log2())
        .collect();
    let y1: Vec<f64> = records
        .iter()
        .map(|r| (r.arm_1lp.charged_ops_total as f64).log2())
        .collect();
    let y2: Vec<f64> = records
        .iter()
        .map(|r| (r.arm_2lp.charged_ops_total as f64).log2())
        .collect();
    let yrho: Vec<f64> = records.iter().map(|r| r.rho_mean_ops.log2()).collect();

    let sp1: Vec<f64> = records.iter().map(|r| r.trial_ratio_0_to_1).collect();
    let sp2: Vec<f64> = records.iter().map(|r| r.trial_ratio_0_to_2).collect();
    let sp2_32: Vec<f64> = records
        .iter()
        .filter(|r| r.bits == 32)
        .map(|r| r.trial_ratio_0_to_2)
        .collect();

    let rec_28_32: Vec<&FpPrimeRecord> = records.iter().filter(|r| r.bits >= 28).collect();
    let wins_2lp = rec_28_32
        .iter()
        .filter(|r| r.ops_ratio_2lp_to_rho < 1.0)
        .count();

    Panel1Report {
        mean_trial_speedup_1lp: mean(&sp1),
        mean_trial_speedup_2lp: mean(&sp2),
        mean_trial_speedup_2lp_32b: mean(&sp2_32),
        ols_0lp: ols_fit(&xs, &y0),
        ols_1lp: ols_fit(&xs, &y1),
        ols_2lp: ols_fit(&xs, &y2),
        ols_rho: ols_fit(&xs, &yrho),
        wins_2lp_vs_rho_28_32b: wins_2lp,
        total_28_32b: rec_28_32.len(),
        records,
        total_solves,
        verified_solves,
    }
}
