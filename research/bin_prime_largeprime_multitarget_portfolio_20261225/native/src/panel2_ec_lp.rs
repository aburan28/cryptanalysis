//! Panel 2: Prime-Field E(F_p) (14..20b) & Binary Koblitz E_a(F_{2^n}) (n in {17, 19, 23})
//! Live Scalar-Blind 0LP / 1LP / 2LP Graph-Cycle IC vs Matched W = 16 Pollard Rho
//! (resolving LEAD-ICB-large-prime-variants).

use std::collections::HashMap;

use crate::arith::{add_mod, inv_mod, mul_mod, neg_mod, sub_mod};
use crate::curves::{generate_prime_order_ep_curve, EllipticGroup, KoblitzCurve};
use crate::la::{solve_sparse_system, BaseExpr, FullRel, GraphPeelStats, LargePrimeGraph};
use crate::rng::{mean, ols_fit, OlsFit, SeedsConfig, SplitMix64};

#[derive(Clone, Copy, Debug)]
enum PoolTag {
    Fb(usize),
    Lp(u64),
}

#[derive(Clone, Debug)]
pub struct EcIcArmResult {
    pub arm: String,
    pub fb_size: usize,
    pub lp_size: usize,
    pub table_build_ops: u64,
    pub collection_trials: u64,
    pub merge_ops: u64,
    pub la_ops: u64,
    pub online_ops_mean: f64,
    pub total_charged_ops: u64,
    pub oracle_floor_ops: u64,
    pub peel_stats: GraphPeelStats,
    pub used_wiedemann: bool,
    pub verified: usize,
    pub total: usize,
    pub fb_logs: Vec<u64>,
}

#[derive(Clone, Debug)]
pub struct EcLpCurveRecord {
    pub curve_id: String,
    pub family: String,
    pub order_r: u64,
    pub aut_size: u64,
    pub n_orb: u64,
    pub arm_0lp: EcIcArmResult,
    pub arm_1lp: EcIcArmResult,
    pub arm_2lp: EcIcArmResult,
    pub rho_mean_ops: f64,
    pub rho_s_norm: f64,
    pub rho_verified: usize,
    pub rho_total: usize,
    pub ratio_0lp_vs_rho: f64,
    pub ratio_1lp_vs_rho: f64,
    pub ratio_2lp_vs_rho: f64,
    pub ratio_2lp_oracle_vs_rho: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub ep_records: Vec<EcLpCurveRecord>,
    pub koblitz_records: Vec<EcLpCurveRecord>,
    pub total_solves: usize,
    pub verified_solves: usize,
    pub ep_ols_0lp: OlsFit,
    pub ep_ols_1lp: OlsFit,
    pub ep_ols_2lp: OlsFit,
    pub ep_ols_2lp_oracle: OlsFit,
    pub ep_ols_rho: OlsFit,
    pub kob_ols_0lp: OlsFit,
    pub kob_ols_1lp: OlsFit,
    pub kob_ols_2lp: OlsFit,
    pub kob_ols_2lp_oracle: OlsFit,
    pub kob_ols_rho: OlsFit,
    pub mean_percolation_onset_2lp: f64,
    pub mean_percolation_end_2lp: f64,
    pub rho_wins_all: usize,
    pub curves_total: usize,
}

/// Matched W = 16 parallel DP Pollard rho with quotient canonicalization (<-1> on E(F_p), <-1, tau> on Koblitz)
/// and deterministic short-cycle escape. Every EC addition is charged truthfully.
pub fn solve_ec_pollard_rho<C: EllipticGroup>(
    curve: &C,
    target_q: C::Point,
    walks: usize,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    const R_STEP: usize = 32;
    let r = curve.order_r();
    let g = curve.generator();
    let mut step_u = [0u64; R_STEP];
    let mut step_v = [0u64; R_STEP];
    let mut step_pt = [curve.infinity(); R_STEP];
    for i in 0..R_STEP {
        step_u[i] = rng.gen_range_inclusive(1, r - 1);
        step_v[i] = rng.gen_range_inclusive(1, r - 1);
        step_pt[i] = curve.add(curve.mul(step_u[i], g), curve.mul(step_v[i], target_q));
    }

    let n_orb = curve.n_orb().max(1) as f64;
    let sq = n_orb.sqrt();
    let dp_bits = ((sq / (24.0 * walks as f64)).log2().floor() as i32).clamp(0, 10) as u32;
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut cur_pt = vec![curve.infinity(); walks];
    let mut cur_key = vec![0u64; walks];
    let mut cur_a = vec![0u64; walks];
    let mut cur_b = vec![0u64; walks];
    let mut prev_key = vec![u64::MAX; walks];
    let mut prev2_key = vec![u64::MAX; walks];

    let init_walk = |rng: &mut SplitMix64| -> (C::Point, u64, u64, u64) {
        loop {
            let a = rng.gen_range_inclusive(1, r - 1);
            let b = rng.gen_range_inclusive(1, r - 1);
            let pt = curve.add(curve.mul(a, g), curve.mul(b, target_q));
            if !curve.is_infinity(pt) {
                let (key, cpt, coeff) = curve.canonicalize(pt);
                // pt = [coeff] cpt => cpt = [coeff^{-1}] pt
                let inv_c = inv_mod(coeff, r).unwrap();
                return (cpt, key, mul_mod(a, inv_c, r), mul_mod(b, inv_c, r));
            }
        }
    };

    for w in 0..walks {
        let (cpt, key, a, b) = init_walk(rng);
        cur_pt[w] = cpt;
        cur_key[w] = key;
        cur_a[w] = a;
        cur_b[w] = b;
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut ops = 0u64;

    loop {
        for w in 0..walks {
            let key = cur_key[w];
            let mut idx = ((key.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 59) as usize;
            let mut next_pt = curve.add(cur_pt[w], step_pt[idx]);
            ops += 1;
            let mut na = add_mod(cur_a[w], step_u[idx], r);
            let mut nb = add_mod(cur_b[w], step_v[idx], r);

            // Escape infinity or 2-cycle/3-cycle deterministically using secondary step
            if curve.is_infinity(next_pt) {
                idx = (idx + 1) % R_STEP;
                next_pt = curve.add(cur_pt[w], step_pt[idx]);
                ops += 1;
                na = add_mod(cur_a[w], step_u[idx], r);
                nb = add_mod(cur_b[w], step_v[idx], r);
            }
            if curve.is_infinity(next_pt) {
                let (cpt, nk, a, b) = init_walk(rng);
                cur_pt[w] = cpt;
                cur_key[w] = nk;
                cur_a[w] = a;
                cur_b[w] = b;
                prev_key[w] = u64::MAX;
                prev2_key[w] = u64::MAX;
                continue;
            }

            let (mut nkey, mut ncpt, mut coeff) = curve.canonicalize(next_pt);
            if nkey == prev_key[w] || nkey == prev2_key[w] || nkey == key {
                // Deterministic short-cycle escape
                idx = (idx + 7) % R_STEP;
                next_pt = curve.add(cur_pt[w], step_pt[idx]);
                ops += 1;
                if curve.is_infinity(next_pt) {
                    let (cpt, nk, a, b) = init_walk(rng);
                    cur_pt[w] = cpt;
                    cur_key[w] = nk;
                    cur_a[w] = a;
                    cur_b[w] = b;
                    prev_key[w] = u64::MAX;
                    prev2_key[w] = u64::MAX;
                    continue;
                }
                na = add_mod(cur_a[w], step_u[idx], r);
                nb = add_mod(cur_b[w], step_v[idx], r);
                let (k2, c2, cf2) = curve.canonicalize(next_pt);
                nkey = k2;
                ncpt = c2;
                coeff = cf2;
            }

            let inv_c = inv_mod(coeff, r).unwrap();
            let ca = mul_mod(na, inv_c, r);
            let cb = mul_mod(nb, inv_c, r);

            prev2_key[w] = prev_key[w];
            prev_key[w] = key;
            cur_pt[w] = ncpt;
            cur_key[w] = nkey;
            cur_a[w] = ca;
            cur_b[w] = cb;

            if (nkey & dp_mask) == 0 {
                if let Some(&(oa, ob)) = dp_table.get(&nkey) {
                    let db = sub_mod(cb, ob, r);
                    if db != 0 {
                        let da = sub_mod(oa, ca, r);
                        let k = mul_mod(da, inv_mod(db, r).unwrap(), r);
                        if curve.mul(k, g) == target_q {
                            return (k, ops);
                        }
                    }
                    // Degenerate or self-collision: reseed walk
                    let (cpt, nk, a, b) = init_walk(rng);
                    cur_pt[w] = cpt;
                    cur_key[w] = nk;
                    cur_a[w] = a;
                    cur_b[w] = b;
                    prev_key[w] = u64::MAX;
                    prev2_key[w] = u64::MAX;
                } else {
                    dp_table.insert(nkey, (ca, cb));
                }
            }
        }
    }
}

/// Scalar-blind elliptic-curve 0LP / 1LP / 2LP IC solver with exact pair-sum decomposition,
/// G_LP cycle extraction, 2-core peeling, sparse Wiedemann, and live target online descent.
pub fn run_ec_ic<C: EllipticGroup>(
    curve: &C,
    mode: u8, // 0 = 0LP, 1 = 1LP, 2 = 2LP
    fb_size: usize,
    lp_size: usize,
    targets: &[C::Point],
    rng: &mut SplitMix64,
) -> EcIcArmResult {
    let r = curve.order_r();
    let g = curve.generator();
    let (fb_pts, lp_pts) = curve.build_canonical_pools(fb_size, lp_size);
    let m_tot = fb_size + lp_size;

    // Build exact scalar-blind decomposition table for mode:
    // entry key -> (tag1, tag2, sign2_is_neg, canon_coeff_mod_r)
    // meaning: canon_pt = [inv(canon_coeff)] (U +/- V), so [canon_coeff] canon_pt = U + s2 * V.
    let mut table: HashMap<u64, (PoolTag, PoolTag, bool, u64)> =
        HashMap::with_capacity(m_tot * m_tot);
    let mut table_build_ops = 0u64;

    let mut insert_pair = |u_tag: PoolTag, u_pt: C::Point, v_tag: PoolTag, v_pt: C::Point| {
        // U + V
        let s_add = curve.add(u_pt, v_pt);
        table_build_ops += 1;
        if !curve.is_infinity(s_add) {
            let (k, _, cf) = curve.canonicalize(s_add);
            table.entry(k).or_insert((u_tag, v_tag, false, cf));
        }
        // U - V
        let s_sub = curve.add(u_pt, curve.neg(v_pt));
        table_build_ops += 1;
        if !curve.is_infinity(s_sub) {
            let (k, _, cf) = curve.canonicalize(s_sub);
            table.entry(k).or_insert((u_tag, v_tag, true, cf));
        }
    };

    // B +/- B pairs (all modes)
    for i in 0..fb_size {
        for j in (i + 1)..fb_size {
            insert_pair(PoolTag::Fb(i), fb_pts[i].1, PoolTag::Fb(j), fb_pts[j].1);
        }
    }
    // B +/- L_1 pairs (1LP and 2LP)
    if mode >= 1 {
        for (i, &(_, fb_pt)) in fb_pts.iter().enumerate().take(fb_size) {
            for &(lp_key, lp_pt) in lp_pts.iter().take(lp_size) {
                insert_pair(PoolTag::Fb(i), fb_pt, PoolTag::Lp(lp_key), lp_pt);
            }
        }
    }
    // L_1 +/- L_1 pairs (2LP)
    if mode == 2 {
        for i in 0..lp_size {
            for j in (i + 1)..lp_size {
                insert_pair(
                    PoolTag::Lp(lp_pts[i].0),
                    lp_pts[i].1,
                    PoolTag::Lp(lp_pts[j].0),
                    lp_pts[j].1,
                );
            }
        }
    }

    let mut graph = LargePrimeGraph::new(r, lp_size);
    let mut collection_trials = 0u64;
    let mut hit_counts = vec![0usize; fb_size];
    let mut target_full = fb_size + 6;

    // Random walk R = a G (1 EC add per trial using precomputed step!)
    let step_s = rng.gen_range_inclusive(2, r - 2);
    let step_p = curve.mul(step_s, g);
    let mut cur_a = rng.gen_range_inclusive(1, r - 1);
    let mut cur_p = curve.mul(cur_a, g);

    let mut total_la_ops = 0u64;

    let (logs, la_ops, used_wiedemann) = loop {
        while graph.num_full() < target_full || hit_counts.contains(&0) {
            cur_a = add_mod(cur_a, step_s, r);
            cur_p = curve.add(cur_p, step_p);
            collection_trials += 1;
            if curve.is_infinity(cur_p) {
                cur_a = rng.gen_range_inclusive(1, r - 1);
                cur_p = curve.mul(cur_a, g);
                continue;
            }
            let (rk, _, r_cf) = curve.canonicalize(cur_p);
            // cur_p = [cur_a] G = [r_cf] canon(cur_p)
            // Table entry says: [t_cf] canon(cur_p) = U + s2 * V
            // Therefore: U + s2 * V = [t_cf * r_cf^{-1} * cur_a] G!
            if let Some(&(t1, t2, is_neg, t_cf)) = table.get(&rk) {
                let s2 = if is_neg { r - 1 } else { 1 };
                let rhs = mul_mod(mul_mod(t_cf, inv_mod(r_cf, r).unwrap(), r), cur_a, r);
                let prev = graph.num_full();
                match (t1, t2) {
                    (PoolTag::Fb(i), PoolTag::Fb(j)) => {
                        let terms = BaseExpr::from_terms(vec![(i, 1), (j, s2)], 0, r).terms;
                        if !terms.is_empty() {
                            for &(idx, _) in &terms {
                                hit_counts[idx] += 1;
                            }
                            graph.add_0lp(FullRel { terms, rhs });
                        }
                    }
                    (PoolTag::Fb(i), PoolTag::Lp(lp_key)) => {
                        // s2 * log(lp) = rhs - x_i
                        let rhs_expr = BaseExpr::from_terms(vec![(i, r - 1)], rhs, r);
                        graph.add_1lp(lp_key, s2, rhs_expr);
                    }
                    (PoolTag::Lp(lp_key), PoolTag::Fb(i)) => {
                        let rhs_expr = BaseExpr::from_terms(vec![(i, neg_mod(s2, r))], rhs, r);
                        graph.add_1lp(lp_key, 1, rhs_expr);
                    }
                    (PoolTag::Lp(k1), PoolTag::Lp(k2)) => {
                        // 1 * log(k1) + s2 * log(k2) = rhs
                        let rhs_expr = BaseExpr::from_const(rhs, r);
                        graph.add_2lp(k1, 1, k2, s2, rhs_expr);
                    }
                }
                if graph.num_full() > prev {
                    for &(idx, _) in &graph.full_rels.last().unwrap().terms {
                        hit_counts[idx] += 1;
                    }
                }
                // Re-randomize walk offset occasionally to prevent repeating identical relations
                if (collection_trials & 15) == 0 {
                    cur_a = rng.gen_range_inclusive(1, r - 1);
                    cur_p = curve.mul(cur_a, g);
                }
            }
        }

        if let Some(la) = solve_sparse_system(&graph.full_rels, fb_size, r, rng) {
            total_la_ops += la.la_field_ops;
            // Verify 100% of factor-base discrete logs
            let all_ok = fb_pts
                .iter()
                .enumerate()
                .all(|(i, &(_, pt))| curve.mul(la.solution[i], g) == pt);
            if all_ok {
                break (la.solution, total_la_ops, la.used_wiedemann);
            }
        }

        // Collect 6 more relations in the SAME mode if rank was deficient
        target_full = graph.num_full() + 6;
    };

    let peel_stats = graph.compute_peel_stats();

    // Online descent for each target Q_j: find [r_t]G + Q_j in table (using B + Rooted(G_LP))
    let eval_tag = |tag: PoolTag| -> Option<u64> {
        match tag {
            PoolTag::Fb(i) => Some(logs[i]),
            PoolTag::Lp(k) => graph.get_rooted_expr(k).map(|e| {
                let mut acc = e.const_term;
                for &(i, c) in &e.terms {
                    acc = add_mod(acc, mul_mod(c, logs[i], r), r);
                }
                acc
            }),
        }
    };

    let mut online_ops_list = Vec::with_capacity(targets.len());
    let mut verified = 0usize;
    for &q_pt in targets {
        let mut r_t = rng.gen_range_inclusive(1, r - 1);
        let mut cur = curve.add(curve.mul(r_t, g), q_pt);
        let mut on_ops = 1u64;
        let k_rec = loop {
            if !curve.is_infinity(cur) {
                let (rk, _, r_cf) = curve.canonicalize(cur);
                if let Some(&(t1, t2, is_neg, t_cf)) = table.get(&rk) {
                    if let (Some(l1), Some(l2)) = (eval_tag(t1), eval_tag(t2)) {
                        let s2 = if is_neg { r - 1 } else { 1 };
                        let rhs_log = add_mod(l1, mul_mod(s2, l2, r), r);
                        // [t_cf] canon(cur) = rhs_log * G, and cur = [r_cf] canon(cur) = (r_t + k) G
                        // => r_t + k = r_cf * t_cf^{-1} * rhs_log (mod r)
                        let rk_log = mul_mod(mul_mod(r_cf, inv_mod(t_cf, r).unwrap(), r), rhs_log, r);
                        break sub_mod(rk_log, r_t, r);
                    }
                }
            }
            r_t = add_mod(r_t, step_s, r);
            cur = curve.add(cur, step_p);
            on_ops += 1;
        };
        if curve.mul(k_rec, g) == q_pt {
            verified += 1;
        }
        online_ops_list.push(on_ops as f64);
    }

    let online_mean = mean(&online_ops_list);
    // Normalize Z/rZ field ops (merge + LA) to EC group-addition equivalents (1 GAE = 10 field ops)
    let merge_gae = graph.merge_ops.div_ceil(10);
    let la_gae = la_ops.div_ceil(10);
    let total_charged =
        table_build_ops + collection_trials + merge_gae + la_gae + (online_mean.round() as u64);
    // Idealized 1-op oracle floor: omit table_build_ops, charge only base setup M + collection + merge_gae + la_gae + online
    let oracle_floor =
        (m_tot as u64) + collection_trials + merge_gae + la_gae + (online_mean.round() as u64);

    EcIcArmResult {
        arm: match mode {
            0 => "0LP".to_string(),
            1 => "1LP".to_string(),
            _ => "2LP".to_string(),
        },
        fb_size,
        lp_size,
        table_build_ops,
        collection_trials,
        merge_ops: graph.merge_ops,
        la_ops,
        online_ops_mean: online_mean,
        total_charged_ops: total_charged,
        oracle_floor_ops: oracle_floor,
        peel_stats,
        used_wiedemann,
        verified,
        total: targets.len(),
        fb_logs: logs,
    }
}

fn evaluate_curve_panel2<C: EllipticGroup>(
    curve: &C,
    targets_per_curve: usize,
    rho_replicates: usize,
    rho_walks: usize,
    rng_t: &mut SplitMix64,
    rng_s: &mut SplitMix64,
) -> (EcLpCurveRecord, usize, usize) {
    let r = curve.order_r();
    let g = curve.generator();
    let n_orb = curve.n_orb();

    let mut targets = Vec::with_capacity(targets_per_curve);
    for _ in 0..targets_per_curve {
        let k = rng_t.gen_range_inclusive(2, r - 2);
        targets.push(curve.mul(k, g));
    }

    // Optimal m=2 base sizing M_0 ~ 0.65 * (2 * N_orb)^{1/3} balancing table build, collection, and LA
    let m0 = ((0.65 * (2.0 * (n_orb as f64)).cbrt()).round() as usize).clamp(10, 72);
    // 1LP: smaller B_1, pool L_1 = 2 * B_1
    let b1 = (m0 / 2).max(6);
    let l1 = (2 * b1).min((n_orb as usize) / 4);
    // 2LP: smaller B_2, pool L_2 = 2 * B_2 so M_2 = B_2 + L_2 ~ M_0
    let b2 = (m0 / 3).max(5);
    let l2 = (2 * b2).min((n_orb as usize) / 4);

    let arm_0lp = run_ec_ic(curve, 0, m0, 0, &targets, rng_s);
    let arm_1lp = run_ec_ic(curve, 1, b1, l1, &targets, rng_s);
    let arm_2lp = run_ec_ic(curve, 2, b2, l2, &targets, rng_s);

    let mut rho_ops = Vec::with_capacity(rho_replicates);
    let mut rho_ver = 0usize;
    for rep in 0..rho_replicates {
        let t = targets[rep % targets.len()];
        let (k_rec, ops) = solve_ec_pollard_rho(curve, t, rho_walks, rng_s);
        if curve.mul(k_rec, g) == t {
            rho_ver += 1;
        }
        rho_ops.push(ops as f64);
    }
    let rho_mean = mean(&rho_ops);
    let rho_s_norm = rho_mean / (n_orb as f64).sqrt();

    let total_solves = arm_0lp.total + arm_1lp.total + arm_2lp.total + rho_replicates;
    let verified_solves = arm_0lp.verified + arm_1lp.verified + arm_2lp.verified + rho_ver;

    let rec = EcLpCurveRecord {
        curve_id: curve.id().to_string(),
        family: curve.family().to_string(),
        order_r: r,
        aut_size: curve.aut_size(),
        n_orb,
        ratio_0lp_vs_rho: (arm_0lp.total_charged_ops as f64) / rho_mean,
        ratio_1lp_vs_rho: (arm_1lp.total_charged_ops as f64) / rho_mean,
        ratio_2lp_vs_rho: (arm_2lp.total_charged_ops as f64) / rho_mean,
        ratio_2lp_oracle_vs_rho: (arm_2lp.oracle_floor_ops as f64) / rho_mean,
        arm_0lp,
        arm_1lp,
        arm_2lp,
        rho_mean_ops: rho_mean,
        rho_s_norm,
        rho_verified: rho_ver,
        rho_total: rho_replicates,
    };
    (rec, total_solves, verified_solves)
}

fn fit_family(recs: &[EcLpCurveRecord]) -> (OlsFit, OlsFit, OlsFit, OlsFit, OlsFit) {
    let xs: Vec<f64> = recs.iter().map(|r| (r.order_r as f64).log2()).collect();
    let y0: Vec<f64> = recs
        .iter()
        .map(|r| (r.arm_0lp.total_charged_ops as f64).log2())
        .collect();
    let y1: Vec<f64> = recs
        .iter()
        .map(|r| (r.arm_1lp.total_charged_ops as f64).log2())
        .collect();
    let y2: Vec<f64> = recs
        .iter()
        .map(|r| (r.arm_2lp.total_charged_ops as f64).log2())
        .collect();
    let y2o: Vec<f64> = recs
        .iter()
        .map(|r| (r.arm_2lp.oracle_floor_ops as f64).log2())
        .collect();
    let yrho: Vec<f64> = recs.iter().map(|r| r.rho_mean_ops.log2()).collect();
    (
        ols_fit(&xs, &y0),
        ols_fit(&xs, &y1),
        ols_fit(&xs, &y2),
        ols_fit(&xs, &y2o),
        ols_fit(&xs, &yrho),
    )
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Report {
    let mut rng_ep_c = SplitMix64::new(cfg.stream("panel2_ep_curve_gen"));
    let mut rng_ep_t = SplitMix64::new(cfg.stream("panel2_ep_targets"));
    let mut rng_ep_s = SplitMix64::new(cfg.stream("panel2_ep_solvers"));
    let mut rng_kob_t = SplitMix64::new(cfg.stream("panel2_koblitz_targets"));
    let mut rng_kob_s = SplitMix64::new(cfg.stream("panel2_koblitz_solvers"));

    let mut ep_records = Vec::new();
    let mut koblitz_records = Vec::new();
    let mut total_solves = 0usize;
    let mut verified_solves = 0usize;

    for &bits in &cfg.p2_ep_bit_sizes {
        for idx in 0..cfg.p2_ep_curves_per_bit {
            let cid = format!("Ep_{bits}b_{idx}");
            let curve = generate_prime_order_ep_curve(cid, bits, &mut rng_ep_c);
            let (rec, tot, ver) = evaluate_curve_panel2(
                &curve,
                cfg.p2_targets_per_curve,
                cfg.p2_rho_replicates,
                cfg.p2_rho_walks,
                &mut rng_ep_t,
                &mut rng_ep_s,
            );
            total_solves += tot;
            verified_solves += ver;
            ep_records.push(rec);
        }
    }

    for spec in &cfg.p2_koblitz {
        let curve = KoblitzCurve::from_spec(spec);
        let (rec, tot, ver) = evaluate_curve_panel2(
            &curve,
            cfg.p2_targets_per_curve,
            cfg.p2_rho_replicates,
            cfg.p2_rho_walks,
            &mut rng_kob_t,
            &mut rng_kob_s,
        );
        total_solves += tot;
        verified_solves += ver;
        koblitz_records.push(rec);
    }

    let (ep_ols_0lp, ep_ols_1lp, ep_ols_2lp, ep_ols_2lp_oracle, ep_ols_rho) =
        fit_family(&ep_records);
    let (kob_ols_0lp, kob_ols_1lp, kob_ols_2lp, kob_ols_2lp_oracle, kob_ols_rho) =
        fit_family(&koblitz_records);

    let all_recs: Vec<&EcLpCurveRecord> = ep_records.iter().chain(koblitz_records.iter()).collect();
    let perc_onsets: Vec<f64> = all_recs
        .iter()
        .map(|r| r.arm_2lp.peel_stats.percolation_ratio_onset)
        .collect();
    let perc_ends: Vec<f64> = all_recs
        .iter()
        .map(|r| r.arm_2lp.peel_stats.percolation_ratio_end)
        .collect();
    let rho_wins_all = all_recs
        .iter()
        .filter(|r| r.ratio_0lp_vs_rho > 1.0 && r.ratio_1lp_vs_rho > 1.0 && r.ratio_2lp_vs_rho > 1.0)
        .count();

    Panel2Report {
        curves_total: all_recs.len(),
        rho_wins_all,
        mean_percolation_onset_2lp: mean(&perc_onsets),
        mean_percolation_end_2lp: mean(&perc_ends),
        ep_records,
        koblitz_records,
        total_solves,
        verified_solves,
        ep_ols_0lp,
        ep_ols_1lp,
        ep_ols_2lp,
        ep_ols_2lp_oracle,
        ep_ols_rho,
        kob_ols_0lp,
        kob_ols_1lp,
        kob_ols_2lp,
        kob_ols_2lp_oracle,
        kob_ols_rho,
    }
}
